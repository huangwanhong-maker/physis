// Homodyne records, Gaussian filtering and feedback. Interleaved q,p,
// vacuum variance 1/2. Records store integrated currents with unit white
// shot noise per unit time. See gaussian_monitoring.md.
#pragma once

#include <physis/quantum/gaussian.hpp>
#include <physis/control/linear.hpp>
#include <calx/random/stream.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::gaussian {

using calx::linalg::Rectangular;

struct Port {
  std::size_t jump;
  double phase=0.;       // radians, local oscillator
  double efficiency=1.;
};

struct Record {
  State state;           // conditioned system at the end of the interval
  Vector integrated;     // one current integral per port
  Vector whitened;       // unit normal innovations
  double log_density;    // density of the integrated currents
};

struct Filter {
  Matrix covariance;     // continuous conditional covariance at stationarity
  Rectangular gain;      // multiplies the unit Wiener innovations
  double margin;         // -max Re eigenvalue of estimation-error drift
  double residual;       // scaled algebraic Riccati residual
};

struct Feedback {
  State unconditional;         // includes the spread of conditional means
  Filter filter;
  Matrix mean_covariance;      // covariance of the controlled conditional means
  Rectangular gain;            // u = -gain * conditional_mean - offset
  Vector offset;
  double cost;                 // mean quadratic cost per unit time
  double margin;               // -max Re eigenvalue of controlled drift
};

class Prediction {
  Vector system_mean_,mean_;
  Matrix record_,lower_,posterior_;
  Rectangular gain_;  // against whitened observations
  friend class RecordBin;

  Prediction(std::size_t n,Vector m,Matrix v)
    : system_mean_(m.begin(),m.begin()+n),mean_(m.begin()+n,m.end()),
      record_(mean_.size()),posterior_(n),gain_(n,mean_.size()) {
    const auto k=mean_.size();
    for (std::size_t i=0; i<k; ++i) for (std::size_t j=0; j<k; ++j)
      record_(i,j)=v(n+i,n+j);
    auto factor=calx::linalg::cholesky(record_);
    if (!factor.positive_definite) throw std::domain_error("monitor: unresolved readout covariance");
    lower_=std::move(factor.l);
    // B is the system/readout covariance. Whiten by solving L G^T=B^T.
    for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<k; ++j) {
      double x=v(i,n+j);
      for (std::size_t a=0; a<j; ++a) x-=lower_(j,a)*gain_(i,a);
      gain_(i,j)=detail::checked(x/lower_(j,j));
    }
    for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<=i; ++j) {
      long double x=v(i,j);
      for (std::size_t a=0; a<k; ++a) x-=static_cast<long double>(gain_(i,a))*gain_(j,a);
      posterior_(i,j)=posterior_(j,i)=detail::checked(static_cast<double>(x));
    }
    (void)State(posterior_);  // require a physical Schur complement
  }

public:
  const Vector& mean() const { return mean_; }
  const Matrix& covariance() const { return record_; }
  const Matrix& conditional_covariance() const { return posterior_; }
  const Rectangular& innovation_gain() const { return gain_; }

  Record condition(Vector integrated) const {
    detail::size(integrated.size(),mean_.size());
    detail::largest(integrated);
    Vector z(mean_.size());
    double logp=-.5*z.size()*std::log(2.*std::numbers::pi);
    for (std::size_t j=0; j<z.size(); ++j) {
      double x=integrated[j]-mean_[j];
      for (std::size_t i=0; i<j; ++i) x-=lower_(j,i)*z[i];
      z[j]=detail::checked(x/lower_(j,j));
      logp-=std::log(lower_(j,j))+.5*z[j]*z[j];
    }
    auto m=system_mean_;
    for (std::size_t i=0; i<m.size(); ++i) for (std::size_t j=0; j<z.size(); ++j)
      m[i]+=gain_(i,j)*z[j];
    return {State(posterior_,std::move(m)),std::move(integrated),std::move(z),detail::checked(logp)};
  }
  Record draw(calx::random::Stream& rng) const {
    Vector z(mean_.size());
    for (auto& x : z) x=rng.normal();
    return condition(detail::affine(lower_,z,mean_));
  }
};

class RecordBin {
  std::size_t n_,k_;
  Channel augmented_;
  friend class Monitor;
  RecordBin(std::size_t n,std::size_t k,Channel channel)
    : n_(n),k_(k),augmented_(std::move(channel)) {}
public:
  // The measured objects are increments, so the initial register rows
  // drop out. Retain the system and every other (q) output row.
  Prediction predict(const State& initial) const {
    detail::size(2*initial.modes(),n_);
    auto row=[&](std::size_t i){return i<n_ ? i : n_+2*(i-n_);};
    Rectangular x(n_+k_,n_);
    for (std::size_t i=0; i<x.rows; ++i) for (std::size_t j=0; j<n_; ++j)
      x(i,j)=augmented_.linear()(row(i),j);
    auto v=to_square(x*control::from(initial.covariance())*x.transpose());
    auto m=multiply(x,initial.mean());
    for (std::size_t i=0; i<x.rows; ++i) {
      m[i]=detail::checked(m[i]+augmented_.displacement()[row(i)]);
      for (std::size_t j=0; j<=i; ++j) {
        const auto noise=augmented_.noise()(row(i),row(j));
        v(i,j)=v(j,i)=detail::checked(std::midpoint(v(i,j),v(j,i))+noise);
      }
    }
    return Prediction(n_,std::move(m),std::move(v));
  }
};

namespace monitor_detail {
inline double margin(const Matrix& a) {
  const double scale=detail::largest(a.a);
  if (!scale) throw std::domain_error("monitor: zero drift is not stabilizing");
  double margin=std::numeric_limits<double>::infinity();
  for (auto x : calx::linalg::eigenvalues(detail::scaled(a,scale)))
    margin=std::min(margin,detail::checked(-x.real()));
  if (!(margin>2e-12)) throw std::domain_error("monitor: unresolved or unstable drift");
  return detail::checked(scale*margin);
}

inline double cost(const Matrix& q,const Matrix& v,const Vector& mean) {
  long double result=0;
  for (std::size_t i=0; i<q.n; ++i) for (std::size_t j=0; j<q.n; ++j)
    result+=q(i,j)*(v(i,j)+static_cast<long double>(mean[i])*mean[j]);
  return detail::checked(static_cast<double>(result));
}
}  // namespace monitor_detail

class Monitor {
  Dynamics model_;
  Rectangular c_,s_;  // dY = C m dt + dW, gain = V C^T + S

  struct Riccati {
    Matrix drift,noise,information;
  };
  Riccati equation() const {
    auto noise=model_.diffusion()-to_square(s_*s_.transpose());
    auto drift=model_.drift()-to_square(s_*c_);
    auto info=gram(c_);
    detail::symmetric(noise,noise.n,false);
    detail::largest(drift.a);
    detail::largest(info.a);
    return {std::move(drift),std::move(noise),std::move(info)};
  }

public:
  Monitor(Matrix g,const std::vector<LinearJump>& jumps,const std::vector<Port>& ports,Vector force={})
    : model_(lindblad(std::move(g),jumps,std::move(force))) {
    const auto n=model_.drift().n;
    if (ports.empty() || ports.size()>jumps.size() ||
        ports.size()>std::numeric_limits<std::size_t>::max()-n/2)
      throw std::invalid_argument("monitor: invalid number of homodyne ports");
    detail::order(n/2+ports.size());
    c_=Rectangular(ports.size(),n);
    s_=Rectangular(n,ports.size());
    std::vector<bool> used(jumps.size());
    for (std::size_t j=0; j<ports.size(); ++j) {
      const auto [r,phase,eta]=ports[j];
      if (r>=jumps.size() || used[r] || !(eta>=0 && eta<=1) || !std::isfinite(phase))
        throw std::invalid_argument("monitor: invalid or duplicate homodyne channel");
      used[r]=true;
      const auto scale=std::polar(std::sqrt(eta),-phase);
      for (std::size_t i=0; i<n; ++i) {
        const auto z=scale*jumps[r][i];
        c_(j,i)=detail::checked(2*z.real());
        s_(i^1,j)=detail::checked(i%2 ? -z.imag() : z.imag()); // -Omega Im(z)
      }
    }
  }
  const Dynamics& model() const { return model_; }
  const Rectangular& signal() const { return c_; }
  const Rectangular& correlation() const { return s_; }

  // One rectangular time bin. 'input' is an extra known constant
  // quadrature drift, e.g. B*u held over this interval.
  RecordBin bin(double duration,Vector input={}) const {
    if (!(duration>0 && std::isfinite(duration)))
      throw std::invalid_argument("monitor: require a positive finite integration time");
    const auto n=c_.cols,k=c_.rows,N=n+2*k;
    detail::offset(input,n);
    Matrix a(N),d(N);
    Vector b(N);
    for (std::size_t i=0; i<n; ++i) {
      b[i]=model_.drive()[i]+input[i];
      for (std::size_t j=0; j<n; ++j) {
        a(i,j)=model_.drift()(i,j);
        d(i,j)=model_.diffusion()(i,j);
      }
    }
    // Augment each integrated readout with an inert conjugate. This
    // realizes the joint output-increment moments with a CP generator.
    for (std::size_t j=0; j<k; ++j) {
      const auto r=n+2*j;
      d(r,r)=1.;
      for (std::size_t i=0; i<n; ++i) {
        a(r,i)=c_(j,i);
        d(i,r)=d(r,i)=s_(i,j);
      }
    }
    Dynamics joint(std::move(a),std::move(d),std::move(b));
    return {n,k,joint.channel(duration)};
  }

  // Full information in the continuous record, with no time binning.
  Matrix continuous(const State& initial,double duration,std::size_t steps=1) const {
    const auto n=c_.cols;
    detail::size(2*initial.modes(),n);
    if (!(duration>=0 && std::isfinite(duration)) || !steps)
      throw std::invalid_argument("monitor: invalid Riccati interval");
    if (duration==0) return initial.covariance();
    const auto [a,d,g]=equation();
    const double h=duration/static_cast<double>(steps);
    Matrix block(2*n);
    for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<n; ++j) {
      block(i,j)=h*a(i,j);
      block(i,n+j)=h*d(i,j);
      block(n+i,j)=h*g(i,j);
      block(n+i,n+j)=-h*a(j,i);
    }
    if (!h || !(calx::linalg::norm1(block)<=64.))
      throw std::domain_error("monitor: unresolved Riccati step, adjust substeps");
    const auto e=calx::linalg::expm(block);
    Matrix aa(n),bb(n),cc(n),dd(n);
    for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<n; ++j) {
      aa(i,j)=e(i,j);
      bb(i,j)=e(i,n+j);
      cc(i,j)=e(n+i,j);
      dd(i,j)=e(n+i,n+j);
    }
    Matrix v=initial.covariance();
    for (std::size_t i=0; i<steps; ++i) {
      v=transpose(solve(transpose(cc*v+dd),transpose(aa*v+bb)));
      detail::symmetric(v,n,false);
    }
    (void)State(v);
    return v;
  }

  Filter stationary() const {
    const auto [a,d,g]=equation();
    const double scale=std::max({detail::largest(a.a),detail::largest(d.a),detail::largest(g.a)});
    if (!scale) throw std::domain_error("monitor: no stabilizing solution");
    const auto v=calx::linalg::riccati(detail::scaled(transpose(a),scale),
                                       detail::scaled(g,scale),detail::scaled(d,scale));
    (void)State(v);
    auto gain=control::from(v)*c_.transpose();
    for (std::size_t j=0; j<gain.a.size(); ++j) gain.a[j]=detail::checked(gain.a[j]+s_.a[j]);
    const auto rate=monitor_detail::margin(control::closed_loop(model_.drift(),gain,c_));
    const auto p=model_.drift()*v,loss=to_square(gain*gain.transpose());
    const auto denom=std::max({detail::largest(p.a),detail::largest(loss.a),detail::largest(model_.diffusion().a)});
    const double error=detail::largest((p+transpose(p)+model_.diffusion()-loss).a);
    if (!(error<=1e-8*denom)) throw std::domain_error("monitor: large Riccati residual");
    return {v,std::move(gain),rate,denom ? error/denom : 0.};
  }

  // Continuous, zero-delay separation-principle controller. The
  // actuator drift B*u and constant drive are independent of the noise.
  Feedback regulate(const Rectangular& b,Matrix q,Matrix r) const {
    const auto n=c_.cols,p=b.cols;
    if (b.rows!=n || !p || p>Vector{}.max_size()/n || p>Vector{}.max_size()/p ||
        b.a.size()!=n*p || r.n!=p || r.a.size()!=p*p)
      throw std::invalid_argument("monitor: invalid actuator or cost dimensions");
    detail::largest(b.a);
    detail::symmetric(q,n);
    detail::positive(q,Matrix(n));
    detail::largest(r.a);
    for (std::size_t i=0; i<p; ++i) for (std::size_t j=0; j<i; ++j) {
      const double a=r(i,j),d=r(j,i);
      if (std::abs(a-d)>1e-11*std::max(std::abs(a),std::abs(d)))
        throw std::invalid_argument("monitor: asymmetric control penalty");
      r(i,j)=r(j,i)=std::midpoint(a,d);
    }
    if (!cholesky(r).positive_definite)
      throw std::domain_error("monitor: expected a positive definite control penalty");
    const auto filter=stationary();
    auto regulator=control::lqr(model_.drift(),b,q,r);
    detail::largest(regulator.K.a);
    const auto pa=regulator.P*model_.drift();
    const auto penalty=to_square(regulator.K.transpose()*control::from(r)*regulator.K);
    const double care_scale=std::max({detail::largest(pa.a),detail::largest(penalty.a),detail::largest(q.a)});
    if (detail::largest((pa+transpose(pa)+q-penalty).a)>1e-8*care_scale)
      throw std::domain_error("monitor: large feedback Riccati residual");
    const auto a=control::closed_loop(model_.drift(),b,regulator.K);
    const double margin=monitor_detail::margin(a);
    // The linear term in the value function accounts for a constant drive.
    const auto s=solve(-1.*transpose(a),multiply(regulator.P,model_.drive()));
    auto offset=solve(r,multiply_transpose(b,s));
    auto force=multiply(b,offset);
    for (std::size_t i=0; i<n; ++i) force[i]=model_.drive()[i]-force[i];
    auto mean=solve(-1.*a,std::move(force));
    auto command=multiply(regulator.K,mean);
    for (std::size_t i=0; i<p; ++i) command[i]=-command[i]-offset[i];
    const auto noise=to_square(filter.gain*filter.gain.transpose());
    const double scale=detail::largest(a.a);
    auto spread=calx::linalg::lyapunov(detail::scaled(transpose(a),scale),detail::scaled(noise,scale));
    detail::symmetric(spread,n,false);
    const auto drift=a*spread;
    if (detail::largest((drift+transpose(drift)+noise).a)>
        1e-8*std::max(detail::largest(drift.a),detail::largest(noise.a)))
      throw std::domain_error("monitor: large conditional-mean Lyapunov residual");
    detail::positive(spread,Matrix(n),1e-12*detail::largest(spread.a));
    State state(filter.covariance+spread,std::move(mean));
    const auto commands=to_square(regulator.K*control::from(spread)*regulator.K.transpose());
    const double cost=monitor_detail::cost(q,state.covariance(),state.mean())+
                      monitor_detail::cost(r,commands,command);
    return {std::move(state),filter,std::move(spread),std::move(regulator.K),std::move(offset),
            detail::checked(cost),margin};
  }
};

}  // namespace physis::quantum::gaussian

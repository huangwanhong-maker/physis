// Bosonic Gaussian states and operations. Interleaved q,p with [q,p]=i,
// vacuum variance 1/2. Covariance means centered, symmetrized moments.
// See gaussian.md for channel, regression and spectral conventions.
#pragma once

#include <physis/quantum/channels.hpp>
#include <calx/linalg/cholesky.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>
#include <calx/linalg/riccati.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::gaussian {

using calx::linalg::Matrix;
using Vector=std::vector<double>;
using LinearJump=std::vector<Complex>;  // L = sum c_i R_i, no conjugation

namespace detail {
inline std::size_t order(std::size_t modes) {
  // Largest dense block used below has order 4*modes + 1.
  if (!modes || modes>(std::numeric_limits<int>::max()-1)/4 ||
      (4*modes+1)>Vector{}.max_size()/(4*modes+1))
    throw std::invalid_argument("gaussian: invalid number of modes");
  return 2*modes;
}

inline double checked(double x) {
  if (!std::isfinite(x)) throw std::domain_error("gaussian: nonfinite value");
  return x;
}

inline double largest(const Vector& a) {
  double m=0;
  for (double v : a) m=std::max(m,std::abs(checked(v)));
  return m;
}

inline void size(std::size_t n,std::size_t expected) {
  if (n!=expected) throw std::invalid_argument("gaussian: incompatible dimensions");
}

inline void matrix(const Matrix& a,std::size_t n) {
  size(a.n,n);
  size(order(n/2),n);
  size(a.a.size(),n*n);
  largest(a.a);
}

inline void symmetric(Matrix& a,std::size_t n,bool input=true) {
  matrix(a,n);
  for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<i; ++j) {
    const double x=a(i,j),y=a(j,i);
    const double scale=std::sqrt(std::abs(a(i,i)))*std::sqrt(std::abs(a(j,j)));
    if (input && std::abs(x-y)>1e-11*std::max({scale,std::abs(x),std::abs(y)}))
      throw std::invalid_argument("gaussian: expected symmetric matrix");
    a(i,j)=a(j,i)=std::midpoint(x,y);
  }
}

inline void offset(Vector& b,std::size_t n) {
  if (b.empty()) b.resize(n);
  size(b.size(),n);
  largest(b);
}

inline Vector affine(const Matrix& a,const Vector& x,Vector b) {
  size(x.size(),a.n);
  size(b.size(),a.n);
  for (std::size_t i=0; i<a.n; ++i) {
    for (std::size_t j=0; j<a.n; ++j) b[i]+=a(i,j)*x[j];
    checked(b[i]);
  }
  return b;
}

inline void index(std::size_t i,std::size_t modes) {
  if (i>=modes) throw std::out_of_range("gaussian: invalid mode index");
}

inline void indices(const std::vector<std::size_t>& keep,std::size_t modes) {
  std::vector<bool> seen(modes,false);
  for (std::size_t i : keep) {
    index(i,modes);
    if (seen[i]) throw std::invalid_argument("gaussian: repeated mode");
    seen[i]=true;
  }
}

inline Vector eigenvalues(const Operator& h) {
  auto e=hermitian_eigen(h).values;
  size(e.size(),h.n);
  largest(e);
  return e;
}

// Diagonal equilibration keeps a hot mode from masking a cold one's
// violation of the uncertainty or complete positivity inequality.
inline void positive(const Matrix& real,const Matrix& imag,double allowance=0.) {
  const auto n=real.n;
  Vector scale(n);
  for (std::size_t i=0; i<n; ++i) {
    const double d=checked(real(i,i)+allowance);
    if (d<0) throw std::domain_error("gaussian: negative variance");
    scale[i]=std::sqrt(d);
  }
  Operator h(n);
  for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<=i; ++j) {
    const Complex z{real(i,j)+(i==j ? allowance : 0.),checked(imag(i,j))};
    if (z==Complex{}) continue;
    if (scale[i]==0 || scale[j]==0)
      throw std::domain_error("gaussian: nonzero correlation at zero variance");
    const Complex c=(z/scale[i])/scale[j];
    if (!(std::abs(c)<=1.+2e-11))
      throw std::domain_error("gaussian: unphysical pair of quadratures");
    h(i,j)=c;
    h(j,i)=std::conj(c);
  }
  if (eigenvalues(h).front() < -2e-11)
    throw std::domain_error("gaussian: uncertainty or complete positivity violation");
}
}  // namespace detail

inline Matrix omega(std::size_t modes) {
  Matrix o(detail::order(modes));
  for (std::size_t i=0; i<o.n; i+=2) o(i,i+1)=1.,o(i+1,i)=-1.;
  return o;
}

// Coefficients of loss*a_mode + gain*a_mode^dagger. Both arguments
// belong to the SAME jump operator. Independent jumps use separate calls.
inline LinearJump ladder(std::size_t modes,std::size_t mode,Complex loss,Complex gain={}) {
  detail::index(mode,modes);
  LinearJump c(detail::order(modes));
  c[2*mode]=(loss+gain)/std::sqrt(2.);
  c[2*mode+1]=Complex(0,1)*(loss-gain)/std::sqrt(2.);
  detail::checked(std::abs(c[2*mode]));
  detail::checked(std::abs(c[2*mode+1]));
  return c;
}

class State {
  Matrix v_;
  Vector mean_,nu_;

  // If V=L L^T the Hermitian matrix i L^T Omega L has eigenvalues
  // +/-nu_j. Partial transposition is a sign flip of selected p axes.
  Vector spectrum(Matrix o) const {
    const auto f=calx::linalg::cholesky(v_);
    if (!f.positive_definite) throw std::domain_error("gaussian: unresolved covariance");
    auto k=transpose(f.l)*o*f.l;
    const double scale=detail::largest(k.a);
    if (!(scale>0)) throw std::domain_error("gaussian: unresolved symplectic scale");
    Operator h(k.n);
    for (std::size_t i=0; i<h.a.size(); ++i) h.a[i]={0,k.a[i]/scale};
    auto e=detail::eigenvalues(h);
    Vector nu(modes());
    for (std::size_t i=0; i<modes(); ++i) {
      nu[i]=detail::checked(scale*std::midpoint(e[modes()+i],-e[modes()-1-i]));
      if (!(nu[i]>64*std::numeric_limits<double>::epsilon()*scale))
        throw std::domain_error("gaussian: unresolved symplectic eigenvalue");
    }
    return nu;
  }

public:
  explicit State(Matrix covariance,Vector mean={})
    : v_(std::move(covariance)),mean_(std::move(mean)) {
    detail::symmetric(v_,v_.n);
    detail::offset(mean_,v_.n);
    detail::positive(v_,.5*omega(modes()));
    nu_=spectrum(omega(modes()));
    for (double& v : nu_) {
      if (v<.5-2e-10) throw std::domain_error("gaussian: unresolved uncertainty bound");
      v=std::max(.5,v);
    }
  }
  static State thermal(const Vector& occupation,Vector mean={}) {
    Matrix v(detail::order(occupation.size()));
    for (std::size_t j=0; j<occupation.size(); ++j) {
      if (!(occupation[j]>=0)) throw std::domain_error("gaussian: negative thermal occupation");
      v(2*j,2*j)=v(2*j+1,2*j+1)=occupation[j]+.5;
    }
    return State(std::move(v),std::move(mean));
  }
  std::size_t modes() const { return mean_.size()/2; }
  const Matrix& covariance() const { return v_; }
  const Vector& mean() const { return mean_; }

  State keep(const std::vector<std::size_t>& modes_to_keep) const {
    detail::indices(modes_to_keep,modes());
    Matrix v(detail::order(modes_to_keep.size()));
    Vector m(v.n);
    auto row=[&](std::size_t i){return 2*modes_to_keep[i/2]+i%2;};
    for (std::size_t i=0; i<v.n; ++i) {
      m[i]=mean_[row(i)];
      for (std::size_t j=0; j<v.n; ++j) v(i,j)=v_(row(i),row(j));
    }
    return State(std::move(v),std::move(m));
  }

  const Vector& symplectic_spectrum() const { return nu_; }
  double purity() const {
    double p=1.;
    for (double v : symplectic_spectrum()) p*=.5/v;
    return p;
  }
  double entropy() const {  // nats
    double s=0.;
    for (double v : symplectic_spectrum()) {
      const double n=v-.5;
      if (n>0.) s+=std::log1p(n)+n*std::log1p(1./n);
    }
    return s;
  }
  double log_negativity(const std::vector<std::size_t>& transpose_modes) const {  // bits
    detail::indices(transpose_modes,modes());
    auto o=omega(modes());
    for (auto j : transpose_modes) o(2*j,2*j+1)=-1.,o(2*j+1,2*j)=1.;
    double total=0;
    for (double v : spectrum(std::move(o))) if (v<.5) total-=std::log2(2*v);
    return total;
  }
  double photons(std::size_t i) const {
    detail::index(i,modes());
    const auto j=2*i;
    const double variance=.5*(v_(j,j)-.5)+.5*(v_(j+1,j+1)-.5);
    return detail::checked(std::max(0.,variance)+.5*mean_[j]*mean_[j]+.5*mean_[j+1]*mean_[j+1]);
  }
  // Connected Wick contraction. The commutator subtracts 1/4 on the
  // diagonal. The displacement enters quadratically, never quartically.
  double photon_covariance(std::size_t i,std::size_t j) const {
    detail::index(i,modes());
    detail::index(j,modes());
    long double v=i==j ? -.25L : 0.L;
    for (std::size_t a=2*i; a<2*i+2; ++a) for (std::size_t b=2*j; b<2*j+2; ++b) {
      const long double c=v_(a,b);
      v+=c*(.5L*c+static_cast<long double>(mean_[a])*mean_[b]);
    }
    return detail::checked(static_cast<double>(v));
  }
};

struct Homodyne {
  State conditional;       // measured mode removed
  double mean,variance;    // unconditioned detector outcome
  double log_density;      // natural log, at supplied outcome
};

inline Homodyne homodyne(const State& state,std::size_t mode,double angle,double outcome,double efficiency=1.) {
  detail::index(mode,state.modes());
  if (state.modes()<2 || !(efficiency>=0 && efficiency<=1))
    throw std::invalid_argument("gaussian: homodyne needs another mode and efficiency in [0,1]");
  detail::checked(angle);
  detail::checked(outcome);
  const auto& v=state.covariance();
  const auto& m=state.mean();
  const double c=std::sqrt(efficiency)*std::cos(angle),s=std::sqrt(efficiency)*std::sin(angle);
  const auto j=2*mode;
  const double mu=detail::checked(c*m[j]+s*m[j+1]);
  const auto cross=[&](std::size_t i){return v(i,j)*c+v(i,j+1)*s;};
  const double variance=detail::checked(c*cross(j)+s*cross(j+1)+.5*(1.-efficiency));
  if (!(variance>0)) throw std::domain_error("gaussian: unresolved homodyne variance");
  const double sigma=std::sqrt(variance),z=detail::checked((outcome-mu)/sigma);
  Matrix w(v.n-2);
  Vector b(w.n);
  auto row=[&](std::size_t i){return i<j ? i : i+2;};
  for (std::size_t i=0; i<w.n; ++i) {
    const double gain=cross(row(i))/sigma;
    b[i]=m[row(i)]+gain*z;
    for (std::size_t k=0; k<w.n; ++k)
      w(i,k)=v(row(i),row(k))-gain*(cross(row(k))/sigma);
  }
  const double logp=-.5*std::log(2.*std::acos(-1.)) - std::log(sigma)-.5*z*z;
  return {State(std::move(w),std::move(b)),mu,variance,detail::checked(logp)};
}

struct Stationary {
  State state;
  double margin;     // -max Re eigenvalue of drift, or 1 - spectral radius of a map
  double residual;   // relative backward error of the two moment equations
};

namespace detail {
inline Matrix scaled(Matrix a,double scale) {
  for (double& x : a.a) x=checked(x/scale);
  return a;
}

inline Stationary fixed(Matrix a,Matrix d,Vector b,bool discrete) {
  using namespace calx::linalg;
  const double scale=discrete ? 1. : largest(a.a);
  if (!scale) throw std::domain_error("gaussian: zero drift has no attracting stationary state");
  a=scaled(std::move(a),scale);
  d=scaled(std::move(d),scale);
  for (double& x : b) x=checked(x/scale);
  double margin=std::numeric_limits<double>::infinity();
  for (Complex z : calx::linalg::eigenvalues(a))
    margin=std::min(margin,checked(discrete ? 1.-std::abs(z) : -z.real()));
  if (!(margin>2e-12)) throw std::domain_error("gaussian: no resolved attracting steady state");
  const auto u=discrete ? Matrix::identity(a.n)-a : -1.*a;
  auto m=solve(u,b);
  auto v=discrete ? riccati_discrete(transpose(a),Matrix(a.n),d) : lyapunov(transpose(a),d);
  symmetric(v,a.n,false);
  const auto t=discrete ? a*v*transpose(a) : a*v;
  const auto r=discrete ? t+d-v : t+transpose(t)+d;
  const double den_v=std::max({largest(t.a),largest(d.a),discrete ? largest(v.a) : 0.});
  const double den_m=std::max(largest(b),checked(norm1(u)*largest(m)));
  const double rv=den_v ? largest(r.a)/den_v : 0.;
  const double rm=den_m ? largest(affine(-1.*u,m,b))/den_m : 0.;
  const double residual=std::max(rv,rm);
  if (!(residual<=1e-8)) throw std::domain_error("gaussian: stationary moment residual too large");
  return {State(std::move(v),std::move(m)),checked(scale*margin),residual};
}
}  // namespace detail

class Channel {
  Matrix x_,y_;
  Vector d_;
public:
  // m' = X m + d, V' = X V X^T + Y. Same number of input/output modes.
  Channel(Matrix x,Matrix y,Vector d={})
    : x_(std::move(x)),y_(std::move(y)),d_(std::move(d)) {
    detail::matrix(x_,x_.n);
    detail::symmetric(y_,x_.n);
    detail::offset(d_,x_.n);
    const auto o=omega(x_.n/2);
    detail::positive(y_,.5*(o-x_*o*transpose(x_)),2e-12);
  }
  const Matrix& linear() const { return x_; }
  const Matrix& noise() const { return y_; }
  const Vector& displacement() const { return d_; }

  State operator()(const State& s) const {
    detail::size(x_.n,2*s.modes());
    auto v=x_*s.covariance()*transpose(x_)+y_;
    detail::symmetric(v,x_.n,false);
    return State(std::move(v),detail::affine(x_,s.mean(),d_));
  }
  Channel then(const Channel& next) const {
    detail::size(x_.n,next.x_.n);
    auto v=next.x_*y_*transpose(next.x_)+next.y_;
    detail::symmetric(v,x_.n,false);
    return {next.x_*x_,std::move(v),detail::affine(next.x_,d_,next.d_)};
  }
  Stationary stationary() const { return detail::fixed(x_,y_,d_,true); }
};

class Dynamics {
  Matrix a_,d_;
  Vector b_;
public:
  // dm/dt = A m + b, dV/dt = A V + V A^T + D.
  Dynamics(Matrix drift,Matrix diffusion,Vector drive={})
    : a_(std::move(drift)),d_(std::move(diffusion)),b_(std::move(drive)) {
    detail::matrix(a_,a_.n);
    detail::symmetric(d_,a_.n);
    detail::offset(b_,a_.n);
    const auto o=omega(a_.n/2);
    detail::positive(d_,-.5*(a_*o+o*transpose(a_)));
  }
  const Matrix& drift() const { return a_; }
  const Matrix& diffusion() const { return d_; }
  const Vector& drive() const { return b_; }
  Stationary stationary() const { return detail::fixed(a_,d_,b_,false); }

  Channel channel(double duration) const {
    if (!(duration>=0 && std::isfinite(duration)))
      throw std::domain_error("gaussian: invalid duration");
    const auto n=a_.n;
    if (duration==0) return {Matrix::identity(n),Matrix(n)};
    // Integrate a short interval with a Van Loan block exponential.
    // Double the physical channel, avoiding exp(-A^T t) at long times.
    const double scale=detail::checked(calx::linalg::norm1(a_));
    double h=duration;
    int power=0;
    while (scale*h>1.) {
      h*=.5;
      ++power;
    }
    const double ds=detail::largest(d_.a),bs=detail::largest(b_);
    Matrix block(2*n+1);
    for (std::size_t i=0; i<n; ++i) {
      if (bs) block(i,2*n)=b_[i]/bs;
      for (std::size_t j=0; j<n; ++j) {
        block(i,j)=h*a_(i,j);
        block(n+i,n+j)=-h*a_(j,i);
        if (ds) block(i,n+j)=d_(i,j)/ds;
      }
    }
    const auto p=calx::linalg::expm(block);
    Matrix x(n),y(n);
    Vector offset(n);
    for (std::size_t i=0; i<n; ++i) {
      offset[i]=p(i,2*n)*(bs*h);
      for (std::size_t j=0; j<n; ++j) {
        x(i,j)=p(i,j);
        y(i,j)=p(i,n+j);
      }
    }
    y=(ds*h)*(y*transpose(x));
    detail::symmetric(y,n,false);
    for (int i=0; i<power; ++i) {
      offset=detail::affine(x,offset,offset);
      y=y+x*y*transpose(x);
      detail::symmetric(y,n,false);
      x=x*x;
      detail::largest(x.a);
    }
    return {std::move(x),std::move(y),std::move(offset)};
  }

  // Ordered, centered <Delta R_i(t) Delta R_j(0)>, t>=0.
  Operator ordered_lag(const State& initial,double t) const {
    detail::size(2*initial.modes(),a_.n);
    const auto x=channel(t).linear();
    const auto real=x*initial.covariance(),imag=.5*(x*omega(initial.modes()));
    Operator out(a_.n);
    for (std::size_t i=0; i<out.a.size(); ++i)
      out.a[i]={detail::checked(real.a[i]),detail::checked(imag.a[i])};
    return out;
  }

  // Stationary connected, unsymmetrized quadrature spectrum. Fourier
  // kernel exp(+i w t), two-sided. No external detector noise.
  double spectrum(const Vector& axis,double w) const {
    const auto n=a_.n;
    detail::size(axis.size(),n);
    detail::largest(axis);
    const auto scale=std::max(std::abs(detail::checked(w)),detail::largest(a_.a));
    const auto s=stationary();
    const auto real=detail::affine(s.state.covariance(),axis,Vector(n));
    const auto imag=detail::affine(.5*omega(n/2),axis,Vector(n));
    Matrix resolvent(2*n);
    Vector rhs(2*n);
    for (std::size_t i=0; i<n; ++i) {
      rhs[i]=real[i];
      rhs[n+i]=imag[i];
      resolvent(i,n+i)=w/scale;
      resolvent(n+i,i)=-w/scale;
      for (std::size_t j=0; j<n; ++j)
        resolvent(i,j)=resolvent(n+i,n+j)=-a_(i,j)/scale;
    }
    const auto z=calx::linalg::solve(std::move(resolvent),std::move(rhs));
    return detail::checked(2.*std::inner_product(axis.begin(),axis.end(),z.begin(),0.)/scale);
  }
};

// H = 1/2 R^T G R + f^T R. G real symmetric. Rates inside jumps.
// C_{ij}=sum_r conj(c_{ri}) c_{rj} gives A=Omega(G+Im C),
// D=Omega Re(C) Omega^T, b=Omega f.
inline Dynamics lindblad(Matrix g,const std::vector<LinearJump>& jumps={},Vector f={}) {
  const auto n=g.n;
  detail::symmetric(g,n);
  detail::offset(f,n);
  Matrix noise(n);
  for (const auto& c : jumps) {
    detail::size(c.size(),n);
    for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<n; ++j) {
      const auto entry=std::conj(c[i])*c[j];
      g(i,j)+=entry.imag();
      noise(i,j)+=entry.real();
    }
  }
  auto o=omega(n/2);
  return {o*g,o*noise*transpose(o),detail::affine(o,f,Vector(n))};
}

}  // namespace physis::quantum::gaussian

// Finite-volume Gaussian fields with sources and Hybrid Monte Carlo for
// interacting real scalar fields. Units and lambda/4! as in scalar.hpp.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/linalg/cholesky.hpp>
#include <physis/field_theory/scalar.hpp>

namespace physis::field_theory {
namespace scalar_detail {
using Vector=std::vector<double>;

inline void validate(std::span<const double> values, std::size_t n) {
  if (values.size()!=n || !std::all_of(values.begin(),values.end(),[](double x){return std::isfinite(x);}))
    throw std::invalid_argument("scalar field: one finite value per vertex required");
}
inline void validate(const CWComplex& x, Vector& source) {
  if (!x.vertices) throw std::invalid_argument("scalar field: empty graph");
  for (auto e : x.edges) if (e[0]>=x.vertices || e[1]>=x.vertices)
    throw std::invalid_argument("scalar field: invalid edge");
  if (source.empty()) source.resize(x.vertices);
  validate(source,x.vertices);
}
inline double finite(long double value) {
  if (!(std::abs(value)<=std::numeric_limits<double>::max()))
    throw std::overflow_error("scalar field: nonfinite result");
  return static_cast<double>(value);
}
}  // namespace scalar_detail

// d^V phi exp(-phi^T A phi/2 + J^T phi), A = graph Laplacian + m² I.
// Dense exact calculations on small complexes, including disconnected ones.
class GaussianField {
  using Vector=scalar_detail::Vector;
  calx::linalg::Cholesky precision_;
  calx::linalg::Matrix covariance_;
  Vector mean_;
  double log_partition_;
  friend class ScalarHmc;

  // L L^T = A. Coordinates q = L^T(phi - mean) have unit covariance.
  Vector whiten(std::span<const double> phi) const {
    const auto& l=precision_.l;
    Vector q(l.n);
    for (std::size_t j=0; j<l.n; ++j) {
      long double v=0;
      for (std::size_t i=j; i<l.n; ++i) v+=static_cast<long double>(l(i,j))*(phi[i]-mean_[i]);
      q[j]=scalar_detail::finite(v);
    }
    return q;
  }
  Vector unwhiten(Vector q) const {
    const auto& l=precision_.l;
    for (std::size_t i=l.n; i-- > 0;) {
      long double v=q[i];
      for (std::size_t j=i+1; j<l.n; ++j) v-=static_cast<long double>(l(j,i))*q[j];
      q[i]=scalar_detail::finite(v/l(i,i));
    }
    for (std::size_t i=0; i<l.n; ++i) q[i]=scalar_detail::finite(q[i]+mean_[i]);
    return q;
  }
  // Convert a phi-gradient to a q-gradient by solving L g_q = g_phi.
  void pullback(Vector& g) const {
    const auto& l=precision_.l;
    for (std::size_t i=0; i<l.n; ++i) {
      long double v=g[i];
      for (std::size_t j=0; j<i; ++j) v-=static_cast<long double>(l(i,j))*g[j];
      g[i]=scalar_detail::finite(v/l(i,i));
    }
  }

 public:
  GaussianField(const CWComplex& x, double m2, Vector source={}) {
    scalar_detail::validate(x,source);
    if (!(m2>0 && std::isfinite(m2)) || x.vertices>std::numeric_limits<std::size_t>::max()/x.vertices)
      throw std::invalid_argument("Gaussian field: positive m² and representable dense matrix required");
    auto a=laplacian(x);
    for (std::size_t i=0; i<a.n; ++i) {
      if (a(i,i)+m2==a(i,i)) throw std::domain_error("Gaussian field: unresolved mass scale");
      a(i,i)+=m2;
    }
    precision_=calx::linalg::cholesky(a);
    if (!precision_.positive_definite) throw std::domain_error("Gaussian field: unresolved zero mode");
    mean_=calx::linalg::cholesky_solve(precision_,source);
    covariance_=calx::linalg::Matrix(a.n);
    long double log_z=.5L*a.n*std::log(2*std::numbers::pi);
    for (std::size_t i=0; i<a.n; ++i) {
      log_z+=.5L*source[i]*mean_[i]-std::log(precision_.l(i,i));
      Vector unit(a.n);
      unit[i]=1.;
      const auto column=calx::linalg::cholesky_solve(precision_,unit);
      for (std::size_t j=0; j<=i; ++j)
        covariance_(j,i)=covariance_(i,j)=scalar_detail::finite(column[j]);
    }
    // Each connected component has a constant Laplacian mode. A rounded
    // mass can survive diagonal addition and still produce a badly biased
    // inverse. Test the exact sum rule m² G 1 = 1 on the stored covariance.
    const double tolerance=std::sqrt(std::numeric_limits<double>::epsilon());
    for (std::size_t i=0; i<a.n; ++i) {
      long double sum=0;
      for (std::size_t j=0; j<a.n; ++j) sum+=static_cast<long double>(m2)*covariance_(i,j);
      if (!(std::abs(sum-1)<=tolerance))
        throw std::domain_error("Gaussian field: unresolved constant mode in covariance");
    }
    log_partition_=scalar_detail::finite(log_z);
  }

  std::size_t size() const { return mean_.size(); }
  const Vector& mean() const { return mean_; }
  const calx::linalg::Matrix& covariance() const { return covariance_; }
  double log_partition() const { return log_partition_; }

  Vector draw(calx::random::Stream& rng) const {
    Vector q(size());
    for (double& x : q) x=rng.normal();
    return unwhiten(std::move(q));
  }

  // Wick/Isserlis with nonzero means. A mixed-radix state holds the
  // multiplicity of each DISTINCT site. Repeated insertions cost linear
  // space in their degree rather than factorial pairing enumeration.
  double moment(std::span<const std::size_t> insertions) const {
    std::vector<std::size_t> ordered(insertions.begin(),insertions.end());
    std::sort(ordered.begin(),ordered.end());
    std::vector<std::size_t> site, radix, stride;
    for (auto i : ordered) {
      if (i>=size()) throw std::invalid_argument("Gaussian field: invalid insertion");
      if (site.empty() || site.back()!=i) { site.push_back(i); radix.push_back(2); }
      else ++radix.back();
    }
    std::size_t states=1;
    for (auto r : radix) {
      if (states>(1u<<20)/r) throw std::length_error("Gaussian field: moment table too large");
      stride.push_back(states);
      states*=r;
    }
    std::vector<long double> table(states);
    table[0]=1.;
    for (std::size_t k=1; k<states; ++k) {
      std::size_t i=0;
      while ((k/stride[i])%radix[i]==0) ++i;
      const auto rest=k-stride[i];
      long double sum=mean_[site[i]]*table[rest];
      for (std::size_t j=i; j<site.size(); ++j) {
        const auto multiplicity=(rest/stride[j])%radix[j];
        if (multiplicity) sum+=multiplicity*table[rest-stride[j]]*covariance_(site[i],site[j]);
      }
      table[k]=sum;
    }
    return scalar_detail::finite(table.back());
  }
};

struct ScalarTrajectory {
  std::vector<double> field, momentum;
  double delta_h;
};
struct HmcUpdate {
  bool accepted;
  double probability, delta_h;
  bool divergent;  // arithmetic overflow in proposal
};

// Optional positive reference_m2 enables an exactly integrated Gaussian
// part. In this case the momentum argument lives in whitened coordinates.
// Without it the integrator is ordinary sparse velocity Verlet.
class ScalarHmc {
  using Vector=scalar_detail::Vector;
  ScalarTheory model_;
  std::vector<std::array<std::size_t,2>> edges_;
  Vector source_;
  std::optional<GaussianField> gaussian_;
  double reference_m2_=0;

  long double energy(std::span<const double> phi,std::span<const double> p) const {
    long double sum=0;
    for (auto e : edges_) {
      const long double d=static_cast<long double>(phi[e[0]])-phi[e[1]];
      sum+=.5L*d*d;
    }
    for (std::size_t i=0; i<size(); ++i) {
      const long double x=phi[i];
      sum+=.5L*p[i]*p[i]+(.5L*model_.m2+model_.lambda/24.L*x*x)*x*x-source_[i]*x;
    }
    return sum;
  }

  // Difference the local polynomials before summation. A large linear
  // source can put the minimum many orders of magnitude below the energy
  // change that controls acceptance. H(final)-H(initial) then loses ΔH.
  double energy_change(const Vector& x, const Vector& p, const Vector& y, const Vector& q) const {
    long double change=0;
    for (auto e : edges_) {
      const long double a=static_cast<long double>(x[e[0]])-x[e[1]];
      const long double b=static_cast<long double>(y[e[0]])-y[e[1]];
      change+=.5L*(b-a)*(b+a);
    }
    for (std::size_t i=0; i<size(); ++i) {
      const long double a=x[i], b=y[i], u=p[i], v=q[i];
      long double slope=.5L*model_.m2*(a+b)-source_[i];
      if (model_.lambda!=0) slope+=model_.lambda/24.L*(a+b)*(a*a+b*b);
      change+=(b-a)*slope + .5L*(v-u)*(v+u);
    }
    return scalar_detail::finite(change);
  }

  void kick(const Vector& phi, Vector& p, double h, Vector& g) const {
    if (gaussian_) {
      for (std::size_t i=0; i<size(); ++i) {
        const long double x=phi[i];
        g[i]=scalar_detail::finite(((static_cast<long double>(model_.m2)-reference_m2_)+model_.lambda/6.L*x*x)*x);
      }
      gaussian_->pullback(g);
    } else {
      for (std::size_t i=0; i<size(); ++i) {
        const long double x=phi[i];
        g[i]=scalar_detail::finite((model_.m2+model_.lambda/6.L*x*x)*x-source_[i]);
      }
      for (auto e : edges_) {
        const double d=phi[e[0]]-phi[e[1]];
        g[e[0]]+=d;
        g[e[1]]-=d;
      }
    }
    for (std::size_t i=0; i<size(); ++i) p[i]=scalar_detail::finite(p[i]-h*g[i]);
  }

 public:
  ScalarHmc(const CWComplex& x, ScalarTheory model, Vector source={}, std::optional<double> reference_m2={})
      : model_(model), edges_(x.edges), source_(std::move(source)) {
    scalar_detail::validate(x,source_);
    if (!(std::isfinite(model.m2) && std::isfinite(model.lambda) && model.lambda>=0 &&
          (model.m2>0 || model.lambda>0)))
      throw std::invalid_argument("ScalarHmc: non-normalizable or invalid action");
    if (reference_m2) {
      reference_m2_=*reference_m2;
      gaussian_.emplace(x,reference_m2_,source_);
    }
  }

  std::size_t size() const { return source_.size(); }

  // Deterministic, unflipped proposal. The full interacting energy
  // difference includes the source and the refreshed kinetic energy.
  ScalarTrajectory trajectory(Vector phi, Vector momentum, double length, std::size_t steps) const {
    scalar_detail::validate(phi,size());
    scalar_detail::validate(momentum,size());
    if (!(length>0 && std::isfinite(length) && steps && length/steps>0))
      throw std::invalid_argument("ScalarHmc: positive trajectory length and step count required");
    scalar_detail::finite(energy(phi,momentum));
    const Vector initial_field=phi, initial_momentum=momentum;
    const double h=length/steps;
    const double c=std::cos(h), s=std::sin(h);
    Vector g(size()), q;
    if (gaussian_) q=gaussian_->whiten(phi);
    kick(phi,momentum,.5*h,g);
    for (std::size_t k=0; k<steps; ++k) {
      if (gaussian_) {
        for (std::size_t i=0; i<size(); ++i) {
          const double previous=q[i];
          q[i]=scalar_detail::finite(c*previous+s*momentum[i]);
          momentum[i]=scalar_detail::finite(c*momentum[i]-s*previous);
        }
        phi=gaussian_->unwhiten(q);
      } else {
        for (std::size_t i=0; i<size(); ++i) phi[i]=scalar_detail::finite(phi[i]+h*momentum[i]);
      }
      kick(phi,momentum,k+1==steps ? .5*h : h,g);
    }
    const double delta=energy_change(initial_field,initial_momentum,phi,momentum);
    return {std::move(phi),std::move(momentum),delta};
  }

  HmcUpdate update(Vector& phi, calx::random::Stream& rng, double length, std::size_t steps) const {
    scalar_detail::validate(phi,size());
    Vector p(size());
    for (double& value : p) value=rng.normal();
    scalar_detail::finite(energy(phi,p));  // fail on an invalid starting point
    try {
      auto proposal=trajectory(phi,std::move(p),length,steps);
      const auto dh=proposal.delta_h;
      const double probability=dh<=0 ? 1. : std::exp(-dh);
      const bool accepted=probability==1 || rng.uniform()<probability;
      if (accepted) phi.swap(proposal.field);
      return {accepted,probability,dh,false};
    } catch (const std::overflow_error&) {
      return {false,0.,std::numeric_limits<double>::infinity(),true};
    }
  }
};

}  // namespace physis::field_theory

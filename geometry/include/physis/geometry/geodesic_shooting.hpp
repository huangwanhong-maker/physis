// Local Riemannian two-point boundary problem with simultaneous integration
// of the differential. See geodesic_shooting.md for branch and error limits.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

#include <calx/linalg/cholesky.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/linalg/qr.hpp>

#include "jacobi.hpp"

namespace physis::geometry {

struct ShootingOptions {
  double tolerance=1e-9;                // absolute, in metric length units
  double differential_tolerance=1e-7;   // scaled change of all four Jacobi blocks
  double minimum_rcond=1e-8;
  std::size_t coarse_steps=16;          // compare N and 2N for each candidate
  std::size_t max_refinements=6;
  std::size_t max_iterations=20;
  std::size_t max_backtracks=12;
};

enum class ShootingStatus {
  converged, ill_conditioned, underresolved, iteration_limit, no_descent
};

namespace shooting_detail {
using jacobi_detail::check;
using jacobi_detail::product;

template<std::size_t n>
inline Point<n> difference(Point<n> x, const Point<n>& y) {
  for (std::size_t i=0; i<n; ++i) x[i]-=y[i];
  check(x);
  return x;
}

// Upper triangular coframe U, so ||U v||_2² = g(v,v).
template<std::size_t n>
inline Tensor2<n> coframe(const Tensor2<n>& g) {
  calx::linalg::Matrix a(n);
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) a(i,j)=g[i][j];
  const auto f=calx::linalg::cholesky(a);
  if (!f.positive_definite)
    throw std::domain_error("shoot_geodesic: expected a positive definite metric");
  Tensor2<n> u{};
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=i; j<n; ++j) u[i][j]=f.l(j,i);
  check(u);
  return u;
}

// A path can cross an invalid region and exit with two valid endpoints.
// Check the signature at every sampled stage.
template<MetricField M>
struct Riemannian {
  static constexpr std::size_t n=M::n;
  const M& base;
  template<class T>
  Matrix<T,n> operator()(const std::array<T,n>& x) const {
    const auto m=base(x);
    Tensor2<n> g{};
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<n; ++j) g[i][j]=calx::differentiation::value(m[i][j]);
    (void)coframe(g);
    return m;
  }
};

template<std::size_t n>
inline double norm(const Tensor2<n>& coframe, const Point<n>& x) {
  double sum=0;
  for (auto v : jacobi_detail::apply(coframe,x)) sum=std::hypot(sum,v);
  check(sum);
  return sum;
}

template<std::size_t n>
inline double gap(const Tensor2<n>& a, const Tensor2<n>& b) {
  double d=0;
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) d=std::hypot(d,a[i][j]-b[i][j]);
  check(d);
  return d;
}

// Singular values from the symmetric dilation [0 M; M^T 0]. Avoid
// forming M^T M, whose eigenvalues square the condition number.
template<std::size_t n>
inline std::pair<double,double> stretches(const Tensor2<n>& m) {
  double scale=0;
  for (const auto& row : m) for (auto x : row) scale=std::max(scale,std::abs(x));
  if (!scale) return {0.,0.};
  calx::linalg::Matrix a(2*n);
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) a(i,j+n)=a(j+n,i)=m[i][j]/scale;
  const auto ev=calx::linalg::symmetric_eigen(a).values;
  const double low=scale*std::max(0.,.5*(ev[n]-ev[n-1]));
  const double high=scale*.5*(ev.back()-ev.front());
  check(low);
  check(high);
  return {low,high};
}

// Solve B w = z in orthonormal coordinates. M = U_y B U_x^{-1}.
template<std::size_t n>
inline Point<n> correction(const Tensor2<n>& m, const Tensor2<n>& inv_x,
                           const Tensor2<n>& y, const Point<n>& z) {
  calx::linalg::Rectangular a(n,n);
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) a(i,j)=m[i][j];
  const auto qr=calx::linalg::qr(std::move(a));
  if (qr.rank!=n) throw std::domain_error("shoot_geodesic: rank-deficient endpoint differential");
  const auto w=calx::linalg::least_squares(qr,jacobi_detail::apply(y,z));
  Point<n> u{};
  std::copy(w.begin(),w.end(),u.begin());
  return jacobi_detail::apply(inv_x,u);
}
}  // namespace shooting_detail

template<std::size_t n>
struct GeodesicVariation {
  Point<n> initial_velocity{},final_velocity{};  // coordinate variations
  std::optional<double> length;                // undefined at a zero-length shot
};

template<std::size_t n>
struct GeodesicShot {
  ShootingStatus status=ShootingStatus::iteration_limit;
  JacobiFlow<n> flow{};          // finer ray on [0,1]
  double length=0;              // initial speed
  double residual=0;            // endpoint mismatch in the target coframe
  double endpoint_gap=0,velocity_gap=0,differential_gap=0;
  double minimum_stretch=0,maximum_stretch=0;
  std::size_t steps=0,iterations=0,backtracks=0,refinements=0;

  bool converged() const { return status==ShootingStatus::converged; }

  // Differentiate the chosen local branch with moving endpoints.
  GeodesicVariation<n> variation(const Point<n>& dx,const Point<n>& dy) const {
    using namespace shooting_detail;
    if (!converged()) throw std::logic_error("shoot_geodesic: no resolved branch");
    const auto ix=inverse(coframe(flow.initial_metric)),y=coframe(flow.final_metric);
    const auto m=product(y,product(flow.B,ix));
    const auto w=correction(m,ix,y,difference(dy,jacobi_detail::apply(flow.A,dx)));
    GeodesicVariation<n> v;
    v.initial_velocity=difference(w,jacobi_detail::apply(flow.initial_connection,dx));
    const auto end=flow.propagate(dx,w);
    v.final_velocity=difference(end.rate,jacobi_detail::apply(flow.final_connection,dy));
    if (length>0.) {
      v.length=(contract(flow.final_metric,flow.velocity,dy)-
                contract(flow.initial_metric,flow.initial_velocity,dx))/length;
      check(*v.length);
    }
    return v;
  }
};

// The initial guess selects a local branch. A wrapping coordinate must
// already have been lifted to the desired chart. No global shortest-path
// or cut-locus search is performed.
template<MetricField M>
inline GeodesicShot<M::n> shoot_geodesic(const M& metric, const Point<M::n>& start,
                                        const Point<M::n>& target, Point<M::n> guess,
                                        const ShootingOptions& options={}) {
  using namespace shooting_detail;
  constexpr std::size_t n=M::n;
  const auto& o=options;
  if (!o.coarse_steps || !std::isnormal(o.tolerance) || o.tolerance<=0 ||
      !(o.differential_tolerance>0 && o.differential_tolerance<1.) ||
      !(o.minimum_rcond>=64.*std::numeric_limits<double>::epsilon() && o.minimum_rcond<1.) ||
      o.max_refinements>=std::numeric_limits<std::size_t>::digits-1 ||
      o.coarse_steps>(std::numeric_limits<std::size_t>::max()>>(o.max_refinements+1)))
    throw std::invalid_argument("shoot_geodesic: invalid tolerances or step budget");
  const auto x=coframe(levi_civita(metric,start).g);
  const auto ix=inverse(x),y=coframe(levi_civita(metric,target).g);
  check(ix);
  auto shoot=[&](const Point<n>& v,std::size_t steps) {
    return jacobi_flow(Riemannian<M>{metric},start,v,1.,steps);
  };
  auto mismatch=[&](const JacobiFlow<n>& ray) { return norm(y,difference(target,ray.position)); };
  auto change_basis=[&](const Tensor2<n>& block) { return product(y,product(block,ix)); };

  GeodesicShot<n> r;
  r.steps=2*o.coarse_steps;
  auto coarse=shoot(guess,r.steps/2);
  r.flow=shoot(guess,r.steps);
  for (;;) {
    r.length=norm(x,guess);
    r.residual=mismatch(r.flow);
    r.endpoint_gap=norm(y,difference(r.flow.position,coarse.position));
    r.velocity_gap=norm(y,difference(r.flow.velocity,coarse.velocity));
    const auto m=change_basis(r.flow.B);
    const double b_gap=gap(m,change_basis(coarse.B));
    r.differential_gap=std::max({b_gap,
      gap(change_basis(r.flow.A),change_basis(coarse.A)),
      gap(change_basis(r.flow.C),change_basis(coarse.C)),
      gap(change_basis(r.flow.D),change_basis(coarse.D))});
    const auto [small,large]=stretches(m);
    r.minimum_stretch=small;
    r.maximum_stretch=large;
    const double scale=std::max(1.,large);
    const double floor=scale*o.minimum_rcond;
    // Resolve the differential before diagnosing a singular endpoint.
    if (small<=floor && b_gap<=.25*floor) {
      r.status=ShootingStatus::ill_conditioned;
      return r;
    }
    const double threshold=o.tolerance*std::min(1.,small);
    const bool closed=r.residual<=threshold;
    const bool unresolved=small<=floor+4.*b_gap ||
      (closed && (r.endpoint_gap>threshold || r.velocity_gap>o.tolerance ||
                  r.differential_gap>o.differential_tolerance*std::min(1.,small)));
    if (unresolved) {
      if (r.refinements==o.max_refinements) {
        r.status=ShootingStatus::underresolved;
        return r;
      }
      ++r.refinements;
      r.steps*=2;
      coarse=r.flow;
      r.flow=shoot(guess,r.steps);
      continue;
    }
    if (closed) {
      r.status=ShootingStatus::converged;
      return r;
    }
    if (r.iterations==o.max_iterations) {
      r.status=ShootingStatus::iteration_limit;
      return r;
    }
    const auto update=correction(m,ix,y,difference(target,r.flow.position));
    double alpha=1.;
    for (std::size_t k=0;; ++k) {
      Point<n> candidate{};
      for (std::size_t i=0; i<n; ++i) candidate[i]=guess[i]+alpha*update[i];
      try {
        const auto trial=shoot(candidate,r.steps);
        if (mismatch(trial)<(1.-1e-4*alpha)*r.residual) {
          coarse=shoot(candidate,r.steps/2);
          guess=candidate;
          r.flow=trial;
          ++r.iterations;
          break;
        }
      } catch (const std::domain_error&) {
        // The trial can leave the chart even when the accepted ray stays inside.
      } catch (const std::overflow_error&) {
        // Try a shorter update if the trial ray is unrepresentable.
      }
      if (k==o.max_backtracks || alpha<=std::numeric_limits<double>::epsilon()) {
        r.status=ShootingStatus::no_descent;
        return r;
      }
      alpha*=.5;
      ++r.backtracks;
    }
  }
}

}  // namespace physis::geometry

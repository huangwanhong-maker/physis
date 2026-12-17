// The growth of small departures from homogeneity under gravity, to second order, and the collapse of a sphere
// (Peebles 1980, The Large-Scale Structure of the Universe, §10–11 and 19; Bouchet et al. 1995, A&A 296, 575;
// Lahav et al. 1991, MNRAS 251, 128; Eke, Cole and Frenk 1996, MNRAS 282, 263).
//
// Linear theory. Matter without pressure, of density Ω_m(a) in units of the critical density, among fluids that
// stay smooth, has δ = D(a) δ₀ with, a prime being d/d ln a,
//
//   D″ + (2 + d ln H/d ln a) D′ = (3/2) Ω_m(a) D.                                                     (1)
//
// In an early age of light the growing solution is D ∝ 1 + (3/2) a/a_eq (Mészáros 1974), from which (1) is
// started; without light it is D ∝ a. D is kept both ways: `factor` is one today, `raw` is
// a + (2/3) a_eq in the ages of light and of matter, so that it tends to a. f = d ln D/d ln a is the growth rate, near Ω_m(a)^{0.55} (Linder 2005). With
// matter, curvature and a cosmological constant alone, Heath (1977) has
//
//   D = (5/2) Ω_m E(a) ∫₀^a da′/(a′E(a′))³.                                                           (2)
//
// Second order. The displacement of second order grows as D₂ with D₂″ + (2 + …) D₂′ = (3/2) Ω_m(a) (D₂ − D²),
// D₂ = −(3/7) D² in a universe of matter alone (Bouchet et al. 1995), here normalised with `factor`.
//
// A sphere. In a flat universe of matter and a cosmological constant, a sphere a little denser than the rest
// obeys ṙ² = 1/r + ω r² − κ against ȧ² = 1/a + ω a² (time in 1/(H₀√Ω_m), ω = Ω_Λ/Ω_m, the scale factor one at
// the collapse): early, its density contrast is δ = (3/5) κ a. It turns round at the least root of
// ωr³ − κr + 1 = 0 and collapses at twice that time,
//
//   t_c = 2 ∫₀^{r_ta} dr/√(1/r + ωr² − κ) = 4 ∫₀^{π/2} r_ta sin²θ dθ/√(κ − ω(r² + r r_ta + r_ta²)), r = r_ta sin²θ. (3)
//
// κ follows from t_c = age. Then the linear theory's contrast at the collapse is δ_c = (3/5) κ D, (3/20)(12π)^{2/3}
// = 1.686 in a universe of matter alone; and the sphere comes to rest at the radius r_v where the virial theorem
// holds with the energy it had at its turning, 2ηx³ − (2 + η)x + 1 = 0 with x = r_v/r_ta, η = 2ω r_ta³ (Lahav et
// al. 1991), at a density Δ = r_v⁻³ times the mean, 18π² = 177.7 with matter alone.
//
// Units: pure numbers.
//
// Checks: tests/check_growth.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/approximation/spline.hpp>
#include <calx/integrators/dop853.hpp>
#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/gravitation/universe.hpp>

namespace physis::gravitation {

// The growth of matter among the fluids of a universe. `omega_matter` is the matter that gathers (pressureless);
// the other fluids are taken as smooth.
class Growth {
 public:
  Growth(const Universe& u, double omega_matter, double a_last = 1) : u_(u), omega_(omega_matter) {
    if (!(omega_matter > 0)) throw std::invalid_argument("Growth: matter that gathers");
    // where light and matter were equal: the fluids with w ≥ 1/4 at the beginning count as light
    double light = 0;
    const double early = 1e-12;
    for (const auto& f : u.fluids()) if (f.w(early) > 0.25) light += f.density(early) * early * early * early * early;
    const double equal = light / omega_matter;
    const double first = equal > 0 ? std::min(1e-4 * equal, 1e-7) : 1e-10;  // curvature and the rest count for this much there
    const double l0 = std::log(first), l1 = std::log(a_last);
    const int n = std::max(200, static_cast<int>(std::ceil((l1 - l0) / 0.02)));
    std::vector<double> x(n + 1), d(n + 1), r(n + 1), d2(n + 1), r2(n + 1);
    for (int i = 0; i <= n; i++) x[i] = l0 + (l1 - l0) * i / n;
    // D = a + (2/3) a_eq, so that D → a in the matter age
    // (in the age of light the second order starts from nothing)
    calx::integrators::Vec<4> y{first + 2.0 / 3 * equal, first, equal > 0 ? 0 : -3.0 / 7 * first * first, equal > 0 ? 0 : -6.0 / 7 * first * first};
    d[0] = y[0]; r[0] = y[1]; d2[0] = y[2]; r2[0] = y[3];
    const auto rhs = [&](double l, const calx::integrators::Vec<4>& v, calx::integrators::Vec<4>& dv) {
      const double a = std::exp(l), drag = 2 + u_.expansion_slope(a), source = 1.5 * omega_ / (a * a * a * u_.expansion_squared(a));
      dv[0] = v[1];
      dv[1] = source * v[0] - drag * v[1];
      dv[2] = v[3];
      dv[3] = source * (v[2] - v[0] * v[0]) - drag * v[3];
    };
    int next = 1;
    calx::integrators::Dop853Options o;
    o.relative = 1e-12;
    o.absolute = 1e-14 * first;
    calx::integrators::dop853<4>(rhs, l0, y, l1, o, [&](const auto& step) {
      while (next <= n && x[next] <= step.t1 + 1e-14) {
        const auto v = x[next] >= step.t1 ? step.x1 : step.at(x[next]);
        d[next] = v[0]; r[next] = v[1]; d2[next] = v[2]; r2[next] = v[3];
        next++;
      }
      return true;
    });
    first_ = l0;
    last_ = l1;
    d_ = calx::approximation::Spline(x, d);
    r_ = calx::approximation::Spline(x, r);
    d2_ = calx::approximation::Spline(x, d2);
    r2_ = calx::approximation::Spline(x, r2);
    today_ = a_last >= 1 ? d_(0.0) : d_(l1);
  }

  double raw(double a) const { return d_(at(a)); }                // → a in the matter age
  double factor(double a) const { return raw(a) / today_; }       // one today
  double rate(double a) const { return r_(at(a)) / raw(a); }      // f = d ln D/d ln a
  double second(double a) const { return d2_(at(a)) / (today_ * today_); }  // D₂, with `factor`
  double second_rate(double a) const { return r2_(at(a)) / d2_(at(a)); }    // d ln D₂/d ln a
  double matter_share(double a) const { return omega_ / (a * a * a * u_.expansion_squared(a)); }
  double first() const { return std::exp(first_); }

 private:
  Universe u_;
  double omega_ = 0, first_ = 0, last_ = 0, today_ = 1;
  calx::approximation::Spline d_, r_, d2_, r2_;

  double at(double a) const {
    const double l = std::log(a);
    if (l > last_ && l < last_ + 1e-12) return last_;
    return l;
  }
};

// Heath's integral (2), normalised to a early: matter, curvature and a cosmological constant alone.
inline double heath_growth(double omega_matter, double omega_lambda, double a) {
  const double k = 1 - omega_matter - omega_lambda;
  // in s = √a: (aE)⁻³ da = 2 s⁴ ds/(Ω_m + Ω_k s² + Ω_Λ s⁶)^{3/2}
  const double i = calx::quadrature::integrate([&](double s) { const double q = omega_matter + k * s * s + omega_lambda * std::pow(s, 6); return 2 * s * s * s * s / (q * std::sqrt(q)); }, 0, std::sqrt(a), 0, 1e-14).value;
  return 2.5 * omega_matter * std::sqrt(omega_matter / (a * a * a) + k / (a * a) + omega_lambda) * i;
}

struct SphericalCollapse {
  double linear_contrast = 0;      // δ_c, the linear theory's contrast at the collapse
  double virial_over_mean = 0;     // the density at rest over the mean density of matter at the collapse
  double virial_over_critical = 0; // and over the critical density then
  double turnaround_contrast = 0;  // the density over the mean at the turning
  double radius_ratio = 0;         // r_v/r_ta
};

// A sphere collapsing in a flat universe of matter and a cosmological constant when matter's share is `omega`.
inline SphericalCollapse spherical_collapse(double omega) {
  if (!(omega > 0) || omega > 1) throw std::domain_error("spherical_collapse: matter's share lies in (0, 1]");
  const double w = (1 - omega) / omega;
  const auto age = [&](double a) { const double x = std::sqrt(w) * std::pow(a, 1.5); return x < 1e-5 ? 2.0 / 3 * std::pow(a, 1.5) * (1 - x * x / 6) : 2 / (3 * std::sqrt(w)) * std::asinh(x); };
  const auto turning = [&](double k) {
    double r = 1 / k;
    for (int i = 0; i < 200; i++) { const double f = w * r * r * r - k * r + 1, d = 3 * w * r * r - k, step = f / d; r -= step; if (std::fabs(step) < 1e-16 * r) break; }
    return r;
  };
  const auto time = [&](double k) {
    const double m = turning(k);
    return 4 * calx::quadrature::integrate([&](double q) { const double s = std::sin(q), r = m * s * s; return m * s * s / std::sqrt(k - w * (r * r + r * m + m * m)); }, 0, std::numbers::pi / 2, 0, 1e-13).value;
  };
  const double least = 3 * std::cbrt(w / 4), want = age(1);
  // without the constant κ = (π/t_c)^{2/3}; with it κ is larger, and above the least that lets it turn
  double lo = least + 1e-12 * (1 + least), hi = least + std::pow(std::numbers::pi / want, 2.0 / 3) + 1;
  while (time(hi) > want) hi = least + 2 * (hi - least);
  const double k = calx::solvers::brent([&](double v) { return time(v) / want - 1; }, lo, hi, 1e-15).x;
  const double m = turning(k), eta = 2 * w * m * m * m;
  // the root near one half
  const double x = eta == 0 ? 0.5 : calx::solvers::brent([&](double v) { return 2 * eta * v * v * v - (2 + eta) * v + 1; }, 0, 0.5, 1e-16).x;
  SphericalCollapse out;
  out.linear_contrast = 0.6 * k * heath_growth(omega, 1 - omega, 1);
  out.radius_ratio = x;
  out.virial_over_mean = std::pow(x * m, -3);
  out.virial_over_critical = omega * out.virial_over_mean;
  const double a_ta = calx::solvers::brent([&](double a) { return age(a) / want - 0.5; }, 0.1, 1, 1e-15).x;
  out.turnaround_contrast = std::pow(a_ta / m, 3);
  return out;
}

}  // namespace physis::gravitation

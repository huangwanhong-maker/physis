// Checks of adiabatic pumping (pumping.hpp).
//
// - The three-state switch of Arrhenius rates with energies (0, A₁, A₂) and barriers B₀ + αA₁, B₀ + αA₂, B₀
//   (α = 0.8): every frozen chain is in detailed balance (static current zero to rounding); at the origin the
//   connection through the edge 0 → 1 is (−1/9, 0) and the curvature α/27, closed forms derived by hand (the
//   manuscript's Kirchhoff formula A = w₁₂ dπ₁ − w₂₀ dπ₀ gives the same), within 10⁻⁷.
// - Round a circle of radius ½ about the origin, the exact master equation's charge per period approaches the
//   geometric charge as 1/T (the order from T = 400 and 800 within 0.15 of 1), and Richardson's extrapolation
//   from T = 400, 800 and 1600 (the terms in 1/T and 1/T² removed) equals ∮ A·dλ within 2·10⁻⁵ of its value.
// - Stokes: ∮ A·dλ equals the integral of the curvature over the disc (Gauss–Legendre in r, trapezoid in θ)
//   within 10⁻⁶.
// - The loop run backwards: the exact master equation's extrapolated charge is −∮ A·dλ within 2·10⁻⁵ relative.
// - A loop that encloses no area (a segment run forward and back): ∮ A·dλ = 0 within the rounding of the
//   tangent's central difference (10⁻¹⁰), and the master
//   equation's extrapolated charge vanishes within 10⁻⁵.
// - The no-pumping theorem on a four-state network with two cycles: with the barriers fixed and the energies
//   varied, the curvature vanishes at five points (within 10⁻⁶) and the master equation's extrapolated charge
//   within 10⁻⁵; with the energies fixed and the barriers varied, the connection is zero (within 10⁻⁹); with both
//   varied, the curvature is not zero.
// - A driven ring (a cycle affinity 1.5 at every λ): the charge per period less T times the loop's mean static
//   current extrapolates to ∮ A·dλ within 10⁻⁴ relative.

#include <physis/chemistry/pumping.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <numbers>
#include <vector>

namespace pc = physis::chemistry;
using calx::linalg::Matrix;

namespace {

constexpr double inf = std::numeric_limits<double>::infinity();

pc::RateFamily switch3(double alpha, double B0 = 1.2) {
  return [=](std::span<const double> l) {
    const std::vector<double> E{0.0, l[0], l[1]};
    Matrix B(3);
    B(0, 1) = B(1, 0) = B0 + alpha * l[0];
    B(1, 2) = B(2, 1) = B0 + alpha * l[1];
    B(2, 0) = B(0, 2) = B0;
    return pc::arrhenius_rates(E, B);
  };
}

pc::Loop circle(double radius, bool backwards = false) {
  return [=](double s) {
    const double a = 2 * std::numbers::pi * (backwards ? -s : s);
    return pc::Parameters{radius * std::cos(a), radius * std::sin(a)};
  };
}

// Q(T) at T = 400, 800 and 1600, and Richardson's extrapolation (8Q(1600) − 6Q(800) + Q(400))/3, which removes
// the terms in 1/T and 1/T²; `dyn` is subtracted as T·dyn.
struct Extrapolated {
  double limit, order;
};
Extrapolated extrapolate(const pc::RateFamily& k, const pc::Loop& loop, pc::Edge e, double target, double dyn = 0) {
  const double q4 = pc::cycle_charge(k, loop, e, 400, 2000, 3).charge - 400 * dyn;
  const double q8 = pc::cycle_charge(k, loop, e, 800, 4000, 2).charge - 800 * dyn;
  const double q16 = pc::cycle_charge(k, loop, e, 1600, 8000, 2).charge - 1600 * dyn;
  return {(8 * q16 - 6 * q8 + q4) / 3, std::log2(std::fabs(q4 - target) / std::fabs(q8 - target))};
}

// Gauss–Legendre nodes and weights on [−1, 1] by Newton's method on P_n.
void gauss_legendre(std::size_t n, std::vector<double>& x, std::vector<double>& w) {
  x.assign(n, 0), w.assign(n, 0);
  for (std::size_t i = 0; i < n; i++) {
    double z = std::cos(std::numbers::pi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5)), dp = 0;
    for (int it = 0; it < 100; it++) {
      double p0 = 1, p1 = z;
      for (std::size_t k = 2; k <= n; k++) {
        const double p2 = ((2.0 * static_cast<double>(k) - 1) * z * p1 - (static_cast<double>(k) - 1) * p0) / static_cast<double>(k);
        p0 = p1, p1 = p2;
      }
      dp = static_cast<double>(n) * (z * p1 - p0) / (z * z - 1);
      const double dz = p1 / dp;
      z -= dz;
      if (std::fabs(dz) < 1e-15) break;
    }
    x[i] = z, w[i] = 2 / ((1 - z * z) * dp * dp);
  }
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const double alpha = 0.8;
  const auto k = switch3(alpha);
  const pc::Edge e01{0, 1};

  // ---- the three-state switch at the origin -----------------------------------------------------------------------------------
  {
    double worst = 0;
    for (double a1 : {-0.7, 0.0, 0.4})
      for (double a2 : {-0.3, 0.2, 0.9}) worst = std::max(worst, std::fabs(pc::static_current(k, std::vector<double>{a1, a2}, e01)));
    s.check("pumping: the switch's frozen chains carry no static current", worst, 1e-15);
    const std::vector<double> origin{0.0, 0.0};
    const auto A = pc::pumping_connection(k, origin, e01);
    s.check("pumping: connection at the origin A = (−1/9, 0)", std::hypot(A[0] + 1.0 / 9, A[1]), 1e-9);
    s.check("pumping: curvature at the origin F₁₂ = α/27", pc::pumping_curvature(k, origin, e01) - alpha / 27, 1e-7);
  }

  // ---- the circle: the slow limit, Stokes, reversal ---------------------------------------------------------------------------
  const double rho = 0.5;
  const double Qg = pc::geometric_charge(k, circle(rho), e01);
  {
    const auto X = extrapolate(k, circle(rho), e01, Qg);
    s.check("pumping: the master equation's charge approaches ∮A·dλ as 1/T (order − 1)", X.order - 1, 0.15);
    s.check("pumping: Richardson's extrapolation of the charge = ∮A·dλ (relative)", (X.limit - Qg) / Qg, 2e-5);
    std::vector<double> xr, wr;
    gauss_legendre(10, xr, wr);
    double surface = 0;
    const std::size_t nt = 24;
    for (std::size_t i = 0; i < xr.size(); i++) {
      const double r = 0.5 * rho * (xr[i] + 1);
      for (std::size_t j = 0; j < nt; j++) {
        const double th = 2 * std::numbers::pi * static_cast<double>(j) / nt;
        surface += 0.5 * rho * wr[i] * (2 * std::numbers::pi / nt) * r * pc::pumping_curvature(k, std::vector<double>{r * std::cos(th), r * std::sin(th)}, e01);
      }
    }
    s.check("pumping: Stokes, ∮A·dλ = ∬F over the disc", Qg - surface, 1e-6);
    const auto R = extrapolate(k, circle(rho, true), e01, -Qg);
    s.check("pumping: reversed, the extrapolated charge is −∮A·dλ (relative)", (R.limit + Qg) / Qg, 2e-5);
  }

  // ---- a loop enclosing no area ------------------------------------------------------------------------------------------------
  {
    const pc::Loop segment = [&](double t) {
      const double a = std::sin(2 * std::numbers::pi * t);
      return pc::Parameters{rho * a, 0.5 * rho * a};
    };
    s.check("pumping: a segment run forward and back, ∮A·dλ = 0", pc::geometric_charge(k, segment, e01), 1e-10);
    s.check("pumping: and the master equation's extrapolated charge vanishes", extrapolate(k, segment, e01, 0.0).limit, 1e-5);
  }

  // ---- the no-pumping theorem on a network with two cycles ---------------------------------------------------------------------
  {
    const auto four = [](double bE, double bB) -> pc::RateFamily {
      return [=](std::span<const double> l) {
        const std::vector<double> E{0.0, bE * l[0], bE * l[1], bE * (0.3 * l[0] - 0.2 * l[1]) + 0.1};
        Matrix B(4);
        for (std::size_t i = 0; i < 4; i++)
          for (std::size_t j = 0; j < 4; j++) B(i, j) = i == j ? 0 : inf;
        const auto set = [&](std::size_t i, std::size_t j, double v) { B(i, j) = B(j, i) = v; };
        set(0, 1, 1.0 + bB * 0.7 * l[0]);
        set(1, 2, 1.4 + bB * 0.5 * l[1]);
        set(2, 3, 0.8 - bB * 0.4 * l[0]);
        set(3, 0, 1.1);
        set(0, 2, 1.3 + bB * 0.6 * l[1]);
        return pc::arrhenius_rates(E, B);
      };
    };
    const auto energies_only = four(1, 0), barriers_only = four(0, 1), both = four(1, 1);
    double worstF = 0, worstA = 0, bothF = 0;
    const std::vector<std::vector<double>> points{{0, 0}, {0.3, -0.2}, {-0.5, 0.4}, {0.8, 0.7}, {-0.6, -0.9}};
    for (const auto& p : points) {
      worstF = std::max(worstF, std::fabs(pc::pumping_curvature(energies_only, p, e01)));
      const auto A = pc::pumping_connection(barriers_only, p, e01);
      worstA = std::max(worstA, std::hypot(A[0], A[1]));
      bothF = std::max(bothF, std::fabs(pc::pumping_curvature(both, p, e01)));
    }
    s.check("pumping: energies varied, barriers fixed: no curvature", worstF, 1e-6);
    s.check("pumping: and the master equation's extrapolated charge vanishes", extrapolate(energies_only, circle(rho), e01, 0.0).limit, 1e-5);
    s.check("pumping: barriers varied, energies fixed: no connection", worstA, 1e-9);
    s.require("pumping: both varied: curvature", bothF > 1e-3, calx::verification::exponential(bothF));
  }

  // ---- a driven ring: the dynamic part ------------------------------------------------------------------------------------------
  {
    const auto driven = [&](std::span<const double> l) {
      Matrix r = k(l);
      r(0, 1) *= std::exp(1.5);  // a cycle affinity 1.5 at every λ
      return r;
    };
    const double dyn = pc::dynamic_current(driven, circle(rho), e01);
    const double Qd = pc::geometric_charge(driven, circle(rho), e01);
    const auto X = extrapolate(driven, circle(rho), e01, Qd, dyn);
    s.require("pumping: the driven ring carries a static current", dyn > 1e-3, calx::verification::exponential(dyn));
    s.check("pumping: charge − T·J̄ extrapolates to ∮A·dλ (relative)", (X.limit - Qd) / Qd, 1e-4);
  }
  return s.done();
}

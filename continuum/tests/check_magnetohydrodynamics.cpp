// Checks of magnetohydrodynamics.hpp.
//
// - μ₀ is CODATA 2018's (1 + 5.5 × 10⁻¹⁰) 4π × 10⁻⁷ N A⁻² (2e−11, the rounding of its twelve digits).
// - An independent method: the eigenvalues of the 3 × 3 matrix of linearised ideal MHD,
//   M = (c_s² + v_A²) k kᵀ + (k·v_A)² I − (k·v_A)(k v_Aᵀ + v_A kᵀ), equal the closed-form ω² of the slow, Alfvén
//   and fast branches at nine angles and three ratios c_s/v_A (1e−12 relative to k²(v_A² + c_s²)).
// - The branches' limits: along the field the Alfvén speed and the sound speed (fast the larger, slow the
//   smaller), across it √(v_A² + c_s²) and zero (1e−14 relative), and ω_s ≤ ω_A ≤ ω_f at every angle.
// - A density jump on a field line reflects with (√ρ₁ − √ρ₂)/(√ρ₁ + √ρ₂) (1e−15).
// - A uniform line-tied line has the eigenfrequencies nπ v_A/L (1e−10 relative), and its transit time is L/v_A.
// - A line of two densities, tied at both ends: every eigenfrequency found from the propagator satisfies the
//   independent condition Z₁ cos(k₁L₁) sin(k₂L₂) + Z₂ sin(k₁L₁) cos(k₂L₂) = 0 (1e−9 of Z₁ + Z₂), and there are as
//   many below ω as the uniform line of the same transit time has, within one.
// - The Harris sheet's Δ'a = 2(1/(ka) − ka) against the outer equation ψ'' = (k² − 2 sech² x)ψ integrated by RK4
//   from x = 30 inward (1e−8 relative, RK4's error at h = 10⁻³) at ka = 0.3, 0.5, 0.8 and 1.5.
// - Sweet–Parker: the sheet computed from S and Ohm's law also balances the flux, v_in L = v_A δ (1e−14 relative).
// - The classical Rutherford island integrated by RK4 equals w_s + (w₀ − w_s) e^{−k_R α t} (1e−10 relative).
// - The bootstrap-driven island: the zeros of the bracket found by scanning are the closed-form threshold and
//   saturated widths (1e−12 relative), the first unstable and the second stable.
// - The lead time by quadrature equals the time RK4 takes to grow the same island from w₁ to w₂, the last step
//   cut to land on w₂ (1e−8 relative), and it is NaN when the island saturates below w₂.

#include <physis/continuum/magnetohydrodynamics.hpp>
#include <physis/dynamics/flows.hpp>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/solvers/roots.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

using namespace physis::continuum;

namespace {

// The time to grow from w1 to w2 at dw/dt = rate(w) by RK4 with step h, the last step cut by Brent to land on w2.
template <class Rate>
double rk4_time(Rate rate, double w1, double w2, double h) {
  auto f = [&](double, const physis::dynamics::State& x, physis::dynamics::State& dx) { dx[0] = rate(x[0]); };
  physis::dynamics::State x{w1};
  double t = 0;
  while (true) {
    auto y = x;
    physis::dynamics::rk4_step(f, t, y, h);
    if (y[0] >= w2) {
      const double s = calx::solvers::brent([&](double s) {
        auto z = x;
        physis::dynamics::rk4_step(f, t, z, s);
        return z[0] - w2;
      }, 0.0, h, 1e-16).x;
      return t + s;
    }
    x = y, t += h;
  }
}

}  // namespace

int main() {
  calx::verification::Suite s;

  s.check("μ₀ / (4π × 10⁻⁷) − 1 = 5.5e−10 (CODATA 2018)", vacuum_permeability / (4e-7 * std::numbers::pi) - 1 - 5.5e-10, 2e-11);

  // Closed-form branches against the eigenvalues of the linearised wave matrix.
  {
    double worst = 0;
    bool ordered = true;
    const double vA = 1.0e6, k = 3.0;
    for (double ratio : {0.3, 1.0, 2.5}) {
      const double cs = ratio * vA;
      for (int a = 0; a <= 8; a++) {
        const double theta = std::numbers::pi * a / 16.0;
        const std::array<double, 3> kv{k * std::sin(theta), 0.0, k * std::cos(theta)}, va{0.0, 0.0, vA};
        const double kva = kv[0] * va[0] + kv[1] * va[1] + kv[2] * va[2];
        calx::linalg::Matrix M(3);
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++)
            M(i, j) = (cs * cs + vA * vA) * kv[i] * kv[j] + (i == j ? kva * kva : 0.0) - kva * (kv[i] * va[j] + va[i] * kv[j]);
        const auto e = calx::linalg::symmetric_eigen(M).values;  // ascending: slow², Alfvén², fast²
        const auto p = phase_speeds(vA, cs, theta);
        std::array<double, 3> closed{k * k * p.slow * p.slow, k * k * p.alfven * p.alfven, k * k * p.fast * p.fast};
        std::sort(closed.begin(), closed.end());
        const double scale = k * k * (vA * vA + cs * cs);
        for (int i = 0; i < 3; i++) worst = std::max(worst, std::fabs(e[std::size_t(i)] - closed[std::size_t(i)]) / scale);
        if (!(p.slow <= p.alfven * (1 + 1e-15) && p.alfven <= p.fast * (1 + 1e-15))) ordered = false;
      }
    }
    s.check("ω² of slow, Alfvén and fast against the wave matrix's eigenvalues (relative)", worst, 1e-12);
    s.require("ω_s ≤ ω_A ≤ ω_f at every angle and ratio", ordered);
  }
  {
    const double vA = 2.0e5, cs = 3.0e5;
    const auto along = phase_speeds(vA, cs, 0.0), across = phase_speeds(vA, cs, std::numbers::pi / 2);
    const double err = std::max({std::fabs(along.alfven - vA) / vA, std::fabs(along.fast - cs) / cs, std::fabs(along.slow - vA) / vA,
                                 std::fabs(across.fast - std::hypot(vA, cs)) / cs, across.slow / cs, across.alfven / cs});
    s.check("limits: along B v_A and c_s, across B √(v_A² + c_s²) and 0 (relative)", err, 1e-14);
  }

  // A field line.
  {
    const double B = 2.0, r1 = 1e-7, r2 = 4e-9;
    const auto a = alfven_segment(1.0, r1, B), b = alfven_segment(1.0, r2, B);
    s.check("a density jump reflects with (√ρ₁ − √ρ₂)/(√ρ₁ + √ρ₂)",
            interface_reflection(a.impedance(), b.impedance()) - (std::sqrt(r1) - std::sqrt(r2)) / (std::sqrt(r1) + std::sqrt(r2)), 1e-15);
  }
  {
    const double B = 0.5, rho = 2e-10, L = 3.0e7;
    const std::vector<double> lengths{L}, dens{rho};
    const auto line = alfven_line(lengths, dens, B);
    const double vA = alfven_speed(B, rho);
    const auto w = eigenfrequencies(line, End::fixed, End::fixed, 10.5 * std::numbers::pi * vA / L);
    double worst = w.size() == 10 ? 0.0 : 1.0;
    for (std::size_t n = 0; n < w.size() && n < 10; n++) worst = std::max(worst, std::fabs(w[n] / (double(n + 1) * std::numbers::pi * vA / L) - 1));
    worst = std::max(worst, std::fabs(alfven_transit_time(line) * vA / L - 1));
    s.check("uniform line-tied line: ω_n = nπv_A/L for n ≤ 10, transit L/v_A (relative)", worst, 1e-10);
  }
  {
    const double B = 0.1;
    const std::vector<double> lengths{2.0e6, 5.0e6}, dens{1e-11, 3e-13};
    const auto line = alfven_line(lengths, dens, B);
    const double T = alfven_transit_time(line);
    const double omega_max = 40 * std::numbers::pi / T;
    const auto w = eigenfrequencies(line, End::fixed, End::fixed, omega_max);
    const double Z1 = line[0].impedance(), Z2 = line[1].impedance();
    double worst = 0;
    for (double om : w) {
      const double k1L1 = om * line[0].travel_time(), k2L2 = om * line[1].travel_time();
      worst = std::max(worst, std::fabs(Z1 * std::cos(k1L1) * std::sin(k2L2) + Z2 * std::sin(k1L1) * std::cos(k2L2)) / (Z1 + Z2));
    }
    s.check("two-density line-tied line: every eigenfrequency solves the transcendental condition", worst, 1e-9);
    s.require("as many eigenfrequencies as a uniform line of the same transit time, within one",
              std::abs(int(w.size()) - 40) <= 1, std::to_string(w.size()) + " found against 40");
  }

  // The Harris sheet against its outer equation.
  {
    double worst = 0;
    for (double ka : {0.3, 0.5, 0.8, 1.5}) {
      auto f = [&](double x, const physis::dynamics::State& y, physis::dynamics::State& dy) {
        const double sech = 1 / std::cosh(x);
        dy[0] = y[1];
        dy[1] = (ka * ka - 2 * sech * sech) * y[0];
      };
      const double X = 30.0, h = 1e-3;
      physis::dynamics::State y{std::exp(-ka * X), -ka * std::exp(-ka * X)};
      double x = X;
      const int steps = int(std::lround(X / h));
      for (int i = 0; i < steps; i++) physis::dynamics::rk4_step(f, x, y, -h), x -= h;
      const double numeric = 2 * y[1] / y[0], closed = harris_delta_prime(ka, 1.0);
      worst = std::max(worst, std::fabs(numeric / closed - 1));
    }
    s.check("Harris sheet Δ'a = 2(1/(ka) − ka) against the outer equation (relative)", worst, 1e-8);
  }

  // Sweet–Parker.
  {
    const double L = 1.0, vA = 1.0e6, eta = 1e-8;
    const auto sp = sweet_parker(L, vA, eta);
    s.check("Sweet–Parker sheet balances the flux v_in L = v_A δ (relative)", sp.inflow * L / (vA * sp.thickness) - 1, 1e-14);
  }

  // The classical Rutherford island.
  {
    const double kR = 0.01, d0 = 20.0, alpha = 200.0, w0 = 0.01;
    auto f = [&](double, const physis::dynamics::State& x, physis::dynamics::State& dx) { dx[0] = kR * (d0 - alpha * x[0]); };
    physis::dynamics::State x{w0};
    double worst = 0, t = 0;
    const double h = 1e-3;
    for (int i = 0; i < 2500; i++) {
      physis::dynamics::rk4_step(f, t, x, h);
      t += h;
      worst = std::max(worst, std::fabs(x[0] / classical_width(w0, t, kR, d0, alpha) - 1));
    }
    s.check("classical Rutherford: RK4 against w_s + (w₀ − w_s)e^{−k_R α t} (relative)", worst, 1e-10);
  }

  // The bootstrap-driven island: closed-form widths, the scan's zeros and their stability.
  {
    ModifiedRutherford m;
    m.rate_coefficient = 0.0095, m.delta0 = -25.0, m.a_bs = 5.4, m.w_d = 0.012;
    const auto c = bootstrap_widths(m.delta0, m.a_bs, m.w_d);
    const auto z = rutherford_equilibria([&](double w) { return m.bracket(w); }, 1e-5, 1.0);
    const bool shape = c.exist && z.size() == 2;
    double err = 1;
    if (shape) err = std::max(std::fabs(z[0].width / c.threshold - 1), std::fabs(z[1].width / c.saturated - 1));
    s.check("bootstrap island: scanned zeros equal the closed-form threshold and saturated widths (relative)", err, 1e-12);
    s.require("the threshold is unstable and the saturated island stable", shape && !z[0].stable && z[1].stable);
  }

  // The lead time by quadrature against RK4.
  {
    ModifiedRutherford m;
    m.rate_coefficient = 0.0095, m.delta0 = -25.0, m.a_bs = 5.4, m.w_d = 0.012, m.a_pol = 0.40e-4, m.w_p = 0.008;
    auto rate = [&](double w) { return m.rate(w); };
    const double q = rutherford_time(rate, 0.04, 0.12), r = rk4_time(rate, 0.04, 0.12, 1e-4);
    s.check("lead time from 4 to 12 cm: quadrature against RK4 (relative)", q / r - 1, 1e-8);
    s.require("no lead time to a width beyond the saturated island", std::isnan(rutherford_time(rate, 0.04, 0.30)));
  }

  return s.done();
}

// Checks of nematic.hpp against closed forms.
//
// - K(k) by the arithmetic–geometric mean: K(0) = π/2, K(1/√2) = Γ(1/4)²/(4√π), and Simpson's rule on the
//   integral at k = 0.9.
// - The threshold V_c = π√(K/ε_a) and E_c = V_c/d.
// - Below threshold (E = 0.9 E_c) a small tilt sin(πz/d) decays at (K π²/d² − ε_a E²)/γ₁, and above it
//   (E = 1.5 E_c) grows at (ε_a E² − Kπ²/d²)/γ₁ = 1/τ_on (Jakeman and Raynes 1972); with no field it decays
//   at 1/τ_off. The spatial error of the second difference, π²h²/12d², sets the tolerance.
// - The steady midplane tilt at E = 1.2 E_c against (2/π)K(sin θ_m) = E/E_c, and near threshold
//   θ_m ≈ 2√(E/E_c − 1).
// - Relaxation never raises the energy (eq. 1 is a gradient flow), and the tilted state above threshold
//   has lower energy than the planar one.
// - The winding of θ = Σ q atan2 sampled around loops: ±1/2 around one defect, 0 around a neutral pair.
// - The lattice Frank energy of a ±1/2 pair grows by (πK/2) ln(r₂/r₁) when the pair is pulled from r₁ to
//   r₂, as (5) says; the tolerance is the finite system's correction, of order (r/R)².
// - The forces are minus the gradient of the interaction energy, and sum to zero.
// - An overdamped ±1/2 pair integrated by RK4 meets after ζ(r₀² − a²)/(2πK).

#include <cmath>
#include <numbers>
#include <vector>

#include <calx/verification/check.hpp>
#include <physis/continuum/nematic.hpp>

using calx::verification::Suite;
namespace pc = physis::continuum;

int main() {
  Suite s;
  const double pi = std::numbers::pi;

  // ---- the complete elliptic integral ----------------------------------------------------------------------------------------------
  {
    s.check("K(0) = pi/2", std::abs(pc::elliptic_k(0) - pi / 2), 1e-15);
    const double exact = std::pow(std::tgamma(0.25), 2) / (4 * std::sqrt(pi));
    s.check("K(1/sqrt 2) = Gamma(1/4)^2/(4 sqrt pi)", std::abs(pc::elliptic_k(1 / std::sqrt(2.0)) - exact), 1e-14);
    const int n = 20000;
    double q = 0;
    for (int i = 0; i <= n; i++) {
      const double psi = pi / 2 * i / n;
      const double f = 1 / std::sqrt(1 - 0.81 * std::sin(psi) * std::sin(psi));
      q += (i == 0 || i == n ? 1 : (i % 2 ? 4 : 2)) * f;
    }
    q *= pi / 2 / n / 3;
    s.check("K(0.9) against Simpson's rule", std::abs(pc::elliptic_k(0.9) - q), 1e-11);
  }

  // Parameters of the order of 5CB's (illustrative, declared): K = 6.4 pN, Δε = 11.5, γ₁ = 0.08 Pa s,
  // d = 5 μm; ε₀ = 8.8541878128e-12 F/m (CODATA 2018).
  const double K = 6.4e-12, eps_a = 11.5 * 8.8541878128e-12, gamma1 = 0.08, d = 5e-6;
  const double Vc = pc::freedericksz_voltage(K, eps_a), Ec = pc::freedericksz_field(K, eps_a, d);
  s.check("V_c = pi sqrt(K/eps_a) = E_c d", std::abs(Vc - pi * std::sqrt(K / eps_a)) + std::abs(Ec * d - Vc), 1e-14);
  const double toff = pc::switch_off_time(K, gamma1, d);

  // ---- linear rates ----------------------------------------------------------------------------------------------------------------
  auto rate = [&](double ratio) {
    pc::FreederickszCell cell(K, eps_a, gamma1, d, 99);
    for (std::size_t i = 0; i < cell.tilt().size(); i++) cell.tilt()[i] = 1e-6 * std::sin(pi * cell.z(i) / d);
    const double t = 0.3 * toff, a0 = cell.midplane();
    cell.run(t, ratio * Ec);
    return std::log(cell.midplane() / a0) / t;
  };
  {
    const double grid = pi * pi * 0.01 * 0.01 / 12;  // the second difference's relative error on Kπ²/d²
    const double below = rate(0.9), want_b = -(1 - 0.81) / toff;
    s.check("below threshold: decay rate (K pi^2/d^2 - eps_a E^2)/gamma1 (relative)", std::abs(below / want_b - 1),
            2 * grid / 0.19);
    const double above = rate(1.5), want_a = 1 / pc::switch_on_time(K, eps_a, gamma1, d, 1.5 * Ec);
    s.check("above threshold: growth rate 1/tau_on (relative)", std::abs(above / want_a - 1), 2 * grid / 1.25);
    const double off = rate(0.0);
    s.check("no field: decay rate 1/tau_off (relative)", std::abs(-off * toff - 1), 2 * grid);
  }

  // ---- the steady tilt -------------------------------------------------------------------------------------------------------------
  {
    pc::FreederickszCell cell(K, eps_a, gamma1, d, 99);
    for (std::size_t i = 0; i < cell.tilt().size(); i++) cell.tilt()[i] = 1e-3 * std::sin(pi * cell.z(i) / d);
    const double E = 1.2 * Ec;
    double rise = 0, last = cell.energy(E);
    const double planar = 0.0;
    for (int k = 0; k < 400; k++) {
      cell.run(0.1 * toff, E);
      const double e = cell.energy(E);
      rise = std::max(rise, e - last);
      last = e;
    }
    const double want = pc::midplane_tilt(1.2);
    s.check("steady midplane tilt at 1.2 E_c against (2/pi)K(sin theta_m) (rad)", std::abs(cell.midplane() - want), 5e-4);
    s.check("relaxation never raises the energy (J/m^2)", rise, 1e-20);
    s.require("the tilted state lies below the planar one", last < planar);
    const double eps = 1e-4;
    s.check("near threshold theta_m = 2 sqrt(E/E_c - 1) (relative)",
            std::abs(pc::midplane_tilt(1 + eps) / (2 * std::sqrt(eps)) - 1), 1e-3);
  }

  // ---- defects ---------------------------------------------------------------------------------------------------------------------
  {
    const std::vector<pc::Defect> pair{{-1.0, 0.0, 0.5}, {1.0, 0.0, -0.5}};
    auto loop = [&](double cx, double cy, double r) {
      std::vector<double> v;
      for (int k = 0; k < 64; k++) {
        const double a = 2 * pi * k / 64;
        v.push_back(pc::defect_field(pair, cx + r * std::cos(a), cy + r * std::sin(a), 0.3));
      }
      return pc::winding(v);
    };
    s.require("winding +1/2, -1/2 around each defect and 0 around the pair",
              std::abs(loop(-1, 0, 0.5) - 0.5) < 1e-12 && std::abs(loop(1, 0, 0.5) + 0.5) < 1e-12 &&
                  std::abs(loop(0, 0, 4.0)) < 1e-12);

    // The lattice Frank energy of the pair at two separations, defects at cell centres of a 600 × 600 grid.
    const std::size_t n = 600;
    auto lattice = [&](double r) {
      const std::vector<pc::Defect> p{{-r / 2, 0.0, 0.5}, {r / 2, 0.0, -0.5}};
      std::vector<double> th(n * n);
      for (std::size_t j = 0; j < n; j++)
        for (std::size_t i = 0; i < n; i++)
          th[j * n + i] = pc::defect_field(p, i - (n - 1) / 2.0, j - (n - 1) / 2.0);
      return pc::frank_energy(th, n, n, K);
    };
    const double r1 = 10, r2 = 20;
    const double dE = lattice(r2) - lattice(r1), want = pi * K / 2 * std::log(r2 / r1);
    s.check("lattice energy of a +-1/2 pair rises by (pi K/2) ln(r2/r1) (relative)", std::abs(dE / want - 1),
            4 * (r2 * r2) / (n * n / 4.0));
  }
  {
    const std::vector<pc::Defect> three{{0.0, 0.0, 0.5}, {3.0, 1.0, -0.5}, {-1.0, 2.5, 0.5}};
    const auto f = pc::defect_forces(three, K);
    double worst = 0, sum_x = 0, sum_y = 0;
    const double h = 1e-6;
    for (std::size_t i = 0; i < three.size(); i++) {
      for (int axis = 0; axis < 2; axis++) {
        auto p = three, m = three;
        (axis ? p[i].y : p[i].x) += h;
        (axis ? m[i].y : m[i].x) -= h;
        const double g = -(pc::interaction_energy(p, K, 0.1) - pc::interaction_energy(m, K, 0.1)) / (2 * h);
        worst = std::max(worst, std::abs(g - f[i][axis]) / std::abs(K));
      }
      sum_x += f[i][0];
      sum_y += f[i][1];
    }
    s.check("forces = minus the gradient of the interaction energy (/K)", worst, 1e-8);
    s.check("the forces sum to zero (/K)", (std::abs(sum_x) + std::abs(sum_y)) / K, 1e-14);
  }
  {
    const double zeta = 0.5, r0 = 2e-6, a = 1e-7;
    std::vector<pc::Defect> p{{-r0 / 2, 0.0, 0.5}, {r0 / 2, 0.0, -0.5}};
    auto vel = [&](const std::vector<pc::Defect>& q) {
      auto f = pc::defect_forces(q, K);
      for (auto& v : f) v = {v[0] / zeta, v[1] / zeta};
      return f;
    };
    const double want = zeta * (r0 * r0 - a * a) / (2 * pi * K);
    const double dt = want / 200000;
    double t = 0, prev_r = r0, prev_t = 0;
    for (;;) {
      const double r = std::abs(p[1].x - p[0].x);
      if (r < a) {
        t = prev_t + (t - prev_t) * (prev_r - a) / (prev_r - r);
        break;
      }
      prev_r = r;
      prev_t = t;
      auto k1 = vel(p);
      auto q = p;
      for (int i = 0; i < 2; i++) q[i].x = p[i].x + 0.5 * dt * k1[i][0];
      auto k2 = vel(q);
      for (int i = 0; i < 2; i++) q[i].x = p[i].x + 0.5 * dt * k2[i][0];
      auto k3 = vel(q);
      for (int i = 0; i < 2; i++) q[i].x = p[i].x + dt * k3[i][0];
      auto k4 = vel(q);
      for (int i = 0; i < 2; i++) p[i].x += dt / 6 * (k1[i][0] + 2 * k2[i][0] + 2 * k3[i][0] + k4[i][0]);
      t += dt;
    }
    s.check("a +-1/2 pair meets after zeta (r0^2 - a^2)/(2 pi K) (relative)", std::abs(t / want - 1), 1e-4);
    s.check("annihilation_time(zeta, r0, K) = zeta r0^2/(2 pi K)",
            std::abs(pc::annihilation_time(zeta, r0, K) / (zeta * r0 * r0 / (2 * pi * K)) - 1), 1e-15);
  }

  return s.done();
}

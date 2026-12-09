// Checks of heat carried at a finite speed (hyperbolic_heat.hpp). The medium is κ = 1 W/(m K), C = 1 J/(m³ K),
// τ = 1 s (α = 1 m²/s, v = 1 m/s, k_c = ½ 1/m) unless said otherwise.
//
// - Dispersion: the rates s± are roots of τs² + s + αk² = 0 below and above k_c (relative residual 1e−13), and
//   the phase speed |Im s|/k tends to v (relative 1e−6 at k = 1000 k_c, where the defect is 1 − √(1 − (k_c/k)²) ≈ 1/(2 (k/k_c)²)).
// - The exact mode by the 2 × 2 exponential equals the superposition of the two complex roots fitted to a(0),
//   a′(0), overdamped (k = ½ k_c) and oscillating (k = 2π k_c) (1e−12).
// - The staggered θ-method at θ = ½ converges to the exact mode (k = π, t = 3 s, Δt = Δx/(2v)) at second order:
//   error(64)/error(128) within 4 ± 0.4.
// - The Cattaneo mode tends to Fourier's as τ → 0 at first order: with Fourier's flux as the initial flux, the
//   difference at t = 1 s halves with τ (ratio within 2 ± 0.05 between τ = 10 ms and 5 ms).
// - At τ = 0 with a wall stepped by ΔT = 1 K, the heat through the wall by t = 1 s is Fourier's 2ΔT√(κCt/π)
//   (relative 2e−4 at 200 cells), and the θ-method conserves energy: enthalpy gained = heat through the wall (1e−12
//   relative).
// - Characteristics at Courant number 1, a wall stepped by 1 K into a medium at 0 K (200 intervals on 10 m, t = 3 s):
//   after n steps every node beyond the front x = vt is exactly at 0 K (Fourier's law would have warmed them all),
//   and the front's temperature is the discrete law ΔT((1 + e^{−Δt/(2τ)})/2)((1 + e^{−Δt/τ})/2)^{n−1} to rounding
//   (1e−13 relative).
// - That temperature is within 1.1(Δt/(4τ) + tΔt/(8τ²)) of the exact ΔT e^{−t/(2τ)}.
// - Characteristics converge to the exact mode (periodic, k = π, t = 3 s) at second order: error(64)/error(128)
//   within 4 ± 0.4.

#include <physis/continuum/hyperbolic_heat.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <cstdio>
#include <complex>
#include <numbers>
#include <string>
#include <vector>

using namespace physis::continuum;

namespace {

std::string front_detail(double ahead, double rounding) {
  char text[128];
  std::snprintf(text, sizeof text, "max |T| ahead %.3e K, relative departure from the law %.3e", ahead, rounding);
  return text;
}

// Maximum error of the staggered θ-method against the exact mode, n cells on one wavelength.
double slab_error(const CattaneoMedium& m, double k, int n, double t) {
  const double length = 2 * std::numbers::pi / k;
  CattaneoSlab slab(m, length, n, CattaneoSlab::Ends::periodic, 0);
  std::vector<double> T(n), q(n + 1);
  for (int i = 0; i < n; i++) T[i] = std::cos(k * slab.cell_centre(i));
  for (int f = 0; f <= n; f++) q[f] = 0.3 * std::sin(k * slab.face(f));
  slab.set_state(T, q);
  slab.run(t, 0.5 * slab.cell_width() / m.wave_speed());
  const CattaneoMode mode{m, k, 1, 0.3};
  double err = 0;
  for (int i = 0; i < n; i++) err = std::fmax(err, std::fabs(slab.temperature(i) - mode.temperature(slab.cell_centre(i), slab.time())));
  return err;
}

double characteristics_error(const CattaneoMedium& m, double k, int n, double t) {
  CattaneoCharacteristics ch(m, 2 * std::numbers::pi / k, n, 0, CattaneoCharacteristics::Left::periodic, {}, CattaneoCharacteristics::Right::periodic);
  std::vector<double> T(n), q(n);
  for (int j = 0; j < n; j++) T[j] = std::cos(k * ch.node(j)), q[j] = 0.3 * std::sin(k * ch.node(j));
  ch.set_state(T, q);
  ch.run(t);
  const CattaneoMode mode{m, k, 1, 0.3};
  double err = 0;
  for (int j = 0; j < n; j++) err = std::fmax(err, std::fabs(ch.temperature(j) - mode.temperature(ch.node(j), ch.time())));
  return err;
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const CattaneoMedium m{1, 1, 1};
  const double kc = m.critical_wavenumber();

  {
    double worst = 0;
    for (double k : {0.5 * kc, 3 * kc}) {
      const auto [sp, sm] = cattaneo_rates(m, k);
      for (const auto r : {sp, sm}) worst = std::fmax(worst, std::abs(m.relaxation_time * r * r + r + m.diffusivity() * k * k) / std::abs(r));
    }
    s.check("dispersion: s± are roots of τs² + s + αk² = 0 below and above k_c (relative residual)", worst, 1e-13);
    const double k = 1000 * kc;
    s.check("dispersion: phase speed |Im s|/k → v (relative, k = 1000 k_c)", std::fabs(cattaneo_rates(m, k).first.imag()) / (k * m.wave_speed()) - 1, 1e-6);
  }
  {
    double worst = 0;
    for (double k : {0.5 * kc, 2 * std::numbers::pi * kc}) {
      const double a0 = 1, b0 = 0.4, t = 2.7;
      const CattaneoMode mode{m, k, a0, b0};
      const auto [sp, sm] = cattaneo_rates(m, k);
      const double da0 = -k / m.heat_capacity * b0;  // a′(0) = −(k/C) b(0)
      const std::complex<double> cp = (da0 - sm * a0) / (sp - sm), cm = a0 - cp;
      const double a = (cp * std::exp(sp * t) + cm * std::exp(sm * t)).real();
      worst = std::fmax(worst, std::fabs(mode.at(t).first - a));
    }
    s.check("exact mode by the 2 × 2 exponential = superposition of the complex roots (overdamped and oscillating)", worst, 1e-12);
  }
  {
    const double e64 = slab_error(m, std::numbers::pi, 64, 3), e128 = slab_error(m, std::numbers::pi, 128, 3);
    s.check("staggered θ-method (θ = ½) converges to the exact mode at second order: error(64)/error(128) − 4", e64 / e128 - 4, 0.4);
  }
  {
    auto difference = [](double tau) {
      const CattaneoMedium mt{1, 1, tau}, m0{1, 1, 0};
      const CattaneoMode cattaneo{mt, 1.0, 1, 1.0}, fourier{m0, 1.0, 1, 0};  // b(0) = κk a(0), Fourier's flux
      return cattaneo.at(1).first - fourier.at(1).first;
    };
    s.check("Cattaneo mode → Fourier's as τ → 0 at first order: difference(10 ms)/difference(5 ms) − 2", difference(1e-2) / difference(5e-3) - 2, 0.05);
  }
  {
    const CattaneoMedium fourier{1, 1, 0};
    CattaneoSlab slab(fourier, 10, 200, CattaneoSlab::Ends::wall, 0, [](double) { return 1.0; });
    const double e0 = slab.energy_per_area();
    slab.run(1, 0.005);
    const double exact = 2 * std::sqrt(fourier.conductivity * fourier.heat_capacity * 1.0 / std::numbers::pi);
    s.check("τ = 0, wall stepped by 1 K: heat through the wall = Fourier's 2ΔT√(κCt/π) (relative)", slab.heat_through_wall() / exact - 1, 2e-4);
    s.check("θ-method conserves energy: enthalpy gained − heat through the wall (relative)", (slab.energy_per_area() - e0 - slab.heat_through_wall()) / slab.heat_through_wall(), 1e-12);
  }
  {
    CattaneoCharacteristics ch(m, 10, 200, 0, CattaneoCharacteristics::Left::temperature, [](double) { return 1.0; }, CattaneoCharacteristics::Right::transparent);
    ch.run(3);
    const std::size_t n = ch.steps_taken();
    double ahead = 0;
    for (std::size_t j = n + 1; j < ch.nodes(); j++) ahead = std::fmax(ahead, std::fabs(ch.temperature(j)));
    const double dt = ch.time_step(), tau = m.relaxation_time, t = ch.time();
    const double law = 0.5 * (1 + std::exp(-dt / (2 * tau))) * std::pow(0.5 * (1 + std::exp(-dt / tau)), static_cast<double>(n - 1));
    const double rounding = std::fabs(ch.temperature(n) / law - 1);
    s.require("characteristics: every node beyond x = vt exactly 0 K, the front's temperature the discrete law to 1e−13", ahead == 0 && rounding < 1e-13,
              front_detail(ahead, rounding));
    const double defect = std::fabs(ch.temperature(n) / m.front_decay(t) - 1), bound = 1.1 * (dt / (4 * tau) + t * dt / (8 * tau * tau));
    s.check("front temperature against e^{−t/(2τ)}: defect ÷ 1.1(Δt/4τ + tΔt/8τ²), at most 1", defect / bound, 1.0);
  }
  {
    const double e64 = characteristics_error(m, std::numbers::pi, 64, 3), e128 = characteristics_error(m, std::numbers::pi, 128, 3);
    s.check("characteristics converge to the exact mode at second order: error(64)/error(128) − 4", e64 / e128 - 4, 0.4);
  }

  return s.done();
}

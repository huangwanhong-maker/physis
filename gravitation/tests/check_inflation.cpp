// Checks of inflation: the power law, whose ripples are known in closed form, and slow rolling down φ² and Starobinsky's potential.

#include <cmath>
#include <numbers>

#include <calx/verification/check.hpp>
#include <physis/gravitation/inflation.hpp>

namespace pg = physis::gravitation;

int main() {
  using std::numbers::pi;
  calx::verification::Suite s;
  {
    // V = V₀ e^{−√(2/p) φ}: a ∝ t^p, ε = 1/p for ever
    const double p = 20, b = std::sqrt(2 / p), V0 = 1e-9;
    const pg::Inflation u({[&](double f) { return V0 * std::exp(-b * f); }, [&](double f) { return -b * V0 * std::exp(-b * f); }}, 0, 60, b);
    s.check("ε = 1/p stays", std::fabs(u.epsilon(40) - 1 / p), 1e-10);
    s.check("and it does not end", u.ended() ? 1 : 0, 0);
    const double lk = u.log_wave(20), nu = 1.5 + 1 / (p - 1), H = u.hubble(20);
    const auto l = u.law(lk);
    const double exact = std::pow(2, 2 * nu - 3) * std::pow(std::tgamma(nu) / std::tgamma(1.5), 2) * std::pow(nu - 0.5, 1 - 2 * nu) * H * H * p / (8 * pi * pi);
    s.check("P_R of the power law in closed form (relative; Lidsey et al. 1997)", std::fabs(l.amplitude / exact - 1), 2e-5);
    s.check("n_s − 1 = −2/(p − 1)", std::fabs(l.tilt - 1 + 2 / (p - 1)), 1e-5);
    s.check("no running", std::fabs(l.running), 1e-4);
    s.check("r = 16/p", std::fabs(l.ratio - 16 / p), 1e-5);
  }
  {
    const double m2 = 3e-11;
    const pg::Inflation u({[&](double f) { return 0.5 * m2 * f * f; }, [&](double f) { return m2 * f; }}, 17);
    s.check("φ²/2 from φ₀ = 17: N = φ₀²/4 − ½ and a little (e-folds)", std::fabs(u.folds() - 17.0 * 17 / 4), 1);
    const double n = u.folds() - 55, lk = u.log_wave(n);
    const auto l = u.law(lk);
    s.check("n_s = 1 − 2/(N + ½) to second order", std::fabs(l.tilt - (1 - 2 / 55.5)), 1.5e-3);
    s.check("r = 8/(N + ½) (relative)", std::fabs(l.ratio * 55.5 / 8 - 1), 0.02);
    s.check("the waves keep to r = −8n_t (relative)", std::fabs(l.ratio / (-8 * l.tensor_tilt) - 1), 0.03);
    const double f = u.field(n), slow = std::pow(0.5 * m2 * f * f, 3) / (12 * pi * pi * std::pow(m2 * f, 2));
    s.check("P_R = V³/(12π²V_φ²) to first order (relative)", std::fabs(l.amplitude / slow - 1), 0.03);
    const auto a = u.ripples(lk, 400), c = u.ripples(lk, 100);
    s.check("it does not matter how deep the vacuum is taken (relative)", std::fabs(a.curvature / c.curvature - 1), 2e-4);
  }
  {
    // Starobinsky: n_s ≃ 1 − 2/N, r ≃ 12/N²
    const double b = std::sqrt(2.0 / 3), V0 = 1e-10;
    const pg::Inflation u({[&](double f) { const double e = 1 - std::exp(-b * f); return V0 * e * e; }, [&](double f) { const double e = std::exp(-b * f); return 2 * b * V0 * (1 - e) * e; }}, 5.8);
    const auto l = u.law(u.log_wave(u.folds() - 55));
    s.check("Starobinsky's at 55 e-folds: n_s = 0.965, where Planck measured 0.9649 ± 0.0042", std::fabs(l.tilt - 0.9649), 0.0015);
    s.check("and r = 12/N² (relative), far beneath what is seen", std::fabs(l.ratio * 55 * 55 / 12 - 1), 0.12);
  }
  return s.done();
}

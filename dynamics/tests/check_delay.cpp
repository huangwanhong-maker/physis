// Checks of delay differential equations by the method of steps (delay.hpp).
//
// - Exactness: x' = b x(t − τ) with a constant history has the closed form
//   x(t) = Σ_k b^k (t − (k − 1)τ)^k / k! over the k with (k − 1)τ ≤ t; on [0, 4τ] it is a polynomial of degree at
//   most 4 whose delayed term is of degree at most 3, which the Hermite midpoint and Simpson's weights of the
//   Runge–Kutta step reproduce, so the integrator equals it to rounding (10⁻¹² relative) at every grid point.
// - Order: the same equation with b = −1, τ = 1 at t = 8 (degree 9, no longer exact) with 8, 16 and 32 steps per
//   delay: the observed orders lie within 0.1 of the claimed 4.
// - The characteristic root of x' = −x(t − 1) is the principal branch of Lambert's W at −1,
//   W₀(−1) = −0.3181315052047641 + 1.3372357014306895 i (λ = W(bτ)/τ for a = 0), within 10⁻¹².
// - The integrated path of x' = −0.5 x − 1.2 x(t − 1), after its fast modes have died, is a damped oscillation
//   whose rate and frequency, read by a two-term linear recurrence fitted over a window, are the dominant
//   characteristic root's within 10⁻⁶ (the step's error, h = 1/40).
// - The Hopf boundary: at a = 0 the crossing is at b = −π/(2τ), ω = π/(2τ) exactly; at a = −1, τ = 1, the root
//   iω_H satisfies the characteristic equation at b_H to 10⁻¹⁴, and Newton's root from near it has |Re λ| ≤ 10⁻¹².
// - The crossing in simulation: at a = −1, τ = 1, the path decays at 0.95 b_H and grows at 1.05 b_H.
// - Mackey–Glass, x' = β x(t − τ)/(1 + x(t − τ)ⁿ) − γ x with β = 0.2, γ = 0.1, n = 10 (Mackey and Glass 1977):
//   its fixed point x* = 1 has the linearisation a = −γ, b = β(2 − n)/4 = −0.4, which loses stability at the
//   delay τ_H where hopf_gain(a, τ_H) = b; at 0.9 τ_H the path settles to x* (within 10⁻⁴), at 1.1 τ_H it
//   oscillates with an amplitude above 0.01.

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

#include <calx/solvers/roots.hpp>
#include <calx/verification/check.hpp>
#include <physis/dynamics/delay.hpp>

namespace pd = physis::dynamics;

namespace {

// The closed form of x' = b x(t − τ), x = 1 on [−τ, 0].
double steps_solution(double b, double tau, double t) {
  long double s = 0, fact = 1;
  for (int k = 0;; k++) {
    if (k > 0) fact *= k;
    const long double shift = static_cast<long double>(t) - static_cast<long double>(k - 1) * tau;
    if (shift < 0) break;
    s += std::pow(static_cast<long double>(b), k) * std::pow(shift, k) / fact;
  }
  return static_cast<double>(s);
}

struct Linear {
  double a, b;
  void operator()(double, const pd::State& x, const pd::State& xd, pd::State& dx) const { dx[0] = a * x[0] + b * xd[0]; }
};

// Integrates x' = a x + b x(t − τ) from x = 1 and returns the largest |x| over the last delay before each of the two times.
std::pair<double, double> envelopes(double a, double b, double tau, std::size_t m, double t1, double t2) {
  pd::DelayIntegrator<Linear> d(Linear{a, b}, 1, tau, m, pd::constant_history({1.0}));
  auto envelope = [&](double until) {
    double e = 0;
    while (d.time() < until - tau - 1e-12) d.step();
    while (d.time() < until - 1e-12) {
      d.step();
      e = std::max(e, std::fabs(d.state()[0]));
    }
    return e;
  };
  const double e1 = envelope(t1);
  return {e1, envelope(t2)};
}

}  // namespace

int main() {
  calx::verification::Suite s;

  {  // Exact on four stretches.
    const double b = -0.7, tau = 1.3;
    const std::size_t m = 13;
    pd::DelayIntegrator<Linear> d(Linear{0.0, b}, 1, tau, m, pd::constant_history({1.0}));
    double worst = 0;
    while (d.time() < 4 * tau - 1e-12) {
      d.step();
      worst = std::max(worst, calx::verification::relative(d.state()[0], steps_solution(b, tau, d.time())));
    }
    s.check("delay: x' = b x(t − τ) equals its polynomial closed form on [0, 4τ]", worst, 1e-12);
  }

  {  // Fourth order.
    std::vector<double> err;
    for (std::size_t m : {8, 16, 32}) {
      pd::DelayIntegrator<Linear> d(Linear{0.0, -1.0}, 1, 1.0, m, pd::constant_history({1.0}));
      d.advance(8.0);
      err.push_back(std::fabs(d.state()[0] - steps_solution(-1.0, 1.0, 8.0)));
    }
    const double o1 = calx::verification::order(err[0], err[1]), o2 = calx::verification::order(err[1], err[2]);
    s.check("delay: observed order at t = 8 (8 → 16 steps per delay) − 4", o1 - 4, 0.1);
    s.check("delay: observed order at t = 8 (16 → 32 steps per delay) − 4", o2 - 4, 0.1);
  }

  {  // Lambert's W.
    const std::complex<double> w0(-0.3181315052047641, 1.3372357014306895);
    const auto l = pd::characteristic_root(0.0, -1.0, 1.0, {-0.3, 1.3});
    s.check("delay: the root of λ = −e^{−λ} is W₀(−1)", std::abs(l - w0), 1e-12);
  }

  {  // The dominant root read from the integrated path.
    const double a = -0.5, b = -1.2, tau = 1.0;
    const std::size_t m = 40;
    const auto lambda = pd::characteristic_root(a, b, tau, {-0.2, 1.5});
    pd::DelayIntegrator<Linear> d(Linear{a, b}, 1, tau, m, pd::constant_history({1.0}));
    d.advance(15.0);
    std::vector<double> x;
    for (int k = 0; k < 400; k++) {
      d.step();
      x.push_back(d.state()[0]);
    }
    // x_{k+1} = p x_k − q x_{k−1}: least squares for (p, q).
    double s11 = 0, s12 = 0, s22 = 0, r1 = 0, r2 = 0;
    for (std::size_t k = 1; k + 1 < x.size(); k++) {
      s11 += x[k] * x[k], s12 += -x[k] * x[k - 1], s22 += x[k - 1] * x[k - 1];
      r1 += x[k + 1] * x[k], r2 += -x[k + 1] * x[k - 1];
    }
    const double det = s11 * s22 - s12 * s12, p = (r1 * s22 - s12 * r2) / det, q = (s11 * r2 - s12 * r1) / det;
    const double h = d.step_size(), sigma = std::log(q) / (2 * h), omega = std::acos(p / (2 * std::sqrt(q))) / h;
    s.check("delay: the path's decay rate is the dominant root's real part", sigma - lambda.real(), 1e-6, "1/s");
    s.check("delay: the path's frequency is the dominant root's imaginary part", omega - std::fabs(lambda.imag()), 1e-6, "rad/s");
  }

  {  // The Hopf boundary in closed form and at a = −1.
    const double tau = 0.8;
    s.check("delay: at a = 0, b_H = −π/(2τ)", pd::hopf_gain(0.0, tau) + std::numbers::pi / (2 * tau), 1e-15);
    const double a = -1, wH = pd::hopf_frequency(a, 1.0), bH = pd::hopf_gain(a, 1.0);
    const std::complex<double> iw(0, wH);
    const auto residual = std::abs(iw - a - bH * std::exp(-iw * 1.0));
    s.check("delay: iω_H is a characteristic root at b_H (a = −1, τ = 1)", residual, 1e-14);
    const auto l = pd::characteristic_root(a, bH, 1.0, {0.05, wH * 1.02});
    s.check("delay: Newton's root at b_H lies on the axis", l.real(), 1e-12);

    const auto in = envelopes(a, 0.95 * bH, 1.0, 20, 60, 120);
    const auto out = envelopes(a, 1.05 * bH, 1.0, 20, 60, 120);
    s.require("delay: the path decays inside the boundary (b = 0.95 b_H) and grows outside it (1.05 b_H)", in.second < in.first && out.second > out.first);
  }

  {  // Mackey–Glass about its fixed point.
    const double beta = 0.2, gamma = 0.1, n = 10, a = -gamma, b = beta * (2 - n) / 4;
    const auto tH = calx::solvers::brent([&](double tau) { return pd::hopf_gain(a, tau) - b; }, 1.0, 20.0, 1e-13).x;
    auto run = [&](double tau, double& last_dev, double& amplitude) {
      auto f = [=](double, const pd::State& x, const pd::State& xd, pd::State& dx) { dx[0] = beta * xd[0] / (1 + std::pow(xd[0], n)) - gamma * x[0]; };
      pd::DelayIntegrator<decltype(f)> d(f, 1, tau, 50, pd::constant_history({1.2}));
      d.advance(1500.0);
      double lo = 1e9, hi = -1e9;
      for (int k = 0; k < 2000; k++) {
        d.step();
        lo = std::min(lo, d.state()[0]), hi = std::max(hi, d.state()[0]);
      }
      last_dev = std::max(std::fabs(lo - 1), std::fabs(hi - 1));
      amplitude = hi - lo;
    };
    double dev_in, amp_in, dev_out, amp_out;
    run(0.9 * tH, dev_in, amp_in);
    run(1.1 * tH, dev_out, amp_out);
    s.check("Mackey–Glass: at 0.9 τ_H the path settles to x* = 1", dev_in, 1e-4);
    s.require("Mackey–Glass: at 1.1 τ_H it oscillates (amplitude > 0.01)", amp_out > 0.01);
  }

  return s.done();
}

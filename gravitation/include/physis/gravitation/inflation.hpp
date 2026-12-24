// A field rolling down its potential while space inflates, and the ripples it leaves (Mukhanov 1985; Sasaki 1986; Lidsey et al. 1997,
// Rev. Mod. Phys. 69, 373; Baumann 2009, arXiv:0907.5424).
//
// Natural units, M = (8πG)^{−1/2} = 1. With N = ln a counted forward and a prime d/dN,
//
//   ε = φ′²/2,  H² = V/(3 − ε),  φ″ = −(3 − ε)(φ′ + V_φ/V),                                                    (1)
//
// and inflation ends at ε = 1. A ripple of the curvature R at the wavenumber k, with z = aφ′, obeys
//
//   R″ + (1 − ε + 2z′/z) R′ + (k/aH)² R = 0,  z′/z = 1 + φ″/φ′,                                             (2)
//
// and one of gravitational waves the same with z → a. Deep within the horizon zR = e^{−ikτ}/√(2k), the vacuum; far without it R stands still, and
//
//   P_R = k³|R|²/2π²,  P_t = 8 k³|h|²/2π².                                                                  (3)
//
// R is followed as z R = u and its slope, split from its turning: for k/aH > `deep` the vacuum's own form is taken. To first order in slow
// rolling P_R = V³/(12π² V_φ²), n_s − 1 = 2η_V − 6ε_V, r = 16ε_V at k = aH.
//
// Checks: tests/check_inflation.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/approximation/spline.hpp>
#include <calx/integrators/dop853.hpp>
#include <calx/solvers/roots.hpp>

namespace physis::gravitation {

struct Potential {
  std::function<double(double)> value, slope;  // V(φ), dV/dφ
};

struct Ripples { double curvature = 0, waves = 0; };  // P_R and P_t

class Inflation {
 public:
  // From a field φ₀ with the slope of slow rolling (or φ′ given) until ε = 1, or for `longest` e-folds.
  Inflation(Potential v, double field, double longest = 200, double speed = NAN, double relative = 1e-12) : v_(std::move(v)), relative_(relative) {
    if (std::isnan(speed)) speed = -v_.slope(field) / v_.value(field);
    std::vector<double> n{0}, f{field}, d{speed};
    calx::integrators::Dop853Options o;
    o.relative = relative; o.absolute = relative; o.maximum_step = 0.25;
    const auto rhs = [&](double, const calx::integrators::Vec<2>& y, calx::integrators::Vec<2>& dy) { const double e = 0.5 * y[1] * y[1]; dy[0] = y[1]; dy[1] = -(3 - e) * (y[1] + v_.slope(y[0]) / v_.value(y[0])); };
    bool over = false;
    calx::integrators::dop853<2>(rhs, 0, {field, speed}, longest, o, [&](const auto& s) {
      const auto e = [&](double t) { const auto y = s.at(t); return 0.5 * y[1] * y[1] - 1; };
      if (0.5 * s.x1[1] * s.x1[1] >= 1) {
        const double t = e(s.t0) >= 0 ? s.t0 : calx::solvers::brent(e, s.t0, s.t1, 1e-13).x;
        if (t > n.back() + 1e-9) { const auto y = s.at(t); n.push_back(t); f.push_back(y[0]); d.push_back(y[1]); }
        over = true;
        return false;
      }
      n.push_back(s.t1); f.push_back(s.x1[0]); d.push_back(s.x1[1]);
      return true;
    });
    if (n.size() < 4) throw std::domain_error("Inflation: the field does not inflate from there");
    ended_ = over;
    field_ = calx::approximation::Spline(n, f);
    speed_ = calx::approximation::Spline(n, d);
  }
  bool ended() const { return ended_; }
  double folds() const { return field_.back(); }                               // e-folds from the beginning to the end
  double field(double n) const { return field_(n); }
  double epsilon(double n) const { const double s = speed_(n); return 0.5 * s * s; }
  double hubble(double n) const { return std::sqrt(v_.value(field_(n)) / (3 - epsilon(n))); }
  // ln(aH), and the time when k = aH, with a = 1 at the beginning
  double log_wave(double n) const { return n + std::log(hubble(n)); }
  double crossing(double log_k) const {
    if (log_k <= log_wave(0) || log_k >= log_wave(folds())) throw std::domain_error("Inflation: a wave that leaves the horizon meanwhile");
    return calx::solvers::brent([&](double n) { return log_wave(n) - log_k; }, 0, folds(), 1e-13).x;
  }
  // The ripples at ln k, from where k = `deep` aH until they stand still.
  Ripples ripples(double log_k, double deep = 400) const {
    const double leave = crossing(log_k), start = log_k - std::log(deep) <= log_wave(0) ? NAN : crossing(log_k - std::log(deep));
    if (std::isnan(start)) throw std::domain_error("Inflation: this wave was never deep within the horizon");
    const double stop = std::min(folds(), leave + 18);
    const double k = std::exp(log_k);
    Ripples out;
    for (const bool tensor : {false, true}) {
      // y = (Re R, Im R, Re R′, Im R′), the field carried with it so that (2) is as exact as (1)
      const double phi = field_(start), s = speed_(start), a = std::exp(start), aH = std::exp(log_wave(start));
      const double acc = -(3 - 0.5 * s * s) * (s + v_.slope(phi) / v_.value(phi));
      const double z = tensor ? a : a * s, rate = tensor ? 1 : 1 + acc / s, size = 1 / (std::sqrt(2 * k) * std::fabs(z)), x = k / aH;
      // the first correction of the vacuum: u = e^{−ikτ}(1 + i(aH/k))/√(2k), that of a space without end
      const std::complex<double> u(1, 1 / x), du = std::complex<double>(0, -x) * u + std::complex<double>(0, (1 - 0.5 * s * s) / x);
      const std::complex<double> r0 = size * u, r1 = size * (du - rate * u);
      calx::integrators::Vec<6> y{r0.real(), r0.imag(), r1.real(), r1.imag(), phi, s};
      calx::integrators::Dop853Options o;
      o.relative = std::max(relative_, 1e-11); o.absolute = 1e-13 * size / deep;
      const auto rhs = [&](double n, const calx::integrators::Vec<6>& q, calx::integrators::Vec<6>& d) {
        const double e = 0.5 * q[5] * q[5], vv = v_.value(q[4]), f2 = -(3 - e) * (q[5] + v_.slope(q[4]) / vv), h2 = vv / (3 - e);
        const double drag = 1 - e + 2 * (tensor ? 1 : 1 + f2 / q[5]), w = k * k * std::exp(-2 * n) / h2;
        d[0] = q[2]; d[1] = q[3]; d[2] = -drag * q[2] - w * q[0]; d[3] = -drag * q[3] - w * q[1]; d[4] = q[5]; d[5] = f2;
      };
      const auto r = calx::integrators::dop853<6>(rhs, start, y, stop, o, [](const auto&) { return true; });
      const double p = k * k * k * (r.x[0] * r.x[0] + r.x[1] * r.x[1]) / (2 * std::numbers::pi * std::numbers::pi);
      (tensor ? out.waves : out.curvature) = tensor ? 8 * p : p;
    }
    return out;
  }
  // P_R, n_s, its running, and r at ln k
  struct Law { double amplitude = 0, tilt = 0, running = 0, ratio = 0, tensor_tilt = 0; };
  Law law(double log_k, double step = 0.5) const {
    const auto m = ripples(log_k), a = ripples(log_k - step), b = ripples(log_k + step);
    const double l = std::log(m.curvature), la = std::log(a.curvature), lb = std::log(b.curvature);
    return {m.curvature, 1 + (lb - la) / (2 * step), (lb - 2 * l + la) / (step * step), m.waves / m.curvature, std::log(b.waves / a.waves) / (2 * step)};
  }

 private:
  Potential v_;
  double relative_;
  bool ended_ = false;
  calx::approximation::Spline field_, speed_;
};

}  // namespace physis::gravitation

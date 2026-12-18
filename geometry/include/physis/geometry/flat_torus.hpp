#pragma once

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace physis::geometry {

// Full periods. Arguments and returned derivatives use the original complex plane.
// See flat_torus.md for normalization, reduction and truncation bounds.
class FlatTorus {
public:
  using Complex = std::complex<double>;
  struct Elliptic {
    Complex wp, derivative, zeta;
  };
  struct Green {
    double potential;
    Complex gradient;  // compact real vector (partial_x, partial_y)
    double xx, xy, yy; // symmetric Hessian
  };

  explicit FlatTorus(Complex tau) : FlatTorus(1., tau) {}
  FlatTorus(Complex a, Complex b) : scale_(a) {
    validate(a);
    validate(b);
    if (a == Complex{} || b == Complex{}) throw std::invalid_argument("flat torus needs two nonzero periods");
    C second(b);
    for (int k = 0; k < 100; ++k) {
      tau_ = second / scale_;
      if (tau_.imag() < 0) {
        second = -second;
        tau_ = -tau_;
      }
      if (!(tau_.imag() > 0) || !std::isfinite(tau_.imag()) || !(std::abs(tau_.real()) < max_shift))
        throw std::invalid_argument("flat torus periods are dependent or poorly resolved");
      auto n = std::round(tau_.real());
      second -= n * scale_;
      tau_ -= n;
      if (std::abs(tau_) >= 1 - 8 * std::numeric_limits<R>::epsilon()) {
        initialize();
        return;
      }
      auto old = scale_;
      scale_ = second;
      second = -old;
    }
    throw std::invalid_argument("flat torus lattice reduction failed");
  }

  Complex first_period() const { return narrow(scale_); }
  Complex modulus() const { return narrow(tau_); }
  double area() const { return positive(std::norm(scale_) * tau_.imag()); }
  Complex g2() const { return narrow(4.L / 3 * pi * pi * pi * pi * e4_ / scale_ / scale_ / scale_ / scale_); }
  Complex g3() const {
    return narrow(8.L / 27 * std::pow(pi, 6) * e6_ / scale_ / scale_ / scale_ / scale_ / scale_ / scale_);
  }
  Complex j_invariant() const {
    if (delta_ == C{}) throw std::overflow_error("modular invariant too large");
    return narrow(e4_ * e4_ * e4_ / delta_);
  }

  Elliptic elliptic(Complex z) const {
    auto p = reduce(z);
    auto f = series(p.w);
    auto quasi = eta_ * (p.w + p.shift) - two_pi_i * p.vertical;
    return {narrow(f.wp / scale_ / scale_), narrow(f.dp / scale_ / scale_ / scale_),
            narrow((f.log_derivative + quasi) / scale_)};
  }

  // Zero-mean solution of -Delta G = 2 pi (delta_0 - 1/area).
  Green green(Complex z) const {
    auto p = reduce(z);
    auto f = series(p.w);
    R y = p.w.imag(), t = tau_.imag();
    auto gradient = (-std::conj(f.log_derivative) + two_pi_i * (y / t)) / std::conj(scale_);
    if (half_period(p.w)) gradient = 0;
    // Keep the background curvature separate from exponentially small harmonic terms.
    R mean = (pi / t) / std::norm(scale_);
    C harmonic = f.curvature / scale_ / scale_, unit = scale_ / std::abs(scale_);
    R x0 = unit.real(), y0 = unit.imag();
    return {narrow(C(f.negative_log + pi * (t / 6 - std::abs(y) + y * (y / t)))).real(), narrow(gradient),
            narrow(C(harmonic.real() + 2 * mean * y0 * y0)).real(),
            narrow(C(-harmonic.imag() - 2 * mean * x0 * y0)).real(),
            narrow(C(-harmonic.real() + 2 * mean * x0 * x0)).real()};
  }

private:
  using R = long double;
  using C = std::complex<R>;
  static constexpr R pi = std::numbers::pi_v<R>, max_shift = 0x1p40L;
  static constexpr C two_pi_i{0, 2 * pi};
  static constexpr int terms = 22;
  C scale_, tau_, q_, eta_, delta_, e4_{1}, e6_{1};

  static void validate(Complex z) {
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
      throw std::invalid_argument("flat torus requires finite coordinates");
  }
  static Complex narrow(C z) {
    if (!(std::abs(z.real()) <= std::numeric_limits<double>::max() &&
          std::abs(z.imag()) <= std::numeric_limits<double>::max()))
      throw std::overflow_error("flat torus value out of range");
    return Complex(z);
  }
  static double positive(R x) {
    auto y = narrow(C(x)).real();
    if (!(y > 0)) throw std::underflow_error("flat torus area underflow");
    return y;
  }
  void initialize() {
    area();
    modulus();
    first_period();
    q_ = std::exp(two_pi_i * tau_);
    C e2{1}, prod{1}, qn = q_;
    for (R n = 1; n <= terms; ++n, qn *= q_) {
      auto r = n * qn / (1.L - qn);
      e2 -= 24.L * r;
      e4_ += 240.L * n * n * r;
      e6_ -= 504.L * n * n * n * n * r;
      prod *= 1.L - qn;
    }
    if (tau_ == C(0, 1)) e6_ = 0; // square symmetry, before dimensional rescaling
    eta_ = pi * pi / 3 * e2;
    delta_ = q_ * std::pow(prod, 24);
  }
  struct Reduced {
    C w, shift;
    R vertical;
  };
  Reduced reduce(Complex z) const {
    validate(z);
    C u = C(z) / scale_;
    auto b = std::round(u.imag() / tau_.imag());
    if (!(std::abs(b) < max_shift)) throw std::range_error("unresolved vertical translate");
    C v = u - b * tau_;
    auto a = std::round(v.real());
    if (!(std::abs(a) < max_shift)) throw std::range_error("unresolved horizontal translate");
    auto w = v - a;
    if (std::abs(w) <= 8 * std::numeric_limits<double>::epsilon() * (std::abs(a) + std::abs(b * tau_)))
      throw std::domain_error("lattice pole or unresolved displacement from pole");
    return {w, C(a) + b * tau_, b};
  }
  bool half_period(C w) const {
    auto twice = 2.L * w;
    auto difference = twice - std::round(twice.imag() / tau_.imag()) * tau_;
    return twice != C{} && difference.imag() == 0 && difference.real() == std::round(difference.real());
  }
  struct Series {
    C wp, dp, log_derivative, curvature;
    R negative_log;
  };
  Series series(C w) const {
    // Reflect before exponentiation. Every exponential has nonpositive real exponent,
    // even on the boundary of a very tall cell.
    R sign = w.imag() < 0 ? -1 : 1;
    w *= sign;
    C cot, csc2;
    R neglog;
    if (w.imag() < .25L) {
      auto s = std::sin(pi * w);
      cot = std::cos(pi * w) / s;
      csc2 = 1.L / (s * s);
      neglog = -std::log(2 * std::abs(s)) + pi * w.imag();
    } else {
      C v = std::exp(two_pi_i * w), d = 1.L - v;
      cot = C(0, -1) * (1.L + v) / d;
      csc2 = -4.L * v / (d * d);
      neglog = -std::log(std::abs(d));
    }
    C plus = std::exp(two_pi_i * (tau_ + w)), minus = std::exp(two_pi_i * (tau_ - w));
    C curvature = csc2;
    C qp = plus, qm = minus, qn = q_, wp = csc2 - 1.L / 3, dp = -2.L * cot * csc2, h = cot;
    for (R n = 1; n <= terms; ++n, qn *= q_, qp *= plus, qm *= minus) {
      C d = 1.L - qn, c = (qp + qm) / 2.L, s = C(0, -.5L) * (qp - qm) / d;
      wp += 8.L * n * (qn - c) / d;
      curvature -= 8.L * n * c / d;
      dp += 16.L * n * n * s;
      h += 4.L * s;
      // Expand both logarithms and sum the geometric series over product factors.
      neglog += std::real((qp + qm) / (n * d));
    }
    // Odd periodic functions vanish exactly at two-torsion points.
    if (half_period(w)) dp = 0;
    if (tau_ == C(0, 1) && std::abs(w.real()) == .5L && std::abs(w.imag()) == .5L) wp = 0;
    return {pi * pi * wp, sign * pi * pi * pi * dp, sign * pi * h, pi * pi * curvature, neglog};
  }
};

} // namespace physis::geometry

// Stationary exponential bias of a marked continuous-time quantum jump
// process. Sign convention E exp(field . totals). This is the bulk Doob
// dynamics. Finite-duration endpoint factors are in rare_paths.hpp.
#pragma once

#include <physis/quantum/currents.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::open::rare {

using currents::Detector;
using currents::Matrix;
using currents::Vector;

struct Spectral {
  double system = 0, background = 0;                    // contributions to the scaled log generating function
  double gap = std::numeric_limits<double>::infinity(); // real-part gap
  double eigen_condition = 1, effect_condition = 1;
  double left_error = 0, right_error = 0; // normalized eigen-equation residuals
  double similarity_error = 0, stationary_error = 0;
};

namespace impl {
using currents::impl::dot;
using currents::impl::finite;

inline void field(std::span<const double> v, std::size_t n) {
  if (v.size() != n || !std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); }))
    throw std::invalid_argument("rare: expected one finite coefficient per detector output");
}

inline Matrix covariance(const currents::Monitor& m) {
  const auto zero = m.spectrum(0);
  Matrix c(zero.n);
  for (std::size_t k = 0; k < c.a.size(); ++k)
    c.a[k] = finite(zero.a[k].real());
  return c;
}

inline Operator center(Operator h) {
  const double origin = h(0, 0).real();
  for (std::size_t j = 0; j < h.n; ++j)
    h(j, j) -= origin;
  return h;
}

struct Weights {
  Vector mass, delta;
  double dark = 0;
};

// The missing probability is an unobserved jump with zero increment.
// Keep the raw mass and the increment about one separately. expm1 is
// needed for small fields and the raw weights for large negative ones.
inline Weights bias(Detector& d, const Vector& field) {
  Weights w;
  for (auto& channel : d.jumps) {
    long double base = 0, reported = 0, delta = 0;
    for (auto& report : channel) {
      const double p = report.probability;
      if (!p) continue;
      const double x = dot(report.increments, field);
      const double tilted = finite(p * std::exp(x));
      if (!(tilted > 0)) throw std::range_error("rare: report weight underflow");
      report.probability = tilted;
      base += p;
      reported += tilted;
      delta += static_cast<long double>(p) * std::expm1(x);
    }
    const double total = finite(static_cast<double>(std::max(0.L, 1 - base) + reported));
    if (!(total > 0)) throw std::range_error("rare: degenerate jump mass");
    w.mass.push_back(total);
    w.delta.push_back(finite(static_cast<double>(delta)));
    for (auto& report : channel) {
      const auto p = report.probability;
      report.probability = std::min(1., p / total);
      if (p && !report.probability) throw std::range_error("rare: report probability underflow");
    }
  }
  long double dark = 0;
  for (auto& event : d.background) {
    if (!event.rate) continue;
    const double x = dot(event.increments, field);
    dark += static_cast<long double>(event.rate) * std::expm1(x);
    event.rate = finite(event.rate * std::exp(x));
    if (!(event.rate > 0)) throw std::range_error("rare: background rate underflow");
  }
  w.dark = finite(static_cast<double>(dark));
  return w;
}

inline Operator tilted(const Lindbladian& source, const Vector& delta, const Operator& x) {
  auto y = source.apply(x);
  for (std::size_t j = 0; j < delta.size(); ++j)
    if (delta[j]) detail::add(y, delta[j], source.jumps[j] * x * dagger(source.jumps[j]));
  detail::check(y, source.n);
  return y;
}

struct Mode {
  Operator right, left;
  double eigenvalue = 0, gap = std::numeric_limits<double>::infinity(), scale = 1;
  double right_error = 0, left_error = 0;
};

// A Hermitian basis has d^2 real coordinates. Using the unconstrained
// 2 d^2 real embedding here would spuriously duplicate the leading pole.
inline Mode leading(const Matrix& a, const Basis& basis, double tol) {
  if (a.n == 1)
    return {basis.front(), basis.front(), a(0, 0), std::numeric_limits<double>::infinity(),
            std::max(std::abs(a(0, 0)), std::numeric_limits<double>::min())};
  const double scale = currents::impl::norm(a);
  if (!(scale > 0)) throw std::domain_error("rare: no dominant mode");
  auto b = a;
  for (auto& x : b.a)
    x /= scale;
  auto eigenvalues = calx::linalg::eigenvalues(b);
  for (auto z : eigenvalues)
    finite(std::abs(z));
  if (eigenvalues.size() != a.n) throw std::runtime_error("rare: incomplete tilted spectrum");
  std::sort(eigenvalues.begin(), eigenvalues.end(), [](auto x, auto y) { return x.real() > y.real(); });
  const auto lambda = eigenvalues.front();
  const double gap = lambda.real() - eigenvalues[1].real();
  if (!(gap > tol && std::abs(lambda.imag()) <= tol))
    throw std::domain_error("rare: leading pole is not simple, real and separated");
  calx::linalg::Rectangular right(a.n, a.n), left(a.n, a.n);
  for (std::size_t i = 0; i < a.n; ++i) {
    b(i, i) -= lambda.real();
    for (std::size_t j = 0; j < a.n; ++j)
      right(j, i) = left(i, j) = b(i, j);
  }
  auto r = detail::kernel(basis, std::move(right), tol, 1.);
  auto l = detail::kernel(basis, std::move(left), tol, 1.);
  if (r.size() != 1 || l.size() != 1) throw std::domain_error("rare: unresolved tilted eigenspaces");
  const double tr = trace(r.front()).real();
  if (!(std::abs(tr) > tol)) throw std::domain_error("rare: leading density has zero trace");
  auto rho = (1 / tr) * r.front();
  const double overlap = detail::inner(l.front(), rho);
  if (!(std::abs(overlap) > tol)) throw std::domain_error("rare: nearly orthogonal left and right modes");
  auto effect = (1 / overlap) * l.front();
  auto residual = [&](const Operator& x, const Matrix& m) {
    Vector v;
    for (const auto& f : basis)
      v.push_back(detail::inner(f, x));
    const auto error = currents::impl::act(m, v);
    return std::sqrt(dot(error, error) / dot(v, v));
  };
  const auto er = residual(rho, b), el = residual(effect, calx::linalg::transpose(b));
  if (!(std::max(er, el) < 8 * tol)) throw std::runtime_error("rare: large tilted residual");
  return {std::move(rho), std::move(effect), finite(scale * lambda.real()), finite(scale * gap), scale, er, el};
}

inline double quadratic(const Matrix& c, std::span<const double> v) {
  field(v, c.n);
  const auto product = calx::linalg::multiply(c, v);
  return dot(v, product);
}
} // namespace impl

class Driven {
  Vector field_;
  Detector detector_;
  Operator left_, right_, gauge_, inverse_, steady_;
  Lindbladian model_;
  Vector mean_;
  Matrix covariance_;
  Spectral s_;

public:
  Driven(const Lindbladian& original, Detector detector, std::span<const double> field, double tolerance = 1e-9)
      : field_(field.begin(), field.end()), detector_(std::move(detector)) {
    const double tol = tolerance;
    if (!(tol >= 64 * std::numeric_limits<double>::epsilon() && tol <= 1e-4))
      throw std::invalid_argument("rare: invalid tolerance");
    detail::model(original, 1e-11);
    currents::impl::check(detector_, original.jumps.size());
    impl::field(field_, detector_.outputs);
    const auto d = original.n;
    detail::liouville_order(d);
    // Ignore any stale cached generator and fix the zero of energy before
    // products with a noncommuting effect.
    const Lindbladian source{d, impl::center(original.hamiltonian), original.jumps, {}};
    const auto weights = impl::bias(detector_, field_);
    s_.background = weights.dark;
    const auto basis = detail::hermitian_basis(d);
    Matrix a(basis.size());
    for (std::size_t j = 0; j < a.n; ++j) {
      const auto y = impl::tilted(source, weights.delta, basis[j]);
      for (std::size_t i = 0; i < a.n; ++i)
        a(i, j) = impl::finite(detail::inner(basis[i], y));
    }
    auto mode = impl::leading(a, basis, tol);
    left_ = std::move(mode.left);
    right_ = std::move(mode.right);
    s_.gap = mode.gap;
    s_.left_error = mode.left_error;
    s_.right_error = mode.right_error;
    s_.eigen_condition = detail::norm(left_) * detail::norm(right_);
    if (s_.eigen_condition * std::numeric_limits<double>::epsilon() > tol)
      throw std::domain_error("rare: ill-conditioned dominant eigenvalue");
    detail::state(source, right_); // positive semidefinite is sufficient for the right state
    const auto spec = detail::eigen(left_);
    if (!(spec.values.front() > tol * spec.values.back()))
      throw std::domain_error("rare: the leading left effect must be strictly positive and resolved");
    s_.effect_condition = spec.values.back() / spec.values.front();
    gauge_ = Operator(d);
    inverse_ = Operator(d);
    for (std::size_t k = 0; k < d; ++k) {
      const auto p = pure_state(spec.vectors[k]);
      const double root = std::sqrt(spec.values[k]);
      detail::add(gauge_, root, p);
      detail::add(inverse_, 1 / root, p);
    }
    const auto id = Operator::identity(d);
    if (!(detail::norm(gauge_ * inverse_ - id) < 16 * tol &&
          detail::norm(gauge_ * gauge_ - left_) < 16 * tol * detail::norm(left_)))
      throw std::runtime_error("rare: unresolved effect square root");

    // Trace against the normalized right mode avoids cancellation at
    // very small bias. The physical unweighted generator has zero trace.
    double growth = 0;
    auto effective = source.hamiltonian;
    std::vector<Operator> jumps;
    for (std::size_t j = 0; j < source.jumps.size(); ++j) {
      const auto& op = source.jumps[j];
      const auto loss = dagger(op) * op;
      if (d == 1) mode.scale = std::max(mode.scale, impl::finite(detail::norm(loss) * std::max(1., weights.mass[j])));
      growth = std::fma(weights.delta[j], detail::inner(loss, right_), growth);
      detail::add(effective, Complex{0, -.5}, loss);
      jumps.push_back(std::sqrt(weights.mass[j]) * (gauge_ * op * inverse_));
    }
    s_.system = impl::finite(growth);
    impl::finite(s_.system + s_.background);
    if (std::abs(s_.system - mode.eigenvalue) > 16 * tol * mode.scale)
      throw std::runtime_error("rare: inconsistent scaled log generating function");
    const auto k = gauge_ * effective * inverse_;
    model_ = lindbladian(.5 * (k + dagger(k)), jumps);
    steady_ = gauge_ * right_ * gauge_;
    detail::state(model_, steady_);
    for (const auto& f : basis) {
      const auto mapped = gauge_ * f * gauge_;
      const auto expected = gauge_ * impl::tilted(source, weights.delta, f) * gauge_ - s_.system * mapped;
      const auto actual = model_.apply(mapped);
      const double error = detail::norm(expected - actual) / (mode.scale * detail::norm(left_));
      s_.similarity_error = std::max(s_.similarity_error, impl::finite(error));
    }
    if (s_.similarity_error > 32 * tol) throw std::runtime_error("rare: Doob similarity residual");
    const currents::Monitor measured(model_, detector_, tol);
    s_.stationary_error = detail::norm(measured.dynamics().steady - steady_);
    if (s_.stationary_error > 32 * tol) throw std::runtime_error("rare: Doob stationary residual");
    mean_ = measured.mean();
    covariance_ = impl::covariance(measured);
  }

  const Lindbladian& model() const { return model_; }
  const Detector& detector() const { return detector_; }
  const Spectral& diagnostics() const { return s_; }
  const Vector& field() const { return field_; }
  const Operator& left() const { return left_; }
  const Operator& right() const { return right_; }
  const Operator& gauge() const { return gauge_; }
  const Operator& inverse_gauge() const { return inverse_; }
  const Operator& steady() const { return steady_; }
  double theta() const { return s_.system + s_.background; }
  const Vector& gradient() const { return mean_; }
  const Matrix& hessian() const { return covariance_; }
  double cost() const { return impl::finite(impl::dot(field_, mean_) - theta()); }
};

struct Point {
  double bias, theta, current, susceptibility, cost, gap;
  double absolute_rate, shot; // first absolute and second raw projected mark rates
};

inline Point point(const Lindbladian& l, const Detector& d, std::span<const double> direction, double bias,
                   double tolerance = 1e-9) {
  impl::field(direction, d.outputs);
  if (!std::isfinite(bias) || std::all_of(direction.begin(), direction.end(), [](double x) { return x == 0; }))
    throw std::invalid_argument("rare: invalid bias or zero direction");
  Vector field;
  for (double x : direction)
    field.push_back(impl::finite(bias * x));
  const Driven driven(l, d, field, tolerance);
  double absolute = 0, shot = 0;
  auto mark = [&](double rate, const Vector& output) {
    const double x = impl::dot(direction, output);
    absolute = impl::finite(std::fma(rate, std::abs(x), absolute));
    shot = impl::finite(std::fma(rate * x, x, shot));
  };
  for (std::size_t j = 0; j < l.jumps.size(); ++j) {
    const auto& op = driven.model().jumps[j];
    const double rate = std::max(0., trace(op * driven.steady() * dagger(op)).real());
    for (const auto& report : driven.detector().jumps[j])
      mark(rate * report.probability, report.increments);
  }
  for (const auto& event : driven.detector().background)
    mark(event.rate, event.increments);
  return {bias,
          driven.theta(),
          impl::dot(direction, driven.gradient()),
          impl::quadratic(driven.hessian(), direction),
          driven.cost(),
          driven.diagnostics().gap,
          absolute,
          shot};
}

// Legendre dual along one direction. Require an interior, resolved
// solution. Do not extrapolate through singular modes or sample edges.
inline Point target(const Lindbladian& l, const Detector& d, std::span<const double> direction, double current, double low,
                    double high, double tolerance = 1e-9) {
  if (!(std::isfinite(current) && low < high)) throw std::invalid_argument("rare: invalid target bracket");
  auto left = point(l, d, direction, low, tolerance), right = point(l, d, direction, high, tolerance);
  if (!(left.current < current && current < right.current))
    throw std::invalid_argument("rare: bracket does not strictly enclose target current");
  // Use the local absolute mark rate, since a remote bracket endpoint
  // can exceed the target by many orders of magnitude.
  for (int i = 0; i < 128; ++i) {
    const double mid = std::midpoint(left.bias, right.bias);
    if (mid == left.bias || mid == right.bias) break;
    auto x = point(l, d, direction, mid, tolerance);
    if (x.current < left.current - tolerance * std::max(x.absolute_rate, left.absolute_rate) ||
        x.current > right.current + tolerance * std::max(x.absolute_rate, right.absolute_rate))
      throw std::runtime_error("rare: inconsistent convexity on the bracket");
    if (std::abs(x.current - current) <= tolerance * std::max(x.absolute_rate, std::abs(current)) &&
        x.susceptibility > tolerance * x.shot)
      return x;
    if (x.current < current)
      left = x;
    else
      right = x;
  }
  throw std::domain_error("rare: field unresolved or current flat");
}

} // namespace physis::quantum::open::rare

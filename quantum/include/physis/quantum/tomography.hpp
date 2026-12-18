// Shot-based tomography in chronological order. All unknowns have trace one,
// including channels and causal combs. See tomography.md for conventions.
#pragma once

#include <physis/quantum/process_tensor.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::tomography {

namespace detail {
using open::detail::add;
using open::detail::check;
using open::detail::eigen;
using open::detail::inner;
using open::detail::norm;
using open::memory_detail::tol;

inline Operator hermitian(const Operator& x) { return .5 * x + .5 * dagger(x); }

// Orthogonal projection in the real Hilbert-Schmidt metric. Tracing out
// the last output must leave a causal prefix times a maximally mixed input.
// The minimum-norm lift of a correction to a partial trace appends I/d.
inline Operator causal(const Operator& x, std::size_t d, double mass) {
  if (x.n == d || x.n == 1) return x + ((mass - trace(x).real()) / x.n) * Operator::identity(x.n);
  auto reduced = partial_trace_b(x, x.n / d, d);
  auto prev = causal(partial_trace_b(reduced, x.n / d / d, d), d, mass);
  const auto unif = (1. / d) * Operator::identity(d);
  return x + kron(kron(prev, unif) - reduced, unif);
}

inline void positive(const Operator& e, std::size_t n) {
  check(e, n);
  const double scale = norm(e);
  if (norm(e - dagger(e)) > tol * scale || eigen(e).values.front() < -tol * scale)
    throw std::invalid_argument("tomography: expected a positive effect");
}
} // namespace detail

// Odd number of legs: initial state and zero or more channels (ProcessTensor).
// Even number: open initial input, one or more channels (quantum comb).
class Space {
  std::size_t d_, slots_, n_, scale_;
  bool input_;
  Space(std::size_t d, std::size_t slots, bool input, std::size_t limit)
      : d_(d), slots_(slots), n_(open::memory_detail::order(d, slots, input ? d : 1, limit)), scale_(input ? d : 1),
        input_(input) {
    for (std::size_t i = 0; i < slots; i++)
      scale_ *= d;
  }
  Operator project(const Operator& x, double mass) const {
    detail::check(x, n_);
    auto y = detail::causal(detail::hermitian(x), d_, mass);
    detail::check(y, n_);
    return y;
  }

public:
  static Space state(std::size_t d) { return process(d, 0); }
  static Space process(std::size_t d, std::size_t slots, std::size_t limit = 1024) { return {d, slots, false, limit}; }
  static Space channel(std::size_t d) { return comb(d, 1); }
  static Space comb(std::size_t d, std::size_t stages, std::size_t limit = 1024) {
    if (!stages) throw std::invalid_argument("tomography: empty channel comb");
    return {d, stages - 1, true, limit};
  }
  std::size_t dimension() const { return d_; }
  std::size_t slots() const { return slots_; }
  std::size_t order() const { return n_; }
  std::size_t choi_trace() const { return scale_; }
  bool initial_input() const { return input_; }
  std::size_t parameters() const {
    std::size_t r = 0, n = n_;
    while (n > d_) {
      r += n * n - (n / d_) * (n / d_);
      n /= d_ * d_;
    }
    return r + n * n - 1;
  }
  Operator center() const { return (1. / n_) * Operator::identity(n_); }
  Operator affine(const Operator& x) const { return project(x, 1); }
  Operator tangent(const Operator& x) const { return project(x, 0); }
  void validate(const Operator& x) const {
    if (detail::norm(x - affine(x)) > detail::tol || detail::eigen(x).values.front() < -detail::tol)
      throw std::invalid_argument("tomography: expected a physical normalized estimate");
  }
  // Return to the unnormalized conventions of choi_apply or ProcessTensor.
  Operator choi(const Operator& x) const {
    validate(x);
    return static_cast<double>(scale_) * x;
  }
};

// Projection onto the density matrices (spectral Euclidean simplex).
namespace detail {
// In the real 2n representation each eigenvalue is doubled. Retain
// *both* copies, projecting to trace two and averaging the two blocks.
// This avoids choosing individual complex eigenvectors within unresolved
// clusters of almost zero eigenvalues at the positive cone's boundary.
inline Operator density(const Operator& x) {
  const auto n = x.n;
  const auto scale = norm(x);
  if (scale == 0) return (1. / n) * Operator::identity(n);
  calx::linalg::Matrix block(2 * n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      const auto v = x(i, j) / scale;
      block(i, j) = block(i + n, j + n) = v.real();
      block(i + n, j) = v.imag();
      block(i, j + n) = -v.imag();
    }
  auto e = calx::linalg::symmetric_eigen(block);
  const double high = e.values.back();
  double shift = -2, sum = 0;
  std::size_t kept = 0;
  for (auto k = 2 * n; k--;) {
    const double delta = (e.values[k] - high) * scale;
    if (delta <= shift) break;
    sum += delta;
    shift = (sum - 2) / ++kept;
  }
  Operator y(n);
  std::vector<Complex> v(n);
  for (std::size_t k = 2 * n - kept; k < 2 * n; k++) {
    for (std::size_t j = 0; j < n; j++)
      v[j] = Complex(e.vectors(j, k), e.vectors(j + n, k));
    const double weight = .5 * ((e.values[k] - high) * scale - shift);
    add(y, weight, open::memory_detail::outer(v, v));
  }
  return y;
}

// Minimize a supporting plane over the larger set of all density
// matrices. Adding any affine normal to the gradient preserves its
// inner products with feasible displacements.
inline double objective_bound(const Operator& h, const Operator& feasible) {
  const double gap = inner(h, feasible) - eigen(h).values.front();
  if (!std::isfinite(gap)) throw std::range_error("tomography: unrepresentable certificate");
  return std::max(0., gap);
}
} // namespace detail

struct ProjectionOptions {
  double tolerance = 1.e-12;
  std::size_t iterations = 2000;
};

struct Projection {
  Operator estimate; // affine, PSD up to roundoff when converged
  Operator normal;   // Dykstra correction orthogonal to the affine space's tangents
  double residual;   // distance between simplex and affine steps
  std::size_t iterations;
  bool converged;
  double gap; // bound on excess half squared Frobenius distance
};

// Dykstra, retaining both corrections. Projecting once onto each constraint
// in isolation need not yield a feasible point or a nearest one.
inline Projection physical_projection(const Space& space, const Operator& raw, ProjectionOptions options = {}) {
  if (!(options.tolerance > 0 && options.tolerance <= detail::tol) || !options.iterations)
    throw std::invalid_argument("tomography: invalid projection budget or tolerance");
  auto x = space.affine(raw);
  Operator p(x.n), q = detail::hermitian(raw) - x;
  double residual = 0;
  for (std::size_t k = 0; k < options.iterations; k++) {
    auto y = detail::density(x + p);
    p = x + p - y;
    // q belongs to the affine normal space and cannot affect this projection.
    auto z = space.affine(y);
    q = q + (y - z);
    residual = detail::norm(y - z);
    if (residual <= options.tolerance) {
      // Guard against tiny negative eigenvalues on the boundary. Mixing
      // with I/n preserves causality and leaves exact interior points alone.
      const double low = detail::eigen(z).values.front();
      if (low < 0) {
        const double shift = -low * z.n;
        z = (1. / (1 + shift)) * (z + shift * space.center());
      }
      q = q - space.tangent(q);
      const auto bound = detail::objective_bound(z - detail::hermitian(raw) + q, z);
      return {std::move(z), std::move(q), residual, k + 1, true, bound};
    }
    x = std::move(z);
  }
  return {std::move(x), std::move(q), residual, options.iterations, false, std::numeric_limits<double>::infinity()};
}

using Effects = std::vector<Operator>;
using Instrument = std::vector<open::Intervention>;
using Counts = std::vector<std::uint64_t>;

namespace detail {
inline void povm(std::span<const Operator> readout, std::size_t d) {
  Operator sum(d);
  for (const auto& e : readout) {
    positive(e, d);
    add(sum, 1., e);
  }
  if (norm(sum - Operator::identity(d)) > tol) throw std::invalid_argument("tomography: incomplete readout");
}

// Every recorded branch is included. Completeness refers to all its Kraus
// operators together, not to a channel for each individual outcome.
inline Effects branches(const Instrument& instrument, std::size_t d) {
  Effects out;
  Operator sum(d);
  for (const auto& op : instrument) {
    open::memory_detail::check_kraus(op, d, false);
    for (const auto& k : op)
      add(sum, 1., dagger(k) * k);
    out.push_back(static_cast<double>(d) * transpose(kraus_to_choi(op)));
  }
  if (norm(sum - Operator::identity(d)) > tol) throw std::invalid_argument("tomography: incomplete instrument");
  return out;
}

inline Effects product(const Effects& a, std::span<const Operator> b) {
  Effects c;
  if (b.empty() || a.size() > c.max_size() / b.size()) throw std::length_error("tomography: invalid outcome count");
  c.reserve(a.size() * b.size());
  for (const auto& x : a)
    for (const auto& y : b)
      c.push_back(kron(x, y));
  return c;
}

inline Effects tester(const Space& space, Effects start, std::span<const Instrument> controls,
                      std::span<const Operator> readout) {
  povm(readout, space.dimension());
  for (const auto& step : controls)
    start = product(start, branches(step, space.dimension()));
  return product(start, readout);
}
} // namespace detail

// Branch k measures the kth POVM effect and prepares the kth state.
// Identical preparations implement a causal break; differing ones implement
// feed-forward. Zero effects are allowed and keep their outcome positions.
inline Instrument measure_prepare(std::span<const Operator> effects, std::span<const Operator> preparations) {
  if (effects.empty() || effects.size() != preparations.size())
    throw std::invalid_argument("tomography: need one preparation per outcome");
  const auto d = effects.front().n;
  open::memory_detail::joint_order(d, 1);
  detail::povm(effects, d);
  Instrument result;
  for (std::size_t k = 0; k < effects.size(); k++) {
    open::memory_detail::state(preparations[k], d);
    auto a = detail::eigen(effects[k]), b = detail::eigen(preparations[k]);
    open::Intervention op;
    for (std::size_t i = 0; i < d; i++)
      for (std::size_t j = 0; j < d; j++)
        if (a.values[i] > 0 && b.values[j] > 0)
          op.push_back(std::sqrt(a.values[i] * b.values[j]) * open::memory_detail::outer(b.vectors[j], a.vectors[i]));
    if (op.empty()) op.emplace_back(d);
    result.push_back(std::move(op));
  }
  return result;
}

// The terminal outcome is the fastest varying index. Inputs are transposed
// in the computational basis (adjoints would reverse complex coherences).
inline Effects channel_tester(const Operator& input, std::span<const Operator> readout,
                              std::span<const Instrument> controls = {}) {
  const auto d = input.n;
  const auto space = Space::comb(d, 1 + controls.size());
  open::memory_detail::state(input, d);
  return detail::tester(space, {static_cast<double>(d) * transpose(input)}, controls, readout);
}

inline Effects process_tester(std::size_t d, std::span<const Instrument> controls, std::span<const Operator> readout) {
  return detail::tester(Space::process(d, controls.size()), {Operator::identity(1)}, controls, readout);
}

inline void validate_tester(const Space& space, std::span<const Operator> effects) {
  const auto n = space.order();
  Operator sum(n);
  for (const auto& e : effects) {
    detail::positive(e, n);
    detail::add(sum, 1., e);
  }
  // The sum may differ from I, but must evaluate to 1 for *every*
  // point of the affine hull, including unprobed directions.
  if (std::abs(trace(sum) / double(n) - 1.) > detail::tol ||
      detail::norm(space.tangent(sum)) > detail::tol * detail::norm(sum))
    throw std::invalid_argument("tomography: unnormalized tester");
}

inline std::vector<double> probabilities(const Space& space, const Operator& x, std::span<const Operator> effects) {
  space.validate(x);
  validate_tester(space, effects);
  std::vector<double> p;
  for (const auto& e : effects)
    p.push_back(detail::inner(e, x));
  return p;
}

} // namespace physis::quantum::tomography

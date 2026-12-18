// Distance from B to the CPTP postprocessings of A, in half diamond
// norm. Input-first trace-one Choi convention throughout. See
// divisibility.md for the two conic problems and the witness semantics.
#pragma once
#include <physis/quantum/tomography.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>

namespace physis::quantum::divisibility {

class Channel {
  std::size_t d_;
  Operator state_;

public:
  // Matches tomography::Space::channel, including the input marginal I/d.
  Channel(std::size_t d, Operator state) : d_(d), state_(std::move(state)) {
    tomography::Space::channel(d_).validate(state_);
  }
  static Channel from_choi(std::size_t d, const Operator& j) {
    open::detail::choi(j, d);
    return Channel(d, (1. / d) * j);
  }
  static Channel identity(std::size_t d) {
    tomography::Space::channel(d);
    return from_choi(d, kraus_to_choi({Operator::identity(d)}));
  }
  std::size_t dimension() const { return d_; }
  const Operator& state() const { return state_; }
  Operator choi() const { return double(d_) * state_; }
};

namespace detail {
using open::detail::check;
using open::detail::inner;
using open::detail::norm;
using tomography::detail::hermitian;

inline std::size_t common(const Channel& a, const Channel& b) {
  if (a.dimension() != b.dimension()) throw std::invalid_argument("divisibility: channel dimension mismatch");
  return a.dimension();
}
inline Operator reduce(const Operator& x, std::size_t d) { return partial_trace_b(x, d, d); }
inline Operator lift(const Operator& y) { return kron(y, Operator::identity(y.n)); }

// x -> Choi(x after a). Evaluated on arbitrary Hermitian matrices, so
// the same linear operator can act on extrapolated primal iterates.
inline Operator link(const Channel& a, const Operator& x, bool adjoint = false) {
  const auto d = a.dimension();
  Operator y(x.n);
  for (std::size_t i = 0; i < d; ++i)
    for (std::size_t j = 0; j < d; ++j)
      for (std::size_t k = 0; k < d; ++k)
        for (std::size_t l = 0; l < d; ++l) {
          auto z = double(d) * a.state()(i * d + k, j * d + l);
          if (z == Complex{}) continue;
          for (std::size_t r = 0; r < d; ++r)
            for (std::size_t s = 0; s < d; ++s) {
              if (adjoint)
                y(k * d + r, l * d + s) += std::conj(z) * x(i * d + r, j * d + s);
              else
                y(i * d + r, j * d + s) += z * x(k * d + r, l * d + s);
            }
        }
  return hermitian(y);
}

// Retain both real representations within repeated eigenvalue clusters.
// Reconstruct each positive part as a sum of outer products.
struct Parts {
  double low, high;
  Operator positive;
};
inline Parts parts(const Operator& x, bool vectors = true) {
  const auto n = x.n;
  const double scale = norm(x);
  if (!scale) return {0, 0, vectors ? Operator(n) : Operator()};
  calx::linalg::Matrix block(2 * n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      const auto v = x(i, j) / scale;
      block(i, j) = block(i + n, j + n) = v.real();
      block(i + n, j) = v.imag();
      block(i, j + n) = -v.imag();
    }
  auto eig = calx::linalg::symmetric_eigen(block);
  auto low = eig.values.front() * scale, high = eig.values.back() * scale;
  if (!std::isfinite(low) || !std::isfinite(high)) throw std::range_error("divisibility: nonfinite eigenvalue");
  if (!vectors) return {low, high, {}};
  if (low >= 0) return {low, high, x};
  Operator p(n);
  for (std::size_t k = 0; k < 2 * n; ++k) {
    auto weight = .5 * scale * std::max(0., eig.values[k]);
    if (!weight) continue;
    for (std::size_t i = 0; i < n; ++i) {
      auto v = weight * Complex(eig.vectors(i, k), eig.vectors(i + n, k));
      for (std::size_t j = 0; j < n; ++j)
        p(i, j) += v * Complex(eig.vectors(j, k), -eig.vectors(j + n, k));
    }
  }
  return {low, high, hermitian(p)};
}
inline Operator shift(Operator a, double s) {
  for (std::size_t i = 0; i < a.n; ++i)
    a(i, i) += s;
  return a;
}
inline double low(const Operator& a) { return parts(a, false).low; }
inline double high(const Operator& a) { return parts(a, false).high; }
inline double guard(double scale) { return 128 * std::numeric_limits<double>::epsilon() * std::max(1., scale); }
} // namespace detail

inline Channel compose(const Channel& early, const Channel& next) {
  const auto d = detail::common(early, next);
  return Channel(d, detail::link(early, next.state()));
}

// Every feasible relay and cover supplies an upper bound. The tester
// and the Hermitian majorant give a lower bound against ALL relays.
struct Primal {
  Operator relay, cover;
};
struct Dual {
  Operator reference, effect, majorant;
};
struct Interval {
  double lower, upper;
  double gap() const { return upper - lower; }
};
struct Certificate {
  Primal primal;
  Dual dual;
  Interval distance;
};

namespace detail {
inline double upper(const Primal& p, std::size_t d) { return double(d) * high(reduce(p.cover, d)); }
inline double lower(const Dual& w, const Channel& b) {
  return double(b.dimension()) * inner(b.state(), w.effect) - trace(w.majorant).real();
}
inline Primal feasible(const Channel& a, const Channel& b, const Operator& x, const Operator& z) {
  auto d = a.dimension();
  // x lies in the affine space. Shift and rescale without disturbing
  // the trace-preserving equality. z must majorize both zero and R.
  auto pad = guard(norm(x));
  auto s = std::max(0., pad - low(x));
  auto relay = (1. / (1 + s * x.n)) * shift(x, s);
  auto residual = hermitian(b.state() - link(a, relay));
  auto slack = std::max({0., -low(z), -low(z - residual)}) + guard(norm(z));
  auto cover = shift(z, slack);
  // Early in the solve R_+ can be much tighter than a shifted iterate.
  auto plus = parts(residual).positive;
  plus = shift(plus, guard(norm(plus)));
  if (high(reduce(plus, d)) < high(reduce(cover, d))) cover = std::move(plus);
  if (high(reduce(cover, d)) > 1. / d) cover = b.state();
  return {std::move(relay), std::move(cover)};
}
inline Dual feasible(const Channel& a, const Operator& rho, const Operator& q, const Operator& h) {
  auto d = a.dimension();
  // q and h are positive parts. Repair q <= rho tensor I by a shift
  // before normalizing both members of the tester by the same factor.
  auto delta = std::max(0., -low(lift(rho) - q)) + guard(norm(q));
  auto scale = 1. / (trace(rho).real() + d * delta);
  auto sigma = scale * shift(rho, delta), effect = scale * q;
  auto f = link(a, effect, true);
  auto y = (1. / d) * reduce(scale * h + f, d);
  y = shift(y, high(f - lift(y)) + guard(norm(y)));
  return {std::move(sigma), std::move(effect), std::move(y)};
}
inline bool hermitian_within(const Operator& x, std::size_t n, double tol) {
  check(x, n);
  return norm(x - dagger(x)) <= tol;
}
} // namespace detail

// Check feasibility and evaluate the two objectives independently
// of any optimizer history. Absolute tolerances cover roundoff only.
inline bool verify(const Channel& a, const Channel& b, const Certificate& c, double tol = 1.e-9) {
  using namespace detail;
  open::detail::tolerance(tol);
  const auto d = common(a, b), n = d * d;
  const auto& [x, z] = c.primal;
  const auto& [rho, q, y] = c.dual;
  auto [l, u] = c.distance;
  try {
    if (!(0 <= l && l <= u && u <= 1)) return false;
    if (!hermitian_within(x, n, tol) || !hermitian_within(z, n, tol) || !hermitian_within(rho, d, tol) ||
        !hermitian_within(q, n, tol) || !hermitian_within(y, d, tol))
      return false;
    if (norm(reduce(x, d) - (1. / d) * Operator::identity(d)) > tol || std::abs(trace(rho) - 1.) > tol) return false;
    if (low(x) < -tol || low(z) < -tol || low(z + link(a, x) - b.state()) < -tol) return false;
    if (low(rho) < -tol || low(q) < -tol || low(lift(rho) - q) < -tol || low(lift(y) - link(a, q, true)) < -tol)
      return false;
    return u + tol >= std::min(1., upper(c.primal, d)) && l - tol <= std::max(0., lower(c.dual, b));
  } catch (const std::logic_error&) {
    return false;
  } catch (const std::range_error&) {
    return false;
  }
}

struct Options {
  double tolerance = 1.e-7; // absolute half-diamond gap
  std::size_t iterations = 12000;
  std::size_t check_every = 20;
  double balance = 1.; // primal/dual step scaling
};
struct Result {
  Certificate certificate;
  std::size_t iterations;
  bool converged;
};

namespace detail {
// The distance and prediction programs share a linear operator. In
// the latter, a hard budget on the partial trace of the cover replaces
// its largest-eigenvalue penalty. The payoff then acts on the relay.
struct Iteration {
  std::size_t d;
  tomography::Space space;
  Operator x, z, xb, zb, rho, h, p, q;
  double tau, sigma;
  Iteration(std::size_t dim, Options options)
      : d(dim), space(tomography::Space::channel(d)), x(space.center()), z(d * d), xb(x), zb(z),
        rho((1. / d) * Operator::identity(d)), h(z), p(z), q(z) {
    open::detail::tolerance(options.tolerance);
    if (!options.iterations || !options.check_every || !(options.balance >= 1.e-3 && options.balance <= 1.e3))
      throw std::invalid_argument("divisibility: invalid solver options");
    // ||C_A||_{2->2} <= sqrt(d). Use the larger of the two column
    // bounds for the stacked primal operator in divisibility.md.
    double base = .98 / std::sqrt(std::max(1. + 2. * d, 3. + d));
    tau = base * options.balance;
    sigma = base / options.balance;
  }
  void step(const Channel& early, const Channel& late, const Operator* payoff = nullptr, double budget = 0) {
    h = parts(h - sigma * xb).positive;
    p = parts(p - sigma * zb).positive;
    q = parts(q - sigma * (zb + link(early, xb) - late.state())).positive;
    auto reduced = rho + sigma * reduce(zb, d);
    rho = payoff ? parts(shift(reduced, -sigma * budget / d)).positive : tomography::detail::density(reduced);
    auto gradient = h + link(early, q, true);
    if (payoff) gradient = gradient + *payoff;
    auto next = space.affine(x + tau * gradient);
    auto cover = hermitian(z + tau * (p + q - lift(rho)));
    xb = 2. * next - x;
    zb = 2. * cover - z;
    x = std::move(next);
    z = std::move(cover);
  }
};
} // namespace detail

// Chambolle-Pock splitting, with the trace equality and trace-one
// reference state treated by proximal maps. Strong duality holds by
// strict feasibility. Stopping uses the feasible primal-dual gap.
inline Result compare(const Channel& early, const Channel& late, Options options = {}) {
  using namespace detail;
  auto d = common(early, late);
  Iteration state(d, options);
  Certificate best;
  for (std::size_t it = 0; it < options.iterations; ++it) {
    state.step(early, late);
    if ((it + 1) % options.check_every && it + 1 < options.iterations) continue;

    auto primal = feasible(early, late, state.x, state.z);
    auto dual = feasible(early, state.rho, state.q, state.h);
    auto u = std::clamp(upper(primal, d), 0., 1.);
    auto l = std::clamp(lower(dual, late), 0., 1.);
    if (!best.primal.relay.n || u < best.distance.upper) {
      best.primal = std::move(primal);
      best.distance.upper = u;
    }
    if (!best.dual.effect.n || l > best.distance.lower) {
      best.dual = std::move(dual);
      best.distance.lower = l;
    }
    if (best.distance.gap() < -1.e-10) throw std::runtime_error("divisibility: inconsistent bounds");
    best.distance.lower = std::min(best.distance.lower, best.distance.upper);
    bool ok = best.distance.gap() <= options.tolerance;
    if (ok || it + 1 == options.iterations) {
      if (!verify(early, late, best)) throw std::runtime_error("divisibility: failed feasibility audit");
      return {std::move(best), it + 1, ok};
    }
  }
  throw std::logic_error("divisibility: exhausted empty iteration budget");
}

} // namespace physis::quantum::divisibility

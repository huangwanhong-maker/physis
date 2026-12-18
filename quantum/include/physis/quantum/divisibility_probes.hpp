// State and ancilla witnesses for sampled CP-divisibility. See
// divisibility.md for rank decisions and signs of the binary payoffs.
#pragma once

#include <physis/quantum/divisibility.hpp>
#include <optional>

namespace physis::quantum::divisibility {

struct Backflow {
  Operator first, second;
  double before, after;
  double increase() const { return after - before; }
  // Trace distance is contractive under every candidate postprocessing.
  double distance_lower() const { return std::max(0., .5 * increase()); }
};

inline Backflow distinguish(const Channel& a, const Channel& b, Operator first, Operator second) {
  const auto d = detail::common(a, b);
  auto space = tomography::Space::state(d);
  space.validate(first);
  space.validate(second);
  auto distance = [&](const Channel& c) {
    auto diff = choi_apply(c.choi(), first - second);
    auto p = detail::parts(detail::hermitian(diff)).positive;
    return trace(p).real() - .5 * trace(diff).real();
  };
  double early = distance(a), late = distance(b);
  return {std::move(first), std::move(second), early, late};
}

struct QubitGrowth {
  // Maximum difference of squared distances over antipodal pure inputs.
  // A negative number means every nontrivial pair strictly contracts.
  double squared_increase;
  Backflow pair;
};

inline QubitGrowth qubit_growth(const Channel& a, const Channel& b) {
  if (detail::common(a, b) != 2) throw std::invalid_argument("divisibility: expected two qubit channels");
  auto gram = [](const Channel& c) {
    open::Basis v = {pauli_x(), pauli_y(), pauli_z()};
    for (auto& x : v)
      x = choi_apply(c.choi(), x);
    calx::linalg::Matrix g(3);
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        g(i, j) = .5 * detail::inner(v[i], v[j]);
    return g;
  };
  auto x = gram(a), y = gram(b);
  auto e = calx::linalg::symmetric_eigen(y - x);
  auto id = Operator::identity(2);
  auto axis = e.vectors(0, 2) * pauli_x() + e.vectors(1, 2) * pauli_y() + e.vectors(2, 2) * pauli_z();
  return {e.values.back(), distinguish(a, b, .5 * (id + axis), .5 * (id - axis))};
}

namespace detail {
// Traceless Hilbert-Schmidt orthonormal basis. Each successive diagonal
// vector has k copies of +1 and a single -k, before normalization.
inline open::Basis traceless(std::size_t d) {
  open::Basis b;
  for (std::size_t k = 1; k < d; ++k) {
    Operator m(d);
    for (std::size_t i = 0; i < k; ++i)
      m(i, i) = 1.;
    m(k, k) = -double(k);
    b.push_back((1. / std::sqrt(double(k) * (k + 1))) * m);
    for (std::size_t i = 0; i < k; ++i)
      for (Complex z : {Complex(1), Complex(0, 1)}) {
        Operator y(d);
        y(k, i) = z / std::sqrt(2.);
        y(i, k) = std::conj(y(k, i));
        b.push_back(std::move(y));
      }
  }
  return b;
}
} // namespace detail

struct Identifiability {
  std::size_t rank;            // of earlier map on all Hermitian inputs, including trace
  std::size_t free_parameters; // real TP, Hermiticity-preserving extensions, before positivity
  double kernel_leakage;       // largest HS gain of the later map on the numerical kernel
  std::optional<Backflow> witness;
};

inline Identifiability identifiability(const Channel& a, const Channel& b, double tolerance = 1.e-10) {
  const auto d = detail::common(a, b), n = d * d;
  open::detail::tolerance(tolerance);
  auto basis = detail::traceless(d);
  auto early = a.choi(), late = b.choi();
  auto kernel =
      open::detail::restrict_basis(basis, [&](const Operator& x) { return choi_apply(early, x); }, tolerance, 1.);
  const auto k = kernel.size();
  if (!k) return {n, 0, 0, {}};
  open::Basis out;
  for (const auto& x : kernel)
    out.push_back(choi_apply(late, x));
  calx::linalg::Matrix loss(k);
  double scale = 0;
  for (std::size_t i = 0; i < k; ++i)
    for (std::size_t j = 0; j < k; ++j) {
      loss(i, j) = detail::inner(out[i], out[j]);
      scale = std::max(scale, std::abs(loss(i, j)));
    }
  if (scale)
    for (auto& v : loss.a)
      v /= scale;
  auto e = calx::linalg::symmetric_eigen(loss);
  Operator x(d);
  for (std::size_t i = 0; i < k; ++i)
    open::detail::add(x, e.vectors(i, k - 1), kernel[i]);
  // Orthogonal density matrices obtained by the Jordan decomposition.
  auto p = detail::parts(x).positive, q = detail::parts(-1. * x).positive;
  auto pair = distinguish(a, b, (1. / trace(p).real()) * p, (1. / trace(q).real()) * q);
  return {n - k, k * (n - 1), std::sqrt(std::max(0., scale * e.values.back())), std::move(pair)};
}

// Reference comes first. The purification is vec(sqrt(reference)), with
// the second factor sent through the channel. The cap holds for every
// possible CPTP relay after the fitted early channel.
struct Probe {
  Operator preparation; // normalized pure joint state
  Operator readout;     // binary effect on reference and channel output
  Operator tester;      // probability = inner(tester, normalized Choi)
  Operator majorant;    // dual upper bound for every postprocessing
  double cap() const { return std::min(1., trace(majorant).real()); }
  double probability(const Channel& b) const {
    detail::check(tester, b.state().n);
    return detail::inner(tester, b.state());
  }
};

// Independently check that the concrete joint experiment implements
// the claimed linear payoff, including the discrimination cap.
inline bool verify(const Channel& early, const Probe& p, double tol = 1.e-8) {
  using namespace detail;
  open::detail::tolerance(tol);
  auto d = early.dimension(), n = d * d;
  try {
    if (!hermitian_within(p.preparation, n, tol) || !hermitian_within(p.readout, n, tol) ||
        !hermitian_within(p.tester, n, tol) || !hermitian_within(p.majorant, d, tol))
      return false;
    if (std::abs(trace(p.preparation) - 1.) > tol || low(p.preparation) < -tol || low(p.readout) < -tol ||
        high(p.readout) > 1. + tol)
      return false;
    Operator tester(n);
    for (std::size_t i = 0; i < d; ++i)
      for (std::size_t j = 0; j < d; ++j)
        for (std::size_t k = 0; k < d; ++k)
          for (std::size_t l = 0; l < d; ++l)
            for (std::size_t r = 0; r < d; ++r)
              for (std::size_t s = 0; s < d; ++s)
                tester(k * d + r, l * d + s) +=
                    double(d) * std::conj(p.preparation(i * d + k, j * d + l)) * p.readout(i * d + r, j * d + s);
    return norm(p.tester - tester) <= tol && low(lift(p.majorant) - link(early, (1. / d) * tester, true)) >= -tol;
  } catch (const std::logic_error&) {
    return false;
  } catch (const std::range_error&) {
    return false;
  }
}

inline Probe probe(const Channel& early, const Channel& late, const Certificate& c, double mixing = 1.e-6) {
  auto d = detail::common(early, late);
  if (!verify(early, late, c) || !(mixing >= 1.e-8 && mixing <= 1))
    throw std::invalid_argument("divisibility: invalid witness or probe mixing");
  auto& [rho, q, y] = c.dual;
  // Mix in a coin flip on a maximally entangled input to condition
  // the inverse square root. Only the old advantage is attenuated.
  auto sigma = detail::shift((1. - mixing) * rho, mixing / d);
  auto effect = detail::shift((1. - mixing) * q, .5 * mixing / d);
  auto root = matrix_sqrt_psd(sigma);
  auto inv = detail::lift(matrix_inv_sqrt_psd(sigma, 0.));
  auto readout = detail::hermitian(inv * effect * inv);
  if (detail::low(readout) < -1.e-8 || detail::high(readout) > 1. + 1.e-8)
    throw std::runtime_error("divisibility: ill-conditioned probe, increase mixing");
  // Recompute the actual tester and the support bound after converting
  // the SDP output to a state and measurement.
  auto state = pure_state(root.a);
  auto lifted = detail::lift(root);
  auto tester = (double(d) / detail::inner(root, root)) * detail::hermitian(lifted * readout * lifted);
  // C_A^*(I) carries the earlier output marginal. It is not
  // generally identity when the earlier channel is nonunital.
  auto coin = detail::link(early, (.5 / d) * Operator::identity(d * d), true);
  auto cap = (1. - mixing) * y + (mixing / d) * detail::reduce(coin, d);
  auto miss = detail::link(early, (1. / d) * tester, true) - detail::lift(cap);
  cap = detail::shift(cap, detail::high(miss) + detail::guard(detail::norm(cap)));
  Probe out{std::move(state), std::move(readout), std::move(tester), std::move(cap)};
  if (!verify(early, out)) throw std::runtime_error("divisibility: invalid probe realization");
  return out;
}
} // namespace physis::quantum::divisibility

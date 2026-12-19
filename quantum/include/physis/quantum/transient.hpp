// Hilbert-Schmidt transients, distinguishability witnesses and complex
// pseudospectra. No ancillary system is used in the distinguishability test.
#pragma once

#include <physis/quantum/relaxation.hpp>
#include <optional>

namespace physis::quantum::open::relaxation {

struct Witness {
  Operator plus, minus;
  Operator effect;
  double distance;  // Equal-prior probability of success = (1 + distance)/2.
};

struct Gain {
  double hilbert_schmidt;
  Witness singular_pair;
  Witness best_pair;
  double contraction_upper;
};

namespace impl {
// Positive and negative parts have orthogonal supports and the same trace.
inline std::pair<Operator,Operator> split(const Operator& x) {
  auto eig = detail::eigen(x);
  Operator a(x.n), b(x.n);
  for (std::size_t i = 0; i < x.n; ++i) {
    auto c = eig.values[i];
    detail::add(c > 0 ? a : b, std::abs(c), pure_state(eig.vectors[i]));
  }
  auto p = trace(a).real(), q = trace(b).real();
  if (!(std::min(p,q) > 0)) throw std::runtime_error("relaxation: unresolved traceless direction");
  return {(1/p) * a, (1/q) * b};
}

inline Witness measure(const Dynamics& d, const Matrix& transfer, Operator a, Operator b) {
  auto y = d.component(util::act(transfer, d.project(a-b)));
  auto spec = detail::eigen(y);
  Operator effect(d.dimension());
  for (std::size_t k = 0; k < d.dimension(); ++k)
    if (spec.values[k] > 0) detail::add(effect, 1., pure_state(spec.vectors[k]));
  auto distance = detail::inner(effect, y);
  if (!(distance >= -1e-10 && distance <= 1+1e-9))
    throw std::runtime_error("relaxation: distance outside physical range");
  return {std::move(a), std::move(b), std::move(effect), std::clamp(distance, 0., 1.)};
}
} // namespace impl

// Alternate over the Helstrom measurement and the extreme eigenstates of
// its pullback. In d > 2 this coordinate ascent gives a lower bound only.
inline Gain gain(const Dynamics& d, double t, std::size_t refinements = 8) {
  auto transfer = d.transfer(t);
  auto sv = impl::singular(transfer);
  auto [a,b] = impl::split(d.component(sv.right));
  auto first = impl::measure(d, transfer, std::move(a), std::move(b)), best = first;
  double upper = std::min(1., impl::trace_factor(d.dimension()) * sv.values.back() / std::sqrt(2.));
  const auto adjoint = alg::transpose(transfer);
  for (std::size_t j = 0; j < refinements && best.distance + 1e-14 < upper; ++j) {
    auto x = d.component(util::act(adjoint, d.project(best.effect)));
    auto eig = detail::eigen(x);
    auto candidate = impl::measure(d, transfer, pure_state(eig.vectors.back()), pure_state(eig.vectors.front()));
    if (candidate.distance <= best.distance) break;
    best = std::move(candidate);
  }
  if (best.distance > upper + 1e-9) throw std::runtime_error("relaxation: gain inconsistency");
  upper = std::max(upper, best.distance);
  return {sv.values.back(), std::move(first), std::move(best), upper};
}

struct Pseudospectrum {
  double epsilon;    // Unstructured complex perturbation in induced 2-norm
  double threshold;  // Resolution heuristic. Never report a gain at an unresolved pole.
  std::optional<double> resolvent_norm;
  std::optional<double> kreiss_lower;
};

inline Pseudospectrum pseudospectrum(const Dynamics& d, Complex z) {
  const auto& g = d.generator();
  const auto m = g.n;
  const double scale = std::max(util::norm(g), util::finite(std::abs(z)));
  if (scale == 0) return {0, 0, {}, {}};
  Matrix shifted(2*m);
  for (std::size_t i = 0; i < m; ++i) {
    shifted(i,i+m) = -z.imag() / scale;
    shifted(i+m,i) = z.imag() / scale;
    for (std::size_t j = 0; j < m; ++j)
      shifted(i,j) = shifted(i+m,j+m) = (i == j ? z.real() / scale : 0.) - g(i,j) / scale;
  }
  double normalized = impl::singular(shifted).values.front();
  double resolution = 64. * m * std::numeric_limits<double>::epsilon();
  Pseudospectrum result{util::finite(normalized * scale), scale * resolution, {}, {}};
  if (normalized > resolution) {
    double inverse = (1 / normalized) / scale;
    if (std::isfinite(inverse)) result.resolvent_norm = inverse;
    if (z.real() > 0) result.kreiss_lower = (z.real() / scale) / normalized;
  }
  return result;
}
} // namespace physis::quantum::open::relaxation

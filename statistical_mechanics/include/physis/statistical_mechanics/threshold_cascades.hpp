// Threshold cascades on graphs: Granovetter's threshold model, Watts's fractional thresholds and Centola and Macy's
// complex contagion, with a committed set that never leaves; the final adopted set as the least fixed point of a
// monotone map, and its closed forms on the complete graph and the ring lattice.
//
// The model (Granovetter 1978, "Threshold models of collective behavior", Am. J. Sociol. 83, 1420; Watts 2002,
// "A simple model of global cascades on random networks", PNAS 99, 5766; Centola and Macy 2007, "Complex
// contagions and the weakness of long ties", Am. J. Sociol. 113, 702). Each vertex i of a graph holds a threshold.
// It adopts once the adopters among its neighbours reach the threshold, counted either as a fraction of its degree
// (θ_i ∈ [0, 1], Watts) or as a number (k_i ∈ ℕ, Centola and Macy, for whom k ≥ 2 is a complex contagion and k = 1
// a simple one), and never leaves once adopted. A committed set S (Centola, Becker, Brackbill and Baronchelli 2018,
// "Experimental evidence for tipping points in social convention", Science 360, 1116) adopts from the start and
// holds. The map Φ(A) = S ∪ {i : adopters of A among i's neighbours reach i's threshold} is monotone on the lattice
// of vertex sets, so by Knaster and Tarski it has a least fixed point, the intersection of all sets A ⊇ S with
// Φ(A) ⊆ A; iterating A₀ = S, A_{t+1} = Φ(A_t) climbs to it in at most n rounds, whatever the order in which
// vertices are updated (synchronously, or asynchronously in any order). It is monotone: a larger committed set or
// lower thresholds give a larger final set.
//
// Closed forms, held by the checks. On the complete graph K_n with one fractional threshold θ, an uncommitted
// vertex sees |S| adopters among n − 1 neighbours, so the cascade is total when |S| ≥ θ(n − 1) and absent
// otherwise. On the ring lattice of radius r (each vertex joined to the r nearest on each side) with a contiguous
// committed block of length L and a count threshold k ≥ 1, a vertex at the block's edge sees min(L, r) adopters, so
// the cascade is total when k ≤ min(L, r) and stops at the block otherwise; with k = 1 (simple contagion) the final
// set on any graph is the union of the components that meet S. In the mean field of the complete graph with a
// threshold distribution F (Granovetter 1978), the adopted fraction obeys x_{t+1} = p + (1 − p) F(x_t) from
// x₀ = p, rising to the least fixed point of x = p + (1 − p) F(x) at or above p.
//
// Limits: deterministic thresholds and a deterministic order-independent final set; no forgetting, no noise, no
// competing conventions (a naming game or a coordination game with memory is another model). Dense adjacency
// lists; any size that fits in memory. Checks: tests/check_threshold_cascades.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::statistical_mechanics {

struct ThresholdGraph {
  std::size_t n = 0;
  std::vector<std::vector<std::size_t>> neighbours;
  static ThresholdGraph from_edges(std::size_t n, const std::vector<std::pair<std::size_t, std::size_t>>& edges) {
    ThresholdGraph g;
    g.n = n;
    g.neighbours.assign(n, {});
    for (const auto& [u, v] : edges) {
      if (u >= n || v >= n || u == v) throw std::invalid_argument("physis::statistical_mechanics::ThresholdGraph: edges between distinct vertices of the graph");
      g.neighbours[u].push_back(v), g.neighbours[v].push_back(u);
    }
    return g;
  }
  static ThresholdGraph complete(std::size_t n) {
    std::vector<std::pair<std::size_t, std::size_t>> e;
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = i + 1; j < n; j++) e.push_back({i, j});
    return from_edges(n, e);
  }
  // Each vertex joined to the r nearest on each side (2r < n).
  static ThresholdGraph ring_lattice(std::size_t n, std::size_t r) {
    if (!(2 * r < n)) throw std::invalid_argument("physis::statistical_mechanics::ThresholdGraph::ring_lattice: 2r < n");
    std::vector<std::pair<std::size_t, std::size_t>> e;
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t d = 1; d <= r; d++) e.push_back({i, (i + d) % n});
    return from_edges(n, e);
  }
  std::size_t degree(std::size_t i) const { return neighbours[i].size(); }
};

enum class ThresholdKind { fraction, count };

struct Cascade {
  std::vector<char> adopted;
  std::vector<std::size_t> sizes;  // adopters after each round, the committed set first
  std::size_t size() const { return sizes.empty() ? 0 : sizes.back(); }
  double fraction() const { return adopted.empty() ? 0.0 : static_cast<double>(size()) / static_cast<double>(adopted.size()); }
  std::size_t rounds() const { return sizes.empty() ? 0 : sizes.size() - 1; }
};

namespace detail {
inline bool reaches(const ThresholdGraph& g, std::size_t i, const std::vector<char>& adopted, double threshold, ThresholdKind kind) {
  std::size_t a = 0;
  for (std::size_t j : g.neighbours[i]) a += adopted[j] != 0;
  if (kind == ThresholdKind::count) return static_cast<double>(a) >= threshold;
  const std::size_t d = g.degree(i);
  if (d == 0) return threshold <= 0;
  return static_cast<double>(a) >= threshold * static_cast<double>(d) - 1e-12 * static_cast<double>(d);
}
inline void validate(const ThresholdGraph& g, const std::vector<double>& thresholds, const std::vector<std::size_t>& committed) {
  if (thresholds.size() != g.n) throw std::invalid_argument("physis::statistical_mechanics::threshold_cascade: one threshold per vertex");
  for (std::size_t s : committed)
    if (s >= g.n) throw std::invalid_argument("physis::statistical_mechanics::threshold_cascade: committed vertices of the graph");
}
}  // namespace detail

// Synchronous rounds A_{t+1} = Φ(A_t) to the least fixed point.
inline Cascade threshold_cascade(const ThresholdGraph& g, const std::vector<double>& thresholds, ThresholdKind kind, const std::vector<std::size_t>& committed) {
  detail::validate(g, thresholds, committed);
  Cascade c;
  c.adopted.assign(g.n, 0);
  for (std::size_t s : committed) c.adopted[s] = 1;
  std::size_t count = static_cast<std::size_t>(std::count(c.adopted.begin(), c.adopted.end(), 1));
  c.sizes.push_back(count);
  for (;;) {
    std::vector<char> next = c.adopted;
    for (std::size_t i = 0; i < g.n; i++)
      if (!c.adopted[i] && detail::reaches(g, i, c.adopted, thresholds[i], kind)) next[i] = 1;
    const std::size_t nc = static_cast<std::size_t>(std::count(next.begin(), next.end(), 1));
    if (nc == count) break;
    c.adopted = std::move(next), count = nc;
    c.sizes.push_back(count);
  }
  return c;
}

// Asynchronous sweeps in the given order of vertices (each sweep updates in place) until a sweep changes nothing.
inline Cascade threshold_cascade_in_order(const ThresholdGraph& g, const std::vector<double>& thresholds, ThresholdKind kind, const std::vector<std::size_t>& committed,
                                          const std::vector<std::size_t>& order) {
  detail::validate(g, thresholds, committed);
  if (order.size() != g.n) throw std::invalid_argument("physis::statistical_mechanics::threshold_cascade_in_order: an order of all vertices");
  Cascade c;
  c.adopted.assign(g.n, 0);
  for (std::size_t s : committed) c.adopted[s] = 1;
  std::size_t count = static_cast<std::size_t>(std::count(c.adopted.begin(), c.adopted.end(), 1));
  c.sizes.push_back(count);
  for (bool changed = true; changed;) {
    changed = false;
    for (std::size_t i : order)
      if (!c.adopted[i] && detail::reaches(g, i, c.adopted, thresholds[i], kind)) c.adopted[i] = 1, changed = true, count++;
    if (changed) c.sizes.push_back(count);
  }
  return c;
}

// The least fixed point by Knaster and Tarski: the intersection of every A ⊇ S with Φ(A) ⊆ A, by enumeration
// (n ≤ 20). An independent definition, for checks.
inline std::vector<char> least_closed_set(const ThresholdGraph& g, const std::vector<double>& thresholds, ThresholdKind kind, const std::vector<std::size_t>& committed) {
  detail::validate(g, thresholds, committed);
  if (g.n > 20) throw std::invalid_argument("physis::statistical_mechanics::least_closed_set: at most 20 vertices");
  unsigned long S = 0;
  for (std::size_t s : committed) S |= 1ul << s;
  unsigned long meet = (1ul << g.n) - 1;
  std::vector<char> a(g.n);
  for (unsigned long A = 0; A < (1ul << g.n); A++) {
    if ((A & S) != S) continue;
    for (std::size_t i = 0; i < g.n; i++) a[i] = (A >> i) & 1u;
    bool closed = true;
    for (std::size_t i = 0; i < g.n && closed; i++)
      if (!a[i] && detail::reaches(g, i, a, thresholds[i], kind)) closed = false;
    if (closed) meet &= A;
  }
  for (std::size_t i = 0; i < g.n; i++) a[i] = (meet >> i) & 1u;
  return a;
}

// Granovetter's mean field on the complete graph: x_{t+1} = p + (1 − p) F(x_t), x₀ = p, to the least fixed point at
// or above p (F a distribution function of thresholds, non-decreasing on [0, 1]).
struct MeanFieldCascade {
  double fraction = 0;
  std::size_t iterations = 0;
};
inline MeanFieldCascade granovetter_mean_field(double committed_fraction, const std::function<double(double)>& F, double tolerance = 1e-14,
                                               std::size_t max_iterations = 1000000) {
  if (!(committed_fraction >= 0 && committed_fraction <= 1)) throw std::invalid_argument("physis::statistical_mechanics::granovetter_mean_field: p in [0, 1]");
  MeanFieldCascade m;
  double x = committed_fraction;
  for (; m.iterations < max_iterations; m.iterations++) {
    const double y = committed_fraction + (1 - committed_fraction) * std::clamp(F(x), 0.0, 1.0);
    if (std::fabs(y - x) <= tolerance) {
      x = y;
      break;
    }
    x = y;
  }
  m.fraction = x;
  return m;
}

}  // namespace physis::statistical_mechanics

// Checks of threshold cascades (threshold_cascades.hpp).
//
// - Granovetter's riot (1978): a hundred people on the complete graph with count thresholds 0, 1, ..., 99 all join,
//   one per round (100 rounds); raising the threshold of the person at 1 to 2 stops the riot at one person.
// - The iterated final set equals the least closed set of Knaster and Tarski found by enumeration, on 40 random
//   graphs of 12 vertices with fractional and count thresholds and random committed sets (exact).
// - Order independence: asynchronous sweeps in a random order give the synchronous final set (40 graphs of 12 and
//   10 of 300 vertices; exact).
// - Monotonicity: a committed superset or thresholds lowered never shrink the final set (40 random cases each).
// - The complete graph K_50 with θ = 1/4: total from |S| = ⌈θ(n − 1)⌉ = 13, none beyond |S| = 12.
// - The ring lattice of 60 vertices and radius 3, a contiguous block of length L and count threshold k: total
//   exactly when k ≤ min(L, r), for k = 1..4 and L = 1..5 (20 cases).
// - Simple contagion (k = 1) reaches exactly the components that meet the committed set (breadth-first search) on
//   a random graph of 200 vertices.
// - Granovetter's mean field: thresholds uniform on [0, 2] give x = 2p/(1 + p) (p = 0.2: 1/3, to 1e−12);
//   uniform on [0.2, 0.8] give no cascade at p = 0.1 and a total one at p = 0.25.

#include <physis/statistical_mechanics/threshold_cascades.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <queue>
#include <vector>

using namespace physis::statistical_mechanics;

namespace {

struct Case {
  ThresholdGraph g;
  std::vector<double> theta;
  ThresholdKind kind;
  std::vector<std::size_t> committed;
};

Case random_case(calx::random::Stream& rng, std::size_t n, double p_edge) {
  Case c;
  std::vector<std::pair<std::size_t, std::size_t>> e;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = i + 1; j < n; j++)
      if (rng.uniform() < p_edge) e.push_back({i, j});
  c.g = ThresholdGraph::from_edges(n, e);
  c.kind = rng.below(2) ? ThresholdKind::fraction : ThresholdKind::count;
  c.theta.resize(n);
  for (auto& t : c.theta) t = c.kind == ThresholdKind::fraction ? rng.uniform() * 0.7 : static_cast<double>(rng.below(4));
  for (std::size_t i = 0; i < n; i++)
    if (rng.uniform() < 0.15) c.committed.push_back(i);
  return c;
}

bool subset(const std::vector<char>& a, const std::vector<char>& b) {
  for (std::size_t i = 0; i < a.size(); i++)
    if (a[i] && !b[i]) return false;
  return true;
}

}  // namespace

int main() {
  calx::verification::Suite s;
  {
    const auto K = ThresholdGraph::complete(100);
    std::vector<double> th(100);
    for (std::size_t i = 0; i < 100; i++) th[i] = static_cast<double>(i);
    const auto riot = threshold_cascade(K, th, ThresholdKind::count, {});
    s.require("Granovetter's riot: thresholds 0..99 all join, one per round", riot.size() == 100 && riot.rounds() == 100 && riot.sizes.front() == 0);
    th[1] = 2;
    s.require("Granovetter's riot: the threshold at 1 raised to 2 stops it at one", threshold_cascade(K, th, ThresholdKind::count, {}).size() == 1);
  }
  calx::random::Stream rng(2026, 12, 10, 7);
  {
    bool lfp = true, order = true;
    for (int t = 0; t < 40; t++) {
      const auto c = random_case(rng, 12, 0.3);
      const auto it = threshold_cascade(c.g, c.theta, c.kind, c.committed);
      lfp = lfp && it.adopted == least_closed_set(c.g, c.theta, c.kind, c.committed);
      std::vector<std::size_t> perm(12);
      for (std::size_t i = 0; i < 12; i++) perm[i] = i;
      for (std::size_t i = 11; i > 0; i--) std::swap(perm[i], perm[rng.below(i + 1)]);
      order = order && it.adopted == threshold_cascade_in_order(c.g, c.theta, c.kind, c.committed, perm).adopted;
    }
    for (int t = 0; t < 10; t++) {
      const auto c = random_case(rng, 300, 0.02);
      std::vector<std::size_t> perm(300);
      for (std::size_t i = 0; i < 300; i++) perm[i] = i;
      for (std::size_t i = 299; i > 0; i--) std::swap(perm[i], perm[rng.below(i + 1)]);
      order = order && threshold_cascade(c.g, c.theta, c.kind, c.committed).adopted == threshold_cascade_in_order(c.g, c.theta, c.kind, c.committed, perm).adopted;
    }
    s.require("the iterated final set is the least closed set (Knaster–Tarski, 40 graphs)", lfp);
    s.require("asynchronous sweeps in any order give the synchronous final set (50 graphs)", order);
  }
  {
    bool seed = true, thr = true;
    for (int t = 0; t < 40; t++) {
      auto c = random_case(rng, 40, 0.12);
      const auto base = threshold_cascade(c.g, c.theta, c.kind, c.committed);
      auto more = c.committed;
      for (std::size_t i = 0; i < 40; i++)
        if (rng.uniform() < 0.1) more.push_back(i);
      seed = seed && subset(base.adopted, threshold_cascade(c.g, c.theta, c.kind, more).adopted);
      auto lower = c.theta;
      for (auto& x : lower) x = std::max(0.0, x - (c.kind == ThresholdKind::count ? static_cast<double>(rng.below(2)) : 0.2 * rng.uniform()));
      thr = thr && subset(base.adopted, threshold_cascade(c.g, lower, c.kind, c.committed).adopted);
    }
    s.require("monotone in the committed set (40 cases)", seed);
    s.require("monotone in the thresholds (40 cases)", thr);
  }
  {
    const auto K = ThresholdGraph::complete(50);
    const std::vector<double> th(50, 0.25);
    std::vector<std::size_t> S13, S12;
    for (std::size_t i = 0; i < 13; i++) S13.push_back(i);
    for (std::size_t i = 0; i < 12; i++) S12.push_back(i);
    s.require("K_50, θ = 1/4: total from |S| = 13 = ⌈θ(n − 1)⌉, none beyond |S| = 12",
              threshold_cascade(K, th, ThresholdKind::fraction, S13).size() == 50 && threshold_cascade(K, th, ThresholdKind::fraction, S12).size() == 12);
  }
  {
    const std::size_t n = 60, r = 3;
    const auto R = ThresholdGraph::ring_lattice(n, r);
    bool ok = true;
    for (std::size_t k = 1; k <= 4; k++)
      for (std::size_t L = 1; L <= 5; L++) {
        std::vector<std::size_t> S;
        for (std::size_t i = 0; i < L; i++) S.push_back(i);
        const auto c = threshold_cascade(R, std::vector<double>(n, static_cast<double>(k)), ThresholdKind::count, S);
        const bool total = k <= std::min(L, r);
        ok = ok && (total ? c.size() == n : c.size() == L);
      }
    s.require("ring lattice (n = 60, r = 3): total exactly when k ≤ min(L, r), else the block alone (20 cases)", ok);
  }
  {
    const auto c = random_case(rng, 200, 0.006);
    std::vector<std::size_t> S{3, 77, 150};
    const auto simple = threshold_cascade(c.g, std::vector<double>(200, 1.0), ThresholdKind::count, S);
    std::vector<char> seen(200, 0);
    std::queue<std::size_t> q;
    for (std::size_t v : S) seen[v] = 1, q.push(v);
    while (!q.empty()) {
      const std::size_t v = q.front();
      q.pop();
      for (std::size_t w : c.g.neighbours[v])
        if (!seen[w]) seen[w] = 1, q.push(w);
    }
    s.require("simple contagion reaches exactly the components of the committed set", simple.adopted == seen);
  }
  {
    const auto a = granovetter_mean_field(0.2, [](double x) { return std::clamp(x / 2, 0.0, 1.0); });
    s.check("mean field, thresholds uniform on [0, 2]: x = 2p/(1 + p)", a.fraction - 0.4 / 1.2, 1e-12);
    const auto F = [](double x) { return std::clamp((x - 0.2) / 0.6, 0.0, 1.0); };
    s.require("mean field, thresholds uniform on [0.2, 0.8]: none at p = 0.1, total at p = 0.25",
              std::fabs(granovetter_mean_field(0.1, F).fraction - 0.1) < 1e-15 && std::fabs(granovetter_mean_field(0.25, F).fraction - 1.0) < 1e-12);
  }
  return s.done();
}

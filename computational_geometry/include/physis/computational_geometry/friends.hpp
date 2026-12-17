// Friends of friends: points nearer than a length b are friends, and groups are closed under friendship (Davis et al. 1985,
// ApJ 292, 371; Huchra and Geller 1982). They are the connected components of the graph of pairs nearer than b, hence unique.
//
// The points are put in cells at least b wide, so that friends lie in neighbouring cells, and joined by a forest whose trees
// point to their least member (Tarjan's union by path halving). In a cube that repeats, distances go the short way round.
//
// Checks: tests/check_friends.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace physis::computational_geometry {

struct FriendGroups {
  std::vector<std::size_t> label;                 // of each point: its group, 0 the largest
  std::vector<std::vector<std::size_t>> members;  // groups by size, then by their first point; those of `least` and more
};

// Groups of at least `least` points; the others are labelled members.size(). `period` > 0 for a cube [0, period)³ that repeats.
inline FriendGroups friends_of_friends(const std::vector<std::array<double, 3>>& x, double b, double period = 0, std::size_t least = 1) {
  if (!(b > 0) || (period > 0 && !(2 * b < period))) throw std::invalid_argument("friends_of_friends: a length b > 0, less than half the period");
  const std::size_t n = x.size();
  std::vector<std::size_t> parent(n);
  std::iota(parent.begin(), parent.end(), std::size_t{0});
  const auto root = [&](std::size_t i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
  std::array<double, 3> low{0, 0, 0}, size{period, period, period};
  if (!(period > 0) && n) {
    low = x[0];
    auto high = x[0];
    for (const auto& p : x) for (int a = 0; a < 3; a++) { low[a] = std::min(low[a], p[a]); high[a] = std::max(high[a], p[a]); }
    for (int a = 0; a < 3; a++) size[a] = std::max(high[a] - low[a], b) * (1 + 1e-12);
  }
  std::array<std::size_t, 3> m{};
  const double most = std::max(1.0, std::cbrt(static_cast<double>(n)));
  for (int a = 0; a < 3; a++) m[a] = static_cast<std::size_t>(std::max(1.0, std::floor(std::min(size[a] / b, 2 * most))));
  std::vector<std::size_t> cell(n), start(m[0] * m[1] * m[2] + 1, 0), order(n);
  std::vector<std::array<double, 3>> y(n);
  for (std::size_t i = 0; i < n; i++) {
    std::array<std::size_t, 3> c{};
    for (int a = 0; a < 3; a++) {
      y[i][a] = x[i][a] - low[a];
      if (period > 0) y[i][a] -= std::floor(y[i][a] / period) * period;
      c[a] = std::min(m[a] - 1, static_cast<std::size_t>(y[i][a] / size[a] * static_cast<double>(m[a])));
    }
    cell[i] = (c[0] * m[1] + c[1]) * m[2] + c[2];
    start[cell[i] + 1]++;
  }
  std::partial_sum(start.begin(), start.end(), start.begin());
  { auto at = start; for (std::size_t i = 0; i < n; i++) order[at[cell[i]]++] = i; }
  const auto join = [&](std::size_t i, std::size_t j) {
    double d2 = 0;
    for (int a = 0; a < 3; a++) { double d = std::fabs(y[i][a] - y[j][a]); if (period > 0) d = std::min(d, period - d); d2 += d * d; }
    if (d2 > b * b) return;
    const std::size_t p = root(i), q = root(j);
    if (p != q) parent[std::max(p, q)] = std::min(p, q);
  };
  for (std::size_t c0 = 0; c0 < m[0]; c0++) for (std::size_t c1 = 0; c1 < m[1]; c1++) for (std::size_t c2 = 0; c2 < m[2]; c2++) {
    const std::size_t here = (c0 * m[1] + c1) * m[2] + c2;
    if (start[here] == start[here + 1]) continue;
    for (int d = 13; d < 27; d++) {  // itself and half of the neighbours
      const std::array<int, 3> s{d / 9 - 1, d / 3 % 3 - 1, d % 3 - 1};
      const std::array<std::size_t, 3> c{c0, c1, c2};
      std::array<std::size_t, 3> o{};
      bool in = true;
      for (int a = 0; a < 3; a++) {
        const long v = static_cast<long>(c[a]) + s[a], k = static_cast<long>(m[a]);
        if (period > 0) o[a] = static_cast<std::size_t>((v + k) % k); else { in = in && v >= 0 && v < k; o[a] = static_cast<std::size_t>(v); }
      }
      if (!in) continue;
      const std::size_t there = (o[0] * m[1] + o[1]) * m[2] + o[2];
      for (std::size_t i = start[here]; i < start[here + 1]; i++)
        for (std::size_t j = there == here ? i + 1 : start[there]; j < start[there + 1]; j++) join(order[i], order[j]);
    }
  }
  FriendGroups out;
  std::vector<std::vector<std::size_t>> all;
  std::vector<std::size_t> place(n, n);
  for (std::size_t i = 0; i < n; i++) { const std::size_t r = root(i); if (place[r] == n) { place[r] = all.size(); all.emplace_back(); } all[place[r]].push_back(i); }
  std::erase_if(all, [&](const auto& g) { return g.size() < least; });
  std::stable_sort(all.begin(), all.end(), [](const auto& p, const auto& q) { return p.size() > q.size(); });
  out.label.assign(n, all.size());
  for (std::size_t g = 0; g < all.size(); g++) for (const std::size_t i : all[g]) out.label[i] = g;
  out.members = std::move(all);
  return out;
}

}  // namespace physis::computational_geometry

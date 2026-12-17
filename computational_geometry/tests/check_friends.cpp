// Checks of friends of friends against every pair compared.

#include <algorithm>
#include <cmath>
#include <numeric>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/computational_geometry/friends.hpp>

namespace pg = physis::computational_geometry;

int main() {
  calx::verification::Suite s;
  int wrong = 0, groups = 0;
  for (std::uint32_t t = 0; t < 40; t++) {
    calx::random::Stream z(11, t, 0, 0);
    const double L = 10, period = t % 2 ? L : 0, b = z.uniform(0.3, 2);
    std::vector<std::array<double, 3>> x(300);
    for (auto& p : x) for (double& v : p) v = z.uniform(0, L);
    const auto f = pg::friends_of_friends(x, b, period);
    std::vector<std::size_t> label(x.size());
    std::iota(label.begin(), label.end(), std::size_t{0});
    for (bool moved = true; moved;) {
      moved = false;
      for (std::size_t i = 0; i < x.size(); i++) for (std::size_t j = 0; j < i; j++) {
        double d = 0;
        for (int a = 0; a < 3; a++) { double e = std::fabs(x[i][a] - x[j][a]); if (period > 0) e = std::min(e, L - e); d += e * e; }
        if (d <= b * b && label[i] != label[j]) { label[i] = label[j] = std::min(label[i], label[j]); moved = true; }
      }
    }
    for (std::size_t i = 0; i < x.size(); i++) for (std::size_t j = 0; j < i; j++) wrong += (label[i] == label[j]) != (f.label[i] == f.label[j]);
    for (std::size_t g = 1; g < f.members.size(); g++) wrong += f.members[g].size() > f.members[g - 1].size();
    groups += static_cast<int>(f.members.size());
  }
  s.check("forty clouds of 300 points, half of them repeating, against every pair (pairs told wrongly)", wrong, 0);
  s.check("with groups to find (a hundred and more, inverted)", 100.0 / groups, 1);
  {
    std::vector<std::array<double, 3>> x{{0.1, 5, 5}, {9.9, 5, 5}, {5, 5, 5}};
    s.check("friends across the cube's edge", pg::friends_of_friends(x, 0.3, 10).members.size() == 2 ? 0 : 1, 0);
    s.check("but not where nothing repeats", pg::friends_of_friends(x, 0.3).members.size() == 3 ? 0 : 1, 0);
    const auto f = pg::friends_of_friends(x, 0.3, 10, 2);
    s.check("the small ones are left out when asked", f.members.size() == 1 && f.label[2] == 1 ? 0 : 1, 0);
  }
  return s.done();
}

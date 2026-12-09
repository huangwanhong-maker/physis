// Checks of hysteresis (hysteresis.hpp): the Preisach model against its Everett representation and
// Mayergoyz's two properties, and interacting hysterons against cases solved by hand and against the
// Preisach model they reduce to.
//
// - One hysteron traces its rectangular loop: 0 below h⁺ on the way up, 1 above h⁻ on the way down.
// - The Everett function counts the weight inside the triangle T(α, β), and vanishes for α < β.
// - On 300 random histories of 60 values, the output of 12 weighted hysterons equals the Everett sum over
//   the reversal points that the wiping-out rule leaves (Mayergoyz 1991, §1.3).
// - Return-point memory: after a rise from a minimum m to a, any excursion inside [m, a] that returns
//   to a restores the state at a exactly (400 trials).
// - Congruency: minor loops between the same b < a reached by two different histories rise and fall by
//   the same amounts, and the rise from b to x is E(x, b) (400 trials).
// - Interacting hysterons with c = 0 follow the Preisach model on random histories, and their
//   transition graph holds exactly the states that driving the Preisach model to every level reaches
//   from saturation; every U and D edge lands in a state stable at the field of the crossing.
// - Two hysterons with a cooperative coupling J: the second joins the first's avalanche at H = h⁺₁ when
//   h⁺₂ − J ≤ h⁺₁, and switches alone at h⁺₂ − J otherwise.
// - A frustrated pair whose avalanche returns to its start is reported as endless.
// - Cooperative couplings (c_ij ≥ 0) keep return-point memory on 300 random systems and histories (Sethna
//   et al. 1993); couplings of both signs break it on some.
// - Under cyclic driving between fixed bounds the Preisach model is periodic with period 1 after at most
//   one cycle.

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <string>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/statistical_mechanics/hysteresis.hpp>

using calx::verification::Suite;
namespace sm = physis::statistical_mechanics;

namespace {

std::vector<sm::Hysteron> random_hysterons(calx::random::Stream& rng, std::size_t n) {
  std::vector<sm::Hysteron> h(n);
  for (auto& x : h) {
    x.down = rng.uniform(-1.5, 0.8);
    x.up = x.down + rng.uniform(0.05, 1.5);
  }
  return h;
}

std::vector<std::vector<double>> random_couplings(calx::random::Stream& rng, std::size_t n, double lo, double hi) {
  std::vector<std::vector<double>> c(n, std::vector<double>(n, 0.0));
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++)
      if (i != j) c[i][j] = rng.uniform(lo, hi);
  return c;
}

// The interacting model driven from (s, field) to H; empty if an avalanche never ends.
struct Driven {
  std::optional<sm::Bits> s;
  double field;
};
Driven drive(const sm::InteractingHysterons& m, sm::Bits s, double field, double H) {
  if (H == field) return {s, field};
  const auto r = m.sweep(s, field, H);
  return {r.state, H};
}

}  // namespace

int main() {
  Suite s;
  calx::random::Stream rng(20261209, 41, 0, 0);
  const double ninf = -std::numeric_limits<double>::infinity();

  // ---- one hysteron ----------------------------------------------------------------------------------------------------------------
  {
    sm::Preisach p({{0.5, -0.5}}, {1.0});
    int bad = 0;
    for (double H : {-1.0, 0.0, 0.49}) {
      p.drive(H);
      bad += p.output() != 0;
    }
    for (double H : {0.5, 1.0, 0.0, -0.49}) {
      p.drive(H);
      bad += p.output() != 1;
    }
    p.drive(-0.5);
    bad += p.output() != 0;
    s.require("one hysteron traces its rectangular loop", bad == 0);
  }

  // ---- the Everett function --------------------------------------------------------------------------------------------------------
  {
    const auto h = random_hysterons(rng, 12);
    std::vector<double> w(12);
    for (auto& x : w) x = rng.uniform(0.2, 2.0);
    sm::Preisach p(h, w);
    double worst = 0;
    for (int t = 0; t < 200; t++) {
      const double a = rng.uniform(-2, 2), b = rng.uniform(-2, 2);
      double e = 0;
      if (a >= b)
        for (std::size_t i = 0; i < h.size(); i++)
          if (h[i].down >= b && h[i].up <= a) e += w[i];
      worst = std::max(worst, std::abs(p.everett(a, b) - e));
    }
    s.check("Everett function = weight inside T(alpha, beta)", worst, 1e-14);
    double all = 0;
    for (std::size_t i = 0; i < h.size(); i++)
      if (h[i].up <= 1.0) all += w[i];
    s.check("E(alpha, -inf) = weight with up <= alpha", std::abs(p.everett(1.0, ninf) - all), 1e-14);
  }

  // ---- output = Everett sum over the turning points --------------------------------------------------------------------------------
  {
    double worst = 0;
    std::size_t longest = 0;
    for (int t = 0; t < 300; t++) {
      const auto h = random_hysterons(rng, 12);
      std::vector<double> w(12);
      for (auto& x : w) x = rng.uniform(0.2, 2.0);
      sm::Preisach p(h, w);
      sm::TurningPoints tp;
      for (int k = 0; k < 60; k++) {
        const double H = rng.uniform(-2.5, 2.5) * (1.0 - k / 80.0);
        p.drive(H);
        tp.drive(H);
        worst = std::max(worst, std::abs(p.output() - tp.output(p)));
        longest = std::max(longest, tp.reversals().size());
      }
    }
    s.check("Preisach output = Everett sum over the reversal points", worst, 1e-12);
    s.require("histories leave several reversal points in memory", longest >= 4);
  }

  // ---- return-point memory and congruency ------------------------------------------------------------------------------------------
  {
    int broken = 0;
    for (int t = 0; t < 400; t++) {
      const auto h = random_hysterons(rng, 10);
      sm::Preisach p(h, std::vector<double>(10, 1.0));
      for (int k = 0; k < 10; k++) p.drive(rng.uniform(-2, 2));
      const double m = rng.uniform(-2, 0.5);
      p.drive(m - 3.0);  // fall below m, then rise through m to a: the rise starts below the excursion
      p.drive(m);
      const double a = m + rng.uniform(0.2, 2.0);
      p.drive(a);
      const auto at_a = p.state();
      for (int k = 0; k < 15; k++) p.drive(rng.uniform(m, a));
      p.drive(a);
      broken += p.state() != at_a;
    }
    s.require("return-point memory: an excursion inside [m, a] restores the state at a", broken == 0);

    double worst = 0, rise = 0;
    for (int t = 0; t < 400; t++) {
      const auto h = random_hysterons(rng, 10);
      std::vector<double> w(10);
      for (auto& x : w) x = rng.uniform(0.2, 2.0);
      const double b = rng.uniform(-1.5, 0.5), a = b + rng.uniform(0.2, 1.5);
      std::vector<double> xs;
      for (int k = 1; k < 8; k++) xs.push_back(b + (a - b) * k / 8.0);
      std::vector<std::vector<double>> loops;
      for (int hist = 0; hist < 2; hist++) {
        sm::Preisach p(h, w);
        for (int k = 0; k < 12; k++) p.drive(rng.uniform(-2.5, 2.5));
        p.drive(a + rng.uniform(0.0, 1.0));
        p.drive(b);
        const double base = p.output();
        std::vector<double> loop;
        for (double x : xs) {
          p.drive(x);
          loop.push_back(p.output() - base);
          rise = std::max(rise, std::abs(p.output() - base - p.everett(x, b)));
        }
        p.drive(a);
        loop.push_back(p.output() - base);
        for (auto it = xs.rbegin(); it != xs.rend(); ++it) {
          p.drive(*it);
          loop.push_back(p.output() - base);
        }
        loops.push_back(loop);
      }
      for (std::size_t k = 0; k < loops[0].size(); k++) worst = std::max(worst, std::abs(loops[0][k] - loops[1][k]));
    }
    s.check("congruency: minor loops between b and a agree across histories", worst, 1e-12);
    s.check("the ascending branch from b rises by E(x, b)", rise, 1e-12);
  }

  // ---- interacting hysterons with c = 0 are the Preisach model --------------------------------------------------------------------
  {
    int differ = 0;
    for (int t = 0; t < 100; t++) {
      const auto h = random_hysterons(rng, 8);
      sm::Preisach p(h, std::vector<double>(8, 1.0));
      const sm::InteractingHysterons m(h, std::vector<std::vector<double>>(8, std::vector<double>(8, 0.0)));
      sm::Bits st = 0;
      double field = -10;
      for (int k = 0; k < 40; k++) {
        const double H = rng.uniform(-2.5, 2.5);
        p.drive(H);
        const auto d = drive(m, st, field, H);
        st = *d.s;
        field = d.field;
        for (std::size_t i = 0; i < 8; i++) differ += sm::bit(st, i) != p.state()[i];
      }
    }
    s.require("interacting hysterons with c = 0 follow the Preisach model", differ == 0);

    int mismatch = 0, landing = 0;
    std::size_t largest = 0;
    for (int t = 0; t < 40; t++) {
      const auto h = random_hysterons(rng, 7);
      const sm::InteractingHysterons m(h, std::vector<std::vector<double>>(7, std::vector<double>(7, 0.0)));
      const auto g = sm::transition_graph(m);
      // Brute force: drive the Preisach model to every level between thresholds, from every state reached.
      std::vector<double> cuts;
      for (const auto& x : h) {
        cuts.push_back(x.up);
        cuts.push_back(x.down);
      }
      std::sort(cuts.begin(), cuts.end());
      std::vector<double> levels{cuts.front() - 1, cuts.back() + 1};
      for (std::size_t k = 0; k + 1 < cuts.size(); k++) levels.push_back(0.5 * (cuts[k] + cuts[k + 1]));
      std::set<sm::Bits> seen{0};
      std::vector<sm::Bits> todo{0};
      while (!todo.empty()) {
        const sm::Bits st = todo.back();
        todo.pop_back();
        for (double H : levels) {
          sm::Bits nx = st;
          for (std::size_t i = 0; i < h.size(); i++) {
            if (H >= h[i].up) nx |= sm::Bits{1} << i;
            else if (H <= h[i].down) nx &= ~(sm::Bits{1} << i);
          }
          if (seen.insert(nx).second) todo.push_back(nx);
        }
      }
      const std::set<sm::Bits> graph(g.states.begin(), g.states.end());
      mismatch += graph != seen;
      largest = std::max(largest, g.states.size());
      for (std::size_t k = 0; k < g.states.size(); k++) {
        if (g.up[k] >= 0) {
          const auto r = g.ranges[static_cast<std::size_t>(g.up[k])];
          landing += !(r.low <= g.ranges[k].high && g.ranges[k].high < r.high);
        }
        if (g.down[k] >= 0) {
          const auto r = g.ranges[static_cast<std::size_t>(g.down[k])];
          landing += !(r.low <= g.ranges[k].low && g.ranges[k].low < r.high);
        }
      }
    }
    s.require("transition graph (c = 0) holds exactly the states the Preisach model reaches", mismatch == 0);
    s.require("every U and D edge lands in a state stable at the crossing field", landing == 0);
    s.require("the graphs are not trivial (some exceed 12 states)", largest > 12);
  }

  // ---- avalanches by hand ----------------------------------------------------------------------------------------------------------
  {
    const std::vector<sm::Hysteron> h{{0.0, -1.0}, {0.5, -0.5}};
    const sm::InteractingHysterons strong(h, {{0, 0}, {0.7, 0}});
    const auto a = strong.sweep(0, -3, 0.1);
    s.require("strong coupling: the second hysteron joins the avalanche at h1+",
              a.state && *a.state == 3 && a.events.size() == 1 && a.events[0].first == 0.0);
    const sm::InteractingHysterons weak(h, {{0, 0}, {0.3, 0}});
    const auto b = weak.sweep(0, -3, 1.0);
    s.require("weak coupling: the second switches alone at h2+ - J",
              b.state && *b.state == 3 && b.events.size() == 2 && std::abs(b.events[1].first - 0.2) < 1e-15 &&
                  b.events[0].second == 1);
    const sm::InteractingHysterons frustrated({{0.0, -1.0}, {1.0, 0.5}}, {{0, -2.0}, {1.5, 0}});
    const auto c = frustrated.sweep(0, -3, 2.0);
    s.require("a frustrated pair whose avalanche returns to its start is reported as endless", !c.state);
    const auto g = sm::transition_graph(frustrated);
    s.require("the transition graph marks that edge endless", g.up[0] == sm::TransitionGraph::endless);
  }

  // ---- return-point memory with and without cooperative couplings ------------------------------------------------------------------
  {
    auto rpm_trial = [&](double lo, double hi) -> int {  // 1 broken, 0 kept, -1 an endless avalanche
      const std::size_t n = 6;
      const sm::InteractingHysterons m(random_hysterons(rng, n), random_couplings(rng, n, lo, hi));
      sm::Bits st = 0;
      double field = -20;
      auto go = [&](double H) {
        const auto d = drive(m, st, field, H);
        if (!d.s) return false;
        st = *d.s;
        field = d.field;
        return true;
      };
      for (int k = 0; k < 8; k++)
        if (!go(rng.uniform(-3, 3))) return -1;
      const double mlow = rng.uniform(-3, 0.5);
      if (!go(mlow - 3) || !go(mlow)) return -1;
      const double a = mlow + rng.uniform(0.3, 3.0);
      if (!go(a)) return -1;
      const sm::Bits at_a = st;
      for (int k = 0; k < 12; k++)
        if (!go(rng.uniform(mlow, a))) return -1;
      if (!go(a)) return -1;
      return st != at_a;
    };
    int coop_broken = 0, coop_endless = 0;
    for (int t = 0; t < 300; t++) {
      const int r = rpm_trial(0.0, 0.4);
      coop_broken += r == 1;
      coop_endless += r == -1;
    }
    s.require("cooperative couplings keep return-point memory (no-passing)", coop_broken == 0 && coop_endless == 0);
    int mixed_broken = 0;
    for (int t = 0; t < 300; t++) mixed_broken += rpm_trial(-0.6, 0.6) == 1;
    s.require("couplings of both signs break return-point memory in some systems", mixed_broken > 0);
  }

  // ---- cyclic driving of the Preisach model ----------------------------------------------------------------------------------------
  {
    int bad = 0;
    for (int t = 0; t < 60; t++) {
      const auto h = random_hysterons(rng, 8);
      const sm::InteractingHysterons m(h, std::vector<std::vector<double>>(8, std::vector<double>(8, 0.0)));
      const double lo = rng.uniform(-1.5, 0), hi = lo + rng.uniform(0.3, 2.5);
      const auto start = *m.sweep(0, -10, lo).state;
      const auto seq = sm::cycle_states(m, start, lo, hi, 8);
      const auto per = sm::periodicity(seq);
      bad += !(per.period == 1 && per.transient <= 1);
    }
    s.require("the Preisach model under cycling is periodic with period 1 after one cycle", bad == 0);
  }

  return s.done();
}

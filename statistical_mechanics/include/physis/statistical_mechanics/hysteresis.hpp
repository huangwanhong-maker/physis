// Hysteresis: hysterons, the Preisach model with its memory and Everett function, and interacting
// hysterons with their transition graphs.
//
// A hysteron is a two-state element driven by a scalar field H: it switches from 0 to 1 when H ≥ h⁺ and
// from 1 to 0 when H ≤ h⁻, h⁺ > h⁻, and keeps its state in between (Preisach 1935; Mayergoyz 1991,
// Mathematical Models of Hysteresis, ch. 1). Driven quasistatically (the field changes slowly against
// the switching), only the order of the field's values matters, never its rate.
//
// The Preisach model. N independent hysterons with weights w_i and output M = Σ w_i s_i. Starting from
// negative saturation (every s_i = 0, H → −∞), let the input's history be reduced to its alternating
// reversal points r_1 > ... (maxima M_k, minima m_k) after the wiping-out rule: a value that rises
// past an earlier maximum erases that maximum and the minimum after it, and a value that falls below an
// earlier minimum erases that minimum and the maximum after it (Mayergoyz 1991, §1.2, the wiping-out
// property). With the Everett function
//
//   E(α, β) = Σ { w_i : β ≤ h⁻_i, h⁺_i ≤ α }     (α ≥ β; 0 otherwise; β = −∞ admitted)
//
// the weight of the hysterons inside the triangle T(α, β) of the Preisach plane, the output is
//
//   M = Σ_k [E(M_k, m_{k−1}) − E(M_k, m_k)],    m_0 = −∞,
//
// with the current value appended as the last reversal point and a missing last minimum taken as no
// term (Mayergoyz 1991, §1.3, the representation by the Everett function; in the 0/1 convention used
// here the factor 2 and the offset of the ±1 convention are absent). Two consequences characterise the
// model (Mayergoyz 1991, §1.4, Theorem 1.1: a hysteresis operator is a Preisach operator if and only if
// it has both):
//
//   return-point memory (wiping-out): a field that returns to a reversal point restores the state it had
//   there, whatever minor loop it made inside;
//   congruency: all minor loops between the same two values H_a < H_b are congruent, whatever history
//   led to them; the rise along the ascending branch from a minimum m to x is E(x, m).
//
// Interacting hysterons. With couplings c_ij (c_ii = 0) the thresholds depend on the state,
//
//   h⁺_i(s) = h⁺_i − Σ_j c_ij s_j,    h⁻_i(s) = h⁻_i − Σ_j c_ij s_j
//
// (van Hecke 2021, Phys. Rev. E 104, 054608, eq. 1; c_ij > 0 is cooperative: a neighbour in state 1
// helps i into state 1). A state s is stable on the interval [H⁻(s), H⁺(s)), H⁻(s) = max over s_i = 1
// of h⁻_i(s) (−∞ if none), H⁺(s) = min over s_i = 0 of h⁺_i(s) (+∞ if none), when that interval is not
// empty. Leaving it at H⁺(s) the hysteron attaining the minimum flips first; if the new state is not
// stable at that field an avalanche follows, resolved here by flipping the most unstable hysteron
// (largest excess H − h⁺_i(s) or h⁻_i(s) − H, ties to the lower index) until a stable state is reached
// (van Hecke 2021, §II, the "most unstable first" rule). An avalanche that returns to a state it
// visited never ends, and is reported. The transition graph (Mungan and Terzi 2019, Ann. Henri
// Poincaré 20, 2819; van Hecke 2021) has the stable states reachable from saturation as nodes and two
// edges from each: U(s), the state reached at H⁺(s), and D(s), the state reached at H⁻(s).
// With cooperative couplings (every c_ij ≥ 0) avalanches on a rising field flip only upward, their end
// does not depend on the order of the flips, and the no-passing property gives return-point memory
// (Sethna et al. 1993, Phys. Rev. Lett. 70, 3347); with couplings of both signs it can fail.
//
// Accuracy. Exact: thresholds are compared, never integrated. The interacting model holds at most 63
// hysterons, its state a bit mask. Checks: tests/check_hysteresis.cpp.

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace physis::statistical_mechanics {

struct Hysteron {
  double up = 0, down = 0;  // switches to 1 at H ≥ up, to 0 at H ≤ down; up > down
};

// ---- the Preisach model ------------------------------------------------------------------------------------------------------------

class Preisach {
 public:
  Preisach(std::vector<Hysteron> hysterons, std::vector<double> weights)
      : h_(std::move(hysterons)), w_(std::move(weights)), s_(h_.size(), 0) {
    if (w_.size() != h_.size()) throw std::invalid_argument("Preisach: one weight for each hysteron");
    for (const auto& x : h_)
      if (!(x.up > x.down)) throw std::invalid_argument("Preisach: a hysteron needs up > down");
  }

  std::size_t size() const { return h_.size(); }
  const std::vector<Hysteron>& hysterons() const { return h_; }
  const std::vector<double>& weights() const { return w_; }
  const std::vector<int>& state() const { return s_; }

  // H → +∞ (every hysteron 1) or H → −∞ (every hysteron 0).
  void saturate(bool high) { std::fill(s_.begin(), s_.end(), high ? 1 : 0); }

  // The field moves monotonically from its last value to H.
  void drive(double H) {
    for (std::size_t i = 0; i < h_.size(); i++) {
      if (H >= h_[i].up) s_[i] = 1;
      else if (H <= h_[i].down) s_[i] = 0;
    }
  }

  double output() const {
    double m = 0;
    for (std::size_t i = 0; i < h_.size(); i++) m += w_[i] * s_[i];
    return m;
  }

  // E(α, β): the weight of the hysterons with β ≤ down and up ≤ α; β may be −∞.
  double everett(double alpha, double beta) const {
    if (alpha < beta) return 0;
    double e = 0;
    for (std::size_t i = 0; i < h_.size(); i++)
      if (beta <= h_[i].down && h_[i].up <= alpha) e += w_[i];
    return e;
  }

 private:
  std::vector<Hysteron> h_;
  std::vector<double> w_;
  std::vector<int> s_;
};

// The memory of a Preisach model: the input's reversal points left by the wiping-out rule, from negative
// saturation. reversals() alternate maximum, minimum, maximum, ...; current() is the last input.
class TurningPoints {
 public:
  void drive(double x) {
    if (!started_) {
      started_ = true;
      current_ = x;
      return;
    }
    if (x == current_) return;
    const bool up = rising();
    if ((up && x < current_) || (!up && x > current_)) r_.push_back(current_);  // a reversal
    current_ = x;
    // Wiping out: the current value passes the reversal point two back.
    for (;;) {
      const std::size_t K = r_.size();
      if (K < 2) break;
      const bool now_up = rising();
      const double back = r_[K - 2];
      if ((now_up && current_ >= back) || (!now_up && current_ <= back)) r_.resize(K - 2);
      else break;
    }
  }

  const std::vector<double>& reversals() const { return r_; }
  double current() const { return current_; }
  // Rising after a minimum (or from saturation), falling after a maximum.
  bool rising() const { return r_.size() % 2 == 0; }

  // M = Σ_k [E(M_k, m_{k−1}) − E(M_k, m_k)] with the current value as the last point; everett(α, β)
  // must accept β = −∞.
  template <class Everett>
  double everett_sum(Everett&& everett) const {
    if (!started_) return 0;
    std::vector<double> p = r_;
    p.push_back(current_);
    const double ninf = -std::numeric_limits<double>::infinity();
    double m = 0;
    for (std::size_t k = 0; k < p.size(); k += 2) {  // p[k] are the maxima
      const double below = k == 0 ? ninf : p[k - 1];
      m += everett(p[k], below);
      if (k + 1 < p.size()) m -= everett(p[k], p[k + 1]);
    }
    return m;
  }
  double output(const Preisach& model) const {
    return everett_sum([&](double a, double b) { return model.everett(a, b); });
  }

 private:
  std::vector<double> r_;
  double current_ = -std::numeric_limits<double>::infinity();
  bool started_ = false;
};

// ---- interacting hysterons ---------------------------------------------------------------------------------------------------------

using Bits = std::uint64_t;

inline int bit(Bits s, std::size_t i) { return static_cast<int>((s >> i) & 1u); }

class InteractingHysterons {
 public:
  struct Range {
    double low, high;  // stable for low ≤ H < high
    bool stable() const { return low < high; }
  };
  struct Sweep {
    std::optional<Bits> state;                     // empty when an avalanche never ends
    std::vector<std::pair<double, Bits>> events;   // the field and the state after each avalanche
  };

  InteractingHysterons(std::vector<Hysteron> hysterons, std::vector<std::vector<double>> couplings)
      : h_(std::move(hysterons)), c_(std::move(couplings)) {
    if (h_.size() > 63) throw std::invalid_argument("InteractingHysterons: at most 63 hysterons");
    if (c_.size() != h_.size()) throw std::invalid_argument("InteractingHysterons: couplings must be n × n");
    for (std::size_t i = 0; i < h_.size(); i++) {
      if (c_[i].size() != h_.size()) throw std::invalid_argument("InteractingHysterons: couplings must be n × n");
      if (c_[i][i] != 0) throw std::invalid_argument("InteractingHysterons: c_ii must be 0");
      if (!(h_[i].up > h_[i].down)) throw std::invalid_argument("InteractingHysterons: up > down");
    }
  }

  std::size_t size() const { return h_.size(); }
  const std::vector<Hysteron>& hysterons() const { return h_; }
  const std::vector<std::vector<double>>& couplings() const { return c_; }

  double shift(std::size_t i, Bits s) const {
    double f = 0;
    for (std::size_t j = 0; j < h_.size(); j++)
      if (bit(s, j)) f += c_[i][j];
    return f;
  }
  double up(std::size_t i, Bits s) const { return h_[i].up - shift(i, s); }
  double down(std::size_t i, Bits s) const { return h_[i].down - shift(i, s); }

  Range range(Bits s) const {
    Range r{-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    for (std::size_t i = 0; i < h_.size(); i++) {
      if (bit(s, i)) r.low = std::max(r.low, down(i, s));
      else r.high = std::min(r.high, up(i, s));
    }
    return r;
  }

  // The hysteron that leaves s first on a rising (or falling) field: the argmin of up (argmax of down).
  std::optional<std::size_t> initiator(Bits s, bool rising) const {
    std::optional<std::size_t> best;
    double v = 0;
    for (std::size_t i = 0; i < h_.size(); i++) {
      if (bit(s, i) == (rising ? 1 : 0)) continue;
      const double t = rising ? up(i, s) : down(i, s);
      if (!best || (rising ? t < v : t > v)) {
        best = i;
        v = t;
      }
    }
    return best;
  }

  // Flip `first`, then flip the most unstable hysteron until the state is stable at H; empty if a state
  // repeats (the start included).
  std::optional<Bits> avalanche(Bits s, std::size_t first, double H) const {
    std::vector<Bits> seen{s};
    s ^= Bits{1} << first;
    for (;;) {
      if (std::find(seen.begin(), seen.end(), s) != seen.end()) return std::nullopt;
      seen.push_back(s);
      std::optional<std::size_t> worst;
      double excess = 0;
      for (std::size_t i = 0; i < h_.size(); i++) {
        const double e = bit(s, i) ? down(i, s) - H : H - up(i, s);
        if (e > excess) {
          excess = e;
          worst = i;
        }
      }
      if (!worst) return s;
      s ^= Bits{1} << *worst;
    }
  }

  // Relax s at the field H, flipping the most unstable first; empty if it never settles.
  std::optional<Bits> relax(Bits s, double H) const {
    std::vector<Bits> seen;
    for (;;) {
      if (std::find(seen.begin(), seen.end(), s) != seen.end()) return std::nullopt;
      seen.push_back(s);
      std::optional<std::size_t> worst;
      double excess = 0;
      for (std::size_t i = 0; i < h_.size(); i++) {
        const double e = bit(s, i) ? down(i, s) - H : H - up(i, s);
        if (e > excess) {
          excess = e;
          worst = i;
        }
      }
      if (!worst) return s;
      s ^= Bits{1} << *worst;
    }
  }

  // The field moves quasistatically and monotonically from `from` to `to`, starting in s (stable at
  // `from`); every threshold crossed starts an avalanche at that field.
  Sweep sweep(Bits s, double from, double to, std::size_t max_events = 100000) const {
    Sweep out;
    const bool rising = to > from;
    for (std::size_t n = 0; n < max_events; n++) {
      const Range r = range(s);
      const double edge = rising ? r.high : r.low;
      if (rising ? edge > to : edge < to) {
        out.state = s;
        return out;
      }
      const auto i = initiator(s, rising);
      if (!i) {
        out.state = s;
        return out;
      }
      const auto next = avalanche(s, *i, edge);
      if (!next) return out;
      s = *next;
      out.events.push_back({edge, s});
    }
    return out;
  }

 private:
  std::vector<Hysteron> h_;
  std::vector<std::vector<double>> c_;
};

// The transition graph: the stable states reached from `start` (stable at −∞ when it is 0) by U and D.
struct TransitionGraph {
  static constexpr long none = -1;     // saturated: there is no edge that way
  static constexpr long endless = -2;  // the avalanche never ends
  std::vector<Bits> states;
  std::vector<InteractingHysterons::Range> ranges;
  std::vector<long> up, down;  // indices into states, or none, or endless
  std::unordered_map<Bits, std::size_t> index;
};

inline TransitionGraph transition_graph(const InteractingHysterons& model, Bits start = 0) {
  TransitionGraph g;
  auto add = [&](Bits s) -> std::size_t {
    const auto it = g.index.find(s);
    if (it != g.index.end()) return it->second;
    g.index.emplace(s, g.states.size());
    g.states.push_back(s);
    g.ranges.push_back(model.range(s));
    g.up.push_back(TransitionGraph::none);
    g.down.push_back(TransitionGraph::none);
    return g.states.size() - 1;
  };
  add(start);
  for (std::size_t k = 0; k < g.states.size(); k++) {
    const Bits s = g.states[k];
    const auto r = g.ranges[k];
    for (const bool rising : {true, false}) {
      const auto i = model.initiator(s, rising);
      long edge = TransitionGraph::none;
      if (i) {
        const auto next = model.avalanche(s, *i, rising ? r.high : r.low);
        edge = next ? static_cast<long>(add(*next)) : TransitionGraph::endless;
      }
      (rising ? g.up : g.down)[k] = edge;
    }
  }
  return g;
}

// The states at H_min after each of `count` cycles H_min → H_max → H_min, from s stable at H_min;
// the sequence stops early at an avalanche that never ends.
inline std::vector<Bits> cycle_states(const InteractingHysterons& model, Bits s, double low, double high,
                                      std::size_t count) {
  std::vector<Bits> out{s};
  for (std::size_t k = 0; k < count; k++) {
    const auto a = model.sweep(s, low, high);
    if (!a.state) break;
    const auto b = model.sweep(*a.state, high, low);
    if (!b.state) break;
    s = *b.state;
    out.push_back(s);
  }
  return out;
}

// The eventual period of a sequence (the least p with x[k] = x[k+p] for every k past a transient), and
// the length of that transient; {0, 0} if no period shows within it.
struct Periodicity {
  std::size_t period = 0, transient = 0;
};
inline Periodicity periodicity(const std::vector<Bits>& x) {
  for (std::size_t t = 0; t < x.size(); t++)
    for (std::size_t p = 1; t + 2 * p <= x.size(); p++) {
      bool ok = true;
      for (std::size_t k = t; k + p < x.size() && ok; k++) ok = x[k] == x[k + p];
      if (ok) return {p, t};
    }
  return {};
}

}  // namespace physis::statistical_mechanics

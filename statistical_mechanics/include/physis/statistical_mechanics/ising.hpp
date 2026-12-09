// Ising models on any graph with fields: their energy, the exact Boltzmann law of small models, ground states by
// enumeration, the cut of a configuration, QUBO problems written as Ising models, and the single-site dynamics of
// Glauber and of Metropolis as Markov chains whose detailed balance is checked (provisional; added for the
// physical-computing domain's probabilistic and analogue families, ADR 0076).
//
// The model. Spins s_i ∈ {−1, +1}, i = 0 … n − 1, symmetric couplings J_ij = J_ji with J_ii = 0, fields h_i:
//
//   H(s) = −½ Σ_{i,j} J_ij s_i s_j − Σ_i h_i s_i = −Σ_{i<j} J_ij s_i s_j − Σ_i h_i s_i,
//
// with the local field I_i(s) = −∂H/∂s_i = Σ_j J_ij s_j + h_i and the change of energy on flipping s_i,
// ΔH_i = 2 s_i I_i (Ising 1925; the convention of Camsari et al. 2017 and of the monograph's ch. 36). potts.hpp
// holds q states on a square lattice with no field; this header holds two states on any graph with fields.
// A configuration is indexed by the integer whose bit i is set when s_i = +1.
//
// Exact law. For n ≤ 22 every one of the 2^n configurations is enumerated: p(s) = e^{−βH(s)}/Z, with the least
// energy subtracted before exponentiating so that nothing overflows; ln Z is returned with that shift restored.
//
// Cuts. For non-negative weights w_ij on the edges of a graph, the model with J = −w and h = 0 has
// H(s) = Σ_{i<j} w_ij s_i s_j = W − 2 cut(s), W = Σ_{i<j} w_ij, cut(s) the weight of the edges whose ends differ: its
// ground states are the maximum cuts.
//
// QUBO. A quadratic form xᵀQx on x ∈ {0, 1}^n is an Ising model under x = (1 + s)/2:
//   J_ij = −(Q_ij + Q_ji)/4 (i ≠ j),  h_i = −½ [Q_ii + ½ Σ_{j≠i} (Q_ij + Q_ji)],
// and xᵀQx = H(s) + c with c = ¼ Σ_{i≠j} Q_ij + ½ Σ_i Q_ii, exactly for every x (expand x_i x_j = (1 + s_i + s_j +
// s_i s_j)/4). The same formulas appear in the monograph's ch. 37 (its QUBO-to-oscillator compilation).
//
// Dynamics. A single-site update at site i replaces s_i by a draw that depends on I_i:
// - heat bath (Glauber 1963): P(s_i' = +1) = 1/(1 + e^{−2βI_i}) = (1 + tanh βI_i)/2, so the flip probability from
//   s_i is 1/(1 + e^{βΔH_i});
// - Metropolis (Metropolis et al. 1953): flip with probability min(1, e^{−βΔH_i}).
// Both kernels P_i satisfy detailed balance with respect to the Boltzmann law, π(s) P_i(s → s^i) =
// π(s^i) P_i(s^i → s), s^i the configuration with s_i flipped; so do their mixtures (a random scan), and every
// product of them (a sequential sweep) leaves π stationary without being reversible. update_law() propagates a law
// by one P_i exactly; detailed_balance_defect() measures the largest violation over all pairs, which is rounding.
// glauber_rates() writes the continuous-time chain in which each site attempts an update at rate ν: rates
// k(s → s^i) = ν P_i(s → s^i), for master_equation.hpp's stationary law and entropy production (zero here).
//
// Sampling. IsingChain carries one configuration and updates it from calx's keyed streams; its local fields are
// computed afresh at each update (O(n)), which serves the small models of the checks and of the p-bit simulators.
//
// Limits: dense couplings (O(n²) memory); enumeration for n ≤ 22, rate matrices for n ≤ 10. Checks:
// tests/check_ising.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/random/stream.hpp>

namespace physis::statistical_mechanics {

using Spins = std::vector<int>;  // each ±1

struct IsingModel {
  calx::linalg::Matrix J;  // symmetric, zero diagonal
  std::vector<double> h;

  IsingModel() = default;
  explicit IsingModel(std::size_t n) : J(n), h(n, 0.0) {}
  std::size_t size() const { return h.size(); }

  // Sets J_ij = J_ji = v.
  void couple(std::size_t i, std::size_t j, double v) {
    if (i == j || i >= size() || j >= size()) throw std::invalid_argument("physis::statistical_mechanics::IsingModel::couple: two distinct sites");
    J(i, j) = J(j, i) = v;
  }
  void validate() const {
    if (J.n != h.size()) throw std::invalid_argument("physis::statistical_mechanics::IsingModel: one field per site");
    for (std::size_t i = 0; i < J.n; i++) {
      if (J(i, i) != 0) throw std::invalid_argument("physis::statistical_mechanics::IsingModel: no self-coupling");
      for (std::size_t j = 0; j < i; j++)
        if (J(i, j) != J(j, i)) throw std::invalid_argument("physis::statistical_mechanics::IsingModel: symmetric couplings");
    }
  }
  double local_field(const Spins& s, std::size_t i) const {
    double f = h[i];
    for (std::size_t j = 0; j < s.size(); j++) f += J(i, j) * s[j];
    return f;
  }
  double energy(const Spins& s) const {
    double e = 0;
    for (std::size_t i = 0; i < s.size(); i++) {
      double c = 0;
      for (std::size_t j = i + 1; j < s.size(); j++) c += J(i, j) * s[j];
      e -= s[i] * (c + h[i]);
    }
    return e;
  }
  // The largest Σ_j |J_ij| + |h_i| over the sites.
  double max_weighted_degree() const {
    double m = 0;
    for (std::size_t i = 0; i < size(); i++) {
      double d = std::fabs(h[i]);
      for (std::size_t j = 0; j < size(); j++) d += std::fabs(J(i, j));
      m = std::max(m, d);
    }
    return m;
  }
};

inline Spins spins_of(std::uint64_t index, std::size_t n) {
  Spins s(n);
  for (std::size_t i = 0; i < n; i++) s[i] = (index >> i) & 1u ? 1 : -1;
  return s;
}
inline std::uint64_t index_of(const Spins& s) {
  std::uint64_t x = 0;
  for (std::size_t i = 0; i < s.size(); i++)
    if (s[i] > 0) x |= std::uint64_t(1) << i;
  return x;
}
inline double magnetisation(const Spins& s) {
  double m = 0;
  for (int v : s) m += v;
  return m / static_cast<double>(s.size());
}

namespace ising_detail {
inline void require_enumerable(std::size_t n, std::size_t limit, const char* where) {
  if (n == 0 || n > limit) throw std::invalid_argument(where);
}
// The energies of all 2^n configurations, by Gray code: each step flips one spin and changes H by ΔH_i = 2 s_i I_i.
inline std::vector<double> all_energies(const IsingModel& m) {
  const std::size_t n = m.size();
  const std::uint64_t N = std::uint64_t(1) << n;
  std::vector<double> e(N);
  Spins s(n, -1);
  double E = m.energy(s);
  e[0] = E;
  std::uint64_t gray = 0;
  for (std::uint64_t k = 1; k < N; k++) {
    std::size_t i = 0;
    while (!((k >> i) & 1u)) i++;  // the lowest set bit of k is the spin the Gray code flips
    E += 2 * s[i] * m.local_field(s, i);
    s[i] = -s[i];
    gray ^= std::uint64_t(1) << i;
    e[gray] = E;
  }
  return e;
}
}  // namespace ising_detail

struct ExactLaw {
  std::vector<double> probability;  // by configuration index
  std::vector<double> energy;
  double log_partition = 0;         // ln Z
  double mean_energy = 0;
  double min_energy = 0, max_energy = 0;
};

// The Boltzmann law of a model of at most 22 spins at inverse temperature β (in the units of 1/H).
inline ExactLaw exact_law(const IsingModel& m, double beta) {
  m.validate();
  ising_detail::require_enumerable(m.size(), 22, "physis::statistical_mechanics::exact_law: between 1 and 22 spins");
  ExactLaw L;
  L.energy = ising_detail::all_energies(m);
  L.min_energy = *std::min_element(L.energy.begin(), L.energy.end());
  L.max_energy = *std::max_element(L.energy.begin(), L.energy.end());
  L.probability.resize(L.energy.size());
  double z = 0;
  for (std::size_t k = 0; k < L.energy.size(); k++) z += L.probability[k] = std::exp(-beta * (L.energy[k] - L.min_energy));
  double ee = 0;
  for (std::size_t k = 0; k < L.energy.size(); k++) {
    L.probability[k] /= z;
    ee += L.probability[k] * L.energy[k];
  }
  L.mean_energy = ee;
  L.log_partition = std::log(z) - beta * L.min_energy;
  return L;
}

struct GroundStates {
  double energy = 0;
  std::vector<std::uint64_t> states;  // every configuration within the tolerance of the least energy
};

inline GroundStates ground_states(const IsingModel& m, double tolerance = 1e-9) {
  m.validate();
  ising_detail::require_enumerable(m.size(), 26, "physis::statistical_mechanics::ground_states: between 1 and 26 spins");
  const auto e = ising_detail::all_energies(m);
  GroundStates g;
  g.energy = *std::min_element(e.begin(), e.end());
  for (std::size_t k = 0; k < e.size(); k++)
    if (e[k] <= g.energy + tolerance) g.states.push_back(k);
  return g;
}

// ---- cuts and QUBO ---------------------------------------------------------------------------------------------------

// The model whose ground states are the maximum cuts of the graph of weights w (symmetric, zero diagonal).
inline IsingModel max_cut_model(const calx::linalg::Matrix& w) {
  IsingModel m(w.n);
  for (std::size_t i = 0; i < w.n; i++)
    for (std::size_t j = 0; j < w.n; j++)
      if (i != j) m.J(i, j) = -w(i, j);
  m.validate();
  return m;
}
inline double cut_value(const calx::linalg::Matrix& w, const Spins& s) {
  double c = 0;
  for (std::size_t i = 0; i < w.n; i++)
    for (std::size_t j = i + 1; j < w.n; j++)
      if (s[i] != s[j]) c += w(i, j);
  return c;
}
inline double total_weight(const calx::linalg::Matrix& w) {
  double t = 0;
  for (std::size_t i = 0; i < w.n; i++)
    for (std::size_t j = i + 1; j < w.n; j++) t += w(i, j);
  return t;
}

struct QuboAsIsing {
  IsingModel model;
  double offset = 0;  // xᵀQx = H(s) + offset for s = 2x − 1
};

inline QuboAsIsing from_qubo(const calx::linalg::Matrix& Q) {
  const std::size_t n = Q.n;
  QuboAsIsing out{IsingModel(n), 0.0};
  for (std::size_t i = 0; i < n; i++) {
    double row = 0;
    for (std::size_t j = 0; j < n; j++)
      if (j != i) {
        out.model.J(i, j) = -(Q(i, j) + Q(j, i)) / 4;
        row += Q(i, j) + Q(j, i);
        out.offset += Q(i, j) / 4;
      }
    out.model.h[i] = -0.5 * (Q(i, i) + 0.5 * row);
    out.offset += Q(i, i) / 2;
  }
  return out;
}
inline double qubo_value(const calx::linalg::Matrix& Q, const std::vector<int>& x) {
  double v = 0;
  for (std::size_t i = 0; i < Q.n; i++)
    for (std::size_t j = 0; j < Q.n; j++) v += Q(i, j) * x[i] * x[j];
  return v;
}

// ---- single-site dynamics ----------------------------------------------------------------------------------------------

enum class SpinUpdate { heat_bath, metropolis };

// The probability that an update at site i flips s_i, given the change of energy ΔH of the flip.
inline double flip_probability(double delta_energy, double beta, SpinUpdate rule) {
  if (rule == SpinUpdate::heat_bath) return 1 / (1 + std::exp(beta * delta_energy));
  return delta_energy <= 0 ? 1.0 : std::exp(-beta * delta_energy);
}
inline double flip_probability(const IsingModel& m, const Spins& s, std::size_t i, double beta, SpinUpdate rule) {
  return flip_probability(2 * s[i] * m.local_field(s, i), beta, rule);
}

// p ↦ p P_i: a law over the 2^n configurations after one update at site i.
inline std::vector<double> update_law(const IsingModel& m, const std::vector<double>& p, std::size_t i, double beta, SpinUpdate rule) {
  const std::size_t n = m.size();
  ising_detail::require_enumerable(n, 22, "physis::statistical_mechanics::update_law: between 1 and 22 spins");
  if (p.size() != (std::size_t(1) << n) || i >= n) throw std::invalid_argument("physis::statistical_mechanics::update_law: a law over 2^n configurations, a site below n");
  std::vector<double> q(p.size(), 0.0);
  for (std::uint64_t x = 0; x < p.size(); x++) {
    if (p[x] == 0) continue;
    const Spins s = spins_of(x, n);
    const double f = flip_probability(m, s, i, beta, rule);
    q[x] += p[x] * (1 - f);
    q[x ^ (std::uint64_t(1) << i)] += p[x] * f;
  }
  return q;
}

// The largest |π(s) P_i(s → s^i) − π(s^i) P_i(s^i → s)| over all s and i, relative to the larger of the two.
inline double detailed_balance_defect(const IsingModel& m, double beta, SpinUpdate rule) {
  const auto L = exact_law(m, beta);
  const std::size_t n = m.size();
  double worst = 0;
  for (std::uint64_t x = 0; x < L.probability.size(); x++) {
    const Spins s = spins_of(x, n);
    for (std::size_t i = 0; i < n; i++) {
      const std::uint64_t y = x ^ (std::uint64_t(1) << i);
      if (y < x) continue;
      Spins t = s;
      t[i] = -t[i];
      const double a = L.probability[x] * flip_probability(m, s, i, beta, rule);
      const double b = L.probability[y] * flip_probability(m, t, i, beta, rule);
      const double scale = std::max(a, b);
      if (scale > 0) worst = std::max(worst, std::fabs(a - b) / scale);
    }
  }
  return worst;
}

// The rates of the continuous-time chain in which every site attempts an update at rate ν (n ≤ 10).
inline calx::linalg::Matrix glauber_rates(const IsingModel& m, double beta, SpinUpdate rule, double attempt_rate = 1) {
  const std::size_t n = m.size();
  ising_detail::require_enumerable(n, 10, "physis::statistical_mechanics::glauber_rates: between 1 and 10 spins");
  const std::size_t N = std::size_t(1) << n;
  calx::linalg::Matrix k(N);
  for (std::uint64_t x = 0; x < N; x++) {
    const Spins s = spins_of(x, n);
    for (std::size_t i = 0; i < n; i++) k(x, x ^ (std::uint64_t(1) << i)) = attempt_rate * flip_probability(m, s, i, beta, rule);
  }
  return k;
}

// Total variation distance between two laws on one set.
inline double total_variation(const std::vector<double>& p, const std::vector<double>& q) {
  if (p.size() != q.size()) throw std::invalid_argument("physis::statistical_mechanics::total_variation: laws on one set");
  double d = 0;
  for (std::size_t k = 0; k < p.size(); k++) d += std::fabs(p[k] - q[k]);
  return d / 2;
}

// ---- a sampler ------------------------------------------------------------------------------------------------------------

class IsingChain {
 public:
  IsingChain(const IsingModel& m, Spins start) : m_(m), s_(std::move(start)) {
    m_.validate();
    if (s_.size() != m_.size()) throw std::invalid_argument("physis::statistical_mechanics::IsingChain: one spin per site");
    for (int v : s_)
      if (v != 1 && v != -1) throw std::invalid_argument("physis::statistical_mechanics::IsingChain: spins ±1");
  }
  const Spins& spins() const { return s_; }
  const IsingModel& model() const { return m_; }
  double energy() const { return m_.energy(s_); }
  // One update at site i; returns whether it flipped.
  bool update(std::size_t i, double beta, SpinUpdate rule, calx::random::Stream& rng) {
    const double f = flip_probability(m_, s_, i, beta, rule);
    if (rng.uniform() < f) {
      s_[i] = -s_[i];
      return true;
    }
    return false;
  }
  void sweep(double beta, SpinUpdate rule, calx::random::Stream& rng) {
    for (std::size_t i = 0; i < s_.size(); i++) update(i, beta, rule, rng);
  }
  void random_sweep(double beta, SpinUpdate rule, calx::random::Stream& rng) {
    for (std::size_t k = 0; k < s_.size(); k++) update(static_cast<std::size_t>(rng.below(s_.size())), beta, rule, rng);
  }

 private:
  IsingModel m_;
  Spins s_;
};

}  // namespace physis::statistical_mechanics

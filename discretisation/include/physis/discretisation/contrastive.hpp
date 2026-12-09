// Learning in a physical network by comparing two of its equilibria: equilibrium propagation and coupled learning
// (proposed with the learning networks of the physical-computing domain).
//
// 1. Energy-based systems. A system has free coordinates x ∈ ℝⁿ (its inputs held fixed inside the energy) and
//    parameters θ ∈ ℝᵐ, and rests at a minimum x_F(θ) of an energy E(x; θ). A task is a cost C(x) on its outputs, here
//    C(x) = ½ Σ_o (x_o − y_o)². Equilibrium propagation (Scellier and Bengio 2017, Frontiers in Computational
//    Neuroscience 11, 24) nudges the system towards the target, x^β = argmin E + β C, and estimates
//      ∇_θ C(x_F(θ)) = lim_{β→0} (1/β) [∂_θ E(x^β; θ) − ∂_θ E(x_F; θ)],
//    which holds wherever x_F is a non-degenerate minimum and E, C are twice continuously differentiable (implicit
//    differentiation of ∇_x E(x^β) + β ∇C(x^β) = 0 at β = 0). Each parameter needs only ∂_θ E at its own element in two
//    states: the rule is local. The one-sided estimate errs by O(β); the symmetric one, (1/2β)[∂_θE(x^β) − ∂_θE(x^{−β})],
//    by O(β²) (a central difference of the same function of β; Laborieux et al. 2021 for its use).
// 2. Coupled learning (Stern, Hexner, Rocks and Liu 2021, Physical Review X 11, 021045) clamps the outputs instead,
//    x_O^C = x_O^F + η (y − x_O^F), the other free coordinates relaxing, and moves θ against
//    (1/η) [∂_θ E(x^C) − ∂_θ E(x^F)]. For a quadratic energy (a linear network) the clamped state is exactly the nudged
//    state of the weighted cost C_H(x) = ½ (x_O − y)ᵀ H (x_O − y) at β = η/(1 − η), with H the Hessian of the energy
//    in the outputs once the hidden coordinates have relaxed (the Schur complement; for a resistor network, the
//    conductance matrix the outputs see). So as η → 0 coupled learning descends C_H with H held fixed, which for one
//    output is the plain cost's gradient times H > 0 (derivation here, each step a check).
// 3. Resistor networks. With conductances k_e (S) on a graph, voltages at the input vertices and the other potentials
//    free, the energy is E = ½ Σ_e k_e (Δv_e)² (half the power dissipated, W; Thomson's principle makes the free state
//    its minimum), so ∂E/∂k_e = ½ (Δv_e)²: the local rule of both methods compares each resistor's squared voltage in
//    two states (Stern et al.'s Δk_e ∝ −[(Δv_e^C)² − (Δv_e^F)²]/η). The states are solved by kirchhoff.hpp: the
//    nudged state adds an edge of conductance β from each output to a vertex held at its target. The exact gradient of
//    the cost is the adjoint's, dC/dk_e = −Δu_e Δv_e^F with L_ff u = P_Oᵀ (v_O − y), u = 0 at the inputs.
//
// The general part minimises any energy by Newton's method with a Levenberg shift and a backtracking line search
// (calx's Cholesky), to a gradient norm the caller states. Limits: equilibria only (the network is assumed to settle
// before it is read; transients and their energy are a caller's); static, noise-free comparisons (a caller adds the
// noise of the comparison and the bounds of real resistors). Checks: tests/check_contrastive.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/linalg/cholesky.hpp>
#include <calx/linalg/dense.hpp>
#include <physis/discretisation/kirchhoff.hpp>

namespace physis::discretisation {

// ---- Energy-based systems ---------------------------------------------------------------------------------------------

// An energy over free coordinates x with parameters θ, its derivatives in x, and its derivative in θ.
struct EnergySystem {
  std::size_t coordinates = 0, parameters = 0;
  std::function<double(const std::vector<double>& x, const std::vector<double>& theta)> energy;
  std::function<std::vector<double>(const std::vector<double>& x, const std::vector<double>& theta)> gradient;   // ∂E/∂x
  std::function<calx::linalg::Matrix(const std::vector<double>& x, const std::vector<double>& theta)> hessian;    // ∂²E/∂x²
  std::function<std::vector<double>(const std::vector<double>& x, const std::vector<double>& theta)> parameter_gradient;  // ∂E/∂θ
};

// The quadratic cost ½ Σ_o w_o (x_o − y_o)² on some coordinates (weights 1 unless given).
struct OutputCost {
  std::vector<std::size_t> outputs;
  std::vector<double> targets;
  std::vector<double> weights;  // empty: all 1
  double weight(std::size_t i) const { return weights.empty() ? 1.0 : weights[i]; }
  double value(const std::vector<double>& x) const {
    double c = 0;
    for (std::size_t i = 0; i < outputs.size(); i++) c += 0.5 * weight(i) * (x[outputs[i]] - targets[i]) * (x[outputs[i]] - targets[i]);
    return c;
  }
};

struct EnergyMinimum {
  std::vector<double> x;
  double energy = 0;
  std::size_t iterations = 0;
  bool converged = false;
};

// Minimises E(x; θ) + β C(x) over the coordinates not in `fixed` (those keep their values in x0), by Newton's method with
// a Levenberg shift where the Hessian is not positive definite and a backtracking line search, until ‖∇‖ ≤ tolerance.
inline EnergyMinimum minimise_energy(const EnergySystem& sys, const std::vector<double>& theta, std::vector<double> x0, const OutputCost* cost = nullptr,
                                     double beta = 0, const std::vector<std::size_t>& fixed = {}, double tolerance = 1e-11, std::size_t max_iterations = 200) {
  const std::size_t n = sys.coordinates;
  if (x0.size() != n) throw std::invalid_argument("physis::discretisation::minimise_energy: one start value per coordinate");
  std::vector<char> is_fixed(n, 0);
  for (std::size_t i : fixed) is_fixed.at(i) = 1;
  std::vector<std::size_t> free;
  for (std::size_t i = 0; i < n; i++)
    if (!is_fixed[i]) free.push_back(i);
  auto total = [&](const std::vector<double>& x) { return sys.energy(x, theta) + (cost && beta != 0 ? beta * cost->value(x) : 0.0); };
  auto grad = [&](const std::vector<double>& x) {
    auto g = sys.gradient(x, theta);
    if (cost && beta != 0)
      for (std::size_t i = 0; i < cost->outputs.size(); i++) g[cost->outputs[i]] += beta * cost->weight(i) * (x[cost->outputs[i]] - cost->targets[i]);
    return g;
  };
  EnergyMinimum out;
  out.x = std::move(x0);
  double f = total(out.x);
  const std::size_t m = free.size();
  for (out.iterations = 0; out.iterations < max_iterations; out.iterations++) {
    const auto g = grad(out.x);
    double gn = 0;
    for (std::size_t i : free) gn += g[i] * g[i];
    if (std::sqrt(gn) <= tolerance) {
      out.converged = true;
      break;
    }
    auto Hf = sys.hessian(out.x, theta);
    if (cost && beta != 0)
      for (std::size_t i = 0; i < cost->outputs.size(); i++) Hf(cost->outputs[i], cost->outputs[i]) += beta * cost->weight(i);
    calx::linalg::Matrix H(m);
    double scale = 0;
    for (std::size_t i = 0; i < m; i++) {
      for (std::size_t j = 0; j < m; j++) H(i, j) = Hf(free[i], free[j]);
      scale = std::max(scale, std::fabs(H(i, i)));
    }
    std::vector<double> rhs(m);
    for (std::size_t i = 0; i < m; i++) rhs[i] = -g[free[i]];
    double shift = 0;
    std::vector<double> d;
    for (int attempt = 0; attempt < 60; attempt++) {
      auto Hs = H;
      for (std::size_t i = 0; i < m; i++) Hs(i, i) += shift;
      const auto ch = calx::linalg::cholesky(Hs);
      if (ch.positive_definite) {
        d = calx::linalg::cholesky_solve(ch, rhs);
        break;
      }
      shift = shift == 0 ? 1e-10 * std::max(scale, 1.0) : 10 * shift;
    }
    if (d.empty()) break;
    // Backtracking on the energy (Armijo's condition). Where the full step changes the energy by no more than rounding,
    // the energy no longer orders the steps (a trial that happens to fall by rounding would be taken however short, and
    // the iteration would stall above the tolerance), so the full step is judged by the gradient's norm instead.
    double slope = 0;
    for (std::size_t i = 0; i < m; i++) slope -= rhs[i] * d[i];
    std::vector<double> trial = out.x;
    for (std::size_t i = 0; i < m; i++) trial[free[i]] = out.x[free[i]] + d[i];
    double ft = total(trial);
    bool accepted = false;
    if (std::fabs(ft - f) <= 1e-14 * std::max(1.0, std::fabs(f))) {
      const auto gt = grad(trial);
      double gtn = 0;
      for (std::size_t i : free) gtn += gt[i] * gt[i];
      if (!(gtn < gn)) break;
      accepted = true;
    } else {
      double t = 1;
      for (int k = 0; k < 60; k++) {
        if (k > 0) {
          for (std::size_t i = 0; i < m; i++) trial[free[i]] = out.x[free[i]] + t * d[i];
          ft = total(trial);
        }
        if (ft <= f + 1e-4 * t * slope) {
          accepted = true;
          break;
        }
        t *= 0.5;
      }
    }
    if (!accepted) break;
    out.x = trial;
    f = ft;
  }
  out.energy = sys.energy(out.x, theta);
  if (!out.converged) {
    const auto g = grad(out.x);
    double gn = 0;
    for (std::size_t i : free) gn += g[i] * g[i];
    out.converged = std::sqrt(gn) <= tolerance;
  }
  return out;
}

// Equilibrium propagation's estimate of ∇_θ C at the free state, from the free and the nudged states: one-sided with β,
// or symmetric (nudged at ±β) when `symmetric`.
inline std::vector<double> equilibrium_propagation(const EnergySystem& sys, const std::vector<double>& theta, const std::vector<double>& free_state,
                                                   const OutputCost& cost, double beta, bool symmetric = false, double tolerance = 1e-12) {
  if (!(beta > 0)) throw std::invalid_argument("physis::discretisation::equilibrium_propagation: β > 0");
  const auto plus = minimise_energy(sys, theta, free_state, &cost, beta, {}, tolerance);
  const auto gp = sys.parameter_gradient(plus.x, theta);
  std::vector<double> g0;
  double denom = beta;
  if (symmetric) {
    const auto minus = minimise_energy(sys, theta, free_state, &cost, -beta, {}, tolerance);
    g0 = sys.parameter_gradient(minus.x, theta);
    denom = 2 * beta;
  } else {
    g0 = sys.parameter_gradient(free_state, theta);
  }
  std::vector<double> out(gp.size());
  for (std::size_t j = 0; j < gp.size(); j++) out[j] = (gp[j] - g0[j]) / denom;
  return out;
}

// Coupled learning's contrast (1/η)[∂_θE(x^C) − ∂_θE(x^F)], the outputs clamped a fraction η of the way to their targets.
inline std::vector<double> coupled_learning(const EnergySystem& sys, const std::vector<double>& theta, const std::vector<double>& free_state,
                                            const OutputCost& cost, double eta, double tolerance = 1e-12) {
  if (!(eta > 0 && eta <= 1)) throw std::invalid_argument("physis::discretisation::coupled_learning: 0 < η ≤ 1");
  auto start = free_state;
  for (std::size_t i = 0; i < cost.outputs.size(); i++) start[cost.outputs[i]] += eta * (cost.targets[i] - free_state[cost.outputs[i]]);
  const auto clamped = minimise_energy(sys, theta, start, nullptr, 0, cost.outputs, tolerance);
  const auto gc = sys.parameter_gradient(clamped.x, theta), gf = sys.parameter_gradient(free_state, theta);
  std::vector<double> out(gc.size());
  for (std::size_t j = 0; j < gc.size(); j++) out[j] = (gc[j] - gf[j]) / eta;
  return out;
}

// ---- Linear resistor networks -----------------------------------------------------------------------------------------

struct ResistorStates {
  std::vector<double> potential;  // V, at every vertex
  std::vector<double> drop;       // Δv_e = v_a − v_b, V
  double power = 0;               // Σ k Δv², W
};

class ResistorLearningNetwork {
 public:
  ResistorLearningNetwork(std::size_t vertices, std::vector<std::pair<std::size_t, std::size_t>> edges, std::vector<std::size_t> inputs,
                          std::vector<std::size_t> outputs)
      : n_(vertices), edges_(std::move(edges)), inputs_(std::move(inputs)), outputs_(std::move(outputs)), k_(edges_.size(), 1.0) {
    std::vector<char> role(n_, 0);
    for (std::size_t v : inputs_) {
      if (v >= n_ || role[v]) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: distinct input vertices");
      role[v] = 1;
    }
    for (std::size_t v : outputs_) {
      if (v >= n_ || role[v]) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: output vertices distinct from each other and from the inputs");
      role[v] = 2;
    }
    if (inputs_.empty() || outputs_.empty()) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: inputs and outputs");
    for (const auto& [a, b] : edges_)
      if (a >= n_ || b >= n_ || a == b) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: edges between distinct vertices");
  }

  std::size_t vertices() const { return n_; }
  const std::vector<std::pair<std::size_t, std::size_t>>& edges() const { return edges_; }
  const std::vector<std::size_t>& inputs() const { return inputs_; }
  const std::vector<std::size_t>& outputs() const { return outputs_; }
  const std::vector<double>& conductances() const { return k_; }
  void set_conductances(std::vector<double> k) {
    if (k.size() != edges_.size()) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: one conductance per edge");
    for (double x : k)
      if (!(x > 0)) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: positive conductances");
    k_ = std::move(k);
  }

  // The free state: the inputs held at `input` volts.
  ResistorStates free_state(const std::vector<double>& input) const { return solve(input, {}, 0); }
  // The clamped state: outputs held at v_O^F + η (y − v_O^F).
  ResistorStates clamped_state(const std::vector<double>& input, const std::vector<double>& target, double eta) const {
    const auto F = free_state(input);
    std::vector<double> clamp(outputs_.size());
    for (std::size_t i = 0; i < outputs_.size(); i++) clamp[i] = F.potential[outputs_[i]] + eta * (target[i] - F.potential[outputs_[i]]);
    return solve(input, clamp, 0);
  }
  // The nudged state: argmin E + β C, an edge of conductance β from each output to its target (β > 0), or with −β.
  ResistorStates nudged_state(const std::vector<double>& input, const std::vector<double>& target, double beta) const {
    return solve(input, {}, beta, &target);
  }
  std::vector<double> read(const std::vector<double>& input) const {
    const auto F = free_state(input);
    std::vector<double> y(outputs_.size());
    for (std::size_t i = 0; i < outputs_.size(); i++) y[i] = F.potential[outputs_[i]];
    return y;
  }
  double cost(const std::vector<double>& input, const std::vector<double>& target) const {
    const auto y = read(input);
    double c = 0;
    for (std::size_t i = 0; i < y.size(); i++) c += 0.5 * (y[i] - target[i]) * (y[i] - target[i]);
    return c;
  }
  // The exact gradient of C by the adjoint: dC/dk_e = −Δu_e Δv_e^F.
  std::vector<double> cost_gradient(const std::vector<double>& input, const std::vector<double>& target) const {
    const auto F = free_state(input);
    std::vector<double> inj(n_, 0.0);
    for (std::size_t i = 0; i < outputs_.size(); i++) inj[outputs_[i]] = F.potential[outputs_[i]] - target[i];
    std::vector<std::pair<std::size_t, double>> grounded;
    for (std::size_t v : inputs_) grounded.push_back({v, 0.0});
    const auto U = solve_kirchhoff(network(), grounded, inj);
    std::vector<double> g(edges_.size());
    for (std::size_t e = 0; e < edges_.size(); e++) g[e] = -(U.potential[edges_[e].first] - U.potential[edges_[e].second]) * F.drop[e];
    return g;
  }
  // Coupled learning's contrast (1/2η)[(Δv^C)² − (Δv^F)²] (= (1/η)[∂E/∂k(x^C) − ∂E/∂k(x^F)]); a learning step is k −= α·contrast.
  std::vector<double> coupled_contrast(const std::vector<double>& input, const std::vector<double>& target, double eta) const {
    const auto F = free_state(input), C = clamped_state(input, target, eta);
    std::vector<double> g(edges_.size());
    for (std::size_t e = 0; e < edges_.size(); e++) g[e] = (C.drop[e] * C.drop[e] - F.drop[e] * F.drop[e]) / (2 * eta);
    return g;
  }
  // Equilibrium propagation's estimate of dC/dk, one-sided or symmetric.
  std::vector<double> equilibrium_contrast(const std::vector<double>& input, const std::vector<double>& target, double beta, bool symmetric = false) const {
    const auto P = nudged_state(input, target, beta);
    const auto M = symmetric ? nudged_state(input, target, -beta) : free_state(input);
    const double denom = symmetric ? 2 * beta : beta;
    std::vector<double> g(edges_.size());
    for (std::size_t e = 0; e < edges_.size(); e++) g[e] = (P.drop[e] * P.drop[e] - M.drop[e] * M.drop[e]) / (2 * denom);
    return g;
  }
  // H: the conductance matrix the outputs see with the inputs grounded and the hidden vertices relaxed (S).
  calx::linalg::Matrix output_conductance() const {
    const std::size_t o = outputs_.size();
    calx::linalg::Matrix H(o);
    for (std::size_t j = 0; j < o; j++) {
      std::vector<std::pair<std::size_t, double>> fixed;
      for (std::size_t v : inputs_) fixed.push_back({v, 0.0});
      for (std::size_t i = 0; i < o; i++) fixed.push_back({outputs_[i], i == j ? 1.0 : 0.0});
      const auto sol = solve_kirchhoff(network(), fixed);
      const auto div = divergence(network(), sol.flow);
      for (std::size_t i = 0; i < o; i++) H(i, j) = div[outputs_[i]];
    }
    return H;
  }
  ConductanceNetwork network() const {
    ConductanceNetwork net;
    net.vertices = n_;
    for (std::size_t e = 0; e < edges_.size(); e++) net.add(edges_[e].first, edges_[e].second, k_[e]);
    return net;
  }
  // The energy E(x; k) over the free (non-input) vertices as a general EnergySystem, for the general methods and their
  // checks: coordinates are all vertices' potentials, the inputs being held by the caller (pass them as fixed).
  EnergySystem as_energy_system() const {
    EnergySystem s;
    s.coordinates = n_, s.parameters = edges_.size();
    const auto edges = edges_;
    const std::size_t n = n_;
    s.energy = [edges](const std::vector<double>& x, const std::vector<double>& k) {
      double e = 0;
      for (std::size_t j = 0; j < edges.size(); j++) e += 0.5 * k[j] * (x[edges[j].first] - x[edges[j].second]) * (x[edges[j].first] - x[edges[j].second]);
      return e;
    };
    s.gradient = [edges, n](const std::vector<double>& x, const std::vector<double>& k) {
      std::vector<double> g(n, 0.0);
      for (std::size_t j = 0; j < edges.size(); j++) {
        const double d = k[j] * (x[edges[j].first] - x[edges[j].second]);
        g[edges[j].first] += d, g[edges[j].second] -= d;
      }
      return g;
    };
    s.hessian = [edges, n](const std::vector<double>&, const std::vector<double>& k) {
      calx::linalg::Matrix H(n);
      for (std::size_t j = 0; j < edges.size(); j++) {
        const auto [a, b] = edges[j];
        H(a, a) += k[j], H(b, b) += k[j], H(a, b) -= k[j], H(b, a) -= k[j];
      }
      return H;
    };
    s.parameter_gradient = [edges](const std::vector<double>& x, const std::vector<double>&) {
      std::vector<double> g(edges.size());
      for (std::size_t j = 0; j < edges.size(); j++) g[j] = 0.5 * (x[edges[j].first] - x[edges[j].second]) * (x[edges[j].first] - x[edges[j].second]);
      return g;
    };
    return s;
  }

 private:
  ResistorStates solve(const std::vector<double>& input, const std::vector<double>& clamp, double beta, const std::vector<double>* target = nullptr) const {
    if (input.size() != inputs_.size()) throw std::invalid_argument("physis::discretisation::ResistorLearningNetwork: one voltage per input");
    ConductanceNetwork net = network();
    std::vector<std::pair<std::size_t, double>> fixed;
    for (std::size_t i = 0; i < inputs_.size(); i++) fixed.push_back({inputs_[i], input[i]});
    for (std::size_t i = 0; i < clamp.size(); i++) fixed.push_back({outputs_[i], clamp[i]});
    std::vector<double> inj;
    if (beta != 0) {
      if (beta > 0) {
        // Edges of conductance β to vertices held at the targets.
        for (std::size_t i = 0; i < outputs_.size(); i++) {
          const std::size_t t = net.vertices++;
          net.add(outputs_[i], t, beta);
          fixed.push_back({t, (*target)[i]});
        }
      } else {
        // −β: E − |β| C, an injection β (v_o − y) cannot be written as a passive edge; solve the reduced system directly.
        return solve_negative_nudge(input, *target, -beta);
      }
    }
    const auto sol = solve_kirchhoff(net, fixed, inj);
    ResistorStates out;
    out.potential.assign(sol.potential.begin(), sol.potential.begin() + static_cast<std::ptrdiff_t>(n_));
    out.drop.resize(edges_.size());
    for (std::size_t e = 0; e < edges_.size(); e++) {
      out.drop[e] = out.potential[edges_[e].first] - out.potential[edges_[e].second];
      out.power += k_[e] * out.drop[e] * out.drop[e];
    }
    return out;
  }
  // argmin E − b C (b > 0 small enough that the reduced Laplacian minus b on the outputs stays positive definite).
  ResistorStates solve_negative_nudge(const std::vector<double>& input, const std::vector<double>& target, double b) const {
    std::vector<char> is_input(n_, 0);
    for (std::size_t v : inputs_) is_input[v] = 1;
    std::vector<std::size_t> index(n_, n_), free;
    for (std::size_t v = 0; v < n_; v++)
      if (!is_input[v]) index[v] = free.size(), free.push_back(v);
    std::vector<double> x(n_, 0.0);
    for (std::size_t i = 0; i < inputs_.size(); i++) x[inputs_[i]] = input[i];
    const std::size_t m = free.size();
    calx::linalg::Matrix A(m);
    std::vector<double> rhs(m, 0.0);
    for (std::size_t e = 0; e < edges_.size(); e++) {
      const auto [a, c] = edges_[e];
      const double k = k_[e];
      const bool fa = is_input[a], fc = is_input[c];
      if (!fa) A(index[a], index[a]) += k;
      if (!fc) A(index[c], index[c]) += k;
      if (!fa && !fc) A(index[a], index[c]) -= k, A(index[c], index[a]) -= k;
      if (!fa && fc) rhs[index[a]] += k * x[c];
      if (fa && !fc) rhs[index[c]] += k * x[a];
    }
    for (std::size_t i = 0; i < outputs_.size(); i++) {
      A(index[outputs_[i]], index[outputs_[i]]) -= b;
      rhs[index[outputs_[i]]] -= b * target[i];
    }
    const auto ch = calx::linalg::cholesky(A);
    if (!ch.positive_definite) throw std::domain_error("physis::discretisation::ResistorLearningNetwork: −β too large: the nudged energy has no minimum");
    const auto y = calx::linalg::cholesky_solve(ch, rhs);
    for (std::size_t i = 0; i < m; i++) x[free[i]] = y[i];
    ResistorStates out;
    out.potential = x;
    out.drop.resize(edges_.size());
    for (std::size_t e = 0; e < edges_.size(); e++) {
      out.drop[e] = x[edges_[e].first] - x[edges_[e].second];
      out.power += k_[e] * out.drop[e] * out.drop[e];
    }
    return out;
  }

  std::size_t n_;
  std::vector<std::pair<std::size_t, std::size_t>> edges_;
  std::vector<std::size_t> inputs_, outputs_;
  std::vector<double> k_;
};

}  // namespace physis::discretisation

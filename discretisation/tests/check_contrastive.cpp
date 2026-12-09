// Checks of learning by contrasting equilibria (contrastive.hpp), on a random resistor network of 10 vertices and 20
// edges with two inputs, and on a network of nonlinear (cubic) resistors.
//
// - The free state solved by Kirchhoff's laws is the minimum of E = ½ Σ k Δv² found by Newton's method (1e−11 V), and so
//   is the state nudged at −β (direct solve against the general minimiser, 1e−11 V).
// - The adjoint gradient dC/dk_e = −Δu_e Δv_e agrees with central differences of the cost (relative 1e−6).
// - Equilibrium propagation (Scellier and Bengio 2017): the one-sided estimate tends to the adjoint gradient with
//   error O(β) (observed order 1 ± 0.1, error below 1e−2 relative at β = 1e−3), the symmetric one with O(β²) (order 2 ± 0.1).
// - Coupled learning on a linear network: the clamped state at η is the nudged state of C_H at β = η/(1 − η)
//   (1e−10 V), and its contrast tends to ∇C_H with H held fixed at order 1 (± 0.1).
// - With one output, coupled learning's contrast is H times the plain gradient, H the output's conductance to ground
//   (relative spread of the ratio across edges below 1e−3 at η = 1e−4, O(η)).
// - A step against coupled learning's contrast lowers the cost.
// - A network of cubic resistors, co-content k(Δv²/2 + c Δv⁴/4): equilibrium propagation's symmetric estimate agrees with
//   central differences of C(x_F(k)) at β = 1e−3 (relative 1e−5; the estimate's error is O(β²) ≈ 1e−6).

#include <physis/discretisation/contrastive.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <set>
#include <vector>

using namespace physis::discretisation;

namespace {

std::vector<std::pair<std::size_t, std::size_t>> random_edges(std::uint64_t seed, std::size_t n, std::size_t m) {
  calx::random::Stream r(seed, 3, 0, 0);
  std::set<std::pair<std::size_t, std::size_t>> used;
  std::vector<std::pair<std::size_t, std::size_t>> out;
  for (std::size_t v = 1; v < n; v++) {
    const std::size_t u = r.below(v);
    used.insert({u, v});
    out.push_back({u, v});
  }
  while (out.size() < m) {
    std::size_t a = r.below(n), b = r.below(n);
    if (a == b) continue;
    if (a > b) std::swap(a, b);
    if (used.count({a, b})) continue;
    used.insert({a, b});
    out.push_back({a, b});
  }
  return out;
}

double max_rel(const std::vector<double>& a, const std::vector<double>& b) {
  double scale = 0, err = 0;
  for (std::size_t i = 0; i < a.size(); i++) scale = std::max(scale, std::fabs(b[i])), err = std::max(err, std::fabs(a[i] - b[i]));
  return err / scale;
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const std::size_t n = 10;
  const auto edges = random_edges(41, n, 20);
  calx::random::Stream r(42, 4, 0, 0);
  std::vector<double> k(edges.size());
  for (double& x : k) x = r.uniform(0.5, 2.0);
  const std::vector<double> input{1.0, -0.4};
  const std::vector<double> target{0.35, -0.1};
  ResistorLearningNetwork net(n, edges, {0, 1}, {8, 9});
  net.set_conductances(k);

  // Free state against the general minimiser, and the negative nudge.
  {
    const auto sys = net.as_energy_system();
    std::vector<double> x0(n, 0.0);
    x0[0] = input[0], x0[1] = input[1];
    const auto m = minimise_energy(sys, k, x0, nullptr, 0, {0, 1});
    const auto F = net.free_state(input);
    double d = 0;
    for (std::size_t v = 0; v < n; v++) d = std::max(d, std::fabs(m.x[v] - F.potential[v]));
    s.check("free state: Kirchhoff's solution is the energy's minimum", d, 1e-11, "V");
    OutputCost cost{{8, 9}, target, {}};
    const auto mn = minimise_energy(sys, k, F.potential, &cost, -0.05, {0, 1});
    const auto N = net.nudged_state(input, target, -0.05);
    d = 0;
    for (std::size_t v = 0; v < n; v++) d = std::max(d, std::fabs(mn.x[v] - N.potential[v]));
    s.check("nudged at −β: the direct solve is the minimum of E − βC", d, 1e-11, "V");
  }

  // The adjoint gradient against finite differences.
  const auto g = net.cost_gradient(input, target);
  {
    std::vector<double> fd(k.size());
    for (std::size_t e = 0; e < k.size(); e++) {
      auto kp = k, km = k;
      const double h = 1e-6 * k[e];
      kp[e] += h, km[e] -= h;
      ResistorLearningNetwork a = net, b = net;
      a.set_conductances(kp), b.set_conductances(km);
      fd[e] = (a.cost(input, target) - b.cost(input, target)) / (2 * h);
    }
    s.check("adjoint: dC/dk = −Δu Δv against central differences", max_rel(g, fd), 1e-6);
  }

  // Equilibrium propagation, one-sided and symmetric.
  {
    const double e1 = max_rel(net.equilibrium_contrast(input, target, 1e-3), g), e2 = max_rel(net.equilibrium_contrast(input, target, 5e-4), g);
    s.check("equilibrium propagation: one-sided error at β = 1e−3", e1, 1e-2);
    s.check("equilibrium propagation: the one-sided error is O(β)", calx::verification::order(e1, e2) - 1.0, 0.1);
    const double s1 = max_rel(net.equilibrium_contrast(input, target, 1e-2, true), g), s2 = max_rel(net.equilibrium_contrast(input, target, 5e-3, true), g);
    s.check("equilibrium propagation: the symmetric error is O(β²)", calx::verification::order(s1, s2) - 2.0, 0.1);
  }

  // Coupled learning as equilibrium propagation on C_H.
  {
    const auto H = net.output_conductance();
    const double eta = 0.2, beta = eta / (1 - eta);
    // The nudged state of C_H by the general minimiser.
    const auto base = net.as_energy_system();
    EnergySystem withH = base;
    const std::vector<std::size_t> out{8, 9};
    withH.energy = [&](const std::vector<double>& x, const std::vector<double>& th) {
      double c = 0;
      for (std::size_t i = 0; i < 2; i++)
        for (std::size_t j = 0; j < 2; j++) c += 0.5 * (x[out[i]] - target[i]) * H(i, j) * (x[out[j]] - target[j]);
      return base.energy(x, th) + beta * c;
    };
    withH.gradient = [&](const std::vector<double>& x, const std::vector<double>& th) {
      auto gg = base.gradient(x, th);
      for (std::size_t i = 0; i < 2; i++)
        for (std::size_t j = 0; j < 2; j++) gg[out[i]] += beta * H(i, j) * (x[out[j]] - target[j]);
      return gg;
    };
    withH.hessian = [&](const std::vector<double>& x, const std::vector<double>& th) {
      auto hh = base.hessian(x, th);
      for (std::size_t i = 0; i < 2; i++)
        for (std::size_t j = 0; j < 2; j++) hh(out[i], out[j]) += beta * H(i, j);
      return hh;
    };
    const auto F = net.free_state(input);
    const auto nudged = minimise_energy(withH, k, F.potential, nullptr, 0, {0, 1});
    const auto C = net.clamped_state(input, target, eta);
    double d = 0;
    for (std::size_t v = 0; v < n; v++) d = std::max(d, std::fabs(nudged.x[v] - C.potential[v]));
    s.check("coupled learning: the clamped state at η is the nudged state of C_H at β = η/(1 − η)", d, 1e-10, "V");
    // ∇C_H with H fixed: the adjoint with the injection H (v − y).
    std::vector<double> inj(n, 0.0);
    for (std::size_t i = 0; i < 2; i++)
      for (std::size_t j = 0; j < 2; j++) inj[out[i]] += H(i, j) * (F.potential[out[j]] - target[j]);
    std::vector<std::pair<std::size_t, double>> grounded{{0, 0.0}, {1, 0.0}};
    const auto U = solve_kirchhoff(net.network(), grounded, inj);
    std::vector<double> gH(k.size());
    for (std::size_t e = 0; e < k.size(); e++) gH[e] = -(U.potential[edges[e].first] - U.potential[edges[e].second]) * F.drop[e];
    const double c1 = max_rel(net.coupled_contrast(input, target, 1e-3), gH), c2 = max_rel(net.coupled_contrast(input, target, 5e-4), gH);
    s.check("coupled learning: the contrast tends to ∇C_H (H fixed) at order 1", calx::verification::order(c1, c2) - 1.0, 0.1);
  }

  // One output: proportional to the plain gradient, and a step lowers the cost.
  {
    ResistorLearningNetwork one(n, edges, {0, 1}, {9});
    one.set_conductances(k);
    const std::vector<double> y{0.2};
    const auto H = one.output_conductance();
    const auto gc = one.coupled_contrast(input, y, 1e-4), gp = one.cost_gradient(input, y);
    double lo = 1e300, hi = -1e300;
    for (std::size_t e = 0; e < k.size(); e++)
      if (std::fabs(gp[e]) > 1e-3 * std::fabs(*std::max_element(gp.begin(), gp.end(), [](double a, double b) { return std::fabs(a) < std::fabs(b); })))
        lo = std::min(lo, gc[e] / gp[e]), hi = std::max(hi, gc[e] / gp[e]);
    s.check("one output: coupled learning's contrast = H × the plain gradient (spread of the ratio)", (hi - lo) / H(0, 0), 1e-3);
    s.check("one output: the ratio is the output's conductance H", 0.5 * (hi + lo) / H(0, 0) - 1.0, 1e-3);
    auto kk = k;
    for (std::size_t e = 0; e < k.size(); e++) kk[e] -= 0.05 * gc[e];
    ResistorLearningNetwork stepped = one;
    stepped.set_conductances(kk);
    s.require("one output: a step against the contrast lowers the cost", stepped.cost(input, y) < one.cost(input, y));
  }

  // Cubic resistors.
  {
    const double c = 0.8;
    EnergySystem sys;
    sys.coordinates = n, sys.parameters = edges.size();
    sys.energy = [&](const std::vector<double>& x, const std::vector<double>& th) {
      double e = 0;
      for (std::size_t j = 0; j < edges.size(); j++) {
        const double d = x[edges[j].first] - x[edges[j].second];
        e += th[j] * (0.5 * d * d + 0.25 * c * d * d * d * d);
      }
      return e;
    };
    sys.gradient = [&](const std::vector<double>& x, const std::vector<double>& th) {
      std::vector<double> gg(n, 0.0);
      for (std::size_t j = 0; j < edges.size(); j++) {
        const double d = x[edges[j].first] - x[edges[j].second], i = th[j] * (d + c * d * d * d);
        gg[edges[j].first] += i, gg[edges[j].second] -= i;
      }
      return gg;
    };
    sys.hessian = [&](const std::vector<double>& x, const std::vector<double>& th) {
      calx::linalg::Matrix hh(n);
      for (std::size_t j = 0; j < edges.size(); j++) {
        const auto [a, b] = edges[j];
        const double d = x[a] - x[b], w = th[j] * (1 + 3 * c * d * d);
        hh(a, a) += w, hh(b, b) += w, hh(a, b) -= w, hh(b, a) -= w;
      }
      return hh;
    };
    sys.parameter_gradient = [&](const std::vector<double>& x, const std::vector<double>&) {
      std::vector<double> gg(edges.size());
      for (std::size_t j = 0; j < edges.size(); j++) {
        const double d = x[edges[j].first] - x[edges[j].second];
        gg[j] = 0.5 * d * d + 0.25 * c * d * d * d * d;
      }
      return gg;
    };
    OutputCost cost{{8, 9}, target, {}};
    std::vector<double> x0(n, 0.0);
    x0[0] = input[0], x0[1] = input[1];
    auto free_of = [&](const std::vector<double>& th) { return minimise_energy(sys, th, x0, nullptr, 0, {0, 1}, 1e-13); };
    // EP needs the inputs held: wrap the system so that the input coordinates do not move.
    EnergySystem held = sys;
    held.hessian = [&](const std::vector<double>& x, const std::vector<double>& th) {
      auto hh = sys.hessian(x, th);
      for (std::size_t v : {0u, 1u}) {
        for (std::size_t j = 0; j < n; j++) hh(v, j) = hh(j, v) = 0;
        hh(v, v) = 1;
      }
      return hh;
    };
    held.gradient = [&](const std::vector<double>& x, const std::vector<double>& th) {
      auto gg = sys.gradient(x, th);
      gg[0] = gg[1] = 0;
      return gg;
    };
    const auto F = free_of(k);
    const auto ep = equilibrium_propagation(held, k, F.x, cost, 1e-3, true, 1e-13);
    std::vector<double> fd(k.size());
    for (std::size_t e = 0; e < k.size(); e++) {
      auto kp = k, km = k;
      const double h = 1e-5 * k[e];
      kp[e] += h, km[e] -= h;
      fd[e] = (cost.value(free_of(kp).x) - cost.value(free_of(km).x)) / (2 * h);
    }
    s.check("cubic resistors: equilibrium propagation (symmetric) against differences of C(x_F(k))", max_rel(ep, fd), 1e-5);
  }
  return s.done();
}

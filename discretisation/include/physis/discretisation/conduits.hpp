// Networks of conduits with monotone laws: Kirchhoff's current law at the nodes, an increasing law of loss along each edge, solved
// by Newton's method as the global gradient algorithm (decision 0029).
//
// A network is a graph whose edge e = (a, b) carries a flow Q_e (positive from a to b) and loses potential along it by a law
// h_e(Q_e), increasing in Q_e: a pipe's friction (h = r |Q|^{n−1} Q, Hazen–Williams' n = 1.852, Darcy–Weisbach's n = 2), a resistor
// (h = Q/g), a pump (h = −(h₀ − r Q^n), a gain), a valve. At some vertices the potential is fixed (reservoirs, the terminals); at
// the others the flows balance the withdrawal d_v:
//
//   φ_a − φ_b = h_e(Q_e)  on every edge,      Σ_{e into v} Q_e − Σ_{e out of v} Q_e = d_v  at every free vertex.
//
// With A₁₂ the incidence of edges on free vertices (−1 at a, +1 at b) and A₁₀ on fixed ones, these are h(Q) + A₁₂ φ + A₁₀ φ₀ = 0 and
// A₁₂ᵀ Q = d. Newton's method on them, eliminating Q, is Todini and Pilati's global gradient algorithm (1988, in Computer
// Applications in Water Supply 1: 1–20; Todini and Rossman 2013, J. Hydraul. Eng. 139: 511–526), the method of EPANET:
//
//   (A₂₁ D⁻¹ A₁₂) φ' = A₂₁ Q − A₂₁ D⁻¹ (h(Q) + A₁₀ φ₀) − d,     Q' = Q − D⁻¹ (h(Q) + A₁₂ φ' + A₁₀ φ₀),
//
// D = diag h′(Q), floored at a small slope where the law is flat (h′(0) = 0 for a power law). The matrix A₂₁ D⁻¹ A₁₂ is a weighted
// graph Laplacian, positive definite when every component of the free vertices touches a fixed one (refused otherwise, as in
// kirchhoff.hpp); continuity holds exactly after every iteration, and the energy residual falls quadratically near the solution.
// A step that would raise the energy residual is halved until it does not (a safeguard Todini's method rarely needs).
//
// The solution is unique, and is the minimum of the content Σ_e ∫₀^{Q_e} h_e − Σ_{fixed} φ₀ × (net outflow) over the flows that
// satisfy continuity (Maxwell's principle for monotone networks; Collins et al. 1978, J. Hydraul. Div. 104: 1093–1106): the checks
// hold it there. Linear laws reproduce kirchhoff.hpp. Small networks are solved densely, larger ones by conjugate gradients.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/linalg/conjugate_gradient.hpp>
#include <calx/linalg/dense.hpp>
#include <calx/linalg/sparse.hpp>

namespace physis::discretisation {

// A law of loss: h(Q) and h′(Q), h increasing.
using LossLaw = std::function<std::pair<double, double>(double)>;

inline LossLaw power_law(double r, double n) {
  if (!(r >= 0) || !(n >= 1)) throw std::invalid_argument("physis::discretisation::power_law: r ≥ 0 and n ≥ 1");
  return [r, n](double q) {
    const double a = std::fabs(q);
    return std::pair{r * std::pow(a, n - 1) * q, r * n * std::pow(a, n - 1)};
  };
}
inline LossLaw linear_law(double conductance) {
  if (!(conductance > 0)) throw std::invalid_argument("physis::discretisation::linear_law: a conductance > 0");
  return [g = conductance](double q) { return std::pair{q / g, 1 / g}; };
}
// A source of potential: a gain h₀ − r |Q|^{n−1} Q, written as the loss −h₀ + r |Q|^{n−1} Q (a pump's curve).
inline LossLaw gain_law(double h0, double r, double n) {
  const auto p = power_law(r, n);
  return [h0, p](double q) {
    auto [h, s] = p(q);
    return std::pair{h - h0, s};
  };
}
// Several laws along one edge, in series: their losses add.
inline LossLaw in_series(std::vector<LossLaw> laws) {
  return [laws = std::move(laws)](double q) {
    double h = 0, s = 0;
    for (const auto& l : laws) {
      auto [hi, si] = l(q);
      h += hi, s += si;
    }
    return std::pair{h, s};
  };
}

struct Conduit {
  std::size_t a = 0, b = 0;
  LossLaw law;
};

struct ConduitNetwork {
  std::size_t vertices = 0;
  std::vector<Conduit> edges;
  std::size_t add(std::size_t a, std::size_t b, LossLaw law) {
    edges.push_back({a, b, std::move(law)});
    return edges.size() - 1;
  }
};

struct ConduitOptions {
  double tolerance = 1e-10;   // on the largest energy residual |h(Q) − Δφ|, in units of potential
  int max_iterations = 200;
  double min_slope = 1e-9;    // the floor of h′ in D
  std::vector<double> initial_flow;
};

struct ConduitSolution {
  std::vector<double> potential, flow;
  int iterations = 0;
  double residual = 0;        // max |h_e(Q_e) − (φ_a − φ_b)|
  double balance = 0;         // max |continuity| at free vertices
  bool converged = false;
};

namespace conduits_detail {

inline std::vector<double> solve_laplacian(std::size_t m, const std::vector<double>& diag, const std::vector<std::uint32_t>& rows,
                                           const std::vector<std::uint32_t>& cols, const std::vector<double>& values, const std::vector<double>& rhs) {
  if (m <= 256) {
    calx::linalg::Matrix A(m), b(m);
    for (std::size_t i = 0; i < m; i++) A(i, i) = diag[i], b(i, 0) = rhs[i];
    for (std::size_t k = 0; k < rows.size(); k++) A(rows[k], cols[k]) += values[k];
    const auto X = calx::linalg::solve(A, b);
    std::vector<double> x(m);
    for (std::size_t i = 0; i < m; i++) x[i] = X(i, 0);
    return x;
  }
  std::vector<std::uint32_t> r = rows, c = cols;
  std::vector<double> v = values;
  for (std::size_t i = 0; i < m; i++) r.push_back(static_cast<std::uint32_t>(i)), c.push_back(static_cast<std::uint32_t>(i)), v.push_back(diag[i]);
  std::vector<std::uint64_t> order;
  const auto A = calx::linalg::compress<std::uint32_t>(m, m, r, c, &order);
  std::vector<double> a(v.size());
  for (std::size_t k = 0; k < a.size(); k++) a[k] = v[order[k]];
  const auto s = calx::linalg::conjugate_gradient(A, std::span<const double>(a), std::span<const double>(rhs), 1e-14);
  if (!s.converged) throw std::runtime_error("physis::discretisation::solve_conduits: conjugate gradients did not converge");
  return s.x;
}

}  // namespace conduits_detail

// fixed: (vertex, potential); withdrawal: d_v at each vertex (ignored at fixed ones), or empty.
inline ConduitSolution solve_conduits(const ConduitNetwork& net, const std::vector<std::pair<std::size_t, double>>& fixed, const std::vector<double>& withdrawal = {},
                                      const ConduitOptions& o = {}) {
  const std::size_t n = net.vertices, E = net.edges.size();
  if (!withdrawal.empty() && withdrawal.size() != n) throw std::invalid_argument("physis::discretisation::solve_conduits: one withdrawal per vertex");
  std::vector<char> is_fixed(n, 0);
  ConduitSolution out;
  out.potential.assign(n, 0.0);
  for (const auto& [v, phi] : fixed) {
    if (v >= n) throw std::out_of_range("physis::discretisation::solve_conduits: a fixed vertex out of range");
    is_fixed[v] = 1, out.potential[v] = phi;
  }
  for (const auto& e : net.edges)
    if (e.a >= n || e.b >= n || e.a == e.b || !e.law) throw std::invalid_argument("physis::discretisation::solve_conduits: edges between two vertices, each with a law");
  std::vector<std::size_t> index(n, n);
  std::size_t m = 0;
  for (std::size_t v = 0; v < n; v++)
    if (!is_fixed[v]) index[v] = m++;
  {
    std::vector<std::vector<std::size_t>> adj(n);
    for (const auto& e : net.edges) adj[e.a].push_back(e.b), adj[e.b].push_back(e.a);
    std::vector<char> seen(is_fixed);
    std::vector<std::size_t> stack;
    for (std::size_t v = 0; v < n; v++)
      if (is_fixed[v]) stack.push_back(v);
    while (!stack.empty()) {
      const std::size_t v = stack.back();
      stack.pop_back();
      for (std::size_t w : adj[v])
        if (!seen[w]) seen[w] = 1, stack.push_back(w);
    }
    for (std::size_t v = 0; v < n; v++)
      if (!seen[v]) throw std::invalid_argument("physis::discretisation::solve_conduits: a part of the network touches no fixed potential, so its potentials are undetermined");
  }
  std::vector<double> d(n, 0.0);
  if (!withdrawal.empty()) d = withdrawal;
  std::vector<double> Q = o.initial_flow.size() == E ? o.initial_flow : std::vector<double>(E, 1e-3);
  auto energy_residual = [&](const std::vector<double>& q, const std::vector<double>& phi) {
    double worst = 0;
    for (std::size_t k = 0; k < E; k++) worst = std::max(worst, std::fabs(net.edges[k].law(q[k]).first - (phi[net.edges[k].a] - phi[net.edges[k].b])));
    return worst;
  };
  for (out.iterations = 0; out.iterations < o.max_iterations; out.iterations++) {
    // D, and the terms of the reduced system.
    std::vector<double> h(E), Dinv(E);
    for (std::size_t k = 0; k < E; k++) {
      auto [hk, sk] = net.edges[k].law(Q[k]);
      h[k] = hk, Dinv[k] = 1 / std::max(sk, o.min_slope);
    }
    // y_k = h(Q_k) + A₁₀ φ₀ part: the fixed ends' potentials enter as −φ_a (at a) and +φ_b (at b) in A φ.
    std::vector<double> diag(m, 0.0), rhs(m, 0.0);
    std::vector<std::uint32_t> rows, cols;
    std::vector<double> values;
    for (std::size_t k = 0; k < E; k++) {
      const auto& e = net.edges[k];
      double y = h[k];  // h + A₁₀ φ₀: A(e, a) = −1, A(e, b) = +1
      if (is_fixed[e.a]) y -= out.potential[e.a];
      if (is_fixed[e.b]) y += out.potential[e.b];
      const double w = Dinv[k];
      // A₂₁ = A₁₂ᵀ: row v of A₂₁ x = Σ_e A(e, v) x_e. rhs = A₂₁ Q − A₂₁ D⁻¹ y − d.
      if (!is_fixed[e.a]) rhs[index[e.a]] += -(Q[k] - w * y), diag[index[e.a]] += w;
      if (!is_fixed[e.b]) rhs[index[e.b]] += (Q[k] - w * y), diag[index[e.b]] += w;
      if (!is_fixed[e.a] && !is_fixed[e.b]) {
        rows.push_back(static_cast<std::uint32_t>(index[e.a])), cols.push_back(static_cast<std::uint32_t>(index[e.b])), values.push_back(-w);
        rows.push_back(static_cast<std::uint32_t>(index[e.b])), cols.push_back(static_cast<std::uint32_t>(index[e.a])), values.push_back(-w);
      }
    }
    for (std::size_t v = 0; v < n; v++)
      if (!is_fixed[v]) rhs[index[v]] -= d[v];
    const auto x = m ? conduits_detail::solve_laplacian(m, diag, rows, cols, values, rhs) : std::vector<double>{};
    std::vector<double> phi = out.potential;
    for (std::size_t v = 0; v < n; v++)
      if (!is_fixed[v]) phi[v] = x[index[v]];
    std::vector<double> Qn(E);
    for (std::size_t k = 0; k < E; k++) {
      const auto& e = net.edges[k];
      const double Aphi = -phi[e.a] + phi[e.b];  // A₁₂ φ' + A₁₀ φ₀ together
      Qn[k] = Q[k] - Dinv[k] * (h[k] + Aphi);
    }
    // Halve the step while the energy residual rises (continuity holds along the whole segment, being linear).
    const double before = out.iterations ? energy_residual(Q, out.potential) : INFINITY;
    double r = energy_residual(Qn, phi);
    for (int halve = 0; halve < 30 && r > before && r > o.tolerance; halve++) {
      for (std::size_t k = 0; k < E; k++) Qn[k] = 0.5 * (Qn[k] + Q[k]);
      // The potentials consistent with the halved flows are found at the next iteration; keep phi for the residual's sake.
      r = energy_residual(Qn, phi);
    }
    Q = std::move(Qn);
    out.potential = phi;
    if (r < o.tolerance) {
      out.converged = true;
      out.iterations++;
      break;
    }
  }
  out.flow = Q;
  out.residual = energy_residual(Q, out.potential);
  std::vector<double> net_in(n, 0.0);
  for (std::size_t k = 0; k < E; k++) net_in[net.edges[k].a] -= Q[k], net_in[net.edges[k].b] += Q[k];
  for (std::size_t v = 0; v < n; v++)
    if (!is_fixed[v]) out.balance = std::max(out.balance, std::fabs(net_in[v] - d[v]));
  return out;
}

}  // namespace physis::discretisation

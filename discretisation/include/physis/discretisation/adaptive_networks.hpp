// Flow networks whose conductances adapt to the flow they carry: Physarum's tubes, the veins of leaves and animals,
// channels scoured by what runs through them (proposed with the learning networks and the living substrates of the
// physical-computing domain).
//
// A network is a connected graph G = (V, E) whose edge e = (a, b) has a length L_e > 0 and a conductivity D_e ≥ 0, so
// that its conductance is D_e / L_e (for a Poiseuille tube of radius r in a fluid of viscosity η, D = π r⁴ / 8η). Loads
// are injection vectors I with Σ_v I_v = 0 (sources positive, sinks negative). Under a load the flow is Kirchhoff's
// (kirchhoff.hpp): L(D) p = I, Q_e = (D_e / L_e)(p_a − p_b). The conductivities adapt to the flow,
//
//   dD_e/dt = f(q_e) − γ D_e,      q_e = |Q_e|, or with several loads k of weights w_k, q_e = (Σ_k w_k Q_{e,k}²)^{1/2},
//
// with f increasing and f(0) = 0 (Tero, Kobayashi and Nakagaki 2007, J. Theor. Biol. 244, 553–564; with loads drawn in
// turn from several food sources, Tero et al. 2010, Science 327, 439–442; the mean square over loads is Hu and Cai's,
// 2013, Phys. Rev. Lett. 111, 138701). The responses written here are the power law f(q) = a q^μ and the saturating
// law f(q) = a (q/q₀)^μ / (1 + (q/q₀)^μ), and any increasing f a caller gives with its inverse.
//
// Results, each held by the checks:
//
// 1. A Lyapunov function. With P(D) = Σ_k w_k Σ_e L_e Q_{e,k}² / D_e the (weighted) dissipation, Thomson's principle gives
//    the envelope derivative ∂P/∂D_e = −L_e q_e² / D_e². Let Ψ be any function with Ψ′(D) = (f⁻¹(γD))² / D². Then
//      V(D) = P(D) + Σ_e L_e Ψ(D_e),   dV/dt = Σ_e L_e (Ψ′(D_e) − q_e²/D_e²)(f(q_e) − γ D_e) ≤ 0,
//    since both factors have the sign of γD_e − f(q_e) (f⁻¹ is increasing). The rest points are the critical points of V.
//    For the power law Ψ′(D) = (γ/a)^{2/μ} D^{2/μ−2}: V is dissipation plus a cost Σ L D^{2/μ−1}, Hu and Cai's cost with
//    their exponent 2/μ − 1 (derivation here; the cost functional is theirs). For μ < 1 the cost is convex and V has one
//    minimum, with loops; for μ > 1 the cost is concave, its local minima are loopless (trees), and which tree is reached
//    depends on where the flow starts (Banavar, Colaiori, Flammini, Maritan and Rinaldo 2000, Phys. Rev. Lett. 84, 4745,
//    and Bohn and Magnasco 2007, Phys. Rev. Lett. 98, 088702, for the concavity argument). At μ = 4/3, with D ∝ r⁴,
//    the cost is Σ L r², the tubes' volume, and V is Murray's functional (1926): at rest D = q^{4/3}, so r³ ∝ q and
//    Kirchhoff's law at a junction is Murray's cube law Σ r³_in = Σ r³_out.
// 2. Shortest paths. For the power law with μ = 1, a = γ = 1, one source s and one sink t with I_s = 1, and a unique
//    shortest s–t path P*, every positive start converges to D_e = 1 on P* and 0 elsewhere, so that p_s − p_t tends to
//    the length of P* (Bonifaci, Mehlhorn and Varma 2012, J. Theor. Biol. 309, 121–133; Miyaji and Ohnishi 2008 for
//    planar graphs). The checks hold it to morphe's Dijkstra on random graphs.
//
// Numerics. The flows are solved at every evaluation with one vertex grounded (any; the flows do not depend on which):
// up to 600 vertices by one dense LU factorisation with partial pivoting shared by all the loads, above that by
// kirchhoff.hpp's conjugate gradients load by load. A conductivity is never below a declared floor D_min > 0 (default 1e−14), so that the Laplacian stays
// regular: a tube at the floor is a residue, not a cut, and the floor's effect on the flows is of order D_min / D. An
// edge may be held at a value (a cut is an edge held at the floor). The time integrator is the classical fourth-order
// Runge–Kutta method with a fixed step, the conductivities clipped at the floor after each step; its error is O(h⁴) on
// smooth stretches. Ψ is closed-form for the power law (μ < 2 from 0; μ ≥ 2 from D = 1) and otherwise integrated by
// calx's Gauss–Kronrod rule in log D from a reference conductivity.
//
// Limits: quasi-static flow (no inertia, no storage at the vertices; Physarum's peristaltic oscillation enters only
// through its mean square); f depends only on the edge's own flux; no growth of new edges (a caller adds them). The
// statements under 1 for μ > 1 concern rest points and their stability, not the time to reach them, which can be long
// where paths nearly tie. Checks: tests/check_adaptive_networks.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <physis/discretisation/kirchhoff.hpp>

namespace physis::discretisation {

// An increasing response f with f(0) = 0, its inverse on [0, sup f), and its supremum (+inf when unbounded).
struct AdaptationResponse {
  std::string name;
  std::function<double(double)> f, inverse;
  double supremum = std::numeric_limits<double>::infinity();
  // For the power law, its exponent and gain (μ > 0); 0 for other forms, whose Ψ is integrated numerically.
  double power_exponent = 0, power_gain = 0;
};

// f(q) = a q^μ.
inline AdaptationResponse power_response(double mu, double gain = 1) {
  if (!(mu > 0) || !(gain > 0)) throw std::invalid_argument("physis::discretisation::power_response: μ > 0 and a gain > 0");
  AdaptationResponse r;
  r.name = "power law a q^mu";
  r.f = [mu, gain](double q) { return gain * std::pow(q, mu); };
  r.inverse = [mu, gain](double y) { return std::pow(y / gain, 1 / mu); };
  r.power_exponent = mu, r.power_gain = gain;
  return r;
}

// f(q) = a (q/q₀)^μ / (1 + (q/q₀)^μ): Tero, Kobayashi and Nakagaki's saturating form (a = q₀ = 1 in their paper).
inline AdaptationResponse saturating_response(double mu, double scale = 1, double gain = 1) {
  if (!(mu > 0) || !(scale > 0) || !(gain > 0)) throw std::invalid_argument("physis::discretisation::saturating_response: μ, q₀ and the gain positive");
  AdaptationResponse r;
  r.name = "saturating a (q/q0)^mu / (1 + (q/q0)^mu)";
  r.f = [mu, scale, gain](double q) {
    const double x = std::pow(q / scale, mu);
    return gain * x / (1 + x);
  };
  r.inverse = [mu, scale, gain](double y) {
    if (!(y < gain)) return std::numeric_limits<double>::infinity();
    return scale * std::pow(y / (gain - y), 1 / mu);
  };
  r.supremum = gain;
  return r;
}

struct AdaptiveEdge {
  std::size_t a = 0, b = 0;
  double length = 1;
};

// A load: one injection per vertex, summing to zero, with its weight in the mean square.
struct NetworkLoad {
  std::vector<double> injection;
  double weight = 1;
};

struct AdaptiveFlows {
  std::vector<std::vector<double>> flow;       // [load][edge], positive from a to b
  std::vector<std::vector<double>> potential;  // [load][vertex]
  std::vector<double> magnitude;               // q_e: |Q_e| for one load, the weighted root mean square for several
  double dissipation = 0;                      // P = Σ_k w_k Σ_e L_e Q² / D
};

class AdaptiveNetwork {
 public:
  static constexpr std::size_t dense_limit = 600;  // vertices up to which the flows are solved densely
  AdaptiveNetwork(std::size_t vertices, std::vector<AdaptiveEdge> edges, AdaptationResponse response, double decay = 1)
      : n_(vertices), edges_(std::move(edges)), response_(std::move(response)), decay_(decay), D_(edges_.size(), 1.0), held_(edges_.size(), -1.0) {
    if (!(decay > 0)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: a positive decay rate γ");
    if (edges_.empty()) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: at least one edge");
    for (const auto& e : edges_)
      if (e.a >= n_ || e.b >= n_ || e.a == e.b || !(e.length > 0)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: edges between distinct vertices, with positive lengths");
    // Connected: every vertex reached from vertex 0.
    std::vector<std::vector<std::size_t>> adj(n_);
    for (const auto& e : edges_) adj[e.a].push_back(e.b), adj[e.b].push_back(e.a);
    std::vector<char> seen(n_, 0);
    std::vector<std::size_t> stack{0};
    seen[0] = 1;
    while (!stack.empty()) {
      const std::size_t v = stack.back();
      stack.pop_back();
      for (std::size_t w : adj[v])
        if (!seen[w]) seen[w] = 1, stack.push_back(w);
    }
    for (char c : seen)
      if (!c) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: a connected graph");
  }

  std::size_t vertices() const { return n_; }
  const std::vector<AdaptiveEdge>& edges() const { return edges_; }
  const AdaptationResponse& response() const { return response_; }
  double decay() const { return decay_; }
  double floor() const { return floor_; }
  void set_floor(double d) {
    if (!(d > 0)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: a positive floor");
    floor_ = d;
    for (double& x : D_) x = std::max(x, floor_);
  }

  // Loads.
  void set_load(std::vector<double> injection) { set_loads({NetworkLoad{std::move(injection), 1.0}}); }
  void set_loads(std::vector<NetworkLoad> loads) {
    if (loads.empty()) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: at least one load");
    for (const auto& l : loads) {
      if (l.injection.size() != n_ || !(l.weight > 0)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: one injection per vertex, a positive weight");
      double sum = 0, scale = 0;
      for (double x : l.injection) sum += x, scale += std::fabs(x);
      if (!(std::fabs(sum) <= 1e-12 * std::max(scale, 1.0))) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: injections summing to zero");
    }
    loads_ = std::move(loads);
  }
  // One source and one sink: I_s = +current, I_t = −current.
  void set_source_sink(std::size_t s, std::size_t t, double current = 1) {
    if (s >= n_ || t >= n_ || s == t) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: a source and a sink, distinct vertices");
    std::vector<double> I(n_, 0.0);
    I[s] = current, I[t] = -current;
    set_load(std::move(I));
  }
  const std::vector<NetworkLoad>& loads() const { return loads_; }

  // State.
  const std::vector<double>& conductivity() const { return D_; }
  void set_conductivity(std::vector<double> D) {
    if (D.size() != edges_.size()) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: one conductivity per edge");
    for (double& x : D) {
      if (!(x >= 0) || !std::isfinite(x)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork: finite, non-negative conductivities");
      x = std::max(x, floor_);
    }
    D_ = std::move(D);
    apply_holds(D_);
  }
  // Holds edge e at conductivity d (d < 0 releases it); a cut is cut(e), held at the floor.
  void hold(std::size_t e, double d) {
    if (e >= edges_.size()) throw std::out_of_range("physis::discretisation::AdaptiveNetwork: an edge out of range");
    held_[e] = d < 0 ? -1.0 : std::max(d, floor_);
    apply_holds(D_);
  }
  void cut(std::size_t e) { hold(e, floor_); }
  void release(std::size_t e) { hold(e, -1.0); }
  bool is_held(std::size_t e) const { return held_[e] >= 0; }

  // The flows at conductivities D.
  AdaptiveFlows flows(const std::vector<double>& D) const {
    if (loads_.empty()) throw std::logic_error("physis::discretisation::AdaptiveNetwork: no load set");
    std::vector<double> k(edges_.size());
    for (std::size_t e = 0; e < edges_.size(); e++) k[e] = std::max(D[e], floor_) / edges_[e].length;
    std::vector<std::vector<double>> potentials;
    if (n_ <= dense_limit) {
      // One factorisation for every load: the Laplacian with vertex 0 grounded, by LU with partial pivoting.
      const std::size_t m = n_ - 1;
      std::vector<double> A(m * m, 0.0);
      for (std::size_t e = 0; e < edges_.size(); e++) {
        const std::size_t a = edges_[e].a, b = edges_[e].b;
        if (a > 0) A[(a - 1) * m + (a - 1)] += k[e];
        if (b > 0) A[(b - 1) * m + (b - 1)] += k[e];
        if (a > 0 && b > 0) A[(a - 1) * m + (b - 1)] -= k[e], A[(b - 1) * m + (a - 1)] -= k[e];
      }
      std::vector<std::size_t> pivot(m);
      for (std::size_t c = 0; c < m; c++) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < m; r++)
          if (std::fabs(A[r * m + c]) > std::fabs(A[p * m + c])) p = r;
        pivot[c] = p;
        if (A[p * m + c] == 0) throw std::runtime_error("physis::discretisation::AdaptiveNetwork: a singular Laplacian");
        if (p != c)
          for (std::size_t j = 0; j < m; j++) std::swap(A[c * m + j], A[p * m + j]);
        for (std::size_t r = c + 1; r < m; r++) {
          const double f = A[r * m + c] / A[c * m + c];
          A[r * m + c] = f;
          if (f == 0) continue;
          for (std::size_t j = c + 1; j < m; j++) A[r * m + j] -= f * A[c * m + j];
        }
      }
      for (const auto& l : loads_) {
        std::vector<double> x(l.injection.begin() + 1, l.injection.end());
        for (std::size_t c = 0; c < m; c++) {
          std::swap(x[c], x[pivot[c]]);
          for (std::size_t r = c + 1; r < m; r++) x[r] -= A[r * m + c] * x[c];
        }
        for (std::size_t r = m; r-- > 0;) {
          for (std::size_t j = r + 1; j < m; j++) x[r] -= A[r * m + j] * x[j];
          x[r] /= A[r * m + r];
        }
        std::vector<double> phi(n_, 0.0);
        for (std::size_t v = 1; v < n_; v++) phi[v] = x[v - 1];
        potentials.push_back(std::move(phi));
      }
    } else {
      ConductanceNetwork net;
      net.vertices = n_;
      for (std::size_t e = 0; e < edges_.size(); e++) net.add(edges_[e].a, edges_[e].b, k[e]);
      for (const auto& l : loads_) potentials.push_back(solve_kirchhoff(net, {{0, 0.0}}, l.injection).potential);
    }
    AdaptiveFlows out;
    out.magnitude.assign(edges_.size(), 0.0);
    double wsum = 0;
    for (const auto& l : loads_) wsum += l.weight;
    for (std::size_t i = 0; i < loads_.size(); i++) {
      const auto& l = loads_[i];
      auto& phi = potentials[i];
      // Potentials reported with the vertex of the most negative injection (a sink) at zero.
      std::size_t g = 0;
      for (std::size_t v = 1; v < n_; v++)
        if (l.injection[v] < l.injection[g]) g = v;
      const double shift = phi[g];
      for (double& p : phi) p -= shift;
      std::vector<double> flow(edges_.size());
      const double w = l.weight / wsum;
      for (std::size_t e = 0; e < edges_.size(); e++) {
        flow[e] = k[e] * (phi[edges_[e].a] - phi[edges_[e].b]);
        out.magnitude[e] += w * flow[e] * flow[e];
        out.dissipation += w * edges_[e].length * flow[e] * flow[e] / std::max(D[e], floor_);
      }
      out.flow.push_back(std::move(flow));
      out.potential.push_back(std::move(phi));
    }
    for (double& q : out.magnitude) q = std::sqrt(q);
    return out;
  }
  AdaptiveFlows flows() const { return flows(D_); }

  // dD/dt at conductivities D (zero on held edges).
  std::vector<double> rate(const std::vector<double>& D) const {
    const auto F = flows(D);
    std::vector<double> r(edges_.size());
    for (std::size_t k = 0; k < edges_.size(); k++) r[k] = held_[k] >= 0 ? 0.0 : response_.f(F.magnitude[k]) - decay_ * D[k];
    return r;
  }

  // One Runge–Kutta step of length h, then the floor and the holds.
  void step(double h) {
    const std::size_t m = edges_.size();
    std::vector<double> y(m);
    const auto k1 = rate(D_);
    for (std::size_t i = 0; i < m; i++) y[i] = std::max(D_[i] + 0.5 * h * k1[i], floor_);
    const auto k2 = rate(y);
    for (std::size_t i = 0; i < m; i++) y[i] = std::max(D_[i] + 0.5 * h * k2[i], floor_);
    const auto k3 = rate(y);
    for (std::size_t i = 0; i < m; i++) y[i] = std::max(D_[i] + h * k3[i], floor_);
    const auto k4 = rate(y);
    for (std::size_t i = 0; i < m; i++) D_[i] = std::max(D_[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]), floor_);
    apply_holds(D_);
    time_ += h;
  }
  // One explicit Euler step, clipped at the floor (first order; kept to reproduce published runs that use it).
  void step_euler(double h) {
    const auto k1 = rate(D_);
    for (std::size_t i = 0; i < D_.size(); i++) D_[i] = std::max(D_[i] + h * k1[i], floor_);
    apply_holds(D_);
    time_ += h;
  }
  // Runs for `duration` in steps of at most h; observe(t, network) after each step if given.
  template <class Observer>
  void run(double duration, double h, Observer&& observe) {
    if (!(h > 0) || !(duration >= 0)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork::run: a positive step, a non-negative duration");
    const auto steps = static_cast<std::size_t>(std::ceil(duration / h - 1e-12));
    for (std::size_t i = 0; i < steps; i++) {
      step(duration / static_cast<double>(steps));
      observe(time_, *this);
    }
  }
  void run(double duration, double h) {
    run(duration, h, [](double, const AdaptiveNetwork&) {});
  }
  double time() const { return time_; }

  // The largest |dD/dt| over the free edges: how far from rest.
  double residual() const {
    double m = 0;
    for (double r : rate(D_)) m = std::max(m, std::fabs(r));
    return m;
  }

  // Ψ(D) with Ψ′(D) = (f⁻¹(γD))² / D², and the Lyapunov function V = P + Σ L_e Ψ(D_e) (meaningful while no edge is
  // held, γD < sup f and D > 0 on every edge).
  double psi(double D) const {
    if (!(D > 0)) throw std::invalid_argument("physis::discretisation::AdaptiveNetwork::psi: a positive conductivity");
    if (response_.power_exponent > 0) {
      const double mu = response_.power_exponent, c = std::pow(decay_ / response_.power_gain, 2 / mu), e = 2 / mu - 1;
      if (std::fabs(e) < 1e-14) return c * std::log(D);  // μ = 2: from D = 1
      return c * std::pow(D, e) / e;                     // from 0 when μ < 2, from +inf when μ > 2 (a constant shift)
    }
    if (!(decay_ * D < response_.supremum)) return std::numeric_limits<double>::infinity();
    // ∫_{ref}^{D} (f⁻¹(γs))² / s² ds = ∫ (f⁻¹(γ e^u))² e^{−u} du over u from ln ref to ln D.
    const double ref = std::isfinite(response_.supremum) ? 0.5 * response_.supremum / decay_ : 1.0;
    auto g = [&](double u) {
      const double s = std::exp(u), x = response_.inverse(decay_ * s);
      return x * x / s;
    };
    const auto est = calx::quadrature::integrate(g, std::log(ref), std::log(D), 1e-14, 1e-12, 4000);
    return est.value;
  }
  double lyapunov(const std::vector<double>& D) const {
    const auto F = flows(D);
    double v = F.dissipation;
    for (std::size_t k = 0; k < edges_.size(); k++) v += edges_[k].length * psi(std::max(D[k], floor_));
    return v;
  }
  double lyapunov() const { return lyapunov(D_); }

  // The material: Σ L_e D_e; for Poiseuille tubes with the cost of their volume, Σ L √D is the volume up to a factor.
  double material() const {
    double m = 0;
    for (std::size_t k = 0; k < edges_.size(); k++) m += edges_[k].length * D_[k];
    return m;
  }
  // The edges whose conductivity exceeds `fraction` of the largest.
  std::vector<std::size_t> active_edges(double fraction = 1e-3) const {
    const double top = *std::max_element(D_.begin(), D_.end());
    std::vector<std::size_t> out;
    for (std::size_t k = 0; k < D_.size(); k++)
      if (D_[k] > fraction * top) out.push_back(k);
    return out;
  }
  // The number of independent cycles of the subgraph of the given edges: |E′| − |V′| + components (its first Betti
  // number); 0 exactly when it is a forest.
  std::size_t cycle_rank(const std::vector<std::size_t>& edge_set) const {
    std::vector<std::size_t> parent(n_);
    for (std::size_t v = 0; v < n_; v++) parent[v] = v;
    auto find = [&](std::size_t v) {
      while (parent[v] != v) v = parent[v] = parent[parent[v]];
      return v;
    };
    std::size_t cycles = 0;
    for (std::size_t k : edge_set) {
      const std::size_t a = find(edges_[k].a), b = find(edges_[k].b);
      if (a == b)
        cycles++;
      else
        parent[a] = b;
    }
    return cycles;
  }

 private:
  void apply_holds(std::vector<double>& D) const {
    for (std::size_t k = 0; k < D.size(); k++)
      if (held_[k] >= 0) D[k] = held_[k];
  }

  std::size_t n_;
  std::vector<AdaptiveEdge> edges_;
  AdaptationResponse response_;
  double decay_;
  std::vector<double> D_;
  std::vector<double> held_;
  std::vector<NetworkLoad> loads_;
  double floor_ = 1e-14;
  double time_ = 0;
};

}  // namespace physis::discretisation

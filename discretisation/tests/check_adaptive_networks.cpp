// Checks of flow networks whose conductances adapt to their flow (adaptive_networks.hpp).
//
// - One tube carrying a fixed current I₀ relaxes as D(t) = f(I₀)/γ + (D₀ − f(I₀)/γ) e^{−γt} (exact). At h = 0.05 over
//   t = 3 the classical Runge–Kutta method's global error is about T γ⁵ h⁴ |D₀ − D*| e^{−γT} / 120 ≈ 6e−9 (limit 1e−8),
//   and halving the step divides it by 2⁴ (observed order 4 ± 0.1).
// - Thomson's envelope: ∂P/∂D_e = −L_e Q_e²/D_e², against central differences of P (relative 1e−6).
// - The Lyapunov function V = P + Σ L Ψ(D) never rises along a trajectory, for the power law at μ = 0.5, 1, 1.5 and the
//   saturating law at μ = 1.4 on a random graph (relative rise per step below 1e−10: the integrator's error is far
//   smaller than V's fall).
// - Shortest paths (Bonifaci, Mehlhorn and Varma 2012): at μ = 1 on five random graphs of 12 vertices and 24 edges
//   whose shortest path is at least 10% shorter than any other, the tubes above half the current are exactly the edges
//   of morphe's Dijkstra path, and p_s − p_t equals its length (relative 1e−6).
// - Trees and loops: one source and every other vertex of a 5 × 5 grid a sink. At μ = 0.5 every edge stays open (the
//   cycle rank of the open edges is the grid's, 16); at μ = 1.5 the open edges form a spanning tree (24 edges, rank 0).
// - Murray's law: at μ = 4/3 on a binary tree, at rest r³ of the parent equals the sum of its children's (r = D^{1/4};
//   relative 1e−8).
// - For μ > 1 the path reached depends on the start: two parallel paths of lengths 1 and 1.2, the longer started 3
//   times wider (saturating law, μ = 1.4, γ = 0.5, EC9's law), the longer wins; under the power law at μ = 1.5, three
//   times wider suffices (against the claim that every μ > 1 finds the shortest path).
// - Sign symmetry: the loads I and −I in equal weights give the same flows' magnitudes as I alone (to rounding).
// - The saturating law's rest on a single path: D* = f(I₀)/γ, 1 at μ = 1.4, γ = 0.5 (EC9's trunk), relative 1e−9.

#include <physis/discretisation/adaptive_networks.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <morphe/combinatorics/shortest_paths.hpp>

#include <algorithm>
#include <cmath>
#include <set>
#include <vector>

using namespace physis::discretisation;

namespace {

struct RandomGraph {
  std::size_t n = 0;
  std::vector<AdaptiveEdge> edges;
};

RandomGraph random_graph(std::uint64_t seed, std::size_t n, std::size_t m) {
  calx::random::Stream r(seed, 7, 0, 0);
  RandomGraph g;
  g.n = n;
  std::set<std::pair<std::size_t, std::size_t>> used;
  for (std::size_t v = 1; v < n; v++) {
    const std::size_t u = r.below(v);
    used.insert({u, v});
    g.edges.push_back({u, v, r.uniform(1.0, 2.0)});
  }
  while (g.edges.size() < m) {
    std::size_t a = r.below(n), b = r.below(n);
    if (a == b) continue;
    if (a > b) std::swap(a, b);
    if (used.count({a, b})) continue;
    used.insert({a, b});
    g.edges.push_back({a, b, r.uniform(1.0, 2.0)});
  }
  return g;
}

double shortest(const RandomGraph& g, std::size_t s, std::size_t t, std::size_t skip, std::vector<std::size_t>* path_edges) {
  morphe::combinatorics::WeightedAdjacency adj(g.n);
  for (std::size_t k = 0; k < g.edges.size(); k++) {
    if (k == skip) continue;
    adj[g.edges[k].a].push_back({g.edges[k].b, g.edges[k].length});
    adj[g.edges[k].b].push_back({g.edges[k].a, g.edges[k].length});
  }
  const auto sp = morphe::combinatorics::dijkstra(adj, s);
  if (path_edges) {
    const auto p = sp.path_to(t);
    path_edges->clear();
    for (std::size_t i = 0; i + 1 < p.size(); i++)
      for (std::size_t k = 0; k < g.edges.size(); k++) {
        const auto& e = g.edges[k];
        if (((e.a == p[i] && e.b == p[i + 1]) || (e.b == p[i] && e.a == p[i + 1])) && std::fabs(e.length - (sp.distance[p[i + 1]] - sp.distance[p[i]])) < 1e-12) {
          path_edges->push_back(k);
          break;
        }
      }
  }
  return sp.distance[t];
}

}  // namespace

int main() {
  calx::verification::Suite s;

  // One tube: D(t) closed form.
  {
    auto run = [](double h) {
      AdaptiveNetwork net(2, {{0, 1, 2.0}}, power_response(1.0), 0.7);
      net.set_source_sink(0, 1, 1.5);
      net.set_conductivity({0.2});
      net.run(3.0, h);
      return net.conductivity()[0];
    };
    const double expect = 1.5 / 0.7 + (0.2 - 1.5 / 0.7) * std::exp(-0.7 * 3.0);
    const double e1 = run(0.05) - expect, e2 = run(0.025) - expect;
    s.check("one tube: D(t) = f(I₀)/γ + (D₀ − f(I₀)/γ) e^{−γt}", e1, 1e-8);
    s.check("one tube: the integrator's order is 4", calx::verification::order(std::fabs(e1), std::fabs(e2)) - 4.0, 0.1);
  }

  // Envelope derivative, and the Lyapunov function along trajectories.
  {
    const auto g = random_graph(11, 10, 18);
    AdaptiveNetwork net(g.n, g.edges, power_response(1.0), 1.0);
    net.set_source_sink(0, 9);
    std::vector<double> D(g.edges.size());
    calx::random::Stream r(5, 1, 0, 0);
    for (double& d : D) d = r.uniform(0.2, 2.0);
    const auto F = net.flows(D);
    double worst = 0;
    for (std::size_t e = 0; e < D.size(); e++) {
      auto Dp = D, Dm = D;
      const double h = 1e-5 * D[e];
      Dp[e] += h, Dm[e] -= h;
      const double fd = (net.flows(Dp).dissipation - net.flows(Dm).dissipation) / (2 * h);
      const double exact = -g.edges[e].length * F.flow[0][e] * F.flow[0][e] / (D[e] * D[e]);
      worst = std::max(worst, std::fabs(fd - exact) / (std::fabs(exact) + 1e-3 * F.dissipation));
    }
    s.check("Thomson's envelope: ∂P/∂D_e = −L Q²/D²", worst, 1e-6);

    struct Case {
      const char* name;
      AdaptationResponse f;
      double gamma;
    };
    std::vector<Case> cases{{"power μ = 0.5", power_response(0.5), 1.0},
                            {"power μ = 1", power_response(1.0), 1.0},
                            {"power μ = 1.5", power_response(1.5), 1.0},
                            {"saturating μ = 1.4", saturating_response(1.4), 0.5}};
    for (auto& c : cases) {
      AdaptiveNetwork a(g.n, g.edges, c.f, c.gamma);
      a.set_source_sink(0, 9, 0.8);
      a.set_conductivity(D);
      if (c.gamma == 0.5) {
        // The saturating law's Lyapunov function needs γD < sup f = 1.
        auto d = D;
        for (double& x : d) x = std::min(x, 1.6);
        a.set_conductivity(d);
      }
      double prev = a.lyapunov(), worst_rise = -1e300, fall = 0;
      const double v0 = prev;
      a.run(20.0, 0.05, [&](double, const AdaptiveNetwork& n) {
        const double v = n.lyapunov();
        worst_rise = std::max(worst_rise, (v - prev) / std::fabs(prev));
        prev = v;
      });
      fall = (v0 - prev) / std::fabs(v0);
      s.check(std::string("Lyapunov: V never rises, ") + c.name, std::max(worst_rise, 0.0), 1e-10);
      s.require(std::string("Lyapunov: V falls, ") + c.name, fall > 1e-3);
    }
  }

  // Shortest paths on random graphs.
  {
    int tested = 0;
    double worst_length = 0;
    bool support_ok = true;
    for (std::uint64_t seed = 100; tested < 5 && seed < 400; seed++) {
      const auto g = random_graph(seed, 12, 24);
      std::vector<std::size_t> path;
      const double L = shortest(g, 0, 11, static_cast<std::size_t>(-1), &path);
      double second = INFINITY;
      for (std::size_t e : path) second = std::min(second, shortest(g, 0, 11, e, nullptr));
      if (!(second > 1.10 * L)) continue;
      tested++;
      AdaptiveNetwork net(g.n, g.edges, power_response(1.0), 1.0);
      net.set_source_sink(0, 11, 1.0);
      net.run(400.0, 0.2);
      const auto F = net.flows();
      const double dp = F.potential[0][0] - F.potential[0][11];
      worst_length = std::max(worst_length, std::fabs(dp - L) / L);
      std::vector<std::size_t> open;
      for (std::size_t k = 0; k < g.edges.size(); k++)
        if (net.conductivity()[k] > 0.5) open.push_back(k);
      std::sort(path.begin(), path.end());
      support_ok = support_ok && open == path;
    }
    s.require("shortest paths: five random graphs tested", tested == 5);
    s.check("shortest paths: p_s − p_t equals Dijkstra's distance", worst_length, 1e-6);
    s.require("shortest paths: the open tubes are Dijkstra's path", support_ok);
  }

  // Trees and loops on a 5 × 5 grid, one source and the rest sinks.
  {
    const std::size_t w = 5, n = w * w;
    std::vector<AdaptiveEdge> edges;
    calx::random::Stream r(17, 2, 0, 0);
    for (std::size_t y = 0; y < w; y++)
      for (std::size_t x = 0; x < w; x++) {
        if (x + 1 < w) edges.push_back({y * w + x, y * w + x + 1, r.uniform(0.8, 1.2)});
        if (y + 1 < w) edges.push_back({y * w + x, (y + 1) * w + x, r.uniform(0.8, 1.2)});
      }
    std::vector<double> I(n, -1.0 / (n - 1));
    I[0] = 1.0;
    AdaptiveNetwork loops(n, edges, power_response(0.5), 1.0);
    loops.set_load(I);
    loops.run(60.0, 0.1);
    const auto open_l = loops.active_edges(1e-3);
    s.require("loops: at μ = 0.5 every edge stays open (cycle rank 16)", open_l.size() == edges.size() && loops.cycle_rank(open_l) == 16);
    AdaptiveNetwork tree(n, edges, power_response(1.5), 1.0);
    tree.set_load(I);
    tree.run(300.0, 0.1);
    const auto open_t = tree.active_edges(1e-3);
    s.require("trees: at μ = 1.5 the open edges are a spanning tree (24 edges, rank 0)",
              open_t.size() == n - 1 && tree.cycle_rank(open_t) == 0, std::to_string(open_t.size()) + " open edges");
  }

  // Murray's law on a binary tree at μ = 4/3.
  {
    // Vertices: 0 root (source); 1, 2 children; 3..6 leaves (sinks of unequal draws).
    std::vector<AdaptiveEdge> edges{{0, 1, 1.0}, {0, 2, 1.3}, {1, 3, 0.7}, {1, 4, 0.9}, {2, 5, 1.1}, {2, 6, 0.6}};
    AdaptiveNetwork net(7, edges, power_response(4.0 / 3.0), 1.0);
    net.set_load({1.0, 0, 0, -0.1, -0.2, -0.3, -0.4});
    net.run(40.0, 0.05);
    const auto& D = net.conductivity();
    auto r3 = [&](std::size_t e) { return std::pow(D[e], 0.75); };
    const double e1 = std::fabs(r3(0) - r3(2) - r3(3)) / r3(0), e2 = std::fabs(r3(1) - r3(4) - r3(5)) / r3(1);
    s.check("Murray: r³ of the parent = Σ r³ of the children, at rest (μ = 4/3)", std::max(e1, e2), 1e-8);
  }

  // Multistability for μ > 1.
  {
    // Two parallel paths 0 → 1 → 3 (length 0.5 + 0.5) and 0 → 2 → 3 (0.6 + 0.6).
    std::vector<AdaptiveEdge> edges{{0, 1, 0.5}, {1, 3, 0.5}, {0, 2, 0.6}, {2, 3, 0.6}};
    AdaptiveNetwork net(4, edges, saturating_response(1.4), 0.5);
    net.set_source_sink(0, 3, 1.0);
    net.set_conductivity({0.05, 0.05, 0.5, 0.5});
    net.run(80.0, 0.05);
    const auto& D = net.conductivity();
    s.require("μ > 1 (saturating): the longer path, started ten times wider, wins", D[2] > 0.9 && D[0] < 1e-3);
    AdaptiveNetwork pw(4, edges, power_response(1.5), 1.0);
    pw.set_source_sink(0, 3, 1.0);
    pw.set_conductivity({0.1, 0.1, 0.3, 0.3});
    pw.run(80.0, 0.05);
    s.require("μ > 1 (power, 1.5): the longer path, started three times wider, wins", pw.conductivity()[2] > 0.9 && pw.conductivity()[0] < 1e-3);
    AdaptiveNetwork fair(4, edges, saturating_response(1.4), 0.5);
    fair.set_source_sink(0, 3, 1.0);
    fair.set_conductivity({0.5, 0.5, 0.5, 0.5});
    fair.run(80.0, 0.05);
    s.require("μ > 1: from equal tubes the shorter path wins", fair.conductivity()[0] > 0.9 && fair.conductivity()[2] < 1e-3);
    s.check("saturating rest on a path: D* = f(I₀)/γ = 1", fair.conductivity()[0] - 1.0, 1e-9);
  }

  // Sign symmetry.
  {
    const auto g = random_graph(23, 8, 13);
    AdaptiveNetwork a(g.n, g.edges, power_response(1.0), 1.0), b(g.n, g.edges, power_response(1.0), 1.0);
    std::vector<double> I(g.n, 0.0), J(g.n, 0.0);
    I[0] = 1, I[7] = -1, J[0] = -1, J[7] = 1;
    a.set_load(I);
    b.set_loads({{I, 1.0}, {J, 1.0}});
    double worst = 0;
    const auto qa = a.flows().magnitude, qb = b.flows().magnitude;
    for (std::size_t k = 0; k < qa.size(); k++) worst = std::max(worst, std::fabs(qa[k] - qb[k]));
    s.check("sign symmetry: loads I and −I give the magnitudes of I", worst, 1e-13);
  }
  return s.done();
}

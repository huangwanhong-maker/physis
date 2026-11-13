// Checks of physis::discretisation's networks of conduits (conduits.hpp): linear laws against Kirchhoff's networks; one conduit of
// a power law between two potentials, Q = (Δφ/r)^{1/n}; two in parallel, each Q_i = (Δφ/r_i)^{1/2}; a chain with withdrawals, by
// hand; a pump's gain against a conduit's loss, at the intersection of the curves; a looped network of twelve conduits, whose
// solution has residual and balance at rounding and is the minimum of the content among flows that keep continuity (a circulation
// added round any loop raises it); a part touching no fixed potential refused.

#include <physis/discretisation/conduits.hpp>
#include <physis/discretisation/kirchhoff.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <vector>

using namespace physis::discretisation;

namespace {

double content(const ConduitNetwork& net, const std::vector<double>& Q, const std::vector<std::pair<std::size_t, double>>& fixed) {
  // Σ ∫₀^Q h − Σ_fixed φ₀ (net outflow from the fixed vertex into the network); ∫ by Simpson's rule, fine enough.
  double c = 0;
  for (std::size_t k = 0; k < Q.size(); k++) {
    const int m = 2000;
    double s = 0;
    for (int i = 0; i <= m; i++) {
      const double q = Q[k] * i / m, w = (i == 0 || i == m) ? 1 : (i % 2 ? 4 : 2);
      s += w * net.edges[k].law(q).first;
    }
    c += s * Q[k] / (3.0 * m);
  }
  for (const auto& [v, phi] : fixed) {
    double out = 0;
    for (std::size_t k = 0; k < Q.size(); k++) out += (net.edges[k].a == v ? Q[k] : 0) - (net.edges[k].b == v ? Q[k] : 0);
    c -= phi * out;
  }
  return c;
}

}  // namespace

int main() {
  calx::verification::Suite s;

  // ---- linear laws are Kirchhoff's networks ----
  {
    ConductanceNetwork lin;
    ConduitNetwork con;
    lin.vertices = con.vertices = 5;
    const double g[6] = {1, 2, 0.5, 3, 1.5, 2.5};
    const std::size_t ends[6][2] = {{0, 1}, {1, 2}, {2, 4}, {0, 3}, {3, 2}, {1, 3}};
    for (int k = 0; k < 6; k++) lin.add(ends[k][0], ends[k][1], g[k]), con.add(ends[k][0], ends[k][1], linear_law(g[k]));
    const std::vector<std::pair<std::size_t, double>> fixed{{0, 10}, {4, 0}};
    const std::vector<double> inj{0, 0.3, 0, -0.2, 0};
    const auto a = solve_kirchhoff(lin, fixed, inj);
    std::vector<double> w(inj.size());
    for (std::size_t v = 0; v < inj.size(); v++) w[v] = -inj[v];  // a withdrawal is a negative injection
    const auto b = solve_conduits(con, fixed, w);
    double worst = 0;
    for (std::size_t v = 0; v < 5; v++) worst = std::max(worst, std::fabs(a.potential[v] - b.potential[v]));
    for (std::size_t k = 0; k < 6; k++) worst = std::max(worst, std::fabs(a.flow[k] - b.flow[k]));
    s.check("linear laws: the conduits' solution is Kirchhoff's network's", worst, 1e-11);
  }
  // ---- one conduit; two in parallel ----
  {
    ConduitNetwork net;
    net.vertices = 2;
    net.add(0, 1, power_law(250, 1.852));
    const auto r = solve_conduits(net, {{0, 50}, {1, 30}});
    s.check("one conduit of Hazen–Williams' exponent: Q = (Δφ/r)^{1/1.852}", std::fabs(r.flow[0] - std::pow(20.0 / 250, 1 / 1.852)), 1e-12);
    ConduitNetwork par;
    par.vertices = 2;
    par.add(0, 1, power_law(100, 2)), par.add(0, 1, power_law(400, 2));
    const auto p = solve_conduits(par, {{0, 16}, {1, 0}});
    s.check("two conduits in parallel, n = 2: Q₁ = √(16/100), Q₂ = √(16/400)", std::fabs(p.flow[0] - 0.4) + std::fabs(p.flow[1] - 0.2), 1e-12);
    s.require("…in a few Newton iterations", p.converged && p.iterations < 30);
  }
  // ---- a chain with withdrawals ----
  {
    ConduitNetwork net;
    net.vertices = 4;
    net.add(0, 1, power_law(1000, 2)), net.add(1, 2, power_law(2000, 2)), net.add(2, 3, power_law(4000, 2));
    const auto r = solve_conduits(net, {{0, 100}}, {0, 0.02, 0.01, 0.03});
    // Flows 0.06, 0.04, 0.03; heads 100 − 1000·0.06², then − 2000·0.04², then − 4000·0.03².
    const double h1 = 100 - 3.6, h2 = h1 - 3.2, h3 = h2 - 3.6;
    s.check("a chain with withdrawals, by hand: flows 0.06, 0.04, 0.03 and the heads after each loss",
            std::fabs(r.flow[0] - 0.06) + std::fabs(r.flow[1] - 0.04) + std::fabs(r.flow[2] - 0.03) + std::fabs(r.potential[1] - h1) + std::fabs(r.potential[3] - h3) + std::fabs(r.potential[2] - h2), 1e-10);
  }
  // ---- a pump against its system ----
  {
    ConduitNetwork net;
    net.vertices = 3;
    net.add(0, 1, gain_law(60, 2000, 2));      // a pump: gain 60 − 2000 Q²
    net.add(1, 2, power_law(8000, 2));         // a rising main
    const auto r = solve_conduits(net, {{0, 0}, {2, 20}});
    // 60 − 2000 Q² = 20 + 8000 Q²: Q = √(40/10000) = 0.0632…
    s.check("a pump against a rising main: the flow where the gain meets the loss, √(40/10000)", std::fabs(r.flow[0] - std::sqrt(0.004)), 1e-12);
  }
  // ---- a looped network: residual, balance, and the minimum of the content ----
  {
    ConduitNetwork net;
    net.vertices = 9;  // a 3 × 3 grid, its corner 0 a reservoir
    std::vector<std::pair<std::size_t, std::size_t>> ends{{0, 1}, {1, 2}, {3, 4}, {4, 5}, {6, 7}, {7, 8}, {0, 3}, {3, 6}, {1, 4}, {4, 7}, {2, 5}, {5, 8}};
    double r0 = 500;
    for (auto [a, b] : ends) net.add(a, b, power_law(r0, 1.852)), r0 += 137;
    const std::vector<std::pair<std::size_t, double>> fixed{{0, 80}};
    const std::vector<double> w{0, 0.01, 0.02, 0.015, 0.01, 0.02, 0.005, 0.01, 0.03};
    const auto r = solve_conduits(net, fixed, w);
    s.require("a looped grid of twelve conduits converges", r.converged);
    s.check("a looped grid: the energy residual at rounding", r.residual, 1e-9);
    s.check("a looped grid: continuity at every free vertex", r.balance, 1e-12);
    // Circulations round each of the four cells keep continuity; every one raises the content.
    const double c0 = content(net, r.flow, fixed);
    const int cells[4][4] = {{0, 8, 2, 6}, {1, 10, 3, 8}, {2, 9, 4, 7}, {3, 11, 5, 9}};  // edges round a cell: top, right, bottom (reversed), left (reversed)
    const int sign[4] = {1, 1, -1, -1};
    bool higher = true;
    for (const auto& cell : cells)
      for (double eps : {1e-3, -1e-3}) {
        std::vector<double> Q = r.flow;
        for (int i = 0; i < 4; i++) Q[cell[i]] += sign[i] * eps;
        higher = higher && content(net, Q, fixed) > c0;
      }
    s.require("a looped grid: the solution is the minimum of the content (a circulation round any cell raises it)", higher);
  }
  // ---- refusals ----
  {
    ConduitNetwork net;
    net.vertices = 3;
    net.add(0, 1, power_law(10, 2));
    bool refused = false;
    try {
      (void)solve_conduits(net, {{0, 1}});
    } catch (const std::invalid_argument&) { refused = true; }
    s.require("a vertex touching no fixed potential is refused", refused);
  }
  return s.done();
}

// Checks of networks of inertial phase oscillators (inertial_oscillators.hpp).
//
// - The synchronous frequency: six heterogeneous oscillators integrated for 200 s turn at Σ P / Σ D (1e−9), and
//   with restoring terms at Σ P / Σ (D + g) (1e−9).
// - Two nodes with injections ±P and equal dampings: K_c = P exactly; at 1.05 K_c the integrated difference locks
//   at asin(P/K) from 0.1 rad beside it (1e−8), but from rest the inertia carries it past the saddle and it slips:
//   the coexistence of locked and running states that finite inertia brings (Tanaka, Lichtenberg and Oishi 1997,
//   Phys. Rev. Lett. 78, 2104); at 0.95 K_c it slips (it passes 4π) and no locked state exists (NaN).
// - Newton's locked state of the six-node network has a residual below 1e−12 and its phase differences are the
//   integrated steady state's (1e−7, the integration's settling).
// - The linearisation with uniform M and D: its eigenvalues are (−D ± √(D² − 4Mλ_k))/(2M) over the Laplacian's
//   eigenvalues at the locked state (1e−9), and the stability margin is negative.
// - On a tree, Dörfler, Chertkov and Bullo's stress ‖Bᵀ L₀†(P − DΩ)‖_∞ equals max |sin(θᵢ* − θⱼ*)| (1e−12).
// - The aggregate with a restoring term: the closed-form response equals the Runge–Kutta solution of the
//   two-state model at five times (1e−9); the closed-form nadir is the minimum of that solution sampled every
//   millisecond (1e−7) and its rate of change there is zero (1e−9); the initial rate is ΔP/M.
// - The aggregate is exact for a network with uniform D/M, g/M and T: the centre-of-inertia frequency after a step
//   at one node is the closed form over 20 s (1e−8), with and without restoring terms.

#include <physis/dynamics/inertial_oscillators.hpp>

#include <calx/linalg/eigen.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

using namespace physis::dynamics;

namespace {

InertialOscillators six() {
  InertialOscillators n;
  n.inertia = {1.2, 0.8, 0.5, 1.0, 0.4, 0.7};
  n.damping = {1.0, 1.6, 0.9, 1.3, 0.7, 1.1};
  n.power = {1.1, -0.4, 0.6, -0.9, 0.3, -0.2};
  n.coupling = calx::linalg::Matrix(6);
  const int edges[][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 3}, {1, 4}};
  const double w[] = {3.0, 2.5, 2.0, 3.5, 2.2, 2.8, 1.5, 1.8};
  for (int e = 0; e < 8; e++) n.coupling(edges[e][0], edges[e][1]) = n.coupling(edges[e][1], edges[e][0]) = w[e];
  return n;
}

void run(const InertialOscillators& n, State& x, double T, double h = 1e-3) { integrate(n, 0.0, T, x, h, [](double, const State&) {}); }

}  // namespace

int main() {
  calx::verification::Suite s;

  {
    auto n = six();
    auto x = n.rest();
    run(n, x, 200.0);
    double worst = 0;
    for (std::size_t i = 0; i < 6; i++) worst = std::max(worst, std::fabs(x[6 + i] - n.synchronous_frequency()));
    s.check("synchronous frequency: Σ P / Σ D after 200 s (rad/s)", worst, 1e-9, "rad/s");
    const auto ls = locked_state(n);
    s.check("locked state: Newton's residual", ls.residual, 1e-12);
    double diff = 0;
    for (std::size_t i = 1; i < 6; i++) diff = std::max(diff, std::fabs(std::remainder((x[i] - x[0]) - ls.theta[i], 2 * std::numbers::pi)));
    s.check("locked state: the integrated phase differences (rad)", diff, 1e-7, "rad");
    n.gain = {2.0, 0.0, 1.0, 0.0, 0.5, 0.0};
    n.lag = {0.5, 0.0, 0.8, 0.0, 0.3, 0.0};
    auto y = n.rest();
    run(n, y, 200.0);
    worst = 0;
    for (std::size_t i = 0; i < 6; i++) worst = std::max(worst, std::fabs(y[6 + i] - n.synchronous_frequency()));
    s.check("synchronous frequency: Σ P / Σ (D + g) with restoring terms (rad/s)", worst, 1e-9, "rad/s");
  }

  {
    const double P = 0.8, D = 0.5;
    s.check("two nodes: K_c = P for ±P and equal dampings", two_node_critical_coupling(P, -P, D, D) - P, 1e-15);
    InertialOscillators n;
    n.inertia = {1.0, 1.0}, n.damping = {D, D}, n.power = {P, -P};
    n.coupling = calx::linalg::Matrix(2);
    n.coupling(0, 1) = n.coupling(1, 0) = 1.05 * P;
    auto x = n.rest();
    x[0] = 0.5 * (std::asin(1 / 1.05) + 0.1), x[1] = -x[0];
    run(n, x, 300.0);
    s.check("two nodes: locks at asin(P/K) at 1.05 K_c from 0.1 rad beside it (rad)", (x[0] - x[1]) - std::asin(1 / 1.05), 1e-8, "rad");
    auto r = n.rest();
    run(n, r, 300.0);
    s.require("two nodes: from rest at 1.05 K_c the inertia carries it past the saddle and it slips", std::fabs(r[0] - r[1]) > 4 * std::numbers::pi);
    n.coupling(0, 1) = n.coupling(1, 0) = 0.95 * P;
    auto y = n.rest();
    run(n, y, 300.0);
    s.require("two nodes: slips past 4π at 0.95 K_c, and has no locked state", std::fabs(y[0] - y[1]) > 4 * std::numbers::pi && std::isnan(two_node_locked_difference(P, -P, D, D, 0.95 * P)));
  }

  {
    auto n = six();
    const double M = 0.9, D = 1.2;
    n.inertia.assign(6, M), n.damping.assign(6, D);
    const auto ls = locked_state(n);
    const auto spec = linear_spectrum(n, ls.theta);
    const auto lam = calx::linalg::symmetric_eigen(weighted_laplacian(n.coupling, ls.theta)).values;
    std::vector<std::complex<double>> expected;
    for (double l : lam) {
      const std::complex<double> r = std::sqrt(std::complex<double>(D * D - 4 * M * l, 0));
      expected.push_back((-D + r) / (2 * M)), expected.push_back((-D - r) / (2 * M));
    }
    double worst = 0;
    for (const auto& e : expected) {
      double best = 1e300;
      for (const auto& z : spec) best = std::min(best, std::abs(z - e));
      worst = std::max(worst, best);
    }
    s.check("linearisation: (−D ± √(D² − 4Mλ_k))/(2M) over the Laplacian's eigenvalues", worst, 1e-9);
    s.require("linearisation: the locked state is stable (margin < 0)", stability_margin(spec) < 0);
  }

  {
    // A tree: a star of four leaves on node 0 with a tail.
    InertialOscillators n;
    n.inertia = {1, 1, 1, 1, 1, 1}, n.damping = {1, 2, 1, 1.5, 1, 0.5};
    n.power = {2.0, -0.5, -0.4, -0.3, 0.1, -0.6};
    n.coupling = calx::linalg::Matrix(6);
    const int edges[][2] = {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {4, 5}};
    const double w[] = {1.5, 1.2, 0.9, 2.0, 1.1};
    for (int e = 0; e < 5; e++) n.coupling(edges[e][0], edges[e][1]) = n.coupling(edges[e][1], edges[e][0]) = w[e];
    const auto ls = locked_state(n);
    double worst = 0;
    for (int e = 0; e < 5; e++) worst = std::max(worst, std::fabs(std::sin(ls.theta[edges[e][0]] - ls.theta[edges[e][1]])));
    s.check("tree: the stress equals max |sin(θᵢ* − θⱼ*)|", synchronisation_stress(n) - worst, 1e-12);
  }

  {
    const double M = 8.0, D = 2.0, dP = -1.05, g = 15.0, T = 0.6;
    AggregateResponse a(M, D, dP, g, T);
    auto f = [&](double, const State& x, State& dx) {
      dx[0] = (dP - D * x[0] + x[1]) / M;
      dx[1] = (-x[1] - g * x[0]) / T;
    };
    State x{0, 0};
    double t = 0, worst = 0, minimum = 0;
    for (double stop : {0.5, 1.3, 2.9, 6.0, 15.0}) {
      integrate(f, t, stop, x, 1e-4, [](double, const State&) {});
      t = stop;
      worst = std::max(worst, std::fabs(x[0] - a.deviation(stop)));
    }
    s.check("aggregate: the closed form equals the integrated two-state model (rad/s)", worst, 1e-9, "rad/s");
    State y{0, 0};
    integrate(f, 0.0, 10.0, y, 1e-4, [&](double, const State& z) { minimum = std::min(minimum, z[0]); });
    s.check("aggregate: the closed-form nadir is the integrated minimum (rad/s)", a.extreme() - minimum, 1e-7, "rad/s");
    const double tn = a.extreme_time(), e = 1e-6;
    s.check("aggregate: the rate of change vanishes at the nadir (rad/s²)", (a.deviation(tn + e) - a.deviation(tn - e)) / (2 * e), 1e-9, "rad/s²");
    s.check("aggregate: the initial rate is ΔP/M", (a.deviation(1e-7) / 1e-7) / (dP / M) - 1, 1e-6);
  }

  {
    auto n = six();
    const double gamma = 1.4, rho = 1.5, T = 0.7;
    for (std::size_t i = 0; i < 6; i++) n.damping[i] = gamma * n.inertia[i];
    const auto ls = locked_state(n);
    auto x = n.rest();
    for (std::size_t i = 0; i < 6; i++) x[i] = ls.theta[i];
    // Start from the locked state at rest frequency: Ω must be 0 for it to be an equilibrium.
    double sumP = 0;
    for (double v : n.power) sumP += v;
    n.power[0] -= sumP;
    const auto ls0 = locked_state(n);
    for (std::size_t i = 0; i < 6; i++) x[i] = ls0.theta[i];
    auto netstep = n;
    const double dP = -0.6;
    netstep.power[2] += dP;
    AggregateResponse plain(n.total_inertia(), n.total_damping(), dP);
    double worst = 0;
    auto y = x;
    integrate(netstep, 0.0, 20.0, y, 1e-3, [&](double t, const State& z) { worst = std::max(worst, std::fabs(netstep.centre_frequency(z) - plain.deviation(t))); });
    s.check("aggregate: exact for uniform D/M, no restoring term (rad/s)", worst, 1e-8, "rad/s");
    netstep.gain.resize(6), netstep.lag.assign(6, T);
    for (std::size_t i = 0; i < 6; i++) netstep.gain[i] = rho * netstep.inertia[i];
    AggregateResponse with(netstep.total_inertia(), netstep.total_damping(), dP, netstep.total_gain(), T);
    worst = 0;
    auto z = x;
    integrate(netstep, 0.0, 20.0, z, 1e-3, [&](double t, const State& q) { worst = std::max(worst, std::fabs(netstep.centre_frequency(q) - with.deviation(t))); });
    s.check("aggregate: exact for uniform D/M, g/M and T, with restoring terms (rad/s)", worst, 1e-8, "rad/s");
  }

  return s.done();
}

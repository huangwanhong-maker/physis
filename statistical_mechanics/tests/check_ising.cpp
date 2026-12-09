// Checks of Ising models on graphs (ising.hpp).
//
// - Energy: a ferromagnetic ring of four in a field, by hand (H = −4J − 4h all up; 0 − 0 for an alternating state).
// - Partition functions in closed form: two spins, Z = 2e^{βJ}cosh β(h₁ + h₂) + 2e^{−βJ}cosh β(h₁ − h₂); an open
//   chain of n with no field, Z = 2(2cosh βJ)^{n−1}; a ring of n, Z = (2cosh βJ)^n + (2sinh βJ)^n (Kramers and
//   Wannier 1941); each to 1e-12 relative.
// - QUBO: xᵀQx = H(2x − 1) + offset for every x of a random 6-variable Q, to 1e-12.
// - Cuts: cut(s) = (W − H(s))/2 for every s; the maximum cut of the 5-cycle is 4, of K₄ is 4, of the Petersen graph
//   12 (each by enumeration).
// - Ground states: the antiferromagnetic triangle has six, at energy −J.
// - Dynamics: heat-bath and Metropolis kernels satisfy detailed balance on a random 6-spin glass with fields (defect
//   below 1e-13 relative); a sequential sweep leaves the Boltzmann law fixed (to 1e-14) and carries a point mass to
//   it (TV below 1e-8 after 200 sweeps).
// - The continuous-time chain of glauber_rates(): its stationary law by master_equation.hpp's GTH is Boltzmann's
//   (1e-12 relative), and its entropy production is zero (below 1e-12).
// - Sampling: IsingChain's heat-bath sweeps give the mean energy of a 6-spin glass within four standard errors (batch
//   means) of the exact value.

#include <physis/statistical_mechanics/ising.hpp>
#include <physis/statistical_mechanics/master_equation.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <vector>

using namespace physis::statistical_mechanics;
using calx::linalg::Matrix;

namespace {
IsingModel random_glass(std::size_t n, std::uint64_t seed) {
  calx::random::Stream rng(seed, 1, 0, 0);
  IsingModel m(n);
  for (std::size_t i = 0; i < n; i++) {
    m.h[i] = rng.uniform(-0.5, 0.5);
    for (std::size_t j = i + 1; j < n; j++) m.couple(i, j, rng.uniform(-1, 1));
  }
  return m;
}
Matrix graph(std::size_t n, const std::vector<std::pair<int, int>>& edges) {
  Matrix w(n);
  for (auto [a, b] : edges) w(a, b) = w(b, a) = 1;
  return w;
}
double max_cut(const Matrix& w) {
  const auto g = ground_states(max_cut_model(w));
  return cut_value(w, spins_of(g.states[0], w.n));
}
}  // namespace

int main() {
  calx::verification::Suite s;
  {
    IsingModel ring(4);
    for (int i = 0; i < 4; i++) ring.couple(i, (i + 1) % 4, 1.0), ring.h[i] = 0.25;
    s.check("energy: a ring of four all up, −4J − 4h", ring.energy({1, 1, 1, 1}) + 5, 1e-15);
    s.check("energy: alternating, +4J", ring.energy({1, -1, 1, -1}) - 4, 1e-15);
  }
  {
    const double beta = 0.7, J = 0.9, h1 = 0.3, h2 = -0.55;
    IsingModel two(2);
    two.couple(0, 1, J), two.h = {h1, h2};
    const double z = 2 * std::exp(beta * J) * std::cosh(beta * (h1 + h2)) + 2 * std::exp(-beta * J) * std::cosh(beta * (h1 - h2));
    s.check("Z of two spins in fields", calx::verification::relative(exact_law(two, beta).log_partition, std::log(z)), 1e-12);
    const std::size_t n = 9;
    IsingModel chain(n), ring(n);
    for (std::size_t i = 0; i + 1 < n; i++) chain.couple(i, i + 1, J), ring.couple(i, i + 1, J);
    ring.couple(n - 1, 0, J);
    const double zc = 2 * std::pow(2 * std::cosh(beta * J), n - 1);
    const double zr = std::pow(2 * std::cosh(beta * J), n) + std::pow(2 * std::sinh(beta * J), n);
    s.check("Z of an open chain of nine", calx::verification::relative(exact_law(chain, beta).log_partition, std::log(zc)), 1e-12);
    s.check("Z of a ring of nine (transfer matrix)", calx::verification::relative(exact_law(ring, beta).log_partition, std::log(zr)), 1e-12);
  }
  {
    calx::random::Stream rng(11, 2, 0, 0);
    Matrix Q(6);
    for (std::size_t i = 0; i < 6; i++)
      for (std::size_t j = 0; j < 6; j++) Q(i, j) = rng.uniform(-2, 2);
    const auto q = from_qubo(Q);
    double worst = 0;
    for (std::uint64_t x = 0; x < 64; x++) {
      std::vector<int> b(6);
      const Spins sp = spins_of(x, 6);
      for (int i = 0; i < 6; i++) b[i] = (sp[i] + 1) / 2;
      worst = std::max(worst, std::fabs(qubo_value(Q, b) - (q.model.energy(sp) + q.offset)));
    }
    s.check("QUBO: xᵀQx = H(2x − 1) + offset for all 64 x", worst, 1e-12);
  }
  {
    const Matrix c5 = graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}});
    const auto m = max_cut_model(c5);
    double worst = 0;
    for (std::uint64_t x = 0; x < 32; x++) worst = std::max(worst, std::fabs(cut_value(c5, spins_of(x, 5)) - (total_weight(c5) - m.energy(spins_of(x, 5))) / 2));
    s.check("cut = (W − H)/2 on every state of the 5-cycle", worst, 1e-15);
    s.check("max cut of the 5-cycle is 4", max_cut(c5) - 4, 0);
    s.check("max cut of K4 is 4", max_cut(graph(4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}})) - 4, 0);
    const Matrix petersen = graph(10, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}, {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}, {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5}});
    s.check("max cut of the Petersen graph is 12", max_cut(petersen) - 12, 0);
  }
  {
    IsingModel tri(3);
    tri.couple(0, 1, -1), tri.couple(1, 2, -1), tri.couple(0, 2, -1);
    const auto g = ground_states(tri);
    s.require("ground states: the antiferromagnetic triangle has six at −J", g.states.size() == 6 && std::fabs(g.energy + 1) < 1e-15);
  }
  {
    const auto m = random_glass(6, 5);
    const double beta = 1.3;
    s.check("detailed balance of the heat-bath kernel", detailed_balance_defect(m, beta, SpinUpdate::heat_bath), 1e-13);
    s.check("detailed balance of the Metropolis kernel", detailed_balance_defect(m, beta, SpinUpdate::metropolis), 1e-13);
    const auto L = exact_law(m, beta);
    auto p = L.probability;
    for (std::size_t i = 0; i < 6; i++) p = update_law(m, p, i, beta, SpinUpdate::heat_bath);
    s.check("a sequential sweep leaves the Boltzmann law fixed (TV)", total_variation(p, L.probability), 1e-14);
    std::vector<double> q(64, 0.0);
    q[0] = 1;
    for (int k = 0; k < 200; k++)
      for (std::size_t i = 0; i < 6; i++) q = update_law(m, q, i, beta, SpinUpdate::metropolis);
    s.check("sweeps carry a point mass to the Boltzmann law (TV after 200 sweeps)", total_variation(q, L.probability), 1e-8);
    const auto k = glauber_rates(m, beta, SpinUpdate::heat_bath, 2.0);
    const auto pi = stationary(k);
    double worst = 0;
    for (std::size_t x = 0; x < 64; x++) worst = std::max(worst, calx::verification::relative(pi[x], L.probability[x]));
    s.check("Glauber's continuous-time chain: GTH stationary law is Boltzmann's", worst, 1e-12);
    s.check("Glauber's chain produces no entropy (detailed balance)", irreversibility(k).entropy_production, 1e-12);
    // Sampling with batch means.
    IsingChain chain(m, Spins(6, 1));
    calx::random::Stream rng(7, 3, 0, 0);
    for (int t = 0; t < 2000; t++) chain.sweep(beta, SpinUpdate::heat_bath, rng);
    const int batches = 50, per = 4000;
    std::vector<double> means(batches, 0.0);
    for (int b = 0; b < batches; b++) {
      for (int t = 0; t < per; t++) {
        chain.sweep(beta, SpinUpdate::heat_bath, rng);
        means[b] += chain.energy();
      }
      means[b] /= per;
    }
    double mean = 0, var = 0;
    for (double v : means) mean += v;
    mean /= batches;
    for (double v : means) var += (v - mean) * (v - mean);
    const double se = std::sqrt(var / (batches - 1) / batches);
    s.check("heat-bath sampling: mean energy within 4 standard errors of the exact value", mean - L.mean_energy, 4 * se);
  }
  return s.done();
}

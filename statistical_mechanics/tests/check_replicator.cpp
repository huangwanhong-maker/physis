// Checks of selection and mutation among types (replicator.hpp) against closed forms, the chains themselves and
// an independent integration.
//
// - The replicator–mutator law with one-way mutation: its closed-form solution agrees with Runge–Kutta of the
//   right-hand side to 10⁻⁹ over 400 units of time, for a burden (σ = −0.015) and for an advantage (σ = +0.03);
//   its stationary frequency is 1 − μ/σ above the threshold and 0 below it; the level it reaches at the time
//   time_to_level() returns is that level.
// - With back-mutation, the stationary frequency is a root in [0, 1] of the stationary quadratic and the law's
//   rate vanishes there; at σ = 0 it is ν/(μ + ν).
// - The Moran process: the closed-form fixation probability equals the absorption probability of the chain
//   (first_passage.hpp) at every starting count, for r = 1.1 and r = 0.9, and i/N at r = 1; ρ₁ → 1 − 1/r as the
//   population grows.
// - The Wright–Fisher process: its transition rows sum to one; the exact fixation probabilities from ρ = Pρ are
//   i/N for s = 0 (a martingale, exactly), and lie within 2.5% of Kimura's diffusion approximation at N = 100,
//   s = 0.02, which is that approximation's error of order s.
// - Eigen's quasispecies: the logistic solution tends to (σ₀Q₀ − 1)/(σ₀ − 1) above the threshold and to 0 below
//   it; L_max and the critical fidelity agree with σ₀ q^L = 1 exactly.
// - The Hamming-class kernel: its columns sum to one and its eigenvalues are (1 − 2μ)^k, k = 0 … L, to 10⁻¹⁰
//   (calx's general eigenvalues). The Perron vector of the lumped replication–mutation matrix on the single-peak
//   landscape puts the master sequence's share within 1.3 × 10⁻² of the closed form at L = 24 above the
//   threshold, the back-mutation the closed form neglects; below the threshold the exact share is not zero but
//   small (of the order of the uniform floor), as the theorem's smoothing says.

#include <algorithm>
#include <cmath>
#include <vector>

#include <calx/linalg/eigenvalues.hpp>
#include <calx/verification/check.hpp>
#include <physis/statistical_mechanics/first_passage.hpp>
#include <physis/statistical_mechanics/replicator.hpp>

using calx::linalg::Matrix;
using calx::verification::relative;
using calx::verification::Suite;
namespace sm = physis::statistical_mechanics;

namespace {

// Runge–Kutta 4 of ẋ = f(x).
double integrate(const sm::ReplicatorMutator& law, double x0, double t_end, double h) {
  double x = x0;
  for (double t = 0; t < t_end - 1e-12; t += h) {
    const double k1 = law.rate(x), k2 = law.rate(x + 0.5 * h * k1), k3 = law.rate(x + 0.5 * h * k2), k4 = law.rate(x + h * k3);
    x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
  }
  return x;
}

// The Perron vector of a positive matrix, by power iteration, normalised to sum one.
std::vector<double> perron_vector(const Matrix& W, std::size_t iterations = 20000) {
  std::vector<double> v(W.n, 1.0 / static_cast<double>(W.n)), w(W.n);
  for (std::size_t it = 0; it < iterations; it++) {
    double total = 0;
    for (std::size_t i = 0; i < W.n; i++) {
      w[i] = 0;
      for (std::size_t j = 0; j < W.n; j++) w[i] += W(i, j) * v[j];
      total += w[i];
    }
    double change = 0;
    for (std::size_t i = 0; i < W.n; i++) {
      w[i] /= total;
      change = std::max(change, std::fabs(w[i] - v[i]));
    }
    v = w;
    if (change < 1e-15) break;
  }
  return v;
}

// The lumped replication–mutation matrix on the single-peak landscape: W(j, k) = P(k → j) A_k.
Matrix single_peak_matrix(std::size_t L, double mu, double superiority) {
  Matrix W = sm::hamming_class_kernel(L, mu);
  for (std::size_t k = 0; k <= L; k++) {
    const double A = k == 0 ? superiority : 1.0;
    for (std::size_t j = 0; j <= L; j++) W(j, k) *= A;
  }
  return W;
}

}  // namespace

int main() {
  Suite s;

  // ---- the replicator–mutator law
  {
    const sm::ReplicatorMutator burden{-0.015, 1e-4, 0};
    const sm::ReplicatorMutator gain{0.03, 1e-4, 0};
    s.check("replicator: the closed form against RK4 (a burden)", relative(burden.solve(0.999, 400), integrate(burden, 0.999, 400, 0.05)), 1e-9);
    s.check("replicator: the closed form against RK4 (an advantage)", relative(gain.solve(0.01, 400), integrate(gain, 0.01, 400, 0.05)), 1e-9);
    s.check("replicator: mutation–selection balance 1 − μ/σ", relative(gain.stationary(), 1 - 1e-4 / 0.03), 1e-15);
    s.require("replicator: a burden leaves nothing", burden.stationary() == 0.0);
    s.check("replicator: the balance is the law's rest point", gain.rate(gain.stationary()), 1e-17);  // rounding: ε σ
    const double t = burden.time_to_level(0.999, 0.5);
    s.check("replicator: the time to a level reaches it", relative(burden.solve(0.999, t), 0.5), 1e-12);
  }
  {
    const sm::ReplicatorMutator both{0.02, 1e-3, 5e-4};
    const double x = both.stationary();
    s.require("replicator: the stationary frequency with back-mutation lies in [0, 1]", x > 0 && x < 1);
    s.check("replicator: it is the law's rest point", both.rate(x), 1e-17);
    const sm::ReplicatorMutator neutral{0, 1e-3, 5e-4};
    s.check("replicator: at σ = 0 it is ν/(μ + ν)", relative(neutral.stationary(), 5e-4 / 1.5e-3), 1e-15);
  }

  // ---- the Moran process
  {
    double worst = 0;
    for (double r : {1.1, 0.9}) {
      const sm::Moran m{20, r};
      const Matrix k = m.generator();
      std::vector<std::size_t> transient;
      for (std::size_t i = 1; i < m.population; i++) transient.push_back(i);
      const std::vector<std::size_t> absorbing{0, m.population};
      const auto P = sm::absorption_probabilities(k, transient, absorbing);
      for (std::size_t i = 1; i < m.population; i++) worst = std::max(worst, std::fabs(P(i - 1, 1) - m.fixation_probability(i)));
    }
    s.check("Moran: the closed form equals the chain's absorption", worst, 1e-12);
    const sm::Moran neutral{20, 1.0};
    s.check("Moran: a neutral mutant fixes with probability i/N", std::fabs(neutral.fixation_probability(7) - 7.0 / 20.0), 1e-15);
    const sm::Moran big{4000, 1.2};
    s.check("Moran: ρ₁ → 1 − 1/r in a large population", relative(big.fixation_probability(1), 1 - 1 / 1.2), 1e-9);
  }

  // ---- the Wright–Fisher process
  {
    const sm::WrightFisher w{100, 0.02, 0, 0};
    double worst_row = 0;
    for (std::size_t i : {std::size_t(1), std::size_t(37), std::size_t(99)}) {
      double total = 0;
      for (std::size_t j = 0; j <= w.population; j++) total += w.transition(i, j);
      worst_row = std::max(worst_row, std::fabs(total - 1));
    }
    s.check("Wright–Fisher: its transition rows sum to one", worst_row, 1e-12);
    const sm::WrightFisher neutral{100, 0, 0, 0};
    const auto rho0 = neutral.fixation_probabilities();
    double worst = 0;
    for (std::size_t i = 0; i <= neutral.population; i++) worst = std::max(worst, std::fabs(rho0[i] - static_cast<double>(i) / 100.0));
    s.check("Wright–Fisher: a neutral allele fixes with probability i/N", worst, 1e-10);
    const auto rho = w.fixation_probabilities();
    double worst_kimura = 0;
    for (std::size_t i = 1; i < w.population; i++) worst_kimura = std::max(worst_kimura, relative(rho[i], w.kimura_fixation(static_cast<double>(i) / 100.0)));
    s.check("Wright–Fisher: Kimura's approximation at N = 100, s = 0.02", worst_kimura, 0.025);
  }

  // ---- Eigen's quasispecies
  {
    const sm::Quasispecies above{4.0, 100, 0.005};  // σ₀q^L = 4 · 0.6058 = 2.42 > 1
    s.require("quasispecies: above the threshold", above.above_threshold());
    s.check("quasispecies: the logistic law tends to the closed form", relative(above.master_fraction_at(0.5, 4000), above.master_fraction()), 1e-9);
    const sm::Quasispecies below{4.0, 400, 0.005};  // σ₀q^L = 4 · 0.1348 = 0.539 < 1
    s.require("quasispecies: below the threshold nothing is left", below.master_fraction() == 0.0 && below.master_fraction_at(0.5, 40000) < 1e-6);
    s.check("quasispecies: σ₀ q^{L_max} = 1", above.superiority * std::pow(1 - above.error_rate, above.max_length()) - 1, 1e-12);
    s.check("quasispecies: the critical fidelity", relative(above.critical_fidelity(), std::pow(4.0, -0.01)), 1e-15);
  }

  // ---- the Hamming-class kernel
  {
    const std::size_t L = 24;
    const double mu = 0.03;
    const Matrix P = sm::hamming_class_kernel(L, mu);
    double worst_column = 0;
    for (std::size_t k = 0; k <= L; k++) {
      double total = 0;
      for (std::size_t j = 0; j <= L; j++) total += P(j, k);
      worst_column = std::max(worst_column, std::fabs(total - 1));
    }
    s.check("Hamming kernel: its columns sum to one", worst_column, 1e-12);
    auto lambda = calx::linalg::eigenvalues(P);
    std::vector<double> real;
    double imaginary = 0;
    for (const auto& z : lambda) real.push_back(z.real()), imaginary = std::max(imaginary, std::fabs(z.imag()));
    std::sort(real.begin(), real.end(), std::greater<double>());
    double worst = imaginary;
    for (std::size_t k = 0; k <= L; k++) worst = std::max(worst, std::fabs(real[k] - std::pow(1 - 2 * mu, static_cast<double>(k))));
    s.check("Hamming kernel: its eigenvalues are (1 − 2μ)^k", worst, 1e-10);

    const double superiority = 4.0;
    const sm::Quasispecies q{superiority, L, mu};
    const auto v = perron_vector(single_peak_matrix(L, mu, superiority));
    s.check("quasispecies: the exact share of the master sequence at L = 24", std::fabs(v[0] - q.master_fraction()), 1.3e-2);
    const double mu_low = 0.08;  // σ₀ q^L = 4 · 0.1327 = 0.53 < 1
    const sm::Quasispecies qb{superiority, L, mu_low};
    const auto vb = perron_vector(single_peak_matrix(L, mu_low, superiority));
    s.require("quasispecies: below the threshold the exact share is small, not zero",
              qb.master_fraction() == 0.0 && vb[0] > 0 && vb[0] < 1e-2);
  }

  return s.done();
}

// Selection and mutation among types: the replicator–mutator law for two types, the Moran and Wright–Fisher
// processes of a finite population, and Eigen's quasispecies threshold.
//
// Two types, in continuous time (Taylor and Jonker 1978; Hofbauer and Sigmund 1998, Evolutionary Games and
// Population Dynamics, ch. 7; Hadeler 1981 and Nowak 2006, Evolutionary Dynamics, ch. 2 for mutation). Let x be
// the frequency of the first type, which grows at the rate σ above the second (σ < 0 is a burden), and let it
// mutate into the second at the rate μ per unit time, the reverse mutation being ν:
//
//   ẋ = σ x(1 − x) − μ x + ν(1 − x).
//
// With ν = 0 this is ẋ = A x − B x², A = σ − μ, B = σ, a logistic law in disguise: y = 1/x obeys ẏ = −A y + B, so
//
//   x(t) = [ B/A + (1/x₀ − B/A) e^{−A t} ]⁻¹   (A ≠ 0),      x(t) = [ 1/x₀ + B t ]⁻¹   (A = 0),
//
// exactly. The frequency tends to 1 − μ/σ when σ > μ (mutation–selection balance; Haldane 1937) and to 0
// otherwise, and the time at which it passes any level is in closed form (time_to_level). With ν > 0 the
// stationary frequency is the root in [0, 1] of σ x² − (σ − μ − ν)x − ν = 0, which exists and is unique for
// σ ≠ 0 (the quadratic's two roots straddle the interval), and is ν/(μ + ν) for σ = 0.
//
// A finite population, exactly. In the Moran process (Moran 1958; Nowak 2006, ch. 6) a population of N keeps its
// size: one individual is drawn to reproduce with probability proportional to its fitness (r for the mutant, 1 for
// the resident) and one uniformly to die. From i mutants the chain steps up and down with
//
//   p_{i,i+1} = [r i/(r i + N − i)]·[(N − i)/N],   p_{i,i−1} = [(N − i)/(r i + N − i)]·[i/N],
//
// whose ratio is 1/r at every i, so the probability that the mutants fix is exactly
//
//   ρ_i = (1 − r^{−i})/(1 − r^{−N}),
//
// and ρ_1 = (1 − 1/r)/(1 − 1/r^N) for one mutant: the neutral value is i/N and the limit of advantageous fixation
// is 1 − 1/r. generator() writes the chain as rates, so that first_passage.hpp answers the same question from the
// matrix, and gives the mean time to absorption.
//
// In the Wright–Fisher process (Fisher 1930; Wright 1931) the generations are discrete: with i mutants of relative
// fitness 1 + s among N, the next generation's count is binomial of N draws at p′ = (1 + s)p/(1 + s p), p = i/N,
// after which a proportion μ of the mutants and ν of the residents mutate. Without mutation the states 0 and N
// absorb and the fixation probabilities solve ρ = Pρ exactly (a linear system; fixation_probabilities()). Kimura's
// diffusion approximation (Kimura 1962, Genetics 47, 713) gives
//
//   ρ(p) = (1 − e^{−2 N s p})/(1 − e^{−2 N s}),
//
// with an error of order s at fixed N s, which the checks measure against the exact chain.
//
// Eigen's quasispecies (Eigen 1971; Eigen, McCaskill and Schuster 1989). Sequences of length L over an alphabet of
// a letters are copied with per-letter fidelity q = 1 − μ_bp; a master sequence replicates at A₀ and every other
// sequence at A₁, with superiority σ₀ = A₀/A₁ > 1. Writing Q₀ = q^L for the chance of an error-free copy, and
// neglecting back-mutation onto the master sequence (a flux of order a^{−L}), the master sequence's share obeys the
// logistic law ẏ₀ = y₀[(A₀Q₀ − A₁) − (A₀ − A₁)y₀], so
//
//   y₀* = (σ₀ Q₀ − 1)/(σ₀ − 1) when σ₀ Q₀ > 1, and 0 otherwise,  L < L_max = ln σ₀ / (−ln(1 − μ_bp)):
//
// the error threshold. On the single-peak landscape the sequences may be lumped exactly by their Hamming distance
// from the master sequence, the mutation kernel being invariant under the permutations of the letters' positions
// that fix it: hamming_class_kernel() gives that (L + 1) × (L + 1) kernel for a binary alphabet, whose eigenvalues
// are (1 − 2μ_bp)^k, k = 0 … L. Its Perron vector is the quasispecies with back-mutation included, which the checks
// hold the closed form to.
//
// Limits. Two types only (the general replicator on many types with a payoff matrix is nomos's for the social
// sciences, and is not here); no recombination, no spatial structure, no frequency-dependent fitness, and a
// constant population size. Eigen's threshold is stated for the single-peak landscape; neutral networks and
// Muller's ratchet are not modelled. Checks: tests/check_replicator.cpp.

#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>

namespace physis::statistical_mechanics {

// ---- two types in continuous time ---------------------------------------------------------------------------------------------

// ẋ = σ x(1 − x) − μ x + ν(1 − x): the first type's advantage σ (per unit time), its loss by mutation μ, and the
// reverse mutation ν.
struct ReplicatorMutator {
  double advantage = 0, mutation = 0, reverse = 0;

  double rate(double x) const { return advantage * x * (1 - x) - mutation * x + reverse * (1 - x); }

  // The exact solution at time t from x₀, for ν = 0.
  double solve(double x0, double t) const {
    if (!(x0 > 0 && x0 <= 1)) throw std::invalid_argument("physis::statistical_mechanics::ReplicatorMutator::solve: 0 < x₀ ≤ 1");
    if (reverse != 0) throw std::invalid_argument("physis::statistical_mechanics::ReplicatorMutator::solve: the closed form holds for no reverse mutation");
    if (!(t >= 0)) throw std::invalid_argument("physis::statistical_mechanics::ReplicatorMutator::solve: t ≥ 0");
    const double A = advantage - mutation, B = advantage;
    if (A == 0) return 1 / (1 / x0 + B * t);
    const double c = B / A;
    return 1 / (c + (1 / x0 - c) * std::exp(-A * t));
  }
  // The stationary frequency: 1 − μ/σ above the threshold σ > μ, else 0 (ν = 0); with ν > 0, the root in [0, 1].
  double stationary() const {
    if (reverse == 0) {
      const double A = advantage - mutation;
      return A > 0 ? A / advantage : 0.0;
    }
    if (advantage == 0) return reverse / (mutation + reverse);
    const double b = -(advantage - mutation - reverse), c = -reverse, a = advantage;
    const double disc = b * b - 4 * a * c;
    const double r1 = (-b + std::sqrt(disc)) / (2 * a), r2 = (-b - std::sqrt(disc)) / (2 * a);
    return r1 >= 0 && r1 <= 1 ? r1 : r2;
  }
  // The time at which x(t) = level, from x₀ (ν = 0); infinite when the level is never reached.
  double time_to_level(double x0, double level) const {
    if (!(level > 0 && level < 1) || !(x0 > 0 && x0 <= 1)) throw std::invalid_argument("physis::statistical_mechanics::ReplicatorMutator::time_to_level: 0 < level < 1, 0 < x₀ ≤ 1");
    const double A = advantage - mutation, B = advantage;
    if (A == 0) return (1 / level - 1 / x0) / B;
    const double c = B / A, num = 1 / level - c, den = 1 / x0 - c;
    if (!(num / den > 0)) return INFINITY;
    return -std::log(num / den) / A;
  }
  // The half-life of the first type: the time at which half of what it had is left.
  double half_life(double x0) const { return time_to_level(x0, x0 / 2); }
};

// ---- the Moran process --------------------------------------------------------------------------------------------------------

struct Moran {
  std::size_t population = 2;
  double fitness = 1;  // r, the mutant's fitness relative to the resident's

  void validate(const char* where) const {
    if (population < 2) throw std::invalid_argument(std::string(where) + ": a population of at least two");
    if (!(fitness > 0) || !std::isfinite(fitness)) throw std::invalid_argument(std::string(where) + ": a positive relative fitness");
  }
  double up_rate(std::size_t i) const {
    const double N = static_cast<double>(population), x = static_cast<double>(i);
    return fitness * x / (fitness * x + N - x) * (N - x) / N;
  }
  double down_rate(std::size_t i) const {
    const double N = static_cast<double>(population), x = static_cast<double>(i);
    return (N - x) / (fitness * x + N - x) * x / N;
  }
  // ρ_i = (1 − r^{−i})/(1 − r^{−N}); i/N when r = 1.
  double fixation_probability(std::size_t i) const {
    validate("physis::statistical_mechanics::Moran::fixation_probability");
    if (i > population) throw std::invalid_argument("physis::statistical_mechanics::Moran::fixation_probability: i ≤ N");
    const double N = static_cast<double>(population);
    if (std::fabs(fitness - 1) < 1e-12) return static_cast<double>(i) / N;
    const double u = 1 / fitness;
    return (1 - std::pow(u, static_cast<double>(i))) / (1 - std::pow(u, N));
  }
  // The chain as rates i → j on the states 0 … N (0 and N absorbing).
  calx::linalg::Matrix generator() const {
    validate("physis::statistical_mechanics::Moran::generator");
    calx::linalg::Matrix k(population + 1);
    for (std::size_t i = 1; i < population; i++) {
      k(i, i + 1) = up_rate(i);
      k(i, i - 1) = down_rate(i);
    }
    return k;
  }
};

// ---- the Wright–Fisher process ------------------------------------------------------------------------------------------------

struct WrightFisher {
  std::size_t population = 2;
  double selection = 0;  // s: the mutant's fitness is 1 + s
  double mutation = 0, reverse = 0;

  void validate(const char* where) const {
    if (population < 2) throw std::invalid_argument(std::string(where) + ": a population of at least two");
    if (!(selection > -1)) throw std::invalid_argument(std::string(where) + ": a selection coefficient above −1");
    if (!(mutation >= 0 && mutation <= 1) || !(reverse >= 0 && reverse <= 1)) throw std::invalid_argument(std::string(where) + ": mutation rates in [0, 1]");
  }
  // The frequency a parent generation of i mutants leaves to the binomial draw.
  double expected_frequency(std::size_t i) const {
    const double p = static_cast<double>(i) / static_cast<double>(population);
    const double after_selection = (1 + selection) * p / (1 + selection * p);
    return after_selection * (1 - mutation) + (1 - after_selection) * reverse;
  }
  // P(i → j), the binomial mass function.
  double transition(std::size_t i, std::size_t j) const {
    validate("physis::statistical_mechanics::WrightFisher::transition");
    const double N = static_cast<double>(population), x = static_cast<double>(j), q = expected_frequency(i);
    if (q <= 0) return j == 0 ? 1.0 : 0.0;
    if (q >= 1) return j == population ? 1.0 : 0.0;
    return std::exp(std::lgamma(N + 1) - std::lgamma(x + 1) - std::lgamma(N - x + 1) + x * std::log(q) + (N - x) * std::log1p(-q));
  }
  // The probability that the mutants fix, from each starting count, by solving ρ = Pρ with ρ₀ = 0, ρ_N = 1.
  // Mutation must be absent, or the states do not absorb.
  std::vector<double> fixation_probabilities() const {
    validate("physis::statistical_mechanics::WrightFisher::fixation_probabilities");
    if (mutation != 0 || reverse != 0) throw std::invalid_argument("physis::statistical_mechanics::WrightFisher::fixation_probabilities: no mutation, or no state absorbs");
    const std::size_t n = population - 1;  // the transient states 1 … N−1
    calx::linalg::Matrix A(n), b(n);
    for (std::size_t i = 1; i < population; i++) {
      A(i - 1, i - 1) = 1;
      for (std::size_t j = 1; j < population; j++) A(i - 1, j - 1) -= transition(i, j);
      b(i - 1, 0) = transition(i, population);
    }
    const calx::linalg::Matrix x = calx::linalg::solve(A, b);
    std::vector<double> rho(population + 1, 0.0);
    rho[population] = 1;
    for (std::size_t i = 1; i < population; i++) rho[i] = x(i - 1, 0);
    return rho;
  }
  // Kimura's diffusion approximation: (1 − e^{−2Nsp})/(1 − e^{−2Ns}); p for s = 0.
  double kimura_fixation(double p) const {
    validate("physis::statistical_mechanics::WrightFisher::kimura_fixation");
    if (!(p >= 0 && p <= 1)) throw std::invalid_argument("physis::statistical_mechanics::WrightFisher::kimura_fixation: a frequency in [0, 1]");
    const double a = 2 * static_cast<double>(population) * selection;
    if (std::fabs(a) < 1e-12) return p;
    return -std::expm1(-a * p) / -std::expm1(-a);
  }
};

// ---- Eigen's quasispecies -----------------------------------------------------------------------------------------------------

struct Quasispecies {
  double superiority = 2;  // σ₀ = A₀/A₁ > 1
  std::size_t length = 1;  // L letters
  double error_rate = 0;   // μ_bp per letter

  void validate(const char* where) const {
    if (!(superiority > 1)) throw std::invalid_argument(std::string(where) + ": a superiority above one");
    if (length == 0) throw std::invalid_argument(std::string(where) + ": a sequence of at least one letter");
    if (!(error_rate >= 0 && error_rate < 1)) throw std::invalid_argument(std::string(where) + ": an error rate in [0, 1)");
  }
  double error_free_copy() const {  // Q₀ = q^L
    validate("physis::statistical_mechanics::Quasispecies::error_free_copy");
    return std::pow(1 - error_rate, static_cast<double>(length));
  }
  // y₀* = (σ₀Q₀ − 1)/(σ₀ − 1) above the threshold, 0 below it (back-mutation neglected).
  double master_fraction() const {
    const double z = superiority * error_free_copy();
    return z > 1 ? (z - 1) / (superiority - 1) : 0.0;
  }
  bool above_threshold() const { return superiority * error_free_copy() > 1; }
  double critical_fidelity() const {  // q_crit = σ₀^{−1/L}
    validate("physis::statistical_mechanics::Quasispecies::critical_fidelity");
    return std::pow(superiority, -1.0 / static_cast<double>(length));
  }
  double max_length() const {  // L_max = ln σ₀ / (−ln(1 − μ_bp))
    validate("physis::statistical_mechanics::Quasispecies::max_length");
    if (error_rate == 0) return INFINITY;
    return std::log(superiority) / -std::log1p(-error_rate);
  }
  // The master sequence's share under the logistic law, from y₀ at time t (in units of 1/A₁).
  double master_fraction_at(double y0, double t) const {
    validate("physis::statistical_mechanics::Quasispecies::master_fraction_at");
    // ẏ = y[(σ₀Q₀ − 1) − (σ₀ − 1)y] in units of A₁: the logistic law of ReplicatorMutator with A = σ₀Q₀ − 1,
    // B = σ₀ − 1.
    const double A = superiority * error_free_copy() - 1, B = superiority - 1;
    if (A == 0) return 1 / (1 / y0 + B * t);
    const double c = B / A;
    return 1 / (c + (1 / y0 - c) * std::exp(-A * t));
  }
};

// The mutation kernel of a binary alphabet lumped onto Hamming classes: entry (j, k) is the probability that a
// sequence at distance k from the master sequence is copied into some sequence at distance j. Its rows in k sum to
// one over j, and its eigenvalues are (1 − 2μ)^k.
inline calx::linalg::Matrix hamming_class_kernel(std::size_t length, double error_rate) {
  if (length == 0) throw std::invalid_argument("physis::statistical_mechanics::hamming_class_kernel: at least one letter");
  if (!(error_rate >= 0 && error_rate <= 1)) throw std::invalid_argument("physis::statistical_mechanics::hamming_class_kernel: an error rate in [0, 1]");
  const std::size_t L = length;
  const double mu = error_rate, nu = 1 - error_rate;
  const auto log_binomial = [](std::size_t n, std::size_t k) {
    return std::lgamma(static_cast<double>(n) + 1) - std::lgamma(static_cast<double>(k) + 1) - std::lgamma(static_cast<double>(n - k) + 1);
  };
  const auto term = [&](std::size_t n, std::size_t k) {  // C(n, k) μ^k (1 − μ)^{n−k}
    if (k > n) return 0.0;
    if (mu == 0) return k == 0 ? 1.0 : 0.0;
    if (mu == 1) return k == n ? 1.0 : 0.0;
    return std::exp(log_binomial(n, k) + static_cast<double>(k) * std::log(mu) + static_cast<double>(n - k) * std::log(nu));
  };
  calx::linalg::Matrix P(L + 1);
  for (std::size_t k = 0; k <= L; k++)
    for (std::size_t i = 0; i <= k; i++)             // i of the k wrong letters are corrected
      for (std::size_t r = 0; r + k <= L; r++) {     // r of the L − k right letters are broken
        const std::size_t j = k - i + r;
        P(j, k) += term(k, i) * term(L - k, r);
      }
  return P;
}

}  // namespace physis::statistical_mechanics

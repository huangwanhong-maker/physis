// Checks of stochastic gene expression (gene_expression.hpp) against exact stationary laws, the master
// equation of the truncated chain, and Gillespie's method.
//
// - Hill regulation: activation and repression sum to one; the logarithmic gain of a repressing promoter at
//   x = K equals n α/(2(2α₀ + α)), held to a central difference of ln f against ln x.
// - The birth–death process: the stationary law of its truncated chain (m ≤ 80, λ = 6) is Poisson of mean λ,
//   with Fano factor exactly 1. The chain is solved by GTH (statistical_mechanics::stationary), which knows
//   nothing of the Poisson law.
// - The telegraph promoter (k_on = 1, k_off = 4, k_m = 20, γ_m = 1): the mean and the Fano factor of the
//   truncated chain's stationary law (m ≤ 120) agree with Peccoud and Ycart's closed forms; the law is
//   super-Poissonian (F = 11/3).
// - The bursty limit (α = 1, B = 5 at β = 2000): the chain's stationary law is the negative binomial of shape
//   α and scale B to 3 × 10⁻³, the limit's error being O(1/β) = 5 × 10⁻⁴; the negative binomial's mean and
//   variance agree with direct summation of its mass function, which sums to one.
// - The two-stage scheme: the algebraic protein Fano factor agrees with the moments of the generator
//   (Dynkin's formula on monomials) to rounding, on three parameter sets spanning κ = γ_p/γ_m from 1/20 to 5.
// - The constitutive limit (k_off → 0): the protein Fano factor tends to 1 + b/(1 + κ), the two-stage result
//   of Thattai and van Oudenshaarden (2001) and Paulsson (2004).
// - Gillespie's method on the telegraph network (ten keyed runs of 5000 mRNA lifetimes each, the counts
//   weighted by their holding times): the mean within 3% and the Fano factor within 8% of the closed forms,
//   which is the Monte Carlo error of about 2.5 × 10⁴ independent lifetimes.

#include <cmath>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/chemistry/gene_expression.hpp>
#include <physis/statistical_mechanics/master_equation.hpp>

using calx::verification::relative;
using calx::verification::Suite;
namespace pc = physis::chemistry;
namespace sm = physis::statistical_mechanics;

namespace {

// The mean and Fano factor of the transcript count under the stationary law of the (σ, m) chain.
std::pair<double, double> chain_moments(const pc::Telegraph& g, std::size_t m_max) {
  const auto pi = sm::stationary(g.generator(m_max));
  double mean = 0, second = 0, tail = 0;
  for (std::size_t m = 0; m <= m_max; m++) {
    const double p = pi[2 * m] + pi[2 * m + 1], x = static_cast<double>(m);
    mean += p * x, second += p * x * x;
    if (m + 1 == m_max) tail = p;
  }
  if (!(tail < 1e-12)) throw std::runtime_error("check_gene_expression: the truncation is too tight");
  return {mean, (second - mean * mean) / mean};
}

// The same for a birth–death process, written as a telegraph promoter that is always on.
std::vector<double> chain_law(const pc::Telegraph& g, std::size_t m_max) {
  const auto pi = sm::stationary(g.generator(m_max));
  std::vector<double> p(m_max + 1);
  for (std::size_t m = 0; m <= m_max; m++) p[m] = pi[2 * m] + pi[2 * m + 1];
  return p;
}

}  // namespace

int main() {
  Suite s;

  // ---- Hill regulation
  s.check("hill: activation and repression sum to one", pc::hill_activation(3.1, 2.0, 2.5) + pc::hill_repression(3.1, 2.0, 2.5) - 1, 1e-15);
  {
    const double a0 = 0.4, a = 9.0, K = 2.0, n = 2.0, h = 1e-5;
    const auto f = [&](double x) { return std::log(pc::hill_rate(x, a0, a, K, n, false)); };
    const double numeric = -(f(K * std::exp(h)) - f(K * std::exp(-h))) / (2 * h);
    s.check("hill: the repressor's gain at x = K", relative(pc::hill_repression_gain(K, a0, a, K, n), numeric), 1e-8);
    s.check("hill: the gain equals n α/(2(2α₀ + α))", relative(pc::hill_repression_gain(K, a0, a, K, n), n * a / (2 * (2 * a0 + a))), 1e-15);
  }

  // ---- the birth–death process: Poisson
  {
    const pc::Telegraph on{1e6, 1e-9, 6.0, 1.0};  // a promoter that is always on: a birth–death process at λ = 6
    const pc::BirthDeath bd{6.0, 1.0};
    const auto law = chain_law(on, 80);
    double worst = 0;
    for (std::size_t m = 0; m <= 80; m++) worst = std::max(worst, std::fabs(law[m] - bd.pmf(static_cast<long long>(m))));
    s.check("birth–death: the chain's stationary law is Poisson", worst, 1e-9);
    const auto [mean, fano] = chain_moments(on, 80);
    s.check("birth–death: its mean is k/γ", relative(mean, bd.mean()), 1e-9);
    s.check("birth–death: its Fano factor is 1", fano - 1, 1e-8);
  }

  // ---- the telegraph promoter
  {
    const pc::Telegraph g{1.0, 4.0, 20.0, 1.0};
    const auto [mean, fano] = chain_moments(g, 120);
    s.check("telegraph: the mean of the chain", relative(mean, g.mean()), 1e-10);
    s.check("telegraph: the Fano factor of the chain", relative(fano, g.fano()), 1e-10);
    s.check("telegraph: F = 1 + βμ/((α+β)(α+β+1)) = 11/3", relative(g.fano(), 11.0 / 3.0), 1e-15);
  }

  // ---- the bursty limit
  {
    const double beta = 2000, B = 5, alpha = 1;
    const pc::Telegraph g{alpha, beta, B * beta, 1.0};
    const auto law = chain_law(g, 200);
    const pc::NegativeBinomial nb = g.bursty_limit();
    double worst = 0, total = 0, m1 = 0, m2 = 0;
    for (std::size_t m = 0; m <= 200; m++) {
      const double q = nb.pmf(static_cast<long long>(m)), x = static_cast<double>(m);
      worst = std::max(worst, std::fabs(law[m] - q));
      total += q, m1 += q * x, m2 += q * x * x;
    }
    s.check("bursty: the chain's law is the negative binomial", worst, 3e-3);
    s.check("bursty: the negative binomial sums to one", total - 1, 1e-12);
    s.check("bursty: its mean is αB", relative(m1, nb.mean()), 1e-12);
    s.check("bursty: its variance is αB(1 + B)", relative(m2 - m1 * m1, nb.variance()), 1e-11);
    s.check("bursty: the chain's Fano factor tends to 1 + B", relative(chain_moments(g, 200).second, nb.fano()), 3e-3);
  }

  // ---- the two-stage scheme
  {
    const std::vector<pc::TwoStage> cases{{{1.0, 4.0, 20.0, 1.0}, 5.0, 0.5}, {{0.3, 0.7, 40.0, 2.0}, 1.5, 0.1}, {{5.0, 2.0, 6.0, 0.4}, 3.0, 2.0}};
    double worst_mean = 0, worst_fano = 0;
    for (const auto& c : cases) {
      const auto q = pc::two_stage_moments(c);
      worst_mean = std::max(worst_mean, relative(c.protein_mean(), q.p));
      worst_fano = std::max(worst_fano, relative(c.protein_fano(), q.protein_fano()));
      worst_fano = std::max(worst_fano, relative(c.promoter.fano(), q.mrna_fano()));
    }
    s.check("two-stage: the protein mean against the generator's moments", worst_mean, 1e-13);
    s.check("two-stage: the Fano factors against the generator's moments", worst_fano, 1e-12);
  }
  {  // the constitutive limit
    const pc::TwoStage c{{1e6, 1e-9, 20.0, 1.0}, 5.0, 0.5};
    const auto q = pc::two_stage_moments(c);
    s.check("two-stage: constitutive F_p = 1 + b/(1 + κ)", relative(q.protein_fano(), 1 + c.translational_burst() / (1 + c.decay_ratio())), 1e-5);
  }

  // ---- Gillespie's method
  {
    const pc::Telegraph g{1.0, 4.0, 20.0, 1.0};
    const auto net = g.network();
    double weight = 0, m1 = 0, m2 = 0;
    for (std::uint32_t run = 0; run < 10; run++) {
      calx::random::Stream rng(20261209, 8, run, 0);
      std::vector<double> times;
      std::vector<pc::State> states;
      pc::gillespie(net, {1, 0, 0}, 5000.0, rng, times, states);
      for (std::size_t i = 0; i + 1 < times.size(); i++) {
        const double dt = times[i + 1] - times[i], x = static_cast<double>(states[i][2]);
        if (times[i] < 20.0) continue;  // the chain's relaxation, twenty mRNA lifetimes
        weight += dt, m1 += dt * x, m2 += dt * x * x;
      }
    }
    const double mean = m1 / weight, fano = (m2 / weight - mean * mean) / mean;
    s.check("telegraph: Gillespie's mean", relative(mean, g.mean()), 0.03);
    s.check("telegraph: Gillespie's Fano factor", relative(fano, g.fano()), 0.08);
  }

  return s.done();
}

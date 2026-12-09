// Stochastic gene expression as a reaction scheme, with its exact stationary laws: the birth–death process,
// the two-state telegraph promoter, bursty expression, and Hill regulation.
//
// The scheme (Peccoud and Ycart 1995; Raj, Peskin, Tranchina, Vargas and Tyagi 2006; Shahrezaei and Swain 2008,
// Proc. Natl. Acad. Sci. 105, 17256). A promoter is a single copy that switches between an inactive state G₀ and
// an active state G₁ at rates k_on and k_off; the active promoter makes transcripts at k_m, each transcript is
// degraded at γ_m, translated at k_p, and each protein is degraded or diluted at γ_p:
//
//   G₀ ⇌ G₁ (k_on, k_off),   G₁ → G₁ + M (k_m),   M → ∅ (γ_m),   M → M + P (k_p),   P → ∅ (γ_p).
//
// The state is (σ, m, p) ∈ {0, 1} × ℕ × ℕ, σ the promoter's state and m, p the numbers of molecules; every rate is
// in s⁻¹ and every number is a count, not a concentration (the scheme is of one cell of fixed volume, so no volume
// enters the propensities). network() writes the scheme as a Network (kinetics.hpp), whose chain Gillespie's method
// samples; generator() writes the (σ, m) chain truncated at m ≤ m_max as a rate matrix for master_equation.hpp.
//
// Exact laws. A constitutive gene (no switching: k_on → ∞, or k_off = 0) is a birth–death process with the Poisson
// stationary law of mean λ = k_m/γ_m, so its Fano factor Var/mean is exactly 1 (Gillespie's chain with linear
// propensities; the classical result). With switching, the stationary law of m is Peccoud and Ycart's: its
// generating function is Kummer's ₁F₁(α; α + β; μ u) with α = k_on/γ_m, β = k_off/γ_m, μ = k_m/γ_m, and
//
//   ⟨m⟩ = α μ/(α + β) = p_on k_m/γ_m,   F_m = 1 + β μ/[(α + β)(α + β + 1)] > 1,
//
// so the law is strictly super-Poissonian whenever the promoter switches at a finite rate. In the bursty limit
// k_off ≫ k_on with the burst size B = k_m/k_off held fixed, the law is negative binomial with shape α and scale B:
// mean αB, variance αB(1 + B), Fano 1 + B (Raj et al. 2006; Shahrezaei and Swain 2008 for the protein's law, where
// the burst size is the translational b = k_p/γ_m and the frequency a = p_on k_m/γ_p).
//
// Moments of the whole scheme. Every propensity is affine in (σ, m, p) (σ² = σ, the promoter being one copy), so
// Dynkin's formula on the monomials σ, m, p, σm, m², σp, mp, p² closes exactly, and the stationary moments follow
// one from the next (derived here from the generator of kinetics.hpp):
//
//   ⟨σ⟩ = k_on/(k_on + k_off),  ⟨m⟩ = k_m⟨σ⟩/γ_m,  ⟨p⟩ = k_p⟨m⟩/γ_p,
//   ⟨σm⟩ = (k_on⟨m⟩ + k_m⟨σ⟩)/(k_on + k_off + γ_m),   ⟨m²⟩ = (2k_m⟨σm⟩ + k_m⟨σ⟩ + γ_m⟨m⟩)/(2γ_m),
//   ⟨σp⟩ = (k_on⟨p⟩ + k_p⟨σm⟩)/(k_on + k_off + γ_p),   ⟨mp⟩ = (k_m⟨σp⟩ + k_p⟨m²⟩)/(γ_m + γ_p),
//   ⟨p²⟩ = (2k_p⟨mp⟩ + k_p⟨m⟩ + γ_p⟨p⟩)/(2γ_p).
//
// two_stage_moments() returns them; protein_fano() returns the algebraic form of the protein's Fano factor, which
// the checks hold to them.
//
// Hill regulation (Hill 1910; Monod, Wyman and Changeux 1965 for the cooperativity it stands for). A regulated
// promoter's rate is α₀ + α (x/K)ⁿ/(1 + (x/K)ⁿ) for an activator and α₀ + α/(1 + (x/K)ⁿ) for a repressor, with
// α₀ the basal rate, α the regulated amplitude, K the half-maximal concentration and n the cooperativity. The
// logarithmic gain |∂ ln f/∂ ln x| at x = K is n α/(2(2α₀ + α)) for a repressor, the steepness a cascade of gates
// needs to restore its signal.
//
// Limits. One gene copy, no cell cycle, no partitioning at division (γ_p stands for dilution as a first-order
// loss), no extrinsic noise shared between genes, no delay from elongation, and mass-action translation (a
// transcript's ribosomes are not modelled). Mature protein folding is not distinguished from translation. The
// truncated generator is dense: a few thousand states at most. Checks: tests/check_gene_expression.cpp.

#pragma once

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>

#include "kinetics.hpp"

namespace physis::chemistry {

// ---- Hill regulation ----------------------------------------------------------------------------------------------------------

inline void check_hill(double K, double n, const char* where) {
  if (!(K > 0 && std::isfinite(K)) || !(n > 0 && std::isfinite(n))) throw std::invalid_argument(std::string(where) + ": a threshold K > 0 and a cooperativity n > 0");
}

// (x/K)ⁿ/(1 + (x/K)ⁿ).
inline double hill_activation(double x, double K, double n) {
  check_hill(K, n, "physis::chemistry::hill_activation");
  if (!(x >= 0)) throw std::invalid_argument("physis::chemistry::hill_activation: a concentration x ≥ 0");
  const double y = std::pow(x / K, n);
  return y / (1 + y);
}

// 1/(1 + (x/K)ⁿ).
inline double hill_repression(double x, double K, double n) { return 1 - hill_activation(x, K, n); }

// A promoter's rate: basal + amplitude · (activation or repression).
inline double hill_rate(double x, double basal, double amplitude, double K, double n, bool activating) {
  if (!(basal >= 0) || !(amplitude >= 0)) throw std::invalid_argument("physis::chemistry::hill_rate: a basal rate and an amplitude ≥ 0");
  return basal + amplitude * (activating ? hill_activation(x, K, n) : hill_repression(x, K, n));
}

// |∂ ln f/∂ ln x| of a repressing promoter at x: n α (x/K)ⁿ/[(1 + (x/K)ⁿ)(α₀(1 + (x/K)ⁿ) + α)]; at x = K,
// n α/(2(2α₀ + α)).
inline double hill_repression_gain(double x, double basal, double amplitude, double K, double n) {
  check_hill(K, n, "physis::chemistry::hill_repression_gain");
  const double y = std::pow(x / K, n);
  return n * amplitude * y / ((1 + y) * (basal * (1 + y) + amplitude));
}

// ---- the stationary laws ------------------------------------------------------------------------------------------------------

// A birth–death process with birth rate k and first-order death rate γ: Poisson of mean k/γ.
struct BirthDeath {
  double k = 1, gamma = 1;

  double mean() const { return k / gamma; }
  double variance() const { return mean(); }
  double fano() const { return 1.0; }
  // e^{−λ} λᵐ/m!, computed in logarithms.
  double pmf(long long m) const {
    if (m < 0) return 0;
    const double lambda = mean();
    return std::exp(-lambda + static_cast<double>(m) * std::log(lambda) - std::lgamma(static_cast<double>(m) + 1));
  }
};

// The negative binomial law of shape a and scale b: the bursty limit of the telegraph promoter.
struct NegativeBinomial {
  double a = 1, b = 1;  // a bursts per lifetime of the product, b molecules a burst

  double mean() const { return a * b; }
  double variance() const { return a * b * (1 + b); }
  double fano() const { return 1 + b; }
  double pmf(long long m) const {
    if (m < 0) return 0;
    const double x = static_cast<double>(m);
    return std::exp(std::lgamma(a + x) - std::lgamma(a) - std::lgamma(x + 1) - a * std::log1p(b) + x * (std::log(b) - std::log1p(b)));
  }
};

// The two-state telegraph promoter and its transcripts.
struct Telegraph {
  double k_on = 1, k_off = 1, k_m = 1, gamma_m = 1;

  void validate(const char* where) const {
    if (!(k_on > 0) || !(k_off > 0) || !(k_m > 0) || !(gamma_m > 0)) throw std::invalid_argument(std::string(where) + ": every rate positive");
  }
  double active_fraction() const { return k_on / (k_on + k_off); }  // p_on
  double alpha() const { return k_on / gamma_m; }                   // α = k_on/γ_m
  double beta() const { return k_off / gamma_m; }                   // β = k_off/γ_m
  double scale() const { return k_m / gamma_m; }                    // μ = k_m/γ_m
  double burst_size() const { return k_m / k_off; }                 // B = μ/β, transcripts per burst
  double mean() const {
    validate("physis::chemistry::Telegraph::mean");
    return alpha() * scale() / (alpha() + beta());
  }
  double fano() const {
    validate("physis::chemistry::Telegraph::fano");
    const double a = alpha(), b = beta();
    return 1 + b * scale() / ((a + b) * (a + b + 1));
  }
  double variance() const { return fano() * mean(); }
  // The bursty limit, k_off ≫ k_on at fixed burst size.
  NegativeBinomial bursty_limit() const { return {alpha(), burst_size()}; }

  // G₀ ⇌ G₁, G₁ → G₁ + M, M → ∅, with one promoter: n = (G₀, G₁, M), G₀ + G₁ = 1.
  Network network() const {
    validate("physis::chemistry::Telegraph::network");
    Network net;
    net.species = {"G0", "G1", "M"};
    net.add("activation", {{"G0", 1}}, {{"G1", 1}}, rational_rate(k_on));
    net.add("inactivation", {{"G1", 1}}, {{"G0", 1}}, rational_rate(k_off));
    net.add("transcription", {{"G1", 1}}, {{"G1", 1}, {"M", 1}}, rational_rate(k_m));
    net.add("decay", {{"M", 1}}, {}, rational_rate(gamma_m));
    return net;
  }

  // The (σ, m) chain truncated at m ≤ m_max, as rates i → j with the state (σ, m) at index 2m + σ.
  // Transcription out of m = m_max is dropped: the truncation's error is the law's tail above m_max.
  calx::linalg::Matrix generator(std::size_t m_max) const {
    validate("physis::chemistry::Telegraph::generator");
    const std::size_t n = 2 * (m_max + 1);
    calx::linalg::Matrix k(n);
    const auto at = [](std::size_t m, int s) { return 2 * m + static_cast<std::size_t>(s); };
    for (std::size_t m = 0; m <= m_max; m++) {
      k(at(m, 0), at(m, 1)) = k_on;
      k(at(m, 1), at(m, 0)) = k_off;
      if (m < m_max) k(at(m, 1), at(m + 1, 1)) = k_m;
      if (m > 0) {
        k(at(m, 0), at(m - 1, 0)) = gamma_m * static_cast<double>(m);
        k(at(m, 1), at(m - 1, 1)) = gamma_m * static_cast<double>(m);
      }
    }
    return k;
  }

 private:
  // A rate as an exact rational, to the nearest 10⁻⁹ s⁻¹, for the Network's exact arithmetic.
  static Rational rational_rate(double x) {
    const long long den = 1000000000;
    return Rational(Integer(static_cast<long long>(std::llround(x * static_cast<double>(den)))), Integer(den));
  }
};

// The telegraph promoter with translation: the two-stage scheme.
struct TwoStage {
  Telegraph promoter;
  double k_p = 1, gamma_p = 1;

  double translational_burst() const { return k_p / promoter.gamma_m; }     // b = k_p/γ_m, proteins per transcript
  double decay_ratio() const { return gamma_p / promoter.gamma_m; }         // κ = γ_p/γ_m
  double burst_frequency() const { return promoter.active_fraction() * promoter.k_m / gamma_p; }  // a = p_on k_m/γ_p
  double protein_mean() const { return k_p * promoter.mean() / gamma_p; }

  // The algebraic protein Fano factor of the two-stage telegraph scheme: 1 + b/(1 + κ) +
  // b β μ (α + β + 1 + κ)/[(1 + κ)(α + β)(α + β + 1)(α + β + κ)].
  double protein_fano() const {
    promoter.validate("physis::chemistry::TwoStage::protein_fano");
    if (!(k_p > 0) || !(gamma_p > 0)) throw std::invalid_argument("physis::chemistry::TwoStage::protein_fano: k_p > 0 and γ_p > 0");
    const double a = promoter.alpha(), b = promoter.beta(), mu = promoter.scale();
    const double btr = translational_burst(), kappa = decay_ratio();
    return 1 + btr / (1 + kappa) + btr * b * mu * (a + b + 1 + kappa) / ((1 + kappa) * (a + b) * (a + b + 1) * (a + b + kappa));
  }
  // The Shahrezaei–Swain limit: a bursts of mean size b, negative binomial, Fano 1 + b.
  NegativeBinomial bursty_limit() const { return {burst_frequency(), translational_burst()}; }

  Network network() const {
    Network net = promoter.network();
    net.species.push_back("P");
    net.add("translation", {{"M", 1}}, {{"M", 1}, {"P", 1}}, Rational(Integer(static_cast<long long>(std::llround(k_p * 1e9))), Integer(1000000000)));
    net.add("dilution", {{"P", 1}}, {}, Rational(Integer(static_cast<long long>(std::llround(gamma_p * 1e9))), Integer(1000000000)));
    return net;
  }
};

// The stationary moments of the two-stage scheme, from Dynkin's formula on monomials of degree at most two.
struct TwoStageMoments {
  double sigma = 0, m = 0, p = 0;        // ⟨σ⟩, ⟨m⟩, ⟨p⟩
  double sigma_m = 0, m2 = 0;            // ⟨σm⟩, ⟨m²⟩
  double sigma_p = 0, mp = 0, p2 = 0;    // ⟨σp⟩, ⟨mp⟩, ⟨p²⟩

  double mrna_variance() const { return m2 - m * m; }
  double protein_variance() const { return p2 - p * p; }
  double mrna_fano() const { return mrna_variance() / m; }
  double protein_fano() const { return protein_variance() / p; }
};

inline TwoStageMoments two_stage_moments(const TwoStage& s) {
  s.promoter.validate("physis::chemistry::two_stage_moments");
  if (!(s.k_p > 0) || !(s.gamma_p > 0)) throw std::invalid_argument("physis::chemistry::two_stage_moments: k_p > 0 and γ_p > 0");
  const double kon = s.promoter.k_on, koff = s.promoter.k_off, km = s.promoter.k_m, gm = s.promoter.gamma_m;
  const double kp = s.k_p, gp = s.gamma_p;
  TwoStageMoments q;
  q.sigma = kon / (kon + koff);
  q.m = km * q.sigma / gm;
  q.p = kp * q.m / gp;
  q.sigma_m = (kon * q.m + km * q.sigma) / (kon + koff + gm);
  q.m2 = (2 * km * q.sigma_m + km * q.sigma + gm * q.m) / (2 * gm);
  q.sigma_p = (kon * q.p + kp * q.sigma_m) / (kon + koff + gp);
  q.mp = (km * q.sigma_p + kp * q.m2) / (gm + gp);
  q.p2 = (2 * kp * q.mp + kp * q.m + gp * q.p) / (2 * gp);
  return q;
}

}  // namespace physis::chemistry

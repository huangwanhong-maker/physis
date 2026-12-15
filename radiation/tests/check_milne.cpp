// Checks of Milne's problem, the grey atmosphere (milne.hpp), and of σ (black_body.hpp).
//
// - σ = 2π⁵k⁴/(15h³c²) against CODATA 2018's 5.670374419 × 10⁻⁸ W m⁻² K⁻⁴.
// - Hopf's constant α₂/α₁ against an integral that does not use H (attributed to Placzek), computed here.
// - Hopf's function (5): q(0) = 1/√3; the light that the temperatures (1) send out of the surface equals (2) at
//   every μ, through the identity μ + q(∞) − (1/(2√3)) ∫ R(ν) ν/(μ + ν) dν = H(μ)/√3 and once directly, as the
//   Laplace transform of q(τ); q at seven depths against mpmath; q rising to q(∞).
// - The surface: T(0) = (√3/4)^{1/4} T_eff, Eddington's 2^{−1/4} T_eff; the flux leaving it is σT_eff⁴.
// - The limb: H(μ)/H(1) and Eddington's (2 + 3μ)/5 at the limb; the quadratic law of (7) against mpmath, and its
//   residual orthogonal to (1 − μ) and (1 − μ)² over the disc, by quadrature apart from (7).
// - Refusals: a negative depth, a cosine outside [0, 1], a temperature that is not positive.

#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/verification/check.hpp>
#include <physis/radiation/milne.hpp>

namespace pr = physis::radiation;
namespace cq = calx::quadrature;

namespace {

template <class F>
bool throws(F&& f) {
  try {
    f();
  } catch (const std::domain_error&) {
    return true;
  }
  return false;
}

// 3/θ² − 1/(1 − θ cot θ). Below θ = 1/4, 1 − θ cot θ = Σ_k 2^{2k}|B_{2k}| θ^{2k}/(2k)! = θ²/3 · (1 + s), so that the
// difference is (3/θ²) s/(1 + s) with no cancellation; above it, in long double.
double placzek_integrand(double theta) {
  if (theta < 0.25) {
    const double t2 = theta * theta;
    // s/θ² = 3 Σ_{k≥2} c_k θ^{2k−4}, c_k = 2^{2k}|B_{2k}|/(2k)!: 1/45, 2/945, 1/4725, 2/93555, 1382/638512875, 4/18243225.
    const double c[] = {1.0 / 45, 2.0 / 945, 1.0 / 4725, 2.0 / 93555, 1382.0 / 638512875, 4.0 / 18243225};
    double sum = 0, p = 1;
    for (double ck : c) {
      sum += ck * p;
      p *= t2;
    }
    const double s_over = 3 * sum;  // s/θ²
    return 3 * s_over / (1 + s_over * t2);
  }
  const long double t = theta;
  return static_cast<double>(3 / (t * t) - 1 / (1 - t * std::cos(t) / std::sin(t)));
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const double qinf = pr::hopf_constant();

  s.check("milne: σ = 2π⁵k⁴/(15h³c²) is CODATA 2018's 5.670374419e-8 (relative)", pr::stefan_boltzmann / 5.670374419e-8 - 1, 1e-9);

  {  // Hopf's constant, two ways.
    const double integral = cq::integrate(placzek_integrand, 0, std::numbers::pi / 2, 1e-16, 1e-14, 2000).value;
    const double placzek = 6 / (std::numbers::pi * std::numbers::pi) + integral / std::numbers::pi;
    s.check("milne: q(∞) = α₂/α₁ equals 6/π² + (1/π)∫(3/θ² − 1/(1 − θ cot θ)) dθ (relative)", qinf / placzek - 1, 1e-13);
    s.check("milne: q(∞) is 0.710446089598763", qinf - 0.710446089598763, 1e-14);
  }

  {  // Hopf's function at the surface, and through the light it sends out.
    s.check("milne: q(0) = 1/√3 by (5)", pr::hopf_function(0) - 1 / std::numbers::sqrt3, 1e-13);
    double worst = 0;
    for (double mu : {0.02, 0.2, 0.5, 0.8, 1.0}) {
      const auto f = [&](double nu) { return pr::detail::hopf_weight(nu) * nu / (mu + nu); };
      const double i = cq::integrate(f, 0, 0.1, 1e-16, 1e-13, 2000).value + cq::integrate(f, 0.1, 1, 1e-16, 1e-13, 2000).value;
      worst = std::max(worst, std::fabs((mu + qinf - i / (2 * std::numbers::sqrt3)) / (pr::h_function(mu) / std::numbers::sqrt3) - 1));
    }
    s.check("milne: μ + (1/μ)∫q(t)e^{−t/μ}dt = H(μ)/√3, the emergent light of (1) is (2), five μ (relative)", worst, 1e-12);
    // Once with Hopf's function itself: (1/μ) ∫₀^∞ q(t) e^{−t/μ} dt at μ = 1/2, in t = μ v, v ∈ [0, 40]. Each q(t) is an
    // adaptive quadrature whose panels move with t, so q is smooth only to about 10⁻¹⁴: the outer tolerance is looser.
    const double mu = 0.5;
    const auto g = [&](double v) { return pr::hopf_function(mu * v) * std::exp(-v); };
    const double laplace = cq::integrate(g, 0, 2, 1e-12, 1e-10, 100).value + cq::integrate(g, 2, 40, 1e-12, 1e-10, 100).value;
    s.check("milne: the same at μ = 1/2 from q(τ) itself (relative)", (mu + laplace) / (pr::h_function(mu) / std::numbers::sqrt3) - 1, 1e-10);
  }

  {  // mpmath.
    std::ifstream in(PHYSIS_RADIATION_FIXTURES "/grey-reference.txt");
    std::string line;
    int q_rows = 0, l_rows = 0;
    double worst_q = 0, du1 = 1, du2 = 1;
    const auto law = pr::grey_quadratic_limb_law();
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      std::string tag;
      ls >> tag;
      if (tag == "hopf") {
        double tau, q;
        ls >> tau >> q;
        worst_q = std::max(worst_q, std::fabs(pr::hopf_function(tau) / q - 1));
        q_rows++;
      } else if (tag == "quadratic") {
        double u1, u2;
        ls >> u1 >> u2;
        du1 = law.u1 - u1;
        du2 = law.u2 - u2;
        l_rows++;
      }
    }
    if (!s.require("milne: the seven values of q and the quadratic law from mpmath are there", q_rows == 7 && l_rows == 1)) return s.done();
    s.check("milne: q(τ) against mpmath, 0 ≤ τ ≤ 5 (relative)", worst_q, 1e-12);
    s.check("milne: the quadratic law's u₁ against mpmath", du1, 1e-11);
    s.check("milne: the quadratic law's u₂ against mpmath", du2, 1e-11);
  }

  {  // q rises to q(∞).
    bool rising = true;
    double last = pr::hopf_function(0);
    for (double tau : {0.001, 0.01, 0.05, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0}) {
      const double q = pr::hopf_function(tau);
      rising = rising && q > last && q < qinf;
      last = q;
    }
    s.require("milne: q rises with τ and stays below q(∞)", rising);
    s.check("milne: q(30) is q(∞)", pr::hopf_function(30) - qinf, 1e-14);
  }

  {  // The surface.
    const double teff = 5000;
    s.check("milne: T(0) = (√3/4)^{1/4} T_eff (relative)", pr::grey_temperature(0, teff) / (teff * std::pow(std::numbers::sqrt3 / 4, 0.25)) - 1, 1e-13);
    s.check("milne: Eddington's T(0) = 2^{−1/4} T_eff (relative)", pr::eddington_temperature(0, teff) / (teff * std::pow(2.0, -0.25)) - 1, 1e-15);
    s.require("milne: the grey surface is cooler than Eddington's, and the deep atmosphere hotter",
              pr::grey_temperature(0, teff) < pr::eddington_temperature(0, teff) && pr::grey_temperature(2, teff) > pr::eddington_temperature(2, teff));
    const auto flux = [&](double mu) { return 2 * std::numbers::pi * pr::grey_emergent_intensity(mu, teff) * mu; };
    const double f = cq::integrate(flux, 0, 0.1, 1e-16, 1e-13, 2000).value + cq::integrate(flux, 0.1, 1, 1e-16, 1e-13, 2000).value;
    s.check("milne: the flux leaving the surface is σT_eff⁴ (relative)", f / (pr::stefan_boltzmann * std::pow(teff, 4)) - 1, 1e-12);
    s.check("milne: σT⁴/π is the black body's intensity (relative)", pr::black_body_intensity(teff) / (pr::stefan_boltzmann * std::pow(teff, 4) / std::numbers::pi) - 1, 1e-15);
  }

  {  // The limb.
    s.check("milne: at the limb H(0)/H(1) = 1/H(1) = 0.343905… (relative)", pr::grey_limb_darkening(0) * 2.9078105290786057 - 1, 1e-13);
    s.check("milne: Eddington's limb is 2/5", pr::eddington_limb_darkening(0) - 0.4, 1e-16);
    s.check("milne: both are 1 at the centre", std::fabs(pr::grey_limb_darkening(1) - 1) + std::fabs(pr::eddington_limb_darkening(1) - 1), 1e-15);
    const auto law = pr::grey_quadratic_limb_law();
    double worst = 0;
    for (int k : {1, 2}) {
      const auto r = [&](double mu) { return (pr::grey_limb_darkening(mu) - law(mu)) * std::pow(1 - mu, k) * mu; };
      worst = std::max(worst, std::fabs(cq::integrate(r, 0, 0.1, 1e-16, 1e-13, 2000).value + cq::integrate(r, 0.1, 1, 1e-16, 1e-13, 2000).value));
    }
    s.check("milne: the quadratic law's residual is orthogonal to (1 − μ) and (1 − μ)² over the disc", worst, 1e-13);
  }

  s.require("milne: a negative depth is refused", throws([] { pr::hopf_function(-1e-3); }));
  s.require("milne: a cosine above 1 is refused", throws([] { pr::grey_limb_darkening(1.01); }));
  s.require("milne: a negative cosine is refused", throws([] { pr::grey_emergent_intensity(-0.1, 5000); }));
  s.require("milne: an effective temperature of 0 is refused", throws([] { pr::grey_temperature(1, 0); }));
  s.require("milne: a negative temperature is refused", throws([] { pr::black_body_intensity(-1); }));
  return s.done();
}

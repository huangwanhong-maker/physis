// Checks of Chandrasekhar's H-function for isotropic scattering (h_function.hpp).
//
// - H(μ; ϖ₀) at nine μ from 10⁻³ to 10 and five albedos from 1 to 0.1, against mpmath's tanh-sinh quadrature of
//   the explicit integral at 25 digits (tests/make_fixtures.py).
// - H against the integral equation it solves, which the header does not use, at fifteen (μ, ϖ₀).
// - The moments: α₀ = (2/ϖ₀)(1 − √(1 − ϖ₀)) at five albedos, α₁ = 2/√3 in conservative scattering, and α₁, α₂, α₃
//   against mpmath.
// - The weak limit: H(μ) = 1 + (ϖ₀/2) μ ln((1 + μ)/μ) + O(ϖ₀²), from one step of the integral equation.
// - H(0) = 1, H(μ) − 1 = O(μ ln μ), and H rising with μ.
// - Refusals: an albedo outside (0, 1], a negative μ, a negative order.

#include <cmath>
#include <fstream>
#include <numbers>
#include <sstream>
#include <string>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/verification/check.hpp>
#include <physis/radiation/h_function.hpp>

namespace pr = physis::radiation;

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

}  // namespace

int main() {
  calx::verification::Suite s;

  {  // mpmath.
    std::ifstream in(PHYSIS_RADIATION_FIXTURES "/grey-reference.txt");
    std::string line;
    int h_rows = 0, m_rows = 0;
    double worst_h = 0, worst_m = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      std::string tag;
      ls >> tag;
      if (tag == "H") {
        double w, mu, h;
        ls >> w >> mu >> h;
        worst_h = std::max(worst_h, std::fabs(pr::h_function(mu, w) / h - 1));
        h_rows++;
      } else if (tag == "moment") {
        int n;
        double a;
        ls >> n >> a;
        worst_m = std::max(worst_m, std::fabs(pr::h_moment(n, 1.0) / a - 1));
        m_rows++;
      }
    }
    if (!s.require("h: the 45 values of H and 4 moments from mpmath are there", h_rows == 45 && m_rows == 4)) return s.done();
    s.check("h: H(μ; ϖ₀) against mpmath, 10⁻³ ≤ μ ≤ 10, 0.1 ≤ ϖ₀ ≤ 1 (relative)", worst_h, 1e-13);
    s.check("h: α₀, …, α₃ at ϖ₀ = 1 against mpmath (relative)", worst_m, 1e-13);
  }

  {  // The integral equation (1), with its integral taken afresh.
    double worst = 0;
    for (double w : {1.0, 0.9, 0.3})
      for (double mu : {0.02, 0.3, 0.7, 1.0, 3.0}) {
        const auto f = [&](double m) { return pr::h_function(m, w) / (mu + m); };
        const double i = calx::quadrature::integrate(f, 0, 0.1, 1e-16, 1e-13, 2000).value + calx::quadrature::integrate(f, 0.1, 1, 1e-16, 1e-13, 2000).value;
        const double h = pr::h_function(mu, w);
        worst = std::max(worst, std::fabs((1 + mu * h * (w / 2) * i) / h - 1));
      }
    s.check("h: H = 1 + μ H ∫₀¹ (ϖ₀/2) H(μ′)/(μ + μ′) dμ′ at 15 (μ, ϖ₀) (relative)", worst, 1e-12);
  }

  {  // The moments.
    double worst = 0;
    for (double w : {1.0, 0.999, 0.9, 0.5, 0.1}) worst = std::max(worst, std::fabs(pr::h_moment(0, w) / (2 / w * (1 - std::sqrt(1 - w))) - 1));
    s.check("h: α₀ = (2/ϖ₀)(1 − √(1 − ϖ₀)) at five albedos (relative)", worst, 1e-13);
    s.check("h: α₁ = 2/√3 in conservative scattering (relative)", pr::h_moment(1, 1.0) / (2 / std::numbers::sqrt3) - 1, 1e-13);
  }

  {  // The weak limit.
    const double w = 1e-6;
    double worst = 0;
    for (double mu : {0.1, 0.5, 1.0, 4.0}) {
      const double first = w / 2 * mu * std::log((1 + mu) / mu);
      worst = std::max(worst, std::fabs((pr::h_function(mu, w) - 1) / first - 1));
    }
    s.check("h: H − 1 = (ϖ₀/2) μ ln((1 + μ)/μ) to first order, ϖ₀ = 10⁻⁶ (relative)", worst, 1e-5);
  }

  {  // Behaviour at 0 and monotony.
    s.require("h: H(0) = 1", pr::h_function(0.0, 1.0) == 1.0);
    const double mu = 1e-8;
    s.check("h: H(10⁻⁸) − 1 is of the order of μ ln(1/μ)", (pr::h_function(mu, 1.0) - 1) / (mu * std::log(1 / mu)) - 0.5, 0.5);
    bool rising = true;
    double last = 1;
    for (int i = 1; i <= 100; ++i) {
      const double h = pr::h_function(0.03 * i, 1.0);
      rising = rising && h > last;
      last = h;
    }
    s.require("h: H rises with μ on 0 < μ ≤ 3", rising);
  }

  s.require("h: an albedo of 0 is refused", throws([] { pr::h_function(0.5, 0.0); }));
  s.require("h: an albedo above 1 is refused", throws([] { pr::h_function(0.5, 1.5); }));
  s.require("h: an albedo that is not a number is refused", throws([] { pr::h_function(0.5, std::nan("")); }));
  s.require("h: a negative μ is refused", throws([] { pr::h_function(-0.1, 1.0); }));
  s.require("h: a negative order is refused", throws([] { pr::h_moment(-1, 1.0); }));
  return s.done();
}

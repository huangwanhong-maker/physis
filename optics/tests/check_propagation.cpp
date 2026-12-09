// Checks of scalar diffraction, lenses, the 4f system and the fibre's split step (propagation.hpp).
//
// - A slit of whole cells has the far field a·sinc(qa/2): zero at sin θ = mλ/a (m = 1, 2, 3) to 10⁻¹⁴ of the
//   peak, and its first side lobe 0.0471904 of the peak intensity (the maximum of (sin x/x)² at tan x = x), to 10⁻⁶.
// - A Gaussian beam e^{−x²/w₀²} (w₀ = 10λ) propagated by the angular spectrum: its intensity variance is exactly
//   w₀²/4 + z²⟨(k_x/k_z)²⟩, the average taken over its spectrum by adaptive quadrature (an independent method), to
//   10⁻⁹ relative; and the paraxial law w(z) = w₀√(1 + (z/z_R)²), z_R = πw₀²/λ, within 10⁻³ (the non-paraxial
//   correction 3/(kw₀)² ≈ 8·10⁻⁴ of the variance at 3z_R); its power is conserved to 10⁻¹².
// - In two dimensions (256 × 256): the same beam's power conserved to 10⁻¹², each axis's variance on the paraxial law
//   within 10⁻³.
// - An evanescent mode cos(k_x x), k_x = 1.5k, decays exactly as e^{−z√(k_x² − k²)} (10⁻¹²).
// - Talbot: a grating 1 + ½cos(2πx/d) (d = 8λ) revives exactly at z = 2π/(k − k_z,1) (10⁻¹²) and stands shifted by
//   half a period at half that distance; that distance is the paraxial Talbot length 2d²/λ times 1 − (λ/d)²/4 to
//   within (λ/d)⁴/8.
// - Fresnel against the angular spectrum: their phase difference is within the bound (πz/4λ)ρ⁴/(1 − ρ²) for
//   ρ ≤ 0.6, and a paraxial Gaussian propagated by both agrees to 10⁻⁴.
// - A thin lens (f = 10 mm) focuses a collimated Gaussian to the waist λf/(πw₀)·√(1 + 15k²w₀⁸/(256f⁶)) within
//   2·10⁻³ (the residual non-paraxial terms, of order (w₀/f)²): the square root is the spherical aberration that the
//   paraxial lens phase meets under exact propagation, W = kx⁴/(8f³), whose gradient adds to the pupil's spectral
//   variance; it widens the waist by 1.8% at w₀ = 0.5 mm and by 10⁻⁵ at 0.2 mm.
// - The 4f system images u(x) to −i u(−x) (one dimension) and −u(−x, −y) (two) to 10⁻¹²; a pupil passing only the
//   zeroth order turns a cosine grating into a uniform field to 10⁻¹².
// - The fibre: the fundamental soliton keeps its shape and its phase γP₀z/2 over five dispersion lengths to 10⁻³ with
//   2000 steps, its error falls fourfold as the step halves (second order, 4 ± 0.4), its energy is conserved to 10⁻¹²;
//   a Gaussian pulse under dispersion alone broadens as T₀√(1 + (z/L_D)²) to 10⁻⁹.

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/verification/check.hpp>
#include <physis/optics/propagation.hpp>

namespace po = physis::optics;
using C = std::complex<double>;
constexpr double pi = std::numbers::pi;

int main() {
  calx::verification::Suite s;
  const double lambda = 0.5e-6, k = 2 * pi / lambda;

  {  // The slit's far field.
    const double dx = 0.1e-6;
    const std::size_t n = 2048, cells = 200;  // a = 20 µm
    const double a = cells * dx;
    po::Field u(n, 0);
    for (std::size_t j = n / 2 - cells / 2; j < n / 2 + cells / 2; j++) u[j] = 1;
    const double peak = std::abs(po::far_field(u, dx, 0));
    double worst = 0;
    for (int m = 1; m <= 3; m++) worst = std::max(worst, std::abs(po::far_field(u, dx, k * m * lambda / a)) / peak);
    s.check("diffraction: the slit's far field vanishes at sin θ = mλ/a", worst, 1e-14);
    // The first side lobe: (sin x/x)² at the root of tan x = x near 4.4934.
    double x = 4.49;
    for (int it = 0; it < 50; it++) x -= (std::tan(x) - x) / (1 / (std::cos(x) * std::cos(x)) - 1);
    const double lobe = std::norm(po::far_field(u, dx, 2 * x / a)) / (peak * peak);
    s.check("diffraction: the slit's first side lobe is 0.0471904 of the peak", lobe - 0.0471904, 1e-6);
  }

  {  // A Gaussian beam by the angular spectrum.
    const double w0 = 10 * lambda, dx = 0.1e-6, zr = pi * w0 * w0 / lambda, z = 3 * zr;
    const std::size_t n = 8192;
    const auto x = po::positions(n, dx);
    po::Field u(n);
    for (std::size_t j = 0; j < n; j++) u[j] = std::exp(-x[j] * x[j] / (w0 * w0));
    const auto v = po::angular_spectrum(u, dx, lambda, z);
    // |Ã(k_x)|² ∝ e^{−k_x² w₀²/2}: ⟨(k_x/k_z)²⟩ by quadrature.
    auto weight = [&](double kx) { return std::exp(-kx * kx * w0 * w0 / 2); };
    const double lim = 0.6 * k;
    const double num = calx::quadrature::integrate([&](double kx) { return weight(kx) * kx * kx / (k * k - kx * kx); }, -lim, lim, 1e-30, 1e-13).value;
    const double den = calx::quadrature::integrate(weight, -lim, lim, 1e-30, 1e-13).value;
    const double exact = w0 * w0 / 4 + z * z * num / den;
    s.check("diffraction: a Gaussian beam's variance is w₀²/4 + z²⟨(k_x/k_z)²⟩ (relative)", po::second_moment(v, dx) / exact - 1, 1e-9);
    const double w = 2 * std::sqrt(po::second_moment(v, dx));
    s.check("diffraction: and its width w₀√(1 + (z/z_R)²) (relative)", w / (w0 * std::sqrt(1 + (z / zr) * (z / zr))) - 1, 1e-3);
    s.check("diffraction: its power is conserved (relative)", po::power(v, dx) / po::power(u, dx) - 1, 1e-12);
  }

  {  // In two dimensions.
    const double w0 = 10 * lambda, d = 0.4e-6, zr = pi * w0 * w0 / lambda, z = 2 * zr;
    const po::Grid2 g{256, 256, d, d};
    const auto x = po::positions(g.nx, d);
    po::Field u(g.nx * g.ny);
    for (std::size_t j = 0; j < g.ny; j++)
      for (std::size_t i = 0; i < g.nx; i++) u[j * g.nx + i] = std::exp(-(x[i] * x[i] + x[j] * x[j]) / (w0 * w0));
    const auto v = po::angular_spectrum(u, g, lambda, z);
    s.check("diffraction 2-D: power conserved (relative)", po::power(v, g) / po::power(u, g) - 1, 1e-12);
    po::Field row(g.nx);
    double wsum = 0, m2 = 0;
    for (std::size_t j = 0; j < g.ny; j++)
      for (std::size_t i = 0; i < g.nx; i++) {
        const double p = std::norm(v[j * g.nx + i]);
        wsum += p, m2 += p * x[i] * x[i];
      }
    const double w = 2 * std::sqrt(m2 / wsum);
    s.check("diffraction 2-D: the width along x on the paraxial law (relative)", w / (w0 * std::sqrt(1 + (z / zr) * (z / zr))) - 1, 1e-3);
  }

  {  // Evanescent decay.
    const std::size_t n = 64;
    const double kx = 1.5 * k, period = 2 * pi / kx, dx = period / 8;  // 8 periods in the window
    const auto x = po::positions(n, dx);
    po::Field u(n);
    for (std::size_t j = 0; j < n; j++) u[j] = std::cos(kx * x[j]);
    const double z = 0.2 * lambda;
    const auto v = po::angular_spectrum(u, dx, lambda, z);
    const double decay = std::exp(-z * std::sqrt(kx * kx - k * k));
    double worst = 0;
    for (std::size_t j = 0; j < n; j++) worst = std::max(worst, std::abs(v[j] - decay * u[j]));
    s.check("diffraction: an evanescent mode decays as e^{−z√(k_x² − k²)}", worst, 1e-12);
  }

  {  // Talbot.
    const double d = 8 * lambda;
    const std::size_t n = 256;
    const double dx = 4 * d / n;  // four periods
    const auto x = po::positions(n, dx);
    po::Field u(n), shifted(n);
    for (std::size_t j = 0; j < n; j++) u[j] = 1 + 0.5 * std::cos(2 * pi * x[j] / d), shifted[j] = 1 - 0.5 * std::cos(2 * pi * x[j] / d);
    const double k1 = 2 * pi / d, zt = 2 * pi / (k - std::sqrt(k * k - k1 * k1));
    auto v = po::angular_spectrum(u, dx, lambda, zt);
    const C phase = std::polar(1.0, k * zt);  // the zeroth order's phase, removed
    double worst = 0, half = 0;
    for (std::size_t j = 0; j < n; j++) worst = std::max(worst, std::abs(v[j] / phase - u[j]));
    s.check("Talbot: the three-order grating revives at 2π/(k − k_z,1)", worst, 1e-12);
    v = po::angular_spectrum(u, dx, lambda, zt / 2);
    const C ph2 = std::polar(1.0, k * zt / 2);
    for (std::size_t j = 0; j < n; j++) half = std::max(half, std::abs(v[j] / ph2 - shifted[j]));
    s.check("Talbot: at half the distance it is shifted by half a period", half, 1e-12);
    const double eps = lambda / d, rel = zt / (2 * d * d / lambda) - 1;
    s.check("Talbot: the revival distance is 2d²/λ (1 − (λ/d)²/4) to (λ/d)⁴/8", rel + eps * eps / 4, std::pow(eps, 4) / 8);
  }

  {  // Fresnel against the angular spectrum.
    const double z = 1e-3;
    bool within = true;
    for (int i = 1; i <= 60; i++) {
      const double rho = 0.01 * i;
      within = within && po::fresnel_phase_error(rho, lambda, z) <= po::fresnel_phase_bound(rho, lambda, z) && po::fresnel_phase_error(rho, lambda, z) >= 0;
    }
    s.require("Fresnel: its phase error lies within (πz/4λ)ρ⁴/(1 − ρ²) for ρ ≤ 0.6", within);
    const double w0 = 40 * lambda, dx = 0.5e-6, zz = 2 * pi * w0 * w0 / lambda;
    const std::size_t n = 4096;
    const auto x = po::positions(n, dx);
    po::Field u(n);
    for (std::size_t j = 0; j < n; j++) u[j] = std::exp(-x[j] * x[j] / (w0 * w0));
    const auto a = po::angular_spectrum(u, dx, lambda, zz), b = po::fresnel(u, dx, lambda, zz);
    double worst = 0;
    for (std::size_t j = 0; j < n; j++) worst = std::max(worst, std::abs(a[j] - b[j]));
    s.check("Fresnel: a paraxial Gaussian (w₀ = 40λ) agrees with the angular spectrum", worst, 1e-4);
  }

  {  // A thin lens: the paraxial phase meets the exact propagation with the spherical aberration W = k x⁴/(8f³).
    const double f = 10e-3, dx = 0.5e-6;
    const std::size_t n = 8192;
    const auto x = po::positions(n, dx);
    for (double w0 : {0.2e-3, 0.5e-3}) {
      po::Field u(n);
      for (std::size_t j = 0; j < n; j++) u[j] = std::exp(-x[j] * x[j] / (w0 * w0));
      const auto v = po::angular_spectrum(po::thin_lens(u, dx, lambda, f), dx, lambda, f);
      const double wf = 2 * std::sqrt(po::second_moment(v, dx));
      const double aberration = 15 * k * k * std::pow(w0, 8) / (256 * std::pow(f, 6));
      const double predicted = lambda * f / (pi * w0) * std::sqrt(1 + aberration);
      s.check(w0 < 0.3e-3 ? "lens: a collimated Gaussian (w₀ = 0.2 mm) focuses to λf/(πw₀)·√(1 + 15k²w₀⁸/256f⁶) (relative)" : "lens: and at w₀ = 0.5 mm, where the aberration widens the waist by 1.8% (relative)", wf / predicted - 1, 2e-3);
    }
  }

  {  // The 4f system.
    const std::size_t n = 256;
    const double dx = 1e-6, f = 5e-3;
    const auto x = po::positions(n, dx);
    po::Field u(n);
    for (std::size_t j = 0; j < n; j++) u[j] = C(std::exp(-std::pow((x[j] - 20e-6) / 15e-6, 2)), 0.3 * std::sin(x[j] / 9e-6));
    const auto v = po::four_f(u, dx, lambda, f, [](double) { return C(1, 0); });
    double worst = 0;
    for (std::size_t j = 0; j < n; j++) worst = std::max(worst, std::abs(v[j] - C(0, -1) * u[(n - j) % n]));
    s.check("4f: the image is −i u(−x)", worst, 1e-12);
    const double d = 32 * dx;
    po::Field g(n);
    for (std::size_t j = 0; j < n; j++) g[j] = 1 + 0.5 * std::cos(2 * pi * x[j] / d);
    const double cutoff = 0.5 * lambda * f / d;
    const auto lp = po::four_f(g, dx, lambda, f, [&](double uu) { return std::fabs(uu) < cutoff ? C(1, 0) : C(0, 0); });
    double dev = 0;
    for (std::size_t j = 0; j < n; j++) dev = std::max(dev, std::abs(lp[j] - C(0, -1)));
    s.check("4f: a pupil passing the zeroth order leaves a uniform field", dev, 1e-12);
    const po::Grid2 gr{64, 32, 1e-6, 2e-6};
    const auto xs = po::positions(gr.nx, gr.dx), ys = po::positions(gr.ny, gr.dy);
    po::Field u2(gr.nx * gr.ny);
    for (std::size_t j = 0; j < gr.ny; j++)
      for (std::size_t i = 0; i < gr.nx; i++) u2[j * gr.nx + i] = C(std::exp(-std::pow((xs[i] - 5e-6) / 8e-6, 2) - std::pow(ys[j] / 12e-6, 2)), 0.1 * xs[i] / 3e-5);
    const auto v2 = po::four_f(u2, gr, lambda, f, [](double, double) { return C(1, 0); });
    double w2 = 0;
    for (std::size_t j = 0; j < gr.ny; j++)
      for (std::size_t i = 0; i < gr.nx; i++) w2 = std::max(w2, std::abs(v2[j * gr.nx + i] + u2[((gr.ny - j) % gr.ny) * gr.nx + (gr.nx - i) % gr.nx]));
    s.check("4f 2-D: the image is −u(−x, −y)", w2, 1e-12);
  }

  {  // The fibre.
    const po::Fibre fib{-20e-27, 1.3e-3};  // β₂ = −20 ps²/km, γ = 1.3 /(W km)
    const double t0 = 1e-12, p0 = po::soliton_peak_power(fib, t0), ld = t0 * t0 / std::fabs(fib.beta2), z = 5 * ld;
    const std::size_t n = 1024;
    const double dt = 40 * t0 / n;
    const auto t = po::positions(n, dt);
    po::Field a0(n);
    for (std::size_t j = 0; j < n; j++) a0[j] = std::sqrt(p0) / std::cosh(t[j] / t0);
    auto err = [&](std::size_t steps) {
      po::Field a = a0;
      po::split_step(a, dt, fib, z / static_cast<double>(steps), steps);
      const C ph = std::polar(1.0, fib.gamma * p0 * z / 2);
      double e = 0;
      for (std::size_t j = 0; j < n; j++) e = std::max(e, std::abs(a[j] - a0[j] * ph));
      return std::pair{e / std::sqrt(p0), po::power(a, dt) / po::power(a0, dt) - 1};
    };
    const auto [e1, p1] = err(1000);
    const auto [e2, p2] = err(2000);
    s.check("fibre: the fundamental soliton keeps its shape and phase γP₀z/2 over 5 L_D (relative)", e2, 1e-3);
    s.check("fibre: the split step is of second order (error ratio on halving − 4)", e1 / e2 - 4, 0.4);
    s.check("fibre: energy is conserved (relative)", std::max(std::fabs(p1), std::fabs(p2)), 1e-12);
    const po::Fibre lin{-20e-27, 0};
    po::Field g(n);
    for (std::size_t j = 0; j < n; j++) g[j] = std::exp(-t[j] * t[j] / (2 * t0 * t0));
    po::split_step(g, dt, lin, 2 * ld / 10, 10);
    // |A|² ∝ e^{−T²/T₁²}: variance T₁²/2.
    s.check("fibre: a Gaussian pulse broadens as T₀√(1 + (z/L_D)²) (relative)", std::sqrt(2 * po::second_moment(g, dt)) / (t0 * std::sqrt(1 + 4.0)) - 1, 1e-9);
  }

  return s.done();
}

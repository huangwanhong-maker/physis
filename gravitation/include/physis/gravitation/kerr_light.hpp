// Light traced back from an eye far away to a thin disc about a Kerr hole, and what the eye sees of it (Cunningham 1975, ApJ 202, 788; Luminet 1979,
// A&A 75, 228; Page and Thorne 1974, ApJ 191, 499; Gralla and Lupsasca 2020, PRD 101, 044031).
//
// Lengths in M = GM/c², the spin a in 0 ≤ a < 1. A ray with the constants ξ and η of kerr.hpp moves, with u = 1/r, μ = cos θ and Mino's time λ,
//
//   u′² = U = 1 + (a² − ξ² − η)u² + 2(η + (ξ − a)²)u³ − a²ηu⁴,  μ′² = W = η + (a² − η − ξ²)μ² − a²μ⁴,
//   φ′ = ξ/(1 − μ²) + a[(1 + a²u² − aξu²)/(1 − 2u + a²u²) − 1].                                                  (1)
//
// Both radicands are polynomials, so u″ = U′/2 and μ″ = W′/2 pass the turning points without a square root, and begin at the eye itself, u = 0, u′ = 1,
// μ = cos θ_o, μ′ = β sin θ_o. The eye's coordinates α, β are kerr.hpp's (6), in M.
//
// The disc lies in the hole's equator from the innermost stable orbit outward, turning with it on circles. Light it sends with the energy E₀ arrives with
// gE₀,
//
//   g = √(−g_tt − 2Ωg_tφ − Ω²g_φφ)/(1 − Ωξ),                                                                   (2)
//
// and its brightness as g³ at gE₀, g⁴ in all (Liouville). It shines as matter sinks through it (Page and Thorne, eq. 15n): each face sends
//
//   F = Ṁ/(4πr) · (3/2)/(x²(x³ − 3x + 2a)) [x − x₀ − (3/2)a ln(x/x₀) − Σᵢ 3(xᵢ − a)²/(xᵢ(xᵢ − xⱼ)(xᵢ − x_k)) ln((x − xᵢ)/(x₀ − xᵢ))],  (3)
//
// x = √r, x₀ at the innermost orbit, xᵢ the roots of x³ − 3x + 2a; far out 3Ṁ/8πr³, and ∫4πrEF dr = (1 − E_ms)Ṁ: the efficiency.
//
// A ray may cross the equator several times: the first crossing is the disc's face, or the arch of its far side lifted over the hole; the second its
// underside and the first ring of light; each next ring thinner by e^{−π} without spin.
//
// Checks: tests/check_kerr_light.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <calx/integrators/dop853.hpp>
#include <calx/scheduler/parallel_for.hpp>
#include <calx/solvers/roots.hpp>
#include <physis/gravitation/kerr.hpp>

namespace physis::gravitation {

struct LightRay { double xi = 0, eta = 0; };
inline LightRay ray_at(double spin, double inclination, double alpha, double beta) {
  const double s = std::sin(inclination), c = std::cos(inclination);
  return {-alpha * s, beta * beta + (alpha * alpha - spin * spin) * c * c};
}

struct Crossing { double radius = 0, azimuth = 0; };  // of the equator; φ counted from the eye's meridian, along the hole's turning
struct TracedRay {
  bool captured = false;              // by the hole
  std::vector<Crossing> crossings;    // in the order the traced ray meets them
  double turned = 0;                  // φ in all, for a ray that escapes
};

// Traced from the eye until it falls in, leaves again, or has crossed `most` times.
inline TracedRay trace(double a, double inclination, double alpha, double beta, int most = 4, double tolerance = 1e-9) {
  if (!(a >= 0 && a < 1) || !(inclination > 0 && inclination < std::numbers::pi)) throw std::domain_error("trace: 0 ≤ a < 1, and an eye off the axis");
  const auto [xi, eta] = ray_at(a, inclination, alpha, beta);
  const double q = eta + (xi - a) * (xi - a), b = a * a - xi * xi - eta, horizon = 1 / (1 + std::sqrt(1 - a * a));
  using State = calx::integrators::Vec<5>;  // u, u′, μ, μ′, φ
  const auto rhs = [&, xi = xi, eta = eta](double, const State& y, State& d) {
    const double u = y[0], m = y[2], u2 = u * u;
    d[0] = y[1]; d[1] = u * (b + u * (3 * q - 2 * a * a * eta * u));
    d[2] = y[3]; d[3] = m * (b - 2 * a * a * m * m);
    d[4] = xi / std::max(1e-12, 1 - m * m) + a * ((1 + a * (a - xi) * u2) / (1 - 2 * u + a * a * u2) - 1);
  };
  const double c0 = std::cos(inclination);
  State y{0, 1, c0, beta * std::sin(inclination), 0};
  TracedRay out;
  calx::integrators::Dop853Options o;
  o.relative = tolerance; o.absolute = tolerance / std::sqrt(1 + q); o.maximum_step = 0.5;  // a ray that passes at b sees u no greater than 1/b
  calx::integrators::dop853<5>(rhs, 0, y, 1e4, o, [&](const auto& s) {
    const auto root = [&](std::size_t i, double value) { return calx::solvers::brent([&](double t) { return s.at(t)[i] - value; }, s.t0, s.t1, 1e-12).x; };
    const double near = horizon * (1 - 1e-6);
    double end = s.t1;
    bool done = false;
    if (s.x1[0] >= near) { end = root(0, near); done = out.captured = true; }
    else if (s.x1[0] <= 0) { end = root(0, 0); out.turned = s.at(end)[4]; done = true; }
    if (s.x0[2] != 0 && s.x0[2] * s.x1[2] <= 0) {
      const double t = s.x1[2] == 0 ? s.t1 : root(2, 0);
      if (t <= end) { const auto v = s.at(t); if (v[0] > 0) out.crossings.push_back({1 / v[0], v[4]}); }
    }
    return !done && static_cast<int>(out.crossings.size()) < most;
  });
  return out;
}

// The thin disc of Novikov, Page and Thorne about a hole of spin a, turning with it.
class ThinDisc {
 public:
  explicit ThinDisc(double spin, double outer = 1e6) : a_(spin), hole_{1.0, spin}, inner_(innermost_stable_orbit(hole_, Sense::prograde)), outer_(outer) {
    const double t = std::acos(a_) / 3, p = std::numbers::pi / 3;
    x_[0] = 2 * std::cos(t - p); x_[1] = 2 * std::cos(t + p); x_[2] = -2 * std::cos(t);
  }
  double spin() const { return a_; }
  double inner() const { return inner_; }
  double outer() const { return outer_; }
  double efficiency() const { return radiative_efficiency(hole_, Sense::prograde); }
  // (3) for Ṁ = 1 in units of M: multiply by Ṁc²/(GM/c²)²
  double flux(double r) const {
    if (!(r > inner_)) return 0;
    const double x = std::sqrt(r), x0 = std::sqrt(inner_);
    double s = x - x0 - 1.5 * a_ * std::log(x / x0);
    for (int i = 0; i < 3; i++) {
      const double p = x_[i], q = x_[(i + 1) % 3], w = x_[(i + 2) % 3];
      if (std::fabs(p) < 1e-14) continue;  // without spin, where its term is nought
      s -= 3 * (p - a_) * (p - a_) / (p * (p - q) * (p - w)) * std::log((x - p) / (x0 - p));
    }
    return 1.5 / (r * (x * x * x - 3 * x + 2 * a_)) * s / (4 * std::numbers::pi * r);
  }
  // (2), for light that leaves the disc at r with ξ
  double redshift(double r, double xi) const {
    const double om = 1 / (std::pow(r, 1.5) + a_), t = 1 - 2 / r, p = 2 * a_ / r, f = r * r + a_ * a_ + 2 * a_ * a_ / r;
    return std::sqrt(std::max(0.0, t + 2 * om * p - om * om * f)) / (1 - om * xi);
  }
  double energy(double r) const { return circular_orbit(hole_, r, Sense::prograde).energy; }

 private:
  double a_;
  spacetime::Kerr hole_;
  double inner_, outer_;
  double x_[3]{};
};

struct DiscView {
  std::size_t width = 0, height = 0;
  double scale = 0;                        // M for a pixel
  struct Pixel { double radius = 0, azimuth = 0, redshift = 0; int order = -1; bool shadow = false; };  // order −1: no disc; 0 the first crossing met
  std::vector<Pixel> pixels;               // rows from the top
  double alpha(std::size_t i) const { return scale * (static_cast<double>(i) + 0.5 - 0.5 * static_cast<double>(width)); }
  double beta(std::size_t j) const { return scale * (0.5 * static_cast<double>(height) - 0.5 - static_cast<double>(j)); }
};
// An opaque disc seen from `inclination`: the first crossing that meets it. `half` is half the width, in M.
inline DiscView view_disc(const ThinDisc& d, double inclination, double half, std::size_t width, std::size_t height, calx::scheduler::ThreadPool& pool) {
  DiscView v{width, height, 2 * half / static_cast<double>(width), std::vector<DiscView::Pixel>(width * height)};
  calx::scheduler::parallel_for(pool, height, 1, [&](std::size_t from, std::size_t to, std::size_t) {
    for (std::size_t j = from; j < to; j++) for (std::size_t i = 0; i < width; i++) {
      const auto t = trace(d.spin(), inclination, v.alpha(i), v.beta(j));
      auto& p = v.pixels[j * width + i];
      p.shadow = t.captured;
      for (std::size_t k = 0; k < t.crossings.size(); k++) {
        const auto& c = t.crossings[k];
        if (c.radius < d.inner() || c.radius > d.outer()) continue;
        p = {c.radius, c.azimuth, d.redshift(c.radius, ray_at(d.spin(), inclination, v.alpha(i), v.beta(j)).xi), static_cast<int>(k), false};
        break;
      }
    }
  });
  return v;
}

// The shape of a narrow line from a disc whose matter shines as ε(r): the flux in equal bins of g from g₀ to g₁, its sum one.
inline std::vector<double> line_profile(const ThinDisc& d, double inclination, const std::function<double(double)>& emissivity, double g0, double g1, std::size_t bins, calx::scheduler::ThreadPool& pool, std::size_t rays = 400) {
  // rings on the sky, even in the logarithm of their size, so that the inner disc is as finely seen as the outer
  const double far = 1.5 * d.outer(), near = 0.5;
  std::vector<std::vector<double>> part(pool.size(), std::vector<double>(bins, 0.0));
  calx::scheduler::parallel_for(pool, rays, 1, [&](std::size_t from, std::size_t to, std::size_t thread) {
    for (std::size_t i = from; i < to; i++) {
      const double b = near * std::pow(far / near, (static_cast<double>(i) + 0.5) / static_cast<double>(rays));
      for (std::size_t j = 0; j < rays; j++) {
        const double t = 2 * std::numbers::pi * (static_cast<double>(j) + 0.5) / static_cast<double>(rays), x = b * std::cos(t), y = b * std::sin(t);
        for (const auto& c : trace(d.spin(), inclination, x, y, 4, 1e-7).crossings) {
          if (c.radius < d.inner() || c.radius > d.outer()) continue;
          const double g = d.redshift(c.radius, ray_at(d.spin(), inclination, x, y).xi), k = (g - g0) / (g1 - g0) * static_cast<double>(bins);
          if (k >= 0 && k < static_cast<double>(bins)) part[thread][static_cast<std::size_t>(k)] += g * g * g * g * emissivity(c.radius) * b * b;
          break;
        }
      }
    }
  });
  std::vector<double> out(bins, 0.0);
  double sum = 0;
  for (const auto& p : part) for (std::size_t k = 0; k < bins; k++) { out[k] += p[k]; sum += p[k]; }
  for (double& v : out) v /= sum;
  return out;
}

}  // namespace physis::gravitation

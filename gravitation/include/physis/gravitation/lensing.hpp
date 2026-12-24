// Light bent by masses between its source and the eye, in the thin lens's approximation (Schneider, Ehlers and Falco 1992, Gravitational Lenses;
// Schneider, Kochanek and Wambsganss 2006, Gravitational Lensing: Strong, Weak and Micro; Meneghetti 2021, Introduction to Gravitational Lensing).
//
// With D_l, D_s, D_ls the distances on the sky to the lens, to the source and from one to the other, a lens of the surface density Σ has the convergence
// κ = Σ/Σ_cr, Σ_cr = c²D_s/(4πG D_l D_ls), and a potential ψ on the sky with ∇²ψ = 2κ. Light from β is seen at every θ with
//
//   β = θ − ∇ψ(θ),                                                                                             (1)
//
// magnified by μ = 1/det A, A = ∂β/∂θ = [[1 − κ − γ₁, −γ₂], [−γ₂, 1 − κ + γ₁]], and late by
//
//   t = (1 + z_l)/c · D_l D_s/D_ls · [½|θ − β|² − ψ(θ)].                                                        (2)
//
// Images stand where t is stationary (Fermat): least, at a saddle, or greatest, with the parity of det A. Angles are in any one unit θ₀; ψ then in θ₀².
// The distance from lens to source in a curved or empty universe is the caller's, as `universe.hpp` gives it.
//
// Lenses (each a potential with its first and second derivatives, all in closed form but for the sums over several):
//   point mass          ψ = θ_E² ln θ,  θ_E² = 4GM D_ls/(c²D_l D_s)
//   isothermal sphere   ψ = θ_E θ,  θ_E = 4π(σ/c)² D_ls/D_s
//   isothermal ellipsoid (Kormann, Schneider and Bartelmann 1994, A&A 284, 285): κ = θ_E√q/(2√(q²x² + y²)), the major axis along x
//   NFW                 (Bartelmann 1996, A&A 313, 697): κ = 2κ_s (1 − F)/(x² − 1), x = θ/θ_s
//   external shear      ψ = ½γ₁(x² − y²) + γ₂xy
//
// The images of several point masses are the zeros of a polynomial (Witt 1990, A&A 236, 311): for two, of the fifth degree; three or five are real. A source
// as large as the caustics' detail is summed over its edge, by inverse rays here (Kayser, Refsdal and Stabell 1986).
//
// Checks: tests/check_lensing.cpp.

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace physis::gravitation {

struct Bend {  // of a lens at one place: its potential, slopes and second derivatives
  double psi = 0, x = 0, y = 0, xx = 0, xy = 0, yy = 0;
  Bend& operator+=(const Bend& o) { psi += o.psi; x += o.x; y += o.y; xx += o.xx; xy += o.xy; yy += o.yy; return *this; }
  double convergence() const { return 0.5 * (xx + yy); }
  double shear1() const { return 0.5 * (xx - yy); }
  double shear2() const { return xy; }
  double determinant() const { return (1 - xx) * (1 - yy) - xy * xy; }
};
using ThinLens = std::function<Bend(double, double)>;

inline double critical_surface_density(double lens, double source, double between, double c = 299792458.0, double G = 6.67430e-11) { return c * c * source / (4 * std::numbers::pi * G * lens * between); }
inline double einstein_angle(double mass, double lens, double source, double between, double c = 299792458.0, double G = 6.67430e-11) { return std::sqrt(4 * G * mass / (c * c) * between / (lens * source)); }
inline double isothermal_angle(double dispersion, double source, double between, double c = 299792458.0) { return 4 * std::numbers::pi * dispersion * dispersion / (c * c) * between / source; }

inline ThinLens point_lens(double einstein, double x0 = 0, double y0 = 0) {
  return [=](double x, double y) {
    x -= x0; y -= y0;
    const double r2 = x * x + y * y, e = einstein * einstein, f = e / r2, g = 2 * e / (r2 * r2);
    return Bend{0.5 * e * std::log(r2), f * x, f * y, f - g * x * x, -g * x * y, f - g * y * y};
  };
}
// From a round potential's ψ, ψ′ and ψ″ at r.
inline Bend round_bend(double x, double y, double r, double psi, double first, double second) {
  if (r == 0) return {psi, 0, 0, second, 0, second};
  const double c = x / r, s = y / r, f = first / r;
  return {psi, first * c, first * s, second * c * c + f * s * s, (second - f) * c * s, second * s * s + f * c * c};
}
inline ThinLens isothermal_sphere(double einstein, double x0 = 0, double y0 = 0) {
  return [=](double x, double y) { x -= x0; y -= y0; const double r = std::hypot(x, y); return round_bend(x, y, r, einstein * r, einstein, 0); };
}
// Axis ratio q in (0, 1], the major axis turned by `angle` from x. The slopes: α_x = θ_E√q/f′ · atan(f′x/ω), α_y = θ_E√q/f′ · atanh(f′y/ω), f′ = √(1−q²), ω = √(q²x² + y²).
inline ThinLens isothermal_ellipsoid(double einstein, double q, double angle = 0, double x0 = 0, double y0 = 0) {
  if (!(q > 0 && q <= 1)) throw std::domain_error("isothermal_ellipsoid: an axis ratio in (0, 1]");
  if (q > 1 - 1e-7) return isothermal_sphere(einstein, x0, y0);
  const double f = std::sqrt((1 - q) * (1 + q)), c = std::cos(angle), s = std::sin(angle), b = einstein * std::sqrt(q);
  return [=](double X, double Y) {
    const double x = c * (X - x0) + s * (Y - y0), y = -s * (X - x0) + c * (Y - y0), w = std::sqrt(q * q * x * x + y * y);
    const double ax = b / f * std::atan(f * x / w), ay = b / f * std::atanh(f * y / w);
    // κ = b/2ω and, the profile being isothermal, the Hessian is 2κ(ŷŷᵀ along the circle)
    const double r2 = x * x + y * y, k = b / (w * r2), xx = k * y * y, xy = -k * x * y, yy = k * x * x;
    return Bend{x * ax + y * ay, c * ax - s * ay, s * ax + c * ay, c * c * xx - 2 * c * s * xy + s * s * yy, c * s * (xx - yy) + (c * c - s * s) * xy, s * s * xx + 2 * c * s * xy + c * c * yy};
  };
}
// κ_s = ρ_s r_s/Σ_cr.
inline ThinLens nfw_lens(double strength, double scale, double x0 = 0, double y0 = 0) {
  return [=](double X, double Y) {
    X -= x0; Y -= y0;
    const double r = std::hypot(X, Y), x = std::max(1e-12, r / scale), L = std::log(x / 2), d = (x - 1) * (x + 1);
    double F, h;  // F(x) and ln²(x/2) − arccosh²(1/x) or its continuation
    if (std::fabs(d) < 1e-6) { F = 1 - d / 3; const double a = std::acosh(1 / std::min(x, 1.0)); h = L * L - (x <= 1 ? a * a : -std::pow(std::acos(1 / x), 2)); }
    else if (x < 1) { const double a = std::acosh(1 / x); F = a / std::sqrt(-d); h = L * L - a * a; }
    else { const double a = std::acos(1 / x); F = a / std::sqrt(d); h = L * L + a * a; }
    const double k = std::fabs(d) < 1e-6 ? 2 * strength * (1.0 / 3 - 0.2 * d) : 2 * strength * (1 - F) / d, g = 4 * strength * (L + F) / x;  // κ and ψ′/θ_s
    return round_bend(X, Y, r, 2 * strength * scale * scale * h, g * scale, 2 * k - g / x);
  };
}
inline ThinLens external_shear(double g1, double g2) {
  return [=](double x, double y) { return Bend{0.5 * g1 * (x * x - y * y) + g2 * x * y, g1 * x + g2 * y, g2 * x - g1 * y, g1, g2, -g1}; };
}
inline ThinLens together(std::vector<ThinLens> parts) {
  return [p = std::move(parts)](double x, double y) { Bend b; for (const auto& f : p) b += f(x, y); return b; };
}

enum class Stationary { least, saddle, greatest };
struct Image { double x = 0, y = 0, magnification = 0, lateness = 0; Stationary kind = Stationary::least; };  // lateness: (2)'s bracket, in θ₀²; magnification signed by parity

inline Image image_at(const ThinLens& lens, double bx, double by, double x, double y) {
  const Bend b = lens(x, y);
  const double d = b.determinant();
  return {x, y, 1 / d, 0.5 * ((x - bx) * (x - bx) + (y - by) * (y - by)) - b.psi, d < 0 ? Stationary::saddle : b.convergence() < 1 ? Stationary::least : Stationary::greatest};
}

// Every image within a square of half-width `half` about the origin that a grid of n × n cells tells apart: each cell's two triangles carried to the
// source's plane, a root sought by Newton's method from every one that holds β. Images that stand nearer to one another than a cell may be missed.
inline std::vector<Image> images(const ThinLens& lens, double bx, double by, double half, std::size_t n = 200) {
  const double h = 2 * half / static_cast<double>(n), off = 0.0123 * h;  // the grid's lines kept off a lens's centre
  struct P { double x, y, u, v; };
  std::vector<P> at((n + 1) * (n + 1));
  for (std::size_t j = 0; j <= n; j++) for (std::size_t i = 0; i <= n; i++) {
    const double x = -half + h * static_cast<double>(i) + off, y = -half + h * static_cast<double>(j) + 0.7 * off;
    const Bend b = lens(x, y);
    at[j * (n + 1) + i] = {x, y, x - b.x - bx, y - b.y - by};
  }
  std::vector<Image> out;
  const auto cross = [](const P& a, const P& b) { return a.u * b.v - a.v * b.u; };
  const auto seek = [&](const P& a, const P& b, const P& c) {
    const double s = cross(a, b), t = cross(b, c), w = cross(c, a);
    if (!((s >= 0 && t >= 0 && w >= 0) || (s <= 0 && t <= 0 && w <= 0)) || s + t + w == 0) return;
    const double sum = s + t + w;
    double x = (t * a.x + w * b.x + s * c.x) / sum, y = (t * a.y + w * b.y + s * c.y) / sum;
    bool held = false;
    for (int k = 0; k < 60; k++) {
      const Bend e = lens(x, y);
      const double fu = x - e.x - bx, fv = y - e.y - by, d = e.determinant();
      if (d == 0 || !std::isfinite(d)) break;
      double dx = -((1 - e.yy) * fu + e.xy * fv) / d, dy = -(e.xy * fu + (1 - e.xx) * fv) / d;
      const double step = std::hypot(dx, dy), most = h;
      if (step > most) { dx *= most / step; dy *= most / step; }
      x += dx; y += dy;
      if (step < 1e-13 * half) { held = true; break; }
    }
    if (!held || std::hypot(x - a.x, y - a.y) > 4 * h) return;
    for (const auto& i : out) if (std::hypot(i.x - x, i.y - y) < 1e-7 * half) return;
    out.push_back(image_at(lens, bx, by, x, y));
  };
  for (std::size_t j = 0; j < n; j++) for (std::size_t i = 0; i < n; i++) {
    const P &a = at[j * (n + 1) + i], &b = at[j * (n + 1) + i + 1], &c = at[(j + 1) * (n + 1) + i], &d = at[(j + 1) * (n + 1) + i + 1];
    seek(a, b, d); seek(a, d, c);
  }
  std::sort(out.begin(), out.end(), [](const Image& a, const Image& b) { return a.lateness < b.lateness; });
  return out;
}

// The critical curve nearest the far side along each of n directions from (x0, y0), where det A passes zero going inward from `far`; and the caustic it makes.
struct Curve { std::vector<double> x, y, u, v; };
inline Curve critical_curve(const ThinLens& lens, double far, std::size_t n = 360, double x0 = 0, double y0 = 0) {
  Curve c;
  for (std::size_t k = 0; k < n; k++) {
    const double t = 2 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(n), cx = std::cos(t), cy = std::sin(t);
    const auto det = [&](double r) { return lens(x0 + r * cx, y0 + r * cy).determinant(); };
    double hi = far, lo = far * 0.995;
    while (lo > 1e-4 * far && det(lo) > 0) { hi = lo; lo *= 0.99; }
    if (!(lo > 1e-4 * far)) continue;
    for (int i = 0; i < 60; i++) { const double m = 0.5 * (lo + hi); (det(m) > 0 ? hi : lo) = m; }
    const double x = x0 + hi * cx, y = y0 + hi * cy;
    const Bend b = lens(x, y);
    c.x.push_back(x); c.y.push_back(y); c.u.push_back(x - b.x); c.v.push_back(y - b.y);
  }
  return c;
}

// --- Microlensing. Angles in the Einstein angle of the whole mass.

inline double point_magnification(double u) { const double v = u * u; return (v + 2) / (u * std::sqrt(v + 4)); }  // Paczyński 1986, ApJ 304, 1
// A uniform disc of radius ρ behind a point mass (Witt and Mao 1994, ApJ 430, 505), by its edge: the area within the images over the source's. The images
// of the edge point u + ρe^{iφ} stand along it at (|s| ± √(|s|² + 4))/2.
inline double disc_magnification(double u, double rho, std::size_t n = 4096) {
  if (rho == 0) return point_magnification(u);
  double area = 0;
  for (const int sign : {1, -1}) {
    double part = 0;
    for (std::size_t k = 0; k < n; k++) {  // ½∮ (x dy − y dx), the trapezium on a periodic edge
      const double f = 2 * std::numbers::pi * (static_cast<double>(k) + 0.5) / static_cast<double>(n), x = u + rho * std::cos(f), y = rho * std::sin(f), dx = -rho * std::sin(f), dy = rho * std::cos(f);
      const double s2 = x * x + y * y, g = 0.5 * (1 + sign * std::sqrt(1 + 4 / s2));
      part += 0.5 * g * g * (x * dy - y * dx);  // the turn of s is the turn of its image: only their lengths differ
    }
    area += sign * part * 2 * std::numbers::pi / static_cast<double>(n);
  }
  // the image within is drawn turned about; when the source covers the lens its edge goes round it and the area within is a hole filled
  return std::fabs(area) / (std::numbers::pi * rho * rho);
}

// Two masses, of shares 1/(1+q) and q/(1+q), `separation` apart on x about their centre of mass: every image of a point ζ, by the zeros of Witt and Mao's
// quintic (1995, ApJ 447, L105), kept when they solve the lens's equation.
class BinaryLens {
 public:
  BinaryLens(double ratio, double separation) : m1_(1 / (1 + ratio)), m2_(ratio / (1 + ratio)), z1_(-m2_ * separation), z2_(m1_ * separation) {}
  using C = std::complex<double>;
  double magnification(double x, double y) const {
    double sum = 0;
    for (const C& z : find({x, y})) sum += 1 / std::fabs(det(z));
    return sum;
  }
  std::vector<std::pair<double, double>> images(double x, double y) const {
    std::vector<std::pair<double, double>> out;
    for (const C& z : find({x, y})) out.push_back({z.real(), z.imag()});
    return out;
  }
  ThinLens lens() const { return together({point_lens(std::sqrt(m1_), z1_, 0), point_lens(std::sqrt(m2_), z2_, 0)}); }
  // A uniform disc, by rays sent back from a fine grid about each image of its edge and centre.
  double disc_magnification(double x, double y, double rho, int fine = 400) const {
    // rays in every cell of the image plane, of side ρ/ (fine/50), that some image of the disc touches, found by spreading from the images
    const double h = rho / (static_cast<double>(fine) / 50.0);
    std::vector<std::pair<long, long>> edge;
    std::vector<std::pair<long, long>> seen;
    const auto inside = [&](long i, long j) { const C z((static_cast<double>(i) + 0.5) * h, (static_cast<double>(j) + 0.5) * h); return std::norm(back(z) - C(x, y)) <= rho * rho; };
    const auto less = [](const std::pair<long, long>& a, const std::pair<long, long>& b) { return a < b; };
    std::vector<std::pair<long, long>> front;
    for (double r : {0.0, 0.5, 0.95}) for (int k = 0; k < 32; k++) {
      const double t = 2 * std::numbers::pi * k / 32;
      for (const C& z : find({x + r * rho * std::cos(t), y + r * rho * std::sin(t)})) front.push_back({static_cast<long>(std::floor(z.real() / h)), static_cast<long>(std::floor(z.imag() / h))});
    }
    std::sort(front.begin(), front.end(), less); front.erase(std::unique(front.begin(), front.end()), front.end());
    std::vector<std::pair<long, long>> all = front;  // by whole generations, each sorted, so that no table is hashed
    std::size_t count = 0;
    while (!front.empty()) {
      std::vector<std::pair<long, long>> next;
      for (const auto& [i, j] : front) if (inside(i, j)) {
        count++;
        for (const auto& [a, b] : {std::pair{1L, 0L}, std::pair{-1L, 0L}, std::pair{0L, 1L}, std::pair{0L, -1L}}) next.push_back({i + a, j + b});
      }
      std::sort(next.begin(), next.end(), less); next.erase(std::unique(next.begin(), next.end()), next.end());
      std::vector<std::pair<long, long>> fresh;
      std::set_difference(next.begin(), next.end(), all.begin(), all.end(), std::back_inserter(fresh), less);
      std::vector<std::pair<long, long>> joined;
      std::merge(all.begin(), all.end(), fresh.begin(), fresh.end(), std::back_inserter(joined), less);
      all.swap(joined); front.swap(fresh);
    }
    return static_cast<double>(count) * h * h / (std::numbers::pi * rho * rho);
  }

 private:
  double m1_, m2_, z1_, z2_;
  C back(C z) const { return z - m1_ / std::conj(z - z1_) - m2_ / std::conj(z - z2_); }
  double det(C z) const { const C d = m1_ / ((z - z1_) * (z - z1_)) + m2_ / ((z - z2_) * (z - z2_)); return 1 - std::norm(d); }
  std::vector<C> find(C w) const {
    // z̄ = w̄ + m1/(z − z1) + m2/(z − z2) put into the equation for w, cleared of its fractions, as polynomials in z
    using P = std::vector<C>;
    const auto mul = [](const P& a, const P& b) { P r(a.size() + b.size() - 1, 0.0); for (std::size_t i = 0; i < a.size(); i++) for (std::size_t j = 0; j < b.size(); j++) r[i + j] += a[i] * b[j]; return r; };
    const auto add = [](P a, const P& b, C s) { if (a.size() < b.size()) a.resize(b.size(), 0.0); for (std::size_t i = 0; i < b.size(); i++) a[i] += s * b[i]; return a; };
    const C v = std::conj(w);
    const P a{-z1_, 1.0}, b{-z2_, 1.0}, ab = mul(a, b);
    const P top = add(P{m2_ * a[0] + m1_ * b[0], 1.0}, {}, 0);                      // m1(z − z2) + m2(z − z1), the masses summing to one
    const P p1 = add(mul(P{v - z1_}, ab), top, 1), p2 = add(mul(P{v - z2_}, ab), top, 1);  // (z̄ − z1)ab, (z̄ − z2)ab
    P f = mul(P{-w, 1.0}, mul(p1, p2));                                               // (z − w) = ab[m1/p1 + m2/p2]
    f = add(f, mul(ab, p2), -m1_); f = add(f, mul(ab, p1), -m2_);
    const auto roots = zeros(f);
    std::vector<C> out;
    std::vector<std::pair<double, C>> ranked;
    for (const C& z : roots) ranked.push_back({std::abs(back(z) - w), z});
    std::sort(ranked.begin(), ranked.end(), [](const auto& s, const auto& t) { return s.first < t.first; });
    for (std::size_t i = 0; i < ranked.size(); i++) if (ranked[i].first < 1e-7 * (1 + std::abs(w)) || i < 3) out.push_back(ranked[i].second);  // three there always are
    if (out.size() == 4) out.pop_back();  // and never four
    return out;
  }
  // Laguerre's method with deflation, each zero polished on the whole polynomial.
  static std::vector<C> zeros(const std::vector<C>& whole) {
    const auto laguerre = [](const std::vector<C>& p, C z) {
      const double n = static_cast<double>(p.size()) - 1;
      for (int k = 0; k < 80; k++) {
        C b = p.back(), d = 0, e = 0;
        double size = std::abs(b);
        for (std::size_t i = p.size() - 1; i-- > 0;) { e = z * e + d; d = z * d + b; b = z * b + p[i]; size = size * std::abs(z) + std::abs(b); }
        if (std::abs(b) <= 4e-16 * size) return z;
        const C g = d / b, h = g * g - 2.0 * e / b, r = std::sqrt((n - 1) * (n * h - g * g)), q = std::abs(g + r) > std::abs(g - r) ? g + r : g - r;
        const C s = q == C(0) ? C(1 + std::abs(z), 1) : C(n) / q;
        z -= (k + 1) % 10 ? s : 0.5 * s;
        if (std::abs(s) <= 1e-16 * std::abs(z)) break;
      }
      return z;
    };
    std::vector<C> p = whole, out;
    while (p.size() > 1) {
      const C z = laguerre(whole, laguerre(p, {0.1, 0.2}));
      out.push_back(z);
      for (std::size_t i = p.size() - 1; i-- > 0;) p[i] += z * p[i + 1];
      p.erase(p.begin());
    }
    return out;
  }
};

}  // namespace physis::gravitation

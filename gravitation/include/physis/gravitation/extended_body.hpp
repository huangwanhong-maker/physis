// The attraction of bodies that are not points (decision 0034).
//
// Spherical harmonics. Outside the sphere of reference R, U = (μ/r) Σ (R/r)ⁿ P̄_nm(sin φ)(C̄_nm cos mλ + S̄_nm sin mλ), the coefficients fully normalised
// as geodesy gives them, a the gradient of U. The sum is Pines's (1973, AIAA J. 11, 1508), in the direction cosines of r, without a singularity at the
// poles, with normalised Legendre functions; generic in the number type.
//
// A homogeneous polyhedron has its attraction in closed form (Werner and Scheeres 1997, Celest. Mech. Dyn. Astron. 65, 313):
//   U = ½Gρ(Σ_e r_e·E_e r_e L_e − Σ_f r_f·F_f r_f ω_f),  ∇U = −Gρ(Σ_e E_e r_e L_e − Σ_f F_f r_f ω_f),  ∇∇U = Gρ(Σ_e E_e L_e − Σ_f F_f ω_f),
// with E_e = n̂_A n̂ᴬ_e + n̂_B n̂ᴮ_e, F_f = n̂_f n̂_f, L_e = ln((a + b + e)/(a + b − e)) and ω_f the solid angle of a face; Σ ω_f is 4π inside and 0 outside,
// so that ∇²U tells which. (U ≥ 0, the acceleration ∇U.)
//
// Roche's limit: a fluid satellite is torn apart within 2.4554 R (ρ/ρ')^{1/3} (Chandrasekhar 1969), a rigid sphere held by its weight within (2)^{1/3} of the same.
//
// Checks: tests/check_extended_body.cpp.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <physis/mechanics/two_body.hpp>

namespace physis::gravitation {

struct GravityField {
  double gm = 0, radius = 0;
  int degree = 0;
  std::vector<double> C, S;  // at index(n, m), fully normalised; C₀₀ = 1
  static constexpr std::size_t index(int n, int m) { return std::size_t(n) * std::size_t(n + 1) / 2 + std::size_t(m); }
  static GravityField point(double gm, double radius, int degree) {
    GravityField f{gm, radius, degree, std::vector<double>(index(degree, degree) + 1, 0.0), std::vector<double>(index(degree, degree) + 1, 0.0)};
    f.C[0] = 1;
    return f;
  }
  void set(int n, int m, double c, double s = 0) { C.at(index(n, m)) = c, S.at(index(n, m)) = s; }
  double zonal(int n) const { return -std::sqrt(2.0 * n + 1) * C.at(index(n, 0)); }  // J_n
};

template <class T>
struct FieldAt { T potential; std::array<T, 3> acceleration; };

// r in the body's own axes. to_degree: the sum cut there (all if negative); central = false leaves out the point mass.
template <class T>
inline FieldAt<T> attraction(const GravityField& f, const std::array<T, 3>& r, int to_degree = -1, bool central = true) {
  using std::sqrt;
  const int N = to_degree < 0 ? f.degree : std::min(to_degree, f.degree);
  const T r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2], rn = sqrt(r2), s = r[0] / rn, t = r[1] / rn, u = r[2] / rn, q = f.radius / rn, zero = 0.0 * rn;
  std::vector<T> re(N + 1, zero), im(N + 1, zero), pn(N + 1, zero);
  re[0] = zero + 1.0;
  pn[0] = zero + 1.0;
  for (int m = 1; m <= N; m++) {
    re[m] = s * re[m - 1] - t * im[m - 1];
    im[m] = s * im[m - 1] + t * re[m - 1];
    pn[m] = pn[m - 1] * q;
  }
  // A[n][m], without its factor cosᵐφ, which is in re and im.
  std::vector<T> A(GravityField::index(N, N) + 1, zero);
  auto at = [&](int n, int m) -> T& { return A[GravityField::index(n, m)]; };
  at(0, 0) = zero + 1.0;
  for (int m = 0; m <= N; m++) {
    if (m > 0) at(m, m) = (m == 1 ? std::sqrt(3.0) : std::sqrt((2.0 * m + 1) / (2.0 * m))) * at(m - 1, m - 1);
    if (m < N) at(m + 1, m) = std::sqrt(2.0 * m + 3) * u * at(m, m);
    for (int n = m + 2; n <= N; n++) {
      const double a = std::sqrt((2.0 * n + 1) * (2.0 * n - 1) / (double(n - m) * (n + m)));
      const double b = std::sqrt((2.0 * n + 1) * (n - m - 1.0) * (n + m - 1.0) / ((2.0 * n - 3) * (n + m) * double(n - m)));
      at(n, m) = a * u * at(n - 1, m) - b * at(n - 2, m);
    }
  }
  T U = zero, X = zero, Y = zero, Z = zero, W = zero;
  for (int n = N; n >= (central ? 0 : 1); n--) {
    T uu = zero, x = zero, y = zero, z = zero, w = zero;
    for (int m = 0; m <= n; m++) {
      const double c = f.C[GravityField::index(n, m)], d = f.S[GravityField::index(n, m)];
      if (c == 0 && d == 0) continue;
      const T D = c * re[m] + d * im[m], a = at(n, m);
      const T slope = m < n ? std::sqrt((m == 0 ? 0.5 : 1.0) * (n - m) * (n + m + 1.0)) * at(n, m + 1) : zero;  // dA/du
      uu = uu + a * D;
      if (m > 0) {
        x = x + double(m) * a * (c * re[m - 1] + d * im[m - 1]);
        y = y + double(m) * a * (d * re[m - 1] - c * im[m - 1]);
      }
      z = z + slope * D;
      w = w + ((n + m + 1.0) * a + u * slope) * D;
    }
    U = U + pn[n] * uu, X = X + pn[n] * x, Y = Y + pn[n] * y, Z = Z + pn[n] * z, W = W + pn[n] * w;
  }
  const T g = f.gm / r2;
  return {f.gm / rn * U, {g * (X - s * W), g * (Y - t * W), g * (Z - u * W)}};
}

// ---- the polyhedron ----------------------------------------------------------------------------------------------------------

struct PolyhedronField { double potential = 0; mechanics::Vec3 acceleration{}; mechanics::Mat3 gradient{}; double laplacian = 0; bool inside = false; };

class Polyhedron {
 public:
  using Vec3 = mechanics::Vec3;
  using Mat3 = mechanics::Mat3;
  // Faces oriented outward; gm is of the whole body.
  Polyhedron(std::vector<Vec3> points, std::vector<std::array<std::size_t, 3>> faces, double gm) : points_(std::move(points)), faces_(std::move(faces)) {
    double volume = 0;
    for (const auto& f : faces_) volume += mechanics::dot(points_.at(f[0]), mechanics::cross(points_.at(f[1]), points_.at(f[2]))) / 6;
    if (!(volume > 0)) throw std::invalid_argument("physis::gravitation::Polyhedron: the faces must enclose a volume, oriented outward");
    volume_ = volume;
    sigma_ = gm / volume;
    std::map<std::pair<std::size_t, std::size_t>, Mat3> open;
    for (const auto& f : faces_) {
      const Vec3 a = points_[f[0]], b = points_[f[1]], c = points_[f[2]];
      Vec3 n = mechanics::cross(minus(b, a), minus(c, a));
      n = over(n, mechanics::norm(n));
      normals_.push_back(n);
      for (std::size_t k = 0; k < 3; k++) {
        const std::size_t i = f[k], j = f[(k + 1) % 3];
        Vec3 d = minus(points_[j], points_[i]);
        d = over(d, mechanics::norm(d));
        const Vec3 m = mechanics::cross(d, n);  // in the face, outward across the edge
        Mat3 E;
        for (std::size_t p = 0; p < 3; p++) for (std::size_t q = 0; q < 3; q++) E[p][q] = n[p] * m[q];
        if (auto it = open.find({j, i}); it != open.end()) {
          for (std::size_t p = 0; p < 3; p++) for (std::size_t q = 0; q < 3; q++) E[p][q] += it->second[p][q];
          edges_.push_back({i, j, mechanics::norm(minus(points_[j], points_[i])), E});
          open.erase(it);
        } else if (!open.emplace(std::pair{i, j}, E).second) throw std::invalid_argument("physis::gravitation::Polyhedron: an edge met twice in one direction");
      }
    }
    if (!open.empty()) throw std::invalid_argument("physis::gravitation::Polyhedron: the surface is not closed");
  }
  double volume() const { return volume_; }
  PolyhedronField at(const Vec3& x) const {
    PolyhedronField o;
    std::vector<Vec3> r(points_.size());
    std::vector<double> l(points_.size());
    for (std::size_t i = 0; i < r.size(); i++) r[i] = minus(points_[i], x), l[i] = mechanics::norm(r[i]);
    for (const auto& e : edges_) {
      const double s = l[e.i] + l[e.j], L = std::log((s + e.length) / (s - e.length));
      Vec3 w{0, 0, 0};
      for (std::size_t p = 0; p < 3; p++) for (std::size_t q = 0; q < 3; q++) w[p] += e.E[p][q] * r[e.i][q], o.gradient[p][q] += sigma_ * L * e.E[p][q];
      o.potential += 0.5 * sigma_ * L * mechanics::dot(r[e.i], w);
      for (std::size_t p = 0; p < 3; p++) o.acceleration[p] -= sigma_ * L * w[p];
    }
    double solid = 0;
    for (std::size_t k = 0; k < faces_.size(); k++) {
      const auto& f = faces_[k];
      const Vec3 &a = r[f[0]], &b = r[f[1]], &c = r[f[2]], &n = normals_[k];
      const double A = l[f[0]], B = l[f[1]], C = l[f[2]];
      const double w = 2 * std::atan2(mechanics::dot(a, mechanics::cross(b, c)), A * B * C + A * mechanics::dot(b, c) + B * mechanics::dot(c, a) + C * mechanics::dot(a, b));
      const double h = mechanics::dot(n, a);
      solid += w;
      o.potential -= 0.5 * sigma_ * w * h * h;
      for (std::size_t p = 0; p < 3; p++) {
        o.acceleration[p] += sigma_ * w * h * n[p];
        for (std::size_t q = 0; q < 3; q++) o.gradient[p][q] -= sigma_ * w * n[p] * n[q];
      }
    }
    o.laplacian = -sigma_ * solid;
    o.inside = solid > 2 * std::numbers::pi;
    return o;
  }

 private:
  struct Edge { std::size_t i, j; double length; Mat3 E; };
  static Vec3 minus(const Vec3& a, const Vec3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
  static Vec3 over(const Vec3& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
  std::vector<Vec3> points_;
  std::vector<std::array<std::size_t, 3>> faces_;
  std::vector<Vec3> normals_;
  std::vector<Edge> edges_;
  double volume_ = 0, sigma_ = 0;
};

inline double roche_limit(double radius, double density, double satellite_density, bool fluid = true) { return (fluid ? 2.4554 : std::cbrt(2.0)) * radius * std::cbrt(density / satellite_density); }
// The radius at which a satellite keeps pace with the body's turning.
inline double synchronous_radius(double gm, double rotation) { return std::cbrt(gm / (rotation * rotation)); }

}  // namespace physis::gravitation

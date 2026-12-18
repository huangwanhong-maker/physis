// Symplectic marking, polar normalization of the harmonic Hodge star, and Abel integrals.
// See geometry/jacobian.md, (1)-(5), and Wilson, Geometric Structures on the Cochains
// of a Manifold, section 7. Periods, angles in the complex charts and energies are dimensionless.
#pragma once

#include "period_matrix.hpp"
#include "periods.hpp"
#include <calx/linalg/eigen.hpp>

namespace physis::geometry {

// Rows in the original tree-cotree bases. The dual orientations are fixed by
// forms * cup * forms^T = J = [0 I; -I 0] and cycles * forms^T = I.
struct SymplecticMarking {
  using Row = std::vector<std::int64_t>;
  using Rows = std::vector<Row>;
  Rows forms;  // alpha_1,...,alpha_g,beta_1,...,beta_g
  Rows cycles; // A_1,...,A_g,B_1,...,B_g
};

namespace jacobian_detail {
using Rows = SymplecticMarking::Rows;
using Int = std::int64_t;
constexpr Int bound = Int(1) << 52;

inline void check(Int x) {
  if (x < -bound || x > bound) throw std::overflow_error("symplectic marking: large coefficient");
}
inline Int integer(double x) {
  if (!(std::abs(x) <= bound) || x != std::trunc(x)) throw std::domain_error("symplectic marking: exact integer required");
  return static_cast<Int>(x);
}
inline Int addmul(Int sum, Int a, Int b) {
  // Inputs were checked on entry or produced by this function. The bound ensures
  // exact later conversion of coefficients to double and excludes INT64_MIN.
  if (a && std::abs(b) > bound / std::abs(a)) throw std::overflow_error("symplectic marking: large product");
  sum += a * b;
  check(sum);
  return sum;
}
inline Rows identity(std::size_t n) {
  Rows u(n, SymplecticMarking::Row(n));
  for (std::size_t i = 0; i < n; ++i)
    u[i][i] = 1;
  return u;
}
inline void dimensions(const Rows& a, std::size_t n) {
  if (a.size() != n) throw std::invalid_argument("symplectic marking: wrong row count");
  for (const auto& row : a) {
    if (row.size() != n) throw std::invalid_argument("symplectic marking: square matrix required");
    for (auto x : row)
      check(x);
  }
}
inline Rows multiply(const Rows& a, const Rows& b, bool transpose_b = false) {
  const auto n = a.size();
  Rows result(n, SymplecticMarking::Row(n));
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t k = 0; k < n; ++k)
      if (a[i][k])
        for (std::size_t j = 0; j < n; ++j)
          result[i][j] = addmul(result[i][j], a[i][k], transpose_b ? b[j][k] : b[k][j]);
  return result;
}
inline Rows standard(std::size_t n) {
  Rows out(n, SymplecticMarking::Row(n));
  for (std::size_t i = 0; i < n / 2; ++i) {
    out[i][i + n / 2] = 1;
    out[i + n / 2][i] = -1;
  }
  return out;
}
inline calx::linalg::Matrix transpose(const calx::linalg::Matrix& x) {
  calx::linalg::Matrix z(x.n);
  for (std::size_t i = 0; i < x.n; ++i)
    for (std::size_t j = 0; j < x.n; ++j)
      z(i, j) = x(j, i);
  return z;
}
inline void finite(const calx::linalg::Matrix& x) {
  for (double v : x.a)
    if (!std::isfinite(v)) throw std::domain_error("period projection: unresolved energy");
}
} // namespace jacobian_detail

// Integral skew elimination by simultaneous row and column operations.
// Optional cycle rows must themselves be an oriented symplectic marking.
inline SymplecticMarking symplectic_marking(const SymplecticMarking::Rows& cup,
                                            const SymplecticMarking::Rows& cycles = {}) {
  using namespace jacobian_detail;
  const auto n = cup.size();
  if (!n || n % 2) throw std::invalid_argument("symplectic marking: positive even rank required");
  dimensions(cup, n);
  if (!cycles.empty()) dimensions(cycles, n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j)
      if (cup[i][j] != -cup[j][i]) throw std::invalid_argument("symplectic marking: alternating pairing required");
  auto w = cup, p = identity(n), d = identity(n);
  const auto swap = [&](std::size_t i, std::size_t j) {
    if (i == j) return;
    std::swap(p[i], p[j]);
    std::swap(d[i], d[j]);
    std::swap(w[i], w[j]);
    for (auto& row : w)
      std::swap(row[i], row[j]);
  };
  const auto add = [&](std::size_t i, std::size_t j, Int c) {
    if (!c) return;
    for (std::size_t t = 0; t < n; ++t) {
      p[i][t] = addmul(p[i][t], c, p[j][t]);
      d[j][t] = addmul(d[j][t], -c, d[i][t]);
      if (t != i) {
        w[i][t] = addmul(w[i][t], c, w[j][t]);
        w[t][i] = -w[i][t];
      }
    }
  };
  for (std::size_t k = 0; k < n; k += 2) {
    const auto r = k + 1;
    // Prefer an existing unit, and stop changing the pivot as soon as it
    // becomes one. Unneeded Bezout steps can inflate a later block severely.
    std::size_t a = k, b = r;
    for (std::size_t i = k; i < n; ++i)
      for (std::size_t j = i + 1; j < n; ++j)
        if (w[i][j] && (!w[a][b] || std::abs(w[i][j]) < std::abs(w[a][b]))) {
          a = i;
          b = j;
        }
    swap(k, a);
    swap(r, b);
    for (std::size_t j = r + 1; j < n; ++j)
      while (w[k][j] && std::abs(w[k][r]) != 1) {
        add(r, j, -(w[k][r] / w[k][j]));
        swap(r, j);
      }
    if (std::abs(w[k][r]) != 1) throw std::invalid_argument("symplectic marking: pairing must be unimodular");
    if (w[k][r] < 0) swap(k, r);
    for (std::size_t j = r + 1; j < n; ++j) {
      add(j, k, w[r][j]);
      add(j, r, -w[k][j]);
    }
  }
  // Interleaved pairs to block order.
  SymplecticMarking out;
  for (std::size_t type : {0u, 1u})
    for (std::size_t j = type; j < n; j += 2) {
      out.forms.push_back(std::move(p[j]));
      out.cycles.push_back(std::move(d[j]));
    }
  const auto J = standard(n);
  if (!cycles.empty()) {
    // Relative cycle change M = cycles P^T, hence M^{-T} = -J M J for a
    // symplectic change. Verify the orientation and both pairings below.
    const auto m = multiply(cycles, out.forms, true);
    auto dual = multiply(multiply(J, m), J);
    for (auto& row : dual)
      for (auto& v : row)
        v = -v;
    out.forms = multiply(dual, out.forms);
    out.cycles = cycles;
  }
  if (multiply(out.cycles, out.forms, true) != identity(n) || multiply(multiply(out.forms, cup), out.forms, true) != J)
    throw std::invalid_argument("symplectic marking: cycles must form oriented symplectic pairs");
  return out;
}

struct PeriodProjection {
  PeriodMatrix periods;
  calx::linalg::Matrix metric;         // compatible Gram matrix
  calx::linalg::Matrix star;           // columns give the normalized star on real harmonic cohomology
  std::vector<double> singular_values; // raw star in orthonormal coordinates, including both partners
  double residual;                     // 1-norm of star^2 + I
};

// Input G in a marking with wedge J. Whiten with G = L L^T, polar-normalize
// B = L^-1 J L^-T, and undo whitening. See jacobian.md (2)-(4).
inline PeriodProjection project_periods(const calx::linalg::Matrix& energy) {
  using Mat = calx::linalg::Matrix;
  using namespace jacobian_detail;
  const auto n = energy.n, g = n / 2;
  if (!n || n % 2 || energy.a.size() / n != n || energy.a.size() % n)
    throw std::invalid_argument("period projection: positive even matrix order required");
  finite(energy);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (energy(i, j) != energy(j, i)) throw std::invalid_argument("period projection: energy must be symmetric");
  const auto decomposition = calx::linalg::cholesky(energy);
  if (!decomposition.positive_definite) throw std::invalid_argument("period projection: positive energy required");
  const auto& L = decomposition.l;
  Mat inv(n), J(n);
  for (std::size_t i = 0; i < g; ++i) {
    J(i, i + g) = 1;
    J(i + g, i) = -1;
  }
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j <= i; ++j) {
      double x = i == j ? 1. : 0.;
      for (std::size_t k = j; k < i; ++k)
        x -= L(i, k) * inv(k, j);
      inv(i, j) = x / L(i, i);
    }
  finite(inv);
  if (!(calx::linalg::norm1(L) * calx::linalg::norm1(inv) < 1.e6))
    throw std::domain_error("period projection: ill-conditioned energy");
  auto B = inv * J * transpose(inv);
  const auto scale = calx::linalg::norm1(B);
  if (!(scale > 0 && std::isfinite(scale))) throw std::domain_error("period projection: unresolved wedge");
  for (auto& x : B.a)
    x /= scale;
  const auto eigen = calx::linalg::symmetric_eigen(transpose(B) * B);
  if (!(eigen.values.front() > 1.e-12 * eigen.values.back()))
    throw std::domain_error("period projection: unresolved star");
  auto weighted = L * eigen.vectors;
  std::vector<double> spectrum;
  for (std::size_t j = 0; j < n; ++j) {
    const double sigma = scale * std::sqrt(eigen.values[j]);
    if (!(sigma > 0 && std::isfinite(sigma))) throw std::domain_error("period projection: unresolved singular value");
    spectrum.push_back(sigma);
    for (std::size_t i = 0; i < n; ++i)
      weighted(i, j) *= std::sqrt(sigma);
  }
  auto compatible = weighted * transpose(weighted);
  auto star = -1. * (J * compatible);
  const auto defect = star * star + Mat::identity(n);
  finite(defect);
  const double residual = calx::linalg::norm1(defect);
  if (residual > 1.e-7) throw std::domain_error("period projection: polar normalization lost precision");

  Mat C(g), D(g);
  for (std::size_t i = 0; i < g; ++i)
    for (std::size_t j = 0; j < g; ++j) {
      C(i, j) = compatible(i, j + g);
      D(i, j) = compatible(i + g, j + g);
    }
  // Upper-right block C = -X Y^-1, lower-right block D = Y^-1.
  const auto f = calx::linalg::cholesky(D);
  if (!f.positive_definite) throw std::domain_error("period projection: lost positivity");
  Mat Y(g);
  for (std::size_t j = 0; j < g; ++j) {
    std::vector<double> e(g);
    e[j] = 1.;
    const auto column = calx::linalg::cholesky_solve(f, e);
    for (std::size_t i = 0; i < g; ++i)
      Y(i, j) = column[i];
  }
  const auto X = -1. * (C * Y);
  PeriodMatrix::Rows tau(g, PeriodMatrix::Point(g));
  for (std::size_t i = 0; i < g; ++i)
    for (std::size_t j = 0; j <= i; ++j)
      tau[i][j] = tau[j][i] = {.5 * (X(i, j) + X(j, i)), .5 * (Y(i, j) + Y(j, i))};
  return {PeriodMatrix(std::move(tau)), std::move(compatible), std::move(star), std::move(spectrum), residual};
}

class SurfaceJacobian {
  using Form = SurfacePeriods::Form;
  using Path = SurfacePeriods::Path;
  SurfacePeriods surface_;
  SymplecticMarking marking_;
  std::vector<Form> forms_;
  calx::linalg::Matrix energy_;
  PeriodProjection projection_;

  static SymplecticMarking mark(const SurfacePeriods& surface, const std::vector<Path>& paths) {
    const auto& integral = surface.integral_basis();
    const auto n = integral.size();
    if (!n) throw std::invalid_argument("surface Jacobian: positive genus required");
    if (!paths.empty() && paths.size() != n) throw std::invalid_argument("surface Jacobian: expected all A then B cycles");
    SymplecticMarking::Rows omega(n, SymplecticMarking::Row(n)), cycles;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) {
        omega[i][j] = jacobian_detail::integer(surface.wedge(integral[i], integral[j]));
        omega[j][i] = -omega[i][j];
      }
    for (const auto& path : paths) {
      if (path.size() < 2 || path.front() != path.back())
        throw std::invalid_argument("surface Jacobian: expected closed loops");
      auto& row = cycles.emplace_back();
      for (const auto& a : integral)
        row.push_back(jacobian_detail::integer(surface.integrate(a, path)));
    }
    return symplectic_marking(omega, cycles);
  }

  static std::vector<Form> normalize(const SurfacePeriods& surface, const SymplecticMarking& marking) {
    std::vector<Form> forms;
    for (const auto& row : marking.forms)
      forms.push_back(surface.harmonic(Form(row.begin(), row.end())));
    return forms;
  }

  static calx::linalg::Matrix gram(const SurfacePeriods& surface, const std::vector<Form>& forms) {
    calx::linalg::Matrix energy(forms.size());
    for (std::size_t i = 0; i < forms.size(); ++i)
      for (std::size_t j = 0; j <= i; ++j)
        energy(i, j) = energy(j, i) = surface.inner(forms[i], forms[j]);
    return energy;
  }

public:
  // With no paths, derive an integral symplectic basis from the tree-cotree pairing.
  explicit SurfaceJacobian(SurfacePeriods data, const std::vector<Path>& paths = {})
      : surface_(std::move(data)), marking_(mark(surface_, paths)), forms_(normalize(surface_, marking_)),
        energy_(gram(surface_, forms_)), projection_(project_periods(energy_)) {}
  const SurfacePeriods& surface() const { return surface_; }
  const SymplecticMarking& marking() const { return marking_; }
  const std::vector<Form>& harmonic_basis() const { return forms_; }
  const calx::linalg::Matrix& energy() const { return energy_; }
  const PeriodProjection& projection() const { return projection_; }
  const PeriodMatrix& periods() const { return projection_.periods; }
  std::size_t genus() const { return surface_.genus(); }

  // A lift of the Abel-Jacobi difference along a specified oriented edge path.
  PeriodMatrix::Point integrate(std::span<const std::size_t> path) const {
    const auto g = genus();
    PeriodMatrix::Point result(g);
    for (std::size_t j = 0; j < g; ++j) {
      result[j] += surface_.integrate(forms_[j], path);
      const auto b = surface_.integrate(forms_[g + j], path);
      for (std::size_t i = 0; i < g; ++i)
        result[i] += periods()(i, j) * b;
    }
    for (const auto z : result)
      if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
        throw std::domain_error("surface Jacobian: Abel integral overflow");
    return result;
  }
};

} // namespace physis::geometry

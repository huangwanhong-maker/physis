// A marked principally polarized complex torus C^g / (Z^g + tau Z^g).
// All periods and arguments are dimensionless. See geometry/jacobian.md, (1)-(5).
#pragma once

#include <calx/linalg/cholesky.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry {

class PeriodMatrix {
public:
  using Scalar = std::complex<double>;
  using Point = std::vector<Scalar>;
  using Rows = std::vector<Point>;
  struct Reduction {
    Point point; // z = point + a + tau b
    std::vector<std::int64_t> a, b;
  };

private:
  Rows values_;
  calx::linalg::Cholesky factor_;
  std::vector<double> radii_;

  static double finite(double x) {
    if (!std::isfinite(x)) throw std::domain_error("period matrix: unresolved coordinate");
    return x;
  }
  static std::int64_t shift(long double x) {
    if (!(std::abs(x) < 0x1p48L)) throw std::domain_error("period matrix: period count too large");
    return static_cast<std::int64_t>(std::floor(x + .5L));
  }

public:
  explicit PeriodMatrix(Rows values) : values_(std::move(values)) {
    const auto g = genus();
    if (!g) throw std::invalid_argument("period matrix: positive genus required");
    for (const auto& row : values_)
      if (row.size() != g) throw std::invalid_argument("period matrix: square matrix required");
    calx::linalg::Matrix y(g);
    for (std::size_t i = 0; i < g; ++i)
      for (std::size_t j = 0; j < g; ++j) {
        finite(values_[i][j].real());
        y(i, j) = finite(values_[i][j].imag());
        if (values_[i][j] != values_[j][i]) throw std::invalid_argument("period matrix: symmetric matrix required");
      }
    factor_ = calx::linalg::cholesky(y);
    if (!factor_.positive_definite) throw std::invalid_argument("period matrix: imaginary part must be positive definite");
    // Row norms of Y^{-1/2} bound projections of shifted Gaussian ellipsoids.
    double inverse_norm = 0;
    for (std::size_t i = 0; i < g; ++i) {
      std::vector<double> e(g);
      e[i] = 1;
      const auto column = calx::linalg::cholesky_solve(factor_, e);
      double total = 0;
      for (double v : column)
        total += std::abs(v);
      inverse_norm = std::max(inverse_norm, finite(total));
      radii_.push_back(finite(std::sqrt(column[i])));
    }
    if (!(calx::linalg::norm1(y) * inverse_norm < 1.e11))
      throw std::domain_error("period matrix: ill-conditioned imaginary part");
  }

  std::size_t genus() const { return values_.size(); }
  const Rows& rows() const { return values_; }
  Scalar operator()(std::size_t i, std::size_t j) const { return values_.at(i).at(j); }
  const calx::linalg::Matrix& lower_factor() const { return factor_.l; }
  const std::vector<double>& coordinate_radii() const { return radii_; }

  // Fractional B-periods v = Im(tau)^{-1} Im(z), before subtracting lattice shifts.
  std::vector<double> vertical(const Point& z) const {
    if (z.size() != genus()) throw std::invalid_argument("period matrix: point dimension mismatch");
    std::vector<double> y;
    for (const auto& x : z) {
      finite(x.real());
      y.push_back(finite(x.imag()));
    }
    auto v = calx::linalg::cholesky_solve(factor_, y);
    for (double x : v)
      finite(x);
    return v;
  }

  Reduction reduce(const Point& z) const {
    const auto v = vertical(z);
    const auto g = genus();
    Reduction out{Point(g), std::vector<std::int64_t>(g), std::vector<std::int64_t>(g)};
    for (std::size_t i = 0; i < g; ++i) {
      out.b[i] = shift(v[i]);
      long double x = z[i].real();
      for (std::size_t j = 0; j < g; ++j)
        x -= static_cast<long double>(values_[i][j].real()) * v[j];
      out.a[i] = shift(x);
    }
    for (std::size_t i = 0; i < g; ++i) {
      std::complex<long double> w(z[i]);
      w -= static_cast<long double>(out.a[i]);
      for (std::size_t j = 0; j < g; ++j)
        w -= std::complex<long double>(values_[i][j]) * static_cast<long double>(out.b[j]);
      out.point[i] = {finite(static_cast<double>(w.real())), finite(static_cast<double>(w.imag()))};
    }
    return out;
  }
};

} // namespace physis::geometry

// Affine Lindblad dynamics in orthonormal, traceless Hermitian coordinates.
// Keep the trace direction out of singular values and spectral projectors.
#pragma once

#include <physis/quantum/currents.hpp>

namespace physis::quantum::open::relaxation {

namespace alg = calx::linalg;
namespace util = currents::impl;
using Matrix = alg::Matrix;
using Vector = std::vector<double>;

namespace impl {
inline Matrix normalized(Matrix a, double scale) {
  if (scale > 0) for (auto& x : a.a) x /= scale;
  return a;
}

inline Matrix propagator(const Matrix& g, double t) {
  detail::duration(t);
  auto a = t * g;
  if (util::norm(a) > 1e6) throw std::range_error("relaxation: propagation interval too large");
  auto e = alg::expm(a);
  util::norm(e);
  return e;
}

inline void hermitian(const Operator& x, std::size_t n) {
  detail::check(x, n);
  if (detail::norm(x - dagger(x)) > 1e-10 * detail::norm(x))
    throw std::invalid_argument("relaxation: expected a Hermitian operator");
}

inline double euclidean(std::span<const double> v) {
  double h = 0;
  for (double x : v) h = std::hypot(h, x);
  return util::finite(h);
}

struct Singular {
  Vector values; // ascending
  Vector right;  // maximizing unit vector
};

// A symmetric dilation avoids squaring the condition number at small gaps.
inline Singular singular(const Matrix& a) {
  const double scale = util::norm(a);
  const auto n = a.n;
  Vector right(n);
  if (scale == 0) {
    right[0] = 1;
    return {Vector(n), right};
  }
  Matrix b(2*n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j)
      b(i,n+j) = b(n+j,i) = a(i,j) / scale;
  const auto spec = alg::symmetric_eigen(b);
  Vector values(n);
  for (std::size_t i = 0; i < n; ++i) {
    values[i] = std::max(0., util::finite(scale * spec.values[n+i]));
    right[i] = spec.vectors(i+n,2*n-1);
  }
  const auto h = euclidean(right);
  if (h < .5) throw std::runtime_error("relaxation: unresolved singular vector");
  for (auto& v : right) v /= h;
  return {values, right};
}

// ||X||_1 <= c_d ||X||_HS for traceless Hermitian X.
inline double trace_factor(std::size_t d) {
  return 2 * std::sqrt(double(d*d/4) / double(d));
}

inline double trace_norm(const Operator& x) {
  double s = 0;
  for (double w : detail::eigen(x).values) s += std::abs(w);
  return util::finite(s);
}
} // namespace impl

class Dynamics {
  Lindbladian model_;
  Basis basis_;
  Matrix g_;
  Vector b_;

public:
  explicit Dynamics(const Lindbladian& l) {
    if (l.n < 2 || l.n > 10) throw std::invalid_argument("relaxation: dimension must be 2 to 10");
    detail::model(l, 1e-11);
    // Rebuild from the physical inputs. Ignore any stale doubled generator.
    model_ = lindbladian(detail::remove_scalar(l.hamiltonian), l.jumps);
    basis_ = util::traceless(l.n);
    const auto n = basis_.size();
    // Even exact zero derivatives can have a roundoff-size skew part.
    auto image = [&](const Operator& x) {
      auto y = model_.apply(x);
      return project(.5*y + .5*dagger(y));
    };
    g_ = Matrix(n);
    for (std::size_t j = 0; j < n; ++j) {
      auto column = image(basis_[j]);
      for (std::size_t i = 0; i < n; ++i) g_(i,j) = column[i];
    }
    b_ = image(origin());
    util::norm(g_);
  }

  const Lindbladian& model() const { return model_; }
  const Basis& basis() const { return basis_; }
  const Matrix& generator() const { return g_; }
  const Vector& drift() const { return b_; }
  std::size_t dimension() const { return model_.n; }
  Operator origin() const { return (1. / dimension()) * Operator::identity(dimension()); }

  // Drops the trace component. component(project(rho)) = rho - I/d for states.
  Vector project(const Operator& x) const {
    impl::hermitian(x, dimension());
    Vector v;
    for (const auto& a : basis_) v.push_back(util::finite(detail::inner(a, x)));
    return v;
  }

  Operator component(std::span<const double> v) const {
    if (v.size() != g_.n) throw std::invalid_argument("relaxation: coordinate count");
    Operator x(dimension());
    for (std::size_t i = 0; i < g_.n; ++i) detail::add(x, util::finite(v[i]), basis_[i]);
    detail::check(x, dimension());
    return x;
  }

  Matrix affine() const {
    Matrix a(g_.n + 1);
    for (std::size_t i = 0; i < g_.n; ++i) {
      for (std::size_t j = 0; j < g_.n; ++j) a(i,j) = g_(i,j);
      a(i,g_.n) = b_[i];
    }
    return a;
  }

  Matrix transfer(double t) const { return impl::propagator(g_, t); }

  Operator evolve(const Operator& initial, double t) const {
    detail::state(model_, initial);
    auto v = project(initial);
    v.push_back(1.);
    auto y = util::act(impl::propagator(affine(), t), v);
    y.pop_back();
    auto state = origin() + component(y);
    detail::state(model_, state);
    return state;
  }

  Operator steady() const {
    const double scale = util::norm(g_);
    if (!scale) throw std::domain_error("relaxation: stationary state is not unique");
    auto b = b_;
    for (auto& x : b) x /= -scale;
    auto v = util::act(util::inverse(impl::normalized(g_, scale), 1e-10), b);
    auto rho = origin() + component(v);
    detail::state(model_, rho);
    if (detail::norm(model_.apply(rho)) / scale > 1e-9)
      throw std::runtime_error("relaxation: stationary residual");
    return rho;
  }

  // Individual QR poles are ill-conditioned near defective points.
  std::vector<Complex> poles() const {
    auto scale = util::norm(g_);
    auto values = alg::eigenvalues(impl::normalized(g_, scale));
    for (auto& z : values) {
      z *= scale;
      util::finite(std::abs(z));
    }
    return values;
  }
};

struct Abscissae {
  double spectral;      // max real part of a pole
  double numerical;     // right derivative of ||exp(tG)||_2 at zero
  double nonnormality;  // ||[G,G^T]||_F / ||G||_F^2
};

inline Abscissae abscissae(const Dynamics& d) {
  double alpha = -std::numeric_limits<double>::infinity();
  for (auto z : d.poles()) alpha = std::max(alpha, z.real());
  double scale = impl::euclidean(d.generator().a);
  if (!scale) return {0, 0, 0};
  auto g = impl::normalized(d.generator(), scale), gt = alg::transpose(g);
  return {alpha, util::finite(scale * alg::symmetric_eigen(.5 * (g + gt)).values.back()),
          impl::euclidean((g*gt - gt*g).a)};
}
} // namespace physis::quantum::open::relaxation

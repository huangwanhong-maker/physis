// Geometry of infinitesimal changes to a monitored Lindblad model.
// The quantum information rate uses the full joint output. Counting
// information is a separate lower bound from the long-time means.
#pragma once

#include "rare_response.hpp"
#include <calx/linalg/eigen.hpp>

namespace physis::quantum::open::rare {

// Derivatives with respect to a real parameter. Report probabilities
// and marks remain fixed. Background entries are d log(rate).
struct Tangent {
  Operator hamiltonian;
  std::vector<Operator> jumps;
  Vector background;
};

struct Resolution {
  Vector eigenvalues;
  Matrix eigenvectors; // ascending eigenvalues, vectors in columns
  double cutoff = 0;
  std::size_t rank = 0;
};

struct Information {
  Vector mean;
  Matrix covariance;
  calx::linalg::Rectangular derivative;
  Matrix quantum, imaginary;       // real and imaginary parts of 4 x the Markov covariance
  Matrix floor;                    // current variance floor from all resolved perturbations
  Matrix from_means;               // information accessible by linear combinations of the totals
  Resolution parameters, currents; // decompositions of quantum and covariance
};

namespace impl {
inline Resolution resolve(const Matrix& gram, double raw, double tolerance) {
  const double scale = currents::impl::norm(gram);
  auto a = gram;
  if (scale)
    for (auto& x : a.a)
      x /= scale;
  auto e = calx::linalg::symmetric_eigen(a);
  for (auto& x : e.values)
    x = finite(x * scale);
  // Near destructive cancellation apply a second threshold based on
  // the size before projection (or the raw shot contribution).
  const double cutoff =
      std::max(tolerance * std::max(0., e.values.back()), 64 * std::numeric_limits<double>::epsilon() * raw);
  if (e.values.front() < -cutoff) throw std::domain_error("rare: indefinite long-time information or covariance");
  std::size_t rank = 0;
  for (double x : e.values)
    rank += x > cutoff;
  return {std::move(e.values), std::move(e.vectors), cutoff, rank};
}

// Form A Gram^+ A^T from the resolved eigenpairs. Restricting the
// parameter or signal subspace weakens the lower bound.
inline Matrix contracted(const Resolution& r, const calx::linalg::Rectangular& a, bool transpose) {
  const auto n = transpose ? a.cols : a.rows;
  Matrix result(n);
  Vector v(n);
  for (std::size_t k = r.eigenvalues.size() - r.rank; k < r.eigenvalues.size(); ++k) {
    const double scale = std::sqrt(r.eigenvalues[k]);
    for (std::size_t i = 0; i < n; ++i) {
      double x = 0;
      for (std::size_t j = 0; j < r.eigenvalues.size(); ++j)
        x = std::fma(transpose ? a(j, i) : a(i, j), r.eigenvectors(j, k), x);
      v[i] = finite(x / scale);
      for (std::size_t j = 0; j <= i; ++j)
        result(i, j) = result(j, i) = finite(std::fma(v[i], v[j], result(i, j)));
    }
  }
  return result;
}
} // namespace impl

inline Information information(const Lindbladian& original, const Detector& d, std::span<const Tangent> parameters,
                               double tolerance = 1e-9) {
  detail::model(original, 1e-11);
  const auto n = original.n, m = original.jumps.size(), size = parameters.size();
  if (!size || size > std::vector<double>().max_size() / size)
    throw std::invalid_argument("rare: invalid number of controls");
  const Lindbladian l{n, impl::center(original.hamiltonian), original.jumps, {}};
  const currents::Monitor monitor(l, d, tolerance);
  const auto& rho = monitor.dynamics().steady;
  const impl::Reduced inverse(l, tolerance);
  Information out;
  out.mean = monitor.mean();
  out.covariance = impl::covariance(monitor);
  out.derivative = calx::linalg::Rectangular(d.outputs, size);
  out.quantum = Matrix(size);
  out.imaginary = Matrix(size);
  std::vector<Basis> horizontal;
  double raw = 0;
  for (std::size_t a = 0; a < size; ++a) {
    const auto& t = parameters[a];
    if (t.jumps.size() != m || t.background.size() != d.background.size())
      throw std::invalid_argument("rare: inconsistent tangent channels");
    detail::model({n, t.hamiltonian, t.jumps, {}}, 1e-11);
    for (double x : t.background)
      if (!std::isfinite(x)) throw std::invalid_argument("rare: nonfinite log-rate tangent");

    auto k = impl::center(t.hamiltonian);
    auto source = Complex(0, -1) * (k * rho - rho * k);
    for (std::size_t j = 0; j < m; ++j) {
      const auto& jump = l.jumps[j];
      const auto& da = t.jumps[j];
      const auto w = dagger(jump) * da;
      const auto loss = w + dagger(w);
      const auto gain = da * rho * dagger(jump);
      detail::add(source, 1., gain + dagger(gain) - .5 * (loss * rho + rho * loss));
      detail::add(k, Complex(0, .5), w - dagger(w));
    }
    // The state response on the traceless space and the associated
    // observable Poisson equation use transposed reduced generators.
    const auto change = inverse.solve(source, rho);
    const auto p = inverse.adjoint(k);
    auto& fields = horizontal.emplace_back();
    Vector gradient(d.outputs);
    for (std::size_t j = 0; j < m; ++j) {
      const auto& jump = l.jumps[j];
      const auto& da = t.jumps[j];
      const auto derivative = impl::finite(detail::inner(jump, 2. * (da * rho) + jump * change));
      for (const auto& mark : d.jumps[j])
        currents::impl::add(gradient, derivative * mark.probability, mark.increments);
      // A unitary change of system frame removes k up to a scalar.
      const auto correction = Complex(0, -1) * (p * jump - jump * p);
      fields.push_back(da + correction);
      raw = impl::finite(raw + 4 * (detail::inner(da, da) + detail::inner(correction, correction)));
    }
    for (std::size_t j = 0; j < d.background.size(); ++j) {
      const auto& dark = d.background[j];
      currents::impl::add(gradient, dark.rate * t.background[j], dark.increments);
    }
    for (std::size_t i = 0; i < d.outputs; ++i)
      out.derivative(i, a) = gradient[i];

    // Complex Gram matrix. A phase change to a radiated field can
    // carry information even when the counting law is unchanged.
    for (std::size_t b = 0; b <= a; ++b) {
      Complex v = 0;
      for (std::size_t j = 0; j < m; ++j)
        v += 4. * trace(dagger(fields[j]) * horizontal[b][j] * rho);
      for (std::size_t j = 0; j < d.background.size(); ++j)
        v += d.background[j].rate * t.background[j] * parameters[b].background[j];
      out.quantum(a, b) = out.quantum(b, a) = impl::finite(v.real());
      if (a != b) {
        out.imaginary(a, b) = impl::finite(v.imag());
        out.imaginary(b, a) = -v.imag();
      }
    }
  }
  out.parameters = impl::resolve(out.quantum, raw, tolerance);
  out.currents = impl::resolve(out.covariance, currents::impl::norm(monitor.shot()), tolerance);
  out.floor = impl::contracted(out.parameters, out.derivative, false);
  out.from_means = impl::contracted(out.currents, out.derivative, true);
  return out;
}

} // namespace physis::quantum::open::rare

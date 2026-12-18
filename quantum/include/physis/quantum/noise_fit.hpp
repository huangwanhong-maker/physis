// Reconstruction in measurement space. See quantum/noise.md. The derivative used for the
// identifiability check contains only data, even if the reconstruction uses a prior penalty.
#pragma once

#include <physis/quantum/noise.hpp>
#include <calx/linalg/qr.hpp>

#include <optional>

namespace physis::quantum::noise {

// A measured contrast with known standard uncertainty and readout calibration.
// Model: offset + visibility * exp(-response . power). Errors independent across rows.
struct Datum {
  std::vector<double> response;
  double measured;
  double uncertainty;
  double visibility = 1, offset = 0;
};

namespace detail {
using calx::linalg::Rectangular;

inline double attenuation(const Datum& row, std::span<const double> power) {
  if (row.response.size() != power.size() || power.empty() || !positive(row.uncertainty) ||
      !std::isfinite(row.visibility) || !std::isfinite(row.offset) || !std::isfinite(row.measured))
    throw std::invalid_argument("noise: invalid spectroscopy measurement or parameter count");
  double chi = 0;
  for (std::size_t j = 0; j < power.size(); ++j) {
    if (!nonnegative(power[j]) || !nonnegative(row.response[j]))
      throw std::invalid_argument("noise: expected nonnegative responses and powers");
    chi += row.response[j] * power[j];
  }
  return row.visibility * std::exp(-checked(chi));
}

inline std::vector<double> slope(const Datum& row, std::span<const double> power) {
  const double w = attenuation(row, power);
  std::vector<double> result(power.size());
  for (std::size_t j = 0; j < power.size(); ++j)
    result[j] = checked(-w * row.response[j] / row.uncertainty);
  return result;
}

inline Rectangular table(std::size_t m, std::size_t n) {
  if (n && m > std::vector<double>().max_size() / n) throw std::length_error("noise: excessive design dimensions");
  return Rectangular(m, n);
}
} // namespace detail

inline double predict(const Datum& row, std::span<const double> power) {
  return detail::checked(row.offset + detail::attenuation(row, power));
}

struct Contrast {
  double standard_error;
  std::vector<double> weights; // delta estimate = weights . delta measurements
};

// First-order bias in the linear estimate per unit of an omitted independent
// component. Supply, for instance, line(seq_i,omega) for each row to map leakage.
inline double leakage(const Contrast& estimate, std::span<const Datum> data, std::span<const double> power,
                      std::span<const double> response) {
  if (data.empty() || data.size() != response.size() || estimate.weights.size() != data.size())
    throw std::invalid_argument("noise: leakage requires one response and weight per observation");
  long double result = 0;
  for (std::size_t i = 0; i < data.size(); ++i) {
    if (!detail::nonnegative(response[i]) || !std::isfinite(estimate.weights[i]))
      throw std::invalid_argument("noise: invalid omitted component or contrast weights");
    result -= static_cast<long double>(estimate.weights[i]) * detail::attenuation(data[i], power) * response[i];
  }
  return detail::checked(static_cast<double>(result));
}

struct Gain {
  bool adds_direction;
  // Log determinant ratio within the current estimable subspace, defined only for a redundant direction.
  std::optional<double> log_information_ratio;
};

// Local *data-only* information in an unconstrained tangent space. A contrast c may have a
// finite information bound even when some individual powers cannot be estimated.
class Information {
  calx::linalg::Qr qr_;
  std::vector<double> sigma_, power_;

public:
  Information(std::span<const Datum> data, std::span<const double> power, double tolerance = 1e-10)
      : power_(power.begin(), power.end()) {
    if (data.empty() || !detail::positive(tolerance) || tolerance >= 1)
      throw std::invalid_argument("noise: invalid design or relative rank tolerance");
    auto jacobian = detail::table(data.size(), power.size());
    for (std::size_t i = 0; i < data.size(); ++i) {
      const auto row = detail::slope(data[i], power);
      sigma_.push_back(data[i].uncertainty);
      for (std::size_t j = 0; j < power.size(); ++j)
        jacobian(i, j) = row[j];
    }
    qr_ = calx::linalg::qr(std::move(jacobian), true, tolerance);
    for (double entry : qr_.factors.a)
      detail::checked(entry);
  }
  std::size_t rank() const noexcept { return qr_.rank; }

  // With J P = Q R solve R^T u = P^T c. Only if every redundant equation is
  // satisfied does Q u give a locally unbiased minimum-variance weighting.
  std::optional<Contrast> contrast(std::span<const double> c) const {
    if (c.size() != power_.size()) throw std::invalid_argument("noise: contrast has wrong length");
    std::vector<double> rhs(rank());
    double scale = 0;
    for (std::size_t j = 0; j < c.size(); ++j) {
      if (!std::isfinite(c[j])) throw std::invalid_argument("noise: non-finite contrast");
      scale = std::max(scale, std::abs(c[j]));
      if (j < rank()) rhs[j] = c[qr_.permutation[j]];
    }
    auto u = calx::linalg::solve_upper_transpose(calx::linalg::r_factor(qr_), rhs);
    double error = 0;
    for (double x : u)
      error = std::hypot(error, x);
    detail::checked(error);
    for (std::size_t j = rank(); j < c.size(); ++j) {
      double miss = c[qr_.permutation[j]];
      for (std::size_t k = 0; k < rank(); ++k)
        miss -= u[k] * qr_.factors(k, j);
      if (std::abs(detail::checked(miss)) > qr_.tolerance * scale) return std::nullopt;
    }
    u.resize(sigma_.size());
    auto weights = calx::linalg::apply_q(qr_, u);
    for (std::size_t i = 0; i < weights.size(); ++i)
      weights[i] = detail::checked(weights[i] / sigma_[i]);
    return Contrast{error, std::move(weights)};
  }

  // A proposed independent measurement. Its measured value is ignored.
  Gain forecast(const Datum& proposal) const {
    const auto c = contrast(detail::slope(proposal, power_));
    if (!c) return {true, std::nullopt};
    const double z = c->standard_error;
    return {false, z > 1 ? 2 * std::log(std::hypot(1., z)) : std::log1p(z * z)};
  }
};

struct FitOptions {
  // L contributes ||L power||^2. Use first differences between adjacent excess
  // band heights for smoothing, keeping a white floor separate.
  std::vector<std::vector<double>> penalty;
  std::vector<double> initial;
  std::size_t max_iterations = 200;
  double tolerance = 1e-7;
};

enum class Stop { converged, iteration_limit, no_finite_optimum, extinguished, stalled };

struct Reconstruction {
  std::vector<double> power;
  double chi_square = 0, penalty_square = 0, projected_gradient = 0;
  std::size_t iterations = 0;
  Stop stop = Stop::stalled;
  bool converged() const noexcept { return stop == Stop::converged; }
};

namespace detail {
struct Linearization {
  Rectangular jacobian;
  std::vector<double> residual;
  double chi_square = 0, penalty_square = 0;
  long double objective = 0;
};

inline Linearization linearize(std::span<const Datum> data, const FitOptions& opts, std::span<const double> x) {
  const std::size_t m = data.size() + opts.penalty.size();
  if (m < data.size()) throw std::length_error("noise: excessive penalty dimensions");
  Linearization out{table(m, x.size()), std::vector<double>(m)};
  for (std::size_t i = 0; i < m; ++i) {
    double r = 0;
    if (i < data.size()) {
      const auto& row = data[i];
      const double w = attenuation(row, x);
      r = checked((row.offset + w - row.measured) / row.uncertainty);
      for (std::size_t j = 0; j < x.size(); ++j)
        out.jacobian(i, j) = checked(-w * row.response[j] / row.uncertainty);
      out.chi_square += r * r;
    } else {
      const auto& row = opts.penalty[i - data.size()];
      if (row.size() != x.size()) throw std::invalid_argument("noise: penalty has wrong width");
      for (std::size_t j = 0; j < x.size(); ++j) {
        if (!std::isfinite(row[j])) throw std::invalid_argument("noise: non-finite penalty");
        out.jacobian(i, j) = row[j];
        r += row[j] * x[j];
      }
      out.penalty_square += r * r;
    }
    out.residual[i] = r;
    out.objective += static_cast<long double>(r) * r;
  }
  checked(static_cast<double>(out.objective));
  return out;
}

// Scaled Gauss-Newton step, with a diagonal Levenberg term. Keep any zero components
// that would move out of the orthant fixed and re-solve on the smaller face.
inline std::vector<double> direction(const Linearization& system, std::span<const double> x,
                                     const std::vector<double>& gradient, const std::vector<double>& norm,
                                     double damping) {
  const auto& J = system.jacobian;
  std::vector<std::size_t> free;
  for (std::size_t j = 0; j < x.size(); ++j)
    if (norm[j] > 0 && (x[j] > 0 || gradient[j] < 0)) free.push_back(j);
  std::vector<double> step(x.size());
  while (!free.empty()) {
    if (J.rows > std::numeric_limits<std::size_t>::max() - free.size())
      throw std::length_error("noise: Jacobian too large");
    auto A = table(J.rows + free.size(), free.size());
    std::vector<double> rhs(A.rows);
    for (std::size_t i = 0; i < J.rows; ++i)
      rhs[i] = -system.residual[i];
    for (std::size_t k = 0; k < free.size(); ++k) {
      const auto j = free[k];
      for (std::size_t i = 0; i < J.rows; ++i)
        A(i, k) = J(i, j) / norm[j];
      A(J.rows + k, k) = std::sqrt(damping);
    }
    const auto scaled = calx::linalg::least_squares(calx::linalg::qr(std::move(A)), rhs);
    std::vector<std::size_t> retained;
    for (std::size_t k = 0; k < free.size(); ++k) {
      const auto j = free[k];
      if (x[j] == 0 && scaled[k] < 0) {
        step[j] = 0;
        continue;
      }
      step[j] = checked(scaled[k] / norm[j]);
      retained.push_back(j);
    }
    if (free.size() == retained.size()) break;
    free = std::move(retained);
  }
  return step;
}
} // namespace detail

// Local constrained least squares on the original observations. There is no log transform,
// clipping, assumption of a unique optimum, or substitution of penalty rank for data rank.
inline Reconstruction reconstruct(std::span<const Datum> data, const FitOptions& opts = {}) {
  if (data.empty() || data[0].response.empty() || !detail::positive(opts.tolerance) || !opts.max_iterations)
    throw std::invalid_argument("noise: invalid reconstruction design or stopping rule");
  const std::size_t n = data.front().response.size();
  Reconstruction result;
  auto& x = result.power;
  x = opts.initial.empty() ? std::vector<double>(n) : opts.initial;
  if (x.size() != n) throw std::invalid_argument("noise: wrong initial power dimension");
  auto system = detail::linearize(data, opts, x);
  // An unpenalized column with all affected observations at or past the fully
  // attenuated limit has strictly decreasing loss at every finite power.
  for (std::size_t j = 0; j < n; ++j) {
    bool affected = false, finite_preference = false;
    for (const auto& row : data)
      if (row.response[j] > 0 && row.visibility != 0) {
        affected = true;
        finite_preference |= row.visibility > 0 ? row.measured > row.offset : row.measured < row.offset;
      }
    for (const auto& penalty : opts.penalty)
      finite_preference |= penalty[j] != 0;
    if (affected && !finite_preference) {
      result.chi_square = system.chi_square;
      result.penalty_square = system.penalty_square;
      result.projected_gradient = std::numeric_limits<double>::infinity();
      result.stop = Stop::no_finite_optimum;
      return result;
    }
  }
  double damping = 1e-5;
  for (;;) {
    result.chi_square = system.chi_square;
    result.penalty_square = system.penalty_square;
    const auto& J = system.jacobian;
    std::vector<double> norm(n), gradient(n);
    result.projected_gradient = 0;
    for (std::size_t j = 0; j < n; ++j) {
      for (std::size_t i = 0; i < J.rows; ++i)
        norm[j] = std::hypot(norm[j], J(i, j));
      if (detail::checked(norm[j]) == 0) {
        // A blind control can be valid. Underflow of a previously sensitive column
        // gives no evidence of a finite optimum.
        for (const auto& row : data)
          if (row.visibility != 0 && row.response[j] > 0) {
            result.stop = Stop::extinguished;
            result.projected_gradient = std::numeric_limits<double>::infinity();
            return result;
          }
        continue;
      }
      for (std::size_t i = 0; i < J.rows; ++i)
        gradient[j] += (J(i, j) / norm[j]) * system.residual[i];
      detail::checked(gradient[j]);
      if (x[j] > 0 || gradient[j] < 0)
        result.projected_gradient = std::max(result.projected_gradient, std::abs(gradient[j]));
    }
    if (result.projected_gradient <= opts.tolerance) {
      result.stop = Stop::converged;
      return result;
    }
    if (result.iterations >= opts.max_iterations) {
      result.stop = Stop::iteration_limit;
      return result;
    }
    bool accepted = false;
    for (int retry = 0; retry < 14 && !accepted; ++retry) {
      auto step = detail::direction(system, x, gradient, norm, damping);
      double alpha = 1;
      for (std::size_t j = 0; j < n; ++j)
        if (step[j] < 0) alpha = std::min(alpha, x[j] / (-step[j]));
      for (int trial = 0; trial < 32; ++trial, alpha *= .5) {
        std::vector<double> candidate(n);
        long double slope = 0;
        for (std::size_t j = 0; j < n; ++j) {
          candidate[j] = step[j] < 0 && alpha >= x[j] / (-step[j]) ? 0 : std::max(0., x[j] + step[j] * alpha);
          slope += static_cast<long double>(gradient[j]) * norm[j] * (candidate[j] - x[j]);
        }
        if (!(slope < 0)) break;
        auto test = detail::linearize(data, opts, candidate);
        if (test.objective < system.objective && test.objective <= system.objective + 2e-4L * slope) {
          accepted = true;
          x = std::move(candidate);
          system = std::move(test);
          damping = std::max(damping / 4, 1e-12);
          break;
        }
      }
      if (!accepted) damping *= 10;
    }
    if (!accepted) return result;
    ++result.iterations;
  }
}

} // namespace physis::quantum::noise

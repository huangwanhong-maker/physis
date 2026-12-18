// Stationary current response and two kinetic precision bounds. A
// logarithmic jump-rate perturbation keeps H fixed. A common speed
// perturbation scales H as well. Neither requires assigning a heat cost.
#pragma once

#include "rare.hpp"

namespace physis::quantum::open::rare {

struct Precision {
  double current, variance;                         // asymptotic cumulants per unit time
  double common_response;                           // d current / d log rate, all rates, fixed H
  double common_floor, resolved_floor, speed_floor; // lower bounds on variance
};

struct Response {
  Vector mean, rates; // jump rates in physical channel order, followed by backgrounds
  Matrix covariance, floor;
  calx::linalg::Rectangular derivative; // rows = outputs, columns = log-rate controls
  double activity = 0, speed_correction = 0;
  double speed_information() const { return activity + speed_correction; }

  Precision precision(std::span<const double> weights) const {
    impl::field(weights, mean.size());
    const double current = impl::dot(weights, mean);
    double response = 0;
    for (std::size_t j = 0; j < derivative.cols; ++j)
      response += impl::dot(weights, derivative.column(j));
    auto bound = [](double value, double information) {
      if (information == 0 && value == 0) return 0.;
      if (!(information > 0)) throw std::domain_error("rare: zero information for nonzero response");
      return impl::finite(value * (value / information));
    };
    return {current,
            impl::quadratic(covariance, weights),
            impl::finite(response),
            bound(response, activity),
            impl::quadratic(floor, weights),
            bound(current, speed_information())};
  }
};

namespace impl {
// The inverse of -L only on traceless Hermitian inputs. Remove the
// stationary direction with X -> X - Tr(X) rho before solving.
class Reduced {
  Basis basis_;
  Matrix inverse_;
  double scale_ = 1;

public:
  Reduced(const Lindbladian& l, double tol) : basis_(currents::impl::traceless(l.n)) {
    const auto n = basis_.size();
    if (!n) return;
    Matrix g(n);
    for (std::size_t j = 0; j < n; ++j) {
      auto y = l.apply(basis_[j]);
      for (std::size_t i = 0; i < n; ++i)
        g(i, j) = -detail::inner(basis_[i], y);
    }
    scale_ = currents::impl::norm(g);
    if (!(scale_ > 0)) throw std::domain_error("rare: no relaxation");
    for (auto& x : g.a)
      x /= scale_;
    inverse_ = currents::impl::inverse(g, tol);
  }

private:
  Operator project(const Operator& x, const Matrix& inverse) const {
    Vector source;
    for (const auto& f : basis_)
      source.push_back(finite(detail::inner(f, x) / scale_));
    auto v = currents::impl::act(inverse, source);
    Operator y(x.n);
    for (std::size_t j = 0; j < v.size(); ++j)
      detail::add(y, v[j], basis_[j]);
    return y;
  }

public:
  Operator solve(Operator x, const Operator& steady) const {
    detail::add(x, -trace(x), steady);
    return project(x, inverse_);
  }

  // Solve -L^*(h) = x - Tr(x rho) I in the traceless representative.
  Operator adjoint(const Operator& x) const { return project(x, calx::linalg::transpose(inverse_)); }
};
} // namespace impl

inline Response response(const Lindbladian& original, const Detector& d, double tolerance = 1e-9) {
  detail::model(original, 1e-11);
  const auto n = original.n;
  const Lindbladian l{n, impl::center(original.hamiltonian), original.jumps, {}};
  const currents::Monitor monitor(l, d, tolerance);
  const auto& rho = monitor.dynamics().steady;
  const auto m = l.jumps.size(), p = d.outputs;
  Response out;
  out.mean = monitor.mean();
  out.covariance = impl::covariance(monitor);
  out.floor = Matrix(p);
  out.derivative = calx::linalg::Rectangular(p, m + d.background.size());
  auto& jac = out.derivative;
  const impl::Reduced inverse(l, tolerance);
  Operator total_loss(n);
  std::vector<Operator> readout(p, Operator(n));
  for (std::size_t j = 0; j < m; ++j) {
    const auto loss = dagger(l.jumps[j]) * l.jumps[j];
    detail::add(total_loss, 1., loss);
    const double rate = impl::finite(trace(l.jumps[j] * rho * dagger(l.jumps[j])).real());
    out.rates.push_back(std::max(0., rate));
    for (const auto& report : d.jumps[j])
      for (std::size_t i = 0; i < p; ++i) {
        const double mark = report.probability * report.increments[i];
        detail::add(readout[i], mark, loss);
        jac(i, j) += mark * out.rates.back();
      }
  }
  for (std::size_t j = 0; j < m; ++j) {
    // d rho / d log rate_j solves -L rho' = D[L_j] rho.
    if (!out.rates[j]) continue; // a dark jump annihilates the stationary support
    const auto& jump = l.jumps[j];
    const auto loss = dagger(jump) * jump;
    const auto source = jump * rho * dagger(jump) - .5 * (loss * rho + rho * loss);
    const auto change = inverse.solve(source, rho);
    for (std::size_t i = 0; i < p; ++i)
      jac(i, j) = impl::finite(jac(i, j) + detail::inner(readout[i], change));
  }
  for (std::size_t j = 0; j < d.background.size(); ++j) {
    const auto& event = d.background[j];
    out.rates.push_back(event.rate);
    for (std::size_t i = 0; i < p; ++i)
      jac(i, m + j) = impl::finite(event.rate * event.increments[i]);
  }
  // Rate controls have diagonal quantum Fisher information per unit
  // time. Each component is the *physical* rate, including missed jumps.
  for (std::size_t j = 0; j < out.rates.size(); ++j) {
    const double rate = out.rates[j];
    out.activity = impl::finite(out.activity + rate);
    if (!rate) continue;
    for (std::size_t i = 0; i < p; ++i)
      for (std::size_t k = 0; k <= i; ++k) {
        out.floor(i, k) = impl::finite(std::fma(jac(i, j) / rate, jac(k, j), out.floor(i, k)));
        out.floor(k, i) = out.floor(i, k);
      }
  }

  // Mixed derivative of the two-sided generator's dominant eigenvalue
  // for a uniform change of speed. The trace-projected first derivative
  // is iY on the ket side, -iY on the bra side.
  const auto& h = l.hamiltonian;
  auto y = -.5 * (h * rho + rho * h) + Complex{0, .25} * (total_loss * rho - rho * total_loss);
  out.speed_correction = impl::finite(-8 * detail::inner(h, inverse.solve(y, rho)));
  impl::finite(out.speed_information());
  return out;
}
} // namespace physis::quantum::open::rare

// Physical tangents to H and the *amplitudes* of the jump operators.
// The full semigroup response remains well defined across coalescing poles.
#pragma once

#include <physis/quantum/relaxation.hpp>
#include <optional>

namespace physis::quantum::open::relaxation {

struct Direction {
  Operator hamiltonian;
  Basis jumps{}; // empty means all fixed
};

struct Response {
  Operator state, tangent;
};

struct Harmonic {
  // Real perturbation cos(omega t), output C cos(omega t) - S sin(omega t).
  Operator cosine, imaginary;

  Complex susceptibility(const Operator& observable) const {
    impl::hermitian(observable, cosine.n);
    impl::hermitian(imaginary, cosine.n);
    impl::hermitian(cosine, cosine.n);
    return {util::finite(detail::inner(observable, cosine)), util::finite(detail::inner(observable, imaginary))};
  }
};

namespace impl {
inline Matrix variation(const Dynamics& d, const Direction& h) {
  auto size = d.dimension();
  const auto& jumps = d.model().jumps;
  if (!h.jumps.empty() && h.jumps.size() != jumps.size())
    throw std::invalid_argument("response: expected derivative of each jump");
  detail::model(Lindbladian{size, h.hamiltonian, h.jumps, {}}, 1e-11);
  auto dh = detail::remove_scalar(h.hamiltonian);
  auto derivative = [&](const Operator& x) {
    auto y = Complex(0,-1) * (dh*x - x*dh);
    for (std::size_t j = 0; j < h.jumps.size(); ++j) {
      const auto& l = jumps[j];
      const auto& dl = h.jumps[j];
      auto a = dagger(dl)*l + dagger(l)*dl;
      y = y + dl*x*dagger(l) + l*x*dagger(dl) - .5*(a*x + x*a);
    }
    return d.project(.5*y + .5*dagger(y));
  };
  const auto n = d.basis().size();
  Matrix v(n+1);
  for (std::size_t j = 0; j <= n; ++j) {
    auto col = j == n ? derivative(d.origin()) : derivative(d.basis()[j]);
    for (std::size_t i = 0; i < n; ++i) v(i,j) = col[i];
  }
  return v;
}

inline void validate(const Response& r) {
  const auto d = r.state.n;
  if (d < 2 || d > 10) throw std::invalid_argument("response: state dimension");
  hermitian(r.state, d);
  hermitian(r.tangent, d);
  if (!(std::abs(trace(r.state) - 1.) < 1e-10 && detail::eigen(r.state).values.front() >= -1e-10 &&
        std::abs(trace(r.tangent)) <= 1e-10 * detail::norm(r.tangent)))
    throw std::invalid_argument("response: expected density operator and traceless tangent");
}
} // namespace impl

// Fréchet derivative of exp(t A) at a fixed initial state. Rescale the
// off-diagonal block, so changing the unit of the perturbed parameter does
// not cause gratuitous squaring steps or loss in the diagonal blocks.
inline Response step_response(const Dynamics& d, const Operator& initial, double t, const Direction& h) {
  detail::state(d.model(), initial);
  detail::duration(t);
  Matrix a = d.affine(), v = impl::variation(d, h);
  const auto n = a.n;
  auto scale = util::norm(v);
  v = impl::normalized(v, scale);
  Matrix block(2*n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      block(i,j) = block(i+n,j+n) = t * a(i,j);
      block(i,j+n) = v(i,j);
    }
  auto x = d.project(initial);
  x.push_back(1.);
  x.insert(x.begin(), n, 0.);
  auto y = util::act(impl::propagator(block, 1.), x);
  std::span<const double> out(y);
  auto rho = d.origin() + d.component(out.subspan(n,n-1));
  detail::state(d.model(), rho);
  auto slope = d.component(out.first(n-1));
  for (auto& z : slope.a) z = (z * t) * scale;
  detail::check(slope, d.dimension());
  return {std::move(rho), std::move(slope)};
}

// Steady periodic particular solution. Attraction requires mixing of the
// unperturbed dynamics. Negative frequencies return the conjugate response.
inline Harmonic harmonic(const Dynamics& d, double omega, const Direction& h) {
  if (!std::isfinite(omega)) throw std::invalid_argument("response: invalid frequency");
  auto x = d.project(d.steady());
  x.push_back(1.);
  auto source = util::act(impl::variation(d, h), x);
  source.pop_back();
  const auto& g = d.generator();
  auto scale = std::max(std::abs(omega), util::norm(g));
  for (auto& z : source) z = util::finite(z / scale);
  auto [re,im] = util::resolvent(impl::normalized(g, scale), {0., omega/scale}, 1., 1e-10);
  return {d.component(util::act(re, source)), d.component(util::act(im, source))};
}

struct Binary {
  double probability, slope;
  std::optional<double> fisher; // omitted at an unresolved/support boundary
};

inline Binary binary(const Response& r, const Operator& effect) {
  impl::validate(r);
  impl::hermitian(effect, r.state.n);
  auto eig = detail::eigen(effect);
  if (eig.values.front() < -1e-12 || eig.values.back() > 1 + 1e-12)
    throw std::invalid_argument("response: expected 0 <= effect <= I");
  double p = std::clamp(detail::inner(effect,r.state), 0., 1.);
  double dp = util::finite(detail::inner(effect,r.tangent));
  Binary out{p, dp, {}};
  if (std::min(p,1-p) > 1e-12) out.fisher = util::finite((dp/p)*(dp/(1-p)));
  return out;
}

struct Information {
  Operator score;
  double fisher;
  std::size_t rank;
  double residual;
};

// Single-parameter SLD, pointwise on the resolved support. The null-null
// block of the tangent must vanish. Rank changes need a separate limit.
inline Information information(const Response& r, double cutoff = 1e-12) {
  impl::validate(r);
  if (!(cutoff > 0 && cutoff < .01)) throw std::invalid_argument("response: support cutoff");
  const auto n = r.state.n;
  auto eig = detail::eigen(r.state);
  Operator u(n);
  std::size_t rank = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (eig.values[i] > cutoff) ++rank;
    else eig.values[i] = 0;
    for (std::size_t j = 0; j < n; ++j) u(j,i) = eig.vectors[i][j];
  }
  auto v = dagger(u) * r.tangent * u;
  Operator score(n);
  double fisher = 0;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      double den = eig.values[i] + eig.values[j];
      if (den > 0) {
        score(i,j) = 2. * v(i,j) / den;
        fisher += (std::conj(v(i,j)) * score(i,j)).real();
      }
    }
  auto s = u * score * dagger(u);
  s = .5*s + .5*dagger(s);
  auto residual = detail::norm(.5 * (r.state*s + s*r.state) - r.tangent);
  if (residual > 1e-7 * detail::norm(r.tangent))
    throw std::domain_error("response: tangent or support unresolved in SLD equation");
  return {std::move(s), util::finite(fisher), rank, residual};
}
} // namespace physis::quantum::open::relaxation

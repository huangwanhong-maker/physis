// Finite-dimensional canonical thermodynamics. hbar = k_B = 1. Gibbs
// response() holds T fixed and varies the Hamiltonian.
#pragma once

#include <physis/quantum/information.hpp>
#include <physis/quantum/open_algebra.hpp>
#include <optional>

namespace physis::quantum::thermal {
using Index = std::size_t;
using Vector = std::vector<double>;
using Operators = std::vector<Operator>;

namespace detail {
using open::detail::add;
using open::detail::check;
using open::detail::norm;
inline constexpr double tolerance = 1e-11;
inline constexpr double roundoff = 1024 * std::numeric_limits<double>::epsilon();
inline double finite(double v) {
  if (!std::isfinite(v)) throw std::overflow_error("thermal: unrepresentable result");
  return v;
}
inline void temperature(double t) {
  if (!(t > 0 && std::isfinite(t))) throw std::invalid_argument("thermal: expected a finite positive temperature");
}
inline Operator centered(Operator h) {
  double zero = h(0, 0).real();
  for (Index i = 0; i < h.n; ++i)
    h(i, i) -= zero;
  return h;
}
inline Operator hermitian(Operator h, Index n, bool energy = false) {
  check(h, n);
  const double scale = energy ? norm(centered(h)) : norm(h);
  if (norm(h - dagger(h)) > tolerance * scale) throw std::invalid_argument("thermal: non-Hermitian input");
  for (Index i = 0; i < n; ++i) {
    h(i, i) = h(i, i).real();
    for (Index j = 0; j < i; ++j) {
      h(i, j) = .5 * h(i, j) + .5 * std::conj(h(j, i));
      h(j, i) = std::conj(h(i, j));
    }
  }
  return h;
}

struct Eigenbasis {
  Operator u;
  Vector energies; // relative to origin
  double origin;
  explicit Eigenbasis(const Operator& h) : u(), origin(0) {
    auto x = hermitian(h, h.n, true);
    origin = x(0, 0).real();
    x = centered(std::move(x));
    auto eig = open::detail::eigen(x);
    u = Operator(h.n);
    energies = std::move(eig.values);
    for (Index j = 0; j < h.n; ++j) {
      finite(energies[j]);
      for (Index i = 0; i < h.n; ++i)
        u(i, j) = eig.vectors[j][i];
    }
    if (norm(dagger(u) * u - Operator::identity(h.n)) > tolerance * h.n ||
        norm(x - diagonal(energies)) > tolerance * norm(x))
      throw std::runtime_error("thermal: unresolved energy eigensystem");
  }
  Operator diagonal(const Vector& values) const {
    Operator v = u;
    for (Index j = 0; j < u.n; ++j)
      for (Index i = 0; i < u.n; ++i)
        v(i, j) *= values[j];
    auto a = v * dagger(u);
    check(a, a.n);
    return a;
  }
};

struct Weights {
  Vector p;
  double log_norm;
  Weights(const Eigenbasis& e, double t) {
    temperature(t);
    double z = 0;
    for (auto v : e.energies) {
      auto w = std::exp(-finite(v - e.energies[0]) / t);
      p.push_back(w);
      z += w;
    }
    for (auto& w : p)
      w /= z;
    log_norm = std::log(z);
  }
};

inline double average(const Operator& rho, const Operator& a) { return finite(open::detail::inner(rho, a)); }

// A numerical rank threshold avoids taking a logarithm of roundoff
// eigenvalues in nominally pure or very cold states.
inline std::optional<Operator> log_state(const Operator& rho) {
  auto eig = open::detail::eigen(rho);
  if (eig.values.front() < -tolerance) throw std::domain_error("thermal: negative density eigenvalue");
  if (eig.values.front() <= roundoff * eig.values.back()) return {};
  Operator out(rho.n);
  for (Index i = 0; i < rho.n; ++i)
    add(out, std::log(eig.values[i]), pure_state(eig.vectors[i]));
  return out;
}
} // namespace detail

struct Thermodynamics {
  double log_partition, free_energy, energy, entropy, heat_capacity;
};
struct Gibbs {
  Operator state;
  Thermodynamics properties;
};

namespace detail {
inline Gibbs canonical(const Operator& h, double temperature, Operator* temperature_rate) {
  detail::Eigenbasis e(h);
  detail::Weights weights(e, temperature);
  auto ground = detail::finite(e.origin + e.energies.front());
  double excess = 0, entropy = 0, cp = 0;
  for (Index i = 0; i < h.n; ++i) {
    auto p = weights.p[i];
    excess += p * (e.energies[i] - e.energies[0]);
    if (p > 0) entropy -= p * std::log(p);
  }
  Vector slope(h.n);
  for (Index i = 0; i < h.n; ++i)
    if (weights.p[i] > 0) {
      auto z = ((e.energies[i] - e.energies[0]) - excess) / temperature;
      cp += weights.p[i] * z * z;
      if (temperature_rate) slope[i] = finite(weights.p[i] * z / temperature);
    }
  if (temperature_rate) *temperature_rate = e.diagonal(slope);
  return {e.diagonal(weights.p),
          {finite(weights.log_norm - ground / temperature), finite(ground - temperature * weights.log_norm),
           finite(ground + excess), finite(entropy), finite(cp)}};
}
} // namespace detail

inline Gibbs gibbs(const Operator& h, double temperature) { return detail::canonical(h, temperature, nullptr); }

struct Response {
  Operator state_rate;
  double free_energy_rate, energy_rate, entropy_rate, free_energy_curvature;
};

// Static isothermal susceptibility for H + theta V. This divided
// difference retains off-diagonal matrix elements for [H,V] != 0.
inline Response response(const Operator& h, double temperature, const Operator& v) {
  detail::Eigenbasis e(h);
  detail::Weights weights(e, temperature);
  auto d = detail::hermitian(v, h.n, true);
  auto direction = detail::centered(d);
  auto perturbation = dagger(e.u) * direction * e.u;
  double mean = 0;
  for (Index i = 0; i < h.n; ++i)
    mean += weights.p[i] * perturbation(i, i).real();
  Operator derivative(h.n);
  for (Index i = 0; i < h.n; ++i) {
    derivative(i, i) = weights.p[i] * (mean - perturbation(i, i).real()) / temperature;
    for (Index j = i + 1; j < h.n; ++j) {
      double gap = e.energies[j] - e.energies[i];
      auto scaled = gap / temperature;
      double scale = scaled == 0 ? -1 / temperature : std::expm1(-scaled) / gap;
      derivative(i, j) = weights.p[i] * scale * perturbation(i, j);
      derivative(j, i) = std::conj(derivative(i, j));
    }
  }
  auto drho = e.u * derivative * dagger(e.u);
  detail::check(drho, h.n);
  auto dg = detail::finite(mean + d(0, 0).real());
  auto tdS = detail::average(drho, detail::centered(h));
  auto curvature = detail::average(drho, direction);
  return {std::move(drho), dg, detail::finite(dg + tdS), detail::finite(tdS / temperature), curvature};
}

// H* = F* I - T log(rho_S), F*=F_SB - F_B^bare. Its thermodynamic
// entropy differs in general from the reduced von Neumann entropy.
struct MeanForce {
  Operator reduced, bath;
  Thermodynamics excess;
  double reduced_entropy, mutual_information;
  std::optional<Operator> hamiltonian;
};

namespace detail {
inline MeanForce marginal(const Gibbs& a, const Operator& bare_bath, double temperature) {
  if (!bare_bath.n || a.state.n % bare_bath.n)
    throw std::invalid_argument("thermal: incompatible composite and bath dimensions");
  auto b = gibbs(bare_bath, temperature).properties;
  auto x = a.properties;
  auto n = a.state.n / bare_bath.n;
  auto reduced = partial_trace_b(a.state, n, bare_bath.n);
  auto bath = partial_trace_a(a.state, n, bare_bath.n);
  auto s = von_neumann_entropy(reduced);
  auto info = s + von_neumann_entropy(bath) - x.entropy;
  Thermodynamics difference{finite(x.log_partition - b.log_partition), finite(x.free_energy - b.free_energy),
                            finite(x.energy - b.energy), finite(x.entropy - b.entropy),
                            finite(x.heat_capacity - b.heat_capacity)};
  auto star = detail::log_state(reduced);
  if (star) {
    *star = difference.free_energy * Operator::identity(n) - temperature * (*star);
    detail::check(*star, n);
  }
  return {std::move(reduced), std::move(bath), difference, s, info, std::move(star)};
}
} // namespace detail

inline MeanForce mean_force(const Operator& total, const Operator& bare_bath, double temperature) {
  return detail::marginal(gibbs(total, temperature), bare_bath, temperature);
}

struct Coordinate {
  Operator total, bare_bath, residual_coupling; // I tensor (a + a^dagger)
};

// One explicitly retained oscillator, truncated to number states
// 0,...,levels-1. Supply the residual bath separately if one is needed.
inline Coordinate reaction_coordinate(const Operator& system, const Operator& coupling, double omega, double g,
                                      Index levels, bool counterterm = false) {
  if (!(omega > 0 && std::isfinite(omega) && std::isfinite(g) && levels >= 2))
    throw std::invalid_argument("thermal: invalid retained oscillator");
  auto h = detail::hermitian(system, system.n, true);
  auto q = detail::hermitian(coupling, h.n);
  auto capacity = std::vector<Complex>().max_size();
  if (levels > capacity / h.n || h.n * levels > capacity / (h.n * levels))
    throw std::length_error("thermal: oscillator dimension overflow");
  auto a = annihilation(levels);
  auto x = a + dagger(a);
  Operator bath(levels);
  for (Index j = 0; j < levels; ++j)
    bath(j, j) = detail::finite(omega * j);
  if (counterterm) detail::add(h, detail::finite(g * g / omega), q * q);
  auto id = Operator::identity(h.n);
  auto total = kron(h, Operator::identity(levels)) + kron(id, bath) + g * kron(q, x);
  detail::check(total, total.n);
  return {std::move(total), std::move(bath), kron(id, x)};
}
} // namespace physis::quantum::thermal

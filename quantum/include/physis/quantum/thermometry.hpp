// Local thermometry at equilibrium, using the reduced interacting Gibbs
// state. Temperature (not beta) is the parameter. All Hamiltonians fixed.
#pragma once

#include <physis/quantum/thermal_equilibrium.hpp>
#include <physis/quantum/tomography.hpp>

namespace physis::quantum::thermal {

struct Readout {
  Vector probabilities, derivatives;
  double fisher;
};

struct Thermometer {
  MeanForce equilibrium;
  Operator state_rate; // d rho_S / dT
  Operator symmetric_logarithmic_derivative;
  Operator hamiltonian_rate; // d H* / dT
  Operator effective_energy; // H* - T d H* / dT
  double local_fisher, global_fisher;
  double energy_variance, kubo_mori_variance; // of effective_energy

  // Projective readout locally optimal at the specified T. A degenerate
  // score allows arbitrary orthonormal refinement within that subspace.
  Operators optimal_readout() const {
    auto eig = open::detail::eigen(symmetric_logarithmic_derivative);
    Operators effects;
    for (auto& v : eig.vectors)
      effects.push_back(pure_state(v));
    return effects;
  }

  // Hold the POVM fixed as temperature varies. An identically zero
  // outcome is allowed and contributes no information.
  Readout readout(const Operators& effects) const {
    auto& rho = equilibrium.reduced;
    auto probabilities = tomography::probabilities(tomography::Space::state(rho.n), rho, effects);
    Vector derivatives;
    double fisher = 0;
    detail::check(state_rate, rho.n);
    for (Index i = 0; i < effects.size(); ++i) {
      double p = probabilities[i];
      auto slope = detail::average(effects[i], state_rate);
      derivatives.push_back(slope);
      if (detail::norm(effects[i]) == 0) continue;
      if (!(p > 0)) throw std::domain_error("thermal: unresolved nonzero measurement probability");
      fisher = detail::finite(fisher + (slope / p) * slope);
    }
    return {std::move(probabilities), std::move(derivatives), fisher};
  }
};

inline Thermometer thermometry(const Operator& total, const Operator& bare_bath, double temperature) {
  Operator rate;
  auto a = detail::canonical(total, temperature, &rate);
  auto eq = detail::marginal(a, bare_bath, temperature);
  if (!eq.hamiltonian) throw std::domain_error("thermal: thermometry requires a resolved full-rank marginal");
  auto n = eq.reduced.n;
  auto drho = partial_trace_b(rate, n, bare_bath.n);
  auto eig = open::detail::eigen(eq.reduced);
  Operator u(n);
  for (Index j = 0; j < n; ++j)
    for (Index i = 0; i < n; ++i)
      u(i, j) = eig.vectors[j][i];
  auto v = dagger(u) * drho * u;

  // Distinguish the symmetric logarithmic derivative (the optimal
  // local score) from the Frechet derivative of the matrix logarithm.
  Operator score(n), dlog(n), logarithm(n);
  for (Index i = 0; i < n; ++i) {
    auto p = eig.values[i];
    logarithm(i, i) = std::log(p);
    for (Index j = i; j < n; ++j) {
      auto q = eig.values[j];
      double factor = p == q ? 1. / p : std::log1p((q - p) / p) / (q - p);
      score(i, j) = 2. * v(i, j) / (p + q);
      dlog(i, j) = factor * v(i, j);
      score(j, i) = std::conj(score(i, j));
      dlog(j, i) = std::conj(dlog(i, j));
    }
  }
  auto rotate = [&](const Operator& x) {
    auto y = u * x * dagger(u);
    detail::check(y, n);
    return .5 * y + .5 * dagger(y);
  };
  auto sld = rotate(score);
  auto id = Operator::identity(n);
  auto h_rate = (-eq.excess.entropy) * id - rotate(logarithm + temperature * dlog);
  auto fluctuation = temperature * rotate(temperature * dlog);
  auto effective = eq.excess.energy * id + fluctuation;
  detail::check(h_rate, n);
  detail::check(effective, n);

  // In the rho eigenbasis, the Kubo-Mori weight is the logarithmic
  // mean of p_i,p_j. One factor of the divided difference cancels.
  auto global = detail::finite(a.properties.heat_capacity / temperature / temperature);
  auto local = detail::average(drho, sld);
  auto variance = detail::average(eq.reduced, fluctuation * fluctuation);
  auto km = detail::finite(detail::average(drho, fluctuation) * temperature * temperature);
  return {std::move(eq),
          std::move(drho),
          std::move(sld),
          std::move(h_rate),
          std::move(effective),
          local,
          global,
          variance,
          km};
}

} // namespace physis::quantum::thermal

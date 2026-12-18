// Heat into the system is positive. The reference energy defines
// transition quanta, KMS balance and the Clausius entropy transfer.
#pragma once
#include <physis/quantum/thermal_generator.hpp>

namespace physis::quantum::thermal {

struct Flux {
  double heat = 0;             // Tr(H0 D_b rho)
  double counted = 0;          // sum of jump rates times their heat
  double coherent_energy = 0;  // Tr(H D_b rho), can differ when H != H0
  double entropy_transfer = 0; // heat / temperature
  std::optional<double> entropy_rate, production;
};
struct Balance {
  std::vector<Flux> reservoirs;
  double reference_rate = 0, coherent_rate = 0;
  double entropy_transfer = 0;
  double first_law_residual = 0, coherent_residual = 0;
  std::optional<double> entropy_rate, production;
};

namespace detail {
struct Contributions {
  Operators dissipators;
  Vector counted;
};
inline Contributions contributions(const Transport& model, const Operator& x) {
  auto count = model.temperatures().size();
  Contributions c{Operators(count, Operator(x.n)), Vector(count)};
  const auto& jumps = model.generator().jumps;
  for (Index k = 0; k < jumps.size(); ++k) {
    auto& l = jumps[k];
    auto event = model.events()[k];
    auto ld = dagger(l), a = ld * l;
    auto gain = l * x * ld;
    add(c.dissipators[event.bath], 1., gain - .5 * (a * x + x * a));
    c.counted[event.bath] = finite(c.counted[event.bath] + event.heat * trace(gain).real());
  }
  for (auto& d : c.dissipators)
    check(d, x.n);
  return c;
}
} // namespace detail

// Singular states can have infinite entropy rates. Expose the energy
// flows and decline logarithmic derivatives in that case.
inline Balance balance(const Transport& model, const Operator& rho) {
  open::detail::state(model.generator(), rho);
  auto h0 = detail::centered(model.reference());
  auto h = detail::centered(model.generator().hamiltonian);
  auto full = model.generator().apply(rho);
  auto contributions = detail::contributions(model, rho);
  auto logarithm = detail::log_state(rho);
  Balance out;
  out.reference_rate = detail::average(full, h0);
  out.coherent_rate = detail::average(full, h);
  out.first_law_residual = out.reference_rate;
  out.coherent_residual = out.coherent_rate;
  for (Index i = 0; i < model.temperatures().size(); ++i) {
    const auto& change = contributions.dissipators[i];
    Flux flux;
    flux.heat = detail::average(change, h0);
    flux.counted = contributions.counted[i];
    flux.coherent_energy = detail::average(change, h);
    flux.entropy_transfer = detail::finite(flux.heat / model.temperatures()[i]);
    if (logarithm) {
      flux.entropy_rate = -detail::average(change, *logarithm);
      flux.production = detail::finite(*flux.entropy_rate - flux.entropy_transfer);
    }
    out.first_law_residual = detail::finite(out.first_law_residual - flux.heat);
    out.coherent_residual = detail::finite(out.coherent_residual - flux.coherent_energy);
    out.entropy_transfer = detail::finite(out.entropy_transfer + flux.entropy_transfer);
    out.reservoirs.push_back(flux);
  }
  if (logarithm) {
    out.entropy_rate = -detail::average(full, *logarithm);
    out.production = detail::finite(*out.entropy_rate - out.entropy_transfer);
  }
  return out;
}

struct Conductance {
  calx::linalg::Matrix matrix; // rows J_i, columns T_j
  Operators state_rates;       // derivative of the stationary state with respect to each T_j
  double residual;
};

// At common T, D_j(T) rho_G(T)=0 gives (partial_T D_j) rho_G
// = -D_j partial_T rho_G without differentiating the spectrum.
// H, H0 and all other reservoirs are held fixed.
inline Conductance conductance(const Transport& model, double rank_tolerance = 1.e-11) {
  open::detail::tolerance(rank_tolerance);
  auto& temps = model.temperatures();
  auto t = temps.front();
  for (auto z : temps)
    if (t != z) throw std::invalid_argument("thermal: conductance requires common temperature");
  const auto& generator = model.generator();
  auto n = generator.n;
  auto h0 = detail::centered(model.reference());
  Operator slope;
  detail::canonical(h0, t, &slope);
  auto rhs = detail::contributions(model, slope).dissipators;
  auto basis = open::currents::impl::traceless(n);
  auto p = basis.size();
  Conductance out{calx::linalg::Matrix(temps.size()), Operators(temps.size(), Operator(n)), 0};
  if (p == 0) return out;
  calx::linalg::Rectangular a(p, p);
  for (Index k = 0; k < p; ++k) {
    auto column = generator.apply(basis[k]);
    for (Index j = 0; j < p; ++j)
      a(j, k) = detail::average(column, basis[j]);
  }
  auto factor = calx::linalg::qr(std::move(a), true, rank_tolerance);
  if (factor.rank != p) throw std::domain_error("thermal: nonunique or unresolved equilibrium response");
  for (Index j = 0; j < temps.size(); ++j) {
    Vector b(p);
    for (Index k = 0; k < p; ++k)
      b[k] = detail::average(rhs[j], basis[k]);
    auto x = calx::linalg::least_squares(factor, b);
    auto& drho = out.state_rates[j];
    for (Index k = 0; k < p; ++k)
      detail::add(drho, x[k], basis[k]);
    detail::check(drho, n);
    out.residual = std::max(out.residual, detail::norm(generator.apply(drho) - rhs[j]));
    auto d = detail::contributions(model, drho).dissipators;
    detail::add(d[j], -1., rhs[j]);
    for (Index i = 0; i < temps.size(); ++i)
      out.matrix(i, j) = detail::average(d[i], h0);
  }
  return out;
}
} // namespace physis::quantum::thermal

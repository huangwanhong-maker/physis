// Thermal weak-coupling generators with a common reference Hamiltonian.
// Supply exact degeneracies through H0. Physical secular clusters are a
// modeling choice, never inferred by rounding the spectrum of H.
#pragma once

#include <physis/quantum/thermal_equilibrium.hpp>
#include <physis/quantum/currents.hpp>
#include <functional>

namespace physis::quantum::thermal {

struct Reservoir {
  double temperature;
  Operators couplings; // Hermitian system operators Q_a
  // Kossakowski matrix for nonnegative frequency in recycling order
  // sum_ab C_ab A_a rho A_b^dagger. Rates include the coupling scale.
  std::function<Operator(double)> emission;
};

inline Reservoir scalar_bath(double temperature, Operator coupling, std::function<double(double)> emission) {
  detail::temperature(temperature);
  if (!emission) throw std::invalid_argument("thermal: missing emission spectrum");
  return {temperature, {std::move(coupling)}, [f = std::move(emission)](double w) {
            Operator c(1);
            c(0, 0) = f(w);
            return c;
          }};
}

// J(w) = strength*w*exp(-w/cutoff). Positive-frequency emission is
// J(w)/(1-exp(-w/T)), with its continuous zero-frequency limit.
inline Reservoir ohmic(double temperature, Operator coupling, double strength,
                       double cutoff = std::numeric_limits<double>::infinity()) {
  if (!(strength >= 0 && std::isfinite(strength) && cutoff > 0))
    throw std::invalid_argument("thermal: invalid Ohmic parameters");
  return scalar_bath(temperature, std::move(coupling), [=](double w) {
    if (!(w >= 0 && std::isfinite(w))) throw std::invalid_argument("thermal: invalid frequency");
    auto x = w / temperature;
    auto bose = x == 0 ? temperature : w / (-std::expm1(-x));
    return detail::finite(strength * std::exp(-w / cutoff) * bose);
  });
}

struct Transition {
  double frequency; // nonnegative. Q_a(w) lowers reference energy by w
  Operators lowering;
};
namespace detail {
struct Pair {
  double gap;
  Index low, high;
};

inline std::vector<Transition> blocks(const Eigenbasis& e, const Operators& couplings) {
  if (couplings.empty()) throw std::invalid_argument("thermal: no coupling operators");
  auto n = e.u.n;
  auto ud = dagger(e.u);
  auto tolerance = roundoff * finite(e.energies.back() - e.energies.front());
  Operators q;
  Vector bound;
  for (auto& a : couplings) {
    q.push_back(ud * hermitian(a, n) * e.u);
    bound.push_back(roundoff * norm(a));
  }

  // Include both orientations of the zero-frequency block. All terms
  // at a repeated positive frequency must be summed before squaring.
  std::vector<Pair> pairs;
  for (Index i = 0; i < n; ++i)
    for (Index j = 0; j < n; ++j) {
      double gap = e.energies[j] - e.energies[i];
      if (std::abs(gap) <= tolerance)
        pairs.push_back({0, i, j});
      else if (gap > 0)
        pairs.push_back({gap, i, j});
    }
  std::sort(pairs.begin(), pairs.end(), [](auto a, auto b) { return a.gap < b.gap; });
  std::vector<Transition> out;
  for (Index start = 0; start < pairs.size();) {
    Index end = start + 1;
    while (end < pairs.size() && pairs[end].gap - pairs[start].gap <= tolerance)
      ++end;
    bool active = false;
    Operators values;
    for (Index a = 0; a < q.size(); ++a) {
      Operator v(n);
      for (Index k = start; k < end; ++k) {
        auto [w, i, j] = pairs[k];
        v(i, j) = q[a](i, j);
      }
      if (norm(v) > bound[a]) active = true;
      values.push_back(e.u * v * ud);
    }
    if (active) {
      auto frequency = std::midpoint(pairs[start].gap, pairs[end - 1].gap);
      if (frequency == 0)
        for (auto& a : values)
          a = .5 * (a + dagger(a));
      out.push_back({frequency, std::move(values)});
    }
    start = end;
  }
  return out;
}

// Factor each spectral block. A complex positive-frequency matrix
// generates its transposed absorption matrix through adjoint jumps.
inline std::vector<std::vector<Complex>> factors(const Operator& spectrum, Index n, bool zero) {
  auto c = hermitian(spectrum, n);
  auto scale = norm(c);
  if (zero) {
    Operator real = c;
    for (auto& z : real.a)
      z = z.real();
    if (norm(c - real) > roundoff * scale)
      throw std::invalid_argument("thermal: complex zero-frequency spectrum violates KMS");
    c = std::move(real);
  }
  auto eig = open::detail::eigen(c);
  std::vector<std::vector<Complex>> rows;
  for (Index j = 0; j < n; ++j) {
    auto lambda = finite(eig.values[j]);
    if (lambda < -roundoff * scale) throw std::invalid_argument("thermal: nonpositive spectral matrix");
    if (lambda <= 0) continue;
    rows.push_back(std::move(eig.vectors[j]));
    for (auto& z : rows.back())
      z *= std::sqrt(lambda);
  }
  return rows;
}

inline Operators factor(const Transition& transition, const Operator& spectrum) {
  auto n = transition.lowering.size(), d = transition.lowering[0].n;
  Operators jumps;
  for (const auto& row : factors(spectrum, n, transition.frequency == 0)) {
    Operator v(d);
    for (Index k = 0; k < n; ++k)
      add(v, row[k], transition.lowering[k]);
    if (norm(v) > 0) jumps.push_back(std::move(v));
  }
  return jumps;
}

inline void limits(Index n, Index count) {
  if (n == 0 || n > 12 || count == 0 || count > 64)
    throw std::invalid_argument("thermal: require 1 to 12 states and 1 to 64 operators or baths");
}
} // namespace detail

inline std::vector<Transition> transitions(const Operator& reference, const Operators& couplings) {
  detail::limits(reference.n, couplings.size());
  return detail::blocks(detail::Eigenbasis(reference), couplings);
}

struct Event {
  Index bath;
  double heat;   // signed energy INTO the system
  double defect; // Frobenius norm of [H0,L]-heat*L divided by norm(L)
};

class Transport {
  Operator reference_;
  Lindbladian generator_;
  Vector temperatures_;
  std::vector<Event> events_;

public:
  Transport(const Operator& h, const Operator& reference, const std::vector<Reservoir>& reservoirs) {
    detail::limits(h.n, reservoirs.size());
    auto system = detail::hermitian(h, h.n, true);
    reference_ = detail::hermitian(reference, h.n, true);
    auto u = detail::centered(system), v = detail::centered(reference_);
    auto norm_h = detail::norm(u), norm_ref = detail::norm(v);
    if (norm_h > 0 && norm_ref > 0) {
      for (auto& x : u.a)
        x /= norm_h;
      auto z = v;
      for (auto& x : z.a)
        x /= norm_ref;
      if (detail::norm(u * z - z * u) > detail::tolerance)
        throw std::invalid_argument("thermal: system and reference Hamiltonians must commute");
    }
    detail::Eigenbasis e(reference_);
    Operators jumps;
    for (Index b = 0; b < reservoirs.size(); ++b) {
      const auto& bath = reservoirs[b];
      detail::temperature(bath.temperature);
      detail::limits(h.n, bath.couplings.size());
      if (!bath.emission) throw std::invalid_argument("thermal: empty spectrum");
      temperatures_.push_back(bath.temperature);
      auto record = [&](Operator j, double heat) {
        double scale = detail::norm(j);
        if (scale == 0) return; // absorption can underflow at very low T
        auto unit = j;
        for (auto& x : unit.a)
          x /= scale;
        auto error = detail::norm(v * unit - unit * v - heat * unit);
        if (error > detail::tolerance * norm_ref || error > 1.e-7 * bath.temperature)
          throw std::domain_error("thermal: unresolved transition energy");
        if (jumps.size() >= 4096) throw std::length_error("thermal: too many dense jumps");
        events_.push_back({b, heat, error});
        jumps.push_back(std::move(j));
      };
      for (const auto& line : detail::blocks(e, bath.couplings)) {
        auto w = line.frequency;
        auto channels = detail::factor(line, bath.emission(w));
        for (auto& j : channels) {
          record(j, -w);
          if (w > 0) record(std::exp(-.5 * w / bath.temperature) * dagger(j), w);
        }
      }
    }
    // Remove a scalar identity before forming commutators to limit loss of precision.
    generator_ = lindbladian(detail::centered(system), jumps);
    for (auto x : generator_.generator.a)
      detail::finite(x);
  }
  const Operator& reference() const { return reference_; }
  const Lindbladian& generator() const { return generator_; }
  const std::vector<Event>& events() const { return events_; }
  const Vector& temperatures() const { return temperatures_; }

  // One ideal heat counter per reservoir in the input order.
  open::currents::Detector detector() const {
    open::currents::Detector d{temperatures_.size(), {}};
    for (const auto& e : events_) {
      Vector value(d.outputs);
      value[e.bath] = e.heat;
      d.jumps.push_back({{1, std::move(value)}});
    }
    return d;
  }
};

inline Transport davies(const Operator& h, const std::vector<Reservoir>& reservoirs) {
  return Transport(h, h, reservoirs);
}
inline Transport clustered(const Operator& h, const Operator& reference, const std::vector<Reservoir>& reservoirs) {
  return Transport(h, reference, reservoirs);
}
} // namespace physis::quantum::thermal

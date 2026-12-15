// Cold barotropes: matter at zero temperature whose pressure P, rest-mass density ρ and energy density ε (with
// the rest energy) are functions of one variable.
//
// The variable is the specific enthalpy less one,
//
//   H = (ε + P) / (ρ c²) − 1.
//
// At T = 0 the first law reads dε = (ε + P) dρ / ρ, whence d[(ε + P)/ρ] = dP / ρ, that is
//
//   dP = ρ c² dH:                                                                                        (1)
//
// H is the Newtonian specific enthalpy ∫dP/(ρc²), and ln(1 + H) the relativistic one, ∫dP/(ε + P) (Lindblom
// 1992, ApJ 398, 569, §2; Read et al. 2009, Phys. Rev. D 79, 124032, eq. 8). H vanishes with P, at a star's
// surface; it is the variable in which gravitation's equilibria are integrated (physis/gravitation/equilibrium.hpp),
// regular there and at the centre.
//
// A barotrope is any type with
//
//   double pressure(double H) const;         P, Pa
//   double rest_density(double H) const;     ρ, kg/m³
//   double energy_density(double H) const;   ε, J/m³, with the rest energy
//   std::vector<double> breaks() const;      the values of H at which the law changes form (none if smooth),
//
// defined for H ≥ 0 and satisfying (1) and ε + P = ρ c² (1 + H). The types here:
//
// - Polytrope: P = K ρ^Γ, ε = ρc² + P/(Γ − 1), the relativistic polytrope (Tooper 1965, ApJ 142, 1541; Read et
//   al. 2009, eqs. 1–4), so that H = Γ K ρ^{Γ−1} / ((Γ − 1) c²).
// - PiecewisePolytrope: polytropes on intervals of density, ε continuous (Read et al. 2009, eqs. 5–8): on the
//   i-th interval ε / (ρc²) = 1 + a_i + K_i ρ^{Γ_i − 1} / ((Γ_i − 1) c²), with a_0 = 0 and a_i fixed by the
//   continuity of ε at the dividing density (eq. 7). Pressure is continuous where the pieces were made so.
// - DegenerateMatter: ions at rest that carry the rest mass, μ_e atomic mass units per electron, and the
//   electrons a completely degenerate Fermi gas (fermi.hpp), without Coulomb or other corrections (Chandrasekhar
//   1939, ch. X; Shapiro and Teukolsky 1983, ch. 3). Its enthalpy is the electrons' chemical potential per unit
//   of rest energy, H = m_e (√(1 + x²) − 1) / (μ_e m_u), so that x is a closed form of H.
// - Incompressible: ε constant, P = ε H, and a formal rest density ε/c² (Schwarzschild's interior solution).
//
// The adiabatic speed of sound of a cold barotrope is c_s² = dP/dε. By (1) and dε = c²(1 + H) dρ,
//
//   c_s² / c² = ρ dH / ((1 + H) dρ),                                                                     (2)
//
// which for a polytrope (or a piece of one) is Γ P / (ε + P) (Read et al. 2009, eq. 10). On a polytropic piece
// (2) is K Γ ρ^{Γ−1} / (c² (1 + H)), and, H′ again by (1),
//
//   d ln c_s² / d ln ρ = Γ − 1 − c_s² / c²:                                                              (3)
//
// c_s² moves monotonically toward Γ − 1 as ρ grows, rising where it is below and falling where it is above, so
// that on any interval of density its greatest value lies at an end of a piece. A barotrope whose c_s exceeds c
// is acausal there (Read et al. 2009, §VI A).
//
// Units: SI throughout; Γ and H are dimensionless.

#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include <physis/thermodynamics/fermi.hpp>
#include <physis/units/constants.hpp>

namespace physis::thermodynamics {

template <class B>
concept Barotrope = requires(const B& b, double h) {
  { b.pressure(h) } -> std::convertible_to<double>;
  { b.rest_density(h) } -> std::convertible_to<double>;
  { b.energy_density(h) } -> std::convertible_to<double>;
  { b.breaks() } -> std::convertible_to<std::vector<double>>;
};

namespace detail {
inline void require_enthalpy(double h, const char* who) {
  if (!(h >= 0) || !std::isfinite(h)) throw std::invalid_argument(std::string("physis::thermodynamics::") + who + ": an enthalpy H ≥ 0");
}
inline constexpr double c2 = units::si::speed_of_light * units::si::speed_of_light;
}  // namespace detail

// P = K ρ^Γ (Pa, with ρ in kg/m³), ε = ρc² + P/(Γ − 1).
struct Polytrope {
  double K = 0, Gamma = 2;

  Polytrope(double K_, double Gamma_) : K(K_), Gamma(Gamma_) {
    if (!(K > 0) || !(Gamma > 1)) throw std::invalid_argument("physis::thermodynamics::Polytrope: K > 0 and Γ > 1");
  }
  // The index n = 1 / (Γ − 1).
  double index() const { return 1 / (Gamma - 1); }
  double enthalpy_at_density(double rho) const { return Gamma * K * std::pow(rho, Gamma - 1) / ((Gamma - 1) * detail::c2); }
  double rest_density(double h) const {
    detail::require_enthalpy(h, "Polytrope::rest_density");
    return std::pow((Gamma - 1) * detail::c2 * h / (Gamma * K), 1 / (Gamma - 1));
  }
  double pressure(double h) const { return K * std::pow(rest_density(h), Gamma); }
  double energy_density(double h) const {
    const double rho = rest_density(h);
    return rho * detail::c2 + K * std::pow(rho, Gamma) / (Gamma - 1);
  }
  // (c_s/c)² = Γ P / (ε + P) by (2): (Γ − 1) H / (1 + H), since K Γ ρ^{Γ−1} = (Γ − 1) c² H.
  double sound_speed_squared(double h) const {
    detail::require_enthalpy(h, "Polytrope::sound_speed_squared");
    return (Gamma - 1) * h / (1 + h);
  }
  std::vector<double> breaks() const { return {}; }
};

// The density at which two polytropes K_a ρ^{Γ_a} and K_b ρ^{Γ_b} exert the same pressure (kg/m³).
inline double join_density(double K_a, double Gamma_a, double K_b, double Gamma_b) {
  if (!(K_a > 0 && K_b > 0) || Gamma_a == Gamma_b) throw std::invalid_argument("physis::thermodynamics::join_density: K > 0 and two different Γ");
  return std::pow(K_a / K_b, 1 / (Gamma_b - Gamma_a));
}

// Polytropes on intervals [ρ_i, ρ_{i+1}) of rest-mass density, ρ_0 = 0, with ε continuous (Read et al. 2009).
class PiecewisePolytrope {
 public:
  struct Piece {
    double K = 0, Gamma = 2;
    double lower = 0;  // ρ_i, kg/m³; 0 for the first piece
  };

  // Pieces in increasing order of their lower densities; the first begins at 0. Γ ≠ 1 on every piece. The
  // pressure need not be exactly continuous (published fits round their constants); pressure_jump() says by how
  // much it is not.
  explicit PiecewisePolytrope(std::vector<Piece> pieces) : p_(std::move(pieces)) {
    if (p_.empty() || p_[0].lower != 0) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: pieces, the first beginning at ρ = 0");
    for (std::size_t i = 0; i < p_.size(); i++) {
      if (!(p_[i].K > 0) || !(p_[i].Gamma > 0) || p_[i].Gamma == 1)
        throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: K > 0 and 0 < Γ ≠ 1 on every piece");
      if (i > 0 && !(p_[i].lower > p_[i - 1].lower)) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: increasing dividing densities");
    }
    if (!(p_[0].Gamma > 1)) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: Γ > 1 on the first piece, for ε/ρ → c² as ρ → 0");
    a_.assign(p_.size(), 0);
    start_.assign(p_.size(), 0);
    for (std::size_t i = 1; i < p_.size(); i++) {
      const double r = p_[i].lower;
      const double eps_over = 1 + a_[i - 1] + p_[i - 1].K * std::pow(r, p_[i - 1].Gamma - 1) / ((p_[i - 1].Gamma - 1) * detail::c2);  // eq. 6
      a_[i] = eps_over - 1 - p_[i].K * std::pow(r, p_[i].Gamma - 1) / ((p_[i].Gamma - 1) * detail::c2);                      // eq. 7
      start_[i] = piece_enthalpy(i, r);
    }
    for (std::size_t i = 1; i < p_.size(); i++)
      if (!(start_[i] > start_[i - 1])) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: the enthalpy must increase across the pieces");
  }

  const std::vector<Piece>& pieces() const { return p_; }
  double a(std::size_t i) const { return a_.at(i); }

  // The relative jump of pressure at the lower end of piece i ≥ 1: K_i ρ_i^{Γ_i} / (K_{i−1} ρ_i^{Γ_{i−1}}) − 1.
  // Where it is not zero H jumps with P, by the jump times P/(ρ_i c²), ε staying continuous. Where the pressure
  // falls, the lower piece reaches enthalpies a little above the upper piece's start: that short interval of H
  // is read on the upper piece, so ρ(H) and P(H) are monotone but jump there, by as little as the jump allows.
  double pressure_jump(std::size_t i) const {
    const double r = p_.at(i).lower;
    return p_[i].K * std::pow(r, p_[i].Gamma) / (p_[i - 1].K * std::pow(r, p_[i - 1].Gamma)) - 1;
  }

  std::size_t piece_at_density(double rho) const {
    std::size_t i = 0;
    while (i + 1 < p_.size() && rho >= p_[i + 1].lower) i++;
    return i;
  }
  std::size_t piece_at_enthalpy(double h) const {
    std::size_t i = 0;
    while (i + 1 < p_.size() && h >= start_[i + 1]) i++;
    return i;
  }

  double enthalpy_at_density(double rho) const {
    if (!(rho >= 0)) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: a density ρ ≥ 0");
    return rho == 0 ? 0 : piece_enthalpy(piece_at_density(rho), rho);
  }
  double rest_density(double h) const {
    detail::require_enthalpy(h, "PiecewisePolytrope::rest_density");
    if (h == 0) return 0;
    const std::size_t i = piece_at_enthalpy(h);
    const Piece& q = p_[i];
    return std::pow((h - a_[i]) * (q.Gamma - 1) * detail::c2 / (q.Gamma * q.K), 1 / (q.Gamma - 1));  // eq. 8 inverted
  }
  double pressure(double h) const {
    const double rho = rest_density(h);
    const Piece& q = p_[piece_at_enthalpy(h)];
    return q.K * std::pow(rho, q.Gamma);
  }
  double energy_density(double h) const {
    const double rho = rest_density(h);
    if (rho == 0) return 0;
    const std::size_t i = piece_at_enthalpy(h);
    const Piece& q = p_[i];
    return rho * detail::c2 * (1 + a_[i]) + q.K * std::pow(rho, q.Gamma) / (q.Gamma - 1);  // eq. 6
  }
  std::vector<double> breaks() const { return {start_.begin() + 1, start_.end()}; }

  // (c_s/c)² = Γ_i P / (ε + P) on piece i at density ρ, by (2): Γ_i K_i ρ^{Γ_i − 1} / (c² (1 + H)), H the piece's.
  double piece_sound_speed_squared(std::size_t i, double rho) const {
    if (!(rho > 0)) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope: a density ρ > 0");
    const Piece& q = p_.at(i);
    return q.Gamma * q.K * std::pow(rho, q.Gamma - 1) / (detail::c2 * (1 + piece_enthalpy(i, rho)));
  }
  // On the piece that holds H > 0 (the upper one at a break).
  double sound_speed_squared(double h) const {
    if (!(h > 0) || !std::isfinite(h)) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope::sound_speed_squared: an enthalpy H > 0");
    return piece_sound_speed_squared(piece_at_enthalpy(h), rest_density(h));
  }
  // The greatest (c_s/c)² for 0 < ρ ≤ ρ_max: by (3), the greatest of its values at the ends of the pieces, each
  // piece evaluated on its own side of a break (c_s jumps there with Γ). The first piece's lower end, ρ → 0, adds
  // nothing, c_s² vanishing there.
  double greatest_sound_speed_squared(double rho_max) const {
    if (!(rho_max > 0)) throw std::invalid_argument("physis::thermodynamics::PiecewisePolytrope::greatest_sound_speed_squared: ρ_max > 0");
    const std::size_t top = piece_at_density(rho_max);
    double v = piece_sound_speed_squared(top, rho_max);
    for (std::size_t i = 1; i <= top; i++)
      v = std::max({v, piece_sound_speed_squared(i - 1, p_[i].lower), piece_sound_speed_squared(i, p_[i].lower)});
    return v;
  }

 private:
  double piece_enthalpy(std::size_t i, double rho) const {
    const Piece& q = p_[i];
    return a_[i] + q.Gamma * q.K * std::pow(rho, q.Gamma - 1) / ((q.Gamma - 1) * detail::c2);  // eq. 8, less one
  }

  std::vector<Piece> p_;
  std::vector<double> a_, start_;
};

// Ions carrying the rest mass, μ_e m_u per electron, and a degenerate electron gas.
struct DegenerateMatter {
  double mu_e = 2;  // atomic mass units per electron
  FermiGas electrons{};

  explicit DegenerateMatter(double mu_e_ = 2) : mu_e(mu_e_) {
    if (!(mu_e > 0)) throw std::invalid_argument("physis::thermodynamics::DegenerateMatter: μ_e > 0");
  }
  // m_e / (μ_e m_u), the electrons' rest energy per unit of the matter's.
  double ratio() const { return electrons.mass / (mu_e * codata2018::atomic_mass_constant); }

  // The electrons' Fermi parameter x at enthalpy H: √(1 + x²) = 1 + H/ratio, x = √(t (t + 2)) with t = H/ratio.
  double fermi_parameter_at(double h) const {
    detail::require_enthalpy(h, "DegenerateMatter::fermi_parameter_at");
    const double t = h / ratio();
    return std::sqrt(t * (t + 2));
  }
  double enthalpy_at_fermi_parameter(double x) const { return ratio() * x * x / (1 + std::sqrt(1 + x * x)); }
  double enthalpy_at_density(double rho) const {
    return enthalpy_at_fermi_parameter(fermi_parameter(electrons, rho / (mu_e * codata2018::atomic_mass_constant)));
  }

  double rest_density(double h) const { return mu_e * codata2018::atomic_mass_constant * number_density(electrons, fermi_parameter_at(h)); }
  double pressure(double h) const { return thermodynamics::pressure(electrons, fermi_parameter_at(h)); }
  double energy_density(double h) const {
    const double x = fermi_parameter_at(h);
    return mu_e * codata2018::atomic_mass_constant * number_density(electrons, x) * detail::c2 + kinetic_energy_density(electrons, x);
  }
  std::vector<double> breaks() const { return {}; }

  // The limiting polytropes, P = K ρ^{5/3} at low density and P = K ρ^{4/3} at high (K in SI).
  Polytrope nonrelativistic_limit() const {
    return {nonrelativistic_constant(electrons) / std::pow(mu_e * codata2018::atomic_mass_constant, 5.0 / 3), 5.0 / 3};
  }
  double ultrarelativistic_constant() const {
    return thermodynamics::ultrarelativistic_constant(electrons) / std::pow(mu_e * codata2018::atomic_mass_constant, 4.0 / 3);
  }
};

// ε constant; P = ε H; a formal rest density ε / c².
struct Incompressible {
  double epsilon = 0;  // J/m³

  explicit Incompressible(double e) : epsilon(e) {
    if (!(epsilon > 0)) throw std::invalid_argument("physis::thermodynamics::Incompressible: ε > 0");
  }
  double pressure(double h) const {
    detail::require_enthalpy(h, "Incompressible::pressure");
    return epsilon * h;
  }
  double rest_density(double h) const {
    detail::require_enthalpy(h, "Incompressible::rest_density");
    return epsilon / detail::c2;
  }
  double energy_density(double h) const {
    detail::require_enthalpy(h, "Incompressible::energy_density");
    return epsilon;
  }
  std::vector<double> breaks() const { return {}; }
};

}  // namespace physis::thermodynamics

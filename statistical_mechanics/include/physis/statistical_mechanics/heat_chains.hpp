// One-dimensional chains of oscillators between two Langevin heat baths, and the heat they carry.
//
// The model. N particles on a line with displacements xᵢ and velocities vᵢ, masses mᵢ, nearest-neighbour bonds
// and on-site potentials that may differ from site to site and from bond to bond, so that a chain may be made of
// segments of different materials:
//
//   H = Σᵢ ½ mᵢ vᵢ² + Σᵢ [ ½ kᵢ (x_{i+1} − xᵢ)² + ¼ βᵢ (x_{i+1} − xᵢ)⁴ ]
//         + Σᵢ [ ½ κᵢ xᵢ² + ¼ γᵢ xᵢ⁴ + Vᵢ/(2π)² (1 − cos(2π xᵢ/aᵢ)) ] + ½ w_L x₁² + ½ w_R x_N²,
//
// harmonic bonds kᵢ with the quartic term βᵢ of the Fermi–Pasta–Ulam β chain, on-site harmonic κᵢ and quartic γᵢ
// (the φ⁴ chain) pinning, the periodic pinning of the Frenkel–Kontorova chain of amplitude Vᵢ and period aᵢ (in the
// form of Li, Wang and Casati 2004, Phys. Rev. Lett. 93, 184301), and springs w_L, w_R to fixed walls (zero: free
// ends). The first and last particles are coupled to Langevin baths:
//
//   m₁ v̇₁ = −∂H/∂x₁ − γ_L v₁ + ξ_L,   ⟨ξ_L(t) ξ_L(t′)⟩ = 2 γ_L θ_L δ(t − t′),
//
// and likewise at the right end, θ = k_B T the baths' temperatures in units of energy (the model has no units
// of its own: SI throughout, or the dimensionless units of the lattice literature with k_B = 1). The heat current
// J is the mean power the left bath delivers to the chain in the steady state, equal to the power the chain
// delivers to the right bath.
//
// What is exact (the harmonic chain: βᵢ = γᵢ = Vᵢ = 0). The forces are linear and the steady state Gaussian; it is
// computed two independent ways.
//
// - Green's function (Casher and Lebowitz 1971, J. Math. Phys. 12, 1701; in the notation of Dhar 2008, Adv. Phys.
//   57, 457, §3): with Z(ω) = Φ − M ω² − i ω Γ (Φ the stiffness matrix, Γ = diag(γ_L, 0, …, 0, γ_R)) and
//   G = Z⁻¹, the current through the chain is
//
//     J = (θ_L − θ_R)/(2π) ∫₀^∞ 𝒯(ω) dω,   𝒯(ω) = 4 γ_L γ_R ω² |G_{1N}(ω)|²,
//
//   derived here from the Langevin equations by the identity G − G† = 2iω G Γ G†. For a tridiagonal Z,
//   G_{1N} = Π kᵢ / det Z, the determinant by its three-term recursion carried as ratios (no overflow). The
//   integral is taken by calx's adaptive Gauss–Kronrod rule on panels finer than the resonances.
// - Lyapunov (for a few tens of particles): the covariance C of z = (x, v) solves A C + C Aᵀ + D = 0, A the drift
//   of the linear equations, D = diag(…, 2γ_L θ_L/m₁², …, 2γ_R θ_R/m_N²) on the velocities; solved densely, with
//   C's (2N)² entries as unknowns. The current through bond i is kᵢ ⟨xᵢ v_{i+1}⟩ and the kinetic temperatures
//   mᵢ ⟨vᵢ²⟩.
//
// Both routes make the current a multiple of θ_L − θ_R: a harmonic chain, however its masses, springs and pinning
// differ between segments, conducts the same heat in both directions (no rectification). For the homogeneous chain
// (unit masses, springs ω₀², free ends, γ_L = γ_R = λ) the current tends with N to the closed form of Rieder,
// Lebowitz and Lieb (1967, J. Math. Phys. 8, 1073),
//
//   J_∞ = (θ_L − θ_R) ω₀²/(2λ) [1 + ν/2 − (ν/2) √(1 + 4/ν)],   ν = ω₀²/λ²,
//
// independent of the length (the transmission's Fabry–Pérot oscillations average out of the integral), and by
// symmetry the temperature of the middle particle is (θ_L + θ_R)/2 exactly for any length.
//
// What is simulated (any chain). The Langevin equations are integrated by the splitting B A O A B (Leimkuhler and
// Matthews 2013, Appl. Math. Res. Express 2013, 34): half kicks by the forces, half drifts, and between them the
// Ornstein–Uhlenbeck part of the two end particles solved exactly, v ← c v + √(θ/m (1 − c²)) ξ, c = e^{−γh/m}.
// The interior is velocity Verlet. The heat each bath gives is the kinetic energy its O step adds, summed exactly,
// so that H(t) − H(0) = Q_L + Q_R up to the Verlet part's bounded energy error. The current is estimated as
// (Q_L − Q_R)/(2t), the average of the two baths' heats, whose difference is the energy stored; its standard error
// by batch means. The invariant law has an error O(h²) (in the kinetic temperatures and the current), the step
// is the caller's. Noise from calx's keyed streams: one stream per bath, so a run depends only on its seed.
//
// Limits: classical particles (no quantum statistics, no phonon occupation), one dimension, nearest neighbours,
// white-noise baths on the end particles only; the simulated current is a time average with a statistical error,
// and no check of convergence to the steady state is made beyond the relaxation the caller allows.
//
// Checks: tests/check_heat_chains.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/quadrature/gauss_kronrod.hpp>
#include <calx/random/stream.hpp>

namespace physis::statistical_mechanics {

struct ChainSite {
  double mass = 1;          // m
  double pin_harmonic = 0;  // κ: ½ κ x²
  double pin_quartic = 0;   // γ: ¼ γ x⁴
  double pin_periodic = 0;  // V: V/(2π)² (1 − cos(2π x/a))
  double pin_period = 1;    // a
};

struct ChainBond {
  double harmonic = 1;  // k: ½ k r²
  double quartic = 0;   // β: ¼ β r⁴
};

struct OscillatorChain {
  std::vector<ChainSite> sites;
  std::vector<ChainBond> bonds;  // bond i joins site i and site i + 1
  double wall_left = 0, wall_right = 0;

  std::size_t size() const { return sites.size(); }
  bool harmonic() const {
    for (const auto& s : sites)
      if (s.pin_quartic != 0 || s.pin_periodic != 0) return false;
    for (const auto& b : bonds)
      if (b.quartic != 0) return false;
    return true;
  }
  void validate() const {
    if (sites.size() < 2 || bonds.size() + 1 != sites.size()) throw std::invalid_argument("physis::statistical_mechanics::OscillatorChain: two sites or more, one bond between neighbours");
    for (const auto& s : sites)
      if (!(s.mass > 0) || !(s.pin_period > 0)) throw std::invalid_argument("physis::statistical_mechanics::OscillatorChain: positive masses and pinning periods");
  }
};

// A segment of identical sites joined by identical bonds.
struct ChainSegment {
  std::size_t sites = 1;
  ChainSite site;
  ChainBond bond;
};

// Segments in order, joined to each other by the given interface bonds (one fewer than the segments).
inline OscillatorChain chain_of_segments(const std::vector<ChainSegment>& segments, const std::vector<ChainBond>& interfaces) {
  if (segments.empty() || interfaces.size() + 1 != segments.size()) throw std::invalid_argument("physis::statistical_mechanics::chain_of_segments: one interface between consecutive segments");
  OscillatorChain c;
  for (std::size_t s = 0; s < segments.size(); s++) {
    if (s > 0) c.bonds.push_back(interfaces[s - 1]);
    for (std::size_t i = 0; i < segments[s].sites; i++) {
      if (i > 0) c.bonds.push_back(segments[s].bond);
      c.sites.push_back(segments[s].site);
    }
  }
  c.validate();
  return c;
}

struct Baths {
  double friction_left = 1, friction_right = 1;        // γ_L, γ_R (kg/s, or dimensionless)
  double temperature_left = 1, temperature_right = 1;  // θ = k_B T (J, or dimensionless)
};

// ---- the harmonic chain, exactly -----------------------------------------------------------------------------

namespace heat_chains_detail {

// The diagonal of the stiffness matrix Φ of a harmonic chain.
inline std::vector<double> stiffness_diagonal(const OscillatorChain& c) {
  const std::size_t n = c.size();
  std::vector<double> d(n, 0.0);
  for (std::size_t i = 0; i < n; i++) d[i] = c.sites[i].pin_harmonic;
  for (std::size_t i = 0; i + 1 < n; i++) d[i] += c.bonds[i].harmonic, d[i + 1] += c.bonds[i].harmonic;
  d[0] += c.wall_left, d[n - 1] += c.wall_right;
  return d;
}

// Solves the dense system A x = b by Gaussian elimination with partial pivoting.
inline std::vector<double> solve_dense(calx::linalg::Matrix A, std::vector<double> b) {
  const std::size_t n = A.n;
  for (std::size_t c = 0; c < n; c++) {
    std::size_t p = c;
    for (std::size_t r = c + 1; r < n; r++)
      if (std::fabs(A(r, c)) > std::fabs(A(p, c))) p = r;
    if (A(p, c) == 0) throw std::runtime_error("physis::statistical_mechanics: singular Lyapunov system");
    if (p != c) {
      for (std::size_t j = 0; j < n; j++) std::swap(A(c, j), A(p, j));
      std::swap(b[c], b[p]);
    }
    for (std::size_t r = c + 1; r < n; r++) {
      const double f = A(r, c) / A(c, c);
      if (f == 0) continue;
      for (std::size_t j = c; j < n; j++) A(r, j) -= f * A(c, j);
      b[r] -= f * b[c];
    }
  }
  std::vector<double> x(n);
  for (std::size_t r = n; r-- > 0;) {
    double s = b[r];
    for (std::size_t k = r + 1; k < n; k++) s -= A(r, k) * x[k];
    x[r] = s / A(r, r);
  }
  return x;
}

}  // namespace heat_chains_detail

// The transmission 𝒯(ω) = 4 γ_L γ_R ω² |G_{1N}(ω)|² of a harmonic chain.
inline double harmonic_transmission(const OscillatorChain& c, const Baths& b, double omega) {
  c.validate();
  if (!c.harmonic()) throw std::invalid_argument("physis::statistical_mechanics::harmonic_transmission: a harmonic chain");
  const std::size_t n = c.size();
  const std::vector<double> phi = heat_chains_detail::stiffness_diagonal(c);
  using C = std::complex<double>;
  auto z = [&](std::size_t i) {
    C d(phi[i] - c.sites[i].mass * omega * omega, 0.0);
    if (i == 0) d -= C(0, omega * b.friction_left);
    if (i == n - 1) d -= C(0, omega * b.friction_right);
    return d;
  };
  // det Z = Π rᵢ, r₁ = Z₁₁, rᵢ = Zᵢᵢ − k_{i−1}²/r_{i−1}; log |G_{1N}|² = Σ log kᵢ² − Σ log |rᵢ|².
  double log_g2 = 0;
  C r = z(0);
  log_g2 -= std::log(std::norm(r));
  for (std::size_t i = 1; i < n; i++) {
    const double k = c.bonds[i - 1].harmonic;
    if (k == 0) return 0;
    log_g2 += std::log(k * k);
    r = z(i) - k * k / r;
    log_g2 -= std::log(std::norm(r));
  }
  return 4 * b.friction_left * b.friction_right * omega * omega * std::exp(log_g2);
}

// The steady current of a harmonic chain by its Green's function (energy per unit time, left to right).
inline double harmonic_flux(const OscillatorChain& c, const Baths& b, double relative_tolerance = 1e-10) {
  c.validate();
  if (!c.harmonic()) throw std::invalid_argument("physis::statistical_mechanics::harmonic_flux: a harmonic chain");
  // Every normal frequency lies below Gershgorin's bound on M⁻¹Φ; beyond it 𝒯 falls as ω^{2−4N}. The integral is
  // taken to ten times the bound in panels that resolve the N resonances.
  const std::vector<double> phi = heat_chains_detail::stiffness_diagonal(c);
  const std::size_t n = c.size();
  double w2 = 0;
  for (std::size_t i = 0; i < n; i++) {
    double row = phi[i];
    if (i > 0) row += std::fabs(c.bonds[i - 1].harmonic);
    if (i + 1 < n) row += std::fabs(c.bonds[i].harmonic);
    w2 = std::max(w2, row / c.sites[i].mass);
  }
  const double band = std::sqrt(w2);
  const std::size_t panels = 16 * n + 64;
  double total = 0;
  for (std::size_t p = 0; p < panels; p++) {
    const double lo = band * static_cast<double>(p) / static_cast<double>(panels), hi = band * static_cast<double>(p + 1) / static_cast<double>(panels);
    total += calx::quadrature::integrate([&](double w) { return harmonic_transmission(c, b, w); }, lo, hi, 0.0, relative_tolerance * 1e-2, 200).value;
  }
  total += calx::quadrature::integrate([&](double w) { return harmonic_transmission(c, b, w); }, band, 10 * band, 0.0, relative_tolerance, 400).value;
  return (b.temperature_left - b.temperature_right) * total / (2 * std::numbers::pi);
}

struct HarmonicSteadyState {
  calx::linalg::Matrix covariance;  // of z = (x₁ … x_N, v₁ … v_N)
  std::vector<double> bond_flux;    // the current through each bond, left to right
  std::vector<double> temperature;  // mᵢ ⟨vᵢ²⟩
};

// The steady covariance of a harmonic chain by the Lyapunov equation (dense, O(N⁶): a few tens of sites).
inline HarmonicSteadyState harmonic_steady_state(const OscillatorChain& c, const Baths& b) {
  c.validate();
  if (!c.harmonic()) throw std::invalid_argument("physis::statistical_mechanics::harmonic_steady_state: a harmonic chain");
  const std::size_t n = c.size(), d = 2 * n;
  if (n > 24) throw std::invalid_argument("physis::statistical_mechanics::harmonic_steady_state: 24 sites at most (use harmonic_flux for longer chains)");
  bool pinned = c.wall_left > 0 || c.wall_right > 0;
  for (const auto& st : c.sites) pinned = pinned || st.pin_harmonic > 0;
  if (!pinned) throw std::invalid_argument("physis::statistical_mechanics::harmonic_steady_state: a wall or a pinning (a free chain drifts and has no steady covariance)");
  const std::vector<double> phi = heat_chains_detail::stiffness_diagonal(c);
  calx::linalg::Matrix A(d), D(d);
  for (std::size_t i = 0; i < n; i++) {
    A(i, n + i) = 1;
    const double m = c.sites[i].mass;
    A(n + i, i) = -phi[i] / m;
    if (i > 0) A(n + i, i - 1) = c.bonds[i - 1].harmonic / m;
    if (i + 1 < n) A(n + i, i + 1) = c.bonds[i].harmonic / m;
  }
  A(n, n) -= b.friction_left / c.sites[0].mass;
  A(d - 1, d - 1) -= b.friction_right / c.sites[n - 1].mass;
  D(n, n) = 2 * b.friction_left * b.temperature_left / (c.sites[0].mass * c.sites[0].mass);
  D(d - 1, d - 1) += 2 * b.friction_right * b.temperature_right / (c.sites[n - 1].mass * c.sites[n - 1].mass);
  // (A C + C Aᵀ)_{ij} = Σ_k A_ik C_kj + C_ik A_jk; unknowns C_{kl} at index k d + l.
  calx::linalg::Matrix K(d * d);
  std::vector<double> rhs(d * d);
  for (std::size_t i = 0; i < d; i++)
    for (std::size_t j = 0; j < d; j++) {
      const std::size_t row = i * d + j;
      rhs[row] = -D(i, j);
      for (std::size_t k = 0; k < d; k++) {
        if (A(i, k) != 0) K(row, k * d + j) += A(i, k);
        if (A(j, k) != 0) K(row, i * d + k) += A(j, k);
      }
    }
  const std::vector<double> x = heat_chains_detail::solve_dense(std::move(K), std::move(rhs));
  HarmonicSteadyState s;
  s.covariance = calx::linalg::Matrix(d);
  for (std::size_t i = 0; i < d; i++)
    for (std::size_t j = 0; j < d; j++) s.covariance(i, j) = 0.5 * (x[i * d + j] + x[j * d + i]);
  for (std::size_t i = 0; i + 1 < n; i++) s.bond_flux.push_back(c.bonds[i].harmonic * s.covariance(i, n + i + 1));
  for (std::size_t i = 0; i < n; i++) s.temperature.push_back(c.sites[i].mass * s.covariance(n + i, n + i));
  return s;
}

// Rieder, Lebowitz and Lieb's current for the long homogeneous chain (unit masses, springs ω₀², free ends, both
// frictions λ).
inline double rieder_lebowitz_lieb_flux(double spring, double friction, double temperature_left, double temperature_right) {
  const double nu = spring / (friction * friction);
  return (temperature_left - temperature_right) * spring / (2 * friction) * (1 + nu / 2 - nu / 2 * std::sqrt(1 + 4 / nu));
}

// ---- any chain, simulated --------------------------------------------------------------------------------------

struct HeatCurrent {
  double flux = 0;        // mean current, left to right
  double flux_error = 0;  // its standard error by batch means
  double heat_left = 0, heat_right = 0;  // heat given to the chain by each bath over the measurement
  double energy_change = 0;              // H(end) − H(start)
  double time = 0;
  std::vector<double> temperature;  // mᵢ ⟨vᵢ²⟩ over the measurement
  std::vector<double> batch_flux;
};

class LangevinChain {
 public:
  LangevinChain(OscillatorChain chain, Baths baths, std::uint64_t seed)
      : c_(std::move(chain)), b_(baths), left_(seed, 0x68656174u, 1, 0), right_(seed, 0x68656174u, 2, 0) {
    c_.validate();
    if (!(b_.friction_left > 0 && b_.friction_right > 0) || !(b_.temperature_left >= 0 && b_.temperature_right >= 0))
      throw std::invalid_argument("physis::statistical_mechanics::LangevinChain: positive frictions, non-negative temperatures");
    const std::size_t n = c_.size();
    x_.assign(n, 0.0), v_.assign(n, 0.0), f_.assign(n, 0.0);
    // Velocities drawn at the mean of the two temperatures, positions at rest.
    calx::random::Stream init(seed, 0x68656174u, 0, 0);
    const double th = 0.5 * (b_.temperature_left + b_.temperature_right);
    for (std::size_t i = 0; i < n; i++) v_[i] = std::sqrt(th / c_.sites[i].mass) * init.normal();
    forces();
  }

  const OscillatorChain& chain() const { return c_; }
  const Baths& baths() const { return b_; }
  void set_temperatures(double left, double right) { b_.temperature_left = left, b_.temperature_right = right; }
  double time() const { return t_; }
  const std::vector<double>& positions() const { return x_; }
  const std::vector<double>& velocities() const { return v_; }

  double energy() const {
    const std::size_t n = c_.size();
    double e = 0.5 * c_.wall_left * x_[0] * x_[0] + 0.5 * c_.wall_right * x_[n - 1] * x_[n - 1];
    for (std::size_t i = 0; i < n; i++) {
      const auto& s = c_.sites[i];
      const double x = x_[i];
      e += 0.5 * s.mass * v_[i] * v_[i] + 0.5 * s.pin_harmonic * x * x + 0.25 * s.pin_quartic * x * x * x * x;
      if (s.pin_periodic != 0) e += s.pin_periodic / (4 * std::numbers::pi * std::numbers::pi) * (1 - std::cos(2 * std::numbers::pi * x / s.pin_period));
    }
    for (std::size_t i = 0; i + 1 < n; i++) {
      const double r = x_[i + 1] - x_[i];
      e += 0.5 * c_.bonds[i].harmonic * r * r + 0.25 * c_.bonds[i].quartic * r * r * r * r;
    }
    return e;
  }

  // One step B A O A B of size h; returns the heat the two baths gave (left, right).
  std::pair<double, double> step(double h) {
    const std::size_t n = c_.size();
    for (std::size_t i = 0; i < n; i++) v_[i] += 0.5 * h * f_[i] / c_.sites[i].mass;
    for (std::size_t i = 0; i < n; i++) x_[i] += 0.5 * h * v_[i];
    if (h != h_ || b_.temperature_left != theta_[0] || b_.temperature_right != theta_[1]) coefficients(h);
    const double ql = ornstein_uhlenbeck(0, ou_[0], ou_[1], left_);
    const double qr = ornstein_uhlenbeck(n - 1, ou_[2], ou_[3], right_);
    for (std::size_t i = 0; i < n; i++) x_[i] += 0.5 * h * v_[i];
    forces();
    for (std::size_t i = 0; i < n; i++) v_[i] += 0.5 * h * f_[i] / c_.sites[i].mass;
    t_ += h;
    return {ql, qr};
  }

  void relax(double duration, double h) {
    const auto steps = static_cast<std::size_t>(std::llround(duration / h));
    for (std::size_t k = 0; k < steps; k++) step(h);
  }

  // Measures the current over `duration` in `batches` equal batches.
  HeatCurrent measure(double duration, double h, std::size_t batches = 20) {
    if (batches < 2) throw std::invalid_argument("physis::statistical_mechanics::LangevinChain::measure: two batches or more");
    const std::size_t n = c_.size();
    const auto per = static_cast<std::size_t>(std::llround(duration / h / static_cast<double>(batches)));
    if (per == 0) throw std::invalid_argument("physis::statistical_mechanics::LangevinChain::measure: a duration of many steps");
    HeatCurrent out;
    out.temperature.assign(n, 0.0);
    const double e0 = energy();
    for (std::size_t bt = 0; bt < batches; bt++) {
      double ql = 0, qr = 0;
      for (std::size_t k = 0; k < per; k++) {
        const auto [a, b] = step(h);
        ql += a, qr += b;
        for (std::size_t i = 0; i < n; i++) out.temperature[i] += c_.sites[i].mass * v_[i] * v_[i];
      }
      out.heat_left += ql, out.heat_right += qr;
      out.batch_flux.push_back((ql - qr) / (2 * h * static_cast<double>(per)));
    }
    const double steps = static_cast<double>(per * batches);
    for (double& t : out.temperature) t /= steps;
    out.time = h * steps;
    out.energy_change = energy() - e0;
    double mean = 0;
    for (double j : out.batch_flux) mean += j;
    mean /= static_cast<double>(batches);
    double var = 0;
    for (double j : out.batch_flux) var += (j - mean) * (j - mean);
    var /= static_cast<double>(batches - 1);
    out.flux = mean;
    out.flux_error = std::sqrt(var / static_cast<double>(batches));
    return out;
  }

 private:
  void forces() {
    const std::size_t n = c_.size();
    for (std::size_t i = 0; i < n; i++) {
      const auto& s = c_.sites[i];
      const double x = x_[i];
      double f = -s.pin_harmonic * x - s.pin_quartic * x * x * x;
      if (s.pin_periodic != 0) f -= s.pin_periodic / (2 * std::numbers::pi * s.pin_period) * std::sin(2 * std::numbers::pi * x / s.pin_period);
      f_[i] = f;
    }
    f_[0] -= c_.wall_left * x_[0];
    f_[n - 1] -= c_.wall_right * x_[n - 1];
    for (std::size_t i = 0; i + 1 < n; i++) {
      const double r = x_[i + 1] - x_[i];
      const double g = c_.bonds[i].harmonic * r + c_.bonds[i].quartic * r * r * r;
      f_[i] += g, f_[i + 1] -= g;
    }
  }
  // The exact Ornstein–Uhlenbeck step's coefficients c = e^{−γh/m} and √(θ/m (1 − c²)) for both ends.
  void coefficients(double h) {
    const std::size_t n = c_.size();
    const double cl = std::exp(-b_.friction_left * h / c_.sites[0].mass), cr = std::exp(-b_.friction_right * h / c_.sites[n - 1].mass);
    ou_[0] = cl, ou_[1] = std::sqrt(b_.temperature_left / c_.sites[0].mass * (1 - cl * cl));
    ou_[2] = cr, ou_[3] = std::sqrt(b_.temperature_right / c_.sites[n - 1].mass * (1 - cr * cr));
    h_ = h, theta_[0] = b_.temperature_left, theta_[1] = b_.temperature_right;
  }
  double ornstein_uhlenbeck(std::size_t i, double c, double s, calx::random::Stream& rng) {
    const double before = v_[i];
    v_[i] = c * v_[i] + s * rng.normal();
    return 0.5 * c_.sites[i].mass * (v_[i] * v_[i] - before * before);
  }

  OscillatorChain c_;
  Baths b_;
  calx::random::Stream left_, right_;
  std::vector<double> x_, v_, f_;
  double t_ = 0;
  double h_ = -1, theta_[2] = {0, 0}, ou_[4] = {0, 0, 0, 0};
};

}  // namespace physis::statistical_mechanics

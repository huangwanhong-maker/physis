// The lattice Boltzmann method on the D2Q9 lattice: a slightly compressible fluid as populations that stream and
// relax, whose moments obey the Navier–Stokes equations at low Mach number.
//
// The lattice. Nine velocities c_i (rest, the four axes, the four diagonals) with weights 4/9, 1/9, 1/36 and the
// lattice sound speed c_s² = 1/3 (Qian, d'Humières and Lallemand 1992). Lattice units throughout: the spacing and
// the step are 1, so a velocity is a fraction of a cell per step; a caller converts with its own Δx and Δt, ν_SI =
// ν Δx²/Δt (to_si_viscosity). Each cell holds populations f_i; the density is ρ = Σ f_i and the momentum
// ρu = Σ f_i c_i + F/2.
//
// The step. Collision by one relaxation time τ (BGK: Bhatnagar, Gross and Krook 1954) towards the second-order
// equilibrium f_i^eq = w_i ρ (1 + 3 c_i·u + 9/2 (c_i·u)² − 3/2 u²), with a body force F by Guo, Zheng and Shi's
// (2002) source (1 − 1/(2τ)) w_i [3 (c_i − u) + 9 (c_i·u) c_i]·F, then streaming of each population one cell along
// its velocity. The Chapman–Enskog expansion gives the Navier–Stokes equations with the kinematic viscosity
//
//   ν = (τ − ½)/3,
//
// pressure p = ρ/3, to second order in space and time and with errors O(Ma²) of compressibility (Ma = |u|/c_s)
// and O(u³) in the equilibrium (Chen and Doolen 1998; Krüger et al. 2017, The Lattice Boltzmann Method, ch. 4).
// Stability needs τ > ½; accuracy, |u| ≪ c_s (a caller keeps Ma below about 0.1). The method is Galilean invariant
// only to O(u²): its viscous stress carries an error of order ρ u³ (the D2Q9 lattice lacks the third moments).
//
// Walls. A cell may be solid: a population that would stream into it is reflected back to the cell it left,
// reversed (halfway bounce-back), which places a no-slip wall halfway along the link, to second order; a solid cell
// may move with a velocity u_w, which adds −2 w_i ρ 3 c_i·u_w to the reflected population (Ladd 1994). For BGK the
// wall's exact location depends on τ: plane Poiseuille flow is reproduced exactly, slip-free, when
// Λ = (τ − ½)² = 3/16 (Ginzburg and d'Humières 2003, the "magic" value of the two-relaxation-time scheme, which
// BGK meets at τ = ½ + √3/4), and with a uniform slip of the sign of 16Λ − 3 otherwise; the bulk profile is the
// parabola for every τ.
//
// Porosity. A cell may carry a Brinkman drag −ρ k u (k ≥ 0, 1/step): a resistance spread through the fluid, the
// porous medium of Brinkman's equation and the momentum relaxation of other fluids (electrons on impurities, a
// Hele-Shaw cell's walls). It is taken implicitly in the half-force velocity, u = (Σ f_i c_i + F_ext/2)/(ρ(1 + k/2)),
// so that a uniform force against a uniform drag gives Darcy's u = F/(ρk) exactly, for any k (Guo and Zhao 2002
// treat the same force).
//
// What is conserved, exactly in rounding: the mass of every step (collision and bounce-back keep it); the momentum
// in a periodic box without walls or drag, raised by the total force each step.
//
// Limits: two dimensions; isothermal; BGK (no multiple relaxation times, no entropic stabilisation); walls on
// cell boundaries only (no interpolated curved walls); no open boundaries (inflow, outflow): flows are driven by
// body forces in a periodic box, or by moving walls. Checks: tests/check_lattice_boltzmann.cpp.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

namespace physis::continuum {

// ν = (τ − ½)/3 in lattice units, and its inverse.
inline double lattice_viscosity(double tau) { return (tau - 0.5) / 3.0; }
inline double lattice_relaxation(double viscosity) { return 3.0 * viscosity + 0.5; }
// A lattice viscosity carried to SI with the caller's spacing Δx (m) and step Δt (s): ν Δx²/Δt (m²/s).
inline double to_si_viscosity(double lattice_nu, double dx, double dt) { return lattice_nu * dx * dx / dt; }

class LatticeBoltzmann {
 public:
  static constexpr std::size_t q = 9;
  static constexpr std::array<int, q> cx{0, 1, 0, -1, 0, 1, -1, -1, 1};
  static constexpr std::array<int, q> cy{0, 0, 1, 0, -1, 1, 1, -1, -1};
  static constexpr std::array<std::size_t, q> opposite{0, 3, 4, 1, 2, 7, 8, 5, 6};
  static constexpr std::array<double, q> weight{4.0 / 9, 1.0 / 9, 1.0 / 9, 1.0 / 9, 1.0 / 9, 1.0 / 36, 1.0 / 36, 1.0 / 36, 1.0 / 36};

  struct Options {
    std::size_t nx = 64, ny = 64;  // cells; periodic in both directions
    double tau = 1.0;              // relaxation time, > ½
  };

  explicit LatticeBoltzmann(const Options& o) : o_(o) {
    if (o.nx < 2 || o.ny < 2) throw std::invalid_argument("physis::continuum::LatticeBoltzmann: at least 2 × 2 cells");
    if (!(o.tau > 0.5)) throw std::invalid_argument("physis::continuum::LatticeBoltzmann: τ > ½");
    const std::size_t n = o.nx * o.ny;
    f_.assign(q * n, 0.0), g_.assign(q * n, 0.0);
    solid_.assign(n, 0), wall_ux_.assign(n, 0.0), wall_uy_.assign(n, 0.0), drag_.assign(n, 0.0);
    fx_.assign(n, 0.0), fy_.assign(n, 0.0);
    initialise([](std::size_t, std::size_t) { return 1.0; }, [](std::size_t, std::size_t) { return 0.0; }, [](std::size_t, std::size_t) { return 0.0; });
  }

  std::size_t nx() const { return o_.nx; }
  std::size_t ny() const { return o_.ny; }
  double tau() const { return o_.tau; }
  double viscosity() const { return lattice_viscosity(o_.tau); }
  std::size_t steps() const { return steps_; }
  std::size_t index(std::size_t i, std::size_t j) const { return j * o_.nx + i; }

  // Geometry: a solid cell (optionally moving with a wall velocity), a Brinkman drag k (1/step), a body force
  // (per unit volume, lattice units) uniform or per cell.
  void set_solid(std::size_t i, std::size_t j, bool s = true, double wall_ux = 0, double wall_uy = 0) {
    const std::size_t c = index(i, j);
    solid_[c] = s ? 1 : 0, wall_ux_[c] = wall_ux, wall_uy_[c] = wall_uy;
  }
  bool solid(std::size_t i, std::size_t j) const { return solid_[index(i, j)] != 0; }
  void set_drag(std::size_t i, std::size_t j, double k) {
    if (!(k >= 0)) throw std::invalid_argument("physis::continuum::LatticeBoltzmann::set_drag: k ≥ 0");
    drag_[index(i, j)] = k;
  }
  void set_force(double fx, double fy) {
    std::fill(fx_.begin(), fx_.end(), fx), std::fill(fy_.begin(), fy_.end(), fy);
  }
  void set_force(std::size_t i, std::size_t j, double fx, double fy) { fx_[index(i, j)] = fx, fy_[index(i, j)] = fy; }

  // Sets every fluid cell to the equilibrium of the given density and velocity. The non-equilibrium part of the
  // populations starts at zero, so the first steps carry a transient of a few τ.
  void initialise(const std::function<double(std::size_t, std::size_t)>& rho, const std::function<double(std::size_t, std::size_t)>& ux,
                  const std::function<double(std::size_t, std::size_t)>& uy) {
    for (std::size_t j = 0; j < o_.ny; j++)
      for (std::size_t i = 0; i < o_.nx; i++) {
        const std::size_t c = index(i, j);
        const double r = solid_[c] ? 0.0 : rho(i, j), u = solid_[c] ? 0.0 : ux(i, j), v = solid_[c] ? 0.0 : uy(i, j);
        for (std::size_t k = 0; k < q; k++) f_[k * n() + c] = solid_[c] ? 0.0 : equilibrium(k, r, u, v);
      }
  }
  // The populations, for a caller that sets a state of its own (index k · nx·ny + cell).
  std::vector<double>& populations() { return f_; }
  const std::vector<double>& populations() const { return f_; }

  static double equilibrium(std::size_t k, double rho, double ux, double uy) {
    const double cu = cx[k] * ux + cy[k] * uy, uu = ux * ux + uy * uy;
    return weight[k] * rho * (1 + 3 * cu + 4.5 * cu * cu - 1.5 * uu);
  }

  // Moments of a cell: ρ, and the velocity with the half-force and implicit-drag correction.
  double density(std::size_t i, std::size_t j) const {
    const std::size_t c = index(i, j);
    double r = 0;
    for (std::size_t k = 0; k < q; k++) r += f_[k * n() + c];
    return r;
  }
  std::array<double, 2> velocity(std::size_t i, std::size_t j) const { return velocity_at(index(i, j)); }
  double ux(std::size_t i, std::size_t j) const { return velocity(i, j)[0]; }
  double uy(std::size_t i, std::size_t j) const { return velocity(i, j)[1]; }

  // Totals over the fluid cells: the mass Σρ, and the bare momentum Σ Σ_i f_i c_i (without the half force).
  double mass() const {
    double m = 0;
    for (double v : f_) m += v;
    return m;
  }
  std::array<double, 2> momentum() const {
    double px = 0, py = 0;
    for (std::size_t k = 0; k < q; k++)
      for (std::size_t c = 0; c < n(); c++) px += cx[k] * f_[k * n() + c], py += cy[k] * f_[k * n() + c];
    return {px, py};
  }

  // Advances `count` steps: collide (BGK with Guo's force and the implicit drag), then stream with bounce-back.
  void step(std::size_t count = 1) {
    const std::size_t nn = n();
    const double omega = 1.0 / o_.tau, src = 1.0 - 0.5 / o_.tau;
    for (std::size_t s = 0; s < count; s++) {
      // Collision, in place.
      for (std::size_t c = 0; c < nn; c++) {
        if (solid_[c]) continue;
        double r = 0, jx = 0, jy = 0;
        for (std::size_t k = 0; k < q; k++) {
          const double v = f_[k * nn + c];
          r += v, jx += cx[k] * v, jy += cy[k] * v;
        }
        const double denom = r * (1 + 0.5 * drag_[c]);
        const double u = (jx + 0.5 * fx_[c]) / denom, v = (jy + 0.5 * fy_[c]) / denom;
        const double Fx = fx_[c] - r * drag_[c] * u, Fy = fy_[c] - r * drag_[c] * v;
        for (std::size_t k = 0; k < q; k++) {
          const double cu = cx[k] * u + cy[k] * v;
          const double force = weight[k] * (3 * ((cx[k] - u) * Fx + (cy[k] - v) * Fy) + 9 * cu * (cx[k] * Fx + cy[k] * Fy));
          double& fk = f_[k * nn + c];
          fk += -omega * (fk - equilibrium(k, r, u, v)) + src * force;
        }
      }
      // Streaming, with halfway bounce-back from solid cells.
      std::fill(g_.begin(), g_.end(), 0.0);
      const auto nxi = static_cast<long>(o_.nx), nyi = static_cast<long>(o_.ny);
      for (std::size_t j = 0; j < o_.ny; j++)
        for (std::size_t i = 0; i < o_.nx; i++) {
          const std::size_t c = index(i, j);
          if (solid_[c]) continue;
          double r = -1;  // computed lazily, for moving walls
          for (std::size_t k = 0; k < q; k++) {
            const long ti = (static_cast<long>(i) + cx[k] + nxi) % nxi, tj = (static_cast<long>(j) + cy[k] + nyi) % nyi;
            const std::size_t t = static_cast<std::size_t>(tj) * o_.nx + static_cast<std::size_t>(ti);
            const double v = f_[k * nn + c];
            if (solid_[t]) {
              double moving = 0;
              if (wall_ux_[t] != 0 || wall_uy_[t] != 0) {
                if (r < 0) {
                  r = 0;
                  for (std::size_t kk = 0; kk < q; kk++) r += f_[kk * nn + c];
                }
                moving = 6 * weight[k] * r * (cx[k] * wall_ux_[t] + cy[k] * wall_uy_[t]);
              }
              g_[opposite[k] * nn + c] += v - moving;
            } else {
              g_[k * nn + t] += v;
            }
          }
        }
      f_.swap(g_);
      steps_++;
    }
  }

 private:
  std::size_t n() const { return o_.nx * o_.ny; }
  std::array<double, 2> velocity_at(std::size_t c) const {
    if (solid_[c]) return {wall_ux_[c], wall_uy_[c]};
    double r = 0, jx = 0, jy = 0;
    for (std::size_t k = 0; k < q; k++) {
      const double v = f_[k * n() + c];
      r += v, jx += cx[k] * v, jy += cy[k] * v;
    }
    const double denom = r * (1 + 0.5 * drag_[c]);
    return {(jx + 0.5 * fx_[c]) / denom, (jy + 0.5 * fy_[c]) / denom};
  }

  Options o_;
  std::vector<double> f_, g_;
  std::vector<unsigned char> solid_;
  std::vector<double> wall_ux_, wall_uy_, drag_, fx_, fy_;
  std::size_t steps_ = 0;
};

}  // namespace physis::continuum

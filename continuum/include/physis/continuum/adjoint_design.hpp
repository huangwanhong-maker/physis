// The damped wave equation with a coefficient that varies in space, and the gradient of any functional of its
// trajectory with respect to that coefficient, its damping and its sources, by one solve of the discrete adjoint:
// the design of a medium so that waves in it compute a wanted map (inverse design).
//
// The equation. On a rectangle [0, Lx] × [0, Ly] with reflecting walls (∂η/∂n = 0),
//
//   η_tt + μ(x) η_t − ∇·(a(x) ∇η) = s(x, t),   η = η_t = 0 at t = 0,
//
// with a(x) > 0 the squared wave speed (for long surface waves a = g H, H the depth; for a membrane its tension
// over its density), μ(x) ≥ 0 a damping rate (1/s) and s a forcing. A grid of nx × ny cells (ny = 1 for a line)
// holds η at cell centres; the operator is the two-point flux form D η = −Gᵀ diag(ā) G η, G the differences across
// interior faces divided by the spacing and ā the arithmetic mean of a over a face's two cells, so that D is
// symmetric and negative semidefinite whatever a is, and the walls carry no flux. Time is leapfrog with the damping
// centred, as physis's Basin (waves.hpp) for a uniform medium:
//
//   d η^{n+1} = 2 η^n − e η^{n−1} + h² (D η^n + s^n),   d = 1 + μh/2,   e = 1 − μh/2,
//
// second order in time and space; stable when h² ρ(−D)/4 ≤ 1, which the Gershgorin bound on ρ(−D) secures (a step
// above it is refused). Undamped, the scheme conserves exactly the discrete energy
// E^{n+½} = ½ |(η^{n+1} − η^n)/h|² − ½ (η^{n+1})ᵀ D η^n (summed over cells, times the cell area), which is positive
// below the stability bound; damped, it does not rise.
//
// The adjoint. For J = Σ_{n=1}^{N} ℓ_n(η^n), the Lagrangian with multipliers λ^{n+1} on the residuals of the steps
// gives the backward recurrence (Givoli 2021 surveys the method for waves; Plessix 2006 for seismic inversion)
//
//   d λ^k = ∂ℓ_k/∂η^k + 2 λ^{k+1} − e λ^{k+2} + h² D λ^{k+1},   λ^{N+1} = λ^{N+2} = 0,
//
// and the gradient, exact for the discrete J (to rounding, not to the order of the scheme):
//
//   ∂J/∂ā_f = −h² Σ_n (G λ^{n+1})_f (G η^n)_f,   ∂J/∂a_i = ½ Σ_{faces f of i} ∂J/∂ā_f,
//   ∂J/∂μ_i = −(h/2) Σ_n λ_i^{n+1} (η_i^{n+1} − η_i^{n−1}),   ∂J/∂s_i^n = h² λ_i^{n+1}.
//
// One forward and one backward sweep give the gradient with respect to every cell at once, whatever their number:
// what a finite difference would need one solve per cell for. Its continuum limit is the Hadamard form
// δJ/δa = −∫ ∇λ·∇η dt.
//
// Limits: a linear medium with coefficients fixed in time (a caller who varies μ in time steps with step() and
// keeps the adjoint for the time-invariant case); reflecting walls only (no absorbing layers); the trajectory is
// stored whole (memory nx·ny·N; no checkpointing). Checks: tests/check_adjoint_design.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

namespace physis::continuum {

class HeterogeneousWave {
 public:
  using Vector = std::vector<double>;
  struct Options {
    std::size_t nx = 32, ny = 32;
    double lx = 1, ly = 1;  // m
    double step = 0;        // h, s; 0 for 0.9 of the stable limit
  };

  // `coefficient` a (m²/s²) and `damping` μ (1/s), one value per cell, row by row (index j nx + i).
  HeterogeneousWave(const Options& o, Vector coefficient, Vector damping) : o_(o), a_(std::move(coefficient)), mu_(std::move(damping)) {
    if (o.nx < 1 || o.ny < 1 || o.nx * o.ny < 2 || !(o.lx > 0) || !(o.ly > 0))
      throw std::invalid_argument("physis::continuum::HeterogeneousWave: at least two cells, positive sides");
    if (a_.size() != cells() || mu_.size() != cells()) throw std::invalid_argument("physis::continuum::HeterogeneousWave: one coefficient and one damping per cell");
    for (std::size_t c = 0; c < cells(); c++)
      if (!(a_[c] > 0) || !(mu_[c] >= 0)) throw std::invalid_argument("physis::continuum::HeterogeneousWave: a > 0 and μ ≥ 0 in every cell");
    dx_ = o.lx / static_cast<double>(o.nx), dy_ = o.ly / static_cast<double>(o.ny);
    const double limit = stable_limit();
    h_ = o.step > 0 ? o.step : 0.9 * limit;
    if (h_ > limit * (1 + 1e-12)) throw std::invalid_argument("physis::continuum::HeterogeneousWave: the step exceeds the stable limit 2/√ρ(−D)");
  }

  std::size_t nx() const { return o_.nx; }
  std::size_t ny() const { return o_.ny; }
  std::size_t cells() const { return o_.nx * o_.ny; }
  double dx() const { return dx_; }
  double dy() const { return dy_; }
  double step_size() const { return h_; }
  double cell_area() const { return dx_ * dy_; }
  const Vector& coefficient() const { return a_; }
  const Vector& damping() const { return mu_; }

  // The Gershgorin bound on ρ(−D) and the step it allows, 2/√ρ.
  double stable_limit() const {
    double rho = 0;
    for (std::size_t j = 0; j < o_.ny; j++)
      for (std::size_t i = 0; i < o_.nx; i++) {
        double row = 0;
        const std::size_t c = j * o_.nx + i;
        if (i > 0) row += 2 * 0.5 * (a_[c] + a_[c - 1]) / (dx_ * dx_);
        if (i + 1 < o_.nx) row += 2 * 0.5 * (a_[c] + a_[c + 1]) / (dx_ * dx_);
        if (j > 0) row += 2 * 0.5 * (a_[c] + a_[c - o_.nx]) / (dy_ * dy_);
        if (j + 1 < o_.ny) row += 2 * 0.5 * (a_[c] + a_[c + o_.nx]) / (dy_ * dy_);
        rho = std::max(rho, row);
      }
    return rho > 0 ? 2 / std::sqrt(rho) : 1e300;
  }

  // out = D u = ∇·(a ∇u), two-point fluxes, reflecting walls.
  void apply(const Vector& u, Vector& out) const {
    out.assign(cells(), 0.0);
    const std::size_t nx = o_.nx;
    for (std::size_t j = 0; j < o_.ny; j++)
      for (std::size_t i = 0; i < nx; i++) {
        const std::size_t c = j * nx + i;
        if (i + 1 < nx) {
          const double flux = 0.5 * (a_[c] + a_[c + 1]) * (u[c + 1] - u[c]) / (dx_ * dx_);
          out[c] += flux, out[c + 1] -= flux;
        }
        if (j + 1 < o_.ny) {
          const double flux = 0.5 * (a_[c] + a_[c + nx]) * (u[c + nx] - u[c]) / (dy_ * dy_);
          out[c] += flux, out[c + nx] -= flux;
        }
      }
  }

  // One step: next from now and before, with a source (m/s², per cell; null for none) and, optionally, a damping
  // field for this step in place of μ (a caller's time-varying or state-dependent damping).
  void step(const Vector& before, const Vector& now, Vector& next, const Vector* source = nullptr, const Vector* damping = nullptr) const {
    Vector lap;
    apply(now, lap);
    next.resize(cells());
    const Vector& mu = damping ? *damping : mu_;
    for (std::size_t c = 0; c < cells(); c++) {
      const double gh = 0.5 * mu[c] * h_, s = source ? (*source)[c] : 0.0;
      next[c] = (2 * now[c] - (1 - gh) * before[c] + h_ * h_ * (lap[c] + s)) / (1 + gh);
    }
  }

  // The trajectory η^0 = 0, η^1, ..., η^N from rest, the source s^n (n = 0 ... N − 1) filled by the caller.
  std::vector<Vector> run(std::size_t steps, const std::function<void(std::size_t, Vector&)>& source) const {
    std::vector<Vector> eta(steps + 1, Vector(cells(), 0.0));
    Vector before(cells(), 0.0), s(cells(), 0.0);
    for (std::size_t n = 0; n < steps; n++) {
      std::fill(s.begin(), s.end(), 0.0);
      source(n, s);
      step(n == 0 ? before : eta[n - 1], eta[n], eta[n + 1], &s);
    }
    return eta;
  }

  // The discrete energy E^{n+½} of a pair of successive states (J; per unit density, times the cell area).
  double energy(const Vector& now, const Vector& next) const {
    Vector lap;
    apply(now, lap);
    double kinetic = 0, potential = 0;
    for (std::size_t c = 0; c < cells(); c++) {
      const double v = (next[c] - now[c]) / h_;
      kinetic += 0.5 * v * v, potential -= 0.5 * next[c] * lap[c];
    }
    return (kinetic + potential) * cell_area();
  }

  struct Gradient {
    Vector coefficient, damping;  // ∂J/∂a_i, ∂J/∂μ_i
    std::vector<Vector> source;   // ∂J/∂s_i^n, n = 0 ... N − 1
  };

  // The gradient of J = Σ_{n ≥ 1} ℓ_n(η^n) along a trajectory from run(); `dl(n, η^n, out)` writes ∂ℓ_n/∂η^n.
  Gradient gradient(const std::vector<Vector>& eta, const std::function<void(std::size_t, const Vector&, Vector&)>& dl) const {
    const std::size_t N = eta.size() - 1, nc = cells(), nx = o_.nx;
    if (N < 1) throw std::invalid_argument("physis::continuum::HeterogeneousWave::gradient: a trajectory of at least one step");
    std::vector<Vector> lambda(N + 3, Vector(nc, 0.0));  // λ^k for k = 0 ... N + 2
    Vector lap, g(nc);
    for (std::size_t k = N; k >= 1; k--) {
      std::fill(g.begin(), g.end(), 0.0);
      dl(k, eta[k], g);
      apply(lambda[k + 1], lap);
      for (std::size_t c = 0; c < nc; c++) {
        const double gh = 0.5 * mu_[c] * h_;
        lambda[k][c] = (g[c] + 2 * lambda[k + 1][c] - (1 - gh) * lambda[k + 2][c] + h_ * h_ * lap[c]) / (1 + gh);
      }
    }
    Gradient out;
    out.coefficient.assign(nc, 0.0), out.damping.assign(nc, 0.0);
    out.source.assign(N, Vector(nc, 0.0));
    const Vector zero(nc, 0.0);
    for (std::size_t n = 0; n < N; n++) {
      const Vector& l = lambda[n + 1];
      const Vector& e = eta[n];
      const Vector& previous = n == 0 ? zero : eta[n - 1];
      for (std::size_t c = 0; c < nc; c++) {
        out.source[n][c] = h_ * h_ * l[c];
        out.damping[c] -= 0.5 * h_ * l[c] * (eta[n + 1][c] - previous[c]);
      }
      for (std::size_t j = 0; j < o_.ny; j++)
        for (std::size_t i = 0; i < nx; i++) {
          const std::size_t c = j * nx + i;
          if (i + 1 < nx) {
            const double dJ = -h_ * h_ * ((l[c + 1] - l[c]) / dx_) * ((e[c + 1] - e[c]) / dx_);
            out.coefficient[c] += 0.5 * dJ, out.coefficient[c + 1] += 0.5 * dJ;
          }
          if (j + 1 < o_.ny) {
            const double dJ = -h_ * h_ * ((l[c + nx] - l[c]) / dy_) * ((e[c + nx] - e[c]) / dy_);
            out.coefficient[c] += 0.5 * dJ, out.coefficient[c + nx] += 0.5 * dJ;
          }
        }
    }
    return out;
  }

 private:
  Options o_;
  Vector a_, mu_;
  double dx_ = 0, dy_ = 0, h_ = 0;
};

}  // namespace physis::continuum

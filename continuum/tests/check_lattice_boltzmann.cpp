// Checks of the D2Q9 lattice Boltzmann method (lattice_boltzmann.hpp) against closed forms and exact invariants.
//
// - The decay of a shear wave u_x = U sin(k y) in a periodic box gives ν = (τ − ½)/3: the measured rate
//   ln(A₁/A₂)/(k² Δt) within 1% at 64 cells per wavelength for τ = 0.6, 0.8, 1.0, 1.5, and its error falls as k²
//   (the ratio of the errors at 32 and 64 cells between 3.5 and 4.5 at τ = 0.8): the method is second order.
// - Plane Poiseuille flow between bounce-back walls driven by a body force g: the profile is the parabola
//   g/(2ν) y (W − y) plus a uniform slip u_s = g (16Λ − 3)/(24ν), Λ = (τ − ½)², at every τ (0.6, 0.8, 1, 1.5;
//   within 10⁻⁹ of the parabola's peak), the slip derived from the exact steady populations (in the manner of He
//   et al. 1997); slip-free at Ginzburg and d'Humières's Λ = 3/16, τ = ½ + √3/4 (within 10⁻⁹).
// - Plane Couette flow between a wall at rest and one moving at U: the linear profile U y/W, exactly (10⁻⁹ of U).
// - Darcy's law: a uniform force F against a uniform Brinkman drag k in a periodic box gives u = F/(ρk), exactly
//   (10⁻¹⁰ relative), the drag being implicit.
// - Brinkman's channel: walls, a force and a drag, against u = (g/k)(1 − cosh(y/λ)/cosh(W/2λ)), λ = √(ν/k): within
//   3 × 10⁻⁴ of g/k at W = 32 cells, λ = W/5, and second order (error ratio between 3.5 and 4.5 from 16 to 32).
// - Mass is conserved to rounding (10⁻¹²) in a box with obstacles; in a periodic box without walls or drag the
//   bare momentum rises by exactly the total force each step (10⁻¹²).
// - The conversion of a lattice viscosity to SI: ν Δx²/Δt.

#include <algorithm>
#include <cmath>
#include <numbers>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/continuum/lattice_boltzmann.hpp>

using calx::verification::Suite;
using physis::continuum::LatticeBoltzmann;

namespace {

// The rate of decay of a shear wave, as a viscosity.
double shear_viscosity(std::size_t n, double tau) {
  LatticeBoltzmann lb({4, n, tau});
  const double k = 2 * std::numbers::pi / static_cast<double>(n), U = 1e-3;
  lb.initialise([](std::size_t, std::size_t) { return 1.0; }, [&](std::size_t, std::size_t j) { return U * std::sin(k * static_cast<double>(j)); },
                [](std::size_t, std::size_t) { return 0.0; });
  auto amplitude = [&] {
    double a = 0;
    for (std::size_t j = 0; j < n; j++) a += lb.ux(0, j) * std::sin(k * static_cast<double>(j));
    return 2 * a / static_cast<double>(n);
  };
  lb.step(20);  // past the start's transient
  const double a1 = amplitude();
  const auto steps = static_cast<std::size_t>(1.0 / (lb.viscosity() * k * k));
  lb.step(steps);
  return std::log(a1 / amplitude()) / (k * k * static_cast<double>(steps));
}

// A channel of W fluid cells between solid rows; returns the solver after it has settled.
LatticeBoltzmann channel(std::size_t W, double tau, double g, double drag, double steps_in_viscous_times) {
  LatticeBoltzmann lb({2, W + 2, tau});
  for (std::size_t i = 0; i < 2; i++) {
    lb.set_solid(i, 0), lb.set_solid(i, W + 1);
    for (std::size_t j = 1; j <= W; j++) lb.set_drag(i, j, drag);
  }
  lb.set_force(g, 0);
  const double rate = drag + lb.viscosity() * 10 / static_cast<double>(W * W);
  lb.step(static_cast<std::size_t>(steps_in_viscous_times / rate));
  return lb;
}

double brinkman_error(std::size_t W, double tau) {
  const double nu = physis::continuum::lattice_viscosity(tau), lam = 0.2 * static_cast<double>(W), k = nu / (lam * lam), g = 1e-6;
  const LatticeBoltzmann lb = channel(W, tau, g, k, 40);
  double err = 0;
  for (std::size_t j = 1; j <= W; j++) {
    const double y = static_cast<double>(j) - 0.5 - 0.5 * static_cast<double>(W);
    err = std::max(err, std::abs(lb.ux(0, j) - g / k * (1 - std::cosh(y / lam) / std::cosh(0.5 * static_cast<double>(W) / lam))));
  }
  return err / (g / k);
}

}  // namespace

int main() {
  Suite s;

  // The shear wave.
  for (double tau : {0.6, 0.8, 1.0, 1.5}) {
    const double nu = physis::continuum::lattice_viscosity(tau);
    s.check("shear wave: ν = (τ − ½)/3 within 1% at 64 cells, τ = " + std::to_string(tau), shear_viscosity(64, tau) / nu - 1, 1e-2);
  }
  {
    const double nu = physis::continuum::lattice_viscosity(0.8);
    const double ratio = (shear_viscosity(32, 0.8) / nu - 1) / (shear_viscosity(64, 0.8) / nu - 1);
    s.require("shear wave: the error falls as k² (ratio from 32 to 64 cells in [3.5, 4.5])", ratio > 3.5 && ratio < 4.5, std::to_string(ratio));
  }

  // Poiseuille's parabola and its slip.
  {
    const std::size_t W = 30;
    const double g = 1e-6;
    for (double tau : {0.6, 0.8, 1.0, 1.5, 0.5 + std::sqrt(3.0) / 4}) {
      const double nu = physis::continuum::lattice_viscosity(tau), lambda = (tau - 0.5) * (tau - 0.5);
      const double slip = g * (16 * lambda - 3) / (24 * nu), peak = g * static_cast<double>(W * W) / (8 * nu);
      const LatticeBoltzmann lb = channel(W, tau, g, 0.0, 25);
      double err = 0;
      for (std::size_t j = 1; j <= W; j++) {
        const double y = static_cast<double>(j) - 0.5;
        err = std::max(err, std::abs(lb.ux(0, j) - (g / (2 * nu) * y * (static_cast<double>(W) - y) + slip)));
      }
      s.check("Poiseuille: parabola plus the slip g(16Λ − 3)/(24ν), τ = " + std::to_string(tau), err / peak, 1e-9);
    }
  }

  // Couette.
  {
    const std::size_t W = 20;
    const double U = 1e-3;
    LatticeBoltzmann lb({2, W + 2, 0.8});
    for (std::size_t i = 0; i < 2; i++) lb.set_solid(i, 0), lb.set_solid(i, W + 1, true, U, 0);
    lb.step(static_cast<std::size_t>(30.0 * W * W / lb.viscosity()));
    double err = 0;
    for (std::size_t j = 1; j <= W; j++) err = std::max(err, std::abs(lb.ux(0, j) - U * (static_cast<double>(j) - 0.5) / static_cast<double>(W)));
    s.check("Couette: the linear profile U y/W", err / U, 1e-9);
  }

  // Darcy.
  {
    LatticeBoltzmann lb({4, 4, 0.7});
    const double F = 2e-6, k = 0.05;
    for (std::size_t j = 0; j < 4; j++)
      for (std::size_t i = 0; i < 4; i++) lb.set_drag(i, j, k);
    lb.set_force(F, 0);
    lb.step(3000);
    s.check("Darcy: u = F/(ρk) under a uniform force and drag", lb.ux(1, 2) / (F / k) - 1, 1e-10);
  }

  // Brinkman's channel.
  {
    const double tau = 0.5 + std::sqrt(3.0) / 4;
    const double e16 = brinkman_error(16, tau), e32 = brinkman_error(32, tau);
    s.check("Brinkman: within 3e-4 of g/k at W = 32, λ = W/5", e32, 3e-4);
    s.require("Brinkman: second order (ratio from 16 to 32 cells in [3.5, 4.5])", e16 / e32 > 3.5 && e16 / e32 < 4.5, std::to_string(e16 / e32));
  }

  // Mass with obstacles; momentum under a force.
  {
    LatticeBoltzmann lb({24, 20, 0.9});
    calx::random::Stream rng(7, 1, 0, 0);
    for (std::size_t j = 6; j < 12; j++) lb.set_solid(8, j), lb.set_solid(9, j);
    for (std::size_t i = 0; i < 24; i++) lb.set_solid(i, 0), lb.set_solid(i, 19);
    lb.initialise([&](std::size_t, std::size_t) { return 1 + 0.01 * (rng.uniform() - 0.5); }, [&](std::size_t, std::size_t) { return 0.01 * (rng.uniform() - 0.5); },
                  [&](std::size_t, std::size_t) { return 0.01 * (rng.uniform() - 0.5); });
    lb.set_force(1e-5, 0);
    const double m0 = lb.mass();
    lb.step(500);
    s.check("mass: conserved with obstacles and a force over 500 steps", lb.mass() / m0 - 1, 1e-12);
  }
  {
    LatticeBoltzmann lb({12, 10, 0.7});
    calx::random::Stream rng(7, 2, 0, 0);
    lb.initialise([&](std::size_t, std::size_t) { return 1 + 0.01 * (rng.uniform() - 0.5); }, [&](std::size_t, std::size_t) { return 0.01 * (rng.uniform() - 0.5); },
                  [&](std::size_t, std::size_t) { return 0.01 * (rng.uniform() - 0.5); });
    const double Fx = 3e-5, Fy = -2e-5;
    lb.set_force(Fx, Fy);
    const auto p0 = lb.momentum();
    lb.step(10);
    const auto p1 = lb.momentum();
    const double cells = 120;
    s.check("momentum: Σ f c rises by the total force each step (x)", (p1[0] - p0[0]) / (10 * cells * Fx) - 1, 1e-10);
    s.check("momentum: Σ f c rises by the total force each step (y)", (p1[1] - p0[1]) / (10 * cells * Fy) - 1, 1e-10);
  }

  s.check("SI: ν Δx²/Δt", physis::continuum::to_si_viscosity(1.0 / 6, 1e-3, 1e-4) - 1e-2 / 6, 1e-18);
  return s.done();
}

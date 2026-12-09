// Checks of scalar waves in a layered medium (layered_waves.hpp).
//
// - An interface: R² + (Z_b/Z_a) T² = 1 exactly (1e−15), and the scattering of an empty stack is the interface's
//   (1e−15).
// - The propagator of a five-layer crust has determinant 1 (1e−12) at several frequencies, and the scattering of
//   a wave incident on it conserves energy, |R|² + (Z_b/Z_t)|T|² = 1 (1e−12).
// - One layer over a half-space: the surface amplification is 2/√(cos²kH + α² sin²kH) with α = Z₁/Z_b at every
//   frequency (1e−12 relative) and 2/α at the quarter-wave frequency c₁/(4H) (Haskell 1960).
// - Eigenfrequencies of a uniform string: fixed–fixed nπc/L and free–fixed (n − ½)πc/L (1e−9 relative).
// - An independent method: the eigenvalues of the lattice's one-step map with rigid ends lie on the unit circle
//   (1e−10) and their angles are the propagator's eigenfrequencies of the same stack times Δt (1e−8).
// - The lattice against the propagator: the transform of its surface response to a traction impulse equals the
//   propagator's surface velocity per unit traction at five frequencies (1e−10 relative, the train truncated after
//   60 s, when it has decayed below 1e−14 of its first value).
// - The lattice conserves energy with a free top and a rigid bottom (1e−11 relative over 20000 steps).
// - Causality: a change of speed in the third layer leaves the surface trace identical to the last bit before the
//   two-way time to that layer's top, and changes it at that step.
// - The coda law: with every speed scaled by 1 + ε at fixed densities, H_ε(ω) = H(ω/(1 + ε))/(1 + ε) (1e−12
//   relative).
// - The stretching method on synthetic coda (a 12 Hz Ricker wavelet through the crust, a 2% drop of every speed)
//   reads ε* = −dv/(v + dv) within 2e−4 (the second-order error of the unstretched wavelet, ε² = 4e−4, halved).

#include <physis/continuum/layered_waves.hpp>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

using namespace physis::continuum;

namespace {

std::vector<Layer> crust(double eps_all = 0, double d3 = 0) {
  // The monograph's EC10 column (ch. 57): five strata of 600 m with shear speeds 2200, 3100, 2600, 3800 and 4400 m/s;
  // the densities are declared here (the monograph's engine takes them uniform).
  std::vector<Layer> s = {{600, 2300, 2200}, {600, 2600, 3100}, {600, 2400, 2600}, {600, 2700, 3800}, {600, 2800, 4400}};
  s[2].speed += d3;
  for (auto& l : s) l.speed *= 1 + eps_all;
  return s;
}

double ricker(double t, double f0) {
  const double a = std::numbers::pi * f0 * t;
  return (1 - 2 * a * a) * std::exp(-a * a);
}

// A trace sampled at dt_s from a train of impulses r_n at multiples of dt_r through a Ricker wavelet at t0.
std::vector<double> synthesise(const std::vector<double>& r, double dt_r, double dt_s, std::size_t samples, double f0, double t0) {
  std::vector<double> u(samples, 0.0);
  const double half = 0.2;
  for (std::size_t j = 0; j < samples; j++) {
    const double t = static_cast<double>(j) * dt_s;
    const long lo = std::max(0L, static_cast<long>(std::floor((t - t0 - half) / dt_r))), hi = static_cast<long>(std::ceil((t - t0 + half) / dt_r));
    double s = 0;
    for (long n = lo; n <= hi && n < static_cast<long>(r.size()); n++)
      if (r[static_cast<std::size_t>(n)] != 0) s += r[static_cast<std::size_t>(n)] * ricker(t - t0 - static_cast<double>(n) * dt_r, f0);
    u[j] = s;
  }
  return u;
}

}  // namespace

int main() {
  calx::verification::Suite s;

  {
    const double Za = 2300.0 * 2200.0, Zb = 2600.0 * 3100.0;
    const double R = interface_reflection(Za, Zb), T = interface_transmission(Za, Zb);
    s.check("interface: R² + (Z_b/Z_a) T² = 1", R * R + Zb / Za * T * T - 1, 1e-15);
    const auto sc = scattering(Za, {}, Zb, 10.0);
    s.check("interface: an empty stack scatters as the interface", std::abs(sc.reflection - R) + std::abs(sc.transmission - T), 1e-15);
  }

  {
    const auto c = crust();
    double det = 0, flux = 0;
    const double Zt = 2000.0 * 1500.0, Zb = 3000.0 * 4800.0;
    for (double f : {0.7, 3.0, 11.0, 27.5}) {
      const double w = 2 * std::numbers::pi * f;
      const auto p = stack_propagator(c, w);
      det = std::max(det, std::fabs(p[0] * p[3] - p[1] * p[2] - 1));
      const auto sc = scattering(Zt, c, Zb, w);
      flux = std::max(flux, std::fabs(std::norm(sc.reflection) + Zb / Zt * std::norm(sc.transmission) - 1));
    }
    s.check("propagator: det P = 1 for the crust", det, 1e-12);
    s.check("scattering: energy conserved, |R|² + (Z_b/Z_t)|T|² = 1", flux, 1e-12);
  }

  {
    const std::vector<Layer> one = {{30, 1800, 200}};
    const double Zb = 2200.0 * 800.0, alpha = one[0].impedance() / Zb;
    double worst = 0;
    for (double f : {0.3, 1.0, 1.9, 4.4, 9.0}) {
      const double w = 2 * std::numbers::pi * f, kH = w / 200.0 * 30.0;
      const double exact = 2 / std::sqrt(std::cos(kH) * std::cos(kH) + alpha * alpha * std::sin(kH) * std::sin(kH));
      worst = std::max(worst, std::fabs(std::abs(surface_amplification(one, Zb, w)) / exact - 1));
    }
    s.check("site: one layer's amplification 2/√(cos² kH + α² sin² kH) (relative)", worst, 1e-12);
    const double w0 = 2 * std::numbers::pi * 200.0 / (4 * 30.0);
    s.check("site: 2/α at the quarter-wave frequency c/(4H) (relative)", std::abs(surface_amplification(one, Zb, w0)) / (2 / alpha) - 1, 1e-12);
  }

  {
    const std::vector<Layer> u = {{120, 1000, 300}};
    const double L = 120, c = 300;
    const auto ff = eigenfrequencies(u, End::fixed, End::fixed, 6.5 * std::numbers::pi * c / L);
    const auto fr = eigenfrequencies(u, End::free, End::fixed, 6.2 * std::numbers::pi * c / L);
    double e1 = ff.size() == 6 ? 0 : 1, e2 = fr.size() == 6 ? 0 : 1;
    for (std::size_t n = 0; n < ff.size() && n < 6; n++) e1 = std::max(e1, std::fabs(ff[n] / ((n + 1) * std::numbers::pi * c / L) - 1));
    for (std::size_t n = 0; n < fr.size() && n < 6; n++) e2 = std::max(e2, std::fabs(fr[n] / ((n + 0.5) * std::numbers::pi * c / L) - 1));
    s.check("eigenfrequencies: fixed–fixed nπc/L, six of them (relative)", e1, 1e-9);
    s.check("eigenfrequencies: free–fixed (n − ½)πc/L, six of them (relative)", e2, 1e-9);
  }

  {
    // Three layers of 3, 5 and 2 cells with rigid ends: the lattice's one-step map against the propagator.
    const double dt = 0.01;
    const std::vector<Layer> st = {{3 * dt * 200, 1500, 200}, {5 * dt * 450, 2100, 450}, {2 * dt * 300, 1200, 300}};
    LayeredLattice m(st, dt, LayeredLattice::Boundary::rigid, LayeredLattice::Boundary::rigid);
    const std::size_t n = 2 * m.cells();
    calx::linalg::Matrix M(n);
    for (std::size_t j = 0; j < n; j++) {
      std::vector<double> e(n, 0.0);
      e[j] = 1;
      m.set_state(e);
      m.step();
      const auto col = m.state();
      for (std::size_t i = 0; i < n; i++) M(i, j) = col[i];
    }
    const auto ev = calx::linalg::eigenvalues(M);
    double unit = 0;
    std::vector<double> angles;
    for (const auto& z : ev) {
      unit = std::max(unit, std::fabs(std::abs(z) - 1));
      const double a = std::fabs(std::arg(z));
      if (a > 1e-6 && a < std::numbers::pi - 1e-6 && std::arg(z) > 0) angles.push_back(a);
    }
    std::sort(angles.begin(), angles.end());
    auto roots = eigenfrequencies(st, End::fixed, End::fixed, std::numbers::pi / dt * (1 - 1e-7), 20000);
    s.check("lattice: the one-step map's eigenvalues lie on the unit circle", unit, 1e-10);
    double worst = angles.size() == roots.size() && !roots.empty() ? 0 : 1;
    for (std::size_t k = 0; k < angles.size() && k < roots.size(); k++) worst = std::max(worst, std::fabs(angles[k] - roots[k] * dt));
    s.check("lattice: its angles are the propagator's eigenfrequencies times Δt (rad)", worst, 1e-8, "rad");
  }

  {
    const auto c = crust();
    const double dt = 1e-3;
    const auto r = LayeredLattice::impulse_response(c, dt, 60000);
    LayeredLattice probe(c, dt);
    const auto& rs = probe.rounded_stack();
    const std::vector<Layer> above(rs.begin(), rs.end() - 1);
    const double Zb = rs.back().impedance();
    double tail = 0;
    for (std::size_t k = 59000; k < r.size(); k++) tail = std::max(tail, std::fabs(r[k]));
    double worst = 0;
    for (double f : {0.5, 2.0, 7.3, 12.0, 40.0}) {
      const double w = 2 * std::numbers::pi * f;
      const auto h = surface_velocity_per_traction(above, Zb, w);
      worst = std::max(worst, std::abs(train_transform(r, dt, w) - h) / std::abs(h));
    }
    s.require("lattice: the impulse train has decayed below 1e−14 of its first value", tail < 1e-14 * std::fabs(r[0]));
    s.check("lattice: its transform equals the propagator's surface response (relative)", worst, 1e-10);
  }

  {
    const auto c = crust();
    LayeredLattice m(c, 1e-3, LayeredLattice::Boundary::free, LayeredLattice::Boundary::rigid);
    m.step(1.0);
    const double e0 = m.energy();
    for (int k = 0; k < 20000; k++) m.step();
    s.check("lattice: energy conserved with free and rigid ends (relative)", m.energy() / e0 - 1, 1e-11);
  }

  {
    const double dt = 1e-3;
    const auto a = LayeredLattice::impulse_response(crust(), dt, 3000), b = LayeredLattice::impulse_response(crust(0, -220), dt, 3000);
    LayeredLattice probe(crust(), dt);
    const std::size_t arrival = 2 * probe.first_cell(2);
    bool identical = true;
    for (std::size_t k = 0; k < arrival; k++) identical = identical && a[k] == b[k];
    s.require("causality: the trace is identical before the two-way time to the changed layer", identical);
    s.require("causality: it changes at that step", a[arrival] != b[arrival]);
  }

  {
    const auto c = crust(), ce = crust(-0.02);
    const double eps = -0.02, Zb = c.back().impedance(), Zbe = ce.back().impedance();
    const std::vector<Layer> above(c.begin(), c.end() - 1), above_e(ce.begin(), ce.end() - 1);
    double worst = 0;
    for (double f : {0.9, 4.0, 13.0}) {
      const double w = 2 * std::numbers::pi * f;
      const auto he = surface_velocity_per_traction(above_e, Zbe, w), h = surface_velocity_per_traction(above, Zb, w / (1 + eps)) / (1 + eps);
      worst = std::max(worst, std::abs(he - h) / std::abs(h));
    }
    s.check("coda law: H_ε(ω) = H(ω/(1 + ε))/(1 + ε) (relative)", worst, 1e-12);
  }

  {
    // The base medium on cells of dt; the perturbed medium has the same cells at dt/(1 + ε) and the same reflection
    // coefficients, its surface velocity divided by 1 + ε.
    const double dt = 1e-3, eps = -0.02, f0 = 12.0, t0 = 0.12, ds = 1e-3;
    const auto r = LayeredLattice::impulse_response(crust(), dt, 9000);
    std::vector<double> rp(r);
    for (double& v : rp) v /= 1 + eps;
    const std::size_t samples = 8000;
    const auto ub = synthesise(r, dt, ds, samples, f0, t0), up = synthesise(rp, dt / (1 + eps), ds, samples, f0, t0);
    const auto st = stretching_estimate(ub, up, ds, 2.0, 6.0, 0.05, t0);
    s.check("stretching: ε* = −dv/(v + dv) on the coda of a uniform 2% drop", st.epsilon - (-eps / (1 + eps)), 2e-4);
  }

  return s.done();
}

// Checks of the equivalent-barotropic vorticity equation and its nudging observer (barotropic.hpp).
//
// - Rossby dispersion: a single mode of a 32 × 32 grid turns at ω = U k − Q_y k/(k² + l² + k_d²) (relative 1e−8 from
//   its phase after one unit of time), with Q_y = β and with Q_y = β + k_d² U; and in one dimension; the monograph's
//   EC3 values ω(2) = 1.490909 and ω(4) = 4.228571 (U = 1.2, β = 2.5, k_d² = 1.5) follow from the Galilean form (1e−6).
// - Damping: the mode's amplitude decays as e^{−rt} (relative 1e−10).
// - Group velocity: a packet of short Rossby waves (k₀ = 2, β = k_d = 1, U = 0) carries its energy east at
//   c_g = (k₀² − k_d²)/(k₀² + k_d²)² = 0.12 while its phase moves west (the energy's centroid, relative 1e−2 after it has
//   moved 48 units, 2.4 packet widths σ = 20; the spread of c_g over the packet's band moves it by about 1e−3).
// - Conservation: without damping, forcing or hyperviscosity, a turbulent 32 × 32 start with β, k_d and U keeps its
//   energy ½⟨|∇ψ|² + k_d²ψ²⟩ and enstrophy ½⟨q²⟩ to 1e−8 relative over 400 steps (RK4's error at ωh ≤ 0.02).
// - The nudging observer, every point observed: the error of the linear model (ny = 1) decays at exactly r + G
//   (relative 1e−6, the truth held at zero so that the observations are exact at every stage).
// - Stations every 4 points of a 64-point line, offset by one: the error's spectrum after 1000 steps of 0.001 equals
//   the exact propagator exp(M t) of the alias blocks M = D − (G/S) P 1 1ᵀ P*, P the offset's phases, derived afresh in
//   this program (relative 1e−7, RK4's error at |λ|h ≤ 0.03; at h = 0.0025 it is 2e−6, as h⁴ predicts); nudging_decay_rate() equals the blocks' abscissa computed apart, as
//   −ln ρ(exp M) (relative 1e−10). The slowest rate is not held to a fitted decay: the blocks' slowest eigenvalues are
//   close and complex, and a windowed fit converges only slowly.
// - Stations every 2 columns and rows of a 32 × 32 grid, at amplitude 1e−9 where the dynamics is linear: the same.

#include <physis/continuum/barotropic.hpp>

#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

using physis::continuum::BarotropicVorticity;

namespace {

double norm(const std::vector<double>& v) {
  double s = 0;
  for (double x : v) s += x * x;
  return std::sqrt(s);
}

// The observer of a truth held at zero: q itself is the error.
double observed_decay_rate(BarotropicVorticity& m, const std::vector<std::size_t>& stations, double gain, double t1, double t2) {
  const std::vector<double> zero(stations.size(), 0.0);
  BarotropicVorticity::Nudging n{&stations, gain, &zero, &zero};
  while (m.time() < t1 - 1e-12) m.step(&n);
  const double e1 = norm(m.potential_vorticity()), s1 = m.time();
  while (m.time() < t2 - 1e-12) m.step(&n);
  const double e2 = norm(m.potential_vorticity()), s2 = m.time();
  return std::log(e1 / e2) / (s2 - s1);
}


// The modes the truncation keeps (the 2/3 rule, no Nyquist row or column, no mean), restated here.
bool kept(const BarotropicVorticity& m, std::size_t i, std::size_t j) {
  const auto& p = m.parameters();
  const double kmax = std::numbers::pi * static_cast<double>(p.nx) / p.lx;
  const double lmax = p.ny > 1 ? std::numbers::pi * static_cast<double>(p.ny) / p.ly : 0.0;
  const double k = m.kx(i), l = m.ky(j);
  const bool kx = std::fabs(k) <= 2.0 / 3 * kmax + 1e-12 && i != p.nx / 2;
  const bool ly = p.ny == 1 || (std::fabs(l) <= 2.0 / 3 * lmax + 1e-12 && j != p.ny / 2);
  return kx && ly && (k * k + l * l) > 0;
}

// The alias blocks of the error's dynamics ė = (L − G M) e, derived afresh: the mask of stations every (sx, sy)
// from (ox, oy) has the transform N/S e^{−2πi(k ox/nx + l oy/ny)} on the reciprocal lattice, so mode b feeds mode a of
// one block with (1/S) e^{−2πi((a_x − b_x) ox/sx + (a_y − b_y) oy/sy)}.
struct Block {
  std::vector<std::size_t> modes;  // grid indices
  std::vector<std::pair<std::size_t, std::size_t>> offsets;  // (a_x, a_y)
  std::vector<std::complex<double>> M;  // row-major
};

std::vector<Block> blocks(const BarotropicVorticity& m, std::size_t sx, std::size_t sy, std::size_t ox, std::size_t oy, double G) {
  const auto& p = m.parameters();
  const std::size_t ax = p.nx / sx, ay = p.ny / sy;
  const double S = static_cast<double>(sx * sy), pi = std::numbers::pi;
  std::vector<Block> out;
  for (std::size_t j0 = 0; j0 < ay; j0++)
    for (std::size_t i0 = 0; i0 < ax; i0++) {
      Block b;
      for (std::size_t c = 0; c < sy; c++)
        for (std::size_t a = 0; a < sx; a++) {
          const std::size_t i = i0 + a * ax, j = j0 + c * ay;
          if (kept(m, i, j)) b.modes.push_back(j * p.nx + i), b.offsets.push_back({a, c});
        }
      const std::size_t n = b.modes.size();
      if (n == 0) continue;
      b.M.assign(n * n, 0.0);
      for (std::size_t r = 0; r < n; r++) {
        const std::size_t i = b.modes[r] % p.nx, j = b.modes[r] / p.nx;
        b.M[r * n + r] += std::complex<double>(-p.damping, -m.frequency(m.kx(i), m.ky(j)));
        for (std::size_t q = 0; q < n; q++) {
          const double ph = -2 * pi * ((static_cast<double>(b.offsets[r].first) - static_cast<double>(b.offsets[q].first)) * static_cast<double>(ox) / static_cast<double>(sx) +
                                       (static_cast<double>(b.offsets[r].second) - static_cast<double>(b.offsets[q].second)) * static_cast<double>(oy) / static_cast<double>(sy));
          b.M[r * n + q] -= G / S * std::complex<double>(std::cos(ph), std::sin(ph));
        }
      }
      out.push_back(std::move(b));
    }
  return out;
}

// The real form of a complex block, scaled by t.
calx::linalg::Matrix real_form(const Block& b, double t) {
  const std::size_t n = b.modes.size();
  calx::linalg::Matrix R(2 * n);
  for (std::size_t r = 0; r < n; r++)
    for (std::size_t q = 0; q < n; q++) {
      const auto v = t * b.M[r * n + q];
      R(r, q) = v.real(), R(r, q + n) = -v.imag(), R(r + n, q) = v.imag(), R(r + n, q + n) = v.real();
    }
  return R;
}

// e(t) = exp(M t) e(0), block by block.
std::vector<std::complex<double>> propagate(const BarotropicVorticity& m, std::size_t sx, std::size_t sy, std::size_t ox, std::size_t oy, double G,
                                            const std::vector<std::complex<double>>& e0, double t) {
  std::vector<std::complex<double>> out(e0.size(), 0.0);
  for (const auto& b : blocks(m, sx, sy, ox, oy, G)) {
    const std::size_t n = b.modes.size();
    const auto E = calx::linalg::expm(real_form(b, t));
    for (std::size_t r = 0; r < n; r++) {
      double re = 0, im = 0;
      for (std::size_t q = 0; q < n; q++) {
        const double xr = e0[b.modes[q]].real(), xi = e0[b.modes[q]].imag();
        re += E(r, q) * xr + E(r, q + n) * xi;
        im += E(r + n, q) * xr + E(r + n, q + n) * xi;
      }
      out[b.modes[r]] = {re, im};
    }
  }
  return out;
}

// The blocks' spectral abscissa as −(1/τ) ln ρ(exp(M τ)), τ = 1.
double abscissa(const BarotropicVorticity& m, std::size_t sx, std::size_t sy, double G) {
  double slowest = INFINITY;
  for (const auto& b : blocks(m, sx, sy, 0, 0, G)) slowest = std::min(slowest, -std::log(calx::linalg::spectral_radius(calx::linalg::expm(real_form(b, 1.0)))));
  return slowest;
}

double relative_gap(const std::vector<std::complex<double>>& a, const std::vector<std::complex<double>>& b) {
  double d = 0, n = 0;
  for (std::size_t i = 0; i < a.size(); i++) d += std::norm(a[i] - b[i]), n += std::norm(b[i]);
  return std::sqrt(d / n);
}

}  // namespace

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi;

  {  // Dispersion and damping of a single mode.
    double worst = 0, worst_tilt = 0, worst_1d = 0, decay = 0;
    for (int tilt = 0; tilt < 2; tilt++) {
      BarotropicVorticity::Parameters p;
      p.nx = p.ny = 32;
      p.beta = 2.5, p.deformation = std::sqrt(1.5), p.U = 1.2, p.damping = tilt ? 0.1 : 0.0;
      p.mean_flow_tilts_interface = tilt == 1;
      p.step = 0.002;
      for (auto [ik, jl] : {std::pair<std::size_t, std::size_t>{2, 1}, {1, 3}, {4, 0}}) {
        BarotropicVorticity m(p);
        std::vector<double> q(m.size());
        for (std::size_t j = 0; j < p.ny; j++)
          for (std::size_t i = 0; i < p.nx; i++) q[j * p.nx + i] = std::cos(static_cast<double>(ik) * 2 * pi * i / p.nx + static_cast<double>(jl) * 2 * pi * j / p.ny);
        m.set_potential_vorticity(q);
        const auto c0 = m.coefficient(ik, jl);
        double phase = 0;  // accumulated step by step, so that it is not wrapped
        auto prev = c0;
        for (int k = 0; k < 500; k++) {
          m.step();
          phase += std::arg(m.coefficient(ik, jl) / prev), prev = m.coefficient(ik, jl);
        }
        const auto ratio = m.coefficient(ik, jl) / c0;
        const double omega = m.frequency(m.kx(ik), m.ky(jl));
        const double measured = -phase / m.time();
        (tilt ? worst_tilt : worst) = std::max(tilt ? worst_tilt : worst, std::fabs(measured / omega - 1));
        if (tilt) decay = std::max(decay, std::fabs(std::abs(ratio) / std::exp(-p.damping * m.time()) - 1));
      }
    }
    {
      BarotropicVorticity::Parameters p;
      p.nx = 64, p.ny = 1;
      p.beta = 2.5, p.deformation = std::sqrt(1.5), p.U = 1.2, p.step = 0.002;
      BarotropicVorticity m(p);
      std::vector<double> q(m.size());
      for (std::size_t i = 0; i < p.nx; i++) q[i] = std::sin(3 * 2 * pi * i / p.nx);
      m.set_potential_vorticity(q);
      const auto c0 = m.coefficient(3, 0);
      m.run(500);
      worst_1d = std::fabs(-std::arg(m.coefficient(3, 0) / c0) / m.time() / m.frequency(m.kx(3), 0) - 1);
      s.check("dispersion: the monograph's ω(2) = 1.490909 (Galilean form)", m.frequency(2, 0) - 1.490909, 1e-6);
      s.check("dispersion: the monograph's ω(4) = 4.228571 (Galilean form)", m.frequency(4, 0) - 4.228571, 1e-6);
    }
    s.check("dispersion: ω = U k − β k/(K² + k_d²), three modes (relative)", worst, 1e-8);
    s.check("dispersion: ω = U k − (β + k_d² U) k/(K² + k_d²) with the tilted interface (relative)", worst_tilt, 1e-8);
    s.check("dispersion: one dimension (relative)", worst_1d, 1e-8);
    s.check("damping: |q̂| decays as e^{−rt} (relative)", decay, 1e-10);
  }

  {  // Group velocity of a packet.
    BarotropicVorticity::Parameters p;
    p.nx = 1024, p.ny = 1, p.lx = 512;
    p.beta = 1, p.deformation = 1, p.U = 0, p.step = 0.25;
    BarotropicVorticity m(p);
    const double k0 = 2, sigma = 20, x0 = 200, dx = p.lx / static_cast<double>(p.nx);
    std::vector<double> psi(m.size());
    for (std::size_t i = 0; i < p.nx; i++) {
      const double x = static_cast<double>(i) * dx;
      psi[i] = std::exp(-0.5 * std::pow((x - x0) / sigma, 2)) * std::cos(k0 * x);
    }
    m.set_streamfunction(psi);
    auto centroid = [&]() {
      const auto f = m.streamfunction();
      double num = 0, den = 0;
      for (std::size_t i = 0; i < p.nx; i++) {
        const double fx = (f[(i + 1) % p.nx] - f[(i + p.nx - 1) % p.nx]) / (2 * dx);
        const double e = 0.5 * (fx * fx + f[i] * f[i]);
        num += static_cast<double>(i) * dx * e, den += e;
      }
      return num / den;
    };
    const double c0 = centroid();
    m.run(1600);
    const double cg = (centroid() - c0) / m.time();
    const double expected = m.group_velocity(k0, 0).first;
    s.check("group velocity: the packet's energy moves at (k₀² − k_d²)/(k₀² + k_d²)² (relative)", cg / expected - 1, 1e-2);
    s.require("group velocity: energy east, phase west (c_g > 0 > ω/k)", cg > 0 && m.frequency(k0, 0) / k0 < 0);
  }

  {  // Conservation.
    BarotropicVorticity::Parameters p;
    p.nx = p.ny = 32;
    p.beta = 2.5, p.deformation = 1.2, p.U = 0.7, p.step = 0.0025;
    BarotropicVorticity m(p);
    m.perturb(1.0, 7);
    const double e0 = m.energy(), z0 = m.enstrophy();
    m.run(400);
    s.check("conservation: energy without damping (relative)", m.energy() / e0 - 1, 1e-8);
    s.check("conservation: enstrophy without damping (relative)", m.enstrophy() / z0 - 1, 1e-8);
  }

  {  // The observer, every point observed.
    BarotropicVorticity::Parameters p;
    p.nx = 64, p.ny = 1, p.beta = 2.5, p.deformation = std::sqrt(1.5), p.U = 1.2, p.damping = 0.08, p.step = 0.001;
    BarotropicVorticity m(p);
    m.perturb(1.0, 3);
    const double G = 8;
    const auto all = m.regular_stations(1, 1);
    const double rate = observed_decay_rate(m, all, G, 0.0, 1.0);
    s.check("observer: every point observed, the error decays at r + G (relative)", rate / (p.damping + G) - 1, 1e-6);
    s.check("observer: the closed form gives r + G for full observation (relative)", m.nudging_decay_rate(1, 1, G) / (p.damping + G) - 1, 1e-12);
  }

  {  // Sparse stations on a line, offset by one point.
    BarotropicVorticity::Parameters p;
    p.nx = 64, p.ny = 1, p.beta = 2.5, p.deformation = std::sqrt(1.5), p.U = 1.2, p.damping = 0.08, p.step = 0.001;
    BarotropicVorticity m(p);
    m.perturb(1.0, 5);
    const double G = 8;
    const auto e0 = m.spectrum();
    const auto st = m.regular_stations(4, 1, 1, 0);
    const std::vector<double> zero(st.size(), 0.0);
    BarotropicVorticity::Nudging n{&st, G, &zero, &zero};
    for (int k = 0; k < 1000; k++) m.step(&n);
    const auto exact = propagate(m, 4, 1, 1, 0, G, e0, m.time());
    s.check("observer: stations every 4 points, the error follows the alias blocks' exact propagator (relative)", relative_gap(m.spectrum(), exact), 1e-7);
    s.check("observer: nudging_decay_rate() is the blocks' abscissa, from the spectral radius of their exponentials (relative)",
            m.nudging_decay_rate(4, 1, G) / abscissa(m, 4, 1, G) - 1, 1e-10);
  }

  {  // Sparse stations on a plane, at small amplitude.
    BarotropicVorticity::Parameters p;
    p.nx = p.ny = 32, p.beta = 2.5, p.deformation = 1.0, p.U = 0.5, p.damping = 0.05, p.step = 0.005;
    BarotropicVorticity m(p);
    m.perturb(1e-9, 11);
    const double G = 4;
    const auto e0 = m.spectrum();
    const auto st = m.regular_stations(2, 2);
    const std::vector<double> zero(st.size(), 0.0);
    BarotropicVorticity::Nudging n{&st, G, &zero, &zero};
    for (int k = 0; k < 400; k++) m.step(&n);
    const auto exact = propagate(m, 2, 2, 0, 0, G, e0, m.time());
    s.check("observer: stations every 2 columns and rows, linear regime, the exact propagator (relative)", relative_gap(m.spectrum(), exact), 1e-7);
    s.check("observer: the plane's rate is the blocks' abscissa (relative)", m.nudging_decay_rate(2, 2, G) / abscissa(m, 2, 2, G) - 1, 1e-10);
  }

  return s.done();
}

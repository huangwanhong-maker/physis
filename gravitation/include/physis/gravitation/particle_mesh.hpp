// Matter gathering in an expanding cube: where it goes to second order, and particles that pull one another by a mesh (Bouchet et al.
// 1995, A&A 296, 575; Quinn et al. 1997, astro-ph/9710043; Feng et al. 2016, MNRAS 463, 2273, FastPM).
//
// The beginning. A particle that stood at q stands at
//
//   x = q − D ∇φ₁ + D₂ ∇φ₂,  ∇²φ₁ = δ,  ∇²φ₂ = Σ_{i>j} (φ₁,ᵢᵢ φ₁,ⱼⱼ − φ₁,ᵢⱼ²),                                      (1)
//
// δ the field grown linearly to a = 1 where D = 1, D₂ ≃ −(3/7)D² from growth.hpp: the first term is Zel'dovich's approximation
// (1970), exact for a plane wave until paths cross.
//
// The motion. With time in 1/H₀, E = H/H₀ and the momentum p = a² dx/dt,
//
//   dx/dt = p/a²,  dp/dt = −∇ψ/a,  ∇²ψ = (3/2) Ω_m δ.                                                       (2)
//
// The mesh: δ by a cloud in cells, ψ and its slopes in Fourier's space, read back with the same cloud. The slope is the fourth-order
// difference between cells, which falls to nothing at the mesh's last wave: iκ would let the particles' own lattice, when it stands on that
// wave, pull them (16% of the growth with two cells to a particle). The cloud's
// blurring is left in, since dividing it out raises the lattice of the particles themselves; pairs nearer than about two cells pull
// too weakly, and a wave of λ cells by a part (π/λ)²·2/3. The steps are kick, drift, kick. With `growing` the factors
//
//   drift = [D(b) − D(a)]/(a_r³ E_r D′_r),  kick = [G(b) − G(a)]/(a_r² E_r G′_r),  G = a³ E D′,  ′ = d/da,                  (3)
//
// taken at the a_r where the other variable stands, let Zel'dovich's motion through exactly, so that few steps keep the large scales right (Feng et
// al., eqs. 14–15); otherwise they are ∫dt/a² and ∫dt/a.
//
// Matter alone gathers; the other fluids of the universe are smooth. Units: the cube's length; momenta in it times H₀.
//
// Checks: tests/check_particle_mesh.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <calx/quadrature/gauss.hpp>
#include <physis/analysis/periodic_field.hpp>
#include <physis/gravitation/growth.hpp>

namespace physis::gravitation {

using analysis::Coefficients;
using analysis::PeriodicCube;
using analysis::Point3;

// The slopes of the field whose Laplacian is δ; `differences` takes them by the difference of fourth order between cells.
inline std::array<std::vector<double>, 3> inverse_laplacian_slopes(const Coefficients& d, const PeriodicCube& c, calx::scheduler::ThreadPool& pool, bool differences = false) {
  std::array<std::vector<double>, 3> g;
  const double h = c.cell();
  for (int axis = 0; axis < 3; axis++) {
    Coefficients s(d.size());
    analysis::each_wave(c, pool, [&](std::size_t i, std::size_t j, std::size_t l, std::size_t at) {
      const double kx = c.wave(i), ky = c.wave(j), kz = c.wave(l), k2 = kx * kx + ky * ky + kz * kz;
      double k = c.wave(axis == 0 ? i : axis == 1 ? j : l, true);
      if (differences) k = (8 * std::sin(k * h) - std::sin(2 * k * h)) / (6 * h);
      s[at] = k2 == 0 ? 0 : std::complex<double>(0, -k / k2) * d[at];
    });
    g[static_cast<std::size_t>(axis)] = analysis::field_of(std::move(s), c, pool);
  }
  return g;
}

struct Particles {
  double a = 1;                   // the scale factor
  std::vector<Point3> x, p;       // positions in [0, L), momenta a² dx/dt/H₀
};

// Particles on the cube's corners, displaced by (1) at the scale factor a.
inline Particles lagrangian_particles(const Coefficients& linear, const PeriodicCube& c, const Universe& u, const Growth& growth, double a, calx::scheduler::ThreadPool& pool, bool second = true) {
  const auto first = inverse_laplacian_slopes(linear, c, pool);
  std::array<std::vector<double>, 3> next;
  if (second) {
    std::array<std::vector<double>, 6> t;  // φ,xx yy zz xy xz yz
    static constexpr int pairs[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
    for (int q = 0; q < 6; q++) {
      Coefficients s(linear.size());
      analysis::each_wave(c, pool, [&](std::size_t i, std::size_t j, std::size_t l, std::size_t at) {
        const double k[3] = {c.wave(i), c.wave(j), c.wave(l)}, k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
        const bool cross = q > 2;
        const double e[3] = {c.wave(i, cross), c.wave(j, cross), c.wave(l, cross)};
        s[at] = k2 == 0 ? 0 : linear[at] * (e[pairs[q][0]] * e[pairs[q][1]] / k2);
      });
      t[static_cast<std::size_t>(q)] = analysis::field_of(std::move(s), c, pool);
    }
    std::vector<double> source(c.cells());
    for (std::size_t i = 0; i < source.size(); i++)
      source[i] = t[0][i] * t[1][i] + t[0][i] * t[2][i] + t[1][i] * t[2][i] - t[3][i] * t[3][i] - t[4][i] * t[4][i] - t[5][i] * t[5][i];
    next = inverse_laplacian_slopes(analysis::waves_of(source, c, pool), c, pool);
  }
  const double D = growth.factor(a), D2 = second ? growth.second(a) : 0, speed = a * a * u.expansion(a);
  const double f1 = growth.rate(a) * D * speed, f2 = second ? growth.second_rate(a) * D2 * speed : 0;
  Particles out;
  out.a = a;
  out.x.resize(c.cells());
  out.p.resize(c.cells());
  calx::scheduler::parallel_for(pool, c.n, 1, [&](std::size_t from, std::size_t to, std::size_t) {
    for (std::size_t i = from; i < to; i++) for (std::size_t j = 0; j < c.n; j++) for (std::size_t l = 0; l < c.n; l++) {
      const std::size_t at = (i * c.n + j) * c.n + l;
      const double q[3] = {static_cast<double>(i) * c.cell(), static_cast<double>(j) * c.cell(), static_cast<double>(l) * c.cell()};
      for (std::size_t s = 0; s < 3; s++) {
        const double g = first[s][at], h = second ? next[s][at] : 0;
        const double v = q[s] - D * g + D2 * h;
        out.x[at][s] = v - std::floor(v / c.length) * c.length;
        out.p[at][s] = -f1 * g + f2 * h;
      }
    }
  });
  return out;
}

// −∇ψ of (2) at each particle.
inline std::vector<Point3> mesh_pull(const std::vector<Point3>& x, const PeriodicCube& c, double omega_matter, calx::scheduler::ThreadPool& pool) {
  Coefficients d = analysis::waves_of(analysis::density_contrast(x, c, 2), c, pool);
  for (auto& v : d) v *= -1.5 * omega_matter;
  const auto g = inverse_laplacian_slopes(d, c, pool, true);
  std::vector<Point3> out(x.size());
  calx::scheduler::parallel_for(pool, x.size(), 4096, [&](std::size_t a, std::size_t b, std::size_t) {
    for (std::size_t i = a; i < b; i++) for (std::size_t s = 0; s < 3; s++) out[i][s] = analysis::read_field(g[s], x[i], c, 2);
  });
  return out;
}

struct MeshRun {
  bool growing = true;                                  // the factors of (3)
  std::function<void(const Particles&)> seen = {};      // called after every step, the momenta and places of one time
};

// Carries the particles through the scale factors given; the first is where they stand.
inline void gather(Particles& m, const PeriodicCube& mesh, const Universe& u, const Growth& growth, double omega_matter, const std::vector<double>& steps, calx::scheduler::ThreadPool& pool, const MeshRun& o = {}) {
  if (steps.size() < 2 || std::fabs(steps[0] - m.a) > 1e-12 * m.a) throw std::invalid_argument("gather: scale factors from where the particles stand");
  const auto rule = calx::quadrature::gauss_legendre(12);
  // D′ and G′, with G = a³ E D′ = a² E f D and dG/da = (3/2) Ω_m D/(a² E) by the growth equation
  const auto slope = [&](double a) { return growth.factor(a) * growth.rate(a) / a; };
  const auto G = [&](double a) { return a * a * a * u.expansion(a) * slope(a); };
  const auto G1 = [&](double a) { return 1.5 * omega_matter * growth.factor(a) / (a * a * u.expansion(a)); };
  const auto drift = [&](double a, double b, double r) {
    if (o.growing) return (growth.factor(b) - growth.factor(a)) / (r * r * r * u.expansion(r) * slope(r));
    return rule.on(a, b, [&](double s) { return 1 / (s * s * s * u.expansion(s)); });
  };
  const auto kick = [&](double a, double b, double r) {
    if (o.growing) return (G(b) - G(a)) / (r * r * u.expansion(r) * G1(r));
    return rule.on(a, b, [&](double s) { return 1 / (s * s * u.expansion(s)); });
  };
  auto pull = mesh_pull(m.x, mesh, omega_matter, pool);
  const auto push = [&](double by) { calx::scheduler::parallel_for(pool, m.p.size(), 8192, [&](std::size_t a, std::size_t b, std::size_t) { for (std::size_t i = a; i < b; i++) for (std::size_t s = 0; s < 3; s++) m.p[i][s] += by * pull[i][s]; }); };
  for (std::size_t n = 0; n + 1 < steps.size(); n++) {
    const double a = steps[n], b = steps[n + 1], half = std::sqrt(a * b);
    push(kick(a, half, a));
    const double d = drift(a, b, half);
    calx::scheduler::parallel_for(pool, m.x.size(), 8192, [&](std::size_t from, std::size_t to, std::size_t) {
      for (std::size_t i = from; i < to; i++) for (std::size_t s = 0; s < 3; s++) { const double v = m.x[i][s] + d * m.p[i][s]; m.x[i][s] = v - std::floor(v / mesh.length) * mesh.length; }
    });
    pull = mesh_pull(m.x, mesh, omega_matter, pool);
    push(kick(half, b, b));
    m.a = b;
    if (o.seen) o.seen(m);
  }
}

}  // namespace physis::gravitation

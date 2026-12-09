// Checks of cellular sheaves on graphs (sheaves.hpp).
//
// - The constant sheaf ℝ: its Laplacian is the graph Laplacian D − A entry for entry (exact), and on a graph of
//   two components with three independent cycles dim H⁰ = 2 and dim H¹ = E − V + C = 3; the constant sheaf ℝ³
//   triples both.
// - A line sheaf on a 5-cycle with one restriction −1 (odd monodromy) has H⁰ = H¹ = 0; with two restrictions −1
//   (even monodromy, gauge-equivalent to the constant sheaf) H⁰ = H¹ = 1.
// - The Euler characteristic dim H⁰ − dim H¹ = dim C⁰ − dim C¹ for twenty random sheaves of random stalk
//   dimensions (rank–nullity; exact in integers).
// - The energy identity xᵀLx = Σ_e w_e ‖F_v x_v − F_u x_u‖² for a random sheaf and cochain (to 1e−12).
// - A plane connection sheaf on an m-cycle with holonomy the rotation by θ: λ_min = 2 − 2 cos(θ/m) for m = 4, 7 and
//   θ = 0.3, 2.0, π (to 1e−12), and H⁰ = 0 for θ ≠ 0; H⁰ = 2 for θ = 0.
// - An SO(3) connection sheaf on a 5-cycle whose holonomy is a rotation about an axis n: H⁰ = 1 whatever the
//   angle, and the section at the base vertex is ±n (to 1e−10).
// - Harmonic extension of the constant sheaf on a path with its ends held at 0 and 1: linear interpolation
//   (to 1e−12), energy 1/(m − 1); on the frustrated plane cycle (θ = 2) with one vertex held, the residual energy
//   is positive and at least the Rayleigh bound λ_min ‖x‖².
// - Diffusion: ‖x(t) − Πx(0)‖ ≤ exp(−λ₊ t) ‖x(0) − Πx(0)‖ at t = 0.5, 2, and x(t) → Πx(0) (1e−8 at t = 40/λ₊).

#include <physis/discretisation/sheaves.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <vector>

using namespace physis::discretisation;
using calx::linalg::Rectangular;

namespace {

Rectangular rot2(double a) {
  Rectangular R(2, 2);
  R(0, 0) = std::cos(a), R(0, 1) = -std::sin(a), R(1, 0) = std::sin(a), R(1, 1) = std::cos(a);
  return R;
}
// Rodrigues: rotation by angle a about the unit axis n.
Rectangular rot3(std::array<double, 3> n, double a) {
  const double c = std::cos(a), s = std::sin(a), t = 1 - c;
  Rectangular R(3, 3);
  R(0, 0) = c + n[0] * n[0] * t, R(0, 1) = n[0] * n[1] * t - n[2] * s, R(0, 2) = n[0] * n[2] * t + n[1] * s;
  R(1, 0) = n[1] * n[0] * t + n[2] * s, R(1, 1) = c + n[1] * n[1] * t, R(1, 2) = n[1] * n[2] * t - n[0] * s;
  R(2, 0) = n[2] * n[0] * t - n[1] * s, R(2, 1) = n[2] * n[1] * t + n[0] * s, R(2, 2) = c + n[2] * n[2] * t;
  return R;
}
Rectangular scalar(double v) {
  Rectangular R(1, 1);
  R(0, 0) = v;
  return R;
}
double dist(const std::vector<double>& a, const std::vector<double>& b) {
  double s = 0;
  for (std::size_t i = 0; i < a.size(); i++) s += (a[i] - b[i]) * (a[i] - b[i]);
  return std::sqrt(s);
}

}  // namespace

int main() {
  calx::verification::Suite s;

  // Constant sheaf: two components (a square with a diagonal: two cycles; a triangle: one cycle), and a pendant.
  const std::vector<std::pair<std::size_t, std::size_t>> E{{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}, {4, 5}, {5, 6}, {6, 4}, {6, 7}};
  {
    const auto F = constant_sheaf(8, E);
    const auto L = F.laplacian();
    calx::linalg::Matrix G(8);
    for (auto [u, v] : E) G(u, u) += 1, G(v, v) += 1, G(u, v) -= 1, G(v, u) -= 1;
    double m = 0;
    for (std::size_t i = 0; i < 8; i++)
      for (std::size_t j = 0; j < 8; j++) m = std::max(m, std::fabs(L(i, j) - G(i, j)));
    s.check("constant sheaf: L = D − A", m, 0.0);
    s.require("constant sheaf: dim H⁰ = 2 components, dim H¹ = E − V + C = 3", F.h0() == 2 && F.h1() == 3);
    const auto F3 = constant_sheaf(8, E, 3);
    s.require("constant sheaf ℝ³: dim H⁰ = 6, dim H¹ = 9", F3.h0() == 6 && F3.h1() == 9);
  }
  // Line sheaves on a 5-cycle.
  {
    CellularSheaf odd(std::vector<std::size_t>(5, 1)), even(std::vector<std::size_t>(5, 1));
    for (std::size_t i = 0; i < 5; i++) {
      odd.add_edge(i, (i + 1) % 5, scalar(i == 0 ? -1.0 : 1.0), scalar(1.0));
      even.add_edge(i, (i + 1) % 5, scalar(i < 2 ? -1.0 : 1.0), scalar(1.0));
    }
    s.require("line sheaf with odd monodromy on a cycle: H⁰ = H¹ = 0", odd.h0() == 0 && odd.h1() == 0);
    s.require("line sheaf with even monodromy: H⁰ = H¹ = 1 (gauge-equivalent to constant)", even.h0() == 1 && even.h1() == 1);
  }
  // Euler characteristic of random sheaves; energy identity.
  {
    calx::random::Stream rng(2026, 12, 10, 1);
    bool euler = true;
    double energy_err = 0;
    for (int trial = 0; trial < 20; trial++) {
      const std::size_t V = 3 + rng.below(4);
      std::vector<std::size_t> dims(V);
      for (auto& d : dims) d = 1 + rng.below(3);
      CellularSheaf F(dims);
      const std::size_t ne = V + rng.below(5);
      for (std::size_t k = 0; k < ne; k++) {
        const std::size_t u = rng.below(V), v = (u + 1 + rng.below(V - 1)) % V;
        const std::size_t de = 1 + rng.below(3);
        Rectangular A(de, dims[u]), B(de, dims[v]);
        for (auto& x : A.a) x = rng.below(3) == 0 ? 0.0 : rng.normal();
        for (auto& x : B.a) x = rng.below(3) == 0 ? 0.0 : rng.normal();
        F.add_edge(u, v, A, B, 0.5 + rng.uniform());
      }
      const long chi = static_cast<long>(F.h0()) - static_cast<long>(F.h1());
      euler = euler && chi == static_cast<long>(F.c0()) - static_cast<long>(F.c1());
      if (trial == 0) {
        std::vector<double> x(F.c0());
        for (auto& v : x) v = rng.normal();
        const auto L = F.laplacian();
        double q = 0;
        for (std::size_t i = 0; i < F.c0(); i++)
          for (std::size_t j = 0; j < F.c0(); j++) q += x[i] * L(i, j) * x[j];
        energy_err = calx::verification::relative(q, F.energy(x));
      }
    }
    s.require("random sheaves: dim H⁰ − dim H¹ = dim C⁰ − dim C¹ (20 sheaves)", euler);
    s.check("energy identity xᵀLx = Σ w‖F_v x_v − F_u x_u‖² (relative)", energy_err, 1e-12);
  }
  // Plane connection sheaf on cycles.
  {
    double worst = 0;
    bool kernel = true;
    for (std::size_t m : {4u, 7u})
      for (double th : {0.3, 2.0, 3.141592653589793}) {
        std::vector<Transport> T;
        for (std::size_t i = 0; i < m; i++) T.push_back({i, (i + 1) % m, rot2(i == 0 ? th : 0.0)});
        const auto F = connection_sheaf(m, 2, T);
        const auto sp = F.spectrum();
        worst = std::max(worst, std::fabs(sp.frustration() - (2 - 2 * std::cos(th / m))));
        kernel = kernel && sp.kernel == 0;
      }
    s.check("plane connection on an m-cycle: λ_min = 2 − 2cos(θ/m)", worst, 1e-12);
    std::vector<Transport> T0;
    for (std::size_t i = 0; i < 5; i++) T0.push_back({i, (i + 1) % 5, rot2(0.0)});
    s.require("plane connection: H⁰ = 0 for θ ≠ 0, H⁰ = 2 for θ = 0", kernel && connection_sheaf(5, 2, T0).h0() == 2);
  }
  // SO(3) connection sheaf on a 5-cycle: the axis survives.
  {
    calx::random::Stream rng(2026, 12, 10, 2);
    bool one = true;
    double axis_err = 0;
    for (int trial = 0; trial < 5; trial++) {
      std::vector<Transport> T;
      Rectangular hol = identity_map(3);
      for (std::size_t i = 0; i < 5; i++) {
        std::array<double, 3> n{rng.normal(), rng.normal(), rng.normal()};
        const double r = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (auto& c : n) c /= r;
        const auto R = rot3(n, 0.2 + 2.5 * rng.uniform());
        T.push_back({i, (i + 1) % 5, R});
        hol = R * hol;  // x_{i+1} = R_i x_i: the holonomy at vertex 0 is R_4 ⋯ R_0
      }
      const auto F = connection_sheaf(5, 3, T);
      const auto sec = F.global_sections();
      one = one && sec.size() == 1;
      if (sec.size() == 1) {
        // axis of hol: the fixed vector, from its antisymmetric part
        std::array<double, 3> a{hol(2, 1) - hol(1, 2), hol(0, 2) - hol(2, 0), hol(1, 0) - hol(0, 1)};
        const double na = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        std::array<double, 3> x{sec[0][0], sec[0][1], sec[0][2]};
        const double nx = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
        const double c = std::fabs((a[0] * x[0] + a[1] * x[1] + a[2] * x[2]) / (na * nx));
        axis_err = std::max(axis_err, 1 - c);
      }
    }
    s.require("SO(3) connection on a cycle: dim H⁰ = 1 for any holonomy (five random)", one);
    s.check("SO(3) connection: the section at the base is the holonomy's axis (1 − |cos|)", axis_err, 1e-10);
  }
  // Harmonic extension.
  {
    const std::size_t m = 6;
    std::vector<std::pair<std::size_t, std::size_t>> P;
    for (std::size_t i = 0; i + 1 < m; i++) P.push_back({i, i + 1});
    const auto F = constant_sheaf(m, P);
    const auto ext = F.harmonic_extension({0, m - 1}, {0.0, 1.0});
    double e = 0;
    for (std::size_t i = 0; i < m; i++) e = std::max(e, std::fabs(ext.x[i] - static_cast<double>(i) / (m - 1)));
    s.check("harmonic extension on a path: linear interpolation", e, 1e-12);
    s.check("harmonic extension on a path: energy 1/(m − 1)", ext.energy - 1.0 / (m - 1), 1e-12);
    std::vector<Transport> T;
    const double th = 2.0;
    for (std::size_t i = 0; i < 5; i++) T.push_back({i, (i + 1) % 5, rot2(i == 0 ? th : 0.0)});
    const auto C = connection_sheaf(5, 2, T);
    const auto ce = C.harmonic_extension({0}, {1.0, 0.0});
    double norm2 = 0;
    for (double v : ce.x) norm2 += v * v;
    s.require("frustrated cycle: residual disagreement with one vertex held is positive and at least λ_min ‖x‖²",
              ce.energy > 1e-3 && ce.energy >= C.spectrum().frustration() * norm2 - 1e-12);
  }
  // Diffusion.
  {
    calx::random::Stream rng(2026, 12, 10, 3);
    std::vector<Transport> T;
    for (std::size_t i = 0; i < 6; i++) T.push_back({i, (i + 1) % 6, rot3({0, 0, 1}, i == 0 ? 1.0 : 0.0)});
    T.push_back({0, 3, rot3({0, 0, 1}, 0.5)});
    const auto F = connection_sheaf(6, 3, T);
    std::vector<double> x0(F.c0());
    for (auto& v : x0) v = rng.normal();
    const auto P = F.project_to_sections(x0);
    const double lam = F.spectrum().least_positive(), d0 = dist(x0, P);
    bool bound = true;
    for (double t : {0.5, 2.0}) bound = bound && dist(F.diffuse(x0, t), P) <= std::exp(-lam * t) * d0 * (1 + 1e-12);
    s.require("diffusion: ‖x(t) − Πx(0)‖ ≤ e^{−λ₊t}‖x(0) − Πx(0)‖", bound);
    s.check("diffusion tends to the projection onto H⁰ (t = 40/λ₊)", dist(F.diffuse(x0, 40 / lam), P), 1e-8);
  }
  return s.done();
}

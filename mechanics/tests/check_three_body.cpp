// Checks of physis/mechanics/restricted_three_body.hpp: the libration points of the Earth and the Moon and of the Sun and the
// Earth; Routh's ratio; Jacobi's constant kept; Howell's halo orbit of μ = 0.04 (1984, Table I); the families of Earth–Moon
// L₁ and L₂ with the near-rectilinear orbit resonant 9:2 with the Moon; closed, symplectic, stable where the literature says; a
// distant retrograde orbit; manifolds that leave and approach their orbit at its own rate, on its Jacobi constant; Hill's,
// the elliptic and the bicircular problems against the circular one.

#include <calx/verification/check.hpp>
#include <physis/mechanics/restricted_three_body.hpp>

#include <algorithm>

using namespace physis::mechanics;
namespace dy = physis::dynamics;
using calx::verification::relative;

int main() {
  calx::verification::Suite s;
  const double em = 0.0121505856;
  {
    s.check("Earth–Moon L₁ at 0.836915", libration_point(em, 1).at[0] - 0.836915, 1e-6);
    s.check("Earth–Moon L₂ at 1.155682", libration_point(em, 2).at[0] - 1.155682, 1e-6);
    s.check("Earth–Moon L₃ at −1.005063", libration_point(em, 3).at[0] + 1.005063, 1e-6);
    const double se = 3.0034806e-6, au = 149597870.7;
    s.check("Sun–Earth L₂, 1.5015 million km beyond", (libration_point(se, 2).at[0] - 1 + se) * au / 1e6 - 1.5015, 1e-3, "million km");
    double worst = 0;
    for (double mu : {1e-9, 1e-6, em, 0.2, 0.5})
      for (int i = 1; i <= 5; i++) {
        const auto L = libration_point(mu, i);
        const auto f = RestrictedThreeBody{mu}(0, RotatingState{L.at[0], L.at[1], 0, 0, 0, 0});
        worst = std::max({worst, std::fabs(f[3]), std::fabs(f[4])});
      }
    s.check("every libration point is an equilibrium", worst, 1e-10);
    s.require("Routh: triangular points stable below μ = 0.0385209", triangular_points_stable(0.03852) && !triangular_points_stable(0.03853));
  }
  {
    const RotatingState a{0.8, 0.1, 0.05, 0.1, 0.3, 0.1};
    const auto e = dy::flow<6>(RestrictedThreeBody{em}, 0, a, 20);
    s.check("Jacobi's constant kept over 20", jacobi_constant(e.x, em) - jacobi_constant(a, em), 1e-9);
  }
  {
    Held h;
    h.kind = Held::z;
    h.value = 0.04;
    const auto q = correct_symmetric(RestrictedThreeBody{0.04}, 0.04, {0.7233, 0.04, 0.198}, h);
    s.require("Howell's halo orbit, μ = 0.04: found", q.has_value());
    if (q) {
      s.check("  x₀ = 0.723268", q->start[0] - 0.723268, 1e-6);
      s.check("  ẏ₀ = 0.198019", q->start[4] - 0.198019, 1e-6);
      s.check("  half period 1.300177", q->period / 2 - 1.300177, 1e-6);
      s.check("  C = 3.329168", q->jacobi - 3.329168, 1e-6);
      s.check("  ν₁ = 1181.69", relative(q->index[0].real(), 1181.69), 1e-4);
      s.check("  ν₂ = 0.980853, as SciPy's DOP853 and differences give", q->index[1].real() - 0.980853, 1e-5);
    }
  }
  const auto L2 = halo_family(em, 2, true, 400, 0.008, [](const PeriodicOrbit& q) { return q.period < 1.45; });
  {
    s.check("the L₂ halo family leaves the Lyapunov family at T = 3.4155", L2.branch.period - 3.4155, 1e-3);
    s.require("it is followed to the near-rectilinear orbits", L2.orbits.back().period < 1.45, std::to_string(L2.orbits.size()) + " orbits");
    double close = 0, symplectic = 0;
    for (std::size_t k = 0; k < L2.orbits.size(); k += 10) {
      const auto& q = L2.orbits[k];
      const auto e = dy::flow<6>(RestrictedThreeBody{em}, 0, q.start, q.period, {1e-13, 1e-13});
      for (int i = 0; i < 6; i++) close = std::max(close, std::fabs(e.x[i] - q.start[i]) / std::max(1.0, std::abs(q.index[0])));
      double det = calx::linalg::determinant(dy::dense<6>(q.monodromy));
      symplectic = std::max(symplectic, std::fabs(det - 1));
    }
    s.check("its orbits close (over their growth in a turn; worst at the fast passages by the Moon)", close, 3e-8);
    s.check("  det M = 1", symplectic, 1e-5);
    // The Moon's synodic month over 9/2 is 6.5624 d; the published orbit has T = 1.5111 (its unit of time 375,190 s or so).
    Held h;
    h.kind = Held::period;
    h.value = 1.5111;
    const auto n = family_member(em, L2.orbits, h);
    s.require("the 9:2 near-rectilinear halo orbit: found", n.has_value());
    if (n) {
      const auto a = dy::flow<6>(RestrictedThreeBody{em}, 0, n->start, n->period / 2).x;
      s.check("  its apolune at x = 1.0220, z = −0.1821, ẏ = −0.1033", std::hypot(a[0] - 1.0220, a[2] + 0.1821, a[4] + 0.1033), 1.5e-4);
      s.require("  nearly stable: |ν| < 1.5", std::abs(n->index[0]) < 1.5, std::to_string(n->index[0].real()) + ", " + std::to_string(n->index[1].real()));
      double near = 1, far = 0;
      std::vector<double> t;
      for (int k = 0; k <= 2000; k++) t.push_back(n->period * k / 2000);
      dy::flow_through<6>(RestrictedThreeBody{em}, 0, n->start, t, [&](std::size_t, double, const RotatingState& x) { const double r = std::hypot(x[0] - 1 + em, x[1], x[2]); near = std::min(near, r); far = std::max(far, r); });
      s.check("  its perilune near 3,250 km", near * 384400 - 3250, 120, "km");
      s.check("  its apolune near 71,000 km", far * 384400 - 71000, 1000, "km");
    }
  }
  {
    const auto planar = lyapunov_family(em, 1, 6);
    s.require("Lyapunov orbits about L₁", planar.size() == 6);
    const auto m = collinear_modes(em, 1);
    s.check("the smallest has the linear period", relative(planar[0].period, 2 * std::numbers::pi / m.planar), 1e-4);
    s.check("  and the linear rate of escape", relative(std::acosh(planar[0].index[0].real()) / planar[0].period, m.escape), 1e-3);
    const auto& q = planar[5];
    const double lambda = q.index[0].real() + std::sqrt(q.index[0].real() * q.index[0].real() - 1);
    for (bool stable : {false, true}) {
      const auto w = manifold(em, q, stable, 8, 1e-7);
      double worst = 0, constant = 0;
      for (const auto& a : w) {
        const double T = (stable ? -1 : 1) * q.period;
        const auto e = dy::flow<6>(RestrictedThreeBody{em}, 0, a.state, T, {1e-13, 1e-13}), b = dy::flow<6>(RestrictedThreeBody{em}, 0, a.point, T, {1e-13, 1e-13});
        const double grown = std::hypot(e.x[0] - b.x[0], e.x[1] - b.x[1], e.x[2] - b.x[2]) / 1e-7;
        worst = std::max(worst, std::fabs(grown / lambda - 1));
        constant = std::max(constant, std::fabs(jacobi_constant(a.state, em) - q.jacobi));
      }
      s.check(std::string(stable ? "the stable manifold, backwards," : "the unstable manifold") + " leaves at the orbit's own rate in a turn", worst, 5e-3);
      s.check("  on its Jacobi constant, to the second order", constant, 1e-11);
    }
  }
  {
    // A distant retrograde orbit 70,000 km from the Moon.
    const double d = 70000.0 / 384400;
    Held h;
    h.kind = Held::x;
    h.value = 1 - em - d;
    const auto q = correct_symmetric(RestrictedThreeBody{em}, em, {1 - em - d, 0, 0.52}, h);
    s.require("a distant retrograde orbit about the Moon: found and stable", q && q->stable(), q ? std::to_string(q->period * 4.348) + " d" : "");
  }
  {
    // Hill's problem is the limit: near the second primary, lengths in μ^{1/3}.
    const double mu = 1e-9, c = std::cbrt(mu);
    const RotatingState h{0.4, 0.2, 0.1, -0.3, 0.9, 0.2};
    RotatingState a;
    for (int i = 0; i < 6; i++) a[i] = c * h[i];
    a[0] += 1 - mu;
    const auto e = dy::flow<6>(RestrictedThreeBody{mu}, 0, a, 2), f = dy::flow<6>(HillProblem{}, 0, h, 2);
    s.check("Hill's problem is the limit of small μ", std::hypot((e.x[0] - 1 + mu) / c - f.x[0], e.x[1] / c - f.x[1], e.x[2] / c - f.x[2]), 5e-3);
    const RotatingState x{0.8, 0.1, 0.05, 0.1, 0.3, 0.1};
    const auto A = RestrictedThreeBody{em}(0, x), B = EllipticRestricted{em, 0}(0.3, x), C = BicircularProblem{em, 0, 388.8, -0.925}(0.3, x);
    double m = 0;
    for (int i = 0; i < 6; i++) m = std::max({m, std::fabs(A[i] - B[i]), std::fabs(A[i] - C[i])});
    s.check("the elliptic problem at e = 0 and the bicircular without its fourth body", m, 1e-15);
    // In the elliptic problem the equilateral triangle still stands, in pulsating coordinates.
    const auto E = EllipticRestricted{em, 0.3}(1.2, RotatingState{0.5 - em, std::sqrt(0.75), 0, 0, 0, 0});
    s.check("Lagrange's triangle in the elliptic problem", std::hypot(E[3], E[4], E[5]), 1e-15);
  }
  return s.done();
}

// Checks of mass–spring lattices (lattices.hpp).
//
// - Bands: the monatomic and diatomic chains' bands from the dynamical matrix equal their closed forms at eight θ
//   (1e−12 relative), and the diatomic gap at θ = π runs from √(2k/m_max) to √(2k/m_min) (1e−12).
// - The two-spring chain: its bands equal the closed form (1e−12); the winding of D₁₀ is 1 for k2 > k1 and 0 for
//   k1 > k2 (exact); a chain of 20 cells on walls has two modes at √((k1 + k2)/m) (relative 5e−8, the splitting of
//   order (k1/k2)²⁰ ≈ 1e−8), the left one falling by −k1/k2 per cell on its first sublattice (1e−6 over the first
//   eight cells), and the chain with k1 > k2 has no mode within the gap.
// - The resonant chain: no band frequency, sampled at 200 θ, lies in the band of negative effective mass, and the
//   upper band starts at ω₀√(1 + mr/m0) at θ = 0 (1e−12 relative).
// - The honeycomb: equal masses touch at K at √(3k/m) (1e−12); unequal masses split there into √(3k/mA) and
//   √(3k/mB) (1e−12); the lower band's Berry flux over the whole zone is 0 (an integer, to 1e−9), and over the half
//   about K it is within 0.05 of −1/2 and of the opposite sign about K′ (masses 1 and 1.05: the massive Dirac limit).
// - Forced response: a single mass on a spring with damping equals 1/(k − mω² + iωc) (1e−12); a diatomic chain of
//   60 cells driven at one end in its gap falls by e^{−κ} per cell (relative 1e−6 in the middle).
// - Bistable chains: an overdamped front on a fine chain (k/β = 50) moves at Nagumo's speed (relative 2e−2, the
//   discreteness error); on a coarse chain (k/β = 0.05) at α = 0.45 it is pinned (it moves less than 0.01 site);
//   the kink speed with mass tends to Nagumo's as m → 0 (exact) and stays below the speed of sound.

#include <physis/dynamics/flows.hpp>
#include <physis/mechanics/lattices.hpp>

#include <calx/verification/check.hpp>

#include <cmath>
#include <numbers>

using namespace physis::mechanics;

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi;

  {
    double e1 = 0, e2 = 0;
    for (int i = 0; i < 8; i++) {
      const double th = -pi + 2 * pi * (i + 0.5) / 8;
      e1 = std::max(e1, std::fabs(frequencies(monatomic_chain(3.0, 2.0), th)[0] / monatomic_frequency(3.0, 2.0, th) - 1));
      const auto f = frequencies(diatomic_chain(3.0, 1.0, 2.5), th);
      const auto c = diatomic_frequencies(3.0, 1.0, 2.5, th);
      e2 = std::max({e2, std::fabs(f[0] / c.first - 1), std::fabs(f[1] / c.second - 1)});
    }
    s.check("bands: monatomic chain = 2√(k/m)|sin θ/2| (relative)", e1, 1e-12);
    s.check("bands: diatomic chain = closed form (relative)", e2, 1e-12);
    const auto f = frequencies(diatomic_chain(3.0, 1.0, 2.5), pi);
    const auto g = diatomic_gap(3.0, 1.0, 2.5);
    s.check("bands: diatomic gap edges √(2k/m_max), √(2k/m_min) at θ = π", std::max(std::fabs(f[0] - g.first), std::fabs(f[1] - g.second)), 1e-12);
  }
  {
    double e = 0;
    for (int i = 0; i < 8; i++) {
      const double th = -pi + 2 * pi * (i + 0.5) / 8;
      const auto f = frequencies(ssh_chain(1.0, 2.0, 1.5), th);
      const auto c = ssh_frequencies(1.0, 2.0, 1.5, th);
      e = std::max({e, std::fabs(f[0] / c.first - 1), std::fabs(f[1] / c.second - 1)});
    }
    s.check("two springs: bands = closed form (relative)", e, 1e-12);
    s.require("two springs: winding 1 for k2 > k1, 0 for k1 > k2", winding_number(ssh_chain(1.0, 2.0, 1.0)) == 1 && winding_number(ssh_chain(2.0, 1.0, 1.0)) == 0);
    const double k1 = 1.0, k2 = 2.5, m = 1.3;
    const auto A = finite_chain(ssh_chain(k1, k2, m), 20, true);
    const auto M = modes(A);
    const auto edge = ssh_edge_mode(k1, k2, m);
    // The two modes nearest the middle of the gap.
    std::size_t a = 0, b = 1;
    for (std::size_t i = 0; i < M.frequencies.size(); i++) {
      if (std::fabs(M.frequencies[i] - edge.frequency) < std::fabs(M.frequencies[a] - edge.frequency)) b = a, a = i;
      else if (i != a && std::fabs(M.frequencies[i] - edge.frequency) < std::fabs(M.frequencies[b] - edge.frequency)) b = i;
    }
    s.check("two springs: two edge modes at √((k1 + k2)/m) (relative)", std::max(std::fabs(M.frequencies[a] / edge.frequency - 1), std::fabs(M.frequencies[b] / edge.frequency - 1)), 5e-8);
    // The sum and difference of the pair are the modes at either end; the left one weighs on the first cells.
    std::vector<double> left(A.size());
    for (std::size_t i = 0; i < A.size(); i++) left[i] = M.shapes(i, a) + M.shapes(i, b);
    if (std::fabs(left[0]) < std::fabs(left[A.size() - 1])) for (std::size_t i = 0; i < A.size(); i++) left[i] = M.shapes(i, a) - M.shapes(i, b);
    double err = 0;
    for (std::size_t c = 0; c < 8; c++) err = std::max(err, std::fabs(left[2 * (c + 1)] / left[2 * c] - edge.decay));
    s.check("two springs: the edge mode falls by −k1/k2 per cell", err, 1e-6);
    const auto T = modes(finite_chain(ssh_chain(k2, k1, m), 20, true));
    const double lo = std::sqrt(2 * k1 / m), hi = std::sqrt(2 * k2 / m);
    bool none = true;
    for (double w : T.frequencies) none = none && !(w > lo + 1e-9 && w < hi - 1e-9);
    s.require("two springs: no mode in the gap when k1 > k2", none);
  }
  {
    const double k = 2.0, m0 = 1.0, mr = 0.6, kr = 1.5;
    const auto band = negative_mass_band(m0, mr, kr);
    bool clear = true;
    for (int i = 0; i < 200; i++) {
      const auto f = frequencies(resonant_chain(k, m0, mr, kr), -pi + 2 * pi * (i + 0.5) / 200);
      for (double w : f) clear = clear && !(w > band.first && w < band.second);
    }
    s.require("resonant chain: no band in the negative-mass band", clear);
    s.require("resonant chain: the effective mass is negative inside the band and positive outside",
              effective_mass(m0, mr, kr, 0.5 * (band.first + band.second)) < 0 && effective_mass(m0, mr, kr, 0.99 * band.first) > 0 && effective_mass(m0, mr, kr, 1.01 * band.second) > 0);
    s.check("resonant chain: the upper band starts at ω₀√(1 + mr/m0) (relative)", frequencies(resonant_chain(k, m0, mr, kr), 0.0)[1] / band.second - 1, 1e-12);
  }
  {
    const double k = 1.7;
    const auto f = frequencies(honeycomb(k, 1.2, 1.2), valley_K1, valley_K2);
    s.check("honeycomb: equal masses touch at K at √(3k/m)", std::max(std::fabs(f[0] - std::sqrt(3 * k / 1.2)), std::fabs(f[1] - std::sqrt(3 * k / 1.2))), 1e-12);
    const auto g = frequencies(honeycomb(k, 1.0, 1.5), valley_K1, valley_K2);
    s.check("honeycomb: unequal masses split at K into √(3k/mB), √(3k/mA)", std::max(std::fabs(g[0] - std::sqrt(3 * k / 1.5)), std::fabs(g[1] - std::sqrt(3 * k / 1.0))), 1e-12);
    const auto L = honeycomb(1.0, 1.0, 1.05);
    s.check("honeycomb: the lower band's Chern number is 0", berry_flux(L, 0, 0, 2 * pi, 0, 2 * pi, 60, 60), 1e-9);
    // The half of the zone about K: θ1 − θ2 ∈ (0, 2π) is cut along the line through Γ and M; in skewed coordinates
    // (x = θ1, y = θ1 − θ2) it is the rectangle x ∈ [0, 2π), y ∈ [0, 2π) mapped back, done here by a lattice with
    // its second phase taken as θ1 − y.
    Lattice skew = L;
    for (auto& sp : skew.springs) {  // θ·n = θ1 n1 + θ2 n2 = x (n1 + n2) − y n2
      const int n1 = sp.n1 + sp.n2, n2 = -sp.n2;
      sp.n1 = n1, sp.n2 = n2;
    }
    const double vK = berry_flux(skew, 0, 0, 2 * pi, 0, pi, 120, 60), vKp = berry_flux(skew, 0, 0, 2 * pi, pi, 2 * pi, 120, 60);
    s.check("honeycomb: valley Berry flux about K within 0.05 of ±1/2", std::fabs(vK) - 0.5, 0.05);
    s.require("honeycomb: the two valleys carry opposite fluxes summing to the Chern number 0", vK * vKp < 0 && std::fabs(vK + vKp) < 1e-9);
  }
  {
    Assembly A;
    A.mass = {2.0};
    A.stiffness = {{0, 0, 5.0}};
    const double w = 1.3, c = 0.4;
    const auto u = response(A, {1.0}, w, c / 2.0, 0.0);
    const Complex exact = 1.0 / Complex(5.0 - 2.0 * w * w, w * c);
    s.check("response: one mass = 1/(k − mω² + iωc)", std::abs(u[0] - exact), 1e-12);
    const double k = 2.0, m1 = 1.0, m2 = 3.0;
    const auto g = diatomic_gap(k, m1, m2);
    const double om = 0.5 * (g.first + g.second);
    const auto C = finite_chain(diatomic_chain(k, m1, m2), 60, false);
    std::vector<double> f(C.size(), 0.0);
    f[0] = 1.0;
    const auto r = response(C, f, om);
    s.check("response: in the gap the chain falls by e^{−κ} per cell (relative)", std::abs(r[2 * 21] / r[2 * 20]) / diatomic_gap_decay(k, m1, m2, om) - 1, 1e-6);
  }
  {
    BistableChain chain{50.0, 1.0, 0.25, 1.0, 0.0};
    const std::size_t n = 400;
    std::vector<double> u(n);
    for (std::size_t i = 0; i < n; i++) u[i] = 1.0 / (1 + std::exp((static_cast<double>(i) - 100.0) / std::sqrt(2 * chain.k / chain.beta)));
    const auto f = [&](double, const std::vector<double>& x, std::vector<double>& dx) { chain.field(x, dx); };
    physis::dynamics::integrate(f, 0, 20, u, 0.005);
    const double x0 = front_position(u, n);
    physis::dynamics::integrate(f, 0, 40, u, 0.005);
    const double v = (front_position(u, n) - x0) / 40;
    s.check("bistable chain: overdamped front at Nagumo's speed (relative)", v / chain.overdamped_speed() - 1, 2e-2);
    BistableChain coarse{0.05, 1.0, 0.45, 1.0, 0.0};
    std::vector<double> w(100);
    for (std::size_t i = 0; i < 100; i++) w[i] = i < 50 ? 1.0 : 0.0;
    const auto g = [&](double, const std::vector<double>& x, std::vector<double>& dx) { coarse.field(x, dx); };
    physis::dynamics::integrate(g, 0, 20, w, 0.01);
    const double y0 = front_position(w, 100);
    physis::dynamics::integrate(g, 0, 200, w, 0.01);
    s.check("bistable chain: a coarse front at α = 0.45 is pinned (sites moved)", front_position(w, 100) - y0, 0.01);
    BistableChain light = chain;
    light.mass = 1e-12;
    s.check("bistable chain: the kink speed tends to Nagumo's as m → 0 (relative)", light.kink_speed() / chain.overdamped_speed() - 1, 1e-9);
    BistableChain heavy = chain;
    heavy.mass = 1.0, heavy.gamma = 0.01;
    s.require("bistable chain: the inertial kink stays below the speed of sound", heavy.kink_speed() < heavy.sound_speed());
  }
  return s.done();
}

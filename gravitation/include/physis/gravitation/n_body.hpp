// Several bodies under one another's Newtonian attraction (decision 0034).
//
// Masses are given as Gm. The integrals: the centre's motion, the energy and the angular momentum, all divided by G.
//
// Three ways of moving them. newtonian_field<N> is a field for calx's DOP853 (accurate, any configuration, no structure kept). wisdom_holman (Wisdom
// and Holman 1991, Astron. J. 102, 1528; in Jacobi's coordinates as Rein and Tamayo 2015, MNRAS 452, 376) splits the Hamiltonian of a planetary
// system into Kepler orbits, followed exactly, and the planets' mutual attraction, applied as kicks: symplectic and reversible, of error
// O(ε h²) in masses of order ε, so that the energy wanders within a bound instead of drifting. hermite (Makino and Aarseth 1992, PASJ 44, 141) uses the
// rate of the acceleration, of fourth order, for clusters in which any two may meet.
//
// MEGNO (Cincotta and Simó 2000, A&AS 147, 205): Y(t) = (2/t)∫ (δ̇/δ) t' dt' along the motion, δ the length of a tangent vector; its mean tends to 2 on a
// quasi-periodic motion and grows as λt/2 on a chaotic one of Lyapunov exponent λ.
//
// Checks: tests/check_n_body.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <physis/dynamics/transition.hpp>
#include <physis/mechanics/two_body.hpp>

namespace physis::gravitation {

using mechanics::cross;
using mechanics::dot;
using mechanics::norm;
using mechanics::Vec3;

struct MassPoint { double gm = 0; Vec3 r{}, v{}; };
using System = std::vector<MassPoint>;

struct Integrals { double energy = 0; Vec3 momentum{}, angular_momentum{}, centre{}; };
inline Integrals integrals(const System& s) {
  Integrals I;
  double m = 0;
  for (std::size_t i = 0; i < s.size(); i++) {
    const auto& b = s[i];
    const Vec3 L = cross(b.r, b.v);
    m += b.gm;
    for (std::size_t k = 0; k < 3; k++) I.momentum[k] += b.gm * b.v[k], I.angular_momentum[k] += b.gm * L[k], I.centre[k] += b.gm * b.r[k];
    I.energy += 0.5 * b.gm * dot(b.v, b.v);
    for (std::size_t j = 0; j < i; j++) {
      const Vec3 d{b.r[0] - s[j].r[0], b.r[1] - s[j].r[1], b.r[2] - s[j].r[2]};
      I.energy -= b.gm * s[j].gm / norm(d);
    }
  }
  if (m > 0) for (auto& c : I.centre) c /= m;
  return I;
}
inline void to_centre_of_mass(System& s) {
  const auto I = integrals(s);
  double m = 0;
  for (const auto& b : s) m += b.gm;
  for (auto& b : s)
    for (std::size_t k = 0; k < 3; k++) b.r[k] -= I.centre[k], b.v[k] -= I.momentum[k] / m;
}
inline std::vector<Vec3> accelerations(const System& s) {
  std::vector<Vec3> a(s.size(), Vec3{0, 0, 0});
  for (std::size_t i = 0; i < s.size(); i++)
    for (std::size_t j = 0; j < i; j++) {
      const Vec3 d{s[j].r[0] - s[i].r[0], s[j].r[1] - s[i].r[1], s[j].r[2] - s[i].r[2]};
      const double r2 = dot(d, d), w = 1 / (r2 * std::sqrt(r2));
      for (std::size_t k = 0; k < 3; k++) a[i][k] += s[j].gm * w * d[k], a[j][k] -= s[i].gm * w * d[k];
    }
  return a;
}

// ---- as a field ------------------------------------------------------------------------------------------------

template <std::size_t N>
struct NewtonianField {
  std::array<double, N> gm;
  template <class T>
  std::array<T, 6 * N> operator()(double, const std::array<T, 6 * N>& x) const {
    using std::sqrt;
    std::array<T, 6 * N> d;
    for (std::size_t k = 0; k < 3 * N; k++) d[k] = x[k + 3 * N], d[k + 3 * N] = 0.0 * x[k];
    for (std::size_t i = 0; i < N; i++)
      for (std::size_t j = 0; j < i; j++) {
        const T u = x[3 * j] - x[3 * i], v = x[3 * j + 1] - x[3 * i + 1], w = x[3 * j + 2] - x[3 * i + 2], r2 = u * u + v * v + w * w, q = 1.0 / (r2 * sqrt(r2));
        const std::array<T, 3> e{q * u, q * v, q * w};
        for (std::size_t k = 0; k < 3; k++) {
          d[3 * (N + i) + k] = d[3 * (N + i) + k] + gm[j] * e[k];
          d[3 * (N + j) + k] = d[3 * (N + j) + k] - gm[i] * e[k];
        }
      }
    return d;
  }
};
template <std::size_t N>
inline std::array<double, 6 * N> pack(const System& s) {
  if (s.size() != N) throw std::invalid_argument("physis::gravitation::pack: N bodies");
  std::array<double, 6 * N> x;
  for (std::size_t i = 0; i < N; i++)
    for (std::size_t k = 0; k < 3; k++) x[3 * i + k] = s[i].r[k], x[3 * (N + i) + k] = s[i].v[k];
  return x;
}
template <std::size_t N>
inline System unpack(const std::array<double, 6 * N>& x, const std::array<double, N>& gm) {
  System s(N);
  for (std::size_t i = 0; i < N; i++) {
    s[i].gm = gm[i];
    for (std::size_t k = 0; k < 3; k++) s[i].r[k] = x[3 * i + k], s[i].v[k] = x[3 * (N + i) + k];
  }
  return s;
}
template <std::size_t N>
inline std::array<double, N> constants(const System& s) {
  std::array<double, N> g;
  for (std::size_t i = 0; i < N; i++) g[i] = s.at(i).gm;
  return g;
}
template <std::size_t N>
inline System move(const System& s, double t, const dynamics::FlowOptions& o = {}) {
  const auto g = constants<N>(s);
  return unpack<N>(dynamics::flow<6 * N>(NewtonianField<N>{g}, 0, pack<N>(s), t, o).x, g);
}

// ---- Wisdom and Holman's map ------------------------------------------------------------------------------------

// The bodies in order outward, the star first; `steps` steps of h (negative h goes back). observe(step, system) after every `every` steps.
template <class Observe>
inline System wisdom_holman(System s, double h, std::size_t steps, std::size_t every, Observe&& observe) {
  const std::size_t n = s.size();
  if (n < 2) throw std::invalid_argument("physis::gravitation::wisdom_holman: a star and a planet at least");
  std::vector<double> eta(n);
  eta[0] = s[0].gm;
  for (std::size_t i = 1; i < n; i++) eta[i] = eta[i - 1] + s[i].gm;
  // q'_i = q_i − (centre of the bodies within), and the centre of all in place 0.
  auto inward = [&](auto get, std::vector<Vec3>& J) {
    Vec3 c{0, 0, 0};
    for (std::size_t i = 0; i < n; i++) {
      const Vec3 q = get(i);
      for (std::size_t k = 0; k < 3; k++) {
        J[i][k] = i ? q[k] - c[k] : 0;
        c[k] = i ? (eta[i - 1] * c[k] + s[i].gm * q[k]) / eta[i] : q[k];
      }
    }
    J[0] = c;
  };
  auto outward = [&](const std::vector<Vec3>& J, auto set) {
    Vec3 c = J[0];
    for (std::size_t i = n - 1; i >= 1; i--) {
      Vec3 q;
      for (std::size_t k = 0; k < 3; k++) {
        c[k] -= s[i].gm / eta[i] * J[i][k];  // the centre of those within
        q[k] = c[k] + J[i][k];
      }
      set(i, q);
    }
    set(std::size_t{0}, c);
  };
  std::vector<Vec3> r(n), v(n), a(n);
  inward([&](std::size_t i) { return s[i].r; }, r);
  inward([&](std::size_t i) { return s[i].v; }, v);
  auto drift = [&](double t) {
    for (std::size_t k = 0; k < 3; k++) r[0][k] += t * v[0][k];
    for (std::size_t i = 1; i < n; i++) {
      const auto x = mechanics::propagate(r[i], v[i], t, eta[i]);
      r[i] = x[0];
      v[i] = x[1];
    }
  };
  auto kick = [&](double t) {
    outward(r, [&](std::size_t i, const Vec3& q) { s[i].r = q; });
    const auto g = accelerations(s);
    inward([&](std::size_t i) { return g[i]; }, a);
    for (std::size_t i = 1; i < n; i++) {
      const double w = eta[i] / std::pow(dot(r[i], r[i]), 1.5);
      for (std::size_t k = 0; k < 3; k++) v[i][k] += t * (a[i][k] + w * r[i][k]);
    }
  };
  auto out = [&] {
    outward(r, [&](std::size_t i, const Vec3& q) { s[i].r = q; });
    outward(v, [&](std::size_t i, const Vec3& q) { s[i].v = q; });
  };
  bool halved = false;  // whether half a drift has been taken ahead
  for (std::size_t k = 1; k <= steps; k++) {
    drift(halved ? h : h / 2);
    kick(h);
    halved = true;
    if ((every && k % every == 0) || k == steps) {
      drift(h / 2);
      halved = false;
      out();
      if (every && k % every == 0) observe(k, static_cast<const System&>(s));
    }
  }
  return s;
}
inline System wisdom_holman(const System& s, double h, std::size_t steps) {
  return wisdom_holman(s, h, steps, 0, [](std::size_t, const System&) {});
}

// ---- Hermite's scheme --------------------------------------------------------------------------------------------

struct HermiteResult { System system; std::size_t steps = 0; };
// One step for all, after Aarseth's criterion with accuracy η; error ∝ η².
inline HermiteResult hermite(System s, double t, double eta = 0.01) {
  const std::size_t n = s.size();
  auto forces = [&](const System& q, std::vector<Vec3>& a, std::vector<Vec3>& j) {
    a.assign(n, Vec3{0, 0, 0});
    j.assign(n, Vec3{0, 0, 0});
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t l = 0; l < i; l++) {
        Vec3 d, u;
        for (std::size_t k = 0; k < 3; k++) d[k] = q[l].r[k] - q[i].r[k], u[k] = q[l].v[k] - q[i].v[k];
        const double r2 = dot(d, d), w = 1 / (r2 * std::sqrt(r2)), p = 3 * dot(d, u) / r2;
        for (std::size_t k = 0; k < 3; k++) {
          const double e = w * d[k], f = w * (u[k] - p * d[k]);
          a[i][k] += q[l].gm * e, a[l][k] -= q[i].gm * e, j[i][k] += q[l].gm * f, j[l][k] -= q[i].gm * f;
        }
      }
  };
  std::vector<Vec3> a, j, a1, j1, s2(n), s3(n);
  forces(s, a, j);
  double h = INFINITY, at = 0;
  for (std::size_t i = 0; i < n; i++) h = std::min(h, eta * norm(a[i]) / (norm(j[i]) + 1e-300));
  HermiteResult out;
  while (at < t) {
    h = std::min(h, t - at);
    System p = s;
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t k = 0; k < 3; k++) {
        p[i].r[k] += h * (s[i].v[k] + h / 2 * (a[i][k] + h / 3 * j[i][k]));
        p[i].v[k] += h * (a[i][k] + h / 2 * j[i][k]);
      }
    for (int pass = 0; pass < 2; pass++) {
      forces(p, a1, j1);
      for (std::size_t i = 0; i < n; i++)
        for (std::size_t k = 0; k < 3; k++) {
          p[i].v[k] = s[i].v[k] + h / 2 * (a[i][k] + a1[i][k]) + h * h / 12 * (j[i][k] - j1[i][k]);
          p[i].r[k] = s[i].r[k] + h / 2 * (s[i].v[k] + p[i].v[k]) + h * h / 12 * (a[i][k] - a1[i][k]);
        }
    }
    double next = INFINITY;
    for (std::size_t i = 0; i < n; i++) {
      for (std::size_t k = 0; k < 3; k++) {
        s3[i][k] = (12 * (a[i][k] - a1[i][k]) + 6 * h * (j[i][k] + j1[i][k])) / (h * h * h);
        s2[i][k] = (-6 * (a[i][k] - a1[i][k]) - h * (4 * j[i][k] + 2 * j1[i][k])) / (h * h) + h * s3[i][k];
      }
      const double A = norm(a1[i]), J = norm(j1[i]), B = norm(s2[i]), C = norm(s3[i]);
      next = std::min(next, std::sqrt(eta * (A * B + J * J) / (J * C + B * B + 1e-300)));
    }
    at += h;
    s = p;
    a = a1;
    j = j1;
    h = std::min(next, 1.5 * h);
    out.steps++;
  }
  out.system = s;
  return out;
}

// ---- order and chaos ------------------------------------------------------------------------------------------------

struct Megno { double mean = 0, lyapunov = 0; };
template <std::size_t N>
inline Megno megno(const System& s, double t, const dynamics::FlowOptions& o = {1e-12, 1e-12}) {
  constexpr std::size_t n = 6 * N;
  const auto g = constants<N>(s);
  const NewtonianField<N> field{g};
  std::array<double, 2 * n + 2> x{};
  const auto p = pack<N>(s);
  for (std::size_t k = 0; k < n; k++) x[k] = p[k], x[n + k] = std::cos(1.7 * static_cast<double>(k) + 0.3);  // no direction preferred
  double size = 0;
  for (std::size_t k = 0; k < n; k++) size += x[n + k] * x[n + k];
  for (std::size_t k = 0; k < n; k++) x[n + k] /= std::sqrt(size);
  auto f = [&](double at, const std::array<double, 2 * n + 2>& y) {
    std::array<double, n> q;
    std::array<double, 2 * n + 2> d{};
    for (std::size_t k = 0; k < n; k++) q[k] = y[k];
    const auto u = field(at, q);
    for (std::size_t k = 0; k < n; k++) d[k] = u[k];
    for (std::size_t k = 0; k < 3 * N; k++) d[n + k] = y[n + 3 * N + k];
    for (std::size_t i = 0; i < N; i++)
      for (std::size_t j = 0; j < i; j++) {
        Vec3 e, w;
        for (std::size_t k = 0; k < 3; k++) e[k] = q[3 * j + k] - q[3 * i + k], w[k] = y[n + 3 * j + k] - y[n + 3 * i + k];
        const double r2 = dot(e, e), c = 1 / (r2 * std::sqrt(r2)), b = 3 * dot(e, w) / r2;
        for (std::size_t k = 0; k < 3; k++) {
          const double z = c * (w[k] - b * e[k]);
          d[n + 3 * (N + i) + k] += g[j] * z;
          d[n + 3 * (N + j) + k] -= g[i] * z;
        }
      }
    double a = 0, b = 0;
    for (std::size_t k = 0; k < n; k++) a += y[n + k] * d[n + k], b += y[n + k] * y[n + k];
    d[2 * n] = 2 * a / b * at;                  // Y t
    d[2 * n + 1] = at > 0 ? y[2 * n] / at : 0;  // ⟨Y⟩ t
    return d;
  };
  // The tangent vector's length is brought back to 1 now and then.
  double grown = 0, at = 0;
  const int parts = 256;
  for (int k = 1; k <= parts; k++) {
    x = dynamics::flow<2 * n + 2>(f, at, x, t * k / parts, o).x;
    at = t * k / parts;
    double l = 0;
    for (std::size_t i = 0; i < n; i++) l += x[n + i] * x[n + i];
    l = std::sqrt(l);
    grown += std::log(l);
    for (std::size_t i = 0; i < n; i++) x[n + i] /= l;
  }
  return {x[2 * n + 1] / t, grown / t};
}

// Three equal masses that chase one another along a figure of eight (Moore 1993; Chenciner and Montgomery 2000, Ann. Math. 152, 881; the numbers Simó's):
// Gm = 1 each, period 6.32591398.
inline System figure_eight() {
  const Vec3 r{0.97000436, -0.24308753, 0}, v{-0.93240737, -0.86473146, 0};
  return {{1, r, {-v[0] / 2, -v[1] / 2, 0}}, {1, {-r[0], -r[1], 0}, {-v[0] / 2, -v[1] / 2, 0}}, {1, {0, 0, 0}, v}};
}
inline double hill_stability_separation(double gm1, double gm2, double star) {  // Gladman 1993: on circular coplanar orbits, in units of their mean distance
  return 2 * std::sqrt(3.0) * std::cbrt((gm1 + gm2) / (3 * star));
}

}  // namespace physis::gravitation

#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace physis::continuum::sheet {

// Depth (m), depth-integrated Cartesian velocities (m^2/s) and passive mass per area (kg/m^2).
struct State {
  double h = 0, qx = 0, qy = 0, tracer = 0;
};

struct Bed {
  double elevation = 0, manning = 0; // m, s/m^(1/3)
  bool active = true;
};

struct Parameters {
  double gravity = 9.81, courant = 0.85, film = 1e-10;
};

namespace detail {
inline bool valid(const State& s) {
  return std::isfinite(s.h) && std::isfinite(s.qx) && std::isfinite(s.qy) && std::isfinite(s.tracer) &&
         (s.h > 0 ? s.tracer >= 0 : s.h == 0 && s.qx == 0 && s.qy == 0 && s.tracer == 0);
}

struct Trace {
  double depth, u, v, c;
};

// Project onto the face normal and transverse coordinate. Water below the
// sill stays in storage. A small film retains tracer but carries no momentum.
inline Trace trace(State w, double rise, bool along_x, double sign, Parameters p) {
  double h = std::max(0., w.h - rise);
  if (h == 0) return {};
  double u = 0, v = 0;
  if (w.h > p.film) {
    u = sign * (along_x ? w.qx : w.qy) / w.h;
    v = (along_x ? w.qy : w.qx) / w.h;
  }
  return {h, u, v, std::sqrt(p.gravity * h)};
}

struct Current {
  double speed = 0, water = 0, left = 0, right = 0, transverse = 0, tracer = 0;
};

// Two-wave HLL. Keep separate hydrostatic momentum corrections on either side.
// Cell pressure cancels between opposite faces, so subtract it symbolically.
inline Current riemann(Trace a, Trace b, State wa, State wb) {
  if (a.depth == 0 && b.depth == 0) return {};
  double neg, pos;
  if (b.depth == 0) {
    neg = std::max(0., a.c - a.u);
    pos = std::max(0., a.u + 2 * a.c);
  } else if (a.depth == 0) {
    neg = std::max(0., 2 * b.c - b.u);
    pos = std::max(0., b.u + b.c);
  } else {
    neg = std::max({0., a.c - a.u, b.c - b.u});
    pos = std::max({0., a.u + a.c, b.u + b.c});
  }
  double sum = pos + neg;
  if (!std::isfinite(sum) || sum <= 0) throw std::overflow_error("sheet wave speed outside representable range");
  double l = pos / sum, r = neg / sum;
  double fa = l * ((a.u + neg) * a.depth);
  double fb = r * ((b.u - pos) * b.depth);
  double f = fa + fb, transport = fa * a.u + fb * b.u;
  double dp = 0.5 * (b.c * b.c * b.depth - a.c * a.c * a.depth);
  double tracer = 0;
  if (f > 0) tracer = (f / wa.h) * wa.tracer;
  if (f < 0) tracer = (f / wb.h) * wb.tracer;
  return {std::max(neg, pos), f, transport + r * dp, transport - l * dp, f * (f > 0 ? a.v : b.v), tracer};
}
} // namespace detail
} // namespace physis::continuum::sheet

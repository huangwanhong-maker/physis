// The nonlinear shallow-water (Saint-Venant) equations in one dimension, by conservative finite volumes, with
// bottom topography and friction, well balanced at rest; and the exact solutions of the dam break.
//
// The law (de Saint-Venant 1871; Stoker 1957, Water Waves, ch. 10; Toro 2001, Shock-Capturing Methods for
// Free-Surface Shallow Flows). A layer of depth h(x, t) over a bed of elevation b(x) carries the discharge per unit
// width q = h u:
//
//   h_t + q_x = 0,      q_t + (q²/h + g h²/2)_x = −g h b_x − τ_b/ρ,
//
// with τ_b/ρ a friction declared one of four ways: none; quadratic, C_f u|u| (C_f a dimensionless drag
// coefficient); Manning's, g n² u|u| / h^{1/3} (n in s m^{−1/3}); or linear, r q (r in 1/s, the drag of a linear
// model). Small waves on a still layer of depth h travel at c = √(g h) both ways.
//
// The scheme. Cells of width dx; at each interface the states are reconstructed (piecewise constant, or with
// `second_order` the MUSCL slopes of h, h + b and u limited by minmod), then made hydrostatic (Audusse, Bouchut,
// Bristeau, Klein and Perthame 2004, SIAM J. Sci. Comput. 25, 2050–2065): with b* = max(b_L, b_R) the depths
// h_L* = max(0, h_L + b_L − b*) and h_R* = max(0, h_R + b_R − b*) are passed to the HLL flux (Harten, Lax and van Leer
// 1983), whose wave speeds are the two-rarefaction estimates, and on a dry side the dry front's u ± 2c, after Toro
// (2001); the cell then receives the pressure differences g(h² − h*²)/2 at its two faces, and, at second order, the
// centred source −g h̄ (b_{i+½}⁻ − b_{i−½}⁺). The scheme is in flux form, so the volume Σ h dx changes only through
// the boundaries; a lake at rest (u = 0, h + b constant where wet, dry elsewhere) is kept exactly, to rounding,
// whatever the bed; depths stay non-negative under the step's CFL bound (a rounding below zero is set to zero).
// Time is Heun's method (SSP-RK2, Shu and Osher 1988); friction is applied after each step, implicitly in the
// drag, q ← q / (1 + Δt k), with k = C_f |u|/h, g n² |u|/h^{4/3}, or exactly as q e^{−rΔt} for linear drag:
// first order in time, and for a uniform flow under quadratic drag exactly the analytic decay 1/q(t) = 1/q₀ + C_f t/h².
// Accuracy: second order in smooth flow with `second_order`, first order at shocks and fronts; Heun's step second
// order in time. advance() takes substeps at the CFL number given, max(|u| + c) Δt ≤ cfl dx.
//
// Boundaries, through two ghost cells at each end: a wall (mirror, q odd); open (zero gradient, transmissive for
// waves that leave nearly normally); a given level η = h + b (the ghost's velocity from the outgoing Riemann
// invariant u ∓ 2c of the first interior cell, so that the boundary absorbs the waves that reach it as far as a
// simple wave can); and a given discharge (the depth extrapolated).
//
// The dam break. A still layer of depth h_l on x < 0 beside one of depth h_r < h_l on x > 0, released at t = 0 over a
// flat frictionless bed: Ritter's solution (1892) for a dry bed (h_r = 0), a rarefaction from −c_l t to 2 c_l t with
// h = (2c_l − x/t)²/(9g); and Stoker's (1957) for a wet one, the rarefaction to a plateau (h_m, u_m) and a shock,
// h_m solving 2(c_l − √(g h_m)) = (h_m − h_r) √(g (h_m + h_r)/(2 h_m h_r)), the shock moving at h_m u_m/(h_m − h_r).
// DamBreak gives both at any (x, t).
//
// Limits: hydrostatic, long waves (no dispersion: kh ≪ 1), one dimension, a rectangular cross-section of unit width;
// friction and topography as stated; no wetting by capillarity. Checks: tests/check_shallow_water.cpp.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <calx/solvers/roots.hpp>

namespace physis::continuum {

enum class ShallowBoundary { wall, open, level, discharge };
enum class ShallowFriction { none, quadratic, manning, linear };

class SaintVenant1D {
 public:
  struct Options {
    std::size_t cells = 200;
    double length = 10;                 // m
    double gravity = 9.80665;           // m/s²
    std::vector<double> bed;            // b at the cell centres, m; empty: a flat bed at 0
    ShallowFriction friction = ShallowFriction::none;
    double friction_coefficient = 0;    // C_f, Manning's n (s m^−1/3), or r (1/s)
    bool second_order = true;
    double cfl = 0.45;
    double dry = 1e-12;                 // m: a depth below which the velocity is taken as zero
    ShallowBoundary left = ShallowBoundary::wall, right = ShallowBoundary::wall;
  };

  explicit SaintVenant1D(const Options& o) : o_(o) {
    if (o.cells < 4 || !(o.length > 0) || !(o.gravity > 0) || !(o.cfl > 0 && o.cfl <= 0.5) || o.friction_coefficient < 0 || !(o.dry > 0))
      throw std::invalid_argument("physis::continuum::SaintVenant1D: at least 4 cells, positive length and gravity, 0 < cfl ≤ 0.5, non-negative friction");
    if (!o.bed.empty() && o.bed.size() != o.cells) throw std::invalid_argument("physis::continuum::SaintVenant1D: one bed elevation per cell");
    dx_ = o.length / static_cast<double>(o.cells);
    b_.assign(o.cells + 4, 0.0);
    for (std::size_t i = 0; i < o.cells; i++) b_[i + 2] = o.bed.empty() ? 0.0 : o.bed[i];
    // The ghosts' bed: mirrored at a wall, the first cell's elsewhere.
    const std::size_t n = o.cells;
    for (std::size_t g = 0; g < 2; g++) {
      b_[1 - g] = o.left == ShallowBoundary::wall ? b_[2 + g] : b_[2];
      b_[n + 2 + g] = o.right == ShallowBoundary::wall ? b_[n + 1 - g] : b_[n + 1];
    }
    h_.assign(o.cells, 0.0), q_.assign(o.cells, 0.0);
  }

  const Options& options() const { return o_; }
  std::size_t cells() const { return o_.cells; }
  double dx() const { return dx_; }
  double time() const { return t_; }
  double centre(std::size_t i) const { return (static_cast<double>(i) + 0.5) * dx_; }
  double bed(std::size_t i) const { return b_[i + 2]; }
  const std::vector<double>& depth() const { return h_; }
  const std::vector<double>& discharge() const { return q_; }
  double level(std::size_t i) const { return h_[i] + bed(i); }
  double velocity(std::size_t i) const { return h_[i] > o_.dry ? q_[i] / h_[i] : 0.0; }

  void set(const std::vector<double>& h, const std::vector<double>& q = {}) {
    if (h.size() != o_.cells || (!q.empty() && q.size() != o_.cells)) throw std::invalid_argument("physis::continuum::SaintVenant1D: one depth (and discharge) per cell");
    for (double v : h)
      if (!(v >= 0) || !std::isfinite(v)) throw std::invalid_argument("physis::continuum::SaintVenant1D: finite, non-negative depths");
    h_ = h;
    q_ = q.empty() ? std::vector<double>(o_.cells, 0.0) : q;
  }
  // A level η at a boundary of kind `level`, or a discharge q at one of kind `discharge`.
  void set_left_value(double v) { left_value_ = v; }
  void set_right_value(double v) { right_value_ = v; }

  // Σ h dx (m², per unit width).
  double volume() const {
    double s = 0;
    for (double v : h_) s += v;
    return s * dx_;
  }
  // Σ (q²/(2h) + g h²/2 + g h b) dx: the energy per unit width and density.
  double energy() const {
    double s = 0;
    for (std::size_t i = 0; i < o_.cells; i++) {
      const double u = velocity(i);
      s += 0.5 * h_[i] * u * u + 0.5 * o_.gravity * h_[i] * h_[i] + o_.gravity * h_[i] * bed(i);
    }
    return s * dx_;
  }
  // The largest step the CFL number allows now.
  double stable_step() const {
    double smax = 0;
    for (std::size_t i = 0; i < o_.cells; i++) smax = std::max(smax, std::fabs(velocity(i)) + std::sqrt(o_.gravity * h_[i]));
    return smax > 0 ? o_.cfl * dx_ / smax : INFINITY;
  }

  // One step of Heun's method; Δt is the caller's (advance() chooses it).
  void step(double dt) {
    if (!(dt > 0)) throw std::invalid_argument("physis::continuum::SaintVenant1D: a positive step");
    const std::size_t n = o_.cells;
    std::vector<double> dh(n), dq(n);
    const std::vector<double> h0 = h_, q0 = q_;
    tendency(h_, q_, dh, dq);
    for (std::size_t i = 0; i < n; i++) h_[i] = std::max(0.0, h0[i] + dt * dh[i]), q_[i] = q0[i] + dt * dq[i];
    tendency(h_, q_, dh, dq);
    for (std::size_t i = 0; i < n; i++) {
      h_[i] = std::max(0.0, 0.5 * (h0[i] + h_[i] + dt * dh[i]));
      q_[i] = 0.5 * (q0[i] + q_[i] + dt * dq[i]);
      if (h_[i] <= o_.dry) q_[i] = 0;
    }
    apply_friction(dt);
    t_ += dt;
  }
  // Advances by `duration` in steps at the CFL number, the last one ending exactly at it.
  void advance(double duration) {
    double left = duration;
    while (left > 0) {
      const double dt = std::min(left, stable_step());
      if (!std::isfinite(dt)) {  // nothing moves (no water anywhere)
        t_ += left;
        return;
      }
      step(dt);
      left -= dt;
      if (left < 1e-14 * duration) break;
    }
  }

 private:
  struct Face {
    double h, u, b;
  };

  static double minmod(double a, double b) { return a * b <= 0 ? 0.0 : (std::fabs(a) < std::fabs(b) ? a : b); }

  // Ghost cells: index k of the padded arrays is cell k − 2.
  void pad(const std::vector<double>& h, const std::vector<double>& q, std::vector<double>& H, std::vector<double>& Q) const {
    const std::size_t n = o_.cells;
    H.assign(n + 4, 0.0), Q.assign(n + 4, 0.0);
    for (std::size_t i = 0; i < n; i++) H[i + 2] = h[i], Q[i + 2] = q[i];
    for (int side = 0; side < 2; side++) {
      const ShallowBoundary kind = side == 0 ? o_.left : o_.right;
      const double value = side == 0 ? left_value_ : right_value_;
      for (std::size_t g = 0; g < 2; g++) {
        const std::size_t ghost = side == 0 ? 1 - g : n + 2 + g;      // 1, 0 | n+2, n+3
        const std::size_t mirror = side == 0 ? 2 + g : n + 1 - g;      // 2, 3 | n+1, n
        const std::size_t first = side == 0 ? 2 : n + 1;               // the interior cell at the boundary
        switch (kind) {
          case ShallowBoundary::wall: H[ghost] = H[mirror], Q[ghost] = -Q[mirror]; break;
          case ShallowBoundary::open: H[ghost] = H[first], Q[ghost] = Q[first]; break;
          case ShallowBoundary::level: {
            const double hb = std::max(0.0, value - b_[first]);
            const double hi = H[first], ui = hi > o_.dry ? Q[first] / hi : 0.0;
            const double ci = std::sqrt(o_.gravity * hi), cb = std::sqrt(o_.gravity * hb);
            // The outgoing invariant: u − 2c leaves through the left boundary, u + 2c through the right.
            const double ub = side == 0 ? ui - 2 * ci + 2 * cb : ui + 2 * ci - 2 * cb;
            H[ghost] = hb, Q[ghost] = hb * ub;
            break;
          }
          case ShallowBoundary::discharge: H[ghost] = H[first], Q[ghost] = value; break;
        }
      }
    }
  }

  // The HLL flux of two (hydrostatic) states.
  void hll(double hl, double ul, double hr, double ur, double& fh, double& fq) const {
    const double g = o_.gravity;
    if (hl <= o_.dry && hr <= o_.dry) {
      fh = fq = 0;
      return;
    }
    const double cl = std::sqrt(g * hl), cr = std::sqrt(g * hr);
    double sl, sr;
    if (hl <= o_.dry) {
      sl = ur - 2 * cr, sr = ur + cr;
    } else if (hr <= o_.dry) {
      sl = ul - cl, sr = ul + 2 * cl;
    } else {
      const double us = 0.5 * (ul + ur) + cl - cr, cs = std::max(0.0, 0.5 * (cl + cr) + 0.25 * (ul - ur));
      sl = std::min(ul - cl, us - cs), sr = std::max(ur + cr, us + cs);
    }
    const double fhl = hl * ul, fql = hl * ul * ul + 0.5 * g * hl * hl;
    const double fhr = hr * ur, fqr = hr * ur * ur + 0.5 * g * hr * hr;
    if (sl >= 0) {
      fh = fhl, fq = fql;
    } else if (sr <= 0) {
      fh = fhr, fq = fqr;
    } else {
      fh = (sr * fhl - sl * fhr + sl * sr * (hr - hl)) / (sr - sl);
      fq = (sr * fql - sl * fqr + sl * sr * (hr * ur - hl * ul)) / (sr - sl);
    }
  }

  void tendency(const std::vector<double>& h, const std::vector<double>& q, std::vector<double>& dh, std::vector<double>& dq) const {
    const std::size_t n = o_.cells;
    const double g = o_.gravity;
    std::vector<double> H, Q;
    pad(h, q, H, Q);
    const std::size_t m = n + 4;
    std::vector<double> U(m), Eta(m);
    for (std::size_t k = 0; k < m; k++) U[k] = H[k] > o_.dry ? Q[k] / H[k] : 0.0, Eta[k] = H[k] + b_[k];
    // Reconstructed values at the two sides of each padded cell k = 1 .. m − 2.
    std::vector<Face> minus(m), plus(m);  // minus: at the cell's right face (x_{k+½}⁻); plus: at its left face (x_{k−½}⁺)
    for (std::size_t k = 1; k + 1 < m; k++) {
      double sh = 0, se = 0, su = 0;
      if (o_.second_order) {
        sh = minmod(H[k] - H[k - 1], H[k + 1] - H[k]);
        se = minmod(Eta[k] - Eta[k - 1], Eta[k + 1] - Eta[k]);
        su = minmod(U[k] - U[k - 1], U[k + 1] - U[k]);
      }
      const double hm = H[k] + 0.5 * sh, hp = H[k] - 0.5 * sh;
      minus[k] = {hm, U[k] + 0.5 * su, Eta[k] + 0.5 * se - hm};
      plus[k] = {hp, U[k] - 0.5 * su, Eta[k] - 0.5 * se - hp};
    }
    // Faces between padded cells k and k + 1, for k = 1 .. n + 1 (the interior cells are 2 .. n + 1).
    std::vector<double> FL(m, 0.0), FR(m, 0.0), FH(m, 0.0);  // FH: the mass flux; FL, FR: the momentum flux seen from the left and right cells
    for (std::size_t k = 1; k <= n + 1; k++) {
      const Face& L = minus[k];
      const Face& R = plus[k + 1];
      const double bs = std::max(L.b, R.b);
      const double hl = std::max(0.0, L.h + L.b - bs), hr = std::max(0.0, R.h + R.b - bs);
      double fh, fq;
      hll(hl, L.u, hr, R.u, fh, fq);
      FH[k] = fh;
      FL[k] = fq + 0.5 * g * (L.h * L.h - hl * hl);
      FR[k] = fq + 0.5 * g * (R.h * R.h - hr * hr);
    }
    for (std::size_t i = 0; i < n; i++) {
      const std::size_t k = i + 2;
      dh[i] = -(FH[k] - FH[k - 1]) / dx_;
      double src = 0;
      if (o_.second_order) src = -g * 0.5 * (minus[k].h + plus[k].h) * (minus[k].b - plus[k].b);
      dq[i] = -(FL[k] - FR[k - 1]) / dx_ + src / dx_;
    }
  }

  void apply_friction(double dt) {
    if (o_.friction == ShallowFriction::none || o_.friction_coefficient == 0) return;
    const double c = o_.friction_coefficient;
    for (std::size_t i = 0; i < o_.cells; i++) {
      if (h_[i] <= o_.dry) {
        q_[i] = 0;
        continue;
      }
      const double u = std::fabs(q_[i] / h_[i]);
      switch (o_.friction) {
        case ShallowFriction::quadratic: q_[i] /= 1 + dt * c * u / h_[i]; break;
        case ShallowFriction::manning: q_[i] /= 1 + dt * o_.gravity * c * c * u / std::pow(h_[i], 4.0 / 3.0); break;
        case ShallowFriction::linear: q_[i] *= std::exp(-c * dt); break;
        case ShallowFriction::none: break;
      }
    }
  }

  Options o_;
  double dx_ = 0, t_ = 0;
  double left_value_ = 0, right_value_ = 0;
  std::vector<double> b_;  // padded
  std::vector<double> h_, q_;
};

// The exact solution of the dam break over a flat, frictionless bed, the dam at x = 0, released at t = 0.
class DamBreak {
 public:
  struct Value {
    double h = 0, u = 0;
  };

  DamBreak(double h_left, double h_right, double gravity = 9.80665) : hl_(h_left), hr_(h_right), g_(gravity) {
    if (!(h_left > 0) || !(h_right >= 0) || !(h_right < h_left)) throw std::invalid_argument("physis::continuum::DamBreak: 0 ≤ h_right < h_left");
    cl_ = std::sqrt(g_ * hl_);
    if (hr_ > 0) {
      // The plateau: 2(c_l − √(g h)) equals the shock's velocity jump at depth h, h_r < h < h_l.
      auto f = [&](double h) { return 2 * (cl_ - std::sqrt(g_ * h)) - (h - hr_) * std::sqrt(g_ * (h + hr_) / (2 * h * hr_)); };
      const auto r = calx::solvers::brent(f, hr_ * (1 + 1e-15), hl_, 1e-15);
      hm_ = r.x;
      um_ = 2 * (cl_ - std::sqrt(g_ * hm_));
      shock_ = hm_ * um_ / (hm_ - hr_);
    }
  }

  double plateau_depth() const { return hm_; }
  double plateau_velocity() const { return um_; }
  double shock_speed() const { return shock_; }
  // The wet front of Ritter's solution, 2 c_l t, or the shock of Stoker's.
  double front(double t) const { return hr_ > 0 ? shock_ * t : 2 * cl_ * t; }

  Value at(double x, double t) const {
    if (!(t > 0)) return {x < 0 ? hl_ : hr_, 0.0};
    const double xi = x / t;
    if (xi <= -cl_) return {hl_, 0.0};
    if (hr_ == 0) {
      if (xi >= 2 * cl_) return {0.0, 0.0};
      const double s = 2 * cl_ - xi;
      return {s * s / (9 * g_), 2.0 / 3.0 * (xi + cl_)};
    }
    const double tail = um_ - std::sqrt(g_ * hm_);
    if (xi < tail) {
      const double s = 2 * cl_ - xi;
      return {s * s / (9 * g_), 2.0 / 3.0 * (xi + cl_)};
    }
    if (xi < shock_) return {hm_, um_};
    return {hr_, 0.0};
  }

 private:
  double hl_, hr_, g_, cl_ = 0, hm_ = 0, um_ = 0, shock_ = 0;
};

// The speed of small waves on a still layer of depth h.
inline double shallow_wave_speed(double depth, double gravity = 9.80665) { return std::sqrt(gravity * depth); }

}  // namespace physis::continuum

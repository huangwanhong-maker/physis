// The flow of a smooth vector field with its derivative (decision 0034).
//
// A field is a callable f(t, x) on std::array<T, N>, returning std::array<T, N>, written once over its number
// type T. Its flow φ from t₀ to t has the state transition matrix Φ(t, t₀) = ∂φ/∂x₀, which solves the
// variational equation Φ' = Df(t, x) Φ, Φ(t₀, t₀) = I. transition() integrates the state and Φ together by
// calx's DOP853, with Df exact by calx's jets of first order; flow() the state alone; both read events
// (transition_until, flow_until), where a trajectory first crosses a surface g(t, x) = 0.
//
// On a surface the crossing time itself depends on the start: at a crossing with ġ = ∂ₜg + ∇g·f,
// δt = −∇g·Φ δx₀ / ġ, and the derivative of the state where it crosses is Φ − f (∇g Φ)/ġ (at_crossing), the
// differential of a Poincaré map.
//
// Checks: tests/check_transition.cpp.

#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <calx/differentiation/jet.hpp>
#include <calx/integrators/dop853.hpp>
#include <calx/linalg/dense.hpp>

namespace physis::dynamics {

using calx::integrators::Crossing;
using FlowOptions = calx::integrators::Dop853Options;

template <std::size_t N>
using Square = std::array<std::array<double, N>, N>;

template <std::size_t N>
inline Square<N> identity_matrix() {
  Square<N> m{};
  for (std::size_t i = 0; i < N; i++) m[i][i] = 1;
  return m;
}
template <std::size_t N>
inline Square<N> multiply(const Square<N>& a, const Square<N>& b) {
  Square<N> c{};
  for (std::size_t i = 0; i < N; i++)
    for (std::size_t k = 0; k < N; k++)
      for (std::size_t j = 0; j < N; j++) c[i][j] += a[i][k] * b[k][j];
  return c;
}
template <std::size_t N>
inline std::array<double, N> multiply(const Square<N>& a, const std::array<double, N>& x) {
  std::array<double, N> y{};
  for (std::size_t i = 0; i < N; i++)
    for (std::size_t j = 0; j < N; j++) y[i] += a[i][j] * x[j];
  return y;
}
template <std::size_t N>
inline calx::linalg::Matrix dense(const Square<N>& a) {
  calx::linalg::Matrix m(N);
  for (std::size_t i = 0; i < N; i++)
    for (std::size_t j = 0; j < N; j++) m(i, j) = a[i][j];
  return m;
}

// Df(t, x), exact.
template <std::size_t N, class F>
inline Square<N> jacobian(F&& f, double t, const std::array<double, N>& x) {
  const auto y = f(t, calx::differentiation::variables<N, 1>(x));
  Square<N> J;
  for (std::size_t i = 0; i < N; i++) J[i] = y[i].d;
  return J;
}

template <std::size_t N>
struct FlowPoint {
  double t = 0;
  std::array<double, N> x{};
  bool crossed = false;  // flow_until: whether the surface was reached
  std::size_t steps = 0;
};

template <std::size_t N>
struct Transition {
  double t = 0;
  std::array<double, N> x{};
  Square<N> phi = identity_matrix<N>();  // ∂x(t)/∂x(t₀)
  bool crossed = false;
  std::size_t steps = 0;
};

namespace transition_detail {
template <std::size_t N, class F>
auto plain(F& f) {
  return [&f](double t, const std::array<double, N>& x, std::array<double, N>& dx) { dx = f(t, x); };
}
template <std::size_t N, class F>
auto extended(F& f) {
  return [&f](double t, const std::array<double, N + N * N>& z, std::array<double, N + N * N>& dz) {
    std::array<double, N> x;
    for (std::size_t i = 0; i < N; i++) x[i] = z[i];
    const auto y = f(t, calx::differentiation::variables<N, 1>(x));
    for (std::size_t i = 0; i < N; i++) {
      dz[i] = y[i].v;
      for (std::size_t j = 0; j < N; j++) {
        double s = 0;
        for (std::size_t k = 0; k < N; k++) s += y[i].d[k] * z[N + k * N + j];
        dz[N + i * N + j] = s;
      }
    }
  };
}
template <std::size_t N>
std::array<double, N + N * N> join(const std::array<double, N>& x) {
  std::array<double, N + N * N> z{};
  for (std::size_t i = 0; i < N; i++) { z[i] = x[i]; z[N + i * N + i] = 1; }
  return z;
}
template <std::size_t N>
Transition<N> split(const calx::integrators::Dop853Result<N + N * N>& r) {
  Transition<N> o;
  o.t = r.t;
  o.crossed = r.stopped;
  o.steps = r.accepted;
  for (std::size_t i = 0; i < N; i++) {
    o.x[i] = r.x[i];
    for (std::size_t j = 0; j < N; j++) o.phi[i][j] = r.x[N + i * N + j];
  }
  return o;
}
}  // namespace transition_detail

template <std::size_t N, class F>
inline FlowPoint<N> flow(F&& f, double t0, const std::array<double, N>& x0, double t1, const FlowOptions& o = {}) {
  auto g = transition_detail::plain<N>(f);
  const auto r = calx::integrators::dop853<N>(g, t0, x0, t1, o);
  return {r.t, r.x, false, r.accepted};
}

// The flow, with the state shown at the given instants (in the order of the motion) to show(k, t, x).
template <std::size_t N, class F, class Show>
inline FlowPoint<N> flow_through(F&& f, double t0, const std::array<double, N>& x0, const std::vector<double>& instants, Show&& show, const FlowOptions& o = {}) {
  if (instants.empty()) return {t0, x0, false, 0};
  auto g = transition_detail::plain<N>(f);
  const double t1 = instants.back(), dir = t1 >= t0 ? 1 : -1;
  std::size_t k = 0;
  while (k < instants.size() && instants[k] == t0) { show(k, t0, x0); k++; }
  const auto r = calx::integrators::dop853<N>(g, t0, x0, t1, o, [&](const auto& step) {
    for (; k < instants.size() && dir * (instants[k] - step.t1) <= 0; k++) show(k, instants[k], instants[k] == step.t1 ? step.x1 : step.at(instants[k]));
    return true;
  });
  return {r.t, r.x, false, r.accepted};
}

template <std::size_t N, class F, class G>
inline FlowPoint<N> flow_until(F&& f, double t0, const std::array<double, N>& x0, double t1, G&& surface, Crossing c = Crossing::either, double ignore_before = 0,
                               const FlowOptions& o = {}) {
  auto g = transition_detail::plain<N>(f);
  const auto r = calx::integrators::dop853_until<N>(g, t0, x0, t1, surface, c, o, ignore_before);
  return {r.t, r.x, r.stopped, r.accepted};
}

template <std::size_t N, class F>
inline Transition<N> transition(F&& f, double t0, const std::array<double, N>& x0, double t1, const FlowOptions& o = {}) {
  auto g = transition_detail::extended<N>(f);
  return transition_detail::split<N>(calx::integrators::dop853<N + N * N>(g, t0, transition_detail::join<N>(x0), t1, o));
}

template <std::size_t N, class F, class G>
inline Transition<N> transition_until(F&& f, double t0, const std::array<double, N>& x0, double t1, G&& surface, Crossing c = Crossing::either, double ignore_before = 0,
                                      const FlowOptions& o = {}) {
  auto g = transition_detail::extended<N>(f);
  auto h = [&](double t, const std::array<double, N + N * N>& z) {
    std::array<double, N> x;
    for (std::size_t i = 0; i < N; i++) x[i] = z[i];
    return surface(t, x);
  };
  return transition_detail::split<N>(calx::integrators::dop853_until<N + N * N>(g, t0, transition_detail::join<N>(x0), t1, h, c, o, ignore_before));
}

// The derivative of the crossing state with respect to the start, on a surface of gradient `normal` (constant in
// time) crossed at `p`: Φ − f (∇g Φ)/(∇g·f).
template <std::size_t N, class F>
inline Square<N> at_crossing(F&& f, const Transition<N>& p, const std::array<double, N>& normal) {
  const auto v = f(p.t, p.x);
  double rate = 0;
  for (std::size_t i = 0; i < N; i++) rate += normal[i] * v[i];
  if (rate == 0) throw std::domain_error("physis::dynamics::at_crossing: the trajectory is tangent to the surface");
  Square<N> D = p.phi;
  for (std::size_t j = 0; j < N; j++) {
    double s = 0;
    for (std::size_t i = 0; i < N; i++) s += normal[i] * p.phi[i][j];
    for (std::size_t i = 0; i < N; i++) D[i][j] -= v[i] * s / rate;
  }
  return D;
}

}  // namespace physis::dynamics

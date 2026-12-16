// The attitude of a body: found from directions, estimated with gyroscopes, turned by torques (decision 0034).
//
// An attitude is the rotation R that carries body coordinates to those of reference: r = R b.
//
// Wahba's problem (1965, SIAM Rev. 7, 409): the R that makes Σ wᵢ|rᵢ − R bᵢ|² least for directions bᵢ seen in the body and known as rᵢ. Its quaternion is the eigenvector of
// the greatest eigenvalue of a symmetric 4 × 4 matrix (Davenport's q-method; Horn 1987, J. Opt. Soc. Am. A 4, 629). With wᵢ = 1/σᵢ² the error δθ (R = R̂ exp δθ, in the body) has the covariance
// [Σ wᵢ(I − bᵢbᵢᵀ)]⁻¹ (Shuster and Oh 1981, J. Guid. Control 4, 70). Two directions at least; triad() trusts its first wholly (Black 1964).
//
// The multiplicative extended Kalman filter (Lefferts, Markley and Shuster 1982, J. Guid. Control 5, 417) carries the attitude as a quaternion and its error as a vector of three
// components with the gyroscopes' bias beside it: ω_measured = ω + β + noise of density σ_v, β' = noise of density σ_u.
//
// Turning: τ = ω × Jω − k J q_e − d J ω, q_e the vector part of the error's quaternion taken on its shorter side, cancels the gyroscopic torque and turns the body about the error's own axis,
// with k = 2ω_n², d = 2ζω_n for an oscillator of frequency ω_n at small angles (Wie, Weiss and Arapostathis 1989, J. Guid. Control Dyn. 12, 375); asymptotically stable for every k, d > 0.
//
// Checks: tests/check_attitude.cpp.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <calx/linalg/dense.hpp>
#include <calx/linalg/eigen.hpp>
#include <calx/linalg/rectangular.hpp>
#include <physis/geometry/rotation.hpp>

namespace physis::control {

using geometry::Mat3;
using geometry::Rotation;
using geometry::Vec3;
using namespace geometry::operators;

struct Sighting { Vec3 body{}, reference{}; double weight = 1; };  // weight 1/σ², σ in radians

struct AttitudeFix { Rotation attitude; double loss = 0; Mat3 covariance{}; };

namespace attitude_detail {
inline Mat3 inverse3(const Mat3& m) {
  calx::linalg::Matrix a(3);
  for (std::size_t i = 0; i < 3; i++) for (std::size_t j = 0; j < 3; j++) a(i, j) = m[i][j];
  const auto b = calx::linalg::inverse(a);
  Mat3 o;
  for (std::size_t i = 0; i < 3; i++) for (std::size_t j = 0; j < 3; j++) o[i][j] = b(i, j);
  return o;
}
}  // namespace attitude_detail

inline AttitudeFix wahba(const std::vector<Sighting>& seen) {
  Mat3 M{}, F{};
  double total = 0;
  std::vector<Sighting> s = seen;
  for (auto& x : s) {
    x.body = geometry::unit(x.body), x.reference = geometry::unit(x.reference);
    total += x.weight;
    for (std::size_t i = 0; i < 3; i++)
      for (std::size_t j = 0; j < 3; j++) M[i][j] += x.weight * x.body[i] * x.reference[j], F[i][j] += x.weight * ((i == j) - x.body[i] * x.body[j]);
  }
  if (!(geometry::determinant(F) > 1e-14 * total * total * total)) throw std::domain_error("physis::control::wahba: the directions are all along one line");
  calx::linalg::Matrix N(4);
  auto put = [&](std::size_t i, std::size_t j, double v) { N(i, j) = N(j, i) = v; };
  put(0, 0, M[0][0] + M[1][1] + M[2][2]), put(0, 1, M[1][2] - M[2][1]), put(0, 2, M[2][0] - M[0][2]), put(0, 3, M[0][1] - M[1][0]);
  put(1, 1, M[0][0] - M[1][1] - M[2][2]), put(1, 2, M[0][1] + M[1][0]), put(1, 3, M[2][0] + M[0][2]);
  put(2, 2, -M[0][0] + M[1][1] - M[2][2]), put(2, 3, M[1][2] + M[2][1]), put(3, 3, -M[0][0] - M[1][1] + M[2][2]);
  const auto e = calx::linalg::symmetric_eigen(N);
  AttitudeFix f;
  f.attitude = Rotation::from_quaternion(e.vectors(0, 3), e.vectors(1, 3), e.vectors(2, 3), e.vectors(3, 3));
  for (const auto& x : s) {
    const Vec3 d = x.reference - f.attitude.apply(x.body);
    f.loss += x.weight * geometry::dot(d, d);
  }
  f.covariance = attitude_detail::inverse3(F);
  return f;
}
inline Rotation triad(const Vec3& body1, const Vec3& reference1, const Vec3& body2, const Vec3& reference2) {
  auto frame = [](const Vec3& a, const Vec3& b) {
    const Vec3 x = geometry::unit(a), z = geometry::unit(geometry::cross(a, b)), y = geometry::cross(z, x);
    return Mat3{{{x[0], y[0], z[0]}, {x[1], y[1], z[1]}, {x[2], y[2], z[2]}}};
  };
  return Rotation::from_matrix(frame(reference1, reference2) * geometry::transpose(frame(body1, body2)));
}

// ---- the filter ------------------------------------------------------------------------------------------------------

class AttitudeFilter {
 public:
  Rotation attitude;
  Vec3 bias{0, 0, 0};
  calx::linalg::Matrix covariance{6};  // of (δθ, δβ)
  double angle_walk = 0, bias_walk = 0;  // σ_v (rad/√s), σ_u (rad/s^{3/2})

  AttitudeFilter(const Rotation& start, double attitude_sigma, double bias_sigma, double sv, double su) : attitude(start), angle_walk(sv), bias_walk(su) {
    for (std::size_t i = 0; i < 3; i++) covariance(i, i) = attitude_sigma * attitude_sigma, covariance(i + 3, i + 3) = bias_sigma * bias_sigma;
  }
  void gyroscope(const Vec3& measured, double dt) {
    const Vec3 w = measured - bias;
    attitude = attitude * Rotation::exp(dt * w);
    const Mat3 T = Rotation::exp(-dt * w).matrix();
    calx::linalg::Matrix F = calx::linalg::Matrix::identity(6), Q(6);
    const double v2 = angle_walk * angle_walk, u2 = bias_walk * bias_walk;
    for (std::size_t i = 0; i < 3; i++) {
      for (std::size_t j = 0; j < 3; j++) F(i, j) = T[i][j];
      F(i, i + 3) = -dt;
      Q(i, i) = v2 * dt + u2 * dt * dt * dt / 3, Q(i + 3, i + 3) = u2 * dt, Q(i, i + 3) = Q(i + 3, i) = -0.5 * u2 * dt * dt;
    }
    covariance = F * covariance * calx::linalg::transpose(F) + Q;
  }
  // A direction known as `reference`, seen in the body with an error of σ in each component; returns the innovation squared over its variance (χ² of 3, nearly 2).
  double direction(const Vec3& body, const Vec3& reference, double sigma) {
    const Vec3 r = geometry::unit(reference), b = attitude.inverse().apply(r), z = body - b;
    const Mat3 H = geometry::skew(b);
    Mat3 S{};
    std::array<std::array<double, 3>, 6> PH{};
    for (std::size_t i = 0; i < 6; i++) for (std::size_t j = 0; j < 3; j++) for (std::size_t k = 0; k < 3; k++) PH[i][j] += covariance(i, k) * H[j][k];
    for (std::size_t i = 0; i < 3; i++) {
      for (std::size_t j = 0; j < 3; j++) for (std::size_t k = 0; k < 3; k++) S[i][j] += H[i][k] * PH[k][j];
      S[i][i] += sigma * sigma;
    }
    const Mat3 V = attitude_detail::inverse3(S);
    std::array<std::array<double, 3>, 6> K{};
    for (std::size_t i = 0; i < 6; i++) for (std::size_t j = 0; j < 3; j++) for (std::size_t k = 0; k < 3; k++) K[i][j] += PH[i][k] * V[k][j];
    // Joseph's form, which keeps the covariance positive.
    calx::linalg::Matrix J = calx::linalg::Matrix::identity(6), R(6);
    for (std::size_t i = 0; i < 6; i++) for (std::size_t j = 0; j < 6; j++) {
      if (j < 3) for (std::size_t k = 0; k < 3; k++) J(i, j) -= K[i][k] * H[k][j];
      for (std::size_t k = 0; k < 3; k++) R(i, j) += sigma * sigma * K[i][k] * K[j][k];
    }
    covariance = J * covariance * calx::linalg::transpose(J) + R;
    Vec3 dt{}, db{};
    for (std::size_t i = 0; i < 3; i++) for (std::size_t k = 0; k < 3; k++) dt[i] += K[i][k] * z[k], db[i] += K[i + 3][k] * z[k];
    attitude = attitude * Rotation::exp(dt);
    bias = bias + db;
    return geometry::dot(z, V * z);
  }
};

// ---- turning ------------------------------------------------------------------------------------------------------------

// The rates of a quaternion (w, x, y, z) and of the angular velocity in the body, under a torque.
inline std::array<double, 7> attitude_rates(const std::array<double, 7>& s, const Mat3& J, const Mat3& inverse, const Vec3& torque) {
  const Vec3 w{s[4], s[5], s[6]}, a = inverse * (torque - geometry::cross(w, J * w));
  return {-0.5 * (s[1] * w[0] + s[2] * w[1] + s[3] * w[2]), 0.5 * (s[0] * w[0] + s[2] * w[2] - s[3] * w[1]), 0.5 * (s[0] * w[1] + s[3] * w[0] - s[1] * w[2]),
          0.5 * (s[0] * w[2] + s[1] * w[1] - s[2] * w[0]), a[0], a[1], a[2]};
}
struct AttitudeRegulator {
  Mat3 inertia;
  double frequency, damping = 1;
  double greatest_torque = INFINITY;  // on each axis: the law scaled down as a whole, which keeps its axis
  Vec3 operator()(const Rotation& attitude, const Vec3& w, const Rotation& target) const {
    const Rotation e = target.inverse() * attitude;
    const double sign = e.w() < 0 ? -1 : 1;
    const Vec3 q{sign * e.x(), sign * e.y(), sign * e.z()};
    const double k = 2 * frequency * frequency, d = 2 * damping * frequency;
    Vec3 t = geometry::cross(w, inertia * w) - inertia * (k * q + d * w);
    const double most = std::max({std::fabs(t[0]), std::fabs(t[1]), std::fabs(t[2])});
    if (most > greatest_torque) t = (greatest_torque / most) * t;
    return t;
  }
};
// The least time to turn by θ from rest to rest about an axis of moment I under a torque, the rate held to ω_max.
inline double slew_time(double angle, double moment, double torque, double greatest_rate = INFINITY) {
  const double a = torque / moment, peak = std::sqrt(angle * a);
  return peak <= greatest_rate ? 2 * peak / a : angle / greatest_rate + greatest_rate / a;
}

}  // namespace physis::control

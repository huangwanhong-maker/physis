// Checks of physis/control/attitude.hpp: Wahba's problem solved exactly on perfect sightings and with the covariance it states on noisy ones; the filter's errors within its covariance, and its bias found; the
// regulator turning a body about one axis, as the oscillator it is designed to be, and under bounded torques.

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/control/attitude.hpp>
#include <physis/dynamics/transition.hpp>

#include <numbers>

using namespace physis::control;
namespace ge = physis::geometry;
namespace dy = physis::dynamics;
using calx::verification::relative;

int main() {
  calx::verification::Suite s;
  calx::random::Stream g(5, 0, 0, 0);
  auto noise = [&](double q) { return Vec3{q * g.normal(), q * g.normal(), q * g.normal()}; };
  {
    const auto R = Rotation::about(Vec3{1, -2, 0.5}, 2.7);
    auto see = [&](const Vec3& r, double sigma) { const Vec3 u = ge::unit(r); return Sighting{ge::unit(R.inverse().apply(u) + noise(sigma)), u, 1 / (sigma * sigma)}; };
    auto exact = [&](const Vec3& r) { return Sighting{R.inverse().apply(ge::unit(r)), ge::unit(r), 1}; };
    const auto f = wahba({exact({1, 0, 0}), exact({0.2, 1, 0.3}), exact({-1, 0.5, 2})});
    s.check("Wahba's problem, exact sightings", distance(f.attitude, R), 1e-14);
    const auto a = exact({1, 0, 0}), b = exact({0, 1, 1});
    s.check("  by the triad", distance(triad(a.body, a.reference, b.body, b.reference), R), 1e-14);
    bool refused = false;
    try { wahba({exact({1, 2, 3}), exact({1, 2, 3})}); } catch (const std::domain_error&) { refused = true; }
    s.require("  one direction alone is refused", refused);
    double chi = 0, loss = 0;
    const int trials = 4000;
    for (int k = 0; k < trials; k++) {
      const auto q = wahba({see({1, 0, 0}, 1e-4), see({0.2, 1, 0.3}, 1e-3), see({-1, 0.5, 2}, 5e-4)});
      const Vec3 e = (q.attitude.inverse() * R).log();
      chi += ge::dot(e, attitude_detail::inverse3(q.covariance) * e) / trials;
      loss += q.loss / trials;
    }
    s.check("  noisy, its errors have the covariance it states (χ² of 3)", chi - 3, 0.15);
    s.check("  and its loss the expected 2n − 3", loss - 3, 0.15);
  }
  {
    // Two star directions once in ten seconds, gyroscopes ten times a second.
    double late = 0, inside = 0, bias = 0;
    const int runs = 40;
    for (int run = 0; run < runs; run++) {
      const double sv = 3e-5, su = 3e-7, sigma = 5e-5, dt = 0.1;
      Rotation R = Rotation::about(Vec3{0.3, 1, g.normal()}, 1 + g.normal());
      Vec3 beta = noise(5e-4);
      AttitudeFilter f(R * Rotation::exp(noise(0.01)), 0.01, 5e-4, sv, su);
      for (int k = 1; k <= 12000; k++) {
        const double t = k * dt;
        const Vec3 w{0.01 * std::sin(0.01 * t), 0.02, 0.005 * std::cos(0.03 * t)};
        R = R * Rotation::exp(dt * w);
        beta = beta + noise(su * std::sqrt(dt));
        f.gyroscope(w + beta + noise(sv / std::sqrt(dt)), dt);
        if (k % 100 == 0)
          for (const Vec3& r : {Vec3{1, 0, 0}, Vec3{0, 0.6, 0.8}}) f.direction(R.inverse().apply(r) + noise(sigma), r, sigma);
      }
      const Vec3 e = (f.attitude.inverse() * R).log(), b = beta - f.bias;
      std::vector<double> x{e[0], e[1], e[2], b[0], b[1], b[2]};
      const auto y = calx::linalg::multiply(calx::linalg::inverse(f.covariance), x);
      double c = 0;
      for (int i = 0; i < 6; i++) c += x[i] * y[i];
      inside += c / runs, late = std::max(late, ge::norm(e)), bias = std::max(bias, ge::norm(b));
    }
    s.check("the filter's errors lie within its covariance (χ² of 6)", inside - 6, 1.7);
    s.check("  its attitude after twenty minutes", late, 2e-4, "rad");
    s.check("  the gyroscopes' bias found", bias, 2e-5, "rad/s");
  }
  {
    const Mat3 J{{{1200, 100, -200}, {100, 2200, 300}, {-200, 300, 3100}}};
    const Mat3 inv = attitude_detail::inverse3(J);
    const Rotation start = Rotation::about(Vec3{1, 2, 3}, 1e-3);
    const AttitudeRegulator law{J, 0.05, 1};
    auto field = [&](const AttitudeRegulator& l) {
      return [&, l](double, const std::array<double, 7>& x) {
        return attitude_rates(x, J, inv, l(Rotation::from_quaternion(x[0], x[1], x[2], x[3]), {x[4], x[5], x[6]}, Rotation::identity()));
      };
    };
    const auto y = dy::flow<7>(field(law), 0, {start.w(), start.x(), start.y(), start.z(), 0, 0, 0}, 40, {1e-14, 1e-12}).x;
    const double wt = 0.05 * 40;
    s.check("the regulator, critically damped: (1 + ωt)e^{−ωt}", relative(Rotation::from_quaternion(y[0], y[1], y[2], y[3]).angle(), 1e-3 * (1 + wt) * std::exp(-wt)), 1e-6);
    const Rotation far = Rotation::about(Vec3{1, 2, 3}, 3.0);
    double off = 0;
    std::vector<double> t;
    for (int k = 0; k <= 300; k++) t.push_back(k);
    std::array<double, 7> last{};
    dy::flow_through<7>(field(law), 0, {far.w(), far.x(), far.y(), far.z(), 0, 0, 0}, t, [&](std::size_t, double, const std::array<double, 7>& x) {
      const Vec3 q{x[1], x[2], x[3]};
      off = std::max(off, ge::norm(ge::cross(q, ge::unit({1, 2, 3}))));
      last = x;
    }, {1e-12, 1e-12});
    s.check("  a turn by 172° stays about its own axis", off, 1e-9);
    s.check("  and ends", Rotation::from_quaternion(last[0], last[1], last[2], last[3]).angle(), 1e-4, "rad");
    AttitudeRegulator weak = law;
    weak.greatest_torque = 2;
    const auto z = dy::flow<7>(field(weak), 0, {far.w(), far.x(), far.y(), far.z(), 0.01, -0.02, 0.01}, 2000, {1e-9, 1e-9}).x;
    s.check("  from a tumble, with 2 N m on each axis", Rotation::from_quaternion(z[0], z[1], z[2], z[3]).angle() + std::hypot(z[4], z[5], z[6]), 1e-6);
    s.check("the least time of a slew, with and without a bound on the rate", std::hypot(slew_time(1, 100, 4) - 10, slew_time(1, 100, 4, 0.1) - 12.5), 1e-13);
  }
  return s.done();
}

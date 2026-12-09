// Checks of Langevin dynamics (langevin.hpp).
//
// - The exact step, scalar: Φ = e^{−μKh} and Q_h = (k_BT/K)(1 − e^{−2μKh}) (Ornstein and Uhlenbeck), to 1e-13.
// - The exact step of three coupled coordinates against the eigen-decomposition closed form
//   Q_h = k_BT K⁻¹(I − e^{−2μKh}), to 1e-12, for a short step and for a long one (μKh up to 160, by doubling).
// - Lyapunov's equation: the overdamped stationary covariance is k_BT K⁻¹ and the underdamped one
//   diag(k_BT K⁻¹, k_BT/m I), to 1e-10.
// - Exact means: overdamped x* + e^{−μKt}(x₀ − x*); underdamped, the damped oscillator's closed form; to 1e-12.
// - Sampling: the overdamped pair's mean and covariance, and the underdamped equipartition ⟨½ m v²⟩ = ½ k_BT, within
//   four standard errors (batch means).
// - The first law along a trajectory with switches: E_final − E_initial = W − Q, to 1e-11 relative.
// - A switch of f from 0 to f₁ from equilibrium: the mean heat over the relaxation is ½ f₁ᵀK⁻¹f₁, and Jarzynski's
//   ⟨e^{−W/k_BT}⟩ = e^{−ΔF/k_BT} with ΔF = −½ f₁ᵀK⁻¹f₁, each within four standard errors.
// - Euler–Maruyama: for the harmonic potential at μKh = 0.2 its stationary variance is k_BT/(K(1 − μKh/2)), 11% above
//   k_BT/K, within four standard errors; for the double well U = x⁴/4 − x²/2 at k_BT = 0.5, Richardson's combination
//   2m(h/2) − m(h) of the second moment agrees with the Gibbs integral within four standard errors.
// - The covariance of a time average: scalar, against the AR(1) closed form; an underdamped pair, against the direct
//   double sum Σ_{j,k} Cov(z_j, z_k) for N = 60; each to 1e-12 relative.

#include <physis/statistical_mechanics/langevin.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <vector>

using namespace physis::statistical_mechanics;
using calx::linalg::Matrix;

namespace {
Matrix transpose_of(const Matrix& a) {
  Matrix t(a.n);
  for (std::size_t i = 0; i < a.n; i++)
    for (std::size_t j = 0; j < a.n; j++) t(i, j) = a(j, i);
  return t;
}
struct Stats {
  double mean = 0, se = 0;
};
Stats batch(const std::vector<double>& v, std::size_t batches = 50) {
  const std::size_t per = v.size() / batches;
  std::vector<double> m(batches, 0.0);
  for (std::size_t b = 0; b < batches; b++) {
    for (std::size_t k = 0; k < per; k++) m[b] += v[b * per + k];
    m[b] /= static_cast<double>(per);
  }
  Stats s;
  for (double x : m) s.mean += x;
  s.mean /= static_cast<double>(batches);
  double var = 0;
  for (double x : m) var += (x - s.mean) * (x - s.mean);
  s.se = std::sqrt(var / static_cast<double>(batches - 1) / static_cast<double>(batches));
  return s;
}
Matrix stiffness3() {
  Matrix K(3);
  const double k[3][3] = {{2.0, -0.6, 0.2}, {-0.6, 1.5, -0.4}, {0.2, -0.4, 1.0}};
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) K(i, j) = k[i][j];
  return K;
}
}  // namespace

int main() {
  calx::verification::Suite s;
  {
    Matrix K(1);
    K(0, 0) = 2.5;
    QuadraticLangevin p({K, {0.0}, 0.7, LangevinRegime::overdamped, 0.8, 1, 1, 0.3});
    const double a = 0.8 * 2.5 * 0.3;
    s.check("exact step: Φ = e^{−μKh}", p.exact_step().propagator(0, 0) - std::exp(-a), 1e-13);
    s.check("exact step: Q_h = (k_BT/K)(1 − e^{−2μKh})", p.exact_step().noise(0, 0) - 0.7 / 2.5 * (1 - std::exp(-2 * a)), 1e-13);
    s.check("exact mean: x* + e^{−μKt}(x₀ − x*)", p.mean_at(1.7, {1.3})[0] - 1.3 * std::exp(-0.8 * 2.5 * 1.7), 1e-12);
  }
  {
    const Matrix K = stiffness3();
    const double kT = 0.4, mu = 1.3, h = 0.25;
    QuadraticLangevin p({K, {0.1, -0.2, 0.3}, kT, LangevinRegime::overdamped, mu, 1, 1, h});
    const auto e = calx::linalg::symmetric_eigen(K);
    double worst = 0;
    for (std::size_t i = 0; i < 3; i++)
      for (std::size_t j = 0; j < 3; j++) {
        double q = 0;
        for (std::size_t k = 0; k < 3; k++) q += e.vectors(i, k) * e.vectors(j, k) * kT / e.values[k] * (1 - std::exp(-2 * mu * e.values[k] * h));
        worst = std::max(worst, std::fabs(p.exact_step().noise(i, j) - q));
      }
    s.check("exact step of three coupled coordinates: Q_h = k_BT K⁻¹(I − e^{−2μKh})", worst, 1e-12);
    QuadraticLangevin q({K, {0.1, -0.2, 0.3}, kT, LangevinRegime::overdamped, mu, 1, 1, 60.0});
    worst = 0;
    for (std::size_t i = 0; i < 3; i++)
      for (std::size_t j = 0; j < 3; j++) {
        double v = 0;
        for (std::size_t k = 0; k < 3; k++) v += e.vectors(i, k) * e.vectors(j, k) * kT / e.values[k] * (1 - std::exp(-2 * mu * e.values[k] * 60.0));
        worst = std::max(worst, std::fabs(q.exact_step().noise(i, j) - v));
      }
    s.check("a long exact step (μKh up to 160), by doubling: the same closed form", worst, 1e-12);
    const Matrix S = p.stationary_covariance();
    const Matrix Kinv = calx::linalg::solve(K, Matrix::identity(3));
    worst = 0;
    for (std::size_t i = 0; i < 3; i++)
      for (std::size_t j = 0; j < 3; j++) worst = std::max(worst, std::fabs(S(i, j) - kT * Kinv(i, j)));
    s.check("Lyapunov's equation, overdamped: Σ = k_BT K⁻¹", worst, 1e-10);
    QuadraticLangevin u({K, {0.1, -0.2, 0.3}, kT, LangevinRegime::underdamped, 1, 0.7, 0.9, h});
    const Matrix Su = u.stationary_covariance();
    worst = 0;
    for (std::size_t i = 0; i < 6; i++)
      for (std::size_t j = 0; j < 6; j++) {
        const double want = (i < 3 && j < 3) ? kT * Kinv(i, j) : (i == j ? kT / 0.7 : 0.0);
        worst = std::max(worst, std::fabs(Su(i, j) - want));
      }
    s.check("Lyapunov's equation, underdamped: Σ = diag(k_BT K⁻¹, k_BT/m I)", worst, 1e-10);
  }
  {
    // Underdamped scalar mean: x'' + (γ/m) x' + (K/m) x = 0 from x = 1, v = 0.
    Matrix K(1);
    K(0, 0) = 4.0;
    const double m = 1.0, g = 0.6, t = 2.3;
    QuadraticLangevin u({K, {0.0}, 0.0, LangevinRegime::underdamped, 1, m, g, 0.01});
    const double a = g / (2 * m), wd = std::sqrt(4.0 / m - a * a);
    const double x = std::exp(-a * t) * (std::cos(wd * t) + a / wd * std::sin(wd * t));
    s.check("exact mean, underdamped: the damped oscillator", u.mean_at(t, {1.0, 0.0})[0] - x, 1e-12);
  }
  {
    Matrix K(2);
    K(0, 0) = 1.5, K(0, 1) = K(1, 0) = 0.5, K(1, 1) = 1.0;
    const double kT = 0.3;
    QuadraticLangevin p({K, {0.4, -0.2}, kT, LangevinRegime::overdamped, 1.0, 1, 1, 0.2});
    calx::random::Stream rng(3, 1, 0, 0);
    p.equilibrate(rng);
    const std::size_t N = 200000;
    std::vector<double> x0(N), x1(N), x01(N);
    const auto c = p.centre();
    for (std::size_t k = 0; k < N; k++) {
      p.step(rng);
      x0[k] = p.state()[0], x1[k] = p.state()[1];
      x01[k] = (x0[k] - c[0]) * (x1[k] - c[1]);
    }
    const auto m0 = batch(x0), c01 = batch(x01);
    s.check("sampling: the mean is K⁻¹f (first coordinate)", m0.mean - c[0], 4 * m0.se);
    const Matrix Kinv = calx::linalg::solve(K, Matrix::identity(2));
    s.check("sampling: the covariance is k_BT K⁻¹ (off-diagonal)", c01.mean - kT * Kinv(0, 1), 4 * c01.se);
    QuadraticLangevin u({K, {0.4, -0.2}, kT, LangevinRegime::underdamped, 1, 2.0, 0.8, 0.3});
    u.equilibrate(rng);
    std::vector<double> ke(N);
    for (std::size_t k = 0; k < N; k++) {
      u.step(rng);
      ke[k] = 0.5 * 2.0 * u.state()[2] * u.state()[2];
    }
    const auto kes = batch(ke);
    s.check("sampling: equipartition ⟨½ m v²⟩ = ½ k_BT", kes.mean - 0.5 * kT, 4 * kes.se);
  }
  {
    const Matrix K = stiffness3();
    QuadraticLangevin p({K, {0.0, 0.0, 0.0}, 0.5, LangevinRegime::underdamped, 1, 1.2, 0.5, 0.05});
    calx::random::Stream rng(4, 1, 0, 0);
    p.equilibrate(rng);
    const double e0 = p.energy();
    for (int k = 0; k < 400; k++) {
      if (k % 100 == 50) p.set_force({0.3 * k / 100.0, -0.2, 0.1 * (k / 100)});
      p.step(rng);
    }
    s.check("first law along a trajectory: ΔE = W − Q", calx::verification::relative(p.energy() - e0, p.work() - p.heat()), 1e-11);
  }
  {
    const Matrix K = stiffness3();
    const double kT = 0.5;
    const std::vector<double> f1{0.5, 0.3, -0.4};
    const Matrix Kinv = calx::linalg::solve(K, Matrix::identity(3));
    double fKf = 0;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) fKf += f1[i] * Kinv(i, j) * f1[j];
    calx::random::Stream rng(5, 1, 0, 0);
    const std::size_t runs = 40000;
    std::vector<double> heat(runs), jw(runs);
    for (std::size_t r = 0; r < runs; r++) {
      QuadraticLangevin p({K, {0.0, 0.0, 0.0}, kT, LangevinRegime::overdamped, 1.0, 1, 1, 40.0});  // one step relaxes fully
      p.equilibrate(rng);
      p.set_force(f1);
      p.step(rng);
      heat[r] = p.heat();
      jw[r] = std::exp(-p.work() / kT);
    }
    const auto hs = batch(heat), js = batch(jw);
    s.check("switch from equilibrium: mean heat over the relaxation is ½ fᵀK⁻¹f", hs.mean - 0.5 * fKf, 4 * hs.se);
    s.check("Jarzynski: ⟨e^{−W/k_BT}⟩ = e^{−ΔF/k_BT}", js.mean - std::exp(0.5 * fKf / kT), 4 * js.se);
  }
  {
    const double K = 2.0, mu = 1.0, kT = 0.6, h = 0.1;
    calx::random::Stream rng(6, 1, 0, 0);
    std::vector<double> x{0.0};
    auto grad = [&](const std::vector<double>& y, std::vector<double>& g) { g[0] = K * y[0]; };
    for (int k = 0; k < 1000; k++) euler_maruyama_overdamped(grad, x, mu, kT, h, rng);
    const std::size_t N = 400000;
    std::vector<double> x2(N);
    for (std::size_t k = 0; k < N; k++) {
      euler_maruyama_overdamped(grad, x, mu, kT, h, rng);
      x2[k] = x[0] * x[0];
    }
    const auto v = batch(x2);
    s.check("Euler–Maruyama, harmonic: variance k_BT/(K(1 − μKh/2))", v.mean - euler_maruyama_harmonic_variance(K, mu, kT, h), 4 * v.se);
  }
  {
    const double kT = 0.5, mu = 1.0;
    auto grad = [](const std::vector<double>& y, std::vector<double>& g) { g[0] = y[0] * y[0] * y[0] - y[0]; };
    auto second_moment = [&](double h, std::uint64_t seed) {
      calx::random::Stream rng(seed, 1, 0, 0);
      std::vector<double> x{1.0};
      for (int k = 0; k < 20000; k++) euler_maruyama_overdamped(grad, x, mu, kT, h, rng);
      const std::size_t N = static_cast<std::size_t>(std::llround(30000.0 / h));
      std::vector<double> x2(N);
      for (std::size_t k = 0; k < N; k++) {
        euler_maruyama_overdamped(grad, x, mu, kT, h, rng);
        x2[k] = x[0] * x[0];
      }
      return batch(x2);
    };
    const auto a = second_moment(0.02, 7), b = second_moment(0.01, 8);
    const double rich = 2 * b.mean - a.mean, se = std::sqrt(4 * b.se * b.se + a.se * a.se);
    double z = 0, zx2 = 0;
    for (int k = -60000; k <= 60000; k++) {
      const double y = k * 1e-4, w = std::exp(-(0.25 * y * y * y * y - 0.5 * y * y) / kT);
      z += w, zx2 += w * y * y;
    }
    s.check("Euler–Maruyama, double well: Richardson's ⟨x²⟩ against the Gibbs integral", rich - zx2 / z, 4 * se);
  }
  {
    Matrix K(1);
    K(0, 0) = 1.7;
    QuadraticLangevin p({K, {0.0}, 0.6, LangevinRegime::overdamped, 0.9, 1, 1, 0.2});
    const double phi = p.exact_step().propagator(0, 0), var = 0.6 / 1.7;
    const std::size_t N = 1000;
    const double closed = var / N * ((1 + phi) / (1 - phi) - 2 * phi * (1 - std::pow(phi, N)) / (N * (1 - phi) * (1 - phi)));
    const double got = time_average_covariance(p.exact_step().propagator, p.stationary_covariance(), N)(0, 0);
    s.check("time average, scalar: the AR(1) closed form (relative)", got / closed - 1, 1e-12);
  }
  {
    QuadraticLangevin p({stiffness3(), {0.0, 0.0, 0.0}, 0.3, LangevinRegime::underdamped, 1, 1.4, 0.7, 0.15});
    const Matrix P = p.exact_step().propagator, S = p.stationary_covariance();
    const std::size_t N = 60, d = P.n;
    Matrix direct(d), Pk = Matrix::identity(d);
    std::vector<Matrix> powers;
    for (std::size_t k = 0; k < N; k++) powers.push_back(Pk), Pk = Pk * P;
    for (std::size_t j = 0; j < N; j++)
      for (std::size_t k = 0; k < N; k++) {
        const Matrix c = k >= j ? powers[k - j] * S : S * transpose_of(powers[j - k]);
        for (std::size_t r = 0; r < d * d; r++) direct.a[r] += c.a[r] / double(N * N);
      }
    const Matrix got = time_average_covariance(P, S, N);
    double worst = 0, scale = 0;
    for (std::size_t r = 0; r < d * d; r++) worst = std::max(worst, std::fabs(got.a[r] - direct.a[r])), scale = std::max(scale, std::fabs(direct.a[r]));
    s.check("time average, underdamped triple: the direct double sum (relative)", worst / scale, 1e-12);
  }
  return s.done();
}

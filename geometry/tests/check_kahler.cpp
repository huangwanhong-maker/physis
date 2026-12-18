#include <physis/geometry/projective.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace pg = physis::geometry;
namespace {
using pg::Complex;
using pg::ComplexPoint;

double error(Complex a, Complex b, double scale = 1.) {
  const double dev = std::abs(a - scale*b);
  return std::isfinite(dev) ? dev : std::numeric_limits<double>::infinity();
}
template <class T, std::size_t n>
double error(const std::array<T, n>& a, const std::array<T, n>& b, double scale = 1.) {
  double dev = 0;
  for (std::size_t i = 0; i < n; i++) dev = std::max(dev, error(a[i], b[i], scale));
  return dev;
}

template <class F>
bool rejected(F f) {
  try { f(); }
  catch (const std::logic_error&) { return true; }
  return false;
}

void projective_space(calx::verification::Suite& s) {
  constexpr std::size_t n = 3;
  const pg::FubiniStudy f{1.7};
  const ComplexPoint<n> z{{{.33, -.26}, {-.15, .75}, {.31, .37}}};
  const auto k = pg::kahler_geometry(f, z);
  double d = 1.;
  for (const auto& x : z) d += std::norm(x);
  double metric = 0, connection = 0, riemann = 0, identity = 0;
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++) {
      const auto h = f.scale*((i == j ? d : 0.) - std::conj(z[i])*z[j])/(d*d);
      metric = std::max(metric, error(k.h[i][j], h));
      Complex q{};
      for (std::size_t a = 0; a < n; a++) {
        q += k.h[i][a]*k.hinv[a][j];
        const auto gamma = -std::conj((a == i ? z[j] : Complex{}) + (a == j ? z[i] : Complex{}))/d;
        connection = std::max(connection, error(k.Gamma[a][i][j], gamma));
        for (std::size_t b = 0; b < n; b++)
          riemann = std::max(riemann, error(k.Riemann[i][j][a][b],
              (k.h[i][j]*k.h[a][b] + k.h[i][b]*k.h[a][j])/f.scale));
      }
      identity = std::max(identity, error(q, i == j ? 1. : 0.));
    }
  s.check("CP3 Hermitian metric", metric, 3e-15);
  s.check("CP3 Hermitian inverse", identity, 3e-15);
  s.check("CP3 volume density", k.log_determinant - (3*std::log(f.scale) - 4*std::log(d)), 3e-15);
  s.check("CP3 Chern connection", connection, 4e-15);
  s.check("CP3 complex curvature components", riemann, 4e-15);
  s.check("CP3 Ricci form", error(k.ricci_form, k.omega, 8./f.scale), 2e-14);
  s.check("CP3 real scalar curvature", k.scalar - 48./f.scale, 7e-14);
  ComplexPoint<n> v{{{.27, -.7}, {-.43, .9}, {1., .5}}};
  s.check("CP3 holomorphic sectional curvature", pg::holomorphic_sectional_curvature(k, v) - 4./f.scale, 8e-15);
  for (auto& x : v) x *= 1e200;
  s.check("Scaling a holomorphic direction", pg::holomorphic_sectional_curvature(k, v) - 4./f.scale, 8e-15);
  const auto flat = pg::kahler_geometry([](const auto& x) {
    auto r = x[0]*x[0];
    for (std::size_t i = 1; i < x.size(); i++) r += x[i]*x[i];
    return r;
  }, z);
  s.check("Flat potential gives real identity", error(flat.metric, pg::Euclidean<6>{}(pg::real_coordinates(z))), 1e-16);
  s.check("Flat potential has vanishing complex curvature", error(flat.Riemann, {}), 1e-16);
}

void transitions(calx::verification::Suite& s) {
  const ComplexPoint<3> p{{{.9, -.18}, {-.4, .36}, {.86, .77}}};
  const auto best = pg::projective_chart(p);
  s.require("Largest component supplies automatic projective pivot", best.pivot == 2);
  double chart = 0, metric = 0, connection = 0, inverse = 0;
  for (std::size_t a = 0; a < 3; a++) {
    const auto old = pg::projective_chart(p, a);
    const auto k = pg::kahler_geometry(pg::FubiniStudy{}, old.z);
    for (std::size_t b = 0; b < 3; b++) {
      const auto t = pg::change_chart(old, b);
      const auto& J = t.jacobian;
      const auto rev = pg::change_chart(t.target, a);
      chart = std::max({chart, error(rev.target.z, old.z), error(t.target.z, pg::projective_chart(p,b).z)});
      const auto l = pg::kahler_geometry(pg::FubiniStudy{}, t.target.z);
      for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
          Complex h{}, unit{};
          for (int r = 0; r < 2; r++) {
            unit += rev.jacobian[i][r]*J[r][j];
            Complex residual = t.hessian[r][i][j];
            for (int u = 0; u < 2; u++) {
              h += l.h[r][u]*J[r][i]*std::conj(J[u][j]);
              residual -= J[r][u]*k.Gamma[u][i][j];
              for (int v = 0; v < 2; v++) residual += l.Gamma[r][u][v]*J[u][i]*J[v][j];
            }
            connection = std::max(connection, error(residual, 0.));
          }
          metric = std::max(metric, error(h, k.h[i][j]));
          inverse = std::max(inverse, error(unit, i == j ? 1. : 0.));
        }
    }
  }
  s.check("CP2 all nine chart transitions", chart, 1e-15);
  s.check("Transition Jacobians compose to identity", inverse, 2e-15);
  s.check("Fubini-Study pullback across transitions", metric, 3e-15);
  s.check("Chern connection transforms with inhomogeneous Hessian", connection, 3e-14);
  ComplexPoint<3> q{{{.7, -.1}, {-.56, .38}, {.91, .61}}};
  const auto d = pg::fubini_study_distance(p, q);
  for (auto& x : q) x *= Complex{1.2e180, -.3e180};
  s.check("Projective distance invariant under homogeneous scaling", pg::fubini_study_distance(p,q)-d, 1e-15);
  s.check("Orthogonal projective points with scale four",
          pg::fubini_study_distance(ComplexPoint<2>{1.,0.}, ComplexPoint<2>{0.,1.}, 4.) - std::numbers::pi, 1e-15);
  s.check("Tiny projective angle", pg::fubini_study_distance(ComplexPoint<2>{1.,0.},
          ComplexPoint<2>{1.,1e-12}) - 1e-12, 1e-26);
}

// A Kähler potential perturbed away from constant curvature. The real
// Levi-Civita computation follows a separate Christoffel and Riemann path.
void real_bridge(calx::verification::Suite& s) {
  const ComplexPoint<2> z{{{.3,.55}, {-.37,.7}}};
  const auto x = pg::real_coordinates(z);
  const auto K = [](const auto& u) {
    using std::cos;
    using std::exp;
    using std::sin;
    return pg::FubiniStudy{}(u) + .07*exp(u[0]*u[3]) + .03*sin(u[2]+u[1])*cos(u[3]);
  };
  const auto k = pg::kahler_geometry(K, z);
  const auto metric = pg::kahler_metric<2>(K);
  const auto real = pg::curvature(metric, x);
  const auto c = pg::levi_civita(metric, x);
  s.check("Real Kähler metric bridge", error(real.g, metric(x)), 3e-15);
  s.check("Real scalar from Levi-Civita vs complex trace", k.scalar - real.scalar, 2e-13);
  s.check("Real determinant equals squared Hermitian determinant",
          pg::determinant(real.g) - std::exp(2*k.log_determinant), 2e-15);
  double connection = 0, ricci = 0;
  for (int a = 0; a < 2; a++)
    for (int b = 0; b < 2; b++) {
      ricci = std::max({ricci, error(real.Ricci[a][b], 2.*k.Ricci[a][b].real()),
                        error(real.Ricci[a][b+2], 2.*k.Ricci[a][b].imag())});
      for (int l = 0; l < 2; l++)
        connection = std::max(connection, error(k.Gamma[l][a][b],
                                                {real.Gamma[l][a][b], real.Gamma[l+2][a][b]}));
    }
  s.check("Real and complex Ricci components", ricci, 2e-14);
  s.check("Real Levi-Civita agrees with holomorphic Chern", connection, 1e-14);
  const auto J = pg::covariant_differential<pg::Index::upper, pg::Index::lower>(c,
      []<class T>(const std::array<T, 4>&) {
        pg::Matrix<T, 4> j{};
        for (int i = 0; i < 2; i++) { j[i+2][i] = 1.; j[i][i+2] = -1.; }
        return j;
      });
  s.check("Parallel complex structure", error(J.first, {}), 5e-15);
  s.check("Parallel complex structure second derivative", error(J.second, {}), 1e-14);
  const ComplexPoint<2> v{{{.28, -.36}, {.73, .19}}};
  const auto w = pg::real_coordinates(v);
  const pg::Point<4> jw{-w[2], -w[3], w[0], w[1]};
  const auto R = pg::lowered_riemann(real);
  double section = 0;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) section += R[i][j][a][b]*w[i]*jw[j]*w[a]*jw[b];
  section /= pg::contract(real.g,w,w)*pg::contract(real.g,jw,jw);
  s.check("Holomorphic vs real sectional curvature", pg::holomorphic_sectional_curvature(k,v) - section, 2e-14);
  const auto gauge = pg::kahler_geometry([&](const auto& u) {
    // K + Re(z_0² z_1).
    return K(u) + (u[0]*u[0]-u[2]*u[2])*u[1] - 2.*u[0]*u[2]*u[3];
  }, z);
  s.check("Kähler gauge invariance", std::max({error(gauge.h,k.h), error(gauge.Gamma,k.Gamma),
                                             error(gauge.Riemann,k.Riemann)}), 2e-14);
}

// Local Eguchi-Hanson potential on C² minus the origin, scale a=1.
void models(calx::verification::Suite& s) {
  const auto EH = [](const auto& x) {
    using std::log;
    using std::sqrt;
    auto t = x[0]*x[0]+x[1]*x[1]+x[2]*x[2]+x[3]*x[3];
    auto w = sqrt(t*t+1.);
    return w + log(t/(w+1.));
  };
  double ricci = 0, det = 0, radial = 0;
  for (const auto& z : {ComplexPoint<2>{{{.8,-.32},{-.35,.4}}}, ComplexPoint<2>{1.,0.},
                        ComplexPoint<2>{{{-.45,1.65},{1.01,.1}}}}) {
    const auto k = pg::kahler_geometry(EH,z);
    const double t = std::norm(z[0])+std::norm(z[1]);
    ricci = std::max(ricci, error(k.Ricci, {}));
    det = std::max(det, std::abs(k.log_determinant));
    radial = std::max(radial, error(pg::holomorphic_sectional_curvature(k,z), 4./std::pow(1.+t*t,1.5)));
  }
  s.check("Eguchi-Hanson unit Hermitian determinant", det, 1e-14);
  s.check("Eguchi-Hanson zero Ricci tensor", ricci, 8e-14);
  s.check("Eguchi-Hanson nonzero radial holomorphic curvature", radial, 8e-14);
  const auto ball = pg::kahler_geometry([](const auto& x) {
    using std::log;
    return -log(1.-x[0]*x[0]-x[1]*x[1]-x[2]*x[2]-x[3]*x[3]);
  }, ComplexPoint<2>{{{.24,.13},{.37,-.18}}});
  s.check("Complex hyperbolic plane scalar curvature", ball.scalar + 24., 5e-14);
  s.check("Complex hyperbolic plane holomorphic sectional curvature",
          pg::holomorphic_sectional_curvature(ball, ComplexPoint<2>{{{.16,-.5},{-.83,.27}}})+4., 1e-14);
  // CP1 is covered up to measure zero by two unit discs with reciprocal
  // coordinates. Integrate their radial densities using Simpson's rule.
  constexpr int intervals = 512;
  double volume = 0, chern = 0;
  for (int i = 0; i <= intervals; i++) {
    const double r = double(i)/intervals;
    const double w = ((i == 0 || i == intervals) ? 1. : i%2 ? 4. : 2.)/(3*intervals);
    const auto cp = pg::kahler_geometry(pg::FubiniStudy{}, ComplexPoint<1>{r});
    volume += w * 4.*std::numbers::pi*r*cp.omega[0][1];
    chern += w * 2.*r*cp.ricci_form[0][1];
  }
  s.check("Integral of CP1 Kähler form", volume - std::numbers::pi, 2e-11);
  s.check("CP1 first Chern number from integrated Ricci form", chern-2., 2e-11);
}

void invalid(calx::verification::Suite& s) {
  s.require("Nonpositive potential Hessian rejected", rejected([] {
    pg::kahler_geometry([](const auto& x) { return -x[0]*x[0]; }, ComplexPoint<1>{1.});
  }));
  s.require("Invalid logarithm domain rejected", rejected([] {
    pg::kahler_geometry([](const auto& x) { using std::log; return log(x[0]); }, ComplexPoint<1>{-1.});
  }));
  s.require("Zero direction rejected", rejected([] {
    pg::holomorphic_sectional_curvature(pg::kahler_geometry(pg::FubiniStudy{}, ComplexPoint<1>{}), {});
  }));
  s.require("Invalid Fubini-Study scale rejected", rejected([] {
    pg::kahler_geometry(pg::FubiniStudy{0.}, ComplexPoint<1>{});
  }));
  s.require("Invalid projective data rejected",
    rejected([] { pg::projective_chart(ComplexPoint<2>{}); }) &&
    rejected([] { pg::projective_chart(ComplexPoint<2>{1.,0.}, 1); }) &&
    rejected([] { pg::projective_chart(ComplexPoint<2>{1.,0.}, 2); }) &&
    rejected([] { pg::projective_chart(ComplexPoint<2>{1.,std::numeric_limits<double>::infinity()}); }));
}
}  // namespace

int main() {
  calx::verification::Suite s;
  projective_space(s);
  transitions(s);
  real_bridge(s);
  models(s);
  invalid(s);
  return s.done();
}

// Isolate an entire conjugation-closed group of decay modes. No separate
// right and left eigenvectors are needed, even for a defective restriction.
#pragma once

#include <physis/quantum/relaxation.hpp>
#include <numbers>
#include <optional>

namespace physis::quantum::open::relaxation {

struct Circle {
  double center, radius;
};

struct Cluster {
  Matrix projector;
  std::size_t multiplicity;
  std::optional<double> centroid;
  double projector_norm;  // spectral norm, can exceed 1
  double clearance;       // lower estimate of min sigma_min(z I - G) along circle
  double refinement, idempotence, commutation, integer_defect;
  std::size_t nodes;
};

namespace impl {
inline double matrix_trace(const Matrix& a) {
  long double sum = 0;
  for (std::size_t i = 0; i < a.n; ++i) sum += a(i,i);
  return util::finite(double(sum));
}

// If R is an approximate inverse and ||I - A R|| < 1, then
// sigma_min(A) >= (1-||I - A R||) / ||R||. Frobenius bounds both norms.
inline double node_margin(const Matrix& g, Complex z, const Matrix& re, const Matrix& im) {
  auto a = z.real() * Matrix::identity(g.n) - g;
  auto er = Matrix::identity(g.n) - a * re + z.imag() * im;
  auto ei = a * im + z.imag() * re;
  auto residual = std::hypot(euclidean(er.a), euclidean(ei.a));
  return (1 - residual) / std::hypot(euclidean(re.a), euclidean(im.a));
}
} // namespace impl

// Midpoint trapezoid rule, combining conjugate nodes. In addition to
// convergence, require positive clearance for the whole circle. Otherwise
// two successive meshes can both miss a pole very close to the boundary.
inline Cluster cluster(const Dynamics& d, Circle contour, double tolerance = 1e-10,
                       std::size_t max_nodes = 4096) {
  if (!(tolerance > 0 && tolerance <= 1e-4 && contour.radius > 0 &&
        std::isfinite(std::abs(contour.center) + contour.radius) && max_nodes >= 32 && max_nodes <= 65536))
    throw std::invalid_argument("cluster: invalid circle, tolerance or node budget");
  const double scale = std::max(util::norm(d.generator()), std::abs(contour.center) + contour.radius);
  const double center = contour.center / scale, radius = contour.radius / scale;
  if (radius < 32 * std::numeric_limits<double>::epsilon())
    throw std::domain_error("cluster: unresolved radius");
  auto g = impl::normalized(d.generator(), scale);
  Matrix previous(g.n);
  for (std::size_t n = 16; n <= max_nodes; n *= 2) {
    Matrix p(g.n);
    double margin = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < n/2; ++k) {
      auto delta = std::polar(radius, (2*k + 1) * std::numbers::pi / n);
      auto [re,im] = util::resolvent(g, center + delta, 1., tolerance);
      margin = std::min(margin, impl::node_margin(g, center + delta, re, im));
      for (std::size_t i = 0; i < p.a.size(); ++i)
        p.a[i] += (2. / n) * (delta.real() * re.a[i] - delta.imag() * im.a[i]);
    }
    // sigma_min is 1-Lipschitz. Subtract the maximum distance to a node.
    margin -= 2 * radius * std::sin(std::numbers::pi / (2 * n));
    auto tr = impl::matrix_trace(p), rank = std::round(tr);
    double norm = std::max(1., util::norm(p));
    double diff = util::norm(p - previous) / norm, idem = util::norm(p*p - p) / norm;
    double comm = util::norm(g*p - p*g) / norm, defect = std::abs(tr - rank);
    if (n > 16 && margin > 0 && rank >= 0 && rank <= g.n &&
        std::max({diff, idem, comm, defect}) <= tolerance) {
      std::optional<double> centroid;
      if (rank > 0) centroid = util::finite(scale * (impl::matrix_trace(g*p) / rank));
      auto obliqueness = impl::singular(p).values.back();
      return {std::move(p), std::size_t(rank), centroid, obliqueness, util::finite(scale*margin),
              diff, idem, comm, defect, n};
    }
    previous = std::move(p);
  }
  throw std::runtime_error("cluster: unresolved contour or quadrature, adjust circle or node budget");
}

struct PowerProfile {
  Cluster modes;
  double scale;
  Vector norms;
  std::vector<std::size_t> ranks;
};

// For a hypothesized single pole, inspect powers of N=(G-centroid I)P.
// Ranks of N^k fall according to the Jordan chain lengths. Small splittings
// can mimic a chain at finite tolerance. Never infer *exact* multiplicity
// from this diagnostic alone.
inline PowerProfile power_profile(const Dynamics& d, Circle contour, double relative_cutoff = 1e-8,
                                  std::size_t max_power = 6) {
  detail::tolerance(relative_cutoff);
  if (!max_power || max_power > 128) throw std::invalid_argument("cluster: power count");
  auto modes = cluster(d, contour);
  if (!modes.centroid) throw std::domain_error("cluster: empty contour");
  double scale = util::norm(d.generator());
  if (!scale) scale = contour.radius;
  const auto a = impl::normalized(d.generator(), scale) -
                 (*modes.centroid / scale) * Matrix::identity(d.generator().n);
  Matrix power = modes.projector;
  Vector norms;
  std::vector<std::size_t> ranks;
  for (std::size_t k = 0; k < max_power; ++k) {
    power = a * power;
    auto values = impl::singular(power).values;
    norms.push_back(values.back());
    ranks.push_back(std::count_if(values.begin(), values.end(), [&](double s) {
      return s > modes.projector_norm * relative_cutoff;
    }));
  }
  return {std::move(modes), scale, std::move(norms), std::move(ranks)};
}

struct SignalSample {
  double total, selected, complement;
};

// Read out an entire spectral cluster without forming eigenvectors.
// The input is the difference of two preparations. Either one can be
// stationary, but a stationary state need not exist uniquely.
class ModeSignal {
  Matrix g_;
  Cluster modes_;
  double scale_;
  Vector output_, input_, selected_, complement_, moments_;

public:
  ModeSignal(const Dynamics& d, Circle window, const Operator& a, const Operator& b, const Operator& observable)
      : g_(d.generator()), modes_(cluster(d, window)), scale_(util::norm(g_)) {
    detail::state(d.model(), a);
    detail::state(d.model(), b);
    impl::hermitian(observable, d.dimension());
    if (!modes_.centroid) throw std::domain_error("signal: empty contour");
    if (!scale_) scale_ = window.radius;
    output_ = d.project(detail::remove_scalar(observable));
    input_ = d.project(a);
    util::add(input_, -1., d.project(b));
    selected_ = util::act(modes_.projector, input_);
    complement_ = input_;
    util::add(complement_, -1., selected_);
    auto z = selected_;
    auto shifted = impl::normalized(g_, scale_) - (*modes_.centroid / scale_) * Matrix::identity(g_.n);
    for (std::size_t k = 0; k < modes_.multiplicity; ++k) {
      moments_.push_back(util::dot(output_, z));
      z = util::act(shifted, z);
    }
  }

  const Cluster& modes() const { return modes_; }
  double scale() const { return scale_; }
  // Centered coefficients m_k. For a *single* pole mu the selected signal
  // is exp(mu t) sum m_k (scale t)^k/k!. For a split cluster this list only
  // gives the first derivatives at zero of exp(-mu t) times the signal.
  const Vector& moments() const { return moments_; }

  SignalSample sample(double t) const {
    auto e = impl::propagator(g_, t);
    double selected = util::dot(output_, util::act(e, selected_));
    double rest = util::dot(output_, util::act(e, complement_));
    return {util::dot(output_, util::act(e, input_)), selected, rest};
  }
};
} // namespace physis::quantum::open::relaxation

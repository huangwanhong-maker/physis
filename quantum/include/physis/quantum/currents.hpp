// Stationary jump currents in the traceless Hermitian subspace.
// Keep the ordered correlation and instantaneous shot term separate.
#pragma once

#include <physis/quantum/counting.hpp>
#include <calx/linalg/eigenvalues.hpp>
#include <calx/linalg/expm.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::open::currents {

using Matrix = calx::linalg::Matrix;
using Vector = std::vector<double>;
struct Report {
  double probability;
  Vector increments;
};
struct Background {
  double rate;
  Vector increments;
};
// Missing probability for each physical jump means no report. Entries
// of a single report are delivered together, possibly with opposite signs.
struct Detector {
  std::size_t outputs;
  std::vector<std::vector<Report>> jumps;
  std::vector<Background> background{};
};

inline Detector counters(std::span<const double> efficiencies) {
  const auto n = efficiencies.size();
  if (!n || n > 1024) throw std::invalid_argument("expected 1 to 1024 jump counters");
  Detector d{n, {}};
  for (std::size_t j = 0; j < n; ++j) {
    if (!(efficiencies[j] >= 0 && efficiencies[j] <= 1)) throw std::invalid_argument("invalid efficiency");
    Vector value(n);
    value[j] = 1;
    d.jumps.push_back({{efficiencies[j], std::move(value)}});
  }
  return d;
}

namespace impl {
inline double finite(double v) {
  if (!std::isfinite(v)) throw std::range_error("currents: nonfinite result");
  return v;
}
inline double norm(const Matrix& g) {
  for (auto x : g.a)
    finite(x);
  return finite(calx::linalg::norm1(g));
}
inline double dot(std::span<const double> a, std::span<const double> b) {
  long double sum = 0;
  for (std::size_t i = 0; i < a.size(); ++i)
    sum += static_cast<long double>(a[i]) * b[i];
  return finite(double(sum));
}
inline Vector act(const Matrix& a, const Vector& b) {
  Vector result(a.n);
  for (std::size_t i = 0; i < a.n; ++i)
    result[i] = dot(std::span(a.a).subspan(i * a.n, a.n), b);
  return result;
}
inline void add(Vector& dst, double scale, const Vector& x) {
  for (std::size_t i = 0; i < x.size(); ++i)
    dst[i] = finite(std::fma(scale, x[i], dst[i]));
}
inline void check(const Detector& d, std::size_t count) {
  if (d.jumps.size() != count || !d.outputs || d.outputs > 1024)
    throw std::invalid_argument("currents: detector dimensions");
  auto increments = [&](const Vector& value) {
    if (value.size() != d.outputs || !std::all_of(value.begin(), value.end(), [](double x) { return std::isfinite(x); }))
      throw std::invalid_argument("currents: invalid mark");
  };
  for (const auto& channel : d.jumps) {
    long double total = 0;
    for (const auto& mark : channel) {
      increments(mark.increments);
      if (!(mark.probability >= 0 && mark.probability <= 1)) throw std::invalid_argument("currents: invalid probability");
      total += mark.probability;
    }
    if (total > 1 + 8 * std::numeric_limits<double>::epsilon())
      throw std::invalid_argument("currents: reports exceed jump probability");
  }
  for (const auto& dark : d.background) {
    increments(dark.increments);
    if (!(dark.rate >= 0 && std::isfinite(dark.rate))) throw std::invalid_argument("currents: invalid background rate");
  }
}

inline Basis traceless(std::size_t d) {
  Basis basis;
  basis.reserve(detail::liouville_order(d) - 1);
  for (std::size_t i = 1; i < d; ++i) {
    Operator diagonal(d);
    double w = 1 / std::sqrt(double(i * (i + 1)));
    for (std::size_t j = 0; j < i; ++j)
      diagonal(j, j) = w;
    diagonal(i, i) = -double(i) * w;
    basis.push_back(std::move(diagonal));
    for (std::size_t j = 0; j < i; ++j)
      for (auto v : {Complex{1}, Complex{0, 1}}) {
        Operator x(d);
        x(i, j) = v / std::sqrt(2.);
        x(j, i) = std::conj(x(i, j));
        basis.push_back(std::move(x));
      }
  }
  return basis;
}

// The inverse is dimensionless. Check both products before using it
// for repeated right hand sides (and for the zero-frequency Poisson solve).
inline Matrix inverse(const Matrix& a, double tolerance) {
  if (!a.n) return {};
  auto x = calx::linalg::inverse(a);
  auto condition = finite(norm(x) * norm(a));
  if (condition * std::numeric_limits<double>::epsilon() > tolerance)
    throw std::runtime_error("currents: ill-conditioned resolvent");
  const auto id = Matrix::identity(a.n);
  if (std::max(norm(a * x - id), norm(x * a - id)) > 8 * tolerance)
    throw std::runtime_error("currents: resolvent residual too large");
  return x;
}

inline std::pair<Matrix, Matrix> resolvent(const Matrix& g, Complex z, double scale, double tol) {
  const auto n = g.n;
  Matrix re(n), im(n);
  if (!n) return {re, im};
  Matrix a(2 * n);
  for (std::size_t i = 0; i < n; ++i) {
    a(i, i + n) = -z.imag() / scale;
    a(i + n, i) = z.imag() / scale;
    for (std::size_t j = 0; j < n; ++j)
      a(i, j) = a(i + n, j + n) = (i == j ? z.real() / scale : 0.) - g(i, j) / scale;
  }
  const auto x = inverse(a, tol);
  if (norm(x) * std::numeric_limits<double>::epsilon() > tol)
    throw std::runtime_error("currents: frequency too close to pole");
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      re(i, j) = finite(x(i, j) / scale);
      im(i, j) = finite(x(i + n, j) / scale);
    }
  return {std::move(re), std::move(im)};
}

struct Exposure {
  Matrix evolution, integral, triangular; // exp(Gt), ∫exp(Gs) ds, ∫(t-s) exp(Gs) ds / t
};

inline Exposure exposure(const Matrix& g, double t) {
  detail::duration(t);
  const auto n = g.n;
  if (!t || !n) return {Matrix::identity(n), Matrix(n), Matrix(n)};
  double size = norm(g);
  double step = t;
  while (step > .5 / size)
    step *= .5;
  if (!(step > 0)) throw std::range_error("currents: time scale underflow");
  // On a short dimensionless step, the two upper blocks yield phi_1
  // and phi_2 without subtracting nearly equal matrices or dividing by G.
  Matrix block(3 * n);
  for (std::size_t i = 0; i < n; ++i) {
    block(i, i + n) = block(i + n, i + 2 * n) = 1.;
    for (std::size_t j = 0; j < n; ++j)
      block(i, j) = step * g(i, j);
  }
  const auto e = calx::linalg::expm(block);
  Matrix p(n), f(n), k(n);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) {
      p(i, j) = e(i, j);
      f(i, j) = step * e(i, n + j);
      k(i, j) = step * e(i, 2 * n + j);
    }
  while (step < t) {
    if (!std::isfinite(2 * step) || 2 * step > t) throw std::range_error("currents: time scale outside doubling range");
    // K(2t)=2K(t)+F(t)^2 before dividing K by interval length.
    auto average = f;
    for (auto& v : average.a)
      v /= step;
    k = k + .5 * (average * f);
    f = f + p * f;
    p = p * p;
    step *= 2;
  }
  norm(p);
  norm(f);
  norm(k);
  return {std::move(p), std::move(f), std::move(k)};
}
} // namespace impl

struct Relaxation {
  Operator steady;
  double residual = 0;
  std::vector<Complex> poles; // on the traceless subspace, multiplicities retained
  double gap = std::numeric_limits<double>::infinity();
  double condition = 1;
};

class Monitor {
  // Blocks of a single recycling map J in coordinates (trace, rho-tr(rho)*steady).
  struct Blocks {
    double rate;
    Vector read, prepare;
    Matrix transfer;
  };
  Detector detector_;
  Relaxation relaxation_;
  double tol_, scale_ = 1;
  Matrix g_, poisson_, shot_;
  Vector mean_;
  std::vector<Blocks> events_;
  std::vector<Vector> read_, prepare_;

  void steady(const Lindbladian& l, const Basis& basis) {
    const auto n = basis.size();
    auto rho = (1. / l.n) * Operator::identity(l.n);
    if (n) {
      for (std::size_t j = 0; j < n; ++j) {
        const auto y = l.apply(basis[j]);
        detail::check(y, l.n);
        for (std::size_t i = 0; i < n; ++i)
          g_(i, j) = detail::inner(basis[i], y);
      }
      scale_ = impl::norm(g_);
      if (!(scale_ > 0)) throw std::invalid_argument("currents: no mixing dynamics");
      auto a = g_;
      for (auto& v : a.a)
        v /= scale_;
      const auto spectrum = calx::linalg::eigenvalues(a);
      for (auto z : spectrum) {
        if (!(z.real() < -tol_ && std::isfinite(std::abs(z))))
          throw std::invalid_argument("currents: unresolved or nondecaying mode");
        const auto pole = z * scale_;
        if (!(pole.real() < 0 && std::isfinite(std::abs(pole)))) throw std::range_error("currents: pole scale");
        relaxation_.poles.push_back(pole);
        relaxation_.gap = std::min(relaxation_.gap, -pole.real());
      }
      poisson_ = impl::inverse(-1. * a, tol_);
      relaxation_.condition = impl::norm(poisson_);
      const auto source = l.apply(rho);
      Vector b(n);
      for (std::size_t i = 0; i < n; ++i)
        b[i] = impl::finite(detail::inner(basis[i], source) / scale_);
      const auto x = impl::act(poisson_, b);
      for (std::size_t i = 0; i < n; ++i)
        detail::add(rho, x[i], basis[i]);
    }
    detail::state(l, rho);
    relaxation_.residual = detail::norm(l.apply(rho));
    if (relaxation_.residual / scale_ > tol_) throw std::runtime_error("currents: stationary residual too large");
    relaxation_.steady = std::move(rho);
  }

  void observe(const Lindbladian& l, const Basis& basis) {
    const auto n = basis.size(), o = detector_.outputs;
    mean_.resize(o);
    read_.resize(o, Vector(n));
    prepare_.resize(o, Vector(n));
    const auto& rho = relaxation_.steady;
    auto update = [&](double rate, const Vector& increment) {
      for (std::size_t a = 0; a < o; ++a) {
        const auto f = impl::finite(rate * increment[a]);
        mean_[a] = impl::finite(mean_[a] + f);
        for (std::size_t b = 0; b <= a; ++b) {
          const auto v = impl::finite(std::fma(f, increment[b], shot_(a, b)));
          shot_(a, b) = v;
          shot_(b, a) = v;
        }
      }
    };
    for (const auto& event : detector_.background)
      update(event.rate, event.increments);
    for (std::size_t j = 0; j < l.jumps.size(); ++j) {
      const auto& jump = l.jumps[j];
      const auto adjoint = dagger(jump);
      auto first = jump * rho * adjoint;
      auto rate = impl::finite(trace(first).real());
      if (rate < 0) {
        // A pure dark state can leave a roundoff-sized negative
        // population after the traceless stationary solve. Test the
        // entire recycling term against the input scale of J rho J†.
        const double size = detail::norm(jump);
        const double roundoff = 32 * l.n * std::numeric_limits<double>::epsilon() * size * size;
        if (detail::norm(first) > roundoff) throw std::runtime_error("currents: negative jump rate");
        first = Operator(l.n);
        rate = 0;
      }
      Blocks entry{rate, Vector(n), Vector(n), Matrix(n)};
      detail::add(first, -rate, rho);
      for (std::size_t a = 0; a < n; ++a) {
        entry.prepare[a] = impl::finite(detail::inner(basis[a], first));
        auto column = jump * basis[a] * adjoint;
        entry.read[a] = impl::finite(trace(column).real());
        detail::add(column, -entry.read[a], rho);
        for (std::size_t b = 0; b < n; ++b)
          entry.transfer(b, a) = impl::finite(detail::inner(basis[b], column));
      }
      for (const auto& mark : detector_.jumps[j]) {
        update(mark.probability * rate, mark.increments);
        for (std::size_t a = 0; a < o; ++a) {
          const double weight = mark.probability * mark.increments[a];
          impl::add(read_[a], weight, entry.read);
          impl::add(prepare_[a], weight, entry.prepare);
        }
      }
      events_.push_back(std::move(entry));
    }
  }

  // A map B, where a column of B is the state change conditional on a
  // recorded jump and a row of A gives a rate on a traceless input.
  Matrix ordered(const Matrix& map) const {
    const auto o = mean_.size();
    Matrix result(o);
    for (std::size_t j = 0; j < o; ++j) {
      auto x = impl::act(map, prepare_[j]);
      for (std::size_t i = 0; i < o; ++i)
        result(i, j) = impl::dot(read_[i], x);
    }
    return result;
  }

  Operator combine(const Matrix& direct, const Matrix& re, const Matrix& im) const {
    const auto x = ordered(re), y = ordered(im);
    Operator result(mean_.size());
    for (std::size_t i = 0; i < result.n; ++i)
      for (std::size_t j = 0; j < result.n; ++j)
        result(i, j) = {impl::finite(direct(i, j) + (x(i, j) + x(j, i))), impl::finite(y(i, j) - y(j, i))};
    return result;
  }

public:
  Monitor(const Lindbladian& l, Detector detector, double tolerance = 1e-8)
      : detector_(std::move(detector)), tol_(tolerance) {
    if (!(tol_ >= 64 * std::numeric_limits<double>::epsilon() && tol_ <= 1.e-3))
      throw std::invalid_argument("currents: invalid tolerance");
    detail::model(l, 1e-11);
    detail::liouville_order(l.n, 3);
    impl::check(detector_, l.jumps.size());
    const auto basis = impl::traceless(l.n);
    g_ = Matrix(basis.size());
    shot_ = Matrix(detector_.outputs);
    steady(l, basis);
    observe(l, basis);
  }
  const Relaxation& dynamics() const { return relaxation_; }
  const Vector& mean() const { return mean_; }
  const Matrix& shot() const { return shot_; }

  // Entry (a,b) measures output a later, output b earlier. At zero
  // return the right-hand limit, excluding coincident shot noise.
  Matrix correlation(double delay) const {
    detail::duration(delay);
    if (!g_.n) return Matrix(mean_.size());
    auto argument = delay * g_;
    impl::norm(argument);
    const auto p = calx::linalg::expm(argument);
    impl::norm(p);
    return ordered(p);
  }

  // Two-sided Fourier transform with exp(-i omega t). Includes shot noise.
  Operator spectrum(double omega) const {
    impl::finite(omega);
    if (omega == 0) {
      auto re = poisson_;
      for (auto& v : re.a)
        v = impl::finite(v / scale_);
      return combine(shot_, re, Matrix(g_.n));
    }
    const auto [re, im] = impl::resolvent(g_, {0., omega}, std::max(scale_, std::abs(omega)), tol_);
    return combine(shot_, re, im);
  }

  // Discrete-time spectrum of a sequence of identical, nonoverlapping
  // exposures. Phase is angular frequency in radians per gate period.
  Operator gate_spectrum(double width, double period, double phase) const {
    if (!(period >= width && width > 0 && std::isfinite(period) && std::abs(phase) <= std::numbers::pi))
      throw std::invalid_argument("currents: invalid duration, cadence or discrete frequency");
    if (width == period && phase == 0) {
      auto result = width * spectrum(0);
      detail::check(result, result.n);
      return result;
    }
    const auto first = impl::exposure(g_, width), gap = impl::exposure(g_, period - width);
    const auto shift = first.evolution * gap.evolution;
    const auto bridge = first.integral * gap.evolution * first.integral;
    const Complex z = std::abs(phase) == std::numbers::pi ? Complex(-1) : std::polar(1., phase);
    const auto [re, im] = impl::resolvent(shift, z, 1., tol_);
    return combine(covariance(width), re * bridge, im * bridge);
  }

  // Covariance of totals over a common interval.
  Matrix covariance(double duration) const {
    auto k = ordered(impl::exposure(g_, duration).triangular);
    Matrix result(mean_.size());
    for (std::size_t i = 0; i < result.n; ++i)
      for (std::size_t j = 0; j < result.n; ++j)
        result(i, j) = impl::finite(duration * (shot_(i, j) + (k(i, j) + k(j, i))));
    return result;
  }

  // Later totals (rows) and earlier totals (columns) over disjoint gates.
  Matrix between(double first, double gap, double last) const {
    const auto early = impl::exposure(g_, first);
    const auto later = impl::exposure(g_, last);
    detail::duration(gap);
    if (!g_.n) return Matrix(mean_.size());
    auto g = gap * g_;
    impl::norm(g);
    return ordered(later.integral * calx::linalg::expm(g) * early.integral);
  }

  // Asymptotic cumulants per time of a scalar projection. Differentiate
  // the tilted eigenvalue through order eight at the physical generator.
  Vector cumulants(std::span<const double> weights, unsigned order) const {
    if (weights.size() != mean_.size() || !order || order > 8)
      throw std::invalid_argument("currents: invalid projection or cumulant order");
    for (auto w : weights)
      impl::finite(w);
    const auto n = g_.n;
    std::vector<Vector> marks(order + 1, Vector(events_.size()));
    Vector dark(order + 1);
    auto accumulate = [&](auto& output, double mass, const Vector& value) {
      if (!mass) return;
      const double z = impl::dot(weights, value);
      for (unsigned k = 1; k <= order; ++k) {
        mass = impl::finite(mass * z);
        output(k) = impl::finite(output(k) + mass);
      }
    };
    for (std::size_t j = 0; j < events_.size(); ++j) {
      auto moment = [&](unsigned k) -> double& { return marks[k][j]; };
      for (auto& m : detector_.jumps[j])
        accumulate(moment, m.probability, m.increments);
    }
    auto background = [&](unsigned k) -> double& { return dark[k]; };
    for (auto& m : detector_.background)
      accumulate(background, m.rate, m.increments);
    std::vector<Vector> derivative(order, Vector(n));
    Vector result(order);
    for (unsigned k = 1; k <= order; ++k) {
      Vector source(n);
      long double rate = 0;
      unsigned choose = 1;
      for (unsigned r = 1; r <= k; ++r) {
        choose = choose * (k + 1 - r) / r;
        const auto& previous = derivative[k - r];
        for (std::size_t j = 0; j < events_.size(); ++j) {
          const double factor = choose * marks[r][j];
          if (!factor) continue;
          const auto& event = events_[j];
          const double value = k == r ? event.rate : impl::dot(event.read, previous);
          rate += static_cast<long double>(factor) * value;
          if (k < order) {
            if (k == r)
              impl::add(source, factor, event.prepare);
            else
              impl::add(source, factor, impl::act(event.transfer, previous));
          }
        }
        if (r < k && k < order) impl::add(source, -double(choose) * result[r - 1], previous);
      }
      result[k - 1] = impl::finite(double(rate));
      if (k < order) {
        for (auto& v : source)
          v = impl::finite(v / scale_);
        derivative[k] = impl::act(poisson_, source);
      }
    }
    // Independent compound Poisson backgrounds shift only the eigenvalue.
    for (unsigned k = 1; k <= order; ++k)
      result[k - 1] = impl::finite(result[k - 1] + dark[k]);
    return result;
  }
};
} // namespace physis::quantum::open::currents

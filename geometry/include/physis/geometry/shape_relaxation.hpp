// Geometric optimization on closed, fixed-connectivity meshes. The
// metric preconditions descent. Time here is an optimization parameter.
#pragma once

#include <physis/geometry/bending.hpp>
#include <physis/geometry/surface_factor.hpp>

#include <optional>

namespace physis::geometry {

// G=(M+l^2 K) M^{-1} (M+l^2 K), where K is the positive cotangent
// stiffness. A band factor is shared by all coordinates and right sides.
class ShapeMetric {
  std::vector<double> mass_;
  surface_detail::Factor factor_;

public:
  ShapeMetric(const SurfaceGeometry& g, double length, std::size_t max_band_entries = 8000000) : mass_(g.mass()) {
    if (!(length >= 0 && std::isfinite(length))) throw std::invalid_argument("shape metric: invalid length");
    std::vector<surface_detail::Entry> entries;
    for (std::size_t i = 0; i < g.size(); ++i)
      entries.push_back({i, i, mass_[i]});
    if (length > 0)
      for (const auto& e : g.edges()) {
        auto [i, j] = e.ends;
        double w = bending_detail::checked(length * length * e.weight);
        entries.push_back({i, i, w});
        entries.push_back({j, j, w});
        entries.push_back({i, j, -w});
      }
    factor_ = surface_detail::Factor(g.size(), entries, max_band_entries);
  }

  ShapeField inverse(std::span<const Vec3> f) const {
    bending_detail::check(f, mass_.size());
    ShapeField out(f.size());
    std::vector<double> b(f.size());
    for (std::size_t d = 0; d < 3; ++d) {
      for (std::size_t i = 0; i < f.size(); ++i)
        b[i] = f[i][d];
      auto y = factor_.solve(b);
      for (std::size_t i = 0; i < f.size(); ++i)
        y[i] *= mass_[i];
      auto z = factor_.solve(y);
      for (std::size_t i = 0; i < f.size(); ++i)
        out[i][d] = z[i];
    }
    return out;
  }
};

struct ShapeConstraints {
  bool area = true;
  bool volume = true;
  double rank_tolerance = 1e-10; // normalized constraint Gram determinant
};

struct ShapeDirection {
  ShapeField velocity;
  double area_multiplier = 0, volume_multiplier = 0; // L=E + lambda_A A + lambda_V V
  double slope = 0;
  double projected_norm = 0;
  double full_norm = 0;
  bool dependent = false;
};

namespace bending_detail {
inline void axpy(ShapeField& a, double factor, std::span<const Vec3> b) {
  for (std::size_t i = 0; i < a.size(); ++i)
    a[i] = a[i] + factor * b[i];
}

struct NormalSpace {
  ShapeConstraints constraints;
  std::array<ShapeField, 2> normal, dual;
  std::array<double, 2> length{1, 1};
  bool dependent = false;

  NormalSpace(const BendingSurface& s, const ShapeMetric& metric, ShapeConstraints c) : constraints(c) {
    if (!(c.rank_tolerance > 0 && c.rank_tolerance < 1)) throw std::invalid_argument("shape: invalid rank tolerance");
    if (c.area) normal[0] = s.area_gradient();
    if (c.volume) normal[1] = s.volume_gradient();
    for (std::size_t j = 0; j < 2; ++j)
      if (!normal[j].empty()) {
        dual[j] = metric.inverse(normal[j]);
        length[j] = std::sqrt(std::max(0., shape_pairing(normal[j], dual[j])));
        if (!(length[j] > 0)) {
          dependent = true;
          return;
        }
        for (auto* v : {&normal[j], &dual[j]})
          for (auto& x : *v)
            x = (1 / length[j]) * x;
      }
    dependent = !solve(normal, {0, 0}).has_value();
  }

  // Rows and columns are independently scaled by the initial dual norms.
  // During restoration, evaluate the rows at the current trial shape.
  std::optional<std::array<double, 2>> solve(const std::array<ShapeField, 2>& rows, std::array<double, 2> rhs) const {
    std::array<std::array<double, 2>, 2> m{{{1, 0}, {0, 1}}};
    for (std::size_t i = 0; i < 2; ++i)
      if (!normal[i].empty())
        for (std::size_t j = 0; j < 2; ++j)
          if (!normal[j].empty()) m[i][j] = shape_pairing(rows[i], dual[j]);
    double a = m[0][0] * m[1][1], b = m[0][1] * m[1][0], det = a - b;
    if (!(std::abs(det) > constraints.rank_tolerance * std::max({1., std::abs(a), std::abs(b)}))) return std::nullopt;
    return std::array{checked((rhs[0] * m[1][1] - rhs[1] * m[0][1]) / det),
                      checked((rhs[1] * m[0][0] - rhs[0] * m[1][0]) / det)};
  }

  ShapeDirection project(const ShapeMetric& metric, std::span<const Vec3> gradient) const {
    ShapeDirection out;
    out.dependent = dependent;
    if (dependent) return out;
    auto z = metric.inverse(gradient);
    out.full_norm = std::sqrt(std::max(0., shape_pairing(gradient, z)));
    ShapeField residual(gradient.begin(), gradient.end());
    // Project twice to suppress residual tangency error in a nearly
    // dependent pair. Update the covector and vector together.
    for (int pass = 0; pass < 2; ++pass) {
      std::array<double, 2> rhs{};
      for (std::size_t j = 0; j < 2; ++j)
        if (!normal[j].empty()) rhs[j] = shape_pairing(normal[j], z);
      auto coeff = solve(normal, rhs).value();
      out.area_multiplier -= coeff[0] / length[0];
      out.volume_multiplier -= coeff[1] / length[1];
      for (std::size_t j = 0; j < 2; ++j)
        if (!normal[j].empty()) {
          axpy(z, -coeff[j], dual[j]);
          axpy(residual, -coeff[j], normal[j]);
        }
    }
    out.projected_norm = std::sqrt(std::max(0., shape_pairing(residual, z)));
    for (auto& x : z)
      x = -x;
    out.slope = shape_pairing(gradient, z);
    out.velocity = std::move(z);
    return out;
  }
};
} // namespace bending_detail

inline ShapeDirection projected_descent(const BendingSurface& s, std::span<const Vec3> gradient, const ShapeMetric& metric,
                                        ShapeConstraints constraints = {}) {
  bending_detail::check(gradient, s.surface().size());
  return bending_detail::NormalSpace(s, metric, constraints).project(metric, gradient);
}

struct RelaxationOptions {
  ShapeConstraints preserve{};
  double smoothing_length = .1;
  double initial_step = .1;
  double gradient_tolerance = 1e-9;
  double constraint_tolerance = 1e-11;
  double max_edge_fraction = .25; // maximum tentative displacement in shortest-edge units
  double min_area_ratio = .1;     // relative to each original triangle
  std::size_t max_steps = 30, max_backtracks = 18, max_corrections = 8;
  std::size_t max_band_entries = 8000000;
};

enum class RelaxationStatus { stationary, dependent_constraints, step_limit, line_search_failed };

struct ShapeStep {
  double energy, area, volume;
  double step, slope, projected_norm;
  std::size_t backtracks, corrections;
};

struct ShapeRelaxation {
  BendingSurface final;
  std::vector<ShapeStep> history; // initial row then accepted states
  RelaxationStatus status = RelaxationStatus::step_limit;
};

namespace bending_detail {
inline void check(RelaxationOptions o) {
  for (double a : {o.initial_step, o.constraint_tolerance, o.max_edge_fraction, o.min_area_ratio})
    if (!(a > 0 && std::isfinite(a))) throw std::invalid_argument("shape: expected positive controls");
  if (!(o.min_area_ratio <= 1 && o.max_edge_fraction < 1 && o.constraint_tolerance < 1 && o.gradient_tolerance >= 0 &&
        std::isfinite(o.gradient_tolerance) && o.smoothing_length >= 0 && std::isfinite(o.smoothing_length) &&
        o.preserve.rank_tolerance > 0 && o.preserve.rank_tolerance < 1))
    throw std::invalid_argument("shape: invalid control range");
}

inline bool acceptable(const BendingSurface& old, const BendingSurface& trial, std::span<const double> original_area,
                       double min_area_ratio) {
  const auto& f = trial.surface().faces();
  for (std::size_t i = 0; i < f.size(); ++i)
    if (f[i].area < min_area_ratio * original_area[i] || dot(f[i].normal, old.surface().faces()[i].normal) <= 0)
      return false;
  for (std::size_t i = 0; i < trial.hinges().size(); ++i)
    if (std::abs(old.hinges()[i].angle - trial.hinges()[i].angle) >= std::numbers::pi) return false;
  return true;
}

// Newton corrections along the fixed initial constraint normals.
// Invalid trial geometries are reported to the outer line search.
inline std::optional<BendingSurface> restore(const BendingSurface& old, const NormalSpace& constraints,
                                             std::span<const Vec3> d, double step, std::span<const double> original_area,
                                             double area, double volume, RelaxationOptions o, std::size_t& corrections) {
  auto mesh = old.surface().mesh();
  axpy(mesh.points, step, d);
  for (corrections = 0;; ++corrections) {
    BendingSurface trial(mesh, old.dual_area());
    if (!acceptable(old, trial, original_area, o.min_area_ratio)) return std::nullopt;
    double da = o.preserve.area ? area - trial.measures().area : 0;
    double dv = o.preserve.volume ? volume - trial.measures().volume : 0;
    double vscale = area * std::sqrt(area) / (6 * std::sqrt(std::numbers::pi));
    if (std::abs(da) <= o.constraint_tolerance * area && std::abs(dv) <= o.constraint_tolerance * vscale) return trial;
    if (corrections >= o.max_corrections) return std::nullopt;
    std::array<ShapeField, 2> rows;
    if (o.preserve.area) rows[0] = trial.area_gradient();
    if (o.preserve.volume) rows[1] = trial.volume_gradient();
    for (std::size_t j = 0; j < 2; ++j)
      for (auto& x : rows[j])
        x = (1 / constraints.length[j]) * x;
    auto alpha = constraints.solve(rows, {da / constraints.length[0], dv / constraints.length[1]});
    if (!alpha) return std::nullopt;
    for (std::size_t j = 0; j < 2; ++j)
      if (!rows[j].empty()) axpy(mesh.points, (*alpha)[j], constraints.dual[j]);
  }
}
} // namespace bending_detail

inline ShapeRelaxation relax_bending(BendingSurface initial, Helfrich law = {}, RelaxationOptions options = {}) {
  bending_detail::check(options);
  bending_detail::check(law);
  double area = initial.measures().area, volume = initial.measures().volume;
  std::vector<double> areas;
  for (const auto& f : initial.surface().faces())
    areas.push_back(f.area);
  ShapeRelaxation result{std::move(initial), {}};
  auto& s = result.final;
  result.history.push_back({s.energy(law), area, volume, 0, 0, 0, 0, 0});
  for (std::size_t it = 0; it < options.max_steps; ++it) {
    ShapeMetric metric(s.surface(), options.smoothing_length, options.max_band_entries);
    bending_detail::NormalSpace constraints(s, metric, options.preserve);
    auto d = constraints.project(metric, s.variation(law).gradient);
    if (d.dependent) {
      result.status = RelaxationStatus::dependent_constraints;
      break;
    }
    if (d.projected_norm <= options.gradient_tolerance * std::max(1., d.full_norm)) {
      result.status = RelaxationStatus::stationary;
      break;
    }
    double step = options.initial_step;
    for (const auto& e : s.hinges()) {
      double speed = std::max(norm(d.velocity[e.vertices[0]]), norm(d.velocity[e.vertices[1]]));
      if (speed > 0) step = std::min(step, options.max_edge_fraction * e.length / speed);
    }
    bool accepted = false;
    for (std::size_t trial = 0; step > 0 && d.slope < 0; ++trial) {
      std::size_t corrections = 0;
      try {
        auto candidate =
            bending_detail::restore(s, constraints, d.velocity, step, areas, area, volume, options, corrections);
        if (candidate) {
          auto energy = candidate->energy(law);
          double current = result.history.back().energy;
          if (energy < current && energy <= current + 1e-4 * step * d.slope) {
            result.history.push_back({energy, candidate->measures().area, candidate->measures().volume, step, d.slope,
                                      d.projected_norm, trial, corrections});
            s = std::move(*candidate);
            accepted = true;
            break;
          }
        }
      } catch (const std::domain_error&) {
        // An unresolved triangle or hinge can require a smaller displacement.
      } catch (const std::overflow_error&) {
        // Reject a nonrepresentable candidate without changing the current state.
      }
      if (trial >= options.max_backtracks) break;
      step *= .5;
    }
    if (!accepted) {
      result.status = RelaxationStatus::line_search_failed;
      break;
    }
  }
  return result;
}

} // namespace physis::geometry

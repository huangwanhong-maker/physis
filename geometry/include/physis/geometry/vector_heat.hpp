// Intrinsic diffusion and parallel transport on oriented triangle meshes.
// See vector_heat.md for the tangent charts and the boundary convention.
#pragma once

#include "surface_geometry.hpp"
#include "surface_factor.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry {

class VectorHeat {
public:
  using Tangent = std::complex<double>;
  using Field = std::vector<Tangent>;
  struct Source {
    std::size_t vertex;
    Tangent vector; // Ordinary vector in the local tangent chart, before encoding.
    double weight = 1;
  };
  enum class Status { resolved, zero, unseeded, underflow, cancellation };
  struct Sample {
    Status status;
    Tangent value; // Encoded for the chosen rotational symmetry. NaN if unresolved.
    double magnitude, coherence, support;
    bool defined() const { return status == Status::resolved || status == Status::zero; }
  };

  // Gauge is the rotation (radians) of each reference axis, counterclockwise.
  // Symmetry n represents the same direction after rotation by 2 pi/n.
  explicit VectorHeat(SurfaceGeometry surface, double time_scale = 1, unsigned symmetry = 1,
                      std::span<const double> gauge = {}, std::size_t max_band_entries = 8000000)
      : surface_(std::move(surface)), symmetry_(symmetry) {
    const auto n = surface_.size();
    if (!n || !symmetry || (!gauge.empty() && gauge.size() != n) || !(std::isfinite(time_scale) && time_scale > 0))
      throw std::invalid_argument("vector heat: invalid chart or scale");
    if (n > max_band_entries / 2) throw std::length_error("vector heat: band budget");
    for (auto angle : gauge)
      if (!std::isfinite(angle)) throw std::invalid_argument("vector heat: nonfinite gauge");
    make_charts(gauge);
    assemble(time_scale, max_band_entries);
  }

  const SurfaceGeometry& surface() const { return surface_; }
  unsigned symmetry() const { return symmetry_; }
  const std::vector<double>& times() const { return times_; }
  std::size_t reference_neighbor(std::size_t vertex) const { return reference_.at(vertex); }

  // Outgoing edge as a unit vector, without n-fold encoding.
  Tangent direction(std::size_t i, std::size_t j) const { return charts_.at(i).at(j); }
  Tangent encode(Tangent v) const {
    validate(v);
    return power(v);
  }
  Tangent representative(Tangent encoded) const {
    validate(encoded);
    return std::polar(std::abs(encoded), std::arg(encoded) / symmetry_);
  }
  // Complex multiplier taking encoded coordinates from i to j.
  Tangent rotation(std::size_t i, std::size_t j) const { return power(-direction(j, i) * std::conj(direction(i, j))); }

  Tangent along(std::span<const std::size_t> path, Tangent encoded) const {
    if (path.empty() || path.front() >= surface_.size()) throw std::invalid_argument("vector heat: invalid path");
    validate(encoded);
    for (std::size_t k = 1; k < path.size(); ++k)
      encoded *= rotation(path[k - 1], path[k]);
    return encoded;
  }

  // Positive integrated connection Laplacian. Its quadratic form is the
  // cotangent-weighted sum of squared discrepancies across unoriented edges.
  Field stiffness(std::span<const Tangent> encoded) const {
    check(encoded);
    Field out(surface_.size());
    for (const auto& edge : connections_) {
      const auto [i, j, w, r] = edge;
      const auto difference = encoded[j] - r * encoded[i];
      out[j] += w * difference;
      out[i] -= w * std::conj(r) * difference;
    }
    check(out);
    return out;
  }

  // A backward Euler step for an encoded *nodal field*, with M on the RHS.
  Field diffuse(std::span<const Tangent> encoded) const {
    check(encoded);
    Field rhs(encoded.begin(), encoded.end());
    for (std::size_t i = 0; i < rhs.size(); ++i)
      rhs[i] *= surface_.mass()[i];
    return solve(rhs);
  }

  // Point sources carry integrated weights (no extra area factor). The two
  // scalar solves determine magnitude, the connection solve gives direction.
  std::vector<Sample> extend(std::span<const Source> sources, double cancellation_tolerance = 1e-10) const {
    if (sources.empty() || !(cancellation_tolerance >= 0 && cancellation_tolerance < 1))
      throw std::invalid_argument("vector heat: invalid source set or cancellation threshold");
    const auto n = surface_.size();
    std::vector<double> impulse(n), amount(n);
    std::vector<bool> seeded(surface_.components()), nonzero(surface_.components());
    Field initial(n);
    for (const auto& [i, v, w] : sources) {
      if (i >= n || impulse[i] != 0 || !(w > 0 && std::isfinite(w)))
        throw std::invalid_argument("vector heat: invalid or duplicate source");
      const auto component = surface_.component()[i];
      seeded[component] = true;
      impulse[i] = w;
      initial[i] = w * encode(v);
      amount[i] = w * std::abs(v);
      if (v != Tangent{}) {
        if (!(amount[i] > 0 && std::isfinite(amount[i])))
          throw std::overflow_error("vector heat: unrepresentable strength");
        nonzero[component] = true;
      }
    }
    const auto field = solve(initial);
    const auto denominator = scalar_.solve(impulse), amplitude = scalar_.solve(amount);
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<Sample> result;
    result.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      const auto c = surface_.component()[i];
      const double d = denominator[i], r = amplitude[i];
      Sample sample{Status::underflow, {nan, nan}, nan, nan, d};
      if (!seeded[c])
        sample.status = Status::unseeded;
      else if (!nonzero[c])
        sample = {Status::zero, {}, 0, nan, d};
      else if (d > 0 && r > 0 && std::isnormal(d) && std::isnormal(r)) {
        sample.magnitude = r / d;
        const double length = std::abs(field[i]);
        sample.coherence = length / r;
        if (!std::isfinite(sample.magnitude) || !std::isfinite(sample.coherence))
          throw std::overflow_error("vector heat: invalid normalized diffusion");
        if (sample.coherence <= cancellation_tolerance)
          sample.status = Status::cancellation;
        else {
          sample.status = Status::resolved;
          sample.value = sample.magnitude * (field[i] / length);
          validate(sample.value);
        }
      }
      result.push_back(sample);
    }
    return result;
  }
  std::vector<Sample> transport(std::size_t vertex, Tangent vector, double cancellation_tolerance = 1e-10) const {
    return extend(std::array<Source, 1>{{{vertex, vector}}}, cancellation_tolerance);
  }

private:
  struct Connection {
    std::size_t i, j;
    double weight;
    Tangent rotation;
  };
  SurfaceGeometry surface_;
  unsigned symmetry_;
  std::vector<std::map<std::size_t, Tangent>> charts_;
  std::vector<std::size_t> reference_;
  std::vector<Connection> connections_;
  std::vector<double> times_;
  surface_detail::Factor scalar_, vector_;

  static void validate(Tangent v) {
    if (!std::isfinite(std::abs(v))) throw std::domain_error("vector heat: invalid tangent vector");
  }
  void check(std::span<const Tangent> v) const {
    if (v.size() != surface_.size()) throw std::invalid_argument("vector heat: wrong field size");
    for (auto z : v)
      validate(z);
  }
  Tangent power(Tangent v) const { return symmetry_ == 1 ? v : std::polar(std::abs(v), symmetry_ * std::arg(v)); }

  void make_charts(std::span<const double> gauge) {
    const auto n = surface_.size();
    struct Next {
      std::size_t to;
      double angle;
    };
    std::vector<std::map<std::size_t, Next>> next(n);
    const auto& points = surface_.mesh().points;
    for (const auto& triangle : surface_.mesh().triangles)
      for (int k = 0; k < 3; ++k) {
        const auto i = triangle[k], j = triangle[(k + 1) % 3], l = triangle[(k + 2) % 3];
        const auto u = unit(points[j] - points[i]), v = unit(points[l] - points[i]);
        next[i].emplace(j, Next{l, std::atan2(norm(cross(u, v)), dot(u, v))});
      }
    reference_.resize(n);
    charts_.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      const auto& fan = next[i];
      auto start = fan.begin()->first;
      double total = 0;
      std::set<std::size_t> targets;
      for (const auto& [_, step] : fan) {
        total += step.angle;
        targets.insert(step.to);
      }
      const bool boundary = surface_.boundary()[i];
      // Leave boundary fans open. Identifying the two boundary rays would
      // introduce spurious curvature even on a flat polygon.
      if (boundary)
        for (const auto& [j, _] : fan)
          if (!targets.contains(j)) {
            start = j;
            break;
          }
      reference_[i] = start;
      const double scale = boundary ? 1. : 2 * std::numbers::pi / total;
      double angle = 0;
      auto j = start;
      const auto gauge_rotation = std::polar(1., gauge.empty() ? 0 : -gauge[i]);
      for (std::size_t k = 0; k < fan.size(); ++k) {
        charts_[i].emplace(j, gauge_rotation * std::polar(1., angle));
        const auto step = fan.at(j);
        angle += scale * step.angle;
        j = step.to;
      }
      if (boundary) charts_[i].emplace(j, gauge_rotation * std::polar(1., angle));
    }
  }

  void assemble(double time_scale, std::size_t budget) {
    const auto n = surface_.size();
    times_.assign(surface_.components(), 0);
    std::vector<std::size_t> count(times_.size());
    for (const auto& e : surface_.edges()) {
      const auto c = surface_.component()[e.ends[0]];
      times_[c] += e.length;
      ++count[c];
    }
    for (std::size_t c = 0; c < count.size(); ++c) {
      const double h = times_[c] / count[c];
      times_[c] = time_scale * h * h;
      if (!std::isnormal(times_[c])) throw std::domain_error("vector heat: unresolved diffusion time");
    }
    std::vector<surface_detail::Entry> scalar, vector;
    auto diagonal = [&](std::size_t i, double x) {
      scalar.push_back({i, i, x});
      vector.push_back({2 * i, 2 * i, x});
      vector.push_back({2 * i + 1, 2 * i + 1, x});
    };
    for (std::size_t i = 0; i < n; ++i)
      diagonal(i, surface_.mass()[i]);
    for (const auto& e : surface_.edges()) {
      if (e.weight < -1e-12) throw std::domain_error("vector heat: nonnegative cotangent weights required");
      if (e.weight <= 0) continue;
      const auto [i, j] = e.ends;
      const auto r = rotation(i, j);
      const double w = times_[surface_.component()[i]] * e.weight;
      connections_.push_back({i, j, e.weight, r});
      diagonal(i, w);
      diagonal(j, w);
      scalar.push_back({i, j, -w});
      vector.push_back({2 * j, 2 * i, -w * r.real()});
      vector.push_back({2 * j, 2 * i + 1, w * r.imag()});
      vector.push_back({2 * j + 1, 2 * i, -w * r.imag()});
      vector.push_back({2 * j + 1, 2 * i + 1, -w * r.real()});
    }
    scalar_ = surface_detail::Factor(n, scalar, budget);
    vector_ = surface_detail::Factor(2 * n, vector, budget);
  }

  Field solve(std::span<const Tangent> rhs) const {
    std::vector<double> data(2 * rhs.size());
    for (std::size_t i = 0; i < rhs.size(); ++i) {
      validate(rhs[i]);
      data[2 * i] = rhs[i].real();
      data[2 * i + 1] = rhs[i].imag();
    }
    const auto solved = vector_.solve(data);
    Field result(rhs.size());
    for (std::size_t i = 0; i < rhs.size(); ++i)
      result[i] = {solved[2 * i], solved[2 * i + 1]};
    return result;
  }
};
} // namespace physis::geometry

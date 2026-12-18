// Depth-averaged free-surface flow, topography, wall and sill barriers,
// Manning drag and a passive tracer. See shallow_water_2d.md for conventions.
#pragma once

#include <physis/continuum/sheet_flux.hpp>

#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace physis::continuum::sheet {

struct Grid {
  std::size_t rows, columns;
  double dx, dy; // metres, +x toward the next column, +y toward the next row
  [[nodiscard]] std::size_t size() const {
    if (!rows || !columns || rows > std::numeric_limits<std::size_t>::max() / columns ||
        !(dx > 0 && dy > 0 && dx * dy > 0 && std::isfinite(dx * dy)))
      throw std::invalid_argument("sheet grid needs a finite area and a representable positive size");
    return rows * columns;
  }
};

struct Obstacle {
  std::size_t i, j;
  std::optional<double> sill = {}; // absolute crest elevation, absent means impermeable
};

enum class Side { west, east, north, south };
enum class Kind { wall, open, outfall, supplied };

struct Boundary {
  std::size_t cell;
  Side side;
  Kind kind;
  State ghost = {}; // used for Kind::supplied, in grid axes
};

struct Amount {
  double water = 0, tracer = 0; // m^3 and kg
  Amount& operator+=(Amount a) {
    water += a.water;
    tracer += a.tracer;
    if (!std::isfinite(water) || !std::isfinite(tracer)) throw std::overflow_error("sheet budget overflow");
    return *this;
  }
};

struct Exchange {
  Amount in, out;
  Exchange& operator+=(const Exchange& x) {
    in += x.in;
    out += x.out;
    return *this;
  }
};

struct Result {
  std::vector<State> cells;
  double elapsed = 0;
  std::size_t steps = 0;
  Exchange boundary;
  std::vector<Exchange> by_face; // same order as caller's Boundary list
};

class Basin {
  struct Face {
    std::size_t i, j, port;
    bool along_x;
    double sign, rise_i, rise_j;
  };
  struct Slope {
    std::vector<State> rate;
    std::vector<Exchange> flux;
    double limit;
  };

  static constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
  Grid grid_;
  std::vector<Bed> bed_;
  Parameters p_;
  std::vector<Boundary> ports_;
  std::vector<Face> faces_;

  void connect(std::span<const Obstacle> obstacles) {
    using Pair = std::pair<std::size_t, std::size_t>;
    std::map<Pair, std::optional<double>> barriers;
    for (auto [a, b, crest] : obstacles) {
      if (b < a) std::swap(a, b);
      if (b >= bed_.size() || a == b || !bed_[a].active || !bed_[b].active ||
          !(b - a == grid_.columns || (b - a == 1 && a / grid_.columns == b / grid_.columns)) ||
          (crest && (!std::isfinite(*crest) || *crest < std::max(bed_[a].elevation, bed_[b].elevation))) ||
          !barriers.emplace(Pair{a, b}, crest).second)
        throw std::invalid_argument("sheet obstacle must name one active link and a crest at or above both beds");
    }
    std::map<std::pair<std::size_t, Side>, std::size_t> exterior;
    for (std::size_t k = 0; k < ports_.size(); ++k) {
      auto [i, side, kind, ghost] = ports_[k];
      if (i >= bed_.size() || !bed_[i].active || !exterior.emplace(std::pair{i, side}, k).second ||
          !detail::valid(ghost) || (kind != Kind::supplied && ghost.h != 0) ||
          (kind != Kind::supplied && kind != Kind::open && kind != Kind::wall && kind != Kind::outfall))
        throw std::invalid_argument("invalid or repeated sheet boundary");
    }
    const auto width = grid_.columns;
    for (std::size_t i = 0; i < bed_.size(); ++i) {
      if (!bed_[i].active) continue;
      auto add = [&](Side side, bool along_x, double sign, std::size_t j) {
        if (j == none) {
          auto it = exterior.find({i, side});
          std::size_t port = none;
          if (it != exterior.end()) {
            port = it->second;
            exterior.erase(it);
          }
          faces_.push_back({i, none, port, along_x, sign, 0, 0});
        } else if (!bed_[j].active) {
          faces_.push_back({i, none, none, along_x, sign, 0, 0});
        } else if (i < j) {
          double z = std::max(bed_[i].elevation, bed_[j].elevation);
          if (auto it = barriers.find({i, j}); it != barriers.end()) {
            if (!it->second) {
              faces_.push_back({i, none, none, along_x, sign, 0, 0});
              faces_.push_back({j, none, none, along_x, -sign, 0, 0});
              return;
            }
            z = *it->second;
          }
          double a = z - bed_[i].elevation, b = z - bed_[j].elevation;
          if (!std::isfinite(a) || !std::isfinite(b)) throw std::overflow_error("sheet bed jump overflow");
          faces_.push_back({i, j, none, along_x, sign, a, b});
        }
      };
      add(Side::west, true, -1, i % width == 0 ? none : i - 1);
      add(Side::east, true, 1, i % width + 1 == width ? none : i + 1);
      add(Side::north, false, -1, i < width ? none : i - width);
      add(Side::south, false, 1, i >= bed_.size() - width ? none : i + width);
    }
    if (!exterior.empty()) throw std::invalid_argument("sheet boundary must face out of the rectangle");
  }

  void validate(std::span<const State> cells) const {
    if (cells.size() != bed_.size()) throw std::invalid_argument("wrong sheet state size");
    for (std::size_t i = 0; i < cells.size(); ++i)
      if (!detail::valid(cells[i]) || (!bed_[i].active && cells[i].h != 0))
        throw std::invalid_argument("invalid water, momentum or tracer on sheet");
  }

  Slope evaluate(std::span<const State> cells) const {
    Slope s{std::vector<State>(bed_.size()), std::vector<Exchange>(ports_.size()),
            std::numeric_limits<double>::infinity()};
    std::vector<double> inverse_step(bed_.size());
    for (const auto& face : faces_) {
      const auto [i, j, port, x, sign, rise_i, rise_j] = face;
      const State a = cells[i];
      State b;
      if (j != none)
        b = cells[j];
      else {
        switch (port == none ? Kind::wall : ports_[port].kind) {
        case Kind::open:
          b = a;
          break;
        case Kind::outfall:
          break;
        case Kind::wall:
          b = a;
          (x ? b.qx : b.qy) *= -1;
          break;
        case Kind::supplied:
          b = ports_[port].ghost;
          break;
        }
      }
      auto current = detail::riemann(detail::trace(a, rise_i, x, sign, p_), detail::trace(b, rise_j, x, sign, p_), a, b);
      const double width = x ? grid_.dx : grid_.dy;
      auto apply = [&](std::size_t k, double direction, double normal) {
        auto& rhs = s.rate[k];
        rhs.h += direction * current.water / width;
        (x ? rhs.qx : rhs.qy) += direction * sign * normal / width;
        (x ? rhs.qy : rhs.qx) += direction * current.transverse / width;
        rhs.tracer += direction * current.tracer / width;
        inverse_step[k] += current.speed / width;
      };
      apply(i, -1, current.left);
      if (j != none)
        apply(j, 1, current.right);
      else if (port != none) {
        double length = x ? grid_.dy : grid_.dx;
        Amount flow{std::abs(current.water) * length, std::abs(current.tracer) * length};
        (current.water > 0 ? s.flux[port].out : s.flux[port].in) += flow;
      }
    }
    auto largest = *std::max_element(inverse_step.begin(), inverse_step.end());
    if (largest > 0) s.limit = p_.courant / largest;
    if (!(s.limit > 0)) throw std::overflow_error("unrepresentable sheet time step");
    return s;
  }

  State euler(State w, State r, double dt) const {
    State v{w.h + dt * r.h, w.qx + dt * r.qx, w.qy + dt * r.qy, w.tracer + dt * r.tracer};
    if (!std::isfinite(v.qx) || !std::isfinite(v.qy)) throw std::overflow_error("sheet momentum overflow");
    if (v.h <= p_.film) v.qx = v.qy = 0;
    if (!detail::valid(v)) throw std::overflow_error("sheet state lost positivity or finiteness");
    return v;
  }

  // Forward Euler positivity bound at BOTH SSP stages, with rejected trials
  // leaving no trace in the boundary ledger.
  Result integrate(std::span<const State> w, double cap) const {
    const Slope a = evaluate(w);
    double dt = std::min(cap, a.limit);
    std::vector<State> cells(w.size());
    for (unsigned retry = 0; retry < 32; ++retry) {
      for (std::size_t i = 0; i < w.size(); ++i)
        cells[i] = euler(w[i], a.rate[i], dt);
      Slope b = evaluate(cells);
      if (dt > b.limit) {
        dt = std::min(dt * 0.9, b.limit);
        continue;
      }
      for (std::size_t i = 0; i < w.size(); ++i) {
        State v = euler(cells[i], b.rate[i], dt);
        auto& z = cells[i];
        z = {0.5 * w[i].h + 0.5 * v.h, 0.5 * w[i].qx + 0.5 * v.qx, 0.5 * w[i].qy + 0.5 * v.qy,
             0.5 * w[i].tracer + 0.5 * v.tracer};
        if (z.h <= p_.film)
          z.qx = z.qy = 0;
        else if (double n = bed_[i].manning; n > 0) {
          double drag = dt * p_.gravity * n * n * std::hypot(z.qx, z.qy) / std::pow(z.h, 7. / 3);
          if (!std::isfinite(drag)) throw std::overflow_error("sheet drag outside representable range");
          z.qx /= 1 + drag;
          z.qy /= 1 + drag;
        }
        if (!detail::valid(z)) throw std::overflow_error("invalid sheet state after friction");
      }
      Result out{std::move(cells), dt, 1, {}, std::vector<Exchange>(ports_.size())};
      auto mean = [dt](Amount a0, Amount b0) {
        return Amount{dt * (.5 * a0.water + .5 * b0.water), dt * (.5 * a0.tracer + .5 * b0.tracer)};
      };
      for (std::size_t k = 0; k < ports_.size(); ++k) {
        out.by_face[k] = {mean(a.flux[k].in, b.flux[k].in), mean(a.flux[k].out, b.flux[k].out)};
        out.boundary += out.by_face[k];
      }
      return out;
    }
    throw std::runtime_error("sheet CFL retries exhausted");
  }

public:
  Basin(Grid grid, std::vector<Bed> bed, std::vector<Obstacle> barriers = {}, std::vector<Boundary> boundaries = {},
        Parameters p = {})
      : grid_(grid), bed_(std::move(bed)), p_(p), ports_(std::move(boundaries)) {
    if (grid_.size() != bed_.size() || !(p.gravity > 0 && std::isfinite(p.gravity) && p.courant > 0 && p.courant < 1 &&
                                         p.film >= 0 && std::isfinite(p.film)))
      throw std::invalid_argument("invalid sheet grid or parameters");
    for (Bed b : bed_)
      if (!std::isfinite(b.elevation) || !std::isfinite(b.manning) || b.manning < 0)
        throw std::invalid_argument("invalid sheet bed");
    connect(barriers);
  }

  [[nodiscard]] Grid grid() const { return grid_; }
  [[nodiscard]] std::span<const Bed> bed() const { return bed_; }
  [[nodiscard]] std::span<const Boundary> boundaries() const { return ports_; }
  [[nodiscard]] Parameters parameters() const { return p_; }

  [[nodiscard]] Amount stored(std::span<const State> w) const {
    validate(w);
    Amount total;
    const double area = grid_.dx * grid_.dy;
    for (State s : w)
      total += Amount{s.h * area, s.tracer * area};
    return total;
  }

  [[nodiscard]] Result step(std::span<const State> w, double cap) const {
    validate(w);
    if (!(cap > 0 && std::isfinite(cap))) throw std::invalid_argument("sheet step cap must be finite and positive");
    return integrate(w, cap);
  }

  [[nodiscard]] Result advance(std::span<const State> w, double duration, std::size_t max_steps = 1000000) const {
    validate(w);
    if (!(duration >= 0 && std::isfinite(duration))) throw std::invalid_argument("invalid sheet duration");
    Result out{{w.begin(), w.end()}, 0, 0, {}, std::vector<Exchange>(ports_.size())};
    while (out.elapsed < duration) {
      if (out.steps >= max_steps) throw std::runtime_error("sheet step budget exhausted");
      double cap = duration - out.elapsed;
      Result part = integrate(out.cells, cap);
      if (out.elapsed + part.elapsed == out.elapsed) throw std::runtime_error("sheet time failed to advance");
      out.elapsed = part.elapsed == cap ? duration : out.elapsed + part.elapsed;
      ++out.steps;
      out.boundary += part.boundary;
      for (std::size_t k = 0; k < ports_.size(); ++k)
        out.by_face[k] += part.by_face[k];
      out.cells = std::move(part.cells);
    }
    return out;
  }
};

} // namespace physis::continuum::sheet

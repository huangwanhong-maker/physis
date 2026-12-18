// Scaled bosonic hierarchical equations of motion. See quantum/heom.md.
#pragma once

#include <physis/quantum/bosonic_bath.hpp>
#include <physis/quantum/process_tensor.hpp>
#include <calx/integrators/radau.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::heom {

namespace detail {
using Blocks = std::vector<Operator>;
struct Layout {};
inline void axpy(Operator& y, Complex a, const Operator& x) {
  for (std::size_t j = 0; j < y.a.size(); ++j)
    y.a[j] += a * x.a[j];
}

// phi_j(z)=sum z^k/(k+j)!. The series avoids cancellation close to zero.
inline std::array<Complex, 3> phi(Complex z) {
  if (std::abs(z) > 1.) {
    const auto f1 = (std::exp(z) - 1.) / z;
    const auto f2 = (f1 - 1.) / z;
    return {f1, f2, (f2 - .5) / z};
  }
  std::array<Complex, 3> v = {1., .5, 1. / 6};
  auto term = v;
  for (int k = 1; k <= 20; ++k)
    for (std::size_t j = 0; j < 3; ++j) {
      term[j] *= z / (double(k) + j + 1.);
      v[j] += term[j];
    }
  return v;
}

struct Coefficients {
  Complex full, half, q, a, b, c;
};
inline Coefficients exponential_step(Complex damping, double h) {
  const Complex z = -h * damping;
  if (!finite(z)) throw std::overflow_error("heom: unrepresentable step");
  const auto [f1, f2, f3] = phi(z);
  return {
      std::exp(z),       std::exp(z / 2.), .5 * h * phi(z / 2.)[0], h * (f1 - 3. * f2 + 4. * f3), h * (2. * f2 - 4. * f3),
      h * (4. * f3 - f2)};
}
} // namespace detail

// An unnormalized branch or a correlation insertion remains a legal hierarchy
// vector. Only factorized preparation requires a normalized density operator.
class State {
public:
  const Operator& reduced() const& { return blocks_.at(0); }
  Operator reduced() && { return std::move(blocks_.at(0)); }
  const Operator& auxiliary(std::size_t index) const& { return blocks_.at(index); }
  Operator auxiliary(std::size_t index) && { return std::move(blocks_.at(index)); }
  std::size_t size() const { return blocks_.size(); }

private:
  friend class Hierarchy;
  State(std::shared_ptr<const detail::Layout> layout, detail::Blocks blocks)
      : layout_(std::move(layout)), blocks_(std::move(blocks)) {}
  std::shared_ptr<const detail::Layout> layout_;
  detail::Blocks blocks_;
};

// Sparse label, sorted pairs of (pole index, nonzero occupation). Poles follow
// the order of the baths and then the insertion order within each bath.
using Label = std::vector<std::pair<std::size_t, std::size_t>>;

struct Diagnostics {
  double trace_error, hermiticity_error, minimum_eigenvalue;
  std::vector<double> scaled_tier_norm; // Frobenius norm across all ADOs on a tier.
};

struct Limits {
  std::size_t max_ados = 100000;
  std::size_t max_edges = 1000000;
};

class Hierarchy {
  using Blocks = detail::Blocks;
  struct Mode {
    std::size_t bath;
    Pole pole;
  };
  struct Node {
    Label label;
    std::size_t tier;
    Complex damping;
    double log_scale;
  };
  struct Edge {
    std::size_t parent, child, bath;
    Complex up, down_left, down_right;
  };

public:
  // Retain all multi-indices with total occupation <= depth, with a hard cutoff.
  Hierarchy(Operator hamiltonian, std::vector<Bath> baths, std::size_t depth, std::vector<Operator> jumps = {},
            Limits limits = {})
      : system_{hamiltonian.n, std::move(hamiltonian), std::move(jumps), {}}, baths_(std::move(baths)) {
    if (!limits.max_ados) throw std::invalid_argument("heom: empty hierarchy budget");
    for (std::size_t i = 0; i < baths_.size(); ++i) {
      const auto& bath = baths_[i];
      open::detail::check(bath.coupling(), system_.n);
      if (bath.white() > 0) system_.jumps.push_back(Complex(std::sqrt(2 * bath.white())) * bath.coupling());
      for (const auto& pole : bath.poles())
        modes_.push_back({i, pole});
    }
    // Only Lindbladian::apply is needed. No dense Liouvillian is built here.
    open::detail::model(system_, detail::tolerance);
    build(depth, limits);
  }

  std::size_t dimension() const { return system_.n; }
  std::size_t size() const { return nodes_.size(); }
  std::size_t depth() const { return nodes_.back().tier; }
  std::size_t pole_count() const { return modes_.size(); }
  std::size_t edge_count() const { return edges_.size(); }
  const Label& label(std::size_t i) const { return nodes_.at(i).label; }
  const std::vector<Bath>& baths() const { return baths_; }

  State prepare(const Operator& rho) const {
    open::memory_detail::state(rho, dimension());
    Blocks v(size(), Operator(dimension()));
    v[0] = rho;
    return State(layout_, std::move(v));
  }

  // Recover the conventional, unscaled ADO for external comparisons.
  Operator unscaled(const State& state, std::size_t index) const {
    check(state);
    const double scale = std::exp(nodes_.at(index).log_scale);
    if (!detail::positive(scale)) throw std::overflow_error("heom: unrepresentable auxiliary scale");
    auto out = Complex(scale) * state.blocks_[index];
    open::detail::check(out, dimension());
    return out;
  }

  // Apply a system-only operation to every block, retaining the bath memory.
  // The trace of the root is the selected outcome's unnormalized weight.
  State intervene(State state, const open::Intervention& kraus) const {
    check(state);
    open::memory_detail::check_kraus(kraus, dimension(), false);
    for (auto& x : state.blocks_)
      x = kraus_apply(kraus, x);
    valid_blocks(state.blocks_);
    return state;
  }

  State insert(State state, const Operator& left, const Operator& right) const {
    check(state);
    open::detail::check(left, dimension());
    open::detail::check(right, dimension());
    for (auto& x : state.blocks_)
      x = left * x * right;
    valid_blocks(state.blocks_);
    return state;
  }

  // Diagnostics for a normalized run. The minimum eigenvalue is for the
  // Hermitian part. No positivity projection or trace renormalization is done.
  Diagnostics diagnose(const State& state) const {
    check(state);
    const auto& rho = state.reduced();
    Diagnostics out{std::abs(trace(rho) - 1.), open::detail::norm(rho - dagger(rho)),
                    open::detail::eigen(rho).values.front(), std::vector<double>(depth() + 1)};
    for (std::size_t i = 0; i < size(); ++i) {
      auto& norm = out.scaled_tier_norm[nodes_[i].tier];
      norm = std::hypot(norm, open::detail::norm(state.blocks_[i]));
    }
    return out;
  }

  // Cox-Matthews ETDRK4. Treat each ADO's complex damping exponentially.
  // The remaining operator is sparse over the hierarchy, explicit in time.
  State advance(State state, double duration, std::size_t steps) const {
    check(state);
    if (!detail::nonnegative(duration) || !steps) throw std::invalid_argument("heom: invalid integration interval");
    if (duration == 0) return state;
    const double h = duration / steps;
    if (!detail::positive(h)) throw std::invalid_argument("heom: unrepresentable time step");
    std::vector<detail::Coefficients> coeff;
    coeff.reserve(size());
    for (const auto& node : nodes_)
      coeff.push_back(detail::exponential_step(node.damping, h));
    auto& y = state.blocks_;
    Blocks a = y, b = y, c = y;
    for (std::size_t step = 0; step < steps; ++step) {
      const auto n0 = remainder(y);
      for (std::size_t i = 0; i < size(); ++i) {
        const auto& p = coeff[i];
        for (std::size_t k = 0; k < y[i].a.size(); ++k)
          a[i].a[k] = p.half * y[i].a[k] + p.q * n0[i].a[k];
      }
      const auto na = remainder(a);
      for (std::size_t i = 0; i < size(); ++i) {
        const auto& p = coeff[i];
        for (std::size_t k = 0; k < y[i].a.size(); ++k)
          b[i].a[k] = p.half * y[i].a[k] + p.q * na[i].a[k];
      }
      const auto nb = remainder(b);
      for (std::size_t i = 0; i < size(); ++i) {
        const auto& p = coeff[i];
        for (std::size_t k = 0; k < y[i].a.size(); ++k)
          c[i].a[k] = p.half * a[i].a[k] + p.q * (2. * nb[i].a[k] - n0[i].a[k]);
      }
      const auto nc = remainder(c);
      for (std::size_t i = 0; i < size(); ++i) {
        const auto& p = coeff[i];
        for (std::size_t k = 0; k < y[i].a.size(); ++k)
          y[i].a[k] = p.full * y[i].a[k] + p.a * n0[i].a[k] + p.b * (na[i].a[k] + nb[i].a[k]) + p.c * nc[i].a[k];
      }
      valid_blocks(y);
    }
    return state;
  }

  // <A(t+lag) B(t)> from an evolved hierarchy at t.
  Complex correlation(const State& state, const Operator& A, const Operator& B, double lag, std::size_t steps) const {
    open::detail::check(A, dimension());
    auto branch = insert(state, B, Operator::identity(dimension()));
    return expectation(advance(std::move(branch), lag, steps).reduced(), A);
  }

  // Input-first Choi matrices of the factorized time-zero maps at equal
  // intervals. Carry each matrix unit's full hierarchy between samples.
  // These are raw outputs for certify_cptp and open::TransferTensors.
  std::vector<Operator> maps(double interval, std::size_t count, std::size_t steps_per_interval) const {
    if (!detail::positive(interval) || !count || !steps_per_interval)
      throw std::invalid_argument("heom: invalid channel sampling grid");
    const auto d = dimension(), order = open::detail::liouville_order(d);
    std::vector<Operator> maps(count, Operator(order));
    for (std::size_t i = 0; i < d; ++i)
      for (std::size_t j = 0; j < d; ++j) {
        State state(layout_, Blocks(size(), Operator(d)));
        state.blocks_[0](i, j) = 1;
        for (auto& map : maps) {
          state = advance(std::move(state), interval, steps_per_interval);
          const auto& out = state.reduced();
          for (std::size_t a = 0; a < d; ++a)
            for (std::size_t b = 0; b < d; ++b)
              map(i * d + a, j * d + b) = out(a, b);
        }
      }
    return maps;
  }

  // Adaptive implicit reference path for small hierarchies. The real Jacobian
  // is constant, formed by applying the same sparse generator to unit columns.
  State advance_radau(State state, double duration, calx::integrators::RadauOptions options = {},
                      std::size_t max_real_dimension = 512) const {
    check(state);
    if (!detail::nonnegative(duration) || !detail::positive(options.absolute) || !detail::positive(options.relative) ||
        !detail::nonnegative(options.first_step) || !(options.maximum_step > 0) || !options.maximum_steps)
      throw std::invalid_argument("heom: invalid Radau options");
    for (auto x : options.absolutes)
      if (!detail::positive(x)) throw std::invalid_argument("heom: invalid component tolerance");
    if (duration == 0) return state;
    const auto matrix = dense_generator(max_real_dimension);
    std::vector<double> v(matrix.n);
    pack(state.blocks_, v);
    calx::integrators::StiffField f = [&](double, const auto& x, auto& out) {
      for (std::size_t i = 0; i < matrix.n; ++i) {
        out[i] = 0;
        for (std::size_t j = 0; j < matrix.n; ++j)
          out[i] += matrix(i, j) * x[j];
      }
    };
    auto result = calx::integrators::radau(
        f, [&](double, const auto&, auto& jac) { jac = matrix; }, 0, std::move(v), duration, options);
    unpack(result.y, state.blocks_);
    valid_blocks(state.blocks_);
    return state;
  }

  // A unique unit-trace stationary hierarchy, retaining all system-bath correlations.
  State stationary(std::size_t max_real_dimension = 512) const {
    const auto matrix = dense_generator(max_real_dimension);
    return constrained_solve(matrix, std::vector<double>(matrix.n), 1.);
  }

  // One-sided connected transform integral_0^inf exp[(i omega - eta)t]
  // (<A(t)B(0)> - <A><B>) dt. Convergence requires a decaying connected
  // correlation or sufficient broadening eta. The trace constraints remove
  // the stationary pole even at zero frequency.
  std::vector<Complex> connected_transform(const Operator& A, const Operator& B, std::span<const double> frequencies,
                                           double eta = 0, std::size_t max_real_dimension = 512) const {
    open::detail::check(A, dimension());
    open::detail::check(B, dimension());
    if (!detail::nonnegative(eta)) throw std::invalid_argument("heom: invalid broadening");
    for (double omega : frequencies)
      if (!std::isfinite(omega)) throw std::invalid_argument("heom: invalid response frequency");
    const auto matrix = dense_generator(max_real_dimension);
    auto steady = constrained_solve(matrix, std::vector<double>(matrix.n), 1.);
    const auto& rho = steady.reduced();
    const auto id = Operator::identity(dimension());
    const auto centered = expectation(rho, B) * id - B;
    auto source = insert(std::move(steady), centered, id);
    std::vector<double> rhs(matrix.n);
    pack(source.blocks_, rhs);
    std::vector<Complex> transform;
    transform.reserve(frequencies.size());
    for (double omega : frequencies) {
      auto shifted = matrix;
      for (std::size_t j = 0; j < matrix.n; j += 2) {
        shifted(j, j) -= eta;
        shifted(j + 1, j + 1) -= eta;
        shifted(j + 1, j) += omega;
        shifted(j, j + 1) -= omega;
      }
      const auto solution = constrained_solve(shifted, rhs, 0.);
      transform.push_back(expectation(solution.reduced(), A));
    }
    return transform;
  }

private:
  static void pack(const Blocks& y, std::vector<double>& v) {
    std::size_t pos = 0;
    for (const auto& x : y)
      for (Complex z : x.a) {
        v[pos++] = z.real();
        v[pos++] = z.imag();
      }
  }
  static void unpack(const std::vector<double>& v, Blocks& y) {
    std::size_t pos = 0;
    for (auto& x : y)
      for (auto& z : x.a) {
        z = {v[pos], v[pos + 1]};
        pos += 2;
      }
  }

  calx::linalg::Matrix dense_generator(std::size_t limit) const {
    const std::size_t block = system_.hamiltonian.a.size();
    if (size() > limit / 2 / block) throw std::length_error("heom: dense dimension limit exceeded");
    const std::size_t n = 2 * size() * block;
    if (n > std::vector<double>().max_size() / (n + 2)) throw std::length_error("heom: dense Jacobian overflows");
    calx::linalg::Matrix matrix(n);
    Blocks work(size(), Operator(dimension()));
    std::vector<double> unit(n), column(n);
    for (std::size_t j = 0; j < n; ++j) {
      unit[j] = 1;
      unpack(unit, work);
      unit[j] = 0;
      auto dy = remainder(work);
      for (std::size_t i = 0; i < size(); ++i)
        detail::axpy(dy[i], -nodes_[i].damping, work[i]);
      valid_blocks(dy);
      pack(dy, column);
      for (std::size_t i = 0; i < n; ++i)
        matrix(i, j) = column[i];
    }
    return matrix;
  }

  State constrained_solve(const calx::linalg::Matrix& matrix, std::vector<double> rhs, double target) const {
    const std::size_t n = matrix.n;
    calx::linalg::Rectangular augmented(n + 2, n);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j)
        augmented(i, j) = matrix(i, j);
    for (std::size_t i = 0; i < dimension(); ++i) {
      const std::size_t pos = 2 * i * (dimension() + 1);
      augmented(n, pos) = 1.;
      augmented(n + 1, pos + 1) = 1.;
    }
    rhs.push_back(target);
    rhs.push_back(0.);
    const auto factor = calx::linalg::qr(std::move(augmented));
    if (factor.rank != n) throw std::domain_error("heom: nonunique stationary state or singular response");
    const auto solution = calx::linalg::least_squares(factor, rhs);
    Blocks out(size(), Operator(dimension()));
    unpack(solution, out);
    valid_blocks(out);
    double residual = 0, scale = 0;
    for (std::size_t i = 0; i < n; ++i) {
      double error = -rhs[i];
      for (std::size_t j = 0; j < n; ++j)
        error += matrix(i, j) * solution[j];
      residual = std::hypot(residual, error);
      scale = std::hypot(scale, rhs[i]);
    }
    if (!(std::abs(trace(out[0]) - target) < 1e-8 && residual <= 1e-8 * std::max(1., scale)))
      throw std::runtime_error("heom: inaccurate constrained solve");
    return State(layout_, std::move(out));
  }

private:
  Lindbladian system_;
  std::vector<Bath> baths_;
  std::vector<Mode> modes_;
  std::vector<Node> nodes_;
  std::vector<Edge> edges_;
  std::shared_ptr<const detail::Layout> layout_ = std::make_shared<detail::Layout>();

  void check(const State& state) const {
    if (!layout_ || state.layout_ != layout_ || state.size() != size())
      throw std::invalid_argument("heom: state belongs to another hierarchy");
  }
  void valid_blocks(const Blocks& y) const {
    for (const auto& x : y)
      open::detail::check(x, dimension());
  }

  void build(std::size_t depth, Limits limits) {
    nodes_.push_back({{}, 0, 0., 0});
    if (!depth || modes_.empty()) return;
    if (depth >= limits.max_ados || modes_.size() >= limits.max_ados)
      throw std::length_error("heom: hierarchy exceeds ADO budget");
    std::map<Label, std::size_t> ids;
    const Complex minus_i{0, -1};
    for (std::size_t i = 0; i < nodes_.size() && nodes_[i].tier < depth; ++i) {
      for (std::size_t k = 0; k < modes_.size(); ++k) {
        if (edges_.size() == limits.max_edges) throw std::length_error("heom: hierarchy exceeds edge budget");
        auto next = nodes_[i].label;
        auto at = std::lower_bound(next.begin(), next.end(), std::pair{k, std::size_t{0}});
        if (at == next.end() || at->first != k) at = next.insert(at, {k, 0});
        const double count = static_cast<double>(++at->second);
        const auto& mode = modes_[k];
        const auto& pole = mode.pole;
        const double scale = std::max(std::abs(pole.forward), std::abs(pole.backward));
        const auto [slot, created] = ids.try_emplace(next, nodes_.size());
        if (created) {
          if (nodes_.size() >= limits.max_ados) throw std::length_error("heom: hierarchy exceeds ADO budget");
          const auto damping = nodes_[i].damping + pole.rate;
          if (!detail::finite(damping)) throw std::overflow_error("heom: unrepresentable auxiliary damping");
          nodes_.push_back({std::move(next), nodes_[i].tier + 1, damping,
                            nodes_[i].log_scale + .5 * (std::log(count) + std::log(scale))});
        }
        const Complex up = minus_i * (std::sqrt(count) * std::sqrt(scale));
        edges_.push_back({i, slot->second, mode.bath, up, up * (pole.forward / scale), -up * (pole.backward / scale)});
      }
    }
  }

  Blocks remainder(const Blocks& y) const {
    Blocks result;
    result.reserve(size());
    for (const auto& x : y)
      result.push_back(system_.apply(x));
    for (const auto& e : edges_) {
      const auto& q = baths_[e.bath].coupling();
      detail::axpy(result[e.parent], e.up, q * y[e.child]);
      detail::axpy(result[e.parent], -e.up, y[e.child] * q);
      detail::axpy(result[e.child], e.down_left, q * y[e.parent]);
      detail::axpy(result[e.child], e.down_right, y[e.parent] * q);
    }
    return result;
  }
};

} // namespace physis::quantum::heom

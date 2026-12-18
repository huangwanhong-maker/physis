#include <physis/quantum/tomography.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace {
using namespace physis::quantum;
using namespace physis::quantum::tomography;
using calx::verification::Suite;

const Operator id = Operator::identity(2), x = pauli_x(), y = pauli_y(), z = pauli_z();
Effects basis(const Operator& h) { return {.5 * (id + h), .5 * (id - h)}; }

template <class E = std::invalid_argument, class F> void rejects(Suite& s, std::string_view name, F fn) {
  bool failed = false;
  try {
    fn();
  } catch (const E&) {
    failed = true;
  }
  s.require(name, failed);
}

Operator sample(std::size_t n, double shift) {
  Operator a(n);
  for (std::size_t i = 0; i < n; i++)
    for (std::size_t j = 0; j < n; j++)
      a(i, j) = Complex(std::sin(7 * i + 5 * j + shift), std::cos(2 * i + 3 * j - shift)) / double(n);
  return a;
}

void geometry(Suite& s) {
  const auto two = Space::comb(2, 2), process = Space::process(2, 1);
  s.require("two intervals and open input", two.order() == 16 && two.initial_input() && two.slots() == 1 &&
                                                two.choi_trace() == 4 && two.parameters() == 204);
  s.require("initial state and one control",
            process.order() == 8 && !process.initial_input() && process.choi_trace() == 2 && process.parameters() == 51);
  s.require("higher dimensions", Space::channel(3).parameters() == 72 && Space::state(4).parameters() == 15);
  for (const auto& space : {two, process, Space::state(3), Space::channel(3), Space::process(2, 2), Space::comb(2, 3)}) {
    auto a = sample(space.order(), 2), b = sample(space.order(), 3);
    auto ha = space.affine(a), tb = space.tangent(b);
    s.check("unit trace", std::abs(trace(ha) - 1.), 1e-13);
    s.check("idempotent", open::detail::norm(space.affine(ha) - ha), 1e-13);
    s.check("translation", open::detail::norm(space.affine(a + tb) - ha - tb), 1e-13);
    s.check("normal orthogonal to tangent", std::abs(open::detail::inner(a - ha, tb)), 1e-13);
    s.check("origin projects to center", open::detail::norm(space.affine(Operator(space.order())) - space.center()),
            1e-14);
  }
  auto h = two.affine(sample(16, 1));
  auto marg = partial_trace_b(h, 8, 2);
  auto first = partial_trace_b(marg, 4, 2);
  s.check("last output traced independently", open::detail::norm(marg - kron(first, .5 * id)), 1e-14);
  s.check("first output traced independently", open::detail::norm(partial_trace_b(first, 2, 2) - .5 * id), 1e-14);
  // A future input influences an earlier output. Ordinary TP is insufficient.
  const auto wrong = two.center() + .025 * kron(kron(id, z), kron(x, id));
  s.require("positive but acausal", hermitian_eigen(wrong).values.front() > 0);
  rejects(s, "future-to-past signal", [&] { two.validate(wrong); });
}

void projections(Suite& s) {
  auto raw = .85 * basis_state(3, 0) + .45 * basis_state(3, 1) - .3 * basis_state(3, 2);
  raw(0, 1) = Complex(.2, -.1);
  raw(1, 0) = Complex(-.2, -.1);
  auto q = physical_projection(Space::state(3), raw);
  s.check("project Hermitian part onto probability simplex",
          open::detail::norm(q.estimate - .7 * basis_state(3, 0) - .3 * basis_state(3, 1)), 2e-14);

  // Construct an exact nearest point by adding a normal to each constraint.
  // Amplitude damping has a nontrivial kernel containing |01> and
  // sqrt(.6)|00> - |11>. Their sum couples input and output coherences.
  auto a = basis(z)[0] + std::sqrt(.6) * basis(z)[1];
  Operator b(2);
  b(0, 1) = std::sqrt(.4);
  const auto target = .5 * kraus_to_choi({a, b});
  const std::vector<Complex> v{std::sqrt(.6), Complex(0, 1), 0., -1.};
  const auto slack = .3 * open::memory_detail::outer(v, v);
  const auto noisy = target + kron(x + y, id) - slack;
  const auto channel = Space::channel(2);
  auto estimate = physical_projection(channel, noisy);
  s.require("Dykstra convergence", estimate.converged && estimate.iterations > 1);
  s.check("nearest CPTP point from normal cones", open::detail::norm(estimate.estimate - target), 2e-11);
  s.check("dual normal", open::detail::norm(channel.tangent(estimate.normal)), 1e-12);
  s.check("Choi units", open::detail::norm(channel.choi(estimate.estimate) - 2. * target), 4e-11);
  s.require("certified projection error", estimate.gap < 1.e-10 && open::detail::norm(estimate.estimate - target) <=
                                                                       std::sqrt(2 * estimate.gap) + 1.e-10);
  auto capped = physical_projection(channel, noisy, {1e-12, 1});
  s.require("projection budget reported", !capped.converged && capped.residual > 1e-5);

  auto comb = Space::comb(2, 2);
  auto projection = physical_projection(comb, sample(16, .9));
  s.require("four-leg projection", projection.converged);
  comb.validate(projection.estimate);
  s.check("projection idempotent",
          open::detail::norm(physical_projection(comb, projection.estimate).estimate - projection.estimate), 2e-12);
}

void probes(Suite& s) {
  auto plus = basis(y)[0];
  const auto u = std::cos(.32) * id + Complex(0., std::sin(.32)) * x;
  const auto j = .5 * kraus_to_choi({u});
  const auto p = probabilities(Space::channel(2), j, channel_tester(plus, basis(z)));
  s.check("imaginary coherence survives transpose", p[0] - trace(basis(z)[0] * u * plus * dagger(u)).real(), 1e-14);
  auto conditional = measure_prepare(basis(x), basis(y));
  const auto reset_y = measure_prepare(basis(y), Effects{plus, plus});
  const auto t = channel_tester(plus, basis(z), std::array{conditional});
  auto joint = probabilities(Space::comb(2, 2), kron(j, j), t);
  for (std::size_t k = 0; k < 4; k++) {
    const double pr = trace(basis(x)[k / 2] * u * plus * dagger(u)).real();
    const double cond = trace(basis(z)[k % 2] * u * basis(y)[k / 2] * dagger(u)).real();
    s.check("adaptive two-channel law", joint[k] - pr * cond, 2e-14);
  }

  // Direct evolution of correlated system and memory, without Choi linking.
  Operator swap(4);
  swap(0, 0) = swap(3, 3) = swap(1, 2) = swap(2, 1) = 1.;
  auto bell = .5 * kraus_to_choi({id});
  const open::MemoryChannel memory(2, 2, {swap});
  const auto tensor = memory.process(bell, 2);
  const auto process = Space::process(2, 2);
  const auto normalized = .25 * tensor.choi();
  const auto t2 = process_tester(2, std::array{reset_y, conditional}, basis(y));
  const auto m = probabilities(process, normalized, t2);
  for (std::size_t k = 0; k < 8; k++) {
    const auto evolved = memory.response(bell, std::array{reset_y[k / 4], conditional[(k / 2) % 2]});
    const auto direct = trace(basis(y)[k % 2] * evolved).real();
    s.check("three recorded outcomes vs collision model", m[k] - direct, 2e-13);
  }
  const auto check = physical_projection(process, normalized);
  s.check("consistent all-prefix causality", open::detail::norm(check.estimate - normalized), 2e-12);
  auto branch = measure_prepare(Effects{.6 * id, .4 * id}, Effects{.5 * id, plus});
  s.check("mixed state reset with full-rank effect", open::detail::norm(kraus_apply(branch[0], basis(x)[0]) - .3 * id),
          1e-14);
}

void limits(Suite& s) {
  rejects(s, "bad dimension", [] { Space::channel(0); });
  rejects(s, "empty comb", [] { Space::comb(2, 0); });
  rejects<std::length_error>(s, "process dense size", [] { Space::process(2, 800); });
  rejects(s, "bad dimensions", [] { Space::channel(2).affine(id); });
  rejects(s, "malformed operator", [] {
    auto m = id;
    m.a.pop_back();
    Space::state(2).validate(m);
  });
  rejects<std::domain_error>(s, "nonfinite input", [] {
    auto m = id;
    m(0, 0) = NAN;
    Space::state(2).validate(m);
  });
  rejects(s, "unnormalized Choi", [] { Space::channel(2).validate(kraus_to_choi({id})); });
  rejects(s, "negative state", [] { Space::state(2).validate(.5 * id + z); });
  rejects(s, "non-Hermitian state", [] { Space::state(2).validate(.5 * id + Complex(0, .2) * z); });
  rejects(s, "zero projection budget", [] { physical_projection(Space::state(2), id, {1e-12, 0}); });
  rejects(s, "undeclared negative count probability", [] { channel_tester(.5 * id, Effects{x, id - x}); });
  rejects(s, "missing outcome", [] { channel_tester(.5 * id, Effects{basis(z)[0]}); });
  rejects(s, "incomplete intermediate instrument",
          [] { process_tester(2, std::array{Instrument{{basis(z)[0]}}}, basis(y)); });
  rejects(s, "ambiguous conditional states", [] { measure_prepare(basis(z), Effects{id}); });
  rejects(s, "agrees at center only", [] { validate_tester(Space::state(2), Effects{id + .5 * x}); });
}
} // namespace

int main() {
  Suite s;
  geometry(s);
  projections(s);
  probes(s);
  limits(s);
  return s.done();
}

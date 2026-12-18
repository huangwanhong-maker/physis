#include "divisibility_cases.hpp"

static void exact(Suite& s, const Channel& a, const Channel& b, double expected) {
  auto result = dv::compare(a, b, {1.e-7});
  s.require("dual gap closes", result.converged && result.certificate.distance.gap() <= 1.e-7);
  s.require("feasibility", dv::verify(a, b, result.certificate));
  contains(s, "known half diamond optimum", result.certificate.distance, expected);
}

static void singular(Suite& s) {
  auto i = Channel::identity(2), deph = pauli(0, 0, .5), dep = pauli(.25, .25, .25);
  exact(s, i, i, 0);
  exact(s, i, deph, 0);
  exact(s, dep, dep, 0);
  exact(s, deph, dep, 0);
  exact(s, deph, deph, 0);
  exact(s, dep, i, .75);
  exact(s, deph, i, .5);
  exact(s, dep, deph, .5);
  exact(s, damping(1), i, .75);
  exact(s, damping(.43), damping(.83), 0);
  exact(s, pauli(.12, .12, 0), pauli(.2, .2, 0), .03);
  auto z = Channel(3, tomography::Space::channel(3).center());
  exact(s, z, Channel::identity(3), 8. / 9);
  auto third = 1. / 3;
  auto c = Channel::from_choi(3, kraus_to_choi({basis_state(3, 0), basis_state(3, 1), basis_state(3, 2)}));
  exact(s, z, c, 1 - third);
  exact(s, c, Channel::identity(3), 1 - third);
}

static void composition(Suite& s) {
  auto a = observed(.42), b = observed(.99);
  auto input = .5 * (Operator::identity(2) + pauli_y());
  auto c = dv::compose(a, b);
  s.check("complex composition", residual(choi_apply(c.choi(), input), choi_apply(b.choi(), choi_apply(a.choi(), input))),
          2.e-14);
  s.check("composition associativity", residual(dv::compose(a, dv::compose(b, a)).state(), dv::compose(c, a).state()),
          2.e-14);
  s.check("identity on left", residual(dv::compose(Channel::identity(2), a).state(), a.state()), 1.e-14);
  s.check("identity on right", residual(dv::compose(a, Channel::identity(2)).state(), a.state()), 1.e-14);
  exact(s, a, c, 0);
  auto left = dv::detail::inner(c.state(), a.state());
  auto right = dv::detail::inner(b.state(), dv::detail::link(a, a.state(), true));
  s.check("adjoint of complex link", left - right, 2.e-14);
  auto product = dv::compare(observed(1.5), observed(3.08));
  contains(s, "independent SDP", product.certificate.distance, .533237669, 2.e-7);

  // Same optimization after independent input, intermediate and final unitaries.
  double angle = .82;
  auto unit = Channel::from_choi(
      2, kraus_to_choi({std::cos(angle) * Operator::identity(2) + Complex(0, std::sin(angle)) * pauli_x()}));
  auto twist = [&](const Channel& m, const Channel& n) { return dv::compose(dv::compose(unit, m), n); };
  auto early = twist(observed(1.5), unit), late = twist(observed(3.08), dv::compose(unit, unit));
  auto transformed = dv::compare(early, late);
  contains(s, "input and output covariance", transformed.certificate.distance, .533237669, 2.e-7);
  s.require("covariance converged", transformed.converged && product.converged);
}

static void controls(Suite& s) {
  auto a = pauli(.12, .12, 0), b = pauli(.2, .2, 0);
  auto short_run = dv::compare(a, b, {1.e-12, 1, 20});
  s.require("exhaustion reported", !short_run.converged && short_run.iterations == 1);
  s.require("early exit feasible", dv::verify(a, b, short_run.certificate));
  contains(s, "early bounds remain valid", short_run.certificate.distance, .03);
  auto slow = dv::compare(a, b, {1.e-6, 12000, 11, .7});
  s.require("stepsize adjustment", slow.converged);
  contains(s, "adjusted optimum", slow.certificate.distance, .03);
  auto c = slow.certificate;
  auto f = c;
  f.primal.cover = Operator(4);
  s.require("reject zero cover", !dv::verify(a, b, f));
  f = c;
  f.dual.reference(0, 0) += 1.;
  s.require("reject inflated reference", !dv::verify(a, b, f));
  f = c;
  f.primal.relay(0, 0) = -1.;
  s.require("reject invalid relay", !dv::verify(a, b, f));
  f = c;
  f.dual.majorant = Operator(2);
  s.require("reject infeasible support", !dv::verify(a, b, f));
  f = c;
  f.dual.effect.a.clear();
  s.require("reject truncated effect", !dv::verify(a, b, f));
  f = c;
  f.distance = {.04, .06};
  s.require("reject overstated lower", !dv::verify(a, b, f));
  f.distance = {.01, .02};
  s.require("reject understated upper", !dv::verify(a, b, f));
  f.distance = {NAN, 1};
  s.require("reject nonfinite endpoint", !dv::verify(a, b, f));
  rejects(s, "Choi scaling", [&] { Channel wrong(2, b.choi()); });
  rejects(s, "dimension", [&] { dv::compose(a, Channel::identity(3)); });
  rejects(s, "zero dimension", [&] { Channel::identity(0); });
  rejects(s, "invalid tolerance", [&] { dv::compare(a, b, {0}); });
  rejects(s, "invalid iterations", [&] { dv::compare(a, b, {1.e-3, 0}); });
  rejects(s, "invalid interval", [&] { dv::compare(a, b, {1.e-3, 1, 0}); });
  rejects(s, "invalid ratio", [&] { dv::compare(a, b, {1.e-3, 1, 1, NAN}); });
  auto h = a.state();
  h(1, 0) = NAN;
  rejects<std::domain_error>(s, "nonfinite input", [&] { Channel bad(2, h); });
  auto not_cp = .5 * kraus_to_choi({Operator::identity(2)});
  not_cp(0, 3) = not_cp(3, 0) = .8;
  rejects(s, "TP but nonpositive", [&] { Channel bad(2, not_cp); });
  rejects(s, "positive with wrong marginal", [&] { Channel bad(2, basis_state(4, 1)); });
}

static void random_channels(Suite& s) {
  std::mt19937 rng(43665);
  auto make = [&](std::size_t d) {
    auto draw = [&]() { return double(rng()) / rng.max() - .5; };
    open::Basis ops(d + 1, Operator(d));
    Operator metric(d);
    for (auto& op : ops) {
      for (auto& z : op.a)
        z = Complex(draw(), draw());
      metric = metric + dagger(op) * op;
    }
    auto inv = matrix_inv_sqrt_psd(metric);
    for (auto& op : ops)
      op = op * inv;
    return Channel::from_choi(d, kraus_to_choi(ops));
  };
  for (std::size_t d : {2, 3})
    for (int run = 0; run < 4; ++run) {
      auto a = make(d), b = make(d), relay = make(d);
      auto composed = dv::compose(a, relay);
      auto partial = dv::compare(a, composed, {1.e-6, 90, 15});
      contains(s, "no false rejection of known composition", partial.certificate.distance, 0.);
      auto result = dv::compare(a, b, {1.e-6, 90, 15});
      s.require("random feasibility", dv::verify(a, b, result.certificate));
      auto p = dv::probe(a, b, result.certificate);
      s.require("random tester", dv::verify(a, p) && p.probability(composed) <= p.cap() + 1.e-9);
      auto lhs = dv::detail::inner(composed.state(), b.state());
      auto rhs = dv::detail::inner(relay.state(), dv::detail::link(a, b.state(), true));
      s.check("random adjoint", lhs - rhs, 1.e-13);
    }
}

int main() {
  Suite s;
  singular(s);
  composition(s);
  controls(s);
  random_channels(s);
  return s.done();
}

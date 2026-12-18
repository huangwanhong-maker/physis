#include "divisibility_cases.hpp"

static dv::Prediction range(Suite& s, const Channel& a, const Channel& b, const Operator& state, const Operator& effect,
                            double cap, double x, double y) {
  auto original = dv::compare(a, b);
  auto t = dv::predict(a, b, original.certificate, cap, state, effect, {3.e-6});
  s.require("prediction converged", t.minimum.converged && t.maximum.converged);
  s.require("prediction witness", dv::verify(a, b, cap, state, effect, t));
  contains(s, "least compatible probability", t.minimum.probability, x, 2.e-8);
  contains(s, "greatest compatible probability", t.maximum.probability, y, 2.e-8);
  for (auto& e : {t.minimum, t.maximum}) {
    auto relay = Channel(a.dimension(), e.attainable.relay);
    auto prob = trace(choi_apply(relay.choi(), state) * effect).real();
    contains(s, "primal realizes endpoint", e.probability, prob);
    auto candidate = dv::compose(a, relay);
    auto slack = e.attainable.cover + candidate.state() - b.state();
    s.require("residual covered", hermitian_eigen(slack).values.front() > -1.e-9);
    auto reduced = partial_trace_b(e.attainable.cover, 2, 2);
    s.require("hard budget", 2 * hermitian_eigen(reduced).values.back() <= cap + 1.e-8);
  }
  return t;
}

static void identifiable(Suite& s) {
  auto i = Channel::identity(2), deph = pauli(0, 0, .5);
  auto z = basis_state(2, 0), yp = .5 * (Operator::identity(2) + pauli_y());
  range(s, deph, deph, z, z, .01, .99, 1.);
  range(s, deph, deph, yp, yp, .01, 0., 1.);
  range(s, i, deph, yp, yp, .01, .49, .51);
  range(s, i, i, yp, yp, .12, .88, 1.);
  range(s, i, i, yp, .4 * Operator::identity(2), .14, .4, .4);
  range(s, i, i, z, z, 1., 0., 1.);
  range(s, observed(1.5), observed(3.08), z, z, .57, .408782168, .830930372);
}

static void guards(Suite& s) {
  auto a = observed(1.5), b = observed(3.08);
  auto z = basis_state(2, 0);
  auto c = dv::compare(a, b).certificate;
  auto p = dv::predict(a, b, c, .57, z, z, {1.e-9, 2});
  s.require("partial solve", !p.minimum.converged && !p.maximum.converged && dv::verify(a, b, .57, z, z, p));
  contains(s, "partial lower", p.minimum.probability, .408782168, 1.e-7);
  contains(s, "partial upper", p.maximum.probability, .830930372, 1.e-7);
  s.require("inner ordering", p.inner().gap() >= -1.e-10);
  auto bad = p;
  bad.maximum.dual.effect.a.pop_back();
  s.require("missing multiplier entries", !dv::verify(a, b, .57, z, z, bad));
  bad = p;
  bad.maximum.attainable.cover = Operator(4);
  s.require("bad cover", !dv::verify(a, b, .57, z, z, bad));
  bad = p;
  bad.minimum.dual.budget(0, 0) = -1.;
  s.require("nonpositive multiplier", !dv::verify(a, b, .57, z, z, bad));
  bad = p;
  bad.maximum.probability = {0, 0};
  s.require("false optimum", !dv::verify(a, b, .57, z, z, bad));
  rejects(s, "infeasible anchor", [&] { dv::predict(a, b, c, .45, z, z); });
  rejects(s, "invalid cap", [&] { dv::predict(a, b, c, 1.2, z, z); });
  rejects(s, "invalid effect", [&] { dv::predict(a, b, c, .57, z, 1.2 * z); });
  rejects(s, "invalid state", [&] { dv::predict(a, b, c, .57, z + z, z); });
  c.dual.effect.a.clear();
  rejects(s, "invalid initial certificate", [&] { dv::predict(a, b, c, .57, z, z); });
}

int main() {
  Suite s;
  identifiable(s);
  guards(s);
  return s.done();
}

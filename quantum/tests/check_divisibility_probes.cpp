#include "divisibility_cases.hpp"

static void growth(Suite& s) {
  auto i = Channel::identity(2), dep = pauli(.25, .25, .25), z = pauli(0, 0, .5);
  auto restore = dv::qubit_growth(dep, i);
  s.check("total recovery", restore.squared_increase - 1., 2.e-14);
  s.check("trace gain", restore.pair.increase() - 1., 2.e-14);
  s.check("state lower bound", restore.pair.distance_lower() - .5, 1.e-14);
  auto loss = dv::qubit_growth(i, damping(.27));
  s.check("amplitude damping maximum", loss.squared_increase + .27, 1.e-13);
  s.check("amplitude damping pair", loss.pair.after - std::sqrt(.73), 1.e-14);
  s.check("translation cancels", loss.pair.distance_lower(), 1.e-15);
  auto a = pauli(.12, .12, 0), b = pauli(.2, .2, 0);
  auto contraction = dv::qubit_growth(a, b);
  s.check("all ordinary pairs contract", contraction.squared_increase + .2176, 1.e-14);
  s.require("contraction with CP indivisibility",
            contraction.squared_increase < 0 && dv::compare(a, b).certificate.distance.lower > .02999);
  auto early = observed(.94), late = observed(2.67);
  auto best = dv::qubit_growth(early, late);
  double violation = 0;
  for (int i = 0; i < 90; ++i) {
    double phi = i * 2.39996322973, z = 2. * (i + .5) / 90 - 1, r = std::sqrt(1 - z * z);
    auto axis = z * pauli_z() + r * std::sin(phi) * pauli_y() + r * std::cos(phi) * pauli_x();
    auto x = dv::distinguish(early, late, .5 * (Operator::identity(2) + axis), .5 * (Operator::identity(2) - axis));
    violation = std::max(violation, x.after * x.after - x.before * x.before - best.squared_increase);
  }
  s.check("antipodal optimization", violation, 1.e-13);
  s.check("recovered optimizer",
          best.pair.after * best.pair.after - best.pair.before * best.pair.before - best.squared_increase, 1.e-12);
  rejects(s, "qubit only", [&] {
    auto c = Channel::identity(3);
    dv::qubit_growth(c, c);
  });
  rejects(s, "invalid state", [&] { dv::distinguish(z, i, pauli_x(), pauli_y()); });
}

static void rank(Suite& s) {
  auto i = Channel::identity(2), dep = pauli(.25, .25, .25), z = pauli(0, 0, .5);
  auto identity = dv::identifiability(i, z);
  s.require("fully determined linear extension", identity.rank == 4 && !identity.witness && !identity.free_parameters);
  auto compatible = dv::identifiability(z, dep);
  s.require("underdetermined extension", compatible.rank == 2 && compatible.free_parameters == 6);
  s.check("kernel respected", compatible.kernel_leakage, 1.e-14);
  auto lost = dv::identifiability(z, i);
  s.check("kernel leakage", lost.kernel_leakage - 1., 1.e-14);
  s.check("erased pair", lost.witness->before, 1.e-14);
  s.check("distinguishable later", lost.witness->after - 1, 1.e-14);
  auto third = Channel::identity(3);
  auto reset = Channel(3, tomography::Space::channel(3).center());
  auto qutrit = dv::identifiability(reset, third);
  s.require("qutrit", qutrit.rank == 1 && qutrit.free_parameters == 64);
  s.check("orthogonal witnesses", qutrit.witness->increase() - 1, 1.e-13);
  // Below the chosen rank threshold. The certificate still charges
  // the *actual* residual distance on the earlier pair.
  auto near = pauli(0, 0, .5 - 1.e-7);
  auto coarse = dv::identifiability(near, i, 1.e-5);
  auto strict = dv::identifiability(near, i, 1.e-9);
  s.require("numerical rank declared", coarse.rank == 2 && strict.rank == 4);
  s.check("small earlier separation", coarse.witness->before - 2.e-7, 1.e-14);
  s.check("lower uses measured early distance", coarse.witness->distance_lower() - (.5 - 1.e-7), 1.e-14);
  rejects(s, "invalid threshold", [&] { dv::identifiability(near, i, 0); });
}

static void binary(Suite& s) {
  auto a = observed(1.5), b = observed(3.08);
  auto result = dv::compare(a, b);
  auto& c = result.certificate;
  auto p = dv::probe(a, b, c);
  s.require("implemented probe", dv::verify(a, p));
  s.require("strict score", p.probability(b) - p.cap() > .5332);
  s.require("dual lower bound", p.probability(b) - p.cap() <= c.distance.upper);
  auto u = Channel::from_choi(2, kraus_to_choi({pauli_y()}));
  double excess = 0;
  for (auto relay : {u, Channel::identity(2), pauli(0, 0, .5), damping(.9), observed(.66)})
    excess = std::max(excess, p.probability(dv::compose(a, relay)) - p.cap());
  s.check("payoff for arbitrary relays", excess, 1.e-9);
  auto cointoss = dv::probe(a, b, c, 1.);
  s.check("regularization endpoint", cointoss.probability(b) - .5, 1.e-13);
  s.check("cap for coin", cointoss.cap() - .5, 1.e-12);
  auto damaged = p;
  damaged.readout(0, 0) = 2;
  s.require("bad binary effect", !dv::verify(a, damaged));
  damaged = p;
  damaged.preparation.a.clear();
  s.require("bad preparation storage", !dv::verify(a, damaged));
  damaged = p;
  damaged.tester(0, 0) += .1;
  s.require("incorrect implementation", !dv::verify(a, damaged));
  damaged = p;
  damaged.majorant = Operator(2);
  s.require("false cap", !dv::verify(a, damaged));
  rejects(s, "invalid mixing", [&] { dv::probe(a, b, c, 0.); });
  rejects(s, "changed input", [&] { dv::probe(b, a, c); });
}

int main() {
  Suite s;
  growth(s);
  rank(s);
  binary(s);
  return s.done();
}

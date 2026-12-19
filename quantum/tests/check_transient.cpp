#include "relaxation_cases.hpp"
#include <physis/quantum/transient.hpp>

static void witnesses(Suite& s, const r::Dynamics& d, double t) {
  auto report = r::gain(d,t);
  auto pair = report.singular_pair;
  auto a = d.evolve(pair.plus,t), b = d.evolve(pair.minus,t);
  s.check("orthogonal physical inputs", distance(pair.plus,pair.minus)-1, 3e-13);
  s.check("singular gain attained", error(a,b)/error(pair.plus,pair.minus)-report.hilbert_schmidt, 3e-13);
  s.check("trace witness", distance(a,b)-pair.distance, 2e-13);
  s.require("ascent and upper", report.best_pair.distance >= pair.distance &&
            report.best_pair.distance <= report.contraction_upper && report.contraction_upper <= 1.);
  auto best = report.best_pair;
  auto effect = open::detail::eigen(best.effect);
  s.require("valid Helstrom effect", effect.values.front() >= -1e-13 && effect.values.back() <= 1+1e-13);
  auto diff = d.evolve(best.plus,t)-d.evolve(best.minus,t);
  s.check("measurement realizes witness", expectation(diff,best.effect).real()-best.distance, 3e-13);
  if (d.dimension() == 2)
    s.check("qubit bound exact", report.contraction_upper-best.distance, 2e-14);
}

int main() {
  Suite s;
  for (double t : {0., .1, 1.3, 10.}) {
    witnesses(s, transmon(.525), t);
    witnesses(s, shelved(), t);
    witnesses(s, merger(), t);
    auto qubit = r::gain(damped(2.,10.),t);
    s.check("coherence is slowest", qubit.hilbert_schmidt - std::exp(-t), 1e-14);
    auto merge = r::gain(merger(),t);
    s.check("merger saturates trace limit", merge.best_pair.distance - std::exp(-.01*t), 2e-14);
  }
  auto m = merger();
  auto rate = r::abscissae(m);
  s.require("stable with transient growth", rate.numerical > .05 && rate.spectral < -.009 && rate.nonnormality > .1);
  s.check("derivative of gain", (r::gain(m,1e-5).hilbert_schmidt-1)/1e-5 - rate.numerical, 2e-6);
  auto gain = r::gain(m,1.);
  s.require("HS amplification is compatible with contraction", gain.hilbert_schmidt > 1.06 &&
            gain.best_pair.distance < 1);
  s.check("zero transfer by underflow", r::gain(damped(2.),1e3).best_pair.distance, 0.);
  for (double rate : {1e-60,1.,1e60}) {
    auto normal = damped(rate,2*rate);
    auto q = r::pseudospectrum(normal, rate*Complex(1.,2.));
    s.check("normal distance", q.epsilon/rate - 1.5, 1e-14);
    s.check("normal resolvent", *q.resolvent_norm*rate - 2./3, 1e-14);
    s.check("Kreiss ratio", *q.kreiss_lower - 2./3, 1e-14);
    auto zero = r::pseudospectrum(normal, rate*Complex(-.5,2.));
    s.require("unresolved pole", zero.epsilon <= zero.threshold && !zero.resolvent_norm && !zero.kreiss_lower);
  }
  auto peak = r::pseudospectrum(m,.2);
  s.require("positive-time amplification from resolvent", peak.kreiss_lower && *peak.kreiss_lower > 1.01);
  // For a Jordan block [[0,h],[0,0]], sigma_min(iy I - N)
  // equals 2 y^2/(sqrt(h^2+4y^2)+h), including arbitrarily small y.
  auto d = transmon(.525);
  for (double y : {1e-5,.001,.1,1.}) {
    auto p = r::pseudospectrum(d, {-3.35,y});
    s.check("second order resolvent pole", p.epsilon - 2*y*y/(std::hypot(2.1,2*y)+2.1), 2e-14);
    s.require("no left half-plane Kreiss ratio", !p.kreiss_lower);
  }
  rejects<std::range_error>(s,"nonfinite shift",[&] { r::pseudospectrum(m,{0.,INFINITY}); });
  return s.done();
}

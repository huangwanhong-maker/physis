#include "divisibility_cases.hpp"

static void estimation(Suite& s) {
  std::mt19937_64 rng(930753);
  auto a = observed(1.5), b = observed(3.08);
  auto first = sample(a, 20000, rng), second = sample(b, 20000, rng);
  auto u = dv::reconstruct(first, .025, 2), v = dv::reconstruct(second, .025, 2);
  s.require("complete trace preserving channel", u.contrasts == 12 && v.contrasts == 12);
  // Independent Pauli-frame regression, including the offset columns.
  double analytic = std::sqrt(.5 * std::log(2. * 24 / .025) * 5. / 20000);
  s.check("Hoeffding simultaneous radius", u.frobenius_radius - analytic, 1.e-12);
  s.check("equal allocations", u.frobenius_radius - v.frobenius_radius, 1.e-12);
  s.check("channel conversion", u.estimate.radius - std::sqrt(2.) * (u.frobenius_radius + u.projection_error), 1.e-12);
  s.require("seeded count deviations",
            residual(u.raw, a.state()) < u.frobenius_radius && residual(v.raw, b.state()) < v.frobenius_radius);
  auto one = dv::reconstruct(first, .05, 1);
  s.require("multiplicity widens radius", one.frobenius_radius < u.frobenius_radius);
  auto c = dv::compare(u.estimate.point, v.estimate.point).certificate;
  auto bounds = dv::propagate(c.distance, u.estimate.radius, v.estimate.radius);
  contains(s, "example propagation", bounds, .53323767);
  s.require("detection with sampling noise", bounds.lower > .44 && bounds.upper < .63);
  auto t = dv::probe(u.estimate.point, v.estimate.point, c);
  auto p = t.probability(b);
  auto hits = trials(p, 20000, rng);
  auto held = dv::validate_probe(u.estimate, t, hits, 20000, .025);
  s.require("fresh validation", held.distance_lower > .47 && held.distance_lower < .51);
  double kl = held.frequency * std::log(held.frequency / held.probability_lower) +
              (1 - held.frequency) * std::log((1 - held.frequency) / (1 - held.probability_lower));
  s.check("inverted Bernoulli bound", 20000 * kl + std::log(.025), 5.e-11);
  auto paid = dv::validate_probe(u.estimate, t, hits, 20000, .025, 1, .1);
  s.check("readout bias charge", held.distance_lower - paid.distance_lower - .1, 1.e-12);
  auto multiple = dv::validate_probe(u.estimate, t, hits, 20000, .025, 10);
  s.require("multiple holdouts", multiple.probability_lower < held.probability_lower);
  auto empty = dv::validate_probe(u.estimate, t, 0, 50);
  s.require("no hits", !empty.distance_lower && !empty.probability_lower);
  auto all = dv::validate_probe(u.estimate, t, 50, 50);
  s.check("all hits", all.probability_lower - std::pow(.05, 1. / 50), 1.e-12);
  auto unrestricted = dv::validate_probe({u.estimate.point, 1.}, t, hits, 20000);
  s.require("vacuous early error", !unrestricted.distance_lower);
  rejects(s, "missing holdout", [&] { dv::validate_probe(u.estimate, t, 0, 0); });
  rejects(s, "excess hits", [&] { dv::validate_probe(u.estimate, t, 1, 0); });
  rejects(s, "invalid allocation", [&] { dv::validate_probe(u.estimate, t, 1, 2, .05, 0); });
  rejects(s, "invalid bias", [&] { dv::validate_probe(u.estimate, t, 1, 2, .05, 1, -.1); });
  rejects(s, "invalid radius", [&] { dv::validate_probe({a, NAN}, t, 0, 1); });
  rejects(s, "invalid level", [&] { dv::reconstruct(first, 1.); });
  rejects(s, "zero family", [&] { dv::reconstruct(first, .1, 0); });
  rejects<std::length_error>(s, "family overflow", [&] { dv::reconstruct(first, .1, std::size_t(-1)); });
  tomography::Experiment missing(first.space(), {first.settings()[0]});
  rejects(s, "tomography incomplete", [&] { dv::reconstruct(missing); });
  tomography::Experiment state(tomography::Space::state(2), {{{basis_state(2, 0), basis_state(2, 1)}, {22, 13}}});
  rejects(s, "state instead of channel", [&] { dv::reconstruct(state); });
}

static void profile(Suite& s) {
  auto i = Channel::identity(2), dep = pauli(.25, .25, .25), deph = pauli(0, 0, .5);
  std::vector<dv::Snapshot> points{{dep}, {deph, 1.}, {i}, {dep}, {i}};
  auto scan = dv::profile(points);
  s.require("all windows", scan.windows.size() == 10 && !scan.unresolved);
  // The intermediate full uncertainty erases two adjacent lower bounds.
  // The enclosing comparison still forces 3/4 over their union.
  s.check("partition with noisy intermediate", scan.accumulated.lower - 1.5, 2.e-9);
  s.require("partition jumps intermediate", scan.windows[scan.partition[0]].end == 2);
  s.require("partition reaches final", scan.windows[scan.partition.back()].end == 4);
  s.require("accumulation can exceed one", scan.accumulated.upper >= 1.5);
  points[1].radius = 0;
  auto exact = dv::profile(points);
  s.check("known subdivision gain", exact.accumulated.lower - 1.75, 2.e-9);
  s.check("upper from adjacent windows", exact.accumulated.upper - 1.75, 2.e-9);
  auto partial = dv::profile(points, {1.e-10, 1});
  s.require("solver budget recorded", partial.unresolved > 0);
  contains(s, "partial enclosure", partial.accumulated, 1.75);
  auto sat = dv::propagate({.1, .9}, .4, .1);
  s.require("saturate physical range", sat.lower == 0 && sat.upper == 1);
  rejects(s, "malformed interval", [&] { dv::propagate({.8, .6}, 0, 0); });
  rejects(s, "negative radius", [&] { dv::propagate({0, .6}, -.2, .2); });
  rejects(s, "empty time series", [&] { dv::profile({}); });
  points[1].radius = 2;
  rejects(s, "bad snapshot", [&] { dv::profile(points); });
}
int main() {
  Suite s;
  estimation(s);
  profile(s);
  return s.done();
}

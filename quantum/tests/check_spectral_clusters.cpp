#include "relaxation_cases.hpp"
#include <physis/quantum/spectral_clusters.hpp>

static void exceptional(Suite& s, double scale) {
  auto d = transmon(.525,0.,scale);
  auto profile = r::power_profile(d, {-3.35*scale,.5*scale});
  auto& m = profile.modes;
  s.require("resolved EP2", m.multiplicity == 2 && m.nodes >= 32 && m.clearance > .01*scale);
  s.check("EP2 centroid", *m.centroid/scale + 3.35, 3e-14);
  s.check("EP2 obstruction", profile.norms[0]*profile.scale/scale - 2.1, 3e-14);
  s.require("rank 1 then zero", profile.ranks[0] == 1 && profile.ranks[1] == 0);
  s.check("pair subspace has unit projection norm", m.projector_norm - 1., 3e-14);
  auto p = m.projector;
  auto a = r::impl::normalized(d.generator(),scale);
  auto n = a*p + 3.35*p;
  auto jordan = std::exp(-3.35*.7) * (p + .7*n);
  s.check("polynomial times exponential", r::util::norm(d.transfer(.7/scale)*p - jordan), 3e-14);
  auto single = r::cluster(d, {-2.3*scale,.35*scale});
  s.check("complementary contours", r::util::norm(p + single.projector - r::Matrix::identity(3)), 5e-14);
  s.check("disjoint projectors", r::util::norm(p * single.projector), 3e-14);

  auto third = transmon(2.1*std::sqrt(2./27),2.1/std::sqrt(27.),scale);
  auto ep3 = r::power_profile(third, {-3*scale,scale}, 1e-9,3);
  s.check("EP3 centroid", *ep3.modes.centroid/scale + 3, 3e-14);
  s.require("rank sequence for one Jordan chain", ep3.ranks == std::vector<std::size_t>{2,1,0});
  n = r::impl::normalized(third.generator(), scale) + 3.*r::Matrix::identity(3);
  auto ep3_step = std::exp(-3.) * (r::Matrix::identity(3) + n + .5*(n*n));
  s.check("quadratic polynomial transient", r::util::norm(ep3_step - third.transfer(1/scale)), 3e-14);
}

static void observability(Suite& s) {
  auto d = transmon(.525);
  auto e = basis_state(2,0), g = basis_state(2,1);
  auto x = .5 * (Operator::identity(2) + pauli_x());
  auto y = .5 * (Operator::identity(2) - pauli_x());
  r::Circle window{-3.35,.5};
  r::ModeSignal population(d,window,e,g,e);
  r::ModeSignal transverse(d,window,x,y,x);
  s.check("EP preparation contrast", population.moments()[0]-1., 2e-14);
  s.check("EP linear residue", population.scale()*population.moments()[1]+1.05, 3e-14);
  s.check("invisible to transverse readout", r::impl::euclidean(transverse.moments()), 2e-14);
  for (double t : {0., .25, 1., 2.}) {
    auto signal = population.sample(t);
    s.check("population contrast", signal.selected - std::exp(-3.35*t)*(1-1.05*t), 2e-14);
    s.check("isolated decay", signal.complement, 2e-14);
    s.check("complementary readout", transverse.sample(t).complement - std::exp(-2.3*t), 2e-14);
  }
  auto split = transmon(.53);
  r::ModeSignal pair(split,window,e,g,e);
  s.check("split pair stays exact", pair.sample(.7).selected -
          expectation(split.evolve(e,.7)-split.evolve(g,.7),e).real(), 3e-14);
  r::ModeSignal oblique(shelved(),{0.,.1},basis_state(3,2),basis_state(3,0),basis_state(3,2));
  auto t = oblique.sample(2.);
  s.check("isolated modal amplitude", t.selected - oblique.moments()[0] *
          std::exp(2.*(*oblique.modes().centroid)), 3e-14);
  s.check("sum of oblique components", t.total - t.selected - t.complement, 3e-14);
  rejects(s,"invalid reference state",[&] { r::ModeSignal bad(d,window,e,pauli_z(),e); });
  rejects<std::domain_error>(s,"no signal for empty contour",[&] { r::ModeSignal bad(d,{0.,.1},e,g,e); });
}

int main() {
  Suite s;
  observability(s);
  for (double scale : {1e-70, 1., 1e70}) exceptional(s,scale);
  auto d = damped(2.);
  auto repeated = r::power_profile(d, {-1.,.25});
  s.require("normal double root has no chain", repeated.modes.multiplicity == 2 && repeated.ranks[0] == 0);
  auto empty = r::cluster(d,{0.,.25});
  s.require("empty contour", empty.multiplicity == 0 && !empty.centroid);
  auto split = r::power_profile(transmon(.53),{-3.35,.5});
  s.require("distinguish split pair", split.ranks[0] == 2 && split.ranks[1] == 2);
  auto slow = r::cluster(shelved(),{0.,.1});
  s.require("oblique simple mode", slow.multiplicity == 1 && slow.projector_norm > 1.01);
  auto zero = r::cluster(damped(0),{0.,1});
  s.require("zero generator multiplicity", zero.multiplicity == 3 && *zero.centroid == 0.);
  rejects(s,"radius must be positive",[&] { r::cluster(d,{0.,0.}); });
  rejects(s,"invalid tolerance",[&] { r::cluster(d,{0.,.5},NAN); });
  rejects<std::domain_error>(s,"empty power profile",[&] { r::power_profile(d,{0.,.5}); });
  rejects<std::runtime_error>(s,"pole on contour",[&] { r::cluster(d,{0.,1.},1e-9,128); });
  rejects<std::runtime_error>(s,"undersampled contour",[&] { r::cluster(d,{0.,1.+1e-9},1e-8,64); });
  rejects<std::domain_error>(s,"radius lost to roundoff",[&] { r::cluster(d,{-1.,1e-40}); });
  return s.done();
}

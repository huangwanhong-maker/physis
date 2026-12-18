#include "fixtures/model.hpp"
#include <physis/quantum/counting.hpp>
#include <calx/verification/check.hpp>

#include <array>
#include <cmath>
#include <limits>

using namespace physis::quantum;
namespace op = physis::quantum::open;
namespace ref = open_reference;
using calx::verification::Suite;
using ref::rejects;

namespace {
void exact_statistics(Suite& s) {
  const double rate = 1.3, time = 1.7;
  const auto excited = basis_state(2,0), ground = basis_state(2,1);
  const auto decay = lindbladian(0.2*pauli_z(),{std::sqrt(rate)*lowering()});
  const auto p = 1-std::exp(-rate*time);
  const auto count = op::count_moments(decay,excited,time);
  s.check("single photon emission probability",count.mean-p,1e-13);
  s.check("Bernoulli photon variance",count.variance-p*(1-p),1e-13);
  s.check("no two photons from one excited level",count.second_factorial,1e-14);
  s.check("zero-count probability",std::abs(op::count_generating(decay,excited,time,0.)-(1-p)),1e-13);
  const std::array detector{0.37};
  const auto partial = op::count_moments(decay,excited,time,detector);
  s.check("detector efficiency thins single counts",partial.mean-0.37*p,1e-13);
  s.check("dark state never emits",op::count_moments(decay,ground,5).mean,1e-15);
  s.check("no counts at zero duration",op::count_moments(decay,excited,0).mean,1e-15);

  // Unitary jump with intensity J^dagger J = rate*I. Counts are Poisson,
  // independent of the initial state and a noncommuting coherent drive.
  const auto flips = lindbladian(0.7*pauli_y(),{std::sqrt(rate)*pauli_x()});
  const auto poisson = op::count_moments(flips,excited,time);
  const double mean = rate*time;
  s.check("Poisson mean",poisson.mean-mean,1e-12);
  s.check("Poisson variance",poisson.variance-mean,1e-12);
  s.check("Poisson second factorial moment",poisson.second_factorial-mean*mean,1e-12);
  const Complex z(0.3,0.75);
  s.check("Poisson generating function",std::abs(op::count_generating(flips,ground,time,z)-std::exp((z-1.)*mean)),1e-12);
  const auto mixed = 0.5*Operator::identity(2);
  s.check("uncorrelated Poisson intensity",op::intensity_correlation(flips,mixed,0.73)-1,1e-12);

  const auto pump = lindbladian(Operator(2),{std::sqrt(rate)*lowering(),std::sqrt(0.6)*dagger(lowering())});
  const std::array photons{1.,0.};
  const auto steady = (1/(rate+0.6))*(0.6*excited+rate*ground);
  for (double delay : {0.,0.01,0.2,0.71,5.})
    s.check("antibunching vs two-state rate equation",
            op::intensity_correlation(pump,steady,delay,photons)-(1-std::exp(-(rate+0.6)*delay)),1e-12);
  s.require("reject nonstationary correlation",rejects([&] { op::intensity_correlation(pump,excited,1); }));
  s.require("reject dark stationary correlation",rejects([&] { op::intensity_correlation(decay,ground,1); }));
}

void long_records(Suite& s) {
  const auto id = Operator::identity(1);
  const auto scalar = lindbladian(Operator(1),{id});
  for (double time : {1e7,1e15,1e17}) {
    const auto counts = op::count_moments(scalar,id,time);
    s.check("long Poisson mean and variance",std::max(std::abs(counts.mean/time-1),
            std::abs(counts.variance/time-1)),1e-12);
    s.check("long Poisson factorial moment",counts.second_factorial/(time*time)-1,1e-12);
  }
  // Independent two-state identity. For decay rate g, pump rate k,
  // stationary flux r=gk/(g+k) and g2(t)=1-exp(-(g+k)t). Integrate
  // twice over a finite interval to obtain the excess count variance.
  const double g = 1.3, k = .6, rate = g*k/(g+k);
  const auto pump = lindbladian(Operator(2),{std::sqrt(g)*lowering(),std::sqrt(k)*dagger(lowering())});
  const auto steady = (1/(g+k))*(k*basis_state(2,0)+g*basis_state(2,1));
  for (double time : {1.7,1e12}) {
    constexpr double efficiency = .43;
    const double r = efficiency*rate;
    const double variance = r*time-2*r*r*(time/(g+k)+std::expm1(-(g+k)*time)/((g+k)*(g+k)));
    const auto counts = op::count_moments(pump,steady,time,std::array{efficiency,0.});
    s.check("thinned stationary mean",counts.mean/(r*time)-1.,1e-12);
    s.check("antibunched variance from integrated g2",counts.variance/variance-1.,1e-12);
  }
  const double late = 1e15;
  const std::array photons{1.,0.};
  s.check("late stationary correlation",op::intensity_correlation(pump,steady,late,photons)-1.,1e-12);
  s.check("normalization at unit fugacity",std::abs(op::count_generating(pump,steady,late,1.)-1.),0.);
  s.check("zero efficiency at long times",std::abs(op::count_generating(pump,steady,late,.2,std::array{0.,0.})-1.),0.);
  // For uniform jump intensity the generating function remains Poisson,
  // even when the perturbation is too small to add to the generator.
  const auto flips = lindbladian(.7*pauli_y(),{pauli_x()});
  const Complex z(1.,1e-15);
  s.check("weak tilt at long time",std::abs(op::count_generating(flips,steady,late,z)-
          std::exp(late*(z-1.))),1e-12);
  // A mixture of a dark state and a unit-rate emitter retains a
  // quadratic variance even after centering.
  const auto mixture = lindbladian(Operator(2),{basis_state(2,0)});
  const double time = 1e9;
  const auto counts = op::count_moments(mixture,.5*Operator::identity(2),time);
  s.check("nonergodic mixture variance",counts.variance/(.5*time+.25*time*time)-1.,1e-12);
  const auto bright = pure_state({1.,.5});
  const auto sectors = lindbladian(Operator(2),{bright});
  const auto resolved = op::count_moments(sectors,bright,100.);
  s.check("resolved rotated bright sector",resolved.variance-100.,1e-8);
  s.require("reject unresolved variance between persistent sectors",
            rejects([&] { op::count_moments(sectors,bright,1e10); }));
}

void reference(Suite& s) {
  const auto l = ref::model();
  const auto steady = ref::as_matrix(ref::steady);
  const std::array detectors{0.8,0.,0.35,0.};
  const auto moments = op::count_moments(l,ref::initial(),3.7,detectors);
  const auto characteristic = op::count_generating(l,ref::initial(),3.7,Complex(0,1),detectors);
  s.check("QuTiP Fourier inversion mean",moments.mean-ref::statistics[0].real(),1e-11);
  s.check("QuTiP Fourier inversion variance",moments.variance-ref::statistics[1].real(),1e-11);
  s.check("QuTiP complex characteristic function",std::abs(characteristic-ref::statistics[2]),1e-12);
  const std::array delays{0.,0.1,0.8,1.5,4.};
  for (std::size_t i = 0; i < delays.size(); ++i) {
    const auto actual = op::intensity_correlation(l,steady,delays[i],std::array{1.,0.,0.,0.});
    s.check("QuTiP three-operator correlation",std::abs(actual-ref::correlation[i]),1e-11);
  }
}

void events(Suite& s) {
  calx::random::Stream rng(21836,1,2,3);
  const auto l = lindbladian(Operator(2),{std::sqrt(2.)*lowering()});
  auto copy = rng;
  const double waiting = -std::log(copy.uniform())/2;
  auto shifted_rng = rng;
  const auto path = op::event_path(l,{3.,0.},waiting+0.5,rng);
  const auto shifted = lindbladian(1e12*Operator::identity(2),l.jumps);
  const auto record = op::event_path(shifted,{3.,0.},waiting+0.5,shifted_rng);
  s.require("event times independent of scalar energy",record.times == path.times);
  const auto phase = [](double t) {
    const long double angle = -1e12L*t;
    return Complex(static_cast<double>(std::cos(angle)),static_cast<double>(std::sin(angle)));
  };
  s.check("recorded post-jump phase in original frame",
          std::abs(record.states.at(1).at(1)-phase(record.times.at(1))),1e-13);
  s.check("terminal phase uses absolute time",
          std::abs(record.states.back().at(1)-phase(record.times.back())),1e-13);
  const auto scaled = op::event_path(l,{1e250,1e250},0,rng);
  s.check("normalize a finite large ket",std::abs(scaled.states.front()[0]-1/std::sqrt(2.)),1e-14);
  s.require("single jump with terminal frame",path.jumps.size() == 1 && path.times.size() == 3 &&
            path.states.size() == 3 && path.times.back() == waiting+0.5);
  s.check("continuous crossing vs inverse exponential CDF",path.jumps.at(0).time-waiting,2e-11);
  s.check("normalized post-jump ket",std::abs(path.states.at(1).at(1))-1,1e-14);
  const auto dark = op::event_path(l,{0.,1.},100,rng);
  s.require("dark trajectory",dark.jumps.empty() && dark.times.back() == 100);
  const auto h = 0.3*pauli_y();
  const auto unitary = lindbladian(h,{});
  const auto closed = op::event_path(unitary,{1.,0.},1.37,rng);
  s.check("no-jump unitary superposition",std::abs(closed.states.back()[1]-std::sin(0.3*1.37)),1e-14);

  // Random branching from level 2 into two stable levels with rates 1 and 3.
  Operator a(3), b(3);
  a(0,2) = 1;
  b(1,2) = std::sqrt(3.);
  const auto transient = lindbladian(Operator(3),{a,b});
  std::array<double,3> totals{};
  constexpr int paths = 2500;
  for (int i = 0; i < paths; ++i) {
    const auto r = op::event_path(transient,{0.,0.,1.},0.39,rng,1e-9);
    if (!r.jumps.empty()) ++totals[r.jumps.front().channel];
    else ++totals[2];
  }
  const auto exact = evolved(transient,basis_state(3,2),0.39);
  for (std::size_t i = 0; i < 3; ++i) {
    const double p = exact(i,i).real();
    s.check("branching trajectory frequency vs master equation",totals[i]/paths-p,5*std::sqrt(p*(1-p)/paths));
  }
  // Identity recycling produces arbitrarily many records despite vanishing
  // density generator. Check the full record against a Poisson law.
  const auto monitor = lindbladian(Operator(1),{Operator::identity(1)});
  double sum = 0, sq = 0;
  constexpr double mean = 2.8;
  for (int i = 0; i < paths; ++i) {
    const auto r = op::event_path(monitor,{1.},mean,rng,1e-9);
    const double n = r.jumps.size();
    sum += n;
    sq += (n-mean)*(n-mean);
  }
  s.check("multi-event trajectories Poisson mean",sum/paths-mean,5*std::sqrt(mean/paths));
  s.check("multi-event trajectories Poisson variance",sq/paths-mean,5*std::sqrt((mean+2*mean*mean)/paths));
  s.require("event budget enforced",rejects([&] { op::event_path(monitor,{1.},100,rng,1e-10,0); }));
  s.require("invalid initial ket",rejects([&] { op::event_path(l,{0.,0.},1,rng); }));
  s.require("negative duration",rejects([&] { op::event_path(l,{0.,1.},-1,rng); }));
  s.require("negative density spectrum",rejects([&] { op::count_moments(l,0.5*Operator::identity(2)+pauli_y(),1); }));
  s.require("invalid detector probability",rejects([&] { op::count_moments(l,basis_state(2,0),1,std::array{1.2}); }));
  s.require("invalid detector index count",rejects([&] { op::count_moments(l,basis_state(2,0),1,std::array{1.,0.}); }));
  s.require("nonfinite argument",rejects([&] {
    op::count_generating(l,basis_state(2,0),1,std::numeric_limits<double>::infinity());
  }));
}
} // namespace

int main() {
  Suite s;
  exact_statistics(s);
  long_records(s);
  reference(s);
  events(s);
  return s.done();
}

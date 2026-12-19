#include "relaxation_cases.hpp"
#include <random>

static void lowering_checks(Suite& s) {
  const auto x = pure_state({1., Complex{.2,.5}});
  const auto ground = basis_state(2,1);
  for (double rate : {1e-70, 1., 1e70}) {
    auto d = damped(rate, 2*rate);
    auto a = r::abscissae(d);
    s.check("spectral decay rate", a.spectral/rate + .5, 3e-14);
    s.check("normal logarithmic norm", a.numerical/rate + .5, 3e-14);
    s.check("normal dissipator", a.nonnormality, 2e-15);
    s.check("unique stationary state", error(d.steady(),ground), 5e-15);
    s.check("nonunital drift", error((1/rate)*d.component(d.drift()), -.5*pauli_z()), 5e-15);
    auto y = d.evolve(x,.6/rate);
    s.check("population", y(0,0).real() - x(0,0).real()*std::exp(-.6), 3e-15);
    s.check("coherence", std::abs(y(0,1) - x(0,1)*std::exp(Complex(-.3,-1.2))), 3e-15);
    auto composition = d.evolve(d.evolve(x,.27/rate),.33/rate);
    s.check("affine semigroup law", error(y,composition), 4e-15);
  }
  auto d = damped(1.);
  auto stale = d.model();
  stale.generator.a.clear();
  stale.hamiltonian = 1e15 * Operator::identity(2);
  s.check("physical fields determine action", error(r::Dynamics(stale).evolve(x,.6),d.evolve(x,.6)), 1e-15);
  stale.hamiltonian(0,1) = 1.;
  rejects(s,"arbitrary energy origin cannot hide a non-Hermitian part",[&] { r::Dynamics bad(stale); });
}

static void general_checks(Suite& s) {
  std::mt19937_64 rng(43921);
  std::normal_distribution<double> draw(0,.25);
  for (std::size_t n : {2,3,4,5}) {
    auto sample = [&] {
      Operator x(n);
      for (auto& z : x.a) z = Complex(draw(rng),draw(rng));
      return x;
    };
    auto a = sample();
    auto l = lindbladian(a+dagger(a), {sample(),sample(),sample()});
    r::Dynamics d(l);
    auto x = sample();
    auto state = x*dagger(x);
    state = (1/trace(state).real())*state;
    s.require("only traceless degrees", d.generator().n == n*n-1);
    s.check("orthonormal coordinates", error(d.origin()+d.component(d.project(state)),state), 2e-14);
    auto v = d.project(state);
    s.check("state norm decomposes", r::util::dot(v,v) + 1./n - purity(state), 3e-14);
    auto rate = r::util::act(d.generator(),v);
    r::util::add(rate,1,d.drift());
    s.check("physical derivative", error(l.apply(state),d.component(rate)), 3e-14);
    s.check("full complex generator agrees", error(d.evolve(state,1.2),evolved(l,state,1.2)), 2e-13);
    auto ss = d.steady();
    s.check("fixed point", error(d.evolve(ss,.37),ss), 2e-13);
    auto a1 = r::abscissae(d);
    s.require("spectral bound", a1.spectral <= a1.numerical + 1e-13 && a1.spectral < 0.);
  }
}

int main() {
  Suite s;
  lowering_checks(s);
  general_checks(s);
  auto d = damped(0.);
  s.check("identity transfer", r::util::norm(d.transfer(3.) - r::Matrix::identity(3)), 1e-15);
  s.check("zero generator", r::abscissae(d).numerical, 0.);
  rejects<std::domain_error>(s,"nonunique stationary state",[&] { d.steady(); });
  rejects(s,"invalid duration",[&] { d.transfer(-1.); });
  rejects(s,"non-Hermitian coordinate input",[&] { d.project(lowering()); });
  rejects(s,"short vector",[&] { d.component(r::Vector(2)); });
  rejects(s,"unnormalized state",[&] { d.evolve(pauli_x(),1.); });
  rejects(s,"dimension cap",[] { r::Dynamics bad({11,Operator(11),{},{}}); });
  rejects<std::range_error>(s,"large time interval",[] { damped(1.).transfer(1e8); });
  rejects<std::domain_error>(s,"nonfinite jump",[] {
    auto bad = lowering();
    bad(0,1) = NAN;
    r::Dynamics d({2,Operator(2),{bad},{}});
  });
  return s.done();
}

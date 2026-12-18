#include <physis/quantum/matrix_product.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace physis::quantum;
using calx::verification::Suite;
constexpr double pi=std::numbers::pi;

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}

void dense_checks(Suite& s) {
  calx::random::Stream rng(473,1,0,0);
  auto state=StateRegister::random(8,rng);
  auto chain=MatrixProductState::from(state);
  s.check("Schmidt import and dense export",overlap(state,chain.dense_register())-1,1e-13);
  auto second=StateRegister::random(8,rng);
  s.check("rectangular transfer contraction",std::norm(chain.overlap_amplitude(MatrixProductState::from(second)))
          -overlap(state,second),1e-13);
  for (int k=0; k<36; ++k) {
    const auto q=static_cast<std::size_t>((5*k+2)%7);
    const auto a=gates::rx(.11*k);
    const auto b=gates::controlled(gates::product(gates::s(),gates::ry(.23*k-.5)));
    state.apply(a,q+1);
    chain.apply(a,q+1);
    state.apply(b,q,q+1);
    chain.apply(b,q,{},k%2);
  }
  const auto result=chain.dense_register();
  double err=0;
  for (std::size_t i=0; i<result.dimension(); ++i)
    err=std::max(err,std::abs(result.amplitudes()[i]-state.amplitudes()[i]));
  s.check("complex circuit with changing orthogonality center",err,1e-12);
  s.check("mixed Pauli string including Y",chain.expectation("IXYZIXZZ")-state.expectation("IXYZIXZZ"),1e-12);
  s.check("unit norm from transfer",std::abs(chain.overlap_amplitude(chain)-1.),1e-12);
  const auto probabilities=chain.schmidt(3);
  const auto rho=state.reduced({0,1,2});
  const auto eig=hermitian_eigen(rho);
  s.require("full rank at a generic cut",probabilities.size()==8);
  err=0;
  for (int j=0; j<8; ++j) err=std::max(err,std::abs(probabilities.at(j)-eig.values.at(7-j)));
  s.check("Schmidt probabilities vs reduced density",err,1e-12);
}

void compression(Suite& s) {
  MatrixProductState bell("00");
  bell.apply(gates::h(),0);
  auto product=bell;
  auto split=bell.apply(gates::cnot(),0);
  s.require("Bell rank two",split.rank==2 && split.discarded==0);
  s.check("Bell entropy",bell.entropy(1)-std::log(2.),1e-14);
  auto truncated=product;
  split=truncated.apply(gates::cnot(),0,{1,0});
  s.check("hard cap discards half",split.discarded-.5,1e-14);
  s.check("discarded probability equals local fidelity loss",
          std::norm(bell.overlap_amplitude(truncated))-(1-split.discarded),1e-14);
  for (const double angle : {.08,1e-10}) {
    MatrixProductState tiny("00");
    tiny.apply(gates::ry(2*angle),0);
    auto approx=tiny;
    tiny.apply(gates::cnot(),0);
    const double p=std::pow(std::sin(angle),2);
    s.check("weak entanglement remains resolved",tiny.schmidt(1).at(1)/p-1.,1e-12);
    const auto r=approx.apply(gates::cnot(),0,{0,1.01*p});
    s.require("discard by weight",r.rank==1 && approx.bond(1)==1);
    s.check("reported tail weight",r.discarded/p-1.,1e-12);
  }
  const auto projector=gates::matrix(1,0,0,0);
  const auto r=bell.apply(projector,0);
  s.check("local filter probability",r*r-.5,1e-14);
  s.check("filter collapses the other spin",bell.expectation("IZ")-1.,1e-14);
  s.require("reject annihilated state",rejects([&]{bell.apply(Gate1{},1);}));
  s.check("failed filter leaves the physical state",std::abs(bell.amplitude("00")-1.),1e-13);
  s.require("no nonlocal endpoint pair",rejects([&]{bell.apply(gates::cnot(),1);}));
  s.require("invalid discarded weight",rejects([&]{bell.apply(gates::cnot(),0,{0,1.});}));
  s.require("validate Pauli letters",rejects([&]{bell.expectation("XA");}));
}

void long_chains(Suite& s) {
  constexpr int n=96;
  MatrixProductState ghz(std::string(n,'0'));
  ghz.apply(gates::h(),0);
  for (int j=0; j<n-1; ++j) ghz.apply(gates::cnot(),j);
  s.require("96-spin GHZ has bond dimension two",ghz.max_bond()==2);
  s.check("long-range GHZ coherence",ghz.expectation(std::string(n,'X'))-1,1e-12);
  s.check("entropy across 48 spins",ghz.entropy(n/2)-std::log(2.),1e-12);
  s.check("GHZ terminal probability",std::norm(ghz.amplitude(std::string(n,'1')))-.5,1e-12);
  s.require("dense export guard",rejects([&]{ghz.dense_register(200);}));

  // An independent normal-mode expansion of the one-excitation sector
  // of the open XX chain, with hopping matrix element 2J.
  constexpr double j=.29,t=1.1;
  constexpr int start=2;
  std::string bits(n,'0');
  bits[start]='1';
  MatrixProductState single(bits);
  const std::vector<Operator> bonds(n-1,j*(pauli_operator("XX")+pauli_operator("YY")));
  auto r=tebd(single,bonds,t,64,{2,0});
  double worst=0;
  bits[start]='0';
  for (int k=0; k<n; ++k) {
    Complex exact{};
    for (int m=1; m<=n; ++m) {
      const double p=pi*m/(n+1);
      exact+=2./(n+1)*std::sin(p*(k+1))*std::sin(p*(start+1))*std::polar(1.,-4*j*t*std::cos(p));
    }
    bits[k]='1';
    worst=std::max(worst,std::abs(single.amplitude(bits)-exact));
    bits[k]='0';
  }
  s.require("XX one-excitation support",r.peak_bond==2 && r.summed_discard<1e-20);
  s.check("open-chain XX propagation vs sine modes",worst,3e-5);
}

void time_evolution(Suite& s) {
  // Independent SciPy full-matrix exponential and SVD, see matrix_product.md.
  auto h=xxz_chain(5,.37,.83,false);
  h.add(.23,"XIIII");
  h.add(-.19,"IYIII");
  h.add(.58,"IIZII");
  h.add(.12,"IIIYX");
  const auto bonds=bond_hamiltonians(h);
  MatrixProductState coarse("01010"), fine=coarse;
  tebd(coarse,bonds,.71,32);
  const auto report=tebd(fine,bonds,.71,64);
  const double entropy=.5466599394791483;
  s.check("TEBD second-order convergence",(coarse.entropy(2)-entropy)/(fine.entropy(2)-entropy)-4,.01);
  s.check("entropy vs SciPy SVD",fine.entropy(2)-entropy,9e-6);
  s.check("complex amplitude vs SciPy expm",std::abs(fine.amplitude("01010")-
          Complex(.447802290897247,.26465050420815145)),7e-6);
  s.check("magnetization vs SciPy expm",fine.expectation("IIZII")-.17669133665525488,3e-5);
  s.check("energy drift",fine.energy(h)+.6484,5e-6);
  s.check("unitary log norm",report.log_norm,5e-12);
  tebd(fine,bonds,-.71,64);
  s.check("time reversal",std::abs(fine.amplitude("01010")-1.),1e-11);

  MatrixProductState imaginary("01010");
  tebd(imaginary,bonds,.7,64,{},ChainTime::imaginary);
  s.check("imaginary-time energy vs SciPy expm",imaginary.energy(h)+2.3527163119045653,4e-6);
  const auto xx=xxz_chain(6,.5,0,false);
  MatrixProductState ground("010101");
  tebd(ground,bond_hamiltonians(xx),10.,250,{},ChainTime::imaginary);
  s.check("ground energy vs free fermions",ground.energy(xx)-xx_open_ground_energy(6,.5),1e-6);
  MatrixProductState pair("10");
  const auto shift=tebd(pair,std::array{-1000.*Operator::identity(4)},1.,2,{},ChainTime::imaginary);
  s.check("large constant energy handled in log scale",shift.log_norm-1000.,1e-12);
  // A common energy shift must neither mask a coupling nor dilute the
  // Hermiticity test. Check the global phase as well as probabilities.
  auto huge=1e16*Operator::identity(4)+pauli_operator("XX");
  MatrixProductState offset("00"), filtered("00");
  tebd(offset,std::array{huge},1.,1);
  const auto phase=std::polar(1.,-1e16);
  s.check("large energy offset retains real-time dynamics",std::abs(offset.amplitude("11")-
          phase*Complex(0,-std::sin(1.))),1e-13);
  tebd(filtered,std::array{huge},1.,1,{},ChainTime::imaginary);
  s.check("large shift retains imaginary-time ratio",std::abs(filtered.amplitude("11")/
          filtered.amplitude("00")+std::tanh(1.)),1e-13);
  huge(0,3)=0.;
  s.require("scalar offset cannot hide non-Hermiticity",rejects([&]{tebd(offset,std::array{huge},1.,1);}));
  auto invalid=bonds;
  invalid[0](1,2)+=Complex(.1,.1);
  s.require("reject non-Hermitian bond",rejects([&]{tebd(fine,invalid,1.,3);}));
  s.require("reject nonadjacent interactions",rejects([&]{bond_hamiltonians(xxz_chain(5,1.,0.,true));}));
  s.require("reject wrong chain length",rejects([&]{tebd(ground,std::array{Operator(4)},1.,1);}));
  s.require("reject zero steps",rejects([&]{tebd(fine,bonds,1.,0);}));
}
}  // namespace

int main() {
  Suite s;
  dense_checks(s);
  compression(s);
  long_chains(s);
  time_evolution(s);
  return s.done();
}

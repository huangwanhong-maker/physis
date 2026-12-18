#include "fixtures/model.hpp"
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace physis::quantum;
namespace op = physis::quantum::open;
namespace ref = open_reference;
using calx::verification::Suite;
using ref::rejects;

namespace {
double distance(const Operator& a, const Operator& b) { return operator_frobenius_norm(a-b); }
const auto x = pauli_x(), y = pauli_y(), z = pauli_z(), id = Operator::identity(2);

void canonical(Suite& s) {
  const auto original = ref::model();
  const auto j = ref::as_matrix(ref::generator);
  s.check("generator derivative vs QuTiP",distance(op::generator_choi(original),j),1e-13);
  const auto c = op::canonical_form(j,3);
  s.check("reconstruction of qutrit generator",c.relative_error,1e-12);
  s.check("traceless coherent part",distance(c.generator.hamiltonian,original.hamiltonian),1e-12);
  s.require("minimal dissipative rank",c.rates.size() == 4);
  double defect = 0;
  const std::array rates{0.16,0.2,0.3,0.7};
  for (std::size_t i = 0; i < c.rates.size(); ++i) {
    defect = std::max({defect,std::abs(c.rates[i]-rates[i]),std::abs(trace(c.generator.jumps[i]))});
    for (std::size_t k = 0; k < i; ++k)
      defect = std::max(defect,std::abs(trace(dagger(c.generator.jumps[i])*c.generator.jumps[k])));
  }
  s.check("canonical rates and orthogonality",defect,1e-12);
  s.check("propagator Choi vs QuTiP",distance(lindblad_to_choi(c.generator,3.7),ref::as_matrix(ref::channel)),2e-12);
  s.check("canonical evolution vs QuTiP mesolve",distance(evolved(c.generator,ref::initial(),3.7),
                                                          ref::as_matrix(ref::evolved)),2e-11);
  // Mixing or shifting jumps produces the same generator after a compensating
  // Hamiltonian shift. The recovered coherent part must be gauge independent.
  const auto h = 0.3*x-0.1*y;
  const auto jump = lowering();
  const Complex shift(0.4,-0.72);
  const auto correction = Complex(0,0.5)*(std::conj(shift)*jump-shift*dagger(jump));
  const auto moved = lindbladian(h-correction+2.4*id,{jump+shift*id,0.25*z});
  const auto base = lindbladian(h,{jump,0.25*z});
  s.check("gauge-equivalent representation",distance(op::generator_choi(moved),op::generator_choi(base)),2e-14);
  const auto recovered = op::canonical_form(op::generator_choi(moved),2);
  s.check("scalar shift moved into Hamiltonian",distance(recovered.generator.hamiltonian,h),1e-12);
  const auto rotated = lindbladian(h,{(1/std::sqrt(2.))*(jump+0.25*z),(1/std::sqrt(2.))*(jump-0.25*z)});
  s.check("unitary rotation of jumps",distance(op::generator_choi(rotated),op::generator_choi(base)),1e-14);
  const auto degenerate = lindbladian(Operator(2),{x,y,z});
  const auto depol = op::canonical_form(op::generator_choi(degenerate),2);
  s.require("degenerate traceless eigenspace",depol.rates.size() == 3 && depol.relative_error < 1e-12);
  const auto infinitesimal = op::canonical_form(1e-16*op::generator_choi(base),2);
  s.require("dissipative rank invariant under time rescaling",infinitesimal.rates.size() == 2);
  s.require("zero generator has no jumps",op::canonical_form(Operator(4),2).rates.empty());
  const auto negative = -1.*op::generator_choi(base);
  s.require("backward damping fails conditional positivity",!op::diagnose_generator(negative,2).gksl &&
            rejects([&] { op::canonical_form(negative,2); }));
  auto bad = j;
  bad(0,0) += 0.01;
  s.require("trace-changing map rejected",op::diagnose_generator(bad,3).trace_error > 0.009 &&
            rejects([&] { op::canonical_form(bad,3); }));
  bad = j;
  bad(0,1) += Complex(0,0.25);
  s.require("asymmetric Choi derivative rejected",!op::diagnose_generator(bad,3).gksl);
}

void projection(Suite& s) {
  const auto model = ref::model();
  const auto p = op::ergodic_projection(model);
  const auto e = op::channel_projection(ref::as_matrix(ref::channel),3);
  s.require("primitive qutrit stationary and conserved dimensions",p.stationary.size() == 1 && p.conserved.size() == 1);
  s.check("projector vs QuTiP steady state",distance(p.apply(ref::initial()),ref::as_matrix(ref::steady)),2e-12);
  s.check("ergodic generator vs channel",distance(p.choi,e.choi),2e-12);
  s.check("projector residual",p.residual,1e-12);
  s.check("projector idempotence",p.idempotence_error,1e-12);
  const auto audit = certify_cptp(p.choi,3);
  s.require("projected channel is physical",audit.completely_positive && audit.trace_preserving && !audit.unital);

  // Transient level 2 decays into a protected qubit with branching 1:3.
  // Orthogonal projection onto the steady space would lose its population.
  Operator a(3), b(3);
  a(0,2) = 1;
  b(1,2) = std::sqrt(3.);
  const auto cascade = lindbladian(Operator(3),{a,b});
  const auto q = op::ergodic_projection(cascade);
  s.require("degenerate transient system",q.stationary.size() == 4 && q.conserved.size() == 4);
  const auto expected = 0.25*basis_state(3,0)+0.75*basis_state(3,1);
  s.check("transient branching to steady sectors",distance(q.apply(basis_state(3,2)),expected),1e-13);
  const auto start = ref::initial(), target = q.apply(start);
  s.check("protected coherence is preserved",std::abs(start(0,1)-target(0,1)),1e-13);
  s.check("eventual state vs direct long evolution",distance(evolved(cascade,start,20),target),1e-12);
  for (const auto& observable : q.conserved)
    s.check("conserved expectations",std::abs(expectation(start,observable)-expectation(target,observable)),1e-12);
  const auto unitary = op::ergodic_projection(lindbladian(y,{}));
  const auto flip = op::channel_projection(kraus_to_choi({y}),2);
  const auto rho = pure_state({1.,Complex(0.2,0.8)});
  s.check("coherent Cesaro average",distance(unitary.apply(rho),0.5*(rho+y*rho*y)),1e-13);
  s.check("periodic discrete channel",distance(flip.choi,unitary.choi),1e-13);
  s.require("identity fixed space",op::channel_projection(kraus_to_choi({id}),2).stationary.size() == 4);
  auto j = kraus_to_choi({id});
  j(0,1) += Complex(0,0.3);
  j(1,0) += Complex(0,0.3);
  s.require("anti-Hermitian contamination rejected",rejects([&] { op::channel_projection(j,2); }));
  s.require("non-TP channel rejected",rejects([&] { op::channel_projection(0.7*kraus_to_choi({id}),2); }));
}

void algebra(Suite& s) {
  const auto dephasing = z;
  const auto protected_z = op::noiseless_algebra(lindbladian(z,{dephasing}));
  s.require("classical dephasing algebra",protected_z.basis.size() == 2 && protected_z.sectors.size() == 2);
  s.require("drive destroys dephasing algebra",
            op::noiseless_algebra(lindbladian(x,{dephasing})).basis.size() == 1);
  const auto coherent = op::noiseless_algebra(lindbladian(z,{}));
  s.require("all coherent observables protected",coherent.basis.size() == 4 && coherent.sectors.front().logical == 2);
  const auto collective = kron(z,id)+kron(id,z);
  const auto pair = lindbladian(kron(x,x),{collective});
  const auto code = basis_state(4,1)+basis_state(4,2);
  const auto check = op::audit_code(pair,code);
  s.require("collective-dephasing DFS",check.protected_space && check.jump_defect < 1e-14 && check.leakage < 1e-14);
  const auto start = basis_state(4,1);
  const auto rotation = exponential(Complex(0,-0.42)*check.effective);
  s.check("encoded evolution is unitary",distance(evolved(pair,start,0.42),rotation*start*dagger(rotation)),1e-13);
  s.require("Hamiltonian coupling leaks out of DFS",!op::audit_code(lindbladian(kron(x,id),{collective}),code).protected_space);
  s.require("collective jump fails on other two-dimensional subspace",!op::audit_code(pair,Operator::identity(4)-code).protected_space);
  const auto c = op::noiseless_algebra(lindbladian(Operator(4),{collective}));
  s.require("collective noise gives C plus M2 plus C",c.basis.size() == 6 && c.centre.size() == 3 && c.sectors.size() == 3);
  Operator sum(4);
  for (const auto& block : c.sectors) {
    sum = sum+block.projector;
    if (block.logical == 2) s.check("identified central DFS projector",distance(block.projector,code),1e-12);
  }
  s.check("central projections resolve identity",distance(sum,Operator::identity(4)),1e-12);
  const auto h = kron(0.3*x+0.4*y,id);
  auto damping = kron(id,lowering());
  const auto l = lindbladian(h,{damping,0.4*dagger(damping)});
  const auto factor = op::noiseless_algebra(l);
  s.require("noiseless subsystem with noisy cofactor",factor.sectors.size() == 1 &&
            factor.sectors.front().logical == 2 && factor.sectors.front().multiplicity == 2);
  s.require("protected rotation differs from a constant observable",op::ergodic_projection(l).conserved.size() == 2 &&
            factor.basis.size() == 4);
  // Conjugate the entire model by a complex entangling unitary.
  const auto u = exponential(Complex(0,-0.63)*(kron(y,z)+0.4*kron(x,x)));
  const auto mix = [&](const Operator& a) { return u*a*dagger(u); };
  const auto rotated = op::noiseless_algebra(lindbladian(mix(h),{mix(damping),0.4*mix(dagger(damping))}));
  s.require("basis-independent protected tensor factor",rotated.basis.size() == 4 &&
            rotated.sectors.front().logical == 2 && rotated.sectors.front().multiplicity == 2);
  const auto rot = op::noiseless_algebra(lindbladian(Operator(4),{mix(collective)}));
  for (const auto& block : rot.sectors) if (block.logical == 2)
    s.check("rotated central projector",distance(block.projector,mix(code)),1e-11);
  // Common eigenvalue one, with a nonnormal jump. The compensating term in
  // the effective Hamiltonian decides whether the subspace is invariant.
  const auto a = lowering()+id;
  const auto correction = Complex(0,0.5)*(a-dagger(a));
  const auto ground = basis_state(2,1);
  s.require("scalar jump action alone is insufficient",!op::audit_code(lindbladian(Operator(2),{a}),ground).protected_space);
  s.require("gauge-corrected Hamiltonian restores DFS",op::audit_code(lindbladian(-1.*correction,{a}),ground).protected_space);
  // The size of an irrelevant identity term must never weaken either test.
  const auto scalar = op::audit_code(lindbladian(x,{1e5*id}),ground);
  s.require("scalar jump cannot mask Hamiltonian leakage",!scalar.protected_space && scalar.leakage == 1.);
  const auto shifted = op::audit_code(lindbladian(Operator(2),{1e12*id+x}),ground);
  s.require("scalar jump offset cannot mask jump defects",!shifted.protected_space && shifted.jump_defect > .5);
  // Diagonal jumps have zero dissipator on each eigenstate. The
  // effective scalar correction must cancel even for complex shifts.
  const auto diagonal = Complex(.5,.7)*id+Complex(.8,-.9)*z;
  const auto phase = op::audit_code(lindbladian(3.*id,{diagonal}),ground);
  s.require("common diagonal jump protects an eigenstate",phase.protected_space);
  s.check("effective Hamiltonian restores scalar energy",distance(phase.effective,3.*ground),1e-13);
  s.require("energy origin cannot hide non-Hermitian terms",
            rejects([&] { op::audit_code(lindbladian(1e12*id+lowering(),{}),ground); }));
  s.require("reject nonprojector",rejects([&] { op::audit_code(l,0.5*code); }));
  s.require("reject non-Hermitian Hamiltonian",rejects([&] { op::ergodic_projection(lindbladian(lowering(),{})); }));
  s.require("reject invalid commutant dimensions",rejects([&] { op::commutant(3,op::Basis{x}); }));
  constexpr auto wraps = std::size_t{1} << (std::numeric_limits<std::size_t>::digits/2);
  s.require("reject overflowing dense basis before allocation",rejects([&] { op::commutant(wraps,{}); }));
}
} // namespace

int main() {
  Suite s;
  canonical(s);
  projection(s);
  algebra(s);
  return s.done();
}

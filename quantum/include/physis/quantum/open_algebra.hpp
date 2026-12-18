// Finite-dimensional open systems. Unnormalized input-first Choi matrices,
// Hermitian operator bases orthonormal in the Hilbert-Schmidt metric, hbar = 1.
#pragma once

#include <physis/quantum/channels.hpp>
#include <calx/linalg/qr.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::open {

using Basis = std::vector<Operator>;

namespace detail {
using calx::linalg::Matrix;
using calx::linalg::Rectangular;

inline void tolerance(double tol) {
  if (!(tol > 0 && tol < 1)) throw std::invalid_argument("open: invalid relative tolerance");
}

inline void check(const Operator& x, std::size_t d) {
  if (!d || x.n != d || x.a.size()/d != d || x.a.size()%d)
    throw std::invalid_argument("open: incompatible operator");
  for (auto z : x.a)
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) throw std::domain_error("open: nonfinite operator");
}

inline double norm(const Operator& x) {
  double v = 0;
  for (auto z : x.a) v = std::hypot(v,std::abs(z));
  if (!std::isfinite(v)) throw std::range_error("open: unrepresentable operator norm");
  return v;
}

inline void model(const Lindbladian& l, double tol) {
  tolerance(tol);
  check(l.hamiltonian,l.n);
  // The arbitrary real zero of energy must not dilute the Hermiticity test.
  auto h = l.hamiltonian;
  const double origin = h(0,0).real();
  for (std::size_t i = 0; i < l.n; ++i) h(i,i) -= origin;
  if (norm(h-dagger(h)) > tol*norm(h))
    throw std::invalid_argument("open: non-Hermitian Hamiltonian");
  for (const auto& j : l.jumps) check(j,l.n);
}

inline void choi(const Operator& j, std::size_t d) {
  if (!d || j.n/d != d || j.n%d) throw std::invalid_argument("open: invalid Choi dimensions");
  check(j,j.n);
}

inline double inner(const Operator& a, const Operator& b) {
  double x = 0;
  for (std::size_t k = 0; k < a.a.size(); ++k) x += (std::conj(a.a[k])*b.a[k]).real();
  return x;
}

inline void add(Operator& a, Complex c, const Operator& b) {
  for (std::size_t k = 0; k < a.a.size(); ++k) a.a[k] += c*b.a[k];
}

// A dense Liouville map and its 2n by 2n real embedding must both fit.
// Check products by division before d*d or any allocation indexed by it.
inline std::size_t liouville_order(std::size_t d, std::size_t blocks = 1) {
  if (!d || !blocks || d > std::vector<Complex>().max_size()/d/blocks)
    throw std::length_error("open: invalid or unrepresentable Hilbert dimension");
  const auto n = blocks*d*d;
  if (n > std::vector<Complex>().max_size()/n || n > std::vector<double>().max_size()/4/n)
    throw std::length_error("open: unrepresentable dense Liouville map");
  return n;
}

template<class Map>
Operator choi_of(std::size_t d, Map map) {
  Operator j(liouville_order(d));
  for (std::size_t i = 0; i < d; ++i) for (std::size_t k = 0; k < d; ++k) {
    Operator e(d);
    e(i,k) = 1;
    const auto v = map(e);
    check(v,d);
    for (std::size_t a = 0; a < d; ++a) for (std::size_t b = 0; b < d; ++b)
      j(i*d+a,k*d+b) = v(a,b);
  }
  return j;
}

inline Operator conditional(const Operator& j, std::size_t d) {
  // Orthogonal projection away from vec(I) on both sides.
  auto q = Operator::identity(d*d);
  for (std::size_t i = 0; i < d; ++i) for (std::size_t k = 0; k < d; ++k)
    q(i*(d+1),k*(d+1)) -= 1./d;
  return q*j*q;
}

inline HermitianEigen eigen(const Operator& x) {
  const double scale = norm(x);
  auto y = x;
  if (scale > 0) for (auto& v : y.a) v /= scale;
  auto spec = hermitian_eigen(y);
  if (spec.values.size() != x.n) throw std::runtime_error("open: incomplete Hermitian eigenspace");
  for (auto& v : spec.values) v *= scale;
  return spec;
}

inline void channel(const Operator& j, std::size_t d, double tol) {
  tolerance(tol);
  choi(j,d);
  if (norm(j-dagger(j)) > tol*norm(j)) throw std::invalid_argument("open: non-Hermitian Choi matrix");
  const auto c = certify_cptp(j,d,tol);
  if (!c.completely_positive || !c.trace_preserving) throw std::invalid_argument("open: expected a CPTP channel");
}

inline Basis hermitian_basis(std::size_t d) {
  Basis b;
  b.reserve(liouville_order(d));
  for (std::size_t i = 0; i < d; ++i) {
    b.push_back(basis_state(d,i));
    for (std::size_t j = 0; j < i; ++j) for (auto v : {Complex(1),Complex(0,1)}) {
      Operator a(d);
      a(i,j) = v/std::sqrt(2.);
      a(j,i) = std::conj(a(i,j));
      b.push_back(std::move(a));
    }
  }
  return b;
}

// Null space from the last columns of Q in a pivoted QR of A^T.
// No formation of A^T A. Optional scale supplies an absolute roundoff floor
// when the entire restriction should vanish (e.g. a commutant of scalars).
inline Basis kernel(const Basis& b, Rectangular at, double tol, double scale = 0) {
  double size = 0;
  for (auto x : at.a) {
    if (!std::isfinite(x)) throw std::range_error("open: nonfinite constraint");
    size = std::max(size,std::abs(x));
  }
  if (size <= tol*scale) return b;
  for (auto& x : at.a) x /= size;
  auto qr = calx::linalg::qr(std::move(at),true,tol);
  while (qr.rank && std::abs(qr.factors(qr.rank-1,qr.rank-1))*size <= tol*scale) --qr.rank;
  Basis out;
  for (std::size_t k = qr.rank; k < b.size(); ++k) {
    std::vector<double> unit(b.size());
    unit[k] = 1.;
    const auto coefficients = calx::linalg::apply_q(qr,unit);
    Operator v(b.front().n);
    for (std::size_t i = 0; i < b.size(); ++i) add(v,coefficients[i],b[i]);
    out.push_back(std::move(v));
  }
  return out;
}

template<class Map>
Basis restrict_basis(const Basis& b, Map map, double tol, double scale) {
  if (b.empty()) return {};
  Rectangular at(b.size(),2*b.front().a.size());
  for (std::size_t k = 0; k < b.size(); ++k) {
    const auto v = vectorised(map(b[k]));
    for (std::size_t i = 0; i < v.size(); ++i) at(k,i) = v[i];
  }
  return kernel(b,std::move(at),tol,scale);
}

inline Operator remove_scalar(Operator x) {
  // A scalar shift of any generator leaves its commutant unchanged.
  const auto c = x(0,0);
  for (std::size_t k = 0; k < x.n; ++k) x(k,k) -= c;
  return x;
}

inline Basis commuting(Basis b, std::span<const Operator> generators, double tol) {
  for (const auto& g : generators) {
    const auto a = remove_scalar(g);
    b = restrict_basis(b,[&](const Operator& x) { return a*x-x*a; },tol,norm(a));
  }
  return b;
}

} // namespace detail

// The Choi matrix of the derivative at t=0, not of a finite step.
inline Operator generator_choi(const Lindbladian& l) {
  detail::model(l,1e-11);
  return detail::choi_of(l.n,[&](const Operator& x) { return l.apply(x); });
}

struct GeneratorAudit {
  double norm, hermiticity_error, trace_error, minimum_conditional_eigenvalue;
  bool gksl;
};

inline GeneratorAudit diagnose_generator(const Operator& j, std::size_t d, double tol = 1e-10) {
  detail::tolerance(tol);
  detail::choi(j,d);
  Operator t(d);
  for (std::size_t i = 0; i < d; ++i) for (std::size_t k = 0; k < d; ++k)
    for (std::size_t a = 0; a < d; ++a) t(i,k) += j(i*d+a,k*d+a);
  const auto scale = detail::norm(j), hermitian = detail::norm(j-dagger(j)), trace_error = detail::norm(t);
  const double minimum = detail::eigen(detail::conditional(j,d)).values.front();
  return {scale,hermitian,trace_error,minimum,
          std::max({hermitian,trace_error,-minimum}) <= tol*scale};
}

struct Canonical {
  Lindbladian generator;       // traceless H and pairwise orthogonal traceless jumps
  std::vector<double> rates;   // squared Hilbert-Schmidt norms of the jumps
  double relative_error;
};

inline Canonical canonical_form(const Operator& j, std::size_t d, double tol = 1e-10) {
  const auto audit = diagnose_generator(j,d,tol);
  if (!audit.gksl) throw std::domain_error("open: derivative fails the GKSL conditions");
  const auto eig = detail::eigen(detail::conditional(j,d));
  Basis jumps;
  std::vector<double> rates;
  for (std::size_t k = 0; k < eig.values.size(); ++k) if (eig.values[k] > tol*audit.norm) {
    Operator a(d);
    for (std::size_t i = 0; i < d; ++i) for (std::size_t u = 0; u < d; ++u)
      a(u,i) = std::sqrt(eig.values[k])*eig.vectors[k][i*d+u];
    jumps.push_back(std::move(a));
    rates.push_back(eig.values[k]);
  }
  // The remaining map R is -i[H,.]. Summing R(|i><j|)_(a,j) over j
  // gives -i(d H_ai - delta_ai tr H).
  const auto dissipator = lindbladian(Operator(d),jumps);
  const auto rest = j-generator_choi(dissipator);
  Operator h(d);
  for (std::size_t a = 0; a < d; ++a) for (std::size_t i = 0; i < d; ++i)
    for (std::size_t k = 0; k < d; ++k) h(a,i) += Complex(0,1./d)*rest(i*d+a,k*d+k);
  h = 0.5*(h+dagger(h));
  h = h-(trace(h)/double(d))*Operator::identity(d);
  auto l = lindbladian(h,jumps);
  const double error = audit.norm ? detail::norm(generator_choi(l)-j)/audit.norm : 0;
  if (error > 8*d*d*tol) throw std::runtime_error("open: unresolved canonical generator");
  return {std::move(l),std::move(rates),error};
}

// Right fixed operators and left conserved observables span real Hermitian
// spaces. The ergodic channel is an oblique projection R (C^T R)^-1 C^T.
// Its output is a physical state for each initial density, even when the
// stationary space has dimension >1 or undamped oscillations persist.
struct Ergodic {
  Basis stationary, conserved;
  Operator choi;
  double idempotence_error, residual;

  Operator apply(const Operator& x) const {
    detail::check(x,stationary.at(0).n);
    return choi_apply(choi,x);
  }
};

namespace detail {
template<class Map>
Ergodic fixed(std::size_t d, Map residual, double tol, double floor) {
  const auto b = hermitian_basis(d);
  const auto m = b.size();
  Rectangular a(m,m);
  for (std::size_t i = 0; i < m; ++i) {
    const auto image = residual(b[i]);
    for (std::size_t j = 0; j < m; ++j) a(j,i) = inner(b[j],image);
  }
  auto right = kernel(b,a.transpose(),tol,floor);
  auto left = kernel(b,std::move(a),tol,floor);
  const auto k = right.size();
  if (!k || k != left.size()) throw std::runtime_error("open: unresolved stationary dimension");
  Matrix overlap(k);
  for (std::size_t i = 0; i < k; ++i) for (std::size_t j = 0; j < k; ++j)
    overlap(i,j) = inner(left[i],right[j]);
  const Matrix inverse = calx::linalg::inverse(overlap);
  Operator j(d*d);
  for (std::size_t i = 0; i < k; ++i) {
    Operator dual(d);
    for (std::size_t u = 0; u < k; ++u) add(dual,inverse(i,u),left[u]);
    add(j,1,kron(transpose(dual),right[i]));
  }
  channel(j,d,16*d*tol);
  const auto square = choi_of(d,[&](const Operator& x) { return choi_apply(j,choi_apply(j,x)); });
  const auto rem = choi_of(d,[&](const Operator& x) { return residual(choi_apply(j,x)); });
  const double defect = norm(square-j), error = norm(rem);
  if (defect > 16*d*d*tol) throw std::runtime_error("open: unresolved ergodic projector");
  return {std::move(right),std::move(left),std::move(j),defect,error};
}
} // namespace detail

inline Ergodic ergodic_projection(const Lindbladian& l, double tol = 1e-10) {
  detail::model(l,tol);
  return detail::fixed(l.n,[&](const Operator& x) { return l.apply(x); },tol,0);
}
inline Ergodic channel_projection(const Operator& choi, std::size_t d, double tol = 1e-10) {
  detail::channel(choi,d,tol);
  return detail::fixed(d,[&](const Operator& x) { return choi_apply(choi,x)-x; },tol,1);
}

// Commutant of the generators and their adjoints. A Hermitian X commuting
// with a complex operator also commutes with its adjoint.
inline Basis commutant(std::size_t d, std::span<const Operator> generators, double tol = 1e-10) {
  detail::tolerance(tol);
  if (!d) throw std::invalid_argument("open: empty Hilbert space");
  for (const auto& g : generators) detail::check(g,d);
  return detail::commuting(detail::hermitian_basis(d),generators,tol);
}

struct Sector {
  Operator projector; // minimal central projection of the protected algebra
  std::size_t logical, multiplicity; // M_logical(C) tensor I_multiplicity
};
struct Algebra {
  Basis basis, centre;
  std::vector<Sector> sectors;
};

namespace detail {
// Split each previously resolved sector by the restriction of a central
// observable. Within each resulting range the algebra is a full matrix
// algebra acting with multiplicity, so its dimension is a perfect square.
inline std::vector<Sector> sectors(const Basis& b, const Basis& centre, double tol) {
  if (b.empty() || centre.empty()) throw std::runtime_error("open: empty unital algebra");
  const auto d = b.front().n;
  using Ket = std::vector<Complex>;
  using Space = std::vector<Ket>;
  Space initial(d,Ket(d));
  for (std::size_t i = 0; i < d; ++i) initial[i][i] = 1;
  std::vector<Space> spaces{std::move(initial)};
  for (const auto& z : centre) {
    std::vector<Space> split;
    for (const auto& space : spaces) {
      Operator block(space.size());
      for (std::size_t i = 0; i < space.size(); ++i) for (std::size_t j = 0; j < space.size(); ++j)
        for (std::size_t a = 0; a < d; ++a) for (std::size_t c = 0; c < d; ++c)
          block(i,j) += std::conj(space[i][a])*z(a,c)*space[j][c];
      const auto spec = eigen(block);
      double anchor = 0;
      for (std::size_t i = 0; i < space.size(); ++i) {
        if (!i || spec.values[i]-anchor > 16*d*tol) {
          split.emplace_back();
          anchor = spec.values[i];
        }
        Ket v(d);
        for (std::size_t j = 0; j < space.size(); ++j)
          for (std::size_t a = 0; a < d; ++a) v[a] += spec.vectors[i][j]*space[j][a];
        split.back().push_back(std::move(v));
      }
    }
    spaces = std::move(split);
  }
  if (spaces.size() != centre.size()) throw std::runtime_error("open: unresolved centre");
  std::vector<Sector> result;
  std::size_t dimension = 0;
  for (const auto& space : spaces) {
    Operator p(d);
    for (const auto& ket : space) add(p,1,pure_state(ket));
    double rank = 0;
    for (const auto& x : b) rank += inner(x,p*x*p);
    const auto m = static_cast<std::size_t>(std::llround(std::sqrt(std::max(0.,rank))));
    if (!m || space.size()%m || std::abs(rank-double(m*m)) > 32*d*d*tol)
      throw std::runtime_error("open: unresolved matrix factor");
    dimension += m*m;
    result.push_back({std::move(p),m,space.size()/m});
  }
  if (dimension != b.size()) throw std::runtime_error("open: inconsistent sector dimensions");
  return result;
}
} // namespace detail

inline Algebra noiseless_algebra(const Lindbladian& l, double tol = 1e-10) {
  detail::model(l,tol);
  auto b = commutant(l.n,l.jumps,tol);
  const auto h = detail::remove_scalar(l.hamiltonian);
  // Largest subspace of the jump commutant invariant under i[H,.].
  // Requiring commutation with H itself would lose protected rotations.
  for (;;) {
    auto next = detail::restrict_basis(b,[&](const Operator& x) {
      auto v = Complex(0,1)*(h*x-x*h);
      for (const auto& y : b) detail::add(v,-detail::inner(y,v),y);
      return v;
    },tol,detail::norm(h));
    if (next.size() == b.size()) break;
    b = std::move(next);
  }
  auto centre = detail::commuting(b,b,tol);
  auto sectors = detail::sectors(b,centre,tol);
  return {std::move(b),std::move(centre),std::move(sectors)};
}

struct CodeAudit {
  bool protected_space;
  double jump_defect, leakage;
  Operator effective;
};

// Test unitary evolution on the range of an orthogonal projector P, including
// the Hamiltonian shift from jumps with nonzero common eigenvalues on P.
inline CodeAudit audit_code(const Lindbladian& l, const Operator& p, double tol = 1e-10) {
  detail::model(l,tol);
  detail::check(p,l.n);
  const auto identity = Operator::identity(l.n);
  const double rank = trace(p).real();
  if (!(rank > 0.5 && detail::norm(p-dagger(p)) <= tol && detail::norm(p*p-p) <= tol))
    throw std::invalid_argument("open: need a nonempty orthogonal projector");
  // Separate J = s I + A and c = s + u before forming the defect
  // or its scale. Pure scalar jumps cannot hide genuine leakage.
  auto h = detail::remove_scalar(l.hamiltonian);
  Complex scalar = l.hamiltonian(0,0);
  double defect = 0, roundoff_scale = detail::norm(h);
  for (const auto& j : l.jumps) {
    const auto a = detail::remove_scalar(j);
    const auto weight = detail::norm(a);
    if (weight == 0) continue;
    const auto action = a*p;
    const auto u = trace(action)/rank;
    const auto s = j(0,0), c = s+u;
    defect = std::max(defect,detail::norm(action-u*p)/weight);
    h = h+Complex(0,0.5)*(std::conj(c)*a-c*dagger(a));
    scalar -= std::imag(std::conj(u)*s);
    roundoff_scale += std::abs(c)*weight;
  }
  const double leakage = detail::norm((identity-p)*h*p);
  const double floor = 16*std::numeric_limits<double>::epsilon()*roundoff_scale;
  const double limit = tol*detail::norm(h)+floor;
  auto effective = p*(h+scalar*identity)*p;
  detail::check(effective,l.n);
  if (!std::isfinite(limit)) throw std::range_error("open: unresolved code tolerance");
  return {defect <= tol && leakage <= limit,defect,leakage,std::move(effective)};
}

} // namespace physis::quantum::open

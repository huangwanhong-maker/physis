// Four-dimensional Wilson fermions on a fixed U(1), SU(2) or SU(N)
// background. All quantities in Euclidean lattice units. See wilson_fermion.md.
#pragma once

#include <physis/gauge/wilson_flow.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::gauge {

using SpinorField=std::vector<std::complex<double>>;

struct WilsonParameters {
  double mass;             // bare a m_0
  double r=1;              // r=0 gives the naive operator
  std::array<double,4> twist{0.,0.,0.,std::numbers::pi}; // x,y,z,t in radians
};

struct FermionSolver {
  double tolerance=1e-10;   // relative residual of the full Dirac equation
  std::size_t max_iterations=2000;
  bool even_odd=false;
};

struct FermionSolution {
  SpinorField field;
  std::size_t iterations;
  double relative_residual;
  bool converged;
};

struct Pseudoscalar {
  std::vector<double> correlator;
  std::size_t iterations=0;
  double worst_residual=0;
};

namespace fermion_detail {

using C=std::complex<double>;
using View=std::span<const C>;

inline std::size_t colours(const U1Group&) { return 1; }
inline std::size_t colours(const SU2Group&) { return 2; }
inline std::size_t colours(const SUNGroup& g) {
  if (g.n<2) throw std::invalid_argument("Wilson: SU(N) needs N >= 2");
  return g.n;
}

inline void validate(const symmetry::U1& u,std::size_t) {
  if (!std::isfinite(u.theta)) throw std::invalid_argument("Wilson: invalid U(1) angle");
}
inline void validate(const symmetry::SU2& u,std::size_t) {
  if (!(std::abs(u.norm()-1)<=1e-10)) throw std::invalid_argument("Wilson: invalid SU(2) norm");
}
inline void validate(const symmetry::SUN& u,std::size_t n) {
  if (u.n!=n || u.a.size()!=n*n) throw std::invalid_argument("Wilson: invalid SU(N) storage");
  const auto check=u.adjoint()*u;
  for (std::size_t i=0; i<n; ++i) for (std::size_t j=0; j<n; ++j)
    if (!(std::abs(check(i,j)-double(i==j))<=1e-10))
      throw std::invalid_argument("Wilson: nonunitary SU(N) link");
  if (!(std::abs(u.determinant()-1.)<=1e-10)) throw std::invalid_argument("Wilson: wrong link determinant");
}

inline C entry(const symmetry::U1& u,std::size_t,std::size_t) { return u.value(); }
inline C entry(const symmetry::SU2& u,std::size_t i,std::size_t j) { return u.matrix()[i][j]; }
inline C entry(const symmetry::SUN& u,std::size_t i,std::size_t j) { return u(i,j); }

inline void check(View field,std::size_t n) {
  if (field.size()!=n) throw std::invalid_argument("Wilson: invalid spinor length");
  for (auto z : field) if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
    throw std::invalid_argument("Wilson: nonfinite spinor");
}

inline double norm(View field) {
  double n=0.;
  for (auto z : field) n=std::hypot(n,std::abs(z));
  if (!std::isfinite(n)) throw std::overflow_error("Wilson: invalid spinor norm");
  return n;
}

inline double squared_ratio(double a,double b) {
  const double t=a/b;
  if (!std::isfinite(t*t)) throw std::overflow_error("Wilson: solver step overflow");
  return t*t;
}

// gamma_k = [[0,-i sigma_k],[i sigma_k,0]], gamma_t = [[0,I],[I,0]].
// Nonzero column in row s is s xor 3 for x,y and s xor 2 for z,t.
inline constexpr C minus_i{0,-1},plus_i{0,1};
inline constexpr C gamma[4][4]={
  {minus_i,minus_i,plus_i,plus_i}, {-1.,1.,1.,-1.},
  {minus_i,plus_i,plus_i,minus_i}, {1.,1.,1.,1.}
};

}  // namespace fermion_detail

class WilsonDirac {
  using C=fermion_detail::C;
  using View=fermion_detail::View;
  std::array<std::size_t,4> side_;
  std::size_t volume_,nc_,n_;
  double diagonal_,r_;
  std::vector<std::array<std::size_t,4>> next_;
  std::vector<int> parity_;
  SpinorField links_; // phase-adjusted, copied so the input gauge field can change

  // target=-1 applies D. target=0 or 1 applies just the off-diagonal
  // hopping term into a given parity of a bipartite lattice.
  SpinorField stencil(View v,bool adjoint,int target=-1) const {
    SpinorField out(n_);
    if (target==-1) for (std::size_t i=0; i<n_; ++i) out[i]=diagonal_*v[i];
    for (std::size_t x=0; x<volume_; ++x) for (std::size_t mu=0; mu<4; ++mu) {
      const auto y=next_[x][mu];
      const auto* u=links_.data()+(4*x+mu)*nc_*nc_;
      for (std::size_t s=0; s<4; ++s) {
        const std::size_t t=s^(mu<2 ? 3u : 2u);
        const C g=adjoint ? -fermion_detail::gamma[mu][s] : fermion_detail::gamma[mu][s];
        const auto xs=(4*x+s)*nc_, ys=(4*y+s)*nc_;
        if (target<0 || target==parity_[x])
          for (std::size_t b=0; b<nc_; ++b) {
            const auto minus=.5*(r_*v[ys+b]-g*v[(4*y+t)*nc_+b]);
            for (std::size_t a=0; a<nc_; ++a) out[xs+a]-=u[a*nc_+b]*minus;
          }
        if (target<0 || target==parity_[y])
          for (std::size_t a=0; a<nc_; ++a) {
            const auto plus=.5*(r_*v[xs+a]+g*v[(4*x+t)*nc_+a]);
            for (std::size_t b=0; b<nc_; ++b) out[ys+b]-=std::conj(u[a*nc_+b])*plus;
          }
      }
    }
    return out;
  }

  bool odd(std::size_t i) const { return parity_[i/(4*nc_)]!=0; }

public:
  template<GaugeGroup G>
  WilsonDirac(const GaugeField<G>& field,std::array<std::size_t,4> sides,WilsonParameters p)
    : side_(sides),volume_(field.complex().vertices),nc_(fermion_detail::colours(field.group())),
      diagonal_(p.mass+4*p.r),r_(p.r) {
    if (!std::isfinite(diagonal_) || !(r_>=0)) throw std::invalid_argument("Wilson: invalid mass or r");
    for (double angle : p.twist)
      if (!std::isfinite(angle)) throw std::invalid_argument("Wilson: invalid boundary angle");
    const flow_detail::Periodic4 grid(field.complex(),sides);
    if (field.links().size()!=4*volume_ || volume_>SpinorField{}.max_size()/4/nc_/nc_)
      throw std::invalid_argument("Wilson: link length or colour dimension");
    n_=4*volume_*nc_;
    next_.resize(volume_);
    parity_.resize(volume_);
    links_.resize(n_*nc_);
    for (std::size_t x=0; x<volume_; ++x) for (std::size_t mu=0; mu<4; ++mu) {
      parity_[x]^=int(((x/grid.stride[mu])%side_[mu])&1u);
      const auto y=next_[x][mu]=grid.next(x,mu);
      const auto& u=field.link(grid.links[x][mu]);
      fermion_detail::validate(u,nc_);
      const double angle=y<x ? p.twist[mu] : 0.;
      const auto phase=std::abs(angle)==std::numbers::pi ? C(-1.) : std::polar(1.,angle);
      for (std::size_t a=0; a<nc_; ++a) for (std::size_t b=0; b<nc_; ++b)
        links_[((4*x+mu)*nc_+a)*nc_+b]=phase*fermion_detail::entry(u,a,b);
    }
  }

  std::size_t sites() const { return volume_; }
  std::size_t colours() const { return nc_; }
  std::size_t dimension() const { return n_; }

  std::size_t index(std::size_t site,std::size_t spin,std::size_t colour) const {
    if (site>=volume_ || spin>=4 || colour>=nc_)
      throw std::out_of_range("Wilson: invalid position, spin or colour");
    return (4*site+spin)*nc_+colour;
  }

  SpinorField point_source(std::size_t site,std::size_t spin,std::size_t colour) const {
    const auto i=index(site,spin,colour);
    SpinorField result(n_);
    result[i]=1.;
    return result;
  }

  SpinorField apply(View v,bool adjoint=false) const {
    fermion_detail::check(v,n_);
    auto result=stencil(v,adjoint);
    fermion_detail::check(result,n_);
    return result;
  }

  SpinorField gamma5(View v) const {
    fermion_detail::check(v,n_);
    SpinorField out(v.begin(),v.end());
    for (std::size_t i=0; i<n_; ++i) if ((i/nc_)%4>=2) out[i]*=-1;
    return out;
  }

  // CGLS with an optional even-site Schur complement. Keep the residual
  // in the original equation and verify convergence after reconstruction.
  FermionSolution solve(View source,FermionSolver settings={}) const {
    using fermion_detail::norm;
    fermion_detail::check(source,n_);
    if (!(settings.tolerance>0 && settings.tolerance<1) || !settings.max_iterations)
      throw std::invalid_argument("Wilson: invalid solver settings");
    const bool eo=settings.even_odd;
    if (eo && (diagonal_==0 || std::any_of(side_.begin(),side_.end(),[](auto n){return n%2;})))
      throw std::invalid_argument("Wilson: even-odd reduction requires even sides and nonzero diagonal");
    const double scale=norm(source);
    if (scale==0) return {SpinorField(n_),0,0.,true};
    SpinorField b(source.begin(),source.end());
    for (auto& z : b) z/=scale;
    const auto reduced=[&](View v,bool adjoint) {
      if (!eo) return stencil(v,adjoint);
      auto w=stencil(stencil(v,adjoint,1),adjoint,0);
      for (std::size_t i=0; i<n_; ++i) if (!odd(i)) w[i]=diagonal_*v[i]-w[i]/diagonal_;
      return w;
    };
    auto rhs=b;
    if (eo) {
      const auto hop=stencil(b,false,0);
      for (std::size_t i=0; i<n_; ++i) rhs[i]=odd(i) ? C{} : b[i]-hop[i]/diagonal_;
    }
    std::size_t count=0;
    auto finish=[&](SpinorField x) {
      if (eo) {
        const auto hop=stencil(x,false,1);
        for (std::size_t i=0; i<n_; ++i) if (odd(i)) x[i]=(b[i]-hop[i])/diagonal_;
      }
      for (auto& z : x) z*=scale;
      auto diff=apply(x);
      for (std::size_t i=0; i<n_; ++i) diff[i]-=source[i];
      const double relative=norm(diff)/scale;
      return FermionSolution{std::move(x),count,relative,relative<=settings.tolerance};
    };
    SpinorField x(n_),residual=rhs;
    auto direction=reduced(residual,true);
    auto gradient=norm(direction);
    while (count<settings.max_iterations && gradient>0) {
      const auto q=reduced(direction,false);
      const double size=norm(q);
      if (size==0) break;
      const double alpha=fermion_detail::squared_ratio(gradient,size);
      for (std::size_t i=0; i<n_; ++i) {
        x[i]+=alpha*direction[i];
        residual[i]-=alpha*q[i];
      }
      ++count;
      if (norm(residual)<=settings.tolerance) {
        auto test=finish(x);
        if (test.converged || count==settings.max_iterations) return test;
        // Restore a true reduced residual if recursive updates drifted.
        auto ax=reduced(x,false);
        for (std::size_t i=0; i<n_; ++i) residual[i]=rhs[i]-ax[i];
        direction=reduced(residual,true);
        gradient=norm(direction);
        continue;
      }
      auto g=reduced(residual,true);
      const auto next=norm(g);
      const auto beta=fermion_detail::squared_ratio(next,gradient);
      for (std::size_t i=0; i<n_; ++i) direction[i]=g[i]+beta*direction[i];
      gradient=next;
    }
    return finish(std::move(x));
  }

  // Positive connected flavour-nonsinglet pseudoscalar correlator for
  // degenerate valence flavours and one point source, summed over sinks
  // of fixed relative Euclidean time. No source or colour averaging.
  Pseudoscalar pseudoscalar(std::size_t site,FermionSolver settings={}) const {
    if (site>=volume_) throw std::out_of_range("Wilson: invalid source site");
    Pseudoscalar out;
    out.correlator.resize(side_[3]);
    for (std::size_t s=0; s<4; ++s) for (std::size_t c=0; c<nc_; ++c) {
      const auto sol=solve(point_source(site,s,c),settings);
      if (!sol.converged) throw std::runtime_error("Wilson: unresolved propagator column");
      out.iterations+=sol.iterations;
      out.worst_residual=std::max(out.worst_residual,sol.relative_residual);
      for (std::size_t i=0; i<n_; ++i) {
        const auto t=(i/(4*nc_)+side_[3]-(site%side_[3]))%side_[3];
        out.correlator[t]+=std::norm(sol.field[i]);
      }
    }
    for (double x : out.correlator) if (!std::isfinite(x)) throw std::overflow_error("Wilson: correlator overflow");
    return out;
  }
};

}  // namespace physis::gauge

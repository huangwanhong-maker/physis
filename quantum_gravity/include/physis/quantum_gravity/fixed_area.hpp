// Finite 1+1 CDT cylinders at fixed triangle count. Exact integer
// counting and unranking, with Ising spins on the primal vertices.
// See fixed_area.md for the two geometry averages.
#pragma once

#include <physis/quantum_gravity/causal_triangulation.hpp>
#include <morphe/arithmetic/integer.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace physis::quantum_gravity::cdt {

using morphe::arithmetic::Integer;

namespace detail {
inline Integer uniform_rank(const Integer& count,Stream& rng) {
  if (count.fits_int64()) return rng.below(static_cast<std::uint64_t>(count.to_int64()));
  const auto bits=(count-1).bit_length();
  for (;;) {
    Integer::Limbs words((bits+31)/32);
    for (auto& x : words) x=rng.next32();
    words.back()>>=(32-bits%32)%32;
    auto r=Integer::make(false,std::move(words));
    if (r<count) return r;
  }
}

inline Real log_count(const Integer& n) {
  const auto limbs=n.magnitude();
  const auto tail=limbs.size()>3 ? limbs.size()-3 : 0;
  Real top=0;
  for (std::size_t i=limbs.size(); i-- >tail;) top=std::ldexp(top,32)+limbs[i];
  return std::log(top)+Real(tail)*32*std::log(2.L);
}

inline Integer strips(std::size_t l,std::size_t m) {
  return morphe::arithmetic::binomial(static_cast<long long>(l+m-1),static_cast<long long>(l-1));
}

// The first U marks the entrance. Order the remaining words by taking
// the U branch before the D branch at each available position.
inline std::string unrank_word(std::size_t l,std::size_t m,Integer rank) {
  auto count=strips(l,m);
  std::string word(l+m,'U');
  std::size_t u=l-1;
  for (std::size_t i=1; i<word.size(); ++i) {
    const auto up=morphe::arithmetic::exact_div(count*u,Integer(word.size()-i));
    if (rank<up) {
      --u;
      count=up;
    } else {
      word[i]='D';
      rank-=up;
      count-=up;
    }
  }
  return word;
}
}  // namespace detail

class FixedArea {
  std::size_t l_,m_,steps_,extra_,width_;
  Integer count_;
  std::vector<std::vector<Integer>> suffix_;

  // Number of completions from a slice of length x+1 over r strips,
  // with e links left beyond one per future interior slice.
  const Integer& ways(std::size_t r,std::size_t x,std::size_t e) const {
    return suffix_[r-1][x*width_+e];
  }
public:
  FixedArea(std::size_t entrance,std::size_t exit,std::size_t steps,std::size_t triangles)
    : l_(entrance),m_(exit),steps_(steps) {
    detail::lengths(l_,m_);
    const auto minimum=l_+m_;
    if (!steps || triangles>static_cast<std::size_t>(std::numeric_limits<long long>::max()) ||
        triangles<minimum || (triangles-minimum)%2 || (triangles-minimum)/2<steps-1 ||
        (steps==1 && triangles!=minimum))
      throw std::invalid_argument("cdt: incompatible area and cylinder boundaries");
    extra_=(triangles-minimum)/2-(steps-1);
    width_=extra_+1;
    if (steps==1) {
      count_=detail::strips(l_,m_);
      return;
    }
    if (steps==2) {
      count_=detail::strips(l_,width_)*detail::strips(width_,m_);
      return;
    }
    if (width_>std::vector<Integer>{}.max_size()/width_/(steps-1))
      throw std::length_error("cdt: fixed-area count table too large");
    const auto block=width_*width_;
    suffix_.resize(steps-1,std::vector<Integer>(block));
    std::vector<Integer> weights(block);
    for (std::size_t x=0; x<width_; ++x) {
      suffix_.front()[x*width_]=detail::strips(x+1,m_);
      for (std::size_t y=0; y<width_-x; ++y)
        weights[x*width_+y]=detail::strips(x+1,y+1);
    }
    for (std::size_t r=2; r<steps; ++r)
      for (std::size_t x=0; x<width_; ++x)
        for (std::size_t e=0; e<width_-x; ++e) {
          auto& total=suffix_[r-1][x*width_+e];
          for (std::size_t y=0; y<=e; ++y)
            total+=weights[x*width_+y]*ways(r-1,y,e-y);
        }
    for (std::size_t y=0; y<width_; ++y)
      count_+=detail::strips(l_,y+1)*ways(steps-1,y,extra_-y);
  }

  const Integer& count() const { return count_; }
  double log_count() const { return detail::number(detail::log_count(count_)); }

  std::vector<std::string> words(Integer rank) const {
    if (rank<0 || rank>=count_) throw std::out_of_range("cdt: invalid cylinder rank");
    std::vector<std::string> out;
    out.reserve(steps_);
    auto current=l_,e=extra_;
    for (std::size_t r=steps_; r>1; --r) {
      std::size_t y=r==2 ? e : 0;
      for (;;) {
        const auto finish=r==2 ? detail::strips(y+1,m_) : ways(r-1,y,e-y);
        const auto block=detail::strips(current,y+1)*finish;
        if (rank<block) {
          Integer word,rest;
          divmod(rank,finish,word,rest);
          out.push_back(detail::unrank_word(current,y+1,std::move(word)));
          rank=std::move(rest);
          current=y+1;
          e-=y;
          break;
        }
        if (y==e) throw std::logic_error("cdt: inconsistent suffix count");
        rank-=block;
        ++y;
      }
    }
    out.push_back(detail::unrank_word(current,m_,std::move(rank)));
    return out;
  }
  Cylinder at(Integer rank) const { return Cylinder(words(std::move(rank))); }
  Cylinder draw(Stream& rng) const { return at(detail::uniform_rank(count_,rng)); }
};

struct Ising {
  double beta;           // inverse temperature, k_B=1
  double spatial=1.,temporal=1.,field=0.;
};

struct SpinLaw {
  double log_partition;
  Moments energy;
  Moments magnetization;  // total spin
};

namespace detail {
// Keep the minimum-energy history as integer-valued bond and spin sums.
// Subtract those sums before multiplying by large couplings. Both log Z
// and the mean energy are relative to this history, even when merging
// entire geometries. Otherwise a large common offset erases degeneracies.
struct Sum {
  Real log_z=-std::numeric_limits<Real>::infinity();
  Real e=0,m=0,ve=0,vm=0;
  Real spatial=0,temporal=0,spin=0;

  Sum extend(Real bonds,Real links,Real magnet) const {
    return {log_z,e,m+magnet,ve,vm,spatial+bonds,temporal+links,spin+magnet};
  }
  Real difference(const Sum& base,Ising p) const {
    Real a=p.spatial*(base.spatial-spatial);
    Real b=p.temporal*(base.temporal-temporal);
    Real c=p.field*(base.spin-spin);
    // Add the largest two first to resolve their possible cancellation.
    if (std::abs(a)<std::abs(c)) std::swap(a,c);
    if (std::abs(b)<std::abs(c)) std::swap(b,c);
    if (!std::isfinite(a+b+c)) throw std::overflow_error("cdt: Ising energy out of range");
    return a+b+c;
  }
  Sum restored(Ising p) const {
    const auto base=difference(Sum{},p);
    return {log_z-p.beta*base,e+base,m,ve,vm};
  }
  std::pair<Real,Real> merge(const Sum& other,Ising p) {
    if (!std::isfinite(log_z)) {
      *this=other;
      return {0,1};
    }
    const auto delta=other.difference(*this,p);
    const Real left=std::max(0.L,-delta),right=std::max(0.L,delta);
    if (delta<0) {
      spatial=other.spatial;
      temporal=other.temporal;
      spin=other.spin;
    }
    const Real x=log_z-p.beta*left,y=other.log_z-p.beta*right;
    const Real ratio=std::exp(-std::abs(x-y));
    const Real a=(x>=y ? 1 : ratio)/(1+ratio);
    const Real b=(x>=y ? ratio : 1)/(1+ratio);
    log_z=std::max(x,y)+std::log1p(ratio);
    const Real de=(e-other.e)-delta;
    ve=a*ve+b*other.ve+a*b*de*de;
    vm=a*vm+b*other.vm+a*b*(m-other.m)*(m-other.m);
    e=a*(e+left)+b*(other.e+right);
    m=a*m+b*other.m;
    return {a,b};
  }
  SpinLaw law() const {
    return {number(log_z),{number(e),number(ve)},{number(m),number(vm)}};
  }
};

inline Sum spin_sum(const Cylinder& c,Ising model,std::size_t budget) {
  if (!(model.beta>=0 && std::isfinite(model.beta) && std::isfinite(model.spatial) &&
        std::isfinite(model.temporal) && std::isfinite(model.field)))
    throw std::invalid_argument("cdt: invalid Ising parameters");
  constexpr auto digits=std::numeric_limits<std::size_t>::digits;
  for (std::size_t t=1; t<c.slices(); ++t) {
    const auto order=c.length(t-1)+c.length(t);
    if (order>=digits || (std::size_t(1)<<order)>budget)
      throw std::length_error("cdt: spin transfer exceeds adjacent-row budget");
  }

  const auto& mesh=c.complex();
  auto spin=[](std::size_t mask,std::size_t i){return (mask>>i)&1 ? 1 : -1;};
  std::vector<Sum> before;
  auto first=mesh.vertices;
  for (std::size_t t=0; t<c.slices(); ++t) {
    const auto width=c.length(t),rows=std::size_t(1)<<width;
    std::vector<Sum> after(rows);
    const auto lo=t ? c.start(t-1) : 0,hi=c.start(t);
    const auto end=t ? first+width+c.length(t-1) : first;
    for (std::size_t next=0; next<rows; ++next) {
      Real magnet=0,bonds=0;
      for (std::size_t i=0; i<width; ++i) {
        magnet+=spin(next,i);
        bonds+=spin(next,i)*spin(next,(i+1)%width);
      }
      if (!t) {
        after[next]=Sum{0}.extend(bonds,0,magnet);
        continue;
      }
      for (std::size_t prev=0; prev<before.size(); ++prev) {
        Real links=0;
        for (std::size_t k=first; k<end; ++k) {
          const auto [i,j]=mesh.edges[k];
          links+=spin(prev,i-lo)*spin(next,j-hi);
        }
        after[next].merge(before[prev].extend(bonds,links,magnet),model);
      }
    }
    first=end;
    before=std::move(after);
  }
  Sum total;
  for (const auto& x : before) total.merge(x,model);
  return total;
}
}  // namespace detail

// All boundary spins summed. The configurable work bound is on each
// adjacent pair of rows, independent of the total number of vertices.
inline SpinLaw ising(const Cylinder& cylinder,Ising model,std::size_t max_pairs=1u<<22) {
  return detail::spin_sum(cylinder,model,max_pairs).restored(model).law();
}

struct Matter {
  SpinLaw quenched;  // mean log Z and mean conditional thermal cumulants
  SpinLaw annealed;  // log mean Z and joint thermal/geometry cumulants
  double log_joint_partition;  // includes the pure geometry count
  double effective_geometries; // inverse sum of squared normalized weights
  std::vector<double> pure_profile,annealed_profile;
};

namespace detail {
template<class Get>
Matter average(const FixedArea& family,Ising model,std::size_t count,std::size_t budget,Get geometry) {
  if (!count) throw std::invalid_argument("cdt: empty geometry sample");
  Sum joint,pure{0};
  Real concentration=0;
  std::vector<Real> pure_profile,joint_profile;
  for (std::size_t i=0; i<count; ++i) {
    auto c=geometry(i);
    const auto shifted=spin_sum(c,model,budget);
    const auto [a,b]=joint.merge(shifted,model);
    const auto thermal=shifted.restored(model);
    concentration=a*a*concentration+b*b;
    const Real w=1/Real(i+1);
    pure.log_z+=w*(thermal.log_z-pure.log_z);
    pure.e+=w*(thermal.e-pure.e);
    pure.m+=w*(thermal.m-pure.m);
    pure.ve+=w*(thermal.ve-pure.ve);
    pure.vm+=w*(thermal.vm-pure.vm);
    if (!i) {
      pure_profile.resize(c.slices());
      joint_profile.resize(c.slices());
    }
    for (std::size_t t=0; t<c.slices(); ++t) {
      pure_profile[t]+=w*(c.length(t)-pure_profile[t]);
      joint_profile[t]=a*joint_profile[t]+b*c.length(t);
    }
  }
  joint.log_z-=std::log(Real(count));
  joint=joint.restored(model);
  return {pure.law(),joint.law(),number(joint.log_z+log_count(family.count())),
          number(1/concentration),{pure_profile.begin(),pure_profile.end()},
          {joint_profile.begin(),joint_profile.end()}};
}
}  // namespace detail

inline Matter exact_matter(const FixedArea& family,Ising model,std::size_t max_geometries,
                           std::size_t max_pairs=1u<<22) {
  if (family.count()>Integer(max_geometries))
    throw std::length_error("cdt: exact geometry sum exceeds budget");
  return detail::average(family,model,static_cast<std::size_t>(family.count().to_int64()),max_pairs,
                        [&](std::size_t i){return family.at(i);});
}

// Independent uniform geometry draws with exact conditional spin sums.
// The annealed observables use importance weights proportional to Z_G.
inline Matter sampled_matter(const FixedArea& family,Ising model,std::size_t draws,Stream& rng,
                             std::size_t max_pairs=1u<<22) {
  return detail::average(family,model,draws,max_pairs,[&](std::size_t){return family.draw(rng);});
}

}  // namespace physis::quantum_gravity::cdt

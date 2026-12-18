// Pure 1+1 dimensional causal dynamical triangulations, cylinder topology.
// Entrance marked, exit unmarked, nonempty circular slices. The continued
// transfer weight is g per triangle. See causal_triangulation.md.
#pragma once

#include <calx/random/stream.hpp>
#include <calx/special_functions/bessel.hpp>
#include <morphe/topology/cw_complex.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace physis::quantum_gravity::cdt {

using calx::random::Stream;

struct Moments {
  double mean,variance;
};

namespace detail {
using Real=long double;
inline double number(Real x) {
  if (!(std::abs(x)<=std::numeric_limits<double>::max()))
    throw std::overflow_error("cdt: unrepresentable result");
  return static_cast<double>(x);
}
inline std::size_t add(std::size_t a,std::size_t b) {
  if (b>std::numeric_limits<std::size_t>::max()-a)
    throw std::length_error("cdt: size overflow");
  return a+b;
}
inline void lengths(std::size_t l,std::size_t m) {
  if (!l || !m) throw std::invalid_argument("cdt: slices must be nonempty");
  add(l,m);
}

// f_t(z) = a + b*z/(1-a*z), the t-th iterate of g/(1-g*z).
// ma,va are the first and second derivatives of log(a) w.r.t. log(g).
// The corresponding derivatives of log(b) accumulate along the orbit.
struct Iterate {
  Real a=0,log_a=0,log_b=0,ma=0,va=0,mb=0,vb=0;

  Iterate next(Real g) const {
    const Real p=g*a,q=1-p;
    Iterate r;
    r.a=g/q;
    r.log_a=std::log(r.a);
    r.log_b=log_b+2*r.log_a;
    r.ma=1+p*(1+ma)/q;
    r.va=(p/q)*(va+(1+ma)*(1+ma)/q);
    r.mb=mb+2*r.ma;
    r.vb=vb+2*r.va;
    return r;
  }
};

// Positive coefficient sum [z^m] f_t(z)^l. Keep the first two
// moments of the expansion index j for analytic bridge observables.
struct Coefficient {
  Real log_value,mean,variance;
  Moments combine(Real l,Real m,Real left,Real right,Real both,
                  Real var_left,Real var_right,Real var_both) const {
    const Real delta=both-left-right;
    return {number((l-mean)*left+(m-mean)*right+mean*both),
            number((l-mean)*var_left+(m-mean)*var_right+mean*var_both+variance*delta*delta)};
  }
};

inline Coefficient coefficient(const Iterate& f,std::size_t l,std::size_t m) {
  lengths(l,m);
  const Real first=std::log(Real(l))+Real(l+m-2)*f.log_a+f.log_b;
  const Real factor=f.log_b-2*f.log_a;
  Real log_w=0,peak=0,sum=1,mean=1,m2=0;
  for (std::size_t j=1; j<std::min(l,m); ++j) {
    log_w+=factor+std::log((Real(l-j)*(m-j))/(Real(j)*(j+1)));
    if (log_w>peak) {
      const Real shrink=std::exp(peak-log_w);
      sum*=shrink;
      m2*=shrink;
      peak=log_w;
    }
    const Real w=std::exp(log_w-peak),delta=(j+1)-mean;
    m2+=delta*delta*sum*w/(sum+w);
    sum+=w;
    mean+=delta*w/sum;
  }
  return {first+peak+std::log(sum),mean,m2/sum};
}

// Draw n with law proportional to K_1(l,n) K_remaining(n,m).
// First sample a finite auxiliary mixture, then an unbounded shifted
// negative binomial. The loop below samples failures before l+j successes.
inline std::size_t draw_next(std::size_t l,std::size_t m,Real g,
                             const Iterate& remaining,Stream& rng) {
  lengths(l,m);
  const Real p=g*remaining.a;
  const Real factor=std::log(g)+remaining.log_b-remaining.log_a-std::log1p(-p);
  std::vector<Real> w(m);
  Real peak=0,sum=0;
  for (std::size_t j=1; j<m; ++j) {
    w[j]=w[j-1]+factor+std::log((Real(l+j)*(m-j))/(Real(j)*(j+1)));
    peak=std::max(peak,w[j]);
  }
  for (auto& a : w) {
    a=std::exp(a-peak);
    sum+=a;
  }
  Real u=rng.uniform()*sum;
  std::size_t j=1;
  while (j<m && u>w[j-1]) {
    u-=w[j-1];
    ++j;
  }
  std::size_t n=j;
  for (std::size_t k=0; k<l+j; ++k)
    n=add(n,static_cast<std::size_t>(rng.geometric(static_cast<double>(1-p))));
  return n;
}
}  // namespace detail

// U has its spatial edge below, D above. The initial U fixes the mark.
inline std::string draw_strip(std::size_t lower,std::size_t upper,Stream& rng) {
  detail::lengths(lower,upper);
  std::string word(lower+upper,'U');
  for (std::size_t i=1; i<word.size(); ++i)
    if (rng.below(word.size()-i)<upper) {
      word[i]='D';
      --upper;
    }
  return word;
}

// A CW realization accommodates length-one loops and parallel edges.
// Vertices are contiguous by slice. The first V edges are spatial,
// indexed by their tail. The remaining edges point into the future.
class Cylinder {
  morphe::topology::CWComplex mesh_;
  std::vector<std::size_t> offset_{0};
  std::vector<double> defect_;

public:
  explicit Cylinder(const std::vector<std::string>& strips) {
    if (strips.empty()) throw std::invalid_argument("cdt: empty cylinder");
    std::size_t previous=0,triangles=0;
    for (const auto& word : strips) {
      if (word.empty() || word.front()!='U' || word.find_first_not_of("UD")!=std::string::npos)
        throw std::invalid_argument("cdt: expected a marked U/D strip");
      const auto lower=static_cast<std::size_t>(std::count(word.begin(),word.end(),'U'));
      const auto upper=word.size()-lower;
      if (!upper || (previous && previous!=lower))
        throw std::invalid_argument("cdt: empty exit or incompatible adjacent strips");
      offset_.push_back(detail::add(offset_.back(),lower));
      triangles=detail::add(triangles,word.size());
      previous=upper;
    }
    offset_.push_back(detail::add(offset_.back(),previous));
    mesh_.name="1+1 CDT cylinder";
    mesh_.vertices=offset_.back();
    mesh_.edges.reserve(detail::add(mesh_.vertices,triangles));
    mesh_.faces.reserve(triangles);
    auto next=[&](std::size_t v,std::size_t t) {
      return v+1<offset_[t+1] ? v+1 : offset_[t];
    };
    for (std::size_t t=0; t<slices(); ++t)
      for (std::size_t v=offset_[t]; v<offset_[t+1]; ++v)
        mesh_.edges.push_back({v,next(v,t)});

    std::vector<std::size_t> corners(mesh_.vertices);
    for (std::size_t t=0; t<strips.size(); ++t) {
      auto low=offset_[t],high=offset_[t+1];
      const auto first=mesh_.edges.size();
      const auto& word=strips[t];
      for (std::size_t k=0; k<word.size(); ++k) {
        const auto seam=first+k,right=first+(k+1)%word.size();
        mesh_.edges.push_back({low,high});
        ++corners[low];
        ++corners[high];
        if (word[k]=='U') {
          mesh_.faces.push_back({low,{{low,1},{right,1},{seam,-1}}});
          low=next(low,t);
          ++corners[low];
        } else {
          mesh_.faces.push_back({low,{{right,1},{high,-1},{seam,-1}}});
          high=next(high,t+1);
          ++corners[high];
        }
      }
    }
    // Unit equilateral triangles after Wick rotation. Boundary angles
    // use pi, interior ones 2*pi. Count all corners including repetitions.
    defect_.resize(mesh_.vertices);
    for (std::size_t v=0; v<mesh_.vertices; ++v) {
      const bool boundary=v<offset_[1] || v>=offset_[slices()-1];
      defect_[v]=((boundary ? 3. : 6.)-corners[v])*(std::numbers::pi/3.);
    }
  }
  const morphe::topology::CWComplex& complex() const { return mesh_; }
  const std::vector<double>& deficit_angles() const { return defect_; }
  std::size_t slices() const { return offset_.size()-1; }
  std::size_t start(std::size_t t) const {
    if (t>=slices()) throw std::out_of_range("cdt: invalid time");
    return offset_[t];
  }
  std::size_t length(std::size_t t) const {
    const auto first=start(t);
    return offset_[t+1]-first;
  }

  // Strict reachability via future-directed timelike edges only.
  std::vector<std::size_t> future(std::size_t vertex) const {
    if (vertex>=mesh_.vertices) throw std::out_of_range("cdt: invalid vertex");
    std::vector<bool> seen(mesh_.vertices,false);
    seen[vertex]=true;
    for (std::size_t e=mesh_.vertices; e<mesh_.edges.size(); ++e) {
      const auto [a,b]=mesh_.edges[e];
      if (seen[a]) seen[b]=true;
    }
    std::vector<std::size_t> out;
    for (std::size_t v=vertex+1; v<mesh_.vertices; ++v) if (seen[v]) out.push_back(v);
    return out;
  }
};

class Bridge {
  using Real=detail::Real;
  std::size_t l_,m_,t_;
  Real g_;
  std::vector<detail::Iterate> f_;
  detail::Coefficient kernel_{};

  Real log_kernel(std::size_t l,std::size_t m,std::size_t t) const {
    if (!t) return l==m ? 0. : -std::numeric_limits<Real>::infinity();
    return detail::coefficient(f_[t],l,m).log_value;
  }
public:
  Bridge(std::size_t entrance,std::size_t exit,std::size_t steps,double fugacity=.5)
    : l_(entrance),m_(exit),t_(steps),g_(fugacity) {
    detail::lengths(l_,m_);
    if (!(g_>0 && g_<=.5) || !t_ || t_>=f_.max_size())
      throw std::invalid_argument("cdt: require positive steps and 0 < g <= 1/2");
    f_.resize(t_+1);
    for (std::size_t i=1; i<=t_; ++i) f_[i]=f_[i-1].next(g_);
    kernel_=detail::coefficient(f_.back(),l_,m_);
  }

  double log_amplitude() const { return detail::number(kernel_.log_value); }
  Moments volume() const { // triangle count via derivatives in log g
    const auto& f=f_.back();
    return kernel_.combine(l_,m_,f.ma,f.ma,f.mb,f.va,f.va,f.vb);
  }

  // Insert z^{length} after t steps and differentiate the resulting
  // linear fractional composition at z=1. No interior length cutoff.
  Moments slice(std::size_t t) const {
    if (t>t_) throw std::out_of_range("cdt: invalid time");
    if (t==0 || t==t_) return {static_cast<double>(t==0 ? l_ : m_),0.};
    const auto& a=f_[t];
    const auto& c=f_[t_-t];
    const Real p=a.a*c.a,q=1-p;
    if (!(q>0)) throw std::domain_error("cdt: unresolved slice scale");
    const Real left=std::exp(a.log_b)*c.a/(f_.back().a*q*q);
    const Real right=std::exp(c.log_b)*a.a/(f_.back().a*q*q);
    const Real both=1+2*p/q;
    return kernel_.combine(l_,m_,left,right,both,left*(both-left),right*(both-right),2*p/(q*q));
  }

  // Marginal, or joint log probability at two ordered slices. A
  // contradictory fixed boundary or same-time constraint gives -infinity.
  double log_joint(std::size_t first,std::size_t n,std::size_t last,std::size_t k) const {
    if (last>t_ || last<first || !n || !k)
      throw std::invalid_argument("cdt: invalid observation");
    const auto value=log_kernel(l_,n,first)+log_kernel(n,k,last-first)
                     +log_kernel(k,m_,t_-last)-kernel_.log_value;
    return static_cast<double>(std::min(Real(0),value));
  }
  double log_probability(std::size_t t,std::size_t n) const {
    return log_joint(t,n,t,n);
  }

  std::vector<std::size_t> draw_lengths(Stream& rng) const {
    // K_t(l,m)/K_t(m,l)=l/m. A conditioned history can be drawn in
    // either orientation, so keep the auxiliary mixture small.
    const bool reverse=m_>l_;
    const auto end=std::min(l_,m_);
    std::vector<std::size_t> v(t_+1);
    v.front()=std::max(l_,m_);
    v.back()=end;
    for (std::size_t t=1; t<t_; ++t)
      v[t]=detail::draw_next(v[t-1],end,g_,f_[t_-t],rng);
    if (reverse) std::reverse(v.begin(),v.end());
    return v;
  }
  Cylinder draw(Stream& rng) const {
    const auto v=draw_lengths(rng);
    std::vector<std::string> words(t_);
    for (std::size_t t=0; t<t_; ++t) words[t]=draw_strip(v[t],v[t+1],rng);
    return Cylinder(words);
  }
};

// Log of the marked continuum kernel, per unit exit length. Lambda >= 0
// in reciprocal squared length units, c = 1. Formula 47 of Ambjorn & Loll.
inline double log_continuum(double entrance,double exit,double time,double lambda) {
  using detail::Real;
  if (!(entrance>0 && exit>0 && time>0 && lambda>=0 && std::isfinite(entrance) &&
        std::isfinite(exit) && std::isfinite(time) && std::isfinite(lambda)))
    throw std::invalid_argument("cdt: invalid continuum lengths, time or cosmological constant");
  const Real l=entrance,m=exit,r=std::sqrt(Real(lambda)),x=r*time;
  const Real log_k=x>0 ? std::log(2*r)-x-std::log(-std::expm1(-2*x)) : -std::log(Real(time));
  const Real log_z=std::log(2.L)+log_k+.5L*(std::log(l)+std::log(m));
  Real scaled;  // log(exp(-z) I_1(z))
  if (log_z<std::log(.1L)) {
    const Real z=std::exp(log_z),u=z*z;
    scaled=log_z-std::log(2.L)-z+std::log1p(u*(1.L/8+u*(1.L/192+u*(1.L/9216+u/737280))));
  } else if (log_z>std::log(1.e4L)) {
    const Real t=std::exp(-log_z);
    scaled=-.5L*(std::log(2*std::numbers::pi_v<Real>)+log_z)
           +std::log1p(-t*(3.L/8+t*(15.L/128+t*(315.L/3072))));
  } else {
    scaled=std::log(calx::special_functions::bessel_i(1,static_cast<double>(std::exp(log_z)),true));
  }
  // Cancel the large Bessel exponential analytically near l=m, t=0.
  const Real diff=(l-m)/(std::sqrt(l)+std::sqrt(m));
  return detail::number(log_k+.5L*(std::log(l)-std::log(m))+scaled
                         -std::exp(log_k)*diff*diff-r*std::tanh(.5L*x)*(l+m));
}

}  // namespace physis::quantum_gravity::cdt

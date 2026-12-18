// Cartan development and transport on prescribed curves, equations (16)-(21)
// in cartan.md. The parameter can use arbitrary consistent units. Velocities
// here are lengths per parameter, accelerations lengths per parameter squared.
#pragma once

#include "spin_connection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace physis::geometry::cartan {

enum class Law { parallel, fermi_walker };

template <std::size_t n, std::size_t q>
struct Motion {
  Frame<n,q> basis;
  Point<n> velocity{}, acceleration{}; // v and Dv/dt in this basis
  Tensor2<n> generator{};             // maps frame components per parameter
};

// The curve is twice differentiable in one parameter. In the Fermi-Walker
// generator the term parallel to velocity drops out, even for a non-affine t.
template <class C, class Path>
inline auto motion(const C& chart, const Path& path, double t, Law law=Law::parallel) {
  using covariant_detail::check;
  using namespace calx::differentiation;
  constexpr auto n=C::n, q=C::q;
  check(t);
  if (law!=Law::parallel && law!=Law::fermi_walker)
    throw std::invalid_argument("Cartan: unknown transport law");
  const std::array<Jet<1>,n> x = path(variables<1>({t})[0]);
  Point<n> base{};
  for (std::size_t i=0; i<n; ++i) base[i] = x[i].v;
  Motion<n,q> m;
  m.basis = frame(chart,base);
  auto& f=m.basis;
  auto& v=m.velocity;
  auto& a=m.acceleration;
  auto& p=m.generator;
  for (std::size_t b=0; b<n; ++b)
    for (std::size_t i=0; i<n; ++i) {
      v[b] += f.theta[b][i]*x[i].d[0];
      a[b] += f.theta[b][i]*x[i].h[0][0];
      for (std::size_t j=0; j<n; ++j) {
        a[b] += f.partial[j][b][i]*x[i].d[0]*x[j].d[0];
        p[b][j] -= f.omega[i][b][j]*x[i].d[0];
      }
    }
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) a[i] -= p[i][j]*v[j];
  check(v);
  check(a);
  if (law==Law::fermi_walker) {
    const double rate2 = -inner<n,q>(v,v);
    if (q!=1 || !(rate2 > 128*std::numeric_limits<double>::epsilon()*inner<n,0>(v,v)))
      throw std::domain_error("Cartan: Fermi-Walker transport requires a resolved timelike curve");
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<n; ++j)
        p[i][j] += sign<n,q>(j)*(v[i]*a[j]-a[i]*v[j])/rate2;
  }
  check(p);
  return m;
}

namespace detail {
template <bool> struct SpinPart {};
template <> struct SpinPart<true> {
  SpinMatrix spin{{{1.,0.},{0.,1.}}};
};

template <std::size_t n>
inline double distance(const Point<n>& x, const Point<n>& y) {
  double d=0;
  for (std::size_t i=0; i<n; ++i) d=std::max(d,std::abs(x[i]-y[i]));
  covariant_detail::check(d);
  return d;
}

template <class T, std::size_t n>
inline double distance(const Matrix<T,n>& x, const Matrix<T,n>& y) {
  double d=0;
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) {
      const auto a=std::abs(x[i][j]-y[i][j]);
      covariant_detail::check(a);
      d=std::max(d,a);
    }
  return d;
}
} // namespace detail

// The homogeneous affine matrix has blocks [linear,offset;0,1]. It carries
// an initial tangent-space point into the terminal rolling frame, so that
// zero in the terminal frame maps back to the developed endpoint.
template <std::size_t n, std::size_t q>
struct Transport : detail::SpinPart<n==4 && q==1> {
  Tensor2<n> linear = detail::identity<n>();
  Point<n> offset{}; // length

  Point<n> developed() const {
    auto x=push<Index::upper>(detail::dual(linear),offset);
    for (auto& v : x) v=-v;
    return x;
  }
  template <Index... slots>
  auto carry(const Components<double,n,sizeof...(slots)>& x) const {
    return push<slots...>(linear,x);
  }
  Tensor2<n> coordinates(const Frame<n,q>& start, const Frame<n,q>& end) const {
    return detail::product(end.dual,detail::product(linear,start.theta));
  }
  double metric_defect() const {
    double d=0;
    for (std::size_t a=0; a<n; ++a)
      for (std::size_t b=0; b<n; ++b) {
        double t = a==b ? -sign<n,q>(a) : 0.;
        for (std::size_t i=0; i<n; ++i) t+=sign<n,q>(i)*linear[i][a]*linear[i][b];
        covariant_detail::check(t);
        d=std::max(d,std::abs(t));
      }
    return d;
  }
  double spin_defect() const requires (n==4 && q==1) {
    return detail::distance(linear,symmetry::cover(this->spin));
  }
  // Both segments must use the same frame and spin trivialization at the join.
  Transport then(const Transport& next) const {
    Transport r;
    r.linear=detail::product(next.linear,linear);
    r.offset=push<Index::upper>(next.linear,offset);
    for (std::size_t i=0; i<n; ++i) r.offset[i]+=next.offset[i];
    covariant_detail::check(r.offset);
    if constexpr (n==4 && q==1) {
      r.spin=symmetry::multiply(next.spin,this->spin);
      detail::finite(r.spin);
    }
    return r;
  }
};

namespace detail {
// A [6/6] diagonal Pade approximant on the affine Lie algebra. Scale by
// the linear block alone because every monomial in the translation is linear
// in that block of data. This makes the method insensitive to length units.
template <std::size_t n, std::size_t q>
inline auto exponential(Tensor2<n+1> a) {
  using covariant_detail::check;
  check(a);
  double norm=0;
  Tensor2<n> block{};
  for (std::size_t i=0; i<n; ++i) {
    double sum=0;
    for (std::size_t j=0; j<n; ++j) {
      block[i][j]=a[i][j];
      sum+=std::abs(a[i][j]);
    }
    norm=std::max(norm,sum);
  }
  unsigned shifts=0;
  while (norm>.25) {
    if (++shifts>32) throw std::overflow_error("Cartan: refine the path to resolve fast transport");
    norm*=.5;
  }
  for (auto& row : a) for (auto& v : row) v=std::ldexp(v,-static_cast<int>(shifts));
  auto power=identity<n+1>(), plus=power, minus=power;
  double coefficient=1;
  for (int k=1; k<=6; ++k) {
    power=product(power,a);
    coefficient*=(7.-k)/(k*(13.-k));
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<=n; ++j) {
        const double v=coefficient*power[i][j];
        plus[i][j]+=v;
        minus[i][j]+=(k%2==1 ? -v : v);
      }
  }
  auto m=product(inverse(minus),plus);
  for (unsigned k=0; k<shifts; ++k) m=product(m,m);
  Transport<n,q> out;
  for (std::size_t i=0; i<n; ++i) {
    for (std::size_t j=0; j<n; ++j) out.linear[i][j]=m[i][j];
    out.offset[i]=m[i][n];
  }
  if constexpr (n==4 && q==1) out.spin=spin_exponential(block);
  return out;
}

template <std::size_t n, std::size_t q>
inline auto increment(const Motion<n,q>& m, double h) {
  Tensor2<n+1> a{};
  for (std::size_t i=0; i<n; ++i) {
    for (std::size_t j=0; j<n; ++j) a[i][j]=h*m.generator[i][j];
    a[i][n]=-h*m.velocity[i];
  }
  return a;
}

// Fourth-order Magnus with two Gauss points. Acting on columns requires
// [late,early] with a positive sign. Project away roundoff in the Lie algebra.
template <std::size_t n, std::size_t q>
inline auto step(const Motion<n,q>& early, const Motion<n,q>& late, double h) {
  auto a=increment(early,h), b=increment(late,h);
  auto ab=product(a,b), ba=product(b,a);
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<=n; ++j)
      a[i][j]=.5*(a[i][j]+b[i][j])+(std::sqrt(3.)/12)*(ba[i][j]-ab[i][j]);
  covariant_detail::check(a);
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=i; j<n; ++j) {
      const double s=sign<n,q>(i)*sign<n,q>(j);
      a[i][j]=.5*(a[i][j]-s*a[j][i]);
      a[j][i]=-s*a[i][j];
    }
  return exponential<n,q>(a);
}
} // namespace detail

template <class C, class Path>
inline auto transport(const C& chart, const Path& path, double from, double to,
                      std::size_t steps, Law law=Law::parallel) {
  using covariant_detail::check;
  check(from); check(to);
  if (!steps || static_cast<double>(steps)>=0x1p52)
    throw std::invalid_argument("Cartan: positive resolvable step count required");
  Transport<C::n,C::q> out;
  motion(chart,path,from,law);
  if (from==to) return out;
  motion(chart,path,to,law);
  const double h=(to-from)/static_cast<double>(steps);
  check(h);
  const double delta=std::sqrt(3.)/6;
  for (std::size_t i=0; i<steps; ++i) {
    const double mid=static_cast<double>(i)+.5;
    const double a=std::fma(h,mid-delta,from), b=std::fma(h,mid+delta,from);
    if (a==b || a<std::min(from,to) || b<std::min(from,to) ||
        a>std::max(from,to) || b>std::max(from,to))
      throw std::domain_error("Cartan: unresolved time grid");
    const auto early=motion(chart,path,a,law);
    const auto late=motion(chart,path,b,law);
    out=out.then(detail::step(early,late,h));
  }
  return out;
}

struct Refinement {
  std::size_t initial=4, maximum=4096;
  double linear_tolerance=1e-9; // dimensionless absolute, also for spin
  double offset_tolerance=1e-9; // absolute length
};

template <std::size_t n, std::size_t q>
struct Estimate {
  Transport<n,q> value;
  std::size_t steps{};
  double linear_error{}, offset_error{};
  bool converged=false;
};

// Uniform doubling and a fourth-order Richardson estimate. The returned
// transport stays a group element. No matrix extrapolation is applied.
template <class C, class Path>
inline auto refine(const C& chart, const Path& path, double from, double to,
                   Refinement options={}, Law law=Law::parallel) {
  if (options.initial==0 || options.initial>options.maximum/2 ||
      !(options.linear_tolerance>0 && options.offset_tolerance>0) ||
      !std::isfinite(options.linear_tolerance) || !std::isfinite(options.offset_tolerance))
    throw std::invalid_argument("Cartan: invalid refinement parameters");
  Estimate<C::n,C::q> r;
  r.steps=options.initial;
  r.value=transport(chart,path,from,to,r.steps,law);
  while (r.steps<=options.maximum/2) {
    r.steps*=2;
    const auto prev=r.value;
    r.value=transport(chart,path,from,to,r.steps,law);
    r.linear_error=detail::distance(prev.linear,r.value.linear)/15;
    if constexpr (C::n==4 && C::q==1)
      r.linear_error=std::max(r.linear_error,detail::distance(prev.spin,r.value.spin)/15);
    r.offset_error=detail::distance(prev.offset,r.value.offset)/15;
    if (r.linear_error<=options.linear_tolerance && r.offset_error<=options.offset_tolerance) {
      r.converged=true;
      break;
    }
  }
  return r;
}
} // namespace physis::geometry::cartan

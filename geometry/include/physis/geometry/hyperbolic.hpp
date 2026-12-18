// Real hyperbolic space of curvature -1/a². Unit ball coordinates and
// coordinate tangent vectors. See hyperbolic.md for conventions and limits.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>

#include "curvature.hpp"

namespace physis::geometry {

template <std::size_t n>
struct FrechetMean {
  Point<n> point{};
  double variance=0;       // weighted mean squared geodesic distance
  double gradient_norm=0;  // metric norm of the gradient of half the variance
  std::size_t iterations=0;
  bool converged=false;
};

template <std::size_t dimension>
class PoincareBall {
 public:
  static_assert(dimension>=2);
  static constexpr std::size_t n=dimension;
  using Vector=Point<n>;

 private:
  using Real=long double;
  using Wide=std::array<Real,n>;
  double radius_;
  static double finite(Real x) {
    if (!(std::abs(x)<=std::numeric_limits<double>::max()))
      throw std::overflow_error("hyperbolic: unrepresentable result");
    return static_cast<double>(x);
  }
  static void check(const Vector& v) {
    for (double a : v) if (!std::isfinite(a)) throw std::invalid_argument("hyperbolic: nonfinite coordinate");
  }
  static Real margin(const Vector& x) {
    check(x);
    // Retain the product and subtraction errors. For points near the
    // ideal boundary even extended precision may lose digits of 1-|x|².
    Real s=1, correction=0;
    for (Real a : x) {
      if (std::abs(a)>=1) throw std::domain_error("hyperbolic: expected an interior point of the unit ball");
      const Real p=a*a, next=s-p, delta=next-s;
      correction+=((s-(next-delta))-(p+delta))+std::fma(-a,a,p);
      s=next;
    }
    s+=correction;
    if (!(s>0)) throw std::domain_error("hyperbolic: expected an interior point of the unit ball");
    return s;
  }
  static Vector interior(const Wide& y) {
    Vector p{};
    for (std::size_t i=0; i<n; ++i) p[i]=finite(y[i]);
    try { margin(p); }
    catch (const std::domain_error&) { throw std::overflow_error("hyperbolic: result reaches the numerical boundary"); }
    return p;
  }
  template<class V>
  static Real norm(const V& v) {
    Real r=0;
    for (Real x : v) r=std::hypot(r,x);
    return r;
  }
  template<class V, class W>
  static Real product(const V& x, const W& y) {
    Real v=0;
    for (std::size_t i=0; i<n; ++i) v+=Real(x[i])*y[i];
    return v;
  }

  struct Arc {
    Real sx, sy, chord, half;  // half the dimensionless geodesic length
    Wide e{}, u{};             // unit chord and initial unit Euclidean tangent
  };
  static Arc arc(const Vector& x, const Vector& y) {
    Arc a{margin(x),margin(y),0,0};
    for (std::size_t i=0; i<n; ++i) a.e[i]=Real(y[i])-x[i];
    a.chord=norm(a.e);
    if (a.chord==0) return a;
    const Real scale=std::sqrt(a.sx*a.sy);
    a.half=std::asinh(a.chord/scale);
    const Real d=std::hypot(a.chord,scale);
    for (std::size_t i=0; i<n; ++i) {
      a.e[i]/=a.chord;
      a.u[i]=(a.sx*a.e[i]-a.chord*x[i])/d;
    }
    return a;
  }

  // x ⊕ (tanh(t) u), u a Euclidean unit vector. Write the denominator
  // as ||u+r x||². Evaluate 1-r separately during a large inward step.
  static Vector advance(const Vector& x, Real sx, const Wide& u, Real t) {
    if (t==0) return x;
    if (!std::isfinite(t)) throw std::overflow_error("hyperbolic: unrepresentable step");
    const Real r=std::tanh(t);
    const Real w=std::exp(-2*t), complement=2*w/(1+w);
    Wide q{};
    for (std::size_t i=0; i<n; ++i) q[i]=t<1 ? u[i]+r*x[i] : (u[i]+x[i])-complement*x[i];
    const Real den=product(q,q);
    if (!(den>0)) throw std::overflow_error("hyperbolic: unresolved exponential map");
    for (std::size_t i=0; i<n; ++i) q[i]=x[i]+sx*r*q[i]/den;
    const auto y=interior(q);
    // Large outward steps must not silently saturate at a finite distance.
    const Real attained=arc(x,y).half;
    if (std::abs(attained-t)>1e-7L*std::max(1.L,t))
      throw std::overflow_error("hyperbolic: geodesic length lost to rounding");
    return y;
  }

 public:
  explicit PoincareBall(double radius=1.) : radius_(radius) {
    if (!(radius>0 && std::isnormal(radius*radius) && std::isfinite(4*radius*radius)))
      throw std::invalid_argument("hyperbolic: positive representable curvature radius required");
  }

  double radius() const { return radius_; }

  // MetricField for the existing jet-based connection and geodesic solvers.
  template<class T>
  Matrix<T,n> operator()(const std::array<T,n>& x) const {
    Vector p{};
    T d=1.;
    for (std::size_t i=0; i<n; ++i) {
      p[i]=calx::differentiation::value(x[i]);
      d-=x[i]*x[i];
    }
    const double s=finite(margin(p));
    // Keep the jet derivatives and use the more accurate constant term.
    d+=T(s-calx::differentiation::value(d));
    const T lambda=(2*radius_)/d;
    const T g=lambda*lambda;
    if (!std::isfinite(calx::differentiation::value(g))) throw std::overflow_error("hyperbolic: metric overflow");
    Matrix<T,n> m{};
    for (std::size_t i=0; i<n; ++i) m[i][i]=g;
    return m;
  }
  double tangent_norm(const Vector& x, const Vector& v) const {
    check(v);
    return finite(2.L*radius_*norm(v)/margin(x));
  }
  double distance(const Vector& x, const Vector& y) const {
    return finite(2.L*radius_*arc(x,y).half);
  }
  Vector log_map(const Vector& x, const Vector& y) const {
    const auto a=arc(x,y);
    Vector v{};
    for (std::size_t i=0; i<n; ++i) v[i]=finite(a.sx*a.half*a.u[i]);
    return v;
  }
  Vector exp_map(const Vector& x, const Vector& v) const {
    const auto sx=margin(x);
    check(v);
    const Real length=norm(v);
    if (length==0) return x;
    Wide u{};
    for (std::size_t i=0; i<n; ++i) u[i]=v[i]/length;
    return advance(x,sx,u,length/sx);
  }
  Vector interpolate(const Vector& x, const Vector& y, double fraction) const {
    if (!(fraction>=0 && fraction<=1)) throw std::invalid_argument("hyperbolic: expected fraction in [0,1]");
    const auto a=arc(x,y);
    if (fraction==0 || a.chord==0) return x;
    if (fraction==1) return y;
    // Hyperbolic sine interpolation of the two Lorentz lifts followed
    // by projection. Use scaled ratios to avoid overflowing the lifts.
    const Real r=2*a.half;
    const auto weight=[r](Real t) {
      return std::exp((t-1)*r)*std::expm1(-2*t*r)/std::expm1(-2*r);
    };
    const Real a0=weight(1.L-fraction), a1=weight(fraction);
    const Real u=a0/a.sx, v=a1/a.sy, den=u+v+.5L*(1-a0-a1);
    Wide z{};
    for (std::size_t i=0; i<n; ++i) z[i]=(u*x[i]+v*y[i])/den;
    return interior(z);
  }

  // Parallel transport along the unique geodesic from x to y. In the
  // geodesic two-plane the chord bisects the two directed tangents.
  // Two axial reflections rotate one tangent to the other and act as
  // identity on the orthogonal complement. A conformal factor rescales.
  Vector parallel_transport(const Vector& x, const Vector& y, const Vector& v) const {
    const auto a=arc(x,y);
    check(v);
    if (a.chord==0) return v;
    Wide w{};
    const Real b=2*product(a.u,v);
    for (std::size_t i=0; i<n; ++i) w[i]=b*a.u[i]-v[i];
    const Real c=2*product(a.e,w);
    Vector out{};
    for (std::size_t i=0; i<n; ++i) out[i]=finite((c*a.e[i]-w[i])*a.sy/a.sx);
    return out;
  }

  // Move the vertex opposite a longest Euclidean chord to the origin.
  // This avoids differencing a close pair of images from a distant pivot.
  double triangle_area(const Vector& p, const Vector& q, const Vector& r) const {
    const auto square=[](const Vector& u, const Vector& v) {
      Real d=0;
      for (std::size_t i=0; i<n; ++i) {
        const Real t=Real(u[i])-v[i];
        d+=t*t;
      }
      return d;
    };
    const Real pq=square(p,q), qr=square(q,r), rp=square(r,p);
    const std::size_t pivot=qr>=rp && qr>=pq ? 0 : (rp>=pq ? 1 : 2);
    const std::array points{&p,&q,&r};
    const auto& x=*points[pivot];
    const auto& y=*points[(pivot+1)%3];
    const auto& z=*points[(pivot+2)%3];
    const auto a=arc(x,y), b=arc(x,z);
    if (a.chord==0 || b.chord==0 || y==z) return 0;
    // In coordinates moving x to zero let u,v be the images of y,z.
    // Then u+x=sx*(y-x+sy*x)/Dy. Form d=(v-u)/sx before subtracting
    // nearly equal images and cancel sx from both arguments of atan2.
    const Real Dy=a.chord*a.chord+a.sx*a.sy, Dz=b.chord*b.chord+b.sx*b.sy;
    Wide d{};
    for (std::size_t i=0; i<n; ++i) {
      const Real Y=((Real(y[i])-x[i])+a.sy*x[i])/Dy;
      const Real Z=((Real(z[i])-x[i])+b.sy*x[i])/Dz;
      d[i]=Z-Y;
    }
    Real wedge=0;
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=i+1; j<n; ++j)
        wedge=std::hypot(wedge,a.u[i]*d[j]-a.u[j]*d[i]);
    const Real den=.5L*(a.sy/Dy+b.sy/Dz+a.sx*product(d,d));
    return finite(2.L*radius_*radius_*std::atan2(std::tanh(a.half)*wedge,den));
  }

  // Hyperboloid of radius a, time coordinate first. Refuse a result
  // indistinguishable in binary64 from a point on the light cone.
  Point<n+1> hyperboloid(const Vector& x) const {
    const auto s=margin(x);
    Point<n+1> y{};
    y[0]=finite(radius_*(2/s-1));
    double spatial=0;
    for (std::size_t i=0; i<n; ++i) {
      y[i+1]=finite(2.L*radius_*x[i]/s);
      spatial=std::hypot(spatial,y[i+1]);
    }
    if (!(y[0]>spatial)) throw std::overflow_error("hyperbolic: hyperboloid reaches numerical light cone");
    return y;
  }
  Vector from_hyperboloid(const Point<n+1>& y) const {
    double spatial=0;
    for (std::size_t i=1; i<=n; ++i) spatial=std::hypot(spatial,y[i]);
    const double t=std::hypot(radius_,spatial);
    if (!(std::isfinite(y[0]) && y[0]>spatial &&
          std::abs(t-y[0])<=64*std::numeric_limits<double>::epsilon()*t))
      throw std::domain_error("hyperbolic: invalid future hyperboloid point");
    Wide x{};
    for (std::size_t i=0; i<n; ++i) x[i]=y[i+1]/(Real(y[0])+radius_);
    return interior(x);
  }

  // Upper half-space has positive last coordinate and metric a² I / y_n².
  Vector half_space(const Vector& x) const {
    const auto sx=margin(x);
    const Real last=1.L-x.back();
    Real den=last*last;
    for (std::size_t i=0; i<n-1; ++i) den+=Real(x[i])*x[i];
    Vector y{};
    for (std::size_t i=0; i<n-1; ++i) y[i]=finite(2.L*x[i]/den);
    y.back()=finite(sx/den);
    if (!(y.back()>0)) throw std::overflow_error("hyperbolic: unrepresentable height");
    return y;
  }
  Vector from_half_space(const Vector& y) const {
    check(y);
    if (!(y.back()>0)) throw std::domain_error("hyperbolic: half-space height must be positive");
    const Real q=product(y,y);
    const Real den=q+2.L*y.back()+1;
    Wide x{};
    for (std::size_t i=0; i<n-1; ++i) x[i]=2.L*y[i]/den;
    x.back()=(q-1)/den;
    return interior(x);
  }

  // Weighted Fréchet mean via Riemannian Newton steps with backtracking.
  // The stopping tolerance is a distance in units of the curvature radius.
  FrechetMean<n> frechet_mean(std::span<const Vector> points, std::span<const double> weights={},
                               double tolerance=1e-11, std::size_t max_iterations=64) const {
    if (points.empty() || (!weights.empty() && weights.size()!=points.size()) ||
        !(tolerance>0 && std::isfinite(tolerance))) throw std::invalid_argument("hyperbolic: invalid mean inputs");
    const auto weight=[&](std::size_t i)->Real {return weights.empty() ? 1. : weights[i];};
    Real total=0;
    Wide average{};
    for (std::size_t i=0; i<points.size(); ++i) {
      margin(points[i]);
      const Real w=weight(i);
      if (!(w>=0 && std::isfinite(w))) throw std::invalid_argument("hyperbolic: invalid mean weight");
      total+=w;
      for (std::size_t j=0; j<n; ++j) average[j]+=w*points[i][j];
    }
    if (!(total>0 && std::isfinite(total))) throw std::invalid_argument("hyperbolic: invalid total weight");
    for (auto& x : average) x/=total;

    struct State { Wide descent{}; Matrix<Real,n> hessian{}; Real cost=0, residual=0; };
    const auto evaluate=[&](const Vector& x) {
      State v;
      for (std::size_t i=0; i<points.size(); ++i) if (weight(i)>0) {
        const auto a=arc(x,points[i]);
        const Real r=2*a.half, w=weight(i)/total;
        const Real c=r==0 ? 1 : r/std::tanh(r);
        v.cost+=.5L*w*r*r;
        for (std::size_t j=0; j<n; ++j) {
          v.descent[j]+=w*r*a.u[j];
          for (std::size_t k=0; k<n; ++k)
            v.hessian[j][k]+=w*((j==k ? c : 0)+(1-c)*a.u[j]*a.u[k]);
        }
      }
      v.residual=norm(v.descent);
      return v;
    };
    FrechetMean<n> result;
    result.point=interior(average);
    auto current=evaluate(result.point);
    while (current.residual>tolerance && result.iterations<max_iterations) {
      Tensor2<n> H{};
      for (std::size_t i=0; i<n; ++i)
        for (std::size_t j=0; j<n; ++j) H[i][j]=finite(current.hessian[i][j]);
      const auto inv=inverse(H);
      Wide u{};
      for (std::size_t i=0; i<n; ++i) u[i]=product(inv[i],current.descent);
      const Real slope=product(u,current.descent), length=norm(u);
      if (!(slope>0 && length>0)) break;
      for (auto& a : u) a/=length;
      bool accepted=false;
      for (Real step=1; step>=1e-12L; step*=.5L) {
        Vector candidate;
        try { candidate=advance(result.point,margin(result.point),u,.5L*step*length); }
        catch (const std::overflow_error&) { continue; }
        if (candidate==result.point) break;
        const auto trial=evaluate(candidate);
        const Real decrease=current.cost-trial.cost;
        // Near a stationary point objective changes may be below the
        // precision of the sum. Demand a real residual reduction there.
        const Real noise=64*std::numeric_limits<double>::epsilon()*current.cost;
        if (decrease>=1e-4L*step*slope || (std::abs(decrease)<=noise && trial.residual<current.residual)) {
          current=trial;
          result.point=candidate;
          ++result.iterations;
          accepted=true;
          break;
        }
      }
      if (!accepted) break;
    }
    result.gradient_norm=finite(radius_*current.residual);
    result.variance=finite(2.L*radius_*radius_*current.cost);
    result.converged=current.residual<=tolerance;
    return result;
  }
};

}  // namespace physis::geometry

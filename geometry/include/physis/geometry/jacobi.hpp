// Variations of affine geodesics and Levi-Civita parallel transport in one
// chart. See jacobi.md for conventions, the null-screen application and tests.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "covariant.hpp"
#include "geodesic.hpp"

namespace physis::geometry {

namespace jacobi_detail {
using covariant_detail::check;

template<std::size_t n>
inline Tensor2<n> identity() {
  Tensor2<n> result{};
  for (std::size_t i=0; i<n; ++i) result[i][i]=1;
  return result;
}

template<std::size_t n>
inline Point<n> apply(const Tensor2<n>& a, const Point<n>& v) {
  Point<n> r{};
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) r[i]+=a[i][j]*v[j];
  check(r);
  return r;
}

template<std::size_t n>
inline Tensor2<n> product(const Tensor2<n>& a, const Tensor2<n>& b) {
  Tensor2<n> r{};
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j)
      for (std::size_t k=0; k<n; ++k) r[i][j]+=a[i][k]*b[k][j];
  check(r);
  return r;
}

// Λ^i_j = Γ^i_aj u^a. In the coordinate frame D_t V = dV/dt + Λ V.
template<std::size_t n>
inline Tensor2<n> connection(const LeviCivita<n>& c, const Point<n>& u) {
  Tensor2<n> l{};
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j)
      for (std::size_t a=0; a<n; ++a) l[i][j]+=c.Gamma[i][a][j]*u[a];
  check(l);
  return l;
}

// Contract before multiplying connection coefficients. The quadratic
// terms in R^i_jab u^j u^a are (Λ²)^i_b - Γ^i_bk (Λu)^k.
template<std::size_t n>
inline Tensor2<n> tidal(const LeviCivita<n>& c, const Point<n>& u, const Tensor2<n>& l) {
  auto f=product(l,l);
  const auto q=jacobi_detail::apply(l,u);
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t b=0; b<n; ++b)
      for (std::size_t a=0; a<n; ++a) {
        f[i][b]-=c.Gamma[i][b][a]*q[a];
        for (std::size_t j=0; j<n; ++j)
          f[i][b]+=(c.dGamma[a][i][b][j]-c.dGamma[b][i][a][j])*u[j]*u[a];
      }
  check(f);
  return f;
}

template<std::size_t n, class State>
inline Tensor2<n> block(const State& y, std::size_t offset) {
  Tensor2<n> r{};
  for (std::size_t i=0; i<n; ++i)
    for (std::size_t j=0; j<n; ++j) r[i][j]=y[offset+i*n+j];
  return r;
}

inline void interval(double dt, std::size_t steps) {
  if (!steps || !std::isfinite(dt) || (dt!=0 && !std::isnormal(dt/static_cast<double>(steps))))
    throw std::invalid_argument("jacobi: expected finite interval and representable steps");
}
}  // namespace jacobi_detail

// The operator F in D_t² J = F J. On a round sphere, transverse
// separations oscillate with angular frequency speed/radius.
template<std::size_t n>
inline Tensor2<n> tidal_operator(const LeviCivita<n>& c, const Point<n>& u) {
  return jacobi_detail::tidal(c,u,jacobi_detail::connection(c,u));
}

template<std::size_t n>
struct ParallelTransport {
  Tensor2<n> matrix{};
  Point<n> operator()(const Point<n>& v) const { return jacobi_detail::apply(matrix,v); }
};

// The prescribed curve accepts a dual scalar and returns an array of duals.
// Its parameter can be unrelated to arc length. Reverse by exchanging bounds.
template<MetricField M, class Curve>
inline ParallelTransport<M::n> transport_along(const M& metric, const Curve& curve,
                                              double start, double end, std::size_t steps) {
  constexpr std::size_t n=M::n;
  using Dual=calx::differentiation::Dual<1>;
  using State=std::array<double,n*n+1>;
  jacobi_detail::interval(end-start,steps);
  auto connection_at=[&](double t) {
    Dual s=t;
    s.d[0]=1;
    const std::array<Dual,n> p=curve(s);
    Point<n> x{},v{};
    for (std::size_t i=0; i<n; ++i) {
      x[i]=p[i].v;
      v[i]=p[i].d[0];
    }
    return jacobi_detail::connection(levi_civita(metric,x),v);
  };
  if (start==end) {
    (void)connection_at(start);
    return {jacobi_detail::identity<n>()};
  }
  State y{};
  for (std::size_t i=0; i<n; ++i) y[i*n+i]=1.;
  double left=start;
  for (std::size_t step=0; step<steps; ++step) {
    const double right=std::lerp(start,end,static_cast<double>(step+1)/static_cast<double>(steps));
    if (right==left) throw std::domain_error("transport_along: parameter step lost to rounding");
    // Integrate a local clock in [0,1] to evaluate both endpoints exactly.
    y.back()=0;
    auto rhs=[&](const State& z, State& dz) {
      const auto l=connection_at(std::lerp(left,right,z.back()));
      dz.fill(0);
      dz.back()=1;
      for (std::size_t i=0; i<n; ++i)
        for (std::size_t j=0; j<n; ++j)
          for (std::size_t k=0; k<n; ++k)
            dz[i*n+j]-=(right-left)*l[i][k]*z[k*n+j];
    };
    calx::integrators::rk4(rhs,y,1.);
    jacobi_detail::check(y);
    left=right;
  }
  return {jacobi_detail::block<n>(y,0)};
}

template<std::size_t n>
struct JacobiField {
  Point<n> separation{},rate{};  // J, D_t J
};

struct JacobiDefect {
  double tangent=0;    // P u_0 - u_1
  double isometry=0;   // P^T g_1 P - g_0
  double wronskian=0;  // pullback of the covariant Jacobi symplectic form
};

template<std::size_t n>
struct JacobiFlow {
  double interval=0;
  Point<n> initial_position{},initial_velocity{},position{},velocity{};
  Tensor2<n> initial_metric{},final_metric{},initial_connection{},final_connection{};
  ParallelTransport<n> parallel{};
  Tensor2<n> A{},B{},C{},D{};  // [J; D_t J]_1 = [A B; C D] [J; D_t J]_0

  JacobiField<n> propagate(const Point<n>& separation, const Point<n>& rate) const {
    JacobiField<n> p;
    for (std::size_t i=0; i<n; ++i)
      for (std::size_t j=0; j<n; ++j) {
        p.separation[i]+=A[i][j]*separation[j]+B[i][j]*rate[j];
        p.rate[i]+=C[i][j]*separation[j]+D[i][j]*rate[j];
      }
    jacobi_detail::check(p.separation);
    jacobi_detail::check(p.rate);
    return p;
  }

  // Differentiate the chart phase (x,u) at fixed affine interval.
  Phase<n> coordinate_variation(const Point<n>& dx, const Point<n>& du) const {
    auto w=jacobi_detail::apply(initial_connection,dx);
    for (std::size_t i=0; i<n; ++i) w[i]+=du[i];
    auto p=propagate(dx,w);
    const auto correction=jacobi_detail::apply(final_connection,p.separation);
    for (std::size_t i=0; i<n; ++i) p.rate[i]-=correction[i];
    jacobi_detail::check(p.rate);
    return phase(p.separation,p.rate);
  }

  // d exp_x at interval * initial_velocity, in coordinate bases.
  Tensor2<n> exp_differential() const {
    if (interval==0) return jacobi_detail::identity<n>();
    auto m=B;
    for (auto& row : m) for (double& v : row) v/=interval;
    jacobi_detail::check(m);
    return m;
  }

  // Signed Jacobian in parallel-related frames. A zero is compatible with
  // conjugacy. A sign test alone misses zeros of even multiplicity.
  double signed_volume() const {
    const auto m=jacobi_detail::product(inverse(parallel.matrix),exp_differential());
    const double det=determinant(m);
    jacobi_detail::check(det);
    return det;
  }

  // Absolute maximum component errors. Test convergence separately.
  JacobiDefect defect() const {
    JacobiDefect r;
    auto update=[](double& maximum,double x) {
      jacobi_detail::check(x);
      maximum=std::max(maximum,std::abs(x));
    };
    auto inner=[&](const Tensor2<n>& m, std::size_t i, const Tensor2<n>& p, std::size_t j) {
      double value=0;
      for (std::size_t k=0; k<n; ++k)
        for (std::size_t l=0; l<n; ++l) value+=m[k][i]*final_metric[k][l]*p[l][j];
      return value;
    };
    const auto u=parallel(initial_velocity);
    for (std::size_t i=0; i<n; ++i) {
      update(r.tangent,u[i]-velocity[i]);
      for (std::size_t j=0; j<n; ++j) {
        update(r.isometry,inner(parallel.matrix,i,parallel.matrix,j)-initial_metric[i][j]);
        update(r.wronskian,inner(A,i,C,j)-inner(C,i,A,j));
        update(r.wronskian,inner(B,i,D,j)-inner(D,i,B,j));
        update(r.wronskian,inner(A,i,D,j)-inner(C,i,B,j)-initial_metric[i][j]);
      }
    }
    return r;
  }
};

// Integrate one geodesic, a parallel frame, and the full fundamental
// matrix of its Jacobi equation with shared fixed-step RK4 stages.
template<MetricField M>
inline JacobiFlow<M::n> jacobi_flow(const M& metric, const Point<M::n>& x,
                                   const Point<M::n>& u, double interval, std::size_t steps) {
  constexpr std::size_t n=M::n;
  constexpr std::size_t P=2*n,A=P+n*n,B=A+n*n,C=B+n*n,D=C+n*n;
  using State=std::array<double,D+n*n>;
  jacobi_detail::interval(interval,steps);
  const auto start=levi_civita(metric,x);
  JacobiFlow<n> r;
  r.interval=interval;
  r.initial_position=x;
  r.initial_velocity=u;
  r.initial_metric=start.g;
  r.initial_connection=jacobi_detail::connection(start,u);
  State y{};
  for (std::size_t i=0; i<n; ++i) {
    y[i]=x[i];
    y[i+n]=u[i];
    y[P+i*n+i]=y[A+i*n+i]=y[D+i*n+i]=1;
  }
  auto rhs=[&](const State& z, State& dz) {
    Point<n> p{},v{};
    for (std::size_t i=0; i<n; ++i) {
      p[i]=z[i];
      v[i]=z[i+n];
    }
    const auto c=levi_civita(metric,p);
    const auto l=jacobi_detail::connection(c,v);
    const auto f=jacobi_detail::tidal(c,v,l);
    dz.fill(0.);
    for (std::size_t i=0; i<n; ++i) {
      dz[i]=v[i];
      for (std::size_t k=0; k<n; ++k) dz[i+n]-=l[i][k]*v[k];
      for (std::size_t j=0; j<n; ++j) {
        const auto ij=i*n+j;
        dz[A+ij]=z[C+ij];
        dz[B+ij]=z[D+ij];
        for (std::size_t k=0; k<n; ++k) {
          const auto kj=k*n+j;
          dz[P+ij]-=l[i][k]*z[P+kj];
          dz[A+ij]-=l[i][k]*z[A+kj];
          dz[B+ij]-=l[i][k]*z[B+kj];
          dz[C+ij]+=f[i][k]*z[A+kj]-l[i][k]*z[C+kj];
          dz[D+ij]+=f[i][k]*z[B+kj]-l[i][k]*z[D+kj];
        }
      }
    }
    jacobi_detail::check(dz);
  };
  if (interval!=0) {
    const double h=interval/static_cast<double>(steps);
    for (std::size_t i=0; i<steps; ++i) calx::integrators::rk4(rhs,y,h);
  }
  jacobi_detail::check(y);
  for (std::size_t i=0; i<n; ++i) {
    r.position[i]=y[i];
    r.velocity[i]=y[i+n];
  }
  const auto end=levi_civita(metric,r.position);
  r.final_metric=end.g;
  r.final_connection=jacobi_detail::connection(end,r.velocity);
  r.parallel.matrix=jacobi_detail::block<n>(y,P);
  r.A=jacobi_detail::block<n>(y,A);
  r.B=jacobi_detail::block<n>(y,B);
  r.C=jacobi_detail::block<n>(y,C);
  r.D=jacobi_detail::block<n>(y,D);
  return r;
}

// Geometric optics in four dimensions with signature (-,+,+,+).
struct OpticalMap {
  Tensor2<2> matrix{};  // observed angle to separation in transported screen
  double signed_area=0;
  double angular_diameter_distance=0;
  double major=0,minor=0;  // principal proper separations per radian
};

namespace jacobi_detail {
inline void expect(double x, double value) {
  if (!(std::abs(x-value)<=1e-10))
    throw std::domain_error("jacobi: expected a null ray and orthonormal observer screen");
}

// Normalize by an exact power of two. Compensate the rounded product
// in the 2x2 determinant and get the smaller axis from the area.
inline OpticalMap optical_map(const Tensor2<2>& m) {
  check(m);
  OpticalMap r;
  r.matrix=m;
  const double size=std::max({std::abs(m[0][0]),std::abs(m[0][1]),
                              std::abs(m[1][0]),std::abs(m[1][1])});
  if (!size) return r;
  const int e=std::ilogb(size);
  auto scale=[&](double x) {
    const double y=std::scalbn(x,-e);
    if (x!=0 && !std::isnormal(y))
      throw std::domain_error("jacobi: unresolved optical matrix scale");
    return y;
  };
  const double a=scale(m[0][0]),b=scale(m[0][1]),c=scale(m[1][0]),d=scale(m[1][1]);
  const double bc=b*c;
  const double det=std::fma(a,d,-bc)+std::fma(-b,c,bc);
  if (!std::isnormal(det) && ((a!=0 && d!=0 && !std::isnormal(a*d)) ||
                              (b!=0 && c!=0 && !std::isnormal(bc))))
    throw std::domain_error("jacobi: unresolved optical determinant");
  const double major=.5*(std::hypot(a+d,b-c)+std::hypot(a-d,b+c));
  r.signed_area=std::scalbn(det,2*e);
  if (det!=0 && !std::isnormal(r.signed_area))
    throw std::domain_error("jacobi: unrepresentable screen area");
  r.angular_diameter_distance=std::sqrt(std::abs(r.signed_area));
  r.major=std::scalbn(major,e);
  r.minor=std::min(r.major,std::scalbn(std::abs(det)/major,e));
  check(r.major);
  check(r.minor);
  return r;
}

inline double observed_energy(const JacobiFlow<4>& r, const Point<4>& observer) {
  const auto& g=r.initial_metric;
  expect(contract(g,observer,observer),-1);
  const auto k=r.initial_velocity;
  const double e=contract(g,k,observer);
  if (!std::isnormal(e) || negative_directions(g)!=1)
    throw std::domain_error("jacobi: expected nonzero observed frequency in Lorentzian signature");
  auto v=k;
  for (double& a : v) a/=std::abs(e);
  expect(contract(g,v,v),0);
  return e;
}
}  // namespace jacobi_detail

// The observer is at the initial point, with unit four-velocity. The
// frequency factor converts angular separation to initial affine rate.
inline OpticalMap null_screen(const JacobiFlow<4>& r, const Point<4>& observer,
                              const Point<4>& first, const Point<4>& second) {
  const auto& g=r.initial_metric;
  const double omega=std::abs(jacobi_detail::observed_energy(r,observer));
  const std::array<Point<4>,2> basis{first,second};
  auto k=r.initial_velocity;
  for (double& a : k) a/=omega;
  for (const auto& v : basis) {
    jacobi_detail::expect(contract(g,v,v),1);
    jacobi_detail::expect(contract(g,v,k),0);
    jacobi_detail::expect(contract(g,v,observer),0);
  }
  jacobi_detail::expect(contract(g,first,second),0);
  Tensor2<2> m{};
  for (std::size_t i=0; i<2; ++i) {
    const auto v=r.parallel(basis[i]);
    for (std::size_t j=0; j<2; ++j)
      m[i][j]=omega*contract(r.final_metric,v,jacobi_detail::apply(r.B,basis[j]));
  }
  return jacobi_detail::optical_map(m);
}

// 1 + z. The observer and emitter must use the same time orientation.
inline double redshift_factor(const JacobiFlow<4>& r, const Point<4>& observer, const Point<4>& emitter) {
  const double eo=jacobi_detail::observed_energy(r,observer);
  jacobi_detail::expect(contract(r.final_metric,emitter,emitter),-1);
  const double source=contract(r.final_metric,r.velocity,emitter);
  const double factor=source/eo;
  if (!(factor>0 && std::isfinite(factor)))
    throw std::domain_error("jacobi: invalid emitter frequency or time orientation");
  return factor;
}

}  // namespace physis::geometry

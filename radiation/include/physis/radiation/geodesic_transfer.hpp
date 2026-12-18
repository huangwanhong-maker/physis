// Trace from an observer into the past, then transfer from source to
// observer. The future photon momentum is exposed to the plasma model.
// See geodesic_transfer.md for screen, units and accuracy conventions.
#pragma once

#include <physis/geometry/jacobi.hpp>
#include <physis/radiation/polarized_transfer.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::radiation {

using RayVector=geometry::Point<4>;

// Orthonormal tetrad in signature (-,+,+,+). Sight points toward the
// source. First and second orient the observer's linear polarization axes.
struct RayCamera {
  RayVector position,velocity,sight,first,second;

  // Pinhole image-plane slopes in units of focal length. Apply the
  // shortest rest-space rotation to the sight line and both screen axes.
  RayCamera pixel(double x,double y) const {
    const double norm=std::hypot(1.,x,y);
    if (!std::isfinite(norm)) throw std::invalid_argument("ray: invalid camera slopes");
    auto p=*this;
    for (std::size_t i=0; i<4; ++i) {
      p.sight[i]=sight[i]/norm+(x/norm)*first[i]+(y/norm)*second[i];
      p.first[i]-=(x/(1+norm))*(sight[i]+p.sight[i]);
      p.second[i]-=(y/(1+norm))*(sight[i]+p.sight[i]);
    }
    return p;
  }
};

struct RayGrid {
  double affine_depth;                 // positive, with unit photon energy at the observer
  std::size_t segments;
  double metres_per_unit=1.;            // metres per metric length unit
  std::size_t steps_per_half=1;         // RK4 substeps between a face and its midpoint
  double tolerance=1e-6;                 // dimensionless null and tetrad drift guard
};

struct RayPoint {
  double affine_distance;              // increases away from the observer
  RayVector position;
  RayVector photon;                     // future-directed contravariant k
  geometry::Tensor2<4> metric;
};

struct PlasmaFrame {
  RayVector velocity;                  // unit future-directed four-velocity
  std::optional<RayVector> positive_q{}; // projected positive-Q axis, transported first axis if absent
};

struct RaySample {
  RayPoint point;
  RaySegment segment;
  RayVector velocity;
  RayVector direction;                 // unit spatial propagation direction seen by the fluid
  std::array<RayVector,2> screen;        // transported observer basis in the fluid rest space
};

struct GeodesicRay {
  std::vector<RaySample> samples;        // farthest first
  geometry::JacobiFlow<4> flow;         // observer to far endpoint, PAST tangent
  geometry::OpticalMap optics;          // endpoint angle-to-separation map in metric length units
  double metres_per_unit=1.;
  double max_null_error=0;
  double max_frame_error=0;

  double angular_diameter_m() const {
    return transfer_detail::narrow(static_cast<long double>(optics.angular_diameter_distance)*metres_per_unit);
  }

  // Reuse the achromatic path for several observer frequencies. Provider
  // takes (const RaySample&, comoving_frequency_hz).
  template<class Provider>
  RayTransfer transfer(double observer_hz,Provider provider,Stokes background={}) const {
    std::vector<RaySegment> ray;
    ray.reserve(samples.size());
    for (const auto& s : samples) ray.push_back(s.segment);
    return polarized_transfer(observer_hz,ray,[&](std::size_t i,double local) {
      return provider(samples[i],local);
    },background);
  }
};

namespace ray_detail {

using Flow=geometry::JacobiFlow<4>;
using Metric=geometry::Tensor2<4>;

inline RayVector column(const Metric& m,std::size_t j) {
  return {m[0][j],m[1][j],m[2][j],m[3][j]};
}

// Compose the parallel propagators and the four covariant Jacobi blocks
// at a common phase-space point. Retain the original camera metadata.
inline void append(Flow& path,const Flow& step) {
  for (std::size_t j=0; j<4; ++j) {
    const auto e=step.parallel(column(path.parallel.matrix,j));
    const auto ac=step.propagate(column(path.A,j),column(path.C,j));
    const auto bd=step.propagate(column(path.B,j),column(path.D,j));
    for (std::size_t i=0; i<4; ++i) {
      path.parallel.matrix[i][j]=e[i];
      path.A[i][j]=ac.separation[i];
      path.C[i][j]=ac.rate[i];
      path.B[i][j]=bd.separation[i];
      path.D[i][j]=bd.rate[i];
    }
  }
  path.position=step.position;
  path.velocity=step.velocity;
  path.final_metric=step.final_metric;
  path.final_connection=step.final_connection;
  path.interval+=step.interval;
}

inline void metric_check(const Metric& g) {
  for (std::size_t i=0; i<4; ++i) for (std::size_t j=0; j<4; ++j) {
    const double scale=std::max({1.,std::abs(g[i][j]),std::abs(g[j][i])});
    if (!std::isfinite(g[i][j]) || std::abs(g[i][j]-g[j][i])>1e-12*scale)
      throw std::domain_error("ray: metric must be finite and symmetric");
  }
  if (geometry::negative_directions(g)!=1)
    throw std::domain_error("ray: expected metric signature (-,+,+,+)");
}

inline void error(double value,double& maximum,double tolerance) {
  if (!(std::abs(value)<=tolerance))
    throw std::domain_error("ray: null or frame drift exceeds tolerance, refine the trajectory or check the chart");
  maximum=std::max(maximum,std::abs(value));
}

inline void frame_check(const Metric& g,const RayVector& u,const RayVector& direction,
                        const std::array<RayVector,2>& basis,double& maximum,double tolerance) {
  const std::array<RayVector,4> axes{u,direction,basis[0],basis[1]};
  for (int i=0; i<4; ++i) for (int j=i; j<4; ++j) {
    const double expected=i==j ? (i ? 1. : -1.) : 0.;
    error(geometry::contract(g,axes[i],axes[j])-expected,maximum,tolerance);
  }
}

inline void add(RayVector& v,double a,const RayVector& w) {
  for (std::size_t j=0; j<4; ++j) v[j]+=a*w[j];
}

inline void normalize(const Metric& g,RayVector& v) {
  const auto n=std::sqrt(geometry::contract(g,v,v));
  if (!transfer_detail::positive(n)) throw std::domain_error("ray: degenerate spatial direction");
  for (double& x : v) x/=n;
}

inline double angle(const RaySample& sample,const RayVector& axis) {
  const auto& g=sample.point.metric;
  const double a=geometry::contract(g,axis,sample.screen[0]);
  const double b=geometry::contract(g,axis,sample.screen[1]);
  const double transverse=std::hypot(a,b);
  const double parallel=std::hypot(geometry::contract(g,axis,sample.velocity),
                                   geometry::contract(g,axis,sample.direction));
  if (!(std::isfinite(transverse) && transverse>128*std::numeric_limits<double>::epsilon()*parallel))
    throw std::domain_error("ray: local polarization axis has no resolved screen projection");
  return std::atan2(b,a);
}

inline RaySample midpoint(RayPoint point,const PlasmaFrame& fluid,const std::array<RayVector,2>& transported,
                          double observer_energy,double interval_m,GeodesicRay& path,double tolerance) {
  const auto& g=point.metric;
  const auto& k=point.photon;
  const auto& u=fluid.velocity;
  if (!(std::abs(geometry::contract(g,u,u)+1.)<=1e-10))
    throw std::domain_error("ray: expected unit comoving four-velocity");
  RayVector covector{};
  for (std::size_t i=0; i<4; ++i) for (std::size_t j=0; j<4; ++j) covector[i]+=g[i][j]*k[j];
  auto segment=affine_segment(covector,u,observer_energy,interval_m);
  const double energy=observer_energy/segment.g;
  if (!transfer_detail::positive(energy) || !transfer_detail::positive(segment.length_m))
    throw std::domain_error("ray: unresolved comoving photon energy or segment length");

  // Screen representatives can change by a multiple of k. Enforce
  // u.e=0 in the local fluid frame before taking any polarization angles.
  RayVector n{};
  for (std::size_t j=0; j<4; ++j) n[j]=k[j]/energy-u[j];
  auto basis=transported;
  for (auto& e : basis) add(e,geometry::contract(g,u,e)/energy,k);
  frame_check(g,u,n,basis,path.max_frame_error,tolerance);
  // Correct only residual frame drift after checking its size.
  add(n,geometry::contract(g,u,n),u);
  normalize(g,n);
  for (std::size_t i=0; i<2; ++i) {
    auto& e=basis[i];
    add(e,geometry::contract(g,u,e),u);
    add(e,-geometry::contract(g,n,e),n);
    if (i==1) add(e,-geometry::contract(g,basis[0],e),basis[0]);
    normalize(g,e);
  }
  RaySample sample{point,segment,u,n,basis};
  if (fluid.positive_q) sample.segment.angle=angle(sample,*fluid.positive_q);
  return sample;
}

}  // namespace ray_detail

// One smooth Lorentzian chart. The medium callback receives a RayPoint
// at each midpoint, in order from observer into the past.
template<geometry::MetricField M,class Medium> requires (M::n==4)
GeodesicRay trace_ray(const M& metric,const RayCamera& camera,RayGrid grid,Medium medium) {
  using geometry::contract;
  GeodesicRay path;
  if (!grid.segments || grid.segments>path.samples.max_size() || !grid.steps_per_half ||
      !transfer_detail::positive(grid.affine_depth) || !transfer_detail::positive(grid.metres_per_unit) ||
      !(grid.tolerance>0 && grid.tolerance<1))
    throw std::invalid_argument("ray: invalid affine grid, length scale or tolerance");
  const double h=grid.affine_depth/static_cast<double>(grid.segments);
  const double interval_m=transfer_detail::narrow(static_cast<long double>(h)*grid.metres_per_unit);
  if (!std::isnormal(.5*h/grid.steps_per_half) || !transfer_detail::positive(interval_m))
    throw std::invalid_argument("ray: unresolved affine interval");
  path.metres_per_unit=grid.metres_per_unit;
  RayVector past{};
  for (std::size_t i=0; i<4; ++i) past[i]=camera.sight[i]-camera.velocity[i];
  auto& flow=path.flow;
  flow=geometry::jacobi_flow(metric,camera.position,past,0.,1);
  ray_detail::metric_check(flow.initial_metric);
  ray_detail::frame_check(flow.initial_metric,camera.velocity,camera.sight,{camera.first,camera.second},
                          path.max_frame_error,1e-10);
  const double energy=contract(flow.initial_metric,past,camera.velocity);
  (void)geometry::null_screen(flow,camera.velocity,camera.first,camera.second);
  path.samples.reserve(grid.segments);

  const auto advance=[&] {
    const auto part=geometry::jacobi_flow(metric,flow.position,flow.velocity,.5*h,grid.steps_per_half);
    ray_detail::append(flow,part);
    const auto& g=flow.final_metric;
    ray_detail::metric_check(g);
    const auto u=flow.parallel(camera.velocity);
    auto sight=flow.velocity;
    ray_detail::add(sight,1.,u);
    const std::array basis{flow.parallel(camera.first),flow.parallel(camera.second)};
    ray_detail::error(contract(g,flow.velocity,flow.velocity)/(energy*energy),
                      path.max_null_error,grid.tolerance);
    ray_detail::frame_check(g,u,sight,basis,path.max_frame_error,grid.tolerance);
    return basis;
  };
  for (std::size_t i=0; i<grid.segments; ++i) {
    const auto basis=advance();
    auto future=flow.velocity;
    for (double& x : future) x=-x;
    const RayPoint point{(i+.5)*h,flow.position,future,flow.final_metric};
    const PlasmaFrame fluid=medium(point);
    path.samples.push_back(ray_detail::midpoint(point,fluid,basis,energy,interval_m,path,grid.tolerance));
    advance();
  }
  flow.interval=grid.affine_depth;
  path.optics=geometry::null_screen(flow,camera.velocity,camera.first,camera.second);
  std::reverse(path.samples.begin(),path.samples.end());
  return path;
}

}  // namespace physis::radiation

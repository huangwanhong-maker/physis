// Piecewise linear maps from one oriented disk to the plane. UV coordinates
// retain input vertex labels. See parameterization.md for guarantees and limits.
#pragma once

#include "surface_geometry.hpp"
#include <calx/linalg/conjugate_gradient.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry {

using UV=computational_geometry::Point2;
enum class HarmonicWeights { uniform, inverse_length, cotangent };

struct FaceDistortion {
  double area_ratio;             // signed UV area / surface area
  double maximum, minimum;       // singular values of the differential
  double dilation;               // maximum / minimum, infinity for collapsed faces
};
struct MapDiagnostics {
  std::vector<FaceDistortion> faces;
  std::size_t flipped=0, collapsed=0;
  double conformal_energy=0, max_dilation=1;
  bool simple_boundary=false;
  bool embedding() const { return simple_boundary && flipped==0 && collapsed==0; }
};

struct SurfaceSample {
  std::size_t face;
  std::array<double,3> barycentric;
  Vec3 position;
};

namespace disk_detail {
using Real=long double;
using UVs=std::vector<UV>;
constexpr Real epsilon=64*std::numeric_limits<double>::epsilon();
inline double finite(Real v) {
  if (!(std::abs(v)<=std::numeric_limits<double>::max()))
    throw std::overflow_error("disk chart: nonfinite result");
  return static_cast<double>(v);
}
inline void check(UV p) {
  if (!(std::isfinite(p[0]) && std::isfinite(p[1]))) throw std::invalid_argument("disk chart: nonfinite UV");
}
inline Real orient(UV a, UV b, UV c) {
  return (Real(b[0])-a[0])*(Real(c[1])-a[1])-(Real(b[1])-a[1])*(Real(c[0])-a[0]);
}
// Treat roundoff-sized orientation tests as contacts.
inline int sign(UV a, UV b, UV c) {
  const Real p=(Real(b[0])-a[0])*(Real(c[1])-a[1]);
  const Real q=(Real(b[1])-a[1])*(Real(c[0])-a[0]);
  if (!(std::abs(p-q)>epsilon*(std::abs(p)+std::abs(q)))) return 0;
  return p>q ? 1 : -1;
}
inline bool crossing(UV a,UV b,UV c,UV d) {
  for (int axis=0; axis<2; ++axis)
    if (std::max(a[axis],b[axis])<std::min(c[axis],d[axis]) ||
        std::max(c[axis],d[axis])<std::min(a[axis],b[axis])) return false;
  return sign(a,b,c)*sign(a,b,d)<=0 && sign(c,d,a)*sign(c,d,b)<=0;
}

inline bool simple(std::span<const UV> ring) {
  const auto n=ring.size();
  for (std::size_t i=0; i<n; ++i) {
    const auto a=ring[i], b=ring[(i+1)%n], c=ring[(i+2)%n];
    if (a==b) return false;
    if (sign(a,b,c)==0 && (Real(b[0])-a[0])*(Real(c[0])-b[0])+
                         (Real(b[1])-a[1])*(Real(c[1])-b[1])<=0) return false;
    for (std::size_t j=i+2; j<n; ++j) {
      if (i==0 && j==n-1) continue;
      if (crossing(a,b,ring[j],ring[(j+1)%n])) return false;
    }
  }
  return true;
}

inline void convex(std::span<const UV> ring) {
  for (auto x : ring) check(x);
  for (std::size_t i=0; i<ring.size(); ++i) {
    const auto j=(i+1)%ring.size();
    for (std::size_t k=0; k<ring.size(); ++k)
      if (k!=i && k!=j && sign(ring[i],ring[j],ring[k])!=1)
        throw std::invalid_argument("disk chart: expected strictly convex counterclockwise boundary");
  }
}

// Use differences so translations in the parameter plane have no effect.
inline MapDiagnostics diagnostics(const SurfaceGeometry& s, std::span<const std::size_t> loop,
                                  std::span<const UV> uv) {
  if (uv.size()!=s.size()) throw std::invalid_argument("disk chart: one UV per vertex required");
  for (auto p : uv) check(p);
  UVs boundary;
  for (auto i : loop) boundary.push_back(uv[i]);
  MapDiagnostics r;
  r.simple_boundary=simple(boundary);
  r.faces.reserve(s.faces().size());
  Real energy=0;
  for (std::size_t f=0; f<s.faces().size(); ++f) {
    const auto [i,j,k]=s.mesh().triangles[f];
    const auto& face=s.faces()[f];
    const auto& g=face.gradient;
    const Real det=orient(uv[i],uv[j],uv[k])/(2*Real(face.area));
    Real a=0,b=0,c=0;
    std::array<Real,3> du{},dv{};
    for (int d=0; d<3; ++d) {
      du[d]=(Real(uv[j][0])-uv[i][0])*g[1][d]+(Real(uv[k][0])-uv[i][0])*g[2][d];
      dv[d]=(Real(uv[j][1])-uv[i][1])*g[1][d]+(Real(uv[k][1])-uv[i][1])*g[2][d];
      a+=du[d]*du[d];
      b+=du[d]*dv[d];
      c+=dv[d]*dv[d];
    }
    for (int d=0; d<3; ++d) {
      const int e=(d+1)%3, h=(d+2)%3;
      const Real cr=du[d]+face.normal[e]*dv[h]-face.normal[h]*dv[e];
      energy+=face.area*cr*cr;
    }
    const Real largest=.5L*(a+c+std::hypot(a-c,2*b));
    const Real high=std::sqrt(largest);
    const Real low=high>0 ? std::abs(det)/high : 0;
    const bool collapsed=!(std::abs(det)>epsilon*largest);
    if (collapsed) ++r.collapsed;
    else if (det<0) ++r.flipped;
    const double dilation=collapsed ? std::numeric_limits<double>::infinity() : finite(high/low);
    r.faces.push_back({finite(det),finite(high),finite(low),dilation});
    r.max_dilation=std::max(r.max_dilation,dilation);
  }
  r.conformal_energy=finite(energy);
  return r;
}

// Assemble K for each of u,v on interleaved unknowns. For LSCM subtract
// twice the signed UV area. Oriented interior edges cancel in this term.
struct Solve {
  std::size_t iterations=0;
  double residual=0;
};
inline Solve minimize(const SurfaceGeometry& s, std::span<const std::size_t> loop, UVs& uv,
                      const std::vector<bool>& fixed, HarmonicWeights weights, bool lscm) {
  const auto n=s.size();
  std::vector<std::size_t> free(n);
  std::size_t count=0;
  for (std::size_t i=0; i<n; ++i) if (!fixed[i]) free[i]=count++;
  if (!count) return {};
  const auto dim=2*count;
  std::vector<std::map<std::size_t,Real>> K(dim);
  std::vector<Real> rhs(dim);
  const auto add=[&](std::size_t i,int a,std::size_t j,int b,Real w) {
    if (fixed[i]) return;
    const auto row=2*free[i]+a;
    if (fixed[j]) rhs[row]-=w*uv[j][b];
    else K[row][2*free[j]+b]+=w;
  };
  for (const auto& edge : s.edges()) {
    const auto [i,j]=edge.ends;
    const Real w=weights==HarmonicWeights::uniform ? 1 :
                 weights==HarmonicWeights::inverse_length ? 1.L/edge.length : Real(edge.weight);
    for (int a=0; a<2; ++a) {
      add(i,a,i,a,w);
      add(j,a,j,a,w);
      add(i,a,j,a,-w);
      add(j,a,i,a,-w);
    }
  }
  if (lscm) for (std::size_t k=0; k<loop.size(); ++k) {
    const auto i=loop[k],j=loop[(k+1)%loop.size()];
    add(i,0,j,1,-.5);
    add(j,1,i,0,-.5);
    add(j,0,i,1,.5);
    add(i,1,j,0,.5);
  }
  // Equilibrate symmetrically, then normalize the right-hand side.
  std::vector<Real> scale(dim);
  Real peak=0;
  for (std::size_t i=0; i<dim; ++i) {
    const auto a=K[i][i];
    if (!(a>0 && std::isfinite(a))) throw std::domain_error("disk chart: invalid stiffness diagonal");
    scale[i]=1/std::sqrt(a);
    peak=std::max(peak,std::abs(rhs[i]*scale[i]));
  }
  if (peak==0) peak=1;
  calx::linalg::Csr<std::size_t> A;
  A.rows=A.cols=dim;
  A.row.push_back(0);
  std::vector<double> b(dim), values;
  for (std::size_t i=0; i<dim; ++i) {
    b[i]=finite(scale[i]*rhs[i]/peak);
    for (auto [j,a] : K[i]) if (a!=0) {
      A.col.push_back(j);
      values.push_back(finite(a*scale[i]*scale[j]));
    }
    A.row.push_back(A.col.size());
  }
  const auto solved=calx::linalg::conjugate_gradient(A,std::span<const double>(values),b,1e-12);
  if (!solved.converged || !std::isfinite(solved.relative_residual))
    throw std::domain_error("disk chart: unresolved normal equations");
  for (std::size_t i=0; i<n; ++i) if (!fixed[i])
    for (int a=0; a<2; ++a) {
      const auto j=2*free[i]+a;
      uv[i][a]=finite(scale[j]*peak*solved.x[j]);
    }
  return {solved.iterations,solved.relative_residual};
}
}  // namespace disk_detail

class DiskChart;
class DiskMap {
  friend class DiskChart;
  std::shared_ptr<const SurfaceGeometry> surface_;
  std::vector<UV> uv_;
  MapDiagnostics diagnostics_;
  disk_detail::Solve solve_;

  DiskMap(std::shared_ptr<const SurfaceGeometry> s, std::span<const std::size_t> loop, std::vector<UV> uv,
          disk_detail::Solve solve) : surface_(std::move(s)),uv_(std::move(uv)),
          diagnostics_(disk_detail::diagnostics(*surface_,loop,uv_)),solve_(solve) {}
 public:
  const SurfaceGeometry& surface() const { return *surface_; }
  const std::vector<UV>& coordinates() const { return uv_; }
  const MapDiagnostics& diagnostics() const { return diagnostics_; }
  std::size_t iterations() const { return solve_.iterations; }
  double relative_residual() const { return solve_.residual; }

  // Inverse point location. The first incident triangle wins on a seam.
  std::optional<SurfaceSample> locate(UV p) const {
    using namespace disk_detail;
    check(p);
    if (!diagnostics_.embedding()) throw std::domain_error("disk chart: UV map failed embedding checks");
    const auto& mesh=surface_->mesh();
    for (std::size_t f=0; f<mesh.triangles.size(); ++f) {
      const auto [i,j,k]=mesh.triangles[f];
      const auto a=uv_[i], b=uv_[j], c=uv_[k];
      const auto area=orient(a,b,c);
      const auto s=orient(b,c,p)/area, t=orient(c,a,p)/area, u=orient(a,b,p)/area;
      if (s < -epsilon || t < -epsilon || u < -epsilon) continue;
      const Real sum=s+t+u;
      SurfaceSample result{f,{finite(s/sum),finite(t/sum),finite(u/sum)},{}};
      for (int d=0; d<3; ++d)
        result.position[d]=finite((s*mesh.points[i][d]+t*mesh.points[j][d]+u*mesh.points[k][d])/sum);
      return result;
    }
    return std::nullopt;
  }

  std::optional<double> sample(UV p, std::span<const double> vertex_values) const {
    if (vertex_values.size()!=surface_->size()) throw std::invalid_argument("disk chart: invalid field size");
    const auto hit=locate(p);
    if (!hit) return std::nullopt;
    const auto& t=surface_->mesh().triangles[hit->face];
    long double value=0;
    for (int a=0; a<3; ++a) value+=static_cast<long double>(hit->barycentric[a])*vertex_values[t[a]];
    return disk_detail::finite(value);
  }
};

class DiskChart {
  std::shared_ptr<const SurfaceGeometry> surface_;
  std::vector<std::size_t> loop_;
 public:
  explicit DiskChart(SurfaceGeometry surface)
      : surface_(std::make_shared<const SurfaceGeometry>(std::move(surface))) {
    const auto& s=*surface_;
    const auto n=s.size();
    if (!n || s.components()!=1 || n+s.faces().size()!=s.edges().size()+1)
      throw std::invalid_argument("disk chart: expected a connected disk");
    // SurfaceGeometry already checks all manifold links and face windings.
    std::set<SurfaceGeometry::EdgeKey> edges;
    for (const auto& e : s.edges()) if (e.boundary) edges.insert(e.ends);
    if (edges.size()<3) throw std::invalid_argument("disk chart: missing boundary");
    std::vector<std::size_t> next(n,n);
    for (const auto& t : s.mesh().triangles)
      for (int k=0; k<3; ++k) {
        const auto a=t[k],b=t[(k+1)%3];
        if (edges.contains({std::min(a,b),std::max(a,b)})) next[a]=b;
      }
    std::size_t i=(*edges.begin())[0];
    do {
      if (i>=n || loop_.size()==edges.size()) throw std::invalid_argument("disk chart: invalid boundary");
      loop_.push_back(i);
      i=next[i];
    } while (i!=loop_.front());
    if (loop_.size()!=edges.size()) throw std::invalid_argument("disk chart: multiple boundary loops");
  }
  const SurfaceGeometry& surface() const { return *surface_; }
  const std::vector<std::size_t>& boundary() const { return loop_; }

  // Unit circle with angles proportional to cumulative boundary length.
  std::vector<UV> circular_boundary() const {
    const auto& p=surface_->mesh().points;
    std::vector<long double> offset;
    long double length=0;
    for (std::size_t j=0; j<loop_.size(); ++j) {
      offset.push_back(length);
      length+=norm(p[loop_[(j+1)%loop_.size()]]-p[loop_[j]]);
    }
    std::vector<UV> ring;
    for (auto s : offset) {
      const auto angle=2*std::numbers::pi_v<long double>*s/length;
      ring.push_back({double(std::cos(angle)),double(std::sin(angle))});
    }
    return ring;
  }

  // Inspect arbitrary external coordinates with the same diagnostics.
  DiskMap analyze(std::vector<UV> uv) const { return DiskMap(surface_,loop_,std::move(uv),{}); }

  DiskMap harmonic(HarmonicWeights weights=HarmonicWeights::uniform) const {
    return harmonic(circular_boundary(),weights);
  }
  DiskMap harmonic(std::span<const UV> ring,HarmonicWeights weights=HarmonicWeights::uniform) const {
    using namespace disk_detail;
    if (weights!=HarmonicWeights::uniform && weights!=HarmonicWeights::inverse_length &&
        weights!=HarmonicWeights::cotangent) throw std::invalid_argument("disk chart: unknown weight scheme");
    if (ring.size()!=loop_.size()) throw std::invalid_argument("disk chart: expected one target per boundary vertex");
    convex(ring);
    // Center and scale first, then restore the prescribed UV values exactly.
    Real scale=0;
    for (auto x : ring)
      for (int j=0; j<2; ++j) scale=std::max(scale,std::abs(Real(x[j])-ring[0][j]));
    if (!(scale>0 && std::isfinite(scale))) throw std::domain_error("disk chart: unresolved target extent");
    UVs uv(surface_->size());
    std::vector<bool> fixed(uv.size());
    for (std::size_t i=0; i<loop_.size(); ++i) {
      fixed[loop_[i]]=true;
      for (int j=0; j<2; ++j) uv[loop_[i]][j]=finite((Real(ring[i][j])-ring[0][j])/scale);
    }
    const auto status=minimize(*surface_,loop_,uv,fixed,weights,false);
    for (std::size_t i=0; i<uv.size(); ++i) if (!fixed[i])
      for (int j=0; j<2; ++j) uv[i][j]=finite(ring[0][j]+scale*uv[i][j]);
    for (std::size_t i=0; i<loop_.size(); ++i) uv[loop_[i]]=ring[i];
    return DiskMap(surface_,loop_,std::move(uv),status);
  }

  // Two fixed boundary vertices remove the similarity ambiguity.
  DiskMap lscm(std::size_t a, std::size_t b, UV p={0.,0.}, UV q={1.,0.}) const {
    using namespace disk_detail;
    check(p);
    check(q);
    if (a==b || a>=surface_->size() || b>=surface_->size() || p==q ||
        !surface_->boundary()[a] || !surface_->boundary()[b])
      throw std::invalid_argument("disk chart: expected distinct boundary pins and targets");
    UVs uv(surface_->size());
    std::vector<bool> fixed(uv.size());
    fixed[a]=fixed[b]=true;
    uv[b]={1.,0.};
    const auto status=minimize(*surface_,loop_,uv,fixed,HarmonicWeights::cotangent,true);
    const Real dx=Real(q[0])-p[0], dy=Real(q[1])-p[1];
    for (auto& x : uv) x={finite(p[0]+dx*x[0]-dy*x[1]),finite(p[1]+dy*x[0]+dx*x[1])};
    uv[a]=p;
    uv[b]=q;
    return DiskMap(surface_,loop_,std::move(uv),status);
  }
};

}  // namespace physis::geometry

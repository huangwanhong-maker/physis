// Prescribe integrated curvature in a fixed Euclidean triangulation.
// Two metrics share the same Newton solver and disk development. See
// uniformization.md for feasibility, the scale gauge and verification.
#pragma once

#include "parameterization.hpp"
#include <calx/linalg/conjugate_gradient.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry {

struct IntrinsicMetric {
  std::vector<double> log_scale,curvature,radii;  // radii only for tangency
  std::vector<double> length,weight;              // SurfaceGeometry edge order
  std::vector<std::array<double,3>> angles;        // face order, then vertex slot
  double minimum_angle=std::numbers::pi;
};

struct UniformizationOptions {
  double tolerance=1e-10;   // maximum prescribed curvature error, radians
  std::size_t max_iterations=40;
  std::size_t max_backtracks=24;
  std::size_t cg_iterations=0;  // zero uses the Calx default
};

enum class UniformizationStatus {
  converged, iteration_limit, linear_failure, no_descent
};

struct UniformizationResult {
  IntrinsicMetric metric;
  UniformizationStatus status=UniformizationStatus::iteration_limit;
  std::size_t iterations=0,backtracks=0,cg_iterations=0;
  double residual=0;
  bool converged() const { return status==UniformizationStatus::converged; }
};

struct DiskDevelopment {
  DiskMap map;
  double maximum_relative_edge_error;
  // Max positive fraction of the sum of two radii by which their
  // centers are too close. All vertex pairs are tested.
  std::optional<double> maximum_relative_circle_overlap;
};

class ConformalSurface {
  using Real=long double;
  using Face=std::array<std::size_t,3>;
  static constexpr Real pi=std::numbers::pi_v<Real>;
  SurfaceGeometry surface_;
  std::vector<double> radii_;
  std::vector<Face> opposite_,neighbor_;
  std::vector<std::vector<std::pair<std::size_t,std::size_t>>> rows_;  // adjacent vertex, edge
  std::vector<std::size_t> degree_;  // incident faces per vertex

  static double finite(Real x) {
    if (!(std::abs(x)<=std::numeric_limits<double>::max()))
      throw std::domain_error("uniformization: unrepresentable component");
    return static_cast<double>(x);
  }
  static double positive(Real x) {
    const auto a=finite(x);
    if (!(a>0 && std::isnormal(a)))
      throw std::domain_error("uniformization: invalid or unresolved length");
    return a;
  }
  static double scaled(double length, Real change) {
    // A large exponent can be offset by a correspondingly short edge.
    if (std::abs(change)>700) return positive(std::exp(std::log(Real(length))+change));
    return positive(length*std::exp(change));
  }
  void field(std::span<const double> v) const {
    if (v.size()!=surface_.size()) throw std::invalid_argument("uniformization: one value per vertex required");
    for (double x : v) if (!std::isfinite(x)) throw std::domain_error("uniformization: nonfinite field");
  }
  Real turn(std::size_t i) const { return surface_.boundary()[i] ? pi : 2*pi; }

  // Dirichlet increments vanish. Keep an identity row on every fixed
  // vertex and remove the corresponding off-diagonal column entries.
  calx::linalg::ConjugateGradientResult step(const IntrinsicMetric& g,
        std::span<const double> target, const std::vector<bool>& fixed, std::size_t budget) const {
    const auto n=surface_.size();
    calx::linalg::Csr<std::size_t> a;
    a.rows=a.cols=n;
    a.row.push_back(0);
    std::vector<double> values,rhs(n);
    for (std::size_t i=0; i<n; ++i) {
      Real diagonal=1;
      if (!fixed[i]) {
        diagonal=0;
        rhs[i]=target[i]-g.curvature[i];
        for (const auto& [j,e] : rows_[i]) {
          const auto w=g.weight[e];
          diagonal+=w;
          if (!fixed[j] && w!=0) {
            a.col.push_back(j);
            values.push_back(-w);
          }
        }
      }
      if (!(diagonal>0)) return {};
      a.col.push_back(i);
      values.push_back(finite(diagonal));
      a.row.push_back(a.col.size());
    }
    return calx::linalg::conjugate_gradient(a,std::span<const double>(values),rhs,1e-12,budget);
  }

 public:
  // Default family: scale the embedded metric by exp((u_i+u_j)/2).
  explicit ConformalSurface(SurfaceGeometry surface) : surface_(std::move(surface)) {
    if (surface_.components()!=1) throw std::invalid_argument("uniformization: expected a connected surface");
    const auto& faces=surface_.mesh().triangles;
    const auto nf=faces.size();
    const auto& edges=surface_.edges();
    std::map<SurfaceGeometry::EdgeKey,std::size_t> index;
    rows_.resize(surface_.size());
    degree_.resize(surface_.size());
    for (std::size_t e=0; e<edges.size(); ++e) {
      const auto [i,j]=edges[e].ends;
      index.emplace(edges[e].ends,e);
      rows_[i].emplace_back(j,e);
      rows_[j].emplace_back(i,e);
    }
    opposite_.resize(nf);
    neighbor_.resize(nf,{nf,nf,nf});
    std::vector<std::pair<std::size_t,std::size_t>> incidence(edges.size(),{nf,0});
    for (std::size_t f=0; f<nf; ++f)
      for (std::size_t a=0; a<3; ++a) {
        ++degree_[faces[f][a]];
        const auto i=faces[f][(a+1)%3],j=faces[f][(a+2)%3];
        const auto e=index.at({std::min(i,j),std::max(i,j)});
        opposite_[f][a]=e;
        const auto [other,b]=incidence[e];
        if (other==nf) incidence[e]={f,a};
        else {
          neighbor_[f][a]=other;
          neighbor_[other][b]=f;
        }
      }
  }

  // The supplied radii define a new intrinsic tangency metric on the same
  // combinatorics. The embedded edge lengths do not enter this family.
  static ConformalSurface tangent_circles(SurfaceGeometry surface,std::vector<double> radii) {
    ConformalSurface s(std::move(surface));
    s.field(radii);
    for (auto r : radii) positive(r);
    s.radii_=std::move(radii);
    return s;
  }

  const SurfaceGeometry& surface() const { return surface_; }
  bool uses_circles() const { return !radii_.empty(); }

  IntrinsicMetric metric(std::span<const double> u) const {
    field(u);
    const auto& edges=surface_.edges();
    const auto& faces=surface_.mesh().triangles;
    IntrinsicMetric g;
    g.log_scale.assign(u.begin(),u.end());
    g.curvature.resize(u.size());
    g.angles.resize(faces.size());
    g.weight.resize(edges.size());
    g.length.resize(edges.size());
    if (uses_circles()) {
      g.radii.resize(u.size());
      for (std::size_t i=0; i<u.size(); ++i)
        g.radii[i]=scaled(radii_[i],u[i]);
    }
    for (std::size_t e=0; e<edges.size(); ++e) {
      const auto [i,j]=edges[e].ends;
      g.length[e]=uses_circles() ? positive(Real(g.radii[i])+g.radii[j])
        : scaled(edges[e].length,(Real(u[i])+u[j])/2);
    }
    std::vector<Real> sum(u.size());
    for (std::size_t f=0; f<faces.size(); ++f) {
      // Lengths opposite the three corners in cyclic order, normalized
      // before evaluating Heron's formula and the law of cosines.
      const auto& edge=opposite_[f];
      std::array<Real,3> l{g.length[edge[0]],g.length[edge[1]],g.length[edge[2]]};
      auto sorted=l;
      std::sort(sorted.begin(),sorted.end());
      const auto [small,middle,largest]=sorted;
      // Check the actual lengths before division and preserve the
      // smallest factor of Heron's formula in a nearly flat triangle.
      const Real slack=small-(largest-middle);
      if (!(slack>0)) throw std::domain_error("uniformization: strict triangle inequality required");
      const Real delta=(largest-middle)/largest,ratio=small/largest;
      for (auto& a : l) a/=largest;
      const Real p=l[0]+l[1]+l[2];
      const Real area4=std::sqrt(p*(slack/largest)*(ratio+delta)*(1+(middle-small)/largest));
      if (!(area4>2e-12))
        throw std::domain_error("uniformization: degenerate intrinsic triangle");
      for (std::size_t a=0; a<3; ++a) {
        const Real x=l[a],b=l[(a+1)%3],c=l[(a+2)%3];
        const Real hi=std::max(b,c),lo=std::min(b,c);
        const Real cosine=(hi-x)*(hi+x)+lo*lo;
        const Real angle=std::atan2(area4,cosine);
        sum[faces[f][a]]+=angle;
        g.angles[f][a]=finite(angle);
        g.minimum_angle=std::min(g.minimum_angle,g.angles[f][a]);
        // Circles contribute inradius/edge, scaling contributes cot/2.
        const Real w=uses_circles() ? area4/(2*p*x) : cosine/(2*area4);
        g.weight[edge[a]]+=finite(w);
      }
    }
    for (std::size_t i=0; i<u.size(); ++i) g.curvature[i]=finite(turn(i)-sum[i]);
    return g;
  }

  std::vector<double> curvature_variation(std::span<const double> u,std::span<const double> du) const {
    field(du);
    const auto g=metric(u);
    std::vector<Real> sum(u.size());
    for (std::size_t e=0; e<g.weight.size(); ++e) {
      const auto [i,j]=surface_.edges()[e].ends;
      const Real v=g.weight[e]*(Real(du[i])-du[j]);
      sum[i]+=v;
      sum[j]-=v;
    }
    std::vector<double> r(u.size());
    for (std::size_t i=0; i<u.size(); ++i) r[i]=finite(sum[i]);
    return r;
  }

  // At fixed vertices preserve the given initial values of u and leave
  // curvature free. Without pins, enforce every target and hold u_0 fixed
  // as a scale gauge. Its curvature still enters the stopping test.
  UniformizationResult prescribe(std::span<const double> target,
       std::span<const std::size_t> pins={}, std::span<const double> initial={},
       const UniformizationOptions& options={}) const {
    const auto n=surface_.size();
    field(target);
    if (!(options.tolerance>0 && std::isfinite(options.tolerance)))
      throw std::invalid_argument("uniformization: expected a finite positive tolerance");
    std::vector<bool> fixed(n);
    for (auto i : pins) {
      if (i>=n || fixed[i]) throw std::invalid_argument("uniformization: invalid or repeated pin");
      fixed[i]=true;
    }
    Real sum=0;
    for (std::size_t i=0; i<n; ++i) if (!fixed[i]) {
      const auto low=static_cast<double>((Real(surface_.boundary()[i] ? 1 : 2)-degree_[i])*pi);
      if (!(target[i]<static_cast<double>(turn(i)) && target[i]>low))
        throw std::invalid_argument("uniformization: impossible angle sum at a vertex");
      sum+=target[i];
    }
    if (pins.empty()) {
      const Real chi=Real(n)+surface_.faces().size()-surface_.edges().size();
      if (std::abs(sum-2*pi*chi)>128*std::numeric_limits<double>::epsilon()*pi*n)
        throw std::invalid_argument("uniformization: targets violate Gauss-Bonnet");
      fixed[0]=true;
    }
    auto residual=[&](const IntrinsicMetric& g) {
      double peak=0,l2=0;
      for (std::size_t i=0; i<n; ++i) if (!fixed[i] || pins.empty()) {
        const double d=target[i]-g.curvature[i];
        l2=std::hypot(l2,d);
        peak=std::max(peak,std::abs(d));
      }
      return std::pair{peak,l2};
    };
    UniformizationResult r;
    if (initial.empty()) r.metric=metric(std::vector<double>(n));
    else r.metric=metric(initial);
    for (;;) {
      const auto [peak,l2]=residual(r.metric);
      r.residual=peak;
      if (peak<=options.tolerance) {
        r.status=UniformizationStatus::converged;
        return r;
      }
      if (r.iterations==options.max_iterations) return r;
      const auto d=step(r.metric,target,fixed,options.cg_iterations);
      r.cg_iterations+=d.iterations;
      if (!d.converged || !std::isfinite(d.relative_residual)) {
        r.status=UniformizationStatus::linear_failure;
        return r;
      }
      double alpha=1;
      for (std::size_t trial=0;; ++trial) {
        auto u=r.metric.log_scale;
        for (std::size_t i=0; i<n; ++i) if (!fixed[i]) u[i]+=alpha*d.x[i];
        try {
          auto candidate=metric(u);
          if (residual(candidate).second<(1.-1e-4*alpha)*l2) {
            r.metric=std::move(candidate);
            ++r.iterations;
            break;
          }
        } catch (const std::domain_error&) {
          // Shorten a step which crosses the boundary of valid metrics.
        }
        if (trial==options.max_backtracks || alpha<=std::numeric_limits<double>::epsilon()) {
          r.status=UniformizationStatus::no_descent;
          return r;
        }
        alpha*=.5;
        ++r.backtracks;
      }
    }
  }

  // Prescribe zero interior defects with all boundary log scales fixed.
  UniformizationResult flatten(std::span<const double> initial={},
                               const UniformizationOptions& options={}) const {
    std::vector<std::size_t> pins;
    for (std::size_t i=0; i<surface_.size(); ++i) if (surface_.boundary()[i]) pins.push_back(i);
    if (pins.empty()) throw std::invalid_argument("uniformization: flatten requires a boundary");
    return prescribe(std::vector<double>(surface_.size()),pins,initial,options);
  }

  // Unfold a flat disk across a dual spanning tree. Test every final
  // edge, including the ones outside the tree, for metric closure.
  DiskDevelopment develop(std::span<const double> u,double tolerance=1e-8) const {
    if (!(tolerance>0 && tolerance<1.)) throw std::invalid_argument("uniformization: invalid closure tolerance");
    const DiskChart disk(surface_);
    const auto g=metric(u);
    const auto n=surface_.size();
    for (std::size_t i=0; i<n; ++i)
      if (!surface_.boundary()[i] && std::abs(g.curvature[i])>tolerance)
        throw std::domain_error("uniformization: disk has interior cone curvature");
    const auto& faces=surface_.mesh().triangles;
    std::vector<UV> uv(n);
    std::vector<bool> known(n),visited(faces.size());
    const auto& seed=faces[0];
    uv[seed[1]][0]=g.length[opposite_[0][2]];
    known[seed[0]]=known[seed[1]]=true;
    std::vector<std::size_t> queue{0};
    visited[0]=true;
    for (std::size_t h=0; h<queue.size(); ++h) {
      const auto f=queue[h];
      const auto& face=faces[f];
      for (std::size_t a=0; a<3; ++a) {
        const auto i=face[a],j=face[(a+1)%3],k=face[(a+2)%3];
        if (!known[k] && known[i] && known[j]) {
          const Real dx=Real(uv[j][0])-uv[i][0],dy=Real(uv[j][1])-uv[i][1];
          const Real base=std::hypot(dx,dy);
          if (!(base>0)) throw std::domain_error("uniformization: collapsed development edge");
          const Real ratio=Real(g.length[opposite_[f][(a+1)%3]])/base;
          const Real angle=g.angles[f][a];
          const Real c=ratio*std::cos(angle),s=ratio*std::sin(angle);
          uv[k]={finite(uv[i][0]+c*dx-s*dy),finite(uv[i][1]+s*dx+c*dy)};
          known[k]=true;
        }
      }
      for (auto next : neighbor_[f]) if (next<faces.size() && !visited[next]) {
        visited[next]=true;
        queue.push_back(next);
      }
    }
    if (queue.size()!=faces.size() || !std::all_of(known.begin(),known.end(),[](bool b){return b;}))
      throw std::domain_error("uniformization: incomplete development");
    auto distance=[&](std::size_t i,std::size_t j) {
      return std::hypot(Real(uv[i][0])-uv[j][0],Real(uv[i][1])-uv[j][1]);
    };
    double error=0;
    for (std::size_t e=0; e<g.length.size(); ++e) {
      const auto [i,j]=surface_.edges()[e].ends;
      error=std::max(error,finite(std::abs(distance(i,j)/g.length[e]-1)));
    }
    if (error>tolerance) throw std::domain_error("uniformization: metric failed to close");
    std::optional<double> overlap;
    if (uses_circles()) {
      overlap=0.;
      for (std::size_t i=0; i<n; ++i)
        for (std::size_t j=0; j<i; ++j)
          *overlap=std::max(*overlap,finite(1-distance(i,j)/(Real(g.radii[i])+g.radii[j])));
    }
    return {disk.analyze(std::move(uv)),error,overlap};
  }
};

}  // namespace physis::geometry

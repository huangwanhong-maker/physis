// Heat geodesics and least-squares integration on oriented triangle meshes.
#pragma once

#include <calx/linalg/cholesky.hpp>
#include "surface_geometry.hpp"

namespace physis::geometry {

struct HeatDistance {
  std::vector<double> distance;  // +infinity on components without a source
  std::vector<double> heat;      // backward Euler solution for unit impulses
  std::vector<Vec3> direction;   // normalized negative heat gradient per face
  std::size_t unresolved_faces=0;
};

struct GradientProjection {
  std::vector<double> potential;
  std::vector<Vec3> gradient, residual;
};

class HeatMethod {
  using Band=calx::linalg::SymmetricBand;
  using Factor=calx::linalg::BandCholesky;
  using Vector=std::vector<double>;
  SurfaceGeometry s_;
  std::vector<std::size_t> index_, anchors_;
  Vector time_;
  Factor diffusion_, poisson_;
  std::size_t bandwidth_=0;

  // Reverse Cuthill-McKee ordering. Permutations never change the public
  // labels of the supplied vertices, even for disconnected components.
  void order() {
    const auto n=s_.size();
    std::vector<std::vector<std::size_t>> neighbors(n);
    for (const auto& edge : s_.edges()) {
      const auto [i,j]=edge.ends;
      neighbors[i].push_back(j);
      neighbors[j].push_back(i);
    }
    std::vector<std::size_t> seeds(n);
    for (std::size_t i=0; i<n; ++i) seeds[i]=i;
    const auto less=[&](auto i, auto j) {
      if (neighbors[i].size()!=neighbors[j].size()) return neighbors[i].size()<neighbors[j].size();
      return i<j;
    };
    std::sort(seeds.begin(),seeds.end(),less);
    std::vector<std::size_t> queue;
    index_.assign(n,n);
    for (auto i : seeds) if (index_[i]==n) {
      anchors_.push_back(i);
      const auto start=queue.size();
      index_[i]=n-1-queue.size();
      queue.push_back(i);
      for (std::size_t k=start; k<queue.size(); ++k) {
        auto& row=neighbors[queue[k]];
        std::sort(row.begin(),row.end(),less);
        for (auto j : row) if (index_[j]==n) {
          index_[j]=n-1-queue.size();
          queue.push_back(j);
        }
      }
    }
    for (const auto& e : s_.edges()) {
      const auto i=index_[e.ends[0]], j=index_[e.ends[1]];
      bandwidth_=std::max(bandwidth_,i>j ? i-j : j-i);
    }
  }

  // M+tK or the free block of K with the prescribed zero vertices.
  Factor factor(bool heat, const std::vector<bool>& pinned) const {
    const auto n=s_.size();
    Band A(n,bandwidth_);
    for (std::size_t i=0; i<n; ++i)
      A(index_[i],index_[i])=heat ? s_.mass()[i] : double(pinned[i]);
    for (const auto& e : s_.edges()) {
      const auto [a,b]=e.ends;
      const auto i=index_[a], j=index_[b];
      const double w=heat ? time_[s_.component()[a]]*e.weight : e.weight;
      if (!pinned[a]) A(i,i)+=w;
      if (!pinned[b]) A(j,j)+=w;
      if (!pinned[a] && !pinned[b]) A(std::max(i,j),std::min(i,j))-=w;
    }
    auto f=calx::linalg::band_cholesky(A);
    if (!f.positive_definite) throw std::domain_error("heat method: unresolved positive-definite system");
    for (double v : f.l.a) if (!std::isfinite(v)) throw std::overflow_error("heat method: factor overflow");
    return f;
  }

  Vector solve(const Factor& f, const Vector& rhs) const {
    Vector b(rhs.size());
    for (std::size_t i=0; i<b.size(); ++i) b[index_[i]]=rhs[i];
    const auto q=calx::linalg::band_cholesky_solve(f,b);
    for (std::size_t i=0; i<b.size(); ++i) {
      b[i]=q[index_[i]];
      if (!std::isfinite(b[i])) throw std::overflow_error("heat method: solution overflow");
    }
    return b;
  }

  Vector integrate(std::span<const Vec3> field) const {
    auto rhs=s_.gradient_adjoint(field);
    for (auto i : anchors_) rhs[i]=0;
    return solve(poisson_,rhs);
  }

 public:
  explicit HeatMethod(SurfaceGeometry surface, double time_scale=1.,
                      std::size_t max_band_entries=8'000'000) : s_(std::move(surface)) {
    if (!(time_scale>0 && std::isfinite(time_scale))) throw std::invalid_argument("heat method: invalid scale");
    if (!s_.size()) throw std::invalid_argument("heat method: empty surface");
    order();
    if (bandwidth_+1>max_band_entries/s_.size()) throw std::length_error("heat method: band storage limit");
    time_.resize(s_.components());
    std::vector<std::size_t> count(s_.components());
    for (const auto& e : s_.edges()) {
      const auto c=s_.component()[e.ends[0]];
      time_[c]+=e.length;
      ++count[c];
    }
    for (std::size_t i=0; i<time_.size(); ++i) {
      const double h=time_[i]/count[i];
      time_[i]=time_scale*h*h;
      if (!std::isnormal(time_[i])) throw std::domain_error("heat method: unresolved diffusion time");
    }
    std::vector<bool> pinned(s_.size());
    diffusion_=factor(true,pinned);
    for (auto i : anchors_) pinned[i]=true;
    poisson_=factor(false,pinned);
  }

  const SurfaceGeometry& surface() const { return s_; }
  std::size_t bandwidth() const { return bandwidth_; }
  const Vector& times() const { return time_; }

  // Minimize ∑ A_f |∇u-X|². The residual is orthogonal to all gradients.
  // With boundary, weak divergence includes the boundary flux condition.
  GradientProjection project_gradient(std::span<const Vec3> field) const {
    GradientProjection r;
    r.potential=integrate(field);
    r.gradient=s_.gradient(r.potential);
    for (std::size_t i=0; i<field.size(); ++i) r.residual.push_back(field[i]-r.gradient[i]);
    return r;
  }

  HeatDistance distances(std::span<const std::size_t> sources) const {
    if (sources.empty()) throw std::invalid_argument("heat method: empty source set");
    const auto n=s_.size();
    std::vector<std::size_t> source(s_.components(),n);
    bool multiple=false;
    Vector delta(n);
    for (auto i : sources) {
      if (i>=n || delta[i]!=0.) throw std::invalid_argument("heat method: invalid or repeated source");
      delta[i]=1;
      auto& seed=source[s_.component()[i]];
      if (seed!=n) multiple=true;
      seed=i;
    }
    HeatDistance r;
    r.heat=solve(diffusion_,delta);
    for (std::size_t i=0; i<n; ++i)
      if (source[s_.component()[i]]!=n && !(r.heat[i]>0.))
        throw std::domain_error("heat method: nonpositive heat, check triangulation, scale or underflow");
    r.direction=s_.gradient(r.heat);
    std::vector<bool> resolved(s_.components());
    for (std::size_t a=0; a<r.direction.size(); ++a) {
      const auto [i,j,k]=s_.mesh().triangles[a];
      const auto c=s_.component()[i];
      if (source[c]==n) continue;
      auto& v=r.direction[a];
      const double length=norm(v);
      const auto [lo,hi]=std::minmax({r.heat[i],r.heat[j],r.heat[k]});
      if (length==0 || hi-lo<=32*std::numeric_limits<double>::epsilon()*hi) {
        // Do not normalize roundoff on a locally constant heat field.
        v={};
        ++r.unresolved_faces;
        continue;
      }
      if (!std::isfinite(length)) throw std::overflow_error("heat method: gradient norm overflow");
      for (auto& x : v) x=-x/length;
      resolved[c]=true;
    }
    for (std::size_t i=0; i<n; ++i) {
      const auto c=s_.component()[i];
      if (source[c]!=n && !resolved[c] && !delta[i])
        throw std::domain_error("heat method: constant heat, decrease the diffusion time");
    }
    if (multiple) {
      // All source vertices are Dirichlet constraints in the distance
      // problem. Unseeded components still need one gauge constraint.
      std::vector<bool> pinned(n);
      for (auto i : sources) pinned[i]=true;
      for (auto i : anchors_) if (source[s_.component()[i]]==n) pinned[i]=true;
      auto rhs=s_.gradient_adjoint(r.direction);
      for (std::size_t i=0; i<n; ++i) if (pinned[i]) rhs[i]=0;
      r.distance=solve(factor(false,pinned),rhs);
    } else {
      r.distance=integrate(r.direction);
      Vector offset(source.size());
      for (std::size_t c=0; c<source.size(); ++c) if (source[c]!=n) offset[c]=r.distance[source[c]];
      for (std::size_t i=0; i<n; ++i) r.distance[i]-=offset[s_.component()[i]];
    }
    for (std::size_t i=0; i<n; ++i) {
      if (source[s_.component()[i]]==n) r.distance[i]=std::numeric_limits<double>::infinity();
      else if (!std::isfinite(r.distance[i])) throw std::overflow_error("heat method: distance overflow");
    }
    return r;
  }
  HeatDistance distances(std::size_t source) const {
    return distances(std::array{source});
  }
};

}  // namespace physis::geometry

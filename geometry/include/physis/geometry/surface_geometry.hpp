// Piecewise linear differential operators on oriented triangular surfaces.
// Geometry in a common Cartesian frame. Integrated angle defects include
// boundary turning. See surface_geometry.md for formulas and limitations.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <physis/computational_geometry/surfaces.hpp>
#include "rotation.hpp"

namespace physis::geometry {

class SurfaceGeometry {
 public:
  using Mesh = computational_geometry::TriangleSurface;
  using Triangle = computational_geometry::Triangle;
  using EdgeKey = std::array<std::size_t,2>;

  struct Face {
    double area;
    Vec3 normal;
    std::array<Vec3,3> gradient;  // barycentric basis gradients in triangle order
  };
  struct Edge {
    EdgeKey ends;
    double length, weight;        // half sum of opposite cotangents
    bool boundary;
  };

 private:
  Mesh mesh_;
  std::vector<Face> faces_;
  std::vector<Edge> edges_;
  std::vector<double> mass_, defect_;
  std::vector<bool> boundary_;
  std::vector<std::size_t> component_;
  std::size_t components_=0;

  static void check(const Vec3& x) {
    for (double a : x) if (!std::isfinite(a))
      throw std::domain_error("surface: nonfinite position or vector");
  }
  void validate(std::span<const double> f) const {
    if (f.size()!=size()) throw std::invalid_argument("surface: one value per vertex required");
    for (double x : f) if (!std::isfinite(x)) throw std::domain_error("surface: nonfinite field");
  }

 public:
  explicit SurfaceGeometry(Mesh mesh) : mesh_(std::move(mesh)) {
    const auto n=size();
    if (!n || mesh_.triangles.empty()) throw std::invalid_argument("surface: empty mesh");
    for (const auto& p : mesh_.points) check(p);
    mass_.resize(n);
    defect_.resize(n);
    boundary_.resize(n);
    faces_.reserve(mesh_.triangles.size());

    // An oriented triangle (i,j,k) induces j -> k in the link of i.
    // Each link must be a single directed cycle or a single directed path.
    std::vector<std::map<std::size_t,std::size_t>> links(n);
    std::map<EdgeKey,Edge> edges;
    std::set<Triangle> distinct;
    for (const auto& t : mesh_.triangles) {
      auto sorted=t;
      std::sort(sorted.begin(),sorted.end());
      if (sorted[2]>=n || sorted[0]==sorted[1] || sorted[1]==sorted[2] || !distinct.insert(sorted).second)
        throw std::invalid_argument("surface: invalid or duplicate triangle");
      const auto& p=mesh_.points;
      const auto u=p[t[1]]-p[t[0]], v=p[t[2]]-p[t[0]];
      const double h=std::max({norm(u),norm(v),norm(p[t[2]]-p[t[1]])});
      if (!(h>0 && std::isfinite(h))) throw std::domain_error("surface: invalid edge length");
      const auto normal=cross((1/h)*u,(1/h)*v);
      const double sine=norm(normal);
      const double area=.5*sine*h*h;
      if (!(sine>1e-12 && std::isnormal(area/3)))
        throw std::domain_error("surface: degenerate triangle or unrepresentable area");
      Face face{area,(1/sine)*normal,{}};
      for (std::size_t a=0; a<3; ++a) {
        const auto i=t[a], j=t[(a+1)%3], k=t[(a+2)%3];
        if (!links[i].emplace(j,k).second)
          throw std::invalid_argument("surface: inconsistent orientation or nonmanifold edge");
        const double cosine=dot((1/h)*(p[j]-p[i]),(1/h)*(p[k]-p[i]));
        mass_[i]+=area/3;
        defect_[i]-=std::atan2(sine,cosine);
        face.gradient[a]=(.5/area)*cross(face.normal,p[k]-p[j]);
        check(face.gradient[a]);
        const EdgeKey key{std::min(j,k),std::max(j,k)};
        auto [it,fresh]=edges.try_emplace(key,Edge{key,norm(p[k]-p[j]),0.,true});
        it->second.weight+=.5*cosine/sine;
        it->second.boundary=fresh;
      }
      faces_.push_back(face);
    }

    std::vector<std::size_t> boundary_degree(n);
    edges_.reserve(edges.size());
    for (const auto& [key,e] : edges) {
      edges_.push_back(e);
      if (e.boundary) for (auto i : key) ++boundary_degree[i];
    }
    component_.assign(n,n);
    std::vector<std::vector<std::size_t>> adjacent(n);
    for (auto& e : edges_) {
      const auto [i,j]=e.ends;
      adjacent[i].push_back(j);
      adjacent[j].push_back(i);
    }
    for (std::size_t i=0; i<n; ++i) {
      if (links[i].empty() || (boundary_degree[i]!=0 && boundary_degree[i]!=2))
        throw std::invalid_argument("surface: isolated vertex or branched boundary");
      if (!std::isfinite(mass_[i])) throw std::domain_error("surface: overflowing vertex area");
      boundary_[i]=boundary_degree[i]!=0;
      defect_[i]+=(boundary_[i] ? 1 : 2)*std::numbers::pi;
      std::size_t start=links[i].begin()->first;
      if (boundary_[i]) {
        // A missing reversed half-edge picks out the start of the path.
        for (auto j : adjacent[i]) if (!links[j].contains(i)) start=j;
      }
      std::size_t current=start, count=0;
      do {
        const auto it=links[i].find(current);
        if (it==links[i].end()) break;
        current=it->second;
        ++count;
      } while (current!=start && count<=links[i].size());
      if (count!=links[i].size() || (current==start)==boundary_[i])
        throw std::invalid_argument("surface: vertex link is not a single fan");
      if (component_[i]==n) {
        std::vector<std::size_t> queue{i};
        component_[i]=components_;
        for (std::size_t a=0; a<queue.size(); ++a)
          for (auto j : adjacent[queue[a]]) if (component_[j]==n) {
            component_[j]=components_;
            queue.push_back(j);
          }
        ++components_;
      }
    }
  }

  std::size_t size() const { return mesh_.points.size(); }
  const Mesh& mesh() const { return mesh_; }
  const std::vector<Face>& faces() const { return faces_; }
  const std::vector<Edge>& edges() const { return edges_; }
  const std::vector<double>& mass() const { return mass_; }
  const std::vector<double>& angle_defect() const { return defect_; }
  const std::vector<bool>& boundary() const { return boundary_; }
  const std::vector<std::size_t>& component() const { return component_; }
  std::size_t components() const { return components_; }

  std::vector<Vec3> gradient(std::span<const double> f) const {
    validate(f);
    std::vector<Vec3> result(faces_.size());
    for (std::size_t a=0; a<faces_.size(); ++a) {
      const auto& t=mesh_.triangles[a];
      const auto& g=faces_[a].gradient;
      result[a]=(f[t[1]]-f[t[0]])*g[1]+(f[t[2]]-f[t[0]])*g[2];
      check(result[a]);
    }
    return result;
  }

  // G^T A X in vertex coordinates, with A diagonal in face area.
  std::vector<double> gradient_adjoint(std::span<const Vec3> x) const {
    if (x.size()!=faces_.size()) throw std::invalid_argument("surface: one vector per face required");
    std::vector<double> r(size());
    for (std::size_t a=0; a<x.size(); ++a) {
      check(x[a]);
      for (std::size_t k=0; k<3; ++k) {
        auto& v=r[mesh_.triangles[a][k]];
        v+=faces_[a].area*dot(faces_[a].gradient[k],x[a]);
        if (!std::isfinite(v)) throw std::overflow_error("surface: adjoint overflow");
      }
    }
    return r;
  }

  // Weak divergence -M^{-1} G^T A. Includes the boundary flux term.
  std::vector<double> divergence(std::span<const Vec3> x) const {
    auto r=gradient_adjoint(x);
    for (std::size_t i=0; i<size(); ++i) {
      r[i]/=-mass_[i];
      if (!std::isfinite(r[i])) throw std::overflow_error("surface: divergence overflow");
    }
    return r;
  }

  // Nonpositive Laplacian. On a closed mesh or away from a boundary,
  // the weak cotangent formula for mean curvature normal is -Δx/2.
  std::vector<double> laplacian(std::span<const double> f) const {
    validate(f);
    std::vector<double> r(size());
    for (const auto& e : edges_) {
      const auto [i,j]=e.ends;
      const auto a=e.weight*(f[j]-f[i]);
      r[i]+=a;
      r[j]-=a;
    }
    for (std::size_t i=0; i<size(); ++i) {
      r[i]/=mass_[i];
      if (!std::isfinite(r[i])) throw std::overflow_error("surface: Laplacian overflow");
    }
    return r;
  }

  std::vector<Vec3> mean_curvature_normal() const {
    std::vector<Vec3> r(size());
    for (const auto& e : edges_) {
      const auto [i,j]=e.ends;
      const auto a=e.weight*(mesh_.points[i]-mesh_.points[j]);
      r[i]=r[i]+a;
      r[j]=r[j]-a;
    }
    for (std::size_t i=0; i<size(); ++i) {
      r[i]=(.5/mass_[i])*r[i];
      check(r[i]);
    }
    return r;
  }
};

}  // namespace physis::geometry

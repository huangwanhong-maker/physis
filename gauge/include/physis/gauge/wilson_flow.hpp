// SU(2) Wilson gradient flow, clover curvature and topological observables.
// Euclidean lattice units. See wilson_flow.md for conventions and limits.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <physis/gauge/field.hpp>

namespace physis::gauge {
namespace flow_detail {
using symmetry::SU2;
using symmetry::Vector3;
using Field = GaugeField<SU2Group>;

inline void validate(const Field& field) {
  if (field.links().size() != field.complex().edges.size())
    throw std::invalid_argument("Wilson flow: wrong number of links");
  for (const auto& u : field.links())
    if (!(std::abs(u.norm()-1) <= 1e-10)) throw std::domain_error("Wilson flow: expected unit SU(2) links");
  for (std::size_t f=0; f<field.complex().faces.size(); ++f)
    if (!(std::isfinite(field.coupling(f)) && field.coupling(f)>=0))
      throw std::domain_error("Wilson flow: invalid face coupling");
}

inline void add(Vector3& dst, double w, const SU2& h) {
  dst[0] += w*h.a1;
  dst[1] += w*h.a2;
  dst[2] += w*h.a3;
}

inline double dot(const Vector3& a, const Vector3& b) {
  return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

// For each occurrence, bring the oriented face holonomy to the tail of
// its positive link. Reversed occurrences contribute with the opposite
// sign. Each term is a separate derivative even for repeated edges.
inline void force(const Field& field, const std::vector<SU2>& u, std::vector<Vector3>& z) {
  z.assign(u.size(),{});
  for (std::size_t f=0; f<field.complex().faces.size(); ++f) {
    const auto& path = field.complex().faces[f].boundary;
    const auto step = [&](Step s){return s.sign>0 ? u[s.edge] : u[s.edge].inverse();};
    SU2 h, p;
    for (auto s : path) h = h*step(s);
    for (auto s : path) {
      const SU2 q = p*step(s);
      if (!field.frozen(s.edge)) {
        const SU2& tail = s.sign>0 ? p : q;
        add(z[s.edge], (s.sign>0 ? 2 : -2)*field.coupling(f), tail.inverse()*h*tail);
      }
      p = q;
    }
  }
  for (const auto& v : z) for (double x : v)
    if (!std::isfinite(x)) throw std::overflow_error("Wilson force overflow");
}

// Match edges of a row-major product of circles by endpoints rather
// than relying on a particular internal ordering of the CW edges.
struct Periodic4 {
  std::array<std::size_t,4> side, stride;
  std::vector<std::array<std::size_t,4>> links;

  std::size_t next(std::size_t x, std::size_t mu) const {
    const auto s=stride[mu], n=side[mu];
    return (x/s)%n == n-1 ? x-(n-1)*s : x+s;
  }
  Periodic4(const CWComplex& c, std::array<std::size_t,4> sides) : side(sides) {
    std::size_t count=1;
    for (int i=3; i>=0; --i) {
      if (side[i]<2 || side[i] > (std::numeric_limits<std::size_t>::max()/4)/count)
        throw std::invalid_argument("clover: invalid side lengths");
      stride[i]=count;
      count*=side[i];
    }
    if (count!=c.vertices || c.edges.size()!=4*count)
      throw std::invalid_argument("clover: expected a 4D periodic grid");
    links.resize(count);
    for (auto& row : links) row.fill(c.edges.size());
    for (std::size_t e=0; e<c.edges.size(); ++e) {
      const auto [x,y]=c.edges[e];
      std::size_t mu=0;
      while (mu<4 && x<count && next(x,mu)!=y) ++mu;
      if (x>=count || mu==4 || links[x][mu]!=c.edges.size())
        throw std::invalid_argument("clover: expected one positive link in each direction");
      links[x][mu]=e;
    }
  }
};
}  // namespace flow_detail

// Left-multiplying velocity Z in the basis T_k = -i sigma_k/2.
// For S=field.action(1), Z=-4 grad S, dS/dt = -sum_e |Z_e|²/4.
inline std::vector<symmetry::Vector3> wilson_force(const GaugeField<SU2Group>& field) {
  flow_detail::validate(field);
  std::vector<symmetry::Vector3> z;
  flow_detail::force(field,field.links(),z);
  return z;
}

// Advance by total_time in equal steps using the group integrator of
// Lüscher (2010), appendix C. All links change simultaneously per stage.
// Step refinement is the caller's responsibility. Frozen links are exact.
inline void wilson_flow(GaugeField<SU2Group>& field, double total_time, std::size_t steps) {
  if (!(total_time>=0 && std::isfinite(total_time) && steps>0))
    throw std::invalid_argument("Wilson flow: invalid time or step count");
  flow_detail::validate(field);
  if (total_time==0) return;
  const double dt=total_time/static_cast<double>(steps);
  if (dt==0) throw std::underflow_error("Wilson flow: step underflow");
  auto u=field.links();
  std::vector<symmetry::Vector3> z, previous(u.size());
  auto stage=[&](double current, double old) {
    flow_detail::force(field,u,z);
    for (std::size_t e=0; e<u.size(); ++e) if (!field.frozen(e)) {
      auto& v=previous[e];
      for (std::size_t j=0; j<3; ++j) v[j]=dt*current*z[e][j]+old*v[j];
      if (!std::isfinite(flow_detail::dot(v,v))) throw std::overflow_error("Wilson flow: rotation overflow");
      u[e]=(symmetry::exp_su2(v)*u[e]).reprojected();
    }
  };
  for (std::size_t it=0; it<steps; ++it) {
    stage(.25,0.);
    stage(8./9,-17./9);
    stage(.75,-1.);
  }
  field.links().swap(u);
}

struct CloverSite {
  // a² G_mu,nu = i tensor[k]·sigma, k indexes 01,02,03,12,13,23.
  std::array<symmetry::Vector3,6> tensor{};
  double energy() const {
    double sum=0;
    for (const auto& v : tensor) sum+=flow_detail::dot(v,v);
    return 2*sum;
  }
  double charge() const {
    using flow_detail::dot;
    constexpr double pi=std::numbers::pi;
    return (dot(tensor[0],tensor[5])-dot(tensor[1],tensor[4])+dot(tensor[2],tensor[3]))/(2*pi*pi);
  }
};

struct Clover {
  std::vector<CloverSite> sites;
  double mean_energy=0;
  double charge=0;
};

// Row-major periodic vertices (last direction fastest) as in
// morphe::topology::torus_lattice. The edge ordering is immaterial.
inline Clover clover(const GaugeField<SU2Group>& field, std::array<std::size_t,4> sides) {
  using symmetry::SU2;
  flow_detail::validate(field);
  const flow_detail::Periodic4 grid(field.complex(),sides);
  const auto link=[&](std::size_t x,std::size_t mu){return field.link(grid.links[x][mu]);};
  Clover result;
  result.sites.resize(grid.links.size());
  for (std::size_t x=0; x<grid.links.size(); ++x) {
    std::size_t k=0;
    for (std::size_t mu=0; mu<4; ++mu) for (std::size_t nu=mu+1; nu<4; ++nu,++k) {
      const auto y=grid.next(x,mu), w=grid.next(x,nu), z=grid.next(y,nu);
      const std::array corners{x,y,z,w};
      const std::array path{link(x,mu),link(y,nu),link(w,mu).inverse(),link(x,nu).inverse()};
      // A positive square contributes once to the clover of each corner,
      // with the base point rotated to that corner.
      for (std::size_t i=0; i<4; ++i) {
        SU2 h=path[i];
        for (std::size_t j=1; j<4; ++j) h=h*path[(i+j)%4];
        flow_detail::add(result.sites[corners[i]].tensor[k],.25,h);
      }
    }
  }
  long double energy=0, charge=0;
  for (const auto& site : result.sites) {
    energy+=site.energy();
    charge+=site.charge();
  }
  result.mean_energy=static_cast<double>(energy/result.sites.size());
  result.charge=static_cast<double>(charge);
  return result;
}
}  // namespace physis::gauge

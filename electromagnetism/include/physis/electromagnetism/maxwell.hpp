// Maxwell leapfrog in integral variables. See maxwell.md for the orientation,
// energy identity, CFL proof, geometric assumptions and convergence tests.
#pragma once

#include <physis/discretisation/geometric.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::electromagnetism {

struct MaxwellMedium {
  discretisation::Cochain capacitance;  // edges, F
  discretisation::Cochain reluctance;   // faces, 1/H
  discretisation::Cochain conductance;  // edges, S
};

struct Dielectric {
  double permittivity; // F/m
  double permeability; // H/m
  double conductivity=0; // S/m
};

namespace maxwell_detail {

inline bool positive(double x) { return std::isfinite(x) && x>0; }
inline bool passive(double x) { return std::isfinite(x) && x>=0; }

inline void validate(const MaxwellMedium& m,const discretisation::CWComplex& x) {
  if (m.capacitance.size()!=x.edges.size() || m.conductance.size()!=x.edges.size() ||
      m.reluctance.size()!=x.faces.size() ||
      !std::all_of(m.capacitance.begin(),m.capacitance.end(),positive) ||
      !std::all_of(m.reluctance.begin(),m.reluctance.end(),positive) ||
      !std::all_of(m.conductance.begin(),m.conductance.end(),passive))
    throw std::invalid_argument("Maxwell: invalid edge or face material weights");
}

inline double finite(long double value) {
  if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<double>::max())
    throw std::overflow_error("Maxwell: field or observable overflow");
  return static_cast<double>(value);
}

inline void validate(std::span<const double> a,std::size_t n) {
  if (a.size()!=n || !std::all_of(a.begin(),a.end(),[](double x){return std::isfinite(x);}))
    throw std::invalid_argument("Maxwell: invalid cochain length or value");
}

}  // namespace maxwell_detail

// Diagonal Hodge stars for an orthogonal 3D box. Accumulate the part of
// each dual edge/face inside each cell. This also clips at the boundary.
inline MaxwellMedium box_medium(const discretisation::BoxComplex& box,
                                std::span<const Dielectric> material) {
  using namespace maxwell_detail;
  const auto& x=box.complex.topology;
  if (box.dimension()!=3 || box.cells[3].size()!=x.cells(3) ||
      (material.size()!=1 && material.size()!=x.cells(3)))
    throw std::invalid_argument("Maxwell: need a 3D box and one material or one per volume");
  MaxwellMedium m;
  m.capacitance.resize(x.edges.size());
  m.conductance.resize(x.edges.size());
  m.reluctance.resize(x.faces.size());
  for (std::size_t i=0; i<box.cells[3].size(); ++i) {
    const auto& mat=material[material.size()==1 ? 0 : i];
    if (!positive(mat.permittivity) || !positive(mat.permeability) || !passive(mat.conductivity))
      throw std::invalid_argument("Maxwell: need positive permittivity and permeability and passive loss");
    const auto corner=box.cells[3][i].corner;
    std::array<long double,3> h;
    for (int a=0; a<3; ++a) {
      const auto& cuts=box.coordinates[a];
      const auto j=static_cast<std::size_t>(corner[a]);
      if (j>=cuts.size() || j+1>=cuts.size() || !positive(cuts[j+1]-cuts[j]))
        throw std::invalid_argument("Maxwell: invalid box geometry");
      h[a]=cuts[j+1]-cuts[j];
    }
    for (int a=0; a<3; ++a) {
      const int b=(a+1)%3, c=(a+2)%3;
      const long double area=h[b]*h[c];
      const auto axis=static_cast<std::uint8_t>(1u<<a);
      for (int j=0; j<2; ++j) for (int k=0; k<2; ++k) {
        auto p=corner;
        p[b]+=j;
        p[c]+=k;
        const auto e=box.find(1,axis,p);
        m.capacitance.at(e)+=finite(mat.permittivity*area/(4*h[a]));
        m.conductance.at(e)+=finite(mat.conductivity*area/(4*h[a]));
      }
      for (int j=0; j<2; ++j) {
        auto p=corner;
        p[a]+=j;
        const auto f=box.find(2,static_cast<std::uint8_t>(7u^axis),p);
        m.reluctance.at(f)+=finite(h[a]/(2*mat.permeability*area));
      }
    }
  }
  validate(m,x);
  return m;
}

inline MaxwellMedium box_medium(const discretisation::BoxComplex& box,Dielectric m) {
  return box_medium(box,std::span<const Dielectric>(&m,1));
}

// Wall order x-, x+, y-, y+, z-, z+. Only tangential edges are pinned.
inline std::vector<std::size_t> pec_box_edges(const discretisation::BoxComplex& box,
    std::array<bool,6> walls={true,true,true,true,true,true}) {
  if (box.dimension()!=3) throw std::invalid_argument("Maxwell: PEC walls require a 3D box");
  std::vector<std::size_t> result;
  for (std::size_t e=0; e<box.cells[1].size(); ++e) {
    const auto& edge=box.cells[1][e];
    for (int a=0; a<3; ++a) if (!(edge.axes & (1u<<a))) {
      if ((edge.corner[a]==0 && walls[2*a]) || (edge.corner[a]==box.n[a] && walls[2*a+1])) {
        result.push_back(e);
        break;
      }
    }
  }
  return result;
}

struct MaxwellField {
  double dt;                              // fixed leapfrog step, s
  discretisation::Cochain electric;        // V, at n
  discretisation::Cochain magnetic;        // Wb, at n-1/2
};

struct MaxwellWork {
  double ohmic_loss;                      // J, dissipated
  double supplied;                        // J, transferred from impressed currents to fields
  discretisation::Cochain current;         // A, impressed + Ohmic + induced conductor current
};

class MaxwellSystem {
  using Cochain=discretisation::Cochain;
  discretisation::Coboundary gradient_,curl_,divergence_;
  MaxwellMedium medium_;
  std::vector<bool> pec_;
  double cfl_;

  // ||sqrt(N) curl C^(-1/2)||_2 <= sqrt(||.||_1 ||.||_inf),
  // restricted to edges free to carry an electric field.
  double cfl_bound() const {
    std::vector<long double> columns(pec_.size());
    long double rows=0;
    const auto& p=curl_.pattern;
    for (std::size_t f=0; f<p.rows; ++f) {
      long double row=0;
      for (auto k=p.begin(f); k<p.end(f); ++k) {
        const auto e=p.col[k];
        if (pec_[e]) continue;
        const long double weight=std::abs(curl_.value[k])*
           std::sqrt(static_cast<long double>(medium_.reluctance[f]))/
           std::sqrt(static_cast<long double>(medium_.capacitance[e]));
        row+=weight;
        columns[e]+=weight;
      }
      rows=std::max(rows,row);
    }
    if (rows==0) return std::numeric_limits<double>::infinity();
    const auto cols=*std::max_element(columns.begin(),columns.end());
    const auto limit=2/std::sqrt(rows)/std::sqrt(cols);
    if (limit>std::numeric_limits<double>::max()) return std::numeric_limits<double>::infinity();
    if (!(static_cast<double>(limit)>0)) throw std::overflow_error("Maxwell: CFL bound underflow");
    return static_cast<double>(limit);
  }

  void validate(const MaxwellField& u) const {
    if (!(maxwell_detail::positive(u.dt) && u.dt<cfl_))
      throw std::invalid_argument("Maxwell: time step must be positive and below the CFL bound");
    maxwell_detail::validate(u.electric,pec_.size());
    maxwell_detail::validate(u.magnetic,medium_.reluctance.size());
    for (std::size_t e=0; e<pec_.size(); ++e)
      if (pec_[e] && u.electric[e]!=0) throw std::invalid_argument("Maxwell: nonzero PEC edge voltage");
  }

  Cochain faraday(const MaxwellField& u,double fraction) const {
    auto b=curl_.apply(u.electric);
    for (std::size_t f=0; f<b.size(); ++f)
      b[f]=maxwell_detail::finite(std::fma(-fraction*u.dt,b[f],u.magnetic[f]));
    return b;
  }

public:
  MaxwellSystem(const discretisation::CWComplex& x,MaxwellMedium medium,
                const std::vector<std::size_t>& pec_edges={})
    : medium_(std::move(medium)),pec_(x.edges.size()) {
    if (x.dimension()<2 || x.dimension()>3 || x.edges.empty() || x.faces.empty())
      throw std::invalid_argument("Maxwell: need an oriented 2D or 3D complex with edges and faces");
    for (std::size_t k=0; k<=x.dimension(); ++k)
      if (x.cells(k)>std::numeric_limits<std::uint32_t>::max())
        throw std::length_error("Maxwell: coboundary index range exceeded");
    x.validate();
    maxwell_detail::validate(medium_,x);
    for (auto e : pec_edges) {
      if (e>=pec_.size()) throw std::invalid_argument("Maxwell: invalid PEC edge");
      pec_[e]=true;
    }
    gradient_=discretisation::coboundary(x,0);
    curl_=discretisation::coboundary(x,1);
    if (x.dimension()==3) divergence_=discretisation::coboundary(x,2);
    cfl_=cfl_bound();
  }

  double cfl_limit() const { return cfl_; }

  // Both arguments are at t=0. Reconstruct B(-dt/2) by a backward half step.
  MaxwellField initial(double dt,Cochain electric={},Cochain magnetic={}) const {
    if (electric.empty()) electric.resize(pec_.size());
    if (magnetic.empty()) magnetic.resize(medium_.reluctance.size());
    MaxwellField u{dt,std::move(electric),std::move(magnetic)};
    validate(u);
    u.magnetic=faraday(u,-.5);
    return u;
  }

  Cochain centred_magnetic(const MaxwellField& u) const {
    validate(u);
    return faraday(u,.5);
  }

  Cochain charge(const MaxwellField& u) const {
    validate(u);
    Cochain d(u.electric);
    for (std::size_t e=0; e<d.size(); ++e) d[e]*=-medium_.capacitance[e];
    auto q=gradient_.apply_transpose(d);
    maxwell_detail::validate(q,gradient_.pattern.cols);
    return q;
  }

  Cochain magnetic_imbalance(const MaxwellField& u) const {
    validate(u);
    if (!divergence_.pattern.rows) return {};
    auto out=divergence_.apply(u.magnetic);
    maxwell_detail::validate(out,divergence_.pattern.rows);
    return out;
  }

  // Staggered energy at integer n. The cross term makes the source-free
  // lossless update exactly conservative in exact arithmetic.
  double energy(const MaxwellField& u) const {
    validate(u);
    const auto b=faraday(u,1);
    long double sum=0;
    for (std::size_t e=0; e<pec_.size(); ++e)
      sum+=static_cast<long double>(medium_.capacitance[e])*u.electric[e]*u.electric[e];
    for (std::size_t f=0; f<b.size(); ++f)
      sum+=static_cast<long double>(medium_.reluctance[f])*b[f]*u.magnetic[f];
    return maxwell_detail::finite(sum/2);
  }

  // Impressed current is sampled at n+1/2, positive from tail to head.
  // Validate the complete step before replacing the old field.
  MaxwellWork advance(MaxwellField& u,std::span<const double> impressed={}) const {
    using maxwell_detail::finite;
    validate(u);
    if (!impressed.empty()) maxwell_detail::validate(impressed,pec_.size());
    auto b=faraday(u,1);
    Cochain h(b);
    for (std::size_t f=0; f<h.size(); ++f) h[f]=finite(h[f]*medium_.reluctance[f]);
    auto current=curl_.apply_transpose(h);
    Cochain electric(pec_.size());
    const long double dt=u.dt;
    long double loss=0, supplied=0;
    for (std::size_t e=0; e<pec_.size(); ++e) {
      finite(current[e]);
      if (pec_[e]) continue; // induced current absorbs the residual in Ampère's law
      const long double source=impressed.empty() ? 0 : impressed[e];
      const long double c=medium_.capacitance[e], g=medium_.conductance[e], old=u.electric[e];
      // Evaluate midpoint and total current independently. At large
      // dt*G/C, E' can round to -E even with finite current. A strong
      // impressed current can also nearly cancel its Ohmic response.
      const long double curl=current[e], damping=dt*g/2, denom=c+damping;
      const long double mid=(c*old+dt*(curl-source)/2)/denom;
      electric[e]=finite(((c-damping)*old+dt*(curl-source))/denom);
      current[e]=finite((c/denom)*(source+g*old)+(damping/denom)*curl);
      loss+=dt*g*mid*mid;
      supplied-=dt*source*mid;
    }
    MaxwellWork result{finite(loss),finite(supplied),std::move(current)};
    u.magnetic=std::move(b);
    u.electric=std::move(electric);
    return result;
  }
};

}  // namespace physis::electromagnetism

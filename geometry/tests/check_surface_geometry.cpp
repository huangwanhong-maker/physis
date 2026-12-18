#include <physis/geometry/heat_method.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <vector>

namespace pg=physis::geometry;
namespace {
using namespace pg::operators;
using calx::verification::Suite;
using Surface=pg::SurfaceGeometry;
using Mesh=Surface::Mesh;
using Triangle=Surface::Triangle;
using Vector=std::vector<double>;
using pg::Vec3;
constexpr double pi=std::numbers::pi;

template<class F> bool rejected(F f) {
  try { f(); }
  catch (const std::logic_error&) { return true; }
  return false;
}

double differences(const Vector& a, const Vector& b) {
  if (a.size()!=b.size()) return 1e100;
  double d=0;
  for (std::size_t i=0; i<a.size(); ++i) {
    const auto v=std::abs(a[i]-b[i]);
    if (!std::isfinite(v)) return 1e100;
    d=std::max(d,v);
  }
  return d;
}

Mesh fan() {
  Mesh m{{{.1,-.05,.28},{1.,0.,.1},{.5,.9,-.1},{-.55,.81,0.},
           {-1.,-.14,.05},{-.48,-.87,-.05},{.52,-.9,.1}},{}};
  for (std::size_t i=0; i<6; ++i) m.triangles.push_back({0,i+1,(i+1)%6+1});
  return m;
}

Mesh grid(std::size_t n) {
  Mesh m;
  for (std::size_t i=0; i<=n; ++i)
    for (std::size_t j=0; j<=n; ++j) {
      m.points.push_back({double(i)/n,double(j)/n,0.});
      if (i==n || j==n) continue;
      const auto a=i*(n+1)+j;
      m.triangles.push_back({a,a+n+1,a+n+2});
      m.triangles.push_back({a,a+n+2,a+1});
    }
  return m;
}

Mesh sphere(int refinements) {
  Mesh m{{{0,0,1},{0,0,-1},{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}},{}};
  for (std::size_t i=0; i<4; ++i) {
    m.triangles.push_back({0,2+i,2+(i+1)%4});
    m.triangles.push_back({1,2+(i+1)%4,2+i});
  }
  while (refinements-->0) {
    std::map<Surface::EdgeKey,std::size_t> mid;
    auto center=[&](std::size_t a,std::size_t b) {
      const auto [it,fresh]=mid.try_emplace({std::min(a,b),std::max(a,b)},m.points.size());
      if (fresh) m.points.push_back(pg::unit(m.points[a]+m.points[b]));
      return it->second;
    };
    auto old=std::move(m.triangles);
    m.triangles.clear();
    for (auto [i,j,k] : old) {
      const auto a=center(i,j), b=center(j,k), c=center(k,i);
      for (auto t : {Triangle{i,a,c},Triangle{a,j,b},Triangle{b,k,c},Triangle{a,b,c}})
        m.triangles.push_back(t);
    }
  }
  return m;
}

void reference(Suite& s) {
  // tests/surface_reference.py uses a local pseudoinverse and dense solves.
  const pg::HeatMethod solver{Surface(fan())};
  const auto single=solver.distances(1);
  s.check("SciPy bent fan heat",differences(single.heat,{.33574065549464593,.8992092917646757,
    .3497090572940244,.24176290499133116,.2211806207797218,.24253151595971675,.3444838872870013}),1e-13);
  s.check("SciPy bent fan anchored Poisson solve",differences(single.distance,{.8481624298505238,0.,
    .7679457862002769,1.732716220481403,1.92822034299597,1.7301156560025186,.8004635744694635}),1e-13);
  const auto two=solver.distances(std::array<std::size_t,2>{2,5});
  s.check("SciPy multiple Dirichlet sources",differences(two.distance,{.8741324959452682,1.2126630397757747,
    0.,1.09521271318259,.4435431373407088,0.,1.0991795610836959}),1e-13);
  const auto& mass=solver.surface().mass();
  s.check("Backward Euler conserves impulse mass",
          std::inner_product(mass.begin(),mass.end(),two.heat.begin(),0.)-2.,1e-14);
  auto m=fan();
  for (auto& x : m.points) x=7.*Vec3{x[2],x[0],x[1]}+Vec3{9.,-17.,1.};
  auto scaled=pg::HeatMethod(Surface(m)).distances(1);
  for (auto& v : scaled.distance) v/=7.;
  for (auto& v : scaled.heat) v*=49.;
  s.check("Translation, rotation and scale on bent surface",
          std::max(differences(single.distance,scaled.distance),differences(single.heat,scaled.heat)),1e-13);
}

void operators(Suite& s) {
  const pg::HeatMethod solver{Surface(grid(16))};
  const auto& g=solver.surface();
  const auto& p=g.mesh().points;
  s.check("Integrated disk curvature including boundary turning",
          std::accumulate(g.angle_defect().begin(),g.angle_defect().end(),0.)-2*pi,1e-12);
  s.check("Lumped mass equals area",std::accumulate(g.mass().begin(),g.mass().end(),0.)-1.,1e-13);
  Vector f,h;
  for (auto x : p) {
    f.push_back(-2*x[0]+3*x[1]+.75);
    h.push_back(x[0]*x[0]+x[1]*x[1]);
  }
  const auto grad=g.gradient(f), normal=g.mean_curvature_normal();
  const auto lap=g.laplacian(h);
  double v=0, dev=0;
  for (auto x : grad) dev=std::max(dev,pg::norm(x-Vec3{-2.,3.,0.}));
  for (std::size_t i=0; i<p.size(); ++i) if (!g.boundary()[i])
    v=std::max({v,std::abs(lap[i]-4),pg::norm(normal[i]),std::abs(g.angle_defect()[i])});
  s.check("Piecewise-linear reproduction",dev,1e-13);
  s.check("Planar interior Laplacian and curvatures",v,1e-12);
  s.check("Weak cotangent identity including boundary",differences(lap,g.divergence(g.gradient(h))),1e-11);
  std::vector<Vec3> field;
  for (std::size_t i=0; i<g.faces().size(); ++i)
    field.push_back({std::cos(.15*i),std::sin(.3*i),0.});
  const auto proj=solver.project_gradient(field);
  double cross=0, eq=0;
  for (std::size_t i=0; i<field.size(); ++i) {
    cross+=g.faces()[i].area*pg::dot(proj.gradient[i],proj.residual[i]);
    eq=std::max(eq,pg::norm(proj.gradient[i]+proj.residual[i]-field[i]));
  }
  for (double r : g.gradient_adjoint(proj.residual)) eq=std::max(eq,std::abs(r));
  s.check("Least-squares residual has zero weak divergence",eq,1e-12);
  s.check("Area-orthogonal gradient projection",cross,1e-13);
  // Bending a strip along an existing line of edges is intrinsically isometric.
  auto strip=g.mesh();
  for (auto& v : strip.points) if (v[0]>.5) v={.5,v[1],v[0]-.5};
  const auto a=solver.distances(8), b=pg::HeatMethod(Surface(strip)).distances(8);
  s.check("Intrinsic distance preserved by right-angle fold",differences(a.distance,b.distance),1e-12);
  s.check("Distance across folded strip",b.distance[16*17+8]-1.,.08);
  // One source on every vertex of the left edge gives d=x in the continuum.
  std::vector<std::size_t> side(17);
  std::iota(side.begin(),side.end(),0);
  const auto strip_dist=solver.distances(side);
  double rms=0;
  for (std::size_t i=0; i<p.size(); ++i) rms+=std::pow(strip_dist.distance[i]-p[i][0],2);
  s.check("Distance to side of square, RMS",std::sqrt(rms/p.size()),.02);
}

double geodesics(Suite& s,int level) {
  const pg::HeatMethod solver{Surface(sphere(level))};
  const auto& g=solver.surface();
  s.check("Gauss-Bonnet on a triangulated sphere",
          std::accumulate(g.angle_defect().begin(),g.angle_defect().end(),0.)-4*pi,2e-12);
  const auto d=solver.distances(0);
  double e=0;
  for (std::size_t i=0; i<g.size(); ++i)
    e+=std::pow(d.distance[i]-std::acos(g.mesh().points[i][2]),2);
  s.require("Finite heat and zero source distance",d.unresolved_faces==0 && d.distance.front()==0.);
  return std::sqrt(e/g.size());
}

void boundaries(Suite& s) {
  const Surface oct(sphere(0));
  const auto H=oct.mean_curvature_normal();
  double dev=0;
  for (std::size_t i=0; i<H.size(); ++i) dev=std::max(dev,pg::norm(H[i]-oct.mesh().points[i]));
  s.check("Regular unit octahedron mean curvature normals",dev,1e-14);
  const auto many=pg::HeatMethod(oct).distances(std::array<std::size_t,6>{0,1,2,3,4,5});
  s.require("Every vertex seeded, constant heat has no direction",
            many.unresolved_faces==8 && many.distance==Vector(6));
  const auto coarse=geodesics(s,2), fine=geodesics(s,4);
  s.check("Unit sphere geodesic RMS, 66 vertices",coarse,.12,"rad");
  s.check("Unit sphere geodesic RMS, 1026 vertices",fine,.035,"rad");
  s.require("Sphere refinement reduces distance error",fine<coarse*.5);
  auto m=grid(1);
  const auto old=m;
  for (auto x : old.points) m.points.push_back(x+Vec3{3.,0.,0.});
  for (auto t : old.triangles) m.triangles.push_back({t[0]+4,t[1]+4,t[2]+4});
  const pg::HeatMethod solver{Surface(m)};
  const auto d=solver.distances(4);
  s.require("Unseeded component has infinite distance",solver.surface().components()==2 &&
    std::isinf(d.distance[0]) && d.heat[0]==0. && d.distance[4]==0.);
  const auto two=solver.distances(std::array<std::size_t,2>{0,4});
  s.check("Components have independent gauges",two.distance[3]-two.distance[7],1e-14);
  s.require("Duplicate sources rejected",rejected([&]{solver.distances(std::array<std::size_t,2>{0,0});}));
  s.require("Out-of-range source rejected",rejected([&]{solver.distances(8);}));
  s.require("Storage limit enforced",rejected([&]{pg::HeatMethod h(Surface(m),1.,1);}));
  s.require("Degenerate triangle rejected",rejected([]{
    Surface x(Mesh{{{0,0,0},{1,0,0},{2,0,0}},{{0,1,2}}});
  }));
  s.require("Nonpositive heat on an obtuse triangle is reported",rejected([]{
    const pg::HeatMethod solver{Surface(Mesh{{{0,0,0},{2,0,0},{1,.1,0}},{{0,1,2}}}),1e-5};
    solver.distances(0);
  }));
  s.require("Pinched vertex rejected",rejected([]{
    Surface x(Mesh{{{0,0,0},{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}},{{0,1,2},{0,3,4}}});
  }));
  s.require("Two closed fans joined only at a vertex rejected",rejected([]{
    auto m=sphere(0);
    const auto original=m;
    for (std::size_t i=1; i<6; ++i) m.points.push_back(original.points[i]);
    for (auto t : original.triangles) {
      for (auto& v : t) if (v) v+=5;
      m.triangles.push_back(t);
    }
    Surface x(m);
  }));
  std::swap(m.triangles[0][1],m.triangles[0][2]);
  s.require("Inconsistent winding rejected",rejected([&]{Surface x(m);}));
  s.require("Malformed field rejected",rejected([&]{oct.gradient(Vector{1.});}));
}

}  // namespace

int main() {
  Suite s;
  reference(s);
  operators(s);
  boundaries(s);
  return s.done();
}

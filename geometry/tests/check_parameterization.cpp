#include <physis/geometry/parameterization.hpp>
#include <calx/verification/check.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace pg=physis::geometry;
namespace {
using calx::verification::Suite;
using pg::DiskChart;
using pg::HarmonicWeights;
using pg::SurfaceGeometry;
using pg::UV;
using pg::Vec3;
using namespace pg::operators;
using Mesh=SurfaceGeometry::Mesh;
using Coordinates=std::vector<UV>;

template<class F> bool rejected(F f) {
  try {f();}
  catch (const std::logic_error&) {return true;}
  return false;
}
double difference(UV a,UV b) {
  return std::hypot(a[0]-b[0],a[1]-b[1]);
}
Mesh fan() {
  Mesh mesh{{{.1,-.05,.28},{1.,0.,.1},{.5,.9,-.1},{-.55,.81,0.},
            {-1.,-.14,.05},{-.48,-.87,-.05},{.52,-.9,.1}},{}};
  for (std::size_t i=0;i<6;++i) mesh.triangles.push_back({0,i+1,(i+1)%6+1});
  return mesh;
}

void reference(Suite& s) {
  const DiskChart domain{SurfaceGeometry(fan())};
  s.require("Oriented boundary begins at least boundary label",
            domain.boundary()==std::vector<std::size_t>{1,2,3,4,5,6});
  const auto h=domain.harmonic(HarmonicWeights::cotangent);
  const auto l=domain.lscm(1,4);
  // libigl on the same embedded geometry, parameterization_reference.py
  const Coordinates ref{{.4490183532091305,-.0009580204890399141},{0.,0.},
      {.21219437073246608,-.4820657957238717},{.7416547011529392,-.4592989561782297},{1.,0.},
      {.7794249536522393,.3955467474992623},{.27265025527271536,.43568881360552864}};
  double dev=0.;
  for (std::size_t i=0;i<ref.size();++i) dev=std::max(dev,difference(l.coordinates()[i],ref[i]));
  s.check("libigl cotangent harmonic center",difference(h.coordinates()[0],
    {.09091803432551462,-.050868402203851755}),1e-13);
  s.check("libigl free-boundary LSCM",dev,2e-12);
  s.require("Both reference charts embed",h.diagnostics().embedding() && l.diagnostics().embedding());
  s.check("Direct conformal energy via independent SVD",
          l.diagnostics().conformal_energy-.0009282933001037992,1e-13);
  s.check("Maximum singular value ratio via independent SVD",
          l.diagnostics().max_dilation-1.046419968992135,2e-12);
  const auto sim=domain.lscm(1,4,{.7,.2},{.7,2.2});
  dev=0.;
  for (std::size_t i=0;i<ref.size();++i)
    dev=std::max(dev,difference(sim.coordinates()[i],{.7-2*ref[i][1],.2+2*ref[i][0]}));
  s.check("Similarity transforms respect pin constraints",dev,5e-12);
  s.check("Conformal energy scales by squared similarity ratio",
          sim.diagnostics().conformal_energy-4*l.diagnostics().conformal_energy,1e-14);
  const auto& uv=l.coordinates();
  const UV target{.2*uv[0][0]+.5*uv[1][0]+.3*uv[2][0],.2*uv[0][1]+.5*uv[1][1]+.3*uv[2][1]};
  const auto hit=l.locate(target);
  s.require("Interior UV maps into correct face",hit && hit->face==0);
  const auto& p=domain.surface().mesh().points;
  if (hit) s.check("Interpolated physical position",pg::norm(hit->position-(.2*p[0]+.5*p[1]+.3*p[2])),1e-14);
  std::vector<double> field;
  for (const auto& q : p) field.push_back(2*q[0]-q[2]+1.);
  const auto scalar=l.sample(target,field);
  s.require("Affine observable pulled back to UV",scalar && hit &&
    std::abs(*scalar-2*hit->position[0]+hit->position[2]-1.)<1e-13);
  s.require("No extrapolation beyond chart",!l.locate({4.,4.}) && !l.sample({4.,4.},field));
}

void developable(Suite& s) {
  // Isometrically fold a rectangular sheet along a line of edges.
  constexpr std::size_t n=16;
  Mesh mesh;
  Coordinates expected;
  for (std::size_t j=0;j<=n;++j) for (std::size_t i=0;i<=n;++i) {
    const double x=double(i)/n,y=double(j)/n;
    mesh.points.push_back({std::min(.5,x),y,std::max(0.,x-.5)});
    expected.push_back({x,y});
    if (i<n && j<n) {
      const auto a=i+j*(n+1);
      mesh.triangles.push_back({a,a+1,a+n+2});
      mesh.triangles.push_back({a,a+n+2,a+n+1});
    }
  }
  const DiskChart disk{SurfaceGeometry(std::move(mesh))};
  const auto l=disk.lscm(0,n);
  double dev=0;
  for (std::size_t i=0;i<expected.size();++i) dev=std::max(dev,difference(expected[i],l.coordinates()[i]));
  s.check("Isometric unfolding of right-angle sheet",dev,3e-10);
  s.check("Developable sheet conformal energy",l.diagnostics().conformal_energy,1e-19);
  s.check("Developable sheet dilation",l.diagnostics().max_dilation-1.,5e-10);
  s.require("Developable UV forms embedding",l.diagnostics().embedding());
  s.require("Conjugate gradient residual on 574 free coordinates",
            l.iterations()>0 && l.relative_residual()<=1e-11);
  const auto h=disk.harmonic();
  s.require("Convex circular chart trades conformality for fixed boundary",
            h.diagnostics().embedding() && h.diagnostics().conformal_energy>.01);
  const auto q=l.locate({.83,.21});
  s.require("Lift texture point on folded side",q && pg::norm(q->position-Vec3{.5,.21,.33})<1e-10);
}

void folds(Suite& s) {
  // A saddle-like patch whose signed cotangents put the central vertex
  // outside the regular hexagon, even with strictly convex boundary data.
  auto mesh=fan();
  mesh.points={{-.48,-.21,2.},{2.98,0.,.03},{1.35,2.34,-.35},{-.25,.43,.15},
               {-2.07,0.,-.42},{-.24,-.41,1.32},{.48,-.83,-.53}};
  const DiskChart disk{SurfaceGeometry(mesh)};
  Coordinates ring;
  for (int i=0;i<6;++i) {
    const double a=i*std::numbers::pi/3.;
    ring.push_back({std::cos(a),std::sin(a)});
  }
  const auto signed_map=disk.harmonic(ring,HarmonicWeights::cotangent);
  const auto convex=disk.harmonic(ring);
  const auto inverse=disk.harmonic(ring,HarmonicWeights::inverse_length);
  s.require("Signed cotangents can invert a triangle",signed_map.diagnostics().simple_boundary &&
            signed_map.diagnostics().flipped==1 && !signed_map.diagnostics().embedding());
  s.require("No inverse query on a fold",rejected([&]{signed_map.locate({0.,0.});}));
  s.check("Uniform-weight center equals neighbor average",difference(convex.coordinates()[0],{}),1e-14);
  s.require("Two positive-weight schemes avoid the fold",
            convex.diagnostics().embedding() && inverse.diagnostics().embedding());
  mesh.points={{.45,-.29,-.08},{1.22,0.,-1.36},{.19,.33,1.79},{-1.3,2.26,-.39},
               {-1.9,0.,-.24},{-.35,-.61,-1.21},{.4,-.69,1.49}};
  const auto folded=DiskChart(SurfaceGeometry(mesh)).lscm(1,4);
  s.require("Free-boundary minimizer can fold",folded.diagnostics().flipped==2 &&
            !folded.diagnostics().embedding());
  auto external=convex.coordinates();
  external[0]=external[1];
  const auto bad=disk.analyze(external);
  s.require("Collapsed face flagged with infinite dilation",
            bad.diagnostics().collapsed==2 && std::isinf(bad.diagnostics().max_dilation));
  // A double cover has positive local determinants and global overlap.
  for (int i=0;i<6;++i) external[i+1]=ring[(2*i)%6];
  external[0]={};
  const auto cover=disk.analyze(external);
  s.require("Boundary detects a multiple cover despite local orientation",
            cover.diagnostics().flipped==0 && cover.diagnostics().collapsed==0 &&
            !cover.diagnostics().simple_boundary && !cover.diagnostics().embedding());
  std::swap(ring[2],ring[4]);
  s.require("Nonconvex prescribed boundary rejected",rejected([&]{disk.harmonic(ring);}));
}

void invalid(Suite& s) {
  const DiskChart disk{SurfaceGeometry(fan())};
  s.require("Identical pins and interior pins rejected",rejected([&]{disk.lscm(1,1);}) &&
            rejected([&]{disk.lscm(0,3);}) && rejected([&]{disk.lscm(1,3,{1.,0.},{1.,0.});}));
  s.require("Missing coordinates rejected",rejected([&]{disk.analyze(Coordinates(6));}));
  auto bad=Coordinates(7);
  bad[3][0]=std::numeric_limits<double>::infinity();
  s.require("Nonfinite coordinates rejected",rejected([&]{disk.analyze(bad);}));
  s.require("Closed tetrahedral sphere rejected",rejected([]{
    const SurfaceGeometry sphere{Mesh{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},
                                     {{0,2,1},{0,1,3},{1,2,3},{2,0,3}}}};
    DiskChart d(sphere);
  }));
  auto m=fan();
  m.points.erase(m.points.begin());
  m.triangles.clear();
  const auto points=m.points;
  for (auto v : points) m.points.push_back(.5*v);
  for (std::size_t i=0;i<6;++i) {
    const auto j=(i+1)%6;
    m.triangles.push_back({i,j,j+6});
    m.triangles.push_back({i,j+6,i+6});
  }
  const SurfaceGeometry annulus(m);
  s.require("Annulus must be cut before flattening",rejected([&]{DiskChart d(annulus);}));
}
}  // namespace

int main() {
  Suite s;
  reference(s);
  developable(s);
  folds(s);
  invalid(s);
  return s.done();
}

#include <physis/geometry/cartan.hpp>

#include "cartan_cases.hpp"

#include <array>
#include <cmath>
#include <limits>

namespace {
using namespace cartan_cases;
namespace g = physis::geometry;
namespace c = g::cartan;
using enum g::Index;

void polar(Suite& s) {
  auto plane=c::chart<2>([]<class T>(const std::array<T,2>& x) {
    return g::Matrix<T,2>{{{1.,0.},{0.,x[0]}}};
  });
  const auto p=c::structure(plane,{2.,.4});
  s.check("polar spin",p.omega[1][1][0]-1.,0.);
  s.check("no polar curvature",error(p.curvature),0.);
  s.check("no polar torsion",error(p.torsion),0.);
  s.check("Christoffel",error(p.connection(),g::christoffel(g::PolarPlane{},p.x)),0.);
  const auto v=c::derivative<upper>(p,[](const auto& x) {
    using std::cos; using std::sin;
    return std::array{cos(x[1]),-sin(x[1])};
  });
  s.check("constant vector",error(v),1e-15);
  const auto a=c::derivative(p,[](const auto& x) { return x[0]*x[1]; });
  s.check("gradient in frame",error(a,{.4,1.}),0.);
  const auto k=c::derivative<lower,upper>(p,[]<class T>(const std::array<T,2>& x) {
    return g::Matrix<T,2>{{{x[1],0.},{0.,x[1]}}};
  });
  s.check("scaled identity",error(k[1],unit<g::Tensor2<2>>(),.5),0.);
  const g::Tensor3<2> rank3{{{{{1.,2.},{3.,4.}}},{{{5.,6.},{7.,8.}}}}};
  const auto t=c::push<upper,lower,upper>(p.theta,rank3);
  s.check("mixed coefficient",t[1][0][1]-24.,0.);
  s.check("mixed round trip",error(c::push<upper,lower,upper>(p.dual,t),rank3),0.);
  s.check("scalar push",c::push<>(p.theta,3.)-3.,0.);
  s.check("metric push",error(c::push<lower,lower>(p.theta,plane(p.x)),unit<g::Tensor2<2>>()),0.);
  s.require("axis singularity",rejects([&] { c::structure(plane,{0.,1.}); }));
  s.require("NaN location",rejects([&] {
    c::frame(plane,{1.,std::numeric_limits<double>::quiet_NaN()});
  }));
  s.require("infinite tensor",rejects([&] {
    c::push<upper>(p.theta,{1.,std::numeric_limits<double>::infinity()});
  }));
}

void boosted(Suite& s) {
  // Lorentzian product in nondiagonal coordinates, followed by a local boost.
  auto base=[]<class T>(const std::array<T,3>& x) {
    using std::exp;
    return g::Matrix<T,3>{{{1.,0.,.2},{0.,exp(x[0]+.2*x[2]),0.},{0.,0.,1.}}};
  };
  const auto gauge=[]<class T>(const std::array<T,3>& x) {
    using std::exp;
    const auto y=x[0]*x[1]+x[2];
    const auto a=.5*(exp(y)+exp(-y)), b=.5*(exp(y)-exp(-y));
    return g::Matrix<T,3>{{{a,b,0.},{b,a,0.},{0.,0.,1.}}};
  };
  auto changed=[&]<class T>(const std::array<T,3>& x) {
    const auto e=base(x), h=gauge(x);
    g::Matrix<T,3> r{};
    for (int a=0; a<3; ++a)
      for (int j=0; j<3; ++j)
        for (int b=0; b<3; ++b) r[a][j]+=h[a][b]*e[b][j];
    return r;
  };
  const auto m=c::chart<3,1>(base);
  const auto n=c::chart<3,1>(changed);
  for (g::Point<3> x : {g::Point<3>{.7,.3,.2},{-.1,.2,-.3},{.8,-.4,.4}}) {
    const auto a=c::structure(m,x), b=c::structure(n,x);
    const auto gamma=g::curvature(m,x);
    s.check("boosted metric",error(n(x),m(x)),2e-15);
    s.check("Ricci scalar",b.scalar()-2.,5e-15);
    s.check("metric-route scalar",b.scalar()-gamma.scalar,5e-15);
    s.check("all connection components",error(b.connection(),gamma.Gamma),8e-15);
    s.check("frame transformation",error(b.riemann(),
            c::push<upper,lower,lower,lower>(gauge(x),a.riemann())),6e-15);
    s.check("chart Riemann",error(c::push<upper,lower,lower,lower>(b.dual,b.riemann()),
                                  gamma.Riemann),8e-15);
    s.check("Bianchi",error(b.first_bianchi),2e-15);
    s.check("zero torsion",error(b.torsion),2e-15);
    const auto v=[]<class T>(const std::array<T,3>& x) {
      return std::array<T,3>{x[0]*x[1],x[2]*x[1],x[0]};
    };
    const auto reference=g::covariant_differential<upper>(g::levi_civita(m,x),v);
    const auto observed=c::derivative<upper>(b,[&]<class T>(const std::array<T,3>& x) {
      std::array<T,3> y{};
      const auto z=changed(x);
      for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j) y[i]+=z[i][j]*v(x)[j];
      return y;
    });
    s.check("boosted tensor derivative",error(c::push<lower,upper>(b.dual,observed),
                                               reference.first),4e-15);
    s.check("first-order-only frame",error(c::frame(n,x).omega,b.omega),0.);
  }
}

void torsion(Suite& s) {
  auto h=[]<class T>(const std::array<T,3>& x) {
    // Left invariant coframe for the three-dimensional Heisenberg group.
    return g::Matrix<T,3>{{{1.,0.,0.},{0.,1.,0.},{0.,-x[0],1.}}};
  };
  const auto a=c::structure(c::chart<3>(h),{.4,.3,.2});
  const auto b=c::structure(c::chart<3>(h,c::ParallelFrame{}),a.x);
  s.check("Heisenberg scalar",a.scalar()+.5,1e-15);
  s.check("Levi-Civita torsion",error(a.torsion),1e-15);
  s.check("parallel frame flat",error(b.curvature),0.);
  s.check("parallel frame torsion",b.torsion[0][1][2]+1.,0.);
  s.check("torsion in coordinates",b.connection()[2][0][1]+1.,0.);
  auto correction=[]<class T>(const std::array<T,3>& x) {
    g::Components<T,3,3> k{};
    k[0][1][2]=x[1]*x[2];
    k[0][2][1]=-k[0][1][2];
    k[2][0][1]=2.*x[1];
    k[2][1][0]=-k[2][0][1];
    return k;
  };
  const auto k=c::structure(c::chart<3>(h,correction),a.x);
  s.require("nonzero contorsion",error(k.torsion)>.5 && error(k.curvature,a.curvature)>1.);
  s.check("first identity with torsion",error(k.first_bianchi),1e-15);
  const auto gamma=k.connection();
  for (int i=0; i<3; ++i) {
    const int j=(i+1)%3;
    auto t=c::push<upper>(k.dual,k.torsion[i][j]);
    for (int l=0; l<3; ++l) t[l]-=gamma[l][i][j]-gamma[l][j][i];
    s.check("antisymmetric coordinate connection",error(t),3e-16);
  }
  auto broken=[&](const auto& x) {
    auto m=correction(x); m[0][0][0]=x[0]; return m;
  };
  s.require("metricity at point",rejects([&]{c::frame(c::chart<3>(h,broken),a.x);}));
  s.require("metricity of first jet",rejects([&]{c::structure(c::chart<3>(h,broken),{});}));
  s.require("ill-conditioned",rejects([] {
    c::frame(c::chart<2>([]<class T>(const std::array<T,2>&) {
      return g::Matrix<T,2>{{{1.,1.},{1.,1.+1e-14}}};
    }),{});
  }));
  s.require("nonfinite second derivative",rejects([] {
    c::structure(c::chart<2>([]<class T>(const std::array<T,2>& x) {
      using std::sqrt;
      return g::Matrix<T,2>{{{1.+x[0]*sqrt(x[0]),0.},{0.,1.}}};
    }),{});
  }));
}
} // namespace

int main() {
  Suite s;
  polar(s); boosted(s); torsion(s);
  return s.done();
}

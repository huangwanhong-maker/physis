#include <physis/geometry/cartan_forms.hpp>
#include <physis/geometry/kahler.hpp>

#include "cartan_cases.hpp"

#include <array>
#include <cmath>
#include <numbers>

using namespace cartan_cases;
namespace g=physis::geometry;
namespace c=g::cartan;

namespace {
struct Product {
  static constexpr std::size_t n=4;
  template <class T>
  g::Matrix<T,4> operator()(const std::array<T,4>& x) const {
    using std::sin;
    g::Matrix<T,4> m{};
    m[0][0]=4.; m[1][1]=4.*sin(x[0])*sin(x[0]);
    m[2][2]=9.; m[3][3]=9.*sin(x[2])*sin(x[2]);
    return m;
  }
};
struct Bad {
  static constexpr std::size_t n=2;
  template <class T>
  g::Matrix<T,2> operator()(const std::array<T,2>& x) const {
    return {{{1.,x[0]*x[0]},{0.,1.}}};
  }
};

void characteristic(Suite& s) {
  constexpr auto pi=std::numbers::pi;
  const auto cp=c::positive_chart(g::kahler_metric<2>(g::FubiniStudy{1.}));
  for (g::Point<4> x : {g::Point<4>{},{1.,0.,0.,0.},{.2,-.4,.3,.11},{1.,.5,-2.,3.}}) {
    const auto f=c::structure(cp,x);
    const auto vol=std::pow(1+c::inner(x,x),-3);
    s.check("CP2 volume coefficient",g::determinant(f.theta)/vol-1.,2e-14);
    s.check("CP2 scalar",f.scalar()-24.,3e-12);
    s.check("Euler coefficient",c::euler(f)*pi*pi/vol-6.,2e-12);
    // x0,x1,y0,y1 is opposite to the complex orientation.
    s.check("first Pontryagin coefficient",c::pontryagin(f)*pi*pi/vol+6.,2e-12);
    s.check("Nieh-Yan without torsion",c::nieh_yan(f).value(),1e-14);
    s.check("metric pulled back",error(cp(x),g::kahler_metric<2>(g::FubiniStudy{1.})(x)),1e-13);
    const auto reversed=c::chart<4>([&](const auto& y) {
      auto m=cp.coframe(y); std::swap(m[0],m[1]); return m;
    });
    const auto a=c::structure(reversed,x);
    s.check("reflection changes Pfaffian sign",c::euler(a)+c::euler(f),2e-14);
    s.check("reflection preserves trace",c::pontryagin(a)-c::pontryagin(f),2e-14);
  }
  const auto product=c::positive_chart(Product{});
  auto h=c::structure(product,{.7,.1,1.4,.8});
  s.check("S2 x S2 Euler coefficient",c::euler(h)*4*pi*pi/(std::sin(.7)*std::sin(1.4))-1.,1e-15);
  s.check("product has zero Pontryagin form",c::pontryagin(h),1e-15);
  s.check("positive triangular coframe",error(product(h.x),Product{}(h.x)),2e-15);
  s.check("coordinate curvature",h.scalar()-(.5+2./9),2e-15);
  s.require("singular chart",rejects([&] { c::frame(product,{0.,0.,.8,0.}); }));
  s.require("asymmetric Hessian",rejects([] { c::structure(c::positive_chart(Bad{}),{}); }));
  s.require("indefinite",rejects([] {
    c::frame(c::positive_chart(c::chart<2,1>([]<class T>(const std::array<T,2>&) {
      return unit<g::Matrix<T,2>>();
    })),{});
  }));
}

void nieh(Suite& s) {
  // T^3=dx^0 wedge dx^1 + 2 dx^2 wedge dx^3. T^3 wedge T^3 has coefficient 4.
  const auto h=[]<class T>(const std::array<T,4>& x) {
    auto a=unit<g::Matrix<T,4>>();
    a[3][1]=x[0];
    a[3][3]=1.+2.*x[2];
    return a;
  };
  const auto flat=c::chart<4,1>(h,c::ParallelFrame{});
  const auto k=c::structure(flat,{.3,-.2,.1,.7});
  auto t=c::nieh_yan(k);
  s.check("nontrivial torsional differential",t.differential-4.,1e-15);
  s.check("curvature term absent in parallel frame",t.curvature_term,0.);
  s.check("torsion norm as wedge",t.torsion_squared-4.,1e-15);
  auto correction=[]<class T>(const std::array<T,4>& x) {
    g::Components<T,4,3> k{};
    k[0][1][2]=1.+x[2]; k[0][2][1]=-k[0][1][2];
    k[1][0][2]=x[3]; k[1][2][0]=k[1][0][2];
    k[2][3][0]=x[0]*x[1]; k[2][0][3]=k[2][3][0];
    k[3][1][3]=x[2]; k[3][3][1]=-k[3][1][3];
    return k;
  };
  const auto curved=c::structure(c::chart<4,1>(h,correction),k.x);
  const auto n=c::nieh_yan(curved);
  s.check("d(theta wedge T)",n.differential-n.value(),2e-15);
  s.require("nonzero contributions",std::abs(n.value())>1e-3 &&
      std::abs(n.torsion_squared)>1e-3 && std::abs(n.curvature_term)>1e-3);
  s.check("Lorentzian first identity",error(curved.first_bianchi),2e-15);
  s.require("nonzero Pontryagin",std::abs(c::pontryagin(curved))>1e-5);
}
}

int main() {
  Suite s; characteristic(s); nieh(s); return s.done();
}

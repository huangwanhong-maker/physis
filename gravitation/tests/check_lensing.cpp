// Checks of thin lenses: closed forms of the point mass and the isothermal sphere, every lens's derivatives against differences and its convergence
// against its mass, the counting of images, and the binary lens by its polynomial against a search on the sky.

#include <algorithm>
#include <cmath>
#include <iterator>

#include <calx/verification/check.hpp>
#include <physis/gravitation/lensing.hpp>

namespace pg = physis::gravitation;

int main() {
  using std::numbers::pi;
  calx::verification::Suite s;
  s.check("a ray grazing the Sun turns by twice its Einstein angle's square over the limb: 1.7512″ (arcsec)", std::pow(pg::einstein_angle(1.98841e30, 1.495978707e11, 1e30, 1e30), 2) / (6.957e8 / 1.495978707e11) * 206264.806 - 1.7512, 2e-4);
  {
    const auto im = pg::images(pg::point_lens(1), 0.3, 0, 3);
    const double p = 0.15 + std::sqrt(1.0225), m = 0.15 - std::sqrt(1.0225);
    s.check("a point mass shows two images, at (u ± √(u² + 4))/2", im.size() == 2 ? std::max(std::fabs(im[0].x - p), std::fabs(im[1].x - m)) : 9, 1e-12);
    s.check("of magnifications that sum to (u² + 2)/(u√(u² + 4)) and differ by one", std::max(std::fabs(im[0].magnification - im[1].magnification - pg::point_magnification(0.3)), std::fabs(im[0].magnification + im[1].magnification - 1)), 1e-11);
    const double y = 0.3;
    s.check("the second late by u√(u² + 4)/2 + ln((√(u² + 4) + u)/(√(u² + 4) − u))", std::fabs(im[1].lateness - im[0].lateness - (0.5 * y * std::sqrt(y * y + 4) + std::log((std::sqrt(y * y + 4) + y) / (std::sqrt(y * y + 4) - y)))), 1e-12);
    s.check("the first a least time, the second a saddle", im[0].kind == pg::Stationary::least && im[1].kind == pg::Stationary::saddle ? 0 : 1, 0);
  }
  {
    const std::vector<std::pair<const char*, pg::ThinLens>> all{{"point mass", pg::point_lens(1.1, 0.1, 0)}, {"isothermal sphere", pg::isothermal_sphere(1.3)}, {"isothermal ellipsoid", pg::isothermal_ellipsoid(1.2, 0.6, 0.4, 0.1, -0.2)}, {"NFW", pg::nfw_lens(0.4, 1.7)}, {"shear", pg::external_shear(0.1, -0.05)}};
    for (const auto& [name, f] : all) {
      double w = 0;
      for (int k = 0; k < 40; k++) {
        const double x = 2.3 * std::cos(1.7 * k + 0.3) * (0.2 + 0.02 * k), y = 2.3 * std::sin(2.9 * k) * (0.2 + 0.02 * k), h = 1e-4;
        const auto b = f(x, y), r = f(x + h, y), l = f(x - h, y), u = f(x, y + h), d = f(x, y - h);
        const double big = 1 + std::fabs(b.xx) + std::fabs(b.yy);
        for (double e : {(r.psi - l.psi) / (2 * h) - b.x, (u.psi - d.psi) / (2 * h) - b.y, (r.x - l.x) / (2 * h) - b.xx, (u.y - d.y) / (2 * h) - b.yy, (u.x - d.x) / (2 * h) - b.xy, (r.y - l.y) / (2 * h) - b.xy}) w = std::max(w, std::fabs(e) / std::pow(big, 2));
      }
      s.check(std::string("the slopes and second derivatives of the ") + name + " are its potential's (central differences)", w, 2e-6);
    }
    const auto e = pg::isothermal_ellipsoid(1.2, 0.6);
    s.check("the ellipsoid's density is that of Kormann and his colleagues", std::fabs(e(0.7, 0.4).convergence() - 1.2 * std::sqrt(0.6) / (2 * std::sqrt(0.36 * 0.49 + 0.16))), 1e-14);
    s.check("and tends to the sphere as it rounds", std::fabs(pg::isothermal_ellipsoid(1.2, 1 - 1e-6)(0.7, 0.4).x - pg::isothermal_sphere(1.2)(0.7, 0.4).x), 1e-6);
    double w = 0;
    for (double x : {0.3, 0.9999999, 1.0, 1.0000001, 4.0}) {  // the mass within is the slope
      double m = 0;
      const int n = 20000;
      for (int i = 0; i < n; i++) { const double r = x * std::pow((i + 0.5) / n, 2); m += pg::nfw_lens(0.4, 1)(r, 0).convergence() * 2 * r * 2 * x * (i + 0.5) / n / n; }
      w = std::max(w, std::fabs(m / (x * pg::nfw_lens(0.4, 1)(x, 0).x) - 1));
    }
    s.check("the NFW halo's slope is its mass within, at its scale too (relative)", w, 1e-6);
  }
  {
    const auto f = pg::together({pg::isothermal_ellipsoid(1, 0.7, 0.3), pg::external_shear(0.03, 0.02)});
    const auto in = pg::images(f, 0.03, 0.02, 2.5), mid = pg::images(f, 0.42, 0.1, 2.5), out = pg::images(f, 1.6, 0.5, 4);
    s.check("an elliptical galaxy shows four images within its diamond, then two, then one", in.size() == 4 && mid.size() == 2 && out.size() == 1 ? 0 : 1 + std::fabs(4.0 - in.size()), 0);
    int least = 0, saddle = 0;
    for (const auto& i : in) { least += i.kind == pg::Stationary::least; saddle += i.kind == pg::Stationary::saddle; }
    s.check("the four alternate: two least, two saddles, the first to arrive the least", least == 2 && saddle == 2 && in[0].kind == pg::Stationary::least ? 0 : 1, 0);
    const auto c = pg::critical_curve(f, 3);
    double w = 0;
    for (std::size_t i = 0; i < c.x.size(); i++) w = std::max(w, std::fabs(f(c.x[i], c.y[i]).determinant()));
    s.check("on its critical curve det A is nought", w, 1e-12);
    s.check("the sphere's is its Einstein ring, and its caustic a point", [&] { const auto r = pg::critical_curve(pg::isothermal_sphere(1.3), 3); double q = 0; for (std::size_t i = 0; i < r.x.size(); i++) q = std::max({q, std::fabs(std::hypot(r.x[i], r.y[i]) - 1.3), std::hypot(r.u[i], r.v[i])}); return q; }(), 1e-12);
    // magnification theorem: the signed magnifications of a quadruple of the singular ellipsoid sum to nearly 2.8 (Dalal 1998: 2 for power laws with shear as it vanishes)
    const auto scaled = [&](double k) { return [f, k](double x, double y) { auto b = f(x, y); b.psi = k * b.psi + 0.5 * (1 - k) * (x * x + y * y); b.x = k * b.x + (1 - k) * x; b.y = k * b.y + (1 - k) * y; b.xx = k * b.xx + 1 - k; b.yy = k * b.yy + 1 - k; b.xy *= k; return b; }; };
    const auto sheet = pg::images(scaled(0.8), 0.03 * 0.8, 0.02 * 0.8, 2.5);
    double q = sheet.size() == 4 ? 0 : 9;
    if (q == 0) for (int i = 0; i < 4; i++) q = std::max({q, std::fabs(sheet[i].x - in[i].x), std::fabs((sheet[i].lateness - sheet[0].lateness) - 0.8 * (in[i].lateness - in[0].lateness)), std::fabs(sheet[i].magnification * 0.64 / in[i].magnification - 1)});
    s.check("a sheet of mass hides in the images: the same places, delays less by as much (Falco, Gorenstein and Shapiro 1985)", q, 1e-9);
  }
  {
    s.check("a small disc is magnified as a point", std::fabs(pg::disc_magnification(0.5, 1e-3) / pg::point_magnification(0.5) - 1), 1e-5);
    s.check("a disc centred on the lens by √(1 + 4/ρ²)", std::fabs(pg::disc_magnification(0, 0.3) - std::sqrt(1 + 4 / 0.09)), 1e-11);
    double m = 0;
    const int n = 2000;
    for (int i = 0; i < n; i++) for (int j = 0; j < 64; j++) { const double r = 0.3 * std::sqrt((i + 0.5) / n), t = 2 * pi * (j + 0.5) / 64; m += pg::point_magnification(std::hypot(0.5 + r * std::cos(t), r * std::sin(t))) / (64.0 * n); }
    s.check("and beside it by its points' mean", std::fabs(pg::disc_magnification(0.5, 0.3) / m - 1), 1e-5);
  }
  {
    const pg::BinaryLens b(0.3, 1.1);
    int three = 0, five = 0, wrong = 0;
    double w = 0;
    for (int k = 0; k < 60; k++) {
      const double x = -0.8 + 1.6 * std::fmod(0.618034 * k, 1), y = 0.7 * std::fmod(0.754878 * k, 1);
      const auto z = b.images(x, y);
      const auto g = pg::images(b.lens(), x, y, 3, 500);
      (z.size() == 5 ? five : three)++;
      if (z.size() != g.size()) { wrong++; continue; }
      double sum = 0;
      for (const auto& i : g) { sum += std::fabs(i.magnification); double near = 9; for (const auto& [p, q] : z) near = std::min(near, std::hypot(p - i.x, q - i.y)); w = std::max(w, near); }
      w = std::max(w, std::fabs(sum / b.magnification(x, y) - 1) * 1e-2);
    }
    s.check("two masses show three images or five, the quintic's and the sky's alike (places that differ in number, of 60)", wrong, 1);
    s.check("at the same places, as bright", w, 1e-8);
    s.check("both kinds met", three > 5 && five > 5 ? 0 : 1, 0);
    s.check("a mass of no partner is a point mass", std::fabs(pg::BinaryLens(1e-12, 1.5).magnification(0.4, 0.3) - pg::point_magnification(0.5)), 1e-6);
    s.check("a disc behind two masses, where no caustic is, shines as its points' mean nearly", std::fabs(b.disc_magnification(1.2, 0.6, 0.05, 1500) / b.magnification(1.2, 0.6) - 1), 3e-3);
    s.check("and behind one, as its edge says", std::fabs(pg::BinaryLens(1e-12, 1.5).disc_magnification(0.2, 0.1, 0.1, 1500) / pg::disc_magnification(std::hypot(0.2, 0.1), 0.1) - 1), 2e-3);
  }
  return s.done();
}

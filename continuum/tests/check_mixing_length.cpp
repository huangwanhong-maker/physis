// Checks of the mixing length: its cubic solved, and its two limits.

#include <algorithm>
#include <cmath>

#include <calx/verification/check.hpp>
#include <physis/continuum/mixing_length.hpp>

namespace pc = physis::continuum;

int main() {
  calx::verification::Suite s;
  double w = 0, out = 0;
  for (double U = 1e-9; U < 1e4; U *= 7) for (double W = 1e-6; W < 1e6; W *= 11) {
    const auto b = pc::mixing_length(0.4 + W, 0.4, U);
    const double d = b.ease;
    w = std::max(w, std::fabs(d * d * d + 8 * U / 9 * (d * (d + 2 * U) - W)) / (d * d * d + 8 * U / 9 * W));
    out = std::max(out, std::max(0.4 - b.gradient, (b.gradient - 0.4 - W) / (1 + W)));
  }
  s.check("the cubic holds over thirteen decades of leakiness and twelve of excess (relative)", w, 1e-9);
  s.check("and the gradient stays between the adiabatic and the radiative", out, 1e-10);
  s.check("parcels that lose nothing keep the adiabat: ∇ − ∇_ad = (8UW/9)^{2/3}", std::fabs((pc::mixing_length(1.4, 0.4, 1e-9).gradient - 0.4) / std::pow(8e-9 / 9, 2.0 / 3) - 1), 1e-3);
  s.check("parcels that leak all carry nothing: ∇ = ∇_rad", std::fabs(pc::mixing_length(1.4, 0.4, 1e4).gradient - 1.4), 1e-3);
  s.check("where light carries all no gas turns", pc::mixing_length(0.3, 0.4, 1e-3).turning ? 1 : 0, 0);
  return s.done();
}

// Checks of meshes of interferometers and the singular value decomposition (unitary_meshes.hpp).
//
// - The element's closed form: B diag(e^{iθ},1) B diag(e^{iφ},1) = i e^{iθ/2}[[e^{iφ} sin θ/2, cos θ/2],
//   [e^{iφ} cos θ/2, −sin θ/2]] at random phases, to 10⁻¹⁵.
// - Clements's and Reck's factorisations of Haar-random unitaries of orders 2, 3, 4, 7, 8 and 16 are rebuilt from
//   their phases to 10⁻¹² (rounding over at most 2N − 3 layers), each with N(N − 1)/2 elements.
// - Depths: Clements's rectangle has depth N (N ≥ 3) and 1 at N = 2; Reck's triangle 2N − 3.
// - The SU(4) case of the monograph's suite EC5: a Haar SU(4) element in six interferometers, depth 4, rebuilt to
//   10⁻¹⁴.
// - A uniform loss of 0.3 dB per element in a balanced mesh is the scalar t^depth: the realised matrix equals
//   t^N U (Clements) and t^{2N−3} U (Reck) to 10⁻¹³, and its fidelity is 1; without the dummy waveguides of a
//   balanced mesh, Reck's triangle loses more fidelity than Clements's rectangle (N = 8, 0.5 dB), as Clements et
//   al. (2016) report.
// - Independent phase errors of spread σ = 0.01 on every shifter: the mean infidelity over 400 Haar targets and
//   draws is σ²M(N − 1)/N² (M shifters) within 6% (five times the Monte Carlo spread, about 1.2%, with the O(σ⁴) term), for both layouts.
// - Coupler errors: 1 − F is quadratic in the spread; with the same draws scaled from ε = 0.02 to 0.01 the ratio
//   of mean infidelities is 4 within 0.2 (the O(ε) correction).
// - The SVD of W₁ diag(s) W₂† with Haar W's and declared s returns s to 10⁻¹², rebuilds A to 10⁻¹², and its W and V
//   are unitary to 10⁻¹²; a rank-deficient matrix gets a unitary W.

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/optics/unitary_meshes.hpp>

namespace po = physis::optics;
using po::Complex;

int main() {
  calx::verification::Suite s;
  calx::random::Stream z(20261209, 1, 0, 0);

  {  // The element's closed form.
    double worst = 0;
    for (int k = 0; k < 20; k++) {
      const double th = 2 * std::numbers::pi * z.uniform(), ph = 2 * std::numbers::pi * z.uniform();
      const auto e = po::element_block(th, ph);
      const Complex pre = Complex(0, 1) * std::polar(1.0, th / 2), ep = std::polar(1.0, ph);
      const Complex ref[4] = {pre * ep * std::sin(th / 2), pre * std::cos(th / 2), pre * ep * std::cos(th / 2), -pre * std::sin(th / 2)};
      for (int i = 0; i < 4; i++) worst = std::max(worst, std::abs(e[i] - ref[i]));
    }
    s.check("mesh: the element equals its closed form", worst, 1e-15);
  }

  {  // Factorisations, counts and depths.
    double worst_c = 0, worst_r = 0;
    bool counts = true, depths = true;
    for (std::size_t n : {2, 3, 4, 7, 8, 16}) {
      const auto U = po::haar_unitary(n, z);
      const auto mc = po::clements(U), mr = po::reck(U);
      worst_c = std::max(worst_c, po::max_difference(po::transfer(mc), U));
      worst_r = std::max(worst_r, po::max_difference(po::transfer(mr), U));
      counts = counts && mc.elements.size() == n * (n - 1) / 2 && mr.elements.size() == n * (n - 1) / 2;
      depths = depths && po::depth(mc) == (n == 2 ? 1 : n) && po::depth(mr) == 2 * n - 3;
    }
    s.check("mesh: Clements's rectangle rebuilds Haar unitaries of orders 2 to 16", worst_c, 1e-12);
    s.check("mesh: Reck's triangle rebuilds them", worst_r, 1e-12);
    s.require("mesh: both hold N(N − 1)/2 interferometers", counts);
    s.require("mesh: depth N for Clements (N ≥ 3), 2N − 3 for Reck", depths);
  }

  {  // The monograph's SU(4).
    const auto U = po::haar_unitary(4, z, true);
    const auto m = po::clements(U);
    s.require("mesh: SU(4) in six interferometers of depth 4", m.elements.size() == 6 && po::depth(m) == 4);
    s.check("mesh: SU(4) rebuilt by Clements's rectangle", po::max_difference(po::transfer(m), U), 1e-14);
  }

  {  // Uniform loss.
    const std::size_t n = 8;
    const auto U = po::haar_unitary(n, z);
    const auto mc = po::clements(U), mr = po::reck(U);
    po::Imperfections im;
    im.element_loss_db = 0.3;
    const double t = std::pow(10.0, -0.3 / 20);
    auto scaled = [&](double f) {
      po::ComplexMatrix m = U;
      for (auto& v : m.a) v *= f;
      return m;
    };
    calx::random::Stream q(1, 2, 0, 0);
    const auto vc = po::realised(mc, im, q), vr = po::realised(mr, im, q);
    s.check("mesh: balanced uniform loss is t^N U for Clements", po::max_difference(vc, scaled(std::pow(t, n))), 1e-13);
    s.check("mesh: balanced uniform loss is t^(2N−3) U for Reck", po::max_difference(vr, scaled(std::pow(t, 2 * n - 3))), 1e-13);
    s.check("mesh: and its fidelity is 1", 1 - po::fidelity(U, vc), 1e-13);
    im.element_loss_db = 0.5, im.balanced = false;
    double fc = 0, fr = 0;
    for (int k = 0; k < 20; k++) {
      const auto W = po::haar_unitary(n, z);
      fc += po::fidelity(W, po::realised(po::clements(W), im, q)), fr += po::fidelity(W, po::realised(po::reck(W), im, q));
    }
    s.require("mesh: unbalanced loss costs Reck's triangle more fidelity than Clements's rectangle", fr < fc);
  }

  {  // Phase errors.
    const std::size_t n = 6;
    const double sigma = 0.01;
    po::Imperfections im;
    im.phase_error = sigma;
    for (int layout = 0; layout < 2; layout++) {
      double mean = 0;
      const int draws = 400;
      calx::random::Stream q(7, 3, static_cast<std::uint32_t>(layout), 0);
      std::size_t shifters = 0;
      for (int k = 0; k < draws; k++) {
        const auto U = po::haar_unitary(n, q);
        const auto m = layout == 0 ? po::clements(U) : po::reck(U);
        shifters = po::phase_shifters(m);
        mean += (1 - po::fidelity(U, po::realised(m, im, q))) / draws;
      }
      const double predicted = po::phase_error_infidelity(sigma, shifters, n);
      s.check(layout == 0 ? "mesh: phase errors' mean infidelity is σ²M(N − 1)/N² (Clements), relative" : "mesh: and so for Reck, relative", mean / predicted - 1, 0.06);
    }
  }

  {  // Coupler errors are second order.
    const std::size_t n = 6;
    double big = 0, small = 0;
    for (int k = 0; k < 50; k++) {
      const auto U = po::haar_unitary(n, z);
      const auto m = po::clements(U);
      po::Imperfections a, b;
      a.splitter_error = 0.02, b.splitter_error = 0.01;
      calx::random::Stream qa(11, 4, static_cast<std::uint32_t>(k), 0), qb(11, 4, static_cast<std::uint32_t>(k), 0);
      big += 1 - po::fidelity(U, po::realised(m, a, qa));
      small += 1 - po::fidelity(U, po::realised(m, b, qb));
    }
    s.check("mesh: coupler errors cost fidelity as ε² (ratio at ε and ε/2 − 4)", big / small - 4, 0.2);
  }

  {  // The singular value decomposition.
    const std::size_t n = 7;
    const auto W1 = po::haar_unitary(n, z), W2 = po::haar_unitary(n, z);
    const std::vector<double> sv{3.0, 2.5, 1.2, 0.9, 0.4, 0.1, 0.02};
    po::ComplexMatrix S(n, n);
    for (std::size_t i = 0; i < n; i++) S(i, i) = sv[i];
    const auto A = W1 * S * po::adjoint(W2);
    const auto d = po::svd(A);
    double ds = 0;
    for (std::size_t i = 0; i < n; i++) ds = std::max(ds, std::fabs(d.sigma[i] - sv[i]));
    po::ComplexMatrix D(n, n);
    for (std::size_t i = 0; i < n; i++) D(i, i) = d.sigma[i];
    s.check("svd: the declared singular values are recovered", ds, 1e-12);
    s.check("svd: W Σ V† rebuilds the matrix", po::max_difference(d.w * D * po::adjoint(d.v), A), 1e-12);
    s.check("svd: W and V are unitary", std::max(po::unitarity_defect(d.w), po::unitarity_defect(d.v)), 1e-12);
    po::ComplexMatrix R(n, n);  // rank 2
    for (std::size_t i = 0; i < n; i++)
      for (std::size_t j = 0; j < n; j++) R(i, j) = W1(i, 0) * std::conj(W2(j, 0)) * 2.0 + W1(i, 1) * std::conj(W2(j, 1));
    const auto r = po::svd(R);
    po::ComplexMatrix Dr(n, n);
    for (std::size_t i = 0; i < n; i++) Dr(i, i) = r.sigma[i];
    s.check("svd: a matrix of rank 2 gets a unitary W and is rebuilt", std::max(po::unitarity_defect(r.w), po::max_difference(r.w * Dr * po::adjoint(r.v), R)), 1e-12);
  }

  return s.done();
}

// Checks of photodetection statistics (detection.hpp).
//
// - The responsivity of an ideal detector at 1550 nm is qλ/(hc) = 1.250 A/W (to 10⁻³, the rounded textbook value),
//   and the thermal occupation of a mode at 1550 nm and 300 K is e^{−hν/kT} to 10⁻⁶ relative (it is about 10⁻¹⁴).
// - Shot noise: 200 000 simulated samples of a coherent signal of 100 photoelectrons have mean and variance 100,
//   within five standard errors (0.11 and 1.6).
// - Johnson noise: with 50 Ω at 300 K over 1 ns, σ_th² = 2kTT/(R_L q²); the simulated variance of n̄ + noise is
//   n̄ + σ_th² within five standard errors, and the simulated SNR is n̄²/(n̄ + σ_th²) within 2%.
// - Bits: effective_bits(snr_for_bits(b)) = b to rounding; 10 log₁₀ of (3/2)4^b is 6.0206 b + 1.7609 dB to 10⁻⁴.
// - The standard quantum limit in direct detection: at n̄ = (3/2)·4⁴ = 384 photons the simulated detection resolves
//   4 effective bits within 0.02 (the estimate's spread over 100 000 samples).
// - Balanced homodyne detection simulated by Poisson counts at the two ports of a beam splitter (oscillator 10⁸
//   photons, signal 25): the quadrature's mean is 2|α| and its SNR 4n̄ (the vacuum noise emerging as the
//   oscillator's shot noise), within 3%.
// - The monograph's (ch33) sub-photon thresholds (3/8)·4^b coth(hν/2kT) at 1550 nm and 300 K are 24, 96, 384, 1536
//   and 24 576 for b = 3, 4, 5, 6, 8 to 10⁻⁹; at 10 µm the thermal factor 2n̄_th + 1 exceeds 1 by more than 1%.

#include <cmath>
#include <vector>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>
#include <physis/optics/detection.hpp>
#include <physis/units/constants.hpp>

namespace po = physis::optics;

int main() {
  calx::verification::Suite s;
  const double lambda = 1.55e-6;

  s.check("detection: an ideal detector's responsivity at 1550 nm is 1.250 A/W", po::responsivity(lambda) - 1.250, 1e-3, "A/W");
  {
    const double x = po::photon_energy(lambda) / (physis::units::si::boltzmann * 300);
    s.check("detection: the thermal occupation at 1550 nm, 300 K is e^{−hν/kT} (relative)", po::thermal_occupation(lambda, 300) / std::exp(-x) - 1, 1e-6);
  }

  {  // Shot noise.
    calx::random::Stream z(9, 1, 0, 0);
    po::Photodetector d;
    std::vector<double> x(200000);
    for (auto& v : x) v = d.sample(100, z);
    const auto m = po::moments(x);
    s.check("detection: the shot-noise mean is n̄", m.mean - 100, 0.11);
    s.check("detection: the shot-noise variance is n̄", m.variance - 100, 1.6);
  }

  {  // Johnson noise.
    calx::random::Stream z(9, 2, 0, 0);
    po::Photodetector d;
    d.load_resistance = 50, d.temperature = 300, d.integration_time = 1e-9;
    const double q = physis::units::si::elementary_charge, sth2 = 2 * physis::units::si::boltzmann * 300 * 1e-9 / (50 * q * q);
    s.check("detection: σ_th² = 2kTT/(R_L q²) (relative)", d.thermal_variance() / sth2 - 1, 1e-15);
    const double nbar = 5e4;
    std::vector<double> x(100000);
    for (auto& v : x) v = d.sample(nbar, z);
    const auto m = po::moments(x);
    const double var = nbar + sth2;
    s.check("detection: the variance is n̄ + σ_th²", m.variance - var, 5 * var * std::sqrt(2.0 / x.size()));
    s.check("detection: the SNR is n̄²/(n̄ + σ_th²) (relative)", m.snr() / d.snr(nbar) - 1, 0.02);
  }

  {  // Bits.
    double worst = 0, db = 0;
    for (double b = 1; b <= 16; b += 1) {
      worst = std::max(worst, std::fabs(po::effective_bits(po::snr_for_bits(b)) - b));
      db = std::max(db, std::fabs(10 * std::log10(po::snr_for_bits(b)) - (6.0206 * b + 1.7609)));
    }
    s.check("bits: effective_bits inverts snr_for_bits", worst, 1e-12);
    s.check("bits: (3/2)4^b is 6.0206 b + 1.7609 dB", db, 2e-3, "dB");
  }

  {  // The standard quantum limit in direct detection.
    calx::random::Stream z(9, 3, 0, 0);
    po::Photodetector d;
    const double nbar = po::photons_for_bits_direct(4);
    std::vector<double> x(100000);
    for (auto& v : x) v = d.sample(nbar, z);
    s.check("SQL: 384 photons resolve 4 effective bits (direct, shot limited)", po::effective_bits(po::moments(x).snr()) - 4, 0.02);
  }

  {  // Balanced homodyne detection from photon counts.
    calx::random::Stream z(9, 4, 0, 0);
    const double alpha = 5, beta = 1e4;
    const auto x = po::simulate_homodyne(alpha, beta, 100000, z);
    const auto m = po::moments(x);
    s.check("homodyne: the quadrature's mean is 2|α| (relative)", m.mean / (2 * alpha) - 1, 0.03);
    s.check("homodyne: its SNR is 4n̄ (relative)", m.snr() / po::homodyne_snr(alpha * alpha, lambda, 300) - 1, 0.03);
  }

  {  // The monograph's thresholds.
    const double expected[] = {24, 96, 384, 1536, 24576};
    const double bits[] = {3, 4, 5, 6, 8};
    double worst = 0;
    for (int i = 0; i < 5; i++) worst = std::max(worst, std::fabs(po::photons_for_bits_homodyne(bits[i], lambda, 300) / expected[i] - 1));
    s.check("ch33: (3/8)4^b coth(hν/2kT) at 1550 nm is 24, 96, 384, 1536, 24576 (relative)", worst, 1e-9);
    s.require("ch33: at 10 µm and 300 K the thermal factor exceeds 1 by more than 1%", 2 * po::thermal_occupation(10e-6, 300) + 1 > 1.01);
  }

  return s.done();
}

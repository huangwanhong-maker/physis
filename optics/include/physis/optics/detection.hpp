// The statistics of photodetection: shot noise, thermal noise and dark counts, the signal-to-noise ratio, the bits a
// detection resolves, and the least optical energy per sample that a given precision needs (the standard quantum
// limit of a coherent state), in closed form and by simulation.
//
// Light of power P and wavelength λ (photon energy hν = hc/λ) falling for a time T on a detector of quantum
// efficiency η yields photoelectrons whose number is Poisson with mean n̄ = ηPT/(hν) when the light is in a coherent
// state (a laser well above threshold; Mandel and Wolf 1995, Optical Coherence and Quantum Optics, §12.10); the
// responsivity is R = ηqλ/(hc) A/W. A load resistance R_L at temperature T_K adds Johnson noise of current spectral
// density 4k_BT_K/R_L (Nyquist 1928); integrated and dumped over T, whose equivalent noise bandwidth is 1/(2T), it
// adds σ_th² = 2k_BT_K T/(R_L q²) electrons² of Gaussian noise. A dark current I_d adds Poisson counts of mean I_dT/q.
//
// The signal-to-noise ratio of direct detection is SNR = n̄²/(n̄ + n̄_d + σ_th²), and n̄ when shot noise alone limits
// it. Balanced homodyne detection of a coherent state |α⟩ against a strong local oscillator measures the quadrature
// X = a + a† with mean 2|α| and variance 2n̄_th + 1, n̄_th = 1/(e^{hν/k_BT} − 1) the thermal occupation of the mode,
// so SNR = 4n̄/(2n̄_th + 1) (the vacuum's unit variance is the local oscillator's shot noise; the simulation below
// derives it from Poisson counts at the two ports of a balanced beam splitter).
//
// Bits. An analogue-to-digital converter of b effective bits driven by a full-scale sinusoid has
// SNR = (3/2)·2^{2b}, that is 6.02 b + 1.76 dB (Walden 1999, IEEE J. Sel. Areas Commun. 17, 539–550): so a detection
// at a given SNR resolves b = ½ log₂(2 SNR/3) effective bits by that convention; Shannon's ½ log₂(1 + SNR) bits per
// real sample is given beside it. The least mean photon number for b bits is then n̄ = (3/2)·4^b (direct, shot
// limited) and n̄ = (3/8)·4^b·coth(hν/2k_BT) (homodyne), the second the monograph's (ch33) bound; the optical energy
// per sample is n̄hν/η.
//
// Limits: coherent light (thermal or squeezed light change the statistics); a white, flat-band detector; the
// integrate-and-dump bandwidth; no amplifier noise figure, avalanche gain or 1/f noise; the local oscillator's power
// is free.
//
// Checks: tests/check_detection.cpp.
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <calx/random/stream.hpp>

#include <physis/units/constants.hpp>

namespace physis::optics {

inline double photon_energy(double wavelength) { return physis::units::si::planck * physis::units::si::speed_of_light / wavelength; }
inline double responsivity(double wavelength, double quantum_efficiency = 1) { return quantum_efficiency * physis::units::si::elementary_charge / photon_energy(wavelength); }
// The thermal occupation of a mode at the wavelength and temperature.
inline double thermal_occupation(double wavelength, double temperature) {
  return 1 / std::expm1(photon_energy(wavelength) / (physis::units::si::boltzmann * temperature));
}

struct Photodetector {
  double wavelength = 1.55e-6;     // m
  double quantum_efficiency = 1;   // η
  double integration_time = 1e-9;  // s: integrate and dump
  double load_resistance = 0;      // Ω: 0 for none (no Johnson noise)
  double temperature = 300;        // K
  double dark_current = 0;         // A

  double mean_electrons(double optical_power) const { return quantum_efficiency * optical_power * integration_time / photon_energy(wavelength); }
  double thermal_variance() const {
    if (load_resistance <= 0) return 0;
    const double q = physis::units::si::elementary_charge;
    return 2 * physis::units::si::boltzmann * temperature * integration_time / (load_resistance * q * q);
  }
  double dark_electrons() const { return dark_current * integration_time / physis::units::si::elementary_charge; }
  // SNR = n̄²/(n̄ + n̄_d + σ_th²) at a mean of n̄ photoelectrons.
  double snr(double electrons) const { return electrons * electrons / (electrons + dark_electrons() + thermal_variance()); }
  // One sample's photoelectron count with its noise, drawn from the stream.
  double sample(double electrons, calx::random::Stream& z) const {
    double n = static_cast<double>(z.poisson(electrons));
    if (dark_current > 0) n += static_cast<double>(z.poisson(dark_electrons()));
    const double v = thermal_variance();
    if (v > 0) n += std::sqrt(v) * z.normal();
    return n;
  }
};

// The SNR of balanced homodyne detection of a coherent state of mean photon number n̄ in a mode at temperature T.
inline double homodyne_snr(double photons, double wavelength, double temperature) {
  return 4 * photons / (2 * thermal_occupation(wavelength, temperature) + 1);
}

// Effective bits at an SNR (full-scale sinusoid convention), its inverse, and Shannon's bits per real sample.
inline double effective_bits(double snr) { return 0.5 * std::log2(2 * snr / 3); }
inline double snr_for_bits(double bits) { return 1.5 * std::exp2(2 * bits); }
inline double shannon_bits(double snr) { return 0.5 * std::log2(1 + snr); }

// The least mean photon number, and optical energy per sample, for b effective bits.
inline double photons_for_bits_direct(double bits) { return snr_for_bits(bits); }
inline double photons_for_bits_homodyne(double bits, double wavelength, double temperature) {
  return snr_for_bits(bits) * (2 * thermal_occupation(wavelength, temperature) + 1) / 4;
}
inline double energy_for_bits_direct(double bits, double wavelength, double quantum_efficiency = 1) {
  return photons_for_bits_direct(bits) * photon_energy(wavelength) / quantum_efficiency;
}
inline double energy_for_bits_homodyne(double bits, double wavelength, double temperature, double quantum_efficiency = 1) {
  return photons_for_bits_homodyne(bits, wavelength, temperature) * photon_energy(wavelength) / quantum_efficiency;
}

// The sample mean and variance.
struct SampleMoments {
  double mean = 0, variance = 0;
  double snr() const { return mean * mean / variance; }
};
inline SampleMoments moments(const std::vector<double>& x) {
  if (x.size() < 2) throw std::invalid_argument("physis::optics::moments: two samples or more");
  double m = 0;
  for (double v : x) m += v;
  m /= static_cast<double>(x.size());
  double s = 0;
  for (double v : x) s += (v - m) * (v - m);
  return {m, s / static_cast<double>(x.size() - 1)};
}

// Balanced homodyne detection simulated by photon counting: a coherent signal of amplitude α (real, in phase with
// the oscillator) and an oscillator of amplitude β meet on a 50:50 beam splitter, whose outputs are coherent states
// of amplitudes (β ± α)/√2 and so give Poisson counts; the difference divided by β estimates the quadrature X.
inline std::vector<double> simulate_homodyne(double alpha, double beta, std::size_t samples, calx::random::Stream& z) {
  std::vector<double> x(samples);
  const double m1 = 0.5 * (beta + alpha) * (beta + alpha), m2 = 0.5 * (beta - alpha) * (beta - alpha);
  for (auto& v : x) v = (static_cast<double>(z.poisson(m1)) - static_cast<double>(z.poisson(m2))) / beta;
  return x;
}

}  // namespace physis::optics

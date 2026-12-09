// Checks of magnetisation dynamics (magnetisation.hpp).
//
// - Norm: |m| = 1 to 1e-12 after 2·10⁵ steps with damping, spin-transfer torque and a thermal field.
// - Larmor: with α = 0 in an isotropic field the step is an exact rotation: m(T) is the rotation by γBT (1e-10).
// - Kittel: a thin film (N = (0, 0, 1)) with an in-plane field precesses at γ √(B (B + μ₀M_s)), measured from the
//   zero crossings of m_z over 40 periods (relative 1e-4: the step's phase error is O((ωΔt)²) ≈ 4e-6 and the
//   amplitude's nonlinear shift O(θ²) ≈ 1e-5).
// - Relaxation: in a fixed field along z the polar angle follows tan(θ/2) = tan(θ₀/2) e^{−αγBt/(1+α²)} (1e-6).
// - Energy: without spin-transfer torque the energy of an anisotropic magnet in an oblique field never rises over a
//   step, and its fall equals the integrated dissipation α γ M_s V |m × B|² / (1 + α²): within 1e-6 at Δt = 50 fs,
//   the discrepancy falling at second order (2 ± 0.2) from 100 fs, as the scheme and the trapezoidal rule do.
// - Astroid: the field at 30° and 45° to the easy axis at which the dynamics (α = 1, relaxed for 400/(γB_K))
//   switch the magnet, found by bisection, is Stoner and Wohlfarth's (cos^{2/3}ψ + sin^{2/3}ψ)^{−3/2}
//   (relative 3e-3, the bottleneck of the saddle-node bounding the bisection).
// - Spin torque: at 0.95 a_c the magnet stays, at 1.05 a_c it switches; at 2 a_c the time from θ₀ = 0.01 to the
//   equator is the closed form stt_switching_time() (relative 1e-4).
// - Néel–Brown: the exact first-passage time tends to Brown's asymptote, σ(T/T_Brown − 1) changing by less than
//   15% between σ = 20 and σ = 40 (an O(1/σ) correction) and T/T_Brown within 4% of 1 at σ = 40; at σ = 4 the
//   biased forms: with no barrier the first-passage time from x = 1 to 0 is free rotational diffusion's
//   2τ_N ln 2 (to 1e-9), the equilibrium mean in a field is Langevin's coth ξ − 1/ξ (to 1e-9), and at h = 0 the
//   five-argument form agrees with the two-argument one (to 1e-9);
//   stochastic LLG's mean first-passage time to the equator over 400 runs agrees with it within 3 standard errors
//   and the step's weak error (2%).
// - Spin waves (steps of chain_stable_step()): a ring of 64 cells in a mode of wavenumber k precesses at the discrete dispersion
//   γ (B + 2 B_ex (1 − cos ka)) (relative 1e-4), whose exchange part is Herring and Kittel's (2A/M_s)k² times
//   1 − (ka)²/12 + (ka)⁴/360 (to (ka)⁶/10⁴).
// - Decay: the exact decay length 1/|Im k| of ω(1 + iα) = ω₀(k) is v_g/(αω) within 1% at α = 0.01; a wave driven at
//   one end of a chain of 400 cells with α = 0.05, switched on smoothly and read by lock-in, decays along it over
//   that length (relative 2e-3: what the far end reflects is e^{−5} of the amplitude read).
// - Thiele: the profile of Belavin and Polyakov has Q = −1 and D = 4π (in units M_s t/γ) by quadrature (to
//   1e-6 after the analytic tail beyond r_max); a texture moved by RK4 under a uniform force travels at the closed
//   form velocity, with Hall angle atan(1/α) for that profile, whose Q is −1 (1e-12).

#include <physis/electromagnetism/magnetisation.hpp>

#include <calx/random/stream.hpp>
#include <calx/verification/check.hpp>

#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

using namespace physis::electromagnetism;

int main() {
  calx::verification::Suite s;
  const double pi = std::numbers::pi;
  const double gamma = si::electron_gyromagnetic_ratio;

  // Norm.
  {
    Macrospin p;
    p.anisotropy_field = 0.1, p.damping = 0.05, p.applied_field = {0.02, 0, 0.01};
    p.polariser = normalised({1, 1, -1}), p.damping_like = 0.01, p.field_like = 0.003, p.temperature = 300, p.volume = 2e-24;
    calx::random::Stream rng(11, 1, 0, 0);
    Vec3 m = normalised({0.3, 0.1, 1});
    double worst = 0;
    const double dt = 1e-13;
    for (int k = 0; k < 200000; k++) {
      step(p, m, dt, &rng);
      worst = std::max(worst, std::fabs(norm(m) - 1));
    }
    s.check("norm: |m| − 1 after 2e5 noisy steps with torques", worst, 1e-12);
  }
  // Larmor.
  {
    Macrospin p;
    p.damping = 0, p.applied_field = {0, 0, 0.5};
    Vec3 m = normalised({1, 0, 0.5});
    const Vec3 m0 = m;
    const double dt = 1e-12;
    const int n = 10000;
    for (int k = 0; k < n; k++) step(p, m, dt);
    const Vec3 exact = rotate(m0, Vec3{0, 0, gamma * 0.5 * n * dt});
    s.check("Larmor: m(T) against the rotation by γBT", norm(m - exact), 1e-10);
  }
  // Kittel.
  {
    Macrospin p;
    p.damping = 0, p.saturation_magnetisation = 8e5, p.demagnetising = {0, 0, 1}, p.applied_field = {0.05, 0, 0};
    const double mu0ms = si::vacuum_permeability * p.saturation_magnetisation;
    const double omega = kittel_frequency(gamma, 0.05, 0, mu0ms, p.demagnetising, 0);
    s.check("Kittel: the closed form for a film is γ√(B(B + μ₀Ms))", omega / (gamma * std::sqrt(0.05 * (0.05 + mu0ms))) - 1, 1e-14);
    const double period = 2 * pi / omega, dt = period / 400;
    Vec3 m = normalised({1, 0.0, 0.003});
    double t = 0, first = -1, last = -1;
    int crossings = 0;
    double prev = m[2];
    while (crossings < 81) {
      step(p, m, dt);
      t += dt;
      if ((prev < 0) != (m[2] < 0)) {
        const double tc = t - dt * m[2] / (m[2] - prev);
        if (first < 0) first = tc;
        last = tc, crossings++;
      }
      prev = m[2];
    }
    const double measured = 2 * pi * 40 / (last - first);
    s.check("Kittel: measured film precession against γ√(B(B + μ₀Ms))", measured / omega - 1, 1e-4);
  }
  // Relaxation.
  {
    Macrospin p;
    p.damping = 0.1, p.applied_field = {0, 0, 0.2};
    const double th0 = 2.5;
    Vec3 m{std::sin(th0), 0, std::cos(th0)};
    const double dt = 2e-13;
    const int n = 20000;
    for (int k = 0; k < n; k++) step(p, m, dt);
    const double th = std::acos(m[2]), exact = damped_polar_angle(th0, gamma, 0.1, 0.2, n * dt);
    s.check("relaxation: θ(t) against tan(θ/2) = tan(θ₀/2) e^{−αγBt/(1+α²)}", th - exact, 1e-6, "rad");
  }
  // Energy.
  {
    Macrospin p;
    p.damping = 0.02, p.anisotropy_field = 0.08, p.easy_axis = normalised({0.2, 0, 1}), p.demagnetising = {0.1, 0.3, 0.6};
    p.saturation_magnetisation = 5e5, p.applied_field = {0.03, -0.02, -0.05};
    auto power = [&](const Vec3& v) {
      const Vec3 c = cross(v, effective_field(p, v));
      return p.damping * p.gyromagnetic_ratio * p.saturation_magnetisation * p.volume * dot(c, c) / (1 + p.damping * p.damping);
    };
    // The balance's discrepancy over 4 ns at steps Δt and Δt/2, with the largest rise of the energy over a step.
    auto balance = [&](double dt, double& rise) {
      Vec3 m = normalised({0.5, 0.5, 0.7});
      const double e0 = energy(p, m);
      double dissipated = 0, prev = e0;
      rise = -1e300;
      const int n = static_cast<int>(std::llround(4e-9 / dt));
      for (int k = 0; k < n; k++) {
        const double before = power(m);
        step(p, m, dt);
        dissipated += 0.5 * dt * (before + power(m));
        const double e = energy(p, m);
        rise = std::max(rise, (e - prev) / std::fabs(e0));
        prev = e;
      }
      return (e0 - prev) / dissipated - 1;
    };
    double r1 = 0, r2 = 0;
    const double d1 = balance(1e-13, r1), d2 = balance(5e-14, r2);
    s.require("energy: never rises over a step under damping", std::max(r1, r2) <= 1e-15);
    s.check("energy: its fall equals the integrated α γ Ms V |m×B|²/(1+α²) at Δt/2", d2, 1e-6);
    s.check("energy: the balance's discrepancy falls at second order in Δt", calx::verification::order(std::fabs(d1), std::fabs(d2)) - 2, 0.2);
  }
  // Astroid.
  for (double psi_deg : {30.0, 45.0}) {
    const double psi = psi_deg * pi / 180;
    Macrospin p;
    p.damping = 1, p.anisotropy_field = 0.1;
    const double bk = p.anisotropy_field, dt = 0.02 / (gamma * bk);
    auto switches = [&](double h) {
      Macrospin q = p;
      q.applied_field = {h * bk * std::sin(psi), 0, -h * bk * std::cos(psi)};
      Vec3 m{0, 0, 1};
      for (int k = 0; k < 20000; k++) step(q, m, dt);
      return m[2] < 0;
    };
    double lo = 0.3, hi = 1.2;
    for (int it = 0; it < 30; it++) {
      const double mid = 0.5 * (lo + hi);
      (switches(mid) ? hi : lo) = mid;
    }
    s.check("astroid: switching field at " + std::to_string(int(psi_deg)) + "° against (cos^{2/3}ψ + sin^{2/3}ψ)^{−3/2}",
            0.5 * (lo + hi) / stoner_wohlfarth_switching_field(psi) - 1, 3e-3);
  }
  // Spin torque.
  {
    Macrospin p;
    p.damping = 0.02, p.anisotropy_field = 0.2, p.polariser = {0, 0, -1};
    const double ac = stt_critical_field(p.damping, p.anisotropy_field), dt = 0.01 / (gamma * p.anisotropy_field);
    auto final_mz = [&](double a, int steps) {
      Macrospin q = p;
      q.damping_like = a;
      Vec3 m{std::sin(0.05), 0, std::cos(0.05)};
      for (int k = 0; k < steps; k++) step(q, m, dt);
      return m[2];
    };
    s.require("spin torque: at 0.95 a_c the magnet stays", final_mz(0.95 * ac, 200000) > 0.99);
    s.require("spin torque: at 1.05 a_c it switches", final_mz(1.05 * ac, 200000) < -0.99);
    Macrospin q = p;
    q.damping_like = 2 * ac;
    const double th0 = 0.01;
    Vec3 m{std::sin(th0), 0, std::cos(th0)};
    const double fine = 0.002 / (gamma * p.anisotropy_field);
    double t = 0, prev = m[2];
    while (true) {
      step(q, m, fine);
      t += fine;
      if (m[2] <= 0) {
        t -= fine * m[2] / (m[2] - prev);
        break;
      }
      prev = m[2];
    }
    const double exact = stt_switching_time(gamma, p.damping, p.anisotropy_field, 2 * ac, th0, pi / 2);
    s.check("spin torque: time to the equator at 2a_c against the closed form", t / exact - 1, 1e-4);
  }
  // Néel–Brown.
  {
    const double r20 = axial_first_passage_time(20, 1) / brown_escape_time(20, 1), r40 = axial_first_passage_time(40, 1) / brown_escape_time(40, 1);
    s.check("Néel–Brown: σ(T/T_Brown − 1) nearly constant from σ = 20 to 40 (an O(1/σ) correction)", (40 * (r40 - 1)) / (20 * (r20 - 1)) - 1, 0.15);
    s.check("Néel–Brown: exact first passage within 4% of Brown's asymptote at σ = 40", r40 - 1, 0.04);
    Macrospin p;
    p.damping = 1, p.anisotropy_field = 0.1, p.saturation_magnetisation = 1e6, p.temperature = 300;
    const double sigma = 4;
    p.volume = sigma * physis::units::si::boltzmann * p.temperature / p.anisotropy_constant();
    const double tn = neel_time(p), exact = axial_first_passage_time(sigma, tn);
    const double dt = 0.005 / (gamma * p.anisotropy_field);
    calx::random::Stream rng(2026, 7, 0, 0);
    const int runs = 400;
    double sum = 0, sum2 = 0;
    for (int r = 0; r < runs; r++) {
      Vec3 m{0, 0, 1};
      double t = 0;
      while (m[2] > 0) step(p, m, dt, &rng), t += dt;
      sum += t, sum2 += t * t;
    }
    const double mean = sum / runs, se = std::sqrt((sum2 / runs - mean * mean) / runs);
    s.check("Néel–Brown: stochastic LLG's mean first passage against the exact quadrature (σ = 4)", (mean - exact) / exact,
            3 * se / exact + 0.02);
  }
  // Spin waves.
  {
    SpinChain c;
    c.cells = 64, c.cell_size = 2e-9, c.exchange_stiffness = 1.3e-11, c.periodic = true;
    c.material.damping = 0, c.material.saturation_magnetisation = 8e5, c.material.applied_field = {0, 0, 0.1};
    c.material.volume = 8e-27;
    const double k = 2 * pi * 4 / (64 * c.cell_size), amp = 1e-3;
    std::vector<Vec3> m(c.cells);
    for (std::size_t i = 0; i < c.cells; i++) m[i] = normalised({amp * std::cos(k * i * c.cell_size), amp * std::sin(k * i * c.cell_size), 1});
    const double w = chain_dispersion(c, 0.1, k), dt = chain_stable_step(c, 0.1);
    double t = 0, first = -1, last = -1, prev = m[0][0];
    int crossings = 0;
    while (crossings < 41) {
      step(c, m, dt);
      t += dt;
      if ((prev < 0) != (m[0][0] < 0)) {
        const double tc = t - dt * m[0][0] / (m[0][0] - prev);
        if (first < 0) first = tc;
        last = tc, crossings++;
      }
      prev = m[0][0];
    }
    s.check("spin waves: ring mode frequency against γ(B + 2B_ex(1 − cos ka))", 2 * pi * 20 / (last - first) / w - 1, 1e-4);
    const double cont = exchange_dispersion(gamma, 0.1, 0, c.exchange_stiffness, 8e5, k);
    const double ka = k * c.cell_size;
    s.check("spin waves: discrete dispersion is Herring–Kittel's less (ka)²/12 − (ka)⁴/360 of its exchange part", (cont - w) / (cont - gamma * 0.1) - ka * ka / 12 + ka * ka * ka * ka / 360, std::pow(ka, 6) / 10000);
  }
  // Decay along a damped chain.
  {
    SpinChain c;
    c.cells = 400, c.cell_size = 2e-9, c.exchange_stiffness = 1.3e-11;
    c.material.damping = 0.01, c.material.saturation_magnetisation = 8e5, c.material.applied_field = {0, 0, 0.1}, c.material.volume = 8e-27;
    const double kdrive = 0.35 / c.cell_size;
    const double w = chain_dispersion(c, 0.1, kdrive);
    s.check("decay: the exact length is close to v_g/(αω) for α = 0.01",
            chain_decay_length(c, 0.1, w) / (chain_group_velocity(c, kdrive) / (c.material.damping * w)) - 1, 0.01);
    // The simulated chain is damped more (α = 0.05, a length of about 100 cells), so that what returns from the far
    // end after 2 × 260 cells is below 1% of the amplitude read over cells 20 to 140.
    c.material.damping = 0.05;
    const double L = chain_decay_length(c, 0.1, w);
    std::vector<Vec3> m(c.cells, Vec3{0, 0, 1});
    c.drive.assign(c.cells, Vec3{0, 0, 0});
    const double dt = chain_stable_step(c, 0.1), b1 = 1e-4;
    // The drive is switched on smoothly over ten periods, so that it excites no mode but its own (a sudden start leaves
    // the slowly damped uniform mode ringing for nanoseconds), and each cell's amplitude is its lock-in component at ω
    // over eight periods.
    std::vector<std::complex<double>> lock(c.cells, 0.0);
    double t = 0;
    const double ramp = 10 * 2 * pi / w, settle = ramp + 3 * c.cells * c.cell_size / chain_group_velocity(c, kdrive);
    while (t < settle + 8 * 2 * pi / w) {
      const double env = t < ramp ? std::pow(std::sin(0.5 * pi * t / ramp), 2) : 1.0;
      c.drive[0] = {env * b1 * std::cos(w * t), env * b1 * std::sin(w * t), 0};
      step(c, m, dt);
      t += dt;
      if (t > settle)
        for (std::size_t i = 0; i < c.cells; i++) lock[i] += std::complex<double>(m[i][0], m[i][1]) * std::exp(std::complex<double>(0, -w * t));
    }
    std::vector<double> peak(c.cells);
    for (std::size_t i = 0; i < c.cells; i++) peak[i] = std::abs(lock[i]);
    // The least-squares slope of the logarithm of the amplitude over cells 20 to 140.
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int n = 0;
    for (std::size_t i = 20; i <= 140; i++) {
      const double x = i * c.cell_size, y = std::log(peak[i]);
      sx += x, sy += y, sxx += x * x, sxy += x * y, n++;
    }
    const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    s.check("decay: driven wave's decay length against 1/|Im k| of ω(1 + iα) = ω₀(k)", (-1 / slope) / L - 1, 2e-3);
  }
  // Thiele.
  {
    const double R = 1.0, rmax = 1e4;
    auto th = [R](double r) { return 2 * std::atan(R / r); };
    auto dth = [R](double r) { return -2 * R / (R * R + r * r); };
    // Analytic tails beyond r_max: for the charge (1/2)(1 − cos θ(r_max)) is the rest of the integral... the integral of
    // (1/2) sin θ θ' from r_max to ∞ is −(1/2)(1 − cos θ(r_max)); for the dissipation π ∫ 8R² r/(R²+r²)² dr = 4πR²/(R²+r_max²).
    const double q = axisymmetric_charge(th, dth, rmax) - 0.5 * (1 - std::cos(th(rmax)));
    const double d = axisymmetric_dissipation(th, dth, rmax) + 4 * pi * R * R / (R * R + rmax * rmax);
    s.check("Thiele: Belavin–Polyakov charge Q = −1 by quadrature", q + 1, 1e-6);
    s.check("Thiele: Belavin–Polyakov dissipation D = 4π (units Ms t/γ) by quadrature", d / (4 * pi) - 1, 1e-6);
    const double ms = 1e6, tf = 1e-9, alpha = 0.1;
    const double G = gyrocoupling(-1, ms, tf, gamma), aD = alpha * 4 * pi * ms * tf / gamma;
    ThieleTexture tex{G, aD};
    const double F = 1e-12;
    for (int k = 0; k < 1000; k++) tex.step([F](double, double, double) { return std::array<double, 2>{F, 0}; }, 1e-12);
    const auto v = thiele_velocity(G, aD, {F, 0});
    s.check("Thiele: RK4 travel under a uniform force against the closed-form velocity",
            std::hypot(tex.position[0] - v[0] * 1e-9, tex.position[1] - v[1] * 1e-9) / std::hypot(v[0], v[1]) / 1e-9, 1e-12);
    s.check("Thiele: Hall angle of the Belavin–Polyakov skyrmion is atan(1/α) (Q = −1)", std::atan2(v[1], v[0]) - std::atan(1 / alpha), 1e-12, "rad");
  }
  // Biased Néel–Brown forms.
  {
    s.check("Néel–Brown biased: free rotational diffusion, T(1 → 0) = 2τ_N ln 2", axial_first_passage_time(1e-12, 0, 1, 1, 0) / (2 * std::log(2.0)) - 1, 1e-9);
    const double xi = 3, sg = 1e-10, lang = 1 / std::tanh(xi) - 1 / xi;
    s.check("Néel–Brown biased: no anisotropy, ⟨x⟩ is Langevin's coth ξ − 1/ξ", axial_mean(sg, xi / (2 * sg)) / lang - 1, 1e-9);
    s.check("Néel–Brown biased: at h = 0 the general first-passage time is the special one", axial_first_passage_time(6, 0, 1, 1, 0) / axial_first_passage_time(6, 1) - 1, 1e-9);
  }
  return s.done();
}

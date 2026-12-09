# optics: Light, Its Propagation and Its Detection

*Status: draft ([decision 0030](../development/decisions/0030-the-laws-beneath-every-family-of-physical-computing.md), proposed): meshes of interferometers, scalar propagation in free space and in a fibre, and photodetection.* Polarisation, broadband and incoherent light, resonators and the Lugiato–Lefever equation are planned.

## 1. Purpose

Light as a field: its passage through meshes of interferometers, its propagation in free space and in a fibre, and its detection with the noise that limits what a detection resolves. These are the laws beneath the photonic family of physical computing, and the same propagation serves the domains of the Earth for radiation. A device's quantisation, thermal crosstalk and layout are the physical-computing domain's; the laws they rest on are here.

## 2. Concepts

- **A mesh of interferometers.** A Mach–Zehnder element on two adjacent modes is a phase shifter φ, a 50:50 coupler, a phase shifter θ and a second coupler, E(θ, φ) = B diag(e^{iθ}, 1) B diag(e^{iφ}, 1) with B = (1/√2)[[1, i], [i, 1]]: θ sets the splitting and φ the relative phase. A mesh is a list of elements in the order light meets them, followed by a screen of output phases, and its transfer matrix is U = D E_K ⋯ E_1. Any unitary of N modes is realised by N(N − 1)/2 elements: Reck et al. (1994) null the entries below the diagonal row by row, in a triangle of depth 2N − 3; Clements et al. (2016) null the anti-diagonals in turn, in a rectangle of depth N. The block identities are solved here in closed form for the convention above, not copied from the paper, whose element is written differently.
- **Any matrix.** The singular value decomposition A = W Σ V†, by Hestenes's one-sided Jacobi method, realises a matrix as mesh(V†), a column of attenuators σ_j/σ_max and mesh(W), the gain σ_max applied outside (Miller 2013).
- **Non-idealities** are each switchable: a coupler's splitting angle and a shifter's phase drawn about their settings, and an insertion loss per element; a balanced mesh gives idle positions the same loss, so that a uniform loss is the scalar t^depth exactly. The fidelity of a realised V to its target U is F = |tr(U†V)|² / (N tr(V†V)). For independent phase errors of spread σ on M shifters, E[1 − F] = σ² M (N − 1)/N² + O(σ⁴) whatever the target and the layout.
- **Propagation over z** (Goodman 2005, §3.10, §4.2). The angular spectrum advances each plane wave by e^{i k_z z}, k_z = √(k² − k_x² − k_y²), evanescent where k_x² + k_y² > k²; it is exact for the Helmholtz equation, for the band-limited field the samples represent. Fresnel's transfer function is the paraxial approximation, and its phase differs from the angular spectrum's by at most (πz/4λ) ρ⁴/(1 − ρ²) at ρ = λ|f|. The far field is the aperture's transform, by exact integrals over the sampled cells. A thin lens multiplies by e^{−ik(x² + y²)/(2f)}; two Fourier planes make the 4f system, with a pupil between them. The window is periodic, and its width is the caller's choice.
- **Pulses in a fibre** (Agrawal 2013, ch. 2–5) obey ∂A/∂z = −i(β₂/2) ∂²A/∂T² + iγ|A|²A, stepped by the symmetric split step: second order in dz and exactly unitary.
- **Photodetection** (Mandel and Wolf 1995, §12.10). Coherent light yields Poisson photoelectrons of mean n̄ = ηPT/(hν); a load adds Johnson noise (Nyquist 1928) and a dark current Poisson counts. Direct detection has SNR = n̄²/(n̄ + n̄_d + σ_th²). Balanced homodyne detection measures a quadrature with SNR = 4n̄/(2n̄_th + 1), the vacuum's unit variance appearing as the local oscillator's shot noise. A detection at a given SNR resolves b = ½ log₂(2 SNR/3) effective bits (Walden 1999); Shannon's ½ log₂(1 + SNR) is given beside it. The least mean photon number for b bits is (3/2)·4^b in direct detection and (3/8)·4^b coth(hν/2k_BT) in homodyne detection.

## 3. Content

| Header | Content |
|---|---|
| `unitary_meshes.hpp` | `Complex`, `ComplexMatrix`, `adjoint`, `apply`, `max_difference`, `frobenius`, `unitarity_defect`, `fidelity`, `haar_unitary`; `Interferometer`, `ElementRealisation`, `element_block`, `factor_diagonal_left`; `Mesh` (`layers`, `depth`, `transfer_with`, `transfer`), `reck`, `clements`; `Imperfections`, `realised`, `phase_shifters`, `phase_error_infidelity`; `SingularValueDecomposition`, `svd` (one-sided Jacobi; provisional, to move to calx's `linalg`) |
| `propagation.hpp` | `Field`, `transform_frequencies`, `positions`; `angular_spectrum`, `fresnel`, `fresnel_phase_error`, `fresnel_phase_bound`; `thin_lens`, `fourier_plane`, `fourier_plane_spacing`, `four_f`, `far_field`; `power`, `second_moment`; `Grid2` with the two-dimensional forms, `fourier_plane_grid`; `Fibre`, `split_step`, `soliton_peak_power` |
| `detection.hpp` | `photon_energy`, `responsivity`, `thermal_occupation`; `Photodetector` (`mean_electrons`, `thermal_variance`, `dark_electrons`, `snr`, `sample`), `homodyne_snr`; `effective_bits`, `snr_for_bits`, `shannon_bits`; `photons_for_bits_direct`, `photons_for_bits_homodyne`, `energy_for_bits_direct`, `energy_for_bits_homodyne`; `SampleMoments`, `moments`, `simulate_homodyne` |

## 4. Checks

`tests/check_unitary_meshes.cpp` (18): the element's closed form; Clements's and Reck's factorisations of Haar-random unitaries of orders 2 to 16 rebuilt from their phases to 10⁻¹², each with N(N − 1)/2 elements; their depths N and 2N − 3; an SU(4) element of the monograph's suite EC5 in six interferometers of depth 4; a uniform loss in a balanced mesh as the scalar t^depth, and Reck's unbalanced triangle losing more fidelity than Clements's rectangle, as Clements et al. report; the mean infidelity of phase errors against σ²M(N − 1)/N² for both layouts; coupler errors quadratic in their spread; the SVD of a matrix with declared singular values, and a unitary W for a matrix of deficient rank.

`tests/check_propagation.cpp` (22): a slit's far field, its zeros and first side lobe; a Gaussian beam's variance under the angular spectrum against an independent quadrature over its spectrum, the paraxial law w(z), and its power kept, in one and two dimensions; an evanescent mode's decay; Talbot's revival and its half-period shift; Fresnel's phase within its bound of the angular spectrum's; a thin lens's waist with the spherical aberration that exact propagation meets; the 4f system's image −i u(−x) and −u(−x, −y), and a pupil passing only the zeroth order; the fundamental soliton kept over five dispersion lengths at second order with its energy, and a Gaussian pulse broadening as T₀√(1 + (z/L_D)²).

`tests/check_detection.cpp` (14): an ideal detector's responsivity at 1550 nm and the thermal occupation of the mode; shot noise and Johnson noise in 200 000 simulated samples; effective bits and the 6.02 b + 1.76 dB rule; the standard quantum limit of direct detection at 4 bits; balanced homodyne detection simulated by Poisson counts at a beam splitter's two ports, its mean 2|α| and SNR 4n̄; the monograph's (ch33) sub-photon thresholds at 1550 nm and 300 K, and the thermal factor at 10 µm.

## 5. Dependencies

physis `symmetry` (`sun.hpp`, for Haar-random unitaries) and `units` (the SI constants); calx `random` (keyed draws of errors, noise and Haar unitaries) and `transforms` (the FFT); in the checks calx `quadrature`.

## 6. References

- Reck, M., Zeilinger, A., Bernstein, H. J. and Bertani, P. (1994), Experimental realization of any discrete unitary operator, *Phys. Rev. Lett.* 73, 58–61.
- Clements, W. R., Humphreys, P. C., Metcalf, B. J., Kolthammer, W. S. and Walmsley, I. A. (2016), Optimal design for universal multiport interferometers, *Optica* 3, 1460–1465.
- Miller, D. A. B. (2013), Self-configuring universal linear optical component, *Photonics Research* 1, 1–15.
- Hestenes, M. R. (1958), Inversion of matrices by biorthogonalization and related results, *J. SIAM* 6, 51–90.
- Demmel, J. and Veselić, K. (1992), Jacobi's method is more accurate than QR, *SIAM J. Matrix Anal. Appl.* 13, 1204–1245.
- Goodman, J. W. (2005), *Introduction to Fourier Optics*, 3rd ed., Roberts & Company.
- Agrawal, G. P. (2013), *Nonlinear Fiber Optics*, 5th ed., Academic Press.
- Mandel, L. and Wolf, E. (1995), *Optical Coherence and Quantum Optics*, Cambridge University Press.
- Nyquist, H. (1928), Thermal agitation of electric charge in conductors, *Phys. Rev.* 32, 110–113.
- Walden, R. H. (1999), Analog-to-digital converter survey and analysis, *IEEE J. Sel. Areas Commun.* 17, 539–550.
- Shannon, C. E. (1948), A mathematical theory of communication, *Bell Syst. Tech. J.* 27, 379–423, 623–656.

## 7. Open Questions

1. **The singular value decomposition** belongs in calx's `linalg`, which has no complex SVD yet; `svd` moves there when it does.
2. **Polarisation and broadband light:** vector fields, several wavelengths and incoherent light are summed by the caller today; whether the module should carry them.
3. **The Lugiato–Lefever equation** of a driven Kerr resonator, now held in the physical-computing domain, is to come here (decision 0030, §2, its third choice).
4. **The monograph's suites** (EC5, ch32, ch33) are cited by the headers and checks; their published sources should replace those citations.

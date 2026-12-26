# Revision report for PC-000889

## Main result

This is a partial mean-field result about a thermalized dye-microcavity photon gas. The model includes loss, finite dye-reservoir exchange, Kennard–Stepanov damping and a retarded, spatially nonlocal thermo-optic response. No mode in the nine sampled box spectra passes the chosen interaction-shift test. A static sound speed provides the velocity scale in the obstacle comparisons.

At half that speed the moving-defect force differs little from the force with the conservative interactions switched off. Both calculations use identical radial nodes, speed, obstacle and dissipation.

| Scenario | Bulk ratio | Box ratio |
|---|---:|---:|
| Busley, slow thermal relaxation | 0.995454 | 0.999676 |
| Busley, Dirichlet mirrors | 0.991548 | 0.978881 |
| Stein | 0.999612 | 0.999340 |

The largest reduction is about 2.11%. With angular resolution held fixed, the earlier upper cutoff missed 9.22% of the Busley bulk reference and the entire Busley box interval. It missed less than 0.002% of either Stein reference. The old Stein angular mesh missed the resonance at 90,000 m⁻¹. The corrected Busley box reference is 6.34534 × 10⁻²³ N. The split angular quadrature and a separate analytic pole integration agree to eight decimal places on all six ratios.

In the static-flow protocol, integrating over the backward half-annulus gives a Klaers ratio of 1.002272. That result is formal because the imposed flow has a growing mode. The check in density and phase variables identifies growing modes for both Stein and Klaers and verifies the scalar dispersion equation at their frequencies.

At fixed thermal coupling 1.47 × 10⁻⁵, zero Kerr interaction, density 100 µm⁻², box width 80 µm and KS coefficient 2.55 × 10⁻⁴, the four-mode problem has growth from 13.03 fs to 0.4544 µs in the band from π/L to 2.9 µm⁻¹. The growth rate vanishes at both edges. At 0.5, 1, 2 and 10 µs it is negative. Retaining the code’s unrounded KS coefficient gives 13.01 fs and 0.4548 µs. The bulk formula’s 0.106 µs crossing assumes an adiabatic reservoir, zero KS damping, no spatial diffusion and zero Kerr coupling. Stable long-time spectra need not show sound.

The revised text separates these conclusions from the finite sampling in parameter maps, the static-flow approximation and the auxiliary dimensionless time evolution. The time evolution now evaluates density and obstacle gradient at the same time. Its linearized dye dynamics and omission of KS damping limit it to a check of mechanisms.

## Reproduction

From the folder containing `solution.md`, use Python 3.10.19 and the NumPy, SciPy, SymPy and Matplotlib versions recorded in `requirements.txt`. With these dependencies installed, the archived data are sufficient to run `python3 verify_results.py`. The independent check `python3 verify_certificate.py` uses only the Python standard library and `stability_window.json`.

To regenerate the tables and four figures on one core, run the following in order.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 drag_and_backscattering.py
python3 stability_window.py
python3 spectrum_and_stability.py
python3 vortex_and_coherence.py
python3 pde_verification.py
python3 phase_diagram.py
python3 verify_results.py --sweeps
python3 verify_certificate.py
```

The first two scripts reproduce the requested force ratios and growth window. The independent certificate check recovers five candidates and two changes of stability for each damping value. The outgoing-coordinate check covers the primary and glass ratios in Section 5.2. The optional command `python3 verify_results.py --sweeps` also recomputes the moving-defect curves with more radial and angular nodes. See `README.md` for the output keys and `CERTIFICATE.md` for the finite-band sign test. The original format checker reports `format ok`. That check examines the packaging only.

Regenerating the six numerical JSON data files and four figures from the scripts reproduced the archived files byte for byte. The independent numerical checks pass on the regenerated data. They include reconstruction of the characteristic polynomial and checks of the reported eigenvalue maxima, force ratios and printed tables.

## Sources and tools

I compared the supplied problem, earlier issue, numbered review, posted manuscript, code and data. The literature checks used the following primary sources.

* [Busley et al., box equation of state](https://arxiv.org/abs/2112.12787) for the interaction bound and box scales.
* [Erglis et al., bath-coupled optical gas](https://arxiv.org/abs/2502.14986) for reservoir rates and the zero-momentum benchmark.
* [Alaeian et al., dye-microcavity interactions](https://arxiv.org/abs/1710.01706) for the mirror projection and dimensional check of Eq. (18).
* [Stein, Vewinger and Pelster, thermo-optic collective modes](https://arxiv.org/abs/1906.06214), [Stein and Pelster, dimensional crossover](https://arxiv.org/abs/2109.11211) and [Hartree–Fock analogue theory](https://arxiv.org/abs/2203.16955) for the heating model and interaction context.
* [Keijsers et al., driven cavity](https://arxiv.org/abs/2012.13463) for the distinction between the oil experiment and the thermalized dye system.
* [Krauß et al., vortex cores in photon condensates](https://arxiv.org/abs/2608.28862) for the role of the harmonic trap.

Tools included the original format checker, Python, NumPy for numerical linear algebra and Fourier evolution, SciPy for quadrature and optimization, SymPy for exact polynomial isolation, Matplotlib for figures, Ruff for static code checks, markdown-it-py for document structure, [KaTeX](https://katex.org/) for equation rendering and web access to the cited papers.

## What remains open

The calculations supply no experimental demonstration or general exclusion of superfluidity. The interaction strengths, heating times and exchange rates are model combinations, including rates transferred between wavelengths. Sampled momentum cutoffs approximate a trap. Noise, the thermal cloud, spatial inhomogeneity, flow preparation and vortex or current decay would need separate study. The parameter scan does not establish a sharp experimental threshold.

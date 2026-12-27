# PC-000889 · Thermalized dye-cavity photon condensate

This is a **partial theoretical result**. Read [solution.md](solution.md) for the model and [RESPONSE.md](RESPONSE.md) for the review changes. No experiment or lifetime calculation for a vortex or current is claimed.

## Which drag reference?

For a moving Gaussian defect at half the **interacting static** sound speed, divide the force by the force at the **same physical speed** with all conservative interaction strengths zero and the same loss, reservoir exchange and frequency-dependent damping. Both use the same radial nodes, from 0 (bulk) or π/L (box) to 6/σ_D = 3.0 × 10⁶ m⁻¹. The separate analytic ideal-gas comparison is lossless and has no box cutoff.

| Case | F/F_g0 bulk | F/F_g0 box | Low-speed drag sign |
|---|---:|---:|---|
| Busley, 0.1 s | 0.995454 | 0.999676 | Negative (thermo-optic wake) |
| Busley, Dirichlet | 0.991548 | 0.978881 | Negative (thermo-optic wake) |
| Stein | 0.999612 | 0.999340 | Negative (thermo-optic wake) |
| Kerr only (`g̃_T = 0, g̃_K = 10⁻⁸`) | 0.916754 | 0.997002 | Positive (`F/F_ideal = +18.26` bulk, `+1.53e-30 N` box at `1e-5 m/s`) |

The Busley box reference is 6.34534 × 10⁻²³ N. A missing or invalid reference raises an error. Negative low-speed drag applies only to the dynamically stable thermo-optic sets (all six stationary-stable thermo-optic scenarios in `low_speed_sign_all_sets`); the dynamically stable Kerr-only baseline has positive drag at all tested speeds. In the separate static-flow protocol the formal Klaers backward-ring intensity ratio is **1.002272** at the same Mach number. That flow has growing modes. See `drag_results.json` under `protocol1_realistic`, `low_speed_sign_all_sets`, `protocol2_realistic` and `convergence_0p5_cs` for raw values and refinement tests.

## Stability and refined acoustic-diagnostic limits

At g̃_T = 1.47 × 10⁻⁵, n₀ = 100 µm⁻² and g̃_K = 0 in the 80 µm example, the computed growth window for the full four-mode model is **13.03 fs to 0.4544 µs** for η_KS = 2.55 × 10⁻⁴, or **13.01 fs to 0.4548 µs** with the code's unrounded η_KS. The maximum is over π/L through 2.9 µm⁻¹. Endpoints are marginal. The adiabatic bulk crossing of 0.106 µs assumes zero KS damping, zero Kerr coupling and no spatial diffusion. Recovery of stability at long times does not imply sound. See [CERTIFICATE.md](CERTIFICATE.md) and `stability_window.json`.

Refining the continuous-band acoustic diagnostic on [π/L, 2.9 µm⁻¹] (80 µm box, zero Kerr coupling, fixed 583 nm rates) supersedes the coarse-grid scan samples (1.4–1.6) × 10⁻³ µm⁻² and 9.5 fs: marginal passage near k = π/L requires **g̃_T·n₀ > 1.179 × 10⁻³ µm⁻²** and **τ_th < 16.25 fs** for η_KS = 2.55 × 10⁻⁴ (**16.22 fs** unrounded) with the [k, 1.03k] finite-difference slope, or **g̃_T·n₀ > 1.144 × 10⁻³ µm⁻²** and **τ_th < 16.75 fs** (**16.72 fs** unrounded) with the exact local slope. Along the onset boundary, g̃_T·n₀ = 1.20 × 10⁻³ µm⁻² passes up to **15.96 fs** (**15.94 fs** unrounded) and 1.47 × 10⁻³ µm⁻² passes up to **13.03 fs** (**13.01 fs** unrounded). See `refined_sound_limits` in `phase_diagram_results.json`.

## Reproduce

Use `python3 verify_results.py` for a quick numerical check of the archived results. It checks the text and tables against the JSON files, uses real density and phase variables for the spectra, refined acoustic limits and forced response, and recomputes half-speed forces by analytic angular integration. It also checks the low-speed drag sign for both the thermo-optic sets and the Kerr-only baseline, and reintegrates the six primary and eighteen glass ring ratios in outgoing lab coordinates. Use `python3 verify_results.py --sweeps` to additionally refine the 56 bulk speeds in each moving-defect curve. It checks both raw forces and their ratio.

Check all ten rational stability-window certificates (two in `stability_window.json` and eight refined-boundary certificates in `phase_diagram_results.json`) plus the two exact concavity and `u -> 0` asymptotic bounds with `python3 verify_certificate.py` using only the Python standard library. Regenerate them with `python3 stability_window.py` and `python3 phase_diagram.py`.

To rebuild the data and figures, run the following in this folder. The scripts write next to their source files. Python 3.10.19 and the package versions in [requirements.txt](requirements.txt) were used. The calculations run offline.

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

The first two Python commands regenerate the force and fixed-coupling stability data. `phase_diagram.py` computes the sampled maps and refined acoustic-diagnostic limits and reads the drag and time-domain outputs for the plots. The last two commands check the published values and the stability certificate. Matrix roundoff can depend on the numerical libraries.

| File | What to inspect |
|---|---|
| `drag_results.json` | `at_0p5_cs_bulk` and `at_0p5_cs_box` contain both forces and common bounds (including `kerr_only_busley`). `low_speed_sign_all_sets` records low-speed signs across all nine parameter sets. `convergence_0p5_cs` contains panel orders, the larger cutoff, `reference_tail`, the angular pole check, the Stein peak width and the Klaers ring check. |
| `stability_window.json` | `rounded_eta` and `as_in_code` contain the direct crossing estimates, exact polynomial inputs, isolating intervals and growth samples. `edge_scans` contains the plotted data. |
| `spectrum_results.json` | `parameter_sets` gives the nine model scenarios. `finite_band` and `coarse_band` contain the all-branch tests. |
| `phase_diagram_results.json` | `refined_sound_limits` gives the continuous-band acoustic-diagnostic limits and Hurwitz checks. `maps` contains the three sampled maps. `thresholds` and `thresholds_with_lower_edge` preserve the legacy coarse scan. `protocol2_glass3d_and_doppler` gives the flow checks. |
| `pde_results.json` | Reduced time-domain tests in dimensionless units, including fixed-grid `wake_time_check`. |
| `vortex_results.json` | Geometric and single-photon time scales. |

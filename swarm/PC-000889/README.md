# PC-000889 · Thermalized dye-cavity photon condensate

This is a **partial theoretical result**. Read [solution.md](solution.md) for the model and [RESPONSE.md](RESPONSE.md) for the review changes. No experiment or lifetime calculation for a vortex or current is claimed.

## Which drag reference?

For a moving Gaussian defect at half the **interacting static** sound speed, divide the force by the force at the **same physical speed** with all conservative interaction strengths zero and the same loss, reservoir exchange and frequency-dependent damping. Both use the same radial nodes, from 0 (bulk) or π/L (box) to 6/σ_D = 3.0 × 10⁶ m⁻¹. The separate analytic ideal-gas comparison is lossless and has no box cutoff.

| Case | F/F_g0 bulk | F/F_g0 box |
|---|---:|---:|
| Busley, 0.1 s | 0.995454 | 0.999676 |
| Busley, Dirichlet | 0.991548 | 0.978881 |
| Stein | 0.999612 | 0.999340 |

The Busley box reference is 6.34534 × 10⁻²³ N. A missing or invalid reference raises an error. In the separate static-flow protocol the formal Klaers backward-ring intensity ratio is **1.002272** at the same Mach number. That flow has growing modes. See `drag_results.json` under `protocol1_realistic`, `protocol2_realistic` and `convergence_0p5_cs` for raw values and refinement tests.

## Stability at fixed interaction

At g̃_T = 1.47 × 10⁻⁵, n₀ = 100 µm⁻² and g̃_K = 0 in the 80 µm example, the computed growth window for the full four-mode model is **13.03 fs to 0.4544 µs** for η_KS = 2.55 × 10⁻⁴, or **13.01 fs to 0.4548 µs** with the code's unrounded η_KS. The maximum is over π/L through 2.9 µm⁻¹. Endpoints are marginal. The adiabatic bulk crossing of 0.106 µs assumes zero KS damping, zero Kerr coupling and no spatial diffusion. Recovery of stability at long times does not imply sound. See [CERTIFICATE.md](CERTIFICATE.md) and `stability_window.json`.

## Reproduce

Use `python3 verify_results.py` for a quick numerical check of the archived results. It checks the text and tables against the JSON files, uses real density and phase variables for the spectra and forced response, and recomputes both half-speed forces by analytic angular integration. It also checks the low-speed sign and reintegrates the six primary and eighteen glass ring ratios in outgoing lab coordinates. Use `python3 verify_results.py --sweeps` to additionally refine the 56 bulk speeds in each moving-defect curve. It checks both raw forces and their ratio.

Check the certificate with `python3 verify_certificate.py` using only the standard library. Regenerate it with `python3 stability_window.py`.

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

The first two Python commands regenerate the numerical review checks. The phase maps use their own scan. The plotting code also reads the drag and time-domain outputs. The last two commands check the published values and the stability certificate. Matrix roundoff can depend on the numerical libraries.

| File | What to inspect |
|---|---|
| `drag_results.json` | `at_0p5_cs_bulk` and `at_0p5_cs_box` contain both forces and common bounds. `convergence_0p5_cs` contains panel orders, the larger cutoff, the fraction of the reference lost to the former cutoff (`reference_tail`), the angular pole check, the Stein peak width and the Klaers ring check. |
| `stability_window.json` | `rounded_eta` and `as_in_code` contain the direct crossing estimates, exact polynomial inputs, isolating intervals and growth samples. `edge_scans` contains the plotted data. |
| `spectrum_results.json` | `parameter_sets` gives the nine model scenarios. `finite_band` and `coarse_band` contain the all-branch tests. |
| `phase_diagram_results.json` | `maps` contains the three sampled maps. `thresholds` preserves the original scan. `thresholds_with_lower_edge` repeats it at the review density including π/L. `protocol2_glass3d_and_doppler` gives the flow checks. |
| `pde_results.json` | Reduced time-domain tests in dimensionless units, including fixed-grid `wake_time_check`. |
| `vortex_results.json` | Geometric and single-photon time scales. |

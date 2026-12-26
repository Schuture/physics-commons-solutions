# Reading the numerical data

## Which runs are present

`summary.json` is the original archive of 39 cases. Its `meta` block stores run settings, fluxes and timings. The dictionaries `hR` and `hT`, where present, contain integrals over fixed frequency windows. Keys such as `"7"` identify the window and do not certify a harmonic peak. A value of `onaxis_peak` in these dictionaries is a near-field diagnostic. The on-axis far-field observable used for the review is `dUdO_0`.

| Name | Role |
|---|---|
| `c1_*` | Static 1 µm tests with waist 2.5 µm |
| `conv_mw_ref_L10` | Static 10 µm reference at radial SBE stride 2 |
| `conv_wmw_11.0` | 10 µm, moving, stride 2, no return, scalar summaries only |
| `siA_w25_L10_fp` | 10 µm, moving, stride 4, one return |
| `siA_w25_L20.0`, `siA_w25_L50.0` | Posted 20 and 50 µm spectra, stride 4, axial pitch 10 nm |
| `thick{L}_s{sr}_z{dz}` | Sensitivity case named by length in µm, radial SBE stride and axial pitch in nm |

`review_runs.json` lists only the additional cases with measurements included here. Each has its own `*_summary.json` so the original numbers stay intact. `run_sweep.py list` also lists simulation definitions for optional repeats. A definition alone is not a measurement.

## Arrays

`*_halfdeg.npz` contains the transmitted azimuthal mean for the new cases at half-degree spacing up to frequency ratio 3.9. The extra angles are evaluated directly from the same recorded fields.

Each `*_ff.npz` stores `q` (frequency divided by carrier frequency) and `theta_deg` (polar angle from the outgoing axis). The two-dimensional arrays have frequency as the first index. `ST_avg` and `SR_avg` are the azimuthally averaged spectral densities in J s sr⁻¹, for the positive angular frequencies. The suffixes `_H` and `_E` are the two historical principal-plane keys whose mean is `_avg`. The one-dimensional `_on` arrays store the near-field proxy at the innermost radial sample. Always use `_avg[:, 0]` for the on-axis far-field spectrum. The compact maps use single precision. The review analysis converts them to double for integration.

`*_axial.npz` stores peak electric fields in V/m and coordinates in µm. `benchmarks_fig.npz` is the archived source of the vacuum and linear simulation curves in Figure 1.

## Review tables

Run `python3 submission/review_spectra.py --check` from the parent of the submission to recompute and verify the tables. Use `--write` to regenerate them. The additional half-degree check is run separately with `python3 submission/check_angles.py`. See §§3.4 and 6 of the solution for the formulas.

| File | Columns and interpretation |
|---|---|
| `ten_um.csv` | Values and signed percent changes relative to the static 10 µm case. Blank profile metrics mark a missing angular map. |
| `bands.csv` | Band energy in J, on-axis energy per solid angle in J/sr, angles in degrees and spectral centroids in carrier units. `q_in`, `q_adj` locate maxima of the cone spectrum in the band and adjacent intervals. `I_in_Js`, `I_adj_Js` are their values in J s. The two alternative contrasts vary the adjacent intervals. |
| `profiles.csv` | All 46 samples of the band-integrated angular fluence in J/sr and its normalized distribution in sr⁻¹. |
| `changes.csv` | Differences for each available pair with one setting varied. The start case is the denominator. Only produced when there is a pair. |
| `angle_check.csv` | Change in yield and RMS angle on halving angular spacing from 1° to 0.5°. Total variation compares the recalculated profile with the linearly interpolated original profile after both are normalized on the 0.5° grid. |
| `quadrature.csv` | Independent changes of frequency endpoints and angular quadrature on unchanged transmitted H1 and H3 maps. |

For the thick-slab tables, `identified` denotes the two transmission peaks in the posted maps. `comparison_band` denotes the same frequency windows in sensitivity tests without automatically assigning peaks in the modified simulations. `window_only` denotes unassigned higher-order windows and `prompt_window` denotes reflection without late returns. All include background. The reported band energies use the 0–45° cone and the bins satisfying |q−h| ≤ 0.45, with trapezoids over the retained samples.

In the change tables, `shape_TV_pct` is half the solid-angle integral of the absolute difference of the two normalized profiles, times 100. `angular_L1_pct` compares unnormalized angular profiles, and `joint_L1_pct` compares the two-dimensional maps before band integration. Both absolute differences are integrated and divided by the starting energy. `max_angular_diff_over_base_peak_pct` uses the largest absolute profile difference and the starting peak fluence. `rms_change_deg` and `centroid_change` are signed differences, in degrees and carrier units respectively. Columns containing `per_incident` first divide each value by the run's discrete incident energy. The main tables use absolute band energies.

# PC-001566 revision report

## Main result

The response is a partial result for an azimuthal mode of a focused field in a two-band model of silicon. The moving window follows a first pass to 50 µm and permits both propagation directions in the window. The archived calculation used 992.9 s and 243 MiB on one CPU thread. At 50 µm only H1 and H3 are clear transmission peaks. H5, H7 and H9 do not stand out from the local background. Neither the 20 µm nor the 50 µm angle-resolved transmission is shown to be converged.

At 10 µm the stride-4 echo case differs from the static stride-2 calculation by −16.76% in transmitted H7 band energy and +80.52% in its on-axis fluence. Changing to the moving stride-2 case without the return gives −1.12% and +0.74% relative to the same static calculation. The return pass improves the total reflectance comparison, which does not measure accuracy in each frequency and direction.

Four additional runs test the transmitted spectra at fixed time step. The table gives signed H3 changes from the starting case. Shape differences use total variation of the normalized angular distributions.

| Thickness | Comparison | Energy | On axis | Angular shape |
|---|---|---:|---:|---:|
| 20 µm | 10 to 20 nm, stride 4 | −2.37% | −3.51% | 0.369% |
| 20 µm | Stride 4 to 2 at 20 nm | +4.46% | +0.199% | 2.19% |
| 20 µm | 10 to 40 nm, stride 4 | −26.69% | −30.98% | 2.27% |
| 50 µm | 10 to 40 nm, stride 4 | −28.36% | −28.06% | 2.39% |

The 40 nm test has only 4.53 cells per linear-model period at H3. These finite differences provide no error bound for the 10 nm simulations. The 10 nm stride-2 attempts were interrupted before producing complete plane records. There is no measured stride dependence at 50 µm. No numerical conclusion uses an interrupted run.

The revised platform Result is in `issue.md`. The detailed account is in `solution.md`, with numerical definitions and legends in `data/README.md`. The response to the two requests is in `RESPONSE.md`.

## Reproduction

From the directory containing the revised folder, run

```sh
python3 check.py submission
python3 submission/run_sweep.py audit
python3 submission/print_tables.py
python3 submission/review_spectra.py --check
python3 submission/test_transform.py
python3 submission/check_angles.py
python3 submission/make_figures.py
```

The supplied checker verifies only the format. The sweep audit checks run durations, geometry, time steps and stored frequency and angle bins. The scientific checks use the data in the revised folder. The map audit covers 80 combinations of stored case, side and frequency band. The angle check compares fresh half-degree samples to the integer-degree grid of each added calculation. The independent transform check uses a known pair of Gaussian Hankel transforms. It also checks the recurrence for the order-two Bessel function against direct evaluation.

To check the compiled solver and rerun field calculations use

```sh
python3 submission/compare_kernels.py
python3 submission/check_prompt.py
python3 submission/run_sweep.py list
python3 submission/run_sweep.py run revision
python3 submission/run_sweep.py compare revision
python3 submission/check_angles.py --extract --output .tmp/pc1566/fine
```

The 155 fs check repeats the original 20 µm prompt reflection. The relative frequency–angle L1 differences for reflected H1 and H3 are 2.07 × 10⁻⁶% and 2.23 × 10⁻⁶%. Section 8 explains why the remaining samples at that monitor are zero in the moving-window record. This check gives no transmission result.

Original simulations and new controls are indexed separately. The sweep driver uses serial calculations, preserves the published data and writes new output to a work directory. The numerical setup, test definitions, units and limitations are given in §§3–8 of `solution.md`. The tools used were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, GCC 11.4.0, shell utilities, web access for the papers listed below and the supplied format checker.

## Sources consulted

- The problem, issue, reviews, original source, data and figures supplied for PC-001566.
- [Hejazi, Karpowicz, Scholes and Mikhailova](https://arxiv.org/html/2608.20306v1), particularly Tables 1 and 3 and §3.4, for the two-band parameters and the scope of the thin-sample comparison.
- [Yamada et al.](https://arxiv.org/abs/2210.14430) for coupled Maxwell and TDDFT calculations in silicon films.
- [Kolesik](https://arxiv.org/abs/2405.12307) for interface and propagation effects in thick samples.
- [Yue and Gaarde](https://arxiv.org/abs/2111.08669) for the solid-state high-harmonic SBE framework.

## What remains open

The single-mode reduction and the material background restrict physical interpretation. The case comparisons do not establish a fine-grid limit for thick-slab transmission or reflection. Missing work includes an independent thin-sample comparison with matched input and output conventions, longer records of reflected returns, and tests with more azimuthal degrees of freedom and realistic band structure. The archived cost series contains no static 50 µm timing.

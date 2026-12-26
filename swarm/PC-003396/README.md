# PC-003396 · Electroweak baryogenesis in two conformal Higgs sectors

**Partial result.** The singlet-free calculation is a finite scan at three prescribed speeds. The two singlet-extended benchmarks BM-A and BM-B are **excluded by the cited $B_s$ mixing test**. An allowed model producing the observed final asymmetry and an exclusion for a whole class both remain open.

With the original settings at $v_w=0.10,0.30,0.55$ the maximum values of $|Y_B|/Y_B^{\rm obs}$ over the 23 passing inputs are **0.256741, 0.166046 and 0.116069**, respectively. All occur at $\lambda_2=0.5$, $\lambda_4=\lambda_5=-1$, $\lambda_7=0$, $\rho_{tt}=0.5e^{i\pi/4}$ (pass 6, grid 14). All three signed yields are negative. At $v_w=0.10$ even the sign at grid 14 changes when the transport interval is extended. See §3.4 and [scan_sensitivity.json](scan_sensitivity.json) before interpreting the magnitude.

![Signed production ratios at all 23 passing inputs and charged-Higgs contributions to B_s mixing](fig_review.png)

* [Solution](solution.md) gives the model, signed scan table, mixing formulas, thermal histories and limitations.
* [Issue text](issue.md) and [reply to review](RESPONSE.md) give the revised platform wording. [result.json](result.json) summarizes the claim.
* [scan.csv](scan.csv) lists the 23 original screen passes. Both signed $Y_B$ and signed $Y_B/(8.7\times10^{-11})$ are included for each speed.
* [bs_mixing.json](bs_mixing.json) gives the separate box contributions, mass sensitivity and direct integration checks. BM-A and BM-B shift $\Delta M_s$ by +8.68% and +8.41% relative to the SM, compared to +2.75% at the approximate [Fig. 5 boundary](https://arxiv.org/html/2509.14708v1#S3.F5). This is a leading-order comparison.

## Reading the scan

The historical name [nogo_cc_g2hdm.json](nogo_cc_g2hdm.json) is retained for compatibility. Its scope is the tabulated inputs and settings. The original cuts test the $hVV$ overlap, positivity on a sample of 2,000 field directions and the top-loop Barr–Zee contribution to the electron EDM. The sample misses a negative direction of the polynomial it tests, demonstrated in §3.1. Physical stability is undetermined. The mixing test does not change the original selection.

| Key | Contents |
|---|---|
| `edm_grid` | All 120 inputs in generation order, with cut values and decisions |
| `edm_grid_passing_higgs_jila_bfb` | The 23 surviving inputs, profile diagnostics and 69 transport results |
| `max_abs_YB_ov_obs_by_speed` | Absolute maxima and the signed values, one for each prescribed speed |
| `ewbg_benchmarks` | Nine original comparisons reported separately. Only the 23 grid rows enter the maxima |

Both `grid_id` and `pass_id` start at 1. Fields ending in `vw010`, `vw030` and `vw055` refer to speeds 0.10, 0.30 and 0.55. Complex numbers in JSON are stored as real and imaginary parts. The grid uses a one-dimensional $S_3/T\simeq140$ nucleation proxy followed by a transverse field solve. The grid yields have no post-transition correction.

## Quick checks

Run from this directory. The first two commands need only the Python standard library.

```bash
python3 bs_mixing.py
python3 verify.py
```

The first reads the charged masses and top Yukawas from [results_main.json](results_main.json) and writes [bs_mixing.json](bs_mixing.json). The second reconstructs the grid and cut decisions from saved quantities. It checks all signed normalizations and maxima, the sensitivity settings, the quartic direction, the flavor integrals and the thermal dilution factors. It does not solve the differential equations.

## Recalculation

The numerical runs used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8. A single CPU thread suffices. The optional spot checks print a row without overwriting the full scan.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py --recompute-cuts
python3 run_nogo_cc_g2hdm.py --point 6
python3 run_nogo_cc_g2hdm.py --point 10
```

Regenerate all primary calculations and the CSV with

```bash
python3 run_nogo_cc_g2hdm.py
python3 scan_sensitivity.py
python3 run_all.py
python3 washout_check.py
python3 bs_mixing.py
python3 summarize.py
python3 verify.py --write-csv
python3 plot_review.py
```

The two model calculations are independent. The grid run regenerates the singlet-free archive. [scan_sensitivity.py](scan_sensitivity.py) repeats the transport calculation at its maximum with changes of tolerance, resolution and domain. [run_all.py](run_all.py) regenerates [results_main.json](results_main.json) and both thermal figures for the extended examples. [summarize.py](summarize.py) reads the numerical archives to write [result.json](result.json). [plot_review.py](plot_review.py) creates the comparison figure from the saved scan and mixing results.

SciPy can emit an `IntegrationWarning` for a logarithmic endpoint in the washout calculation. [washout_check.py](washout_check.py) repeats both cooling integrals with alternative integration variables. The two washout exponents are unchanged at stored precision (§8, [washout_check.json](washout_check.json)).

[model.py](model.py) and [bounce.py](bounce.py) implement thermodynamics and profiles, [wall_velocity.py](wall_velocity.py) the hydrodynamics and friction models, [transport.py](transport.py) the WKB solver, [edms.py](edms.py) the included EDM terms and [pheno_rge.py](pheno_rge.py) the washout and other diagnostics. Changes of numerical library or platform can affect the last digits.

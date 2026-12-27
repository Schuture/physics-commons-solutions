# PC-012739 · Transport across an oxide-protected Si photoanode

[Solution](solution.md) · [Revised issue](issue.md) · [Reply to reviewers](RESPONSE.md) · [Numerical checks](CHECKS.md)

This is a partial model result for n-Si/a-TiO₂/NiFe in 1.0 M KOH under AM1.5G illumination at 298.15 K. The example map uses a buried junction at 1.53 V vs RHE, $J_L=35$ mA cm$^{-2}$, $\sigma_{e,0}=3\times10^{-4}$ S/m, a dissolution rate of 0.05 nm/h and a 1000 h horizon.

**Pinhole screen.** For 50 nm radius ohmic pores the map uses the initial thickness $L_0$ and **assumes** $\rho_{\rm pin}(L_0)=10^5\exp[-L_0/(25\,{\rm nm})]$ cm$^{-2}$. It counts the film as pinhole-shunted when $V_{\rm oc}$ **falls below 75% of its intact value**, or 0.43682 V for an intact 0.58243 V. The exponential form, 25 nm decay length, prefactor and cutoff are illustrative. The 28.20 nm crossing falls between grid points 27.714 and 28.952 nm. The latter was reported as 29.0 nm. Constant $10^5$ cm$^{-2}$ gives a peak ratio of only 0.6511.

| Assumed decay length (nm) | 70% crossing (nm) | 75% crossing (nm) | 80% crossing (nm) |
|---:|---:|---:|---:|
| 15 | 18.15 | 19.04 | 20.03 |
| 25 | 26.79 | 28.20 | 29.89 |
| 40 | 37.13 | 39.32 | 42.29 |
| 60 | 47.96 | 51.28 | 56.52 |

Use `map_params()` in [regime_model.py](regime_model.py) for these tests. It sets the buried junction and overrides the separate multilayer example’s prefactor with $10^9$ m$^{-2}$ ($10^5$ cm$^{-2}$). Setting `L_pin_char=math.inf` in that scenario gives the constant-density control.

At 60 nm decay length and 75% retention the shunt screen covers the entire dissolution interval through 50 nm. This screen applies only to Fig. 3a and the corresponding reduced labels. Figures 3b–c show separate 1D charge calculations without pinholes. The 50% voltage contour in Fig. 4b is a separate radius–density diagnostic.

**Ion mobility.** In the saturated high-field, fast-reaction drift model, the assumption $b/b_0=1-c/c_{\max}$ gives $\lambda=(\sqrt{1+\nu}-\sqrt{\nu})^2$ with $\nu=N_{d,0}/c_{\max}$. The constant-mobility drift comparator gives $1/(1+\nu)$. At fixed depth and large $\nu$, the ratio of the vacancy-dependent time to the constant-mobility time tends to four. Each model gives about tenfold longer times per decade of $\nu$ at fixed driving and diffusivity. The mobility, like the pinhole law, needs calibration for these films.

## Reproduce

Run from this folder. The scripts use Python 3.10 or newer, NumPy 2, SciPy and Matplotlib. The versions used for the revision are in [requirements.txt](requirements.txt).

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
mkdir -p .tmp/mpl
export TMPDIR="$PWD/.tmp" MPLCONFIGDIR="$PWD/.tmp/mpl"
python3 review_checks.py
```

The last command recomputes all 32 threshold and decay-length combinations, the constant-density control and the mobility comparison in [data/review_checks.json](data/review_checks.json). It compares the direct open-circuit equation with the original nested J–V routine on all 180 baseline thicknesses and on both sides of each threshold crossing. [CHECKS.md](CHECKS.md) gives algebraic checks of the constant-density maximum and the missing dissolution interval.

To regenerate all simulations and figures, use the same environment and run the following commands in order. The front checks include a finite-volume comparison for both drift laws and additional finite-field samples using the assumed vacancy factor. To run just the first comparison without writing a file, use `python3 front_checks.py --drift-only`. The master script `run_all.py` includes 480 unshunted charge simulations and can take substantially longer than the review checks.

```bash
python3 front_checks.py
python3 -u run_all.py
python3 -u generate_fig3_extended.py
```

Use `python3 validate_results.py` to check the saved results and the two grids. Add `--charges` to replay four unshunted charge samples from §5.3.

The shared map assumptions and label order are defined in [regime_model.py](regime_model.py). The extended script uses the unshunted charge table in `data/regime_map.json`. To rebuild the map and redraw Figure 3 using the supplied 1D comparison data, run `python3 generate_fig3_extended.py --reuse-spots`. See [§8 of the solution](solution.md#8-reproduction) for a guide to the data files.

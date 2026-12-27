# PC-012739 · Transport across an oxide-protected Si photoanode

[Solution](solution.md) · [Revised issue](ISSUE.md) · [Reply to reviewers](RESPONSE.md) · [Numerical checks](CHECKS.md)

This is a partial model result for n-Si/a-TiO₂/NiFe in 1.0 M KOH under AM1.5G illumination at 298.15 K. The operating map uses a buried $n$–$p^+$ Si junction at 1.53 V vs RHE, $J_L=35$ mA cm$^{-2}$, $\sigma_{e,0}=3\times10^{-4}$ S/m, $\sigma_p/\sigma_{e,0}=0.01$, a uniform dissolution rate of 0.05 nm/h and a 1000 h horizon.

**Intact-film operating map and withdrawal of the buried-junction shunt boundary.** The map in Fig. 3a classifies **four uniform intact-film (1D)** regimes: initial ohmic limitation ($L_0\ge L_{\rm ohm}=1067.5$ nm), self-passivation ($L_0\ge L_{\rm pass,min}=10.675$ nm and $t_{p50}\le\min(t_*,t_{\rm diss})$), uniform dissolution ($L_0\le L_{\rm diss}=50.0$ nm when passivation does not occur first) and survival within the 1000 h horizon. We withdrew the earlier pinhole-shunt regime and thickness boundary (28.20 nm / 29.0 nm) for the buried $n$–$p^+$ stack: a pore through the oxide alone terminates on the $p^+$ emitter and sits in parallel with the oxide/catalyst rather than the buried $n$–$p^+$ junction, so it does not lower $V_{\rm oc}$ as previously modeled ([CHECKS.md](CHECKS.md)). Static 2D pore calculations (§5.4, Fig. 4) are retained only for electrolyte access resistance ($R_{\rm 2D}/(R_{\rm pore}+R_{\rm Holm})=1.006$–$1.037$) and steady local aqueous OH⁻ supply at an exposed $p^+$-Si pore base. Localized 2D/3D pitting, undercutting and delamination at coating pores remain outside the 1D map.

| Intact-film thickness $L_0$ (nm) | $D_{\rm crit}$, $\lambda_{\rm vac}$ coupled (m²/s) | $D_{\rm crit}$, $\lambda_{\rm const}$ coupled (m²/s) | $D_{\rm crit}$, $\lambda_{\rm vac}$ no stripping (m²/s) |
|---:|---:|---:|---:|
| $<10.675$ | none (dissolution) | none (dissolution) | none |
| 20 | $1.16\times10^{-23}$ | $6.87\times10^{-24}$ | $1.15\times10^{-24}$ |
| 50 | $1.06\times10^{-23}$ | $6.24\times10^{-24}$ | $1.08\times10^{-24}$ |
| 150 | $9.52\times10^{-24}$ | $5.62\times10^{-24}$ | $8.81\times10^{-25}$ |

**Ion mobility.** In the saturated high-field, fast-reaction drift model, the assumption $b/b_0=1-c/c_{\max}$ gives $\lambda_{\rm vac}=(\sqrt{1+\nu}-\sqrt{\nu})^2$ with $\nu=N_{d,0}/c_{\max}$. The constant-mobility drift comparator gives $\lambda_{\rm const}=1/(1+\nu)$. At fixed depth and large $\nu$, the ratio of the vacancy-dependent time to the constant-mobility time tends to four (1.694 at $\nu=0.1$, shifting $D_{\rm crit}$ by the same factor). Each model gives about tenfold longer times per decade of large $\nu$ at fixed driving and diffusivity. The mobility law needs experimental calibration for these films.

## Reproduce

Run from this folder. The scripts use Python 3.10 or newer, NumPy 2, SciPy and Matplotlib. The versions used for the revision are in [requirements.txt](requirements.txt).

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
mkdir -p .tmp/mpl
export TMPDIR="$PWD/.tmp" MPLCONFIGDIR="$PWD/.tmp/mpl"
python3 review_checks.py
```

The last command checks the three-node buried-junction oxide-only pore topology ($V_{\rm oc}=V_0$ across 28 thickness–density pairs), the four-regime intact-film map boundaries and sensitivity ratios, local OH⁻ supply and both drift-law mobility factors in [data/review_checks.json](data/review_checks.json). [CHECKS.md](CHECKS.md) supplies the algebraic derivations.

To regenerate all simulations and figures, use the same environment and run the following commands in order. To run just the drift-only finite-volume comparison without writing a file, use `python3 front_checks.py --drift-only`. The master script `run_all.py` includes 480 intact-film 1D charge simulations and takes longer than the quick checks.

```bash
python3 front_checks.py
python3 -u run_all.py
python3 -u generate_fig3_extended.py
```

Use `python3 validate_results.py` to check the saved results and both intact-film grids. Add `--charges` to replay four 1D charge samples from §5.3.

The shared intact-film map assumptions and label order are defined in [regime_model.py](regime_model.py). The extended script uses the 1D charge table in `data/regime_map.json`. To rebuild the map and redraw Figure 3 using the stored 1D comparison data, run `python3 generate_fig3_extended.py --reuse-spots`. See [§8 of the solution](solution.md#8-reproduction) for a guide to the data files.

# PC-006998: Unified Parameter-Free Analytical Model for Redshift-Space Cosmic Void Correlations

Zero-free-nuisance-parameter analytical predictions and PM12 mock validation for both redshift-space void auto-correlations $\xi_{vv}^s(s,\mu)$ and void–galaxy cross-correlations $\xi_{vg}^s(s,\mu)$ under a deterministic Gaussian-smoothed spherical-minima void finder $(R_G, \delta_{\rm th}, R_{\rm ex})$.

## Verdict: `partial`

- **Case A (real-space-found voids displaced by $\mathbf{v}_G$):** Exact 20×20 Kac–Rice 2-point minima correlations with Eulerian advection ($b_v^E(k) = 1 + b_v^L(k)$) and sharp hard-sphere exclusion $\Theta(r - R_{\rm ex})$ (without Percus–Yevick $g_{\rm PY}$), mapped via Gaussian streaming with the Desjacques (2008) peak velocity bias filter $W_{\rm vel}(k)$, achieve 24-box ($6.29\,h^{-3}\,\mathrm{Gpc}^3$, $z=0.5$) $\chi^2/\mathrm{dof} = 5.72$ (`vvA0`, vs. `124.12` Kaiser and `104.25` linear $b_v^2 P_L + g_{\rm PY}$) and `0.55` (`vvA2`; `0.40` biased $b_g=1.965$; `0.34` at $R_G=10, R_{\rm ex}=22$).
- **Case A void–galaxy pairwise velocity:** `v_vg_r` and `xi_vg_s_caseA` include the Desjacques (2008) void-center peculiar-velocity pull term $-\langle \delta_g(\mathbf{r})\mathbf{v}_v(\mathbf{0})\cdot\hat{\mathbf{r}}\rangle = -f b_g \int \frac{k\,dk}{2\pi^2} j_1(kr) W_{\rm vel}(k) P_L(k)$ by default, matching 24-box PM $v_{vg}(r)$ within `-3.3% / +0.4% / +3.3%` at $r = 32.5 / 37.5 / 42.5\,h^{-1}\,\mathrm{Mpc}$ (vs. `+28%` to `+56%` without it), cutting fiducial `vgA0 / vgA2` $\chi^2/\mathrm{dof}$ from `31.18 / 13.84` to **`22.71 / 6.16`** (`272.50/12` and `73.96/12`), cutting out-of-sample `Om035_sig090` `vgA0` from `142.80` to **`43.98`**, and predicting the biased-tracer ($b_g=1.965$) large-scale infall reversal and negative `vgA2` sign flip (`6.77/dof`).
- **Case B (redshift-space-found voids in $\delta_g^s$):** Anisotropic 20×20 Kac–Rice + $\Theta(s - R_{\rm ex})$ (`eulerian_adv=False`) reproduces the opposite-sign quadrupole `vvB2` at $\chi^2/\mathrm{dof} = 3.39$ (fiducial), `1.55` (biased, $\beta_B = f/b_g = 0.381$), and `0.53 / 1.69 / 0.20` (out of sample), while leaving `vvB0 = 64.28` (`24.78` with $+\delta_m$ advection) and `vgB0 / vgB2 = 850.09 / 241.55`.
- **Cosmological parameter recovery is NOT achieved:** Varying only the velocity-field amplitude $f$ and AP distortion $\epsilon_{\rm AP}$ on five separation bins of $\xi_{vg,0+2}^{s,{\rm A}}$ ($s = 22.5\text{--}62.5\,h^{-1}\,\mathrm{Mpc}$, $\mathrm{dof}=8$) at true cosmology gives $f = 0.9215 \pm 0.0213$ (`+8.10σ_24`, true `0.7492`) and $\epsilon_{\rm AP} = -0.00740 \pm 0.00129$ (`-5.75σ_24`, true `0`) with $\chi^2_{\rm min}/\mathrm{dof} = 27.06/8$ ($p = 6.9\times 10^{-4}$; $\chi^2_{\rm truth} = 99.74$). Raising $s_{\rm min}$ to $32.5$ or $42.5\,h^{-1}\,\mathrm{Mpc}$ reaches the lower $\epsilon_{\rm AP} = -0.024$ grid bound (`22.46/6`, `18.72/6`); the joint `vvA + vgA` fit gives $f = 0.9215 \pm 0.0219$, $\epsilon_{\rm AP} = -0.00760 \pm 0.00128$ (`40.95/12`, $p = 5.0\times 10^{-5}$); and mismatched $\Omega_m^{\rm fid} = 0.25$ / $0.35$ give $+5.30\sigma_{24}$ / $+13.27\sigma_{24}$ in $f$ and $-2.50\sigma_{24}$ / $-14.33\sigma_{24}$ in $\epsilon_{\rm AP}$ (`30.47/8`, `40.96/8`). The quadrupole-only fits improve goodness of fit (`1.81/3`, `1.80/3`, `3.17/3` at $\Omega_m^{\rm fid}=0.30, 0.25, 0.35$), isolating the inner-wall monopole residual as the dominant bias driver, yet truth remains displaced in the correlated 2D $(f, \epsilon_{\rm AP})$ plane ($\Delta\chi^2 = 6.61$ at `0.30` and `39.55` at `0.35`), and Hartlap-safe 12-box biased and out-of-sample `vgA` fits are likewise biased (e.g., `1496.37/4` at bounds for biased `0+2`; `+6.75/-5.55σ_12` for `Om025_sig070` `0+2`; `-8.43/-2.95σ_12` for `RG10_Rex22` `0+2`).

## Files

- [solution.md](file://solution.md): Full writeup, tables, error-separation diagnostics, and literature context.
- [result.json](file://result.json): Structured verdict, claim, open gaps, and verification summary.
- [cosmology_and_theory.py](file://cosmology_and_theory.py): Flat-$\Lambda$CDM cosmology, BBKS peak statistics, Desjacques peak velocity filter, full pairwise `v_vg_r`, Gaussian streaming integrals, and Kaiser baselines.
- [kac_rice.py](file://kac_rice.py): Exact 20×20 Kac–Rice 2-point minima correlations with trace-shift importance sampling and Case B conditional cross-correlation.
- [sim_and_measure.py](file://sim_and_measure.py): 2LPT + PM12 solver, Gaussian-smoothed spherical-minima finder, biased tracer subsampler, and exact periodic cubic/AP pair counters.
- [run_experiments.py](file://run_experiments.py): End-to-end experiment suite generating [results_summary.json](file://results_summary.json) (~15 min on 2 CPU cores).
- [plot_results.py](file://plot_results.py): Generates [fig1_unified_vv_vg_multipoles.png](file://fig1_unified_vv_vg_multipoles.png), [fig2_kacrice_biased_outofsample.png](file://fig2_kacrice_biased_outofsample.png), and [fig3_recovery_contours.png](file://fig3_recovery_contours.png).
- [verify_revision.py](file://verify_revision.py): Standalone fast (~3 s) integrity, analytic-check, and text-to-JSON cross-check script.

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u run_experiments.py && python3 plot_results.py && python3 verify_revision.py
```

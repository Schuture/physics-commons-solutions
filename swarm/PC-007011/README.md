# PC-007011: Valid Scale Cuts for Comparing Field-Level and Correlator-Based Galaxy Inference ($f_{\rm NL}^{\rm loc}$ and $f_{\rm NL}^{\rm eq}$)

**Status:** Partial result (`solution.md`, `result.json`).  
**Scope:** Controlled 3D `FastPM` dark-matter + Lagrangian cubic-bias + Poisson-count mocks ($L = 1000\,h^{-1}\mathrm{Mpc}$, $z = 0.5$, $\bar{n} = 3\times 10^{-4}\,(h/\mathrm{Mpc})^3$, Quijote fiducial $\Lambda$CDM) and exact/3D tests of correlator-organized field-level likelihoods. Full TreePM N-body halo/galaxy catalogs (e.g., Quijote-PNG, AbacusPNG) are gated behind Globus authentication and are **not** tested; the direct field-level vs. $P+B$ error ratio at bias-validated cuts on full N-body halos remains open.

## Headline Findings (Revised with Standard Stochastic Bispectrum Terms)

1. **$P(k_P)$ vs. $P(k_P)+B(k_B)$ scale cuts with the two standard stochastic bispectrum terms (`A_shot0/nbar^2` and `B_shot*(P_det(k1)+P_det(k2)+P_det(k3))/nbar`):**
   - Modeling the discrete Poisson-sampled mocks with the 8-parameter EFT $P+B$ model ($\{f_{\rm NL}, b_{1L}, b_{2L}, b_{K^2,L}, b_{\nabla^2\delta}, \ln P_\epsilon, A_{\rm shot,0}, B_{\rm shot}\}$) and **flat priors** on $(f_{\rm NL}, b_{1L}, \ln P_\epsilon, A_{\rm shot,0}, B_{\rm shot})$ eliminates the earlier unmodeled-shot-noise bias that drove apparent asymmetric-over-matched cutoff gains (`1.296x`, `1.198x`, `1.333x`, `1.055x` without $B_{\rm stoch}$; earlier Gaussian-prior 32-box draft quoted `1.173x` / `1.113x`).
   - At $|\Delta f_{\rm NL}/\sigma| \le 0.25$ on `gb3_poiss` (unconstrained cut selection, `N_g=64^3, N_pm=96^3, k_P <= 0.20, k_B <= 0.18`):
     - **Shared Gaussian-IC ($f_{\rm NL}=0$) local (`128` boxes, `1000` cov):** matched `0.18` ($\sigma=54.4$, $+0.218\pm 0.024\sigma$) vs. asymmetric `0.18_0.18` ($\sigma=54.4$) $\rightarrow$ gain **`1.000x`** (5000-draw mock bootstrap 90% CI `[1.000, 1.024]`, joint mock+cov 68% CI `[1.000, 1.016]`).
     - **Shared Gaussian-IC ($f_{\rm NL}=0$) equilateral (`128` boxes, `1000` cov):** matched `0.18` ($\sigma=746.6$, $+0.147\pm 0.020\sigma$) vs. asymmetric `0.20_0.18` ($\sigma=744.7$, $+0.102\pm 0.020\sigma$) $\rightarrow$ gain **`1.003x`** (mock bootstrap 90% CI `[1.003, 1.003]`, joint mock+cov 68% CI `[1.000, 1.006]`).
     - **Distinct local PNG ($f_{\rm NL}^{\rm loc}=+50$, `64` boxes):** matched `0.18` ($\sigma=54.7$, $+0.174\pm 0.034\sigma$, nonlinear recovery $\hat f_{\rm NL}=+59.0 = 117.9\%$) vs. `0.18_0.18` $\rightarrow$ gain **`1.000x`** (68% bootstrap `[1.000, 1.000]`).
     - **Distinct equilateral PNG ($f_{\rm NL}^{\rm eq}=+500$, `64` boxes):** matched `0.18` ($\sigma=705.0$, $+0.216\pm 0.032\sigma$) vs. `0.20_0.18` ($\sigma=704.2$, $+0.175\pm 0.032\sigma$, nonlinear recovery $\hat f_{\rm NL}=+630.6 = 126.1\%$) $\rightarrow$ gain **`1.001x`** (68% bootstrap `[1.001, 1.001]`).
     - Negative-$f_{\rm NL}$ suites (`-50`, `-500`) likewise give **`1.000x`** and **`1.000x`**.
   - **Matched Poisson covariance (`n_cov=1000`) & extended-$k$ check (`N_g=96^3, k_P <= 0.285, k_B <= 0.24`):** Replacing Gaussian covariance with matched Poisson 2LPT covariance keeps gains near unity (`1.017x` local, `1.005x` equilateral). Extending past the `k_B=0.18` ceiling to `k_P <= 0.285, k_B <= 0.24` still yields `1.000–1.004x` on `gb3_poiss` and `1.003x` on unclipped `gb3` (even where equilateral `gb3` breaks at `k_B=0.24` and caps at `0.21` while $P$ remains valid to `0.285`).
   - **Informative EFT priors, single-term roles, & non-Poisson generality (`solution.md` Secs. 5.3–5.4):** Under Poisson-centered EFT priors $A_{\rm shot,0}, B_{\rm shot} \sim \mathcal{N}(1, \sigma_c^2)$ (cf. Ivanov+2022, Philcox+2022), local gains stay $\le 1.027\times$ for $\sigma_c \ge 0.2$ (`1.085–1.098x` at fixed exact Poisson $\sigma_c=0$) and collapse to `1.000x` for $\sigma_c \ge 2$. On equilateral `gb3_poiss`, tighter priors ($\sigma_c \le 2$ for $f_{\rm NL}=0$; $\sigma_c \le 5$ for $+500$) and monotone-prefix selection cap matched cuts at `k=0.08` (`1.178–1.186x` / `1.067–1.076x`; monotone flat `1.436x` / `1.075x`), which component separation (`bstoch_diagnostics.json`) traces to non-perturbative `max(1+dg_x, 0)` void-rectification clipping (`12.8%` clipped cells; `+0.406 sigma` even with Gaussian noise), not pure Poisson shot noise (`-0.023 ± 0.051 sigma` local, `-0.118 ± 0.038 sigma` equilateral at `0.18`), confirmed by a nearly clip-free (`b1E=1.3`, `frac_neg=1.24%`) control suite (`lowclip_check.json`) where the bump vanishes (`+0.008` to `+0.066 sigma`) and both unconstrained and monotone-prefix gains stay `1.000–1.018x` (local) and `1.017–1.035x` (equilateral) for all $\sigma_c\in[0,\infty]$. Single-term 7-parameter ablations show $B_{\rm shot}$ controls local squeezed triangles (`k=0.18` bias `+0.03/+0.07 sigma`) while $A_{\rm shot,0}$ controls equilateral high-$k$ triangles (`-0.20/-0.12 sigma`). A 4-tracer non-Poisson test (`nonpoisson_test.json`) shows tight Poisson priors ($\sigma_c\le 1\text{--}2$) severely bias realistic super-Poisson (`sat_local`, up to $\pm 6.5\sigma$) and sub-Poisson (`sub_erlang`, $\pm 1.5\sigma$) tracers — justifying flat or wide ($\sigma_c\ge 5$) priors — while finite-radius 1-halo satellites (`sat_1halo`, $R_{\rm 1h}=3.5\,h^{-1}\mathrm{Mpc}$) break 8p at `k=0.10–0.12` (still `1.000–1.015x` asym gain) and are restored to `k=0.18` (`1.41–1.52x` tighter valid errors, `1.000–1.001x` asym gain) by adding the two 1-loop $k^2$-stochastic EFT counterterms.
2. **Correlator-organized field-level likelihood (`SM-FLP`):** In an exact 3-mode test at moderate coupling, the globally positive-definite matrix-exponential conditional covariance $C_{HH}(\delta_S)=W_2^{1/2}\exp[M(\delta_S)]W_2^{1/2}$ ($\mathrm{tr}\,M=0$) reduces score bias $27\times$ vs. $O(M^2)$ (`b/s = -0.0030` vs. `-0.0819`) and tightens $\sigma_G$ $3.83\times$ vs. `hyb-FLP` (`2.84` vs. `10.88`; exact FLI `2.65`). In 3D (`N_g=48^3, k_P=0.14, f_NL=0`), we find 100% (`20/20`) Edgeworth negativity at $k_S=0.06\text{--}0.10$ and marginalized `P+wSM` indistinguishable from `P_full`, so no 3D recovery over `P_full` is claimed.
3. **Exact 3D Yoshida HMC (`N_g=32^3, k_F=0.095, f_NL=0`):** Confirms local `MAP+Wiener-det` (`+0.2447`) retains large nonlinear Hessian bias vs. converged 3D HMC (`+0.0362 ± 0.0393`).

## Key Files

- `solution.md` — full technical report, derivations, tables, and limitations.
- `result.json` — machine-readable claim, verification summary, and open problems.
- `run_pb_analysis.py` — shared $f_{\rm NL}=0$ `FastPM` $P+B$ pipeline (8-param primary with `A_shot0, B_shot`, plus 6-param and Gaussian-$f_{\rm NL}$-prior ablations; supports `--postprocess-only`).
- `run_nonzero_fnl_pb.py` — distinct nonzero-$f_{\rm NL}$ (`+50/+500` and `-50/-500`) PNG suites and exact nonlinear profile-likelihood recovery.
- `run_ablations.py` — covariance, OC/OC2, convergence, joint bootstrap, template robustness, and informative stochastic-bispectrum prior sweeps.
- `run_bstoch_diagnostics.py` — void-clipping vs. pure-Poisson separation, 1000-box Poisson covariance check, and extended-$k$ (`N_g=96^3, k_P<=0.285, k_B<=0.24`) test.
- `run_lowclip_check.py` — nearly clip-free (`b1E=1.3`, `frac_neg=1.24%`) Poisson-sampled FastPM control check (`lowclip_check.json`).
- `run_nonpoisson_test.py` — non-Poisson super-Poisson (`sat_local`, `sat_1halo`) and sub-Poisson (`sub_erlang`) stochasticity & 10-param $k^2$-stochastic counterterm test (`nonpoisson_test.json`).
- `run_nonlinear_8p_check.py` — full nonlinear 8-parameter $\chi^2$ minimization verifying the linearised bias approximation to $\le 0.057\sigma$ (`nonlinear_8p_check.json`).
- `run_posbias_check.py` — strictly positive PATCHY/BORG-style Eulerian power-law bias test at fiducial $b_{1E}\approx 2.0$ (`frac_neg=0.13%`, `posbias_check.json`).
- `run_bonus_ablations.py`, `run_n32_matched_pb.py`, `run_n48_matched_pb.py` — $\bar{n}$-scaling, $b_\phi$/$b_\psi$/$\Delta k_B$ ablations, and $N=32^3, 48^3$ matched baselines.
- `verify_theory.py`, `run_convergence.py`, `run_sm_quick_final.py`, `run_hmc_map_vs_exact.py` — exact 3-mode `SM-FLP`, `FastPM` convergence, 3D `SM-FLP`, and 3D Yoshida HMC benchmarks.
- `make_figures.py` — regenerates all figures in `figures/`.

## Quick Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# Fast postprocessing from saved arrays (~1.5 min):
python3 run_pb_analysis.py --postprocess-only
python3 run_nonzero_fnl_pb.py --postprocess-only
python3 run_nonzero_fnl_pb.py --postprocess-only --tag neg
python3 run_ablations.py
python3 make_figures.py

# Full end-to-end simulation commands are listed in Section 8 of solution.md.
```

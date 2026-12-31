# PC-010027 — High-Reynolds-Number Clustering Exponent Outside Droplet Slings

## Scope & Headline Summary

**Verdict: `partial`**

The breakdown of the weak-compressibility velocity-gradient formula at moderate $Re_\lambda$ was **already reported by Falkovich & Pumir (2004, *Phys. Fluids* 16, L47–L50)**, who found about $4\%$ agreement at $Re_\lambda = 21$ and $45\%$ deviation at $Re_\lambda = 47$ for $St \approx 0.1$ (as quoted in the supplement of Bätge, Fouxon & Wilczek 2023). This submission provides a **self-contained, reproducible low-Reynolds-number numerical check and extension** ($Re_\lambda = 9.7\text{–}78.0$, grids $64^3\text{–}160^3$, 11 deterministic forced 3D HIT DNS runs including 7 strictly isotropic runs over $Re_\lambda = 30.8\text{–}78.0$ plus independent seed replicates) together with an exact check of Eqs. (`Sals`)/(`SUr`), multifractal scaling bounds, and a within-study drift analysis of digitized Ireland, Bragg & Collins (2016) total-RDF data over $R_\lambda = 88\text{–}597$.

These low-$Re_\lambda$ runs **do not address the high-Reynolds limit** ($Re_\lambda \sim 600\text{–}10^4$), **do not establish an asymptotic power-law scaling exponent $\delta$** for $\alpha_{\mathrm{weak}}/St^2$, and **do not claim non-monotonicity** across $Re_\lambda$. Whether $\alpha^*(St) = \lim_{Re_\lambda \to \infty}\alpha(St, Re_\lambda)$ exists and its values for $Re_\lambda \approx 600\text{–}10^4$ remain open.

## Key Results (Synchronized with `solution.md` & `result.json`)

1. **Exact verification & correction of Eq. (`SUr`)**: Confirming Fouxon (2012) and exact 3D Kraichnan Fokker–Planck theory (`code/verify_theory.py`), $\alpha_{\mathrm{weak}} = +\tau^2 E_\phi(0)/|\lambda_3| = -\tau^2 E_\phi(0)/\lambda_3$ ($\phi = \omega^2 - s^2 = -\mathrm{tr}(A^2)$) has exact prefactor `1`, whereas `arXiv:2208.05384` Eq. (`SUr`) omits the minus sign (or $|\lambda_3|$) relative to Eq. (`Sals`) and repeats dummy indices $i,k$.
2. **Low-$Re_\lambda$ numerical check & extension ($Re_\lambda = 9.7\text{–}78.0$, $64^3\text{–}160^3$, $N_p = 1024$)**: Across all seven strictly isotropic runs ($|I_{\mathrm{diag}} - 1| \le 0.05$, $Re_\lambda = 30.8\text{–}78.0$), at $St = 0.10$ the relative excess $(\alpha_{\mathrm{weak}} - \alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}}$ is $+33.3\pm 12.8\%$ (`Re32_N96_conv`; $+34.4\pm 11.7\%$ on `Re32_N64`), $+51.7\pm 13.3\%$ (`Re40_N96`), $+31.9\pm 10.9\%$ (`Re46_N96`), $+26.8\pm 12.8\%$ / $+42.4\pm 24.4\%$ (`Re58_N128` / `Re58_N128_s2`), and $+38.6\pm 16.1\%$ (`Re75_N160`) with **0/1,024 caustics** across all 10 runs, consistent with Falkovich & Pumir (2004). Extending across $St = 0.02\text{–}0.30$, $St = 0.15$ and $0.20$ reach $+75.1\pm 18.9\%$ (also 0/1,024 caustics) and $+112.4\pm 22.9\%$ at $Re_\lambda = 78.0$, closely tracking Fouxon (2012) pre-caustic preferential-sampling depletion.
3. **Isotropy-filtered scaling check (no established $\delta$ claimed)**: Using the diagonal-gradient isotropy ratio $I_{\mathrm{diag}} = 5\sum_i \langle\hat{A}_{ii}^2\rangle$, the three lowest-$Re_\lambda$ runs (`Re14_N64`: $0.531$, `Re20_N64`: $0.826$, `Re25_N64`: $0.915$) exhibit forcing-band anisotropy and are excluded from primary scaling fits. Across the 7 strictly isotropic runs ($Re_\lambda = 30.8\text{–}78.0$, $I_{\mathrm{diag}} = 0.964\text{–}0.991$), $\hat{T}_\phi \approx 4.10$ is flat (slope $+0.015\pm 0.055$; pooled 5-$\nu$ $-0.001\pm 0.047$) while $\langle\hat{\phi}^2\rangle$ shows pre-asymptotic growth ($+0.247\pm 0.037$), yielding a weakly constrained low-$Re_\lambda$ effective slope for $\alpha_{\mathrm{weak}}/St^2$ of $\delta_{\mathrm{WLS}} = 0.256\pm 0.088$ ($\chi^2/\mathrm{dof} = 0.80$; pooled 5-$\nu$ WLS $0.244\pm 0.088$, OLS $0.232\pm 0.083$, 95% CI $[-0.032, +0.495]$; single-realization 5-run subsets $0.182\text{–}0.233\pm 0.113\text{–}0.115$). This is well below the $Re_\lambda \gtrsim 200$ asymptotic scaling regime and does not establish an asymptotic power-law $\delta$.
4. **Convergence & reproducibility checks**: Grid refinement `Re32_N64` ($k_{\max}\eta = 1.79$) $\to$ `Re32_N96_conv` ($2.74$) agrees within $0.9\%$ on $|\hat{\lambda}_3|$, $4.4\%$ ($0.5\sigma$) on $\hat{E}_\phi(0)$, and $5.1\text{–}8.3\%$ ($\le 1.6\sigma$) on $\alpha_{\mathrm{Lyap}}$; halving the fluid+particle timestep (`dt = 0.006 -> 0.003`) agrees within $0.39\%$ on $|\hat{\lambda}_3|$, $0.12\%$ on $\hat{E}_\phi(0)$, and $0.16\text{–}2.4\%$ ($\le 0.38\sigma$) on $\alpha_{\mathrm{Lyap}}$; `Re46_N96` vs `Re46_N96_s2` agree within $0.6\sigma$ (`St=0.10` excess `+31.9%` vs `+33.9%`, 0/1024 caustics), and independent seeds `Re58_N128` vs `Re58_N128_s2` agree within $\le 1.4\sigma$; the isotropic $\delta$ slope varies by $<0.01$ (`0.252–0.261`) across lag cutoffs $T_{\max} = 5\text{–}20\,\tau_\eta$.
5. **Within-study Ireland et al. (2016) trends**: Digitized total-RDF $c_1$ ($R_\lambda = 88\text{–}597$, including slings) shows no detected log-drift at $St = 0.05, 0.10$ ($p = 0.78, 1.00$), monotonic decrease at $St = 0.30\text{–}0.70$ ($p = 0.001\text{–}0.006$), and monotonic increase at $St = 2.0, 3.0$ ($p \le 0.002$). Cross-dataset offsets against Bec et al. (2006, $R_\lambda = 185$) are not like-for-like (fluid tracer $|\hat{\lambda}_3|$ already differs by $+15.8\%$ vs `Re75_N160`) and do not establish non-monotonicity.

## Repository Contents

- `solution.md` — Complete writeup, derivations, DNS tables, convergence checks, literature analysis, and caveats.
- `result.json` — Structured claim, verification record, closest prior results, weakest step, and open questions.
- `code/` — Self-contained DNS solver (`hit_dns_solver.py`), suite driver (`run_dns_suite.py`), 3D/6D Oseledets/QR analyzer (`lyapunov_integrator.py`, `analyze_dns.py`), scaling & figure pipeline (`fit_scaling.py`), solver convergence check (`verify_dns_convergence.py`), symbolic/multifractal check (`verify_theory.py`), synthetic benchmarks (`benchmark_synthetic.py`), and literature analysis (`analyze_literature.py`).
- `data/` — Exact deterministic run parameters/seeds (`dns_run_configs.json`), 11-run DNS analysis (`dns_analysis_all11.json`), scaling summary (`scaling_summary_all11.json`), convergence/theory/benchmark/literature JSONs, and digitized CSVs (`ibc16_fig22b_digitized.csv`, `ibc16_fig22b_curves.csv`, `bec06_R185_digitized.csv`).
- `figs/` — Summary plots (`fig1_crossover_weak_vs_lyap.png`, `fig2_synthesis_Re13_to_597.png`, `fig3_Ephi_scaling_and_prefsampling.png`) and vector-digitization verification overlays (`ibc16_fig22b_verify.png`, `bec06_verify.png`).

## Reproduction

```bash
python3 code/hit_dns_solver.py --self-test
NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 \
  python3 code/run_dns_suite.py --config data/dns_run_configs.json --out-dir dns_runs --threads 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 code/analyze_dns.py --base-dir dns_runs \
    --runs Re14_N64 Re20_N64 Re25_N64 Re32_N64 Re32_N96_conv Re40_N96 Re46_N96 Re46_N96_s2 Re58_N128 Re58_N128_s2 Re75_N160 \
    --conv-runs Re20_N64 Re32_N64 Re46_N96 Re58_N128 --out data/dns_analysis_all11.json
python3 code/fit_scaling.py --dns-json data/dns_analysis_all11.json --data-dir data --out-json data/scaling_summary_all11.json --fig-dir figs
python3 code/analyze_literature.py --data-dir data --out data/literature_analysis.json
python3 code/verify_theory.py --out data/theory_verification.json
python3 code/benchmark_synthetic.py --out data/benchmark_results.json
NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 python3 code/verify_dns_convergence.py --dns-json data/dns_analysis_all11.json --out data/dns_solver_convergence.json
```

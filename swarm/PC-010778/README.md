# PC-010778: Reanalysis of Channel-Flow Turbulent-Band Lifetimes

**Verdict:** `partial` (statistical and stochastic-process reanalysis of published DNS and experimental datasets; no new 3D Navier–Stokes DNS).

## Summary of Revised Results

### Prior published baseline
- **Wu & Song (2025, 2026)** report approximately exponential post-transient survival curves for length-capped bands over $Re = 630\text{--}670$, caution that their $Re = 670$ point ($L = 110\,h$, $r = 22$) may underestimate the saturated lifetime, and conclude qualitatively that the current $Re$ range and uncertainties cannot determine the $\tau(Re)$ scaling law.
- **Mukund et al. (2025)** report non-exponential aging ($k = 5.9\text{--}9.5$) for undamped stripes at $Re = 600\text{--}630$.
- **Xu & Song (2022)** measured length-dependent exponential lifetimes for shorter length-capped bands ($L = 38, 54, 69\,h$), and **Gomé et al. (2020)** established double-exponential scaling in a narrow $24^\circ$ tilted periodic domain.

### What this reanalysis adds
1. **Censored-MLE scaling-law discriminability, five-point lack-of-fit audit, and DNS cost bounds** ([solution.md](solution.md) Section 5, `analysis_mle_discriminability.py`, `data/mle_results.json`, `fig_mle_discriminability.png`):
   - Validated on Gomé et al. (2020) decay lifetimes ($\Delta\mathrm{AIC}(L2-L1) = -11.73$; $-11.86$ at text $r_{900}=10$).
   - **Four verified length-saturated points ($Re = 630, 640, 655, 660$):** all six candidate scaling laws fit well ($p_{\mathrm{GoF}} = 0.41\text{--}0.69$) and are indistinguishable ($\Delta\mathrm{AIC}(L2-L1) = +0.561$; log-quadratic $\hat c = +0.00069, p = 0.43$; power-law $Re_c$ 95% CI $[680.2, \infty)$).
   - **Three Wu & Song (2026) points alone ($Re = 655, 660, 670$):** simple exponential fits without significant deviation ($G^2 = 2.64, \mathrm{dof}=1, p = 0.104$; exact Type-I censored MC $p = 0.103$; $\Delta\mathrm{AIC}(L2-L1) = +0.267$).
   - **All five pooled points as used ($Re = 630\text{--}670$, inferred $r = [78, 50, 53, 24, 22]$):** **a single simple exponential is itself rejected ($G^2 = 13.98, \mathrm{dof}=3, p = 0.0029 \approx 0.003$; exact Type-I/Type-II MC $p = 0.0030\text{--}0.0031$; double-exponential $G^2 = 36.32, p < 10^{-7}$).** A smooth global log-quadratic curve also fails goodness-of-fit ($G^2 = 7.08, \mathrm{dof}=2, p = 0.029$), so overdispersion-adjusted $F$-tests for smooth quadratic curvature across the full range are nonsignificant ($F_{1,2} = 1.95, p = 0.30$; WLS $p = 0.27$). Critically, the five points **cannot distinguish a downward bias at the potentially undersaturated $Re = 670$ ($L = 110\,h, r = 22$) point from a genuine downward change in slope above $Re = 660$**: a continuous piecewise-linear slope break at $Re = 660$ (slope $0.1575 \to 0.0508$) fits **identically** to a single-point $Re = 670$ offset ($G^2 = 0.79, \mathrm{dof}=2, p = 0.674$; LRT vs. L1 $2\Delta\ell = 13.19, p = 2.8\times 10^{-4}$; a break at $Re = 655$ also passes GoF with $G^2 = 3.85, p = 0.146$).
   - Exact Fisher information $I(\eta) = \mathbb{E}[r]$ (MC verified to $0.14\%\text{--}0.33\%$), optimal right-censoring time $T^*(Re)$ ($T^* = 15{,}542$ at $Re = 670$, within $3.6\%$ of Wu & Song's $15{,}000$), and KKT-verified KL-optimal DNS convective-time budgets for $80\%$ power at $\alpha = 0.05$: $1.81\times 10^6$ standalone / $7.25\times 10^6$ equal-KL Vuong at $Re_{\max} \ge 670$ under the steep 4-pt double-exponential slope ($b_2 = 0.02045$), vs. $\ge 3.61\times 10^7$ / $1.44\times 10^8$ at $Re_{\max} \ge 770$ under a gentler Gomé-like slope ($b_2 = 0.00396$).
2. **Aging vs. delayed-memoryless tests and stochastic modeling** ([solution.md](solution.md) Section 4, `analysis_aging_vs_delayed.py`, `data/aging_results.json`, `fig_aging_analysis.png`):
   - Exact individual post-$t_0$ decay times extracted from six Wu & Song (2026) length-capped survival curves reproduce all six published MLE lifetimes to $0.001\%\text{--}0.20\%$ and give right-censored Weibull MLEs $k = 0.850\text{--}1.105$ (95% CIs exclude $k \ge 1.52$; pooled common-$k$ MLE $\hat k = 0.973$, 95% CI $[0.869, 1.084]$ across 246 decays).
   - Interval-censored multinomial fits to Mukund et al. (2025) Fig. 2(b,c) strongly reject delayed pure-exponential decay even with free $(t_0, \tau_{\mathrm{mem}})$ and under overdispersion-adjusted QAIC ($\Delta\mathrm{QAIC} = +29.6\text{--}+88.1$ across $N_w$ and $N_s$). A phenomenological Gompertz curve fits comparably to Weibull ($\Delta\mathrm{QAIC} = -2.83/-2.73$ at $Re = 630$); **no quantitative length-scale agreement with the saturating length-capped DNS calibration is claimed** (the saturating DNS model has no single hazard length, with $L_{s,\mathrm{eff}}$ ranging from $4.0\text{--}4.3\,h$ at $L=38\,h$ and $11.4\text{--}11.6\,h$ at $L=54\,h$ to $336.1\text{--}490.1\,h$ at $L=110\,h$ and $>600\,h$ for $L \ge 120\,h$, while other DNS fits span $6.7\text{--}16.5\,h$, and Mukund's Fig. 1 growth rate is an ensemble average of total turbulent length including shed pieces and new stripes rather than a single stripe's shrink speed).
   - Converged 1D Fokker–Planck PDE modeling (mass-conserving reflecting BC verified, 1600-cell convergence $L_\infty = 9.6\times 10^{-4}$) shows naive extrapolation of length-capped $\tau_{\mathrm{sat}}(Re)$ falls $10\times\text{--}600\times$ below Mukund Table 1 ($k = 1.00$), while buffered constant-drift shrinkage ($\tau_{\mathrm{sat}}=10^5, L_0 \sim U(120,240)$, matching the $h=0$ absorbing-wall control and bounded above by the $|v|$-invariant $D=0$ limit $k_{\mathrm{eff}} = 4.73$) accounts for $\sim 31\text{--}60\%$ of $(k-1)$ at $D=0.3$ (and at most $44\text{--}76\%$ in the $D=0$ limit), leaving substantial residual intrinsic aging; chipping-jump Monte Carlo calibrated to Wu & Song (2026) Fig. 1(a) shows undamped fluctuating bands above $L_c$ recover memoryless decay ($k_{\mathrm{post}} = 0.99\text{--}1.01$) asymptotically.

## Files

- `solution.md` — full technical writeup and tables
- `result.json` — structured summary of claim, open questions, and verification
- `ISSUE.md` — revised issue title and body
- `RESPONSE.md` — review response
- `reproduce.sh` — end-to-end deterministic reproduction script (~3 min on 1 CPU core)
- `analysis_mle_discriminability.py` — censored-MLE fits, five-point diagnostics, Fisher bounds, optimal DNS designs
- `analysis_aging_vs_delayed.py` — length-capped Weibull bounds, Mukund survival fits, 1D Fokker–Planck PDE, chipping-jump MC
- `extract_data.py`, `extract_mukund_details.py` — PyMuPDF vector-graphics extraction scripts
- `data/extracted_data.json`, `data/extracted_data_clean.json` — bundled vector-extracted datasets
- `data/mle_results.json`, `data/aging_results.json` — reproducible numerical outputs
- `fig_mle_discriminability.png`, `fig_aging_analysis.png` — publication-quality summary figures

## Reproduction

```bash
bash reproduce.sh
```
Regenerates `data/aging_results.json`, `data/mle_results.json`, `fig_aging_analysis.png`, and `fig_mle_discriminability.png` deterministically from `data/extracted_data_clean.json` on 1 CPU core in ~3 minutes. To re-extract directly from local copies of the four source PDFs, run `PDF_DIR=/path/to/pdfs bash reproduce.sh`.

# PC-011566 · Quantitative relation between tunneling-state density and the soft-mode spectrum

This folder contains the revised partial solution to Physics Commons problem **PC-011566**.

## Summary of main findings

- **Scaled-up matched $E<W$ test (460 configurations, 7 ensembles across IPL12, IPL6, and TLJ at $N=500$, $\rho=0.58$):** Scaling the library and introducing a 3-temperature Langevin exploration ladder populates both Ji’s exact nonlinear-mode band $\sqrt{8/3}\le x\le\sqrt3$ in $u=\omega/\omega_D\in[0.04,0.16]$ (30/585 distinct modes in $I$; 1–8 hits in every ensemble, with no Gaussian smoothing) and direct clean single-barrier bistable TLS counts strictly inside $E<W$ with matched avoided-crossing tunneling cutoffs $\Delta_0^{\rm exact}\ge\Delta_{\min}$.
- **Density comparison & exploration convergence:** In strictly in-support windows ($u_0\in I$, $E<W$, $\Delta_{\min}=10^{-4}W$), pooled baseline direct-to-Ji ratios are $K/\mu_{\rm Ji}=0.52$ ($4/7.65$ in $[0.05,0.70)W$ at $\Lambda=0.0156$) and $0.46$ ($5/10.88$ in $[0.10,0.50)W$ at $\Lambda=0.025$) using $A_4^{(1)}\omega_0^4$, or $0.038$ and $0.132$ using direct nonparametric $D_L^{\rm emp}(\omega_0)$ (`check_empirical_dos.py`). At $\Lambda=0.040$ ($[0.05,0.70)W$, $K=24$), $\widehat n_{\rm direct}/\widehat n_{\rm Ji}$ falls monotonically with annealing in IPL12 ($2.72\to0.67\to0.21$; $0.91\to0.25\to0.12$ with $D_L^{\rm emp}$) and IPL6 ($0.66\to0.26$) across four decades of $\Delta_{\min}/W$. A 4× exploration-time convergence check (`analyze_exploration_convergence.py`, `data/scaled_tconv_paths.zip`) shows unsaturated linear path growth ($4.6\times$ and $3.9\times$) and rising $R$ in IPL12 $T_p=0.18$ ($0.21\to0.43$ at $\Lambda=0.040$; $0.10\to0.48$ vs. $1.55$ at $\Lambda=0.060$), confirming baseline counts are finite-time lower bounds.
- **Microscopic breakdown & cross-ensemble decomposition:** All 65 strict bistable TLS hits across $\Lambda=0.0156\text{--}0.060$ violate single-minimum quartic assumptions ($V_b/V_b^{\rm SPM}=4.8\text{--}8.2$, $s_{\max}/s_{\max}^{\rm SPM}=1.9\text{--}2.2$, $\chi_{\rm MEP}/\chi_*=0.18\text{--}0.55$, $S_{\rm WKB}^{\rm exact}/\ln(W/E)=3.7\text{--}7.6$, hop–QLM overlap decreasing with curvilinearity, and only 2/17 at $\Lambda=0.040$ / 0/19 at $\Lambda=0.060$ reference-attached hops inside Ji’s local band). An exact cross-ensemble factorization (`decompose_density.py`) shows small-asymmetry concentration (5–10× higher in IPL6 than TLJ) and barrier height $V_b$ dominate cross-model $n_0^{\rm direct}$ variation.
- **Withdrawn pilot claims:** The originally posted kernel-smoothed density ratios and out-of-domain ($E\ge W$) comparisons from the 30-configuration pilot remain withdrawn; the pilot audit and `data/raw.zip` are retained for traceability.
- **Open limitations:** Finite-size harmonic scaling ($\alpha_{\rm MLE}=0.20\text{--}0.82<4$ at $N=500$), finite-time thermal search completeness across deep stability, and comparison with experimental specific-heat data remain open.

## Key files and verification

- `solution.md` — full write-up, tables, figures, and limitations.
- `result.json` — structured claim, verification summary, and open questions.
- `report.md` — reproduction details, file inventory, and environment versions.
- `data/raw.zip` — committed 30-configuration pilot archive (verified by `verify.py`).
- `data/scaled_raw.zip` — committed 460-configuration scaled-up archive (verified by `verify_scaled.py`).
- `tls_explorer_scaled.cpp`, `explore_scaled.sh`, `analyze_scaled.py`, `plot_scaled.py`, `verify_scaled.py`, `test_scaled_methods.py` — scaled-up simulation, analysis, plotting, and independent verification pipeline.
- `tls_explorer.cpp`, `explore.sh`, `analyze_tls.py`, `analyze_tls_v2.py`, `dw_micro_analysis.py`, `audit_steps.py`, `summarize_and_plot.py`, `plot_v2_and_micro.py`, `verify.py`, `test_methods.py` — retained pilot audit pipeline.

Quick verification from this directory:

```bash
python3 test_methods.py
python3 test_scaled_methods.py
python3 verify.py
python3 verify_scaled.py
```

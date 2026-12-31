# PC-011566 Revision Report

## Main result

We scaled the 3D swap-prepared glass library from 30 to 460 configurations across seven ensembles spanning three $C^2$-smoothed interaction laws—IPL12 ($T_p=0.70,0.35,0.18$), IPL6 ($T_p=0.35,0.09$), and attractive TLJ ($T_p=0.70,0.18$) at $N=500$, $\rho=0.58$—and introduced a 3-temperature Langevin exploration ladder plus exact avoided-crossing tunneling splittings $\Delta_0^{\rm exact}=\min_\alpha[\epsilon_1(\alpha)-\epsilon_0(\alpha)]$. This resolves both terms of Ji's zero-parameter band relation $n_0=C_0 D_L(\omega_0)f(\omega_0)$ inside strictly valid energy windows $E<W$ with matched $\Delta_0^{\rm exact}\ge\Delta_{\min}$, replacing the inconclusive $0/0$ pilot while keeping the earlier withdrawn KDE and out-of-domain comparisons documented for traceability.

1. **Populated nonlinear-mode band across all seven ensembles:** Of 901 converged harmonic starts (762 distinct nonlinear directions, 585 in $I=[0.04,0.16]$), 30 lie in Ji's exact band $\sqrt{8/3}\le x\le\sqrt3$ (1–8 hits in every ensemble; $\widehat f_{\rm band}(0.10)=0.36\text{--}1.65$, zero Gaussian smoothing).
2. **Matched strictly-$E<W$ density test:** In fully in-support windows ($u_0\in I$, $E<W$, $\Delta_{\min}=10^{-4}W$), pooled single-barrier bistable TLS counts match Ji's $A_4^{(1)}\omega_0^4$ prediction within a factor of $\sim2$: $K=4$ vs. $\mu_{\rm Ji}=7.65$ ($K/\mu_{\rm Ji}=0.52$) in $[0.05,0.70)W$ at $\Lambda=0.0156$, and $K=5$ vs. $10.88$ ($0.46$) in $[0.10,0.50)W$ at $\Lambda=0.025$. Evaluating Ji Eq. (9) directly with nonparametric empirical $D_L^{\rm emp}(\omega_0)$ (`check_empirical_dos.py`, `data/scaled_empirical_dos.csv`) removes the $\omega_{\rm fit}>\omega_{T1}$ phonon-hybridization underestimate and reduces pooled $K/\mu_{\rm Ji}^{\rm emp}$ to $0.038$ ($4/104.8$) at $\Lambda=0.0156$, $0.132$ ($5/37.9$) in $[0.10,0.50)W$ at $\Lambda=0.025$, and $0.212$ ($24/113.1$) at $\Lambda=0.040$. At $\Lambda=0.040$ ($[0.05,0.70)W$, $K=24$ vs. $50.30$, $K/\mu_{\rm Ji}=0.48$, unchanged on a 1,000-point grid), $\widehat n_{\rm direct}/\widehat n_{\rm Ji}$ decreases systematically with annealing in IPL12 ($2.72\to0.67\to0.21$; $0.91\to0.25\to0.12$ with $D_L^{\rm emp}$) and IPL6 ($0.66\to0.26$) across four decades of $\Delta_{\min}/W$ ($10^{-6}\text{--}10^{-2}$), and 95% $K+f$ intervals exclude unity from below at $\Lambda=0.060$ for IPL12 $T_p=0.18$ ($0.063$, $[0.003,0.696]$) and IPL6 $T_p=0.09$ ($0.115$, $[0.017,0.665]$).
3. **4× exploration-time convergence check:** Re-running 20 configurations each of IPL12 $T_p=0.70$ and $0.18$ at 4× MD duration (`3600` steps/replica, `analyze_exploration_convergence.py`, `data/scaled_tconv_paths.zip`, `data/scaled_tconv.json`) shows nearly linear growth in single-barrier paths ($4.6\times$ and $3.9\times$) and rising $K$ in IPL12 $T_p=0.18$ ($R_{A_4}: 0.21\to0.43$ at $\Lambda=0.040$; $0.10\to0.48$ vs. $1.55$ in $T_p=0.70$ at $\Lambda=0.060$), confirming baseline counts are finite-time lower bounds.
4. **Microscopic breakdown & cross-ensemble decomposition:** Across all 65 strict bistable TLS hits ($\Lambda=0.0156\text{--}0.060$), real NEB barriers exceed $V_b^{\rm SPM}=3\omega_0^4/(8\chi_*)$ by a median factor of $4.8\text{--}8.2$, arc lengths exceed $s_{\max}^{\rm SPM}=2\sqrt3\,\omega_0/\sqrt{\chi_*}$ by $1.9\text{--}2.2\times$, effective MEP quartic stiffness $\chi_{\rm MEP}=384V_b/s_{\max}^4$ is $0.18\text{--}0.55\chi_*$, exact 1D WKB actions exceed $\ln(W/E)$ by $3.7\text{--}7.6\times$, spatial overlap with localized cubic modes drops with path curvilinearity $s_{\max}/\delta$ (median $0.26\text{--}0.65$), and only 2/17 ($\Lambda=0.040$) and 0/19 ($\Lambda=0.060$) reference-attached TLS lie in Ji's local band along the hop direction. An exact cross-ensemble factorization (`decompose_density.py`, `data/scaled_decomposition.json`) shows small-asymmetry concentration near zero (5–10× higher in IPL6 than TLJ) and barrier height $V_b$ dominate cross-model $n_0^{\rm direct}$ variation ($\rho_S=+0.79\text{--}0.96$ and $-0.86\text{--}-0.93$).

## Reproduction

Run from the `submission/` directory with Python 3.10+, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, and `g++` (C++17 + OpenMP):

```bash
# 1. Unit tests and independent verification of both pilot (data/raw.zip) and scaled (data/scaled_raw.zip) archives
python3 test_methods.py
python3 test_scaled_methods.py
python3 verify.py
python3 verify_scaled.py

# 2. Rebuild all tables and figures from the committed raw archives
python3 summarize_and_plot.py
python3 analyze_scaled.py --workers 2
python3 plot_scaled.py

# 3. Full regeneration from seeds (C++ simulations -> analysis -> verification)
bash explore.sh replay_pilot
bash explore_scaled.sh replay_scaled
python3 analyze_scaled.py --from-explorer replay_scaled --out rebuilt_scaled --workers 2
python3 plot_scaled.py
python3 verify_scaled.py --root rebuilt_scaled
```

## Key files

- `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`, `README.md`, `report.md`: revised solution, platform issue replacement, reviewer reply, folder overview, and reproduction report.
- `data/raw.zip` (2.5 MB): original 30-configuration pilot configurations and NEB tables, verified by `verify.py`.
- `data/scaled_raw.zip` (10 MB): 460 compact exact double-precision configurations (`.cbin`), NEB path tables (`double_wells.csv`), skipped high-$|\Delta E|$ logs (`skipped_high_dE.csv`), and low-$|\Delta E|$ unit hop vectors (`hop_vecs.bin`), verified by `verify_scaled.py`.
- `data/scaled_modes.csv`, `data/scaled_comparison.csv`, `data/scaled_tls_hits.csv`, `data/scaled_ens_*.json`, `data/scaled_summary.json`: full scaled-up spectral, matched-bin, and microscopic outputs.
- `figures/fig1_ji_relation_test.png`, `figures/fig2_dw_micro_predictors.png`: retained pilot audit figures.
- `figures/fig3_scaled_ji_test.png`, `figures/fig4_microscopic_breakdown.png`: scaled-up band/density test and microscopic MEP-vs-SPM diagnostic figures.
- `tls_explorer_scaled.cpp`, `explore_scaled.sh`, `analyze_scaled.py`, `plot_scaled.py`, `verify_scaled.py`, `test_scaled_methods.py`: scaled-up simulation, analysis, plotting, and verification pipeline.

## Verification results

- `tls_explorer_scaled --test`: exact MC neighbor list matches brute-force sum (`mc_tr_err = 0`, `mc_sw_err < 1e-11`), Verlet forces match exact sum (`vl_err < 1.5e-13`), analytic forces match central finite differences (`< 6e-7`).
- `test_methods.py` (6/6 passed) and `test_scaled_methods.py` (3/3 passed, including exact avoided-crossing $\Delta_0$ and analytic WKB action on a tilted quartic double well).
- `verify.py`: verified all 56 pilot seeds, 28 domain checks, 488 path/$\Lambda$ records, step-size audit, and candidate ranks against `data/raw.zip`.
- `verify_scaled.py`: independently verified compact config energies, 901 modes, 762 distinct directions, 30/585 band hits in $I$, all 252 matched-bin rows (every row strictly $\Delta_{\min}<E_l<E_h<W$), and independently re-solved 1D Schrödinger levels and avoided-crossing $\Delta_0$ on all 80 TLS hits against `data/scaled_raw.zip`.

## Sources consulted

- W. Ji (2021), *Toward understanding the depletion of two-level systems in ultrastable glasses*, arXiv:2112.10105, https://arxiv.org/pdf/2112.10105 (Eqs. (1)–(10), Fig. 2, Table I, and SI).
- V. C. Mocanu, D. Richard, and E. Lerner (2023), *J. Chem. Phys.* / arXiv:2209.09579, https://arxiv.org/html/2209.09579v3.
- S. Ciarella et al. (2023), *Nat. Commun.* / arXiv:2212.05582, https://arxiv.org/pdf/2212.05582.
- H. Cang and Y. Wang (2026), *Tunnelling two-level systems in glasses arise locally without spatial geometry*, arXiv:2612.13895, https://arxiv.org/pdf/2612.13895.
- D. Khomenko, C. Scalliet, L. Berthier, D. R. Reichman, and F. Zamponi (2020), *Phys. Rev. Lett.* 124, 225901.
- Open-source tools: `g++` (C++17/OpenMP), Python 3.10, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8.

## What remains open

- Testing larger system sizes ($N\ge2000$) where the harmonic localized mode spectrum enters a clean asymptotic $\omega^4$ scaling regime (at $N=500$, $\alpha_{\rm MLE}=0.20\text{--}0.82$).
- Decoupling intrinsic TLS depletion at deep annealing from finite-time thermal MD exploration completeness across deeper, equilibrated swap-MC stability series (including equilibrated low-$T_p$ TLJ).
- Calibrating an experimental observation-time scale and testing Ji's relation directly against low-temperature specific-heat measurements in real glasses.

# PC-015375: Recoherence versus Thermalization in Two Chaotic Spin Chains

**Verdict:** `partial` (finite-size numerical study for fixed-$\Delta t$ decoherent histories with growing length $L(t) = \lfloor t/\Delta t \rfloor$, plus an exact Weingarten–Haar benchmark).

## Summary of Main Result

Because complete orthogonal projectors make length-1 histories identically orthogonal ($G_{\max}(L=1) = 0$), the first overlap exceedance time satisfies the kinematic lower bound $t_{\mathrm{end}} \ge 2\Delta t$ ($L_{\mathrm{end}} \ge 2$) for every Hamiltonian, initial state, and projector choice. Consequently, crossings at $L = 2$ represent failure to decohere at that step size $\Delta t$ rather than recoherence, and 'at or after' entries with $2\Delta t \ge t_{0.1}$ are kinematically forced.

Resting the time-ordering conclusion strictly on **dynamically decided** cases that decohere at $L = 2$ ($G_{\max}^{\mathrm{all}}(L=2) \le \epsilon$, hence $L_{\mathrm{end}}^{\mathrm{all}} \ge 3$) with $2\Delta t < t_{0.1}$, finite-size exact diagonalization and sparse Chebyshev simulations on two non-integrable 1D spin-$1/2$ chains find $t_{\mathrm{end}}$ **before**, **near**, or **after** the local/coarse thermalization time $t_{0.1}$ at $\epsilon = 0.30$, depending on $\Delta t$, initial state, and projectors:

- **Tilted-field Ising OBC (`halfE`, $H_L - H_R > 0$, $J=1.0, h_x=-1.05, h_z=0.5, h_{z,0}=0.15$, $\epsilon = 0.30$):**
  - At $N = 12$ ($D = 4{,}096$) from the domain-wall state `DW` (exact ED thermalization $t_{1/e} = 7.0$, $t_{0.1} = 12.75$), all three orderings occur within a single chain, size, state, and projector as $\Delta t$ varies inside $2\Delta t < t_{0.1}$ (all with $G_{\max}(2) \le 0.182$):
    - **Before both $t_{1/e}$ and $t_{0.1}$:** $\Delta t = 1.0$ gives $t_{\mathrm{end}}^{\mathrm{all}} = 3.0$ ($L = 3$, $G_{\max}(2) = 0.182$) and $t_{\mathrm{end}}^{\mathrm{typ},0.90} = 5.0$ ($L = 5$, after multi-branch decoherence with $k_{90} = 3, 4$ before crossing at $k_{90} = 6$).
    - **Near $t_{0.1}$:** $\Delta t = 2.0$ gives $t_{\mathrm{end}}^{\mathrm{all}} = 14.0$ ($L = 7$, $1.10\,t_{0.1}$, $G_{\max}(2) = 0.123$) and $t_{\mathrm{end}}^{\mathrm{typ},0.90} = 16.0$ ($L = 8$, $k_{90} = 53$).
    - **After $t_{0.1}$:** $\Delta t = 5.0$ gives $t_{\mathrm{end}}^{\mathrm{all}} = t_{\mathrm{end}}^{\mathrm{typ},0.90} = 40.0$ ($L = 8$, $3.14\,t_{0.1}$, $G_{\max}(2) = 0.051$, $k_{90} = 118$).
  - Extending `halfE` to $N = 14$ ($D = 16{,}384$; `DW` $t_{1/e} = 12.75$, $t_{0.1} = 21.5$) confirms the same transition: $t_{\mathrm{end}}^{\mathrm{all}} = 3.0$ at $\Delta t = 1.0$ ($0.14\,t_{0.1}$, $t_{\mathrm{end}}^{\mathrm{typ},0.90} = 5.0$), $18.0$ at $\Delta t = 2.0$ ($0.84\,t_{0.1}$), and $>40.0$ at $\Delta t = 5.0$ ($>1.86\,t_{0.1}$, with even $2\Delta t = 10.0 < t_{1/e}$). At $\Delta t = 1.0$, $N = 10$ `DW` ($t_{\mathrm{end}}^{\mathrm{all}} = 3.0$ vs $t_{1/e} = 3.6$, $t_{0.1} = 8.0$) and $N = 10, 12$ `Neel` also cross at $L = 3$ before both $t_{1/e}$ and $t_{0.1}$, whereas `Haar+` at $\Delta t = 2.0, 5.0$ crosses after $t_{0.1}$ ($N = 10$: $16.0$ vs $8.6$; $N = 12$: $>20.0, >40.0$ vs $11.5$; $N = 14$: $>40.0$ vs $16.25$).
- **PBC NNN-XXZ ($\Delta_1 = 0.8, \Delta_2 = 0.5$, half-chain magnetization imbalance $S_z^L - S_z^R > 0$, $\epsilon = 0.30$):**
  - At fixed $N = 14$ ($D = 3{,}432$) and fixed $\Delta t = 2.5$ ($2\Delta t = 5.0 < t_{0.1}$ and $G_{\max}(2) \le 0.166$ for all three states), changing only the initial state switches dynamically from **before** $t_{0.1}$ for `DW` ($t_{\mathrm{end}}^{\mathrm{all}} = 12.5$, $L = 5$, $t_{\mathrm{end}}^{\mathrm{typ},0.90} = 17.5$ vs $t_{0.1} = 19.50$; and $20.0$ **near** $t_{0.1}$ at $\Delta t = 4.0, 5.0$) to **after** $t_{0.1}$ for `MidE` ($17.5$ vs $6.00$) and `Haar+` ($22.5$ vs $5.50$).
  - At $N = 16$ ($D = 11{,}440$), `DW` crosses dynamically **before** $t_{0.1} = 167.0$ across $\Delta t = 2.5, 5.0, 10.0, 20.0$ ($t_{\mathrm{end}}^{\mathrm{all}} = 17.5, 45.0, 70.0, 120.0$; $t_{\mathrm{end}}^{\mathrm{all}} = 15.0 < t_{1/e} = 17.0$ at $\epsilon = 0.10, \Delta t = 5.0$), while `MidE` ($\Delta t = 2.5, 3.0$: $12.5, 21.0$ vs $8.0$) and `Haar+` ($\Delta t = 2.0, 2.5$: $>16.0, >20.0$ vs $7.0$) cross **after** $t_{0.1}$.
- **Analytical benchmark and local-chain mechanisms:** For independent Haar-random step unitaries, we prove an exact Weingarten $\tanh$-addition closed form for the annealed Petz purity of a history suffix and obtain the Rayleigh union-bound benchmark $L_{\mathrm{end}}^{\mathrm{Haar}} \approx \frac{1}{2} + \sqrt{\frac{1}{4} + \epsilon^2 D/\ln 2}$. In the local spin chains, energy-shell compression ($D_{\mathrm{eff}} \ll D$) and persistent spectral outliers of $T_x = \Pi_x U_{\Delta t} \Pi_x$ (surviving inside bulk microcanonical shells `BULK_50`) shorten recoherence below the Haar benchmark. Full kinematic-floor audits of all stored runs and the small-$\Delta t$ $L=2$ failure-to-decohere analysis are given in `solution.md` (§6.1, §6.3, Table 6.1).

## Headline Dynamically Decided Cases ($\epsilon = 0.30$)

| Model / Projector | $N$ | State | $\Delta t$ | $2\Delta t$ | $t_{1/e}$ | $t_{0.1}$ | $G_{\max}(2)$ | $t_{\mathrm{end}}^{\mathrm{all}}$ ($L$) | $t_{\mathrm{end}}^{\mathrm{typ},0.90}$ ($k_{90}$) | Ordering |
|:---|---:|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| Ising `halfE` | 12 | DW | 1.0 | 2.0 | 7.00 | 12.75 | 0.182 | 3.0 (3) | 5.0 (6) | before both ($< t_{1/e}, t_{0.1}$) |
| Ising `halfE` | 12 | DW | 2.0 | 4.0 | 7.00 | 12.75 | 0.123 | 14.0 (7) | 16.0 (53) | near $t_{0.1}$ ($1.10\,t_{0.1}$) |
| Ising `halfE` | 12 | DW | 5.0 | 10.0 | 7.00 | 12.75 | 0.051 | 40.0 (8) | 40.0 (118) | after $t_{0.1}$ ($3.14\,t_{0.1}$) |
| Ising `halfE` | 14 | DW | 1.0 | 2.0 | 12.75 | 21.50 | 0.189 | 3.0 (3) | 5.0 (5) | before both ($< t_{1/e}, t_{0.1}$) |
| Ising `halfE` | 14 | DW | 2.0 | 4.0 | 12.75 | 21.50 | 0.102 | 18.0 (9) | >18.0 (—) | near $t_{0.1}$ ($0.84\,t_{0.1}$) |
| Ising `halfE` | 14 | DW | 5.0 | 10.0 | 12.75 | 21.50 | 0.058 | >40.0 (>8) | >40.0 (—) | after $t_{0.1}$ ($2\Delta t < t_{1/e}$) |
| XXZ(0.8, 0.5) | 14 | DW | 2.5 | 5.0 | 11.25 | 19.50 | 0.144 | 12.5 (5) | 17.5 (13) | before $t_{0.1}$ |
| XXZ(0.8, 0.5) | 14 | DW | 5.0 | 10.0 | 11.25 | 19.50 | 0.047 | 20.0 (4) | 25.0 (11) | near $t_{0.1}$ ($1.03\,t_{0.1}$) |
| XXZ(0.8, 0.5) | 14 | MidE | 2.5 | 5.0 | 3.75 | 6.00 | 0.166 | 17.5 (7) | 17.5 (61) | after $t_{0.1}$ ($2.92\,t_{0.1}$) |
| XXZ(0.8, 0.5) | 14 | Haar+ | 2.5 | 5.0 | 3.00 | 5.50 | 0.048 | 22.5 (9) | >22.5 (—) | after $t_{0.1}$ ($4.09\,t_{0.1}$) |
| XXZ(0.8, 0.5) | 16 | DW | 5.0 | 10.0 | 17.00 | 167.00 | 0.073 | 45.0 (9) | 45.0 (80) | before $t_{0.1}$ ($0.27\,t_{0.1}$) |

## Files

- `solution.md` — full write-up, Weingarten proof, kinematic-floor audits, dynamically decided tables, controls, and open questions.
- `result.json` — machine-readable verdict, revised claim, open parts, verification summary, and weakest step.
- `verify_weingarten_sym.py` — SymPy verification of the Weingarten annealed Petz-purity identities and $O(D^{-3})$ asymptotics.
- `simulate.py` — ED and sparse Chebyshev simulation suites (`chaos`, `haar`, `xxz`, `xxz_controls`, `ising`).
- `check_dw_longtime.py` — exact $p_{\mathrm{diag}} = 0.5$ long-time thermalization check for NNN-XXZ `DW` at $N = 16, 18$.
- `check_revision_diagnostics.py` — kinematic-floor audits, small-$\Delta t$ $L=2$ non-decoherence and $\mathcal{T}_{0.90}(L)$ cardinality diagnostics, NNN-XXZ intermediate-$\Delta t$ scan, and Ising `halfE` exact $N=12$ ED thermalization and $N=14$ Chebyshev extension.
- `analyze.py` — prints all tables, audits, and scaling fits and regenerates `figures/fig1`–`fig5`.
- `data/` — committed JSON datasets reproducing all tables and figures.
- `figures/` — all 5 summary figures (`fig1_weingarten_haar.png` through `fig5_dynamically_decided_ordering.png`).

## Reproduction

Verify symbolic identities, tables, audits, and figures from committed JSON data (~5 s, single core):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_weingarten_sym.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 analyze.py
```

Re-run all simulations and diagnostics from scratch (~58 min on a single CPU core, `< 600 MB` RAM):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_weingarten_sym.py
python3 simulate.py --suite all
python3 check_dw_longtime.py
python3 check_revision_diagnostics.py
python3 analyze.py
```

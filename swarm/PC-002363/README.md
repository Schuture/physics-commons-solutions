# PC-002363: Reconverged Coupled-Channel Pole and Scalar-Glueball Concentration Audit on Public BESIII $\gamma\pi^0\pi^0$, $\gamma K_S^0 K_S^0$, and $\pi\pi$ Scattering Data

## Summary & Scope Limitations

This folder contains the data, strictly unitary Chew–Mandelstam coupled-channel fitting code, Golden JPAC benchmark, reconverged 27-model 4-axis ablation, physical $\gamma 4\pi$-cap diagnostic, parametric bootstraps, and full report ([solution.md](solution.md)) auditing scalar poles, couplings, and radiative-strength concentration in $1.20\text{–}2.25\text{ GeV}$ on public BESIII $J/\psi \to \gamma\pi^0\pi^0$ (`arXiv:1506.00546`), $\gamma K_S^0 K_S^0$ (`arXiv:1808.06946`), and $1.0\text{–}1.5\text{ GeV}$ $I=0$ $\pi\pi$ $S_0$ scattering (`arXiv:2608.23738`, `pipi_SINN_26`).

**Main result (with explicit scope limits):** On this public dataset alone, strictly unitary S-wave wide-box-causal fits **do not distinguish** single-resonance concentration, two-state $f_0(1710)+f_0(2020)$ sharing, or near-uniform multi-state spread across the poles supported in $1.20\text{–}2.25\text{ GeV}$:
- **Reconverged joint BESIII + $\pi\pi$ $S_0$ open-$4\pi$ $K$-matrix fits (`A4_4pi_NP4/NP5/NP6_scat`)** reach $\chi^2 = 703.37, 690.49, 675.08 / 648$ ($\chi^2/\text{dof} = 1.204, 1.191, 1.172$; $\text{BIC} = 1117.7, 1130.7, 1141.2$), beating Herglotz CDD (`A4_4pi_CDD_NP4_scat`, $\chi^2 = 769.17$, $\text{BIC} = 1209.4$) in both $\chi^2$ and BIC. All four poles in $1.20\text{–}2.25\text{ GeV}$ have $\Gamma \le 392\text{ MeV}$ ($f_0(1710)$ at $M = 1772.7\text{–}1774.0\text{ MeV}$, $\Gamma = 181.9\text{–}187.0\text{ MeV}$, $\mathcal{R}_{K/\pi}^{\text{phys}} = 5.58\text{–}6.11$), yielding cut-invariant two-body $N_{\text{eff}} \approx 3.88\text{–}3.96$ ($N_{\text{eff}}/K \approx 0.97\text{–}0.99$ across $K=4$ poles) and strict chiral suppression ($\mathcal{R}_{K/\pi}=10$) led by the $\sim 2105\text{ MeV}$ pole rather than $f_0(1710)$.
- **Physical $\gamma 4\pi$ yield audit:** Unconstrained `A4_4pi_NP4/NP5/NP6_scat` carry large unseen scalar $\gamma 4\pi$ yields ($\sim 4.2\text{–}6.0\%$ vs. experimental inclusive $\mathcal{B}(J/\psi\to\gamma 4\pi) \sim 0.6\text{–}1.0\%$). Imposing a consistent physical cap $\mathcal{B}_{\gamma 4\pi}^{\text{full}} \le 1.0\%$ still yields strictly monotonic Tier-1 fits (`chi2 = 752.72 / 733.68 / 725.96`, $\chi^2/\text{dof} = 1.289 / 1.265 / 1.260$, $\text{BIC} = 1167.1\text{–}1192.1$) with cut-invariant $K=4$ and two-body $N_{\text{eff}} = 3.72\text{–}3.79$ ($N_{\text{eff}}/K = 0.93\text{–}0.95$).
- **Model-class and width-cut spread on BESIII-only data:** Tier-1 Herglotz CDD fits (`A2_CDD_NP3/NP4`, reconverged to $\chi^2 = 670.05/660.91$, $\text{BIC} = 1054.5/1071.0$) concentrate on $f_0(1710)$ with minimal $f_0(2020)$; 3-channel $K$-matrix fits (`A1_bb_full_NP3`, `A2_NP4/NP5/NP6`) give two-state $f_0(1710)+f_0(2020)$ sharing only under $\Gamma \le 520\text{ MeV}$ ($N_{\text{eff}} \approx 1.8\text{–}2.0$) and rise to $\sim 2.6\text{–}2.7$ uncut; and 4-channel `A3_4ch` (reconverged to $\chi^2 = 586.96$, $\text{BIC} = 1009.8$) flips from $f_0(1710)$ dominance at $\Gamma \le 450\text{–}520\text{ MeV}$ to $2183\text{ MeV}$ ($\Gamma = 581.9\text{ MeV}$) dominance at $\Gamma \le 600\text{ MeV}$ and uncut.
- **No refutation of Bonn–Gatchina's 7-state fragmentation:** Because $N_{\text{eff}} \le K$ algebraically, models with $K \approx 3\text{–}4$ poles in $1.20\text{–}2.25\text{ GeV}$ cannot exceed $N_{\text{eff}} \approx 4$, so falling below Bonn–Gatchina Table 3's $N_{\text{eff}} = 4.51\text{–}5.50$ ($K=7$, $N_{\text{eff}}/K = 0.64\text{–}0.79$) does not count against its seven-state picture.
- **Robust findings on this dataset:** Adding measured BESIII $S\text{–}D$ relative phases reverses the Barrelet branch preference by $67.3$ $\chi^2$ units in favor of `(b,b)`; BESIII $\gamma\pi^0\pi^0 + \gamma K_S^0 K_S^0$ alone show no $f_0(1710)/f_0(1770)$ doublet; and an open effective $4\pi(\sigma\sigma)$ threshold is required to describe $1.0\text{–}1.5\text{ GeV}$ $\pi\pi$ $S_0$ scattering simultaneously.

## Reproduction

All runtime scripts read exclusively from `data/` and run on $\le 2$ CPU cores:

```bash
# Fast verification (~20s: Golden JPAC benchmark, quadrature convergence, exact chi^2 re-evaluation of all 27 ablation + 4 capped models, nested monotonicity, and summary audits)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 code/reproduce_all.py --verify-fast

# Full from-scratch reproduction
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 code/reproduce_all.py
```

See [solution.md](solution.md) for complete tables, derivations, causality audits, and scope caveats.

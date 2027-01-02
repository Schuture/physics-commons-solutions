# PC-007858: Microscopic Origin of a Near-Zero or Negative Trace Anomaly in Cold Neutron-Star Matter

This folder contains the self-contained analysis, archived local inputs, and full report for **PC-007858** (quantitative role of color superconductivity in producing a near-zero or negative normalized trace anomaly $\mathfrak{T} = (\varepsilon - 3P)/(3\varepsilon) = 1/3 - P/\varepsilon \lesssim 0$ at intermediate neutron-star core densities).

## Key Results

- **Pillar A (Paired-Quark Minimum Gaps & Komoltsev–Kurkela Causality, `solution.md` §2):**
  - At $c_{\text{NQM}} = 0.70$ on the ABPR paired-quark grid ($B_{\text{eff}}^{1/4} \in \{145, 165, 185\}\text{ MeV}$, $\sigma \in \{-0.23, 0, +0.45\}$), causal $\mathfrak{T} = 0$ states sit at $\mu_B \le 1.2367\text{ GeV}$ ($\varepsilon = 600$, 0/28 passing central $1.1\,n_0$ chiral-EFT causality), $\mu_B \le 1.3038\text{ GeV}$ ($\varepsilon = 750$, 0/30 passing), and **$\mu_B \le 1.3628\text{ GeV}$** ($\varepsilon = 900\text{ MeV fm}^{-3}$, 0/31 passing central $1.1\,n_0$ barrier $1.3662\text{ GeV}$; maximum $1.3628\text{ GeV}$ attained by partial-NLO CFL, $\kappa = 0$, $B^{1/4} = 145\text{ MeV}$, $\sigma = -0.23$, $3.4\text{ MeV}$ below the central barrier).
  - Across $c_{\text{NQM}} \in [0.60, 1.00]$ and chiral-EFT uncertainties, exclusion is robust at $\varepsilon = 600$ (0/28 through $-2\sigma$ and at $1.5\,n_0$) and $\varepsilon = 750\text{ MeV fm}^{-3}$ (0/30 through $-1\sigma$), whereas at $\varepsilon = 900\text{ MeV fm}^{-3}$ ($c_s^2 \le 1$), lowering $1.1\,n_0$ chiral EFT by $1\sigma$ lets 2/31 partial-NLO CFL states pass at $c_{\text{NQM}} = 0.70$, and lowering $c_{\text{NQM}}$ at central $1.1\,n_0$ lets 8/31 pass at $0.65$ (0/13 LO) and 14/31 at $0.60$ (12/18 partial-NLO, 2/13 LO), while 0/31 pass under $c_s^2 \le 0.70$ (central) or $c_s^2 \le 0.50$ (through $-1\sigma$).
  - Strictly for the six highest-$\mu_B$ passing paired cases and the evaluated constant ($g = \bar{g}$) + 2-step $(g_a, g_2)$ ($f_a \in [0, 0.9]$) causal connectors in Table 3c (resolving every BTM-stable branch), $M_{\max} \le 1.820\text{--}1.969\,M_\odot$ on the ABPR continuation ($2.051\text{--}2.128\,M_\odot$ on $c_s^2 = 1$) and $R_{1.4} \le 8.73\text{--}9.66\text{ km}$ (versus $R_{1.4} = 13.90\text{ km}$ at $P_c = 21.23\text{ MeV fm}^{-3}$ on the low-pressure $c_s^2 = 1$ branch of the illustrative $1.46\text{ GeV}$ central conformal reference at $f_a = 0$).
- **Pillar B (3-Flavor Neutral Minimal RG-Consistent NJL Ablation & Hybrid Stars, `solution.md` §3):**
  - Solving for exact equal pressure at a common chemical potential $P^{(A)}(\mu_B^{\text{tr}}) = P^{(B)}(\mu_B^{\text{tr}})$ across every phase change, pairing alone ($\eta_V = 0, \eta_D \le 1.70$) lowers $\mathfrak{T}_{600}$ by at most **$0.01465$** ($+0.24731 \to +0.23266$ at $\eta_D = 1.70$, where the exact `2SC -> CFL` coexistence ends at $\varepsilon_{\text{CFL}}^{\text{coex}} = 559.93\text{ MeV fm}^{-3}$ so $\varepsilon = 600\text{ MeV fm}^{-3}$ is pure CFL), keeps $\mathfrak{T}_{900} \ge +0.1550$ and $\varepsilon(\mathfrak{T}=0) \ge 4086.3\text{ MeV fm}^{-3}$, and yields zero paired ($\eta_D > 0$) quark-core hybrid stars or bare quark stars reaching $2.08\,M_\odot$.
  - Resolving $M(P_c)$ on both sides of every transition with piecewise TOV integration and BTM mode-stability counting (including disconnected branches) yields **9** viable quark-core hybrids on `Hadronic-Std` ($M_{\max} = 2.212\text{--}2.452\,M_\odot$, $R_{1.4} = 12.10\text{ km}$, $\Lambda_{1.4} = 526.6$): 3 unpaired NQM micro-cores ($\eta_V = 0\text{--}0.30$) and 6 paired CFL cores ($\eta_V \ge 0.50$; only $(0.75, 1.50)$ has a macroscopic core, $R_{\text{core}} = 1.91\text{ km}, M_{\text{core}} = 0.023\,M_\odot$). In 8 of 9 cases ($\eta_V \le 0.75$), $\mathfrak{T}_{\min}^{\text{q-core}} \in [+0.0598, +0.1765] > 0$ and any negative $\mathfrak{T}$ occurs exclusively on the hadronic side; only $(1.00, 1.50)$ reaches $\mathfrak{T}_{\min}^{\text{q-core}} = -0.0082$.

## Files & Reproduction

- `solution.md`: Complete derivation, tables (Tables 1–5), convergence audit, and references.
- `run_analysis.py`: Deterministic analysis script reading only `data/` and generating `results_summary.json`.
- `results_summary.json`: Full machine-readable outputs from `run_analysis.py`.
- `result.json` (and synchronized `result.draft.json`): Structured verdict, claim, and verification summary.
- `data/`: SHA-256 verified local inputs (`N3LO_beta_X2D.txt`, `pc007858_anchors.json`, `MANIFEST.sha256`).

Reproduce all numerical outputs from this directory with:
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_analysis.py
```

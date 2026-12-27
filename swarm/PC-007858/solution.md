# PC-007858: Microscopic Origin of a Near-Zero or Negative Trace Anomaly in Cold Neutron-Star Matter and Quantitative Role of Color Superconductivity

## Executive Verdict and Core Findings

We investigate whether color superconductivity (CSC)—quark pairing near the Fermi surface in the 2SC or CFL phase—can quantitatively account for a near-zero or negative normalized trace anomaly $\mathfrak{T} \equiv (\varepsilon - 3P)/(3\varepsilon) = 1/3 - P/\varepsilon \lesssim 0$ in cold, charge-neutral $\beta$-equilibrated neutron-star matter at intermediate core densities ($n \in [3, 6]\,n_0$, $\varepsilon \in [450, 1000]\text{ MeV fm}^{-3}$), as inferred from astrophysical observations by Brandes and Weise (*Phys. Rev. D* **111**, 034005 (2025), [arXiv:2412.05923](https://arxiv.org/abs/2412.05923)). Using two complementary, independently checkable pillars implemented in [`run_analysis.py`](run_analysis.py) (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-007858/run_analysis.py`, $264.5\text{ s}$ on 2 CPU cores), we establish four quantitative results:

1. **Exact Trace-Anomaly, Sound-Speed, and Causal Chemical-Potential Theorems for Paired Quark Matter:**
   - For a grand-canonical quark EOS $P(\mu_B) = P_{\text{NQM}}(\mu_B) - B_{\text{eff}} + P_{\text{pair}}(\mu_B)$ with $P_{\text{pair}} = p_{\text{free}}\gamma_1(\mu_B)\bar{\Delta}^2 = \frac{\gamma_1(\mu_B)}{12\pi^2}\mu_B^2\Delta(\mu_B)^2$ ($\bar{\Delta} = 3\Delta/\mu_B$, $\sigma = d\ln\Delta/d\ln\mu_B$, $\beta_{\gamma_1} = d\ln\gamma_1/d\ln\mu_B$), the pairing contribution to $\Theta \equiv \varepsilon - 3P$ obeys the exact identity
     $$\Theta_{\text{pair}} = \left[2(\sigma - 1) + \beta_{\gamma_1}\right] P_{\text{pair}},$$
     which is negative whenever $\sigma < 1 - \frac{1}{2}\beta_{\gamma_1}$. For constant $(\gamma_0, \gamma_1, \sigma)$ with $r \equiv P_{\text{pair}}/P_{\text{NQM}}$, the sound speed obeys the exact closed-form relation
     $$c_s^2 - \frac{1}{3} = \frac{2(1 - \sigma^2)\,r}{3\left[6 + (1 + \sigma)(1 + 2\sigma)\,r\right]},$$
     showing $c_s^2 > 1/3$ for $|\sigma| < 1$ and $c_s^2 < 1/3$ for $|\sigma| > 1$ (verified numerically to $< 8\times 10^{-10}$).
   - **Exact Causal Chemical-Potential Barrier:** Combining the exact Euler relation $\mu_B n_B = \varepsilon + P$ with the Komoltsev–Kurkela causal upper bound $P_M - P_L \le \frac{n_M}{2\mu_M}(\mu_M^2 - \mu_L^2)$ from chiral EFT at $n_L = 1.1\,n_0 = 0.176\text{ fm}^{-3}$ ($\mu_L = 971.64\text{ MeV}$, $P_L = 3.483\text{ MeV fm}^{-3}$, $\varepsilon_L = 167.53\text{ MeV fm}^{-3}$ from Göttling et al., [Zenodo 18983106](https://zenodo.org/records/18983106)) proves that **any** cold EOS reaching $\mathfrak{T} \le 0$ causally ($c_s^2 \le 1$) must satisfy
     $$\mu_B(\mathfrak{T} \le 0) \ge \mu_L \sqrt{\frac{4 - 3\mathfrak{T}}{2 + 3\mathfrak{T} + 6 P_L/\varepsilon}} \approx \sqrt{2}\,\mu_L = 1.374\text{ GeV} \quad \left(\text{exact finite-}P_L:\; 1.362\text{ / }1.366\text{ GeV at }\varepsilon = 600\text{ / }900\text{ MeV fm}^{-3}\right),$$
     and $\ge 4^{1/3}\mu_L = 1.542\text{ GeV}$ (exact finite-$P_L$: $1.516\text{ / }1.525\text{ GeV}$) for $c_s^2 \le 0.5$. Because pairing *adds* pressure and baryon density at fixed $\mu_B$, it *lowers* $\mu_B$ at fixed $\varepsilon$, pushing paired states at $\varepsilon = 450\text{--}900\text{ MeV fm}^{-3}$ **below** the causal chemical-potential barrier unless a strong repulsive interaction raises $\mu_B$.

2. **Model-Independent Minimum Gap $\Delta_{\min}(\varepsilon)$ and Causal Exclusion of Pairing-Only $\mathfrak{T} \le 0$ at $450\text{--}900\text{ MeV fm}^{-3}$:**
   - Using an interacting-quark baseline $P_{\text{NQM}} = c_{\text{NQM}} p_{\text{free}} - B_{\text{eff}}$ ($c_{\text{NQM}} = 0.70$, sensitivity $0.60\text{--}1.00$, $B_{\text{eff}}^{1/4} \in [145, 210]\text{ MeV}$) and checking full running N2LO pQCD (Fraga–Kurkela–Vuorinen 2014, valid where $P_{\text{NQM}} > 0$, $\mu_B > 1.25\text{ GeV}$ at $X = 2$), selecting strictly the thermodynamically stable causal root ($0 < c_s^2 \le 1$):
     - At **LO** ($\gamma_1^{\text{2SC}} = 4/3$, $\gamma_1^{\text{CFL}} = 4 - \frac{4}{3}\bar{m}_s^2$), achieving $\mathfrak{T} \le 0$ at $\varepsilon = 600\text{--}900\text{ MeV fm}^{-3}$ with $B_{\text{eff}}^{1/4} = 145\text{--}185\text{ MeV}$ requires **$\Delta_{\min}^{\text{2SC,LO}} = 216\text{--}528\text{ MeV}$** ($\Delta/\mu_q = 0.50\text{--}1.83$, violating the $\mu_B = 2.6\text{ GeV}$ pQCD+CFL 95% credible ceilings $\Delta_{\text{CFL}}^* \le 82\text{--}194\text{ MeV}$; Geißel–Gorda–Braun `2504.03834`, Tang–Huang–Fan `2606.03707`). For `CFL_LO`, the stable causal roots require **$\Delta_{\min}^{\text{CFL,LO}} = 114\text{--}190\text{ MeV}$** ($\Delta/\mu_q = 0.26\text{--}0.52$, $r_P = 0.38\text{--}1.48$; no causal root exists for $B^{1/4} \ge 165\text{ MeV}, \sigma = 0$ at $\varepsilon = 600\text{ MeV fm}^{-3}$ or $B^{1/4} \ge 185\text{ MeV}$ at $900\text{ MeV fm}^{-3}$), and although a subset of low-bag `CFL_LO` points ($B^{1/4} = 145\text{ MeV}$) extrapolate below $140\text{--}194\text{ MeV}$ at $2.6\text{ GeV}$, **every single one sits at $\mu_B = 1.09\text{--}1.32\text{ GeV} < 1.362\text{--}1.366\text{ GeV}$ and strictly fails exact Komoltsev–Kurkela causality from chiral EFT (`kk_from_chEFT = False`)**.
     - At **partial NLO** (`2504.03834`: $\gamma_1^{\text{CFL}} = 4 - \frac{4}{3}\bar{m}_s^2 + (1+\kappa)40.9\,\alpha_s$), $\Delta_{\min}$ formally drops to $42.3\text{--}73.2\text{ MeV}$ at $B^{1/4} = 165\text{ MeV}$ ($\kappa \in [-0.5, 0]$), where extrapolated $\Delta(2.6\text{ GeV})$ fits below $140\text{ MeV}$—**however**, at $\varepsilon = 600\text{--}900\text{ MeV fm}^{-3}$ this relies on $40.9\,\alpha_s \sim 16\text{--}20 \gg 4$ (NLO exceeding LO by $4\text{--}5\times$, outside perturbative convergence) **and every single $\mathfrak{T} = 0$ paired state (0/28 at $\varepsilon = 600$ and 0/31 at $\varepsilon = 900$) sits at $\mu_B = 0.86\text{--}1.36\text{ GeV}$ and fails `kk_from_chEFT = False`**.
   - Furthermore, under a moderate sound-speed cap $c_s^2 \le 0.5$, inserting a large CFL gap $\Delta^*(2.6\text{ GeV}) = 140\text{ MeV}$ *raises* the exact Komoltsev–Kurkela causal lower bound from $\mathfrak{T}_{\min} = -0.0329\text{ to }-0.0775$ ($\Delta^* = 0$) to **$\mathfrak{T}_{\min} = +0.1306\text{ to }+0.1073 > 0$** at $\varepsilon = 600\text{--}900\text{ MeV fm}^{-3}$, forbidding negative $\mathfrak{T}$ altogether.

3. **Self-Consistent 3-Flavor Neutral $\beta$-Equilibrated RG-Consistent NJL (2SC + CFL) Ablation Proves Color Superconductivity Alone Cannot Drive $\mathfrak{T} \le 0$:**
   Solving the full 3-flavor NJL model in the **minimal RG-consistent scheme** of Gholami, Hofmann, and Buballa (*Phys. Rev. D* **111**, 014006 (2025), [arXiv:2408.06704](https://arxiv.org/abs/2408.06704)) with RKH vacuum parameters (verified to 4 digits: $M_u = 367.648\text{ MeV}$, $M_s = 549.479\text{ MeV}$, $\langle\bar u u\rangle = -1.8433\text{ fm}^{-3}$, $\langle\bar s s\rangle = -2.2270\text{ fm}^{-3}$), enforcing full electric and color neutrality to $\max(|n_Q|,|n_3|,|n_8|) \le 7.61\times 10^{-8}\text{ fm}^{-3}$ (exploiting the exact Rajagopal–Wilczek insulator identity $n_Q^{\text{quarks}} + n_3 + \frac{1}{2}n_8 \equiv 0$ in gapped CFL with automatic 9D escalation if gapless modes occur) and verifying smooth-branch thermodynamic consistency $|dP/d\mu_B - n_B|/n_B \le 0.49\%$, across a 36-model 2D grid in vector repulsion $\eta_V = G_V/G_S \in [0, 1.0]$ and diquark pairing $\eta_D = G_D/G_S \in [0, 1.70]$ using the exact mapping $\Theta(\mu_B) = \Theta_0(\tilde{\mu}_q) - 2 G_V n_q^2$:
   - **Pairing alone ($\eta_V = 0$):** Even at extreme pairing $\eta_D = 1.70$ (near vacuum instability, $\Delta_{ud} = 213.2\text{ MeV}, \Delta_{ds} = 194.0\text{ MeV}$ in CFL at $\varepsilon = 900\text{ MeV fm}^{-3}$), pure quark matter retains **$\mathfrak{T}_{600} = +0.2272$** ($\Delta\mathfrak{T}_{\text{pair}} = -0.0200$ relative to unpaired $+0.2472$), **$\mathfrak{T}_{900} = +0.1550$**, and does not cross zero until $\varepsilon = 4086.8\text{ MeV fm}^{-3}$ (and never crosses zero for $\eta_D \le 1.50$). At moderate pairing ($\eta_D = 0.75\text{--}1.00$), pairing slightly *raises* $\mathfrak{T}$ at fixed $\varepsilon$ ($+0.2472 \to +0.2530$ at $600$, $+0.1792 \to +0.2468$ at $900$) by shifting phase onset to lower $\mu_B$ where the chiral vacuum bag dominates. Moreover, at $\eta_V = 0$, **zero** paired quark-core hybrid stars or bare quark stars reach $M_{\max} \ge 2.08\,M_\odot$ ($M_{\max} = 1.328\text{--}1.811\,M_\odot$).
   - **Vector repulsion is the essential microscopic driver:** Turning on $\eta_V = 0.25 \to 1.00$ adds the exact negative trace anomaly $\Theta_V = -2 G_V n_q^2 < 0$ (contributing $\mathfrak{T}_V = -0.0260\text{ to }-0.1267$ at $\varepsilon = 600\text{ MeV fm}^{-3}$) and raises $\mu_B = 3(\tilde{\mu}_q + 2 G_V n_q)$ above the $\sqrt{2}\,\mu_L$ causal floor. Strong pairing acts only as a **secondary amplifier** of vector repulsion (boosting $n_q$ at fixed $\varepsilon$, hence increasing $2 G_V n_q^2$), lowering $\varepsilon(\mathfrak{T} = 0)$ from $1376.8\text{ MeV fm}^{-3}$ ($\eta_V = 1, \eta_D = 0$) to $918.4\text{ MeV fm}^{-3}$ ($\eta_V = 1, \eta_D = 1.70$, bare-quark-star regime).

4. **Astrophysically Viable Hybrid Stars ($M_{\max} \ge 2.08\,M_\odot$, $R_{1.4} = 12.10\text{ km}$, $\Lambda_{1.4} = 528.1$):**
   Matching the chiral EFT N3LO outer core (`Zenodo 18983106`) + stiff hadronic inner core ($c_s^2 \to 0.65$) via exact Maxwell transitions to our 36 RGNJL quark models yields 5 viable quark-core hybrid stars ($M_{\max} = 2.262\text{--}2.451\,M_\odot$, onset $n_{\text{tr}} = 3.52\text{--}4.93\,n_0$). In four of five cases ($\eta_V = 0.25\text{--}0.50$), any negative $\mathfrak{T}$ reached inside the star ($\mathfrak{T}_{\min} = -0.0203\text{ to }-0.1021$) occurs **exclusively on the repulsive hadronic side prior to deconfinement**, while $\mathfrak{T}$ inside the CFL/NQM quark core jumps back positive ($\mathfrak{T}_{\min}^{\text{q-core}} = +0.0967\text{ to }+0.1751$). Only at extreme vector repulsion $\eta_V = 1.00$ with $\eta_D = 1.50$ does the CFL core barely cross zero ($\mathfrak{T}_{\min}^{\text{q-core}} = -0.0073$ at $\varepsilon_c \approx 1250\text{ MeV fm}^{-3}$). Bare quark-star benchmarks ($\eta_V = 0.25\text{--}0.50, \eta_D = 1.70$, surface energy density $\varepsilon_s = 227.1\text{--}233.4\text{ MeV fm}^{-3}$) yield $M_{\max} = 1.976\text{--}2.247\,M_\odot$, $R_{1.4} = 11.52\text{--}11.57\text{ km}$, $\Lambda_{1.4} = 750.7\text{--}902.3$, $\mathfrak{T}_{600} = 0.1240\text{--}0.1710 > 0$, $\mathfrak{T}_{900} = 0.0645\text{--}0.1044 > 0$, and $\varepsilon(\mathfrak{T} = 0) = 1242.7\text{--}1654.0\text{ MeV fm}^{-3}$, qualitatively consistent with Xie & Xia (`2612.26189`, which uses the massless RG-consistent scheme).

**Exact Scope and Open Limitation:** Our conclusions hold rigorously within (i) grand-canonical perturbative/ABPR+pairing thermodynamics subject to Komoltsev–Kurkela causality and (ii) mean-field / minimal RG-consistent 3-flavor NJL quark matter (RKH vacuum parameters, fixed couplings, sharp Maxwell hybrid transitions). Non-perturbative first-principles QCD at $\mu_B = 1.2\text{--}1.8\text{ GeV}$ (e.g., functional RG/Dyson–Schwinger equations with dynamically running vector and diquark couplings, beyond-mean-field diquark fluctuations, or smooth quarkyonic/hadron–quark crossover constructions) remains open.

---

## 1. Data Provenance, Limiting-Case Unit Tests, and Benchmarks (Module 0)

All input data are archived under [`submission/PC-007858/data/`](data/) (verified via [`MANIFEST.sha256`](data/MANIFEST.sha256)): Göttling et al.'s N3LO chiral EFT $\beta$-equilibrium table (`N3LO_beta_X2D.txt`, [Zenodo 18983106](https://zenodo.org/records/18983106)) and `pc007858_anchors.json` recording the opened pQCD+CFL and astrophysical constraints. Every limiting-case, neutrality, thermodynamic-consistency, and benchmark unit test passes inside [`run_analysis.py`](run_analysis.py):

| Unit Test / Published Benchmark | Exact / Published Reference | Computed Value / Error | Status |
|---|---|---:|:---:|
| Conformal unpaired limit ($m_s=\Delta=B=\alpha_s=0$) | $\mathfrak{T}=0,\; c_s^2=1/3$ | $|\delta\mathfrak{T}| = 1.17\times 10^{-13}$, $|\delta c_s^2| = 2.62\times 10^{-10}$ | PASS |
| Pure MIT bag limit ($P = \mu_B^4/(108\pi^2) - B$) | $\mathfrak{T}=4B/(3\varepsilon),\; c_s^2=1/3$ | $|\delta\mathfrak{T}| = 6.39\times 10^{-14}$, $|\delta c_s^2| = 5.53\times 10^{-11}$ | PASS |
| Exact pairing $\Theta_{\text{pair}}$ & $c_s^2$ identities ($\sigma \in [-0.4, 1.2]$) | Analytic formulas in Executive Summary | $\max|\delta\Theta| = 7.88\times 10^{-10}$, $\max|\delta c_s^2| = 7.79\times 10^{-11}$ | PASS |
| RKH 3-flavor NJL vacuum ($M_u, M_s, \langle\bar u u\rangle, \langle\bar s s\rangle$) | $367.6, 549.5\text{ MeV}; -1.843, -2.227\text{ fm}^{-3}$ | $367.648, 549.479\text{ MeV}; -1.8433, -2.2270\text{ fm}^{-3}$ | PASS |
| Exact Dirac–BdG CFL eigenvalues (8$\times\Delta$ + 1$\times 2\Delta$) | Analytic dispersion | $\max|\delta S| = 1.82\times 10^{-12}\text{ MeV}$ | PASS |
| Fast $8\times 8$ isospin-symmetric BdG vs full $12\times 12$ ($M_s \ne M_u$) | Full $12\times 12$ Hermitian matrix | $\max|\delta S| = 1.74\times 10^{-9}\text{ MeV}$ | PASS |
| RGNJL electric & color neutrality across all 6 $\eta_D$ curves | $n_Q = n_3 = n_8 = 0$ | $\max(|n_Q|,|n_3|,|n_8|) = 7.61\times 10^{-8}\text{ fm}^{-3}$ | PASS |
| RGNJL smooth-branch thermodynamic consistency ($\Delta\tilde{\mu}_q = 10\text{ MeV}$) | $dP/d\mu_B = n_B$ | $\max|dP/d\mu_B - n_B|/n_B = 4.90\times 10^{-3}$ | PASS |
| TOV incompressible Schwarzschild interior sphere ($\varepsilon_0=500, R=10\text{ km}$) | Analytic $M_{\text{exact}}, R_{\text{exact}}$ | Rel. err $M$: $9.61\times 10^{-9}$, $R$: $3.20\times 10^{-9}$ | PASS |

---

## 2. Pillar A: Model-Independent Minimum Gaps $\Delta_{\min}(\varepsilon)$ and Komoltsev–Kurkela Causal Bounds (Modules 1–2)

### 2.1 Minimum Pairing Gap $\Delta_{\min}$ for $\mathfrak{T} \le 0$ (and $\mathfrak{T} \le 0.05$)

Using the ABPR interacting-quark baseline $P_{\text{NQM}} = c_{\text{NQM}} p_{\text{free}} - B_{\text{eff}}$ ($c_{\text{NQM}} = 0.70$; $B_{\text{eff}} = B_{1/4}^4/(\hbar c)^3$) and selecting strictly the thermodynamically stable causal root ($0 < c_s^2 \le 1$, highest $\mu_B$), Table 2 lists $\Delta_{\min}$ [MeV] for $\mathfrak{T} = 0$ (and $\mathfrak{T} = 0.05$ in parentheses at $\varepsilon = 450$) together with $\mu_B$ [GeV], $\Delta/\mu_q$, $r_P = P_{\text{pair}}/P_{\text{NQM}}$, $c_s^2$, and extrapolated $\Delta(2.6\text{ GeV}) = \Delta_{\min}(2.6/\mu_B)^\sigma$:

| Phase / Order | $B^{1/4}$ [MeV], $\sigma$ | $\varepsilon = 450$: $\Delta_{\min}$ ($\mathfrak{T}\!\le\!0.05$) | $\varepsilon = 600$: $\Delta_{\min}$ [$\mu_B$, $\Delta/\mu_q$, $r_P$, $c_s^2$] | $\varepsilon = 900$: $\Delta_{\min}$ [$\mu_B$, $\Delta/\mu_q$, $r_P$, $c_s^2$] | $\Delta_{\text{extrap}}(2.6\text{ GeV})$ at $\varepsilon=600 / 900$ |
|---|---|---:|---:|---:|---:|
| `2SC_LO` | $145$, $0.00$ | $274.8$ ($224.4$) | $246.6$ [$1.14$, $0.65$, $0.81$, $0.41$] | $215.9$ [$1.30$, $0.50$, $0.47$, $0.38$] | $247 / 216$ |
| `2SC_LO` | $165$, $-0.23$ | $323.3$ ($289.8$) | $289.4$ [$1.13$, $0.77$, $1.12$, $0.44$] | $252.9$ [$1.29$, $0.59$, $0.66$, $0.40$] | $239 / 215$ |
| `2SC_LO` | $165$, $0.00$ | $407.9$ ($353.2$) | $345.9$ [$1.05$, $0.99$, $1.86$, $0.49$] | $292.1$ [$1.24$, $0.70$, $0.95$, $0.42$] | $346 / 292$ |
| `2SC_LO` | $185$, $0.00$ | N/A | $528.2$ [$0.86$, $1.83$, $6.41$, $0.68$] | $398.0$ [$1.15$, $1.04$, $2.07$, $0.50$] | $528 / 398$ |
| `CFL_LO` | $145$, $-0.23$ | $164.8$ ($128.4$) | $133.5$ [$1.16$, $0.34$, $0.65$, $0.42$] | $114.4$ [$1.32$, $0.26$, $0.38$, $0.38$] | $111 / 98$ |
| `CFL_LO` | $145$, $0.00$ | N/A | $162.0$ [$1.10$, $0.44$, $1.05$, $0.48$] | $131.3$ [$1.29$, $0.31$, $0.52$, $0.39$] | $162 / 131$ |
| `CFL_LO` | $165$, $-0.23$ | N/A | $190.1$ [$1.09$, $0.52$, $1.48$, $0.58$] | $153.1$ [$1.28$, $0.36$, $0.71$, $0.42$] | $156 / 130$ |
| `CFL_LO` | $165$, $0.00$ | N/A | N/A | $182.0$ [$1.22$, $0.45$, $1.10$, $0.46$] | N/A / $182$ |
| `2SC_NLO` ($\kappa=0$) | $165$, $0.00$ | $89.3$ ($80.6$) | $92.5$ [$1.22$, $0.23$, $0.58$, $0.29$] | $94.3$ [$1.34$, $0.21$, $0.44$, $0.33$] | $92 / 94$ |
| `CFL_NLO` ($\kappa=-0.5$) | $165$, $0.00$ | $59.2$ ($53.5$) | $61.3$ [$1.21$, $0.15$, $0.61$, $0.30$] | $62.3$ [$1.34$, $0.14$, $0.46$, $0.33$] | $61 / 62$ |
| `CFL_NLO` ($\kappa=-0.5$) | $165$, $+0.45$ | $64.9$ ($58.8$) | $69.2$ [$1.16$, $0.18$, $0.90$, $0.29$] | $73.2$ [$1.28$, $0.17$, $0.72$, $0.34$] | $99 / 101$ |
| `CFL_NLO` ($\kappa=0$) | $165$, $0.00$ | $43.1$ ($38.9$) | $44.7$ [$1.22$, $0.11$, $0.57$, $0.29$] | $45.7$ [$1.34$, $0.10$, $0.43$, $0.33$] | $45 / 46$ |
| `CFL_NLO` ($\kappa=0$) | $185$, $0.00$ | $54.1$ ($50.8$) | $56.1$ [$1.21$, $0.14$, $0.91$, $0.27$] | $57.5$ [$1.33$, $0.13$, $0.70$, $0.32$] | $56 / 58$ |
| `CFL_NLO` ($\kappa=0$) | $210$, $0.00$ | $69.7$ ($67.0$) | $71.9$ [$1.20$, $0.18$, $1.55$, $0.23$] | $73.9$ [$1.31$, $0.17$, $1.22$, $0.31$] | $72 / 74$ |

**Sensitivity to NQM baseline ($B^{1/4}=165\text{ MeV}, \sigma=0$):**
- Varying $c_{\text{NQM}} \in \{0.60, 0.70, 0.85, 1.00\}$ at $\varepsilon = 600\text{ MeV fm}^{-3}$ shifts $\Delta_{\min}$ by only $\pm 5\text{--}10\%$ (`2SC_LO`: $332.8 \to 378.2\text{ MeV}$; `CFL_LO`: no causal root across all four values; `CFL_NLO_km05`: $61.9 \to 58.7\text{ MeV}$; `CFL_NLO_k0`: $45.3 \to 42.6\text{ MeV}$).
- Replacing ABPR with full running **FKV N2LO pQCD** (where $P_{\text{NQM}} > 0$ holds only for $\mu_B > 1.25\text{ GeV}$ at $X = 2$, so $\varepsilon = 450\text{--}600\text{ MeV fm}^{-3}$ lies outside the physical pQCD domain) **increases** $\Delta_{\min}$ sharply at $\varepsilon = 900\text{ MeV fm}^{-3}$ because $\Theta_{\text{NQM}} > 0$: at $X = 2.0$, `2SC_LO` and `CFL_LO` have no causal $\mathfrak{T} = 0$ solution at all, while `CFL_NLO_km05` requires $101.7\text{ MeV}$ ($r_P = 4.82$, $\mu_B = 1.321\text{ GeV}$) and `CFL_NLO_k0` requires $74.7\text{ MeV}$ ($r_P = 3.94$, $\mu_B = 1.338\text{ GeV}$); at $X = 4.0$, `2SC_LO` requires $356.7\text{ MeV}$, `CFL_LO` $212.7\text{ MeV}$ ($r_P = 2.25$, $\mu_B = 1.187\text{ GeV}$), `CFL_NLO_km05` $110.7\text{ MeV}$, and `CFL_NLO_k0` $84.6\text{ MeV}$.

### 2.2 Exact Komoltsev–Kurkela Causal Bounds and Causal Exclusion of Pairing-Only $\mathfrak{T} \le 0$

Using chiral EFT N3LO at $n_L = 1.1\,n_0 = 0.176\text{ fm}^{-3}$ ($\mu_L = 971.64\text{ MeV}$, $P_L = 3.483\text{ MeV fm}^{-3}$, $\varepsilon_L = 167.53\text{ MeV fm}^{-3}$) and pQCD+CFL at $\mu_H = 2.6\text{ GeV}$ ($X = 2.0$, partial NLO $\kappa = 0$), Table 3 lists the exact model-independent causal lower bound $\mathfrak{T}_{\min}^{\text{causal}}(\varepsilon)$ computed via exact closed-form $\mu_M$ interval intersection (zero discretization error):

| Sound-speed cap $c_{\max}^2$ | $\Delta_{\text{CFL}}^*(2.6\text{ GeV})$ [MeV] | $\varepsilon = 450$ | $\varepsilon = 600$ | $\varepsilon = 750$ | $\varepsilon = 900$ | $\varepsilon = 1200$ |
|---|---:|---:|---:|---:|---:|---:|
| $c_s^2 \le 1.0$ | $0$ | $-0.2929$ | $-0.2957$ | $-0.2997$ | $-0.3042$ | $-0.3139$ |
| $c_s^2 \le 1.0$ | $82$ (`2606` NLO 95%) | $-0.2532$ | $-0.2565$ | $-0.2609$ | $-0.2659$ | $-0.2764$ |
| $c_s^2 \le 1.0$ | $140$ (`2504` NLO 95%) | $-0.1718$ | $-0.1757$ | $-0.1808$ | $-0.1865$ | $-0.1985$ |
| $c_s^2 \le 1.0$ | $194$ (`2606` LO 95%) | $-0.0432$ | $-0.0475$ | $-0.0529$ | $-0.0590$ | $-0.0721$ |
| $c_s^2 \le 0.7$ | $0$ / $140$ | $-0.1138 / -0.0606$ | $-0.1770 / -0.0645$ | $-0.1836 / -0.0693$ | $-0.1861 / -0.0745$ | $-0.1918 / -0.0855$ |
| **$c_s^2 \le 0.5$** | **$0$ / $140$** | **$+0.0117 / +0.1408$** | **$-0.0329 / +0.1306$** | **$-0.0596 / +0.1192$** | **$-0.0775 / +0.1073$** | **$-0.0817 / +0.0832$** |

**Crucial result of the paired-state causal check (Module 2):** Testing *every* causal $\mathfrak{T} = 0$ paired quark state across $B^{1/4} \in \{145, 165, 185\}\text{ MeV}$, $\sigma \in \{-0.23, 0, +0.45\}$, and all four phases (`2SC_LO`, `CFL_LO`, `CFL_NLO_km05`, `CFL_NLO_k0`) at $\varepsilon = 600$ (28 states) and $\varepsilon = 900\text{ MeV fm}^{-3}$ (31 states):
- **Every single state passes `kk_to_pQCD_140MeV` above (28/28 at $\varepsilon=600$, 31/31 at $\varepsilon=900$),**
- **YET EVERY SINGLE STATE FAILS `kk_from_chEFT` below (0/28 at $\varepsilon=600$, 0/31 at $\varepsilon=900$)!**
Why? Because every pairing-driven $\mathfrak{T} = 0$ state at $\varepsilon \le 900\text{ MeV fm}^{-3}$ has $\mu_B \in [0.86, 1.359]\text{ GeV}$, strictly below the exact finite-$P_L$ causal barrier $\mu_B(\mathfrak{T} \le 0) \ge 1.362\text{ GeV}$ ($\varepsilon = 600$) and $1.366\text{ GeV}$ ($\varepsilon = 900$; ideal $\sqrt{2}\,\mu_L = 1.374\text{ GeV}$)! Without a repulsive interaction raising $\mu_B$ at fixed $\varepsilon$, color superconductivity alone cannot connect causally from nuclear matter to a $\mathfrak{T} \le 0$ quark state at intermediate neutron-star densities.

---

## 3. Pillar B: Self-Consistent 3-Flavor Neutral Minimal RG-Consistent NJL Ablation and Hybrid Stars (Modules 3–4)

### 3.1 Pure Quark Matter Trace-Anomaly Ablation ($\eta_V \times \eta_D$)

Using the exact vector-interaction theorem $\mu_B = 3(\tilde{\mu}_q + 2 G_V n_q)$, $P = P_0(\tilde{\mu}_q) + G_V n_q^2$, $\varepsilon = \varepsilon_0(\tilde{\mu}_q) + G_V n_q^2$, and $\Theta = \Theta_0(\tilde{\mu}_q) - 2 G_V n_q^2$, Table 4 separates vacuum/chiral-mass ($\mathfrak{T}_0$), CSC pairing ($\Delta\mathfrak{T}_{\text{pair}} \equiv \mathfrak{T}(\eta_D) - \mathfrak{T}(0)$ at fixed $\varepsilon$), and explicit vector repulsion ($\mathfrak{T}_V = -2 G_V n_q^2/(3\varepsilon)$) across representative points of our 36-model self-consistent 3-flavor neutral $\beta$-equilibrated minimal-RGNJL grid. On first-order Maxwell coexistence plateaus (labeled `NQM+2SC` or `2SC+CFL`), exact lever-rule interpolation of $(\Theta_0, \Theta_V)$ guarantees $\mathfrak{T}_{\text{total}} = \mathfrak{T}_0 + \mathfrak{T}_V$ identically and single-phase gaps are marked `mixed`:

| $\eta_V$ | $\eta_D$ | Phase at $\varepsilon=600 / 900$ | $\Delta_{ud}, \Delta_{ds}$ ($\varepsilon=600$) [MeV] | $\mathfrak{T}_{600}$ ($\mathfrak{T}_0$, $\mathfrak{T}_V$, $\Delta\mathfrak{T}_{\text{pair}}$) | $\mathfrak{T}_{900}$ ($\Delta_{ud}, \Delta_{ds}$) | $\varepsilon(\mathfrak{T}=0)$ [MeV fm$^{-3}$] |
|---:|---:|---|---:|---:|---:|---:|
| 0.00 | 0.00 | NQM / NQM | $0,\; 0$ | $+0.2472$ ($+0.2472$, $0.0000$, $0.0000$) | $+0.1792$ ($0, 0$) | $> 5000$ (none) |
| 0.00 | 0.75 | 2SC / NQM+2SC | $45.9,\; 0$ | $+0.2488$ ($+0.2488$, $0.0000$, $+0.0016$) | $+0.2275$ (mixed) | $> 5000$ (none) |
| 0.00 | 1.00 | 2SC / 2SC+CFL | $137.6,\; 0$ | $+0.2530$ ($+0.2530$, $0.0000$, $+0.0058$) | $+0.2468$ (mixed) | $> 5000$ (none) |
| 0.00 | 1.25 | 2SC+CFL / 2SC+CFL | mixed | $+0.2460$ ($+0.2460$, $0.0000$, $-0.0012$) | $+0.2594$ (mixed) | $> 5000$ (none) |
| 0.00 | 1.50 | 2SC+CFL / CFL | mixed | $+0.2494$ ($+0.2494$, $0.0000$, $+0.0022$) | $+0.2195$ ($188.5, 170.4$) | $> 5000$ (none) |
| **0.00** | **1.70** | **2SC+CFL / CFL** | **mixed** | **$+0.2272$ ($+0.2272$, $0.0000$, $-0.0200$)** | **$+0.1550$ ($213.2, 194.0$)** | **$4086.8$** |
| 0.25 | 0.00 | NQM / NQM | $0,\; 0$ | $+0.2207$ ($+0.2467$, $-0.0260$, $0.0000$) | $+0.1391$ ($0, 0$) | $4531.1$ |
| 0.25 | 1.25 | 2SC+CFL / 2SC+CFL | mixed | $+0.2010$ ($+0.2325$, $-0.0315$, $-0.0197$) | $+0.1973$ (mixed) | $2890.9$ |
| 0.25 | 1.70 | 2SC+CFL / CFL | mixed | $+0.1710$ ($+0.2111$, $-0.0402$, $-0.0497$) | $+0.1044$ ($213.3, 192.0$) | $1654.0$ |
| 0.50 | 0.00 | NQM / NQM | $0,\; 0$ | $+0.1973$ ($+0.2460$, $-0.0487$, $0.0000$) | $+0.1055$ ($0, 0$) | $2852.5$ |
| 0.50 | 1.25 | 2SC+CFL / 2SC+CFL | mixed | $+0.1642$ ($+0.2214$, $-0.0572$, $-0.0331$) | $+0.1466$ (mixed) | $2122.3$ |
| 0.50 | 1.70 | 2SC+CFL / CFL | mixed | $+0.1240$ ($+0.1977$, $-0.0738$, $-0.0733$) | $+0.0645$ ($213.3, 190.1$) | $1242.7$ |
| 0.75 | 0.00 | NQM / NQM | $0,\; 0$ | $+0.1767$ ($+0.2454$, $-0.0686$, $0.0000$) | $+0.0784$ ($0, 0$) | $2034.2$ |
| 0.75 | 1.25 | 2SC / 2SC+CFL | $183.6,\; 0$ | $+0.1362$ ($+0.2153$, $-0.0791$, $-0.0405$) | $+0.1044$ (mixed) | $1761.5$ |
| 0.75 | 1.70 | 2SC+CFL / CFL | mixed | $+0.0841$ ($+0.1863$, $-0.1022$, $-0.0926$) | $+0.0320$ ($213.3, 188.5$) | $1043.5$ |
| 1.00 | 0.00 | NQM / NQM | $0,\; 0$ | $+0.1582$ ($+0.2446$, $-0.0864$, $0.0000$) | $+0.0551$ ($0, 0$) | $1376.8$ |
| 1.00 | 1.50 | 2SC+CFL / 2SC+CFL | mixed | $+0.0860$ ($+0.2007$, $-0.1147$, $-0.0722$) | $+0.0592$ (mixed) | $1209.4$ |
| **1.00** | **1.70** | **2SC+CFL / CFL** | **mixed** | **$+0.0499$ ($+0.1766$, $-0.1267$, $-0.1083$)** | **$+0.0047$ ($213.4, 187.0$)** | **$918.4$** |

**Microscopic conclusion:** Across the entire 36-model RGNJL scan, **color superconductivity alone ($\eta_V = 0$) reduces $\mathfrak{T}_{600}$ by at most $0.0200$** ($+0.2472 \to +0.2272$), leaving $\mathfrak{T}_{900} \ge +0.1550$ and $\varepsilon(\mathfrak{T}=0) \ge 4086.8\text{ MeV fm}^{-3}$. Repulsive vector interaction ($\Theta_V = -2 G_V n_q^2$) is responsible for the overwhelming majority of the trace-anomaly suppression, with pairing providing only a secondary synergistic boost via larger $n_q(\varepsilon)$. Even at extreme $(\eta_V = 1.00, \eta_D = 1.70)$, pure quark matter never reaches $\mathfrak{T} < 0$ below $\varepsilon = 918.4\text{ MeV fm}^{-3}$.

### 3.2 Hybrid Stars (Chiral EFT + Hadronic Core $\to$ RGNJL) and Bare Quark-Star Benchmark

Pure hadronic baseline (`Hadronic-Std`: Göttling N3LO chiral EFT up to $0.22\text{ fm}^{-3}$ smoothly extended to $c_s^2 \to 0.65$) gives $M_{\max} = 2.452\,M_\odot$, $R_{1.4} = 12.10\text{ km}$, $\Lambda_{1.4} = 528.1$ (`Hadronic-Soft`, $c_s^2 \to 0.45$: $M_{\max} = 2.105\,M_\odot$, $R_{1.4} = 11.86\text{ km}$, $\Lambda_{1.4} = 448.9$). Table 5 summarizes representative Maxwell-matched hybrid stars and bare quark stars against astrophysical constraints ($M_{\max} \ge 2.08\,M_\odot$, $R_{1.4} \in [10.7, 13.5]\text{ km}$, $\Lambda_{1.4} \le 580$):

| Model ($\eta_V, \eta_D$) | Construction & Onset | $M_{\max}$ [$M_\odot$] | $R_{1.4}$ [km] | $\Lambda_{1.4}$ | Quark core? | $\mathfrak{T}_{\min}^{\text{star}}$ | $\mathfrak{T}_{\min}^{\text{q-core}}$ | Passes obs? |
|---|---|---:|---:|---:|:---:|---:|---:|:---:|
| $(0.00, 0.75)$ | Hybrid, $3.11\to 7.56\,n_0$ (CFL) | 2.077 | 12.10 | 528.1 | No | $+0.0777$ | — | No |
| $(0.00, 1.00)$ | Hybrid, $2.73\to 6.49\,n_0$ (CFL) | 1.811 | 12.10 | 528.1 | Yes | $+0.1262$ | $+0.2555$ | No |
| $(0.25, 0.75)$ | Hybrid, $3.88\to 7.25\,n_0$ (CFL) | **2.348** | 12.10 | 528.1 | **Yes** | $-0.0203$ (had) | **$+0.1708$** | **Yes** |
| $(0.30, 0.00)$ | Hybrid, $4.44\to 6.89\,n_0$ (NQM) | **2.430** | 12.10 | 528.1 | **Yes** | $-0.0690$ (had) | **$+0.1065$** | **Yes** |
| $(0.30, 1.00)$ | Hybrid, $3.52\to 6.16\,n_0$ (CFL) | **2.262** | 12.10 | 528.1 | **Yes** | $+0.0173$ (had) | **$+0.1751$** | **Yes** |
| $(0.50, 0.75)$ | Hybrid, $4.93\to 7.81\,n_0$ (CFL) | **2.451** | 12.10 | 528.1 | **Yes** | $-0.1021$ (had) | **$+0.0967$** | **Yes** |
| $(1.00, 1.50)$ | Hybrid, $4.93\to 5.89\,n_0$ (CFL) | **2.451** | 12.10 | 528.1 | **Yes** | $-0.1022$ (had) | **$-0.0073$** | **Yes** |
| $(0.00, 1.50)$ | Bare QS ($\varepsilon_s = 315.7$) | 1.328 | — | — | Pure | $+0.2195$ (900) | $+0.2195$ | No |
| $(0.00, 1.70)$ | Bare QS ($\varepsilon_s = 220.8$) | 1.647 | 11.31 | 626.5 | Pure | $+0.1550$ (900) | $+0.1550$ | No |
| $(0.30, 1.70)$ | Bare QS ($\varepsilon_s = 228.4$) | 2.034 | 11.53 | 797.4 | Pure | $+0.0957$ (900) | $+0.0957$ | No |
| $(0.50, 1.70)$ | Bare QS ($\varepsilon_s = 233.4$) | **2.247** | 11.57 | 902.3 | Pure | $+0.0645$ (900) | $+0.0645$ | No ($\Lambda_{1.4}>580$) |

Under the softer hadronic baseline (`Hadronic-Soft`, $c_s^2 \to 0.45$), `etaV=0.00, etaD=1.25` collapses to $M_{\max} = 1.173\,M_\odot$ ($\mathfrak{T}_{\min} = +0.0890$), while `etaV=0.50, etaD=1.25` reaches $M_{\max} = 2.100\,M_\odot$ with no stable quark core ($\mathfrak{T}_{\min} = +0.0146$). In every astrophysically viable hybrid star with $\eta_V \le 0.75$, negative $\mathfrak{T}$ is produced **exclusively by repulsive hadronic forces** below the phase transition, while the color-superconducting quark core always exhibits $\mathfrak{T} \ge +0.0967 > 0$.

---

## 4. Convergence Tables (Including One Finer Resolution Beyond Relied-On, Module 5)

| Parameter | Coarser | **Relied-On** | **Finer Verification** | Maximum Shift (Relied $\to$ Finer) |
|---|---:|---:|---:|---:|
| **RGNJL UV cutoff $\Lambda_{\text{UV}}$** (`CFL@500, P0` [MeV fm$^{-3}$]) | $2\text{ GeV}$: $598.2148$ | **$5\text{ GeV}$: $607.2802$** | $10 / 20\text{ GeV}$: $608.5670 / 608.8883$ | $+0.26\%$ ($5\to 20\text{ GeV}$; $0.05\%$ $10\to 20$) |
| **RGNJL UV cutoff $\Lambda_{\text{UV}}$** (`2SC@430, P0 / D3`) | $2\text{ GeV}$: $174.296 / 203.802$ | **$5\text{ GeV}$: $175.815 / 204.089$** | $10 / 20\text{ GeV}$: $176.031 / 176.085$ ($204.143$) | $+0.15\%$ ($P_0$), $+0.026\%$ ($\Delta_3$) |
| **Gauss–Legendre mesh $N_p$** (`CFL@500, P0 / D1`) | $48$: $607.28023 / 172.7639$ | **$72$: $607.28023 / 172.7639$** | **$144$: $607.28023 / 172.7639$** | $< 10^{-7}$ ($P_0$, $\Delta_1$) |
| **Gauss–Legendre mesh $N_p$** (`2SC@430, P0 / D3`) | $48$: $175.81532 / 204.0888$ | **$72$: $175.81532 / 204.0888$** | **$144$: $175.81532 / 204.0888$** | $< 10^{-7}$ ($P_0$, $\Delta_3$) |
| **$\tilde{\mu}_q$ matching grid $\Delta\tilde{\mu}_q$** ($\eta_V\!=\!0.75, \eta_D\!=\!1.25$: $\mu_{\text{tr}} / M_{\max}$) | $20\text{ MeV}$: $1692.345 / 2.4298$ | **$10\text{ MeV}$: $1704.163 / 2.4298$** | **$5\text{ MeV}$: $1704.488 / 2.4298$** | $0.019\%$ ($\mu_{\text{tr}}$), $0.000\%$ ($M_{\max}$) |
| **$\tilde{\mu}_q$ grid on `2SC+CFL` jump** ($\eta_V\!=\!0.75, \eta_D\!=\!1.25$: $\mathfrak{T}_{\text{QM}}(750)$) | $20\text{ MeV}$: $0.12561$ | **$10\text{ MeV}$: $0.11610$** | **$5\text{ MeV}$: $0.11016$** | $-0.0059$ ($O(\Delta\tilde{\mu}_q)$ jump-edge shift) |
| **TOV + tidal ODE `rtol`** ($P_c = 250$: $M / R / \Lambda$) | $10^{-5}$: $2.363816 / 12.320885 / 13.2588$ | **$10^{-6}$: $2.363817 / 12.320888 / 13.2584$** | **$10^{-8} / 10^{-10}$: $2.363816 / 12.320886 / 13.2585$** | $< 10^{-6}$ ($M, R$), $< 10^{-5}$ ($\Lambda$) |

---

## 5. Reproducibility and Opened References

**Exact reproduction command:**
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-007858/run_analysis.py
```
Runtime: $\sim 264.5\text{ s}$ on 2 CPU cores; verifies [`data/MANIFEST.sha256`](data/MANIFEST.sha256), passes all Module 0 unit tests (including neutrality $\le 7.61\times 10^{-8}\text{ fm}^{-3}$ and smooth-branch $|dP/d\mu_B - n_B|/n_B \le 4.90\times 10^{-3}$), and writes [`results_summary.json`](results_summary.json).

**Opened and verified references:**
1. L. Brandes and W. Weise, *Phys. Rev. D* **111**, 034005 (2025), [arXiv:2412.05923](https://arxiv.org/abs/2412.05923).
2. K. Fukushima and S. Minato, *Phys. Rev. D* **111**, 094006 (2025), [arXiv:2411.03781](https://arxiv.org/abs/2411.03781).
3. H. Gholami, M. Hofmann, and M. Buballa, *Phys. Rev. D* **111**, 014006 (2025), [arXiv:2408.06704](https://arxiv.org/abs/2408.06704).
4. A. Geißel, T. Gorda, and J. Braun, *Phys. Rev. Lett.* **135**, 211901 (2025), [arXiv:2504.03834](https://arxiv.org/abs/2504.03834).
5. S.-P. Tang, Y.-J. Huang, and Y.-Z. Fan (2026), [arXiv:2606.03707v3](https://arxiv.org/abs/2606.03707).
6. B.-A. Li, *Phys. Rev. Lett.* **136**, 242301 (2026), [arXiv:2601.13374](https://arxiv.org/abs/2601.13374).
7. W.-J. Xie and C.-J. Xia (2026), [arXiv:2612.26189](https://arxiv.org/abs/2612.26189).
8. K. Maslov, R. Rapp, J. Grefa, V. Dexheimer, and C. Ratti (2026), [arXiv:2608.28879](https://arxiv.org/abs/2608.28879).
9. J. O. Andersen, M. Linares, and M. P. Nødtvedt, *Phys. Lett. B* **880**, 140720 (2026), [arXiv:2605.05816](https://arxiv.org/abs/2605.05816).
10. H. Göttling, L. Hoff, K. Hebeler, and A. Schwenk, *Phys. Rev. C* **113**, 055804 (2026), [arXiv:2512.19593v2](https://arxiv.org/abs/2512.19593) ([Zenodo 18983106](https://zenodo.org/records/18983106)).

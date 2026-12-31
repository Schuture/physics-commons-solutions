# `PC-012165`: Microphysical Friction, IR Screening, Relativistic Transition-Radiation Bridging, and Bubble-Wall Dynamics in Strong Two-Step $Z_2$-xSM Transitions

## 1. Scope and Executive Summary

We compute the microscopic friction pressure $P_{\rm op}(v_w, \gamma_w)$ and resulting bubble-wall dynamics **without fitting any effective drag parameter** across a 6-benchmark ladder of two-step electroweak phase transitions $(0, w_s) \to (v_h, 0)$ in the $\mathbb{Z}_2$-symmetric singlet-extended Standard Model ($Z_2$-xSM), using:
1. **`WallGo` 1.1.2 + `WallGoCollision` 1.1.1** (installed from PyPI without Mathematica, computing fresh $2\to 2$ QCD collision tensors directly from `WallGo`'s shipped `matrixElements.qcd.json`): **all reported `WallGo` wall-speed and pressure calculations treat only the top quark as out of equilibrium, with $2\to 2$ QCD collisions** (holding $W^\pm, Z, h, s$, gluons, and light quarks in local thermal equilibrium inside `WallGo`; `build_collisions.py` also includes an EW `TopL+TopR+W` builder from `matrixElements.ew.json` not used in the reported benchmark numbers). Our `WallGo` study includes **explicit IR-screening regulator variations**, **consistent thermal masses in both Liouville operator and collision integrals** (following `arXiv:2607.14867` Sec. 2.3), **$N=5\text{--}11$ momentum-basis and initial-guess convergence audits across all five steady benchmarks plus $N=5\text{--}15$ asymptotic and $N=21$ shipped-Debye audits at `BM5`**, and **self-consistent curved-path $O(3)$ Euclidean bounce nucleation temperatures** $T_n$ ($S_3(T_n)/T_n = 140$), surface tension $\sigma$, proper wall width $L_w$, and $\beta/H_* = T_n\, d(S_3/T)/dT|_{T_n}$.
2. **Exact relativistic $1\to 1$ ballistic pressure** $P_{1\to 1}^{\rm ball}(\gamma_w, T_n)$ for all 6 mass-changing species ($t, W^\pm, Z, h, G^\pm/G^0, s$) — explicitly including **finite symmetric-phase thermal masses** and the **negative singlet mass shift** $\Delta m_s^2 < 0$ (which *pushes* the wall in two-step transitions), cross-checked against the exact $v_w=0$ equilibrium pressure difference ($\text{rel. err} = 4.26\times 10^{-4}$) and the $\gamma_w \to \infty$ Bödeker–Moore LO limit ($\text{rel. err} = 3.97\times 10^{-6}$).
3. **All-orders leading-log (LL) resummed transition radiation** comparing:
   - **Gouttenoire, Jinno, Sala (2022) `arXiv:2112.07686`** exact Eq. (97) soft-collinear Sudakov resummation with non-Abelian phase-space saturation IR cutoff $\mu = \max(m_{\rm th}, m_{\rm sat}(\gamma_w))$ (Eqs. 50, 57), **finite wall-width suppression** $\mathcal{W}_{\rm wall}(L_w)$ (Eq. 134), and an **independent Sudakov Monte Carlo particle shower** with parent energy depletion (matching analytic integration within $<0.9\sigma$ in both EW and asymptotic regimes);
   - **GJS asymptotic Eq. (98) ($\kappa=4$)** (showing it overpredicts friction by $\sim 5\text{--}10\times$ at EW temperatures where $m_{c,s}/m_{c,h} \sim 0.35\text{--}0.7$);
   - **Höche, Kozaczuk, Long, Turner, Wang (2020/2021) `arXiv:2007.10343`** ($P \propto \gamma_w^2 T_n^4$, exact Table 1 reproduced to $0.01\%$, explicitly flagged as the disputed quadratic scaling challenged by `2112.07686` App. F).
4. **Exact spherical relativistic bubble-wall equation of motion** $\sigma\, d\gamma_w/dR + 2\sigma\gamma_w/R = \Delta V_0 - P_{1\to 1}^{\rm ball}(\gamma_w) - P_{\rm TR}(\gamma_w)$ from $R_0 = 2\sigma/\Delta V_{\rm eff}(T_n)$ to the typical collision radius $R_{\rm coll} = (8\pi)^{1/3} v_w / \beta$ (validated against exact vacuum runaway to $\text{rel. err} = 7.71\times 10^{-11}$), yielding terminal $\gamma_{\rm eq}$, $\gamma_w(R_{\rm coll})$, and energy-budget partition ($\kappa_{\rm wall}$ vs $\kappa_{\rm fluid}$).

### Headline Quantitative Findings (Strictly Scoped to Tested $Z_2$-xSM Benchmarks; Top-Only Out-of-Equilibrium QCD in `WallGo`)
- **Steady deflagrations/hybrids at $N=11, M=30$ across the first five benchmarks (`WallGo`, top quark only out of equilibrium, $2\to 2$ QCD `asymptotic` screening):**
  - At `BM1_WallGo_Tn100` (`mh2=120, lHS=0.90, T_n=100 GeV`, `S3/T=241.6`), `WallGo` gives a guess-independent deflagration $v_w = 0.3999 \pm 0.0119$ at $N=11, M=30$ (nominal guess $L_w T_n = 3.74$; spread $0.3974\text{--}0.4010$ across $L_w T_n \in [2.0, 5.0]$, identical between `AUTO` and `NONE`; earlier single-thread `N=11` `AUTO` $0.3996$; $N=9$: $0.4007$, $N=7$: $0.3810$, $N=5$: $0.4307$). Shifting $T_n$ by just **$-3.2\%$** to the true bounce value $T_n = 96.83$ GeV (`S3/T=140.06`, `BM1_xSM_120_0.90`) drives $v_{\rm LTE}: 0.620 \to 1.000$ and raises the $N=11$ deflagration speed to **$v_w = 0.5140 \pm 0.0073$** ($0.5140\text{--}0.5159$ across guesses $2.0\text{--}5.0$, identical for `AUTO` and `NONE`, **`+28.5%`** shift at $N=11$; vs $0.381 \to 0.527$, $+38\%$ at $N=7$, matching `2510.27691` Table 3's large $T_n$ sensitivity), while creating a negative-pressure detonation branch. At `BM2_xSM_100_0.80` (`100, 0.80, 1.0`, $T_n = 89.34$ GeV), $N=11, M=30$ gives **$v_w = 0.4529 \pm 0.0114$** ($0.4497\text{--}0.4529$ across guesses $2.0\text{--}5.0$, `AUTO` = `NONE`; vs $0.447 \pm 0.071$ at $N=7$), and at `BM3_xSM_100_0.85` ($T_n = 70.54$ GeV), $v_w = 0.5941 \pm 0.0151$ (`NONE`; $0.5883$ `AUTO`).
  - **Revised result for `BM4 (100, 0.87, 1.0)` ($\alpha_n = 0.0201$, $T_n = 58.98$ GeV, $v_J = 0.7517$):** We **withdraw** the earlier $N=7, M=30$ `RUNAWAY` classification. That outcome was an artifact of `WallGo`'s frozen initial-guess spatial grid toggling the discrete `truncationOption="AUTO"` tail switch at $N=7$ (6 $p_z$ modes; Sec. 4.3). Increasing momentum resolution or disabling discontinuous truncation eliminates the sign flip and establishes a guess-independent **steady deflagration/hybrid**: at $N=11, M=30$, **`v_w = 0.7097 ± 0.0125`** across all initial guesses $L_w T_n \in [2.0, 5.0]$ with `truncationOption="NONE"` ($0.013\%$ spread) and **`0.7095–0.7133`** with `"AUTO"` ($L_h T_n = 2.16, L_s T_n = 1.60$), confirmed at $M=40$, with Liouville thermal masses ON ($v_w = 0.7300\text{--}0.7302$), and with shipped Debye tables ($v_w = 0.7357$ at $N=11$, with $P(v_J)$ growing further positive at $N=21$). Because `BM4` still possesses a strongly negative detonation branch ($P(v_w) < 0$ for $v_w > v_J$) and violates WKB ($L_w T_n = 2.72$), the relativistic transition-radiation halting estimate **$\gamma_{\rm eq} = 51.19$ (`GJS_sat_Lw`)** is **explicitly conditional on entering the detonation/runaway branch**.
  - **Inconclusive runaway status at `BM5 (100, 0.88, 1.0)` ($\alpha_n = 0.0354$, $\Delta V_0 / P_{\rm ball} = 1.890$, $\beta/H_* = 412$, $v_J = 0.7933$) under `asymptotic` screening through $N=15$:** Under `asymptotic` QCD screening at $M=30$ (`truncationOption="NONE"`), $P(v_J)$ climbs monotonically toward zero from $-5.93\times 10^6\text{ GeV}^4$ ($-22.3\%\,\Delta V_{\rm eff}$) at $N=5$ to $-7.63\times 10^5$ ($-2.86\%$) at $N=11$, $-4.17\times 10^5$ ($-1.57\%$; range $-4.93\times 10^5$ to $-3.65\times 10^5$, `trE = 6.4%`) at $N=13$, and **$-1.13\times 10^5\text{ GeV}^4$ ($-0.42\%$; range $-1.91\times 10^5$ to $-7.81\times 10^4$, `trE = 5.2%`; identical for `AUTO` at nominal guess $2.54$)** at $N=15$. Separating spatial-grid convergence ($M=24 \to 30 \to 40$ at $N=15$: $+3.04\times 10^4 \to -1.13\times 10^5 \to -1.67\times 10^5\text{ GeV}^4$, i.e. $-0.63\%\,\Delta V_{\rm eff}$ at $M=40$, `trE = 5.0%`) confirms that the $M=24$ sign flip is a coarse-grid effect, yet even at spatially converged $M=40$ the $N=13 \to 15$ rise ($+3.04\times 10^5\text{ GeV}^4$, from $-4.72\times 10^5$ to $-1.67\times 10^5$) is $1.8\times$ the remaining negative margin and the $5.0\%$ truncation error ($\sim 6.5\times 10^5\text{ GeV}^4$) is nearly $4\times$ $|P(v_J)|$. We therefore report **`BM5` runaway as inconclusive under asymptotic screening** (in addition to WKB breakdown at $L_w T_n = 2.54$). By contrast, turning on the top thermal mass in the Liouville operator (`Lon=True`, $N=15, M=30$) lowers $P_{\rm out}$ to give $-1.12\times 10^6\text{ GeV}^4$ ($-4.22\%$), and under WallGo's shipped **Debye** screening $P(v_J)$ remains negative through $N=21$ ($-1.57\times 10^6$ `AUTO` / $-1.55\times 10^6$ `NONE` at $M=18$, $-1.39\times 10^6$ / $-1.42\times 10^6\text{ GeV}^4$ at $M=24$, $-5.2\%\text{ to }-5.9\%\,\Delta V_{\rm eff}$, `trE = 3.0%–6.1%`).
  - **Conditional relativistic halting at `BM5`:** **Conditionally on runaway** (entering the negative-pressure detonation branch $v_w > v_J$, or under Debye screening where runaway persists through $N=21$), ballistic $1\to 1$ friction alone accelerates `BM5` to $\gamma_{\rm coll} = 2.25\times 10^{13}$ (**$\kappa_{\rm wall} = 0.471$**), whereas resummed GJS transition radiation **halts the wall well before collision** ($R_{\rm coll} \gg R_{\rm eq}$): **$\gamma_{\rm eq} = 27.11$** (thin-wall) $\to$ **$\gamma_{\rm eq} = 73.11$** (including finite wall width $\mathcal{W}_{\rm wall}$ at $m_W L_w = 4.18$, a **$2.7\times$ increase**), vs $5.76$ (naive GJS Eq. 98, $\kappa=4$) and $2.52$ (disputed HKLTW $\gamma^2$). Conditionally on runaway, **$\kappa_{\rm wall}$ collapses by 11–12 orders of magnitude** ($0.471 \to 1.53\times 10^{-12}$), leaving a fluid-dominated energy budget ($\kappa_{\rm fluid}^{\rm Espinosa} = 0.0454$, remainder in plasma heating).
- **WKB and thin-wall breakdown flagged explicitly:** Along the `BM:xSM1` ladder, the bounce wall thickness shrinks from $L_w T_n = 4.39$ (`BM2`) $\to$ $3.17$ (`BM3`) $\to$ $2.72$ (`BM4`) $\to$ $2.54$ (`BM5`; `WallGo` $N=11\text{--}15$ tanh widths shrink to $L_h T_n = 2.16, L_s T_n = 1.60$ at `BM4` and $1.76, 1.32$ at `BM5`). Thus **Boltzmann WKB ($L_w T_n > 3$) fails for `BM4` and `BM5`**, and **thin-wall transition radiation ($m_W L_w \ll 1$) is violated across ALL six benchmarks** ($m_W L_w = 3.34\text{--}4.35$), making $\mathcal{W}_{\rm wall}$ a factor-of-$2.7\text{--}3.5\times$ systematic on $\gamma_{\rm eq}$!
- **IR-screening & thermal-mass sensitivity (quantifying `2510.27691` Table 3):** On `BM1_WallGo_Tn100` (`N=7, M=30`, top-only QCD), varying the gluon propagator IR mass from `asymptotic` ($m_g^2 = g_s^2 T^2$, $m_q^2 = g_s^2 T^2/3$) down to `branchina` ($g_s^2, g_s^2/6$), `ir_soft` ($0.25 g_s^2, g_s^2/6$), and `ir_mag` ($\frac{g_s^2}{4\pi} g_s^2, g_s^2/6$) shifts $v_w$ from **$0.3810 \to 0.4673 \to 0.4774 \to 0.4805$** (**$+26.1\%$** spread; adding `branchina` thermal mass in the Liouville operator shifts $0.4673 \to 0.4976$, **$+6.5\%$**). On `BM1_xSM_120_0.90` ($T_n=96.83$ GeV), the same variation shifts $0.5272 \to 0.5513 \to 0.5592 \to 0.5621$ (**$+6.6\%$**).
- **Non-monotonic finite-wall-width multi-root behavior:** At `BM1_WallGo_Tn100` and `BM2_xSM_100_0.80` (right near $\Delta V_0 / P_{\rm ball} \approx 1.09\text{--}1.11$), $\mathcal{W}_{\rm wall}(L_w)$ turns off soft radiation at low $\gamma_w$ while the $1\to 1$ reflection bump peaks near $\gamma_w \sim 1.5\text{--}2$, producing **3 physical crossings** for `BM1_WallGo_Tn100` (a dip to $-0.0029\,\Delta V_0$ over $\gamma \approx 1.9\text{--}2.7$, plus the upper stable root at $\gamma \approx 25.4$; raw scans yield 4–5 sign changes due to tiny Gauss–Legendre noise near $p_z^2=\Delta m^2$ around $\gamma\approx 2.6\text{--}2.7$) and **3 crossings** for `BM2`.
- **Scope exclusions (what is NOT claimed):** All reported `WallGo` results treat **only the top quark as out of equilibrium with $2\to 2$ QCD collisions** (no out-of-equilibrium $W, Z, h, s$ or EW collisions in the reported `WallGo` speeds/pressures); no full momentum-dependent HTL self-energies or NLL $2\to 2$ collision integrals; no $1\to 2$ splitting inside the moderate-$v_w$ Boltzmann solver; no full 2-loop/3D-EFT effective potential (only 1-loop CW+thermal and Arnold–Espinosa Daisy check); no treatment of the reflected-boson layer in front of the wall (`2112.07686` Sec. 4.4) or multiple wall oscillations behind the rising front (`2112.07686` fn. 11).

---

## 2. Model, Effective Potential, and Bounce Characterization

We use `WallGo`'s exact $Z_2$-xSM Lagrangian convention (`SingletStandardModel_Z2`):
$$V_0(h, s) = \frac{1}{2}\mu_h^2 h^2 + \frac{1}{4}\lambda_h h^4 + \frac{1}{2}\mu_s^2 s^2 + \frac{1}{4}\lambda_s s^4 + \frac{1}{4}\lambda_{hs} h^2 s^2,$$
with SM inputs $v_0 = 246$ GeV, $m_h = 125$ GeV, $M_W = 80.379$ GeV, $M_Z = 91.1876$ GeV, $M_t = 173$ GeV, $g_3 = 1.227992$, $\mu_{\rm RG} = 125$ GeV, and 1-loop Coleman–Weinberg + unresummed thermal potential (CosmoTransitions-matched $J_b, J_f$ tables shipped with `WallGo`). Note that $\lambda_{hs}^{\rm WallGo} = \lambda_{hs}^{\text{Eq. (2.1) of }2510.27691}$ (since $\Phi^\dagger \Phi = h^2/2$).

For each benchmark, we solve the $O(3)$ spherical bounce ODE along a curved quadratic-Bézier path between $(0, w_s)$ and $(v_h, 0)$ (straight-line paths cross the high central quartic hill and overestimate $S_3/T$ by $2.5\text{--}5.3\times$), verifying Derrick's 3D virial identity $T_{\rm kin} + 3 V_{\rm pot} = 0$, and bisecting $S_3(T_n)/T_n = 140$. Surface tension is computed via the planar-kink virial integral $\sigma = \int dr\, (\phi')^2$, wall width via $\max|\phi'| = \Delta\phi/(2 L_w)$, and $\beta/H_* = T_n\, d(S_3/T)/dT|_{T_n}$.

| Benchmark `(m_s, λ_hs, λ_s)` | $T_c$ [GeV] | $T_n$ [GeV] | $v_h/T_n$ | $w_s/T_n$ | $\alpha_n$ | $\Delta V_{\rm eff}$ [$\text{GeV}^4$] | $\Delta V_0$ [$\text{GeV}^4$] | $P_{\rm BM,LO}$ [$\text{GeV}^4$] | $P_{\rm ball}(\infty)$ [$\text{GeV}^4$] | $\Delta V_0 / P_{\rm BM,LO}$ | $\Delta V_0 / P_{\rm ball}$ | $\sigma$ [$\text{GeV}^3$] | $L_w T_n$ | $\beta/H_*$ | $S_3/T$ (`straight`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BM1_WallGo_Tn100` `(120, 0.90, 1.0)` | 108.22 | 100.00* | 1.95 | 1.05 | 0.00252 | $8.44\times 10^6$ | $5.27\times 10^7$ | $6.11\times 10^7$ | $4.76\times 10^7$ | 0.863 | 1.108 | $4.51\times 10^5$ | 3.74 | 5019 | 241.6 (569.8) |
| `BM1_xSM_120_0.90` `(120, 0.90, 1.0)` | 108.22 | 96.83 | 2.07 | 1.09 | 0.00312 | $1.19\times 10^7$ | $5.50\times 10^7$ | $6.13\times 10^7$ | $4.76\times 10^7$ | 0.897 | 1.155 | $4.47\times 10^5$ | 3.78 | 2046 | 140.1 (352.5) |
| `BM2_xSM_100_0.80` `(100, 0.80, 1.0)` | 100.15 | 89.34 | 2.35 | 1.28 | 0.00394 | $1.14\times 10^7$ | $4.89\times 10^7$ | $5.63\times 10^7$ | $4.50\times 10^7$ | 0.868 | 1.087 | $3.96\times 10^5$ | 4.39 | 2474 | 140.1 (696.7) |
| `BM3_xSM_100_0.85` `(100, 0.85, 1.0)` | 90.77 | 70.54 | 3.23 | 1.74 | 0.01008 | $1.97\times 10^7$ | $4.18\times 10^7$ | $4.14\times 10^7$ | $3.31\times 10^7$ | **1.010** | 1.263 | $4.90\times 10^5$ | 3.17 | 999 | 140.1 (655.8) |
| `BM4_xSM_100_0.87` `(100, 0.87, 1.0)` | 86.56 | 58.98 | 3.97 | 2.14 | 0.02010 | $2.41\times 10^7$ | $3.77\times 10^7$ | $3.06\times 10^7$ | $2.45\times 10^7$ | **1.234** | 1.539 | $4.85\times 10^5$ | **2.72** | 595 | 140.0 (691.3) |
| `BM5_xSM_100_0.88` `(100, 0.88, 1.0)` | 84.32 | 50.90 | 4.66 | 2.52 | 0.03545 | $2.66\times 10^7$ | $3.54\times 10^7$ | $2.33\times 10^7$ | $1.87\times 10^7$ | **1.518** | 1.890 | $4.49\times 10^5$ | **2.54** | 412 | 140.0 (748.3) |

*\*Shipped `WallGo` nominal $T_n=100$ GeV override. Note: Arnold–Espinosa Daisy resummation on `BM1_xSM_120_0.90` gives $T_c=110.85$ GeV ($+2.4\%$), $T_n=97.91$ GeV ($+1.1\%$), $v_h/T_n=2.12$, $\alpha_n=0.00319$, $\Delta V_0/P_{\rm BM,LO}=0.850$, $\Delta V_0/P_{\rm ball}=1.097$, $L_w T_n = 3.64$, $\beta/H_* = 1922$.*

**Physical insight on $\Delta V_0 / P_{\rm ball} > \Delta V_0 / P_{\rm BM,LO}$:** Across every benchmark, the singlet scalar *loses* mass across the wall (e.g., `BM5`: $m_{s,\rm sym} = 183.3$ GeV $\to m_{s,\rm brk} = 95.5$ GeV), providing a negative friction (outward push), while finite symmetric-phase thermal masses ($m_{t,\rm sym}=36.1$ GeV, $m_{W,\rm sym}=31.8$ GeV at `BM5`) suppress the exact $1\to 1$ ballistic pressure from $P_{\rm BM,LO}$ to $P_{\rm ball}(\infty)$ by $20\text{--}22\%$.

---

## 3. Analytical & Monte Carlo Verification of Relativistic Friction & EOM

All limiting cases were verified independently in `verify_physics.py` (with `s2w=0.22301`, `alpha_W=0.033983`, `alpha_em=0.007579`, SM charge sums verified against `2007.10343` Eq. (91) & Table 1: `sum_{a,b} nu_a g_a C_{abW} = 28.00`, `C_{abZ} = 11.90` in $\alpha_W$ units):

| Check | Result | Reference / Exact | Error / Residual |
|---|---|---|---|
| `2007.10343` Table 1 ($\alpha_s=0.04, \alpha=0.01$) | `h:0.224%`, `Z:0.418%`, `u:0.475%`, `l:0.175%`, `W:0.53%` | `0.22%, 0.41%, 0.46%, 0.17%, 0.52%` | $\le 0.015\%$ abs |
| $1\to 1$ ballistic ($\gamma_w=10^5, m_{\rm sym}=0$) | $P_{\rm ball}/T^4 = 0.670030$ | $P_{\rm BM,LO}/T^4 = 0.670027$ | **$3.97\times 10^{-6}$** |
| $1\to 1$ ballistic ($v_w=0, T_+=T_-$) | $P_{\rm ball}(0)/T^4 = 0.023728$ | $\Delta p_{\rm eq}/T^4 = 0.023718$ | **$4.26\times 10^{-4}$** |
| GJS `2112.07686` Int vs Sudakov MC ($m_h=90.5, m_s=62.6, \gamma=10^4, 4\times 10^5$ ev) | $R_{\rm int}=0.0373$, $T_{\rm int}=0.0639$ | $R_{\rm MC}=0.0335\pm 0.0043$, $T_{\rm MC}=0.0658\pm 0.0025$ | $0.88\sigma / 0.76\sigma$ |
| GJS Int vs Sudakov MC ($m_h/m_s=20, \gamma=10^5, 2\times 10^5$ ev) | $R_{\rm int}=13.0506$, $T_{\rm int}=4.7564$ | $R_{\rm MC}=13.1614\pm 0.1323$, $T_{\rm MC}=4.7473\pm 0.0366$ | $0.84\sigma / 0.25\sigma$ |
| GJS asymptotic Eq. (98) check ($m_h/m_s=20$) | $P_{\rm int}/P_{\rm Eq.98}(\kappa=4) = 0.687$ | Effective $\kappa=2.75$ (`2112.07686` Fig. 3) | Consistent |
| Spherical vacuum EOM ($P_{\rm fric}=0, R_{\rm coll}/R_0=10^6$) | $\gamma_{\rm num} = 6.666667\times 10^5$ | $\gamma_{\rm exact} = 6.666667\times 10^5$ | **$7.71\times 10^{-11}$** |

*(Note: During verification, our independent Sudakov MC check caught and fixed a lower-bound bug $x_{\rm lo}$ in the transmitted region Eq. (78) — correcting a $5.4\times$ error at $m_h/m_s=20$ — and our $\gamma_w=10^5$ limit test caught and fixed a missing Lorentz-invariant flux factor $E_{\rm wall}/E_{\rm pl}$ and float64 cancellation in $p_z - \sqrt{p_z^2 - \Delta m^2}$.)*

**Double-counting avoidance:** At moderate $v_w$ ($v_w \le v_J$ and low-$\gamma$ detonations), `WallGo` computes the full hydrodynamic + Boltzmann $1\to 1$ pressure $P_{\rm WallGo} = P_{\rm eq} + P_{\rm out} = P_{\rm fric} - \Delta V_{\rm eff}$. In the ultrarelativistic detonation limit ($T_+ = T_n$, no shock), $1\to 1$ collisions freeze out ($\tau_{\rm mfp}\gamma_w \gg L_w$), so $P_{\rm WallGo} \to P_{1\to 1}^{\rm ball}(\gamma_w) - \Delta V_0$. Transition radiation ($1\to 2$ / $1\to n$) is absent from `WallGo`'s $2\to 2$ kernel and turns on smoothly via $\mathcal{W}_{\rm wall}(L_w)$ and kinematic thresholds $x E_a > \sqrt{k_\perp^2 + m_{c,s}^2}$, preventing double counting. *(Caveat: at `mult=0.01`, `WallGo` $N=7$ spectral solver with `truncationOption="AUTO"` does not converge cleanly to the ballistic limit due to oscillatory $\delta f$ when collision damping disappears.)*

---

## 4. WallGo Results, Relativistic EOM, and Energy Budget Partition

### 4.1 Main Results Across All Six Benchmarks (`WallGo`: Top Quark Only Out of Equilibrium, $2\to 2$ QCD `asymptotic`, `M=30`; $\beta/H_*$ from Bounce)

All reported `WallGo` wall speeds and pressures in Secs. 4–5 treat **only the top quark as out of equilibrium, with $2\to 2$ QCD collisions** (keeping $W^\pm, Z, h, s$, gluons, and light quarks in equilibrium inside `WallGo`; $W, Z, h, G, s$ enter the relativistic $1\to 1$ ballistic pressure and $W, Z$ enter leading-log transition radiation). Every benchmark below now has converged **`N=11, M=30`** `WallGo` values (`BM5` is further audited through $N=15$ asymptotic and $N=21$ shipped Debye in Sec. 4.3). Because `BM1`–`BM4` admit steady deflagrations/hybrids and `BM5` runaway is **inconclusive under asymptotic screening through $N=15$**, **all relativistic $\gamma_{\rm eq}$, $\gamma_{\rm coll}$, and $\kappa_{\rm wall}$ columns apply conditionally on runaway** (entering the negative-pressure detonation branch $v_w > v_J$, or under Debye screening for `BM5`).

| Benchmark | $v_J$ | $v_{\rm LTE}$ | `WallGo` $v_w$ at $N=11, M=30$ (type) | `WallGo` $(L_h, L_s) T_n$ | $\gamma_{\rm eq}$ (`GJS_sat_Lw`)§ | $\gamma_{\rm eq}$ (`GJS_sat_thin`)§ | $\gamma_{\rm eq}$ (`GJS_eq98, κ=4`)§ | $\gamma_{\rm eq}$ (`HKLTW γ²`*)§ | $\gamma_{\rm coll}$ (`1→1 only`)§ | $\kappa_{\rm wall}$ (`GJS_Lw` / `1→1 only`)§ | $\kappa_{\rm fluid}^{\rm Esp}$ (deton) | WKB / Thin-wall |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `BM1_WallGo_Tn100` | 0.644 | 0.620 | $0.3999\pm 0.0119$ (`0.3974–0.4010`, `AUTO`=`NONE`; $0.3996$ earlier; $0.381$ $N=7$, `DEF`) | (4.56, 3.17) | 1.95† ($\gamma_{\rm coll}$=25.41, cond.) | 1.73 | 1.20 | 1.01 | $1.56\times 10^{11}$ | $1.6\times 10^{-11}$ / 0.097 | 0.0034 | OK / **FAIL** ($m_W L_w$=3.34) |
| `BM1_xSM_120_0.90` | 0.652 | **1.000** | **$0.5140\pm 0.0073$** (`0.5140–0.5159`, `AUTO`=`NONE`; $0.527$ $N=7$, `DEF`)‡ | (5.01, 3.26) | 34.98 (cond.) | 10.86 | 1.24 | 1.01 | $5.95\times 10^{11}$ | $7.9\times 10^{-12}$ / 0.134 | 0.0042 | OK / **FAIL** ($m_W L_w$=3.48) |
| `BM2_xSM_100_0.80` | 0.661 | 0.651 | **$0.4529\pm 0.0114$** (`0.4497–0.4529`, `AUTO`=`NONE`; $0.447$ $N=7$, `DEF`)‡ | (4.52, 3.26) | 1.54† (cond.) | 1.48 | 1.19 | 1.01 | 1.56 (halts) | $3.6\times 10^{-13}$ / $3.6\times 10^{-13}$ | 0.0128 | OK / **FAIL** ($m_W L_w$=4.35) |
| `BM3_xSM_100_0.85` | 0.708 | **1.000** | $0.5941\pm 0.0151$ (`NONE`; $0.5883$ `AUTO`; $0.632$ $N=7$, `DEF`) | (2.94, 2.10) | 33.40 (cond.) | 9.67 | 1.43 | 1.22 | $2.43\times 10^{12}$ | $2.9\times 10^{-12}$ / 0.208 | 0.0135 | OK / **FAIL** ($m_W L_w$=3.89) |
| `BM4_xSM_100_0.87` | 0.752 | **1.000** | **$0.7097\pm 0.0125$** (`NONE`; $0.7095\text{--}0.7133$ `AUTO`, `DEF/HYB`)**¶** | (2.16, 1.60) | **51.19 (cond.)** | 18.17 (cond.) | 2.61 | 1.66 | $8.77\times 10^{12}$ | $2.0\times 10^{-12}$ / 0.350 | 0.0264 | **FAIL** ($L_w T_n$=2.72) / **FAIL** (3.91) |
| `BM5_xSM_100_0.88` | 0.793 | **1.000** | **`INCONCLUSIVE` (asym $N=5\text{--}15$); `RUNAWAY` (Debye $N=21$)**#** | (1.76, 1.32) | **73.11 (cond.)** | 27.11 (cond.) | 5.76 | 2.52 | $2.25\times 10^{13}$ | $1.5\times 10^{-12}$ / **0.471** (cond.) | 0.0454 | **FAIL** ($L_w T_n$=2.54) / **FAIL** (4.18) |

*§For `BM1`–`BM4` (`WallGo` steady deflagrations/hybrids, $v_w < v_J$) and for `BM5` under asymptotic screening (runaway inconclusive through $N=15$), all relativistic detonation/transition-radiation entries ($\gamma_{\rm eq}, \gamma_{\rm coll}, \kappa_{\rm wall}$) are **explicitly conditional on runaway** (entering the negative-pressure detonation/runaway branch $v_w > v_J$, or under Debye screening for `BM5`).*  
*¶Withdrawn from earlier `RUNAWAY` claim: see Sec. 4.3 for the full $N=5\text{--}11$ (`asymptotic`) and $N=11, 21$ (`Debye`) diagnosis and guess-independence proof.*  
*#Under `asymptotic` screening (`NONE`), $P(v_J)$ rises monotonically with $N$ to $-1.13\times 10^5\text{ GeV}^4$ ($-0.42\%\,\Delta V_{\rm eff}$) at $N=15, M=30$ and $-1.67\times 10^5$ ($-0.63\%$) at $N=15, M=40$ (still smaller than the $N=13\to 15$ rise $+3.04\times 10^5$ and `trE = 5.0%`), making runaway inconclusive; under shipped `Debye` screening, $P(v_J)$ stays negative through $N=21$ ($-1.55\times 10^6$ at $M=18$ and $-1.42\times 10^6\text{ GeV}^4$ at $M=24$, $-5.4\%\text{ to }-5.8\%\,\Delta V_{\rm eff}$) — see Sec. 4.3.*  
*\*`HKLTW` (`2007.10343`) quadratic-in-$\gamma_w$ scaling is challenged by `2112.07686` App. F; shown for theory bracketing. Here $\kappa_{\rm wall} \equiv E_{\rm wall} / [(4\pi/3) R_{\rm coll}^3 \Delta V_0] = 3\sigma \gamma_{\rm coll} / (R_{\rm coll}\Delta V_0)$; normalizing by $\Delta V_{\rm net} = \Delta V_0 - P_{\rm ball}$ instead shifts `BM5` to $3.25\times 10^{-12}$ (`GJS_Lw`) / $1.00$ (`1→1 only`).*  
*†Non-monotonic `P_net(γ)` due to finite-wall-width $\mathcal{W}_{\rm wall}$ turning on past the $1\to 1$ reflection bump: `BM1_WallGo_Tn100` has **3 physical zero crossings** (dip to $-0.0029\,\Delta V_0$ over $\gamma\approx 1.9\text{--}2.7$ + upper root $\gamma\approx 25.4$; raw bracket count 4–5 includes Gauss–Legendre noise near $p_z^2=\Delta m^2$), `BM2` has **3**; `BM1_xSM_120_0.90`, `BM3`, `BM4`, `BM5` all have a unique crossing (`z_Lw=1`, `z_th=1`).*  
*‡`WallGo` detonation scan hit the cap `vwMaxDeton=0.995` on `BM1_xSM_120_0.90` and `BM2_xSM_100_0.80` (indicating runaway above $v_w=0.995$ on the detonation branch; note `BM3`'s detonation return raised `AttributeError: wallWidths` on `ESolutionType.RUNAWAY`).*  
*Note: Non-Abelian phase-space saturation mass $m_{\rm sat}(\gamma_{\rm eq}) < m_{W,\rm th}$ for all 6 benchmarks ($\gamma_{\rm eq} \le 73$), so `GJS_sat_thin` and `GJS_thermal` coincide identically here. Transition-radiation IR-cutoff sensitivity (thin-wall, $n_k=n_x=72$, from `results_summary_pc012165.json`): on `BM5`, $\gamma_{\rm eq} = 8.66$ ($\mu = 0.5 m_{\rm th}$), $27.02$ ($\mu = m_{\rm th}$), $52.35$ (Debye), $305.82$ ($\mu = 2 m_{\rm th}$); on `BM4` (conditional), $4.24 / 18.20 / 38.18 / 432.13$; on `BM3` (conditional), $1.65 / 9.60 / 24.39 / 1254.08$.*

### 4.2 IR-Screening & Thermal-Mass Sensitivity (Quantifying `2510.27691` Table 3)

Varying the gluon/quark propagator mass in `WallGoCollision` (`N=7, M=30`, top quark only out of equilibrium, $2\to 2$ QCD collisions) and toggling thermal masses in the Boltzmann Liouville operator (`Lon` vs `Loff`, `arXiv:2607.14867`):

| Preset | $(m_g^2/T^2,\; m_q^2/T^2)$ | Liouville $m_{\rm th}$ | `BM1_WallGo_Tn100` $v_w$ | `BM1_xSM_120_0.90` $v_w$ |
|---|---|---|---:|---:|
| `asymptotic` (`2510.27691` Eq. 2.2) | $(g_s^2,\; g_s^2/3)$ | OFF | `0.3810` | `0.5272` |
| `branchina` (`2607.14867` Eq. 2.28) | $(g_s^2,\; g_s^2/6)$ | OFF | `0.4673` | `0.5513` |
| `branchina` (`2607.14867` Eq. 2.28) | $(g_s^2,\; g_s^2/6)$ | ON | `0.4976` | — |
| `ir_soft` | $(0.25 g_s^2,\; g_s^2/6)$ | OFF | `0.4774` | `0.5592` |
| `ir_mag` | $(\frac{g_s^2}{4\pi} g_s^2,\; g_s^2/6)$ | OFF | `0.4805` | `0.5621` |

*(Across `asymptotic → ir_mag`, $v_w$ increases by $+26.1\%$ on `BM1_WallGo_Tn100` and $+6.6\%$ on `BM1_xSM_120_0.90`; including the `branchina` thermal mass in the Liouville operator further increases `BM1_WallGo_Tn100` by $+6.5\%$ to $0.4976$, consistent with `2607.14867`'s mild top-quark cancellation.)*

### 4.3 Diagnosis of Initial-Guess Sensitivity at `BM4 (100, 0.87, 1.0)` and `N = 5–15` (Asymptotic) / `N = 21` (Debye) Audit of `BM4` and `BM5`

*(All runs in this section treat only the top quark as out of equilibrium, with $2\to 2$ QCD collisions.)*

**Root cause of the `N=7, M=30` sign flip at `BM4` ($T_n = 58.98$ GeV, $v_J = 0.75170$):**
In `WallGo` 1.1.2, `EOM.wallPressure()` calls `_updateGrid()` **once** using the initial wall-width guess (`wallThicknessGuess`) and keeps that 3-scale spatial grid fixed throughout the iteration loop. At $N=7$, the $p_z$ Chebyshev expansion has only $N-1 = 6$ modes and is still unconverged in the tail: at $v_w = 0.74$, the normalized $p_z$ Chebyshev magnitudes are `[0.873, 1.000, 0.686, 0.599, 0.555, 0.562]` for initial guess $L_w T_n = 2.72$ versus `[0.877, 1.000, 0.679, 0.596, 0.548, 0.528]` for guess $3.50$. Because `truncationOption="AUTO"` fits an exponential slope to only the last $\lfloor(N-1)/3\rfloor = 2$ modes, the tiny grid-induced tilt flips the slope sign from $+0.007$ (guess $2.72$) to $-0.020$ (guess $3.50$), abruptly zeroing modes 4–5 for guesses $\le 2.72$ (`truncatedTail = [False, True, False]`) while keeping them for guesses $\ge 3.5$ (`[False, False, False]`). This drops $P_{\rm out}$ by $2.4\times 10^6\text{ GeV}^4$, flipping $P(0.74)$ from $+4.75\times 10^5$ to $-1.79\times 10^6\text{ GeV}^4$ and $P(v_J)$ from $+1.43\times 10^6$ to $-7.32\times 10^5\text{ GeV}^4$. Even tighter solver tolerances (`pressRelErrTol=1e-3`, `forceImproveConvergence=True`) or finer $M=50$ do not remove this $N=7$ `AUTO` jump. Moreover, the apparent steady solution $v_w \approx 0.75105$ returned at $N=7$ (`AUTO`, guesses $3.5, 5.0$) is itself a bracketed artifact at that truncation discontinuity: interior `brentq` evaluations interpolate `wallParams` down to $\sim 2.16$, re-triggering truncation and negative pressure for all $v_w < v_J$.

**Elimination of guess sensitivity and monotonic convergence in $N$ (`verify_bm4_convergence.py`, `rtol=1e-3, errTol=1e-3`):**
Disabling the discontinuous tail switch (`truncationOption="NONE"`) or increasing momentum resolution to $N=9, 11$ removes the sign flip completely and reveals monotonic upward convergence of $P_{\rm out}(v_J)$ from below:

| `BM4 (100, 0.87, 1.0)` Config | Guess $L_w T_n$ | $P(v_w=0.74)$ [$\text{GeV}^4$] | $P(v_J)$ [$\text{GeV}^4$] ($P/\Delta V_{\rm eff}$) | $P_{\rm out}(v_J)$ [$\text{GeV}^4$] | `solveWall` type & $v_w$ | `trE` ($v_J$) |
|---|---:|---:|---:|---:|---|---:|
| $N=5, M=30$, `AUTO` | `2.0 / 2.72 / 3.5 / 5.0` | $-3.77\text{ to }-3.53\times 10^6$ | $-2.81\text{ to }-2.60\times 10^6$ ($-11\%$) | $+7.29\times 10^6$ | `RUNAWAY` (under-resolved) | $0.22\text{--}0.27$ |
| $N=5, M=30$, `NONE` | `2.0 / 2.72 / 3.5 / 5.0` | $-2.81\text{ to }-2.56\times 10^6$ | $-1.84\text{ to }-1.62\times 10^6$ ($-7\%$) | $+8.24\times 10^6$ | `RUNAWAY` (under-resolved) | $0.20\text{--}0.22$ |
| $N=7, M=30$, `AUTO` | `2.0 / 2.72` | $-1.95 / -1.79\times 10^6$ | $-9.55 / -7.32\times 10^5$ ($-3.0\%$) | $+9.10\times 10^6$ | `RUNAWAY` (trunc. switch ON) | $0.189$ |
| $N=7, M=30$, `AUTO` | `3.5 / 5.0` | $+4.75 / +4.33\times 10^5$ | $+1.43 / +1.39\times 10^6$ ($+5.8\%$) | $+1.15\times 10^7$ | `DEF` $0.75105 / 0.75108$ (spurious) | $0.121\text{--}0.126$ |
| $N=7, M=30$, `NONE` | `2.0 / 2.72 / 3.5 / 5.0` | $+2.43\text{ to }+4.75\times 10^5$ | $+1.23\text{ to }+1.43\times 10^6$ ($+5.6\%$) | $+1.15\text{--}1.16\times 10^7$ | `DEF` **$0.7354\text{--}0.7357 \pm 0.0193$** | $0.121\text{--}0.138$ |
| $N=9, M=30$, `AUTO` | `2.0 / 2.72 / 3.5 / 5.0` | $+8.54\text{ to }+9.64\times 10^5$ | $+1.79\text{ to }+2.60\times 10^6$ ($+7.6\%$) | $+1.19\text{--}1.28\times 10^7$ | `DEF` **$0.72930\text{--}0.72937 \pm 0.0150$** | $0.082\text{--}0.097$ |
| $N=9, M=30$, `NONE` | `2.0 / 2.72 / 3.5 / 5.0` | $+1.68\text{ to }+1.82\times 10^6$ | $+2.60\text{ to }+2.81\times 10^6$ ($+11.6\%$) | $+1.29\times 10^7$ | `DEF` **$0.7175\text{--}0.7178 \pm 0.0155$** | $0.082\text{--}0.085$ |
| $N=9, M=30$, `THIRD` | `2.0 / 2.72 / 3.5 / 5.0` | $+4.22\text{ to }+6.12\times 10^5$ | $+1.34\text{ to }+1.55\times 10^6$ ($+6.4\%$) | $+1.16\times 10^7$ | $P(v_J) > 0$ (all guesses) | $0.089\text{--}0.093$ |
| **$N=11, M=30$, `AUTO`** | `2.0 / 2.72 / 3.5 / 5.0` | $+1.93\text{ to }+2.40\times 10^6$ | $+2.85\text{ to }+3.35\times 10^6$ ($+12.8\%$) | $+1.30\text{--}1.35\times 10^7$ | `DEF` **$0.70945\text{--}0.71332 \pm 0.0124$** | $0.062\text{--}0.094$ |
| **$N=11, M=30$, `NONE`** | `2.0 / 2.72 / 3.5 / 5.0` | $+2.23\text{ to }+2.43\times 10^6$ | $+3.15\text{ to }+3.38\times 10^6$ ($+14.0\%$) | $+1.34\text{--}1.35\times 10^7$ | `DEF` **$0.70966\text{--}0.70975 \pm 0.0125$** | $0.062\text{--}0.071$ |
| $N=11, M=40$, `NONE` | `2.72 / 5.0` | $+2.35 / +2.33\times 10^6$ | $+3.32 / +3.29\times 10^6$ ($+13.7\%$) | $+1.35\times 10^7$ | Consistent with $M=30$ ($<0.9\%$) | $0.064\text{--}0.067$ |
| $N=11, M=30$, `Lon=True` | `2.72 / 5.0` (`AUTO`) | — | $+1.85 / +2.06\times 10^6$ ($+8.1\%$) | — | `DEF` **$0.7300\text{--}0.7302$** | — |
| Shipped `Debye`, $N=11, M=30$ | `2.72 / 5.0` (`AUTO`/`NONE`) | — | $+1.19\text{ to }+1.43\times 10^6$ ($+5.9\%$) | $+1.13\text{--}1.16\times 10^7$ | `DEF` **$0.73570\text{--}0.73578 \pm 0.0114$** | $0.082\text{--}0.116$ |
| Shipped `Debye`, $N=21, M=18$ | `2.72` (`AUTO` / `NONE`) | — | **$+2.44 / +2.02\times 10^6$ ($+10.1\%/+8.4\%$)** | $+1.30 / +1.24\times 10^7$ | $P(v_J) > 0$ (converged) | **$0.022 / 0.043$** |

*(Tighter root tolerance `errTol=2e-4, rtol=1e-3` at $N=9, M=30$ reproduces `0.72942–0.72947` (`AUTO`) and `0.71747–0.71754` (`NONE`) across all four guesses `2.0, 2.72, 3.5, 5.0`, matching `errTol=1e-3` to `≤0.0002`. On the detonation branch $v_w > v_J$ at $N=11, M=30$, `BM4` gives strongly negative pressure $P(0.78\dots 0.99) = -1.13\times 10^7$ to $-1.62\times 10^7\text{ GeV}^4$, i.e. $-47\%$ to $-67\%$ of $\Delta V_{\rm eff}$, confirming that $\gamma_{\rm eq} = 51.19$ applies conditionally on entering the detonation branch.)*

**Extended $N=5\text{--}15$ (asymptotic) and $N=11, 21$ (Debye) audit of `BM5 (100, 0.88, 1.0)` ($v_J = 0.79328$, $\Delta V_{\rm eff} = 2.663\times 10^7\text{ GeV}^4$):**
Extending the asymptotic QCD collision tables to $N=13$ (`calls=5000, tries=5`) and $N=15$ (`calls=3000, tries=5`; calibrated at $N=7$ against `calls=10000, tries=10` to shift $P_{\rm out}$ by only $0.38\%$ and $0.64\%$, i.e. $3.1\text{--}5.5\times 10^4\text{ GeV}^4 = 0.12\text{--}0.21\%\,\Delta V_{\rm eff}$) shows that $P(v_J)$ continues climbing monotonically toward zero through $N=15$:

| `BM5 (100, 0.88, 1.0)` Screening & Grid | `P(v_J)` (`NONE`, nom. $g=2.54$) [$\text{GeV}^4$] | `P(v_J)` (`NONE`, $g=2.0\text{--}5.0$) | $P/\Delta V_{\rm eff}$ (`NONE`, nom.) | `P_out(v_J)` (`NONE`) [$\text{GeV}^4$] | `P(v_J)` (`AUTO`, nom. $g=2.54$) | `trE` (`NONE`, nom.) |
|---|---:|---:|---:|---:|---:|---:|
| `asymptotic`, $N=5, M=30$ | $-5.93\times 10^6$ | $-5.99\text{ to }-5.87\times 10^6$ | $-22.3\%$ | $+7.3\times 10^6$ | $-6.70\times 10^6$ | — |
| `asymptotic`, $N=7, M=30$ | $-3.53\times 10^6$ | $-3.74\text{ to }-3.53\times 10^6$ | $-13.3\%$ | $+9.53\times 10^6$ | $-5.89\times 10^6$ | — |
| `asymptotic`, $N=9, M=30$ | $-1.63\times 10^6$ | $-1.68\text{ to }-1.59\times 10^6$ | $-6.1\%$ | $+1.16\times 10^7$ | $-3.12\times 10^6$ | — |
| `asymptotic`, $N=11, M=30$ | $-7.63\times 10^5$ | $-8.64\text{ to }-7.13\times 10^5$ | $-2.86\%$ | $+1.246\times 10^7$ | $-1.62\times 10^6$ | $8.4\%$ |
| `asymptotic`, $N=13, M=24 / 30 / 40$ (`5k/5`) | $-2.65 / -4.17 / -4.72\times 10^5$ | $-4.93\text{ to }-3.65\times 10^5$ ($M=30$) | $-1.00 / -1.57 / -1.77\%$ | $+1.286 / 1.284 / 1.282\times 10^7$ | $-4.17\times 10^5$ ($M=30$) | $6.6 / 6.4 / 6.1\%$ |
| **`asymptotic`, $N=15, M=24 / 30 / 40$ (`3k/5`)** | **$+0.30 / -1.13 / -1.67\times 10^5$** | **$-1.91\text{ to }-0.78\times 10^5$ ($M=30$)** | **$+0.11 / -0.42 / -0.63\%$** | **$+1.320 / 1.317 / 1.315\times 10^7$** | **$-1.13\times 10^5$**† ($M=30$) | **$5.4 / 5.2 / 5.0\%$** |
| `asymptotic` (`Lon=True`), $N=15, M=30$ | $-1.12\times 10^6$ | — | $-4.22\%$ | $+1.211\times 10^7$ | — | $5.2\%$ |
| Shipped `Debye`, $N=11, M=18 / 30$ | $-2.65 / -2.59\times 10^6$ | — | $-10.0\% / -9.7\%$ | $+1.068 / +1.064\times 10^7$ | $-3.42 / -3.34\times 10^6$ | $11.2\% / 8.8\%$ |
| Shipped `Debye`, $N=21, M=18 / 24$ | **$-1.55 / -1.42\times 10^6$** | — | **$-5.8\% / -5.4\%$** | $+1.188 / +1.177\times 10^7$ | **$-1.57 / -1.39\times 10^6$** | **$5.9\% / 6.1\%$** ($3.0\%/3.8\%$ `AUTO`) |

*†At $N=15, M=30$, `AUTO` matches `NONE` identically at nominal guess $g=2.54$ (`tail=[False, False, False]`), while $g=2.0, 3.5, 5.0$ re-trigger `AUTO` tail truncation and drop $P(v_J)$ to $-7.0\text{ to }-8.0\times 10^5\text{ GeV}^4$.*

Under **`asymptotic` screening**, separating spatial ($M=24 \to 30 \to 40$) from momentum ($N=13 \to 15$) convergence shows that the slight positive flip at $N=15, M=24$ ($+3.04\times 10^4\text{ GeV}^4$) is a coarse-spatial-grid shift in $P_{\rm eq}$, while at spatially converged $M=40$ the $N=13 \to 15$ upward step ($+3.04\times 10^5\text{ GeV}^4$, from $-4.72\times 10^5$ to $-1.67\times 10^5$) is still $1.8\times$ larger than the remaining $-1.67\times 10^5\text{ GeV}^4$ ($-0.63\%\,\Delta V_{\rm eff}$) margin and the spectral truncation error (`trE = 5.0%`, $\sim 6.5\times 10^5\text{ GeV}^4$ on $P_{\rm out}$) exceeds $|P(v_J)|$ by nearly $4\times$. Thus **runaway at `BM5` is inconclusive under asymptotic screening** (alongside WKB breakdown at $L_w T_n = 2.54$; WallGo $N=15$ tanh widths $L_h T_n = 1.76, L_s T_n = 1.32$). By contrast, enabling Liouville thermal masses (`Lon=True`, $N=15, M=30$) lowers $P_{\rm out}$ to give $-1.12\times 10^6\text{ GeV}^4$ ($-4.22\%$), and under **shipped Debye screening**, `BM5` stays solidly negative through $N=21$ at both $M=18$ and $M=24$ ($-5.2\%\text{ to }-5.9\%\,\Delta V_{\rm eff}$), demonstrating strong IR-screening and thermal-mass sensitivity of the runaway threshold. Consequently, both $\gamma_{\rm eq} = 73.11$ and the $\kappa_{\rm wall}$ collapse ($0.471 \to 1.5\times 10^{-12}$) are reported **conditionally on runaway**. *(On `BM4`, extending to $N=13, M=30$, `NONE` further confirms steady convergence: $P(v_J) = +3.66\times 10^6\text{ GeV}^4 = +15.2\%\,\Delta V_{\rm eff}$, `trE = 5.4%`, $v_w = 0.7059 \pm 0.0120$, only $-0.53\%$ below $N=11$.)*

---

## 5. Convergence Table

Measured across all five steady benchmarks (`WallGoCollision` QCD `asymptotic`, top quark only out of equilibrium, `M=30`; `BM5` $N=5\text{--}15$ is tabulated in Sec. 4.3):

| Basis `N` (`M=30`) | Collision build time [s] | `BM1_WallGo_Tn100` $v_w$ | `BM1_xSM_120_0.90` $v_w$ | `BM2_xSM_100_0.80` $v_w$ | `BM3` $v_w$ (`AUTO` / `NONE`) | `BM4` $v_w$ (`AUTO` / `NONE`) |
|---:|---:|---:|---:|---:|---:|---:|
| `N = 5` | 26.2 s* (1c) | `0.4307` | — | — | `0.6677` / `0.6538` | `RUNAWAY` / `RUNAWAY` |
| `N = 7` | 148.0 s (1c) | `0.3810` | `0.5272` | `0.4475` | `0.6319` / `0.6148` | `RUNAWAY`–`0.7511`† / `0.7355` |
| **`N = 9`** | 467.4 s (1c) | **`0.4007`** | — | — | `0.6007` / `0.6017` | **`0.7293`** / **`0.7176`** |
| **`N = 11`** | 709 s (2c) / 1144 s (1c) | **`0.3999`** (`0.3974–0.4010`; `0.3996`‡) | **`0.5140`** (`0.5140–0.5159`) | **`0.4529`** (`0.4497–0.4529`) | **`0.5883`** / **`0.5941`** | **`0.7095–0.7133`** / **`0.7097`** |
| `N = 13` (`5k/5`) | 806 s (2c) | — | — | — | — | — / **`0.7059`** ($-0.53\%$) |

*†Discontinuous `AUTO` truncation artifact at `N=7` (Sec. 4.3); `NONE` is guess-independent across $2.0\text{--}5.0$ and converges by $-1.1\%$ from $N=9 \to 11$ (`0.7176 → 0.7097`). For `BM1_WallGo_Tn100`, `BM1_xSM_120_0.90`, and `BM2_xSM_100_0.80` at `N=11`, `AUTO` and `NONE` agree to 5+ decimal places with zero tail truncation (`trE = 1.6%–2.0%` at $v_J$).*  
*‡Earlier single-thread `N=11` `AUTO` value `0.3996`; two-thread `N=11` re-check gives `0.3999 ± 0.0119` at nominal guess `3.74` (`0.3974–0.4010` across `2.0–5.0`).*  
*\*`N=5, calls=5000, tries=5` took 13.4 s (1c); `calls=10000, tries=10` took 26.2 s (1c). On 2 cores, `qcd_asym_N13` (`calls=5000, tries=5`) took 806 s and `qcd_asym_N15` (`calls=3000, tries=5`) took 810 s. Vegas MC calibration on `N=7` (`BM5`, `NONE`): `calls=10000, tries=10` (154 s, 1c) gives $P_{\rm out}(v_J)=+9.535\times 10^6\text{ GeV}^4$, `5000/5` (66.6 s) gives $+9.498\times 10^6$ ($-0.38\%$), and `3000/5` (42.8 s) gives $+9.474\times 10^6$ ($-0.64\%$). Additional cached tables built on CPU without Mathematica: `qcd_debye_N7` (132.2 s), `qcd_irsoft_N7` (188.1 s), `qcd_irhard_N7` (122.5 s), `qcd_branchina_N7` (138.2 s), `qcd_irmag_N7` (225.8 s), `qcd_asym_pmax30_N7` (144.0 s); EW `TopL+TopR+W` `N=5` tables were also built by `build_collisions.py` but are not used in the reported WallGo wall speeds.*

*(All verified `WallGo`, relativistic $\gamma_{\rm eq}$, IR-screening, `BM4`/`BM5` guess-sensitivity, and $N=5\text{--}11$ convergence numbers are consolidated in `results_summary_pc012165.json` alongside `benchmarks_cache.json` and `curved_scan.json`. Transition-radiation quadrature convergence on `BM5` at $\gamma_w=10^4$: `n_k=n_x=48 → 96 → 160 → 240` gives $P_{\rm GJS} = 3.29414883\times 10^8 \to 3.294139577\times 10^8 \to 3.29413958034255\times 10^8 \to 3.29413958034257\times 10^8$ $\text{GeV}^4$ (`rel. err = 4.3e-15` at `160→240`); spherical EOM step convergence on `BM5`: `n_steps=500 → 2000 → 8000` gives $\gamma_{\rm coll} = 73.221711219026 \to 73.221711219007 \to 73.221711219001$ (`rel. err = 7.0e-14`).)*

---

## 6. Files and Reproduction Commands

All code and small data are in this submission directory:
- `transition_radiation.py` — exact relativistic $1\to 1$ ballistic pressure, GJS `2112.07686` Eq. (97)/(98)/(134)/(144–151), Sudakov MC shower, and HKLTW `2007.10343` implementation.
- `bubble_eom.py` — spherical relativistic bubble-wall EOM solver (RK4 + A-stable implicit backward-Euler for stiff equilibration) and root finder.
- `xsm_model.py` — $Z_2$-xSM `WallGo` model wrapper with thermal-mass Liouville toggle, Daisy resummation option, and curved-path Derrick-checked $O(3)$ bounce solver.
- `wallgo_driver.py` — `WallGo` fixed-$v_w$ pressure curve extractor ($P_{\rm eq} + P_{\rm out}$ decomposition), configurable `truncation_option`/`err_tol`/`force_improve`, and Espinosa `1004.4187` $\kappa_v$.
- `build_collisions.py` — standalone `WallGoCollision` builder for QCD & EW tables with IR-screening presets (no Mathematica).
- `verify_bm4_convergence.py` — standalone reproduction script for the `BM4`/`BM5` initial-guess sensitivity, `truncationOption={AUTO, NONE, THIRD}`, $M=30/40$, $N=5, 7, 9, 11$, Liouville thermal-mass, detonation-branch, and shipped-Debye $N=11/21$ checks.
- `audit_n11_and_bm5_highN.py` — standalone reproduction script for the full six-benchmark $N=11, M=30$ audit (including `BM1_xSM_120_0.90` and `BM2_xSM_100_0.80`) and the higher-$N$ ($N=13, 15$ asymptotic and $N=11, 21$ Debye) `BM5` convergence audit.
- `README.md`, `verify_physics.py`, `run_pc012165.py`, `save_final_dataset.py`, `benchmarks_cache.json`, `curved_scan.json`, `fine_scan.json`, `results_summary_pc012165.json`.

**Minimal verification command (1 core, `<30 s`):**
```bash
OMP_NUM_THREADS=1 python3 -u verify_physics.py
```
**Collision-table build commands (`N=11, 13, 15`, top-only QCD `asymptotic`):**
```bash
OMP_NUM_THREADS=2 python3 -u build_collisions.py --mode qcd --preset asymptotic --N 11 --calls 10000 --tries 10 --seed 42 --out .tmp/collisions/qcd_asym_N11
OMP_NUM_THREADS=2 python3 -u build_collisions.py --mode qcd --preset asymptotic --N 13 --calls 5000 --tries 5 --seed 42 --out .tmp/collisions/qcd_asym_N13
OMP_NUM_THREADS=2 python3 -u build_collisions.py --mode qcd --preset asymptotic --N 15 --calls 3000 --tries 5 --seed 42 --out .tmp/collisions/qcd_asym_N15
```
**Full $N=11$ six-benchmark and higher-$N$ `BM5` audits:**
```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u audit_n11_and_bm5_highN.py --mode n11_all --coll-dir .tmp/collisions --M 30 --out n11_all_audit.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u audit_n11_and_bm5_highN.py --mode bm5_highN --Ns 11 13 15 --Ms 30 24 --coll-dir .tmp/collisions --shipped-wallgo-dir .tmp/src/WallGo/Models/SingletStandardModel_Z2 --out bm5_highN_audit.json
```
**BM4 & BM5 $N=5\text{--}11$ convergence and guess-independence audit:**
```bash
OMP_NUM_THREADS=1 python3 -u verify_bm4_convergence.py --coll-dir .tmp/collisions --Ns 5 7 9 11 --M 30
```

## 7. Opened Literature References
- **Caprini et al. (2020)**, *JCAP* 03 (2020) 024, `arXiv:1910.13125` (abstract opened).
- **Höche, Kozaczuk, Long, Turner, Wang (2020/2021)**, `arXiv:2007.10343` (HTML opened: Secs. I, IV.3, V Table 1, VI, App. A).
- **Gouttenoire, Jinno, Sala (2022)**, *JHEP* 05 (2022) 004, `arXiv:2112.07686` (HTML opened: Secs. 3.3–3.5, 4.3–4.4, 5.1, 6.1–6.2, App. A.1, B.1.1–B.1.2, B.2, F.2–F.4, H.1).
- **Laurent & Cline (2022)**, *PRD* 106, 023501, `arXiv:2204.13120` (HTML opened in triage).
- **Ai, Carosi, Garbrecht, Tamarit, Vanvlasselaer (2025)**, *JHEP* 08 (2025) 077, `arXiv:2504.13725` (HTML opened: Sec. 6).
- **WallGo Collaboration (2025/2026)**, *JHEP* 04 (2026) 041, `arXiv:2510.27691` (HTML opened: Secs. 2.1, 3.2–3.3, 5, Table 1, Table 3).
- **Branchina et al. (2026)**, `arXiv:2607.14867` (HTML opened: Secs. 1, 2.3, 4.1, Table 2).
- **Dorsch, Lewicki, Pinto (2026)**, `arXiv:2607.18207` and **Carena et al. (2026)**, `arXiv:2612.31337` (HTML opened in triage).
- **Bödeker & Moore (2017)**, `arXiv:1703.08215` (abstract opened).

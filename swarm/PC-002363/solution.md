# PC-002363: Reconverged Strictly Unitary Coupled-Channel Ablation and Scalar-Glueball Concentration Audit on Public BESIII $J/\psi \to \gamma\pi^0\pi^0, \gamma K_S^0 K_S^0$ and $\pi\pi$ Scattering Data

## Executive Summary & Exact Claim

We quantify the methodological sensitivities underlying the **JPAC** (`arXiv:2110.00027`) versus **Bonn–Gatchina** (`arXiv:2103.09680`) scalar-glueball interpretations of BESIII radiative $J/\psi$ decays—flagged in 2026 reviews (`arXiv:2609.16790`, `arXiv:2608.16784`)—via a verified data extraction, a zero-refit Golden JPAC benchmark, a **fully reconverged** 27-model 4-axis strictly unitary Chew–Mandelstam factorial ablation (multi-start TRF with canonical + independent wide global restarts, nested embeddings across all 9 model hierarchies, $K^{-1}\to\text{CDD}$ cross-model seeding, two-stage physical-cap homotopy for Axis-4 open-$4\pi$ models, Stage-2 peer cross-pollination and topological nested refinement, and deep `ftol=xtol=gtol=1e-12` polishing enforcing standard-box $S$ & $D$ plus wide-box $S$-wave 1st-sheet causality), a strictly nested physical $\mathcal{B}_{\gamma 4\pi}^{\text{full}} \le 1.0\%$ cap diagnostic, and a 12-model $\times$ 60-replica parametric bootstrap (`720/720` causal replicas covering 100% of all 12 wide-box $S$-wave causal models with $\chi^2/\text{dof} \le 1.40$) across explicit pole-width cuts ($\Gamma \le 450, 520, 600\text{ MeV}$, and cut removed within $\Gamma \le 900\text{ MeV}$).

**Core quantitative claim (explicitly scoped to public BESIII $1.0\text{–}2.5\text{ GeV}$ $\gamma\pi^0\pi^0$ [`1506.00546`] and $\gamma K_S^0 K_S^0$ [`1808.06946`] partial waves plus public $1.0\text{–}1.5\text{ GeV}$ JPAC SINN $I=0$ $S$-wave $\pi\pi$ scattering [`2608.23738`]):**

1. **Axis 1 (Barrelet branch & $S\text{–}D$ relative phase) retains a $67.31$-unit $\chi^2$ branch reversal on this dataset:** Fitting $S$-wave intensities alone ($N=202$, omitting $S\text{–}D$ phases) favors the red $\pi^0\pi^0$ branch `(r,b)` over nominal `(b,b)` by $\Delta\chi^2 = -32.27$ ($N_P=3$: $138.47$ vs. $170.74$) and $-5.37$ ($N_P=5$: $134.43$ vs. $139.79$, both wide-box causal). Adding the measured BESIII $S\text{–}D$ relative phase ($N=606$) **reverses the preference completely**: `(b,b)` beats `(r,b)` by $\Delta\chi^2 = -35.05$ ($683.25$ vs. $718.30$, $\Delta\text{BIC}=-35.05$), and 5-pole `(r,b)` (`A1_rb_full_NP5`: $696.41$) stays $+13.16$ worse in $\chi^2$ and $+64.4$ worse in BIC than 3-pole `(b,b)`.
2. **Axes 2–3 (BESIII-only, $N=606$) show strict monotonicity across all nested chains, elevate Herglotz CDD into Tier-1, lock a single $f_0(1710)$ without $f_0(1770)$ splitting, and expose strong amplitude-class and width-cut spread:**
   - Nested 3-channel $K$-matrix fits (`A1_bb_full_NP3` $\to$ `A2_NP4/NP5/NP6`) decrease monotonically ($683.25 \to 655.25 \to 649.96 \to 640.51$), with **`A2_NP4` now winning 3-ch BIC** ($1039.7$ vs. $1042.0$; single-bin spikes still drive the `NP5/NP6` drops at bins 24 and 84) while locking a single $f_0(1710)$ at $1771\text{–}1772\text{ MeV}$ ($\Gamma = 151\text{–}153\text{ MeV}$, `0.0%` doublet rate).
   - Cross-model $K^{-1}\to\text{CDD}$ seeding drops Herglotz CDD `A2_CDD_NP3/NP4` by **$-218.4$ and $-148.5$ in $\chi^2$** (from $888.47/809.39$ to **$670.05/660.91$**, $\chi^2/\text{dof}=1.227/1.219$, $\text{BIC}=1054.5/1071.0$, entering Tier-1 with zero physical subthreshold bound states) and yields **cut-invariant strong $f_0(1710)$ dominance** (`W0_raw`: $C_{\max}=0.844\text{–}0.849, N_{\text{eff}}=1.35\text{–}1.36$ point; $0.831\text{–}0.844, 1.37\text{–}1.41$ bootstrap; `W_ggam_E1`: $C_{\max}=0.974\text{–}0.975, N_{\text{eff}}=1.05$).
   - Non-unitary Bonn–Gatchina hybrids (`A2_BG_hybrid_3BW/4BW`: $645.68/595.77$) still incur $+94.3\text{ to }+105.7$ BIC penalties vs. `A2_NP4` and generate cancelling high-mass BWs (`2025[815]`/`2051[924]` and `2023[944]`/`2049[1043]`).
   - 4-channel `A3_4ch` ($+\eta\eta$) drops from $593.28$ to **$586.96$** ($\chi^2/\text{dof}=1.087$, $\text{BIC}=1009.8$, overall BESIII-only AIC/BIC winner), moving its high-mass pole to $2182.9\text{ MeV}$ ($\Gamma=581.9\text{ MeV}$), so it flips from $f_0(1710)$ dominance at $\Gamma \le 450\text{–}520\text{ MeV}$ ($C_{\max}=0.789, N_{\text{eff}}=1.54$ point; bootstrap $\le 1875\text{ MeV}$ share $87\%\to 58\%$) to $2183\text{ MeV}$ dominance at $\Gamma \le 600\text{ MeV}$/uncut ($C_{\max}=0.844, N_{\text{eff}}=1.37$ point; bootstrap $\le 1875$ share $33\%\to 5\%$).
3. **Axis 4 (Simultaneous BESIII + $\pi\pi$ $S_0$ scattering, $N=648$) reverses the $K$-matrix vs. CDD BIC ranking and overturns prior $f_0(1710)$ and $N_{\text{eff}}$ claims:**
   - Unconstrained BESIII-only fits violate `pipi_SINN_26` $S_0$ scattering by $\chi^2 = 2{,}254\text{–}111{,}919/42$ pts (published JPAC: $4{,}128\text{–}80{,}343$); wide-box-causal closed-$\rho\rho$ (`A4_rhorho_NP4_scat`) fails at $\chi^2 = 1782.86/648$.
   - Reconverged open-$4\pi(\sigma\sigma)$ ($2m_{4\pi}=0.90\text{ GeV}$) $K$-matrix fits **`A4_4pi_NP4/NP5/NP6_scat`** drop from $\chi^2 = 815.60, 795.65, 760.40$ to **$703.37, 690.49, 675.08 / 648$** ($\chi^2/\text{dof}=1.204, 1.191, 1.172$; $\chi^2_{\text{BESIII}}=668.2, 655.4, 640.4$; $\chi^2_{\text{sc}}=35.2, 35.1, 34.7/42$; **$\text{BIC}=1117.7, 1130.7, 1141.2$**), **decisively beating Herglotz CDD** (`A4_4pi_CDD_NP4_scat`: $\chi^2 = 769.17$, $\text{BIC}=1209.4$; and our earlier $735.95 / \text{BIC}=1176.2$ minimum) by $35\text{–}92$ BIC units.
   - At all three reconverged Axis-4 $K$-matrix minima, **all four scalar poles in $1.20\text{–}2.25\text{ GeV}$ have $\Gamma \le 392\text{ MeV}$** ($\sim 1392, \sim 1457, \sim 1773, \sim 2105\text{ MeV}$): (i) $f_0(1710)$ has $M = 1772.7\text{–}1774.0\text{ MeV}$, narrower width **$\Gamma = 181.9\text{–}187.0\text{ MeV}$**, and **$\mathcal{R}_{K/\pi}^{\text{phys}} = 5.58\text{–}6.11$** (withdrawing our earlier claim that scattering consistently forces $\Gamma = 218\text{–}224\text{ MeV}$ and $\mathcal{R}_{K/\pi}=3.5\text{–}3.7$); (ii) two-body concentration is **cut-invariant** across $\Gamma \le 450, 520, 600\text{ MeV}$ and uncut at **$K=4$, $N_{\text{eff}} = 3.93\text{–}3.96$ point** ($3.31\text{–}3.72$ bootstrap; $C_{\max}=0.274\text{–}0.278$ point, **$N_{\text{eff}}/K = 0.98\text{–}0.99$**, nearly saturating the algebraic $K=4$ ceiling; withdrawing $N_{\text{eff}} \le 2.70$); and (iii) **strict strong chiral suppression** (`ModelB_ChStr_strict`, $\mathcal{R}_{K/\pi}=10$) is **led by the $\sim 2105\text{ MeV}$ pole** ($\mathcal{R}_{K/\pi} = 6.94\text{–}8.19$, share $0.683\text{–}0.742$ point, $0.686\text{–}0.737$ bootstrap; $f_0(1710)$ leads in only $2\text{–}8\%$ of replicas; withdrawing universal $f_0(1710)$ dominance under strict chiral suppression).
4. **Consistent Unseen-$\gamma 4\pi$ Audit, Physical $\le 1.0\%$ Cap, and Algebraic $N_{\text{eff}} \le K$ Ceiling:**
   - Unconstrained `A4_4pi_NP4/NP5/NP6_scat` carry large unseen scalar $\gamma 4\pi$ integrated yields ($\mathcal{B}_{\gamma 4\pi}^{\text{full}} = 4.18\%, 4.90\%, 4.09\%$, and `A4_4pi_CDD_NP4_scat` carries a massive unseen yield; vs. experimental inclusive $\mathcal{B}(J/\psi \to \gamma 4\pi) \sim 0.6\text{–}1.0\%$). Rather than selectively excluding them, we audit **all 18 full-data `(b,b)` models** consistently against both unconstrained wide-box-causal tiers (10 Tier-1 models at $\chi^2/\text{dof} \le 1.30$; 2 additional Tier-2 models at $\le 1.40$) AND uniform unseen-yield caps ($\mathcal{B}_{\text{unseen}}^{\text{full}} \le 2.0\%$ and $\le 1.0\%$, which all 8 BESIII-only Tier-1/Tier-2 models pass at $0.89\text{–}7.07\times 10^{-3}$ while all 4 unconstrained Axis-4 models fail).
   - Imposing a strictly nested physical cap $\mathcal{B}_{\gamma 4\pi}^{\text{full}} \le 1.0\%$ on Axis-4 (`check_4pi_cap_diagnostic.py`) STILL produces **Tier-1 strictly monotonic wide-box-causal fits** (`A4_4pi_NP4/NP5/NP6_scat` cap: $\chi^2 = 752.72, 733.68, 725.96 / 648$, $\chi^2/\text{dof} = 1.289, 1.265, 1.260$, $\text{BIC} = 1167.1, 1173.9, 1192.1$, $\mathcal{B}_{\gamma 4\pi}^{\text{full}} = 1.01\%$) with **cut-invariant $K=4$ and two-body $N_{\text{eff}} = 3.79, 3.73, 3.72$** ($C_{\max} = 0.318\text{–}0.329$, **$N_{\text{eff}}/K = 0.93\text{–}0.95$**, `W_ggam_E1` $N_{\text{eff}} = 3.54\text{–}3.58$).
   - **Algebraic ceiling vs. Bonn–Gatchina:** Because $N_{\text{eff}} = 1/\sum_{i=1}^K f_i^2 \le K$ identically, models with $K \approx 3\text{–}4$ poles in $1.20\text{–}2.25\text{ GeV}$ **cannot exceed $N_{\text{eff}} \approx 4$**, so falling below Bonn–Gatchina Table 3's $N_{\text{eff}} = 4.51\text{–}5.50$ ($K=7$, $N_{\text{eff}}/K = 0.64\text{–}0.79$) does **not** count against its seven-state picture (and our reconverged Axis-4 $K$-matrix fits achieve $N_{\text{eff}}/K = 0.93\text{–}0.99$, more uniform per pole than Bonn–Gatchina).
   - **Bottom line:** Public BESIII $\gamma\pi^0\pi^0$, $\gamma K_S^0 K_S^0$, and $1.0\text{–}1.5\text{ GeV}$ $\pi\pi$ $S_0$ data alone **do not distinguish** single-resonance $f_0(1710)$ concentration (`A2_CDD_NP3/NP4`, `A3_3ch_sL0`, `A3_4ch` at $\Gamma\le 520$: $N_{\text{eff}} \approx 1.3\text{–}1.7$), two-state $f_0(1710)+f_0(2020)$ sharing (`A1_bb_full_NP3`, `A2_NP4–6` at $\Gamma\le 520$: $N_{\text{eff}} \approx 1.8\text{–}2.0$), or near-uniform four-pole spread (`A4_4pi_NP4/NP5/NP6_scat` both uncapped and $1.0\%$-capped: $N_{\text{eff}} \approx 3.7\text{–}4.0$).

---

## Exact Reproduction Command & Deliverables

All runtime scripts invoked by `reproduce_all.py` read exclusively from `data/` and run on $\le 2$ CPU cores:
- **Fast from-scratch verification audit** (~20s: runs Golden JPAC benchmark + quadrature convergence, re-evaluates all 27 saved ablation and 4 saved $\gamma 4\pi$-cap `theta` vectors from scratch verifying $\max|\Delta\chi^2| < 10^{-9}$, verifies all 9 nested chains strictly monotonic, and recomputes all summary audits):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 code/reproduce_all.py --verify-fast
  ```
- **Complete from-scratch reproduction** (Golden JPAC + reconverged 27-model Stage-1/Stage-2 ablation + 12$\times$60 bootstrap + strictly nested $\le 1.0\%$ cap diagnostic + summary audits):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 code/reproduce_all.py
  ```

---

## 1. Verified Data Extraction, Analytic Formalism, and Golden JPAC Benchmark

Data provenance, cross-PDF verification (`<0.194%` max deviation between `2110.00027` and `1808.06946` PDFs), exact closed-form Chew–Mandelstam dispersive loop `cm_loop_scalar` ($7.70\times 10^{-7}$ max / $3.29\times 10^{-8}$ median error vs. $N_{\text{GL}}=256$; $\sim 5\times 10^{-16}$ vs. adaptive `quad`), Herglotz CDD causality (zero physical bound states in $[0, 4m_\pi^2)$ across all three reconverged CDD models, with spacelike zeros at $s = -1.783, -1.848, -1.714\text{ GeV}^2$), and the zero-refit Golden JPAC benchmark (documenting two printed typos in `2110.00027` Eqs. (5a) and (3c), unconstrained $\pi\pi$ $S_0$ $\chi^2 = 4{,}128\text{–}80{,}343/42$, and `inputstartcm5newc3`'s broad $\Gamma=763.8\text{ MeV}$ pole at $2030.8\text{ MeV}$) remain identical and verified in `data/golden_benchmark_results.json` and `data/extraction_verification.json`. Note on causality boxes: standard-box 1st-sheet causality ($\text{Re}\,w \in [1.0, 2.5]\text{ GeV},\; \text{Im}\,w \in [0.01, 0.50]\text{ GeV}$) is enforced on **both** $S$- and $D$-waves, while extended wide-box causality ($\text{Re}\,w \in [0.3, 3.2]\text{ GeV},\; \text{Im}\,w \in [0.005, 1.50]\text{ GeV}$) is enforced on the **$S$-wave** (matching JPAC-anchored $D$-wave parameterizations, which carry a far $D$-wave pole outside the standard box).

---

## 2. Reconverged 4-Axis Strictly Unitary Factorial Ablation (27 Models)

All 27 models were reconverged from scratch in [run_ablation.py](file://code/run_ablation.py) using Stage-1 canonical + independent wide global multi-starts, strict nested embeddings, $K^{-1}\to\text{CDD}$ cross-model seeding, post-fit physical-cap homotopy (`BR_4pi <= 1000`) for Axis-4 open-$4\pi$ models, Stage-2 peer cross-pollination and topological nested propagation, and deep `1e-12` polishing. All **9 nested hierarchies** are verified strictly monotonic (`summary_benchmarks.json`). Broad poles ($\Gamma > 520\text{ MeV}$) are marked with `†`.

### 2.1 Axis 1 — Barrelet Ambiguity Branch & $S\text{–}D$ Relative Phase

| Model | Branch | Data ($N$) | $k$ | $\chi^2$ | $\chi^2/\text{dof}$ | AIC | BIC | Wide-$S$ Causal | All Extracted $S$-wave Poles $M(\Gamma)[\mathcal{B}_{2\text{body}}]$ (`†`: $\Gamma>520$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `A1_bb_Sonly_NP3` | `(b,b)` | $S$-only (202) | 28 | $170.74$ | $0.981$ | $226.7$ | $319.4$ | Yes | $1436(120)[37],\, 1763(190)[231],\, 1925(60)[0.3],\, 2082(416)[129],\, 2417(202)[14]$ |
| `A1_rb_Sonly_NP3` | `(r,b)` | $S$-only (202) | 28 | **$138.47$** | **$0.796$** | **$194.5$** | **$287.1$** | Yes | $1440(161)[62],\, 1755(179)[181],\, 1848(531)^\dagger[196],\, 1989(309)[63],\, 2415(262)[30]$ |
| `A1_bb_Sonly_NP5` | `(b,b)` | $S$-only (202) | 36 | $139.79$ | $0.842$ | $211.8$ | $330.9$ | Yes | $1445(116)[42],\, 1605(145)[5],\, 1752(179)[203],\, 1992(224)[7],\, 2363(486)[538]$ |
| `A1_rb_Sonly_NP5` | `(r,b)` | $S$-only (202) | 36 | **$134.43$** | **$0.810$** | **$206.4$** | **$325.5$** | Yes | $1435(156)[60],\, 1757(187)[243],\, 1776(397)[85],\, 1974(417)[223],\, 2392(238)[22]$ |
| `A1_bb_full_NP3` | `(b,b)` | Full+$S\text{–}D$ (606) | 56 | **$683.25$** | **$1.242$** | **$795.2$** | **$1042.0$** | Yes | $1464(86)[8],\, 1772(150)[136],\, 1796(734)^\dagger[105],\, 2021(383)[306],\, 2453(266)[18]$ |
| `A1_rb_full_NP3` | `(r,b)` | Full+$S\text{–}D$ (606) | 56 | $718.30$ | $1.306$ | $830.3$ | $1077.1$ | Yes | $1453(169)[59],\, 1654(368)[6],\, 1779(158)[158],\, 2054(323)[106],\, 2440(195)[2]$ |
| `A1_rb_full_NP5` | `(r,b)` | Full+$S\text{–}D$ (606) | 64 | $696.41$ | $1.285$ | $824.4$ | $1106.4$ | Yes | $1455(160)[53],\, 1667(418)[11],\, 1779(165)[160],\, 2038(317)[109],\, 2455(220)[2]$ |

Restoring the $S\text{–}D$ phase reverses the `(r,b)` vs. `(b,b)` preference by **$67.31$ $\chi^2$ units** ($N_P=3$: $-32.27 \to +35.05$).

### 2.2 Axis 2 — Bare-Pole Multiplicity & Unitarity (`(b,b)`, $N=606$, 3-ch, $s_L=0.6$)

| Model | Type | $N_P$ | $k$ | $\chi^2$ | $\chi^2/\text{dof}$ | AIC | BIC | Wide-$S$ Causal | Unseen $\mathcal{B}_{\rho\rho}$ [$10^{-5}$] | All Extracted $S$-wave Poles $M(\Gamma)[\mathcal{B}_{2\text{body}}]$ (`†`: $\Gamma>520$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `A1_bb_full_NP3` | Unitary $K$-mat | 3 | 56 | $683.25$ | $1.242$ | $795.2$ | $1042.0$ | Yes | $89.9$ | $1464(86)[8],\, 1772(150)[136],\, 1796(734)^\dagger[105],\, 2021(383)[306],\, 2453(266)[18]$ |
| **`A2_NP4`** | Unitary $K$-mat | 4 | 60 | **$655.25$** | **$1.200$** | **$775.2$** | **$1039.7$** | Yes | $91.4$ | $1463(87)[8],\, 1771(153)[139],\, 1798(776)^\dagger[102],\, 2020(368)[262],\, 2453(274)[20]$ |
| `A2_NP5` | Unitary $K$-mat | 5 | 64 | $649.96$ | $1.199$ | $778.0$ | $1060.0$ | Yes | $90.7$ | $1462(88)[9],\, 1771(153)[139],\, 1797(775)^\dagger[94],\, 2021(368)[260],\, 2452(276)[21]$ |
| `A2_NP6` | Unitary $K$-mat | 6 | 68 | $640.51$ | $1.191$ | $776.5$ | $1076.2$ | Yes | $89.1$ | $1462(88)[9],\, 1771(152)[139],\, 1802(783)^\dagger[114],\, 2018(371)[270],\, 2452(287)[22]$ |
| **`A2_CDD_NP3`** | Herglotz CDD | 3 | 60 | **$670.05$** | **$1.227$** | $790.0$ | $1054.5$ | Yes | $224.5$ | $1452(119)[15],\, \mathbf{1780(163)[93]},\, 1976(125)[2],\, 2295(247)[18]$ |
| **`A2_CDD_NP4`** | Herglotz CDD | 4 | 64 | **$660.91$** | **$1.219$** | $788.9$ | $1071.0$ | Yes | $224.0$ | $1452(120)[16],\, \mathbf{1782(167)[96]},\, 1976(121)[2],\, 2301(248)[19]$ |
| `A2_BG_hybrid_3BW` | Unitary+3 BW | 4+3BW | 78 | $645.68$ | $1.223$ | $801.7$ | $1145.4$ | N/A | N/A | $1437(132)[21],\, 1579(45)[0.3],\, 1744(127)[10],\, 1767(162)[244],\, \mathbf{2025[815]},\, \mathbf{2051[924]},\, 2510[31]$ |
| `A2_BG_hybrid_4BW` | Unitary+4 BW | 4+4BW | 84 | $595.77$ | $1.141$ | $763.8$ | $1134.0$ | N/A | N/A | $1442(132)[26],\, 1583(60)[0.4],\, 1735(160)[6],\, 1772(162)[199],\, \mathbf{2023[944]},\, \mathbf{2049[1043]},\, 2330[3],\, 2471[33]$ |

### 2.3 Axis 3 — Channel Set, $s_L$, and Background Order (`(b,b)`, $N=606$, $N_P=3$)

| Model | Channels | $s_L$ | $n_{\text{bg}}$ | $k$ | $\chi^2$ | $\chi^2/\text{dof}$ | AIC | BIC | Wide-$S$ Causal | Unseen $\max\mathcal{B}$ [$10^{-5}$] | Unconstrained $\pi\pi$ $S_0$ $\chi^2/42$ | All Extracted $S$-wave Poles $M(\Gamma)[\mathcal{B}_{2\text{body}}]$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `A3_2ch` | $\pi\pi, K\bar K$ | 0.6 | 1 | 46 | $1572.14$ | $2.807$ | $1664.1$ | $1866.9$ | Yes | $0.0$ | $46{,}107$ | $1695(445)[211],\, 1789(115)[113],\, 1980(25)[2]$ |
| `A3_3ch_sL0` | $\pi\pi, K\bar K, \rho\rho$ | 0.0 | 1 | 56 | $762.22$ | $1.386$ | $874.2$ | $1121.0$ | Yes | $129.3$ | $63{,}357$ | $1473(106)[17],\, 1772(154)[114],\, 1954(118)[8],\, 2283(313)[82]$ |
| `A1_bb_full_NP3` | $\pi\pi, K\bar K, \rho\rho$ | 0.6 | 1 | 56 | $683.25$ | $1.242$ | $795.2$ | $1042.0$ | Yes | $89.9$ | $8{,}293$ | $1464(86)[8],\, 1772(150)[136],\, 1796(734)^\dagger[105],\, 2021(383)[306],\, 2453(266)[18]$ |
| **`A3_4ch`** | $\pi\pi, K\bar K, \eta\eta, \rho\rho$ | 0.6 | 1 | 66 | **$586.96$** | **$1.087$** | **$719.0$** | **$1009.8$** | Yes | $707.4$ ($\eta\eta$) | $46{,}551$ | $1456(108)[11],\, 1766(160)[129],\, 1942(211)[23],\, \mathbf{2183(582)^\dagger[881]},\, 2442(406)[192]$ |
| `A3_bg0` | $\pi\pi, K\bar K, \rho\rho$ | 0.6 | 0 | 48 | $1100.27$ | $1.972$ | $1196.3$ | $1407.8$ | Yes | $101.8$ | $111{,}919$ | $1466(75)[19],\, 1788(169)[99],\, 2154(266)[27]$ |
| `A3_bg2` | $\pi\pi, K\bar K, \rho\rho$ | 0.6 | 2 | 64 | $633.84$ | $1.169$ | $761.8$ | $1043.9$ | No (3) | $122.6$ | $7{,}623$ | $1354(677)^\dagger[173],\, 1476(104)[13],\, 1724(539)^\dagger[46],\, 1766(151)[121],\, 2020(393)[201],\, 2362(197)[5]$ |

### 2.4 Axis 4 — Simultaneous BESIII + Public $\pi\pi$ $S_0$ Scattering (`pipi_SINN_26`, $N=648$)

| Model | 3rd Channel | Type ($N_P$) | $k$ | $\chi^2_{\text{tot}}/648$ ($\chi^2/\text{dof}$) | $\chi^2_{\text{BESIII}}$ | $\chi^2_{\text{sc}}/42$ | AIC | BIC | Wide-$S$ Causal | Unseen $\mathcal{B}_{\gamma 4\pi}^{\text{full}}$ [$10^{-5}$] | All Extracted $S$-wave Poles $M(\Gamma)[\mathcal{R}_{K/\pi},\, \mathcal{B}_{2\text{body}}]$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `A4_rhorho_NP4_scat` | $\rho\rho$ ($1.524$) | $K$-mat (4) | 64 | $1782.86$ ($3.053$) | $1469.0$ | $313.9$ | $1910.9$ | $2197.2$ | Yes | $11{,}924$ | $1570(462)[0.14, 4409],\, 1718(755)^\dagger[0.45, 17094],\, 2356(107)[0.35, 4]$ |
| **`A4_4pi_NP4_scat`** | $4\pi[\sigma\sigma]$ ($0.90$) | $K$-mat (4) | 64 | **$703.37$ ($1.204$)** | $668.2$ | **$35.2$** | $831.4$ | **$1117.7$** | **Yes** | **$4{,}178.7$** | $1392(380)[0.09, 175],\, 1455(233)[0.20, 162],\, \mathbf{1774(182)[6.11, 166]},\, \mathbf{2105(330)[8.19, 133]}$ |
| **`A4_4pi_NP5_scat`** | $4\pi[\sigma\sigma]$ ($0.90$) | $K$-mat (5) | 68 | **$690.49$ ($1.191$)** | $655.4$ | **$35.1$** | $826.5$ | **$1130.7$** | **Yes** | **$4{,}899.9$** | $1391(392)[0.08, 184],\, 1458(240)[0.20, 181],\, \mathbf{1773(187)[5.58, 177]},\, \mathbf{2104(328)[6.94, 129]}$ |
| **`A4_4pi_NP6_scat`** | $4\pi[\sigma\sigma]$ ($0.90$) | $K$-mat (6) | 72 | **$675.08$ ($1.172$)** | $640.4$ | **$34.7$** | **$819.1$** | **$1141.2$** | **Yes** | **$4{,}085.4$** | $1393(389)[0.07, 193],\, 1457(240)[0.19, 184],\, \mathbf{1773(182)[5.76, 169]},\, \mathbf{2107(341)[8.01, 149]}$ |
| `A4_4pi_CDD_NP4_scat` | $4\pi[\sigma\sigma]$ ($0.90$) | Herglotz CDD (4) | 68 | $769.17$ ($1.326$) | $718.3$ | $50.9$ | $905.2$ | $1209.4$ | Yes | $346{,}777$* | $1392(314)[0.19, 653],\, 1450(281)[0.17, 659],\, 1776(178)[8.69, 253],\, 2143(227)[0.69, 22]$ |

*\*Note: Even comparing against our earlier `A4_4pi_CDD_NP4_scat` minimum ($\chi^2 = 735.95$, $\text{BIC} = 1176.2$, $\mathcal{B}_{\gamma 4\pi}^{\text{full}} = 1{,}676.5\times 10^{-5}$), all three reconverged $K$-matrix fits (`A4_4pi_NP4/NP5/NP6_scat`, $\text{BIC} = 1117.7\text{–}1141.2$) beat Herglotz CDD by $35\text{–}58$ BIC units (and by $68\text{–}92$ BIC units vs. the reconverged CDD point $1209.4$).*

---

## 3. Model-Selection Tiers, Width-Cut Sweep, Physical $\gamma 4\pi$ Cap, and Algebraic $N_{\text{eff}} \le K$ Audit

### 3.1 Explicit Model-Selection Criterion Across All 18 Full-Data `(b,b)` Models

In `summary_benchmarks.json["model_selection_criterion_audit"]`, all 18 full-data `(b,b)` models are audited uniformly against strict unitarity, standard-box ($S$ & $D$) and wide-box ($S$) 1st-sheet causality, fit quality ($\chi^2/\text{dof} \le 1.30$ Tier-1; $\le 1.40$ Tier-2), and consistent physical unseen-channel yield caps ($\mathcal{B}_{\text{unseen}}^{\text{full}} \le 2.0\%$ and $\le 1.0\%$):
- **Unconstrained Tier-1 ($\chi^2/\text{dof} \le 1.30$, wide-$S$ causal): 10 models** — `A1_bb_full_NP3` ($1.242$), `A2_NP4` ($1.200$), `A2_NP5` ($1.199$), `A2_NP6` ($1.191$), `A2_CDD_NP3` ($1.227$), `A2_CDD_NP4` ($1.219$), `A3_4ch` ($1.087$), `A4_4pi_NP4_scat` ($1.204$), `A4_4pi_NP5_scat` ($1.191$), `A4_4pi_NP6_scat` ($1.172$).
- **Unconstrained Tier-2 ($\chi^2/\text{dof} \le 1.40$, wide-$S$ causal): +2 models** — `A3_3ch_sL0` ($1.386$) and `A4_4pi_CDD_NP4_scat` ($1.326$). (6 excluded: non-unitary `A2_BG_hybrid_3BW/4BW`, wide-box noncausal `A3_bg2`, poor-fit `A3_bg0`, `A3_2ch`, `A4_rhorho_NP4_scat`.)
- **Consistent physical unseen-yield filter ($\mathcal{B}_{\text{unseen}}^{\text{full}} \le 2.0\%$ or $\le 1.0\%$):** Passes all 8 BESIII-only Tier-1/Tier-2 models ($\mathcal{B}_{\text{unseen}} = 0.089\text{–}0.707\%$, with `A3_4ch` $\gamma\eta\eta = 0.707\%$), while failing all 4 unconstrained Axis-4 models (`4.09–4.90%` in $K$-matrix; unconstrained in CDD). **Crucially**, as shown in Section 3.3, explicitly capping $\mathcal{B}_{\gamma 4\pi}^{\text{full}} \le 1.0\%$ during optimization yields **Tier-1 strictly monotonic joint fits** (`A4_4pi_NP4/NP5/NP6_scat` cap: $\chi^2/\text{dof}=1.289\text{–}1.260$) that preserve the near-uniform 4-pole spread!

### 3.2 Width-Cut Sweep & 12-Model $\times$ 60-Replica Parametric Bootstrap (`720/720` Causal Replicas)

**Table 3.2 — Concentration Metrics ($C_{\max}$, $N_{\text{eff}}$, $N_{\text{eff}}/K$, and Dominant Pole) Across All 12 Tier-1/Tier-2 Models and Width Cuts ($\Gamma \le 450, 520, 600\text{ MeV}$, and Uncut $\Gamma \le 900\text{ MeV}$; Point Estimates + $N=60$ Causal Bootstrap Means):**

| Model (Tier) | Cut [MeV] | $K$ | Point `W0_raw` $C_{\max}/N_{\text{eff}}$ ($N_{\text{eff}}/K$) [dom] | Boot `W0_raw` $C_{\max}/N_{\text{eff}}$ (`%≤1875`) | Point / Boot `W_ggam_E1` $C_{\max}/N_{\text{eff}}$ | Point / Boot `ModelB_ChStr_strict` $C_{\max}$ [dom / `%≤1875`] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`A1_bb_full_NP3`** (T1) | 450–600 | 3 | $0.680 / 1.80$ ($0.60$) [2021] | $0.647 / 1.86$ (5%) | $0.593/1.95$ \| $0.599/1.92$ | $0.954$ [1772] \| $0.952$ (100%) |
| (broad $1796(734)$) | none | 4 | $0.551 / 2.50$ ($0.63$) [2021] | $0.556 / 2.35$ (8%) | $0.509/2.52$ \| $0.543/2.34$ | $0.954$ [1772] \| $0.943$ (100%) |
| **`A2_NP4`** (T1) | 450–600 | 3 | $0.640 / 1.90$ ($0.63$) [2020] | $0.647 / 1.88$ (0%) | $0.557/2.00$ \| $0.563/1.98$ | $0.962$ [1771] \| $0.959$ (100%) |
| (broad $1798(776)$) | none | 4 | $0.512 / 2.66$ ($0.66$) [2020] | $0.505 / 2.63$ (2%) | $0.470/2.63$ \| $0.467/2.63$ | $0.962$ [1771] \| $0.959$ (100%) |
| **`A2_NP5`** (T1) | 450–600 | 3 | $0.638 / 1.91$ ($0.64$) [2021] | $0.633 / 1.92$ (2%) | $0.558/2.00$ \| $0.556/2.00$ | $0.962$ [1771] \| $0.963$ (100%) |
| (broad $1797(775)$) | none | 4 | $0.519 / 2.62$ ($0.66$) [2021] | $0.511 / 2.63$ (2%) | $0.477/2.59$ \| $0.473/2.59$ | $0.962$ [1771] \| $0.963$ (100%) |
| **`A2_NP6`** (T1) | 450–600 | 3 | $0.647 / 1.89$ ($0.63$) [2018] | $0.644 / 1.89$ (0%) | $0.564/1.99$ \| $0.558/1.99$ | $0.966$ [1771] \| $0.967$ (100%) |
| (broad $1802(783)$) | none | 4 | $0.508 / 2.68$ ($0.67$) [2018] | $0.491 / 2.72$ (0%) | $0.468/2.67$ \| $0.452/2.73$ | $0.965$ [1771] \| $0.967$ (100%) |
| **`A2_CDD_NP3`** (T1) | all cuts | 3 | **$0.844 / 1.36$ ($0.45$) [1780]** | $0.831 / 1.41$ (100%) | $0.974/1.05$ \| $0.950/1.11$ | $1.000$ [1780] \| $1.000$ (97%) |
| **`A2_CDD_NP4`** (T1) | all cuts | 3 | **$0.849 / 1.35$ ($0.45$) [1782]** | $0.844 / 1.37$ (100%) | $0.975/1.05$ \| $0.974/1.05$ | $1.000$ [1782] \| $1.000$ (100%) |
| **`A3_4ch`** (T1) | 450 / 520 | 3 | **$0.789 / 1.54$ ($0.51$) [1766]** | $0.777/1.58$ (87%) / $0.753/1.65$ (58%) | $0.825/1.42$ \| $0.778/1.56$ / $0.689/1.81$ | $0.999$ [1766] \| $0.976$ / $0.933$ (100%) |
| ($2183$ at $\Gamma=581.9$) | 600 / none | 4 | **$0.844 / 1.37$ ($0.34$) [2183]** | $0.762/1.62$ (33%) / $0.780/1.57$ (5%) | $0.681/1.87$ \| $0.645/1.95$ / $0.619/2.03$ | $0.852$ [1766] \| $0.891$ / $0.841$ (100%) |
| **`A4_4pi_NP4_scat`** (T1) | **all cuts** | **4** | **$0.275 / 3.96$ ($0.99$) [1392]** | **$0.364 / 3.31$ (88%)** | **$0.315/3.83$ \| $0.413/3.14$** | **$0.700$ [2105] \| $0.686$ (8%)** |
| **`A4_4pi_NP5_scat`** (T1) | **all cuts** | **4** | **$0.274 / 3.93$ ($0.98$) [1391]** | **$0.343 / 3.44$ (93%)** | **$0.318/3.81$ \| $0.400/3.25$** | **$0.683$ [2104] \| $0.701$ (8%)** |
| **`A4_4pi_NP6_scat`** (T1) | **all cuts** | **4** | **$0.278 / 3.96$ ($0.99$) [1393]** | **$0.307 / 3.72$ (95%)** | **$0.326/3.75$ \| $0.360/3.49$** | **$0.742$ [2107] \| $0.737$ (2%)** |
| `A3_3ch_sL0` (T2) | all cuts | 3 | $0.821 / 1.44$ ($0.48$) [1771] | $0.798 / 1.51$ (98%) | $0.929/1.16$ \| $0.896/1.23$ | $0.996$ [1771] \| $0.987$ (100%) |
| `A4_4pi_CDD_NP4_scat` (T2) | all cuts | 4 | $0.415 / 2.72$ ($0.68$) [1450] | $0.427 / 2.78$ (100%) | $0.530/2.66$ \| $0.520/2.68$ | $1.000$ [1776] \| $1.000$ (100%) |
| *Bonn–Gatchina Table 3* | *published* | *7* | *$0.290 / 4.91$ ($0.70$) [$f_0(2020)$]* | — | *E1: $0.324/4.51$ ($0.64$); all: $0.276/5.50$ ($0.79$)* | — |

### 3.3 Reconverged Strictly Nested Physical $\mathcal{B}_{\gamma 4\pi}^{\text{full}} \le 1.0\%$ Cap Diagnostic

Re-running [check_4pi_cap_diagnostic.py](file://code/check_4pi_cap_diagnostic.py) with strict nesting (`NP4_cap -> NP5_cap -> NP6_cap`) starting from the reconverged unconstrained Axis-4 models yields:

| Axis-4 Model ($\mathcal{B}_{\gamma 4\pi} \le 1.0\%$ cap) | $\chi^2_{\text{data}}/648$ ($\chi^2/\text{dof}$) | $\chi^2_{\text{BESIII}}$ / $\chi^2_{\text{sc}}$ | $\text{BIC}_{\text{data}}$ | $\mathcal{B}_{\gamma 4\pi}^{\text{full}}$ [$10^{-5}$] | Cut-Invariant $K$ | `W0_raw` $C_{\max}/N_{\text{eff}}$ ($N_{\text{eff}}/K$) [dom] | `W_ggam_E1` $C_{\max}/N_{\text{eff}}$ [dom] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`A4_4pi_NP4_scat` (cap)** | **$752.72$ ($1.289$)** | $696.9$ / $55.8$ | **$1167.1$** | $1{,}011.8$ | 4 | **$0.318 / 3.79$ ($0.95$) [1785]** | $0.339 / 3.58$ [2085] |
| **`A4_4pi_NP5_scat` (cap)** | **$733.68$ ($1.265$)** | $680.4$ / $53.3$ | **$1173.9$** | $1{,}011.1$ | 4 | **$0.327 / 3.73$ ($0.93$) [1785]** | $0.359 / 3.54$ [2085] |
| **`A4_4pi_NP6_scat` (cap)** | **$725.96$ ($1.260$)** | $672.4$ / $53.6$ | **$1192.1$** | $1{,}011.1$ | 4 | **$0.329 / 3.72$ ($0.93$) [1785]** | $0.356 / 3.56$ [2084] |
| `A4_4pi_CDD_NP4_scat` (cap) | $1053.88$ ($1.817$) | $974.9$ / $79.0$ | $1494.1$ | $1{,}003.9$ | 4 | $0.635 / 1.97$ ($0.49$) [1768] | $0.384 / 3.01$ [2138] |

Even at physical $\mathcal{B}_{\gamma 4\pi}^{\text{full}} \approx 1.0\%$, the strictly nested capped $K$-matrix fits remain Tier-1 ($\chi^2/\text{dof} \le 1.289$) and preserve cut-invariant near-uniform 4-pole spread ($N_{\text{eff}} = 3.72\text{–}3.79$, $N_{\text{eff}}/K = 0.93\text{–}0.95$).

---

## 4. Verification, Convergence Audits, and Deep-Pole Scans

- **Dispersion quadrature**: exact `cm_loop_scalar` matches GL-256 to $7.70\times 10^{-7}$ max / $3.29\times 10^{-8}$ median.
- **Strict nested monotonicity**: all 9 nested chains (`A1_bb_Sonly`, `A1_rb_Sonly`, `A1_rb_full`, `A2_Kmatrix`, `A2_CDD`, `A2_BG_hybrid`, `A3_channels`, `A3_bg`, `A4_4pi`) pass strictly (`summary_benchmarks.json`).
- **Multi-start & bounded-marker stability**: `A1_bb_full_NP3` (`683.25`) and `Conv_NP3_64starts` (`683.25`) converge identically to $0.00$ in $\chi^2$ and $0.0\text{ MeV}$ on all poles; `S_bounded_0p5` (`728.37`) and `S_bounded_1p5` (`673.61`) keep $f_0(1710)$ within $0.4\text{ MeV}$ ($1771.8 / 1772.2\text{ MeV}$, $\mathcal{R}_{K/\pi} = 9.73 / 9.86$).
- **Deep-pole scan ($\Gamma \in (900, 2000]\text{ MeV}$)**: zero extra poles in all 9 BESIII-only and CDD Tier-1/2 models; in reconverged `A4_4pi_NP4/NP5/NP6_scat`, a single ultra-broad background pole sits near $1582\text{–}1587\text{ MeV}$ at $\Gamma = 1787\text{–}1902\text{ MeV}$ (well outside the $\Gamma \le 900\text{ MeV}$ search box).

---

## 5. Literature Context (Up to Dec 2026) and Scope Limitations

1. **Non-public data required**: Crystal Barrel $\bar p p$, BESIII $J/\psi \to \gamma\eta\eta$, $\gamma\omega\phi$, and $\gamma 4\pi$ partial-wave lineshapes are not publicly tabulated and are needed both to constrain additional states in Bonn–Gatchina's 7-state spectrum (such as $f_0(1770)$) and to pin down radiative $4\pi$ couplings.
2. **Algebraic $N_{\text{eff}} \le K$ limit**: Because $N_{\text{eff}} \le K$, models with $K \approx 3\text{–}4$ poles in $1.20\text{–}2.25\text{ GeV}$ cannot exceed $N_{\text{eff}} \approx 4$, so $N_{\text{eff}} < 4.51$ is not evidence against Bonn–Gatchina's $K=7$ fragmentation picture.
3. **Formalism & systematic limits**: Effective two-body $4\pi(\sigma\sigma)$ threshold at $0.90\text{ GeV}$ rather than full four-body phase space; vector-PDF extraction for $K_S^0 K_S^0$ ($<0.194\%$ cross-check); standard-box $D$-wave causality alongside wide-box $S$-wave causality; and model dependence in mapping radiative residues onto bare glueball content.

### Opened Primary References
1. M. Ablikim et al. (BESIII), `arXiv:1506.00546v2`, Phys. Rev. D 92, 052003 (2015).
2. M. Ablikim et al. (BESIII), `arXiv:1808.06946v1`, Phys. Rev. D 98, 072003 (2018).
3. A. V. Sarantsev, I. Denisenko, U. Thoma, and E. Klempt, `arXiv:2103.09680v2`, Phys. Lett. B 816, 136227 (2021).
4. A. Rodas et al. (JPAC), `arXiv:2110.00027`, Eur. Phys. J. C 82, 80 (2022).
5. J. Dudek, `arXiv:2608.16784` (Aug 2026).
6. W. A. Smith et al. (JPAC), `arXiv:2608.23738v1` (Aug 2026).
7. C. Chevalier and V. Mathieu, `arXiv:2609.16790v1` (Sep 2026).
8. M. Ablikim et al. (BESIII), `arXiv:2610.17967v1` (Oct 2026).
9. I. Danilkin, D. Baron, E. Passemar, and M. Vanderhaeghen, `arXiv:2611.24694v1` (Nov 2026).

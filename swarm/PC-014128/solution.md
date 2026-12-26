# PC-014128: Fraction $f_{\rm NG}$ of Network-Formed Abelian–Higgs String Loops with Long-Lived Nambu–Goto-Like Evolution

> **Scope / Status (`partial`):** This submission establishes the **tightest exact frequentist, Bayesian, length-binned, power-law-extrapolated, and exchangeability-audited statistical upper bounds on $f_{\rm NG}$ achievable from all published critical-coupling ($m_s = m_v$, $e^2/\lambda = 2$) Abelian–Higgs (AH) network-loop simulations through 2026-12-25**, and quantifies the exact gap to LISA/PTA detectability and the computational cost of closing it. **It does NOT determine $f_{\rm NG}(L_0/r_c)$ at cosmological loop sizes ($L_0/r_c \sim 10^{10}\text{–}10^{45}$)**, nor can brute-force 3D lattice loop counting close the LISA detection window without a physical mechanism or much larger non-wrapping simulations.

---

## Executive Summary

1. **Literature check through 2026-12-25:** No paper published after Baeza-Ballesteros, Copeland, Figueroa & Lizarraga (2025, `arXiv:2408.02364v2`, *PRD* 112, 043540) reports additional critical-coupling AH network-loop survival counts. The only two disjoint primary counts are Hindmarsh, Lizarraga, Urio & Urrestilla (2021, `arXiv:2103.16248`, *PRD* 104, 043519: **$0/31$** intersection-formed loops) and `arXiv:2408.02364v2` (**$0/69$** network loops). Notably, **`2408.02364v2` does not pool its $0/69$ sample with `2103.16248`'s $0/31$, nor does it quote any upper bound on $f_{\rm NG}$**.
2. **Exact pooled and single-campaign zero-event bounds (if exchangeable):**
   - `2103.16248` alone ($0/31$): one-sided 95% Clopper–Pearson **`0.0921`** (Jeffreys: `0.0596`; uniform-Beta: `0.0894`; rule of three: `0.0968`, cf. paper's quoted `< 0.1`).
   - `2408.02364v2` alone ($0/69$): CP95 **`0.0425`** (Jeffreys: `0.0274`; uniform-Beta: `0.0419`).
   - **Pooled ($0/100$, disjoint campaigns):** **CP95 = `0.0295`** (`3.12×` tighter than `2103.16248` CP95, `3.39×` tighter than `0.1`), CP90 = `0.0228`, CP99 = `0.0450`, Jeffreys 95% = `0.0190`, uniform-Beta 95% = `0.0292`. *(Sensitivity including the 14 un-intersected IC loops in `2103.16248` Table 1: $0/114 \implies$ CP95 = `0.0259`; excluded from primary because they did not form by string intersection.)*
3. **Non-exchangeability warning between `2103.16248` and `2408.02364v2`:** The two campaigns differ in background and protocol (pure Minkowski vs RD + extra-fattening + Minkowski transient) **and in measured mean decay-time-to-length ratio**: `2408.02364v2` gives $\overline{\Delta\tau_{\rm dec}/\tilde L_0} = 0.2525 \pm 0.0051$ (SE; SD $=0.0424$), whereas `2103.16248` quotes $t_{\rm life}/\ell_{\rm init} = 0.14 \pm 0.04$ (ratio **`1.803×`**; $z = 12.76$ if $0.04$ is SD over 31 loops, $z = 2.79$ even if $0.04$ is SE). Under a hierarchical exchangeable Beta–Binomial predictive bound for a *new* regime given $(0/31, 0/69)$, relaxing complete pooling ($\kappa\to\infty$: `0.0292`) inflates the 95% upper bound to **`0.0457`** ($\kappa=100$), **`0.0762`** ($\kappa=30$), **`0.1433`** ($\kappa=10$), **`0.2266`** ($\kappa=5$), and **`0.4372`** ($\kappa=2$). Under arbitrary unmodeled regime shift (minimax), $0/100$ at $L_0/r_c \le 5861$ leaves cosmological $f_{\rm NG}$ completely unconstrained without a physical scaling law.
4. **Length dependence, lifetime ratios, and finite-volume wrap-ratio confounding (`2408.02364v2` Table 2, $n=69$):**
   - Over $L_0/r_c \in [284.7,\,5860.9]$ (median `1904.5`), **zero loops complete even one NG fundamental oscillation** ($T_{\rm osc} = L_0/2$): $\Delta\tau_{\rm dec}/\tilde L_0 \in [0.1745,\,0.3664]$ (`N_osc` $\in [0.349,\,0.733]$, mean `0.505 ± 0.085`).
   - Exact cumulative CP95 bounds weaken rapidly at large length: $\ge 1000\,r_c$ (`n=57`): `<0.0512`; $\ge 2000$ (`n=34`): `<0.0843`; $\ge 3000$ (`n=19`): `<0.1459`; $\ge 4000$ (`n=13`): `<0.2058`; $\ge 5000$ (`n=3`): `<0.6316`.
   - Under a parametric power law $f_{\rm NG}(L)=\min[1,\,f_0(L/10^3 r_c)^p]$, the exact 95% CL upper bound is $f_0 < 0.0627, 0.0552, 0.0425, 0.0357, 0.0292, 0.0182$ for $p=-1, -0.5, 0, +0.25, +0.5, +1$ — meaning **for any $p \ge +0.25$, cosmological $f_{\rm NG}(10^{10}\text{–}10^{30} r_c)$ saturates at `1.0` (unconstrained)**.
   - **Critical finite-volume caveat:** **Every** loop in Table 2 wraps the box length ($\tilde L_0/\tilde L_{\rm B} \in [1.19,\,9.61]$, median `5.07`, **`0/69` non-wrapping**), and **`66/69` loops live longer than $1.5\,\Delta t_{\rm HL} = 0.75\,\tilde L_{\rm B}$** (`max = 3.98 Δt_HL`). Regression yields $\ln(\Delta\tau_{\rm dec}/\tilde L_0) = (-1.466\pm 0.211) + (0.0754\pm 0.0370)\ln\tilde L_0 - (0.2950\pm 0.0619)\ln(\tilde L_0/\tilde L_{\rm B})$ (HC3 SEs $\pm 0.0342, \pm 0.0638$; $t_{\rm HC3}=-4.62$; 10-box FE slope $-0.2079\pm 0.0484, t=-4.30$; `VIF=1.93`).
5. **Gap to GW detectability & infeasibility of brute-force counting:** Compared non-circularly to the independent Boltzmann benchmark from `PC-003184` (BOS + SM $g_*$, $n_{\max}=10^9$), the pooled bound `0.0295` sits **`1,951×` above the LISA detection threshold at the CMB AH limit $G\mu=2.0\times 10^{-7}$** ($f_{\rm NG}^{\rm LISA}=1.513\times 10^{-5}$, requiring **`n = 198,015`** zero-survival loops at 95% CL) and **`61×` above LISA at $G\mu=1.0\times 10^{-10}$** ($f_{\rm NG}^{\rm LISA}=4.864\times 10^{-4}$, requiring **`n = 6,158`**). Eliminating box wrapping for a single $6000\,r_c$ loop at $\Delta\tilde x=0.25$ requires $N\ge 16{,}384$ (`320 TiB` minimal fields, `704 TiB` with GW, `2,862×` the 4D volume of $N=2240$).

---

## 1. Literature Verification (Through 2026-12-25)

All sources listed below were opened and checked directly:

- **Hindmarsh, Lizarraga, Urio & Urrestilla (2021)**, *PRD* 104, 043519, `arXiv:2103.16248`: Minkowski AH ($\lambda=2, e=1$, $w_s=w_g=(\sqrt{2}\phi_0)^{-1}$), 98 random-field runs summarized in Table 1 (`53` infinite strings, `14` loops from ICs, **`31` loops from intersections**; $\ell_{\rm init}$ up to $\sim 6000$ inverse mass units; `0/31` survived past $0.25\,\ell_{\rm init}$; $t_{\rm life}/\ell_{\rm init} = 0.14 \pm 0.04$; $\bar v^2 = 0.40 \pm 0.04$; quotes $f_{\rm NG} < 0.1$ at 95% CL). Individual loop lengths are **not tabulated** in `2103.16248`.
- **Baeza-Ballesteros, Copeland, Figueroa & Lizarraga (2025)**, *PRD* 112, 043540, `arXiv:2408.02364v2`: Critical-coupling AH ($e^2/\lambda=2$, $m_s=m_v=1/r_c$, $\tilde L_0 = (L_0/r_c)/\sqrt{2}$), diffusion $\to$ extra-fattening $\to$ RD ($\Delta\eta_{\rm RD}=\Delta\eta_{\rm HL}-\Delta\eta_{\rm ef}$) $\to$ Minkowski transient ($\Delta t_{\rm HL}/2$) $\to$ isolated-loop tracking. Table 2 lists **all 69 network loops** ($L_0/r_c\in[284.7, 5860.9]$), zero oscillating or long-lived. Does **not** pool with `2103.16248` or compute $f_{\rm NG}$.
- **Checked for newer counts (none found):**
  - **Zhao, Bian & Shu (2026)**, *PRD* 114, 023539, `arXiv:2507.00685v2` (weak-coupling transfer function $e=0.0005, 0.05$; cites `2408.02364`, reports no new network-loop survival count).
  - **Dimitriou, Figueroa, Simakachorn & Zaldívar (2026)**, `arXiv:2508.05395v2` (cites `2408.02364` in §4.4; no new loop count).
  - **Sesana & Figueroa (2026)**, *ARAA* 64, 537–586, `arXiv:2512.18822v2` (cites `2408.02364`; no new loop count).
  - **Aurrekoetxea, Blanco-Pillado, García Martín-Caro & Queiruga (2026)**, `arXiv:2603.05243` (curvature corrections / effective action; metadata/abstract checked via search — no network-loop survey).
  - **Alameda-Calvo et al. (2026)**, `arXiv:2611.26013` (worldsheet EFT with massive scalar/vector shape modes; metadata/abstract checked via search — no network-loop survey).
  - **Rybak (2025)**, *EPJC* 85, 967, `arXiv:2305.08155` (restated the problem in sources of `PC-014128` via massive Kalb–Ramond dual description; no lattice network-loop survival count).

*(Note: Web searches for `"0/69"`, `"f_NG"`, `"2408.02364"`, `"2103.16248"`, and `"network loops" "Abelian-Higgs" 2025 2026` returned no additional survival counts beyond `0/31` and `0/69`.)*

---

## 2. Exact Zero-Event Upper Bounds & Exchangeability Audit

Self-contained data: [bb2025_table2_network_loops.csv](file://data/bb2025_table2_network_loops.csv) (`n=69`), [h2021_table1_runs.csv](file://data/h2021_table1_runs.csv) (`98` runs $\to$ `53` infinite, `14` IC, `31` intersection). Script: [analyze_fng.py](file://analyze_fng.py) $\to$ [fng_analysis.json](file://data/fng_analysis.json).

For $k = 0$ observed long-lived loops in $n$ i.i.d. Bernoulli($f_{\rm NG}$) trials, the exact one-sided confidence upper bound at level $1-\alpha$ is Clopper–Pearson $p_{\rm CP}(\alpha) = 1-\alpha^{1/n}$, compared with Bayesian Jeffreys $\mathrm{Beta}(1/2, n+1/2)$ and uniform $\mathrm{Beta}(1, n+1)$ posterior quantiles, and the heuristic $3/n$:

### Table 1: Exact One-Sided Upper Bounds on $f_{\rm NG}$ ($k = 0$)

| Sample | $n$ | CP 90% | **CP 95%** | CP 99% | Jeffreys 95% | Uniform 95% | $3/n$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `2103.16248` (intersection) | 31 | 0.0716 | **0.0921** | 0.1380 | 0.0596 | 0.0894 | 0.0968 |
| `2103.16248` (+IC sensitivity) | 45 | 0.0499 | 0.0644 | 0.0972 | 0.0417 | 0.0630 | 0.0667 |
| `2408.02364v2` (Table 2) | 69 | 0.0328 | **0.0425** | 0.0646 | 0.0274 | 0.0419 | 0.0435 |
| **Pooled (primary, if exchangeable)** | **100** | **0.0228** | **0.0295** | **0.0450** | **0.0190** | **0.0292** | **0.0300** |
| Pooled (+IC sensitivity) | 114 | 0.0200 | 0.0259 | 0.0396 | 0.0167 | 0.0257 | 0.0263 |

### Exchangeability Audit & Hierarchical Beta–Binomial Penalty

Pooling `0/31` and `0/69` assumes both campaigns draw from the same latent $f_{\rm NG}$. Two concrete differences warn against naive pooling:
1. **Protocol differences:** `2103.16248` uses pure Minkowski evolution from cooled random fields, excluding IC loops; `2408.02364v2` uses diffusion + extra-fattening + RD + Minkowski transient (`Delta t_HL/2`) and isolates surviving single loops.
2. **Decay-ratio shift (`1.803×`):** `2408.02364v2` Table 2 gives $\overline{\Delta\tau_{\rm dec}/\tilde L_0} = 0.2525 \pm 0.0051$ (SE; SD $=0.0424$), whereas `2103.16248` quotes $t_{\rm life}/\ell_{\rm init} = 0.14 \pm 0.04$ (`z = 12.76` if `0.04` is the sample SD over 31 loops; `z = 2.79` even if `0.04` were an SE). Part of this discrepancy reflects different length/lifetime estimator definitions (rest-frame Lagrangian/velocity-corrected $\ell_{\rm init}$ vs $W$-weighted $\tilde L_0$ and decay-onset definitions), and part reflects RD vs Minkowski evolution — either way, strict exchangeability is **not established**.

Modeling inter-regime heterogeneity via $\mu\sim\mathrm{Uniform}(0,1)$, $p_j\mid\mu\sim\mathrm{Beta}(\kappa\mu,\kappa(1-\mu))$, $p_{\rm new}\mid\mu\sim\mathrm{Beta}(\kappa\mu,\kappa(1-\mu))$ given $(k_1/n_1, k_2/n_2)=(0/31, 0/69)$ yields exact posterior-predictive upper bounds for a **new** regime (Fig. 2a):

| Concentration $\kappa = a+b$ | $\infty$ (pooled) | 1000 | 300 | 100 | 30 | 10 | 5 | 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 90% PPD upper bound on $f_{\rm NG}^{\rm new}$ | 0.0225 | 0.0238 | 0.0266 | 0.0336 | 0.0520 | 0.0896 | 0.1344 | 0.2495 |
| **95% PPD upper bound on $f_{\rm NG}^{\rm new}$** | **0.0292** | **0.0310** | **0.0351** | **0.0457** | **0.0762** | **0.1433** | **0.2266** | **0.4372** |
| 99% PPD upper bound on $f_{\rm NG}^{\rm new}$ | 0.0446 | 0.0476 | 0.0545 | 0.0735 | 0.1323 | 0.2679 | 0.4304 | 0.7556 |

### Table 2: Simulation Strata (`2408.02364v2` Table 2 & `2103.16248` Table 1)

| Campaign / Stratum | $n$ | $L_0/r_c$ range | $\tilde L_0/\tilde L_{\rm B}$ range | $\Delta\tau_{\rm dec}/\tilde L_0$ mean $\pm$ SD (max) | CP 95% |
|---|---:|---|---|---|---:|
| BB25 `N=512, LB=128, dx=0.25` | 11 | `[285, 1441]` | `[1.57, 7.96]` | `0.2414 ± 0.0265` (`0.2938`) | 0.2384 |
| BB25 `N=896, LB=224, dx=0.25` | 5 | `[1301, 2328]` | `[4.11, 7.35]` | `0.2398 ± 0.0348` (`0.2802`) | 0.4507 |
| BB25 `N=960, LB=240, dx=0.25` | 4 | `[1073, 3261]` | `[3.16, 9.61]` | `0.2114 ± 0.0356` (`0.2582`) | 0.5271 |
| BB25 `N=1024, LB=256, dx=0.25` | 23 | `[974, 3452]` | `[2.69, 9.54]` | `0.2677 ± 0.0498` (`0.3664`) | 0.1221 |
| BB25 `N=1120, LB=280, dx=0.25` | 6 | `[1237, 3436]` | `[3.12, 8.68]` | `0.2220 ± 0.0370` (`0.2641`) | 0.3930 |
| BB25 `N=1152, LB=288, dx=0.25` | 1 | `3062` | `7.52` | `0.2097` | 0.9500 |
| BB25 `N=1280, LB=160, dx=0.125` | 1 | `860` | `3.80` | `0.2978` | 0.9500 |
| BB25 `N=1536, LB=384, dx=0.25` | 3 | `[644, 2493]` | `[1.19, 4.59]` | `0.2534 ± 0.0368` (`0.2941`) | 0.6316 |
| BB25 `N=2240, LB=560, dx=0.25` | 13 | `[2253, 5861]` | `[2.84, 7.40]` | `0.2651 ± 0.0362` (`0.3383`) | 0.2058 |
| BB25 `N=2800, LB=700, dx=0.25` | 2 | `[4696, 5722]` | `[4.74, 5.78]` | `0.2584 ± 0.0302` (`0.2798`) | 0.7764 |
| BB25 `dx=0.25` / `dx=0.125` | 68 / 1 | — | — | — | 0.0431 / 0.9500 |
| H21 `N=1024, dx=0.25` (47 runs) | 14 | $\le 6000$ | — | — | 0.1926 |
| H21 `N=1024, dx=0.125` (40 runs) | 15 | $\le 6000$ | — | — | 0.1810 |
| H21 `N=2048, dx=0.25` (11 runs) | 2 | $\le 6000$ | — | — | 0.7764 |

Wrap-ratio strata in `2408.02364v2` show the monotonic drop in $\Delta\tau_{\rm dec}/\tilde L_0$ at high wrap ratio: `[1,2)` (`n=3`): `0.2526 ± 0.0489` (CP95 `0.6316`); `[2,4)` (`n=14`): `0.2886 ± 0.0318` (`0.1926`); `[4,6)` (`n=31`): `0.2598 ± 0.0353` (`0.0921`); `[6,10)` (`n=21`): `0.2175 ± 0.0326` (`0.1329`).

---

## 3. Length-Binned Bounds, Oscillation Periods, and Power-Law Extrapolation

### Table 3: Cumulative & Disjoint Length Bins (`2408.02364v2` Table 2, $n=69$, $L_0/r_c=\sqrt{2}\,\tilde L_0$)

| Cumulative bin | $n$ | max $\Delta\tau_{\rm dec}/\tilde L_0$ | max $N_{\rm osc}$ | CP 90% | CP 95% | CP 99% | Jeffreys 95% |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\ge 200\,r_c$ | 69 | 0.3664 | 0.7329 | 0.0328 | 0.0425 | 0.0646 | 0.0274 |
| $\ge 500\,r_c$ | 67 | 0.3664 | 0.7329 | 0.0338 | 0.0437 | 0.0664 | 0.0282 |
| $\ge 1000\,r_c$ | 57 | 0.3664 | 0.7329 | 0.0396 | 0.0512 | 0.0776 | 0.0330 |
| $\ge 2000\,r_c$ | 34 | 0.3383 | 0.6765 | 0.0655 | 0.0843 | 0.1267 | 0.0545 |
| $\ge 3000\,r_c$ | 19 | 0.3383 | 0.6765 | 0.1141 | 0.1459 | 0.2152 | 0.0949 |
| $\ge 4000\,r_c$ | 13 | 0.3383 | 0.6765 | 0.1623 | 0.2058 | 0.2983 | 0.1349 |
| $\ge 5000\,r_c$ | 3 | 0.2719 | 0.5438 | 0.5358 | 0.6316 | 0.7846 | 0.4441 |

Disjoint bins ($\sum n_j = 69$): `[200,500)` (`n=2`, mean wrap `1.67`, CP95 `0.7764`); `[500,1000)` (`n=10`, `4.08`, `0.2589`); `[1000,2000)` (`n=23`, `4.40`, `0.1221`); `[2000,3000)` (`n=15`, `5.89`, `0.1810`); `[3000,4000)` (`n=6`, `8.57`, `0.3930`); `[4000,5000)` (`n=10`, `5.61`, `0.2589`); `[5000,6000)` (`n=3`, `6.59`, `0.6316`). Note that **no loop lives longer than $0.733\,T_{\rm osc}$** (median `0.500`, min `0.349`, mean `0.505 ± 0.085`).

### Table 4: Exact Frequentist Power-Law Bounds $f_{\rm NG}(L)=\min[1,\,f_0(L/10^3 r_c)^p]$ (`BB25`, $n=69$)

Solving $\prod_{i=1}^{69}[1 - f_{\rm NG}(L_i; f_0, p)] = 1 - \mathrm{CL}$ (reduces identically to Clopper–Pearson at $p=0$):

| Exponent $p$ | $f_0$ (95% CL) | $f_0$ (99% CL) | Implied $f_{\rm NG}(10^4 r_c)$ | $f_{\rm NG}(10^6 r_c)$ | $f_{\rm NG}(10^{10} r_c)$ | $f_{\rm NG}(10^{20} r_c)$ | $f_{\rm NG}(10^{30} r_c)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $-1.00$ | 0.06271 | 0.09430 | $6.27\times 10^{-3}$ | $6.27\times 10^{-5}$ | $6.27\times 10^{-9}$ | $6.27\times 10^{-19}$ | $6.27\times 10^{-29}$ |
| $-0.50$ | 0.05522 | 0.08378 | $1.75\times 10^{-2}$ | $1.75\times 10^{-3}$ | $1.75\times 10^{-5}$ | $1.75\times 10^{-10}$ | $1.75\times 10^{-15}$ |
| **$0.00$** | **0.04249** | **0.06456** | $0.0425$ | $0.0425$ | $0.0425$ | $0.0425$ | $0.0425$ |
| $+0.25$ | 0.03568 | 0.05420 | $0.0634$ | $0.2006$ | **`1.000`** | **`1.000`** | **`1.000`** |
| $+0.50$ | 0.02918 | 0.04429 | $0.0923$ | $0.9228$ | **`1.000`** | **`1.000`** | **`1.000`** |
| $+1.00$ | 0.01818 | 0.02750 | $0.1818$ | **`1.000`** | **`1.000`** | **`1.000`** | **`1.000`** |

Thus, **even a mildly rising survival probability ($p = +0.25$) is completely compatible with $f_{\rm NG} = 1$ at cosmological lengths**, whereas only a flat ($p=0$) or falling ($p < 0$) law propagates the lattice bound to cosmology (Fig. 1b).

---

## 4. Finite-Volume Confounding, GW Detectability Gap, and Sample-Size Cost

### Finite-Volume Wrap-Ratio Confounding (`2408.02364v2` Table 2)

- **Zero non-wrapping loops:** $\tilde L_0/\tilde L_{\rm B} \in [1.19,\,9.61]$ (median `5.07`, `0/69` with $\tilde L_0 < \tilde L_{\rm B}$).
- **Light-crossing duration:** **`66/69` loops live longer than $1.5\,\Delta t_{\rm HL} = 0.75\,\tilde L_{\rm B}$** (`min = 0.625 Δt_HL`, `max = 3.979 Δt_HL`), giving ample causal contact across the periodic torus.
- **OLS + HC3 regression:** $\ln(\Delta\tau_{\rm dec}/\tilde L_0) = (-1.4659\pm 0.2113) + (0.0754\pm 0.0370)\ln\tilde L_0 - (0.2950\pm 0.0619)\ln(\tilde L_0/\tilde L_{\rm B})$ (HC3 SEs `0.2516, 0.0342, 0.0638`; $t_{\rm HC3} = +2.21, -4.62$; Freedman–Lane 20,000-perm $p_{\rm perm}=0.048, 5\times 10^{-5}$ from `PC-003184`), equivalently $\Delta\tau_{\rm dec}/\tilde L_0 \propto \tilde L_0^{-0.220}\tilde L_{\rm B}^{+0.295}$. Diagnostics: $\mathrm{corr}(\ln\tilde L_0,\ln\tilde L_{\rm B})=0.8059$, $\mathrm{corr}(\ln\tilde L_0,\ln(\tilde L_0/\tilde L_{\rm B}))=0.6935$, $\mathrm{VIF}=1.9267$; 10-box FE slope `-0.2079 ± 0.0484` ($t=-4.30$, $\mathrm{df}=58$); fixed `N=1024, LB=256` (`n=23`): `-0.3935 ± 0.0991` ($t=-3.97$); `dx=0.25` only (`n=68`): `+0.0810, -0.2974`. *Confounding caveat:* published Table 2 cannot separate physical finite-volume wrap-ratio suppression from box-dependent evolution-time or loop-selection effects.

### Table 5: Non-Circular Gap to GW Detectability (`PC-003184` BOS + SM $g_*$, $n_{\max}=10^9$)

*(Read verbatim from `submission/PC-003184/data/hybrid_and_bounds.json` as an external Boltzmann benchmark; no model re-import.)*

| Tension $G\mu$ | NG15 (10 nHz) max $f_{\rm NG}$ | LVK O3 (25 Hz) max $f_{\rm NG}$ | LISA AA PLS min $f_{\rm NG}$ | RD crossover $f_{\rm NG}^{\rm cross}$ | Gap `0.0295 / LISA` | $n$ (95% CL, $k=0$) to exclude LISA |
|---|---:|---:|---:|---:|---:|---:|
| $2.0\times 10^{-7}$ (CMB AH) | 0.0633 | 0.2975 | **$1.513\times 10^{-5}$** | $1.023\times 10^{-7}$ | **`1,951×`** | **`198,015`** |
| $1.0\times 10^{-7}$ | 0.0865 | 0.4165 | $2.093\times 10^{-5}$ | $3.617\times 10^{-8}$ | `1,410×` | `143,119` |
| $1.0\times 10^{-10}$ | (unconstr.) | (unconstr.) | **$4.864\times 10^{-4}$** | $1.144\times 10^{-12}$ | **`61×`** | **`6,158`** |

### Table 6: Required Sample Sizes & 3D AH Lattice Resource Scaling (`dx_tilde = 0.25`)

- **To push $f_{\rm NG}$ below target ($k=0$):** `< 0.01`: `n = 299` (95%) / `459` (99%); `< 0.003`: `998` / `1,533`; `< 0.001`: `2,995` / `4,603`; `< 10^{-4}`: `29,956` / `46,050`; `< 10^{-5}`: `299,572` / `460,515` (Fig. 2b).
- **Double-precision 3D lattice footprint** (minimal AH fields $\phi, A_i, \pi_\phi, E_i$: 10 `float64` = `80 B/site`; with GW $h_{ij}, \pi_{ij}$: 22 `float64` = `176 B/site`; compute $\propto N^4$):

| Lattice $N^3$ | Box $L_{\rm B}/r_c$ ($\Delta\tilde x=0.25$) | Minimal RAM (no GW) | RAM (with GW) | Compute vs $N=2240$ |
|---:|---:|---:|---:|---:|
| $1024^3$ | 362 | 80.0 GiB | 176.0 GiB | `0.04×` |
| $2240^3$ | 792 | 837.4 GiB | 1.80 TiB | `1.00×` |
| $4096^3$ | 1448 | 5.00 TiB | 11.0 TiB | `11.2×` |
| $8192^3$ | 2896 | 40.0 TiB | 88.0 TiB | `179×` |
| $16384^3$ | 5793 | 320 TiB | 704 TiB | `2,862×` |

**Figures:**
- [fig1_fng_bounds_and_powerlaw.png](file://figures/fig1_fng_bounds_and_powerlaw.png)
- [fig2_fng_exchangeability_and_samples.png](file://figures/fig2_fng_exchangeability_and_samples.png)

---

## 5. Reproducibility Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$PWD/.tmp/PC-014128" \
  <path> submission/PC-014128/analyze_fng.py
```

Runtime: `< 3 s`, 1 CPU core, `< 300 MB` RAM.

---

## 6. What Remains Open (`partial` Scope) & Weakest Step

1. **Cosmological-size scaling of $f_{\rm NG}(L_0/r_c)$ (primary open question):** No critical-coupling network loop has been simulated above $L_0/r_c = 5861$, and Table 4 shows any exponent $p\ge +0.25$ leaves $f_{\rm NG}(10^{10}\text{–}10^{30} r_c)$ completely unconstrained at `1.0`.
2. **Non-wrapping ($L_0 < L_{\rm B}$) scaling-network loop sample:** All 69 loops in `2408.02364v2` Table 2 wrap the box ($1.19\text{–}9.61\times$) and `66/69` live $>1.5\,\Delta t_{\rm HL}$; resolving the $p_{\rm perm}=5\times 10^{-5}$ wrap-ratio trend requires non-wrapping boxes ($N\gtrsim 16{,}384$ at fixed $\Delta\tilde x=0.25$, or AMR/worldsheet EFT such as `arXiv:2611.26013`).
3. **Weakest step — exchangeability & missing per-loop lengths in `2103.16248`:** The pooled bound `0.0295` relies on assuming `0/31` (Minkowski) and `0/69` (RD + extra-fattening + Minkowski transient) sample a common $f_{\rm NG}$, despite a `1.803×` difference in mean decay-time-to-length ratio; furthermore, `2103.16248` does not tabulate individual loop lengths, so length-binned and power-law bounds rely solely on `2408.02364v2` (`n=69`).
4. **Physical mechanism / analytic lower-or-upper bound on $f_{\rm NG}$:** Brute-force counting cannot reach $n = 6{,}158\text{–}198{,}015$ needed to exclude LISA detectability at $G\mu = 10^{-10}\text{–}2\times 10^{-7}$; an analytic/EFT derivation (coupling massive core shape/vector modes to loop geometry) is needed to predict whether smooth long-lived loops can ever be chopped off at cosmological $L/r_c$.

# PC-012791: Which Progenitors Follow Each Stellar Black-Hole Birth Channel?

## 1. Exact Scope and Core Finding

**Scope (`verdict: "partial"`).** We synthesize **73 published multi-dimensional CCSN/BHSN simulations** (`Burrows+2025` 21 3D `Fornax`, `Eggenberger Andersen+2026` 23 2D `FLASH`, `Maltsev+2025` 29 3D `Garching+Monash`), **600 1D `FLASH+STIR` models on disk** (`Warren_2020`, `a1.23/a1.25/a1.27`), and **49+12 equation-of-state (EOS) hot-NS stability curves + 12 failed-SN collapse-time anchors** (`da Silva Schneider+2020`) to address two open parts of `PC-012791`:
1. **Multi-EOS channel-boundary shifts ($\Delta\xi_{2.5}$, $\Delta M_{\rm CO}$)** across Skyrme effective-mass set $s_M$ ($m^\star/m_n\in[0.55,0.95]$), cold-pressure set $s_P$ ($P_{\rm SNM}^{(4)}\in[100,150]\,\mathrm{MeV\,fm^{-3}}$), and 12 literature EOSs (`LS180`, `LS220`, `SFHo`, `SRO`, `DD2`, `BHB_Lphi`, `FSU_Gold`, `H_Shen`, `H_Shen_Lambda`, `Togashi`, `APR`, `LS375`), separating **Ch 3 (aborted prompt BH)**, **Ch 1 (BH-forming SN, BHSN)**, **Ch 2 (late fallback BH)**, **Ch 4 (silent/direct failed SN)**, and **NS**.
2. **Cross-code discordance and channel-confusion audit** quantifying how often standard compactness / $M_{\rm CO}$ / `Maltsev+2025` thresholds misclassify exploding BHSNe (Ch 1) as "direct-collapse failed SNe", miss low-$\xi_{2.5}$ silent implosions (Ch 4), and drift across simulation codes, dimensions, convection parameters, and stellar-evolution progenitor sets.

**Headline results:**
1. **1-parameter failed-SN calibration & entropy-dependent `s_M` vs `s_P` separation across channels:** Using the EOS-independent $(s, M_{\rm grav}^{\rm PNS})$ tracks of `da Silva Schneider+2020` (`2001.10434`, 5 monotonic tracks, fit RMS $=0.0385\,k_B\,\mathrm{baryon}^{-1}$) intersecting digitized $M_{\rm grav}^{\max}(s;\mathrm{EOS})$ curves (RMS $=0.0008$–$0.0071\,M_\odot$), a **single global accretion exponent $\beta=0.426$** (2-parameter slope $b_1=0.004$, showing negligible $\xi$-trend over this calibration range; median-poly check without `env_lo/hi`: $\beta=0.398$, med `3.54%`) reproduces all **12 `2001.10434` failed-SN $t_{\rm BH}$ anchors with median $|\mathrm{rel\ err}| = 5.0\%$ (max $17.4\%$)**. Blind out-of-sample tests match `SRO 0.95` 2D ($0.579\,\mathrm{s}$ [S18] / $0.546\,\mathrm{s}$ [WH6] vs $0.62\,\mathrm{s}$, $0.50\,\mathrm{s}$ at $2\times$ res; 3D $\approx 1.0\,\mathrm{s}$) and `Burrows+2025` `m100` Ch 3 ($0.352$ vs $0.442\,\mathrm{s}$, $-20.4\%$). Leave-one-suite-out calibration of post-revival accretion efficiency $\eta_{\rm acc}$ at $t_{\max}=5\,\mathrm{s}$ yields `19/22` (`86.4%`, maj-class baseline `18/22 = 81.8%`) on `EA26` (`12/22` at `t_max=2 s`) and `17/19` (`89.5%`, maj-class baseline `16/19 = 84.2%`) on `B25` excl. Ch 4. **Nucleon effective mass ($s_M$) and cold nuclear pressure ($s_P$) shift different entropy regimes / birth channels:**
   - **Ch 3 / Ch 1 ($s\approx 4.4$–$4.5\,k_B\,\mathrm{baryon}^{-1}$):** $\Delta\xi_{2.5}(s_M)=+0.393$ vs $\Delta\xi_{2.5}(s_P)=+0.016$ (**`24.1×`** median; full `env_hi - env_lo`: $+0.463$ vs $+0.022$, **`20.9×`**). *(Caveat: `sM_m0.55` Ch 3 is doubly extrapolated: $\xi=0.973>u75\ 0.879$ and $s=4.46>4.40$.)*
   - **Ch 1 / NS–Ch 2 ($s\approx 3.5$–$3.8\,k_B\,\mathrm{baryon}^{-1}$):** $\Delta\xi_{2.5}(s_M)=+0.176$ vs $\Delta\xi_{2.5}(s_P)=+0.028$ (**`6.3×`** median; `env`: $+0.206$ vs $+0.035$, **`5.9×`**).
   - **Late fallback ($t_{\rm fail}=4.0\,\mathrm{s}$, $s\approx 2.6$, `s50WH07` regime):** $\Delta\xi_{2.5}(s_M)=+0.054$ vs $\Delta\xi_{2.5}(s_P)=+0.037$ (`1.5×`; `env`: $+0.059$ vs $+0.050$, **`1.2×`** — comparable!).
   - **Ch 2 / NS cold fallback ($s\to 0$):** $\Delta M_{\max}(0; s_M)=-0.009\,M_\odot$ (zero within digitization) vs $\Delta M_{\max}(0; s_P)=+0.217\,M_\odot$ (`env`: $+0.325\,M_\odot$; **`DD2 - LS180` $=+0.582\,M_\odot$**).
2. **Severe channel confusion & EOS-vs-modeling comparison:** Standard 1-parameter failed-SN rules conflate **exploding Ch 1 BHSNe** with "failed SNe": on `Eggenberger Andersen+2026` (23 2D `SFHo` models, **all 23 revive shocks**, 18 BHSNe), `OO11` ($\xi_{2.5}>0.45$) misclassifies **`15/18` (83.3%)**, `Maltsev` $\xi_{2.5}>0.38$ and $>0.314$ misclassify **`18/18` (100%)**, $\xi_{2.5}>0.544$ misclassifies **`8/18` (44.4%)**, **`M_CO > 5.6` misclassifies `15/18` (83.3%)** (`20, 20.47, 21.59` have `M_CO = 4.95, 4.89, 5.33 < 5.6`), and `M_CO > 16.2` misclassifies **`6/18` (33.3%)**. On `Burrows+2025` (21 3D `SFHo` models), **all four** high-$\xi_{2.5}$ rules miss **`2/2` (100%) of Ch 4 silent failed SNe (`12.25, 14`, $\xi_{2.5}=0.030,0.12$)** and **`1/1` of Ch 2 fallback (`23`, $\xi_{2.5}=0.21$)**. Across the 3 suites (`Maltsev25` / `Burrows25` / `EA26`), the self-optimal BH-vs-NS cut spans **`[0.311, 0.421]` ($\Delta\xi_{2.5}=0.110$)**, comparable to the solar-$Z$ `20 M_sun` **progenitor-set difference** between `Sukhbold+2018` (`EA26` `M/10`, $\xi_{2.5}=0.428$; note `2605.01405` §II.3 shows `M/1` and `M/10` *overlap* at $20\,M_\odot$ with `19.51, 20.47, 21.59` `M/1` all at $\xi_{2.5}=0.404$–$0.460$) and `Burrows+2025` (`Sukhbold+2016`, $\xi_{2.5}=0.28$: $\Delta\xi_{2.5}=+0.148$). Across a **13-case nuisance-parameter sweep**, large EOS shifts—**`s_M` Ch 3 (`+0.393`, `[+0.260, +0.550]`), `DD2 - LS180` Ch 3/1 (`+0.325/+0.261`), `DD2 - LS220` Ch 3/1 (`+0.278/+0.185`), and `SRO - SFHo` Ch 3 (`+0.171`, `[+0.114, +0.236]`)**—exceed the `0.110` cross-suite cut span in *every* sweep case, whereas `SRO - SFHo` Ch 1 (`+0.105`) and `s_P` (`+0.016/+0.028`) do not.

---

## 2. Literature Context (All Opened Sources)

- **Burrows, Wang & Vartanyan (2025, [`arXiv:2412.07831v2`](https://arxiv.org/abs/2412.07831))** (opened PDF, Table 1 verbatim): 21 3D `Fornax` `SFHo` models defining Ch 1 (`19.56, 40`), Ch 2 (`23`), Ch 3 (`100`), Ch 4 (`12.25, 14`), and 15 NS formers.
- **Eggenberger Andersen et al. (2026, [`arXiv:2605.01405`](https://arxiv.org/abs/2605.01405))** (opened PDF + rendered Figs. 1, 5, 12; zero tables in PDF): 23 2D `FLASH` `SFHo` models (`Sukhbold+2018`, $19.51$–$60\,M_\odot$, $0.31\lesssim\xi_{2.5}\lesssim 0.63$), all 23 revive shocks, 18 BHSNe ($t_{\rm BH}\in[0.75,4.71]\,\mathrm{s}$, $M_{\rm BH}\approx 2.8$–$25.7\,M_\odot$), plus `SRO 0.95` 2D/3D comparison (p. 16, Kovalenko+2026 in prep).
- **da Silva Schneider et al. (2020, ApJ 894, 4, [`arXiv:2001.10434`](https://arxiv.org/abs/2001.10434))** (opened PDF + rendered Figs. 12–13): 45 `Sukhbold+2018` + 6 WH07/WHW02 failed-SN 1D models, Eq. (9) baseline `SRO` scaling ($A=0.361\pm 0.004, b=1.643\pm 0.008$ [S18]; $0.332\pm 0.011, 1.728\pm 0.024$ [WH6]), `s40WH07` (`LS180=0.40, SFHo=0.58, SRO=0.81, DD2=1.03` s), `u75WHW02` & `s50WH07` `s_M`/`s_P` ranges.
- **Maltsev et al. (2025, [`arXiv:2503.23856v3`](https://arxiv.org/abs/2503.23856))** (opened HTML, Tables 2, 7 & 8 verbatim): 29 3D `Garching+Monash` models and Table 2 + Eq. (6) explodability thresholds ($\xi_{2.5}\in[0.314,0.544], s_c\in[0.988,1.169], M_{\rm CO}\in[5.6,16.2], \mu_4 M_4\in[0.247,0.421], k_1=0.005, k_2=0.420$).
- **Boccioli, Vartanyan & O'Connor (2025, [`arXiv:2501.06784`](https://arxiv.org/abs/2501.06784))** (opened HTML): `Nakamura+2015` 2D `LS220` vs `Vartanyan & Burrows 2023` 2D `SFHo` discrepancy at $M_{\rm ZAMS}\gtrsim 25$–$30\,M_\odot$.
- **Janka (2025, ARNPS, [`arXiv:2502.14836`](https://arxiv.org/abs/2502.14836))** (opened HTML §5.0.2): synthesis of Burrows' 4 channels and `s40WH07` (`Fornax 3D` Ch 1 vs `Vertex 3D` Ch 4).
- **Warren et al. (2020, ApJ 898, 139, [`arXiv:1912.03328`](https://arxiv.org/abs/1912.03328))** (`SNEWS2/snewpy-models-ccsn/models/Warren_2020/` HDF5 files analyzed directly on disk): 200 `Sukhbold+2018` `FLASH+STIR` `SFHo` runs each for `a1.23/a1.25/a1.27`.

---

## 3. Digitization Verification & Data Extraction (`digitize_all.py`, `clean_eos_and_tracks.py`)

All non-tabular inputs were pixel-centroid digitized from 250 dpi renders with linear regressions over exact major inward axis ticks and visually inspected against overlays (`.tmp/pc012791/verify_ea_all.png`, `verify_sch_eos.png`, `verify_eos_clean.png`):
- **`2605.01405` Fig. 1 ($\xi_{2.5}$):** 24 peaks detected, **23/23 markers matched dead-center** ($\pm 0.01$ in $\xi_{2.5}$).
- **`2605.01405` Fig. 5 (left, $t_{\rm BH}$):** **15/18 isolated black dots** resolved (3 touching pairs overlap near $1.15$–$1.64$ and $2.62$–$2.65\,\mathrm{s}$); spans $[0.750, 4.708]\,\mathrm{s}$ ($\pm 0.05\,\mathrm{s}$).
- **`2605.01405` Fig. 12 (masses; fixed major inward y-ticks `[848.0, 707.0, 566.0, 425.5, 284.5]` = `[5, 10, 15, 20, 25]` $M_\odot$):** all 18 `BH/CO/He/Ej` columns matched dead-center ($\pm 0.2\,M_\odot$). **Non-circular physics cross-checks:** `M=20.00`: `BH=2.78, CO=4.95, He=6.66, Ej=16.36` (`BH+Ej=19.14 < 20 M_sun`, `BH/CO=56.2%`); `M=20.47`: `BH=3.85, CO=4.89` (`78.7%`); `M=21.59`: `BH=3.95, CO=5.33` (`74.1%`) — matching `2605.01405` Fig. 12 caption (`56–79%`), abstract BH range (`~3–26 M_sun`: `2.78–25.68`), and `M>27` `M_Ej` (`17.27–22.38 M_sun`). `M=60` BH is occluded behind He (`25.68`); `M=33` (`10.36`) and `M=56` (`24.67`) peek slightly below CO/He and are directly detected.
- **`2001.10434` Fig. 12 (`s_M`, `s_P`) & Fig. 13 (12 literature EOSs):** degree-4 iteratively clipped polynomials achieve **RMS $=0.0008$–$0.0071\,M_\odot$** (`s_M` pinned to shared cold anchor `2.205 M_sun` at $s=0$).
- **`2001.10434` Fig. 13 progenitor tracks $s(M;\xi_{2.5})$:** 5 strictly monotonic tracks (`s50WH07, s25WH07, z25WHW02, s40WH07, u75WHW02`; 11-point crossing-distorted `u40WHW02` excluded) fit with **RMS $=0.0385\,k_B\,\mathrm{baryon}^{-1}$** (leave-one-progenitor-out RMS $=0.147$–$0.511$).

---

## 4. Sub-question 1 — Multi-EOS Competing-Timescale Channel Model (`channel_model.py`)

### 4.1 Model & Calibration Strictly to `2001.10434` Failed SNe
For any $\xi_{2.5}$ and EOS, solve $M_{\rm grav}^{\max}(s_{\rm cross};\mathrm{EOS}) = M_{\rm cross}$ on the EOS-independent track $s(M;\xi_{2.5})$ (with linear-tangent continuation above each EOS's valid upper $s$-range). Map mass shift to collapse time via self-similar accretion $M(t)=M_0+(M_{\rm SRO}-M_0)(t/t_{\rm SRO})^\beta$ ($M_0=1.40\,M_\odot$, `t_SRO` from `2001.10434` Eq. 9):
$$t_{\rm BH}^{\rm fail}(\xi_{2.5},\mathrm{EOS}) = t_{\rm SRO}(\xi_{2.5})\left(\frac{M_{\rm cross}(\xi_{2.5},\mathrm{EOS})-M_0}{M_{\rm cross}(\xi_{2.5},\mathrm{SRO})-M_0}\right)^{1/\beta}.$$
Fitting **only $\beta$** to all 12 `2001.10434` anchors yields **$\beta=0.426$**, **median $|\mathrm{rel\ err}|=5.0\%$, max $17.4\%$** (`fig1a`; 2-param $\beta(\xi)=b_0+b_1\ln(\xi/0.5)$ gives $b_0=0.426, b_1=0.004$, med `4.9%`; median-poly check without `env_lo/hi` gives $\beta=0.398$, med `3.54%`). Individual anchor errors: `s40WH07` `LS180` $+4.6\%$, `SFHo` $+7.5\%$, `SRO` $+17.4\%$ (WH6 Eq. 9 scatter), `DD2` $+2.1\%$; `u75WHW02` `s_M` $-5.4\%/+3.6\%$, `s_P` $-1.3\%/-11.1\%$; `s50WH07` `s_M` $-3.2\%/+11.0\%$, `s_P` $+7.4\%/+4.4\%$.

Post-revival competition (above the low-$\xi$ Ch 4 regime): **Ch 3** if $t_{\rm BH}^{\rm fail}\le t_{\rm rev}+\Delta t_{\rm abort}$ ($0.55\,\mathrm{s}$ baseline); **Ch 1** if $t_{\rm BH}^{\rm BHSN}=t_{\rm rev}+(t_{\rm BH}^{\rm fail}-t_{\rm rev})/\eta_{\rm acc}\le t_{\max}$ ($t_{\rm rev}=0.30\,\mathrm{s}$, $\eta_{\rm acc}=0.23$, $t_{\max}=5.0\,\mathrm{s}$ $\Rightarrow t_{\rm fail}=1.381\,\mathrm{s}$); else **NS or Ch 2** (Ch 2 vs NS decided by cold $M_{\rm grav}^{\max}(0;\mathrm{EOS})$).

**Verification checks:** exact failed-SN limit ($\eta_{\rm acc}=1, t_{\rm rev}=\Delta t_{\rm abort}=0, t_{\max}=10^6$): `max rel diff = 0.00e+00`; root-finder grid convergence (`SFHo, xi=0.544`, `n_scan=120/240/480/960`): `s_cross = 4.2385286 -> 4.2385283`, `M_cross = 2.3187720 -> 2.3187722` ($<10^{-7}$).

### 4.2 Blind Out-of-Sample Tests (Zero EOS or $\beta$ Retuning)
- **`SRO 0.95` ($\xi_{2.5}=0.75$, `SRO`):** $t_{\rm fail}=0.579\,\mathrm{s}$ (S18) / $0.546\,\mathrm{s}$ (WH6) vs 2D `0.62 s` (`0.50 s` at $2\times$ res) and 3D `~1.0 s` (`fig1a`).
- **`Burrows+2025` `m100` (`Ch 3`, $\xi_{2.5}=0.81$, `SFHo`):** $t_{\rm fail}=0.352\,\mathrm{s}$ vs obs `0.442 s` ($-20.4\%$, cleanly inside Ch 3 $<0.55\,\mathrm{s}$; `fig1b`).
- **`Burrows+2025` `Ch 1` implied $\eta_{\rm acc}$ ($t_{\rm rev}=0.30\,\mathrm{s}$):** `m40` $\eta=0.241$, `m19.56` $\eta=0.163$. **`EA26` rank-endpoint implied $t_{\rm fail}/t_{\rm BH}$** (`15` resolved Fig. 5 dots vs `18` sorted $t_{\rm fail}$ values): fastest `0.68`, slowest `0.22` (note rank-endpoint pairing assumption).
- **Leave-one-suite-out $\eta_{\rm acc}$ transfer (with full confusion counts & baselines):**
  - `B25 -> EA26` ($\eta_{\rm acc}=0.202$): at $t_{\max}=5\,\mathrm{s}$, **`19/22` (`86.4%`; `TP=18, FP=3, TN=1, FN=0`, maj-class baseline `18/22 = 81.8%`)**; at $EA26$'s `2 s` stop time (`t_max=2 s`), **`12/22` (`TP=8, FP=0, TN=4, FN=10`)** — underscoring the stop-time sensitivity.
  - `EA26 -> B25` excl. Ch 4 ($\eta_{\rm acc}=0.319$): at $t_{\max}=5\,\mathrm{s}$, **`17/19` (`89.5%`; `TP=3, FP=2, TN=14, FN=0`, maj-class baseline `16/19 = 84.2%`)**.

### 4.3 Multi-EOS Boundary Shifts ($\Delta\xi_{2.5}$, $\Delta M_{\rm CO}$ relative to `SFHo`)
Updated solar-$Z$ empirical conversion (`EA26` + `Maltsev+2025`, $n=23$): $M_{\rm CO}=34.17\,\xi_{2.5}-5.22\,M_\odot$ (**$R^2=0.441$, RMS $=4.52\,M_\odot$** — quote $\Delta M_{\rm CO}$ strictly as rough linear-scaling estimates!). All 22 EOSs in `channel_model_results.json` (`fig2a–b`):

| EOS | $\xi_{\rm Ch3}$ ($\Delta\xi$ vs `SFHo`) | $\Delta M_{\rm CO}^{\rm Ch3}$ [$M_\odot$] | $\xi_{\rm Ch1}$ ($\Delta\xi$ vs `SFHo`) | $\Delta M_{\rm CO}^{\rm Ch1}$ [$M_\odot$] | Ch 2 $M_{\max}(0)$ ($\Delta M_0$) [$M_\odot$] |
|---|---:|---:|---:|---:|---:|
| `sM m*=0.55`\* | 0.973 (**+0.370**) | +12.64 | 0.526 (**+0.188**) | +6.44 | 2.199 (+0.134) |
| `sM m*=0.75` | 0.775 (+0.172) | +5.89 | 0.440 (+0.103) | +3.51 | 2.205 (+0.140) |
| `sM m*=0.95` | 0.580 (**−0.023**) | −0.78 | 0.350 (**+0.013**) | +0.43 | 2.208 (+0.143) |
| `sP P=100` | 0.766 (+0.164) | +5.59 | 0.427 (+0.090) | +3.06 | 2.082 (**+0.017**) |
| `sP P=150` | 0.783 (+0.180) | +6.15 | 0.455 (+0.118) | +4.03 | 2.299 (**+0.234**) |
| `LS180` | 0.466 (−0.137) | −4.67 | 0.215 (−0.122) | −4.16 | 1.846 (−0.218) |
| `LS220` | 0.512 (−0.090) | −3.08 | 0.291 (−0.046) | −1.57 | 2.051 (−0.014) |
| **`SFHo` (ref)** | **0.603 (0.000)** | 0.00 | **0.337 (0.000)** | 0.00 | **2.065 (0.000)** |
| `SRO` | 0.774 (+0.171) | +5.85 | 0.442 (+0.105) | +3.58 | 2.208 (+0.143) |
| `DD2` | 0.791 (+0.188) | +6.42 | 0.476 (+0.139) | +4.74 | 2.428 (+0.363) |
| `BHB_Lphi` | 0.652 (+0.049) | +1.67 | 0.352 (+0.015) | +0.52 | 2.111 (+0.046) |
| `FSU_Gold` | 0.699 (+0.097) | +3.30 | 0.334 (−0.003) | −0.11 | 1.740 (−0.325) |
| `H_Shen` | 0.817 (+0.215) | +7.34 | 0.471 (+0.134) | +4.58 | 2.215 (+0.150) |
| `H_Shen_Lambda` | 0.655 (+0.052) | +1.79 | 0.334 (−0.003) | −0.10 | 1.756 (−0.309) |
| `Togashi` | 0.668 (+0.065) | +2.22 | 0.396 (+0.059) | +2.02 | 2.230 (+0.165) |
| `APR` | 0.749 (+0.147) | +5.01 | 0.397 (+0.059) | +2.03 | 2.203 (+0.138) |
| `LS375` | 0.776 (+0.174) | +5.93 | 0.535 (+0.198) | +6.77 | 2.719 (+0.654) |

*\*`sM m*=0.55` Ch 3 is doubly extrapolated ($\xi=0.973 > u75\ 0.879$ and $s=4.46 > s_{\max}=4.40$).*

**13-case parameter sensitivity sweep** (`fig2c`): `s_M` Ch 3 (`+0.393`, `[+0.260, +0.550]`), `DD2-LS180` Ch 3 (`+0.325`, `[+0.224, +0.482]`) & Ch 1 (`+0.261`, `[+0.175, +0.339]`), `DD2-LS220` Ch 3 (`+0.278`, `[+0.194, +0.361]`) & Ch 1 (`+0.185`, `[+0.129, +0.247]`), and `SRO-SFHo` Ch 3 (`+0.171`, `[+0.114, +0.236]`) stay strictly above the `0.110` cross-suite cut span across all 13 cases; `s_M` Ch 1 (`+0.176`, `[+0.080, +0.330]`), `SRO-SFHo` Ch 1 (`+0.105`, `[+0.069, +0.152]`), and `s_P` (`+0.016/+0.028`) do not.

---

## 5. Sub-question 2 — Cross-Code Discordance & Misclassification Audit (`discordance_audit.py`)

- **`Maltsev+2025` Table 2 + Eq. (6) on its own 29 3D models:** **`25/29 = 86.2%`** (misses: `z40, z85, m39, s14`; Pop III `4/6`, solar-$Z$ `14/15`). On the 27 with $\xi_{2.5}$, `OO11 (>0.45)` gives `23/27 (85.2%)`, `xi<=0.38` gives `24/27 (88.9%)`.
- **Channel confusion (`fig3a`):**
  - **`EA26` (23 2D `SFHo`, all 23 revive shocks, 18 BHSNe):** `OO11 > 0.45`: **`15/18` (83.3%)**; `Maltsev > 0.38 / 0.314`: **`18/18` (100%)**; `> 0.544`: **`8/18` (44.4%)**; **`M_CO > 5.6`: `15/18` (83.3%)** (`20, 20.47, 21.59` have `M_CO = 4.95, 4.89, 5.33 < 5.6`); `M_CO > 16.2`: **`6/18` (33.3%)**.
  - **`Burrows+2025` (21 3D `SFHo`):** `Maltsev > 0.38 / 0.314` misclassifies `2/2` Ch 1 (`19.56, 40`) as non-exploding (`OO11`: `1/2`, `>0.544`: `0/2`), and **every rule misses `2/2` Ch 4 (`12.25, 14`) and `1/1` Ch 2 (`23`)**.
- **Leave-one-suite-out $\xi_{2.5}$ BH-vs-NS transfer:** Hold out `Maltsev25` (`cut=0.421`): `85.2%` (`self=0.365`); `Burrows25` (`0.365`): `85.7%` (`self=0.311`); `EA26` (`0.365`): `86.4%` (`self=0.421`). **Cross-suite self-cut span $=0.110$**.
- **`Warren_2020` `FLASH+STIR` (200 progs each on disk):** `a1.23`: `64/200 (32.0%)` failed; `a1.25`: `50/200 (25.0%)`; `a1.27`: `24/200 (12.0%)` (**`−20.0 pp`** across $\Delta\alpha_{\rm MLT}=0.04$).
- **Documented flips (`discordance_audit_results.json`):** `s40WH07` (`Fornax 3D SFHo` Ch 1 vs `Vertex 3D LS220` Ch 4; EOS + code differ); `SRO 0.95` (`2D 0.62 s` [`0.50 s` $2\times$ res] vs `3D ~1.0 s`, **`+61%`** vs `s40WH07` `SFHo→SRO` `+28%` / `LS180→DD2` `+78%`); `Nakamura+2015` 2D `LS220` vs `VB23` 2D `SFHo`; `Monash` `s14` (failed, $\xi=0.112$) vs `s14.07` (SN, $\xi=0.130$); solar-$Z$ `M=20` **progenitor-set difference**: `Sukhbold+2018` (`EA26` `M/10`, $\xi=0.428$, Ch 1 $M_{\rm BH}=2.78\,M_\odot$; note `2605.01405` §II.3 shows `M/1` and `M/10` *overlap* near $20\,M_\odot$ with `19.51, 20.47, 21.59` `M/1` all at $\xi=0.404$–$0.460$) vs `Sukhbold+2016` (`Burrows+2025`, $\xi=0.28$, NS $M_G=1.865\,M_\odot$, **$\Delta\xi_{2.5}=+0.148$**).

---

## 6. Weakest Steps and Limitations
1. **Digitized inputs** from `2605.01405` and `2001.10434` figures (`15/18` resolved Fig. 5 dots, `M=60` Fig. 12 BH occluded behind He, `u40WHW02` excluded from the 5-track surface, `sM m*=0.55` Ch 3 doubly extrapolated to $\xi=0.973, s=4.46$).
2. **Tiny 3D Ch 2–4 samples** (`Ch 1: 2, Ch 2: 1, Ch 3: 1, Ch 4: 2`), global scalar $\eta_{\rm acc}$, and LOSO `eta_acc` beating majority-class baselines by only `+1` model on both suites (`19/22 vs 18/22`, `17/19 vs 16/19`; `12/22` at `t_max=2 s`).
3. **Large $M_{\rm CO}$–$\xi_{2.5}$ scatter** (`R^2=0.441, RMS=4.52 M_sun`), non-rotating progenitors only, and Pop III / stripped-star breakdown not modeled separately in `channel_model.py`.
4. **No direct hydro simulation** of Ch 4 shock revival failure, and $s_M$ vs $s_P$ become comparable at low-entropy late fallback ($s\approx 2.6$: `1.5×` median / `1.2×` env).

---

## 7. Files and Reproduction (~59 s on 2 CPU cores)
- Scripts: `work/PC-012791/{digitize_all,clean_eos_and_tracks,channel_model,discordance_audit,make_figures}.py`.
- Data/figs: `work/PC-012791/{catalog_outcomes,eos_mmax_curves,eos_clean,channel_model_results,discordance_audit_results}.json`, `fig1_calibration_and_blind.png` .. `fig3_discordance_audit.png`.
```bash
OMP_NUM_THREADS=2 python3 work/PC-012791/digitize_all.py
OMP_NUM_THREADS=2 python3 work/PC-012791/clean_eos_and_tracks.py
OMP_NUM_THREADS=2 python3 work/PC-012791/channel_model.py
OMP_NUM_THREADS=2 python3 work/PC-012791/discordance_audit.py
OMP_NUM_THREADS=2 python3 work/PC-012791/make_figures.py
```

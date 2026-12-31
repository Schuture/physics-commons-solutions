# PC-012976: Non-Orographic Gravity-Wave Updrafts and the Heterogeneous–Homogeneous Freezing Competition in Cirrus

## 1. Summary of Finding and Scope

Using a validated, single-core compiled Lagrangian cirrus parcel microphysics model ([cirrus_parcel.c](cirrus_parcel.c), using **two strictly separate fixed log-radius moving-center bin pools**, `N_R=160` per origin spanning `10 nm–500 μm`) coupled to an 11-regime spherical-area-weighted global climatology calibrated to Beer et al. (2022, 2024) INP species and Stratéole-2-constrained stochastic gravity-wave (GW) vertical-wind forcing (Kärcher, 2026), we quantify at parcel level how missing non-orographic GWs shift the heterogeneous–homogeneous freezing competition, cirrus ice crystal number concentration ($N_i$), and wave-driven cirrus occurrence probability relative to an EMAC–MADE3-like weak-updraft baseline.

**Scope statement (critical):** This is a **Lagrangian parcel/column microphysics ensemble**, **not** a fully interactive 3D global climate model (GCM). It does not simulate interactive 3D water-vapor transport, dynamic feedbacks, overlapping lower-cloud adjustments, convective anvil detrainment, or pre-existing ice advected from adjacent grid boxes. **All offline global INP–cirrus radiative-forcing estimates and forcing-sign statements have been withdrawn** because neither Beer et al. (2024) `f_hom` lookup mappings nor an independent two-stream radiative transfer kernel passes the constant-updraft Beer et al. (2024) Fig. 7 ERF benchmark (Section 5). We therefore report a **partial** resolution strictly limited to validated parcel-level freezing partition, ice crystal number, and cirrus occurrence mechanisms, **leaving global INP–cirrus radiative forcing and interactive 3D GCM feedbacks open**.

### Headline Quantitative Results (Fixed Moving-Center Bins, `N_R=160`)

1. **Global shift in freezing partition and $N_i$ — distinguishing global crystal share from area-averaged per-regime $f_{\rm hom}$ (11-regime area-weighted; [study_results.json](data/study_results.json) `n_a=200, n_b=250, n_occ=200`, [matched_tau.json](data/matched_tau.json) `n_ens=250`, central Beer et al. 2024 INP $f_{\rm act}$):**
   - **Number-weighted global homogeneous fraction (global share of ice crystals formed homogeneously, $\sum_r A_r N_{{\rm hom},r} / \sum_r A_r N_{{\rm tot},r}$):** Already **`0.956` (~0.96)** in the EMAC-like baseline (`ref_EMAC`), because the 3 orographic regimes (`9.8%` of global area) produce **`98.9%`** of baseline global ice crystals (`42.9` of `43.4 L^-1`), almost all homogeneously (`f_hom = 0.925–0.991`). Adding non-orographic GWs at central amplitudes increases this global crystal share modestly to **`0.986–0.997` (~0.99)** (`0.965–0.997` across low–high amplitude bounds).
   - **Area-weighted average of per-regime homogeneous fractions ($\sum_r A_r f_{{\rm hom},r}$):** Rises from **`0.094 ± 0.001`** in `ref_EMAC` — where **100% of that `0.094` (`0.0938` of `0.0938`) comes from the 3 orographic regimes (`TR_orog` `0.0337`, `SH_orog` `0.0278`, `NH_orog` `0.0324`) and all 8 non-orographic regimes (`90.2%` of global area) have $f_{\rm hom} = 0.000$** — to **`0.373–0.780`** across central wave models (non-orographic area contribution rising from `0.000` to `0.277–0.685`). This metric measures the geographic expansion of homogeneous freezing across non-orographic regimes rather than a large shift in the global share of crystals formed homogeneously ([fig4_global_summary_and_benchmark.png](figures/fig4_global_summary_and_benchmark.png)a).
   - **Global area-mean $N_i$, INP quenching, and full 14-configuration breakdown** (adding Stratéole-2 TTL background $\sigma_w=12$ cm s$^{-1}$, near-convection TTL $25$ cm s$^{-1}$, oceanic storm tracks $18$ cm s$^{-1}$, quiescent tropical UT $9$ cm s$^{-1}$, polar $12$ cm s$^{-1}$ in quadrature with baseline; global MC SEs propagated across regimes):

| Configuration | Area-mean $f_{\rm hom} \pm \text{SE}$ (`orog` + `non-orog`) | Number-wtd global $f_{\rm hom}$ | Global mean $N_i$ [L$^{-1}$] (INP / pure HOM) | Global INP $N_i$ change | Orographic share of global $N_i$ |
|---|---:|---:|---:|---:|---:|
| `ref_EMAC` (baseline) | `0.094 ± 0.001` (`0.094` + `0.000`) | `0.956` | `43.4` / `74.7` | `-41.9%` | `98.9%` |
| `ref_EMAC_sig5` ($\ge 5$ cm s$^{-1}$) | `0.231 ± 0.046` (`0.094` + `0.137`) | `0.931` | `42.5` / `78.2` | `-45.6%` | `95.0%` |
| `nGW_KP19_lo` (low amp.) | `0.159 ± 0.005` (`0.095` + `0.065`) | `0.965` | `92.2` / `127.2` | `-27.5%` | `64.2%` |
| `nGW_KP19_mid` ($\tau_{\rm int}=0.5\,t_a$) | `0.373 ± 0.050` (`0.095` + `0.277`) | `0.986` | `334.0` / `474.4` | `-29.6%` | `23.3%` |
| `nGW_OU30_mid` (Gaussian, $\tau_{\rm int}=t_a$) | `0.521 ± 0.026` (`0.090` + `0.431`) | `0.988` | `443.7` / `568.9` | `-22.0%` | `7.0%` |
| `nGW_Nfilt_mid` (4th-order LPF at $N$) | `0.562 ± 0.058` (`0.093` + `0.469`) | `0.987` | `386.0` / `494.7` | `-22.0%` | `13.2%` |
| `nGW_FL21_mid` (Lap. SDE, $\tau_{\rm int}=t_a$) | `0.657 ± 0.031` (`0.097` + `0.560`) | `0.995` | `778.9` / `815.7` | `-4.5%` | `11.6%` |
| `nGW_Burst_mid` (Markov bursts) | `0.692 ± 0.053` (`0.098` + `0.594`) | `0.997` | `1139.5` / `1290.5` | `-11.7%` | `26.8%` |
| `nGW_KP19_2ta` (matched $\tau_{\rm int}=t_a$) | `0.780 ± 0.088` (`0.095` + `0.685`) | `0.992` | `741.8` / `824.9` | `-10.1%` | `9.6%` |
| `nGW_KP19_noAmSu` (no cryst. AmSu) | `0.578 ± 0.075` (`0.097` + `0.481`) | `0.995` | `419.2` / `474.4` | `-11.6%` | `24.0%` |
| `nGW_KP19_onset` (Beer onset $f_{\rm act}$) | `0.581 ± 0.075` (`0.097` + `0.484`) | `0.996` | `431.0` / `474.4` | `-9.1%` | `24.3%` |
| `nGW_FL21_lo` (low amp.) | `0.297 ± 0.062` (`0.096` + `0.201`) | `0.988` | `223.0` / `267.5` | `-16.6%` | `27.2%` |
| `nGW_KP19_hi` (high amp.) | `0.630 ± 0.033` (`0.096` + `0.533`) | `0.994` | `1120.9` / `1300.0` | `-13.8%` | `11.8%` |
| `nGW_FL21_hi` (high amp.) | `0.926 ± 0.071` (`0.097` + `0.828`) | `0.997` | `2323.6` / `2559.8` | `-9.2%` | `7.3%` |

   - Across central wave models, global area-mean $N_i$ increases **`7.7–26.3×`** (`43.4 -> 334.0–1139.5 L^-1`; `92.2–2323.6 L^-1` across low–high amplitude bounds), the orographic share of global $N_i$ drops from **`98.9%`** to **`7.0–26.8%`**, and global INP crystal-number quenching relative to the pure-HOM twin weakens from **`-41.9%`** (`ref_EMAC`) to **`-4.5% to -29.6%`** ([fig3_global_regimes.png](figures/fig3_global_regimes.png), [fig4_global_summary_and_benchmark.png](figures/fig4_global_summary_and_benchmark.png)b).

2. **Matched-$\tau_{\rm int}$ separation of GW properties ($T=215$ K, $P=250$ hPa, $\tau_{\rm int}\approx 150$ s, $\text{INP}=21.3\text{ L}^{-1}$, `n_ens=250`, [matched_tau.json](data/matched_tau.json), [fig6_matched_tau_and_hetero.png](figures/fig6_matched_tau_and_hetero.png)a–b):**
   - **PDF tail shape (Gaussian $\to$ Laplacian at matched $\sigma_w=20$ cm s$^{-1}$ and $\tau_{\rm int}\approx 150$ s):** `OU30` ($f_{\rm hom}=0.404$, $N_i=15.3\text{ L}^{-1}$) $\to$ `Nfilt_Lap` ($0.951$, $200.8\text{ L}^{-1}$), `KP19(2t_a)` ($0.959$, $260.2\text{ L}^{-1}$), `FL21` ($0.966$, $232.2\text{ L}^{-1}$): a **2.4× jump in $f_{\rm hom}$** and **13–17× jump in $N_i$** from exponential tails alone (at $\sigma_w=16$ cm s$^{-1}$: `OU30` $0.000$ vs `Nfilt` $0.453$, `KP19` $0.827$, `FL21` $0.916$).
   - **Wave-packet intermittency:** `MarkovBurst` ($\kappa_{\rm ex,theo}=36.9$) jumps to $f_{\rm hom}=0.890$ ($N_i=18.9\text{ L}^{-1}$) already at $\sigma_w=8$ cm s$^{-1}$ and $0.995$ ($1711.8\text{ L}^{-1}$) at $20$ cm s$^{-1}$. `StretchedExp` ($\beta=0.7$, $\kappa_{\rm ex,theo}=8.1$) reaches $0.362$ at $12$ cm s$^{-1}$ and $0.979$ ($415.3\text{ L}^{-1}$) at $20$ cm s$^{-1}$.
   - **High-frequency cutoff at $N$:** `Nfilt_Lap` suppresses onset at $12$–$16$ cm s$^{-1}$ relative to `FL21`/`KP19(2t_a)` ($0.000/0.453$ vs $0.781/0.916$ and $0.000/0.827$), then all three Laplacians converge at $20$ cm s$^{-1}$ ($0.951\text{–}0.966$).
   - **Integral correlation time trap:** Comparing `KP19` and `OU30`/`FL21` at equal parameter $t_a$ conflates $\tau_{\rm int}=0.5\,t_a$ vs $1.0\,t_a$ (factor-of-2 difference in diffusive temperature variance).

3. **TTL competition and quenching ($T=192$ K, $P=100$ hPa, Stratéole-2 $\sigma_w=12$ cm s$^{-1}$, `n_a=200`, [fig2_competition_mechanisms.png](figures/fig2_competition_mechanisms.png)d):**
   - Adding Stratéole-2 GWs flips `TTL_bg` from $f_{\rm hom}=0.000$ (`EMAC_ref`) to $0.958$ (`KP19`), $0.057$ (`Nfilt`), $0.992$ (`OU30`), and $0.999$ (`Burst`), and `TTL_conv` ($25$ cm s$^{-1}$) to $0.999$.
   - Even when homogeneous freezing dominates, tropical INPs ($5.1\text{ L}^{-1}$) reduce mean TTL $N_i$ by **7.1%** (`KP19`: $36.9\to 34.3\text{ L}^{-1}$), **33.8%** (`TTL_conv`: $3000.5\to 1987.4\text{ L}^{-1}$), **44.8%** (`Burst`: $1546.8\to 854.4\text{ L}^{-1}$), **48.4%** (`OU30`: $494.6\to 255.1\text{ L}^{-1}$), and **93.8%** (`Nfilt`: $24.8\to 1.5\text{ L}^{-1}$).
   - High-sample TTL INP sweep ([ttl_inp_1000.json](data/ttl_inp_1000.json), $n_{\rm ens}=1000$, `seed=3000`, superseding `seed=3100`/`n=200` in `study_results.json` which missed the rare `KP19` hom tail): $f_{\rm hom}=1.000\to 0.998\text{ }(1.02\text{ L}^{-1})\to 0.987\text{ }(5.1)\to 0.966\text{ }(10.2)\to 0.331\pm 0.218\text{ }(25.5)\to 0.000\text{ }(51.0\text{ L}^{-1})$, with mean $N_i$ dropping from $139.7\text{ L}^{-1}$ ($0$ INP) to a minimum of $10.6\text{ L}^{-1}$ ($25.5\text{ L}^{-1}$) before ticking up to $13.4\text{ L}^{-1}$ ($51.0\text{ L}^{-1}$).

4. **Cirrus occurrence probability (4 h weak-lift run, $w_{\rm bg}=0.2$ cm s$^{-1}$, $S_i(0)=1.10$, `n_occ=200`, [fig3_global_regimes.png](figures/fig3_global_regimes.png)c):**
   - Global area-weighted cirrus occurrence ($\text{IWC}_{\rm peak}>0.5\text{ mg kg}^{-1}$) increases **$2.22\times$** with INPs (`0.234 -> 0.519`; `cirrus_frac` `0.104 -> 0.257`) and **$2.01\times$** for pure HOM (`0.064 -> 0.129`; `0.032 -> 0.055`), led by `TTL_bg` (`0.010 -> 0.155`), `SH_storm` (`0.065 -> 0.680`), `NH_storm` (`0.180 -> 0.715`), and `NH_polar` (`0.255 -> 0.550`). In `TR_orog`, INPs slightly reduce occurrence (`0.760 -> 0.720`) via sedimentation thinning; in `TTL_conv`, pure HOM exceeds INP (`0.300` vs `0.250`).
   - **Cross-wave-model occurrence check ([robustness_checks.json](data/robustness_checks.json), `n_occ=150`, kinetic droplets):** Across all tested wave models at central amplitudes, 4 h occurrence with INPs more than doubles relative to baseline (`0.180` -> `0.557` `KP19_mid`, `0.540` `OU30_mid`, `0.551` `Nfilt_mid`, and `0.399` `Burst_mid`; `0.459–0.653` for `KP19 lo/hi`; pure HOM `0.055 -> 0.104–0.175`, `0.099–0.300` `KP19 lo/hi`). Strongly intermittent wave packets (`MarkovBurst`) produce lower occurrence (`0.399`) than variance-spread models (`0.540–0.557`) because 95% of time is quiescent, while concentrating higher $N_i$ into the minority of burst parcels.

5. **Spatial INP heterogeneity & uncertain AmSu ([beer_reconcile.json](data/beer_reconcile.json), `n_samp=150`, [fig6_matched_tau_and_hetero.png](figures/fig6_matched_tau_and_hetero.png)c):**
   - Sampling INPs from Beer et al. (2022, Fig. 6a) lognormal + phase-intermittent distributions ($\sigma_{\ln}=1.8$, 45% zero crystalline AmSu, 65% zero glPOM) converts the sharp uniform-INP constant-$w$ step (`0.000/0.000/0.000/0.734/0.990`) into a smoother curve (`ev`: `0.000/0.216/0.629/0.854/0.969`; `nw`: `0.000/0.532/0.844/0.966/0.991`). **Magnitude caveat:** `ev` still exceeds Beer et al. Fig. 7g (exact vector values `0.002/0.085/0.093/0.257/0.621`) by **$2.5\text{–}6.8\times$** at $w=5\text{–}20$ cm s$^{-1}$ ($1.6\times$ at $50$ cm s$^{-1}$), matching onset smoothness rather than absolute magnitude.
   - Under `KP19_mid` storm tracks with heterogeneous INPs, **`SH_storm` flips number-weighted `f_hom_nw` from $0.000$ (uniform) to $0.930$ ($N_i: 0.1\to 39.9\text{ L}^{-1}$), while event-mean `f_hom_ev` is only $0.018$** (rare low-INP bursts dominate crystal count); polluted `NH_storm` reaches `f_hom_nw=0.072`, `f_hom_ev=0.008` ($N_i: 1.1\to 8.4\text{ L}^{-1}$). Extending Beer et al. (2022) spatial-INP heterogeneity across all 11 global regimes ([robustness_checks.json](data/robustness_checks.json), `n_samp=200`) preserves the high number-weighted global crystal share (`0.965` `ref_EMAC` $\to$ `0.988` `KP19_mid`, `0.991` `OU30_mid`) and `7.0–9.7×` global $N_i$ amplification (`53.8 -> 378.7` and `523.9 L^-1`), while raising the area average of per-regime number-weighted $f_{\rm hom}$ even further (`0.095 [100% orographic] -> 0.709` `KP19_mid`, `0.612` `OU30_mid`; event-mean area average `0.035 -> 0.054–0.074`).
   - Globally, removing crystalline AmSu (`nGW_KP19_noAmSu`) or using Beer's onset $f_{\rm act}$ (`nGW_KP19_onset`) flips `SH_storm` (`0.000->0.828/0.836`), `SH_polar` (`0.000->0.996`), and `NH_polar` (`0.000->0.921/0.943`), raising global area-mean $f_{\rm hom}$ from `0.373` to `0.578–0.581` (number-weighted `0.995–0.996`) and global mean $N_i$ from `334.0` to `419.2–431.0 L^-1`.

---

## 2. Literature Verification and Why the Problem Remains Open

| Paper | Access Status | Key Relevance / Gap vs PC-012976 |
|---|---|---|
| Beer, Hendricks & Righi (2024), *ACP* 24, 3217–3240 | **Full text + supplement + vector Fig. 7/8 PDFs opened** | EMAC–MADE3 (T42L41, 2001–2010), 4 INP species / 5 modes (Table 1). Updraft lacks non-orographic GWs. Published GCM ERF: $-28\pm 22$ (onset), $-55\pm 31$ (central); const-$w=1,5,10,20,50$ cm s$^{-1}$ exact Fig. 7 bars: $-42.2,-6.1,-31.2,-212.9,-340.3$ mW m$^{-2}$ (minor caption "400 hPa" vs Fig. 7f–i panel title "600 hPa" discrepancy). |
| Beer, Hendricks & Righi (2022), *ACP* 22, 15887–15907 | **Full text opened** | Global INP climatology (T63L31, $1$–$200\text{ L}^{-1}$, Fig. 6a PDFs, phase-zero fractions 44–49% AmSu, up to 77% glPOM). |
| Kärcher (2026), *ACP* 26, 16805–16820 | **Full text opened** | Stratéole-2 TTL SPB data ($\sigma_w=12$ cm s$^{-1}$, $t_a=2.25$ min, $N=0.0233$ rad s$^{-1}$, $0.1\%>1$ m s$^{-1}$, max $8.78$ m s$^{-1}$). **Homogeneous freezing only.** |
| Kosareva et al. (2025), *GMD* 18, 6117–6133 | **Full text opened (pp. 1–4)** | Asymptotic + empirical homogeneous nucleation parameterization; no INPs or INP–cirrus RF. |
| Lyu, Liu & Kärcher (2025), *ACP* 25, 15369–15388 | **Full text opened** | CAM6 comparing K22 vs LP05 with *orographic* GWs only; no non-orographic GWs or INP–cirrus RF. |
| Noble et al. (2026), *ACP* 26, 7607–7630 | **Full text opened** | 3–5 km global models vs AIRS GW climatology; no cirrus microphysics. |
| Corcos et al. (2023), *ACP* 23, 6923–6939 | **Full text opened** | TTL multiscale wave–ice model; no INP–cirrus RF. |
| Yook et al. (2025), *JAMES* 17; Jensen, Corcos & Kärcher (2026), *JGR* 131; Kosareva et al. (EGU25/EGU26); Podglajen et al. (2016); Corcos et al. (2021); Barahona et al. (2017) | Abstract/search summary only | Homogeneous-only GW impacts or $w'$ PDF climatology; none quantify global INP–cirrus competition or INP–cirrus forcing with non-orographic GWs. |

Data access note: Zenodo API records (`10276710`, `22662438`) returned HTTP 403 anti-bot responses and were not bypassed. Stratéole-2 parameters come directly from the opened full text of Kärcher (2026); Beer et al. (2024) Fig. 7 and Fig. 8 reference benchmarks (`data/beer2024_fig8_digitized.json`) are extracted directly from the open-access Copernicus high-resolution vector PDFs (`https://acp.copernicus.org/articles/24/3217/2024/acp-24-3217-2024-f0{7,8}-high-res.pdf`).

---

## 3. Model Equations, Fixed-Bin Design, and Validation

Implemented in [cirrus_parcel.c](cirrus_parcel.c) (compiled with `gcc -O3 -shared -fPIC -Wall -Wextra -Wno-unused-function -o libcirrus.so cirrus_parcel.c -lm`):

- **Two separate fixed log-radius moving-center bin pools:** `cirrus_parcel.c` maintains strictly separate `HOM` (`0`) and `HET` (`1`) fixed log-radius moving-center bin pools (`MAX_NR=640`, default `N_R=160` per origin spanning `10 nm–500 μm`, `dlnr≈0.068`, `O(1)` insertion and moving-center relocation strictly within each pool), avoiding cohort slot starvation and cross-origin merge bias.
- **Independent pure-Python unmerged reference check ([verify_unmerged_ref.py](verify_unmerged_ref.py), [unmerged_ref_check.json](data/unmerged_ref_check.json)):**
  - `192 K, 100 hPa, Si0=1.50, n_dbin=1, lh=0, w=0.12 m/s`, equilibrium droplets (`dt=1.0/0.5/0.25/0.1 s`): `4.002 / 3.619 / 3.439 / 3.333 cm^-3` vs unmerged pure-Python solver (`356–3325` unmerged cohorts): `4.006 / 3.625 / 3.444 / 3.339 cm^-3` (parity within `0.08–0.20%`, mass err `<= 7.2e-15`).
  - Kinetic droplets (`dt=1.0/0.5/0.25/0.1 s`): `4.136 / 3.734 / 3.545 / 3.434 cm^-3` vs unmerged pure-Python `4.139 / 3.740 / 3.551 / 3.441 cm^-3` (parity within `0.08–0.20%`, mass err `<= 1.1e-14`).
  - `NH_storm w=35 cm/s, dt=0.5 s` (`N_R=80/160/320/640`): `627.79 / 630.64 / 631.18 / 631.31 L^-1`.
  - `KL02 200 K, P=150 hPa, w=0.20 m/s`: `3.780 cm^-3`.
- **Validation ([validation.json](data/validation.json), [fig1_validation.png](figures/fig1_validation.png)):**
  - Mass conservation: max relative error `<=2.78e-14` across KL02 and K26 benchmarks.
  - Wave stats ($\sigma_w=0.12$ m s$^{-1}$): `OU30` `0.1225` ($\kappa_{\rm ex}=-0.01$), `KP19` `0.1212` ($\kappa_{\rm ex}=2.97$), `FL21` `0.1198` ($\kappa_{\rm ex}=3.46$), `N-filt_Lap` `0.1210` ($\kappa_{\rm ex}=2.49$).
  - KL02 log–log slopes ($w=5\text{–}50$ cm s$^{-1}$): `200 K: 1.81`, `210 K: 1.67`, `220 K: 1.58`, `230 K: 1.55`.
  - Kärcher (2026) TTL (`192 K, 100 hPa, dt=0.2 s, n_ens=1000`):

| Model | This Model Mean (SD) [Median] cm$^{-3}$ | Kärcher (2026) DICE Ref cm$^{-3}$ | $n_{\rm HFE}/1000$ |
|---|---:|---:|---:|
| `OU30` | 3.01 (4.00) [1.61] | 2.2 (2.4) | 670 |
| `FL21` | 4.19 (6.57) [0.64] | 3.0 (4.2) | 627 |
| `KP19` | 4.60 (8.15) [0.79] | 3.1 (4.5) | 708 |
| `N-filt_Lap` | 4.42 (7.25) [1.21] | SPB: 2.0 (3.6) [0.4] | 694 |

    *Offset note:* Fixed bins run **`~1.37–1.48×` higher in mean $N_i$** than DICE, while preserving the exact ordering (`KP19 > FL21 > OU30`), ratios (`KP19/OU30 = 1.53 vs 1.41`, `FL21/OU30 = 1.39 vs 1.36`), lower Laplacian medians, and extreme tails.
  - Beer (2024) uniform-INP const-$w$ (`1/5/10/20/50 cm/s`): global area-mean `f_hom = 0.000 / 0.000 / 0.081 / 0.788 / 0.993` (Beer Fig. 7g exact vector values `0.002 / 0.085 / 0.093 / 0.257 / 0.621`).

---

## 4. Numerical Convergence and Ablations ([convergence_hom.json](data/convergence_hom.json), [fig5_convergence.png](figures/fig5_convergence.png))

Active mixed het+hom test (`NH_storm`, $T=218$ K, $P=260$ hPa, $\text{INP}=28.8\text{ L}^{-1}$, const $w=35$ cm s$^{-1}$, `f_hom≈0.955`) plus stochastic `SH_polar KP19`:

| Parameter | Tested Sequence (relied $\to$ finer) | $N_{\rm hom}$ [L$^{-1}$] or $f_{\rm hom}\pm 1$ SE | Rel. diff vs finest at relied |
|---|---|---|---|
| $\Delta t$ (`w=35`) | $2.0, \mathbf{1.0\text{ (UT)}}, \mathbf{0.5\text{ (TTL)}}, 0.25, 0.125$ s | 782.24, **678.43**, **630.64**, 607.33, 595.74 | `N_hom` **13.9%** (UT), **5.9%** (TTL); `f_hom` **0.58%/0.26%**; `tau` **5.2%/2.2%** |
| $N_R$ (`w=35`) | $80, \mathbf{160}, 320, 640$ | 627.79, **630.64**, 631.18, 631.31 | **0.11%** |
| `n_dbin` (`w=35`) | $6, \mathbf{12}, 24, 48$ | 637.39, **630.64**, 629.41, 629.18 | **0.23%** |
| $N_{\rm ens}$ (`SH_polar`) | $100, \mathbf{250}, 500, 1000, 2000$ | $0.000, \mathbf{0.806\pm 0.403}, 0.701\pm 0.376, 0.731\pm 0.203, 0.687\pm 0.129$ | $0.119$ (`0.30 SE` vs 2000) |

- **Honest `dt` disclosure:** Explicit-Euler ice-nucleation stepping shows exact $O(\Delta t)$ halving (`103.8 -> 47.8 -> 23.3 -> 11.6 L^-1`). At the relied `dt=1.0 s` (`UT`), `f_hom` (`0.58%`) and `tau` (`5.2%`) are tight while strong-updraft `N_hom` is biased `+13.9%` high vs `0.125 s` (`+5.9%` at `0.5 s`); qualitative regimes and ratios are unaffected.
- **Suppressed-regime & transitional robustness checks ([convergence.json](data/convergence.json), [robustness_checks.json](data/robustness_checks.json)):** `NH_storm KP19` `n_ens=100..2000` converges `N_tot=6.8->8.0->7.3±0.3 L^-1`; TTL `dt=1.0/0.5/0.25 s` gives `f_hom=0.0033/0.0032/0.0032`. High-sample (`n_ens=1000`) checks across 8 high-SE transitional regimes confirm every regime's activation within `~1 SE` of `n_b=250` (`KP19_mid TTL_bg`: `0.982 ± 0.066`; `OU30_mid NH_storm/SH_polar`: `0.143 ± 0.073 / 0.836 ± 0.079`; `noAmSu SH_storm/NH_polar`: `0.984 ± 0.007 / 0.837 ± 0.226`; `KP19_2ta TR_UT/NH_storm/NH_polar`: `0.289 ± 0.197 / 0.760 ± 0.095 / 0.801 ± 0.096`, moderating `KP19_2ta` area-mean $f_{\rm hom}$ modestly from `0.780` to `~0.72`). Active stochastic timestep testing on `SH_storm OU30_mid` (`n_ens=250`, `dt=1.0/0.5/0.25 s`) gives `f_hom = 0.958/0.896/0.948` and `N_tot = 81.1/38.3/70.7 L^-1` (consistent within stochastic path-realization SE and the deterministic `+13.9%` `O(dt)` characterization).
- **Ablations (`w=35`):** `eq_drop` `625.61` vs `630.64` (`0.80%`); `no_lh` `656.36` (`+4.1%`); `r0=0.1/1.0 um` `631.65/629.17` (`0.23%`); `closed_dz0` `613.50`, `tau=0.820`, `merr=9.65e-15`.
- **Kurtosis labeling (`fig6a–b`):** Theoretical excess kurtosis values (`OU30: 0.0`, `KP19: 3.0`, `FL21: 3.0` [emp `3.46`], `StrExp_b0.7: 8.1` [emp `7.69`], `Burst: 36.9`).

---

## 5. Why Global INP–Cirrus Radiative Forcing Remains Open (Constant-Updraft Benchmark Failure and Limitations)

We tested whether offline radiative-forcing mappings from parcel-model outputs can recover Beer et al. (2024) Fig. 7's five prescribed constant-updraft global ERF values (`w = 1, 5, 10, 20, 50 cm s^-1`, exact vector-extracted target `ERF_all = -42.16, -6.12, -31.23, -212.85, -340.28 mW m^-2`). All non-tautological offline mappings fail this benchmark by **`110–656 mW m^-2`** ([benchmark_forcing_failure.py](benchmark_forcing_failure.py), [forcing_benchmark_check.json](data/forcing_benchmark_check.json), [fig4_global_summary_and_benchmark.png](figures/fig4_global_summary_and_benchmark.png)c):

| Offline Constant-$w$ Benchmark Test | `1 cm/s` | `5 cm/s` | `10 cm/s` | `20 cm/s` | `50 cm/s` | `max\|err\|` [mW m$^{-2}$] |
|---|---:|---:|---:|---:|---:|---:|
| **Beer et al. (2024) Fig. 7 target `ERF_all`** | **-42.16** | **-6.12** | **-31.23** | **-212.85** | **-340.28** | — |
| `vec_3band f_hom` on `validation.json` (T42 Gauss wts) | `-42.15` | `-42.15` | `+2.18` | `-87.16` | `-340.29` | **125.7** |
| `vec_3band f_hom` on `validation.json` (`0.30/0.50/0.20`) | `-41.61` | `-41.61` | `+1.81` | `-103.00` | `-309.87` | **109.9** |
| `vec_3band f_hom` on 11-regime constant-$w$ | `-42.88` | `-42.00` | `-172.83` | `-286.44` | `-348.50` | **141.6** |
| `vec_5band` / `vec_6band` / `sig95_zero` / `fig7_global` (11-reg.) | `-43.5..-28.6` | `-44.1..-28.2` | `-203.7..-146.4` | `-319.3..-283.2` | `-359.3..-340.3` | **115.2–172.5** |
| `vec_3band f_hom` on hetero-INP `beer_reconcile` (`ev`) | `-42.88` | `-201.54` | `-347.42` | `-348.50` | `-348.50` | **316.2** |
| Offline two-stream RT on 11-regime constant-$w$ | `0.00` | `+121.33` | `-486.27` | `-868.79` | `-187.57` | **655.9** |

Why offline forcing mappings cannot pass this benchmark without circular fitting:
1. **Incompatible `f_hom` observables:** A single clear-air parcel (`S_i(0)=1.00`, zero pre-existing ice) transitions abruptly from `f_hom = 0.000` to `0.83–0.999` once $w$ crosses the local INP threshold (`area-mean f_hom = 0.000, 0.000, 0.502, 0.872, 0.986` in the 11-regime constant-$w$ runs), saturating Beer et al.'s zonal lookup knots (where 10-year 3D GCM `NH` `f_hom` reaches only `0.323` at `50 cm/s`) already at `10–20 cm/s`. Meanwhile, parcel `f_hom` is `0.000` at both `1` and `5 cm/s`, so no function of `f_hom` alone can even separate `-42.2` from `-6.1 mW m^-2`.
2. **Missing 3D GCM rapid adjustments and cloud-only `dCRE` failure:** Decomposing Beer et al. (2024) Fig. 7 into cloud-only radiative effect (`dCRE = ERF_all - SW_clr - LW_clr = -32.3, -85.2, -180.2, -345.5, -468.7 mW m^-2`) and clear-sky adjustment (`dClr = SW_clr + LW_clr = -9.8, +79.1, +149.0, +132.7, +128.4 mW m^-2`) exposes two independent failure modes: (a) offline two-stream RT fails even the monotonic cloud-only `dCRE` by **`523.3 mW m^-2`** (RMSE `313.1 mW m^-2`), because in Beer Fig. 7i 3D cirrus frequency decreases (`-7.3%` at `10 cm/s`, `-16.2%` at `20 cm/s`) via sedimentation and dehydration whereas 2 h fresh-parcel `cirrus_frac` increases at every speed (`+27.4%`, `+6.1%`); and (b) clear-sky LW water-vapor rapid adjustment (`LW_clr = -14.9, +74.6, +144.2, +132.4, +125.5 mW m^-2` in Fig. 7e) drives the non-monotonic `ERF_all` jump between `1` and `5 cm/s` and is absent from single-parcel models.
3. **Tautology of `w_rms` lookup:** Mapping `w_rms` directly onto Beer's `ERF(w)` curve reproduces constant-$w$ values by construction without testing parcel microphysics, and assigns identical forcing to wave models with equal $\sigma_w$ despite large differences in freezing partition and $N_i$.

Accordingly, **all offline global radiative-forcing estimates and forcing-sign statements have been withdrawn**, and quantifying the global INP–cirrus radiative forcing under non-orographic GWs remains open for an interactive 3D GCM.

### Key Limitations of the Retained Parcel-Level Results

1. **No interactive 3D GCM feedbacks:** No advected pre-existing ice, convective anvil detrainment, multi-level water-vapor redistribution, or cloud-lifetime feedbacks. Quantifying the pre-existing-ice caveat (`het_mode=3`, $S_c=1.05$, [robustness_checks.json](data/robustness_checks.json)) shows that `5–25 L^-1` of pre-existing ice cuts `TTL_192K` (`KP19`, $12$ cm s$^{-1}$) $f_{\rm hom}$ from `1.000` to `0.587` (`5 L^-1`), `0.355` (`10 L^-1`), and `0.000` (`25 L^-1`), and cuts `Midlat_215K` (`FL21`, $18$ cm s$^{-1}$) $N_{\rm hom}$ by `44–53%` (`222.1 -> 124.8/105.0 L^-1` at `10–25 L^-1`; `f_hom = 0.366` at `50 L^-1`).
2. **Observational uncertainty in non-TTL GW climatology:** Outside Stratéole-2 TTL balloon statistics, upper-tropospheric storm-track and polar $\sigma_w$, spectral cutoff, and wave-packet intermittency remain poorly constrained.
3. **INP phase, coating, and spatial heterogeneity:** Uniform-INP runs produce sharper onset thresholds than EMAC; even lognormal + phase-intermittent INP sampling (`beer_reconcile.json`) remains `2.5–6.8×` above Beer Fig. 7g `f_hom` at `5–20 cm/s`.
4. **Numerical and sampling errors:** Explicit-Euler nucleation has a `+13.9%` (`dt=1.0 s`) / `+5.9%` (`0.5 s`) bias in strong-updraft $N_{\rm hom}$ (`f_hom` within `0.58%/0.26%`), and transitional regimes (`SH_polar` `KP19_mid`) carry high Monte Carlo variance (`0.806 ± 0.403` at `n=250`, converging to `0.687 ± 0.129` at `n=2000`).

---

## 6. Files and Exact Reproduction

- [cirrus_parcel.c](cirrus_parcel.c) — compiled C fixed-bin (`N_R=160` per origin) Lagrangian parcel model
- [verify_unmerged_ref.py](verify_unmerged_ref.py) — independent pure-Python unmerged-cohort parity verification
- [extract_beer2024_vectors.py](extract_beer2024_vectors.py) — traceable vector extractor for Beer et al. (2024) Fig. 7/8 Copernicus PDFs (benchmark reference data)
- [benchmark_forcing_failure.py](benchmark_forcing_failure.py) — constant-updraft validation failure check against Beer et al. (2024) Fig. 7 ERF (no wave-run forcing)
- [validate_model.py](validate_model.py), [run_global_study.py](run_global_study.py), [beer_reconcile.py](beer_reconcile.py), [matched_tau_ablation.py](matched_tau_ablation.py), [run_active_conv.py](run_active_conv.py), [run_robustness_checks.py](run_robustness_checks.py), [convergence_and_plots.py](convergence_and_plots.py)
- `data/*.json` (`unmerged_ref_check`, `validation`, `study_results`, `beer_reconcile`, `matched_tau`, `convergence`, `convergence_hom`, `ttl_inp_1000`, `robustness_checks`, `beer2024_fig8_digitized`, `forcing_benchmark_check`)
- `figures/fig1..fig6*.png` (all 6 figures generated directly from `data/*.json`)

**Reproduce (`1` CPU core):** Run `bash reproduce.sh` inside this folder.

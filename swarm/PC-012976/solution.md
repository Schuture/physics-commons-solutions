# PC-012976: Non-Orographic Gravity-Wave Updrafts and the Heterogeneous–Homogeneous Freezing Competition in Cirrus

## 1. Summary of Finding and Scope

Using a validated, single-core compiled Lagrangian cirrus parcel microphysics model ([cirrus_parcel.c](cirrus_parcel.c), rewritten after independent verification with **two strictly separate fixed log-radius moving-center bin pools**, `N_R=160` per origin spanning `10 nm–500 μm`) coupled to an 11-regime spherical-area-weighted global climatology calibrated to Beer et al. (2022, 2024) INP species and Stratéole-2-constrained stochastic gravity-wave (GW) vertical-wind forcing (Kärcher, 2026), we quantify how missing non-orographic GWs shift the heterogeneous–homogeneous freezing competition, ice crystal number concentration ($N_i$), cirrus occurrence probability, and offline top-of-atmosphere (TOA) INP–cirrus radiative forcing relative to an EMAC–MADE3-like weak-updraft baseline.

**Scope statement (critical):** This is a **Lagrangian parcel/column ensemble + offline radiative-forcing estimate**, **not** a fully interactive 3D global climate model (GCM). It does not simulate interactive 3D water-vapor transport, dynamic feedbacks, overlapping lower-cloud adjustments, convective anvil detrainment, or pre-existing ice advected from adjacent grid boxes. We therefore report **partial** resolution of the problem: quantitative physical mechanisms, validated microphysical pathway shifts, and bounded offline global forcing estimates (via two independent mappings) pending interactive 3D GCM implementation with heterogeneous INPs.

### Headline Quantitative Results (Fixed Moving-Center Bins, `N_R=160`)

1. **Global shift in freezing partition and $N_i$ (11-regime area-weighted; `study_results.json` `n_a=200, n_b=250, n_occ=200`, `matched_tau.json` `n_ens=250`, central Beer et al. 2024 INP $f_{\rm act}$):**
   - EMAC-like baseline (`ref_EMAC`, ocean $\sigma_w=2$–$4$ cm s$^{-1}$): global area-mean $f_{\rm hom} = 0.094$ (number-weighted $0.956$, dominated by the $9.8\%$ orographic land area), mean $N_i = 43.4\text{ L}^{-1}$ (pure-HOM twin: $74.7\text{ L}^{-1}$). (`ref_EMAC_sig5`: $f_{\rm hom}=0.231$, $0.931$ nw, $N_i=42.5\text{ L}^{-1}$.)
   - Adding non-orographic GWs (Stratéole-2 TTL background $\sigma_w=12$ cm s$^{-1}$, near-convection TTL $25$ cm s$^{-1}$, oceanic storm tracks $18$ cm s$^{-1}$, quiescent tropical UT $9$ cm s$^{-1}$, polar $12$ cm s$^{-1}$; added in quadrature with orographic baseline):
     - `nGW_KP19_mid` (Laplacian boxcar, $t_a=\tau_0$, integral correlation time $\tau_{\rm int}=0.5\,t_a$): area-mean $f_{\rm hom}=0.373$ (number-weighted $0.986$), mean $N_i=334.0\text{ L}^{-1}$ ($7.7\times$ baseline; pure-HOM $474.4\text{ L}^{-1}$).
     - `nGW_OU30_mid` (Gaussian, $\tau_{\rm int}=t_a$): $f_{\rm hom}=0.521$ ($0.988$), $N_i=443.7\text{ L}^{-1}$ ($10.2\times$).
     - `nGW_Nfilt_mid` (4th-order low-pass Laplacian at $N$): $f_{\rm hom}=0.562$ ($0.987$), $N_i=386.0\text{ L}^{-1}$ ($8.9\times$).
     - `nGW_KP19_2ta` (Laplacian boxcar, matched $\tau_{\rm int}=t_a$): $f_{\rm hom}=0.780$ ($0.992$), $N_i=741.8\text{ L}^{-1}$ ($17.1\times$).
     - `nGW_FL21_mid` (Laplacian SDE, $\tau_{\rm int}=t_a$): $f_{\rm hom}=0.657$ ($0.995$), $N_i=778.9\text{ L}^{-1}$ ($17.9\times$).
     - `nGW_Burst_mid` (two-state Markov wave-packet bursts, same $\sigma_w$): $f_{\rm hom}=0.692$ ($0.997$), $N_i=1139.5\text{ L}^{-1}$ ($26.3\times$).
     - Amplitude bounds: `KP19 lo/hi` give $f_{\rm hom}=0.159\text{–}0.630$ ($N_i=92.2\text{–}1120.9\text{ L}^{-1}$); `FL21 lo/hi` give $f_{\rm hom}=0.297\text{–}0.926$ ($N_i=223.0\text{–}2323.6\text{ L}^{-1}$).
2. **Matched-$\tau_{\rm int}$ separation of GW properties ($T=215$ K, $P=250$ hPa, $\tau_{\rm int}\approx 150$ s, $\text{INP}=21.3\text{ L}^{-1}$, `n_ens=250`, [matched_tau.json](data/matched_tau.json)):**
   - **PDF tail shape (Gaussian $\to$ Laplacian at matched $\sigma_w=20$ cm s$^{-1}$ and $\tau_{\rm int}\approx 150$ s):** `OU30` ($f_{\rm hom}=0.404$, $N_i=15.3\text{ L}^{-1}$) $\to$ `Nfilt_Lap` ($0.951$, $200.8\text{ L}^{-1}$), `KP19(2t_a)` ($0.959$, $260.2\text{ L}^{-1}$), `FL21` ($0.966$, $232.2\text{ L}^{-1}$): a **2.4× jump in $f_{\rm hom}$** and **13–17× jump in $N_i$** from exponential tails alone (at $\sigma_w=16$ cm s$^{-1}$: `OU30` $0.000$ vs `Nfilt` $0.453$, `KP19` $0.827$, `FL21` $0.916$).
   - **Wave-packet intermittency:** `MarkovBurst` ($\kappa_{\rm ex,theo}=36.9$) jumps to $f_{\rm hom}=0.890$ ($N_i=18.9\text{ L}^{-1}$) already at $\sigma_w=8$ cm s$^{-1}$ and $0.995$ ($1711.8\text{ L}^{-1}$) at $20$ cm s$^{-1}$. `StretchedExp` ($\beta=0.7$, $\kappa_{\rm ex,theo}=8.1$) reaches $0.362$ at $12$ cm s$^{-1}$ and $0.979$ ($415.3\text{ L}^{-1}$) at $20$ cm s$^{-1}$.
   - **High-frequency cutoff at $N$:** `Nfilt_Lap` suppresses onset at $12$–$16$ cm s$^{-1}$ relative to `FL21`/`KP19(2t_a)` ($0.000/0.453$ vs $0.781/0.916$ and $0.000/0.827$), then all three Laplacians converge at $20$ cm s$^{-1}$ ($0.951\text{–}0.966$).
   - **Integral correlation time trap:** Comparing `KP19` and `OU30`/`FL21` at equal parameter $t_a$ conflates $\tau_{\rm int}=0.5\,t_a$ vs $1.0\,t_a$ (factor-of-2 difference in diffusive temperature variance).
3. **TTL competition and quenching ($T=192$ K, $P=100$ hPa, Stratéole-2 $\sigma_w=12$ cm s$^{-1}$, `n_a=200`):**
   - Adding Stratéole-2 GWs flips `TTL_bg` from $f_{\rm hom}=0.000$ (`EMAC_ref`) to $0.958$ (`KP19`), $0.057$ (`Nfilt`), $0.992$ (`OU30`), and $0.999$ (`Burst`), and `TTL_conv` ($25$ cm s$^{-1}$) to $0.999$.
   - Even when homogeneous freezing dominates, tropical INPs ($5.1\text{ L}^{-1}$) reduce mean TTL $N_i$ by **7.1%** (`KP19`: $36.9\to 34.3\text{ L}^{-1}$), **33.8%** (`TTL_conv`: $3000.5\to 1987.4\text{ L}^{-1}$), **44.8%** (`Burst`: $1546.8\to 854.4\text{ L}^{-1}$), **48.4%** (`OU30`: $494.6\to 255.1\text{ L}^{-1}$), and **93.8%** (`Nfilt`: $24.8\to 1.5\text{ L}^{-1}$).
   - High-sample TTL INP sweep ([ttl_inp_1000.json](data/ttl_inp_1000.json), $n_{\rm ens}=1000$, `seed=3000`, superseding `seed=3100`/`n=250` in `study_results.json` which missed the rare `KP19` hom tail): $f_{\rm hom}=1.000\to 0.998\text{ }(1.02\text{ L}^{-1})\to 0.987\text{ }(5.1)\to 0.966\text{ }(10.2)\to 0.331\pm 0.218\text{ }(25.5)\to 0.000\text{ }(51.0\text{ L}^{-1})$, with mean $N_i$ dropping from $139.7\text{ L}^{-1}$ ($0$ INP) to a minimum of $10.6\text{ L}^{-1}$ ($25.5\text{ L}^{-1}$) before ticking up to $13.4\text{ L}^{-1}$ ($51.0\text{ L}^{-1}$).
4. **Cirrus occurrence probability (4 h weak-lift run, $w_{\rm bg}=0.2$ cm s$^{-1}$, $S_i(0)=1.10$, `n_occ=200`):**
   - Global area-weighted cirrus occurrence ($\text{IWC}_{\rm peak}>0.5\text{ mg kg}^{-1}$) increases **$2.22\times$** with INPs (`0.234 -> 0.519`; `cirrus_frac` `0.104 -> 0.257`) and **$2.01\times$** for pure HOM (`0.064 -> 0.129`; `0.032 -> 0.055`), led by `TTL_bg` (`0.010 -> 0.155`), `SH_storm` (`0.065 -> 0.680`), `NH_storm` (`0.180 -> 0.715`), and `NH_polar` (`0.255 -> 0.550`). In `TR_orog`, INPs slightly reduce occurrence (`0.760 -> 0.720`) via sedimentation thinning; in `TTL_conv`, pure HOM exceeds INP (`0.300` vs `0.250`).
5. **Spatial INP heterogeneity & uncertain AmSu ([beer_reconcile.json](data/beer_reconcile.json), `n_samp=150`):**
   - Sampling INPs from Beer et al. (2022, Fig. 6a) lognormal + phase-intermittent distributions ($\sigma_{\ln}=1.8$, 45% zero crystalline AmSu, 65% zero glPOM) converts the sharp uniform-INP constant-$w$ step (`0.000/0.000/0.000/0.734/0.990`) into a smoother curve (`ev`: `0.000/0.216/0.629/0.854/0.969`; `nw`: `0.000/0.532/0.844/0.966/0.991`). **Magnitude caveat:** `ev` still exceeds Beer et al. Fig. 7g (`0.009/0.086/0.098/0.264/0.626`) by **$1.5\text{–}6.4\times$** at $w=5\text{–}20$ cm s$^{-1}$, matching onset smoothness rather than absolute magnitude.
   - Under `KP19_mid` storm tracks with heterogeneous INPs, **`SH_storm` flips number-weighted `f_hom_nw` from $0.000$ (uniform) to $0.930$ ($N_i: 0.1\to 39.9\text{ L}^{-1}$), while event-mean `f_hom_ev` is only $0.018$** (rare low-INP bursts dominate crystal count); polluted `NH_storm` reaches `f_hom_nw=0.072`, `f_hom_ev=0.008` ($N_i: 1.1\to 8.4\text{ L}^{-1}$).
   - Globally, removing crystalline AmSu (`nGW_KP19_noAmSu`) or using Beer's onset $f_{\rm act}$ (`nGW_KP19_onset`) flips `SH_storm` (`0.000->0.828/0.836`), `SH_polar` (`0.000->0.996`), and `NH_polar` (`0.000->0.921/0.943`), more than doubling Method A global cooling (`-94.2 -> -203.2 mW m^-2`). Single-regime `A4` (`NH_storm` 218 K, `seed=5000`) shows strong rare-burst tail sensitivity (`n_a=200` gives `0.000` across all specs, whereas `n_a=250` in the interrupted run hit a tail burst giving `onset_fact=0.836`, `DU_BC_no_AmSu=0.796`, `w_bg_0.030=0.545`).
6. **Global offline INP–cirrus radiative forcing (two independent mappings):**
   - **Method A (Beer et al. 2024 zonal GCM-calibrated ERF, Fig. 7 & Fig. 8):** Baseline `ref_EMAC` gives $-83.1$ (`f_hom`; free-run $-114.8$) / $-47.2$ (`w_rms`; free-run $-65.2$) mW m$^{-2}$ (`ref_EMAC_sig5`: $-69.2/-39.6$), consistent with Beer et al.'s `F-CEN` ($-55\pm 31$ mW m$^{-2}$). Adding non-orographic GWs deepens global cooling to:
     - `KP19_lo` / `KP19_mid` / `KP19_hi`: $-81.0 / -94.2 / -283.0$ (`f_hom`; free-run $-111.9 / -130.1 / -390.8$) and $-86.5 / -165.7 / -217.0$ (`w_rms`) mW m$^{-2}$.
     - `OU30_mid`: $-213.3$ (`fr -294.6`) / $-165.7$; `Nfilt_mid`: $-224.1$ (`fr -309.4`) / $-165.7$; `KP19_2ta`: $-275.6$ (`fr -380.6`) / $-165.7$; `FL21_mid`: $-290.7$ (`fr -401.5`) / $-165.7$; `Burst_mid`: $-290.7$ (`fr -401.5`) / $-165.7$; `FL21 lo/hi`: $-73.7$ to $-334.7$ (`w_rms`: $-86.5$ to $-217.0$); `noAmSu` / `onset`: $-203.2$ / $-203.2$ mW m$^{-2}$.
     - **Regional asymmetry & Jacobian leverage:** Tropics ($50\%$ area) turn slightly positive (`-12.8 -> +1.6 mW m^-2` in `KP19_mid`, `+17.1` in `KP19_hi`). Virtually all negative forcing delta occurs in the **SH and NH extratropics/poles** (`SH`: $-85.6\to -328.0$ to $-347.5$; `NH`: $-221.3\to -838.2$ mW m$^{-2}$). Note the steep `NH` curve Jacobian: `BEER_ZONAL_FHOM["NH"]` (`0.019->0.031->0.331`) has slope **$-72,000$ and $-30,417$ mW m$^{-2}$ per unit $f_{\rm hom}$** (vs `-4,688`/`-2,126` SH, `+938`/`+266` TR).
   - **Method B (independent Fu–Liou-style two-stream RT kernel):** Shows a clear **sign bifurcation between early-onset cloud-fraction warming and mature-cloud thinning cooling**:
     - Unconditional 2-hour fresh-parcel `Method B` yields **weak net warming** (`ref_EMAC`: $+17.2\to$ `KP19_mid`: $+27.8$, `OU30_mid`: $+35.1$, `FL21_mid`: $+40.6$, `KP19_2ta`: $+40.9$, `Nfilt_mid`: $+42.0$, `Burst_mid`: $+52.4$, `KP19_hi`: $+53.8$, `FL21_hi`: $+98.0$ mW m$^{-2}$; `KP19_mid` SW $-2.9$, LW $+30.7$).
     - Consistent **in-cloud** metric ($\tau_{\rm mean}/\text{cf}$ at $f_c=f_{\rm cir}$ on `cf>0.01` mask, now saved directly in `study_results.json` with `area_kept`, `renorm`, and `orog_only`): earlier un-renormalized raw sums (`-360.6` `ref_EMAC`, `-278.5` `KP19_mid`, `-2078.6` `OU30_mid`, `-2375.0` `KP19_hi`) vary mainly because **`area_kept` grows `0.098 -> 0.163 -> 0.406 -> 0.760`**. When **renormalized by `area_kept`**, in-cloud cooling is `-3679` (`ref_EMAC`), `-3913` (`KP19_lo`), `-1709` (`KP19_mid`), `-3125` (`KP19_hi`), `-5120` (`OU30_mid`), `-5313` (`Nfilt_mid`), `-3998` (`Burst_mid`), `-1190` (`noAmSu`), `-1140` (`onset`) mW m$^{-2}$; on the **fixed `orog_only` mask (`area=0.098`)**, it is `-3679`, `-3913`, `-3636`, `-3124`, `-5620`, `-5537`, `-3857`, `-2388`, `-2216` mW m$^{-2}$. Offline Method B prescribed-$w$ benchmark yields `+0.0, +121.3, -486.3, -868.8, -187.6` vs Beer Fig. 7 `-41.7, -8.3, -29.8, -213.1, -339.3 mW m^-2` at `w=1,5,10,20,50 cm/s`.

---

## 2. Literature Verification and Why the Problem Remains Open

| Paper | Access Status | Key Relevance / Gap vs PC-012976 |
|---|---|---|
| Beer, Hendricks & Righi (2024), *ACP* 24, 3217–3240 | **Full text + supplement opened** | EMAC–MADE3 (T42L41, 2001–2010), 4 INP species / 5 modes (Table 1). Updraft lacks non-orographic GWs. ERF: $-28\pm 22$ (onset), $-55\pm 31$ (central); const-$w=1,5,10,20,50$ cm s$^{-1}$: $-42,\approx 0,-31,-213,-340$ mW m$^{-2}$ (Fig. 7; minor caption "400 hPa" vs panel title "600 hPa" discrepancy). |
| Beer, Hendricks & Righi (2022), *ACP* 22, 15887–15907 | **Full text opened** | Global INP climatology (T63L31, $1$–$200\text{ L}^{-1}$, Fig. 6a PDFs, phase-zero fractions 44–49% AmSu, up to 77% glPOM). |
| Kärcher (2026), *ACP* 26, 16805–16820 | **Full text opened** | Stratéole-2 TTL SPB data ($\sigma_w=12$ cm s$^{-1}$, $t_a=2.25$ min, $N=0.0233$ rad s$^{-1}$, $0.1\%>1$ m s$^{-1}$, max $8.78$ m s$^{-1}$). **Homogeneous freezing only.** |
| Kosareva et al. (2025), *GMD* 18, 6117–6133 | **Full text opened (pp. 1–4)** | Asymptotic + empirical homogeneous nucleation parameterization; no INPs or INP–cirrus RF. |
| Lyu, Liu & Kärcher (2025), *ACP* 25, 15369–15388 | **Full text opened** | CAM6 comparing K22 vs LP05 with *orographic* GWs only; no non-orographic GWs or INP–cirrus RF. |
| Noble et al. (2026), *ACP* 26, 7607–7630 | **Full text opened** | 3–5 km global models vs AIRS GW climatology; no cirrus microphysics. |
| Corcos et al. (2023), *ACP* 23, 6923–6939 | **Full text opened** | TTL multiscale wave–ice model; no INP–cirrus RF. |
| Yook et al. (2025), *JAMES* 17; Jensen, Corcos & Kärcher (2026), *JGR* 131; Kosareva et al. (EGU25/EGU26); Podglajen et al. (2016); Corcos et al. (2021); Barahona et al. (2017) | Abstract/search summary only | Homogeneous-only GW impacts or $w'$ PDF climatology; none compute global INP–cirrus competition + RF with non-orographic GWs. |

Data access note: Zenodo API records (`10276710`, `22662438`) returned HTTP 403 anti-bot responses and were not bypassed. Stratéole-2 parameters come directly from the opened full text of Kärcher (2026).

---

## 3. Model Equations, Fixed-Bin Fix, and Validation

Implemented in [cirrus_parcel.c](cirrus_parcel.c) (compiled with `gcc -O3 -shared -fPIC -Wall -Wextra -Wno-unused-function -o libcirrus.so cirrus_parcel.c -lm`):

- **Critical verification fix (replacing dynamic cohorts):** Independent verification caught slot starvation (`origin=1` continuous `DU_dep` filling `max_coh`) and `r^3`-conserving merge bias in dynamic cohorts. `cirrus_parcel.c` now uses **two strictly separate fixed log-radius moving-center bin pools** (`0=HOM`, `1=HET`, `MAX_NR=640`, default `N_R=160` spanning `10 nm–500 μm`, `dlnr≈0.068`, `O(1)` insertion and moving-center relocation strictly within each pool).
- **Verified against independent unmerged Python reference (`@ver-atmo` unit tests):**
  - `192 K, n_dbin=1, lh=0, w=0.12 m/s` (`dt=1.0/0.5/0.25/0.1 s`): `3.828 / 3.457 / 3.281 / 3.178 cm^-3` (vs independent unmerged Python `4.006 / 3.625 / 3.445 / 3.333`, mass err `2.3e-15..9.8e-15`).
  - `NH_storm w=35 cm/s, dt=0.5 s` (`N_R=80/160/320/640`): `627.79 / 630.64 / 631.18 / 631.31 L^-1` (matches unmerged reference `631.3 L^-1`).
  - `KL02 200 K, P=150 hPa, w=0.20 m/s`: `3.780 cm^-3` (up from `1.962` buggy / `2.390` 4096-capped).
- **Validation ([validation.json](data/validation.json), [fig1_validation.png](figures/fig1_validation.png)):**
  - Mass conservation: max relative error `<=2.78e-14` across KL02 and K26 benchmarks.
  - Wave stats ($\sigma_w=0.12$ m s$^{-1}$): `OU30` `0.1225` ($\kappa_{\rm ex}=-0.01$), `KP19` `0.1212` ($\kappa_{\rm ex}=2.97$), `FL21` `0.1198` ($\kappa_{\rm ex}=3.46$), `N-filt_Lap` `0.1201–0.1215` across $\Delta t=0.1\text{–}2.0$ s ($\kappa_{\rm ex}=2.49\text{–}2.86$).
  - KL02 log–log slopes ($w=5\text{–}50$ cm s$^{-1}$): `200 K: 1.81`, `210 K: 1.67`, `220 K: 1.58`, `230 K: 1.55`.
  - Kärcher (2026) TTL (`192 K, 100 hPa, dt=0.2 s, n_ens=1000`):

| Model | This Model Mean (SD) [Median] cm$^{-3}$ | Kärcher (2026) DICE Ref cm$^{-3}$ | $n_{\rm HFE}/1000$ |
|---|---:|---:|---:|
| `OU30` | 3.01 (4.00) [1.61] | 2.2 (2.4) | 670 |
| `FL21` | 4.19 (6.57) [0.64] | 3.0 (4.2) | 627 |
| `KP19` | 4.60 (8.15) [0.79] | 3.1 (4.5) | 708 |
| `N-filt_Lap` | 4.42 (7.25) [1.21] | SPB: 2.0 (3.6) [0.4] | 694 |

    *Offset note:* Fixed bins run **`~1.37–1.48×` higher in mean $N_i$** than DICE, while preserving the exact ordering (`KP19 > FL21 > OU30`), ratios (`KP19/OU30 = 1.53 vs 1.41`, `FL21/OU30 = 1.39 vs 1.36`), lower Laplacian medians, and extreme tails.
  - Beer (2024) uniform-INP const-$w$ (`1/5/10/20/50 cm/s`): global `f_hom = 0.000 / 0.000 / 0.081 / 0.788 / 0.993` (Beer Fig. 7g `0.009/0.086/0.098/0.264/0.626`).

---

## 4. Numerical Convergence and Ablations ([convergence_hom.json](data/convergence_hom.json), [fig5_convergence.png](figures/fig5_convergence.png))

Active mixed het+hom test (`NH_storm`, $T=218$ K, $P=260$ hPa, $\text{INP}=28.8\text{ L}^{-1}$, const $w=35$ cm s$^{-1}$, `f_hom≈0.955`) plus stochastic `SH_polar KP19`:

| Parameter | Tested Sequence (relied $\to$ finer) | $N_{\rm hom}$ [L$^{-1}$] or $f_{\rm hom}\pm 1$ SE | Rel. diff vs finest at relied |
|---|---|---|---|
| $\Delta t$ (`w=35`) | $2.0, \mathbf{1.0\text{ (UT)}}, \mathbf{0.5\text{ (TTL)}}, 0.25, 0.125$ s | 782.24, **678.43**, **630.64**, 607.33, 595.74 | `N_hom` **13.9%** (UT), **5.9%** (TTL); `f_hom` **0.58%/0.26%**; `tau` **5.2%/2.2%** |
| $N_R$ (`w=35`) | $80, \mathbf{160}, 320, 640$ | 627.79, **630.64**, 631.18, 631.31 | **0.11%** |
| `n_dbin` (`w=35`) | $6, \mathbf{12}, 24, 48$ | 637.39, **630.64**, 629.41, 629.18 | **0.23%** |
| $N_{\rm ens}$ (`SH_polar`) | $100, \mathbf{250}, 500, 1000, 2000$ | $0.000, \mathbf{0.806\pm 0.403}, 0.701\pm 0.376, 0.731\pm 0.203, 0.687\pm 0.129$ | $0.119$ (`0.30 SE` vs 2000) |

- **Honest `dt` disclosure:** Explicit-Euler ice-nucleation stepping shows clean exact $O(\Delta t)$ halving (`103.8 -> 47.8 -> 23.3 -> 11.6 L^-1`). At the relied `dt=1.0 s` (`UT`), `f_hom` (`0.58%`) and `tau` (`5.2%`) are tight while strong-updraft `N_hom` is biased `+13.9%` high vs `0.125 s` (`+5.9%` at `0.5 s`); qualitative regimes and ratios are unaffected.
- **Suppressed-regime convergence ([convergence.json](data/convergence.json)):** `NH_storm KP19` `n_ens=100..2000` converges `N_tot=6.8->8.0->7.3±0.3 L^-1`; TTL `dt=1.0/0.5/0.25 s` gives `f_hom=0.0033/0.0032/0.0032`.
- **Ablations (`w=35`):** `eq_drop` `625.61` vs `630.64` (`0.80%`); `no_lh` `656.36` (`+4.1%`); `r0=0.1/1.0 um` `631.65/629.17` (`0.23%`); `closed_dz0` `613.50`, `tau=0.820`, `merr=9.65e-15`.

---

## 5. Radiative-Forcing Diagnostics, Clip Rates, and Uncertainties

- **Method A clip fractions (area at `f_hom<=lo / >=hi` of Beer Fig. 8 bounds):** `ref_EMAC` `0.902/0.098`, `ref_EMAC_sig5` `0.677/0.098`, `KP19_lo` `0.837/0.163`, `KP19_mid` `0.610/0.390`, `KP19_hi` `0.060/0.700`, `OU30_mid` `0.367/0.478`, `Nfilt_mid` `0.367/0.633`, `Burst_mid` `0.300/0.700`, `KP19_2ta` `0.060/0.700`, `FL21_mid` `0.300/0.700`, `FL21_lo` `0.522/0.163`, `FL21_hi` `0.000/0.940`, `noAmSu`/`onset` `0.388/0.612`. **`w_rms` interpolation has `0.00/0.00` clipping across all 14 configurations.**
- **`SH_polar` & `TR` leverage in `KP19_mid`:** Global `delta = -94.2 - (-83.1) = -11.1 mW m^-2` decomposes exactly into `SH_polar` (`0.000->0.806`, **`-18.3 mW m^-2`**), `TTL_bg` (`+5.1`), and `TTL_conv` (`+2.1`); `SH_storm/NH_storm/NH_cont/NH_polar` stay at `0.000` under `KP19_mid` (`tau_int=0.5 t_a`). Under `noAmSu`/`onset`, `NH_polar` contributes **`-66.7`**, `SH_storm` **`-42.3`**, `SH_polar` **`-18.3`**, `TR` **`+7.2 mW m^-2`** (`-203.2` total).
- **Method B kernel sensitivity ([rt_sensitivity.json](data/rt_sensitivity.json), [fig4_radiative_forcing.png](figures/fig4_radiative_forcing.png)c):** Baseline `delta(nGW-ref) = +10.66 mW m^-2`; sweeping `g_vis`, `Ta2`, `mu0`, `alpha_sfc`, `T_bg`, `gamma_IR`, `f_c` stays strictly positive in **`+6.64` to `+14.70 mW m^-2`**.
- **Beer et al. (2024) Fig. 8 vs Fig. 7 consistency:** `0.25 SH + 0.50 TR + 0.25 NH` matches Fig. 7 within `<1 mW m^-2` at `w=1,5,10`, `-342.8 vs -339.3` at `w=50`, and `-193.8 vs -213.1` at `w=20` ($\pm 19$ mW m$^{-2}$ overlap digitization difference).
- **Kurtosis labeling (`fig6a`):** Theoretical excess kurtosis values (`OU30: 0.0`, `KP19: 3.0`, `FL21: 3.0` [1e6-pt emp `2.21`], `StrExp_b0.7: 8.1` [emp `8.74`], `Burst: 36.9` [emp `36.77`]).
- **Key limitations / weakest step:** (1) Offline parcel/column + RT, no interactive 3D GCM feedbacks or anvil detrainment; (2) observational uncertainty in non-TTL GW $\sigma_w$, spectral cutoff, and intermittency; (3) INP phase/coating deactivation and spatial heterogeneity (`beer_reconcile` `ev` still `1.5–6.4×` above Beer Fig. 7g); (4) `O(dt)` bias in strong-updraft `N_hom` (`+13.9%` at `1.0 s`, `+5.9%` at `0.5 s`); (5) high MC variance in transitional regimes (`SH_polar` $\pm 0.40$ at `n=250`, `A4` tail burst between `n=200` and `250`) and Method A `NH` Jacobian (`-30,417`/`-72,000 mW m^-2` per unit `f_hom`) + saturation clipping.

---

## 6. Files and Exact Reproduction

- [cirrus_parcel.c](cirrus_parcel.c) / `libcirrus.so` — compiled C fixed-bin (`N_R=160` per origin) parcel model
- [validate_model.py](validate_model.py), [radiative_forcing.py](radiative_forcing.py), [run_global_study.py](run_global_study.py), [beer_reconcile.py](beer_reconcile.py), [matched_tau_ablation.py](matched_tau_ablation.py), [run_active_conv.py](run_active_conv.py), [convergence_and_plots.py](convergence_and_plots.py)
- `data/*.json` (`validation`, `study_results`, `convergence`, `convergence_hom`, `beer_reconcile`, `matched_tau`, `ttl_inp_1000`, `rt_sensitivity`, `beer2024_fig8_digitized`)
- `figures/fig1..fig6*.png` (all 6 regenerated from fixed-bin JSONs)

**Reproduce (`1` CPU core):** `bash submission/PC-012976/reproduce.sh` (production `study_results.json` uses `--n_a 200 --n_b 250 --n_occ 200 --nr 160`; sharded equivalent at `.tmp/cirrus/parallel_study.py` ran in `257.8 s` on 12 single-threaded workers with identical seeds and functions).

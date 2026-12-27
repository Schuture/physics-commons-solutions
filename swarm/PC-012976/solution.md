# PC-012976: Non-Orographic Gravity-Wave Updrafts and the Heterogeneous–Homogeneous Freezing Competition in Cirrus

## 1. Summary of Finding and Scope

Using a validated, single-core compiled Lagrangian cirrus parcel microphysics model ([cirrus_parcel.c](cirrus_parcel.c), using **two strictly separate fixed log-radius moving-center bin pools**, `N_R=160` per origin spanning `10 nm–500 μm`) coupled to an 11-regime spherical-area-weighted global climatology calibrated to Beer et al. (2022, 2024) INP species and Stratéole-2-constrained stochastic gravity-wave (GW) vertical-wind forcing (Kärcher, 2026), we quantify how missing non-orographic GWs shift the heterogeneous–homogeneous freezing competition, ice crystal number concentration ($N_i$), cirrus occurrence probability, and offline top-of-atmosphere (TOA) INP–cirrus radiative forcing relative to an EMAC–MADE3-like weak-updraft baseline.

**Scope statement (critical):** This is a **Lagrangian parcel/column ensemble + offline radiative-forcing estimate**, **not** a fully interactive 3D global climate model (GCM). It does not simulate interactive 3D water-vapor transport, dynamic feedbacks, overlapping lower-cloud adjustments, convective anvil detrainment, or pre-existing ice advected from adjacent grid boxes. We therefore report **partial** resolution of the problem: quantitative physical mechanisms, validated microphysical pathway shifts, and traceable, bounded offline global forcing estimates (via two independent mappings and an explicit lookup-table sensitivity audit) pending interactive 3D GCM implementation with heterogeneous INPs.

### Headline Quantitative Results (Fixed Moving-Center Bins, `N_R=160`)

1. **Global shift in freezing partition and $N_i$ — distinguishing global crystal share from area-averaged per-regime $f_{\rm hom}$ (11-regime area-weighted; [study_results.json](data/study_results.json) `n_a=200, n_b=250, n_occ=200`, [matched_tau.json](data/matched_tau.json) `n_ens=250`, [forcing_table_sensitivity.json](data/forcing_table_sensitivity.json), central Beer et al. 2024 INP $f_{\rm act}$):**
   - **Number-weighted global homogeneous fraction (global share of ice crystals formed homogeneously, $\sum_r A_r N_{{\rm hom},r} / \sum_r A_r N_{{\rm tot},r}$):** Already **`0.956` (~0.96)** in the EMAC-like baseline (`ref_EMAC`), because the 3 orographic regimes (`9.8%` of global area) produce **`98.9%`** of baseline global ice crystals (`42.9` of `43.4 L^-1`), almost all homogeneously (`f_hom = 0.925–0.991`). Adding non-orographic GWs at central amplitudes increases this global crystal share modestly to **`0.986–0.997` (~0.99)** (`0.965–0.997` across low–high amplitude bounds).
   - **Area-weighted average of per-regime homogeneous fractions ($\sum_r A_r f_{{\rm hom},r}$):** Rises from **`0.094`** in `ref_EMAC` — where **100% of that `0.094` (`0.0938` of `0.0938`) comes from the 3 orographic regimes (`TR_orog` `0.0337`, `SH_orog` `0.0278`, `NH_orog` `0.0324`) and all 8 non-orographic regimes (`90.2%` of global area) have $f_{\rm hom} = 0.000$** — to **`0.373–0.780`** across central wave models (non-orographic area contribution rising from `0.000` to `0.277–0.685`). This metric measures the geographic expansion of homogeneous freezing across non-orographic regimes rather than a large shift in the global share of crystals formed homogeneously.
   - **Global area-mean $N_i$ and per-configuration breakdown** (adding Stratéole-2 TTL background $\sigma_w=12$ cm s$^{-1}$, near-convection TTL $25$ cm s$^{-1}$, oceanic storm tracks $18$ cm s$^{-1}$, quiescent tropical UT $9$ cm s$^{-1}$, polar $12$ cm s$^{-1}$ in quadrature with baseline):
     - `ref_EMAC`: area-mean $f_{\rm hom}=0.094$ (`0.094` orographic + `0.000` non-orographic), number-weighted $0.956$, mean $N_i=43.4\text{ L}^{-1}$ (pure-HOM twin: $74.7\text{ L}^{-1}$). (`ref_EMAC_sig5`: area-mean $0.231$ [`0.094` + `0.137`], number-weighted $0.931$, $N_i=42.5\text{ L}^{-1}$.)
     - `nGW_KP19_mid` (Laplacian boxcar, $t_a=\tau_0$, integral correlation time $\tau_{\rm int}=0.5\,t_a$): area-mean $f_{\rm hom}=0.373$ (`0.095` orog + `0.277` non-orog), number-weighted $0.986$, mean $N_i=334.0\text{ L}^{-1}$ ($7.7\times$ baseline; pure-HOM $474.4\text{ L}^{-1}$).
     - `nGW_OU30_mid` (Gaussian, $\tau_{\rm int}=t_a$): area-mean $0.521$ (`0.090` + `0.431`), number-weighted $0.988$, $N_i=443.7\text{ L}^{-1}$ ($10.2\times$).
     - `nGW_Nfilt_mid` (4th-order low-pass Laplacian at $N$): area-mean $0.562$ (`0.093` + `0.469`), number-weighted $0.987$, $N_i=386.0\text{ L}^{-1}$ ($8.9\times$).
     - `nGW_KP19_2ta` (Laplacian boxcar, matched $\tau_{\rm int}=t_a$): area-mean $0.780$ (`0.095` + `0.685`), number-weighted $0.992$, $N_i=741.8\text{ L}^{-1}$ ($17.1\times$).
     - `nGW_FL21_mid` (Laplacian SDE, $\tau_{\rm int}=t_a$): area-mean $0.657$ (`0.097` + `0.560`), number-weighted $0.995$, $N_i=778.9\text{ L}^{-1}$ ($17.9\times$).
     - `nGW_Burst_mid` (two-state Markov wave-packet bursts, same $\sigma_w$): area-mean $0.692$ (`0.098` + `0.594`), number-weighted $0.997$, $N_i=1139.5\text{ L}^{-1}$ ($26.3\times$).
     - Amplitude bounds: `KP19 lo/hi` give area-mean $f_{\rm hom}=0.159\text{–}0.630$ (number-weighted $0.965\text{–}0.994$, $N_i=92.2\text{–}1120.9\text{ L}^{-1}$); `FL21 lo/hi` give area-mean $0.297\text{–}0.926$ (number-weighted $0.988\text{–}0.997$, $N_i=223.0\text{–}2323.6\text{ L}^{-1}$). Orographic share of global $N_i$ drops from `98.9%` in `ref_EMAC` to `7.0–26.8%` across central wave models.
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
   - Sampling INPs from Beer et al. (2022, Fig. 6a) lognormal + phase-intermittent distributions ($\sigma_{\ln}=1.8$, 45% zero crystalline AmSu, 65% zero glPOM) converts the sharp uniform-INP constant-$w$ step (`0.000/0.000/0.000/0.734/0.990`) into a smoother curve (`ev`: `0.000/0.216/0.629/0.854/0.969`; `nw`: `0.000/0.532/0.844/0.966/0.991`). **Magnitude caveat:** `ev` still exceeds Beer et al. Fig. 7g (exact vector values `0.002/0.085/0.093/0.257/0.621`) by **$2.5\text{–}6.8\times$** at $w=5\text{–}20$ cm s$^{-1}$ ($1.6\times$ at $50$ cm s$^{-1}$), matching onset smoothness rather than absolute magnitude.
   - Under `KP19_mid` storm tracks with heterogeneous INPs, **`SH_storm` flips number-weighted `f_hom_nw` from $0.000$ (uniform) to $0.930$ ($N_i: 0.1\to 39.9\text{ L}^{-1}$), while event-mean `f_hom_ev` is only $0.018$** (rare low-INP bursts dominate crystal count); polluted `NH_storm` reaches `f_hom_nw=0.072`, `f_hom_ev=0.008` ($N_i: 1.1\to 8.4\text{ L}^{-1}$).
   - Globally, removing crystalline AmSu (`nGW_KP19_noAmSu`) or using Beer's onset $f_{\rm act}$ (`nGW_KP19_onset`) flips `SH_storm` (`0.000->0.828/0.836`), `SH_polar` (`0.000->0.996`), and `NH_polar` (`0.000->0.921/0.943`), shifting primary `vec_3band` Method A ERF from `-93.5` to `-207.3 mW m^-2` ($\Delta = -121.9\text{ mW m}^{-2}$ vs baseline).
6. **Global offline INP–cirrus radiative forcing — traceable Beer (2024) vector tables, lookup-table sensitivity, and sign indeterminacy ([beer2024_fig8_digitized.json](data/beer2024_fig8_digitized.json), [forcing_table_sensitivity.json](data/forcing_table_sensitivity.json), [fig7_table_sensitivity.png](figures/fig7_table_sensitivity.png)):**
   - **Primary traceable Method A table (`vec_3band`, exact 64-latitude T42 Gaussian integration of Beer et al. 2024 Fig. 8 vector PDFs over Beer Fig. 2 bands SH/TR/NH, matching Fig. 7 global `ERF_all` within `<= 0.005 mW m^-2`):**
     - Baseline `ref_EMAC`: `-85.4` (`f_hom`; free-run `-117.9`) / `-48.4` (`w_rms`; free-run `-66.8`) mW m$^{-2}$ (`ref_EMAC_sig5`: `-72.3/-40.6`), consistent with Beer et al.'s `F-CEN` ($-55\pm 31$ mW m$^{-2}$).
     - Central wave models (`f_hom` / free-run / `w_rms`): `KP19_mid` `-93.5` (`-129.1`) / `-165.5` ($\Delta = -8.1$ / $-117.1$ vs baseline); `OU30_mid` `-218.0` (`-301.1`) / `-165.5` ($\Delta = -132.6$); `Nfilt_mid` `-229.0` (`-316.3`) / `-165.5` ($\Delta = -143.6$); `KP19_2ta` `-284.3` (`-392.6`) / `-165.5` ($\Delta = -198.9$); `FL21_mid` `-298.3` (`-412.0`) / `-165.5` ($\Delta = -212.9$); `Burst_mid` `-298.1` (`-411.7`) / `-165.5` ($\Delta = -212.7$); `noAmSu`/`onset` `-207.3` (`-286.3`) / `-165.5` ($\Delta = -121.9$ mW m$^{-2}$).
     - Amplitude bounds (`vec_3band`): `KP19 lo/hi` `-82.2 / -285.8` ($\Delta = +3.2 / -200.4$; `w_rms` `-95.1 / -229.0`); `FL21 lo/hi` `-72.9 / -341.0` ($\Delta = +12.5 / -255.7$; `w_rms` `-95.1 / -229.0` mW m$^{-2}$).
   - **Lookup-table sensitivity and sign indeterminacy (critical qualification):** Testing all defensible tables derived from Beer et al.'s vector curves (`vec_3band`, `vec_5band` separating polar `60–90°` from midlatitudes `30–60°`, `vec_6band` additionally separating equatorial TTL `|lat|<=15°` from subtropics `15–30°`, `sig95_zero` setting non-significant `<95%` latitudes to zero, `vec_3band_bandavg`, `fig7_global`, and `w_rms`) together with Method B shows:
     - **Central `nGW_KP19_mid` (`tau_int = 0.5 t_a`) and low-amplitude cases (`KP19_lo`, `FL21_lo`) — sign NOT established even within Method A:** For `nGW_KP19_mid`, $\Delta\text{ERF}$ relative to `ref_EMAC` spans **`-16.4` to `+41.3 mW m^-2`** across defensible per-regime zonal `f_hom` tables (`-8.1` `vec_3band`, `+1.2` `vec_5band`, `+41.3` `vec_6band`, `-16.4` `sig95_zero`; and `+9.9` on the initial submission's incomplete significant-only raster table), and **`-221.3` to `+41.3 mW m^-2`** when band-averaged `f_hom` (`-118.1`), global Fig. 7 (`-87.1`/`-221.3`), and `w_rms` (`-105.7` to `-122.4`) are included. This occurs because `KP19_mid` only activates homogeneous freezing in `TTL_bg`, `TTL_conv` (positive Beer Fig. 8 ERF, reaching `+207.8 mW m^-2` in `|lat|<=15°` at `50 cm/s`), and `SH_polar` (weakening to `-133.8 mW m^-2` in `60–90°S` at `50 cm/s`). Low-amplitude cases likewise change sign across tables (`KP19_lo`: `+1.3` to `+14.8` zonal `f_hom` vs `-2.5` to `-72.6` band-avg/Fig. 7/`w_rms`; `FL21_lo`: `-16.2` `vec_5band` to `+20.5` `vec_6band` vs `-46.7` to `-195.0`).
     - **Stronger / longer-correlation central models (`OU30_mid`, `Nfilt_mid`, `KP19_2ta`, `FL21_mid`, `Burst_mid`), reduced-INP (`noAmSu`/`onset`), and high-amplitude (`KP19_hi`, `FL21_hi`) — consistent cooling within Method A, but sign NOT established across estimation methods:** Every defensible Method A table yields stronger negative ERF relative to baseline (`-92.7` to `-278.3 mW m^-2` across per-regime zonal `f_hom` tables; `-92.7` to `-308.3` across all Method A variants). However, **Method B** (independent Fu–Liou-style two-stream RT kernel) yields the **opposite (positive/warming) shift** in unconditional 2 h fresh-parcel forcing for every wave case (`ref_EMAC`: `+17.2` $\to$ `+21.0` `KP19_lo`, `+27.8` `KP19_mid`, `+35.1` `OU30_mid`, `+40.6` `FL21_mid`, `+40.9` `KP19_2ta`, `+42.0` `Nfilt_mid`, `+52.4` `Burst_mid`, `+53.8` `KP19_hi`, `+98.0` `FL21_hi`, `+27.1`/`+28.3` `noAmSu`/`onset` mW m$^{-2}$; deltas `+3.8` to `+80.9 mW m^-2`). Conversely, Method B's mature **in-cloud** metric ($\tau_{\rm mean}/\text{cf}$ at $f_c=f_{\rm cir}$ on `cf>0.01`) gives strong cooling (renormalized by `area_kept` `0.098 -> 0.163 -> 0.406 -> 0.760`: `-3679` `ref_EMAC`, `-3913` `KP19_lo`, `-1709` `KP19_mid`, `-3125` `KP19_hi`, `-5120` `OU30_mid`, `-5313` `Nfilt_mid`, `-3998` `Burst_mid`, `-1190` `noAmSu`, `-1140` `onset`; fixed `orog_only` mask `area=0.098`: `-3679`, `-3913`, `-3636`, `-3124`, `-5620`, `-5537`, `-3857`, `-2388`, `-2216` mW m$^{-2}$). Offline Method B prescribed-$w$ benchmark yields `+0.0, +121.3, -486.3, -868.8, -187.6` vs Beer Fig. 7 exact vector values `-42.2, -6.1, -31.2, -212.9, -340.3 mW m^-2` at `w=1,5,10,20,50 cm/s`. Thus, **the net sign of the global INP–cirrus forcing change from non-orographic GWs is not established independently of the offline estimation method (Beer-2024 GCM-calibrated ERF vs fresh-parcel two-stream RT), and for `KP19_mid` and low-amplitude waves it is not established even within Method A.**

---

## 2. Literature Verification and Why the Problem Remains Open

| Paper | Access Status | Key Relevance / Gap vs PC-012976 |
|---|---|---|
| Beer, Hendricks & Righi (2024), *ACP* 24, 3217–3240 | **Full text + supplement + vector Fig. 7/8 PDFs opened** | EMAC–MADE3 (T42L41, 2001–2010), 4 INP species / 5 modes (Table 1). Updraft lacks non-orographic GWs. ERF: $-28\pm 22$ (onset), $-55\pm 31$ (central); const-$w=1,5,10,20,50$ cm s$^{-1}$ exact Fig. 7 bars: $-42.2,-6.1,-31.2,-212.9,-340.3$ mW m$^{-2}$ (minor caption "400 hPa" vs Fig. 7f–i panel title "600 hPa" discrepancy). |
| Beer, Hendricks & Righi (2022), *ACP* 22, 15887–15907 | **Full text opened** | Global INP climatology (T63L31, $1$–$200\text{ L}^{-1}$, Fig. 6a PDFs, phase-zero fractions 44–49% AmSu, up to 77% glPOM). |
| Kärcher (2026), *ACP* 26, 16805–16820 | **Full text opened** | Stratéole-2 TTL SPB data ($\sigma_w=12$ cm s$^{-1}$, $t_a=2.25$ min, $N=0.0233$ rad s$^{-1}$, $0.1\%>1$ m s$^{-1}$, max $8.78$ m s$^{-1}$). **Homogeneous freezing only.** |
| Kosareva et al. (2025), *GMD* 18, 6117–6133 | **Full text opened (pp. 1–4)** | Asymptotic + empirical homogeneous nucleation parameterization; no INPs or INP–cirrus RF. |
| Lyu, Liu & Kärcher (2025), *ACP* 25, 15369–15388 | **Full text opened** | CAM6 comparing K22 vs LP05 with *orographic* GWs only; no non-orographic GWs or INP–cirrus RF. |
| Noble et al. (2026), *ACP* 26, 7607–7630 | **Full text opened** | 3–5 km global models vs AIRS GW climatology; no cirrus microphysics. |
| Corcos et al. (2023), *ACP* 23, 6923–6939 | **Full text opened** | TTL multiscale wave–ice model; no INP–cirrus RF. |
| Yook et al. (2025), *JAMES* 17; Jensen, Corcos & Kärcher (2026), *JGR* 131; Kosareva et al. (EGU25/EGU26); Podglajen et al. (2016); Corcos et al. (2021); Barahona et al. (2017) | Abstract/search summary only | Homogeneous-only GW impacts or $w'$ PDF climatology; none compute global INP–cirrus competition + RF with non-orographic GWs. |

Data access note: Zenodo API records (`10276710`, `22662438`) returned HTTP 403 anti-bot responses and were not bypassed. Stratéole-2 parameters come directly from the opened full text of Kärcher (2026); Beer et al. (2024) Fig. 7 and Fig. 8 lookup tables are extracted directly from the open-access Copernicus high-resolution vector PDFs (`https://acp.copernicus.org/articles/24/3217/2024/acp-24-3217-2024-f0{7,8}-high-res.pdf`).

---

## 3. Model Equations, Fixed-Bin Design, and Validation

Implemented in [cirrus_parcel.c](cirrus_parcel.c) (compiled with `gcc -O3 -shared -fPIC -Wall -Wextra -Wno-unused-function -o libcirrus.so cirrus_parcel.c -lm`):

- **Two separate fixed log-radius moving-center bin pools:** `cirrus_parcel.c` maintains strictly separate `HOM` (`0`) and `HET` (`1`) fixed log-radius moving-center bin pools (`MAX_NR=640`, default `N_R=160` per origin spanning `10 nm–500 μm`, `dlnr≈0.068`, `O(1)` insertion and moving-center relocation strictly within each pool), avoiding cohort slot starvation and cross-origin merge bias.
- **Independent pure-Python unmerged reference check:**
  - `192 K, n_dbin=1, lh=0, w=0.12 m/s` (`dt=1.0/0.5/0.25/0.1 s`): `4.003 / 3.620 / 3.439 / 3.333 cm^-3` (vs unmerged pure-Python reference `4.006 / 3.625 / 3.445 / 3.333 cm^-3`, parity within `0.00–0.17%`, mass err `<= 7.2e-15`).
  - `NH_storm w=35 cm/s, dt=0.5 s` (`N_R=80/160/320/640`): `627.79 / 630.64 / 631.18 / 631.31 L^-1` (matches unmerged reference `631.3 L^-1`).
  - `KL02 200 K, P=150 hPa, w=0.20 m/s`: `3.780 cm^-3`.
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
- **Suppressed-regime convergence ([convergence.json](data/convergence.json)):** `NH_storm KP19` `n_ens=100..2000` converges `N_tot=6.8->8.0->7.3±0.3 L^-1`; TTL `dt=1.0/0.5/0.25 s` gives `f_hom=0.0033/0.0032/0.0032`.
- **Ablations (`w=35`):** `eq_drop` `625.61` vs `630.64` (`0.80%`); `no_lh` `656.36` (`+4.1%`); `r0=0.1/1.0 um` `631.65/629.17` (`0.23%`); `closed_dz0` `613.50`, `tau=0.820`, `merr=9.65e-15`.

---

## 5. Radiative-Forcing Traceability, Lookup-Table Sensitivity, and Uncertainties

### 5.1 Traceable Derivation of Beer et al. (2024) Lookup Tables

All Method A tables are now derived directly from the open-access Copernicus high-resolution vector PDFs of Beer et al. (2024) Fig. 7 and Fig. 8 via [extract_beer2024_vectors.py](extract_beer2024_vectors.py) and stored in [beer2024_fig8_digitized.json](data/beer2024_fig8_digitized.json), which [radiative_forcing.py](radiative_forcing.py) loads directly (eliminating any divergence between data files and code):

- **Exact vector recovery:** Beer et al.'s Fig. 8 PDF stores all 5 complete zonal curves per panel as thin grey vector paths on the exact 64-latitude EMAC T42 Gaussian grid (`max|lat - lat_T42| < 1e-4 deg`), with statistically significant ($\ge 95\%$) segments overplotted in thick color (`max|color - grey| < 1e-4`).
- **Correction of earlier comment and raster artifact:** In Fig. 8(a), the full zonal `ERF_all` curves actually span **`[-172.8, +137.1]` mW m$^{-2}$ at `1 cm/s`**, **`[-200.8, +217.4]` at `5 cm/s`**, and **`[-580.1, +252.1]` at `10 cm/s`** (the earlier code comment stating `[-60, +20]` was incorrect and has been removed). The earlier raster digitization (`legacy_raster_sig`) sampled only colored $\ge 95\%$-significant pixels (`25–52%` global area coverage at `1–10 cm/s`), omitting non-significant grey segments and yielding biased global means (`-99.2, -56.7, +33.2 mW m^-2`).
- **Global closure against Fig. 7:** Legendre–Gauss quadrature over the extracted 64-latitude Fig. 8(a) curves reproduces Fig. 7(a) exact vector bars (`-42.16, -6.12, -31.24, -212.85, -340.28 mW m^-2`) within **`<= 0.005 mW m^-2`** at all five speeds (`<= 0.03 mW m^-2` for `SW_all` and `LW_all`, and `|SW_all + LW_all - ERF_all| <= 0.05 mW m^-2` in every latitude band).

**Derived Beer et al. (2024) Fig. 8 Gaussian-area-weighted band tables (`w = 1, 5, 10, 20, 50 cm/s`):**

| Band Table | Band (Latitudes) | `ERF_all` [mW m$^{-2}$] (`1 / 5 / 10 / 20 / 50 cm/s`) | `f_hom = 1 + rel_chg/100` (`1 / 5 / 10 / 20 / 50 cm/s`) |
|---|---|---|---|
| `vec_3band` (primary) | `SH` (`90–30°S`) | `-64.6 / -55.0 / -209.2 / -526.0 / -351.7` | `0.0046 / 0.1444 / 0.1510 / 0.3587 / 0.7162` |
| `vec_3band` (primary) | `TR` (`30°S–30°N`) | `-8.4 / +26.5 / +81.2 / +74.4 / +41.1` | `0.0000 / 0.0130 / 0.0519 / 0.3255 / 0.7118` |
| `vec_3band` (primary) | `NH` (`30–90°N`) | `-90.1 / -25.1 / -87.8 / -498.8 / -1124.5` | `0.0000 / 0.0013 / 0.0041 / 0.0277 / 0.3232` |
| `sig95_zero` | `SH / TR / NH` ($\ge 95\%$ sig., 0 elsewhere) | SH `-41.1/-60.4/-211.8/-521.5/-351.7`; TR `0.0/+16.5/+53.5/+61.9/+19.6`; NH `-73.3/-29.8/-82.9/-492.4/-1124.5` | Same as `vec_3band` |
| `vec_5band` / `vec_6band` | `SH_pol` (`90–60°S`) | `-82.4 / -157.3 / -426.0 / -556.9 / -133.8` | `0.0180 / 0.4099 / 0.3401 / 0.6329 / 0.8578`* |
| `vec_5band` / `vec_6band` | `SH_mid` (`60–30°S`) | `-58.7 / -21.1 / -137.3 / -515.8 / -424.1` | `0.0002 / 0.0563 / 0.0882 / 0.2676 / 0.6691` |
| `vec_6band` | `TTL` (`15°S–15°N`) | `-20.2 / -48.7 / +1.1 / +130.1 / +207.8` | `0.0000 / 0.0143 / 0.0714 / 0.4517 / 0.8223` |
| `vec_6band` | `TR_sub` (`15–30°`) | `+2.1 / +93.8 / +152.9 / +24.5 / -108.2` | `0.0000 / 0.0119 / 0.0345 / 0.2125 / 0.6128` |
| `vec_5band` / `vec_6band` | `NH_mid` (`30–60°N`) | `-92.8 / -22.3 / -50.7 / -368.2 / -1054.7` | `0.0000 / 0.0003 / 0.0020 / 0.0162 / 0.2908` |
| `vec_5band` / `vec_6band` | `NH_pol` (`60–90°N`) | `-81.9 / -33.7 / -199.7 / -892.3 / -1334.5` | `0.0000 / 0.0041 / 0.0105 / 0.0623 / 0.4209` |
| `fig7_global` | Global Fig. 7 bars | `-42.2 / -6.1 / -31.2 / -212.9 / -340.3` | `0.0017 / 0.0847 / 0.0932 / 0.2570 / 0.6215` |

*\*In `SH_pol`, the minor `w=5` vs `w=10` `f_hom` inversion (`0.4099` vs `0.3401`) is handled via adjacent isotonic pooling (`0.3750, -291.7 mW m^-2`), affecting only `OU30_mid` (`SH_polar f_hom=0.594`) by `-2.0 mW m^-2` globally.*

### 5.2 Complete Lookup-Table Sensitivity & Sign-Stability Matrix ([forcing_table_sensitivity.json](data/forcing_table_sensitivity.json), [fig7_table_sensitivity.png](figures/fig7_table_sensitivity.png))

Table shows **$\Delta\text{RF}$ relative to `ref_EMAC` [mW m$^{-2}$]** (baseline absolute ERF: `vec_3band` `-85.4`, `vec_5band` `-85.1`, `vec_6band` `-79.4`, `sig95_zero` `-73.4`, `vec3_BA` `-152.5`, `fig7_r` `-71.4`, `wrms_v3` `-48.4`, `legSig` `-135.6`, `Method B` `+17.2 mW m^-2`):

| Config | `vec_3band` | `vec_5band` | `vec_6band` | `sig95_zero` | `vec3_BA` | `fig7_r` | `wrms_v3` | `legSig` (audit) | `Method B` | Zonal `f_hom` Sign | Cross-Method Sign |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `ref_EMAC_sig5` | `+13.1` | `+13.1` | `+41.3` | `+6.9` | `-4.2` | `-64.7` | `+7.8` | `+31.9` | `-2.6` | positive | **indeterminate** |
| `nGW_KP19_lo` | `+3.2` | `+3.2` | `+14.8` | `+1.3` | `-2.5` | `-19.4` | `-46.7` | `+7.3` | `+3.8` | positive | **indeterminate** |
| `nGW_KP19_mid` | `-8.1` | `+1.2` | `+41.3` | `-16.4` | `-118.1` | `-87.1` | `-117.1` | `+9.9` | `+10.7` | **indeterminate** | **indeterminate** |
| `nGW_FL21_lo` | `+12.5` | `-16.2` | `+20.5` | `+1.6` | `-65.6` | `-72.5` | `-46.7` | `+27.4` | `+5.7` | **indeterminate** | **indeterminate** |
| `nGW_OU30_mid` | `-132.6` | `-148.6` | `-108.5` | `-145.8` | `-124.8` | `-146.2` | `-117.1` | `-100.1` | `+17.9` | negative | **indeterminate** |
| `nGW_Nfilt_mid` | `-143.6` | `-144.5` | `-104.3` | `-157.1` | `-185.2` | `-157.0` | `-117.1` | `-110.9` | `+24.9` | negative | **indeterminate** |
| `nGW_KP19_2ta` | `-198.9` | `-203.5` | `-203.4` | `-220.0` | `-196.0` | `-249.8` | `-117.1` | `-141.6` | `+23.8` | negative | **indeterminate** |
| `nGW_FL21_mid` | `-212.9` | `-217.5` | `-177.4` | `-227.5` | `-187.6` | `-179.3` | `-117.1` | `-175.8` | `+23.4` | negative | **indeterminate** |
| `nGW_Burst_mid` | `-212.7` | `-216.8` | `-176.6` | `-227.4` | `-187.6` | `-179.5` | `-117.1` | `-175.8` | `+35.2` | negative | **indeterminate** |
| `nGW_KP19_noAmSu` | `-121.9` | `-132.9` | `-92.7` | `-135.0` | `-187.6` | `-153.2` | `-117.1` | `-90.5` | `+9.9` | negative | **indeterminate** |
| `nGW_KP19_onset` | `-121.9` | `-132.8` | `-92.7` | `-135.0` | `-187.7` | `-153.2` | `-117.1` | `-90.5` | `+11.2` | negative | **indeterminate** |
| `nGW_KP19_hi` | `-200.4` | `-205.0` | `-146.8` | `-220.7` | `-188.1` | `-169.3` | `-180.6` | `-156.0` | `+36.7` | negative | **indeterminate** |
| `nGW_FL21_hi` | `-255.7` | `-259.4` | `-257.6` | `-278.3` | `-196.0` | `-261.4` | `-180.6` | `-199.2` | `+80.9` | negative | **indeterminate** |

- **Exact diagnosis of `nGW_KP19_mid` sign flip, structural robustness, and 11-regime MC uncertainty:** Under `KP19_mid`, only `TTL_bg` (`0.160`), `TTL_conv` (`0.065`), and `SH_polar` (`0.067`) shift significantly into homogeneous freezing. On `vec_3band`, the global delta (`-8.1 mW m^-2`) is `TTL_bg (+7.92) + TTL_conv (+3.22) + SH_polar (-19.24)`. Separating polar `60–90°S` (`vec_5band`, where Beer Fig. 8a rebounds to `-133.8 mW m^-2` at `50 cm/s`) reduces `SH_polar` to `-9.96`, flipping the sum to **`+1.2 mW m^-2`**. Separating equatorial TTL `|lat|<=15°` (`vec_6band`, where Beer Fig. 8a reaches `+207.8 mW m^-2` at `50 cm/s`) raises `TTL_bg + TTL_conv` to `+51.30`, yielding **`+41.3 mW m^-2`**. Three additional structural checks in [forcing_table_sensitivity.json](data/forcing_table_sensitivity.json) confirm this mechanism: mapping each of the 11 regimes directly onto Beer Fig. 8 averaged within `±7.5°` of its latitude (`local_lat11`) gives **`+39.6 mW m^-2`** for `KP19_mid` (`+15.7` `KP19_lo`, `+11.5` `FL21_lo`, and `-103.3` to `-279.8` for stronger central/high models), whereas continuous `cos(lat)` exact `±30°` integration (`cont_3band`, `-6.8`) and rescaling Fig. 8g `f_hom` to Fig. 7g's 600 hPa global mean (`f7scaled_3band`, `-8.1`) stay close to `vec_3band`. Propagating all 11 regimes' `f_hom_se` simultaneously via a 10,000-draw parametric bootstrap shows that even on `vec_3band` alone, the 95% MC confidence interval straddles zero for `KP19_mid` (`[-18.5, +11.3] mW m^-2`; `vec_5band` `[-19.4, +11.1]`, `vec_6band` `[+19.3, +50.3]`) and `FL21_lo` (`[-54.0, +17.7]`), while remaining strictly negative on all three zonal tables for every stronger central/reduced-INP/high-amplitude case (`OU30_mid` `[-153.2, -52.7]` through `FL21_hi` `[-263.1, -201.1]`). Substituting the high-sample `n_ens=2000` `SH_polar` estimate (`f_hom = 0.687 ± 0.129` from [convergence_hom.json](data/convergence_hom.json)) changes `KP19_mid` delta to `-9.1` (`vec_3band`), `-13.8` (`vec_5band`, flipping to `+2.4` at `+1 SE`), and `+26.4 mW m^-2` (`vec_6band`, staying `+24.6` to `+42.6` across `±1 SE`). Under `noAmSu`/`onset` on `vec_3band`, `NH_polar` (`-69.3`), `SH_storm` (`-44.5`), `SH_polar` (`-19.2`), and `TR` (`+11.1`) sum to `-121.9 mW m^-2`.
- **Regional asymmetry, clip fractions, and Jacobian leverage (`vec_3band`):**
  - Tropics (`50%` area) turn positive under waves (`-4.9 -> +17.3` `KP19_mid`, `+42.5 mW m^-2` `KP19_hi`), while extratropics drive all negative forcing deltas (`SH`: `-96.8 -> -173.7` to `-367.8`; `NH`: `-234.9 -> -512.1` to `-1094.6 mW m^-2`).
  - `vec_3band` endpoint clip areas (`f_hom <= lo / >= hi`): `ref_EMAC` `0.902/0.098`, `ref_EMAC_sig5` `0.677/0.098`, `KP19_lo` `0.677/0.163`, `KP19_mid` `0.610/0.390`, `KP19_hi` `0.060/0.700`, `OU30_mid` `0.300/0.478`, `Nfilt_mid` `0.300/0.633`, `KP19_2ta` `0.060/0.700`, `FL21_lo` `0.434/0.323`, `FL21_mid` `0.300/0.700`, `FL21_hi` `0.000/0.940`, `Burst_mid` `0.000/0.700`, `noAmSu`/`onset` `0.300/0.612`. **`w_rms` interpolation has `0.00/0.00` clipping across all 14 configurations.**
  - Steep `vec_3band` segment Jacobians (`dERF / df_hom`): `NH` has slopes `+51,988` (`w=1->5`), **`-22,073`** (`5->10`), **`-17,409`** (`10->20`), and `-2,117 mW m^-2` per unit `f_hom` (`20->50`); `SH` has `+68`, **`-23,465`**, `-1,526`, and `+488`; `TR` has `+2,677`, `+1,407`, `-25`, and `-86`.
- **Method B kernel sensitivity ([rt_sensitivity.json](data/rt_sensitivity.json), [fig4_radiative_forcing.png](figures/fig4_radiative_forcing.png)c):** Baseline `delta(nGW-ref) = +10.66 mW m^-2`; sweeping `g_vis`, `Ta2`, `mu0`, `alpha_sfc`, `T_bg`, `gamma_IR`, `f_c` stays strictly positive in **`+6.64` to `+14.70 mW m^-2`**.
- **Kurtosis labeling (`fig6a`):** Theoretical excess kurtosis values (`OU30: 0.0`, `KP19: 3.0`, `FL21: 3.0` [1e6-pt emp `2.21`], `StrExp_b0.7: 8.1` [emp `8.74`], `Burst: 36.9` [emp `36.77`]).
- **Key limitations / weakest step:** (1) Offline parcel/column + RT, no interactive 3D GCM feedbacks or anvil detrainment; (2) observational uncertainty in non-TTL GW $\sigma_w$, spectral cutoff, and intermittency; (3) INP phase/coating deactivation and spatial heterogeneity (`beer_reconcile` `ev` remains `2.5–6.8×` above Beer Fig. 7g at `w=5–20 cm/s`); (4) `O(dt)` bias in strong-updraft `N_hom` (`+13.9%` at `1.0 s`, `+5.9%` at `0.5 s`); (5) high MC variance in transitional regimes (`SH_polar` $\pm 0.40$ at `n=250`), steep Method A extratropical Jacobians and endpoint clipping, and sign dependence on both lookup-table banding (`KP19_mid`, `KP19_lo`, `FL21_lo`) and estimation method (Method A vs Method B).

---

## 6. Files and Exact Reproduction

- [cirrus_parcel.c](cirrus_parcel.c) — compiled C fixed-bin (`N_R=160` per origin) parcel model
- [extract_beer2024_vectors.py](extract_beer2024_vectors.py) — traceable vector extractor for Beer et al. (2024) Fig. 7 and Fig. 8 Copernicus PDFs
- [radiative_forcing.py](radiative_forcing.py) — Method A (loaded directly from `data/beer2024_fig8_digitized.json`) and Method B two-stream RT kernel
- [forcing_table_sensitivity.py](forcing_table_sensitivity.py) — Method A lookup-table sensitivity, sign-stability audit, and `f_hom` decomposition
- [validate_model.py](validate_model.py), [run_global_study.py](run_global_study.py), [beer_reconcile.py](beer_reconcile.py), [matched_tau_ablation.py](matched_tau_ablation.py), [run_active_conv.py](run_active_conv.py), [convergence_and_plots.py](convergence_and_plots.py)
- `data/*.json` (`beer2024_fig8_digitized`, `forcing_table_sensitivity`, `validation`, `study_results`, `convergence`, `convergence_hom`, `beer_reconcile`, `matched_tau`, `ttl_inp_1000`, `rt_sensitivity`)
- `figures/fig1..fig7*.png` (all 7 figures generated directly from `data/*.json`)

**Reproduce (`1` CPU core):** Run `bash reproduce.sh` inside this folder. To verify the Beer (2024) lookup-table extraction and sensitivity audit alone in `< 5 s`, run `python3 extract_beer2024_vectors.py --fetch` followed by `python3 forcing_table_sensitivity.py`.

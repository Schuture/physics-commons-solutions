# PC-004221: Coronal Sources of Slow Alfvénic Solar-Wind Streams Tested Against Multi-Spacecraft Heavy-Ion Composition and PFSS Mapping Uncertainty

## 1. Executive Summary & Core Claims

Slow Alfvénic solar wind (SASW) consists of solar wind streams that are slow for their heliocentric distance yet dominated by outward-propagating Alfvénic fluctuations ($\sigma_c \ge 0.7$, $C_{vB} \ge 0.7$). Using **three independent live spacecraft heavy-ion datasets across two contrasting solar-cycle phases**—(i) **Solar Orbiter** SWA-HIS (10-min heavy ions, v04) + SWA-PAS + MAG across 357 overlapping days of the Solar Cycle 25 rising phase (`2022-01-19` to `2023-04-27`, $r \in [0.296, 1.010]\,\mathrm{AU}$, $|\lambda_{\rm sc}| \le 8.0^\circ$, $N = 5,313$ valid 1-hr windows; $N = 1,590$ polarity-verified SASW hours grouped into $207$ independent coherent SASW streams), (ii) an independent 1 AU rising-phase cross-check from **ACE** SWICS (`sw2_h3`) + MFI + SWEPAM over the exact same epoch (`2022-01-01` to `2023-04-26`, $N = 394$ polarity-verified 2-hr SASW bins / $85$ streams), and (iii) a deep Solar Cycle 23/24 minimum cross-epoch benchmark from pre-anomaly gold-standard **ACE** SWICS (`swi_h2`) + MFI + SWEPAM (`2009-01-01` to `2009-12-27`, $N = 290$ polarity-verified 2-hr SASW bins / $56$ streams)—coupled to an **exact spectral spherical-harmonic Potential Field Source Surface (PFSS) solver** evaluated on **865 live daily NISP GONG `mrzqs` synoptic magnetograms** across a **36-member uncertainty ensemble** ($R_{\rm ss} \in \{1.5, 2.0, 2.5, 3.0\}\,R_\odot \times \ell_{\max} \in \{30, 60, 90\} \times v_{\rm bal} \in \{0.9, 1.0, 1.1\}\,v_R$, plus $\pm 2\text{-day}$ magnetogram epoch shifts and full-sphere polar-cap connectivity masks), we establish four quantitative, scope-bounded findings:

1. **Coronal Source Topology of SASW Switches Dramatically with Solar Cycle Phase (and Answers the Polar-CH Boundary Question):**
   - **Rising-to-Maximum Phase (`2022–2023`, tilted dipole $\beta \sim 35^\circ\text{--}60^\circ$, strong mid-latitude active regions):** Ecliptic SASW is supplied almost entirely ($\approx 96\%$) by two low-to-mid-latitude open-field topologies: **over-expanded low-latitude coronal holes / CH boundaries / pseudostreamer corridors** (`LowLat_CH`: `51.6%` [95% Wilson CI `49.1%–54.0%`] of SolO SASW bins / `59.2%` at high stability / `47.8%` of 207 streams; ACE 2022–2023: `61.9%` bins / `71.1%` high-stab / `61.2%` of 85 streams, with `92%–93%` of `LowLat_CH` SASW exhibiting high expansion $f_{\rm ss} \ge 15$ or squashing $\log_{10} Q \ge 2.0$) and **strong-field active-region peripheries** (`AR_highB0`, $|B_{0,\rm raw}| \ge 30\text{ G}$: `44.7%` [CI `42.3%–47.2%`] of SolO bins / `38.2%` high-stab / `48.3%` streams; ACE 2022–2023: `34.8%` bins / `27.6%` high-stab / `35.3%` streams), with only `3.3%–3.7%` mapping to the helmet streamer belt / HCS (`Streamer_HCS`, $\theta_{\rm HCS} < 8^\circ$). **High-latitude polar coronal hole boundaries ($|\lambda_0| > 45^\circ$) contribute `0.0%`** (`0/1,590` SolO bins, 95% upper bound `< 0.23%`; `0/394` ACE bins, 95% upper bound `< 0.96%`), and low-latitude extensions topologically connected to the polar caps ($|\lambda| \ge 60^\circ$) account for only `1.6%` (SolO) and `7.9%` (ACE), because strong active-region multipoles and large dipole tilt magnetically shield the ecliptic from shrinking polar holes.
   - **Deep Solar Minimum (`2009`, strong axial dipole, spotless low latitudes):** Active-region SASW disappears (`1.0%` bins, `0.0%` at high stability), while **boundaries of large polar coronal holes (`Polar_CH`, $|\lambda_0| > 45^\circ$, median $|\lambda_0| = 65.3^\circ$, extreme expansion $f_{\rm ss} = 75.5$)** emerge as a major source supplying **`23.4%` [CI `18.9%–28.7%`] of polarity-verified SASW bins (`26.8%` = `15/56` independent streams; `15.4%` at high stability; `28.2%` topologically connected to the polar cap at $R_{\rm ss}=2.5\,R_\odot$)** alongside `LowLat_CH` (`71.7%`). However, this polar-CH fraction is **strongly $R_{\rm ss}$-sensitive** (`0.0%` at $1.5\,R_\odot$, `1.1%` at $2.0\,R_\odot$, `27.0%` at $2.5\,R_\odot$, `60.2%` at $3.0\,R_\odot$), quantifying why fixed-$R_{\rm ss}$ models diverge on polar-CH contributions. Pre-anomaly ACE `swi_h2` composition confirms that 2009 `Polar_CH` SASW retains cool solar-minimum coronal-hole-scale absolute $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.0399$ (far below the canonical $0.145$ threshold), yet is significantly elevated in charge states and FIP bias relative to 2009 polar-CH fast wind (`2.8×` higher $\mathrm{O}^{7+}/\mathrm{O}^{6+}$, $p = 1.6 \times 10^{-7}$; `2.7×` higher $\mathrm{C}^{6+}/\mathrm{C}^{5+}$, $p = 5.3 \times 10^{-8}$; `+29%` higher $\mathrm{Fe/O}$, $p = 9.5 \times 10^{-5}$), matching 2009 solar-minimum slow wind ($\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.0411$, $\mathrm{Fe/O} = 0.1119$, $p = 0.75, 0.10$)—consistent with over-expanded polar-CH boundaries bordering the quiet-Sun streamer belt.

2. **Apparent Active-Region (`AR_highB0`) SASW Requires Closed-Loop / Interchange-Reconnection Plasma—Strongly Supported by Stability-Amplified Heavy-Ion Composition Across Two Independent Spacecraft:**
   - Testing Ervin et al. (2024a)'s untested PSP hypothesis directly against frozen-in heavy-ion composition shows a decisive **mapping-stability amplification** across both Solar Orbiter (`0.30–1.01 AU`) and ACE (`1.0 AU`):
     - When PFSS ensemble mappings are **unstable/ambiguous** (`topo_stability < 0.75`), the composition difference between `AR_highB0` and `LowLat_CH` SASW **vanishes or reverses** (SolO $\mathrm{O}^{7+}/\mathrm{O}^{6+}$: Cliff's $\delta = -0.20$; ACE $\mathrm{O}^{7+}/\mathrm{O}^{6+}$: $p = 0.14$; ACE $\mathrm{Fe/O}$: $p = 0.095$), showing why single-$R_{\rm ss}$ PFSS mappings dilute composition contrasts.
     - Restricting to **high-stability consensus mappings (`topo_stability >= 0.75`, and `>= 0.90`)** causes the charge-state and low-FIP enhancements in `AR_highB0` SASW over `LowLat_CH` SASW to **increase monotonically across every tracer on both spacecraft**:
       - **Solar Orbiter SWA-HIS (`stab >= 0.75`, $n = 348$ vs $539$ hrs):** $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.2137$ vs $0.1397$ (`1.53×`, $\delta = +0.61$, MW $p = 7.78 \times 10^{-54}$; rises to $\delta = +0.67$ at `stab >= 0.90`), $\mathrm{C}^{6+}/\mathrm{C}^{5+} = 1.450$ vs $1.173$ ($\delta = +0.37$, $p = 1.48 \times 10^{-20}$), $\mathrm{C}^{6+}/\mathrm{C}^{4+} = 6.61$ vs $5.11$ ($\delta = +0.37$, $p = 5.28 \times 10^{-21}$), $\langle Q_{\rm Fe}\rangle = 10.03$ vs $9.81$ ($\delta = +0.22$, $p = 3.92 \times 10^{-8}$), $\mathrm{Fe/O} = 0.0824$ vs $0.0680$ (`1.21×`, FIP bias `1.40` vs `1.16`, $\delta = +0.34$, $p = 1.42 \times 10^{-17}$; rises to `0.0911 vs 0.0673`, $\delta = +0.46$ at `stab >= 0.90`), $\mathrm{Mg/O} = 0.2027$ vs $0.1563$ (`1.30×`, $\delta = +0.58$, $p = 2.07 \times 10^{-48}$), and $\mathrm{Si/O} = 0.1401$ vs $0.1325$ ($\delta = +0.25$, $p = 1.86 \times 10^{-10}$). Crucially, all three low-FIP ratios in `AR_highB0` SASW reach values indistinguishable from non-Alfvénic slow wind `SSW` ($\mathrm{Fe/O} = 0.0832$, $p = 0.48$; $\mathrm{Mg/O} = 0.2150$; $\mathrm{Si/O} = 0.1402$).
       - **High-FIP Negative Control ($\mathrm{C/O}$):** Unlike the three low-FIP species ($\mathrm{Fe, Mg, Si}$), the high-FIP ratio $\mathrm{C/O}$ (C: $11.3\text{ eV}$, O: $13.6\text{ eV}$) remains **invariant** between `AR_highB0` and `LowLat_CH` SASW (`0.5815 vs 0.5771`, ratio `1.008`, cluster-bootstrap $p = 0.70$; high-stab streams `0.5814 vs 0.5756`, MW $p = 0.960$), ruling out generic instrumental or mass-dependent bias and isolating genuine coronal FIP fractionation (which requires multi-day confinement on closed magnetic loops; Laming 2015, 2017).
       - **Independent ACE 1 AU Cross-Check (`sw2_h3`, `stab >= 0.75`, $n = 63$ vs $162$ bins):** Confirms elevated $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.1033$ vs $0.0617$ (`1.67×`, $\delta = +0.26$, $p = 2.00 \times 10^{-3}$; jumping to `0.1763 vs 0.0573`, `3.08×`, $\delta = +0.50$, $p = 2.35 \times 10^{-5}$ at `stab >= 0.90`) and strongly enhanced $\mathrm{Fe/O} = 0.3794$ vs $0.2542$ (`1.49×`, $\delta = +0.63$, $p = 1.88 \times 10^{-13}$; jumping to `0.3977 vs 0.2302`, `1.73×`, $\delta = +0.80$, $p = 1.84 \times 10^{-11}$ at `stab >= 0.90`—exceeding even `SSW` at `0.2847`, $p = 4.1 \times 10^{-9}$, the classic active-region closed-loop FIP enhancement).

3. **Robustness Against Autocorrelation, Speed Confounding, Pixel Sampling, and Classification Thresholds:**
   - **Independent Coherent Streams & Cluster Block Bootstrap:** Restricting to independent high-stability SASW stream events (SolO: $49$ `AR_highB0` vs $62$ `LowLat_CH`; ACE 2022–2023: $15$ vs $35$) confirms significant enhancements on **both** spacecraft (SolO: $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ $\delta = +0.60, p = 7.07 \times 10^{-8}$; $\mathrm{C}^{6+}/\mathrm{C}^{4+}$ $\delta = +0.43, p = 1.12 \times 10^{-4}$; $\mathrm{Fe/O}$ $\delta = +0.37, p = 7.84 \times 10^{-4}$; $\mathrm{Mg/O}$ $\delta = +0.64, p = 8.84 \times 10^{-9}$; $\mathrm{Si/O}$ $\delta = +0.46, p = 3.27 \times 10^{-5}$; $\mathrm{C/O}$ $\delta = -0.01, p = 0.960$; ACE: $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ $p = 0.048$, $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ $p = 0.029$, $\mathrm{Fe/O}$ $\delta = +0.59, p = 1.03 \times 10^{-3}$). Stream-cluster block bootstrapping (71 AR vs 98 CH clusters, 3,000 resamples) yields 95% CIs strictly above zero for $\mathrm{O}^{7+}/\mathrm{O}^{6+}$, $\mathrm{C}^{6+}/\mathrm{C}^{5+}$, $\mathrm{C}^{6+}/\mathrm{C}^{4+}$, $\mathrm{Fe/O}$, $\mathrm{Mg/O}$, and $\mathrm{Si/O}$, and spanning zero for negative-control $\mathrm{C/O}$ (`[-0.0258, +0.0354]`, $p = 0.70$).
   - **Speed-Matched & Partial-Correlation Controls:** Within a narrow speed-matched slice ($350 \le v_R \le 420\,\mathrm{km\,s^{-1}}$, median $v_R = 382.3$ vs $389.8\,\mathrm{km\,s^{-1}}$, $p = 0.057$), every charge-state and low-FIP elevation persists at full strength ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$: `0.2210 vs 0.1469`, $\delta = +0.59, p = 3.35 \times 10^{-27}$; $\mathrm{Fe/O}$: `0.0831 vs 0.0656`, $\delta = +0.43, p = 4.10 \times 10^{-15}$; $\mathrm{Mg/O}$: $\delta = +0.58, p = 9.92 \times 10^{-26}$; $\mathrm{C/O}$: $p = 0.375$). Partial Spearman correlations controlling for $(v_R, r_{\rm AU})$ confirm significant positive correlations of `frac_ar30` and $|B_0|$ with $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and $\mathrm{Fe/O}$ on both SolO and ACE, and all conclusions survive every perturbation across $\sigma_c \in \{0.6, 0.7, 0.8\}$, $v_{\rm cut}$, $|B_0| \in \{20, 30, 50\}\text{ G}$, spectral $|B_{0,\rm spec}| \ge 20\text{ G}$, 30-min sub-windows, HIS `QF <= 1`, ICME inclusion, and inner ($<0.6$ AU) vs outer ($\ge 0.6$ AU) radial splits.

4. **Low-$B_0$ Coronal-Hole SASW Is Over-Expanded Boundary / Pseudostreamer Open Flux, Hotter Than Fast Wind Yet Photospheric in Low-FIP Composition:**
   - Over `92%–93%` of `LowLat_CH` SASW maps to high-expansion ($f_{\rm ss} \ge 15$) or high-squashing ($\log_{10} Q \ge 2.0$) coronal-hole boundaries/pseudostreamer corridors rather than CH cores ($f_{\rm ss} = 24.8\text{--}33.5$ vs $11.3$ in CH cores). Its charge-state ratio ($\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.1397$ on SolO high-stab) sits right at the classical CH/non-CH boundary ($0.145$; Zhao et al. 2009), significantly above `FSW_CH` (`0.0587` across all polarity-matched `FSW_CH`, $n = 1,131$, $\delta = +0.74$), while its low-FIP abundances remain photospheric/CH-like ($\mathrm{Fe/O} = 0.0680$, $\mathrm{Mg/O} = 0.1563$ vs `FSW_CH` $\mathrm{Mg/O} = 0.1646$), confirming an open-field over-expanded CH-boundary origin with low-height heating rather than long-lived closed-loop trapping.

---

## 2. Literature Context & What Is New Here

*(All cited 2023–2025 papers below were downloaded and verified directly in `.tmp/papers/` or `.tmp/PC-004221/`.)*

- **Raouafi et al. (2023, *Space Sci. Rev.* 219, 8; `arXiv:2301.02727`)** posed the coronal origins of slow Alfvénic wind as an open inner-heliosphere question.
- **Bourouaine et al. (2024, *ApJL* 967, L19; `arXiv:2403.17352`)** showed that reflection-driven imbalanced Alfvén-wave turbulence accounts for proton heating in SASW across $0.06\text{--}1\text{ AU}$, without identifying the coronal magnetic topologies.
- **Ervin et al. (2024b, *ApJ* 969, 83; `arXiv:2309.07949`)** and **Rivera et al. (2025, *ApJ* 980, 70; `arXiv:2501.02163`)** studied a **single** Feb 2022 PSP–Solar Orbiter conjunction, linking one SASW stream to an over-expanded CH boundary with low $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ and near-photospheric $\mathrm{Fe/O}$.
- **Ervin et al. (2024a, *ApJ* 975, 156; `arXiv:2407.09684`)** mapped **10 PSP SASW** (+ 5 FSW) streams within $40\,R_\odot$ with PFSS ($R_{\rm ss} = 2.5\,R_\odot$), proposing a dichotomy between low-$B_0$ ($<30\text{ G}$) over-expanded CH-boundary SASW and high-$B_0$ ($>30\text{ G}$, 3 of 10 streams) active-region-periphery SASW. Because PSP carries no heavy-ion spectrometer, Ervin et al. (2024a, Sec. 4.2 & 5) explicitly left the closed-loop/interchange-reconnection hypothesis for high-$B_0$ SASW untested against charge states and FIP bias, calling directly for Solar Orbiter SWA-HIS tests.
- **D'Amicis et al. (Dec 2025, *A&A*; `arXiv:2512.20098`)** analyzed **5 individual streams** over a 19-day inbound Solar Orbiter pass (`2022-09-14` to `2022-10-02`, $0.59\text{--}0.38\text{ AU}$: 1 Fast, 3 SASW `AS1–AS3`, 1 moderate-fast `FH`) using SWA-PAS/EAS/HIS and fixed-$R_{\rm ss}=2.5\,R_\odot$ PFSS, showing `AS1–AS3` mapped to a pseudostreamer and a negative-polarity CH crossing a pseudostreamer with charge states intermediate between FSW and SSW. They did not analyze active-region high-$B_0$ SASW, polar CH boundaries, a multi-rotation catalogue, PFSS $R_{\rm ss}/\ell_{\max}$ uncertainty ensembles, or FIP bias, concluding explicitly that *"more statistics is needed"*.
- **Alterman & D'Amicis (2025; `arXiv:2508.20391`)** studied helium abundance $A_{\rm He}$ and hydrogen compressibility vs $|\sigma_c|$ without PFSS coronal-topology mapping or heavy-ion charge states/FIP bias.

**What is new here:** To our knowledge, this is the first **multi-spacecraft, two-solar-cycle-epoch statistical heavy-ion composition + 36-member PFSS uncertainty-ensemble test** of SASW coronal sources ($N = 2,274$ polarity-verified SASW intervals / $348$ independent SASW streams across SolO 2022–2023, ACE 2022–2023, and ACE 2009). It directly addresses both open questions in PC-004221: (1) quantifying the **solar-cycle-dependent polar-CH boundary contribution** (`0.0%` in 2022–2023 rising phase vs `23.4%` [`0%–60%` across $R_{\rm ss} = 1.5\text{--}3.0\,R_\odot$] in 2009 solar minimum, verified against pre-anomaly ACE `swi_h2`), and (2) providing strong multi-spacecraft observational evidence via **mapping-stability stratification, speed-matched controls, independent stream inference, multi-element low-FIP tracers ($\mathrm{Fe/O, Mg/O, Si/O}$), high-FIP negative control ($\mathrm{C/O}$), and independent ACE 1 AU replication** that stable high-$B_0$ AR-periphery SASW carries genuine closed-loop / interchange-reconnection heavy-ion plasma rather than PFSS mis-mapping artifacts.

---

## 3. Methodology & Exact Numerical Validation

### 3.1 Datasets, Synchronized Windows, and Outward Alfvénicity Classification

All raw data were fetched live from NASA SPDF HTTPS, NISP GONG, and NASA JPL Horizons (`fetch_data.py`, `run_solar_min_2009.py`, `build_catalogue.py`):

1. **Solar Orbiter (`2022-01-19` to `2023-04-27`, 357 overlapping days, $r \in [0.296, 1.010]\text{ AU}$, $|\lambda_{\rm sc}| \le 8.0^\circ$):**
   - **SWA-HIS L3 v04** (`his-comp-10min`, 10-min cadence): `O7_O6_RATIO`, `C6_C5_RATIO`, `C6_C4_RATIO`, `FE_O_ABUN`, `MG_O_ABUN`, `SI_O_ABUN`, `C_O_ABUN`, `O_AVE_CHARGE`, `C_AVE_CHARGE`, `FE_AVE_CHARGE`. Strict species-level quality flag `*_QF == 0` (good) is required (with `*_QF <= 1` verified in sensitivity checks); hourly medians require $\ge 2$ valid 10-min accumulations. Photosphere-normalized FIP biases use Asplund et al. (2021) values $(\mathrm{Fe/O})_\odot = 10^{7.46-8.69} = 0.05888$, $(\mathrm{Mg/O})_\odot = 10^{7.55-8.69} = 0.07244$, $(\mathrm{Si/O})_\odot = 10^{7.51-8.69} = 0.06607$ (matching Ervin et al. 2024b).
   - **MAG L2 1-min** (`rtn-normal-1-minute`, `QUALITY_FLAG >= 2`) synchronized on exact UT 1-minute bins with **SWA-PAS L2** (`pas-grnd-mom`, 4-s cadence filtered on `quality_factor < 0.2`, $N_p > 0$, $80 < V_R < 1500\text{ km s}^{-1}$). Non-overlapping 1-hour windows require $\ge 40$ synchronized 1-min samples (`N = 5,313` valid hours).
2. **ACE 1 AU Rising Phase (`2022-01-01` to `2023-04-26`, 485 overlapping days, $r \in [0.974, 1.007]\text{ AU}$):**
   - **SWICS `sw2_h3`** (2-hr cadence, `*_qual == 0`: `O7to6`, `C6to5`, `FetoO`, `avqFe`) matched with 1-min binned **MFI `mfi_h0`** (`Q_FLAG == 0`, `BGSEc`) and **SWEPAM `swe_h0`** (`V_GSE`, `Np`, `Tpr`, `alpha_ratio`), requiring $\ge 60$ 1-min samples per 2-hr window (`N = 1,651` valid 2-hr bins). Coordinate mapping GSE $\to$ approximate RTN ($R = -X_{\rm GSE}, T = -Y_{\rm GSE}, N = +Z_{\rm GSE}$) was verified directly on live SWEPAM `V_GSE` vs `V_RTN` (`max |-V_X - V_R| = 0.094 km/s`, `0.02%`). Note that post-2011 `sw2_h3` carries a known systematic scale offset in absolute `Fe/O` (yielding higher absolute `Fe/O` than SolO HIS and pre-anomaly `swi_h2`), so ACE 2022–2023 `Fe/O` tests rely strictly on relative within-instrument comparisons.
3. **ACE 1 AU Deep Solar Minimum (`2009-01-01` to `2009-12-27`, 365 overlapping days, $r \in [0.974, 1.007]\text{ AU}$):**
   - Pre-anomaly triple-coincidence **SWICS `swi_h2`** (1-hr cadence, `*_qual == 0`: `O7to6`, `C6to5`, `C6to4`, `FetoO`, `avqFe`, `avqO`, `avqC`) paired into non-overlapping 2-hr windows matching ACE 2022–2023 cadence (`N = 1,827` valid 2-hr bins).
4. **Ephemeris:** Exact hourly heliocentric distance and `IAU_SUN` Carrington sub-observer coordinates (`ObsSub-LON`, `ObsSub-LAT`, `delta`) fetched directly from NASA JPL Horizons (`CENTER='500@-144'` for SolO, `'500@-92'` for ACE) and cross-verified against Earth's GONG FITS header `MAPL0` / `CRNOW` (`median |diff| < 0.3°`, `max < 0.9°` due to L1 halo offset and GONG integer-degree/minute header rounding).
5. **Outward Alfvénicity, Parker Polarity, ICME Flagging, and Coherent Stream Grouping:**
   - Within each window, we convert $\mathbf{B}$ to Alfvén velocity units $\mathbf{b} = 21.8121\,\mathbf{B}[\mathrm{nT}]/\sqrt{\bar{N}_p[\mathrm{cm}^{-3}]}\,\mathrm{km\,s^{-1}}$ and project $\langle\mathbf{B}\rangle$ onto the local outward Parker-spiral unit vector $\hat{\mathbf{p}} = (\cos\phi_P, \sin\phi_P, 0)$ where $\tan\phi_P = -\Omega_\odot r\cos\lambda / v_R$ ($\Omega_\odot = 2\pi / 25.38\text{ d}$). Clean unipolar intervals (`pol_clean`) require $\mathrm{sign}(B_{\rm Parker}) = \mathrm{sign}(\langle B_R\rangle)$, $|\cos\theta_P| \ge 0.3$, and Parker-projection sign steadiness $\ge 0.6$.
   - Outward-rectified Elsässer fields $\mathbf{z}^\pm = \delta\mathbf{v} \mp s_P \delta\mathbf{b}$ ($s_P = \mathrm{sign}(B_{\rm Parker})$) yield normalized outward cross helicity $\sigma_c = (\langle|\mathbf{z}^+|^2\rangle - \langle|\mathbf{z}^-|^2\rangle)/(\langle|\mathbf{z}^+|^2\rangle + \langle|\mathbf{z}^-|^2\rangle)$, residual energy $\sigma_R = (\langle|\delta\mathbf{v}|^2\rangle - \langle|\delta\mathbf{b}|^2\rangle)/(\langle|\delta\mathbf{v}|^2\rangle + \langle|\delta\mathbf{b}|^2\rangle)$, and density-independent vector correlation $C_{vB} = -s_P \langle\delta\mathbf{v}\cdot\delta\mathbf{b}\rangle/\sqrt{\langle|\delta\mathbf{v}|^2\rangle\langle|\delta\mathbf{b}|^2\rangle}$.
   - **Cross-check against published SWA-EAS 70 eV strahl polarity (D'Amicis et al. 2025, `arXiv:2512.20098`):** Across all 4 published Sept 2022 intervals (`Fast`, `AS1`, `AS2`, `AS3`; $N = 134$ clean hours), our `pol_parker` agrees `100.0%` (`134/134` hours) with the published SWA-EAS electron strahl polarity (`+1, +1, -1, -1`).
   - **Wind classification:** Distance-adapted slow/fast boundary for SolO is $v_{\rm cut}(r) = 400 + 100\,r_{\rm AU}\text{ km s}^{-1}$ (`430 km/s` at $0.30\text{ AU} \to 500\text{ km/s}$ at $1.00\text{ AU}$; tested against fixed $450$ and $500\text{ km s}^{-1}$); at 1 AU (ACE), $v_{\rm cut} = 500\text{ km s}^{-1}$ (tested against $450\text{ km s}^{-1}$). Nominal `SASW` requires $v_R < v_{\rm cut}$, $\sigma_c \ge 0.7$, and $C_{vB} \ge 0.7$ on SolO ($\sigma_c \ge 0.6, C_{vB} \ge 0.6$ on ACE 1 AU due to radial Alfvénicity decay, also tested at $\ge 0.7$); `SSW` requires $v_R < v_{\rm cut}$ and $|\sigma_c| < 0.4$; `FSW` has $v_R \ge v_{\rm cut}$; intermediate Alfvénicity slow wind is tagged `SW_int`. Candidate ICMEs ($\langle Q_{\rm Fe}\rangle > 12.0$ or $\mathrm{O}^{7+}/\mathrm{O}^{6+} > 6.008\exp(-0.00578\,v_R)$) are excluded from the primary sample (`528` SolO hrs, `87` ACE22 bins, `0` ACE09 bins) and verified in sensitivity tests.
   - **Independent Coherent Streams:** To eliminate serial autocorrelation in hypothesis tests, contiguous same-class, same-polarity windows (allowing $\le 1$-bin gap, minimum duration $\ge 2$ bins; also checked at $\ge 3$ bins) are aggregated into independent stream events (`207` SolO, `85` ACE22, `56` ACE09 polarity-matched SASW streams).

### 3.2 Exact Spectral Spherical-Harmonic PFSS Solver & Validation Suite

In `pfss_spectral.py`, we solve $\mathbf{B} = -\nabla\Phi$, $\nabla^2\Phi = 0$ on $r \in [1, R_{\rm ss}]$ with $B_r(1, \theta, \phi) = B_0(\theta, \phi) - \overline{B_0}$ (exact equal-area monopole removal on GONG `CRLT-CEA` maps) and $\Phi(R_{\rm ss}, \theta, \phi) = 0$. Using orthonormalized real associated Legendre functions $\bar{P}_\ell^m(\mu)$ via stable 3-term recurrences and overflow-free radial kernels ($\rho_1 = 1/r \le 1$, $\rho_s = r/R_{\rm ss} \le 1$, $\alpha = 1/R_{\rm ss}$, $d_\ell = (\ell+1) + \ell\alpha^{2\ell+1}$):
$$f_\ell^{\rm rad}(r) = \frac{(\ell+1)\rho_1^{\ell+2} + \ell\alpha^{\ell+2}\rho_s^{\ell-1}}{d_\ell}, \qquad f_\ell^{\rm pot}(r) = \frac{\rho_1^{\ell+2} - \alpha^{\ell+2}\rho_s^{\ell-1}}{d_\ell}.$$
Every GONG `mrzqs` FITS header (`CRVAL1`, `CRPIX1`, `CDELT1`, `CRVAL2`, `CRPIX2`, `CDELT2`, `LONG0`) is parsed dynamically to handle the varying Carrington left-edge longitude (`LONG0`). Field lines are integrated inward from $r = R_{\rm ss}$ to $r = 1.0\,R_\odot$ in **Cartesian coordinates** (eliminating polar singularities) via 4th-order Runge-Kutta (`@njit`, single-threaded), using exact $10^{-13}$ radial harmonic pruning (`l_eff(r)`) and exact separable `irfft` evaluation of $B_r(R_{\rm ss})$ (`max err = 1.80 × 10^{-16}` vs pointwise evaluation) for HCS angular distance $\theta_{\rm HCS}$.

**Table 1: Analytical Multipole Validation (`pfss_validation.json`, $R_{\rm ss} = 2.5\,R_\odot$, 4th-order FD $\epsilon = 10^{-5}$)**

| Analytical Mode | $(\ell, m)$ | `lstsq` Coeff Err | Tangential BC Err at $R_{\rm ss}$ | $|\nabla\cdot\mathbf{B}|/|\mathbf{B}|$ | $|\nabla\times\mathbf{B}|/|\mathbf{B}|$ | Exact Analytical Field / Tracer Check |
|---|---|---|---|---|---|---|
| Dipole | $(1, 0)$ | `2.22e-14` | `0.0` | `1.89e-11` | `5.15e-11` | Field err `1.78e-15`; footpoint $\Delta\lambda_0 = 4.64\times 10^{-8\circ}$, $\Delta\phi_0 = 2.84\times 10^{-14\circ}$; $f_{\rm ss}$ rel err `8.83e-10` |
| Quadrupole | $(2, 1)$ | `8.88e-15` | `1.07e-17` | `8.92e-12` | `8.72e-11` | Interior $\nabla\cdot\mathbf{B}=0$, $\nabla\times\mathbf{B}=0$ to FD truncation |
| Octupole | $(3, 2)$ | `2.22e-15` | `4.08e-18` | `7.73e-11` | `1.11e-10` | Interior $\nabla\cdot\mathbf{B}=0$, $\nabla\times\mathbf{B}=0$ to FD truncation |
| Real GONG (`2022-03-01`, $\ell_{\max}=60$) | — | — | `0.0` | `2.60e-10` | `1.07e-10` | CEA quad vs 180-node Gauss-Legendre: `100%` pol agree, med shift `0.256°` |

**Table 2: Real GONG (`2022-03-01`) Numerical Convergence in $\ell_{\max}$ (vs $\ell_{\max}=120, ds=0.005$) and RK4 Step $ds$ (vs $ds=0.0025$ at $\ell_{\max}=60$), $N = 54$ non-HCS seeds (`pfss_validation.json`)**

| Sweep Parameter | Value | Converged Frac | Pol Agree | Median Foot Shift (deg) | p90 / Max Shift (deg) | Median $f_{\rm ss}$ Rel Diff | Median $|B_{0,\rm raw}|$ Rel Diff |
|---|---|---|---|---|---|---|---|
| $\ell_{\max}$ ($ds=0.01$) | `15` | `1.000` | `1.000` | `2.353` | p90 `7.190` | `0.678` | `0.818` |
| $\ell_{\max}$ ($ds=0.01$) | `30` | `1.000` | `1.000` | `0.608` | p90 `2.002` | `0.486` | `0.316` |
| $\ell_{\max}$ ($ds=0.01$) | `60` | `1.000` | `1.000` | `0.398` | p90 `0.802` | `0.380` | `0.162` |
| $\ell_{\max}$ ($ds=0.01$) | `90` | `1.000` | `1.000` | `0.327` | p90 `0.675` | `0.247` | `0.109` |
| $\ell_{\max}$ ($ds=0.01$) | `120` *(beyond headline)* | `1.000` | `1.000` | `8.49e-6` | p90 `2.41e-5` | `4.75e-6` | `3.01e-6` |
| RK4 $ds$ ($\ell_{\max}=60$) | `0.04` *(ensemble prod)* | `1.000` | `1.000` | `6.18e-5` | max `0.0126` | `1.32e-5` | — |
| RK4 $ds$ ($\ell_{\max}=60$) | `0.02` | `1.000` | `1.000` | `1.81e-5` | max `1.56e-4` | `3.12e-6` | — |
| RK4 $ds$ ($\ell_{\max}=60$) | `0.01` | `1.000` | `1.000` | `3.14e-6` | max `2.09e-5` | `7.15e-7` | — |
| RK4 $ds$ ($\ell_{\max}=60$) | `0.005` *(beyond headline)* | `1.000` | `1.000` | `0.000` | max `3.31e-6` | `3.60e-8` | — |

*(Note: Unweighted `lstsq` on 180 uniform $\mu$ pixels suffers Runge instability at high $\ell$ [$g_1^0 = 12.48$ vs true $0.662$ at $\ell_{\max}=60$], whereas our production equal-area CEA quadrature agrees with exact 180-node Gauss-Legendre quadrature to `100%` polarity agreement and `0.256°` median footpoint shift, well below GONG's $1^\circ$ pixel scale.)*

### 3.3 Ballistic Backmapping Sign Verification & Full 36-Member Uncertainty Ensemble

For a parcel observed at $(r_{\rm sc}, \lambda_{\rm sc}, \phi_{\rm sc})$ with radial speed $v_R$, inertial radial transit over $\Delta t = (r_{\rm sc} - R_{\rm ss})/v_R$ maps the parcel to Carrington longitude $\phi_{\rm ss} = (\phi_{\rm sc} + \Omega_{\rm Carr}\Delta t)\bmod 360^\circ$ ($\Omega_{\rm Carr} = 360^\circ / 25.38\text{ d} = 14.1844^\circ\text{ d}^{-1}$ sidereal). We empirically verified the sign directly against in-situ Parker-spiral polarity (`ballistic_sign_check.json`, `analysis_summary_ace2009.json`):
- **SolO 2022–2023:** Correct `$+\Omega_{\rm Carr}\Delta t$` = **`92.72%`** polarity agreement vs no-ballistic (`0`) = `75.86%` vs wrong sign (`$-\Omega_{\rm Carr}\Delta t$`) = `53.86%`.
- **ACE 2009:** Correct `$+\Omega_{\rm Carr}\Delta t$` = **`83.18%`** vs no-ballistic (`0`) = `65.64%` vs wrong sign = `41.71%`.
- **Full-dataset nominal ($R_{\rm ss}=2.5, \ell_{\max}=60$) polarity agreement:** SolO `92.64%` (`96.99%` on SASW, `96.53%` on FSW, `76.60%` on SSW); ACE 2022–2023 `94.20%` (`98.49%` SASW, `97.49%` FSW, `92.28%` SSW); ACE 2009 `83.48%` (`93.53%` SASW, `99.21%` FSW, `74.12%` SSW). Magnetogram epoch shift ($\pm 2$ days at launch time) retains `78.5%` (SolO), `78.6%` (ACE22), and `77.7%` (ACE09) identical polarity+topology agreement.

For every interval, all 36 ensemble members ($R_{\rm ss} \in \{1.5, 2.0, 2.5, 3.0\}\,R_\odot \times \ell_{\max} \in \{30, 60, 90\} \times v_{\rm bal} \in \{0.9, 1.0, 1.1\} v_R$) are traced on the daily GONG map closest to launch time $t_{\rm launch} = t_{\rm mid} - \Delta t$. Each member is assigned one of four mutually exclusive topologies:
- **`AR_highB0`**: $|B_{0,\rm raw}| \ge 30\text{ G}$ (Stansby et al. 2021 / Ervin et al. 2024a GONG AR threshold) and $|\lambda_0| \le 55^\circ$;
- **`Polar_CH`**: $|\lambda_0| > 45^\circ$ (and not `AR_highB0`); also independently cross-checked via 20–26 full-sphere photospheric open-field connected-component maps (`nom_polar_conn`: touching $|\lambda| \ge 60^\circ$);
- **`Streamer_HCS`**: non-AR, $|\lambda_0| \le 45^\circ$, and source-surface HCS distance $\theta_{\rm HCS} < 8^\circ$;
- **`LowLat_CH`**: non-AR, $|\lambda_0| \le 45^\circ$, and $\theta_{\rm HCS} \ge 8^\circ$ (further sub-split into `LowLat_CH_bdy_PS` with $f_{\rm ss} \ge 15$ or local Titov squashing proxy $\log_{10} Q \ge 2.0$, vs `LowLat_CH_core`).

Strict polarity filtering retains intervals with $\ge 18/36$ ensemble members matching in-situ polarity (`n_pol_match >= 18`), assigns the majority topology (`modal_topo`) among polarity-matched members, and defines **mapping stability** `topo_stability` as the fraction of polarity-matched members agreeing on `modal_topo`.

---

## 4. Results

### 4.1 Global Wind-Class Composition Signatures (SolO 2022–2023, ACE 2022–2023, ACE 2009)

**Table 3: Median Plasma, Turbulence, and Heavy-Ion Properties Across Wind Regimes (Clean Non-ICME, Polarity-Clean Windows)**

| Dataset & Wind Class | $N$ Bins (Pol-Matched) | $v_R$ (km/s) | $\sigma_c$ | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ | $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ | Raw $\mathrm{Fe/O}$ (FIP) | $\langle Q_{\rm Fe}\rangle$ |
|---|---|---|---|---|---|---|---|
| **SolO 2022–23 `FSW`** | `1,554` (`1,503`) | `548.2` | `+0.89` | `0.0619` | `0.648` | `0.0790`* (`1.34`) | `9.71` |
| **SolO 2022–23 `SASW`** | `1,630` (`1,590`) | `388.1` | `+0.88` | `0.1702` | `1.311` | `0.0745` (`1.27`) | `9.93` |
| **SolO 2022–23 `SW_int`** | `532` (`426`) | `372.5` | `+0.55` | `0.2331` | `1.617` | `0.0808` (`1.37`) | `10.20` |
| **SolO 2022–23 `SSW`** | `359` (`280`) | `360.8` | `+0.15` | `0.2890` | `1.914` | `0.0830` (`1.41`) | `10.38` |
| **ACE 2022–23 `FSW`** | `239` (`233`) | `539.0` | `+0.69` | `0.0526` | `0.557` | `0.2435`† | `9.64` |
| **ACE 2022–23 `SASW`** | `397` (`394`) | `440.2` | `+0.76` | `0.0881` | `0.972` | `0.3202`† | `9.92` |
| **ACE 2022–23 `SSW`** | `324` (`299`) | `387.7` | `+0.18` | `0.2104` | `1.041` | `0.2804`† | `10.01` |
| **ACE 2009 Min `FSW`** | `127` (`126`) | `524.4` | `+0.64` | `0.0150` | `0.160` | `0.0873` (`1.48`) | `9.02` |
| **ACE 2009 Min `SASW`** | `309` (`290`) | `419.1` | `+0.71` | `0.0393` | `0.401` | `0.1242` (`2.11`) | `9.35` |
| **ACE 2009 Min `SSW`** | `541` (`401`) | `405.4` | `+0.12` | `0.0464` | `0.490` | `0.1147` (`1.95`) | `9.45` |

*\*SolO `FSW` raw $\mathrm{Fe/O}$ is elevated in the perihelion bin $r < 0.50\text{ AU}$ (`0.1172`, `Mg/O = 0.2377`, $n=231$) vs `0.0769` ($0.50\text{--}0.75\text{ AU}$) and `0.0761` ($0.75\text{--}1.02\text{ AU}$); see Sec. 5 caveats. †Post-2011 ACE `sw2_h3` carries an absolute `Fe/O` scale offset relative to pre-anomaly `swi_h2` and SolO HIS.*

Across all three datasets, SASW occupies an **intermediate charge-state regime** strictly between FSW and SSW ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$: SolO `0.062 < 0.170 < 0.289`; ACE22 `0.053 < 0.088 < 0.210`; ACE09 `0.015 < 0.039 < 0.046`), confirming that SASW is **not** compositionally uniform—raising the key question of whether internal coronal-source topology splits SASW into distinct populations.

### 4.2 Coronal Topologies Supplying SASW Across Solar-Cycle Phases and PFSS Parameters

**Table 4: Coronal Topology Fractions of Polarity-Verified SASW (with 95% Wilson CIs) Across Epochs, Stability Tiers, Independent Streams, and $R_{\rm ss}/\ell_{\max}$**

| Dataset & Subset | $N$ | `LowLat_CH` (`Core` / `Bdy+PS`) | `Polar_CH` ($|\lambda_0|>45^\circ$) | `AR_highB0` ($|B_0|\ge 30\text{ G}$) | `Streamer_HCS` ($\theta_{\rm HCS}<8^\circ$) | Polar-Cap Conn ($R_{\rm ss}=2.5$) |
|---|---|---|---|---|---|---|
| **SolO 2022–23** All pol-matched bins | `1,590` | **51.6%** `[49.1, 54.0]` (`3.6%`/`47.9%`) | **0.0%** `[0.0, 0.2]` | **44.7%** `[42.3, 47.2]` | **3.7%** `[2.9, 4.8]` | `1.6%` |
| **SolO 2022–23** High-stab (`>=0.75`) | `911` | **59.2%** `[55.9, 62.3]` | **0.0%** `[0.0, 0.4]` | **38.2%** `[35.1, 41.4]` | **2.6%** `[1.8, 3.9]` | — |
| **SolO 2022–23** Streams ($\ge 2$ hr) | `207` | **47.8%** `[41.1, 54.6]` | **0.0%** `[0.0, 1.8]` | **48.3%** `[41.6, 55.1]` | **3.9%** `[2.0, 7.4]` | — |
| **SolO 2022–23** High-stab streams | `115` | **53.9%** `[44.8, 62.7]` | **0.0%** `[0.0, 3.2]` | **42.6%** `[34.0, 51.7]` | **3.5%** `[1.4, 8.6]` | — |
| **ACE 2022–23** All pol-matched bins | `394` | **61.9%** `[57.0, 66.6]` (`5.1%`/`56.9%`) | **0.0%** `[0.0, 1.0]` | **34.8%** `[30.2, 39.6]` | **3.3%** `[1.9, 5.6]` | `7.9%` |
| **ACE 2022–23** High-stab (`>=0.75`) | `228` | **71.1%** `[64.9, 76.6]` | **0.0%** `[0.0, 1.7]` | **27.6%** `[22.2, 33.8]` | **1.3%** `[0.4, 3.8]` | — |
| **ACE 2022–23** Streams ($\ge 4$ hr) | `85` | **61.2%** `[50.5, 70.8]` | **0.0%** `[0.0, 4.3]` | **35.3%** `[26.0, 45.9]` | **3.5%** `[1.2, 9.9]` | — |
| **ACE 2009 Min** All pol-matched bins | `290` | **71.7%** `[66.3, 76.6]` | **23.4%** `[18.9, 28.7]` | **1.0%** `[0.4, 3.0]` | **3.8%** `[2.1, 6.7]` | **`28.2%`** |
| **ACE 2009 Min** High-stab (`>=0.75`) | `175` | **83.4%** `[77.2, 88.2]` | **15.4%** `[10.8, 21.5]` | **0.0%** `[0.0, 2.1]` | **1.1%** `[0.3, 4.1]` | — |
| **ACE 2009 Min** Streams ($\ge 4$ hr) | `56` | **66.1%** `[53.0, 77.1]` | **26.8%** `[17.0, 39.6]` | **1.8%** `[0.3, 9.4]` | **5.4%** `[1.8, 14.6]` | — |

**PFSS Parameter Sensitivity Across $R_{\rm ss}$ and $\ell_{\max}$ (SASW):**
- **SolO 2022–23 by $R_{\rm ss}$ ($\ell_{\max}=60$):** `LowLat_CH` = `44.3% / 48.6% / 52.1% / 54.6%`, `AR_highB0` = `39.2% / 47.4% / 43.8% / 41.8%`, `Streamer_HCS` = `16.6% / 4.0% / 4.1% / 3.6%`, `Polar_CH` = `0.0%` at all four $R_{\rm ss} \in \{1.5, 2.0, 2.5, 3.0\}\,R_\odot$. By $\ell_{\max} \in \{30, 60, 90\}$ ($R_{\rm ss}=2.5$): `AR_highB0` grows as photospheric AR gradients are resolved (`24.9% / 43.8% / 50.2%`), `LowLat_CH` = `70.9% / 52.1% / 45.8%`, `Polar_CH` = `0.0%` everywhere.
- **ACE 2022–23 by $R_{\rm ss}$:** `LowLat_CH` = `53.0% / 54.7% / 56.0% / 60.4%`, `AR_highB0` = `28.6% / 40.7% / 39.6% / 35.5%`, `Polar_CH` = `0.0%` at all $R_{\rm ss}$. By $\ell_{\max}$: `AR_highB0` = `30.2% / 39.6% / 42.5%`.
- **ACE 2009 Solar Minimum by $R_{\rm ss}$:** `Polar_CH` rises sharply with source-surface height—**`0.0%` ($1.5\,R_\odot$), `1.1%` ($2.0\,R_\odot$), `27.0%` ($2.5\,R_\odot$), `60.2%` ($3.0\,R_\odot$)**—while remaining **completely invariant to $\ell_{\max} \in \{30, 60, 90\}$ (`27.0% / 27.0% / 27.0%`)** at $R_{\rm ss}=2.5\,R_\odot$. For comparison, 2009 `FSW` maps `85.7%` to `LowLat_CH` and `11.1%` to `Polar_CH` (median $f_{\rm ss} = 13.2$ overall, `45.6` for polar-CH FSW).

**Physical explanation of the solar-cycle polar-CH switch:** In a dipole tilted by $\beta$ at $R_{\rm ss}=2.5\,R_\odot$, exact flux-function conservation $\sin^2\theta_0(1+\frac{1}{2}R_{\rm ss}^{-3}) = \sin^2\theta_{\rm ss}(1.5/R_{\rm ss})$ places ecliptic footpoints at $|\lambda_0| \le \arcsin(\cos\beta\sin 40.3^\circ)$. In 2022–2023 (dipole tilt $\beta \approx 39^\circ$ on `2022-03-01`, mid-latitude AR RMS $B_r \approx 14\text{--}21\text{ G}$ vs polar $|B_r| \approx 2.2\text{--}2.9\text{ G}$), ecliptic footpoints remain confined to $|\lambda_0| \sim 15^\circ\text{--}30^\circ$ across all wind classes (even FSW reaches a maximum over all FSW hours of the per-hour ensemble-median $|\lambda_0|$ of `26.5°`; class median `15.1°`). In 2009 deep minimum (weak ARs, axial dipole), higher-order streamer closing at $R_{\rm ss} \ge 2.5\,R_\odot$ connects the ecliptic directly to the equatorward boundaries of large polar coronal holes ($|\lambda_0| = 65.3^\circ$, $f_{\rm ss} = 75.5\text{--}109.9$).

### 4.3 Heavy-Ion Composition Test of `AR_highB0` vs `LowLat_CH` SASW & Mapping-Stability Amplification

**Table 5: Mapping-Stability Stratification of `AR_highB0` vs `LowLat_CH` SASW Across Solar Orbiter (`0.30–1.01 AU`) and ACE (`1.0 AU`, 2022–2023)**

| Spacecraft & Stability Tier | $n_{\rm AR} / n_{\rm CH}$ | $v_R$ (km/s) | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ Med (AR vs CH) | Cliff's $\delta$ / MW $p$ | $\mathrm{Fe/O}$ Med (AR vs CH) | Cliff's $\delta$ / MW $p$ |
|---|---|---|---|---|---|---|
| **SolO** Unstable (`stab < 0.75`) | `363 / 281` | `382 / 380` | `0.1644 vs 0.1861` | `-0.20` / `1.0e-05` *(rev)* | `0.0771 vs 0.0742` | `+0.10` / `3.2e-02` |
| **SolO** All pol-matched | `711 / 820` | `378 / 393` | `0.1913 vs 0.1542` | `+0.26` / `6.4e-19` | `0.0800 vs 0.0704` | `+0.24` / `2.4e-16` |
| **SolO High-Stab (`>= 0.75`)** | `348 / 539` | `376 / 400` | **`0.2137 vs 0.1397`** | **`+0.61` / `7.8e-54`** | **`0.0824 vs 0.0680`** | **`+0.34` / `1.4e-17`** |
| **SolO Strict (`>= 0.90`)** | `111 / 305` | `389 / 407` | **`0.2114 vs 0.1351`** | **`+0.67` / `8.1e-26`** | **`0.0911 vs 0.0673`** | **`+0.46` / `4.0e-13`** |
| **ACE22** Unstable (`stab < 0.75`) | `74 / 82` | `421 / 425` | `0.1344 vs 0.0975` | `+0.14` / `1.4e-01` *(NS)* | `0.3592 vs 0.3383` | `+0.16` / `9.5e-02` *(NS)* |
| **ACE22** All pol-matched | `137 / 244` | `424 / 447` | `0.1239 vs 0.0716` | `+0.24` / `8.4e-05` | `0.3767 vs 0.2793` | `+0.46` / `7.0e-14` |
| **ACE22 High-Stab (`>= 0.75`)** | `63 / 162` | `438 / 454` | **`0.1033 vs 0.0617`** | **`+0.26` / `2.0e-03`** | **`0.3794 vs 0.2542`** | **`+0.63` / `1.9e-13`** |
| **ACE22 Strict (`>= 0.90`)** | `33 / 82` | `433 / 467` | **`0.1763 vs 0.0573`** | **`+0.50` / `2.4e-05`** | **`0.3977 vs 0.2302`** | **`+0.80` / `1.8e-11`** |

**Table 6: Full Multi-Species Composition & Negative-Control Comparison (`AR_highB0` vs `LowLat_CH` SASW, High-Stability `>=0.75` Bins, Independent Streams, Cluster Block Bootstrap, and Speed-Matched Control)**

| Tracer (FIP) | SolO High-Stab Bins (`348 vs 539`) | SolO Cluster Block-Boot 95% CI (`71 vs 98` cl.) | SolO High-Stab Streams (`49 vs 62`) | SolO Speed-Matched `[350,420]` (`178 vs 290`) | ACE22 High-Stab Streams (`15 vs 35`) |
|---|---|---|---|---|---|
| **$\mathrm{O}^{7+}/\mathrm{O}^{6+}$** | `0.2137 vs 0.1397` ($\delta=+0.61, p=7.8\times 10^{-54}$) | `[+0.0502, +0.1056]` ($p<0.0003$) | **`0.2221 vs 0.1405`** ($\delta=+0.60, p=7.1\times 10^{-8}$) | **`0.2210 vs 0.1469`** ($\delta=+0.59, p=3.4\times 10^{-27}$) | **`0.1198 vs 0.0667`** ($\delta=+0.35, p=0.048$) |
| **$\mathrm{C}^{6+}/\mathrm{C}^{5+}$** | `1.450 vs 1.173` ($\delta=+0.37, p=1.5\times 10^{-20}$) | `[+0.0720, +0.4669]` ($p=0.0067$) | **`1.481 vs 1.285`** ($\delta=+0.34, p=2.5\times 10^{-3}$) | **`1.450 vs 1.248`** ($\delta=+0.33, p=1.8\times 10^{-9}$) | **`1.008 vs 0.810`** ($\delta=+0.39, p=0.029$) |
| **$\mathrm{C}^{6+}/\mathrm{C}^{4+}$** | `6.612 vs 5.113` ($\delta=+0.37, p=5.3\times 10^{-21}$) | `[+0.699, +2.774]` ($p=0.0013$) | **`7.332 vs 5.231`** ($\delta=+0.43, p=1.1\times 10^{-4}$) | **`6.582 vs 5.358`** ($\delta=+0.31, p=1.3\times 10^{-8}$) | — |
| **$\langle Q_{\rm Fe}\rangle$** | `10.03 vs 9.81` ($\delta=+0.22, p=3.9\times 10^{-8}$) | `[-0.027, +0.476]` ($p=0.095$) | `10.07 vs 9.82` ($\delta=+0.18, p=0.10$) | **`10.20 vs 9.74`** ($\delta=+0.41, p=1.6\times 10^{-13}$) | `9.87 vs 9.92` ($p=0.87$) |
| **$\mathrm{Fe/O}$** *(low FIP 7.9 eV)* | `0.0824 vs 0.0680` ($\delta=+0.34, p=1.4\times 10^{-17}$) | `[+0.0028, +0.0325]` ($p=0.015$) | **`0.0880 vs 0.0733`** ($\delta=+0.37, p=7.8\times 10^{-4}$) | **`0.0831 vs 0.0656`** ($\delta=+0.43, p=4.1\times 10^{-15}$) | **`0.3766 vs 0.2528`** ($\delta=+0.59, p=1.0\times 10^{-3}$) |
| **$\mathrm{Mg/O}$** *(low FIP 7.6 eV)* | `0.2027 vs 0.1563` ($\delta=+0.58, p=2.1\times 10^{-48}$) | `[+0.0231, +0.0898]` ($p<0.0003$) | **`0.2148 vs 0.1595`** ($\delta=+0.64, p=8.8\times 10^{-9}$) | **`0.1986 vs 0.1583`** ($\delta=+0.58, p=9.9\times 10^{-26}$) | — |
| **$\mathrm{Si/O}$** *(low FIP 8.2 eV)* | `0.1401 vs 0.1325` ($\delta=+0.25, p=1.9\times 10^{-10}$) | `[+0.0008, +0.0227]` ($p=0.033$) | **`0.1460 vs 0.1311`** ($\delta=+0.46, p=3.3\times 10^{-5}$) | **`0.1384 vs 0.1344`** ($\delta=+0.20, p=3.4\times 10^{-4}$) | — |
| **$\mathrm{C/O}$** *(high-FIP control)* | `0.5815 vs 0.5771` ($\delta=+0.08, p=0.058$) | **`[-0.0258, +0.0354]` ($p=0.70$)** | **`0.5814 vs 0.5756`** ($\delta=-0.01, p=0.960$) | **`0.5812 vs 0.5786`** ($\delta=+0.05, p=0.375$) | — |
| **$f_{\rm ss}$** *(PFSS exp.)* | `162.9 vs 24.8` ($\delta=+0.97, p=2.1\times 10^{-132}$) | — | `167.1 vs 24.8` ($\delta=+0.95, p=1.1\times 10^{-17}$) | — | `188.8 vs 34.4` ($\delta=+1.00, p=2.9\times 10^{-8}$) |

**Comparison against Closed-Loop `SSW` and Open `FSW`:**
- On SolO high-stability bins, `AR_highB0` SASW matches `SSW` in low-FIP fractionation ($\mathrm{Fe/O} = 0.0824$ vs `SSW_all = 0.0832`, $p = 0.48$; vs `SSW_HCS = 0.0795`, $p = 0.95$; $\mathrm{Mg/O} = 0.2027$ vs `0.2150`; $\mathrm{Si/O} = 0.1401$ vs `0.1402`) and matches `SSW_HCS` in $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ (`0.2137` vs `0.2471`, $p = 0.56$), while sitting slightly below `SSW_all` (`0.2742`, $\delta = -0.23, p = 8.8 \times 10^{-7}$). On ACE 2022–2023 high-stability bins, `AR_highB0` SASW `Fe/O` (`0.3794`) **exceeds** both `SSW_all` (`0.2847`, $\delta = +0.47, p = 4.1 \times 10^{-9}$) and `SSW_HCS` (`0.2660`, $\delta = +0.67, p = 6.2 \times 10^{-5}$).
- Conversely, `LowLat_CH` SASW exhibits CH-like/photospheric low-FIP ratios ($\mathrm{Fe/O} = 0.0680$, FIP `1.16`; $\mathrm{Mg/O} = 0.1563$ vs all polarity-matched `FSW_CH` [$n=1,131$] $\mathrm{Mg/O} = 0.1646$) alongside moderately elevated charge states ($\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.1397$ vs `FSW_CH = 0.0587`, $\delta = +0.74, p = 1.1 \times 10^{-130}$), matching an over-expanded open-field CH-boundary origin where rapid flux-tube divergence raises the critical point and freeze-in electron temperature without multi-day closed-loop FIP trapping.
- **Partial Spearman correlations controlling for $(v_R, r_{\rm AU})$ within all polarity-matched SASW:**
  - SolO (`N=1,590`): `frac_ar30` correlates positively with $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($\rho = +0.238, p = 8.3 \times 10^{-22}$), $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ ($\rho = +0.101, p = 6.0 \times 10^{-5}$), and $\mathrm{Fe/O}$ ($\rho = +0.210, p = 2.8 \times 10^{-17}$); $|B_{0,\rm raw}|$ correlates with $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($\rho = +0.140, p = 2.0 \times 10^{-8}$) and $\mathrm{Fe/O}$ ($\rho = +0.212, p = 1.5 \times 10^{-17}$); spectral $|B_{0,\rm spec}|$ also correlates positively with $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($\rho = +0.099, p = 7.4 \times 10^{-5}$) and $\mathrm{Fe/O}$ ($\rho = +0.169, p = 1.3 \times 10^{-11}$).
  - ACE 2022–2023 (`N=394`): $|B_{0,\rm spec}|$ correlates with $\mathrm{Fe/O}$ ($\rho = +0.435, p = 1.7 \times 10^{-19}$), $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ ($\rho = +0.156, p = 1.9 \times 10^{-3}$), and $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($\rho = +0.103, p = 4.1 \times 10^{-2}$).

### 4.4 Deep Solar Minimum (`2009` ACE `swi_h2`) Polar Coronal Hole Boundary Test

**Table 7: Pre-Anomaly Gold-Standard ACE `swi_h2` Composition by Topology in 2009 Solar Minimum (Polarity-Matched 2-hr Bins & Independent Streams)**

| 2009 Population | $N$ | $v_R$ (km/s) | $|\lambda_0|$ (deg) | $f_{\rm ss}$ | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ | $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ | Raw $\mathrm{Fe/O}$ (FIP) | $\langle Q_{\rm Fe}\rangle$ |
|---|---|---|---|---|---|---|---|---|
| `FSW_Polar_CH` (bins) | `14` | `579.0` | `47.7` | `45.6` | `0.0143` | `0.173` | `0.0884` (`1.50`) | `9.17` |
| `FSW_LowLat_CH` (bins) | `108` | `524.0` | `10.2` | `12.7` | `0.0153` | `0.161` | `0.0866` (`1.47`) | `8.99` |
| **`SASW_Polar_CH` (all pol)** | `68` | `417.9` | **`65.3`** | **`75.5`** | **`0.0399`** | **`0.465`** | **`0.1140`** (`1.94`) | **`9.48`** |
| **`SASW_Polar_CH` (`stab>=0.75`)** | `27` | `435.0` | **`67.3`** | **`109.9`** | **`0.0393`** | **`0.419`** | **`0.1135`** (`1.93`) | **`9.49`** |
| **`SASW_Polar_CH` (streams)** | `15` | `414.9` | **`61.7`** | **`65.3`** | **`0.0442`** | **`0.532`** | **`0.1135`** (`1.93`) | **`9.50`** |
| `SASW_LowLat_CH` (all pol) | `208` | `434.9` | `14.6` | `21.0` | `0.0325` | `0.339` | `0.1278` (`2.17`) | `9.21` |
| `SASW_LowLat_CH` (streams) | `37` | `447.9` | `15.9` | `21.9` | `0.0311` | `0.296` | `0.1255` (`2.13`) | `9.18` |
| `SSW_all` (all pol) | `401` | `412.7` | `21.4` | `32.8` | `0.0411` | `0.457` | `0.1119` (`1.90`) | `9.37` |

In 2009 deep solar minimum, `Polar_CH` SASW (`23.4%` of bins, `26.8%` of streams) maps to very high latitudes ($|\lambda_0| = 65.3^\circ$) with extreme expansion ($f_{\rm ss} = 75.5$, `3.6×` higher than `LowLat_CH` SASW, $p = 6.6 \times 10^{-22}$; `109.9` at `stab >= 0.75`). Compared to `FSW_Polar_CH` (which sits closer to the core at $f_{\rm ss} = 45.6$), `SASW_Polar_CH` has `2.79×` higher $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ ($\delta = +0.90, p = 1.6 \times 10^{-7}$), `2.68×` higher $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ ($\delta = +0.93, p = 5.3 \times 10^{-8}$), and `+29%` higher $\mathrm{Fe/O}$ ($\delta = +0.67, p = 9.5 \times 10^{-5}$). It is also hotter in carbon and iron charge states than 2009 `SASW_LowLat_CH` (streams: $\mathrm{C}^{6+}/\mathrm{C}^{5+} = 0.532$ vs $0.296$, $\delta = +0.60, p = 8.6 \times 10^{-4}$; $\langle Q_{\rm Fe}\rangle = 9.50$ vs $9.18$, $\delta = +0.63, p = 5.6 \times 10^{-4}$) while matching quiet-Sun `SSW_all` ($\mathrm{O}^{7+}/\mathrm{O}^{6+}$ $p = 0.75$, $\mathrm{C}^{6+}/\mathrm{C}^{5+}$ $p = 0.27$, $\mathrm{Fe/O}$ $p = 0.10$)—consistent with over-expanded polar coronal hole boundaries interacting with the adjacent quiet-Sun helmet streamer belt.

### 4.5 Threshold Sensitivity Matrix & Published Benchmark Cross-Check

**Table 8: Threshold & Method Sensitivity of SolO 2022–2023 SASW Topology Shares and `AR_highB0` vs `LowLat_CH` Contrast (All Polarity-Matched Bins unless Noted)**

| Variant | $N_{\rm SASW}$ | `AR_highB0` % | `LowLat_CH` % | $\mathrm{O}^{7+}/\mathrm{O}^{6+}$ Cliff's $\delta$ (MW $p$) | $\mathrm{Fe/O}$ Cliff's $\delta$ (MW $p$) |
|---|---|---|---|---|---|
| **Nominal** ($v_{\rm cut}(r)$, $\sigma_c\ge 0.7$, $B_0\ge 30\text{ G}$, `QF=0`) | `1,590` | `44.7%` | `51.6%` | `+0.26` (`6.4e-19`) | `+0.24` (`2.4e-16`) |
| $\sigma_c \ge 0.6$ | `1,752` | `45.1%` | `51.1%` | `+0.26` (`1.1e-19`) | `+0.23` (`1.1e-15`) |
| $\sigma_c \ge 0.8$ | `1,297` | `42.3%` | `53.8%` | `+0.25` (`7.5e-14`) | `+0.26` (`6.1e-15`) |
| Fixed $v_R < 450\text{ km s}^{-1}$ | `1,381` | `44.3%` | `52.1%` | `+0.30` (`7.9e-22`) | `+0.27` (`3.8e-17`) |
| Fixed $v_R < 500\text{ km s}^{-1}$ | `1,788` | `41.6%` | `55.0%` | `+0.32` (`1.3e-29`) | `+0.20` (`1.1e-12`) |
| $|B_0| \ge 20\text{ G}$ cutoff | `1,590` | `54.2%` | `42.6%` | `+0.30` (`8.6e-25`) | `+0.24` (`2.0e-15`) |
| $|B_0| \ge 50\text{ G}$ cutoff | `1,590` | `29.4%` | `66.7%` | `+0.29` (`1.9e-19`) | `+0.23` (`1.9e-12`) |
| Spectral $|B_{0,\rm spec}| \ge 20\text{ G}$ vs $<15\text{ G}$ | `1,339` | — | — | `+0.25` (`3.1e-12`) | `+0.14` (`1.2e-04`) |
| 30-min sub-window $\sigma_{c,30} \ge 0.7$ (`stab>=0.75`) | `837` | — | — | `+0.61` (`1.0e-48`) | `+0.35` (`5.6e-17`) |
| HIS `QF <= 1` | `1,590` | `44.7%` | `51.6%` | `+0.26` (`6.5e-19`) | `+0.24` (`3.6e-16`) |
| ICME unfiltered | `1,633` | `45.4%` | `50.9%` | `+0.27` (`6.6e-21`) | `+0.25` (`9.0e-18`) |
| Inner heliosphere ($r < 0.6\text{ AU}$) | `514` | `22.8%` | `71.0%` | `+0.40` (`6.5e-11`) | `+0.52` (`3.7e-17`) |
| Outer heliosphere ($r \ge 0.6\text{ AU}$) | `1,076` | `55.2%` | `42.3%` | `+0.19` (`8.8e-08`) | `+0.14` (`8.8e-05`) |

**Published Benchmark Cross-Check (`extra_verification_checks.json`):** Our automated SolO catalogue reproduces the Feb 2022 Rivera+24 fast wind (`2022-02-26T12`–`2022-02-27T24`, $v_R = 531\text{ km/s}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.058$, `100%` PFSS pol match) and Ervin+24b/Rivera+25 SASW stream (`2022-02-28`, $v_R = 385\text{ km/s}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.192$, $\mathrm{Fe/O} = 0.060$, $f_{\rm ss} = 128$, $|B_{0,\rm raw}| = 39.7\text{ G}$, `modal_topo = AR_highB0`, `100%` PFSS pol match), as well as all four Sept 2022 streams of D'Amicis et al. (2025, `arXiv:2512.20098` Table 1): `Fast` ($v_R = 711$ vs $704\text{ km/s}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.029$, `LowLat_CH`, $f_{\rm ss}=23$, `100%` PFSS pol match), `AS1` ($428$ vs $424\text{ km/s}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.129$, high-expansion $f_{\rm ss}=116$; near the pseudostreamer/HCS boundary with `modal_topo = Streamer_HCS` and `52%` nominal PFSS polarity match [`54%` on clean hours], while `pol_parker` agrees `24/24 = 100%` with SWA-EAS strahl), `AS2` ($390$ vs $395\text{ km/s}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.093$, `LowLat_CH`, $f_{\rm ss}=57$, `100%` PFSS pol match), and `AS3` ($377$ vs $383\text{ km/s}$, $\mathrm{O}^{7+}/\mathrm{O}^{6+} = 0.137$, `LowLat_CH`, $f_{\rm ss}=15$, `100%` PFSS pol match).

---

## 5. Scope, Limitations, and Weakest Step

- **Exact Scope:** Claims apply strictly to near-ecliptic ($|\lambda_{\rm sc}| \le 8^\circ$) solar wind across $0.30\text{--}1.01\text{ AU}$ during the Solar Cycle 25 rising phase (`2022-01` to `2023-04`, SolO + ACE) and 1 AU deep Solar Cycle 23/24 minimum (`2009`, ACE). High-heliographic-latitude observations (e.g., Solar Orbiter out-of-ecliptic phases after 2025 or Ulysses) and time-dependent non-potential coronal MHD modeling are outside this scope.
- **Instrumental Caveats Explicitly Audited:** (1) In SolO SWA-HIS v04, perihelion fast wind ($r < 0.50\text{ AU}$, $v_R \ge v_{\rm cut}$) shows elevated median `Fe/O = 0.117` and `Mg/O = 0.238` relative to combined $r \ge 0.50\text{ AU}$ (`Fe/O = 0.0763`, `Mg/O = 0.1633`, $n = 1,272$) despite low `O7+/O6+ = 0.052`; within SASW, our `AR_highB0 > LowLat_CH` contrast holds cleanly in both $r < 0.6\text{ AU}$ and $r \ge 0.6\text{ AU}$ and under $(v_R, r_{\rm AU})$ partial correlation, and is confirmed by `C/O` invariance. (2) Post-2011 ACE `sw2_h3` has a global upward scale offset in absolute `Fe/O` vs pre-anomaly `swi_h2` and SolO HIS, so ACE 2022–2023 `Fe/O` is interpreted strictly via relative contrast (`1.49×–1.73×`).
- **Weakest Step:** PFSS + constant-speed ballistic backmapping is a static, current-free ($\nabla\times\mathbf{B}=0$) global coronal model that cannot directly resolve time-dependent interchange reconnection dynamics, coronal mass-ejection transients, non-potential active-region currents, or stream-interaction-region (SIR) ballistic crossing. Although we mitigated this via strict polarity filtering (`92.6%–94.2%` match), a 36-member $(R_{\rm ss}, \ell_{\max}, v_{\rm bal})$ uncertainty ensemble, $\pm 2\text{-day}$ magnetogram epoch shifts, and mapping-stability stratification (which demonstrated monotonic composition amplification rather than dilution), time-dependent resistive MHD + spectroscopic remote-sensing (SPICE/EIS) verification of individual AR-periphery interchange-reconnection events remains open.

---

## 6. Reproducibility & Repository Inventory

All scripts and summary outputs are in `submission/PC-004221/` (large raw/intermediate CDFs, FITS, and hourly catalogues reside in `.tmp/PC-004221/`):
- `pfss_spectral.py` — Exact spectral spherical-harmonic PFSS solver, GONG FITS WCS reader, Numba Cartesian RK4 field-line tracer, and validation suite (`pfss_validation.json`).
- `fetch_data.py` — Live NASA SPDF + NISP GONG downloader & 1-min/10-min preprocessor for SolO and ACE (2022–2023).
- `build_catalogue.py` — Synchronized SolO 1-hr and ACE 2-hr catalogue builder with JPL Horizons Carrington ephemeris and outward Elsässer Alfvénicity diagnostics.
- `pfss_ensemble_map.py` — Ballistic sign verification (`ballistic_sign_check.json`) and 36-member PFSS uncertainty ensemble mapper for SolO and ACE.
- `analyze_results.py` — Full statistical suite (`analysis_summary.json`, `solo_sasw_streams.csv`, `ace_sasw_streams.csv`, `solo_all_streams_summary.csv`, `ace_all_streams_summary.csv`).
- `run_solar_min_2009.py` — Full 2009 Solar Minimum ACE `swi_h2` + GONG 2009 cross-epoch pipeline (`analysis_summary_ace2009.json`, `ace2009_sasw_streams.csv`, `ace2009_all_streams_summary.csv`).
- `run_extra_checks.py` — Multi-element FIP/negative-control `C/O`, speed-matched, spectral `B0_spec`, 30-min sub-window, stream-cluster block bootstrap, Gauss-Legendre, and D'Amicis+25 strahl cross-checks (`extra_verification_checks.json`).

**Exact Single-Core Reproduction Commands (from workspace root):**
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH=./.local/lib/python3.10/site-packages
python3 submission/PC-004221/pfss_spectral.py .tmp/PC-004221/sample_gong.fits submission/PC-004221/pfss_validation.json
python3 submission/PC-004221/fetch_data.py all
python3 submission/PC-004221/build_catalogue.py
python3 submission/PC-004221/pfss_ensemble_map.py
python3 submission/PC-004221/analyze_results.py
python3 submission/PC-004221/run_solar_min_2009.py
python3 submission/PC-004221/run_extra_checks.py
```

# Testing Renzo's Rule in Disk Galaxies and $\Lambda$CDM Simulations (`PC-005515`)

## 1. Executive Summary & Headline Findings

Renzo's rule (Sancisi 2004, `astro-ph/0311348`) is the empirical claim that local radial features in a disk galaxy's baryonic light distribution and its rotation curve have counterparts in each other, even in regions where dark matter dominates the gravitational potential. Recently, Ko et al. (2025, MNRAS 544, 4288; `arXiv:2508.03569`) conducted the first statistical test of Renzo's rule across SPARC, NGC 1560, and the MaGICC and CLUES cosmological hydrodynamical simulations (using spherical enclosed-mass curves, §4.4), challenging universal visual claims while finding that treating global SPARC uncertainties as uncorrelated pointwise baryonic errors prevented detection of baryonic rotation-curve features ($0/60$ SPARC galaxies) and left the comparison against midplane hydrodynamical disk potentials and cold-HI gas kinematics unresolved.

We address these methodological gaps using a unified, reproducible analysis of **115 representative SPARC disk galaxies** ($Q \le 2$, $i \ge 30^\circ$, $N_{\rm pts} \ge 10$; 2,899 total / 2,666 interior radial points spanning 33 LSB, 26 Intermediate-SB, and 56 HSB disks), **variance-matched Wiener-denoised $M = 20$ (converged to $M = 40$) forward-modeled benchmarks** (100% smooth **Zero-Bumps Freeman+NFW null control**, **Smooth-DM $\Lambda$CDM**, and **Strict-Locality MOND**) on the exact SPARC radial grids, and **34 cosmological hydrodynamical $\Lambda$CDM simulated disks** spanning four feedback prescriptions (**16 EAGLE RecalL0025N0752** disks + **18 FIRE-2 DR2** zoom-in disks across **Core**, **MHD+**, and **Cosmic Rays**, evaluated in spherical potential, exact midplane disk+halo potential, and cold neutral HI gas kinematics, with full raw-snapshot extraction code included), jointly constrained by the official **Lelli et al. (2019, `1901.05966`)** global baryonic Tully–Fisher relation (BTFR).

Our five main quantitative findings are:

1. **Quadratic Scale-Invariant High-Pass Operator $H = I - S(\ln R; \ell = 0.75, \mathrm{deg}=2)$, Zero-Bumps Null Calibration, and Resolution of Ko et al. (2025)'s Uncorrelated-Error Artifact:**
   - Applying the **identical quadratic universal-kriging high-pass operator** $H = I - S(\ln R; \ell_{\ln R} = 0.75)$ with trend basis $X = [1, \ln R, (\ln R)^2]$ to both $\ln g_{\rm obs}$ and $\ln g_{\rm bar}$ (for both residual regression and discrete feature detection) satisfies three exact properties:
     1. $H[\mathbf{1}] \equiv \mathbf{0}$: **exact analytical invariance to constant distance $D$ and inclination $\sin i$ errors** (verified numerically to $1.1\times 10^{-13}$ across the full SPARC ensemble);
     2. $H[\ln R] \equiv \mathbf{0}$: **exact velocity–acceleration equivalence** $H[\ln g_{\rm obs}] \equiv 2 H[\ln V_{\rm obs}]$ and $H[\ln g_{\rm bar}] \equiv 2 H[\ln V_{\rm bar}]$, so log-acceleration and log-circular-speed residual correlations ($r$) and differential response slopes ($\beta_{\ln g} \equiv \beta_{\ln V}$) are identically equal;
     3. $H[(\ln R)^2] \equiv \mathbf{0}$: eliminates smooth exponential-disk / NFW-halo quadratic curvature leakage (cutting zero-bumps curvature variance by $\sim 9.6\times$ relative to linear-trend kriging at $\ell = 0.55$) while preserving genuine local bumps.
   - **Zero-Bumps Null Control (`zero_bumps_sparc_noise`, $M = 20$ seeds $= 2{,}300$ smooth analytic Freeman disk + NFW halo mocks on SPARC grids):** yields near-zero correlation **$r = +0.019 \pm 0.018$**, DM-dominated slope **$\beta_{\ln g}^{\rm OLS} = +0.028 \pm 0.092$**, and **zero false feature matches (`0/60 = 0.0%` `B->O`, `0/60 = 0.0%` `O->B`)**, contrasting sharply with lower-order polynomial (`poly_lnr`) or linear-$R$ (`gpr_linr`) smoothers that leak global curvature into residuals.
   - **Exact noiseless limiting-case recovery on SPARC grids:** `smooth_dm_noiseless` recovers $\beta_{\ln g} = +0.375$ (theory $0.37$) overall and $+0.160$ (theory $0.16$) in DM-dominated regions ($f_{\rm bar} < 0.25$); `mond_noiseless` recovers $+0.629$ (theory $0.63$) overall and $+0.546$ (theory $0.55$) in DM-dominated regions.
   - **Fixing Ko et al. (2025)'s error artifact:** Pointwise uncorrelated global $(D, \Upsilon)$ errors detect **`0` baryonic features in `0/115` SPARC galaxies** (median $\sigma_{V_{\rm bar}}^{\rm Ko} = 8.36\,\mathrm{km\,s^{-1}}$). Coherent $(D, i, \Upsilon_d, \Upsilon_b, \Upsilon_g)$ propagation (at fiducial local baryonic noise $\sigma_{\rm local,bar} = 0.015$) reduces local residual uncertainty to $\sigma_{\delta\ln g_{\rm bar}} = 0.0137$ and detects **`176` baryonic features in `71/115` SPARC galaxies** alongside **`25` rotation-curve features in `14/115` galaxies**.

2. **Modest Local Coupling in SPARC Following Smooth-DM Scaling — with the MOND Comparison Explicitly Conditional on Local Baryonic Noise:**
   - Across all 115 SPARC disks ($2{,}666$ interior points, $\mathrm{rms}(\delta\ln g_{\rm bar}) = 0.0268$), local residuals correlate positively at **$r = +0.190 \pm 0.044_{\rm boot}$** ($\sigma_{\rm tot} = 0.048$, $+3.9\sigma$ vs. zero; $10\times$ larger than `zero_bumps_sparc_noise` $+0.019$; circular-shift null $-0.012 \pm 0.025$), with **$\beta_{\ln g}^{\rm OLS} = +0.231 \pm 0.056_{\rm boot} \pm 0.030_{\rm nuis} \pm 0.015_{\rm samp}$** ($\sigma_{\rm tot} = 0.065$). Conditional on fiducial local baryonic noise $\sigma_{\rm local,bar} = 0.015$ ($\alpha = 0.28$), **$\beta_{\ln g}^{\rm EIV} = +0.319 \pm 0.086_{\rm boot}$ ($\sigma_{\rm tot} = 0.098$)** agrees with Smooth-DM ($0.38$, $-0.6\sigma$) and sits **$-3.1\sigma$** below strict-locality MOND ($0.63$), matching variance-matched Wiener Smooth-DM mocks (`SPARC noise`: $+0.241 \pm 0.032$, $-0.1\sigma$; `SPARC+GP noise`: $+0.262 \pm 0.067$, $-0.3\sigma$) while lying $-3.2\sigma$ below `mond_sparc_noise` ($+0.465 \pm 0.033$) and $-2.9\sigma$ below `mond_gp_noise` ($+0.474 \pm 0.051$) under total uncertainties.
   - **Dark-matter-dominated regions ($f_{\rm bar} < 0.25$; $762$ points in $70$ galaxies, $f_{\rm bar} = 0.16$) and low-surface-brightness disks:** SPARC yields $r = +0.085 \pm 0.057_{\rm boot}$ ($\sigma_{\rm tot} = 0.067$) and $\beta_{\ln g}^{\rm OLS} = +0.071 \pm 0.051_{\rm boot} \pm 0.053_{\rm nuis} \pm 0.014_{\rm samp}$ ($\sigma_{\rm tot} = 0.075$). **Conditional on $\sigma_{\rm local,bar} = 0.015$**, combining galaxy-block bootstrap, coherent $(D, i, \Upsilon)$ + measurement MC, and 15% radial-sampling errors in quadrature yields:
     - **DM-dom ($f_{\rm bar} < 0.25$, $\alpha = 0.17$):** $\beta_{\ln g}^{\rm EIV} = +0.085 \pm 0.067_{\rm boot}$ ($\sigma_{\rm tot} = 0.094$), agreeing with Smooth-DM theory ($0.16$, $-0.8\sigma$) and variance-matched Smooth-DM mocks (`SPARC noise`: $+0.126 \pm 0.060$, $-0.6\sigma$; `SPARC+GP noise`: $+0.155 \pm 0.089$, $-0.7\sigma$), while lying **$-4.9\sigma$** (total error; $-6.1\sigma$ with coherent-only nuisances) below strict-locality MOND theory ($0.55$) and **$-4.5\sigma$** / **$-3.8\sigma$** below variance-matched MOND mocks (`SPARC noise`: $+0.479 \pm 0.050$; `SPARC+GP noise`: $+0.512 \pm 0.088$).
     - **LSB ($N=33$, $f_{\rm bar}=0.20$, $\alpha=0.11$):** $\beta_{\ln g}^{\rm EIV} = +0.125 \pm 0.052_{\rm boot}$ ($\sigma_{\rm tot} = 0.098$; $-0.8\sigma$ vs. Smooth-DM $0.20$, **$-4.4\sigma$** vs. MOND $0.55$, $-3.7\sigma$ / $-3.3\sigma$ vs. MOND mocks).
     - **Intermediate-SB ($N=26$, $f_{\rm bar}=0.23$, $\alpha=0.10$):** $\beta_{\ln g}^{\rm EIV} = +0.149 \pm 0.079_{\rm boot}$ ($\sigma_{\rm tot} = 0.115$; $-0.7\sigma$ vs. Smooth-DM $0.23$, **$-3.7\sigma$** vs. MOND $0.57$).
     - **HSB ($N=56$, $f_{\rm bar}=0.55$, $\alpha=0.47$):** $\beta_{\ln g}^{\rm EIV} = +0.660 \pm 0.203_{\rm boot}$ ($\sigma_{\rm tot} = 0.227$; consistent with both Smooth-DM $0.55$ and MOND $0.70$). Direct linear-$V$ residual regression gives DM-dominated $\beta_V = +0.114$ vs. Smooth-DM $\sqrt{f_{\rm bar}} = 0.415$ and MOND $\mathcal{S}_{\rm RAR}/\sqrt{f_{\rm bar}} = 1.366$.
   - **Critical conditionality on local baryonic noise in DM-dominated / LSB subsets:** SPARC does not publish radial pointwise error bars on $V_{\rm disk}(R)$ or $V_{\rm gas}(R)$, and the all-radius variance bound ($\sigma_{\rm local,bar} < 0.0296$, driven by low-variance HSB centers where $\sigma_{\max} = 0.0226$) does **not** bound the higher-variance, more gas-rich DM-dominated ($\mathrm{rms}_x = 0.0352$, $\sigma_{\max} = 0.0390$, median local $f_{\rm gas} = 0.39$), LSB ($\mathrm{rms}_x = 0.0423$, $\sigma_{\max} = 0.0494$, $f_{\rm gas} = 0.46$), or Int-SB ($\mathrm{rms}_x = 0.0430$, $\sigma_{\max} = 0.0496$) subsets (Tables 4.2b–4.2c). Under the full error budget, total-error EIV tension against strict-locality MOND drops below $3\sigma$ ($2\sigma$) once $\sigma_{\rm local,bar}$ exceeds **$0.022$ ($0.025$)** in DM-dominated regions and **$0.025$ ($0.032$)** in LSB disks (with DM-dom variance-matched mock tension crossing $3\sigma$ at $0.025$ and reaching $-2.0\sigma$ at $0.035$). At $\sigma_{\rm local,bar} = 0.035$ in DM-dominated regions ($\alpha = 0.86$), $\beta_{\ln g}^{\rm EIV} = +0.495 \pm 0.469_{\rm tot}$ ($-0.1\sigma$ vs. MOND $0.55$), removing the separation entirely.

3. **Calibrated Bidirectional Matched-Feature Rates Reflect Non-Circular RC Wiggles (at $\sigma_{\rm local,bar} = 0.015$):**
   - Using our zero-false-positive-calibrated `gpr_lnr` ($\ell = 0.75, \mathrm{deg}=2$) feature detector at $\mathrm{SNR} \ge 2.0$ and $\sigma_{\rm local,bar} = 0.015$, SPARC yields **`B->O` $= 6/176 = 3.4\%$** (circular-shift null $2.1\% \pm 0.8\%$, $p = 0.108$) and **`O->B` $= 6/25 = 24.0\%$** (null $15.6\% \pm 5.5\%$, $p = 0.103$, excess $+8.4\%$).
   - Variance-matched $M = 20$ pure-potential `mond_sparc_noise` predicts nearly $3\times$ higher **`O->B` $= 68.8\%$** (null $34.1\%$, excess $+34.7\%$), while `smooth_dm_sparc_noise` predicts $37.2\%$ (null $22.8\%$) and adding correlated non-circular velocity perturbations (`smooth_dm_gp_noise`: **`O->B` $= 23.0\%$**, null $17.6\%$; `FIRE2_Core_kin_HI_mock`: $54.3\%$, `FIRE2_MHD_kin_HI_mock`: $43.1\%$, `FIRE2_CR_kin_HI_mock`: $33.3\%$) brings `O->B` into the observed SPARC range.

4. **Small Local DM Back-Reaction Consistent with Zero in Exact Midplane Hydrodynamical Disks — and Diagnosis of the $4.0\text{–}4.5\times$ Spherical-Potential Smoothing Artifact:**
   - Using exact direct midplane gravity in FIRE-2 reproduces realistic disk baryonic wiggle amplitudes ($\mathrm{rms}(\delta\ln g_{\rm bar}) = 0.034\text{–}0.044$ vs. SPARC $0.027$) and yields **small local dark-matter back-reaction $\beta_{\rm DM} = \delta g_{\rm DM}/\delta g_{\rm bar}$ consistent with zero across all three feedback suites**, though with substantial small-sample uncertainties (up to $0.135$ in CR):
     - `FIRE2_Core_mid` ($N=8$, 576 pts): $r(\delta\ln g_{\rm DM}, \delta\ln g_{\rm bar}) = +0.028 \pm 0.026$, $\beta_{\rm DM} = +0.025 \pm 0.028$ (95% CI $[-0.029, +0.080]$, vs. MOND phantom-DM $+0.81$).
     - `FIRE2_MHD_mid` ($N=5$, 360 pts): $r = +0.005 \pm 0.051$, $\beta_{\rm DM} = +0.005 \pm 0.059$ (95% CI $[-0.055, +0.189]$, vs. MOND $+1.16$).
     - `FIRE2_CR_mid` ($N=5$, 360 pts): $r = -0.092 \pm 0.129$, $\beta_{\rm DM} = -0.035 \pm 0.135$ (95% CI $[-0.478, +0.071]$, vs. MOND $+2.64$).
     - Pooled across all 18 FIRE-2 midplane disks (`FIRE2_all18_mid`, 1,296 pts): $r = -0.016 \pm 0.045$, $\beta_{\rm DM} = -0.001 \pm 0.033$ (95% CI $[-0.079, +0.049]$, vs. MOND $+1.19$).
   - Native midplane FIRE-2 profiles obey $\beta_{\ln g} \approx f_{\rm bar}$ in both total and DM-dominated regions (`Core`: $0.218$ vs. $0.21$, DM-dom $0.059$ vs. $0.07$; `MHD`: $0.236$ vs. $0.22$, DM-dom $0.125$ vs. $0.12$; `CR`: $0.205$ vs. $0.23$, DM-dom $0.068$ vs. $0.13$), and 20-seed SPARC-matched FIRE-2 mocks (`Core_mid`: $r = +0.191 \pm 0.061$; `Core_kin_HI`: $r = +0.157 \pm 0.053$; `MHD_mid`: $r = +0.071 \pm 0.173$, pooled DM $\beta = +0.039$; `CR_mid`: $r = +0.123 \pm 0.125$, pooled DM $\beta = +0.051$) naturally bracket SPARC.
   - **Critical methodological artifact exposed:** Evaluating the **exact same FIRE-2 galaxies** via spherical enclosed-mass curves ($GM(<r)/r$, as in EAGLE and Ko et al. 2025's MaGICC/CLUES analysis) suppresses $\mathrm{rms}(\delta\ln g_{\rm bar})$ by **$4.0\text{–}4.5\times$** (`0.0340 -> 0.0084` in Core; `0.0382 -> 0.0094` in MHD; `0.0439 -> 0.0097` in CR; matching `EAGLE_sph` `0.0088`). That $16\text{–}20\times$ variance erasure makes spherical curves practically blind to disk features under SPARC noise (`EAGLE_sph_mock_sparc`: only $1$ RC feature across 320 mock galaxies, $r = +0.007 \pm 0.067$) and sensitive to lower-order curvature leakage (under `deg=1` kriging, `FIRE2_*_sph` fabricated spurious $r_{\rm DM,bar} = +0.55\text{–}+0.64$, collapsing under `deg=2` to $-0.27\text{–}+0.15$ with large error bars).

5. **Global BTFR Population Constraint (Anchored to Official Lelli et al. 2019 Table):**
   - Orthogonal maximum-likelihood fitting of `BTFR_Lelli2019.mrt` ($N = 123$ galaxies with $V_{\rm flat} > 0$) recovers Lelli et al. (2019, `1901.05966`) to three decimal places: slope $= 3.846$, intercept $= 1.994$, orthogonal intrinsic scatter $\sigma_\perp = 0.0254\,$dex ($6.03\%$, vs. published $3.85 \pm 0.09$ and $6\%$). Our Renzo SPARC overlap ($N = 103$) yields identical parameters (slope $3.845$, $\sigma_\perp = 0.0285\,$dex).
   - All four hydrodynamical suites satisfy the global BTFR constraint within $|\Delta\log_{10} V_{\rm flat}| \le 0.038\,$dex ($\le 9\%$) at fixed $M_{\rm bar}$ with orthogonal scatters $7.4\text{–}9.0\%$.

**Scope:** These conclusions apply to azimuthally averaged 1D rotation curves and Spitzer $3.6\,\mu\mathrm{m}$ + HI mass models across the 115-galaxy SPARC disk sample ($Q \le 2, i \ge 30^\circ, N \ge 10$; note NGC 1560 is not in SPARC) compared against 34 $z=0$ cosmological hydrodynamical disks (16 EAGLE, 18 FIRE-2) and axisymmetric Smooth-DM / MOND benchmarks. The statistical disfavoring of strict-locality MOND in DM-dominated and LSB regions is explicitly conditional on local baryonic uncertainties remaining below $\sigma_{\rm local,bar} \approx 0.022\text{–}0.025$; our results do not rule out MOND if DM-dominated/LSB local baryonic noise approaches $\sim 0.030\text{–}0.035$, nor do they exclude individual high-resolution correspondences in gas-dominated dwarfs or non-axisymmetric MOND effects (e.g., external field effect or spiral streaming).

---

## 2. Data, Sample Selection, Simulation Extraction, and Reproduction

### 2.1 Public Datasets (Self-Contained in `data/`)

| Dataset | Files | Sample & Physical Content |
| :--- | :--- | :--- |
| **SPARC Disk Galaxies** (Lelli, McGaugh & Schombert 2016, `1606.09251`) | `SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt` | 175 late-type disks with Spitzer $3.6\,\mu\mathrm{m}$ photometry & HI/H$\alpha$ rotation curves. Representative Renzo cut ($Q \le 2$, $i \ge 30^\circ$, $N_{\rm pts} \ge 10$): **$N = 115$ galaxies** ($2{,}899$ points; $2{,}666$ interior points after 1-point edge trim): **33 LSB** ($\Sigma_{\rm eff,\star} < 20\,M_\odot\,\mathrm{pc}^{-2}$), **26 Int** ($20\text{–}100$), **56 HSB** ($\ge 100$). |
| **Lelli et al. (2019) Official BTFR** (`1901.05966`) | `BTFR_Lelli2019.mrt` | 153 SPARC galaxies; **$N = 123$** with measured $V_{\rm flat} > 0$ ($N = 103$ overlapping our 115-galaxy Renzo sample). |
| **EAGLE RecalL0025N0752** (Schaye et al. 2015, `1407.7040`; McAlpine et al. 2016, `1510.01320`; EAGLE Team 2017, `1706.09899`) | `eagle_meta.csv`, `eagle_profiles.csv` (built by `extract_eagle_profiles.py`) | **16 rotation-supported $z=0$ disks** (Snapnum 28, $\kappa_{\rm co} \ge 0.4$, $M_{\rm bar}(r \le 30\,\mathrm{kpc}) \in [1.12\times 10^9, 1.84\times 10^{10}]\,M_\odot$, $V_{\rm flat} \in [62.6, 137.4]\,\mathrm{km\,s^{-1}}$), spherical enclosed-mass curves on an 89-point grid ($0.5\text{–}45\,$kpc, truncated at $r_{\max,\rm DM}$: 1,417 total rows) from the public particle-derived archive `cuilandebu/EAGLE-rotation-curve-data`. |
| **FIRE-2 DR2 Zoom-Ins** (Hopkins et al. 2018, `1702.06148`; Wetzel et al. 2023/2025, `2202.06969`, `2508.06608`) | `fire2_meta.csv`, `fire2_profiles.csv` (built by `extract_fire2_profiles.py`) | **18 $z=0$ disks** (`snapshot_600`) across 3 feedback suites (**8 Core**: `m11b/d/e/h/i`, `m12i/f/r`; **5 MHD+**: `m11b/d/h/i`, `m12i`; **5 CR**: `m11b/d/h/i`, `m12i`), spanning $M_{\rm bar,HI}(r \le 30\,\mathrm{kpc}) \in [4.2\times 10^8, 1.26\times 10^{11}]\,M_\odot$ and $V_{\rm flat} \in [60.1, 248.3]\,\mathrm{km\,s^{-1}}$, each on a **90-radius grid** ($0.25\text{–}45\,$kpc; 1,620 total rows) with spherical potential (`sph`), direct midplane disk+halo gravity (`mid`), and cold neutral HI azimuthal kinematics (`kin_HI`). |

### 2.2 Simulation Extraction Code, Exact Input Snapshots, and Galaxy Selection

Both simulation CSV pairs are produced by self-contained extraction scripts included alongside `renzo_analysis.py`:

1. **EAGLE (`extract_eagle_profiles.py`):**
   - **Data release & inputs:** `RecalL0025N0752` ($25\,$cMpc, $752^3$ DM + $752^3$ gas particles) at $z = 0$ (`Snapnum = 28`), using the public particle-extracted spherical rotation-curve HDF5 files (`<ID>_dm.h5`, `<ID>_star.h5`, `<ID>_gas.h5`, `data_galaksi_<ID>.h5`) and catalog summaries (`0_star_rich.csv`, `0_gas_rich.csv`) hosted via `https://github.com/cuilandebu/EAGLE-rotation-curve-data` (Google Drive folder `1WB9Og43qbiOnurZs2B7QB_MaA8MWDJUQ`; all 64 HDF5 file IDs and both catalog IDs are recorded in `EAGLE_MANIFEST` inside `extract_eagle_profiles.py`).
   - **Galaxy selection:** The upstream EAGLE SQL query (`RecalL0025N0752_Subhalo` joined with `RecalL0025N0752_MorphoKinem`) selects 207 rotation-supported disks at `Snapnum = 28` with `KappaCoRot >= 0.4`, `MassType_Gas > 0`, and $3.9705\times 10^8 \le M_{\rm bar} \le 3.7660\times 10^{11}\,M_\odot$. Our 16-galaxy sample consists of the lowest-16 GalaxyIDs in ascending integer order (`4938, 7847, 19829, 29315, 36957, 39492, 47762, 51604, 55424, 59883, 60770, 63561, 64616, 70123, 78231, 91917`), i.e., all galaxies with complete `(_dm, _gas, _star)` decomposition triplets returned on the unpaginated first listing of `decomposition_data/rotational_supported`.
   - **Extraction & verification:** Converts component curves to enclosed masses $M(<r) = V^2 r / G$ ($G = 4.30091\times 10^{-6}\,\mathrm{kpc\,(km\,s^{-1})^2\,M_\odot^{-1}}$), linearly interpolates onto the 89-point grid ($0.5\text{–}10\,$kpc step $0.25$, $10.5\text{–}25\,$kpc step $0.5$, $26\text{–}45\,$kpc step $1.0$, truncated at $r_{\max,\rm DM}$, with `left=0.0`), reconstructs $V_{\rm tot,sph} = \sqrt{V_{\rm dm}^2 + V_{\rm star}^2 + V_{\rm gas}^2}$ (checking `max_vtot_consistency_kms` against `data_galaksi_<ID>.h5`), and computes $R_{\rm eff,\star}$, $R_{90,\star}$ within $30\,$kpc, $V_{\rm flat} = \mathrm{median}(V_{\rm tot,sph})$ over $[\max(2 R_{\rm eff}, 4), \min(\max(5 R_{\rm eff}, 15), 35)]\,$kpc, and $\gamma_{\rm DM}(1\text{–}3\,\mathrm{kpc})$ from shell densities $\Delta M_{\rm DM} / (4\pi r_{\rm mid}^2 \Delta r)$. Verified end-to-end against `data/eagle_profiles.csv` and `data/eagle_meta.csv` across all 16 galaxies: **max profile relative error $7.27\times 10^{-16}$**, **max metadata relative error $1.07\times 10^{-14}$**, and **`max_vtot_consistency_kms` diff $8.33\times 10^{-17}\,\mathrm{km\,s^{-1}}$**.

2. **FIRE-2 (`extract_fire2_profiles.py`):**
   - **Data release & exact snapshots:** **FIRE-2 Public Data Release 2 (DR2)** (Wetzel et al. 2025, `arXiv:2508.06608`), hosted on Flatiron Institute FlatHUB (`http://flathub.flatironinstitute.org/fire`; direct HTTPS mirror `https://users.flatironinstitute.org/~mgrudic/fire2_public_release/`). Exact $z = 0$ (`snapshot_600`) inputs across all 18 runs (`FIRE2_MANIFEST` in `extract_fire2_profiles.py`):
     - `FIRE2_Core` (8): `core/{m11b_res2100, m11d_res7100, m11e_res7100, m11h_res7100, m11i_res7100}/output/snapshot_600.hdf5` and `core/{m12i_res7100, m12f_res7100, m12r_res7100}/output/snapdir_600/snapshot_600.{0..3}.hdf5`.
     - `FIRE2_MHD` (5): `core/mhd/{m11b_res2100, m11d_res7100, m11h_res7100}/output/snapshot_600.hdf5` and `core/mhd/{m11i_res7100, m12i_res7100}/output/snapdir_600/snapshot_600.{0..3}.hdf5`.
     - `FIRE2_CR` (5): `core/cosmic_ray/{m11b_res2100, m11d_res7100, m11h_res7100}/output/snapshot_600.hdf5` and `core/cosmic_ray/{m11i_res7100, m12i_res7100}/output/snapdir_600/snapshot_600.{0..3}.hdf5`.
   - **Galaxy selection:** Isolated SMC/LMC-mass (`m11b/d/e/h/i`) and Milky-Way-mass (`m12i/f/r`) $z = 0$ DR2 Core disks spanning the SPARC disk rotation-speed range ($V_{\rm flat} = 60\text{–}248\,\mathrm{km\,s^{-1}}$; excluding ultra-faint `m09`/`m10` dwarfs, Local-Group paired ELVIS runs, and additional `m11q`/`m12` halos not downloaded), paired with the matched `mhd` and `cosmic_ray` physics resimulations of the exact same 5 halos (`m11b/d/h/i`, `m12i`).
   - **Extraction & verification:** Locates each galaxy center via iterative shrinking-sphere stellar COM (retaining particles within $r < 65\,$kpc), sets $v_{\rm CM}$ from stars within $r < 5\,$kpc and disk normal $\hat{z}$ from cold neutral gas ($T < 2\times 10^4\,$K, $r < 15\,$kpc, weighted by $M_{\rm HI+He} = 1.33\,M_{\rm gas}\,f_{\rm HI}\,X_{\rm H}$), evaluates spherical enclosed-mass profiles on the 90-point grid ($0.25\text{–}45\,$kpc), computes direct 3D Plummer-softened ($\epsilon = 0.05\,$kpc) midplane radial accelerations averaged over $N_\phi = 8$ azimuths, and computes cold-HI kinematics ($T < 2\times 10^4\,$K, $|z| < \max(2.0, 0.25\,R)$; HI-mass-weighted median $V_{\phi,\rm HI}$ and mean $V_{R,\rm HI}$) plus $|z| < 10\,$kpc projected surface densities. All 18/18 manifest entries (39 HDF5 files) were verified live (HTTP 200) against the FlatHUB mirror, and `extract_fire2_profiles.py` was verified end-to-end against 6 live DR2 snapshots spanning both `m11` dwarfs and Milky-Way-mass `m12` disks, 4 halos, both resolution tiers (`res2100`/`res7100`), all 3 suites, and single/4-part layouts (`m11i_core`, `m11i_mhd`, `m11i_cr`, `m11b_mhd`, `m11e_core` exact all-particle; plus `m12r_core` 4-part `snapdir_600` with `--max-midplane-particles 500000`): shrinking-sphere centers agree to $1.9\text{–}12.9\,$pc, $M_{\rm bar,HI,30}$ to $(0.3\text{–}9.4)\times 10^{-6}$, $V_{\rm flat}$ to $(0.04\text{–}3.4)\times 10^{-5}$, midplane $g_{\star}/g_{\rm gas}/g_{\rm DM}$ to median relative differences $0.01\text{–}0.08\%$ / $0.02\text{–}0.81\%$ / $0.45\text{–}0.67\%$ exact ($0.25\%/1.64\%/1.10\%$ on `m12r_core` at 500k cap; exact all-particle summation reduces $\mathrm{rms}(\delta\ln g_{\rm DM})$ by $30\text{–}50\%$), and $V_{\phi,\rm HI}$ to $0.015\text{–}0.084\,\mathrm{km\,s^{-1}}$.

### 2.3 Exact Offline Reproduction Commands

The main statistical analysis runs offline on 1 CPU thread (`<1 GB` RAM, deterministic seeds, zero `PYTHONHASHSEED` dependence, runtime `383.0s` $\approx 6.4\,$min):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 renzo_analysis.py \
  --data-dir data --out-dir results \
  --n-mc 120 --n-perm 400 --n-mock-seeds 20 --ell 0.75 --photo-rel-err 0.015
```

Outputs: `results/renzo_results.json` and `results/sparc_per_galaxy_renzo.csv`. To independently regenerate or verify the simulation CSVs from raw public files:

```bash
python3 extract_eagle_profiles.py --raw-dir ./raw_eagle --download --out-dir ./tmp_eagle --verify-against data
python3 extract_fire2_profiles.py --raw-dir ./raw_fire2 --galaxies m11i_core m11i_mhd m11i_cr --download --out-dir ./tmp_fire2 --verify-against data
```

---

## 3. Methodology & Mathematical Identities

### 3.1 Common Quadratic Universal-Kriging High-Pass Operator $H = I - S(\ln R)$

To eliminate global inner-rise and quadratic turnover curvature leakage while preserving exact local differential response ratios, we work in logarithmic radius $u_i = \ln R_i$ and apply the **identical quadratic universal-kriging smoothing matrix** $S$ (squared-exponential kernel $K_{ij} = \exp[-\frac{1}{2}(u_i - u_j)^2 / \ell^2]$, fiducial $\ell = 0.75$ [$0.33\,$dex, matching spiral-arm/ring wavelengths], ridge $\lambda = 0.05$, and quadratic trend basis $X = [1, \tilde{u}, \tilde{u}^2]$) to both $\ln g_{\rm obs}$ and $\ln g_{\rm bar}$:
$$
S = P_{\rm poly} + K(K + \lambda I)^{-1}(I - P_{\rm poly}), \qquad H = I - S,
$$
where $P_{\rm poly} = X(X^\top A^{-1} X)^{-1} X^\top A^{-1}$ ($A = K + \lambda I$). Because $X = [1, \ln R, (\ln R)^2] \subset \ker(H)$:

1. **Exact Global $(D, i)$ Invariance:** Constant distance ($D \to \alpha_D D$) and inclination ($\sin i \to \alpha_i \sin i$) shifts add constants to $\ln g_{\rm obs}$ and $\ln g_{\rm bar}$, annihilated identically by $H[\mathbf{1}] \equiv \mathbf{0}$ (verified numerically to $1.1\times 10^{-13}$ in Table 4.2a).
2. **Exact Velocity–Acceleration Residual Equivalence:** Because $\ln g = 2\ln V - \ln R$ and $H[\ln R] \equiv \mathbf{0}$,
   $$
   \delta\ln g_{\rm obs} = H[\ln g_{\rm obs}] \equiv 2 H[\ln V_{\rm obs}], \qquad \delta\ln g_{\rm bar} = H[\ln g_{\rm bar}] \equiv 2 H[\ln V_{\rm bar}],
   $$
   so our correlation $r$ and slope $\beta_{\ln g}$ are **identically equal** to circular-speed log-residual statistics ($r \equiv r_{\ln V}$, $\beta_{\ln g} \equiv \beta_{\ln V}$). Direct linear-$V$ residuals $H[V_{\rm obs}]$ vs. $H[V_{\rm bar}]$ are also verified in Table 5.1.
3. **Quadratic Curvature Cancellation:** Because $H[(\ln R)^2] \equiv \mathbf{0}$, smooth analytic Freeman disks + NFW halos exhibit minimal residual curvature ($\mathrm{rms}(\delta\ln g_{\rm bar}) = 0.0041$, $43\times$ lower variance than SPARC's $0.0268$), yielding $0.0\%$ false matched features on the noisy zero-bumps null control (Table 4.3).
4. **Exact Analytical Limiting-Case Differential Responses:**
   - **Smooth-DM $\Lambda$CDM** ($\delta g_{\rm DM} = \beta_{\rm DM}\,\delta g_{\rm bar}$ with $\beta_{\rm DM} = 0$): $\beta_{\ln g}^{\rm Smooth\text{-}DM} = f_{\rm bar}(R) = g_{\rm bar,sm}/g_{\rm obs,sm}$.
   - **Strict-Locality RAR / MOND** (Simple IF, $a_0 = 1.07\times 10^{-10}\,\mathrm{m\,s^{-2}}$; Desmond 2023, `2303.11314`): $\beta_{\ln g}^{\rm MOND} = \mathcal{S}_{\rm RAR} \equiv \mathrm{d}\ln g_{\rm RAR}/\mathrm{d}\ln g_{\rm bar} \in [0.50, 1.00]$, requiring effective phantom-DM back-reaction $\beta_{\rm DM}^{\rm MOND} = \mathcal{S}_{\rm RAR}/f_{\rm bar} - 1$. (Substituting the McGaugh et al. 2016 MLS RAR IF with $g_\dagger = 1.20\times 10^{-10}\,\mathrm{m\,s^{-2}}$ changes the DM-dominated / LSB prediction by only $-0.004$ [$0.547$ vs. $0.551$, $<0.05\sigma$]; even the sharper Standard IF gives $0.511$ [$-4.5\sigma$ at $\sigma_{\rm local,bar} = 0.015$].)

Weighted regressions use inverse-variance weights $w_j = [\sigma_{\delta\ln g_{\rm obs},j}^2 + 0.03^2]^{-1}$ (trimming 1 edge point; checked at `0, 1, 2`), variance-weighted theoretical predictions $\langle f_{\rm bar}\rangle_{w x^2}$ and $\langle \mathcal{S}_{\rm RAR}\rangle_{w x^2}$, galaxy-block-bootstrap ($B = 400$) SEs/95% CIs, and explicit EIV attenuation $\alpha_{\rm atten} = \mathrm{Var}_{\rm err}/\mathrm{Var}_{\rm tot}$ (fiducial threshold $\alpha_{\rm atten} < 0.65$; extended to $\alpha_{\rm atten} < 0.92$ in the conditional noise diagnostic Table 4.2c with high-attenuation rows explicitly flagged).

### 3.2 Variance-Matched Wiener Benchmarks, Coherent Nuisances, and Total-Error Propagation

To avoid double-counting local baryonic noise when building SPARC-grid `smooth_dm` and `mond` mocks (since SPARC's observed $V_{\rm bar}$ already contains photometric/HI noise), `precompute_clean_benchmarks` solves the exact stratum-wise quadratic Wiener shrinkage $y_{\rm clean} = y_{\rm obs} - c_s H y_{\rm obs}$ in each $f_{\rm bar}$ bin (`<0.25`, `0.25–0.50`, `>=0.50`: $c_s = 0.054, 0.146, 0.396$ at $\sigma_{\rm local,bar} = 0.015$) so that after injecting fresh independent $\sigma_{\rm local,bar}$, noisy mocks match SPARC's observed $\mathrm{rms}(\delta\ln g_{\rm bar}) = 0.0268$ and $\alpha_{\rm atten} = 0.28\text{–}0.29$ identically (Table 4.3).

Coherent per-galaxy Monte Carlo propagation ($N_{\rm MC} = 120$) draws $(D, i, \Upsilon_d, \Upsilon_b, \Upsilon_g)$ coherently across radius (Desmond 2023 lognormal $\Upsilon$ priors: $\ln\Upsilon_d \sim \mathcal{N}(-0.7235, 0.2462^2)$, $\ln\Upsilon_b \sim \mathcal{N}(-0.3870, 0.2462^2)$, $\ln\Upsilon_g \sim \mathcal{N}(-0.005, 0.10^2)$) plus pointwise velocity noise $e_{V_{\rm obs}}$ and assumed local baryonic error $\sigma_{\rm local,bar}$ (fiducial $0.015$, i.e., $\sim 0.75\%$ in $V_{\rm bar}$, swept across $[0.000, 0.040]$ in Table 4.2c). **Total combined uncertainties** for every stratum propagate galaxy-block bootstrap ($\sigma_{\rm boot}$), full coherent $(D, i, \Upsilon)$ + measurement MC ($\sigma_{\rm full\_nuis}$, scaled by $(1-\alpha)^{-1}$ for EIV), and 15% radial thinning ($\sigma_{\rm samp15}$) in quadrature:
$$
\sigma_{\rm tot}(\beta_{\ln g}^{\rm OLS}) = \sqrt{\sigma_{\rm boot,OLS}^2 + \sigma_{\rm full\_nuis,OLS}^2 + \sigma_{\rm samp15,OLS}^2}, \qquad
\sigma_{\rm tot}(\beta_{\ln g}^{\rm EIV}) = \sqrt{\sigma_{\rm boot,EIV}^2 + \left(\frac{\sigma_{\rm full\_nuis,OLS}}{1 - \alpha}\right)^2 + \sigma_{\rm samp15,EIV}^2}.
$$
We also compute the non-double-counted coherent-only variant $\sigma_{\rm tot,coh}$ (substituting coherent $(D, i, \Upsilon)$-only SD for $\sigma_{\rm full\_nuis}$); all headline significances use the more conservative $\sigma_{\rm tot}$ (and add mock SD $\sigma_{\rm mock}$ in quadrature for mock comparisons). Discrete features use the same operator $H$ (`feat_smoother = smoother`) at $|z_i| \ge 2.0$ over $\ge 2$ contiguous points, matching same-sign features overlapping in index or within $\max(0.6\,\mathrm{kpc}, 0.15\,R_{\rm peak})$, calibrated against $N_{\rm perm} = 400$ within-galaxy circular-shift permutations on SPARC and pooled 20-seed ($\times 10$ perms $= 200$ ensemble shifts) nulls on all mocks (flagging `N/A` whenever pooled feature count $< 5$).

---

## 4. Main Results

### 4.1 SPARC Stratified Residual Correlations & Differential Response (Fiducial $\sigma_{\rm local,bar} = 0.015$, Total-Error Significances)

Table 4.1 summarizes all 10 strata on the 115 representative SPARC disks ($2{,}666$ interior points; circular-shift null $r_{\rm null} = -0.012 \pm 0.025$; per-galaxy median $r = +0.208$, mean $r = +0.204$, MC mean $r = +0.076$; EIV slopes and significances are **conditional on $\sigma_{\rm local,bar} = 0.015$**, using total combined SE $\sigma_{\rm tot}$ across bootstrap, full coherent+measurement nuisances, and 15% radial sampling; dependence on $\sigma_{\rm local,bar} \in [0.000, 0.040]$ is given in Table 4.2c):

| Stratum | $N_{\rm pts}$ ($N_{\rm gal}$) | $f_{\rm bar,eff}$ | $\mathrm{rms}_x$ ($\alpha$) | $r_w \pm \mathrm{SE}_{\rm boot}$ ($\mathrm{SE}_{\rm tot}$) | $\beta_{\ln g}^{\rm OLS} \pm \mathrm{SE}_{\rm boot}$ ($\mathrm{SE}_{\rm tot}$) | $\beta_{\ln g}^{\rm EIV} \pm \mathrm{SE}_{\rm boot}$ ($\mathrm{SE}_{\rm tot}$) | Smooth-DM / MOND Pred | $z_{\rm tot}$ vs. DM / MOND *(at $0.015$)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **All SPARC** | 2,666 (115) | 0.38 | 0.0268 (0.28) | **$+0.190 \pm 0.044$** (0.048) | $+0.231 \pm 0.056$ (0.065) | **$+0.319 \pm 0.086$ (0.098)** | 0.38 / 0.63 | $-0.6\sigma$ / **$-3.1\sigma$** |
| **DM-dom ($f_{\rm bar} < 0.25$)** | 762 (70) | **0.16** | 0.0352 (0.17) | **$+0.085 \pm 0.057$** (0.067) | **$+0.071 \pm 0.051$ (0.075)** | **$+0.085 \pm 0.067$ (0.094)** | **0.16 / 0.55** | **$-0.8\sigma$ / $-4.9\sigma$** |
| Intermediate ($0.25\text{–}0.50$) | 915 (95) | 0.37 | 0.0252 (0.31) | $+0.257 \pm 0.056$ (0.068) | $+0.374 \pm 0.087$ (0.119) | $+0.544 \pm 0.142$ (0.185) | 0.37 / 0.63 | $+0.9\sigma$ / $-0.4\sigma$ |
| Baryon-dom ($\ge 0.50$) | 989 (67) | 0.72 | 0.0219 (0.40) | $+0.221 \pm 0.076$ (0.088) | $+0.307 \pm 0.101$ (0.137) | $+0.512 \pm 0.173$ (0.235) | 0.72 / 0.75 | $-0.9\sigma$ / $-1.0\sigma$ |
| Inner ($R < 1.5\,R_{\rm eff}$) | 1,071 (110) | 0.57 | 0.0271 (0.25) | $+0.249 \pm 0.076$ (0.083) | $+0.322 \pm 0.103$ (0.123) | $+0.427 \pm 0.138$ (0.164) | 0.57 / 0.71 | $-0.9\sigma$ / $-1.7\sigma$ |
| Mid ($1.5\text{–}3.0\,R_{\rm eff}$) | 716 (112) | 0.36 | 0.0283 (0.26) | $+0.186 \pm 0.057$ (0.065) | $+0.183 \pm 0.060$ (0.080) | $+0.246 \pm 0.085$ (0.111) | 0.36 / 0.62 | $-1.0\sigma$ / **$-3.4\sigma$** |
| Outer ($R \ge 3.0\,R_{\rm eff}$) | 879 (83) | 0.23 | 0.0256 (0.32) | $+0.147 \pm 0.051$ (0.060) | $+0.193 \pm 0.081$ (0.099) | $+0.281 \pm 0.172$ (0.192) | 0.23 / 0.57 | $+0.3\sigma$ / $-1.5\sigma$ |
| **LSB** ($\Sigma_{\rm eff,\star} < 20$) | 516 (33) | **0.20** | 0.0423 (0.11) | **$+0.149 \pm 0.059$** (0.075) | **$+0.111 \pm 0.045$ (0.087)** | **$+0.125 \pm 0.052$ (0.098)** | **0.20 / 0.55** | **$-0.8\sigma$ / $-4.4\sigma$** |
| **Int-SB** ($20\text{–}100$) | 440 (26) | **0.23** | 0.0430 (0.10) | **$+0.167 \pm 0.073$** (0.087) | **$+0.133 \pm 0.065$ (0.099)** | **$+0.149 \pm 0.079$ (0.115)** | **0.23 / 0.57** | **$-0.7\sigma$ / $-3.7\sigma$** |
| HSB ($\ge 100$) | 1,710 (56) | 0.55 | 0.0207 (0.47) | $+0.224 \pm 0.067$ (0.072) | $+0.353 \pm 0.102$ (0.115) | $+0.660 \pm 0.203$ (0.227) | 0.55 / 0.70 | $+0.5\sigma$ / $-0.2\sigma$ |

Individual SPARC disks exhibit clear positive local correspondences (`NGC2403` $r=+0.727$, 2/3 RC features matched; `NGC6015` $r=+0.345$, 2/2 matched; `NGC5033` $r=+0.722$, 1/1 matched; `NGC1003` 1/1 matched; `UGC00731` $r=+0.848$; `NGC5055` $r=+0.780$). Across the population at fiducial $\sigma_{\rm local,bar} = 0.015$, $\beta_{\ln g}^{\rm EIV}$ drops smoothly with $f_{\rm bar}$ — from $+0.660$ in HSB ($f_{\rm bar}=0.55$) down to $+0.125\text{–}+0.149$ in LSB/Int-SB ($f_{\rm bar}=0.20\text{–}0.23$) and $+0.085 \pm 0.094_{\rm tot}$ in DM-dominated regions ($f_{\rm bar}=0.16$) — tracking Smooth-DM $f_{\rm bar}$ within $1.0\sigma$ in every stratum while sitting **$3.7\text{–}4.9\sigma$** (total error; $5.1\text{–}7.4\sigma$ with coherent-only nuisances) below strict-locality MOND's $\ge 0.55$ floor. As quantified in Section 4.2, this MOND separation depends strongly on the assumed local baryonic noise in the DM-dominated and LSB subsets.

### 4.2 Complete Propagated Uncertainty Budget & Conditional Local Baryonic Noise Analysis

#### Table 4.2a: Decomposed Error Budget Across Uncertainty Channels (at $\sigma_{\rm local,bar} = 0.015$)

| Uncertainty Source | $N_{\rm draws}$ | All $\sigma(\beta_{\rm OLS})$ | DM-dom $\sigma(\beta_{\rm OLS})$ | LSB $\sigma(\beta_{\rm OLS})$ | Int-SB $\sigma(\beta_{\rm OLS})$ | Physical / Mathematical Origin |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Distance $D$ only** | 30 | **$1.1\times 10^{-13}$** | 0.0241 | $2.9\times 10^{-13}$ | $1.8\times 10^{-13}$ | Exact $H[\mathbf{1}]=0$ invariance; bin-boundary crossing in $f_{\rm bar} < 0.25$ |
| **Inclination $i$ only** | 30 | **$4.9\times 10^{-14}$** | 0.0104 | $1.9\times 10^{-13}$ | $5.0\times 10^{-14}$ | Exact $H[\mathbf{1}]=0$ invariance; bin-boundary crossing in $f_{\rm bar} < 0.25$ |
| **Coherent $\Upsilon_d, \Upsilon_b, \Upsilon_g$ only** | 120 | 0.0081 | 0.0190 | 0.0122 | 0.0084 | Differential local shapes between disk, bulge, and gas components |
| **Joint coherent $(D, i, \Upsilon)$ only** | 120 | 0.0074 | 0.0274 | 0.0119 | 0.0102 | All global galaxy nuisances jointly (no extra measurement noise) |
| **Full coherent $(D,i,\Upsilon) + e_{V_{\rm obs}} + \sigma_{\rm local,bar}$** | 120 | 0.0302 | 0.0533 | 0.0716 | 0.0713 | Includes velocity + local baryonic measurement perturbations |
| **Radial sampling (15% random thinning)** | 20 | 0.0151 | 0.0137 | 0.0196 | 0.0223 | Rebuilding $H(R_{\rm sub})$ on thinned grids (`B->O` $4.1\%$, `O->B` $29.0\%$) |
| **Radial sampling (30% random thinning)** | 20 | 0.0201 | 0.0210 | 0.0213 | 0.0379 | Aggressive sparsity test (`B->O` $3.5\%$, `O->B` $25.3\%$) |
| **Galaxy-block bootstrap (sample variance)** | 400 | 0.0559 | 0.0514 | 0.0448 | 0.0647 | Finite-sample variance across 115 SPARC disks |
| **Combined total $\sigma_{\rm tot}(\beta_{\rm OLS})$** | — | **0.0653** | **0.0753** | **0.0867** | **0.0988** | Quadrature: boot + full nuis/meas + 15% samp |
| **Combined total $\sigma_{\rm tot}(\beta_{\rm EIV})$** *(coh-only)* | — | **0.0981** *(0.0893)* | **0.0944** *(0.0768)* | **0.0981** *(0.0578)* | **0.1150** *(0.0837)* | Propagated to EIV at $\sigma_{\rm local,bar}=0.015$ |

#### Table 4.2b: Subset-Specific Local Baryonic Noise Variance Bounds & Roughness Diagnostics

Because SPARC does not publish radial pointwise error bars on $V_{\rm disk}(R)$ or $V_{\rm gas}(R)$, we test what SPARC itself bounds in each stratum: the subset-specific variance upper bound $\sigma_{\rm local,bar}^{\max} = \sqrt{(\mathrm{Var}_w(\delta\ln g_{\rm bar}) - \mathrm{Var}_{\Upsilon})/\mathbb{E}_w[\sum_j H_{ij}^2]}$ (where $\alpha_{\rm atten} = 1$), the median local gas fraction $f_{\rm gas,loc} = g_{\rm gas}/g_{\rm bar}$, the robust second-difference white-noise floor $\hat{\sigma}_{\rm wn}^{\rm MAD} = 1.4826\,\mathrm{med}(|\Delta^2\ln g_{\rm bar}|/\sqrt{6})$, and the lag-1 autocorrelation $\rho_1(\delta\ln g_{\rm bar})$ compared with pure white noise passed through $H$:

| Stratum | $\mathrm{rms}_x$ | $\mathbb{E}_w[\sum_j H_{ij}^2]$ | **Subset $\sigma_{\rm local,bar}^{\max}$** | Median $f_{\rm gas,loc}$ | $\hat{\sigma}_{\rm wn}^{\rm MAD}$ (RMS) | $\rho_1^{\rm obs}$ *(white-noise $\rho_1$)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| All SPARC ($2{,}666$ pts) | 0.0268 | 0.809 | **0.0296** | 0.08 | 0.0114 (0.0517) | $+0.473$ *($-0.236$)* |
| **DM-dom ($f_{\rm bar} < 0.25$)** | **0.0352** | 0.800 | **0.0390** | **0.39** | 0.0135 (0.0518) | $+0.463$ *($-0.234$)* |
| Intermediate ($0.25\text{–}0.50$) | 0.0252 | 0.820 | 0.0277 | 0.11 | 0.0107 (0.0405) | $+0.475$ *($-0.230$)* |
| Baryon-dom ($\ge 0.50$) | 0.0219 | 0.805 | 0.0243 | 0.00 | 0.0110 (0.0602) | $+0.498$ *($-0.242$)* |
| **LSB** ($\Sigma_{\rm eff,\star} < 20$) | **0.0423** | 0.718 | **0.0494** | **0.46** | 0.0216 (0.0660) | $+0.385$ *($-0.301$)* |
| **Int-SB** ($20\text{–}100$) | **0.0430** | 0.744 | **0.0496** | **0.22** | 0.0169 (0.0479) | $+0.524$ *($-0.290$)* |
| HSB ($\ge 100$) | 0.0207 | 0.830 | **0.0226** | 0.03 | 0.0084 (0.0476) | $+0.566$ *($-0.203$)* |

Two key diagnostics emerge — reinforced by two further checks stored in `sparc_local_noise_analysis`:
1. **Subset bounds & stellar-vs-HI-gas split inside DM-dom:** The all-radius variance bound ($0.0296$, dominated by bright HSB disks where $\sigma_{\max} = 0.0226$) does **not** restrict the DM-dominated ($\sigma_{\max} = 0.0390$), LSB ($\sigma_{\max} = 0.0494$), or Int-SB ($\sigma_{\max} = 0.0496$) subsets, which have much higher gas fractions ($f_{\rm gas} = 0.39\text{–}0.46$ vs. $0.03$ in HSB). Splitting `DM-dom (f_bar < 0.25)` directly by local gas fraction (`dm_dom_gas_split`) reveals why: **stellar-majority DM-dom points** ($f_{\rm gas} < 0.50$, $486$ pts, $65$ gal, median $f_{\rm gas} = 0.24$) are much quieter ($\mathrm{rms}_x = 0.0276$, $\sigma_{\max} = 0.0304$; for $f_{\rm gas} < 0.30$: $299$ pts, $\mathrm{rms}_x = 0.0235$, $\sigma_{\max} = 0.0258$) with zero/slightly negative correlation ($r = -0.016 \pm 0.088_{\rm boot}$, $\beta_{\rm OLS} = -0.017 \pm 0.180_{\rm tot}$, $\beta_{\rm EIV} = -0.024 \pm 0.252_{\rm tot}$, $-2.3\sigma$ vs. MOND $0.56$), whereas **HI-gas-majority DM-dom points** ($f_{\rm gas} \ge 0.50$, $276$ pts, $40$ gal, median $f_{\rm gas} = 0.67$) drive **both** the elevated variance ($\mathrm{rms}_x = 0.0461$, $\sigma_{\max} = 0.0513$) **and** the positive correlation and statistical leverage ($r = +0.191 \pm 0.035_{\rm boot}$, $\beta_{\rm OLS} = +0.121 \pm 0.096_{\rm tot}$, $\beta_{\rm EIV}(0.015) = +0.134 \pm 0.112_{\rm tot}$, $-0.1\sigma$ vs. Smooth-DM $0.15$ and $-3.7\sigma$ vs. MOND $0.54$). Because the DM-dominated leverage comes largely from heterogeneous legacy 21-cm HI maps with no published radial error bars, independent radial HI error characterization is essential.
2. **Radially correlated baryonic noise transfer through $H(\ell = 0.75)$:** While the robust second-difference white-noise floor ($\hat{\sigma}_{\rm wn}^{\rm MAD} = 0.0135$ in DM-dom, $0.0216$ in LSB) and positive lag-1 autocorrelation ($\rho_1 = +0.463$ vs. $-0.234$ for white noise) show that most DM-dominated residual variance is radially coherent, evaluating the exact GP error transfer ratio $T(\ell_{\rm err}) = \mathbb{E}_w[(H\Sigma(\ell_{\rm err})H^\top)_{ii}]/\mathbb{E}_w[(HH^\top)_{ii}]$ on the DM-dom grids (`correlated_noise_transfer`) distinguishes which error scales can and cannot attenuate the slope: broad radial $\Upsilon_\star(R)$ or warp gradients ($\ell_{\rm err} \ge 0.60\text{–}0.75$ in $\ln R$) are suppressed by $15\text{–}30\times$ in amplitude ($T = 0.0042\text{–}0.0011$) and **cannot** produce the attenuation, whereas short-to-moderate scale correlated systematics ($\ell_{\rm err} = 0.15, 0.25, 0.40$ in $\ln R$, e.g. HI beam/ring flux errors or local star-forming-ring $\Upsilon_\star(R)$ oscillations) carry $T = 0.368, 0.143, 0.0315$ ($1/\sqrt{T} = 1.65\times, 2.64\times, 5.63\times$) and produce positive $\rho_1 = +0.50\text{–}+0.70$ bracketing SPARC's $+0.463$ — meaning correlated $\ln g_{\rm bar}$ errors of RMS $4.2\text{–}5.8\%$ ($\ell_{\rm err}=0.15$), $6.7\text{–}9.2\%$ ($\ell_{\rm err}=0.25$), or $14\text{–}20\%$ ($\ell_{\rm err}=0.40$) reproduce white-noise $\sigma_{\rm local,bar} = 0.025\text{–}0.035$. Because SPARC 1D tables cannot separate such short-to-moderate scale baryonic systematics from genuine bumps, all MOND comparisons must be treated as **conditional on $\sigma_{\rm local,bar}$**.

#### Table 4.2c: Conditional Dependence of EIV Slopes, Variance-Matched Mocks, and Total-Error MOND Significances on $\sigma_{\rm local,bar}$

Table 4.2c evaluates SPARC $\beta_{\ln g}^{\rm EIV}$, total-error SE ($\sigma_{\rm tot}$ combining bootstrap + full nuisances at each $\sigma_{\rm local,bar}$ + 15% sampling), total-error $z_{\rm tot}$ against Smooth-DM and MOND theory, the exact SPARC-variance-matched attenuated MOND expectation $\beta_{\rm MOND}^{\rm att} = (1-\alpha_{\rm SPARC})\mathcal{S}_{\rm RAR}$ (avoiding ratio division), and galaxy-binned Wiener Smooth-DM / MOND mocks ($M=20$ at $0.015$; $M=10$ at other grid points) across $\sigma_{\rm local,bar} \in [0.000, 0.040]$ (rows with $\alpha \ge 0.65$ are flagged `†` as high-attenuation):

| Assumed $\sigma_{\rm local,bar}$ | DM-dom $\alpha$ | DM-dom $\beta_{\rm EIV} \pm \mathrm{SE}_{\rm boot}$ ($\mathrm{SE}_{\rm tot}$) | DM-dom $z_{\rm tot}$ vs. DM / **MOND** | DM-dom $\beta_{\rm MOND}^{\rm att}$ ($z_{\rm OLS}$) / Mock DM, MOND ($z_{\rm mock}$) | LSB $\alpha$ | LSB $\beta_{\rm EIV} \pm \mathrm{SE}_{\rm tot}$ ($z_{\rm tot}$ vs. **MOND**) | Int-SB $\beta_{\rm EIV} \pm \mathrm{SE}_{\rm tot}$ ($z_{\rm tot}$ vs. **MOND**) | All $\alpha$ / $\beta_{\rm EIV} \pm \mathrm{SE}_{\rm tot}$ ($z_{\rm tot}$ vs. **MOND**) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000` | 0.02 | $+0.072 \pm 0.055$ (0.093) | $-1.0\sigma$ / **$-5.2\sigma$** | $+0.541$ ($-5.2\sigma$) / $+0.173$, $+0.585$ ($-4.6\sigma$) | 0.02 | $+0.113 \pm 0.095$ (**$-4.6\sigma$**) | $+0.135 \pm 0.094$ (**$-4.7\sigma$**) | 0.01 / $+0.235 \pm 0.068$ (**$-5.7\sigma$**) |
| `0.010` | 0.09 | $+0.078 \pm 0.061$ (0.095) | $-0.9\sigma$ / **$-5.0\sigma$** | $+0.504$ ($-5.0\sigma$) / $+0.165$, $+0.533$ ($-4.6\sigma$) | 0.06 | $+0.118 \pm 0.092$ (**$-4.7\sigma$**) | $+0.141 \pm 0.113$ (**$-3.8\sigma$**) | 0.13 / $+0.266 \pm 0.077$ (**$-4.7\sigma$**) |
| **`0.015`** | **0.17** | **$+0.085 \pm 0.067$ (0.094)** | **$-0.8\sigma$ / $-4.9\sigma$** | **$+0.459$ ($-5.1\sigma$) / $+0.126$, $+0.479$ ($-4.5\sigma$)** | **0.11** | **$+0.125 \pm 0.098$ ($-4.4\sigma$)** | **$+0.149 \pm 0.115$ ($-3.7\sigma$)** | **0.28 / $+0.319 \pm 0.098$ ($-3.1\sigma$)** |
| `0.020` | 0.29 | $+0.100 \pm 0.108$ (0.132) | $-0.5\sigma$ / **$-3.4\sigma$** | $+0.391$ ($-4.2\sigma$) / $+0.115$, $+0.439$ ($-3.7\sigma$) | 0.19 | $+0.137 \pm 0.120$ (**$-3.5\sigma$**) | $+0.162 \pm 0.126$ (**$-3.3\sigma$**) | 0.49 / $+0.453 \pm 0.195$ ($-0.9\sigma$) |
| `0.025` | 0.44 | $+0.128 \pm 0.183$ (0.204) | $-0.2\sigma$ / **$-2.1\sigma$** | $+0.306$ ($-3.2\sigma$) / $+0.095$, $+0.342$ ($-3.0\sigma$) | 0.29 | $+0.156 \pm 0.132$ (**$-3.0\sigma$**) | $+0.184 \pm 0.160$ ($-2.4\sigma$) | 0.76† / $+0.960 \pm 0.652$ ($+0.5\sigma$) |
| `0.030` | 0.63 | $+0.194 \pm 0.284$ (0.317) | $+0.1\sigma$ / **$-1.1\sigma$** | $+0.202$ ($-1.8\sigma$) / $+0.075$, $+0.277$ ($-2.4\sigma$) | 0.40 | $+0.186 \pm 0.151$ ($-2.4\sigma$) | $+0.219 \pm 0.257$ ($-1.4\sigma$) | 1.09 *(>1)* / N/A |
| `0.035` | 0.86† | **$+0.495 \pm 0.307$ (0.469)** | $+0.7\sigma$ / **$-0.1\sigma$** | **$+0.079$ ($-0.1\sigma$)** / $+0.058$, $+0.236$ ($-2.0\sigma$)* | 0.54 | $+0.243 \pm 0.250$ ($-1.2\sigma$) | $+0.284 \pm 0.504$ ($-0.6\sigma$) | 1.48 *(>1)* / N/A |
| `0.040` | 1.11 *(>1)* | N/A *(exceeds $\sigma_{\max}$)* | N/A | N/A | 0.70† | $+0.375 \pm 0.397$ ($-0.4\sigma$) | $+0.432 \pm 0.537$ ($-0.3\sigma$) | 1.93 *(>1)* / N/A |

*\*At $\sigma_{\rm local,bar} = 0.035$, the galaxy-binned Wiener MOND mock has slightly higher DM-dom $\mathrm{rms}_x = 0.0399$ ($\alpha_{\rm mock} = 0.68$) than SPARC ($0.0352$, $\alpha = 0.86$) because RAR shifts a few outer points across $f_{\rm bar} = 0.25$; matching SPARC's exact DM-dom variance gives $\beta_{\rm MOND}^{\rm att} = +0.079$ ($-0.1\sigma$ vs. SPARC $\beta_{\rm OLS} = +0.071 \pm 0.075_{\rm tot}$), agreeing identically with the EIV test ($-0.1\sigma$).*

Interpolating the total-error curves gives exact critical local baryonic noise thresholds:
- **DM-dom ($f_{\rm bar} < 0.25$):** EIV tension with strict-locality MOND drops below **$3\sigma$ at $\sigma_{\rm local,bar} = 0.0215$** and below **$2\sigma$ at $\sigma_{\rm local,bar} = 0.0254$** (direct OLS vs. SPARC-matched attenuated MOND crosses $3\sigma$ at $0.0258$ and $2\sigma$ at $0.0292$, reaching $-0.1\sigma$ at $0.035$). An empirical non-Gaussian $B = 2{,}000$ galaxy-block bootstrap check (`dm_dom_nongaussian_eiv_boot`) confirms this transition directly: $P_{\rm boot}(\beta_{\rm EIV} \ge 0.55\text{ or }\alpha \ge 0.98) = 0.000$ at $0.015$, $0.001$ at $0.020$, $0.024$ at $0.025$ (finite 95% CI $[-0.050, +0.533]$), $0.155$ at $0.030$ ($5.4\%$ denominator collapse), and $0.450$ at $0.035$ ($29.3\%$ denominator collapse).
- **LSB ($\Sigma_{\rm eff,\star} < 20$):** EIV tension drops below **$3\sigma$ at $\sigma_{\rm local,bar} = 0.0249$** and below **$2\sigma$ at $\sigma_{\rm local,bar} = 0.0318$** (attenuated-OLS $0.0259 / 0.0336$; mock comparison $0.0181 / 0.0261$; EIV reaches $-0.4\sigma$ at $0.040$).
- **Int-SB ($20\text{–}100$):** EIV tension drops below **$3\sigma$ at $\sigma_{\rm local,bar} = 0.0216$** and below **$2\sigma$ at $\sigma_{\rm local,bar} = 0.0271$** (attenuated-OLS $0.0246 / 0.0309$; mock comparison $0.0172 / 0.0261$).

Note that because our EIV estimator and bin-0 Wiener shrinkage operate independently on the $f_{\rm bar} < 0.25$ subset, the DM-dominated column of Table 4.2c holds identically even if bright HSB disks stay fixed at $\sigma_{\rm local,bar} \le 0.015$ while faint/gas-rich DM-dominated points carry larger local baryonic noise. Even more directly, a **two-component $(\sigma_{\rm star}, \sigma_{\rm gas})$ local noise model** (`two_component_star_gas_noise`) holding Spitzer $3.6\,\mu\mathrm{m}$ stellar local noise fixed at $\sigma_{\rm star} = 0.015$ ($0.75\%$ in $V_{\rm disk}$) while varying only the local HI gas error $\sigma_{\rm gas}$ (weighted locally by $f_{\rm gas}(R)$) shows HI-only variance bounds $\sigma_{\rm gas}^{\max} = 0.101$ ($5.1\%$ in $V_{\rm gas}$) overall, $0.119$ ($6.0\%$) in HSB, $0.082$ ($4.1\%$) in DM-dom, and $0.077$ ($3.8\%$) in LSB: a completely plausible $3.0\%\text{–}3.75\%$ local HI error ($\sigma_{\rm gas} = 0.060\text{–}0.075$ in $\ln g_{\rm gas}$) leaves both All SPARC ($\alpha = 0.48\text{–}0.64$) and HSB ($\alpha = 0.54\text{–}0.63$) comfortably within their variance bounds while reducing DM-dominated MOND tension to $-1.3\sigma$ ($\beta_{\rm EIV} = +0.167 \pm 0.291_{\rm tot}$) at $3.0\%$ and $-0.1\sigma$ ($\beta_{\rm EIV} = +0.487 \pm 0.467_{\rm tot}$, $\alpha = 0.85$) at $3.75\%$ (LSB $-0.7\sigma$ at $3.0\%$). Finally, an exact **70-galaxy leave-one-galaxy-out jackknife** in `DM-dom` (`dm_dom_loo_jackknife`) confirms no single outlier galaxy drives these results: dropping any galaxy keeps $r \in [+0.073, +0.126]$, $\beta_{\rm OLS} \in [+0.064, +0.104]$ (JK SE $0.048$ vs. boot $0.051$), $\beta_{\rm EIV}(0.015) \in [+0.077, +0.124]$ (JK SE $0.059$ vs. boot $0.067$), and $\mathrm{rms}_x \in [0.0308, 0.0361]$.

### 4.3 Zero-Bumps Null & Variance-Matched Wiener $M=20$ Benchmarks (at $\sigma_{\rm local,bar} = 0.015$)

Table 4.3 compares SPARC against noiseless limiting cases, the 100% smooth **Zero-Bumps Freeman+NFW null**, and $M = 20$ variance-matched Wiener-denoised Smooth-DM and MOND benchmarks at fiducial $\sigma_{\rm local,bar} = 0.015$ (with optional correlated GP velocity noise $\sigma_{\rm GP} = 5.1\,\mathrm{km\,s^{-1}}, \ell_{\rm GP} = 1.9\,$kpc from da Silva 2026, `2612.25635`; pooled 20-seed feature rates and 200-shift nulls):

| Model / Sample | $\mathrm{rms}_x$ ($\alpha$) | All $r_w$ (med $\pm$ SD) | All $\beta_{\ln g}^{\rm OLS}$ | DM-dom $\beta_{\ln g}^{\rm OLS}$ | Bar-dom $\beta_{\ln g}^{\rm OLS}$ | Pooled `B->O` (null) | Pooled `O->B` (null) | Pooled $N_{\rm bar}$ / $N_{\rm obs}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **SPARC Observed ($N=115$)** | **0.0268 (0.28)** | **$+0.190 \pm 0.044$** | **$+0.231 \pm 0.065_{\rm tot}$** | **$+0.071 \pm 0.075_{\rm tot}$** | $+0.307 \pm 0.137_{\rm tot}$ | **3.4%** (2.1%) | **24.0%** (15.6%) | 176 / 25 |
| `zero_bumps_noiseless` (limit) | 0.0041 (—) | $+0.539$ | $+0.590$ | $+0.455$ | $+0.899$ | 0.0% (—) | N/A ($N_{\rm obs}=0$) | 38 / 0 |
| `smooth_dm_noiseless` (limit) | 0.0268 (—) | $+0.814$ | $+0.375$ (th: $0.37$) | $+0.160$ (th: $0.16$) | $+0.696$ (th: $0.70$) | 0.4% (—) | 100.0% ($n=2$) | 489 / 2 |
| `mond_noiseless` (limit) | 0.0268 (—) | $+0.986$ | $+0.629$ (th: $0.63$) | $+0.546$ (th: $0.55$) | $+0.750$ (th: $0.75$) | 0.8% (—) | 100.0% ($n=4$) | 489 / 4 |
| **`zero_bumps_sparc_noise` ($M=20$)** | 0.0141 (1.00) | **$+0.019 \pm 0.018$** | $+0.067 \pm 0.063$ | **$+0.028 \pm 0.092$** | $+0.059 \pm 0.092$ | **0.0%** (0.5%) | **0.0%** (0.5%) | 60 / 60 |
| **`smooth_dm_sparc_noise` ($M=20$)** | **0.0268 (0.29)** | $+0.128 \pm 0.017$ | **$+0.241 \pm 0.032$** | **$+0.126 \pm 0.060$** | $+0.371 \pm 0.073$ | 1.1% (0.7%) | 37.2% (22.8%) | 3,390 / 94 |
| **`smooth_dm_gp_noise` ($M=20$)** | **0.0268 (0.29)** | $+0.120 \pm 0.030$ | **$+0.262 \pm 0.067$** | **$+0.155 \pm 0.089$** | $+0.399 \pm 0.074$ | 6.1% (4.5%) | **23.0%** (17.6%) | 3,413 / 900 |
| **`mond_sparc_noise` ($M=20$)** | **0.0266 (0.29)** | $+0.234 \pm 0.013$ | $+0.465 \pm 0.033$ | **$+0.479 \pm 0.050$** | $+0.466 \pm 0.067$ | 3.2% (1.5%) | **68.8%** (34.1%) | 3,384 / 154 |
| **`mond_gp_noise` ($M=20$)** | **0.0268 (0.28)** | $+0.211 \pm 0.021$ | $+0.474 \pm 0.051$ | **$+0.512 \pm 0.088$** | $+0.461 \pm 0.094$ | 8.5% (5.2%) | 31.3% (19.6%) | 3,364 / 922 |

All four Wiener-denoised benchmarks at $\sigma_{\rm local,bar} = 0.015$ match SPARC's $\mathrm{rms}_x = 0.0268$ and $\alpha_{\rm atten} = 0.28\text{–}0.29$ to three decimal places. Against these mocks (using SPARC's total uncertainty $\sigma_{\rm tot} = 0.075$ in DM-dom and $0.065$ overall combined in quadrature with mock SD), SPARC agrees with `smooth_dm_sparc_noise` and `smooth_dm_gp_noise` on all-radii slope ($-0.1\sigma$ / $-0.3\sigma$), DM-dominated slope ($-0.6\sigma$ / $-0.7\sigma$), and `O->B` match rate ($24.0\%$ vs. $23.0\%$ with GP noise), while sitting **$-4.5\sigma$** below `mond_sparc_noise` ($+0.479 \pm 0.050$) and **$-3.8\sigma$** below `mond_gp_noise` ($+0.512 \pm 0.088$) in DM-dominated regions — conditional on $\sigma_{\rm local,bar} = 0.015$ (Table 4.2c shows how this mock tension drops to $-2.4\sigma$ at $0.030$ and $-2.0\sigma$ at $0.035$).

### 4.4 Real Cosmological Hydrodynamical $\Lambda$CDM Simulations & Direct Local DM Back-Reaction

#### Direct Measurement of Local DM Back-Reaction & Diagnosis of the Spherical-Smoothing Artifact

Table 4.4 compares direct local dark-matter back-reaction $\beta_{\rm DM} = \delta g_{\rm DM}/\delta g_{\rm bar}$ under quadratic `deg=2` kriging ($\ell = 0.75$) versus linear `deg=1` kriging ($\ell = 0.55$) across spherical and exact midplane gravity ($B = 300$ galaxy-block bootstrap SEs and 95% CIs):

| Hydrodynamical Suite & Gravity Def. | $N_{\rm gal}$ ($N_{\rm pts}$) | $\mathrm{rms}(\delta\ln g_{\rm bar})$ | $\mathrm{rms}(\delta\ln g_{\rm DM})$ | `deg=2` $r(\delta\ln g_{\rm DM}, \delta\ln g_{\rm bar})$ | `deg=2` $\beta_{\rm DM} \pm \mathrm{SE}$ [95% CI] | MOND $\beta_{\rm DM}^{\rm MOND}$ (med) | `deg=1` $r$ / $\beta_{\rm DM}$ *(leakage check)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| *SPARC Observed (reference)* | *115 (2,666)* | *0.0268* | *—* | *—* | *—* | *+2.44 (at $f_{\rm bar}=0.16$)* | *—* |
| `EAGLE_sph` (spherical $M(<r)$) | 16 (1,120) | 0.0088 | 0.0060 | $+0.273 \pm 0.075$ | $+0.723 \pm 0.204$ [$+0.325, +1.107$] | $+2.72$ | $+0.612$ / $+1.563$ |
| `FIRE2_Core_sph` (same 8 gal, sph) | 8 (576) | 0.0084 | 0.0028 | $+0.154 \pm 0.182$ | $+0.050 \pm 0.082$ [$-0.102, +0.197$] | $+0.90$ | $+0.615$ / $+0.317$ |
| **`FIRE2_Core_mid` (exact midplane)** | **8 (576)** | **0.0340** | **0.0141** | **$+0.028 \pm 0.026$** | **$+0.025 \pm 0.028$ [$-0.029, +0.080$]** | **$+0.81$** | $+0.079$ / $+0.048$ |
| `FIRE2_MHD_sph` (same 5 gal, sph) | 5 (360) | 0.0094 | 0.0030 | $-0.266 \pm 0.290$ | $-0.116 \pm 0.142$ [$-0.400, +0.074$] | $+1.22$ | $+0.640$ / $+0.373$ |
| **`FIRE2_MHD_mid` (exact midplane)** | **5 (360)** | **0.0382** | **0.0144** | **$+0.005 \pm 0.051$** | **$+0.005 \pm 0.059$ [$-0.055, +0.189$]** | **$+1.16$** | $+0.080$ / $+0.049$ |
| `FIRE2_CR_sph` (same 5 gal, sph) | 5 (360) | 0.0097 | 0.0027 | $+0.149 \pm 0.146$ | $+0.053 \pm 0.046$ [$-0.055, +0.107$] | $+2.55$ | $+0.553$ / $+0.315$ |
| **`FIRE2_CR_mid` (exact midplane)** | **5 (360)** | **0.0439** | **0.0135** | **$-0.092 \pm 0.129$** | **$-0.035 \pm 0.135$ [$-0.478, +0.071$]** | **$+2.64$** | $+0.002$ / $-0.003$ |
| **`FIRE2_all18_mid` (pooled all 18)** | **18 (1,296)** | **0.0381** | **0.0140** | **$-0.016 \pm 0.045$** | **$-0.001 \pm 0.033$ [$-0.079, +0.049$]** | **$+1.19$** | $+0.054$ / $+0.032$ |

Switching from spherical $GM(<r)/r$ to exact midplane gravity on the **exact same FIRE-2 galaxies** increases $\mathrm{rms}(\delta\ln g_{\rm bar})$ by **$4.0\text{–}4.5\times$** ($16\text{–}20\times$ in variance), proving that spherical shell integration erases genuine thin-disk structure (spiral arms, gas rings, bars) and leaves residual smooth curvature waves susceptible to lower-order leakage (`deg=1`: $r = +0.55\text{–}+0.64$, collapsing under `deg=2`). In exact midplane gravity, local DM back-reaction in these 18 FIRE-2 disks is **consistent with zero** across all three feedback models (`Core`: $+0.025 \pm 0.028$; `MHD+`: $+0.005 \pm 0.059$; `CR`: $-0.035 \pm 0.135$; pooled all 18: $-0.001 \pm 0.033$, 95% CI $[-0.079, +0.049]$). Because the per-suite bootstrap uncertainties reach $0.135$, the 95% upper limits reach $+0.080$ in Core and $+0.189$ in MHD+, and individual halos exhibit real scatter (including $+0.20$ on `m11e_core` under exact all-particle DM gravity where removing subsampling shot noise lowers $\mathrm{rms}(\delta\ln g_{\rm DM})$ from $0.0162$ to $0.0080$), these 18 zoom-ins do not bound $|\beta_{\rm DM}|$ below $3\%$, though all three suites lie well below MOND's required phantom-DM boost ($+0.81$ to $+2.64$).

#### Native Potential, Cold-HI Gas Kinematics, and $M=20$ SPARC-Matched Hydrodynamical Mocks

Table 4.5 summarizes all 17 hydrodynamical configurations (pooled 20-seed feature counts and 200-shift nulls; rates marked `N/A` whenever pooled $N_{\rm obs} < 5$):

| Hydrodynamical Configuration | $N_{\rm gal}$ ($M$) | All $r_w$ (med $\pm$ SD) | All $\beta_{\ln g}^{\rm OLS}$ (pool / DM pred) | DM-dom $r_w$ (pool) | DM-dom $\beta_{\ln g}^{\rm OLS}$ (DM pred) | Pooled `B->O` (null) | Pooled `O->B` (null) | Pooled $N_{\rm bar}$ / $N_{\rm obs}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `EAGLE_sph_native` | 16 (nat) | $+0.529$ | $+0.329$ (DM $0.16$) | $+0.489$ | $+0.276$ (0.12) | 0.0% (0.0%) | N/A | 48 / 0 |
| `EAGLE_sph_mock_sparc` | 16 (20) | $+0.007 \pm 0.067$ | $+0.037$ ($+0.021$) | $-0.008$ | $-0.045$ (0.16) | 0.0% (0.0%) | N/A ($N_{\rm obs}=1$) | 41 / 1 |
| `FIRE2_Core_sph_native` | 8 (nat) | $+0.810$ | $+0.378$ (DM $0.32$) | $+0.612$ | $+0.196$ (0.10) | 0.0% (0.0%) | N/A | 23 / 0 |
| **`FIRE2_Core_mid_native`** | **8 (nat)** | **$+0.510$** | **$+0.218$ (DM $0.21$)** | **$+0.235$** | **$+0.059$ (0.07)** | 0.0% (0.0%) | N/A | 69 / 0 |
| **`FIRE2_Core_kin_HI_native`** | **8 (nat)** | **$+0.087$** | $+0.407$ (DM $0.30$) | $+0.081$ | $+0.099$ (0.07) | 45.6% (41.7%) | 61.2% (55.2%) | 68 / 49 |
| **`FIRE2_Core_mid_mock`** | **8 (20)** | **$+0.191 \pm 0.061$** | $+0.378$ ($+0.377$) | $+0.096$ | $+0.320$ (0.09) | 2.7% (0.6%) | 100.0% (25.4%) | 262 / 7 |
| **`FIRE2_Core_kin_HI_mock`** | **8 (20)** | **$+0.157 \pm 0.053$** | $+0.476$ ($+0.506$) | $-0.089$ | $-0.275$ (0.07) | 36.7% (12.1%) | **54.3%** (18.7%) | 237 / 162 |
| `FIRE2_MHD_sph_native` | 5 (nat) | $+0.632$ | $+0.251$ (DM $0.31$) | $+0.375$ | $+0.082$ (0.19) | 0.0% (0.0%) | N/A | 15 / 0 |
| `FIRE2_MHD_mid_native` | 5 (nat) | $+0.608$ | **$+0.236$ (DM $0.22$)** | $+0.492$ | **$+0.125$ (0.12)** | 0.0% (0.0%) | N/A | 40 / 0 |
| `FIRE2_MHD_kin_HI_native` | 5 (nat) | $+0.037$ | $+0.252$ (DM $0.46$) | $-0.145$ | $-0.237$ (0.13) | 59.0% (56.3%) | 57.5% (57.2%) | 39 / 40 |
| `FIRE2_MHD_mid_mock` | 5 (20) | $+0.071 \pm 0.173$ | $+0.143$ ($+0.205$) | $+0.020$ | **$+0.039$ (0.15)** | 0.0% (0.0%) | N/A ($N_{\rm obs}=0$) | 170 / 0 |
| `FIRE2_MHD_kin_HI_mock` | 5 (20) | $+0.152 \pm 0.068$ | $+0.609$ ($+0.619$) | $-0.093$ | $-0.206$ (0.13) | 12.7% (8.2%) | **43.1%** (27.2%) | 181 / 51 |
| `FIRE2_CR_sph_native` | 5 (nat) | $+0.766$ | $+0.322$ (DM $0.27$) | $+0.524$ | $+0.202$ (0.14) | 0.0% (0.0%) | N/A | 18 / 0 |
| `FIRE2_CR_mid_native` | 5 (nat) | $+0.600$ | **$+0.205$ (DM $0.23$)** | $+0.267$ | **$+0.068$ (0.13)** | 0.0% (0.0%) | N/A | 37 / 0 |
| `FIRE2_CR_kin_HI_native` | 5 (nat) | $+0.055$ | $+0.167$ (DM $0.32$) | — *(n<3g)* | — | 30.6% (23.8%) | 52.6% (48.9%) | 36 / 19 |
| `FIRE2_CR_mid_mock` | 5 (20) | $+0.123 \pm 0.125$ | $+0.163$ ($+0.103$) | $+0.047$ | **$+0.051$ (0.11)** | 0.0% (0.0%) | N/A ($N_{\rm obs}=0$) | 194 / 0 |
| `FIRE2_CR_kin_HI_mock` | 5 (20) | $+0.029 \pm 0.128$ | $+0.047$ ($-0.003$) | $-0.015$ | **$-0.010$ (0.11)** | 2.5% (2.5%) | **33.3%** (33.1%) | 200 / 15 |

Notice three clean trends: (1) Native midplane FIRE-2 profiles track $\beta_{\ln g} \approx f_{\rm bar}$ accurately in all three feedback models (`Core`, `MHD+`, `CR`) and generate almost zero discrete RC features above $2\sigma$ in smooth potentials alone ($0\text{–}7$ across $20$ seeds); (2) real cold-HI gas kinematics (`kin_HI`) supply abundant non-circular RC features ($15\text{–}162$ across 20 seeds) while lowering $r$ from $+0.51\text{–}+0.61$ to $+0.03\text{–}+0.16$ and bringing `O->B` down to $33\text{–}54\%$; and (3) `EAGLE_sph_mock_sparc` loses virtually all signal ($r = +0.007 \pm 0.067$, $N_{\rm obs} = 1/320$ mocks) because spherical averaging erased its disk structure.

### 4.5 Global BTFR Population Constraint (Official Lelli et al. 2019 Benchmark)

Table 4.6 evaluates the global BTFR ($\log_{10} M_{\rm bar} = s \log_{10} V_{\rm flat} + c$) via orthogonal maximum likelihood (Lelli et al. 2019, `1901.05966`):

| Population | $N_{\rm gal}$ | Slope $s$ | Intercept $c$ | $\sigma_\perp$ [dex (%)] | $\sigma_{\rm vert}$ [dex] | $\langle\Delta\log_{10} M_b\rangle$ vs. L19 | $\langle\Delta\log_{10} V_f\rangle$ vs. L19 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **SPARC Lelli+19 (`Vf > 0`)** | **123** | **3.846** *(L19: $3.85\pm 0.09$)* | **1.994** | **0.0254 (6.03%)** *(L19: 6%)* | 0.1011 | $0.000$ | $0.000$ |
| SPARC L19 $\cap$ Renzo sample | 103 | 3.845 | 1.996 | 0.0285 (6.78%) | 0.1132 | $0.000$ | $0.000$ |
| `EAGLE RecalL0025N0752` | 16 | 3.617 | 2.521 | 0.0330 (7.89%) | 0.1237 | $+0.075 \pm 0.133$ | $-0.020$ |
| `FIRE2_Core` | 8 | 3.506 | 2.767 | 0.0372 (8.95%) | 0.1358 | $+0.072 \pm 0.165$ | $-0.019$ |
| `FIRE2_MHD` | 5 | 3.393 | 3.048 | 0.0317 (7.56%) | 0.1120 | $+0.148 \pm 0.156$ | $-0.038$ |
| `FIRE2_CR` | 5 | 4.005 | 1.654 | 0.0310 (7.41%) | 0.1281 | $-0.029 \pm 0.126$ | $+0.007$ |

All four hydrodynamical populations lie on the Lelli et al. (2019) SPARC BTFR within $|\Delta\log_{10} V_{\rm flat}| \le 0.038\,$dex ($\le 9\%$) with orthogonal scatters $7.4\text{–}9.0\%$ (complementing Santos-Santos et al. 2016, `1510.02474`, and Sales et al. 2017, `1602.02155`).

---

## 5. Convergence & Sensitivity Tables (+1 Step Beyond Relied-On Choices)

All fiducial rows (`gpr_lnr_075_fiducial`, `photo_err_0.015`, `Nmin_10`, `snr_2.0`, `mc_120`, `mock_seeds_M20`, `trim_edges_1`) reuse the exact main production objects so Tables 4.1, 4.2c, 4.3, 5.1, and 5.2 match **digit-for-digit**.

### 5.1 Smoother Kernel, Length-Scale, Linear-$V$ Observable, and Edge Trimming (`feat_smoother = smoother`, at $\sigma_{\rm local,bar} = 0.015$)

| Variant (Fiducial in **bold**) | All $r_w$ | All $\beta^{\rm OLS}$ | All $\beta^{\rm EIV}$ ($\alpha$) | DM-dom $r_w$ | DM-dom $\beta^{\rm OLS}$ / $\beta^{\rm EIV}$ (DM / MOND) | `B->O` / `O->B` (null) | $N_{\rm bar}$ / $N_{\rm obs}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gpr_lnr` ($\ell = 0.55, \mathrm{deg}=2$) | $+0.126 \pm 0.036$ | $+0.159$ | $+0.290$ (0.45) | $+0.089$ | $+0.077$ / $+0.101$ (0.16 / 0.55) | 0.0% / 0.0% (0.3% / 3.2%) | 123 / 12 |
| **`gpr_lnr` ($\ell = 0.75, \mathrm{deg}=2$, fid.)** | **$+0.190 \pm 0.044$** | **$+0.231$** | **$+0.319$ (0.28)** | **$+0.085$** | **$+0.071$ / $+0.085$ (0.16 / 0.55)** | **3.4% / 24.0%** (2.1% / 15.6%) | **176 / 25** |
| `gpr_lnr` ($\ell = 1.00, \mathrm{deg}=2$) | $+0.216 \pm 0.045$ | $+0.241$ | $+0.295$ (0.18) | $+0.127$ | $+0.101$ / $+0.115$ (0.17 / 0.55) | 5.9% / 45.5% (4.2% / 32.4%) | 255 / 33 |
| `gpr_lnr` ($\ell = 1.30, \mathrm{deg}=2$, +1 step) | $+0.244 \pm 0.046$ | $+0.248$ | $+0.284$ (0.12) | $+0.206$ | $+0.159$ / $+0.176$ (0.17 / 0.56) | 7.0% / 55.0% (5.7% / 45.5%) | 314 / 40 |
| `gpr_lnr_deg1` ($\ell = 0.55, \mathrm{deg}=1$) | $+0.157 \pm 0.034$ | $+0.190$ | $+0.323$ (0.41) | $+0.127$ | $+0.107$ / $+0.136$ (0.16 / 0.55) | 0.0% / 0.0% (0.4% / 5.1%) | 162 / 11 |
| `poly_lnr_deg3` (non-GP control) | $+0.294 \pm 0.053$ | $+0.282$ | $+0.305$ (0.07) | $+0.300$ | $+0.230$ / $+0.247$ (0.17 / 0.55) | 11.3% / 63.6% (9.9% / 57.7%) | 319 / 55 |
| `gpr_linr` ($\ell = 0.45$, Ko+25 linear-$R$) | $+0.768 \pm 0.056$ | $+0.822$ | $+0.848$ (0.03) | $+0.586$ | $+0.537$ / $+0.577$ *(inner-rise leak)* | 23.5% / 90.3% (18.9% / 70.7%) | 362 / 93 |
| `linear_V` (`gpr_lnr` $\ell=0.75$, $H[V]$) | $+0.173 \pm 0.050$ | $+0.363$ | — | $+0.048$ | **$+0.114$** (DM **0.415** / MOND **1.366**) | 3.4% / 24.0% (2.0% / 15.0%) | 179 / 25 |
| `trim_edges = 0` ($2{,}896$ pts) | $+0.192$ | $+0.223$ | — | — | $+0.077$ | — | — |
| **`trim_edges = 1` (fiducial, $2{,}666$ pts)** | **$+0.190$** | **$+0.231$** | — | — | **$+0.071$** | — | — |
| `trim_edges = 2` (+1 step, $2{,}436$ pts) | $+0.196$ | $+0.241$ | — | — | $+0.085$ | — | — |

Across the $2.4\times$ span in quadratic-kriging smoothing length ($\ell = 0.55, 0.75, 1.00, 1.30$) at $\sigma_{\rm local,bar} = 0.015$, SPARC's all-radii EIV slope stays within **$0.284\text{–}0.319$** and DM-dominated EIV spans **$0.085\text{–}0.176$** (matching Smooth-DM $0.16\text{–}0.17$). Including the non-GP cubic-polynomial detrending control (`poly_lnr_deg3`, which gives DM-dominated $\beta^{\rm EIV} = 0.247$ and all-radii $0.305$, because a single global degree-3 polynomial over $\sim 2$ decades in $R$ leaves broader correlated curvature modes in the residuals), the full log-radius smoother range in Table 5.1 is **$0.085\text{–}0.247$** (all still well below MOND's $0.55\text{–}0.56$ at $\sigma_{\rm local,bar} = 0.015$). Endpoint trimming (`trim_edges = 0, 1, 2`) shows negligible sensitivity ($r = 0.192, 0.190, 0.196$).

### 5.2 Photometric Noise Calibration, Sample Cuts, SNR Thresholds, and MC / Mock-Seed Convergence

| Sensitivity Sweep | Parameter Value | SPARC All $r_w$ / $\beta_{\rm OLS}$ ($\alpha_{\rm all}$) | SPARC DM-dom $\beta_{\rm OLS}$ / $\beta_{\rm EIV}$ ($\alpha_{\rm DM}$) | Variance-Matched Benchmark / Diagnostics |
| :--- | :--- | :---: | :---: | :--- |
| **Local $\sigma_{\rm local,bar}$** *(see Table 4.2c for full $[0, 0.040]$ sweep)* | `0.000` (zero phot. noise) | $+0.190$ / $+0.231$ (0.01) | $+0.071$ / $+0.072$ (0.02) | Mock $\mathrm{rms}_x=0.0267$; DM $+0.173$ vs. MOND $+0.585$; SPARC `O->B` 88.0% vs. MOND 99.2% |
| | `0.010` | $+0.190$ / $+0.231$ (0.13) | $+0.071$ / $+0.078$ (0.09) | Mock $\mathrm{rms}_x=0.0268$; DM $+0.165$ vs. MOND $+0.533$; SPARC `O->B` 32.0% vs. MOND 81.2% |
| | **`0.015` (fiducial)** | **$+0.190$ / $+0.231$ (0.28)** | **$+0.071$ / $+0.085$ (0.17)** | Mock $\mathrm{rms}_x=0.0268$; DM **$+0.126$** vs. MOND **$+0.479$**; SPARC `O->B` 24.0% vs. MOND 68.8% |
| | `0.020` | $+0.190$ / $+0.231$ (0.49) | $+0.071$ / $+0.100$ (0.29) | Mock $\mathrm{rms}_x=0.0271$; DM $+0.115$ vs. MOND $+0.439$; SPARC `O->B` 16.0% vs. MOND 54.8% |
| | `0.030` *(> all-radius $\sigma_{\max}=0.0296$, within DM $\sigma_{\max}=0.0390$)* | $+0.190$ / $+0.231$ (1.09 > 1) | $+0.071$ / $+0.194$ (0.63) | Exceeds all-radius/HSB variance, still admissible in DM-dom ($\alpha_{\rm DM}=0.63$); see Table 4.2c up to `0.040` |
| **Sample $N_{\rm min}$ & $Q$** | `Nmin = 8` ($131$g, $2{,}769$p) | $+0.187$ / $+0.226$ | $+0.068$ | `B->O` 3.8% / `O->B` 28.0% |
| | **`Nmin = 10` (fiducial, $115$g)** | **$+0.190$ / $+0.231$** | **$+0.071$** | **`B->O` 3.4% / `O->B` 24.0%** |
| | `Nmin = 15` ($81$g, $2{,}340$p) | $+0.190$ / $+0.244$ | $+0.025$ | `B->O` 5.0% / `O->B` 28.0% |
| | `Nmin = 20` (+1 step, $58$g) | $+0.179$ / $+0.240$ | $-0.012$ | `B->O` 6.0% / `O->B` 31.8% |
| | `Q = 1` gold only ($83$g, $1{,}811$p) | $+0.187$ / $+0.197$ | $+0.051$ | `B->O` 3.2% / `O->B` 25.0% |
| **Feature SNR** | `1.5` | — | — | `B->O` 4.5% vs. null 4.0% ($p=0.38$); `O->B` 28.6% vs. null 25.2% ($p=0.28$; $N_{\rm obs}=42$) |
| | **`2.0` (fiducial)** | — | — | **`B->O` 3.4% vs. 2.1% ($p=0.11$); `O->B` 24.0% vs. 15.6% ($p=0.10$; $N_{\rm obs}=25$)** |
| | `2.5` | — | — | `B->O` 2.3% vs. 0.5% ($p=0.06$); `O->B` 21.4% vs. 5.2% ($p=0.06$; $N_{\rm obs}=14$) |
| | `3.0` (+1 step) | — | — | `B->O` 1.1% vs. 0.1% ($p=0.08$); `O->B` 12.5% vs. 1.0% ($p=0.08$; $N_{\rm obs}=8$) |
| **MC Draws $N_{\rm MC}$** | `60` / **`120`** / `240` (+1 step) | — | — | $\mathrm{med}(\sigma_{\delta\ln g_{\rm bar}}) = 0.01367 / 0.01368 / 0.01364$; $N_{\rm bar} = 176 / 176 / 177$ |
| **Mock Seeds $M$** | `10` / **`20`** / `40` (+1 step) | — | — | DM DM-$\beta = 0.126 / 0.126 / 0.121$; MOND DM-$\beta = 0.483 / 0.479 / 0.461$ |

---

## 6. Limitations, Open Questions & Weakest Step

1. **Unconstrained Local Baryonic Noise in DM-Dominated and LSB Regions:** SPARC does not provide radial pointwise error bars on $V_{\rm disk}(R)$ or $V_{\rm gas}(R)$, and the all-radius variance bound ($\sigma_{\rm local,bar} < 0.0296$) does not limit the higher-variance, gas-rich DM-dominated ($\sigma_{\max} = 0.0390$) or LSB ($\sigma_{\max} = 0.0494$) subsets. Radially correlated local baryonic uncertainties (HI column-density/beam/warp systematics and radial $\Upsilon_\star(R)$ variations across spiral arms or star-forming rings) cannot be separated from genuine baryonic structure in 1D SPARC tables alone. As shown in Table 4.2c, if effective local baryonic noise in DM-dominated regions reaches $\sim 0.025\text{–}0.035$, total-error tension against strict-locality MOND drops below $2\sigma$ and vanishes near $0.035$. Independent radial error models for deep NIR photometry and HI surface-density profiles are therefore required to turn this conditional test into an unconditional one.
2. **Sample Size & 1D Azimuthal Averaging of Hydrodynamical Disks (Weakest Step):** Our cosmological hydrodynamical comparison uses 18 FIRE-2 zoom-in disks (8 Core, 5 MHD+, 5 CR) and 16 spherical EAGLE disks (the latter shown to suffer $4.0\text{–}4.5\times$ spherical-potential smoothing), with per-suite DM back-reaction uncertainties reaching $0.135$ in CR, and analyzes 1D azimuthal midplane gravity and cold-HI azimuthal velocities rather than full 3D mock interferometric HI data cubes processed through tilted-ring kinematical fitters (e.g., `3D-Barolo`) alongside mock Spitzer $3.6\,\mu\mathrm{m}$ surface-brightness deprojection. A larger ($\ge 100$-galaxy) high-resolution hydrodynamical disk sample with full 3D mock HI cubes and NIR imaging is needed to match SPARC's statistical precision.
3. **Individual High-Resolution Dwarfs Outside SPARC:** NGC 1560 (highlighted by Sancisi 2004 and Ko et al. 2025) is not in SPARC. Deep interferometric HI + NIR surveys of gas-rich, low-inclination-uncertainty DM-dominated disks with sub-kpc resolution and explicit radial baryonic error budgets remain the sharpest observational testbed for subtle local baryon–DM coupling at the few-percent level.

---

## 7. References (All Directly Opened and Verified)

1. Sancisi, R. (2004), *The visible matter - dark matter coupling*, IAU Symp. 220, 233 (`arXiv:astro-ph/0311348`).
2. Ko, E., Yasin, T., Desmond, H., Stiskalek, R., & Jarvis, M. J. (2025), *Renzo's rule revisited: A statistical study of galaxies' baryon - dark matter coupling*, MNRAS 544, 4288–4305 (`arXiv:2508.03569`).
3. Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), *SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves*, AJ 152, 157 (`arXiv:1606.09251`; official tables `SPARC_Lelli2016c.mrt`, `MassModels_Lelli2016c.mrt`).
4. Lelli, F., McGaugh, S. S., Schombert, J. M., Desmond, H., & Katz, H. (2019), *The baryonic Tully-Fisher relation for different velocity definitions and implications for galaxy angular momentum*, MNRAS 484, 3267 (`arXiv:1901.05966`; official table `BTFR_Lelli2019.mrt`).
5. McGaugh, S. S., Lelli, F., & Schombert, J. M. (2016), *Radial Acceleration Relation in Rotationally Supported Galaxies*, Phys. Rev. Lett. 117, 201101 (`arXiv:1609.05917`).
6. Desmond, H. (2023), *The underlying radial acceleration relation*, MNRAS 526, 3342 (`arXiv:2303.11314`).
7. da Silva, M. (2026), *One acceleration scale under correlated rotation-curve noise: hierarchical inference from SPARC*, `arXiv:2612.25635`.
8. Santos-Santos, I. M., Brook, C. B., Stinson, G., Di Cintio, A., Wadsley, J., & Domínguez-Tenreiro, R. (2016), *The distribution of mass components in simulated disc galaxies*, MNRAS 455, 476 (`arXiv:1510.02474`).
9. Sales, L. V., Navarro, J. F., Oman, K., Fattahi, A., Ferrero, I., Abadi, M. G., Bower, R., et al. (2017), *The low-mass end of the baryonic Tully-Fisher relation*, MNRAS 464, 2419 (`arXiv:1602.02155`).
10. Misiaszek, M., & Rossi, N. (2024), *Direct detection of dark matter: a critical review*, Symmetry 16(2), 201 (`arXiv:2310.20472`).
11. Schaye, J., Crain, R. A., Bower, R. G., et al. (2015), *The EAGLE project: simulating the evolution and assembly of galaxies and their environments*, MNRAS 446, 521 (`arXiv:1407.7040`).
12. McAlpine, S., Helly, J. C., Schaller, M., et al. (2016), *The EAGLE simulations of galaxy formation: public release of halo and galaxy catalogues*, Astron. Comput. 15, 72 (`arXiv:1510.01320`).
13. The EAGLE Team (2017), *The EAGLE simulations of galaxy formation: Public release of particle data*, `arXiv:1706.09899`.
14. Hopkins, P. F., Wetzel, A., Kereš, D., et al. (2018), *FIRE-2 simulations: physics versus numerics in galaxy formation*, MNRAS 480, 800 (`arXiv:1702.06148`).
15. Wetzel, A., Hayward, C. C., Sanderson, R. E., et al. (2023), *Public Data Release of the FIRE-2 Cosmological Zoom-in Simulations of Galaxy Formation*, ApJS 265, 44 (`arXiv:2202.06969`).
16. Wetzel, A., et al. (2025), *Second public data release of the FIRE-2 cosmological zoom-in simulations of galaxy formation*, `arXiv:2508.06608`.

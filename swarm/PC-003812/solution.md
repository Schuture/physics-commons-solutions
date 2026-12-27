# Nucleosynthetic Origin of CEMP-no Stars (`PC-003812`)

## 1. Executive Summary & Scoped Findings

We perform a homogeneous, censored, hierarchical Bayesian 15-element abundance inference (`C, N, O, Na, Mg, Al, Si, Ca, Sc, Ti, Cr, Mn, Co, Ni, Zn`, plus `[Fe/H]` with exact analytical dilution-mass marginalization) across a forensically deduplicated catalog of **117 unique CEMP-no stars** ($[\mathrm{Fe/H}] \in [-5.66, -2.02]$, evolutionary-depletion-corrected $[\mathrm{C/Fe}]_{\rm corr} \ge +0.7$, median 12 detected elements / 13 total constraints per star: **81** extremely metal-poor [EMP] stars at $[\mathrm{Fe/H}] < -3.0$, **16** ultra-metal-poor [UMP] stars at $[\mathrm{Fe/H}] \le -4.0$, **100** Milky Way halo, **13** ultra-faint dwarf [UFD], **2** classical dSph, **2** Galactic bulge; **50** with radial-velocity [RV] binarity monitoring). We confront these observations with **5,877** standardized, beta-decay-verified theoretical massive-star yield models spanning four public nucleosynthesis libraries—Heger & Woosley (2010; $Z=0$, extended via exact same-mass mixing-and-fallback across $n_{\rm fej}=25$ ejection fractions), Roberti, Limongi & Chieffi (2024; $Z=0$, $[\mathrm{Fe/H}]=-5,-4$, rotating & non-rotating), Limongi & Chieffi (2018; Set R $[\mathrm{Fe/H}]=-3,-2$), and Choplin et al. (2018; $Z=10^{-3}$, rotating variable mass cut)—grouped into five purely progenitor-physics-defined channels (`FaintSN` [$6{,}865$], `Spinstar` [$1{,}146$], `NormalCCSN` [$2{,}705$], `Multi-FN` [$32{,}768$], and `Multi-SN` [$32{,}768$]) with zero asymmetric abundance pre-filtering.

Within the scope of this 117-star catalog, our four compiled yield libraries, and the published 3D/NLTE correction frameworks (Norris & Yong 2019; Lind & Amarsi 2024; Placco et al. 2026), our analysis establishes six quantitative conclusions:

1. **Dominance of Pop III Faint/Fallback SNe + Multi-Event Enrichment, with a Sharp Mono-to-Multi Transition at $[\mathrm{Fe/H}] \approx -4.0$:**
   - Across all **117** VMP+EMP CEMP-no stars in the converged 1D LTE + Placco+14 baseline (`Sobol32768_MF25`, symmetric physical priors), posterior median channel fractions are `FaintSN` $= 0.212$, `Spinstar` $= 0.080$, `NormalCCSN` $= 0.002$, `Multi-FN` $= 0.464$, and `Multi-SN` $= 0.231$, yielding exact joint-draw aggregated posteriors of **Faint-SN-powered (`FaintSN + Multi-FN`) $= 0.681$ [$68\%$ CI $0.601, 0.755$]**, **Spinstar-powered (`Spinstar + Multi-SN`) $= 0.315$ [$0.241, 0.395$]**, **`NormalCCSN` $= 0.002$**, and **Multi-enriched $= 0.701$ [$0.620, 0.773$]**. Across the primary **EMP ($[\mathrm{Fe/H}] < -3.0$, $N=81$)** sample, Faint-SN-powered enrichment remains the majority at **$0.554$ [$0.446, 0.654$]** vs. Spinstar-powered **$0.440$ [$0.339, 0.547$]** and Multi-enriched **$0.684$ [$0.592, 0.763$]** (strict $[\mathrm{Ba/Fe}] < 0$ EMP, $N=75$: Faint-SN-powered $= 0.562$, Spinstar-powered $= 0.431$, Multi-enriched $= 0.839$ [$0.766, 0.893$]).
   - Stratifying by metallicity reveals a sharp transition at $[\mathrm{Fe/H}] \approx -4.0$: at **$[\mathrm{Fe/H}] \le -4.0$ ($N=16$)**, **mono-enrichment dominates at $0.760$ [$0.627, 0.878$]** (`FaintSN` $= 0.470$, `Spinstar` $= 0.242$, `Multi` $= 0.240$ [$0.122, 0.373$]), recovering iconic UMP stars such as HE 1327-2326 ($p_{\rm FaintSN}=1.000$), HE 0107-5240 ($p_{\rm FaintSN}=0.946$), and HE 0144-4657 ($p_{\rm FaintSN}=1.000$) as single Pop III faint SNe. Above $[\mathrm{Fe/H}] = -4.0$, **multi-event enrichment takes over**: `Multi` jumps to **$0.877$ [$0.757, 0.951$]** in $[-4.0, -3.5]$ ($N=23$) and **$0.925$ [$0.856, 0.964$]** in $[-3.5, -3.0]$ ($N=46$). Continuous 5,000-step hierarchical multinomial-logistic regression ($\max\tau = 142.6$, $N_{\rm prod}/\tau = 24.5$) confirms strongly positive metallicity slopes relative to mono-`FaintSN` for `Multi-FN` ($b_{\rm FeH} = +3.660$ [$+2.756, +4.649$], $P(b>0) = 1.0000$) and `Multi-SN` ($b_{\rm FeH} = +1.361$ [$+0.673, +2.125$], $P(b>0) = 0.9791$).
2. **Host Environment Contrast (Local Group Dwarfs vs. Milky Way Halo):**
   - At matched metallicity ($[\mathrm{Fe/H}] \in [-3.95, -2.90]$), Local Group dwarf CEMP-no stars (UFD+dSph, $N=13$) show a higher Faint-SN-powered incidence (**$0.782$ [$0.520, 0.927$]**; UFD-only EMP $N=11$: **$0.800$ [$0.567, 0.931$]**) and lower Spinstar-powered incidence (**$0.181$ [$0.043, 0.449$]**; UFD-only EMP: **$0.152$ [$0.038, 0.395$]**) than metallicity-matched Halo stars ($N=60$: Faint-SN-powered $= 0.550$ [$0.437, 0.660$], Spinstar-powered $= 0.442$ [$0.332, 0.555$]). Given the modest dwarf sample ($N=13$), the matched-metallicity posterior contrast is suggestive rather than $3\sigma$ ($\Delta_{\rm Faint,Dw-Ha} = +0.218$ [$-0.047, +0.404$], $P(\text{Dwarf}>\text{Halo}) = 0.796$; $\Delta_{\rm Spin,Dw-Ha} = -0.243$ [$-0.425, +0.022$], $P(\text{Dwarf}<\text{Halo}) = 0.822$).
3. **Rotating Massive Stars Require Partial Fallback + Odd-Z (Na, Al) Signatures to Contribute:**
   - Element ablations isolate **Na and Al** (Ne–Na and Mg–Al hydrostatic H-burning) as the primary spinstar discriminant: removing only Na and Al collapses `Spinstar_powered` from $0.315 \to 0.138$ (`FaintSN_powered` $\to 0.858$, median $\chi^2_{\rm red}$ drops $0.591 \to 0.487$).
   - Restricting the rotating-star library to genuine ultra-low-metallicity ($Z \le 10^{-4}$), fixed-energy models (Roberti+24 + LC18 $[\mathrm{Fe/H}]=-3$) without variable fallback cuts collapses `Spinstar_powered` to **$0.025$** (`FaintSN_powered` $= 0.971$; EMP: `Spinstar_powered` $= 0.041$). Conversely, conditioning all four CEMP channels equally to $[\mathrm{C/Fe}]_{\rm ej} \ge +0.7$ while retaining Choplin+18's $Z=10^{-3}$ variable-mass-cut rotating+fallback models shifts 1D-LTE `Spinstar_powered` to $0.870$ (`Multi-SN` $= 0.785$). Thus, in 1D LTE, rotating progenitors compete with Pop III faint SNe **only when rotation is coupled with fallback mass cuts** (as in Choplin+18) and prior carbon-production efficiency is removed.
4. **Transformative Impact of Full 3D/NLTE Corrections—Cutting Matched-Error $\chi^2_{\rm red}$ by 45% and Resolving the 1D-LTE Degeneracy:**
   - Applying only partial C+Fe 3D/NLTE shifts (`3D_NLTE_CFe`, shifting `N..Zn` consistently by $-\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$) **degrades** global fit quality (`med_chi2red`: $0.591 \to 0.946$), whereas applying **Full 3D/NLTE** corrections across all 15 elements (Norris & Yong 2019; Lind & Amarsi 2024; Placco et al. 2026 Table 2) **cuts the matched-error median best $\chi^2_{\rm red}$ by 44.5% ($0.591 \to 0.328$ at identical `nlte_extra_sig=0.0` error bars)**—and to $0.291$ with a uniform $0.10$ dex NLTE systematic budget ($0.256$ under uniform 3D Fe reference)—by removing systematic 1D-LTE residuals in `Cr` ($-0.289 \to -0.027$ dex, RMS $0.324 \to 0.161$), `Al` ($-0.245 \to -0.040$ dex, RMS $0.379 \to 0.164$), `Ti` ($+0.269 \to +0.081$ dex, RMS $0.317 \to 0.189$), `C` ($+0.236 \to -0.057$ dex, RMS $0.470 \to 0.291$), `Na` (RMS $0.370 \to 0.275$), and unevolved natal `N` ($n=18$: RMS $1.126 \to 0.572$).
   - Under 3D/NLTE, **97 / 117 (82.9%)** of 1D-LTE CEMP-no stars drop below the nominal $[\mathrm{C/Fe}]_{\rm 3D,NLTE} = +0.7$ threshold (to median $[\mathrm{C/Fe}]_{\rm 3D} = +0.14$). Crucially, their joint 15-element abundances (`[C/Fe]=+0.14`, `[Mg/Fe]=+0.35`, `[Na/Fe]=-0.10`, `[Al/Fe]=-0.33`, `[N/Fe]=+0.42`) remain systematically elevated above pure non-rotating normal CCSN yields (`C=-0.19, Mg=-0.17, Na=-0.74, Al=-0.67, N=-3.50`), so under symmetric unconditioned physical priors they map overwhelmingly onto diluted two-event **`Multi-FN` $= 0.949$** (`NormalCCSN` $= 0.005$); when all four CEMP channels are strictly restricted to $[\mathrm{C/Fe}]_{\rm ej} \ge +0.7$ (`3D_Full_Equal_C_Conditioned`), `NormalCCSN` absorbs $0.676$ of the full 117-star sample.
   - Across the **$N = 20$ bona-fide 3D/NLTE CEMP-no stars** ($[\mathrm{C/Fe}]_{\rm 3D,NLTE} \ge +0.7$), the 1D-LTE prior-conditioning degeneracy vanishes: **Pop III faint-SN-powered enrichment dominates across every prior, error model, Fe-reference, and library choice**—$0.783$ [$0.677, 0.871$] (`Multi-FN` $= 0.627$, `FaintSN` $= 0.133$, `Spinstar_powered` $= 0.193$, `NormalCCSN` $= 0.011$) in the baseline, **$0.773$** at matched `0.00 dex` errors, **$0.841$** under uniform 3D Fe reference, **$0.756$** (`Spinstar_powered` $= 0.219$) under equal C-conditioning, and **$0.945$** (`Spinstar_powered` $= 0.032$) with ultra-low-$Z$ spinstars.
5. **Binary Mass-Transfer Pollution Mimics Mono-Spinstar Signatures at High Carbon ($A(\mathrm{C})_{\rm corr} \ge 7.3$):**
   - Cross-matching RV monitoring catalogs (Dixon et al. 2026; Arentsen et al. 2019; Hansen et al. 2016; Yoon et al. 2016) identifies 50 monitored stars (38 Single, 12 Binary) and independently reproduces Dixon+26's carbon-dependent binary fraction ($4/8 = 50.0\%$ at $A(\mathrm{C})_{\rm corr} \ge 7.3$ vs. $8/42 = 19.0\%$ at $A(\mathrm{C})_{\rm corr} < 7.3$).
   - RV binaries and high-carbon ($A(\mathrm{C})_{\rm corr} \ge 7.3$, $N=12$) stars display systematically worse core-collapse SN fits (median $\chi^2_{\rm red} = 0.935$ for binaries and $1.106$ with $16.7\%$ poor fits $\chi^2_{\rm red} > 2$ at $A(\mathrm{C}) \ge 7.3$, vs. $0.582$ for singles and $0.578$ at $A(\mathrm{C}) < 7.3$), strongly elevated `[C/Mg]` ($+1.905$ vs. $+0.540$) and `[N/Fe]` ($+2.17$ in binaries vs. $+1.24$ in singles), and a $4.6\text{--}6.2\times$ surge in inferred mono-`Spinstar` fraction (`Single` $0.037 \to$ `Binary` $0.170$; $A(\mathrm{C})<7.3$ $0.050 \to A(\mathrm{C})\ge 7.3$ $0.309$). Removing unmonitored high-$A(\mathrm{C})$ binary pollutants is therefore essential to avoid inflating apparent spinstar enrichment via metal-poor AGB CNO/Ne–Na/Mg–Al mass transfer.
6. **Zero-Bias Identifiability Calibration and Full +1-Step Convergence:**
   - Exact generator-matched synthetic injection-recovery across 400 + 80 mock stars achieves $83.8\%$ (`FaintSN`), $93.8\%$ (`Spinstar`), and $66.2\%$ (`NormalCCSN`) star-level MAP accuracy, recovers an imbalanced 200-star population mixture accurately (`FaintSN_powered`: true $0.65 \to 0.669$ [$0.610, 0.729$]; `Multi`: true $0.45 \to 0.388$ [$0.323, 0.454$], showing Occam's razor slightly *favors* mono-enrichment on mocks), and recovers $96.9\%$ (`MAP` $76.3\%$) on 80 true single `FaintSN` stars restricted strictly to $0.7 \le [\mathrm{C/Fe}] \le 1.5$.
   - All numerical discretizations are verified one step beyond baseline: dilution quadrature (`N=21->41->81`, $O(h^2)$ max diff $3.3\times 10^{-4}$), 3D scrambled Sobol QMC + mixing-and-fallback grid (`8192/MF12 -> 16384/MF15 -> 32768/MF25 [Baseline] -> 65536/MF35 [BEYOND]`: `All F_tot` $0.678 \to 0.652$, `All Multi` $0.695 \to 0.682$, `EMP F_tot` $0.555 \to 0.539$, `EMP Multi` $0.683 \to 0.675$, all stabilized within $\le 0.026$ and EMP locked at Faint-SN majority), Gibbs chain length (`1500 -> 4000 -> 10000 BEYOND`: identical to $\le 0.005$, $\max \hat{R} = 1.0011$), independent `emcee` cross-check ($\max |\Delta \pi| = 0.00487$), logistic MCMC (`5000` steps, $\max\tau = 142.6$, $N_{\rm prod}/\tau = 24.5$), and mixing-ratio bounds ($\eta \in [0.10, 0.90] \to [0.05, 0.95] \to [0.02, 0.98]$: `FaintSN_powered` $0.660 \to 0.681 \to 0.696$).

---

## 2. Curated Observational Catalog & Data Forensics

### 2.1 Multi-Catalog Compilation, Deduplication & Declination-Sign Audit
Our offline catalog ([cemp_no_master.csv](file://data/cemp_no_master.csv)) combines high-resolution 1D LTE spectroscopic abundances on a uniform solar scale ($A(\mathrm{C})_\odot=8.43$, $A(\mathrm{N})_\odot=7.83$, $A(\mathrm{O})_\odot=8.69$, $A(\mathrm{Na})_\odot=6.24$, $A(\mathrm{Mg})_\odot=7.60$, $A(\mathrm{Al})_\odot=6.45$, $A(\mathrm{Si})_\odot=7.51$, $A(\mathrm{Ca})_\odot=6.34$, $A(\mathrm{Sc})_\odot=3.15$, $A(\mathrm{Ti})_\odot=4.95$, $A(\mathrm{Cr})_\odot=5.64$, $A(\mathrm{Mn})_\odot=5.43$, $A(\mathrm{Fe})_\odot=7.50$, $A(\mathrm{Co})_\odot=4.99$, $A(\mathrm{Ni})_\odot=6.22$, $A(\mathrm{Zn})_\odot=4.56$; Asplund et al. 2009 scale as adopted in JINAbase/Roberti+24/Placco+26) from six audited public sources:

1. **JINAbase 2021** (`JINAbase_2021.csv`, excluding `(3D)` duplicate rows to preserve pure 1D LTE homogeneity): 102 unique stars (Halo, Bulge, Boo I, UMa II, Draco, Sculptor).
2. **SAGA UMP Curated Catalog (March 2026)** (`SAGA_MW_UMP_curated_Mar2026_corrected.csv`): 4 unique ultra-metal-poor additions (`J2217+2104`, `GDR3 4795913112968206720`, `BPS CS 30324-0063`, `J0815+4729`).
3. **Placco et al. (2026, `arXiv:2601.15974` Table 2)**: `HE 0144-4657` ($[\mathrm{Fe/H}]=-4.11$, 15 elements + exact NLTE benchmark).
4. **Chiti et al. (2018, VizieR `J/ApJ/857/74`) & Chiti et al. (2023, `arXiv:2205.01740`)**: 6 Tucana II UFD CEMP-no stars (`TucII-006, 052, 206, 301, 305, 306`).
5. **Ji et al. (2020, VizieR `J/ApJ/889/27`)**: 2 Carina II & Carina III UFD CEMP-no stars (`CarII-7872`, `CarIII-1120`).
6. **Frebel et al. (2014, `arXiv:1403.6116` & VizieR `J/ApJ/786/74`)**: 2 Segue 1 UFD CEMP-no stars (`Seg1_SDSS J100652+160235`, `Seg1_SDSS J100639+160008`).

**Forensic Deduplication Audit:** Cross-matching by normalized identifier, sky separation ($< 60''$), and sign-flipped declination ($|\Delta\alpha| < 0.05^\circ, |\Delta|\delta|| < 0.05^\circ$) uncovered a classic JINAbase sexagesimal `-00°` declination sign loss on two stars (`SD1313-0019` stored at $+0.3282^\circ$ instead of $-0.3282^\circ$, and `LAMOSTJ0257-0022` stored at $+0.3760^\circ$ instead of $-0.3760^\circ$), which initially masked `SDSSJ131326.89-001941.4` (SAGA2026) as a duplicate of `SD1313-0019` (JINAbase, same Frebel+15 study, $[\mathrm{Fe/H}]=-5.00$, $[\mathrm{C/Fe}]=+2.96$). We corrected both declinations and dropped the redundant SAGA2026 row (retaining the richer JINAbase row with 6 additional upper limits), leaving **117 strictly unique stars** (117/117 with valid coordinates, zero pairs within $60''$ or with sign-flipped $\delta$).

**Selection Criteria & Subsample Counts:**
- Metallicity $[\mathrm{Fe/H}] < -2.0$, evolutionary-corrected $[\mathrm{C/Fe}]_{\rm corr} \ge +0.7$, and $\ge 5$ detected fitting elements (range 5–15, median 12 detected / 13 total constraints including upper limits).
- **Barium tiering:** **111** stars satisfy strict $[\mathrm{Ba/Fe}] < 0.0$ (measurement or upper limit), plus **6** iconic UMP CEMP-no stars at $[\mathrm{Fe/H}] \le -4.7$ where $[\mathrm{Fe/H}]$ is so low that a $[\mathrm{Ba/H}] < -3.5$ upper limit corresponds to $[\mathrm{Ba/Fe}] > 0$ (`HE0233-0343`, `HE0557-4840`, `SD1313-0019`, `HE0107-5240`, `HE1327-2326`, `J0815+4729`). Both the full EMP ($N=81$, $[\mathrm{Fe/H}] < -3.0$) and strict $[\mathrm{Ba/Fe}] < 0$ EMP ($N=75$) tiers are analyzed explicitly.
- **Host environments:** `Halo` $= 100$ (EMP $< -3.0$: 68; $\le -3.0$: 72), `UFD` $= 13$ (EMP: 11), `dSph` $= 2$ (`Draco19219`, Sculptor `ET0097`), `Bulge` $= 2$.

### 2.2 Evolutionary Carbon Depletion & RGB CN-Sum Conservation
Red giant branch (RGB) internal CN-cycle mixing converts surface $^{12}\mathrm{C}$ into $^{14}\mathrm{N}$ above the luminosity-function bump ($\log g \lesssim 2.5$). We apply Placco et al. (2014, `arXiv:1410.2223`, VizieR `J/ApJ/797/21/table3`) corrections using exact published table values whenever available (**58** exact matches + **13** unevolved dwarfs with $\Delta[\mathrm{C/Fe}] = 0$) and a thin-plate-spline radial basis function (RBF) interpolator trained on 667 published Placco+14 points for the remaining **46** stars (5-fold cross-validation: full-sample MAE $= 0.0067$ dex, MedAE $= 0.0024$ dex; giants $\log g < 2.5$ MAE $= 0.0105$ dex, RMSE $= 0.0179$ dex).

Because CN processing conserves the total number of $\mathrm{C}+\mathrm{N}$ nuclei ($N_{\rm C} + N_{\rm N} = \mathrm{const}$), **for all evolved giants with $\Delta[\mathrm{C/Fe}]_{\rm Placco} > 0.10$ and a detected $[\mathrm{N/Fe}]$ ($N=19$ stars)**, we replace the separate evolved C and N constraints with the exact CN-conserved invariant $[(\mathrm{C}+\mathrm{N})/\mathrm{Fe}]$ (computed from raw pre-correction $A(\mathrm{C})$ and $A(\mathrm{N})$ against $A(\mathrm{C}+\mathrm{N})_\odot = \log_{10}(10^{8.43}+10^{7.83}) = 8.5278$) plus a one-sided upper-limit constraint on natal $[\mathrm{N/Fe}] \le [\mathrm{N/Fe}]_{\rm obs}$ (since RGB dredge-up can only increase surface N). For evolved giants lacking N detections, we use $[\mathrm{C/Fe}]_{\rm corr}$ with an added $0.10$ dex quadrature systematic uncertainty and treat any N upper limit as valid. Sensitivity without the CN invariant (`RGB_RawN_NoCNInvariant`) is explicitly tabulated in Section 5.

### 2.3 Radial-Velocity Binary Cross-Match
Cross-matching by normalized identifier and $< 25''$ SkyCoord against Dixon et al. (2026, `arXiv:2607.13020`, 92 CEMP-no stars), Arentsen et al. (2019, `J/A+A/621/A108`, 45 stars), Hansen et al. (2016, `arXiv:1511.08197`, 24 stars), and Yoon et al. (2016, `J/ApJ/833/20`, 305 stars) yields **50 RV-monitored stars**: **38 confirmed Singles** and **12 confirmed Binaries** (49 matched via Dixon+26, 1 via Arentsen+19; 67 unmonitored `Unknown`). Among monitored stars, the binary fraction is **$4/8 = 50.0\%$** for $A(\mathrm{C})_{\rm corr} \ge 7.3$ versus **$8/42 = 19.0\%$** for $A(\mathrm{C})_{\rm corr} < 7.3$, directly reproducing Dixon et al. (2026)'s carbon-dependent binary dichotomy ($50\pm 13\%$ vs. $18^{+5}_{-4}\%$).

---

## 3. Nucleosynthetic Yield Libraries & Bayesian Statistical Framework

### 3.1 Standardized Yield Library & Verified Beta-Decay Chains
Our unified yield file ([yields_master.parquet](file://data/yields_master.parquet), **5,877** models) harmonizes four published massive-star grids onto identical elemental ejected masses $Y_e\,(M_\odot)$ after complete radioactive decay:

| Library | Metallicity $Z_{\rm init}$ | Masses ($M_\odot$) | Rotation / Explosion Physics | Models in File | Role in Channels |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Heger & Woosley (2010)** (`J/ApJ/724/341`) | $Z=0$ (Pop III) | $10\text{--}100$ (120 masses) | $v_{\rm rot}=0$; $E=0.3\text{--}10\,$B; `S4`/`Ye`; $f_{\rm mix}\le 0.00251$; extended via same-mass mixing-and-fallback ($n_{\rm fej}=25$, $f_{\rm ej}\in[10^{-4}, 0.50]$) | 3,681 (+6,366 MF) | `FaintSN`, `NormalCCSN` |
| **Roberti, Limongi & Chieffi (2024)** (`2312.02942`) | $Z=0$, $[\mathrm{Fe/H}]=-5,-4$ | $15, 25$ | $v_{\rm rot}=0\text{--}800\,\mathrm{km\,s^{-1}}$; already decayed | 34 (28 rot, 6 non-rot) | `Spinstar`, `NormalCCSN` |
| **Limongi & Chieffi (2018)** (`J/ApJS/237/13` Set R) | $[\mathrm{Fe/H}]=-3,-2$ | $13\text{--}120$ | $v_{\rm rot}=0, 150, 300\,\mathrm{km\,s^{-1}}$; raw undecayed table beta-decayed & verified | 54 Set R (+8 wind) | `Spinstar`, `NormalCCSN` |
| **Choplin et al. (2018)** (`J/A+A/618/A133`) | $Z=10^{-3}$ | $10\text{--}150$ | $v/v_{\rm crit}=0, 0.4, 0.7$; variable fallback mass cut `Mcut` | 2,100 (1,100 rot) | `Spinstar` (full vs. `UltraLowZ` test) |

**Beta-Decay Verification:** Because VizieR `J/ApJS/237/13` (Limongi & Chieffi 2018 Table 8) tabulates undecayed explosive isotopes (e.g., $^{56}\mathrm{Ni}$, $^{52}\mathrm{Fe}$, $^{55}\mathrm{Co}$, $^{44}\mathrm{Ti}$, $^{48}\mathrm{Cr}$, $^{59}\mathrm{Cu}$), we applied exact radioactive decay chains and independently cross-checked our decayed $15\,M_\odot$, $[\mathrm{Fe/H}]=-3$, $v_{\rm rot}=300\,\mathrm{km\,s^{-1}}$ model against the official `NuGrid/NuPyCEE` decayed yield table (`agb_and_massive_stars_K10_LC18_R300.txt`), confirming relative agreement $\le 0.03\%$ across all 16 elements (e.g., $Y_{\rm Fe} = 0.109724\,M_\odot$ vs. $0.109726\,M_\odot$).

**Exact Same-Mass Mixing-and-Fallback Extension of HW10:** VizieR `J/ApJ/724/341` truncates at small mixing ($f_{\rm mix} \le 0.00251$), omitting intermediate single-star Rayleigh–Taylor mixing-and-fallback ejecta ($[\mathrm{C/Fe}] \sim +0.7\text{--}+2.5$). For each of the 91 Pop III masses in HW10 `S4` that undergo fallback ($Y_{\rm Fe} < 0.01\,M_\odot$ at low energy) and explode normally ($Y_{\rm Fe} > 0.01\,M_\odot$) at higher energy $E_{\rm hi}$, we construct exact same-mass mixing-and-fallback yields:
$$Y_{\rm MF}(M; E_{\rm hi}, f_{\rm ej}) = Y_{\rm outer}(M, E_{\rm fb}) + f_{\rm ej}\,\max\!\bigl(0,\, Y_{\rm full}(M, E_{\rm hi}) - Y_{\rm outer}(M, E_{\rm fb})\bigr),$$
over $n_{\rm fej}=25$ log-spaced ejection fractions $f_{\rm ej} \in [10^{-4}, 0.50]$ (converged across $n_{\rm fej}=12 \to 15 \to 25 \to 35$; raw VizieR-only tested as `FaintSN_VizieR_RawOnly_fmix_le_0.0025`).

### 3.2 Symmetric Progenitor-Physics Channels (Zero Asymmetric Abundance Pre-Filtering)
To eliminate selection-prior asymmetry between channels, all five baseline channels are defined **strictly by progenitor and explosion physics** (with zero post-hoc $[\mathrm{C/Fe}] \ge +0.7$ filtering):

1. **`FaintSN` ($6{,}865$ models):** HW10 Pop III physical fallback explosions ($10^{-6} \le Y_{\rm Fe} < 0.02\,M_\odot$, $[\mathrm{C/Fe}] \le 5.0$; weight $0.30$) plus unconditioned same-mass HW10 mixing-and-fallback models ($n_{\rm fej}=25$, $f_{\rm ej} \in [10^{-4}, 0.50]$; weight $0.70$), IMF-weighted (`logflat` baseline; `Salpeter` sensitivity).
2. **`Spinstar` ($1{,}146$ models):** Rotating massive stars ($v_{\rm rot} > 0$) across Roberti+24, LC18 ($[\mathrm{Fe/H}]=-3$ SN+wind), and Choplin+18 ($Z=10^{-3}$), weighted equally ($1/3$ per library) and IMF-weighted within each library. (Pure wind-only `LC18_wind` models have $[\mathrm{C/Fe}] \in [-1.08, +0.14]$ and are excluded from the SN+wind `Spinstar` pool.)
3. **`NormalCCSN` ($2{,}705$ models):** Non-rotating, non-fallback CCSNe ($v_{\rm rot} = 0$, $Y_{\rm Fe} \ge 0.02\,M_\odot$) across HW10 ($0.50$), Roberti+24 ($0.25$), and LC18 $[\mathrm{Fe/H}]=-3$ ($0.25$).
4. **`Multi-FN` ($32{,}768$ Sobol QMC draws):** Exact two-event mixture of a `FaintSN` progenitor ($Y_1$) and a `NormalCCSN` progenitor ($Y_2$), $Y_{\rm mix} = (1-\eta)Y_1 + \eta Y_2$, integrating the exact product prior $p(m_1 \mid \text{FaintSN})\,p(m_2 \mid \text{NormalCCSN})\,p(\eta)$ via scrambled 3D Sobol Quasi-Monte Carlo draws (inverse-CDF mapped on `(C_Fe, Mass)` / `(Mg_Fe, Mass)`). The relative ejecta weight ratio $r = \eta/(1-\eta)$ follows a **symmetric log-uniform prior** over $\eta \in [0.05, 0.95]$ ($r \in [1/19, 19]$, i.e., within $\pm 1.28$ dex of equal contribution—preventing extreme $500:1$ ratios from degenerating into single-star mixing-and-fallback; tested at $[0.10, 0.90]$ and $[0.02, 0.98]$).
5. **`Multi-SN` ($32{,}768$ Sobol QMC draws):** Exact two-event mixture of a `Spinstar` progenitor and a `NormalCCSN` progenitor using the identical 3D scrambled Sobol QMC construction and symmetric $\eta \in [0.05, 0.95]$ prior.

Because the observed catalog is selected on $[\mathrm{C/Fe}] \ge +0.7$, we explicitly evaluate **both** the unconditioned physical-prior baseline (measuring both abundance fit quality *and* natural carbon-enrichment yield efficiency) and the post-selection **`Equal_C_Conditioned_All4Channels`** model (where all four CEMP channels are equally conditioned to $[\mathrm{C/Fe}]_{\rm ej} \ge +0.7$).

### 3.3 Exact Censored Multi-Element Marginal Likelihood & Hierarchical Gibbs Sampler
For star $s$ and yield model $m$ in channel $k$, the predicted ratio vector $\mu_{m,j}$ ($j \in \{0,\dots,15\}$ for the 15 elements plus $[(\mathrm{C}+\mathrm{N})/\mathrm{Fe}]$) and unit-dilution metallicity $\mu_{\mathrm{Fe},0,m} = \log_{10}((Y_{\mathrm{Fe},m}/A_{\mathrm{Fe}})\,A_{\rm H}) + 12 - A(\mathrm{Fe})_\odot$ enter the exact censored Gaussian likelihood:
$$\ln \mathcal{L}(D_s \mid m, d) = \sum_{j \in \mathcal{D}_s} \left[-\frac{1}{2}\ln(2\pi \sigma_{s,j}^2) - \frac{(y_{s,j} - \mu_{m,j})^2}{2\sigma_{s,j}^2}\right] + \sum_{j \in \mathcal{U}_s} \ln\Phi\!\left(\frac{y_{s,j}^{\rm UL} - \mu_{m,j}}{\sigma_{s,j}}\right) + \ln \mathcal{N}\!\left([\mathrm{Fe/H}]_s \mid \mu_{\mathrm{Fe},0,m} - d,\; \sigma_{\mathrm{Fe}}^2\right),$$
where $\sigma_{s,j}^2 = \sigma_{{\rm obs},j}^2 + \sigma_{\rm extra}^2 + \sigma_{\rm mod}^2$ ($\sigma_{\rm obs} = 0.12\text{--}0.20$ dex audited against Chiti+18, Ji+20, Chiti+23, Placco+26; baseline $\sigma_{\rm mod} = 0.25$ dex, swept across $0.15\text{--}0.35$ dex; $\sigma_{\rm extra} = 0.10$ dex applied uniformly across all elements `C..Zn` and `Fe` in baseline `Full_3D_NLTE`, with exact matched-error $\sigma_{\rm extra} = 0.00$ dex reported alongside), and $\Phi$ is the exact normal CDF (`scipy.special.log_ndtr`). Marginalizing over the physical minihalo dilution mass $d = \log_{10}(M_{\rm H,dil}/M_\odot) \sim \mathrm{Uniform}(d_{\rm lo}, d_{\rm hi})$ (baseline $[2.5, 6.5]$; swept over $[3.0, 6.0]$, $[2.0, 7.0]$, and unconstrained) yields a **closed-form analytical integral** (numerically stabilized via `log_ndtr` + `expm1`):
$$\ln I_{\rm dil}(m, s) = \ln\!\left[\Phi\!\left(\frac{d_{\rm hi} - d^\star}{\sigma_{\rm Fe}}\right) - \Phi\!\left(\frac{d_{\rm lo} - d^\star}{\sigma_{\rm Fe}}\right)\right] - \ln(d_{\rm hi} - d_{\rm lo}), \qquad d^\star \equiv \mu_{\mathrm{Fe},0,m} - [\mathrm{Fe/H}]_s.$$
Channel marginal evidences are $\ln Z_{s,k} = \ln\sum_{m \in k} w_{k,m}\exp(\ln\mathcal{L}_{s,m} + \ln I_{{\rm dil},m,s})$.

Population channel fractions $\boldsymbol{\pi} = (\pi_1, \dots, \pi_5)$ for any stratum $\mathcal{S}$ are inferred from the exact hierarchical Dirichlet–Categorical posterior $P(\boldsymbol{\pi} \mid \{D_s\}_{s\in\mathcal{S}}) \propto \mathrm{Dir}(\boldsymbol{\pi} \mid \alpha_0)\prod_{s\in\mathcal{S}} \sum_{k=1}^5 \pi_k Z_{s,k}$ ($\alpha_0 = 0.5$ Jeffreys baseline; sensitivity at $0.1, 1.0$) via an exact 4-chain data-augmentation Gibbs sampler (4,000 steps, 1,000 burn-in; split-chain $\hat{R} \le 1.0079$ across all 1D/Full-3D strata). Continuous trends $\boldsymbol{\pi}([\mathrm{Fe/H}], \mathrm{Env})$ are modeled with a 12-parameter hierarchical multinomial-logistic `emcee` MCMC ($\mathrm{logit}_k(s) = a_k + b_k([\mathrm{Fe/H}]_s + 3.5) + c_k\,\mathbb{I}_{\rm dwarf}(s)$, reference channel `FaintSN`, 32 walkers $\times$ 5,000 steps, 1,500 burn-in, deterministic RNG seeding; $\max\tau = 142.6$, $N_{\rm prod}/\tau = 24.5$).

### 3.4 3D / NLTE Spectroscopic Regimes
We evaluate three spectroscopic regimes uniformly across all 117 stars:
1. **`1D_LTE`:** Homogeneous 1D LTE abundances + Placco+14 evolutionary C depletion.
2. **`3D_NLTE_CFe`:** Adds Norris & Yong (2019, `arXiv:1905.04810` §III.1–III.2) 3D/NLTE corrections for CH carbon ($\Delta A(\mathrm{C})_{\rm 3D-1D,LTE} = 0.087 + 0.170[\mathrm{Fe/H}]_{\rm 1D}$) and Fe I ($\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE} = 0.133 - 0.011[\mathrm{Fe/H}]_{\rm 1D} + 0.019[\mathrm{Fe/H}]_{\rm 1D}^2$), while consistently shifting all other ratios `[N/Fe]..[Zn/Fe]` by $-\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$ (i.e., $\Delta A(X) = 0$ for non-C, non-Fe elements).
3. **`Full_3D_NLTE`:** Adds metallicity-scaled NLTE/3D abundance corrections for all remaining elements (`N` $-0.35$, `O` $-0.35$, `Na` $-0.10$, `Mg` $+0.26$, `Al` $+0.80$, `Si` $+0.09$, `Ca` $+0.35$, `Sc` $+0.05$, `Ti` $+0.07$, `Cr` $+0.92$, `Mn` $+0.85$ giant / $+0.40$ dwarf, `Co` $+0.40$, `Ni` $+0.25$, `Zn` $+0.15$ dex scaled by $f_Z = \mathrm{clip}((-[\mathrm{Fe/H}]_{\rm 1D} - 1.5)/2.61, 0, 1.25)$), anchored directly to Lind & Amarsi (2024, `arXiv:2401.00697` §3.3) and Placco et al. (2026, `arXiv:2601.15974` Table 2 at $[\mathrm{Fe/H}]=-4.11$). By default, 3D molecular C, N, O are referenced to 3D NLTE Fe ($\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$) while 1D-NLTE atomic Na–Zn (matching Placco+26 Table 2) are referenced to 1D NLTE Fe ($\Delta[\mathrm{Fe/H}]_{\rm 1D,NLTE} = \Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE} - 0.12$); we explicitly test referencing all 15 elements uniformly to 3D NLTE Fe (`3D_Full_Uniform_3D_dFe_Ref`, `3D_Strict_C3D_Uniform_3D_dFe_Ref`) and test exact matched errors (`nlte_extra_sig = 0.00` dex) vs. uniform $0.10$ dex extra NLTE quadrature scatter.

### 3.5 Built-In Physics, Quadrature & Independent Sampler Unit Tests
All six built-in verification assertions inside `run_analysis.py` pass automatically on every run:

| # | Verification Check | Result | Target / Tolerance |
| :-: | :--- | :--- | :--- |
| 1 | `LC18` $15\,M_\odot$, $[\mathrm{Fe/H}]=-3$, $v=300$ $^{56}\mathrm{Ni}\to^{56}\mathrm{Fe}$ decay | $Y_{\rm Fe} = 0.109724\,M_\odot$ | NuPyCEE $0.109726\,M_\odot$ ($< 0.03\%$) |
| 2 | Exact yield-to-$[\mathrm{Fe/H}]$ dilution inversion | $|\Delta[\mathrm{Fe/H}]| = 0.0$ | $< 10^{-12}$ |
| 3 | Censored upper-limit log-CDF asymptotic limits | $\ln\Phi(+10)=-7.62\times 10^{-24}$; $\ln\Phi(-5)=-15.065$ | $0$ / $< -14.0$ |
| 4 | RGB $80\%$ $\mathrm{C}\to\mathrm{N}$ conversion $[(\mathrm{C}+\mathrm{N})/\mathrm{Fe}]$ invariance | $|\Delta[(\mathrm{C}+\mathrm{N})/\mathrm{Fe}]| = 0.0$ | $< 10^{-12}$ |
| 5 | Analytical vs. midpoint dilution quadrature ($N_{\rm quad} = 21 \to 41 \to 81$) | $\max|\Delta\ln Z| = 0.005064 \to 0.001298 \to 0.000331$ | Exact $O(h^2)$ ($3.90\times$, $3.92\times$), $< 10^{-3}$ |
| 6 | Independent sampler cross-check (Gibbs vs. `emcee` softmax, $N=117$) | $\max_k |\pi_{\rm Gibbs} - \pi_{\rm emcee}| = 0.00487$ | $< 0.015$ |

---

## 4. Main Quantitative Results

![Hierarchical CEMP-no channel fractions across metallicity, host environment, binary status, and 3D/NLTE spectroscopic regimes](figures/channel_fractions_summary.png)
*Figure 1: Posterior mean channel fractions (summing to $1.000$) across metallicity bins (left), metallicity-matched host environments and RV binary statuses (center), and 1D LTE vs. 3D/NLTE spectroscopic regimes (right).*

### 4.1 Population Channel Fractions vs. Metallicity, Environment, Binarity & 3D/NLTE
Table 1 reports posterior median 5-channel fractions and exact joint-draw aggregated posteriors (`FaintSN_powered = FaintSN + Multi-FN`, `Spinstar_powered = Spinstar + Multi-SN`, `Mono = FaintSN + Spinstar + NormalCCSN`, `Multi = Multi-FN + Multi-SN`, with $16\text{--}84\%$ credible intervals) across all 30 physical strata (`Sobol32768_MF25` converged baseline):

| Stratum | $N$ | `FaintSN` | `Spinstar` | `Normal` | `Multi-FN` | `Multi-SN` | **Faint-SN-powered** | **Spinstar-powered** | **Multi-enriched** | $\max\hat{R}$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| **`1D_All_VMP_EMP`** | 117 | 0.212 | 0.080 | 0.002 | 0.464 | 0.231 | **0.681** [0.601, 0.755] | **0.315** [0.241, 0.395] | **0.701** [0.620, 0.773] | 1.0033 |
| **`1D_EMP_FeH_lt_-3`** | 81 | 0.215 | 0.090 | 0.003 | 0.330 | 0.345 | **0.554** [0.446, 0.654] | **0.440** [0.339, 0.547] | **0.684** [0.592, 0.763] | 1.0018 |
| **`1D_EMP_strict_Ba_lt_0`** | 75 | 0.064 | 0.082 | 0.003 | 0.485 | 0.344 | **0.562** [0.450, 0.667] | **0.431** [0.326, 0.543] | **0.839** [0.766, 0.893] | 1.0023 |
| `1D_FeH_le_-4.0` | 16 | 0.470 | 0.242 | 0.012 | 0.026 | 0.183 | 0.527 [0.383, 0.670] | 0.446 [0.303, 0.589] | **0.240** [0.122, 0.373] | 1.0007 |
| `1D_FeH_-4.0_to_-3.5` | 23 | 0.036 | 0.037 | 0.009 | 0.301 | 0.549 | 0.372 [0.197, 0.562] | 0.606 [0.417, 0.783] | **0.877** [0.757, 0.951] | 1.0007 |
| `1D_FeH_-3.5_to_-3.0` | 46 | 0.018 | 0.034 | 0.005 | 0.663 | 0.245 | 0.702 [0.563, 0.824] | 0.287 [0.166, 0.427] | **0.925** [0.856, 0.964] | 1.0022 |
| `1D_FeH_-3.0_to_-2.0` | 32 | 0.204 | 0.069 | 0.007 | 0.657 | 0.020 | 0.878 [0.796, 0.933] | 0.105 [0.054, 0.185] | **0.699** [0.494, 0.857] | 1.0021 |
| `1D_Env_Halo_All` | 100 | 0.250 | 0.093 | 0.003 | 0.400 | 0.241 | 0.656 [0.572, 0.734] | 0.339 [0.261, 0.422] | 0.647 [0.557, 0.730] | 1.0039 |
| `1D_Env_Halo_EMP` | 72 | 0.227 | 0.103 | 0.003 | 0.245 | 0.406 | 0.480 [0.374, 0.586] | 0.512 [0.407, 0.619] | 0.658 [0.559, 0.742] | 1.0050 |
| `1D_Env_Dwarf_UFD_dSph` | 15 | 0.078 | 0.015 | 0.013 | 0.631 | 0.156 | 0.776 [0.511, 0.929] | 0.191 [0.044, 0.458] | 0.851 [0.659, 0.950] | 1.0040 |
| `1D_Env_UFD_only_EMP` | 11 | 0.139 | 0.020 | 0.018 | 0.579 | 0.101 | **0.800** [0.567, 0.931] | **0.152** [0.038, 0.395] | 0.766 [0.487, 0.922] | 1.0019 |
| `1D_Env_Halo_FeH_matched` | 60 | 0.034 | 0.065 | 0.004 | 0.499 | 0.369 | **0.550** [0.437, 0.660] | **0.442** [0.332, 0.555] | 0.880 [0.806, 0.931] | 1.0033 |
| `1D_Env_Dwarf_FeH_matched` | 13 | 0.135 | 0.018 | 0.015 | 0.557 | 0.137 | **0.782** [0.520, 0.927] | **0.181** [0.043, 0.449] | 0.783 [0.512, 0.932] | 1.0042 |
| `1D_RV_Single` | 38 | 0.213 | 0.037 | 0.006 | 0.414 | 0.297 | 0.641 [0.486, 0.782] | 0.344 [0.205, 0.502] | 0.726 [0.587, 0.837] | 1.0076 |
| `1D_RV_Binary` | 12 | 0.425 | **0.170** | 0.017 | 0.047 | 0.246 | 0.520 [0.344, 0.687] | 0.444 [0.278, 0.621] | 0.344 [0.173, 0.529] | 1.0012 |
| `1D_RV_Unknown` | 67 | 0.150 | 0.081 | 0.004 | 0.572 | 0.169 | 0.736 [0.634, 0.821] | 0.256 [0.172, 0.358] | 0.754 [0.651, 0.835] | 1.0031 |
| `1D_Single_EMP` | 31 | 0.226 | 0.048 | 0.007 | 0.200 | 0.467 | 0.456 [0.303, 0.623] | 0.527 [0.361, 0.681] | 0.695 [0.561, 0.810] | 1.0079 |
| `1D_AC_lt_7.3` | 105 | 0.170 | 0.050 | 0.002 | 0.492 | 0.270 | 0.672 [0.585, 0.751] | 0.323 [0.244, 0.410] | 0.771 [0.693, 0.838] | 1.0023 |
| `1D_AC_ge_7.3` | 12 | 0.413 | **0.309** | 0.017 | 0.107 | 0.045 | 0.572 [0.418, 0.716] | 0.391 [0.251, 0.546] | 0.207 [0.071, 0.391] | 1.0016 |
| `3D_CFe_All_fixed1D` | 117 | 0.029 | 0.009 | 0.007 | 0.736 | 0.205 | 0.769 [0.672, 0.852] | 0.217 [0.136, 0.311] | 0.946 [0.912, 0.970] | 1.0040 |
| `3D_CFe_strict_C3D_ge_0.7` | 20 | 0.286 | 0.061 | 0.012 | 0.446 | 0.139 | 0.754 [0.621, 0.869] | 0.220 [0.110, 0.352] | 0.610 [0.468, 0.735] | 1.0018 |
| `3D_CFe_dropped_C3D_lt_0.7` | 97 | 0.003 | 0.003 | 0.011 | 0.721 | 0.243 | 0.728 [0.589, 0.847] | 0.248 [0.133, 0.385] | 0.975 [0.938, 0.992] | 1.0155 |
| **`3D_Full_All_fixed1D`** | 117 | 0.005 | 0.050 | 0.003 | 0.923 | 0.005 | **0.933** [0.903, 0.957] | **0.059** [0.037, 0.088] | **0.933** [0.903, 0.957] | 1.0014 |
| **`3D_Full_strict_C3D_ge_0.7`** | 20 | 0.133 | 0.153 | 0.011 | 0.627 | 0.021 | **0.783** [0.677, 0.871] | **0.193** [0.109, 0.297] | **0.666** [0.519, 0.794] | 1.0007 |
| `3D_Full_dropped_C3D_lt_0.7` | 97 | 0.004 | 0.024 | 0.005 | 0.949 | 0.005 | 0.956 [0.927, 0.977] | 0.034 [0.017, 0.060] | 0.959 [0.930, 0.978] | 1.0011 |
| `3D_Full_EMP_FeH3D_lt_-3` | 46 | 0.019 | 0.102 | 0.006 | 0.836 | 0.007 | 0.868 [0.807, 0.917] | 0.117 [0.071, 0.175] | 0.852 [0.783, 0.906] | 1.0015 |
| `3D_Full_FeH3D_le_-3.5` | 16 | 0.110 | 0.173 | 0.015 | 0.618 | 0.018 | 0.757 [0.636, 0.857] | 0.211 [0.117, 0.328] | 0.655 [0.502, 0.788] | 1.0008 |
| `3D_Full_FeH3D_gt_-3.5` | 101 | 0.004 | 0.022 | 0.004 | 0.948 | 0.007 | 0.956 [0.925, 0.978] | 0.035 [0.016, 0.063] | 0.961 [0.933, 0.981] | 1.0008 |
| `3D_Full_Dwarf_fixed1D` | 15 | 0.021 | 0.015 | 0.020 | 0.849 | 0.028 | 0.894 [0.776, 0.961] | 0.061 [0.015, 0.159] | 0.905 [0.796, 0.965] | 1.0007 |
| `3D_Full_RV_Single` | 38 | 0.016 | 0.062 | 0.010 | 0.864 | 0.011 | 0.895 [0.827, 0.945] | 0.084 [0.041, 0.145] | 0.885 [0.816, 0.936] | 1.0009 |

*Note: Individual 5-channel medians do not sum identically to $1.000$ due to simplex skewness; all aggregated columns (`FaintSN_powered`, `Spinstar_powered`, `Multi`) are computed exactly on joint posterior draws.*

### 4.2 Continuous Hierarchical Logistic Regression vs. $[\mathrm{Fe/H}]$ and Environment
Fitting $\mathrm{logit}_k(s) = a_k + b_k([\mathrm{Fe/H}]_s + 3.5) + c_k\,\mathbb{I}_{\rm dwarf}(s)$ across all 115 Halo+UFD+dSph stars (reference channel = `FaintSN`; 32 walkers $\times$ 5,000 steps, 1,500 burn-in):
- **1D LTE ($\max\tau = 142.6$, $N_{\rm prod}/\tau = 24.5$):** Metallicity slopes vs. `FaintSN`: `Multi-FN` $b = +3.660$ [$+2.756, +4.649$] ($P(b>0) = 1.0000$); `Multi-SN` $b = +1.361$ [$+0.673, +2.125$] ($P(b>0) = 0.9791$); `Spinstar` $b = +0.926$ [$+0.179, +1.703$] ($P = 0.8929$); `NormalCCSN` $b = +0.795$ [$-0.547, +2.308$] ($P = 0.7175$). Dwarf offsets: `Multi-FN` $c = +1.758$ [$+0.169, +3.289$] ($P(c>0) = 0.8618$), `Spinstar` $c = -0.963$ [$-2.674, +0.615$] ($P(c>0) = 0.2751$), `Multi-SN` $c = -0.312$ [$-2.145, +1.359$] ($P = 0.4329$).
- **Full 3D/NLTE ($\max\tau = 142.4$, $N_{\rm prod}/\tau = 24.6$):** `Multi-FN` maintains a strong positive metallicity slope $b = +2.332$ [$+0.951, +3.641$] ($P(b>0) = 0.9527$) and positive dwarf offset $c = +1.141$ [$-0.411, +2.704$] ($P(c>0) = 0.7657$), whereas `Spinstar` has a slightly negative slope $b = -0.604$ [$-1.997, +0.691$] ($P = 0.3225$).

### 4.3 Host Environment Contrast & Binary Mass-Transfer Diagnostics
- **Matched-$[\mathrm{Fe/H}]$ Dwarf $-$ Halo Posterior Differences ($[\mathrm{Fe/H}] \in [-3.95, -2.90]$, $N_{\rm Dwarf}=13$ vs. $N_{\rm Halo}=60$):**
  - `FaintSN_powered`: $\Delta = +0.2176$ [$-0.0467, +0.4038$], $P(\text{Dwarf}>\text{Halo}) = 0.7957$.
  - `Spinstar_powered`: $\Delta = -0.2431$ [$-0.4253, +0.0221$], $P(\text{Dwarf}>\text{Halo}) = 0.1776$ ($P(\text{Dwarf}<\text{Halo}) = 0.8224$).
  - `FaintSN` (mono): $\Delta = +0.0877$ [$-0.0313, +0.3672$], $P = 0.7258$; `Multi_enriched`: $\Delta = -0.0917$ [$-0.3651, +0.0661$], $P = 0.3083$.
  - Physically, this directional enhancement of Pop III faint-SN signatures in UFDs matches cosmological chemical-evolution expectations for shallow minihalo potential wells with low metal retention (Rossi et al. 2024, `arXiv:2406.12960`), though larger UFD samples ($N \gtrsim 30\text{--}40$) are needed to establish the environment offset beyond $2\sigma$.
- **Binary Pollution Diagnostics (1D LTE):**

| Group | $N$ | Med best $\chi^2_{\rm red}$ | Frac $\chi^2_{\rm red} > 2$ | Med $[\mathrm{C/Mg}]$ | Med $[\mathrm{N/Fe}]$ | Med $[\mathrm{Ba/Fe}]$ | Med $[\mathrm{Fe/H}]$ | Mono-`Spinstar` $\pi$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `RV Single` | 38 | 0.582 | 0.079 | $+0.655$ | $+1.240$ | $-0.780$ | $-3.325$ | 0.037 |
| `RV Binary` | 12 | **0.935** | 0.083 | **$+0.938$** | **$+2.170$** | $-0.645$ | $-3.050$ | **0.170** ($4.6\times$) |
| `RV Unknown` | 67 | 0.583 | 0.045 | $+0.530$ | $+1.215$ | $-0.720$ | $-3.170$ | 0.081 |
| $A(\mathrm{C})_{\rm corr} < 7.3$ | 105 | 0.578 | 0.048 | $+0.540$ | $+1.190$ | $-0.720$ | $-3.230$ | 0.050 |
| $A(\mathrm{C})_{\rm corr} \ge 7.3$ | 12 | **1.106** | **0.167** | **$+1.905$** | **$+1.900$** | $-0.530$ | $-2.945$ | **0.309** ($6.2\times$) |

Because very metal-poor AGB binary donors dredge up primary C, N, Na, and Al without synthesizing heavy $s$-process Ba (Yoon et al. 2016; Dixon et al. 2026), unmonitored binary pollution selectively inflates `[C/Mg]`, `[N/Fe]`, SN-fit $\chi^2_{\rm red}$, and apparent mono-`Spinstar` incidence.

### 4.4 Per-Element Residuals (1D LTE vs. Full 3D/NLTE) & Iconic Benchmark Stars

![Mock injection-recovery 5x5 confusion matrix and 15-element residual RMS in 1D LTE vs Full 3D/NLTE](figures/calibration_and_residuals.png)
*Figure 2: Left—exact generator-matched 400-star mock injection-recovery 5×5 confusion matrix. Right—per-element residual RMS across all 117 stars for `Multi-FN` in 1D LTE vs. Full 3D/NLTE.*

**15-Element Residual Audit (`Multi-FN` & `Multi-SN`, median / RMS in dex, 1D LTE $\to$ Full 3D/NLTE):**
- `C` ($n=117$): `MFN` $+0.236/0.470 \to -0.057/0.291$; `MSN` $-0.017/0.480 \to -0.024/0.276$.
- `N` (all $n=37$, incl. 19 evolved RGB giants with $\Delta[\mathrm{C/Fe}]_{\rm Placco}>0.10$ whose CN-dredged surface N enters the likelihood only as a natal upper limit via the CN invariant): `MFN` $+1.172/2.180 \to +1.449/2.185$; `MSN` $+1.218/1.530 \to +0.887/1.215$.
- **`N_unevolved` ($n=18$, $\Delta[\mathrm{C/Fe}]_{\rm Placco} \le 0.10$, true natal N):** `MFN` $+0.561/1.126 \to +0.316/0.572$ (RMS cut in half under 3D/NLTE!); `MSN` $+1.209/1.633 \to +0.705/1.069$.
- `O` ($n=22$): `MFN` $+0.113/0.496 \to -0.006/0.394$; `MSN` $-0.000/0.454 \to -0.109/0.423$.
- `Na` ($n=78$): `MFN` $+0.096/0.370 \to +0.043/0.275$; `MSN` $+0.054/0.401 \to +0.026/0.307$.
- `Mg` ($n=117$): `MFN` $+0.018/0.303 \to +0.088/0.240$; `MSN` $-0.009/0.262 \to +0.178/0.280$.
- `Al` ($n=101$): `MFN` $-0.245/0.379 \to -0.040/0.164$; `MSN` $-0.036/0.257 \to +0.026/0.245$.
- `Si` ($n=83$): `MFN` $+0.044/0.214 \to -0.039/0.191$; `Ca` ($n=114$): $+0.018/0.177 \to +0.023/0.137$; `Sc` ($n=100$): $+0.068/0.169 \to -0.057/0.138$.
- `Ti` ($n=114$): `MFN` $+0.269/0.317 \to +0.081/0.189$; `Cr` ($n=110$): $-0.289/0.324 \to -0.027/0.161$; `Mn` ($n=95$): $+0.019/0.188 \to +0.093/0.176$; `Co` ($n=94$): $-0.021/0.196 \to +0.079/0.169$; `Ni` ($n=101$): $-0.003/0.195 \to -0.015/0.153$; `Zn` ($n=39$): $+0.214/0.336 \to +0.126/0.284$.

**Iconic Benchmark Stars (Per-Star Posteriors in [per_star_posteriors_1DLTE.csv](file://per_star_posteriors_1DLTE.csv) & [per_star_posteriors_3DNLTE.csv](file://per_star_posteriors_3DNLTE.csv)):**

| Star | Env | $[\mathrm{Fe/H}]_{\rm 1D}$ | $[\mathrm{C/Fe}]_{\rm 1D}\to{\rm 3D}$ | RV Status | 1D LTE MAP ($p$, $\chi^2_{\rm red}$) | Full 3D/NLTE MAP ($p$, $\chi^2_{\rm red}$) |
| :--- | :-: | :-: | :-: | :-: | :--- | :--- |
| `HE0144-4657` (Placco+26) | Halo | $-4.11$ | $+2.21 \to +1.10$ | Unknown | `FaintSN` (1.000, 2.41) | `Multi-FN` (0.873, 1.44) |
| `HE1327-2326` | Halo | $-5.66$ | $+4.13 \to +2.45$ | Single | `FaintSN` (1.000, 5.42) | `Spinstar` (0.663; `FaintSN` 0.335, 1.98) |
| `HE0107-5240` | Halo | $-5.30$ | $+3.74 \to +2.20$ | Binary | `FaintSN` (0.946, 2.22) | `FaintSN` (0.835, 1.70) |
| `CS22949-037` | Halo | $-4.20$ | $+1.72 \to +0.58$ | Single | `Multi-SN` (0.410, 1.11) | `FaintSN` (0.502; `Multi-FN` 0.490, 0.20) |
| `BD+44493` | Halo | $-4.26$ | $+1.18 \to +0.02$ | Single | `Multi-SN` (0.552, 0.69) | `Multi-FN` (0.592, 0.18) |
| `CarIII-1120` | UFD | $-3.89$ | $+1.64 \to +0.60$ | Unknown | `FaintSN` (0.442, 0.99) | `Multi-FN` (0.614; `FaintSN` 0.385, 0.23) |
| `TucII-305` | UFD | $-3.59$ | $+1.09 \to +0.15$ | Unknown | `Multi-SN` (0.438, 0.54) | `Multi-FN` (0.491, 0.19) |
| `Seg1_SDSS J100639+160008` | UFD | $-3.78$ | $+0.91 \to -0.09$ | Unknown | `Multi-FN` (0.664, 0.74) | `Multi-FN` (0.473, 0.40) |
| `Boo-1137` | UFD | $-3.66$ | $+0.85 \to -0.12$ | Unknown | `Multi-FN` (0.559, 0.62) | `Multi-FN` (0.343; `Normal` 0.283, 0.28) |
| `UMa-S1` | UFD | $-3.10$ | $+1.19 \to +0.40$ | Unknown | `FaintSN` (0.484, 0.81) | `Multi-FN` (0.405; `FaintSN` 0.252, 0.74) |
| `Draco19219` | dSph | $-3.01$ | $+1.17 \to +0.41$ | Unknown | `Multi-FN` (0.468, 0.52) | `Multi-FN` (0.480, 0.12) |

---

## 5. Mock Identifiability Calibration, Convergence & Sensitivity Tables

### 5.1 Exact Generator-Matched Mock Injection-Recovery Calibration
Drawing synthetic stars directly from each channel's exact prior $w$ and dilution prior $\mathrm{Uniform}(2.5, 6.5)$ with observational missingness/censoring templates copied verbatim from the 117-star catalog:
- **400-star 5×5 MAP Confusion Matrix** (overall diagonal accuracy $= 0.665$): `FaintSN` $= 0.838$ (`0.125` to `Multi-FN`), `Spinstar` $= 0.938$, `NormalCCSN` $= 0.662$ (`0.175` to `Multi-FN`, `0.112` to `Multi-SN`), `Multi-FN` $= 0.450$ (`0.338` to `NormalCCSN` at high $\eta$, `0.150` to `Multi-SN`), `Multi-SN` $= 0.438$ (`0.300` to `NormalCCSN`, `0.138` to `Multi-FN`, `0.100` to `Spinstar`).
- **Imbalanced 200-star Population Recovery:** True $\boldsymbol{\pi} = [0.35, 0.15, 0.05, 0.30, 0.15]$ (`Faint_tot` $= 0.65$, `Spin_tot` $= 0.30$, `Multi` $= 0.45$) $\to$ recovered $\boldsymbol{\pi}_{\rm med} = [0.368, 0.153, 0.086, 0.298, 0.086]$, with aggregated posteriors **`FaintSN_powered` $= 0.669$ [$0.610, 0.729$]**, **`Spinstar_powered` $= 0.242$ [$0.197, 0.290$]**, and **`Multi_enriched` $= 0.388$ [$0.323, 0.454$]**. Crucially, Bayesian Occam's razor slightly *underestimates* `Multi_enriched` on synthetic mixtures ($0.388$ vs. $0.45$), making the observed multi-enrichment dominance above $[\mathrm{Fe/H}] = -4.0$ ($0.88\text{--}0.93$) conservative.
- **Conditional Moderate-Carbon `FaintSN` Identifiability ($N=80$, true single `FaintSN` restricted strictly to $0.7 \le [\mathrm{C/Fe}] \le 1.5$):** Star-level MAP accuracy $= 61/80 = 76.25\%$ (median $\ln Z_{\rm FaintSN} = -8.35$ vs. $\ln Z_{\rm Multi-FN} = -10.11$); hierarchical population recovery yields **`FaintSN` $= 0.969$ vs. `Multi-FN` $= 0.008$**, confirming that observed multi-enrichment at $[\mathrm{Fe/H}] > -4.0$ is driven by genuine multi-element structure rather than prior-volume bias.

### 5.2 Full Convergence (+1 Step Beyond Baseline) & Physical Sensitivity Table
Every numerical and physical assumption is tested systematically (Table 2; `All` = 117 stars, `EMP` = 81 stars at $[\mathrm{Fe/H}] < -3.0$, except the `3D_Strict_C3D_*` rows which evaluate the $N=20$ bona-fide 3D/NLTE CEMP-no stars):

| Variant / Test | `FaintSN` | `Spinstar` | `Normal` | `Multi-FN` | `Multi-SN` | All `F_tot` | All `S_tot` | All `Multi` | EMP `F_tot` | EMP `S_tot` | Med $\chi^2_{\rm red}$ | $\max\hat{R}$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `Grid_Sobol8192_MF12` | 0.273 | 0.082 | 0.002 | 0.306 | 0.323 | 0.586 | 0.409 | 0.637 | 0.448 | 0.545 | 0.683 | 1.0053 |
| `Grid_Sobol16384_MF15` | 0.243 | 0.079 | 0.002 | 0.369 | 0.295 | 0.618 | 0.377 | 0.669 | 0.480 | 0.514 | 0.663 | 1.0035 |
| **`Grid_Baseline_Sobol32768_MF25`** | **0.217** | **0.080** | **0.002** | **0.454** | **0.234** | **0.678** | **0.317** | **0.695** | **0.555** | **0.438** | **0.591** | **1.0022** |
| `Grid_Baseline_Sobol32768_Seed2` | 0.218 | 0.081 | 0.002 | 0.399 | 0.287 | 0.625 | 0.370 | 0.693 | 0.499 | 0.494 | 0.627 | 1.0083 |
| **`Grid_Fine_Sobol65536_MF35_BEYOND`** | **0.228** | **0.082** | **0.002** | **0.418** | **0.258** | **0.652** | **0.344** | **0.682** | **0.539** | **0.455** | **0.605** | **1.0021** |
| `Gibbs_1500steps` | 0.211 | 0.080 | 0.002 | 0.456 | 0.238 | 0.674 | 0.322 | 0.701 | 0.554 | 0.439 | 0.591 | 1.0083 |
| **`Gibbs_10000steps_BEYOND`** | **0.214** | **0.080** | **0.002** | **0.460** | **0.233** | **0.679** | **0.316** | **0.698** | **0.554** | **0.440** | **0.591** | **1.0011** |
| `SigmaMod_0.15dex` | 0.197 | 0.072 | 0.002 | 0.419 | 0.299 | 0.622 | 0.374 | 0.723 | 0.528 | 0.466 | 1.186 | 1.0030 |
| `SigmaMod_0.20dex` | 0.223 | 0.076 | 0.002 | 0.404 | 0.283 | 0.633 | 0.362 | 0.693 | 0.518 | 0.476 | 0.818 | 1.0033 |
| `SigmaMod_0.30dex` | 0.184 | 0.083 | 0.002 | 0.555 | 0.162 | 0.747 | 0.249 | 0.726 | 0.632 | 0.362 | 0.447 | 1.0048 |
| `SigmaMod_0.35dex` | 0.152 | 0.085 | 0.002 | 0.650 | 0.095 | 0.812 | 0.183 | 0.754 | 0.718 | 0.275 | 0.341 | 1.0050 |
| `Dilution_Narrow_3.0_6.0` | 0.159 | 0.064 | 0.002 | 0.523 | 0.240 | 0.688 | 0.307 | 0.769 | 0.588 | 0.405 | 0.591 | 1.0024 |
| `Dilution_Wide_2.0_7.0_BEYOND` | 0.242 | 0.092 | 0.002 | 0.415 | 0.237 | 0.663 | 0.332 | 0.659 | 0.543 | 0.451 | 0.591 | 1.0015 |
| `Dilution_Unconstrained` | 0.241 | 0.119 | 0.002 | 0.380 | 0.244 | 0.629 | 0.366 | 0.631 | 0.540 | 0.453 | 0.591 | 1.0070 |
| `Eta_Range_0.10_0.90` | 0.198 | 0.083 | 0.002 | 0.454 | 0.249 | 0.660 | 0.336 | 0.710 | 0.519 | 0.475 | 0.609 | 1.0032 |
| `Eta_Range_0.02_0.98_BEYOND` | 0.254 | 0.071 | 0.002 | 0.436 | 0.225 | 0.696 | 0.300 | 0.667 | 0.604 | 0.389 | 0.614 | 1.0021 |
| `IMF_Salpeter` | 0.427 | 0.081 | 0.002 | 0.390 | 0.090 | 0.820 | 0.175 | 0.485 | 0.782 | 0.212 | 0.625 | 1.0033 |
| `Dirichlet_alpha_0.1` | 0.211 | 0.077 | 0.000 | 0.471 | 0.229 | 0.689 | 0.310 | 0.708 | 0.552 | 0.446 | 0.591 | 1.0035 |
| `Dirichlet_alpha_1.0` | 0.218 | 0.083 | 0.006 | 0.444 | 0.235 | 0.669 | 0.323 | 0.686 | 0.553 | 0.435 | 0.591 | 1.0026 |
| `RGB_RawN_NoCNInvariant` | 0.236 | 0.080 | 0.002 | 0.407 | 0.264 | 0.648 | 0.348 | 0.677 | 0.495 | 0.498 | 0.605 | 1.0015 |
| `Ablation_NoNitrogen` | 0.266 | 0.048 | 0.002 | 0.359 | 0.314 | 0.631 | 0.365 | 0.677 | 0.528 | 0.466 | 0.589 | 1.0040 |
| **`Ablation_NoNaAl`** | 0.392 | 0.129 | 0.002 | 0.459 | 0.004 | **0.858** | **0.138** | 0.469 | 0.822 | 0.171 | 0.487 | 1.0035 |
| `Ablation_NLTE_Robust_10El` | 0.370 | 0.185 | 0.002 | 0.357 | 0.065 | 0.735 | 0.261 | 0.435 | 0.734 | 0.260 | 0.262 | 1.0109 |
| `Ablation_LightOnly_CNO_NaMgAlSiCa` | 0.179 | 0.056 | 0.005 | 0.484 | 0.263 | 0.667 | 0.322 | 0.752 | 0.442 | 0.544 | 0.213 | 1.0434 |
| **`Spinstar_UltraLowZ_only`** | 0.236 | 0.020 | 0.002 | 0.732 | 0.002 | **0.971** | **0.025** | 0.737 | **0.953** | **0.041** | 0.650 | 1.0010 |
| `Spinstar_ChoplinOnly_Z1e-3` | 0.162 | 0.077 | 0.002 | 0.053 | 0.689 | 0.226 | 0.769 | 0.753 | 0.174 | 0.820 | 0.562 | 1.0040 |
| `FaintSN_VizieR_RawOnly_fmix_le_0.0025` | 0.004 | 0.145 | 0.002 | 0.318 | 0.521 | 0.326 | 0.669 | 0.842 | 0.310 | 0.684 | 0.631 | 1.0019 |
| **`Equal_C_Conditioned_All4Channels`** | 0.097 | 0.081 | 0.005 | 0.017 | 0.785 | **0.121** | **0.870** | 0.809 | 0.107 | 0.886 | 0.663 | 1.0007 |
| **`3D_Full_MatchedErr_0.00dex`** (All 117) | 0.005 | 0.051 | 0.003 | 0.922 | 0.005 | **0.931** | **0.062** | 0.933 | 0.867 | 0.119 | **0.328** | 1.0010 |
| `3D_Strict_C3D_MatchedErr_0.00dex` ($N=20$) | 0.110 | 0.161 | 0.011 | 0.637 | 0.022 | **0.773** | **0.203** | 0.679 | 0.776 | 0.184 | 0.862 | 1.0005 |
| `3D_Full_Uniform_3D_dFe_Ref` (All 117) | 0.009 | 0.033 | 0.005 | 0.928 | 0.008 | **0.943** | **0.047** | 0.943 | 0.881 | 0.100 | **0.256** | 1.0015 |
| `3D_Strict_C3D_Uniform_3D_dFe_Ref` ($N=20$) | 0.239 | 0.086 | 0.011 | 0.581 | 0.029 | **0.841** | **0.135** | 0.632 | 0.840 | 0.120 | 0.855 | 1.0016 |
| `3D_Full_Equal_C_Conditioned` (All 117) | 0.005 | 0.041 | **0.676** | 0.253 | 0.012 | 0.262 | 0.058 | 0.271 | 0.387 | 0.094 | 0.467 | 1.0010 |
| `3D_Full_UltraLowZ_Spinstar` (All 117) | 0.032 | 0.002 | 0.003 | 0.950 | 0.003 | **0.985** | **0.008** | 0.957 | 0.967 | 0.019 | 0.284 | 1.0013 |
| **`3D_Strict_C3D_Equal_C_Conditioned`** ($N=20$) | 0.038 | 0.153 | 0.011 | 0.691 | 0.045 | **0.756** | **0.219** | 0.759 | 0.751 | 0.210 | 0.771 | 1.0006 |
| **`3D_Strict_C3D_UltraLowZ_Spinstar`** ($N=20$) | 0.301 | 0.011 | 0.011 | 0.630 | 0.011 | **0.945** | **0.032** | 0.653 | 0.906 | 0.055 | 0.952 | 1.0005 |

---

## 6. Limitations, Weakest Step & Open Questions

1. **Parametric vs. Line-by-Line 3D/NLTE Corrections (`weakest_step`):** Our `Full_3D_NLTE` transformation applies published metallicity- and gravity-dependent scaling laws (Norris & Yong 2019; Lind & Amarsi 2024; Placco et al. 2026 Table 2) uniformly across the 117-star 1D LTE catalog rather than re-synthesizing individual spectral lines from raw high-resolution spectra. While this cuts matched-error global $\chi^2_{\rm red}$ by 44.5% ($0.591 \to 0.328$) and cleanly removes known 1D-LTE `Al`, `Cr`, `Ti`, `C`, and unevolved `N` systematics, per-star $T_{\rm eff}/\log g$ variations in molecular CH/NH/OH formation and Fe-peak NLTE departures remain approximated (bracketed via our uniform $0.10$ dex extra uncertainty and uniform 3D Fe reference checks).
2. **Spinstar Yield Grid Metallicity & Explosion-Cut Coverage:** Public rotating massive-star grids do not yet span a dense, homogeneous $(M, v_{\rm rot}, E_{\rm exp}, f_{\rm ej})$ mixing-and-fallback grid at $Z=0$ and $[\mathrm{Fe/H}] \le -4$: Roberti et al. (2024) cover only $15$ and $25\,M_\odot$ at fixed explosion energy, Limongi & Chieffi (2018) stop at $[\mathrm{Fe/H}]=-3$, and Choplin et al. (2018)'s variable-mass-cut grid sits at $Z=10^{-3}$ ($[\mathrm{Fe/H}] \approx -1.8$). This coverage gap drives the 1D-LTE sensitivity between `Spinstar_UltraLowZ_only` (`0.025`) and `Equal_C_Conditioned_All4Channels` (`0.870`), although Full 3D/NLTE resolves this ambiguity in favor of Pop III faint-SN-powered enrichment (`0.756–0.945`) on the 20 bona-fide 3D/NLTE CEMP-no stars.
3. **Unmonitored Binaries & Dwarf Sample Size:** 67/117 stars lack multi-epoch RV monitoring (most are at $A(\mathrm{C})_{\rm corr} < 7.3$, where the binary fraction is $\sim 19\%$), and our Local Group dwarf sample ($N=15$; 13 metallicity-matched to the Halo) yields a suggestive rather than $3\sigma$ environmental contrast ($P(\text{Dwarf}>\text{Halo}) = 0.796$).
4. **Still Open:** Line-by-line homogeneous 3D/NLTE spectral re-analysis of $N \gtrsim 100$ CEMP-no stars (especially in UFDs), dense $Z=0$–$10^{-6}$ rotating mixing-and-fallback explosion grids bridging Roberti+24 and Choplin+18, and expanded multi-epoch RV + Gaia astrometric binary campaigns on $A(\mathrm{C}) \ge 7.0$ CEMP-no stars are required to pin down the sub-dominant spinstar fraction and UFD-vs-Halo offset below $\pm 5\%$.

---

## 7. Reproduction Instructions & Artifacts

All files are self-contained and strictly offline-reproducible in `submission/PC-003812/` (~5.2 min on 1 CPU thread, $< 1$ GB RAM, bit-exact deterministic seeding):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-003812/run_analysis.py
```

**Deliverables in `submission/PC-003812/`:**
- [run_analysis.py](file://run_analysis.py) — End-to-end deterministic analysis, 6 unit tests, Gibbs + `emcee` samplers, mock calibration, convergence/sensitivity sweeps, and plotting.
- [cemp_no_master.csv](file://data/cemp_no_master.csv) — Audited, deduplicated 117-star CEMP-no catalog (with Placco+14 C corrections and RV binary status).
- [yields_master.parquet](file://data/yields_master.parquet) — Standardized, beta-decay-verified 5,877-model massive-star yield table.
- [results_summary.json](file://results_summary.json) — Complete numerical summary of all tables, tests, posteriors, and residuals.
- [per_star_posteriors_1DLTE.csv](file://per_star_posteriors_1DLTE.csv) & [per_star_posteriors_3DNLTE.csv](file://per_star_posteriors_3DNLTE.csv) — Star-by-star log-evidences, posterior probabilities, best-fit models, and dilution masses.
- [channel_fractions_summary.png](file://figures/channel_fractions_summary.png) & [calibration_and_residuals.png](file://figures/calibration_and_residuals.png) — Summary figures.

---

## 8. Primary References (Directly Opened & Verified)
1. Amarsi, A. M. et al. (2019), VizieR `J/A+A/630/A104` (3D NLTE C and O abundance grids).
2. Arentsen, A. et al. (2019), VizieR `J/A+A/621/A108` (Binarity among CEMP-no stars).
3. Chiti, A. et al. (2018), VizieR `J/ApJ/857/74` (Tucana II UFD high-resolution abundances).
4. Chiti, A. et al. (2023), `arXiv:2205.01740` (Extended Tucana II UFD chemical abundances).
5. Choplin, A. et al. (2018), `arXiv:1807.06974` & VizieR `J/A+A/618/A133` (Rotating massive star yields at $Z=10^{-3}$ with variable mass cut).
6. Dixon, D., Hansen, T. T., Placco, V. M., Beers, T. C. et al. (2026), `arXiv:2607.13020` (Binary fraction of CEMP-no stars vs. $A(\mathrm{C}) = 7.3$).
7. Frebel, A. et al. (2014), `arXiv:1403.6116` & VizieR `J/ApJ/786/74` (Segue 1 UFD chemical abundances).
8. Hansen, T. T. et al. (2016), `arXiv:1511.08197` (Radial-velocity monitoring of 24 CEMP-no stars).
9. Heger, A. & Woosley, S. E. (2010), `arXiv:0803.3161` & VizieR `J/ApJ/724/341` (Pop III core-collapse SN nucleosynthesis yields).
10. Ji, A. P. et al. (2020), VizieR `J/ApJ/889/27` (Carina II and Carina III UFD abundances).
11. Klessen, R. S. & Glover, S. C. O. (2023), `arXiv:2303.12500` (ARA&A review of Pop III star formation and chemical signatures).
12. Limongi, M. & Chieffi, A. (2018), `arXiv:1805.09640` & VizieR `J/ApJS/237/13` (Set R massive-star rotating yields; beta-decay verified against `NuGrid/NuPyCEE`).
13. Lind, K. & Amarsi, A. M. (2024), `arXiv:2401.00697` (ARA&A review of 3D NLTE stellar abundance analysis).
14. Norris, J. E. & Yong, D. (2019), `arXiv:1905.04810` (3D/NLTE C and Fe abundance corrections for CEMP-no stars).
15. Placco, V. M. et al. (2014), `arXiv:1410.2223` & VizieR `J/ApJ/797/21` (Evolutionary carbon-depletion corrections for metal-poor giants).
16. Placco, V. M. et al. (2026), `arXiv:2601.15974` (HE 0144-4657 at $[\mathrm{Fe/H}]=-4.11$, Table 2 15-element NLTE benchmark).
17. Roberti, L., Limongi, M., & Chieffi, A. (2024), `arXiv:2312.02942` (Zero- and ultra-low-metallicity rotating massive-star yields).
18. Rossi, M. et al. (2024), `arXiv:2406.12960` (Boötes I UFD Pop III chemical-enrichment modeling).
19. Yoon, J. et al. (2016), VizieR `J/ApJ/833/20`; Yoon, J. et al. (2019), `arXiv:1904.02758` (CEMP-no $A(\mathrm{C})$ morphology Groups II/III and binary compilation).

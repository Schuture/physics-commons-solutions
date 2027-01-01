# Nucleosynthetic Origin of CEMP-no Stars (`PC-003812`)

## 1. Executive Summary & Scoped Findings

We perform a homogeneous, censored, hierarchical Bayesian 15-element abundance inference (`C, N, O, Na, Mg, Al, Si, Ca, Sc, Ti, Cr, Mn, Co, Ni, Zn`, plus `[Fe/H]` with exact analytical dilution-mass marginalization) across a forensically deduplicated catalog of **117 unique CEMP-no stars** ($[\mathrm{Fe/H}] \in [-5.66, -2.02]$, evolutionary-depletion-corrected $[\mathrm{C/Fe}]_{\rm corr} \ge +0.7$, median 12 detected elements / 13 total constraints per star: **81** extremely metal-poor [EMP] stars at $[\mathrm{Fe/H}] < -3.0$, **16** ultra-metal-poor [UMP] stars at $[\mathrm{Fe/H}] \le -4.0$, **100** Milky Way halo, **13** ultra-faint dwarf [UFD], **2** classical dSph, **2** Galactic bulge; **50** with radial-velocity [RV] binarity monitoring). We confront these observations with **5,877** standardized, beta-decay-verified theoretical massive-star yield models spanning four public nucleosynthesis libraries—Heger & Woosley (2010; $Z=0$, extended via exact same-mass mixing-and-fallback across $n_{\rm fej}=25$ ejection fractions), Roberti, Limongi & Chieffi (2024; $Z=0$, $[\mathrm{Fe/H}]=-5,-4$, rotating & non-rotating), Limongi & Chieffi (2018; Set R $[\mathrm{Fe/H}]=-3,-2$), and Choplin et al. (2018; $Z=10^{-3}$, rotating variable mass cut)—grouped into five purely progenitor-physics-defined channels (`FaintSN` [$6{,}865$], `Spinstar` [$1{,}146$], `NormalCCSN` [$2{,}705$], `Multi-FN` [$32{,}768$], and `Multi-SN` [$32{,}768$]) with zero asymmetric abundance pre-filtering.

Within the scope of this 117-star catalog, our four compiled yield libraries (including the same-mass HW10 mixing-and-fallback extension), and four explicitly sourced spectroscopic regimes—homogeneous `1D_LTE`, published C+Fe-only `3D_NLTE_CFe` (Norris & Yong 2019), Table-2-anchored `3D_CFe_T2_NLTE` (Norris & Yong 2019 C+Fe plus only the 8 atomic species tabulated in Placco et al. 2026 Table 2 for `HE 0144-4657`, rescaled across metallicity via our own parametric extrapolation), and a literature-extended 15-element sensitivity `3D_NLTE_LitExtended`—our analysis establishes six scoped quantitative conclusions:

1. **1D LTE Population Fractions, Prior Sensitivity, and a Sharp Mono-to-Multi Transition at $[\mathrm{Fe/H}] \approx -4.0$:**
   - Across all **117** VMP+EMP CEMP-no stars in the 1D LTE + Placco+14 baseline (`Sobol32768_MF25`, symmetric unconditioned physical priors), posterior median channel fractions are `FaintSN` $= 0.212$, `Spinstar` $= 0.080$, `NormalCCSN` $= 0.002$, `Multi-FN` $= 0.464$, and `Multi-SN` $= 0.231$, yielding exact joint-draw aggregated posteriors of **Faint-SN-powered (`FaintSN + Multi-FN`) $= 0.681$ [$68\%$ CI $0.601, 0.755$]**, **Spinstar-powered (`Spinstar + Multi-SN`) $= 0.315$ [$0.241, 0.395$]**, **`NormalCCSN` $= 0.002$**, and **Multi-enriched $= 0.701$ [$0.620, 0.773$]**. Across the **EMP ($[\mathrm{Fe/H}] < -3.0$, $N=81$)** sample, baseline Faint-SN-powered is **$0.554$ [$0.446, 0.654$]** vs. Spinstar-powered **$0.440$ [$0.339, 0.547$]** and Multi-enriched **$0.684$ [$0.592, 0.763$]** (strict $[\mathrm{Ba/Fe}] < 0$ EMP, $N=75$: Faint-SN-powered $= 0.562$, Spinstar-powered $= 0.431$, Multi-enriched $= 0.839$ [$0.766, 0.893$]). Because the 1D LTE EMP 68% CI already straddles $0.50$, the second Sobol seed gives $0.499$ ($0.499\text{--}0.555$ across five `Sobol32768` seeds; $0.509\text{--}0.539$ across two `Sobol65536` seeds; $0.516$ at `Sobol131072/MF35`), and physical/prior variants span $0.107\text{--}0.953$, 1D LTE EMP does **not** establish a prior-independent faint-SN majority.
   - Stratifying 1D LTE by metallicity reveals a sharp transition at $[\mathrm{Fe/H}] \approx -4.0$: at **$[\mathrm{Fe/H}] \le -4.0$ ($N=16$)**, **mono-enrichment dominates at $0.760$ [$0.627, 0.878$]** (`FaintSN` $= 0.470$, `Spinstar` $= 0.242$, `Multi` $= 0.240$ [$0.122, 0.373$]), recovering iconic UMP stars such as HE 1327-2326 ($p_{\rm FaintSN}=1.000$), HE 0107-5240 ($p_{\rm FaintSN}=0.946$), and HE 0144-4657 ($p_{\rm FaintSN}=1.000$) as single Pop III faint SNe. Above $[\mathrm{Fe/H}] = -4.0$, **multi-event enrichment takes over**: `Multi` jumps to **$0.877$ [$0.757, 0.951$]** in $[-4.0, -3.5]$ ($N=23$) and **$0.925$ [$0.856, 0.964$]** in $[-3.5, -3.0]$ ($N=46$). Continuous 5,000-step hierarchical multinomial-logistic regression ($\max\tau = 142.6$, $N_{\rm prod}/\tau = 24.5$) confirms strongly positive metallicity slopes relative to mono-`FaintSN` for `Multi-FN` ($b_{\rm FeH} = +3.660$ [$+2.756, +4.649$], $P(b>0) = 1.0000$) and `Multi-SN` ($b_{\rm FeH} = +1.361$ [$+0.673, +2.125$], $P(b>0) = 0.9791$).
2. **Host Environment Contrast (Local Group Dwarfs vs. Milky Way Halo):**
   - At matched metallicity ($[\mathrm{Fe/H}] \in [-3.95, -2.90]$), Local Group dwarf CEMP-no stars (UFD+dSph, $N=13$) show a higher Faint-SN-powered incidence (**$0.782$ [$0.520, 0.927$]**; UFD-only EMP $N=11$: **$0.800$ [$0.567, 0.931$]**) and lower Spinstar-powered incidence (**$0.181$ [$0.043, 0.449$]**; UFD-only EMP: **$0.152$ [$0.038, 0.395$]**) than metallicity-matched Halo stars ($N=60$: Faint-SN-powered $= 0.550$ [$0.437, 0.660$], Spinstar-powered $= 0.442$ [$0.332, 0.555$]). Given the modest dwarf sample ($N=13$), the matched-metallicity posterior contrast is suggestive rather than $3\sigma$ ($\Delta_{\rm Faint,Dw-Ha} = +0.218$ [$-0.047, +0.404$], $P(\text{Dwarf}>\text{Halo}) = 0.796$; $\Delta_{\rm Spin,Dw-Ha} = -0.243$ [$-0.425, +0.022$], $P(\text{Dwarf}<\text{Halo}) = 0.822$).
3. **Rotating Massive Stars Require Partial Fallback + Odd-Z (Na, Al) Signatures to Contribute:**
   - Element ablations isolate **Na and Al** (Ne–Na and Mg–Al hydrostatic H-burning) as the primary spinstar discriminant in 1D LTE: removing only Na and Al collapses `Spinstar_powered` from $0.315 \to 0.138$ (`FaintSN_powered` $\to 0.858$, median $\chi^2_{\rm red}$ drops $0.591 \to 0.487$).
   - Restricting the rotating-star library to genuine ultra-low-metallicity ($Z \le 10^{-4}$), fixed-energy models (Roberti+24 + LC18 $[\mathrm{Fe/H}]=-3$) without variable fallback cuts collapses 1D-LTE `Spinstar_powered` to **$0.025$** (`FaintSN_powered` $= 0.971$; EMP: `Spinstar_powered` $= 0.041$). Conversely, conditioning all four CEMP channels equally to $[\mathrm{C/Fe}]_{\rm ej} \ge +0.7$ while retaining Choplin+18's $Z=10^{-3}$ variable-mass-cut rotating+fallback models lifts 1D-LTE `Spinstar_powered` to $0.870$ (`Multi-SN` $= 0.785$), and `Spinstar_ChoplinOnly_Z1e-3` alone gives `0.769` (`EMP: 0.820`). Thus, in 1D LTE, rotating progenitors compete with Pop III faint SNe **only when rotation is coupled with fallback mass cuts** (as in Choplin+18).
4. **Impact of Explicitly Sourced 3D/NLTE Corrections—Cutting Matched-Error $\chi^2_{\rm red}$ by 40%, Separating Total Faint-SN Dominance from the Single-vs.-Two-Event Split:**
   - Applying only published C+Fe 3D/NLTE shifts (`3D_NLTE_CFe`, Norris & Yong 2019, shifting `N..Zn` by $-\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$) **degrades** global fit quality (`med_chi2red`: $0.591 \to 0.946$). Adding **only the 8 elements with explicit 1D NLTE entries in Placco et al. (2026) Table 2** (`3D_CFe_T2_NLTE`: `Na` $+0.04$, `Mg` $+0.26$, `Al` $+0.80$, `Si` $+0.09$, `Ca` $+0.35$, `Ti` $+0.07$, `Cr` $+0.92$, `Mn` $+0.85$ dex, rescaled from `HE 0144-4657` at $[\mathrm{Fe/H}]=-4.11$ via our own parametric extrapolation $f_Z$, leaving `N, O, Sc, Co, Ni, Zn` at $\Delta A(X)=0$) **cuts the matched-error median best $\chi^2_{\rm red}$ across all 117 stars by 40.1% ($0.591 \to 0.354$ at identical `nlte_extra_sig = 0.00` dex)**—and to $0.316$ with a uniform $0.10$ dex NLTE systematic budget ($0.300$ under uniform 3D Fe reference, $0.377$ with unscaled $f_Z=1$)—by removing systematic 1D-LTE residuals in `Cr` ($-0.289 \to -0.063$ dex, RMS $0.324 \to 0.176$), `Al` ($-0.245 \to -0.041$ dex, RMS $0.379 \to 0.170$), `Ti` ($+0.269 \to +0.129$ dex, RMS $0.317 \to 0.220$), `C` ($+0.236 \to -0.094$ dex, RMS $0.470 \to 0.282$), `Mg` (RMS $0.303 \to 0.226$), `Na` (RMS $0.370 \to 0.302$), and unevolved natal `N` ($n=18$: RMS $1.126 \to 0.734$; $0.585$ in `3D_NLTE_LitExtended`).
   - Under Norris & Yong (2019) C+Fe corrections, **97 / 117 (82.9%)** of 1D-LTE CEMP-no stars drop below $[\mathrm{C/Fe}]_{\rm 3D} = +0.7$ (to median $[\mathrm{C/Fe}]_{\rm 3D} = +0.14$). Their joint abundances under `3D_CFe_T2_NLTE` (`[C/Fe]=+0.14`, `[Mg/Fe]=+0.35`, `[Na/Fe]=0.00`, `[Al/Fe]=-0.33`, `[N/Fe]=+0.74`) remain elevated above pure non-rotating normal CCSN yields (`C=-0.19, Mg=-0.17, Na=-0.74, Al=-0.67, N=-3.50`), so under symmetric unconditioned physical priors they map onto diluted two-event **`Multi-FN` $= 0.937$** (`NormalCCSN` $= 0.006$); when all four CEMP channels are strictly restricted to $[\mathrm{C/Fe}]_{\rm ej} \ge +0.7$ (`3D_T2_Equal_C_Conditioned`), `NormalCCSN` absorbs $0.698$ of the full 117-star sample.
   - Across the **$N = 20$ stars that retain $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.7$** (all 20 are Milky Way Halo stars, since none of the 15 Local Group dwarfs retain $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.7$; 6/20 are RV-confirmed binaries and 10/20 have $A(\mathrm{C})_{\rm 1D} \ge 7.3$), **Pop III faint-SN-powered enrichment (`FaintSN + Multi-FN`) is favoured across all 27 tested single and combined prior, IMF, error, scaling, Fe-reference, C-conditioning, and spinstar-library variants under `3D_CFe_T2_NLTE` whenever same-mass HW10 mixing-and-fallback yields are included**, with explicit caveats on combined priors under C+Fe-only or literature-extended shifts, on omitting mixing-and-fallback, and on the single-vs.-two-event split:
     1. *Broadened sensitivity ranges across regimes, single-switch vs. combined adversarial priors, and mixing-and-fallback:* Under `3D_CFe_T2_NLTE`, the baseline is **$0.792$ [$0.674, 0.887$]** (`NormalCCSN` $= 0.011$), spanning **$0.636\text{--}0.931$** across all 27 full-20-star variants with HW10 mixing-and-fallback—including Choplin-only spinstars ($0.756$ [$0.637, 0.854$]), Choplin-only + equal C-conditioning ($0.749$ [$0.625, 0.850$]), Salpeter IMF ($0.787$ [$0.665, 0.882$]), stacked `ChoplinOnly + Salpeter` ($0.713$ [$0.591, 0.824$]), `ChoplinOnly + Salpeter + EqualC` ($0.678$ [$0.549, 0.795$]), `ChoplinOnly + Salpeter + UnconstrDil` ($0.636$ [$0.520, 0.744$]), equal C-conditioning ($0.760$), matched error ($0.779$), uniform 3D Fe reference ($0.841$), all-atomic 1D Fe reference ($0.751$), unscaled $f_Z=1$ ($0.839$), dwarf Mn $+0.40$ ($0.821$), unconstrained dilution ($0.638$ [$0.517, 0.749$]), and ultra-low-$Z$ spinstars ($0.931$). Under the literature-extended 15-element sensitivity (`3D_NLTE_LitExtended`), the baseline is **$0.745$ [$0.631, 0.838$]** (single-switch range **$0.681\text{--}0.945$** across 8 variants: Choplin-only $0.681$, Salpeter $0.687$, equal C-conditioning $0.690$, UV OH $-0.50$ $0.749$; stacked `ChoplinOnly + Salpeter` $+ \text{EqualC/UnconstrDil}$ reaches parity at **$0.491\text{--}0.550$**, full 11-variant range $0.491\text{--}0.945$). Under published C+Fe shifts alone (`3D_NLTE_CFe`, zero author extrapolation), the baseline is **$0.754$ [$0.621, 0.869$]** (single-switch range **$0.576\text{--}0.943$** across 19 variants: Choplin-only $0.589$ [$0.457, 0.719$], Choplin-only + equal C-conditioning $0.576$ [$0.448, 0.706$], Salpeter IMF $0.654$ [$0.519, 0.779$]), **while stacking `ChoplinOnly + Salpeter` ($0.499$ [$0.378, 0.626$]) plus `UnconstrDil` ($0.473$) or `EqualC` ($0.416$ [$0.299, 0.544$]) removes the faint-SN majority** (full 22-variant range **$0.416\text{--}0.943$**). Excluding RV binaries ($N=14$) or high-carbon $A(\mathrm{C})_{\rm 1D} \ge 7.3$ binary candidates ($N=10$) strengthens faint-SN-powered support (`3D_CFe_T2_NLTE` $0.842$, Choplin-only $0.828$; `3D_NLTE_CFe` Choplin-only at $A(\mathrm{C})_{\rm 1D}<7.3$ rises to $0.703$ [$0.531, 0.849$]); substituting Lind et al. (2011) negative Na I D-line NLTE shifts ($-0.20 / -0.35$ dex) for Table 2's weak-line $+0.04$ dex raises `3D_CFe_T2_NLTE` `FaintSN_powered` further to $0.876 / 0.897$ (showing Table 2's `+0.04` Na shift is conservative for faint-SN dominance); varying the 3D carbon cut across $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.5\text{ to }+1.0$ ($N=33\text{ to }17$) keeps `FaintSN_powered` in $0.735\text{--}0.863$ (`3D_CFe_T2_NLTE`) and $0.685\text{--}0.796$ (`3D_NLTE_CFe`); and leave-one-star-out jackknifing confirms no single star drives the result (`3D_CFe_T2_NLTE` $0.759\text{--}0.867$; `3D_NLTE_CFe` $0.724\text{--}0.836$). Finally, **removing our same-mass HW10 mixing-and-fallback extension** (`FaintSN_VizieR_RawOnly_noMF`, $f_{\rm mix} \le 0.00251$) collapses 20-star `FaintSN_powered` to $0.179$ (`3D_CFe_T2_NLTE`), $0.258$ (`3D_NLTE_LitExtended`), and $0.034$ (`3D_NLTE_CFe`), with degraded $\chi^2_{\rm red}$ in all three regimes.
     2. *Single-faint-SN vs. two-event split is shift-sensitive:* Under `3D_CFe_T2_NLTE` (Table 2 shifts only), single `FaintSN` is **$0.419$** and `Multi-FN` is **$0.351$** (`Multi_enriched` $= 0.398$ [$0.238, 0.561$], `Mono_enriched` $= 0.602$). By contrast, `3D_NLTE_CFe` gives `FaintSN` $= 0.286$ / `Multi-FN` $= 0.446$ (`Multi` $= 0.610$), and `3D_NLTE_LitExtended` (adding published N, O, Sc, Co, Ni, Zn shifts) gives `FaintSN` $= 0.097$ / `Multi-FN` $= 0.618$ (`Multi` $= 0.685$). Single-element perturbations onto `3D_CFe_T2_NLTE` (§5.4) show that `Co`, `N`, `Sc`, `Ni`, and `O` act cumulatively to drive this mono-to-multi shift while keeping total `FaintSN_powered` within $0.708\text{--}0.810$. Thus, the single-vs.-two-event split among the 20 bona-fide 3D/NLTE CEMP-no stars remains sensitive to non-Table-2 corrections for N, O, Co, and Ni.
5. **Binary Mass-Transfer Pollution Mimics Mono-Spinstar Signatures at High Carbon ($A(\mathrm{C})_{\rm corr} \ge 7.3$):**
   - Cross-matching RV monitoring catalogs (Dixon et al. 2026; Arentsen et al. 2019; Hansen et al. 2016; Yoon et al. 2016) identifies 50 monitored stars (38 Single, 12 Binary) and independently reproduces Dixon+26's carbon-dependent binary fraction ($4/8 = 50.0\%$ at $A(\mathrm{C})_{\rm corr} \ge 7.3$ vs. $8/42 = 19.0\%$ at $A(\mathrm{C})_{\rm corr} < 7.3$).
   - RV binaries and high-carbon ($A(\mathrm{C})_{\rm corr} \ge 7.3$, $N=12$) stars display systematically worse core-collapse SN fits (median $\chi^2_{\rm red} = 0.935$ for binaries and $1.106$ with $16.7\%$ poor fits $\chi^2_{\rm red} > 2$ at $A(\mathrm{C}) \ge 7.3$, vs. $0.582$ for singles and $0.578$ at $A(\mathrm{C}) < 7.3$), strongly elevated `[C/Mg]` ($+1.905$ vs. $+0.540$) and `[N/Fe]` ($+2.17$ in binaries vs. $+1.24$ in singles), and a $4.6\text{--}6.2\times$ surge in inferred mono-`Spinstar` fraction (`Single` $0.037 \to$ `Binary` $0.170$; $A(\mathrm{C})<7.3$ $0.050 \to A(\mathrm{C})\ge 7.3$ $0.309$). Removing unmonitored high-$A(\mathrm{C})$ binary pollutants is therefore essential to avoid inflating apparent spinstar enrichment via metal-poor AGB CNO/Ne–Na/Mg–Al mass transfer.
6. **Zero-Bias Identifiability Calibration and Full +1-Step Numerical Verification:**
   - Exact generator-matched synthetic injection-recovery across 400 + 80 mock stars achieves $83.8\%$ (`FaintSN`), $93.8\%$ (`Spinstar`), and $66.2\%$ (`NormalCCSN`) star-level MAP accuracy, recovers an imbalanced 200-star population mixture accurately (`FaintSN_powered`: true $0.65 \to 0.669$ [$0.610, 0.729$]; `Multi`: true $0.45 \to 0.388$ [$0.323, 0.454$], showing Occam's razor slightly *favors* mono-enrichment on mocks), and recovers $96.9\%$ (`MAP` $76.3\%$) on 80 true single `FaintSN` stars restricted strictly to $0.7 \le [\mathrm{C/Fe}] \le 1.5$.
   - All numerical discretizations are verified one step beyond baseline: dilution quadrature (`N=21->41->81`, $O(h^2)$ max diff $3.3\times 10^{-4}$), 3D scrambled Sobol QMC + mixing-and-fallback grid (`8192/MF12 -> 16384/MF15 -> 32768/MF25 [5 seeds: All F_tot 0.625-0.678, EMP F_tot 0.499-0.555] -> 65536/MF35 [2 seeds: All F_tot 0.630-0.652, EMP F_tot 0.509-0.539] -> 131072/MF35 [All 0.635, EMP 0.516]`), Gibbs chain length (`1500 -> 4000 -> 10000 BEYOND`: identical to $\le 0.005$, $\max \hat{R} = 1.0011$), independent `emcee` cross-check ($\max |\Delta \pi| = 0.00487$), logistic MCMC (`5000` steps, $\max\tau = 142.6$ [1D] / $140.1$ [3D+T2], $N_{\rm prod}/\tau \ge 24.5$), mixing-ratio bounds ($\eta \in [0.10, 0.90] \to [0.05, 0.95] \to [0.02, 0.98]$), and a 7th unit test verifying verbatim Placco+26 Table 2 anchor shifts at $[\mathrm{Fe/H}] = -4.11$ ($\max\text{err} = 2.2\times 10^{-16}$).

---

## 2. Curated Observational Catalog & Data Forensics

### 2.1 Multi-Catalog Compilation, Deduplication & Declination-Sign Audit
Our offline catalog ([cemp_no_master.csv](file://data/cemp_no_master.csv)) combines high-resolution 1D LTE spectroscopic abundances on a uniform solar scale ($A(\mathrm{C})_\odot=8.43$, $A(\mathrm{N})_\odot=7.83$, $A(\mathrm{O})_\odot=8.69$, $A(\mathrm{Na})_\odot=6.24$, $A(\mathrm{Mg})_\odot=7.60$, $A(\mathrm{Al})_\odot=6.45$, $A(\mathrm{Si})_\odot=7.51$, $A(\mathrm{Ca})_\odot=6.34$, $A(\mathrm{Sc})_\odot=3.15$, $A(\mathrm{Ti})_\odot=4.95$, $A(\mathrm{Cr})_\odot=5.64$, $A(\mathrm{Mn})_\odot=5.43$, $A(\mathrm{Fe})_\odot=7.50$, $A(\mathrm{Co})_\odot=4.99$, $A(\mathrm{Ni})_\odot=6.22$, $A(\mathrm{Zn})_\odot=4.56$; Asplund et al. 2009 scale as adopted in JINAbase/Roberti+24/Placco+26) from six audited public sources:

1. **JINAbase 2021** (`JINAbase_2021.csv`, excluding `(3D)` duplicate rows to preserve pure 1D LTE homogeneity): 102 unique stars (Halo, Bulge, Boo I, UMa II, Draco, Sculptor).
2. **SAGA UMP Curated Catalog (March 2026)** (`SAGA_MW_UMP_curated_Mar2026_corrected.csv`): 4 unique ultra-metal-poor additions (`J2217+2104`, `GDR3 4795913112968206720`, `BPS CS 30324-0063`, `J0815+4729`).
3. **Placco et al. (2026, `arXiv:2601.15974` Table 2)**: `HE 0144-4657` ($[\mathrm{Fe/H}]=-4.11$, 15 elements + Table 2 1D NLTE benchmark).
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
| **Choplin et al. (2018)** (`J/A+A/618/A133`) | $Z=10^{-3}$ | $10\text{--}150$ | $v/v_{\rm crit}=0, 0.4, 0.7$; variable fallback mass cut `Mcut` | 2,100 (1,100 rot) | `Spinstar` (full vs. `UltraLowZ` / `ChoplinOnly` tests) |

**Beta-Decay Verification:** Because VizieR `J/ApJS/237/13` (Limongi & Chieffi 2018 Table 8) tabulates undecayed explosive isotopes (e.g., $^{56}\mathrm{Ni}$, $^{52}\mathrm{Fe}$, $^{55}\mathrm{Co}$, $^{44}\mathrm{Ti}$, $^{48}\mathrm{Cr}$, $^{59}\mathrm{Cu}$), we applied exact radioactive decay chains and independently cross-checked our decayed $15\,M_\odot$, $[\mathrm{Fe/H}]=-3$, $v_{\rm rot}=300\,\mathrm{km\,s^{-1}}$ model against the official `NuGrid/NuPyCEE` decayed yield table (`agb_and_massive_stars_K10_LC18_R300.txt`), confirming relative agreement $\le 0.03\%$ across all 16 elements (e.g., $Y_{\rm Fe} = 0.109724\,M_\odot$ vs. $0.109726\,M_\odot$).

**Exact Same-Mass Mixing-and-Fallback Extension of HW10:** VizieR `J/ApJ/724/341` truncates at small mixing ($f_{\rm mix} \le 0.00251$), omitting intermediate single-star Rayleigh–Taylor mixing-and-fallback ejecta ($[\mathrm{C/Fe}] \sim +0.7\text{--}+2.5$). For each of the 91 Pop III masses in HW10 `S4` that undergo fallback ($Y_{\rm Fe} < 0.01\,M_\odot$ at low energy) and explode normally ($Y_{\rm Fe} > 0.01\,M_\odot$) at higher energy $E_{\rm hi}$, we construct exact same-mass mixing-and-fallback yields:
$$Y_{\rm MF}(M; E_{\rm hi}, f_{\rm ej}) = Y_{\rm outer}(M, E_{\rm fb}) + f_{\rm ej}\,\max\!\bigl(0,\, Y_{\rm full}(M, E_{\rm hi}) - Y_{\rm outer}(M, E_{\rm fb})\bigr),$$
over $n_{\rm fej}=25$ log-spaced ejection fractions $f_{\rm ej} \in [10^{-4}, 0.50]$ (tested across $n_{\rm fej}=12 \to 15 \to 25 \to 35$; raw VizieR-only tested explicitly as `FaintSN_VizieR_RawOnly_fmix_le_0.0025` / `FaintSN_VizieR_RawOnly_noMF` in both 1D LTE and all three 3D/NLTE regimes).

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
where $\sigma_{s,j}^2 = \sigma_{{\rm obs},j}^2 + \sigma_{\rm extra}^2 + \sigma_{\rm mod}^2$ ($\sigma_{\rm obs} = 0.12\text{--}0.20$ dex audited against Chiti+18, Ji+20, Chiti+23, Placco+26 Table 2; baseline $\sigma_{\rm mod} = 0.25$ dex, swept across $0.15\text{--}0.35$ dex; $\sigma_{\rm extra} = 0.10$ dex applied uniformly across all elements `C..Zn` and `Fe` in baseline `3D_CFe_T2_NLTE` and `3D_NLTE_LitExtended`, with exact matched-error $\sigma_{\rm extra} = 0.00$ dex reported alongside), and $\Phi$ is the exact normal CDF (`scipy.special.log_ndtr`). Marginalizing over the physical minihalo dilution mass $d = \log_{10}(M_{\rm H,dil}/M_\odot) \sim \mathrm{Uniform}(d_{\rm lo}, d_{\rm hi})$ (baseline $[2.5, 6.5]$; swept over $[3.0, 6.0]$, $[2.0, 7.0]$, and unconstrained) yields a **closed-form analytical integral** (numerically stabilized via `log_ndtr` + `expm1`):
$$\ln I_{\rm dil}(m, s) = \ln\!\left[\Phi\!\left(\frac{d_{\rm hi} - d^\star}{\sigma_{\rm Fe}}\right) - \Phi\!\left(\frac{d_{\rm lo} - d^\star}{\sigma_{\rm Fe}}\right)\right] - \ln(d_{\rm hi} - d_{\rm lo}), \qquad d^\star \equiv \mu_{\mathrm{Fe},0,m} - [\mathrm{Fe/H}]_s.$$
Channel marginal evidences are $\ln Z_{s,k} = \ln\sum_{m \in k} w_{k,m}\exp(\ln\mathcal{L}_{s,m} + \ln I_{{\rm dil},m,s})$.

Population channel fractions $\boldsymbol{\pi} = (\pi_1, \dots, \pi_5)$ for any stratum $\mathcal{S}$ are inferred from the exact hierarchical Dirichlet–Categorical posterior $P(\boldsymbol{\pi} \mid \{D_s\}_{s\in\mathcal{S}}) \propto \mathrm{Dir}(\boldsymbol{\pi} \mid \alpha_0)\prod_{s\in\mathcal{S}} \sum_{k=1}^5 \pi_k Z_{s,k}$ ($\alpha_0 = 0.5$ Jeffreys baseline; sensitivity at $0.1, 1.0$) via an exact 4-chain data-augmentation Gibbs sampler (4,000 steps, 1,000 burn-in; split-chain $\hat{R} \le 1.0079$ across all 1D and 3D+T2 strata). Continuous trends $\boldsymbol{\pi}([\mathrm{Fe/H}], \mathrm{Env})$ are modeled with a 12-parameter hierarchical multinomial-logistic `emcee` MCMC ($\mathrm{logit}_k(s) = a_k + b_k([\mathrm{Fe/H}]_s + 3.5) + c_k\,\mathbb{I}_{\rm dwarf}(s)$, reference channel `FaintSN`, 32 walkers $\times$ 5,000 steps, 1,500 burn-in, deterministic RNG seeding; $\max\tau = 142.6$ [1D] and $140.1$ [3D+T2], $N_{\rm prod}/\tau \ge 24.5$).

### 3.4 Explicitly Sourced 3D / NLTE Spectroscopic Regimes & Provenance Audit
We evaluate four spectroscopic regimes uniformly across all 117 stars, clearly separating published formulas from our own parametric metallicity extrapolations:

1. **`1D_LTE`:** Homogeneous 1D LTE abundances + Placco+14 evolutionary C depletion.
2. **`3D_NLTE_CFe` (strictly published C & Fe only; zero author extrapolation):** Applies the published Norris & Yong (2019, `arXiv:1905.04810`, §§3.1–3.2, 3.3.2, 4.1) corrections for CH carbon ($\Delta A(\mathrm{C})_{\rm 3D-1D,LTE} = 0.087 + 0.170[\mathrm{Fe/H}]_{\rm 1D}$, adopted conservatively as $\Delta A(\mathrm{C})_{\rm 3D,NLTE}$) and Fe I ($\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE} = 0.133 - 0.011[\mathrm{Fe/H}]_{\rm 1D} + 0.019[\mathrm{Fe/H}]_{\rm 1D}^2$), while setting $\Delta A(X) = 0$ for all other elements `N..Zn` (shifting `[N/Fe]..[Zn/Fe]` consistently by $-\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$).
3. **`3D_CFe_T2_NLTE` (primary multi-element NLTE regime — Norris & Yong 2019 C & Fe + Placco et al. 2026 Table 2 only):** Retains the Norris & Yong (2019) C and Fe equations and adds **only** the **8 atomic species that have explicit 1D NLTE entries in Table 2 of Placco et al. (2026, `arXiv:2601.15974`)** for the single giant `HE 0144-4657` ($T_{\rm eff}=5099\,\mathrm{K}$, $\log g=1.89$, $[\mathrm{Fe/H}]=-4.11$): `Na I` ($+0.04$), `Mg I` ($+0.26$), `Al I` ($+0.80$), `Si I` ($+0.09$), `Ca I` ($+0.35$), `Ti II` ($+0.07$), `Cr I` ($+0.92$), and `Mn I` ($+0.85$). The **6 elements with no NLTE entry (`\nodata`) in Placco+26 Table 2 (`N, O, Sc, Co, Ni, Zn`) are set strictly to $\Delta A(X) = 0$** (shifted only by $-\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$).
   - **Author's own parametric metallicity extrapolation:** Because Table 2 of Placco et al. (2026) provides 1D NLTE shifts for a *single* star at $[\mathrm{Fe/H}]=-4.11$ rather than a metallicity relation, we rescale those 8 anchor values across our $[\mathrm{Fe/H}] \in [-5.66, -2.02]$ sample via our own linear taper $f_Z = \mathrm{clip}((-[\mathrm{Fe/H}]_{\rm 1D} - 1.5)/2.61, 0, 1.25)$, which equals $1.0$ at $[\mathrm{Fe/H}]=-4.11$ and tapers linearly to $0$ at $[\mathrm{Fe/H}]=-1.5$. We explicitly test removing this extrapolation via a constant unscaled variant (`3D_T2_Unscaled_fZ1`, $f_Z \equiv 1.0$) and test adopting a dwarf Mn I shift ($+0.40$ dex for $\log g \ge 3.0$, Bergemann et al. 2019 / Lind & Amarsi 2024 §3.3.4) via `Mn_Dwarf0.40`.
   - **Fe reference:** By default, the 8 1D-NLTE Table 2 elements are referenced to Norris & Yong (2019) 1D NLTE Fe ($\Delta[\mathrm{Fe/H}]_{\rm 1D,NLTE} = 0.013 - 0.011[\mathrm{Fe/H}]_{\rm 1D} + 0.019[\mathrm{Fe/H}]_{\rm 1D}^2$, which gives $+0.38$ dex at $[\mathrm{Fe/H}]=-4.11$, matching Placco+26 Table 2's $+0.39$ dex for Fe I), while C and the 6 uncorrected elements are referenced to 3D NLTE Fe ($\Delta[\mathrm{Fe/H}]_{\rm 3D,NLTE}$). We explicitly test referencing all 15 elements uniformly to 3D NLTE Fe (`Uniform_3D_dFe_Ref`), referencing all 12 atomic elements (`Na..Zn`) to 1D NLTE Fe (`AllAtomic_1D_dFe_Ref`), and matched error bars (`nlte_extra_sig = 0.00` dex) vs. a uniform $+0.10$ dex NLTE systematic budget.
4. **`3D_NLTE_LitExtended` (checkable primary-literature sensitivity):** Extends `3D_CFe_T2_NLTE` (with dwarf Mn $+0.40$) by adding directly checked primary-literature estimates for the 6 elements absent from Placco+26 Table 2, each anchored at its source paper's metallicity via our own parametric taper ($f_{Z,-3} = \mathrm{clip}((-[\mathrm{Fe/H}]_{\rm 1D}-1.5)/1.5, 0, 1.33)$ for $[\mathrm{Fe/H}]=-3$ studies; $f_{Z,-2.5} = \mathrm{clip}((-[\mathrm{Fe/H}]_{\rm 1D}-1.0)/1.5, 0, 1.0)$ capped at $1.0$ so $[\mathrm{Fe/H}]\approx -2.5$ grids are not extrapolated upward to UMP metallicities); we also test substituting UV OH ($-0.50\,f_{Z,-3}$, Dobrovolskas+13) for atomic O I (`O_as_OH_-0.50`).

**Complete Per-Element Provenance Table:**

| Element | `3D_NLTE_CFe` | `3D_CFe_T2_NLTE` (Primary) | `3D_NLTE_LitExtended` (Sensitivity) | Checkable Primary Source & Notes |
| :--- | :--- | :--- | :--- | :--- |
| **Fe** | $\Delta_{\rm 3D,NLTE}([\mathrm{Fe/H}])$ | $\Delta_{\rm 3D,NLTE}$ ($\Delta_{\rm 1D,NLTE}$ for T2 ratios) | Same | Norris & Yong (2019, `1905.04810`, §§3.1–3.2); $\Delta_{\rm 1D,NLTE}(-4.11)=+0.38$ matches Placco+26 Table 2 Fe I ($+0.39$) |
| **C** | $0.087 + 0.170[\mathrm{Fe/H}]$ | Same | Same | Norris & Yong (2019, §§3.1, 3.3.2, 4.1; CH G-band 3D–1D LTE adopted conservatively as 3D NLTE) |
| **Na** | $0$ | $+0.04\,f_Z$ | $+0.04\,f_Z$ | Placco et al. (2026, `2601.15974`, Table 2; HE 0144-4657 Na I via Lind+11 / INSPECT at $[\mathrm{Fe/H}]=-4.0$) |
| **Mg** | $0$ | $+0.26\,f_Z$ | $+0.26\,f_Z$ | Placco et al. (2026, Table 2; Mg I via Bergemann+15 / MPIA NLTE) |
| **Al** | $0$ | $+0.80\,f_Z$ | $+0.80\,f_Z$ | Placco et al. (2026, Table 2; Al I via Nordlander & Lind 2017) |
| **Si** | $0$ | $+0.09\,f_Z$ | $+0.09\,f_Z$ | Placco et al. (2026, Table 2; Si I via Bergemann+13 / MPIA NLTE) |
| **Ca** | $0$ | $+0.35\,f_Z$ | $+0.35\,f_Z$ | Placco et al. (2026, Table 2; Ca I via Mashonkina+07 / MPIA NLTE) |
| **Ti** | $0$ | $+0.07\,f_Z$ | $+0.07\,f_Z$ | Placco et al. (2026, Table 2; Ti II via Bergemann 2011 / MPIA NLTE) |
| **Cr** | $0$ | $+0.92\,f_Z$ | $+0.92\,f_Z$ | Placco et al. (2026, Table 2; Cr I via Bergemann & Cescutti 2010 / MPIA NLTE) |
| **Mn** | $0$ | $+0.85\,f_Z$ (dwarf $+0.40$ tested) | $+0.85\,(\log g<3) / +0.40\,(\ge 3)\,f_Z$ | Giants: Placco+26 Table 2 (Bergemann+19 / MPIA); Dwarfs: Bergemann+19 (`1905.05200`) / Lind & Amarsi (2024, `2401.00697`, §3.3.4) |
| **N** | $0$ | **$0$** (`\nodata` in Table 2) | $-0.50\,f_{Z,-3}$ | Dobrovolskas et al. (2013, `1310.7791`, §4.3: NH 336 nm 3D–1D $\approx -0.5$ dex at $[\mathrm{M/H}]=-3.0$, $5020/2.5$; Collet+07 give $\approx -1.0$) |
| **O** | $0$ | **$0$** (`\nodata` in Table 2) | $-0.20\,f_{Z,-3}$ | Lind & Amarsi (2024, §3.3.2) / Amarsi et al. (2019, `J/A+A/630/A104`, O I 7774 $\approx -0.15\text{ to }-0.20$ at $[\mathrm{Fe/H}]\sim -3$; UV OH reaches $-0.5\text{ to }-0.7$ per Dobrovolskas+13, catalog mixes O I/OH) |
| **Sc** | $0$ | **$0$** (`\nodata` in Table 2) | $+0.16\,f_{Z,-2.5}$ | Zhao et al. (2016, `1610.00193`, Table 3: Sc II 1D NLTE $+0.15\text{ to }+0.17$ dex at $[\mathrm{Fe/H}]=-2.44\text{ to }-2.62$) |
| **Co** | $0$ | **$0$** (`\nodata` in Table 2) | $+0.88\,(\log g<3) / +0.70\,(\ge 3)\,f_{Z,-3}$ | Bergemann, Pickering & Gehren (2010, `0909.2178`, Table 4: optical Co I $+0.82\text{ to }+0.92$ [giant $4800/1.8/-3.3$] and $+0.66\text{ to }+0.75$ [dwarfs $-3.0$]) |
| **Ni** | $0$ | **$0$** (`\nodata` in Table 2) | $+0.30\,f_{Z,-2.5}$ | Eitner et al. (2023, `2206.10258`, §2.2 & Fig. 2: optical Ni I NLTE reaches $+0.3$ dex at $[\mathrm{Fe/H}] \lesssim -2$) |
| **Zn** | $0$ | **$0$** (`\nodata` in Table 2) | $+0.15\,f_{Z,-2.5}$ | Sitnova et al. (2022, `2205.05819`, Table 2 & §6: Zn I 4722/4810 Å $+0.13\text{ to }+0.16$ dex in HD 122563/140283/84937 at $-2.1\text{ to }-2.6$) |

### 3.5 Built-In Physics, Quadrature, Anchor & Independent Sampler Unit Tests
All seven built-in verification assertions inside `run_analysis.py` pass automatically on every run:

| # | Verification Check | Result | Target / Tolerance |
| :-: | :--- | :--- | :--- |
| 1 | `LC18` $15\,M_\odot$, $[\mathrm{Fe/H}]=-3$, $v=300$ $^{56}\mathrm{Ni}\to^{56}\mathrm{Fe}$ decay | $Y_{\rm Fe} = 0.109724\,M_\odot$ | NuPyCEE $0.109726\,M_\odot$ ($< 0.03\%$) |
| 2 | Exact yield-to-$[\mathrm{Fe/H}]$ dilution inversion | $|\Delta[\mathrm{Fe/H}]| = 0.0$ | $< 10^{-12}$ |
| 3 | Censored upper-limit log-CDF asymptotic limits | $\ln\Phi(+10)=-7.62\times 10^{-24}$; $\ln\Phi(-5)=-15.065$ | $0$ / $< -14.0$ |
| 4 | RGB $80\%$ $\mathrm{C}\to\mathrm{N}$ conversion $[(\mathrm{C}+\mathrm{N})/\mathrm{Fe}]$ invariance | $|\Delta[(\mathrm{C}+\mathrm{N})/\mathrm{Fe}]| = 0.0$ | $< 10^{-12}$ |
| 5 | Analytical vs. midpoint dilution quadrature ($N_{\rm quad} = 21 \to 41 \to 81$) | $\max|\Delta\ln Z| = 0.005064 \to 0.001298 \to 0.000331$ | Exact $O(h^2)$ ($3.90\times$, $3.92\times$), $< 10^{-3}$ |
| 6 | Independent sampler cross-check (Gibbs vs. `emcee` softmax, $N=117$) | $\max_k |\pi_{\rm Gibbs} - \pi_{\rm emcee}| = 0.00487$ | $< 0.015$ |
| 7 | Verbatim Placco+26 Table 2 anchor check on `HE0144-4657` ($[\mathrm{Fe/H}]=-4.11$, $f_Z=1$) | $\max|\Delta_{\rm applied} - \Delta_{\rm T2}| = 2.22\times 10^{-16}$ | $< 10^{-12}$ |

---

## 4. Main Quantitative Results

![Hierarchical CEMP-no channel fractions across metallicity, host environment, binary status, and 3D/NLTE spectroscopic regimes](figures/channel_fractions_summary.png)
*Figure 1: Posterior mean channel fractions (summing to $1.000$) across metallicity bins (left), metallicity-matched host environments and RV binary statuses (center), and 1D LTE vs. the three checkable 3D/NLTE regimes (`3D_NLTE_CFe`, `3D_CFe_T2_NLTE`, and `3D_NLTE_LitExtended`; right), illustrating both the high faint-SN-powered total and the single-vs.-two-event shift across the 20-star subset.*

### 4.1 Population Channel Fractions vs. Metallicity, Environment, Binarity & 3D/NLTE
Table 1 reports posterior median 5-channel fractions and exact joint-draw aggregated posteriors (`FaintSN_powered = FaintSN + Multi-FN`, `Spinstar_powered = Spinstar + Multi-SN`, `Multi = Multi-FN + Multi-SN`, with $16\text{--}84\%$ credible intervals) across all 33 physical strata (`Sobol32768_MF25` baseline):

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
| **`3D_T2_All_fixed1D`** | 117 | 0.037 | 0.043 | 0.004 | 0.892 | 0.008 | **0.934** [0.898, 0.960] | **0.057** [0.034, 0.090] | **0.906** [0.868, 0.937] | 1.0024 |
| **`3D_T2_strict_C3D_ge_0.7`** | 20 | **0.419** | 0.139 | 0.011 | **0.351** | 0.024 | **0.792** [0.674, 0.887] | **0.184** [0.092, 0.300] | **0.398** [0.238, 0.561] | 1.0010 |
| `3D_T2_dropped_C3D_lt_0.7` | 97 | 0.003 | 0.029 | 0.006 | 0.937 | 0.008 | 0.945 [0.904, 0.970] | 0.044 [0.022, 0.077] | 0.953 [0.921, 0.974] | 1.0015 |
| `3D_T2_EMP_FeH3D_lt_-3` | 46 | 0.111 | 0.095 | 0.009 | 0.739 | 0.012 | 0.861 [0.789, 0.917] | 0.120 [0.069, 0.186] | 0.765 [0.677, 0.838] | 1.0012 |
| `3D_T2_FeH3D_le_-3.5` | 16 | 0.393 | 0.168 | 0.019 | 0.311 | 0.033 | 0.731 [0.579, 0.852] | 0.230 [0.118, 0.375] | 0.375 [0.189, 0.559] | 1.0026 |
| `3D_T2_FeH3D_gt_-3.5` | 101 | 0.004 | 0.028 | 0.005 | 0.936 | 0.011 | 0.944 [0.905, 0.970] | 0.045 [0.022, 0.079] | 0.954 [0.924, 0.975] | 1.0021 |
| `3D_T2_Dwarf_fixed1D` | 15 | 0.019 | 0.015 | 0.024 | 0.829 | 0.037 | 0.873 [0.727, 0.954] | 0.074 [0.019, 0.201] | 0.901 [0.789, 0.964] | 1.0012 |
| `3D_T2_RV_Single` | 38 | 0.086 | 0.019 | 0.012 | 0.824 | 0.016 | 0.925 [0.850, 0.971] | 0.050 [0.014, 0.116] | 0.856 [0.776, 0.919] | 1.0010 |
| `3D_LitExt_All_fixed1D` | 117 | 0.005 | 0.044 | 0.003 | 0.932 | 0.004 | 0.942 [0.914, 0.963] | 0.053 [0.032, 0.079] | 0.940 [0.911, 0.963] | 1.0008 |
| `3D_LitExt_strict_C3D_ge_0.7` | 20 | **0.097** | 0.170 | 0.011 | **0.618** | 0.040 | **0.745** [0.631, 0.838] | **0.232** [0.141, 0.343] | **0.685** [0.540, 0.806] | 1.0029 |
| `3D_LitExt_dropped_C3D_lt_0.7` | 97 | 0.004 | 0.013 | 0.003 | 0.963 | 0.004 | 0.972 [0.948, 0.988] | 0.021 [0.008, 0.042] | 0.972 [0.947, 0.988] | 1.0018 |

*Note: Individual 5-channel medians do not sum identically to $1.000$ due to simplex skewness; all aggregated columns (`FaintSN_powered`, `Spinstar_powered`, `Multi`) are computed exactly on joint posterior draws.*

### 4.2 Continuous Hierarchical Logistic Regression vs. $[\mathrm{Fe/H}]$ and Environment
Fitting $\mathrm{logit}_k(s) = a_k + b_k([\mathrm{Fe/H}]_s + 3.5) + c_k\,\mathbb{I}_{\rm dwarf}(s)$ across all 115 Halo+UFD+dSph stars (reference channel = `FaintSN`; 32 walkers $\times$ 5,000 steps, 1,500 burn-in):
- **1D LTE ($\max\tau = 142.6$, $N_{\rm prod}/\tau = 24.5$):** Metallicity slopes vs. `FaintSN`: `Multi-FN` $b = +3.660$ [$+2.756, +4.649$] ($P(b>0) = 1.0000$); `Multi-SN` $b = +1.361$ [$+0.673, +2.125$] ($P(b>0) = 0.9791$); `Spinstar` $b = +0.926$ [$+0.179, +1.703$] ($P = 0.8929$); `NormalCCSN` $b = +0.795$ [$-0.547, +2.308$] ($P = 0.7175$). Dwarf offsets: `Multi-FN` $c = +1.758$ [$+0.169, +3.289$] ($P(c>0) = 0.8618$), `Spinstar` $c = -0.963$ [$-2.674, +0.615$] ($P(c>0) = 0.2751$), `Multi-SN` $c = -0.312$ [$-2.145, +1.359$] ($P = 0.4329$).
- **`3D_CFe_T2_NLTE` ($\max\tau = 140.1$, $N_{\rm prod}/\tau = 25.0$):** `Multi-FN` maintains a strongly positive metallicity slope $b = +3.768$ [$+2.763, +4.883$] ($P(b>0) = 1.0000$) and positive dwarf offset $c = +1.450$ [$-0.081, +2.987$] ($P(c>0) = 0.8272$), while `Spinstar` has $b = +1.115$ [$+0.057, +2.195$] ($P = 0.8515$) and $c = -0.570$ [$-2.295, +1.072$] ($P = 0.3673$).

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

### 4.4 Per-Element Residuals (1D LTE vs. `3D_CFe_T2_NLTE` & `3D_NLTE_LitExtended`) & Benchmark Stars

![Mock injection-recovery 5x5 confusion matrix and 15-element residual RMS in 1D LTE vs 3D(C,Fe)+Placco26 Table 2 NLTE](figures/calibration_and_residuals.png)
*Figure 2: Left—exact generator-matched 400-star mock injection-recovery 5×5 confusion matrix. Right—per-element residual RMS across all 117 stars for `Multi-FN` in 1D LTE vs. Table-2-anchored `3D_CFe_T2_NLTE`.*

**15-Element Residual Audit (`Multi-FN`, median / RMS in dex, `1D_LTE` $\to$ `3D_CFe_T2_NLTE` [$\to$ `3D_NLTE_LitExtended`]):**
- `C` ($n=117$): $+0.236/0.470 \to -0.094/0.282$ [$-0.022/0.297$].
- `N` (all $n=37$, incl. 19 evolved RGB giants whose CN-dredged surface N enters the likelihood only as a natal upper limit via the CN invariant): $+1.172/2.180 \to +0.926/1.895$ [$+1.017/1.790$].
- **`N_unevolved` ($n=18$, $\Delta[\mathrm{C/Fe}]_{\rm Placco} \le 0.10$, true natal N):** $+0.561/1.126 \to +0.479/0.734$ [$+0.214/0.585$].
- `O` ($n=22$): $+0.113/0.496 \to +0.130/0.488$ [$-0.006/0.445$].
- `Na` ($n=78$): $+0.096/0.370 \to +0.023/0.302$ [$+0.095/0.327$].
- `Mg` ($n=117$): $+0.018/0.303 \to +0.072/0.226$ [$+0.060/0.232$].
- `Al` ($n=101$): $-0.245/0.379 \to -0.041/0.170$ [$-0.046/0.198$].
- `Si` ($n=83$): $+0.044/0.214 \to -0.045/0.198$ [$-0.039/0.189$]; `Ca` ($n=114$): $+0.018/0.177 \to +0.011/0.147$ [$+0.027/0.176$]; `Sc` ($n=100$): $+0.068/0.169 \to +0.062/0.132$ [$-0.101/0.222$].
- `Ti` ($n=114$): $+0.269/0.317 \to +0.129/0.220$ [$+0.001/0.195$]; `Cr` ($n=110$): $-0.289/0.324 \to -0.063/0.176$ [$-0.044/0.182$]; `Mn` ($n=95$): $+0.019/0.188 \to +0.082/0.178$ [$+0.054/0.206$]; `Co` ($n=94$): $-0.021/0.196 \to -0.052/0.168$ [$+0.213/0.347$]; `Ni` ($n=101$): $-0.003/0.195 \to -0.152/0.240$ [$-0.127/0.220$]; `Zn` ($n=39$): $+0.214/0.336 \to +0.104/0.179$ [$+0.186/0.272$].
- Note why `3D_NLTE_LitExtended` has higher overall $\chi^2_{\rm red}$ ($0.473$ vs. $0.316$ for `3D_CFe_T2_NLTE`): applying Bergemann et al. (2010)'s large $+0.70\text{--}+0.88$ dex Co I NLTE shift uniformly across all stars degrades `Co` RMS ($0.168 \to 0.347$ dex), underscoring the need for line-by-line NLTE modeling rather than single-grid extrapolations for Fe-peak minority species.

**Iconic Benchmark Stars (Per-Star Posteriors in [per_star_posteriors_1DLTE.csv](file://per_star_posteriors_1DLTE.csv) & [per_star_posteriors_3DNLTE.csv](file://per_star_posteriors_3DNLTE.csv), where the 3D file uses `3D_CFe_T2_NLTE`):**

| Star | Env | $[\mathrm{Fe/H}]_{\rm 1D}$ | $[\mathrm{C/Fe}]_{\rm 1D}\to{\rm 3D}$ | RV Status | 1D LTE MAP ($p$, $\chi^2_{\rm red}$) | `3D_CFe_T2_NLTE` MAP ($p$, $\chi^2_{\rm red}$) |
| :--- | :-: | :-: | :-: | :-: | :--- | :--- |
| `HE0144-4657` (Placco+26) | Halo | $-4.11$ | $+2.21 \to +1.10$ | Unknown | `FaintSN` (1.000, 2.41) | `Multi-FN` (0.596; `FaintSN` 0.404, 1.51) |
| `HE1327-2326` | Halo | $-5.66$ | $+4.13 \to +2.45$ | Single | `FaintSN` (1.000, 5.42) | `FaintSN` (0.998, 3.51) |
| `HE0107-5240` | Halo | $-5.30$ | $+3.74 \to +2.20$ | Binary | `FaintSN` (0.946, 2.22) | `FaintSN` (0.984, 2.24) |
| `CS22949-037` | Halo | $-4.20$ | $+1.72 \to +0.58$ | Single | `Multi-SN` (0.410, 1.11) | `Multi-FN` (0.512; `FaintSN` 0.478, 0.32) |
| `BD+44493` | Halo | $-4.26$ | $+1.18 \to +0.02$ | Single | `Multi-SN` (0.552, 0.69) | `Multi-FN` (0.518, 0.25) |
| `CarIII-1120` | UFD | $-3.89$ | $+1.64 \to +0.60$ | Unknown | `FaintSN` (0.442, 0.99) | `Multi-FN` (0.511; `FaintSN` 0.486, 0.18) |
| `TucII-305` | UFD | $-3.59$ | $+1.09 \to +0.15$ | Unknown | `Multi-SN` (0.438, 0.54) | `Multi-FN` (0.439; `Normal` 0.277, 0.14) |
| `Seg1_SDSS J100639+160008` | UFD | $-3.78$ | $+0.91 \to -0.09$ | Unknown | `Multi-FN` (0.664, 0.74) | `Multi-FN` (0.367; `Normal` 0.255, 0.28) |
| `Boo-1137` | UFD | $-3.66$ | $+0.85 \to -0.12$ | Unknown | `Multi-FN` (0.559, 0.62) | `Multi-SN` (0.368; `Multi-FN` 0.319, 0.29) |
| `UMa-S1` | UFD | $-3.10$ | $+1.19 \to +0.40$ | Unknown | `FaintSN` (0.484, 0.81) | `Multi-FN` (0.430, 0.41) |
| `Draco19219` | dSph | $-3.01$ | $+1.17 \to +0.41$ | Unknown | `Multi-FN` (0.468, 0.52) | `Multi-FN` (0.439, 0.16) |

*Verbatim Placco et al. (2026) Table 2 1D NLTE check on `HE 0144-4657`:* Applying Placco+26 Table 2's exact 1D NLTE shifts (including Fe I $+0.39$ dex, with no 3D CH carbon shift and zero extra error budget) yields `FaintSN` $= 0.988$, `Multi-FN` $= 0.013$, $\chi^2_{\rm red} = 1.439$ (best model `HW10_MF_M27.0_E10.0_fej0.0008`), directly matching Placco et al. (2026)'s single Pop III faint-SN conclusion for `HE 0144-4657` and showing that the `Multi-FN` $0.596$ / `FaintSN` $0.404$ split under `3D_CFe_T2_NLTE` arises specifically from adding Norris & Yong (2019)'s 3D CH carbon shift.

---

## 5. Mock Identifiability Calibration, Convergence & Sensitivity Tables

### 5.1 Exact Generator-Matched Mock Injection-Recovery Calibration
Drawing synthetic stars directly from each channel's exact prior $w$ and dilution prior $\mathrm{Uniform}(2.5, 6.5)$ with observational missingness/censoring templates copied verbatim from the 117-star catalog:
- **400-star 5×5 MAP Confusion Matrix** (overall diagonal accuracy $= 0.665$): `FaintSN` $= 0.838$ (`0.125` to `Multi-FN`), `Spinstar` $= 0.938$, `NormalCCSN` $= 0.662$ (`0.175` to `Multi-FN`, `0.112` to `Multi-SN`), `Multi-FN` $= 0.450$ (`0.338` to `NormalCCSN` at high $\eta$, `0.150` to `Multi-SN`), `Multi-SN` $= 0.438$ (`0.300` to `NormalCCSN`, `0.138` to `Multi-FN`, `0.100` to `Spinstar`).
- **Imbalanced 200-star Population Recovery:** True $\boldsymbol{\pi} = [0.35, 0.15, 0.05, 0.30, 0.15]$ (`Faint_tot` $= 0.65$, `Spin_tot` $= 0.30$, `Multi` $= 0.45$) $\to$ recovered $\boldsymbol{\pi}_{\rm med} = [0.368, 0.153, 0.086, 0.298, 0.086]$, with aggregated posteriors **`FaintSN_powered` $= 0.669$ [$0.610, 0.729$]**, **`Spinstar_powered` $= 0.242$ [$0.197, 0.290$]**, and **`Multi_enriched` $= 0.388$ [$0.323, 0.454$]**. Crucially, Bayesian Occam's razor slightly *underestimates* `Multi_enriched` on synthetic mixtures ($0.388$ vs. $0.45$), making the observed multi-enrichment dominance above $[\mathrm{Fe/H}] = -4.0$ ($0.88\text{--}0.93$) conservative.
- **Conditional Moderate-Carbon `FaintSN` Identifiability ($N=80$, true single `FaintSN` restricted strictly to $0.7 \le [\mathrm{C/Fe}] \le 1.5$):** Star-level MAP accuracy $= 61/80 = 76.25\%$ (median $\ln Z_{\rm FaintSN} = -8.35$ vs. $\ln Z_{\rm Multi-FN} = -10.11$); hierarchical population recovery yields **`FaintSN` $= 0.969$ vs. `Multi-FN` $= 0.008$**, confirming that observed multi-enrichment at $[\mathrm{Fe/H}] > -4.0$ is driven by genuine multi-element structure rather than prior-volume bias.

### 5.2 Full-Sample Convergence (+1 Step Beyond Baseline) & Physical Sensitivity Table
Table 2 summarizes all numerical convergence checks (including 5 scrambled Sobol seeds at `32768/MF25`, 2 seeds at `65536/MF35`, and an ultra-fine `131072/MF35` check) and physical sensitivity variants across the full 117-star sample (`All`) and EMP subset (`EMP`, $[\mathrm{Fe/H}] < -3.0$):

| Variant / Test | `FaintSN` | `Spinstar` | `Normal` | `Multi-FN` | `Multi-SN` | All `F_tot` | All `S_tot` | All `Multi` | EMP `F_tot` | EMP `S_tot` | Med $\chi^2_{\rm red}$ | $\max\hat{R}$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `Grid_Sobol8192_MF12` | 0.273 | 0.082 | 0.002 | 0.306 | 0.323 | 0.586 | 0.409 | 0.637 | 0.448 | 0.545 | 0.683 | 1.0053 |
| `Grid_Sobol16384_MF15` | 0.243 | 0.079 | 0.002 | 0.369 | 0.295 | 0.618 | 0.377 | 0.669 | 0.480 | 0.514 | 0.663 | 1.0035 |
| **`Grid_Baseline_Sobol32768_MF25`** | **0.217** | **0.080** | **0.002** | **0.454** | **0.234** | **0.678** | **0.317** | **0.695** | **0.555** | **0.438** | **0.591** | **1.0022** |
| `Grid_Baseline_Sobol32768_Seed2` | 0.218 | 0.081 | 0.002 | 0.399 | 0.287 | 0.625 | 0.370 | 0.693 | **0.499** | **0.494** | 0.627 | 1.0083 |
| `Grid_Baseline_Sobol32768_Seed3` | 0.228 | 0.079 | 0.002 | 0.419 | 0.259 | 0.655 | 0.341 | 0.685 | 0.544 | 0.450 | 0.603 | 1.0048 |
| `Grid_Baseline_Sobol32768_Seed4` | 0.247 | 0.078 | 0.002 | 0.406 | 0.254 | 0.660 | 0.336 | 0.668 | 0.524 | 0.469 | 0.627 | 1.0051 |
| `Grid_Baseline_Sobol32768_Seed5` | 0.225 | 0.078 | 0.002 | 0.413 | 0.271 | 0.643 | 0.352 | 0.690 | 0.524 | 0.469 | 0.629 | 1.0057 |
| **`Grid_Fine_Sobol65536_MF35_BEYOND`** | **0.228** | **0.082** | **0.002** | **0.418** | **0.258** | **0.652** | **0.344** | **0.682** | **0.539** | **0.455** | **0.605** | **1.0021** |
| `Grid_Fine_Sobol65536_MF35_Seed2` | 0.230 | 0.079 | 0.002 | 0.395 | 0.284 | 0.630 | 0.366 | 0.684 | 0.509 | 0.485 | 0.590 | 1.0016 |
| `Grid_UltraFine_Sobol131072_MF35` | 0.227 | 0.079 | 0.002 | 0.402 | 0.278 | 0.635 | 0.361 | 0.685 | 0.516 | 0.478 | 0.579 | 1.0019 |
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
| **`3D_T2_MatchedErr_0.00dex`** (All 117) | 0.036 | 0.045 | 0.004 | 0.889 | 0.010 | **0.930** | **0.061** | 0.906 | 0.860 | 0.121 | **0.354** | 1.0006 |
| `3D_T2_Uniform_3D_dFe_Ref` (All 117) | 0.041 | 0.034 | 0.006 | 0.891 | 0.010 | **0.937** | **0.051** | 0.909 | 0.877 | 0.100 | **0.300** | 1.0018 |
| `3D_T2_Unscaled_fZ1` (All 117) | 0.038 | 0.053 | 0.003 | 0.878 | 0.012 | **0.921** | **0.072** | 0.899 | 0.866 | 0.117 | 0.377 | 1.0016 |
| `3D_T2_MnDwarf0.40` (All 117) | 0.037 | 0.041 | 0.004 | 0.895 | 0.007 | **0.937** | **0.054** | 0.909 | 0.872 | 0.109 | 0.316 | 1.0013 |
| `3D_T2_Equal_C_Conditioned` (All 117) | 0.038 | 0.042 | **0.698** | 0.191 | 0.017 | 0.234 | 0.064 | 0.213 | 0.335 | 0.104 | 0.429 | 1.0019 |
| `3D_T2_UltraLowZ_Spinstar` (All 117) | 0.044 | 0.002 | 0.004 | 0.931 | 0.005 | **0.980** | **0.011** | 0.942 | 0.955 | 0.027 | 0.334 | 1.0011 |
| `3D_T2_ChoplinOnly_Spinstar` (All 117) | 0.031 | 0.050 | 0.004 | 0.888 | 0.010 | **0.924** | **0.067** | 0.906 | 0.854 | 0.127 | 0.336 | 1.0026 |
| `3D_T2_IMF_Salpeter` (All 117) | 0.028 | 0.042 | 0.003 | 0.905 | 0.007 | **0.939** | **0.054** | 0.918 | 0.877 | 0.105 | 0.323 | 1.0022 |
| `3D_LitExt_MatchedErr_0.00dex` (All 117) | 0.005 | 0.046 | 0.003 | 0.930 | 0.005 | **0.940** | **0.055** | 0.939 | 0.890 | 0.099 | 0.531 | 1.0021 |

### 5.3 Comprehensive 20-Star ($[\mathrm{C/Fe}]_{\rm 3D} \ge +0.7$) Robustness Matrix Across All Three 3D/NLTE Regimes
Table 3 directly evaluates the $N = 20$ bona-fide 3D/NLTE CEMP-no stars across all tested prior, IMF, spinstar-library, C-conditioning, error, Fe-reference, scaling, dilution, scatter, mixing-ratio, Dirichlet, Sobol, ablation, and mixing-and-fallback variants under **`3D_CFe_T2_NLTE`**, published C+Fe-only **`3D_NLTE_CFe`**, and literature-extended **`3D_NLTE_LitExtended`**:

| Regime & 20-Star Variant | `FaintSN` | `Spinstar` | `Normal` | `Multi-FN` | `Multi-SN` | **Faint-SN-powered** [$68\%$ CI] | `Spin_tot` | **Multi-enriched** [$68\%$ CI] | Med $\chi^2_{\rm red}$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| **`3D_CFe_T2_NLTE` — Baseline** | **0.419** | 0.139 | 0.011 | **0.351** | 0.024 | **0.792** [0.674, 0.887] | 0.184 | **0.398** [0.238, 0.561] | 0.957 |
| `3D_CFe_T2_NLTE` — `MatchedErr_0.00dex` | 0.402 | 0.143 | 0.011 | 0.359 | 0.031 | 0.779 [0.666, 0.877] | 0.197 | 0.412 [0.249, 0.574] | 1.077 |
| `3D_CFe_T2_NLTE` — `Uniform_3D_dFe_Ref` | 0.454 | 0.085 | 0.011 | 0.366 | 0.028 | 0.841 [0.732, 0.923] | 0.135 | 0.415 [0.258, 0.577] | 0.979 |
| `3D_CFe_T2_NLTE` — `AllAtomic_1D_dFe_Ref` | 0.371 | 0.185 | 0.011 | 0.359 | 0.020 | 0.751 [0.632, 0.851] | 0.224 | 0.400 [0.239, 0.560] | 0.943 |
| `3D_CFe_T2_NLTE` — `Unscaled_fZ1` | 0.385 | 0.088 | 0.011 | 0.431 | 0.029 | 0.839 [0.727, 0.920] | 0.138 | 0.483 [0.329, 0.638] | 0.923 |
| `3D_CFe_T2_NLTE` — `Mn_Dwarf0.40` | 0.418 | 0.110 | 0.011 | 0.381 | 0.024 | 0.821 [0.709, 0.907] | 0.155 | 0.425 [0.265, 0.587] | 0.921 |
| `3D_CFe_T2_NLTE` — `Equal_C_Conditioned` | 0.275 | 0.141 | 0.011 | 0.468 | 0.051 | 0.760 [0.638, 0.863] | 0.214 | 0.540 [0.391, 0.682] | 0.957 |
| `3D_CFe_T2_NLTE` — `UltraLowZ_Spinstar` | 0.413 | 0.021 | 0.011 | 0.501 | 0.011 | **0.931** [0.857, 0.974] | 0.045 | 0.526 [0.371, 0.672] | 1.080 |
| `3D_CFe_T2_NLTE` — `ChoplinOnly_Spinstar` | 0.418 | 0.149 | 0.011 | 0.317 | 0.047 | **0.756** [0.637, 0.854] | 0.219 | 0.391 [0.232, 0.554] | 0.921 |
| `3D_CFe_T2_NLTE` — `ChoplinOnly_EqualC` | 0.287 | 0.138 | 0.011 | 0.442 | 0.068 | 0.749 [0.625, 0.850] | 0.227 | 0.533 [0.376, 0.682] | 0.921 |
| `3D_CFe_T2_NLTE` — `IMF_Salpeter` | 0.494 | 0.137 | 0.011 | 0.270 | 0.030 | **0.787** [0.665, 0.882] | 0.189 | 0.325 [0.174, 0.494] | 1.004 |
| `3D_CFe_T2_NLTE` — `ChoplinOnly_Salpeter` | 0.492 | 0.150 | 0.011 | 0.199 | 0.089 | **0.713** [0.591, 0.824] | 0.261 | 0.314 [0.166, 0.486] | 0.996 |
| `3D_CFe_T2_NLTE` — `ChoplinOnly_Salpeter_EqualC` | 0.245 | 0.128 | 0.011 | 0.416 | 0.150 | **0.678** [0.549, 0.795] | 0.298 | 0.587 [0.424, 0.737] | 0.996 |
| `3D_CFe_T2_NLTE` — `ChoplinOnly_Salpeter_UnconstrDil` | 0.584 | 0.285 | 0.011 | 0.027 | 0.033 | **0.636** [0.520, 0.744] | 0.340 | 0.085 [0.026, 0.186] | 0.911 |
| `3D_CFe_T2_NLTE` — `SigmaMod_0.15dex` | 0.304 | 0.140 | 0.011 | 0.447 | 0.049 | 0.769 [0.656, 0.863] | 0.207 | 0.513 [0.370, 0.651] | 1.681 |
| `3D_CFe_T2_NLTE` — `SigmaMod_0.35dex` | 0.492 | 0.133 | 0.011 | 0.287 | 0.018 | 0.804 [0.679, 0.901] | 0.170 | 0.327 [0.150, 0.519] | 0.573 |
| `3D_CFe_T2_NLTE` — `Dilution_Narrow_3.0_6.0` | 0.326 | 0.073 | 0.011 | 0.512 | 0.026 | 0.857 [0.750, 0.935] | 0.119 | 0.558 [0.409, 0.697] | 0.989 |
| `3D_CFe_T2_NLTE` — `Dilution_Wide_2.0_7.0` | 0.531 | 0.248 | 0.011 | 0.135 | 0.016 | 0.694 [0.573, 0.802] | 0.281 | 0.171 [0.054, 0.339] | 0.869 |
| `3D_CFe_T2_NLTE` — `Dilution_Unconstrained` | 0.525 | 0.307 | 0.012 | 0.081 | 0.014 | **0.638** [0.517, 0.749] | 0.336 | 0.117 [0.032, 0.255] | 0.869 |
| `3D_CFe_T2_NLTE` — `Eta_Range_0.10_0.90` | 0.498 | 0.171 | 0.011 | 0.250 | 0.018 | 0.768 [0.654, 0.865] | 0.207 | 0.288 [0.149, 0.446] | 0.853 |
| `3D_CFe_T2_NLTE` — `Eta_Range_0.02_0.98` | 0.391 | 0.128 | 0.011 | 0.357 | 0.051 | 0.772 [0.646, 0.873] | 0.205 | 0.433 [0.267, 0.608] | 0.893 |
| `3D_CFe_T2_NLTE` — `Dirichlet_alpha_0.1` | 0.448 | 0.126 | 0.000 | 0.388 | 0.000 | 0.856 [0.735, 0.946] | 0.138 | 0.400 [0.215, 0.580] | 0.957 |
| `3D_CFe_T2_NLTE` — `Dirichlet_alpha_1.0` | 0.389 | 0.151 | 0.030 | 0.326 | 0.054 | 0.733 [0.619, 0.831] | 0.222 | 0.398 [0.261, 0.541] | 0.957 |
| `3D_CFe_T2_NLTE` — `Sobol32768_Seed2` | 0.395 | 0.136 | 0.011 | 0.381 | 0.023 | 0.795 [0.679, 0.888] | 0.181 | 0.425 [0.268, 0.583] | 0.840 |
| `3D_CFe_T2_NLTE` — `Sobol65536_MF35` | 0.410 | 0.141 | 0.011 | 0.361 | 0.022 | 0.793 [0.673, 0.886] | 0.184 | 0.404 [0.244, 0.567] | 0.788 |
| `3D_CFe_T2_NLTE` — `RGB_RawN_NoCNInvariant` | 0.428 | 0.140 | 0.011 | 0.342 | 0.023 | 0.791 [0.677, 0.887] | 0.185 | 0.387 [0.226, 0.554] | 0.957 |
| `3D_CFe_T2_NLTE` — `Ablation_NoNaAl` | 0.653 | 0.173 | 0.011 | 0.090 | 0.013 | 0.774 [0.653, 0.875] | 0.201 | 0.122 [0.035, 0.263] | 0.767 |
| `3D_CFe_T2_NLTE` — `No_RV_Binary_N14` | 0.439 | 0.057 | 0.014 | 0.378 | 0.037 | 0.842 [0.707, 0.936] | 0.125 | 0.443 [0.252, 0.633] | 1.040 |
| `3D_CFe_T2_NLTE` — `No_RV_Binary_ChoplinOnly_N14` | 0.425 | 0.044 | 0.014 | 0.377 | 0.060 | 0.828 [0.702, 0.923] | 0.139 | 0.465 [0.270, 0.662] | 1.040 |
| `3D_CFe_T2_NLTE` — `AC1D_lt_7.3_N10` | 0.573 | 0.103 | 0.022 | 0.174 | 0.023 | 0.797 [0.640, 0.915] | 0.153 | 0.228 [0.061, 0.476] | 1.223 |
| `3D_CFe_T2_NLTE` — `NoBin_AC1D_lt_7.3_N7` | 0.602 | 0.073 | 0.027 | 0.145 | 0.028 | 0.807 [0.643, 0.923] | 0.135 | 0.213 [0.055, 0.478] | 1.118 |
| `3D_CFe_T2_NLTE` — `FaintSN_VizieR_RawOnly_noMF` | 0.017 | 0.386 | 0.012 | 0.144 | 0.394 | **0.179** [0.095, 0.283] | 0.796 | 0.556 [0.439, 0.668] | 1.100 |
| **`3D_NLTE_CFe` (C & Fe only) — Baseline** | **0.286** | 0.061 | 0.012 | **0.446** | 0.139 | **0.754** [0.621, 0.869] | 0.220 | **0.610** [0.468, 0.735] | 1.620 |
| `3D_NLTE_CFe` — `Equal_C_Conditioned` | 0.219 | 0.067 | 0.011 | 0.420 | 0.233 | 0.659 [0.524, 0.784] | 0.317 | 0.672 [0.548, 0.783] | 1.620 |
| `3D_NLTE_CFe` — `UltraLowZ_Spinstar` | 0.358 | 0.010 | 0.011 | 0.572 | 0.011 | **0.943** [0.880, 0.979] | 0.032 | 0.596 [0.452, 0.726] | 1.868 |
| `3D_NLTE_CFe` — `ChoplinOnly_Spinstar` | 0.265 | 0.094 | 0.011 | 0.305 | 0.274 | **0.589** [0.457, 0.719] | 0.386 | 0.600 [0.467, 0.720] | 1.578 |
| `3D_NLTE_CFe` — `ChoplinOnly_EqualC` | 0.216 | 0.091 | 0.011 | 0.342 | 0.290 | **0.576** [0.448, 0.706] | 0.400 | 0.652 [0.527, 0.764] | 1.578 |
| `3D_NLTE_CFe` — `IMF_Salpeter` | 0.457 | 0.101 | 0.012 | 0.169 | 0.202 | **0.654** [0.519, 0.779] | 0.320 | 0.400 [0.249, 0.557] | 1.649 |
| `3D_NLTE_CFe` — `ChoplinOnly_Salpeter` | 0.385 | 0.109 | 0.012 | 0.087 | 0.348 | **0.499** [0.378, 0.626] | 0.475 | 0.463 [0.329, 0.599] | 1.559 |
| `3D_NLTE_CFe` — `ChoplinOnly_Salpeter_EqualC` | 0.227 | 0.108 | 0.011 | 0.169 | 0.434 | **0.416** [0.299, 0.544] | 0.558 | 0.623 [0.494, 0.743] | 1.559 |
| `3D_NLTE_CFe` — `ChoplinOnly_Salpeter_UnconstrDil` | 0.427 | 0.233 | 0.012 | 0.021 | 0.253 | **0.473** [0.353, 0.600] | 0.503 | 0.297 [0.184, 0.426] | 1.512 |
| `3D_NLTE_CFe` — `SigmaMod_0.15dex` / `0.35dex` | 0.172 / 0.570 | 0.068 / 0.037 | 0.011 / 0.013 | 0.467 / 0.256 | 0.231 / 0.048 | 0.659 / 0.859 | 0.316 / 0.112 | 0.718 / 0.344 | 3.140 / 0.945 |
| `3D_NLTE_CFe` — `Dilution_3_6` / `2_7` / `Unconstr` | 0.227 / 0.361 / 0.429 | 0.035 / 0.094 / 0.167 | 0.011 / 0.012 / 0.012 | 0.544 / 0.344 / 0.254 | 0.127 / 0.131 / 0.074 | 0.794 / 0.728 / 0.708 | 0.179 / 0.245 / 0.264 | 0.694 / 0.501 / 0.360 | 1.620 / 1.620 / 1.573 |
| `3D_NLTE_CFe` — `Eta_0.1_0.9` / `0.02_0.98` | 0.414 / 0.175 | 0.070 / 0.047 | 0.011 / 0.011 | 0.340 / 0.487 | 0.110 / 0.228 | 0.776 / 0.682 | 0.199 / 0.292 | 0.472 / 0.732 | 1.601 / 1.455 |
| `3D_NLTE_CFe` — `Dirichlet_0.1` / `1.0` | 0.326 / 0.274 | 0.003 / 0.086 | 0.000 / 0.031 | 0.526 / 0.405 | 0.072 / 0.157 | 0.883 / 0.697 | 0.110 / 0.258 | 0.633 / 0.580 | 1.620 / 1.620 |
| `3D_NLTE_CFe` — `Sobol32k_Seed2` / `65k_MF35` | 0.365 / 0.368 | 0.056 / 0.064 | 0.012 / 0.011 | 0.322 / 0.336 | 0.193 / 0.164 | 0.707 / 0.729 | 0.266 / 0.248 | 0.536 / 0.523 | 1.639 / 1.589 |
| `3D_NLTE_CFe` — `NoCNInv` / `NoNaAl` | 0.282 / 0.512 | 0.060 / 0.011 | 0.012 / 0.012 | 0.483 / 0.402 | 0.104 / 0.016 | 0.789 / 0.933 | 0.184 / 0.041 | 0.611 / 0.437 | 1.620 / 1.624 |
| `3D_NLTE_CFe` — `No_RV_Binary_N14` | 0.311 | 0.044 | 0.015 | 0.382 | 0.176 | 0.723 [0.572, 0.849] | 0.244 | 0.587 [0.424, 0.733] | 1.760 |
| `3D_NLTE_CFe` — `AC1D_lt_7.3_N10` | 0.501 | 0.021 | 0.023 | 0.261 | 0.093 | 0.806 [0.638, 0.924] | 0.142 | 0.401 [0.222, 0.590] | 2.311 |
| `3D_NLTE_CFe` — `AC1D_lt_7.3_ChoplinOnly_N10` | 0.470 | 0.022 | 0.022 | 0.191 | 0.199 | **0.703** [0.531, 0.849] | 0.247 | 0.434 [0.263, 0.612] | 2.311 |
| `3D_NLTE_CFe` — `FaintSN_VizieR_RawOnly_noMF` | 0.011 | 0.143 | 0.011 | 0.011 | 0.782 | **0.034** [0.009, 0.088] | 0.941 | 0.808 [0.709, 0.884] | 2.424 |
| **`3D_NLTE_LitExtended` — Baseline** | **0.097** | 0.170 | 0.011 | **0.618** | 0.040 | **0.745** [0.631, 0.838] | 0.232 | **0.685** [0.540, 0.806] | 0.900 |
| `3D_NLTE_LitExtended` — `O_as_OH_-0.50` | 0.083 | 0.172 | 0.011 | 0.638 | 0.035 | 0.749 [0.640, 0.839] | 0.228 | 0.698 [0.552, 0.813] | 1.050 |
| `3D_NLTE_LitExtended` — `MatchedErr_0.00dex` | 0.093 | 0.171 | 0.011 | 0.614 | 0.051 | 0.734 [0.621, 0.828] | 0.243 | 0.689 [0.544, 0.808] | 1.007 |
| `3D_NLTE_LitExtended` — `Equal_C_Conditioned` | 0.032 | 0.154 | 0.011 | 0.631 | 0.114 | 0.690 [0.568, 0.795] | 0.287 | 0.767 [0.647, 0.859] | 0.900 |
| `3D_NLTE_LitExtended` — `UltraLowZ_Spinstar` | 0.313 | 0.010 | 0.011 | 0.615 | 0.011 | **0.945** [0.883, 0.980] | 0.032 | 0.639 [0.498, 0.768] | 1.345 |
| `3D_NLTE_LitExtended` — `ChoplinOnly_Spinstar` | 0.071 | 0.167 | 0.011 | 0.577 | 0.109 | **0.681** [0.557, 0.785] | 0.295 | 0.712 [0.572, 0.825] | 0.900 |
| `3D_NLTE_LitExtended` — `IMF_Salpeter` | 0.111 | 0.148 | 0.011 | 0.550 | 0.123 | **0.687** [0.566, 0.792] | 0.289 | 0.695 [0.547, 0.817] | 0.996 |
| `3D_NLTE_LitExtended` — `ChoplinOnly_Salpeter` | 0.074 | 0.148 | 0.011 | 0.447 | 0.260 | **0.550** [0.423, 0.674] | 0.426 | 0.730 [0.589, 0.841] | 0.868 |
| `3D_NLTE_LitExtended` — `ChoplinOnly_Salpeter_EqualC` | 0.020 | 0.138 | 0.011 | 0.450 | 0.330 | **0.491** [0.362, 0.620] | 0.485 | 0.798 [0.696, 0.881] | 0.868 |
| `3D_NLTE_LitExtended` — `ChoplinOnly_Salpeter_UnconstrDil` | 0.101 | 0.268 | 0.011 | 0.378 | 0.186 | **0.504** [0.375, 0.629] | 0.472 | 0.586 [0.429, 0.721] | 0.868 |
| `3D_NLTE_LitExtended` — `Dilution_Unconstrained` | 0.104 | 0.209 | 0.011 | 0.589 | 0.031 | 0.717 [0.600, 0.816] | 0.258 | 0.641 [0.494, 0.768] | 0.896 |
| `3D_NLTE_LitExtended` — `No_RV_Binary_N14` | 0.099 | 0.172 | 0.014 | 0.620 | 0.021 | 0.752 [0.629, 0.855] | 0.216 | 0.663 [0.499, 0.799] | 0.957 |
| `3D_NLTE_LitExtended` — `AC1D_lt_7.3_N10` | 0.152 | 0.075 | 0.021 | 0.631 | 0.028 | 0.824 [0.680, 0.924] | 0.131 | 0.693 [0.512, 0.843] | 1.461 |
| `3D_NLTE_LitExtended` — `FaintSN_VizieR_RawOnly_noMF` | 0.014 | 0.266 | 0.011 | 0.228 | 0.435 | **0.258** [0.165, 0.367] | 0.717 | 0.679 [0.563, 0.782] | 1.210 |

*All rows in Table 3 have $\max\hat{R} \le 1.0035$. Exact CIs for every row are stored in `results_summary.json` under `strict_20star_3D_sensitivity`.*

### 5.4 20-Star Diagnostic Decomposition (Single-Element Perturbations, Jackknife & Composition)
To isolate what shifts single `FaintSN` from $0.419$ (`3D_CFe_T2_NLTE`) to $0.097$ (`3D_NLTE_LitExtended`) and test sample leverage on the $N=20$ stars keeping $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.7$ (all 20 Halo; 7 Single, 6 Binary, 7 Unknown; 10 with $A(\mathrm{C})_{\rm 1D} \ge 7.3$, 10 with $A(\mathrm{C})_{\rm 1D} < 7.3$), we perturb `3D_CFe_T2_NLTE` one non-Table-2 element at a time and run a leave-one-star-out jackknife (`strict_20star_diagnostics` in `results_summary.json`):

| Perturbation Added to `3D_CFe_T2_NLTE` ($N=20$) | `FaintSN` | `Spinstar` | `Multi-FN` | `Multi-SN` | **Faint-SN-powered** [$68\%$ CI] | **Multi-enriched** [$68\%$ CI] | Med $\chi^2_{\rm red}$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| *Baseline (`3D_CFe_T2_NLTE`, no N/O/Sc/Co/Ni/Zn shift)* | *0.419* | *0.139* | *0.351* | *0.024* | *0.792 [0.674, 0.887]* | *0.398 [0.238, 0.561]* | *0.957* |
| `+ N` (Dobrovolskas+13 NH, $-0.50\,f_{Z,-3}$) | 0.345 | 0.101 | 0.447 | 0.040 | 0.810 [0.701, 0.896] | 0.512 [0.352, 0.669] | **0.771** |
| `+ N` (Collet+07 NH, $-1.00\,f_{Z,-3}$) | 0.330 | 0.062 | 0.357 | 0.189 | 0.708 [0.578, 0.828] | 0.567 [0.383, 0.741] | **0.684** |
| `+ O` (Amarsi+19 / Lind & Amarsi 24 O I, $-0.20\,f_{Z,-3}$) | 0.392 | 0.166 | 0.351 | 0.024 | 0.766 [0.644, 0.864] | 0.396 [0.239, 0.565] | 0.990 |
| `+ O` (Dobrovolskas+13 UV OH, $-0.50\,f_{Z,-3}$) | 0.369 | 0.195 | 0.346 | 0.023 | 0.736 [0.620, 0.837] | 0.389 [0.235, 0.557] | 1.040 |
| `+ Sc` (Zhao+16 Sc II, $+0.16\,f_{Z,-2.5}$) | 0.354 | 0.160 | 0.396 | 0.023 | 0.771 [0.655, 0.867] | 0.440 [0.288, 0.595] | 0.957 |
| `+ Co` (Bergemann+10 Co I, $+0.88/+0.70\,f_{Z,-3}$) | **0.289** | 0.190 | 0.430 | 0.026 | 0.739 [0.618, 0.841] | 0.478 [0.331, 0.623] | 1.317 |
| `+ Ni` (Eitner+23 Ni I, $+0.30\,f_{Z,-2.5}$) | 0.367 | 0.195 | 0.354 | 0.020 | 0.741 [0.622, 0.843] | 0.394 [0.241, 0.553] | 0.876 |
| `+ Zn` (Sitnova+22 Zn I, $+0.15\,f_{Z,-2.5}$) | 0.428 | 0.144 | 0.336 | 0.025 | 0.785 [0.669, 0.882] | 0.385 [0.228, 0.548] | 0.957 |
| `+ N (-0.50) + O_OH (-0.50)` combined | **0.279** | 0.111 | 0.510 | 0.036 | 0.805 [0.697, 0.890] | **0.570** [0.398, 0.735] | **0.776** |

No single element alone explains the shift from `FaintSN` $= 0.419$ to $0.097$: instead, `Co` (which simultaneously degrades $\chi^2_{\rm red}$ from $0.957 \to 1.317$), `N` (which improves $\chi^2_{\rm red}$ to $0.684\text{--}0.771$), `Sc`, `Ni`, and `O` act cumulatively, while `Zn` is negligible and total `FaintSN_powered` stays in $0.708\text{--}0.810$ across all 9 perturbations. Replacing Placco+26 Table 2's weak-line `Na I` $= +0.04$ dex with Lind et al. (2011, `arXiv:1102.2160`) negative Na D-line NLTE corrections ($-0.20$ / $-0.35\,f_Z$) pushes `3D_CFe_T2_NLTE` 20-star `FaintSN_powered` *up* to **$0.876$ [$0.783, 0.944$]** and **$0.897$ [$0.809, 0.958$]** (cutting mono-`Spinstar` $0.139 \to 0.058 / 0.038$ while lifting `Multi` $0.398 \to 0.551 / 0.597$; all-117 `FaintSN_powered` $0.946 / 0.956$), confirming that adopting Table 2's $+0.04$ dex Na shift is conservative for faint-SN dominance. Testing alternative functional forms for our parametric $f_Z$ metallicity extrapolation on `3D_CFe_T2_NLTE`—concave $f_Z^{1/2}$ ($0.813$ [$0.696, 0.903$], `FaintSN` $0.414$), convex $f_Z^2$ ($0.768$ [$0.653, 0.864$], `FaintSN` $0.410$), and piecewise step ($1.0$ for $[\mathrm{Fe/H}]<-3$, $0.5$ above: $0.815$ [$0.697, 0.904$], `FaintSN` $0.451$)—confirms that neither `FaintSN_powered` ($0.768\text{--}0.839$ including constant $f_Z=1$) nor the single-vs.-two-event split ($0.385\text{--}0.451$) is sensitive to the linear taper shape. Varying the 3D carbon threshold across $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.5, +0.6, +0.7, +0.8, +1.0$ ($N = 33, 26, 20, 19, 17$) keeps `FaintSN_powered` smoothly in **$0.735\text{--}0.863$** (`3D_CFe_T2_NLTE`, with mono `FaintSN` rising $0.257 \to 0.437$) and **$0.685\text{--}0.796$** (`3D_NLTE_CFe`). Leave-one-star-out jackknifing across all 20 stars confirms that no single star drives the posteriors: `FaintSN_powered` spans **$0.759\text{--}0.867$** in `3D_CFe_T2_NLTE` (min dropping `HE1456+0230`, max dropping binary `HE1150-0428`; single `FaintSN` $0.341\text{--}0.509$, `Multi` $0.278\text{--}0.459$), **$0.724\text{--}0.836$** in `3D_NLTE_CFe`, and **$0.540\text{--}0.646$** in `3D_NLTE_CFe` Choplin-only. Finally, a $B=1{,}000$ non-parametric star-resampling EM bootstrap on $N=20$ closely matches the hierarchical Bayesian credible intervals across all three regimes: `3D_CFe_T2_NLTE` **$0.773$ [$0.672, 0.856$]** ($95\%$ [$0.572, 0.907$], `FaintSN` $0.410$, `Multi` $0.402$), `3D_NLTE_CFe` **$0.722$ [$0.600, 0.818$]** (`FaintSN` $0.271$, `Multi` $0.611$), and `3D_NLTE_LitExtended` **$0.727$ [$0.633, 0.815$]** (`FaintSN` $0.147$, `Multi` $0.649$).

---

## 6. Limitations, Weakest Step & Open Questions

1. **Parametric Extrapolation vs. Line-by-Line 3D/NLTE Modeling (`weakest_step`):** Only the C and Fe relations in `3D_NLTE_CFe` are published metallicity regressions (Norris & Yong 2019). Our primary multi-element `3D_CFe_T2_NLTE` regime extrapolates Placco et al. (2026) Table 2's 1D NLTE corrections for a *single* $[\mathrm{Fe/H}] = -4.11$ giant (`HE 0144-4657`) across all 117 stars via our own linear scaling $f_Z$ (leaving N, O, Sc, Co, Ni, Zn uncorrected), while `3D_NLTE_LitExtended` grafts literature estimates from heterogeneous $T_{\rm eff}/\log g/[\mathrm{Fe/H}]$ grids. Although total `FaintSN_powered` on the 20 stars keeping $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.7$ stays at or above $0.636$ across all 27 single and combined variants in `3D_CFe_T2_NLTE` (with HW10 mixing-and-fallback), the single-faint-SN vs. two-event (`Multi-FN`) split shifts markedly between `3D_CFe_T2_NLTE` (`FaintSN` $0.419$, `Multi` $0.398$), `3D_NLTE_CFe` (`0.286`, `0.610`), and `3D_NLTE_LitExtended` (`0.097`, `0.685`), under C+Fe-only corrections Choplin-only spinstars bring `FaintSN_powered` down to $0.589$ [$0.457, 0.719$], and stacking `ChoplinOnly + Salpeter` (+ `EqualC`/`UnconstrDil`) removes the faint-SN majority in `3D_NLTE_CFe` ($0.416\text{--}0.499$) and reaches parity in `3D_NLTE_LitExtended` ($0.491\text{--}0.550$). Line-by-line 3D/NLTE re-synthesis per star (especially for N, O, Na, Al, Co, and Ni) is required to remove this residual uncertainty.
2. **Yield Library Coverage (Mixing-and-Fallback & Ultra-Low-$Z$ Rotating Grids):** Public rotating massive-star grids do not yet span a dense, homogeneous $(M, v_{\rm rot}, E_{\rm exp}, f_{\rm ej})$ mixing-and-fallback grid at $Z=0$ and $[\mathrm{Fe/H}] \le -4$: Roberti et al. (2024) cover only $15$ and $25\,M_\odot$ at fixed explosion energy, Limongi & Chieffi (2018) stop at $[\mathrm{Fe/H}]=-3$, and Choplin et al. (2018)'s variable-mass-cut grid sits at $Z=10^{-3}$ ($[\mathrm{Fe/H}] \approx -1.8$). Conversely, VizieR's HW10 table stops at $f_{\rm mix} \le 0.00251$: omitting our same-mass mixing-and-fallback extension collapses faint-SN-powered fractions across both 1D LTE and 3D/NLTE.
3. **Unmonitored Binaries & Dwarf Sample Size:** 67/117 stars lack multi-epoch RV monitoring (most are at $A(\mathrm{C})_{\rm corr} < 7.3$, where the binary fraction is $\sim 19\%$), our Local Group dwarf sample ($N=15$; 13 metallicity-matched to the Halo) yields a suggestive rather than $3\sigma$ environmental contrast in 1D LTE ($P(\text{Dwarf}>\text{Halo}) = 0.796$), and **0/15 Local Group dwarfs retain $[\mathrm{C/Fe}]_{\rm 3D} \ge +0.7$** (all 20 bona-fide 3D/NLTE CEMP-no stars are Halo stars, including 6 RV binaries and 10 with $A(\mathrm{C})_{\rm 1D} \ge 7.3$).
4. **Still Open:** Line-by-line homogeneous 3D/NLTE spectral re-analysis of $N \gtrsim 100$ CEMP-no stars (especially in UFDs and for N, O, Co, Ni), dense $Z=0\text{--}10^{-6}$ rotating mixing-and-fallback explosion grids bridging Roberti+24 and Choplin+18 alongside full unclipped Pop III mixing-and-fallback grids, and expanded multi-epoch RV + Gaia astrometric binary campaigns on $A(\mathrm{C}) \ge 7.0$ CEMP-no stars are required to resolve the single-vs.-two-event split, the sub-dominant spinstar fraction, and the UFD-vs.-Halo offset below $\pm 5\%$.

---

## 7. Reproduction Instructions & Artifacts

All files are self-contained and strictly offline-reproducible (~8.4 min on 1 CPU thread, $< 1$ GB RAM, bit-exact deterministic seeding):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 run_analysis.py
```

**Deliverables:**
- [run_analysis.py](file://run_analysis.py) — End-to-end deterministic analysis, 7 unit tests, Gibbs + `emcee` samplers, mock calibration, multi-seed convergence, and full 1D/3D sensitivity sweeps and plotting.
- [cemp_no_master.csv](file://data/cemp_no_master.csv) — Audited, deduplicated 117-star CEMP-no catalog (with Placco+14 C corrections and RV binary status).
- [yields_master.parquet](file://data/yields_master.parquet) — Standardized, beta-decay-verified 5,877-model massive-star yield table.
- [results_summary.json](file://results_summary.json) — Complete numerical summary of all tables, tests, posteriors, 20-star sensitivity matrices, and residuals.
- [per_star_posteriors_1DLTE.csv](file://per_star_posteriors_1DLTE.csv) & [per_star_posteriors_3DNLTE.csv](file://per_star_posteriors_3DNLTE.csv) — Star-by-star log-evidences, posterior probabilities, best-fit models, and dilution masses (1D LTE and Table-2-anchored `3D_CFe_T2_NLTE`).
- [channel_fractions_summary.png](file://figures/channel_fractions_summary.png) & [calibration_and_residuals.png](file://figures/calibration_and_residuals.png) — Summary figures.

---

## 8. Primary References (Directly Opened & Verified)
1. Amarsi, A. M. et al. (2019), VizieR `J/A+A/630/A104` (3D NLTE C and O abundance grids).
2. Arentsen, A. et al. (2019), VizieR `J/A+A/621/A108` (Binarity among CEMP-no stars).
3. Bergemann, M., Pickering, J. C., & Gehren, T. (2010), `arXiv:0909.2178` (Co I/Co II NLTE abundance corrections in metal-poor stars, Table 4).
4. Bergemann, M. et al. (2019), `arXiv:1905.05200` (3D/1D NLTE Mn I line formation in metal-poor dwarfs and giants).
5. Chiti, A. et al. (2018), VizieR `J/ApJ/857/74` (Tucana II UFD high-resolution abundances).
6. Chiti, A. et al. (2023), `arXiv:2205.01740` (Extended Tucana II UFD chemical abundances).
7. Choplin, A. et al. (2018), `arXiv:1807.06974` & VizieR `J/A+A/618/A133` (Rotating massive star yields at $Z=10^{-3}$ with variable mass cut).
8. Collet, R., Asplund, M., & Trampedach, R. (2007), `arXiv:astro-ph/0703652` (3D hydrodynamical red giant simulations: CH, NH, OH 3D–1D LTE corrections $-0.5\text{ to }-1.0$ dex at $[\mathrm{Fe/H}]=-3$).
9. Dixon, D., Hansen, T. T., Placco, V. M., Beers, T. C. et al. (2026), `arXiv:2607.13020` (Binary fraction of CEMP-no stars vs. $A(\mathrm{C}) = 7.3$).
10. Dobrovolskas, V. et al. (2013), `arXiv:1310.7791` (3D hydrodynamical CO5BOLD red giant abundance corrections for NH, OH, CH, and atomic lines, §4.3).
11. Eitner, P. et al. (2023), `arXiv:2206.10258` (Ni I 1D NLTE abundance corrections in metal-poor stars, §2.2 & Fig. 2).
12. Frebel, A. et al. (2014), `arXiv:1403.6116` & VizieR `J/ApJ/786/74` (Segue 1 UFD chemical abundances).
13. Hansen, T. T. et al. (2016), `arXiv:1511.08197` (Radial-velocity monitoring of 24 CEMP-no stars).
14. Heger, A. & Woosley, S. E. (2010), `arXiv:0803.3161` & VizieR `J/ApJ/724/341` (Pop III core-collapse SN nucleosynthesis yields).
15. Ji, A. P. et al. (2020), VizieR `J/ApJ/889/27` (Carina II and Carina III UFD abundances).
16. Klessen, R. S. & Glover, S. C. O. (2023), `arXiv:2303.12500` (ARA&A review of Pop III star formation and chemical signatures).
17. Limongi, M. & Chieffi, A. (2018), `arXiv:1805.09640` & VizieR `J/ApJS/237/13` (Set R massive-star rotating yields; beta-decay verified against `NuGrid/NuPyCEE`).
18. Lind, K., Asplund, M., Barklem, P. S., & Belyaev, A. K. (2011), `arXiv:1102.2160` (Na I 1D NLTE line formation in late-type metal-poor dwarfs and giants: $-0.1\text{ to }-0.2$ dex for weak lines, $> 0.5$ dex for saturated lines).
19. Lind, K. & Amarsi, A. M. (2024), `arXiv:2401.00697` (ARA&A review of 3D NLTE stellar abundance analysis, §§3.3.2–3.3.4).
20. Norris, J. E. & Yong, D. (2019), `arXiv:1905.04810` (3D/NLTE C and Fe abundance corrections for CEMP-no stars, §§3.1–3.3, 4.1).
21. Placco, V. M. et al. (2014), `arXiv:1410.2223` & VizieR `J/ApJ/797/21` (Evolutionary carbon-depletion corrections for metal-poor giants).
22. Placco, V. M. et al. (2026), `arXiv:2601.15974` (HE 0144-4657 at $[\mathrm{Fe/H}]=-4.11$, Table 2 1D NLTE values for Na, Mg, Al, Si, Ca, Ti, Cr, Mn, Fe).
23. Roberti, L., Limongi, M., & Chieffi, A. (2024), `arXiv:2312.02942` (Zero- and ultra-low-metallicity rotating massive-star yields).
24. Rossi, M. et al. (2024), `arXiv:2406.12960` (Boötes I UFD Pop III chemical-enrichment modeling).
25. Sitnova, T. M. et al. (2022), `arXiv:2205.05819` (Zn I 1D NLTE abundance corrections in metal-poor reference stars, Table 2 & §6).
26. Yoon, J. et al. (2016), VizieR `J/ApJ/833/20`; Yoon, J. et al. (2019), `arXiv:1904.02758` (CEMP-no $A(\mathrm{C})$ morphology Groups II/III and binary compilation).
27. Zhao, G. et al. (2016), `arXiv:1610.00193` (Sc II 1D NLTE abundances in metal-poor stars down to $[\mathrm{Fe/H}]=-2.62$, Table 3).

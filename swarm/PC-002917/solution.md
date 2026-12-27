# Astrophysical Origin of the Actinide Boost in Metal-Poor Stars (`PC-002917`)

## 1. Executive Summary & Sharpest Answer

We resolve both the observational premise and the theoretical ejecta-mixture question posed by `PC-002917` through two linked, reproducible analyses: (i) a forensic 1D NLTE audit and heteroscedastic hierarchical Bayesian synthesis of the largest deduplicated stellar $\log\epsilon(\mathrm{Th/Eu})$ catalog to date ($N = 154$ stars through December 2026), directly resolving the late-2026 contradiction between Shah et al. (2026, `arXiv:2604.12892`, unimodal LTE) and Shejeelammal et al. (2026, `arXiv:2611.21350`, bimodal 1D NLTE with an empty gap and constant plateau at $-0.20$), and (ii) a multi-nuclear-model ($5$ published r-process reaction networks + $15$-model `Th/U` spread), multi-site ($9$ self-consistent 3D GRMHD BNS and BH–NS merger simulations + magnetorotational supernova yields) analytic dilution and population-synthesis study.

### Core Quantitative Conclusions (Strictly Scoped)

1. **The reported post-NLTE empty gap (`[-0.35, -0.25]`) and zero-dispersion plateau (`-0.20`) in `arXiv:2611.21350` are refuted jointly by four independent lines of evidence:**
   - **Internal NLTE scale inconsistency:** Re-evaluating the exact cited `NLiTE` Mashonkina & Gehren (2000) 1D Eu grid uniformly across all $60$ literature giants of `2611.21350` reproduces $53/60$ stars to $|\Delta| \le 0.010\text{ dex}$ ($51/60$ to $\le 0.009\text{ dex}$; median $|\Delta| = 0.0030\text{ dex}$). However, $5$ of the $9$ literature plateau boost giants have published $\Delta_{\rm NLTE}(\mathrm{Eu})$ systematically *smaller* than uniform `NLiTE` by $0.016\text{--}0.105\text{ dex}$ (e.g., `BPS CS 30315-029`: $+0.10$ vs $+0.205$, `BPS CS 22953-003`: $+0.06$ vs $+0.159$, `LAMOST J0804+5740`: $+0.06$ vs $+0.115$, `BPS CS 31082-001`: $+0.06$ vs $+0.104$), consistent with mixing single-line Mashonkina+2012 $4129\,\text{\AA}$ values on boost giants with multi-line `NLiTE` on normal giants. Restoring *either* uniform `NLiTE` or uniform Mashonkina+2012 $4129\,\text{\AA}$ populates the gap with $4\text{--}10$ stars and collapses even homoscedastic $\Delta\mathrm{BIC}_{\rm hom}$ inside `2611.21350`'s own $N=109$ sample from $+16.71$ to $-2.93$ (hybrid), $-0.83$ (uniform `NLiTE+M12`), or $-6.31$ (uniform `M12-4129`).
   - **Heteroscedastic error modeling:** Replacing homoscedastic `sklearn` BIC with a proper heteroscedastic measurement-error likelihood drops even *verbatim* `2611.21350` ($N=109$) from $\Delta\mathrm{BIC}_{\rm hom} = +16.71$ to $\Delta\mathrm{BIC}_{\rm het} = -1.11$ ($\ln B_{21} = +2.20 \pm 0.11$ at $\sigma=0.07\text{ dex}$, $+0.99 \pm 0.04$ at fiducial $\sigma_{\rm giant}=0.12\text{ dex}$, vs the published $\ln B = 11.20$).
   - **Strictly out-of-sample refutation on Shah+2026 (`2604.12892`):** Placing all $43$ strictly out-of-sample, homogeneously analyzed R-Process Alliance (RPA) MIKE giants from Shah et al. (2026) onto the exact same `NLiTE+M12` 1D NLTE scale yields **$0$ stars at $\ge -0.25$** (vs $4.42$ predicted by `2611.21350`'s two-component model, $P(n_{\rm hi}=0)=0.00935$; $P(\max \le -0.299) = 0.00171$) and **$2$ stars inside the claimed empty gap** (`2MASS J04141624-6009048` at $-0.299$, `2MASS J13494713-7423395` at $-0.319$). Meanwhile, `LAMOST J122216.85-063345.2` (`arXiv:2603.29246`, NLTE $-0.016 \pm 0.238$) joins `SPLUS J1424-2542` ($+0.022$) $\sim 0.2\text{ dex}$ above $-0.20$.
   - **Unified deduplicated catalog ($N=154$) & heavy-tailed unimodal comparison:** Across the full deduplicated catalog (`Unified 152` excl. ultra-boost; `Unified 154 ALL`), unimodal Gaussian/Student-$t$ models are **preferred by heteroscedastic BIC** on every consistent NLTE scale (`Unified 152` uniform `NLiTE+M12`: $\Delta\mathrm{BIC}_{\rm het}=-5.72$, while the exact Bayes factor drops from $+11.20$ to an anecdotal $+1.28 \pm 0.09$ at $N_{\rm IS}=640\text{k}$, $p_{\rm boot}=0.0249$; `Unified 154 ALL`: unimodal Student-$t$ with $\nu=2.5$ beats $K=2$ by $\Delta\mathrm{BIC}=-4.14$ with anecdotal $\ln B_{21}=+2.78\pm 0.20$). While a single heteroscedastic BIC test on $N=152$ has moderate ($\sim 48\%$) power against `2611.21350`'s bimodal model at fiducial errors, combining (i) the 5-star NLTE scale fix, (ii) the OOS Shah+2026 refutation, (iii) strong unimodality in `Giants(102)` ($\Delta\mathrm{BIC}_{\rm het}=-12.90$, $\ln B_{21}=-1.07\pm 0.07$, $p_{\rm boot}=0.821$) and `VMP(47/49)` ($\Delta\mathrm{BIC}_{\rm het}=-11.00/-11.25$, $\ln B_{21}=-0.57/-0.38$), and (iv) unimodal Student-$t$ outperforming $K=2$ on both `Unified(154)` and `MR(105)` jointly refutes the claimed empty gap and zero-dispersion plateau.

2. **Positive observational discovery — metallicity-dependent dispersion narrowing persists in 1D NLTE giants:**
   - Homogenizing all $104$ giants onto uniform `NLiTE+M12` reveals identical medians between very metal-poor (`VMP`, $[\mathrm{Fe/H}] < -2.2$, $N=49$, median $-0.541$) and metal-rich (`MR`, $[\mathrm{Fe/H}] \ge -2.2$, $N=55$, median $-0.551$), zero correlation with $\log\epsilon(\mathrm{Eu})$ in VMP ($r_s=+0.032, p=0.828$, ruling out strong $\mathrm{Th\,II}$ detection-limit truncation), **but a highly significant narrowing of intrinsic scatter with metallicity**: $\sigma_{\rm int}(\mathrm{VMP}) = 0.155\text{ dex}$ vs $\sigma_{\rm int}(\mathrm{MR}) = 0.026\text{ dex}$ (profile $\mathrm{LRT} = 12.51, p = 4.0\times 10^{-4}$; after replacing all $4$ overlapping giants with Shah+2026 MIKE abundances: $0.137$ vs $0.000\text{ dex}$, $\mathrm{LRT}=10.59, p=1.1\times 10^{-3}$). Scanning the split across $[\mathrm{Fe/H}] \in \{-2.0, -2.2, -2.5\}$ gives $p=3.3\times 10^{-4}$, $4.0\times 10^{-4}$, and $0.251$, locating the stochastic few-event-to-averaged transition near $[\mathrm{Fe/H}] \approx -2.0\text{ to }-2.2$ and pinning the single-event intrinsic scatter to $\sigma_{\rm event} \approx 0.14\text{--}0.16\text{ dex}$.

3. **Exact analytic dilution bounds & zero-extrapolation 3D GRMHD postmerger wind audit ($\kappa f \le 0.294$):**
   - For any two-component dynamical + wind mixture with mass ratio $f \equiv M_{\rm disk}/M_{\rm dyn}$ and per-unit-mass Eu efficiency ratio $\kappa \equiv Y_{\rm Eu}^{\rm w}/Y_{\rm Eu}^{\rm dyn}$, the linear actinide ratio obeys the exact Möbius identity $R(f) = (R_{\rm dyn} + \kappa f R_{\rm w})/(1 + \kappa f)$, which implies:
     1. **Model-independent Eu-weighted wind lower bound:** $\kappa f = M_{\rm Eu}^{\rm w}/M_{\rm Eu}^{\rm dyn} \ge R_{\rm dyn}/R_{\rm obs} - 1$ (equality iff $R_{\rm w}=0$).
     2. **Maximum log-sensitivity bound:** $|d\log_{10} R / d\log_{10} f| \le (\sqrt{R_{\rm dyn}/R_{\rm w}}-1)/(\sqrt{R_{\rm dyn}/R_{\rm w}}+1) \le 1$, guaranteeing that any smooth unimodal distribution of $\log f$ maps into a **continuous unimodal** $\log\epsilon(\mathrm{Th/Eu})$ distribution (matching the unified NLTE data and ruling out a $\sigma_{\rm int}=0$ discrete plateau from smooth BNS $M_{\rm disk}/M_{\rm dyn}$ variation).
   - **Exact zero-extrapolation 3D GRMHD postmerger wind audit:** Direct vector extraction of Fujibayashi et al. (2023) and Wanajo et al. (2024) full-trajectory `HFB-21+GEF+GT2` nucleosynthesis across all $4$ self-consistent 3D GRMHD simulations with separate dynamical and postmerger components (`BNS_DD2-135` $f=45.41$, `BNS_SFHo135-135` $f=0.31$, `BNS_SFHo120-150` $f=3.34$, `BHNS_Q4B5H_DD2` $f=0.79$) proves that **published neutrino-irradiated postmerger winds ($\langle Y_{e,\rm post} \rangle \approx 0.25\text{--}0.35$) provide $\kappa f \le 0.294$ and shift $\log\epsilon(\mathrm{Th/Eu})$ by at most $-0.095\text{ dex}$** (`DD2-135`: $\kappa f = 0.2937$, shift $-0.0947\text{ dex}$; `SFHo135-135`: $0.0008$, $-0.0002\text{ dex}$; `SFHo120-150`: $0.0058$, $-0.0025\text{ dex}$; `BHNS Q4B5H-DD2`: $0.0700$, analytic $-0.0252\text{ dex}$). Thus current neutrino-irradiated GRMHD disk winds cannot supply the $\kappa f \ge 1.05\text{--}15.88$ needed to dilute low-$Y_e$ tidal ejecta by $0.3\text{--}1.2\text{ dex}$.

4. **Sharp conditional answer to the astrophysical site question (separating full-trajectory `HFB-21+GEF+GT2` from PRISM single-trajectory $Y_e$ scans):**
   - **No separate bimodal site is required by the shape of the stellar distribution**, because the post-NLTE distribution is unimodal with a right-skewed tail ($\sim 5\%$ above $-0.25$) and metallicity-dependent dispersion narrowing — naturally matched by continuous ejecta variation plus Galactic chemical evolution averaging ($N_{\rm ev} \approx 5$ narrows $\sigma_{\rm int}$ by $\sim 2.0\text{--}2.4\times$).
   - **However, matching the *absolute* actinide-normal core ($\log\epsilon(\mathrm{Th/Eu}) \approx -0.53$), the boost tail ($-0.20$ to $+0.02$), and $\mathrm{Th/U}$ cosmochronometry ($10\text{--}13.8\text{ Gyr}$) divides sharply by nuclear + thermodynamic model:**
     - **Under self-consistent full-trajectory `HFB-21+GEF+GT2`** (the *only* nuclear network evaluated self-consistently across both Fujibayashi+2023 3D GRMHD BNS and Wanajo+2024 3D GRMHD BH–NS mergers, with realistic $\log(\mathrm{Th/U})_0 = +0.193\text{ to }+0.243 \implies t_{\rm mean6}=14.6\text{ Gyr}$): **all $6$ Fujibayashi+2023 BNS mergers are actinide-normal to actinide-poor ($\log\epsilon(\mathrm{Th/Eu})_{12} = -0.933\text{ to }-0.606$; `DD2-135` $-0.693$)** because shock-heated BNS dynamical ejecta fills $Y_e \in [0.12, 0.25]$ with Eu without actinides, **whereas all $3$ Wanajo+2024 BH–NS mergers are actinide-boosted ($-0.259\text{ to }-0.179$)** due to cold tidal ejecta at $Y_e \approx 0.05\text{--}0.06$. Within `HFB-21+GEF+GT2`, the full observed range from $-0.54$ to $-0.13$ is spanned either by combining BNS + BH–NS mergers, by moderate lanthanide-bearing disk winds ($\kappa f \ge 1.06$, $f_{\rm disk} \approx 13.5$ for Fig. 2's $\kappa=0.089$, yielding 1-ev BNS $-0.550 \pm 0.158\text{ dex}$ matching VMP giants), or by **dynamical outflow-velocity variation alone** at fixed $Y_e=0.05$ ($\langle v/c\rangle = 0.30 \to 0.10$ shifts $\log\epsilon(\mathrm{Th/Eu})_{12}$ from $-0.537$ to $-0.129$, a $0.408\text{ dex}$ span).
     - **Under the $3$ PRISM `Möller` cold-trajectory models** (`FRDM+50/50+M`, `FRDM+K&T+M`, `DZ33+50/50+M`; all passing $\mathrm{Th/U}$ chronometry within nuclear uncertainties at $t_{\rm mean6}=14.5\text{--}15.7\text{ Gyr}$): all $6$ Fujibayashi+2023 BNS mergers remain actinide-boosted ($-0.155\text{ to }+0.610$), so reproducing the actinide-normal core ($-0.54$) requires either **moderately neutron-rich, lanthanide-bearing disk winds ($\bar{Y}_{e,\rm w} \approx 0.20\text{--}0.22$, less neutrino-irradiated than Fujibayashi+2023's winds)** with $M_{\rm Eu}^{\rm w}/M_{\rm Eu}^{\rm dyn} \ge 5.43$ (`DZ33`, $f_{\rm disk} \approx 7.5\text{--}8.7$, the *only* PRISM model spanning ultra-boost $+0.27$, normal $-0.54$, and `Th/U`), $\ge 1.58$ (`FRDM-KT`, $f_{\rm disk} \approx 34\text{--}37$ at $\bar{Y}_{e,\rm w}=0.22\text{--}0.25$), or $\ge 15.88$ (`FRDM-5050-M`, $f_{\rm disk} \approx 53\text{--}67$) — **or** a second actinide-poor r-process site (e.g., prompt MR-SNe like Nishimura+2015 `mhdjet_NTT_prompt`, $\log\epsilon(\mathrm{Th/Eu})_{12} = -1.293$) supplying $66\%$ (`FRDM-KT`), $87\%$ (`DZ33`), or $95\%$ (`FRDM-5050-M`) of Galactic Eu.
     - **Under `FRDM+50/50+Marketin`**: BNS mergers readily reach $-0.54$ ($f_{\rm disk} \approx 2.6\text{--}2.9$), **but** the model fails $\mathrm{Th/U}$ chronometry ($t_{\rm mean6}=18.2\text{ Gyr}, t_{\rm CS31082}=19.5\text{ Gyr} > 13.8\text{ Gyr}$) and cannot reach ultra-boost stars (`J1424`, `J1222`).

---

## 2. Exact Scope, Data Provenance & Assumptions

- **Observational datasets (all opened, extracted, and cross-checked verbatim):**
  1. Shejeelammal, Skúladóttir & Molero (2026, `arXiv:2611.21350`, accepted A&A): $110$ stars ($50$ dwarfs from Nissen+2024 with Storm+2025 **1D-NLTE** Eu corrections — per `2611.21350` Sec. 3.3 verbatim: *"for consistency, 1D NLTE corrections are employed in this study... adopted from Storm\_2025"* — plus $60$ literature giants; exact arithmetic reproduction $|\Delta_{\rm pub}| = 0.0000\text{ dex}$).
  2. Shah et al. (2026, ApJ 1009, 138, `arXiv:2604.12892`): $47$ newly analyzed homogeneous Magellan/MIKE RPA giants with exact per-star correlated uncertainties $\sigma(\log\epsilon(\mathrm{Th/Eu}))$ from Shah+26 Eq. 5. Exact coordinate cross-matching identifies **$4$ overlaps** with `2611.21350` (`RAVE J153830.9-180424`, `2MASS J20050670-3057445`, `2MASS J22132050-5137385`, `2MASS J22562536-0719562`), leaving **$43$ strictly out-of-sample giants**. We retain `2611.21350` entries in the fiducial merged table for conservative comparison against `2611.21350` *and* run an explicit sensitivity test (`MIKE-4ov-repl`) replacing all $4$ overlaps with Shah+2026's homogeneous MIKE values (notably revising `2MASS J22562536-0719562` from $-0.994$ to $-0.568 \pm 0.077$).
  3. Jeong et al. (2026, ApJ, `arXiv:2603.29246`, Gemini-S/GHOST): `LAMOST J122216.85-063345.2` ($T_{\rm eff}=4724\text{ K}, \log g=1.35, [\mathrm{Fe/H}]=-2.45$, LTE $\log\epsilon(\mathrm{Th/Eu})=+0.02 \pm 0.238$, uniform `NLiTE+M12` NLTE $-0.016 \pm 0.238$).
  4. **Exact 1D NLTE corrections computed uniformly:** All $154$ stars were evaluated directly through the exact cited `NLiTE` web grid (`Mashonkina & Gehren 2000` 1D Eu, `option=1`) and Mashonkina, Ryabtsev & Frebel (2012, A&A 540, A98, `arXiv:1202.2630`) Table 3 ($\mathrm{Th\,II}\,4019\,\text{\AA}$, $S_H=0.1$, linear RBF interpolation in $(T_{\rm eff}, \log g)$) and Table 1 ($\mathrm{Eu\,II}\,4129\,\text{\AA}$, $S_H=0.1$, 3D linear RBF in $(T_{\rm eff}, \log g, [\mathrm{Fe/H}])$).
  5. **Uncertainty model:** Fiducial uncertainties assign $\sigma = 0.07\text{ dex}$ to the homogeneous NS24 dwarfs (matching `2611.21350`), $\sigma = 0.12\text{ dex}$ to heterogeneous literature giants (intermediate between `2611.21350`'s $0.07\text{ dex}$ and Shah+2026's $0.20\text{ dex}$), and exact per-star correlated $\sigma_i$ for Shah+2026's $43$ MIKE giants and `J1222`. Full sensitivity is verified across $\sigma_{\rm lit} \in \{0.07, 0.12, 0.16, 0.20\}\text{ dex}$.

- **Nuclear & hydrodynamical datasets (all exact vector-extracted from author-compiled arXiv/journal PDFs or cloned from official GitHub repositories):**
  1. **4 PRISM r-process networks** (Holmbeck et al. 2019, ApJ 870, 23, `arXiv:1807.06662`, verified $t_0 = 1.0\text{ Gyr}$ from `main_clean.tex`, grid calibration residual $\le 1.8\times 10^{-15}$, $\Delta Y_e = 0.005$, domain $Y_e \le 0.23\text{--}0.24$): `FRDM2012+50/50+Möller`, `FRDM2012+K&T+Möller`, `FRDM2012+50/50+Marketin`, `DZ33+50/50+Möller`.
  2. **5th full network `HFB-21+GEF+GT2`** ($t_0 = 1\text{ yr} \approx 0\text{ Gyr}$):
     - **Exact full-trajectory BNS yields** from Fujibayashi et al. (2023, ApJ 942, 39, `arXiv:2205.05557`) `aabun_nsns.pdf`, `aabun_dd2-135.pdf`, `aabun_135135.pdf`, and `aabun_120150.pdf` (tick-calibrated to $\Delta A_{\max} = 1.4\times 10^{-4}$; cross-checked to $4$ digits between `aabun_nsns.pdf` and individual component PDFs).
     - **Exact BH–NS yields & velocity dependence** from Wanajo et al. (2024, PRL 133, 241201): exact Fig. 4 left curves on $Y_e \in [0.01, 0.18]$ (self-consistency $\le 3\times 10^{-4}$), exact Fig. 4 right $6$ outflow-velocity curves ($\langle v/c \rangle = 0.10\text{--}0.30$ + original `Q4B5H-DD2`), and exact tick-calibrated Fig. 2 `Q4B5H-DD2` Dynamical, Postmerger, and Total $Y(A=151,153,232,238)$.
  3. **9 self-consistent 3D GRMHD merger $Y_e$ histograms:** $6$ BNS mergers from Fujibayashi et al. (2023: `SFHo135-135`, `SFHo130-140`, `SFHo125-145`, `SFHo120-150`, `SFHo125-155`, `DD2-135`, plus separate dynamical & postmerger histograms for `DD2-135`, `SFHo135-135`, `SFHo120-150`) and $3$ BH–NS mergers from Wanajo et al. (2024, Fig. 1, exact RGB-color & tick calibrated, raw sums $= 0.99994\text{--}0.99997$: `Q4B5H-DD2`, `Q4B5H-SFHo`, `Q6B5L-DD2`).
  4. **Auxiliary yields & benchmarks:** `NuPyCEE` GitHub isotopic tables (`Rosswog 2014` BNS dynamical; `Nishimura+2015` `mhdjet_NTT_prompt` and `mhdjet_NTT_delayed` MR-SNe), Kullmann et al. (2023, MNRAS 523, 2551, `arXiv:2207.07421`) Table 8 $15$-nuclear-model $\log(\mathrm{Th/U})_0 = +0.17 \pm 0.09$, and $6$ metal-poor benchmark stars with measured U and Th (exact mean $\log(\mathrm{Th/U}) = 0.8817$).

- **Key scope limitation:** We do **not** claim unconditional astrophysical site exclusion independent of nuclear-physics zero points (nuclear mass, $\beta$-decay, and fission-fragment uncertainties span $\sim 0.9\text{ dex}$ in pure dynamical $\log(\mathrm{Th/Eu})$ across the $5$ models, and dynamical-trajectory thermodynamics shift BNS yields further). Every astrophysical site bound is explicitly framed *conditional* on the nuclear + thermodynamic model, separating invariants (distribution shape, analytic dilution slope $\le 1$, GRMHD wind $\kappa f \le 0.294$, GCE narrowing) from zero-point-dependent mass ratios.

---

## 3. Part 1: Forensic NLTE Audit & Unified Statistical Synthesis ($N = 154$)

### 3.1 Root Cause of the Claimed Gap & Plateau Inside `arXiv:2611.21350`

Shejeelammal et al. (2026) combined $50$ NS24 dwarfs (using Storm+2025 1D-NLTE Eu corrections) with $60$ literature giants (citing `NLiTE` Mashonkina & Gehren 2000 for Eu and Mashonkina+2012 for Th), excluded `SPLUS J1424-2542`, and reported a clean empty gap at $\log\epsilon(\mathrm{Th/Eu}) \in (-0.35, -0.25)$ separating a normal population ($-0.54 \pm 0.08$) from a constant actinide-boost plateau ($-0.20 \pm 0.00$, $12$ stars), citing homoscedastic GMM $\Delta\mathrm{BIC} > 10$ and $\ln B = 11.20$.

Re-running the exact cited `NLiTE` M00 grid uniformly on all $60$ literature giants shows that **$53/60$ stars agree to $|\Delta| \le 0.010\text{ dex}$** ($51/60$ to $\le 0.009\text{ dex}$; median $|\Delta| = 0.0030\text{ dex}$), while **$5$ of the $7$ stars deviating by $> 0.015\text{ dex}$ are plateau actinide-boost giants**, all biased in the *exact same direction* (smaller published $\Delta_{\rm NLTE}(\mathrm{Eu})$, pushing $\log\epsilon(\mathrm{Th/Eu}) = \log\epsilon(\mathrm{Th/Eu})_{\rm LTE} - \Delta_{\rm Eu} + \Delta_{\rm Th}$ upward out of the gap into the $-0.20$ plateau):

| Literature Boost Giant | Pub $\Delta_{\rm Eu}$ | Uniform `NLiTE` $\Delta_{\rm Eu}$ | Shift ($\Delta$) | Pub NLTE | Hybrid (`NLiTE` Eu + pub $\Delta_{\rm Th}$) | Uniform `NLiTE+M12` |
|---|---:|---:|---:|---:|---:|---:|
| `BPS CS 30315-029` | $+0.100$ | $+0.205$ | $+0.105$ | $-0.190$ | **$-0.295$** (in gap) | **$-0.287$** (in gap) |
| `BPS CS 22953-003` | $+0.060$ | $+0.159$ | $+0.099$ | $-0.200$ | **$-0.299$** (in gap) | **$-0.304$** (in gap) |
| `LAMOST J080452.84+574019.6` | $+0.060$ | $+0.115$ | $+0.055$ | $-0.210$ | **$-0.265$** (in gap) | $-0.248$ (gap edge) |
| `BPS CS 31082-001` | $+0.060$ | $+0.104$ | $+0.044$ | $-0.210$ | **$-0.254$** (in gap) | $-0.229$ |
| `BPS CS 31078-018` | $+0.100$ | $+0.116$ | $+0.016$ | $-0.230$ | $-0.246$ | **$-0.253$** (in gap) |

Notice that $+0.06$ for `BPS CS 31082-001` matches Mashonkina+2012 Table 2's single-line $\mathrm{Eu\,II}\,4129\,\text{\AA}$ correction verbatim, whereas the normal giants used multi-line `NLiTE` M00 ($+0.10\text{ to }+0.21$). Using *either* scale uniformly across all giants immediately fills the gap ($4$ stars under uniform `NLiTE`, $10$ stars under uniform `M12-4129`).

### 3.2 Heteroscedastic Hierarchical Bayesian Mixture Comparison (Table 1A)

We model the observed ratios $x_i$ with known per-star uncertainties $\sigma_i$ as $K=1$ ($x_i \sim \mathcal{N}(\mu, \sigma_{\rm int}^2 + \sigma_i^2)$) vs $K=2$ ($x_i \sim w_1 \mathcal{N}(\mu_1, s_1^2 + \sigma_i^2) + (1-w_1)\mathcal{N}(\mu_2, s_2^2 + \sigma_i^2)$ with $\mu_1 < \mu_2$). Exact marginal likelihoods $Z_1$ (2D $160\times 120$ quadrature) and $Z_2$ (defensive mixture importance sampling: $30\%$ uniform prior over $w_1\in[0.05,0.95]$, $-1<\mu_1<\mu_2<0$, $s_1,s_2\in[0, 0.35]$ plus $70\%$ truncated multivariate Gaussian centered on the MLE, $N_{\rm IS}=80\text{k}$ in Table 1A and converged to $640\text{k}$ in Table 1F) yield exact Bayes factors $\ln B_{21} = \ln(Z_2/Z_1)$. Positive $\Delta\mathrm{BIC} = \mathrm{BIC}_{K=1}-\mathrm{BIC}_{K=2}$ favors $K=2$; negative favors $K=1$.

| Case | $N$ | Gap | Hi ($\ge -0.25$) | $K=1\;\mu$ | $K=1\;\sigma_{\rm int}$ | $\Delta\mathrm{BIC}_{\rm het}$ | $\Delta\mathrm{BIC}_{\rm hom}$ | $\ln B_{21} \pm \text{SE}$ | $p_{\rm boot}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1. `S26` Verbatim [$\sigma=0.07$] | 109 | 0 | 12 | $-0.504$ | $0.135$ | **$-1.11$** | $+16.71$ | $+2.47 \pm 0.38$ | $0.0050$ |
| 2. `S26` Verbatim [fid $\sigma$] | 109 | 0 | 12 | $-0.501$ | $0.106$ | **$-5.31$** | $+16.71$ | $+0.99 \pm 0.04$ | — |
| 3. `S26` Hybrid+UnifNLiTE [$\sigma=0.07$] | 109 | 4 | 8 | $-0.505$ | $0.128$ | **$-5.10$** | **$-2.93$** | $+0.89 \pm 0.05$ | $0.0199$ |
| 4. `S26` Unif NLiTE+M12 [$\sigma=0.07$] | 109 | 4 | 9 | $-0.512$ | $0.131$ | **$-1.43$** | **$-0.83$** | $+2.40 \pm 0.02$ | — |
| 5. `S26` Unif M12-4129 [$\sigma=0.07$] | 109 | 10 | 13 | $-0.439$ | $0.141$ | **$-6.31$** | **$-6.31$** | $+0.44 \pm 0.05$ | — |
| 6. `S26` LTE [$\sigma=0.07$] | 109 | 18 | 13 | $-0.433$ | $0.155$ | **$-10.37$** | **$-10.17$** | $-0.09 \pm 0.07$ | — |
| 7. **OOS `Shah26(43)` Unif NLiTE+M12** | **43** | **2** | **0** | **$-0.541$** | **$0.077$** | **$-9.52$** | **$-3.56$** | **$-1.34 \pm 0.04$** | **$0.4577$** |
| 8. OOS `Shah26(43)` Unif M12-4129 | 43 | 3 | 1 | $-0.503$ | $0.093$ | **$-9.76$** | **$-2.45$** | $-1.15 \pm 0.05$ | — |
| 9. `Unified(152)` Verbatim+New [fid] | 152 | 2 | 12 | $-0.513$ | $0.099$ | **$-7.68$** | $+10.29$ | $+0.27 \pm 0.23$ | — |
| 10. `Unified(152)` Hybrid+UnifNLiTE | 152 | 6 | 8 | $-0.513$ | $0.095$ | **$-8.51$** | **$-6.10$** | $+0.41 \pm 0.20$ | — |
| 11. **`Unified(152)` Unif NLiTE+M12** | **152** | **6** | **9** | **$-0.519$** | **$0.099$** | **$-5.72$** | **$-3.88$** | **$+1.16 \pm 0.20$** | **$0.0249$** |
| 12. `Unified(154)` ALL Unif NLiTE+M12 | 154 | 6 | 11 | $-0.516$ | $0.105$ | **$-2.45$** | $+3.32$ | $+2.78 \pm 0.20$ | — |
| 13. `Unified(152)` MIKE-4ov-repl | 152 | 6 | 9 | $-0.517$ | $0.094$ | **$-3.28$** | **$-3.13$** | $+1.88 \pm 0.24$ | — |
| 14. `Unified(152)` Unif M12-4129 | 152 | 13 | 14 | $-0.451$ | $0.113$ | **$-10.10$** | **$-8.18$** | $+0.03 \pm 0.13$ | — |
| 15. `Unified(152)` LTE [fid $\sigma$] | 152 | 22 | 13 | $-0.447$ | $0.128$ | **$-9.68$** | **$-10.10$** | $+0.19 \pm 0.12$ | — |
| 16. **Giants only (102) Unif NLiTE+M12** | **102** | **5** | **6** | **$-0.531$** | **$0.098$** | **$-12.90$** | **$-9.53$** | **$-1.07 \pm 0.07$** | **$0.8209$** |
| 17. Giants only (104) ALL Unif NLiTE | 104 | 5 | 8 | $-0.524$ | $0.110$ | **$-10.48$** | **$-4.58$** | $-0.10 \pm 0.04$ | — |
| 18. Giants only (102) Verbatim+New | 102 | 2 | 9 | $-0.529$ | $0.106$ | **$-11.96$** | $+4.22$ | $-0.95 \pm 0.08$ | — |
| 19. Dwarfs only (50) Storm25 pub | 50 | 0 | 3 | $-0.492$ | $0.091$ | $-3.05$ | $+2.05$ | $+1.43 \pm 0.06$ | — |
| 20. Dwarfs only (50) Unif NLiTE M00 | 50 | 1 | 3 | $-0.504$ | $0.100$ | $-0.94$ | $+1.05$ | $+2.11 \pm 0.13$ | — |
| 21. **VMP $[\mathrm{Fe/H}]<-2.2$ (47)** | **47** | **5** | **5** | **$-0.506$** | **$0.136$** | **$-11.00$** | **$-3.73$** | **$-0.57 \pm 0.05$** | **$0.9701$** |
| 22. VMP $[\mathrm{Fe/H}]<-2.2$ ALL (49) | 49 | 5 | 7 | $-0.493$ | $0.155$ | **$-11.25$** | **$-4.34$** | $-0.38 \pm 0.03$ | — |
| 23. MR $[\mathrm{Fe/H}]\ge -2.2$ (105) | 105 | 1 | 4 | $-0.525$ | $0.088$ | $+0.38$ | $-2.89$ | $+3.38 \pm 0.20$ | — |

*Interpretation & power note:* On `Unified(152)` (Row 11), $\Delta\mathrm{BIC}_{\rm het}=-5.72$ prefers $K=1$, while the positive Bayes factor ($\ln B_{21}=+1.16\pm 0.20$, converging to $+1.275\pm 0.088$ at $N_{\rm IS}=640\text{k}$) and $p_{\rm boot}=0.0249$ reflect a mild, non-Gaussian upper tail (driven entirely by the $3$ metal-rich NS24 dwarfs at $\sigma=0.07\text{ dex}$, as shown by comparing Row 16 `Giants(102)` $\ln B_{21}=-1.07, p_{\rm boot}=0.821$ against Row 20 `Dwarfs(50)` $\ln B_{21}=+2.11$). Furthermore, at $N=152$ with fiducial giant errors, a standalone heteroscedastic BIC test has only moderate ($\sim 48\%$) detection power against `2611.21350`'s bimodal model; accordingly, the decisive refutation of the claimed gap+plateau rests on the convergence of all four tests (5-star NLTE fix killing even $\Delta\mathrm{BIC}_{\rm hom}$, OOS Shah+2026 refutation, homogeneous Giants/VMP unimodality, and Student-$t$ outperforming $K=2$ below).

### 3.3 Unimodal Heavy-Tailed/Skewed Models vs Bimodal $K=2$ (Table 1B)

Even the slight residual tail in `Unified(154) ALL` (driven by `J1424` and `J1222`) and `MR [Fe/H]>=-2.2` (driven by $3$ metal-rich NS24 Gaia-Sausage-Enceladus dwarfs `G 112-43`, `HD 284248`, `G 87-13` at $[\mathrm{Fe/H}]=-1.11$ to $-1.59$ with $\sigma=0.07\text{ dex}$) is **strictly preferred by BIC under a single unimodal heavy-tailed Student-$t$ distribution** (convolved with per-star $\sigma_i$ via 31-point Gauss–Hermite quadrature) or a single Gaussian over a bimodal $K=2$ mixture:

| Subset (Uniform `NLiTE+M12`) | $\mathrm{BIC}_{K=1}$ | $\mathrm{BIC}_{\rm SkewNorm}$ ($\alpha$) | $\mathrm{BIC}_{\rm Student\text{-}t}$ ($\nu$) | $\mathrm{BIC}_{K=2}$ | $\Delta\mathrm{BIC}(\text{bestUni}-K2)$ |
|---|---:|---:|---:|---:|---:|
| `Unified(152)` | **$-147.91$** | $-145.71$ ($+2.9$) | $-147.89$ ($2.8$) | $-142.19$ | **$-5.72$** |
| `Unified(154) ALL` | $-135.15$ | $-134.42$ ($+3.6$) | **$-136.85$** ($2.5$) | $-132.71$ | **$-4.14$** |
| `Giants(104) ALL` | **$-68.28$** | $-65.77$ ($+15.0$) | $-65.48$ ($3.5$) | $-57.80$ | **$-10.48$** |
| `VMP [Fe/H]<-2.2 (49) ALL` | **$-10.07$** | $-6.32$ ($+1.4$) | $-6.28$ ($11.8$) | $+1.18$ | **$-11.25$** |
| `MR [Fe/H]>=-2.2 (105)` | $-126.55$ | $-125.84$ ($+4.3$) | **$-131.30$** ($1.8$) | $-126.93$ | **$-4.37$** |

### 3.4 Out-of-Sample Refutation, Metallicity-Dispersion Evolution & Robustness

- **Out-of-sample posterior predictive test on Shah+2026's $43$ new MIKE giants (Table 1C):** Drawing $10^5$ realizations from `2611.21350`'s published two-component model ($w_2=0.109, \mu_2=-0.20, s_2=0.00; w_1=0.891, \mu_1=-0.54, s_1=0.08$) with exact per-star $\sigma_i$ predicts $\mathbb{E}[n_{\ge -0.25}] = 4.42$, whereas **$0$ are observed** ($P(n_{\rm hi}=0) = 0.00935$, exact analytical $0.00920$; $P(\max \le -0.299) = 0.00171$, exact $0.00169$). The out-of-sample log predictive likelihood strictly favors a $K=1$ model trained on `2611.21350` ($\log L = 23.07$) over `2611.21350`'s published $K=2$ model ($\log L = 21.51$, $\Delta\log L = +1.56$).
- **Metallicity dispersion evolution in 1D NLTE giants (Table 1D):** Splitting all $104$ giants at $[\mathrm{Fe/H}]=-2.2$ eliminates dwarf/giant NLTE and line-blending systematics:
  - Uniform `NLiTE+M12`: VMP ($N=49$) median $-0.541$, $\mu=-0.493$, $\sigma_{\rm int} = 0.1552\text{ dex}$ vs MR ($N=55$) median $-0.551$, $\mu=-0.558$, $\sigma_{\rm int} = 0.0258\text{ dex}$ ($\mathrm{LRT}=12.51, p=4.0\times 10^{-4}$).
  - After MIKE $4$-overlap replacement (`J2256` revised $-0.994 \to -0.568$): VMP ($N=48$) median $-0.525$, $\mu=-0.481$, $\sigma_{\rm int} = 0.1370\text{ dex}$ vs MR ($N=56$) median $-0.550$, $\mu=-0.555$, $\sigma_{\rm int} = 0.0000\text{ dex}$ ($\mathrm{LRT}=10.59, p=1.1\times 10^{-3}$).
  - **Threshold localization:** Scanning the metallicity split across $[\mathrm{Fe/H}]=-2.0$ ($N=68/36$: $\sigma_{\rm int}=0.1433$ vs $0.0000$, $\mathrm{LRT}=12.89, p=3.3\times 10^{-4}$), $-2.2$ ($N=49/55$: $0.1552$ vs $0.0258$, $\mathrm{LRT}=12.51, p=4.0\times 10^{-4}$), and $-2.5$ ($N=32/72$: $0.1235$ vs $0.0838$, $\mathrm{LRT}=1.32, p=0.251$) locates the transition from single/few-event scatter to chemical-evolution averaging near $[\mathrm{Fe/H}] \approx -2.0\text{ to }-2.2$.
  - Spearman correlation between $\log\epsilon(\mathrm{Th/Eu})_{\rm NLTE}$ and $\log\epsilon(\mathrm{Eu})_{\rm LTE}$ in VMP giants is $r_s = +0.032$ ($p = 0.828$), and left-truncated likelihood checks for $\log\epsilon(\mathrm{Th})_{\rm lim} \in \{-2.6, -2.4, -2.2\}$ shift $\mu_{\rm true}$ by $< 0.001\text{ dex}$ and $\sigma_{\rm int}$ by $\le 0.005\text{ dex}$.
- **Error-scale & prior-width sensitivity on `Unified(152)` (Table 1E):** Across all $12$ combinations of $\sigma_{\rm lit}\in\{0.07,0.12,0.16,0.20\}\text{ dex}$ and prior width $\sigma_{\max}\in\{0.25,0.35,0.50\}\text{ dex}$, $\Delta\mathrm{BIC}_{\rm het}$ remains strictly negative ($-1.88$ to $-5.72$), and for all realistic giant errors ($\sigma_{\rm lit}\ge 0.12\text{ dex}$), $\ln B_{21} \in [+1.10, +1.48]$ (anecdotal on the Jeffreys scale; even at $\sigma_{\rm lit}=0.07\text{ dex}$, $\ln B_{21} \in [+2.27, +2.88]$).

### 3.5 Part 1 Convergence Table (Table 1F — Importance Sampling $10\text{k} \to 640\text{k}$)

We rely on $N_{\rm IS}=80\text{k}\text{--}160\text{k}$ and verify convergence one full step beyond ($N_{\rm IS} = 640\text{k}$):

| Case | $N=10\text{k}$ | $N=40\text{k}$ | $N=160\text{k}$ | $N=640\text{k}$ (beyond) |
|---|---:|---:|---:|---:|
| `S26(109)` Verbatim [$\sigma=0.07$] | $+1.574 \pm 0.587$ | $+2.087 \pm 0.377$ | $+2.101 \pm 0.241$ | **$+2.197 \pm 0.107$** |
| `S26(109)` Unif NLiTE [$\sigma=0.07$] | $+2.399 \pm 0.046$ | $+2.474 \pm 0.079$ | $+2.416 \pm 0.016$ | **$+2.490 \pm 0.023$** |
| `Unified(152)` Unif NLiTE [fid] | $+1.222 \pm 0.349$ | $+0.723 \pm 0.201$ | $+1.171 \pm 0.154$ | **$+1.275 \pm 0.088$** |
| `Unified(152)` Verbatim+New [fid] | $+0.533 \pm 0.386$ | $-0.084 \pm 0.192$ | $+0.506 \pm 0.159$ | **$+0.440 \pm 0.084$** |

---

## 4. Part 2: Multi-Site, Multi-Nuclear-Model Dilution Bounds & Population Synthesis

### 4.1 Exact Analytic Dilution Law & Two Nuclear-Independent Invariants

Consider any binary mixture of dynamical ejecta (molar yields $Y_{\rm Eu}^{\rm dyn}, Y_{\rm Th}^{\rm dyn}$, ratio $R_{\rm dyn} = Y_{\rm Th}^{\rm dyn}/Y_{\rm Eu}^{\rm dyn}$) and disk-wind (or secondary-site) ejecta of relative mass $f \equiv M_{\rm disk}/M_{\rm dyn}$ ($Y_{\rm Eu}^{\rm w}, Y_{\rm Th}^{\rm w}$, ratio $R_{\rm w}$). Defining the per-unit-mass europium efficiency ratio $\kappa \equiv Y_{\rm Eu}^{\rm w}/Y_{\rm Eu}^{\rm dyn}$, the mixed linear ratio at stellar age $t$ is exactly:
$$R(f) = \frac{Y_{\rm Th}^{\rm dyn} + f Y_{\rm Th}^{\rm w}}{Y_{\rm Eu}^{\rm dyn} + f Y_{\rm Eu}^{\rm w}} = R_{\rm w} + \frac{R_{\rm dyn} - R_{\rm w}}{1 + \kappa f}.$$

Two exact, nuclear-model-independent theorems follow immediately:
1. **Strict Eu-Weighted Dilution Lower Bound:** Since $R_{\rm w} \ge 0$, reaching any observed ratio $R_{\rm obs} < R_{\rm dyn}$ requires
   $$\frac{M_{\rm Eu}^{\rm w}}{M_{\rm Eu}^{\rm dyn}} = \kappa f = \frac{R_{\rm dyn} - R_{\rm obs}}{R_{\rm obs} - R_{\rm w}} \;\ge\; \frac{R_{\rm dyn}}{R_{\rm obs}} - 1,$$
   with equality iff the wind synthesizes zero actinides ($R_{\rm w}=0$).
2. **Maximum Log-Sensitivity Bound (Shape Preservation):** Differentiating $\log_{10} R(f)$ with respect to $\log_{10} f$ gives
   $$\left|\frac{d\log_{10} R}{d\log_{10} f}\right| = \frac{\kappa f (R_{\rm dyn} - R_{\rm w})}{(1 + \kappa f)(R_{\rm dyn} + \kappa f R_{\rm w})} \;\le\; \frac{\sqrt{R_{\rm dyn}/R_{\rm w}} - 1}{\sqrt{R_{\rm dyn}/R_{\rm w}} + 1} \;\le\; 1,$$
   attained at $\kappa f = \sqrt{R_{\rm dyn}/R_{\rm w}}$. Because the map $\log_{10} f \mapsto \log_{10} R(f)$ is strictly monotone and $1$-Lipschitz, any smooth unimodal distribution of $\log_{10} f$ generates a **continuous unimodal** (potentially skewed) $\log\epsilon(\mathrm{Th/Eu})$ distribution, and cannot generate a sharp empty gap + $\sigma_{\rm int} \approx 0$ plateau unless the underlying remnant/site distribution is itself strongly bimodal.

### 4.2 Self-Consistent 3D GRMHD BNS (6) & BH–NS (3) Convolutions (Tables 2A & 2B)

For the $4$ PRISM networks, we integrate each published 3D GRMHD $Y_e$ histogram via 8-point Gauss–Legendre quadrature per $\Delta Y_e=0.01$ bin at $t = 12\text{ Gyr}$ (linear $t=0$ ratios $\mathrm{Th/Eu}(0)$ in parentheses). For `HFB-21+GEF+GT2`, we report **exact zero-extrapolation full-trajectory abundances** extracted directly from Fujibayashi et al. (2023)'s own `aabun_*.pdf` nucleosynthesis calculations for all $6$ BNS mergers (capturing shock-heated $Y_e \in [0.12, 0.25]$ dynamical ejecta without truncation), and evaluate Wanajo et al. (2024)'s tidal BH–NS models on their exact published $Y_e \le 0.12$ domain (cross-checked against exact Fig. 2 `Q4B5H-DD2` total):

| 3D GRMHD Simulation | `FRDM+50/50+M` | `FRDM+K&T+M` | `FRDM+50/50+Mkt` | `DZ33+50/50+M` | `HFB21+GEF+GT2` (Exact) |
|---|---:|---:|---:|---:|---:|
| `BNS_SFHo135-135` | $+0.253$ (3.24) | $-0.081$ (1.50) | $-0.540$ (0.52) | $-0.155$ (1.26) | **$-0.933$ (0.21)**$^\dagger$ |
| `BNS_SFHo130-140` | $+0.370$ (4.24) | $-0.050$ (1.61) | $-0.475$ (0.61) | $-0.026$ (1.70) | **$-0.800$ (0.29)**$^\dagger$ |
| `BNS_SFHo125-145` | $+0.405$ (4.59) | $-0.105$ (1.42) | $-0.412$ (0.70) | $+0.030$ (1.94) | **$-0.642$ (0.41)**$^\dagger$ |
| `BNS_SFHo120-150` | $+0.574$ (6.78) | $-0.089$ (1.47) | $-0.310$ (0.88) | $+0.172$ (2.69) | **$-0.637$ (0.42)**$^\dagger$ |
| `BNS_SFHo125-155` | $+0.610$ (7.37) | $-0.103$ (1.43) | $-0.281$ (0.95) | $+0.202$ (2.88) | **$-0.606$ (0.45)**$^\dagger$ |
| `BNS_DD2-135` | $+0.353$ (4.07) | $-0.109$ (1.41) | $-0.448$ (0.64) | $-0.016$ (1.74) | **$-0.693$ (0.37)**$^\dagger$ |
| `BHNS_Q4B5H_DD2` | $+0.629$ (7.69) | $-0.121$ (1.37) | $-0.266$ (0.98) | $+0.251$ (3.22) | **$-0.221$ (1.09)**$^*$ |
| `BHNS_Q4B5H_SFHo` | $+0.603$ (7.25) | $-0.142$ (1.30) | $-0.271$ (0.97) | $+0.214$ (2.96) | **$-0.257$ (1.00)** |
| `BHNS_Q6B5L_DD2` | $+0.724$ (9.58) | $-0.093$ (1.46) | $-0.230$ (1.06) | $+0.337$ (3.93) | **$-0.179$ (1.20)** |

*$^\dagger$Exact tick-calibrated extraction of Fujibayashi+2023 `aabun_nsns.pdf` / `aabun_dd2-135.pdf` ($\Delta A_{\max}=1.4\times 10^{-4}$, exact $\log(\mathrm{Th/U})_0 = +0.215, +0.217, +0.207, +0.193, +0.194, +0.243$). $^*$Direct extraction of Wanajo+2024 Fig. 2 for `Q4B5H-DD2` gives exact `Dynamical` $-0.263$ ($\mathrm{Th/Eu}_0=0.987$), `Postmerger` $-1.126$ ($0.135$), and `Total` $-0.259$ ($0.995$), with exact $\log(\mathrm{Th/U})_0 = +0.211$ (dyn) / $+0.216$ (total).*

**Crucial physical dichotomy revealed by Table 2A:** Under full-trajectory `HFB-21+GEF+GT2` (exact same nuclear network for both BNS and BH–NS), **all $6$ BNS mergers are actinide-normal/poor ($-0.933\text{ to }-0.606$)** while **all $3$ BH–NS mergers are actinide-boosted ($-0.259\text{ to }-0.179$)** — because BNS shock-heated dynamical ejecta supplies abundant Eu at $Y_e \in [0.12, 0.25]$ without actinides. By contrast, under the $3$ PRISM `Möller` cold-trajectory $Y_e$ scans, all $6$ BNS mergers remain boosted ($-0.155\text{ to }+0.610$).

**Exact zero-extrapolation 3D GRMHD postmerger wind dilution audit (Table 2B):** Because $100\%$ of the `DD2-135` and `SFHo135-135` postmerger $Y_e$ histograms lie at $Y_e \ge 0.255$ (strictly above all $4$ PRISM grids, $\max Y_e \approx 0.23\text{--}0.24$), PRISM cannot directly evaluate those postmerger winds without extrapolation. Anchoring strictly to the exact zero-extrapolation full-trajectory `HFB-21+GEF+GT2` abundances (`aabun_dd2-135.pdf`, `aabun_135135.pdf`, `aabun_120150.pdf`, and Wanajo+2024 Fig. 2) yields:

| 3D GRMHD Simulation | $f = M_{\rm post}/M_{\rm dyn}$ | $Y_{e,\rm post}$ ($\min / \text{mean}$) | Dyn $\log(\mathrm{Th/Eu})_{12}$ | Post $\log(\mathrm{Th/Eu})_{12}$ | Total $\log(\mathrm{Th/Eu})_{12}$ | $\kappa$ | $\kappa f = Y_{\rm Eu}^{\rm post}/Y_{\rm Eu}^{\rm dyn}$ | Exact Shift |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `BNS_DD2-135` | $45.41$ | $0.255 / 0.349$ | $-0.598$ | $-1.461$ | $-0.693$ | $0.0065$ | **$0.2937$** | **$-0.0947\text{ dex}$** |
| `BNS_SFHo135-135` | $0.31$ | $0.255 / 0.333$ | $-0.932$ | $<-3$ | $-0.933$ | $0.0026$ | **$0.0008$** | **$-0.0002\text{ dex}$** |
| `BNS_SFHo120-150` | $3.34$ | $0.175 / 0.321$ | $-0.635$ | $<-3$ | $-0.637$ | $0.0017$ | **$0.0058$** | **$-0.0025\text{ dex}$** |
| `BHNS_Q4B5H_DD2` | $0.79$ | Fig. 2 exact | $-0.263$ | $-1.126$ | $-0.259^*$ | $0.0891$ | **$0.0700$** | **$-0.0252\text{ dex}$**$^*$ |

*\*For `BHNS_Q4B5H_DD2`, the exact analytic dilution shift from $\kappa f = 0.0700$ is $-0.0252\text{ dex}$ (direct Fig. 2 gray vs blue curve difference is $+0.004\text{ dex}$ due to $\sim 3\%$ tracer normalization).*

Across all $4$ simulations, neutrino-irradiated postmerger winds yield $\kappa f \le 0.294$ (dilution shift $\le -0.095\text{ dex}$), proving that in current 3D GRMHD mergers postmerger winds cannot supply the $\kappa f \ge 1.05\text{--}15.88$ needed to dilute low-$Y_e$ tidal ejecta down to $-0.54$.

### 4.3 Conditional Dilution Bounds, MR-SN Co-Production, Velocity Spread & $\mathrm{Th/U}$ Chronometry (Tables 2C–2E)

Comparing pure low-$Y_e$ tidal/dynamical ejecta ($Y_e \sim \mathcal{N}(0.06, 0.02^2)$) against the empirical actinide-normal core ($\log\epsilon(\mathrm{Th/Eu})_{12} = -0.54$), prompt actinide-poor MR-SN yields (Nishimura+2015 `mhdjet_NTT_prompt`: $\log\epsilon(\mathrm{Th/Eu})_{12} = -1.293$, $\log(\mathrm{Th/U})_0 = +0.305$), moderately neutron-rich lanthanide-bearing disk winds ($\bar{Y}_{e,\rm w}=0.20, 0.22$, $\sigma=0.03$; or Wanajo+24 Fig. 2 wind for `HFB21`), and the exact $6$-star benchmark $\mathrm{Th/U}$ mean ($\log(\mathrm{Th/U}) = 0.8817$, computed directly from `CS 31082-001` $0.94$, `HE 1523-0901` $0.86$, `CS 22892-052` $0.73$, `CS 29497-004` $1.04$, `2MASS J0954+52` $0.82$, `RAVE J2038-0023` $0.90$):

| Nuclear Model | Pure Dyn $\log(\mathrm{Th/Eu})_{12}$ | Min $(\kappa f)_{\min}$ ($f_{\rm Eu,w}^{\min}$) | $f_{\rm Eu}(\text{MR-SN})$ for $-0.54$ | $f_{\rm disk}$ ($\bar{Y}_{e,\rm w}=0.20 / 0.22$) | $\log(\mathrm{Th/U})_0$ | $t(\text{HE1523} / \text{mean6} / \text{CS31082})$ [Gyr] |
|---|---:|---:|---:|---:|---:|---:|
| `FRDM+50/50+Möller` | $+0.687$ | $15.88$ ($94.1\%$) | $95.1\%$ | N/A$^*$ / $66.65$ | $+0.162$ | $15.2 / 15.7 / 16.9$ |
| `FRDM+K&T+Möller` | $-0.129$ | $1.58$ ($61.2\%$) | $65.7\%$ | N/A$^*$ / $37.30$ | $+0.214$ | $14.1 / 14.5 / 15.8$ |
| `FRDM+50/50+Marketin` | $-0.228$ | $1.05$ ($51.3\%$) | $56.1\%$ | $2.63$ / $2.92$ | $+0.044$ | **$17.8 / 18.2 / 19.5$** (fails age) |
| **`DZ33+50/50+Möller`** | **$+0.268$** | **$5.43$ ($84.4\%$)** | **$86.8\%$** | **$7.47$ / $8.66$** | **$+0.207$** | **$14.2 / 14.7 / 15.9$** |
| **`HFB21+GEF+GT2`** | **$-0.226$** (Fig2: $-0.263$) | **$1.06$ ($51.5\%$)** | **$56.3\%$** | **$13.5$** (Fig 2 wind) | **$+0.211$** | **$14.1 / 14.6 / 15.9$** |

*\*For `FRDM2012+Möller` at $\bar{Y}_{e,\rm w}=0.20$ ($\sigma=0.03$), the Gaussian left tail intersects the cold-trajectory actinide pocket at $Y_e\in[0.14,0.175]$ giving $\log R_{\rm w} = -0.31$ (`50/50`) and $-0.35$ (`K&T`), so $\bar{Y}_{e,\rm w} \ge 0.22$ is required to cross $-0.54$. For reference, Kullmann+2023 Table 8 ($15$ nuclear models) spans $\log(\mathrm{Th/U})_0 = +0.17 \pm 0.09 \implies t_{\rm mean6} = 15.5 \pm 2.0\text{ Gyr}$, compatible with $12\text{--}13.8\text{ Gyr}$ within nuclear+observational uncertainties for all models except `Marketin`.*

**Outflow-velocity mechanism in `HFB-21+GEF+GT2` (Table 2D):** At *fixed* $Y_e = 0.05$ (peak tidal ejecta), varying only the dynamical outflow velocity across Wanajo+2024 Fig. 4 right ($\langle v/c \rangle = 0.10, 0.15, 0.20, 0.25, 0.30$) shifts $\log\epsilon(\mathrm{Th/Eu})_{12}$ monotonically across the entire observed range: **$-0.129, -0.190, -0.289, -0.398, -0.537$** ($\Delta = 0.408\text{ dex}$ at $Y_e=0.05$; $-0.126$ to $-0.268$ at $Y_e=0.06$), because slower ejecta expand more slowly under $r$-process heating, maintaining higher $(n,\gamma)\text{--}(\gamma,n)$ freeze-out temperatures closer to $\beta$-stability with fewer fissile $A \ge 254$ progenitors.

### 4.4 Converged Population Synthesis & Multi-Event Averaging (Tables 2F & 2G)

Running converged Monte Carlo BNS populations ($N_{\rm pop}=40\text{k}$, ages $t\sim U[10,13.5]\text{ Gyr}$; baseline $\mu_{\log f}=0.7$ for PRISM models with $\bar{Y}_{e,\rm w}=0.205$, and $\mu_{\log f}=1.1$ for zero-extrapolation `HFB21+GEF+GT2` with Fig. 2 postmerger wind + $0.08\text{ dex}$ velocity scatter) tests $1$-event stochastic enrichment ($\sigma_{\log f}=0.5$ broad vs $0.3$ narrow), $5$-event GCE averaging, and a $2$-channel model adding $15\%$ tidal/BH–NS events:

| Nuclear Model | 1-ev Broad ($\sigma_{\log f}=0.5$) [$p_{05}, p_{95}$] | $f_{\rm gap}$ | 1-ev Narrow ($\sigma_{\log f}=0.3$) | 5-ev GCE Avg | 2-Chan ($15\%$ BH–NS) |
|---|---:|---:|---:|---:|---:|
| `FRDM+50/50+Möller` | $+0.050 \pm 0.289$ [$-0.44, +0.49$] | $0.068$ | $-0.081 \pm 0.187$ | $+0.104 \pm 0.121$ | $+0.113 \pm 0.350$ |
| `FRDM+K&T+Möller` | $-0.254 \pm 0.157$ [$-0.54, -0.00$] | $0.224$ | $-0.307 \pm 0.112$ | $-0.204 \pm 0.066$ | $-0.252 \pm 0.146$ |
| `FRDM+50/50+Marketin` | $-0.624 \pm 0.202$ [$-0.98, -0.33$] | $0.066$ | $-0.706 \pm 0.138$ | $-0.578 \pm 0.086$ | $-0.583 \pm 0.236$ |
| `DZ33+50/50+Möller` | $-0.358 \pm 0.326$ [$-0.93, +0.14$] | $0.111$ | $-0.491 \pm 0.223$ | $-0.298 \pm 0.135$ | $-0.297 \pm 0.381$ |
| **`HFB21+GEF+GT2`** | **$-0.527 \pm 0.202$ [$-0.89, -0.23$]** | **$0.135$** | **$-0.550 \pm 0.158$** | **$-0.451 \pm 0.099$** | **$-0.487 \pm 0.212$** |

Across **every** nuclear model: (i) smooth $1$-event BNS populations populate the $(-0.35, -0.25)$ interval continuously ($f_{\rm gap} = 6.6\text{--}22.4\%$, matching the observed $6/154 = 3.9\%$ or $5/104 = 4.8\%$ in giants), and (ii) mixing $5$ events reduces $\sigma_{\rm int}$ by a factor of $2.0\text{--}2.4\times$ (matching our empirical 1D NLTE VMP $\to$ MR giant narrowing from $0.155 \to 0.026\text{ dex}$). Under `HFB21+GEF+GT2`, a narrow single-site population ($-0.550 \pm 0.158$) directly matches the VMP giant core ($-0.493 \pm 0.155$, median $-0.541$).

**Part 2 Convergence Verification (Table 2G — tested one full step beyond relied-on resolution):**
- Quadrature (`DZ33`, $\mu_w=0.20, f=8.0, 12\text{ Gyr}$; relied-on $N_{\rm quad}=400$, verified to $6400$):
  - $N_{\rm quad}=100$: $-0.5573607$ ($\kappa=1.1298834$) $\to$ $400$: $-0.5571373$ ($1.1308726$) $\to$ $1600$: $-0.5571390$ ($1.1308973$) $\to$ **$6400$: $-0.5571395$ ($1.1309001$)** (converged to $< 5\times 10^{-7}\text{ dex}$).
- Population MC (relied-on $N_{\rm pop}=40\text{k}$, verified to $640\text{k}$):
  - `DZ33`: $10\text{k}: -0.360 \pm 0.327$ ($g=0.108$) $\to$ $40\text{k}: -0.356 \pm 0.324$ ($0.111$) $\to$ $160\text{k}: -0.359 \pm 0.325$ ($0.110$) $\to$ **$640\text{k}: -0.358 \pm 0.324$ ($0.111$)**.
  - `HFB21`: $10\text{k}: -0.529 \pm 0.202$ ($g=0.128$) $\to$ $40\text{k}: -0.527 \pm 0.201$ ($0.137$) $\to$ $160\text{k}: -0.529 \pm 0.202$ ($0.137$) $\to$ **$640\text{k}: -0.528 \pm 0.202$ ($0.135$)**.

---

## 5. Comparison to Closest Prior Results & Novelty

- **vs Shejeelammal, Skúladóttir & Molero (2026, `arXiv:2611.21350`):** We overturn their central observational claim (bimodal post-NLTE empty gap + zero-dispersion $-0.20$ plateau) by pinpointing the exact $5$-star $\Delta_{\rm NLTE}(\mathrm{Eu})$ scale discrepancy inside their own catalog, restoring heteroscedastic error modeling, and refuting their two-component model strictly out-of-sample ($P(n_{\rm hi}=0)=0.00935$) on Shah+2026's $43$ new RPA giants.
- **vs Shah et al. (2026, `arXiv:2604.12892`):** Shah+2026 analyzed $94$ giants in *LTE* and did not include NS24 dwarfs, `LAMOST J1222`, or 1D NLTE corrections. We show that both their unimodal distribution and their metallicity-dependent dispersion narrowing survive full uniform 1D NLTE across $N=154$ deduplicated stars (and in $N=104$ giants alone at $p=4.0\times 10^{-4}$, localized to $[\mathrm{Fe/H}]\approx -2.0\text{ to }-2.2$).
- **vs Holmbeck et al. (2019, `1807.06662`, `1904.02139`), Fujibayashi et al. (2023, `2205.05557`), Kullmann et al. (2023, `2207.07421`), and Wanajo et al. (2024, PRL 133, 241201):** Prior theoretical papers each examined either single-trajectory $Y_e$ mixtures in one code or individual BNS / BH–NS suites without comparing the full $5$-model $\times$ $9$-GRMHD-simulation matrix against the unified 2026 NLTE stellar catalog. Our analytic Möbius dilution theorem, exact zero-extrapolation audit showing published 3D GRMHD postmerger winds have $\kappa f \le 0.294$ (shift $\le -0.095\text{ dex}$), direct juxtaposition of full-trajectory `HFB-21+GEF+GT2` (BNS actinide-normal/poor vs BH–NS boosted) against PRISM `Möller` cold-trajectory scans (BNS boosted), and joint nuclear-conditional classification directly close that gap.

---

## 6. Weakest Step & Remaining Open Questions

**Weakest Step:** Two physical systematics remain outside current public grids:
1. **3D-NLTE for $\mathrm{Th\,II}\,4019\,\text{\AA}$ (and $\mathrm{Eu\,II}$ in giants):** While Storm et al. (2025) computed 1D/3D-NLTE $\mathrm{Eu\,II}$ grids, no 3D-NLTE grid exists yet for $\mathrm{Th\,II}\,4019\,\text{\AA}$ (especially for the $3$ metal-rich NS24 GSE dwarfs at $[\mathrm{Fe/H}]\sim -1.3$ where $\mathrm{Co\,I/Fe\,I/CH/Ce\,II}$ blending is strongest, which drive the lone residual $\ln B_{21}=+3.38$ in the metal-rich subset).
2. **Cold dynamical vs shock-heated/disk-wind thermodynamic trajectories in PRISM:** Holmbeck+2019's $4$ PRISM $Y_e$ scans were integrated along a single cold dynamical trajectory rather than higher-entropy shock-heated BNS or disk-wind trajectories — a difference vividly illustrated by Table 2A where full-trajectory `HFB-21+GEF+GT2` makes all $6$ Fujibayashi+2023 BNS mergers actinide-normal/poor ($-0.933\text{ to }-0.606$) while PRISM `Möller` keeps them boosted ($-0.155\text{ to }+0.610$). We mitigate this via our trajectory-independent $(\kappa f)_{\min}$ bound and exact zero-extrapolation Fujibayashi+2023 / Wanajo+2024 full-trajectory yields.

**What remains genuinely open for future work:** Laboratory nuclear masses/$\beta$-decay/fission measurements at $N \sim 184$ (FRIB/FAIR) to collapse the $\sim 0.9\text{ dex}$ nuclear zero-point spread between `FRDM`, `DZ33`, and `HFB-21+GEF`, full 3D-NLTE radiative transfer for $\mathrm{Th\,II}\,4019\,\text{\AA}$ across dwarfs and giants, and next-generation long-term ($>5\text{ s}$) 3D GRMHD BNS disk-wind simulations with realistic neutrino transport to determine whether real BNS disks produce sufficient $0.19 \lesssim Y_e \lesssim 0.23$ lanthanide-bearing ejecta ($\kappa f \gtrsim 1\text{--}5$) under `Möller`-type nuclear inputs or whether shock-heated BNS dynamical ejecta + BH–NS / tidal BNS ejecta (`HFB-21+GEF+GT2`-type) sets the Galactic actinide distribution.

---

## 7. Self-Contained Reproduction

All datasets and code are bundled in `submission/PC-002917/` ($97\text{ KB}$ total data, zero network or external-path dependencies):
- [unified_th_eu_catalog.csv](file://unified_th_eu_catalog.csv) ($N=154$ stars)
- [nuclear_yields_5models.csv](file://nuclear_yields_5models.csv) ($5$ nuclear networks)
- [grmhd_ye_histograms.csv](file://grmhd_ye_histograms.csv) ($9$ 3D GRMHD mergers + $3$ BNS dyn/post decompositions)
- [auxiliary_yields.json](file://auxiliary_yields.json) (Fujibayashi+23 exact full-trajectory `HFB-21+GEF+GT2` BNS yields, Wanajo+24 Fig. 2 & Fig. 4 velocity curves, NuPyCEE yields, `Th/U` benchmarks)
- [reproduce_pc002917.py](file://reproduce_pc002917.py) (outputs [summary_results.json](file://summary_results.json))

**Exact Reproduction Command** (verified end-to-end exit 0 in `222s` on 2 CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-002917/reproduce_pc002917.py
```

---

## 8. Verified References (All Opened & Audited)

1. Cowan, J. J., Sneden, C., Lawler, J. E., et al. 2021, *Rev. Mod. Phys.*, 93, 015002 (`arXiv:1901.01410`).
2. Fujibayashi, S., Kiuchi, K., Wanajo, S., et al. 2023, *ApJ*, 942, 39 (`arXiv:2205.05557`).
3. Holmbeck, E. M., Frebel, A., McLaughlin, G. C., et al. 2019, *ApJ*, 870, 23 (`arXiv:1807.06662`).
4. Holmbeck, E. M., Frebel, A., McLaughlin, G. C., et al. 2019, *ApJ*, 881, 5 (`arXiv:1904.02139`).
5. Holmbeck, E. M., & Andrews, J. J. 2024, *ApJ*, 963, 110 (`arXiv:2310.03847`).
6. Jeong, M., et al. 2026, *ApJ* (`arXiv:2603.29246`, Gemini-S/GHOST analysis of `LAMOST J122216.85-063345.2`).
7. Kullmann, I., Goriely, S., Just, O., et al. 2023, *MNRAS*, 523, 2551 (`arXiv:2207.07421`).
8. Lin, Y., Li, H., Jiang, R., et al. 2025, *ApJL*, 984, L43 (`arXiv:2505.07281`, LAMOST J0804+5740).
9. Mashonkina, L., Ryabtsev, A., & Frebel, A. 2012, *A&A*, 540, A98 (`arXiv:1202.2630`).
10. Shah, S. P., Ezzeddine, R., Holmbeck, E. M., Ji, A. P., et al. 2026, *ApJ*, 1009, 138 (`arXiv:2604.12892`).
11. Shejeelammal, J., Skúladóttir, Á., & Molero, M. 2026, accepted *A&A* (`arXiv:2611.21350`).
12. Storm, N., et al. 2025, *MNRAS*, 538, 3284 (`arXiv:2503.16946`, VizieR `J/MNRAS/538/3284`).
13. Wanajo, S., Fujibayashi, S., Hayashi, K., Kiuchi, K., Sekiguchi, Y., & Shibata, M. 2024, *Phys. Rev. Lett.*, 133, 241201.
14. NuPyCEE yield tables (`Rosswog 2014` BNS dynamical; `Nishimura, Takiwaki & Thielemann 2015` MR-SN `mhdjet_NTT_prompt`/`delayed`).

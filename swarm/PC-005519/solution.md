# Existence of Genuine Bimodality in the Quasar Radio-Loudness Distribution (`PC-005519`)

## Executive Summary & Scoped Result

We investigate whether the rest-frame radio-loudness distribution of optically selected quasars, defined strictly via total rest-frame monochromatic flux densities as
$$R \equiv \frac{f_{\nu,\,5\,\mathrm{GHz}}}{f_{\nu,\,4400\,\text{\AA}}}, \qquad y \equiv \log_{10} R,$$
exhibits two reproducible maxima separated by a genuine minimum near the conventional $R = 10$ ($\log_{10} R = 1.0$) boundary, and we quantify how modeling host-galaxy star formation (SF) and relativistic Doppler beaming affects the inferred mode count.

Our primary baseline population is **$N = 38{,}403$** SDSS DR16Q BOSS/eBOSS quasars passing our baseline non-FIRST-only targeting mask cut (`Btarg1 >= 0 & ~radio_only`, $0.2 \le z < 3.4$, zero coordinate duplicates within $2''$) across the LoTSS DR1 HETDEX footprint ($\delta \ge 45^\circ$), matched to forced LoTSS 144 MHz photometry (Gürkan et al. 2019), multi-component core+lobe FIRST 1.4 GHz (Helfand et al. 2015), and VLASS Epoch 1 Quick Look 3.0 GHz (Gordon et al. 2021). Because that negative mask cut does not require a positive optical targeting bit (retaining $6{,}728$ ancillary-only targets with `Btarg1 = eBOSST0 = eBOSST1 = eBOSST2 = 0` and $3{,}269$ sources lacking a documented radio-independent optical/WISE/variability QSO bit, including $20$ leaked FIRST-bit targets and $75$ explicit radio/blazar ancillary targets), we also revisit `flag_targeting` in `build_catalog.py` using all six DR16Q bitmasks (`Btarg1, eBOSST0/1/2, Atarg1/2`) and verify every mode comparison against positive documented targeting cuts: optical / optical+WISE / optical-variability QSO selection (`opt_wise_qso`, **$N = 35{,}134$** in HETDEX, **$N = 14{,}853$** in disjoint LoTSS DR2), strict main-survey BOSS/eBOSS optical/variability selection (`opt_qso_main`, **$N = 29{,}111$** / **$14{,}689$**), and non-WISE pure-optical selection (`opt_pure_nowise`, **$N = 19{,}214$** / **$7{,}976$**). On the baseline mask cut, **$N = 36{,}263$** (`33,497` in `opt_wise_qso`; `27,756` in `opt_qso_main`) populate **15 explicit $(z, M_i[z=2])$ bins** ($0.2 \le z < 3.4$, $-28 \le M_i[z=2] < -22$) analyzed in **144 MHz-based $R$** (fixed $\alpha = -0.70$), and **$N = 24{,}217$** (`22,757` in `opt_wise_qso`; `17,985` in `opt_qso_main`) populate **8 core multi-frequency bins** ($0.2 \le z < 2.6$, $-27 \le M_i[z=2] < -23$) analyzed at **rest-frame 5 GHz** via our Joint 3-Band (LoTSS + FIRST + VLASS) likelihood. Empirical composite high-$R$ tail distributions are additionally compared against **$N = 15{,}415$** baseline mask-cut ($14{,}853$ `opt_wise_qso`) BOSS/eBOSS quasars in a completely disjoint sky patch ($\mathrm{RA}\in[185^\circ, 205^\circ],\,\delta\in[30^\circ, 40^\circ]$) using LoTSS DR2 (Shimwell et al. 2022) + FIRST + VLASS.

### Definite Quantitative Answers

1. **144 MHz-based $R$ (15 bins, $0.2 \le z < 3.4$, $N = 36{,}263$) vs. Rest-Frame 5 GHz $R$ (8 joint-fit core bins, $0.2 \le z < 2.6$, $N = 24{,}217$):**
   - **144 MHz-based $R$ (fixed $\alpha = -0.70$, Pillar 2):** Across all 15 $(z, M_i)$ bins, a single Gaussian or Skew-Normal is decisively ruled out ($\Delta\mathrm{BIC}_{M_1 - M_2} = +60.5$ to $+704.6$), confirming an extended radio-loud (RL) jet tail ($\sim 2\text{--}5\%$ at $\log_{10} R \ge 2.0$) beyond the radio-quiet (RQ) core. Yet for 144 MHz-based $R$, no bin shows a statistically supported second maximum: a strictly unimodal heavy-tailed density (`M1-skt`) beats a 2-Gaussian mixture (`M2`) by BIC in **10/15 bins**; unconstrained `M2` is already strictly unimodal ($2\Delta\ln\mathcal{L}_{\rm M2} = 0.00$) in **9/15 bins** ($\sum 2\Delta\ln\mathcal{L}_{\rm M2} = 10.43$, $\max = 3.81$); non-parametric penalized log-spline Unimodal Envelope vs. Free Spline yields $2\Delta\mathrm{Obj} \le 2.05$ in all 15 bins ($\sum = 13.28$); and parametric bootstrap LRTs ($B = 200$, converged across $B = 100, 200, 400$) give $p_{\rm boot} \ge 0.065$ (`0.065, 0.080, 1.000, 0.125, 1.000`) across all 5 tested bins. Because converting 144 MHz with a fixed $\alpha = -0.70$ smears an intrinsic 5 GHz dip when spectral-index scatter $p(\alpha)$ is present—reducing recovery of a $D = 0.34$ 5 GHz dip at $x_{\min} = 1.20$ above `2.05` from `30/32` (exact conversion) to `8/32` (with $p(\alpha)$ scatter) in `z[0.2,0.8)_M[-24,-23)`—**this 15-bin result is restricted to 144 MHz-based $R$ and does not by itself exclude rest-frame 5 GHz bimodality**.
   - **Rest-frame 5 GHz $R$ (Joint 3-Band LoTSS + FIRST + VLASS fits, Pillar 3):** Claimed **only for the 8 core joint-fit bins** ($N = 24{,}217$, $0.2 \le z < 2.6$), assuming our population spectral-index prior $p(\alpha)$ below FIRST/VLASS flux limits. In **7/8 bins ($N = 23{,}410$, $96.7\%$ of the core sample)**, non-parametric Unimodal Envelope vs. Free Spline gives $2\Delta\mathrm{Obj} \le 2.32$ (5 bins $\le 0.59$). In the smallest bin (`z[0.8,1.4)_M[-26,-25)`, $N = 807$, 57 sources at $y_{5,\mathrm{emp}} \ge 0.50$), the Joint 3-Band spline yields an isolated outlier $2\Delta\mathrm{Obj} = 7.40$ (`0/64` unimodal Joint-3B mock null trials reach `7.40`, null $q_{95} = 4.43$, $\max = 6.38$; dropping to `4.56` when $\epsilon_{\rm miss} = 0$ and `5.12` under fixed $\alpha = -0.70$), whereas the empirical tail PAV test does not reject monotonicity in either HETDEX ($G^2 = 14.49, p = 0.111$) or the smaller disjoint LoTSS DR2 patch ($N = 218$, 19 tail sources, $G^2 = 4.39, p = 0.750$, which lacks independent power for that bin), and adjacent higher-$N$ bins show no dip (`J3 NP 2dObj = 0.05, 0.14`).
   - **Joint 3-Band injection-recovery validation (all 8 core bins + prior-misspecification tests, Pillar 3B):** Unlike fixed-$\alpha$ 144 MHz fits, the Joint 3-Band statistic **recovers** a two-mode rest-frame 5 GHz parent ($D = 0.34$, $x_{\min} = 1.00\text{--}1.25$) across **all 7 non-outlier core bins** even under full $p(\alpha)$ scatter and 3-band noise/censoring: in `z[0.2,0.8)_M[-24,-23)` ($N=1{,}157$), `J3 NP 2dObj` has median `5.23` (`31/32 = 96.9% > obs 0.41`, `26/32 = 81.2% > 2.32`, `21/32 > null q95 = 3.63`), and remains robust under prior misspecification (`23/24 > obs`, `15/24 > 2.32` when true $\alpha \sim \mathcal{N}(-0.63, 0.35^2)$; `24/24 > obs`, `17/24 > 2.32` under physically separated steep-SF / steep+flat-RL spectra); across all 6 remaining non-outlier core bins at $0.8 \le z < 2.6$ (`N = 1,835` to `5,427`), median `J3 NP 2dObj` reaches **`3.53`–`13.19`**, exceeding each bin's observed value in **`93.8%`–`100%`** (`15/16` to `20/20`) and `2.32` in **`87.5%`–`100%`** of trials (and `16/20 > 2.32` even at $D = 0.50$ in `z[0.8,1.4)_M[-25,-24)`).
   - **Model-free PAV antitonic Poisson LRT ($B = 5{,}000$, converged to $10{,}000$) and Hartigan dip test on empirical composite 5 GHz point estimates ($y_{5,\mathrm{emp}} \ge 0.50$):** Because FIRST and VLASS detect only the brightest radio sources, **$99.5\%$** (`2,449/2,461`) of HETDEX sources and **$99.2\%$** (`481/485`) of disjoint LoTSS DR2 sources at $0.50 \le y_{5,\mathrm{emp}} < 1.00$ have no FIRST or VLASS detection and rely on LoTSS 144 MHz extrapolated with $\alpha = -0.7$, rising to $71.6\%$ ($70.2\%$) FIRST/VLASS-detected at $[1.50, 2.00)$ and $100.0\%$ ($98.7\%$) at $[2.00, 4.00)$. Pooled HETDEX composite $y_{5,\mathrm{emp}}$ counts per $0.25\,$dex from $0.50$ to $4.00$ ($N_{\ge 0.5} = 3{,}496 / 30{,}529$) are `1800, 661, 251, 116, 104, 90, 99, 93, 81, 66, 63, 37, 20, 15` ($G^2 = 0.43, p = 0.778$; Hartigan dip $p = 0.999$); disjoint LoTSS DR2 composite counts ($N_{\ge 0.5} = 931 / 12{,}096$) are `279, 206, 133, 68, 58, 36, 29, 25, 30, 24, 18, 13, 9, 3` ($G^2 = 0.46, p = 0.752$; dip $p = 0.990$).
   - **Forward-simulated noisy + spectral-index-scattered exclusion bound (limited to the tested two-Gaussian shapes, Pillar 4C):** Passing all $N = 30{,}529$ pooled HETDEX quasars through the full 3-band noisy observation + spectral-index scatter + `y5_emp` composite point-estimator pipeline ($500$ full mocks per point under fiducial `universal_steep_flat`, forward-calibrated baseline $w = 0.0291, \mu_1 = -0.185, \sigma_1 = 0.451$ matching observed $N_{\ge 0.5} = 3{,}496$ to $3{,}487.5$ and $N_{\ge 1.5} = 668$ to $673.9$), the PAV test ($G^2_{\rm obs} = 0.43$, null $G^2_{95} = 6.12$) **strongly excludes the tested two-Gaussian shapes with valleys at $\log_{10} R \approx 1.30\text{--}1.50$ ($\mu_2 = 2.00$ and $2.45$) for $D \le 0.55$** ($P(G^2 > G^2_{\rm obs}) = 1.000$, **$98.4\%$ 95%-detection power** for both shapes); at $D = 0.70$, $P(G^2 > G^2_{\rm obs}) = 0.994$ ($\mu_2 = 2.00$, $x_{\min} = 1.35$) to $1.000$ ($\mu_2 = 2.45$, $x_{\min} = 1.50$) while 95%-detection power drops to $61.0\%$–$75.0\%$. A physically separated spectral-index model (steep host-SF RQ core $\mathcal{N}(-0.73, 0.18^2)$ + steep/flat RL jet, 300 mocks/pt, valleys at $\log_{10} R = 1.27\text{--}1.45$) gives nearly identical exclusion ($D \le 0.55$: $P = 1.000$, $93.7\text{--}96.7\%$ 95%-det. power; $D = 0.70$: $P = 0.990\text{--}1.000$, $57.0\text{--}75.3\%$ power). Under a broader symmetric Gaussian spectral-index prior ($\mathcal{N}(-0.63, 0.35^2)$, 300 full mocks/pt, where the forward-calibrated narrower core $\sigma_1 = 0.358$ shifts valleys to $x_{\min} = 1.10\text{--}1.22$ inside the LoTSS-dominated zone), strong exclusion weakens to **$D \le 0.40$** ($P(G^2 > G^2_{\rm obs}) = 0.997\text{--}1.000$, $81.7\text{--}95.0\%$ 95%-detection power), while $D = 0.70$ is no longer excluded ($P(G^2 > G^2_{\rm obs}) = 0.843$ at $\mu_2 = 2.00$, 95%-det. power $10.7\text{--}41.3\%$). These bounds apply strictly to the tested two-Gaussian shapes and do not exclude arbitrary population-wide valleys (e.g., narrow or low-amplitude dips below FIRST/VLASS limits).

   - **Positive optical targeting cut impact (Pillar 1B):** Replacing the baseline mask cut with positive documented optical/optical+WISE (`opt_wise_qso`), main-survey (`opt_qso_main`), or non-WISE pure-optical (`opt_pure_nowise`) targeting leaves all 15 LoTSS bins unimodal ($\max \mathrm{NP}\ 2\Delta\mathrm{Obj} = 2.09$ / $1.53$; `M1-skt` beats `M2` in `11/15` and `14/15` bins), keeps all 7 non-outlier Joint 3-Band core bins unimodal ($\le 2.38$ / $1.70$ / $0.85$ under the step HF model; **$\le 1.31$ / $0.80$ / $0.79$** under the calibrated HF model), keeps pooled HETDEX and disjoint VAL PAV tests unimodal ($p = 0.412\text{--}0.846$, dip $p \ge 0.964$), and shows that the sole outlier bin `z[0.8,1.4)_M[-26,-25)` contained `8` non-optical FIRST detections (`5` radio-selected blazars `BLAZGXR/GRQSO/GRFLAT` + `3` bright `TDSS_FES` follow-ups), dropping its Joint 3-Band spline statistic from `7.40` to **`4.70`** (step HF) and **`2.56`** (calibrated HF, `L144 NP = 0.11`) on `opt_wise_qso` ($N = 785$).
   - **High-frequency selection model audit & survival under calibrated selection (Pillars 3C, 3D & 4C-cal):** Auditing the original sharp-step high-frequency model (`hf_model="step"`, $\epsilon_{\rm miss} = 0.005$, $0.06/0.08\,$dex) against observed `(FIRST-only, VLASS-only, Dual)` detections reveals a large discrepancy in free-spline mocks: first 4 core bins `(23.1, 4.8, 228.4)` vs. observed **`(53, 24, 167)`**, and all 8 core bins `(58.8, 13.9, 515.7)` vs. observed **`(118, 59, 396)`** (with the same ~20%/10%/70% split in disjoint LoTSS DR2: `48, 29, 169`). Replacing the sharp step with an empirically calibrated, probability-conserving smooth-completeness + high-flux miss floor + multi-epoch variability/curvature model (`hf_model="calibrated"`: $c_{14}=1.40, \sigma_{{\rm comp},14}=0.16, \epsilon_{14}=0.05, \sigma_{\rm HF,14}=0.19$; $c_{30}=1.40, \sigma_{{\rm comp},30}=0.14, \epsilon_{30}=0.10, \sigma_{\rm HF,30}=0.21, \Delta\log_{10} F_{30}=+0.040$) improves the 8-bin free-spline log-likelihood by **`+490.4`** (`+455.3` on `opt_wise_qso`) and matches observed counts closely: first 4 bins **`(48.3, 26.2, 174.1)`** vs. `(53, 24, 167)`, all 8 bins **`(116.2, 62.5, 379.9)`** vs. `(118, 59, 396)` (and on `opt_wise_qso`: `(40.5, 21.2, 138.6)` vs. `(41, 24, 134)` and `(98.8, 53.2, 316.3)` vs. `(96, 57, 331)`). Under this calibrated HF model, the main 5 GHz conclusions survive with modest, transparent softening of small-$N$ recovery power:
     - All 7 non-outlier core bins drop to **`J3_cal NP 2dObj <= 1.47`** (`0.08`–`1.47`; on `opt_wise_qso`, `<= 1.31` and Bin 2 drops to `2.56`), while Bin 2 on `mask_cut` drops from `7.40` to **`4.37`** ($p_{\rm null} = 2/48 = 0.042$).
     - In calibrated Joint 3-Band injection-recovery (`pillar3d_hf_calibrated_injrec.csv`), a $D = 0.34$ rest-frame 5 GHz dip ($x_{\min} = 0.95\text{--}1.10$) remains strongly recovered across all 6 higher-$N$ bins at $0.8 \le z < 2.6$ (`med = 6.97`–`9.85`, **`100%` (`16/16`) $> \mathrm{obs}$**, **`93.8%`–`100%` $> 1.47$**, `87.5%`–`100%` $> 2.32$), while extra HF scatter softens recovery in the lower-$N$ $z < 0.8$ bin (`N=1,157`: `med = 2.57`, **`23/24 = 95.8% > obs 0.25`**, `16/24 = 66.7% > 1.47`, `13/24 > 2.32`, `10/24 > q95 = 3.15`; `15/16 > obs` under prior misspecification).
     - In calibrated pooled forward-simulated composite-tail PAV tests (`pillar4c_hf_calibrated_pav_bound.csv`, simultaneously matching observed pooled `(FI-only, VL-only, Dual) = (142, 66, 487)` within ~10 sources), strong exclusion holds for **$D \le 0.40$** (`99.3%`–`100%` 95%-det. power, $P(G^2 > G^2_{\rm obs}) = 1.000$) and **$D = 0.55$** ($P = 1.000$, `88.0%`–`98.0%` power under `steep_flat`; `85.0%`–`98.5%` under `sf_steep_rl_mix`), weakening to **$D \le 0.25$** (`99.0%`–`100%` power) and **$D = 0.40$** ($P = 1.000$, `76.0%`–`98.5%` power) under broad Gaussian $\sigma_\alpha = 0.35$ scatter. All recovery bounds remain conditional on the calibrated multi-band observing process.

2. **Four concrete mechanisms explain apparent bimodality in prior literature:**
   - *(i) Radio-targeting contamination:* SDSS-I/II Legacy quasars (`Btarg1 == -1`) exhibit **$1.8\times$ to $19.3\times$** higher FIRST detection fractions at fixed $(z, M_i)$ than BOSS/eBOSS quasars passing the baseline non-FIRST-only mask cut (`19.6%` vs `1.8%` in `z[0.8,1.4) M[-25,-24)`), and unflagged radio/blazar ancillary or known-QSO follow-up targets inside the baseline mask cut exhibit `3.7x` (`6.58%` vs `1.76%`) higher FIRST rates than documented optical/optical+WISE targets.
   - *(ii) Shallow high-frequency censoring (FIRST/VLASS alone):* Left-censoring at $\log_{10} R_{\lim} \approx 0.9\text{--}1.8$ leaves the RQ peak unconstrained, allowing 2-Gaussian fits to collapse $\sigma_1 \to 0.08\text{--}0.29\,$dex and fabricate deep valleys ($D = 0.0001\text{--}0.18$).
   - *(iii) Naive uniform K-correction over-deconvolution ($\sigma_\alpha$) at 144 MHz:* Because $|\log_{10}[5/(0.144(1+z))]| \approx 1.2\text{--}1.4\,$dex, deconvolving broad AGN $\sigma_\alpha = 0.35$ across the whole distribution shrinks the tight host-SF core from $\sigma_1 = 0.49$ to $0.16\,$dex (`z[0.2,0.8) M[-24,-23)`), fabricating $2\Delta\ln\mathcal{L}: 3.81 \to 8.47$ and $D: 0.44 \to 0.0004$. Joint 3-band 5 GHz modeling avoids this artifact ($2\Delta\ln\mathcal{L} = 0.57, D = 0.86$).
   - *(iv) Parametric 2-Gaussian rigidity on flat shoulders & conflating $K=2$ components with 2 modes:* In `z[0.8,1.4) M[-24,-23)` Joint-5GHz, rigid `M2` yields $2\Delta\ln\mathcal{L} = 6.64$ and MCMC $P(\mathrm{bimodal}) = 0.99$ (median $D = 0.59$), whereas a non-parametric unimodal envelope fits the same flat shoulder within $2\Delta\mathrm{Obj} = 2.32$ and empirical PAV gives $p = 0.370$.

3. **Quantitative effect of host star-formation floor on mode count (144 MHz-based $R$ and Joint 3-Band 5 GHz, Pillars 5 & 5B):**
   - Across all 15 LoTSS bins, the primary RQ/SF peak follows $\mu_1(z, M_i) = (-0.930 \pm 0.105) + (1.408 \pm 0.232)\log_{10}(1+z) + (0.149 \pm 0.022)(M_i + 25)$ (rms $0.055\,$dex), implying $L_{\rm SF} \propto L_{\rm opt}^{0.63}(1+z)^{1.41}$.
   - In exact truncation-free linear-flux additive decompositions ($R_{\rm tot} = R_{\rm SF} + R_{\rm AGN}$) across all 8 core bins in LoTSS 144 MHz-based $R$, the single-log-normal jet model (`SF + LN`) fixes the pure-AGN mode count to $1$ **by construction**. Re-optimizing the unconstrained two-component AGN model (`SF + BiAGN`, $k=7$) from 6 diverse starts plus Powell polishing yields strictly higher likelihood than `SF + LN` in all 8 bins ($2\Delta\ln\mathcal{L} = +0.83$ to $+11.67$, including `z[2.0,2.6)_M[-26,-25)` at $+0.92$) and finds **two pure-AGN modes in 6 of 8 bins** (`D = 0.11` to `0.90`, with the two `z[1.4,2.0)` bins preferring a single concentric heavy-tailed AGN mode). However, **a second AGN mode is not required by BIC in any bin** ($\Delta\mathrm{BIC}_{\rm BiAGN} = +5.3$ to $+16.6$ relative to the best unimodal-AGN model: `SF + PL`, `SF + Sch`, or `SF + LN`). Repeating the same four-model decomposition directly on the **Joint 3-Band rest-frame 5 GHz** kernel (`pillar5b_sf_agn_joint5ghz.csv`) likewise disfavors `SF + BiAGN` by BIC in **7 of 8 core bins** ($\Delta\mathrm{BIC} = +5.6$ to $+15.7$), with only the sole small-$N$ outlier bin `z[0.8,1.4)_M[-26,-25)` showing a modest BIC preference ($\Delta\mathrm{BIC} = -2.6$ vs. `SF + LN`, `AGN D = 0.17`).
   - Counterfactual shifting of $\mu_{\rm SF}$ by $\Delta\mu_{\rm SF} \in [-0.6, +0.6]\,$dex on `z[0.2,0.8) M[-24,-23)` under the `SF + LN` MLE (where pure-AGN mode count $= 1$ by construction) illustrates that superposing two unimodal emitters (SF + jet) can produce a shallow total-$R$ minimum that migrates linearly with host SFR from $x_{\min} = 1.00$ ($D = 0.128$) to $x_{\min} = 2.05$ ($D = 0.961$).

4. **Quantitative effect of relativistic Doppler boosting on mode count (Pillar 6):**
   - On the unbiased bright LoTSS sample ($F_{144} \ge 5\,$mJy, $N = 725$, $N_{3\text{-band}} = 511$), **$62.2\%$** of quasars display concave-upward 3-band curvature ($\mathrm{med}[\alpha_{1400}^{3000} - \alpha_{144}^{1400}] = +0.104$, $+0.134$ for steep-spectrum $\alpha_{144}^{1400} < -0.5$ sources). Physical core+lobe Doppler beaming beats a single straight power law (`1G`) by $\Delta\mathrm{BIC} = -19.7$ ($p=2$: $\Gamma = 3.18, f_{c,5} = 0.220, \alpha_{\rm core} = +0.34$) and $\Delta\mathrm{BIC} = -17.3$ ($p=3$: $\Gamma = 1.96, f_{c,5} = 0.103, \alpha_{\rm core} = +0.33$), boosting observed $\log_{10} R \ge 2.0$ tail counts (100% FIRST/VLASS-detected in composite $y_{5,\mathrm{emp}}$) by **$+37.2\%$** from 144 MHz (`288`) to composite 5 GHz (`395`).
   - Our two-regime forward beaming grid ($p \in \{2, 3\}, \Gamma \in [1, 10]$) demonstrates a sharp physical dichotomy:
     - **On a unimodal parent:** Neither Regime A (Core + Isotropic Lobe) nor Regime B (Compact Beamed Core) creates a second mode across all 48 tested configurations (`uni_parent_modes == 1, D = 1.000` everywhere).
     - **On an intrinsically bimodal parent ($D_0 = 0.250$):** Regime A (Core + Isotropic Lobe, $f_{c,5} \in [0.02, 0.50]$, normalized continuously at $\Gamma = 1$) **moderately softens yet preserves 2 distinct modes across all $\Gamma \in [1, 10]$** ($D$ rises smoothly from $0.250$ to $0.258 / 0.317 / 0.464$ at $p=2$ and $0.258 / 0.321 / 0.476$ at $p=3$) because the isotropic lobe floors off-axis sources; by contrast, Regime B (Compact Beamed Core without an isotropic lobe floor) **rapidly fills and completely erases the dip via off-axis de-beaming**, driving $D: 0.250 \to 0.624\ (\Gamma=2) \to 0.973\ (\Gamma=3) \to 1.000$ (strictly unimodal for $\Gamma \ge 5$ at $p=2$, and already by $\Gamma \ge 3$ at $p=3$). Empirically, moving from beaming-weak 144 MHz to composite 5 GHz ($y_{5,\mathrm{emp}}$) reduces pooled PAV non-monotonicity $G^2$ from $11.16\ (p = 0.023) \to 3.51\ (p = 0.548)$ at $z < 1.4$ and $2.29 \to 0.43\ (p = 0.778)$ overall (and $3.09 \to 0.46$ in disjoint LoTSS DR2).

---

## 1. Curated Dataset, Optical Selection, Multi-Component Radio Aggregation & Noise Audit (Pillar 1)

All source catalogs are retrieved programmatically from the VizieR CfA mirror (`vizier.cfa.harvard.edu`) by [`build_catalog.py`](file://build_catalog.py) and stored as compact offline-ready Parquet tables in [`data/`](file://data/):

- **Primary HETDEX sample ([`hetdex_quasars.parquet`](file://data/hetdex_quasars.parquet), $3.6\,$MB):** SDSS DR16Q (`VII/289/dr16q`, Lyke et al. 2020) cross-matched ($\le 2''$, deduplicated to zero pairs $<2''$) with the LoTSS DR1 HETDEX forced-photometry quasar catalog (`J/A+A/622/A11/catalog`, Gürkan et al. 2019; Shimwell et al. 2019, $\delta \ge 45^\circ$), FIRST (`VIII/92/first14`, Helfand et al. 2015, sidelobe probability $p(S) < 0.05$), and VLASS Epoch 1 Quick Look (`J/ApJS/255/30/comp`, Gordon et al. 2021, `DupFlag < 2 & QualFlag == 0`, with Gordon+21's $+15\%$ flux-scale correction $S_{3\,\mathrm{GHz}} = S_{\rm raw}/0.85$ as fiducial and raw flux tested in Pillar 7). Total matched catalog: $N = 42{,}567$; after valid optical/radio cuts ($0.2 \le z < 3.4, M_i[z=2] < 0, f_{4400} > 0, \sigma_{144} > 0$):
  - **Baseline BOSS/eBOSS non-FIRST-only mask cut (`is_boss_eboss & ~radio_only`):** **$N = 38{,}403$** (baseline analysis sample across Pillars 1–7).
  - **Positive documented targeting subsets (Pillar 1B audit, full 6-mask columns stored in `data/*.parquet`):** `opt_wise_qso` (**$N = 35{,}134$**, requiring an explicit radio-independent optical, optical+WISE, or optical-variability QSO bit across `Btarg1, eBOSST0/1/2, Atarg1/2`), `opt_qso_main` (**$N = 29{,}111$**, main-survey BOSS/eBOSS optical/variability QSO bits only, excluding all `Atarg1/2`-only targets), and `opt_pure_nowise` (**$N = 19{,}214$**, strictly optical photometric/variability bits with no WISE/UKIDSS dependency).
  - **SDSS-I/II Legacy (`Btarg1 == -1`):** $N = 3{,}428$ (excluded from primary sample; audited below).
  - **Legacy FIRST-only (`radio_only`):** $N = 140$ ($100\%$ FIRST-matched; excluded); **strict radio/blazar-only (`radio_only_strict`, lacking any `opt_wise_qso` bit):** $N = 219$ across the full catalog.
- **Disjoint sky comparison sample ([`val_lotss2_quasars.parquet`](file://data/val_lotss2_quasars.parquet), $1.2\,$MB):** SDSS DR16Q in $\mathrm{RA}\in[185^\circ, 205^\circ],\,\delta\in[30^\circ, 40^\circ]$ ($\sim 164\,\mathrm{deg}^2$, completely disjoint from HETDEX $\delta \ge 45^\circ$) restricted to the active LoTSS DR2 footprint (`J/A+A/659/A1/catalog`, Shimwell et al. 2022, nearest LoTSS DR2 source $< 5'$), cross-matched identically to LoTSS DR2, FIRST, and VLASS: **$N = 15{,}415$** baseline mask-cut BOSS/eBOSS quasars ($14{,}853$ `opt_wise_qso`, $14{,}689$ `opt_qso_main`, $7{,}976$ `opt_pure_nowise`; $0.2 \le z < 3.4$, zero duplicates $< 1''$).

### 1.1 Optical Targeting Audit, Positive Optical Cuts & SDSS-I/II Radio-Targeting Bias

In SDSS DR16Q, legacy SDSS-I/II quasars (`Btarg1 == -1`, where two's-complement bit testing must be masked by `vals > 0`) retain unflagged `TARGET_QSO_FIRST` radio-selected quasars. Table 1.1a demonstrates that including SDSS-I/II inflates the FIRST detection fraction by **$1.8\times$ to $19.3\times$** at fixed $(z, M_i)$ relative to the baseline BOSS/eBOSS mask cut (`Btarg1 >= 0 & ~radio_only`).

**Audit of `flag_targeting` and why the baseline mask cut is not purely optical:** Auditing all six DR16Q targeting bitmasks (`Btarg1, eBOSST0, eBOSST1, eBOSST2, Atarg1, Atarg2`) against official SDSS-III/IV bit definitions (`sdssMaskbits.par` / SDSS DR16Q Lyke et al. 2020) shows that the baseline negative mask cut (`Btarg1 >= 0 & ~radio_only`) is **not** a purely optical sample for two distinct reasons:
1. **No positive optical targeting requirement:** $6{,}728$ of $38{,}403$ baseline HETDEX quasars ($17.5\%$; $320$ of $15{,}415$ in VAL) have `Btarg1 = eBOSST0 = eBOSST1 = eBOSST2 = 0` and enter exclusively via `Atarg1/Atarg2`. While most are radio-independent optical+WISE QSO targets (`WISE_BOSS_QSO`, `QSO_WISE_FULL_SKY`, `QSO_EBOSS_W3_ADM`), this also admits explicit radio/blazar ancillary targets (`RADIO_2LOBE_QSO`, `QSO_RADIO*`, `BLAZ*`). Moreover, eBOSS `CORE` itself (`eBOSST0/1` bit 10) uses SDSS optical + WISE IR (`XDQSOz+WISE`).
2. **Non-optical bits counted as optical in `~radio_only`:** Non-optical, calibration, X-ray, and known-QSO re-observation bits (`DR9_CALIB_TARGET`, `QSO_KNOWN_MIDZ`, `QSO_REOBS`/`QSO1_REOBS`, `QSO1_BAD_BOSS`, `SPIDERS_*`, `TDSS_FES_*`) were treated as non-FIRST bits, leaking **$20$ FIRST-targeted quasars** ($19$ FIRST-detected: $12$ `QSO_EBOSS_FIRST+DR9_CALIB_TARGET`, $6$ `QSO_FIRST_BOSS+QSO_KNOWN_MIDZ`, $2$ `QSO1_EBOSS_FIRST+QSO1_BAD_BOSS`), **$75$ radio/blazar ancillary targets** ($57$ FIRST-detected), **$57$ SPIDERS X-ray targets** ($8.8\%$ FIRST), **$258$ `TDSS_FES_*` known-QSO follow-ups** ($17.8\%$ FIRST), **$2{,}190$ `REOBS/KNOWN` targets** ($2.9\%$ FIRST), and **$353$ SDSS-RM-only targets** (`1.7%` FIRST). Altogether, **$3{,}269$ ($8.5\%$)** of the $38{,}403$ baseline HETDEX quasars ($562$ of $15{,}415$ in VAL) lack a documented independent optical / optical+WISE / optical-variability targeting bit (`opt_wise_qso`), and those excluded sources have a **`6.58%`** FIRST detection rate (`215/3,269`, **$3.7\times$** higher than `1.76%` in `opt_wise_qso`; in VAL, `8.72%` vs. `1.58%`, **$5.5\times$**).

We therefore narrow the baseline population description throughout to the actual mask cut (`Btarg1 >= 0 & ~radio_only`), revise `flag_targeting` in [`build_catalog.py`](file://build_catalog.py) to fetch `Atarg1/Atarg2` and store all six raw bitmasks plus positive documented targeting flags (`opt_wise_qso`, `opt_qso_main`, `opt_pure_nowise`) in `data/*.parquet`, and quantify the exact impact of all positive targeting cuts across every mode comparison ([`pillar1b_targeting_mode_comparison.csv`](file://outputs/pillar1b_targeting_mode_comparison.csv), Table 1.1b). Notably, in `z[0.8,1.4)_M[-26,-25)` (the sole `7.40` spline outlier on `mask_cut`), **`8` of `32` FIRST detections** were non-optical contaminants (`5` radio-selected blazars `BLAZGXR`/`BLAZGRQSO`/`BLAZGRFLAT` + `3` bright `TDSS_FES` follow-ups), and in `z[0.8,1.4)_M[-24,-23)`, **`11` of `77` FIRST detections** were `5` `RADIO_2LOBE_QSO` + `5` leaked `QSO_EBOSS_FIRST`/`QSO1_EBOSS_FIRST` + `1` `SPIDERS_RASS_AGN`. Removing these under `opt_wise_qso` drops `z[0.8,1.4)_M[-26,-25)` from `J3step NP 2dObj = 7.40` to **`4.70`** (and from `4.37` to **`2.56`** under the calibrated HF model; `L144 NP = 0.11`).

**Table 1.1a — SDSS-I/II Legacy (`Btarg1 == -1`) vs. Baseline BOSS/eBOSS Mask Cut (`Btarg1 >= 0 & ~radio_only`):**

| $(z, M_i[z=2])$ Bin | $N_{\rm SDSS\text{-}I/II}$ | FIRST Frac (SDSS-I/II) | $N_{\rm BOSS/eBOSS}$ | FIRST Frac (BOSS/eBOSS) | Inflation Ratio |
|---|---:|---:|---:|---:|---:|
| $z\in[0.2,0.8),\ M_i\in[-24,-23)$ | 319 | 7.21% | 1,157 | 3.03% | **2.38×** |
| $z\in[0.8,1.4),\ M_i\in[-26,-25)$ | 653 | 7.35% | 807 | 3.59% | **2.05×** |
| $z\in[0.8,1.4),\ M_i\in[-25,-24)$ | 163 | 19.63% | 3,410 | 1.82% | **10.80×** |
| $z\in[0.8,1.4),\ M_i\in[-24,-23)$ | 34 | 8.82% | 4,672 | 1.50% | **5.89×** |
| $z\in[1.4,2.0),\ M_i\in[-26,-25)$ | 311 | 13.83% | 3,346 | 1.85% | **7.46×** |
| $z\in[1.4,2.0),\ M_i\in[-25,-24)$ | 21 | 23.81% | 5,427 | 1.23% | **19.29×** |
| $z\in[2.0,2.6),\ M_i\in[-27,-26)$ | 57 | 14.04% | 1,835 | 4.14% | **3.39×** |
| $z\in[2.0,2.6),\ M_i\in[-26,-25)$ | 27 | 3.70% | 3,563 | 2.02% | **1.83×** |

**Table 1.1b — Mode-Comparison Sensitivity to Positive Documented Optical Targeting Cuts ([`pillar1b_targeting_mode_comparison.csv`](file://outputs/pillar1b_targeting_mode_comparison.csv), $G = 329$):**

| Slice / Core Bin | `mask_cut` ($N$, `L144 / J3step / J3cal` NP) | `opt_wise_qso` ($N$, `L144 / J3step / J3cal` NP) | `opt_qso_main` ($N$, `L144 / J3step / J3cal` NP) | `opt_pure_nowise` ($N$, `L144 / J3step / J3cal` NP) |
|---|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 (`1.54 / 0.41 / 0.25`) | 1,080 (`2.09 / 0.73 / 0.71`) | 663 (`1.09 / 0.90 / 0.80`) | 588 (`1.12 / 0.85 / 0.79`) |
| `z[0.8,1.4)_M[-26,-25)` | 807 (`0.88 / 7.40 / 4.37`) | 785 (`0.11 / 4.70 / 2.56`) | 238 (`0.88 / 5.94 / 4.53`) | 164 (`0.35 / 4.14 / 3.14`) |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 (`1.64 / 0.05 / 0.21`) | 3,358 (`1.50 / 0.21 / 0.19`) | 2,108 (`0.37 / 0.01 / 0.00`) | 1,444 (`0.07 / 0.36 / 0.15`) |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 (`2.05 / 2.32 / 1.47`) | 4,612 (`1.56 / 2.38 / 1.31`) | 4,338 (`1.53 / 1.70 / 0.65`) | 2,374 (`0.37 / 0.63 / 0.23`) |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 (`0.00 / 0.14 / 0.17`) | 3,293 (`0.00 / 0.21 / 0.24`) | 1,979 (`0.01 / 0.03 / 0.01`) | 1,371 (`0.04 / 0.06 / 0.03`) |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 (`0.56 / 0.59 / 0.58`) | 5,363 (`0.52 / 0.61 / 0.59`) | 5,049 (`0.40 / 0.81 / 0.47`) | 2,781 (`0.16 / 0.31 / 0.09`) |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 (`1.02 / 1.48 / 0.72`) | 1,596 (`0.71 / 1.22 / 0.56`) | 1,220 (`1.32 / 0.44 / 0.31`) | 1,149 (`1.38 / 0.65 / 0.38`) |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 (`0.05 / 0.29 / 0.08`) | 2,676 (`0.31 / 0.28 / 0.05`) | 2,390 (`0.27 / 0.43 / 0.09`) | 2,047 (`0.16 / 0.32 / 0.11`) |
| **15-bin LoTSS Max (`N`, `skt<M2`)** | `36,263` (`2.05`, `10/15`) | `33,497` (`2.09`, `11/15`) | `27,756` (`1.53`, `14/15`) | — |
| **Pooled HETDEX PAV (`N`, $G^2, p$, dip $p$)** | `30,529` (`0.43, 0.789, 0.999`) | `28,405` (`2.67, 0.412, 0.993`) | `23,088` (`2.03, 0.487, 0.998`) | `14,609` (`1.47, 0.674, 0.992`) |
| **Pooled VAL PAV (`N`, $G^2, p$, dip $p$)** | `12,096` (`0.46, 0.759, 0.990`) | `11,751` (`0.75, 0.662, 0.975`) | `11,621` (`1.05, 0.562, 0.964`) | `5,877` (`0.67, 0.846, 0.990`) |

*(Note: Under `opt_qso_main` and `opt_pure_nowise`, bright intermediate-$z$ bin `z[0.8,1.4)_M[-26,-25)` shrinks to $N = 238$ / $164$ with only $10$ / $8$ FIRST detections because most bright $z\sim 1$ BOSS/eBOSS quasars were targeted via optical+WISE ancillary bits `WISE_BOSS_QSO` / `QSO_WISE_FULL_SKY`. Across all 7 remaining core bins, all 15 LoTSS bins, and pooled HETDEX/VAL tails, positive optical targeting cuts preserve — and typically strengthen — the unimodal conclusion.)*

### 1.2 Multi-Component Extended Lobe Recovery, Optical $f_{4400}$ & Reddening Audit

- **Extended FR-II Lobe Recovery:** Because FIRST ($5''$) and VLASS ($2.5''$) resolve extended FR-II double lobes that lack bright cores at the optical position, simple $2.5''$ core matching misses a substantial fraction of genuinely radio-loud quasars. Summing all components within $2.5''$ plus symmetric double-lobe pairs within $30''$ whose flux-weighted centroid lies within $6''$ of the optical quasar raises recovery among bright LoTSS quasars ($F_{144} \ge 200\,$mJy, $N = 240$) from **$77.9\% \to 97.5\%$** in FIRST and **$82.5\% \to 92.5\%$** in VLASS.
- **Rest-Frame $4400\,\text{\AA}$ Monochromatic Flux Density:** Computed by log-linearly interpolating Galactic-extinction-corrected SDSS $(u, g, r, i, z)$ broadband fluxes directly across the two bracketing bands for $\lambda_{\rm obs} = 4400(1+z)\,\text{\AA} \in [3551, 8932]\,\text{\AA}$ ($z \le 1.03$), and falling back directly to the Galactic-extinction-corrected $i$-band power-law K-correction ($\alpha_{\rm opt} = -0.5$) for $z > 1.03$ (`build_catalog.py`, `compute_optical_4400`). For $z < 1.03$ ($N = 6{,}693$), our SED-interpolated $f_{4400}$ agrees with the canonical $i$-band ($\alpha_{\rm opt} = -0.5$) estimator to median $+0.0058\,$dex and $\mathrm{IQR}/1.349 = 0.0442\,$dex; both estimators and an explicit $\sigma_{K,\mathrm{opt}} = 0.10\,$dex optical K-correction scatter are tested in Pillar 7.
- **Optical Color & Flux Completeness:** RL quasars ($\log_{10} R_{144} \ge 1.0$) are slightly redder in $(g - i)_0$ than RQ quasars ($\Delta(g-i)_0 = -0.014$ to $+0.145\,$mag across the 6 brightest core bins, consistent with dust-reddened radio-excess quasars in Yue et al. 2024). Faint bins (`z[0.8,1.4) M[-24,-23)`: $16.9\%$ at $i_0 < 20.5$; `z[1.4,2.0) M[-25,-24)`: $21.0\%$) sit near the BOSS/eBOSS magnitude limit, whereas bright bins (`z[0.8,1.4) M[-26,-25)`: $100.0\%$; `z[1.4,2.0) M[-26,-25)`: $95.2\%$; `z[0.2,0.8) M[-24,-23)`: $93.1\%$; `z[0.8,1.4) M[-25,-24)`: $87.8\%$) are highly complete; restricting to $i_0 < 20.5$ is explicitly tested in Pillar 7.

### 1.3 Forced-Flux Noise Tail Calibration (Non-Gaussian Interferometric Noise)

Across all $N = 38{,}403$ BOSS/eBOSS forced-photometry measurements in LoTSS DR1, negative-SNR fractions are $P(\mathrm{SNR} < 0) = 20.65\%$, $P(\mathrm{SNR} < -2) = 2.58\%$, $P(\mathrm{SNR} < -3) = 0.635\%$ (**$4.7\times$** above the pure zero-signal Gaussian expectation $0.135\%$), $P(\mathrm{SNR} < -4) = 0.143\%$, and $P(\mathrm{SNR} < -5) = 0.031\%$, reflecting residual interferometric sidelobes and confusion around bright sources. Table 1.2 compares noise models on the rich reference bin `z[0.8,1.4) M[-25,-24)` ($N = 3{,}410$):

| Noise Model ($\sigma_{\rm tot} = \sqrt{(\kappa\sigma_{144})^2 + (0.10\,S)^2}$) | $\ln\mathcal{L}_{M_2}$ | $\Delta\ln\mathcal{L}$ vs Gauss(1.0) | $w_{\rm RL}$ | $\mu_1$ | $\sigma_1$ | $\mu_2$ | $\sigma_2$ | $2\Delta\ln\mathcal{L}_{\rm M2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Gaussian ($\kappa = 1.00$) | $-1009.25$ | $0.0$ | 0.114 | $-0.330$ | 0.511 | $-0.320$ | 1.828 | 0.000 |
| Gaussian ($\kappa = 1.25$) | $-878.20$ | $+131.1$ | 0.028 | $-0.355$ | 0.521 | $+1.896$ | 0.962 | 0.001 |
| Gaussian ($\kappa = 1.35$) | $-852.41$ | $+156.8$ | 0.033 | $-0.357$ | 0.504 | $+1.661$ | 1.066 | 0.000 |
| Student-$t$ ($\nu = 6, \kappa = 1.05$) | $-884.75$ | $+124.5$ | 0.028 | $-0.352$ | 0.518 | $+1.899$ | 0.960 | 0.006 |
| **Student-$t$ ($\nu = 5, \kappa = 1.05$, fiducial)** | **$-878.71$** | **$+130.5$** | **0.029** | **$-0.354$** | **0.511** | **$+1.831$** | **0.990** | **0.000** |
| Student-$t$ ($\nu = 4, \kappa = 0.95$) | $-900.29$ | $+109.0$ | 0.113 | $-0.330$ | 0.478 | $-0.320$ | 1.821 | 0.000 |

Heavy-tailed Student-$t(\nu = 5, \kappa = 1.05)$ improves the log-likelihood by **$+130.5$** over naive Gaussian ($\kappa = 1.00$), matches the negative-SNR tail without distorting the RQ core, and yields identical unimodality ($2\Delta\ln\mathcal{L}_{\rm M2} \le 0.006$) across all 6 noise models.

---

## 2. Exact Mathematical Formulations & Limiting-Case Verification

All inference methods are implemented in [`rl_models.py`](file://rl_models.py) and executed deterministically by [`run_all.py`](file://run_all.py).

1. **Zero-Aliasing Cell-Integrated LoTSS 144 MHz Likelihood Kernel:** For quasar $i$ with forced linear flux $F_{144,i}$, RMS $\sigma_{144,i}$, optical $f_{4400,i}$, and fixed-$\alpha$ conversion factor $c_i(\alpha) = f_{4400,i}\,[0.144(1+z_i)/5.0]^{\alpha}$ ($\alpha = -0.70$), true flux at grid cell $y_g \pm \Delta y/2$ is $S_{i,g} = c_i 10^{y_g}$ with total scale $s_{i,g} = \sqrt{(\kappa\sigma_{144,i})^2 + (f_{\rm cal} S_{i,g})^2}$. Whenever the cell spans $\Delta u_{i,g} = (S_{i,g}^+ - S_{i,g}^-)/s_{i,g} \ge 0.25$ (which occurs for every high-SNR detection), midpoint quadrature aliases severely; we therefore replace midpoint evaluation with the exact analytical cell-CDF integral
   $$K_{i,g} = \frac{F_{t_5}(u_{i,g}^-) - F_{t_5}(u_{i,g}^+)}{\ln 10\, S_{i,g}}, \qquad u_{i,g}^\pm = \frac{F_{144,i} - S_{i,g}^\pm}{s_{i,g}},$$
   using a closed-form cancellation-free Student-$t(\nu=5)$ CDF with symmetry flip for $u > 0$ and 4-term asymptotic expansion for $|u|/\sqrt{5} > 15$. This guarantees exact likelihood normalization and convergence to $2.4\times 10^{-5}$ relative log-likelihood across $G = 165 \to 329 \to 657$.

2. **Left-Censored High-Frequency (FIRST / VLASS) & Exact Joint 3-Frequency Rest-Frame 5 GHz Kernel:** For flux-limited high-frequency surveys (nominal peak-flux limits $S_{\rm lim,1.4} = \max(1.0, 5\sigma_{1.4} + 0.25)\,$mJy for FIRST and $S_{\rm lim,3.0} = \max(0.75/0.85, 5\sigma_{3.0})\,$mJy for VLASS), the Joint 3-Band rest-frame 5 GHz kernel marginalizes spectral index $\alpha$ over $p(\alpha)$ strictly independent of $y_5$ (guaranteeing zero artificial boundary steps in $y_5$) via $N_\alpha = 45$-point Gauss–Legendre quadrature on $[-1.6, +0.8]$:
   $$K^{(3)}_{i,g} = \int_{-1.6}^{+0.8} p(\alpha)\,K^{(144)}_{i,g}(\alpha)\,P(F_{1400,i}^{\rm cens}\mid y_g,\alpha)\,P(F_{3000,i}^{\rm cens}\mid y_g,\alpha)\,d\alpha,$$
   with fiducial steep+flat prior $p(\alpha) = 0.70\,\mathcal{N}(-0.73, 0.18^2) + 0.30\,\mathcal{N}(-0.10, 0.30^2)$ (cross-checked against universal Gaussian $\mathcal{N}(-0.63, 0.35^2)$ and fixed $\alpha = -0.70$ in Pillar 7). We implement two self-consistent high-frequency observing models in `build_joint_3band_kernel` and `simulate_3band_catalog` (`rl_models.py`):
   - **Baseline sharp-step model (`hf_model="step"`):** Detections use log-flux Gaussian PDFs with $0.06/0.08\,$dex calibration scatter; non-detections use left-censored CDFs at $S_{\rm lim,b}$ with width $0.08/0.10\,$dex and $\epsilon_{\rm miss} = 0.005$. As shown in Section 4.4, this idealized model over-predicts dual detections and under-predicts FIRST-only and VLASS-only detections.
   - **Empirically calibrated smooth-completeness + variability/curvature model (`hf_model="calibrated"`):** Accounts for (i) gradual peak-to-total completeness roll-off with 50%-completeness total flux $S_{50,b} = c_b S_{{\rm lim},b}$ and width $\sigma_{{\rm comp},b}$, (ii) asymptotic high-flux miss floor $\epsilon_b$ (extended FR-II lobe resolution loss in VLASS's $2.5''$ beam and catalog quality flags), and (iii) multi-epoch (~23 yr) radio variability plus concave-upward spectral curvature ($\sigma_{{\rm HF},b}$, $\Delta\log_{10} F_{30}$):
     $$p(D_b = 1, \ell_{{\rm obs},b} \mid \mu_b) = (1 - \epsilon_b)\,\Phi\!\left(\frac{\ell_{{\rm obs},b} - \ell_{50,b}}{\sigma_{{\rm comp},b}}\right)\,\mathcal{N}(\ell_{{\rm obs},b};\,\mu_b,\,\sigma_{{\rm tot},b}^2), \qquad P(D_b = 0 \mid \mu_b) = (1 - \epsilon_b)\,\Phi\!\left(\frac{\ell_{50,b} - \mu_b}{\sqrt{\sigma_{{\rm tot},b}^2 + \sigma_{{\rm comp},b}^2}}\right) + \epsilon_b,$$
     with $\mu_{14} = \log_{10} S_{1400}(y_g,\alpha)$, $\mu_{30} = \log_{10} S_{3000}(y_g,\alpha) + \Delta\log_{10} F_{30}$, and calibrated parameters (`HF_CAL_PARAMS` in `rl_models.py`): $c_{14} = 1.40, \sigma_{{\rm comp},14} = 0.16, \epsilon_{14} = 0.05, \sigma_{\rm HF,14} = 0.19\,$dex; $c_{30} = 1.40, \sigma_{{\rm comp},30} = 0.14, \epsilon_{30} = 0.10, \sigma_{\rm HF,30} = 0.21\,$dex, $\Delta\log_{10} F_{30} = +0.040\,$dex. By the Gaussian-probit identity, $\int p(D_b=1,\ell\mid\mu_b)\,d\ell + P(D_b=0\mid\mu_b) \equiv 1$ identically (verified numerically to `1.00000000` in our self-tests).

3. **Parametric & Non-Parametric Unimodal-Envelope Models:**
   - Parametric family: `M1` (1-Gaussian, $k=2$), `M1-skew` (Skew-Normal, $k=3$, strictly unimodal), `M1-skt` (split Gaussian-left / Student-$t$-right power-law tail, $k=4$, strictly unimodal), `M2-uni` (2-Gaussian constrained strictly to 1 mode, $k=5$), and `M2-bi` (unconstrained 2-Gaussian, $k=5$, optimized with exact-gradient L-BFGS-B).
   - Non-parametric family: penalized log-linear B-spline $\ln p(y) = B(y)f - \ln Z$ on $n_{\rm knots} = 33$ uniform knots across $[-2.0, +4.4]$ with curvature penalty $\lambda\sum (\Delta^2 f_j)^2$ ($\lambda = 2.0$, exact analytic gradients), comparing the unconstrained Free Spline against the **Strictly Unimodal Envelope** ($f = M(d^{\odot 2})$ guaranteeing monotonicity up to knot $k_0$ and non-increasing beyond $k_0$, scanned over $k_0$), yielding $2\Delta\mathrm{Obj} = 2(\mathrm{Obj}_{\rm uni} - \mathrm{Obj}_{\rm free})$.

4. **Model-Free PAV Antitonic Poisson LRT:** Above $\log_{10} R = 0.50$ (14 bins of width $0.25\,$dex in $[0.50, 4.00)$), any unimodal density whose primary peak lies at $\log_{10} R < 0.5$ has monotonically non-increasing Poisson intensities $\lambda_0 \ge \lambda_1 \ge \cdots \ge \lambda_{13}$. The exact constrained MLE $\hat{\lambda}^{\rm iso}$ is given by the Pool Adjacent Violators (PAV) algorithm, with deviance $G^2 = 2\sum_{j: y_j > 0} y_j \ln(y_j / \hat{\lambda}^{\rm iso}_j)$ calibrated by $B = 5{,}000$ parametric Poisson bootstraps from $\hat{\lambda}^{\rm iso}$.

5. **Exact Split-at-$R/2$ Linear-Flux SF+AGN Convolution & Two-Regime Relativistic Beaming:**
   - For $R_{\rm tot} = R_{\rm SF} + R_{\rm AGN}$ with $u = \log_{10} R_{\rm SF} \sim \mathcal{N}(\mu_{\rm SF}, \sigma_{\rm SF}^2)$ and $v = \log_{10} R_{\rm AGN} \sim g_A(v)$, splitting the integral at $R_{\rm tot}/2$ ($u \le y - \log_{10} 2$ and $v < y - \log_{10} 2$) bounds the Jacobian $10^y/(10^y - 10^x) \in [1, 2]$ everywhere. For `SF + PL` and `SF + Sch`, we evaluate via 64-point mapped Gauss–Legendre quadrature (`additive_sf_agn_pdf`); for `SF + LN` and `SF + BiAGN`, we use exact truncation-free analytic two-Gaussian convolution (`additive_two_gauss_pdf`, integrating over each Gaussian's $\pm 6\sigma$ support directly by linearity of convolution), eliminating any finite-grid truncation for arbitrary $\mu_{\rm AGN}$.
   - **Regime A (Core + Isotropic Steep Lobe):** $R_{5,\mathrm{tot}} = R_{\rm unbeamed}\,[1 + f_{c,5}(\delta(\theta)^p + \delta(\pi-\theta)^p)]/(1 + 2f_{c,5})$, $\delta(\theta) = [\Gamma(1 - \beta\cos\theta)]^{-1}$, $\cos\theta \sim U(0,1)$, normalized by $(1 + 2f_{c,5})$ so $\Gamma = 1$ is the exact continuous identity ($R_{5,\mathrm{tot}} = R_{\rm unbeamed}$), integrated via change of variable $1 - \cos\theta = t^2$ with 120-point Gauss–Legendre quadrature resolving the $\theta \sim 1/\Gamma$ beaming cone.
   - **Regime B (Compact Beamed Core, no isotropic lobe floor):** $R_{5,\mathrm{core}} = R_{\rm int}\,[\delta(\theta)^p + \delta(\pi-\theta)^p]/2$ (exact identity at $\Gamma = 1$).

6. **Limiting-Case Self-Tests (verified automatically on every run of `run_all.py`):**
   - `t5_pdf` max rel. err vs `scipy.stats.t.pdf` on $|u| \le 10^4$: **$2.59\times 10^{-15}$**.
   - `t5_cdf` max rel. err vs `scipy.stats.t.cdf` on $|u| \le 10^4$: **$1.61\times 10^{-9}$**.
   - Split-$R/2$ `additive_sf_agn_pdf` and analytic `additive_two_gauss_pdf` normalization integrals: **`1.000000000000`**; max absolute difference between analytic and grid convolution on an interior Gaussian: **`1.40e-4`**.
   - Doppler boosting integrals & $\Gamma \to 1$ continuity: Core+Lobe integral **`1.000000000000`**, Core+Lobe $\Gamma = 1.0002$ vs. $\Gamma = 1$ continuity error **`5.20e-6`**, Compact Core integral **`1.000000000000`**, Compact Core $\Gamma = 1$ identity error **`0.0`**.
   - PAV antitonic LRT on monotone counts `[100,60,30,15,10,5,2,1]`: $G^2 = 0.0$; on bimodal counts `[100,30,5,5,25,30,10,2]`: $G^2 = 34.75$.
   - Calibrated HF selection probability conservation $\int p(D=1,\ell\mid\mu)\,d\ell + P(D=0\mid\mu)$: **`1.00000000`** (`|err| < 1e-6`).

---

## 3. All 15 $(z, M_i)$ Bins in 144 MHz-Based $R$ (LoTSS 144 MHz, Fixed $\alpha = -0.70$; Pillar 2)

Table 3.1 presents the complete exact cell-CDF ($G = 329, \Delta y = 0.025$) LoTSS 144 MHz fits across all **15 explicit $(z, M_i[z=2])$ bins** ($N = 36{,}263$ baseline mask-cut BOSS/eBOSS quasars; saved in [`pillar2_lotss_15bins.csv`](file://outputs/pillar2_lotss_15bins.csv), with positive optical targeting checks in Table 1.1b and [`pillar1b_targeting_mode_comparison.csv`](file://outputs/pillar1b_targeting_mode_comparison.csv)). Because these fits convert observed 144 MHz flux using a fixed $\alpha = -0.70$, they measure **144 MHz-based radio loudness** ($R_{144}$, equivalently rest-frame 144 MHz radio-to-optical ratio shifted by a redshift-dependent constant). As quantified by injection-recovery in Section 4.3, spectral-index scatter $p(\alpha)$ smears an intrinsic 5 GHz dip across the large $144\,\mathrm{MHz} \to 5\,\mathrm{GHz}$ lever arm ($\sim 1.2\text{--}1.4\,$dex); accordingly, **this 15-bin result applies to 144 MHz-based $R$ only**, while rest-frame 5 GHz inference is restricted to the 8 core Joint 3-Band bins in Section 4.

| $(z, M_i[z=2])$ Bin | $N$ | $\log R_{144,5\sigma}$ | $\Delta\mathrm{BIC}_{M_1-M_2}$ | $\Delta\mathrm{BIC}_{\mathrm{skt}-M_2}$ | $2\Delta\ln\mathcal{L}_{M_2}$ | $\mu_1$ | $\sigma_1$ | $w_{\rm RL}$ | $M_2$ Modes ($D$) | $x_{\min,M_2}$ | $\mathrm{NP}\ 2\Delta\mathrm{Obj}$ | $\mathrm{NP}\ D$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | +0.10 | +231.5 | +18.0 | 3.81 | $-0.29$ | 0.49 | 0.019 | 2 (0.44) | +1.45 | 1.54 | 0.51 |
| `z[0.2,0.8)_M[-23,-22)` | 1,434 | +0.35 | +116.8 | **$-14.2$** | **0.00** | $-0.43$ | 0.52 | 0.061 | **1 (1.00)** | — | 0.71 | 0.56 |
| `z[0.8,1.4)_M[-26,-25)` | 807 | $-0.08$ | +205.0 | +14.7 | 2.93 | $-0.47$ | 0.48 | 0.039 | 2 (0.60) | +1.17 | 0.88 | 0.64 |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | +0.17 | +519.6 | +6.1 | **0.00** | $-0.35$ | 0.51 | 0.029 | **1 (1.00)** | — | 1.64 | 0.76 |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | +0.47 | +704.6 | +1.0 | 1.91 | $-0.24$ | 0.48 | 0.020 | 2 (0.82) | +1.55 | 2.05 | 0.72 |
| `z[0.8,1.4)_M[-23,-22)` | 1,460 | +0.67 | +163.0 | **$-17.9$** | **0.00** | $-0.19$ | 0.46 | 0.047 | **1 (1.00)** | — | 0.51 | 0.83 |
| `z[1.4,2.0)_M[-27,-26)` | 592 | $-0.12$ | +60.5 | **$-0.7$** | 0.59 | $-0.51$ | 0.54 | 0.021 | 2 (0.35) | +1.27 | 0.46 | 0.71 |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | +0.14 | +392.3 | **$-15.9$** | **0.00** | $-0.39$ | 0.48 | 0.107 | **1 (1.00)** | — | 0.00 | 0.98 |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | +0.46 | +552.4 | **$-35.6$** | **0.00** | $-0.24$ | 0.47 | 0.082 | **1 (1.00)** | — | 0.56 | 0.97 |
| `z[1.4,2.0)_M[-24,-23)` | 2,248 | +0.71 | +224.3 | **$-40.9$** | 0.84 | $-0.11$ | 0.46 | 0.015 | 2 (0.83) | +1.63 | 0.72 | 0.83 |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | +0.10 | +323.1 | **$-0.9$** | **0.00** | $-0.36$ | 0.47 | 0.178 | **1 (1.00)** | — | 1.02 | 0.66 |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | +0.43 | +408.5 | **$-11.1$** | 0.35 | $-0.28$ | 0.51 | 0.024 | 2 (0.94) | +1.60 | 0.05 | 0.93 |
| `z[2.0,2.6)_M[-25,-24)` | 2,991 | +0.76 | +131.8 | **$-23.0$** | **0.00** | $-0.14$ | 0.48 | 0.131 | **1 (1.00)** | — | 0.48 | 1.00 |
| `z[2.6,3.4)_M[-28,-26)` | 1,792 | +0.23 | +241.6 | +0.4 | **0.00** | $-0.39$ | 0.55 | 0.040 | **1 (1.00)** | — | 1.27 | 0.65 |
| `z[2.6,3.4)_M[-26,-25)` | 1,529 | +0.64 | +136.3 | **$-10.9$** | **0.00** | $-0.25$ | 0.55 | 0.035 | **1 (1.00)** | — | 1.40 | 0.66 |
| **Total / Global (15 bins)** | **36,263** | — | **all $\ge +60.5$** | **10/15 $< 0$** | **$\sum = 10.43$** | — | — | — | **9/15 unimodal** | — | **$\sum = 13.28$** | **all $\le 2.05$** |

**Key findings from Pillar 2 (144 MHz-based $R$):**
- Across all 15 bins (median $5\sigma$ sensitivity $\log_{10} R_{144,5\sigma} = -0.12$ to $+0.76$), **no bin exhibits statistically supported bimodality in 144 MHz-based $R$** ($\max 2\Delta\ln\mathcal{L}_{M_2} = 3.81$, $\max \mathrm{NP}\ 2\Delta\mathrm{Obj} = 2.05$; global sums $10.43$ and $13.28$ across 15 independent bins).
- **Primary RQ/SF peak scaling:** Weighted regression across all 15 bins yields
  $$\mu_1(z, M_i) = (-0.930 \pm 0.105) + (1.408 \pm 0.232)\log_{10}(1+z) + (0.149 \pm 0.022)(M_i[z=2] + 25), \qquad \mathrm{rms} = 0.055\,\mathrm{dex}.$$
  Since $M_i \propto -2.5\log_{10} L_{\rm opt}$, the slope $+0.149$ implies $\log_{10} R_{\rm SF} \propto -0.37\log_{10} L_{\rm opt}$, i.e., $L_{\rm SF} \propto L_{\rm opt}^{0.63}(1+z)^{1.41}$ — directly matching the sub-linear host-SF–AGN luminosity scaling and cosmic SFRD evolution reported by Gürkan et al. (2019) and Macfarlane et al. (2021).

---

## 4. Rest-Frame 5 GHz Joint 3-Band Fits, Multi-Frequency Artifacts & Injection-Recovery Validation (Pillar 3 & 3B)

Table 4.1 contrasts our exact **Joint 3-Band rest-frame 5 GHz** deconvolved densities (`universal_steep_flat` prior $p(\alpha)$, Gauss–Legendre $N_\alpha = 45$) against single-survey left-censored FIRST 1.4 GHz and VLASS 3.0 GHz fits across all **8 core $(z, M_i)$ bins** ($N = 24{,}217$, $0.2 \le z < 2.6$; saved in [`pillar3_multifreq_8bins.csv`](file://outputs/pillar3_multifreq_8bins.csv)) and visualizes the 144 MHz ($\alpha = -0.7$) vs. Joint-5GHz Unimodal Envelope and Free Spline densities in **Figure 1**. Our rest-frame 5 GHz density claims apply **strictly to these 8 joint-fit bins**.

| $(z, M_i[z=2])$ Bin | $N$ | $N_{\rm FI}$ / $N_{\rm VL}$ | Tail $\log R \ge 2$ (`144/FI/VL/y5_emp`) | `J3` $M_2\ 2\Delta\ln\mathcal{L}$ ($D$) | `J3` $\mathrm{NP}\ 2\Delta\mathrm{Obj}$ ($D$) | `FIRST`-only $\sigma_1$ ($D$) | `VLASS`-only $\sigma_1$ ($D$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | 36 / 27 | 17 / 18 / 18 / 20 | 0.57 (0.86) | 0.41 (0.77) | 0.65 (0.59) | 1.23 (1.00) |
| `z[0.8,1.4)_M[-26,-25)` | 807 | 32 / 27 | 17 / 25 / 24 / 26 | 7.94 (0.22) | 7.40 (0.25)* | 0.72 (0.18) | 0.18 (0.0001) |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | 75 / 71 | 46 / 50 / 47 / 57 | 0.04 (0.99) | 0.05 (1.00) | 0.84 (0.79) | 0.24 (0.13) |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | 77 / 66 | 60 / 65 / 61 / 75 | 6.64 (0.52) | 2.32 (0.59) | 0.24 (0.028) | 0.25 (0.017) |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | 67 / 60 | 28 / 42 / 40 / 42 | 0.00 (1.00) | 0.14 (0.91) | 0.85 (0.90) | 0.25 (0.18) |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | 74 / 68 | 42 / 53 / 55 / 62 | 0.00 (1.00) | 0.59 (0.98) | 0.13 (0.76) | 0.29 (0.15) |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | 78 / 69 | 33 / 52 / 53 / 53 | 0.05 (0.99) | 1.48 (0.68) | 0.93 (0.81) | 0.24 (0.033) |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | 75 / 67 | 45 / 56 / 58 / 60 | 1.16 (0.87) | 0.29 (0.85) | 0.08 (0.47) | 0.27 (0.040) |
| **Sum / Core 8 Bins** | **24,217** | **514 / 455** | **288 / 361 / 356 / 395 (+37.2%)** | **6/8 $\le 1.16$** | **7/8 $\le 2.32$** | **collapsed $\sigma_1$** | **collapsed $\sigma_1$** |

*\*Note: `z[0.8,1.4)_M[-26,-25)` ($N=807$, 57 sources at $y_{5,\mathrm{emp}} \ge 0.50$) is the sole bin with `J3 NP 2dObj > 2.32`. In 64 unimodal Joint-3B mock null trials (Section 4.3), `0/64` reach `7.40` (null $q_{95} = 4.43$, $\max = 6.38$), making it a genuine single-bin spline outlier. In the model-free PAV tail test (Section 5.1), however, this bin does not reject monotonicity in either HETDEX ($p = 0.111$) or the much smaller disjoint LoTSS DR2 patch ($N = 218$, 19 tail sources, $p = 0.750$), and adjacent higher-$N$ bins show no dip (`J3 NP 2dObj = 0.05, 0.14`).*

![Deconvolved log R densities across 8 core bins](outputs/fig1_deconvolved_densities.png)
*Figure 1: Deconvolved $\log_{10} R$ densities across the 8 core $(z, M_i)$ bins comparing LoTSS 144 MHz ($\alpha = -0.7$; black solid = Unimodal Envelope, blue dashed = Free Spline) and Joint 3-Band rest-frame 5 GHz (red solid = Unimodal Envelope, orange dotted = Free Spline). Vertical dashed line marks $R = 10$ ($\log_{10} R = 1.0$). Across 7/8 bins ($96.7\%$ of quasars), the Joint 5 GHz Free Spline tracks the Unimodal Envelope tightly ($2\Delta\mathrm{Obj} \le 2.32$).*

### 4.1 Shallow High-Frequency Censoring Collapse & Spectral-Index Flattening

- **FIRST-only and VLASS-only censoring collapse:** Because FIRST ($1\,$mJy) and VLASS ($\sim 0.9\,$mJy) detect only $1.3\text{--}4.3\%$ of quasars in these bins, the entire RQ core lies below the left-censoring wall. Consequently, `M2` collapses the unconstrained core width to $\sigma_1 = 0.08\text{--}0.29\,$dex (Table 4.1, right columns) and fabricates extreme valleys ($D = 0.0001\text{--}0.18$) even in bins (`z[1.4,2.0) M[-26,-25)`, `z[2.0,2.6) M[-27,-26)`) that are strictly unimodal ($2\Delta\ln\mathcal{L} = 0.00\text{--}0.05$) once LoTSS forced photometry anchors the RQ core.
- **Empirical spectral-index flattening & $+37.2\%$ high-frequency tail boost:** Across the 8 core bins, quasars with $\log_{10} R \ge 2.0$ (where $100\%$ of composite $y_{5,\mathrm{emp}}$ sources are detected in FIRST and/or VLASS) increase by **$+37.2\%$** from LoTSS 144 MHz (`288`) to empirical composite 5 GHz (`395`; FIRST `361`, VLASS `356`). Stratifying $5\sigma$ LoTSS detections by $\log_{10} R_{144}$ directly traces the transition from flat-core-dominated intermediate-$R$ quasars to steep-lobe-dominated extreme-$R$ quasars:

| $\log_{10} R_{144}$ Bin | $N_{\rm LoTSS,5\sigma}$ | $N_{\rm FIRST}$ (Frac) | Median $\alpha_{144}^{1400}$ | IQR/1.349 ($\alpha$) | Median $\Delta\log_{10} R_{1400 - 144}$ |
|---|---:|---:|---:|---:|---:|
| `[0.5, 1.0)` | 1,486 | 92 (6.2%) | $+0.016$ | 0.429 | $+0.708$ |
| `[1.0, 1.5)` | 463 | 137 (29.6%) | $-0.058$ | 0.384 | $+0.634$ |
| `[1.5, 2.0)` | 200 | 133 (66.5%) | $-0.326$ | 0.326 | $+0.370$ |
| `[2.0, 2.5)` | 171 | 142 (83.0%) | $-0.515$ | 0.399 | $+0.183$ |
| `[2.5, 3.0)` | 135 | 124 (91.9%) | $-0.683$ | 0.211 | $+0.017$ |
| `[3.0, 4.0)` | 120 | 117 (97.5%) | $-0.738$ | 0.154 | $-0.038$ |

### 4.2 Naive Uniform K-Correction Over-Deconvolution Artifact at 144 MHz

Table 4.2 quantifies the danger of blindly deconvolving a broad AGN spectral-index dispersion $\sigma_\alpha$ uniformly across 144 MHz measurements, where the frequency lever arm $\Delta_K = |\log_{10}[5/(0.144(1+z))]| \approx 1.20\text{--}1.31\,$dex magnifies $\sigma_K = \sigma_\alpha \Delta_K$:

| Bin | Uniform $\sigma_\alpha$ | $\sigma_K$ (dex) | Inferred $\sigma_{1,\rm int}$ (dex) | $2\Delta\ln\mathcal{L}_{M_2}$ | $x_{\min,M_2}$ | $M_2$ Dip Ratio $D$ |
|---|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 0.00 | 0.000 | 0.486 | 3.81 | +1.45 | 0.440 |
| `z[0.2,0.8)_M[-24,-23)` | 0.15 | 0.197 | 0.445 | 4.65 | +1.35 | 0.304 |
| `z[0.2,0.8)_M[-24,-23)` | 0.25 | 0.328 | 0.359 | 6.04 | +1.13 | 0.103 |
| `z[0.2,0.8)_M[-24,-23)` | **0.35** | **0.460** | **0.159** | **8.47** | **+0.55** | **0.0004** |
| `z[0.8,1.4)_M[-25,-24)` | 0.00 | 0.000 | 0.511 | 0.00 | — | 1.000 |
| `z[0.8,1.4)_M[-25,-24)` | 0.15 | 0.181 | 0.478 | 0.08 | +1.47 | 0.978 |
| `z[0.8,1.4)_M[-25,-24)` | 0.25 | 0.301 | 0.413 | 0.65 | +1.20 | 0.863 |
| `z[0.8,1.4)_M[-25,-24)` | 0.35 | 0.421 | 0.289 | 0.71 | +0.77 | 0.550 |

Because the host-SF synchrotron core has a narrow intrinsic spectral-index spread ($\sigma_{\alpha,\rm SF} \approx 0.15$), deconvolving broad AGN $\sigma_\alpha = 0.35$ ($\sigma_K = 0.46\,$dex $\approx \sigma_{1,\rm obs}$) collapses $\sigma_{1,\rm int}$ to $0.16\,$dex and manufactures a spurious deep valley ($D = 0.0004$). By incorporating individual FIRST + VLASS detections and upper limits simultaneously, our Joint 3-Band 5 GHz kernel avoids this artifact ($2\Delta\ln\mathcal{L} = 0.57, D = 0.86$ in `z[0.2,0.8) M[-24,-23)`).

### 4.3 Injection-Recovery Test: Fixed-$\alpha$ 144 MHz vs. Joint 3-Band 5 GHz & Null Calibration (Pillar 3B)

To test sensitivity directly to an intrinsic **rest-frame 5 GHz** bimodal distribution (with full LoTSS Student-$t_5$ + 10% calibration noise, FIRST/VLASS flux noise, left-censoring, $\epsilon_{\rm miss} = 0.005$, and spectral-index scatter $\alpha_i \sim p(\alpha)$), we run an end-to-end mock injection-recovery and unimodal-null calibration suite (`run_pillar3_injrec`, saved in [`pillar3_joint_injrec.csv`](file://outputs/pillar3_joint_injrec.csv), $G = 165, N_\alpha = 45$). Table 4.3 summarizes all tests:

| Bin ($N$) | Method & $\alpha$ Generator | Injected $D$ ($x_{\min}$) | Trials | Obs $2\Delta\mathrm{Obj}$ | Null $q_{95}$ | Median $2\Delta\mathrm{Obj}$ `[q16, q84]` | Frac $> \mathrm{obs}$ | Frac $> \mathrm{ref}^a$ | Frac $> q_{95}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` (1,157) | `Joint_3Band` unimodal null (`steep_flat`) | 1.00 (—) | 32 | 0.41 | 3.63 | 0.44 `[0.14, 1.96]` | 50.0% | 12.5% | 6.3% |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | `LoTSS_144` ($\alpha=-0.7$, **exact** $\alpha_i=-0.7$) | **0.34 (+1.20)** | 32 | 1.54 | — | **6.86** `[3.51, 9.56]` | 96.9% (31/32) | **93.8% (30/32)** | — |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | `LoTSS_144` ($\alpha=-0.7$, **with $p(\alpha)$ scatter**) | **0.34 (+1.20)** | 32 | 1.54 | — | **1.24** `[0.37, 2.39]` | 40.6% (13/32) | **25.0% (8/32)** | — |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.20)** | 32 | 0.41 | 3.63 | **5.23** `[1.94, 7.79]` | **96.9% (31/32)** | **81.2% (26/32)** | **65.6% (21/32)** |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.50 (+1.20)** | 32 | 0.41 | 3.63 | 2.82 `[1.11, 3.82]` | 93.8% (30/32) | 59.4% (19/32) | 21.9% (7/32) |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | `Joint_3Band` mismatch (`universal_gauss`) | **0.34 (+1.20)** | 24 | 0.41 | — | **3.08** `[1.17, 4.94]` | **95.8% (23/24)** | **62.5% (15/24)** | — |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | `Joint_3Band` mismatch (`sf_steep_rl_mix`) | **0.34 (+1.20)** | 24 | 0.41 | — | **3.59** `[1.42, 7.27]` | **100% (24/24)** | **70.8% (17/24)** | — |
| `z[0.8,1.4)_M[-25,-24)` (3,410) | `Joint_3Band` unimodal null (`steep_flat`) | 1.00 (—) | 20 | 0.05 | 1.49 | 0.58 `[0.24, 1.28]` | 90.0% | 5.0% | 5.0% |
| `z[0.8,1.4)_M[-25,-24)` (3,410) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.05)** | 20 | 0.05 | 1.49 | **10.38** `[3.65, 15.95]` | **100% (20/20)** | **95.0% (19/20)** | **100% (20/20)** |
| `z[0.8,1.4)_M[-25,-24)` (3,410) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.50 (+1.10)** | 20 | 0.05 | 1.49 | **5.14** `[1.36, 7.53]` | **100% (20/20)** | **80.0% (16/20)** | **80.0% (16/20)** |
| `z[0.8,1.4)_M[-24,-23)` (4,672) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.10)** | 16 | 2.32 | — | **8.19** `[5.81, 15.20]` | **93.8% (15/16)** | **93.8% (15/16)** | — |
| `z[1.4,2.0)_M[-26,-25)` (3,346) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.00)** | 16 | 0.14 | — | **8.60** `[5.84, 10.53]` | **100% (16/16)** | **100% (16/16)** | — |
| `z[1.4,2.0)_M[-25,-24)` (5,427) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.10)** | 16 | 0.59 | — | **13.19** `[6.29, 18.07]` | **100% (16/16)** | **100% (16/16)** | — |
| `z[2.0,2.6)_M[-27,-26)` (1,835) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.15)** | 16 | 1.48 | — | **3.53** `[2.43, 9.83]` | **93.8% (15/16)** | **87.5% (14/16)** | — |
| `z[2.0,2.6)_M[-26,-25)` (3,563) | **`Joint_3Band_5GHz`** (with $p(\alpha)$ scatter) | **0.34 (+1.25)** | 16 | 0.29 | — | **9.46** `[4.20, 15.41]` | **100% (16/16)** | **100% (16/16)** | — |
| `z[0.8,1.4)_M[-26,-25)` (807) | `Joint_3Band` unimodal null (`steep_flat`) | 1.00 (—) | 64 | **7.40** | 4.43 | 1.08 `[0.18, 3.10]` | **0.0% (0/64)** | 28.1% | 6.3% |

*$^{a}$Reference threshold is the largest observed statistic across all 15 bins (`2.054`) for `LoTSS_144`, and the largest observed statistic across the 7 non-outlier core bins (`2.317`) for `Joint_3Band_5GHz`.*

**Key conclusions from Pillar 3B (full 8/8 core-bin coverage):**
1. **Why Pillar 2 is restricted to 144 MHz-based $R$:** In `z[0.2,0.8)_M[-24,-23)`, a $D = 0.34$ rest-frame 5 GHz dip at $x_{\min} = 1.20$ drives the LoTSS-144 fixed-$\alpha$ statistic above `2.05` in **`30/32` (`93.8%`)** trials when $\alpha_i \equiv -0.70$, but only **`8/32` (`25.0%`)** once $p(\alpha)$ scatter is turned on (median dropping from `6.86` to `1.24`).
2. **Joint 3-Band 5 GHz recovery power & prior-misspecification robustness:** Across **all 7 non-outlier core bins** ($N = 23{,}410$), Joint 3-Band recovers a $D = 0.34$ rest-frame 5 GHz dip ($x_{\min} = 1.00\text{--}1.25$) above each bin's observed value in **`93.8%`–`100%`** of trials and above `2.32` in **`81.2%`–`100%`** (`26/32`, `19/20`, `15/16`, `16/16`, `16/16`, `14/16`, `16/16`). Even when the true spectral indices are misspecified relative to the kernel's `steep_flat` prior (`universal_gauss` or physically separated `sf_steep_rl_mix`), recovery remains **`23/24`–`24/24` (`95.8%`–`100%`)** above observed `0.41` and **`15/24`–`17/24` (`62.5%`–`70.8%`)** above `2.32`.
3. **Honest status & systematics audit of the `7.40` bin:** In `z[0.8,1.4)_M[-26,-25)` ($N=807$), `0/64` unimodal Joint-3B null mocks under the step HF model reach `7.40` ($\max = 6.38, q_{95} = 4.43$). Across the 5 Joint 3-Band systematics variants (`summary.json["pillar3_joint_injrec"]["outlier_bin_systematics"]`), `NP 2dObj` is `7.40` (fiducial), `7.96` (`universal_gauss`), `7.10` (raw VLASS), `5.12` (fixed $\alpha = -0.70$), and **`4.56`** (zero miss floor $\epsilon_{\rm miss} = 0.0$, barely above null $q_{95} = 4.43$). Crucially, as shown in Sections 1.1 and 4.4, this bin drops to **`4.37`** ($p_{\rm null} = 0.042$) under the calibrated HF selection model on `mask_cut`, to **`4.70`** (step) when the 5 radio-selected blazars + 3 `TDSS_FES` follow-ups are removed via `opt_wise_qso`, and to **`2.56`** when both fixes are applied simultaneously.

### 4.4 High-Frequency Selection Model Audit & Survival Under Calibrated Selection (Pillars 3C & 3D)

Generating $25$ forward mocks per bin from the free-spline densities under the original sharp-step HF model (`hf_model="step"`, Table 4.4a; [`pillar3c_hf_selection_model.csv`](file://outputs/pillar3c_hf_selection_model.csv)) reveals a major mismatch in high-frequency detection categories: in the first four core bins, observed `(FIRST-only, VLASS-only, Dual)` counts are **`(53, 24, 167)`** vs. **`(23.1, 4.8, 228.4)`** in `step` mocks; across all 8 core bins, observed counts are **`(118, 59, 396)`** vs. **`(58.8, 13.9, 515.7)`**. The disjoint LoTSS DR2 sky patch shows the exact same ~20%/10%/70% split (`48, 29, 169` vs. HETDEX pooled `142, 66, 487`), confirming a universal survey-selection and variability effect rather than a sky-patch anomaly. Direct data diagnostics identify three causes omitted by the step model:
1. **Gradual peak-to-total completeness roll-off:** Both FIRST ($5''$ beam) and VLASS Epoch 1 QL ($2.5''$ beam; Gordon et al. 2021) detect on peak flux, so total-flux completeness turns on smoothly above $S_{\rm lim}$ ($c_{14}=c_{30}=1.40$, $\sigma_{\rm comp} = 0.16/0.14\,$dex).
2. **Asymptotic high-flux miss rate ($\epsilon_{14} = 0.05$, $\epsilon_{30} = 0.10$):** Among bright FIRST-only quasars ($F_{14} \ge 10\,$mJy, $N = 32$), **`27/32` (`84.4%`)** are multi-component extended sources (`15/32` have no radio core), whose diffuse lobes are resolved out by VLASS's $2.5''$ beam or cut by `QualFlag == 0`.
3. **Multi-epoch radio variability (~23 yr baseline) + concave-upward spectral curvature:** Across all $N = 642$ Dual detections in HETDEX, the residual $\log_{10} F_{30} - [\log_{10} F_{14} + \alpha_{144}^{1400}\log_{10}(3.0/1.4)]$ has median **`+0.028` dex** (matching Pillar 6's $+0.104$ curvature $\to +0.034\,$dex) and **`std = 0.211` dex** (`IQR/1.349 = 0.154` dex), more than double the $0.06/0.08\,$dex calibration scatter assumed in `step`.

**Table 4.4a — Observed vs. Free-Spline Mock `(FIRST-only, VLASS-only, Dual)` Detections & Joint 5 GHz Mode Tests (`step` vs. `calibrated`, $G = 329$; [`pillar3c_hf_selection_model.csv`](file://outputs/pillar3c_hf_selection_model.csv)):**

| Core Bin (`mask_cut`) | Obs `(FI, VL, Dual)` | `step` Mock `(FI, VL, Dual)` | **`calibrated` Mock `(FI, VL, Dual)`** | `step` NP $2\Delta\mathrm{Obj}$ | **`calibrated` NP $2\Delta\mathrm{Obj}$** | `opt_wise_qso` `cal` NP |
|---|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | `(10, 1, 26)` | `(5.2, 0.6, 29.5)` | `(7.4, 3.5, 21.6)` | 0.41 | **0.25** | 0.71 |
| `z[0.8,1.4)_M[-26,-25)` | `(7, 2, 25)` | `(2.4, 0.6, 33.6)` | `(5.8, 3.2, 26.6)` | 7.40 | **4.37** | **2.56** |
| `z[0.8,1.4)_M[-25,-24)` | `(19, 15, 56)` | `(10.4, 2.1, 85.5)` | `(18.8, 11.6, 63.1)` | 0.05 | **0.21** | 0.19 |
| `z[0.8,1.4)_M[-24,-23)` | `(17, 6, 60)` | `(5.2, 1.6, 79.8)` | `(16.2, 7.8, 62.8)` | 2.32 | **1.47** | 1.31 |
| `z[1.4,2.0)_M[-26,-25)` | `(16, 9, 51)` | `(8.8, 2.5, 66.6)` | `(17.2, 8.6, 44.1)` | 0.14 | **0.17** | 0.24 |
| `z[1.4,2.0)_M[-25,-24)` | `(17, 11, 57)` | `(8.8, 2.3, 74.8)` | `(18.0, 9.8, 50.8)` | 0.59 | **0.58** | 0.59 |
| `z[2.0,2.6)_M[-27,-26)` | `(15, 6, 63)` | `(8.8, 2.1, 71.1)` | `(15.2, 9.7, 58.6)` | 1.48 | **0.72** | 0.56 |
| `z[2.0,2.6)_M[-26,-25)` | `(17, 9, 58)` | `(9.3, 2.1, 74.8)` | `(17.5, 8.2, 52.3)` | 0.29 | **0.08** | 0.05 |
| **First 4 Core Bins** | **`(53, 24, 167)`** | `(23.1, 4.8, 228.4)` | **`(48.3, 26.2, 174.1)`** | 3/4 $\le 2.32$ | **3/4 $\le 1.47$** | **4/4 $\le 2.56$** |
| **All 8 Core Bins (`sum lnL`)** | **`(118, 59, 396)`** | `(58.8, 13.9, 515.7)` (`-3885.4`) | **`(116.2, 62.5, 379.9)` (`-3395.0`, `+490.4`)** | 7/8 $\le 2.32$ | **7/8 $\le 1.47$** | **8/8 $\le 2.56$** |

*(On `opt_wise_qso`, `calibrated` likewise improves 8-bin `sum lnL` by `+455.3` (`-2991.7 -> -2536.4`) and reproduces observed `(41, 24, 134)` as `(40.5, 21.2, 138.6)` in the first 4 bins and `(96, 57, 331)` as `(98.8, 53.2, 316.3)` across all 8 bins.)*

![High-frequency selection audit and targeting sensitivity](outputs/fig4_targeting_and_hf_calibration.png)
*Figure 4: (Left) Observed vs. free-spline mock `(FIRST-only, VLASS-only, Dual)` detections in the first 4 and all 8 core bins, showing how the calibrated smooth-completeness + variability/curvature HF model resolves the sharp-step discrepancy. (Right) Joint 3-Band non-parametric $2\Delta\mathrm{Obj}$ across all 8 core bins under `mask_cut`, `opt_wise_qso`, and `opt_qso_main` for both HF models.*

**Independent flux-distribution & parameterization stress tests (`summary.json["pillar3c_hf_selection_audit"]`):**
- **Full flux-distribution KS validation (all 8 core bins):** Beyond total detection counts, `step` mocks fail 2-sample KS tests against observed flux distributions in all four categories ($p = 0.000$): FIRST-only $F_{14}$ quartiles `[1.76, 3.12, 7.14]` vs. `[1.12, 1.30, 1.58]` mJy (`KS D = 0.603`), VLASS-only $F_{30}$ `[1.47, 1.89, 2.97]` vs. `[0.94, 1.11, 1.41]` (`D = 0.554`), Dual $F_{14}$ `[4.76, 14.99, 51.80]` vs. `[3.72, 10.59, 35.02]` (`D = 0.108`), and Dual $F_{30}$ `[4.48, 11.80, 35.62]` vs. `[2.50, 6.85, 23.38]` (`D = 0.157`). By contrast, `calibrated` mocks pass 2-sample KS tests across **all four** flux distributions: FIRST-only `[1.65, 2.72, 8.60]` (`D = 0.074, p = 0.547`), VLASS-only `[1.31, 2.00, 4.52]` (`D = 0.115, p = 0.424`), Dual $F_{14}$ `[4.98, 13.69, 44.12]` (`D = 0.045, p = 0.423`), and Dual $F_{30}$ `[3.74, 10.37, 32.25]` (`D = 0.058, p = 0.156`).
- **Alternative HF parameterizations:** Both an out-of-sample MLE fitted strictly on Bins 5–8 (`c14=1.27, c30=1.38, eps=4.6%/12.3%, shf=0.11/0.15, dlog30=0`, 8-bin $\ln\mathcal{L} = -3374.5$) and a heavier-miss/broader-variability variant (`eps=6%/14%, shf=0.22/0.24`, $\ln\mathcal{L} = -3419.8$) preserve 7/8 unimodal core bins (`NP 2dObj <= 2.35` and `<= 1.56`; Bin 2 `5.46` and `3.64`).
- **Calibrated stress tests on `opt_wise_qso`:** On the positively targeted sample, Bin 2 (`obs_cal = 2.56`) sits at the 95% null boundary (`med = 0.47, q95 = 2.47, max = 2.74, p = 2/48 = 0.042`), calibrated $D = 0.34$ injection-recovery remains strong in `z[0.8,1.4)_M[-25,-24)` (`med = 6.84`, `16/16 > obs`, `15/16 > 1.31`) and moderate in `z[0.2,0.8)_M[-24,-23)` (`med = 2.38`, `20/24 > obs`, `15/24 > 1.31`), and calibrated pooled PAV exclusion on `opt_wise_qso` (`steep_flat`, 200 mocks/pt; unrestricted `opt_wise_qso` $N = 28{,}423$ without the extra `~radio_only` mask, `G^2_obs = 3.03`, `G^2_95 = 7.35`) excludes $D \le 0.40$ at `96.5%`–`100%` 95%-det. power (`P > obs = 1.000`) and $D = 0.55$ at `78.0%`–`92.5%` power (`P = 0.960`–`0.995`).

**Table 4.4b — Joint 3-Band Injection-Recovery & Unimodal Null Calibration Under the Calibrated HF Selection Model ([`pillar3d_hf_calibrated_injrec.csv`](file://outputs/pillar3d_hf_calibrated_injrec.csv), $G = 165, N_\alpha = 45$):**

| Bin ($N$) | Test & $\alpha$ Generator | Injected $D$ ($x_{\min}$) | Trials | Obs `cal` $2\Delta\mathrm{Obj}$ | Null $q_{95}$ | Median `cal` $2\Delta\mathrm{Obj}$ | Frac $> \mathrm{obs}$ | Frac $> 1.47^a$ | Frac $> 2.32$ | Frac $> q_{95}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` (1,157) | Unimodal null (`steep_flat`) | 1.00 (—) | 32 | 0.25 | 3.15 | 0.53 | 78.1% | 21.9% | 12.5% | 6.3% |
| `z[0.8,1.4)_M[-26,-25)` (807) | Unimodal null (`steep_flat`) | 1.00 (—) | 48 | **4.37** | 2.42 | 0.66 | **4.2% (2/48)** | 22.9% | 8.3% | 6.3% |
| `z[0.8,1.4)_M[-25,-24)` (3,410) | Unimodal null (`steep_flat`) | 1.00 (—) | 24 | 0.21 | 1.66 | 0.39 | 66.7% | 12.5% | 0.0% | 8.3% |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+1.20)** | 24 | 0.25 | 3.15 | **2.57** | **95.8% (23/24)** | **66.7% (16/24)** | 54.2% (13/24) | 41.7% (10/24) |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | `Joint_3Band_cal` (`steep_flat`) | 0.50 (+1.20) | 24 | 0.25 | 3.15 | 1.88 | 95.8% (23/24) | 62.5% (15/24) | 33.3% (8/24) | 20.8% (5/24) |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | Mismatch (`universal_gauss`) | 0.34 (+1.20) | 16 | 0.25 | 3.15 | 2.04 | 93.8% (15/16) | 56.3% (9/16) | 37.5% (6/16) | 25.0% (4/16) |
| `z[0.2,0.8)_M[-24,-23)` (1,157) | Mismatch (`sf_steep_rl_mix`) | 0.34 (+1.20) | 16 | 0.25 | 3.15 | 2.74 | 93.8% (15/16) | 75.0% (12/16) | 68.8% (11/16) | 43.8% (7/16) |
| `z[0.8,1.4)_M[-25,-24)` (3,410) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+1.05)** | 16 | 0.21 | 1.66 | **7.45** | **100% (16/16)** | **93.8% (15/16)** | **87.5% (14/16)** | **93.8% (15/16)** |
| `z[0.8,1.4)_M[-25,-24)` (3,410) | `Joint_3Band_cal` (`steep_flat`) | 0.50 (+1.05) | 16 | 0.21 | 1.66 | 2.98 | 93.8% (15/16) | 75.0% (12/16) | 56.3% (9/16) | 75.0% (12/16) |
| `z[0.8,1.4)_M[-24,-23)` (4,672) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+1.10)** | 16 | 1.47 | — | **7.87** | **100% (16/16)** | **100% (16/16)** | **100% (16/16)** | — |
| `z[1.4,2.0)_M[-26,-25)` (3,346) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+0.95)** | 16 | 0.17 | — | **6.97** | **100% (16/16)** | **100% (16/16)** | **93.8% (15/16)** | — |
| `z[1.4,2.0)_M[-25,-24)` (5,427) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+1.05)** | 16 | 0.58 | — | **9.85** | **100% (16/16)** | **100% (16/16)** | **100% (16/16)** | — |
| `z[2.0,2.6)_M[-27,-26)` (1,835) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+1.10)** | 16 | 0.72 | — | **7.82** | **100% (16/16)** | **93.8% (15/16)** | **93.8% (15/16)** | — |
| `z[2.0,2.6)_M[-26,-25)` (3,563) | **`Joint_3Band_cal`** (`steep_flat`) | **0.34 (+1.10)** | 16 | 0.08 | — | **8.46** | **100% (16/16)** | **93.8% (15/16)** | **93.8% (15/16)** | — |

*$^{a}$Reference threshold `1.47` (`1.465`) is the largest observed calibrated `J3 NP 2dObj` across the 7 non-outlier core bins.*

**Survival verdict under the calibrated HF model:** Accounting for realistic FIRST/VLASS completeness roll-offs, high-flux miss rates, and multi-epoch variability/curvature resolves the `(53, 24, 167)` detection-category discrepancy (`+490.4` log-likelihood across 8 bins) while preserving the main 5 GHz non-bimodality result: all 7 non-outlier bins stay unimodal (`J3_cal NP 2dObj <= 1.47`; `<= 1.31` on `opt_wise_qso`), and $D = 0.34$ injection-recovery remains very strong across all 6 higher-$N$ bins at $0.8 \le z < 2.6$ (`100%` $> \mathrm{obs}$, `93.8%`–`100%` $> 1.47$, `87.5%`–`100%` $> 2.32$). In the smallest non-outlier bin `z[0.2,0.8)_M[-24,-23)` ($N=1{,}157$), the broader HF scatter moderately softens $D = 0.34$ recovery (`med = 2.57`, `95.8% > obs 0.25`, `66.7% > 1.47`, `41.7% > null q95 = 3.15`). All recovery power numbers remain explicitly conditional on this calibrated multi-band observing process.

---

## 5. Model-Free Empirical Tail Tests, Detection-Fraction Audit & Noisy Forward Injection-Recovery (Pillar 4)

### 5.1 Model-Free PAV Antitonic Poisson LRT, Hartigan Dip Test & High-Frequency Detection-Fraction Audit

For each quasar, `add_empirical_R` constructs an empirical **composite 5 GHz point estimate ($y_{5,\mathrm{emp}}$)** using FIRST+VLASS spectral interpolation when both are detected, FIRST+LoTSS or VLASS+LoTSS when one high-frequency band is detected, and LoTSS 144 MHz extrapolated with $\alpha = -0.7$ (or an upper-limit steep index when $F_{144} > 5\,$mJy without FIRST) when neither FIRST nor VLASS detects the source. Crucially, these are **composite point estimates, not direct 5 GHz measurements**: Table 5.1a audits the exact fraction of sources with FIRST or VLASS detections across $y_{5,\mathrm{emp}}$ intervals in the pooled $0.2 \le z < 2.6$, $-27 \le M_i < -23$ sample (`summary.json["pillar4_tests"]["hf_detection_audit"]`):

| Composite $y_{5,\mathrm{emp}}$ Interval | HETDEX $N$ | HETDEX FIRST/VLASS Det. | HETDEX LoTSS-Only | Disjoint VAL $N$ | VAL FIRST/VLASS Det. | VAL LoTSS-Only |
|---|---:|---:|---:|---:|---:|---:|
| `[0.50, 1.00)` | 2,461 | 12 (**0.5%**) | 2,449 (**99.5%**) | 485 | 4 (**0.8%**) | 481 (**99.2%**) |
| `[1.00, 1.50)` | 367 | 60 (16.3%) | 307 (83.7%) | 201 | 20 (10.0%) | 181 (90.0%) |
| `[1.50, 2.00)` | 194 | 139 (71.6%) | 55 (28.4%) | 94 | 66 (70.2%) | 28 (29.8%) |
| `[2.00, 4.00)` | 474 | 474 (**100.0%**) | 0 (0.0%) | 151 | 149 (**98.7%**) | 2 (1.3%) |

Thus **$99.5\%$** (HETDEX) and **$99.2\%$** (VAL) of composite point estimates in $[0.50, 1.00)$ and $83.7\%$–$90.0\%$ in $[1.00, 1.50)$ have no FIRST or VLASS detection, whereas $[1.50, 2.00)$ is $\sim 70\%$ high-frequency detected and $[2.00, 4.00)$ is $98.7\text{--}100\%$ FIRST/VLASS-detected. Table 5.1b compares the model-free PAV antitonic Poisson LRT and Hartigan dip test on $[0.50, 4.00)$ ($14$ bins of $0.25\,$dex) between HETDEX and the disjoint LoTSS DR2 sky patch ([`pillar4_pav_validation.csv`](file://outputs/pillar4_pav_validation.csv)).

| Slice | HETDEX $N_{\ge 0.5}$ / $N_{\rm tot}$ | HETDEX $y_{144}$ $G^2$ ($p$) | HETDEX $y_{5,\mathrm{emp}}$ $G^2$ ($p$) | HETDEX Dip $p$ | Disjoint VAL $N_{\ge 0.5}$ / $N_{\rm tot}$ | VAL $y_{144}$ $G^2$ ($p$) | VAL $y_{5,\mathrm{emp}}$ $G^2$ ($p$) | VAL Dip $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 100 / 1,157 | 2.93 (0.833) | 2.56 (0.877) | 0.992 | 40 / 409 | 0.51 (0.707) | 6.97 (0.249) | 0.987 |
| `z[0.8,1.4)_M[-26,-25)` | 57 / 807 | 4.58 (0.662) | 14.49 (**0.111**) | 0.020 | 19 / 218 | 6.59 (0.239) | 4.39 (0.750)* | 0.990 |
| `z[0.8,1.4)_M[-25,-24)` | 283 / 3,410 | 5.38 (0.292) | 0.79 (0.955) | 0.992 | 121 / 1,217 | 8.77 (0.107) | 8.26 (0.164) | 0.867 |
| `z[0.8,1.4)_M[-24,-23)` | 512 / 4,672 | 11.50 (0.055) | 6.79 (0.370) | 0.922 | 134 / 2,076 | 6.52 (0.380) | 4.56 (0.518) | 0.985 |
| `z[1.4,2.0)_M[-26,-25)` | 231 / 3,346 | 3.33 (0.620) | 1.75 (0.827) | 0.996 | 114 / 1,171 | 14.27 (0.005) | 2.12 (0.780) | 0.841 |
| `z[1.4,2.0)_M[-25,-24)` | 563 / 5,427 | 7.48 (0.185) | 0.87 (0.926) | 0.996 | 169 / 2,251 | 1.48 (0.821) | 3.17 (0.533) | 0.970 |
| `z[2.0,2.6)_M[-27,-26)` | 181 / 1,835 | 4.01 (0.520) | 13.66 (0.017) | 0.607 | 73 / 631 | 3.82 (0.718) | 3.09 (0.745) | 0.992 |
| `z[2.0,2.6)_M[-26,-25)` | 394 / 3,563 | 4.40 (0.445) | 1.49 (0.847) | 0.924 | 130 / 1,440 | 7.56 (0.225) | 6.30 (0.384) | 0.825 |
| **POOLED $z\in[0.2,1.4)$** | 988 / 10,313 | 11.16 (0.023) | **3.51 (0.548)** | 0.983 | 324 / 4,024 | 2.25 (0.704) | **6.62 (0.168)** | 0.992 |
| **POOLED $z\in[1.4,2.6)$** | 2,031 / 17,754 | 4.72 (0.108) | **1.92 (0.499)** | 0.993 | 560 / 6,956 | 5.14 (0.181) | **0.40 (0.885)** | 0.990 |
| **POOLED ALL $z\in[0.2,2.6)$** | **3,496 / 30,529** | **2.29 (0.271)** | **0.43 (0.778)** | **0.999** | **931 / 12,096** | **3.09 (0.367)** | **0.46 (0.752)** | **0.990** |

*\*For `z[0.8,1.4)_M[-26,-25)`, the PAV test does not reject monotonicity in the HETDEX discovery sample itself ($p = 0.111$), and the disjoint LoTSS DR2 patch contains only $N = 218$ quasars ($N_{\ge 0.5} = 19$), so the validation PAV non-rejection ($p = 0.750$) is not claimed as an out-of-sample refutation of the `J3 NP 2dObj = 7.40` spline outlier.*

![Model-free composite tail counts and noisy forward injection-recovery bound](outputs/fig2_tail_reproducibility_and_power.png)
*Figure 2: (Left) Model-free empirical composite tail counts (`y144` and `y5_emp`) per $10^4$ baseline mask-cut BOSS/eBOSS quasars in $0.25\,$dex bins across HETDEX and the disjoint LoTSS DR2 sky patch; $99.5\%$ of HETDEX counts at $0.5 \le y_{5,\mathrm{emp}} < 1.0$ lack FIRST/VLASS detections and rely on LoTSS 144 MHz extrapolated with $\alpha = -0.7$. (Right) End-to-end forward-simulated noisy + spectral-index-scattered PAV injection-recovery power and exclusion curves on the pooled HETDEX sample ($N = 30{,}529$, $G^2_{\rm obs} = 0.43$) for the tested two-Gaussian shapes ($\mu_2 = 2.00$ and $\mu_2 = 2.45$) under both fiducial `universal_steep_flat` scatter (solid/dashed) and broad Gaussian $\sigma_\alpha = 0.35$ scatter (dotted) using the baseline step HF model (calibrated HF-model bounds are given in Table 5.2b-cal).*

### 5.2 Parametric Bootstrap LRT (144 MHz-Based $R$), Forward Noisy+Scatter Injection-Recovery Bound & Vectorized MCMC Posterior

**Table 5.2a — Parametric Bootstrap LRT (LoTSS 144 MHz-based $R$, fixed $\alpha = -0.70$, $B = 200$ under constrained unimodal `M2-uni` null):**

| Bin | $t_{\rm obs} = 2\Delta\ln\mathcal{L}$ | $B$ | $p_{\rm boot}$ | Boot $q_{50}$ | Boot $q_{95}$ | Frac Zero |
|---|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 3.80 | 200 | **0.065** | 0.01 | 4.17 | 0.470 |
| `z[0.8,1.4)_M[-26,-25)` | 2.92 | 200 | **0.080** | 0.02 | 3.33 | 0.470 |
| `z[0.8,1.4)_M[-25,-24)` | 0.00 | 200 | **1.000** | 0.02 | 4.42 | 0.475 |
| `z[0.8,1.4)_M[-24,-23)` | 1.74 | 200 | **0.125** | 0.01 | 3.04 | 0.485 |
| `z[1.4,2.0)_M[-25,-24)` | 0.00 | 200 | **1.000** | 0.00 | 0.00 | 0.980 |

**Table 5.2b — Forward-Simulated Noisy + Spectral-Index-Scattered Injection-Recovery on Pooled Composite $y_{5,\mathrm{emp}}$ (Tested Two-Gaussian Shapes Only; $N_{\rm tot} = 30{,}529$, $G^2_{\rm obs} = 0.43$, Poisson null $G^2_{95} = 6.12$):**

Every realization draws true rest-frame 5 GHz $y_{5,i}$ and per-source $\alpha_i \sim p(\alpha)$ for all $30{,}529$ quasars, forward-simulates noisy LoTSS ($t_5, \kappa=1.05, f_{\rm cal}=0.10$), FIRST (6% cal + RMS + censoring + $\epsilon_{\rm miss}=0.005$), and VLASS (8% cal + RMS + censoring + $\epsilon_{\rm miss}=0.005$), computes the exact composite estimator `y5_emp`, and evaluates PAV $G^2$. Forward-simulated strictly unimodal null checks yield median $G^2 = 0.18, q_{95} = 2.54$ (`steep_flat`, 500 mocks) and median $G^2 = 0.20, q_{95} = 2.97$ (`gauss`, 300 mocks), confirming that the `y5_emp` threshold transition introduces no spurious inflation above the analytical PAV threshold $G^2_{95} = 6.12$.

| Spectral Prior & Forward-Calibrated Baseline | Tested Two-Gaussian Shape | Injected $D$ | $x_{\min}$ | Exp. $N(y_{5,\mathrm{emp}} \ge 1.5)$ | Median $G^2_{\rm inj}$ | $P(G^2 > G^2_{\rm obs})$ | $95\%$ Det. Power |
|---|---|---:|---:|---:|---:|---:|---:|
| **Fiducial `steep_flat`** ($w=0.0291, \mu_1=-0.185, \sigma_1=0.451$; | $\mu_2 = 2.00$ ($x_{\min}\approx 1.30\text{--}1.42$) | 0.10 / 0.25 / 0.40 | +1.35 / +1.30 / +1.30 | 852 / 807 / 776 | 219.7 / 90.4 / 43.1 | **1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 1.000** |
| fwd $N_{\ge 0.5}=3488$, $N_{\ge 1.5}=674$; 500 mocks/pt) | $\mu_2 = 2.00$ | **0.55** | +1.32 | 741 | 19.09 | **1.000** | **0.984** |
| | $\mu_2 = 2.00$ | **0.70** | +1.35 | 706 | 7.64 | **0.994** | **0.610** |
| | $\mu_2 = 2.00$ | 0.85 | +1.42 | 659 | 2.66 | 0.936 | 0.174 |
| | $\mu_2 = 2.45$ ($x_{\min}\approx 1.42\text{--}1.57$) | 0.10 / 0.25 / 0.40 | +1.45 / +1.42 / +1.42 | 880 / 845 / 811 | 234.3 / 93.9 / 42.5 | **1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 1.000** |
| | $\mu_2 = 2.45$ | **0.55** | +1.45 | 761 | 19.35 | **1.000** | **0.984** |
| | $\mu_2 = 2.45$ | **0.70** | +1.50 | 688 | 8.90 | **1.000** | **0.750** |
| | $\mu_2 = 2.45$ | 0.85 | +1.57 | 578 | 4.92 | 0.992 | 0.348 |
| **Sensitivity `Gauss` $\sigma_\alpha=0.35$** ($w=0.0285, \mu_1=-0.206, \sigma_1=0.358$; | $\mu_2 = 2.00$ ($x_{\min}\approx 1.10\text{--}1.22$) | 0.10 / 0.25 | +1.12 / +1.10 | 784 / 731 | 81.1 / 28.3 | **1.000 / 1.000** | **1.000 / 0.993** |
| fwd $N_{\ge 0.5}=3507$, $N_{\ge 1.5}=670$; 300 mocks/pt) | $\mu_2 = 2.00$ | **0.40** | +1.10 | 693 | 10.68 | **0.997** | **0.817** |
| | $\mu_2 = 2.00$ | 0.55 / 0.70 / 0.85 | +1.12 / +1.15 / +1.22 | 657 / 615 / 542 | 4.18 / 1.99 / 1.63 | 0.967 / **0.843** / 0.850 | 0.310 / 0.107 / 0.080 |
| | $\mu_2 = 2.45$ ($x_{\min}\approx 1.15\text{--}1.25$) | 0.10 / 0.25 / **0.40** | +1.17 / +1.15 / +1.17 | 832 / 775 / 717 | 106.2 / 37.2 / 15.9 | **1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 0.950** |
| | $\mu_2 = 2.45$ | 0.55 / 0.70 / 0.85 | +1.20 / +1.22 / +1.30 | 649 / 561 / 507 | 7.87 / 5.28 / 4.56 | 1.000 / 0.987 / 0.987 | 0.650 / 0.413 / 0.357 |
| **Sensitivity `SF-steep / RL-mix`** ($w=0.0301, \mu_1=-0.318, \sigma_1=0.482$; | $\mu_2 = 2.00$ ($x_{\min}\approx 1.27\text{--}1.40$) | 0.10–0.40 / **0.55** / **0.70** | +1.27 / +1.27 / +1.32 | 762 / 727 / 693 | $\ge 38.5$ / 15.96 / 6.73 | **1.000 / 1.000 / 0.990** | **1.000 / 0.937 / 0.570** |
| fwd $N_{\ge 0.5}=3488$, $N_{\ge 1.5}=665$; 300 mocks/pt) | $\mu_2 = 2.45$ ($x_{\min}\approx 1.38\text{--}1.55$) | 0.10–0.40 / **0.55** / **0.70** | +1.38 / +1.40 / +1.45 | 800 / 748 / 676 | $\ge 42.1$ / 18.26 / 9.09 | **1.000 / 1.000 / 1.000** | **1.000 / 0.967 / 0.753** |

**Scoped interpretation of Table 5.2b (`step` HF model) and Table 5.2b-cal (`calibrated` HF model):** Including measurement noise and spectral-index scatter substantially softens the composite-tail PAV bound relative to idealized noise-free injections. To verify survival under the calibrated high-frequency observing process (Section 4.4), Table 5.2b-cal repeats the full $N = 30{,}529$ forward simulation using `hf_model="calibrated"` ([`pillar4c_hf_calibrated_pav_bound.csv`](file://outputs/pillar4c_hf_calibrated_pav_bound.csv)), whose forward-calibrated baselines simultaneously match observed tail counts ($N_{\ge 0.5} = 3{,}496, N_{\ge 1.5} = 668$) **and** observed pooled high-frequency detection categories (`(142, 66, 487)` vs. `(152, 73, 486)` for `steep_flat` and `(143, 67, 478)` for `sf_steep_rl_mix`) while maintaining forward unimodal null $q_{95} = 2.34\text{--}4.07 < G^2_{95} = 6.12$:

**Table 5.2b-cal — Pooled Forward-Simulated Composite-Tail PAV Bounds Under the Calibrated HF Selection Model ([`pillar4c_hf_calibrated_pav_bound.csv`](file://outputs/pillar4c_hf_calibrated_pav_bound.csv)):**

| Spectral Prior (Calibrated HF Baseline) | Tested Shape | Injected $D$ | $x_{\min}$ | Median $G^2_{\rm inj}$ | $P(G^2 > G^2_{\rm obs})$ | $95\%$ Det. Power |
|---|---|---:|---:|---:|---:|---:|
| **`steep_flat`** (300 mocks/pt; `HF=(152,73,486)`) | $\mu_2 = 2.00$ | 0.10 / 0.25 / **0.40** / **0.55** / 0.70 | +1.35 / +1.30 / +1.30 / +1.32 / +1.35 | 122.3 / 52.7 / 26.8 / 12.4 / 5.6 | **1.000 / 1.000 / 1.000 / 1.000** / 0.983 | **1.000 / 1.000 / 0.993 / 0.880** / 0.433 |
| | $\mu_2 = 2.45$ | 0.10 / 0.25 / **0.40** / **0.55** / 0.70 | +1.45 / +1.40 / +1.42 / +1.45 / +1.47 | 186.4 / 80.3 / 39.2 / 19.4 / 10.0 | **1.000 / 1.000 / 1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 1.000 / 0.980** / 0.767 |
| **`sf_steep_rl_mix`** (200 mocks/pt; `HF=(143,67,478)`) | $\mu_2 = 2.00$ | 0.25 / **0.40** / **0.55** / 0.70 | +1.25 / +1.25 / +1.27 / +1.30 | 49.7 / 25.0 / 12.4 / 6.0 | **1.000 / 1.000 / 1.000** / 0.985 | **1.000 / 1.000 / 0.850** / 0.470 |
| | $\mu_2 = 2.45$ | 0.25 / **0.40** / **0.55** / 0.70 | +1.35 / +1.38 / +1.40 / +1.45 | 78.9 / 39.5 / 18.5 / 10.3 | **1.000 / 1.000 / 1.000 / 1.000** | **1.000 / 1.000 / 0.985** / 0.765 |
| **`universal_gauss` $\sigma_\alpha=0.35$** (200 mocks/pt; `HF=(150,72,466)`) | $\mu_2 = 2.00$ | **0.25** / **0.40** / 0.55 / 0.70 | +1.05 / +1.05 / +1.07 / +1.10 | 23.0 / 9.8 / 5.1 / 3.1 | **1.000 / 1.000** / 0.975 / 0.940 | **0.990 / 0.760** / 0.405 / 0.190 |
| | $\mu_2 = 2.45$ | **0.25** / **0.40** / 0.55 / 0.70 | +1.12 / +1.12 / +1.15 / +1.17 | 38.7 / 18.9 / 9.8 / 6.6 | **1.000 / 1.000 / 1.000** / 0.995 | **1.000 / 0.985** / 0.750 / 0.555 |

Under the calibrated HF observing model, the pooled composite-tail exclusion survives with modest softening at intermediate dips: for `steep_flat` and `sf_steep_rl_mix`, the tested two-Gaussian shapes with valleys at $\log_{10} R \approx 1.25\text{--}1.45$ remain excluded at `99.3%`–`100%` 95%-detection power ($P(G^2 > G^2_{\rm obs}) = 1.000$) for **$D \le 0.40$** and at `85.0%`–`98.5%` 95%-detection power ($P = 1.000$) at **$D = 0.55$**, while under broad Gaussian $\sigma_\alpha = 0.35$ scatter (valleys at $1.05\text{--}1.17$), $\ge 99\%$ 95%-detection power holds for **$D \le 0.25$** (`76.0%`–`98.5%` at $D = 0.40$, $P = 1.000$). These bounds apply strictly to the tested two-Gaussian injected shapes under the simulated multi-band observing process.

**Table 5.2c — Vectorized `emcee` Bayesian Mode-Existence Posterior (`M2`, 32 walkers $\times$ 4,800 steps, `burn = 1,200`, zero `< 50*tau` warnings across all 8 chains):**

| Bin | Band | $N_{\rm prod}/\tau_{\max}$ | $\max \hat{R}$ | $P(\text{bimodal})$ | $P(D < 0.5)$ | Dip $D$ [$q_{16}, q_{50}, q_{84}$] | $x_{\min}\mid\mathrm{bi}$ [$q_{16}, q_{50}, q_{84}$] | $P(x_{\min}\in[0.8,1.2])$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | LoTSS 144 ($\alpha=-0.7$) | 93.9× | 1.014 | 0.939 | 0.428 | `[0.31, 0.55, 0.88]` | `[1.40, 1.50, 1.55]` | 0.000 |
| `z[0.2,0.8)_M[-24,-23)` | Joint 5 GHz | 140.0× | 1.007 | 0.729 | **0.050** | `[0.66, 0.93, 1.00]` | `[1.00, 1.10, 1.15]` | 0.701 |
| `z[0.8,1.4)_M[-25,-24)` | LoTSS 144 ($\alpha=-0.7$) | 71.1× | 1.015 | 0.227 | **0.000** | `[0.98, 1.00, 1.00]` | `[1.50, 1.55, 1.65]` | 0.000 |
| `z[0.8,1.4)_M[-25,-24)` | Joint 5 GHz | 132.0× | 1.008 | 0.465 | **0.000** | `[0.91, 1.00, 1.00]` | `[1.10, 1.15, 1.20]` | 0.417 |
| `z[0.8,1.4)_M[-24,-23)` | LoTSS 144 ($\alpha=-0.7$) | 79.7× | 1.013 | 0.806 | **0.017** | `[0.71, 0.88, 1.00]` | `[1.50, 1.55, 1.60]` | 0.000 |
| `z[0.8,1.4)_M[-24,-23)` | Joint 5 GHz | 121.8× | 1.008 | 0.987* | 0.316* | `[0.42, 0.59, 0.80]` | `[1.10, 1.15, 1.20]` | 0.926* |
| `z[1.4,2.0)_M[-25,-24)` | LoTSS 144 ($\alpha=-0.7$) | 86.4× | 1.012 | **0.010** | **0.000** | `[1.00, 1.00, 1.00]` | `[1.65, 1.70, 1.80]` | 0.000 |
| `z[1.4,2.0)_M[-25,-24)` | Joint 5 GHz | 95.7× | 1.010 | **0.061** | **0.000** | `[1.00, 1.00, 1.00]` | `[1.25, 1.30, 1.35]` | 0.005 |

*\*Illustrative parametric misspecification: in `z[0.8,1.4) M[-24,-23)` Joint-5GHz, the rigid 2-Gaussian model cannot reproduce a sharp core + flat shelf without placing a shallow Gaussian dip near $+1.15$, inflating parametric $P(\mathrm{bi}) = 0.987$; yet our model-free non-parametric Unimodal Envelope fits the exact same bin within $2\Delta\mathrm{Obj} = 2.32$, and empirical PAV gives $p = 0.370$ (disjoint VAL $p = 0.518$).*

---

## 6. Physical Additive Host Star-Formation Floor + AGN Jet Decomposition (144 MHz-Based $R$, Pillar 5)

To assess how modeling host star formation affects the inferred mode count, we fit four physical linear-flux additive models ($R_{\rm tot} = R_{\rm SF} + R_{\rm AGN}$) to LoTSS 144 MHz-based $R$ across all 8 core bins ([`pillar5_sf_agn_physics.csv`](file://outputs/pillar5_sf_agn_physics.csv)):
- `SF + PL` ($k=4$): Log-normal host SF + Macfarlane et al. (2021) power-law AGN jet ($\rho(R_{\rm AGN}) \propto R^{-\gamma}$, strictly unimodal AGN by construction).
- `SF + Sch` ($k=5$): Log-normal host SF + Schechter-cutoff power-law AGN jet ($\rho \propto R^{-\gamma} e^{-R/R_{\rm cut}}$, strictly unimodal AGN by construction).
- `SF + LN` ($k=5$): Log-normal host SF + fraction $f_{\rm jet}$ of a single Log-Normal AGN jet (evaluated with exact truncation-free `additive_two_gauss_pdf`; **pure-AGN mode count $= 1$ by construction**).
- `SF + BiAGN` ($k=7$): Log-normal host SF + unconstrained two-component (potentially bimodal) Log-Normal AGN jet, evaluated with exact truncation-free `additive_two_gauss_pdf` (strictly nesting `SF + LN` as $\mu_{a1} \to -4.0$) and globally optimized from 6 diverse initializations (separated, nested `SF+LN`, sub-SF weak wing, and concentric heavy-tail starts) plus Powell polishing.

Table 6.1 reports all four models including the re-optimized `SF + BiAGN` log-likelihood improvements ($2\Delta\ln\mathcal{L}_{\rm BiA - LN}$), pure-AGN mode counts, and dip ratios:

| Bin | $N$ | $\Delta\mathrm{BIC}_{\rm PL}$ | $\Delta\mathrm{BIC}_{\rm Sch}$ | $\Delta\mathrm{BIC}_{\rm LN}$ | $\Delta\mathrm{BIC}_{\rm BiAGN}$ | $2\Delta\ln\mathcal{L}_{\rm BiA - LN}$ | $\gamma_{\rm PL}$ | `Tot` Modes (`LN`, $D$) | `SF+BiAGN` Pure-AGN Modes ($D$) | `SF+BiAGN` Tot Modes ($D$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | +5.9 | +11.1 | **0.0** | **+12.8** | +1.29 | 1.36 | 2 (0.44) | **2 (0.11)** | 2 (0.39) |
| `z[0.8,1.4)_M[-26,-25)` | 807 | +6.1 | +8.4 | **0.0** | **+10.7** | +2.72 | 1.32 | 2 (0.60) | **2 (0.42)** | 2 (0.42) |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | +3.2 | +4.3 | **0.0** | **+12.2** | +4.06 | 1.35 | 1 (1.00) | **2 (0.90)** | 2 (0.90) |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | +12.9 | +17.6 | **0.0** | **+16.1** | +0.83 | 1.37 | 2 (0.83) | **2 (0.46)** | 2 (0.79) |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | **0.0** | +4.9 | +4.6 | **+14.7** | +6.07 | 1.39 | 1 (1.00) | 1 (1.00) | 1 (1.00) |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | **0.0** | +4.8 | +4.2 | **+16.6** | +4.77 | 1.39 | 1 (1.00) | 1 (1.00) | 1 (1.00) |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | +0.7 | **0.0** | +1.9 | **+5.3** | +11.67 | 1.34 | 1 (1.00) | **2 (0.43)** | 2 (0.43) |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | +9.1 | +8.0 | **0.0** | **+15.4** | **+0.92** | 1.35 | 2 (0.95) | **2 (0.89)** | 2 (0.91) |

*(Note: After re-optimization, $\ln\mathcal{L}_{\rm BiAGN} > \ln\mathcal{L}_{\rm LN}$ holds strictly in all 8 bins, including `z[2.0,2.6)_M[-26,-25)` where $\ln\mathcal{L}_{\rm BiAGN} = 27.06$ vs. $\ln\mathcal{L}_{\rm LN} = 26.60$, $2\Delta\ln\mathcal{L} = +0.92$. In `z[1.4,2.0)_M[-26,-25)` and `z[1.4,2.0)_M[-25,-24)`, the global `SF + BiAGN` MLE places both AGN components concentrically near $\mu_{a1} = \mu_{a2} \approx -0.38$ and $-0.24$, forming a single heavy-tailed AGN mode; in the other 6 bins, the unconstrained `SF + BiAGN` MLE has 2 pure-AGN modes, with either a weak-AGN component near the SF peak or a sub-SF broad wing at $\mu_{a1} \approx -2.6$ to $-3.3$ plus a jet mode at $\mu_{a2} \approx +2.5$ to $+3.1$.)*

**Table 6.2 — Joint 3-Band Rest-Frame 5 GHz Host-SF + AGN Decomposition (`pillar5b_sf_agn_joint5ghz.csv`, $N = 24{,}217$):**

Repeating the exact same four-model linear-flux decomposition directly on the Joint 3-Band rest-frame 5 GHz kernel confirms the LoTSS conclusion across 7/8 core bins:

| Bin | $N$ | $\Delta\mathrm{BIC}_{\rm PL}$ | $\Delta\mathrm{BIC}_{\rm Sch}$ | $\Delta\mathrm{BIC}_{\rm LN}$ | $\Delta\mathrm{BIC}_{\rm BiAGN}$ | $2\Delta\ln\mathcal{L}_{\rm BiA - LN}$ | `SF+BiAGN` Pure-AGN Modes ($D$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `z[0.2,0.8)_M[-24,-23)` | 1,157 | **0.0** | +4.5 | +5.1 | **+5.6** | +13.61 | 2 (0.70) |
| `z[0.8,1.4)_M[-26,-25)` | 807 | +11.9 | +14.9 | +2.6 | **0.0*** | +15.97 | 2 (0.17) |
| `z[0.8,1.4)_M[-25,-24)` | 3,410 | +2.8 | **0.0** | +1.0 | **+9.8** | +7.49 | 2 (0.97) |
| `z[0.8,1.4)_M[-24,-23)` | 4,672 | +16.0 | +16.8 | **0.0** | **+5.9** | +10.99 | 2 (0.53) |
| `z[1.4,2.0)_M[-26,-25)` | 3,346 | **0.0** | +1.3 | +6.2 | **+13.7** | +8.71 | 2 (1.00) |
| `z[1.4,2.0)_M[-25,-24)` | 5,427 | +0.6 | **0.0** | +2.7 | **+13.2** | +6.71 | 1 (1.00) |
| `z[2.0,2.6)_M[-27,-26)` | 1,835 | +4.6 | **0.0** | +3.7 | **+9.2** | +9.52 | 2 (0.84) |
| `z[2.0,2.6)_M[-26,-25)` | 3,563 | +10.7 | +7.0 | **0.0** | **+15.7** | +0.62 | 2 (0.92) |

*\*Only the small-$N$ outlier bin `z[0.8,1.4)_M[-26,-25)` ($N=807$, matching `J3 NP 2dObj = 7.40`) shows a modest BIC preference for `SF + BiAGN` over `SF + LN` ($\Delta\mathrm{BIC} = -2.6$) on the baseline `mask_cut`; once its 8 non-optical/blazar FIRST contaminants are removed under `opt_wise_qso`, even this bin disfavors `SF + BiAGN` by BIC ($\Delta\mathrm{BIC} = +2.6$ under `step` and $+5.0$ under `calibrated`), so all 8/8 core bins disfavor `SF + BiAGN` by BIC at both 144 MHz and 5 GHz.*

**Counterfactual Host-SF Floor Shift (on `z[0.2,0.8)_M[-24,-23)` `SF + LN` MLE, where pure-AGN mode count $= 1$ by construction):**

| $\Delta\mu_{\rm SF}$ (dex) | Shifted $\mu_{\rm SF}$ | Total $p(\log_{10} R)$ Modes | Total $x_{\min}$ | Total Dip Ratio $D$ | Pure-AGN Modes (`SF + LN`, fixed) |
|---:|---:|---:|---:|---:|---:|
| $-0.60$ | $-0.90$ | 2 | **+1.00** | **0.128** | 1 (fixed) |
| $-0.30$ | $-0.60$ | 2 | +1.20 | 0.249 | 1 (fixed) |
| $0.00$ (obs.) | $-0.30$ | 2 | +1.45 | 0.442 | 1 (fixed) |
| $+0.30$ | $+0.00$ | 2 | +1.70 | 0.704 | 1 (fixed) |
| $+0.60$ | $+0.30$ | 2 | **+2.05** | **0.961** | 1 (fixed) |

**Physical conclusion on host SF:** (1) Although the unconstrained `SF + BiAGN` MLE produces **two pure-AGN modes in 6 of 8 bins**, adding a second AGN component yields only modest likelihood gains ($2\Delta\ln\mathcal{L} = +0.83$ to $+11.67$ for two extra parameters) and is **not required by BIC in any bin** ($\Delta\mathrm{BIC}_{\rm BiAGN} = +5.3$ to $+16.6$ relative to the best unimodal-AGN model). (2) Within the BIC-preferred unimodal-AGN `SF + LN` model (where the pure-AGN mode count is 1 by construction), any mild secondary bump in total $R_{\rm tot}$ at low redshift ($D = 0.44\text{--}0.83$) arises from superposing a unimodal host-SF peak with a unimodal jet component, with $x_{\min}$ tracking $\mu_{\rm SF}(z, M_i)$ linearly (`+1.00 -> +2.05`) rather than remaining fixed at $R = 10$.

---

## 7. Relativistic Doppler Beaming Calibration & Two-Regime Forward Mode-Count Analysis (Pillar 6)

### 7.1 Direct 3-Band Spectral-Curvature & Beaming Calibration ($N = 725$)

Using the unbiased LoTSS-selected bright quasar sample ($F_{144} \ge 5\,$mJy, $N = 725$, with 607 FIRST detections, 527 VLASS detections, and **511 simultaneous 3-band detections**), we directly measure empirical spectral curvature and fit four nested 3-band spectral models (including realistic multi-epoch calibration/variability errors of $0.10/0.12\,$dex across 1995 FIRST, 2015 LoTSS, and 2018 VLASS, plus $\epsilon_{\rm miss} = 0.005$):

- **Empirical 3-band curvature ($N = 511$):** Median $\alpha_{144}^{1400} = -0.550$, median $\alpha_{1400}^{3000} = -0.450$, median upward curvature $\alpha_{1400}^{3000} - \alpha_{144}^{1400} = \mathbf{+0.104}$ ($+0.134$ for steep-spectrum $\alpha_{144}^{1400} < -0.5$ sources), with **$62.2\%$ concave-upward** — the hallmark of a steep extended lobe at 144 MHz plus a flat relativistically beamed core emerging at 1.4–3.0 GHz.

| 3-Band Spectral Model ($N = 725$) | $k$ | $\ln\mathcal{L}$ | BIC | $\Delta\mathrm{BIC}$ vs `1G` | Best-Fit Parameters |
|---|---:|---:|---:|---:|---|
| `1Gauss` (single straight power law) | 2 | $-871.90$ | 1757.0 | $0.0$ | $\mu_\alpha = -0.593,\ \sigma_\alpha = 0.452$ |
| `Beaming (p=2, continuous jet)` | 5 | $-852.19$ | **1737.3** | **$-19.7$** | $\Gamma = 3.18,\ f_{c,5} = 0.220,\ \alpha_{\rm ext} = -0.68\pm 0.46,\ \alpha_{\rm core} = +0.34$ |
| `Beaming (p=3, discrete blobs)` | 5 | $-853.38$ | **1739.7** | **$-17.3$** | $\Gamma = 1.96,\ f_{c,5} = 0.103,\ \alpha_{\rm ext} = -0.67\pm 0.46,\ \alpha_{\rm core} = +0.33$ |
| `2Gauss` (empirical 2-component $\alpha$) | 5 | $-835.68$ | **1704.3** | **$-52.7$** | $w_2 = 0.727,\ m_1 = -0.714\ (\sigma=0.094),\ m_2 = -0.549\ (\sigma=0.531)$ |

Exact nesting at $f_{c,5} = 10^{-6}$ verifies $\ln\mathcal{L}_{\rm beam}(f_{c,5} \to 0) = -871.78$ vs. `1Gauss` $-871.90$ ($\mathrm{diff} = +0.119$). Physical core+lobe beaming decisively improves over a single straight power law ($\Delta\mathrm{BIC} = -19.7$ and $-17.3$), while empirical `2Gauss` fits better still because $37.8\%$ of bright quasars are concave-downward peaked-spectrum (GPS/CSS) or ultra-steep sources.

### 7.2 Two-Regime Forward Beaming Grid: Effect on Mode Count

We apply exact Gauss–Legendre Doppler beaming to (i) a smooth strictly unimodal parent ($90\%$ SF $+ 10\%$ [SF + smooth unimodal AGN $\mathcal{N}(-0.20, 1.35^2)$], `modes = 1, D = 1.000`) and (ii) an intrinsically bimodal parent calibrated via bisection to exact $D_0 = 0.2500$ ($\sigma_{\rm jet} = 0.5254, x_{\min} = +1.225, x_{\max,2} = +2.200$):

| Regime & Index | $\Gamma = 1$ | $\Gamma = 2$ | $\Gamma = 3$ | $\Gamma = 5$ | $\Gamma = 7$ | $\Gamma = 10$ | Unimodal Parent Modes (all $\Gamma$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Regime A:** Core+Lobe ($p=2, f_{c,5}=0.02$) | 0.250 (2) | 0.251 (2) | 0.252 (2) | 0.255 (2) | 0.256 (2) | 0.258 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=2, f_{c,5}=0.15$) | 0.250 (2) | 0.271 (2) | 0.289 (2) | 0.305 (2) | 0.312 (2) | 0.317 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=2, f_{c,5}=0.50$) | 0.250 (2) | 0.330 (2) | 0.387 (2) | 0.433 (2) | 0.451 (2) | 0.464 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=3, f_{c,5}=0.02$) | 0.250 (2) | 0.246 (2) | 0.249 (2) | 0.255 (2) | 0.257 (2) | 0.258 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=3, f_{c,5}=0.15$) | 0.250 (2) | 0.275 (2) | 0.299 (2) | 0.313 (2) | 0.318 (2) | 0.321 (2) | **1 (strictly unimodal)** |
| **Regime A:** Core+Lobe ($p=3, f_{c,5}=0.50$) | 0.250 (2) | 0.366 (2) | 0.425 (2) | 0.458 (2) | 0.470 (2) | 0.476 (2) | **1 (strictly unimodal)** |
| **Regime B:** Compact Core ($p=2$) | 0.250 (2) | 0.624 (2) | 0.973 (2) | **1.000 (1)** | **1.000 (1)** | **1.000 (1)** | **1 (strictly unimodal)** |
| **Regime B:** Compact Core ($p=3$) | 0.250 (2) | 0.909 (2) | **1.000 (1)** | **1.000 (1)** | **1.000 (1)** | **1.000 (1)** | **1 (strictly unimodal)** |

*Cells report beamed dip ratio $D$ and `(mode count)` across all 48 explicitly evaluated grid configurations for the intrinsically bimodal $D_0 = 0.250$ parent.*

![Effect of relativistic Doppler beaming on mode count and dip ratio](outputs/fig3_doppler_beaming_effect.png)
*Figure 3: (Left) Continuous evolution of dip ratio $D(\Gamma)$ starting from exact $D_0 = 0.25$ under Core + Isotropic Lobe beaming (Regime A, solid $p=2$ and dashed $p=3$, gently softening yet preserving 2 modes across all $\Gamma \in [1, 10]$) vs. Compact Beamed Core orientation smearing (Regime B, erasing the dip to $D = 1.000$ by $\Gamma = 3$–$5$). (Right) Corresponding density curves under Regime B ($p = 2$) illustrating how off-axis de-beaming fills the valley near $R \approx 10$–$20$ while on-axis boosting extends the high-$R$ blazar tail.*

**Physical synthesis of Doppler beaming:** (1) Beaming **never manufactures a second mode** from a unimodal parent across all 48 explicitly evaluated grid points. (2) If the intrinsic radio-loud jet population were bimodal and **lobe-dominated** (Regime A), an intrinsic dip would **survive intact** ($D = 0.25\text{--}0.48$, strictly 2 modes across $\Gamma = 1\text{--}10$) in both low-frequency LoTSS 144 MHz and high-frequency 5 GHz. (3) Conversely, for **compact core-dominated jets** (Regime B), orientation smearing rapidly erases an intrinsic dip by $\Gamma \ge 3\text{--}5$ — quantitatively matching our empirical observation that pooled PAV non-monotonicity drops from $G^2_{144} = 11.16 \to G^2_{y_{5,\mathrm{emp}}} = 3.51$ at $z < 1.4$ and $2.29 \to 0.43$ overall.

---

## 8. Numerical Convergence (+1 Step Beyond Fiducial), Systematics Sensitivity & BH-Mass Stratification (Pillar 7)

### 8.1 Numerical Convergence (Every Knob Verified One Step Beyond Fiducial)

| Numerical Knob (Reference Bin) | Coarse Step | **Fiducial** | **+1 Beyond Fiducial** | Max Shift (Fiducial $\to$ +1) |
|---|---:|---:|---:|---:|
| Density grid $G$ (`z[0.8,1.4) M[-25,-24)`, LoTSS) | $G=165$: $\ln\mathcal{L}=-878.337$, $\mathrm{NP}=1.640$ | **$G=329$**: $\ln\mathcal{L}=-878.713$, $\mathrm{NP}=1.636$ | **$G=657$**: $\ln\mathcal{L}=-878.692$, $\mathrm{NP}=1.635$ | $\Delta\ln\mathcal{L} = 0.021$ ($2.4\times 10^{-5}$), $\Delta\mathrm{NP}=0.001$ |
| Gauss–Legendre $N_\alpha$ (`z[0.8,1.4) M[-25,-24)`, Joint 5 GHz) | $15\to 25$: $-1246.647 \to -1237.729$ | **$N_\alpha = 45$**: $\ln\mathcal{L} = -1237.1526$, $\mu_1 = -0.2117$ | **$N_\alpha = 75$**: $\ln\mathcal{L} = -1237.1552$, $\mu_1 = -0.2117$ | $\Delta\ln\mathcal{L} = 0.0026$ ($2.1\times 10^{-6}$), $\Delta\mu_1 = 10^{-7}$ |
| Spline knots $n_{\rm knots}$ (`z[0.2,0.8) M[-24,-23)`, $\lambda=2$) | $21$: $2\Delta\mathrm{Obj}=1.095$, $D=0.644$ | **$33$**: $2\Delta\mathrm{Obj}=1.535$, $D=0.509$ | **$49$**: $2\Delta\mathrm{Obj}=1.710$, $D=0.493$ | $\Delta(2\Delta\mathrm{Obj}) = 0.175$, $\Delta D = 0.016$ |
| Spline penalty $\lambda$ (`z[0.2,0.8) M[-24,-23)`, $n_{\rm knots}=33$) | $\lambda=8.0$: $2\Delta\mathrm{Obj}=1.074$ | **$\lambda=2.0$**: $2\Delta\mathrm{Obj}=1.535$ | **$\lambda=0.5$**: $2\Delta\mathrm{Obj}=1.680$ | All $\le 1.68$ (unimodal) |
| Parametric bootstrap $B$ (`z[0.2,0.8) M[-24,-23)`, 144 MHz) | $B=100$: $p=0.060$, $q_{95}=4.06$ | **$B=200$**: $p=0.065$, $q_{95}=4.17$ | **$B=400$**: $p=0.058$, $q_{95}=4.03$ | $|\Delta p| = 0.0075$ |
| PAV Poisson bootstrap $B_{\rm PAV}$ (Pooled HETDEX $y_{5,\mathrm{emp}}$) | $2{,}000$: $p=0.791$ | **$5{,}000$**: $p=0.778$ | **$10{,}000$**: $p=0.784$ | $|\Delta p| = 0.0053$ |
| Vectorized `emcee` steps (`z[0.8,1.4) M[-25,-24)`, LoTSS) | $2{,}400$: $P(\mathrm{bi})=0.243$, $45.2\times\tau$, $\hat{R}=1.029$ | **$4{,}800$**: $P(\mathrm{bi})=0.239$, $81.2\times\tau$, $\hat{R}=1.013$ | **$8{,}000$**: $P(\mathrm{bi})=0.230$, $122.3\times\tau$, $\hat{R}=1.009$ | $|\Delta P(\mathrm{bi})| = 0.009$, $D_{q50}=1.000$ |
| Finer $(z, M_i)$ binning ($\Delta z=0.4, \Delta M_i=0.75$, 11 bins, 144 MHz) | — | 15 bins ($\Delta z=0.6, \Delta M_i=1.0$) | 11 sub-bins ($N = 411\text{--}2{,}804$) | All 11 sub-bins $\mathrm{NP}\ 2\Delta\mathrm{Obj} \le 2.20$ (`9/11` $M_2\ 2\Delta\ln\mathcal{L} \le 0.90$) |

### 8.2 Systematics & Selection Sensitivity (`z[0.8,1.4)_M[-25,-24)`)

| Analysis Variant | $N$ | $M_2\ 2\Delta\ln\mathcal{L}$ | $\mathrm{NP}\ 2\Delta\mathrm{Obj}$ | $\mu_1$ | $M_2$ Dip $D$ |
|---|---:|---:|---:|---:|---:|
| **LoTSS 144 MHz Fiducial** (`BOSS, SED f4400, t5, fcal=0.10`) | 3,410 | 0.000 | 1.64 | $-0.354$ | 1.000 |
| Optical $i$-band $f_{4400}$ ($\alpha_{\rm opt} = -0.5$) | 3,410 | 0.001 | 1.72 | $-0.353$ | 0.999 |
| Optical K-correction scatter ($\sigma_{K,\mathrm{opt}} = 0.10\,$dex) | 3,410 | 0.002 | 1.23 | $-0.354$ | 0.999 |
| Flux calibration floor $f_{\rm cal} = 0.00$ | 3,410 | 0.000 | 1.80 | $-0.357$ | 1.000 |
| Flux calibration floor $f_{\rm cal} = 0.15$ | 3,410 | 0.000 | 1.49 | $-0.349$ | 1.000 |
| Bright optically complete cut ($i_0 < 20.5$) | 2,994 | 0.002 | 1.22 | $-0.363$ | 0.999 |
| Clean map RMS ($\sigma_{144} \le 0.20\,$mJy) | 3,288 | 0.000 | 0.00 | $-0.355$ | 1.000 |
| Include SDSS-I/II Legacy (`ALL-OPT`) | 3,573 | 0.000 | 1.06 | $-0.353$ | 1.000 |
| **Joint 3-Band 5 GHz Fiducial** (`steep+flat, VL/0.85, eps=0.005`) | 3,410 | 0.037 | 0.05 | $-0.212$ | 0.991 |
| Joint 3-Band Universal Gaussian $p(\alpha)$ | 3,410 | 0.000 | 0.12 | $-0.244$ | 1.000 |
| Joint 3-Band Fixed steep $\alpha = -0.70$ | 3,410 | 0.593 | 0.67 | $-0.357$ | 0.939 |
| Joint 3-Band Raw VLASS flux (no `/0.85`) | 3,410 | 0.003 | 0.04 | $-0.212$ | 0.998 |
| Joint 3-Band Zero miss floor ($\epsilon_{\rm miss} = 0.0$) | 3,410 | 0.000 | 0.09 | $-0.210$ | 1.000 |

### 8.3 Black-Hole-Mass Stratification ($0.8 \le z < 2.0, -26 \le M_i < -24$)

| $\log_{10}(M_{\rm BH}/M_\odot)$ Slice | $N$ | Frac $y_{5,\mathrm{emp}} \ge 1$ | Frac $y_{5,\mathrm{emp}} \ge 2$ | PAV $G^2_{y_{5,\mathrm{emp}}}$ ($p$) | LoTSS $M_2\ 2\Delta\ln\mathcal{L}$ ($D$) |
|---|---:|---:|---:|---:|---:|
| $\log M_{\rm BH} < 8.5$ | 1,195 | 2.68% | 1.09% | 8.46 (0.323) | 0.007 (0.994) |
| $8.5 \le \log M_{\rm BH} < 9.0$ | 2,844 | 2.53% | 1.16% | 1.70 (0.913) | 0.000 (1.000) |
| $\log M_{\rm BH} \ge 9.0$ | 1,652 | **5.63%** | **3.15%** | 4.59 (**0.522**) | **0.000 (1.000)** |

Confirming Yue et al. (2025) and Jackson et al. (2026), massive black holes ($\log M_{\rm BH} \ge 9.0$) nearly triple the $y_{5,\mathrm{emp}} \ge 2.0$ radio-loud fraction (`3.15%` vs `1.09%`), while remaining consistent with unimodality (PAV $p = 0.522$, LoTSS $M_2\ 2\Delta\ln\mathcal{L} = 0.000, D = 1.000$).

---

## 9. Literature Comparison, Scope, Limitations & Reproducibility

### 9.1 Relation to Prior Literature (All 23 Directly Audited Papers)

- **Early SDSS/2dF/FIRST dichotomy debates:** Ivezić et al. (2002, `astro-ph/0202408`) and Baloković et al. (2012, `1209.1099`) found two components in SDSS+FIRST (often interpreted as bimodal), whereas Cirasuolo et al. (2003a, `astro-ph/0301526`; 2003b, `astro-ph/0306415`), White et al. (2007, `astro-ph/0607335`), and Kratzer & Richards (2015, `1405.2344`) argued for a continuous distribution; Kellermann et al. (2016, `1608.04586`) reported a dip at 6 GHz in 178 local $z < 0.3$ PG quasars where host SF dominates the RQ peak, and Xiao et al. (2022, `2202.07199`) examined multi-survey AGN radio loudness. Our Pillar 1, Pillar 3, and Pillar 5 analyses help unify these contradictory claims by quantifying how SDSS-I/II FIRST-targeting bias ($2\text{--}19\times$), FIRST/VLASS left-censoring collapse, and lower low-$z$ host-SF floors ($\Delta\mu_{\rm SF} = -0.6 \Rightarrow x_{\min} = +1.00, D = 0.13$ in `SF + LN`) can generate apparent dips.
- **LoTSS / MIGHTEE / Quaia-VLASS / Local Universe (2019–2026):** Gürkan et al. (2019, `1811.07933`) and Macfarlane et al. (2021, `2107.09141`) showed via LoTSS DR1 HETDEX that SDSS quasars follow a continuous SF + power-law jet distribution without a deep gap (confirmed via spectral stacking by Arnaudova et al. 2024, `2401.08774`, via Bayesian SF+jet modeling for red quasars and $M_{\rm BH}$ by Yue et al. 2024, `2403.07074` and Yue et al. 2025, `2501.07629`, via LoTSS disc-wind-jet trends by Jackson et al. 2026, `2510.25833`, via MIGHTEE 1.3 GHz by White et al. 2025, `2507.12046`, and in local AGN by Wójtowicz et al. 2026, `2601.15189`), while Keller et al. (2024, `2402.08732`) at $z > 6$ and Arsenov et al. (2025, `2411.19531`) on Quaia+VLASS kept the existence of genuine rest-frame 5 GHz bimodality explicitly open. Our work combines zero-aliasing cell-CDF LoTSS forced photometry, exact constant-in-$y_5$ Joint 3-Band (LoTSS+FIRST+VLASS) rest-frame 5 GHz likelihoods backed by explicit spectral-index-scattered injection-recovery, forward-simulated noisy+scatter composite-tail bounds, exact truncation-free linear-flux SF+AGN decompositions, and 3-band-calibrated two-regime relativistic Doppler beaming in one reproducible framework.

### 9.2 Exact Scope, Limitations & Weakest Step

- **Exact scope:** Our 144 MHz-based $R$ results apply strictly to **SDSS DR16Q Type-1 BOSS/eBOSS quasars in $0.2 \le z < 3.4$ and $-28 \le M_i[z=2] < -22$** passing the baseline non-FIRST-only mask cut (`Btarg1 >= 0 & ~radio_only`, $N = 36{,}263$ in 15 bins) and confirmed under positive documented optical/optical+WISE (`opt_wise_qso`, $N = 33{,}497$) and main-survey (`opt_qso_main`, $N = 27{,}756$) targeting cuts; our **rest-frame 5 GHz** density results apply strictly to the **8 core Joint 3-Band bins in $0.2 \le z < 2.6$ and $-27 \le M_i[z=2] < -23$** ($N = 24{,}217$ baseline / $22{,}757$ `opt_wise_qso` / $17{,}985$ `opt_qso_main`, under the assumed spectral-index prior $p(\alpha)$ and the empirically calibrated high-frequency observing model). They do **not** cover $z < 0.2$ (where a lower host-SF floor could open a shallow SF–jet superposition gap as illustrated in Section 6), $z \ge 2.6$ at rest-frame 5 GHz, nor dust-reddened / obscured / high-$z$ ($z > 4$) quasar populations selected outside SDSS BOSS/eBOSS targeting criteria. Moreover, on the baseline mask cut (and tiny-$N$ main-survey subsets), `z[0.8,1.4)_M[-26,-25)` remains a small-$N$ spline outlier (`7.40` step / `4.37` calibrated), though removing its 8 non-optical/blazar FIRST contaminants under `opt_wise_qso` reduces it to `4.70` (step) and `2.56` (calibrated).
- **Weakest step:** In our Joint 3-Frequency 5 GHz likelihood (`Pillars 3, 3C, 3D`), individual quasars below the FIRST/VLASS flux limits ($\log_{10} R \lesssim 1.0\text{--}1.5$, representing $99.5\%$ of composite $y_{5,\mathrm{emp}}$ sources at $[0.5, 1.0)$) are constrained by forced 144 MHz photometry converted via a population spectral-index prior $p(\alpha)$ calibrated on bright multi-band detections rather than direct microjansky 5 GHz forced photometry for individual radio-quiet quasars, and our recovery/exclusion power bounds remain conditional on the calibrated high-frequency completeness and multi-epoch variability/curvature model (`hf_model="calibrated"`). Similarly, our beaming calibration assumes single-epoch-averaged power-law cores with an empirical multi-epoch variability floor rather than simultaneous multi-frequency VLBI + sub-mJy 5 GHz imaging.
- **What remains open (`still_open`):** Deep ($\sigma \le 5\,\mu\mathrm{Jy}$) wide-field rest-frame 5 GHz forced photometry (e.g., SKA1-MID / ngVLA / deep uGMRT+MeerKAT+VLA Tier-1 fields) matched to spectroscopic optical/IR quasar surveys (DESI + Euclid/LSST) to measure individual rest-frame 5 GHz fluxes directly down to $\log_{10} R \approx -1$ without 144 MHz $\to$ 5 GHz spectral-index extrapolation, together with sub-arcsecond VLBI/e-MERLIN separation of compact nuclear AGN jets from kpc-scale host star formation at $R \in [0.3, 30]$, dedicated rest-frame 5 GHz tests at $z \ge 2.6$ and $z < 0.2$, and larger-area follow-up of bright intermediate-$z$ bins such as `z[0.8,1.4)_M[-26,-25)`.

### 9.3 Reproducibility & Artifact Manifest

- **Offline single-thread CLI reproduction (~60 min full pipeline, or ~26 min for revision audits via `--only-revision`, 1 CPU thread, `<1 GB` RAM, deterministic):**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py
  ```
  *(Supports `--data-dir`, `--out-dir`, and `--only-revision` flags for isolated verification.)*
- **Optional full catalog rebuild from VizieR CfA:**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 build_catalog.py
  ```
- **Deliverable files:**
  - Code: [`build_catalog.py`](file://build_catalog.py), [`rl_models.py`](file://rl_models.py), [`run_all.py`](file://run_all.py)
  - Data: [`data/hetdex_quasars.parquet`](file://data/hetdex_quasars.parquet), [`data/val_lotss2_quasars.parquet`](file://data/val_lotss2_quasars.parquet)
  - Outputs: [`outputs/summary.json`](file://outputs/summary.json), [`outputs/pillar1b_targeting_mode_comparison.csv`](file://outputs/pillar1b_targeting_mode_comparison.csv), [`outputs/pillar2_lotss_15bins.csv`](file://outputs/pillar2_lotss_15bins.csv), [`outputs/pillar3_multifreq_8bins.csv`](file://outputs/pillar3_multifreq_8bins.csv), [`outputs/pillar3_joint_injrec.csv`](file://outputs/pillar3_joint_injrec.csv), [`outputs/pillar3c_hf_selection_model.csv`](file://outputs/pillar3c_hf_selection_model.csv), [`outputs/pillar3d_hf_calibrated_injrec.csv`](file://outputs/pillar3d_hf_calibrated_injrec.csv), [`outputs/pillar4_pav_validation.csv`](file://outputs/pillar4_pav_validation.csv), [`outputs/pillar4c_hf_calibrated_pav_bound.csv`](file://outputs/pillar4c_hf_calibrated_pav_bound.csv), [`outputs/pillar5_sf_agn_physics.csv`](file://outputs/pillar5_sf_agn_physics.csv), [`outputs/pillar5b_sf_agn_joint5ghz.csv`](file://outputs/pillar5b_sf_agn_joint5ghz.csv), [`outputs/fig1_deconvolved_densities.png`](file://outputs/fig1_deconvolved_densities.png), [`outputs/fig2_tail_reproducibility_and_power.png`](file://outputs/fig2_tail_reproducibility_and_power.png), [`outputs/fig3_doppler_beaming_effect.png`](file://outputs/fig3_doppler_beaming_effect.png), [`outputs/fig4_targeting_and_hf_calibration.png`](file://outputs/fig4_targeting_and_hf_calibration.png).

---

## References (All 23 Directly Audited Primary Papers)

1. Arnaudova, M. I., et al. (2024), *Exploring the radio-loudness of SDSS quasars with spectral stacking*, `arXiv:2401.08774`.
2. Arsenov, N., et al. (2025), *Radio-loudness statistics of quasars from Quaia-VLASS*, ApJS 280, 23, `arXiv:2411.19531`.
3. Baloković, M., et al. (2012), *Disclosing the Radio Loudness Distribution Dichotomy in Quasars: An Unbiased Monte Carlo Approach Applied to the SDSS-FIRST Quasar Sample*, ApJ 759, 30, `arXiv:1209.1099`.
4. Cirasuolo, M., et al. (2003a), *The Radio Loud / Radio Quiet dichotomy: news from the 2dF QSO Redshift Survey*, MNRAS 341, 993, `arXiv:astro-ph/0301526`.
5. Cirasuolo, M., et al. (2003b), *Is there a Dichotomy in the Radio Loudness Distribution of Quasars?*, MNRAS 346, 447, `arXiv:astro-ph/0306415`.
6. Gordon, Y. A., et al. (2021), *A Quick Look at the 3 GHz Radio Sky I. Source Statistics from the Very Large Array Sky Survey*, ApJS 255, 30 (`J/ApJS/255/30/comp`), `arXiv:2102.11753`.
7. Gürkan, G., et al. (2019), *LoTSS/HETDEX: Optical quasars I. Low-frequency radio properties of optically selected quasars*, A&A 622, A11 (`J/A+A/622/A11/catalog`), `arXiv:1811.07933`.
8. Helfand, D. J., White, R. L., & Becker, R. H. (2015), *The Last of FIRST: The Final Catalog and Source Identifications*, ApJ 801, 26 (`VIII/92/first14`), `arXiv:1501.01555`.
9. Ivezić, Ž., et al. (2002), *Optical and Radio Properties of Extragalactic Sources Observed by the FIRST and SDSS Surveys*, AJ 124, 2364, `arXiv:astro-ph/0202408`.
10. Jackson, C. L., et al. (2026), *Exploring the quasar disc-wind-jet connection with LoTSS and SDSS*, MNRAS, `arXiv:2510.25833`.
11. Keller, P. M., et al. (2024), *Radio-loud fraction of $z > 6$ quasars*, MNRAS, stae418, `arXiv:2402.08732`.
12. Kellermann, K. I., et al. (2016), *Radio Loud and Radio Quiet Quasars*, ApJ 831, 168, `arXiv:1608.04586`.
13. Kratzer, R. M., & Richards, G. T. (2015), *Mean and Extreme Radio Properties of Quasars and the Origin of Radio Emission*, AJ 149, 61, `arXiv:1405.2344`.
14. Lyke, B. W., et al. (2020), *The Sloan Digital Sky Survey Quasar Catalog: Sixteenth Data Release*, ApJS 250, 8 (`VII/289/dr16q`), `arXiv:2007.09001`.
15. Macfarlane, C., et al. (2021), *The radio loudness of SDSS quasars from the LOFAR Two-metre Sky Survey: ubiquitous jet activity and constraints on star formation*, MNRAS 506, 5888, `arXiv:2107.09141`.
16. Shimwell, T. W., et al. (2019), *The LOFAR Two-metre Sky Survey - II. First data release*, A&A 622, A1, `arXiv:1811.07926`.
17. Shimwell, T. W., et al. (2022), *The LOFAR Two-metre Sky Survey -- V. Second data release*, A&A 659, A1 (`J/A+A/659/A1/catalog`), `arXiv:2202.11733`.
18. White, R. L., et al. (2007), *Signals from the Noise: Image Stacking for Quasars in the FIRST Survey*, ApJ 654, 99, `arXiv:astro-ph/0607335`.
19. White, S. V., et al. (2025), *MIGHTEE: A first look at MIGHTEE quasars*, MNRAS 542, 3636, `arXiv:2507.12046`.
20. Wójtowicz, A., et al. (2026), *Implications of the continuous radio-loudness distribution among AGNs in the local Universe*, A&A 708, A27, `arXiv:2601.15189`.
21. Xiao, H., et al. (2022), *The radio dichotomy of active galactic nuclei*, ApJ 936, 146, `arXiv:2202.07199`.
22. Yue, B.-H., et al. (2024), *A novel Bayesian approach for decomposing the radio emission of quasars: I. Modelling the radio excess in red quasars*, MNRAS, `arXiv:2403.07074`.
23. Yue, B.-H., et al. (2025), *A novel Bayesian approach for decomposing the radio emission of quasars: II. Link between quasar radio emission and black hole mass*, MNRAS, `arXiv:2501.07629`.

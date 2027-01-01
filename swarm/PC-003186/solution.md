# Redshift-Dependent Type Ia Supernova Distance Bias from Progenitor-Age Evolution (`PC-003186`)

## 1. Executive Summary and Scoped Quantitative Answer

We quantify the residual Type Ia supernova (SN Ia) progenitor-age dependence, separate host-galaxy stellar ages from explosion delay times, derive the implied redshift-dependent distance-modulus bias $\Delta\mu_{\rm age}(z)$, and propagate that bias through exact full-covariance cosmological likelihoods on two specified public Hubble-diagram baselines:
1. **DES-Dovekie** (Popovic et al. 2025, `arXiv:2511.07517`): $N=1{,}820$ SNe Ia ($0.025 < z_{\rm HD} < 1.144$) standardized with SALT3, dust-based Bayesian Beams with Bias Corrections (BBC; Brout & Scolnic 2021, `arXiv:2004.10206`), photometric classification weights (`PROBIA_BEAMS`), host-mass step removal, and full $1820\times 1820$ `STAT+SYS` and `STATONLY` inverse covariance matrices.
2. **Pantheon+** (Brout et al. 2022, `arXiv:2202.04077`): $N=1{,}590$ Hubble-flow SNe Ia ($z_{\rm HD} > 0.01$, $1{,}473$ unique physical CIDs) with SALT2, dust+mass BBC standardization, and full $1590\times 1590$ `STAT+SYS` and `STATONLY` covariance matrices, cross-matched without duplication to host stellar-population ages from Gupta et al. (2011, `arXiv:1107.6003`, $N=165$) and Rose et al. (2019, `arXiv:1902.01433`, $N=66$ global and local; $N=35$ non-overlapping), supplemented by local H$\alpha$ star-formation data from SNfactory (Rigault et al. 2020, `arXiv:1806.03849`, $N=141$).

Across all four pillars of our reproducible offline analysis (`run_analysis.py`, deterministic 1-thread execution in `~9.8 min`, with `fetch_covariances.py` provided alongside the packaged `STAT+SYS` covariance matrices), we establish four core quantitative conclusions within the specified baselines and physical delay-time distribution (DTD) / cosmic star-formation history (CSFH) models:

1. **A Small, Dust-Independent Residual sSFR Step Survives Full Mass+Dust+Selection Standardization on DES-Dovekie, Without Robust Localization to Fast-Declining Quiescent SNe:**
   - On DES-Dovekie (`STAT+SYS` generalized least squares, GLS), the host-mass step is fully removed ($\gamma_M = -0.0002 \pm 0.0094\text{ mag}$ for $P_{\rm Ia} > 0.99$), yet a significant global star-forming minus quiescent ($\log{\rm sSFR} \ge -10.5$ vs. $<-10.5$, controlling host mass and redshift) Hubble-residual step persists at **`+0.0307 ± 0.0089` mag (`+3.43σ`)** across all $N=1{,}820$ SNe (`+0.0362 ± 0.0084` mag, `+4.30σ` `STATONLY`), **`+0.0293 ± 0.0091` mag (`+3.22σ`)** for pure $P_{\rm Ia}>0.99$ ($N=1{,}619$), **`+0.0310 ± 0.0093` mag (`+3.35σ`)** under broken-$(x_1, c)$ hinge controls, and **`+0.0305 ± 0.0096` mag (`+3.17σ`)** at fixed high mass ($\log M_* \ge 10, P_{\rm Ia}>0.99, N=1{,}106$).
   - Crucially, the offset persists among dust-free blue SNe ($c < 0, P_{\rm Ia}>0.99$: **`+0.0258 ± 0.0107` mag**, `+2.40σ`; high-mass blue $N=643$: **`+0.0250 ± 0.0114` mag**, `+2.20σ`; high-mass red $c\ge 0$: **`+0.0410 ± 0.0189` mag**, `+2.17σ`), confirming that dust-law variation alone does not absorb the full residual step.
   - **Stretch ($x_1$) Stratification and Cut Sensitivity (No Robust Localization):** Partitioning DES-Dovekie into 4 cells by $(x_1 < x_{\rm cut} \text{ vs. } \ge x_{\rm cut}) \times (\text{Q vs. SF})$ shows that the apparent concentration below $x_1 = -0.5$ (`SF - Q = +0.0445 ± 0.0129` vs. `+0.0115 ± 0.0120` mag for $P_{\rm Ia}>0.99$, interaction `+0.0330 ± 0.0173`, `+1.91σ`; high-mass interaction `+1.22σ`) is **not robust to the stretch cut**. At $x_1 = -1.0$, the `SF - Q` step is nearly identical below and above the cut (`+0.0287 ± 0.0162` vs. `+0.0295 ± 0.0105` mag for $P_{\rm Ia}>0.99$, interaction `-0.04σ`; `+0.0294 ± 0.0158` vs. `+0.0296 ± 0.0104` mag for all $N=1{,}820$, interaction `-0.01σ`), and at $x_1 = -1.5$ the fastest-declining bin shows a smaller step (`+0.0106 ± 0.0223` vs. `+0.0336 ± 0.0096` mag). A disjoint 6-bin $x_1$ decomposition shows that the $x_1 = -0.5$ contrast is driven largely by a single intermediate bin ($-1.0 \le x_1 < -0.5$, $N_Q=61$, `SF - Q = +0.0800 ± 0.0216` mag), while the overall 6-bin heterogeneity test is consistent with a constant stretch-independent `SF - Q` step ($\chi^2 = 9.24 / 5\text{ dof}$, $p = 0.100$ for $P_{\rm Ia}>0.99$; $\chi^2 = 8.72 / 5\text{ dof}$, $p = 0.121$ for all SNe), and a continuous linear `SF × x1` interaction controlling $(M_*, z)$ is consistent with zero (`-0.0089 ± 0.0077` mag, `-1.16σ` for $P_{\rm Ia}>0.99$; `-0.0013 ± 0.0086`, `-0.15σ` at fixed high mass). We therefore treat the residual step as a global sSFR offset rather than a feature localized to fast-declining quiescent SNe.
   - **Pantheon+ Host-Age EIV Refutation of Strong Global Age Slopes:** Exact marginalized full-covariance Bayesian Errors-in-Variables (EIV) regression on Pantheon+ × Gupta+11 ($N=165$) and non-overlapping Rose+19 ($N=35$)—controlling each catalog's sentinel-free co-measured host stellar mass (`M` for Gupta+11, `logM` for Rose+19, avoiding 11 Pantheon+ `HOST_LOGMASS == 7.0` missing-mass placeholders in Gupta+11) and redshift—reproduces steep raw Tripp age slopes (`-0.0250 ± 0.0106` mag/Gyr in Gupta+11 narrow-$z$ $z\le 0.20$; `-0.0263 ± 0.0106` in Rose+19 global), but after Pantheon+ BBC+mass standardization controlling $(M_*, z)$, the combined global host-age slope vanishes at **`+0.0069 ± 0.0109` mag/Gyr (`+0.64σ`, $N=200$; joint $200\times 200$ full-covariance EIV `+0.0060 ± 0.0108`, `+0.56σ`; Gupta+11 `+0.0097 ± 0.0129`, or `+0.0016 ± 0.0097` excluding the 11 Pantheon+ `== 7.0` hosts)**—and **`+0.0242 ± 0.0185` mag/Gyr (`+1.31σ`)** in Gupta+11 narrow-$z$ ($z\le 0.20$), directly disfavoring the claim of Chung et al. (2026, `arXiv:2605.21586`, §2) that narrow redshift slicing restores a $\sim -0.034\text{ mag/Gyr}$ global slope once mass and dust corrections are controlled. Rose+19 local ages (`-0.0254 ± 0.0170`, `-1.49σ`) and un-bias-corrected Rigault+20 SNfactory local H$\alpha$ `PY` (`+0.1039 ± 0.0354` mag, `+2.94σ` in blue $c<0$ controlling mass) provide our conservative local-environment upper envelope.

2. **Distinguishing Host Age from Progenitor Age Establishes a Hard Law-of-Total-Variance Ceiling Against Steep Linear Progenitor-Age Slopes:**
   - Convolving 3 CSFHs (Madau & Dickinson 2014 `MD14`, Behroozi et al. 2013 `B13`, and a steeper low-$z$ `Steep_TITAN` SFH) with 6 DTDs ($t_{\min} \in [0.04, 0.30]\text{ Gyr}$, $\beta_{\rm DTD} \in [-1.20, -1.00]$) yields cosmic supernova progenitor age distributions (SPADs) with $z=0$ total standard deviation $\sigma_{\rm tot,cosmic} = 3.77\text{–}4.13\text{ Gyr}$ (`MD14`/`B13`) and reproduces Murakami et al. (2026, `arXiv:2604.16597`, §V.3) medians (`3.13` vs. `3.1` Gyr for `MD14+M26`, `3.85` vs. `3.8` Gyr for `B13+M26`, `6.69` vs. `~6.5` Gyr for `B13+C14`).
   - Across an empirically calibrated $N_{\rm gal}=4{,}000$ galaxy SFH$\otimes$DTD ensemble (both smooth and bursty), the irreducible within-host progenitor-age dispersion is $\sigma_{\rm within} = 2.19\text{–}2.33\text{ Gyr}$ ($\sigma_{\rm tot} = 2.89\text{–}3.11\text{ Gyr}$), the global host-to-progenitor regression ratio is $K_{\rm all} \equiv {\rm Cov}(\mathbb{E}[t_{\rm prog}\mid g], t_{\rm MWA})/{\rm Var}(t_{\rm MWA}) = 1.21\text{–}1.33$, and the fixed high-mass Q$-$SF progenitor-age gap is $\Delta\mathbb{E}[t_{\rm prog}]_{\rm HM} = 4.59\text{–}5.25\text{ Gyr}$ smooth (`4.41–5.25 Gyr` across smooth and bursty; vs. `3.30 Gyr` measured in TITAN DR1 by Murakami+26).
   - **Law-of-Total-Variance Ceiling:** From deduplicated Pantheon+ first-principles SALT2+vpec+lensing error propagation ($N=954$ unique blue SNe $c<0$), the raw blue-SN intrinsic scatter is **`0.0798` mag (95% bootstrap UCL = `0.0885` mag; unclipped `0.0834` mag; DES-Dovekie $P_{\rm Ia}>0.99$ blue `0.0823` mag, 95% UCL = `0.0899` mag)**. Because any linear progenitor-age luminosity law $\Delta\mu = s_{\rm prog} t_{\rm prog}$ adds at least $s_{\rm prog}^2 \sigma_{\rm tot}^2$ to total intrinsic variance and $s_{\rm prog}^2 \sigma_{\rm within}^2$ even at fixed host SFH, any linear model must obey:
     $$|s_{\rm prog}| \le \frac{\sigma_{\rm int,95}^{\rm blue}}{\sigma_{\rm tot,cosmic}} = \mathbf{0.0218\text{ mag Gyr}^{-1}} \quad\text{(cosmic SPAD)}, \qquad |s_{\rm prog}| \le \frac{\sigma_{\rm int,95}^{\rm blue}}{\sigma_{\rm within}} = \mathbf{0.0386\text{ mag Gyr}^{-1}} \quad\text{(within-host alone)}.$$
   - **Dual Falsification of Chung+26 §3's DTD-Slope Cancellation:** Chung et al. (2026, `arXiv:2605.21586`, §3) argue that steeper $t^{-1}$ DTDs cancel their smaller cosmic $\Delta\bar{t}_{\rm prog}(z)$ by requiring a $\sim 4\times$-steepened intrinsic slope $|s_{\rm prog}| \approx 0.10\text{–}0.12\text{ mag/Gyr}$. At $|s_{\rm prog}| = 0.12\text{ mag/Gyr}$, every DTD in our 6-model grid predicts an irreducible within-host Hubble-residual scatter $\sigma_{\rm HR,within} = 0.263\text{–}0.279\text{ mag}$ ($\sigma_{\rm HR,tot} = 0.346\text{–}0.495\text{ mag}$)—exceeding observed raw blue-SN scatter by $>3\times$ in amplitude ($>9\text{–}25\times$ in variance)—and predicts a high-mass SF$-$Q offset of $0.55\text{–}0.63\text{ mag}$ ($0.40\text{ mag}$ even with TITAN's $3.30\text{ Gyr}$ gap), in **$>35\sigma$ tension** with DES-Dovekie's measured $+0.0305 \pm 0.0096\text{ mag}$.

3. **Inferred Model-Derived Redshift Bias $\Delta\mu_{\rm age}(z)$ Is Small ($+0.009$ to $+0.033\text{ mag}$ at $z=1$), Far Below Uncorrected Benchmarks:**
   - Combining DES-Dovekie high-mass ($P_{\rm Ia}>0.99$) with Pantheon+ global EIV yields a joint residual linear progenitor-age slope **`s_prog = -0.0053 ± 0.0018 mag/Gyr`** (or **`-0.0092 ± 0.0029 mag/Gyr`** using TITAN's `3.30 Gyr` Q$-$SF gap). Under a two-population prompt/delayed model ($t_{\rm crit}=1\text{ Gyr}$), the empirical step amplitude depends on how the prompt/delayed contrast is extracted: the DES-Dovekie 4-cell low-$x_1$ contrast gives **`Delta_PD = +0.0287 ± 0.0162 mag`** at $x_1 < -1.0$ (`+0.0294 ± 0.0158` all SNe) and **`+0.0445 ± 0.0129 mag`** at $x_1 < -0.5$ (`+0.0395 ± 0.0110` at $x_1 < 0.0$), while deconvolving the cut-free high-mass SF$-$Q step through $\Delta f_{p,<1\,{\rm Gyr}}({\rm HM})=0.422$ gives **`+0.0723 ± 0.0228 mag`**.
   - Propagated to $z=1$ (with baseline `MD14+M26`):
     - **Two-population empirical step at $x_1 = -1.0$ (`S3_emp_step_x10`)**: **`+0.0090 ± 0.0051` mag** (`+0.0092 ± 0.0050` all SNe; `+0.0075` to `+0.0099` mag across all 18 CSFH$\times$DTD combinations).
     - **Two-population empirical step at $x_1 = -0.5$ (`S3_emp_step`)**: **`+0.0140 ± 0.0040` mag** (`+0.0116` to `+0.0154` mag across all 18 CSFH$\times$DTD combinations; `+0.0124 ± 0.0035` at $x_1 = 0.0$).
     - **Joint linear empirical (`S2_emp_linear`)**: **`+0.0181 ± 0.0061` mag** (`+0.0089` to `+0.0276` mag across all 18 CSFH$\times$DTD combinations).
     - **Cut-free deconvolved two-population step (`S3_emp_step_deconv`)**: **`+0.0227 ± 0.0072` mag** (`+0.0170` to `+0.0448` mag across all 18 combinations).
     - **TITAN-calibrated linear (`S2b_emp_linear_TITAN`)**: **`+0.0315 ± 0.0099` mag**.
     - **Local-sSFR upper envelope (`S3b_local_env`, Rigault+20 blue)**: **`+0.0326 ± 0.0111` mag**.
     - **Hard cosmic-SPAD 95% variance ceiling (`S4_var_ceiling`)**: **`+0.0743` mag** (`+0.0502` to `+0.1077` mag across all 18 CSFH$\times$DTD combinations).
     - **Son+25 uncorrected benchmark (`S5_Son25_ref`)**: **`+0.1622 ± 0.0216` mag** ($5\text{–}18\times$ larger than our empirically constrained residual bias).

4. **Cosmological Propagation: Direct In-Sample DES-Dovekie Fit Is Near-Negligible, While Conditional Model-Derived $\Delta\mu_{\rm age}(z)$ Shifts $(w_0, w_a)$ Modestly Without Reaching Deceleration ($q_0 > 0$):**
   - In joint flat $w_0w_a$CDM fits (`SN + DESI DR2 BAO + Planck 2018 CMB`, deterministic `emcee` MCMC, exact $K=24$ Chebyshev full-covariance projection verified to `4.4e-11` vs. direct $1820\times 1820$):
     - **DES-Dovekie baseline (`S0`)**: $\Omega_m = 0.3136 \pm 0.0054$, $w_0 = -0.817 \pm 0.057$, $w_a = -0.666 \pm 0.235$, $q_0 = -0.342 \pm 0.063$ ($2.81\sigma$ vs. $\Lambda$CDM, $P(q_0>0)=0.000$), reproducing Popovic+25 (`w0 = -0.803 ± 0.054, wa = -0.72 ± 0.21`).
     - **Direct per-SN in-sample DES-Dovekie standardization (no CSFH/DTD model added):** Fitting $\gamma_{\rm SF}$ or $\gamma_{{\rm low}\text{-}x_1,{\rm Q}}$ directly per supernova inside the $1820\times 1820$ likelihood improves $\chi^2$ by $\Delta\chi^2 = 12.54\text{–}15.86$ (`3.54σ–3.98σ`) yet shifts joint $(w_0, w_a)$ by only **$\Delta w_0 = +0.005$ (`+0.0050` to `+0.0055` MAP; `+0.004` to `+0.005` in matched 16,000-step 6-parameter MCMC, $\hat{R}\le 1.007$) and $\Delta w_a = -0.015\text{ to }-0.018$ MAP (`-0.011` to `-0.019` MCMC)** ($\Delta q_0 = +0.006$ MAP / `+0.004` to `+0.005` MCMC, `<0.10σ`, $2.90\text{–}2.91\sigma$ vs. $\Lambda$CDM)—and extended simultaneous 4-cell (`+0.0063, -0.0178`), redshift-evolving `SF(z)` (`+0.0070, -0.0182`), and `STATONLY` (`+0.0006, +0.0057`) fits all remain similarly tiny—because survey selection keeps the DES-Dovekie host-sSFR and low-$x_1$ quiescent fractions nearly flat across redshift. Thus, the in-sample DES-Dovekie fit itself is compatible with a near-negligible dark-energy shift.
     - **Conditional on adding a CSFH$\times$DTD model-derived $\Delta\mu_{\rm age}(z)$ curve on top of the published BBC-standardized distances**, the empirically constrained scenarios (`S3_x10` / `S3` / `S2` / `S3_deconv` / `S2b` / `S3b`) shift DES-Dovekie by **$\Delta\Omega_m = +0.0020 \text{ to } +0.0082$, $\Delta w_0 = +0.016 \text{ to } +0.078$ (`+0.027` to `+0.078` at $x_1 = -0.5$), $\Delta w_a = -0.038 \text{ to } -0.197$ (`-0.061` to `-0.197` at $x_1 = -0.5$), and $\Delta q_0 = +0.019 \text{ to } +0.089$** (raising $\Lambda$CDM tension from `2.81σ` to `3.13σ–4.31σ` while keeping cosmic acceleration firmly intact at $q_0 \in [-0.323, -0.253], P(q_0>0)=0.000$). Nuisance-marginalized MCMC (`des_linear_marg`, `des_step_marg`, `des_step_x10_marg`) inflates error bars by only `~2–5%`.
     - **Pantheon+ conditional model-derived shifts closely track DES-Dovekie:** `S0` ($w_0 = -0.850 \pm 0.057$, $w_a = -0.543 \pm 0.222$, $q_0 = -0.378 \pm 0.063$, `2.25σ`) shifts by **$\Delta w_0 = +0.016 \text{ to } +0.072$ (`+0.022` to `+0.072` at $x_1 = -0.5$), $\Delta w_a = -0.038 \text{ to } -0.187$ (`-0.053` to `-0.187` at $x_1 = -0.5$), $\Delta q_0 = +0.018 \text{ to } +0.083$** (`2.51σ–3.61σ`, $P(q_0>0)=0.000$).
     - **Even at the hard cosmic-SPAD variance ceiling (`S4_var_ceiling`)**, both datasets remain accelerating: DES-Dovekie gives $q_0 = -0.135 \pm 0.062$ ($P(q_0>0)=0.018$, $6.46\sigma$ vs. $\Lambda$CDM) and Pantheon+ gives $q_0 = -0.182 \pm 0.063$ ($P(q_0>0)=0.002$, $5.57\sigma$). Only the empirically ruled-out `S5_Son25_ref` benchmark reaches deceleration ($q_0 = +0.118 \pm 0.064, P(q_0>0)=0.971$ DES; $q_0 = +0.060 \pm 0.063, P(q_0>0)=0.830$ Pantheon+), validating that our likelihood reproduces the Son+25 / Sah+26 (`arXiv:2606.09650`) shift when fed their unattenuated bias curve.

---

## 2. Offline Datasets, Standardization Baselines, and Reproduction CLI

### 2.1 Exact Offline Data Inventory (`data/`, 18.85 MB total)

All analyses run 100% offline with zero network calls from the verified public tables packaged in `data/`. In addition, `fetch_covariances.py` is packaged alongside the data so anyone can independently re-download, convert, and SHA-256 verify `data/DES_STAT+SYS.npz` (`6,244,951` bytes), `data/DES_STATONLY.npz` (`19,366` bytes), `data/PantheonPlus_STAT+SYS.npz` (`10,493,938` bytes), and `data/PantheonPlus_STATONLY.npz` (`40,362` bytes) directly from the pinned official `des-science/DES-SN5YR` (commit `c9a4fcafc4cbd19bd750dee47fc76194a45c181f`) and `PantheonPlusSH0ES/DataRelease` (commit `82af1443540fa9e046c317545c9b93cbbad573f8`) repositories.

| Dataset | Packaged Files | Exact Sample & Cuts | Audit Checks |
|---|---|---|---|
| **DES-Dovekie** (Popovic+25, `2511.07517`; GitHub `des-science/DES-SN5YR`) | `DES-Dovekie_HD.csv`, `DES-Dovekie_Metadata.csv`, `DES_STAT+SYS.npz`, `DES_STATONLY.npz` | $N=1{,}820$ SNe Ia ($0.0251 \le z_{\rm HD} \le 1.1442$, median $0.4793$); merged strictly on `["CID", "IDSURVEY"]` (`validate="one_to_one"`, correcting different row ordering between HD and Metadata files) | 1,820 unique CIDs; 0 NaNs; 0 `-9` or `7.0` sentinels (`HOST_LOGMASS` $\in [6.908, 11.898]$, `HOST_LOGsSFR` $\in [-21.38, -7.40]$, `PROBIA_BEAMS` $\in [0, 1]$); `STAT+SYS.npz` SHA-256 `ffd3124b...` |
| **Pantheon+** (Brout+22, `2202.04077`; GitHub `PantheonPlusSH0ES/DataRelease`) | `Pantheon+SH0ES.dat`, `PantheonPlus_STAT+SYS.npz`, `PantheonPlus_STATONLY.npz` | $N=1{,}701$ total rows; $N=1{,}590$ Hubble-flow rows ($z_{\rm HD}>0.01$) for full-covariance cosmology; deduplicated to $1{,}473$ unique CIDs ($954$ blue $c<0$) for i.i.d. scatter & EIV cross-matches | Float64 upper-triangular `.npz` converted by `fetch_covariances.py` and verified against raw ASCII `.cov` (symmetric to $\max\lvert C - C^\top \rvert = 3.00\times 10^{-8}$, raw `STAT+SYS.cov` SHA-256 `abf806d9...`); 11 Pantheon+ `HOST_LOGMASS == 7.0` missing-mass placeholders flagged & excluded from EIV mass controls |
| **Gupta+11** (`1107.6003`; VizieR CfA `J/ApJ/740/92/table2`) | `gupta2011_table2.csv` | 206 SDSS hosts; $N=165$ matched uniquely to Pantheon+ (`IDSURVEY=1`, $z_{\rm HD} \in [0.082, 0.374]$); $N=66$ in narrow-$z$ ($z_{\rm HD}\le 0.20$) | Mass-weighted global `Age` $\in [1.70, 11.34]\text{ Gyr}$, symmetric $\sigma_{\rm Age} = \frac{1}{2}(B_{\rm Age}-b_{\rm Age})$; sentinel-free co-measured `M` $\in [8.59, 11.41]$ (0 NaNs) |
| **Rose+19** (`1902.01433`; VizieR CfA `J/ApJ/874/32/table1,table7`) | `rose2019_t1.csv`, `rose2019_t4.csv` | 103 SDSS hosts; $N=66$ matched uniquely to Pantheon+ (`IDSURVEY=1`, $z_{\rm HD} \in [0.067, 0.197]$), of which $N=35$ are non-overlapping with Gupta+11 | **Unit audit:** VizieR columns `logAg` ($\in [1.2, 10.7]$) and `logAl` ($\in [1.6, 9.7]$) store **linear Gyr** (matching Rose+19 Table 7 and Gupta+11 ages for shared SNe, e.g. `SNID 1371`: `6.76` vs. `8.1 ± 1.3 Gyr`); co-measured `logM` $\in [7.5, 11.4]$ (0 NaNs; Pantheon+ `HOST_LOGMASS` $\in [8.54, 11.50]$ with 0 sentinels) |
| **Rigault+20** (`1806.03849`; VizieR CfA `J/A+A/644/A176/table2`) | `rigault2020_table2.csv` | $N=141$ SNfactory SNe Ia ($77$ blue $c<0$, $64$ red $c\ge 0$), local H$\alpha$-based probability of young environment `PY` (`0–100%`), global `logMG`, Tripp residual `DBmagcorr` | 141 unique SNe, 0 NaNs; serves as un-bias-corrected local-sSFR upper envelope |
| **DESI DR2 BAO** (Abdul Karim+25, `2503.14738`) & **Planck 2018 CMB** (Chen, Huang & Wang 2019, `1808.05724`) | Encoded directly in `run_analysis.py` | DESI DR2 Table 4: BGS $D_V/r_d$ ($z=0.295$) + 6 correlated $(D_M/r_d, D_H/r_d, r_{MH})$ bins ($z=0.510\text{–}2.330$); Planck 2018 `TT,TE,EE+lowE` compressed $(R, l_A, \Omega_b h^2)$ mean & exact Appendix A $3\times 3$ inverse covariance | Baseline joint fits match Popovic+25 (`2511.07517`) and Brout+22 (`2202.04077`) |

### 2.2 Reproduction Command (Deterministic, 1 CPU Thread, ~9.8 min)

Run from inside the submission folder:

```bash
# Optional: re-download and SHA-256 verify STAT+SYS (add --all for STATONLY) covariance matrices from official GitHub releases
python3 fetch_covariances.py --force

# Full offline deterministic analysis and figure generation
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 run_analysis.py --outdir results && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 make_figures.py --results-dir results --fig-dir .
```

All RNG streams (`np.random.default_rng(...)` and `sampler._random = np.random.RandomState(seed)` inside `emcee`) are deterministically seeded, producing bit-exact JSON (`results/summary.json`), plain-text tables (`results/tables.txt`), and diagnostic figures (`fig1_empirical_4cell_and_variance_bound.png`, `fig2_dmu_and_cosmology_shifts.png`) in `~590 s` (`9.8 min`) on 1 CPU thread (`<1 GB` RAM), with zero `emcee` autocorrelation warnings.

### 2.3 Limiting-Case & Literature Benchmark Validations

Before drawing new inferences, every component was validated against published baselines and analytical/quadrature references:
1. **DES-Dovekie flat $\Lambda$CDM SN-only:** $\Omega_m = 0.3303 \pm 0.0153$ ($\chi^2 = 1631.42 / 1818\text{ dof}$), matching Popovic et al. (2025, `2511.07517`: $\Omega_m = 0.330 \pm 0.015$).
2. **Pantheon+ flat $\Lambda$CDM SN-only ($z_{\rm HD}>0.01$):** $\Omega_m = 0.3316 \pm 0.0182$ ($\chi^2 = 1402.92$), matching Brout et al. (2022, `2202.04077`: $\Omega_m = 0.334 \pm 0.018$).
3. **DES-Dovekie + DESI DR2 + Planck 2018 flat $w_0w_a$CDM baseline (`S0`):** $w_0 = -0.817 \pm 0.057, w_a = -0.666 \pm 0.235$ ($2.81\sigma$ vs. $\Lambda$CDM), matching Popovic+25 ($w_0 = -0.803 \pm 0.054, w_a = -0.72 \pm 0.21$).
4. **Cosmic SPAD medians at $z=0$:** `MD14+M26` gives `3.13 Gyr` (Murakami+26 `2604.16597` §V.3: `3.1 Gyr`), `B13+M26` gives `3.85 Gyr` (Murakami+26: `3.8 Gyr`), and `B13+C14` gives `6.69 Gyr` (Murakami+26/Son+25: `~6.5 Gyr`). Direct check of our $N_\tau=4{,}000$ log-grid trapezoid rule against adaptive `scipy.integrate.quad` (`MD14+M26` at $z=0$) gives `4.35015996` vs. `4.35016040 Gyr` (absolute error `4.42e-7 Gyr`).
5. **First-principles Pantheon+ SALT2+vpec+lensing error propagation:** Reproduces Pantheon+ catalog raw error median (`0.1115` vs. `0.1117 mag`).
6. **Son+25 / Sah+26 uncorrected benchmark (`S5_Son25_ref`):** Propagating `0.030 mag/Gyr × dMed(B13+C14)` through our likelihood recovers $q_0 = +0.118 \pm 0.064$ ($P(q_0>0)=0.971$, `11.15σ` vs. $\Lambda$CDM) on DES-Dovekie and $q_0 = +0.060 \pm 0.063$ ($P(q_0>0)=0.830$, `9.81σ`) on Pantheon+, matching Son et al. (2025, `2510.13121`) and Sah, Rameez & Sarkar (2026, `2606.09650`).
7. **Vectorized vs. scalar likelihood and Chebyshev projection self-tests:** In-script assertions verify `max|chi2_batch - chi2_scalar| < 1e-10` for both SN and BAO+CMB, and `K=24` Chebyshev projection matches direct $1820\times 1820$ matrix evaluation to `4.43e-11` across three extreme cosmologies.

---

## 3. Pillar 1: Empirical Residual Age/sSFR Dependence Controlling Mass, Dust, Stretch, and Selection

### 3.1 DES-Dovekie Full-Covariance GLS and Stretch ($x_1$) Stratification Tests

Let $\Delta\mu_i = \mu_{{\rm obs},i} - \mu_{\Lambda{\rm CDM}}(z_{{\rm HD},i}, z_{{\rm HEL},i}; \hat{\Omega}_m) - \hat{M}_0$ denote the DES-Dovekie baseline Hubble residuals ($N=1{,}820$, with positive $\Delta\mu$ meaning fainter after standardization). For any subset $S$ with design matrix $X_S$ and full sub-covariance $C_S$, the exact GLS estimator is $\hat{\beta} = (X_S^\top C_S^{-1} X_S)^{-1} X_S^\top C_S^{-1} \Delta\mu_S$ with covariance $(X_S^\top C_S^{-1} X_S)^{-1}$.

| DES-Dovekie Subset / Control (`STAT+SYS` unless noted) | $N_Q$ / $N_{\rm SF}$ | $\gamma_{\rm SF-Q}$ (mag) | Significance | Residual Mass Step $\gamma_M$ (mag) |
|---|---:|---:|---:|---:|
| Full sample (`STAT+SYS`, ctrl $M_*, z$) | 419 / 1401 | `+0.0307 ± 0.0089` | `+3.43σ` | `+0.0031 ± 0.0092` |
| Full sample (`STATONLY`, ctrl $M_*, z$) | 419 / 1401 | `+0.0362 ± 0.0084` | `+4.30σ` | `+0.0101 ± 0.0081` |
| $P_{\rm Ia} > 0.90$ (ctrl $M_*, z$) | 404 / 1291 | `+0.0309 ± 0.0090` | `+3.44σ` | `+0.0017 ± 0.0093` |
| $P_{\rm Ia} > 0.95$ (ctrl $M_*, z$) | 399 / 1275 | `+0.0307 ± 0.0090` | `+3.41σ` | `+0.0019 ± 0.0093` |
| Pure $P_{\rm Ia} > 0.99$ (ctrl $M_*, z$) | 392 / 1227 | `+0.0293 ± 0.0091` | `+3.22σ` | `-0.0002 ± 0.0094` |
| Spec low-$z$ (`IDSURVEY != 10`, ctrl $M_*, z$) | 62 / 135 | `+0.0222 ± 0.0181` | `+1.23σ` | `-0.0144 ± 0.0245` |
| DES phot $P_{\rm Ia} > 0.99$ (`IDSURVEY == 10`) | 330 / 1092 | `+0.0322 ± 0.0107` | `+3.01σ` | `+0.0021 ± 0.0110` |
| Fixed high mass $\log M_* \ge 10$ (all, ctrl $z$) | 395 / 831 | `+0.0317 ± 0.0094` | `+3.36σ` | — |
| Fixed high mass $\log M_* \ge 10, P_{\rm Ia}>0.99$ (ctrl $z$) | 369 / 737 | `+0.0305 ± 0.0096` | `+3.17σ` | — |
| Dust-free blue $c < 0, P_{\rm Ia} > 0.99$ (ctrl $M_*, z$) | 268 / 664 | `+0.0258 ± 0.0107` | `+2.40σ` | `-0.0156 ± 0.0121` |
| High-mass dust-free blue $c < 0, P_{\rm Ia} > 0.99$ | 253 / 390 | `+0.0250 ± 0.0114` | `+2.20σ` | — |
| High-mass ultra-blue $c < -0.03, P_{\rm Ia} > 0.99$ | 207 / 305 | `+0.0227 ± 0.0124` | `+1.82σ` | — |
| High-mass red $c \ge 0, P_{\rm Ia} > 0.99$ | 116 / 347 | `+0.0410 ± 0.0189` | `+2.17σ` | — |
| Broken-$(x_1, c)$ hinge control ($P_{\rm Ia} > 0.99$) | 392 / 1227 | `+0.0310 ± 0.0093` | `+3.35σ` | — |

The residual global sSFR step is stable across photometric purity cuts ($P_{\rm Ia}>0.90, 0.95, 0.99$), survives broken-stretch ($x_1 + 0.5 < 0$ slope `+0.0020 ± 0.0132`, ruling out a simple global stretch nonlinearity; cf. Ginolin et al. 2025a, `2406.02072`) and broken-color ($c>0$ slope `+0.261 ± 0.157`) controls, peaks cleanly across the standard green-valley split $\log{\rm sSFR} \in [-10.5, -10.0]$ (`+0.0307 ± 0.0089` at `-10.5`, `+0.0303 ± 0.0087` at `-10.0`, dropping to `+0.0053 ± 0.0115` at `-9.5`), and shows no significant decline with redshift: joint GLS gives $\gamma_{\rm SF}(z) = (+0.0273 \pm 0.0155) + (+0.0102 \pm 0.0326) z$, while high-mass redshift bins yield `+0.031 ± 0.020` ($z\in[0.02,0.20]$), `+0.020 ± 0.017` ($[0.20,0.45]$), `+0.054 ± 0.016` ($[0.45,0.70]$), and `+0.009 ± 0.025` ($[0.70,1.15]$).

To test whether this residual `SF - Q` step depends on SN stretch $x_1$ (as might be expected if it were restricted to the low-$x_1$ delayed-progenitor mode of Nicolas et al. 2021, `2005.09441`; Larison et al. 2024, `2306.01088`), we evaluate 4-cell $(x_1 < x_{\rm cut} \text{ vs. } \ge x_{\rm cut}) \times (\text{Q vs. SF})$ GLS decompositions across multiple $x_1$ thresholds, a disjoint 6-bin $x_1$ profile with an exact full-covariance heterogeneity test, and a continuous linear `SF × x1` interaction model:

| DES-Dovekie 4-Cell GLS (`STAT+SYS`) | `low-x1 Q` (mag) | `low-x1 SF` (mag) | `high-x1 Q` (mag) | `high-x1 SF` (mag) | `SF - Q (low-x1)` | `SF - Q (high-x1)` | Interaction |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pure $P_{\rm Ia}>0.99$, $x_1=-1.5$ | `-0.0090 ± 0.0163` (98) | `+0.0016 ± 0.0164` (106) | `-0.0268 ± 0.0090` (294) | `+0.0068 ± 0.0056` (1121) | `+0.0106 ± 0.0223` (`+0.47σ`) | `+0.0336 ± 0.0096` (`+3.51σ`) | `-0.0230 ± 0.0241` (`-0.95σ`) |
| **Pure $P_{\rm Ia}>0.99$, $x_1=-1.0$** | `-0.0229 ± 0.0125` (158) | `+0.0058 ± 0.0115` (217) | `-0.0229 ± 0.0099` (234) | `+0.0067 ± 0.0057` (1010) | **`+0.0287 ± 0.0162` (`+1.78σ`)** | **`+0.0295 ± 0.0105` (`+2.80σ`)** | `-0.0008 ± 0.0190` (`-0.04σ`) |
| All ($N=1{,}820$), $x_1=-1.0$ | `-0.0226 ± 0.0124` (169) | `+0.0067 ± 0.0111` (272) | `-0.0216 ± 0.0098` (250) | `+0.0080 ± 0.0057` (1129) | `+0.0294 ± 0.0158` (`+1.86σ`) | `+0.0296 ± 0.0104` (`+2.86σ`) | `-0.0003 ± 0.0186` (`-0.01σ`) |
| Pure $P_{\rm Ia}>0.99$, $x_1=-0.5$ | `-0.0383 ± 0.0105` (219) | `+0.0062 ± 0.0088` (382) | `-0.0047 ± 0.0114` (173) | `+0.0068 ± 0.0061` (845) | `+0.0445 ± 0.0129` (`+3.45σ`) | `+0.0115 ± 0.0120` (`+0.96σ`) | `+0.0330 ± 0.0173` (`+1.91σ`) |
| All ($N=1{,}820$), $x_1=-0.5$ | `-0.0366 ± 0.0104` (234) | `+0.0092 ± 0.0086` (458) | `-0.0051 ± 0.0112` (185) | `+0.0074 ± 0.0060` (943) | `+0.0458 ± 0.0127` (`+3.61σ`) | `+0.0125 ± 0.0118` (`+1.06σ`) | `+0.0333 ± 0.0170` (`+1.96σ`) |
| Pure $P_{\rm Ia}>0.99$, $x_1=0.0$ | `-0.0279 ± 0.0095` (274) | `+0.0116 ± 0.0071` (611) | `-0.0130 ± 0.0133` (118) | `+0.0021 ± 0.0068` (616) | `+0.0395 ± 0.0110` (`+3.58σ`) | `+0.0150 ± 0.0140` (`+1.07σ`) | `+0.0245 ± 0.0174` (`+1.40σ`) |
| Blue $c<0, P_{\rm Ia}>0.99$, $x_1=-1.0$ | `-0.0239 ± 0.0147` (107) | `+0.0164 ± 0.0140` (127) | `-0.0203 ± 0.0116` (161) | `+0.0065 ± 0.0071` (537) | `+0.0403 ± 0.0190` (`+2.12σ`) | `+0.0267 ± 0.0124` (`+2.15σ`) | `+0.0136 ± 0.0223` (`+0.61σ`) |
| Blue $c<0, P_{\rm Ia}>0.99$, $x_1=-0.5$ | `-0.0429 ± 0.0123` (151) | `+0.0083 ± 0.0107` (218) | `+0.0038 ± 0.0133` (117) | `+0.0085 ± 0.0076` (446) | `+0.0511 ± 0.0151` (`+3.39σ`) | `+0.0047 ± 0.0141` (`+0.33σ`) | `+0.0465 ± 0.0202` (`+2.30σ`) |
| High-mass $P_{\rm Ia}>0.99$, $x_1=-1.0$ | `-0.0208 ± 0.0128` (156) | `+0.0038 ± 0.0121` (187) | `-0.0248 ± 0.0105` (213) | `+0.0081 ± 0.0073` (550) | `+0.0246 ± 0.0166` (`+1.48σ`) | `+0.0329 ± 0.0118` (`+2.79σ`) | `-0.0083 ± 0.0201` (`-0.41σ`) |
| High-mass $P_{\rm Ia}>0.99$, $x_1=-0.5$ | `-0.0364 ± 0.0107` (216) | `+0.0027 ± 0.0094` (306) | `-0.0055 ± 0.0123` (153) | `+0.0109 ± 0.0080` (431) | `+0.0391 ± 0.0134` (`+2.91σ`) | `+0.0164 ± 0.0136` (`+1.21σ`) | `+0.0227 ± 0.0187` (`+1.22σ`) |

**Disjoint 6-Bin $x_1$ Profile and Continuous Interaction Test (`STAT+SYS`, Figure 1a):**

| Disjoint $x_1$ Bin ($P_{\rm Ia}>0.99$) | Quiescent Mean ($N_Q$) | Star-Forming Mean ($N_{\rm SF}$) | `SF - Q` (mag) | Significance |
|---|---:|---:|---:|---:|
| $x_1 \in [-4.0, -1.5)$ | `-0.0094 ± 0.0163` (98) | `+0.0011 ± 0.0164` (106) | `+0.0105 ± 0.0223` | `+0.47σ` |
| $x_1 \in [-1.5, -1.0)$ | `-0.0411 ± 0.0186` (60) | `+0.0098 ± 0.0154` (111) | `+0.0509 ± 0.0235` | `+2.16σ` |
| $x_1 \in [-1.0, -0.5)$ | `-0.0713 ± 0.0182` (61) | `+0.0086 ± 0.0124` (165) | `+0.0800 ± 0.0216` | `+3.70σ` |
| $x_1 \in [-0.5, +0.0)$ | `+0.0101 ± 0.0199` (55) | `+0.0184 ± 0.0105` (229) | `+0.0083 ± 0.0221` | `+0.38σ` |
| $x_1 \in [+0.0, +0.5)$ | `-0.0035 ± 0.0230` (38) | `+0.0081 ± 0.0102` (217) | `+0.0117 ± 0.0247` | `+0.47σ` |
| $x_1 \in [+0.5, +4.0)$ | `-0.0176 ± 0.0157` (80) | `-0.0016 ± 0.0082` (399) | `+0.0159 ± 0.0168` | `+0.95σ` |

Three clear conclusions follow from these tables and Figure 1a:
1. **No robust localization to fast-declining quiescent SNe:** Cutting at $x_1 = -1.0$ yields virtually identical `SF - Q` gaps below and above the cut (`+0.0287 ± 0.0162` vs. `+0.0295 ± 0.0105` mag for $P_{\rm Ia}>0.99$, interaction `-0.04σ`; `+0.0294 ± 0.0158` vs. `+0.0296 ± 0.0104` for all SNe, interaction `-0.01σ`), and the fastest-declining bin ($x_1 < -1.5$, $N_Q=98$) exhibits `SF - Q = +0.0105 ± 0.0223` mag (`+0.47σ`), smaller than the global step.
2. **Non-monotonic single-bin peak at $[-1.0, -0.5)$, consistent with a constant step overall:** The stronger low-$x_1$ contrast observed at $x_1 = -0.5$ (`+0.0445 ± 0.0129` vs. `+0.0115 ± 0.0120` mag) is driven primarily by a single intermediate bin ($-1.0 \le x_1 < -0.5$, `Q = -0.0713 ± 0.0182`, `SF - Q = +0.0800 ± 0.0216` mag). Across all 6 disjoint $x_1$ bins, the exact full-covariance heterogeneity test against a constant `SF - Q` step yields $\chi^2 = 9.24 / 5\text{ dof}$ ($p = 0.100$) for $P_{\rm Ia}>0.99$ ($\chi^2 = 8.72 / 5\text{ dof}$, $p = 0.121$ for all SNe; $\chi^2 = 10.91 / 5\text{ dof}$, $p = 0.053$ for dust-free blue $P_{\rm Ia}>0.99$).
3. **Null continuous linear `SF × x1` interaction:** Regressing $\Delta\mu$ on $(1, I_{\rm SF}, x_1, I_{\rm SF} x_1, I_{\rm HM}, z_{\rm HD})$ yields interaction slopes consistent with zero across every subset: `-0.0087 ± 0.0076` mag (`-1.15σ`) for all SNe, `-0.0089 ± 0.0077` (`-1.16σ`) for $P_{\rm Ia}>0.99$, `-0.0116 ± 0.0094` (`-1.23σ`) for blue $P_{\rm Ia}>0.99$, and `-0.0013 ± 0.0086` (`-0.15σ`) at fixed high mass. Accordingly, we do not claim that the residual step is localized to fast-declining quiescent SNe, and in §5–§6 we explicitly propagate the $x_1$-cut sensitivity (`x1 = -1.0` vs. `x1 = -0.5`) alongside a cut-free deconvolved high-mass two-population step.

### 3.2 Pantheon+ × Gupta+11 / Rose+19 Exact Full-Covariance Bayesian EIV & Rigault+20 Local `PY`

To account simultaneously for host-age measurement errors $\sigma_{x,i}$ (avoiding regression-dilution bias) and the full off-diagonal Pantheon+ `STAT+SYS` covariance $C_y$, we marginalize analytically over latent true host ages $x_i^{\rm true} \sim \mathcal{N}(X_{z,i}\gamma_x, \tau_x^2)$:
$$x_{{\rm obs},i} \mid \gamma_x, \tau_x \sim \mathcal{N}(X_{z,i}\gamma_x, \tau_x^2 + \sigma_{x,i}^2), \qquad y_{\rm obs} \mid x_{\rm obs} \sim \mathcal{N}\!\left(b\,m_{\rm post} + X_z \gamma_y,\; C_y + \mathrm{diag}\!\left[\sigma_{\rm int}^2 + b^2 v_{\rm post}\right]\right),$$
where $m_{{\rm post},i} = w_i x_{{\rm obs},i} + (1-w_i)(X_{z,i}\gamma_x)$, $v_{{\rm post},i} = \tau_x^2 \sigma_{x,i}^2/(\tau_x^2+\sigma_{x,i}^2)$, and $w_i = \tau_x^2/(\tau_x^2+\sigma_{x,i}^2)$, with Hessian uncertainties from exact second derivatives of the joint log-likelihood.

To prevent Pantheon+'s missing-host-mass placeholder (`HOST_LOGMASS == 7.0`, present in 11 of the 165 Gupta+11 hosts) from introducing artificial $-3\text{ dex}$ leverage in linear mass controls, we control for each catalog's own sentinel-free, co-measured host stellar mass (`M` for Gupta+11, `logM` for Rose+19; verified zero `7.0` sentinels via runtime assertion) alongside redshift, and report explicit Pantheon+ `HOST_LOGMASS != 7.0` sensitivity cross-checks:

| Cross-Matched Dataset (Unique CIDs, Mass Control) | $N$ | Raw Tripp EIV (mag/Gyr) | BBC+Mass EIV (mag/Gyr) | BBC+Mass EIV $\mid M_*, z$ (mag/Gyr) | Significance |
|---|---:|---:|---:|---:|---:|
| Pantheon+ × Gupta+11 (all global, ctrl G11 `M`) | 165 | `-0.0169 ± 0.0076` | `-0.0053 ± 0.0069` | **`+0.0097 ± 0.0129`** | `+0.75σ` |
| Sensitivity: Gupta+11 (ctrl P+ `HOST_LOGMASS != 7.0`) | 154 | `-0.0149 ± 0.0080` | `-0.0026 ± 0.0071` | `+0.0016 ± 0.0097` | `+0.16σ` |
| Pantheon+ × Gupta+11 narrow-$z$ ($z_{\rm HD}\le 0.20$, ctrl `M`) | 66 | `-0.0250 ± 0.0106` | `-0.0124 ± 0.0104` | **`+0.0242 ± 0.0185`** | `+1.31σ` |
| Pantheon+ × Gupta+11 blue ($c<0$, ctrl `M`) | 106 | `-0.0258 ± 0.0115` | `-0.0174 ± 0.0097` | `-0.0009 ± 0.0198` | `-0.05σ` |
| Pantheon+ × Gupta+11 red ($c\ge 0$, ctrl `M`) | 59 | `-0.0120 ± 0.0123` | `+0.0067 ± 0.0097` | `+0.0193 ± 0.0169` | `+1.15σ` |
| Pantheon+ × Rose+19 global (all, ctrl R19 `logM`) | 66 | `-0.0263 ± 0.0106` | `-0.0127 ± 0.0111` | `-0.0165 ± 0.0129` | `-1.28σ` |
| Sensitivity: Rose+19 global (ctrl P+ `HOST_LOGMASS`) | 66 | `-0.0263 ± 0.0106` | `-0.0127 ± 0.0111` | `-0.0136 ± 0.0137` | `-1.00σ` |
| Pantheon+ × Rose+19 global (non-overlapping, ctrl `logM`) | 35 | `-0.0055 ± 0.0137` | `+0.0053 ± 0.0141` | **`-0.0001 ± 0.0206`** | `-0.01σ` |
| Sensitivity: Rose+19 non-overlapping (ctrl P+ `HOST_LOGMASS`) | 35 | `-0.0055 ± 0.0137` | `+0.0053 ± 0.0141` | `-0.0065 ± 0.0154` | `-0.42σ` |
| **Combined Non-Overlapping Global (G11+R19, inv-var)** | **200** | — | — | **`+0.0069 ± 0.0109`** | **`+0.64σ`** |
| **Joint $200\times 200$ Full-Cov Global (G11+R19, cat offset)** | **200** | — | — | **`+0.0060 ± 0.0108`** | **`+0.56σ`** |
| Pantheon+ × Rose+19 local (`logAl`, ctrl `logM`) | 66 | `-0.0350 ± 0.0157` | `-0.0226 ± 0.0163` | `-0.0254 ± 0.0170` | `-1.49σ` |

This side-by-side raw-vs-BBC comparison explains the apparent conflict between Chung et al. (2025, `2411.05299`) / Son et al. (2025, `2510.13121`) / Park et al. (2026, `2605.12596`) and Wiseman et al. (2026, `2601.13785`): prior to Pantheon+ dust+mass BBC corrections (`EIV_RAW`), Gupta+11 narrow-$z$ and Rose+19 global indeed show $-0.025$ to $-0.026\text{ mag/Gyr}$ (`~2.3–2.5σ`), matching Chung+25's uncorrected slope. Once Pantheon+ dust+mass BBC corrections are applied and sentinel-free host mass and redshift are controlled, the combined non-overlapping global host-age slope vanishes (`+0.0069 ± 0.0109 mag/Gyr`, `+0.64σ`, confirmed by a simultaneous $200\times 200$ full-covariance EIV fit accounting for shared Pantheon+ calibration covariance at `+0.0060 ± 0.0108 mag/Gyr`, `+0.56σ`), and Gupta+11 narrow-$z$ moves from `-0.0250` to `+0.0242 ± 0.0185 mag/Gyr` (`+1.31σ`).

Finally, on the un-bias-corrected SNfactory sample (Rigault+20, `N=141`), local H$\alpha$ probability of a young environment `PY` yields:
- All ($N=141$): `PY only = +0.1277 ± 0.0256`, **`PY | M_* = +0.0989 ± 0.0307` (`+3.23σ`)**, `M_* | PY = -0.0457 ± 0.0270`.
- Dust-free blue ($c<0, N=77$): `PY only = +0.1114 ± 0.0302`, **`PY | M_* = +0.1039 ± 0.0354` (`+2.94σ`)**, while the mass step vanishes (`M_* | PY = -0.0129 ± 0.0311`).
- Red ($c\ge 0, N=64$): `PY | M_* = +0.0870 ± 0.0541` (`+1.61σ`), `M_* | PY = -0.0849 ± 0.0484`.
Because Rigault+20 uses raw Tripp standardization without dust-$R_V$ BBC corrections and uses local H$\alpha$ tracers that sharpen young-vs-old separation relative to global host sSFR, we adopt `PY | M_* = +0.1039 ± 0.0354` mag in blue SNe as a conservative local-sSFR upper envelope (`S3b_local_env`).

---

## 4. Pillar 2: Separating Host Age from Progenitor Age & Law-of-Total-Variance Bound

### 4.1 Cosmic CSFH $\otimes$ DTD Evolution (18-Model Grid)

At observation redshift $z$ (cosmic time $t(z)$), the cosmic supernova progenitor age distribution (SPAD) for delay time $\tau \in [t_{\min}, t(z)]$ is
$$P(\tau \mid z) \propto \Psi_{\rm CSFH}\!\big(z_{\rm birth}[t(z)-\tau]\big)\,\Phi_{\rm DTD}(\tau),$$
integrated strictly on the smooth support $[t_{\min}, t(z)]$ with $N_\tau = 4{,}000$ log-spaced nodes (verified against `scipy.integrate.quad` to `4.42e-7 Gyr`). Across 3 CSFHs—Madau & Dickinson (2014, `1403.0007`), Behroozi et al. (2013, `1207.6105`), and a steeper low-$z$ `Steep_TITAN` profile mimicking Murakami+26's TITAN host demographics—and 6 DTDs spanning Wiseman+26 (`2601.13785`), Murakami+26 (`2604.16597`), Childress, Wolf & Zahid (2014, `1409.2951`) / Son+25 (`2510.13121`), and power-law brackets:

| CSFH | DTD $(t_{\min}/\text{Gyr}, \beta)$ | $\langle\tau\rangle_{z=0}$ (Gyr) | $\mathrm{Med}(\tau)_{z=0}$ (Gyr) | $\sigma_{\rm tot,0}$ (Gyr) | $f_p(<1\text{ Gyr})_{z=0}$ | $\Delta\langle\tau\rangle_{0\to 1}$ ($\Lambda$CDM / DESI) | $\Delta\mathrm{Med}_{0\to 1}$ (Gyr) | $\Delta f_p(<1\text{ Gyr})_{0\to 1}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `MD14` | `W26` (0.04, -1.13) | 3.97 | 2.27 | 4.01 | 0.401 | 3.10 / 3.08 | 1.89 | +0.298 |
| **`MD14`** | **`M26` (0.04, -1.07)** | **4.35** | **3.13** | **4.06** | **0.354** | **3.41 / 3.38** | **2.68** | **+0.314** |
| `MD14` | `PL` (0.04, -1.00) | 4.78 | 4.14 | 4.08 | 0.303 | 3.75 / 3.72 | 3.59 | +0.328 |
| `MD14` | `PL` (0.10, -1.07) | 4.85 | 4.22 | 4.00 | 0.278 | 3.69 / 3.67 | 3.50 | +0.309 |
| `MD14` | `PL` (0.04, -1.20) | 3.52 | 1.43 | 3.92 | 0.458 | 2.74 / 2.72 | 1.12 | +0.274 |
| `MD14` | `C14/S25` (0.30, -1.00) | 5.83 | 5.98 | 3.79 | 0.146 | 4.24 / 4.21 | 4.70 | +0.260 |
| `B13` | `M26` (0.04, -1.07) | 4.66 | 3.85 | 4.13 | 0.334 | 3.73 / 3.71 | 3.39 | +0.332 |
| `B13` | `C14/S25` (0.30, -1.00) | 6.14 | 6.69 | 3.77 | 0.134 | 4.59 / 4.55 | 5.43 | +0.276 |
| `Steep_TITAN` | `M26` (0.04, -1.07) | 2.80 | 1.21 | 3.20 | 0.472 | 2.17 / 2.15 | 0.92 | +0.316 |

Two structural insights emerge immediately: (1) background cosmology (`Planck ΛCDM` $t_0=13.78\text{ Gyr}$ vs. `DESI w0waCDM` $t_0=13.66\text{ Gyr}$) shifts $\Delta\langle\tau\rangle_{0\to 1}$ by `<1%`; and (2) while $\Delta\mathrm{Med}(\tau)_{0\to 1}$ varies by $14\times$ (`0.39` to `5.43 Gyr`) across models because medians jump sharply across skewed power-law tails, both $\Delta\langle\tau\rangle_{0\to 1}$ (the exact quantity governing mean luminosity under any linear age law) and $\Delta f_p(<1\text{ Gyr})_{0\to 1}$ (`+0.260` to `+0.346` across **all 18** models!) are remarkably stable.

### 4.2 Galaxy SFH $\otimes$ DTD Ensemble and Law-of-Total-Variance Falsification of Chung+26 §3

Individual galaxies host stars of many ages, so a host's mass-weighted stellar age $t_{{\rm MWA},g}$ differs fundamentally from the SN Ia progenitor delay time $t_{\rm prog}$ drawn from $P(\tau \mid g) \propto \psi_g(\tau)\Phi_{\rm DTD}(\tau)$ weighted by SN rate $R_g \propto \int \psi_g(\tau)\Phi_{\rm DTD}(\tau)\,d\tau$. To model this host-to-progenitor mapping explicitly, we generate an $N_{\rm gal}=4{,}000$ galaxy ensemble (both smooth delayed-$\tau$ + quenched SFHs and bursty SFHs with $\sigma_{\ln{\rm burst}}=0.5$ over the last $0.3\text{ Gyr}$) calibrated to the local stellar mass function and quiescent fraction transition at $\log M_* \approx 9.9$, with exact knot placement at $\tau \in \{0.04, 0.10, 0.50, 1.00, 2.00\}\text{ Gyr}$.

By the **Law of Total Variance**, for any linear progenitor-age luminosity dependence $\Delta\mu_{\rm prog} = s_{\rm prog} t_{\rm prog}$ independent of other intrinsic dispersion sources ($\sigma_{\rm other}^2 \ge 0$), the observed intrinsic Hubble-residual variance satisfies:
$$\sigma_{\rm int}^2 = \sigma_{\rm other}^2 + s_{\rm prog}^2\,\mathrm{Var}(t_{\rm prog}) = \sigma_{\rm other}^2 + s_{\rm prog}^2\Big(\underbrace{\mathbb{E}_g\big[\mathrm{Var}(t_{\rm prog}\mid g)\big]}_{\sigma_{\rm within}^2} + \underbrace{\mathrm{Var}_g\big(\mathbb{E}[t_{\rm prog}\mid g]\big)}_{\sigma_{\rm between}^2}\Big).$$
Hence, for any linear progenitor-age trend (independent of the host-galaxy mapping), $|s_{\rm prog}| \le \sigma_{\rm int}/\sigma_{\rm tot}$—and even if host-galaxy regression completely removed all between-host variance, $|s_{\rm prog}| \le \sigma_{\rm int}/\sigma_{\rm within}$ remains irreducible!

Measuring $\sigma_{\rm int}$ via 4$\sigma$-clipped MLE (with 500-draw bootstrap 95% upper confidence limit and unclipped cross-check) using first-principles SALT2/SALT3 + $v_{\rm pec}$ + $0.055\,z_{\rm HD}$ weak-lensing error propagation on deduplicated unique physical SNe yields:
- **Pantheon+ raw blue ($c<0$, $N=954$, 947 clipped)**: `sig_int = 0.0798 mag`, **95% UCL = `0.0885 mag`** (unclipped `0.0834 mag`; low-$z$ $z<0.15$ blue `0.0797 mag`, UCL `0.0929`).
- **Pantheon+ raw all ($N=1{,}473$, 1,464 clipped)**: `sig_int = 0.1052 mag`, 95% UCL = `0.1134 mag` (unclipped `0.1072 mag`).
- **Pantheon+ BBC-corrected blue ($c<0$, $N=954$)**: `sig_int = 0.0672 mag`, 95% UCL = `0.0767 mag`.
- **DES-Dovekie $P_{\rm Ia}>0.99$ blue ($c<0$, $N=932$)**: `sig_int = 0.0823 mag`, 95% UCL = `0.0899 mag` (all $P_{\rm Ia}>0.99$: `0.0984 mag`, UCL `0.1046`).

Using the conservative **raw** (pre-BBC) deduplicated blue-SN 95% UCL (`0.0885 mag`, which avoids any possibility that BBC already removed part of the age scatter while minimizing dust-scatter contamination) yields the following model-by-model variance ceilings and Chung+26 §3 tests (`N_gal = 4,000`, smooth; bursty `M26` agrees to `<1%`: `dE_HM = 5.23 Gyr`, `sig_within = 2.30 Gyr`, `K_all = 1.32`):

| DTD Model (Galaxy SFH$\otimes$DTD, $z=0.05$) | $\langle t_{\rm prog}\rangle$ / Med (Gyr) | $\Delta\mathbb{E}[t_{\rm prog}]_{\rm HM}$ (Gyr) | $\sigma_{\rm within}$ / $\sigma_{\rm tot}$ (Gyr) | $K_{\rm all}$ | $s_{\max}^{\rm within}$ (mag/Gyr) | $s_{\max}^{\rm cosmic}$ (mag/Gyr) | Chung+26 ($\lvert s\rvert=0.12$): $\sigma_{\rm HR,within}$ (mag) | Chung+26 ($\lvert s\rvert=0.12$): pred. $\Delta{\rm HR}_{\rm HM}$ (mag) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `W26` (0.04, -1.13) | 2.78 / 1.42 | 5.25 | 2.26 / 2.98 | 1.31 | `0.0392` | `0.0221` | **0.271** (`3.1×` UCL) | **0.630** (`62σ` vs DES) |
| **`M26` (0.04, -1.07)** | **3.04 / 1.89** | **5.24** | **2.29 / 3.04** | **1.32** | **`0.0386`** | **`0.0218`** | **0.275** (`3.1×` UCL) | **0.628** (`62σ` vs DES) |
| `PL` (0.04, -1.00) | 3.35 / 2.49 | 5.18 | 2.32 / 3.09 | 1.32 | `0.0382` | `0.0217` | **0.278** (`3.1×` UCL) | **0.621** (`61σ` vs DES) |
| `PL` (0.10, -1.07) | 3.44 / 2.64 | 5.04 | 2.28 / 3.02 | 1.29 | `0.0389` | `0.0221` | **0.273** (`3.1×` UCL) | **0.605** (`60σ` vs DES) |
| `PL` (0.04, -1.20) | 2.47 / 0.97 | 5.22 | 2.20 / 2.89 | 1.29 | `0.0403` | `0.0226` | **0.264** (`3.0×` UCL) | **0.627** (`62σ` vs DES) |
| `C14/S25` (0.30, -1.00) | 4.22 / 3.93 | 4.59 | 2.19 / 2.92 | 1.21 | `0.0404` | `0.0233` | **0.263** (`3.0×` UCL) | **0.551** (`54σ` vs DES) |

Even using the full un-cut all-color Pantheon+ 95% UCL (`0.1134 mag`), cosmic-SPAD total scatter bounds $|s_{\rm prog}| \le 0.028\text{ mag/Gyr}$, and within-host scatter alone bounds $|s_{\rm prog}| \le 0.050\text{ mag/Gyr}$. Thus, Chung et al. (2026, `2605.21586`, §3)'s proposed $4\times$-steepened linear slope ($|s_{\rm prog}| \approx 0.10\text{–}0.12\text{ mag/Gyr}$) is strongly ruled out on two independent empirical grounds (Figure 1b): (1) it overpredicts observed blue-SN intrinsic scatter by $>3\times$ in amplitude ($>9\text{–}25\times$ in variance), and (2) it overpredicts the fixed high-mass SF$-$Q Hubble-residual step in DES-Dovekie (`+0.0305 ± 0.0096 mag`) by a factor of `13–20×` (`>35σ` even under TITAN's smaller `3.30 Gyr` Q$-$SF gap, which predicts `0.396 mag`). Note also why our calibrated ensemble yields $K_{\rm all} = 1.21\text{–}1.32 > 1$ across all hosts (while $K_{\rm SF} = 0.43\text{–}0.67 < 1$ within SF hosts alone): quenched galaxies have old mass-weighted ages AND zero prompt SNe ($E[t_{\rm prog}\mid{\rm Q}] \approx 4.9\text{ Gyr}$), whereas SF hosts have moderate $t_{\rm MWA}$ ($\sim 4\text{–}6\text{ Gyr}$) but much younger DTD-weighted progenitors ($E[t_{\rm prog}\mid{\rm SF}] \approx 1.9\text{ Gyr}$), so regressing across a mixed SF+Q host sample *amplifies* the slope per Gyr of $t_{\rm MWA}$ rather than attenuating it by $4\times$.

![DES-Dovekie SF-Q step vs. stretch x1 and Law-of-Total-Variance bound](fig1_empirical_4cell_and_variance_bound.png)
*Figure 1: (a) DES-Dovekie full-covariance `STAT+SYS` disjoint 6-bin $x_1$ profile of `SF - Q` Hubble residuals ($P_{\rm Ia}>0.99$ and dust-free blue $c<0$), compared with the global step (`+0.0293 ± 0.0091 mag`). The $x_1 = -0.5$ contrast is driven by the single $[-1.0, -0.5)$ bin, whereas a cut at $x_1 = -1.0$ gives equal gaps (`+0.029` vs. `+0.030 mag`), the 6-bin heterogeneity test is consistent with a constant step ($p = 0.10$), and the continuous `SF × x1` interaction is `-1.16σ`. (b) Law-of-Total-Variance ceilings on linear progenitor-age slopes $|s_{\rm prog}|$ (independent of host-galaxy mapping) across all 6 DTDs compared against our empirically constrained residual slope and Chung+26 §3's $4\times$-steepened regime.*

---

## 5. Pillar 3: Model-Derived Residual Progenitor-Age Bias $\Delta\mu_{\rm age}(z)$

Mapping the Pillar 1 empirical constraints through the Pillar 2 host-to-progenitor relations (`M26` baseline: $\Delta\mathbb{E}[t_{\rm prog}]_{\rm HM} = 5.24\text{ Gyr}$, $K_{\rm all} = 1.32$, $\Delta f_{p,<1\,{\rm Gyr}}({\rm HM}) = 0.422$) yields:
- **Linear progenitor-age slope $s_{\rm prog}$:** DES-Dovekie high-mass $P_{\rm Ia}>0.99$ gives `s_prog = -0.0058 ± 0.0018 mag/Gyr` (high-mass blue: `-0.0048 ± 0.0022 mag/Gyr`); Pantheon+ combined global EIV gives `s_prog = +0.0053 ± 0.0083 mag/Gyr`. Inverse-variance weighting yields the joint linear constraint **`s_prog = -0.0053 ± 0.0018 mag/Gyr`**. Substituting TITAN DR1's smaller measured high-mass gap (`3.30 Gyr`, Murakami+26) gives **`-0.0092 ± 0.0029 mag/Gyr`** (`S2b_emp_linear_TITAN`).
- **Two-population prompt/delayed step $\Delta_{\rm PD}$ ($t_{\rm crit}=1\text{ Gyr}$) and $x_1$-cut sensitivity:** Because the DES-Dovekie 4-cell contrast depends on the $x_1$ threshold (§3.1), we report the full set of empirical step parameterizations explicitly:
  - At $x_1 < -1.0$ (`S3_emp_step_x10`, $P_{\rm Ia}>0.99$): **`Delta_PD = +0.0287 ± 0.0162 mag`** (`+0.0294 ± 0.0158` all SNe), yielding $\Delta\mu_{\rm age}(z=1) = \mathbf{+0.0090 \pm 0.0051\text{ mag}}$ (`+0.0092 ± 0.0050` all SNe).
  - At $x_1 < -0.5$ (`S3_emp_step`, $P_{\rm Ia}>0.99$): **`Delta_PD = +0.0445 ± 0.0129 mag`** (`+0.0395 ± 0.0110` at $x_1 < 0.0$), yielding $\Delta\mu_{\rm age}(z=1) = \mathbf{+0.0140 \pm 0.0040\text{ mag}}$ (`+0.0124 ± 0.0035` at $x_1 < 0.0$).
  - Cut-free deconvolved high-mass step (`S3_emp_step_deconv`): dividing the global fixed-high-mass `SF - Q` step (`+0.0305 ± 0.0096 mag`) by $\Delta f_{p,<1\,{\rm Gyr}}({\rm HM})=0.422$ yields **`Delta_PD = +0.0723 ± 0.0228 mag`**, giving $\Delta\mu_{\rm age}(z=1) = \mathbf{+0.0227 \pm 0.0072\text{ mag}}$.
  - Conservative local-sSFR upper envelope (`S3b_local_env`): Rigault+20's dust-free blue `PY|M` gives **`Delta_PD = +0.1039 ± 0.0354 mag`**, yielding $\Delta\mu_{\rm age}(z=1) = \mathbf{+0.0326 \pm 0.0111\text{ mag}}$.

Sign convention: delayed (older) progenitors are intrinsically brighter after standardization ($s_{\rm prog} < 0$, $\Delta_{\rm PD} > 0$), so high-$z$ SNe (with younger progenitors / higher prompt fraction) appear fainter by $+\Delta\mu_{\rm age}(z) > 0$ relative to $z=0$. Removing the bias therefore replaces $\mu_{{\rm obs},i} \to \mu_{{\rm obs},i} - \Delta\mu_{\rm age}(z_i)$ inside the exact cosmological likelihood.

| Scenario | Physical Prescription | $\Delta\mu(0.2)$ (mag) | $\Delta\mu(0.5)$ (mag) | $\Delta\mu(0.8)$ (mag) | $\Delta\mu(1.0)$ (mag) | $\Delta\mu(1.5)$ (mag) |
|---|---|---:|---:|---:|---:|---:|
| `S0_base` | Zero residual age bias (baseline) | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| **`S3_emp_step_x10`** | **2-pop step, $x_1<-1.0$ (`Delta_PD=+0.0287`, `MD14+M26`)** | `+0.0019 ± 0.0010` | `+0.0045 ± 0.0025` | `+0.0072 ± 0.0041` | **`+0.0090 ± 0.0051`** | `+0.0129 ± 0.0073` |
| **`S3_emp_step`** | **2-pop step, $x_1<-0.5$ (`Delta_PD=+0.0445`, `MD14+M26`)** | `+0.0029 ± 0.0008` | `+0.0070 ± 0.0020` | `+0.0112 ± 0.0032` | **`+0.0140 ± 0.0040`** | `+0.0201 ± 0.0058` |
| **`S2_emp_linear`** | **Joint linear (`s_prog=-0.0053`, `MD14+M26` mean)** | `+0.0071 ± 0.0024` | `+0.0132 ± 0.0045` | `+0.0166 ± 0.0056` | **`+0.0181 ± 0.0061`** | `+0.0201 ± 0.0068` |
| `S3_emp_step_deconv` | 2-pop step, cut-free deconvolved HM (`Delta_PD=+0.0723`) | `+0.0047 ± 0.0015` | `+0.0114 ± 0.0036` | `+0.0182 ± 0.0057` | `+0.0227 ± 0.0072` | `+0.0326 ± 0.0103` |
| `S2b_emp_linear_TITAN` | Linear w/ TITAN $\Delta t=3.30\text{ Gyr}$ (`s=-0.0092`) | `+0.0123 ± 0.0039` | `+0.0231 ± 0.0073` | `+0.0290 ± 0.0092` | `+0.0315 ± 0.0099` | `+0.0350 ± 0.0110` |
| `S3b_local_env` | Local-sSFR upper envelope (`R20 blue`, `Delta=+0.1039`) | `+0.0067 ± 0.0023` | `+0.0164 ± 0.0056` | `+0.0261 ± 0.0089` | `+0.0326 ± 0.0111` | `+0.0469 ± 0.0160` |
| `S4_var_ceiling` | Hard cosmic-SPAD 95% blue scatter ceiling ($\lvert s\rvert=0.0218$) | `+0.0291` | `+0.0544` | `+0.0684` | **`+0.0743`** | `+0.0825` |
| `S5_Son25_ref` | Uncorrected Son+25 benchmark (`0.030 × B13+C14 med`) | `+0.0646 ± 0.0086` | `+0.1215 ± 0.0162` | `+0.1511 ± 0.0201` | `+0.1622 ± 0.0216` | `+0.1753 ± 0.0234` |

**Full 18-Combination (3 CSFH $\times$ 6 DTD) Sensitivity Envelope at $z=1$:**
- Empirical two-population step at $x_1 = -1.0$ (`S3_emp_step_x10`): **`+0.0075` to `+0.0099` mag**.
- Empirical two-population step at $x_1 = -0.5$ (`S3_emp_step`): **`+0.0116` to `+0.0154` mag**.
- Empirical cut-free deconvolved high-mass step (`S3_emp_step_deconv`): **`+0.0170` to `+0.0448` mag** (largest for `C14` due to smaller $\Delta f_{p,<1\,{\rm Gyr}}({\rm HM})$). Varying the prompt/delayed split threshold $t_{\rm crit} \in \{0.5, 1.0, 2.0\}\text{ Gyr}$ under `MD14+M26` shifts `S3_emp_step_x10` across `+0.0070` to `+0.0113` mag and `S3_emp_step` across `+0.0108` to `+0.0175` mag, while leaving `S3_emp_step_deconv` nearly invariant (`+0.0223` to `+0.0233` mag) because $\Delta f_p(0\to 1)$ and $\Delta f_p({\rm HM})$ scale together.
- Empirical joint linear (`S2_emp_linear`): **`+0.0089` to `+0.0276` mag** (smallest for `Steep_TITAN + PL(0.04,-1.20)`, largest for `B13 + C14(0.30,-1.00)`).
- Hard cosmic-SPAD variance ceiling (`S4_var_ceiling`): **`+0.0502` to `+0.1077` mag** (never reaching Son+25's `+0.1622 mag` in any of the 18 combinations).

---

## 6. Pillar 4: Exact Full-Covariance Cosmological Likelihood Propagation

### 6.1 Exact Likelihood Construction

For both DES-Dovekie ($N=1{,}820$) and Pantheon+ ($N=1{,}590$), we analytically marginalize the absolute magnitude / $H_0$ nuisance offset $M$ over the full inverse covariance $C^{-1}$ (`STAT+SYS`, with `STATONLY` and $P_{\rm Ia}>0.99$ sensitivity checks). Because $\mu_{\rm th}(z; h=0.7) - 5\log_{10} z$ is analytic on $[0, z_{\max}]$, expanding it in $K=24$ Chebyshev polynomials centered by $\mu_{0,{\rm ref}} = 5\log_{10}(c/70)+25$ reduces each full $N\times N$ quadratic evaluation to a $24\times 24$ matrix operation with zero loss of accuracy (`max|Δχ²| = 4.43e-11` vs. direct $1820\times 1820$ matrix multiplication; `0.00` numerical approximation on any linear nuisance basis $b$ via exact precomputed bilinear forms).

For joint dark-energy inference (`flat w0waCDM`, parameters $\Omega_m, h, \Omega_b h^2, w_0, w_a$, with flat prior $w_0+w_a \le 0$ ensuring matter domination at recombination), we combine the full SN likelihood with:
- **DESI DR2 BAO** (Abdul Karim+25, `2503.14738` Table 4): all 7 redshift bins ($z=0.295\text{–}2.330$) using the CAMB-calibrated sound horizon $r_d$ of Aubourg et al. (2015, `1411.1074` Eq. 16, $\Omega_\nu h^2 = 0.00064$).
- **Planck 2018 CMB compressed distance priors** (Chen, Huang & Wang 2019, `1808.05724` Appendix A `TT,TE,EE+lowE`): $(R, l_A, \Omega_b h^2)$ with Hu & Sugiyama (1996) $z_*$ (as quoted in `1808.05724` §2) and exact Gauss-Legendre integration for $r_s(z_*)$ and $D_M(z_*)$ including radiation $\Omega_r = \Omega_m / (1 + z_{\rm eq})$. (Omitting $\Omega_r \sim 9\times 10^{-5}$ in SN distances at $z\le 2.26$ shifts $\mu(z=1)$ by $<3\times 10^{-5}\text{ mag}$, negligible relative to all uncertainties.)

Posterior sampling uses vectorized, bit-exact seeded `emcee` (`32` walkers, `6,400` steps, `1,600` burn-in, $N_{\rm prod}=4{,}800$ for the scenario grid and nuisance-marginalized chains; `16,000` steps, `4,000` burn-in for the direct per-SN DES-Dovekie comparison against a matched `16,000`-step `S0_base_16k` baseline so sub-`0.01` shifts have `<0.001` MC error; `max Rhat = 1.006–1.022`, `64–177` autocorrelation lengths across all 27 production chains, zero `<50*tau` warnings; verified at `10,000` steps / `122.9x tau` in §7). The $\Lambda$CDM tension $\sigma_{\Lambda{\rm CDM}}$ is converted from the exact 2-dof likelihood-ratio $\Delta\chi^2 = \chi^2_{\Lambda{\rm CDM}} - \chi^2_{\rm MAP}$, and present-day deceleration is $q_0 = \frac{1}{2}\Omega_m + \frac{1}{2}(1-\Omega_m)(1+3w_0)$.

### 6.2 Joint `flat w0waCDM` Results (`SN + DESI DR2 BAO + Planck 2018 CMB`)

We present the direct per-SN DES-Dovekie in-sample fits (no external CSFH/DTD model added) directly alongside the conditional model-derived $\Delta\mu_{\rm age}(z)$ scenarios:

| Dataset & Scenario | $\Omega_m$ ($\Delta\Omega_m$) | $w_0$ ($\Delta w_0$) | $w_a$ ($\Delta w_a$) | $q_0$ ($\Delta q_0$) | $P(q_0>0)$ | $\sigma$ vs. $\Lambda$CDM |
|---|---:|---:|---:|---:|---:|---:|
| **DES-Dovekie `S0_base`** (`6.4k`; `16k`: `-0.816, -0.670`) | `0.3136 ± 0.0054` (—) | `-0.817 ± 0.057` (—) | `-0.666 ± 0.235` (—) | `-0.342 ± 0.063` (—) | `0.000` | `2.81σ` |
| **DES direct per-SN `SF_step` (`16k` MCMC vs `S0_16k`; MAP `+0.0055, -0.0183`)** | `0.3139 ± 0.0055` (`+0.0002`) | `-0.811 ± 0.058` (`+0.005`) | `-0.688 ± 0.240` (`-0.019`) | `-0.335 ± 0.064` (`+0.005`) | `0.000` | `2.91σ` |
| **DES direct per-SN `low-x1 Q` (`16k` MCMC vs `S0_16k`; MAP `+0.0050, -0.0145`)** | `0.3141 ± 0.0054` (`+0.0003`) | `-0.812 ± 0.058` (`+0.004`) | `-0.680 ± 0.239` (`-0.011`) | `-0.336 ± 0.064` (`+0.004`) | `0.000` | `2.90σ` |
| **DES-Dovekie `S3_emp_step_x10`** (model $\Delta\mu(z)$, $x_1<-1.0$) | `0.3156 ± 0.0055` (`+0.0020`) | `-0.801 ± 0.058` (`+0.016`) | `-0.704 ± 0.239` (`-0.038`) | `-0.323 ± 0.064` (`+0.019`) | `0.000` | `3.13σ` |
| **DES-Dovekie `S3_emp_step`** (model $\Delta\mu(z)$, $x_1<-0.5$) | `0.3167 ± 0.0055` (`+0.0031`) | `-0.791 ± 0.057` (`+0.027`) | `-0.726 ± 0.236` (`-0.061`) | `-0.311 ± 0.063` (`+0.031`) | `0.000` | `3.31σ` |
| **DES-Dovekie `S2_emp_linear`** (model $\Delta\mu(z)$) | `0.3184 ± 0.0055` (`+0.0048`) | `-0.772 ± 0.059` (`+0.046`) | `-0.781 ± 0.243` (`-0.115`) | `-0.289 ± 0.064` (`+0.052`) | `0.000` | `3.65σ` |
| DES-Dovekie `S3_emp_step_deconv` (model $\Delta\mu(z)$, cut-free HM) | `0.3184 ± 0.0055` (`+0.0049`) | `-0.774 ± 0.056` (`+0.043`) | `-0.767 ± 0.233` (`-0.102`) | `-0.292 ± 0.061` (`+0.050`) | `0.000` | `3.63σ` |
| DES-Dovekie `S2b_emp_linear_TITAN` (model $\Delta\mu(z)$) | `0.3217 ± 0.0057` (`+0.0082`) | `-0.740 ± 0.058` (`+0.078`) | `-0.863 ± 0.239` (`-0.197`) | `-0.253 ± 0.063` (`+0.089`) | `0.000` | `4.31σ` |
| DES-Dovekie `S3b_local_env` (model $\Delta\mu(z)$) | `0.3208 ± 0.0055` (`+0.0072`) | `-0.756 ± 0.057` (`+0.062`) | `-0.803 ± 0.235` (`-0.137`) | `-0.270 ± 0.063` (`+0.072`) | `0.000` | `4.01σ` |
| DES-Dovekie `S4_var_ceiling` (linear variance ceiling) | `0.3332 ± 0.0057` (`+0.0196`) | `-0.634 ± 0.059` (`+0.183`) | `-1.128 ± 0.245` (`-0.462`) | `-0.135 ± 0.062` (`+0.207`) | `0.018` | `6.46σ` |
| DES-Dovekie `S5_Son25_ref` (uncorrected benchmark) | `0.3584 ± 0.0063` (`+0.0448`) | `-0.397 ± 0.063` (`+0.420`) | `-1.752 ± 0.265` (`-1.087`) | `+0.118 ± 0.064` (`+0.459`) | `0.971` | `11.15σ` |
| **Pantheon+ `S0_base`** | `0.3117 ± 0.0058` (—) | `-0.850 ± 0.057` (—) | `-0.543 ± 0.222` (—) | `-0.378 ± 0.063` (—) | `0.000` | `2.25σ` |
| **Pantheon+ `S3_emp_step_x10`** (model $\Delta\mu(z)$, $x_1<-1.0$) | `0.3134 ± 0.0058` (`+0.0017`) | `-0.834 ± 0.056` (`+0.016`) | `-0.581 ± 0.220` (`-0.038`) | `-0.359 ± 0.063` (`+0.018`) | `0.000` | `2.51σ` |
| **Pantheon+ `S3_emp_step`** (model $\Delta\mu(z)$, $x_1<-0.5$) | `0.3141 ± 0.0058` (`+0.0023`) | `-0.827 ± 0.057` (`+0.022`) | `-0.596 ± 0.226` (`-0.053`) | `-0.352 ± 0.063` (`+0.026`) | `0.000` | `2.66σ` |
| **Pantheon+ `S2_emp_linear`** (model $\Delta\mu(z)$) | `0.3158 ± 0.0057` (`+0.0041`) | `-0.809 ± 0.057` (`+0.040`) | `-0.645 ± 0.228` (`-0.102`) | `-0.331 ± 0.063` (`+0.047`) | `0.000` | `3.02σ` |
| Pantheon+ `S3_emp_step_deconv` (model $\Delta\mu(z)$, cut-free HM) | `0.3157 ± 0.0059` (`+0.0040`) | `-0.812 ± 0.056` (`+0.038`) | `-0.633 ± 0.221` (`-0.090`) | `-0.334 ± 0.062` (`+0.044`) | `0.000` | `2.93σ` |
| Pantheon+ `S2b_emp_linear_TITAN` (model $\Delta\mu(z)$) | `0.3191 ± 0.0058` (`+0.0073`) | `-0.777 ± 0.057` (`+0.072`) | `-0.730 ± 0.229` (`-0.187`) | `-0.294 ± 0.063` (`+0.083`) | `0.000` | `3.61σ` |
| Pantheon+ `S3b_local_env` (model $\Delta\mu(z)$) | `0.3173 ± 0.0058` (`+0.0056`) | `-0.797 ± 0.056` (`+0.053`) | `-0.666 ± 0.223` (`-0.123`) | `-0.316 ± 0.062` (`+0.061`) | `0.000` | `3.24σ` |
| Pantheon+ `S4_var_ceiling` (linear variance ceiling) | `0.3296 ± 0.0061` (`+0.0179`) | `-0.678 ± 0.059` (`+0.172`) | `-0.984 ± 0.235` (`-0.441`) | `-0.182 ± 0.063` (`+0.196`) | `0.002` | `5.57σ` |
| Pantheon+ `S5_Son25_ref` (uncorrected benchmark) | `0.3532 ± 0.0065` (`+0.0415`) | `-0.453 ± 0.062` (`+0.397`) | `-1.575 ± 0.254` (`-1.032`) | `+0.060 ± 0.063` (`+0.438`) | `0.830` | `9.81σ` |

**Nuisance-Marginalized MCMC (Propagating Bias-Amplitude Uncertainty):** Jointly sampling the bias amplitude $A$ with Gaussian priors from Pillar 1 (`|s_prog| = 0.0053 ± 0.0018`, `Delta_PD(x1<-0.5) = 0.0445 ± 0.0129`, or `Delta_PD(x1<-1.0) = 0.0287 ± 0.0162`) confirms negligible variance inflation:
- `des_linear_marg`: $\Omega_m = 0.3184 \pm 0.0057$, $w_0 = -0.773 \pm 0.060$, $w_a = -0.778 \pm 0.244$, $q_0 = -0.290 \pm 0.066$, $A = +0.0055 \pm 0.0018$.
- `pantheon_linear_marg`: $\Omega_m = 0.3160 \pm 0.0060$, $w_0 = -0.809 \pm 0.058$, $w_a = -0.645 \pm 0.226$, $q_0 = -0.331 \pm 0.064$, $A = +0.0055 \pm 0.0018$.
- `des_step_marg` ($x_1<-0.5$): $\Omega_m = 0.3167 \pm 0.0056$, $w_0 = -0.790 \pm 0.058$, $w_a = -0.729 \pm 0.239$, $q_0 = -0.310 \pm 0.064$, $A = +0.0451 \pm 0.0128$.
- `pantheon_step_marg` ($x_1<-0.5$): $\Omega_m = 0.3141 \pm 0.0057$, $w_0 = -0.827 \pm 0.055$, $w_a = -0.599 \pm 0.219$, $q_0 = -0.351 \pm 0.062$, $A = +0.0443 \pm 0.0131$.
- `des_step_x10_marg` ($x_1<-1.0$): $\Omega_m = 0.3156 \pm 0.0057$, $w_0 = -0.802 \pm 0.059$, $w_a = -0.697 \pm 0.239$, $q_0 = -0.323 \pm 0.065$, $A = +0.0298 \pm 0.0163$.
- `pantheon_step_x10_marg` ($x_1<-1.0$): $\Omega_m = 0.3130 \pm 0.0058$, $w_0 = -0.836 \pm 0.057$, $w_a = -0.578 \pm 0.224$, $q_0 = -0.362 \pm 0.064$, $A = +0.0289 \pm 0.0159$.

![Constrained Delta_mu_age(z) and propagated dark-energy shifts](fig2_dmu_and_cosmology_shifts.png)
*Figure 2: (a) Model-derived redshift-dependent distance-modulus bias $\Delta\mu_{\rm age}(z)$ across all empirical scenarios (explicitly showing $x_1$-cut sensitivity between `x1 < -1.0` and `x1 < -0.5`), the hard cosmic-SPAD variance ceiling, and the Son+25 uncorrected benchmark. (b) Propagated shifts in $(w_0, w_a)$ for DES-Dovekie and Pantheon+ combined with DESI DR2 BAO and Planck 2018 CMB, contrasting the near-negligible direct per-SN DES-Dovekie in-sample fit (`per-SN`) with the conditional model-derived $\Delta\mu_{\rm age}(z)$ trajectory; even the hard variance ceiling (`S4`) remains firmly outside the decelerating $q_0 > 0$ region.*

### 6.3 SN-Only (`flat ΛCDM`, `flat wCDM`), Direct Per-SN Standardization, and Covariance Sensitivity

1. **SN-Only Likelihood Propagation (`STAT+SYS`):**
   - **DES-Dovekie flat $\Lambda$CDM:** `S0` $\Omega_m = 0.3303 \pm 0.0153$ $\to$ `S3_x10` `0.3372 ± 0.0154` (`+0.0069`), `S3` `0.3411 ± 0.0155` (`+0.0108`), `S2` `0.3457 ± 0.0156` (`+0.0154`), `S3_deconv` `0.3479 ± 0.0157` (`+0.0176`), `S2b` `0.3574 ± 0.0159`, `S3b` `0.3557 ± 0.0158`, `S4` `0.3962 ± 0.0168`, `S5` `0.4861 ± 0.0189`.
   - **DES-Dovekie flat $w$CDM:** `S0` $w = -0.833 \pm 0.145$ ($q_0 = -0.423 \pm 0.073$) $\to$ `S3_x10` $w = -0.836 \pm 0.148$ ($q_0=-0.415$), `S3` $w = -0.838 \pm 0.149$ ($q_0=-0.411$), `S2` $w = -0.799 \pm 0.149$ ($q_0=-0.387$), `S3_deconv` $w = -0.841 \pm 0.152$ ($q_0=-0.403$), `S2b` $w = -0.774 \pm 0.151$, `S4` $w = -0.689 \pm 0.162$ ($q_0=-0.273$), `S5` $w = -0.462 \pm 0.188$ ($q_0=-0.084$).
   - **Pantheon+ flat $\Lambda$CDM / $w$CDM:** `S0` $\Omega_m = 0.3316 \pm 0.0182$ ($w = -0.894 \pm 0.151, q_0 = -0.455$) $\to$ `S3_x10` $\Omega_m = 0.3384 \pm 0.0184$ ($w = -0.902, q_0=-0.448$), `S3` $\Omega_m = 0.3423 \pm 0.0185$ ($w = -0.906$), `S2` $\Omega_m = 0.3478 \pm 0.0186$ ($w = -0.861, q_0=-0.417$), `S3_deconv` $\Omega_m = 0.3490 \pm 0.0186$ ($w = -0.914, q_0=-0.439$), `S4` $\Omega_m = 0.4011 \pm 0.0200$ ($w = -0.749, q_0=-0.300$), `S5` $\Omega_m = 0.4957 \pm 0.0223$ ($w = -0.517, q_0=-0.104$).
2. **Direct Per-SN Standardization Inside DES-Dovekie Full Covariance (Model-Independent of CSFH/DTD):**
   - Fitting `perSN_SF_step` ($\mu_i \to \mu_i - \gamma_{\rm SF} I_{{\rm SF},i}$) yields $\gamma_{\rm SF} = +0.0298$ ($\Delta\chi^2 = 12.16$ in $\Lambda$CDM; $+0.0303$, $\Delta\chi^2 = 12.54$ in joint $w_0w_a$CDM MAP; `16,000`-step MCMC $\gamma_{\rm SF} = +0.0303 \pm 0.0086$) with shifts $\Delta\Omega_m = +0.0009$ ($\Lambda$CDM), $\Delta w = +0.0114$ ($w$CDM), and joint $w_0w_a$CDM shifts of **$\Delta\Omega_m = +0.0004, \Delta w_0 = +0.0055, \Delta w_a = -0.0183, \Delta q_0 = +0.0061$** (MAP) and **$\Delta\Omega_m = +0.0002, \Delta w_0 = +0.0049, \Delta w_a = -0.0186, \Delta q_0 = +0.0053$** (matched `16,000`-step 6-parameter MCMC vs. `S0_base_16k`, $\hat{R}=1.0070, 154.6\times\tau$).
   - Fitting `perSN_delayed_lowx1_Q` ($\mu_i \to \mu_i - \gamma_{\rm del} I_{x_1<-0.5,\text{Q},i}$) yields $\gamma_{\rm del} = -0.0427$ ($\Delta\chi^2 = 15.61$ in $\Lambda$CDM; $-0.0430$, $\Delta\chi^2 = 15.86$ in joint $w_0w_a$CDM MAP; `16,000`-step MCMC $\gamma_{\rm del} = -0.0430 \pm 0.0107$) with joint shifts **$\Delta\Omega_m = +0.0005, \Delta w_0 = +0.0050, \Delta w_a = -0.0145, \Delta q_0 = +0.0057$** (MAP) and **$\Delta\Omega_m = +0.0003, \Delta w_0 = +0.0037, \Delta w_a = -0.0109, \Delta q_0 = +0.0042$** (MCMC, $\hat{R}=1.0063, 153.3\times\tau$).
   - **Extended in-sample variants confirm the same near-negligible shift:** using $x_1 < -1.0$ (`perSN_delayed_lowx1_Q_x10`: MAP $\Delta w_0 = +0.0051, \Delta w_a = -0.0143, \Delta\chi^2 = 4.14$), fitting all 3 contrasts of the 4-cell $(x_1, \log{\rm sSFR})$ partition simultaneously (`perSN_4cell_x05`: $\Delta w_0 = +0.0063, \Delta w_a = -0.0178, \Delta\chi^2 = 17.25$), allowing a redshift-evolving step $\gamma_0 + \gamma_1 z$ (`perSN_SF_z_evol`: $\Delta w_0 = +0.0070, \Delta w_a = -0.0182, \Delta\chi^2 = 12.66$), and using `STATONLY` (`perSN_SF_step_STATONLY`: $\Delta w_0 = +0.0006, \Delta w_a = +0.0057, \Delta\chi^2 = 19.05$) all remain within $|\Delta w_0| \le 0.007, |\Delta w_a| \le 0.019$.
   - **Physical explanation of why direct per-SN shifts are much smaller than cosmic-SPAD model shifts:** Survey flux limits and Malmquist selection favor luminous high-mass/high-$x_1$ hosts at high $z$, keeping DES-Dovekie's observed host demographics nearly flat across redshift ($f_{\rm SF} = 0.693 \to 0.840 \to 0.723$, $f_{\rm HM} = 0.688 \to 0.595 \to 0.854$, $f_{x_1<-0.5,\text{Q}} = 0.165 \to 0.100 \to 0.154$, and $f_{x_1<-1.0,\text{Q}} = 0.128 \to 0.063 \to 0.100$ from $z\in[0.02,0.15]$ to $[0.80,1.15]$). Thus, the direct per-SN fit (`Δw0 ≈ +0.004–+0.005` in both MAP and 16k-step MCMC) captures what the observed host tags alone imply in-sample, whereas the larger scenario shifts (`Δw0 = +0.016 to +0.078`) are strictly conditional on adding a CSFH$\times$DTD model-derived $\Delta\mu_{\rm age}(z)$ evolution curve on top of the published BBC distances to represent the younger cosmic age ceiling $t(z)$ within each host class at high redshift.
3. **Covariance & Purity Sensitivity (MAP shifts under `S2_emp_linear`):**
   - `DES_STAT_SYS`: $\Delta\Omega_m=+0.0046, \Delta w_0=+0.0438, \Delta w_a=-0.1091, \Delta q_0=+0.0505$.
   - `DES_STATONLY`: $\Delta\Omega_m=+0.0049, \Delta w_0=+0.0453, \Delta w_a=-0.1122, \Delta q_0=+0.0516$.
   - `DES_PROBIA_gt_099`: $\Delta\Omega_m=+0.0046, \Delta w_0=+0.0438, \Delta w_a=-0.1100, \Delta q_0=+0.0505$.
   - `Pantheon_STAT_SYS`: $\Delta\Omega_m=+0.0043, \Delta w_0=+0.0412, \Delta w_a=-0.1030, \Delta q_0=+0.0478$.
   - `Pantheon_STATONLY`: $\Delta\Omega_m=+0.0045, \Delta w_0=+0.0422, \Delta w_a=-0.1040, \Delta q_0=+0.0487$.
   Across all five covariance/purity variants, the cosmological shift varies by `<5%` within each dataset (`<=12.6%` peak-to-peak across both surveys).

---

## 7. Convergence Verification (One Step Beyond Every Relied-On Resolution)

Every numerical discretization, Monte Carlo ensemble, and MCMC chain length was verified at least one refinement step beyond the production setting (`run_analysis.py`, Module 4):

| Check | Relied-On Setting | Sweep & +1 Refinement Results | Max Residual Beyond Relied-On |
|---|---|---|---|
| **Gauss-Legendre $N_{\rm GL}$** (DES+DESI+CMB $w_0w_a$CDM MAP) | `32` (MCMC) / `64` (MAP) | `16`: `0.313444, -0.821630, -0.640030, χ²=1639.405854`; `32`: `0.313443, -0.821644, -0.639990, 1639.405828`; `64`: identical; `128`: identical | `<1e-6` in $(\Omega_m, w_0, w_a, \chi^2)$ from `N_GL=32` onward |
| **Chebyshev basis $K$ vs. direct $1820\times 1820$** (3 extreme cosmologies) | `K = 24` | `K=12`: `1.05e-6`; `K=16`: `2.95e-9`; `K=24`: `4.43e-11`; `K=32`: `2.62e-11`; direct: `0.000` (`χ²_MAP = 1629.581774` identically) | `4.43e-11` vs. exact direct matrix multiplication |
| **SPAD delay-time quadrature $N_\tau$** (`MD14+M26`, support $[t_{\min}, t(z)]$) | `N_tau = 4000` | `500`: `dMean=3.406410`; `1000`: `3.406426`; `2000`: `3.406429`; `4000`: `3.406430`; `8000`: `3.406431` (`dfp10 = 0.313861` invariant; `quad` diff `4.42e-7`) | `1e-6 Gyr` (`4000 → 8000`) |
| **Galaxy SFH ensemble size $N_{\rm gal}$** (`M26`) | `N_gal = 4000` | `1000`: `sig_in=2.3248, K_all=1.2978`; `2000`: `2.3193, 1.3211`; `4000`: `2.2908, 1.3198, dE_HM=5.2356`; `8000`: `2.3152, 1.3217, dE_HM=5.1248` | `~1–2%` Monte Carlo sampling noise (`dE_HM`, `sig_in`) |
| **`emcee` chain length** (DES `S2_emp_linear`, 32 walkers, deterministic) | `6400` (`burn=1600`) | `4000`: `Om=0.3184±0.0055, w0=-0.7732±0.0578, wa=-0.7727±0.2397, Rhat=1.0268, tau=55.7 (50.3x)`; `6400`: `0.3184±0.0055, -0.7717±0.0581, -0.7814±0.2428, Rhat=1.0168, tau=56.3 (85.3x)`; `10000`: `0.3183±0.0055, -0.7734±0.0578, -0.7765±0.2396, Rhat=1.0098, tau=61.0 (122.9x)` | `ΔOm = 0.0001`, `Δw0 = 0.0017` (`0.03σ`), `Δwa = 0.0049` (`0.02σ`), `Δq0 = 0.0017` (`6400 → 10000`) |

---

## 8. Scope, Caveats, and Open Directions

1. **Global vs. Local Star-Formation Proxies at High Redshift (`weakest_step`):** DES-Dovekie provides global host-galaxy `HOST_LOGsSFR` and `HOST_LOGMASS` rather than spatially resolved local IFU sSFR/age at the explosion site for all $1{,}820$ SNe, and our galaxy SFH$\otimes$DTD ensemble uses a calibrated parametric delayed-$\tau$+quenching/bursty model rather than direct per-host SED/spectroscopic SFHs for DES hosts. We bracket this uncertainty explicitly via TITAN's empirically measured $\Delta\mathbb{E}[t_{\rm prog}]_{\rm HM} = 3.30\text{ Gyr}$ (`S2b_emp_linear_TITAN`: $\Delta\mu(1)=+0.0315\text{ mag}$), Rigault+20's local H$\alpha$ blue `PY|M` (`S3b_local_env`: $+0.0326\text{ mag}$), and the model-independent Law-of-Total-Variance ceiling (`S4_var_ceiling`: $+0.0743\text{ mag}$).
2. **Non-Linear / Multi-Parameter Progenitor Physics & $x_1$-Cut Sensitivity:** The Law-of-Total-Variance ceiling ($|s_{\rm prog}| \le 0.0218\text{ mag/Gyr}$) applies strictly to a monotonic linear progenitor-age trend; a two-population step ($\Delta_{\rm PD} \approx 0.029\text{–}0.104\text{ mag}$) satisfies the variance bound effortlessly ($\sigma_{\rm HR,step} = \Delta_{\rm PD}\sqrt{f_p(1-f_p)} \le 0.014\text{–}0.052\text{ mag}$) and is directly modeled in `S3_x10`/`S3`/`S3_deconv`/`S3b`—still yielding $\Delta\mu(1) = +0.009\text{ to }+0.033\text{ mag}$. Because DES-Dovekie does not robustly localize the residual step to low-$x_1$ quiescent SNe, two-population step amplitudes inferred from a stretch cut remain cut-sensitive (`+0.0090` mag at $x_1 = -1.0$ vs. `+0.0140` mag at $x_1 = -0.5$ vs. `+0.0227` mag cut-free deconvolved).
3. **End-to-End BBC Re-Simulation & Non-Linear Selection:** Our model-derived scenario propagation applies $\Delta\mu_{\rm age}(z)$ on top of the published BBC-standardized Hubble diagrams without re-running SNANA/BBC Monte Carlo bias simulations with an explicit progenitor-age luminosity axis or re-fitting SALT3 $(\alpha, \beta)$ jointly with age/sSFR—whereas our direct in-sample per-SN fit yields a near-negligible shift (`Δw0 ≈ +0.004–+0.005`, `Δwa ≈ -0.011 to -0.019` across MAP and 16k-step MCMC). Full end-to-end SNANA/BBC re-simulation on future uniform spectroscopic/IFU high-$z$ samples (e.g., Roman, LSST+4MOST/DESI-II) remains the decisive next step to pin down the remaining bias to `<0.005 mag` precision.

---

## 9. References (Directly Opened and Verified Primary Sources)

1. Panagia, N. (2009), *Unsolved Problems about Supernovae*, AIP Conf. Proc. 1111, `arXiv:0903.3378`.
2. Kasen, D. & Woosley, S. E. (2007), *On the Origin of the Type Ia Supernova Width-Luminosity Relation*, ApJ 656, 661, `arXiv:astro-ph/0609540`.
3. Gupta, R. R. et al. (2011), *Improved Constraints on Type Ia Supernova Host Galaxy Properties Using Multi-Wavelength Photometry and Their Correlations with Supernova Properties*, ApJ 740, 92, `arXiv:1107.6003` (VizieR `J/ApJ/740/92`).
4. Behroozi, P. S., Wechsler, R. H., & Conroy, C. (2013), *The Average Star Formation Histories of Galaxies in Dark Matter Halos from $z = 0\text{–}8$*, ApJ 770, 57, `arXiv:1207.6105`.
5. Madau, P. & Dickinson, M. (2014), *Cosmic Star-Formation History*, ARA&A 52, 415, `arXiv:1403.0007`.
6. Childress, M. J., Wolf, C., & Zahid, H. J. (2014), *Ages of Type Ia supernovae over cosmic time*, MNRAS 445, 1898, `arXiv:1409.2951`.
7. Aubourg, É. et al. (2015), *Cosmological implications of baryon acoustic oscillation measurements*, PRD 92, 123516, `arXiv:1411.1074` (Eq. 16 for $r_d$).
8. Chen, L., Huang, Q.-G., & Wang, K. (2019), *Distance Priors from Planck Final Release*, JCAP 02, 028, `arXiv:1808.05724` (Planck 2018 compressed distance priors & Appendix A inverse covariance, quoting Hu & Sugiyama 1996 for $z_*$).
9. Rigault, M. et al. (2020), *Strong dependence of Type Ia supernova standardization on the local specific star formation rate*, A&A 644, A176, `arXiv:1806.03849` (VizieR `J/A+A/644/A176`).
10. Rose, B. M., Garnavich, P. M., & Berg, M. A. (2019), *Think Global, Act Local: The Influence of Environment Age and Host Mass on Type Ia Supernova Light Curves*, ApJ 874, 32, `arXiv:1902.01433` (VizieR `J/ApJ/874/32`).
11. Brout, D. & Scolnic, D. (2021), *It's Dust: Solving the Mysteries of the Intrinsic Scatter and Host-Galaxy Dependence of Standardized Type Ia Supernova Brightnesses*, ApJ 909, 26, `arXiv:2004.10206`.
12. Nicolas, N. et al. (2021), *Redshift evolution of the underlying Type Ia supernova stretch distribution*, A&A 649, A74, `arXiv:2005.09441`.
13. Brout, D. et al. (2022), *The Pantheon+ Analysis: Cosmological Constraints*, ApJ 938, 110, `arXiv:2202.04077`.
14. Larison, C. et al. (2024), *A Chromatic Look at the Type Ia Supernova Stretch-Luminosity Relation*, ApJ, `arXiv:2306.01088`.
15. Ginolin, M. et al. (2025a), *ZTF SN Ia DR2: Colour standardisation of Type Ia supernovae and its dependence on environment*, A&A, `arXiv:2406.02072`.
16. Chung, C., Park, S., Son, J., Cho, H., & Lee, Y.-W. (2025), *Strong progenitor age bias in supernova cosmology. I. Robust and ubiquitous evidence from a larger sample of host galaxies in a broader redshift range*, MNRAS 538, 3340, `arXiv:2411.05299`.
17. DESI Collaboration / Abdul Karim, M. et al. (2025), *DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints*, PRD 112, 083515, `arXiv:2503.14738` (Table 4).
18. Son, J., Lee, Y.-W., Chung, C., Park, S., & Cho, H. (2025), *Strong Progenitor Age-bias in Supernova Cosmology. II. Alignment with DESI BAO and Signs of a Non-Accelerating Universe*, MNRAS, `arXiv:2510.13121`.
19. Popovic, B., Shah, P., Kenworthy, W. D., Kessler, R. et al. (2025), *DES-Dovekie: Recalibrated DES-SN5YR Cosmology*, `arXiv:2511.07517`.
20. Wiseman, P., Popovic, B., Sullivan, M., Riess, A. G., Scolnic, D. et al. (2026), *Still Accelerating: Type Ia supernova cosmology is robust to host galaxy age evolution*, MNRAS (v2 May 2026), `arXiv:2601.13785`.
21. Murakami, Y. S., Tweddle, J., Wiseman, P., Jha, S. W., Riess, A. G. et al. (2026), *Old Universe, Young SNe Ia: A Statistical Analysis of Type Ia Supernova Progenitor Age from 6,983 TITAN Host Galaxies, and Implications for Cosmology*, `arXiv:2604.16597`.
22. Park, S., Lee, Y.-W., Chung, C., Yoon, S.-J., Son, J., Cho, H., & Kim, Y.-L. (2026), *Strong Progenitor Age Bias in Supernova Cosmology. III.*, `arXiv:2605.12596`.
23. Chung, C., Son, J., Park, S., Yoon, S.-J., Cho, H., Lim, D., & Lee, Y.-W. (2026), *Still non-accelerating: age-bias correction in supernova cosmology is robust to host-progenitor age mapping*, MNRAS, `arXiv:2605.21586`.
24. Sah, A., Rameez, M., & Sarkar, S. (2026), *Pantheon+ supernovae corrected for progenitor age indicate the universe is decelerating*, MNRAS, `arXiv:2606.09650`.

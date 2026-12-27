# PC-002789: Forward-Modeling SAGA DR3 Selection Bias, Joint SAGA+ELVES Hierarchical Inference, and 3D-to-2D Local Group Projection in the $10^{6.0}\text{--}10^{6.75}\,M_\odot$ Satellite Regime

## 1. Executive Summary & Resolution of the Open Problem

In SAGA Survey Paper IV (Geha et al. 2024, arXiv:2404.14499, Sec. III.2), the authors reconciled the satellite quenched fraction of Milky Way (MW) analogs above $M_\star = 10^{6.75}\,M_\odot$ with the Local Group (finding $f_q = 0.792 \pm 0.026$ near $10^7\,M_\odot$, making the MW a $\sim 1\sigma$ outlier), but explicitly left open the puzzle of the low-mass **Participation sample** ($10^{6.0} \le M_\star < 10^{6.75}\,M_\odot$): SAGA DR3 confirms 15 star-forming (SF) versus only 3 quenched (Q) satellites in this bin ($f_q^{\rm raw} = 3/18 = 0.167$) across 101 hosts, whereas the MW has 0 SF satellites in this mass range and M31 has at most 1 transition dwarf (LGS 3) near its virial boundary ($d_{\rm M31} = 292$ kpc). Subsequent studies (SAGA V, Wang et al. 2024/2025, arXiv:2404.14500; Mercado et al. 2025/2026, arXiv:2512.06071) restricted their observational fits to $M_\star \ge 10^7\,M_\odot$ and did not forward-model SAGA DR3 selection in the Participation bin.

Using self-contained public catalogs from **SAGA DR3** (Mao et al. 2024, arXiv:2404.14498; Tables C1, C3, C4 and Table C.5), **ELVES** (Carlsten et al. 2022, ApJ 933, 47, arXiv:2203.00014; 28 external MW-mass hosts, 14 SAGA-matched hosts, complete to $M_V = -9$, $\mu_{0,V} \approx 26.5$ mag arcsec$^{-2}$, with both optical ETG/LTG and GALEX FUV/NUV photometry), and the **Pace Local Volume Database v1.1.3** (Pace 2025, arXiv:2411.07424), we establish four quantitative results that resolve the $10^{6.0}\text{--}10^{6.75}\,M_\odot$ puzzle:

1. **A $17.3\times$ SAGA DR3 selection bias ($14.9\times$ in $[6.375, 6.750)$ and $76.8\times$ in $[6.000, 6.375)$) plus $24.0\%$ Eddington mass-scatter fully explain SAGA's raw $15\text{ SF} : 3\text{ Q}$ ratio ($f_q^{\rm raw} = 0.167$) from an underlying mostly quenched population.**
   Four compounding physical mechanisms drive this bias at fixed $M_\star \in [10^{6.0}, 10^{6.75}]\,M_\odot$:
   - *(a) Color-dependent photometric cutoff*: Inverting SAGA III Eq. 5 ($\log M_\star = 1.254 + 1.098(g-r)_o - 0.4 M_{r,o}$), ELVES quenched dwarfs are $\Delta(g-r) = +0.280$ mag redder than SF dwarfs ($0.523 \pm 0.092$ vs. $0.243 \pm 0.103$), making them $+0.77$ mag fainter in $r_o$ at fixed $M_\star$. At SAGA's nominal luminosity scale $M_r = -12.3$, SF dwarfs enter down to $\log M_\star = 6.441$ whereas Q dwarfs cut off at $\log M_\star = 6.748$ ($\Delta\log M_\star = +0.307$ dex). Consequently, photometric catalog entry ($r_o \lesssim 20.75$, $\mu_{r,\rm eff} \le 27.5$) drops to $S_{\rm phot}^{\rm Q} = 0.413$ in $[6.375, 6.750)$ and $0.054$ in $[6.000, 6.375)$ (vs. $S_{\rm phot}^{\rm SF} = 0.829$ and $0.338$). Because SAGA III's logistic incompleteness correction (Eq. B1, Table C.5) sums only over detected photometric objects with $r_o \le 20.75$, it cannot recover the $r_o > 20.75$ quenched tail—explaining the artificial turnover in SAGA III Table C.5 from $4.732\,\mathrm{dex}^{-1}$ at $\log M_\star = 6.94$ down to $3.071\,\mathrm{dex}^{-1}$ at $\log M_\star = 6.56$.
   - *(b) Primary targeting color cut (SAGA III Eq. 3b)*: At $r_o = 20.0\text{--}20.5$, Eq. 3b ($(g-r)_o - \sigma_{gr} + 0.06(r_o - 14) < 0.9$) requires $(g-r)_o \lesssim 0.51\text{--}0.54 + \sigma_{gr}$. Directly on SAGA DR3 Table C4 below $10^{7.5}\,M_\odot$ (noting Table C4 omits an `e_gr` column), **52.6% (61/116)** of unconfirmed quenched candidates fail Eq. 3b under our photometric error model $\sigma_{gr} = \mathrm{clip}(0.02\cdot 10^{0.25(r_o - 19)}, 0.01, 0.15)$ (**66.4% = 77/116** raw with $\sigma_{gr}=0$; **53.4% = 62/116** with $\sigma_{gr} = e_{r_{\rm mag}}$), compared to **0.0% (0/31)** of Table C4 SF candidates under all three conventions.
   - *(c) Surface-brightness & fiber-magnitude spectroscopic cliff*: In ELVES $[6.0, 6.75]$, Q dwarfs are $\Delta\mu_{r,\rm eff} = +1.94$ mag arcsec$^{-2}$ lower in surface brightness than SF dwarfs ($25.80 \pm 0.87$ vs. $23.86 \pm 1.21$). Combined with the empirical SAGA C3+C4 fiber relation ($r_{\rm fiber} = -0.737 + 0.257\,r_o + 0.769\,\mu_{r,\rm eff}$, $\sigma = 0.370$ mag), Q dwarfs are $\Delta r_{\rm fiber} \approx +1.69$ mag fainter in the $1.5''$ spectroscopic fiber and lack H$\alpha$ emission, crossing SAGA's weighted-MLE redshift confirmation cliff ($r_{{\rm fib},50}^{\rm Q} = 23.06 \pm 0.07$ vs. $r_{{\rm fib},50}^{\rm SF} = 23.34 \pm 0.09$).
   - *(d) Independent luminosity + color Eddington mass-scatter*: Splitting SAGA III's $\sigma_{\log M_\star} = 0.20$ dex stellar-mass scatter into two independent Gaussians ($\delta m_{\rm lum}, \delta m_{\rm col} \sim \mathcal{N}(0, \sigma_{\log M_\star}^2/2)$, so $m_{\rm obs} = m_{\rm true} + \delta m_{\rm lum} + \delta m_{\rm col}$ and $M_r = M_{r,\rm true} - 2.5\,\delta m_{\rm lum}$) within a $6\times 7$ forward transfer tensor shows that **24.0%** of SAGA's confirmed Participation SF satellites (and **51.7%** of confirmed Participation Q satellites) are scattered downward from true $M_\star \ge 10^{6.75}\,M_\odot$.

2. **Converged joint hierarchical Bayesian inference across SAGA DR3 (101 hosts) + SAGA-matched ELVES (14 hosts) using an exact host-level Gamma-Poisson likelihood yields a true quenched fraction $f_q(10^{6.0}\text{--}10^{6.75}\,M_\odot) = 0.756^{+0.037}_{-0.043}$ (and $0.780^{+0.026}_{-0.027}$ with all 28 external ELVES hosts) within $R_{\rm proj} \le 300$ kpc—firmly below unity ($f_{\max} = 0.856^{+0.082}_{-0.088}$), corresponding to $\lambda_{\rm SF} = 1.02^{+0.19}_{-0.17}$ SF satellites per MW-analog host.**
   Forward-modeled SAGA-only ($f_q = 0.693^{+0.074}_{-0.081}$) and complete ELVES-14-only ($f_q = 0.770^{+0.050}_{-0.054}$ sigmoid; $0.784^{+0.047}_{-0.056}$ non-parametric binned) agree within $0.8\sigma$. Across all systematic variants—non-parametric binned $f_q$ ($0.762$), separate SF/Q host-level Gamma dispersion ($0.741$), direct ELVES bootstrap ($0.765$), $-0.35$ mag arcsec$^{-2}$ SB zero-point shift ($0.747$), zero mass scatter ($0.737$), and FUV/NUV-harmonized ELVES quenching ($0.706$)—the inferred quenched fraction remains $0.71\text{--}0.78$.

3. **In the $10^{6.0}\text{--}10^{6.75}\,M_\odot$ bin specifically, the Milky Way and M31 are NOT statistically discrepant from MW analogs.**
   - Under the joint posterior with consistent host-level Gamma-Poisson scatter ($r_{\rm host} = 6.78$, matching the likelihood exactly), the unconditional probability that a single MW analog has $N_{\rm SF} = 0$ in $[6.0, 6.75]$ is **$p = 0.388$** ($0.400$ with separate SF/Q Gammas; $0.435$ for Joint-28; $0.360$ pure Poisson). Indeed, in the complete 19-host ELVES sample ($r_{\rm cover} \ge 300$ kpc), **12/19 (63.2%) hosts have zero confirmed SF satellites** (9/19 = 47.4% have zero even after $P_{\rm sat}$ weighting) in $[6.0, 6.75]$.
   - For **MW + M31 combined** (2 hosts), observing $N_{\rm SF} \le 1$ (0 in MW + LGS 3 in M31) has unconditional NB probability **$p = 0.417$** ($0.416$ separate SF/Q Gammas; conditional on total counts: $p = 0.384$ for $1/8$ all dwarfs, **$p = 0.641$** for $1/5$ passing $\mu_{rh} < 27.5$ [MW: Sculptor, Leo II; M31: And III, Lacerta I, LGS 3]). Even classifying transition dwarf LGS 3 as quenched ($N_{\rm SF} = 0$ in both hosts) yields unconditional NB **$p = 0.154$** ($0.160$ separate SF/Q Gammas; $0.190$ Joint-28; conditional $0/5$ above SB limit $p = 0.250$, $0/8$ all $p = 0.112$, i.e. $\le 1.2\sigma$).
   - **Outer-halo location and 3D-to-2D cylindrical projection**: In $[6.0, 6.75]$, **73.3% (11/15)** of SAGA confirmed SF satellites (median $R_{\rm proj} = 169.6$ kpc) and **62.5% (10/16)** of ELVES confirmed SF satellites (median $R_{\rm proj} = 191.6$ kpc) lie at $R_{\rm proj} > 150$ kpc—statistically consistent with a uniform-in-projected-area outer-halo/interloper distribution ($p_{\rm KS} = 0.438$ SAGA, $0.179$ ELVES SF) and strongly more extended than ELVES quenched dwarfs ($26.5\%$ at $R > 150$ kpc, median $105.9$ kpc; Mann-Whitney $p = 0.0088$ vs. SAGA SF, $p = 0.0150$ vs. ELVES SF). Inside $R_{\rm proj} \le 150$ kpc, ELVES already reaches $f_q = 0.909$ ($\lambda_{\rm SF} = 0.21$/host; MW $P(N_{\rm SF}=0) = 0.687$). Moreover, forward-observing the actual 3D Local Group (Pace LVDB v1.1.3) from $10^5$ isotropic directions through SAGA's selection cylinder ($R_{\rm proj} < 300$ kpc, $|\Delta v_{\rm los}| < 275$ km s$^{-1}$, $\sigma_{v,\rm pec} = 100$ km s$^{-1}$) raises MW's observed $N_{\rm SF}$ from $0$ (3D $r \le 300$ kpc) to **$\langle N_{\rm SF}^{\rm cyl}\rangle = 0.564$ HI-bearing interlopers** ($P(\ge 1) = 51.7\%$, dominated by Phoenix at 409 kpc and LGS 3 at 609 kpc) or **$0.119$ strictly active SF interlopers** (Aquarius, Antlia, etc.), consistent with our analytic halo-softened 2-halo field interloper rate ($0.19\text{--}0.45$ SF/host for $r_0 = 2.5$ Mpc).

4. **Where residual Local Group quenching tension actually sits & host-property tests**:
   When summing across the **full sub-LMC mass range $[10^{6.0}, 10^{8.5}]\,M_\odot$** ($\lambda_{\rm SF} = 3.42^{+0.26}_{-0.24}$ per host), the Local Group shows only mild unconditional tension under host-level Gamma-Poisson scatter—MW ($N_{\rm SF}=0$): $p = 0.064$ ($1.5\sigma$; $p = 0.090$ with separate SF/Q Gammas or Joint-28); MW+M31 ($N_{\rm SF} \le 2$ with IC 10 + LGS 3): $p = 0.068$ ($1.5\sigma$; $p = 0.093$ separate SF/Q Gammas; $p = 0.023$ or $2.0\sigma$ if LGS 3 is quenched)—and a conditional excess ($p = 0.010$ for $2/18$, $p = 0.0017$ for $1/18$ under shared-host Binomial conditioning, relaxing to $p = 0.043$ and $0.015$ under separate SF/Q Beta-Binomial conditioning) driven by M31's high total satellite count ($N_{\rm tot}=12$ in $[6.0,8.5]$). Neither paired LG-like status (`count-MW >= 1`, $N=20$, $p = 0.476$) nor host halo mass ($p = 0.430$) suppresses Participation SF satellites in SAGA DR3; however, in the 19 complete ELVES hosts, quenched satellite counts in $[6.0, 6.75]$ correlate significantly with total group luminosity (`MKs_grp`: Spearman $\rho = -0.494, p = 0.032$; group luminosity excess `MKs - MKs_grp`: $\rho = +0.534, p = 0.018$), while SF counts show zero correlation ($\rho = 0.00, p = 1.00$).

---

## 2. Exact Data Scope, Cuts, and Reproduction Command

All data files are staged locally in `submission/PC-002789/data/` (total 317 KB; zero network access required):
- **SAGA DR3** (`saga-dr3-tableC1.txt`, `C3.txt`, `C4.txt`; Mao et al. 2024, arXiv:2404.14498): 101 MW-mass hosts ($25.0 \le D \le 40.75$ Mpc, $-24.6 \le M_{K_s} \le -23.0$), 378 confirmed satellites ($R_{\rm proj} \le 300$ kpc, $|\Delta v| \le 275$ km s$^{-1}$: 18 Participation $6.0 \le \log M_\star < 6.75$ [15 SF, 3 Q], 117 Silver $6.75 \le \log M_\star < 7.5$ [83 SF, 34 Q], 243 Gold $\ge 7.5$ [192 SF, 51 Q]), and 156 unconfirmed $P_{\rm sat} \ge 0.25$ candidates. Our script directly logs and verifies SAGA III Eq. 5 ($\log M_\star$: mean residual $-0.0036$ dex, RMS $0.0037$ dex across all 378 C3 satellites), Table C3 NUV SFR calibration ($2.59161 \pm 0.00031$, SE $0.00002$ across 276 NUV detections), and Table C4 Eq. 3b failure rates below $10^{7.5}\,M_\odot$ (`results_pc002789.json["catalog_diagnostics"]`).
- **ELVES** (`elves_hosts.csv`, `elves_table9.tsv`, `elves_table10.tsv`; Carlsten et al. 2022, ApJ 933, 47): 28 external surveyed hosts ($r_{\rm cover} \in \{150, 200, 300, 330, 370\}$ kpc, excluding MW, M31, and unsurveyed NGC 3621), 19 full-coverage hosts ($r_{\rm cover} \ge 300$ kpc), and the exact 14 SAGA-matched ELVES hosts from SAGA III Footnote 8 (`NGC253, 628, 891, 1023, 1291, 2683, 2903, 3115, 4258, 4736, 5055, 5236, 5457, 6744`). Colors in $g-i$ are converted to DECaLS $g-r$ via $(g-r) = (g-i + 0.032)/1.53$; effective $r$-band surface brightness uses the $n=1$ exponential relation $\mu_{r,\rm eff} = \mu_{0,V} + 1.124 - [0.15 + 0.4(g-r)]$ (with a $-0.35$ mag arcsec$^{-2}$ sensitivity run testing lower Sérsic $n$). For UV-harmonized quenching (`elves14uv`), we use the Table C3-calibrated NUV SFR relation ($\log\mathrm{SFR}_{\rm NUV} = 2.5916 - 0.4\,m_{\rm NUV} + 2\log_{10}(D/{\rm Mpc})$) and classify a satellite as SF if detected in GALEX FUV **or** detected in NUV with $\log\mathrm{sSFR}_{\rm NUV} > -10.5$, eliminating the old-stellar-population NUV floor that misclassifies 24/65 ELVES ETGs in $[6.0, 6.75)$ under raw $\log\mathrm{sSFR}_{\rm NUV} > -11.0$ and achieving **72/79 (91.1%)** agreement with optical ETG/LTG morphology.
- **Pace LVDB v1.1.3** (`lvdb_nearby_dwarfs.csv`; Pace 2025): 527 nearby dwarfs ($D \le 5.5$ Mpc). Directly verified by `catalog_diagnostics`, within $r_{3\rm D} \le 300$ kpc and $[6.0, 6.75)$: MW has **3** total satellites (`Antlia II` [$\mu=30.7$], `Leo II`, `Sculptor`), of which **2** pass $\mu_{rh} < 27.5$ (`Leo II`, `Sculptor`); M31 has **5** total satellites (`And III`, `And XIX` [$\mu=30.2$], `And XXIII` [$\mu=28.6$], `Lacerta I`, `LGS 3` [HI-detected dTrans, $d_{\rm M31} = 292$ kpc, $\mu=26.55$]), of which **3** pass $\mu_{rh} < 27.5$ (`And III`, `Lacerta I`, `LGS 3`)—giving **8 total / 5 SB-cut** Local Group satellites in $[6.0, 6.75)$.

### Exact Reproduction Command
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
PYTHONPATH="$PWD/.local/lib/python3.10/site-packages:${PYTHONPATH:-}" \
python3 submission/PC-002789/analyze_pc002789.py
```
This regenerates `submission/PC-002789/results_pc002789.json` (~398 s on 2 threads, deterministic seeds) containing every diagnostic, table, MCMC posterior, convergence test, and limiting-case test reported below.

---

## 3. Forward Model of SAGA DR3 Selection & Empirical Calibration

### 3.1 Intrinsic Photometric Distributions & Empirical Fiber-Magnitude Cliff
Fitted to confirmed ELVES satellites ($5.7 \le \log M_\star \le 9.0$, avoiding circularity with SAGA Participation):
- **SF ($N=84$)**: $(g-r)_o = 0.312 + 0.084\,(m - 7)$ ($\sigma = 0.094$), $\mu_{r,\rm eff} = 23.521 - 0.871\,(m - 7)$ ($\sigma = 1.204$), $\mathrm{Cov}_{gr,\mu} = 0.0052$.
- **Q ($N=171$)**: $(g-r)_o = 0.559 + 0.053\,(m - 7)$ ($\sigma = 0.082$), $\mu_{r,\rm eff} = 24.887 - 1.392\,(m - 7)$ ($\sigma = 0.948$), $\mathrm{Cov}_{gr,\mu} = 0.0146$.
- **SAGA fiber magnitude ($N=534$, C3+C4)**: $r_{\rm fiber,o} = -0.7374 + 0.2568\,r_o + 0.7686\,\mu_{r,\rm eff} + \epsilon$, $\sigma = 0.370$ mag.
- **SAGA redshift-confirmation cliff** (weighted Bernoulli MLE on C3 [$y=1$] vs. C4 [$y=0, w=P_{\rm sat}$]):
  - SF: $S_{\rm zfail}^{\rm SF}(r_{\rm fib}) = [1 + \exp(5.095(r_{\rm fib} - 23.343))]^{-1}$ ($\sigma_{r50} = 0.093$ mag).
  - Q: $S_{\rm zfail}^{\rm Q}(r_{\rm fib}) = [1 + \exp(6.637(r_{\rm fib} - 23.061))]^{-1}$ ($\sigma_{r50} = 0.074$ mag).

### 3.2 Four-Stage Selection & $6\times 7$ Eddington Mass-Scatter Transfer Tensor
For each of 7 true mass bins spanning $[5.5, 10.5]$ (providing a $[5.5, 6.0]$ lower buffer), we draw $N_{\rm MC} = 2\times 10^5$ satellites per bin distributed over the 101 real SAGA host distance moduli $\mathrm{DM}_h$ with SMF slope $\alpha = -1.43$, assign $(g-r, \mu_{r,\rm eff})$, draw **two independent** zero-mean Gaussians $\delta m_{\rm lum}, \delta m_{\rm col} \sim \mathcal{N}(0, \sigma_{\log M_\star}^2/2)$ with $\sigma_{\log M_\star} = 0.20$ dex ($m_{\rm obs} = m_{\rm true} + \delta m_{\rm lum} + \delta m_{\rm col}$, $M_r = M_{r,\rm true} - 2.5\,\delta m_{\rm lum}$, so $\mathrm{Var}(m_{\rm obs} - m_{\rm true}) = \sigma_{\log M_\star}^2$ and $\mathrm{Corr}(M_r - M_{r,\rm true}, m_{\rm obs} - m_{\rm true}) = -1/\sqrt{2}$), and apply:
1. Soft photometric catalog entry $p_{\rm cat} = [1 + \exp(8(r_o - 20.75))]^{-1}\,\mathbb{I}(\mu_{r,\rm eff} \le 27.5)$,
2. Primary color-SB targeting box (SAGA III Eqs. 3a–3b) with smooth apparent-magnitude targeting rolloff $p_{\rm targ}(r_o) = p_{\rm prim}[1 + \exp(k_t(r_o - r_{50,t}))]^{-1} \times (1\text{ if primary else }f_{\rm sec})$, calibrated against SAGA III Table C.5 spectroscopic completeness across $[6.375, 8.5]$ ($p_{\rm prim} = 0.977, r_{50,t} = 19.932, k_t = 4.00, f_{\rm sec} = 0.480$; Gold+Silver-only out-of-sample fit gives $p_{\rm prim} = 0.974, r_{50,t} = 20.326$),
3. Fiber redshift confirmation $S_{\rm zfail}(r_{\rm fiber} \mid \tau)$.

| Observed $\log(M_\star/M_\odot)$ Bin | $S_{\rm phot}^{\rm SF}$ | $S_{\rm phot}^{\rm Q}$ | $S_{\rm spec\mid cat}^{\rm SF}$ (C.5 obs) | $S_{\rm spec\mid cat}^{\rm Q}$ (C.5 obs) | $S_{\rm eff}^{\rm SF}$ | $S_{\rm eff}^{\rm Q}$ | Odds Ratio $S_{\rm eff}^{\rm SF}/S_{\rm eff}^{\rm Q}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $[6.000, 6.375)$ | 0.338 | 0.054 | — | — | 0.03307 | 0.00043 | **76.8×** |
| $[6.375, 6.750)$ | 0.829 | 0.413 | 0.282 (0.182) | 0.040 (0.026) | 0.23606 | 0.01582 | **14.9×** |
| $[6.750, 7.125)$ | 0.991 | 0.890 | 0.605 (0.780) | 0.152 (0.045) | 0.61145 | 0.13595 | **4.5×** |
| $[7.125, 7.500)$ | 1.000 | 0.997 | 0.825 (0.946) | 0.402 (0.382) | 0.84297 | 0.40753 | **2.1×** |
| $[7.500, 8.500)$ | 1.000 | 1.000 | 0.928 (0.993) | 0.752 (0.720) | 0.94509 | 0.76762 | **1.2×** |
| $[8.500, 10.500)$ | 1.000 | 1.000 | — | — | 0.98146 | 0.96685 | **1.0×** |
| **Combined $[6.000, 6.750)$** | **0.539** | **0.201** | — | — | **0.11594** | **0.00671** | **17.3×** |

### 3.3 Out-of-Sample Photometric Validation in $[6.0, 6.75]$
Propagating ELVES intrinsic dwarfs through our SAGA selection model directly reproduces the extreme photometric selection shifts observed in SAGA DR3 Table C3 Participation satellites:
- **SF ($N=15$)**: predicted median $(r_o, g-r, \mu_{r,\rm eff}, r_{\rm fiber}) = (19.74, 0.23, 23.58, 22.42)$ vs. actual SAGA C3 $(20.22, 0.18, 23.32, 22.44)$ ($r_{\rm fiber}$ match to $0.024$ mag; $24.0\%$ Eddington-scattered from true $M_\star \ge 10^{6.75}\,M_\odot$).
- **Q ($N=3$)**: predicted median $(19.92, 0.48, 24.09, 22.73)$ vs. actual SAGA C3 $(20.07, 0.44, 23.40, 22.49)$ ($r_o$ match to $0.15$ mag, $g-r$ match to $0.04$ mag, shifted bluer and $\sim 1.7\text{--}2.4$ mag arcsec$^{-2}$ higher SB than ELVES intrinsic Q dwarfs; $51.7\%$ Eddington-scattered from true $M_\star \ge 10^{6.75}\,M_\odot$).

---

## 4. Joint Hierarchical Bayesian Inference (SAGA DR3 + ELVES)

We model per-host satellite counts across all 101 SAGA hosts and ELVES hosts (correcting partial-$r_{\rm cover}$ ELVES hosts via empirical radial-coverage fractions from the 19 complete $r_{\rm cover} \ge 300$ kpc hosts: $C_{\rm rad}^{\rm SF}(150/200/300) = 0.375/0.605/1.000$, $C_{\rm rad}^{\rm Q} = 0.590/0.732/1.000$) using a Schechter differential SMF ($\log_{10}\Phi_{7.5}, \alpha, \log M_c$), flexible 4-parameter sigmoid $f_q(m) = f_{\min} + (f_{\max} - f_{\min})/[1 + \exp((m - m_{50})/\Delta_m)]$ (plus a non-parametric 6-bin $f_{q,b}$ variant), two SAGA low-mass selection systematic nuisance parameters $\delta\ln S_{\rm SF}, \delta\ln S_{\rm Q} \sim \mathcal{N}(0, 0.15^2)$, and the **exact marginalized host-level Gamma-Poisson likelihood**:
$$\ln\mathcal{L}_h = \ln\Gamma(K_h + r_{\rm host}) - \ln\Gamma(r_{\rm host}) + r_{\rm host}\ln r_{\rm host} - (K_h + r_{\rm host})\ln(r_{\rm host} + M_h) + \sum_{b,\tau}\!\left[k_{h,b,\tau}\ln\mu_{h,b,\tau} - \ln\Gamma(k_{h,b,\tau}+1)\right]$$
where $K_h = \sum_{b,\tau} k_{h,b,\tau}$ and $M_h = \sum_{b,\tau} \mu_{h,b,\tau}$, arising from a single shared host-level Gamma multiplier $G_h \sim \mathrm{Gamma}(r_{\rm host}, 1/r_{\rm host})$ across all 12 `(mass bin, SF/Q)` cells of host $h$ (matching our posterior-predictive model identically!). We also fit a **separate SF/Q host-level Gamma-Poisson robustness model** (`joint_separate_sf_q_gamma`) with independent $G_{h,\rm SF}, G_{h,\rm Q} \sim \mathrm{Gamma}(r_{\rm sec}, 1/r_{\rm sec})$ per host, which introduces Beta-Binomial conditional scatter in $N_{\rm SF}\mid N_{\rm tot}$. Chains are sampled with Differential Evolution MCMC (`emcee` `DEMove` + `DESnookerMove`, 32 walkers, 4000 fiducial steps, 8000 verification steps).

| Model / Dataset Variant | $f_q(10^{6.0}\text{--}10^{6.75})$ [68% CI] | $\lambda_{\rm SF}(10^{6.0}\text{--}10^{6.75})$ [68% CI] | $\lambda_{\rm Q}$ | $f_{\max}$ [68% CI] | $r_{\rm host}$ | $\max\hat{R}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Joint SAGA + ELVES-14 (Sigmoid, fiducial)** | **0.756 [0.713, 0.793]** | **1.022 [0.852, 1.212]** | **3.16** | **0.856 [0.767, 0.938]** | **6.78** | **1.0206** |
| Joint SAGA + ELVES-14 (Non-param Binned) | 0.762 [0.717, 0.802] | 1.003 [0.823, 1.221] | 3.23 | — | 6.67 | 1.0213 |
| Joint SAGA + ELVES-14 (Separate SF/Q Gamma) | 0.741 [0.693, 0.783] | 1.049 [0.871, 1.254] | 3.01 | 0.836 [0.743, 0.929] | 3.62 | 1.0207 |
| Joint SAGA + ELVES-28 (All ext. hosts) | 0.780 [0.753, 0.806] | 0.928 [0.809, 1.060] | 3.29 | 0.927 [0.864, 0.975] | 3.95 | 1.0216 |
| Joint SAGA + ELVES-14 (FUV/NUV-harmonized) | 0.706 [0.660, 0.747] | 1.188 [1.013, 1.407] | 2.86 | 0.794 [0.702, 0.899] | 6.77 | 1.0260 |
| SAGA-only (Sigmoid, forward-modeled) | 0.693 [0.612, 0.767] | 1.387 [1.083, 1.737] | 3.19 | 0.742 [0.629, 0.870] | 6.29 | 1.0319 |
| SAGA-only (Non-param Binned)* | 0.546 [0.450, 0.656] | 2.097 [1.595, 2.647] | 2.58 | — | 6.15 | 1.0275 |
| ELVES-14 only (Sigmoid) | 0.770 [0.716, 0.820] | 0.939 [0.712, 1.218] | 3.17 | 0.863 [0.778, 0.948] | 10.50 | 1.0157 |
| ELVES-14 only (Non-param Binned) | 0.784 [0.728, 0.831] | 0.884 [0.665, 1.141] | 3.19 | — | 10.71 | 1.0226 |
| ELVES-19 ($r_{\rm cover} \ge 300$ kpc only) | 0.789 [0.748, 0.824] | 0.931 [0.723, 1.180] | 3.44 | 0.908 [0.826, 0.968] | 2.51 | 1.0182 |
| Joint SAGA + ELVES-14 (Non-param ELVES boot) | 0.765 [0.725, 0.804] | 1.018 [0.847, 1.223] | 3.35 | 0.837 [0.760, 0.926] | 6.73 | 1.0188 |
| Joint SAGA + ELVES-14 ($\Delta\mu_{\rm ZP} = -0.35$) | 0.747 [0.703, 0.784] | 1.032 [0.863, 1.229] | 3.04 | 0.853 [0.766, 0.937] | 6.68 | 1.0142 |
| Joint SAGA + ELVES-14 ($\sigma_{\log M_\star} = 0$) | 0.737 [0.697, 0.773] | 1.153 [0.976, 1.366] | 3.23 | 0.815 [0.742, 0.907] | 6.73 | 1.0206 |

*\*Note: In SAGA-only non-parametric binned mode, bin $[6.000, 6.375)$ has $0$ confirmed Q satellites with $S_{\rm eff}^{\rm Q} = 4.3\times 10^{-4}$, providing no direct non-parametric upper constraint on $f_{q,0}$ without ELVES or continuity across mass.*

Across higher mass bins, our fiducial Joint SAGA+ELVES-14 posterior gives $f_q = 0.781\,[0.733,0.824]$ in $[6.000,6.375)$, $0.723\,[0.687,0.758]$ in $[6.375,6.750)$, $0.631\,[0.599,0.663]$ in $[6.750,7.125)$, $0.502\,[0.474,0.533]$ in $[7.125,7.500)$, $0.300\,[0.272,0.327]$ in $[7.500,8.500)$, and $0.133\,[0.105,0.167]$ in $[8.500,10.500)$, matching SAGA IV Table A.1 above $10^{7.5}\,M_\odot$ ($0.15\pm 0.05$ above $10^{8.5}\,M_\odot$, $0.335\pm 0.063$ at $10^{7.83}\,M_\odot$) while revealing that SAGA IV's $0.792 \pm 0.026$ at $10^{6.95}\,M_\odot$ was biased slightly high by Eq. 6 red-color misclassification of unconfirmed C4/photometric candidates.

---

## 5. 3D-to-2D Local Group Projection, Radial Structure, and LG Discrepancy Tests

### 5.1 Posterior Predictive Tests of MW, M31, and MW+M31
Marginalizing over 80,000 posterior predictive draws using the exact host-level Gamma-Poisson model matching each likelihood (including Beta-Binomial conditional scatter under separate SF/Q Gammas):

| Test / Mass Regime | Joint-14 (Shared $G_h$) | Joint-14 (Binned) | Joint-14 (Sep. SF/Q $G$) | Joint-28 (Shared $G_h$) | Joint-14 (UV-harm.) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$[6.0, 6.75]$ MW $P(N_{\rm SF}=0)$ (NB / Poisson)** | **0.388 / 0.360** | **0.395 / 0.364** | **0.400 / 0.351** | **0.435 / 0.394** | **0.335 / 0.301** |
| **$[6.0, 6.75]$ MW cond. $P(0/2\text{ SB})$ / $P(0/3\text{ all})$** | **0.570 / 0.432** | **0.580 / 0.443** | **0.536 / 0.415** | **0.608 / 0.474** | **0.498 / 0.353** |
| **$[6.0, 6.75]$ M31 $P(N_{\rm SF} \le 1)$ (NB) / cond. $P(1/5)$** | **0.726 / 0.641** | **0.733 / 0.654** | **0.721 / 0.581** | **0.759 / 0.693** | **0.669 / 0.538** |
| **$[6.0, 6.75]$ LG (MW+M31) $P(N_{\rm SF} \le 1)$ (NB / Pois)** | **0.417 / 0.399** | **0.426 / 0.406** | **0.416 / 0.383** | **0.470 / 0.445** | **0.340 / 0.315** |
| **$[6.0, 6.75]$ LG cond. $P(1/5\text{ SB})$ / $P(1/8\text{ all})$** | **0.641 / 0.384** | **0.654 / 0.402** | **0.592 / 0.368** | **0.693 / 0.446** | **0.538 / 0.273** |
| **$[6.0, 6.75]$ LG $P(N_{\rm SF}=0\text{ [LGS 3 Q]})$ (NB / cond. $0/5$ SB)** | **0.154 / 0.250** | **0.160 / 0.262** | **0.160 / 0.248** | **0.190 / 0.290** | **0.114 / 0.180** |
| **$[6.0, 6.75]$ MW inner $R \le 150$ kpc $P(N_{\rm SF}=0)$ (NB)** | **0.687** | **0.694** | **0.688** | **0.714** | **0.645** |
| $[6.75, 8.50]$ MW $P(N_{\rm SF}=0)$ / LG $P(N_{\rm SF} \le 1)$ (NB) | 0.131 / 0.077 | 0.131 / 0.075 | 0.158 / 0.098 | 0.153 / 0.093 | 0.120 / 0.067 |
| $[6.00, 8.50]$ MW $P(N_{\rm SF}=0)$ (NB / cond. $0/6$) | 0.064 / 0.049 | 0.065 / 0.051 | 0.090 / 0.094 | 0.090 / 0.064 | 0.052 / 0.032 |
| $[6.00, 8.50]$ LG $P(N_{\rm SF} \le 2\text{ [LGS 3 SF]})$ (NB / cond. $2/18$) | 0.068 / 0.010 | 0.067 / 0.011 | 0.093 / 0.043 | 0.096 / 0.017 | 0.052 / 0.0041 |
| $[6.00, 8.50]$ LG $P(N_{\rm SF} \le 1\text{ [LGS 3 Q]})$ (NB / cond. $1/18$) | 0.023 / 0.0017 | 0.023 / 0.0019 | 0.037 / 0.015 | 0.037 / 0.0032 | 0.017 / 0.0006 |

### 5.2 3D-to-2D Local Group Projection & Interloper Budget
Observing the real 3D Local Group (Pace LVDB v1.1.3, $D \le 4.5$ Mpc) from $10^5$ isotropic lines of sight through SAGA's selection cylinder ($R_{\rm proj} < 300$ kpc, $|\Delta v_{\rm los}| = |H_0 \Delta d_{\rm los} + \Delta v_{\rm pec}| < 275$ km s$^{-1}$, $H_0 = 70$ km s$^{-1}$ Mpc$^{-1}$, $\sigma_{v,\rm pec} = 100$ km s$^{-1}$):
- **MW**: True 3D ($r \le 300$ kpc) has $0$ SF dwarfs in $[6.0, 6.75]$, but cylindrical projection yields $\langle N_{\rm SF}^{\rm cyl}\rangle = 0.564$ HI-bearing interlopers ($P(\ge 1) = 51.7\%$; dominated by Phoenix at $r_{\rm MW} = 409$ kpc and LGS 3 at $609$ kpc) and $0.119$ strictly active-SF interlopers (Aquarius, Antlia, Antlia B, Pavo, etc.; $P(\ge 1) = 9.8\%$), reducing MW's projected $f_q$ (for $\mu < 27.5$) from $1.000$ to $0.814$. Results vary by $<7\%$ across $\sigma_{v,\rm pec} \in [0, 150]$ km s$^{-1}$ ($0.575 \to 0.527$ HI-bearing; $0.126 \to 0.110$ active SF).
- **M31**: True 3D has $1$ HI-bearing dwarf (LGS 3, $r_{\rm M31} = 292$ kpc) and $0$ strictly active-SF dwarfs; cylindrical projection yields $\langle N_{\rm SF}^{\rm cyl}\rangle = 1.131$ HI-bearing ($0.137$ interlopers) and $0.075$ strictly active SF.
- **Analytic Field + 2-Halo Interloper Check**: Inside SAGA's $V_{\rm out} = 2.115\text{ Mpc}^3$ cylindrical volume outside $r_{3\rm D} = 300$ kpc, adopting the Baldry+2012/Driver+2022/SAGAbg III field SMF ($\phi_{\rm field}[6.0, 6.75] = 0.047\text{--}0.107\text{ Mpc}^{-3}$) and ELVES-Field $f_{\rm SF}^{\rm field} = 0.70$ (Carlsten+2026, arXiv:2602.16778) gives $0.07\text{--}0.16$ unclustered SF interlopers and **$0.19\text{--}0.45$ SF interlopers per host** with a halo-softened 2-halo dwarf-MW cross-correlation ($r_0 = 2.5$ Mpc, $b_{\rm MW} b_{\rm dw} = 0.65$, $r_s = 0.5$ Mpc; $0.30\text{--}0.69$ for $r_0 = 3.5$ Mpc)—accounting for $\sim 20\text{--}45\%$ of the projected $\lambda_{\rm SF} \approx 1.02$/host and matching the outer-biased radial distributions ($R_{\rm proj} > 150$ kpc for 73.3% of SAGA SF and 62.5% of ELVES SF vs. 26.5% of ELVES Q).

---

## 6. Convergence Tables & Limiting-Case Verification

All three computational pillars were tested across four resolution levels, running one size strictly beyond our fiducial operating point:

### Table 6.1: Forward Selection Monte Carlo Convergence (operating point $N_{\rm MC} = 2\times 10^5$, checked to $10^6$)
| $N_{\rm MC}$ (per bin) | $S_{\rm eff}^{\rm SF}[6.0,6.75]$ | $S_{\rm eff}^{\rm Q}[6.0,6.75]$ | Odds Ratio | $S_{\rm phot}^{\rm SF}[6.0,6.375]$ | $S_{\rm phot}^{\rm Q}[6.0,6.375]$ | Eddington Frac (SF) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^4$ | 0.11751 | 0.00651 | 18.06× | 0.3405 | 0.0525 | 0.2366 |
| $5\times 10^4$ | 0.11588 | 0.00665 | 17.43× | 0.3379 | 0.0527 | 0.2416 |
| **$2\times 10^5$ (fiducial)** | **0.11594** | **0.00671** | **17.27×** | **0.3381** | **0.0539** | **0.2399** |
| **$10^6$ (+1 step beyond)** | **0.11501** | **0.00660** | **17.41×** | **0.3381** | **0.0535** | **0.2410** |

Maximum shift from $2\times 10^5 \to 10^6$: $0.8\%$ in $S_{\rm eff}^{\rm SF}$, $0.8\%$ in odds ratio, $0.11\%$ in Eddington fraction.

### Table 6.2: Hierarchical DE-MCMC Convergence (Joint SAGA + ELVES-14 Sigmoid, 32 walkers; operating point 4000 steps, checked to 8000)
| MCMC Steps | $\max\hat{R}$ | $\tau_{\max}$ | $\mathrm{ESS}_{\min}$ | $f_q[6.0,6.75]$ median [68% CI] | $\lambda_{\rm SF}[6.0,6.75]$ | $r_{\rm host}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1000 | 1.0825 | 31.7 | 656 | 0.7597 [0.7193, 0.7960] | 1.0101 | 6.949 |
| 2000 | 1.0364 | 37.7 | 1103 | 0.7566 [0.7176, 0.7946] | 1.0165 | 6.858 |
| **4000 (fiducial)** | **1.0206** | **42.2** | **1974** | **0.7560 [0.7135, 0.7935]** | **1.0221** | **6.778** |
| **8000 (+1 step beyond)** | **1.0088** | **40.4** | **4118** | **0.7563 [0.7167, 0.7945]** | **1.0242** | **6.744** |

Shift from $4000 \to 8000$ steps: $\Delta f_q = +0.0003$ ($0.04\%$), $\Delta\lambda_{\rm SF} = +0.0021$ ($0.2\%$).

### Table 6.3: 3D-to-2D Local Group Projection Convergence (operating point $N_{\rm view} = 10^5$, checked to $5\times 10^5$)
| $N_{\rm view}$ | MW $\langle N_{\rm SF}^{\rm HI}\rangle$ | MW $\langle N_{\rm SF}^{\rm act}\rangle$ | MW $P(N_{\rm SF}^{\rm HI} \ge 1)$ | M31 $\langle N_{\rm SF}^{\rm HI}\rangle$ | M31 $\langle N_{\rm SF}^{\rm act}\rangle$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $5\times 10^3$ | 0.5620 | 0.1258 | 0.5140 | 1.1356 | 0.0806 |
| $2\times 10^4$ | 0.5680 | 0.1220 | 0.5181 | 1.1340 | 0.0799 |
| **$10^5$ (fiducial)** | **0.5645** | **0.1191** | **0.5169** | **1.1309** | **0.0749** |
| **$5\times 10^5$ (+1 step beyond)** | **0.5649** | **0.1185** | **0.5181** | **1.1305** | **0.0752** |

Shift from $10^5 \to 5\times 10^5$: $\le 0.0006$ across all quantities.

### Limiting-Case Tests
1. **Zero selection bias ($S_{\rm tot} = 1$, $r_{\rm host} \to \infty$, synthetic 3 Q / 15 SF)**: Likelihood median $0.18972$ vs. exact analytical $\mathrm{Beta}(4, 16)$ median $0.18989$ ($|\Delta| = 1.69\times 10^{-4}$).
2. **Near-zero distance limit ($D \to 0.01\,D$, $\sigma_{\log M_\star}=0$)**: Distance-dependent flux completeness $S_{\rm mag}^{\rm SF} = 1.0000$, $S_{\rm mag}^{\rm Q} = 1.0000$, while distance-invariant SB cut ($\mu_{r,\rm eff} \le 27.5$) retains $0.9973$ (SF) and $0.9380$ (Q).
3. **Host-level Gamma-Poisson exactness**:
   - *(3a)* Pure Poisson limit ($r_{\rm host} = 10^6$): Exact agreement with `scipy.stats.poisson.logpmf` ($|\Delta| = 0.0$).
   - *(3b)* Exact 2-cell PMF normalization ($\mu_1=1.2, \mu_2=0.8, r=5.0$): $\sum P(k_1,k_2) = 1.000000$ ($|\Delta| = 6.7\times 10^{-16}$) and exact cross-cell covariance $\mathrm{Cov}(k_1,k_2) = 0.192000$ vs. analytic $\mu_1\mu_2/r = 0.192$ ($|\Delta| = 1.7\times 10^{-16}$).
4. **Exact analytical Eq. 5 mass boundary at $M_r = -12.3$**: $\log M_\star^{\rm lim}(\text{SF}, g-r=0.243) = 6.441$ vs. $\log M_\star^{\rm lim}(\text{Q}, g-r=0.523) = 6.748$ ($\Delta\log M_\star = +0.307$ dex).

---

## 7. Scope, Caveats, and What Remains Open

- **Scope**: Results apply to satellite populations within $R_{\rm proj} \le 300$ kpc and $M_\star \in [10^{6.0}, 10^{10.5}]\,M_\odot$ around MW-mass hosts matching SAGA ($-24.6 \le M_{K_s} \le -23.0$) and ELVES ($-24.9 \le M_{K_s} \le -22.1$), down to the ELVES surface-brightness completeness floor ($\mu_{0,V} \approx 26.5$ mag arcsec$^{-2}$; ultra-diffuse satellites like Antlia II and And XIX at $\mu \gtrsim 30$ are explicitly tracked separately).
- **Weakest step**: In the SAGA targeting calibration against the four aggregated Table C.5 spectroscopic efficiency bins, `k_t` ($4.0$) and `f_sec` ($0.48$) approach their upper box bounds because SAGA's real host-by-host fiber allocation across 101 fields is more complex than a single universal $r_o$ logistic curve; moreover, our SAGA-only non-parametric binned model cannot directly constrain bin $[6.0, 6.375)$ without ELVES because 0 Q satellites are confirmed there. We mitigate this via $\pm 16\%$ nuisance selection priors inside the MCMC and confirm $<0.02$ shift in $f_q$ across separate SF/Q Gamma dispersion, non-parametric ELVES bootstrap, SB zero-point shift, and zero-scatter variants.
- **What remains open**: (1) Direct deep spectroscopic or HI follow-up of SAGA Table C4 and fainter ($r_o \sim 21\text{--}22$) low-SB candidates to measure the spectroscopic quenched fraction below $10^{6.75}\,M_\odot$ independently of ELVES SBF distances; (2) resolving the modest ($1.5\text{--}2.0\sigma$ unconditional; $2.0\text{--}2.3\sigma$ conditional under Beta-Binomial scatter) cumulative excess quenching of M31+MW across the *brighter* sub-LMC range $10^{6.75}\text{--}10^{8.5}\,M_\odot$ (especially M31's large quenched satellite count and paired-group infall histories, where FIRE-2 zoom-ins still show radial discrepancies; Mercado et al. 2025, arXiv:2512.06071); and (3) quantifying the exact fraction of $10^{6.0}\text{--}10^{6.75}\,M_\odot$ outer-halo SF satellites that are genuine first-infall bound satellites versus unbound near-field splashback/line-of-sight interlopers.

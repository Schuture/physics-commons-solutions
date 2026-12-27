# PC-004033: Ubiquity, Density Structure, and Composition of Confined Circumstellar Material Around Core-Collapse Supernova Progenitors

## Executive Summary & Scoped Claim

We construct a unified, physically calibrated hierarchical Bayesian forward model of flash-ionization line visibility, interval-censored persistence duration, early photometric excess, and Malmquist volume selection across **287 core-collapse supernovae (CCSNe)** compiled from four independent public samples: Bruch et al. (2023, *ApJ* 952, 119; VizieR `J/ApJ/952/119`, $N=148$ ZTF Real-Infant SNe: 127 Type II, 10 Type IIb, 11 Type IIn with 120,300 forced-photometry rows), Jacobson-Galán et al. (2024, *ApJ* 970, 189; `arXiv:2403.02382`, $N=74$ Type II SNe + 20 `HERACLES/CMFGEN` non-LTE models), Mendez-Llorca et al. (2026, `arXiv:2610.23852`, $N=86$ Type II SNe including 27 newly published POISE events for out-of-sample validation), and Jacobson-Galán et al. (2026, `arXiv:2611.21742`, $N=21$ early HST/IUE UV CCSNe).

**Main Quantitative Results (exact scope: spherical confined CSM around local-universe $z \lesssim 0.08$ optical-survey CCSNe):**

1. **Resolution of the Spectroscopic vs. Photometric CSM Prevalence Tension (Type II SNe):**
   - Calibrating our closed-form electron-scattering optical-depth + shock-sweep persistence model against the 11 confined-wind `r1w*` `HERACLES/CMFGEN` models of Jacobson-Galán et al. (2024) yields $\tau_{\rm crit} = 2.301$ and $v_{\rm sh} = 9000\,\mathrm{km\,s^{-1}}$ ($R_\star = 500\,R_\odot$), reproducing $t_{\rm IIn}$ from $0.9$ to $35$ d with $\mathrm{RMSE} = 0.168$ dex ($0.098$ dex across the 8 pure $r^{-2}$ wind models) and placing 5/5 quiescent upper-limit models below their limits ($t_{\rm IIn} = 0.0\,\mathrm{d} < t_{\rm ul}$).
   - Modeling **all 127 ZTF normal Type II SNe** in Bruch et al. (2023) with exact per-event first-spectrum phase $\delta t_{1,i}$, explosion-epoch uncertainty $\sigma_{0,i}$, interval-censored persistence brackets $[t_{{\rm last},i}, t_{{\rm no},i}]$, and strictly outcome-blind SEDm SNR detectability (`D1`, calibrated on Bruch+23 Table 3) via split-domain Gauss-Legendre Fubini quadrature yields a **magnitude-limited** confined-CSM fraction of $f_{\rm CSM,mag} = 0.803^{+0.112}_{-0.124}$ ($\tau_{\rm med} = 2.61^{+0.73}_{-0.62}$ d, $\sigma_{\ln\tau} = 1.02^{+0.22}_{-0.17}$), with strict ideal-detectability floor (`D0`, $p_{\rm det}\equiv 1$) $f_{\rm CSM,mag} = 0.656^{+0.141}_{-0.127}$ ($\tau_{\rm med} = 2.15$ d), matching Hinds et al. (2025, `arXiv:2503.19969`) ZTF BTS magnitude-limited photometric incidence ($67 \pm 6\%$).
   - **Bimodal vs. Continuous Population Identifiability:** Exact deterministic Bayes factors between the two-component mixture (`M1`) and a single continuous log-normal (`M2`, $f_{\rm CSM}\equiv 1$) give $\ln B_{12} = -0.170$ under `D1` ($\Delta\mathrm{BIC}=+2.42$ favoring `M2`, $\Delta\mathrm{WAIC}=-1.06$ mildly favoring `M1`) and $\ln B_{12} = +1.652$ under `D0`. Current optical cadence ($N=8$ SNe II at $\delta t_1 < 1$ d) cannot decisively separate a $\sim 66\text{--}80\%$ confined-CSM subpopulation from a universal broad continuous distribution, whereas **thresholded cumulative fractions are tightly model-invariant**: e.g., $f_{\rm mag}(\tau \ge 2\,\mathrm{d}) = 0.474^{+0.077}_{-0.076}$ (`M1`) vs. $0.482^{+0.083}_{-0.080}$ (`M2`).
   - **Reconciliation of Bruch+23 vs. JG+24 vs. Hinds+25 via Luminosity–Duration Coupling & Host Extinction:** Across all 127 Bruch+23 SNe II, long-lived flashers ($\delta t_1 \ge 2$ d, $n=16$) are $-0.55$ mag brighter in $M_{g,\rm pk}$ than non-flashers (Mann-Whitney $p=0.0195$), and flash duration correlates with $r$-band peak brightness in Bruch+23 Table 5 (Spearman $\rho = -0.563$, $p=0.015$, $n=18$ SNe II; $\rho = -0.601$, $p=0.0065$, $n=19$ including SN IIb). Bruch+23's `<2 d` subsample missed this offset due to small sample size ($n=17$), missing host-extinction corrections (two flashers, `SN 2018cyg` and `SN 2018gts`, show $g-r = +1.03$ and $+0.91$ mag reddening; JG+24 Gold flashers have $2\times$ higher median $E(B-V)_{\rm host} = 0.155$ vs. $0.080$ mag in Control), and SNR-driven closer distances ($\Delta\mu = -0.60$ mag in the golden 17 sample; $-0.51$ mag across all 24 $<2$ d SNe II). Incorporating the host-extinction-corrected luminosity boost from JG+24 ($\Delta M_g = -1.36$ mag for Class 1/2, $-0.55$ mag for Class 3; slope $-0.43$ mag/dex in $t_{\rm IIn}$) and POISE+26 ($\Delta M_g = -1.36$ mag for Class 1/2 vs. non-flashers, $-0.75$ mag population average) yields a **volume-corrected ($1/V_{\max}$)** Type II confined-CSM fraction of:
     - $f_{\rm vol}(\text{all confined CSM}, \tau > 0.05\,\mathrm{d}) = 0.453^{+0.223}_{-0.160}$ (`JG24` $\tau$-coupled, `D1`) to $0.596^{+0.183}_{-0.163}$ (`POISE` $\Delta M_g = -0.75$ mag), with `D0` ideal-detectability floor $0.286^{+0.178}_{-0.099}$;
     - **$f_{\rm vol}(M_{\rm CSM} \ge 10^{-2.5}\,M_\odot, R_{\rm CSM} < 10^{15}\,\mathrm{cm}) = 0.269^{+0.124}_{-0.087}$** (`JG24` $\tau$-coupled, $s=2$; $0.306^{+0.134}_{-0.089}$ across all $R_{\rm CSM}$; $0.374^{+0.113}_{-0.098}$ under `POISE` $\Delta M_g$; and $0.371$ for $\tau \ge 2$ d under dust-corrected empirical $1/V_{\max}$ on Bruch+23) — independently reconciling within $<1\sigma$ with Hinds et al. (2025)'s photometric STELLA estimate of $36^{+5}_{-7}\%$.
   - **Out-of-Sample Cross-Validation (POISE 2026):** Applied blindly to the 17 newly published 2021–2023 POISE Type II SNe with early classifications (zero overlap with 2018–2020 Bruch+23), our Bruch+23-fitted hierarchical posterior predicts **$6.9^{+1.1}_{-1.0}$ flashers** ($40.5\%$), closely matching the observed **6 strong Class 1/2** (**9** including 3 Ledge/weak-CSM events).

2. **Joint Physical Distribution & Self-Consistent Radial Density-Profile Slope ($s$):**
   - For the volume-corrected $s=2$ confined-CSM component in Type II SNe, conditional medians (68% range) are: wind-speed-invariant $\log_{10}(\rho_{14}/\mathrm{g\,cm^{-3}}) = -12.30^{+0.50}_{-0.45}$ (equivalent to $\log_{10}[\dot{M}/(M_\odot\,\mathrm{yr}^{-1})] = -2.30^{+0.50}_{-0.45}$ at $v_w = 50\,\mathrm{km\,s^{-1}}$ or $-3.00^{+0.50}_{-0.45}$ at $v_w = 10\,\mathrm{km\,s^{-1}}$), $\log_{10}(R_{\rm CSM}/\mathrm{cm}) = 14.46^{+0.40}_{-0.35}$ ($2.9\times 10^{14}$ cm), and $\log_{10}(M_{\rm CSM}/M_\odot) = -2.10^{+0.85}_{-0.79}$ ($7.9\times 10^{-3}\,M_\odot$).
   - Testing radial density slopes $\rho(r) \propto r^{-s}$ ($s \in \{0.0, 1.5, 2.0, 2.5, 3.0, 4.0\}$) by **self-consistently solving** $\tau_{\rm es}(R_{\rm sh}(t_{\rm IIn})) = \tau_{\rm crit}$ for $\rho_{14}(s)$ and $M_{\rm CSM}(s)$ across all 21 JG+24 flashers with detected day-50 swept-shell masses $M_{\rm CDS}$ (and checking sensitivity across outer-edge ratio $\eta_R = R_{\rm CSM}/R_{\rm sh}(t_{\rm IIn}) \in \{1.25, 1.50, 2.00\}$ and $R_\star \in \{500, 750\}\,R_\odot$) disfavors both extremes: uniform shells ($s=0$) systematically **underpredict** $M_{\rm CDS}$ by $+0.82$ dex ($6.6\times$, $\mathrm{RMSE}=1.05$ dex; $+0.72\text{ to }+0.82$ dex across sensitivity runs), whereas overly steep envelopes ($s=4$) **overpredict** $M_{\rm CDS}$ by $-0.41$ dex ($2.6\times$, $\mathrm{RMSE}=0.91$ dex; $-0.25\text{ to }-0.56$ dex across sensitivity runs) due to inner mass pile-up near $R_\star$, violating $M_{\rm CDS} \gtrsim M_{\rm CSM}$. **Wind-to-steep profiles $s \approx 2.0\text{--}3.0$** achieve the lowest residuals ($\mathrm{RMSE}=0.72\text{--}0.87$ dex, minimizing at $s=3.0$ with $\mathrm{RMSE}=0.71\text{--}0.74$ dex in all four $(\eta_R, R_\star)$ sensitivity cases) and yield physically expected mildly positive $\log_{10}(M_{\rm CDS}/M_{\rm CSM}) = +0.27\text{ to }+0.58$ dex ($+0.11\text{ to }+0.62$ dex across sensitivity runs). Consistently, in the population inversion, steeper $s$ increases inner mass pile-up at fixed $t_{\rm IIn}$, raising conditional $\log_{10}M_{\rm CSM}$ monotonically from $-2.36$ ($s=0$) to $-2.10$ ($s=2.0$) to $-1.81$ ($s=3.0$) and $f_{\rm vol}(M_{\rm CSM} \ge 10^{-2.5}\,M_\odot, R < 10^{15}\,\mathrm{cm})$ from $0.220$ ($s=0$) to $0.253$ ($s=1.5$) to $0.269$ ($s=2.0$) to $0.308$ ($s=3.0$). Cross-code systematics on JG+24's 39 flashers span $-0.25$ dex (CMFGEN spec vs. phot), $-0.50$ dex (Boian & Groh vs. CMFGEN), and $+2.0$ dex in $\rho_{14}$ (Haynie & Piro compact $R_{\rm CSM}\approx 1.9\times 10^{14}$ cm shell fits vs. extended CMFGEN winds).

3. **Ionization Stratification vs. CNO-Processed Surface Composition (JG+24 $N=39$ Flashers):**
   - Comparing **N III $\lambda 4640$ (IP 47.45 eV)** against **C III $\lambda 4647/5696$ (IP 47.89 eV)** — virtually identical ionization potentials ($\Delta\mathrm{IP}=0.44$ eV) — reveals an extreme detection asymmetry: across 38 objects with both flags, **16 show N III only, 4 show both, and 0 show C III only** (exact McNemar $p = 3.05 \times 10^{-5}$). Strictly restricting to the `C IV`-absent subset (excluding Carbon over-ionization into $\mathrm{C}^{3+}$) yields **9 N III-only vs. 0 C III-only** (exact McNemar $p = 3.91 \times 10^{-3}$), directly confirming **CNO-processed (N-enhanced, C-depleted) surface composition** across Type II confined CSM.
   - Simultaneously, **Class 1 vs. Class 2 vs. Class 3** tracks a clean **photoionization-parameter sequence** ($\log_{10}\xi_{s=2} = 3.49 \to 3.87 \to 4.63$): low-IP `He I` (24.59 eV) is detected in $9/20$ ($45\%$) of Class 1 vs. $0/11$ ($0\%$) of Class 2 (Fisher exact $p = 0.0116$) and preferentially at later epochs ($3.7$ vs. $2.1$ d, $p=0.048$) and longer $t_{\rm IIn}$ ($8.3$ vs. $3.2$ d, $p=1.39\times 10^{-5}$), whereas high-IP `N IV` (77.47 eV) peaks at earlier phases ($1.6$ vs. $2.4$ d, $p=0.043$) and `C IV` (64.49 eV) rises to $75\%$ ($9/12$) in Class 2.

4. **Hydrogen-Rich vs. Stripped-Envelope Progenitors (Type II vs. Type IIb / Ib / Ic):**
   - Faster shock speeds ($v_{\rm sh} \approx 13{,}000\,\mathrm{km\,s^{-1}}$) and lower electron-scattering opacity ($\kappa_{\rm es} = 0.28\,\mathrm{cm^2\,g^{-1}}$ for Type IIb, $0.20$ for H-free Ib/Ic) shrink flash visibility durations by factors of **$0.57\times$ (Type IIb)** and **$0.41\times$ (H-free Ib/Ic)** relative to Type II SNe at identical $(\rho_{14}, R_{\rm CSM})$.
   - Applying our physics-scaled ($0.57\times$) forward model to Bruch+23's Type IIb sample ($N=10$, $6$ at $<2$ d, $2$ flashers: `SN 2018dfi`, `SN 2019ehk`) gives $f_{\rm IIb,mag} = 0.415^{+0.277}_{-0.221}$ (90% CI $[0.099, 0.857]$), implying a ratio $f_{\rm IIb}/f_{\rm II} = 0.52^{+0.38}_{-0.27}$ ($P[f_{\rm IIb} < f_{\rm II}] = 0.900$; vs. $0.39$ and $P=0.966$ without opacity/velocity scaling). Including Bruch+23's 11 Type IIn SNe ($8.0\%$ of H-rich real infants) raises total H-rich dense-CSM incidence accordingly.

---

## Reproduction & Data Provenance

All curated datasets reside inside `submission/PC-004033/data/` (84 KB total, zero external downloads required at runtime):

| File | Rows | Source | Key Contents |
|---|---:|---|---|
| `bruch23_master_148.csv` | 148 | VizieR `J/ApJ/952/119` (`sample`, `table1`–`5`) | 127 SN II, 10 SN IIb, 11 SN IIn; `EED`, `e_EED`, `Date1sp`, `Flash`, `Inst`, `SEDm_SNR`, `t_last`, `t_no`, plus `table1`-extracted `Mpk_g/r`, `mpk_g/r`, `tpk_g/r`, `gr_pk`, `dm`, `m_at_1sp` |
| `bruch23_sedm_snr.csv` | 13 | VizieR `J/ApJ/952/119/table3` | 2-day SEDm subsample `omag`, `SNR`, `Flash` |
| `bruch23_tau.csv` | 38 | VizieR `J/ApJ/952/119/table5` | 19 unique flashers (g & r rows) with `JD-last`, `JD-no`, `tau`, `MAGpk`, `Rise` |
| `jg24_models.csv` | 20 | `arXiv:2403.02382` Table 4 (`tab:models`) | `HERACLES/CMFGEN` grid: `t_IIn`, `log_Mdot`, `log_rho14`, `log_Rcsm`, `Mcsm` |
| `jg24_sample_74.csv` | 74 | `arXiv:2403.02382` Tables 1–3, 5–11 | 20 Gold + 19 Silver + 35 Control SNe II; multi-band UV/opt peak mags & rise times, `t_IIn`, `IIn_phase`, `flash_class`, 7 ion flags, `Vmax`, `MCDS`, `E(B-V)_host`, 3 model grids (`CMFGEN`, `BG20`, `HP21`) |
| `poise26_sample_86.csv` | 86 | `arXiv:2610.23852` Table 1 + GitHub tables | 27 new POISE + 59 literature SNe II; `Flash_cls`, `Phase_1sp`, `peak_mag_u/g/r`, `peak_time_g/r` |
| `jg26_uv_21.csv` | 21 | `arXiv:2611.21742` Table 1 | 13 SN II, 4 SN IIb, 3 SN IIn, 1 SLSN-I early HST/IUE UV epochs |

**Exact CLI reproduction command** (bit-exact deterministic `seed=42` including explicit `emcee` RNG seeding, single CPU thread, `<1 GB` RAM, runtime ~3.0 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-004033/run_csm_analysis.py
```
Outputs: `submission/PC-004033/results_summary.json`, `submission/PC-004033/fig1_flash_visibility_reconciliation.png`, and `submission/PC-004033/fig2_csm_structure_and_composition.png`.

---

## 1. First-Principles Forward Physics & HERACLES/CMFGEN Calibration

We parameterize a spherical confined CSM shell on $r \in [R_\star, R_{\rm CSM}]$ by its density at $r_0 = 10^{14}\,\mathrm{cm}$ and radial power-law slope $s$:
$$\rho(r) = \rho_{14}\left(\frac{r}{r_0}\right)^{-s}, \qquad M_{\rm CSM} = \frac{4\pi \rho_{14} r_0^s}{3-s}\left(R_{\rm CSM}^{3-s} - R_\star^{3-s}\right) \quad (s \neq 3),$$
with $M_{\rm CSM} = 4\pi \rho_{14} r_0^3 \ln(R_{\rm CSM}/R_\star)$ for $s=3$. For a steady wind ($s=2$), $\rho_{14} = \dot{M}/(4\pi v_w r_0^2) = 1.005\times 10^{-12}\,(\dot{M}/10^{-2}\,M_\odot\,\mathrm{yr}^{-1})(v_w/50\,\mathrm{km\,s^{-1}})^{-1}\,\mathrm{g\,cm^{-3}}$. Reporting $\rho_{14}$ (equivalently $D = \rho_{14} r_0^2$) eliminates the factor-of-5 wind-velocity convention offset between Jacobson-Galán et al. (2024, $v_w = 50\,\mathrm{km\,s^{-1}}$) and Hinds et al. (2025, $v_w = 10\,\mathrm{km\,s^{-1}}$).

Electron-scattering-broadened (IIn-like) narrow emission lines persist ahead of the forward shock $R_{\rm sh}(t) = R_\star + v_{\rm sh} t$ while unshocked CSM remains ($R_{\rm sh}(t) < R_{\rm CSM}$) and its remaining electron-scattering optical depth exceeds a critical threshold $\tau_{\rm crit}$:
$$\tau_{\rm es}(R_{\rm sh}) = \int_{R_{\rm sh}}^{R_{\rm CSM}} \kappa_{\rm es} \rho(r)\,dr \ge \tau_{\rm crit}.$$
Solving $\tau_{\rm es}(R_{\rm sh}(t_{\rm IIn})) = \tau_{\rm crit}$ yields the exact closed-form persistence duration:
$$t_{\rm IIn}(\rho_{14}, R_{\rm CSM}, s) = \frac{1}{v_{\rm sh}}\left[\left(R_{\rm CSM}^{1-s} + \frac{(s-1)\tau_{\rm crit}}{\kappa_{\rm es}\rho_{14} r_0^s}\right)^{-1/(s-1)} - R_\star\right]_+ \quad (s > 1),$$
with the $s=0$ uniform-shell limit $t_{\rm IIn} = \frac{1}{v_{\rm sh}}\left[R_{\rm CSM} - \frac{\tau_{\rm crit}}{\kappa_{\rm es}\rho_{14}} - R_\star\right]_+$. For $s=2$, this smoothly interpolates between the linear optical-depth regime $t_{\rm IIn} \propto \kappa_{\rm es} D / (\tau_{\rm crit} v_{\rm sh})$ (recovering Jacobson-Galán et al. 2024's empirical $t_{\rm IIn} \propto \dot{M}$ relation) and the shock-sweep saturation limit $t_{\rm sweep} = (R_{\rm CSM} - R_\star)/v_{\rm sh}$ (explaining why `r1w6` through `r1w6c` at identical $\log\dot{M}=-2.0$ span $t_{\rm IIn}=3.5\text{--}9.0$ d as $\log R_{\rm CSM}$ grows from $14.7$ to $15.0$).

**Audit & Calibration on JG+24 `tab:models` ($N=20$):** Mass-conservation inspection of `tab:models` reveals two published-table nuances: (i) models `r1w7a–d` ($\log\dot{M}=-1.5$) list $\log\rho_{14}=-12.5$ rather than $-11.5$, whereas their listed $M_{\rm CSM}=0.21, 0.40, 0.75, 1.50\,M_\odot$ match $\log\rho_{14}=-11.5$ to within $5\text{--}10\%$; (ii) `Dessart+23` `m1em*` models report the outer computational box ($10^{16}$ cm) rather than the dense inner-shell edge ($\sim 5\times 10^{14}$ cm), and `m1em0` lists $\log\dot{M}=1.0$ for $0.0$. Calibrating strictly on the 11 confined-wind `r1w*` models with fixed $R_\star = 500\,R_\odot$ ($3.48\times 10^{13}$ cm) and $\kappa_{\rm es} = 0.34\,\mathrm{cm^2\,g^{-1}}$ yields:
- **$\tau_{\rm crit} = 2.301$, $v_{\rm sh} = 9000\,\mathrm{km\,s^{-1}}$**, with **$\mathrm{RMSE} = 0.168$ dex** across all 11 `r1w*` models (including scale-height models `r1w5h/r1w5r`) and **$\mathrm{RMSE} = 0.098$ dex** across the 8 pure $r^{-2}$ wind models (`r1w6–r1w7d`, spanning $t_{\rm IIn}=3.5\text{--}35$ d and $M_{\rm CSM}=0.030\text{--}1.50\,M_\odot$).
- All 5 quiescent upper-limit models (`r1w1`, `r1w1h`, `r2w1`, `m1em5`, `m1em4`) predict $t_{\rm IIn} = 0.0\,\mathrm{d} < t_{\rm ul}$ (Fig. 2A).

---

## 2. Hierarchical Flash-Visibility Forward Model, Convergence, & Model Selection

### 2.1 Exact Split-Domain Fubini Likelihood & Outcome-Blind Detectability

For each SN $i \in \{1,\dots,127\}$ in Bruch et al. (2023)'s normal Type II sample, we observe first-spectrum phase $t_{1,i} = \mathrm{Date1sp}_i$, explosion-epoch uncertainty $\sigma_{0,i} = \mathrm{e\_EED}_i$, binary detection indicator $y_i \in \{0,1\}$, spectroscopic detection efficiency $p_{{\rm det},i}$, and (for the 18 flashers in Table 5) exact interval-censored disappearance brackets $[t_{{\rm last},i}, t_{{\rm no},i}]$. With true phase $t_{\rm obs} + \epsilon_i$, $\epsilon_i \sim \mathcal{N}(0, \sigma_{0,i}^2)$, directly integrating over $\tau = e^u$ suffers quadrature aliasing when $\sigma_{0,i} \ll \sigma_{\ln\tau}$ (e.g., $\sigma_{0,i} = 0.003$ d for `SN 2018grf`). Applying **Fubini's theorem** to swap the order of integration evaluates the $\tau$ integral analytically via the exact CDF $F(\cdot \mid \mu_{\ln}, \sigma_{\ln})$ first, and integrates over $\epsilon_i$ on the corner-free positive domain $[\max(-6.5\sigma_{0,i}, -t), +6.5\sigma_{0,i}]$ using precomputed Gauss-Legendre nodes:
- Non-detection ($y_i = 0$): $P_i(\theta) = 1 - p_{{\rm det},i}\left(1 - \mathbb{E}_{\epsilon_i}[F(t_{1,i}+\epsilon_i)]\right)$,
- Interval-censored detection ($y_i = 1$, bracketed): $P_i(\theta) = p_{{\rm det},i}\,\mathbb{E}_{\epsilon_i}\!\left[F(t_{{\rm no},i}+\epsilon_i) - F(t_{{\rm last},i}+\epsilon_i)\right]$,
- Right-censored detection ($y_i = 1$, unbracketed): $P_i(\theta) = p_{{\rm det},i}\left(1 - \mathbb{E}_{\epsilon_i}[F(t_{1,i}+\epsilon_i)]\right)$.

For the two-component mixture (`M1`), $\mathcal{L}_i = (1 - f_{\rm CSM}) P_{i,\rm quiet} + f_{\rm CSM} P_i(\mu_{\ln}, \sigma_{\ln})$ with $\tau_{\rm quiet} = 0.05$ d; for the continuous log-normal (`M2`), $f_{\rm CSM} \equiv 1$; for the truncated power-law (`M3`), $p(\tau) \propto \tau^{-\gamma}$ on $[0.3\,\mathrm{d}, \tau_{\max}]$.

We evaluate three explicit spectroscopic detectability models:
- **`D1` (Primary, strictly outcome-blind SNR-calibrated):** At $\delta t_1 < 2.0$ d, Bruch+23 tabulates `Inst` and `SEDm_SNR` symmetrically for **all 24/24 SNe II** (13 SEDm spectra in `table3`, where logistic $p_{\rm det}(\mathrm{SNR}) = [1 + \exp(-(\mathrm{SNR}-12)/2.5)]^{-1}$ matches the observed 0/7 flash detections at $\mathrm{SNR}\le 12.6$ vs. 3/6 at $\mathrm{SNR}\ge 15.5$, plus 11 medium/high-resolution spectra assigned $p_{\rm det}=0.98$). For $\delta t_1 \ge 2.0$ d, Bruch+23 `table2` only lists `Inst` for flashers; to eliminate any outcome-dependent leakage, `D1` ignores `Inst` at $\delta t_1 \ge 2.0$ d and applies the **identical** empirical $46\%/54\%$ med-res/SEDm mixture with magnitude-scaled SNR from `m_at_1sp` symmetrically to both $y=0$ and $y=1$ SNe. Because the 13-point `table3` `SNR(m)` scatter has weak linear correlation (Pearson $r = -0.394, p = 0.183$; Spearman $\rho = -0.324, p = 0.280$), we explicitly bracket `D1` with `D0` and `D2` below.
- **`D0` (Ideal-spectrograph lower-bound floor):** $p_{{\rm det},i} \equiv 1$ for all 127 SNe (zero SNR assumptions).
- **`D2` (Strict clean subsample):** Drops the 7 known low-SNR ($\mathrm{SNR} < 15$) SEDm objects ($N=120$, $p_{\rm det}\equiv 1$).

### 2.2 Numerical Convergence & Synthetic Injection-Recovery Tables

**Table 1A — Split-Domain Gauss-Legendre Quadrature Convergence (`M1`, `D1`, $N=127$; relying on $N_{\rm GL}=24$, verified through $N_{\rm GL}=160$):**

| $N_{\rm GL}$ | $\ln\mathcal{L}(\theta_{\rm ref})$ | $\ln\mathcal{L}_{\rm MLE}$ | $\hat{f}_{\rm CSM,MLE}$ | $\hat{\mu}_{\ln,\rm MLE}$ | $\hat{\sigma}_{\ln,\rm MLE}$ |
|---:|---:|---:|---:|---:|---:|
| 10 | $-72.092799$ | $-71.441854$ | $0.801193$ | $0.996931$ | $0.928460$ |
| 20 | $-71.680170$ | $-70.901596$ | $0.814282$ | $0.985049$ | $0.953782$ |
| 40 | $-71.680170$ | $-70.901579$ | $0.814284$ | $0.985043$ | $0.953786$ |
| 80 | $-71.680170$ | $-70.901579$ | $0.814284$ | $0.985044$ | $0.953786$ |
| 160 | $-71.680170$ | $-70.901579$ | $0.814284$ | $0.985044$ | $0.953785$ |

**Table 1B — Deterministic `emcee` MCMC Chain-Length Convergence (`M1`, `D1`, 24 walkers, explicit RNG seed; relying on 6,000 steps, verified to 12,000 steps):**

| $N_{\rm steps}$ (burn) | $f_{\rm CSM}$ median [68% CI] | $\tau_{\rm med}$ (d) | $\sigma_{\ln\tau}$ | $\max \hat{R}$ | ESS | WAIC |
|---:|---:|---:|---:|---:|---:|---:|
| 2,000 (400) | $0.806$ [$0.679, 0.916$] | $2.63$ | $1.01$ | $1.0319$ | $1046$ | $147.01$ |
| 6,000 (1,200) | $0.802$ [$0.678, 0.915$] | $2.63$ | $1.01$ | $1.0137$ | $2569$ | $147.17$ |
| 12,000 (2,400) | $0.803$ [$0.679, 0.915$] | $2.61$ | $1.02$ | $1.0051$ | $5096$ | $147.21$ |

*(Posterior medians agree to $\Delta f_{\rm CSM} \le 0.004$ across all chain lengths, with $\max\hat{R} = 1.0051$ and $\mathrm{ESS} = 5096$ at 12,000 steps.)*

**Table 1C — Deterministic Bayes Factor Grid Convergence & Synthetic Injection-Recovery (50 trials $\times$ 3 regimes on exact $N=127$ Bruch+23 cadence/SNR):**
- Bayes factor $\ln B_{12} = \ln(Z_{M1}/Z_{M2})$: `D1` grid $20^3 \to 30^3$ gives $-0.166 \to -0.170$ (converged to $0.004$); `D0` grid $25^3$ gives $+1.652$.
- Synthetic injection-recovery (non-informative follow-up cadence $t_1 + [0, 1.5, 3.5, 6.5, 11, 18, 30]$ d):
  - $f_{\rm true} = 0.35, \tau_{\rm med} = 3.00$ d $\rightarrow \hat{f}_{\rm med} = 0.343$ (IQR $[0.257, 0.472]$, bias $-0.007$), $\hat{\tau}_{\rm med} = 3.04$ d;
  - $f_{\rm true} = 0.70, \tau_{\rm med} = 3.00$ d $\rightarrow \hat{f}_{\rm med} = 0.666$ (IQR $[0.586, 0.794]$, bias $-0.034$), $\hat{\tau}_{\rm med} = 2.97$ d;
  - $f_{\rm true} = 1.00, \tau_{\rm med} = 1.50$ d $\rightarrow \hat{f}_{\rm med} = 0.999$ (IQR $[0.999, 0.999]$, bias $-0.001$), $\hat{\tau}_{\rm med} = 1.57$ d.

### 2.3 Model Comparison, Detectability, and Epoch-Cutoff Sensitivity

**Table 2 — Competing Population Models & Detectability / Label Sensitivity ($N=127$ Bruch+23 SNe II, magnitude-limited frame):**

| Model / Variant | $N$ | $f_{\rm CSM}$ [68% CI] | $\tau_{\rm med}$ (d) | $f(\tau \ge 1\,\mathrm{d})$ | $f(\tau \ge 2\,\mathrm{d})$ | $f(\tau \ge 5\,\mathrm{d})$ | BIC$^\dagger$ | WAIC$^\dagger$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`M1` Mixture (`D1` primary)** | 127 | **$0.803^{+0.112}_{-0.124}$** | **$2.61$** | **$0.646^{+0.087}_{-0.091}$** | **$0.474^{+0.077}_{-0.076}$** | **$0.207^{+0.050}_{-0.045}$** | $156.34$ | $147.21$ |
| `M2` Continuous Log-Normal (`D1`) | 127 | $\equiv 1.000$ | $1.90$ | $0.706^{+0.093}_{-0.104}$ | $0.482^{+0.083}_{-0.080}$ | $0.206^{+0.050}_{-0.042}$ | $153.91$ | $148.28$ |
| `M3` Truncated Power-Law (`D1`, MLE) | 127 | $0.883$ ($\gamma=1.06$) | $\tau_{\max}=17.3$ | — | — | — | $157.41$ | — |
| `M1` Mixture (`D0` ideal floor) | 127 | $0.656^{+0.141}_{-0.127}$ | $2.15$ | $0.485^{+0.079}_{-0.079}$ | $0.339^{+0.061}_{-0.059}$ | $0.140^{+0.035}_{-0.031}$ | $165.19$ | $156.11$ |
| `M2` Continuous Log-Normal (`D0`) | 127 | $\equiv 1.000$ | $0.87$ | $0.465^{+0.071}_{-0.069}$ | $0.301^{+0.050}_{-0.048}$ | $0.136^{+0.032}_{-0.029}$ | $166.02$ | $160.42$ |
| `M1` Mixture (`D2` drop $\mathrm{SNR}<15$) | 120 | $0.765^{+0.122}_{-0.134}$ | $2.14$ | $0.572^{+0.087}_{-0.087}$ | $0.395^{+0.068}_{-0.066}$ | $0.155^{+0.038}_{-0.034}$ | $154.21$ | $145.55$ |
| `M1` Mixture (`D1`, strict `yes`-only) | 127 | $0.746^{+0.133}_{-0.140}$ | $2.60$ | $0.591^{+0.095}_{-0.095}$ | $0.434^{+0.079}_{-0.075}$ | $0.193^{+0.048}_{-0.043}$ | $153.14$ | $143.96$ |

*$^\dagger$Information criteria (`BIC`, `WAIC`) are strictly comparable only among models sharing the identical data labels and detectability model (i.e., `M1`/`M2`/`M3` within `D1`, or `M1`/`M2` within `D0`), not across `D1` vs. `D0` vs. `D2` ($N=120$) or strict `yes`-only labels.*

**Table 3 — First-Spectrum Epoch-Cutoff Sensitivity (`M1`, `D1`, showing stability from `<2 d` through full sample):**

| Epoch Cut | $N$ | $N_{\rm flash}$ | Raw Fraction | Inferred $f_{\rm CSM,mag}$ [68% CI] | $\tau_{\rm med}$ (d) | $f(\tau \ge 1\,\mathrm{d})$ | $f(\tau \ge 2\,\mathrm{d})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\delta t_1 < 2$ d | 24 | 10 | $41.7\%$ | $0.740^{+0.138}_{-0.152}$ | $1.96$ | $0.554$ | $0.348$ |
| $\delta t_1 < 3$ d | 46 | 17 | $37.0\%$ | $0.763^{+0.122}_{-0.136}$ | $2.28$ | $0.639$ | $0.424$ |
| $\delta t_1 < 5$ d | 62 | 20 | $32.3\%$ | $0.769^{+0.120}_{-0.124}$ | $2.32$ | $0.649$ | $0.438$ |
| $\delta t_1 < 10$ d | 86 | 24 | $27.9\%$ | $0.795^{+0.116}_{-0.124}$ | $2.47$ | $0.642$ | $0.459$ |
| **All 127 SNe II** | **127** | **26** | **$20.5\%$** | **$0.800^{+0.113}_{-0.119}$** | **$2.64$** | **$0.647$** | **$0.477$** |

Notice that while the *raw* flash fraction drops by more than $2\times$ ($41.7\% \to 20.5\%$) as later spectra are added, our forward visibility model stabilizes monotonically at $f_{\rm CSM,mag} \approx 0.74\text{--}0.80$ and $f(\tau \ge 1\,\mathrm{d}) \approx 0.64\text{--}0.65$ from $\delta t_1 < 3$ d through all 127 SNe (Fig. 1A).

---

## 3. Reconciling Bruch+23, Jacobson-Galán+24, Hinds+25, and POISE+26

A central puzzle in the 2023–2026 literature is why Bruch et al. (2023) observed flash features in $58.8\%$ ($10/17$) of their golden $<2$ d ZTF sample yet reported no significant photometric brightness excess (inferring optically thin CSM), whereas Jacobson-Galán et al. (2024) and Mendez-Llorca et al. (2026) find flashers to be $\sim 1.3$ mag brighter in $g/U/\mathrm{UV}$, and Hinds et al. (2025) find $67 \pm 6\%$ magnitude-limited vs. $36^{+5}_{-7}\%$ volume-corrected CSM incidence ($M_{\rm CSM} \ge 10^{-2.5}\,M_\odot$).

Our joint analysis of Bruch+23's full 120,300-row forced-photometry catalog (`table1`), JG+24 (74 SNe II), and POISE+26 (86 SNe II) resolves this quantitatively through **three compounding observational mechanisms**:

1. **Duration–Luminosity Stratification inside Bruch+23 Itself:** Splitting Bruch+23's 127 normal SNe II by spectral phase reveals that **long-lived flashers ($\delta t_1 \ge 2$ d, $n=16$)** have median $M_{g,\rm pk} = -18.06$ vs. $-17.52$ for non-flashers ($n=99$ with $g$-band peak; **$\Delta M_g = -0.55$ mag, Mann-Whitney $p = 0.0195$**) and sit at larger distance modulus ($\mu = 36.25$ vs. $35.07$ for $<2$ d flashers), whereas `<2 d` flashers ($n=10$) mix compact weak flashers ($\tau \sim 1\text{--}2$ d) with closer SNR-selected events ($\mu = 35.07$ vs. $35.67$ for golden-17 non-flashers, $\Delta\mu = -0.60$ mag; $-0.51$ mag across all 24 $<2$ d SNe II). Across Bruch+23 Table 5, flash duration $\tau$ correlates directly with $r$-band peak brightness (**Spearman $\rho = -0.563, p = 0.015, n=18$ SNe II**; $\rho = -0.601, p = 0.0065, n=19$ including SN IIb).
2. **Host-Extinction Omission:** Bruch+23 `table1` absolute magnitudes exclude host-galaxy extinction. In JG+24 (which applies host reddening corrections), Gold flashers exhibit $2\times$ higher median $E(B-V)_{\rm host} = 0.155$ mag vs. $0.080$ mag in Control, and two Bruch+23 flashers (`SN 2018cyg`, `SN 2018gts`) show extreme optical reddening ($g-r = +1.03$ and $+0.91$ mag). Once host extinction is accounted for, JG+24 Class 1/2 flashers ($n=26$) have median $M_g = -18.64$ vs. $-17.27$ for Control (**$\Delta M_g = -1.36$ mag**), Class 3 ($n=7$) sit at $-17.82$ (**$\Delta M_g = -0.55$ mag**), with duration-luminosity slope $-0.43 \pm 0.31$ mag/dex (Fig. 1B); independently, POISE+26 finds Class 1/2 median $M_g = -18.14$ ($n=26$) vs. $-16.79$ for non-flashers ($n=18$, **$\Delta M_g = -1.36$ mag**) and $-17.15$ for Class 3/Ledge ($n=25$).
3. **Malmquist ($V_{\max}$) Volume Selection Bias:** In a flux-limited survey ($\langle V/V_{\max}\rangle = 0.480 \pm 0.035$ in Bruch+23 at $m_{{\rm pk},r} \le 18.5$ mag, $N=64$, confirming Euclidean completeness to $18.5$ mag), a luminosity boost $\Delta M_g(\tau) < 0$ inflates survey volume by $B(\tau) = 10^{-0.6\,\gamma_{\rm sel}\Delta M_g(\tau)}$, shifting both the observed CSM fraction ($f_{\rm vol} = f_{\rm mag}/[f_{\rm mag} + B_{\rm eff}(1 - f_{\rm mag})]$) and the apparent duration distribution toward longer $\tau$.

**Table 4 — Malmquist / $1/V_{\max}$ Volume-Correction Sensitivity (`D1` primary & `D0` floor):**

| Volume-Correction Prescription | $B_{\rm eff}$ | `D1` $f_{\rm vol}$ [68% CI] | `D1` $\tau_{\rm vol,med}$ (d) | `D1` $f_{\rm vol}(\tau \ge 2\,\mathrm{d})$ | `D0` $f_{\rm vol}$ [68% CI] |
|---|---:|---:|---:|---:|---:|
| Uncorrected Bruch+23 ($\Delta M = -0.31$ mag) | $1.53$ | $0.730^{+0.136}_{-0.147}$ | $2.61$ | $0.429^{+0.085}_{-0.082}$ | $0.552^{+0.163}_{-0.123}$ |
| POISE+26 population avg ($\Delta M = -0.75$ mag) | $2.82$ | $0.596^{+0.183}_{-0.163}$ | $2.61$ | $0.350^{+0.099}_{-0.085}$ | $0.401^{+0.176}_{-0.111}$ |
| JG+24 $\tau$-coupled ($\gamma_{\rm sel} = 0.7$) | $3.10$ | $0.570^{+0.198}_{-0.166}$ | $2.17$ | $0.294^{+0.090}_{-0.076}$ | $0.389^{+0.184}_{-0.119}$ |
| **JG+24 $\tau$-coupled (full Euclidean $\gamma_{\rm sel}=1.0$)** | **$5.00$** | **$0.453^{+0.223}_{-0.160}$** | **$2.01$** | **$0.219^{+0.092}_{-0.065}$** | **$0.286^{+0.178}_{-0.099}$** |
| Direct dust-corrected empirical $1/V_{\max}$ (Bruch+23, $\mathrm{ESS}=39.3$) | — | — (low-$\tau$ tail) | $1.53$ | **$0.371$** ($0.215$ for $\ge 3$ d) | — |

Crucially, because sub-luminous / low-$\tau$ flashers (`SN 2020afdi`, `SN 2018fif`) exist at $\tau \sim 1.3\text{--}1.6$ d, dust-corrected empirical $1/V_{\max}$ shifts $\tau_{\rm med}$ down from $2.61$ to $1.53$ d and yields $f_{\rm vol}(\tau \ge 2\,\mathrm{d}) = 37.1\%$, aligning closely with our parametric inversion and Hinds et al. (2025) (Fig. 1C).

---

## 4. Physical CSM Distributions, Self-Consistent Radial Density Slope $s$, and Cross-Code Systematics

Propagating our posterior $(\tau, f_{\rm CSM})$ draws (400 posterior draws $\times$ 500 physical realizations each, with exact per-draw Gauss-Hermite $B_{\rm eff}$ ensuring $f_{\rm vol} = 0.453$ matches Table 4 identically) through the calibrated optical-depth physics ($\tau_{\rm crit} = 2.301 \pm 0.16$ dex, $v_{\rm sh} = 9000\,\mathrm{km\,s^{-1}} \pm 12\%$, outer-edge ratio $\eta_R = R_{\rm CSM}/R_{\rm sh}(t_{\rm IIn}) \sim \mathrm{LogNormal}(\ln 1.45, 0.22^2)$ calibrated to `r1w6–r1w7c`) yields the physical CSM distributions in Table 5A.

**Table 5A — Inferred Physical Confined-CSM Distributions & Cumulative Threshold Fractions (Type II SNe):**

| Frame & Density Slope | Cond. $\log_{10}\rho_{14}$ ($\mathrm{g\,cm^{-3}}$) | Cond. $\log_{10}\dot{M}_{50}$ ($\dot{M}_{10}$) | Cond. $\log_{10}R_{\rm CSM}$ (cm) | Cond. $\log_{10}M_{\rm CSM}$ ($M_\odot$) | $f(M_{\rm CSM}\ge 10^{-2.5}, R<10^{15})$ | $f(M_{\rm CSM}\ge 10^{-2.5})$ | $f(\rho_{14}\ge 10^{-13})$ | $f(\rho_{14}\ge 10^{-12})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mag-limited, $s=2.0$ | $-12.21^{+0.51}_{-0.45}$ | $-2.21$ ($-2.91$) | $14.55^{+0.41}_{-0.37}$ | $-1.89^{+0.85}_{-0.82}$ | $0.496^{+0.083}_{-0.078}$ | $0.609^{+0.086}_{-0.086}$ | $0.783^{+0.107}_{-0.107}$ | $0.263^{+0.054}_{-0.043}$ |
| **Vol-corr (JG24), $s=2.0$** | **$-12.30^{+0.50}_{-0.45}$** | **$-2.30$ ($-3.00$)** | **$14.46^{+0.40}_{-0.35}$** | **$-2.10^{+0.85}_{-0.79}$** | **$0.269^{+0.124}_{-0.087}$** | **$0.306^{+0.134}_{-0.089}$** | **$0.427^{+0.255}_{-0.131}$** | **$0.119^{+0.053}_{-0.034}$** |
| Vol-corr (POISE), $s=2.0$ | $-12.21^{+0.51}_{-0.46}$ | $-2.21$ ($-2.91$) | $14.55^{+0.40}_{-0.38}$ | $-1.90^{+0.85}_{-0.82}$ | $0.374^{+0.113}_{-0.098}$ | $0.457^{+0.129}_{-0.113}$ | $0.582^{+0.203}_{-0.145}$ | $0.199^{+0.058}_{-0.049}$ |
| Vol-corr (JG24), $s=0.0$ | $-13.08^{+0.52}_{-0.50}$ | $-3.08$ ($-3.78$) | $14.46^{+0.40}_{-0.35}$ | $-2.36^{+0.80}_{-0.72}$ | $0.220^{+0.088}_{-0.073}$ | $0.259^{+0.102}_{-0.079}$ | $0.201^{+0.155}_{-0.092}$ | $0.008^{+0.015}_{-0.006}$ |
| Vol-corr (JG24), $s=1.5$ | $-12.51^{+0.41}_{-0.32}$ | $-2.51$ ($-3.21$) | $14.46^{+0.39}_{-0.36}$ | $-2.19^{+0.82}_{-0.76}$ | $0.253^{+0.114}_{-0.081}$ | $0.293^{+0.127}_{-0.090}$ | $0.427^{+0.252}_{-0.136}$ | $0.052^{+0.023}_{-0.017}$ |
| Vol-corr (JG24), $s=3.0$ | $-11.93^{+0.82}_{-0.73}$ | $-1.93$ ($-2.63$) | $14.46^{+0.40}_{-0.35}$ | $-1.81^{+0.96}_{-0.92}$ | $0.308^{+0.153}_{-0.098}$ | $0.346^{+0.160}_{-0.104}$ | $0.427^{+0.236}_{-0.135}$ | $0.239^{+0.105}_{-0.073}$ |

**Table 5B — Self-Consistent Radial Density-Slope $s$ Test on JG+24 Day-50 Swept-Shell Masses ($N=21$ Detected $M_{\rm CDS}$):**
For each slope $s \in \{0.0, 1.5, 2.0, 2.5, 3.0, 4.0\}$ and each flasher $i$, we solve $\tau_{\rm es}(R_{\rm sh}(t_{{\rm IIn},i})) = \tau_{\rm crit} = 2.301$ **self-consistently** for $\rho_{14,i}(s)$ and integrate $M_{{\rm CSM},i}(s) = \int_{R_\star}^{R_{{\rm CSM},i}} 4\pi r^2 \rho_i(r)\,dr$ with $R_{{\rm CSM},i} = \eta_R R_{\rm sh}(t_{{\rm IIn},i})$ (baseline $\eta_R = 1.50, R_\star = 500\,R_\odot$). Because day-50 $M_{\rm CDS}$ (inferred from H$\alpha$ $V_{\max}$ at $R_{50}\approx 3.9\times 10^{15}$ cm) sweeps up the confined CSM plus any outer wind, mass conservation requires mildly positive $\log_{10}(M_{\rm CDS}/M_{\rm CSM}) \gtrsim 0$ without excessive shortfall or inner-pileup overshoot (Fig. 2B). Note that Spearman $r = 0.403$ ($p = 0.070$) is identical across $s$ because $M_{\rm CSM}(s)$ is strictly monotonic in $t_{\rm IIn}$ at fixed $(\eta_R, v_{\rm sh}, R_\star)$.

| Slope $s$ | Baseline ($\eta_R=1.50, R_\star=500\,R_\odot$): Med $\log_{10}\!\left(\frac{M_{\rm CDS}}{M_{\rm CSM}}\right)$ | IQR (dex) | RMSE (dex) | Med $M_{\rm CSM}$ ($M_\odot$) | Med $\log_{10}\rho_{14}$ | Sensitivity Range across $(\eta_R, R_\star)^\ddagger$: Med Ratio (dex) | Sensitivity Range: RMSE (dex) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $+0.82$ | $0.71$ | $1.05$ | $0.015$ | $-13.47$ | $+0.72 \text{ to } +0.82$ | $0.99 \text{ to } 1.05$ |
| $1.5$ | $+0.68$ | $0.71$ | $0.93$ | $0.023$ | $-12.43$ | $+0.57 \text{ to } +0.69$ | $0.86 \text{ to } 0.94$ |
| **$2.0$** | **$+0.58$** | **$0.72$** | **$0.87$** | **$0.029$** | **$-12.09$** | **$+0.45 \text{ to } +0.62$** | **$0.80 \text{ to } 0.89$** |
| **$2.5$** | **$+0.45$** | **$0.76$** | **$0.79$** | **$0.042$** | **$-11.75$** | **$+0.30 \text{ to } +0.51$** | **$0.73 \text{ to } 0.82$** |
| **$3.0$** | **$+0.27$** | **$0.86$** | **$0.72$** | **$0.070$** | **$-11.41$** | **$+0.11 \text{ to } +0.35$** | **$0.71 \text{ to } 0.74$** |
| $4.0$ | $-0.41$ | $1.10$ | $0.91$ | $0.317$ | $-10.73$ | $-0.56 \text{ to } -0.25$ | $0.84 \text{ to } 1.01$ |

*$^\ddagger$Sensitivity grid spans $(\eta_R, R_\star/R_\odot) \in \{(1.25, 500), (1.50, 500), (2.00, 500), (1.50, 750)\}$.*

Uniform shells ($s=0$) leave a $+0.72\text{ to }+0.82$ dex ($5\text{--}6.6\times$) mass deficit relative to day-50 $M_{\rm CDS}$, whereas overly steep $s=4$ profiles overpredict $M_{\rm CDS}$ by $-0.25\text{ to }-0.56$ dex ($1.8\text{--}3.6\times$) via inner mass pile-up near $R_\star$ (violating $M_{\rm CDS} \ge M_{\rm CSM}$). **Wind-to-steep profiles $s \approx 2.0\text{--}3.0$** satisfy mass conservation with physically plausible outer-wind contributions and minimize RMSE robustly at $s=3.0$ (`0.71–0.74` dex) across the entire $(\eta_R, R_\star)$ sensitivity grid — completely consistent with the monotonic mass increase from $s=0$ to $s=3$ in Table 5A.

Across the three independent radiative-transfer codes tabulated in JG+24 ($N=39$), median systematic offsets are $-0.25$ dex (IQR $0.50$ dex) between CMFGEN spectral vs. photometric+duration fits, $-0.50$ dex (IQR $0.80$ dex) between Boian & Groh (2020) and CMFGEN, and $+2.0$ dex in $\rho_{14}$ (IQR $0.40$ dex) for Haynie & Piro (2021), whose grid saturates at compact high-density shells ($R_{\rm CSM,med} = 1.88\times 10^{14}$ cm vs. shock-swept median $3.15\times 10^{14}$ cm) — quantifying the compact-shell vs. extended-wind degeneracy when early UV/spectral persistence is omitted.

---

## 5. Ionization Visibility vs. CNO-Processed Composition (JG+24 $N=39$)

Across all 39 Gold+Silver flashers in JG+24 (Class 1: $n=20$, Class 2: $n=12$, Class 3: $n=7$), both H I and He II are detected in $39/39$ ($100\%$). Table 6 separates photoionization-state visibility from intrinsic elemental abundance:

**Table 6 — Ionization Species Detection Matrix & Physical Drivers (JG+24 $N=39$):**

| Ion | IP (eV) | Det / Tot | Class 1 | Class 2 | Class 3 | Det vs. Non-Det $\log\rho_{14}$ ($p$) | Det vs. Non-Det Phase (d, $p$) | Det vs. Non-Det $t_{\rm IIn}$ (d, $p$) | Det vs. Non-Det $\log\xi_{s=2}$ ($p$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| He I | 24.59 | 9 / 38 (23.7%) | 9/20 (45%) | 0/11 (0%) | 0/7 (0%) | $-12.0$ vs $-12.1$ ($0.015$) | $3.7$ vs $2.1$ ($0.048$) | $8.3$ vs $3.2$ ($1.4\times 10^{-5}$) | $3.59$ vs $3.92$ ($0.064$) |
| N III | 47.45 | 20 / 39 (51.3%) | 20/20 (100%) | 0/12 (0%) | 0/7 (0%) | $-11.95$ vs $-12.30$ ($4.5\times 10^{-6}$) | $2.7$ vs $2.1$ ($0.056$) | $5.7$ vs $2.6$ ($3.8\times 10^{-5}$) | $3.49$ vs $4.00$ ($1.4\times 10^{-4}$) |
| C III | 47.89 | 4 / 38 (10.5%) | 4/20 (20%) | 0/11 (0%) | 0/7 (0%) | $-12.0$ vs $-12.0$ ($0.64$) | $3.0$ vs $2.2$ ($0.45$) | $7.1$ vs $3.5$ ($0.021$) | $3.70$ vs $3.80$ ($0.45$) |
| C IV | 64.49 | 21 / 39 (53.8%) | 10/20 (50%) | 9/12 (75%) | 2/7 (29%) | $-12.0$ vs $-12.0$ ($0.76$) | $2.1$ vs $2.5$ ($0.21$) | $3.5$ vs $4.4$ ($0.89$) | $3.79$ vs $3.83$ ($0.46$) |
| N IV | 77.47 | 8 / 36 (22.2%) | 5/18 (28%) | 3/11 (27%) | 0/7 (0%) | $-12.0$ vs $-12.0$ ($0.53$) | $1.6$ vs $2.4$ ($0.043$) | $4.1$ vs $3.7$ ($0.79$) | $3.55$ vs $3.89$ ($0.12$) |

- **Ionization-parameter sequence:** Class 1, Class 2, and Class 3 monotonically increase in $\log_{10}\xi_{s=2} = 3.49 \to 3.87 \to 4.63$ while decreasing in $t_{\rm IIn}$ ($5.7 \to 3.3 \to 1.5$ d; Class 1 vs. 2 MW $p=0.0025$; Class 1+2 vs. 3 MW $p=3.3\times 10^{-4}$). Highest-IP `N IV` is preferentially detected at earlier epochs ($1.6$ vs. $2.4$ d, $p=0.043$), whereas lowest-IP `He I` emerges in dense, long-lived Class 1 cooling shells ($9/20$ vs. $0/11$ in Class 2, Fisher $p=0.0116$).
- **Composition (CNO-processing) test at matched ionization potential:** Because `N III` (47.45 eV) and `C III` (47.89 eV) have nearly identical ionization thresholds, pure photoionization at solar $\mathrm{N/C}$ cannot produce the observed 20-to-4 detection asymmetry (**16 `N III`-only, 4 both, 0 `C III`-only, 18 neither; exact McNemar $p = 3.05 \times 10^{-5}$**). Restricting strictly to `C IV`-absent objects (where Carbon is not ionized up to $\mathrm{C}^{3+}$) preserves the asymmetry (**9 `N III`-only, 1 both, 0 `C III`-only, 8 neither; exact McNemar $p = 3.91 \times 10^{-3}$**), providing population-level confirmation of CNO-processed (dredged-up, N-enriched) red supergiant envelopes feeding confined CSM.

---

## 6. Hydrogen-Rich vs. Stripped-Envelope Progenitors & Out-of-Sample Validation

- **Stripped-Envelope Visibility Shrinkage & Type IIb Inference:** From $t_{\rm IIn} \propto \kappa_{\rm es}/v_{\rm sh}$, substituting $\kappa_{\rm es,IIb} = 0.28\,\mathrm{cm^2\,g^{-1}}$ and $v_{\rm sh,IIb} = 13{,}000\,\mathrm{km\,s^{-1}}$ shrinks flash visibility by **$0.570\times$** in Type IIb (and **$0.407\times$** in H-free Type Ib/Ic with $\kappa_{\rm es,He}=0.20$) at fixed $(\rho_{14}, R_{\rm CSM})$. Marginalizing over our Type II duration posterior on Bruch+23's Type IIb real-infant sample ($N=10$; 6 with $\delta t_1 < 2$ d; 2 flashers: `SN 2018dfi` at $0.60$ d with $\tau=2.25$ d, `SN 2019ehk` at $1.47$ d) yields:
  - **Physics-scaled ($0.57\times$):** $f_{\rm IIb,mag} = 0.415^{+0.277}_{-0.221}$ (90% CI $[0.099, 0.857]$), ratio $f_{\rm IIb}/f_{\rm II} = 0.52^{+0.38}_{-0.27}$, $P(f_{\rm IIb} < f_{\rm II}) = 0.900$.
  - **Unscaled ($1.0\times$):** $f_{\rm IIb,mag} = 0.315^{+0.232}_{-0.172}$ (90% CI $[0.072, 0.712]$), ratio $f_{\rm IIb}/f_{\rm II} = 0.39^{+0.31}_{-0.21}$, $P(f_{\rm IIb} < f_{\rm II}) = 0.966$.
  - This agrees qualitatively with Jacobson-Galán et al. (2026, `2611.21742`, HST UV sample: 13 II, 4 IIb, 3 IIn, 1 SLSN-I), where most SNe II and IIb observed at $\delta t \sim 5\text{--}13$ d already sit in the low-density wind regime ($\dot{M}\sim 10^{-6}\,M_\odot\,\mathrm{yr}^{-1}$) after sweeping past any compact $<3\times 10^{14}$ cm CSM, and with recent H-free Type Ibn studies (`2606.18962` SN 2025kzr; `2612.35683` Ben-Ami & Arcavi 2026) showing dense He-rich shells ($M_{\rm CSM}\lesssim 0.5\,M_\odot$) in the rare interacting tail.
- **Total H-Rich Incidence (SN II + SN IIn):** In Bruch+23, $11/138$ ($8.0\%$) of H-rich real infants are sustained-interaction Type IIn SNe; adding them to the volume-corrected normal Type II fraction raises total H-rich dense-CSM incidence ($M_{\rm CSM}\ge 10^{-2.5}\,M_\odot$) by $\sim 5\text{--}8$ percentage points (depending on Type IIn volumetric rate $\sim 5\text{--}9\%$ of CCSNe).
- **Independent Out-of-Sample Cross-Validation (POISE 2026):** Evaluating our Bruch+23-fitted `M1` (`D1`) posterior on the 17 newly published 2021–2023 POISE Type II SNe with early classifications (median first-spectrum phase $2.5$ d, $p_{\rm det}=0.95$ for high-SNR POISE spectra, zero overlap with Bruch+23) predicts **$6.9^{+1.1}_{-1.0}$ flashers** ($40.5\%$), matching the observed **6 Class 1/2** (**9** including 3 Ledge/weak-CSM events).

![Figure 1: Flash-feature visibility forward model, duration-luminosity coupling, and magnitude-limited vs. volume-corrected reconciliation.](fig1_flash_visibility_reconciliation.png)

![Figure 2: HERACLES/CMFGEN calibration, self-consistent radial density slope s test against M_CDS, and ionization vs. CNO-composition stratification.](fig2_csm_structure_and_composition.png)

---

## 7. Scope, Weakest Step, and What Remains Open

- **Exact Scope:** Local-universe ($z \lesssim 0.08$) optical-survey Type II and Type IIb CCSNe under spherical CSM geometry and single power-law $\rho \propto r^{-s}$ radial profiles inside $R_{\rm CSM} \lesssim 3\times 10^{15}$ cm.
- **Weakest Step:** (1) Per-event host-galaxy extinction is absent from Bruch+23 `table1` and spectroscopic SNR is only tabulated for the 13 `<2 d` SEDm spectra (`table3`, where `SNR(m)` scatter gives Pearson $r=-0.394, p=0.183$), requiring either our outcome-blind `D1` detectability model or the `D0` ideal floor ($f_{\rm CSM,mag} \in [0.656, 0.803]$) and relying on JG+24/POISE+26 host-extinction-corrected $\Delta M_g(t_{\rm IIn})$ for the parametric Malmquist inversion (leading to the broad $f_{\rm vol} = 0.29\text{--}0.60$ range across `D0/D1` and $\Delta M_g$ prescriptions, though $f_{\rm vol}(M_{\rm CSM}\ge 10^{-2.5}\,M_\odot, R<10^{15}\,\mathrm{cm}) = 0.269\text{--}0.374$ is much tighter); (2) spherical symmetry neglects clumpy/equatorial/ring-like CSM geometries highlighted in 2D/3D modeling (`2609.13540`), which can alter the $\tau_{\rm es}$–$M_{\rm CSM}$ mapping by factors of $\sim 2$, and the self-consistent density-slope test assumes a single power law over $[R_\star, \eta_R R_{\rm sh}(t_{\rm IIn})]$ rather than two-zone (inner exponential scale-height + outer wind) profiles.
- **What Remains Open:** (1) Resolving bimodal ($f_{\rm CSM} < 1$) vs. universal continuous ($f_{\rm CSM} = 1$) RSG confined-CSM distributions requires $\gtrsim 100$ SNe II with high-SNR ($\ge 20$) spectroscopy within $\delta t_1 < 0.5\text{--}1.0$ d plus host-extinction-corrected $1/V_{\max}$ completeness; (2) H-free Type Ib/Ic confined-CSM ubiquity remains unconstrained by optical flash spectroscopy because their $0.41\times$ visibility shrinkage demands sub-day UV/optical triggers (e.g., ULTRASAT/UVEX + Rubin/LSST); (3) direct 3D multi-group radiation-hydrodynamic inversion of non-spherical/two-component CSM density profiles and late-time dust/X-ray/radio echoes.

---

## References (All Opened and Read)

- Ben-Ami, S., & Arcavi, I. (2026), `arXiv:2612.35683` (*Physical Properties of Type Ibn Supernovae and of Their Progenitor Circumstellar Material from Bolometric Light Curve Modeling*).
- Bruch, R. J., Gal-Yam, A., Yaron, O., et al. (2023), *ApJ*, 952, 119, `arXiv:2212.03313` (VizieR `J/ApJ/952/119`).
- Chen, W.-Y., Chen, K.-J., Maeda, K., & Röpke, F. K. (2026), `arXiv:2609.13540` (*Observable Signatures of Supernova Shock Breakout in Confined Circumstellar Medium*).
- de Wet, S., Leloudas, G., et al. (2026), *A&A*, `doi:10.1051/0004-6361/202661498`, `arXiv:2606.18962` (*The flash-ionised SN Ibn 2025kzr*).
- Hinds, K.-R., Perley, D. A., Sollerman, J., et al. (2025), *MNRAS*, 541, 135, `arXiv:2503.19969`.
- Jacobson-Galán, W. V., Dessart, L., Davis, K. W., et al. (2024), *ApJ*, 970, 189, `arXiv:2403.02382` (*Final Moments II*).
- Jacobson-Galán, W. V., Yete, R. J., Dessart, L., et al. (2026), `arXiv:2611.21742` (*Flash UV Spectroscopy: Decoding the Ultraviolet Diversity of Young Core-Collapse Supernovae with HST*).
- Mendez-Llorca, A., Folatelli, G., Gutiérrez, C. P., et al. (2026), `arXiv:2610.23852` (*Flashing with colours: Photometric indicators of an early interaction in type II supernovae*, POISE).
- Modjaz, M., Gutiérrez, C. P., & Arcavi, I. (2019), *Nature Astronomy*, 3, 717, `arXiv:1908.02476`.
- Silva-Farfán, J., Förster, F., Moriya, T. J., et al. (2024), `arXiv:2404.12620`.
- Wang, Z.-Y., Sun, N.-C., Xi, Q., et al. (2026), `arXiv:2612.31582` (*Flash spectroscopy of three Type II-P supernovae: pre-supernova mass loss from partially stripped progenitors*).

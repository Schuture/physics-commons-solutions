# PC-008073: Secular Dipole-Field Evolution in Ordinary Isolated Radio Pulsars

## 1. Executive Summary & Exact Scope

Using an exact analytic magneto-rotational reduction of the force-free pulsar spin-down and obliquity-alignment equations (Spitkovsky 2006; Philippov et al. 2014), an exact singularity-free 2D deterministic Liouville-pushforward inhomogeneous Poisson likelihood on the official **ATNF Pulsar Catalogue v2.9.0** ($N = 2{,}220$ cleaned isolated ordinary radio pulsars), and a conditional kinematic-age likelihood on all 35 core (and 39 full) kinematic-age pulsars from **Tokareva & Biryukov (Nov 2026, `arXiv:2611.38210`, Table 1)** — which cancels all purely $(P,\dot{P})$-dependent radio visibility factors identically while retaining the true-angle beaming factor $f_{\rm TM98}(P,\alpha)$ inside both $\alpha$-integrals over the $\sigma_\alpha = 5^\circ$ obliquity errors — we confront the 2022–2026 dipole-field decay models, extend Igoshev's (2019, `arXiv:1810.12922`) kinematic-age likelihood to measured obliquities with force-free alignment and joint ATNF coupling, and quantitatively partition the roles of dipole field decay, inclination alignment, and radio visibility/death-valley selection.

### Main Quantitative Findings

1. **Exact Analytic Bounds & Singularity-Free Liouville Pushforward ([pulsar_physics.py](pulsar_physics.py)):**
   - For Philippov force-free spin-down + alignment ($k_0=k_1=k_2=1$) under any dipole-field evolution law $B(t)$ with magnetic fluence age $T(t) \equiv \int_0^t [B(t')/B(t)]^2\,dt'$, we verify symbolically (SymPy) and against `DOP853` ODEs ($<4.3\times 10^{-12}$) and 3×3 finite differences ($<2.5\times 10^{-6}$):
     - **Alignment Ceiling:** Inclination alignment alone can shift $\log_{10}(P\dot{P})$ by at most $\log_{10}(1 + k_1/k_0) = \mathbf{0.3010\text{ dex}}$ ($0.1505$ dex in $B_{\rm eff}$), bounding its direct dynamical contribution.
     - **Backward-Consistency Fluence Ceiling:** Physical birth states ($P_0 > 0, \sin^2\alpha_0 \le 1$) require $T(t)/\tau_{\rm ch} < \theta_{\max}(\sin^2\alpha) = \frac{x(1+x)}{(1-x)^2}(\frac{1}{x}+\ln x - 1) \in [0.8961, 1.0000] \le 1$ (exact minimum $0.896128$ at $x \approx 0.223$, $\alpha \approx 28.2^\circ$).
     - **Exact Liouville Cancellation Identity:** The exact 3×3 pushforward Jacobian $\left|\frac{\partial(\ln P_0,\ln B_0,\alpha_0)}{\partial(\ln P,\ln\dot{P},\alpha)}\right|_t = \frac{1}{2}J_B(B,t)(\tan\alpha_0/\tan\alpha)^3$ ($k_2=1$) and $\frac{1}{2}J_B(B,t)(P/P_0)^2$ ($k_2=0$) cancels all boundary singularities identically upon changing variable from $t$ to $\alpha_0$ (or $\ln P_0$), verified against the analytic M0 ($k_2=0$) CDF to **$4.15\times 10^{-11}$** and independent $N=2\times 10^6$ forward Monte Carlo simulations to **$-0.020\%$ ($+0.19\sigma$)** for M1 and **$+0.082\%$ ($-0.80\sigma$)** for M3b.

2. **Conditional Kinematic-Age Constraints, True-Angle Beaming Factor & Single-Pulsar Sensitivity ([kinematic_bounds.py](kinematic_bounds.py)):**
   - Under our separable present-day radio visibility models $W_{\rm vis}(P,\dot{P},\alpha) = W_{P,\dot{P}}(P,\dot{P})\,f_{\rm TM98}(P,\alpha)$, applying Bayes' rule to condition on $(P,\dot{P},\hat{\alpha})$ yields
     $$p(\hat{t}_{\rm kin} \mid P, \dot{P}, \hat{\alpha}, \boldsymbol{\theta}) = \frac{\int d\alpha\,p(\hat{\alpha}\mid\alpha)\,f_{\rm TM98}(P,\alpha)\int dt\,p_{\rm obs}(\hat{t}_{\rm kin}\mid t)\,n(\ln P,\ln\dot{P},\alpha\mid t)}{\int d\alpha\,p(\hat{\alpha}\mid\alpha)\,f_{\rm TM98}(P,\alpha)\int dt\,n(\ln P,\ln\dot{P},\alpha\mid t)}.$$
     Here any purely $(P,\dot{P})$-dependent visibility factor $W_{P,\dot{P}}(P,\dot{P})$ (luminosity scaling, flux thresholds, pair-production death valley) cancels identically between numerator and denominator, whereas the true-angle beaming factor $f_{\rm TM98}(P,\alpha)$ does **not** cancel when integrating over the $\sigma_\alpha = 5^\circ$ (or $10^\circ$) obliquity errors (exact cancellation of $f_{\rm TM98}$ occurs only in the zero-error limit $\sigma_\alpha \to 0$) and is therefore retained explicitly inside both $\alpha$-integrals. Under the conditional-independence assumption that kinematic-age sample selection and $p_{\rm obs}(\hat{t}_{\rm kin}\mid t)$ introduce no additional $t$-dependence beyond $(P,\dot{P},\hat{\alpha})$, this factorizes without double-counting into the Joint ATNF + Kinematic likelihood. Relative to the beam-omitted approximation at $\sigma_\alpha=5^\circ$, retaining $f_{\rm TM98}(P,\alpha)$ shifts $\Delta\ln\mathcal{L}_{\rm cond}(8.3\text{ Myr})$ by $-0.093$ ($-7.22 \to -7.31$; $-0.379$ at $\sigma_\alpha=10^\circ$) and shifts nominal 95% bounds by $\le 0.08$ Myr (details in §4.1).
   - **Nominal Peak-Referenced Intervals vs. Fixed-M0 Crossings:** Throughout this section and §4.1, **nominal 95% (99%) 1D likelihood intervals** (at the fixed canonical birth prior) are referenced to each decay family's **1D MLE peak** ($\Delta\ln\mathcal{L}_{\rm vs\,peak} \ge -1.9207$ / $-3.3174$; reporting finite upper endpoints wherever M0 lies $>1.92$ below the peak). **Fixed-M0 pairwise log-likelihood-ratio crossings** ($\Delta\ln\mathcal{L}_{\rm vs\,M0} = -1.9207$) are reported separately as pairwise support against constant-$B$ M0 and are **not** confidence limits.
   - Across all 35 core pulsars of `2611.38210` Table 1 (quadrature converged `15x96 -> 21x192` to `0.0044` in $\Delta\ln\mathcal{L}$):
     - **M2a Steep Power-Law $B=B_0(1+t/t_m)^{-\beta}$ (`2312.14848` / `2412.04070`, $|a_{\rm late}|=1.80^{+0.61}_{-0.65}$):** Strongly disfavored across all 35 leave-one-out subsets at $\beta=1.80$ with **$\Delta\ln\mathcal{L}_{\rm cond} = -1188.53$ ($t_m=10^5$ yr) / $-262.73$ ($t_m=10^6$ yr)** (`2%` outlier-robust: `-143.16 / -86.82`; without `J2055+3630`: `-1095.7 / -215.3`; drop top-3 oldest: `-1002.4 / -185.0`). Nominal 95% peak-referenced intervals: **$\beta \in [0, 0.136]$ ($t_m=10^5$ yr; $[0.001, 0.164]$ w/o `J2055+3630`)** and **$\beta \in [0, 0.242]$ ($t_m=10^6$ yr; $[0.041, 0.312]$ w/o `J2055+3630`)** (fixed-M0 crossings: $\beta = 0.152 / 0.283$ on 35 core, $0.190 / 0.387$ w/o `J2055+3630`).
     - **M2b Rapid Hall Decay $dB/dt = -f_B B^2$ ($\alpha_B=1$, Dirson+22 `2206.13837` $\tau=0.46$ Myr):** Strongly disfavored across all 35 leave-one-out subsets at $\tau_{H,12}=0.46$ Myr with **$\Delta\ln\mathcal{L}_{\rm cond} = -691.63$** (`2%` robust: `-111.20`; without `J2055+3630`: `-655.0`; LOO range `-598.6` to `-695.9`). Nominal 95% peak-referenced interval (peak $+3.23$ at $26.8$ Myr): **$\tau_{H,12} \in [13.66, 130.3]$ Myr** ($[13.04, 106.0]$ Myr w/o `J2055+3630`; fixed-M0 crossing $10.25$ / $9.66$ Myr).
     - **M1 Unfloored Exponential Ohmic Decay (`2408.14786` Shi & Ng $\tau_O = 8.3^{+3.9}_{-3.0}$ Myr) — Single-Pulsar Sensitivity:** On all 35 core pulsars under force-free alignment ($k_2=1$), $\tau_O=8.3$ Myr gives **$\Delta\ln\mathcal{L}_{\rm vs\,M0} = -7.31$** ($\Delta\ln\mathcal{L}_{\rm vs\,peak} = -8.73$ below the peak $+1.41$ at $37.9$ Myr), with a **nominal 95% peak-referenced interval of $\tau_O \in [15.27, \infty)$ Myr** (99%: $[12.54, \infty)$ Myr; fixed-M0 crossing $12.52$ Myr). **However, this kinematic-only disfavoring at $8.3$ Myr depends strongly on a single pulsar, `J2055+3630` ($d_i=-7.05$):** removing `J2055+3630` alone shifts $\Delta\ln\mathcal{L}_{\rm vs\,M0}(8.3\text{ Myr})$ from **$-7.31$ to $-0.26$** (virtually neutral against constant $B$; fixed-M0 crossing drops from $12.52$ to $7.29$ Myr) and shifts the nominal 95% peak-referenced interval to the finite interval **$\tau_O \in [9.89, 101.2]$ Myr** (99%: $[8.44, \infty)$ Myr; peak $+3.24$ at $19.9$ Myr; $\Delta\ln\mathcal{L}_{\rm vs\,peak}(8.3\text{ Myr}) = -3.50$). This closely aligns with **Igoshev (2019, `arXiv:1810.12922`)** ($\gtrsim 8$ Myr lower limit, slight preference near $12$ Myr, compatibility with no decay, and noting `J2055+3630` as a key driver) and our non-aligning $k_2=0$ control (nominal 95% interval $[11.59, 88.9]$ Myr, fixed-M0 crossing $8.14$ Myr, $\Delta\ln\mathcal{L}_{\rm vs\,M0}(8.3)=-1.63$). Faster unfloored decay ($\tau_O \le 5.2$ Myr: $\Delta\ln\mathcal{L}_{\rm vs\,M0} = -9.06$ without `J2055+3630`, $-33.71$ at $3.0$ Myr) remains multi-pulsar disfavored.
     - **M3b Crustal Decay + Persistent Core Fraction $f_c$:** Nominal 95% peak-referenced intervals on $f_c$ are **$[0.619, 1]$ ($[0.543, 0.983]$ w/o `J2055+3630`) at $\tau_O=3$ Myr**, **$[0.580, 1]$ ($[0.446, 0.894]$ w/o `J2055+3630`) at $5$ Myr**, and **$[0.479, 1]$ ($[0.310, 0.842]$ w/o `J2055+3630`) at $8.3$ Myr**; fixed-M0 crossings are $0.583, 0.526, 0.393$ on 35 core ($0.486, 0.340, 0.000$ w/o `J2055+3630`).

3. **Multi-Start Converged Joint Fits, Profile-Likelihood Intervals & Reconciled Sample Comparisons ([population_likelihood.py](population_likelihood.py)):**
   - **Decay–Visibility Degeneracy (`V1` vs. `V2`/`V3`):** Under death-line-free power-law visibility (`V1`), omitting a pair-production death valley strongly inflates the apparent ATNF preference for exponential decay over constant $B$ ($\Delta\ln\mathcal{L}_A \approx +291$ vs. $+38\text{--}58$ under `V2`/`V3`) along a steep degeneracy ridge, and `V1 M1 Joint` ($\ln\mathcal{L}_J = -7723.54, \text{BIC}=15501.14$) is disfavored by **$\Delta\text{BIC} = +127.8$ to $+135.0$** relative to death-valley models `V2`/`V3`. Because our spatially averaged `V1` itself peaks near $\tau_O = 25\text{--}27$ Myr rather than $8.3$ Myr and does not model Shi & Ng's 3D Galactic survey selection, we do not attribute their $8.3$ Myr value to omitting a death line alone.
   - **Converged Joint Exponential-Decay Optima & Profile-Likelihood Intervals (Multi-Start + Exact `24x36x32` Polish, Retaining $f_{\rm TM98}(P,\alpha)$):**
     - **V2 M1 Joint (`A1` isotropic, $L\propto |\dot{E}|^\epsilon$ + death valley):** **$\hat{\tau}_O = 28.5$ Myr** (68% profile CI **$[22.1, 36.8]$ Myr**, 95% CI **$[17.8, 49.4]$ Myr**; $\ln\mathcal{L}_J = -7655.78$, $\text{BIC}=15373.33$), preferred over converged constant-$B$ `V2 M0` ($\ln\mathcal{L}_J=-7693.57$, $\text{BIC}=15441.19$) by **$\Delta\ln\mathcal{L}_J = +37.79$ ($\Delta\text{BIC} = -67.86$)** and over $\tau_O=8.3$ Myr by $\Delta\ln\mathcal{L}_J = +18.61$ (without `J2055+3630`: $\hat{\tau}_O = 24.1$ Myr, 95% CI $[15.5, 43.0]$ Myr, $\Delta\text{BIC}=-70.95$).
     - **V3 M1 Joint (`A1` isotropic, empirically anchored ATNF $S_{1400}$ regression + death valley):** **$\hat{\tau}_O = 21.5$ Myr** (68% profile CI **$[17.6, 27.3]$ Myr**, 95% CI **$[14.6, 34.8]$ Myr**; $\ln\mathcal{L}_J = -7660.00$, $\text{BIC}=15374.05$), preferred over converged `V3 M0` ($\ln\mathcal{L}_J=-7718.83$, $\text{BIC}=15483.99$) by **$\Delta\ln\mathcal{L}_J = +58.83$ ($\Delta\text{BIC} = -109.94$)** and over $\tau_O=8.3$ Myr by $\Delta\ln\mathcal{L}_J = +14.35$ (without `J2055+3630`: $\hat{\tau}_O = 18.5$ Myr, 95% CI $[12.7, 30.2]$ Myr, $\Delta\text{BIC}=-114.72$).
     - **Non-Isotropic `A2` Birth Obliquity ($p(\alpha_0)=\sin 2\alpha_0$):** Converged Joint `V2 M1 A2` gives **$\hat{\tau}_O = 31.9$ Myr** (68% CI **$[26.0, 44.1]$ Myr**, 95% CI **$[20.9, 59.7]$ Myr**; $\ln\mathcal{L}_J = -7655.63$, $\text{BIC}=15373.02$, $\Delta\text{BIC}=-69.25$ vs. `V2 M0 A2`), and `V3 M1 A2` achieves the lowest BIC of the study (**$\text{BIC}=15366.16$**, $\ln\mathcal{L}_J = -7656.06$, **$\hat{\tau}_O = 28.7$ Myr**, 68% CI **$[23.4, 38.5]$ Myr**, 95% CI **$[19.0, 50.7]$ Myr**, $\Delta\text{BIC}=-91.25$ vs. `V3 M0 A2`).
     - **Joint Exclusion of Rapid Crustal Decay + Core Floor (`M3b`):** While high core floors ($f_c \ge 0.45\text{--}0.70$) make rapid decay ($\tau_O=3\text{--}8.3$ Myr) kinematically admissible, the full ATNF population strongly disfavors them, and all unconstrained Joint `M3b` fits collapse identically to $f_c = 0.000$ matching converged `M1` to $<0.01$ lnL.
     - **Reconciled Subsample & Shklovskii Invariance:** All full-sample `S0_full_clean` ($N=2{,}220$), Shklovskii-corrected `S0_shklovskii_int` ($N=2{,}220$), flux-limited `S2` ($S_{1400}\ge 0.5$ mJy, $N=809$), and nearby `S3` ($\mathrm{DM}\le 150\text{ pc cm}^{-3}$, $N=1{,}039$) comparisons in §4.3 and `results/population_likelihood.json` are generated directly from the revised multi-start converged fits, with slow exponential decay `M1` favored over `M0` across every subsample ($\Delta\text{BIC} = -22.7$ to $-111.6$).

4. **Exact 3-Way Attribution of the Observed ATNF $(P,\dot{P})$ Shape (`Part 3D`):**
   - Over **99.6%** of the total $+10{,}610.3$ ATNF log-likelihood gain from a bare non-aligning constant-$B$ population (`A0`) to the converged Joint `V2 M1` model (`A6`) — and virtually all of the apparent empirical $d\log_{10} B_{\rm eff}/d\log_{10}\tau_{\rm ch} = -0.4046$ slope — arises from **radio beaming, luminosity weighting, and the pair-production death valley** (`A0 -> A3`), while force-free alignment and **slow secular dipole decay ($\hat{\tau}_O \approx 21.5\text{--}31.9$ Myr across `V2`/`V3` and `A1`/`A2`, with 95% profile intervals spanning $14.6\text{--}59.7$ Myr, i.e., a modest $\sim 27\text{--}37\%$ field drop over $10$ Myr)** provide the secondary refinement locking the bulk density and dispersion ($\sigma_{\log B_0}$ tightening from $0.58\text{--}0.60$ to $0.46\text{--}0.48$ dex).

### Explicit Scope & Assumptions
- Ordinary isolated Galactic-field radio pulsars ($P \ge 0.03$ s, $10^{10} \le B_{\rm eff} \le 10^{14}$ G; excluding binaries, recycled MSPs, globular clusters, extragalactic pulsars, and magnetars/XINS/NRAD); constant birth rate over the Galactic thin-disk age $t_{\max}=10$ Gyr; dipole exterior spin-down + force-free alignment ($k_0=k_1=k_2=1$, $R=10$ km, $I=10^{45}\text{ g cm}^2$, $\kappa_{\rm FF}=1.4647\times 10^{-39}\text{ s G}^{-2}$, braking index $n=3$); stationary spatially marginalized separable radio visibility $W_{\rm vis}(P,\dot{P},\alpha) = W_{P,\dot{P}}(P,\dot{P})\,f_{\rm TM98}(P,\alpha)$ (not full 3D Galactic dispersion/scattering survey synthesis); split-normal kinematic-age error distributions from `2611.38210` Table 1 with Gaussian obliquity uncertainty $\sigma_\alpha = 5^\circ$ (checked at $10^\circ$, with/without $f_{\rm TM98}(P,\alpha)$, and with a $2\%$ outlier mixture).

---

## 2. Datasets, Cleaning & Literature Audit

### 2.1 Official ATNF Pulsar Catalogue v2.9.0 ([prepare_data.py](prepare_data.py), [data/atnf_clean.json](data/atnf_clean.json))
Downloaded official `psrcat_pkg.tar.gz` (ATNF v2.9.0, 4,503 total entries). Sequential cleaning removes entries lacking positive $P, \dot{P}$ (leaving 2,898), binaries (`-404`), globular-cluster/extragalactic associations (`-74`), magnetars/XINS/NRAD (`-122`), and recycled/extreme-field cuts $P < 0.03$ s or $B_{\rm eff} \notin [10^{10}, 10^{14}]$ G (`-78`, where $B_{\rm eff}=3.2\times 10^{19}\sqrt{P\dot{P}}$), yielding **$N = 2{,}220$** clean isolated ordinary radio pulsars (`S0_full_clean`, $P \in [0.0312, 23.54]$ s, $\log_{10} B_{\rm eff} \in [10.06, 13.97]$), of which 1,790 have $S_{1400}$ and distance $d_{\rm kpc}$ and 205 have proper motions enabling Shklovskii-corrected $\dot{P}_{\rm int} = \dot{P} - P\mu^2 d / c > 0$.

- **Empirical ATNF v2.9.0 Radio Luminosity Scaling ($N = 1{,}790$):** OLS regression of $\log_{10}(S_{1400} d_{\rm kpc}^2)$ on $(\log_{10} P, \log_{10}\dot{P})$ gives
  $$\log_{10} L_{1400} = 2.981 + (-0.2955 \pm 0.0552)\log_{10} P + (+0.1428 \pm 0.0198)\log_{10}\dot{P}, \quad \sigma_{\log L}=0.845$$
  (equivalently intercept $0.839$ if centered on $\log_{10}(\dot{P}/10^{-15})$), nearly $5\times$ flatter than Shi & Ng's (`2408.14786`) death-line-free luminosity fit $L \propto P^{-1.76}\dot{P}^{+0.67}$ and anchoring our `V3` visibility model directly to data ($D_{\rm eff}=2$ thin Galactic disk $\Rightarrow W_L \propto L^{D_{\rm eff}/2} = P^{-0.2955}\dot{P}^{+0.1428}$).
- **Cleaned Subsamples:** `S0_full_clean` ($N=2{,}220$, $d\log B/d\log\tau_{\rm ch}=-0.4046$); `S2_S1400_ge_0p5mJy` ($N=809$, slope $-0.3733$); `S3_DM_le_150` ($N=1{,}039$, slope $-0.4399$); `S4_PM_Shklovskii` ($N=205$, slope $-0.3210$).

### 2.2 Kinematic-Age Sample ([data/kinematic_sample.json](data/kinematic_sample.json))
All 39 isolated radio pulsars with independent Galactic-trajectory kinematic ages ($t_{\rm kin} \in [0.2, 63]$ Myr) and published magnetic obliquities $\alpha$ extracted verbatim from **Tokareva & Biryukov (Nov 2026, `arXiv:2611.38210`, Table 1)**: 35 core unflagged pulsars + 4 $\dagger$-flagged stars (`J0139+5814`, `J0629+2415`, `J0922+0638`, `J1709-1640`). Cross-check against ATNF v2.9.0 confirms $<0.01\%$ agreement on 38/39 pulsars and identifies the single state-switching pulsar `J0738-4042` (`Pdot=1.62e-15` in Table 1 vs. `1.375e-15` in ATNF v2.9.0); substituting ATNF v2.9.0 $(P,\dot{P})$ for all 35 core stars shifts $\Delta\ln\mathcal{L}_{\rm cond}(8.3\text{ Myr})$ modestly (`-7.31 -> -6.89`).

### 2.3 Closest Prior Work & What This Analysis Adds
- **Igoshev (2019, *MNRAS* 482, 3415, `arXiv:1810.12922`):** Pioneered a luminosity- and beaming-independent maximum-likelihood analysis of pulsar kinematic ages (43 isolated VLBI pulsars with $\tau_{\rm ch} < 20$ Myr moving away from the Galactic plane, integrating full Bayesian astrometric posteriors over an initial spin-down age prior without obliquity alignment inside the likelihood). Igoshev set a 95% lower limit of $t_{\rm dec} \gtrsim 8$ Myr on exponential magnetic field decay, found a slight preference around $t_{\rm dec} \approx 12 \pm 3$ Myr, noted full compatibility with no decay at all, and highlighted `J2055+3630` and `J2157+4017` as giving the strongest constraints.
- **Dirson, Pétri & Mitra (2022, `2206.13837`):** Force-free MC synthesis favoring rapid field-dependent decay $\tau = 0.46$ Myr; strongly disfavored here across all 35 kinematic-age pulsars ($\Delta\ln\mathcal{L}_{\rm cond}=-691.63$; leave-one-out range $-598.6$ to $-695.9$).
- **Graber et al. (2024, `2312.14848`) & Pardo Araujo et al. (2025, `2412.04070`):** Neural SBI population synthesis with fixed late-time power-law $B \propto t^{a_{\rm late}}$, finding $\mu_{\log B_0}=13.10$, $a_{\rm late}=-1.80^{+0.65}_{-0.61}$; strongly disfavored across all 35 kinematic-age pulsars ($\Delta\ln\mathcal{L}_{\rm cond}=-262.7$ to $-1188.5$; leave-one-out range $-215.3$ to $-266.3$ at $t_m=10^6$ yr) and in the ATNF likelihood.
- **Shi & Ng (2024 / v4 Apr 2026, `2408.14786`):** 4D-KS MC synthesis with force-free alignment and no death line, finding exponential Ohmic $\tau_O=8.3^{+3.9}_{-3.0}$ Myr ($\alpha_B=0$). Within our stationary spatially averaged models, omitting a pair-production death valley (`V1`) greatly inflates the apparent preference for decay over constant $B$ and loses to death-valley models (`V2`/`V3`) by $\Delta\text{BIC} \ge +127.8$; however, because our spatially averaged `V1` itself peaks near $\sim 25\text{--}27$ Myr rather than $8.3$ Myr and does not replicate Shi & Ng's 3D Galactic and multi-survey forward model, we do not claim that their $8.3$ Myr estimate is solely an artifact of omitting a death line.
- **Tokareva & Biryukov (Nov 2026, `2611.38210`):** Reconstructed initial obliquities using kinematic ages for 35 core pulsars and applied backward consistency ($T < \tau_{\rm ch}$) to power-law field decay only ($\beta \le 0.2$), without testing exponential Ohmic, Hall, or core-floored laws, without an exact normalized conditional Liouville likelihood, and without coupling to ATNF.
- **What this analysis adds:** Relative to Igoshev (2019) (who used full non-Gaussian astrometric posteriors for 43 VLBI pulsars without measured obliquities or force-free alignment inside the likelihood, and tested unfloored exponential decay alone) and Tokareva & Biryukov (2026), we: (1) formulate a normalized conditional Liouville kinematic-age likelihood conditioned on $(P,\dot{P},\hat{\alpha})$ with Philippov force-free alignment ($k_2=1$) — canceling purely $(P,\dot{P})$-dependent visibility identically while retaining $f_{\rm TM98}(P,\alpha)$ inside both $\alpha$-integrals over $\sigma_\alpha = 5^\circ$ — quantifying both the alignment sharpening ($4.5\times$ in $\Delta\ln\mathcal{L}_{\rm vs\,M0}$ at $8.3$ Myr vs. non-aligning $k_2=0$) and the single-pulsar sensitivity to `J2055+3630`; (2) evaluate five distinct decay families (`M0`, `M1`, `M2a`, `M2b`, `M3a`/`M3b`) on the same likelihood; and (3) couple the conditional kinematic likelihood via Bayes' chain rule (zero double-counting) to a singularity-free deterministic 2D Liouville inhomogeneous Poisson likelihood on ATNF v2.9.0 ($N=2{,}220$) across three visibility models, two obliquity priors, and four subsamples, enabling joint separation of slow secular decay from constant fields and rapid crustal+core-floor models that kinematic ages alone cannot distinguish. Note that our kinematic likelihood uses the published split-normal $\log_{10} t_{\rm kin}$ summaries of `2611.38210` Table 1 rather than re-integrating raw VLBI parallax/proper-motion posteriors as in Igoshev (2019).

---

## 3. Exact Mathematical Formulation & Verification

### 3.1 Analytic Force-Free Reduction & Singularity-Free Liouville Identity ([pulsar_physics.py](pulsar_physics.py))
Under force-free spin-down and alignment ($k_0=k_1=k_2=1$),
$$\frac{dP}{dt} = \kappa_{\rm FF}\frac{B(t)^2}{P}(1+\sin^2\alpha), \qquad \frac{d\alpha}{dt} = -\kappa_{\rm FF}\frac{B(t)^2}{P^2}\sin\alpha\cos\alpha,$$
the quantity $P\sin\alpha/\cos^2\alpha = P_0\sin\alpha_0/\cos^2\alpha_0$ is an exact integral of motion for *arbitrary* $B(t)$. With $x=\sin^2\alpha$, $g(x)=1/x+\ln x$, $\tau_{\rm ch}=P/(2\dot{P})$, and magnetic fluence age $T(B,t)=\int_0^t [B(t')/B(t)]^2\,dt'$:
$$g(x_0) = g(x) - \frac{T(B,t)}{\tau_{\rm ch}}\frac{(1-x)^2}{x(1+x)} > 1 \implies \frac{T(B,t)}{\tau_{\rm ch}} < \theta_{\max}(x) = \frac{x(1+x)}{(1-x)^2}\left(\frac{1}{x}+\ln x - 1\right) \le 1.$$
By exact symbolic differentiation (SymPy), for *every* decay law (including field-dependent M2b and M3a, because $\partial\ln B_0/\partial\ln\tau_{\rm ch}|_{B,t}=0$ makes the 3×3 determinant block-triangular), the stationary phase-space pushforward density at fixed age $t$ is:
$$n(\ln P,\ln\dot{P},\alpha \mid t) = \pi(\ln P_0,\ln B_0,\alpha_0)\,\begin{cases} \frac{1}{2}J_B(B,t)\left(\frac{\tan\alpha_0}{\tan\alpha}\right)^3, & k_2=1, \\ \frac{1}{2}J_B(B,t)\left(\frac{P}{P_0}\right)^2, & k_2=0, \end{cases}$$
where $J_B \equiv |\partial\ln B_0/\partial\ln B|_t$. Changing integration variable at fixed $(\ln P,\ln\dot{P},\alpha)$ from $t$ to $\alpha_0$ ($k_2=1$, further mapped to $u=-\ln\cos\alpha_0$) or $\ln P_0$ ($k_2=0$) yields the **exact singularity-free identities**:
$$n(\ln P,\ln\dot{P},\alpha) = \begin{cases} \tau_{\rm ch}\frac{1+\sin^2\alpha}{\sin\alpha\cos\alpha}\int_{\alpha}^{\alpha_{\max}} d\alpha_0\,\frac{J_B(B,t)}{\partial_t T(B,t)}\,\pi(\ln P_0,\ln B_0,\alpha_0)\,\mathbf{1}_{t\le t_{\max}}, & k_2=1, \\ \tau_{\rm ch}\,p_{\alpha_0}(\alpha)\int_{-\infty}^{\ln P} d(\ln P_0)\,\frac{J_B(B,t)}{\partial_t T(B,t)}\,\pi_P(\ln P_0)\,\pi_B(\ln B_0)\,\mathbf{1}_{t\le t_{\max}}, & k_2=0. \end{cases}$$
For the conditional kinematic-age likelihood under separable radio visibility $W_{\rm vis}(P,\dot{P},\alpha) = W_{P,\dot{P}}(P,\dot{P})\,f_{\rm TM98}(P,\alpha)$, the observed joint density is proportional to $W_{P,\dot{P}}(P,\dot{P})\int d\alpha\,p(\hat{\alpha}\mid\alpha)\,f_{\rm TM98}(P,\alpha)\int dt\,p_{\rm obs}(\hat{t}_{\rm kin}\mid t)\,n(\ln P,\ln\dot{P},\alpha\mid t)$; conditioning on $(P,\dot{P},\hat{\alpha})$ cancels $W_{P,\dot{P}}(P,\dot{P})$ identically while retaining $f_{\rm TM98}(P,\alpha)$ inside both $\alpha$-integrals over the Gaussian obliquity uncertainty $\sigma_\alpha = 5^\circ$ (with the beam-omitted approximation explicitly quantified in §4.1).

We test five decay laws: **M0** constant $B$; **M1** unfloored exponential $B_0 e^{-t/\tau_O}$; **M2a** power-law $B_0(1+t/t_m)^{-\beta}$; **M2b** field-dependent Hall $dB/dt=-f_B B^{1+\alpha_B}$ ($\alpha_B=1$); and **M3a/M3b** crustal Ohmic decay + persistent core floor ($B^2=B_f^2+(B_0^2-B_f^2)e^{-2t/\tau_O}$ in M3a; smooth proportional core fraction $B^2=B_0^2[f_c^2+(1-f_c^2)e^{-2t/\tau_O}]$ in M3b).

### 3.2 Limiting-Case, Forward-MC & Convergence Verification Tables
All verification metrics below are from [results/kinematic_bounds.json](results/kinematic_bounds.json) and [results/population_likelihood.json](results/population_likelihood.json):

| Verification Test | Result | Exact / Independent Benchmark | Status |
|---|---|---|---|
| `DOP853` ODE vs. analytic backward map (all 6 models M0..M3b) | Max rel. err $P_0$: $2.88\times 10^{-13}$ to $4.29\times 10^{-12}$; $t$-inv: $\le 3.72\times 10^{-16}$ | $0$ | PASS |
| Exact 3×3 Jacobian vs. central finite diffs (all 6 models) | $k_2=1$: $1.06\times 10^{-8}$ to $2.51\times 10^{-6}$; $k_2=0$: $3.23\times 10^{-9}$ to $2.22\times 10^{-8}$ | Exact SymPy $\frac{1}{2}J_B(\tan\alpha_0/\tan\alpha)^3$ | PASS |
| `invert_g_func` accuracy across 1,000 points $x\in[10^{-6}, 1-10^{-5}]$ | Max rel. err $= 1.88\times 10^{-9}$ | $0$ | PASS |
| Analytic M0 ($k_2=0$) closed-form CDF check | Rel. err $= 4.148\times 10^{-11}$ | Exact $\int d\alpha\,\tau_{\rm ch}\sin\alpha\,\pi_B\Phi$ | PASS |
| Forward MC ($N=2\times 10^6$, $k_2=1$, TM98 beaming) — **M1 8.3 Myr** | $Z_{\rm MC}=2.8571\pm 0.0030\times 10^6$ vs. $Z_L=2.8566\times 10^6$ (**$-0.020\%, +0.19\sigma$**); slope $-0.4345$ vs. $-0.4344$ | Exact Poisson agreement | PASS |
| Forward MC ($N=2\times 10^6$, $k_2=1$, TM98 beaming) — **M3b 3 Myr, $f_c=0.4$** | $Z_{\rm MC}=3.0145\pm 0.0031\times 10^6$ vs. $Z_L=3.0170\times 10^6$ (**$+0.082\%, -0.80\sigma$**); slope $-0.4423$ vs. $-0.4422$ | Exact Poisson agreement | PASS |

**Quadrature Convergence Tables (With $\ge 1$ Size Beyond Relied Resolution):**

*Part 2 Conditional Kinematic Likelihood (35 core pulsars, retaining $f_{\rm TM98}(P,\alpha)$; relied `15x96`, verified to `21x192`):*

| Grid ($N_{\rm GH} \times N_{\rm GL}$) | $\ln\mathcal{L}_{\rm cond}(\text{M0})$ | $\Delta\ln\mathcal{L}(\text{M1 } 8.3\text{ Myr})$ | $\Delta\ln\mathcal{L}(\text{M3b } 5\text{ Myr}, f_c=0.4)$ |
|---|---:|---:|---:|
| $5 \times 24$ | -20.3850 | -5.8413 | -5.4270 |
| $9 \times 48$ | -17.6565 | -7.1316 | -6.9485 |
| **$15 \times 96$ (relied)** | **-17.4195** | **-7.3148** | **-7.1679** |
| $21 \times 192$ (+1 beyond) | -17.4092 | -7.3192 | -7.1730 |

*Part 3 ATNF 2D Liouville Likelihood ($N=2{,}220$, V2, $t_{\max}=10$ Gyr; relied `24x36x32`, verified +2 sizes beyond to `40x64x52`):*

| Grid ($N_\alpha \times N_u \times N_{XY}$) | $\ln\mathcal{L}_{\rm ATNF}(\text{M0})$ | $\Delta\ln\mathcal{L}(\text{M1 } 8.3\text{ Myr})$ | $\Delta\ln\mathcal{L}(\text{M3b})$ | Time (3 evals) |
|---|---:|---:|---:|---:|
| `14x22x22` (fast-opt) | -8403.819 | +234.956 | -389.078 | 0.22 s |
| `18x28x26` | -8403.735 | +234.937 | -387.725 | 0.37 s |
| **`24x36x32` (relied)** | **-8403.970** | **+234.969** | **-387.489** | **0.69 s** |
| `32x48x42` (+1 beyond) | -8403.946 | +234.907 | -387.370 | 1.47 s |
| `40x64x52` (+2 beyond) | -8403.941 | +234.931 | -387.398 | 3.16 s |

Additionally, all 12 top converged Joint MLE models (`V2/V3` $\times$ `M0/M1/M3b` $\times$ `A1/A2`) were re-evaluated without interpolation on the fine `36x56x48` grid: every `A1` model shifted by $+0.077$ to $+0.099$ (shifting all `A1` $\Delta\ln\mathcal{L}$ differences by $\le 0.016$) and every `A2` model shifted by $+0.002$ to $+0.022$.

---

## 4. Quantitative Results

### 4.1 Part 2: Conditional Kinematic-Age Constraints, True-Angle Beaming & Leave-One-Out Sensitivity ([kinematic_bounds.json](results/kinematic_bounds.json))

![Conditional kinematic-age constraints and single-pulsar sensitivity](results/fig1_kinematic_exclusion.png)

**Statistical Note (Peak-Referenced Nominal Intervals vs. Fixed-M0 Crossings):** In this section, the birth prior is fixed at the canonical weakly informative baseline $(\mu_{\log P_0}, \sigma_{\log P_0}, \mu_{\log B_0}, \sigma_{\log B_0}) = (-1.0, 0.5, 12.4, 0.6)$ (sensitivity-checked below, and fully profiled in the Joint fits of §4.2). Each decay family's **nominal 95% (99%) 1D likelihood interval** is defined relative to its **1D MLE peak** via the Wilks threshold $\Delta\ln\mathcal{L}_{\rm vs\,peak} \equiv \ln\mathcal{L}(\theta) - \ln\mathcal{L}(\hat{\theta}) \ge -1.9207$ ($-3.3174$). Whenever constant-$B$ M0 lies $>1.9207$ below the peak (e.g., M2b Hall, $k_2=0$, or M1 without `J2055+3630`), the nominal 95% interval has a finite upper endpoint; otherwise the upper endpoint extends to the M0 boundary ($\infty$ for $\tau_O, \tau_{H,12}$; $0$ for $\beta$; $1$ for $f_c$). Separately, **fixed-M0 pairwise log-likelihood-ratio crossings** ($\Delta\ln\mathcal{L}_{\rm vs\,M0} \equiv \ln\mathcal{L}(\theta) - \ln\mathcal{L}(\text{M0}) = -1.9207$) measure pairwise support against constant-$B$ M0 and are **not** confidence limits. An $N_{\rm boot}=300$ parametric bootstrap on synthetic 35-pulsar kinematic-age samples (`bootstrap_coverage_verification` in [results/kinematic_bounds.json](results/kinematic_bounds.json)) directly verifies that the peak-referenced Wilks procedure achieves $94.0\%$–$94.3\%$ empirical coverage at interior truths ($\tau_O = 12, 25$ Myr; nominal $95\%\pm 1.3\%$) and $97.3\%$ at the M0 boundary (matching Chernoff's half-$\chi^2$ boundary expectation of $97.5\%$), whereas the fixed-M0 crossing is uncalibrated ($97.7\%$–$100.0\%$).

| Decay Family & Tested Benchmark | $\Delta\ln\mathcal{L}_{\rm vs\,M0}$ (35 core) | Without `J2055+3630` (34) | 2% Robust $\Delta\ln\mathcal{L}$ | Flat $\Delta\ln P_{\rm surv}$ | Nominal 95% Interval vs. Peak (35 core / w/o J2055) | Fixed-M0 Crossing $\Delta\ln\mathcal{L}_{\rm vs\,M0}=-1.92$ (not CI; 35 / w/o J2055) |
|---|---:|---:|---:|---:|---|---|
| **M1** Unfloored Ohmic: $\tau_O=3.0$ Myr | -53.16 | **-33.71** | -30.98 | -110.81 | **$\tau_O \in [15.27, \infty)$ / $[9.89, 101.2]$ Myr** | $12.52$ / $7.29$ Myr |
| **M1** Shi & Ng $-1\sigma$ ($\tau_O=5.2$ Myr) | -20.56 | **-9.06** | -14.01 | -63.39 | (Peak $+1.41$ at $37.9$ Myr / $+3.24$ at $19.9$ Myr) | (99% vs. peak: $[12.54, \infty)$ / $[8.44, \infty)$ Myr) |
| **M1** Shi & Ng median ($\tau_O=8.3$ Myr) | **-7.31** | **-0.26** | -5.98 | -28.13 | Strongly dependent on `J2055+3630` ($d_i=-7.05$); $k_2=0$: $-1.63$ | $\Delta\ln\mathcal{L}_{\rm vs\,peak}(8.3)=-8.73$ / $-3.50$ |
| **M1** Slow Ohmic ($\tau_O=30.0$ Myr) | **+1.34** | **+2.94** | +1.24 | -7.55 | Compatible with M0 (35 core) and mildly preferred | — |
| **M2a** Power-law ($t_m=10^5$ yr): $\beta=0.20 / 1.80$ | **-6.99 / -1188.53** | **-1095.7** ($\beta=1.8$) | -5.35 / -143.16 | -30.6 / -655.6 | **$\beta \in [0, 0.136]$ / $[0.001, 0.164]$** (peak $0.063 / 0.091$) | $0.152$ / $0.190$ (multi-pulsar robust) |
| **M2a** Power-law ($t_m=10^6$ yr): $\beta=0.50 / 1.80$ | **-18.65 / -262.73** | **-215.3** ($\beta=1.8$) | -13.13 / -86.82 | -47.5 / -420.6 | **$\beta \in [0, 0.242]$ / $[0.041, 0.312]$** (peak $0.119 / 0.182$) | $0.283$ / $0.387$ (multi-pulsar robust) |
| **M2b** Hall ($\alpha_B=1$): Dirson+22 $\tau_{H,12}=0.46$ Myr | **-691.63** | **-655.0** | -111.20 | -554.4 | **$\tau_{H,12} \in [13.66, 130.3]$ / $[13.04, 106.0]$ Myr** | $10.25$ / $9.66$ Myr (multi-pulsar robust) |
| **M2b** Hall ($\alpha_B=1$): $\tau_{H,12}=5.0 / 20.0$ Myr | -26.19 / +2.98 | — | -16.74 / +2.84 | -67.1 / -8.6 | Peak $+3.23$ at $26.8$ Myr ($+3.54$ at $25.0$ Myr w/o J2055) | (99% vs. peak: $[11.77, \infty)$ / $[11.27, 895]$ Myr) |
| **M3b** Crustal + Core Floor: $\tau_O=3.0$ Myr, $f_c=0.40 / 0.65$ | -17.02 / +0.09 | — | -11.52 / +0.16 | — | **$f_c \in [0.619, 1]$ / $[0.543, 0.983]$** (3 Myr); **$[0.580, 1]$ / $[0.446, 0.894]$** (5 Myr) | $0.583$ / $0.486$ (3 Myr); $0.526$ / $0.340$ (5 Myr) |
| **M3b** Crustal + Core Floor: $\tau_O=8.3$ Myr | -1.77 ($f_c=0.4$) | — | -1.64 ($f_c=0.4$) | — | **$f_c \in [0.479, 1]$ / $[0.310, 0.842]$** (peak $0.719 / 0.557$) | $0.393$ / $0.000$ ($f_c=0$ within $-0.26$ of M0 w/o J2055) |
| **M3a** Universal Core Floor: $\tau_O=15$ Myr, $B_f=3\times 10^{11}$ G | +3.98 | — | +3.85 | — | Kinematic ages allow mild high-$B$ decay + floor | — |

**Quantified Effect of Retaining the True-Angle Beam Factor $f_{\rm TM98}(P,\alpha)$ (`beam_factor_comparison` & `alpha_quadrature_and_sin_beam_check` in [kinematic_bounds.json](results/kinematic_bounds.json)):**
At $\sigma_\alpha = 5^\circ$, retaining $f_{\rm TM98}(P,\alpha)$ inside both $\alpha$-integrals (compared against omitting it) shifts $\ln\mathcal{L}_{\rm cond}(\text{M0})$ by $+0.060$ (`-17.480 -> -17.419`) and shifts $\Delta\ln\mathcal{L}_{\rm vs\,M0}(8.3\text{ Myr})$ by $-0.093$ (`-7.222 -> -7.315` on 35 core; `-0.167 -> -0.262` w/o `J2055+3630`), driven mainly by small-$\alpha$ stars where $f_{\rm TM98}(P,\alpha)$ varies most steeply across $\pm 5^\circ$ (`J0738-4042` at $17.0^\circ$: $-0.025$; `J0953+0755` at $5.9^\circ$: $-0.021$; `J0630-2834` at $15.8^\circ$: $-0.016$; `J2157+4017` at $22.4^\circ$: $-0.011$). At $\sigma_\alpha = 10^\circ$, the shift in $\Delta\ln\mathcal{L}_{\rm vs\,M0}(8.3\text{ Myr})$ grows $4\times$ to $-0.379$ (`-6.814 -> -7.193`). Across all other tested benchmarks at $\sigma_\alpha=5^\circ$, shifts in $\Delta\ln\mathcal{L}_{\rm vs\,M0}$ are $\le 0.17$ (and $\le 1.09$ at extreme exclusions of $-692$ to $-1189$); nominal 95% peak-referenced bounds change by only $+0.08$ Myr for M1 (`15.19 -> 15.27` Myr on 35 core; `[9.85, 97.6] -> [9.89, 101.2]` Myr w/o `J2055+3630`), $-0.001$ in $\beta$ for M2a, $+0.00$ Myr lower bound for M2b, and $+0.001$ in $f_c$ for M3b. Independent exact truncated Gauss-Legendre $\alpha$-quadrature (`64x128` on $[0.005, \pi/2-0.005]$) agrees with our `15x96` Gauss-Hermite grid to $0.0041$ in $\Delta\ln\mathcal{L}(8.3\text{ Myr})$ at $\sigma_\alpha=5^\circ$ ($0.0048$ at $10^\circ$), and replacing $f_{\rm TM98}(P,\alpha)$ with pure geometric $\sin\alpha$ beaming shifts $\Delta\ln\mathcal{L}(8.3\text{ Myr})$ by only $-0.0055$ ($-0.010$ at $10^\circ$).

**Single-Pulsar Dependence & Complete Leave-One-Out (LOO) Analysis (35 Core Pulsars):**
The kinematic-only pairwise disfavoring of unfloored exponential decay at $\tau_O = 8.3$ Myr ($\Delta\ln\mathcal{L}_{\rm vs\,M0} = -7.31$, $\Delta\ln\mathcal{L}_{\rm vs\,peak} = -8.73$) **depends strongly on a single pulsar, `J2055+3630`** ($\log_{10} t_{\rm kin}=6.98^{+0.10}_{-0.085}$, $\log_{10}\tau_{\rm ch}=6.98$, $\alpha=34^\circ$, which contributes $d_i = -7.053$ at $8.3$ Myr because its tight lower age uncertainty pins $t_{\rm kin} \approx \tau_{\rm ch} \approx 9.5$ Myr). Removing `J2055+3630` alone shifts $\Delta\ln\mathcal{L}_{\rm vs\,M0}(8.3\text{ Myr})$ from **$-7.31$ to $-0.26$** (essentially neutral against constant $B$; fixed-M0 crossing drops from $12.52$ to $7.29$ Myr) and lowers the nominal 95% peak-referenced interval from **$[15.27, \infty)$ Myr** (35 stars, peak $+1.41$ at $37.9$ Myr) to **$[9.89, 101.2]$ Myr** (34 stars, peak $+3.24$ at $19.9$ Myr; 99% interval $[8.44, \infty)$ Myr; $\Delta\ln\mathcal{L}_{\rm vs\,peak}(8.3\text{ Myr}) = -3.50$). By contrast, faster exponential decay ($\tau_O \le 5.2$ Myr: LOO $\Delta\ln\mathcal{L}_{\rm vs\,M0}$ from $-9.06$ to $-23.19$), steep power-law decay (`M2a`, $\beta=1.80, t_m=10^6$ yr: LOO $-215.3$ to $-266.3$), and rapid Hall decay (`M2b`, $0.46$ Myr: LOO $-598.6$ to $-695.9$) remain strongly disfavored regardless of which pulsar is removed.

*Comparison with Igoshev (2019, `arXiv:1810.12922`):* On 43 VLBI pulsars with $\tau_{\rm ch} < 20$ Myr without obliquity alignment in the likelihood, Igoshev (2019) obtained a 95% lower limit of $t_{\rm dec} \gtrsim 8$ Myr, a slight preference near $12 \pm 3$ Myr, compatibility with no decay, and likewise identified `J2055+3630` (and `J2157+4017`) as the tightest constraints. Consistently, our non-aligning control ($k_2=0$) on the 35 core pulsars yields a nominal 95% peak-referenced interval of **$[11.59, 88.9]$ Myr** (99%: $[9.87, 378]$ Myr; peak $+3.87$ at $22.5$ Myr) and a fixed-M0 crossing at **$8.14$ Myr** ($\Delta\ln\mathcal{L}_{\rm vs\,M0}(8.3\text{ Myr})=-1.63$), while removing `J2055+3630` under $k_2=1$ yields a nominal 95% interval of **$[9.89, 101.2]$ Myr** and fixed-M0 crossing of **$7.29$ Myr**. Thus the tightening of the full-sample constraint comes jointly from incorporating force-free obliquity alignment ($k_2=1$) and from `J2055+3630`'s tight kinematic-age measurement.

*Leave-One-Out Table (Top 10 Constraining & Top 5 Decay-Favoring Pulsars at $\tau_O=8.3$ Myr; all 35 rows saved in [results/kinematic_bounds.json](results/kinematic_bounds.json)):*

| Omitted Pulsar | $\log t_{\rm kin}$ | $\log\tau_{\rm ch}$ | $\alpha$ ($^\circ$) | $d_i(8.3)$ | LOO $\Delta\ln\mathcal{L}_{\rm vs\,M0}$ (8.3) | LOO 95% Interval vs. Peak (Myr) | LOO Fixed-M0 Crossing (Myr, not CI) | LOO $\Delta\ln\mathcal{L}$ (5.2) | LOO M2a ($\beta=1.8, 10^6$) | LOO M2b ($0.46$ Myr) |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| **None (All 35)** | — | — | — | — | **-7.31** | **$[15.27, \infty)$** | **12.52** | **-20.56** | **-262.7** | **-691.6** |
| **`J2055+3630`** | $6.98^{+0.10}_{-0.09}$ | 6.98 | 34.0 | **-7.05** | **-0.26** | **$[9.89, 101.2]$** | **7.29** | **-9.06** | **-215.3** | **-655.0** |
| `J0738-4042` | $6.70^{+0.10}_{-0.10}$ | 6.56 | 17.0 | -3.34 | -3.98 | $[12.61, 436.4]$ | 9.70 | -15.27 | -237.3 | -651.5 |
| `J1645-0317` | $6.60^{+0.30}_{-0.10}$ | 6.54 | 70.0 | -2.12 | -5.19 | $[13.53, \infty)$ | 10.69 | -17.02 | -242.5 | -664.2 |
| `J1741-0840` | $7.00^{+0.13}_{-0.11}$ | 7.15 | 28.7 | -2.05 | -5.26 | $[13.28, \infty)$ | 11.20 | -16.11 | -238.5 | -598.6 |
| `J1456-6843` | $7.80^{+0.40}_{-0.40}$ | 7.63 | 37.0 | -2.00 | -5.31 | $[13.64, 936.7]$ | 10.61 | -17.84 | -256.8 | -687.1 |
| `J1935+1616` | $6.20^{+0.10}_{-0.10}$ | 5.98 | 72.0 | -1.19 | -6.13 | $[14.28, \infty)$ | 11.43 | -18.68 | -250.5 | -671.4 |
| `J1913+1400` | $6.83^{+0.16}_{-0.16}$ | 7.01 | 52.0 | -0.30 | -7.02 | $[15.05, \infty)$ | 12.56 | -19.55 | -254.2 | -678.0 |
| `J1453-6413` | $6.10^{+0.20}_{-0.20}$ | 6.01 | 56.0 | -0.21 | -7.11 | $[15.10, \infty)$ | 12.32 | -20.23 | -260.3 | -689.7 |
| `J0601-0527` | $6.54^{+0.18}_{-0.13}$ | 6.68 | 51.8 | -0.20 | -7.11 | $[15.18, \infty)$ | 12.47 | -19.92 | -254.5 | -679.6 |
| `J1740+1311` | $6.70^{+0.30}_{-0.10}$ | 6.94 | 41.0 | -0.13 | -7.19 | $[15.32, \infty)$ | 12.66 | -19.53 | -247.0 | -647.8 |
| *Other 20 stars* | *5.30–6.60* | *5.04–6.85* | *15.8–83.0* | *-0.09 to +0.61* | *-7.23 to -7.93* | *$[15.20\text{--}15.84, \infty)$* | *12.44–13.19* | *-20.41 to -21.65* | *-250.5 to -266.3* | *-620.9 to -695.9* |
| `J0953+0755` | $6.28^{+0.59}_{-0.16}$ | 7.24 | 5.9 | +0.77 | -8.09 | $[16.00, \infty)$ | 13.52 | -21.48 | -263.9 | -692.8 |
| `J1919+0021` | $6.30^{+0.06}_{-0.05}$ | 6.42 | 81.0 | +1.04 | -8.36 | $[16.59, \infty)$ | 14.15 | -20.99 | -227.7 | -598.8 |
| `J2219+4754` | $6.20^{+0.10}_{-0.10}$ | 6.49 | 42.0 | +1.12 | -8.43 | $[16.39, \infty)$ | 13.80 | -22.00 | -260.2 | -678.6 |
| `J0826+2637` | $6.47^{+0.07}_{-0.07}$ | 6.69 | 84.0 | +1.58 | -8.89 | $[17.23, \infty)$ | 14.70 | -21.88 | -245.2 | -653.1 |
| `J1840+5640` | $6.52^{+0.27}_{-0.16}$ | 7.24 | 56.6 | +2.30 | -9.61 | $[17.86, \infty)$ | 16.14 | -23.19 | -264.3 | -679.6 |

### 4.2 Part 3A–3C: Decay–Visibility Degeneracy & Joint ATNF + Kinematic Factorial Grid ([population_likelihood.json](results/population_likelihood.json))

![Decay-visibility degeneracy, converged Joint 1D profile likelihoods, and 15-model Joint BIC comparison](results/fig2_degeneracy_and_joint_profiles.png)

**Exact M1 $\tau_O$ Profile Across Visibility Models V1, V2, V3 (`Part 3A`, multi-start converged, $\Delta\ln\mathcal{L}$ relative to converged M0 of the same visibility):**

| $\tau_O$ (Myr) | **V1** (No Death Line): $\Delta\ln\mathcal{L}_A / \Delta\ln\mathcal{L}_k / \Delta\ln\mathcal{L}_J$ ($\gamma_P, \mu_{B_0}$) | **V2** ($L(\dot{E})$ + Death Valley): $\Delta\ln\mathcal{L}_A / \Delta\ln\mathcal{L}_k / \Delta\ln\mathcal{L}_J$ ($\gamma_{\dot{E}}, \log B_{\rm dl}$) | **V3** (Emp. $S_{1400}$ + Death Valley): $\Delta\ln\mathcal{L}_A / \Delta\ln\mathcal{L}_k / \Delta\ln\mathcal{L}_J$ ($\mu_{B_0}, \log B_{\rm dl}$) |
|---:|---|---|---|
| 3.0 | $+242.4 / -74.5 / +167.9$ ($-0.89, 11.78$) | $+17.3 / -67.5 / -50.1$ ($0.26, 11.37$) | $+31.2 / -52.0 / -20.9$ ($12.43, 11.58$) |
| 5.2 | $+262.4 / -33.9 / +228.5$ ($-1.07, 11.79$) | $+24.4 / -29.6 / -5.2$ ($0.28, 11.39$) | $+40.0 / -17.6 / +22.3$ ($12.51, 11.56$) |
| 8.3 | $+277.8 / -10.4 / +267.4$ ($-0.77, 11.82$) | $+30.3 / -12.0 / +18.3$ ($0.25, 11.44$) | $+50.8 / -5.3 / +45.5$ ($12.53, 11.58$) |
| 15.0 | $+288.9 / +0.3 / +289.2$ ($-0.85, 11.73$) | $+36.6 / -2.8 / +33.8$ ($0.17, 11.59$) | $+57.8 / -0.2 / +57.6$ ($12.54, 11.66$) |
| **30.0** | **$+290.9 / +5.3 / +296.2$** ($-0.85, 11.52$) | **$+38.4 / -0.9 / +37.5$** ($0.19, 11.63$) | **$+57.4 / +0.5 / +57.8$** ($12.55, 11.74$) |
| 60.0 | $+282.7 / +6.8 / +289.5$ ($-0.81, 11.20$) | $+35.0 / -0.7 / +34.3$ ($0.20, 11.66$) | $+51.6 / -0.1 / +51.5$ ($12.58, 11.80$) |
| 150.0 | $+246.7 / +6.7 / +253.4$ ($-1.09, 11.20$) | $+27.5 / -1.1 / +26.4$ ($0.22, 11.67$) | $+41.0 / -0.9 / +40.1$ ($12.62, 11.84$) |

**Complete Multi-Start Converged Joint ATNF + Kinematic Factorial Grid (Relied Grid `24x36x32`, Exact Nesting Verified to `<0.01` Across All 15 Models + Non-Isotropic `A2`, Retaining $f_{\rm TM98}(P,\alpha)$):**

| Model (Vis + Decay + Prior) | $k$ | $\ln\mathcal{L}_{\rm ATNF}$ | $\ln\mathcal{L}_{\rm kin}$ | $\ln\mathcal{L}_{\rm joint}$ | Joint BIC | $\Delta$BIC vs. Best | Fitted Decay & Key Birth/Death Parameters | Pred. $d\log B/d\log\tau_{\rm ch}$ |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| **V1 M0** (A1, No DL) | 6 | -7992.65 | -27.31 | -8019.97 | 16086.26 | +720.1 | Const $B$; $\gamma_P=-2.53, \gamma_{\dot{P}}=+1.13$ | -0.3439 |
| **V1 M1** (A1, No DL) | 7 | -7701.68 | -21.86 | -7723.54 | 15501.14 | +135.0 | $\tau_O=27.1$ Myr; $\mu_{B_0}=11.59, \gamma_P=-0.74$ | -0.3926 |
| **V1 M2a** (A1, No DL) | 7 | -7992.62 | -27.41 | -8020.03 | 16094.12 | +728.0 | $\beta=0.000$ (collapses to M0) | -0.3444 |
| **V1 M2b** (A1, No DL) | 7 | -7726.85 | -18.43 | -7745.28 | 15544.60 | +178.4 | $\tau_{H,12}=18.1$ Myr; $\gamma_P=+1.23, \gamma_{\dot{P}}=1.33$ | -0.3996 |
| **V1 M3b** (A1, No DL) | 8 | -7701.68 | -21.86 | -7723.55 | 15508.86 | +142.7 | $\tau_O=27.1$ Myr, $f_c=0.000$ (matches M1) | -0.3926 |
| **V2 M0** (A1, Death V.) | 7 | -7677.45 | -16.12 | -7693.57 | 15441.19 | +75.0 | Const $B$; $\mu_{B_0}=12.64, \gamma_{\dot{E}}=0.32, \log B_{\rm dl}=11.66$ | -0.4070 |
| **V2 M1** (A1, Death V.) | 8 | **-7639.20** | **-16.58** | **-7655.78** | **15373.33** | **+7.2** | **$\tau_O=28.5$ Myr**; $\mu_{B_0}=12.55, \sigma_{B_0}=0.48, \log B_{\rm dl}=11.62$ | **-0.4052** |
| **V2 M2a** (A1, Death V.) | 8 | -7661.06 | -15.30 | -7676.36 | 15414.48 | +48.3 | $\beta=0.186$ ($t_m=10^6$ yr); $\log B_{\rm dl}=12.01$ | -0.4029 |
| **V2 M2b** (A1, Death V.) | 8 | -7676.75 | -15.68 | -7692.43 | 15446.63 | +80.5 | $\tau_{H,12}=188.7$ Myr; $\mu_{B_0}=12.70, \log B_{\rm dl}=11.69$ | -0.4066 |
| **V2 M3b** (A1, Death V.) | 9 | -7639.20 | -16.58 | -7655.78 | 15381.06 | +14.9 | $\tau_O=28.5$ Myr, $f_c=0.000$ (matches M1) | -0.4052 |
| **V3 M0** (A1, Emp $S_{1400}$) | 6 | -7700.42 | -18.41 | -7718.83 | 15483.99 | +117.8 | Const $B$; $\mu_{B_0}=12.74, \log B_{\rm dl}=11.96$ | -0.4193 |
| **V3 M1** (A1, Emp $S_{1400}$) | 7 | -7641.85 | -18.16 | -7660.00 | 15374.05 | +7.9 | **$\tau_O=21.5$ Myr**; $\mu_{B_0}=12.54, \sigma_{B_0}=0.46, \log B_{\rm dl}=11.74$ | -0.4078 |
| **V3 M2a** (A1, Emp $S_{1400}$) | 7 | -7657.96 | -17.33 | -7675.29 | 15404.62 | +38.5 | $\beta=0.189$ ($t_m=10^6$ yr); $\log B_{\rm dl}=12.01$ | -0.4024 |
| **V3 M2b** (A1, Emp $S_{1400}$) | 7 | -7681.91 | -16.76 | -7698.67 | 15451.39 | +85.2 | $\tau_{H,12}=42.2$ Myr; $\mu_{B_0}=12.79, \log B_{\rm dl}=11.88$ | -0.4127 |
| **V3 M3b** (A1, Emp $S_{1400}$) | 8 | -7641.85 | -18.16 | -7660.00 | 15381.77 | +15.6 | $\tau_O=21.5$ Myr, $f_c=0.000$ (matches M1) | -0.4078 |
| **V2 M0** (**A2**, $\sin 2\alpha_0$) | 7 | -7677.75 | -16.36 | -7694.11 | 15442.27 | +76.1 | Const $B$; $\mu_{B_0}=12.77, \gamma_{\dot{E}}=0.26, \log B_{\rm dl}=11.67$ | -0.4067 |
| **V2 M1** (**A2**, $\sin 2\alpha_0$) | 8 | -7639.22 | -16.41 | -7655.63 | 15373.02 | +6.9 | **$\tau_O=31.9$ Myr**; $\mu_{B_0}=12.66, \gamma_{\dot{E}}=0.13, \log B_{\rm dl}=11.70$ | -0.4064 |
| **V3 M0** (**A2**, $\sin 2\alpha_0$) | 6 | -7687.94 | -17.61 | -7705.54 | 15457.41 | +91.2 | Const $B$; $\mu_{B_0}=12.84, \log B_{\rm dl}=11.83$ | -0.4133 |
| **V3 M1** (**A2**, $\sin 2\alpha_0$) | 7 | **-7639.26** | **-16.80** | **-7656.06** | **15366.16** | **0.0 (BEST)** | **$\tau_O=28.7$ Myr**; $\mu_{B_0}=12.63, \sigma_{B_0}=0.48, \log B_{\rm dl}=11.69$ | -0.4063 |

**Why Rapid Crustal Decay + High Core Floor Fails Jointly (`Part 3C-2`, Joint $\Delta\ln\mathcal{L}$ vs. converged M0):** At $\tau_O=3.0$ Myr (`V2`/`V3`), $f_c=0.20 \to -545.4 / -528.2$, $f_c=0.45 \to -150.5 / -141.6$, $f_c=0.70 \to -39.0 / -28.4$. At $\tau_O=8.3$ Myr, $f_c=0.20 \to -284.7 / -279.5$, $f_c=0.45 \to -82.0 / -77.8$, $f_c=0.70 \to -29.8 / -17.2$. Even at $\tau_O=15.0$ Myr, $f_c \ge 0.20$ remains strictly worse than M0 (`-184.1` to `-3.2`) while unfloored slow `M1` ($\tau_O = 21.5\text{--}28.5$ Myr) gains $+37.8$ (`V2`) to $+58.8$ (`V3`) over converged M0.

**Converged Joint 1D Profile-Likelihood Intervals on $\tau_O$ (`Part 3C-1`, Multi-Start Converged & Exact `24x36x32` Evaluated):**

| Joint Model | Converged $\hat{\tau}_O$ (Myr) | $\ln\mathcal{L}_{\rm joint}(\hat{\tau}_O)$ | 68% Profile CI (Myr) | 95% Profile CI (Myr) | $\Delta\ln\mathcal{L}_J(8.3\text{ Myr})$ | $\Delta\ln\mathcal{L}_J(\text{M0})$ | $\Delta$BIC (M1 vs. M0) |
|---|---:|---:|---|---|---:|---:|---:|
| **`V2 M1` (A1 iso)** | **28.5** | **-7655.78** | **[22.1, 36.8]** | **[17.8, 49.4]** | -18.61 | -37.79 | **-67.86** |
| **`V3 M1` (A1 iso)** | **21.5** | **-7660.00** | **[17.6, 27.3]** | **[14.6, 34.8]** | -14.35 | -58.83 | **-109.94** |
| **`V2 M1` (A2 $\sin 2\alpha_0$)** | **31.9** | **-7655.63** | **[26.0, 44.1]** | **[20.9, 59.7]** | -22.55 | -38.49 | **-69.25** |
| **`V3 M1` (A2 $\sin 2\alpha_0$)** | **28.7** | **-7656.06** | **[23.4, 38.5]** | **[19.0, 50.7]** | -21.00 | -49.48 | **-91.25** |
| **`V1 M1` (A1 No DL)** | **27.1** | -7723.54 | [23.0, 33.6] | [19.3, 40.9] | -25.74 | -296.42 | -585.12 |
| *`V2 M1` (A1, w/o J2055)* | *24.1* | *-7653.98* | *[19.2, 32.1]* | *[15.5, 43.0]* | *-13.52* | *-39.34* | *-70.95* |
| *`V3 M1` (A1, w/o J2055)* | *18.5* | *-7657.90* | *[15.3, 23.7]* | *[12.7, 30.2]* | *-9.95* | *-61.22* | *-114.72* |

*Multi-start convergence note:* Re-optimizing every model from multiple diverse starting points with high-resolution `24x36x32` spline and direct exact polishing eliminated all earlier single-start ridge stalls (moving `V3 M1 Joint` from the earlier unconverged $34.6$ Myr stop at $-7662.16$ to $21.5$ Myr at $-7660.00$, and `V2 M1 Joint` from $30.8$ Myr at $-7656.17$ to $28.5$ Myr at $-7655.78$). All nested Joint `M3b` models (collapsing to $f_c=0$) match `M1` to $<0.01$ lnL across all `A1`/`A2` visibility models and subsamples, and boundary-collapsing `V1 M2a` ($\beta=0$) matches `V1 M0` to $0.07$ lnL.

### 4.3 Part 3D: Exact 3-Way Shape Attribution & Reconciled Subsample/Shklovskii Robustness

![ATNF (P, Pdot) with best Joint Liouville contours and 3-way shape attribution](results/fig3_atnf_ppdot_and_attribution.png)

**Exact 3-Way Shape Attribution Ladder (ATNF v2.9.0, $N=2{,}220$, observed $\text{med}(\log P, \log\dot{P})=(-0.194, -14.745)$, $d\log B/d\log\tau_{\rm ch}=-0.4046$; all rows from revised [results/population_likelihood.json](results/population_likelihood.json)):**

| Attribution Stage | $\ln\mathcal{L}_{\rm ATNF}$ | Step $\Delta\ln\mathcal{L}_A$ | Pred. Mean $\log P$ | Pred. Mean $\log\dot{P}$ | Pred. $d\log B/d\log\tau_{\rm ch}$ | Physical Role |
|---|---:|---:|---:|---:|---:|---|
| `A0` Bare M0 ($k_2=0, W=1$) | -18249.53 | — | +1.027 | -16.108 | -0.3935 | Graveyard pile-up without visibility |
| `A1` + TM98 Beaming ($k_2=0$) | -15255.47 | +2994.07 | +0.935 | -16.018 | -0.3415 | Conical beaming $f_{\rm TM}(P,\alpha)$ |
| `A2` + Force-Free Alignment ($k_2=1$) | -13127.92 | +2127.55 | +0.800 | -15.806 | -0.2679 | Alignment reduces beaming at late times |
| `A3` + V2 Vis & Death Valley ($k_2=0$) | -7676.86 | **+10572.67** (vs A0) | -0.187 | -14.800 | **-0.4077** | **99.64% of total gain; sets bulk & slope!** |
| `A4` + Force-Free Alignment + V2 (ATNF M0) | -7677.38 | -0.51 (vs A3) | -0.186 | -14.799 | -0.4076 | Absorbed into $\gamma_{\dot{E}}$ when free; $+27.0$ in V3 (`A8->A9`) |
| `A5` + Slow Secular Decay M1 (V2 ATNF) | -7638.80 | +38.58 (vs A4) | -0.185 | -14.796 | -0.4074 | ATNF-only optimum ($\hat{\tau}_O = 26.0$ Myr) |
| **`A6` + Slow Secular Decay M1 (V2 Joint)** | **-7639.20** | **+38.18** (+57.7 in V3 `A10`) | **-0.185** | **-14.797** | **-0.4052** | **Refinement ($\hat{\tau}_O=28.5$ Myr; $\Delta$BIC $-67.9$ in V2, $-109.9$ in V3)** |

**Reconciled Subsample & Shklovskii Robustness (Multi-Start Converged Joint M0 vs. Joint M1 + 95% Profile CIs under V2 & V3; `S0_full_clean` directly from §4.2):**

| ATNF Subsample ($N$) | V2 Joint $\hat{\tau}_O$ [95% CI] (Myr) | V2 $\Delta$BIC (M1 vs M0) | V3 Joint $\hat{\tau}_O$ [95% CI] (Myr) | V3 $\Delta$BIC (M1 vs M0) | Pred. (V2 M1) vs. Obs. $d\log B/d\log\tau_{\rm ch}$ |
|---|---:|---:|---:|---:|---|
| `S0_full_clean` ($2{,}220$, raw $\dot{P}$) | **28.5** [17.8, 49.4] | **-67.86** | **21.5** [14.6, 34.8] | **-109.94** | $-0.4052$ vs $-0.4046$ |
| `S0_shklovskii_int` ($2{,}220$, $\dot{P}_{\rm int}$) | **28.5** [17.8, 48.7] | **-69.33** | **21.4** [14.6, 34.5] | **-111.55** | $-0.4049$ vs $-0.4046$ |
| `S2_S1400 >= 0.5 mJy` ($809$, flux-lim.) | **28.2** [15.5, 70.6] | **-22.72** | **21.3** [13.0, 42.7] | **-44.25** | $-0.3667$ vs $-0.3733$ |
| `S3_DM <= 150` ($1{,}039$, nearby) | **40.8** [20.0, 96.7] | **-40.44** | **41.2** [21.1, 93.1] | **-38.93** | $-0.4436$ vs $-0.4399$ |

---

## 5. Synthesis: What Remains Open & Weakest Step

- **What is established within the tested models:** (1) On the 35 core kinematic-age pulsars (retaining $f_{\rm TM98}(P,\alpha)$ inside both $\alpha$-integrals over $\sigma_\alpha=5^\circ$), steep power-law decay (`M2a`, $\beta=1.80$) and rapid Hall decay (`M2b`, $\tau_{H,12}=0.46$ Myr) are strongly disfavored across all 35 leave-one-out subsets, whereas the kinematic-only disfavoring of unfloored exponential decay at $\tau_O=8.3$ Myr ($\Delta\ln\mathcal{L}_{\rm vs\,M0}=-7.31$, nominal 95% peak-referenced interval $[15.27, \infty)$ Myr, fixed-M0 crossing $12.52$ Myr) depends strongly on `J2055+3630` (removing it gives $\Delta\ln\mathcal{L}_{\rm vs\,M0}=-0.26$, fixed-M0 crossing $7.29$ Myr, and nominal 95% interval $[9.89, 101.2]$ Myr, consistent with Igoshev 2019's $\gtrsim 8$ Myr limit); (2) $>99.6\%$ of the ATNF $(P,\dot{P})$ cloud shape and its empirical $d\log B/d\log\tau_{\rm ch}=-0.4046$ correlation come from radio beaming, luminosity, and the pair-production death valley; and (3) within our stationary spatially averaged death-valley models (`V2`/`V3`), strictly constant dipole fields (`M0`) are strongly disfavored ($\Delta\text{BIC}=+67.9$ to $+109.9$), with multi-start converged joint fits favoring **slow secular exponential decay with $\hat{\tau}_O = 21.5\text{--}28.5$ Myr under isotropic `A1` (95% profile CIs $[14.6, 34.8]$ and $[17.8, 49.4]$ Myr) and $28.7\text{--}31.9$ Myr under `A2` (95% CIs $[19.0, 50.7]$ and $[20.9, 59.7]$ Myr)**.
- **What remains open:** (i) Direct 3D Galactic spatial-dispersion survey modeling coupling MeerKAT/FAST/SKA flux-calibrated surveys with exact Liouville-pushforward likelihoods to test whether Galactic scale-height drift, non-stationary birth rates, or non-dipolar braking ($n\ne 3$) mimic or shift the inferred slow Ohmic decay; (ii) expanding the VLBI/Gaia kinematic-age + polarization-obliquity sample from $N=35$ to $N>200$ old pulsars ($t_{\rm kin}>10$ Myr) and using full non-Gaussian astrometric age posteriors (as in Igoshev 2019) so kinematic-only bounds no longer hinge on single objects like `J2055+3630`; (iii) coupling early ($t<10^5$ yr) magnetar/fallback field re-emergence (`2410.23585`) to the 1–100 Myr ordinary radio pulsar regime.
- **Weakest step:** Our ATNF inhomogeneous Poisson likelihood models radio selection via a spatially marginalized stationary visibility function $W_{\rm vis}(P,\dot{P},\alpha) = W_{P,\dot{P}}(P,\dot{P})\,f_{\rm TM98}(P,\alpha)$ (and a universal log-normal birth $P_0, B_0$ distribution with braking index $n=3$) rather than a full 3D Galactic spatial-dispersion survey forward simulator, so age-dependent vertical drift out of the Galactic plane could shift the inferred $\tau_O$ within the tested visibility models.

---

## 6. Reproduction Command & Files

All code, cleaned datasets, saved numerical outputs, and figures are self-contained inside this folder:
- [prepare_data.py](prepare_data.py) — Parses official ATNF v2.9.0 (`psrcat.db`) and Tokareva & Biryukov (`2611.38210`) Table 1 into [data/atnf_clean.json](data/atnf_clean.json) and [data/kinematic_sample.json](data/kinematic_sample.json).
- [pulsar_physics.py](pulsar_physics.py) — Shared Numba exact Philippov force-free reduction, all 6 fluence-to-age maps, singularity-free Liouville density, and conditional kinematic-age likelihood retaining $f_{\rm TM98}(P,\alpha)$ inside both $\alpha$-integrals.
- [kinematic_bounds.py](kinematic_bounds.py) — Part 1 & Part 2 verification (`DOP853` ODE + 3×3 Jacobian), conditional kinematic-age scans, nominal peak-referenced 95%/99% intervals vs. fixed-M0 crossings, true-angle beam-factor sensitivity quantification, non-aligning $k_2=0$ control, and complete 35-pulsar leave-one-out analysis ([results/kinematic_bounds.json](results/kinematic_bounds.json)).
- [population_likelihood.py](population_likelihood.py) — Exp 0 (CDF + $N=2\times 10^6$ Forward MC + 5-level convergence) and Part 3A–3D multi-start Joint ATNF + Kinematic factorial inference, exact 1D joint profile-likelihood intervals on $\tau_O$, 3-way attribution, reconciled subsample/Shklovskii robustness (including `S0_full_clean`), and fine-grid check ([results/population_likelihood.json](results/population_likelihood.json)).
- [make_figures.py](make_figures.py) — Generates [results/fig1_kinematic_exclusion.png](results/fig1_kinematic_exclusion.png), [results/fig2_degeneracy_and_joint_profiles.png](results/fig2_degeneracy_and_joint_profiles.png), and [results/fig3_atnf_ppdot_and_attribution.png](results/fig3_atnf_ppdot_and_attribution.png).

**Exact reproduction command** (run from inside the submission folder on $\le 2$ CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 kinematic_bounds.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 population_likelihood.py && \
OMP_NUM_THREADS=2 python3 make_figures.py
```

---

## 7. References (All arXiv Papers Directly Opened and Verified)

- Chen, K. & Ruderman, M. (1993), *ApJ* 402, 264.
- Dirson, L., Pétri, J., & Mitra, D. (2022), *A&A* 667, A82 (`arXiv:2206.13837`).
- Emmering, R. T. & Chevalier, R. A. (1989), *ApJ* 345, 931.
- Faucher-Giguère, C.-A. & Kaspi, V. M. (2006), *ApJ* 643, 332.
- Graber, V., Ronchi, M., Pardo-Araujo, C., & Rea, N. (2024), *ApJ* 968, 16 (`arXiv:2312.14848`).
- Igoshev, A. P. (2019), *MNRAS* 482, 3415 (`arXiv:1810.12922`).
- Igoshev, A. P., Popov, S. B., & Hollerbach, R. (2021), *Universe* 7, 351 (`arXiv:2109.05584`).
- Levin, L., Bagchi, M., Burgay, M., Deller, A. T., & Graber, V. (2026), `arXiv:2607.03087`.
- Manchester, R. N., Hobbs, G. B., Teoh, A., & Hobbs, M. (2005), *AJ* 129, 1993 (ATNF Pulsar Catalogue v2.9.0).
- Pardo Araujo, C., Ronchi, M., Graber, V., & Rea, N. (2025), *A&A* (`arXiv:2412.04070` v2).
- Pardo-Araujo, C. et al. (2026), `arXiv:2601.16159`.
- Philippov, A., Tchekhovskoy, A., & Li, J. G. (2014), *MNRAS* 441, 1879.
- Rankin, J. M. (1993), *ApJ* 405, 285.
- Ruderman, M. A. & Sutherland, P. G. (1975), *ApJ* 196, 51.
- Shi, Z. & Ng, C.-Y. (2024; v4 Apr 2026), *ApJ* (`arXiv:2408.14786`).
- Spitkovsky, A. (2006), *ApJL* 648, L51.
- Tauris, T. M. & Manchester, R. N. (1998), *MNRAS* 298, 625.
- Tokareva, E. & Biryukov, A. (Nov 2026), `arXiv:2611.38210`.
- Yan, Y.-L., Cheng, Q., & Zheng, X.-P. (2024), *JHEAp* (`arXiv:2410.23585`).

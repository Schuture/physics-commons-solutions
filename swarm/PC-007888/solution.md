# PC-007888: Shot-Noise-Deconvolved Hard X-Ray Structure Functions, Deterministic-Shape Null Tests, and 3D Multi-Site Burst Organization in 54 Impulsive Solar Flares

## 1. Executive Summary and Main Claims

We investigate whether impulsive coronal magnetic energy release in solar flares exhibits detectable turbulent intermittency in disk-integrated nonthermal hard X-ray (HXR) emission and what three-dimensional (3D) dynamics organize elementary energy-release bursts in space and time. Combining live high-cadence HXR observations from **Fermi/GBM CTIME** (clock-aligned $0.256\text{ s}$ cadence, $27\text{--}102\text{ keV}$, NaI `n5`) across **$N = 54$ pure-solar, SAA/HV-ramp-free, unclipped, deduplicated GOES M/X-class flares** ($53$ M-class, $1$ X-class), **strict in-catalog Solar Orbiter STIX L1 SCI cross-validation** across **$N_{\rm co} = 24$ flares from the 54** on exact matched impulsive windows and lags ($r = 0.8115\text{--}0.9974$, median $0.9816$), exact unbiased Poisson shot-noise-deconvolved structure functions, deterministic smooth-pulse Poisson null models, a local-prominence burst detector, and converged 3D generative-model forward simulations, we establish **four strictly scoped results**:

1. **No statistically significant turbulent intermittency is detected beyond deterministic smooth sharp-rise pulse profiles (answering Question 1 as an identifiability limit; withdrawing the earlier 15/54 turbulent-intermittency claim):**
   - Across the $N = 54$ pure-solar flares, exact analytical Poisson shot-noise-deconvolved structure functions $\hat{S}_2(\tau), \hat{S}_3(\tau), \hat{S}_4(\tau)$ strictly gated by $\hat{S}_2(\tau) \ge 4.0\,\mathrm{SE}_{\rm shot}$ measure elevated small-scale increment flatness **$K_{1\rm s} = 7.348$** (95% CI $[6.012, 8.434]$; $K_{\rm test} = 7.327$), positive scale-dependent flatness slope **$\gamma_K = 0.1933$** ($[0.1406, 0.2710]$), and Extended Self-Similarity (ESS) ratio **$\zeta(4)/\zeta(2) = 1.8489$** ($[1.7888, 1.9129]$, Wilcoxon $p = 9.78 \times 10^{-4}$ vs. Gaussian $2.0$).
   - **However, these elevated $K$, $\gamma_K > 0$, and $\zeta(4)/\zeta(2) < 2$ values do NOT establish turbulent intermittency.** Testing our earlier wide-kernel ($\sigma = 8\text{--}50$ bins $= 2.0\text{--}12.8\text{ s}$) phase-randomized Gaussian surrogate against a completely smooth, non-turbulent fast-rise exponential-decay (FRED) profile ($2\text{ s}$ Gaussian rise, $30\text{ s}$ decay, peak $600$ cts/$0.256\text{ s}$ bin over background $85$) flags **`50/50` (`100%`)** trials at $p \le 0.01$ on both a full $204.8\text{ s}$ window ($K_{1\rm s} = 52.119$ vs. surrogate $6.237$) and the extracted impulsive core ($K_{1\rm s} = 27.580$ vs. surrogate $4.628$, $\mathrm{ESS} = 1.9167$). Even **noiselessly**, that smooth $2\text{ s}/30\text{ s}$ FRED yields $K_{1\rm s} = 26.585$, $\gamma_K = 0.1647$, and $\mathrm{ESS} = 1.9146$. Moreover, the original null validation masked false positives by testing only a slow $20\text{ s}$ rise and using `n_surr = 80` (making minimum $p = 1/81 = 0.0123 > 0.01$); evaluated at `n_surr = 199`, the legacy phase-randomized surrogate flags `50/50` sharp FREDs, `50/50` 3-pulse smooth FREDs, `50/50` sharp lognormal pulses, `50/50` sharp Norris pulses, `27/50` sharp power-law-decay pulses, and `14/50` (`28%`) of its own $f^{-2}$ Gaussian red-noise null.
   - Replacing the phase-randomized surrogate with exact analytical-gradient Poisson-MLE **deterministic smooth-pulse nulls** across **two distinct smooth pulse families**—piecewise Gaussian-rise/exponential-decay FREDs and $C^\infty$-smooth Norris (2005) asymmetric pulses (`n_surr = 199`)—reduces sharp-FRED false positives from `50/50` to `0/50`–`1/50`, while $C^\infty$ `Multi-Norris` achieves **`0/50`–`1/50` false positives across all seven smooth sharp-rise profiles** (`1/350 = 0.29%` overall, including out-of-family sharp FREDs, lognormal, Norris, and fast-rise power-law-decay pulses). Rerunning all 54 flares collapses excess-$K$ detections at $p \le 0.01$ to **`4/54`** (`4/38` tested; `7/54` at $p \le 0.05$) against `1-FRED`, **`2/54` (`3.7%`, `2/50` tested; `4/54` at $p \le 0.05$)** against BIC-selected `Multi-FRED` ($\tau_r \ge 1.0\text{ s}$), **`0/54` (`0.0%`, `53/54` tested; `2/54` at $p \le 0.05$)** against `Multi-FRED` ($\tau_r \ge 0.5\text{ s}$), and **`0/54` (`0.0%`, `51/54` tested) at both $p \le 0.01$ and $p \le 0.05$** (and **`0/52` on ESS** at both thresholds) against $C^\infty$ `Multi-Norris`. Crucially, deterministic `Multi-FRED` ($\tau_r \ge 1.0\text{ s}$) nulls reproduce all three population-median structure-function observables without any turbulent cascade ($K_{\rm test} = 8.110$ vs. observed $7.327$; $\gamma_K = 0.2491$ vs. $0.1933$; $\mathrm{ESS} = 1.8537$ vs. $1.8489$).
   - Applying an exact unbiased residual structure function $\hat{S}_q^{\rm res}(\tau)$ after subtracting `Multi-Norris` shows that `28/54` flares still retain measurable solar residual variance ($\hat{S}_2^{\rm res} \ge 4\mathrm{SE}$, median variance fraction `0.2936` overall / `0.3256` on those 28 flares) with modest residual flatness ($\hat{K}^{\rm res} = 4.968$, IQR $[3.742, 7.909]$), consistent with unresolved sub-bursts or envelope-modulated fluctuations rather than extreme cascade intermittency. A 6-class synthetic identifiability benchmark (Section 5.2) confirms strong $K_{1\rm s}/\gamma_K/\mathrm{ESS}$ overlap between non-turbulent discrete pulses and turbulent log-Poisson cascades. **We therefore withdraw the conclusion that 15/54 (or 42.6%/66.7%) flares show turbulent intermittency**: whether impulsive coronal energy release is generically turbulent remains **undetermined** from disk-integrated HXR structure functions alone.

2. **Strict in-catalog Solar Orbiter STIX L1 SCI cross-validation confirms the solar origin of the HXR light curves, fine-scale residuals, and shot-noise-deconvolved $K$/ESS measurements (withdrawing STIX classification validation):**
   - We withdraw the earlier 12-flare STIX classification comparison (which included 5 flares outside the 54, fell back to $609\text{ s}$ and $825\text{ s}$ quiet-padded windows for `2410250728` and `2411060304`, and agreed with the main-catalog flag on only 4/7 shared flares).
   - Redoing the cross-check **exclusively on flares from the 54-flare catalog**, on **exact main-catalog impulsive core windows** and **exact matched lags** (all `att_in = False`, `rcr = 0`, `comp_var_frac = 0.0000`, BKG/CFL detectors 8–9 excluded, `PRIMARY EAR_TDEL`-aligned, $r \ge 0.75$), yields **$N_{\rm co} = 24$ in-catalog pairs** ($\Delta t_{\rm nat} \le 4.0\text{ s}$): light-curve Pearson correlation spans $r \in [0.8115, 0.9974]$ (median **`0.9816`**), and matched-lag flatness correlates at Spearman $\rho_S = 0.6904$ ($p = 1.88 \times 10^{-4}$; paired medians GBM $5.374$ vs. STIX $5.508$). Restricting to the **$N_{\rm hi} = 11$ high-cadence pairs ($\Delta t_{\rm nat} \le 2.0\text{ s}$)** yields $\rho_S = \mathbf{0.8818}$ ($p = 3.30 \times 10^{-4}$; paired medians GBM $5.924$ vs. STIX $7.494$) and closely matched paired ESS (GBM **`1.8289`** vs. STIX **`1.8224`**). Moreover, standardized residuals after subtracting a single smooth `1-Norris` pulse correlate positively across both spacecraft on **all 24/24 pairs** ($r \in [0.3434, 0.9754]$, median **`0.7969`**, all $p \le 0.01$; median `0.7622` across $\Delta t \le 2.0\text{ s}$), and even `Multi-Norris` residuals remain positively correlated ($p \le 0.05$) on `18/24` pairs (`8/11` at $\Delta t \le 2.0\text{ s}$), verifying that the multi-burst fine structure is genuine solar emission.
   - On their exact main-catalog impulsive windows ($\tau = 3.0\text{ s}$), `2410250728` ($62\text{ s}$) gives $r = 0.9974$, GBM $K = 3.608$ vs. STIX $3.308$, and `2411060304` ($54\text{ s}$) gives $r = 0.9946$, GBM $K = 5.919$ vs. STIX $6.548$ (neither is strongly elevated or flagged under `Multi-FRED` $\tau_r \ge 0.5\text{ s}$). Comparing against the main-catalog deterministic null flags yields `0/24` vs. `0/24` (`MF(0.5s)`), `1/24` vs. `1/24` with zero overlap (`MF(1s)`), and `0/24` vs. `1/24` (`M-Norris`); thus STIX validates the solar origin of the HXR waveforms, fine structure, and $K$/ESS measurements, **not** a positive binary intermittency classification.

3. **Elementary-burst temporal organization and exact separation of short-scale blending depletion from a memoryless exponential tail:**
   - Our local-prominence two-sample Poisson burst detector ($z_{\rm loc} \ge 3.5$, $z_{\rm bkg} \ge 4.0$, `wlen = 25 s`) achieves `0.000` mean false peaks on 100 flat Poisson realizations and `0.0%`–`2.0%` ($\ge 2$ extra peaks) across slow and sharp-rise FREDs, lognormal, and Norris profiles (`8.0%` on a power-law-decay profile).
   - Across the 20 multi-burst flares ($N_{\rm int} = 176$ rescaled intervals at $z_{\rm thr} = 3.5$; pooled burst $\mathrm{FWHM} = 2.319\text{ s}$, IQR $[1.312, 5.032]\text{ s}$), raw rescaled intervals show local anti-clustering ($L_V = 0.3088$, 95% CI $[0.2764, 0.6736]$, $85.0\%$ with $L_V < 1$, Wilcoxon $p = 2.61 \times 10^{-4}$; $\mathrm{CV}_{\tilde{\tau}} = 0.6417$, $[0.4186, 0.8060]$; pooled Gamma MLE shape $a = 2.6463$, $\Delta\mathrm{AIC} = 70.48$ over raw Exponential, KS $p = 0.9838$), null sequential memory ($M = -0.0278$, $[-0.2547, +0.2156]$, $p = 0.701$), and weak/null amplitude–waiting-time correlation ($r_{A,\Delta t} = -0.1481$, $p = 0.070$).
   - Applying our **deadtime-immune left-truncated memorylessness test** ($\tilde{\tau}' = \tilde{\tau} - \tau_{\rm cut} \mid \tilde{\tau} > \tau_{\rm cut}$): while $\tau_{\rm cut} = 0$ strongly rejects Exponential ($\mathrm{CV}_{\rm ex} = 0.6138$, KS $p = 4.63 \times 10^{-7}$), for every cut $\tau_{\rm cut} \ge 0.40$ ($\Delta t \gtrsim 4\text{--}5\text{ s}$, just above $\sim 2\times\mathrm{FWHM}$), the excess waiting-time tail is statistically indistinguishable from an exact memoryless Exponential ($\tau_{\rm cut} = 0.40$: KS $p = 0.293$; $\tau_{\rm cut} = 1.00$: $\mathrm{CV}_{\rm ex} = 0.9203$, KS $p = 0.680$; $\tau_{\rm cut} = 1.25$: KS $p = 0.576$).

4. **Revised 3D generative-model comparison (without invoking turbulent intermittency):**
   - Equilibrated, stationary 3D anisotropic vector-field Lu–Hamilton SOC avalanches (`Model B`, converged across $L \in \{16, 24, 32, 40\}$ plus one size beyond at $L = 48$ and $\delta t_{\rm SOC} \in \{0.256, 0.512, 1.024\}\text{ s}$) remain disfavored on **objective HXR observables**: averaging over $O(L^2)$ simultaneously toppling sites suppresses small-scale pulse spikiness to $K_{1\rm s} = 3.63\text{--}4.41$ (vs. observed $7.35$), produces overly steep PSDs ($\beta_{\rm PSD} = 2.47\text{--}2.76$) and overly narrow waiting times ($L_V = 0.100\text{--}0.259$, $\mathrm{CV}_{\tilde{\tau}} = 0.318\text{--}0.448$, $\mathrm{CV}_{>1} = 0.713$ at $L = 40$), and fails the 2-sample WTD KS test ($D = 0.250, p = 0.015$ at $L = 40$; $D = 0.255, p = 0.018$ at $L = 48$; $\chi^2_{\rm 8D} = 83.73$ at $L = 40$ / $61.22$ at $L = 48$). Single-sector coherent plasmoid triggering (`Model C1`, $N_{\rm sec} = 1$) is likewise disfavored ($\chi^2_{\rm 8D} = 277.11$, $K_{1\rm s} = 20.24$).
   - **Turbulent-cascade variants (`Model C3a/C3b`) are NOT favored by the HXR data:** adding a Politano–Pouquet 3D MHD log-Poisson cascade overshoots the observed $K_{1\rm s} = 7.35$ to $16.45\text{--}19.87$ and degrades $\chi^2_{\rm 8D}$ from $74.74$ (no-cascade `Model C2`) to $144.04\text{--}258.30$.
   - **Disk-integrated HXR timing degeneracy:** In disk-integrated HXR timing alone, **non-turbulent** independent inhomogeneous-Poisson pulses with an $18\%$ gradual baseline (`Model A1`: $\chi^2_{\rm 8D} = 53.91$, $\Delta\mathrm{AIC} = 0.00$, WTD KS $D = 0.0564, p = 0.711$, $\mathrm{CV}_{>1} = 0.9195$) fit better than zero-baseline **non-turbulent** 4-sector coupled plasmoid reconnection (`Model C2`: $\chi^2_{\rm 8D} = 74.74$, $\Delta\mathrm{AIC} = 22.83$, WTD KS $D = 0.0623, p = 0.589$, $\mathrm{CV}_{>1} = 0.9909$). Both reproduce the disk-integrated WTD, blending-induced $L_V < 1$, null sequential memory, and exponential excess tail via Palm–Khinchin superposition + finite pulse blending. Preferring localized multi-sector reconnection (`Model C2`, intra-ribbon Clark–Evans $R_{\rm CE}(0.18) = 0.838 < 1$, single-sector period $\Delta t_{\rm site} = 21.65\text{ s}$) over spatially uniform Poisson patches (`Model A1`, $R_{\rm CE} = 1.120$, no per-site periodicity) rests strictly on separate published EUV/UV spatial clustering (Hayes et al. 2026) and localized $6\text{--}24\text{ s}$ ribbon-kernel pulsation (Ting Li et al. 2026) observations, while the 3D organizing structures and presence of turbulence remain undetermined from disk-integrated HXR timing alone.

---

## 2. Literature Context and Novelty (Opened Sources Only)

All cited 2025–2026 papers were directly opened and verified:
- **Drake et al. (2025, Space Sci. Rev. 221:27, `10.1007/s11214-025-01153-x`)** & **Russell et al. (2025, UK White Paper, `arXiv:2512.11631v1`)**: Pose as an open problem whether impulsive coronal flare reconnection is generically turbulent and what 3D dynamics organize elementary bursts in space and time.
- **Chitta, Pontin, Priest et al. (2026, A&A, `10.1051/0004-6361/202557253`, `arXiv:2503.12235v2`)**: High-cadence ($2\text{ s}$) Solar Orbiter/EUI observations of one M7.7 flare (SOL2024-09-30T23:47) reveal strand-to-strand magnetic avalanche propagation and rapid few-second reconnection bursts in a filament/flux rope, leaving population generality and HXR timing discrimination open.
- **Corchado Albelo et al. (2026, `arXiv:2602.20470v1`)**: Tracks box-counting fractal dimension $\mathcal{D}_{\rm BC}$ of flare-ribbon leading edges in one M-class flare (2015-06-22), finding strong correlation with reconnection flux rate ($r_S = 0.7$), while explicitly noting (Sec. IV) that ribbon complexity alone *"cannot distinguish the underlying physical details of the reconnection (e.g. plasmoid mediated reconnection, turbulent reconnection)."*
- **To & Russell (2026, `arXiv:2606.06577v1`)**: Analyzes $4{,}593$ Hinode/EIS spectra across $407$ C–M flares, proving that footpoint nonthermal line broadening is predominantly field-aligned rather than isotropic MHD turbulence (Sec. 3), motivating direct coronal nonthermal HXR diagnostics.
- **Ting Li et al. (2026, ApJ, `10.3847/1538-4357/ae80ae`, `arXiv:2606.27641v1`)**: Statistical IRIS study ($\le 2.5\text{ s}$ cadence) of $31$ flares uncovering localized ribbon kernels ($480\text{--}1200\text{ km}$) that "wink" quasi-periodically at **$6\text{--}24\text{ s}$** with shortest heating times of $2\text{--}3\text{ s}$ and slipping speeds of $20\text{--}1800\text{ km s}^{-1}$.
- **Hayes, Collier, Krucker et al. (2026, A&A, `10.1051/0004-6361/202662625`, `arXiv:2608.26438v1`)**: Short-exposure Solar Orbiter/EUI HRI$_{\rm EUV}$ imaging of one flare reveals repeatedly activated clustered ribbon kernels separated by **$\sim 1.4\text{--}1.7\text{ Mm}$**, developing flare loop strands separated by **$\sim 1.3\text{ Mm}$**, and kernel/strand widths of $\sim 0.4\text{--}0.5\text{ Mm}$ (Sec. 3.3).
- **Guité, Charbonneau & Strugarek (2025, `arXiv:2506.23889v1`)** and **Zhang, Liu et al. (2026, `arXiv:2604.00877v1`)**: Study inter-flare (hours–days) waiting-time distributions across connected SOC lattices and global flare catalogs, not intra-flare second-scale impulsive-phase releases.

**What is established here:** (1) Exact unbiased Poisson shot-noise-deconvolved structure functions and exact unbiased residual structure functions across $N = 54$ pure-solar Fermi/GBM flares cross-checked on matched windows/lags against $N_{\rm co} = 24$ in-catalog Solar Orbiter STIX L1 SCI pairs (including cross-spacecraft residual correlations); (2) a quantitative demonstration that deterministic sharp-rise single- and multi-pulse profiles (both Gaussian-rise FREDs and $C^\infty$ Norris 2005 pulses) reproduce the entire observed $K_{1\rm s}$, $\gamma_K$, and $\mathrm{ESS}$ distributions (exposing the failure of phase-randomized surrogates and establishing an identifiability limit for detecting turbulent intermittency from disk-integrated HXR light curves); (3) deadtime-immune left-truncated memorylessness proof that intra-flare burst waiting times have an exact exponential tail above $\tilde{\tau} \ge 0.40$; and (4) converged 3D generative-model discrimination ruling out standalone single-avalanche Lu–Hamilton SOC and single-sector coherent triggering while exposing the non-turbulent `A1`-vs-`C2` Palm–Khinchin timing degeneracy.

---

## 3. Exact Mathematical Formulations, Deterministic-Shape Nulls, and Null Validations

### 3.1 Exact Unbiased Poisson Shot-Noise Deconvolution
Let observed photon counts in two bins separated by lag $\tau = k\Delta t$ be conditionally independent Poisson random variables $C_1 \sim \mathrm{Poisson}(\lambda_1)$ and $C_2 \sim \mathrm{Poisson}(\lambda_2)$, with $\Delta C = C_2 - C_1$, $S = C_2 + C_1$, and $\Delta\lambda = \lambda_2 - \lambda_1$. Exact Skellam/factorial-moment identities yield unbiased polynomial estimators of the latent structure functions:
$$\hat{S}_2(\tau) = \left\langle \Delta C^2 - S \right\rangle, \qquad \mathbb{E}[\hat{S}_2(\tau)] \equiv \langle (\Delta\lambda)^2 \rangle,$$
$$\hat{S}_3(\tau) = \left\langle \Delta C^3 - 3\,\Delta C\, S + 2\,\Delta C \right\rangle, \qquad \mathbb{E}[\hat{S}_3(\tau)] \equiv \langle (\Delta\lambda)^3 \rangle,$$
$$\hat{S}_4(\tau) = \left\langle \Delta C^4 - 6\,\Delta C^2 S + 3\,S^2 + 8\,\Delta C^2 - 6\,S \right\rangle, \qquad \mathbb{E}[\hat{S}_4(\tau)] \equiv \langle (\Delta\lambda)^4 \rangle.$$
For all $24$ co-observed in-catalog Solar Orbiter STIX pairs, `counts_comp_err` gives $V_{\rm ex} \equiv 0$ identically (`comp_var_frac = 0.0000`). To prevent near-zero denominator ratio-estimator blowup in $K_{\rm true}(\tau) = \hat{S}_4(\tau) / \hat{S}_2(\tau)^2$ and ESS $\zeta(4)/\zeta(2) = d\ln\hat{S}_4 / d\ln\hat{S}_2$, every lag is strictly gated by $\hat{S}_2(\tau) \ge 4.0\,\mathrm{SE}_{\rm shot}(\hat{S}_2)$, where $\mathrm{SE}_{\rm shot} = \sqrt{2\langle S^2\rangle / N_{\rm pairs}}$.

### 3.2 Deterministic Smooth-Pulse (FRED & $C^\infty$ Norris 2005) Poisson Nulls and Exact Residual Structure Functions
Why wide-kernel phase-randomized surrogates fail on sharp-rise profiles: a smooth deterministic FRED pulse with fast rise $\tau_r$ and slow decay $\tau_d \gg \tau_r$ concentrates almost all large increments $\Delta\lambda(\tau)$ inside a short rise interval of fraction $f \sim \tau_r / T \ll 1$, giving exact noiseless flatness $K(\tau) \sim 1/f \gg 3$ (e.g., $K_{1\rm s} = 26.585$, $\gamma_K = 0.1647$, $\mathrm{ESS} = 1.9146$ for a $2\text{ s}$ Gaussian rise / $30\text{ s}$ decay FRED). Smoothing with a wide Gaussian kernel ($\sigma = 8\text{--}50$ bins) blurs the sharp rise into the residual, and randomizing Fourier phases smears that edge uniformly across the active duration, artificially collapsing the null flatness to $K \approx 4.6\text{--}6.2$ and producing $50/50$ false positives at $p \le 0.01$.

To account for deterministic asymmetric pulse shapes without assuming turbulence—and verify functional-form invariance—we fit each flare by exact analytical-gradient Poisson maximum likelihood (minimizing exact Poisson deviance $D = 2\sum [C\ln(C/\lambda) - (C - \lambda)]$) using two distinct non-turbulent smooth-pulse families (`n_surr = 199`, minimum $p = 1/200 = 0.005$):
1. **Gaussian-rise / exponential-decay FREDs:** $\hat{\lambda}_M(t) = B + \sum_{k=1}^{M} A_k \exp\!\big(-\tfrac{1}{2}((t - t_k)/\tau_{r,k})^2\big)$ for $t < t_k$ and $A_k\exp(-(t - t_k)/\tau_{d,k})$ for $t \ge t_k$, tested in three nested forms: **`1-FRED`** ($M = 1$, $\tau_r \ge 0.25\text{ s}$, $\tau_d \ge 0.5\text{ s}$), **`Multi-FRED (tr >= 1.0 s)`**, and **`Multi-FRED (tr >= 0.5 s)`** (greedily initialized and jointly optimized up to $M \le 12$ smooth pulses with BIC stopping $\Delta\mathrm{BIC} \ge -10$).
2. **$C^\infty$-smooth Norris (2005) asymmetric pulses:** $\hat{\lambda}_M^{\rm N}(t) = B + \sum_{k=1}^{M} A_k \exp\!\big(2\sqrt{\tau_{1,k}/\tau_{2,k}} - \tau_{1,k}/u_k - u_k/\tau_{2,k}\big)$ for $u_k = t - (t_k - \sqrt{\tau_{1,k}\tau_{2,k}}) > 0$ (zero otherwise), tested as **`1-Norris`** ($M = 1$, $\tau_1 \ge 0.1\text{ s}$, $\tau_2 \ge 0.5\text{ s}$) and BIC-selected **`Multi-Norris`** ($M \le 12$, $\tau_1 \ge 0.25\text{ s}$, $\tau_2 \ge 0.8\text{ s}$). Unlike piecewise Gaussian-rise FREDs, Norris profiles are $C^\infty$ and capture sharper asymmetric onsets without functional-form mismatch.

For coarse STIX/matched-GBM bins ($\Delta t > 0.35\text{ s}$), $\hat{\lambda}_M$ is integrated via 5-point sub-bin quadrature over $[t_i - \Delta t/2, t_i + \Delta t/2]$ (analytical gradients verified to $2.4 \times 10^{-7}$ for FRED and $1.6 \times 10^{-8}$ for Norris against finite differences).

To quantify fluctuations *beyond* a fitted smooth deterministic profile $\mu_i$ without shot-noise bias, we also derive exact unbiased Poisson-deconvolved residual structure functions for $C_i \sim \mathrm{Poisson}(\mu_i + \delta_i)$ with $X = (C_2 - C_1) - (\mu_2 - \mu_1)$, $S = C_2 + C_1$, and $\Delta C = C_2 - C_1$ (verified symbolically):
$$\hat{S}_2^{\rm res}(\tau) = \langle X^2 - S \rangle, \quad \hat{S}_3^{\rm res}(\tau) = \langle X^3 - 3XS + 2\Delta C \rangle, \quad \hat{S}_4^{\rm res}(\tau) = \langle X^4 - 6X^2 S + 3S^2 + 8X\Delta C - 6S \rangle,$$
satisfying $\mathbb{E}[\hat{S}_q^{\rm res}(\tau)] \equiv \langle (\delta_2 - \delta_1)^q \rangle$ for $q \in \{2, 3, 4\}$. Because envelope-modulated Gaussian fluctuations $\delta(t) = A(t)g(t)$ and unmodeled discrete pulses also elevate $\hat{K}^{\rm res} = \hat{S}_4^{\rm res}/(\hat{S}_2^{\rm res})^2$, we use $\hat{S}_q^{\rm res}$ strictly as a descriptive diagnostic of residual variance and flatness beyond `Multi-Norris` rather than as a turbulence classifier.

### 3.3 Bandwidth-Free Local Variation, Time-Rescaling, and Deadtime-Immune Memorylessness Test
From detected elementary burst times $\{t_i\}$ with raw intervals $\Delta t_i = t_{i+1} - t_i$:
1. **Local Variation** (Shinomoto et al. 2003): $L_V = \frac{3}{n-1}\sum_{i=1}^{n-1}\left(\frac{\Delta t_i - \Delta t_{i+1}}{\Delta t_i + \Delta t_{i+1}}\right)^2$, with exact expectation $\mathbb{E}[L_V] = 1.000$ for any smooth inhomogeneous Poisson process with zero free bandwidth parameter.
2. **Adaptive wide-bandwidth Time-Rescaling:** $\tilde{\tau}_i = \Lambda(t_{i+1}) - \Lambda(t_i)$ normalized to unit mean using reflected Gaussian KDE with wide bandwidth $h = \max(60\text{ s},\, 3.5\,\mathrm{median}(\Delta t),\, 0.25\,T_{\rm imp})$, giving $\mathrm{CV}_{\tilde{\tau}}$, $B = (\mathrm{CV}_{\tilde{\tau}} - 1)/(\mathrm{CV}_{\tilde{\tau}} + 1)$, and lag-1 sequential memory $M = \mathrm{corr}(\tilde{\tau}_i, \tilde{\tau}_{i+1})$.
3. **Left-Truncated Memorylessness Test:** For any Poisson process with blending/refractory deadtime $\tau_d \le \tau_{\rm cut}$, shifted excess intervals $\tilde{\tau}' = \tilde{\tau} - \tau_{\rm cut}$ conditioned on $\tilde{\tau} > \tau_{\rm cut}$ are **exactly Exponential** ($\mathrm{CV}_{\rm ex} = 1.000$).

### 3.4 Null Validation Summary (`pillar1_obs_results.json`, `n_surr = 199`)

| Synthetic Null Profile ($50$ trials each, except const-Poisson $300$, flat burst $100$) | $K_{\rm obs}$ med (ESS) | Legacy Phase-Rand FP | `1-FRED` FP | `MF(1s)` FP | `MF(0.5s)` FP | `1-Norris` FP | `M-Norris` FP | Burst $\ge 2$ Extra |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Sharp FRED (2 s rise / 30 s decay, pk 600, bkg 85) — full 205 s** | **52.12** (1.878) | **50 / 50 (100%)** | 1 / 50 (2%) | **0 / 50 (0%)** | 1 / 50 (2%) | **0 / 50 (0%)** | **0 / 50 (0%)** | 0.0% |
| **Sharp FRED (2 s rise / 30 s decay, pk 600, bkg 85) — imp. core** | **27.58** (1.917) | **50 / 50 (100%)** | 1 / 50 (2%) | **0 / 50 (0%)** | **0 / 50 (0%)** | **0 / 50 (0%)** | **0 / 50 (0%)** | 2.0% |
| Slow FRED (20 s rise / 55 s decay, pk 1200, bkg 85) | 3.05 (2.041) | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0.0% |
| Three smooth FREDs (1.5 s/15 s + 2 s/25 s + 1 s/12 s) | 21.81 (1.886) | **50 / 50 (100%)** | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | 0.0% |
| Out-of-family sharp skewed lognormal pulse | 64.69 (1.761) | **50 / 50 (100%)** | 6 / 50 (12%) | 2 / 50 (4%) | 1 / 50 (2%) | **0 / 50 (0%)** | **0 / 50 (0%)** | 0.0% |
| Out-of-family sharp-onset Norris (2005) pulse (1.5 s/25 s) | 91.35 (1.705) | **50 / 50 (100%)** | 32 / 50 (64%) | 20 / 50 (40%) | 16 / 50 (32%) | **2 / 50 (4%)** | **1 / 50 (2%)** | 2.0% |
| Out-of-family fast-rise power-law-decay pulse | 15.66 (2.026) | **27 / 50 (54%)** | 0 / 50 (0%) | 0 / 50 (0%) | 0 / 50 (0%) | **0 / 50 (0%)** | **0 / 50 (0%)** | 8.0% |
| Red-noise ($f^{-2}$) Gaussian + Poisson (slow envelope) | — | **14 / 50 (28%)** | — | — | — | — | — | — |

Additional calibration checks (`pillar1_obs_results.json`):
- **Constant-rate Poisson ($\mu = 100$, $300 \times 2000$ bins):** $\bar{S}_2/\mu = +0.00133$, $\bar{S}_3/\mu^{3/2} = -0.00623$, $\bar{S}_4/\mu^2 = +0.01670$ (unbiased).
- **Flat Poisson burst detector ($z_{\rm thr} = 3.5$, $100$ realizations):** mean FP peaks $= \mathbf{0.000}$, fraction $\ge 6$ peaks $= \mathbf{0.0\%}$.
- **Inhomogeneous Poisson point-process calibration ($250$ each):** dense ($N\sim 35$) $\bar{L}_V = 1.0031$, $\bar{M} = +0.1201$; sparse ($N\sim 12$) $\bar{L}_V = 1.0149$, $\bar{M} = -0.0252$.
- **Functional-form robustness:** While Gaussian-rise `Multi-FRED` still gives `16/50`–`20/50` false positives on out-of-family sharp-onset Norris pulses, $C^\infty$ `Multi-Norris` eliminates that mismatch (`1/50` on Norris and `0/50` on every other smooth sharp-rise family—including Gaussian-rise FREDs, skewed lognormal, and fast-rise power-law-decay pulses—for a combined `1/350 = 0.29%` false-positive rate at nominal $\alpha = 0.01$).

---

## 4. Pillar 1: Multi-Spacecraft Observational Results (Fermi/GBM + Solar Orbiter STIX)

### 4.1 Pure-Solar Clock-Aligned Selection and Instrumental Purity Cuts
Across the 41 UTC dates hosting the deduplicated catalog of $N = 54$ pure-solar unclipped M/X flares ($53$ M-class, $1$ X-class; originally drawn from a 120-date Fermi/GBM archive scan rejecting $53$ contaminated/truncated events, $12$ of which lie on the 41 catalog dates), we enforce four safeguards:
1. **Clock-aligned native $0.256\text{ s}$ binning (`rebin_gbm_native_0256`):** Native $0.256\text{ s}$ bins are used directly and triggered $0.064\text{ s}$ bins are summed in strictly contiguous blocks of $4$ ($Q = 0$, exposure $\in [0.65, 1.05]\,\Delta t$), verified across `n0/n3/n5` on `2403230702` over `980` shared unclipped bins (`corr(n5, n3) = 0.9392`, `corr(n5, n0) = 0.9012`).
2. **SAA / hard-particle / HV-ramp / deadtime-cliff rejection:** Quiet background $\le 145\text{ cts}/0.256\text{ s}$, $\mathrm{pk}_{12-27}/\mathrm{pk}_{27-102} \ge 0.35$, $\mathrm{pk}_{300-1000}/\mathrm{pk}_{27-102} \le 0.25$, $\mathrm{SNR} \ge 15$, $\min(C_{\rm imp}) \ge 0.35\,\mathrm{bkg}$, no peak truncated within $15$ bins of a `~valid_exp` deadtime cliff, and peak separation $\ge 240\text{ s}$.
3. **Contiguous impulsive-core windowing:** $2\text{ s}$-smoothed excess $\ge \max(0.05\,\mathrm{pk}_{\rm sm}, 4\sigma_{\rm sm})$, bridging gaps $\le 15\text{ s}$ ($\pm 4\text{ s}$ pad).

### 4.2 Population Structure Functions, Deterministic-Null Reruns, and Burst Organization ($N = 54$)

| Subset | $N_{\rm fl}$ ($N_{\ge 6}$) | `1-FRED` $p\le 0.01$ (tested) | `MF(1s)` $p\le 0.01$ ($p\le 0.05$) | `MF(0.5s)` $p\le 0.01$ ($p\le 0.05$) | `M-Norris` $p\le 0.01$ ($p\le 0.05$) | $K_{1\rm s}$ (`MF(1s)` / `M-Norris` null) | $\gamma_K$ (`MF(1s)` null) | $\zeta(4)/\zeta(2)$ (`MF(1s)` null) | $\beta_{\rm PSD}$ | $L_V$ | $\mathrm{CV}_{\tilde{\tau}}$ | $M$ | $\mathrm{CV}_A$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **All Pure-Solar ($\mathrm{SNR}\ge 15$)** | **54 (20)** | **4/54** (38) | **2/54** (4/54) | **0/54** (2/54) | **0/54** (**0/54**) | **7.348** (8.110 / 10.959) | **0.1933** (0.2491) | **1.8489** (1.8537) | **1.3456** | **0.3088** | **0.6417** | **-0.0278** | **0.8132** |
| Low-SNR ($15 \le \mathrm{SNR} < 35$) | 23 (6) | 0/23 (12) | 0/23 (0/23) | 0/23 (0/23) | 0/23 (0/23) | 8.092 (13.635 / 16.761) | 0.2431 (0.3586) | 1.8118 (1.7618) | 0.5766 | 0.9550 | 0.9144 | -0.3216 | 0.4032 |
| **High-SNR ($\mathrm{SNR} \ge 35$)** | **31 (14)** | 4/31 (26) | **2/31** (4/31) | **0/31** (2/31) | **0/31** (**0/31**) | **7.314** (7.520 / 9.636) | **0.1903** (0.2006) | **1.8492** (1.8858) | **1.7364** | **0.2870** | **0.5607** | **+0.1582** | **1.0882** |
| **Bright ($\mathrm{SNR} \ge 80$)** | **18 (11)** | 4/18 (18) | **2/18** (4/18) | **0/18** (2/18) | **0/18** (**0/18**) | **7.544** (7.219 / 9.636) | **0.2239** (0.2198) | **1.8310** (1.8822) | **2.2140** | **0.2805** | **0.5440** | **+0.2061** | **1.1391** |
| M-class only | 53 (20) | 4/53 (37) | 2/53 (4/53) | 0/53 (2/53) | 0/53 (0/53) | 7.348 (8.040 / 10.957) | 0.1963 (0.2480) | 1.8487 (1.8563) | 1.3586 | 0.3088 | 0.6417 | -0.0278 | 0.8132 |

*Notes:* For comparison, the withdrawn, uncalibrated legacy phase-randomized surrogate flags `17/54` at $p \le 0.01$ (`24/54` at $p \le 0.05$) at `n_surr = 199` (median null $K = 4.440$, vs. `15/54` at `n_surr = 120` in the original submission). Under `1-FRED`, 16 low-SNR multi-burst flares are too multi-peaked for a single smooth FRED to generate $\hat{S}_2 \ge 3\,\mathrm{SE}_{\rm shot}$ at $\tau_{\rm test}$ (median reduced Poisson deviance $4.38$; `1-Norris` flags `6/54` across `30/54` tested). By contrast, parsimonious BIC-selected multi-pulse fits use a median of $M = 4$ pulses (IQR $[3, 7]$, parameter/bin ratio `4.8%`, reduced deviance `1.56`, `50/54` tested) for `MF(1s)`, $M = 5$ pulses (IQR $[3, 8]$, `4.7%`, reduced deviance `1.51`, `53/54` tested) for `MF(0.5s)`, and $M = 5$ pulses (IQR $[3, 9]$, `4.8%`, reduced deviance `1.46`, `51/54` tested) for `M-Norris`. The only 2 flares flagged at $p \le 0.01$ under `MF(1s)` are `2211111136` and `2510140036`; neither remains flagged under `MF(0.5s)` (`0/54` at $p \le 0.01$, `2/54` at $p \le 0.05$ [`2411060304`, `2412230628`]) or `M-Norris` (`0/54` at both $p \le 0.01$ and $p \le 0.05$). Among the 15 flares originally flagged, **`0/15` survive even at $p \le 0.05$** under either `MF(0.5s)` (all $p_K \ge 0.1383$) or `M-Norris` (all $p_K \ge 0.1570$). Testing ESS $\zeta(4)/\zeta(2)$ against the same nulls yields `4/52` at $p \le 0.01$ under `MF(1s)`, `0/52` ($2/52$ at $p \le 0.05$) under `MF(0.5s)`, and **`0/52` at both $p \le 0.01$ and $p \le 0.05$** under `M-Norris`. Finally, exact unbiased residual structure functions (Section 3.2) after subtracting `M-Norris` detect residual variance ($\hat{S}_2^{\rm res} \ge 4\mathrm{SE}$) in `28/54` flares (median variance fraction `0.2936` overall / `0.3256`, IQR $[0.1690, 0.4501]$, on those 28 flares) with modest residual flatness $\hat{K}^{\rm res} = \mathbf{4.968}$ (IQR $[3.742, 7.909]$, $N = 26$ with $\hat{S}_4^{\rm res} > 0$), consistent with unresolved solar sub-bursts or weakly non-Gaussian fluctuations rather than extreme cascade intermittency.

### 4.3 Pooled Rescaled WTD MLE Fits & Deadtime-Immune Left-Truncated Test ($N_{\rm int} = 176$)

| Parametric WTD Model | $k$ | MLE Parameters | $\ln \mathcal{L}$ | $\mathrm{AIC}$ | $\Delta\mathrm{AIC}$ | KS $D$ | KS $p$ |
|---|---:|---|---:|---:|---:|---:|---:|
| **Gamma** | 2 | $a = 2.6463$, $\theta = 0.3779$ | -139.76 | 283.52 | **0.00** | **0.0338** | **0.9838** |
| Weibull | 2 | $c = 1.7245$, $\lambda = 1.1261$ | -141.72 | 287.44 | 3.92 | 0.0500 | 0.7515 |
| LogNormal | 2 | $\sigma = 0.6768$, $s = 0.8182$ | -145.70 | 295.40 | 11.88 | 0.0545 | 0.6513 |
| Exponential (Poisson) | 1 | $\lambda = 1.0000$ | -176.00 | 354.00 | 70.48 | 0.2065 | $4.63\times 10^{-7}$ |
| Lomax Power-Law | 2 | $\alpha \to \infty$ (reduces to Exp) | -176.00 | 356.00 | 72.48 | 0.2065 | $4.63\times 10^{-7}$ |

**Left-Truncated Memorylessness Test ($\tilde{\tau}' = \tilde{\tau} - \tau_{\rm cut} \mid \tilde{\tau} > \tau_{\rm cut}$):**
- $\tau_{\rm cut} = 0.00$ ($N=176$): $\mathrm{CV}_{\rm ex} = 0.6138$, KS $D = 0.2065$ ($p = 4.63\times 10^{-7}$).
- $\tau_{\rm cut} = 0.20$ ($N=171$): $\mathrm{CV}_{\rm ex} = 0.7306$, KS $D = 0.1323$ ($p = 4.51\times 10^{-3}$).
- $\tau_{\rm cut} = 0.40$ ($N=153$): $\mathrm{CV}_{\rm ex} = 0.8250$, KS $D = 0.0781$ ($p = 0.293$).
- $\tau_{\rm cut} = 0.60$ ($N=121$): $\mathrm{CV}_{\rm ex} = 0.8297$, KS $D = 0.0869$ ($p = 0.302$).
- $\tau_{\rm cut} = 0.80$ ($N=94$): $\mathrm{CV}_{\rm ex} = 0.8413$, KS $D = 0.0927$ ($p = 0.372$).
- $\tau_{\rm cut} = 1.00$ ($N=76$): $\mathrm{CV}_{\rm ex} = 0.9203$, KS $D = 0.0804$ ($p = 0.680$).
- $\tau_{\rm cut} = 1.25$ ($N=47$): $\mathrm{CV}_{\rm ex} = 0.7987$, KS $D = 0.1105$ ($p = 0.576$).
- $\tau_{\rm cut} = 1.50$ ($N=33$): $\mathrm{CV}_{\rm ex} = 0.7568$, KS $D = 0.1638$ ($p = 0.304$).

Thus the $\Delta\mathrm{AIC} = 70.48$ rejection of a raw Exponential distribution arises strictly from short-interval depletion ($\tilde{\tau} < 0.40$, consistent with finite pulse-width blending $\mathrm{FWHM} = 2.319\text{ s}$ plus local refractory times), while intervals beyond $\tilde{\tau} \ge 0.40$ follow an exact memoryless exponential tail ($p = 0.29\text{--}0.68$).

### 4.4 Strict In-Catalog Solar Orbiter STIX L1 SCI Cross-Validation ($N_{\rm co} = 24$, `stix_gbm_crossval.csv`)

We withdraw the original 12-flare STIX classification table (which included 5 flares outside the 54, fell back to 609 s and 825 s quiet-padded windows on `2410250728` and `2411060304`, and agreed with the main-catalog flag on only 4/7 shared flares). Below is the complete revised cross-validation restricted **exclusively to flares from the 54-flare main catalog**, evaluated strictly on each flare's **exact main-catalog impulsive core window** (coverage $\ge 75\%$, $n_{\rm bins} \ge 18$, $\Delta t_{\rm nat} \le 4.0\text{ s}$, `att_in = False`, `rcr = 0`, `comp_var_frac = 0.0000`, $r \ge 0.75$) and **exact matched lag** $\tau_{\rm match}$:

| Flare ID | Date | GOES | $\Delta t_{\rm nat}$ (s) | $N_{\rm bin}$ | $r$ | $\tau_{\rm match}$ (s) | GBM$_{0.256}$ $K$ | GBM$_{\rm bin}$ $K$ | STIX $K$ | GBM ESS | STIX ESS | `MF(1s)` Cat / STIX | `MF(0.5s)` Cat / STIX |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|
| `2509270708` | 2025-09-27 | M1.1 | 0.3 | 256 | 0.9646 | 0.9 | 3.967 | 5.345 | 4.066 | 1.8966 | 1.8742 | F / F | F / F |
| `2509290145` | 2025-09-29 | M1.4 | 0.3 | 369 | 0.9748 | 0.9 | 7.913 | 9.471 | 10.156 | 1.8170 | 1.6195 | F / F | F / F |
| `2302241713` | 2023-02-24 | M1.2 | 0.5 | 155 | 0.8994 | 2.0 | 4.509 | 3.839 | 0.395 | 2.1280 | 4.7427 | F / F | F / F |
| `2402042055` | 2024-02-04 | M1.3 | 0.5 | 177 | 0.8489 | 1.0 | 7.774 | 7.546 | 7.494 | 1.8289 | 1.5790 | F / F | F / F |
| `2510140036` | 2025-10-14 | M2.0 | 1.0 | 49 | 0.9883 | 1.0 | 9.229 | 7.456 | 10.193 | 1.7352 | 1.6334 | T / F | F / F |
| `2510180220` | 2025-10-18 | M1.2 | 1.0 | 101 | 0.9838 | 1.0 | 6.353 | 5.924 | 8.222 | 1.4590 | 1.4658 | F / F | F / F |
| `2511050502` | 2025-11-05 | M1.0 | 1.0 | 57 | 0.9878 | 1.0 | 7.050 | 6.472 | 7.793 | 1.8704 | 1.8224 | F / F | F / F |
| `2204181719` | 2022-04-18 | M1.9 | 2.0 | 58 | 0.9190 | 4.0 | 4.570 | 4.842 | 3.838 | 1.3064 | 2.2720 | F / F | F / F |
| `2402041826` | 2024-02-04 | M1.1 | 2.0 | 34 | 0.9802 | 4.0 | 3.498 | 3.011 | 2.915 | 1.8788 | 1.9295 | F / F | F / F |
| `2402090039` | 2024-02-09 | M3.2 | 2.0 | 72 | 0.9831 | 2.0 | 8.211 | 8.767 | 9.067 | 1.5616 | 1.3526 | F / F | F / F |
| `2403222116` | 2024-03-22 | M1.1 | 2.0 | 38 | 0.9850 | 2.0 | 8.029 | 5.403 | 6.556 | 1.9597 | 1.8751 | F / F | F / F |
| `2410170217` | 2024-10-17 | M1.0 | 3.0 | 35 | 0.9879 | 3.0 | 7.249 | 4.491 | 5.769 | — | — | F / F | F / F |
| **`2410250728`** | 2024-10-25 | M1.2 | 3.0 | 22 | **0.9974** | 3.0 | 4.134 | **3.608** | **3.308** | — | — | F / F | F / F |
| `2410260602` | 2024-10-26 | M2.1 | 3.0 | 63 | 0.9552 | 18.0 | 5.699 | 5.301 | 2.167 | — | — | F / F | F / F |
| `2410281623` | 2024-10-28 | M4.2 | 3.0 | 29 | 0.9175 | 6.0 | 1.689 | 2.091 | 1.876 | — | — | F / F | F / F |
| **`2411060304`** | 2024-11-06 | M1.2 | 3.0 | 20 | **0.9946** | 3.0 | 5.752 | **5.919** | **6.548** | — | — | F / T | F / F |
| `2411180520` | 2024-11-18 | M1.1 | 3.0 | 108 | 0.9619 | 3.0 | 13.715 | 10.215 | 5.247 | — | — | F / F | F / F |
| `2411181858` | 2024-11-18 | M2.0 | 3.0 | 91 | 0.9400 | 9.0 | 6.048 | 5.450 | 13.120 | — | — | F / F | F / F |
| `2412081609` | 2024-12-08 | M1.5 | 3.0 | 36 | 0.9956 | 3.0 | 3.800 | 4.100 | 4.364 | — | — | F / F | F / F |
| `2412130317` | 2024-12-13 | M1.0 | 3.0 | 19 | 0.9617 | 6.0 | 4.296 | 3.693 | 3.806 | — | — | F / F | F / F |
| `2412131425` | 2024-12-13 | M1.1 | 3.0 | 19 | 0.9950 | 3.0 | 6.667 | 4.446 | 3.902 | — | — | F / F | F / F |
| `2412230628` | 2024-12-23 | M1.1 | 3.0 | 25 | 0.9926 | 3.0 | 6.729 | 6.946 | 5.184 | — | — | F / F | F / F |
| `2502030546` | 2025-02-03 | M3.1 | 3.0 | 40 | 0.9877 | 3.0 | 7.515 | 6.094 | 6.407 | — | — | F / F | F / F |
| `2209301614` | 2022-09-30 | M3.0 | 4.0 | 223 | 0.8115 | 4.0 | 9.668 | 4.742 | 11.972 | — | — | F / F | F / F |

**Summary of in-catalog STIX cross-validation ($N_{\rm co} = 24$):**
- **Waveforms, fine-scale residuals, and structure-function observables:** Median Pearson $r = 0.9816$ ($[0.8115, 0.9974]$); matched-lag flatness correlates at Spearman $\rho_S = 0.6904$ ($p = 1.88 \times 10^{-4}$; medians GBM $5.374$ vs. STIX $5.508$). Across the $N_{\rm hi} = 11$ high-cadence ($\Delta t \le 2.0\text{ s}$) pairs, $\rho_S = 0.8818$ ($p = 3.30 \times 10^{-4}$; medians GBM $5.924$ vs. STIX $7.494$) and paired ESS agrees to $0.4\%$ (GBM $1.8289$ vs. STIX $1.8224$). Cross-spacecraft Pearson correlations of standardized residuals (`stix_gbm_crossval.csv`) after subtracting `1-Norris` are strongly positive on **all 24/24 pairs** ($r \in [0.3434, 0.9754]$, median `0.7969`, all $p \le 0.01$; median `0.7622`, $r \in [0.3509, 0.9494]$, $p$ down to $3.6 \times 10^{-119}$ on the 11 $\Delta t \le 2.0\text{ s}$ pairs), and remain positively correlated ($p \le 0.05$) on `18/24` pairs (`8/11` at $\Delta t \le 2.0\text{ s}$, median $r = 0.4250$ overall / `0.2576` at $\Delta t \le 2.0\text{ s}$) even after subtracting `Multi-Norris`, confirming genuine solar multi-burst structure across both spacecraft. *(On `2302241713`, low STIX counts per $0.5\text{ s}$ bin yield noisy fourth-order $\hat{S}_4$ fluctuations with $\hat{K} = 0.395$ and $\mathrm{ESS} = 4.74$, retained without cherry-picking.)*
- **Classification against main catalog (why STIX classification validation is withdrawn):** Under `MF(0.5s)`, `0/24` main-catalog and `0/24` STIX flares are flagged; under `MF(1s)`, `1/24` main-catalog (`2510140036`) and `1/24` STIX (`2411060304`) are flagged with zero overlap; under `M-Norris`, `0/24` main-catalog and `1/24` STIX (`2411060304`) are flagged; and under the withdrawn legacy phase-randomized surrogate ($20$ pairs with $n_{\rm bins} \ge 25$), STIX agrees with the main catalog on only `15/20` (`TP=2, FP=3, FN=2, TN=13`). STIX therefore validates only the solar origin of the HXR light curves, fine structure, and shot-noise-deconvolved $K$/ESS measurements.

### 4.5 Robustness Across Detection Threshold, Bandwidth, and Cadence Coarsening

| Sensitivity Sweep | Parameter | $N_{\rm fl} \ge 6$ ($N_{\rm int}$) | $K_{\rm ref}$ | $\gamma_K$ | $\zeta(4)/\zeta(2)$ | $L_V$ | $\mathrm{CV}_{\tilde{\tau}}$ | $\mathrm{CV}_{>1}$ | $M$ | $\Delta t_{\rm med}$ (s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $z_{\rm thr}$ (`adapt_3.5dt`) | $3.0$ | 25 (252) | — | — | — | 0.4776 | 0.6808 | 0.8965 | -0.2085 | 11.264 |
| $z_{\rm thr}$ (`adapt_3.5dt`) | **3.5** | **20 (176)** | — | — | — | **0.3088** | **0.6417** | **0.9203** | **-0.0277** | **9.280** |
| $z_{\rm thr}$ (`adapt_3.5dt`) | $4.0$ | 13 (120) | — | — | — | 0.2935 | 0.5331 | 0.8571 | -0.0654 | 6.400 |
| $z_{\rm thr}$ (`adapt_3.5dt`) | $4.5$ | 9 (93) | — | — | — | 0.3205 | 0.5331 | 0.8271 | -0.0719 | 5.632 |
| Detrending bw ($z=3.5$) | `fixed_60s` | 20 (176) | — | — | — | 0.3088 | 0.5979 | 0.9402 | -0.0604 | 9.280 |
| Detrending bw ($z=3.5$) | `fixed_120s` | 20 (176) | — | — | — | 0.3088 | 0.6595 | 0.8974 | -0.0594 | 9.280 |
| Cadence coarsening | $0.256\text{ s}$ | 20 ($N=54$) | 7.347 | 0.1560 | 1.8778 | 0.3088 | 0.6417 | — | -0.0277 | — |
| Cadence coarsening | $0.512\text{ s}$ | 12 ($N=54$) | 7.216 | 0.2856 | 1.7858 | 0.3536 | 0.5551 | — | -0.0631 | — |
| Cadence coarsening | $1.024\text{ s}$ | 12 ($N=53$) | 7.600 | 0.2331 | 1.8354 | 0.3103 | 0.5399 | — | -0.0557 | — |
| Cadence coarsening | $2.048\text{ s}$ | 5 ($N=43$) | 7.350 | 0.2517 | 1.8135 | 0.2119 | 0.3742 | — | -0.1365 | — |

---

## 5. Pillar 2: Converged 3D Generative Models, Identifiability Benchmark, and Quantitative Discrimination

### 5.1 Forward-Modeling Setup and Explicit Convergence Tables (+ One Size Beyond)
Every generative model draws flare durations, peak count rates, and backgrounds directly from the empirical Pillar 1 catalog (`obs_pooled_arrays.npz`), adds exact Poisson counting noise, and passes synthetic light curves through the identical Pillar 1 pipeline.

#### Table 5.1a — Model B (3D Anisotropic Vector-Field Lu–Hamilton SOC) Equilibrated Lattice Convergence ($L = 16\text{--}40$ + Beyond $L = 48$) & $\delta t_{\rm SOC}$ Sensitivity

| Run | $L$ ($\delta t_{\rm SOC}$) | $N_{\rm av}$ | $\alpha_E$ | $\langle E\rangle_{1\rm st} / \langle E\rangle_{2\rm nd}$ | $K_{1\rm s}$ | $\gamma_K$ | $\zeta(4)/\zeta(2)$ | $\beta_{\rm PSD}$ | $L_V$ | $\mathrm{CV}_{\tilde{\tau}}$ | WTD KS $D$ | $\chi^2_{\rm 8D}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `SOC_3D_L16` | 16 ($0.512\text{ s}$) | 9,704 | 1.807 | 12.88 / 31.50 | 3.831 | 0.177 | 1.881 | 2.465 | 0.259 | 0.448 | 0.210 | 55.69 |
| `SOC_3D_L24` | 24 ($0.512\text{ s}$) | 30,668 | 1.955 | 9.47 / 17.71 | 3.895 | 0.136 | 1.926 | 2.552 | 0.193 | 0.387 | 0.236 | 66.27 |
| `SOC_3D_L32` | 32 ($0.512\text{ s}$) | 53,559 | 2.008 | 9.61 / 13.60 | 3.626 | 0.179 | 1.897 | 2.549 | 0.175 | 0.433 | 0.175 | 59.27 |
| **`SOC_3D_L40`** (prod) | **40 ($0.512\text{ s}$)** | 109,392 | 2.052 | **8.92 / 12.38** | **3.712** | **0.200** | **1.865** | **2.763** | **0.100** | **0.318** | **0.250** | **83.73** |
| **`SOC_3D_L48`** (**beyond**) | **48 ($0.512\text{ s}$)** | 116,000 | 2.133 | **8.48 / 9.63** | **4.409** | **0.230** | **1.865** | **2.569** | **0.243** | **0.400** | **0.255** | **61.22** |
| `SOC_L48_dt0.256s` | 48 ($0.256\text{ s}$) | — | — | — | 3.650 | 0.167 | 1.909 | 2.627 | — | — | — | — |
| `SOC_L48_dt0.512s` | 48 ($0.512\text{ s}$) | — | — | — | 4.159 | 0.183 | 1.892 | 2.569 | 0.186 | 0.360 | — | 62.65 |
| `SOC_L48_dt1.024s` | 48 ($1.024\text{ s}$) | — | — | — | 3.915 | 0.095 | 1.931 | 2.296 | 0.239 | 0.374 | 0.182 | 65.86 |

#### Table 5.1b — Model C3 & Model A Convergence ($\Delta t_{\rm sim}$, Cascade Depth $M_{\rm casc}$, and $N_{\rm real}$, + One Size Beyond Each)

| Convergence Axis | Setting | $N_{\rm int}$ | $K_{1\rm s}$ | $\gamma_K$ | $\zeta(4)/\zeta(2)$ | $\beta_{\rm PSD}$ | $L_V$ | $\mathrm{CV}_{\tilde{\tau}}$ | $\mathrm{CV}_{>1}$ | WTD KS $D$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Model C3 $\Delta t_{\rm sim}$ | $0.040\text{ s}$ | 449 | 15.672 | 0.134 | 1.887 | 2.172 | 0.378 | 0.584 | 0.840 | 0.072 |
| Model C3 $\Delta t_{\rm sim}$ | $0.020\text{ s}$ | 466 | 15.367 | 0.150 | 1.862 | 2.045 | 0.374 | 0.565 | 0.946 | 0.060 |
| Model C3 $\Delta t_{\rm sim}$ (prod) | **$0.010\text{ s}$** | 415 | 16.631 | 0.134 | 1.878 | 2.075 | 0.383 | 0.616 | 1.033 | 0.056 |
| Model C3 $\Delta t_{\rm sim}$ (**beyond**) | **$0.005\text{ s}$** | 426 | 18.682 | 0.129 | 1.876 | 1.997 | 0.404 | 0.607 | 0.883 | 0.064 |
| Model C3 $M_{\rm casc}$ | $9$ ($2^9=512$) | 448 | 19.157 | 0.137 | 1.884 | 1.973 | 0.483 | 0.557 | 0.992 | 0.051 |
| Model C3 $M_{\rm casc}$ | $10$ ($2^{10}=1024$) | 436 | 16.680 | 0.132 | 1.886 | 2.004 | 0.453 | 0.595 | 0.939 | 0.040 |
| Model C3 $M_{\rm casc}$ (prod) | **$11$ ($2^{11}=2048$)** | 458 | 17.243 | 0.126 | 1.883 | 2.052 | 0.443 | 0.605 | 1.007 | 0.047 |
| Model C3 $M_{\rm casc}$ (**beyond**) | **$12$ ($2^{12}=4096$)** | 450 | 18.012 | 0.128 | 1.888 | 2.012 | 0.433 | 0.637 | 0.883 | 0.088 |
| Model C3 $N_{\rm real}$ | $40$ | 183 | 19.747 | 0.136 | 1.871 | 2.225 | 0.393 | 0.577 | 0.827 | 0.078 |
| Model C3 $N_{\rm real}$ | $80$ | 453 | 19.747 | 0.138 | 1.871 | 2.225 | 0.389 | 0.598 | 0.875 | 0.044 |
| Model C3 $N_{\rm real}$ (**beyond**) | **$160$** | 873 | 16.848 | 0.132 | 1.882 | 2.112 | 0.406 | 0.601 | 0.979 | 0.049 |
| Model A1 $N_{\rm real}$ | $40 / 80 / \mathbf{160}$ | 312 / 608 / 1241 | 11.28 / 12.31 / 11.80 | 0.256 / 0.223 / 0.228 | 1.790 / 1.812 / 1.814 | 2.15 / 2.04 / 2.06 | 0.363 / 0.402 / 0.364 | 0.659 / 0.632 / 0.594 | 1.036 / 1.024 / 1.044 | 0.060 / 0.047 / 0.043 |

### 5.2 6-Class Synthetic Identifiability Benchmark (Non-Turbulent vs. Turbulent Profiles, `pillar2_models_results.json`)

Evaluating $30$ realizations each ($102.4\text{ s}$ duration, $0.256\text{ s}$ cadence, `n_surr = 199`) demonstrates why neither total-light-curve structure functions ($K_{1\rm s}$, $\gamma_K$, $\mathrm{ESS}$) nor residual flatness $\hat{K}^{\rm res}$ after smooth-envelope subtraction can uniquely diagnose turbulent cascades in disk-integrated HXR light curves:

| Synthetic Class ($30$ realizations each) | Turbulent Cascade? | $K_{1\rm s}$ med | $\gamma_K$ med | ESS med | Legacy Phase-Rand | `1-FRED` | `MF(1s)` | `MF(0.5s)` | `M-Norris` | Res. $\ge 4\mathrm{SE}$ ($\hat{K}^{\rm res}$) |
|---|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Reviewer_FRED_2s_30s` | No | 24.52 | 0.220 | 1.882 | **30 / 30** | 1 / 30 | 0 / 30 | 2 / 30 | **0 / 30** | 0 / 30 (—) |
| `Three_Smooth_FREDs` | No | 10.13 | 0.168 | 1.910 | **30 / 30** | 0 / 30 | 0 / 30 | 0 / 30 | **0 / 30** | 7 / 30 (7.12) |
| `Model_A1_PoissonPulses` | No | 14.16 | 0.280 | 1.762 | **29 / 30** | 1 / 30 | 26 / 30 | 1 / 30 | **2 / 30** | 30 / 30 (12.98) |
| `Model_C2_4SecPlasmoid_NoTurb` | No | 12.63 | 0.150 | 1.891 | **27 / 30** | 0 / 30 | 12 / 30 | 0 / 30 | **0 / 30** | 30 / 30 (10.06) |
| `Model_C3a_4SecPlasmoid_LogPois` | **Yes** | 22.54 | 0.179 | 1.862 | 30 / 30 | 0 / 30 | 18 / 30 | 0 / 30 | **0 / 30** | 30 / 30 (17.89) |
| `SlowFRED_x_LogPois_Cascade` | **Yes** | 10.15 | 0.174 | 1.835 | 27 / 30 | 2 / 30 | 4 / 30 | 1 / 30 | **4 / 30** | 30 / 30 (8.03) |

Every non-turbulent sharp-rise or discrete-burst class triggers the legacy phase-randomized surrogate $27/30\text{--}30/30$ times and yields $K_{1\rm s} = 10.1\text{--}24.5$, $\gamma_K = 0.15\text{--}0.28$, and $\mathrm{ESS} = 1.76\text{--}1.91$, directly overlapping the turbulent cascade controls (`SlowFRED_x_LogPois_Cascade`: $K = 10.15, \gamma_K = 0.174, \mathrm{ESS} = 1.835$). Both `MF(0.5s)` and `M-Norris` suppress false positives across all 4 non-turbulent classes (`0–2/30`) while absorbing most log-Poisson cascade variance (`0/30` on `C3a`, `1/30`–`4/30` on `SlowFRED_x_LogPois`). Moreover, exact unbiased residual flatness beyond `M-Norris` is *higher* on non-turbulent discrete pulses (`Model A1`: $\hat{K}^{\rm res} = 12.98$; `Model C2`: $10.06$) than on turbulent `SlowFRED_x_LogPois_Cascade` ($8.03$)—and all exceed the observed 54-flare median ($4.97$)—confirming a fundamental identifiability boundary on 1D disk-integrated HXR light curves.

### 5.3 Full Quantitative 8D Model Discrimination (`model_discrimination_table.csv`)

| Model ($N_{\rm real}=120$, SOC $L=40$) | $K_{1\rm s}$ | $\gamma_K$ | ESS | $\beta_{\rm PSD}$ | $L_V$ | $\mathrm{CV}_{\tilde{\tau}}$ | $\mathrm{CV}_{>1}$ | $M$ | $\mathrm{CV}_A$ | WTD KS $D$ ($p$) | $W_1$ | $\chi^2_{\rm 8D}$ | $\Delta\mathrm{AIC}$ | $R_{\rm CE}$ | $\Delta t_{\rm site}$ (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **OBSERVED (GBM $N=54$; $\mathrm{SNR}\ge 80$)** | **7.35** (7.54) | **0.193** (0.224) | **1.849** (1.831) | **1.35** (2.21) | **0.309** (0.281) | **0.642** (0.544) | **0.920** | **-0.028** | **0.813** (1.14) | **0.000** | **0.000** | **0.00** | — | **$<1$** (Hayes+26) | **6–24** (Li+26) |
| **A1: 3D Inhom-Poisson (Gamma amp, No Turb)** | 11.82 | 0.263 | 1.788 | 2.12 | 0.399 | 0.608 | 0.920 | -0.074 | 0.609 | **0.056** (0.711) | **0.043** | **53.91** | **0.00** | **1.120 (FAIL)** | **None (FAIL)** |
| A2: 3D Inhom-Poisson (Heavy-tail, No Turb) | 14.50 | 0.252 | 1.788 | 2.10 | 0.414 | 0.606 | 0.982 | -0.160 | 0.709 | 0.045 (0.930) | 0.041 | 100.74 | 48.83 | 1.133 (FAIL) | None (FAIL) |
| **B: 3D Lu–Hamilton SOC ($L=40$)** | **3.71** | 0.200 | 1.865 | 2.76 | **0.100** | **0.318** | **0.713** | -0.289 | 1.102 | **0.250** (**0.015**) | **0.249** | 83.73 | 29.82 | 0.353* | None |
| **C1: 1-Sector Coherent Plasmoid** | **20.24** | 0.153 | 1.858 | 2.09 | 0.431 | 0.536 | 0.822 | -0.173 | 0.667 | 0.076 (0.460) | 0.078 | 277.11 | 225.20 | 0.665† | 14.25 |
| **C2: 3D 4-Sec Plasmoid (No Cascade)** | 13.23 | 0.128 | **1.885** | 2.12 | 0.411 | **0.579** | **0.991** | -0.208 | **0.761** | **0.062** (0.589) | **0.049** | 74.74 | 22.83 | **0.838† (PASS)** | **21.65 (PASS)** |
| C3a: 3D 4-Sec Plasmoid + Log-Poisson | 19.87 | 0.155 | 1.863 | 1.99 | 0.447 | 0.658 | 1.039 | -0.161 | 0.726 | 0.058 (0.717) | 0.055 | 258.30 | 208.39 | 0.818† | 20.63 |
| C3b: 3D 6-Sec Plasmoid + Log-Poisson | 16.45 | 0.144 | 1.871 | 2.09 | 0.332 | 0.566 | 1.085 | -0.119 | 0.808 | 0.051 (0.838) | 0.061 | 144.04 | 94.13 | 0.977† | 24.74 |

*Spatial metric definitions:* `†` Model C $R_{\rm CE}$ is evaluated strictly inside the $0.18\times 1.0$ active ribbon area (`area = 0.18`, where uniform random intra-ribbon points give $R_{\rm CE} \approx 1.16$, eliminating ribbon aspect-ratio bias). `*` Model B's $R_{\rm CE} = 0.353$ is a contiguous-footprint proxy ($d_{\rm NN} = 1$ lattice unit divided by $0.5 L / \sqrt{N_{\rm fp}}$).

**Physical Interpretation of Model Discrimination (revised without turbulent-intermittency assumptions):**
1. **Why `Model B` (standalone 3D single-avalanche SOC) and `Model C1` (1-sector coherent plasmoid) fail on objective HXR observables:** Across equilibrated $L \in \{16..48\}$ and $\delta t_{\rm SOC} \in [0.256, 1.024]\text{ s}$, synchronous avalanche diffusion over $O(L^2)$ toppling sites produces light curves that are too smooth ($K_{1\rm s} = 3.63\text{--}4.41$ vs. observed $7.35$), too steep in PSD ($\beta_{\rm PSD} = 2.47\text{--}2.76$), and too regular in burst spacing ($L_V = 0.100\text{--}0.259$, $\mathrm{CV}_{\tilde{\tau}} = 0.318\text{--}0.448$, $\mathrm{CV}_{>1} = 0.713$, rejected by WTD KS $D = 0.250, p = 0.015$ at $L = 40$ and $D = 0.255, p = 0.018$ at $L = 48$). Conversely, single-sector `Model C1` is too spiky and isolated ($K_{1\rm s} = 20.24$, $\chi^2_{\rm 8D} = 277.11$).
2. **Adding a turbulent cascade (`Model C3a/C3b`) is NOT favored by the HXR data:** Without the withdrawn turbulent-intermittency claim, there is no HXR evidence requiring a Politano–Pouquet log-Poisson cascade: `C3a` and `C3b` overshoot $K_{1\rm s}$ ($16.45\text{--}19.87$ vs. $7.35$) and substantially worsen $\chi^2_{\rm 8D}$ ($144.04\text{--}258.30$ vs. $74.74$ for no-cascade `C2` and $53.91$ for no-cascade `A1`).
3. **Palm–Khinchin + pulse-blending degeneracy (`Model A1` vs. `Model C2`):** On disk-integrated HXR timing alone, non-turbulent `Model A1` ($\chi^2_{\rm 8D} = 53.91$, $p_{\rm KS} = 0.711$, aided by an $18\%$ smooth gradual baseline) fits better than zero-baseline non-turbulent 4-sector `Model C2` ($\chi^2_{\rm 8D} = 74.74$, $p_{\rm KS} = 0.589$). Both models match the observed WTD, blending-induced $L_V < 1$, null memory, and exponential excess tail ($\tilde{\tau} \ge 0.40$). Breaking this degeneracy in favor of multi-sector localized bursty/plasmoid reconnection (`Model C2`: $R_{\rm CE}(0.18) = 0.838 < 1$, $\Delta t_{\rm site} = 21.65\text{ s}$) over spatially uniform Poisson patches (`Model A1`: $R_{\rm CE} = 1.120$, no single-site period) relies strictly on separate published EUV/UV spatial clustering (Hayes et al. 2026) and localized $6\text{--}24\text{ s}$ kernel-pulsation (Ting Li et al. 2026) findings, rather than HXR timing alone.

---

## 6. Scope, Limitations, and Weakest Steps

- **Observational Scope & Identifiability Boundary:** Our population analysis ($N = 54$ pure-solar Fermi/GBM + $N_{\rm co} = 24$ in-catalog Solar Orbiter STIX) measures **disk-integrated nonthermal HXR ($27\text{--}102\text{ keV}$ / $24\text{--}85\text{ keV}$) temporal statistics**. As proved in Sections 3.4, 4.2, and 5.2, disk-integrated HXR structure functions ($K$, $\gamma_K$, ESS) cannot separate turbulent cascades from deterministic sharp-rise / multi-pulse profiles, leaving the question of generic coronal turbulence undetermined on HXR light curves alone. Deadtime-saturated extreme X-class peaks (`exp < 0.65 dt` or edge-truncated) are conservatively excluded so Poisson shot-noise deconvolution remains unbiased.
- **Modeling Scope:** Our 3D generative models are mesoscopic reduced models (3D lattice vector-field SOC and 3D multi-sector plasmoid-advection/coalescence with/without log-Poisson cascade), not full 3D resistive/kinetic MHD+particle-acceleration simulations.
- **Weakest Step:** On disk-integrated HXR timing alone, non-turbulent independent Poisson patches (`Model A1`, $\chi^2_{\rm 8D} = 53.91$) outperform zero-baseline multi-sector plasmoid reconnection (`Model C2`, $\chi^2_{\rm 8D} = 74.74$). Resolving the `A1`-vs-`C2` degeneracy relies on separate published EUV/UV spatial clustering and localized $6\text{--}24\text{ s}$ kernel-winking observations rather than simultaneous 3D spatially resolved HXR + EUV imaging of the same 54 flares.

---

## 7. Deliverables and Exact Reproduction Command

All scripts and compact derived tables reside in this submission folder (`flare_hxr_data_analysis.py`, `models_3d_discrimination.py`, `pillar1_obs_results.json`, `pillar2_models_results.json`, `flare_hxr_catalog_stats.csv`, `stix_gbm_crossval.csv`, `model_discrimination_table.csv`, `result.json`, `solution.md`):

**Exact Reproduction Command ($\le 2$ CPU cores; automatically caches public Fermi/GBM and Solar Orbiter STIX FITS files on first run):**
```bash
OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 flare_hxr_data_analysis.py && \
OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 models_3d_discrimination.py
```

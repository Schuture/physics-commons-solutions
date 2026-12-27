# PC-004031: Discrete Physical Classes versus a Continuous Envelope-Stripping Sequence across Stripped-Envelope Supernovae

## 1. Executive Summary and Main Result

We perform a phase-matched, measurement-error-deconvolved, censored statistical and radiative-transfer forward-modeling analysis of stripped-envelope core-collapse supernovae (SESNe: Types IIb, Ib, Ic, and Ic-BL) across six public observational catalogs (Section 2). Rather than a monolithic "all-continuous" or "all-discrete" population, the joint photometric, spectroscopic, hydrodynamical, and $\gamma$-ray-trapping data separate cleanly into **four quantitatively distinct physical regimes** once spectral phase, measurement errors, quantization artifacts, and non-thermal $^{56}\mathrm{Ni}$ excitation are controlled:

1. **Bulk ejecta mass ($M_{\rm ej}$), late-time $\gamma$-ray escape ($t_{\rm esc}$), and $^{56}\mathrm{Ni}$ mass are consistent with a unimodal continuum across IIb, Ib, Ic, and Ic-BL.**
   - Across $N=119$ exact-measured SESNe (Rodríguez, Maoz & Nakar 2023, `J/ApJ/955/71`), $\log_{10} M_{\rm ej}$ is consistent with unimodality across all five tests (Hartigan dip $p=0.900$, Hall–York calibrated critical-bandwidth $p=0.424$, error-deconvolved GMM $K=2$ vs $K=1$ $\mathrm{LRT}=1.07$, bootstrap $p=0.592$, $\Delta\mathrm{BIC}=-13.3$; $K=2$ vs Skew-Normal $\mathrm{LRT}=0.24$, $p=1.000$). Including all $N=176$ events via exact censored likelihood (handling 26 upper and 31 lower velocity/mass limits) confirms unimodality ($\mathrm{LRT}=1.19$, $p=0.841$, $\Delta\mathrm{BIC}=-14.3$), as do independent samples: late-time $\gamma$-ray escape timescale $\log_{10} t_{\rm esc}$ ($N=67$, dip $p=0.944$, $\mathrm{LRT}=2.60$, $p=0.382$, $\Delta\mathrm{BIC}=-10.0$), Barbarino et al. (2021) iPTF SNe Ic ($N=42$, dip $p=0.840$, $\mathrm{LRT}=4.01$, $p=0.234$, $\Delta\mathrm{BIC}=-7.2$), and Taddia et al. (2015) SDSS-II SESNe ($N=16$, $\mathrm{LRT}=2.15$, $p=0.644$).
   - **Resolution of the Arnett vs. Hydrodynamical $M_{\rm ej}$ discrepancy:** While semi-analytic Arnett $M_{\rm ej}$ decreases significantly from IIb to Ic (Taddia et al. 2018: medians $3.85 \to 3.25 \to 1.80\,M_\odot$, Kruskal–Wallis $p=0.0050$; Rodríguez et al. 2023: $3.20 \to 2.30 \to 2.05\,M_\odot$, KW $p=0.0030$), **both** hydrodynamical $M_{\rm ej}$ (Taddia et al. 2018: $2.50, 3.40, 2.50\,M_\odot$, KW $p=0.727$) and model-independent late-time $\gamma$-ray escape $t_{\rm esc}$ (Rodríguez et al. 2023: $110, 116, 116\text{ d}$, KW $p=0.954$) are flat across IIb, Ib, and Ic. We trace this bias directly to systematically stronger outward $^{56}\mathrm{Ni}$ mixing in SNe Ic (Taddia et al. 2018 hydro mixing parameter median $f_{\rm mix}=1.00$ in Ic vs $0.75$ in Ib, Mann–Whitney $p=0.0038$, KW $p=0.0048$), which shortens the bolometric rise time ($t_{L,\rm pk}=19.3 \to 16.0 \to 14.5\text{ d}$, KW $p<10^{-4}$) and biases Arnett $M_{\rm ej} \propto v_{\rm pk} t_{\rm pk}^2$ low in SNe Ic.
   - Although $\log_{10} M_{\rm Ni}$ ($N=191$) rejects single-Gaussian normality ($\mathrm{LRT}=11.44$, $p=0.004$), the fitted two-component mixture has coincident means ($\mu=[-1.12, -1.10]$ dex, $\sigma=[0.36, 0.11]$ dex, zero trough depth, dip $p=0.658$, HY $p=0.767$, $\Delta\mathrm{BIC}=-4.3$) — a **unimodal leptokurtic (heavy-tailed) scale mixture**, not a bimodal population.

2. **Phase-matched photospheric expansion velocity ($v_{\rm Fe\,II\,\lambda5169}$) is continuous across normal SESNe (IIb $\to$ Ib $\to$ Ic) but reveals a phase-emergent, physically distinct kinematic population for SNe Ic-BL.**
   - Combining Liu et al. (2016) and Modjaz et al. (2016) (`J/ApJ/827/90` + `J/ApJ/832/108`, deduplicated) with inverse-variance-weighted phase matching reveals a striking **phase reversal**:
     - At **$t = 0\text{ d}$** ($N=63$): medians rise smoothly across normal types ($\text{IIb}=7850$, $\text{Ib}=9020$, $\text{Ic}=9520\text{ km s}^{-1}$) and jump to $\text{Ic-BL}=18800\text{ km s}^{-1}$ (Ic vs Ic-BL MW $p=4.85\times 10^{-5}$). However, pooled $\log_{10} v_{\rm Fe\,II}(0\text{ d})$ is statistically indistinguishable from a single right-skewed unimodal distribution (error-deconvolved GMM2 vs Skew-Normal $\mathrm{LRT}=-1.63$, $p=1.000$; latent trough depth $7\%$; HY $p=0.181$).
     - At **$t = +10\text{ d}$** ($N=65$) and **$t = +15\text{ d}$** ($N=57$), normal photospheres recede deeply ($\text{IIb}=5818 \to 5315$, $\text{Ib}=6630 \to 6050$, $\text{Ic}=7550 \to 8161\text{ km s}^{-1}$) while Ic-BL ejecta remain fast ($16397 \to 16457\text{ km s}^{-1}$). The pooled distribution **bifurcates decisively**, rejecting both unimodal Gaussian and error-convolved Skew-Normal nulls: at $t=+10\text{ d}$, error-deconvolved modes lie at $6853$ and $18310\text{ km s}^{-1}$ ($w=[0.75, 0.25]$, Ashman's $D=4.74$, latent trough depth $80\%$, $\mathrm{LRT}_{2\text{v}1}=30.16$, $p=0.0002$ at $B=5000$, $\Delta\mathrm{BIC}=+17.6$; GMM2 vs Skew-Normal $\mathrm{LRT}=13.25$, $p=0.010$; HY $p=0.058$). At $t=+15\text{ d}$, modes lie at $6486$ and $18298\text{ km s}^{-1}$ ($D=4.69$, trough depth $77\%$, $\mathrm{LRT}_{2\text{v}1}=19.73$, $p=0.0015$, $\Delta\mathrm{BIC}=+7.6$; GMM2 vs Skew-Normal $\mathrm{LRT}=8.65$, $p=0.030$).
     - Excluding Ic-BL (and noting the single peculiar high-velocity narrow-lined Ic `PTF12gzk` at $18000\text{ km s}^{-1}$), normal SESNe (IIb+Ib+Ic) are consistent with unimodality at $t=0\text{ d}$ ($\mathrm{LRT}_{2\text{v}1}=5.10$, $p=0.198$, $\Delta\mathrm{BIC}=-6.2$) and $t=+10\text{ d}$ ($\mathrm{LRT}_{2\text{v}1}=3.57$, $p=0.316$, $\Delta\mathrm{BIC}=-7.9$; GP interpolation gives GMM2 vs Skew-Normal $\mathrm{LRT}=1.19\text{--}1.67$). At $t=+15\text{ d}$, $\Delta\mathrm{BIC}=-3.8$ and dip/HY/LRT$_{2\text{v}1}$ ($p=0.260/0.262/0.071$) still favor unimodality despite a mild IIb/Ib–Ic velocity gradient.
   - **Quantization artifact audit:** In Rodríguez et al. (2023), $71.4\%$ of exact $v_{\rm pk}$ entries are rounded to multiples of $1000\text{ km s}^{-1}$. Applying Hartigan's dip test naively to normal SESNe yields a spurious $p=0.0007$ that disappears completely upon $\pm 500\text{ km s}^{-1}$ de-jittering (median $p=0.906$, IQR $[0.78, 0.96]$). Similarly, the discrete 7-mass hydro grid of Taddia et al. (2018) triggers a spurious dip $p=0.002$ despite unimodal HY $p=0.400$ and $\Delta\mathrm{BIC}=-2.1$.

3. **The Type IIb $\leftrightarrow$ Ib hydrogen boundary is consistent with a continuous unimodal $M_{\rm H}$ sequence masked near maximum light by an additive $\sim 19\text{--}26\text{ Å}$ floor (Si II $\lambda6355$ / weak-line blending).**
   - At $t=0\text{ d}$ ($N=29$ in Liu et al. 2016), $\log_{10}(\mathrm{pEW}_{\rm H\alpha})$ appears formally bimodal (dip $p=0.0265$, HY $p=0.004$; medians $\text{IIb}=137.0\text{ Å}$ vs $\text{Ib}=29.5\text{ Å}$, MW $p=5.7\times 10^{-6}$), while by $t=+10\text{ d}$ ($N=29$) the distribution merges smoothly across the boundary (SN 2008ax drops to $44.7\text{ Å}$ below Type Ib SN 1999ex at $48.0\text{ Å}$; $\log_{10}$ dip $p=0.868$, HY $p=0.137$).
   - Crucially, the apparent H$\alpha$ velocity in SNe Ib at $t=0\text{ d}$ ($16788\text{ km s}^{-1}$) exceeds IIb ($13025\text{ km s}^{-1}$) and sits right at the $\Delta v = (6562.8-6355.0)/6562.8 \cdot c = 9492\text{ km s}^{-1}$ offset of Si II $\lambda6355$ at $v_{\rm ph}\approx 7300\text{ km s}^{-1}$ (consistent with mixed Si II + trace high-velocity H$\alpha$ discussed by Holmbo et al. 2023, Dong et al. 2024, and Xiang et al. 2026).
   - Forward-modeling a **single unimodal log-normal $M_{\rm H}$ distribution** through a saturated Sobolev curve of growth atop an additive Gaussian floor, $W_{\rm obs} = W_{\rm floor} + W_{\rm H\alpha,sat}(1 - e^{-\tau}) + \epsilon$ (5 free parameters), **outperforms an unconstrained 5-parameter error-deconvolved 2-component GMM at every tested epoch**: $2\Delta\ln\mathcal{L}(\text{GMM2}-\text{Cont+floor}) = -1.10$ at $t=0\text{ d}$ (recovering $W_{\rm floor}=25.5\pm 1.0\text{ Å}$, $\sigma_{\log M_{\rm H}}=1.50\text{ dex}$), $-3.97$ at $t=+10\text{ d}$ ($W_{\rm floor}=19.1\pm 5.2\text{ Å}$, $\sigma=1.22\text{ dex}$), and $-4.66$ at $t=+15\text{ d}$ ($W_{\rm floor}=19.6\pm 6.1\text{ Å}$, $\sigma=1.43\text{ dex}$). Thus no discrete break in $M_{\rm H}$ is required between IIb and Ib.

4. **At the Type Ib $\leftrightarrow$ Ic helium boundary, weak-$^{56}\mathrm{Ni}$-mixing "hidden helium" is strongly disfavored by bias-free outer-ejecta $\gamma$-heating indicators, and the empty optical He I $\lambda5876$ desert ($[15, 40.5\text{--}52.2]\text{ Å}$) disfavors a physically bounded ($\sigma_{\log M_{\rm He}} \le 1.0\text{--}1.5\text{ dex}$) unimodal Sobolev continuum unless super-linear radiative-transfer suppression or $\gtrsim 8\text{--}12\%$ omitted transitional `Ib/c` events exist.**
   - **Bias-free test of weak-$^{56}\mathrm{Ni}$-mixing "hidden helium":** To avoid double-counting the Arnett rise-time $f_{\rm mix}$ bias identified in Finding 1 (where stronger $f_{\rm mix}$ artificially depresses Arnett $M_{\rm ej}$ in SNe Ic), we evaluate outer-ejecta non-thermal $\gamma$-ray heating using **Arnett-free** observables:
     1. *Paired hydrodynamical check within Taddia et al. (2018)* ($N_{\rm Ib}=9, N_{\rm Ic}=10$): $M_{\rm Ni,hydro}/M_{\rm ej,hydro}$ is slightly higher in Ic than Ib (medians $0.0475$ vs $0.0412$, ratio **$1.15\times$**, 95% CI $[0.68, 3.65]$, MW $p=0.253$), and the paired outer-ejecta heating proxy $(M_{\rm Ni,hydro}/M_{\rm ej,hydro}) f_{\rm mix}$ is **$1.50\times$ higher in Ic** ($0.0475$ vs $0.0317$, 95% CI $[0.73, 5.40]$, MW $p=0.066$).
     2. *Unbiased tail-calibrated $M_{\rm Ni}$ (Rodríguez et al. 2023) $\times$ $f_{\rm mix}$ (Taddia et al. 2018):* Across $N_{\rm Ib}=50, N_{\rm Ic}=70$ SNe with flat late-time $\gamma$-ray trapping ($t_{\rm esc}$ median $116$ vs $116\text{ d}$, ratio $1.00\times$, KW $p=0.954$), tail-calibrated $M_{\rm Ni}$ is **$1.43\times$ higher in Ic** ($0.1024$ vs $0.0715\,M_\odot$, 95% CI $[1.10, 1.87]$, MW $p=0.0013$). Combined with Taddia et al.'s **$1.33\times$ higher $f_{\rm mix}$** ($1.00$ vs $0.75$, 95% CI $[1.15, 1.60]$, MW $p=0.0038$), the bias-free population outer-ejecta specific heating ratio is **$1.91\times$ higher in SNe Ic (95% CI $[1.39, 2.58]$)**.
     Moreover, within cross-matched IIb+Ib events, $\mathrm{pEW}_{\rm He\,I\,\lambda5876}(0\text{ d})$ trends positively with $f_{\rm mix}$ ($N=8$, $\rho=+0.651$, $p=0.081$) and $M_{\rm Ni}/M_{\rm ej}$ ($N=13$ Ib, $\rho=+0.467$, $p=0.108$). Weak $^{56}\mathrm{Ni}$ mixing is therefore strongly disfavored as the cause of optical He absence in typical SNe Ic; SNe Ic genuinely carry less outer He than SNe Ib (consistent with Lu et al. 2026 measuring $0.018\text{--}0.020\,M_\odot$ of He above $9164\text{ km s}^{-1}$ in SN 2014L and Shahbandeh et al. 2022 reporting an NIR He I $\lambda2.058\,\mu\mathrm{m}$ dichotomy).
   - **Censored multiplicative-scatter Sobolev curve-of-growth test (aligned $h_w=7.0\text{ d}$ phase matching for both Ib and Ic):** In Liu et al. (2016), detected SNe Ib have $\mathrm{pEW}_{\rm He\,I\,\lambda5876} \ge 52.2\text{ Å}$ (median $72.5\text{ Å}$, $N_{\rm Ib}=16$) at $t=0\text{ d}$ and $\ge 40.5\text{ Å}$ (median $85.6\text{ Å}$, $N_{\rm Ib}=21$) at $t=+10\text{ d}$, leaving **zero objects** in $[15, 52.2]\text{ Å}$ ($t=0\text{ d}$) and $[15, 40.5]\text{ Å}$ ($t=+10\text{ d}$) while $N_{\rm Ic}=14$ ($t=0\text{ d}$) and $13$ ($t=+10\text{ d}$) phase-matched SNe Ic sit left-censored below $W_{\lim}=15\text{ Å}$. Comparing a unimodal log-normal $\log_{10} M_{\rm He}$ passed through $W(u) = W_{\rm sat}(1 - e^{-10^{\gamma u}})$ against the exact normalized left-censored bimodal alternative yields:
     - For standard Sobolev $\gamma=1.0$ and physically bounded $\sigma_{\log M_{\rm He}} \le 1.0\text{ dex}$ (already spanning 4 decades at $\pm 2\sigma$): $E[\text{desert}]=8.62$ at $t=0\text{ d}$ (analytic $P_0=3.9\times 10^{-5}$, parametric bootstrap $B=300$: $\mathrm{LRT}_{\rm bim}=16.81$ vs null median $-3.89$, $q_{95}=+0.58$, $p_{\rm boot}=0.0033$, $\Delta\mathrm{BIC}=+13.4$) and $E[\text{desert}]=6.40$ at $t=+10\text{ d}$ ($P_0=8.3\times 10^{-4}$, $\mathrm{LRT}_{\rm bim}=14.38$ vs null $q_{95}=+1.34$, $p_{\rm boot}=0.0033$, $\Delta\mathrm{BIC}=+10.9$). Using the unbiased Ic/(Ib+Ic) $=58.3\%$ ratio from Rodríguez et al. (2023) strengthens this to $\mathrm{LRT}_{\rm bim}=21.16$ ($t=0\text{ d}$) and $23.91$ ($t=+10\text{ d}$).
     - **Degeneracy frontier & adversarial selection-bias test:** Because Liu et al. (2016) selected events with "secure" literature IDs, we explicitly map the parameter combinations required for a unimodal $M_{\rm He}$ continuum to survive: (i) an ultra-wide latent distribution combined with super-linear curve-of-growth steepness ($\sigma_{\log M_{\rm He}} \ge 2.5\text{ dex}$ with $\gamma \ge 2.0$ at $t=0\text{ d}$, or $\sigma \ge 1.5\text{ dex}$ with $\gamma \ge 2.0$ at $t=+10\text{ d}$), **or** (ii) $N_{\rm trans} \ge 4$ ($11.8\%$ of Ib+Ic at $t=0\text{ d}$) to $N_{\rm trans} \ge 3$ ($8.1\%$ at $t=+10\text{ d}$) omitted transitional `Ib/c` events uniformly populating the $[15, 45]\text{ Å}$ desert — exceeding or sitting at the upper edge of the empirical $\sim 5\text{--}7\%$ ambiguous `Ib/c` fraction in complete spectroscopic samples (e.g., $5/68 = 7.4\%$ in Fang et al. 2022, several due solely to low S/N). Meanwhile, within He-detected SNe (IIb+Ib), $\mathrm{pEW}_{\rm He\,I\,\lambda5876}$ is unimodal at all epochs (dip $p=0.764\text{--}0.876$, $\Delta\mathrm{BIC}=-4.4$ to $-7.8$), and $\mathrm{pEW}_{\rm O\,I\,\lambda7774}(0\text{ d})$ increases smoothly from Ib ($39.5\text{ Å}$) to Ic ($69.2\text{ Å}$, MW $p=0.020$) without clear bimodality.

---

## 2. Public Datasets and Provenance

All data files are stored locally in `submission/PC-004031/data/` and extracted directly from public VizieR CfA catalogs and published HTML tables (every cited paper opened and inspected directly):

| Dataset | Source | Sample Size | Key Audited Quantities |
| :--- | :--- | :--- | :--- |
| `rodriguez2023_snsamp.csv` | Rodríguez, Maoz & Nakar (2023, ApJ 955, 71; `2209.05552`; VizieR `J/ApJ/955/71/snsamp`) | 191 SESNe (45 IIb, 50 Ib, 70 Ic, 26 Ic-BL) | Homogeneous $t_{L,\rm pk}$, $M_{\rm Ni}$, $\Delta m_{15,\rm bol}$ ($N=191$); $t_{\rm esc}$ ($N=67$); exact $v_{\rm pk}, M_{\rm ej}, E_K$ ($N=119$) + 26 `<` & 31 `>` censored limits ($N=176$ total) |
| `liu2016_table3.csv`, `table4.csv`, `sne.csv` | Liu et al. (2016, ApJ 827, 90; `1510.08049`; VizieR `J/ApJ/827/90`) | 52 SESNe (14 IIb, 21 Ib, 17 Ic); 584 vel / 555 pEW rows | Phase-resolved $v$ & $\mathrm{pEW}$ with $1\sigma$ errors for H$\alpha$, He I $\lambda5876,6678,7065$, Fe II $\lambda5169$, O I $\lambda7774$ |
| `modjaz2016_table3.csv`, `sne.csv` | Modjaz et al. (2016, ApJ 832, 108; `1509.07124`; VizieR `J/ApJ/832/108`) | 40 SESNe (17 Ic, 23 Ic-BL); 390 spectra | Phase-resolved Fe II $\lambda5169$ blueshift velocities with asymmetric errors (`vabs`, `E_vabs`, `e_vabs`) |
| `taddia2018_table8.csv` | Taddia et al. (2018, A&A 609, A136; `1707.07614`, Table 8) | 33 CSP-I SESNe (10 IIb, 10 Ib, 11 Ic, 2 Ic-BL) | Paired Arnett and hydrodynamical $M_{\rm ej}, E_K, M_{\rm Ni}$ plus explicit hydrodynamical $^{56}\mathrm{Ni}$ mixing fraction (`Ni56_mix`) |
| `barbarino2021_t56.csv` | Barbarino et al. (2021, A&A 651, A81; `2010.08392`, Tables 5–6) | 42 iPTF SNe Ic | Peak Fe II $\lambda5169$ velocity and Arnett $M_{\rm ej}, E_K, M_{\rm Ni}$ with uncertainties |
| `taddia2015_table6.csv` | Taddia et al. (2015, A&A 574, A60; `1408.4084`; VizieR `J/A+A/574/A60`) | 16–21 SDSS-II SESNe | Independent survey cross-check of $M_{\rm ej}, E_K, M_{\rm Ni}$ |

**Deduplication for combined Fe II $\lambda5169$ kinematics:** Liu et al. (2016) and Modjaz et al. (2016) share 17 SNe Ic. We take IIb and Ib from Liu et al. (2016), Ic and Ic-BL from Modjaz et al. (2016), and retain any non-overlapping Ic from Liu et al. (2016), collapsing duplicate-phase spectra per SN via inverse-variance weighting.

---

## 3. Methodology

### 3.1 Phase Matching
To control for rapid photospheric recession and line-strength evolution, we evaluate each SN at fiducial rest-frame epochs $t_0 \in \{0, +10, +15\}\text{ d}$ relative to $V$-band maximum using three estimators (compared directly in our convergence table):
1. **Bracketed linear interpolation (baseline):** If observations bracket $t_0$ within $\Delta t \le \max(12, 1.7\,h_w)\text{ d}$, interpolate linearly with exact error propagation $\sigma(t_0) = \sqrt{(1-f)^2 \sigma_0^2 + f^2 \sigma_1^2}$; otherwise take the nearest spectrum within $|t - t_0| \le h_w$ (baseline $h_w = 7\text{ d}$). Identical phase-matching criteria ($h_w=7\text{ d}$, bracketed $\le 12\text{ d}$) are applied to both Ib and Ic samples in Section D.
2. **Strict nearest-epoch window:** Accept only if $\min_i |t_i - t_0| \le h_w$ ($h_w \in \{3, 5, 7, 10\}\text{ d}$).
3. **1D Gaussian Process (GP) interpolation:** RBF kernel ($\ell = 14\text{ d}$) conditioned on each SN's multi-epoch curve with heteroscedastic measurement noise.

### 3.2 Error-Deconvolved, Censored, and Non-Parametric Multimodality Tests
Testing only $K=1$ vs $K=2$ Gaussian mixtures conflates skewness or heavy tails with true multimodality, while Hartigan's dip test is both sensitive to rounding ties and underpowered for unequal-weight mixtures. We therefore apply a **five-part diagnostic suite** to every observable:
1. **Hartigan's Dip Test** (`diptest`, exact $p_{\rm dip}$) plus explicit quantization/de-jitter audits where rounding occurs.
2. **Silverman (1981) and Hall & York (2001) calibrated critical-bandwidth test:** Find the minimal Gaussian KDE bandwidth $h_1$ yielding a unimodal density (computed via exact linear-binned FFT KDE, Silverman 1982), and bootstrap $B=2000$ rescaled null samples testing $n_{\rm modes}(x^*, \lambda_{\rm HY} h_1) > 1$ with $\lambda_{\rm HY}=1.13$ for calibrated $\alpha=0.05$ size.
3. **1D Extreme Deconvolution (heteroscedastic measurement-error-convolved GMM, Bovy, Hogg & Roweis 2011):**
   $$x_i \sim \sum_{j=1}^K w_j\,\mathcal{N}\!\left(\mu_j,\,v_j + e_i^2\right), \quad K \in \{1, 2, 3\},$$
   solved via exact EM updates (enforcing $v_j \ge 0.01\,\mathrm{Var}(x)$ to prevent singular spikes). We evaluate $\mathrm{LRT}_{2\text{v}1} = 2(\ell_2 - \ell_1)$, $\Delta\mathrm{BIC}_{2\text{v}1} = \mathrm{LRT}_{2\text{v}1} - 3\ln N$, Ashman's $D = \sqrt{2}|\mu_2-\mu_1|/\sqrt{v_1+v_2}$, and parametric bootstrap $p_{\rm LRT}$ ($B=2000$, convergence checked to $B=5000$).
4. **Error-convolved Skew-Normal vs GMM2 LRT & exact latent mode count:** Using Azzalini's exact convolution closure ($Y \sim \mathrm{SN}(\xi,\omega,\alpha),\,\epsilon_i \sim \mathcal{N}(0,e_i^2) \implies Y+\epsilon_i \sim \mathrm{SN}(\xi, \omega_i, \alpha_i)$ with $\omega_i=\sqrt{\omega^2+e_i^2}$, $\delta_i = \delta\,\omega/\omega_i$), we compute $\mathrm{LRT}_{\text{G2vSN}} = 2(\ell_{\rm GMM2} - \ell_{\rm SN})$ with parametric bootstrap under the fitted Skew-Normal null ($B_{\rm SN}=300$), **and** directly count strict local maxima and trough depth $d = 1 - f_{\rm trough}/\min(f_{\rm peak,1}, f_{\rm peak,2})$ of the deconvolved latent density $\sum_{j=1}^2 w_j \mathcal{N}(\mu_j, v_j)$.
5. **Censored Error-Deconvolved Likelihood:** For Rodríguez et al. (2023) ($N=176$ with 26 `<` upper and 31 `>` lower limits), exact detections enter via $\phi((y_i-\mu)/\sqrt{\sigma^2+e_i^2})$, upper limits via $\Phi((y_i-\mu)/\sqrt{\sigma^2+e_i^2})$, and lower limits via $1-\Phi((y_i-\mu)/\sqrt{\sigma^2+e_i^2})$, with parametric bootstrap preserving censoring structure.

### 3.3 Radiative-Transfer Forward Models for Spectroscopic Boundaries
- **IIb $\leftrightarrow$ Ib (H$\alpha$ + additive blending floor):** Under a unimodal continuous latent envelope mass $u = \log_{10}(M_{\rm H}/M_{\rm H,0}) \sim \mathcal{N}(\mu_u, \sigma_u^2)$, Sobolev optical depth scales as $\tau \propto 10^u$, yielding a saturated P-Cygni absorption component atop an additive Si II $\lambda6355$ / weak-line floor:
  $$W_{\rm true}(u) = W_{\rm floor} + W_{\rm H\alpha,sat}\left(1 - e^{-10^u}\right), \qquad W_{\rm obs,i} \mid u \sim \mathcal{N}\!\left(W_{\rm true}(u),\, \sigma_{\rm floor}^2 + [0.15(W_{\rm true}-W_{\rm floor})]^2 + e_i^2\right).$$
  The marginal log-likelihood integrates over $u$ by numerical quadrature ($N_{\rm grid}=600$) and has **5 free parameters** $(\mu_u, \sigma_u, W_{\rm floor}, \sigma_{\rm floor}, W_{\rm H\alpha,sat})$ — identical in complexity to a 5-parameter 2-component error-deconvolved GMM.
- **Ib $\leftrightarrow$ Ic (He I $\lambda5876$ censored Sobolev curve of growth):** Under a unimodal continuous latent helium mass $u = \log_{10}(M_{\rm He}/M_{\rm He,0}) \sim \mathcal{N}(\mu_u, \sigma_u^2)$ with $\sigma_u \le \sigma_{\rm cap}$,
  $$W_{\rm true}(u) = W_{\rm sat}\left(1 - e^{-10^{\gamma u}}\right), \qquad \sigma_{\rm tot,i}(u) = \sqrt{(f_{\rm rel} W_{\rm true}(u))^2 + e_i^2}.$$
  Here intrinsic scatter is **multiplicative** ($f_{\rm rel} W_{\rm true}$), ensuring a truly He-free ejecta ($W_{\rm true}=0$) has only measurement noise $e_i$ rather than unphysical additive fluctuations. Detected SNe Ib contribute exact marginalized densities while $N_{\rm Ic}$ phase-matched SNe Ic contribute the left-censored probability $P(W_{\rm obs} < W_{\lim})$. The bimodal alternative maximizes the **exact normalized left-censored 2-component likelihood** over $(f_{\rm Ic}, \mu_{\rm Ib}, \sigma_{\rm Ib})$:
  $$\ell_{\rm bim}(f_{\rm Ic}, \mu_{\rm Ib}, \sigma_{\rm Ib}) = n_{\rm Ic} \ln\!\left[f_{\rm Ic} + (1 - f_{\rm Ic})\,\Phi\!\left(\frac{W_{\lim} - \mu_{\rm Ib}}{\sqrt{\sigma_{\rm Ib}^2 + \tilde{e}^2}}\right)\right] + n_{\rm det}\ln(1 - f_{\rm Ic}) + \sum_{i=1}^{n_{\rm det}} \ln \mathcal{N}\!\left(W_i \,\Big|\, \mu_{\rm Ib},\, \sigma_{\rm Ib}^2 + e_i^2\right),$$
  which integrates to $1$ over $(-\infty, +\infty)$ identically. We scan $\gamma \in \{1.0, 1.5, 2.0\}$, $\sigma_{\rm cap} \in \{0.6, 0.8, 1.0, 1.5, 2.5\}\text{ dex}$, $W_{\lim} \in \{5, 10, 15, 20\}\text{ Å}$, inject $N_{\rm trans} \in \{0,1,2,3,4,6\}$ hypothetical omitted transitional `Ib/c` objects uniformly across $[W_{\lim}+2, \min(W_{\rm Ib})-2]\text{ Å}$, and calibrate $\mathrm{LRT}_{\rm bim} = 2(\ell_{\rm bim} - \ell_{\rm cont})$ by $B=300$ parametric bootstrap realizations under the fitted unimodal Sobolev null.

---

## 4. Quantitative Results

### 4.1 Bulk Ejecta Mass, $\gamma$-Ray Escape, and $^{56}\mathrm{Ni}$ Mixing (Section A)

| Sample & Observable | $N$ | Dip $p$ | HY $p$ | $\mathrm{LRT}_{2\text{v}1}$ ($p_{\rm boot}$) | $\Delta\mathrm{BIC}_{2\text{v}1}$ | $\mathrm{LRT}_{\text{G2vSN}}$ ($p$) | Latent Bimodal? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Rodríguez+23 exact $\log_{10} M_{\rm ej}$ (All) | 119 | 0.900 | 0.424 | 1.07 (0.592) | $-13.3$ | $+0.24$ (1.00) | No ($d=0.00$) |
| Rodríguez+23 exact $\log_{10} M_{\rm ej}$ (Normal) | 100 | 0.790 | 0.482 | 1.14 (0.599) | $-12.7$ | — | No |
| Rodríguez+23 **censored** $\log_{10} M_{\rm ej}$ (All) | 176 | — | — | 1.19 (0.841) | $-14.3$ | — | Unimodal |
| Rodríguez+23 **censored** $\log_{10} M_{\rm ej}$ (Normal) | 153 | — | — | 1.14 (0.851) | $-14.0$ | — | Unimodal |
| Rodríguez+23 $\log_{10} t_{\rm esc}$ (All, $\gamma$-ray) | 67 | 0.944 | 0.566 | 2.60 (0.382) | $-10.0$ | $+2.27$ (0.28) | No (unimodal) |
| Rodríguez+23 $\log_{10} t_{\rm esc}$ (Normal) | 58 | 0.848 | 0.490 | 2.69 (0.392) | $-9.5$ | — | Unimodal |
| Rodríguez+23 $\log_{10} M_{\rm Ni}$ (All) | 191 | 0.658 | 0.767 | 11.44 (0.004) | $-4.3$ | $+9.32$ (0.007) | **No** ($\mu=-1.12,-1.10$; scale-mix) |
| Rodríguez+23 $\log_{10} t_{L,\rm pk}$ (All) | 191 | 0.977 | 0.160 | 6.94 (0.044) | $-8.8$ | $+4.12$ (0.063) | **No** ($d=0.00$) |
| Rodríguez+23 exact $\log_{10} E_K$ (All) | 119 | 0.949 | 0.680 | 7.51 (0.036) | $-6.8$ | $+3.58$ (0.106) | Weak high-$E_K$ Ic-BL wing |
| Rodríguez+23 **censored** $\log_{10} v_{\rm pk}$ (All) | 176 | — | — | **13.12 (0.010)** | $-2.4$ | — | Ic-BL high-$v$ wing |
| Rodríguez+23 **censored** $\log_{10} v_{\rm pk}$ (Normal) | 153 | — | — | 4.74 (0.264) | $-10.3$ | — | Unimodal |
| Barbarino+21 iPTF Ic $\log_{10} M_{\rm ej}$ | 42 | 0.840 | 0.178 | 4.01 (0.234) | $-7.2$ | — | Unimodal |
| Taddia+18 CSP-I Hydro $\log_{10} M_{\rm ej}$ | 31 | 0.002* | 0.400 | 8.20 (0.093) | $-2.1$ | $+8.12$ (0.040)* | *Discrete 7-mass hydro grid |
| Taddia+15 SDSS-II $\log_{10} M_{\rm ej}$ | 16 | 0.460 | 0.169 | 2.15 (0.644) | $-6.2$ | — | Unimodal |

**Subtype trends & $^{56}\mathrm{Ni}$-mixing bias (Section A):**

| Observable (Catalog) | IIb Median ($N$) | Ib Median ($N$) | Ic Median ($N$) | KW $p$ | MW $p$ (IIb–Ib) | MW $p$ (Ib–Ic) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Arnett $M_{\rm ej}$ [$M_\odot$] (Taddia+18) | 3.85 (10) | 3.25 (10) | 1.80 (11) | **0.0050** | 0.545 | **0.0220** |
| Hydro $M_{\rm ej}$ [$M_\odot$] (Taddia+18) | 2.50 (10) | 3.40 (9) | 2.50 (10) | **0.7268** | 0.444 | 0.5883 |
| $^{56}\mathrm{Ni}$ mixing $f_{\rm mix}$ (Taddia+18) | 0.835 (10) | 0.750 (10) | **1.000** (10) | **0.0048** | 0.305 | **0.0038** |
| Paired $(M_{\rm Ni}/M_{\rm ej})_{\rm hydro} \cdot f_{\rm mix}$ (Taddia+18) | — | 0.0317 (9) | **0.0475** (10) | — | — | 0.0662 |
| Arnett-like $M_{\rm ej}$ [$M_\odot$] (Rodríguez+23) | 3.20 (29) | 2.30 (29) | 2.05 (42) | **0.0030** | 0.0112 | 0.6065 |
| Late-time $t_{\rm esc}$ [d] (Rodríguez+23) | 110.0 (19) | 116.0 (17) | 116.0 (22) | **0.9544** | 0.975 | 0.8650 |
| Rise time $t_{L,\rm pk}$ [d] (Rodríguez+23) | 19.3 (45) | 16.0 (50) | 14.5 (70) | **$<10^{-4}$** | $<10^{-4}$ | 0.0415 |
| Tail-calibrated $M_{\rm Ni}$ [$M_\odot$] (Rodríguez+23) | 0.065 (45) | 0.072 (50) | **0.102** (70) | **0.0004** | 0.647 | **0.0013** |
| $\tau_\gamma \propto M_{\rm ej}/v_{\rm pk}^2$ proxy (Rodríguez+23) | 1.67 (29) | 0.944 (29) | 0.737 (42) | **0.0001** | 0.0017 | 0.1015 |

Bootstrap (5000 draws) bias-free Ic/Ib ratios: paired Taddia+18 hydro $(M_{\rm Ni,hydro}/M_{\rm ej,hydro}) f_{\rm mix}$ ratio **$1.50\times$** (95% CI $[0.73, 5.40]$; paired $M_{\rm Ni,hydro}/M_{\rm ej,hydro}$ ratio $1.15\times$, 95% CI $[0.68, 3.65]$); Rodríguez+23 tail-calibrated $M_{\rm Ni}$ ratio **$1.43\times$** (95% CI $[1.10, 1.87]$) $\times$ Taddia+18 $f_{\rm mix}$ ratio **$1.33\times$** (95% CI $[1.15, 1.60]$) $=$ **$1.91\times$** (95% CI $[1.39, 2.58]$), with flat late-time $t_{\rm esc}$ ratio $1.00\times$.

### 4.2 Phase-Matched Fe II $\lambda5169$ Kinematics & Multivariate Joint Space (Sections B & E)

| Epoch & Sample | $N$ | Medians IIb / Ib / Ic / Ic-BL [$\text{km s}^{-1}$] | Dip $p$ | HY $p$ | $\mathrm{LRT}_{2\text{v}1}$ ($p_{\rm boot}$) | $\Delta\mathrm{BIC}_{2\text{v}1}$ | $\mathrm{LRT}_{\text{G2vSN}}$ ($p$) | $D$ (trough) | Deconv. Modes [$\text{km s}^{-1}$] ($w$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $t=0\text{ d}$ ALL | 63 | 7850 / 9020 / 9520 / 18800 | 0.904 | 0.181 | 17.67 (0.0010) | $+5.2$ | **$-1.63$ (1.00)** | 2.12 (0.07) | 8656, 15642 (0.56, 0.44) |
| $t=0\text{ d}$ Normal(-12gzk) | 43 | 7850 / 9020 / 9520 / — | 0.605 | 0.189 | 5.10 (0.198) | $-6.2$ | $+1.57$ (1.00) | 2.43 (0.53) | Unimodal |
| **$t=+10\text{ d}$ ALL** | 65 | 5818 / 6630 / 7550 / 16397 | 0.905 | 0.058 | **30.16 (0.0005)** | **$+17.6$** | **$+13.25$ (0.010)** | **4.74 (0.80)** | **6853, 18310 (0.75, 0.25)** |
| $t=+10\text{ d}$ Normal(-12gzk) | 46 | 5818 / 6630 / 7550 / — | 0.819 | 0.064 | 3.57 (0.316) | $-7.9$ | $+3.56$ (0.226) | 3.25 (0.79) | Unimodal |
| **$t=+15\text{ d}$ ALL** | 57 | 5315 / 6050 / 8161 / 16457 | 0.543 | 0.121 | **19.73 (0.0015)** | **$+7.6$** | **$+8.65$ (0.030)** | **4.69 (0.77)** | **6486, 18298 (0.80, 0.20)** |
| $t=+15\text{ d}$ Normal(-12gzk) | 42 | 5315 / 6050 / 8161 / — | 0.260 | 0.262 | 7.42 (0.071) | $-3.8$ | $+7.42$ (0.040) | 3.80 (0.89) | Mild IIb/Ib–Ic gradient; BIC favors $K=1$ |

In the **multivariate joint space** of Rodríguez et al. (2023) ($N=119$ exact):
- 2D $(\log_{10} M_{\rm ej}, \log_{10} v_{\rm pk})$: ALL SESNe shows significant $K=2$ structure ($\mathrm{LRT}_{2\text{v}1}=16.74$, $p=0.022$, driven by Ic-BL) that disappears completely in Normal SESNe ($\mathrm{LRT}_{2\text{v}1}=8.63$, $p=0.229$, $\Delta\mathrm{BIC}=-19.0$).
- 3D $(\log_{10} M_{\rm ej}, \log_{10} v_{\rm pk}, \log_{10} M_{\rm Ni})$: ALL gives $\mathrm{LRT}_{2\text{v}1}=20.72$ ($p=0.087$, $\Delta\mathrm{BIC}=-27.1$); Normal gives $\mathrm{LRT}_{2\text{v}1}=7.58$ ($p=0.766$, $\Delta\mathrm{BIC}=-38.5$). No $K=3$ subdivision among IIb, Ib, and Ic is favored in bulk explosion space ($\Delta\mathrm{BIC}_{3\text{v}2} = -7.8$ to $-23.9$).

### 4.3 IIb $\leftrightarrow$ Ib H$\alpha$ + Si II $\lambda6355$ Floor Forward Model (Section C)

| Epoch | $N$ (IIb/Ib) | Median $\mathrm{pEW}_{\rm H\alpha}$ [Å] | Median $v_{6200}$ [$\text{km s}^{-1}$] | $\log_{10}$ Dip $p$ / HY $p$ | $\ln\mathcal{L}$ (GMM1 / Cont+Floor / GMM2) | $2\Delta\ln\mathcal{L}$ (GMM2 $-$ Cont+Floor) | Fitted $W_{\rm floor}$ [Å] & $\sigma_u$ [dex] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $t=0\text{ d}$ | 29 (13/16) | 137.0 vs 29.5 | 13025 vs 16788 | **0.0265 / 0.004** | $-158.06$ / **$-143.94$** / $-144.49$ | **$-1.10$** | $25.5 \pm 1.0$, $\sigma_u=1.50$ |
| $t=+10\text{ d}$ | 29 (12/17) | 104.5 vs 25.0 | 12307 vs 13698 | 0.8678 / 0.137 | $-158.11$ / **$-141.91$** / $-143.89$ | **$-3.97$** | $19.1 \pm 5.2$, $\sigma_u=1.22$ |
| $t=+15\text{ d}$ | 27 (13/14) | 107.5 vs 23.4 | 11963 vs 12773 | 0.3028 / 0.195 | $-148.09$ / **$-133.55$** / $-135.88$ | **$-4.66$** | $19.6 \pm 6.1$, $\sigma_u=1.43$ |

At all three phases, the continuous unimodal $M_{\rm H}$ + additive floor model achieves a higher likelihood than a 2-component error-deconvolved GMM of equal parameter count (5 parameters). Cross-matched with Rodríguez et al. (2023) ($N=23$), $\mathrm{pEW}_{\rm H\alpha}(0\text{ d})$ correlates with Arnett $M_{\rm ej}$ ($\rho=+0.478$, $p=0.021$) and $t_{L,\rm pk}$ ($\rho=+0.436$, $p=0.038$).

### 4.4 Ib $\leftrightarrow$ Ic He I $\lambda5876$ Censored Sobolev Curve-of-Growth & Adversarial Tests (Section D)

Using aligned $h_w=7.0\text{ d}$ phase matching for both Ib and Ic and the exact normalized left-censored bimodal alternative:

| Epoch ($N_{\rm Ib}, N_{\rm Ic}$) | $\sigma_{\rm cap}$ [dex] | $\gamma$ | $E[\text{desert}]$ | Analytic $P_0$ | $\mathrm{LRT}_{\rm bim}$ | Boot $p_{\rm LRT}$ ($B=300$, null med / $q_{95}$) | $\Delta\mathrm{BIC}_{\rm cons}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $t=0\text{ d}$ (16, 14; desert $15\text{--}52.2\text{ Å}$) | 0.8 | 1.0 | 10.29 | $3\times 10^{-6}$ | 21.51 | — | $+18.1$ |
| $t=0\text{ d}$ (16, 14) | **1.0** | **1.0** | **8.62** | **$3.9\times 10^{-5}$** | **16.81** | **0.0033** ($-3.89 / +0.58$) | **$+13.4$** |
| $t=0\text{ d}$ (16, 14) | 1.0 | 2.0 | 5.00 | 0.0042 | 7.96 | **0.0033** ($-4.23 / +2.14$) | $+4.6$ |
| $t=0\text{ d}$ (16, 14) | 1.5 | 1.0 | 6.24 | 0.0009 | 10.82 | **0.0033** ($-4.28 / +1.73$) | $+7.4$ |
| $t=0\text{ d}$ (16, 14) | 2.5 | 2.0 | 2.75 | 0.0559 | 3.10 | — | $-0.3$ |
| $t=0\text{ d}$ Unbiased Ic=58.3% (16, 22) | 1.0 | 1.0 | 10.40 | $5.3\times 10^{-6}$ | 21.16 | — | $+17.5$ |
| $t=+10\text{ d}$ (21, 13; desert $15\text{--}40.5\text{ Å}$) | **1.0** | **1.0** | **6.40** | **$8.3\times 10^{-4}$** | **14.38** | **0.0033** ($-5.87 / +1.34$) | **$+10.9$** |
| $t=+10\text{ d}$ (21, 13) | 1.0 | 2.0 | 3.42 | 0.0273 | 5.51 | **0.0199** ($-6.09 / +2.42$) | $+2.0$ |
| $t=+10\text{ d}$ (21, 13) | 1.5 | 1.0 | 4.46 | 0.0084 | 8.20 | **0.0066** ($-6.26 / +0.94$) | $+4.7$ |
| $t=+10\text{ d}$ (21, 13) | 1.5 | 2.0 | 2.34 | 0.0884 | 3.17 | — | $-0.4$ |
| $t=+10\text{ d}$ Unbiased Ic=58.3% (21, 29) | 1.0 | 1.0 | 9.98 | $1.5\times 10^{-5}$ | 23.91 | — | $+20.0$ |

**Adversarial Selection-Bias Test ($\sigma_{\rm cap}=1.0\text{ dex}$, $\gamma=1.0$, $W_{\lim}=15\text{ Å}$, normalized bimodal alternative):** Injecting $N_{\rm trans}$ hypothetical omitted `Ib/c` events uniformly into the empty desert gives:
- At $t=0\text{ d}$: $N_{\rm trans}=0, 1, 2, 3, 4, 6$ ($0\%, 3.2\%, 6.2\%, 9.1\%, 11.8\%, 16.7\%$ of Ib+Ic) $\implies \mathrm{LRT}_{\rm bim} = +16.81, +7.21, +7.32, +5.45, +3.90, +1.76$ ($\Delta\mathrm{BIC} = +13.4, +3.8, +3.9, +2.0, +0.4, -1.8$).
- At $t=+10\text{ d}$: $N_{\rm trans}=0, 1, 2, 3, 4, 6$ ($0\%, 2.9\%, 5.6\%, 8.1\%, 10.5\%, 15.0\%$) $\implies \mathrm{LRT}_{\rm bim} = +14.38, +5.86, +4.09, +1.14, -1.17, -4.37$ ($\Delta\mathrm{BIC} = +10.9, +2.3, +0.5, -2.5, -4.8, -8.1$).

---

## 5. Convergence, Sensitivity, and Limiting-Case Checks (Section F)

Every numerical hyperparameter was varied at least one refinement step beyond the baseline:

1. **Phase-matching estimator & half-window convergence on $v_{\rm Fe\,II}(+10\text{ d})$** ($h_w = 3, 5, 7, 10\text{ d}$ across `nearest`, `linear`, `gp`):

| Method | $h_w$ [d] | $N_{\rm all} / N_{\rm norm}$ | ALL $\mathrm{LRT}_{2\text{v}1}$ | ALL $\Delta\mathrm{BIC}_{2\text{v}1}$ | ALL $\mathrm{LRT}_{\text{G2vSN}}$ | ALL $D$ | Normal(-12gzk) $\mathrm{LRT}_{\text{G2vSN}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `nearest` | 3.0 | 46 / 32 | 26.53 | $+15.0$ | 8.35 | 5.24 | 1.88 |
| `nearest` | 5.0 | 55 / 38 | 29.39 | $+17.4$ | 10.97 | 5.25 | 2.22 |
| `nearest` | 7.0 | 64 / 46 | 36.71 | $+24.2$ | 13.47 | 5.42 | 3.69 |
| `nearest` | 10.0 | 67 / 47 | 33.95 | $+21.3$ | 11.25 | 5.06 | 3.69 |
| `linear` | 3.0 | 55 / 39 | 24.11 | $+12.1$ | 9.20 | 4.49 | 4.02 |
| `linear` | 5.0 | 61 / 43 | 25.72 | $+13.4$ | 10.92 | 4.60 | 3.75 |
| `linear` (baseline) | 7.0 | 65 / 46 | 30.16 | $+17.6$ | 13.25 | 4.74 | 3.56 |
| `linear` (+1 step) | 10.0 | 67 / 47 | 29.94 | $+17.3$ | 13.38 | 4.75 | 3.25 |
| `gp` | 3.0 | 55 / 39 | 22.81 | $+10.8$ | 8.61 | 4.03 | 1.67 |
| `gp` | 5.0 | 61 / 43 | 20.27 | $+7.9$ | 9.95 | 3.94 | 1.19 |
| `gp` | 7.0 | 65 / 46 | 23.75 | $+11.2$ | 11.71 | 4.07 | 1.26 |
| `gp` (+1 step) | 10.0 | 67 / 47 | 23.32 | $+10.7$ | 11.65 | 4.10 | 1.22 |

2. **Bootstrap replicate convergence ($B = 500, 1000, 2000, 5000$ — one step beyond baseline $B=2000$):**
   - $v_{\rm Fe\,II}(+10\text{ d})$ $p_{\rm LRT}$: $0.0020 \to 0.0010 \to 0.0005 \to 0.0002$ ($0/B$ exceed at every $B$).
   - $v_{\rm Fe\,II}(+10\text{ d})$ $p_{\rm HY}$: $0.0619 \to 0.0629 \to 0.0630 \to 0.0626$.
   - Rodríguez+23 $\log_{10} M_{\rm ej}$ $p_{\rm HY}$: $0.4112 \to 0.4066 \to 0.4243 \to 0.4061$.

3. **Sobolev quadrature grid & detection-threshold convergence ($t=0\text{ d}$, $N_{\rm Ib}=16, N_{\rm Ic}=14$, $\sigma_{\rm cap}=1.0$, $\gamma=1.0$):**
   - Grid $N_{\rm grid} = 200 \to 400 \to 700 \to 1400$: $E[\text{desert}] = 8.6151549300 \to 8.6151549301 \to 8.6151549302 \to 8.6151549302$; $\mathrm{LRT}_{\rm bim} = 16.81038286$ (converged to 10 digits).
   - Detection floor $W_{\lim} = 5, 10, 15, 20\text{ Å}$: $E[\text{desert}] = 14.33, 10.86, 8.62, 6.99$ ($P_0 = 3.4\times 10^{-9}, 1.4\times 10^{-6}, 3.9\times 10^{-5}, 3.5\times 10^{-4}$; $\mathrm{LRT}_{\rm bim} = 35.87, 23.46, 16.81, 12.44$).

4. **Synthetic limiting-case validation:** On synthetic unimodal $\mathcal{N}(0,1)$ ($N=100$), our pipeline yields $p_{\rm dip}=0.961$, $p_{\rm LRT}=0.144$; on synthetic bimodal $0.5\mathcal{N}(-2.2, 0.5^2) + 0.5\mathcal{N}(+2.2, 0.5^2)$ ($N=100$), it yields $p_{\rm dip}<10^{-4}$, $p_{\rm LRT}=0.0020$.

---

## 6. Comparison with Prior Literature, Exact Scope, and Limitations

- **Closest prior work:** Dong et al. (2024, `2309.09433`) and Szalai et al. (2026, `2609.21836`) demonstrated individual transitional IIb/Ib events (SN 2022crv, SN 2026dix); Lu et al. (2026, `2604.00158`) inferred $0.018\text{--}0.020\,M_\odot$ of outer He in SN Ic 2014L via `tardis` emulation; Shahbandeh et al. (2022, `2110.12083`) reported an NIR He I $\lambda2.058\,\mu\mathrm{m}$ dichotomy across 34 CSP-II SESNe; Holmbo et al. (2023, `2302.11304`) ran optical PCA/K-means/GMM classification on 35 CSP-I SESNe; Gangopadhyay & Pessi (2025, `2512.04010`) qualitatively reviewed continuity; Xiang et al. (2026, `2603.12604`) analyzed 62 Tsinghua SESNe supporting H$\alpha$ in early Ib and rising velocities IIb<Ib<Ic<Ic-BL alongside a nebular [O I]/[Ca II] offset (Fang et al. 2019, `1808.04834`; Fang et al. 2022, `2201.11467`). **What is new here:** the first unified, error-deconvolved, censoring-aware multimodality & Skew-Normal LRT study across all four physical axes ($M_{\rm ej}/t_{\rm esc}$, phase-matched $v_{\rm Fe\,II}$, IIb–Ib H$\alpha$+Si II floor, and Ib–Ic $^{56}\mathrm{Ni}$-mixing-controlled Sobolev censoring) exposing the exact phase reversal between $t=0\text{ d}$ and $t=+10/+15\text{ d}$, resolving the Arnett vs hydro/$t_{\rm esc}$ $M_{\rm ej}$ bias via $^{56}\mathrm{Ni}$ mixing, quantifying bias-free outer-ejecta $\gamma$-ray heating ratios ($1.50\times$ paired hydro, $1.91\times$ unbiased $M_{\rm Ni}\times f_{\rm mix}$), and mapping the exact Ib–Ic radiative-transfer vs selection-bias degeneracy frontier.
- **Exact scope & weakest step:** All quantitative conclusions apply strictly to the six compiled optical/bolometric literature samples (not volume-limited; Ic-BL is overrepresented in Modjaz+2016 relative to its $\sim 4\text{--}8\%$ volumetric fraction, though this increases power to test whether a second velocity mode exists without altering mode locations). The **weakest step** is in the Ib $\leftrightarrow$ Ic boundary inference: Liu et al. (2016) selected events with secure literature classifications (potentially under-sampling transitional `Ib/c` objects), and our Sobolev curve-of-growth test uses a 1D parametric optical-depth mapping rather than full NLTE radiative-transfer grids across $(M_{\rm He}, X_{\rm He}, v, \dot{\epsilon}_\gamma)$. As our adversarial injection and $(\sigma_{\rm cap}, \gamma)$ grid explicitly quantify, either a $\gtrsim 8\text{--}12\%$ omitted transitional `Ib/c` population in $[15, 45]\text{ Å}$ or a super-linear ($\gamma \ge 2$) radiative-transfer collapse with wide $\sigma_{\log M_{\rm He}} \ge 1.5\text{--}2.5\text{ dex}$ could still bridge the optical He I desert without a strictly bimodal progenitor $M_{\rm He}$ distribution. Direct NLTE radiative-transfer inversions of $M_{\rm He}$ on an untargeted, volume-limited optical+NIR sample (extending Lu et al. 2026 to $N\gtrsim 50$ Ib/Ib-c/Ic events) remain open and decisive.

---

## 7. Reproduction Commands

From `submission/PC-004031/` (single-thread compliant, deterministic seed `42`, offline reproducible from bundled `data/`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 analyze_sesn_continuum.py --boot 2000 --seed 42 --out results_summary.json

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 sobolev_boot_and_crossmatch.py --boot 300 --seed 42 --out sobolev_boot_crossmatch.json
```

Total runtime: ~5.1 min (primary pipeline including $B=5000$ convergence sweep) + ~69 s (exact normalized Sobolev parametric bootstrap & bias-free heating / cross-match).

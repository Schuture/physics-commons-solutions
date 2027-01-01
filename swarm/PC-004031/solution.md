# PC-004031: Discrete Physical Classes versus a Continuous Envelope-Stripping Sequence across Stripped-Envelope Supernovae

## 1. Executive Summary and Main Result

We perform a phase-matched, measurement-error-deconvolved, censored statistical and radiative-transfer forward-modeling analysis of stripped-envelope core-collapse supernovae (SESNe: Types IIb, Ib, Ic, and Ic-BL) across six public observational catalogs (Section 2). Rather than supporting a single global "all-continuous" or "all-discrete" description, the joint photometric, spectroscopic, hydrodynamical, and $\gamma$-ray-trapping data yield **four distinct, explicitly scoped conclusions** once spectral phase, measurement errors, quantization artifacts, line blending, and non-thermal $^{56}\mathrm{Ni}$ excitation are controlled:

1. **Bulk ejecta mass ($M_{\rm ej}$), late-time $\gamma$-ray escape ($t_{\rm esc}$), and $^{56}\mathrm{Ni}$ mass are consistent with unimodality across IIb, Ib, Ic, and Ic-BL.**
   - Across $N=119$ exact-measured SESNe (Rodríguez, Maoz & Nakar 2023, `J/ApJ/955/71`), $\log_{10} M_{\rm ej}$ is consistent with unimodality across all five tests (Hartigan dip $p=0.900$, Hall–York calibrated critical-bandwidth $p=0.424$, error-deconvolved GMM $K=2$ vs $K=1$ $\mathrm{LRT}=1.07$, bootstrap $p=0.592$, $\Delta\mathrm{BIC}=-13.3$; $K=2$ vs Skew-Normal $\mathrm{LRT}=0.24$, $p=1.000$). Including all $N=176$ events via exact censored likelihood (handling 26 upper and 31 lower velocity/mass limits) confirms unimodality ($\mathrm{LRT}=1.19$, $p=0.841$, $\Delta\mathrm{BIC}=-14.3$), as do independent samples: late-time $\gamma$-ray escape timescale $\log_{10} t_{\rm esc}$ ($N=67$, dip $p=0.944$, $\mathrm{LRT}=2.60$, $p=0.382$, $\Delta\mathrm{BIC}=-10.0$), Barbarino et al. (2021) iPTF SNe Ic ($N=42$, dip $p=0.840$, $\mathrm{LRT}=4.01$, $p=0.234$, $\Delta\mathrm{BIC}=-7.2$), and Taddia et al. (2015) SDSS-II SESNe ($N=16$, $\mathrm{LRT}=2.15$, $p=0.644$).
   - **Resolution of the Arnett vs. Hydrodynamical $M_{\rm ej}$ discrepancy:** While semi-analytic Arnett $M_{\rm ej}$ decreases significantly from IIb to Ic (Taddia et al. 2018: medians $3.85 \to 3.25 \to 1.80\,M_\odot$, Kruskal–Wallis $p=0.0050$; Rodríguez et al. 2023: $3.20 \to 2.30 \to 2.05\,M_\odot$, KW $p=0.0030$), **both** hydrodynamical $M_{\rm ej}$ (Taddia et al. 2018: $2.50, 3.40, 2.50\,M_\odot$, KW $p=0.727$) and model-independent late-time $\gamma$-ray escape $t_{\rm esc}$ (Rodríguez et al. 2023: $110, 116, 116\text{ d}$, KW $p=0.954$) are flat across IIb, Ib, and Ic. We trace this bias directly to systematically stronger outward $^{56}\mathrm{Ni}$ mixing in SNe Ic (Taddia et al. 2018 hydro mixing parameter median $f_{\rm mix}=1.00$ in Ic vs $0.75$ in Ib, Mann–Whitney $p=0.0038$, KW $p=0.0048$), which shortens the bolometric rise time ($t_{L,\rm pk}=19.3 \to 16.0 \to 14.5\text{ d}$, KW $p<10^{-4}$) and biases Arnett $M_{\rm ej} \propto v_{\rm pk} t_{\rm pk}^2$ low in SNe Ic. Directly testing this mechanism object-by-object across all $N=31$ paired SNe in Taddia et al. (2018) confirms that $M_{\rm ej,Arnett}/M_{\rm ej,hydro}$ anticorrelates with $f_{\rm mix}$ (Spearman $\rho=-0.368$, $p=0.042$; normal IIb+Ib+Ic $N=29$: $\rho=-0.367$, $p=0.050$), tilting monotonically from median $1.44$ (IIb) to $1.12$ (Ib) to $0.785$ (Ic, KW $p=0.0116$).
   - Although $\log_{10} M_{\rm Ni}$ ($N=191$) rejects single-Gaussian normality ($\mathrm{LRT}=11.44$, $p=0.004$), the fitted two-component mixture has coincident means ($\mu=[-1.12, -1.10]$ dex, $\sigma=[0.36, 0.11]$ dex, zero trough depth, dip $p=0.658$, HY $p=0.767$, $\Delta\mathrm{BIC}=-4.3$) — a **unimodal leptokurtic (heavy-tailed) scale mixture**, not a bimodal population.

2. **Phase-matched photospheric expansion velocity ($v_{\rm Fe\,II\,\lambda5169}$) is continuous across normal SESNe (IIb $\to$ Ib $\to$ Ic) but reveals a phase-emergent, physically distinct kinematic population for SNe Ic-BL.**
   - Combining Liu et al. (2016) and Modjaz et al. (2016) (`J/ApJ/827/90` + `J/ApJ/832/108`, deduplicated) with inverse-variance-weighted phase matching reveals a **phase reversal**:
     - At **$t = 0\text{ d}$** ($N=63$): medians rise smoothly across normal types ($\text{IIb}=7850$, $\text{Ib}=9020$, $\text{Ic}=9520\text{ km s}^{-1}$) and jump to $\text{Ic-BL}=18800\text{ km s}^{-1}$ (Ic vs Ic-BL MW $p=4.85\times 10^{-5}$). However, pooled $\log_{10} v_{\rm Fe\,II}(0\text{ d})$ is statistically indistinguishable from a single right-skewed unimodal distribution (error-deconvolved GMM2 vs Skew-Normal $\mathrm{LRT}=-1.63$, $p=1.000$; latent trough depth $7\%$; HY $p=0.181$).
     - At **$t = +10\text{ d}$** ($N=65$) and **$t = +15\text{ d}$** ($N=57$), normal photospheres recede deeply ($\text{IIb}=5818 \to 5315$, $\text{Ib}=6630 \to 6050$, $\text{Ic}=7550 \to 8161\text{ km s}^{-1}$) while Ic-BL ejecta remain fast ($16397 \to 16457\text{ km s}^{-1}$). The pooled distribution **bifurcates decisively**, rejecting both unimodal Gaussian and error-convolved Skew-Normal nulls: at $t=+10\text{ d}$, error-deconvolved modes lie at $6853$ and $18311\text{ km s}^{-1}$ ($w=[0.75, 0.25]$, Ashman's $D=4.74$, latent trough depth $80\%$, $\mathrm{LRT}_{2\text{v}1}=30.16$, $p=0.0002$ at $B=5000$, $\Delta\mathrm{BIC}=+17.6$; GMM2 vs Skew-Normal $\mathrm{LRT}=13.25$, $p=0.010$; HY $p=0.058$). At $t=+15\text{ d}$, modes lie at $6486$ and $18298\text{ km s}^{-1}$ ($D=4.69$, trough depth $77\%$, $\mathrm{LRT}_{2\text{v}1}=19.73$, $p=0.0015$, $\Delta\mathrm{BIC}=+7.6$; GMM2 vs Skew-Normal $\mathrm{LRT}=8.65$, $p=0.030$).
     - Excluding Ic-BL (and noting the single peculiar high-velocity narrow-lined Ic `PTF12gzk` at $18000\text{ km s}^{-1}$), normal SESNe (IIb+Ib+Ic) are consistent with unimodality at $t=0\text{ d}$ ($\mathrm{LRT}_{2\text{v}1}=5.10$, $p=0.198$, $\Delta\mathrm{BIC}=-6.2$) and $t=+10\text{ d}$ ($\mathrm{LRT}_{2\text{v}1}=3.57$, $p=0.316$, $\Delta\mathrm{BIC}=-7.9$; GP interpolation gives GMM2 vs Skew-Normal $\mathrm{LRT}=1.19\text{--}1.67$). At $t=+15\text{ d}$, $\Delta\mathrm{BIC}=-3.8$ and dip/HY/LRT$_{2\text{v}1}$ ($p=0.260/0.262/0.071$) still favor unimodality despite a mild IIb/Ib–Ic velocity gradient.
   - **Quantization artifact audit:** In Rodríguez et al. (2023), $71.4\%$ of exact $v_{\rm pk}$ entries are rounded to multiples of $1000\text{ km s}^{-1}$. Applying Hartigan's dip test naively to normal SESNe yields a spurious $p=0.0007$ that disappears completely upon $\pm 500\text{ km s}^{-1}$ de-jittering (median $p=0.906$, IQR $[0.78, 0.96]$). Similarly, the discrete 7-mass hydro grid of Taddia et al. (2018) triggers a spurious dip $p=0.002$ despite unimodal HY $p=0.400$ and $\Delta\mathrm{BIC}=-2.1$.

3. **At the Type IIb $\leftrightarrow$ Ib H$\alpha$ boundary, a continuous unimodal $M_{\rm H}$ model with an additive $\sim 19\text{--}26\text{ Å}$ blending floor reproduces the post-maximum merging, but at maximum light ($t=0\text{ d}$) the data do not prefer the continuum model over an equal-parameter two-component mixture in $\log_{10}(\mathrm{pEW})$.**
   - At $t=0\text{ d}$ ($N=29$ in Liu et al. 2016), $\log_{10}(\mathrm{pEW}_{\rm H\alpha})$ shows formal bimodality (dip $p=0.0265$, HY $p=0.004$, $\mathrm{LRT}_{2\text{v}1}=21.74$, $p=0.0010$, $\Delta\mathrm{BIC}=+11.6$; medians $\text{IIb}=137.0\text{ Å}$ vs $\text{Ib}=29.5\text{ Å}$, MW $p=5.7\times 10^{-6}$), while by $t=+10\text{ d}$ ($N=29$) the two subtypes overlap continuously (SN 2008ax drops to $44.7\text{ Å}$, below Type Ib SN 1999ex at $48.0\text{ Å}$; $\log_{10}$ dip $p=0.868$, HY $p=0.137$, $\Delta\mathrm{BIC}=-1.9$).
   - The apparent H$\alpha$ velocity in SNe Ib at $t=0\text{ d}$ ($16788\text{ km s}^{-1}$) exceeds IIb ($13025\text{ km s}^{-1}$) and sits near the $\Delta v = (6562.8-6355.0)/6562.8 \cdot c = 9492\text{ km s}^{-1}$ offset of Si II $\lambda6355$ at $v_{\rm ph}\approx 7300\text{ km s}^{-1}$ (consistent with mixed Si II + trace high-velocity H$\alpha$ discussed by Holmbo et al. 2023, Dong et al. 2024, and Xiang et al. 2026).
   - Forward-modeling a 5-parameter unimodal log-normal $M_{\rm H}$ distribution through a saturated Sobolev curve of growth atop an additive Gaussian floor, $W_{\rm obs} = W_{\rm floor} + W_{\rm H\alpha,sat}(1 - e^{-\tau}) + \epsilon$, yields $\ln\mathcal{L}=-143.94$ ($t=0\text{ d}$), $-141.91$ ($t=+10\text{ d}$), and $-133.55$ ($t=+15\text{ d}$), outperforming an equal-parameter 2-component GMM in **linear** pEW at all three epochs ($2\Delta\ln\mathcal{L}(\text{GMM2}_{\rm lin}-\text{Cont}) = -1.10, -3.97, -4.66$).
   - **Comparison with a 5-parameter 2-component mixture in $\log_{10}(\mathrm{pEW})$** (the variable in which bimodality is reported at $0\text{ d}$, mapped onto the same linear-pEW density scale via the exact Jacobian $-\sum \ln(W_i \ln 10)$):
     - At **$t=0\text{ d}$**, using `gmm1d_ed_fit` with its default variance floor (`min_var_frac=0.01`, $\sigma_{\min}=0.035\text{ dex}$), the $\log_{10}(\mathrm{pEW})$ mixture **beats** the continuum+floor model ($\ln\mathcal{L}=-141.10$ vs $-143.94$, $2\Delta\ln\mathcal{L}=+5.66$). This advantage depends both on allowing a narrow lower component ($\sigma_1 = 0.035\text{ dex}$ hitting the floor; once constrained to $\sigma_{\min}\ge 0.10\text{ dex}$, $\ln\mathcal{L}=-144.66$, losing to continuum+floor with $2\Delta\ln\mathcal{L}=-1.44$; crossover at $\sigma_{\min}\approx 0.088\text{ dex}$) and on the delta-method log-error approximation $e_{\log W}=e_i/(W_i \ln 10)$ for low-S/N points (principally SN 2007ag at $11\pm 6\text{ Å}$). Under **exact** numerical quadrature convolution of a 2-component log-normal latent distribution with additive Gaussian measurement noise $e_i$ (normalized identically to the continuum+floor likelihood), the two models are effectively tied at $\sigma_{\min}=0.035\text{--}0.05\text{ dex}$ ($\ln\mathcal{L}=-143.88$ to $-143.98$ vs $-143.94$) and favor continuum+floor for $\sigma_{\min}\ge 0.08\text{--}0.10\text{ dex}$ ($\ln\mathcal{L}=-144.96$ to $-145.81$). Thus **the $t=0\text{ d}$ data do not currently show that the continuum+floor model is preferred over a two-component $\log_{10}(\mathrm{pEW})$ mixture**.
     - At **$t=+10\text{ d}$**, the continuum+floor model ($\ln\mathcal{L}=-141.91$) modestly outperforms the $\log_{10}(\mathrm{pEW})$ mixture across all tested width floors ($\ln\mathcal{L}=-142.72$, $2\Delta\ln\mathcal{L}=-1.63$, interior widths $\sigma=[0.158, 0.174]\text{ dex}$; exact quadrature $-143.21$ to $-143.53$, $2\Delta\ln\mathcal{L}=-2.61$ to $-3.24$).
     - At **$t=+15\text{ d}$**, the continuum+floor model ($\ln\mathcal{L}=-133.55$) ties the delta-method $\log_{10}(\mathrm{pEW})$ mixture at the default floor ($\ln\mathcal{L}=-133.46$, $2\Delta\ln\mathcal{L}=+0.17$, where the narrow $0.038\text{ dex}$ upper component isolates five saturated SNe IIb at $168\text{--}194\text{ Å}$ rather than splitting IIb from Ib) and outperforms it for $\sigma_{\min}\ge 0.05\text{--}0.10\text{ dex}$ ($\ln\mathcal{L}=-133.86$ to $-135.35$; exact quadrature $-133.73$ to $-135.51$).

4. **At the Type Ib $\leftrightarrow$ Ic helium boundary, Arnett-free outer-ejecta $\gamma$-heating indicators disfavor weak-$^{56}\mathrm{Ni}$-mixing "hidden helium", whereas whether $M_{\rm He}$ forms a continuum or bimodal distribution across Ib and Ic cannot be tested from Liu et al. (2016) optical He I $\lambda5876$ measurements and remains open.**
   - **Bias-free test of weak-$^{56}\mathrm{Ni}$-mixing "hidden helium":** To avoid double-counting the Arnett rise-time $f_{\rm mix}$ bias identified in Finding 1 (where stronger $f_{\rm mix}$ artificially depresses Arnett $M_{\rm ej}$ in SNe Ic), we evaluate outer-ejecta non-thermal $\gamma$-ray heating using **Arnett-free** observables:
     1. *Paired hydrodynamical check within Taddia et al. (2018)* ($N_{\rm Ib}=9, N_{\rm Ic}=10$): $M_{\rm Ni,hydro}/M_{\rm ej,hydro}$ is slightly higher in Ic than Ib (medians $0.0475$ vs $0.0412$, ratio **$1.15\times$**, 95% CI $[0.68, 3.65]$, MW $p=0.253$), and the paired outer-ejecta heating proxy $(M_{\rm Ni,hydro}/M_{\rm ej,hydro}) f_{\rm mix}$ is **$1.50\times$ higher in Ic** ($0.0475$ vs $0.0317$, 95% CI $[0.73, 5.40]$, MW $p=0.066$).
     2. *Unbiased tail-calibrated $M_{\rm Ni}$ (Rodríguez et al. 2023) $\times$ $f_{\rm mix}$ (Taddia et al. 2018):* Across $N_{\rm Ib}=50, N_{\rm Ic}=70$ SNe with flat late-time $\gamma$-ray trapping ($t_{\rm esc}$ median $116$ vs $116\text{ d}$, ratio $1.00\times$, KW $p=0.954$), tail-calibrated $M_{\rm Ni}$ is **$1.43\times$ higher in Ic** ($0.1024$ vs $0.0715\,M_\odot$, 95% CI $[1.10, 1.87]$, MW $p=0.0013$). Combined with Taddia et al.'s **$1.33\times$ higher $f_{\rm mix}$** ($1.00$ vs $0.75$, 95% CI $[1.15, 1.60]$, MW $p=0.0038$), the bias-free population outer-ejecta specific heating ratio is **$1.91\times$ higher in SNe Ic (95% CI $[1.39, 2.58]$)**.
     Moreover, within cross-matched He-detected SESNe, $\mathrm{pEW}_{\rm He\,I\,\lambda5876}(0\text{ d})$ trends positively with $f_{\rm mix}$ ($N=8$, $\rho=+0.651$, $p=0.081$) and $M_{\rm Ni}/M_{\rm ej}$ ($N=13$ Ib, $\rho=+0.467$, $p=0.108$). Weak $^{56}\mathrm{Ni}$ mixing is therefore disfavored as the generic cause of absent optical He I lines in typical SNe Ic; SNe Ic genuinely carry less outer He than SNe Ib (consistent with Lu et al. 2026 measuring $0.018\text{--}0.020\,M_\odot$ of He above $9164\text{ km s}^{-1}$ in SN 2014L, Fremling et al. 2018, and Shahbandeh et al. 2022).
   - **Audit of optical He I and O I $\lambda7774$ measurements in Liu et al. (2016):** In Liu et al. (2016) Table 4, all 184 SN Ic rows have blank entries for He I $\lambda5876$, $\lambda6678$, and $\lambda7065$ (`0/184` non-null) — **not** because SN Ic spectra lack absorption below $15\text{ Å}$ at $\sim 5876\text{ Å}$, but because Liu et al. (2016, Sec. 5.1) deliberately chose not to identify He I $\lambda5876$ in SNe Ic owing to severe blending with Na I D $\lambda\lambda 5890, 5896$. Indeed, published studies that measure the $\sim 5876\text{ Å}$ trough in SNe Ic find substantial absorption (e.g., Holmbo et al. 2023 report $\sim 40 \pm 30\text{ Å}$ at maximum in SNe Ic, attributed mainly to Na I D; Fremling et al. 2018 likewise find positive, Na I–contaminated pEWs in SNe Ic). Consequently, blank SN Ic rows in Liu et al. (2016) cannot be treated as left-censored non-detections, and optical He I $\lambda5876$ from Liu et al. (2016) cannot be used to test for a Ib–Ic gap or bimodal $M_{\rm He}$ distribution. Within He-detected SESNe where optical He I lines *are* measured in Liu et al. (2016), $\mathrm{pEW}_{\rm He\,I\,\lambda5876}$ (as well as $\lambda6678$ and $\lambda7065$) is consistent with unimodality across both IIb+Ib ($t=0, +10, +15\text{ d}$: dip $p=0.764\text{--}0.876$, $\Delta\mathrm{BIC}=-4.4$ to $-7.8$) and Ib alone (dip $p=0.614\text{--}0.983$, $\Delta\mathrm{BIC}=-6.0$ to $-6.8$). For O I $\lambda7774$, which *is* directly measured in both Ib and Ic in Liu et al. (2016) Table 4 (`49` Ib and `44` Ic spectra), $\mathrm{pEW}_{\rm O\,I\,\lambda7774}$ increases significantly from Ib to Ic ($39.5\text{--}46.0\text{ Å}$ vs $64.0\text{--}74.0\text{ Å}$, MW $p=0.013\text{--}0.023$) without clear evidence of bimodality in linear pEW (dip $p=0.595\text{--}0.900$, $\Delta\mathrm{BIC}=-1.4$ to $-3.6$; at $+10/+15\text{ d}$ also unimodal in $\log_{10}$ pEW with $\Delta\mathrm{BIC}=-4.4$ to $-5.3$). Testing continuity versus bimodality in $M_{\rm He}$ across Ib and Ic requires NLTE radiative-transfer deblending (accounting for Na I D) or NIR He I $\lambda2.058\,\mu\mathrm{m}$ measurements on an untargeted, volume-limited sample, and remains open.

---

## 2. Public Datasets and Provenance

All data files are stored locally in `data/` and extracted directly from public VizieR catalogs and published tables:

| Dataset | Source | Sample Size | Key Audited Quantities |
| :--- | :--- | :--- | :--- |
| `rodriguez2023_snsamp.csv` | Rodríguez, Maoz & Nakar (2023, ApJ 955, 71; `2209.05552`; VizieR `J/ApJ/955/71/snsamp`) | 191 SESNe (45 IIb, 50 Ib, 70 Ic, 26 Ic-BL) | Homogeneous $t_{L,\rm pk}$, $M_{\rm Ni}$, $\Delta m_{15,\rm bol}$ ($N=191$); $t_{\rm esc}$ ($N=67$); exact $v_{\rm pk}, M_{\rm ej}, E_K$ ($N=119$) + 26 `<` & 31 `>` censored limits ($N=176$ total) |
| `liu2016_table3.csv`, `table4.csv`, `sne.csv` | Liu et al. (2016, ApJ 827, 90; `1510.08049`; VizieR `J/ApJ/827/90`) | 52 SESNe (14 IIb, 21 Ib, 17 Ic); 584 vel / 555 pEW rows | Phase-resolved $v$ & $\mathrm{pEW}$ with $1\sigma$ errors for H$\alpha$, He I $\lambda5876,6678,7065$ (IIb, Ib only), Fe II $\lambda5169$, O I $\lambda7774$ (Ib, Ic) |
| `modjaz2016_table3.csv`, `sne.csv` | Modjaz et al. (2016, ApJ 832, 108; `1509.07124`; VizieR `J/ApJ/832/108`) | 40 SESNe (17 Ic, 23 Ic-BL); 390 spectra | Phase-resolved Fe II $\lambda5169$ blueshift velocities with asymmetric errors (`vabs`, `E_vabs`, `e_vabs`) |
| `taddia2018_table8.csv` | Taddia et al. (2018, A&A 609, A136; `1707.07614`, Table 8) | 33 CSP-I SESNe (10 IIb, 10 Ib, 11 Ic, 2 Ic-BL) | Paired Arnett and hydrodynamical $M_{\rm ej}, E_K, M_{\rm Ni}$ plus explicit hydrodynamical $^{56}\mathrm{Ni}$ mixing fraction (`Ni56_mix`) |
| `barbarino2021_t56.csv` | Barbarino et al. (2021, A&A 651, A81; `2010.08392`, Tables 5–6) | 42 iPTF SNe Ic | Peak Fe II $\lambda5169$ velocity and Arnett $M_{\rm ej}, E_K, M_{\rm Ni}$ with uncertainties |
| `taddia2015_table6.csv` | Taddia et al. (2015, A&A 574, A60; `1408.4084`; VizieR `J/A+A/574/A60`) | 16–21 SDSS-II SESNe | Independent survey cross-check of $M_{\rm ej}, E_K, M_{\rm Ni}$ |

**Deduplication for combined Fe II $\lambda5169$ kinematics:** Liu et al. (2016) and Modjaz et al. (2016) share 17 SNe Ic. We take IIb and Ib from Liu et al. (2016), Ic and Ic-BL from Modjaz et al. (2016), and retain any non-overlapping Ic from Liu et al. (2016), collapsing duplicate-phase spectra per SN via inverse-variance weighting.

---

## 3. Methodology

### 3.1 Phase Matching
To control for rapid photospheric recession and line-strength evolution, we evaluate each SN at fiducial rest-frame epochs $t_0 \in \{0, +10, +15\}\text{ d}$ relative to $V$-band maximum using three estimators (compared directly in our convergence tables):
1. **Bracketed linear interpolation (baseline):** If observations bracket $t_0$ within $\Delta t \le \max(12, 1.7\,h_w)\text{ d}$, interpolate linearly with exact error propagation $\sigma(t_0) = \sqrt{(1-f)^2 \sigma_0^2 + f^2 \sigma_1^2}$; otherwise take the nearest spectrum within $|t - t_0| \le h_w$ (baseline $h_w = 7\text{ d}$).
2. **Strict nearest-epoch window:** Accept only if $\min_i |t_i - t_0| \le h_w$ ($h_w \in \{3, 5, 7, 10\}\text{ d}$).
3. **1D Gaussian Process (GP) interpolation:** RBF kernel ($\ell = 14\text{ d}$) conditioned on each SN's multi-epoch curve with heteroscedastic measurement noise.

### 3.2 Error-Deconvolved, Censored, and Non-Parametric Multimodality Tests
Testing only $K=1$ vs $K=2$ Gaussian mixtures conflates skewness or heavy tails with true multimodality, while Hartigan's dip test is both sensitive to rounding ties and underpowered for unequal-weight mixtures. We therefore apply a **five-part diagnostic suite** to every observable:
1. **Hartigan's Dip Test** (`diptest`, exact $p_{\rm dip}$) plus explicit quantization/de-jitter audits where rounding occurs.
2. **Silverman (1981) and Hall & York (2001) calibrated critical-bandwidth test:** Find the minimal Gaussian KDE bandwidth $h_1$ yielding a unimodal density (computed via exact linear-binned FFT KDE, Silverman 1982), and bootstrap $B=2000$ rescaled null samples testing $n_{\rm modes}(x^*, \lambda_{\rm HY} h_1) > 1$ with $\lambda_{\rm HY}=1.13$ for calibrated $\alpha=0.05$ size.
3. **1D Extreme Deconvolution (heteroscedastic measurement-error-convolved GMM, Bovy, Hogg & Roweis 2011):**
   $$x_i \sim \sum_{j=1}^K w_j\,\mathcal{N}\!\left(\mu_j,\,v_j + e_i^2\right), \quad K \in \{1, 2, 3\},$$
   solved via exact EM updates (enforcing $v_j \ge \mathrm{min\_var\_frac}\cdot\mathrm{Var}(x)$, default $0.01$, to prevent singular spikes). We evaluate $\mathrm{LRT}_{2\text{v}1} = 2(\ell_2 - \ell_1)$, $\Delta\mathrm{BIC}_{2\text{v}1} = \mathrm{LRT}_{2\text{v}1} - 3\ln N$, Ashman's $D = \sqrt{2}|\mu_2-\mu_1|/\sqrt{v_1+v_2}$, and parametric bootstrap $p_{\rm LRT}$ ($B=2000$, convergence checked to $B=5000$).
4. **Error-convolved Skew-Normal vs GMM2 LRT & exact latent mode count:** Using Azzalini's exact convolution closure ($Y \sim \mathrm{SN}(\xi,\omega,\alpha),\,\epsilon_i \sim \mathcal{N}(0,e_i^2) \implies Y+\epsilon_i \sim \mathrm{SN}(\xi, \omega_i, \alpha_i)$ with $\omega_i=\sqrt{\omega^2+e_i^2}$, $\delta_i = \delta\,\omega/\omega_i$), we compute $\mathrm{LRT}_{\text{G2vSN}} = 2(\ell_{\rm GMM2} - \ell_{\rm SN})$ with parametric bootstrap under the fitted Skew-Normal null ($B_{\rm SN}=300$), **and** directly count strict local maxima and trough depth $d = 1 - f_{\rm trough}/\min(f_{\rm peak,1}, f_{\rm peak,2})$ of the deconvolved latent density $\sum_{j=1}^2 w_j \mathcal{N}(\mu_j, v_j)$.
5. **Censored Error-Deconvolved Likelihood:** For Rodríguez et al. (2023) ($N=176$ with 26 `<` upper and 31 `>` lower limits), exact detections enter via $\phi((y_i-\mu)/\sqrt{\sigma^2+e_i^2})$, upper limits via $\Phi((y_i-\mu)/\sqrt{\sigma^2+e_i^2})$, and lower limits via $1-\Phi((y_i-\mu)/\sqrt{\sigma^2+e_i^2})$, with parametric bootstrap preserving censoring structure.

### 3.3 Forward Model and Equal-Parameter Comparisons for the IIb $\leftrightarrow$ Ib H$\alpha$ Boundary
Under a unimodal continuous latent hydrogen envelope mass $u = \log_{10}(M_{\rm H}/M_{\rm H,0}) \sim \mathcal{N}(\mu_u, \sigma_u^2)$ ($\sigma_u \le 1.5\text{ dex}$, sensitivity checked to $3.0\text{ dex}$), Sobolev optical depth scales as $\tau \propto 10^u$, yielding a saturated P-Cygni absorption component atop an additive Si II $\lambda6355$ / weak-line floor:
$$W_{\rm true}(u) = W_{\rm floor} + W_{\rm H\alpha,sat}\left(1 - e^{-10^u}\right), \qquad W_{\rm obs,i} \mid u \sim \mathcal{N}\!\left(W_{\rm true}(u),\, \sigma_{\rm floor}^2 + [0.15(W_{\rm true}-W_{\rm floor})]^2 + e_i^2\right).$$
The marginal log-likelihood integrates over $u$ by numerical quadrature ($N_{\rm grid}=600$, convergence verified from $200$ to $1200$) and has **5 free parameters** $(\mu_u, \sigma_u, W_{\rm floor}, \sigma_{\rm floor}, W_{\rm H\alpha,sat})$. We compare it directly on the same linear-$W$ density scale against three equal-complexity 5-parameter two-component mixture baselines:
1. **Linear-pEW 2-component error-deconvolved GMM (`GMM2_lin`):** `gmm1d_ed_fit(W, e, k=2)`.
2. **Log-pEW 2-component error-deconvolved GMM (`GMM2_log`, delta-method):** `gmm1d_ed_fit(log10 W, e / (W ln 10), k=2)` plus the exact change-of-variables Jacobian $-\sum_{i=1}^N \ln(W_i \ln 10)$, scanned over component width floors from the default `min_var_frac=0.01` ($\sigma_{\min}\approx 0.035\text{--}0.038\text{ dex}$) up to $\sigma_{\min}=0.12\text{ dex}$.
3. **Exact quadrature 2-component log-normal mixture convolved with additive Gaussian noise (`LN2_exact`):**
   $$\log_{10} W_{\rm true} \sim w\,\mathcal{N}(\mu_1, \sigma_1^2) + (1-w)\,\mathcal{N}(\mu_2, \sigma_2^2), \qquad W_{\rm obs,i} \mid W_{\rm true} \sim \mathcal{N}(W_{\rm true}, e_i^2),$$
   integrated over $N_{\rm grid}=500$ quadrature points so that the likelihood integrates to $1.0000$ over $W_{\rm obs}$ identically to the continuum+floor model and avoids the delta-method error approximation $e_{\log W}=e_i/(W_i \ln 10)$ at low S/N.

---

## 4. Quantitative Results

### 4.1 Bulk Ejecta Mass, $\gamma$-Ray Escape, and $^{56}\mathrm{Ni}$ Mixing (Section A)

| Sample & Observable | $N$ | Dip $p$ | HY $p$ | $\mathrm{LRT}_{2\text{v}1}$ ($p_{\rm boot}$) | $\Delta\mathrm{BIC}_{2\text{v}1}$ | $\mathrm{LRT}_{\text{G2vSN}}$ ($p$) | Latent Bimodal? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Rodríguez+23 exact $\log_{10} M_{\rm ej}$ (All) | 119 | 0.900 | 0.424 | 1.07 (0.592) | $-13.3$ | $+0.24$ (1.00) | No ($d=0.00$) |
| Rodríguez+23 exact $\log_{10} M_{\rm ej}$ (Normal) | 100 | 0.790 | 0.482 | 1.14 (0.599) | $-12.7$ | $+0.46$ (1.00) | No ($d=0.00$) |
| Rodríguez+23 **censored** $\log_{10} M_{\rm ej}$ (All) | 176 | — | — | 1.19 (0.841) | $-14.3$ | — | Unimodal |
| Rodríguez+23 **censored** $\log_{10} M_{\rm ej}$ (Normal) | 153 | — | — | 1.14 (0.851) | $-14.0$ | — | Unimodal |
| Rodríguez+23 $\log_{10} t_{\rm esc}$ (All, $\gamma$-ray) | 67 | 0.944 | 0.566 | 2.60 (0.382) | $-10.0$ | $+2.27$ (0.28) | No (unimodal) |
| Rodríguez+23 $\log_{10} t_{\rm esc}$ (Normal) | 58 | 0.848 | 0.490 | 2.69 (0.392) | $-9.5$ | $+1.27$ (1.00) | Unimodal |
| Rodríguez+23 $\log_{10} M_{\rm Ni}$ (All) | 191 | 0.658 | 0.767 | 11.44 (0.004) | $-4.3$ | $+9.32$ (0.007) | **No** ($\mu=-1.12,-1.10$; scale-mix) |
| Rodríguez+23 $\log_{10} t_{L,\rm pk}$ (All) | 191 | 0.977 | 0.160 | 6.94 (0.044) | $-8.8$ | $+4.12$ (0.063) | **No** ($d=0.00$) |
| Rodríguez+23 exact $\log_{10} E_K$ (All) | 119 | 0.949 | 0.680 | 7.51 (0.036) | $-6.8$ | $+3.58$ (0.106) | Weak high-$E_K$ Ic-BL wing |
| Rodríguez+23 **censored** $\log_{10} v_{\rm pk}$ (All) | 176 | — | — | **13.12 (0.010)** | $-2.4$ | — | Ic-BL high-$v$ wing |
| Rodríguez+23 **censored** $\log_{10} v_{\rm pk}$ (Normal) | 153 | — | — | 4.74 (0.264) | $-10.3$ | — | Unimodal |
| Barbarino+21 iPTF Ic $\log_{10} M_{\rm ej}$ | 42 | 0.840 | 0.178 | 4.01 (0.234) | $-7.2$ | $+2.11$ (0.35) | Unimodal |
| Taddia+18 CSP-I Hydro $\log_{10} M_{\rm ej}$ | 31 | 0.002* | 0.400 | 8.20 (0.093) | $-2.1$ | $+8.12$ (0.040)* | *Discrete 7-mass hydro grid |
| Taddia+15 SDSS-II $\log_{10} M_{\rm ej}$ | 16 | 0.460 | 0.169 | 2.15 (0.644) | $-6.2$ | $+1.23$ (1.00) | Unimodal |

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
| $t=0\text{ d}$ ALL | 63 | 7850 / 9020 / 9520 / 18800 | 0.904 | 0.181 | 17.67 (0.0010) | $+5.2$ | **$-1.63$ (1.00)** | 2.12 (0.07) | 8656, 15643 (0.56, 0.44) |
| $t=0\text{ d}$ Normal(-12gzk) | 43 | 7850 / 9020 / 9520 / — | 0.605 | 0.189 | 5.10 (0.198) | $-6.2$ | $+1.57$ (1.00) | 2.43 (0.53) | Unimodal |
| **$t=+10\text{ d}$ ALL** | 65 | 5818 / 6630 / 7550 / 16397 | 0.905 | 0.058 | **30.16 (0.0005)** | **$+17.6$** | **$+13.25$ (0.010)** | **4.74 (0.80)** | **6853, 18311 (0.75, 0.25)** |
| $t=+10\text{ d}$ Normal(-12gzk) | 46 | 5818 / 6630 / 7550 / — | 0.819 | 0.064 | 3.57 (0.316) | $-7.9$ | $+3.56$ (0.226) | 3.25 (0.79) | Unimodal |
| **$t=+15\text{ d}$ ALL** | 57 | 5315 / 6050 / 8161 / 16457 | 0.543 | 0.121 | **19.73 (0.0015)** | **$+7.6$** | **$+8.65$ (0.030)** | **4.69 (0.77)** | **6486, 18298 (0.80, 0.20)** |
| $t=+15\text{ d}$ Normal(-12gzk) | 42 | 5315 / 6050 / 8161 / — | 0.260 | 0.262 | 7.42 (0.071) | $-3.8$ | $+7.42$ (0.040) | 3.80 (0.89) | Mild IIb/Ib–Ic gradient; BIC favors $K=1$ |

In the **multivariate joint space** of Rodríguez et al. (2023) ($N=119$ exact):
- 2D $(\log_{10} M_{\rm ej}, \log_{10} v_{\rm pk})$: ALL SESNe shows significant $K=2$ structure ($\mathrm{LRT}_{2\text{v}1}=16.74$, $p=0.022$, driven by Ic-BL) that disappears completely in Normal SESNe ($\mathrm{LRT}_{2\text{v}1}=8.63$, $p=0.229$, $\Delta\mathrm{BIC}=-19.0$).
- 3D $(\log_{10} M_{\rm ej}, \log_{10} v_{\rm pk}, \log_{10} M_{\rm Ni})$: ALL gives $\mathrm{LRT}_{2\text{v}1}=20.72$ ($p=0.087$, $\Delta\mathrm{BIC}=-27.1$); Normal gives $\mathrm{LRT}_{2\text{v}1}=7.58$ ($p=0.766$, $\Delta\mathrm{BIC}=-38.5$). No $K=3$ subdivision among IIb, Ib, and Ic is favored in bulk explosion space ($\Delta\mathrm{BIC}_{3\text{v}2} = -7.8$ to $-23.9$).

### 4.3 IIb $\leftrightarrow$ Ib H$\alpha$ + Si II $\lambda6355$ Floor vs. Linear- and Log-pEW Mixtures (Section C)

**Summary across epochs (all log-likelihoods on the linear-pEW density scale; all two-component and continuum+floor models have 5 free parameters):**

| Epoch | $N$ (IIb/Ib) | Med. $\mathrm{pEW}_{\rm H\alpha}$ [Å] | Med. $v_{6200}$ [$\text{km s}^{-1}$] | $\log_{10}$ Dip $p$ / HY $p$ / $\Delta\mathrm{BIC}_{2\text{v}1}$ | $\ln\mathcal{L}$ (`GMM1_lin` / `GMM1_log`) | $\ln\mathcal{L}$ (`Cont+Floor`) | $\ln\mathcal{L}$ (`GMM2_lin`) | $\ln\mathcal{L}$ (`GMM2_log` def / $\ge 0.10$ dex) | $\ln\mathcal{L}$ (`LN2_exact` def / $\ge 0.10$ dex) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $t=0\text{ d}$ | 29 (13/16) | 137.0 vs 29.5 | 13025 vs 16788 | **0.0265 / 0.004 / $+11.6$** | $-158.06$ / $-151.97$ | $-143.94$ | $-144.49$ | **$-141.10$** / $-144.66$ | $-143.88$ / $-145.81$ |
| $t=+10\text{ d}$ | 29 (12/17) | 104.5 vs 25.0 | 12307 vs 13698 | 0.8678 / 0.137 / $-1.9$ | $-158.11$ / $-146.82$ | **$-141.91$** | $-143.89$ | $-142.72$ / $-142.72$ | $-143.21$ / $-143.53$ |
| $t=+15\text{ d}$ | 27 (13/14) | 107.5 vs 23.4 | 11963 vs 12773 | 0.3028 / 0.195 / $+1.6$ | $-148.09$ / $-139.20$ | $-133.55$ | $-135.88$ | $-133.46$ / $-135.35$ | $-133.73$ / $-135.51$ |

**Component-width floor sensitivity of the 5-parameter $\log_{10}(\mathrm{pEW})$ mixture at $t=0\text{ d}$ ($N=29$, `Cont+floor` $\ln\mathcal{L}=-143.94$ [$W_{\rm floor}=25.5\pm 1.0\text{ Å}, \sigma_u=1.50\text{ dex}$]; relaxed $\sigma_{\rm cap}=3.0$ gives $-143.81$):**

| Min. Width $\sigma_{\min}$ [dex] | Delta-Method `GMM2_log` $\ln\mathcal{L}$ | $2\Delta\ln\mathcal{L}$ (`GMM2_log` $-$ `Cont`) | Fitted $\sigma_{1,2}$ [dex] (`GMM2_log`) | Exact Quadrature `LN2_exact` $\ln\mathcal{L}$ | $2\Delta\ln\mathcal{L}$ (`LN2_exact` $-$ `Cont`) | Fitted $\sigma_{1,2}$ [dex] (`LN2_exact`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.0346 (default `0.01 Var`) | **$-141.10$** | **$+5.66$** | $[0.035,\,0.172]$ | $-143.88$ | $+0.10$ | $[0.040,\,0.172]$ |
| 0.050 | **$-141.74$** | $+4.40$ | $[0.050,\,0.172]$ | $-143.98$ | $-0.09$ | $[0.050,\,0.172]$ |
| 0.070 | $-142.87$ | $+2.12$ | $[0.070,\,0.173]$ | — | — | — |
| 0.080 | $-143.48$ | $+0.91$ | $[0.080,\,0.173]$ | $-144.96$ | $-2.04$ | $[0.080,\,0.172]$ |
| 0.090 | $-144.08$ | $-0.29$ | $[0.090,\,0.173]$ | — | — | — |
| 0.100 | $-144.66$ | $-1.44$ | $[0.100,\,0.173]$ | $-145.81$ | $-3.75$ | $[0.100,\,0.172]$ |
| 0.120 | $-145.67$ | $-3.48$ | $[0.120,\,0.171]$ | — | — | — |

Three quantitative features emerge from this comparison:
1. **At $t=0\text{ d}$, the data do not establish a preference for the continuum+floor model over a two-component $\log_{10}(\mathrm{pEW})$ mixture.** Both 5-parameter models fit substantially better than any unimodal Gaussian or log-normal distribution ($\ln\mathcal{L}=-158.06$ and $-151.97$). Under `gmm1d_ed_fit` with its default floor ($\sigma_{\min}=0.035\text{ dex}$), `GMM2_log` beats `Cont+floor` ($\ln\mathcal{L}=-141.10$ vs $-143.94$), driven by a tight Ib cluster around $\mu_1=1.47\text{ dex}$ ($29.4\text{ Å}$). That margin narrows monotonically as $\sigma_{\min}$ increases, crossing zero at $\sigma_{\min}=0.088\text{ dex}$ and reversing to $-144.66$ vs $-143.94$ at $\sigma_{\min}=0.10\text{ dex}$. Evaluating the exact Gaussian-noise convolution at the same default `GMM2_log` parameters shifts $\ln\mathcal{L}$ by $-3.09$ (from $-141.10$ to $-144.20$; primarily SN 2007ag at $11.0\pm 6.0\text{ Å}$, which accounts for $+2.64$ of the shift because the delta-method error $e_{\log W}=e_i/(W_i\ln 10)=0.237\text{ dex}$ evaluates the noise scale at observed rather than latent $W$ and yields an unnormalized integral of $1.22$ over $W$, versus $1.00$ for exact quadrature). Re-optimizing `LN2_exact` gives $-143.88$ ($\sigma_1=0.040\text{ dex}$), statistically tied with `Cont+floor` ($-143.94$).
2. **At $t=+10\text{ d}$ ($N=29$),** `Cont+floor` ($\ln\mathcal{L}=-141.91$, $W_{\rm floor}=19.1\pm 5.2\text{ Å}$, $\sigma_u=1.22\text{ dex}$) achieves modestly higher likelihood than `GMM2_lin` ($-143.89$), delta-method `GMM2_log` ($-142.72$, interior widths $\sigma=[0.158, 0.174]\text{ dex}$, independent of $\sigma_{\min}\le 0.12\text{ dex}$), and `LN2_exact` ($-143.21$ to $-143.53$), matching the non-parametric merging across the IIb–Ib boundary.
3. **At $t=+15\text{ d}$ ($N=27$),** `Cont+floor` ($\ln\mathcal{L}=-133.55$, $W_{\rm floor}=19.6\pm 6.1\text{ Å}$, $\sigma_u=1.43\text{ dex}$) beats `GMM2_lin` ($-135.88$) and `LN2_exact` ($-133.73$ to $-135.51$), and is tied with delta-method `GMM2_log` at the default floor ($-133.46$, where the narrow $0.038\text{ dex}$ component sits at $\mu_2=2.23\text{ dex}$, isolating five saturated SNe IIb at $168\text{--}194\text{ Å}$ rather than separating IIb from Ib) while outperforming it for $\sigma_{\min}\ge 0.05\text{--}0.10\text{ dex}$ ($-133.86$ to $-135.35$).
4. **Out-of-sample Leave-One-Out Cross-Validation (LOO-CV) and $f_{\rm rel}$ sensitivity (`sensitivity_audits.py`):** Computing exact LOO log predictive density $\sum_{i=1}^N \ln p(W_i \mid W_{-i})$ reinforces these epoch-dependent conclusions:

| Epoch ($N$) | LOO `GMM1_log` | LOO `Cont+Floor` | LOO `GMM2_lin` | LOO `GMM2_log` (def / $\ge 0.10$ dex) | LOO `LN2_exact` (def / $\ge 0.10$ dex) | Largest Single-SN Shift (`GMM2_log` def $-$ `Cont`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $t=0\text{ d}$ (29) | $-153.33$ | $-147.89$ | $-147.58$ | **$-144.71$** / $-147.61$ | $-148.48$ / $-148.47$ | `sn2007ag` ($11.0\pm 6.0\text{ Å}$, $+2.44$) |
| $t=+10\text{ d}$ (29) | $-148.43$ | **$-146.96$** | $-150.52$ | $-151.68$ / $-149.17$ | $-156.70$ / $-149.80$ | `sn2007Y` ($15.0\pm 1.0\text{ Å}$, $-2.79$) |
| $t=+15\text{ d}$ (27) | $-140.80$ | $-140.63$ | $-149.96$ | **$-137.20$** / $-139.48$ | $-137.25$ / $-142.13$ | `sn2004dk` ($8.0\pm 2.3\text{ Å}$, $+4.31$) |

At $t=0\text{ d}$, all properly normalized 5-parameter models lie within $\sim 0.9$ nats out-of-sample (all beating unimodal `GMM1_log` by $\sim 5\text{--}6$ nats) while delta-method `GMM2_log` leads at $-144.71$, confirming no out-of-sample preference for `Cont+floor` at maximum light. At $t=+10\text{ d}$, `Cont+floor` ($-146.96$) beats every rival out-of-sample (narrow-component mixtures overfit held-out points once IIb and Ib overlap). At $t=+15\text{ d}$, `Cont+floor` trails narrow-component log-pEW mixtures out-of-sample solely because holding out the single weak-line Type Ib SN `sn2004dk` ($8.0\pm 2.3\text{ Å}$) incurs a $-9.88$ vs $-5.57$ ($+4.31$ nat) tail penalty against the Gaussian additive floor (excluding `sn2004dk`, `Cont+floor` leads $-130.75$ vs $-131.63$ / $-133.64$). Varying the relative scatter $f_{\rm rel} \in [0.00, 0.25]$ leaves these conclusions unchanged ($t=0\text{ d}$: $\ln\mathcal{L}=-142.31$ to $-144.15$, still below $-141.10$; $t=+10\text{ d}$: $-140.84$ to $-142.35$, always above $-142.72$).

Cross-matched with Rodríguez et al. (2023) ($N=23$), $\mathrm{pEW}_{\rm H\alpha}(0\text{ d})$ correlates with Arnett $M_{\rm ej}$ ($\rho=+0.478$, $p=0.021$) and $t_{L,\rm pk}$ ($\rho=+0.436$, $p=0.038$).

### 4.4 Ib $\leftrightarrow$ Ic Boundary Audit: Catalog Coverage, $^{56}\mathrm{Ni}$ Heating, He-Detected Lines, and O I $\lambda7774$ (Section D)

**Liu et al. (2016) Table 4 measurement coverage audit (`liu2016_table4.csv`, 555 total spectra):**

| Subtype | Total Rows | `EWHeI5` ($\lambda5876$) | `EWHeI6` ($\lambda6678$) | `EWHeI7` ($\lambda7065$) | `EWHa` | `EWOI` ($\lambda7774$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| IIb | 147 | 133 | 94 | 104 | 113 | 0 |
| Ib | 224 | 204 | 137 | 158 | 115 | 49 |
| **Ic** | **184** | **0** | **0** | **0** | **0** | **44** |

Because Liu et al. (2016, Sec. 5.1) deliberately chose not to identify He I $\lambda5876$ (or $\lambda\lambda6678,7065$) in SNe Ic owing to Na I D blending near $\sim 5876\text{ Å}$, the `0/184` non-null entries for SNe Ic are unmeasured rather than $<15\text{ Å}$ upper limits; indeed Holmbo et al. (2023) measure $\sim 40\pm 30\text{ Å}$ at maximum in SNe Ic at this feature position (attributed primarily to Na I D) and Fremling et al. (2018) likewise report Na I–contaminated positive pEWs in SNe Ic. Accordingly, **no censored He I $\lambda5876$ gap or bimodal $M_{\rm He}$ inference can be drawn from Liu et al. (2016)**.

Where optical pEWs *are* directly measured in Liu et al. (2016) Table 4, the modality tests yield:

| Line & Subsample | Epoch | $N$ | Medians [Å] (MW $p$) | Dip $p$ | HY $p$ | $\mathrm{LRT}_{2\text{v}1}$ ($p_{\rm boot}$) | $\Delta\mathrm{BIC}_{2\text{v}1}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| He I $\lambda5876$ (IIb+Ib) | $0\text{ d}$ | 28 | — | 0.764 | 0.177 | 2.22 (0.543) | $-7.8$ |
| He I $\lambda5876$ (IIb+Ib) | $+10\text{ d}$ | 33 | — | 0.876 | 0.420 | 6.06 (0.161) | $-4.4$ |
| He I $\lambda5876$ (IIb+Ib) | $+15\text{ d}$ | 33 | — | 0.811 | 0.198 | 3.76 (0.330) | $-6.7$ |
| He I $\lambda5876$ (Ib only) | $0\text{ d}$ | 16 | — | 0.614 | 0.110 | 2.29 (0.572) | $-6.0$ |
| He I $\lambda5876$ (Ib only) | $+10\text{ d}$ | 21 | — | 0.983 | 0.761 | 2.43 (0.555) | $-6.7$ |
| He I $\lambda5876$ (Ib only) | $+15\text{ d}$ | 20 | — | 0.851 | 0.169 | 2.23 (0.596) | $-6.8$ |
| He I $\lambda6678$ (IIb+Ib / Ib) | $0, +10\text{ d}$ | 23–30 / 15–18 | — | 0.503–0.951 | 0.116–0.613 | — | $-4.5$ to $-6.2$ |
| He I $\lambda7065$ (IIb+Ib / Ib) | $0, +10\text{ d}$ | 24–31 / 15–19 | — | 0.701–0.991 | 0.107–0.638 | — | $-3.1$ to $-8.1$ |
| O I $\lambda7774$ (Ib+Ic, lin) | $0\text{ d}$ | 15 (7/8) | 39.5 vs 69.2 (0.020) | 0.852 | 0.517 | 4.53 (0.331) | $-3.6$ |
| O I $\lambda7774$ (Ib+Ic, lin) | $+10\text{ d}$ | 15 (10/5) | 45.0 vs 64.0 (0.023) | 0.595 | 0.773 | 4.87 (0.279) | $-3.3$ |
| O I $\lambda7774$ (Ib+Ic, lin) | $+15\text{ d}$ | 16 (11/5) | 46.0 vs 74.0 (0.013) | 0.900 | 0.485 | 6.95 (0.147) | $-1.4$ |

In $\log_{10}(\mathrm{pEW}_{\rm O\,I\,\lambda7774})$, $+10\text{ d}$ and $+15\text{ d}$ also favor unimodality (dip $p=0.664, 0.900$; $\Delta\mathrm{BIC}=-5.3, -4.4$); at $0\text{ d}$ ($N=15$), $\log_{10}$ GMM2 yields $\Delta\mathrm{BIC}=+5.1$ solely because a single low-pEW Type Ib outlier (`iPTF13bvn` at $9.0\pm 2.0\text{ Å}$) pulls a broad low-tail component ($w=0.19$) while the remaining 14 Ib+Ic objects span $30\text{--}93\text{ Å}$ continuously (linear dip $p=0.852$). Meanwhile, as established in Section 1 and Section 4.1 via `heating_and_crossmatch.py`, Arnett-free outer-ejecta $\gamma$-heating indicators are **$1.50\times$** (paired Taddia+18 hydro, 95% CI $[0.73, 5.40]$) to **$1.91\times$** (Rodríguez+23 tail-calibrated $M_{\rm Ni}$ at flat $t_{\rm esc}$ $\times$ Taddia+18 $f_{\rm mix}$, 95% CI $[1.39, 2.58]$) higher in SNe Ic than Ib, disfavoring weak $^{56}\mathrm{Ni}$ mixing as the cause of absent optical He I lines in SNe Ic.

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

3. **H$\alpha$ quadrature grid & phase-matching convergence ($t=0\text{ d}$ and $t=+10\text{ d}$):**
   - `Cont+floor` quadrature grid at $t=0\text{ d}$ ($N_{\rm grid}=200 \to 400 \to 600 \to 1200$): $\ln\mathcal{L} = -143.935773 \to -143.935778 \to -143.935780 \to -143.935782$ (converged to 7 significant digits).
   - Across phase-matching estimators (`nearest`, `linear`, `gp`) and half-windows ($h_w=5, 7, 10\text{ d}$):
     - At **$t=0\text{ d}$**, `GMM2_log` (default floor) beats `Cont+floor` under `linear` ($h_w=5,7\text{ d}$: $-141.10$ vs $-143.94$; $h_w=10\text{ d}$: $-145.18$ vs $-147.95$) and `nearest` $h_w=5\text{ d}$ ($-117.94$ vs $-118.89$), whereas `Cont+floor` edges ahead under `nearest` $h_w=7,10\text{ d}$ ($-139.57$ vs $-140.11$; $-147.86$ vs $-148.16$) and `gp` ($h_w=5,7\text{ d}$: $-142.03$ vs $-143.54$; $h_w=10\text{ d}$: $-145.95$ vs $-147.29$), and under all methods once $\sigma_{\min}\ge 0.10\text{ dex}$ (except an essential tie at `nearest` $h_w=5\text{ d}$, $-118.89$ vs $-118.86$). This confirms that the $t=0\text{ d}$ preference between the two 5-parameter models is sensitive to estimator and width-floor choices.
     - At **$t=+10\text{ d}$**, `Cont+floor` achieves modestly higher likelihood than both `GMM2_lin` and `GMM2_log` (at both default and $\sigma_{\min}=0.10\text{ dex}$ floors) across **all nine** $(\text{method}, h_w)$ combinations (e.g., at $h_w=7\text{ d}$: `nearest` $-142.18$ vs $-143.55$, `linear` $-141.91$ vs $-142.72$, `gp` $-140.91$ vs $-142.61$).

4. **Matched-effort bootstrap, width-floor, volumetric-weight, and cross-catalog audits on $v_{\rm Fe\,II}$ (`sensitivity_audits.py`):**
   - *Matched-effort bootstrap (`n_init=12, max_iter=200`, full 4-start Nelder-Mead Skew-Normal inside bootstrap):* confirms zero optimizer-mismatch bias — at $t=+10\text{ d}$, $p_{\rm LRT,2v1}=0.0010$ ($B=1000$) and $p_{\rm SN}=0.0033$ ($B=300$, null $q_{95}=+6.56$ vs observed $+13.25$); at $t=+15\text{ d}$, $p_{\rm LRT,2v1}=0.0010$ and $p_{\rm SN}=0.0332$ (null $q_{95}=+7.26$ vs observed $+8.65$).
   - *Component-width floor invariance:* unlike H$\alpha$ at $0\text{ d}$, the $v_{\rm Fe\,II}$ modes have broad interior widths ($[0.083, 0.096]\text{ dex}$ at $+10\text{ d}$; $[0.105, 0.087]\text{ dex}$ at $+15\text{ d}$), and even enforcing $\sigma_{\min}=0.10\text{ dex}$ preserves $\mathrm{LRT}_{2\text{v}1}=28.39$ / $\mathrm{LRT}_{\text{G2vSN}}=11.47$ ($+10\text{ d}$) and $19.56$ / $8.48$ ($+15\text{ d}$).
   - *Volumetric Ic-BL rate reweighting:* reweighting the deconvolved $+10\text{ d}$ and $+15\text{ d}$ latent densities from $w_{\rm BL}=0.25$ down to volumetric local fractions $w_{\rm BL}=0.04\text{--}0.08$ (and even $0.02$) preserves two strict local maxima with deep troughs ($59\%\text{--}68\%$ at $+10\text{ d}$, $49\%\text{--}62\%$ at $+15\text{ d}$).
   - *Leave-one-out jackknife at $t=+10\text{ d}$ ($N=65$):* dropping any single SN leaves $\mathrm{LRT}_{\text{G2vSN}} \in [10.76, 15.46]$ (well above the matched-effort Skew-Normal null $q_{95}=+6.56$); dropping peculiar Ic `PTF12gzk` gives $\mathrm{LRT}_{\text{G2vSN}}=11.99$, $\mathrm{LRT}_{2\text{v}1}=29.09$, ruling out single-outlier dominance.
   - *Cross-catalog Liu+2016 vs. Modjaz+2016 Fe II velocity check on overlapping SNe Ic:* median Modjaz $-$ Liu offset is $+469\text{ km s}^{-1}$ ($+5.3\%$, $N=7$) at $0\text{ d}$, $-661\text{ km s}^{-1}$ ($-6.7\%$, $N=4$) at $+10\text{ d}$, and $-1087\text{ km s}^{-1}$ ($-12.7\%$, $N=4$) at $+15\text{ d}$, confirming no upward systematic bias in Modjaz+2016 Ic velocities relative to Liu+2016.

5. **Additional structural & boundary checks (`extra_robustness_checks.py`):**
   - *Log-normal additive floor for H$\alpha$ (5 parameters, 21-point Gauss–Hermite floor quadrature $\times$ 250-point $M_{\rm H}$ quadrature):* yields $\ln\mathcal{L}=-143.90$ at $t=0\text{ d}$ ($W_0=25.6\text{ Å}, \sigma=0.043\text{ dex}$), $-142.26$ at $t=+10\text{ d}$ ($W_0=17.6\text{ Å}, \sigma=0.113\text{ dex}$), and $-133.64$ at $t=+15\text{ d}$ ($W_0=18.7\text{ Å}, \sigma=0.131\text{ dex}$) — essentially matching the Gaussian additive floor ($-143.94, -141.91, -133.55$), confirming that the $0\text{ d}$ model degeneracy with $\log_{10}(\mathrm{pEW})$ GMM2 is not an artifact of floor-distribution symmetry.
   - *Independent empirical-threshold censoring bootstrap (Rodríguez+23 $N=176$, $B=150$):* drawing censoring thresholds independently from the empirical `<` and `>` limit distributions yields $p_{\rm boot}=0.808$ (`logMej` ALL, $\mathrm{LRT}=1.19$), $0.874$ (`logMej` Normal, $1.14$), $0.013$ (`logvpk` ALL, $13.12$), and $0.232$ (`logvpk` Normal, $4.74$), confirming invariance to the censoring-simulation scheme.
   - *Subtype-pair unimodality checks:* across adjacent normal pairs, exact $\log_{10} M_{\rm ej}$ is unimodal for both IIb+Ib ($N=58$: dip $p=0.898$, HY $p=0.733$, $\mathrm{LRT}=1.87$, $p=0.482$, $\Delta\mathrm{BIC}=-10.3$) and Ib+Ic ($N=71$: dip $p=0.788$, HY $p=0.715$, $\mathrm{LRT}=3.29$, $p=0.293$, $\Delta\mathrm{BIC}=-9.5$); similarly $v_{\rm Fe\,II}(+10\text{ d})$ favors unimodality for IIb+Ib ($N=33$: dip $p=0.853$, $\mathrm{LRT}=2.16$, $p=0.516$, $\Delta\mathrm{BIC}=-8.3$) and Ib+Ic excluding `PTF12gzk` ($N=34$: dip $p=0.568$, $\mathrm{LRT}=2.56$, $p=0.461$, $\Delta\mathrm{BIC}=-8.0$, despite a small-$N$ KDE HY $p=0.019$).
   - *Paired longitudinal $0\text{ d} \to +10\text{ d}$ sample-composition control:* restricting to the exact same $N=57$ SNe observed at both epochs (`12 IIb, 16 Ib, 12 Ic, 17 Ic-BL`) reproduces the $v_{\rm Fe\,II}$ phase reversal cleanly — normal SESNe recede to median $v(+10)/v(0)=0.753\text{--}0.817$ while Ic-BL retains $0.905$, shifting the identical sample from skewed-unimodal at $0\text{ d}$ ($\mathrm{LRT}_{\text{G2vSN}}=-0.57, p=1.000, D=2.21$, trough $9\%$) to bimodal at $+10\text{ d}$ ($\mathrm{LRT}_{\text{G2vSN}}=+9.75, p=0.020, \Delta\mathrm{BIC}=+10.2, D=4.52$, trough $75\%$). Likewise, on the exact same $N=23$ IIb+Ib SNe (`11 IIb, 12 Ib`) with H$\alpha$ at both epochs, $0\text{ d}$ shows $\log_{10}$ dip $p=0.0189$, $\Delta\mathrm{BIC}=+9.7$ with `Cont+floor` ($-115.12$) trailing `GMM2_log` ($-111.63$ / $-114.64$) and `LN2_exact` ($-114.32$), whereas by $+10\text{ d}$ the identical 23 objects merge ($\log_{10}$ dip $p=0.539, \Delta\mathrm{BIC}=-1.0$) with `Cont+floor` ($-114.03$) outperforming `GMM2_log` ($-115.49$) and `LN2_exact` ($-115.71$). This rules out sample-composition drift between epochs as the cause of either phase transition.

6. **Synthetic limiting-case validation:** On synthetic unimodal $\mathcal{N}(0,1)$ ($N=100$), our pipeline yields $p_{\rm dip}=0.961$, $p_{\rm LRT}=0.144$; on synthetic bimodal $0.5\mathcal{N}(-2.2, 0.5^2) + 0.5\mathcal{N}(+2.2, 0.5^2)$ ($N=100$), it yields $p_{\rm dip}<10^{-4}$, $p_{\rm LRT}=0.0020$.

---

## 6. Comparison with Prior Literature, Exact Scope, and Limitations

- **Closest prior work:** Dong et al. (2024, `2309.09433`) and Szalai et al. (2026, `2609.21836`) demonstrated individual transitional IIb/Ib events (SN 2022crv, SN 2026dix); Lu et al. (2026, `2604.00158`) inferred $0.018\text{--}0.020\,M_\odot$ of outer He in SN Ic 2014L via `tardis` emulation; Shahbandeh et al. (2022, `2110.12083`) reported an NIR He I $\lambda2.058\,\mu\mathrm{m}$ dichotomy across 34 CSP-II SESNe; Holmbo et al. (2023, `2302.11304`) ran optical PCA/K-means/GMM classification on 35 CSP-I SESNe and measured $\sim 40\pm 30\text{ Å}$ at the 5876 Å position in SNe Ic (attributed mainly to Na I D); Fremling et al. (2018, `1807.00100`) analyzed 173 (i)PTF SESNe, reporting higher O I $\lambda7774$ pEW and velocity in SNe Ic and Na I D contamination of optical 5876 Å; Gangopadhyay & Pessi (2025, `2512.04010`) qualitatively reviewed continuity; Xiang et al. (2026, `2603.12604`) analyzed 62 Tsinghua SESNe supporting H$\alpha$ in early Ib and rising velocities IIb<Ib<Ic<Ic-BL alongside a nebular [O I]/[Ca II] offset (Fang et al. 2019, `1808.04834`; Fang et al. 2022, `2201.11467`). **What is new here:** a unified, error-deconvolved, censoring-aware multimodality and Skew-Normal LRT suite across bulk ejecta mass/$t_{\rm esc}$, phase-matched $v_{\rm Fe\,II}$, IIb–Ib H$\alpha$ forward modeling vs linear- and log-pEW mixtures, and Arnett-free Ib–Ic $^{56}\mathrm{Ni}$-mixing heating diagnostics — exposing the $t=0$ vs $+10/+15\text{ d}$ Ic-BL velocity phase reversal, resolving the Arnett vs hydro/$t_{\rm esc}$ $M_{\rm ej}$ trend via outward $^{56}\mathrm{Ni}$ mixing, quantifying bias-free outer-ejecta $\gamma$-heating ratios ($1.50\times$ paired hydro, $1.91\times$ unbiased $M_{\rm Ni}\times f_{\rm mix}$), and auditing quantization, error-approximation, and missing-measurement pitfalls.
- **Exact scope & limitations:** All quantitative conclusions apply strictly to the six compiled optical/bolometric literature samples (not volume-limited; Ic-BL is overrepresented in Modjaz+2016 relative to its $\sim 4\text{--}8\%$ volumetric fraction, though this increases power to test whether a second velocity mode exists without altering mode locations). Two key questions remain open: (1) at the **IIb $\leftrightarrow$ Ib** boundary, H$\alpha$ pEW data at $t=0\text{ d}$ ($N=29$) do not cleanly prefer a continuous $M_{\rm H}$+floor model over a two-component $\log_{10}(\mathrm{pEW})$ mixture (and $M_{\rm H}$ is not inverted directly via NLTE radiative transfer); (2) at the **Ib $\leftrightarrow$ Ic** boundary, optical He I $\lambda5876$ in SNe Ic is unmeasured in Liu et al. (2016) and heavily blended with Na I D in other optical catalogs, so testing whether progenitor $M_{\rm He}$ is continuous or bimodal across Ib and Ic remains open and requires direct NLTE radiative-transfer inversions of $M_{\rm He}$ (extending Lu et al. 2026) across an untargeted, volume-limited optical+NIR spectroscopic sample ($N\gtrsim 50$ Ib/Ib-c/Ic events).

---

## 7. Reproduction Commands

From the submission directory (single-thread compliant, deterministic seed `42`, offline reproducible from bundled `data/`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 analyze_sesn_continuum.py --boot 2000 --seed 42 --out results_summary.json

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 heating_and_crossmatch.py --seed 42 --out heating_and_crossmatch.json

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 sensitivity_audits.py --seed 42 --out sensitivity_audits.json

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 extra_robustness_checks.py --seed 42 --out extra_robustness_checks.json
```

Total runtime: ~4.9 min (primary pipeline including $B=5000$ convergence sweep) + ~1.6 s (Arnett-free outer-ejecta $\gamma$-heating bootstrap, direct Arnett/Hydro bias correlation, and cross-catalog correlations) + ~5.9 min (H$\alpha$ LOO-CV, $f_{\rm rel}$ scan, matched-effort $v_{\rm Fe\,II}$ bootstrap, jackknife, volumetric weight and Liu–Modjaz overlap audits) + ~1.8 min (H$\alpha$ log-normal floor, independent-threshold censoring bootstrap, subtype-pair unimodality, and paired longitudinal $0\text{ d} \to +10\text{ d}$ controls).

# PC-003234 · Which scaled loss peaks resemble GG(2, 0.5)?

## 1. Revised result

**Partial result for measured responses.** DC704's scaled dielectric peak and near flank are approximately stable over **215.4–231.6 K**. Twelve scans cover the interval from 0.8 decade below the peak to 1.5 decades above it using only measurements at or below 100 kHz. Fitting the generalized-gamma model GG$(2,\beta)$ gives a mean $\beta_{\rm GG}=0.5290$ with sample SD $0.0047$. The peak frequencies span $\log_{10}(\nu_{\max}/{\rm Hz})=-1.15$ to $3.39$. Frequency coverage sets the upper endpoint. **The higher-temperature behavior of DC704 remains unresolved.** The warm fits depend strongly on which frequencies are included (§4).

DC705 and triphenylethylene (TPE) also give small errors for the fixed GG(2, 0.5) shape at their sampled temperatures. Glycerol and 1,2,6-hexanetriol (`126HT`) show larger fitted $\beta_{\rm GG}$ on warming even with the same frequency restriction (§5). These are comparisons of the measured peak and its near flank. Self and cross correlations, secondary processes and the representation of the response all matter. The measurements here do not isolate a common self spectrum.

The original survey retained 535 of 991 scans after quality control (QC). For each entry we take the median across scans of the root mean square error (RMSE) in log₁₀ loss. With fitted offsets in frequency and amplitude (§3), the fixed template meets a descriptive tolerance of 0.025 for **9 of 27** ambient dielectric entries excluding monoalcohols and **0 of 8** hydrogen-bonded or monoalcohol shear-modulus entries excluding mixtures. The earlier 10/27 used rounded errors, placing one borderline entry exactly at 0.025.

Requiring the whole scaled interval at or below 100 kHz gives **8/27** for dielectric loss. With only the measured peak normalization and no fitted realignment, **4/27** meet the same tolerance in this restricted set. Section 5 identifies the samples and separates these choices.

## 2. What was known and what this comparison adds

[A. I. Nielsen et al., *J. Chem. Phys.* **130**, 154508 (2009)](https://doi.org/10.1063/1.3098911), [arXiv:0811.1116, Fig. 6 and §V.B](https://arxiv.org/pdf/0811.1116#page=19), already identified DC704 as having a nearly constant dielectric minimum slope close to $-1/2$. They also found a **tendency, with exceptions, for minimum slopes to move toward $-1/2$ on cooling**, from either side. They used peak frequency as a temperature coordinate and noted secondary relaxation peaks above $10^5$ Hz for DC704 and several other liquids. Their analysis of time–temperature superposition (TTS) and peak widths shows a spread of widths even among liquids whose minimum slopes are near $-1/2$ (Figs. 7–10). See also [Olsen, Christensen and Dyre (2001)](https://doi.org/10.1103/PhysRevLett.86.1271) on TTS and [Jakobsen, Niss and Olsen (2005), Figs. 9–12](https://glass.ruc.dk/pdf/articles/2005_j_chem_phys_123_234511.pdf) on shear and dielectric shapes.

Nielsen et al. estimated the **signed** minimum of $d\log\varepsilon''/d\log\nu$ above the peak, $\alpha_{\min}$, using numerical differentiation and smoothing. Here $\beta_{\min}(\Omega)$ denotes the **magnitude** of a minimum estimated within a specified flank window. The fitted $\beta_{\rm GG}$ instead controls a distribution of relaxation times and is determined by the whole fit. Even an ideal GG(2, 0.5) curve gives $\beta_{\min}(1.5)=0.440$ and $\beta_{\min}(2)=0.468$ (§3). A half-power slope alone does not fix the scaled curve. Across the 12 fully covered DC704 scans in §4 the median $\beta_{\min}(1.5)$ is 0.4621 and the median $\beta_{\rm GG}$ is 0.5279.

**Direct comparison with their archived Fig. 6 data.** In `1MinimumSlope/DC704.dat` the four slopes range from $-0.4804$ to $-0.4756$ over 211.4–219.5 K. Two of these temperatures coincide with QC-passing scans in the 2005 archive. For this comparison we use nominal fits and require a unique ambient dielectric match within 0.001 K and 0.15 decade in peak frequency. At the other two temperatures, 211.401 and 217.465 K, the 2005 scans have only 0.382 and 0.524 decade below the peak. The survey requires at least 0.6. The [DC704 selection table](results/dc704_cutoff.csv) gives the reason for every exclusion. The measurements and published summaries overlap, so this is a comparison of estimators on related data.

| Liquid | $T$ (K) | Published $\alpha_{\min}$ | Our $\beta_{\min}(2)$ | Our $\beta_{\rm GG}$ | Fixed GG RMSE |
|---|---:|---:|---:|---:|---:|
| DC704 | 215.443 | −0.4804 | 0.4788 | 0.5385 | 0.00670 |
| DC704 | 219.487 | −0.4756 | 0.4966 | 0.5301 | 0.00530 |
| 5PPE | 256.000 | −0.5011 | 0.5109 | 0.6289 | 0.02225 |
| Glycerol | 191.963 | −0.5745 | 0.5739 | 0.7605 | 0.04325 |
| Glycerol | 223.967 | −0.6074 | 0.6078 | 0.9458 | 0.06417 |

The two slope estimates differ in magnitude by 0.0016 at 215.443 K and 0.0210 at 219.487 K. The choice of derivative window and smoothing matters (§3). For polyphenyl ether (5PPE, Santovac 5) at 256 K the minimum slope is close to $-1/2$ even though the fitted $\beta_{\rm GG}$ is about 0.63. Over the displayed glycerol interval, cooling brings the slope closer to $-1/2$ while the fixed template still misses the peak shape by our criterion. This agrees in direction with the earlier trend. No extrapolation to a limiting low-temperature exponent is made.

**Contribution relative to Nielsen et al.** This reanalysis measures how closely fixed and variable GG shapes fit the peak and flank over explicit intervals, tests sensitivity to an absolute frequency boundary, and compares those errors across dielectric, modulus and reconstructed compliance representations. These are additional analyses of existing data. Neither the slope trends nor the observation that different shapes can have similar slopes is claimed as new.

**Numerical cross-check.** The original, looser check uses the `JCP130_2009` raw-file subset and nearest temperature, with $|\Delta T|<0.6$ K and $|\Delta\log_{10}\nu_{\max}|<0.15$. It gives 85 scan matches against 78 distinct table entries. Only 50 have a usable local slope. For those, the median $\beta_{\min}(2)-|\alpha_{\min}|$ is $-0.000008$ (IQR 0.00091). For all 85, the median difference in **dimensionless right half-width** is $-0.0155$ (IQR 0.0383). This uses the high-side half-height distance divided by the Debye half-width $\log_{10}(2+\sqrt{3})$, following Nielsen et al., Eq. (2). The former comparison with the full width in decades mixed conventions. The two comparisons are stored separately in [analysis_summary.json](results/analysis_summary.json) under `nielsen_Fig6_comparison` and `nielsen_2009_crosscheck`.

## 3. Data, normalization and estimators

### Which spectra enter

[Glass and Time, Roskilde University](https://glass.ruc.dk/data/) provides the source archives. `fetch_data.py` verifies 12 ZIP checksums. `load_roskilde.py` combines selected spectra, omitting seven nominal neat-glycerol records that duplicate glycerol–water files and 14 overlapping squalane bulk records from the earlier archive. Each **scan** counts once in this tally. A file can contain multiple scans of the same sample. The 991 retained records include repeated temperatures and different instruments.

For a positive loss $\chi''$ we locate the tallest interior maximum after screening isolated spikes, then refine it with a local quadratic in log frequency and log loss. Define

$$
x=\log_{10}(\nu/\nu_{\max}), \qquad
y=\log_{10}(\chi''/\chi''_{\max}),\qquad
L=\log_{10}(\nu_{\max}/{\rm Hz}).
$$

The survey requires at least 0.6 decade on the low side, 1.2 on the high side, and both half-height crossings, with full width $W\geq 1.10$ decades. This last screen is slightly below the Debye full width $2\log_{10}(2+\sqrt{3})$. Of the 456 rejections, 401 lack coverage or crossings, 50 lack an interior peak, two are too narrow, two have only spikes and one has too few points. The 535 accepted spectra comprise 320 ambient dielectric, 147 shear-modulus, 18 bulk-modulus and 50 pressure-series dielectric scans. Fifteen sample labels have both ambient dielectric and shear data.

### How a shape is scored

We fit the available points in $-0.8\leq x\leq1.5$, after discarding points below the low-frequency minimum detected by the conductivity screen and those with $y<-2.5$. The fit needs 10 points spanning at least 1.2 decades. Missing ends are not filled in. This **nominal window** can thus be incomplete. Section 4 imposes full coverage as well as an absolute-frequency cutoff. Both analyses give equal weight to measured points within a scan. For a peak-normalized log-loss template $m_\beta$ the score is

$$
E=\min_{a,s}\sqrt{\frac1N\sum_i\big[y_i-a-m_\beta(x_i-s)\big]^2}.
$$

The amplitude and frequency offsets $a,s$ can each vary by up to 0.5 decade. We tabulate GG curves at steps of 0.02 in $\beta$ and 0.005 decade in $x$, then interpolate linearly in both coordinates. Section 4 checks this approximation by direct integration. The fixed GG fit holds $\beta=0.5$, and the free GG fit minimizes the same expression also over $\beta\in[0.2,1.3]$. They have different parameter counts. The reduction in error on freeing $\beta$ is descriptive. The 0.025 tolerance is an operational choice, without a calibrated measurement-noise model. The source code and [per-scan table](results/per_spectrum_metrics.csv) also give alternate windows and models. AIC/BIC scores use a heuristic effective sample size, so no significance claim rests on them.

For TTS we also compare the **scaled data directly**. Interpolate $y$ at 47 evenly spaced $x$ values in the nominal window and take the root mean square across $x$ of the between-scan sample standard deviation. In the full-coverage subset every scan contributes at every grid point. This comparison makes no additional fitted shifts. Values near zero indicate little spread of the measured curves. A small spread can occur even for a shape systematically different from the fixed template.

Other local maxima and a residual near $x=2$ are recorded as diagnostics. The short fit window is intended to limit contamination. It does not certify that the selected peak is purely structural or that excess wings or conductivity are negligible. In particular, the largest dielectric peak in a monoalcohol can be a slower Debye process.

### Why the fitted parameters differ

For GG$(2,\beta)$ let $u=\ln(\tau/\tau_0)$ and $q=\beta/2$. The normalized density per $du$ is
$G(u)=2q^q\exp(\beta u-qe^{2u})/\Gamma(q)$.
The model loss integrates $(\omega\tau)/[1+(\omega\tau)^2]$ against this density, with $\omega=2\pi\nu$. To see how $\beta$ relates to a slope, set $w=\omega\tau_0$ and $v=\omega\tau$. Then

$$
\chi''(w)=\frac{2q^q}{\Gamma(q)}\,w^{-\beta}
\int_0^\infty \frac{v^\beta}{1+v^2}\exp[-q(v/w)^2]\,dv .
$$

For $0<\beta<1$ the integrand is bounded by the integrable function $v^\beta/(1+v^2)$. The integral thus approaches a positive constant at large $w$, giving the asymptotic power $w^{-\beta}$. On a finite flank the integral still varies with frequency. This explains why the fitted $\beta$ and the magnitude of a local slope can differ even for a single GG process.

A Kohlrausch–Williams–Watts (KWW) model starts with $\exp[-(t/\tau_0)^{\beta_K}]$. In the Cole–Davidson (CD) model the complex response is $(1+i\omega\tau_0)^{-\beta_{\rm CD}}$. The three parameters cannot be interchanged.

For experimental $\beta_{\min}(\Omega)$, we fit local quadratics to $y$ within $\pm0.20$ decade of each candidate center $0.12\leq x\leq\Omega$, using at least four high-side points per derivative. The bound $\Omega$ applies to the center. Some neighbors may lie beyond it. Noise and one-sided windows can affect the extreme derivative. The ideal-curve values below use numerical derivatives on a dense grid.

| Ideal loss | Full width $W$ (decades) | $\beta_{\min}(1.5)$ | $\beta_{\min}(2)$ | $\beta_{\min}(5)$ |
|---|---:|---:|---:|---:|
| GG(2, 0.50) | 1.9666 | 0.440 | 0.468 | 0.499 |
| GG(2, 0.67) | 1.7724 | 0.560 | 0.602 | 0.664 |
| KWW(0.50) | 2.1892 | 0.415 | 0.453 | 0.499 |
| KWW(0.67) | 1.6497 | 0.617 | 0.646 | 0.670 |
| CD(0.50) | 1.5868 | 0.491 | 0.497 | 0.500 |

On $[-1,2]$ a GG(2, 0.5) target gives a best-fitting KWW exponent of 0.5446 (RMSE 0.0072) or CD exponent of 0.3902 (0.0183). Forcing KWW(0.67) gives 0.0668. Fitting a GG to a KWW(0.67) target instead gives $\beta_{\rm GG}=0.7906$ (0.0045). These are comparisons between model curves. See [estimator_table.csv](results/estimator_table.csv), [theory_audit.json](results/theory_audit.json) and [Figure 1](figures/fig1_theory_audit.png).

[Böhmer et al. (2025), Fig. 1b](https://arxiv.org/pdf/2412.17014#page=5) compare GG(2, 0.5) with other functions sharing a half-power tail but having different peak shapes. The problem record already cites [Simon, Barrat and Berthier](https://arxiv.org/abs/2506.21290) on approximate TTS with $\beta_K\simeq0.67$ and temperature-dependent wings in an OTP-like simulation, and [Rössler and Becher (2025)](https://doi.org/10.1063/5.0273910) on three deviations in eight light-scattering systems. These calculations compare shape conventions. They do not reanalyze those data.

## 4. DC704 and the absolute-frequency test

The earlier descriptive window, 13 quality-screened scans at $L\leq3.9$ (215.4–233.6 K, $L=-1.15$ to $3.83$), gives mean $\beta_{\rm GG}=0.5295$ and sample SD $0.0049$ with the original fits. It includes a scan at 233.6 K whose fitting interval reaches above 100 kHz. A limit on **peak** frequency does not impose a limit on **measured** frequency.

### Cut before locating the peak

For the revised temperature comparison, discard measurements with $\nu>10^5$ Hz and rerun peak finding, normalization, QC and the fits. Require the remaining scan to bracket $[-0.8,1.5]$ in $x$ after the low-frequency screen. Thus $L+1.5\leq5$ is necessary. The fixed cutoff tests the suspected measurement band. It does not guarantee an error-free passband.

For DC704, the 12 scans through 231.6 K keep the same fit points. Eight are from the 2005 archive. The four in the 2009 collection are credited there to [Olsen et al. (2001)](https://doi.org/10.1103/PhysRevLett.86.1271). The fixed-template errors range from **0.00382 to 0.00670** and the direct TTS spread is **0.00195** log₁₀ units. The fitted $\beta_{\rm GG}$ range is 0.5211–0.5385. The sample SD in §1 describes variation across scans. It does not measure calibration uncertainty or establish exact temperature independence.

For the next three temperatures, the short refits use the same objective, peak procedure and bounds. For this diagnostic only, we relax the coverage and span requirements while retaining an interior peak, points on both sides and at least 10 fit points. The counts below are points used in the fit. A dash indicates no eligible fit.

| $T$ (K) | Uncut $L$ | Uncut $\beta_{\rm GG}$ | $\beta_{\rm GG}$ at ≤100 kHz | Points, uncut → cut | Largest fitted $x$ after cut | Cut fit span (decades) |
|---|---:|---:|---:|---:|---:|---:|
| 231.603 | 3.3891 | 0.5266 | 0.5266 | 23 → 23 | 1.389 | 2.176 |
| 233.619 | 3.8349 | 0.5355 | 0.5231 | 23 → 20 | 1.165 | 1.921 |
| 235.634 | 4.2574 | 0.5757 | 0.5156 | 23 → 16 | 0.743 | 1.523 |
| 237.647 | 4.6526 | 0.6905 | 0.5109 | 22 → 12 | 0.347 | 1.097 |
| 239.659 | 5.0046 | — | — | — | — | — |

The largest **fitted** $x$ is a sample on a discrete grid. At 231.603 K the scan extends beyond 1.5. At 233.619–237.647 K the cut leaves fewer than the 1.2 decades required above the peak even for nominal QC. At 237.647 K the total fit span also falls below 1.2. Varying the cut from 80 to 120 kHz gives $\beta_{\rm GG}$ from 0.5106 to 0.5201 at 235.634 K and from 0.5009 to 0.5180 at 237.647 K. At 239.659 K even the uncut scan has only 0.995 decade above its peak. After cutting, all 24 positive measurements from 500 Hz to 100 kHz increase with frequency. The smallest ratio of successive losses is 1.00529, so the peak is unbracketed. Short fits are too weak a basis for either a transition or an extension of the stable window. See [dc704_cutoff.csv](results/dc704_cutoff.csv).

### How much does the shorter fit window matter?

[An independent numerical implementation](reference_fits.py) reads the raw arrays, eliminates the log-amplitude offset by subtracting the mean residual and integrates the GG kernel for each trial $\beta$. It gives a mean of 0.52892 for the 12 full-window fits. Across the 15 nominal and 15 capped fits, the largest difference from fitting by interpolation in the GG tables is below $5.9\times10^{-5}$. Halving the quadrature spacing in $u$ from 0.10 to 0.05 changes each estimate by less than $3\times10^{-9}$. These checks address numerical error only.

To test truncation, keep each cooler scan's normalization and native sampling, then refit it with the same upper $x$ limit as a warm scan. With limits 0.743 and 0.347, the 12 refitted cooler scans span $\beta=0.5095$–0.5368 and 0.4812–0.5367, respectively. The warm values 0.5156 and 0.5109 lie inside those ranges. At the shortest limit the fitted value for a single control changes by as much as 0.0475. These are observed ranges, without a sampling model. The sensitivity to truncation limits what can be inferred from the short fits. See [reference_fits.json](results/reference_fits.json).

### Where is the discrepancy?

All four warm scans are from `JCP123_2005`. Fix the GG shape parameter at the mean of the 12 full-window scans (0.528965 to six decimals) and fit only the two offsets using data up to 100 kHz. For 239.659 K, center the alignment window on the cutoff and use the eight points in the last 0.8 decade below it. This is a one-sided extrapolation. The uncut peak at this temperature is used only to label the reduced axis. For each subsequent frequency, compute $d=\log_{10}(\mathrm{observed\ loss}/\mathrm{predicted\ loss})$.

As a descriptive marker, take the first of two successive held-out points with $d<-2E_{\rm align}$, where $E_{\rm align}$ is the in-band RMSE at the fixed reference shape. We also show a fixed threshold to make sensitivity to this choice visible. This is not a significance test.

| $T$ (K) | $E_{\rm align}$ | First pair below $-2E_{\rm align}$ (kHz) | Corresponding $x$ | First pair below $-0.01$ (kHz) |
|---|---:|---:|---:|---:|
| 233.619 | 0.00160 | 150 | 1.341 | 200 |
| 235.634 | 0.00162 | 200 | 1.044 | 300 |
| 237.647 | 0.00170 | 200 | 0.648 | 300 |
| 239.659 | 0.00205 | 200 | 0.296 | 300 |

![DC704 residuals on absolute and peak-scaled frequency axes](figures/fig6_dc704_residuals.png)

**Figure 6 of this analysis.** The two panels show the same observations from 60 to 300 kHz. Open symbols enter the alignment fit. Rings mark the first point of each qualifying pair. [All residuals](results/dc704_residuals.csv) and [alignment details](results/frequency_audit.json) include the higher frequencies omitted from this close-up.

The first markers cluster at $\log_{10}(\nu/{\rm Hz})=5.18$–$5.30$ even though their positions relative to the peak move by more than one decade. The marker depends on the threshold and the available frequency grid. All four searches start just above 100 kHz by construction. They show where the extrapolation fails this test, without identifying the onset of an instrumental effect. A setup effect is plausible. A secondary contribution in the same band would also complicate interpretation. [Jakobsen et al., §II](https://glass.ruc.dk/pdf/articles/2005_j_chem_phys_123_234511.pdf) describe an HP 4284A LCR meter from $10^2$ to $10^6$ Hz. The reported instrument notches concern **shear** data. That observation does not calibrate these dielectric spectra. No independent dielectric transfer-function correction is applied here. Separating instrumental effects from a change in the liquid would require a response check or overlapping measurements on another setup. Accordingly we infer no high-temperature transition from these fits.

## 5. Which measured curves are close, and over what intervals?

### Ambient dielectric series with full coverage at or below 100 kHz

Applying §4 to all 267 nominal-QC ambient dielectric scans outside the monoalcohol group leaves **213 scans in 27 entries**. The fields in [band_limited_dielectric.csv](results/band_limited_dielectric.csv) give individual fit spans, upper fit frequencies and errors. The table shows the eight entries meeting the median-error criterion and the two polyol series highlighted in the original result. Ranges cover sampled points only. “Passing” in the last column counts scans with fixed GG error $\leq0.025$, so a passing median need not imply that every temperature passes.

| Entry | $T$ range (K) | $L$ range | $\beta_{\rm GG}$ range | Median fixed RMSE | TTS spread | Passing scans |
|---|---:|---:|---:|---:|---:|---:|
| DC704 | 215.4–231.6 | −1.15 to 3.39 | 0.521–0.538 | 0.00507 | 0.00195 | 12/12 |
| DC705 | 235.0–250.0 | −0.46 to 3.30 | 0.514–0.554 | 0.00622 | 0.00859 | 4/4 |
| TPE | 254.0–274.0 | −1.44 to 3.13 | 0.505–0.556 | 0.00741 | 0.00812 | 10/10 |
| BP2IB | 212.0–228.0 | −0.75 to 3.21 | 0.548–0.570 | 0.01185 | 0.00216 | 9/9 |
| PoC | 220.0–228.0 | −1.61 to 0.91 | 0.565–0.581 | 0.01297 | 0.00184 | 5/5 |
| DPGDME | 139.0–151.0 | −1.10 to 3.27 | 0.602–0.639 | 0.02029 | 0.00384 | 14/14 |
| TPG | 196.0–216.0 | −0.66 to 3.41 | 0.613–0.654 | 0.02071 | 0.00361 | 10/11 |
| 5PPE | 252.0–264.0 | −0.71 to 2.33 | 0.625–0.646 | 0.02097 | 0.00298 | 7/7 |
| Glycerol | 192.0–224.0 | −1.87 to 3.44 | 0.761–0.946 | 0.05145 | 0.01436 | 0/9 |
| 126HT | 206.0–230.0 | −0.61 to 3.43 | 0.556–0.846 | 0.02807 | 0.02614 | 5/10 |

BP2IB is biphenyl-2-yl isobutylate, PoC is α-phenyl-o-cresol, DPGDME is dipropylene glycol dimethyl ether, and TPG is tripropylene glycol. [Figure 5d](figures/fig5_Jret_fluidity_highP_TTS.png) shows five representative series. The full set is in [frequency_audit.json](results/frequency_audit.json).

Glycerol and 126HT have fitted slopes $d\beta_{\rm GG}/dL$ of $+0.0340$ and $+0.0741$ per decade, respectively, compared with $-0.0021$ for DC704 (descriptive OLS, [extra_checks.json](results/extra_checks.json)). Glycerol has a small reversal between successive scans. For 126HT the five passing scans are at 206–214 K and the five above tolerance at 217.5–230 K. This threshold crossing summarizes a gradual change in the fitted curves. It does not locate a physical transition. In particular, excluding frequencies above 100 kHz does not remove molecular secondary processes.

### Survey and sensitivity to the scoring rule

The nominal survey below retains the original frequencies, including the warm DC704 scans. Each entry has equal weight after taking its median across accepted spectra. The classes are the working groupings in `load_roskilde.py`. The 27 entries include the toluene–pyridine mixture and PB20. They should not be read as 27 pure molecular liquids.

| Response and subset | Entries | Median $\beta_{\rm GG}$ | Median fixed GG error | Median free GG error | Passing entries, GG(2, 0.5) | Passing entries, KWW(0.67) |
|---|---:|---:|---:|---:|---:|---:|
| Dielectric, excluding monoalcohols | 27 | 0.5729 | 0.02912 | 0.00580 | 9 | 10 |
| Dielectric, apolar or weakly polar vdW | 7 | 0.5301 | 0.02097 | 0.00447 | 4 | 2 |
| Dielectric, polar vdW | 10 | 0.6389 | 0.02773 | 0.00792 | 2 | 5 |
| Dielectric, polyols | 6 | 0.6831 | 0.04029 | 0.00493 | 1 | 3 |
| Shear $G''$, all | 23 | 0.3526 | 0.03086 | 0.00404 | 8 | 0 |
| Shear $G''$, excluding mixtures and oligomers | 16 | 0.3422 | 0.03040 | 0.00326 | 6 | 0 |
| Shear $G''$, apolar or weakly polar vdW | 6 | 0.4392 | 0.01173 | 0.00262 | 4 | 0 |
| Shear $G''$, hydrogen-bonded or monoalcohol, no mixtures | 8 | 0.3104 | 0.03716 | 0.00428 | 0 | 0 |
| Bulk $K''$ | 4 | 0.3677 | 0.03495 | 0.01687 | 1 | 0 |

The classifications depend on rounding, coverage and how the peaks are aligned.

* **Precision.** Rounding each scan's fixed GG error and then the sample median to five decimal places, as in the original aggregate, counts APAED at 0.02500. Its median before rounding is 0.02500131. The direct quadrature fit in §4 gives 0.02500108. Comparing before rounding gives 9/27 instead of 10/27. The small difference is numerically consequential for counting but too small to interpret physically. Both rules are in [liquid_modality_summary.csv](results/liquid_modality_summary.csv) and [analysis_summary.json](results/analysis_summary.json).
* **Coverage.** With the same comparison before rounding, isoeugenol changes from a median error of 0.02180 (seven scans) to 0.02570 (five scans), leaving 8/27. The cut changes the temperatures represented. DC704 passes under both choices.
* **Peak alignment.** For the 213 fully covered scans, set $a=s=0$ in §3 and compare the scaled measurements at their original frequencies with GG(2, 0.5) normalized at its numerical maximum. Only BP2IB, DC704, DC705 and TPE meet the median tolerance (**4/27**). DC704's median error goes from 0.00507 to 0.01485. For 5PPE it goes from 0.02097 to 0.03890, even though the median $\beta_{\min}(1.5)$ is 0.4954. This distinguishes similarity after fitting two offsets from agreement under peak normalization alone.

As a check for visible structure on the fitted flank, we flagged other local maxima at $0.5<x\leq1.5$ after the same spike screen. Five of the 213 scans were flagged (four squalane, one TPE). Omitting them leaves the same eight entries within tolerance when fitting the offsets. Such maxima may reflect noise. This check cannot exclude a smooth contribution from an overlapping process.

Among the nominal apolar or weakly polar samples, DC704, DC705, TPE and 5PPE pass in both dielectric and shear-modulus loss. That agreement at one tolerance still allows different best-fitting shapes. For example, the nominal DC704 median $\beta_{\rm GG}$ is 0.5301 in dielectric loss and 0.4535 in shear. [Figure 2](figures/fig2_paired_diel_shear.png) compares representative peak-scaled curves selected for nearby $L$. The temperatures may differ. [paired_diel_shear.csv](results/paired_diel_shear.csv) gives the offsets. [Figure 4](figures/fig4_landscape_and_tts.png) shows the survey's width and slope medians in panel a, then selected full-window dielectric and nominal shear series in panel b.

## 6. Limits of the physical interpretation

### Probe weighting

As an illustration, take a unit-strength GG(2, 0.5) self loss $S$ and a unit-strength Debye contribution $D$. In units of the self peak let $z=\nu/\nu_s$, $r=\nu_c/\nu_s$ and model the observed loss as

$$
(1-f)S(z)+fD(z/r),\qquad D(t)=\frac{t}{1+t^2},\qquad f=(g_K-1)/g_K .
$$

This last weight assumes the strength ratio of cross to self contributions equals $g_K-1$. A static ratio alone does not prescribe their dynamics. For $r=1$, the model's $\beta_{\min}(2)$ increases from 0.468 to 0.829 between $g_K=1$ and 6. For $r=0.1$ the full width first grows to 2.40 decades at $g_K=1.5$ and $\beta_{\min}(2)$ is 0.427 at $g_K=2$. Thus even a common assumed self spectrum can give distinct finite-window results. For fixed finite $g_K\geq1$, $D(z/r)\sim r/z$ while $S(z)\sim A z^{-1/2}$, so the self term dominates asymptotically. Equating the leading terms only estimates a scale if both asymptotes apply. [self_cross_phase.csv](results/self_cross_phase.csv) is a model grid. It supplies no measured $g_K$ values.

In the octanol isomer series at 182.5 K, nominal dielectric widths for 2M3H and 5M3H are 2.868 and 1.204 decades. The limited common shear flank in [Figure 3](figures/fig3_octanol_isomers.png) precludes a corresponding full-window comparison at that temperature. In separate two-component fits to 2-butanol at 143–146 K and 2-ethyl-1-hexanol at 175–181 K, a slow Debye term plus fixed GG(2, 0.5) gives errors of 0.0055–0.0102 on the available part of $[-0.9,2.8]$. Freeing the residual exponent drives it to its lower bound of 0.25. The Debye weight is phenomenological and the shape of the weaker contribution is poorly constrained.

### Mechanical representation

For $G^\ast=G'+iG''$, the loss of the retardation compliance and the real part of the fluidity are

$$
J''_{\rm ret}=\frac{G''}{G'^2+G''^2}-\frac{1}{\omega\eta_0},\qquad
\phi'=\omega J''_{\rm ret}+1/\eta_0 .
$$

[Shear reconstruction](shear_compliance_test.py) uses a separate selection. It estimates $\eta_0$ as the median of $1/\phi'$ at the first two or three points meeting $G''/G'\geq 2.5$ in the lowest third of the scan. For three or more qualifying points the fitted log–log slope of $G''$ there must be between 0.85 and 1.15. The calculation retains retardation loss above 2% of the total compliance loss. It requires 0.4 decade below the compliance peak and 1.2 above, allowing missing half-height crossings. Some left flanks are short, so peak fitting is sensitive to the viscous subtraction. The comparison uses paired scans and need not give the same medians as the broader survey. The [per-liquid results](results/shear_G_vs_Jret_summary.json) give the following fixed-template errors.

| Selection | Median $G''$ error | Median $J''_{\rm ret}$ error | Improved | Passing, $G''$ → $J''_{\rm ret}$ | Paired Wilcoxon $p$ |
|---|---:|---:|---:|---:|---:|
| Pure molecular liquids | 0.02963 | 0.02282 | 7/12 | 5 → 9 | 0.4238 |
| Including five glycerol–water mixtures | 0.02938 | 0.01983 | 12/17 | 7 → 14 | 0.0984 |

For DC704 the median error increases from 0.01032 to 0.02523, with both compliance half-height crossings resolved in only 2/9 scans. For glycerol the error decreases from 0.0414 to 0.0175, with crossings in 7/7 scans. The change of representation has no consistent direction across all samples. The model inversions in `theory_analysis.py` likewise illustrate that peak position and shape can change on reciprocation.

In $0.8\leq\log_{10}(\nu/\nu_{\max,G})\leq2.0$, the median across pure liquids of $1-d\log\phi'/d\log\nu$ estimated by a linear fit is 0.4946. With $\phi'-1/\eta_0$ it is 0.4131. The difference shows why a fluidity exponent near 0.5 need not imply a particular compliance peak shape. See [Figure 5a–b](figures/fig5_Jret_fluidity_highP_TTS.png) and, for related mechanical models, [Hecksher, Olsen and Dyre](https://arxiv.org/abs/2204.04499).

### Pressure series

The separate pressure data use the nominal window. Scans were grouped by nearby peak frequency (within 0.25 decade of the running group mean). Groups had to span at least 20 MPa. In each of three 126HT groups and two glycerol groups the fitted $\beta_{\rm GG}$ decreases as pressure increases (Spearman $\rho=-1$, groups of 3–6 scans). In the 126HT group near $L=3.00$ it goes from 0.693 to 0.619. In 5PPE near $L=0.25$ the range is 0.539–0.555 and TTS spread across that group is 0.00247. DEP has both signs of the pressure correlation. These are comparisons at approximately fixed peak frequency with both temperature and pressure varying. They are separate from the capped ambient trends. The 5PPE fit at 255.6 K and 0.7 MPa ($\beta_{\rm GG}=0.555$) differs from the ambient 256 K fit (0.629), a caution against treating a small within-series spread as absolute accuracy. See [Figure 5c](figures/fig5_Jret_fluidity_highP_TTS.png).

![Representations, pressure series and dielectric fits with full frequency coverage](figures/fig5_Jret_fluidity_highP_TTS.png)

**Figure 5.** (a) Glycerol loss near 200 K. (b) Nominal dielectric medians and the separate paired mechanical analysis. The fluidity symbols show one minus the fitted finite-band slope. (c) Pressure groups for 126HT and 5PPE. (d) Temperature series of dielectric fits with the entire scaled interval supported at or below 100 kHz. Lines connect sampled points. The DC704 series in panel d consists of the 12 fully covered scans.

## 7. Scope and reproduction

The measurements constrain **which observed peaks** resemble a specified template over the indicated windows. The data used here do not supply a probe-by-probe dynamical separation into self and cross parts. A general classification after that separation, the behavior of warmer DC704, and extensions to raw depolarized light scattering, ionic liquids and inorganic network liquids remain open in this analysis. We do not use the archived summary for the ionic sample DBAF as a raw spectrum.

From this folder, run

```bash
bash run_all.sh .tmp/PC-003234
```

See [README.md](README.md) for dependencies and a short route to the frequency test. [fetch_data.py](fetch_data.py) lists the checksums. The archive references and scan counts are in [Data sources](SOURCES.md), including the 2005 and 2009 studies in §2. The warm DC704 data are the `DC704/dielFr.dat`, `dielTemp.dat` and `dielIm.dat` arrays in the 2005 archive. The 2009 archive contains additional raw DC704 data as well as the separate `1MinimumSlope` tables. The posted tables contain derived quantities only. Run `python3 verify_revision.py` for an offline check of the tabulated results.

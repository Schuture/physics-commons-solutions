# PC-011665 · Hadron-mass schemes in single-observable dijet thrust fits

## 1. Result and scope

**The fitted coupling moves by $+0.001336$ from $p$ to $E$ in the primary Pythia 8.319 migration test.** The fitted leading power-correction moment also changes. Thus a free moment does not absorb the entire change of definition in this calculation. The result concerns a generator-based estimate of the $E$ distribution. An experimental test with independently unfolded $p$ and $E$ distributions remains open.

For $\tau=1-T$ the primary window is $[6\,\mathrm{GeV}/Q,0.15]$. Of the 50 input spectra, 48 pass $Q\ge35$ GeV. Applying the inclusive half-bin rule gives **228 bins from 45 spectra at 33 distinct energies, $Q=44$–$207$ GeV**. The same bins enter each scheme. The default fits use the supplied massless five-flavour $\mathrm{N}^3\mathrm{LL}'$+NNLO R-gap implementation with self-normalization, bin-by-bin migration and diagonal experimental errors.

| Scheme | $\alpha_s(m_Z)$ | $\Omega_1^R$ [GeV] | Correlation | $\chi^2/226$ | $\Delta\alpha_s$ relative to $p$ |
|---|---:|---:|---:|---:|---:|
| $p$ | $0.112889\pm0.001027$ | $0.3124\pm0.0414$ | −0.969 | 235.275/226 = 1.041 | — |
| $E$ | $0.114225\pm0.000965$ | $0.3608\pm0.0368$ | −0.968 | 234.173/226 = 1.036 | +0.001336 |
| $D$ | $0.115749\pm0.000880$ | $0.5012\pm0.0351$ | −0.964 | 231.630/226 = 1.025 | +0.002860 |

The $E/p$ moment ratio is 1.155. The fixed window $[0.05,0.15]$ gives $\Delta\alpha_s^{E-p}\simeq+0.001575$ in 249 bins. $D$ is an auxiliary decay-scheme test. Each uncertainty above is local to a single two-parameter fit. Both migrated spectra derive from the same $p$ measurements. A significance for the difference would require their joint uncertainties, including MC and theory effects.

## 2. Which data enter the fit?

### 2.1 Rule and boundary cases

The input is `data/thrust_hepdata.json`. For a positive-width bin $[l,h]$ and requested interval $[a,b]$, the inclusion condition is

$$
2\max\{0,\min(h,b)-\max(l,a)\}\ \ge\ h-l.
$$

The selection keeps or rejects the **whole** experimental bin. The theory is averaged over its full edges, including any part outside the nominal window. This matters in interpreting a dijet cut. In `run_fits.py` we convert the bin edges and fixed cuts from their decimal representations to rational numbers. The function `lower_6Q` forms $6/Q$ as a rational before division. `select_bin_mask` tests the inequality without a tolerance. For positive width, a negative intersection already fails the comparison.

For $[0.14,0.16]$ and $a\le0.14$, the exact overlap up to $b=0.15$ is $0.01$, precisely half the bin. The former binary64 test compared `0.009999999999999981` with `0.009999999999999995` and rejected it. At the lower edge, the $[0.02,0.04]$ bin of ALEPH at 200 GeV is also half covered and was already kept. Thus the primary sample has 14 exact ties, of which **13 are additions**.

| Selection stage | Spectra | Distinct $Q$ | $Q$ range [GeV] | Fitted bins |
|---|---:|---:|---:|---:|
| After energy cut only (`ME35`) | 48 | 35 | 35–207 | — |
| Former floating-point mask | 43 | 31 | 52–207 | 215 |
| Revised inclusive mask | **45** | **33** | **44–207** | **228** |

The additions are one JADE bin at 44 GeV and one DELPHI bin at each of 45, 66, 76, 91.2, 183, 189, 192, 196, 200, 202, 205 and 207 GeV. **JADE 44 and DELPHI 45** now contribute one bin each. The other 11 additions are in spectra already represented.

**L3 41.4, TASSO 35 and TASSO 44 GeV** still contribute zero bins. For L3 at 41.4 GeV the window starts at about 0.14493 and ends at 0.15, covering less than half of either adjacent bin. At 35 GeV the lower limit exceeds the upper one. At 44 GeV the TASSO bin $[0.12,0.16]$ contains the entire window but its overlap $0.15-6/44\simeq0.01364$ is below the required 0.02. A bin-centre test alone would therefore give a wrong answer. Lowering the eligibility cut to 14 GeV gives the same primary sample because $6/14$ and $6/22$ also exceed 0.15.

### 2.2 Audit

`selection_audit.py` independently reads the decimal tokens and multiplies both sides of the comparison by $Q$ to avoid dividing by it. It checks the fitted index arrays for $p,E,D$ against this calculation. [The audit file](data/bin_selection.json) lists selected indices for each of the 48 candidates, exact ties, additions, removals and zero-bin spectra for every multi-energy window. The primary bins break down as follows.

| ALEPH | AMY | DELPHI | JADE | L3 | OPAL | SLD | TASSO | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 38 | 1 | 109 | 1 | 57 | 19 | 3 | 0 | 228 |

## 3. Definition and method

### 3.1 What the moment can absorb

In the $p$ definition, $T$ maximizes $\sum_i |\mathbf p_i\cdot\hat n|/\sum_i |\mathbf p_i|$. In the $E$ definition replace each $\mathbf p_i$ by $E_i\mathbf p_i/|\mathbf p_i|$ and remaximize. The definitions coincide for massless particles. The auxiliary $D$ definition splits massive final particles isotropically into two massless daughters in their rest frame, then boosts them back. See [Salam and Wicke](https://arxiv.org/abs/hep-ph/0102343).

In the leading soft description of [Mateu, Stewart and Thaler](https://arxiv.org/abs/1209.3781), the moment for an event shape is a weighted integral $c_e\int_0^1dr\,g_e(r)\Omega_1(r)$, with $r=p_\perp/m_\perp$. At fixed scale the weights differ between standard thrust and the $E$ definition. In the per-hemisphere convention for thrust, a pure leading shift of the spectrum has the form $2\Omega_1/Q$. A change by a constant $c/Q$ in this approximation can be absorbed by $\Omega_1\mapsto\Omega_1+c/2$ at fixed coupling. This observation motivates a fit with an independent moment in each scheme. It does not require a fixed numerical ratio of fitted moments, and scale dependence of the mass-sensitive matrix elements is possible. The full finite-window fits include a shape function and nonsingular terms.

### 3.2 Migration and fitting

The sole observable is thrust. The experimental spectra are treated as $p$ inputs. `pythia_migrate.py` uses Pythia 8.319, Monash (`Tune:ee = 7`), $e^+e^-\to\gamma^*/Z\to q\bar q$ with five quark flavours, lepton PDFs off and all final particles including neutrinos. It uses a multi-start thrust-axis search. [Saved MC histograms](data/pythia_migrations.json) cover 16 energies from 14 to 206 GeV, with 500,000 baseline events at 91.2 GeV, 200,000 each at 44 and 189 GeV and 50,000 or 100,000 at each other energy. Migration uses the nearest simulated energy. The theory uses the experimental $Q$, with numerical interpolation tested below. Neither the generator grid nor the theory interpolation knots count as experimental spectra.

For $S=E,D$, let $c_i^S=N_i^S/N_i^p$ denote the ratio of the generated histograms on the same binning. With $A_S=\operatorname{diag}(c_i^S)$ and $A_p=I$, the default inputs and objective are

$$
y_S=A_S y_p,\qquad C_S=A_S C_p A_S^T,\qquad
\chi^2_S=\sum_{\rm spectra}(f_S-y_S)^T C_S^{-1}(f_S-y_S).
$$

Here $C_p$ is diagonal with the sum in quadrature of the quoted statistical and systematic errors. The fits minimize $\chi^2_S$ separately over $\alpha_s(m_Z)$ and $\Omega_1^R(2\,\mathrm{GeV},2\,\mathrm{GeV})$. For the default model $f_S$ uses the same theory function in each scheme with those parameters refitted. The quoted errors use $(J^T J)^{-1}$ for the Jacobian of the whitened residuals, with no rescaling by reduced $\chi^2$. Migration factors are fixed in this calculation. The meaningful comparison is between the fitted parameters in the same bins.

The implementation follows the SCET and R-gap setup of [Abbate et al.](https://arxiv.org/abs/1006.3080) and the profiles, constants and dijet window discussed by [Benitez et al.](https://arxiv.org/abs/2412.15164). `thrust_theory.py` uses four-loop running at the highest order. It constructs the nonsingular terms from the analytic first-order expression and the supplied [Weinzierl Table 1](https://arxiv.org/abs/0904.1077) coefficients, with $\tau$-weighted bin averaging of the singular subtraction and numerical interpolation. The default R-gap shape is proportional to $k^3\exp(-4k/\lambda)$ for $k\ge0$, with $\lambda=2(\Omega_1^R-0.05\,\mathrm{GeV})$ near these fits. QED and bottom-quark mass corrections are omitted. This comparison uses its own data compilation, diagonal errors and numerical implementation.

At each theory knot in $Q$, the default calculation integrates a piecewise cubic Hermite interpolant of the spectrum over $[0.002,0.418]$ for normalization. It interpolates the normalized values in $\log Q$ and uses four-point Gauss–Legendre integration per experimental bin. For the revised primary fit the theory knots are 44, 48, 68, 91.2, 136 and 207 GeV. Section 6 compares evaluations at each contributing energy.

## 4. Fit windows and variations

### 4.1 Effect of the inclusive selection

The scan uses the supplied migration histograms throughout. Each row refits all three schemes. Differences use the unrounded parameters. The fixed lower limit also restores 14 bins at $[0.04,0.06]$, in addition to the same 13 upper-edge bins.

| Lower | Upper | Bins before → after | Spectra after | $Q$ [GeV] after | Former $E-p$ | Revised $E-p$ | Revised $D-p$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $6/Q$ | 0.12 | 170 → 173 | 41 | 65.4–207 | +0.001722 | +0.001714 | +0.003483 |
| $6/Q$ | **0.15** | **215 → 228** | **45** | **44–207** | +0.001502 | **+0.001336** | **+0.002860** |
| $6/Q$ | 0.18 | 265 → 274 | 47 | 41.4–207 | +0.001393 | +0.001416 | +0.003108 |
| $6/Q$ | 0.22 | 330 → 330 | 48 | 35–207 | +0.001265 | +0.001265 | +0.002933 |
| $6/Q$ | 0.25 | 368 → 368 | 48 | 35–207 | +0.001041 | +0.001041 | +0.002561 |
| $6/Q$ | 0.30 | 429 → 437 | 48 | 35–207 | +0.000859 | +0.000819 | +0.002360 |
| $6/Q$ | 0.33 | 458 → 458 | 48 | 35–207 | +0.001137 | +0.001137 | +0.002742 |
| 0.05 | 0.15 | 222 → 249 | 48 | 35–207 | +0.001690 | +0.001575 | +0.003452 |

For the variable lower limit the other restored intervals are $[0.10,0.14]$ (3), $[0.16,0.20]$ (9) and $[0.28,0.32]$ (8), respectively at upper limits 0.12, 0.18 and 0.30. No previously accepted bin is lost. In the primary comparison the residual changes from $+0.001502$ to $+0.001336$, a decrease of about $0.000166$. It stays positive in this scan, with a nonmonotonic dependence on the upper limit. The contributing energies and the accepted bins both change across rows.

### 4.2 What changes with the sample and the theory?

[Supplementary tables](tables.md) give the individual couplings, second parameters, fit qualities and shifts for all windows and variations. The following comparisons use the revised selection throughout.

- **Fixed window.** With $[0.05,0.15]$ all 48 eligible spectra at 35 distinct energies contribute. The fitted couplings are $0.111777$ in $p$ and $0.113351$ in $E$. The nominal lower edge corresponds to $Q\tau=1.75$ GeV at $Q=35$ GeV, so this sample reaches further into the region sensitive to the shape function.
- **Energy dependence.** With the $6/Q$ cut, the low-energy subset (44–91.2 GeV, 15 spectra, 47 bins) gives $+0.002157$ for $E-p$. The high-energy subset (130.1–207 GeV, 30 spectra, 181 bins) gives $+0.001379$. Fitting the five spectra near the $Z$ pole alone gives $+0.001877$ from 24 bins. The strong anticorrelation in §1 makes the result sensitive to how well the data separate a shift from a change in the coupling.
- **Order and profiles.** For the primary 228 bins the $E-p$ shift changes from $+0.002306$ at NLL′+LO to $+0.001782$ at NNLL′+NLO and $+0.001336$ at N³LL′+NNLO. The central profile and eight variations, each applied identically to all schemes, span $+0.001276$ to $+0.002627$. We vary one of $e_H=0.5,2$, $r_s=1.5,2.5$, $e_J=\pm1.5$ or $n_s=\pm1$ at a time. The fixed-order NNLO check at $\mu_R=Q/2$ gives $+0.002129$. It also uses a simple shift and fixed-order normalization, so the change cannot be assigned solely to resummation.
- **Shape dependence.** Floating the width of the gamma kernel gives $+0.001248$. The third parameter scales the default ratio $\langle k^2\rangle/\langle k\rangle^2=1.25$ of the unshifted kernel. This variation tests a restricted family of shapes. A separate two-sided Gaussian check, motivated by [Aglietti and Ferrera](https://arxiv.org/abs/2502.01570), gives $+0.001474$. It normalizes the partonic spectrum over $[0.004,0.415]$, shifts it by $2\Omega_1/Q$ and averages with a normalized 24-point rule over $\pm5\sigma$, clipping arguments to that grid. All three widths reach the numerical lower limit $\sigma\simeq0.001$ in $\tau$. This limits the interpretation of the width fit.

The wider ALEPH fixed-order comparisons in [table group 5](tables.md#5-three-jet-fixed-order-comparison) give context for the three-jet question studied by [Nason and Zanderighi](https://arxiv.org/abs/2501.18173). They use the linear dispersive shift with a digitized $\zeta(\tau)$ or its two-jet value $\zeta(0)=2$, a Milan factor of 1.490 and a fitted $\alpha_0(2\,\mathrm{GeV})$ following the conventions specified in `thrust_theory.py`. See [Caola et al.](https://arxiv.org/abs/2301.03607) for the approach. These auxiliary fits depend strongly on covariance treatment, especially for $D$. None enters the primary determination.

### 4.3 Migration, covariance and generator checks

For the 228-bin sample the seven combinations of migration and error treatment give $E-p$ shifts from $+0.001159$ to $+0.001654$. The minimum-overlap model uses $C_{ij}=\delta_{ij}\sigma_{i,\mathrm{stat}}^2+\min(\sigma_{i,\mathrm{sys}},\sigma_{j,\mathrm{sys}})^2$ within a spectrum when separate errors are available. Otherwise the code uses diagonal errors. With bin ratios, the minimum-overlap result is $+0.001654$.

For matrix migration let $P_{ij}=\Pr(S\text{ in }j\mid p\text{ in }i)$ and $W$ be the diagonal matrix of bin widths. The data transformation is $A=W^{-1}P^TW$. We either propagate $AC_pA^T$ or retain just its diagonal. The alternative theory fold uses the reverse conditional distribution $\Pr(p\text{ in }i\mid S\text{ in }j)$ estimated from the generator. This is a separate conditional model, distinct from an algebraic matrix inverse.

Two checks illustrate the limits of inferring a scheme effect from one MC sample.

1. The tune, shower and lifetime tests at three energies now include the JADE 44 GeV bin, giving 13 bins with ALEPH 91.2 and 189 GeV. For ALEPH 91.2 alone the $6/Q$ cut selects eight bins, whereas a fixed lower cut of 0.06 selects nine. In the eight-bin fit the $E-p$ shift ranges from $-0.000078$ at 50,000 simulated events to $+0.001810$ at 500,000. The checkpoints share events. Their variation illustrates the sensitivity of small subsets to MC statistics.
2. Fitting Pythia $p,E,D$ histograms directly, without multiplying any experimental data by ratios, gives $E-p=+0.000854$ in the primary window. Nine of ten candidate energies contribute 84 bins at 44–206 GeV. The 35 GeV sample contributes none. This control uses diagonal counting errors with a 1% relative term added in quadrature. A residual can therefore occur within the generator and fit model alone.

These variations probe individual choices. Their range does not give a confidence interval for the shift.

### 4.4 Histogram edges outside the dijet fits

The main before/after comparison holds the archived migration inputs fixed. The generator script builds each histogram from successive lower edges and the last upper edge. In three places a gap in the measurement makes the corresponding simulated bin wider than the experimental interval. These are DELPHI 192 GeV $[0.24,0.28]$ and L3 200 GeV $[0.275,0.30]$ and $[0.325,0.35]$. **Neither dijet window selects these bins.** For the primary matrix checks, `review_checks.py` finds zero recorded transitions between these bins and selected bins in either direction.

Two of the three bins enter each of the scans ending at 0.30 and 0.33. For a separate refit, we recovered the counts on the experimental intervals by subtracting cumulative counts at their edges, using other histograms from the same simulated events. Replacing the ratios changes the $E-p$ shifts by $-3.57\times10^{-8}$ and $-3.35\times10^{-8}$, respectively, below the precision of §4.1. [Table group 1](tables.md#1-sample-and-window-comparisons) gives the edges, counts and refits.

## 5. How much does a nonconstant mean shift explain in this model?

The event-level difference need not have the form $c/Q$ throughout a finite fit window. As a diagnostic, fit the conditional means in the same Pythia sample that supplies the migration. For $S=E,D$ use

$$
Q\,\langle\tau_S-\tau_p\mid \tau_p\text{ in bin centred at }t\rangle
\simeq Qd_S(t,Q)=c_0+c_1t+\frac{c_2}{Qt}+c_L\ln\frac{Q}{91.2\,\mathrm{GeV}}.
$$

`fit_mean_shift` uses unweighted least squares on 159 points at $Q=22,35,44,66,91.2,133,189,206$ GeV, with $t=0.055,0.065,\ldots,0.305$ and $t\ge 6\,\mathrm{GeV}/Q$. This regression has a wider domain than the dijet fit. The coefficients $c_0,c_1,c_L$ are in GeV and $c_2$ in GeV$^2$. The RMS columns compare fits to the conditional means.

| Scheme | $c_0$ | $c_1$ | $c_2$ | $c_L$ | Constant-only RMS [GeV] | Four-term RMS [GeV] |
|---|---:|---:|---:|---:|---:|---:|
| $E$ | 0.390 | −0.638 | −0.738 | 0.0259 | 0.0631 | 0.0124 |
| $D$ | 0.945 | −1.183 | −1.219 | 0.0750 | 0.1288 | 0.0214 |

For the migrated-spectrum refit we model the inverse change of coordinate as $\tau_p\simeq\tau-d_S(\tau,Q)$, with $\tau$ the observed value in scheme $S$. With $f$ the default prediction, the corresponding density is

$$
f^{\mathrm{test}}_S(\tau,Q)=[1-\partial_\tau d_S(\tau,Q)]\,f(\tau-d_S(\tau,Q),Q).
$$

The Jacobian belongs to this approximate map. The map neglects fluctuations around the mean, uses the observed argument in place of the original one and extrapolates in some low-$\tau$ bins. The coefficients are fixed before fitting the coupling. For the constant-shift control we take $c$ from $Q\langle\tau_S-\tau_p\rangle$ at 91.2 GeV for events with $6/Q\le\tau_p<0.15$, giving 0.23245 GeV for $E$ and 0.67574 GeV for $D$. This choice differs from fitting a constant over the regression grid.

All refits below share the 228 bins, six theory knots, fit settings and reference $p$ solution. The zero-shift control reproduces the original migrated fits.

| Scheme | $\Delta\alpha_s$ with $d_S=0$ | With $d_S=c/Q$ | With four terms | Reduction in magnitude with four terms |
|---|---:|---:|---:|---:|
| $E$ | +0.0013360 | +0.0015446 | +0.0000653 | 95.11% |
| $D$ | +0.0028600 | +0.0029765 | +0.0011625 | 59.35% |

The reduction is $1-|\Delta\alpha_s^{\rm test}/\Delta\alpha_s^{\rm baseline}|$. The constant control actually increases the magnitude of the difference. An extra constant shift need not be equivalent to varying $\Omega_1^R$ in a convolution whose width also changes with that moment. With all four terms the $E$ fit gives $\Omega_1^R=0.3036$ GeV and $\chi^2/226=1.040$. This exercise shows sensitivity to the nonconstant shape of the migration within Pythia. The same events inform both the hypothesis and its test. The fitted terms do not independently identify a power correction or its microscopic origin.

## 6. Numerical sensitivity

Changing the number of Gauss–Legendre points in the shape-function integral gives the following shifts. The 16-point option now uses 16 points. The previous branch reused the 32-point rule.

| Points | $E-p$ | $D-p$ |
|---:|---:|---:|
| 16 | +0.00133480 | +0.00286599 |
| 32 | +0.00133598 | +0.00286002 |
| 64 | +0.00133483 | +0.00286270 |

For a local check of interpolation in $\tau$, we compare the $p$ density before self-normalization to point evaluations at the nine ALEPH bin centres in $[0.06,0.15]$ at 91.2 GeV. The largest relative discrepancy is $9.42\times10^{-4}$ at the primary fitted parameters. This check covers a single energy.

The bin correction changes the lowest contributing energy. The automatic $\log Q$ interpolation therefore changes its knots as well. The former set was 52, 68, 91.2, 136 and 207 GeV. The revised set replaces 52 by 44 and 48 GeV. To check the selection effect separately, we also refit each mask evaluating the theory at every contributing $Q$ with `interpolate_Q=False`. This supersedes the previous hard-coded “35-Q” comparison. Both calculations retain the $\tau$ interpolation and the same nearest-energy MC map.

| Selection | Bins | Distinct $Q$ | $E-p$ with automatic knots | $E-p$ at every $Q$ | $D-p$ at every $Q$ |
|---|---:|---:|---:|---:|---:|
| Former | 215 | 31 | +0.001502 | +0.001686 | +0.003157 |
| Inclusive | 228 | 33 | +0.001336 | +0.001491 | +0.002878 |

Without energy interpolation the change due to selection is $-0.000195$, compared with $-0.000166$ using automatic knots. Thus the decrease persists under direct evaluation. For the revised sample the direct couplings are $0.113059$, $0.114550$ and $0.115937$ for $p,E,D$. The $E-p$ difference is $0.000155$ larger than on the default grid. This sensitivity is much larger than the variation seen in the quadrature check. The displayed digits allow numerical comparisons and do not indicate that level of physical precision.

As a sensitivity check on §5, we refit the four-term $E$ model directly at all 33 energies and compare with the direct $p$ and $E$ baselines. The residual goes from $+0.0014908$ to $+0.0000920$, a reduction of 93.83% in magnitude. The percentage depends on the numerical treatment even within this generator.

## 7. Interpretation and reproduction

In both restricted windows, with this generator, sample and fitting prescription, the free leading moment leaves a positive residual in the fitted central value of $\alpha_s(m_Z)$. Its size is comparable to the local single-fit errors. The sign and size of a physical scheme dependence cannot be inferred from these fits alone. A finite-window contribution beyond a pure leading shift is one possible explanation. Migration bias, finite MC statistics, shape assumptions and perturbative or numerical approximations can also affect the result. The fits do not establish a failure of leading-power universality or a unique source of contamination.

The main outstanding test is a paired fit of independently unfolded $p$ and $E$ distributions with their joint covariance. Other hadronization models, simultaneous theory and migration uncertainty studies, and an analytic treatment of mass-dependent corrections would help distinguish the explanations. No precision extraction of the coupling is claimed.

From this folder, the following commands count the bins independently, refit the primary sample, verify the archived results, and regenerate all fits and checks from the supplied inputs, respectively.

```bash
python3 selection_audit.py --counts
bash reproduce.sh --primary
bash reproduce.sh --check
bash reproduce.sh
```

See [README.md](README.md) for dependencies and the optional event-generation command. The [full tables](tables.md) are generated from [fit results](data/fit_results.json), [additional checks](data/extra_checks.json), [before/after refits](data/review_checks.json) and [the selection audit](data/bin_selection.json).

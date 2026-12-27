# PC-005746 (partial) — Run 2 limits on $\lambda'_{211}$ for a simplified slepton doublet

**Scope.** We vary one $LQD^c$ coupling and compare predicted rates with published 13 TeV search limits. The main contours **impose equal physical masses** for the muon sneutrino and left smuon. All metastable and detector-stable charged-track estimates belong to this simplified model only. The MSSM generally splits the doublet, allowing a fast weak decay of the smuon. Section 4.3 tests the displaced-dijet reach separately in that situation.

**Main finding.** At a sneutrino proper decay length of 30 mm, the CMS displaced-dijet rate crossing is about **1.04 TeV** both for the degenerate model and for a representative few-GeV splitting with prompt conversion, *if* the signal efficiencies equal the CMS benchmark efficiency. The individual crossings are 1042.4 and 1040.8 GeV. A 10% efficiency loss for converted events moves the latter to 1026.9 GeV. The decimal places distinguish numerical crossings. Physical uncertainties are larger. The original 538, 640.5 and 787.6–863.9 GeV charged-track estimates do **not** transfer to this split example.

[Main tables](data/rpv_lambda211_results.json) · [Conversion and 30 mm checks](data/conversion_30mm.json)

## 1. Spectrum, coupling and competing decays

### 1.1 Simplified benchmark

Write $N=\tilde\nu_\mu$, $C^-=\tilde\mu^-_L$, $m=m_N$, $M=m_C$ and $\lambda=|\lambda'_{211}|$. We use the down-quark mass basis and the charged-lepton mass basis, with the up component of $Q_1$ equal to $\sum_{k=u,c,t} V^*_{kd} u_{kL}$. The only RPV superpotential term is

$$
W_{\rm RPV}=\lambda'_{211} L_2 Q_1 D_1^c .
$$

Its scalar–quark interactions are proportional to $\lambda'_{211}(N\bar d_R d_L-C^-\sum_k V_{kd}^*\bar d_R u_{kL})+\mathrm{h.c.}$ We neglect left–right and intergenerational slepton mixing, sneutrino–antisneutrino splitting and other sources of RPV. All other superpartners, including neutralinos and charginos, are decoupled.

The main scan sets $\Delta=M-m=0$ **at the pole-mass level**, including any radiative contributions. This is an input to a simplified model. It closes the weak transition between the two states. For $\lambda>0$, the retained decays are then $N\to d\bar d$, $C^-\to d\bar u,d\bar c$ and their charge conjugates. The summed charged dijet branching fraction is unity in this restricted decay model for $\lambda>0$. At $\lambda=0$ both states are stable and branching fractions are undefined. We neglect light-quark masses and the small top channel proportional to $|V_{td}|^2$. The charged RPV flavor fractions are proportional to $|V_{ud}|^2$ and $|V_{cd}|^2$ (normalized to 0.9510 and 0.0490 for $|V_{ud}|=0.97373$, $|V_{cd}|=0.221$). We use CKM unitarity for the inclusive light-quark decay width and the individual CKM inputs for production.

For a scalar of mass $x$, the common **RPV partial width** used here, including the [one-loop QCD correction for a color-singlet scalar current with massless quarks, Djouadi Eq. (2.11)](https://arxiv.org/pdf/hep-ph/0503172#page=75), is

$$
\Gamma_{jj}(x,\lambda)=\frac{3\lambda^2 x}{16\pi}
    \left[1+\frac{17}{3}\frac{\alpha_s(x)}{\pi}\right],
\qquad c\tau_N=\frac{\hbar c}{\Gamma_{jj}(m,\lambda)},\quad
\hbar c=1.973269804\times10^{-13}\ {\rm GeV\,mm}.
$$

We take $\lambda$ in the $\overline{\rm MS}$ convention at the parent mass, neglecting its running over the small $M-m$ in the split check. At $m=1$ TeV, $\alpha_s=0.08776$ from `NNPDF31_lo_as_0118`. For $\lambda=0.1$ the tree and corrected widths are 0.5968 and 0.6913 GeV. For $\lambda=10^{-8}$ the neutral proper length is 28.54 mm.

### 1.2 Why the charged lifetime is different in the MSSM

At tree level, neglecting $m_\mu^2$ and mixing, the MSSM gives

$$
M^2-m^2=-m_W^2\cos 2\beta,\qquad
\cos 2\beta=\frac{1-\tan^2\beta}{1+\tan^2\beta}.
$$

See [Martin, Eq. (8.4.16)](https://arxiv.org/pdf/hep-ph/9709356#page=108) and [Katz and Tweedie, Eq. (1) and Fig. 1](https://arxiv.org/pdf/1003.5664#page=6). Thus $C$ is heavier for $\tan\beta>1$ at this order. One must use the **total physical gap**, including electroweak loop shifts, when evaluating decays. Even a vanishing tree-level splitting would not by itself ensure equal pole masses.

For a positive gap the allowed $C^-\to N W^{-*}\to N+\text{soft SM particles}$ channels include $e^-\bar\nu_e$, $\mu^-\bar\nu_\mu$, $\pi^-$ and other hadronic states as their thresholds open. A heavy neutralino alone does not prevent this conversion. Let $\Gamma_W$ denote the inclusive **conversion** width. For $\Gamma_C>0$ the charged lifetime and branching fractions follow from

$$
\Gamma_C = \Gamma_{jj}(M,\lambda)+\Gamma_W(\Delta),\qquad
c\tau_C = \frac{\hbar c}{\Gamma_C},
$$

$$
\mathcal{B}(C\to jj) = \frac{\Gamma_{jj}(M,\lambda)}{\Gamma_C},\qquad
B\equiv\mathcal{B}(C\to N+\text{soft}) = \frac{\Gamma_W}{\Gamma_C}.
$$

As $\lambda$ decreases, a nonzero $\Gamma_W$ caps the charged lifetime while $c\tau_N$ keeps growing. The sensitivity to splittings of order 0.1 GeV depends on the target lifetime and on hadronic thresholds. We impose no fixed threshold on $\Delta$ beyond the decay kinematics.

### 1.3 A quantitative test of fast conversion

For this check only, we prescribe $M^2-m^2=(99/101)m_W^2$ with $m_W=80.377$ GeV. This uses the tree result at $\tan\beta=10$ as an illustrative input for the physical splitting. We have not computed a loop-corrected MSSM spectrum.

A single partial width suffices to test the hierarchy without modeling hadronic $W^*$ decays. The doublet scalar vertex is $g(p_C+p_N)_\mu/\sqrt{2}$. With the leptonic vertex $g\gamma_\mu P_L/\sqrt{2}$, the coefficient of $(p_C+p_N)_\mu\bar u_e\gamma^\mu(1-\gamma_5)v_\nu$ is $\sqrt{2}G_F/(1-q^2/m_W^2)$, where $q=p_C-p_N$. Integrating the spin-summed product of the massless lepton currents over two-body phase space gives $(q_\mu q_\nu-q^2g_{\mu\nu})/(3\pi)$. Hence, for the several-GeV gaps tested here,

$$
\Gamma_e=\frac{G_F^2}{48\pi^3 M^3}
\int_0^{\Delta^2}
\frac{\left\{[(M+m)^2-q^2][\Delta^2-q^2]\right\}^{3/2}}
     {(1-q^2/m_W^2)^2}\,dq^2
\simeq \frac{G_F^2\Delta^5}{15\pi^3}.
$$

The last form is the small-gap limit with $m_e\ll\Delta\ll M,m_W$. The code uses the integral with $G_F=1.1663788\times10^{-5}\ {\rm GeV}^{-2}$, neglects $m_e$, and keeps recoil and the off-shell propagator. Within these approximations $\Gamma_W\ge\Gamma_e$, so

$$
B\ge B_{\min}=\frac{\Gamma_e}{\Gamma_e+\Gamma_{jj}(M,\lambda)},\qquad
c\tau_C\le\frac{\hbar c}{\Gamma_e+\Gamma_{jj}(M,\lambda)}.
$$

For scale, equating just the leading electron term to $\hbar/(30\ {\rm ns})$ gives $\Delta\simeq0.150$ GeV. Muonic and hadronic channels can shorten the lifetime further. We use this only to illustrate sensitivity to small changes in the pole splitting.

At **fixed $M=538$ GeV**, the coupling giving 30 ns in the degenerate model has $\Gamma_{jj}=2.19\times10^{-17}$ GeV. The split example has $\Delta=5.92$ GeV and $\Gamma_e=2.09\times10^{-9}$ GeV. The charged proper length shrinks from 8.99 m to at most about $9.42\times10^{-5}$ mm, with direct dijet fraction at most about $1.05\times10^{-8}$. Even setting $\lambda=0$, the corresponding length ceilings for $M=640.5,787.6,863.9$ GeV are about $0.226,0.638,1.015\ \mu{\rm m}$ respectively. These estimates explain why the charged-track comparisons in Section 4.4 are restricted to the imposed degeneracy.

## 2. Production and search inputs

### 2.1 Parton-level rates

For resonant production at $\sqrt{s}=13$ TeV define

$$
{\cal L}_{ab}=\int_{-Y}^Y [f_a(x_1) f_b(x_2)+ f_b(x_1) f_a(x_2)]\,dy,
\quad x_{1,2}=\frac m{\sqrt{s}} e^{\pm y},\quad Y=\ln(\sqrt{s}/m).
$$

In the equal-mass benchmark the narrow-width LO rates, with $F=\pi\lambda^2/(12s)$, are

$$
\sigma(N)+\sigma(N^*)=2F{\cal L}_{d\bar d},\quad
\sigma(C^+)=F\sum_{k=u,c}|V_{kd}|^2{\cal L}_{k\bar d},\quad
\sigma(C^-)=F\sum_{k=u,c}|V_{kd}|^2{\cal L}_{d\bar k}.
$$

We sum the unresolved rates. For massless isotropic scalar decays we weight the rapidity integrand by $A(y)=\max(0,\tanh[\min(y^*_{\rm cut},\eta_{\max}-|y|)])$, where $y^*=(y_1-y_2)/2$. We use $\mu_F=m$ and `NNPDF31_lo_as_0118`. The nominal multiplier $K_{\rm res}=1.30$ and variation 1.20–1.45 are motivated by [Choudhury, Majhi and Ravindran](https://arxiv.org/abs/hep-ph/0207247) for masses below 2 TeV at a 14 TeV LHC. Using these multipliers at 13 TeV and extending them above 2 TeV are approximations.

For Drell–Yan pair production write $NN$ for $NN^*$, $CC$ for $C^+C^-$ and $CN$ for $C^+N+C^-N^*$. For masses $m_1,m_2$ the scalar pair factor above threshold is

$$
b^3=\left[\left(1-\frac{(m_1+m_2)^2}{\hat s}\right)
           \left(1-\frac{(m_1-m_2)^2}{\hat s}\right)\right]^{3/2}.
$$

The code convolves the following partonic rates with both beam orderings and sums over quark flavors.

$$
\hat\sigma_{q\bar q\to SS^*}=
\frac{\pi\alpha^2 b^3}{18\hat s}
\sum_{h=L,R}\left|Q_q Q_S+
\frac{g_{hq}g_S}{s_W^2 c_W^2}
\frac{\hat s}{\hat s-M_Z^2+iM_Z\Gamma_Z}\right|^2,
$$

$$
\hat\sigma_{u_i\bar d_j\to C^+N}=
\frac{\pi\alpha^2 b^3 |V_{ij}|^2}{72\hat s\,s_W^4}
\frac{\hat s^2}{(\hat s-m_W^2)^2+m_W^2\Gamma_{W,\rm boson}^2}.
$$

Here $g=I_3-Qs_W^2$ for each chirality or scalar. We use $\alpha=1/127.95$, $s_W^2=0.23121$, $M_Z=91.1876$ GeV, $\Gamma_Z=2.4952$ GeV and $\Gamma_{W,\rm boson}=2.085$ GeV. The charged-current sum includes $ud,us,cd,cs,cb$ and conjugates. The nominal prescription is LO matrix elements, `NNPDF31_nlo_as_0118`, $\mu_F=(m_1+m_2)/2$ and the empirical multiplier in Section 3. For both production modes the reader interpolates member-0 $xf$ bilinearly in $\ln x,\ln Q$ and clips negative values to zero.

### 2.2 Published inputs

We compare each predicted rate with the relevant observed 95% upper limit. ATLAS TLA quotes credibility levels. The other searches quote confidence levels. The curves are shown together without multiplying likelihoods, combining overlapping data sets statistically, or claiming new experimental coverage.

| Search | Published input | Use |
|---|---|---|
| ATLAS trigger-level dijets | [1804.03496, Fig. 6](https://arxiv.org/pdf/1804.03496#page=9), 3.6 / 29.3 fb$^{-1}$ | Resolution-width Gaussian $\sigma {\cal B} A$, $y^*_{\rm cut}=0.3$ through 700 GeV, 0.6 above |
| CMS dijets | [1806.00843, Tables 1–2](https://arxiv.org/pdf/1806.00843#page=17), 27 / 36 fb$^{-1}$ | Narrow $qq$, $y^*_{\rm cut}=0.65$ |
| CMS dijets | [1911.03947, Fig. 6 upper left](https://arxiv.org/pdf/1911.03947#page=15), 137 fb$^{-1}$ | Narrow $qq$, $y^*_{\rm cut}=0.55$ |
| CMS paired dijets | [2206.09997, Fig. 12](https://arxiv.org/pdf/2206.09997#page=19), 138 fb$^{-1}$ | Nonresonant four-jet rate comparison |
| CMS displaced dijets | [2012.01581, Fig. 7](https://arxiv.org/pdf/2012.01581#page=21), 132 fb$^{-1}$ | Neutral scalar $Z^*\to XX$, each $X\to q\bar q$ |
| ATLAS heavy charged particles | [2502.06694, Fig. 13a](https://arxiv.org/pdf/2502.06694#page=29), 140 fb$^{-1}$ | Di-track stau lifetime contour |
| CMS heavy charged particles | [2410.09164, Fig. 6 right and Table 3](https://arxiv.org/pdf/2410.09164#page=15), 101 fb$^{-1}$ | Stable stau production, ionization and mass methods |

`extract_limits.py` reads vector paths calibrated to the PDF axes and the printed CMS dijet tables. [The input file](data/extracted_limits.json) retains the curve vertices. The two CMS displaced-dijet panels agree to within 0.024% at 11 common points tested. A separate calibration of the [standalone CMS figures](https://cms-results.web.cern.ch/cms-results/public-results/publications/EXO-19-021/index.html#Figure_007) reproduces the cross sections at the vertices of the 1 TeV and 30 mm observed curves within 0.002%. These checks concern digitization alone.

## 3. Normalization and transfer checks

* The ratio of the CMS $L+R$ stau theory curve to the calculated $L+R$ rate with NLO PDFs has median $K_{\rm DY}=1.077319$ and range 1.067–1.100 at eight digitized vertices (the last is at the frame edge). We transfer this calibration to $NN$, $CC$ and $CN$ and extrapolate it above the calibration masses. This supplies an approximate normalization. We do not compute NLO+NLL corrections for each channel.
* For stable staus the ionization-method crossings for $R,L,L+R$ are 522.4, 640.5 and 690.7 GeV, compared with CMS Table 3 values of 520, 640 and 690 GeV. The mass-method crossings are 517.7, 605.4 and 636.7 GeV versus 510, 610 and 640 GeV. This checks the rate prescription against the source model. The calibration uses the same paper.
* The CMS four-jet stop reference curves cross near the published 500–520 and 580–770 GeV intervals. The 2.5 GeV scan returns 500–522.5 and 582.5–760 GeV, using the first failing grid point as each upper endpoint. The ATLAS 10 ns stau contour reads 564 GeV versus the rounded 560 GeV quoted in the paper.
* To test the role of boosts, the code integrates the LO scalar distribution $3(1-\cos^2\theta^*)/4$. At fixed $p_T$ let $S(r)=\exp[-rm/(p_T c\tau)]$. The probability of at least one decay in a sample radial window of 1–500 mm is $\langle 1-[1-S(1)+S(500)]^2\rangle$ for the equal-mass pair. The two particles have equal $p_T$ at this order. For $m=300,500,700,1000$ GeV, the $CC$ and $CN$ probabilities differ from an LO $Z^*$ neutral-scalar reference by less than 1% at the two tested lengths 30 mm and 3 m. This geometric diagnostic does not implement the CMS trigger, jet or vertex selections.

## 4. Rates and inferred boundaries

![Run 2 rate comparisons for prompt resonances, displaced jets, charged tracks and prompt weak conversion](exclusion_lambda211.png)

**Reading the figure.** Panels A–C impose equal pole masses. In A the predicted rate exceeds the search limit above each curve within the narrow-width approximation. In B the shaded regions show where it exceeds the displaced-dijet limit within the scanned lifetime range. C displays a rate rescaling and survival projections. D compares the 30 mm crossings with and without weak conversion. The curves represent individual searches.

### 4.1 Prompt resonant dijets in the equal-mass model

At fixed $m$ divide the published limit on $\sigma{\cal B}A$ by the predicted accepted rate at $\lambda=1$ and take the square root. The unit-coupling rate here is a coefficient of $\lambda^2$ in the narrow-width approximation. The nominal boundary values on the original mass grid are

| Search | Grid span (GeV) | $\lambda$ at $K_{\rm res}=1.30$ | $\lambda$ at LO |
|---|---:|---:|---:|
| ATLAS TLA | 451–1800 | 0.026–0.084 | 0.030–0.096 |
| CMS 1806.00843 | 600–4000 | 0.072–0.368 | 0.082–0.419 |
| CMS 1911.03947 | 1800–4000 | 0.099–0.424 | 0.113–0.484 |

The ranges give minima and maxima across sampled masses. Larger couplings give larger predicted signals within the narrow-resonance approximation. At 1 TeV and $\lambda=0.1$ the LO total is 1.4890 pb, with angular acceptance 0.4991 for $y^*_{\rm cut}=0.55$. The code uses $\eta_{\max}=2.5$ throughout, a tighter cut than the ATLAS value of 2.8. It substitutes the resonance mass for the Gaussian peak and omits radiation tails, detector smearing and interference. These are rate estimates. For the two main scans the largest nominal $\Gamma_{jj}/m$ at a crossing is 0.01223. We do not extrapolate the exclusions to arbitrarily broad resonances.

The $K_{\rm res}$ variation changes the coupling by $-5.31\%$ to $+4.08\%$. For ATLAS TLA and CMS 1911.03947 respectively, the largest absolute changes on replacing the central grid by `CT14lo` are 9.9% and 7.1%, by `NNPDF31_nlo_as_0118` are 9.3% and 17.8%, and on varying $\mu_F$ by a factor of two are 3.75% and 5.44%. These variations are diagnostics, with no statistical combination.

### 4.2 Gap between prompt and displaced coverage

The comparisons leave a gap from roughly $10^{-7}$ to the mass-dependent resonant reach (about 0.03 at best on this grid). The precise onset of displacement is mass dependent. For example, $\lambda=10^{-7}$ gives $c\tau_N=0.285$ mm at 1 TeV. The resonant rate falls as $\lambda^2$. The ratio of the predicted electroweak pair rate to the CMS four-jet $\sigma{\cal B}A$ limit, even taking $\mathcal{B}A=1$, is 0.047, 0.108, 0.0091 and 0.0128 at 500, 700, 1000 and 1500 GeV respectively. This checks for sensitivity in the searches considered here. It establishes no allowed region against other searches.

### 4.3 Displaced dijets before and after conversion

**Reference.** [CMS 2012.01581, Secs. 3–5, Table 4 and Fig. 7](https://arxiv.org/pdf/2012.01581) uses neutral scalar pairs, each decaying to one of $u,d,s,c,b$ with equal probabilities for the five quark–antiquark pairs. We assume the same event efficiency for $NN$ with only $d\bar d$ decays. Even this neutral-only transfer has a flavor and modeling uncertainty. In the degenerate full-doublet estimate we also transfer the efficiency to *direct* $C\to jj$ decays. A reconstructed charged parent could affect the primary-vertex energy fraction $\zeta<0.20$ or the prompt-track counts. We assign no guaranteed sign to these effects.

**Coupling contour for the imposed degeneracy.** Compare $\sigma_{NN}+\sigma_{CN}+\sigma_{CC}$ with the observed upper limit $L$ and convert the lifetime endpoints with Section 1.1. The mass plot (right panel of Fig. 7) gives only four proper lengths, $3,30,300,3000$ mm. The lifetime plot (left panel) supplies substantially more detail at 300 and 1000 GeV. We use both as follows.

1. At each of the four lengths interpolate $\log L$ linearly in mass on the right panel. These values fix the four anchors.
2. For $300\le m\le1000$ GeV, interpolate the two left-panel $\log L$ curves linearly in $\log c\tau$ and blend them linearly in $\log m$. Add the difference between each anchor and this blended curve in $\log L$, interpolating the differences linearly in $\log c\tau$ and holding the nearest difference fixed outside the anchors. This preserves the measured lifetime dependence at 300 and 1000 GeV up to digitization mismatch. Only the four anchors are used for the 200, 250 and 1100 GeV rows.
3. Solve for the endpoints on the resulting piecewise log-linear curve. Mark a domain edge separately from an observed crossing. The figure shades the interval between sampled boundaries from 300 to 1000 GeV, with separate diamonds for the 30 mm crossings.

| $m$ (GeV) | Sampled $c\tau$ window (mm) | Corresponding $\lambda$ window |
|---:|---:|---:|
| 300 | $1^*$–$10{,}000^*$ | $9.66\times10^{-10}$–$9.66\times10^{-8}$ |
| 500 | $1^*$–6340 | $9.44\times10^{-10}$–$7.51\times10^{-8}$ |
| 1000 | 3.62–122 | $4.83\times10^{-9}$–$2.81\times10^{-8}$ |

A star marks a scan edge. At 1000 GeV the four-slice interpolation alone gave 5.98–81.1 mm. The more detailed lifetime curve gives 3.62–122 mm even before matching the two panels. Away from the published curves the shape is less certain. For example, at 500 GeV using the left-panel interpolation alone above 3000 mm gives 5.49 m in place of 6.34 m. The two checks are recorded alongside the nominal contours. Neither interpolation choice changes the 30 mm test below, which uses the right panel directly.

**Conversion check at fixed $c\tau_N=30$ mm.** Here the mass is always $m_N$, including when $C$ is heavier. We use the *right panel* at 30 mm directly, interpolating $\ln L$ linearly in mass. In the split example at $m_N=1042$ GeV we obtain

| Quantity | Estimate |
|---|---:|
| $M-m$ and $\lambda$ | 3.034 GeV and $9.56\times10^{-9}$ |
| $\Gamma_{jj}(M,\lambda)$ and $\Gamma_e$ | $6.60\times10^{-15}$ and $7.50\times10^{-11}$ GeV |
| $B_{\min}$ and upper estimate of $c\tau_C$ | 0.999912 and $2.63\ \mu{\rm m}$ |
| $\sigma_{NN}$, $\sigma_{CN}$, $\sigma_{CC}$ with split masses | 0.006799, 0.028148, 0.007520 fb |

In this example conversion is effectively prompt on the scale of the neutral decay. Even using $p_T\le\sqrt{s}/2$, its mean transverse flight $(p_T/M)c\tau_C$ is at most about $0.0164$ mm here. In its rest frame the daughter momentum is bounded by $(M^2-m^2)/(2M)=3.03$ GeV, about 0.003 of the sneutrino mass. To leading order in this small recoil the daughter inherits the parent velocity. All three production channels can therefore yield **two sneutrinos decaying to displaced dijets**, accompanied by soft particles for each conversion. Using the short charged lifetime for the later neutral decay, or multiplying the displaced signal by the small *direct* charged dijet fraction, would miss these events.

A [geometric check](conversion_geometry.md) includes the finite charged flight and allows the full recoil range. Conditional on conversion, the LO probability of at least one neutral decay at transverse radius 1–500 mm lies between 0.9966 and 0.9968 for $CN$ and $CC$, compared with 0.99669 for $NN$. These numbers test decay positions only. We apply no extra geometric factor to the CMS limit.

Let $\eta$ be the **event** efficiency relative to CMS for events with one or two conversions, taking the same ratio for both here. Keeping only events with two final sneutrinos gives

$$
\sigma_{\rm eff}=\sigma_{NN}+\eta\left[B\,\sigma_{CN}+B^2\sigma_{CC}\right].
$$

The single and double powers are branching probabilities. We use $B_{\min}$ at each mass and recompute the rates with the actual pair thresholds and $b^3$ from Section 2.1. Extra prompt particles could enter the jets, influence track counts, or change the trigger efficiency. The following $\eta$ choices illustrate dependence on this unknown response.

| Production and efficiency assumption | Crossing in $m_N$ (GeV) |
|---|---:|
| Exact degeneracy, all direct dijets at CMS efficiency | 1042.4 |
| Split, prompt conversion, $\eta=1$, $B=B_{\min}$ | 1040.8 |
| Split, prompt conversion, $\eta=1$, $B=1$ | 1040.9 |
| Split, prompt conversion, $\eta=0.9$, $B=B_{\min}$ | 1026.9 |
| Split, prompt conversion, $\eta=0.5$, $B=B_{\min}$ | 955.0 |
| Direct $NN$ only at CMS efficiency, either spectrum | 768.1 |

**Does the 1042 GeV point survive conversion?** At that mass, the degenerate sum is **0.04289 fb**. The split sum at $\eta=1$ is **0.04246 fb**, just below the **0.04277 fb** limit. Even for $B=1$ it is only 0.04247 fb. At 1040 GeV the split sum is 0.04301 fb versus 0.04278 fb. The approximate 1.04 TeV reach persists for fast conversion with comparable efficiency. The specific 1042 GeV point falls short under the nominal split assumptions.

The comparison is sensitive to small changes. At 1042 GeV with $B_{\min}$, equality requires $\eta=(L-\sigma_{NN})/(B\sigma_{CN}+B^2\sigma_{CC})\simeq1.009$. A relative efficiency may exceed one. Alternatively, at $\eta=1$ a **0.73%** increase in the common production normalization would suffice, moving $K_{\rm DY}$ from 1.0773 to 1.0852. Both lie inside the range of ratios in Section 3. That range illustrates sensitivity and has no statistical interpretation.

The neutral-only value of 750 GeV in the original scan was its last passing grid point. A finer interpolation brackets that crossing between 768 and 769 GeV. All comparisons retain the stated CMS efficiency assumption for direct $NN$.

[`conversion_check.py`](conversion_check.py) records signed brackets, widths and rates in [`data/conversion_30mm.json`](data/conversion_30mm.json). If the charged flight is appreciable or a substantial fraction of events have one direct charged dijet, the spatial distribution and the selection efficiencies of the mixed topologies require a separate treatment. We make no cross-lifetime claim for such a split spectrum.

### 4.4 Metastable and detector-stable charged tracks — imposed degeneracy only

**Every number in this section is conditional on the exactly degenerate simplified model of Section 1.1. None is a charged-particle mass limit on the MSSM in general.** We use $c\tau_C=\hbar c/\Gamma_{jj}(M,\lambda)$ only because conversion is closed by construction. Section 1.3 quantifies the failure of this assignment for the split example.

* **ATLAS di-track.** At a given lifetime we find the charged mass at which $\sigma_{CC}$ equals the sum of left- and right-stau pair rates at the published stau contour. Only $CC$ gives two charged tracks. This gives approximately 371 GeV at 3 ns, 524 GeV at 10 ns, **538 GeV at 30 ns** ($\lambda\simeq7.65\times10^{-10}$), and about 421 GeV on the long-lifetime plateau. This rate rescaling assumes unchanged efficiency across the shift in mass and decay mode. The [ATLAS model and trigger, Secs. 3, 5.2 and 6.2](https://arxiv.org/pdf/2502.06694) involve $\tilde\tau\to\tau\tilde G$ and missing transverse momentum. Dijet decays can change that efficiency. No efficiency correction for this difference is available in the rate calculation.
* **CMS stable limit.** Taking the left-stau track response gives **640.5 GeV** for $CC$ alone by ionization (605.4 GeV by the mass method). For the single-track analysis the effective stable rate is $\sigma_{CC}+\rho\,\sigma_{CN}$, with $\rho=\epsilon_{CN}/\epsilon_{CC}$. The assumed ratios 0.5, 0.75 and 1 give 787.6, 829.9 and 863.9 GeV by ionization. The mass-method variation spans 874.3–951.0 GeV. The **787.6–863.9 GeV** span is an efficiency scenario range. CMS did not measure $\rho$ for this model. The stable comparison is an asymptote, with no sharp finite-$c\tau$ onset.
* **Illustrative CMS finite-lifetime projection.** Use $\sigma_{CC}\langle S(R)^2\rangle_{CC}+0.5\,\sigma_{CN}\langle S(R)\rangle_{CN}$, deliberately requiring both charged tracks to survive for the pair term. Compare with the stable ionization limit. At 500 GeV the first passing proper lengths on the 40-point logarithmic grid are 3.51 m and 0.74 m for $R=5$ and 1.1 m, respectively. At 700 GeV they are 13.7 and 3.51 m. This is a survival test only. The tracker and muon-trigger efficiencies do not reduce to radial cuts.

### 4.5 Indirect comparison

The historical single-coupling $R_\pi$ constraint from [Barbier et al., Eq. (6.19)](https://arxiv.org/pdf/hep-ph/0406039#page=102) scales as $0.059\,m_{\tilde d_R}/(100\ {\rm GeV})$ at $2\sigma$. This gives 0.59 and 1.18 for illustrative 1 and 2 TeV squarks. The comparison concerns a squark-exchange assumption independent of the doublet mass. The auxiliary low-energy numbers in the main data file do not enter the collider contours.

## 5. Numerical checks

The main rate file contains the original Gauss–Legendre convergence sequences. Selected LO checks use `NNPDF31_lo_as_0118`.

| Test | Coarser | Nominal | Finer |
|---|---:|---:|---:|
| $\sigma_{\rm res}$ (pb), 1 TeV, $\lambda=0.1$, $n_y=64,128,256$ | 1.489056 | 1.488967 | 1.488959 |
| $\sigma_{CC}$ (pb), 500 GeV | 0.000510443 | 0.000510446 | 0.000510445 |
| $\sigma_{CN}$ (pb), 500 GeV | 0.001781345 | 0.001781355 | 0.001781352 |
| $\langle S(1.1\ {\rm m})^2\rangle_{CC}$, 500 GeV, $c\tau=3$ m | 0.437182 | 0.437165 | 0.437166 |
| Split $\sigma_{\rm eff}$ (fb), 1042 GeV, $c\tau_N=30$ mm, $\eta=1$, $B_{\min}$ | 0.04246200 | 0.04246255 | 0.04246270 |

The pair-rate settings $(n_{\hat s},n_y)$ are $(64,40),(96,64),(160,96)$. Survival uses $(n_{\hat s},n_y,n_{\cos\theta})=(32,20,12),(64,40,24),(96,56,36)$. The split row uses the calibrated NLO-PDF prescription. The electron integral agrees at 12, 24 and 48 points to the digits shown in Section 4.3. Numerical refinement is small compared with transferring the production normalization and detector efficiencies.

[`verify.py`](verify.py) checks the revised rates independently of both scan scripts. It integrates the massless lepton tensor over the electron angle and $q^2$, reads the high-scale grid separately, and integrates helicity amplitudes over the $(\ln x_1,\ln x_2)$ triangle. At 1040–1043 GeV the maximum relative difference among the tested channel rates and sums is $1.92\times10^{-5}$. The independently calculated rates bracket the direct crossing in 1042–1043 GeV and the converted crossing in 1040–1041 GeV. A further check splitting the resonant integral at PDF knots and acceptance edges changes the nominal prompt coupling limits by at most $4.89\times10^{-5}$ fractionally. The script also checks the displaced intervals against the published curve vertices and a dense lifetime grid using the interpolation in Section 4.3. These numerical checks share physical inputs. Detector efficiencies remain untested.

## 6. Relation to PC-005746 and limitations

The [ATLAS study in the platform record, Table 1 and Fig. 9](https://arxiv.org/pdf/2603.15007) has a Gqq+LQD model with gluino production, a bino-like lightest neutralino and $\lambda'_{111}=\lambda'_{211}$. [Dreiner et al., Sec. 4.1 and conclusions](https://arxiv.org/pdf/2608.21033) consider pair production and prompt decays, finding limited sensitivity to direct slepton pairs. Here the states produced directly are a slepton and sneutrino, with only $\lambda'_{211}$ varied. We include single-resonant production as well as displaced and stable signatures under the assumptions above. This is a partial contribution for one lepton-number-violating operator. Other $LQD^c$ benchmarks, $LLE^c$, $U^cD^cD^c$ and basis-specified bilinear violation remain outside this result.

The largest interpretive uncertainty is transferring search efficiencies to different decays and track content. A physical MSSM scan would also require a loop-corrected spectrum, the full weak decay rate and a treatment of finite charged flights and cascades. No event-level detector simulation or combined confidence region is claimed.

## 7. Reproduction

From the directory containing this file, with Python 3, NumPy, SciPy and Matplotlib, run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 rpv_doublet_engine.py
python3 conversion_check.py
python3 plot_limits.py
python3 verify.py
```

The first script regenerates `data/rpv_lambda211_results.json`. The second regenerates `data/conversion_30mm.json` directly from the grids and experimental inputs. The third makes `exclusion_lambda211.png` from those two tables. The last script checks them. The member-0 grids are supplied in `data/grids/` as lossless gzip files with their original metadata. The algorithm also accepts unpacked grids under `RPV_GRID_DIR`.

The stored limits suffice to reproduce the rates offline. For optional re-extraction install PyMuPDF and Pillow and run the following first.

```bash
RPV_PDF_DIR=./papers python3 extract_limits.py --fetch
```

This fetches the seven papers and the two standalone CMS panels listed in [the source manifest](data/sources.json), verifies file digests, compares the curves, rewrites `data/extracted_limits.json` and saves visual overlays under `papers/overlays/`. See [data and file conventions](data/README.md) for details.

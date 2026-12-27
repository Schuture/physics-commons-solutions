# PC-009531 · Propagation and arrest of shear bands in athermal amorphous solids

## Summary of result

**What stops a formed band?** For a straight band advancing one site at a time, both ends must encounter a local margin to yield larger than the stress transferred to that end. An advance at either end can raise the loading at the other end. Section 3 turns this rule into a distribution of stopping lengths for independent thresholds and a specified nondecreasing tip stress. Section 1 gives the transfer from one pass of slip and from repeated relaxation. In the finite-drop tests of Section 2, reloading the scar can itself limit propagation.

**Most of the fall in runaway stress comes from allowing in-line jumps.** A weak site beyond a strong neighbor can yield on the seed row itself. In the fixed-stress Weibull(1.0, 1.5) experiment at $L=512$, the stress excess for a 50% probability of reaching a span $L/2$ is 0.8328 for adjacent tips (dynamic program, zero sampling error), $0.5720\pm0.0104$ for the whole row and $0.5647\pm0.0146$ for the full lattice. Thus the in-line reduction is $0.2608\pm0.0104$. The additional off-band reduction is $0.0073\pm0.0126$, unresolved at this size. It is larger at $L=128$ and $256$, respectively $0.1016\pm0.0065$ and $0.0432\pm0.0096$. Errors are one paired bootstrap standard error. Section 4 gives the full comparison and the matched trials at fixed stress excess 0.55.

**Scope.** These are partial results for periodic two-dimensional elastoplastic models. The controlled seed experiment holds the remote stress fixed and counts a span of $L/2$, which may contain gaps. The strain-controlled quasistatic simulations in Section 5 and small soft-disk samples in Section 6 probe how preparation affects localization and tip loading. They do not establish the same numerical crossings for a glass at fixed strain. The calculations condition on an existing seed and do not select between rare-region nucleation and a long-wavelength instability.

## 1. From elastic transfer to tip loading

### 1.1 A single line of unit drops

For a bare plastic stress drop $\Delta\sigma_0=2\mu\Delta\varepsilon^p$ on a periodic $L\times L$ lattice, take the nonzero Fourier modes of the shear kernel to be
$$
\widehat G_{\rm raw}(\mathbf q)=-\beta\,\frac{4q_x^2q_y^2}{(q_x^2+q_y^2)^2},
\qquad \beta=\frac{\lambda+\mu}{\lambda+2\mu}.
$$
The Picard discretization uses $q_\alpha=2\sin(\pi m_\alpha/L)$ and the continuum-Fourier version uses $q_\alpha=2\pi m_\alpha/L$. Put the zero mode equal to zero for the redistribution at fixed stress. Set $s_{\rm self}=-G_{\rm raw}(0,0)$ and $\mathcal G=G_{\rm raw}/s_{\rm self}$, so $\mathcal G(0,0)=-1$. At $\beta=1$ the self factors approach $2/\pi$ and $\pi/2-1$, respectively. The whole redistribution kernel before normalization scales with $\beta$. Under **strain control** the code also subtracts $\Delta\sigma_0/L^2$ uniformly for each event, equivalent to a bare zero mode of $-1$.

The stress-conserving part has zero row and column sums because its transform vanishes on both coordinate axes. Evenness on the axis then gives, for even $L$,
$$
\sum_{x=1}^{L/2-1}\mathcal G(x,0)+\tfrac12\mathcal G(L/2,0)=\tfrac12.
$$
This is the half-line limit of the forward transfer one site beyond a line of unit **self** drops, each site slipping once. It is distinct from the finite-segment sum and excludes the uniform strain-control term. The largest absolute row or column sum in `theory_check.json` is below $9\times10^{-16}$ for both kernels at $L=128,256,512,1024$.

For $L=512$, a Picard segment of length $4,8,16,32,64,96,128$ gives single-pass onset stresses $2.617,2.559,2.530,2.515,2.507,2.504,2.503$ in a matrix with threshold 3 (`expA_sp_L512_w1.csv`). The limiting value is $3-1/2$. For a strip of length 200 and width 11, cancellation across rows reduces the Picard transfer at the first centerline site to 0.083. The peak occurs six sites ahead, with height 0.4895 for Picard and 0.5475 for continuum-Fourier. Thus a nearest-neighbor test can miss even the maximum of the central stress profile.

### 1.2 Repeated relaxation and a Mode-II estimate

Write $\ell_b=2a$ for the band length, $w$ for its width, $\Sigma_b$ for the residual traction and $\Delta\Sigma=\Sigma-\Sigma_b$. For a cohesive band on a set $A$, the discrete comparison solves
$$
-\mathcal G_{AA}u=\Delta\Sigma\,\mathbf 1,\qquad
\Delta\sigma_i=\mathcal G_{iA}u .
$$
Here $u$ is in self-drop units. This calculation includes reloading by other sites. In the thin-band continuum approximation the axial tail of the bare kernel is $\beta/(\pi x^2)$. For a collinear periodic array with period $L$ the Westergaard field is
$$
Z(z)=\frac{\Delta\Sigma\sin(\pi z/L)}
{\sqrt{\sin^2(\pi z/L)-\sin^2(\pi a/L)}},\qquad
\Delta\sigma_{xy}=\operatorname{Re} Z-y\operatorname{Im}Z'-\Delta\Sigma.
$$
Expansion at the tip gives $K_{\rm II}=\Delta\Sigma\sqrt{\pi a_{\rm eff}}$ with $a_{\rm eff}=(L/\pi)\tan(\pi a/L)$. This singly periodic continuum solution approximates the doubly periodic lattice. For $L=1024$, $\ell_b=256$ and $r\simeq20$, discrete and continuum increments divided by $\Delta\Sigma$ are $+1.063$ and $+1.026$ straight ahead, $-0.115$ and $-0.112$ near $74^\circ$, and $+0.149$ and $+0.146$ near $126^\circ$ (Fig. 1c). The different signs matter when sites away from the line can slip.

The continuum total bare slip per unit area is $\Delta\Sigma\ln\sec(\pi a/L)/(\beta\pi)$. The discrete sum $\sum u/(s_{\rm self}L^2)$ divided by this prediction is 1.01453 for Picard and 1.02507 for continuum-Fourier at the size and length above. Under fixed strain the corresponding self-consistent estimate is $\Delta\Sigma(a)=\Delta\Sigma_0/[1+\ln\sec(\pi a/L)/(\beta\pi)]$.

A useful finite-width parametrization of the peak centerline stress is
$$
\sigma_{\rm tip}^{\max}\simeq \Sigma_b+c_w\Delta\Sigma\sqrt{a_{\rm eff}/w}.
$$
Thus $c_w=(1+\Delta\sigma_{\max}/\Delta\Sigma)\sqrt{w/a_{\rm eff}}$. At $L=512$, $\ell_b=128$, Picard, the pairs $(r_{\max},c_w)$ for $w=1,2,3,5,7$ are $(1,0.957),(1,0.928),(2,0.921),(4,0.944),(5,0.970)$ (`analysis_summary.json`, `c_w_L512`). These coefficients describe the tested geometry. The arrest calculation below uses the computed discrete transfer.

![Figure 1. Onset stresses, width factors and angular transfer.](figs/fig1_tip_mechanics.png)

## 2. Finite drops and the reloading floor

In `expA`, a scar of threshold $m_b=1$ lies in a homogeneous matrix of threshold $m_{\rm mat}$. At fixed applied stress, the most overstressed site on the scar slips and resets to $s_r=0$. The calculation checks for **first exterior yield** during relaxation. This test differs from asking how far the band subsequently advances. The peak traction on a repeatedly yielding band can be approximated using a residual level $\Sigma_b\simeq(m_b+s_r)/2$. But reaching that regime requires previously slipped sites to reload to threshold. A numerical estimate combining those constraints is
$$
\Sigma_c\simeq\max\left\{\Sigma_{\rm reload},
\ \Sigma_b+\frac{m_{\rm mat}-\Sigma_b}{c_w\sqrt{a_{\rm eff}/w}}\right\}.
$$
The large-$\ell_b$ estimate $\Sigma_{\rm reload}\simeq m_b+\alpha_r m_b/\ell_b$ is empirical and depends on the sequential update rule.

The deterministic results below use $L=1024$, $\beta=1$, Picard and $w=1$. `fd` denotes the finite-drop test and `coh` the fixed-traction solve. The last column uses a different traction ($\Sigma_b=1$) for comparison. The difference and maximum number of passes refer to $m_{\rm mat}=6$. The pass count is measured on the last **non-propagating** side visited by the 22-step bisection.

| $\ell_b$ | `fd_m6` ($m=6, m_b=1$) | `coh_m6` ($m=6, \Sigma_b=0.5$) | Diff | $p_{\max}$ | `fd_m3` ($m=3, m_b=1$) | $(\Sigma_c-1)\ell_b$ | `coh_m3` ($m=3, \Sigma_b=1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 2.3907 | 2.4466 | -0.0558 | 5 | 1.3610 | 5.78 | 1.7078 |
| 32 | 1.8970 | 1.9135 | -0.0165 | 8 | 1.1484 | 4.75 | 1.5140 |
| 64 | 1.5024 | 1.5120 | -0.0096 | 12 | 1.0695 | 4.45 | 1.3680 |
| 128 | 1.2302 | 1.2164 | +0.0138 | 19 | 1.0328 | 4.20 | 1.2605 |
| 192 | 1.0796 | 1.0806 | **-0.0009** | 25 | 1.0210 | 4.04 | 1.2111 |
| 256 | 1.0152 | 0.9964 | +0.0188 | 1 | 1.0152 | 3.89 | 1.1805 |

For $m_{\rm mat}=6$ and $\ell_b=192$, the finite-drop and cohesive onset stresses differ by about 0.09%. At length 256 the finite-drop onset stands above the cohesive estimate and coincides with the $m_{\rm mat}=3$ onset. For $m_{\rm mat}=3$, $(\Sigma_c-1)\ell_b$ ranges from 4.75 to 3.89 between lengths 32 and 256. At length 64, changing $L$ from 512 to 1024 changes this finite-drop onset from 1.06872 to 1.06948. These observations illustrate how a traction-based estimate and an apparent stress plateau can coexist in this model.

The disordered `rejuv_seed` simulations in Fig. 3b measure peak stress during strain loading. The initial balanced stress has nominal standard deviation 0.25, and the initial thresholds are 1 on the seed and Gaussian with mean 3 and standard deviation 0.05 elsewhere. For seed lengths 8 ($L=128$) and 16, 32, 64 ($L=256$), the peaks are $1.685\pm0.029$, $1.385\pm0.019$, $1.185\pm0.017$ and $1.004\pm0.011$. Their downward trend is consistent with the reloading picture. The disorder, control protocol and observable differ from `expA`.

## 3. Stopping lengths for two adjacent tips

A pre-formed, contiguous straight band starts at $\ell_0$. Let $x_i=\sigma_i^Y-\Sigma_0$ be independent intact margins with common CDF $F$, fixed throughout the trial. Let $\tau_m$ be the incremental loading at the two immediate neighbors after $m$ advances, computed for a band of length $\ell_0+m$. Suppose $\tau_m$ is nondecreasing and depends only on length. We stop at $K=L/2-\ell_0$. With $F_m=F(\tau_m)$ the one-tip probability of reaching $K$ is $\prod_{m=0}^{K-1}F_m$.

For **two tips**, a strong neighbor remains in place while the opposite end advances. Introduce its unlock index $U=\min\{m:x\leq\tau_m\}$, recording $K$ if it never unlocks before the cutoff. Then $\Pr(U=b)=F_b-F_{b-1}$ with $F_{-1}=0$ and $F_K=1$. If both ends are eligible, either advance leaves the other eligible because $\tau$ does not decrease. Advancing one and then the other reaches the same state in both orders, or both paths hit the cutoff. Repetition gives the same stopping outcome for any legal order.

The dynamic program in `exact_two_tip_dp.py` accumulates probability at each $m$ with both neighbors fresh, plus masses indexed by a blocked neighbor's $b>m$.

1. From a fresh pair, a successful first test sends mass weighted by $F_m$ to a fresh pair at $m+1$. Distribute the remaining mass to $b>m$ using the unconditional probabilities $\Pr(U=b)$ times the incoming fresh mass.
2. Combine these blocked states with blocks retained from earlier steps. Test the other, fresh tip. A fraction $1-F_m$ arrests at $m$. The fraction $F_m$ reaches $m+1$.
3. If $b=m+1<K$, take the unlocked step immediately, returning to a fresh pair at $m+2$. Later unlocks stay blocked. All mass reaching $K$ counts as runaway.

There are $O(K^2)$ arithmetic operations and $O(K)$ working storage after the elastic table is supplied. The recursion returns the unconditional arrest probabilities $p_m$ and $P_{\rm run}=1-\sum_{m<K}p_m$. For example, the mean advance among **arrests** is $\sum m p_m/(1-P_{\rm run})$. This law applies to `1d_straight`. It does not include remote jumps, correlated margins or sign-changing off-row interactions.

### 3.1 Checks on the straight rule

At $L=512$, $\ell_0=16$, $w=1$, uniform $x\in[0.5,1.5]$ and fixed $\Delta\Sigma=0.60$, the two-tip probability is 0.361 and the one-tip probability is 0.088. The straight simulation gives $0.365\pm0.015$ for 1,000 trials. The conditional mean advance is 1.995 by the recursion and 1.994 in the simulation. The cumulative distributions are shown in Fig. 4.

Across the original stress grids, the largest absolute probability discrepancies at $L=512$ are 0.0191 (uniform), 0.0092 (uniform, continuum kernel), 0.0095 and 0.0137 (positive Gaussian, standard deviations 0.3 and 0.1), and 0.0239, 0.0279 and 0.0126 (mean-one Weibull, shapes 1.5, 2 and 4). At $L=1024$ the uniform discrepancy is 0.0419 with 500 trials per point (`exact_dp_comparison.json`). The separate uniform `strain` line-rule test gives 0.0206 at $L=512$. In this last rule the transfer amplitude is reduced by $1/[1+\sum u/(s_{\rm self}L^2)]$ using the unit-load solution at each length. The reference margins are held fixed. Section 5 instead runs an explicit strain-controlled avalanche.

### 3.2 Heavy-tailed margins

For Lomax survival $(1+x/0.5)^{-\alpha}$, a typical extreme among $m$ margins scales as $m^{1/\alpha}$. Comparing with a loading that grows like $\sqrt m$ singles out $\alpha=2$ as a scaling comparison. Here are the finite-size tests for $\Delta\Sigma=0.8$, $\ell_0=16$.

| $L$ | $\alpha=1.5$ DP / Sim | $\alpha=2.0$ DP / Sim | $\alpha=2.0$ $\langle \ell_b-\ell_0\rangle_{\mathrm{arr}}$ | $\alpha=3.0$ DP / Sim |
|---:|---:|---:|---:|---:|
| 128 | 0.235 / $0.232\pm0.013$ | 0.710 / $0.697\pm0.015$ | 17.7 | 0.986 / $0.987\pm0.004$ |
| 256 | 0.070 / $0.076\pm0.008$ | 0.556 / $0.546\pm0.016$ | 32.5 | 0.980 / $0.981\pm0.004$ |
| 512 | 0.016 / $0.011\pm0.003$ | 0.436 / $0.423\pm0.016$ | 51.1 | 0.976 / $0.975\pm0.005$ |
| 1024 | 0.003 / $0.003\pm0.002$ | 0.344 / $0.325\pm0.015$ | 87.0 | 0.974 / $0.972\pm0.005$ |
| 2048 | 0.0003 / 0/500 | 0.261 / $0.254\pm0.019$ | 125.5 | 0.970 / $0.966\pm0.008$ |

The last row uses the approximation $\tau_m=0.8(0.949\sqrt{a_{\rm eff}}-1)$ in the recursion. The smaller sizes use discrete stresses. There are 1,000 simulation trials per point through 1024 and 500 at 2048. The zero at $\alpha=1.5$ means zero successes in 500 trials. The displayed errors on nonzero proportions are binomial standard errors. At $\alpha=2$, log-log fits over these five simulation sizes give slopes $-0.366$ for runaway probability and $+0.707$ for mean advance among arrests (`analysis_summary.json`). They describe the measured range. We do not infer a limiting exponent from this fit.

![Figure 2. Uniform path rules, matched Weibull crossings and the size dependence for Lomax margins.](figs/fig2_arrest_and_runaway.png)

**Figure 2.** Panel b shows the stress excess at half probability, with one bootstrap standard error for the sampled rules. The lines guide the eye between sizes. Panels a and c show probabilities with binomial standard errors. The zero count for $L=2048$, $\alpha=1.5$ is omitted on the log scale.


## 4. In-line jumps and off-band yielding

### 4.1 Three rules for the same seed

The original straight-to-2D comparison changes **two** rules at once. First a site farther along the line can yield while its nearer neighbor is intact. Then sites away from that line can yield. To measure the increments separately, use the following nested sets of eligible sites in `epm_sim.c`, experiment `expB`.

| Rule | Eligible sites |
|---|---|
| Straight, $S$ (`tip_cohesive`) | The broken interval on the seed row and the two sites just outside it. The corresponding ensemble law is `1d_straight` in Section 3. |
| Row, $R$ (`row_cohesive`) | All sites on the seed row, including sites beyond intact barriers. A jump leaves intervening sites intact until they yield. |
| Full, $F$ (`2d_cohesive`) | All $L^2$ sites, including the seed row and its immediate flanks. |

All three use periodic Picard elasticity at $\beta=1$, $w=1$, a centered seed of length 16 and **fixed stress** with $\Sigma_b=0$. The Weibull(1.0, 1.5) variable is the margin $x=\sigma^Y-\Sigma_0$, with **mean** 1, shape $k=1.5$ and scale $\lambda=1/\Gamma(1+1/k)$. Thus $\Pr(x\le t)=1-\exp[-(t/\lambda)^k]$ for $t\ge0$. At each prescribed $\Sigma_0=\Delta\Sigma$ we initialize the intact thresholds to $\Sigma_0+x_i$ and the seed thresholds to zero. Varying the load in this experiment keeps the margin distribution fixed.

At every step the eligible site with greatest excess above threshold (greater than $10^{-9}$) drops to zero stress. Its threshold becomes zero, so it can slip again. A drop $d$ at $j$ transfers $d\mathcal G_{ij}$ to site $i$. Thus a weak site farther down the row can slip even while a strong neighbor blocks the contiguous tip. The old `1d_skip` shortcut searches only 16 sites ahead and fills intervening holes. We exclude it from the decomposition.

**Runaway** means that the inclusive horizontal span of broken sites in the strip $|y-y_0|\le2$ reaches $L/2$. Here $y_0$ is the initial row, with periodic transverse distances. As in the posted code, the span uses the extreme horizontal coordinates relative to the centered seed. In $S$ and $R$ only the seed row can contribute. In $F$ the additional rows can change the stress field and contribute directly to the measured span. A remote hit can extend the span across a gap, so the event is a proxy for large advance. It does not require a connected slip path across the sample. We count a hit before $80L$ completed updates using `lb_final`. The legacy `runaway` column also flags exhaustion of this event budget. We record such cases separately and test both assignments below.

### 4.2 Matched check at the original stresses

Each rule uses the same $L^2$ random draws, in the same order, even at masked sites. No further random draws enter the avalanche. Each stress uses fresh disorder. We restart the same stream for each rule with seed 811, 301 or 812 at $L=128,256,512$ respectively, and process $0.40,0.55,0.70$ in that order. These are the first three blocks of the original full runs. Starting a new stream at 0.55 would break the pairing.

At $\Delta\Sigma=0.55$ the counts below reproduce the reviewer's row control. The $S$ column uses the **paired** adjacent-only trials. The probability increments are means of within-field differences in the binary runaway indicator, with one sample standard deviation of those differences divided by $\sqrt n$.

| $L$ | $n$ | $S$ hits | $R$ hits | $F$ hits | In-line $P_R-P_S$ | Off-band $P_F-P_R$ | Gains / losses, $R\to F$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 200 | 7 | 127 | 175 | $+0.600\pm0.035$ | $+0.240\pm0.032$ | 50 / 2 |
| 256 | 150 | 0 | 68 | 88 | $+0.453\pm0.041$ | $+0.133\pm0.032$ | 23 / 3 |
| 512 | 60 | 1 | 25 | 26 | $+0.400\pm0.064$ | $+0.017\pm0.044$ | 4 / 3 |

The respective row-only probabilities are $0.635\pm0.034$, $0.453\pm0.041$ and $0.417\pm0.064$. The full probabilities are $0.875\pm0.023$, $0.587\pm0.040$ and $0.433\pm0.064$ (binomial standard errors). The straight probabilities from the dynamic program are 0.01645, 0.00753 and 0.00575. The paired counts in column $S$ fluctuate around this law. The separate original `1d_straight` sample at $L=512$ gave 3/1,000. It used a different stream of line-only draws and does not enter the paired errors. The JSON includes Wilson intervals for the individual empirical probabilities, including the zero count.

The row control leaves holes. At the stopping test, 120 of the 127 row hits at $L=128$, 64 of 68 at $L=256$ and 21 of 25 at $L=512$ have fewer broken sites than the measured span (the CSV field `band_width_eff` is below one). These hits involved a jump over at least one intact site.

Off-row events can promote or suppress a hit. Four gains and three losses at $L=512$ leave a net increase of only one hit on this grid point. In particular, a small difference in probability does not imply similar arrest lengths. At the same stress, the **mean increase in span among arrested trials**, in lattice spacings, is as follows.

| $L$ | Adjacent only | Whole row | Full lattice |
|---:|---:|---:|---:|
| 128 | $3.9\pm0.4$ | $19.9\pm1.5$ | $32.3\pm2.7$ |
| 256 | $3.6\pm0.4$ | $20.5\pm2.4$ | $52.9\pm3.3$ |
| 512 | $4.2\pm0.7$ | $24.7\pm3.7$ | $84.7\pm10.4$ |

Each entry uses its own stopped subset and the standard error of its mean. The subsets differ, so these means are descriptive. Figure 4c shows all three rules for the same 60 fields at $L=512$. Each curve includes the runaway trials, ending at their probability at $m=L/2-16=240$.

![Figure 4. Survival probability against increase in span, including the row-only control for Weibull margins.](figs/fig4_arrest_ccdf.png)

### 4.3 Stress excess at half probability

Define $D_{50}^g(L)$ by $P_g(\Delta\Sigma,L)=1/2$ for rule $g$. Quote **reductions** in stress as
$$
D_{50}^S-D_{50}^F =
\underbrace{D_{50}^S-D_{50}^R}_{\text{allow in-line jumps}}+
\underbrace{D_{50}^R-D_{50}^F}_{\text{also allow off-band yield}}.
$$
This ordering measures the net effect of admitting off-row sites once jumps are possible. It includes interactions between the two routes. It does not identify independent mechanisms or assign a cause to every event.

The straight crossing is a numerical root of the two-tip DP using the size-specific discrete stress table. Its Monte Carlo sampling error is zero. This calculation uses the fully relaxed adjacent-tip rule. As a check, 8,192 independent `1d_straight` trials at each computed crossing give probabilities $0.5044\pm0.0055$, $0.4988\pm0.0055$ and $0.5023\pm0.0055$ at $L=128,256,512$ (one binomial standard error, `weibull_checks.json`).

The row and full estimates use a new set of paired runs independent of the original samples, with grid spacing 0.02. For $L=128,256,512$ the inclusive ranges are $0.35$–$0.61$, $0.43$–$0.65$, $0.47$–$0.65$, with 400, 300, 160 pairs per stress and initial seeds 9531128, 9531256, 9531512.

For each curve, fit nondecreasing grid probabilities by pooling adjacent violations and interpolate linearly to $1/2$ (midpoint for a plateau exactly at $1/2$). Assume local monotonicity of the **ensemble curve**, without requiring monotonic sample trajectories. The errors are one standard deviation over 20,000 paired bootstrap replicates. Within each $(L,\Delta\Sigma)$ draw $n$ pairs with replacement, equivalently multinomial counts for the four possible $(R,F)$ outcomes. Repeat the fit, crossing and subtraction on every replicate. The same replicate gives both reductions, which share $D_{50}^R$ with opposite signs. Size, grid and model uncertainty are separate from sampling error.

| $L$ | Straight $D_{50}$ (DP, SE 0) | Row-only $D_{50}$ | Full $D_{50}$ | In-line reduction | Off-band reduction |
|---:|---:|---:|---:|---:|---:|
| 128 | 0.8063 | 0.5342 ± 0.0045 | 0.4326 ± 0.0048 | 0.2722 ± 0.0045 | 0.1016 ± 0.0065 |
| 256 | 0.8271 | 0.5654 ± 0.0088 | 0.5222 ± 0.0043 | 0.2617 ± 0.0088 | 0.0432 ± 0.0096 |
| 512 | 0.8328 | 0.5720 ± 0.0104 | 0.5647 ± 0.0146 | 0.2608 ± 0.0104 | 0.0073 ± 0.0126 |

For example, at $L=512$ the row counts of 79 and 89 out of 160 at 0.57 and 0.59 bracket 80. The full counts at 0.55, 0.57 and 0.59 are 73, 84 and 81. Pooling the last two gives 82.5 per 160, so the full crossing lies between 0.55 and 0.57. Figure 2b shows all three crossings at each size.

**Uncertainty and sensitivity.** The first two numerical columns below are paired bootstrap percentile intervals for the primary estimates. To test sensitivity to interpolation, the last two give reductions and bootstrap standard errors after fitting a local logistic curve. For each size and rule ($R$ or $F$), interpolate the original three-stress data to locate a pilot crossing. Fit a binomial logit linear in stress to the seven fine-grid points nearest it. Keep that window fixed during resampling. The pilot observations do not enter the fitted probabilities. The logit uses more points near the crossing and assumes a smooth functional form.

| $L$ | In-line minus off-band, 95% interval | Off-band, 95% interval | Local logit, in-line | Local logit, off-band |
|---:|---:|---:|---:|---:|
| 128 | [0.1549, 0.1946] | [0.0872, 0.1126] | 0.2751 ± 0.0027 | 0.0979 ± 0.0037 |
| 256 | [0.1984, 0.2632] | [0.0192, 0.0551] | 0.2689 ± 0.0034 | 0.0303 ± 0.0032 |
| 512 | [0.2276, 0.2976] | [-0.0265, 0.0267] | 0.2653 ± 0.0040 | 0.0042 ± 0.0033 |

At all three sizes the in-line reduction exceeds the off-band reduction across the central 95% of the paired estimates. At $L=512$ the off-band interval includes zero. The data there are compatible with either sign of the net shift. Changing the fit alters the point estimates, most visibly for the off-band term at $L=256$, but preserves the ordering. The printed digits facilitate replication. The sampling errors exclude systematic uncertainty in the shape of the curve between grid points.

No matched trial on the original grid exhausted the event limit. On the fine grid this occurred in 2 of 5,600, 15 of 3,600 and 14 of 1,600 full trials at $L=128,256,512$, respectively, and in no row trial. If all capped trials are counted as hits, the full crossing changes by $0$, $-0.00033$ and $-0.00140$, respectively. The off-band reductions increase by the same magnitudes. These are sensitivity shifts on the same samples. The analysis excludes capped trials from means conditional on arrest.

These are finite-size estimates of a crossing. The probability increments at other stresses can differ in relative size. At $L=128$ and $\Delta\Sigma=0.40$, for example, there were 0, 23 and 73 hits out of 200 in the adjacent, row and full trials.

![Figure 5. Fine-grid probabilities and paired full-minus-row differences.](figs/fig5_weibull_controls.png)

**Figure 5.** Above, points give the measured probabilities. The solid curves connect the pooled estimates. Green and orange verticals mark the row and full crossings. The dashed blue line shows the straight calculation over the same stress range. Below, the paired differences use the raw outcomes at each stress. Open diamonds show the original samples at excess 0.55. Error bars denote one standard error.

### 4.4 Activity counts and comparison cases

The expected number of soft sites at least two rows away exposed by the relaxed **initial seed alone** is
$$
\mathcal N_{\rm off}=\sum_{|y-y_0|\ge 2} F_x\!\left(\max(0,\Delta\Sigma\,\phi(x,y;\ell_0))\right),
$$
where $F_x$ is the margin CDF and $\phi$ the unit-load transfer of the discrete seed solve in Section 1. The simulation counter `n_offband` counts distinct newly broken sites at those distances during the avalanche. It omits the immediate flanks, which are eligible in $F$. Neither count measures a probability difference between masks.

At $L=256$ the Weibull predictions are 5.76, 9.28 and 13.31 for $\Delta\Sigma=0.40,0.55,0.70$. The full-run means are 11.44, 28.08 and 15.99 (`analysis_summary.json`, `off_row_activity`). At 0.55 the observed means at $L=128$ and 512 are 10.42 and 50.95, even though the net probability increment in Section 4.2 is smaller at 512. The count alone cannot explain the straight-to-full change.

For comparison, the predicted and observed counts at $L=256$ are both zero at uniform margins $[0.5,1.5]$ and excess 0.60. At $L=512$ and the same excess the original straight, skip and full probabilities are $0.365\pm0.015$, $0.678\pm0.015$ and $0.663\pm0.053$. The skip shortcut gives an informative comparison here, but the two simulations use different update rules. In the original width-three uniform seed test at $L=256$, the respective runaway counts at excesses 0.70, 0.85 and 1.00 are 14, 76 and 100 out of 100. For excesses 0.70 through 1.15 the mean ratio of broken sites to span on runaway trials is 1.248–1.254, close to $(16\times3+112)/128=1.25$ for a single-row extension. This average alone does not specify the sequence of broken sites.


## 5. Unconstrained strain-controlled AQS

In `expC` we add strain until a site reaches threshold, relax the avalanche at fixed strain with the uniform stress reduction of Section 1, then repeat. The path can change direction. For `g005` and `g020`, the initial balanced stress has nominal standard deviation 0.05 and 0.20 respectively, with matrix threshold 1. A seed, when present, has threshold 0.45. In `wb025` and `wb050` it is the initial **absolute** yield threshold that is Weibull distributed, with mean 1 and standard deviation 0.25 or 0.50. These are different ensembles from the prescribed **margins** in Section 4.

An event's longitudinal direction is the axis of larger mean squared displacement of the active sites from the first site, using periodic offsets. The off-band fraction counts distinct active sites more than one lattice spacing from the modal row or column, divided by the active-site count. Probe the two sites just beyond the extrema of the three-line central strip, along its modal line. $x_{\rm tip}$ is the mean pre-event margin there and $\Delta\sigma_{\rm tip}$ the mean stress increment during the event. The bulk estimate samples sites inactive during that event at a fixed stride of $L^2/1024$ in the flattened lattice. This deterministic subsample need not represent the whole bulk. `expC` uses a separate spanning criterion $\ell_b\ge L-2$.

| Config | $n_s$ | $\Sigma_{\mathrm{peak}}$ | $\Sigma_{\mathrm{ss}}$ | $\Delta\Sigma_{\max}$ | $w_{\max}$ | Arrested $x_{\mathrm{tip}}$ / $x_{\mathrm{bulk}}$ | $\Delta\sigma_{\mathrm{tip}}$ | Off-band fraction | $d_f$ ($S\sim\ell_b^{d_f}$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `g005_s0_L128` (well) | 30 | $0.781\pm0.003$ | $0.528$ | $0.261$ | 1.00 | $0.749\pm0.001$ / $0.477$ | **$0.500\pm0.001$** | **0.000** | 1.00 |
| `g005_s16_L128` (well+seed) | 30 | $0.693\pm0.007$ | $0.527$ | $0.169$ | 1.00 | $0.743\pm0.001$ / $0.479$ | $0.494\pm0.001$ | **0.000** | 1.00 |
| `g005_s16_L256` (well+seed) | 10 | $0.685\pm0.015$ | $0.530$ | $0.160$ | 1.00 | $0.749\pm0.002$ / $0.477$ | **$0.502\pm0.002$** | **0.000** | 0.99 |
| `rej30_s16_L256` (rejuv+seed) | 10 | $1.385\pm0.019$ | $0.558$ | $0.837$ | 1.00 | $0.648\pm0.004$ / $2.435$ | $0.317\pm0.002$ | **0.000** | 0.94 |
| `g020_s0_L128` (poor) | 30 | $0.532\pm0.001$ | $0.515$ | $0.022$ | 1.54 | $0.544\pm0.003$ / $0.484$ | **$0.115\pm0.003$** | **0.541** | 0.66 |
| `g020_s16_L128` (poor+seed) | 30 | $0.532\pm0.001$ | $0.516$ | $0.022$ | 1.50 | $0.542\pm0.003$ / $0.483$ | $0.113\pm0.003$ | **0.544** | 0.67 |
| `g020_s0_L128_dg1e3` | 30 | $0.5306\pm0.0005$ | $0.515$ | $0.023$ | 1.59 | $0.552\pm0.003$ / $0.484$ | $0.113\pm0.003$ | 0.561 | 0.67 |
| `g020_s0_L128_cont` | 20 | $0.524\pm0.001$ | $0.506$ | $0.021$ | 1.39 | $0.534\pm0.004$ / $0.492$ | $0.074\pm0.004$ | 0.565 | 0.68 |
| `g020_s0_L256` (poor) | 10 | $0.524\pm0.001$ | $0.512$ | $0.014$ | 1.88 | $0.544\pm0.003$ / $0.488$ | **$0.109\pm0.003$** | **0.626** | 0.80 |
| `wb025_s0_L128` (Weibull) | 25 | $0.575\pm0.001$ | $0.562$ | $0.022$ | 1.71 | $0.612\pm0.005$ / $0.525$ | $0.094\pm0.003$ | 0.581 | 0.73 |
| `wb050_s0_L128` (Weibull) | 25 | $0.602\pm0.001$ | $0.591$ | $0.011$ | 1.01 | $0.718\pm0.005$ / $0.662$ | $0.081\pm0.002$ | 0.620 | 0.53 |

$n_s$ counts samples. Peak, late stress, maximum drop and the width ratio at that drop are averaged over samples. Late stress averages pre-event values over the last 0.2 of imposed strain. The width ratio divides the number of distinct active sites by the longitudinal span. The remaining columns use stored nonspanning events with positive mean tip margin. The event files retain avalanches with $S\ge5$ for which $S\ge16$, the stress drop exceeds 0.005 or the span criterion is met. $d_f$ is a log-log regression slope for event size $S$ versus span. Error bars on sample means are sample standard errors. Those on event averages describe the spread divided by the square root of the number of saved events. Events in a given sample may be correlated.

At $L=128$ the narrow-disorder mean peak falls from 0.781 to 0.693 with a length-16 seed. Tip loading in the stored stopped events is near the single-pass value, with very little activity away from the main line. For `g020` at that size the two peaks are 0.5318 and 0.5322, and tip loading averages 0.115 and 0.113. Large off-band fractions accompany the smaller increments. This association alone cannot isolate elastic shielding, since the preparation, paths and slip histories change together. A finite strain increment, a different kernel and a larger system retain the qualitative contrast, with visible changes in the numbers.

![Figure 3. Strain-controlled lattice and soft-disk diagnostics.](figs/fig3_aqs_and_atomistic.png)

## 6. Atomistic check on the local quantities

`atomistic_aqs.c` uses a polydisperse inverse-power soft-disk glass in two dimensions, with $f(d)\propto d^{-3}$, $d_{\min}/d_{\max}=0.449$, nonadditivity 0.2, cutoff $1.25d_{ij}$ and number density 1. After swap Monte Carlo at $T_{\rm ini}=0.060$ or 0.250, the initially elliptical seed is heated at $T_h=10$ and the system is quenched. The minor diameter is 6 and the major diameter is 16 at $N=1600$ or 24 at $N=3600$. Strain increments are $10^{-3}$ under Lees–Edwards boundaries with relaxation after each step. One sample was repeated at half this increment.

A frozen-matrix probe of radius 4.5 estimates $x_{\rm loc}=\sigma_{Y,\rm loc}-\sigma_{0,\rm loc}$ using local strain steps of 0.0025. It records the maximum local stress before a drop exceeding 0.005 or a nonaffine jump exceeding 0.15. We probe the seed center, both tips and three bulk locations initially and at the first $\sigma_{\rm seed}<\sigma-0.08$ or the fallback $\gamma=0.075$. The label `arrested_embryo` refers to this measurement rule. A stress contrast alone need not identify an arrested front.

| Ensemble | $n_s$ | $\gamma_{\mathrm{emb}}$ | $\sigma_{\mathrm{seed}} / \sigma_{\mathrm{bulk}}$ | $\sigma_{\mathrm{tip}} - \sigma_{\mathrm{bulk}}$ | Box estimate | `init` $x$ (seed / tip / bulk) | `emb` $x$ (seed / tip / bulk) | $D_{\min}^2$ (seed / tip / bulk) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `well_N1600` | 5 | 0.056 | 0.062 / 0.210 | $+0.054\pm0.032$ | $+0.056$ | 0.523 / 0.696 / 0.782 | 0.542 / **0.381** / **0.573** | 0.177 / 0.053 / 0.005 |
| `well_N1600` (s1001–4) | 4 | 0.051 | 0.046 / 0.215 | **$+0.079\pm0.027$** | $+0.064$ | 0.513 / 0.713 / 0.822 | 0.584 / **0.397** / **0.577** | 0.181 / 0.023 / 0.004 |
| `well_N1600_dg5e4` (s1001) | 1 | 0.0635 | 0.031 / 0.239 | **$+0.147$** | $+0.079$ | 0.452 / 0.707 / 0.713 | 0.545 / **0.245** / **0.473** | 0.267 / 0.024 / 0.003 |
| `poor_N1600` | 5 | 0.064 | 0.103 / 0.113 | **$-0.034\pm0.011$** | $+0.008$ | 0.591 / 0.560 / 0.583 | 0.441 / **0.521** / **0.508** | 0.074 / 0.102 / 0.062 |
| `well_N3600` | 2 | 0.042 | 0.118 / 0.219 | $+0.028\pm0.043$ | $+0.049$ | 0.487 / 0.853 / 1.019 | 0.244 / **0.551** / **0.713** | 0.098 / 0.043 / 0.001 |
| `poor_N3600` | 2 | 0.038 | 0.001 / 0.049 | $+0.064\pm0.112$ | $+0.029$ | 0.725 / 0.547 / 0.641 | 0.693 / 0.417 / 0.742 | 0.221 / 0.185 / 0.064 |

The Eshelby estimate multiplies $\max(0,\sigma_{\rm bulk}-\sigma_{\rm seed})$ for each sample by the box-averaged transfer for an elliptical inclusion. The continuum-Fourier calculation in `analyze_all.py` uses $r=1,\ldots,7$ and $|y|\le4$ on the lattice, giving factors 0.3800 and 0.4793 at $N=1600$ and 3600 respectively. This is an approximation to the particle averaging. The quoted errors on tip excess are standard errors across samples. For `poor_N3600` only `s4001` supplied a $D_{\min}^2$ measurement at the trigger step.

In the five `well_N1600` samples the ratio of the seed and bulk ensemble means of $D_{\min}^2$ is about 34 using unrounded data. The measured mean tip excess is $+0.054\pm0.032$, compared with a box estimate of $+0.056$. The mean tip margin at the trigger is 0.381, versus 0.573 in the bulk. For `poor_N1600` the excess is $-0.034\pm0.011$ and the respective margins are 0.521 and 0.508. The two larger samples per preparation have considerable scatter. In one step-size comparison (`w1600_s1001`), halving the strain step changed the trigger strain from 0.0640 to 0.0635 and the tip excess from $+0.151$ to $+0.147$. These tests probe local stress and margins, without measuring a full atomistic distribution of advance lengths.

## 7. Relation to the open question

[Popović, de Geus and Wyart (2018)](https://arxiv.org/abs/1803.11504) predict a critical weak-region size scaling as $(\Sigma-\Sigma_b)^{-2}$. [Ozawa et al. (2022)](https://arxiv.org/abs/2102.05846) investigate rare soft regions in well-annealed glasses. [Pollard and Fielding (2022)](https://arxiv.org/abs/2103.06782) treat pre-failure heterogeneity, nucleation and cooperative spreading. The question here is conditional on a band already being present. The prescribed tip law yields its stopping distribution under explicit restrictions on the path. Relaxing those restrictions gives the separate numerical comparisons in Section 4.

[Glushko et al. (2024)](https://doi.org/10.1038/s41467-024-49829-2) discuss a local elastic strain criterion near 5% in metallic-glass films. Our stress units have no calibration to that strain. [Sun et al. (2025)](https://arxiv.org/abs/2512.20121) study band interactions using double notches. The instability and transverse localization analyzed by [Kumar and Procaccia (2026)](https://arxiv.org/abs/2602.10677) and [Fu et al. (2026)](https://arxiv.org/abs/2606.08540) motivate the comparison across preparations. The longitudinal advance counted here is different from a transverse width. We do not infer the nucleation mechanism from the disorder parameter alone.

## 8. Limitations and remaining work

- The exact stopping recursion assumes independent margins, monotone driving at the neighbors and an unbroken line of sites. A rule for arbitrary paths with signed stress transfer, evolving correlations and competition between branches remains open.
- The Weibull reductions refer to the order $S\to R\to F$, the specified strip and half-system span, a fixed initial seed length, and three finite sizes. The results do not establish convergence of a critical stress or the effect of off-band yielding for a connected front at fixed strain. The off-band activity count alone cannot determine the size or sign of a shift.
- The lattice uses fixed connectivity, homogeneous moduli and pure shear transformations. The reloading coefficient depends on the update rule. The strain-controlled results condition on recorded avalanches, including potentially disconnected activity.
- Atomistic samples are small. `p1600_s2005` and `p3600_s4002` triggered early, and `w1600_s1005` reached the fallback with substantial tip motion. The four-sample subset is a sensitivity check. Finite probe radius, the local trigger and the treatment of periodic images in frozen patches can matter. Larger atomistic tests of actual stopping lengths are still needed. Three dimensions, thermal activation and finite drive rates lie outside these tests.

## 9. Reproduction and checks

From this folder run `bash reproduce.sh` to rebuild the summaries and figures from the supplied trial files. `python3 weibull_analysis.py` alone computes the paired tables and bootstrap estimates. `python3 verify_estimates.py` independently checks counts and probability differences by sample ID, and repeats the two crossing fits with SciPy’s isotonic regression and a solver for the logistic score equations. `bash reproduce.sh --controls` replays the adjacent and row masks for the original three stresses. `bash reproduce.sh --weibull` also reruns the original full Weibull grids and the finer paired experiment. `bash reproduce.sh --all` adds the original lattice and atomistic suites. See [README.md](README.md) for dependencies, file names and simulator options.

`bash reproduce.sh --verify` performs checks independent of the statistical fit (`verify_weibull.py`, `weibull_checks.json`). It enumerates all unlock configurations for a three-advance example with two choices of which end moves first. It replays the archived full runs and compares the accelerated loop with full-grid stress updates. For each of the 1,230 fields in the matched three-stress experiment, it also extracts the original margins on the central row and computes two alternative outcomes.

1. Apply the discrete `1d_straight` tip table to that row.
2. For the row allowing jumps, solve $-\mathcal G_{AA}u=\Delta\Sigma\,\mathbf1$ on the current broken set, add **all** newly unstable sites and repeat, stopping at the span cutoff. On these Picard rows the off-diagonal transfers are positive. While the set is fixed, positive slip elsewhere only reloads a site. On a proper subset the off-diagonal row sums are below one, so the linear relaxation is contractive in a full sweep. A site already unstable stays eligible until it yields. This gives an equilibrium check of the row calculation without assuming a contiguous slipped interval.

Neither mask exhausted the event budget on these fields. Both procedures agree with their respective sequential simulations on all 1,230 final spans truncated at $L/2$. This check uses the positivity along one row and does not extend that argument to the full quadrupolar kernel.


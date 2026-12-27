# PC-013976 · Avalanche extent in stationary one-dimensional activated random walk

**Partial result.** Write $P_{n,a}=\Pr_{\pi_n}(R_n\ge\lfloor an\rfloor)$ for fixed $0<a<1/2$. The measured tail decreases with system size. A power near $n^{-1/4}$ with a finite-size correction is plausible. **The data leave both the asymptotic form and the exponent open.** In particular, a corrected inverse power of $\log n$ also fits the main example.

At $a=1/4$, the full archived series for $\lambda=1/3,1,0.10$ give fitted powers spanning **0.2055–0.2760** (about **0.20–0.28** rounded outwards) as the correction exponent varies from $0.10$ to $1.00$. This replaces the earlier narrow estimate. It describes the spread of point fits for specified models and sizes. It has no confidence level and gives no bounds on a limiting exponent. The spread is larger for other fractions and some shorter size windows.

For any $\lambda>0$ there is a finite-volume lower bound
$$
\Pr_{\pi_n}(R_n\ge m)\ \ge\ \frac{1}{4\sqrt{v_{n,m}}+1}
\qquad (1\le m\le\lfloor(n-1)/2\rfloor),
$$
where $v_{n,m}$ is the stationary variance of the number of sleepers in the central $2m-1$ sites. The bound is unconditional. Deducing a particular decay exponent from it would require additional information.

## 1. Model and relation to the open problem

The sites are $1,\ldots,n$ with absorbing exits at $0,n+1$. An active particle jumps at total rate one, equally likely to go either way. A lone active particle sleeps at rate $\lambda>0$. An active arrival wakes a sleeper. A drive adds one active particle at $x_0=\lceil n/2\rceil$ and stabilizes. Start with the stationary law $\pi_n$ for this drive. For one further drive, let $V$ be the sites with activity, including $x_0$ and excluding sinks. Then
$$
R_n=\max_{x\in V}|x-x_0|,\qquad A_n=|V|.
$$
The nearer and farther endpoint distances are $m_-=\lfloor(n-1)/2\rfloor$ and $m_+=\lfloor n/2\rfloor$. Since $V$ is an interval, $R_n+1\le A_n\le 2R_n+1$. We measure the extent itself. The event $R_n=m_+$ is tabulated separately.

[Johnson, Junge and Meisel, Theorem 1.2](https://arxiv.org/pdf/2609.31843#page=3) prove $m\Pr_{\pi_n}(R_n\ge m)\to\infty$ for $m\le n/2$ and $m/\log n\to\infty$. Both a quarter power and inverse powers of a logarithm satisfy that condition at $m=\lfloor an\rfloor$. Their Conjecture 1.4 concerns several exponents, including a high-probability fluctuation exponent about the critical density. The variance hypothesis below concerns a centred random count and is a separate assumption. The previous [area bound of Hoffman, Johnson, Junge and Meisel, Theorem 3](https://arxiv.org/pdf/2605.00207#page=8) is stated for $A_n$.

The empirical question here is whether $P_{n,a}$ has a positive decay exponent, for example $P_{n,a}=n^{-\beta+o(1)}$ with $\beta>0$. A single power with a nonzero constant amplitude is stronger. No common exponent across $a$ or $\lambda$ is imposed.

Two reference values motivate the numerical comparisons. For the one-dimensional Abelian Manna model, [Huynh, Pruessner and Chew, Table IV](https://arxiv.org/pdf/1106.0406#page=11) estimate an area exponent $\tau_a=1.259(11)$, giving $\tau_a-1=0.259(11)$ for a power-law tail. In the bulk-driven Oslo model, the scaling argument of [Grassberger, Dhar and Mohanty, Eq. (32)](https://arxiv.org/pdf/1606.02553#page=14) suggests $D(\tau_{\rm bulk}-1)=(9/4)(10/9-1)=1/4$. Transferring either value to ARW would require further assumptions.

## 2. Finite-volume results

### Theorem 1. A variance bound for the tail

Let $n\ge3$ and $1\le m\le m_-$. Write $J_m=\{x_0-m+1,\ldots,x_0+m-1\}$, let $N_t(J)$ count sleepers in $J$ after $t$ stationary drives, and set $v=v_{n,m}=\operatorname{Var}N_0(J_m)$. Then
$$
\Pr_{\pi_n}(R_n\ge m)\ge \frac{1}{4\sqrt v+1}.
$$

**Proof.** Over $s\ge1$ successive drives let $M_s$ be the maximum extent and $Y=N_s(J_m)-N_0(J_m)$. On $M_s<m$ no site outside $J_m$ becomes active. Since $J_m\subseteq\{2,\ldots,n-1\}$, no particle exits either. Each addition increases the count by one, so $Y=s$.

Stationarity gives $\mathbb E Y=0$. Cauchy–Schwarz gives $\operatorname{Var}Y\le 4v$, even for dependent endpoints. Cantelli's inequality now gives
$$
\Pr(M_s<m)\le\Pr(Y\ge s)\le\frac{4v}{4v+s^2}.
$$
Indeed, apply Markov's inequality to $(Y+\operatorname{Var}(Y)/s)^2$ on $Y\ge s$. A union bound over the $s$ identically distributed extents gives
$$
s\Pr_{\pi_n}(R_n\ge m)\ge\Pr(M_s\ge m)\ge\frac{s^2}{4v+s^2}.
$$
With $s=\max(1,\lceil 2\sqrt v\rceil)$, we have $4v/s\le 2\sqrt v$ and $s\le 2\sqrt v+1$. This proves the claim. $\square$

Taking $s=2m$ in the counting argument alone gives $\Pr_{\pi_n}(R_n\ge m)\ge 1/(2m)$, since $Y=2m$ would exceed the capacity of $J_m$. For even $n=2k$ the proof stops at $m=k-1$. A left exit can occur without reaching distance $k$. Every fixed $a<1/2$ is covered for sufficiently large $n$.

If $v_{n,m}\le K m^{2\alpha}$ along the sizes of interest with $K$ fixed and $\alpha\ge0$, the tail is at least $(4\sqrt K+1)^{-1}m^{-\alpha}$. For $m=\lfloor an\rfloor$ this would imply $\beta\le\alpha$ if the exponent exists. We do not establish such a variance estimate with $\alpha<1$, a matching upper bound on the tail, or equality of exponents.

### Proposition 2. Identities and checks

Let $E_n^L,E_n^R$ be the two exit counts, $E_n=E_n^L+E_n^R$, and $S_n$ the number of jumps including exits. Then
$$
\mathbb E E_n=1,\qquad
\mathbb E E_n^L=\frac{n+1-x_0}{n+1},\qquad
\mathbb E E_n^R=\frac{x_0}{n+1},\qquad
\mathbb E S_n=x_0(n+1-x_0).
$$

**Proof.** Particle conservation and stationarity give the first identity. Sum a site potential over all particles, keeping exiting particles at their sinks for the calculation. A jump has mean potential change zero for $h(x)=x/(n+1)$ and $-1$ for $h(x)=x(n+1-x)$. Sleeping and waking do not move particles. The expected contribution of particles still in the box after stabilization equals the expected potential before insertion. Thus the former potential gives the right exit mean, and the latter gives the jump mean. These sums are integrable. For fixed $n$ at most $n+1$ particles are present and a block of $n(n+1)$ successive left-jump instructions, stopping at stabilization, suffices to stabilize from any state. This has a uniform positive probability at fixed $n,\lambda$ and gives a geometric tail in blocks. $\square$

Any exit requires $R_n\ge m_-$, hence $\Pr(R_n\ge m_-)\,\mathbb E[E_n\mid R_n\ge m_-]=1$. Also, for $n\ge3$,
$$
\Pr(R_n=0)=\frac{\lambda}{1+\lambda}\Pr_{\pi_n}(x_0\text{ empty}).
$$
An occupied centre forces a jump. At an empty centre a sleep must occur first. For instance the small-chain calculation at $n=3,\lambda=1$ gives $\Pr(R_3\ge1)\simeq0.825273$. This illustrates why an all-$m$ bound of $1/m$ for extent, as suggested by the prose after Theorem 1.2 above, would fail at $m=1$. Strict inequality follows already from positive probability of an empty box under stationary sampling (take all jumps to the left).

Finally, if $P_{n,a}\asymp n^{-\beta}$ and $\mathbb E[S_n\mid R_n\ge\lfloor an\rfloor]\asymp n^{D_s}$, their product is at most $\mathbb E S_n=\Theta(n^2)$. Thus $D_s\le2+\beta$, with equality if this event carries a fraction of expected jumps bounded away from zero. That last condition is an assumption about large $n$.

## 3. Measurements and errors

[Levine and Liang, §2.1](https://arxiv.org/pdf/2110.14008) give exact stationary initialization by stabilizing one active particle at every site. In the stack construction, an extra particle on this full configuration can first walk to a sink while leaving one active particle per site. Abelian stabilization and the fresh unused instructions give the same law as stabilizing first and then driving. Thus subsequent centre drives have stationary marginals without burn-in.

The sampler in `arw_sim.c` uses a stack of pending active sites and follows jumps until it needs another site. When two or more particles are present, ineffectual sleep instructions may be skipped. For lone particles the sleep probabilities $1/4$ and $1/2$ at $\lambda=1/3$ and $1$ use exact bit partitions. Other rates use numerical 64-bit thresholds. The exact initialization refers to the mathematical algorithm. The estimates have Monte Carlo error.

Each file contains $M$ separately initialized chains, each of length $T$. With $h_j$ the fraction of drives reaching the threshold in chain $j$, the inputs are
$$
p=\frac{1}{M}\sum_j h_j,\qquad
s=\sqrt{\frac{\sum_j(h_j-p)^2}{M(M-1)}}.
$$
This allows for dependence within a chain. The largest runs use only four to six chains, so their estimated errors can be noisy. Some files reuse a seed across sizes or rates. We retain the original diagonal weighting for comparability. Cross-size covariances are unmodelled, and thresholds in one histogram are strongly dependent. We fit each $(\lambda,a)$ separately. We use $\chi^2$ as a residual score with nominal degrees of freedom, without calibrated significance tests or pooling scores across fractions.

| $n$ | $P_{n,1/4}$ at $\lambda=1/3$ | $\lambda=1$ | $\lambda=0.10$ |
|---:|---:|---:|---:|
| 101 | 0.463867 ± 0.000955 | 0.536242 ± 0.001167 | 0.475800 ± 0.001682 |
| 201 | 0.403292 ± 0.000955 | 0.479658 ± 0.001213 | 0.412475 ± 0.001711 |
| 401 | 0.350125 ± 0.001534 | 0.422787 ± 0.001169 | 0.349625 ± 0.001980 |
| 801 | 0.300417 ± 0.001577 | 0.371958 ± 0.001260 | 0.307056 ± 0.002330 |
| 1601 | 0.254833 ± 0.002174 | 0.322500 ± 0.002451 | 0.260250 ± 0.004508 |
| 3201 | 0.219312 ± 0.001906 | 0.282562 ± 0.001140 | 0.219167 ± 0.003219 |
| 6401 | 0.187200 ± 0.001275 | 0.237167 ± 0.002216 | — |
| 12801 | — | 0.206000 ± 0.003240 | — |

The entries show $p\pm s$. Fits use the ten-decimal `# fracs` fields, checked against the `R` histograms and `# per_chain_p` counts. [Table 1](fit_tables.md#1-tail-measurements) gives the sample sizes and more thresholds. The scaling series are the 21 odd-size production files. Even sizes, the two $\lambda=2$ runs and the single-size sweep are auxiliary data.

At $\lambda=1/3$, $a=1/4$ the consecutive slopes $-\Delta\log p/\Delta\log n$ are $0.203,0.205,0.221,0.238,0.217,0.228$. They vary nonmonotonically. At fixed $n=6401$ the rescaled tail $m^{1/4}\Pr(R_n\ge m)$ is $1.368,1.392,1.395,1.374$ for $m=64,128,256,512$, then $1.184$ at $1600$ and $0.721$ at $3200$ [Table 8](fit_tables.md#8-dependence-on-distance-inside-a-fixed-box). Such a short plateau within one box is a different observation from scaling across boxes at fixed $a$.

## 4. How much does the correction change the exponent?

### 4.1 Separate the two powers

The original reciprocal model has the expansion, for $c_2,\beta>0$,
$$
\frac{1}{c_1+c_2 n^\beta}=
\frac{n^{-\beta}}{c_2}\left(1-\frac{c_1}{c_2}n^{-\beta}+O(n^{-2\beta})\right).
$$
A nonzero leading relative correction in that model therefore has exponent $\beta$ by construction. Neither conservation nor Theorem 1 justifies tying the two exponents. The truncated expansion is also only an approximation to the reciprocal.

We instead fit
$$
f(n)=C n^{-\beta}(1+b n^{-w}),\qquad
\chi_P^2=\sum_i\left(\frac{p_i-f(n_i)}{s_i}\right)^2
$$
at each $w=0.10,0.15,\ldots,1.00$. This grid tests sensitivity and makes no assumption that the physical correction lies in that range. Each row fits $C>0$, signed $b$ and $\beta\ge0$, requiring a positive prediction on the window. For each trial $\beta$ the two amplitudes $C,Cb$ enter linearly. We profile them by weighted least squares, scan the resulting one-dimensional score, refine all sampled local minima and retain the lowest. The code also records competing minima.

For $\lambda=1/3$, $a=1/4$, all seven sizes, each row has four nominal residual degrees of freedom.

| $w$ | $\hat\beta$ | Local SE | $C$ | $b$ | $\chi_P^2$ |
|---:|---:|---:|---:|---:|---:|
| 0.10 | 0.27595 | 0.00931 | 2.95297 | −0.69596 | 1.970 |
| 0.20 | 0.25635 | 0.00740 | 1.96238 | −0.57495 | 1.909 |
| 0.25 | 0.25036 | 0.00658 | 1.78876 | −0.56004 | 1.883 |
| 0.35 | 0.24240 | 0.00534 | 1.60862 | −0.59114 | 1.857 |
| 0.50 | 0.23567 | 0.00418 | 1.49001 | −0.76880 | 1.902 |
| 0.75 | 0.23007 | 0.00318 | 1.40956 | −1.55450 | 2.186 |
| 1.00 | 0.22720 | 0.00267 | 1.37362 | −3.72044 | 2.660 |

The local SE is the square root of the exponent diagonal of $(J^\top J)^{-1}$ for the weighted residual Jacobian, holding the model, $w$ and $s_i$ fixed. The **0.0488 spread** in the fitted exponent is much larger than those conditional errors. All 19 scores are within 0.81 of the smallest. Choosing $w$ after the scan would effectively fit a fourth parameter. The four nominal degrees of freedom apply only to individual fixed-$w$ rows. Fixing *both* powers at $1/4$ gives $\chi_P^2=1.886$ with five degrees of freedom. This is one feasible description among many.

### 4.2 Rates, fractions and size windows

Full-series sensitivity at $a=1/4$ is as follows. Each range covers the 19 grid fits, including fits with large residuals.

| $\lambda$ | $n$ range | Sizes | $\hat\beta$ range | $\chi_P^2$ range | dof per $w$ |
|---|---:|---:|---:|---:|---:|
| 1/3 | 101–6401 | 7 | 0.2272–0.2760 | 1.86–2.66 | 4 |
| 1 | 101–12801 | 8 | 0.2055–0.2733 | 9.08–16.86 | 5 |
| 0.10 | 101–3201 | 6 | 0.2269–0.2640 | 7.90–8.06 | 3 |

The approximately **0.20–0.28** summary applies to these rows only. At $\lambda=1$ the scores are more sensitive to $w$ and favour smaller $w$ on this grid. At $\lambda=0.10$ they change little but are relatively high for three degrees of freedom.

[Tables 2–3](fit_tables.md#2-varying-the-correction-at-a--025) give the scans and comparisons at the original fitted fractions $0.10,0.20,0.25,0.35,0.40,0.45$ and the boundary. Across the six fractions and three rates the full-size point fits span $0.0444$–$0.2876$ with varied $w$, extending to $0.3020$ if the reciprocal power is included. The low extreme illustrates poor identification. At $\lambda=0.10,a=0.45,w=0.20$, $\beta=0.0444$ gives $\chi_P^2=2.868$, while a second minimum at $0.2175$ gives $2.892$. In the former fit $b\simeq47.0$, so the nominal correction dominates even at the largest measured $n$. There is little information about the putative leading term.

Changing the sizes also matters [Table 5](fit_tables.md#5-size-windows-at-a--025). At $\lambda=1/3,a=1/4$, omitting the smallest size gives $0.2317$–$0.2774$ and omitting the largest gives $0.2263$–$0.2823$. With only the four largest sizes at $\lambda=0.10$, the range becomes $0.2744$–$0.4055$ with just one residual degree of freedom. These fluctuations prevent interpreting the descriptive range as uncertainty on a single asymptotic exponent.

## 5. Power laws and logarithmic alternatives

### 5.1 Uncapped shifted logarithm

The earlier fits of $C/(\log n+c_0)^k$ used amplitude caps of $10^5$ and $10^{12}$. We withdraw the conclusion that those fits exclude logarithmic decay. Here $C,k>0$, $c_0>-\log n_{\min}$ and **there are no upper bounds on any of the three parameters**. We use natural logs and minimize $\chi_P^2$.

Let $x=\log(n/n_{\min})$, $D=\max x$, $d=\log n_{\min}+c_0>0$, $A=C/d^k$. The shifted log becomes
$$
f(n)=A\exp[-k\log(1+x/d)].
$$
For $d\to\infty$ and $k/d\to q>0$ this tends to $A\exp(-qx)$, a pure power on every fixed size window. The algorithm uses $v=\log(1+D/d)$, $u=\log(1+x/d)/v$ and $r=kv$. It profiles $A$ analytically in $A\exp(-ru)$, fits $r$ and searches $v/(1+v)\in[0,1]$. The endpoints are the power limit $u=x/D$ and the step limit $u=\mathbf1_{x>0}$. This avoids computing a huge $C$.

For $\lambda=1/3,a=1/4$, restoring only the two historical amplitude caps in separate fits gives $\chi_P^2=108.126$ and $61.521$ respectively. In each case the fitted $C$ reaches the cap. See [verify_fits.py](verify_fits.py). With $C$ free, refitting at fixed shifts gives a direct convergence check.

| $c_0$ | 0 | 10 | 100 | 1,000 | 10,000 | $10^6$ | $10^8$ | power limit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\chi_P^2$ | 496.850 | 133.338 | 35.403 | 25.607 | 24.667 | 24.56419 | 24.56316 | 24.56315 |

At all three rates for $a=1/4$ the uncapped infimum agrees with the direct pure-power score to the precision shown. These are boundary fits, so we do not interpret them as regular three-parameter minima with finite $C,c_0,k$. The pure powers themselves have two parameters.

| $\lambda$ | Pure-power $\hat\beta$ on $P$ | Pure-power $\chi_P^2$ | Shifted-log infimum | Pure-power dof |
|---|---:|---:|---:|---:|
| 1/3 | 0.21613 | 24.563 | 24.563 | 5 |
| 1 | 0.18739 | 101.101 | 101.101 | 6 |
| 0.10 | 0.21916 | 9.483 | 9.483 | 4 |

The two larger scores reflect a limitation of this particular shape. The local decay slope $-d\log f/d\log n=k/(\log n+c_0)$ decreases for every finite shifted log. It cannot model a slope that increases over part of the window. The corrected logarithm below can.

### 5.2 Comparable corrections and weights

Fit the following two three-parameter models to the same sizes, allowing a separate intercept of either sign and requiring positive, increasing denominators throughout each window.
$$
\frac{1}{P}=c_1+c_2 n^\beta,\qquad
\frac{1}{P}=c_1+c_2(\log n)^k.
$$
In the first comparison we use the original reciprocal response $y_i=1/p_i$ with propagated SE $t_i=s_i/p_i^2$. Thus $\chi^2_{1/P}=\sum_i[(y_i-1/f(n_i))/t_i]^2$. At each positive exponent, fit the intercept and slope by weighted linear regression. As a check we **refit both curves directly to $P$** with the original $s_i$, so all models in §5 can also be compared in a single metric.

| $a=1/4$, $\lambda$ | dof | $\hat\beta$ (local SE) | $\hat k$ (local SE) | $\chi^2_{1/P}$ power | $\chi^2_{1/P}$ log | $\chi^2_P$ power | $\chi^2_P$ log |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1/3 | 4 | 0.26053 (0.00941) | 2.65363 (0.06109) | 1.984 | 2.942 | 2.003 | 2.940 |
| 1 | 5 | 0.27230 (0.00897) | 2.74588 (0.05931) | 8.188 | 14.116 | 8.286 | 14.382 |
| 0.10 | 3 | 0.24961 (0.02429) | 2.49910 (0.14924) | 7.891 | 8.658 | 7.914 | 8.640 |

The reported exponents here are from $1/P$. For $\lambda=1/3$ the fitted pairs $(c_1,c_2)$ are $(0.51364,0.49343)$ and $(1.45006,0.012226)$ respectively. The logarithmic fit has asymptotic slope zero, even though its finite-window slope
$$
\frac{k c_2(\log n)^{k-1}}{c_1+c_2(\log n)^k}
$$
can initially increase. The similar scores therefore admit different large-$n$ behaviours.

At $\lambda=1/3$ the difference in $\chi^2_{1/P}$ is less than one. Removing $n=101$ reverses the ordering, giving $1.984$ for the power and $0.881$ for the log, both on three degrees of freedom. At $\lambda=1$ the power fits better at $a=1/4$, but at $a=0.35$ both fits have large scores ($28.34$ and $38.06$ on five degrees of freedom). At $\lambda=0.10,a=1/4$ both fits also show some tension. [Tables 3–6](fit_tables.md#3-all-original-fit-fractions) report all comparisons. The data give no general exclusion of logarithmic decay. These are non-nested fits with estimated weights. We use no likelihood-ratio test.

![Varying w moves the fitted exponent by nearly 0.05. The corrected power and corrected log trace similar curves, unlike the pure power.](sensitivity.png)

**Figure 1.** All panels use the seven archived sizes at $\lambda=1/3,a=1/4$ and fits on $P$. A and B show the same 19 choices of $w$. The shaded errors are conditional on each $w$. C multiplies both the probabilities and their errors by $n^{1/4}$ to make the curvature visible. D shows the signed residuals of the three curves in C. The lines between measured sizes in D guide the eye.

### 5.3 Independent check of the uncapped infimum

The following diagnostic checks that §5.1 did not simply stop at a large shift. For $N$ increasing sizes write $x_i=\log(n_i/n_1)$, and take any trial power $f_i=A\exp(-q x_i)$ with $A,q>0$. For a shifted log $g$, the ratio $h=g/f$ is convex in $x$ because its log has second derivative $k/(d+x)^2>0$. Define $D_i=(f_i-p_i)f_i/s_i^2$. Then
$$
\chi_P^2(g)-\chi_P^2(f)
=\sum_i (f_i/s_i)^2(h_i-1)^2+2\sum_i D_i(h_i-1).
$$
If $\sum_i D_i=\sum_i D_i x_i=0$ and $\sum_i D_i(x_i-x_j)_+\ge0$ at every interior knot, the last sum is nonnegative. Indeed the piecewise linear interpolant of a convex sequence is affine plus a nonnegative combination of these hinges, with coefficients equal to successive increases in slope.

To allow for rounding and a trial power that only approximately solves the normal equations, let $e$ vanish except at the endpoints, with $e_N=\sum_i D_i x_i/x_N$ and $e_1=\sum_i D_i-e_N$. Now the two sums vanish exactly for $D-e$. If its hinge sums are nonnegative, completing squares gives
$$
\chi_P^2(f)-\sum_{i\in\{1,N\}}(e_i s_i/f_i)^2
\ \le\ \inf_g\chi_P^2(g)\ \le\ \chi_P^2(f).
$$
The upper bound uses the power limit. [certify_limit.py](certify_limit.py) reads the decimal data and encloses both sides with outward-rounded rational intervals, using series bounds for log and exp. At $\lambda=1/3,a=1/4$ this gives $[24.5631499179,24.5631499180]$. This precision concerns optimization of the stated objective only. It says nothing about the sampling accuracy of the probabilities.

## 6. Checks and scope

### 6.1 Repeat measurements with distinct seeds

To check sensitivity to sampling noise we repeated the measurements at $\lambda=1/3$, $a=1/4$ from $n=101$ to $3201$ with a different seed at each size. The six new probability estimates are all within $1.66\sqrt{s_{\rm new}^2+s_{\rm archive}^2}$ of their archived counterparts. The new mean jump count at $n=1601$ is $3.69$ estimated SEs below its exact expectation. We retained all six sizes. [Run details and scores](replication.txt) are generated by [replicate.py](replicate.py).

We refitted each sample on the same six sizes. Each fixed-$w$ or reciprocal fit has three nominal residual degrees of freedom.

| Sample | $\hat\beta$ over 19 choices of $w$ | $\chi^2_P$ range | $\chi^2_{1/P}$ power | $\chi^2_{1/P}$ log |
|---|---:|---:|---:|---:|
| Archive | 0.2263–0.2823 | 1.60–2.57 | 1.555 | 2.614 |
| New seeds | 0.2173–0.2517 | 3.22–3.51 | 3.190 | 4.124 |

We also kept the seven-size fits on $P$ from §§4–5 fixed and evaluated $\sum_i[(p_{\rm new,i}-f(n_i))/s_{\rm new,i}]^2$ on the six repeats. The scores were $7.88$ for the pure power, $3.82$ for the reciprocal power, $6.17$ for the reciprocal log and $3.90$–$5.18$ for the varied corrections. This diagnostic treats the fitted curves as fixed and ignores uncertainty in them. These runs revisit measured sizes. They test reproducibility within the window and add no information at larger sizes. We keep them separate from the estimates in §§3–5.

### 6.2 Further checks

- **Stationary sampling.** [indep_verify.py](indep_verify.py) solves the finite-state transition equations numerically for six small $(n,\lambda)$ pairs, checks both lower bounds in their stated range and checks the zero-extent identity. An independent FIFO simulation at $n=101$ with 12 chains of 500 drives gives $P_{n,1/4}=0.46267$ at $\lambda=1/3$ and $0.53467$ at $\lambda=1$. The corresponding production estimates are $0.46387$ and $0.53624$. All five tests with the same sitewise instruction stacks agreed under FIFO and LIFO stabilization.
- **Conservation.** Across 21 production files the empirical jump share at $a=1/4$ ranges from $95.97\%$ to $96.65\%$. One mean jump count at $\lambda=1,n=6401$ is $3.41$ estimated SEs above the exact expectation, with just six chains. See [Table 7](fit_tables.md#7-stationarity-diagnostics). Conditional jump and exit statistics depend on the same avalanches as $P_{n,a}$.
- **Variance.** The archived `fixsub` intervals $I_L$ have even length $L=2m$ and one extra site relative to $J_m$. The standard deviation of that indicator is at most $1/2$, so the triangle inequality gives $\sqrt{v_{n,m}}\le\sqrt{\operatorname{Var}N_0(I_L)}+1/2$. The corresponding lower bound uses denominator $4\sqrt{\operatorname{Var}N_0(I_L)}+3$. At $\lambda=1/3,n=6401,L=2048$, substituting the measured variance $31.6464$ gives $0.03921$ compared with a measured tail of $0.22710$. Substituting sample variances illustrates the inequality. It does not certify a population bound or its asymptotic sharpness.
- **Other observables.** The archived density fits, variance slopes, normalized tail shapes, parity checks and rate sweep remain in [data_summary.json](data_summary.json). Their exponents refer to different quantities or to variation with distance inside one box. We use none as an independent measurement of $\beta$.

**What remains open.** The numerical comparisons permit effective powers near $1/4$ as well as systematically different extrapolations. At $\lambda=1/3,a=1/4$, for example, fixing the reciprocal power at $0.250$ or $0.259$ gives $\chi^2_{1/P}=3.24$ or $2.01$ on five degrees of freedom. The data do not resolve that distinction, establish a common exponent, or determine whether a positive exponent exists. Even a conditional lower bound of order $m^{-1/4}$ would be compatible with a slower logarithmic tail.

## 7. Reproduction

From the folder containing this document, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analyze_arw.py
python3 tables.py
python3 certify_limit.py
python3 verify_fits.py
python3 indep_verify.py
python3 replicate.py
```

The first command after the thread settings rebuilds the summary from the archived files using [extent_fits.py](extent_fits.py). The next one regenerates [fit_tables.md](fit_tables.md). The remaining commands certify the shifted-log bounds, independently refit the models, check the stationary calculations and compare samples. [README.md](README.md) gives the data layout, sampler commands and additional checks.

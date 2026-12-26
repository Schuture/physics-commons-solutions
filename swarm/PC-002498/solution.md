# PC-002498 · Right-angle and straight-edge multifractality at the 2D symplectic Anderson transition

**Partial numerical result.** Fitting all eight sizes of open SU(2) squares ($24\le L\le256$) with a $1/L$ correction, we find no statistically resolved deviation from $\Delta_q^{\pi/2}=2\Delta_q^{\mathrm{edge}}$ at the 13 nonzero moments tested between $-0.50$ and $0.60$. At $q=0.50$ the extrapolated difference is **$-0.00263\pm0.01674$** for the moments in the question and **$-0.02267\pm0.01565$** after division by the regional mean densities raised to $q$. The first standard error is about **8.1%** of the fitted wedge prediction. Both estimates remain compatible with zero at the two-standard-error level. Their spread and the sensitivity to the correction model leave the infinite-size question open.

## 1. What is tested

For a normalized state let $\rho=|\psi_\uparrow|^2+|\psi_\downarrow|^2$ with $\sum_{\mathbf r}\rho(\mathbf r)=1$. Write $M_q^g$ for the arithmetic mean of $\rho^q$ over sites of region $g$ in each sample and then over disorder. The two regions are a right-angle corner $c$ and a straight reflecting edge $e$. The target in the problem is

$$
Z_q^g=L^{2q} M_q^g \sim C_q^g L^{-\Delta_q^g}, \qquad
\delta_q=\Delta_q^c-2\Delta_q^e .
$$

The map $w=z^{\theta/\pi}$ predicts $\delta_q=0$ at $\theta=\pi/2$ where the moments exist and $\alpha_q^{c,\mathrm{pred}}=2+2\,d\Delta_q^e/dq>0$. We estimate the slope of the log ratio directly, using the same realizations for both regions.

[Obuse et al. (2007), Eqs. (1)–(6) and Fig. 4](https://arxiv.org/pdf/cond-mat/0609161) reported agreement at small $|q|$ using sizes through 120. [Karcher et al. (2021), discussion on p. 74](https://arxiv.org/pdf/2107.06414#page=74) highlighted the uncertainty in interpreting the deviations away from zero. We revisit the right angle using the same corner width and a straight edge on the same square, extending the size range to 256 and varying the extrapolation. The [surface and strip calculations of Babkin et al.](https://arxiv.org/abs/2306.09455) use a different conformal map. The [bulk bootstrap constraints of Padayasi and Gruzberg](https://arxiv.org/abs/2306.07340) also leave this wedge comparison open. We test only the stated relation.

## 2. Model and measurements

We use the archived square-lattice SU(2) ensembles at $E=1$, $W=5.952$, the nominal critical point ([Asada, Slevin and Ohtsuki, Table II](https://arxiv.org/pdf/cond-mat/0204544)). The on-site potential is uniform on $[-W/2,W/2]$. Each nearest-neighbor bond has hopping $-R$ and reverse hopping $-R^\dagger$, with

$$
R=\begin{pmatrix}
e^{i\alpha}\cos\beta & e^{i\gamma}\sin\beta \\
-e^{-i\gamma}\sin\beta & e^{-i\alpha}\cos\beta
\end{pmatrix}.
$$

The phases $\alpha,\gamma$ are independently uniform on $[0,2\pi)$. We draw $\sin^2\beta$ independently and uniformly on $[0,1)$ with $0\le\beta\le\pi/2$. All sides are open. `nd_su2.cpp` targets the eigenstate closest to $E$ by shift-invert Lanczos with nested dissection. It delays near-singular modes of flagged separators, checks the eigenpair residual on the original operator and retries with a new starting vector if the residual exceeds $10^{-9}$. A factorization failure or a residual still above that threshold excludes a sample. The archived block counts give 118,595 accepted out of 118,600 attempts. The analysis conditions on the accepted samples.

For $L=4,6,8$ the solver’s `verify` mode compares the eigenpair with a dense diagonalization under both open and cylindrical boundary conditions. The maximum energy and site-density differences in these tests were below $10^{-12}$. We also [replayed 22 blocks](data/solver_validation.txt), including all five with exclusions. Their accepted counts and all 14,784 archived moment sums matched at the recorded precision. These checks reuse the original disorder realizations.

The auxiliary $L=24,32,48$ cylindrical data give a linear $\Delta_{0.5}^e=+0.10226\pm0.00890$. The metallic squares at $W=1.5$ give $+0.01999\pm0.00658$. Neither control enters the critical square fits.

The main corner average (`corn_w4`) uses the four $4\times4$ patches, 64 sites in total. The edge average (`edge_h1`) uses the outermost row along the central half of each side, $2L$ sites in total. Each term is a local moment at fixed microscopic depth. We average along the edge to reduce sampling error. We assume a common local exponent on the central segment. In particular, if the leading position dependence is a bounded amplitude $F_q(x/L)$ with nonzero average, dividing the sum of the local moments by the site count preserves the leading power. Section 6 checks sensitivity to the segment length.

| $L$ | Accepted | Blocks | $Z_1^c$ | $Z_1^e$ | Largest corner share at $q=0.5$ | At $q=1$ |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 34,000 | 90 | 0.9702 ± 0.0042 | 1.0553 ± 0.0037 | 0.00006 | 0.00023 |
| 32 | 34,000 | 90 | 0.9643 ± 0.0053 | 1.0543 ± 0.0030 | 0.00008 | 0.00045 |
| 48 | 19,000 | 90 | 0.9335 ± 0.0103 | 1.0519 ± 0.0049 | 0.00023 | 0.00183 |
| 64 | 19,499 | 140 | 0.9435 ± 0.0126 | 1.0510 ± 0.0046 | 0.00029 | 0.00236 |
| 96 | 6,499 | 100 | 0.9507 ± 0.0243 | 1.0560 ± 0.0086 | 0.00097 | 0.00740 |
| 128 | 3,599 | 90 | 0.8366 ± 0.0363 | 1.0532 ± 0.0134 | 0.00173 | 0.01719 |
| 192 | 1,299 | 65 | 1.0401 ± 0.0935 | 1.0666 ± 0.0237 | 0.00735 | 0.06106 |
| 256 | 699 | 70 | 0.8743 ± 0.0914 | 1.0245 ± 0.0277 | 0.00978 | 0.05907 |

A share is one realization's corner contribution divided by the sum at that $L,q$, pooling all shards. It measures concentration in the observed sample and cannot assess missing rare events by itself.

## 3. Fits and uncertainties

For comparison we divide each moment by the $q$th power of the **ensemble** mean density measured in its own region at the same $L$. Define the normalized moment and the two log ratios by

$$
Y_q^g=\frac{M_q^g}{(M_1^g)^q}=\frac{Z_q^g}{(Z_1^g)^q},\qquad
r_q^X(L)=\ln X_q^c(L)-2\ln X_q^e(L),\quad X\in\{Z,Y\}.
$$

We use weighted least squares with a separate correction amplitude $b$ for each observable. The main fit is

$$
r_q^X(L)=a-\widehat\delta_q^X\ln L + b/L .
$$

The coefficient of $-\ln L$ estimates the asymptotic exponent difference under this model. The **linear** comparator fixes $b=0$. The $1/L$ term allows curvature over the observed sizes. Its power is a modeling choice. We use the same forms for regional log moments to estimate $\Delta_q^g$. Fits include $L=24$ up to the indicated $L_{\max}$ unless stated otherwise.

For each size we sum `RQ` over blocks and divide by the total accepted count (`BLK_CNT`). We take logarithms **after** averaging. Deleting one block at a time, we recompute both means, all moments and both log ratios together. For $B$ blocks and replicate values $u_i,v_i$ the archived jackknife convention is

$$
S_L(u,v)=\frac{B-1}{B}\sum_i (u_i-\bar u)(v_i-\bar v).
$$

This propagates both the edge–corner covariance and the dependence of numerator and denominator. We treat sizes as independent. For each observable, the diagonal weight matrix $W_X$ has entries $1/S_L(r_q^X,r_q^X)$. With design columns $D=(1,-\ln L,1/L)$ or just the first two, the slope variance is the $(2,2)$ entry of $(D^{\top} W_X D)^{-1}$. We hold the estimated weights fixed and do not rescale by reduced $\chi^2$. Blocks from different shards can differ in size. The full estimates and each deletion use the actual counts.

All ± entries denote **one pointwise statistical standard error** conditional on the chosen fit. We write $s_X$ for the standard error of $\widehat\delta_q^X$. These errors omit uncertainty in the correction law, critical parameters and any poorly sampled tails. Fits for different $q$, cutoffs and estimators on the same samples are correlated.

As a check on the unequal block sizes, using a variance estimate based on the individual block counts gives $-0.00264\pm0.01672$ for $Z$ and $-0.02247\pm0.01553$ for $Y$ at $q=0.50$ with $1/L$ on all sizes. A paired bootstrap of 10,000 draws within shards gives standard deviations 0.01653 and 0.01531 with fixed weights, or 0.01731 and 0.01597 with refitted weights. These checks address the sampling errors within the archive. See [methods](README.md#uncertainty-checks) and [output](data/sensitivity.txt).

## 4. What changes when dividing by the mean density

**The offset is already present at small sizes.** For $q=0.50$ on $24\le L\le64$ alone, the linear fits give $-0.01265\pm0.00437$ for $Y$ and $+0.00108\pm0.00559$ for $Z$. Omitting the pilot shards gives $-0.01182\pm0.00465$ for $Y$ on these four sizes. The full-range $Y$ value including pilots is $-0.01367\pm0.00360$. Adding the four larger sizes changes the $Y$ slope by $-0.00102\pm0.00248$ and the difference of slopes $Y-Z$ by $-0.00080\pm0.00532$. These errors account for the overlap of the fitted windows ([calculation](data/sensitivity.txt)). Fluctuations confined to the largest sizes do not explain the small-size offset.

At each size, substituting the definition of $Y$ gives the exact identity

$$
r_q^Y(L)-r_q^Z(L)=-q\,[\ln Z_1^c(L)-2\ln Z_1^e(L)]=-q\,r_1^Z(L).
$$

We check this identity on each full sample set and after each block deletion. The maximum absolute residual is below $10^{-12}$. At positive $q$ a positive fitted $\delta_1^Z$ therefore shifts the slope for $Y$ downward at common weights. The sign reverses at negative $q$. For example, the all-size linear $Y$ estimates are $+0.00687\pm0.00320$ at $q=-0.25$ and $-0.00746\pm0.00238$ at $q=+0.25$.

| $L_{\max}$ | Model | $\widehat\Delta_1^c$ | $\widehat\Delta_1^e$ | $\widehat\delta_1^Z$ from $r_1^Z$ |
|---:|:---|---:|---:|---:|
| 64 | Linear | +0.03729 ± 0.01132 | +0.00435 ± 0.00522 | +0.02811 ± 0.01686 |
| 96 | Linear | +0.03183 ± 0.01006 | +0.00251 ± 0.00443 | +0.02472 ± 0.01487 |
| 128 | Linear | +0.03839 ± 0.00954 | +0.00218 ± 0.00408 | +0.03422 ± 0.01392 |
| 192 | Linear | +0.03553 ± 0.00937 | +0.00141 ± 0.00391 | +0.03086 ± 0.01357 |
| 256 | Linear | +0.03586 ± 0.00921 | +0.00234 ± 0.00377 | +0.03022 ± 0.01324 |
| 256 | With $1/L$ | +0.03610 ± 0.04077 | −0.00138 ± 0.01490 | +0.03417 ± 0.05568 |

The corner trend is visible on the first four sizes and the edge trend is smaller. Their combination accounts for the sign and approximate magnitude of the shift in the linear fits. With $1/L$ included, the first-moment slopes are too uncertain to establish a nonzero limiting exponent.

**Can the corner trend be consistent with a constant limiting density after scaling?** On $24\le L\le64$, fitting $\ln Z_1^c$ to a constant gives $\chi^2/\nu=13.215/3$ ($p=0.0042$). Allowing $a+b/L$, still with zero limiting exponent, gives $2.77/2$ ($p=0.25$). On all sizes these fits give $25.46/7$ and $11.07/6$ ($p=0.086$ for the latter). Thus finite-size drift is plausible. The paired combination $r_1^Z$ is less precise, with $\chi^2/\nu=10.97/7$ even for a constant over all sizes. The data do not determine the correction law or separate the physical drift from sampling fluctuations.

**Fit of a difference versus difference of fits.** A fit of $r_q^Y-r_q^Z$ with its own errors gives exactly $-q\widehat\delta_1^Z$ for $q\ne0$, since its weights are proportional to those for $r_1^Z$. Subtracting the separately weighted estimates can give a different value. The comparison at $q=0.50$ illustrates this effect.

| Sizes | Model | Fit of $r^Y-r^Z$ | $\widehat\delta^Y-\widehat\delta^Z$ |
|:---|:---|---:|---:|
| 24–64 | Linear | −0.01405 ± 0.00843 | −0.01373 ± 0.00835 |
| 24–256 | Linear | −0.01511 ± 0.00662 | −0.01454 ± 0.00646 |
| 24–256 | With $1/L$ | −0.01709 ± 0.02784 | −0.02004 ± 0.02709 |

If $h_X$ is the row of $(D^{\top}W_X D)^{-1}D^{\top}W_X$ mapping $r^X$ to its slope, the last column uses
$\mathrm{Var}(\widehat\delta^Y-\widehat\delta^Z)=s_Y^2+s_Z^2-2\sum_L h_{Y,L}h_{Z,L}S_L(r^Y,r^Z)$.
Similarly, the direct fit of $r_1^Z$ can differ slightly from subtracting separately fitted regional exponents.

We can isolate the effect of division by the means at fixed weights. On the first four sizes at $q=0.50$, switching from $Z$ to $Y$ with the linear $Z$ weights shifts the slope by $-0.01347\pm0.00847$. Switching next to the $Y$ weights adds $-0.00026\pm0.00127$. Their correlated sum is the $-0.01373\pm0.00835$ in the table. The split depends on which weights one holds fixed. The [two orders of this calculation](data/sensitivity.txt) give the same total and paired error.

**Choice of observable.** $Z$ measures the scaling in the problem directly. If $Z_1^c$ and $Z_1^e$ approach finite nonzero constants, as in the mean-density scaling assumption of [Obuse et al., Eqs. (1)–(2)](https://arxiv.org/pdf/cond-mat/0609161), $Y$ and $Z$ have the same asymptotic exponent. Global wavefunction normalization alone does not fix a regional mean at finite $L$. Dividing by that mean can either remove or introduce finite-size dependence. We retain both estimates and make no assumption that either fitted slope is free of bias. In particular, $Y_1=1$ identically, so it provides no independent test at $q=1$.

### Upper size cutoffs

Each row uses all archived sizes from 24 through $L_{\max}$. The $Z$ columns use the direct moments and the $Y$ columns divide each by the corresponding mean density raised to $q$. Five cutoffs show how the fits change as larger squares enter. The corrected fit at $L_{\max}=64$ has only **one residual degree of freedom**. The [full table](data/estimator_comparison.csv) includes all 28 archived $q$ values, the paired contrasts and fit diagnostics.

![At q = 0.50 the linear Y estimate stays near −0.013 from the first cutoff, while adding the correction widens both sets of error bars.](data/cutoff_comparison.png)

*At $q=0.50$ each pair of points uses the same samples. Bars are ±1 standard error. Both panels use the same vertical scale and the horizontal labels denote nested sets of sizes.*

| $q$ | $L_{\max}$ | $Z$ linear | $Y$ linear | $Z$ with $1/L$ | $Y$ with $1/L$ |
|---:|---:|---:|---:|---:|---:|
| -0.50 | 64 | +0.00004 ± 0.00743 | +0.01411 ± 0.00985 | +0.02838 ± 0.05310 | +0.03758 ± 0.06950 |
| -0.50 | 96 | +0.00262 ± 0.00626 | +0.01439 ± 0.00866 | +0.03112 ± 0.03457 | +0.02867 ± 0.04923 |
| -0.50 | 128 | -0.00164 ± 0.00573 | +0.01648 ± 0.00793 | -0.00777 ± 0.02755 | +0.03865 ± 0.03864 |
| -0.50 | 192 | +0.00103 ± 0.00550 | +0.01648 ± 0.00771 | +0.01370 ± 0.02417 | +0.03478 ± 0.03487 |
| -0.50 | 256 | +0.00006 ± 0.00535 | +0.01526 ± 0.00752 | +0.00439 ± 0.02188 | +0.02193 ± 0.03153 |
| 0.25 | 64 | +0.00010 ± 0.00253 | -0.00679 ± 0.00293 | -0.01365 ± 0.01724 | -0.02079 ± 0.01962 |
| 0.25 | 96 | -0.00163 ± 0.00207 | -0.00703 ± 0.00266 | -0.01713 ± 0.01115 | -0.01732 ± 0.01505 |
| 0.25 | 128 | +0.00034 ± 0.00191 | -0.00800 ± 0.00247 | +0.00063 ± 0.00921 | -0.02127 ± 0.01203 |
| 0.25 | 192 | +0.00008 ± 0.00181 | -0.00754 ± 0.00243 | -0.00124 ± 0.00778 | -0.01559 ± 0.01125 |
| 0.25 | 256 | +0.00002 ± 0.00177 | -0.00746 ± 0.00238 | -0.00150 ± 0.00716 | -0.01352 ± 0.01021 |
| 0.50 | 64 | +0.00108 ± 0.00559 | -0.01265 ± 0.00437 | -0.01712 ± 0.03776 | -0.03006 ± 0.02921 |
| 0.50 | 96 | -0.00197 ± 0.00470 | -0.01309 ± 0.00400 | -0.02821 ± 0.02552 | -0.02722 ± 0.02269 |
| 0.50 | 128 | +0.00218 ± 0.00437 | -0.01428 ± 0.00372 | +0.00860 ± 0.02133 | -0.03174 ± 0.01820 |
| 0.50 | 192 | +0.00118 ± 0.00418 | -0.01365 ± 0.00367 | -0.00052 ± 0.01828 | -0.02417 ± 0.01714 |
| 0.50 | 256 | +0.00087 ± 0.00408 | -0.01367 ± 0.00360 | -0.00263 ± 0.01674 | -0.02267 ± 0.01565 |
| 0.60 | 64 | +0.00273 ± 0.00714 | -0.01374 ± 0.00440 | -0.01525 ± 0.04812 | -0.02972 ± 0.02938 |
| 0.60 | 96 | -0.00070 ± 0.00608 | -0.01425 ± 0.00403 | -0.02981 ± 0.03314 | -0.02811 ± 0.02292 |
| 0.60 | 128 | +0.00442 ± 0.00567 | -0.01533 ± 0.00376 | +0.01520 ± 0.02773 | -0.03201 ± 0.01842 |
| 0.60 | 192 | +0.00294 ± 0.00545 | -0.01475 ± 0.00371 | +0.00128 ± 0.02405 | -0.02488 ± 0.01737 |
| 0.60 | 256 | +0.00252 ± 0.00531 | -0.01481 ± 0.00364 | -0.00169 ± 0.02194 | -0.02380 ± 0.01587 |

## 5. Main extrapolation and precision

These are the **$1/L$-corrected fits on all eight sizes** for each nonzero moment in the original test window. We give the weighted residual sum of squares $\chi^2$ and the residual degrees of freedom $\nu$ as $\chi^2/\nu$. The nominal $p$-values in parentheses assess goodness of fit only. We compare the fitted exponent difference with zero using its standard error.

To locate the test relative to the cutoff, we fit
$A_q^e=\langle\rho^q\ln\rho\rangle_e/M_q^e$ to $a-\alpha_q^e\ln L+b/L$ using the archived `LRQ` and `RQ`. This uses $\partial_q\ln M_q^e=A_q^e$ and assumes smooth $q$ dependence of the scaling form. The last column is $2\widehat\alpha_q^e-2$ from this edge fit. It stays positive at the displayed points. This is a finite-size check of the predicted range, with no assumption about the location of the eventual cutoff.

| $q$ | $\widehat\delta_q^Z$ | $\chi^2/\nu$ ($p$) | $\widehat\delta_q^Y$ | $\chi^2/\nu$ ($p$) | $\alpha_q^{c,\mathrm{pred}}$ |
|---:|---:|---:|---:|---:|---:|
| -0.50 | +0.00439 ± 0.02188 | 7.96/5 (0.16) | +0.02193 ± 0.03153 | 3.50/5 (0.62) | 3.793 ± 0.078 |
| -0.40 | +0.00193 ± 0.01475 | 7.73/5 (0.17) | +0.01807 ± 0.02334 | 4.26/5 (0.51) | 3.606 ± 0.058 |
| -0.30 | +0.00097 ± 0.00976 | 7.83/5 (0.17) | +0.01437 ± 0.01651 | 4.99/5 (0.42) | 3.412 ± 0.045 |
| -0.25 | +0.00080 ± 0.00776 | 7.94/5 (0.16) | +0.01236 ± 0.01342 | 5.27/5 (0.38) | 3.315 ± 0.040 |
| -0.20 | +0.00069 ± 0.00597 | 8.07/5 (0.15) | +0.01019 ± 0.01048 | 5.49/5 (0.36) | 3.218 ± 0.035 |
| -0.10 | +0.00043 ± 0.00283 | 8.29/5 (0.14) | +0.00535 ± 0.00500 | 5.77/5 (0.33) | 3.029 ± 0.029 |
| 0.10 | -0.00055 ± 0.00276 | 8.47/5 (0.13) | -0.00557 ± 0.00452 | 5.77/5 (0.33) | 2.669 ± 0.021 |
| 0.20 | -0.00117 ± 0.00563 | 8.42/5 (0.13) | -0.01099 ± 0.00847 | 5.59/5 (0.35) | 2.495 ± 0.020 |
| 0.25 | -0.00150 ± 0.00716 | 8.37/5 (0.14) | -0.01352 ± 0.01021 | 5.46/5 (0.36) | 2.409 ± 0.020 |
| 0.30 | -0.00184 ± 0.00879 | 8.29/5 (0.14) | -0.01588 ± 0.01176 | 5.30/5 (0.38) | 2.324 ± 0.021 |
| 0.40 | -0.00245 ± 0.01243 | 8.10/5 (0.15) | -0.01990 ± 0.01421 | 4.92/5 (0.43) | 2.155 ± 0.023 |
| 0.50 | -0.00263 ± 0.01674 | 7.88/5 (0.16) | -0.02267 ± 0.01565 | 4.46/5 (0.49) | 1.989 ± 0.027 |
| 0.60 | -0.00169 ± 0.02194 | 7.65/5 (0.18) | -0.02380 ± 0.01587 | 3.93/5 (0.56) | 1.826 ± 0.033 |

**Check at zero.** At $q=0$ all the moments equal one, both log ratios vanish and $\delta_0=0$ identically. Differentiating before fitting gives a separate check. For $Z$ the slope of $\partial_q r_q^Z|_{0}$ estimates $\alpha_0^c-2\alpha_0^e+2$. The corresponding $Y$ observable is $\partial_q r_q^Z|_{0}-r_1^Z$. On all sizes the two derivative slopes are $+0.00150\pm0.00692$ and $-0.02880\pm0.01127$ in the linear fit, or $-0.00501\pm0.02764$ and $-0.05519\pm0.04768$ with $1/L$. The first-moment term thus matters even for comparison with the derivative at zero.

At $q=0.50$, the linear $Y$ estimate lies 3.80 standard errors below zero. With the correction, the displacement is 1.45 standard errors for $Y$ and 0.16 for $Z$. Approximate pointwise 95% intervals $\widehat\delta\pm1.96s$ are $[-0.0354,0.0302]$ for $Z$ and $[-0.0533,0.0080]$ for $Y$. Their interpretation depends on the assumed correction and approximate normal errors. The largest absolute corrected estimate in units of its error over the displayed points is 0.21 for $Z$ and 1.50 for $Y$. These are descriptive comparisons, with no joint inference over $q$.

The corrected edge fit gives $\widehat\Delta_{0.5}^e=0.10331\pm0.00505$. The size of one standard error relative to the wedge prediction is

$$
\frac{s(\widehat\delta_{0.5}^Z)}{|2\widehat\Delta_{0.5}^e|}
=\frac{0.016741}{0.206614}\simeq 8.1\%.
$$

The central edge estimate sets the scale. This calculation does not propagate uncertainty in the denominator. The data do not support a 1–2% exclusion. Since both estimators use the same samples, we report their difference with its paired error in Section 4.

## 6. Sensitivity and what remains open

**Correction model.** At $q=0.50$, including $b/L$ reduces $\chi^2$ from 7.93 to 7.88 for $Z$ and from 4.81 to 4.46 for $Y$. The fitted slope is hard to separate from the correction over this size range. The weighted correlation $r$ between $-\ln L$ and $1/L$ is 0.970 for $Z$ and 0.973 for $Y$. After centering, projecting $-\ln L$ off $1/L$ leaves a fraction $1-r^2$ of its weighted sum of squares. Thus the slope error grows by $(1-r^2)^{-1/2}$, a factor of 4.11 for $Z$ and 4.35 for $Y$. These fits leave the correction power uncertain. The following alternatives replace $1/L$ by the indicated function on the same eight sizes.

| Added term | $\widehat\delta_{0.5}^Z$ | $\widehat\delta_{0.5}^Y$ |
|:---|---:|---:|
| $b/L^{0.5}$ | −0.00485 ± 0.03025 | −0.02776 ± 0.02812 |
| $b/L$ | −0.00263 ± 0.01674 | −0.02267 ± 0.01565 |
| $b/L^{1.5}$ | −0.00194 ± 0.01229 | −0.02095 ± 0.01152 |
| $b/L^2$ | −0.00160 ± 0.01009 | −0.02006 ± 0.00948 |
| $b/\ln L$ | −0.00519 ± 0.02967 | −0.02855 ± 0.02711 |

For example, the $Y$ slope with $b/L^2$ is just over two standard errors below zero. A conclusion based on a single correction law should be read conditionally.

**Lower size cut.** With $L_{\min}=48$ and $L_{\max}=256$, the $1/L$ fits at $q=0.50$ give $+0.01461\pm0.04466$ for $Z$ and $-0.03878\pm0.04651$ for $Y$. With just the largest four sizes ($L\ge96$), $Z$ gives $-0.46522\pm0.21015$ and $Y$ gives $+0.09724\pm0.20762$, with one residual degree of freedom. The opposite swings on removing small sizes limit the evidence for convergence.

**Region choice.** At $q=0.50$ on all sizes, replacing the corner patch by one site at each vertex gives $-0.02371\pm0.02117$ for $Z$ and $-0.02443\pm0.02811$ for $Y$ with the $1/L$ correction. Keeping the original corner and shortening each edge segment to $\lfloor L/6\rfloor$ sites gives $+0.00452\pm0.02085$ and $-0.02398\pm0.01966$. All six region comparisons are in [the numerical summary](data/summary_final.txt).

**Sampling and scope.** The largest observed single-sample corner fractions across sizes reach 0.02082 at $q=-0.50$, 0.00978 at $q=0.50$ and 0.01518 at $q=0.60$. At $q=1.50$ one sample accounts for a fraction 0.18007 at $L=192$. Such concentration and the uncertain first-moment scaling complicate interpretation of higher moments. For example, at $q=1.50$ the linear $Z$ slope is $+0.15786\pm0.03432$, while the corrected slope is $+0.23919\pm0.14247$. The higher moments therefore remain inconclusive.

The numerical result concerns only the displayed grid at $\theta=\pi/2$ for this model. It neither establishes moment existence in the limit nor settles smaller deviations, off-grid moments, the rest of the pre-cutoff range, other opening angles or other class AII systems. More precise large-size first moments and a better constrained correction law would help distinguish asymptotic behavior from finite-size drift.

## 7. Reproduction

From this folder, run `sh reproduce.sh` with Python 3, NumPy and SciPy. It reads the archived blocks in `data/pilot` and `data/prod`. The cylinder and metallic controls are analyzed separately. It regenerates [the text report](data/summary_final.txt), [the detailed fits](data/summary_final.json), [the complete cutoff table](data/estimator_comparison.csv) and [sensitivity checks](data/sensitivity.txt), then runs the independent `verify_fits.py`. The detailed fits include both estimators, alternate corrections, lower size cuts, regional fits and the per-size log ratios with their paired covariances. To redraw the figure run `python3 plot_comparison.py` with Matplotlib. See [README.md](README.md) for the data layout, cross-checks and solver commands.

# 4S. Sampling a full chart of stealthy ground states

**Proved.** This section removes the restriction to an independent parametrization of a smaller family of ground states. Use an open patch, up to its boundary, of the **ordinary** collective-coordinate ground-state manifold in each period with all its free dimensions. Use a specified bias and take *any* subsequential thermodynamic limit. For small enough fixed $a>0$ the limits have an exact gap, are stationary ergodic, and have $\gamma(E)>0$ for almost every positive energy at each fixed nonzero physical strength in (2.1). The tested quartic is positive throughout the nominal transparency range, with a two-sided estimate. [Section 4T](04t-spectral.md) proves actual spectral localization in a low band for these laws. The restriction to this chart and the prior matter. The unrestricted zero-temperature Gibbs ensemble remains outside these results.

## S1. Precisely which measures

Use (1.1) on a circle of circumference $n$ with $2n$ points. Set
$$
 A=a(3/2+X),\quad
 F(c,A)=c+\sum_{l\ge2}[\chi(t)(-it)^{l-1}](D)m_l(c,A)/l!,
 \qquad F(c,A)=aY.                                          \tag{4S.1}
$$
Take $a\le 1/100$, $|X_j|\le1/2$, $|Y_j|\le1/8$ and restrict to $|c_j|\le a/2$. Frequencies are $2\pi h/n$ in $[-\pi,\pi)$ and the kernels in (4S.1) are periodized. For **every** input in these boxes the solution exists and is unique. Indeed (1.5) gives $(1/8+0.291)a<a/2$ and contraction factor below $0.24$. There is slack to use an open neighborhood. At a nonzero grid frequency $|t|\le1$ the transform of the point measure is exactly
$$
                   -2it e^{-it/2}\, a\widehat Y(t)
$$
by (1.6), and $\sum c_j=a\sum Y_j$. Hence the ordinary ground-state equations plus a translation condition are exactly
$$
 Y\in H_n=\{Y:\ \widehat Y(t)=0\text{ at }|t|\le1\}.
$$
For comparison see [Zhang, Stillinger and Torquato, Section II, equations (2)–(5)](https://arxiv.org/pdf/1508.04749), with cutoff one. Up to constants the energy is a sum of positive multiples of squared collective amplitudes in this nonzero range. There are $2n-1-2\lfloor n/(2\pi)\rfloor$ real coordinates remaining before restoring the origin. In fact $F_c$ is invertible everywhere on the chart by (1.5), and the map from ordered positions to separations and centers is affine with constant Jacobian. Thus the displayed count is the local dimension, with all constraint gradients independent.

Start with physical position volume restricted to the chart, weighted by
$$
 \exp[-(\|A-3a/2\|_2^2+\|c\|_2^2)/(2a^2)] .
$$
Multiply by the exponential of $-\beta$ times the above nonnegative energy plus the gauge penalty inside the same negative exponent, i.e. $e^{-\beta(\mathrm{energy}+(\sum c_j)^2)}$, then normalize. Let $\beta\to\infty$ first for each $n$. In the $X,Y$ coordinates the resulting probability has density proportional to $e^{-V}$ against Euclidean volume on the product of the $X$ box and the $Y$ box intersected with $H_n$, where
$$
 V=\tfrac12(\|X\|_2^2+\|Z\|_2^2)+\log\det F_c,\qquad Z=c/a .
                                                               \tag{4S.2}
$$
Indeed $\det F_c>0$ by the norm bound, and only its inverse enters the change of variables apart from constants. The penalized quadratic form in $Y$ is strictly positive on $H_n^\perp$. Rescale those coordinates by $\sqrt\beta$ in the integral and use Gaussian domination at fixed $n$. The boundary of the $Y$ box has zero section volume on $H_n$, since it contains zero in its interior as a box. This proves the limit and shows why the determinant is present.

Extend the cyclic samples periodically as sequences of pairs $(X,Y)$ and take any weak limit as $n\to\infty$. Limits exist by compactness of the countable product of closed intervals (equivalently take a diagonal subsequence on a countable dense set of continuous tests). Use the infinite version of (4S.1). The solution is continuous in product topology by the same summable kernel proof as in Section 1, with influence of $aY$ bounded by the identity kernel plus $H$. The equations agree on periodic inputs. Every smooth frequency cutoff supported inside $(-1,1)$ annihilates $Y$, by the period equations and continuity of summable filtering. This holds on the support, using a countable exhaustion. The point process with the independent uniform origin has intensity two and the required gap, as seen either by (1.6) or passage to the limit of periodic combs on Schwartz tests using the uniform local count bound. The decoration gap follows as in Section 1.

## S2. Estimates independent of the period

In the ambient boxes write $V=(\|X\|^2+\|Y\|^2)/2+R$. For all sufficiently small $a$,
$$
       \|\nabla R\|_\infty+\|\nabla^2 R\|_{2\to2}\le C a.       \tag{4S.3}
$$
All constants in this assertion are independent of $n$. To check it, put $K_1=F_c-I$. For $p=1,2,\infty$, both $K_1$ and $F_A$ have $\ell^p$ operator norm $O(a)$ by (1.4)–(1.5) and the convolution majorant. The implicit equation gives
$$
 \|Z-Y\|_\infty=O(a),\quad
 \|DZ-P_Y\|_{p\to p}=O(a),\quad
 \|D^2 Z[h,h]\|_1\le Ca\|h\|_2^2 ,
$$
where $P_Y$ selects the $Y$ inputs. For the last estimate the second derivative of $F$ sends two $\ell^2$ increments to $\ell^1$ with bounded norm, by the pointwise product inequality and the series with coefficients $B_{l-1}(5a/2)^{l-2}/(l-2)!$. The physical increments cost $a$ each and division by $a$ leaves one power. These estimates give (4S.3) for the quadratic difference, by the $\ell^1$ derivative bound paired with bounded sequences for each gradient component, and by the $\ell^2$ bounds and the last display for its second variation.

After substituting $c=aZ$, differentiation gives
$$
 \|DK_1[h]\|_{\rm tr}\le Ca\|h\|_1,\quad
 \|DK_1[h]\|_{\rm HS}\le Ca\|h\|_2,\quad
 \|D^2K_1[h,h]\|_{\rm tr}\le Ca^2\|h\|_2^2 .
$$
Here $\rm tr$ denotes the sum of singular values and $\rm HS$ their Euclidean norm. Each term is a bounded convolution times a diagonal matrix, for which the two norms of the diagonal factor are exactly $\ell^1,\ell^2$. The second derivative uses either two first increments or $aD^2 Z$ and the corresponding absolutely convergent differentiated factorial series. Differentiate the log determinant by $\operatorname{Tr}((I+K_1)^{-1}DK_1)$ and once more, bounding the trace of the term with two first derivatives by the product of the two Hilbert–Schmidt bounds times the squared inverse bound. This proves (4S.3).

In particular the Hessian on the actual Euclidean section is at least $m I$ with $m=1/2$ for small $a$. If $f$ is real and $L$-Lipschitz there, then
$$
 \mathbb E e^{t(f-\mathbb E f)}\le e^{t^2 L^2/m},
                \qquad \operatorname{var}(f)\le L^2/m .         \tag{4S.4}
$$
For detail, apply the Prékopa–Leindler inequality in orthonormal coordinates, [Gozlan, Roberto, Samson and Tetali, Theorem 1, (1)](https://arxiv.org/pdf/1905.04038), at the midpoint to $e^{-V\pm tf}$ extended by zero. The geometric mean at $x,y$ is bounded by $e^{-V((x+y)/2)}$ times
$$
 \exp(-m\|x-y\|^2/8+|t|L\|x-y\|/2)
                     \le e^{t^2 L^2/(2m)} .
$$
Thus the product of the two normalized moments is at most $e^{t^2 L^2/m}$. Use Jensen for the centered exponential of opposite sign, and expand the product itself to second order for the variance assertion. These inequalities pass to limiting continuous tests with a common Lipschitz bound in the finite samples.

The free $Y$ component really fluctuates even in the limit. Write $d=\dim H_n$, $r=1/8$. Both $d$ and $n-d$ are comparable to $n$ for large $n$. The central section of the cube has maximal parallel-section volume by convexity, symmetry and the same midpoint inequality on indicators. Its volume is therefore at least $(2r)^n$ divided by the volume of the $(n-d)$-ball of radius $r\sqrt n$. On this convex domain, $\operatorname{osc} V\le n$ for small $a$ by (4S.3) and the box bounds. Comparing volumes gives
$$
 \mathbb P\{\|Y\|_2\le s\sqrt n\}
 \le e^n\,\frac{\operatorname{vol}_d B(s\sqrt n)
                    \operatorname{vol}_{n-d} B(r\sqrt n)}{(2r)^n}
 \le C^n s^d .
$$
For the last inequality integrate $e^{-\|x\|^2/(2s^2)}$ over the first ball, where it is at least $e^{-n/2}$, and similarly for $r$. Choose a fixed small $s>0$. Cyclic stationarity and passage to the limit give $\mathbb E Y_0^2>0$.

## S3. Dependence and support

For a Lipschitz observation $f$ on a fixed finite set of coordinates, any finite sum of its translates with coefficients $u_j$ has Lipschitz constant at most $C_f\|u\|_2$ by Cauchy–Schwarz and bounded overlap. For every fixed sum this is valid also in the periodic samples for all sufficiently large periods. Thus (4S.4) bounds the variance of the sum in the limit by $C_f'\|u\|_2^2$. In particular for any square-integrable $g$ the correlations of the centered translates of $f$ with $g$ are square summable, by duality. These correlations tend to zero. Finite-coordinate Lipschitz functions are dense in $L^2$ by continuous approximation on compact sets and uniform cylinder approximation. Hence the limit is mixing for integer index shifts, so the suspension with uniform origin is ergodic for real translations, as in Section 1. For use with Section 4C we also have the almost sure continuous-observation law for every positive shift power. For Lipschitz cylinder tests the variance of an average of $N$ translates by that power is $O_f(1/N)$. First use summability along square lengths, then boundedness to fill in between squares, and finally uniform approximation. The same proof works to the left.

The one-site and finite-set conditional laws of $X$ have a useful property. Given all $Y$ and all other $X$, the density of $X_J$ on its cube for any finite set $J$ is positive, with a version satisfying
$$
  |\log f_J(x)-\log f_J(x')|\le C\|x-x'\|_1,\qquad
           e^{-C|J|}\le f_J\le e^{C|J|}.                      \tag{4S.5}
$$
In the finite laws this follows from (4S.3) because only $Y$ is linearly constrained. In passing to the limit first use an arbitrary nonnegative continuous weight depending on finitely many exterior coordinates and normalize by its expectation when positive. The resulting mixtures satisfy the same inequalities by integration, and so do their limits by uniform compactness of the densities on the fixed cube. For a direct conditional argument apply the resulting two-sided comparisons between normalized probabilities of small rational boxes to exterior tests, hence to exterior events by continuous approximation. They then hold conditionally almost surely for all such boxes at once. The bounds by volume give densities, and the ratios for averages over shrinking boxes give (4S.5), using the maximum $\ell^1$ distance between the two boxes. Equivalently one can construct the continuous version by taking limits of those averages at rational centers and extending by the same uniform modulus. The same argument with the base measure proportional to $e^{-x^2/2}$ in one coordinate gives log ratio oscillation $O(a)$ relative to that base.

Every finite-dimensional marginal of $Y$ has convex support. In fact the preimages of equal open balls about two support points have probabilities bounded away from zero for all large periods along the chosen subsequence. The midpoint inequality for the finite log-concave densities gives the same for the closed ball of that radius about their midpoint, since the midpoint of two points of the preimages projects into that ball. Pass to the limit using the closed ball and then shrink it. This proves midpoint convexity of the closed support, hence convexity. The mean is zero by the gauge and cyclic invariance, so every such support contains zero. Together with (4S.5) this gives **all** sequences $(X,0)$ with $|X_j|\le1/2$ in the joint support. A period of the positions would repeat the separations as in Section 1, an event of probability zero by (4S.5).

Now use (3.5), (3.8) and the boundary proof of (3.9) on the support. To spell out the extension, work before the origin shift. The proof of (3.1) uses the continuous-observation law just given. For (3.5) periodically repeat actual cells of the stationary sample, as in O4. The error on rays at $l$ steps from the seam is exponentially small in $l$ on compact upper half-plane sets by Section 3.2. This gives convergence of the expected periodic rates and derivatives, and the proof by twisted eigenvalue counts in Section 3.3 applies to those same repeated cells. Section 3.4 uses only the resulting identities and continuity on the support. In particular it works on a measurable zero set regardless of its interior. The constant and one-defect sequences in Section 4B all occur in this support with the very same transfers since $Y=0$. That proof now gives $\gamma(E)>0$ for Lebesgue-a.e. $E>0$ for every fixed nontrivial material in (2.1).

## S4. Quantitative quartic despite dependence

Let $\sigma^2$ be the variance under standard normal probability restricted and renormalized to $[-1/2,1/2]$. For the laws of this section,
$$
 \mathcal P_{F_b^2}(dq)=4a^2(\sigma^2+O(a))\,dq,\qquad 0<q<1,   \tag{4S.6}
$$
in the convention of (4F.1), with the error bounded in $L^\infty$, uniformly in $0\le b\le a$ and the choice of limit. In particular (4F.2) gives a strictly positive tested fourth-order term on every subinterval of $0<k<1/2$. For fixed layers, fixed nonzero contrast and every nonnegative smooth compactly supported $\varphi$ in $t>0$,
$$
 \int\varphi(t)\gamma(\kappa^2t^2)\,dt=
 \frac{\kappa^6 b^4\lambda^4 a^2}{2(1+2b\lambda)}
   \big(\sigma^2+O(a)\big)\int t^6\varphi(t)\,dt
        +O_\varphi(\kappa^7).                                \tag{4S.7}
$$
The bounded error inside the parentheses can depend on $\kappa$. These are two-sided estimates for the true exponent. A pointwise asymptotic or a limit of the density at zero is not used here.

To prove (4S.6), first work on the finite-volume section. Define $h(x)=1-\exp(x^2/2-1/8)$. This vanishes at both ends and $(h e^{-x^2/2})'=-x e^{-x^2/2}$. Integrate by parts in $X_i$ against $X_j-\mathbb E X_j$, with the extra weight $e^{-R}$. The result is
$$
 \operatorname{cov}(X_i,X_j)=\delta_{ij}\mathbb E h(X_i)
          -\operatorname{cov}(h(X_i)\partial_{X_i}R,X_j).
$$
The first expectation is $\sigma^2+O(a)$ by the one-coordinate comparison and the same identity for the base. The vector $h(X_i)\partial_{X_i}R$ is $Ca$-Lipschitz in Euclidean norm by (4S.3), including its variation in $Y$. Thus (4S.4) and Cauchy–Schwarz on arbitrary linear combinations bound the last covariance matrix by $Ca$ in operator norm. We obtain
$$
                     \operatorname{Cov}(X)=\sigma^2 I+O_{\rm op}(a).
$$
The complex vector of cell observables $B_j(p)$ in (2.3), centered or uncentered, differs from $-i e^{-ip} a X$ by a map of Lipschitz constant $O(a^2)$ modulo a constant, uniformly in $0\le2p\le1$. Indeed at fixed centers the separation derivative is $-i e^{-ip}+O(a)$ and the center derivative is $O(a)$ by the two individual position estimates of Section 2.3, before the center correction. The derivative of the center vector with respect to $(X,Y)$ has norm $O(a)$ by S2. Apply (4S.4) again, separately to real and imaginary parts. The Hermitian covariance matrix satisfies
$$
               \operatorname{Cov}(B(p))=a^2(\sigma^2 I+O_{\rm op}(a)).
                                                               \tag{4S.8}
$$
The same bounds hold on any finite block in the limit by taking principal submatrices and using continuity.

The cell primitives $F_j$ concatenate with zero values at the cuts and form a bounded stationary primitive after the common shift. Its mean is zero since $\int_0^1 F_j=-2c_j$ and $\mathbb E c_j=0$ by (4S.1). Its difference from $F_b$ in Section 4F is a translation-invariant constant, zero by ergodicity and the means. For integer length $N$ the Fourier amplitude at $q=2p$ of the squared primitive is therefore, up to a phase and bounded end pieces,
$$
                    (2/i)\sum_{j=0}^{N-1} e^{-iqj} B_j(q/2).
$$
The mean part of this sum is bounded uniformly on any compact subinterval of $(0,1)$. For the centered part use (4S.8) with squared coefficient norm $N$. The bounded errors vanish in the expected normalized square by Cauchy–Schwarz. Test on each compact subinterval by (4F.1) to get domination above and below by the claimed multiples of Lebesgue measure. This proves (4S.6) and the stated consequences.

**Numerical.** [check_chart.py](../scripts/check_chart.py) tests the dimension, nonlinear Fourier constraints, determinant, implicit derivatives, curvature, integration by parts and covariance comparison. The [importance sample](../data/check_chart.txt) uses $n=9$ with the uniform section as proposal, obtained by drawing uniformly in the enclosing Euclidean ball in the high-mode subspace and rejecting outside the box. The projected cube draws used for finite differences are only test inputs. The small-ball comparison is checked separately in [check_chart_loc.txt](../data/check_chart_loc.txt).

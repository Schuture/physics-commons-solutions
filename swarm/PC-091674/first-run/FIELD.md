# How far from the center must the camera see?

**Proved for a separate camera specification.** In [NOTES.md](NOTES.md) the ideal direct imager sees the whole line. Here let $n_{D,R}$ refer to a camera recording each position in $[-R,R]$, with just one additional symbol outside. All photons are charged and the number missing the sensor is known. Everything else, including the pupil, support and loss, stays the same. For fixed $0<\tau\le1/10$, uniformly in **both** $R\ge1$ and $0<\Delta\le1/4$ as $m\to\infty$,
$$
 \log n_{D,R}
 =2m\left[\log(m/\Delta)+\log^+(m/R)\right]
   +O_\tau(m+\log(m/\Delta)),\qquad \log^+ t=\max(0,\log t).
 \tag{H1}
$$
In particular, at fixed object width with $R=m^{\alpha+o(1)}$, $\alpha\ge0$, the ratio of this log cost to the quantum log cost tends to $2+2(1-\alpha)_+$. At fixed field and width the factor is **four**. In that case a quantum receiver recovers asymptotically four times as many coefficients at the same exposure. Indeed if $\log n_X\sim c_X m\log m$, monotone inversion gives $M_X\sim(\log n)/(c_X\log\log n)$ by substitution with any fixed small relative margins.

Even pixel counts suffice for (H1) with $O(m)$ equal bins on a chosen subinterval and one outside label. At the precision of relative $o(1)$ in the logs, $m+o(m)$ equal bins suffice across the whole range, matching the leading necessary number by [PORTS §1](PORTS.md). For a fixed field even (H1) with its stated error term holds with $m+o(m)$ bins on the whole sensor.

**Mechanism.** In the frequency representation, light from the object undergoes a finite Fourier transform from the small support, then a second finite Fourier transform onto the detector. A contrast orthogonal to low-degree polynomials *between* these transforms incurs two Taylor remainders. To overcome this in reconstruction the estimator fits that intermediate function. Orthogonality of its unfitted tail compensates for the cost of the second inverse when bounding bias.

## 1. A positive pair with two small factors

Let $d\sigma(z)=(1-|z|)\,dz$ on $[-1,1]$, of mass one. With
$$
 H_\mu(z)=\int e^{2i\Delta zu}\,d\mu(u),\qquad
 p_\mu(x)=\frac1\pi\int e^{-2ixz} H_\mu(z)\,d\sigma(z),
$$
the second formula is exactly the sinc camera by (14). It suffices for the converse to take $1\le R\le m$, since the full-field lower bound covers $R\ge m$.

Let $P$ be a real polynomial of degree at most $m$ and put $d\xi=P\,d\lambda$, where $d\lambda=du/2$. Impose zero mass and
$$
 \int z^j H_\xi(z)\,d\sigma(z)=0,\qquad j=0,\ldots,m-2.
$$
Each equation here is a single real constraint because $H_\xi(-z)=\overline{H_\xi(z)}$. The $m$ constraints on $m+1$ coefficients admit a nonzero solution. Normalize $\|P\|_{L^1(\lambda)}=1$. Take the two objects $\mu_\pm=\nu/2+\xi^\pm$ with $\nu$ the arcsine law and $\xi^\pm$ the positive and negative parts of $\xi$. Each is a probability density. By Parseval their Legendre target separation equals $\|P\|_{L^2(\lambda)}\ge1$.

Put $l=m-1\ge1$. By orthogonality, bounding the error of the Taylor polynomial of degree $l-1$ bounds $\|H_\xi\|_{L^2(\sigma)}$ by $(2\Delta)^l/l!$. In the second transform the same orthogonality removes the Taylor polynomial through degree $l-1$ of the exponential in $z$. Consequently
$$
 \sup_{|x|\le R}|p_{\mu_+}(x)-p_{\mu_-}(x)|
 \le B,\qquad B=\frac{(2\Delta)^l(2R)^l}{\pi(l!)^2}.
$$
Since $p_{\mu_-}\ge p_\nu/2\gtrsim\Delta^2/(1+x^2)$, the divergence $\int(p_{\mu_+}-p_{\mu_-})^2/p_{\mu_-}$ over the sensor is $O(R^3 B^2/\Delta^2)$. The missing probability differs by at most $2RB$ and the denominator for that label is at least $c\Delta^2/R$ by integrating on $[R,2R]$. This adds at most the same order. The product test in NOTES §7 therefore gives $n_{D,R}\gtrsim\Delta^2/(R^3 B^2)$, which proves the lower bound in (H1) by Stirling. This argument grants arbitrarily precise locations inside the sensor.

## 2. A stable finite fit from bin averages

Let $d\ge m$ be a polynomial degree and $1\le r\le\min(R,d/1024)$ an active half-field. Divide $[-1,1]$ in the variable $y=x/r$ into $J$ equal intervals. Denote by $\mathcal A H$ the vector of **averages** over these intervals of
$$
 (\mathcal K H)(y)=\pi^{-1}\int e^{-2iryz}H(z)\,d\sigma(z).
$$
For $J=4d$ and every complex polynomial $P$ of degree at most $d$, we claim
$$
 \|P\|_{L^2(\sigma)}\le C_1^d(d/r)^d\|\mathcal A P\|_2
 \quad\text{with }C_1=2^{24},
 \tag{H2}
$$
where the right norm is the Euclidean norm on the array. The same holds for $d<J\le4d$ provided
$$
 32^d 16^J (2ed/J)^J(r/d)^{J-d}\le1/2 .
 \tag{H3}
$$
For $J=4d$ the left side is at most $(32\cdot16^4 (e/2)^4/1024^3)^d<1/2$.

Here are the estimates. For $P=\sum a_j z^j$, $\sum|a_j|\le32^d\|P\|_{L^2(\sigma)}$. In fact $\|P(\cdot/2)\|_{L^2(\lambda)}\le\sqrt2\|P\|_{L^2(\sigma)}$ by the lower bound on the central weight. Expanding in Legendre polynomials and rescaling back gives the claimed bound since the coefficient sum in absolute values of $\sqrt{2j+1}P_j(2z)$ is at most $\sqrt{2j+1}\,8^j$ by [LOG_LAW.md](LOG_LAW.md), and $\sqrt2(d+1)8^d\le32^d$ for $d\ge1$. Pairing $P$ with itself implies
$$
 \max_{0\le j\le d}\left|\int z^j P\,d\sigma\right|
 \ge 32^{-d}\|P\|_{L^2(\sigma)} .
$$
The Taylor polynomial $Q$ of $\mathcal K P$ through degree $J-1$ thus has some coefficient of modulus at least $\pi^{-1}32^{-d}(r/d)^d\|P\|_{L^2(\sigma)}$, using $(2r)^j/j!\ge(r/d)^d$ through $d$.

Each coefficient of $Q$ is bounded by $16^J$ times the maximum modulus of its bin averages. Indeed its antiderivative vanishing at $-1$ is determined at $J+1$ equidistant nodes by summing the integrals, so the node values are bounded by twice that maximum. In Lagrange interpolation of the antiderivative, basis polynomial $i$ has absolute coefficient sum at most $2^J/[(2/J)^J i!(J-i)!]$ by multiplying its linear factors. Summing over $0\le i\le J$ gives at most $(2e)^J$. Differentiation costs a factor $J$ and $2J(2e)^J\le16^J$.

By Taylor's theorem $\|\mathcal K P-Q\|_\infty\le \pi^{-1}(2er/J)^J\|P\|_{L^2(\sigma)}$. By (H3) this is at most half the preceding lower bound for the largest bin average of $Q$ in modulus. This proves (H2) since $2\pi\,32^d16^{4d}\le C_1^d$. In particular the inverse on the image of the polynomial space exists. All calibrations below use the exact integrals for $\mathcal A$, with Taylor polynomials used only in the proof.

## 3. Reconstruction, noise and unmeasured detail

Choose, for large $m$,
$$
 d=m+\left\lceil\frac{100m}{\log m}\right\rceil,\qquad
 r=\min(R,d/1024),\qquad
 J=\min\left(4d,\ d+\left\lceil\frac{25d}{\log(d/r)}\right\rceil\right).
$$
Condition (H3) holds. For the second choice of $J$ bound its left side by $32^d(32e)^{4d}e^{-25d}<1/2$. For bin counts $N_i$ use the vector $Y_i=J N_i/(2rn)$, ignoring any positions outside $[-r,r]$. The total $n$ includes them. Then
$$
 \mathbb E Y=\mathcal A H_\mu,\qquad
 \mathbb E\|Y-\mathbb E Y\|_2^2\le (J/(2r))^2/n ,
$$
by summing binomial variances and using total probability at most one. Fit a polynomial $\widehat H$ of degree at most $d$ by minimizing $\|\mathcal A P-Y\|_2^2$. Use the real parts of the following linear functionals as estimates. With $a_j(u)=\sum_{l\le j} b_{jl}u^l$ set
$$
 \mathcal L_j(P)=\sum_{l\le j} b_{jl}\frac{l!}{(2i\Delta)^l}[z^l]P,\qquad 1\le j\le m .
$$
The vector $\mathcal L$ gives the target exactly on the degree-$d$ Taylor polynomial $H_d$ of $H_\mu$. By the coefficient bound in §2 and $\sum_l|b_{jl}|\le\sqrt{2j+1}\,4^j$, its operator norm on polynomials in $L^2(\sigma)$ is at most $2^{10d}(m/\Delta)^m$. In particular by (H2) the total variance is bounded by
$$
 \frac{1}{n}(J/(2r))^2 2^{68d}(m/\Delta)^{2m}(d/r)^{2d}.
 \tag{H4}
$$

For bias let $\Pi H_\mu$ denote its orthogonal projection in $L^2(\sigma)$ to degree at most $d$, and $E=H_\mu-\Pi H_\mu$. We have
$$
 \|E\|_{L^2(\sigma)},\ \|\Pi H_\mu-H_d\|_{L^2(\sigma)}
 \le (2e\Delta/d)^{d+1}.
$$
Use the Taylor remainder and the norm of the orthogonal projections. Since $E$ is orthogonal through degree $d$, expanding in $z$ in the second transform gives
$$
 \|\mathcal A E\|_2\le \sqrt J (2er/d)^{d+1}\|E\|_{L^2(\sigma)}.
$$
Applying the least-squares inverse, the factor $(r/d)^d$ here cancels the dangerous factor $(d/r)^d$ in (H2). Hence the bias in Euclidean norm is at most
$$
 2^{10d}(m/\Delta)^m
 \left[1+2^{24d}\sqrt J (2e)^{d+1}\right](2e\Delta/d)^{d+1}
 \le 2^{50d}(m/\Delta)^m(\Delta/d)^d .
$$
This tends to zero uniformly since $d/m\to1$ and $(d-m)\log m\ge100m$. Thus even in the presence of arbitrary higher moments it suffices to choose the ceiling of $2/\tau^2$ times the numerator of (H4) for all sufficiently large $m$. The log of this count gives (H1), since
$$
 d\log(d/r)=m\log^+(m/R)+O(m)
$$
by $d-m=O(m/\log m)$ and $R\ge1$.

For any sequence with $\log(m/R)\to+\infty$ the displayed bin choice already has $J=m+o(m)$, and eventually $r=R$. For the same bin asymptotics uniformly over the whole range, replace $r$ by $\min(r,d e^{-\sqrt{\log m}})$ and recalculate $J$ by the same formula. This adds at most $O(m\sqrt{\log m})$ to the log upper bound, negligible relative to the leading term in (H1). The label obstruction of PORTS §1 includes the outside label and applies at any fixed pixel locations. These pixel statements allow exact calibration and computation, with no claim of good numerical conditioning in floating point.

## 4. A sparse sensor can keep the full-field exponent

**Proved.** The cost of a restricted field differs from the cost of a small total sensitive length. Suppose only a fixed measurable subset of $[-R,R]$ of length at most $0<A\le1$ is active. Use one outside label for everything else. Minimize the threshold over such subsets and allow exact positions in the active set. For this experiment
$$
 \log n_{D,R,A}=
 2m\left[\log(m/\Delta)+\log^+(m/R)\right]+\log(1/A)
 +O_\tau(m+\log(m/\Delta)) .
 \tag{H5}
$$
The error is uniform also in $A$. For example, a unit length of detector split up across a field of radius proportional to $m$ can match the leading log photon cost of seeing the entire line. A contiguous unit interval at the origin loses the second factorial. The sparse design needs only counts at the sites and respects the same one-exposure constraint.

**Lower bound.** For $1\le R\le m$ use §1. Integrating only on the active set bounds the continuous divergence by $C A R^2 B^2/\Delta^2$. The outside term adds at most $C A^2 B^2$, since $p_{\mu_-}\le1/\pi$ leaves outside probability at least $1-1/\pi$. This gives the additional $\log(1/A)$ with the error in (H5).

When $R\ge m$, use the two densities of [LOG_LAW.md](LOG_LAW.md), and set $E=(2\Delta)^m/m!$. Their contrast has modulus at most $C(m+1)E/(1+|x|)$. Indeed the Fourier transform is supported on $[-2,2]$ and vanishes at its endpoints. It and its weak derivative have $L^1$ norms at most $C(m+1)E$ by the Taylor bounds there. Use inversion and one integration by parts. As the reference density is bounded below by $c\Delta^2/(1+x^2)$, the continuous divergence is bounded by $C A(m+1)^2 E^2/\Delta^2$, with the outside contribution of no larger order. This proves the other lower bound by the same test.

**Upper bound.** Use the array in §3, retaining only a strip of physical length $A/J$ at the center of each bin and measuring counts in those strips. In $\mathcal A$ average over the retained parts now. Estimate the averages using $Y_i=J N_i/(An)$. The total variance of this vector is at most $J^2/(\pi A n)$ since the detection probability is at most $A/\pi$. Thus (H4) holds with $(J/(2r))^2$ replaced by $J^2/(\pi A)$. Bias is unchanged in bound. These statements require only a new check on the interpolation inequality used in (H2).

For a real polynomial $Q$ of degree less than $J$, each strip average equals a value at some point in that strip. In the $y$ coordinate those points have successive gaps at least $1/J$ since $r\ge1$ and $A\le1$. Interpolation at the $J$ points bounds each coefficient by the maximum average in absolute value times
$$
 \sum_{i=0}^{J-1}\frac{(2J)^{J-1}}{i!(J-1-i)!}
 =\frac{(4J)^{J-1}}{(J-1)!}\le e(4e)^{J-1}.
$$
Apply this separately to the real and imaginary parts. Even twice this last factor is at most $16^J$, as needed. This proves (H5), and the same optional reduction to $m+o(m)$ pixels as in §3 still applies at relative log precision.


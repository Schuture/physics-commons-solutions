# 1. A random, exactly stealthy array of pairs

**Proved.** All results in this file are analytic. The rational arithmetic in [bounds.py](../scripts/bounds.py) is a check on the constants. We use angular frequencies and unit cells. The exact construction uses no finite box or removal of measured low modes.

## 1.1 The law

In one dimension fix $0<a\le 1/100$ and use independent $A_j$ uniform on $[a,2a]$, $j\in\mathbb Z$. Put two points in each cell, at
$$
 x_{j,\pm}=j+1/2+c_j\pm A_j.
 \tag{1.1}
$$
Finally translate the configuration by an independent uniform point of $[0,1)$. For $d=2,3$ use independent labels in all cells $j\in\mathbb Z^d$, the midpoint of the unit cube instead of $1/2$, offsets $(c_j\pm A_j)e_1$, and uniform translation modulo the cube. Use $0<a\le 1/(100\cdot 3^{d-1})$ in this higher-dimensional version. In all cases $|c_j|\le a/2$. Thus width $b\in(0,a]$ intervals or radius $\le a/2$ balls give separated, identical inclusions. Section 5 uses a different ensemble with a stronger conclusion about slab transmission.

Define $\chi(t)$ on $[-\pi,\pi]$ as the convolution on the real line of $\mathbf 1_{[-2,2]}$ with the probability density proportional to $\exp[-1/(1-u^2)]$ on $|u|<1$, zero elsewhere. Extend periodically. This $C^\infty$ function equals one on $[-1,1]$, vanishes for $3\le |t|\le\pi$ and is real analytic on each open transition. Write $\chi_d(t)=\prod_i\chi(t_i)$. Use the Fourier convention $\widehat f(t)=\sum_j f_j e^{-ij\cdot t}$, also for bounded sequences as distributions. Brackets $[m(D)]$ mean convolution with the Fourier coefficients of the indicated multiplier. In particular the forward shift has multiplier $e^{it}$ in dimension one.

With $m_n(c,A)=((c+A)^n+(c-A)^n)/2$, evaluated pointwise, take the unique fixed point in the specified ball of
$$
 c=-\sum_{n\ge2}\left[\chi_d(t)(-it_1)^{n-1}\right](D)\,
                 \frac{m_n(c,A)}{n!}.
 \tag{1.2}
$$
All multipliers here preserve real sequences. One can iterate from zero.

## 1.2 Quantitative bounds and locality

Write $\|f\|_{\mathcal A}$ for the sum of absolute Fourier coefficients on the circle. Cauchy–Schwarz gives
$$
 \|f\|_{\mathcal A}\le
 \left(\frac5{2\pi}\int_{-\pi}^\pi (|f|^2+|f'|^2)\,dt\right)^{1/2},
 \qquad \sum_{n\in\mathbb Z}(1+n^2)^{-1}<5 .
 \tag{1.3}
$$
The normalizing multiplier of the bump is at most $e^{4/3}$ by integration on $[-1/2,1/2]$. Thus $\|\chi'\|_\infty\le e^{1/3}<1.4$, $\|\chi'\|_2^2\le2.8$ and $\|\chi''\|_\infty<4.4$ (use $\sup_{u\ge1}u^2e^{-u}=4/e^2$). Consequently
$$
 \|\chi\|_{\mathcal A}\le 3,\qquad
 \|\chi(t)t^m\|_{\mathcal A}\le B_m=(m+2)3^m,\quad m\ge1 .
 \tag{1.4}
$$
Indeed after division by $3^m$ the bounds for the two terms with $\chi,\chi'$ on the right of (1.3) combine to $0.9\sqrt{2+2.8}<2$, using $\int_{-3}^3 (|t|/3)^{2m}dt\le 2$. Differentiating $t^m$ costs at most $0.9m\sqrt{2/3}$. The transverse factors multiply the bound by at most $3^{d-1}$.

Here and below set $h=5a/2$. At $a=1/100$,
$$
 \sum_{n\ge2} B_{n-1}h^n/n!<0.00291,\qquad
 L=\sum_{n\ge2} B_{n-1}h^{n-1}/(n-1)!<0.24.
 \tag{1.5}
$$
These inequalities follow by summing the exponential series, or through $n=20$ with twice the next term for the tail. By scaling the first bound divided by $a$, and the second, both decrease at least linearly with $a$. This proves invariance of the ball and contraction even with the transverse factors. The derivative in the labels is obtained by the Neumann series for the linearized equation. Its row sums in absolute value are at most $0.24/(1-0.24)<0.32$.

We give some detail about rapid locality, used for long products below. For every fixed $m$, changing the inputs changes $c_j$ by at most $\sum_l H(j-l)|\Delta A_l|$ with one nonnegative kernel $H$ having finite moments of every order and mass at most $0.32$. For the right side of (1.2), a common majorant for changes of either input is the sum $K_0$ of the absolute convolution kernels weighted by $h^{n-1}/(n-1)!$. It has mass at most $0.24$ and all moments finite by differentiating the smooth multipliers, whose fixed-order derivative bounds are polynomial in $n$ times an exponential. Take $H=\sum_{r\ge1}K_0^{*r}$. The $m$th absolute moment of a convolution power is bounded by $r^m\|K_0\|_1^{r-1}$ times the corresponding moment, by the triangle inequality and convexity for integers $m\ge1$. This also proves the same locality for the constructions below using smooth convolutions, analytic functions on a neighborhood of the ranges, sums with these derivative bounds and products of bounded functions. For periodized labels the kernels are simply summed over their translates by the period. We call such a variable rapidly local. Uniform approximation by functions of the labels in a box of radius $R$ has error $O_M((1+R)^{-M})$ for every $M$. Two bounded variables with this approximation have covariances of that decay by using disjoint boxes. All these statements concern label dependence, not independence of positions.

## 1.3 Stealth, stationarity and disorder

For any labels, in the interior of the frequency cube $(-1,1)^d$ the transform of the point comb minus twice Lebesgue measure vanishes as a distribution. To see this, expand
$$
 e^{-it_1c_j}\cos(t_1 A_j)=
 1-it_1\left(c_j+\sum_{n\ge2}(-it_1)^{n-1}m_n(c_j,A_j)/n!\right).
 \tag{1.6}
$$
After summing against $e^{-it\cdot j}$ the bracket vanishes there by (1.2). The constant gives just the forward lattice atom on this cube, with the prefactor two and the harmless midpoint phase. The expansions hold against smooth compactly supported tests by the factorial bounds on any finite number of derivatives and absolute summation of Fourier coefficients of tests. Multiplying by a common shape transform and translating preserve the zero. Thus the centered linear statistics for tests in the gap are identically zero, including in mean square, which is the asserted structure-measure gap with $K=1$. This is also a direct certificate for the two-phase indicator. The same argument on a periodic grid gives exact zeros for the discrete nonzero harmonics in the gap.

The construction commutes with integer shifts. Random origin gives stationarity and ergodicity under the full translation group. Indeed an invariant event is independent of the origin modulo null sets and shift invariant on the independent labels, hence trivial by approximation with finite-coordinate events. The intensity is two. In each realization the pairs are recoverable by their short distances, and each $A_j$ can be read off from a pair. A period would map the separated clouds about the cell midpoints to one another by a common integer index shift (the deviations are less than $1/4$ even in differences). This would repeat the independent labels, an event of probability zero by countability. Thus there are independent continuous degrees of freedom at positive density, also for $d>1$. This is disorder with a lattice reference. It retains Bragg peaks outside the protected region. For example the mean of the per-cell amplitude at $2\pi e_1$ before the common translation is nonzero. The hypothesis here is a spectral gap around zero and statistical homogeneity. A requirement of no Bragg peaks at *any* nonzero wave vector would be an additional restriction.

**Numerical.** [Small-sample checks](../data/check_1d.txt) use direct sums as well as FFTs. The bound (1.5) and derivative estimates are also checked by [rational arithmetic](../data/bounds.txt).

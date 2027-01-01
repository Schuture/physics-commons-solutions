# The crossover at exponentially small widths

**Proved.** For the camera residual in [NOTES.md](NOTES.md) there is a single continuous function $\Phi$ such that, uniformly in $0<\Delta\le1/4$,
$$
 \log r_m(\Delta)=(m-1)\Phi\!\left(\frac{\log(1/\Delta)}{m-1}\right)+o(m).
 \tag{X1}
$$
This gives the linear-in-$m$ term throughout the crossover in addition to the constant-factor Gram recipe in the main result. This appendix is optional for (1)–(2) of NOTES. The form of $\Phi$ comes from a lattice of reciprocal integers. Odd integers and even integers have different statistical weights. We derive the resulting two density constraints below. For background on lattice constraints in orthogonal polynomial asymptotics in another setting see [Van Assche and Van Baelen, §3](https://arxiv.org/pdf/1910.12518#page=6).

For $\alpha\ge0$, maximize
$$
 \mathcal I(\eta)+\alpha\int f_o,\qquad
 \mathcal I(\eta)=\iint\log|x-y|\,d\eta(x)d\eta(y),\qquad d\eta=(f_o+f_e)dx
$$
over mass-one measures with
$$
 0\le f_o(x), f_e(x)\le 1/(2x^2).
$$
All integrals with no endpoints are over $\mathbb R$ or its square. Denote the maximum by $F(\alpha)$ and the optimizing odd mass by $q(\alpha)=\int f_o$ for $\alpha>0$. The total optimizing measure is unique. Equivalently the optimal odd density at positive $\alpha$ is the pointwise minimum of the total density and $1/(2x^2)$. Then
$$
 \begin{aligned}
 \Phi(\alpha)&=F(\alpha)-F(0)-\tfrac12\alpha q(\alpha),\qquad \Phi(0)=0,\\
 \Phi(\alpha)&=\alpha/3+O(\alpha^{3/2})\quad(\alpha\downarrow0),\\
 \Phi(\alpha)&=\alpha/2-\log 2+o(1)\quad(\alpha\to\infty).
 \end{aligned} \tag{X2}
$$
The formula on the first line is for positive $\alpha$. Here $\Phi$ is nondecreasing and $1/2$-Lipschitz. The small-argument error uses the stronger bound (F1) of [FRINGES.md](FRINGES.md). In particular, when $\log(1/\Delta)\gg m$,
$$
 \log r_m(\Delta)=\tfrac12\log(1/\Delta)-(m-1)\log 2+o(m).
$$

## 1. Reciprocal integers from camera fringes

In this appendix use $n=m-1$ for the polynomial degree, and write $D=H/z$ as in (F3). At the precision of (X1), one can minimize instead
$$
 \frac12\int_{-1}^1 |D|^2\,dz+
 \Delta^{-1}\int_0^1 |D(z)-D(z-1)|^2\,dz
 \tag{X3}
$$
over real polynomials of degree $n$ with leading coefficient $\sqrt2\,2^n$. Both forms are invariant under reflection and it suffices to use parity $n$. The minimum in (X3) differs from $r_m^2$ by at most polynomial factors in $n$, uniformly in $\Delta$. Indeed, on $[0,1]$ for every degree $\le n$ polynomial $P$, $\|(WP)'\|_2$ with $W=z(1-z)$ is equivalent to $\|P\|_2$ up to such factors. The lower bound follows from $2\int W |P|^2$ in the integration-by-parts formula of FRINGES and removal of intervals of length $c/(n+1)^2$ adjacent to the endpoints using the Legendre sup bound there. For the upper bound expand in shifted Chebyshev polynomials. Each coefficient is at most twice the sup norm, and each basis function has derivative bounded by $2n^2$ by differentiating its cosine representation. Apply these facts also to the polynomial $D(z)-D(z-1)$.

Expand $D$ on $[-1,1]$ into a period-two Fourier series with coefficients $b_k$. Then (X3) is
$$
 \sum_{k\in\mathbb Z}(1+4\Delta^{-1}\mathbf 1_{k\ {\rm odd}})|b_k|^2.
$$
The squared difference is periodic with period one under the periodic extension. The coefficient $b_0$ can be made zero by choosing the constant. For $k\ne0$ repeated integration by parts gives
$$
 b_k=(-1)^{k+1}\sum_{j=1}^n
 \frac{D^{(j-1)}(1)-D^{(j-1)}(-1)}{2(i\pi k)^j}.
$$
As a function of $x_k=n/k$, after removing the alternating sign and phase $i^{-n}$ this is a real polynomial of parity $n$, zero at zero, with leading coefficient
$$
 a_n=\sqrt2\,2^n n!/(\pi n)^n .
$$
All such lower coefficients are available because the endpoint differences are triangular with nonzero diagonal in the coefficients of degrees $1,\ldots,n$. Thus the minimum equals
$$
 a_n^2 h_{n-1,n},\qquad
 h_{j,n}=\min_{P\ {\rm monic},\ \deg P=j}
  \sum_{k\ne0} x_k^2 e^{n\alpha_n\mathbf 1_{k\ {\rm odd}}}|P(x_k)|^2,\qquad
 \alpha_n=\frac1n\log(1+4/\Delta).
 \tag{X4}
$$
The monic optimizer automatically has parity $j$ by symmetry and uniqueness. The factor $x_k^2$ is from the zero at zero.

## 2. Determinant limit

Let $Z_{N,n}$ be the Gram determinant of degrees $0,\ldots,N-1$ in the discrete norm of (X4). By elimination and expansion of a Vandermonde determinant,
$$
 Z_{N,n}=\prod_{j=0}^{N-1}h_{j,n}
 =\sum_{\substack{S\subset\mathbb Z\setminus\{0\}\\|S|=N}}
  \prod_{k\in S}x_k^2 e^{n\alpha_n\mathbf 1_{k\ {\rm odd}}}
  \prod_{k<l\ {\rm in}\ S}(x_k-x_l)^2 .
$$
The formula holds by finite truncation since all moments exist at each $n$ and the terms are nonnegative. If $N/n\to c>0$ and $\alpha_n\to\alpha<\infty$, then
$$
 \lim n^{-2}\log Z_{N,n} =
 F_c(\alpha)=c^2\big[F(\alpha/c)-\log c\big]. \tag{X5}
$$
Here $F_c$ is the same optimization with total mass $c$. The scaling formula follows by multiplying mass by $c$ and dividing coordinates by $c$, which preserves the two density constraints.


We justify the optimization and limit. For measures of bounded total mass under the caps, the mass outside $[-R,R]$ is at most $2/R$ and the integral of $\log(1+|x|)$ there is $O((1+\log R)/R)$ for $R\ge2$. The same holds for empirical measures of mass $1/n$ per distinct node because at most $2n/R$ nodes have $|x_k|>R$. Integrate this tail bound to get the logarithmic one. This gives tightness and controls all positive logarithmic tails by $\log(1+|x|)+\log(1+|y|)$. For weak limits of empirical pairs the caps follow away from zero by Riemann sums, since each parity of $k/n$ has limiting density $1/2$ and $x_k$ is its reciprocal. The only possible additional atom is at zero.

Truncating the kernel below at $\log\delta$ gives a continuous kernel, integrable uniformly at infinity by the preceding estimates. This proves upper semicontinuity after taking $\delta\downarrow0$. On empirical measures one omits the diagonal and the fixed-truncation discrepancy for doing so is $O(N|\log\delta|/n^2)$. Any limiting atom would give energy $-\infty$. The continuum supremum is finite above and bounded below by a finite-energy pair, for instance two densities supported on an interval sufficiently near zero with finite constant densities. Consequently maximizing sequences have weakly convergent subsequences attaining the maximum without atoms. For the determinant upper bound, bound the summand after removing $\prod x_k^2$ by its supremum. The sum of the removed products is at most $(\sum_{k\ne0}x_k^2)^N=(C n^2)^N$. Applying the weak limit argument to configurations approaching that supremum gives the upper bound in (X5).

For the lower bound one may first use continuum pairs compactly supported away from zero with strict slack $f_o,f_e\le(1-\epsilon)/(2x^2)$ for some $\epsilon>0$. They approximate the optimum in value. Indeed restrict a maximizer to $\delta<|x|<R$ and restore total mass by the scaling used in (X5). The energy converges by absolute log integrability for this finite-energy pair. Finally shrink coordinates by $1-\epsilon$ without changing mass. This creates the stated slack and costs only $-c^2\log(1-\epsilon)$ in energy.

In the variable $y=1/x$ these two densities are at most $(1-\epsilon)/2$. Allocate $N$ points between parities with counts divided by $n$ converging to the corresponding masses, assigning zero points to a zero mass. In each positive-mass part take mid-quantiles at equal probability steps. Their separations are at least $2/[n(1-\epsilon/2)]$ for large $n$ by the density bound. Round to the nearest $k/n$ of the specified parity. This has error at most $1/n$, giving distinct nodes within a parity, and nodes of different parities are automatically distinct. After inversion all selected nodes are in a fixed compact set away from zero and have gaps at least $c'/n$. The empirical pair converges weakly by the quantile construction. Its off-diagonal log energy converges as well. For each point, distances to neighbors on either side are at least $c'j/n$ at rank $j$ on that side, so the sum of the negative logs within distance $\delta<1$ divided by $n$ is at most
$$
 \frac2n\sum_{1\le j\le n\delta/c'}\log\frac n{c'j}
 \le C\delta(1+|\log\delta|)
$$
by integral comparison. The factors $x_k^2$ have bounded logarithms on this set. The single term from this configuration proves the lower bound in (X5).

### Uniqueness and differentiability

The energy is strictly concave on finite-energy measures of fixed mass. For completeness, use
$$
 -\log|x-y|=\frac12\int_0^\infty
   \frac{e^{-t(x-y)^2}-e^{-t}}{t}\,dt .
$$
On a finite subinterval of positive $t$ the integrated negative log kernel on the right is convex as a quadratic form on measures of fixed mass, since the Gaussian is positive definite. In fact its quadratic form on a nonzero difference of finite measures is strictly positive by the Fourier representation with positive Gaussian weight and uniqueness of the Fourier transform. The constant cancels on differences. Exhaust $(0,\infty)$ by subintervals containing $[1,2]$. Positive and negative parts of the pointwise kernel have fixed sign according to whether $|x-y|$ is below or above 1. The negative part of the negative log is integrable by the tail bound. Passing to the limit on the two measures and their average therefore gives strict concavity for $\mathcal I$, with a strict gap already contributed by $[1,2]$ if the measures differ.

It follows that the maximizing total measure is unique, and with positive $\alpha$ its split is uniquely fixed by filling the odd density first. Maximizers at neighboring $\alpha$ converge weakly to this pair by the same compactness and upper semicontinuity, since the value varies at most by the change in $\alpha$ for unit mass. Thus $F'(\alpha)=q(\alpha)$ for positive $\alpha$, by bounding difference quotients between the optimizing odd masses at the two arguments. Formula (X5) for $F_c(\alpha)$ is differentiable in $c>0$ also for $\alpha=0$ with that argument held fixed.


## 3. Extracting the last degree

An $o(n^2)$ estimate of the logarithm of the determinant alone would not justify differencing consecutive values. For $1\le l\le n$ we also have
$$
 h_{j+l,n}\le (C n/l)^{2l} h_{j,n} . \tag{X6}
$$
Multiply the minimizing polynomial by a monic polynomial vanishing at $x_{\pm k}$ for $1\le k\le s=\lfloor l/2\rfloor$, using one additional zero at zero when $l$ is odd. On the remaining nodes its absolute value is at most
$$
 \prod_{k=1}^s(n/k)^2\ \cdot\ [n/(s+1)]^{l-2s}
 \le (C n/l)^l
$$
by pairing the factors and bounding the factorial. This proves (X6) uniformly in the exponential weights.

Take $r=\lfloor\epsilon n\rfloor$ with fixed $0<\epsilon<1/2$. Compare $\log h_{n-1,n}$ to the averages over the $r$ degrees starting at $n$ and ending at $n-1$, respectively. Writing $Z_j=Z_{j,n}$, (X6) gives
$$
 \frac{\log Z_{n+r}-\log Z_n}{r}-Cr\log(Cn/r)
 \le\log h_{n-1,n}
 \le \frac{\log Z_n-\log Z_{n-r}}{r}+Cr\log(Cn/r).
$$
Divide by $n$, let $n\to\infty$ and then $\epsilon\downarrow0$. For any sequence with $\alpha_n\to\alpha<\infty$ this gives
$$
 \lim n^{-1}\log h_{n-1,n}
 =\left.\partial_c F_c(\alpha)\right|_{c=1}
 =2F(\alpha)-1-\alpha q(\alpha),
$$
with the last term zero at $\alpha=0$. Since $n^{-1}\log a_n\to\log(2/(\pi e))$, (X4) determines $n^{-1}\log r_m$. Its limit at $\alpha=0$ is zero by (4) of NOTES. Subtracting this value gives exactly (X2)'s first formula. The difference between $\alpha_n$ and $\log(1/\Delta)/n$ is $O(1/n)$ in this regime.

## 4. Uniformity and the two ends

As a function of $L=\log(1/\Delta)$, $\log r_m$ is nondecreasing and $1/2$-Lipschitz by (3), since the two terms in the norm are nonnegative. The limit $\Phi$ has the same properties in its own argument. This proves uniform convergence on bounded intervals of $L/n$, also directly from the sequential limit above. Taking $L=\alpha n$ for small fixed $\alpha>0$ in (F1) of FRINGES gives the behavior as $\alpha\downarrow0$ in (X2).

For the large-argument end, $F(\alpha)-\alpha$ decreases to $F(0)-\log 2$. Indeed restricting to odd mass one imposes the halved total density cap, whose optimum is exactly $F(0)-\log 2$ by shrinking the unconstrained-by-parity optimizer at zero by $1/2$. This gives the lower bound. Since $\mathcal I\le F(0)$ for unit mass, the optimizing odd mass tends to one. Compactness and upper semicontinuity along such optimizing sequences give the reverse bound. Now $1-q(\alpha)$ is nonnegative, decreasing by convexity of $F$, and integrable near infinity by the finite limiting difference. Thus $\alpha(1-q(\alpha))\to0$, by integration over $[\alpha/2,\alpha]$. This proves (X2).

For any sequence with $L/n\to\infty$, $\log r_m-L/2$ is bounded below by $\log f_m$ from FRINGES §1, which divided by $n$ tends to $-\log 2$. It is nonincreasing as a function of $L$. Bounding it above by its value at $L=A n$ for any fixed positive $A$, taking the upper limit after dividing by $n$ and then sending $A\to\infty$, gives the same limit. This proves (X1) uniformly, including unbounded $L/n$.


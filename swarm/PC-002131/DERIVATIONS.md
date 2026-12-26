# Derivations and numerical checks

These notes support §§2–3 of [the solution](solution.md). Part A concerns counts of peaks at any fixed cadence. Parts B and C concern branching controls. In particular, the size in C sums all individuals between visits to zero. It is a different observable from the peak count in A.

## A. Capacity and the order of limits

Write $w=\Delta t/\delta t_s$ and consider the half-open span of $D$ bins. Two different maxima have at least one below-or-equal-cutoff sample between them, even when one excursion crosses a bin boundary. In a block of $M$ sample indices the distance from first to last is at least $2(S-1)$ and at most $M-1$, in sample units. Nonempty bins also require at least $D$ events. For integer $w$ this gives

$$
 D\le S\le\left\lfloor\frac{wD+1}{2}\right\rfloor.
$$

For a real width use the actual number of sample indices in the span, at most $\lceil wD\rceil$. Thus $S/D$ lies between 1 and a constant depending only on $w$. If arbitrarily large durations have positive probability, taking conditional expectations and then log ratios gives

$$
 \lim_{d\to\infty}\frac{\log E[S\mid D=d]}{\log d}=1
$$

along that support. This statement does not require a differentiable local slope or a scaling relation. For instance, $w=1$ gives only single-bin events and there is no such limit to estimate. For fixed integer $w$ the survival probabilities also satisfy
$\Pr(D\ge x)\le\Pr(S\ge x)\le\Pr(D\ge(2x-1)/w)$.
Hence if both marginal survivals have asymptotic power indices, those indices must agree. The inequalities alone give no constraints of this kind on slopes over a fixed short interval as $w$ grows with $m$. The same reasoning for $L$ channels permits at most $L\lfloor(M+1)/2\rfloor$ peaks in the span.

## B. What a fit to an exact Poisson lineage measures

Let $T$ count occupied generations starting with the founder. For offspring generating function $f$ put $H_k(v)=E[v^{S_{\rm true}}\mathbf{1}_{T\le k}]$. Conditioning on the first generation gives $H_0=0$ and $H_{k+1}=v f(H_k)$. For $f(x)=\exp(m(x-1))$ this yields

$$
 p_k=\Pr(T>k)=1-H_k(1),\qquad
 p_0=1,\quad p_{k+1}=1-\exp(-mp_k).
$$

In particular $\Pr(T=d)=p_{d-1}-p_d$. For $B_k=H'_k(1)$ we have $B_0=0$ and $B_{k+1}=(1-p_{k+1})(1+m B_k)$. Thus the exact conditional size is $(B_d-B_{d-1})/(p_{d-1}-p_d)$. The two regressions in [lineage_reference.csv](data/lineage_reference.csv) give each integer duration equal weight.

### Duration projection

The population MLE for a zeta law on $d\ge2$ equates $-\partial_b\log\zeta(b,2)$ to

$$
 E[\log T\mid T\ge2]=\log 2+\frac{1}{p_1}
 \sum_{k=2}^{\infty}p_k\log(1+1/k).
$$

This follows by writing $\log T$ as a telescoping sum. For $m\le 1$,
$1/(1-e^{-x})\ge1/x+1/2$ for $x>0$ (equivalently $\tanh(x/2)\le x/2$), so $p_k\le2/(k+2)$. After $K$ terms indexed through $K$, the omitted contribution is at most $2/((K+1)p_1)$, by summing $2/[k(k+2)]$. The additional bound $p_{K+j}\le m^j p_K$ gives $mp_K/[(K+1)(1-m)p_1]$ for $m<1$.

[calibrate.py](calibrate.py) uses the smaller applicable bound. It solves at both endpoints because the model mean log decreases with $b$ (derivative equal to minus its log variance). For each $d$, $p_d/p_1$ is compared with $\zeta(b,d+1)/\zeta(b,2)$. The latter decreases with $b$ by the monotone likelihood ratio. At the end of the KS grid both upper bounds on survival are below a lower bound on the distance already attained. The remaining points cannot increase the maximum. The table gives midpoints and widths of the resulting numerical ranges. These widths quantify truncation alone. At $m=1$ and $K=2{,}000{,}000$ the widths are below $9\times10^{-7}$ for the exponent and $4\times10^{-7}$ for KS. The code uses double precision, a five-point log-zeta derivative with step $10^{-4}$ and a scalar root solve.

For fixed finite fitting ranges the model normalizer is the discrete sum over **all** integers in the range, including unobserved ones. The population fits for size use the Borel law, and those for duration use the differences of $p_k$ above. These checks involve no simulated sample and no fitted lower cutoff.

### Size projection

There is also a way to compute the population log moment of a Borel size without a large-size cutoff. Write $G(t)=E[e^{-t S_{\rm true}}]$. For $0<m\le1$ the lineage dies out almost surely. By the branching recursion, $G(t)=e^{-t+m(G(t)-1)}$. Integrating $(e^{-t}-e^{-nt})/t$ on the positive half-line gives $\log n$ (integrate $e^{-xt}$ first in $x$ from 1 to $n$). All integrands are nonnegative. By changing variables to $u=1-G(t)$, hence $t=-\log(1-u)-m u$, we get

$$
 E[\log S_{\rm true}]
 =\int_0^\infty\frac{e^{-t}-G(t)}{t}\,dt
 =\int_0^1\frac{(e^{mu}-1)(1-m+mu)}{-\log(1-u)-mu}\,du .
$$

The integrand tends to $m$ at zero for $m<1$ and to 2 at criticality. At the other endpoint it tends to zero. To condition on $S_{\rm true}\ge3$, subtract $m e^{-2m}\log 2$ from this moment and divide by $1-e^{-m}-me^{-2m}$. Solve the log-zeta score equation as for duration, with lower cutoff 3. The code uses adaptive quadrature with a Taylor evaluation of the denominator near zero. The reported quadrature error is an estimate, distinct from the analytic remainder bounds for duration. The direct Borel log-probabilities at $m=0.95$ give an additional numerical check of the moment.

For the unbounded size KS the program evaluates the Borel and model CDFs in blocks until both remaining tails are smaller than the distance already attained. At any larger integer the absolute difference is bounded by the larger remaining tail. The column giving the last inspected integer thus concerns the KS evaluation only. The likelihood uses the integral over the full law.

## C. Discrete renewal argument for the zero-threshold control

This is a derivation for critical branching **started at zero** with Poisson immigration, in the context of [Pakes](https://doi.org/10.1017/S1446788700010375) and [Zubkov](https://doi.org/10.1137/1117018). We assume $E\xi=1$, $0<2a=\operatorname{Var}\xi<\infty$ and finite third moment, as for the three critical offspring distributions considered here. Set $\kappa=h/a$. The exponents below one in drive are the familiar ABBM values described by [Colaiori, §§2.4.4 and 4.3, Eq. (64)](https://arxiv.org/pdf/0902.3173). The calculation below works directly with the discrete return process.

Let $R=\inf\{n\ge1:X_n=0\}$ and let $A=\sum_{j=1}^R X_j$ on $R<\infty$. A positive life period has length $R-1$ and area $A$ conditional on $R>1$. Dropping the immediate return and conditioning on finite return only change constants in the tails below. Define

$$
 q_k(\lambda)=1-H_k(e^{-\lambda}),\qquad
 u_n(\lambda)=E_0[e^{-\lambda\sum_{j=1}^n X_j}\mathbf1_{X_n=0}].
$$

An immigrant $k$ generations before $n$ must belong to a lineage of duration at most $k$ for $X_n=0$. Multiplying the Poisson generating functions for all immigration times and decomposing at the first return gives the exact identities

$$
 u_0=1,\qquad u_n(\lambda)=\exp\left[-h\sum_{k=0}^{n-1}q_k(\lambda)\right],
 \quad U(z,\lambda)=\sum_{n\ge0}z^n u_n(\lambda),
 \quad F(z,\lambda)=E_0[z^R e^{-\lambda A}\mathbf1_{R<\infty}]=1-\frac{1}{U(z,\lambda)} .
$$

For $m<1$, taking $n\to\infty$ in $u_n(0)$ instead gives the stationary zero fraction $\exp(-h\sum_{k\ge0}p_k)=\exp(-hE[T])$.

### C.1 Duration

At criticality $p_k=q_k(0)$ tends to zero by the generating function recursion and strict convexity. Taylor expansion gives $p_{k+1}=p_k-a p_k^2+O(p_k^3)$. Reciprocal increments are $a+O(p_k)$, first giving $p_k\sim1/(ak)$ and then $p_k=1/(ak)+O(\log k/k^2)$. Consequently $u_n(0)\sim Cn^{-\kappa}$ with $0<C<\infty$.

For $0<\kappa<1$, summing at $z=e^{-s}$ by a Riemann sum gives $U(e^{-s},0)\sim C\Gamma(1-\kappa)s^{\kappa-1}$. Thus $1-F(e^{-s},0)$ varies as $s^{1-\kappa}$ and the survival exponent is $1-\kappa$, using C.3 below.

For $\kappa>1$ put $U_*=U(1,0)<\infty$. There is a nonreturn probability $1/U_*$. In this case
$\Pr(R=n)\sim u_n(0)/U_*^2$.
To see the constant, condition on $X_n=0$ and first forbid returns in the first $K$ and last $K$ interior times. For fixed $K$ the probability of passing both restrictions tends to $\Pr(R>K)^2$. Indeed, expand by inclusion-exclusion. Each specified set of zeros contributes a product of $u_j(0)$ for the successive gaps, divided by $u_n(0)$. The middle gap has length $n-O(K)$, so its factor divided by $u_n(0)$ tends to one. The two remaining products give the same no-return probability at either end after summation. The conditional probability of any middle zero is bounded by

$$
 \sum_{K<j<n-K}\frac{u_j(0)u_{n-j}(0)}{u_n(0)}
 \le C'\sum_{j>K}u_j(0).
$$

Here one splits at $n/2$ and uses $u_n(0)\sim Cn^{-\kappa}$. Sending $K$ to infinity gives the stated constant. This is a finite-return mass exponent $\alpha_{\rm ex}=\kappa$, separate from the mass at infinity.

### C.2 Area

Set $r=\sqrt{a\lambda}$. Since $0\le f'(v)\le1$ on $[0,1]$, the recursion
$q_{k+1}=1-e^{-\lambda}f(1-q_k)$ gives
$0\le q_k(\lambda)-p_k\le k\lambda$ by induction. For $rk\to s>0$,

$$
 \frac{a}{r}q_k(\lambda)\ \longrightarrow\ \coth s .
$$

Here are details of the small-step limit. Linearly interpolate $x_r(rk)=a q_k(\lambda)/r$. On compact subintervals of $(0,\infty)$ the preceding bounds make $x_r$ bounded, and Taylor expansion gives
$x_r(r(k+1))-x_r(rk)=r(1-x_r(rk)^2)+O(r^2)$ uniformly there. Equicontinuity gives subsequential limits on all such intervals. Summing the increments shows that each limit solves $x'=1-x^2$ with $1/s\le x(s)\le1/s+s$. The singular behavior at zero selects $x(s)=\coth s$ uniquely. Integrating the difference with $1/s$ now gives, for $rn\to s$,

$$
 \frac{u_n(\lambda)}{u_n(0)}
 \longrightarrow
 \exp\left[-\kappa\int_0^s(\coth v-1/v)\,dv\right]
 =\left(\frac{s}{\sinh s}\right)^\kappa.
$$

The omitted sum for $rk<\delta$ is $O(\delta^2)$ by the $k\lambda$ bound. Two different Riemann sums result.

* If $0<\kappa<1$,
$$
 U(1,\lambda)\sim C r^{\kappa-1}\int_0^\infty(\sinh s)^{-\kappa}ds.
$$
Near zero use $u_n(\lambda)\le u_n(0)$. For $n>1/r$, every $q_k(\lambda)$ exceeds or equals its limit $1-E[e^{-\lambda S_{\rm true}}]\sim r/a$ by the fixed point equation. The terms beyond $1/r$ are therefore bounded by $C'r^\kappa e^{-c rn}$ for some $c>0$.

* If $1<\kappa<3$,
$$
 U_*-U(1,\lambda)\sim C r^{\kappa-1}
 \int_0^\infty s^{-\kappa}\left[1-(s/\sinh s)^\kappa\right]ds.
$$
Indeed $0\le u_n(0)-u_n(\lambda)\le C'n^{-\kappa}\min(1,\lambda n^2)$ for $n\ge1$. This supplies an integrable bound at both ends precisely in the indicated range.

Inserting these estimates into $F$ shows that $F(1,0)-F(1,\lambda)$ is asymptotic to a positive constant times $\lambda^{|1-\kappa|/2}$ in the two stated ranges. This gives a finite-return area survival exponent $|1-\kappa|/2$.

### C.3 Interpreting the indices

For a finite positive measure on nonnegative $V$, if its Laplace transform satisfies $L(0)-L(s)\sim B s^\beta$ with $0<\beta<1$, then its tail is asymptotic to $B x^{-\beta}/\Gamma(1-\beta)$. Indeed $(L(0)-L(s))/s$ is the Laplace transform of the tail. [Karamata's Tauberian theorem](https://encyclopediaofmath.org/wiki/Karamata_theory) gives the asymptotic integral of the tail, $B x^{1-\beta}/\Gamma(2-\beta)$. Bounding the monotone tail between the slopes of that integral on $[x/b,x]$ and $[x,bx]$, then taking $b\downarrow1$, gives the assertion.

In quoting a density exponent we add one to the survival exponent. This is valid for counts per unit width in fixed-ratio intervals $[x,bx]$, $b>1$. A pointwise mass asymptotic need not follow from this argument alone. Nor does dividing the two survival indices establish a conditional-mean law. The calculation does not pass through the marginal case $\kappa=1$, prove a uniform subcritical crossover or describe noisy excursion maxima.

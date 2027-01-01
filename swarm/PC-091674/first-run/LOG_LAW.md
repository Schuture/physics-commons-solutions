# A short independent proof of the log thresholds

**Proved.** In the normalization of [Tsang, Eqs. 21 and 24](https://arxiv.org/pdf/2010.11084v4#page=4), let $\mu$ be any probability density on $[-1,1]$. Write $a_j=\sqrt{2j+1}P_j$, $P_j$ the Legendre polynomial with $P_j(1)=1$. The target is $\int (a_1,\ldots,a_m)d\mu$. Use the smallest photon count giving minimax expected squared Euclidean error at most $\tau^2$, with $0<\tau\le0.1$ fixed. For $0<\Delta\le1/4$ we show
$$
 \log n_Q\sim m\log(m/\Delta),\qquad
 \log n_D\sim 2m\log(m/\Delta),\qquad
 \log(n_D/n_Q)\sim m\log(m/\Delta)
$$
uniformly as $m\to\infty$. This proof suffices at logarithmic precision. Use [NOTES.md](NOTES.md) for count bounds sharp to factors independent of $m,\Delta$ and the corresponding more efficient receiver.

## Lower bounds using a pair of positive densities

Put $T_m(\cos\theta)=\cos(m\theta)$, $d\nu=du/(\pi\sqrt{1-u^2})$, and $d\mu_\pm=(1\pm T_m/2)d\nu$. These probabilities agree on every polynomial of degree $<m$ by cosine orthogonality. Their last coefficients differ by
$$
 \int a_m T_m\,d\nu
 = \sqrt{2m+1}\binom{2m}{m}/4^m \longrightarrow\sqrt{2/\pi}.
$$
This follows by comparing leading coefficients and using $\int T_m^2 d\nu=1/2$. The displayed separation decreases to its limit since the square of the successive ratio is $1-1/(2m+2)^2$. At TV distance at most $1/2$ between data laws, every estimator has worst squared error at least the squared separation divided by 16. Indeed classify by the nearer target. The sum of the two mistake probabilities is at least $1/2$, and a mistake costs at least a quarter of the squared separation. This rules out the tolerance at every $m\ge1$.

**Any joint receiver.** One photon has state $\int|\psi_u\rangle\langle\psi_u|d\mu$ with $\psi_u(t)=e^{-i\Delta tu}$ in $L^2([-1,1],dt/2)$. Differentiate the point projector $m$ times in $u$. Its trace norm after differentiation is at most $(2\Delta)^m$ by the product rule, since $\|\partial_u^j\psi_u\|\le\Delta^j$ and a rank-one matrix has trace norm the product of the vector norms. Taylor expansion through degree $m-1$ therefore gives one-photon trace-norm difference at most
$$
 E=(2\Delta)^m/m! .
$$
The signed input difference has total variation norm at most 1. For $n$ independent copies telescope the tensor products to get trace-norm difference at most $nE$. The TV distance under any joint measurement is at most half of this (bound an event probability difference by the trace of the positive part). Thus $n_Q>E^{-1}$ since $n\le E^{-1}$ gives TV at most $1/2$.

**Ideal camera.** A position has density $p_\mu(x)=\int\operatorname{sinc}^2(x-\Delta u)d\mu/\pi$, using $\operatorname{sinc}x=\sin x/x$ with its continuous value. We have
$$
 p_-\ge p_\nu/2\ge\frac{25\Delta^2}{288\pi(1+x^2)}.
$$
Indeed use $(x-\Delta u)^2\le2(1+x^2)$ and symmetry of $\nu$. The averaged numerator is at least $(15/16)\sin^2 x+(25/72)\Delta^2\cos^2 x$ by $\cos^2(\Delta u)\ge1-\Delta^2$, $\operatorname{sinc}(\Delta u)\ge5/6$ and $\int u^2d\nu=1/2$.

With Fourier convention $e^{iyx}$, the contrast $p_+-p_-$ has transform
$$
 (1-|y|/2)_+\int e^{iy\Delta u} T_m(u)\,d\nu(u)
$$
by pupil autocorrelation. On $[-2,2]$ the integral is bounded in modulus by $E$ by Taylor expansion. Its derivative is bounded by $m E/2$ using degree $m-2$ after bringing down $i\Delta u$ (use the direct bound $\Delta$ at $m=1$). The triangular factor vanishes at the endpoints. By Plancherel for the transform and its weak derivative,
$$
 \int (1+x^2)|p_+-p_-|^2\,dx\le\frac2\pi\left(1+\frac{(m+1)^2}{4}\right) E^2 .
$$
Consequently the one-photon chi-squared divergence is at most $(576/25)(1+(m+1)^2/4)E^2/\Delta^2$. For $n$ photons, one plus this divergence is raised to power $n$ by independence. TV is at most half the square root of the product divergence by Cauchy–Schwarz. Requiring the upper bound on one plus the product divergence to be at most 2 and applying the test yields
$$
 n_D>\frac{25\log 2}{576(1+(m+1)^2/4)}\frac{\Delta^2}{E^2}.
$$
This argument covers the exact zeros of the point intensity.

## A common low-bias approximation

Let $h=\sqrt\tau/m$, $q=h\Delta$, $y(u)=\sin(qu)/\sin q$. Keeping the endpoints fixed is useful. For $0\le u\le1$,
$$
 0\le y(u)-u\le q^2 u(1-u^2)/5 .
$$
Indeed $\operatorname{sinc}(qu)-\operatorname{sinc}q\le q^2(1-u^2)/6$ by integrating $\cos(qut)-\cos(qt)$ over $0\le t\le1$ using $\sin x\le x$. Divide by $\operatorname{sinc}q\ge5/6$ and multiply by $u$. Thus $1-y^2\ge(1-2q^2/5)(1-u^2)$ and $|\arccos y-\arccos u|\le q^2$, also on the negative half by symmetry.

The cosine series of $P_j(\cos\theta)$ has nonnegative coefficients summing to 1 by expanding the two factors $(1-ze^{\pm i\theta})^{-1/2}$ of its generating function and evaluating at $\theta=0$. Hence its absolute value is at most 1 and its angular derivative has magnitude at most $j$. For either $w=1$ or $w(u)=\operatorname{sinc}^2(qu/2)$, the entire vector $w(u)(a_j(y(u)))_{j=1}^m$ differs pointwise from the target integrand by at most
$$
 \sqrt{\sum_{j=1}^m(2j+1)}(m+1)q^2\le4m^2 q^2\le\tau/4
$$
in Euclidean norm, using $|1-w|\le q^2$. This controls all bias after integration against any probability measure.


## One budget for the upper bounds

It suffices to estimate the integrals of $w y^l$, $0\le l\le m$. Write $a_j(u)=\sum_{l=0}^m A_{jl}u^l$ with zeros past $j$. We have $\sum_l|A_{jl}|\le\sqrt{2j+1}\,4^j$ since the leading coefficient of $P_j$ is at most $2^j$ and its roots have magnitude at most 1. Choose $l$ uniformly on each photon, use a scalar outcome $Y_l$ with the specified pointwise mean and output the vector $(m+1)A_{\cdot l}Y_l$. For the average over photons the sum of variances is at most
$$
 \frac{(m+1)\sum_{j,l}A_{jl}^2}{n}\max_l\sup_u\mathbb E_u|Y_l|^2
 \le \frac{(m+1)m(m+2)16^m}{n}\max_l\sup_u\mathbb E_u|Y_l|^2 .
$$
This accounts for the one shared photon budget. The following constructions use
$$
 y(u)^a=\sum_{r=0}^a c_{ar} e^{-i(2r-a)qu},\qquad
 \sum_r |c_{ar}|=(\sin q)^{-a},
$$
given by the binomial theorem.

**Camera, $w=1$.** For the setting $l$ and position $X$ take the real part of
$$
 \sum_{r=0}^l c_{lr}\frac{e^{-i(2r-l)hX}}{1-|2r-l|h/2}.
$$
Its pointwise mean is $y^l$ by the camera transfer function. All denominators are at least $1/2$ since $mh=\sqrt\tau$. Its second moment is at most $4(\sin q)^{-2m}$.

**Quantum, $w=\operatorname{sinc}^2(qu/2)$.** For $0\le a\le k=\lceil m/2\rceil$ take pupil intervals $I_{ar}$ of length $h$ centered at $(2r-a)h$. At fixed $a$ they are disjoint and lie in the pupil since $(m+1/2)h<1$. Choose the pupil vector $v_a$ with conjugate
$$
 \overline{v_a(t)}=\frac2h\sum_{r=0}^a c_{ar}\mathbf 1_{I_{ar}}(t).
$$
Then $\langle v_a,\psi_u\rangle=\operatorname{sinc}(qu/2)y(u)^a$ exactly, and $\|v_a\|\le\sqrt{2/h}(\sin q)^{-a}$. Split $l=a+b$ with $a=\lfloor l/2\rfloor$, $b=\lceil l/2\rceil$. Output the eigenvalue from measuring
$$
 O_l=\tfrac12(|v_a\rangle\langle v_b|+|v_b\rangle\langle v_a|).
$$
This requires a mode projection onto at most two orthogonal eigenvectors and assigns zero on their complement. Its pointwise mean is $w y^l$. Since both responses have magnitude at most one, its second moment $\|O_l\psi_u\|^2$ is at most $(2/h)(\sin q)^{-2k}$. In particular, the factor $2/h$ charges the use of small subapertures.

With $B=16(m+1)m(m+2)16^m/(15\tau^2)$, the bias and summed variance bounds therefore give the explicit sufficient counts
$$
 n_Q\le\left\lceil B(2/h)(\sin q)^{-2k}\right\rceil,\qquad
 n_D\le\left\lceil4B(\sin q)^{-2m}\right\rceil.
$$
These conservative bounds and the preceding necessary counts have no unspecified constants. Using $\sin q\ge q/2$ gives
$$
 \log n_Q\le 2k\log(m/\Delta)+O_\tau(m),\qquad
 \log n_D\le 2m\log(m/\Delta)+O_\tau(m).
$$
Stirling's formula in the lower bounds brackets the log counts with errors $O_\tau(m+\log(m/\Delta))$ about $m\log(m/\Delta)$ and $2m\log(m/\Delta)$ respectively. After division by $m\log(m/\Delta)$ these errors vanish uniformly. Subtracting gives the ratio statement.


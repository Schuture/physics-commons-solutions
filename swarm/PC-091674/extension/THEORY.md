# The photon cost of jitter and optical background

**Status. Proved in the model below.** This file contains the optical theorem and the proof for arbitrary joint receivers. [CAMERA.md](CAMERA.md) proves the camera comparison including the Airy rings. [SORTING.md](SORTING.md) treats additional imperfections. All logarithms are natural. The convention
$$
 A\doteq B\quad\Longleftrightarrow\quad e^{-Cm}B\le A\le e^{Cm}B
$$
is used only at positive scales. Constants are uniform in the stated ranges for all sufficiently large $m$. In particular the $Cm$ allowance cannot hide any fixed multiple of $m\log m$ or of $m\log(1/\Delta)$ when $\Delta$ tends to zero. It **can** hide factors exponential in $m$. We do not use it to assert a bounded count ratio.

## 1. Observation and loss

Take $d=1,2$, $B$ the Euclidean unit ball in $\mathbb R^d$, $\lambda$ normalized Lebesgue measure there. A photon from $x$ has pupil vector $e_x(t)=\exp(-i x\cdot t)$ in $L^2(B,\lambda)$. For a law $P$ of $x$, write
$$
 \rho(P)=\int |e_x\rangle\langle e_x|\,dP(x).
$$
An arbitrary probability density $\mu$ of $u$ on $B$ is imaged at $x=\Delta u$, $0<\Delta\le 1/4$. The center and support bound are given. A translation of the origin of the optics is a different issue addressed separately. The target is $\beta_\alpha=\int A_\alpha\,d\mu$, with $A_0=1$ and $(A_\alpha)_{|\alpha|\le m}$ any real orthonormal basis through **total** degree $m$ for $\lambda$. Drop $\beta_0$. This is the Legendre problem in 1D and, for example, the real Zernike problem in 2D. The Euclidean loss is invariant under orthogonal change of basis on the nonconstant subspace. There are $\binom{m+d}{d}-1$ unknown coordinates. The target leaves **all** higher orders free.

For a fixed $0<\tau\le1/10$ the threshold $n_X$ is the least number of independent incident photons giving minimax expected squared Euclidean error at most $\tau^2$. We take the infimum over measurement and estimator before the supremum over $\mu$. Equivalently the risk is $\inf_{M,\hat\beta}\sup_\mu \mathbb E_\mu\|\hat\beta-\beta\|^2$. No unbiasedness or regularity is assumed. $Q$ allows any joint POVM on the product state. $D$ gets the full positions of a continuous focal-plane camera, with point intensity
$$
 h(x)=\frac{|B|}{(2\pi)^d}\left|\int e^{it\cdot x}\,d\lambda(t)\right|^2 .
$$
Every photon is charged, including unused outcomes.

### The noisy state

The signal law $P_\mu$ is that of $\Delta u+Z$, with independent, unreported $Z\sim N(0,\sigma^2 I_d)$, $0\le\sigma\le1/4$. This is a fresh draw per photon, including the case of no motion. A known deterministic displacement can first be undone. The observed law before measurement is
$$
 R_\mu=(1-\epsilon)\rho(P_\mu)+\sum_{i=1}^s \epsilon_i\,\rho(P_i),
 \qquad \epsilon_i\ge0,\qquad \epsilon=\sum_i\epsilon_i\le1/4 .                 \tag{1}
$$
The background laws $P_i$ are known in the observation plane of the **displacements**. No source labels are available. Counts refer to total incident photons. Stating the result per expected signal photon changes these counts by a factor $1-\epsilon$. The number of components $s$ is fixed. All listed noise parameters may depend on $m,\Delta$.

For each $i$ assign a radius $0<R_i\le m$ and put $b_i=R_i/m$. The following hypotheses with constants independent of $m,\Delta$ suffice.

* $P_i$ dominates $e^{-Cm}$ times the uniform probability law on the box $[-c_0 R_i,c_0 R_i]^d$, with $c_0>0$ fixed. Dominance means the difference is a nonnegative measure.
* If $R_i<m$, then $(\mathbb E_{P_i}|x|^m)^{1/m}\le C R_i$. At $R_i=m$ this condition is dropped.

A point mass at zero can be included in (1) as a component with $b_i=0$ and exempted from the box condition. Broader models are discussed below. The box and moment criteria supply lower and upper bounds respectively. They are sufficient regularity, not a definition of all skies.

### Theorem 1

Let
$$
 a=\frac{\Delta}{m},\quad w=\max\{a,\sigma/\sqrt m\},\quad
 l=\lfloor m/2\rfloor,\quad k=m-l,\quad
 F=w^{2l}+\sum_i\epsilon_i b_i^{2l}.
$$
For both geometries, uniformly as $m\to\infty$,
$$
 \boxed{\displaystyle n_Q\doteq a^{-2m} F,\qquad
   e^{-Cm}\Delta^2 a^{-2m}\le n_D\le e^{Cm}a^{-2m}.}             \tag{2}
$$
The quantum upper bound uses separate one-photon measurements in a finite space of pupil polynomials of degree at most $4m$. The constant in $\doteq$ may depend on the tolerance and regularity constants. Independent state-independent erasure with known efficiency $\eta_X\in(0,1]$ multiplies the bounds for $X$ by $\eta_X^{-1}$. The theorem applies also to ideal light. At $\sigma=\epsilon=0$, $a^{-2m}F=a^{-2k}$. In particular the **pair of leading logarithmic exponents** per degree is $(1,2)$ on the disk, and the number of coordinates at a fixed large photon count is asymptotically four times the camera count of coordinates when either attainable degree diverges. To see the latter use $f(m)=m\log(m/\Delta)$, $f(tm)/f(m)\to t$ for fixed $t>0$ uniformly in width. Thresholds in the ideal model are nondecreasing in $m$ by discarding coordinates. Bracket inverse thresholds by factors $1\pm o(1)$ using $f$ and $2f$, then use $\binom{m+2}{2}-1\sim m^2/2$.

### Examples and phase boundaries

For an isotropic displacement density proportional to $r^{-d}\exp[-(|x|/r)^p]$, $p\ge1$ fixed and $0<r\le1$, take $R=r m^{1/p}$. On the box the density lower bound follows by substitution. The moment follows by polar integration or by bounding $t^m e^{-t^p/2}$ by $(2m/(ep))^{m/p}$ and integrating the remaining exponential. The uniform ball of radius $r$ gives $R=r$ (denote this by $p=\infty$). A fixed positive density with a lower bound $c\exp(-C|x|)$ outside a ball and bounded below inside has $R=m$, even without moments. These include polynomial tails. A shrinking scale for heavy tails can require a separate box weight.

For one replacement component with $b\ge w$, the noise term crosses the signal term at
$$
 \epsilon_*=(w/b)^{2l}.                                           \tag{3}
$$
This is equality of the two scales in (2), with the precision of (2). It is not a prediction of the numerical constant for a laboratory crossover. For $b<w$ the term is already dominated. At fixed $\Delta>0$, fixed positive replacement fraction, no jitter and fixed $r$, the quantum coefficient of $m\log m$ is $1+1/p$ for the examples above. All these backgrounds can have finite variance. Radii can be chosen to give the **same** sufficiently small variance. They can therefore give the entire interval from 1 to 2 with the same contamination fraction and rms width.

With Gaussian jitter alone the penalty in $\log n_Q$ above $2k\log(1/a)$ is
$$
 2l\log^+(\sigma\sqrt m/\Delta)+O(m).                            \tag{4}
$$
The scale is $\sigma\sim\Delta/\sqrt m$ up to constant factors inside the power. The full leading exponent survives whenever $\log^+(\sigma\sqrt m/\Delta)=o(\log(m/\Delta))$, a weaker requirement. At $\Delta=m^{-u}$, $\sigma=m^{-v}$ up to fixed factors ($u,v\ge0$), the quantum coefficient of $m\log(m/\Delta)$ is $1+(1/2+u-v)_+/(1+u)$. For fixed nonzero jitter, *superpolynomially* shrinking $\Delta$ gives coefficient 2. For fixed nonzero $\Delta$ the same jitter gives $3/2$. In all these examples the camera coefficient is 2. These statements compare log costs. An equal exponent need not imply equal costs.

For general mixtures put $L=m\log(1/a)$. With $\log(1/0)=+\infty$, define
$$
 G=\min\left\{2l\log(1/w),\,\min_i [\,\log(1/\epsilon_i)+2l\log(1/b_i)\,]\right\}.
$$
Then $\log(\eta_Q n_Q)=2L-G+O(m)$ and $\log(\eta_D n_D)=2L+O(m+\log(1/\Delta))$. This follows from the largest summand in $F$. At equal efficiencies the log advantage divided by $L$ is $G/L+o(1)$, with no need for the normalized parameters to converge. This is the phase diagram at leading logarithmic precision.

## 2. A finite receiver with controlled bias

Use multi-indices, $|\alpha|=\sum \alpha_j$ and $\alpha!=\prod \alpha_j!$. Put $\mathcal P_D$ for the complex pupil polynomials through total degree $D$, with orthogonal projection $\Pi_D$.

**Polynomial coefficient bound.** On the ball, the sum of the moduli of the coefficients of any polynomial through degree $D\ge1$ is at most $e^{CD}$ times its $L^2(\lambda)$ norm. Indeed restrict to a fixed centered cube inside the ball. Its normalized $L^2$ norm is bounded by a constant times the original. Expand on the cube in normalized tensor Legendre polynomials of total degree at most $D$. In one variable the ordinary Legendre leading coefficient is $2^{-j}\binom{2j}j\le 2^j$ by Rodrigues' formula, and all roots have modulus at most one by orthogonality (otherwise test against the product of its interior sign-changing factors). Thus the sum of absolute coefficients is at most $4^j$. Normalization, the fixed change of scale, tensor products in fixed dimension and the polynomial number of terms together cost at most $e^{CD}$. Cauchy–Schwarz proves the bound. This also proves the bound on a cube and applies to each target $A_\alpha$.

**Synthesis of a monomial.** For each multi-index $\gamma$ of size $p\le k$, let $v_\gamma\in\mathcal P_{2m}$ satisfy
$$
 \langle v_\gamma,t^\zeta\rangle
 ={\bf1}_{\zeta=\gamma}\,i^p\gamma!\Delta^{-p},\qquad |\zeta|\le2m.
$$
The inner product is linear in its second argument. The coefficient bound and the Riesz representation in this finite space give existence, uniqueness, and
$$
 \|v_\gamma\|\le e^{Cm}a^{-p},\qquad
 \langle v_\gamma,e_{\Delta u}\rangle
 =u^\gamma+O(e^{Cm}a^{2m+1-p}).                                 \tag{5}
$$
The error follows from the real-argument Taylor remainder of the exponential, using $j!\ge(j/e)^j$. To estimate $u^\alpha$, $j=|\alpha|\le m$, write $\alpha=\gamma+\delta$ with $p=|\gamma|=\lfloor j/2\rfloor$ and $q=|\delta|=\lceil j/2\rceil$. The unblurred observable
$$
 O=\tfrac12(|v_\gamma\rangle\langle v_\delta|
                  +|v_\delta\rangle\langle v_\gamma|)
$$
has point mean $u^\alpha+O(e^{Cm}a^{2m+1-q})$, and Hilbert–Schmidt norm at most $e^{Cm}a^{-j}$. Real-part symmetrization is understood, including when the indices agree.

**Undo the blur in expectation.** In the Hilbert space of kernels with measure $\lambda\otimes\lambda$, let $\mathcal P$ project onto $\mathcal P_{4m}\otimes\overline{\mathcal P_{4m}}$. Gaussian averaging multiplies a kernel by the real factor $M(t,s)=\exp(-\sigma^2 |t-s|^2/2)$, which lies in $[e^{-1/8},1]$. Solve
$$
 K\in\operatorname{ran}\mathcal P,\qquad \mathcal P(M K)=O.       \tag{6}
$$
The compressed multiplication is positive definite with inverse norm at most $e^{1/8}$. It commutes with kernel adjunction, so $K$ is Hermitian. Its Hilbert–Schmidt norm is at most $e^{Cm}a^{-j}$. For a signal at $\Delta u$ the jitter-averaged mean of $K$ equals the expectation of $MK$ on $e_{\Delta u}$. The difference $MK-O$ annihilates, in the kernel pairing, every projected point projector. Projecting $e_{\Delta u}$ itself incurs $L^2$ error at most $\Delta^{4m+1}/(4m+1)!$. Thus the extra mean error is at most $e^{Cm}a^{4m+1-j}$. The solve is exact on the finite polynomial space. Merely truncating the inverse exponential at fixed multiple of $m$ **in the mean** could fail for very small $\Delta$.

**Noise of the corrected observable.** Let $b\in[w,1]$ and suppose for the incident displacement $X$ that either $b=1$ or $(\mathbb E |X|^{2p})^{1/(2p)}\le Cmb$ for all integers $1\le p\le k$. The signal satisfies this with $b=w$ by the Gaussian moment bound. For a background we will only need moments through order $m$, treated just below. For $|r|=h$, moment orthogonality at orders less than $p$ implies
$$
 |\langle t^r v_\gamma,e_X\rangle|\le
 \|v_\gamma\|\min\{1,|X|^{(p-h)_+}/((p-h)_+)!\}.
$$
Its rms is at most $e^{Cm}a^{-p} b^{(p-h)_+}$, since $m^u/u!\le e^m$. In the odd case $2k=m+1$ it suffices for a background with only the stated $m$-th moment to replace the exponent $(p-h)_+$ by $\min((p-h)_+,l)$. This follows by a Taylor remainder of the smaller order, with the trivial bound at zero. We will use the latter convention for both vectors, i.e. also with $q$ in place of $p$.

To bound the variance, approximate the **kernel** $K$ by
$$
 K_0=\sum_{r=0}^{m}\frac{(\sigma^2|t-s|^2/2)^r}{r!}\,O.
$$
It belongs to the space in (6). The inverse bound there and the exponential remainder imply
$$
 \|K-K_0\|_{\rm HS}\le e^{Cm}a^{-j}(\sigma/\sqrt m)^{2m+2}.
$$
Indeed $(2\sigma^2)^{m+1}e^{2\sigma^2}/(m+1)!$ bounds the pointwise multiplier error. At level $r$ the polynomial multiplying $O$ has coefficient sum at most $e^{Cm}(\sigma/\sqrt m)^{2r}$, since $m^r/r!\le e^m$. Each monomial creates two rank-one terms with extra powers of $t,s$ of combined degree $2r$. The vector on the output side costs its norm. On the incident side the rms response just proved supplies at least the exponent $(p-2r)_+$ of $b$, because $q\ge p$ and $l\ge p$. As $\sigma/\sqrt m\le b$, the triangle inequality in $L^2$ gives
$$
 \left(\mathbb E\|K e_X\|^2\right)^{1/2}
    \le e^{Cm} a^{-j} b^p
    \le e^{Cm} a^{-m} b^l.                                     \tag{7}
$$
For the last inequality $l-p\le m-j$ and $a\le b$. Take $b=\max(w,b_i)$ for component $i$ (also for a point at zero). Equation (7) and (1) give a second moment at most $e^{Cm}a^{-2m} F$. This is where the two amplitude factors matter. An operator norm bound alone would give the camera exponent.

**One budget.** Pick $\alpha$ uniformly among all $\binom{m+d}{d}$ monomials including degree zero. Measure the eigenvalue of its $K$ on the photon, assigning zero to the infinite complement. One polynomial basis sorter, a finite unitary mixing and counting suffice per setting. For that setting subtract the known background contribution $\sum_i \epsilon_i\operatorname{tr}K\rho(P_i)$ from the observation, then divide by $1-\epsilon$. This increases the second moment by at most an absolute factor, by Cauchy–Schwarz and (1). Multiply by the number of settings and the column of coefficients of $u^\alpha$ in the nonconstant target polynomials. Average these vectors over the budget. Equations (5)–(6) and the coefficient bound give total Euclidean bias at most $e^{Cm}a^{2m+1-k}=o(1)$ uniformly, in particular at most $\tau/2$ for large $m$. The trace of covariance is at most $e^{Cm}a^{-2m} F/n$ by (7). This proves the upper bound including every nuisance degree. With independent erasures, multiply the recorded (centered) vector on detections by $1/\eta_Q$ and assign zero on erasures. The mean stays fixed and the second moment is multiplied by $1/\eta_Q$.

## 3. Two separated positive images

Use the following real densities. In 1D take the arcsine law $\nu$ and $\mu_\pm=(1\pm T_m/2)\nu$, where $T_m(\cos t)=\cos(mt)$. They dominate a positive constant times $\lambda$, agree on every polynomial of degree $<m$, and the absolute last-coordinate difference is
$$
 \sqrt{2m+1}\binom{2m}{m}/4^m\to\sqrt{2/\pi}.
$$
This follows by comparing leading coefficients, integrating $\cos^2(mt)$ and applying Stirling's formula. In 2D let $\nu_m$ be uniform area on $0.95^{1/m}\le |u|\le1$. In polar coordinates put
$$
 \mu_\pm=\tfrac14\lambda+\tfrac34(1\pm \tfrac12\cos(m\theta))\nu_m .
$$
Angular orthogonality gives the same moment matching. The polynomial $\sqrt{2(m+1)}\operatorname{Re}(u_1+i u_2)^m$ has mean zero and norm one under $\lambda$, by radial integration. Testing the coefficient vector along it gives separation at least $\tfrac34\cdot0.95\sqrt{2(m+1)}/2$. In both cases the Euclidean separation exceeds $0.7$ for all large $m$, and the signed difference $\xi=\mu_+-\mu_-$ has total variation **norm** at most 1. They are actual densities.

For outcome laws of total variation **distance** at most $1/2$, classify by the closer target. Each mistake costs at least a quarter of the squared separation, and the sum of the two error probabilities is at least $1/2$. Thus the maximum risk exceeds $0.7^2/16>0.01$. The next steps bound the distance after any measurement, including on all the copies at once.

### A one-sided factorization on each half of the matrix

Here is the useful test bound. Suppose states $R_\pm$ admit
$$
 R_-=VV^*,\qquad R_+-R_-=VY^*+YV^*,\qquad z=\|Y\|_{\rm HS}^2.      \tag{8}
$$
The auxiliary space may be infinite. Then $W=V+Y$ satisfies $WW^*=R_++YY^*$ with trace $1+z$. After normalizing, $WW^*/(1+z)$ is within trace distance $z/(1+z)$ of $R_+$ by convexity. Here trace distance is half the trace norm. In the Hilbert space of Hilbert–Schmidt matrices the unit vectors $V,W/\sqrt{1+z}$ purify $R_-, WW^*/(1+z)$. The real part of their overlap is $1/\sqrt{1+z}$ since $\operatorname{Re}\operatorname{tr}VY^*=0$. Taking tensor powers, using the pure-state trace distance $\sqrt{1-|\langle v,w\rangle|^2}$ (the two eigenvalues on the span), and telescoping the first error gives
$$
 {\rm TV}\le nz+\sqrt{nz} .                                      \tag{9}
$$
A measurement after tracing out the auxiliary space is a measurement on the purification, and an event probability difference is at most the trace of the positive part of the state difference. This proves all contractions used in (9). Under efficiency $\eta_Q$, append a common erasure column to $V$ with weight $\sqrt{1-\eta_Q}$ in an orthogonal output space, prepend the factor $\sqrt{\eta_Q}$ to the original $V,Y$, and extend $Y$ by zero. Thus $z$ becomes $\eta_Q z$.

## 4. Factoring through a patch of sky

Here the smaller polynomial index pays for inversion, while the larger one supplies a small Fourier amplitude. This keeps the odd power of width and avoids any cutoff error in the converse.

Choose **one** of the following noise sources with weight $\pi>0$ and radius $R$.

* The signal itself with $\pi=1-\epsilon$, $R=mw$.
* A term $\pi=\epsilon_i$, $R=R_i\ge mw$.

In either case $R_-$ dominates
$$
 \alpha\,\int |e_{r y}\rangle\langle e_{r y}|\,d\lambda_\square(y),
 \qquad r=\kappa R,\quad \alpha=\pi e^{-C_\kappa m},                \tag{10}
$$
where $\lambda_\square$ is uniform on $[-1,1]^d$ and $\kappa>0$ is a sufficiently small fixed constant. For a sky use its box condition and shrink the box. For the signal, $\mu_-$ dominates a constant times uniform on the ball. If $R=\Delta$, the Gaussian convolution has density at least $c\Delta^{-d}$ in the half ball, since the probability of $|Z|\le\Delta/2$ is bounded below (including zero jitter). If $R=\sigma\sqrt m\ge\Delta$, on the box every signal center is at distance at most $(1+\sqrt d\kappa)R$. The Gaussian density there is at least $c\sigma^{-d}e^{-Cm}$, enough for (10).

Let $P_I$ be the orthonormal tensor Legendre polynomials on the box with multi-indices $I\ge0$, $i=|I|$. Put
$$
 f_I(t)=\int P_I(y)e^{-ir y\cdot t}\,d\lambda_\square(y),\qquad
 \|f_I\|\le \min\{1,(\sqrt d\, r)^i/i!\}.                         \tag{11}
$$
Use orthogonality to the Taylor polynomial of degree $i-1$ for the second bound. The series $\sum_I P_I(y) f_I=e_{r y}$ converges for every real $y$, including outside the box. To verify it, (11) and the polynomial coefficient bound give local uniform absolute convergence even for complex $y$. On the box the series is the orthogonal expansion in $L^2$ by density of polynomials, hence agrees everywhere there by continuity. Analytic continuation in each variable proves the claim. Also $\sum_I f_I f_I^*$ denotes $\sum_I |f_I\rangle\langle f_I|$, equal to the integral in (10) by Parseval. All vectors are in the pupil space.

The contrast $D=R_+-R_-$ is
$$
 D=\sum_{I,J}D_{IJ}|f_I\rangle\langle f_J|,\quad
 D_{IJ}=(1-\epsilon)\int \mathbb E_Z
 [P_I((\Delta u+Z)/r) P_J((\Delta u+Z)/r)]\,d\xi(u).              \tag{12}
$$
Absolute integrability for the expansion before cancellation follows from (11) and the coefficient bound, bounding the sum of norms by $C_d\exp(C_d(r+|\Delta u+Z|))$ for the vectors, then squaring. Gaussian tails suffice. With $j=|J|$, $s'=i+j$, $D_{IJ}=0$ if $s'<m$. For $s'\ge m$,
$$
 |D_{IJ}|\le C_1^{s'}(\Delta/r)^m
 \max(1,\Delta/r,\sigma\sqrt{s'}/r)^{s'-m}.                       \tag{13}
$$
Indeed expand the product by the binomial theorem. At least $m$ powers of $\Delta u/r$ are needed, all norms of $u$ are bounded by one, and moments of $|Z|$ of orders $h\le s'$ are at most $(C\sigma\sqrt{s'})^h$ for $h\ge1$. This bound follows from the same scalar exponential estimate used in §1 with $p=2$. The polynomial coefficient and binomial costs fit into $C_1^{s'}$, independent of $\kappa$.

Take the portion with $i\le j$, giving half weight whenever $i=j$ **by degree**, and call this series $U$. Then $D=U+U^*$. For $j\ge k$, $i\le j$, $s'\ge m$, (11) and (13) yield
$$
 |D_{IJ}|\,\|f_J\|\le
 C_2^{2j}(\Delta/r)^m(r/j)^j
 \left(\max(1,\sqrt{2j/m})/\kappa\right)^{2j-m}.                 \tag{14}
$$
For very large $j$ using $\kappa$ here costs too much if $R$ is as large as $m$. We use two ranges to give the uniform summability argument.

**Case A, $R\le m^{3/4}$.** Since $2j\ge m$, the power of $j$ in (14) gives a factor $(m/j)^{m/2}\le 2^{m/2}$ after extracting $(r/m)^j$. Thus (14) is at most
$$
 e^{C_\kappa m}(\Delta/R)^m (R/m)^k
   (C_3 R/(\kappa m))^{j-k}
$$
with absolute $C_3$. The last base is at most $1/2$ for large $m$.

**Case B, $R>m^{3/4}$.** Here $\Delta/(\kappa R)\le1$ and $\sigma\sqrt m/(\kappa R)\le1$ for sufficiently large $m$. In (14) the $1/\kappa$ **inside the last power** can be deleted, directly by (13). The same calculation gives the bound with last base $C_3\kappa R/m$. Choose $\kappa$ also small enough that $C_3\kappa<1/2$. This choice is independent of $m,\Delta$ and the uniformity threshold in each case can depend on it.

There are polynomially many pairs of indices per $j$ with $i\le j$. Hence
$$
 \sum_{i\le j}|D_{IJ}|\|f_J\|
 \le e^{Cm}(\Delta/R)^m (R/m)^k
 =e^{Cm}a^m(R/m)^{-l},                                         \tag{15}
$$
where the sum runs over all such multi-indices and degrees. Factor $R_-=VV^*$ using columns $\sqrt\alpha f_I$ and the positive square root of the remainder in (10). Set the corresponding columns of $Y$ equal to $\alpha^{-1/2}\sum_{J:j\ge i}\overline{D_{IJ}}f_J$ with the indicated half weights and zero on the remainder. Then $VY^*=U$, and (15) implies
$$
 z\le e^{Cm}a^{2m}/[\pi(R/m)^{2l}].
$$
Together with (9) and the separated images, this gives the requisite lower bound for **each** term in $F$ having $R\ge mw$. The others are bounded by the signal term up to constants. The sum differs from the largest by at most $s+1$. This proves the quantum part of (2).

**Why this is a joint bound.** The construction pays no price for an approximate finite-dimensional state replacement. A fixed residual trace distance could overwhelm $1/n$ at very small width. Instead (12) is exact, and the split in (14) bounds a purification perturbation. Factoring every term through the same matrix side without the split would lose the balanced power.

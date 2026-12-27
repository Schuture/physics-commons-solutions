# Ordinary finite-range disorder in three dimensions at low frequency

**Theorem Z (proved).** Use [the Maxwell operator (1)](localization.md) on all of space, with $Q=I$, unit permeability and real scalar permittivity $e(x)$ in $[1,M]$, where $M<\infty$ is fixed. Its law as a random element of $L^1_{\rm loc}$ is stationary, invariant under signed coordinate permutations, and of range one. The last condition means independence of restrictions to sets at Euclidean distance greater than one. The length unit here is this dependence range, not a periodic cell. Write $U(t)=e^{2\pi i tT}$ and use the field energy norm. There is a deterministic $c\in[1,M]$, the static effective permittivity. Put
$$
     L_f=1+|\log f|,\qquad \Delta_f=f^{5/2}L_f^2,\qquad 0<f<1 .
$$

* Almost surely, for **every sufficiently small** $f$, every $|x|\le f^{-4}$, all $r\ge 1/f$, and all unit vectors $\Psi$ in the spectral subspace at $[f-\Delta_f,f+\Delta_f]$,
$$
        \|1_{|\,\cdot-x\,|\le r}\Psi\|_W\ \le\ C\sqrt{r\Delta_f}.       \tag{Z1}
$$
The constant is deterministic, with the threshold allowed to depend on the realization. In particular any eigenfield at $f$ would need radius at least $\mathrm{const}\, f^{-5/2}/L_f^2$ to contain half its energy about such a center. The exponent 4 restricting the centers can be replaced by any fixed positive power, changing constants and threshold.
* For any fixed open bounded interval $I\Subset(0,\infty)$ and any $0<\eta<1/10$ there are $A<\infty$, $a>0$ and a **deterministic**, compactly supported, real, smooth, transverse magnetic field $h$ of unit norm, such that the following holds with probability at least $1-\eta$ at each sufficiently small $f$. Put $\Psi_f=(f^{3/2}h(f\,\cdot),0)$ supported in $|x|\le A/f$. Then simultaneously for $0\le t\le a f^{-5/2}$,
$$
   \left\|1_{\{\,||x|-t/\sqrt c|\le A/f\,\}}\,
             U(t)1_{fI}(T)\Psi_f\right\|_W \ \ge\ 2^{-1/2}-\eta.       \tag{Z2}
$$
Here $2^{-1/2}$ is the maximum for a single sign of frequency from magnetic-only data. The use of a positive band bounded away from zero relative to $f$ is important.
* For $s\ge0$ write $M_s(fI)$ for [(7)](localization.md) with exponent $s$, $x=0$, interval $fI$ and the stationary expectation. Infinity is allowed. For all sufficiently small $f$,
$$
                             M_s(fI)\ \ge\ c_{s,I} f^{3-5s/2},          \tag{Z3}
$$
where $c_{s,I}>0$. In particular $s=60$ gives exponent $-147$.

These are constraints **on** localization. They allow pure point spectrum at arbitrarily small positive frequencies with sufficiently large extent. (Z1) addresses the concentration radius, not a decay exponent with unconstrained prefactor. (Z2) makes a finite-time assertion. In particular none of these estimates identifies a mobility edge. The probability assertion in (Z2) uses a new allowed time constant for each $\eta$.

**Proved, concrete example.** Take a homogeneous Poisson process of intensity 8. Keep a center if it has no other proposal within $1/4$, and fill its sphere of radius $1/8$ with dielectric of permittivity $M>1$ in vacuum. The test for material at a point uses raw input within $3/8$. This verifies the range and symmetry assumptions. The centers have strictly positive intensity by requiring just one proposal in a small cube and none in a $1/4$ enlargement outside that cube. The resulting identical spheres do not overlap. There is no template even in high-order probabilities. There are arbitrarily large vacuum cubes almost surely by the independent empty-box trials for each integer size, with a collar to exclude intrusions. Thus all positive frequencies are in the spectrum. Cut off a transverse vacuum plane wave in each such increasing cube, normalize in energy and use the $O(1/\text{side})$ residual in (1). The domain allows cutoffs without a divergence correction. The interval in (Z1) therefore has nonzero spectral projection in this example. This conclusion also follows for many other laws by (Z2) and stationarity at the relative band scale used there.

## 1. Elliptic input and its precise conversion

**Proved using cited estimates.** The acoustic benchmark is [Duerinckx and Gloria, Theorem 1.1(iii), (1.2) and Remark 1.2](https://arxiv.org/pdf/2304.14046v3) with spectral parameter proportional to $f^2$. I use a frequency-space estimate for the actual transverse field. The only quantitative external inputs for the proof below are elliptic estimates. I specify the versions I used since a pointwise gradient estimate on the rough dielectric is unnecessary.

Let $K_R$ denote convolution with the centered Gaussian of covariance $R^2 I_3$. In this section $\|\cdot\|_p$ is in probability and $[u]_2(z)$ is the spatial $L^2$ norm in $z+[-1/2,1/2]^3$. All constants in $\lesssim$ are independent of $p\ge2$, $R\ge1$, $f$, the center and the state unless otherwise indicated. For each Cartesian unit vector $e_i$ take centered stationary potentials $\phi_i,A_i$ with
$$
 \begin{split}
 g_i&=\nabla\phi_i,\qquad
 s_i=e(e_i+g_i)-c e_i=\operatorname{curl} A_i,\qquad
 \operatorname{div} A_i=0,\\
 B_{ij}&=e\phi_i e_j-e_j\times A_i,\qquad
 g_{ij}=\nabla\phi_{ij},\qquad
 s_{ij}=B_{ij}+e g_{ij}=\operatorname{curl} A_{ij}.                   \tag{Z4}
 \end{split}
$$
In the second line the derivatives are centered stationary. The undifferentiated second potentials need not be stationary.

Here are the inputs, in their original normalization applied to $a=(e/M)I_3$. This is a stationary symmetric field of unit range, with ellipticity $1/M$ and upper bound one as required by (1) of each paper. The laws are on measurable coefficients up to null sets. Local $L^1$ measurability suffices also for the solution topology in the first paper. Indeed bounded-domain Dirichlet solutions with fixed data are continuous in gradient $L^2$ for coefficient convergence in local measure under these uniform bounds. Subtract the two variational equations and bound the error by $M\|(a_n-a)\nabla u\|_2\to0$ by truncation. Fluxes then converge too. Stationarity and independence pass to this description. Finite range implies ergodicity by approximating events by local events and separating their supports.

* [Gloria and Otto, arXiv:1510.08290v3](https://arxiv.org/pdf/1510.08290v3), (1)–(4), (12)–(14), Corollary 1, (17), and Corollary 2, (28). They give stationary centered gradients of scalar and skew flux potentials, $R^{-3/2}$ cancellation for their Gaussian averages in every stretched exponential exponent below two and bounded unit-scale oscillations about the Gaussian mean at the origin as in (28) in dimension three.
* [Lu, Otto and Wang, arXiv:2109.01616v2](https://arxiv.org/pdf/2109.01616v2), [(journal)](https://doi.org/10.1080/03605302.2024.2374568), §2.1, (17)–(26), (43)–(44), Proposition 2.4, (47), and Proposition 2.10, (58)–(59). These are estimates on the **gradients** of the second potential and second skew flux potential. They include an indicator involving a random radius. The radius has a stretched exponential tail with exponent three. We remove the indicator below. We use their full corrector equations, not the reduction to harmonic quadratics in the numerical algorithm. In particular the proof of (58)–(59) in §5.7 uses (68), (70) for the individual entries. It needs no symmetry or trace condition on a contracting derivative.

To match conventions leave both scalar potentials unchanged and multiply both skew flux potentials by $M$. For a skew matrix $\sigma_{kl}=\sum_n\epsilon_{kln}A_n$, the row divergence is $\operatorname{curl} A$ and $\sigma e_j=e_j\times A$. Thus these are exactly (Z4). The gauge (21) gives $-\nabla^2 A_i=\operatorname{curl}s_i$, with $\nabla^2$ here the scalar Laplacian on each component. Hence $\operatorname{div}A_i$ is harmonic and zero. Indeed convolving the harmonic divergence with $K_R$ leaves it unchanged by spherical means, and integration of one Gaussian derivative against the stationary potential gives norm $O(1/R)$. One may smooth first. The effective tensor in the first line is scalar by signed permutations. Its quadratic form on constant $v$ is the minimum of $\mathbb E[e|v+g|^2]$ on the stationary gradient space by the solenoidal equation, as in [(24)](packing.md). It lies between $|v|^2$ and $M|v|^2$. Inversion of the sample leaves $g_i$ even (with spatial inversion) and changes the sign of the centered $\phi_i,A_i$. Consequently $B_{ij}$ is odd, and so is $g_{ij}$, by uniqueness for the stationary centered gradients. Thus the full second flux has mean zero. It would be insufficient here merely to know that its contraction with three equal vectors vanishes.

For clarity, scalar corrector gradient uniqueness at either order follows by testing the difference of the two flux equations against the stationary difference gradient, using orthogonality. This is the decomposition of (24), equivalently the stationary closure of the gradient and curl identities in [Part I of Q, §2](power-static.md). Centered potentials with the stated stationary gradients are unique by ergodicity. The gauge fixes the flux gradients uniquely by the same Gaussian argument for centered stationary harmonic fields, since long Gaussian averages tend in $L^2$ to the mean. To see the latter, first check it on bounded local variables by finite range and averaging the covariance, then use density and the contraction bound.


### Moment estimates including the cutoff

For the first derivatives $G=\nabla(\phi_i,A_i)$, the cited estimates give
$$
 \|K_R G\|_p\lesssim p R^{-3/2},\quad
 \|[(\phi_i,A_i,g_i)]_2\|_p\lesssim p,\quad
 \|K_R(\phi_i,A_i)\|_p\lesssim p R^{-1/2}.                          \tag{Z5}
$$
For the first bound take exponent one in (17). A stretched exponential moment at exponent $s$ implies growth at most $C p^{1/s}$ by maximizing $u^p\exp(-b u^s)$. Here and below point evaluations of the smoothed functions can be made at any fixed center.

Here is detail on the additive constant and the last two bounds. With $V$ an anchored potential from (28), $V-K_1 V$ is stationary and satisfies the local bound by (28), also at arbitrary centers by translation invariance of the gradients. In particular on the unit cube the Gaussian weight in (28) is bounded below, and for $K_1 V(y)-K_1 V(0)$ one can integrate the same locally bounded differences against the Gaussian centered at $y$. These convolutions converge also with all polynomial weights times the Gaussian by covering by cubes and (28). The field $V-K_R V$ is centered because its stationary increments have zero mean. Equivalently express it by integrating the gradients against first derivatives of the Gaussian as below. For $R\ge2$, integrate
$$
   \frac{d}{dt}K_{\sqrt t} V=\tfrac12\operatorname{div} K_{\sqrt t}\nabla V
$$
from $R^2$ to $4R^2$, using the identity $K_{\sqrt t}=K_{\sqrt{t/2}}K_{\sqrt{t/2}}$. One derivative costs $O(t^{-1/2})$ in convolution $L^1$ and the other factor gives $O(p t^{-3/4})$ in probability by (17). The result is $O(p R^{-1/2})$. At radii from one to two the needed comparisons follow directly by (28). Thus the limit of $V-K_{2^j}V$ is a centered stationary version with gradient $G$, locally bounded as asserted. Its Gaussian average at $R$ is bounded by the same tail sum, since the averages at infinity vanish in $L^2$. Finally test $\operatorname{div}e(e_i+\nabla\phi_i)=0$ against a cutoff squared times $\phi_i$ on a fixed enlargement of the unit cube. Absorbing half the gradient square bounds $[g_i]_2$ by a constant times one plus the local norm of $\phi_i$ there. This proves (Z5).

For $F=\nabla(\phi_{ij},A_{ij})$, (58)–(59) with exponent $3/4$ give
$$
 \|1_{\{r_*\le R\}}(\fint_{B_R}|F|^2)^{1/2}\|_p\lesssim p^{4/3},
 \qquad \|1_{\{r_*\le R\}}K_RF\|_p\lesssim p^{4/3}R^{-1/2}.
$$
All balls here are ordinary Euclidean balls. On $2^j<r_*\le2^{j+1}$ use the first bound at radius $2^{j+1}$ and moment $2p$, then Hölder and (47). Including $r_*\le1$ this yields
$$
 \|[F]_2\|_p\lesssim p^{4/3}\Big(1+\sum_{j\ge0}2^{3j/2}
            e^{-c_0 2^{3j}/p}\Big)\lesssim p^{4/3+1/2}.
$$
The sum is geometric up to $2^{3j}\sim p$ and has exponential decay in $2^{3j}/p$ after that. By stationarity this holds on every unit cube. Thus $\|K_R F\|_{2p}\lesssim p^{4/3+1/2}$ by summing the local norms with weights the suprema of the kernel on the cubes, summable uniformly in $R\ge1$. The cost of the complementary event in the second estimate is at most $C p^{4/3+1/2}\exp(-c_1 R^3/p)\lesssim p^2R^{-1/2}$. In particular
$$
 \|[(g_{ij},s_{ij})]_2\|_p\lesssim p^2,\qquad
 \|K_R(g_{ij},s_{ij})\|_p\lesssim p^2 R^{-1/2}.                       \tag{Z6}
$$
No assumption on the dependence range of the correctors themselves has been made.

For $N\ge1$ define
$$
 \phi^N_{ij}=-\tfrac12\int_0^{N^2}\operatorname{div}K_{\sqrt t}g_{ij}\,dt,\qquad
 (A^N_{ij},V_i^N)=\tfrac12\int_0^{N^2}\operatorname{curl}
                        K_{\sqrt t}(s_{ij},A_i)\,dt .                 \tag{Z7}
$$
The signs give $\nabla\phi^N_{ij}=(1-K_N)g_{ij}$ and
$\operatorname{curl}(A^N_{ij},V_i^N)=(1-K_N)(s_{ij},A_i)$ componentwise by the heat identity and curl-curl formula. All input fields are stationary, locally square integrable, almost surely tempered by the local moment bounds. The identities hold distributionally by starting at positive time then taking a limit. On $0<t<2$, moving a derivative to the kernel costs $O(t^{-1/2})$ on translated unit-cube norms in $L^p$ of probability, by the triangle inequality and stationarity. Above two the split kernel, (Z5)–(Z6) and Minkowski give $O(p^2 t^{-3/4})$, also for the local square norm. We obtain
$$
 \|[(\phi^N_{ij},A^N_{ij},V_i^N)]_2\|_p\lesssim p^2 N^{1/2},
 \quad
 \|[K_N(g_{ij},s_{ij},A_i)]_2\|_p\lesssim p^2 N^{-1/2}.               \tag{Z8}
$$

For any fixed $D>4$, almost surely on **all** integer-centered unit cubes within $|x|\le 100 N^D$ for all sufficiently large dyadic $N$, the individual local norms in (Z5), (Z6), (Z8) satisfy the indicated bounds with $C p^j$ replaced by $C_D(1+\log N)^j$ for $j=1,2$. Only the unit-cube norms at scale $N$ are needed. Indeed take $p=(10+4D)(1+\log N)$, multiply the moment bound by $\exp(1)$ and sum the Markov bounds $O(N^{3D}e^{-p})$ over dyadic $N$. This one event will control arbitrary, possibly medium-dependent, spectral vectors. For a deterministic test field the probability-space estimate with $p=2$ will suffice.

## 2. Two field corrections

For a smooth vector $v$ put, with repeated Cartesian indices summed,
$$
 \begin{split}
 \mathcal P v &=\phi_i v_i+\phi_{ij}^N\partial_j v_i,\qquad
 \mathcal A v=A_i v_i+A_{ij}^N\partial_j v_i,\qquad
 \mathcal V v= V_i^N v_i,\\
 \mathcal R v &= e(v+\nabla\mathcal P v)-cv-\operatorname{curl}\mathcal A v,\\
 \mathcal S v &=\mathcal A v-\operatorname{curl}\mathcal V v .
 \end{split}
$$
The key cancellations are
$$
 \begin{split}
 \mathcal R v &=(K_N s_{ij}-eK_N g_{ij})\partial_j v_i
       +(e\phi_{ij}^N e_k-e_k\times A_{ij}^N)\partial_k\partial_j v_i,\\
 \mathcal S v &=(K_N A_i)v_i+(A_{ij}^N-e_j\times V_i^N)\partial_j v_i .   \tag{Z9}
 \end{split}
$$
Indeed the terms of order zero in $\mathcal R$ cancel by the first equation of (Z4), those with one derivative and no averages by its second equation, and the product terms use $\operatorname{curl}(w A)=w\operatorname{curl}A+\nabla w\times A$. The extra potential $V_i^N$ corrects the magnetic equation's effect on the electric one.

Choose dyadic $N$ with $1/(2N)< f\le1/N$. Suppose the $\ell^2$ norms over unit cubes of the suprema of derivatives of orders $j=0,1,2$ of $v$ are bounded by $K f^j$. On the event just obtained, for $v$ supported in $|x|\le 10N^D$, the spatial norms satisfy
$$
 \begin{array}{lll}
 \|\mathcal R v\|_2\lesssim K f^{3/2} L_f^2,&
 \|\mathcal S v\|_2\lesssim K f^{1/2} L_f^2,&
 \|\mathcal V v\|_2\lesssim K f^{-1/2} L_f^2,\\
 \|\mathcal A v\|_2+\|\nabla\mathcal P v\|_2\lesssim K L_f .
 \end{array}                                                         \tag{Z10}
$$
Use (Z5)–(Z8) on each product followed by the square sum. In the last bound $fL_f^2\lesssim L_f$. For **deterministic** $v$ the same estimates hold in joint $L^2$ of space and probability without either the $L_f$ factors or the support restriction, by taking expectation of each local square before summing.


## 3. Inward comparison for arbitrary spectral states

Take a vector as in (Z1). Write $\Delta=\Delta_f$. In the remainder all unweighted norms without a subscript are spatial $L^2$ norms. We have
$$
  \|CH-if eE\|+\|CE+ifH\|\lesssim\Delta,\qquad
          \operatorname{div}(e E)=\operatorname{div} H=0 .             \tag{Z11}
$$
Let $u$ be the ordinary transverse Fourier projection of $E$. Then
$$
 \|\nabla u\|\lesssim f,\qquad \|\nabla^2 u\|\lesssim f^2
$$
where the second norm is of all second derivatives. In fact $Cu=CE$ and $C C u=C C E=e(T^2\Psi)_E$ by spectral boundedness. This step avoids differentiating $e$.

Take $D\ge 6+3/\alpha$ with $\alpha>0$ specified below, $L=N^D$. Let $v$ be $u$ convolved with a smooth even probability density supported in the unit ball, multiplied by a smooth cutoff to $|x|<3L$ equal to one for $|x|\le2L$, with derivatives of order $j$ costing $O(L^{-j})$. This satisfies (Z10) with $K=O(1)$ by local Cauchy–Schwarz on the convolution and bounded overlap of the enlarged cubes. On $|x|\le2L$, $\|u-v\|\lesssim f^2$ by the second-order Fourier multiplier bound for the even kernel. Put
$$
   E^a=u+\nabla\mathcal P v,\qquad D^a=cu+\operatorname{curl}\mathcal A v .
$$
Then $\|E^a\|\lesssim L_f$ globally, $\operatorname{div}D^a=0$, and on $|x|\le2L$,
$$
 \|e E^a-D^a\|=\|(e-c)(u-v)+\mathcal R v\|\lesssim f^{3/2}L_f^2 .      \tag{Z12}
$$

**Repair of the gradient.** $E-E^a$ is a global $L^2$ gradient. Project $-e^{-1}1_{|x|\le 2L}(e E^a-D^a)$ onto this closed space with weight $e$, obtaining a gradient of norm $\lesssim f^{3/2}L_f^2$. Subtract this from $E-E^a$. The remainder is a gradient $\nabla w$ of norm $\lesssim L_f$ with $\operatorname{div}(e\nabla w)=0$ in the interior ball. Localization of gradient potentials in $H^1_{\rm loc}$ follows, for example, by taking a sequence of smooth gradient approximants and removing their means on a fixed cube, then using the cube Poincaré inequality on increasing cubes.

For concentric cubes $Q_r,Q_{2r}$ of half-sides $r,2r$ inside that region,
$$
   \|\nabla w\|_{Q_r}\le 2^{-\alpha}\|\nabla w\|_{Q_{2r}},
            \qquad \alpha=\tfrac12\log_2(1+1/(2000 M)).
$$
Indeed the square on the smaller cube is at most $2000 M$ times the square on the annulus. Test against $(w-w_*)$ times the cutoff one on the inner cube decreasing linearly to zero in maximum radius, and use
$\|w-w_*\|_{\rm ann}\le2000r\|\nabla w\|_{\rm ann}$. To see this last inequality, split each coordinate into lengths $r,2r,r$, omit the middle box and take for $w_*$ the average over one of the remaining 26 boxes. On a rectangle the average subtraction costs at most the longest side times the gradient norm by successive one-dimensional orthogonal averaging and Cauchy–Schwarz. Two face neighbors have union a rectangle with longest side at most $4r$, so their means differ by at most $8r^{-1/2}\|\nabla w\|_{\rm ann}$. Connect each to the first by at most 25 steps, using annulus volume less than $64r^3$. This proves the asserted constant.

For every $|x|\le f^{-4}$ the cube of half-side $L/2$ centered there fits inside $|y|\le2L$ for small $f$. Iterate inward to half-side $f^{-3}$. The contribution $O((f^{-3}/L)^\alpha L_f)$ is negligible by the choice of $D$. It follows from (Z12) and this repair that in the cube at $x$ of half-side $f^{-3}$,
$$
             \|E-E^a\|+\|eE-D^a\|\lesssim f^{3/2}L_f^2 .              \tag{Z13}
$$

**Correcting the two curls.** Define the fields
$$
            H_0=H-2\pi i f\mathcal A v,\qquad
            E_0=u-(2\pi f)^2\mathcal V v .
$$
Their joint norm is bounded and $\|H-H_0\|\lesssim f L_f$. In the same inner cube
$$
              \|CH_0-if c E_0\|+\|CE_0+ifH_0\|\lesssim\Delta .        \tag{Z14}
$$
In the first residual the flux difference is controlled by (Z13) and the cost of the electric correction is $O(f^3\|\mathcal V v\|)$. In the second use (Z11), $Cu=CE$ and the cancellation $2\pi f^2\mathcal S v$. These distributional computations use only the local products justified in §2. Cut off both fields smoothly around $x$, equal to one at distances $\le2/\Delta$, zero beyond $4/\Delta$, at cost $O(\Delta)$ in the curls. This support lies inside the inner cube. Use the notation $Z$ for the result.

**Homogeneous Fourier estimate.** In the energy metric for $c$, $\|Z\|\lesssim1$, $\|(T_c-f)Z\|\lesssim\Delta$, with $T_c$ the constant-medium Maxwell operator. At Fourier variable $k$ in cycles its eigenvalues are $0,\pm |k|/\sqrt c$. The nonpositive part has norm $\lesssim\Delta/f$ by the residual. Split the positive part into six pieces by signed largest component of $k$, disjoint up to null sets. For fixed transverse frequencies, on a piece dominated by $k_j$,
$$
 \int_{\rm piece}
  \left(1+\Delta^{-2}(|k|/\sqrt c-f)^2\right)^{-1} dk_j
       \le \pi\sqrt{3c}\,\Delta
$$
by monotonicity and the lower bound $1/\sqrt{3c}$ on absolute derivative. Apply Cauchy–Schwarz with this weight in the partial inverse Fourier transform in $k_j$, then Plancherel in the other coordinates. The norm of this piece in **any** slab of thickness $4r$ across $j$ is at most $C\sqrt{r\Delta}$, since the full norm squared with the reciprocal weight in the integrand is bounded. For $1/f\le r\le1/\Delta$, this bounds the magnetic field on the ball of radius $2r$ about $x$ by $C\sqrt{r\Delta}$ after restoring the correction, since $\Delta/f+ f L_f\lesssim\sqrt{\Delta/f}$.

Finally use local energy balance. Let $\zeta$ be a real cutoff to this ball equal to one on the ball of radius $r$, between zero and one with derivative bounded by $2/r$. Pair $CH$ with $\zeta^2 E$, move $C$ by self-adjointness and apply (Z11). For $X=\|\zeta E\|$, $Y=\|H\|_{B_{2r}(x)}$ this gives
$$
 f X^2\le f Y^2+C\Delta(X+Y)+C r^{-1}X Y .
$$
Thus $X\lesssim Y+\Delta/f$ in the stated range. This proves (Z1) including the electric component, since the bound for larger $r$ is immediate.


## 4. Outward comparison for deterministic pulses

Let $h$ be smooth, real, compactly supported in $|x|\le A_0$ with zero divergence and $\|h\|=1$. Start the homogeneous dynamics $T_c$ at $\Psi_f$ as in (Z2). Denote that solution by $(H(t),E(t))$. It solves
$$
 \dot H=-\operatorname{curl}E,\qquad c\dot E=\operatorname{curl} H .
$$
It and all its derivatives are supported in
$\big||x|-|t|/\sqrt c\big|\le A_0/f$.
Indeed both components satisfy the scalar wave equation of speed $v=1/\sqrt c$ by transversality. The solution with smooth displacement $u_0$ and velocity $u_1$ is
$\partial_t(t\int u_0(x+vt\theta)\,d\mu(\theta))+t\int u_1(x+vt\theta)\,d\mu(\theta)$
where $\mu$ is uniform probability on the sphere. Fourier transformation gives the cosine and sine propagators by direct angular integration, proving the assertion also at negative time. The spatial $L^2$ norms of derivatives with $j$ space and $b$ time derivatives are at most $C_{h,j,b} f^{j+b}$, uniformly in $t$, by scaling and unitarity. The same holds for the square sum of unit-cube suprema with a square root. Cut off on slightly enlarged cubes, use the $H^2$ bound on sup norm (Fourier Cauchy–Schwarz with $(1+|k|^2)^{-1}$) and sum with bounded overlap.

The **outgoing comparison** in the actual material is
$$
 \widetilde H=H+\mathcal A\dot E,\qquad
 \widetilde E=E+\nabla\mathcal P E-\mathcal V\ddot E .
$$
All modifications preserve the shell support since the operators multiply the field and its derivatives by fixed correctors. The initial error is $O(f)$ in the joint norm, as $E(0)=\ddot E(0)=0$. The two defects are exactly
$$
 \partial_t\widetilde H+\operatorname{curl}\widetilde E=\mathcal S\ddot E,
 \qquad
 e\partial_t\widetilde E-\operatorname{curl}\widetilde H
        =\mathcal R\dot E-e\mathcal V\partial_t^3 E .                 \tag{Z15}
$$
Both are $O(f^{5/2})$ in joint $L^2$ by (Z10). The fields have strongly continuous derivatives in $L^2$ and continuous curls there for almost every medium on any compact time interval. This follows from smoothness, bounded supports on that interval and local square integrability of all factors used. Differentiating $U(-t)(\widetilde H,\widetilde E)$, integrating on either time half-axis and using unitarity gives
$$
 \mathbb E\sup_{|t|\le B}
 \|U(t)\Psi_f-(\widetilde H,\widetilde E)(t)\|_W\le C_h(f+B f^{5/2}).  \tag{Z16}
$$
In particular the expected absolute difference of magnetic autocorrelations for actual and constant media at time $t$ is bounded by $C_h(f+|t|f^{5/2})$, since $\mathcal A\dot E(t)$ also has joint norm $O(f)$.

We give the bandwidth and probability argument to avoid any reliance on the sharp spectral projection being spatially local. Choose a smooth real $0\le g\le1$ compactly supported in $I$, one near $u_0\in I$. Let $g_{\rm ev}(u)=g(u)+g(-u)$. Choose $h$ so that the expectation of $1-g_{\rm ev}(T_c)$ in the unit vector $(h,0)$ is less than $\eta^3/10^4$. Such $h$ can be obtained by taking the curl of
$$
     e_2\,R^{-3/2}\varphi(x/R)\sin(2\pi\sqrt c\,u_0 x_1)
$$
and normalizing, with a nonzero real smooth $\varphi$ of compact support, $R$ sufficiently large. The envelope derivative costs $O(1/R)$ and the two Fourier translates of the leading term concentrate at $\pm\sqrt c\, u_0 e_1$, with limiting overlap zero, by scaling and the $L^2$ Fourier tail. The projection at zero is absent by transversality. Rescaling gives the same spectral estimate with $T_c/f,\Psi_f$.

Use the autocorrelation comparison at $t=s/f$ inside Fourier inversion of $g_{\rm ev}$. Its Fourier transform is rapidly decreasing by integration by parts. Thus
$$
     \mathbb E\langle\Psi_f,(1-g_{\rm ev}(T/f))\Psi_f\rangle_W
                    \le\eta^3/10^4+C_{h,g} f .
$$
For sufficiently small $f$, except with probability $\le\eta/2$, this nonnegative scalar is at most $\eta^2/100$ by Markov. Since changing the sign of the electric component fixes $\Psi_f$ and conjugates $T$ to $-T$, the spectral measure on this input is symmetric. On the event,
$$
   \|g(T/f)\Psi_f\|_W^2\ge \tfrac12-\eta^2/100,\qquad
   \|(1_{fI}(T)-g(T/f))\Psi_f\|_W\le\eta/10 .
$$
Use $1-g_{\rm ev}^2\le2(1-g_{\rm ev})$ and $(1_I-g)^2\le1-g_{\rm ev}$.

Choose $B_0$ with $\int_{|s|> B_0}|\widehat g(s)|\,ds<\eta/10$. Set $A=A_0+B_0$. Apply (Z16) at $B=a f^{-5/2}+B_0/f$. Choosing $a>0$ sufficiently small and then $f$ sufficiently small gives, except on an event of probability $\le\eta/2$, a uniform error $\le\eta/(10(1+\|\widehat g\|_1))$. In
$$
       U(t)g(T/f)\Psi_f=\int \widehat g(s)\,U(t+s/f)\Psi_f\,ds
$$
the comparison for $|s|\le B_0$ lies in the enlarged shell of (Z2), because $c\ge1$. The norm outside that shell is at most $\eta/5$, simultaneously in the asserted time range. Returning to the sharp projection proves (Z2). The same argument with the almost sure part of (Z10) gives the shell comparison (Z16) pathwise on the shorter range $B\le a f^{-5/2}L_f^{-2}$ with bound $C_h(fL_f+B f^{5/2}L_f^2)$ for all sufficiently small $f$. For this last statement the supports lie within the tested cubes.

To deduce (Z3), fix $\eta=1/20$ and take $t=a f^{-5/2}$. Every receiver cell meeting the shell is at index distance at least $b f^{-5/2}$ from every source cell for some $b>0$, for small enough $f$. There are at most $C_A f^{-3}$ source cells. The squared norm in (Z2) is bounded by the sum over these source and receiver pairs of squared block operator norms, by Cauchy–Schwarz. The expected weighted sum is bounded above by $C_A f^{-3} M_s(fI)$ by stationarity and below by $\mathrm{const}\,(b f^{-5/2})^s$ by (Z2). This proves (Z3).

**Numerical checks.** [low_fields.py](../code/low_fields.py) and [output](../data/low_fields.log) test the gradient projection, two stationary corrector equations on a symmetric periodic example, Gaussian truncations, (Z9), gradient repair at nonzero twist, (Z15) for both signs, moment and hole-filling bounds and the Fourier slice inequality. They check signs and inequalities. They are not simulations of the stochastic theorem.


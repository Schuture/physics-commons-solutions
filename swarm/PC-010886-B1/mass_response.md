# Temperature response of the exponential rate

**Proved.** With $\beta=\beta_c-t$, $H(n)$ as in [layers.md](layers.md), and $R,A,G$ as in [directional.md](directional.md), for sufficiently small $t>0$ and $n\ge 10R$,
\[
             c\, n v_R/R\ \le\ \partial_\beta \log H(n)\
                              \le\ C\, n v_R/R .                       \tag{W5}
\]
In particular, with $\mu(t)=1/\xi(\beta_c-t)$, for $0<t_1<t_2$ sufficiently small,
\[
  c\int_{t_1}^{t_2}\frac{\mu(t)}t\,dt
       \le \mu(t_2)-\mu(t_1)
       \le C\int_{t_1}^{t_2}\frac{\mu(t)}t\,dt .                       \tag{W6}
\]
Thus the logarithm of the mass as a function of log offset is increasing and bi-Lipschitz, and its derivative is bounded away from zero and infinity wherever it exists. In particular it is locally absolutely continuous. This is a finite-difference conclusion even for offsets much closer together than a fixed ratio. The argument of this file by itself gives bounds on the derivative. A further variance estimate and regular variation give [convergence to $\nu$](curvature.md), including varying directions.

## W1. Comparing a pin with an ordinary row

Use max distance. For $0<a\le a_0$ with $a_0$ sufficiently small and integer $j=\lfloor aR\rfloor\ge1$ we claim
\[
 m_x=\langle\sigma_x\mid Q_j(z)+\rangle
        \le C G(x,z)/\sqrt{g_j},\qquad |x-z|_\infty\ge4R .             \tag{W7}
\]
Wire the pin to a ghost with free sign and cut between it and $x$ at $S=\partial Q_R(z)$. For $w\in S$ we have $m_w\le C A/\sqrt{g_j}$ by the one-site version of (G5) of [ghost.md](ghost.md), increasing to criticality. The ordinary row to $w$ in the graph with the ghost is at most $G(x,w)+m_x m_w$ by DSS as in (K1). Each probability on $S$ has Gram energy at least $c A$ by Griffiths, I2 and its diameter. Thus (PZ2) gives
\[
 m_x\le \frac C A \max_{w\in S} [G(x,w)+m_xm_w]\,\max_{w\in S}m_w
          \le C'\big(G(x,z)/\sqrt{g_j}+m_x A/g_j\big)
\]
by (N9). Absorb the last term by (A1) and the choice of $a_0$. All cuts with a ghost may use finite strength first and then increasing strength and free exhaustion. At intermediate steps lower bounds on finitely many unpinned rows can be taken within a fixed factor of their limiting values.

We will also use (W7) in the range $R\le|x-z|_\infty\le4R$, which follows directly by (G5), I2. For pins comparable in size to their clearance from a nearby point, the cruder bound $C\sqrt{g_j}$ suffices and follows by (A2) about the observation point. Pinning just the shell instead of the closed cube gives the same means on the exterior.

## W2. The upper derivative

Let $b$ be a unit bond based at $z$ and $x,y$ be outside $Q_j(z)$ with $2\le j\le R$. Write $M_\omega$ for the conditional expectation of $\sigma_x\sigma_y$ given assignment $\omega$ on the shell. Its mean is $G(x,y)$ and
\[
       M_\omega\le G(x,y)+m_x m_y,\qquad
       \mathbb E|M_\omega-G(x,y)|\le 2m_xm_y.                          \tag{W8}
\]
Indeed under any assignment the truncated pair on the exterior is bounded by its value with no fields and no shell by DSS, hence by $G(x,y)$. Absolute means are bounded by the plus means. Average the positive part of the difference and use mean zero. By conditional independence the covariance with $B_b$ is that of the two conditional means, so (A2) bounds it by $C d_j m_xm_y$.

Differentiate $H(n)$ by R4 of [response.md](response.md), fixing $x=0$ and summing $y$ in plane $n$. Put $k=z_1$. First take $|x-z|_\infty,|y-z|_\infty\ge R$. Use (W7), (W8) with $j=\lfloor a_0R\rfloor$ and sum in the transverse coordinates of $z,y$. The resulting bound, summed also over all $k\in\mathbb Z$, is
\[
     C(d_R/A)\sum_k H(k)H(n-k)
                          \le C'(d_R/A)(n+R)H(0)H(n).                 \tag{W9}
\]
Use (W2) and $\xi\asymp R$. Here $H(0)\asymp R^2 A$ by (W3) and (X3).

For $|x-z|_\infty<R$, use a shell of radius comparable to a sufficiently small fixed fraction of $l=1+|x-z|_\infty$. The nearby pin mean is at most $C\sqrt{g_l}$, and the one at $y$ is bounded by $C G(y,z)/\sqrt A$ by comparison to the larger pin in (W7). For bounded $l$ condition on a fixed larger shell containing $x,b$. The spin at $y$ then has absolute conditional mean bounded by the same pin bound, and all local observables are bounded. Thus summing over this region costs at most
\[
 C H(n) A^{-1/2}\sum_{l\lesssim R,\ l\ {\rm dyadic}}v_l\sqrt{g_l}
                    \le C' H(n)v_R,
\]
using comparability of $H(n-k)$ with $H(n)$ for $|k|\le R$ and $\ell>p_+/2$. The region near $y$ has the same bound by translating in the transverse coordinates and exchanging the planes. This proves the upper half of (W5).

## W3. Detecting the derivative at a coarse separation

For the lower half fix a bond $b$ based at $z=k e_1$, $4R\le k\le n-4R$. It suffices to show
\[
 \sum_{x_1=0,\ y_1=n}\operatorname{Cov}(\sigma_x\sigma_y,B_b)
                         \ge c (d_R/A) H(k)H(n-k) .                   \tag{W10}
\]
The notation sums over both transverse positions. By transverse translation this equals the contribution of all bonds of this orientation at layer $k$ with the first endpoint of the spin pair fixed at 0. Sum in $k$ and use (W1).

For sites $u,v$ strictly between the planes, let $D_{u,v}$ be the left side of (W10) with $B_b$ replaced by $\sigma_u\sigma_v$. With
$h_i=H(i_1)$ and $\tilde h_i=H(n-i_1)$ one has
\[
                D_{u,v}\ge
       (\sqrt{h_u\tilde h_v}-\sqrt{h_v\tilde h_u})^2 .                 \tag{W11}
\]
Indeed for finite sums $X,Y$ of spins on the two planes $J(X,Y,\cdot,\cdot)$ is positive semidefinite by DSS in F2 of [finite.md](finite.md). Its diagonal at $u$ is $G(X,u)G(Y,u)$ by (F1). Use Cauchy–Schwarz to bound the off-diagonal in the identity for $D_{u,v}$. Increase the finite sets, using Griffiths and the upper bound by the two crossed products. No infinite plane-plane expectation needs to be subtracted.

Take a small fixed $\theta>0$ and a dyadic $r$ between $\theta R/2$ and $\theta R$, $u=z$, $v=z+(r/4)e_1$. Each successive ratio $H(l+1)/H(l)$ is at most $\exp(-1/\xi)$ for $l\ge0$ by the spectral representation. Therefore with $D_*=H(k)H(n-k)$,
\[
                 D_{u,v}\ge c\theta^2 D_* .                            \tag{W12}
\]
Indeed after division by $\sqrt{D_*}$ the difference before squaring is at least $e^{r/(8\xi)}-e^{-r/(8\xi)}$. The constant is independent of $\theta$.

## W4. Transferring to a unit bond

Use the same closed band as in [L2 of gains.md](scaling/gains.md), radii $r$ to $2^f r$ about $z$, and change its internal interactions by $+\lambda t$ for $-1\le\lambda\le2$. Denote the two sums of covariances with $A_0=\sigma_u\sigma_v$ or $B_b$ at this interpolation by $F_{A_0}(\lambda)$, and use $\Lambda=g_r$ or $d_r$ respectively. We assert for any finite truncation of the two endpoint planes, in sufficiently large free boxes,
\[
 F_{A_0}(\lambda)\ge0,\qquad
        |F_{A_0}''(\lambda)|\le C(\Lambda/g_r)D_* (t v_r)^2.            \tag{W13}
\]
Positivity is Griffiths. We check the estimate because replacing it by a first-order perturbation bound loses the small factor in (W12).

Condition on a shell at radius $j=C_0r$ with $C_0$ large fixed compared with $2^f$, taking $\theta$ so small that $j\le a_0 R$. Write $p_\omega$ for the shell probabilities, $a_\omega$ for the conditional mean of $A_0$, and $M_\omega$ for the conditional exterior spin product for given $x,y$. The latter is independent of $\lambda$. For every $\lambda$ the following bounds hold,
\[
 \begin{aligned}
  \operatorname{osc} a_\omega+
     \frac{\sup|a'_\omega|}{t v_r}+
     \frac{\sup|a''_\omega|}{(t v_r)^2}&\le C\Lambda,\\
 |\partial_\lambda\log p_\omega|&\le C t v_r,\qquad
 |\partial_\lambda^2\log p_\omega|\le C(t v_r)^2 .
 \end{aligned}
\]
For the first line use disjoint small cubes at scale $r$ for the means and covariances with a band bond, using (A2), and the absolute third-centered-moment estimate conditional on $S_0$ in L2 for the second derivative. That estimate gives a bound per pair of band bonds
$C\Lambda d_{l_*}^2(l_*/r)^k$ with $l_*$ one plus their separation capped at $r$ and $k$ here denoting the orbit exponent of L2. It sums by (H5) of [scaling/energy.md](scaling/energy.md). All local couplings are within the same window, by choosing $\theta$ small. The proof of the conditional bound is independent of the sign of the interpolation. For the second line the derivatives of the conditional log weights are conditional sums of band means and covariances times $t,t^2$. Their oscillations have the asserted bounds by (A2) and the two-band-bond oscillation estimate of L2 with the same summation. Normalization subtracts the average first derivative, and at second order also the variance of the first derivative, bounded by its squared oscillation.

For fixed $x,y$, (W8) still applies with the unconditional pair in the current law, since only interior couplings are changing. The exterior plus means used there are unchanged by those couplings and are at most the original infinite-volume plus-pin means by Griffiths. Thus they have the upper bound (W7) in terms of the **unperturbed** row. Use
\[
  \operatorname{Cov}(\sigma_x\sigma_y,A_0)
       =\tfrac12\sum_{\omega,\omega'}p_\omega p_{\omega'}
                     (M_\omega-M_{\omega'})(a_\omega-a_{\omega'}).
\]
Differentiate twice. All terms are bounded by $C\Lambda (t v_r)^2$ times the average absolute $M$ difference. This average is at most $4 m_x m_y$ by (W8). By (W7) the sum of these products on the two planes is at most $C D_*/g_r$. This proves (W13).

At $\lambda=1$ the annulus is critical. By (A3) with the same outer pair in the two comparisons,
\[
             F_{\sigma_u\sigma_v}(1)\le C(g_r/d_r) F_{B_b}(1).
\]
Indeed the inner spin-pair gain is at most $C g_r$ and the inner bond gain at least $c d_r$. The verification in L3 of [gains.md](scaling/gains.md) uses only the window bounds and absolute size of the changes. In this disordered case the unpinned law is even dominated on bond means by the full critical law. For the pinned term one need only estimate the changes inside the inner boundary of the band since the pin lies in the critical annulus. Work with boxes containing all the necessary charts. The constants are independent of $\theta$ for $\theta$ sufficiently small.

For a nonnegative function on $[-1,2]$ with second derivative bounded by $B$ in modulus, its value at 0 is at most twice that at 1 plus $B$, and conversely, by second differences. Apply this to (W13) before and after the annulus comparison. After free exhaustion, then increasing the plane sums, it gives
\[
       D_{u,v}\le C(g_r/d_r)F_{B_b}(0)+ C D_*(t v_r)^2.
\]
But $t v_r\le C\theta^\ell$ with $\ell>1$. Thus (W12) absorbs the last term by taking $\theta$ small **once**, after which $d_r/g_r\asymp_\theta d_R/A$. This proves (W10).

Finally integrate (W5) after division by $n$, choosing $n$ sufficiently large for the entire compact interval $[t_1,t_2]$. Use $v_R/R\asymp\mu(t)/t$ and the pointwise root limit in [layers.md](layers.md) to obtain (W6). Only real disordered correlation derivatives at finite separations have been used.

**Computer-assisted (certified) for finite cases.** [directional.py](tests/directional.py) and [output](tests/directional.txt) test the conditional absolute deviations, mixed determinant bound (W11) and the two-assignment second derivative calculation exactly on finite spin sums. [gains.py](tests/gains.py) and [output](tests/gains.txt) also test the centered moment and two-way second-difference identities.


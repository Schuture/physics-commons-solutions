# 9. Ruling out the local identities in a genuinely nonperiodic medium

**Proved.** We prove the bulk theorem of [Section 8](08-packets.md). The idea in both cases is to measure the force on a pair of small inclusions. Its internal interaction can be isolated because the pair separation $a$ is much smaller than the other separations. For Maxwell we use several directions, since the leading interaction has zero trace. This calculation is at fixed nonzero contrast, without truncating a series in contrast.

All norms of anchored lifts below include the expectation in $\xi$. In particular $\|U\|_{2,\infty;Q_j}=(\mathbb E\sup_{Q_j}|U|^2)^{1/2}$, $Q_j=j+[0,1]^d$. Write $\|U\|$ for unweighted cell mean-square norm with square root. Estimates of order $O$ or $o$ as $a\downarrow0$ are uniform over $p,k$ and the hypothetical normalized eigenfields of Section 8, for fixed contrast and the given $k_0$. The fields are complex, with $\int_\Omega w|F|^2=1$ in the notation of (8.2). Thus $\|F\|$ is bounded above and below. Write
$$
 \Phi(x)=
 \begin{cases}
 -(2\pi)^{-1}\log |x|& (d=2),\\
 (4\pi|x|)^{-1}& (d=3),
 \end{cases}
 \quad s_d=|\mathbb S^{d-1}|,\quad -\Delta\Phi=\delta_0.
$$
We will use $f\asymp a^{d+1/2}$. In particular $f a^{-d}\to0$ but $f a^{-d-1}\to\infty$.

## 9.1 Some Fourier estimates

A smooth compactly supported frequency cutoff to a fixed ball gives a spatial convolution with a Schwartz kernel. The cell supremum and any fixed finite number of derivatives of the convolution are bounded in the $2,\infty$ norm by $C\|U\|$, by summing the suprema of the kernel over cells. For a source supported on the balls we can use the sharper bound $C\sqrt f\|I U\|$ for the same operation, by Cauchy–Schwarz on the occupied part of each cell. Throughout, spectral cutoffs on lifts use the actual physical frequency $D+p$.

We also record a sampling observation. If $U$ has frequency support in $|q|\le\rho<\pi/2$, any quadratic form $g(x)$ in $U(x),\overline{U(x)}$ has support in $|q|\le2\rho<\pi$. There exists a fixed Schwartz kernel $P$ with
$$
             g(x)=\sum_{j\in\mathbb Z^d} P(x-z_j)g(z_j) .
 \tag{9.1}
$$
Use a multiplier equal to one on the latter ball and zero outside the open frequency cube $(-\pi,\pi)^d$. To verify, multiply $g$ by the comb of the $z_j$ and transform. This periodizes its compactly supported transform with phases at the $2\pi$-translates. Only the unshifted copy remains under the cutoff. This distribution calculation follows directly by Fourier series on the cube. Polynomial growth and the Schwartz bound give the spatial sum. In particular $\mathbb E\int_{Q_0}|g|\le C\mathbb E|g(z_0)|$ by integer stationarity of quadratic forms. Also $\mathbb E|U(z_0)|^2=\|U\|^2$, since the periodic expectation of $|U|^2$ has no nonzero reciprocal frequency.

## 9.2 Scalar waves

Suppose (8.11) holds for a normalized scalar lift at some $0<k\le k_0<K/2$ for all single-label changes. Fix a smooth real radial multiplier $\theta$ which equals one in a neighborhood of $|q|\le k_0$ and vanishes beyond a radius $\rho<K/2$. Set $U=\theta(D+p)F$. From $(-\Delta-k^2)F=k^2\lambda I F$ in physical coordinates,
$$
  F=U+k^2\lambda G_k*(I F),\qquad
  \widehat G_k(q)=(1-\theta(q))/(|q|^2-k^2).
 \tag{9.2}
$$
These kernels are real and even. For $0<|x|\le1$ we use
$$
 |G_k(x)|\le C(|x|^{2-d}+|\log |x||),\qquad
 |\nabla G_k(x)-\nabla\Phi(x)|\le C(1+|\log |x||).
 \tag{9.3}
$$
They and their first derivatives decay faster than any power at infinity. For verification, cut off $\Phi$ in *frequency* near zero. The removed compactly supported distribution has a smooth inverse transform. At large frequency the remaining difference of the two symbols is of order $-4$ with derivatives of order $-4-j$ for derivative number $j$, uniformly by the geometric series. On a smooth dyadic partition at $|q|\sim 2^l$ the inverse transform of this difference and its spatial derivatives of order $n=0,1$ are bounded by $C_M 2^{(d+n-4)l}(1+2^l |x|)^{-M}$ by rescaling and integration by parts. Summing gives (9.3). Apply the same argument with $-2$ instead of $-4$ to the high-frequency part of $G_k$ itself for decay at infinity.

The scalar local $H^2$ estimate of Section 8 gives $\|F\|_{2,\infty;Q_j}\le C$. Thus
$$
 \|F-U\|_{2,\infty;Q_j}\le C k^2 r^2(1+|\log r|),\qquad
 \|\nabla U\|_{2,\infty;Q_j}\le C .
 \tag{9.4}
$$
For the first bound integrate the singularity over any ball of radius $r$, using the same bound for balls in neighboring cells and summable tails for other cells. The bound on the integral follows by splitting into distance below $2r$ and above $2r$. This also justifies differentiating (9.2) using its locally integrable gradient in subsequent integrals. In particular $\|U\|$ is bounded below.

Fix a family $v$. Take expectations in (8.11) for varying $A_{v,0}$. By shift invariance and the summable velocity bound this gives exactly the expected contribution in cell zero if **every** label in this family is increased at speed one. Indeed each cell can be translated to the origin, moving the derivative index to its negative, and these translated velocities add. Write $d_\pm=(\dot c_{v,0}\pm1)v$ for the two resulting velocities.

With $U$ in place of $F$ that expected derivative vanishes identically. To see this, keep $U$ fixed and vary all the labels of the family simultaneously by a small amount. Formula (1.2) remains valid in a slightly enlarged parameter range by strict contraction and the gap holds for each variation. The product of the centered indicator and $|U|^2$ has expectation integrated on the unit cell zero. Indeed convolve $|U|^2$ with a Schwartz filter equal to one on its frequency support and supported inside the gap, using $2\rho<K$. Move the convolution to the indicator by translation invariance on the suspension. It annihilates the centered indicator. Differentiate the resulting constant mean, using the common bound on velocities and the smooth $U$ estimates. This gives the claimed cancellation.

Apply (9.2) to the gradient in the remaining derivative. Replacing $\bar F$ by $\bar U$ in the term multiplying $\nabla U$ costs at most $C k^2 f r^2(1+|\log r|)$ by (9.4). This is $o(k^2 f^2 a^{1-d})$ by our choice of $r$. The leading contribution before expectation is therefore
$$
  2 k^2\lambda \operatorname{Re}
  \sum_{\pm}\int_{B_\pm}\int I(y)\bar F(x) F(y)
                         d_\pm\cdot\nabla G_k(x-y)\,dy\,dx ,
 \tag{9.5}
$$
where $B_\pm$ are the two balls in the chosen family at zero. The self interaction vanishes by oddness after taking real parts. Other pairs in this cell cost at most $C k^2 f^2 a^{(1-d)/2}$ in absolute mean by separation and (9.3). Other cells cost $O(k^2 f^2)$ by decay. In the interaction of the partners replace $F$ at both points by $U(z_0)$ with $o(1)$ error in the local supremum norm in mean square, by (9.4) and the $O(\sqrt a)$ offsets. Replace the kernel gradient by $\nabla\Phi$ using (9.3). Together these changes cost $o(k^2 f^2 a^{1-d})$ in absolute mean. The average of the harmonic gradient over both disjoint balls is its value at the center difference. The velocities subtract to $2v$. Consequently (8.11) would require
$$
  0=-\frac{4 k^2\lambda f^2|v|}{s_d}
      \mathbb E\!\left[(2A_{v,0}|v|)^{1-d}|U(z_0)|^2\right]
        +o(k^2 f^2 a^{1-d}).
 \tag{9.6}
$$
The expectation is bounded below by a positive multiple of $a^{1-d}$ by (9.1), without independence between $U$ and the separation. This is impossible for all sufficiently small $a$, proving the scalar assertion.

## 9.3 Maxwell waves at fixed contrast

Write $\Pi(q)=qq^T/|q|^2$ for $q\ne0$, zero at the origin, and use this multiplier at the actual physical frequency. Decompose $F$ by putting $U=(1-\Pi)F$. Then
$$
 \operatorname{div} U=0,\qquad
 -\Delta U=k^2 w F,\qquad
 F=U-\lambda\Pi(I F) .
 \tag{9.7}
$$
These follow from the equation (at zero frequency the right side of the second identity has no component either). Hence $\|U\|$ is bounded below, since $\langle U,wF\rangle=\langle F,wF\rangle=1$. The physical second derivatives of $U$ have total cell mean-square norm at most $Ck^2$ and its first derivatives at most $Ck$. In particular $\|U\|_{2,\infty;Q_j}\le C$. The magnetic field has local $H^1$ bounds since $\operatorname{div} H=0$, $\operatorname{curl}H=-ik wF$ and $\|H\|=1$. From (9.7),
$$
 (1+\lambda I\Pi I)I F=I U,\qquad
                   \|I F\|\le C\sqrt f .
 \tag{9.8}
$$
Here multiplication by the indicator is an orthogonal projection and $0\le I\Pi I\le1$. Fix a cutoff $\theta$ equal to one in a neighborhood of $|q|\le k_0$ and supported in $|q|\le\rho<\pi/2$. Write $U_0=\theta(D+p)U$. Since $(-\Delta-k^2)U=k^2\lambda(1-\Pi) I F$, the high part of $U$ has cell $H^2$ norm in mean square at most $C k^2\sqrt f$ by its bounded resolvent multiplier. We use in particular
$$
 \|U-U_0\|_{2,\infty;Q_j}\le C\sqrt f,\qquad
 \left(\mathbb E\int_B|\nabla U|^2\right)^{1/2}\le C\sqrt f
 \tag{9.9}
$$
on every ball $B$, using the band-limited gradient bound on $U_0$.

### A local stress identity without taking boundary derivatives of fields

In this part fix a ball $B$ and let $X$ be its individual cutoff times a constant velocity $d_B$. On the physical space define
$$
 S_B=\lambda\nabla\nabla^T\Phi *(\mathbf1_B F),\qquad P_B=F-S_B.
$$
The convolution uses the full distributional Hessian, with Fourier multiplier $-\Pi$ on ordinary Euclidean $L^2$. This self field is curl-free with $\operatorname{div}S_B=-\lambda\operatorname{div}(\mathbf1_B F)$. In the collar and its interior $P_B$ has zero divergence and curl equal to that of $F$, so $P_B$ lies in local $H^1$. Indeed multiply by a smooth cutoff and use the ordinary Fourier norm identity for divergence and curl. The following equality holds:
$$
 \int (\mathcal D(F)+\mathcal D(H)):\nabla X
      =2\lambda\operatorname{Re}\int_B \bar F\cdot(d_B\cdot\nabla)P_B .
 \tag{9.10}
$$

For details, the integral of $\mathcal D(S_B):\nabla X$ alone is zero since its stress is divergence free outside the ball, $X$ is constant inside and the field decays as $O(|x|^{-d})$ at infinity. Equivalently subtract the constant translation from $X$ and truncate at increasing distances. Use the identity
$$
 (\operatorname{div}\mathcal D(L))_i=
 2\operatorname{Re}\left[\sum_j\bar L_j(\partial_i L_j-\partial_j L_i)
                                -\bar L_i\operatorname{div}L\right].
$$
For $\mathcal D(F)-\mathcal D(S_B)$ the first term uses $F$ and the divergence term is $-\overline{(P_B)_i}\operatorname{div} S_B$ inside the real part, interpreted by $H^1,H^{-1}$ duality against the test. This follows first by smoothing $P_B,S_B$ on the collar neighborhood, then taking the $H^1$ and $L^2$ limits, respectively. Adding the magnetic term and integrating against $-X$, the two curl terms together give $-2\lambda\operatorname{Re}\int_B ik\, d_B\cdot(F\times\bar H)$. The divergence term gives $2\lambda\operatorname{Re}\int_B \sum_{i,j}(d_B)_i F_j\partial_j\overline{(P_B)_i}$. Interchanging $i,j$ on that derivative and field index adds the opposite curl contribution since $\operatorname{curl}P_B=ik H$. This proves (9.10) in both dimensions. No convention for a product of discontinuous boundary values is needed.

### Isolating the partner field

For the partner $B'$ in the pair define $S_{B'}$ in the same way. On $B$ write
$$
       P_B=U+S_{B'}+R_B .
$$
The remainder and its gradient obey the root mean square bounds
$$
 \left(\mathbb E\sup_B |\nabla^l R_B|^2\right)^{1/2}
          \le C f a^{-(d+l)/2},\qquad l=0,1 .
 \tag{9.11}
$$
Here is a direct verification. Cut the multiplier $-\Pi$ with a fixed smooth cutoff equal to one near the origin. Its low part applied to $I F$ has cell norm $O(f)$, since the smooth cutoff alone has that bound by (9.8) and Section 9.1 and the projection is bounded in cell norm. The result is band limited so the supremum and first derivative obey the same bound. The high part has spatial kernel equal to $\nabla\nabla^T\Phi$ plus a smooth function near zero, since the low multiplier is compactly supported and bounded. Away from zero the high kernel and its derivatives decay faster than powers at infinity by the dyadic argument of (9.3), now with symbol of order zero. Use this kernel in (9.7), subtracting the full-space self and partner Hessians. The two local differences have smooth bounded kernels. All remaining balls in the cell are at distances $\gtrsim\sqrt a$ with kernel derivatives bounded by $C a^{-(d+l)/2}$. Each source has expected squared $L^1$ norm at most $C f^2$ by (9.8). Summing the other cells gives a bounded multiple of $f$ in root mean square. This proves (9.11), including the identification of the Hessian self term. One can justify the kernel splitting for stationary lifts by first localizing the sources to a larger cube. The singular convolution on that cube is the ordinary bounded $L^2$ multiplier, and the exterior terms converge in local mean square by the summable bounds. Equivalently regularize the high symbol by smooth large-frequency cutoffs and pass to this same limit.

On $B$ the partner contributes at most $C f a^{-d}$ in supremum norm in mean square. Set $u_j=U_0(z_j)$. Equations (9.9)–(9.11) give
$$
 \left(\mathbb E\int_B |P_B-u_j|^2\right)^{1/2}
             = o(\sqrt f)
$$
using the $O(\sqrt a)$ offsets and $f a^{-d}=o(1)$. Compress the free-space projection for $S_B$ to the ball. As in (9.8) the inverse has norm at most $1/\min(1,1+\lambda)$. Moreover the Hessian convolution of $\mathbf1_B$ with $\Phi$ is $-1/d$ times identity inside, by solving $-\Delta(\Phi*\mathbf1_B)=1$ there with radial symmetry about its center. Consequently, with $c_\lambda=(1+\lambda/d)^{-1}$,
$$
       \left(\mathbb E\int_B |F-c_\lambda u_j|^2\right)^{1/2}
                      =o(\sqrt f).
 \tag{9.12}
$$

### The sign tests in several directions

Insert the split of $P_B$ into (9.10). Per unit velocity, the terms containing $\nabla U$ and $\nabla R_B$ are bounded in absolute mean by $C(f+f^2 a^{-(d+1)/2})$ by (9.8)–(9.11). This is $o(f^2 a^{-d-1})$. For a single input label change, the sum of all velocity magnitudes is uniformly bounded by Section 1. In the partner terms the forces on the two balls are opposite **exactly**, by the oddness of the derivative of the Hessian and conjugate symmetry under taking real parts. Thus all pairs undergoing common translations cancel from these terms, including the center correction for the selected pair. For the change of $A_{v,0}$ the only relative velocity is $2v$. The main contribution is
$$
   4\lambda^2\operatorname{Re}\int_{B_+}\int_{B_-}
     \bar F(x)\cdot (v\cdot\nabla)\nabla\nabla^T\Phi(x-y)\, F(y)\,dy\,dx .
 \tag{9.13}
$$
The magnitude of the kernel is $O(a^{-d-1})$. Replacing the fields by $c_\lambda u_0$ costs $o(f^2 a^{-d-1})$ in absolute mean by (9.12). Now average the harmonic kernel twice over the balls and use
$$
 \nabla\nabla^T\Phi(t n)=(dnn^T-1)/(s_d t^d),\qquad |n|=1,\quad t>0 .
$$
The result of the replacement in (9.13) is
$$
 -\frac{4 d\lambda^2 c_\lambda^2 f^2 |v|}
           {s_d(2A_{v,0}|v|)^{d+1}}
               \big(d|\hat v\cdot u_0|^2-|u_0|^2\big),
       \qquad \hat v=v/|v|.
$$
Because (8.12) holds almost surely, we may take the absolute value before expectation. Thus if the asserted exclusion fails for arbitrarily small $a$, there would be normalized fields along a sequence $a\to0$ satisfying, **for all the chosen directions on the same field**,
$$
 \mathbb E\left|d|\hat v\cdot u_0|^2-|u_0|^2\right|=o(1).
 \tag{9.14}
$$
The nonzero lower bound on the absolute prefactor divided by $f^2 a^{-d-1}$ uses fixed $\lambda\ne0$.

By (9.1) the corresponding spatial $L^1$ means in the unit cell are $o(1)$ with $U_0$ in place of $u_0$, and thus with $U$ by (9.9). In three dimensions this is already impossible. The coordinate and pair-sum tests would make $\operatorname{Re}(U U^*)$ scalar if all vanished. For a complex vector this matrix has real rank at most two. On the unit sphere the sum of the absolute tests therefore has positive minimum, whereas $\|U\|$ is bounded below.

In two dimensions circular polarization is an algebraic exception, so use also the wave equation. We have
$$
 \|(\Delta/k^2+1)U\|\le C\sqrt f,\qquad \operatorname{div}U=0 .
$$
This is (9.7)–(9.8) after the transverse projection. Rescale to unit wavenumber by evaluating $U$ at a uniform observation position in a cell plus $x/k$. On the ball of radius two in $x$, the expected squared $H^2$ norm is bounded and the expected squared residual for $\Delta+1$ tends to zero by stationarity. The expected integral of the absolute tests from (9.14) there tends to zero. The expected mass $M=\int_{|x|<1}|U|^2$ of the rescaled field is bounded below. Weight the probability by $M/\mathbb E M$ and divide the fields by $\sqrt M$ on $M>0$. All three bounds persist since the quantities are quadratic. By Markov's inequality one can select deterministic fields with mass one, bounded $H^2$ on the larger ball and both errors tending to zero. They have a subsequence converging in $L^2$ on the unit ball (cut off and truncate Fourier series on a containing cube). The limit is a nonzero divergence-free solution of $\Delta U+U=0$ satisfying the tests pointwise, by interior smoothness. The latter follows, for example, by repeated local cutoff and Fourier derivative bounds for the Laplacian. On a neighborhood of any nonzero point the tests imply $U_2=\pm i U_1$ with fixed sign. The divergence equation then forces $\Delta U_1=0$ by applying $\partial_1\mp i\partial_2$, contradicting $\Delta U_1+U_1=0$ there. This completes the Maxwell exclusion.

## 9.4 Consequence for coherence

Section 8 showed that a positive-measure set of momenta with such an eigenvalue would supply the forbidden local identities. Hence for a.e. $p$ the spectral measures of (8.3) have no atoms in the stated interval, for all input vectors. For any finite complex cross spectral measure $\mu$ restricted to the interval,
$$
 \lim_{T\to\infty}\frac1{2T}\int_{-T}^T
            \left|\int e^{-it\sqrt E}\,d\mu(E)\right|^2dt=0.
$$
Expand the square, integrate in time and use dominated convergence, as the diagonal has zero product mass. This is physical wave time. In particular a coherent plane wave has no persistent line in this sense. A real dispersion pole with nonzero weight on an open range of momenta would give such atoms. The conclusion leaves room for slow time decay. It gives no claim of absence of localized states of the operator in a particular sample. The fiber operator on random variables and the operator on physical space have different point-spectrum questions.

**Numerical.** [check_bulk.py](../scripts/check_bulk.py) checks (9.1), the force scales, Newton and dipole pair derivatives, an independent stress flux integral, and the circular-polarization issue. Numerical evidence for the excluded branch is not needed.

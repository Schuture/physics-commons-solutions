# 5. Exact slab problem with closed diffraction orders

**Proved.** This section and [Sections 6](06-stack-rates.md) and [7](07-mean.md) give fixed-contrast transport results in two and three dimensions. These are laterally infinite samples of the random medium specified below. We take an infinite number of rows at fixed frequency *before* taking a frequency or contrast limit.

**Credit and scope.** The geometry is a stacked-slider construction, cf. Zhang, Stillinger and Torquato, [Stealthy Stacking Theorem, (9)–(12)](https://arxiv.org/pdf/1508.04728). The closest predecessor is Denis Titov, [Physics Commons PC-1333, submission 1842](https://github.com/OpenRSI-Foundation/physics-commons/issues/1842), in particular his [Theorem (1)](https://github.com/DTitovAI/physics-commons-research/blob/d1ca6ff0335ab8d21f741bb3a25c419cb82e315c/pc-1333-stealthy-disk-stack/proof.md) and [transfer equations (2)–(5)](https://github.com/DTitovAI/physics-commons-research/blob/d1ca6ff0335ab8d21f741bb3a25c419cb82e315c/pc-1333-stealthy-disk-stack/transfer.md). He established exponential loss in a random stack of disk rows for two-dimensional TE at small fixed excess permittivity, including oblique incidence. We build on his weighted transfer and endpoint comparison strategy. The vector electric-field reduction below treats spheres in three dimensions as well, and the static argument will allow arbitrary finite positive permittivity. We derive rates and a different proof of mean decay. Section 5 treats oblique incidence for the scalar equation. Sections 7B–7E do so for the vector equation.

## 5.1 Geometry and observables

Let $d=2$ or $3$, $x\in\mathbb R^{d-1}$ and $y\in\mathbb R$. At
$$
             (m+\omega_j v,j+1/2),\qquad
 m\in\mathbb Z^{d-1},\quad j\in\mathbb Z,\quad
 v=(1/2,\ldots,1/2),
 \tag{5.1}
$$
place balls of fixed radius $0<R<1/4$. Each $\omega_j\in\{0,1\}$ is an independent fair bit. Write $\sigma_j=(-1)^{\omega_j}$, $I$ for the indicator and $f=|B_R|$ for the volume fraction. Translate by a uniform point modulo the lattice. This law is stationary and translation ergodic by the same argument as in Section 1. The points are separated by at least one. The transverse lattice sum is supported on $G\in2\pi\mathbb Z^{d-1}$ and at $G=0$ the longitudinal sum has equal weight in each row, supported on $2\pi\mathbb Z$. This proves the exact gap $0<|q|<2\pi$ after decoration as well. Individual samples have transverse periods. Almost surely there is no period crossing the planes since it would impose a repeat or a complemented repeat of the independent bits. The random input is one bit per row. This does not model full-dimensional microscopic disorder.

Cut at host planes $y=0,N$ in the row coordinates, so the origin translation moves the cuts as well. The incident and transmitted amplitudes in identical homogeneous leads are $1,t_N$. We study the power $\mathcal T_N=|t_N|^2$ and the coherent transmitted plane amplitude $\mathbb E t_N$ with any common deterministic phase convention. There is only one propagating spatial order at the parameters used below. Transverse periods are imposed as exact Bloch conditions for an incident plane wave, without a finite-width approximation. In particular, a transverse torus of arbitrarily many periods with the same incident data gives the same solution in this sector.

Use permeability one, permittivity $1+\lambda I$, $\lambda>-1$, $\lambda\ne0$. In dimension three take the full system
$$
          \nabla\times\nabla\times F=k^2(1+\lambda I)F
 \tag{5.2}
$$
at normal incidence with unit incident polarization $e_1$. Reflection in each coordinate of the transverse lattice preserves every row. In the symmetry sector of that incident field only the first transverse component can have nonzero mean. The other transverse polarization is obtained by permutation, with identical transmission and no conversion. Equivalently the two-component zero-order transfer commutes with the sign changes and the permutation of transverse coordinates. In dimension two use (5.2) for an in-plane electric field with no variation in the omitted direction (TE in the convention of PC-1333). For the perpendicular electric polarization in two dimensions use the scalar equation
$$
          -\Delta F=k^2(1+\lambda I)F .
 \tag{5.3}
$$
For this scalar problem one may take transverse momentum $ks$, $|s|<1$, removing $e^{iks\cdot x}$ from the field.

There is also an exact elastic realization of (5.3) in **both** dimensions. Choose constant density $\rho>0$, constant shear modulus $\mu>0$ and a varying first Lamé parameter $\lambda_L$ with $\lambda_L+2\mu=C_0/(1+\lambda I)$, where $C_0>0$. Choose $\mu$ small enough that the bulk moduli are positive. Set $k^2=\rho\Omega^2/C_0$. For displacement $\nabla F$, the elastic operator
$-\mu\Delta u-\nabla((\lambda_L+\mu)\nabla\cdot u)$ equals $\nabla[-(\lambda_L+2\mu)\Delta F]$ and (5.3) gives the eigen-equation at angular frequency $\Omega$. This identity holds distributionally across interfaces. The scalar solution is locally $H^2$ by the Laplacian equation. Conversely the curl of an outgoing field with no incident shear wave satisfies a free constant-coefficient equation on the whole space and vanishes in the plane-wave sector away from thresholds (expand into individual transverse orders). This excludes mode conversion for this choice. Equal leads give the same longitudinal power ratio. Shear waves can propagate freely and we only claim attenuation in the longitudinal channel.

## 5.2 Exact reduction

Use the transverse torus of volume one. The letter $u$ denotes the propagating-order field, $Z=(u,u'/k)^T$, $\iota u$ its constant transverse embedding (along $e_1$ in (5.2)) and $\pi F$ the corresponding transverse average. In this subsection $\pi$ used as an operator is distinguished from the circle constant. Allow empty rows, including all exterior rows in a finite slab. Put $\tau^2=1-|s|^2$ for (5.3) and $\tau=1$ for (5.2). The equations for the slowly growing solutions on the line are
$$
 F=\iota u+\lambda K_k I F,\qquad
 Z'=k\left[
 \begin{pmatrix}0&1\\-\tau^2&0\end{pmatrix}Z
       -\lambda e_2\pi(IF)\right].
 \tag{5.4}
$$
Here the $e_2$ in the second equation is in transfer space. For the scalar case the mean multiplier of $K_k$ is zero and the nonzero transverse modes have convolution kernels
$$
 k^2 R_G(h),\qquad R_G(h)=\frac{e^{-\alpha_G |h|}}{2\alpha_G},
 \qquad\alpha_G=(|G+ks|^2-k^2)^{1/2}.
$$
For (5.2) the mean multiplier is minus the projection onto the longitudinal coordinate. For $G\ne0$ the matrix kernel is
$$
            (k^2 1+\nabla_G\nabla_G^T)R_G,\qquad
  \nabla_G=(iG,\partial_y)^T,\qquad \alpha_G=(|G|^2-k^2)^{1/2}.
 \tag{5.5}
$$
In particular $\partial_y^2 R_G=\alpha_G^2 R_G-\delta_0$. The formula follows by multiplying $\nabla\times\nabla\times-k^2$ by $k^2 1+\nabla\nabla^T$ to get $k^2(-\Delta-k^2)$ on vector fields. There is no homogeneous closed-order solution growing more slowly than $e^{\alpha_G|y|}$ at both ends. Indeed in the vector case a homogeneous solution has divergence zero and then obeys the scalar homogeneous equation componentwise. Conversely (5.4) gives the original equations in distributions with no differentiated constitutive interfaces left over. The curl in (5.2) is locally square integrable, since in (5.5) only $k^2\nabla_G\times R_G$ contributes to it and has bounded convolution norm uniformly in the closed orders. This verifies the weak-field class used for flux balance. For (5.3) the corresponding derivatives give local $H^1$ and the scalar equation gives local $H^2$.

## 5.3 Invertibility, including large contrast

Given a section $y_0$ use $L^2$ in $x,y$ with multiplier $e^{-\delta|y-y_0|}$ on the norm, i.e. on the function before taking the ordinary norm. All operators below are on that space or its transverse means. For fixed admissible contrast and $k$ sufficiently small, two positive weights $0<\delta_1<\delta_2$ independent of the sequence can be used, including for all $|s|\le1$ in the scalar problem. We justify this assertion.

* At $k=0$, $K_0$ is zero for the scalar problem. In the vector problem $K_0=-\Pi$ on the unweighted space, where $\Pi$ is the longitudinal orthogonal projection in full Fourier variables (projection onto $(G,\xi)$, the last frequency dual to $y$). The value at the isolated zero frequency is irrelevant on this space. Hence $1+\lambda\Pi I$ is invertible uniformly in $I$. Solve first for $IF$ by inverting $1+\lambda I\Pi I$ on the occupied subspace, bounded below by $\min(1,1+\lambda)>0$, then recover $F$.
* Conjugating $K_0$ by the weight changes its unweighted operator norm by $O(\delta)$. Away from the contact term every nonzero-order kernel is bounded by $C |G| e^{-c|G||h|}$. The weight ratio minus one is bounded by $\delta |h|e^{\delta|h|}$. Apply the $L^1$ convolution bound uniformly per mode and sum squares. The contact term is unchanged. The same kernels at small $k$ depend analytically in norm on $k$, by uniform bounds on a complex disk with positive real parts of the roots, using the polynomial continuation of $|G+ks|^2$ from real $k$. In particular they converge in weighted norm to the static ones. This proves the uniform inverse for $1-\lambda K_k I$ by small perturbation. It works on a small neighborhood of the contrast in question.
* Prescribe $Z_0$ at $y_0$. In the second equation integrate from that section. The anchored primitive has norm at most $1/\delta$ by one-sided convolution on each half-line. After the first inverse the remaining equation for $Z$ is a contraction for small enough $k$. Both weights yield the same solution by inclusion and uniqueness. At any two finite sections these weighted spaces are equivalent. Reanchoring therefore gives exact composition of transfers, which are invertible. Endpoint evaluation on a cell is bounded by integrating (5.4).

We will also use fixed $0<k<\pi$ at normal incidence with sufficiently small $|\lambda|$. The first inverse then follows from the closed-order bounds alone. In the second equation use variation of constants with the host rotation, so the Volterra integral from $y_0$ multiplies only the contrast term. The evolution kernel has norm one on the real axis, or at most $C e^{|\operatorname{Im} k||y-t|}$ nearby. The contraction follows for small $|\lambda|$. The estimates can use a common small contrast on a compact frequency range extending slightly beyond $[0,\pi]$ for normal incidence, since the next transverse threshold is $2\pi$.

The one-cell transfer $M(\omega)$ is real. For Maxwell at normal incidence this follows by using real fields. For (5.3) at nonzero $s$ every transverse Fourier multiplication matrix of $I$ is real by inversion symmetry and the kernels are real in mode coordinates. If sequences agree in the rows with $|j|\le l$ about a reference cell, the difference of solutions has a forcing term involving $(I-\tilde I)F$. Its $\delta_2$ norm is bounded by $C e^{-(\delta_2-\delta_1)l}$ times the $\delta_1$ norm of $F$. Applying the inverses and evaluating at a section proves exponential locality of the transfer. All estimates apply on smaller complex neighborhoods of the expansion parameters, so Taylor coefficients and remainders divided by the first omitted power have this same locality by the Cauchy integral formula.

## 5.4 From the infinite cocycle to a finite scattering experiment

For vacuum tails only decaying closed orders occur in either lead. Conversely any physical scattering solution in the incident sector belongs to the weighted class. The zero-order transfer across the finite slab has determinant one. For example, conservation of the Maxwell flux follows by testing the weak equation with the field times a real longitudinal cutoff and taking imaginary parts. The transverse integral of $\operatorname{Im}[(\overline F\times(\nabla\times F))\cdot e_y]$ is constant in $y$, up to the convention for its overall sign. This test is valid by approximation in the local field and curl norm. In the scalar case use $\operatorname{Im}(\bar F\partial_y F)$ and the phase-matched boundary conditions. In the leads the closed orders vanish at infinity, leaving $k\operatorname{Im}(\bar u Z_2)$, and any initial $Z$ is allowed by the construction. For a real two-dimensional transfer conservation for all complex data gives determinant one. Formula (3.2) applies with lead scaling $\operatorname{diag}(1,1/\tau)$ when $\tau>0$. It supplies existence and uniqueness for incident data as the matching denominator cannot vanish. At the scalar grazing endpoints we use the transfer only, without a power assertion.

An individual interior $M$ need not have unit determinant in the coordinates $Z$. Normalize it to
$$
               A=M/\sqrt{\det M}.
 \tag{5.6}
$$
Use the branch near one, which exists by the parameter bounds near zero frequency or zero contrast. For vacuum tails the product across the occupied block is unchanged. In the indicated regimes the matrices have norms and inverse norms at most $B$ with $B$ as close to one as required in the original coordinates, since the limiting matrix is identity or a host rotation. Choose $B^2 e^{-\delta}<1$ where $\delta>0$ is the locality exponent. In the fixed-frequency small-contrast case use normal incidence. If two sequences share a future from the starting section, the right ratio of their products is uniformly bounded, with uniformly bounded inverse. More explicitly, for products $P_n,Q_n$ starting at this section, consecutive $Q_n^{-1}P_n$ differ by at most $C B^{2n+1} e^{-\delta n}$, by factoring the last step. For a common past use the reversed inverse transfers, yielding a bounded left ratio at the ending section. For agreement only inside the slab, splice one sequence's past to the other's future within the common block and apply the two comparisons. Hence norms for any two continuations are comparable by fixed constants independent of $N$. The argument includes vacuum continuations.

In particular (3.1) for (5.6) with independent occupied bits computes the exact almost sure rate $-\lim_N N^{-1}\log |t_N|$, and inverse moment bounds for its norm pass to mean power by (3.2). This is where keeping all closed orders and controlling both boundaries are essential.

**Numerical.** The [small checks](../data/check_stack.txt) compare flux, determinant, power and the sensitivity to changing distant tails for matrix discretizations. The estimates of this section concern the full operator.

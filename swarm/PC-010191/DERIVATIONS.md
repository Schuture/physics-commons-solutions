# Checks of the collisionless calculation

These arguments apply to the Euler equation at $c=\infty$ for the uniform preparation in §2 of `solution.md`. They give the orbit criterion, phase-space measure and finite-time regularity independently of the numerical code.

## Energy test

Put $B=\lambda_B>0$, $a=\sqrt{2V_0}$ and $y=x/\ell$. Then

$$
 \frac{dy}{d\tau}=\frac{\lambda}{B},\qquad
 \frac{d\lambda}{d\tau}=\frac{\pi V_0}{B}\sin(2\pi y).
$$

The two terms in $d(\lambda^2+V_0\cos 2\pi y)/d\tau$ cancel. Turning points require $\lambda=0$. For $-V_0<E<V_0$ there are two turning points per well, for $E>V_0$ the sign of $\lambda$ stays fixed, and $E=V_0$ is the separatrix. The stationary points have zero measure in the continuous ensemble.

At fixed $|\lambda_0|=B$, trapping means $|\sin(\pi y_0)|>B/a$. When $a>B$ its measure on one unit cell is $1-2\arcsin(B/a)/\pi$, otherwise zero. With a Gaussian pair normalized to unit mass, integrate its density $g$ from $-a|\sin(\pi y_0)|$ to $+a|\sin(\pi y_0)|$ before averaging over $y_0$. The two shifted Gaussians have identical interval mass by reflection. This gives the CDF integral in §3.1. Positivity for every $V_0>0$ and $\sigma_\lambda>0$ follows by integrating a strictly positive function over a set of positive area.

## Time evolution and quadrature

Measure the angle from the trap minimum by $\theta=\pi(y-1/2)$ modulo $\pi$, centered on zero. Let
$$
 p=\sqrt{E+V_0}=\sqrt{\lambda^2+a^2\sin^2\theta},\quad
 b=\max(a,p),\quad m=\frac{\min(a,p)^2}{b^2},\quad K=K(m).
$$
Here $m$ is the elliptic parameter, the square of the modulus used in the [NIST addition formulas](https://dlmf.nist.gov/22.8) and [Jacobi derivative identities](https://dlmf.nist.gov/22.13). $K$ is the complete elliptic integral of the first kind. For a phase $u$ advancing at $\dot u=\pi b/B$, the Jacobi functions with parameter $m$ give

| Orbit | $\sin\theta$ | $\cos\theta$ | $\lambda$ |
|---|---|---|---|
| $0<p<a$ | $(p/a)\operatorname{sn}u$ | $\operatorname{dn}u$ | $p\operatorname{cn}u$ |
| $p>a$, positive direction | $\operatorname{sn}u$ | $\operatorname{cn}u$ | $p\operatorname{dn}u$ |

The identities $\operatorname{sn}'=\operatorname{cn}\operatorname{dn}$, $\operatorname{cn}'=-\operatorname{sn}\operatorname{dn}$ and $\operatorname{dn}'=-m\operatorname{sn}\operatorname{cn}$ verify $\dot\theta=\pi\lambda/B$ and $\dot\lambda=-\pi a^2\sin\theta\cos\theta/B$. On rotating orbits the angle is continued modulo $\pi$. The negative direction gives the same cosine projection by inversion symmetry. On oscillating orbits $\lambda$ changes sign under $u\mapsto u+2K$, hence the even observables have period $2K$ as well.

The Jacobian follows from $|\partial\lambda/\partial p|_\theta=p/|\lambda|$ and $|\partial\theta/\partial u|_p=|\lambda|/b$. Therefore $dy\,d\lambda=p\,dp\,du/(\pi b)$. Use $u$ at observation time, $\Delta=\pi b\tau/B$, and $\Lambda_p$ the last column of the table. The dimensionless signed spectrum for each orbit class is

$$
 C_\mathcal{I}(k,\tau)=\int_{\mathcal I}\frac{2p\,dp}{\pi b}
 \int_{-K}^K du\,g(\Lambda_p(u-\Delta))\cos(k\Lambda_p(u)),
 \qquad \mathcal I=(0,a)\ \text{or}\ (a,\infty).
$$

The factor two covers both halves of the oscillation or both rotation directions. The full $R$ is the modulus of the sum $|C_{(0,a)}+C_{(a,\infty)}|$ divided by the total zero mode. The trapped zero mode is $P_{\rm tr}$ at every time. The orbit average in `mixed` replaces the shifted $g$ by its average on $[-K,K]$. To count first turns on the oscillating branch, choose **initial** phase $-K\le u_0<K$ so $\lambda_0\ge0$. Its first turn is at $K$. Thus the first-turn fraction by $\tau=1$ integrates $g(\Lambda_p(u_0))$ over $\max(-K,K-\pi a/B)\le u_0\le K$ with the same $2p/(\pi a)$ weight. The other half-cycle gives the same answer.

`collisionless.py` splits the integral at $p=a$. On either side $p=a\pm D e^{-q}$ with $0\le q\le30$. The minus side has $D=a$ and the plus side $D=\sqrt{a^2+(B+10\sigma_\lambda)^2}-a$. Further rotation energies require $|\lambda_0|>B+10\sigma_\lambda$. The thin gap next to the separatrix is checked by total and trapped mass. A composite Gauss–Legendre rule in $q$ and periodic midpoints in $u$ resolve the logarithmic increase in $K$. The first-turn calculation uses Gauss–Legendre quadrature for its nonperiodic inner integral.

The cosine projection accelerates the sum over the 179 sampled modes by expanding $e^{-ik\lambda}$ through degree seven in the offset from the nearest point on a periodic grid of 16384 points over $[-2.8,2.8)$. The phase offset is at most $200(2.8)/16384$, so the per-unit-mass Taylor remainder is bounded by $(560/16384)^8/8!$. Taking real parts gives the cosine sum. Direct evaluation checks five modes at each time and resolution. The quadrature refinement is a numerical sensitivity check, separate from this Taylor bound.

## Finite-time smoothness for the specified Liouville data

The vector field above is smooth on the cylinder. Its first derivative and all higher derivatives are bounded. The bounded acceleration gives $|\lambda(\tau)-\lambda(0)|\le\pi V_0|\tau|/B$ and prevents escape to infinite rapidity in finite time. Differentiating the flow with respect to the endpoint gives a linear variational equation with bounded coefficients for the first derivative. At order $j$ the forcing is a sum of products of bounded derivatives of the vector field and derivatives of the flow of orders $<j$. Induction and the integral inequality for a linear ODE bound each derivative uniformly in the endpoint on a fixed finite time interval. This applies equally to the inverse flow.

The flow has zero divergence. The transported density is therefore $g(\lambda_{-\tau}(y,\lambda))$ up to its constant mass. Every rapidity derivative is a finite sum involving derivatives of $g$ evaluated at the backward rapidity, multiplied by bounded flow derivatives. The rapidity shift is bounded, and all derivatives of $g$ have Gaussian tails times polynomials. Hence integration over the compact spatial cell commutes with every such derivative and the projected derivatives are integrable in rapidity. Repeated integration by parts gives $R(k)\le C_j(\tau)|k|^{-j}$ for each positive integer $j$ at fixed finite $\tau$ and positive width.

This excludes a literal finite-time cusp for these collisionless smooth data. The bounds can grow rapidly with time and permit apparent power laws over finite intervals of $k$. They say nothing about zero-width launches, the infinite-time limit, the nonlinear finite-$c$ equation or the interacting quantum gas.

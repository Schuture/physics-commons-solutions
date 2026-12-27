# A deterministic obstruction at frequency zero

**Theorem K (proved).** Use [(1)](localization.md) on $\mathbb R^3$ in physical coordinates. Take **any** measurable scalar $1\le e(x)\le M<\infty$, $Q=I$. There is no probabilistic hypothesis. Let $U(t)=\exp(2\pi i t T)$. Fix a real, smooth, nonnegative, radial $\phi$ of integral one, supported in the ball of radius $1/4$. Use the following probes centered at $x$ with any real unit vector $v$:
$$
 \begin{split}
 m_{x,v}&=(v\phi(\cdot-x),0),\\
 \xi_{q,x,v}&=T^q m_{x,v},\qquad q=0,1,\\
 \xi_{1,x,v}&=(0,-i e^{-1} C(v\phi(\cdot-x))),\qquad C=(2\pi)^{-1}\operatorname{curl}.
 \end{split}
$$
The probe of order one is a **fixed compact physical pulse** up to an irrelevant phase. More precisely one prescribes its electric displacement, which is smooth and divergence-free, independent of the dielectric. Its energy is bounded above and away from zero by constants depending at most on $M,\phi$. The order-zero probe need not be divergence-free. Its projection onto positive frequencies satisfies the Maxwell constraints.

There exist constants $R>4$, $0<a<1/2$, $0<c_1<c_2<\infty$, $c>0$, $C_*<\infty$ depending only on $M,\phi$ such that for all sufficiently small $f>0$:

* **Local spectral weight.** With $J_f=(af,f)$, uniformly in $x,v$,
$$
 c f^{3+2q}\le\|1_{J_f}(T)\xi_{q,x,v}\|_W^2
       \le\|1_{(0,f]}(T)\xi_{q,x,v}\|_W^2\le C_* f^{3+2q}.             \tag{K1}
$$
* **Time and distance test.** For **every** $x,y$ with $R/f\le |y-x|\le 2R/f$, any input polarization $v$ and $p,q\in\{0,1\}$ one can take a real unit receiver polarization $w$ specified by (K7) below so that
$$
 f\int_{c_1/f}^{c_2/f}
 \left|\left\langle\xi_{p,y,w}, U(t)1_J(T)\xi_{q,x,v}\right\rangle_W\right|^2dt
                    \ge c f^{6+2p+2q}.                               \tag{K2}
$$
This holds for $J=J_f$, for $J=\mathbb R$ (unfiltered), and for $J=(0,b)$ with **any fixed** $b>0$ once $f$ is sufficiently small depending also on $b$. For the unfiltered assertion one can take $c_1=R/2$ by finite speed. In particular (K2) works for physical pulses and receivers of fixed support. In that case $p=q=1$ and the power is ten. For $J_f$ the power is sharp for these probes by (K1) and Cauchy–Schwarz.
* **Energy moments.** Put $\mathcal A_f(x)=\{z:R/(2f)<|z-x|<3R/f\}$. Under the same hypotheses,
$$
 f\int_{c_1/f}^{c_2/f}
 \|1_{\mathcal A_f(x)} U(t)1_J(T)\xi_{q,x,v}\|_W^2\,dt
                        \ge c f^{3+2q}.                             \tag{K3}
$$
For either fixed $J$ above and $s\ge3+2q$,
$$
   \sup_{t\ge0}\int (1+|z-x|)^s
              |U(t)1_J(T)\xi_{q,x,v}(z)|_W^2\,dz=\infty .            \tag{K4}
$$
In particular (7) with interval $(0,b)$ fails **deterministically** for all $s\ge3$, taking order zero probes. Even restricting to the physical order one inputs it fails for $s\ge5$. For these inputs (K3) gives a lower Cesàro transport power $s-5$ for $s>5$, also **without** filtering. The conclusions apply, for example, to every packing of nonoverlapping identical dielectric inclusions of arbitrary bounded shape, contrast and arrangement.

The lower bound in (K3) for $J_f$ is a constant fraction of the energy **in this shrinking band**, which is small in absolute terms. Times and distances are of wavelength order with constants that can be large. This is a restriction on dynamical localization uniform down to zero. It neither excludes pure point spectrum approaching zero nor implies transport to arbitrary distances at any *fixed* band bounded away from zero. For ordinary finite-range sphere disorder [X](rayleigh.md) and [U](velocity.md) reach much farther. The interval in the weak-crystal existence theorem lies away from the threshold. [Numerical tests](../code/threshold.py) and [log](../data/threshold.log) check normalizations, signs, powers, finite spectral algebra and the vacuum limit.

## 1. A uniform magnetic estimate

For any vector $\Psi=(H,E)$ with spectral support $0<|T|\le u$, we have
$$
       \|H\|_\infty\le C_M u^{3/2}\|\Psi\|_W,\quad
       \|1_{\{0<|T|\le u\}}(T)m_{x,v}\|_W\le C_M u^{3/2}.             \tag{K5}
$$
In indicators we also use $T$ inside braces for the spectral variable. Here is the elliptic input and its verification. Use Kang and Kim, [arXiv:1011.3874v2, Theorem 3.1, (3.2)](https://arxiv.org/pdf/1011.3874v2), with their domain $\mathbb R^3$, scalar coefficients $a_{\rm KK}=e^{-1}$, $b_{\rm KK}=1$ (condition (2.1) with $\nu=1/M$), and exponent two. Indeed $H$ is divergence-free, is in global $H^1$ by Fourier transformation since both $H$ and its curl are square integrable, and is in $Y^{1,2}$ by (2.2) there applied to smooth compact approximants. In distributions
$$
 \operatorname{curl}(e^{-1}\operatorname{curl} H)-\nabla\operatorname{div}H
                    =4\pi^2 (T^2\Psi)_H
$$
by (1), exactly the weak equation (2.3) for each real and imaginary part. The right side has $L^2$ norm at most $4\pi^2 u^2\|\Psi\|_W$. Apply (3.2) at radius $1/u$ about every point. The terms are bounded by a constant times $u^{3/2}\|\Psi\|_W$ and $u^{-1/2}u^2\|\Psi\|_W$, proving the first bound. Integrate against the probe and take the dual norm for the second. No regularity across interfaces has been assumed for the electric component. Applying $T^q$ in (K5) on this spectral space costs at most $u^q$, proving the upper bound of (K1).

A consequence for multiplier errors will be useful. If $|h(s)|\le B(1+|s|)^{-8}$, then
$$
 \big|\langle\xi_{p,y,w},h(T/f)1_{\{T\ne0\}}(T)\xi_{q,x,v}\rangle_W\big|
                       \le C_M B f^{3+p+q}.                          \tag{K6}
$$
Split at $|T|=f$ and on the outer intervals $2^j f<|T|\le 2^{j+1} f$, $j\ge0$. Apply (K5) on both factors, commuting powers of $T$ onto those projections, and sum the geometric bound with exponent $3+p+q-8<0$. This also works after restricting to arbitrary Borel subsets. On a static component only $p=q=0$ can contribute.

## 2. Why a signal is forced in a broad relative band

Let $P_0$ be the projection onto the kernel. Its magnetic block is exactly the ordinary gradient projection, independently of $e$. In Fourier coordinates it is $k k^T/|k|^2$ for $k\ne0$. Hence at $r=|y-x|>1$, $\omega=(y-x)/r$,
$$
 \begin{split}
 A(\omega)&=3\omega\omega^T-I_3,\qquad w=A(\omega)v/|A(\omega)v|,\\
 \langle m_{y,w},P_0m_{x,v}\rangle_W
                 &=-\frac{w^T A(\omega)v}{4\pi r^3},\qquad
                          1\le w^T A(\omega)v\le 2.                 \tag{K7}
 \end{split}
$$
Indeed the off-diagonal gradient kernel is minus the Hessian of $1/(4\pi r)$, the inverse of $-\Delta$ by the unit flux at zero. More explicitly $-\nabla(-\Delta)^{-1}\operatorname{div}$ applied to the smooth probe is a curl-free square integrable field with the same divergence as the probe, so equals that Fourier projection. Each entry of its off-diagonal kernel is harmonic separately in each position. Both radial integrations leave it unchanged by spherical means. Finally $A$ has eigenvalues $2,-1,-1$.

Fix a real even smooth $0\le\chi\le1$, one on $[-1/2,1/2]$ and zero for $|s|\ge1$. Use the first-order finite speed proved in [V, Section 4](pulse.md). Between the two probes the matrix element of $\chi(T/f)$ obeys, for $fr\ge4$, $f\le1$, every $l\ge1$,
$$
 \big|\langle m_{y,w},\chi(T/f)m_{x,v}\rangle_W\big|
                         \le C_{l,M,\chi} f^3(fr)^{-l}.              \tag{K8}
$$
To verify the factor $f^3$, write $\chi(T/f)$ by Fourier inversion in $U(s/f)$ and multiply its integrand by $\theta(s/(fr))$, where $\theta$ is smooth, zero on $[-1/4,1/4]$ and one outside $[-1/2,1/2]$. The discarded part of the matrix element vanishes exactly by separation. The new multiplier is bounded at $\lambda/f$ by
$C_l(fr)^{-l}(1+|\lambda/f|)^{-8}$.
Indeed $\widehat\chi$ and all its derivatives decrease faster than any power by integration by parts, and the first eight derivatives of the product have $L^1$ bounds $C_l(fr)^{-l}$. Integrate by parts again. Apply (K6) on the nonzero spectrum and (K7) on the kernel, using $r^{-3}\le f^3$. Just the operator norm of the time tail would lose the small-frequency factor in (K8).

Set $D_a(s)=\chi(s)-\chi(s/(2a))$ with $0<a<1/4$. This vanishes outside $a<|s|<1$. By (K5), $\chi(T/(2af))-P_0$ contributes at most $C_M(2af)^3$ between magnetic probes. Thus
$$
 \left|\langle m_{y,w},D_a(T/f)m_{x,v}\rangle_W
             -\frac{|A(\omega)v|}{4\pi r^3}\right|
              \le C_{l,M,\chi} f^3(fr)^{-l}+C_M(2af)^3 .            \tag{K9}
$$
First choose $R$ sufficiently large with $l=5$, then $a$ sufficiently small that the right side is at most $1/(8\pi r^3)$ throughout $R\le fr\le2R$. These constants are independent of the dielectric and the frequency. The static projection explains the noncancellation in this estimate. The operator $D_a(T/f)$ itself **annihilates** that projection.

Changing the sign of the electric field conjugates $T$ to $-T$ and fixes every $m$. Hence the positive-frequency part contributes exactly half the left matrix element before subtraction in (K9). By Cauchy–Schwarz with (K5) for the receiving probe this gives the missing lower bound of (K1) for $q=0$. On $J_f$ multiplication by $T$ costs at least $af$ in norm, giving the other case.

## 3. Conversion to propagation

For $j=p+q$ take the smooth multiplier $F_j(s)=D_a(s)/s^j$, set to zero near zero. Then
$$
 \langle \xi_{p,y,w}, F_j(T/f)\xi_{q,x,v}\rangle_W
              = f^j\langle m_{y,w},D_a(T/f)m_{x,v}\rangle_W.          \tag{K10}
$$
This follows by spectral calculus with the two powers on the magnetic probes. Thus we have a lower bound $c_0 f^{3+j}$ on the absolute value in (K10) by (K9), taking $c_0=1/(64\pi R^3)$. The same bound holds if we include the projection to any of the following **symmetric** sets $B$:
$$
       J_f\cup(-J_f),\qquad \mathbb R,\qquad
                    \{0<|\lambda|<b\}\quad (f<b).
$$
For the last set there is no static component. We now localize the inverse Fourier representation
$$
 \int \widehat F_j(s)\,\langle\xi_{p,y,w},U(s/f)1_B(T)\xi_{q,x,v}\rangle_W\,ds .
$$

**Late times.** Multiply by a smooth time cutoff equal to one for $|s|\le L$, vanishing for $|s|\ge2L$, rescaled from one fixed cutoff into $[0,1]$. The omitted part costs at most $C L^{-1}f^{3+j}$ by the same derivative estimate and (K6). The static contribution when present satisfies this too by (K7). Take $L>2R$ sufficiently large for the cost to be at most $c_0 f^{3+j}/4$ for all three $j$.

**Early times.** Remove the part with a smooth factor $\tau(s/h)$, where $0\le\tau\le1$ is one for $|s/h|\le1$, zero for $|s/h|\ge2$, $0<h<R/4$. For $B=J_f\cup(-J_f)$ the removed part costs at most $C h f^{3+j}$ by (K5) on both probes and boundedness of $\widehat F_j$. For $B=\mathbb R$ it vanishes by finite speed, since $2h/f<r-1/2$. For $B=\{0<|\lambda|<b\}$ compare to that unfiltered, vanishing part. The omitted static contribution costs at most $C h f^3$ when $j=0$ by (K7), zero otherwise. On $|\lambda|\ge b$ the multiplier for these early times is at most $C_h (f/b)^8$ by integration by parts eight times. The unprojected probes have uniformly bounded norms. Thus first choosing $h$ small and then $f$ sufficiently small also bounds the total early error by $c_0 f^{3+j}/4$. This step avoids treating an instantaneous sharp projection as a compact spatial preparation.

By Cauchy–Schwarz in $s$, using $\|\widehat F_j\|_2<\infty$, the integral of the squared matrix element on $h\le |s|\le2L$ is at least $c' f^{6+2j}$, with $c'>0$. For the symmetric sets omitting zero, the negative-band matrix element at time $s/f$ equals $(-1)^j$ times the positive one at $-s/f$, by the sign-changing unitary. Thus the same conclusion holds for the positive part alone on this two-sided time range, up to a factor four. Finally the product of complex conjugation and the sign-changing unitary is antiunitary, commutes with $T$ and fixes both probes. For each chosen spectral set this shows equality of absolute values at opposite times. Substituting $s=ft$ proves (K2).

Use $p=0$ in (K2) and integrate over the indicated annulus of centers $y$, volume of order $f^{-3}$. At any one time each squared matrix element is at most $\int \phi(z-y)|H(z)|^2\,dz$ by Cauchy–Schwarz. Upon integration in $y$ the weight is at most one and supported in $\mathcal A_f(x)$. This gives (K3). In particular we used a local average of a component of the field, without differentiating an unknown electric field at a rough interface.

## 4. The borderline moment

For $s>3+2q$, (K3) already proves (K4). In detail over $[0,t_*]$ take $f=c_2/t_*$. Dividing the integral of the moment by $t_*$ gives a lower bound $c_s t_*^{s-3-2q}$ for all sufficiently large $t_*$, also a positive constant at equality. We prove divergence of the supremum also at equality. This needs more than summing estimates at different times.

Fix $s=3+2q$ and $\Psi(t)=U(t)1_J(T)\xi_{q,x,v}$ for either fixed $J$ in the statement. Suppose the moment were uniformly bounded. It is then bounded also over negative time by the antiunitary symmetry. The orbit would be precompact in unweighted-in-position energy norm. Indeed its spatial tails are uniformly small, and on bounded sets it is precompact. To verify the latter, first truncate to $0<|T|\le B_0$ with $B_0$ large, keeping any static part separately as one fixed vector. The high tail has uniformly small global norm by spectral calculus. For the truncation, curls of both triples are uniformly bounded in $L^2$, and both weighted divergences vanish. After a smooth cutoff to a bounded cube the same quantities are bounded, by the product rules. The argument of [(18)](localization.md) with the scalar weight $W$ gives compactness directly. For differences of two cut fields, in their squared weighted norm the contribution of Fourier modes above $K$ to the pairing with the weighted difference is $O_{B_0}(1/K)$ by splitting into transverse and longitudinal components. Select convergent subsequences for both lists of low Fourier coefficients on a common enclosing torus. The differences become Cauchy in the weighted norm by taking $K$ large. This proves the required local compactness and hence precompactness.

For any fixed target time $t_0$ and any tolerance $\epsilon>0$, each time $t$ can now be changed by a shift of absolute value bounded by $B(\epsilon)$ so that the changed field is within $\epsilon$ of $\Psi(t_0)$ in norm. In fact choose a finite $\epsilon$-net of orbit points $\Psi(\tau_i)$ and let $B(\epsilon)=\max|\tau_i|$. Approximate $\Psi(t-t_0)$ by one of them and translate by $t_0-\tau_i$. This produces the time $t-\tau_i$.

By (K3), at some time $t=t_f$ the squared norm in $\mathcal A_f(x)$ is at least $c' f^s$, for every sufficiently small $f$. After any time shift of size at most $B(\epsilon)$ the squared norm in
$$
          \mathcal A'_f(x)=\{R/(4f)<|z-x|<4R/f\}
$$
is still at least $c' f^s$ if $f$ is small enough. Indeed finite speed in reverse maps input supported outside the larger annulus to fields vanishing in the smaller one. The part in the larger annulus has operator norm cost at most one. Thus the moment on $\mathcal A'_f(x)$ is at least a fixed $b_*>0$ after the shift.

Inductively suppose a moment at least $k b_*/2$ has been attained on a finite union of bounded annuli at some $t_0$, starting with the empty set. Take $\epsilon$ so small that a norm change of $\epsilon$ loses at most $b_*/2$ of that moment on this union, possible because the weight is bounded there. Choose $f$ small enough for $\mathcal A'_f$ to be disjoint from it and for the preceding finite speed argument with $B(\epsilon)$. Shift $t_f$ to approximate $t_0$ as above. The moment on the enlarged union is now at least $(k+1)b_*/2$. This contradicts any uniform bound, proving (K4).

For (7) place the center at the middle of one source cube. The fixed input is supported there, and the sum of the weighted squared operator norms dominates the moment for each time up to a constant by comparing cell and spatial weights. The resulting failure of (7) requires no averaging. In the other direction, even very strong localization on separate intervals with diverging constants as the frequency tends to zero is compatible with this argument.

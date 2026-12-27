# Certificate for the fixed-label ring comparison

This supplies the localized-limit argument for [§3 of the solution](solution.md). It also gives a pair of indistinguishable vacuum inputs with different outputs for the inverse problem. Everything is in the same site basis and the same evolution time. No assumption about a synchronous entanglement reconstruction is used.

## Equal input and two target generators

Take $a=2\pi/L$, $L=2M$ even, $s=(-1)^{M-1}$ and the one-body operator

$$
(h_\beta\psi)_j=-\tfrac12\left[v(\theta_j+a/2)\psi_{j+1}
                  +v(\theta_j-a/2)\psi_{j-1}\right],\quad
\psi_{j+L}=s\psi_j,\quad \theta_j=aj .
$$

The two weights are $v_0=1$ and $v_*=(5-4\cos\theta)/3$ ($\beta=\log(3)/2$). Interpolate linearly between them. In the plane-wave basis $e^{ikj}$ with $e^{ikL}=s$, the constant part is diagonal. For a coefficient $-B\cos\theta$ the matrix element from $k$ to $k+a$ is $B\cos(k+a/2)/2$. Both links crossing from $\cos k>0$ to $\cos k<0$ vanish because the midpoint is a Fermi point. The blocks stay invariant throughout. The even-to-odd submatrix has determinant

$$
(-1/2)^M\left[\prod_{j\ {\rm even}}v(\theta_j+a/2)
+(-1)^{M-1}s\prod_{j\ {\rm odd}}v(\theta_j+a/2)\right].
$$

Both products are positive and the sign between them is plus. The full matrix, whose diagonal parity blocks vanish, is therefore invertible throughout. The filled block stays negative and the empty block positive. They give the same occupied projector and hence the same many-body vacuum ray in both problems. The Hamiltonians differ on bonds and are not constant rescalings of one another.

This pair suffices to disprove uniqueness of the time generator from the vacuum with those fixed labels. It also fixes all equal-time MI values. The two largest per site are at the two neighbors, by the geometric series for the occupied projector given in §3.2. Repeating a stationary vacuum snapshot adds no information.

## Localized one-particle sequence

Use $t=a\,t_{\rm lattice}$. The carrier $i^j$ converts the boundary condition to an antiperiodic one for the envelope since $s/i^L=-1$. Let

$$
P=\lfloor L^{1/2}\rfloor,\quad W=\lfloor L^{1/3}\rfloor,\quad
w_d=1-\frac{|d|}{W+1}\quad(-W\le d\le W),\quad S=\sum_d w_d^2.
$$

For all sufficiently large $L$, $P-W\ge0$ and $P+W<M$. Choose $\theta_0=\pi/3$ and

$$
f_0(\theta)=
\frac{e^{i(P+1/2)\theta}}{\sqrt{2\pi S}}\sum_{d=-W}^W w_d e^{id(\theta-\theta_0)},\qquad
\psi_j(0)=i^j\sqrt a\, f_0(\theta_j).
$$

Both the continuum and sampled norms are one by Fourier orthogonality. The lattice momenta $\pi/2+a(P+1/2+d)$ are all in the common empty block. Adding this orbital to the sea is therefore an exact one-particle excitation. Its normalized excess occupation at time $t$ is $|\psi_j(t)|^2$.

The sum in $f_0$ is the Fejér kernel

$$
\frac{1}{W+1}\frac{\sin^2((W+1)(\theta-\theta_0)/2)}
{\sin^2((\theta-\theta_0)/2)} .
$$

Outside any fixed angular neighborhood of $\theta_0$ it is $O(1/W)$, and $S$ grows linearly in $W$. The probability concentrates at $\theta_0$ while the carrier momentum is large compared with the width in momentum ($W/P\to0$). The offset from the Fermi point in lattice units tends to zero since $aP\to0$.

## Controlling the lattice limit over finite time

Define $(S_a f)_j=\sqrt a f(\theta_j)$. Removing the carrier $i^j$ from the exact evolution gives $\partial_t\psi_{\rm env}=-D_a\psi_{\rm env}$ with

$$
(D_a u)_j=\frac{v(\theta_j+a/2)u_{j+1}-v(\theta_j-a/2)u_{j-1}}{2a}.
$$

This matrix is skew-Hermitian with the indicated boundary twist. The continuum operator is $D=v\partial_\theta+v'/2$. Let $F_t$ be the flow $\partial_t F_t(\theta)=v(F_t(\theta))$, $F_0(\theta)=\theta$. The exact continuum solution

$$
f(t,\theta)=\sqrt{\partial_\theta F_{-t}(\theta)}\, f_0(F_{-t}(\theta))
$$

obeys $\partial_t f=-Df$ and pushes the initial density forward by $F_t$. For every fixed finite $T$ the smooth flow and inverse have bounded derivatives through order four on $[0,T]$. By the chain rule and a change of variables,

$$
\sup_{0\le t\le T}\|f(t)\|_{H^3}\le C_T\|f_0\|_{H^3}\le C'_T(1+P+W)^3 .
$$

For clarity, the local consistency bound is uniform for this family of shrinking packets. Set $g_j(s)=v(\theta_j+s/2)f(\theta_j+s)$. Taylor's formula gives

$$
\frac{g_j(a)-g_j(-a)}{2a}-g_j'(0)
=\frac{1}{4a}\int_{-a}^a(a-|s|)^2g_j'''(s)\,ds,\qquad g_j'(0)=Df(\theta_j).
$$

Cauchy–Schwarz bounds its square by $C a^3\int_{-a}^a |g_j'''|^2ds$. Multiply by $a$ from sampling and sum. The windows have bounded overlap and $v$ has bounded derivatives, hence

$$
\|D_a S_a f-S_a Df\|_{\ell^2}\le C a^2\|f\|_{H^3}.
$$

Variation of constants and unitarity of the lattice evolution now give

$$
\sup_{0\le t\le T}\|\psi_{\rm env}(t)-S_a f(t)\|_{\ell^2}
\le C_T a^2(1+P+W)^3 \longrightarrow 0 .
$$

For any smooth periodic test function $b$, the quadrature error for $b|f|^2$ is at most $a\int|\partial_\theta(b|f|^2)|\,d\theta=O_T(a(1+P+W))$ by Cauchy–Schwarz. The norm estimate controls the further error from replacing samples by the lattice solution. Therefore the lattice density converges weakly to a point at $F_t(\theta_0)$ uniformly on bounded time intervals. For $b=e^{i\theta}$ this gives $z=\langle b\rangle\to e^{i F_t(\theta_0)}$ and convergence of the angular center on a continuous branch. The mean squared chord length from this center is $2(1-|z|)$. Since the shorter arc is at most $\pi/2$ times its chord, the RMS angular width tends to zero as well.

The **initial velocities** can be controlled separately. Write $u=\psi_{\rm env}(0)$ and let $b$ act by multiplication at the sites. Skew-adjointness gives $\dot z(0)=\langle u,[D_a,b]u\rangle$. In this commutator the coefficients of the two shifts are

$$
\frac{v(\theta_j+a/2)(b_{j+1}-b_j)}{2a},\qquad
\frac{v(\theta_j-a/2)(b_j-b_{j-1})}{2a}.
$$

Each equals $v(\theta_j)b'(\theta_j)/2+O(a)$ uniformly. Either one-site shift of $u$, with the envelope twist, differs from $u$ in norm by at most $a(P+W+1/2)$ by its Fourier support. It follows that $\dot z(0)\to i e^{i\theta_0}v(\theta_0)$. Hence $\operatorname{Im}(\dot z(0)/z(0))\to v(\theta_0)=1$ in both runs.

The largest sampled probability is $O_T(aW)$ by the explicit packet and bounded flow Jacobian, so the norm estimate also gives $\max_j|\psi_j(t)|^2\to0$. The occupied projector changes by $\psi\psi^\dagger$. Every fixed-size mode covariance changes by $o(1)$ uniformly, including each pair used for MI. The gap to the third MI partner stays positive since the largest and next distinct off-site covariance magnitudes tend to $1/\pi$ and $1/(3\pi)$. Continuity of the two-mode entropy preserves the neighbor choices, with vanishing relative change of the local lengths. The background Hamiltonian is fixed and quadratic. These are the local probe properties used here, with no assertion of small trace distance between the global pure states.

## Different outputs

For $v_*$, direct differentiation gives $du/d\theta=1/v_*$ for $\tan(u/2)=3\tan(\theta/2)$. Starting at $\theta_0=\pi/3$ gives $u_0=2\pi/3$, so at $T=\pi/3$ the ray has $\theta=\pi$. For $v_0$ it has $\theta=2\pi/3$. The two initial velocities both equal one, yet the two graph curves have distinct second derivatives in the common time and distinct endpoints. The local cycle with fixed labels, zero shift and unit lapse yields $-dt^2+d\theta^2$. Its geodesic through this initial event with this tangent is the uniform graph. The deformed graph fails that test.

This certifies the ambiguity and mismatch at the specified identification of events. It does not compare states on a different family of hypersurfaces. [run_matched.py](run_matched.py) tests the same formulas numerically by exponentiating the full site Hamiltonian.

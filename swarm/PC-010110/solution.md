# PC-010110 · Free fall and the information in equal-time vacuum entanglement

## Revised verdict

**Partial result.** On the specified static slices, two leading massive-scalar decay rates leave the lapse undetermined. In a Möbius family even the full equal-time vacuum state leaves the time generator undetermined. A particular reconstruction using local mutual information and a fixed unit clock gives the wrong spacetime trajectory for a right-moving probe on the Möbius ring. **Free fall for the Cao–Carroll synchronous construction remains open.**

The distinction matters for PC-010110. A spatial geometry on each slice does not specify which events on successive slices correspond, or how much proper time elapses between them. [Carroll, pp. 10–11](https://arxiv.org/pdf/2103.09780#page=10) distinguishes this step from reconstructing space and asks about the motion of localized test particles. We keep the spatial subsystem labels and the Hamiltonian time fixed when comparing the following data.

| Input or prescription | What the examples establish |
|---|---|
| **P1**. [Cao, Carroll and Michalakis, Eqs. (13)–(14)](https://arxiv.org/pdf/1606.08444#page=11) assign edge lengths from mutual information (MI) and minimize path length. | A *local variant* on the ring gives a uniform spatial circle. The failure in §3 concerns this rule **plus** an explicit choice of how to join slices. Neither a unique lapse nor that choice of clock follows from the graph. |
| **P2**. [Cao and Carroll, assumptions A2–A7 and §§III–IV](https://arxiv.org/pdf/1712.02803#page=5) relate areas to MI, consider spatial metric reconstruction and assume a consistent dynamical spacetime. | The tests on static slices do not implement the synchronous sequence in §IV. The half-chain entropy check does not perform the tensor Radon inversion. No verdict on free fall in P2 follows. |
| **P3**. Infer geometry using reduced states or their modular Hamiltonians. | These inputs coincide exactly within the Möbius family on the chosen slices. No general map from a modular Hamiltonian to a Lorentzian metric is assumed or refuted. |

## 1. Which spacetime is being compared?

### 1.1 Static slices and synchronous slices

In the free-field tests the evolution is specified by the **given** background

$$
g_N=-N(x)^2dt^2+h_{ij}(x)dx^i dx^j .
$$

Writing $D$ for the connection of $h$, the static slices have zero extrinsic curvature, but their unit normal $n=N^{-1}\partial_t$ satisfies

$$
(\nabla_n n)^i=\Gamma^i_{tt}/N^2=D^i\log N .
$$

The prescription tested by dropping $N$ keeps the same labels across slices and uses zero shift and unit lapse in the **same** time $t$. Even if one hands it the exact $h$, it gives the product metric

$$
g_{\rm prod}=-dt^2+h_{ij}(x)dx^i dx^j .
$$

The product is itself synchronous because its normals are geodesic. Replacing $N(x)$ by one this way generally changes the geometry. A spatially constant lapse can be absorbed in a global change of time units. Where $dN\wedge dt\ne0$, the proposed clock form $N\,dt$ is not even closed.

[Cao and Carroll, §IV, paragraph invoking A6](https://arxiv.org/pdf/1712.02803#page=18) take the emergent spatial geometries as synchronous slices. To put $g_N$ itself in such coordinates, launch timelike geodesics orthogonally from $t=0$, label their starting points by $X$ and use proper time $\tau$ along them. Locally before caustics, $g_{\tau\tau}=-1$ and $g_{\tau i}=0$. The geodesic equation and time reflection about the initial slice give

$$
t=\frac{\tau}{N(X)}+O(\tau^3),\qquad
x^i=X^i-\frac{\tau^2}{2}D^i\log N(X)+O(\tau^4).
$$

The spatial pullback contributes $-\tau^2 D_iD_j\log N$, and the $dt^2$ term contributes $-\tau^2 D_i\log N\,D_j\log N$. Thus

$$
h^{\rm syn}_{ij}(\tau,X)
=h_{ij}(X)-\tau^2\frac{D_iD_jN(X)}{N(X)}+O(\tau^4).
$$

The time dependence of the synchronous spatial metric can carry tidal information absent from repeated static spatial metrics. Stationarity in $t$ does not relate the vacuum restrictions to arbitrary tilted slices. A comparison in synchronous gauge would require the entanglement on that sequence, a reconstruction there, and the trajectory expressed in the same coordinates. A coordinate transformation of both a metric and a curve preserves geodesicity.

### 1.2 Check in the bound-orbit example

Set the well center to zero, $h=dx^2$ and $N(x)=1-\tfrac12 e^{-x^2/(2L_c^2)}$. The central geodesic stays at $x=0$, $t=2\tau$. Reflection gives $\partial_X t|_{X=0}=0$. Differentiating $\ddot x=-NN'\dot t^2$ in the initial label there gives $J=\partial_X x|_{X=0}$ with

$$
\ddot J=-\frac{N''(0)}{N(0)}J=-J/L_c^2,\qquad J(0)=1,\quad\dot J(0)=0 .
$$

Consequently $h^{\rm syn}_{XX}(\tau,0)=\cos^2(\tau/L_c)$, whereas the static spatial coefficient stays one. This change measures the separation of nearby freely falling normals, even though the central normal itself has zero acceleration.

At $\tau/L_c=0.5$ the exact coefficient is $0.770151153$. [run_slicing.py](run_slicing.py) integrates the geodesics directly and differences their positions at fixed proper time. The last column checks orthogonality **away** from the symmetry center. [slicing_data.json](slicing_data.json) contains the full check.

| Label step $\Delta X/L_c$ | $g_{XX}$ at $X=0$ | Absolute error | $g_{\tau X}$ at $X/L_c=0.5$ |
|---:|---:|---:|---:|
| 0.0100 | 0.770170521 | $1.94\times10^{-5}$ | $-1.52\times10^{-5}$ |
| 0.0050 | 0.770155995 | $4.84\times10^{-6}$ | $-3.81\times10^{-6}$ |
| 0.0025 | 0.770152364 | $1.21\times10^{-6}$ | $-9.52\times10^{-7}$ |

This is a geometric check using the input lapse. It supplies no entanglement reconstruction on the synchronous slices.

## 2. What the massive-field data determine

### 2.1 Scalar decay rates on static slices (Theorem 1A)

Take a minimally coupled real scalar of constant mass $m$ in the static ground state of $g_N$. Assume a connected, smooth, complete spatial manifold without boundary, of bounded geometry, $0<N_{\min}\le N\le N_{\max}<\infty$ smooth and $|W|\le C$ with $W=\Delta_h\sqrt N/\sqrt N$. Use $\Delta_h=D^iD_i\le0$. For fixed $x\ne y$ and fixed $(N,h)$ in the continuum,

$$
\lim_{m\to\infty}-\frac1m\log\langle\phi(x)\phi(y)\rangle
=\lim_{m\to\infty}-\frac1m\log|\langle\pi(x)\pi(y)\rangle|
=d_h(x,y).
$$

Here $\pi=\sqrt{\det h}\,\dot\phi/N$ is the canonical momentum density. Kernels inside logarithms are in fixed units. In particular, $N=1$ and the Gaussian well in §1.2 give identical limiting distances at every pair for the same $h$. This is an ambiguity of the **leading rates**.

**Proof.** Use the volume measure of $h$ and set $\Pi=\pi/\sqrt{\det h}$. The Hamiltonian is quadratic with momentum and field operators

$$
T=N,\qquad V=-D_i(ND^i)+Nm^2,\qquad A=(T^{1/2}VT^{1/2})^{1/2}.
$$

The oscillator covariances are $T^{1/2}A^{-1}T^{1/2}/2$ and $T^{-1/2}AT^{-1/2}/2$. The resolvent identity

$$
T^{1/2}(\omega^2+A^2)^{-1}T^{1/2}=(V+\omega^2/N)^{-1}
$$

and the product rule give

$$
N^{-1/2}(V+\omega^2/N)N^{-1/2}=-\Delta_h+m^2+W+\omega^2/N^2 .
$$

Denote the inverse kernel of the last operator by $G_\omega$. Integrate the scalar identities for $A^{-1}/2$ and $A/2$ with respective integrands $(\omega^2+A^2)^{-1}$ and $1-\omega^2(\omega^2+A^2)^{-1}$ against $d\omega/\pi$ on $(0,\infty)$. Off the diagonal the contact term drops out, leaving

$$
\langle\phi(x)\phi(y)\rangle
=\frac{\int_0^\infty G_\omega(x,y)\,d\omega}{\pi\sqrt{N(x)N(y)}},\qquad
\langle\Pi(x)\Pi(y)\rangle
=-\frac{\int_0^\infty\omega^2 G_\omega(x,y)\,d\omega}
{\pi [N(x)N(y)]^{3/2}} .
$$

Write $p_h(s;x,y)$ for the positive kernel of $e^{s\Delta_h}$ and $m_\pm=\sqrt{m^2\pm C}$ for $m^2>C$. Bounding the potential in the heat kernel (Feynman–Kac) bounds $G_\omega$ from below and above by

$$
\int_0^\infty p_h(s;x,y)e^{-s(m_+^2+\omega^2/N_{\min}^2)}ds,\qquad
\int_0^\infty p_h(s;x,y)e^{-s(m_-^2+\omega^2/N_{\max}^2)}ds
$$

respectively. There is no cancellation in either frequency integral. By Tonelli and the Gaussian moments, the absolute covariances lie between positive $m$-independent multiples of $F_\alpha(m_+)$ and $F_\alpha(m_-)$ where

$$
F_\alpha(M)=\int_0^\infty s^{-\alpha} e^{-M^2s}p_h(s;x,y)\,ds,
\qquad \alpha=1/2\ (\phi),\quad 3/2\ (\Pi).
$$

The density factors for $\pi$ are also independent of $m$.

For $r=d_h(x,y)>0$, [Varadhan's formula, with time rescaled from $\Delta_h/2$](https://sites.math.northwestern.edu/~ehsu/Heat%20Kernel%20on%20Noncompact%20Manifolds.pdf#page=1) gives $-4s\log p_h\to r^2$. For each $0<\eta<1/2$ and sufficiently small $s_0$, the kernel on $(0,s_0)$ lies between $\exp[-(1+\eta)r^2/(4s)]$ and $\exp[-(1-\eta)r^2/(4s)]$. To bound $F_\alpha$ below, integrate on $s=(r\sqrt{1+\eta}/(2M))u$ with $1-\delta<u<1+\delta$. The exponent cost divided by $M$ is at most $r\sqrt{1+\eta}\,\max(u+1/u)/2$ on the closed interval, with only a power of $M$ outside the exponential. For the upper bound, absorb $s^{-\alpha}e^{-\eta r^2/(4s)}$ into a constant and use

$$
M^2s+(1-2\eta)r^2/(4s)\ge Mr\sqrt{1-2\eta}.
$$

For $s\ge s_0$ the semigroup property and Cauchy–Schwarz bound $p_h$ by $\sqrt{p_h(s_0;x,x)p_h(s_0;y,y)}$, so that tail is $O(M^{-2}e^{-M^2s_0})$. Taking $M\to\infty$ and then $\delta,\eta\downarrow0$ gives $-\log F_\alpha(M)/M\to r$. Now $m_\pm/m\to1$, proving the two limits.

### 2.2 Why the restriction to rates matters

At finite $m$ the correlators can depend on spatial variations of $N$. For example, take flat $h$ and $N=1+\epsilon\Phi$. For $Q=\langle\phi\phi\rangle$ the exact identity $QVQ=T/4$ follows from the covariances above. In momentum space $Q_0(p)=1/(2\omega_p)$, $\omega_p^2=p^2+m^2$, and $V'_{pk}=(p\cdot k+m^2)\widetilde\Phi(p-k)$. Differentiating gives

$$
Q'_{pk}=\widetilde\Phi(p-k)
\frac{\omega_p\omega_k-p\cdot k-m^2}
{2\omega_p\omega_k(\omega_p+\omega_k)} .
$$

This vanishes for a constant rescaling of time and is nonzero, for example, at $k=0$ for a nonzero Fourier mode $p$ of $\Phi$. Thus retaining subleading information can matter. Table 1D checks the lattice version.

The theorem is about continuum correlators. At a fixed regulator one can form MI of two Gaussian modes from their covariance. For strictly mixed nonsingular modes the Gaussian entropy is smooth near the product covariance. Flipping both canonical variables of one mode is a local unitary that reverses the cross correlations, so MI is even in them and vanishes at the product. The first possible term is quadratic. Using a logarithmic MI slope as a length estimator is motivated by this observation. The theorem does **not** control the regulator dependence of that expansion, passage to shortest paths, or reconstruction of a tensor from the resulting distances. In particular, $m\to\infty$ at fixed spacing $a$ leaves the regime $ma\ll1$. Tables 1A and 1B separate increasing the well width at fixed $ma$ from reducing $a$ at fixed $mL_c$.

### 2.3 Dirac identity (Theorem 1B) and the constant-lapse control

For a static orthonormal frame on a spin manifold use $\{\gamma^A,\gamma^B\}=2\eta^{AB}$ with $\eta=\operatorname{diag}(-1,1,\ldots,1)$ and write the Dirac equation as $(\gamma^\mu\nabla_\mu^{\rm spin}+m)\psi=0$. Let $B=i\gamma^0$, $\alpha^a=-\gamma^0\gamma^a$ and $D_h=-i\alpha^a e_a^i\nabla_i^{\rm spin}$, using frame indices $0,a$ for the constant matrices. For $e^0=Ndt$ the connection has $\omega_{t0a}=-e_a^i\partial_iN$. Consequently $\tfrac14\omega_{tAB}\gamma^A\gamma^B=\alpha^a e_a^i\partial_iN/2$. Isolating $i\partial_t$ gives, on the spatial volume measure,

$$
H_D=\tfrac12\{N,D_h\}+Nm B
=\sqrt N (D_h+m B)\sqrt N .
$$

The product rule gives the second equality. For a gapped self-adjoint realization the negative projector is

$$
P_-=\tfrac12-\frac{1}{2\pi} N^{-1/2}
\int_{-\infty}^\infty (D_h+m B-i\omega/N)^{-1}\,d\omega\, N^{-1/2}
$$

with symmetric frequency cutoff followed by the strong limit. This follows from the spectral sign function. The scalar positivity argument does not give a spinor lower bound. We retain the factorization and numerical comparisons only. There is no deduction here of lapse independence of gapped entropies, modular Hamiltonians or the full covariance.

For constant $N=N_0$, multiplication of the whole Hamiltonian by $N_0$ leaves the vacuum unchanged. **If** a spatial rule returns $h$ up to scale, a global calibration then suffices. Indeed $g_{N_0}/N_0^2=-dt^2+h/N_0^2$ has the same connection as $g_{N_0}$. This explains the spatial-only control without assuming a general recovery theorem for P1.

## 3. Same vacuum, different evolution (Theorem 2)

This example uses the **same** subsystem labels at each Hamiltonian time. It gives an exact ambiguity of the state data and a test of one fully specified reconstruction. No large-mass or MI-decay assumption is needed.

### 3.1 Möbius generators on the cylinder

On the unit cylinder $\mathbb R\times S^d$, $d\ge1$, take a CFT with a unitarily implemented global conformal group $\mathrm{SO}_0(2,d+1)$ (or its cover), an invariant vacuum and stress-tensor charges in the vacuum sector. Define

$$
N_\beta(\theta)=\cosh(2\beta)-\sinh(2\beta)\cos\theta,\qquad
H_\beta=\int_{S^d} N_\beta(\theta)T_{00}\,d\Omega .
$$

The weight is at least $e^{-2|\beta|}$. To see why the state is unchanged, represent the cylinder on the projective null cone by $(X^{-1},X^0,\vec X)=(\cos t,\sin t,\Omega)$ with $z=X^{d+1}=\cos\theta$. The rotation $R=X^{-1}\partial_0-X^0\partial_{-1}$ and the boost $K=X^0\partial_z+z\partial_0$ restrict at $t=0$ to $\partial_t$ and $\cos\theta\,\partial_t$. The boost $B=X^{-1}\partial_z+z\partial_{-1}$ has $[B,R]=K$ and $[B,K]=R$. With $\operatorname{ad}_B Y=[B,Y]$, this gives $e^{-2\beta\operatorname{ad}_B}R=\cosh(2\beta)R-\sinh(2\beta)K$. The corresponding charge at $t=0$ is $H_\beta$, unitarily conjugate to $H_0$ up to a vacuum energy constant. The boost fixes the vacuum ray, so this vacuum is a ground state for every $\beta$.

The state restricted to any chosen equal-time algebra is identical. In a common factorizing regulator preserving the identity this includes all reduced density matrices and their modular Hamiltonians on their support. The same holds for any sequence of repeated stationary vacuum snapshots with those labels. Unequal-time correlations or a change of slices are different inputs. For background on the two-dimensional construction see [Okunishi](https://arxiv.org/abs/1603.09543). We use a free fermion below to exhibit an actual probe.

### 3.2 Exact finite ring and a spatial reconstruction from MI

Consider $L=2M\ge4$ fermion modes on a ring, $a=2\pi/L$, $\theta_j=aj$ and

$$
\widehat H_\beta=-\tfrac12\sum_{j=0}^{L-1}v_j(c_j^\dagger c_{j+1}+c_{j+1}^\dagger c_j),
\qquad v_j=N_\beta(\theta_j+a/2),\qquad c_L=s c_0,\quad s=(-1)^{M-1}.
$$

Use the same twist $s$ for all $\beta$ at given $L$. A subsystem consists of fermionic modes, with the state restricted to their canonical anticommutation relation algebra. In particular the two-mode entropy below uses the restricted fermion covariance, even for nonadjacent sites. The one-body matrix is $h_\beta$. For $\beta=0$ the dispersion is $-\cos k$, $e^{ikL}=s$, with no Fermi-level mode. The harmonic modulation connects only $k$ and $k\pm a$. Its $k\to k+a$ matrix element is $\tfrac12\sinh(2\beta)\cos(k+a/2)$, zero on both links straddling $\pm\pi/2$. Hence $h_\beta$ preserves the filled subspace of $h_0$ and its complement.

To check that the filled subspace stays negative, order sites by parity. The diagonal blocks vanish. In the cyclic bidiagonal off-diagonal block the only determinant terms are the two alternating products, with relative sign $(-1)^{M-1}s=1$. Therefore

$$
\det h_\beta=(-1)^M 2^{-L}
\left(\prod_{j\ {\rm even}} v_j+\prod_{j\ {\rm odd}} v_j\right)^2\ne0 .
$$

By continuity the negative projector is exactly constant. Its Slater determinant defines the same ground state up to phase, at every such $L$ and finite $\beta$. This is a positive-bond ring version of the invariance familiar from [Katsura's open-chain sine-square deformation](https://arxiv.org/abs/1104.1721).

**The rule tested.** At each vertex keep the two partners of largest mutual information. Give those edges lengths proportional to $I^{-1/2}$, use shortest paths on this local graph, and normalize the circumference to $2\pi$. The origin and orientation of the angular labels are fixed once for both evolutions. This is a specified local variant of P1. We do not assume that retaining every nonzero edge or an arbitrary embedding gives this distance.

In fact the sum of the $M$ consecutive filled plane waves gives $C_{jj}=1/2$ and

$$
\lvert C_{j,j+r}\rvert=\frac{|\sin(\pi r/2)|}{L|\sin(\pi r/L)|},\qquad 0<r<L .
$$

Here $C_{ij}=\langle c_j^\dagger c_i\rangle$ is the occupied projector. The two-site covariance eigenvalues are $1/2\pm |C_{j,j+r}|$. Thus $I=2\log2-2H_2(1/2+|C_{j,j+r}|)$ increases strictly with $|C_{j,j+r}|$, where $H_2$ is binary entropy in nats. The two maximizers are precisely $r=\pm1\bmod L$. All their weights are equal. This reconstructs a cycle of spacing $a$, with continuum line element $d\theta^2$, from the vacuum without using the couplings.

To obtain a spacetime we **also** identify like sites between snapshots, set the shift to zero, and take unit lapse for $t=a\,t_{\rm lattice}$. This last choice fixes a common time unit independently of the trajectory. The result is

$$
g_{\rm ring}=-dt^2+d\theta^2 .
$$

Although this metric has synchronous form, the ring rule uses no area reconstruction or tensor Radon inversion. The assumption that stationary site labels should be carried along geodesic normals is an extra choice here. The example does not establish that these labels realize P2’s synchronous slices.

### 3.3 Localized probe and a comparison at equal initial tangent

Add one particle in the common empty subspace near $k=+\pi/2$. The excess site density is $|\psi_j|^2$. After removing the carrier $i^j$, the single-particle Schrödinger generator in $t$ acts on the envelope as

$$
-\frac{i}{2a}\big[N_\beta(\theta+a/2)f(\theta+a)
                   -N_\beta(\theta-a/2)f(\theta-a)\big]
\ \longrightarrow\ -i(N_\beta\partial_\theta+N_\beta'/2) f .
$$

Thus $\partial_t |f|^2+\partial_\theta(N_\beta |f|^2)=0$. A narrow right-moving density follows $\dot\theta=N_\beta(\theta)$. [The packet estimate](certificate.md) gives an explicit sequence for which the width tends to zero on the scale of variation of $N_\beta$, the excess on every fixed set of sites vanishes and the circular mean tends to this characteristic for bounded $t$. These are free probes of a fixed vacuum. No gravitational field is evolved, and we do not assume small entropy change on every macroscopic cut.

Define $u$ on a continuous branch by $\tan(u/2)=e^{2\beta}\tan(\theta/2)$. Since $du/d\theta=1/N_\beta$, the ray obeys

$$
u(t)=u(\theta_0)+t,\qquad
\tan\frac{\theta(t)}2=e^{-2\beta}\tan\frac{u(\theta_0)+t}2 .
$$

**Matched launch.** Compare $\beta=0$ and $\beta=\tfrac12\log3$ at $\theta_0=\pi/3$. The latter profile is $(5-4\cos\theta)/3$. Both velocities start at $+1$. The accelerations $N_\beta N'_\beta$ start at $0$ and $2/\sqrt3$, respectively. At $t=\pi/3$ the uniform ray reaches $2\pi/3$ while the deformed one reaches $\pi$ because it started at $u=2\pi/3$. The discrepancy is $\pi/3$ radians in the localized limit. In $g_{\rm ring}$ any geodesic with this initial tangent has $\theta=\theta_0+t$, even if initially described by a nonaffine parameter. The deformed trajectory is therefore not a geodesic of **this** reconstruction. Changing the common time unit cannot turn a curve with nonzero $d^2\theta/dt^2$ into a straight line.

**Role of the labels.** The deformed ray is a null geodesic, up to parametrization, of $-N_\beta^2dt^2+d\theta^2=N_\beta^2(-dt^2+du^2)$. On the sphere one also has $\sin u=\sin\theta/N_\beta$. The spatial relabeling and conformal factor explain the agreement of the null curves in the adapted coordinates. The relabeling depends on the unknown $\beta$. The ambiguity concerns the generator and light propagation in the fixed labels. It gives no coordinate-independent violation of the geodesic law in the metric governing the field.

### 3.4 Matched-packet check

[run_matched.py](run_matched.py) obtains the two largest MI partners of **every** site from independent vacuum diagonalizations at $L=4,6,24,66,96,192$. In both vacua it finds the cycle. The largest absolute change in any pair MI is below $3\times10^{-15}$ nats in [matched_data.json](matched_data.json). The minimum gap in MI between the second and third partners exceeds $0.37$ nats.

For the propagation test we use the same positive-momentum packet in each run, with carrier offset $P+1/2$ and triangular Fourier window of half-width $W$ as in the certificate. Here $P=\lfloor\sqrt{L}\rfloor$ and $W=\lfloor L^{1/3}\rfloor$. We exponentiate the site Hamiltonian and take the argument of $\sum_j e^{i\theta_j}|\psi_j|^2$ as the center. The velocities are initial derivatives of this center. Widths are root-mean-square angular distances from it. Subscripts $0,*$ denote the uniform and deformed cases. Positions and widths are in radians, $T=\pi/3$.

| $L$ | Initial width | Final width, deformed | $\dot{\bar\theta}_0(0)$ | $\dot{\bar\theta}_*(0)$ | $\bar\theta_0(T)$ | $\bar\theta_*(T)$ | Deformed gap from $2\pi/3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 384 | 0.22147 | 0.60032 | 0.94872 | 0.96096 | 2.04070 | 3.04217 | 0.94777 |
| 768 | 0.17652 | 0.48985 | 0.97447 | 0.98284 | 2.06766 | 3.08125 | 0.98685 |
| 1536 | 0.14671 | 0.41296 | 0.98686 | 0.99289 | 2.08063 | 3.10254 | 1.00814 |
| 3072 | 0.11704 | 0.33390 | 0.99352 | 0.99751 | 2.08761 | 3.11732 | 1.02292 |
| 6144 | 0.09216 | 0.26583 | 0.99676 | 0.99931 | 2.09100 | 3.12661 | 1.03221 |
| Limit | 0 | 0 | 1 | 1 | $2\pi/3$ | $\pi$ | $\pi/3$ |

The initial velocities agree in the limit. At finite $L$ they differ slightly from each other and from one. The last column uses the **limiting** product geodesic. For a second check, give the straight line the measured initial velocity of the deformed packet at each $L$. The difference $\bar\theta_*(T)-\bar\theta_*(0)-T\dot{\bar\theta}_*(0)$ is $0.98866$ rad at $L=384$ and $1.03294$ rad at $L=6144$ ([verify.py](verify.py)). Both references have the same limit.

From the first to the last row of simulations, the deformed packet's maximum position error against its own ray over 17 sample times falls from $0.09943$ to $0.01498$ rad. At $L=6144$, transporting the same finite initial density by the continuum flow gives $3.130237$ rad. The lattice center is $0.003628$ rad behind this value, and the finite continuum packet is $0.011356$ rad behind the point ray. The [error breakdown](numerics.md#table-2c-matched-packets) separates the two effects. The limit row follows from the packet estimate without extrapolating the table.

## 4. What the other comparisons measure

The full numerical record and definitions of the estimators are in [numerics.md](numerics.md). The original field and chain runs are diagnostics. They do not reconstruct P2 or test its dynamical assumptions. The original comparison columns labeled as entanglement predictions are now labeled as product-metric references. The lensing runs set the spatial factor equal to its **input** value. They do not integrate rays through a spatial tensor fitted to the MI samples.

### 4.1 Lapse well and lensing

Geometric optics for a minimally coupled scalar on the given static background uses

$$
E_N(x,p)=N(x)\sqrt{m^2+h^{ij}p_i p_j}.
$$

This is the positive-frequency mass shell of $g_N$. The corresponding product comparison uses $E_1$ with the same $h$. The two predictions can differ strongly even if the spatial inference is perfect.

* **Bound motion.** In the one-dimensional well a positive-energy timelike ray with $N(0)m<E<m$ turns where $N=E/m$. A product-metric geodesic with positive initial velocity continues in the same direction. For $L=960$, the staggered Dirac packet ranges from $-0.8657$ to $+0.8851$ in units of $L_c$ about the center. At $14L_c$ it ends at $-0.5211L_c$, while a straight reference with the same initial position and centroid velocity reaches $+4.1459L_c$. The packet's maximum position error relative to the lattice Hamilton ray is $0.0508L_c$ (Table 1C). This ray uses $\sin p$ in place of $p$. The fixed-cutoff comparison does not establish continuum convergence.
* **Lensing.** With spatial metric $\Omega^2 d\mathbf x^2$, null rays use optical length $(\Omega/N)|d\mathbf x|$. In the Gaussian lapse run at grid size $241$, $k_0=15$ and $\Omega=1$, the final momentum angle is $-0.37876$ rad, the continuum massive ray gives $-0.43570$ rad and the product metric gives zero (Table 3B). In the spatial-only control $N=1$ the two continuum predictions coincide. For the smoothed isotropic Schwarzschild profile, the large-impact-parameter comparison at $b=10$, $r_s=0.16$ gives a ratio $0.4930$ of product to full deflections. This ratio compares **two null ray integrations**. Both use the supplied spatial geometry, so it measures the effect of dropping the lapse.

### 4.2 Mass profiles and modular data

A position-dependent mass in flat space supplies a force already in the matter dynamics. The observed reflection from a mass barrier (Table 4B) is therefore not evidence against gravitational free fall. There is also a conditional kinematic point about the two-species example. Suppose one assigned $g=-N^2dt^2+b(x)^2d\mathbf x^2$, e.g. by interpreting a varying light-species inverse correlation length as $b$. A decoupled constant-mass probe in the underlying flat theory travels straight. For $\mathbf v=d\mathbf x/dt\ne0$, projecting the candidate metric's geodesic equation perpendicular to $\mathbf v$ gives

$$
(\dot{\mathbf v})_\perp=
\left(|\mathbf v|^2\nabla\log b-\frac{N^2}{b^2}\nabla\log N\right)_\perp .
$$

Requiring zero transverse acceleration at two distinct speeds **in every direction at each point** forces both gradients to vanish in $d\ge2$, by subtraction and then substitution. This argument does not identify canonical momenta between the metrics. It presupposes the assigned $b$ and does not show that a particular MI procedure actually yields it.

For the smooth hopping bump of Table 4A, the finite-interval modular matrix changes measurably. Equality of modular data in §3 is specific to the Möbius orbit. An estimator of a few entries near a cut does not test a general modular reconstruction.

## 5. Connection to the open question

[Rhyno et al.](https://arxiv.org/abs/2602.15524) compare propagation with a velocity profile engineered in the couplings. [Burman, Krishnan and Parajuli](https://arxiv.org/abs/2604.05901) derive monopole motion using stress-tensor conservation in a given metric and examine packets in AdS. [Cao et al.](https://arxiv.org/abs/2606.10004) construct propagation and dispersion from Hamiltonian spectral data. Here the issue is whether a metric inferred **independently from entanglement** predicts the motion. The ring gives a case where the vacuum data are identical, the specified spatial inference is exact, and the specified time assignment fails for one of the two Hamiltonians.

It remains open whether a reconstruction supplied with an appropriate dynamical sequence, in particular the synchronous construction of P2 under its own hypotheses, yields geodesic free fall. The examples also leave open what one could infer using finite-mass data beyond the leading rates, more general matter, or information about how the subsystems evolve. Our backgrounds are prescribed free-field or conformal systems. We have not shown that they satisfy the full emergence and entanglement-equilibrium assumptions of Cao and Carroll.

## 6. Reproduction

Run from this folder with Python 3.10 or later, NumPy and SciPy. All paths are relative to the scripts. To check the supplied numerical tables before regenerating the data, run `python3 -B audit_tables.py`. It compares 81 rows (661 cells) in this file and the appendix with the archived JSON at the displayed precision. Machine-level residuals and clipped matrix logarithms can differ in a new run. Use `verify.py` for comparisons with tolerances.

The first two runs below check the slicing and matched-launch calculations. The next three regenerate the supporting tables. The last command also works on the supplied JSON files.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B run_slicing.py
python3 -B run_matched.py
python3 -B run_experiments.py
python3 -B run_refinements.py
python3 -B run_diagnostics.py
python3 -B verify.py
```

[verify.py](verify.py) differentiates the normal flow using conserved energy, compares site evolution to spectral evolution in the empty momentum block, checks the continuum angular integral by a finite moment sum and tests the reference rays. This checks numerical consistency. The statements about limiting rates and localized packets rest on the arguments in §2 and the certificate.

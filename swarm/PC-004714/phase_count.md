# Phase counting and space-time delay-shift bounds for the scalar periodic slab

This appendix supplies the details of Lemmas 2–4, Proposition 1 and
Theorem 1 in [solution.md](solution.md). Appendices A and B derive the
reciprocity identity and the lossless scattering phase budget.
Appendix C derives the threshold scattering limit and proves that the
earlier all-angle specification up to grazing incidence is vacuous for
passive slabs at every parameter set giving a nontrivial bound.
Appendix D proves the 2D space-time delay-shift identity and the
revised, non-vacuous Theorem 1 for non-diffracting periodic slabs
($W\le\lambda_2/(1+\mathrm{NA})$) at $\mathrm{NA}<1$. Appendix E gives
the 1D Dirichlet refinement.

## A. Ports and reciprocity

Use time dependence $e^{-i\omega t}$ and $k=\omega/c$. The scalar field
is $E_x(y,z)$ with no $x$ dependence and satisfies
$(-\nabla^2-k^2\varepsilon_r)E_x=0$. Fix a transverse Bloch wavevector
$q\in[-\pi/W,\pi/W)$ and write $p_m=q+2\pi m/W$. Use the orthonormal
trace basis $e^{i p_m y}/\sqrt W$ on each face. There are
$N(\omega,q)=\#\{m:|p_m|<k\}$ propagating orders per face. Put
$k_{z,m}=\sqrt{k^2-p_m^2}$ for open orders and
$\kappa_m=\sqrt{p_m^2-k^2}$ for closed orders. Define
$\zeta_m(h)=\sqrt{(h^2-p_m^2)_+}$, including zero for closed orders.

On open ports the electric field and its outward normal derivative
are $(a_m+b_m)/\sqrt{k_{z,m}}$ and $i\sqrt{k_{z,m}}(b_m-a_m)$.
This fixes the phase reference at each slab face. With a common
power normalization suppressed, $a$ and $b=S(q)a$ are flux amplitudes.
The closed ports have normal derivative $-\kappa_m$ times the trace.
Green's identity with complex conjugation gives
$\|b\|^2=\|a\|^2$. The unconjugated identity between fields of
opposite Bloch vector gives reciprocity. In particular the right-to-left
transmission $T_{LR}(q)$ is the transpose of $T_{RL}(-q)$ up to the
same order reversal on both faces. At a zone endpoint, relabel orders
modulo the reciprocal lattice.

Write $T=T_{RL}(q)$, with the matrix ordered by the left and right faces.
Unitarity gives
$$
\begin{pmatrix}I&0\\ R_L^\dagger&T^\dagger\end{pmatrix}
\begin{pmatrix}R_L&T_{LR}\\T&R_R\end{pmatrix}
=\begin{pmatrix}R_L&T_{LR}\\I&0\end{pmatrix}.
$$
Consequently $\det S(q)=(-1)^N\det T_{LR}(q)/\overline{\det T(q)}$
when $T$ is invertible. Let $\mathcal I_S(q)$ and $\mathcal I_T(q)$ be
the sums of unwrapped phase increments of $\det S$ and $\det T$,
respectively, **within** intervals of fixed port dimension. Take
one-sided limits at the ends of each such interval. Thus
$$
 \mathcal I_S(q)=\mathcal I_T(q)+\mathcal I_T(-q).
 \tag{A1}
$$
A newly opened order is never counted by dividing determinants of
different sizes. We take the determinant of an empty matrix to be one.

## B. The phase budget

Use the material hypotheses in Section 3 of the solution. In particular
$\partial_\omega[\omega^2(\varepsilon_r-1)]\ge 0$ (i.e.,
$\partial_\omega(k^2\varepsilon_r)\ge 2\omega/c^2$) and the real
coefficient is analytic in $\omega$ near the band as an
$L^\infty$ function. The form on the fixed space of Bloch $H^1$
fields in the cell $\Omega=(0,W)\times(0,L)$ is
$$
 a_\omega[v]=\int_\Omega (|\nabla v|^2-k^2\varepsilon_r |v|^2)\,dA
 +\sum_{|p_m|>k}\kappa_m
       (|v_m(0)|^2+|v_m(L)|^2).
 \tag{A2}
$$
Denote its operator from the form space to its dual by $A$.
Trace continuity into $H^{1/2}$ bounds the last sum since
$\kappa_m=O(1+|m|)$. Adding a sufficiently large multiple of the volume
$L^2$ form gives coercivity. The compact embedding into $L^2$ gives
a Fredholm operator of index zero and a finite negative index $n_-(A)$.
These statements also follow by using a fixed $H^1$ Riesz map to
represent the forms as bounded self-adjoint operators. The form is
continuous even at an opening. Away from openings it is analytic
(the large-index multipliers have uniformly convergent local series
after division by $1+|m|$).

The form decreases strictly, by at least
$(k_b^2-k_a^2)\|v\|_{L^2}^2$ between $\omega_a<\omega_b$.
A $d$-dimensional kernel therefore contributes $d$ downward crossings.
To see this, apply the min–max principle to the form with the volume
$L^2$ norm. Every ordered eigenvalue decreases by at least the stated
shift and is continuous. Only finitely many can cross in the band.

Let $G$ extract both open traces multiplied by $\sqrt{k_{z,m}}$.
The weak equation and the traces give
$$
 A v=iG^\dagger(b-a),\qquad Gv=a+b.
$$
Where $A$ is invertible set $X=GA^{-1}G^\dagger$. Then
$$
 S=-(I-iX)^{-1}(I+iX),\qquad
 \det S=\exp(2i\Theta),\qquad \Theta=\operatorname{tr}\arctan X .
 \tag{A3}
$$
Here $X$ is Hermitian, $|\Theta|\le\pi N$ and the minus sign in $S$
drops out in the even dimension $2N$. In each regular interval the
unwrapped phase change is exactly twice the change of $\Theta$.
At a crossing a *decrease* in $\Theta$ costs phase in the upper budget.

**Ordinary crossings.** At an isolated zero $\nu$ away from openings,
$A^{-1}$ has at most a simple pole, with coefficient of
$(\nu-\omega)^{-1}$ positive semidefinite of rank at most $d$.
Indeed, split off $\ker A(\nu)$ and eliminate its invertible complement.
The reduced operator starts with $(\omega-\nu)A'(\nu)$ compressed to
the kernel, a negative definite derivative there. The same pole
description holds for $X$. Its compression to the kernel of the
residue has equal finite one-sided limits. For any Hermitian matrix
and any compression of codimension $j$, the two traces of $\arctan$
differ by at most $j\pi/2$. This follows from eigenvalue interlacing
and the range $(-\pi/2,\pi/2)$ of $\arctan$. Hence
$\Theta(\nu^-)-\Theta(\nu^+)\le\pi d$.
The open scattering matrix itself has a removable singularity by
meromorphic continuation of (A3) and real-axis unitarity.

**Crossings at openings.** Suppose $r$ new orders per face open at $\nu$.
Use $B$ for their $2r$ unweighted traces and $G_o$ for the old open
ports. Let $A^0$ omit the opening terms from (A2) on both sides of $\nu$.
It is analytic near $\nu$, with $A^0(\nu)=A(\nu)$. The comparison
$X_o^0=G_o(A^0)^{-1}G_o^\dagger$ has the ordinary-crossing estimate
above with $d=\dim\ker A(\nu)$, possibly zero.

Below the threshold $A=A^0+\kappa B^\dagger B$. Sufficiently near $\nu$,
$A^0+s\kappa B^\dagger B$ is invertible for $0\le s\le1$.
In fact the zero eigenvalues at $\nu$ have moved to the positive side
below $\nu$, and the strictly negative ones stay negative under this
vanishing form perturbation. The added term is nonnegative. Differentiating
the inverse with respect to $s$ gives a negative semidefinite derivative
even when the form is indefinite. Thus $\Theta$ on the lower side is
at most $\operatorname{tr}\arctan X_o^0$. Above the threshold $A=A^0$
and $X_o^0$ is precisely the compression of $X$ to the old ports.
Interlacing now costs at most $\pi r$. In all,
$$
 \Theta(\nu^-)-\Theta(\nu^+)\le\pi(d+r).
 \tag{A4}
$$
The limit of the old scattering block is common to both sides as
shown in C. The same estimates can be taken with one-sided limit
superiors for the traces. They include simultaneous resonances.

**Summation.** Set $N_i=N(\omega_i,q)$. The endpoints cost at most
$\pi(N_1+N_2)$ in $\Theta$, and the sum of the opening multiplicities
is $N_2-N_1$. The sum of the kernel dimensions is bounded by
$$
 N_N(n_{\max} k_2;q)-N_D^{<}(n_{\min} k_1;q).
$$
For the upper count drop the nonnegative trace term at the high
endpoint and use $\varepsilon_{\max}$. For the lower count restrict
to zero traces at the low endpoint and use $\varepsilon_{\min}$.
When $\varepsilon_{\min}\le0$ use zero as the lower count. The box
counts use $p_m^2+(\pi j/L)^2$ with $j\ge0$ for Neumann and $j\ge1$
for Dirichlet. Include equality for the upper count only. One can first
move the endpoints slightly inward to avoid all exceptional frequencies.
For $q$ with no endpoint opening this gives
$$
 \mathcal I_S(q)\le
 2\pi\big[N_N(n_{\max} k_2;q)-N_D^{<}(n_{\min} k_1;q)+2N_2\big].
 \tag{A5}
$$
In particular, when $N_1=N_2=1$ and there are no openings in $[\omega_1,\omega_2]$,
$\mathcal I_S(q)\le 2\pi[N_N(n_{\max} k_2;q)-N_D^{<}(n_{\min} k_1;q)+2]$.

## C. Scattering at a threshold and vacuousness of the all-angle specification

Write $t=\sqrt{(\omega/c)^2-(\nu/c)^2}$ above a threshold $\nu=c|p_m|$.
The outgoing operator for the old ports alone is
$H=A^0-iG_o^\dagger G_o$. Its kernel at $\nu$ equals
$\ker A^0(\nu)\cap\ker G_o(\nu)$ by taking the imaginary part
of the quadratic form. The adjoint has the same kernel. On its
orthogonal complement the operator is invertible by the Fredholm
property. The compression of $H'(\nu)$ to the kernel equals that
of $(A^0)'(\nu)$ because $G_o$ annihilates the kernel. It is
negative definite there. The same finite-dimensional elimination
as in B gives
$$
 H^{-1}=-C/(\omega-\nu)+O(1),\qquad C=C^\dagger\succeq0
$$
with $C=0$ for a regular point. Products involving adjoints here
are continued from their real-frequency Taylor series.

For incidence restricted to the opening ports, eliminate the old
ports. The opening-to-opening block has the form (A3) with
$X$ replaced by $Y_g=tBH^{-1}B^\dagger$. Since
$\omega-\nu=c^2t^2/(2\nu)+O(t^4)$, one has
$Y_g=-D_0/t+O(t)$ with $D_0=2\nu BCB^\dagger/c^2\succeq0$.
Thus
$$
 S_{gg}=I-2(I-iY_g)^{-1}\longrightarrow I-2\Pi_{\ker D_0}.
 \tag{A6}
$$
This follows by splitting off the range of $D_0$. On that range
the inverse tends to zero and on the kernel to the identity. The
limit is Hermitian and unitary. Unitarity of the full scattering
matrix then makes both off-diagonal old/new blocks tend to zero.

For incidence on old ports, the old scattering block uses
$(H-itB^\dagger B)^{-1}$. It is meromorphic in $t$ by the finite-rank
inverse formula using $H^{-1}$ and $(I-iY_g)^{-1}$. For $t=i\kappa$
this is also the physical equation just below the threshold.
The old block is bounded along the positive real $t$ axis by
unitarity, so its possible pole at zero is removable. Both limits
coincide. The new block and the mixed blocks have one-sided limits
by the same formula, including the factors $\sqrt t$ in the mixed
terms.

### Proposition A1. Grazing transmission vanishes generically; vacuousness of all-angle matching

Assume in addition the passive lossless dispersion condition
$$
 \partial_\omega\big[\omega(\varepsilon_r-1)\big]
 =(\varepsilon_r-1)+\omega\,\partial_\omega\varepsilon_r\ge 0
 \tag{A7}
$$
pointwise in $\Omega$ on $[\omega_1,\omega_2]$. (This holds pointwise on
every transparency window of a causal Herglotz representation
$\varepsilon_r=1-a_0/\omega^2+\int_0^\infty(\xi^2-\omega^2)^{-1}d\mu(\xi)$
with $a_0\ge0$, $d\mu\ge0$, since the derivative is
$a_0/\omega^2+\int_0^\infty(\xi^2+\omega^2)(\xi^2-\omega^2)^{-2}d\mu\ge0$,
as well as for any nondispersive dielectric with $\varepsilon_r\ge 1$.)

1. **Non-air slabs ($\varepsilon_r(\cdot,\omega)\not\equiv 1$).**
   Fix an integer $m$ and follow the light line $q(k)=k-2\pi m/W$ (so
   $p_m=k$) across any open subinterval of $(k_1,k_2)$ free of
   simultaneous openings ($kW/\pi\notin\mathbb Z$). Write
   $v(y,z)=e^{iky}u(y,z)$ with $u\in H^1_{\rm per}(\Omega)$ fixed.
   Then $k\mapsto a^0(ck,q(k))[e^{iky}u]$ is analytic on the subinterval,
   with
   $$
   a^0[e^{iky}u]=\int_\Omega\big(|(\partial_y+ik)u|^2+|\partial_z u|^2-k^2\varepsilon_r|u|^2\big)\,dA
   +\sum_{|p_n|>k}\kappa_n(|\hat u_{n-m}(0)|^2+|\hat u_{n-m}(L)|^2),
   $$
   where $p_n=k+2\pi(n-m)/W$, $\kappa_n=\sqrt{p_n^2-k^2}$, and the Fourier
   coefficients $\hat u_{n-m}(z)=v_n(z)$ of $u$ are independent of $k$.
   Differentiating with respect to $k$ at fixed $u$ gives
   $\partial_k(a^0[e^{iky}u])=\int_\Omega[2\operatorname{Im}(v^*\partial_y v)-\partial_k(k^2\varepsilon_r)|v|^2]\,dA
   +\sum_{|p_n|>k}\frac{p_n-k}{\kappa_n}(|v_n(0)|^2+|v_n(L)|^2)$.
   For any nonzero $v\in\ker A^0(ck,q(k))$, we have $a^0[v]=0$.
   Subtracting $\frac1k a^0[v]=0$ and using
   $2\operatorname{Im}(v^*\partial_y v)-\frac1k|\partial_y v|^2
   =-\frac1k|\partial_y v-ikv|^2+k|v|^2$,
   $\partial_k(k^2\varepsilon_r)-k(\varepsilon_r+1)=k\,\partial_\omega[\omega(\varepsilon_r-1)]$,
   and $\frac{p_n-k}{\kappa_n}-\frac{\kappa_n}{k}=\frac{p_n(k-p_n)}{k\kappa_n}$,
   we obtain
   $$
   \left.\frac{d}{dk}\right|_u a^0(ck,q(k))[e^{iky}u]
   =-\frac1k\int_\Omega\big(|\partial_y v-ikv|^2+|\partial_z v|^2\big)\,dA
   -\int_\Omega k\,\partial_\omega\big[\omega(\varepsilon_r-1)\big]|v|^2\,dA
   +\sum_{|p_n|>k}\frac{p_n(k-p_n)}{k\kappa_n}\big(|v_n(0)|^2+|v_n(L)|^2\big).
   \tag{A8}
   $$
   Every term on the right-hand side is nonpositive (for $|p_n|>k>0$,
   both $p_n>k$ and $p_n<-k$ give $p_n(k-p_n)<0$). Equality with zero
   forces $\partial_y v=ikv$ and $\partial_z v=0$ almost everywhere in
   $\Omega$, so $v=Ce^{iky}$ with $C\neq 0$; inserting $v=Ce^{iky}$ into
   the weak equation $(-\nabla^2-k^2\varepsilon_r)v=0$ forces
   $\varepsilon_r(\cdot,ck)=1$ almost everywhere in $\Omega$.
   Thus whenever $\varepsilon_r(\cdot,ck)\not\equiv 1$, the derivative
   of $A^0(ck,q(k))$ compressed to $\ker A^0(ck,q(k))$ is strictly
   negative definite. By analytic perturbation theory, $\ker A^0(ck,q(k))$
   — and hence $\ker H(ck,q(k))\subset\ker A^0(ck,q(k))$ — is trivial
   except at isolated frequencies. At every regular frequency, $D_0=0$
   in (A6), so $S_{gg}\to -I$ and the grazing transmission column tends
   to zero. Therefore no non-air slab satisfying (A7) can meet a uniform
   positive power floor $\sigma_{\min}(T(q))\ge\sqrt\eta>0$ up to grazing
   on any nonempty frequency band. (The opposite light line $p_m=-k$
   follows identically by $y\mapsto -y$ reflection.)

2. **Empty air ($\varepsilon_r\equiv 1$).**
   For empty air, $T=P_L$, so
   $\|T-\alpha P_{RL}\|_{\rm op}=\sup_{k_z\in[0,k]}|1-\alpha e^{i(R-1)Lk_z}|$.
   Whenever $(R-1)kL\ge\pi$, the arc $\{e^{i(R-1)Lk_z}:k_z\in[0,k]\}$
   contains antipodal points $\pm z_0$, whence
   $$
   \sup_{k_z\in[0,k]}|1-\alpha e^{i(R-1)Lk_z}|
   \ge\max(|1-\alpha z_0|,|1+\alpha z_0|)
   \ge\tfrac12|(1-\alpha z_0)+(1+\alpha z_0)|=1>\tfrac12\ge\tfrac{\sqrt\eta}{2}>\varepsilon.
   $$
   In particular, at every parameter set where the earlier grazing-angle
   inequality gave a nontrivial bound $b<2$ (which required
   $(R-1)k_c L>6>\pi$ even at $n_{\max}=1$, $\varepsilon=0$), not even
   empty air satisfies its hypotheses.

## D. The 2D space-time delay-shift identity and the $\mathrm{NA}<1$ bandwidth bound

We replace the vacuous grazing-angle argument with an exact 2D
space-time divergence identity that eliminates the free common amplitude
$\alpha(\omega)$ at strictly sub-grazing numerical aperture
$0<\mathrm{NA}<1$.

### 1. Exact lateral-shift and energy-balance identities

Fix a regular $(\omega,q)$ and a fixed unit incident flux vector $a$.
Let $v(y,z)=e^{iqy}u(y,z)$ be the corresponding scattering solution, with
$u$ $W$-periodic in $y$. Define the Hermitian lateral-shift matrix
$$
 Y(q,\omega)=+i S(q,\omega)^\dagger\frac{\partial S(q,\omega)}{\partial q}.
 \tag{A9}
$$
Differentiating $-[(\partial_y+iq)^2+\partial_z^2]u-k^2\varepsilon_r u=0$
with respect to $q$ (writing $\dot u=\partial_q u$, $\dot b=(\partial_q S)a$)
gives
$$
 -\big[(\partial_y+iq)^2+\partial_z^2+k^2\varepsilon_r\big]\dot u
 =2i(\partial_y+iq)u.
$$
Pairing with $u^*$, integrating over $\Omega=(0,W)\times(0,L)$, and
integrating by parts (the $y$-boundary terms cancel by periodicity) gives
$$
 \int_{\partial\Omega_z}\big((\partial_n u^*)\dot u-u^*\partial_n\dot u\big)\,dy
 =2\int_\Omega i\,v^*\partial_y v\,dA,
$$
whose real part has right-hand side $-2\int_\Omega\operatorname{Im}(v^*\partial_y v)\,dA$.
Evaluating the traces on $z=0,L$ using
$u_m=(a_m+b_m)/\sqrt{k_{z,m}}$, $\partial_n u_m=i\sqrt{k_{z,m}}(b_m-a_m)$,
$\partial_q\sqrt{k_{z,m}}/\sqrt{k_{z,m}}=-p_m/(2k_{z,m}^2)$ on open ports,
and $\partial_n u_m=-\kappa_m u_m$, $\partial_q\kappa_m=p_m/\kappa_m$ on
closed ports yields
$$
 2a^\dagger Y a
 =2\int_\Omega\operatorname{Im}(v^*\partial_y v)\,dA
 +\sum_{|p_m|>k}\frac{p_m}{\kappa_m}\big(|v_m(0)|^2+|v_m(L)|^2\big)
 +\sum_{|p_m|<k}\frac{2p_m}{k_{z,m}^2}\operatorname{Im}(b_m^*a_m).
 \tag{A10}
$$
Similarly, pairing $(-\nabla^2-k^2\varepsilon_r)v=0$ with $v^*$ and
taking the real part gives the energy-balance identity
$$
 \int_\Omega\big(|\nabla v|^2-k^2\varepsilon_r|v|^2\big)\,dA
 +\sum_{|p_m|>k}\kappa_m\big(|v_m(0)|^2+|v_m(L)|^2\big)
 =\sum_{|p_m|<k}2\operatorname{Im}(b_m^*a_m),
 \tag{A11}
$$
since $\operatorname{Re}(v_m^*\partial_n v_m)
=\operatorname{Re}[i(a_m^*+b_m^*)(b_m-a_m)]=2\operatorname{Im}(b_m^*a_m)$.

### 2. Space-time combination ($cQ-Y$)

Multiply Eq. (10) of [solution.md](solution.md) by $c$ (using
$c\partial_\omega=\partial_k$):
$$
 2c\,a^\dagger Q a
 =\int_\Omega\partial_k(k^2\varepsilon_r)|v|^2\,dA
 +\sum_{|p_m|>k}\frac{k}{\kappa_m}\big(|v_m(0)|^2+|v_m(L)|^2\big)
 +\sum_{|p_m|<k}\frac{2k}{k_{z,m}^2}\operatorname{Im}(b_m^*a_m).
$$
Subtract (A10) and add $\frac1k$ times (A11). Using
$\frac1k|\partial_y v|^2-2\operatorname{Im}(v^*\partial_y v)
=\frac1k|\partial_y v-ikv|^2-k|v|^2$,
$\partial_k(k^2\varepsilon_r)-k(\varepsilon_r+1)=k\,\partial_\omega[\omega(\varepsilon_r-1)]$,
$\frac{k-p_m}{\kappa_m}+\frac{\kappa_m}{k}=\frac{p_m(p_m-k)}{k\kappa_m}$,
and $\frac{2k}{k_{z,m}^2}-\frac{2p_m}{k_{z,m}^2}-\frac{2}{k}
=\frac{2p_m(p_m-k)}{k k_{z,m}^2}$, we obtain the exact identity
$$
\begin{aligned}
 2c\,a^\dagger Q a-2a^\dagger Y a
 &=\frac1k\int_\Omega\big(|\partial_y v-ikv|^2+|\partial_z v|^2\big)\,dA
  +\int_\Omega k\,\partial_\omega\big[\omega(\varepsilon_r-1)\big]|v|^2\,dA \\
 &\quad+\sum_{|p_m|>k}\frac{p_m(p_m-k)}{k\kappa_m}\big(|v_m(0)|^2+|v_m(L)|^2\big)
  +\sum_{|p_m|<k}\frac{2p_m(p_m-k)}{k k_{z,m}^2}\operatorname{Im}(b_m^*a_m).
\end{aligned}
 \tag{A12}
$$
Under (A7), the first three terms on the right-hand side are all
nonnegative (for $|p_m|>k>0$, $p_m(p_m-k)>0$).

*Remark (pointwise chord-delay inequality).* Repeating
the same combination for $2c\,a^\dagger Q a-2\beta a^\dagger Y a+\frac1k$(A11)
with any $\beta\in[-1,1]$ leaves
$\frac1k\int_\Omega|\partial_z v|^2 dA+(1-\beta^2)k\int_\Omega|v|^2 dA$
in the volume, plus nonnegative dispersion and evanescent terms (since
$|p_m|>k\ge|\beta|k$ gives $p_m(p_m-\beta k)>0$). For a unit left-incident
wave, lossless current conservation gives
$\int_0^W\operatorname{Im}(v^*\partial_z v)\,dy=|t_{RL}|^2$ on every slice
$z\in[0,L]$ (evanescent modes carry zero $z$-flux), so Cauchy–Schwarz and
AM–GM give $\frac1k\int_\Omega|\partial_z v|^2 dA+(1-\beta^2)k\int_\Omega|v|^2 dA\ge 2L|t_{RL}|^2\sqrt{1-\beta^2}$.
At zero reflection this gives $c\,a^\dagger Q a\ge\beta a^\dagger Y a+L\sqrt{1-\beta^2}$,
and maximizing over $\beta\in[-1,1]$ yields the exact pointwise causal chord
bound $c\,a^\dagger Q a\ge\sqrt{L^2+(a^\dagger Y a)^2}$. For $\eta\in(0,1]$ in
the single-order regime, maximizing $\beta\in[0,1]$ in the thick-slab limit
replaces the left-hand side $A$ of (A17) by $\sqrt{A^2+\eta^2 b^2}$
(tightening moderate-$R$ values at $\eta=1$, e.g. $R=5,\mathrm{NA}=0.8$ from
$0.463813$ to $0.422248$, while agreeing with the $\eta$-independent $\beta=1$
bound (A17) to $<10^{-5}$ for $R\ge100$).

### 3. Single-order non-diffracting regime ($N_p=1$) and integration

Now assume the non-diffracting period condition
$W\le\lambda_2/(1+\mathrm{NA})$, where $\lambda_2=2\pi c/\omega_2$.
For every $k\in[k_1,k_2]$ and every $|q|\le k\,\mathrm{NA}$, any nonzero
order $m\neq 0$ satisfies
$|q+2\pi m/W|\ge 2\pi/W-k\,\mathrm{NA}\ge(1+\mathrm{NA})k_2-k\,\mathrm{NA}\ge k_2\ge k$.
Thus ONLY the $m=0$ order propagates in air ($N_p(\omega,q)=1$) on the
entire accepted cone, with $k_z=\sqrt{k^2-q^2}$, and there are no Wood
anomalies anywhere in the region.

For $N_p=1$, $S(q,\omega)=\begin{pmatrix}r_L&t_{LR}\\t_{RL}&r_R\end{pmatrix}$
is $2\times 2$ unitary. By (A1), whenever $t_{RL},t_{LR}\neq 0$,
$$
 \det S(q,\omega)=-\frac{t_{LR}(q,\omega)}{\overline{t_{RL}(q,\omega)}}
 =-\frac{|t_{LR}|}{|t_{RL}|}\exp\!\big(i\phi_{t_{RL}}(q,k)+i\phi_{t_{LR}}(q,k)\big).
$$
Let $\Phi(q,k)=\arg\det S(q,ck)=\phi_{t_{RL}}(q,k)+\phi_{t_{LR}}(q,k)+\pi$
be a continuous branch on the simply-connected domain
$\{(q,k):k_1\le k\le k_2,\,|q|\le k\,\mathrm{NA}\}$. Because there are no
Wood anomalies on this domain, $S(q,\omega)$ is real-analytic throughout
(any interior zero of $A$ or decoupled bound state in the continuum gives
a removable singularity of $S$, as in B and C), so $\Phi$ is smooth everywhere
on the rectangle. Then
$\operatorname{Tr} Q=\partial_\omega\Phi$,
$\operatorname{Tr} Y=-\partial_q\Phi$, and
$c\operatorname{Tr} Q-\operatorname{Tr} Y=\partial_k\Phi+\partial_q\Phi$.
Summing (A12) over the two incident ports $a=e_L,e_R$ and dividing by $2$
gives, for $q\ge 0$,
$$
 \partial_k\Phi+\partial_q\Phi
 \ge \frac{q(q-k)}{k k_z^2}\big(\operatorname{Im}(r_L^*)+\operatorname{Im}(r_R^*)\big)
 \ge -\frac{2q}{k(k+q)}\sqrt{1-\eta},
 \tag{A13}
$$
since $|r_L|,|r_R|\le\sqrt{1-\eta}$ (by unitarity and reciprocity,
$|t_{LR}(q)|=|t_{RL}(-q)|\ge\sqrt\eta$) and
$\frac{q(k-q)}{k(k^2-q^2)}=\frac{q}{k(k+q)}$. Notably, the factor $k-q$
cancels out completely and the reflection phases cancel identically from
$\operatorname{Tr} Q$ and $\operatorname{Tr} Y$.

Fix $q_b=k_1\mathrm{NA}$ and any $q_a\in[0,q_b)$. The rectangle
$[q_a,q_b]\times[k_1,k_2]$ lies inside the accepted cone
$\{|q|\le k\,\mathrm{NA}\}$. Integrating (A13) over this rectangle gives
$$
 \int_{k_1}^{k_2}\big[\Phi(q_a,k)-\Phi(q_b,k)\big]\,dk
 \le \int_{q_a}^{q_b}\big[\Phi(q,k_2)-\Phi(q,k_1)\big]\,dq
 +\sqrt{1-\eta}\int_{k_1}^{k_2}\!\int_{q_a}^{q_b}\frac{2q}{k(k+q)}\,dq\,dk.
 \tag{A14}
$$

**Lower bound on the left-hand side.** At each fixed $k\in[k_1,k_2]$ and
every $q\in[-k\,\mathrm{NA},k\,\mathrm{NA}]$, the target specification
$|t_{RL}(q,k)-\alpha(k)e^{iRL\sqrt{k^2-q^2}}|\le\varepsilon$ and
$|t_{RL}(q,k)|\ge\sqrt\eta$ implies $|\alpha(k)|\ge\sqrt\eta-\varepsilon>2\varepsilon$.
Hence the continuous function
$z(q)=e^{-iRL\sqrt{k^2-q^2}}t_{RL}(q,k)/\alpha(k)$ maps $[-q_b,q_b]$
into the closed disk $\{z:|z-1|\le\varepsilon/(\sqrt\eta-\varepsilon)<1\}$,
which lies strictly inside the open right half-plane. Its continuous
argument $\beta_+(q,k)=\arg z(q)$ therefore stays in $[-\delta_\phi,\delta_\phi]$
with $\delta_\phi=\arcsin(\varepsilon/(\sqrt\eta-\varepsilon))$ and
cannot wrap by $2\pi$ as $q$ varies from $q_a$ to $q_b$. By reciprocity,
$t_{LR}(q,k)=t_{RL}(-q,k)$ has the same target phase
$RL\sqrt{k^2-q^2}$ and error $\beta_+(-q,k)\in[-\delta_\phi,\delta_\phi]$.
Subtracting at $q_a$ and $q_b$ cancels $2\arg\alpha(k)$ identically
(with no differentiability assumption on $\alpha$):
$$
 \Phi(q_a,k)-\Phi(q_b,k)
 \ge 2RL\left(\sqrt{k^2-q_a^2}-\sqrt{k^2-q_b^2}\right)-4\delta_\phi.
 \tag{A15}
$$
Note the exact elementary integral
$\int_{k_1}^{k_2}\sqrt{k^2-q^2}\,dk=\big[\tfrac12(k\sqrt{k^2-q^2}-q^2\log(k+\sqrt{k^2-q^2}))\big]_{k_1}^{k_2}$.

**Upper bound on the right-hand side.** Since $N_1=N_2=1$ with no
openings, (A5) bounds $\Phi(q,k_2)-\Phi(q,k_1)=\mathcal I_S(q)$ by
$2\pi[N_N(n_{\max}k_2;q)-N_D^{<}(n_{\min}k_1;q)+2]$.
For the reflection boundary integral, monotonicity of
$q\mapsto\frac{k_1+q}{k_2+q}$ gives
$$
 \int_{k_1}^{k_2}\!\int_{q_a}^{q_b}\frac{2q}{k(k+q)}\,dq\,dk
 =2\int_{q_a}^{q_b}\log\frac{k_2(k_1+q)}{k_1(k_2+q)}\,dq
 \le 2(q_b-q_a)\log\frac{k_2(k_1+q_b)}{k_1(k_2+q_b)}.
 \tag{A16}
$$
Combining (A14)–(A16) proves Eq. (16) of [solution.md](solution.md).

**Band-containment monotonicity.** Any slab satisfying the hypotheses of
Theorem 1 on $[\omega_c(1-b/2),\omega_c(1+b/2)]$ also satisfies them on every
centered sub-band $[\omega_c(1-b'/2),\omega_c(1+b'/2)]$ with $0<b'\le b$ and
the same parameters $(R,\mathrm{NA},L,W,n_{\max},n_{\min},\eta,\varepsilon)$,
because $\omega_2'\le\omega_2$ preserves $W\le\lambda_2/(1+\mathrm{NA})\le\lambda_2'/(1+\mathrm{NA})$.
Consequently, if (16) is violated at a single $b^*\in(0,2)$, then no passive
slab with those parameters can achieve any fractional bandwidth $b\in[b^*,2)$
centered at $\omega_c$ (even though the single-band rectangle $[q_a,k_1\mathrm{NA}]\times[k_1,k_2]$
shrinks as $b\to 2^-$).

**Thick-slab limit.** For fixed $q$, outward rounding of the 1D
longitudinal counts gives
$$
 N_N(h;q)\le\sum_{|q+2\pi m/W|\le h}\left(\frac{L}{\pi}\sqrt{h^2-(q+2\pi m/W)^2}+1\right),
 \qquad
 N_D^{<}(h;q)\ge\sum_{|q+2\pi m/W|<h}\left(\frac{L}{\pi}\sqrt{h^2-(q+2\pi m/W)^2}-1\right)_+.
$$
Dividing (16) by $2L(q_b-q_a)$, letting $L/\lambda_c\to\infty$ (so the
$O(1/L)$ tolerance, boundary and longitudinal-rounding terms vanish) and
taking $q_a\to q_b^-$ with $q_b=k_c x_-\mathrm{NA}$, $x_\pm=1\pm b/2$,
uses $\lim_{q_a\to q_b^-}\frac{1}{q_b-q_a}\int_{k_1}^{k_2}(\sqrt{k^2-q_a^2}-\sqrt{k^2-q_b^2})\,dk
=\int_{k_1}^{k_2}\frac{q_b}{\sqrt{k^2-q_b^2}}\,dk
=q_b\log\frac{k_2+\sqrt{k_2^2-q_b^2}}{k_1+\sqrt{k_1^2-q_b^2}}$.
This yields Eq. (16b) of [solution.md](solution.md). In particular,
whenever $W\le\lambda_2/(n_{\max}+\mathrm{NA})$, every $m\neq 0$ satisfies
$|q_b+2\pi m/W|\ge 2\pi/W-k_1\mathrm{NA}>n_{\max}k_2$, so only $m=0$
contributes to the spectral sums, giving the closed-form thick-slab
inequality
$$
 R\,\mathrm{NA}\,x_-\log\!\left(\frac{x_++\sqrt{x_+^2-\mathrm{NA}^2 x_-^2}}{x_-(1+\sqrt{1-\mathrm{NA}^2})}\right)
 \le \sqrt{n_{\max}^2 x_+^2-\mathrm{NA}^2 x_-^2}
 -\sqrt{(n_{\min}^2-\mathrm{NA}^2)_+}\,x_-.
 \tag{A17}
$$
At small $b$, the left-hand side expands as $R\tan(\arcsin\mathrm{NA})\,b+O(b^2)$.

## E. The one-dimensional Dirichlet refinement

For a transversely invariant ($y$-independent) slab, fix a transverse
momentum $q$ open on the whole test interval. Let $\Lambda$ map the two
endpoint field values to outward derivatives for the interior
ordinary differential equation. The two-port matrix is
$(I-iZ)^{-1}(I+iZ)$ for $Z=-\Lambda/k_z$. Poles of $Z$ on this
interval can occur only at zeros of the Dirichlet form with added
potential $q^2$. Extending a boundary vector by any fixed interior field
and eliminating the zero-trace component by the Dirichlet inverse shows
that $\Lambda$ is a Schur complement, so each pole has rank at most the
kernel dimension and is at most simple by B. Applying the compression
argument to $\operatorname{tr}\arctan Z$ gives at most $2\pi$ from the
two endpoints and at most
$L(\sqrt{(n_{\max}^2 k_2^2-q^2)_+}-\sqrt{(n_{\min}^2 k_1^2-q^2)_+})/\pi+1$
Dirichlet crossings. Reciprocity at fixed $q$ follows since the equation
depends only on $q^2$. This yields Eq. (9):
$$
 \Delta\phi_t(q)\le L\left[\sqrt{(n_{\max}^2 k_2^2-q^2)_+}-\sqrt{(n_{\min}^2 k_1^2-q^2)_+}\right]+3\pi.
$$
Using $\mathcal I_S(q)=2\Delta\phi_t(q)$ in (A14) in place of the 2D
box count tightens the finite-thickness constant per unit $q$ from
$2\pi(2+2)=8\pi$ to $6\pi$ while leaving the thick-slab limit identical
to (A17). Unlike the earlier full-angle 1D comparison (now withdrawn),
this bound requires only $|q|\le k\,\mathrm{NA}$ with $\mathrm{NA}<1$,
and is met by explicit lossless multilayer spaceplates in Section 6.2.

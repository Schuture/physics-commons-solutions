# Phase counting for the scalar periodic slab

This appendix supplies the details of Lemmas 2–4 and Theorem 1 in
[solution.md](solution.md). The upper count applies to a lossless
scattering matrix. The **lower** phase estimate uses the pure-spaceplate
target and a single amplitude for **all** Bloch wavevectors at each
frequency. It does not give the missing estimate for Theorem 2.

## A. Ports and reciprocity

Use time dependence $e^{-i\omega t}$ and $k=\omega/c$. The scalar field
is $E_x(y,z)$ with no $x$ dependence and satisfies
$(-\nabla^2-k^2\varepsilon_r)E_x=0$. Fix a transverse Bloch wavevector
$q\in[-\pi/W,\pi/W)$ and write $p_m=q+2\pi m/W$. Use the orthonormal
trace basis $e^{i p_m y}/\sqrt W$ on each face. There are
$N(\omega,q)=\#\{m:|p_m|<k\}$ propagating orders per face. Put
$k_{z,m}=\sqrt{k^2-p_m^2}$ for open orders and
$\kappa_m=\sqrt{p_m^2-k^2}$ for closed orders. Define
$\zeta_m(k)=\sqrt{(k^2-p_m^2)_+}$, including zero for closed orders.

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
$\partial_\omega(k^2\varepsilon_r)\ge 2\omega/c^2$ and the real
coefficient is analytic in $\omega$ near the band as an
$L^\infty$ function. The form on the fixed space of Bloch $H^1$
fields in the cell is
$$
 a_\omega[v]=\int_\Omega (|\nabla v|^2-k^2\varepsilon_r |v|^2)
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
Endpoint openings form a measure-zero set in the later $q$ integral.
For a single decoupled 1D mode the same argument may instead impose
Dirichlet traces at both ends, as detailed in E.

## C. Scattering at a threshold

The full-mode lower bound needs more than the upper count. The
following argument keeps a possible threshold resonance. Write
$t=\sqrt{(\omega/c)^2-(\nu/c)^2}$ above the threshold.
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
$X$ replaced by $Y=tBH^{-1}B^\dagger$. Since
$\omega-\nu=c^2t^2/(2\nu)+O(t^4)$, one has
$Y=-D_0/t+O(t)$ with $D_0=2\nu BCB^\dagger/c^2\succeq0$.
Thus
$$
 S_{gg}=I-2(I-iY)^{-1}\longrightarrow I-2\Pi_{\ker D_0}.
 \tag{A6}
$$
This follows by splitting off the range of $D_0$. On that range
the inverse tends to zero and on the kernel to the identity. The
limit is Hermitian and unitary. Unitarity of the full scattering
matrix then makes both off-diagonal old/new blocks tend to zero.

For incidence on old ports, the old scattering block uses
$(H-itB^\dagger B)^{-1}$. It is meromorphic in $t$ by the finite-rank
inverse formula using $H^{-1}$ and $(I-iY)^{-1}$. For $t=i\kappa$
this is also the physical equation just below the threshold.
The old block is bounded along the positive real $t$ axis by
unitarity, so its possible pole at zero is removable. Both limits
coincide. The new block and the mixed blocks have one-sided limits
by the same formula, including the factors $\sqrt t$ in the mixed
terms. These local expansions give integrable phase derivatives
whenever the limiting determinant in question is nonzero.

## D. The pure-spaceplate lower bound and Bloch integration

Let $U(q)$ be the diagonal matrix with entries $e^{iRLk_{z,m}}$.
Assume (1) for every open order at every $q$ with **the same**
$\alpha(\omega)$, and $\varepsilon<\sqrt\eta/2$. Reciprocity then
gives the same approximation from the right, as
$U(-q)$ becomes $U(q)$ after order reversal.

Fix an interior frequency $\nu$. Some Bloch sector has an opening
there, by writing $\nu/c=q+2\pi m/W$. Approach $\nu$ from above
in that fixed sector. The common amplitude has an accumulation
point $\alpha_*$ since $|\alpha|\le1+\varepsilon$. On the new
ports the target diagonal entries tend to one. By (A6) the two
opposite transmission entries for a newly opened order are
complex conjugates in the limit. Both are in the closed disk of
radius $\varepsilon$ centered at $\alpha_*$. It follows that
$|\operatorname{Im}\alpha_*|\le\varepsilon$.

For any other fixed sector regular at $\nu$, take the **same**
sequence down to $\nu$. Continuity gives
$\|U^\dagger T-\alpha_* I\|\le\varepsilon$ in that sector.
Consequently each eigenvalue $z$ of $U^\dagger T$ satisfies
$$
 |z|\ge\sqrt\eta,\qquad |\operatorname{Im}z|\le2\varepsilon,
 \qquad |\arctan(\operatorname{Im}z/\operatorname{Re}z)|
 \le \delta_*=\arcsin(2\varepsilon/\sqrt\eta).
$$
The first inequality uses the minimum singular value on an
eigenvector. The real part cannot vanish. This reasoning also
applies at the one-sided limits of regular intervals. It requires
neither a choice of derivative for $\alpha$ nor a derivative bound
on the matching error.

On each interval let $\Phi$ be the sum of the indicated real arctangents
over eigenvalues with algebraic multiplicities. The number in the left
half-plane is constant there. Thus $\Phi$ differs from a continuous
argument of $\det(U^\dagger T)$ by a constant multiple of $\pi$.
It is continuous even at eigenvalue coincidences. At an opening the
old block is continuous and decouples by C, so the increase in $\Phi$
is at most $r\delta_*$. Summing the increments of the phase of $\det T$
gives
$$
 \mathcal I_T(q)\ \ge\
 RL\sum_m[\zeta_m(k_2)-\zeta_m(k_1)]-2N_2\delta_* .
 \tag{A7}
$$
Indeed the endpoints cost $(N_1+N_2)\delta_*$ and the increases at
openings cost at most $(N_2-N_1)\delta_*$. A new free-propagation
phase starts at zero. In particular no lower bound on the derivative
of a nearly matched transmission coefficient was assumed.

Average over $q$ with measure $W\,dq/(2\pi)$. Unfolding the orders
uses the identity
$$
 \int_{-\pi/W}^{\pi/W}\sum_m f(q+2\pi m/W)\,dq
 =\int_{\mathbb R} f(p)\,dp.
$$
In particular $\langle N_i\rangle=W k_i/\pi$ and
$\langle\sum_m\zeta_m(k)\rangle=W k^2/4$.
For each fixed $p_m$ with $|p_m|\le h$, the Neumann count is at most
$L\zeta_m(h)/\pi+1$ and the strict Dirichlet count at least
$L\zeta_m(h)/\pi-1$. Hence
$$
 \langle N_N(h)\rangle\le \frac{WLh^2}{4\pi}+\frac{Wh}{\pi},
 \qquad
 \langle N_D^{<}(h)\rangle\ge \frac{WLh^2}{4\pi}-\frac{Wh}{\pi}.
$$
By (A1), half of $\mathcal I_S(q)$ is the mean of the transmission
increments at $q$ and $-q$. They have the same lower bound in (A7).
Combine (A5) and (A7) and average the bounds. Divide the result by
$Wk_c/\pi$, and use $k_2^2-k_1^2=2b k_c^2$. The result is Eq. (16).
This cancellation of $W$ relies on integration over all Bloch vectors.
It would be invalid for a single discrete list of plane waves or for
a specified subset of incident angles.

## E. The one-dimensional comparison

If the slab is transversely invariant, fix a transverse momentum
$p$ open on the whole test interval. Let $\Lambda$ map the two
endpoint field values to outward derivatives for the interior
ordinary differential equation. The two-port matrix is
$(I-iZ)^{-1}(I+iZ)$ for $Z=-\Lambda/k_z$. Poles of $Z$ on this
interval can occur only at zeros of the Dirichlet form with added
potential $p^2$.
For example, extend a boundary vector by any fixed interior field
and eliminate the zero-trace component by the Dirichlet inverse.
The resulting Schur complement is $\Lambda$, so each pole has
rank at most the kernel dimension and is at most simple by B.
Apply the compression argument to $\operatorname{tr}\arctan Z$.
The two endpoints cost at most $2\pi$ in this trace. The number
of Dirichlet crossings is bounded by
$L(\sqrt{(n_{\max}^2 k_2^2-p^2)_+}-
\sqrt{(n_{\min}^2 k_1^2-p^2)_+})/\pi+1$ from the two integer counts.
Reciprocity at fixed $p$ follows here since the equation depends
only on $p^2$. This yields Eq. (9).

For the oblique comparison in Section 6.2 the **whole** angular
spectrum is still matched, so (A7)'s phase argument applies
to the one selected diagonal entry with no openings on its path.
At zero error its increment is
$RL(\sqrt{k_2^2-p^2}-\sqrt{k_1^2-p^2})$. For $s=|p|/k_c<1-b/2$,
the function $k/\sqrt{k^2-p^2}$ is convex in $k>|p|$. Its band
average is at least its center value. A conservative lower estimate
for the increment, preserving the oblique comparison, is therefore
$$
 k_c L b\,\frac{R}{\sqrt{1-s^2}}
 \ \ge\ k_c L b\,\sqrt{1+\frac{R^2s^2}{1-s^2}} .
$$
The last inequality uses $R\ge1$. The table uses the smaller
expression on the right. Eq. (9) by itself would bound only the
transmission phase for a single specified momentum. A common
amplitude free to vary with frequency could absorb a single
channel's reference phase.

# Translation and the gradient test

**Proved.** This uses [locality.md](locality.md) and follows [Huang, Lemmas 33.1 and 33.4, Theorem 33.2, (33.11)–(33.13), (34.1)–(34.2)](https://hexagonmath.org/pdf/2612.02399v2). We only need the divergence where there are no marks and the contact summed over a whole layer for axial pairs. In particular one need not differentiate a chart at coincident spin positions.

## T1. Matrix identity

Take a square transverse layer with free sides. Normalize the leading eigenvalue of $T$ to one, call its positive unit eigenvector $\Omega$, and center the energies in (L4) by their expectations in $\Omega$. This gives $\sum e_x=H$ exactly. The transfer expectation from $\Omega$ to $\Omega$ is the Ising expectation in the infinite cylinder, by the spectral theorem and positivity of the matrix entries.

For a positive transverse edge $b$ route each ordered pair $x,y$ of layer sites uniformly over their shortest paths, writing $\lambda_b(x,y)$ for the average signed number of crossings of $b$ from $x$ toward $y$. With divergence outgoing minus incoming set
\[
 j_b=\tfrac12\sum_{x,y}\lambda_b(x,y)[e_y,e_x],
 \quad {\rm div}_{\rm sp}j(x)=[H,e_x],\quad
 l_b=\int_{\mathbb R}p(u)\alpha(u)j_b\,du,\qquad
 p(u)=\frac2\pi\log\coth(\pi |u|/2).
\]
The divergence follows by cancellation inside each path. The Fourier transform of $p$ is $2\tanh(v/2)/v$, with value 1 at zero, since its distributional derivative is $-2/\sinh(\pi u)$ in principal value, as in L2. Consequently, for $\mathcal B(A)=(AT+TA)/2$,
\[
 \mathcal B(l_b)=\int_0^1 T^s j_b T^{1-s}ds,
 \qquad \mathcal B({\rm div}_{\rm sp} l(x))=e_x T-T e_x=:D.              \tag{T1}
\]
The first equality is entrywise in the energy basis and the second follows by differentiating $T^s e_x T^{1-s}$. Both $j,l$ are real skew-symmetric (pair $u,-u$), spin-even and odd under edge reversal.

All these insertions have exponentially small norm tails. In fact write the uncentered (L4) in differences of its local approximations at integer radii $a\ge1$, of norm $Ce^{-ca}$. Two such terms of radii $a,d$ commute unless the distance is at most $a+d$. A shortest path through $b$ then has both ends within $a+d$ of it. At most polynomially many pairs contribute for fixed $a+d$ and everything is unchanged by restricting to a square of radius $2(a+d)+2$ about $b$ (intersected with the original square). This proves the tail for $j_b$. For $l_b$ first restrict $j_b$ to the square of radius $m/2$. Restricting the evolution of this piece to radius $m$ has error $C\min(1,m^2 e^{\pi|u|-cm})$ by (L3). Bound by the geometric mean and integrate against $p$ to get the same type of tail.

Take transfer time $t$ one of the three coordinate directions, with time increasing left to right in products. In a gap $g=n+1/2$ between spin layers, $[A]_g$ means replacement of $T$ by $\mathcal B(A)$. Define the matrix current on positive edges by
\[
     I^{\rm mat}_{tt}(n,x)=[e_x]_{n+1/2},\quad
     I^{\rm mat}_{it}(n,b)=\tfrac12([l_b]_{n-1/2}+[l_b]_{n+1/2}),\quad i\ne t
\]
where $b$ points in direction $i$ within layer $n$. With $S$ any diagonal product at layer $n$, its divergence in a correlation replaces $S$ by $[S,e_x]$, since
\[
    T S\mathcal B(e_x)-\mathcal B(e_x)S T+\tfrac12(T S D+D S T)
                          =T[S,e_x]T .                                \tag{T2}
\]
For a single spin the commutator at $x$ costs at most $C e^{-c\,{\rm dist}(x,{\rm spin})}$ by (L4). Use the product rule for more spins. These identities pass to the width limit in every matrix element with fixed spin products. Indeed local matrix insertions are ratios of finite spin weights as described below, and the norm tails bound the errors directly since ordinary spins and the normalized $T$ are contractions. Every subsequential spin limit is the unique critical state.

## T2. Bounded representatives in spin variables

One-sided insertion of $A$ after the spins at layer $n$ means using $AT$ there in place of $T$. For real $A$ on a finite patch $S$ this is multiplication in the spin expectation by
\[
          F_A(s,s')=(AT)_{s,s'}/T_{s,s'}
\]
at layers $n,n+1$. Only $S$ and incident bonds enter after cancellation. Before taking a sum of insertions we need uniform norm bounds in spin variables.

For $S$ of radius at most $m$ in a time layer, $m\ge1$, take the conditional expectation of $F_A$ given spins on the boundary of a cube centered at the patch, symmetric in time and of radius a sufficiently large fixed multiple of $m$. Its supremum norm is at most $C\|A\|$. Here are details of the estimate from Huang (19.6)–(19.7). Assign the boundary, split the sum on the cube into its two time halves, each receiving half the middle-layer bonds. At fixed middle assignment $\eta$ off $S$ let $\alpha(z),\beta(z)$ be the upper and lower weights as functions of the assignment $z$ on $S$. The conditional expectation is
\[
          \frac{\sum_\eta \beta^T A\alpha}{\sum_\eta \beta^T\alpha}.
\]
Indeed $A$ frees the two middle assignments on $S$ and the denominator of the ratio removes the original transfer. Reflect the lower boundary onto the upper half. This changes $\alpha$ to $\beta$ up to a factor independent of $z$. The log cross-ratio estimate after (G5) in [ghost.md](../ghost.md), with the other middle spins pinned, implies $\max(\alpha/\beta)/\min(\alpha/\beta)\le C$. Thus $\|\alpha\|_2\|\beta\|_2\le C'\alpha^T\beta$ as desired. More precisely one may use $\cosh(\tfrac12\log(\max/\min))$ by summing $(\max\,\beta-\alpha)(\alpha-\min\,\beta)\ge0$ entrywise and applying AM–GM. Under time reflection the result is transposed in $A$.

Take the exponentially summable differences for $e,l$, centering the energy differences individually in the limiting state. Use these conditional expectations in cubes of the indicated sizes for each difference. Work at infinite width, after passage for each finite patch. Use symmetry under transverse signed permutations, averaging admissible center choices on edges. This gives bounded, centered, spin-even observables $\widetilde e,\widetilde l$, approximable in supremum norm at radius $D$ with error $Ce^{-cD}$. For $e$ the time reflection sign is plus and for $l$ minus. Their means vanish since the energy is centered and $l$ is skew. In a matrix element with any fixed number of spins at distance at least $D$, the replacement costs $Ce^{-cD}$ **before normalization**. Use exact conditional expectation for the terms in cubes of radius $<D/3$, and the two norm tails for the rest. Moving from after the spins on a layer to before them has the same error, by truncating the matrix support short of the spins. Thus the following representatives work for $I^{\rm mat}$ on distant tests,
\[
 \begin{aligned}
 I_{tt}(z)&=(\widetilde e(z)+\widetilde e(z+e_t))/2,\\
 I_{it}(z)&=(\widetilde l(z-e_t)+2\widetilde l(z)+\widetilde l(z+e_t))/4,\qquad i\ne t,
 \end{aligned}                                                        \tag{T3}
\]
where $\widetilde l$ uses the positive edge in direction $i$. Here $e_t$ in a shift denotes a coordinate vector. Each average between layer endpoints comes from $\mathcal B$. These definitions are used in all three time frames, with the same choices under permutations.

## T3. A symmetric test

Use shifts $\tau_i$ taking a function at $z$ to its value at $z+e_i$. Set
\[
 \delta_i=(\tau_i-\tau_i^{-1})/2,\quad L_i=(2+\tau_i+\tau_i^{-1})/4,\quad
 L=L_1L_2L_3,\quad
 B_{ij}=-\Big(\prod_{k\ne i}L_k\Big)(1+\tau_i^{-1}) I_{ij}/2 .
\]
Then $B$ is a site tensor under signed permutations. For a reflection in $i$ the corresponding transverse edge in (T3) reverses, and for reflection in $j$ the skew time insertion changes sign. The diagonal average is reflection even. Denote the symmetric part by $J$ and its trace by $U$. For $w_j=\delta_j f$ with $f$ finitely supported one has
\[
 \sum_{z,i,j}\delta_i w_j(z) J_{ij}(z)
       =-\sum_{z,i,j}(\tau_i-1)L w_j(z)\ I_{ij}(z) .                      \tag{T4}
\]
Use commutation of centered differences to discard the antisymmetric part and
$\delta_i(1+\tau_i)/2=L_i(\tau_i-1)$ for the adjoint shift.

We will need just two consequences.

* Let $f(z)=R^2 h(z/R)$ with smooth compactly supported $h$. Test against a fixed number of spins at scaled positions separated from the support of $h$ by a positive distance. Then the expectation of the left side of (T4) against that product is $O(e^{-cR})$. In fact replace the right side by the exact current in each correlation, absorbing the polynomial factor from the number and size of weights. Sum by parts using (T2). All commutators in the sum are at distance at least $c'R$ from their marks on the corresponding layer.
* Let $A$ be $\sigma_0$ or $\sigma_0\sigma_{e_2}-g_1$, and $A_z$ its translate. Set $C(r)=\mathbb E A_0 A_{re_1}$. At positive integer separations it has a continuation $C(s)=\int_{[0,1]} t^s d\mu(t)$ for $s>0$, using the spectral measure of $A\Omega$ in the first transfer frame. Indeed take the weak limit of these finite nonnegative measures on $[0,1]$. The values of all integer moments including zero converge, uniquely specifying the measure. Derivatives at $s>0$ pass to the limit by continuity of $t^s(\log t)^j$ with value zero at zero.

  Take $w$ a finite gradient as above, identically $0$ within radius $l/2$ of 0 and $re_1$ within radius $l/2$ of $re_1$, with first differences bounded by a fixed constant and $20\le l\le r/10$. Then
\[
 \sum_{z,i,j}\delta_i w_j(z)\mathbb E[J_{ij}(z)A_0 A_{re_1}]
                    =r C'(r)+O(e^{-cl}).                                \tag{T5}
\]
  The error is uniform in the support size. The replacements on the right of (T4) cost a summable exponential beginning at distance $l/2-O(1)$. In the sum by parts subtract the constant at each mark when estimating the error from its commutator, using (T2) with the product rule. The error weights vanish within $l/2-O(1)$, and are bounded by a constant times one plus distance to that mark. These sums too have exponentially small tails. Only the constant at the second mark in time frame 1 survives. For the bond both of its spins are in this layer and receive the same velocity. The surviving term divided by $r$ is the width limit of
\[
        \langle\Omega,A T^r[A,H]\Omega\rangle
           =-\langle\Omega,A T^r H A\Omega\rangle=C_{\Lambda}'(r).
\]
  This proves (T5), including for the centered product by linearity.

**Numerical.** The [transfer checks](../tests/log_transfer.py) and [output](../tests/log_transfer.txt) test (T1)–(T2) directly. [charge.py](../tests/charge.py) and [output](../tests/charge.txt) test the trace norm step, the axial contact including the sign, (T4) and the discrete Hessian of the quadratic used below.

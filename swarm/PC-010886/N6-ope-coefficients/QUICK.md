# A short certificate for both Ising OPE coefficients

**Computer-assisted (certified).** In a unitary three-dimensional CFT with the assumptions below, write $x=\Delta_\sigma$ and $y=\Delta_\epsilon$. The relevant even scalar must occur in the OPE of two $\sigma$ fields. Choose the sign of $\epsilon$ so that $t=\lambda_{\sigma\sigma\epsilon}>0$. Put $u_0=\lambda_{\epsilon\epsilon\epsilon}$. The conclusions are
$$
\begin{gathered}
 .5095\le x\le.526,\qquad 1.26\le y\le1.48,\\
 .963<t<1.197,\qquad .395<u_0<2.82 .
\end{gathered}
$$
All decimal endpoints denote rationals. These are necessary conditions. No numerical estimate, gap on a second odd spin-two operator, or central charge estimate is an input.

**Proved, hypotheses.** Use unitary radial quantization, reflection positivity, a unique vacuum, the state-operator correspondence, OPE convergence, and a $\mathbb Z_2$ symmetry. Use real scalar primaries with unit two-point coefficient. There is exactly one relevant odd scalar $\sigma$, with $.5005\le x\le1.1$, and at most one relevant even scalar. Relevant means nonidentity and dimension below 3. There is an even stress tensor at dimension 3 satisfying the Ward identity and every other even spin-two primary has dimension at least $11/2$. There are no other spinning gaps. We use the standard unitarity bounds, recalled below. These assumptions include the question's N1 window $[.505,.5405]$ as a special case.

**Computer-assisted (certified), comparison.** The initial localization uses the 61 rectangle geometries of [Physics Commons #6652, Theorem 1](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md). All sign tests are proved anew with the included integers. The bound on $t$ improves both ends of [Physics Commons #4312, Theorem 3](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md) since $.963^2>.86$ and $1.197<6/5$. **Numerical.** The estimates $1.05185373(11)$ and $1.53244304(58)$ from [Chang et al., Table 1](https://arxiv.org/pdf/2411.15300v2) are inside the two intervals.

**Computer-assisted (certified), reproduction.** Run the following from the directory containing this note, [fourier.py](fourier.py), [level2.py](level2.py), [level2.json](level2.json) and [certificates/outer.json](certificates/outer.json).

~~~sh
python3 -B -S fourier.py
~~~

I used CPython 3.10. The four files total 62,514 bytes. The Python standard library suffices. The first step derives the rectangle without an input for $y$. The second uses the mixed system on that entire rectangle and distinguishes the two signs of $u_0$. No optimization is needed. This note describes a short implication sufficient for N6. The larger calculation in the full submission gives much tighter bounds by a separate path.

## Unitarity and the scalar endpoint

**Proved.** In conventions $P_i^\dagger=K_i$ and $[K_i,P_j]=2(\delta_{ij}D-M_{ij})$, take $M_{ij}$ to act on a vector index $k$ as $\delta_{jk}V_i-\delta_{ik}V_j$. For a scalar state of dimension $D$ the sum of squared norms of $P_i$ descendants is $6D$ times the primary norm. A state at zero dimension is translation invariant, giving only the vacuum. Commuting through the two translations gives $K_i P^2|D\rangle=4(D-1/2) P_i|D\rangle$. Thus $P^2$ has squared norm $24D(D-1/2)$ times that of the primary, so $D\ge 1/2$ for a nonidentity scalar and the Laplacian is null at equality. For an integer spin $\ell>0$ use a symmetric traceless tensor $O_{iA}$ with $\ell-1$ remaining indices $A$. One has $\sum_j M_{ij}|O_{jA}\rangle=(\ell+1)|O_{iA}\rangle$ by symmetry and tracelessness. The summed squared norm of the divergence states $\sum_i P_i|O_{iA}\rangle$ is therefore $2(D-\ell-1)$ times the summed squared norm of the primary components. This proves the spinning bound. Only integer spins can couple since the two scalar insertions have a rotationally invariant state about their axis.

**Proved.** At $D=1/2$ the Laplacian is null. A scalar of that dimension cannot have nonzero coupling to two identical scalars of dimension $x$. Applying the Laplacian at its insertion to the separated three-point function gives
$$ -\tfrac14 t |x_{12}|^{-5/2}|x_{13}|^{-5/2}|x_{23}|^{5/2-2x}. $$
This gives $t=0$ at that endpoint, as in [Reehorst, Appendix F, Lemma 14](https://arxiv.org/pdf/2610.20701v1). All cleared scalar tests extending to $1/2$ are used only on the open side.

## Crossing and the radial frame

**Proved.** I use the four-point conventions of [Kos, Poland and Simmons-Duffin, (3.2)–(3.5), (3.10)–(3.14)](https://arxiv.org/pdf/1406.4858), with one useful change of prefactor. Put $U=z\bar z$, $V=(1-z)(1-\bar z)$ and $z=4\rho/(1+\rho)^2$. In the frame $(-\rho,\rho,1,-1)$ the standard reduced function $G_{ijkl}$ becomes
$$
 H_{ijkl}=V^{(\Delta_{kl}-\Delta_{ij})/4}G_{ijkl},
 \qquad \Delta_{ij}=\Delta_i-\Delta_j .
$$
Indeed $x_{24}=x_{13}=|1+\rho|$ and $x_{14}=x_{23}=|1-\rho|$. The full correlator is $H/(x_{12}^{\Delta_i+\Delta_j}x_{34}^{\Delta_k+\Delta_l})$. Thus (3.3) becomes
$$ (4V)^h H_{ijkl}(U,V)=(4U)^h H_{kjil}(V,U),\qquad
 h=(\Delta_i+\Delta_j+\Delta_k+\Delta_l)/4. $$
Indeed, on the left of (3.3) the new exponent of $V$ is $(\Delta_j+\Delta_k)/2+(\Delta_{ij}-\Delta_{kl})/4=h$, and on the right the exponent of $U$ is $(\Delta_i+\Delta_j)/2+(\Delta_{kj}-\Delta_{il})/4=h$. The factor $4^h$ is convenient for the Taylor series.

With $r=|\rho|$, $\eta=\cos(\arg\rho)$, each state of energy $E$ and spin $J$ contributes a multiple of $r^E P_J(\eta)$ where $P_J(1)=1$. This follows by projecting the states created by the inner and outer pairs onto orthonormal $SO(3)$ multiplets. The spin tensor of a pair along $n$ is a constant times the traceless part of $n^{\otimes J}$. See [Hogervorst and Rychkov (2.10)–(2.15), (3.1)–(3.3)](https://arxiv.org/pdf/1303.1111) and [Pappadopulo et al. (5.11)–(5.14), (5.17)](https://arxiv.org/pdf/1208.6449). In particular, reflection of the pair $ij$ gives the outer pair $ji$. This proves the following sign rules also for unequal dimensions.

1. For the two identical pairs $\sigma\sigma,\epsilon\epsilon$ only even $J$ occur. Their contributions form positive semidefinite two by two matrices of products of amplitudes.
2. For $\epsilon\sigma\sigma\epsilon$ the weight is a squared norm. For $\sigma\epsilon\sigma\epsilon$ the inner pair is reversed and the weight acquires $(-1)^J$.
3. Normalizing the leading radial term of an exchanged conformal family $(D,\ell)$ to $(4r)^D P_\ell(\eta)$ absorbs only a common positive spin normalization in each product of coefficients. For scalars the factor is exactly one, as follows from the three-point function at small $\rho$. For the stress tensor the vector of couplings is proportional to $(x,y)$ by [Chang et al. (2.13)](https://arxiv.org/pdf/2411.15300).

**Proved.** More explicitly, a scalar primary of dimension $D$ in the inner product of fields $i,j$ gives the term $\lambda_{ijO}(2r)^{D-\Delta_i-\Delta_j} O(0)$. The three-point function with the two outer fields contributes $\lambda_{klO}2^{D-\Delta_k-\Delta_l}$. Restoring the two distance factors defining $H$ gives the leading product $(4r)^D \lambda_{ijO}\lambda_{klO}$, independent of all four external dimensions. For spin $\ell$ a unit axis tensor appears on both sides and contraction replaces the angular factor $1$ by a positive constant times $P_\ell(\eta)$ in the reflected ordering. A reversal acts as $(-1)^J$ on the axis tensor of each **state**, even at nonzero level. The equal-pair states have even $J$ by exchange symmetry. One may also take the real part of a Hermitian positive matrix of overlaps, which preserves nonnegativity on real vectors. Degeneracy is treated by summing the corresponding contributions. For $T$, the flux of the dilatation current through a small sphere around a normalized scalar insertion is its scaling dimension times that insertion. Since the unique scalar-scalar-$T$ tensor structure at leading order is proportional to $n_i n_j-\delta_{ij}/3$, this fixes the same proportionality constant for both scalars. Only the direction of this vector is used here.

For each pair the squared-norm expansion at any real $r<1$ converges. One can dilate the configuration to split it across the unit sphere with inner radius $\sqrt r$. Cauchy-Schwarz controls the absolute cross products. For the finite Taylor jets used below each state acquires at most a fixed polynomial in $E$ and $J\le E$, absorbed by taking a slightly larger radius. Equivalently the Fourier expansion of $P_J$ below bounds the series of the analytic continuation for both independent radial arguments near $r_*$. Thus all sums can be differentiated and regrouped.

**Proved.** Put $a=2z-1$, $b=2\bar z-1$. Define $W_h(E,J)$ as the vector of coefficients of $a^m b^n$, $m\ge n$, $m+n\le L$, in
$$ (1-a)^h(1-b)^h (r/r_*)^E P_J(\eta),\qquad r_*=3-2\sqrt 2. $$
Crossing takes $(a,b)$ to $(-a,-b)$. Use four functionals $(A,B,C,F)$, respectively for the identical $\sigma$ equation, identical $\epsilon$ equation, $\sigma\sigma\epsilon\epsilon$ versus $\epsilon\sigma\sigma\epsilon$, and $\sigma\epsilon\sigma\epsilon$. For the three self-crossings take only odd total derivatives and divide the difference by 2. With $h=(x+y)/2$ the forms tested on the two sectors are
$$ (A W_x) p^2+(C W_h) p q+(B W_y)q^2,\qquad
  (C' +(-1)^J F) W_h,\qquad C'_{mn}=(-1)^{m+n+1}C_{mn}. $$
Here $p,q$ are the two even-sector amplitudes. The cross coefficient is twice the matrix off-diagonal. Compare [Kos et al. (2.1)–(2.5)](https://arxiv.org/pdf/1603.04436), in particular the fact that $\lambda_{\sigma\epsilon\sigma}=t$.

## Common polynomial operations

**Proved.** The Fourier expansion of $P_J(\cos\theta)$ has frequencies $J-2j$ with weights $4^{-J}\binom{2j}{j}\binom{2J-2j}{J-j}$. This follows by taking the coefficient of $q^J$ in the product of $(1-q e^{i\theta})^{-1/2}$ and $(1-q e^{-i\theta})^{-1/2}$. A state therefore contributes two analytic legs with exponents $(E\pm(J-2j))/2$ on the two radial arguments, summed with those weights. Frequencies have moments of order $k$ equal to the derivatives of $P_J(\cosh w)$ of order $k$ at zero. Odd moments vanish. The even moments are polynomials of degree at most $k$ in $J$, since they involve $P_J^{(s)}(1)$ with $2s\le k$ and
$$
 P_J^{(s)}(1)=\frac{1}{2^s s!}\prod_{j=0}^{s-1}(J-j)(J+j+1)
$$
by differentiating the generating function. Taylor coefficients of degree $n$ of a leg with exponent $h$ on $1-a$ and exponent $(E+\omega)/2$ on $\rho/r_*$ have total degree at most $n$ in $h,E,\omega$, by taking the exponential of a linear combination of logarithms with zero constant terms. Thus the Taylor coefficient at total degree $n$ of $W_h$ has degree at most $n$ in $E,J,h$ together.

**Proved.** The matrix `interpolation(n,s)` is the inverse Vandermonde matrix at $s,s+1,\ldots,s+n$ multiplied by $n!$. Its column $i$ is the coefficient list of $(-1)^{n-i}\binom ni\prod_{j\ne i}(X-s-j)$ by Lagrange interpolation. Powers and products of $\sqrt2$ are calculated with integer pairs. For taking inequalities write $m=2^{420}$, $s=\lfloor\sqrt{2m^2}\rfloor$. Then $m(a+b\sqrt2)$ is bracketed by $ma+sb+\min(0,b)$ and $ma+sb+\max(0,b)$.

**Proved.** For a degree-$n$ test in $p$, the controls of $p^j$ on $[c,d]$ are
$$
 \sum_{s=0}^{\min(i,j)}
 \binom{j}{s}c^{j-s}(d-c)^s\frac{\binom{i}{s}}{\binom{n}{s}}
 \quad (0\le i\le n).
$$
Indeed, the Bernstein representation of the $s$-th power of the unit parameter has coefficients $\binom{i}{s}/\binom{n}{s}$ by the binomial theorem. On $[c,\infty)$ substitute $p=c+6v/(1-v)$ and multiply by $(1-v)^n$. The controls are $\binom{j}{i}c^{j-i}6^i/\binom ni$ for $i\le j$, and zero otherwise. `control` clears $n!$ and a common denominator to the $n$-th power.

**Proved.** The Bernstein basis functions $\binom ni v^i(1-v)^{n-i}$ are nonnegative and sum to one. Therefore inequalities on every control carry over to every parameter value whenever the required set is convex. This includes positive semidefinite matrices. Tensor products have the same property. If a first test is inconclusive, subdivision uses adjacent control sums. After $i$ such steps the endpoints of that row divided by $2^i$ are the controls for the two halves in the appropriate order by the binomial theorem. `curve` and `certify` restore the common factor $2^n$ instead of dividing. Both halves must pass.

## Localization in the single correlator

**Proved.** For four identical scalars use $A=\rho(z)$, $B=\rho(\bar z)$, $z=4A/(1+A)^2$, and write the contribution of one exchanged primary with the common angular normalization as
$$
 G=4^D(AB)^{(D-\ell)/2}\sum_{i,j\ge0} v_{ij} A^i B^j .
$$
Only even $\ell$ occur. At level $n=i+j-\ell$ only $n$ even is needed. In fact the two identical-pair sources have even state spins. The Casimir equation at level one has no forcing term and its only possible zero divisor on physical spins would have odd spin. At all subsequent odd levels the forcing remains zero by the even increments in the equation below and the divisors are nonzero. In this expansion $v_{ij}=v_{ji}$. On the leading diagonal $i+j=\ell$ the coefficient is $4^{-\ell}\binom{2i}{i}\binom{2j}{j}$ by the Fourier expansion of $P_\ell$.

**Proved.** Use [Hogervorst, Osborn and Rychkov, (2.3)–(2.7)](https://arxiv.org/pdf/1305.1321v3) on $G$ directly. With
$$
 p=(D-\ell)/2+i,\qquad q=(D-\ell)/2+j,\qquad
 g=p(p-1)+q(q-1)-\frac{D(D-3)+\ell(\ell+1)}2,
$$
the equation, multiplied by $(A-B)(1-AB)$ and with the overall power stripped, is that the sum over $i,j$ of $v_{ij}A^i B^j$ times the following multiplier vanishes.
$$
 (A-B)(1-AB)\left(g-\frac{2p A^2}{1-A^2}
                          -\frac{2q B^2}{1-B^2}\right)
 + p B(1-A^2)-q A(1-B^2). \tag{1}
$$
For example $z\partial_z=A(1+A)\partial_A/(1-A)$, so the one-variable part on a power $A^p$ gives $p(p-1)-2p A^2/(1-A^2)$. In the mixed derivative part one uses
$z-\bar z=4(A-B)(1-AB)/[(1+A)^2(1+B)^2]$.

**Proved.** For fixed $m=\ell+n$ the angular polynomial has spins $h$ from $\max(0,\ell-n)$ through $m$ in steps of two. Write $B_{n,h}$ for the coefficient multiplying $r^n P_h$ in the normalized radial series. For each $h$, its contribution to $v_{m-j,j}$ is
$$
 B_{n,h}\,4^{-h}\binom{2t}{t}\binom{2(h-t)}{h-t},
 \quad t=j-(m-h)/2,\qquad 0\le t\le h .
$$
This follows from the Legendre generating function. In (1) the pivot at $A^{i+1}B^j$ on the half $i\ge j$ is $g-q$, affine in $D$. Its double is the difference
$$
 n(2D+n-3)+(i-j)(i-j+1)-\ell(\ell+1).
$$
The same-degree term in this equation at $(i+1,j-1)$ is already known when we increase $j$. Thus `solution` can solve by integer arithmetic at large positive $D$. It explicitly checks the residual on the whole diagonal, including its mirror image. It next subtracts Fourier polynomials of successively smaller Legendre spins and requires zero remainder when it reaches the spin support limit.

### Why interpolation proves the whole dimension range

**Proved.** For each initial $\ell=0,2,\ldots,18$ set $K=20$ and form the trial polynomial
$$
 Q_\ell(D)=\prod_{n=2,4,\ldots,20}
 (2D+2(\ell+n-1))(2D+n-3)
 \prod_{\substack{n=2,4,\ldots,20\\n\le\ell}}(2D+2(n-\ell-2)).
$$
The second product is separate from the first. This is only a choice of polynomial to try. No theorem about the actual denominators is needed. The script sets $d=\deg Q_\ell$ and multiplies the leading data by
$$ 4^{\ell+2K}\big((2(\ell+K)+2)!\big)^2\,Q_\ell(D). $$
The constant part is convenient for making the divisions exact. Each remainder is checked. Interpolate the resulting scaled angular coefficients on $D=200,\ldots,200+d$ at degree $d$, and **also** check the interpolating polynomial at $201+d$ by independently solving there. Integer interpolation represents the polynomial with one more factor $d!$, after which a positive common gcd is removed.

**Proved.** Reconstruct $v_{ij}$ linearly from these scaled polynomials. The leading data then equal the prescribed polynomial multiple identically by degree. Every coefficient of the cleared equation through total degree $\ell+K+1$ is a polynomial of degree at most $d+1$, because $p,q,g$ in (1) are affine in $D$. It vanishes at $d+2$ distinct integers. This proves the residual identically zero. Spin support is built into the reconstruction.

For physical $D$, divide out the common positive multiplier. The allowed spin components of the radial solution are unique since at each positive even level the diagonal Casimir divisors in the Legendre basis are $n(2D+n-3)+h(h+1)-\ell(\ell+1)$. This follows from the leading radial operator in [Hogervorst and Rychkov (3.6)–(3.12)](https://arxiv.org/pdf/1303.1111v2). The scalar case is positive for $D>1/2$. For $\ell>0$ and $D\ge\ell+1$, the minimum for $n\le\ell$ is $2n(D-\ell+n-2)>0$. When $n>\ell$, even $h=0$ has a positive divisor. This argument avoids reliance on the nonvanishing of Fourier pivots at physical $D$ outside the allowed spin support. The only denominator endpoint to handle separately is $D=1/2$ for a scalar. A null Laplacian precludes nonzero coupling to two identical scalars by the null-state calculation above.

### Taylor coefficients and signs

**Proved.** The coordinates are $a=2z-1$, $b=2\bar z-1$, $r_*=3-2\sqrt2$. For a state of energy $E$ and spin $J$ the angular expansion uses frequencies $m=J-2j$ with the positive binomial weights above. The two legs have $t'=E+m,E-m$, respectively. For
$$
 f(a)=(1-a)^h\left(\rho((1+a)/2)/r_*\right)^{t'/2}
$$
the equation in `leg` is
$$
 (1-a^2)f'(a)=[-h(1+a)+(t'/\sqrt2)\sqrt{1-a}]f(a),\qquad f(0)=1.
$$
Use $8^i[a^i]\sqrt{1-a}=-2^i\binom{2i}i/(2i-1)$. The coefficient at $i$ is kept in units of $1/(8^i i!)$ until conversion to $1/(8^L L!)$. Here $L=13$. Sum over frequencies, then interpolate the coefficients of odd total order $\le L$ in $E,J,h$ over $\{0,\ldots,L\}^3$. The polynomial degree in the three variables together is at most $L$ by the Legendre moment argument above. For instance the moment of even order $s$ is an $s$th derivative of $P_J(\cosh w)$ at zero, of degree at most $s$ in $J$. Odd moments vanish. The resulting integer Taylor tables have common positive scale $4^L 8^{2L}(L!)^5$.

**Computer-assisted (certified).** Each of the 61 columns in `outer.json` is applied to the single crossing difference, divided by two. It uses $h=x$ and odd total orders. For the high-energy test `high` takes exact Bernstein controls in $x$, then lower bounds on the coefficients of $E^aJ^b$ from outward rounding of $\sqrt2$ at 420 bits. The monomials are nonnegative. In addition to checking strict positivity on the identity it checks the following regions.

* For $J=0,2,\ldots,18$ take $E=20+6s/(1-s)$, $0\le s<1$, and clear $(1-s)^{13}$.
* For all $J\ge20$ take $E=20+1/2+R$, $J=20+vR$, $R\ge0$, $v\in[0,1]$. Test each coefficient of $R^k$ with degree-$k$ controls in $v$.

**Computer-assisted (certified).** For the finite primary sums `moments` uses
$$ \sum_{n,h} B_{n,h}\,r_*^n (D+n)^a h^b $$
with the common multiplier already described. After contraction and the external control transform, `cleared` takes lower bounds on coefficients of $D^i$, again valid because $D\ge0$. Use Bernstein controls in $D$ from $3$ to $20$ at spin zero, from $11/2$ to $20$ at spin two, and from $\ell+1$ to $20$ at larger even spins below 20. Additionally check the distinguished scalar over its whole tile interval and spin two at 3. The code uses `level2.control` for the transformations and `curve` for the convex-hull tests, with exact midpoint subdivision. The control scaling is a positive factorial times a power of a common denominator. A successful subdivision covers the whole closed interval.

**Proved.** Any state left outside these finite sums has $E\ge20$ and $E\ge J+1/2$. This holds for all ungrouped families and for every level above 20 in a grouped family. Thus strict positivity on the identity and nonnegativity elsewhere contradict crossing on each excluded tile. The stress-tensor test here allows arbitrary nonnegative strength. The `cover` function checks containment of every closed cell of the common $18$ by $23$ grid in one tile or the retained rectangle. It checks coverage of the top edge at $y=3$ by exclusions alone, which also rules out no appearing relevant even scalar. There is no initial lower bound on $t^2$.

## Block data from two- and three-point functions

**Proved.** Use the preceding crossing equations and the rectangle just proved. Only four types of terms are kept out of the high-state signs below.

1. Identity, with amplitudes $(1,1)$.
2. The stress **primary** with amplitudes proportional to $(x,y)$.
3. The even scalar through level two, with primary amplitudes $(t,u_0)$.
4. The odd scalar through level two, with primary amplitude $t$.

Here the energies and spins on a scalar at level $n$ are $D+n$ and $j=n,n-2,\ldots$. With the leading factor $(4r)^D$ removed, the weights multiplying $r^nP_j(\eta)$ are as follows. Let $\delta$ be the difference of dimensions in a pair and put $z=\delta^2$ for this table only.

| $(n,j)$ | $B_{nj}$ |
|---|---|
| $(0,0)$ | $1$ |
| $(1,1)$ | $2z/D$ |
| $(2,0)$ | $(D-2z)^2/[3D(2D-1)]$ |
| $(2,2)$ | $4(D+z)^2/[3D(D+1)]$ |

**Proved.** To check this directly, expand the overlap of a translated scalar with a pair in its three-point function. After division by the leading primary term, it is
$$
 (1-2s\eta+s^2)^{-(D+\delta)/2}
 (1+2s\eta+s^2)^{-(D-\delta)/2}
 =1+2s\delta\eta+s^2[-D+2(D+\delta^2)\eta^2]+O(s^3).
$$
Here $s$ is the product of radii and $\eta$ is the scalar product of the two unit directions. The coefficient in the translated-state norm is given by the same formula at $\delta=D$, by the two-point function. Each of the listed angular representations occurs once, by separating the trace of the symmetric second derivative. The pair amplitude squared for each projection is consequently the squared overlap divided by that norm coefficient, with exactly the same Legendre normalization on both sides. This gives the table using $3\eta^2=1+2P_2(\eta)$. For the cross product of identical pairs take $\delta=0$ for each, so again this same quotient multiplies the product of the primary amplitudes. Reversing the inner pair multiplies a term by $(-1)^j$ at the spin of the state. The code uses $(D,z)=(y,0)$ in the even sector and $(x,(y-x)^2)$ in the odd sector. It multiplies the table by the positive denominator $Q(D)=3D(2D-1)(D+1)$.

## Full high-energy signs

**Proved.** The even sector has only even state spins. The two-scalar sources have zero overlap with level one of the stress tensor. One can see this in the three-point function of a pair at $\pm r n$ with a stress insertion at a fixed nonzero position $q$. Its tensor structure is the traceless square of
$$
 (q-rn)/|q-rn|^2-(q+rn)/|q+rn|^2 ,
$$
the unique structure obtained by conformally sending the scalar points to zero and infinity and transforming back. The powers of the two distances to $q$ are equal. After stripping the scalar primary powers of distances, the expansion has only even relative powers in $r$. This holds for every position and component of the stress insertion. The first-order projections vanish since derivatives of a translated stress insertion span that level. Hence every remaining stress state with nonzero weight has energy at least 5.

**Proved.** The following table gives lower bounds on the energies $E$ of all remaining contributing states of spin $J$. All entries include their endpoints.

| Spin | Even sector | Odd sector |
|---|---|---|
| 0 | 3 | 3 |
| 1 | absent | 2 |
| 2 | 5 | 3 |
| 3 | absent | $7/2$ |
| $J\ge4$ | $J+1/2$ for even $J$ | $J+1/2$ |

For a descendant of a spinning primary, the inequality $J\le\ell+n$ gives $E\ge J+1$. At even spin two we need the stronger estimate in the table. Apart from the stress term any even spin-two primary has energy at least 5. So does any primary at higher even spin. Even scalar primaries other than $\epsilon$ need at least two derivatives to reach spin two. In the $\epsilon$ module, level three has odd spins and all levels from four on have energy greater than 5. In the $\sigma$ module, omitted levels start at three and can already have spin three. All other scalar modules have primary energy at least 3. These arguments fill the table using unitarity and the stated spectrum.

**Computer-assisted (certified).** For each functional the high-state check is performed with degree $L=11$, fixed spins below 4 and the thresholds just given. Specifically, `powers` uses the following recurrence on the coefficients of $R(a)^{s/2}$, where $R(a)=\rho((1+a)/2)/r_*$. The logarithmic derivative is $s/[\sqrt2(1+a)\sqrt{1-a}]$, giving
$$
 (n+1)p_{n+1}=\frac{s}{\sqrt2}\sum_{i=0}^n\binom{2i}{i}4^{-i}p_{n-i}-np_n,\qquad p_0=1.
$$
It works with scaling $8^n n!$ for coefficient $n$. After multiplication by the prefactor, each coefficient is rescaled to $8^L L!$. The Fourier sum in `sampled` has common extra factor $4^L$. The recovered state polynomials have total degree at most $L$ in $E,J,h$ by the moment argument above. Thus the interpolation at integers $0,\ldots,L$ on each axis is exact and contributes the common factor $(L!)^3$.

The code takes Bernstein controls in the prefactor exponent $h=x,(x+y)/2,y$ and brackets $\sqrt2$ by adjacent dyadics with denominator $2^{420}$. This is done coefficient by coefficient for the monomials $E^aJ^b$. For fixed spins the ray substitution is $E=E_{\min}+6v/(1-v)$ with the positive factor $(1-v)^L$. For $J\ge4$ substitute $E=9/2+R$, $J=4+vR$. Take the controls in $v\in[0,1]$ of each coefficient of $R^k$, using degree $k$. All the monomial conversion weights after bracketing are nonnegative. Both signs of $(-1)^J$ are checked for the odd tail. Each control interval must give a nonnegative odd-sector value or a positive semidefinite even-sector form. For the latter test, bound the cross coefficient in absolute value, bound each diagonal from below and use the determinant test. All scales agree across the three entries. The code allows exact subdivision in the final interval variable. This proves every omitted contribution nonnegative.

## The last signs

**Computer-assisted (certified).** In `grid` each state has the extra common factor $2^L$ for the substitution of $2h$ and its own factor $(3-2\sqrt2)^n$. The stress test needs only the leading state. The four cleared scalar weights in the table have total degree at most 5 in $x,y$, so tensor interpolation on $1,\ldots,L+6$ in `coefficients` suffices. The identity and stress tests have degree at most $L$ and $L+2$, respectively. The common positive scale from this interpolation is $((L+5)!)^2$.

Clear $Q(x)Q(y)$ in the low scalar and identity sum. Use the degree-17 lower and degree-16 upper Taylor bounds in `exps` for $(4r_*)^D$, as follows. For $c=4r_*$ set $w=-\log c$, $v=(1-c)/(1+c)$. Then $w$ lies between $2\sum_{k=1,3,\ldots,39}v^k/k$ and this sum plus $2v^{41}/(41(1-v^2))$, by integrating a geometric series. The lower estimate uses the lower bound of $v$, the upper estimate uses its upper bound. Round $w$ outwards on the $2^{-64}$ grid. For $D\ge0$ the order-17 Taylor polynomial of $e^{-wD}$ with the upper $w$ is a lower bound, and order 16 with the lower $w$ an upper bound, by Taylor's remainder formula. Their common scale is inserted on the identity as well. For each coefficient enclose both endpoint polynomials, which suffices by linearity at fixed dimensions. The degree in either dimension is bounded by $L+5+17$, since the scalar denominator multiplier and exponential are in different variables for each scalar term. Use Bernstein controls at this degree. The stress test just uses degree $L+2$ on the Ward contraction.

**Computer-assisted (certified).** Write $s=1000t$ and $v=1000u_0$. The remaining sign has the form
$$ 10^6 I+Xs^2+Ysv+Zv^2. $$
Here $I$ includes the common positive scale $2^{64\cdot 17}17!$ of the exponential polynomials. $X$ includes both the $\sigma\sigma$ coupling of $\epsilon$ and the exchanged $\sigma$ in the mixed product. The stress sign is separately nonnegative for every value of its squared amplitude. All the following comparisons are on each of the common tensor controls, with outward bounds as described above.

1. The two single functionals have only column $A$. For the lower test check $I>0$ and $10^6I+963^2 X>0$. By affinity in $s^2$ this excludes $0\le s\le963$. For the upper test check $X\ge0$ and $10^6I+1197^2 X>0$, excluding $s\ge1197$.
2. For a mixed row set $v$ to 395 for the lower test and 2820 for the upper. At these positive endpoints the lower estimates on $I,X,Y,Z$ give a lower polynomial in $s$. Require positivity on $[963,1197]$. The endpoints suffice unless the leading coefficient is positive and the vertex lies inside, in which case also require $4ac>b^2$ for quadratic coefficients $a,b,c$ in descending order.
3. Check $Z\ge0$. For the lower test require $Ys+2Zv\le0$ at the lower $v$ using upper coefficient estimates. For the upper test require $Ys+2Zv\ge0$ at the upper $v$ using lower estimates. Checking both endpoints of $s$ suffices by affinity. By convexity the value stays strictly positive throughout the excluded half-line, including all negative $u_0$ in the lower test. The slope argument applies to the actual coefficients at each fixed point, so the proof never multiplies a one-sided coefficient estimate by an unknown negative coupling.

**Proved from the certified signs.** Each unwanted interval now gives a strictly positive isolated contribution with all other terms nonnegative. This contradicts the differentiated crossing equation. The covered spectra include arbitrarily large energies and spins, and all Taylor sums converge as shown above. This proves the stated two-sided bounds.

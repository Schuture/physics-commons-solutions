# A certified mixed-correlator enclosure with no spin gap

**Computer-assisted (certified).** With no spin or twist gap beyond unitarity I get
\(0.51814575<\Delta_\sigma<0.518154,\quad 1.412576<\Delta_\epsilon<1.412675\)
starting from \(0.5\le\Delta_\sigma\le0.588\), and prove that this even scalar occurs in \(\sigma\times\sigma\). The initial interval contains the whole N1 interval. The final width in $s$ is $0.00000825$. In the convention $\lambda_{\sigma\sigma\epsilon}>0$, I also get $1.051825245<\lambda_{\sigma\sigma\epsilon}<1.0518791807$ and $1.5320858082<\lambda_{\epsilon\epsilon\epsilon}<1.5327412435$. I use mixed correlators, direct radial recursion for a finite part of each conformal family and positivity on individual high-energy states for the entire remainder. **Proved.** I show a limitation for the identical-scalar bootstrap with an unrestricted positive stress coefficient. At every generalized-free point \((s,2s)\), \(1/2<s<1\), each finite set of Euclidean derivative tests admits positive data with a nonzero stress-tensor term. This extends to continuous linear tests on the common complex domain. The data may depend on the tests. **Refuted.** Removing the upper window entirely along with the spin gap would give a false Ising localization statement, as shown by a product of two even free-fermion algebras at $(2,2)$ in §12.

## 1. Statement and scope

**Computer-assisted (certified), with analytic reductions proved below.** Consider a unitary three-dimensional conformal field theory in the usual bootstrap setting (local scalar insertions, unique normalized vacuum, reflection-positive radial quantization, conformally covariant convergent OPEs and crossing), with an internal \(\mathbb Z_2\) and a stress tensor. Assume exactly one relevant odd scalar primary \(\sigma\), of dimension \(s\in[0.5,0.588]\), and at most one relevant nonidentity even scalar primary. Relevant means dimension strictly below three. The fields are real and the symmetry is unbroken in the vacuum. Then the even scalar \(\epsilon\) exists, with \(\lambda_{\sigma\sigma\epsilon}\ne0\), and with \(e=\Delta_\epsilon\),
\[
                       (s,e)\in (0.51814575,0.518154)\times(1.412576,1.412675).
\]

The assumed spectrum permits arbitrary multiplicities of nonisolated exchanges, including scalars at exactly three. Apart from the identity, scalar unitarity is \(D\ge1/2\). In scalar-scalar OPEs all symmetric traceless tensor spins \(\ell\ge1\) allowed by Bose symmetry have just \(D\ge\ell+1\). In particular the even spin-two sector can extend all the way down to three, with no isolation or uniqueness required. The certificate does not need a Ward identity or even the presence of stress exchange. The only coupling relation between channels used for isolated primaries is the ordinary permutation symmetry of the scalar three-point constant. There are no other numerical inputs about the CFT and no assertion here that a lattice scaling limit has these properties.

Run `python3 verify.py` in this directory on Linux with Python 3.10 or later, NumPy, a C++17 compiler (`g++`), the Python headers and the GMP development files. The Python-only fallback can be much slower. The verification uses no optimizer, precomputed block data or network. The data for discovery, the numerical checks and their distinction from the proof are described at the end.

### How to check the result

* **A small example to check first.** Run `python3 quick.py` with Python and NumPy. **Computer-assisted (certified).** The first 24 mixed records alone exclude $[0.5005,0.56]\times[0.9,1.23]$ under the scalar assumptions of §1, whenever $\epsilon$ is present. This rectangle contains $e=2s$ for every $s$ in N1. Thus the contrast with §8 already appears at derivative order nine. The script invokes the full sign check of §§2–6 in Python integer arithmetic with grouping threshold 16, without the C++ extension, compression, OPE supports or the other records. It partitions each axis at every internal box edge and checks containment of each of the resulting 60 closed cells in a verified box. See [output/quick.txt](output/quick.txt). This small exclusion takes about 15 seconds here. Use `verify.py` for the full result.
* **N3 and the wider starting window.** Read §§2–7 and the offset and support tests in §9. These suffice for the dimension rectangle. The proof first forces a relevant scalar visible in $\sigma\times\sigma$ by single-correlator crossing. It then tests the whole exterior in $(s,e)$, using both scalar correlators and their mixed orderings. The odd scalar gap acts in $\sigma\times\epsilon$. On some tiles we first prove bounds on the coupling ratio or size by unconditional tests on that entire tile. This makes the common three-point constant more restrictive than a free positive matrix. Section 17 derives the sharpened coupling bounds in the opening paragraph from the already enclosed region.
* **What survives in one correlator.** Section 16 gives positive scalar weight bounds. Section 8 and its linked analytic supplements explain why the finite mixed result cannot just be repeated with one correlator. None of the supplements is required for the mixed proof.
* **How far one can widen the starting window.** Sections 11 and 14 give extra sufficient conditions through $s=1.1$ and beyond. Section 12 gives an actual obstruction if *both* the spin gap and the upper window are dropped altogether. Sections 13, 15 and 18 quantify some of the spin information following from §1 itself. Section 10 gives the literature comparison.


### The shape left by the dimension exclusions

**Computer-assisted (certified).** The rectangle above can be refined with no further search. Each applicable row gives a **strict** bound on $s$ for a **closed** interval of $e$. At a shared endpoint apply both rows.

<!-- shape-summary -->
| Interval for $e$ | Lower bound on $s$ | Upper bound on $s$ |
|---|---:|---:|
| $[1.412576,1.412582]$ | 0.51814575 | 0.518146 |
| $[1.412582,1.412585]$ | 0.51814575 | 0.518149 |
| $[1.412585,1.412602]$ | 0.51814575 | 0.518151 |
| $[1.412602,1.412615]$ | 0.518146 | 0.518151 |
| $[1.412615,1.412638]$ | 0.518146 | 0.5181535 |
| $[1.412638,1.412661]$ | 0.518146 | 0.518154 |
| $[1.412661,1.412665]$ | 0.518146 | 0.5181535 |
| $[1.412665,1.412673]$ | 0.518149 | 0.5181535 |
| $[1.412673,1.412675]$ | 0.518152 | 0.5181535 |
<!-- shape-summary-end -->

The resulting area upper bound is $0.000000000591$. Two consequences are
\[
                 0.89443<e-s<0.894524,\qquad
                 0.376283<e-2s<0.376375 .
\]
To check these geometric refinements after the signs in `verify.py`, run `python3 claims.py`. For each row this calls the independent sweep in `geometry.py` on the two **closed** exterior rectangles. It checks that the intervals join, sums the areas and takes the extrema of the linear expressions. For a view at the scale of an individual exclusion see [atlas.html](atlas.html).


## 2. Mixed crossing in the antipodal radial frame

**Proved, conditional on the usual CFT axioms.** Write $u=z\bar z,\ v=(1-z)(1-\bar z)$, and use the reduced four-point function $G_{ijkl}$ of [Kos, Poland and Simmons-Duffin (KPS), arXiv:1406.4858](https://arxiv.org/pdf/1406.4858), eqs. (3.2)–(3.5), (3.9)–(3.16). Throughout, the two scalar fields have two-point functions $|x|^{-2\Delta}$, and the standard scalar three-point constant is symmetric in its three arguments. Set
\[
 p=(s+e)/2,\qquad d=e-s,\qquad x=d^2,\qquad
 \rho(z)=\frac{z}{(1+\sqrt{1-z})^2},\qquad
 r_*=\rho(1/2)=3-2\sqrt2 .
\]
Use insertion points $(-r n,r n,n',-n')$, where $n,n'$ are unit vectors with $n\cdot n'=\eta=\cos\theta$ and $\rho(z)=r\exp(i\theta)$. Put $A_-=1-2r\eta+r^2,\ A_+=1+2r\eta+r^2$. Then $u=16r^2/A_+^2,\ v=A_-^2/A_+^2$. Multiply the physical correlator by $(2r)^{\Delta_i+\Delta_j}2^{\Delta_k+\Delta_l}$ and denote the result by $H_{ijkl}$. The leg ratios in KPS (3.2) give
\[
 H_{ijkl}=v^{(\Delta_{kl}-\Delta_{ij})/4}G_{ijkl},\qquad
 \Delta_{ij}=\Delta_i-\Delta_j .
\]
In particular $H_{\epsilon\sigma\sigma\epsilon}=v^{-d/2}G_{\epsilon\sigma\sigma\epsilon}$. The others used below have $H=G$. The equations are symmetry under $z,\bar z\mapsto1-z,1-\bar z$ of $(4v)^s H_{\sigma\sigma\sigma\sigma}$, $(4v)^e H_{\epsilon\epsilon\epsilon\epsilon}$ and $(4v)^p H_{\sigma\epsilon\sigma\epsilon}$, together with
\[
 (4v)^p H_{\sigma\sigma\epsilon\epsilon}(u,v)
   =(4u)^p H_{\epsilon\sigma\sigma\epsilon}(v,u).
\]
For the last one, KPS (3.3) has $u^s$ on the right before passing to $H$. Multiplication by $u^{d/2}$ gives the common power $p$.

A primary of dimension $D$ and spin $\ell$ in a reflection-positive ordering contributes a block normalized as
\[
 (4r)^D\sum_{n=0}^\infty\sum_j b_{n,j}\,r^n P_j(\eta),\quad
 b_{0,\ell}=1,\quad b_{n,j}\ge0,\qquad P_j(1)=1.                 \tag{1}
\]
Here $n$ in a sum denotes a level, and $P_j$ is Legendre. The coefficients for matched external dimensions within each pair are denoted by $b_{n,j}(0)$. For $\epsilon\sigma\sigma\epsilon$ they are $b_{n,j}(x)$. For $\sigma\epsilon\sigma\epsilon$ multiply each term of the latter expansion by $(-1)^j$ because interchanging the first two insertions reverses the direction of the inner axis. In particular that sign uses the **state's** spin. Identical pairs have only even $j$ and even-spin primaries.

Here are details justifying (1), including its use for non-identical fields.

* The radial argument for equal fields is in [Hogervorst and Rychkov (HR), arXiv:1303.1111](https://arxiv.org/pdf/1303.1111), eqs. (2.13)–(2.16), Fig. 5 and (3.1)–(3.3), and [Pappadopulo et al., arXiv:1208.6449](https://arxiv.org/pdf/1208.6449), eqs. (5.11)–(5.14), (5.17). For either type of pair, make the radial state using the indicated inner pair and use the reflected bra for the outer pair. In each irreducible conformal family project onto energy $E=D+n$ and spin $j$. Within each copy of spin $j$ the component is a multiple of the unique zonal vector about the insertion axis, by rotations fixing that axis. Its overlap at the two axes, divided by the aligned overlap, is $P_j(\eta)$ by the addition formula. The aligned overlap is a sum of squared norms. The factor from dilations is $r^E$ after the external weights have been removed.
* The scalar-primary leading terms have coefficient $\lambda_{ijO}^2(4r)^D$, directly from the scalar OPE at separation $2r$ and the outer three-point function at separation $2$. At spin $\ell$ a common positive spin normalization can be absorbed in the OPE coefficients. For the pair of identical-pair states $\sigma\sigma,\epsilon\epsilon$, the descendant amplitudes in the same family are proportional to their respective primary couplings with the same proportionality factors. This also follows by the identical quadratic Casimir equation below with the same leading coefficient, even at the shortening point for spinning exchange. Thus the off-diagonal $\sigma\sigma\epsilon\epsilon$ term uses $\lambda_{\sigma\sigma O}\lambda_{\epsilon\epsilon O}$ times precisely the same block. The sign of this product is unrestricted. Degeneracies can be summed in an orthonormal basis.
* The states in (1) have $j\le\ell+n$, $j\ge\max(0,\ell-n)$, with $j\equiv \ell+n\bmod 2$ as in HR (2.15). The spin range follows by adding the $n$ translation indices. The scalar-scalar-spin three-point tensor uses the symmetric traceless power of a single conformal vector. It contains no orientation tensor. This gives the indicated angular parity at level $n$, also seen from the recursion below. No invariance under space inversion of the entire theory is used.
* At any $r'<1$ the aligned sums with the above nonnegative weights converge. Equivalently they are squared norms at insertion radius $\sqrt{r'}$ with separated reflected points. Cauchy–Schwarz gives absolute convergence for the cross term. The signed channel uses the same absolute weights. At $r_*$ all the finite derivatives below are justified by taking an intermediate radius $r_*<r'<1$. Derivatives give at most polynomial factors in $E,j$ and $j\le E$ for the states under consideration. For local analytic convergence one can also use $P_j(\cosh t)=\sum_{k=0}^j c_k c_{j-k}\exp((2k-j)t)$, $c_k=\binom{2k}{k}/4^k$, by the Legendre generating function. The coefficients sum to one. This bounds the angular continuation near $t=0$ by $\exp(j|t|)$, absorbed by the radius slack. These arguments apply equally to subseries and positive spectral integrals.

## 3. A finite exact recurrence and the shortening cases

**Proved.** I give the recurrence to fix all normalizations of the checker. The input is the quadratic Casimir equation, [Hogervorst, Osborn and Rychkov, arXiv:1305.1321](https://arxiv.org/pdf/1305.1321), eqs. (2.3)–(2.7). Double their operator and eigenvalue, so the latter is $C_{D,\ell}=D(D-3)+\ell(\ell+1)$. At $\epsilon\sigma\sigma\epsilon$ their parameters are $a=b=-d/2$. Conjugating the operator by $v^{d/2}$, i.e. applying it to $G=v^{d/2}H$ and dividing by $v^{d/2}$, restores the equal-external derivative terms. For example the coefficient of $\partial_z$ in the one-variable piece becomes $-z^2$. Its extra zeroth-order term before doubling is $-d^2z/(4(1-z))$. The first-order term coupling $z,\bar z$ gives no extra term because the two shifts cancel. The resulting addition to the doubled operator is
\[
 -\frac{x}{2}\left(\frac z{1-z}+\frac{\bar z}{1-\bar z}\right)
   =-4x\,\frac{r((1+r^2)\eta-2r)}{A_-^2}.
\]
The equal-external part is HR (3.6)–(3.12). Its degree-preserving part acts by $C_{E,j}$ on $r^EP_j$. With $G_0=1-r^2$, multiply the entire eigen-equation by $G_0 A_-^2 A_+$. Acting on a term of level $n$, spin $j$, the residual after removing $r^{D+n}$ is
\[
 [\,H_0 c_{n,j}+U(D+n)+Xx\,]P_j
       +V(1-\eta^2)P'_j,\qquad c_{n,j}=n(2D+n-3)+j(j+1)-\ell(\ell+1),
\]
\[
 \begin{aligned}
 H_0&=G_0 A_-^2 A_+,\\
 U&=4r^2(1-2\eta^2+r^2)A_-G_0-2r^2A_-^2A_+,\\
 V&=8r^2\eta A_-G_0,\qquad
 X=-4r((1+r^2)\eta-2r)G_0 A_+ .
 \end{aligned}                                                   \tag{2}
\]
In particular $H_0$ has constant term one and degree eight in $r$. Multiplication and differentiation in (2) use
\[
 \eta P_j=\frac{jP_{j-1}+(j+1)P_{j+1}}{2j+1},\qquad
 (1-\eta^2)P'_j=\frac{j(j+1)}{2j+1}(P_{j-1}-P_{j+1})
\]
with terms having zero multipliers omitted. At target level $n>0$ sum all lower-level contributions to $r^n P_j$, negate, and divide by $c_{n,j}$. For equal pairs one can skip every odd level by the symmetry above. For clarity, the multiplier in (2) itself has odd terms. At $x=0$ the residual before multiplication has even radial powers only for the physical even series. Taking even coefficients after multiplication is then equivalent to multiplying that residual by the even part of $H_0$, which is a unit series. Thus skipping the odd equations is valid. This derives the algorithm in `radial.py`.

**Proved.** For $\ell\ge1,\ n\le\ell$, $c_{n,j}\ge2n(D-\ell+n-2)$. For $n>\ell$ use $n(2\ell+n-1)-\ell(\ell+1)>0$. Only level one with $j=\ell-1$ at $D=\ell+1$ can be singular. With unequal legs $d\ne0$ that primary cannot couple. Indeed the level-one equation would give $0\cdot b_{1,\ell-1}=4x\ell/(2\ell+1)$, impossible for a physical family with nonzero leading coefficient. With identical pairs there is no level one and we compute the short block with the even recursion, including at $D=\ell+1$.

For $\ell=0$, $c_{1,1}=2D$ and $c_{n,j}\ge n(2D+n-3)>0$ for $n\ge2$ if $D>1/2$. A scalar at $D=1/2$ cannot couple to identical scalars. For example its Laplacian vanishes by unitarity, while in a scalar three-point function with one identical field at infinity its dependence on separation would be $|y|^{-1/2}$, which has nonzero Laplacian away from the origin. This is also the endpoint mechanism of [Reehorst, arXiv:2610.20701](https://arxiv.org/pdf/2610.20701), Lemma 14. It follows directly from (2) as well, since $c_{2,0} b_{2,0}=2D/3$ for identical pairs with scalar exchange. We never infer a physical block's sign at a pole just from the cleared sign.

**Computer-assisted (certified).** To keep the polynomial degrees small, guess a common denominator at level $n$ with the factors
\[
  D+\ell+k-1,\quad D-\ell-2+k\ (k\le\ell),\quad
  2D+k-3\ (k\ {\rm even}),\qquad 1\le k\le n .
\]
Use all indicated factors for the mixed block and only even $k$ for identical pairs. They are positive on the domains just explained, with the two excluded poles understood. This guess adds no input from pole recursion. At each step `coefficients` lifts the sources to this common denominator and checks **exact polynomial division**, with all remainders zero, by the primitive part of $c_{n,j}$. The remaining numerical factor is included in a positive integer denominator. The full finite list of coefficients is obtained from (2) with integer arithmetic in $x,D$. The proof of the recurrence only needs equality on the open physical domain and at the nonsingular short cases.


## 4. The functionals

**Proved.** Write $z=(1+h+y)/2,\ \bar z=(1+h-y)/2$, $J=j(j+1)$, and
\[
 T(w)=\log\frac{\rho((1+w)/2)}{r_*},\quad
 L=\log(1-h-y)+\log(1-h+y),\quad
 D_\pm=\frac{T(h+y)\pm T(h-y)}{2\sqrt2}.
\]
The use of complexified $z,\bar z$ only extracts Taylor coefficients at the Euclidean point. The response of the $(m,k)$ component at external leg exponent $a$ on a single radial state, after dropping $(4r_*)^D r_*^n$, is
\[
 [h^m y^{2k}]\exp(aL+\sqrt2 E D_+)\,P_j(\cosh(\sqrt2 D_-)).       \tag{3}
\]
In fact $T'(w)=\sqrt2/((1+w)\sqrt{1-w})$ and $\log(4v)=L$. For the angular polynomial one uses the Taylor series at $1$,
\[
 P_j(1+q)=\sum_{b\ge0}\frac{\prod_{i=0}^{b-1}(J-i(i+1))}{2^b(b!)^2}q^b,
\]
obtained by expanding Legendre's equation. Its terminating factor also makes it correct for $j=0$. A term $E^uJ^v a^w$ costs at least $u+2v+w$ derivatives. Hence above component order $N$ the formal series can be discarded when computing components of order at most $N$, with no analytical approximation.

The labels in `indices(N)` increase by $m+2k$, then by $k$, starting at $(0,0)$. For a weight vector $F$ write $F(a;E,J)$ for its linear combination of (3). A record stores four such vectors in order $A,B,Q,R$. The first three use only odd orders, and $R$ uses all orders $\le N$. A single-correlator record only stores $A$. Denote by $R^\times$ the weights of $R$ multiplied componentwise by $(-1)^{m+1}$. Before imposing any positivity write the two outputs as
\[
 M(E,J)=\begin{pmatrix}
 A(s;E,J)&R(p;E,J)/2\\
 R(p;E,J)/2&B(e;E,J)
 \end{pmatrix},
 \quad W_j(E,J)=(-1)^j Q(p;E,J)+R^\times(p;E,J).                 \tag{4}
\]
For the first three equations we apply the corresponding functional to the odd part, i.e. one half the crossing difference. For the last equation we apply $R$ to the full left minus right side. The crossed substitution sends $(h,y)\mapsto(-h,-y)$, giving precisely $R^\times$. This explains both signs of (4) as well as the half in the off-diagonal entry. The identity contributes
\[
 I=A(s;0,0)+B(e;0,0)+R(p;0,0).
\]
In the single-correlator version replace $M$ by $A(s;E,J)$ and $I$ by $A(s;0,0)$ throughout, and omit $W$.

For each even primary the quadratic form in its two couplings has matrix proportional by a positive factor to
\[
 M^+_{D,\ell}=\sum_{n,j} r_*^n b_{n,j}(0) M(D+n,j(j+1)).
\]
An odd primary contributes its coupling squared times the corresponding positive factor and
\[
 W^-_{D,\ell}=\sum_{n,j} r_*^n b_{n,j}(x) W_j(D+n,j(j+1)).
\]
For scalars the common factor that had been removed is exactly $(4r_*)^D$. For $\epsilon$ and $\sigma$ the *same* coupling is $\lambda_{\sigma\sigma\epsilon}=\lambda_{\epsilon\sigma\sigma}$, so it suffices to test
\[
 M^+_{e,0}+(4r_*)^{s-e} W^-_{s,0}
       \begin{pmatrix}1&0\\0&0\end{pmatrix}\succeq0 .           \tag{5}
\]
This is the combination in [Kos et al., arXiv:1603.04436](https://arxiv.org/pdf/1603.04436), eq. (2.3), with the indicated change of normalization. The basic test involves no ratio scan or assumption on $\lambda_{\epsilon\epsilon\epsilon}$ here. For the additional conditional test see §9.

**Proved.** An exclusion follows from $I>0$, (5), $M^+_{D,\ell}\succeq0$ on all other even primaries, and $W^-_{D,\ell}\ge0$ on all other odd primaries. The scalar continua start at $D=3$, even spinful exchange uses all even $\ell\ge2$, and odd spinful exchange all integer $\ell\ge1$. A single tile instead tests the even continuum and one possible extra scalar in its $e$-interval. Applying the functional gives a strictly positive term plus a sum of nonnegative terms equal to zero, a contradiction. If no relevant even operator couples in $\sigma\times\sigma$, any single tile at the applicable $s$ suffices by itself, since there is no extra term. The verifier requires single-tile coverage at the whole $e=3$ edge. Thus there must be a coupled $\epsilon$, and by hypothesis it is unique.

**Numerical and exact small-case cross-check, independent of the exclusion.** Use a Gaussian scalar of dimension $s$ and its normalized Wick square, of dimension $e=2s$. With $A=u^s,\ B=(u/v)^s$, direct pairings give
\[
\begin{split}
 H_{1111}&=1+A+B,\qquad H_{1122}=1+2(A+B),\\
 H_{2222}&=1+A^2+B^2+4(A+B+AB),\\
 H_{2112}&=(u/v)^{3s/2}\big(1+2v^s+2(v/u)^s\big),\\
 H_{1212}&=u^{3s/2}\big(1+2v^{-s}+2u^{-s}\big).
\end{split}
\]
Here 1 and 2 denote the field and the Wick square. In particular the one-particle contribution to $H_{2112}$ is exactly $2(4r)^s A_-^{-s}$, and the two-particle contributions to the first three functions are in the ratio $1:2:4$. The single-particle term must come from the $\sigma$ family alone. This supplies a check of both the coefficient in (5) and the angular signs. `search/wick_test.py` matches the displayed functions to direct contractions, with all pairings counted from the field multiplicities and with the positions in §2. It also decomposes the different particle sectors back into families through level 10 over the rationals, using the independently expanded $A_-^{-a} A_+^{-b}$ and triangular subtraction with (2). It checks nonnegative primary coefficients, finds only the original primary in the one-particle sector, and tests a further pair of independent Gaussian fields with generic dimension difference. See `output/wick_test.txt`. These examples need not obey the relevance conditions.


## 5. All levels and spins

**Proved.** Every state of positive energy in (1) has
\[
 E\ge j+1/2,\qquad 0\le J/E^2\le1
\]
by the primary unitarity inequalities and $j\le \ell+n$. For a record with threshold $H$, first check (4) **state by state** for $E\ge H$, both signs of $(-1)^j$ for $W$, using the polynomials on the unit square
\[
 u=H/E,\quad v=J/E^2,\qquad
 u^N E^a J^b=H^{a+2b}u^{N-a-2b}v^b.
\]
These $u,v$ are auxiliary variables, distinct from the cross ratios. The test includes the full large-spin and large-dimension limits. The sign of each high state after multiplying by its nonnegative radial coefficient is therefore controlled individually in the appropriate channel, including off-diagonal entries through matrix positivity. This implements a mixed version of the independent-descendant idea after HR (4.5). A related single-correlator polynomial average appears in [Shmalo, Proposition 3.2](https://github.com/yspennstate/ising-light-scalar-exclusion/blob/1cf310414780416b3b1f32f04b89d954aeb13ae1/light_scalar_exclusion.tex).

For ordinary primaries with lower bound $a=3$ for scalars and $a=\ell+1$ otherwise, check the sum for $0\le n\le K=H-a-1$ whenever $a<H$. This involves finitely many spins. For each such spin the grouped positivity test is for all $D\ge a$ (strict at a pole as explained in §3), including levels for which $E$ might already be high. All ungrouped levels have $E\ge H$. For the light scalars take $K=H-1$ in each of their terms, including both sides of (5). This use of $H$ is a division of the exact OPE into groups and single terms. No upper estimate on an OPE coefficient, infinite sum extrapolation or asymptotic fit enters. Positive partial sums of scalar or positive-semidefinite matrix terms remain positive or semidefinite in the convergent limit, with non-strict signs sufficient throughout except for the identity.

## 6. Implementation of the certificates

**Computer-assisted (certified).** The data are in `certificates.jsonl`. Each line starts with `[kind,N,H,[s0,s1,e0,e1],weights]`, with dimensions in units of $10^{-8}$ and integer weights in the convention of §4. Types `s`, `m` and `p` are single, mixed, and mixed with the scalar pole separated. Type `c` adds three integers and type `v` adds five as explained in §9. Every $s,e$ rectangle is closed for the polynomial checks. A pole face is used by continuity of the **polynomial only**.

* `weights.py` builds (3) as a formal rational calculation with one common positive denominator suppressed. A factor $\sqrt2$ is deferred on odd powers of $E$, as $D_\pm,L$ have rational coefficients and the angular series uses even powers of $D_-$. `radial.py` lifts (2) to a common denominator $Z(D)>0$ per table, including the positive integer factor. It sums moments $Z(D)\sum_{n,j} b_{n,j} r_*^n (D+n)^a [j(j+1)]^b$, keeping the two $j$ parities separate for mixed exchange. Every value $r_*^n$ is formed exactly by $(u,v)\mapsto(3u-4v,3v-2u)$ on $u+v\sqrt2$.
* `domains.py` restores the deferred factors, shifts the ordinary dimension variable to $z=D-a$, and combines the moment arrays with the weights. For the odd sector it uses $R^\times+Q$ on even $j$ and $R^\times-Q$ on odd $j$. Each resulting entry is a polynomial in $z$ and its external leg exponent, and additionally $x$ in the odd case. `tail` instead builds the two-variable compactification of §5. The checker stores the two integer parts of $\mathbb Z[\sqrt2]$ as separate arrays. Where bounds are used, $q=2^{384}$ and $h=\lfloor\sqrt{2q^2}\rfloor$ are checked by integer squaring. A rigorous midpoint and radius for $2q(u+v\sqrt2)$ are $2qu+(2h+1)v$ and $|v|$. Only integer arithmetic follows.
* `light.py` explicitly expands the isolated entries in $s,e$, including $p=(s+e)/2$ and $x=(e-s)^2$. The suppressed $2^N$ is common and positive. Single records use just the scalar with $D=e$. In mixed records form the matrix in (5) multiplied by the product of the two positive denominators $Z_e(e)Z_s(s)$. This weights the even numerator by $Z_s(s)$ and the odd numerator by $Z_e(e)$. The identity has its own check.
* For type `p`, `split_null` tests an exact identity for the projected odd numerator before substitution, treating $D,p,x$ as independent. With $Z_s(D)$ containing $2D-1$, write
\[
 \frac{U(D,p,x)}{Z_s(D)}
  =\frac{V(D,p,x)}{Z_*(D)}
    +\frac{(1-4x)^2 W(p,x)}{(2D-1)Z_*(D)} .
\]
Here $Z_*$ is $Z_s/(2D-1)$ times a positive power of two. The code divides by $2D-1$, then checks two polynomial divisions of the remainder by $1-4x$ with zero remainders. It proves $W\ge0$ separately and uses $V,Z_*$ in (5). This handles the approach to $s=1/2$, including $d=1/2$, with the actual endpoint settled in §7.
* To handle $(4r_*)^{s-e}=\exp(cd)$ with $c=\log((3+2\sqrt2)/4)$, `exp_enclosure` checks a rational bracket $c_0<c<c_0+10^{-30}$ by degree-30 Taylor sums and the remainder $3/31!$. The program uses $\exp(1)<3$, immediate from its series. On $|d|\le2$ we have $|cd|<1$. With $L=10^{30}$ the polynomial $\sum_{k=0}^{20}\lfloor L c_0^k/k!\rfloor d^k$ differs from $L\exp(cd)$ by less than $10^{11}$. The explicit inequality in the code adds the mean value bound $6\cdot10^{-30}$, the Lagrange remainder and coefficient rounding, before rescaling by $L$. Both signs of this error are used in the upper-left entry. Positivity at the two resulting matrices suffices by convexity, regardless of the sign of the odd numerator.


### Polynomial sign tests

**Proved.** I spell out the sufficient tests. All exact polynomial manipulations allow nominal degrees larger than the actual degree.

1. If $P(t)=\sum_{i=0}^n c_i t^i$ on $t\ge0$, coefficient nonnegativity suffices, also for the positive-semidefinite cone. For $t\in[a,b]$ this test is applied after $t=(a+bz)/(1+z)$, multiplying by $(1+z)^n$. This is a Bernstein test without division by the positive binomial coefficients. The endpoints are the constant and leading coefficients. `compact` uses translation by one on reversed coefficients. For a half-line test that needs subdivision, `halves` replaces $P$ by $(2+z)^nP(z/(2+z))$ and $P(1+2z)$. These cover $[0,1]$ and $[1,\infty]$. The same rule in either variable handles the square. The accelerated univariate test can subdivide separately for different external corners. This gives signs at each fixed $z$ at all corners, sufficient for the same convexity argument. A failed depth limit rejects the proposed certificate.
2. For each matrix coefficient we use lower bounds $a,b$ on the diagonal and a lower and upper bound $l,h$ on **twice** the off-diagonal. The checks are $a,b\ge0$ and $4ab\ge\max(l^2,h^2)$. Bounds are on polynomials evaluated at the coefficient of interest. An affine bound in two external coordinates can be checked at all four corners because every interior pair is a convex combination with the same weights for all entries. In particular if the two possible extremal off-diagonal matrices pass at every corner, they pass at every point. Subdivision uses only nonnegative linear combinations of the bounded coefficients.
3. For ordinary primaries, `leg_bounds` and `odd_bounds` make such affine bounds. Write $s,e$ as their midpoints plus their half-widths times $S,T\in[-1,1]$. Translate the variable $a$ of (3) to its center and write its change as $bS+cT$, with absolute bound $w=|b|+|c|$. Keep the constant and the linear terms and charge the absolute sum of all higher coefficients times $w^i$. Include the radii on the retained terms. This is done coefficientwise in the nonnegative dimension variable. For $x$ write $d=d_0+fS+gT$, $h=|f|+|g|$. The displacement $x-d_0^2$ has absolute bound $w_x=2|d_0|h+h^2$. Keep its linear part $2d_0(fS+gT)$, paying $h^2$ times the absolute central coefficient of the $x$-linear term. Bound all other discarded terms of bidegree $(i,j)$ by their absolute bounds times $w_x^i w^j$. The variables in `leg_axes` are scaled by $4\cdot10^8$ and $x$ by its square. The affine substitutions in the code account for the common powers of these denominators. The compactified high-state tests only need leg dependence.
4. For the identity and isolated contributions, `external` builds a bivariate Taylor model directly. For any power $s^i$, let $S$ be the matrix whose $i$th column lists the first $k+1$ power coefficients in the centered variable, $S_{\rm max}$ the row of full column sums, and $S_{\rm err}$ the row of omitted sums. All are computed after the same positive scaling and all coefficients before truncation are nonnegative by the binomial theorem. Use $E,E_{\rm max},E_{\rm err}$ for the other dimension. For each midpoint array $M$ and radius array $R$ the retained coefficients are $SME^\top$, and a uniform absolute error bound is
\[
 S_{\rm max} R E_{\rm max}^\top+
 S_{\rm err}|M| E_{\rm max}^\top+
 (S_{\rm max}-S_{\rm err})|M| E_{\rm err}^\top .
\]
This partitions the terms omitted from the midpoint polynomial according to whether the first coordinate was omitted. The triangle inequality and $|S|,|T|\le1$ for the two centered coordinates justify the result. The constant error is carried through the homogeneous chart by binomial coefficients. For (5) the smaller of the two lower bounds on the upper-left entry at each coefficient is used. For the identity, subtracting one additional unit from every homogeneous coefficient before testing nonnegativity gives strict positivity including on the boundary. In the single scalar test this same stronger test is harmless.
5. `verify.py` covers each of four closed frame rectangles by sweeping the first coordinate over all rectangle endpoints, taking only boxes spanning the entire slice and merging their closed second-coordinate intervals. It checks the single gap edge separately. Every accepted recursive external subdivision covers its full closed parent. Record order has no effect.

**Proved.** The above sign calculations, plus convergence, give the stated enclosure for $s>1/2$. No inference of existence for a CFT at any point inside the enclosure is made.

### Implementation of the faster integer path

**Proved reduction, computer-assisted (certified) calculations.** The default checker uses `intops.cpp` compiled locally by `accelerate.py`, with GMP for integer arithmetic. The factors of the recurrence are still determined and all polynomial divisions checked in Python. For a fixed spin and external-pair type the recurrence is independent of both derivative order and external box. `preload` computes up to the largest needed level once. A shorter table uses a prefix, lifting the polynomials to its own denominator. The method `LiftedLevels.advance` visits the required cutoffs $K$ in increasing order. From cutoff $b$ to cutoff $K$ it multiplies every old numerator by $Q_K/Q_b$ and by the ratio of the new and old common integer denominators. Both quotients are exact by nesting. A new entry at level $n$ uses $Q_K/Q_n$ and the ratio with its own integer denominator. With multiple workers one task computes all tables for one spin and pair type, passing them to the parent in memory. The functions `pack` and `unpack` send the integer matrices in row order using a two-byte sign and byte-count prefix per entry, followed by the unsigned magnitude in little-endian order. The length is checked to fit the 15 bits used. No saved tables enter the verification. In `coefficients` the last eight levels of lifted sources are advanced to the current denominator as new factors arrive. This is sufficient by (2).

`build` translates the lifted numerators to $z=D-a$ before taking moments. At a fixed level it starts from the polynomials themselves, multiplies each successively by its $J$ to give each angular power, and adds them by state parity. Each next energy power is obtained by multiplying the sum by $z+a+n$. For a fixed angular power and a fixed power of $x$, the code visits coefficients in increasing degree in $z$, using $p_{k,u}=p_{k-1,u-1}+(a+n)p_{k,u-1}$ for the coefficient at $z^k$ with energy exponent $u>0$. The negative-index coefficient is zero and `prev` holds the old coefficient during this update. If $r_*^n=u+v\sqrt2$, add the two integer components with multipliers $(u,v)$ or, for the deferred $\sqrt2$, $(2v,u)$. All arithmetic is exact. The routine `product` is ordinary matrix multiplication with `mpz_addmul`. This is also used in `sandwich` for larger products in the bivariate Taylor model.

A centered substitution of degree $n$ multiplies each coefficient of index $j$ by $d^{n-j}$ and then for $k=n,n-1,\ldots,1$ adds coefficient $j$ times $a$ to coefficient $j-1$ for $j=k,k+1,\ldots,n$. This is the triangular Taylor shift by successive Horner steps for $d^n P((a+t)/d)$. The two axes used by `bound_odd` are the leg exponent and $x$. The total error of item 3 above is accumulated by Horner in their displacement bounds.

**Proved interval reduction for the ordinary odd projections only.** The integer projections have two shortcuts using reduced precision with rigorous bounds. All rounding losses are bounded as follows. Use $q,h$ from the square-root enclosure in §6, $v=4\cdot10^8$, and let $p_0,b,c$ be the scaled center and signed changes in the leg variable $p=(s+e)/2$ from `leg_axes`. Put $w=\max(1,|b|+|c|)$, so $p=(p_0+w t)/v$ with $t=(bS+cT)/w$, $|t|\le1$. Let $k$ index a parity and monomial $E^uJ^j$, and $d_k=u+2j$. Write $U_0,U_1$ for the shifted integer moment tables including the deferred square roots. Let $W$ stack the polynomial weights $R^\times+Q$ and $R^\times-Q$ in that order. Use the scales
\[
 \mathcal M_{ik}=16^{N-d_k}\,2q(U_0+\sqrt2\,U_1)_{ik},\qquad
 \mathcal V_k(t)=16^{d_k}v^N W_k((p_0+wt)/v) .
\]
Here $i$ is the power of $x$, and we describe one power of $z=D-a$ at a time. The total scale on every product is $16^N 2q v^N$, independent of $k$. The factors of 16 balance the sizes of the columns. The polynomial $\mathcal V$ has integer coefficients.

1. In `compress`, replace $2q\sqrt2$ by $2h+1$, obtaining integer midpoint entries $M$. Choose a power of two $S_z\ge1$ so $\widehat M=\operatorname{trunc}(M/S_z)$ fits in 144 bits in magnitude. Entrywise,
\[
       |\mathcal M_{ik}-S_z\widehat M_{ik}|\le R_z,\qquad
       R_z=\max_{i,k} 16^{N-d_k}|(U_1)_{ik}|+S_z-1 .
\]
This follows from the square-root bracket and integrality before truncation. The maximum includes *all* $x$ powers in the original table for this power of $z$.
2. In `shorten_weight` use an analogous common power of two $P$ for the coefficients of $\mathcal V$, with truncation toward zero to 144 bits. For the resulting $\widehat V$ compute $A=\sum_{k,j}|[t^j]\mathcal V_k|$ and $B=\sum_{k,j}|[t^j] (\mathcal V_k-P\widehat V_k)|$ exactly.
3. Only trailing powers with all-zero rounded coefficients are dropped in either array. Compute the signs on $S_zP\widehat M\widehat V$ as a polynomial in $x,t$, with item 3 of the preceding subsection and $|t|\le1$. To the error for each power of $z$ **add**
\[
       (R_z A+S_z 2^{144}B)\sum_{i=0}^K X^i,
       \qquad X\ge \max_{\text{box}}|x| .
\]
Here $K$ is the original maximum power index and $X$ is the absolute center plus the displacement bound. An integer upper bound on the sum is obtained from $a_0=1$ by $a_{k+1}=1+\lceil X a_k\rceil$, by induction since $X\ge0$. This is the triangle inequality on $(\mathcal M-S_z\widehat M)\mathcal V+S_z\widehat M(\mathcal V-P\widehat V)$. The uniform error is multiplied by $v^{2m}$ to match the common scale of the subsequent substitution in $x$, for rounded degree $m$. All coefficients, including the error, receive the same additional factor $w$ when undoing the normalized variable $t$. Thus all four external corner lower bounds are integers with a common positive scale **independent of $z$ degree**. One must restore $S_z$ before the univariate sign test.

**Proved bound using the quadratic terms.** In case the affine lower bound in step 3 is too weak the checker can retain total degree two. Here are the details of `quadratic_odd_bounds`. Write the displacement of the scaled leg exponent as $P=bS+cT$ so $t=P/w$. Let $d$ be the scaled center of $e-s$, $D'=fS+gT$ its scaled displacement and $h'=|f|+|g|$. Thus $v^2x=d^2+X$, $X=2dD'+D'^2$ and $|X|\le h'(2|d|+h')$. After the same integer shifts and restoring scales, `bound_odd` in quadratic mode and `interval_odd` lower-bound the coefficient at each $z$ degree by
\[
       A+B t+C X+ E t^2+ G X t+ H X^2 .
\]
Here $A$ already deducts the rounding error above and the sum of absolute values of all higher terms with the stated bounds on $t,X$. These six letters are local coefficients. To get a polynomial of degree at most two in $S,T$, use
\[
 \begin{split}
    &A-h'^2\big(|G|+(4|d|h'+h'^2)|H|\big)
       +B t+2dC D'\\
    &\qquad + E t^2 + 2dG D't+(C+4d^2 H)D'^2 .
 \end{split}
\]
Indeed the two omitted terms are $G D'^2 t$ and $H(4d D'^3+D'^4)$. Multiply by $w^2$ and take the nine bidegree-$(2,2)$ Bernstein coefficients on $[-1,1]^2$. The control vectors for $1,S,S^2$ are $(1,1,1),(-1,0,1),(1,-1,1)$ respectively, with the same rule for $T$. For each pair of control indices, test the resulting polynomial in $z\ge0$ with the same univariate positivity test. As with the affine test, the nonnegative powers of $z$ justify combining the coefficientwise bounds, and interpolation by the nonnegative external basis gives positivity everywhere. This procedure can be applied separately on subboxes. If interval shortcuts do not suffice, full-precision projection is available.


**Proved, ordinary even projections.** On this side the table has just $i=0$ and one parity. The same compression can be applied without the $x$ shift. Use the legs $s$ for a single correlator and $s,e,p$ for a matrix. Write each as $(a+bS+cT)/v$ with its own center $a$ and radii $b,c$ in `leg_axes`. In `shorten_even` use $w=\max(1,\max_{\rm legs}(|b|+|c|))$ and $t=(bS+cT)/w$. For the centered weights use one common power of two $P$ for the whole matrix. Apply the error $R_z A+S_z 2^{144} B$ separately to each leg, with the sums $A,B$ for that leg alone. For the affine test, retain only the constant and linear terms in $t$. Bound the rest in absolute value by the sum of magnitudes, since $|t|\le1$. Multiplication by $w$ clears the last denominator in the affine corner values. Return lower bounds on the diagonal terms and both bounds on twice the off-diagonal as in the original sign test. The whole matrix has the same positive scale $w 16^N 2q v^N$. The shifted spin-two test in the wider-window supplement still uses the full projection for spin two.

A second test keeps the quadratic term of the same centered weight product as well. Deduct only the cubic and higher magnitudes in addition to the unchanged rounding errors, and use both signs of the total error for the off-diagonal. For each pair of control indices $i,j\in\{-1,0,1\}$ use
\[
 w^2,\qquad w(bi+cj),\qquad b^2(2i^2-1)+2bcij+c^2(2j^2-1)
\]
for the controls of $w^2(1,t,t^2)$ respectively. This uses the same external Bernstein basis as in the ordinary odd step. The loss on each leg gets the factor $w^2$. Thus all bounds for a given control have the same positive scale $w^2 16^N 2q v^N$. At that control the line test suffices, since PSD matrices form a convex cone and external interpolation uses nonnegative weights. The test can be made on subboxes.

**Proved, univariate subdivision.** `shorten_line` can divide the entire coefficient array in a univariate sign check by one common power of two and use integer floors on the lower polynomials. In the two off-diagonal slots take coefficientwise minima and maxima first, then round down on the minimum and up on the maximum. This can only widen the enclosure, since all powers of the univariate argument are nonnegative. Thus a pass suffices. The unrounded test is repeated if necessary. No choice of the bit counts or subdivision depths is a mathematical assumption. Failure to prove a sign at the depth limit does not certify the region.


**Proved interval reduction for the isolated odd numerator.** For $N\ge13$ the GMP checker may instead form a lower polynomial for this numerator before `conv_odd`. The exact pole identity for `p` does not use this shortcut. Write $z=D=s$, not shifted, in the definition of $\mathcal M$. Use 224 bits in step 1 above. The input weights here remain exact, with
\[
 V_k(p)=16^{d_k}W_k(p).
\]
On the full external box use
\[
  T\ge\sum_{k,j}|[p^j]V_k|\, p_{\max}^j,\qquad
  A\ge\sum_{i=0}^{K}x_{\max}^i,
  \quad p_{\max}=(s_1+e_1)/2,\quad x_{\max}=(e_1-s_0)^2 .
\]
In these formulas the endpoints are in physical units and $e_0>s_1$ on all mixed tiles, enforced in `unpack`. The program obtains both bounds by Horner iteration with ceilings. For each $z$ power separately, subtract $R_z AT$ from the constant term in $x,p$ of $\sum_{ik} x^i S_z\widehat M_{ik}V_k(p)$. By the entrywise error bound and triangle inequality this gives a lower polynomial for the scaled projected coefficient throughout the box. Now divide all coefficients by $2q16^N$, rounding **down** to integers. All variables $x,p,z$ are nonnegative. Hence the result is a lower bound for the original projected numerator, in the original units. Its $\sqrt2$ component is set to zero. Substitution in the top left of (5) preserves sufficiency because the exact multiplier there is positive, and the same two-sided exponential error is applied to the lower polynomial. The full-precision test is available as a fallback.


If either shortcut fails the checker can recompute the full table and use the original interval bounds. The accelerated path may free the large unrounded tables between preprocessing and checking. With `N3_NO_GMP=1` the Python path uses the full tables only. Neither path uses a floating-point rounding mode.

## 7. The lower endpoint of the initial window

**Proved.** There is a direct proof at $s=1/2$. Unitarity makes $\partial^2\sigma$ null. For instance its level-two norm is proportional to $s(s-1/2)$ by commuting the special conformal generators through the translations, or one can use scalar shortening as in Reehorst Lemma 14. For any nonidentity scalar in $\sigma\times\sigma$ with nonzero coupling, the harmonic three-point function with that scalar at infinity has exponent $D-1$. Thus $D-1$ is $0$ or $-1$, requiring $D=1$. In particular, in the four-identical-scalar correlator as a function of $x$, the only singularities at fixed distinct $y,z,w$ are the identity poles. Subtract
\[
 \frac1{|x-y||z-w|}+\frac1{|x-z||y-w|}+\frac1{|x-w||y-z|}.
\]
The difference is harmonic and bounded near each puncture, by the OPE and spin bounds. Hence the singularities are removable. The difference vanishes at infinity, so it vanishes identically. At $x=y$ the nonsingular constant term is $2/(|y-z||y-w|)>0$. Only a dimension-one scalar can account for it, since there are no identity descendants at level one. Thus $\epsilon$ exists, $e=1$ and $\lambda=\lambda_{\sigma\sigma\epsilon}$ satisfies $\lambda^2=2$. This argument needs no computer calculation.


Now hold $y,z,w$ distinct and examine $\langle\sigma(x)\epsilon(y)\sigma(z)\epsilon(w)\rangle$ as a harmonic function of $x$ off those points. According to the OPE its simple poles are precisely the terms on the right of
\[
 \langle\sigma(x)\epsilon(y)\sigma(z)\epsilon(w)\rangle
 =
 \frac{1}{|x-z|\,|y-w|^2}
 +\frac{\lambda^2}{|x-y|\,|y-w|\,|z-w|}
 +\frac{\lambda^2}{|x-w|\,|y-w|\,|z-y|}.
\]
At $z$ the identity fixes the coefficient, at $y,w$ the exchange of $\sigma$ does. The difference has removable singularities by boundedness from the OPE and vanishes at infinity, proving the equality. Take its spherical mean near $y$ after subtracting the singular term there. The displayed answer has limiting value $(1+\lambda^2)/(|y-z|\,|y-w|^2)>0$. But a constant spin-zero term in the $\sigma\times\epsilon$ expansion would need an odd scalar of dimension $3/2$. The level-one descendant of $\sigma$ has spin one and zero spherical mean. All other possible exchanged states have dimension strictly above $3/2$. This contradicts the hypothesis. Thus $s=1/2$ has been dealt with independently of any cleared certificate.


## 8. What can the single correlator do?

**Proved, obstruction for finite Euclidean derivative data.** Fix any $1/2<s<1$ and set $e=2s$. For *each* finite collection of crossing tests consisting of values and finite jets on Euclidean configurations in the common open domain of radial convergence (both radii strictly between zero and one), there are positive single-correlator OPE data satisfying those tests exactly, with a **strictly positive** spin-two coefficient at $D=3$, and only one scalar of dimension below $3$ besides the identity. The rest of the data can equal those of generalized free field except for finitely many dimension-$2s+2+2n$ spin-two coefficients. The strength of the stress-tensor coupling in this statement can depend on the tests. In particular the four-identical-scalar bootstrap cannot exclude the whole generalized-free curve by any such finite test, even with nonzero stress coupling and allowing arbitrarily many derivatives. This applies at each endpoint of N1.

Here the single-correlator hypotheses mean the restrictions visible in $\sigma\times\sigma$, including an unrestricted positive stress coupling. The number of relevant odd scalars elsewhere in the CFT is invisible to that expansion. The statement does **not** supply a CFT, or even a single choice of stress weight surviving all orders of crossing. One cannot use generalized free field itself as an exact counterexample with a stress tensor.

**Proof.** The generalized free four-point function $1+u^s+(u/v)^s$ has positive weights on $(2s+\ell+2n,\ell)$ for every even $\ell\ge0$ and $n\ge0$, with no other nonidentity primaries in the OPE. Compare [Henriksson and van Loon, arXiv:1801.03512](https://arxiv.org/pdf/1801.03512), (2.8)–(2.10), where all the required factors are positive at $d=3,\ s>1/2$. A direct argument avoiding the coefficient formula follows. Use the Gaussian scalar of dimension $s$ with Wick correlators. Its one-particle radial kernel is $(1-2x\cdot y+|x|^2|y|^2)^{-s}$. For $r=|x||y|$ and $\eta=\widehat x\cdot\widehat y$, the coefficient of $r^m P_{m-2k}(\eta)$ is
\[
 \frac{(2(m-2k)+1)(s)_{m-k}(s-1/2)_k}{k!\,(3/2)_{m-k}},
 \qquad 0\le k\le\lfloor m/2\rfloor.
\]
This follows by substitution in $(m+1)C_{m+1}=2(m+s)\eta C_m-(m+2s-1)C_{m-1}$, from differentiating the kernel in $r$, with $C_{-1}=0,C_0=1$ and the Legendre multiplication formula. The Pochhammer notation is rising. Thus the degree-$m$ translation descendants have a positive definite Gram form on the whole symmetric tensor power, by harmonic decomposition. The Gaussian two-particle sector is its symmetric tensor square. At each fixed energy primary projection is quotient by the descendants generated by total translations, since special conformal generators are their adjoints. In polynomial variables for the two sets of translations $P_1,P_2$, quotienting sets $P_1+P_2=0$ and leaves the even polynomials in the relative vector. Indeed in sum and difference variables the exchange-invariant polynomials are even in the difference, and the kernel of restriction to zero sum is the ideal generated by the sum components. At even degree $m$ this leaves once each spin $m,m-2,\ldots,0$. The projected two-field state, with one field at zero and the other at $x$, has degree-$m$ part proportional to $(x\cdot(P_1-P_2))^m$ in this quotient. Its rotations span the full degree by polarization, so every listed primary has nonzero coupling. The vacuum and these two-particle states exhaust the Wick product of two fields.

Let $F(D)$ denote the vector of tested crossing differences for spin two, dividing its block by $4^D$. This positive normalization is immaterial. I claim
\[
 F(3)\ \in\ \operatorname{span}_{\mathbb R}
       \{F(2s+2+2n): n=0,1,\ldots\}.                         \tag{6}
\]
We need the dependence on complex $D$ just for this analytic argument. For $\operatorname{Re}D\ge3$ solve the equal-leg even recurrence at $\ell=2$, and write $f_n(\eta)=\sum_j b_{n,j}P_j(\eta)$. It is regular there. Here is a uniform bound, so analytic continuation of a full block is justified, beyond that of each coefficient.

Use the **uncleared** HR equation (3.7). For a shift $2m>0$ its degree-raising term on $r^{D+k}f_k$ after dropping the power of $r$ is
\[
 4\left\{-(D+k)(T_{2m}(\eta)+1/2) f_k+
  (1-\eta^2)U_{2m-1}(\eta) f'_k\right\},
\]
where $T_i(\cos t)=\cos(it)$ and $U_i(\cos t)=\sin((i+1)t)/\sin t$. Expand the denominator in HR (3.7) as the geometric generating function of $U_i(2\eta^2-1)$ to obtain this expression. In $L^2[-1,1]$,
\[
 \|\sqrt{1-\eta^2} f_k'\|\le \sqrt{(k+2)(k+3)}\,\|f_k\|
\]
by integrating Legendre's equation by parts and using the degree bound. Since $|T_i|\le1$ and $\sqrt{1-\eta^2}|U_i|\le1$, the raising term has norm at most $10(|D|+n)\|f_k\|$ for $k\le n-2$. Meanwhile, for even $n\ge2$,
\[
 |c_{n,j}|\ \ge\ \tfrac15 n(n+|D|).
\]
In fact its real part is at least $n(n+2\operatorname{Re}D-6)\ge(2/5)n(n+\operatorname{Re}D)$, and the imaginary part is $2n\operatorname{Im}D$. Inverting in the orthogonal Legendre basis yields $\|f_n\|\le(50/n)\sum_{k<n}\|f_k\|$. The partial sums of the norms grow at most like $\prod_{i=1}^n(1+50/i)=\binom{n+50}{50}$. The cases $f_0=P_2$ and odd levels zero initialize this bound.

For fixed derivative order the Legendre polynomials and their derivatives on the real angular interval are polynomially bounded in $j$. This follows by differentiating the generating function in $\eta$ and majorizing each of its two binomial factors by the series at angle zero. Orthogonality, $\|P_j\|^2=2/(2j+1)$, now converts the last bound into polynomial bounds for angular derivatives. On a compact subset with $0<r<1$ in each channel the factors $r^{D+n}$ give normal convergence and at most polynomial growth in $|D|$ after taking the finite jets. The conclusion holds as well for independent $z,\bar z$ derivatives on the diagonal by the analytic coordinate formula in (3). Thus $F$ is holomorphic on $\operatorname{Re}D>3$, polynomially bounded there and continuous to $D=3$, where the recurrence gives the physical short block.

Let a linear form kill the vectors on the right of (6). Its response, divided by a sufficiently high power of $1+D$, is bounded and holomorphic on this half-plane. For any real $D_0>3$, map the half-plane to the disk by $w=(D-D_0)/(D+D_0-6)$. At the prescribed zeros $w_n$, $\sum_n(1-|w_n|)=\infty$. A bounded holomorphic disk function with those zeros vanishes at zero. Indeed divide by any finite product of the factors $(w-w_n)/(1-\overline{w_n}w)$ and apply the maximum principle on circles tending to the unit circle. Its original value at zero has modulus at most the sup norm times $\prod |w_n|$ for that finite list, which tends to zero. This proves vanishing at every $D_0>3$, hence at $3$ by continuity. Finite-dimensional linear algebra proves (6).

Express $F(3)$ as a finite linear combination as in (6). Add a sufficiently small positive multiple of $F(3)$ to the Wick data and subtract that multiple of the combination. The coefficients at the finitely many affected operators were all strictly positive, so they stay positive. This proves the finite-test obstruction including the stress term. It leaves open constraints requiring a uniform lower bound on the stress coefficient, truly infinite crossing, or additional correlators. In particular the mixed test above can distinguish $\sigma\times\epsilon$, where the Wick construction has extra odd content.


### Tests extending up to the OPE limits

**Proved.** In fact the obstruction with fixed tower dimensions for $1/2<s<1$ includes a class of tests probing the entire Euclidean interval up to both ends. Use the crossing residual $v^s G(u,v)-u^s G(v,u)$ with $\bar z$ the conjugate of $z$. For any finite $M>0$ put
\[
 K_M=\{0\le\Re z\le1,\ |\Im z|\le M\},\qquad
 h(z)=\min(|z|,|1-z|).
\]
Allow any finite list of real linear tests bounded in a norm
\[
  \max_{|\alpha|\le m}\sup_{z\in K_M\setminus\{0,1\}}
               h(z)^{|\alpha|}\big|\partial^\alpha f(z)\big|
\]
for some finite $m$, where derivatives are in the two real coordinates. The functions used here have continuous extensions of the weighted derivatives to the two endpoints. In particular one can use *any* finite signed measure against the crossing residual on the whole closed diagonal $0\le z\le1$, or integrals of weighted derivatives. A prescribed finite cutoff on the altered tower can again be imposed. This assertion tests the summed crossing difference. It needs no interchange of an infinite OPE with an endpoint test.

To prove this stronger statement, set $M_n=\sup_{[-1,1]}|f_n|$ in the preceding spin-two calculation. For $\Re D\ge3$ I claim
\[
             M_n\le C (1+|D|)^{50}(n+1).                     \tag{6a}
\]
First, any real trigonometric polynomial $p$ of degree at most $q>0$ satisfies $p^2+(p'/q)^2\le\|p\|_\infty^2$. For if at one point $p'$ is too large and positive, compare with a degree-$q$ sinusoid of amplitude just above the sup norm, with matching value there and positive slope still smaller than $p'$. The difference has opposite signs at every consecutive pair of extrema of the sinusoid. The increasing arc containing the point has at least three zeros because of the sign of the slope difference there. This exceeds $2q$ zeros on the circle, impossible by multiplying the Laurent polynomial by the $q$-th power. Negation handles the other sign.

Put $g(\theta)=f_k(\cos\theta)$. In the level-raising term displayed above, the two terms involving $k\cos(2m\theta)g$ and $\sin(2m\theta)g'$ together have absolute value at most $(k+2)M_k$. Indeed rotate their sum to be real and apply the preceding inequality to the real part of the same rotation of $g$, of degree at most $k+2$. This estimate concerns only the $k$ part of $D+k$. Including the other terms, the source from level $k$ is bounded by $(6k+8+6|D|)M_k$.

On the other hand the left hand operator on $f_n$ is
\[
    n(2D+n-3)-6-(1-\eta^2)\partial_\eta^2+2\eta\partial_\eta .
\]
At a maximum of $|f_n|$, rotate to a real nonnegative value and take real parts. The differential part is nonnegative, also at either endpoint by its first-order term. The real part of the constant multiplier is at least $n^2$ for $n\ge2$. Thus for even $n>0$, writing $b=|D|+4/3$,
\[
 M_n\le\frac{6}{n^2}\sum_{k<n}(k+b) M_k,\qquad
 S_n=\sum_{k\le n}(k+b)M_k\le(1+6/n+6b/n^2) S_{n-2}.
\]
The rough $L^2$ estimate above gives $M_k\le C(k+1)^{51}$ by Cauchy–Schwarz in the Legendre basis and $|P_j|\le1$. Take $n_0$ the first even integer at least $b$. Then $S_{n_0}\le C b^{53}$. From $n_0$ to any even $n>n_0$ the product of the factors is at most $(n/n_0)^3\exp(3b/n_0)$ by comparison of both decreasing sums with integrals of step two. This proves (6a), including the initial range by the rough estimate.

For the block divided by $4^D$, the aligned majorant from (6a) is at most
\[
 C(1+|D|)^{50}\,r^{\Re D}(1-r)^{-2}.
\]
Here $1-r\ge 2\Re\sqrt{1-z}/|1+\sqrt{1-z}|^2\ge c_M|1-z|^{1/2}$ and $r\le|z|$. With the leg $v^s$ the bound is therefore $C_M(1+|D|)^{50}|z|^3|1-z|^{2s-1}$. It vanishes at both ends for each fixed $D$.

For clarity this last estimate holds up to an enlarged constant on independent complex disks in $z',w'$ around $z,\bar z$ with radii $h(z)/(8(1+|D|))$. Indeed $1-z'$ and $1-w'$ retain arguments of absolute value at most $3\pi/4$, giving the same estimates for $R=\max(|\rho(z')|,|\rho(w')|)$ in place of $r$. Take $L,t$ the half-sum and half-difference of the local logarithms of the two $\rho$'s, conjugate at the centers. The derivative of $\log\rho(z')$ is $1/(z'\sqrt{1-z'})$, so $|\Im L|\le C_M/(1+|D|)$ by the radii and $\max(|z|,|1-z|)\ge1/2$. Also $|f_n(\cosh t)|\le M_n\exp((n+2)|\Re t|)$ by the maximum principle applied to the Laurent polynomial in $e^t$ after removing its pole at zero or infinity. Thus $|e^{(D+n)L} f_n(\cosh t)|\le C_M M_n R^{n+\Re D}$, since $\Re L+|\Re t|=\log R$. The two powers in the leg have product of modulus at most a constant times $|1-z|^{2s}$.

Cauchy's inequalities now bound the weighted real derivatives with only a further polynomial factor $(1+|D|)^m$. Interchange $z$ and $1-z$ for the crossed term. These estimates give holomorphy in $D$ for the tested functions, for example by applying the Cauchy formula in $D$ to each weighted derivative with the same local uniform bounds. Continuity to $D=3$ follows from the bounds vanishing at the endpoints uniformly on bounded $D$ sets and normal convergence away from them. Therefore the half-plane argument for (6) applies unchanged. The initial Wick residual is identically zero. Finite changes add just a finite linear combination of the tested functions, so this argument does not assume uniform OPE convergence at an endpoint.

**Numerical diagnostics.** `search/endpoint.py` tests the trigonometric, recurrence, maximum principle and strip estimates on sample real and complex dimensions through level twelve. See `output/endpoint.txt`.


**Proved.** There is also an explicit approximation theorem for the **uniform** error, with no predetermined list of tests. At stress weight $p\downarrow0$ one can attain error $O(p/|\log p|^3)$ in the full strip norm just defined by changing $O(|\log p|)$ Wick weights in spin two, each by a relative amount at most $\sqrt p$. The changes can again all be made above any fixed cutoff. See [INTERPOLATION.md](INTERPOLATION.md), (I1)–(I3), for the proof, including a lower bound on the original weights. This complements the exact finite-dimensional span argument. Neither assertion gives a fixed positive stress strength for full crossing.

### Consequences for the extent of an initial window

**Proved.** For the single correlator, every finite exclusion by the above tests must still allow the entire initial $s$-range on the diagonal $e=2s$ in N1. In particular even a strict sign required at $T$ instead of at the identity cannot rescue such an exclusion. The same span argument works for any finite collection of continuous linear functionals bounded in terms of finitely many derivatives on compact sets inside the common convergence domain. The normal convergence and polynomial bound in §8 were uniform on each such compact set. This goes beyond the continuity observation for the stress matrix in KPS §3.4, following (3.20), since it produces exact finite primal data with positive stress weight.

**Proved, including a quantitative limitation on weaker gaps.** The non-stress spin-two tower used here starts at $2s+2$. The entire construction still meets $\Delta_{T'}\ge g$ for any $g\le 2s+2$. All other nonidentity primaries in the four-identical-scalar OPE (apart from the added stress term) have twist at least $2s$. Thus the obstruction also tolerates a gap of $2s$ in that twist. At the N1 upper endpoint $s=0.5405$, for instance, no such finite test can even exclude $(0.5405,1.081)$ with $\Delta_{T'}\ge3.081$. This follows from exact support of the adjusted data and says nothing about the sufficiency of a larger gap.

**Proved, scope.** If the condition on the stress term is completely omitted, the original Wick data themselves give a single-correlator solution for *all* orders. For the N3 assumptions the stress condition is present, so the argument with the adjusted data addresses finite tests, and more generally the class of continuous functionals just described. Extending it to simultaneous full crossing and positive stress exchange remains open here.

**Proved.** There is also a limitation for widening the window with these *mixed* crossing tests. For $1\le s<3/2$, Wick correlators of $\sigma$ and $\epsilon={:\!\sigma^2\!:}/\sqrt2$ have just the required relevant scalar content, since all other nontrivial particle sectors have dimension at least $3s$, and non-leading two-particle scalar primaries have dimension at least $2s+2$. Here $e=2s$. The Wick data have no stress term. But each finite set of these mixed tests can again accommodate a positive stress term, even with the scalar Ward ratio $\lambda_{\epsilon\epsilon T}/\lambda_{\sigma\sigma T}=2$ (KPS §3.4 before (3.24)). Indeed, in the expansion of $\epsilon(x)\epsilon(y)$ the two-particle term is
\[
 2|x-y|^{-2s}{:\!\sigma(x)\sigma(y)\!:}.
\]
For the same two-particle primary in the two identical pairs the stripped three-point coefficients therefore have ratio two. The even spin-two tower in §8 carries the common outer product of $(1,2)$ with itself. Use that outer product for the stress term too. For all tested equations at once the corresponding spin-two response $F(D)$ is a vector of finite tests of the equal-leg block with fixed kinematic factors. This includes the off-diagonal equation. The same half-plane proof puts $F(3)$ in the real span of the tower, and the adjustment of finitely many positive weights leaves the other channels untouched. The scalar three-point coefficients are unchanged. This is a statement about finite crossing tests only. It explains an obstacle to reaching the upper endpoint $1.1$ of issue #6652 with this mixed approach and no extra spin gap. It gives no optimality claim for the actual starting window used here.


### Allowing continuous tests of the complexified functions

**Proved.** There is a stronger finite-test obstruction. Let
\[
 \Omega=\mathbb C\setminus((-\infty,0]\cup[1,\infty)).
\]
Allow independent arguments $z,w\in\Omega$, with $w$ replacing $\bar z$. Take *any finite set* of real linear tests of the analytic crossing functions that are continuous for uniform convergence on compact subsets of $\Omega^2$. For each of the two Wick examples above, the tests still admit positive data with a strictly positive stress contribution. For this extension I allow adding some new spin-two dimensions. Apart from the stress term I can arrange **all changes above any specified finite energy**, preserving every low-lying Wick coefficient. The number and sizes of the changes can depend on the tests. The condition of continuity here is significant. Compare the distinction between convergence in the interior and swapping a sum through a functional at the cuts in [Qiao and Rychkov, arXiv:1705.01357](https://arxiv.org/pdf/1705.01357), §§2–4, especially (3.1), discussed there in one dimension.

**Proof of the analytic estimate.** Use the branches continued from $0<z,w<1$. With $a=\rho(z), b=\rho(w)$ define
\[
 L=(\log a+\log b)/2,\qquad t=(\log a-\log b)/2,\qquad R_0=\max(|a|,|b|)<1 .
\]
The disk inequality follows by writing $\rho=(1-\sqrt{1-z})/(1+\sqrt{1-z})$ with positive real part of the square root. Neither $\rho$ is on the nonpositive real axis by the inverse map $z=4a/(1+a)^2$. Hence $|\Im L|<\pi$. For the spin-two family normalized by division by $4^D$, the radial terms now use
\[
 \left|e^{(D+n)L}P_j(\cosh t)\right|
 \le R_0^{\Re D+n} e^{2|\Re t|+|\Im L|\,|\Im D|} .
\]
This follows from the positive exponential expansion of $P_j$ in §2, $j\le n+2$ and $\Re L+|\Re t|=\log R_0$. With the §8 polynomial norm bound for the coefficients this proves locally uniform convergence. The crossed expressions have the same estimate with $1-z,1-w$. For real physical dimensions in a full Wick OPE, using $j\le D+n$ instead gives the majorant by the aligned expansion at $R_0$ for each channel. This proves compact convergence of the full sums as well. Their analytic crossing follows from the Wick formula, or by analytic continuation from Euclidean configurations (the coordinates $\Re z,\Im z$ there complexify to an invertible linear change of $z,w$).

Let $F(D)$ again be the vector of tests of the normalized spin-two contribution. In the mixed case use the common matrix from $(1,2)$ as above. Continuity of each linear test bounds it by a constant times a sup norm on a compact set, by taking the finite union of the compacts defining a neighborhood of zero. Real tests can be extended complex linearly from functions real for real $z,w$ by splitting $g$ using the involution $g^\#(z,w)=\overline{g(\bar z,\bar w)}$. The real and imaginary parts under this splitting are $(g+g^\#)/2$ and $(g-g^\#)/(2i)$. This only adds reflected compacts to the estimate. Equivalently one may restrict real linear tests on all analytic functions to this real form before complexifying. Local uniform convergence, including in the complex parameter $D$, permits the tests to be applied to the analytic series. Therefore, for every real linear combination $f$ of the entries,
\[
        |f(D)|\le C(1+|D|)^M \exp(\tau|\Im D|),
        \qquad \Re D\ge3,\quad \tau<\pi .                       \tag{7}
\]
Indeed one may take $\tau$ to be the maximum of the absolute arguments $|\Im L|$ in either channel on the finitely many compacts. The function is holomorphic in the interior and continuous up to $D=3$.

**Proof of uniqueness.** Suppose that $f$ vanishes to order at least two at all sufficiently large $D_n=2s+2+2n$. Then $f$ vanishes identically. Here is the half-plane zero count to justify the strict constant in this assertion. Otherwise choose $c>3$ so the imaginary axis has no zeros of $g(z)=f(z+c)$. Such a choice is possible by discreteness. Choose a small $r>0$ so the closed radius-$r$ disk is zero-free. On a right half-annulus $r<|z|<R$, with no zeros on the outer semicircle, use
\[
 u(z)=\Re(1/z-z/R^2),\qquad v(z)=\log|g(z)|.
\]
The first function is positive in the interior, harmonic and zero on the straight boundary and the outer arc. Integration by parts of $u\Delta v-v\Delta u$ gives
\[
 \begin{split}
  2\pi\sum_{\zeta} m_\zeta u(\zeta)
  &=\int_{r<|y|<R}\left(y^{-2}-R^{-2}\right)v(iy)\,dy\\
  &\quad+\frac{2}{R}\int_{-\pi/2}^{\pi/2}
       v(Re^{i\theta})\cos\theta\,d\theta+O(1).
 \end{split}                                                     \tag{8}
\]
The sum is over the interior zeros with multiplicity. Indeed, excise a small circle around each zero. There $v=m_\zeta\log|z-\zeta|$ plus a smooth harmonic part, so the outward flux $u\partial_\nu v-v\partial_\nu u$ at that hole tends to $-2\pi m_\zeta u(\zeta)$. The inner arc contributes a bounded amount independently of $R$. The other two integrals come from $-\partial_\nu u$.

By (7) the right hand side is at most $2\tau\log R+O(1)$. The outer arc contribution is bounded above, and on the straight segments only the bound $\tau|y|$ grows fast enough to yield the logarithm. The specified tower alone contributes at least $2\pi\log R-O(1)$ on the left. Indeed $2\sum 1/(D_n-c)=\log R+O(1)$ over the positive tail below $R$, while $2\sum (D_n-c)/R^2=O(1)$. Sending $R$ to infinity along admissible radii contradicts $\tau<\pi$.

**Proof of existence of finite changes.** Fix any cutoff $A>3$ above which changes are allowed. In the finite-dimensional real span $V_0$ of $F(D)$ for $D\ge3$ consider the cone of finite nonnegative combinations of
\[
          F(D),\quad D>A,\qquad -F(D_n),\quad D_n>A .
\]
Any linear form nonnegative on the cone gives an $f$ that is nonnegative on the real half-line $D>A$ and vanishes at the indicated tower. At those interior minima $f'=0$. Equations (7)–(8) give $f=0$, including at 3 by continuity. Thus this linear form is zero on $V_0$.

The cone equals $V_0$, even without taking its closure. To see this for $V_0\ne0$, identify linear forms with vectors by a Euclidean inner product. Compactness of the unit sphere shows that a finite subset of the generators already has no unit vector with all scalar products nonnegative. The convex hull of that finite subset contains zero in its interior. Otherwise there would be exterior points tending to zero. Project each to a nearest point of the hull. The unit vector from the exterior point toward its projection has nonnegative product with every vector from the projection into the hull, by differentiating squared distance along a segment. A subsequential limit is a forbidden unit vector, since the product with the projection itself is bounded below by minus the norm of the exterior point. This proves the interior assertion, hence the cone assertion.

In particular $-F(3)$ is exactly a finite combination of these generators. Add a positive multiple of $F(3)$ and the same multiple of this combination. All negative terms occur at existing positive Wick weights. A small enough multiple therefore leaves every weight nonnegative. The division by $4^D$ only rescales each weight positively, and finitely many changes preserve compact convergence. Taking $A$ above $2s+2$ also preserves the gap observation above. This proves the extension. Equivalently, even an exclusion based on finitely many continuous analytic tests that probes arbitrarily high orders cannot by itself use mere nonvanishing of the stress coefficient to remove these points. A boundary functional outside this topology, a quantitative lower bound on stress exchange, or the full infinite crossing problem is a different question.



### Stronger versions with the same tower and with several external fields

**Proved.** In the complexified version one can even keep the *number* of spin-two primaries other than stress unchanged at the level of the development from the Wick tower, moving finitely many high dimensions and weights by arbitrarily small amounts. More precisely, with the same cutoff $A$ and any $\delta>0$, one may replace finitely many tower dimensions $D_n>A$ by nearby dimensions $D'_n>A$ with $|D'_n-D_n|<\delta$ and change their weights by factors in $(1-\delta,1+\delta)$. All other Wick terms can be left intact. This version does not require adding any new non-stress families.

Indeed the vectors $F(D_n),F'(D_n)$ for $D_n>A$ span $V_0$. The derivatives belong to $V_0$ by finite dimensionality, and any linear form killing these vectors vanishes on $V_0$ by (7)–(8). Choose finitely many indices realizing that span. Write $p_n>0$ for the weights multiplying the normalized $F$ at those indices. Consider the map to $V_0$ given by
\[
      \Psi(a,h)=\sum_n p_n\big((1+a_n)F(D_n+h_n)-F(D_n)\big)
\]
over this finite list. The derivative at zero is onto. Restrict to coordinates of an invertible minor and compose with the inverse derivative to obtain a map $x\mapsto x+R(x)$ on a Euclidean space. On a sufficiently small closed ball of radius $r$, the derivative of $R$ has norm at most $1/2$ and $R(0)=0$. Each $|b|<r/2$ is attained, by iterating $x\mapsto b-R(x)$ from zero. The iterates stay in the ball and successive differences decrease at least geometrically. Thus $\Psi=-tF(3)$ is solvable for every sufficiently small $t>0$, including trivially when $V_0=0$. The original weights before division of the blocks by $4^D$ acquire factors $(1+a_n)4^{-h_n}$, continuous and equal to one at zero. Take the ball small enough also to preserve positivity, separation of the affected tower dimensions, the strict cutoff and the two $\delta$ bounds. For the Euclidean version even the changes in dimensions are unnecessary by (6) applied to the tail.

**Proved.** For the mixed Wick example, one can allow as external fields any finite list of the scalar Wick powers $O_k={:\!\sigma^k\!:}/\sqrt{k!}$, $k\ge1$, including $\sigma$ and $\epsilon$. Use all their usual scalar four-point equations in the common domain, still testing only finitely many continuous linear functionals. The $O_k$ are primaries of dimension $ks$ in the symmetric tensor construction. In $O_k(x)O_k(y)$ the two-particle term is
\[
       k |x-y|^{-2s(k-1)}{:\!\sigma(x)\sigma(y)\!:} .
\]
The multiplicity is $k^2(k-1)!/k!$. If the powers differ, a two-particle term can only remain for a difference of two. Both uncontracted fields are then at one point, giving only the scalar $O_2$ and its translates, with zero projection onto the spin-two primaries. Thus the same spin-two tower has diagonal three-point couplings proportional to $k$ and zero off-diagonal ones, precisely the stress Ward ratios. In all channels where this tower occurs both legs of each pair have matching dimensions. The remaining kinematic factors for the normalized crossing differences are fixed analytic functions of the cross ratios, independent of $D$. The norm estimates and convergence argument above apply unchanged, using Cauchy–Schwarz also for the other Wick pairs. Consequently the simultaneous finite tests again admit a positive stress contribution satisfying all these ratios. The same proof works for $3/2\le s<3$ if one allows *no* relevant even scalar and regards $O_2$ as an additional external field of dimension $\ge3$. The statement concerns formal scalar crossing data. No constraints from external spinning fields or from the full operator algebra of a local stress tensor are asserted.


**Proved.** For any fixed compact subset of the common complex domain, one can in addition keep the **entire** crossing error there of order $O(p^{1+\delta})$ with some $\delta>0$ while inserting any sufficiently small positive $p=\kappa_T^2$. One can simultaneously pass any fixed finite list of the continuous tests above exactly. This takes $O(|\log p|)$ changes, all above any fixed cutoff, of size at most $\sqrt p$ in dimension and relative weight. For compact Euclidean tests no dimension shifts are required. See [POWER.md](POWER.md), especially the joint Casimir argument (P1) and half-disk interpolation (P5).

**Proved, uniform strict gaps at finite order.** [TUBE.md](TUBE.md) shows a stronger form of non-exclusion for the compact-open tests, including the Euclidean jets. For each fixed finite list there is one $\eta>0$ valid throughout N1, even for $|e-2s|\le\eta$, $|L-\sqrt2|\le\eta$, $0<\kappa_T^2\le\eta$, with every nonidentity twist except those of the leading scalar and stress at least $2s+\eta$. The scalar and stress data in these ranges can be prescribed simultaneously. The proof handles rank drops in the tested vectors as $s$ varies. The same supplement gives a uniform strict increase of the allowed next spin-two dimension past the Wick value for the mixed Wick example on $[1,1.1]$.

**Proved, crossing to first order with arbitrary low data held fixed at Wick values.** [TANGENT.md](TANGENT.md) gives another construction, now for $1/2<s<3/4$, including all of N1. There is an **exact homogeneous linearized crossing solution** with unit change of stress weight and only Wick weight and dimension changes above any chosen fixed cutoff. Its expansion converges normally on compact subsets. As a result one can add the stress term at weight $p$ and achieve $O_K(p^2)$ residual for positive block data on **every** compact subset $K$ of the common analytic domain, also meeting any fixed finite list of continuous linear tests exactly. The proof uses a symmetric Mellin integral, contact polynomials to fix the low data, and quantitative inversion of the full radial expansion. This allows changes at other spins besides two. The estimate also has a weighted variant on the whole domain in §10 there. It also gives an obstruction for nonnegative functionals that swap with these specific sums and derivatives. This still leaves the full nonlinear existence question open.

### The cost of a nonvanishing stress coefficient

**Computer-assisted (certified), with analytic consequences proved in [DIAGONAL.md](DIAGONAL.md).** Here is a distinction between the fixed Wick weight and an unknown scalar coupling. With $e=2s$ in N1, $L=\lambda_{\sigma\sigma\epsilon}$ and $p$ the total squared spin-two coupling at three, **full crossing** requires
\[
                   L^2+\tfrac12(1+\cos(2\pi s))p\ \le\ 2.
\]
This strengthens the diagonal generalized-free upper bound (compare Paulos and Zheng, (3.15)) by a term measuring the loss due to stress. In particular $L^2=2$ is impossible with stress at infinite order. Diagonal jets alone through order $m$ imply the same bound up to $O(1/m)$ on the right, even if arbitrarily many dimensions at unbounded spins change. For the fixed Wick scalar and coupling there is a **single** linear test detecting the obstruction in the boundary norm (D19). This norm tests the complex diagonal out to infinity in addition to weighted real errors. It is stronger than compact convergence. A separate estimate (D22) gives a lower bound $\exp(-C_s/p)$ for the best compact error on the indicated disk. These results do not exclude $e=2s$ with the coupling free, which is the more general question relevant here.


**Proved, with a certified N1 application.** [SUMRULE.md](SUMRULE.md) gives an explicit boundary functional and a positive sum over all radial energies. It is valid to $O(1/m)$ with only finite jets if applied to the cut $E\le m/32$. For N1 single-correlator data with at most one relevant scalar in the even OPE, §16 allows its use on the **whole** remaining scalar interval. In particular with $\delta=e-2s$ one has
\[
 \big[1+\tfrac12\max(\delta,0)-5\max(-\delta,0)\big]L^2+
        \tfrac12(1+\cos(2\pi s))p\ \le\ 2
\]
at full crossing, again with an allowance $O(1/m)$ for jets through order $m$. The stress term uses the certified comparison of DIAGONAL §2. This extension includes both signs of the shift away from Wick and has the same limitation when the coupling is unknown.

**Proved stability and first variation.** In [STABILITY.md](STABILITY.md) I derive consequences in both independent variables. At $e=2s$, $L^2=2$ full crossing forces the Wick function. More quantitatively, even if all primaries are allowed to change, the radial cut to $E\le m/32$ of data with this scalar and coupling satisfying crossing through order $m$ differs from Wick by $o(m^{-1/2})$ on each compact in $\Omega^2$. Full crossing at other couplings remains open. Equations (W1)–(W2) give stability estimates for perturbed scalar data and primary masses. Equations (W11)–(W12) identify the leading change along near-saturating sequences, with the precise error parameter stated there. Near saturation the signed shifts of the higher scalar bands have the opposite sign to the leading shift, under the specific second-order weight condition in (W18)–(W19). The slope in (W16) and the constant Mellin contact integral can be compared with [Paulos and Zheng](https://arxiv.org/pdf/2107.01215), Fig. 13 and (5.10)–(5.12). (W22) forces an additional cost of order at least $(e-2s)^2$ near the Wick point after accounting for the whole leading conformal family. The lower limit in (W22) is at least $1/6$ throughout N1. Existence of a family of nearly saturating sequences is left open.

**Proved.** There is an explicit range of squared stress weights that can be concealed by changes above an energy cutoff. For order $m$ at the center and cutoff $A=2s+2B$ with $B\ge44m$, [JETS.md](JETS.md), (J1), gives a positive lower bound and an upper bound on the supremal weight. Its logarithm is $A\log r_*+o(A)$ for $m=o(B)$ and fixed $s$. The construction uses only changes to Wick weights at the $40m+1$ levels starting at the cutoff, now allowing spins up to $82m$. It preserves even the direct jets and admits an open region of scalar data about the Wick point for each finite $m$. This last result concerns only the identical-scalar equations.


**Proved.** There is a converse limitation on the finite-data construction. Let $m$ be odd and impose all crossing jets through order $m$ at $1/2$. If all nonidentity exchanges have $D\ge 2s$ and the spectrum and coefficients of primary spins above a fixed $J\ge2$ agree with Wick, then the sum $p$ of squared couplings at $(3,2)$ satisfies
\[
 p=O_{s,J}\left(m^{1/2-s}(\log m)^{s+1/2}\right).
\]
In particular the construction with changes in spin two alone cannot work at all orders for one fixed positive stress strength. Even with arbitrary changes of dimensions and infinitely many exchanges at bounded spins, **full crossing with stress forces changes at unbounded spin**. See [LIMIT.md](LIMIT.md), (A1)–(A13), for the proof, a version with growing $J$, and an estimate on the excess above the Wick contribution. Section E there also proves a compactness criterion at $e=2s$. If a common strictly positive lower bound on stress weight can be attained at every finite derivative order, a solution with that bound exists for all orders when positive spectral measures are allowed. This leaves room for obstructions using a quantitatively bounded central charge.


**Proved.** In fact full single-correlator crossing at fixed $1/2<s<1$ with any strictly positive stress term forces primaries at arbitrarily high spins with twist **strictly below** $2s$. This also quantifies why it is dangerous to extrapolate a finite non-exclusion on the Wick curve. Every finite-order test in the sense of §8 can be met with the other twists at least $2s$, yet this stronger twist assumption is impossible at infinite order. See [TWIST.md](TWIST.md) for the proof. Its (T1) gives a finite-order quantitative statement for stress weight bounded away from zero relative to the center value.

**Proved.** There is a sharper dichotomy at fixed positive stress strength. Either there are unbounded spins approaching or saturating twist one, or there are twists approaching $2s$ from below with a quantitative signed first moment given by (B3) of [AVERAGE.md](AVERAGE.md). If all nonidentity twists are at least one, the stress contribution is the only one at twist one and high spins stay uniformly above twist one, then the collinear weighted mean twist deficit in the specified shrinking window is asymptotic to $(32/\pi)\kappa_T^2\sqrt\delta$ as $\delta=64\log(m)/m\to0$. These last hypotheses apply only to this formula.

**Computer-assisted (certified).** In N1, the center value $G(1/2,1/2)$ is less than seven by crossing through order three with no extra spectral assumptions, by the short separate certificate in [LIMIT.md §F](LIMIT.md) and `mass.py`. Moreover the twist conclusion for the mixed enclosure even follows in the absence of an assumed stress tensor by using the weight forced near three in §13. This latter argument uses the higher jets in (T1) for the large-spin statement.

**Proved.** For **full** crossing one can resolve individual angular momenta. In [SPIN.md](SPIN.md) I show that if $\kappa_T^2>0$ then at **every sufficiently large even spin** there is coupled twist strictly less than $2s$. For the infimum $\tau_L$ of coupled primary twist at spin $L$,
\[
  \liminf_{L\to\infty,\ L\ {\rm even}}L(2s-\tau_L)
       \ge \frac{32}{\pi}\kappa_T^2\frac{\Gamma(s)^2}{\Gamma(s-1/2)^2}.
\]
No separation from conservation is required. The proof uses a positive Abel transform to remove descendants in one coordinate before extracting an integer Fourier coefficient. It also gives the leading weight in a shrinking twist window and, under the additional hypotheses in (S3), its mean deficit. None of these asymptotic statements is an input to the enclosure.

**Proved finite-order extension.** As shown in [SPIN.md §8](SPIN.md), already with jets through total order $m$ and a uniform bound on the center value, (S16) forces the leading weight at every sufficiently large even spin $L\le c m$ for a constant $c>0$. With a uniform positive lower bound on the squared stress weight this also forces twists strictly below $2s$ at all such spins. **Computer-assisted (certified) application.** For the mixed data of the main window even without imposing stress, one obtains $2s-\tau_L\ge c' L^{-1.00005}$ in this finite-order range using §13. These are asymptotic conclusions with no claim about the onset of the estimates at the modest orders used in the certificate.

**Proved.** There is an obstruction even if the stress insertion is accompanied by infinitely many conserved currents. For $1/2<s<3/4$ suppose that, in each bounded twist interval, the twists at sufficiently high spins lie on
\[
                         1+2n,\quad 2s+2n,\qquad n=0,1,\ldots .
\]
Then full identical-scalar crossing and positivity force the Wick function and hence **zero stress weight**. The result permits all other twists at any fixed finite set of spins. See [RIGIDITY.md](RIGIDITY.md). The proof uses (R15) there to deal with exceptions, a two-power expansion and a quantitative estimate on its continuation, a double Mellin transform, and a bound on another sheet derived from radial positivity. The analytic argument rules out a restricted class of spectra, leaving general full crossing with stress open.


### Guide to the single-correlator supplements

**Proved results and dependencies.** No file in this table is needed to establish the dimension enclosure of §1. The two short integer computations used within these supplements, in `mass.py` and `diagonal.py`, are included in the default verification. They are identified at their points of use. The finite-data obstructions require examples for each test list separately. The restrictions on full crossing concern one solution satisfying all equations.

| Question | Where to look |
|---|---|
| Can finitely many derivatives, or continuous tests on compact sets, exclude all positive stress strengths on the Wick curve? | §8 below gives counterexamples with **sufficiently small** positive stress. [TUBE](TUBE.md) gives an open neighborhood. [JETS](JETS.md) estimates how much stress can be inserted above an energy cutoff. |
| How well can positive data with a stress term approach crossing? | [INTERPOLATION](INTERPOLATION.md) includes the Euclidean endpoints. [POWER](POWER.md) treats complex compact sets. [TANGENT](TANGENT.md) gives a crossing-symmetric first variation and positive data to second order in the squared stress coupling. |
| What changes if stress stays bounded below as more jets are imposed? | [LIMIT](LIMIT.md) gives compactness, center estimates and a bounded-spin obstruction. [TWIST](TWIST.md) forces sub-Wick twist in a growing spin interval. [AVERAGE](AVERAGE.md) gives moments. [SPIN](SPIN.md) treats each large even spin and includes a finite-order version. |
| Could all the higher twists simply stay on two arithmetic progressions? | [RIGIDITY](RIGIDITY.md) excludes this possibility with stress, even with the stated exceptions at bounded spins. |
| Can the scalar keep its Wick coupling at infinite order? | [DIAGONAL](DIAGONAL.md) gives a strict loss with stress. [SUMRULE](SUMRULE.md) gives the explicit positive sum, including both signs of $e-2s$. [STABILITY](STABILITY.md) uses these and the projection and Mellin arguments of RIGIDITY to determine the limiting correlator and the first-order response near saturation. |

**Open here.** The finite-test obstruction by itself does not settle the feasibility of all single-correlator equations with stress. Conversely the extra hypotheses used in the obstructions for full crossing are not assumed in §1.


## 9. Consequences for both scalar OPE coefficients

**Computer-assisted (certified).** Choose the sign of $\epsilon$ so $L=\lambda_{\sigma\sigma\epsilon}>0$, which is possible by the existence proof. Put $V=\lambda_{\epsilon\epsilon\epsilon}$. I find
\[
  1.051817<L<1.051884,\qquad 1.45656<V/L<1.45718,\qquad
  1.53203456952<V<1.53278432712 .
\]
Only the first two intervals need certificates. The third follows by multiplication of positive rationals. In particular this fixes the sign of the second three-point coefficient in the stated convention.

**Proved, reduction.** Use the same crossing equations and the same nonnegative ordinary and high-state contributions. Write $M_0$ for the low part of (5), consisting of the two finite sums. Define $w=(L,V)^\top$ and $b=(4r_*)^e>0$. For a proposed offset $(a,A,B,C)$ let
\[
 K=\begin{pmatrix}A&C/2\\C/2&B\end{pmatrix}.
\]
The OPE records require
\[
                 I>ba,\qquad M_0-K\succeq0 .
\]
The first inequality includes cases where $a$ is negative. Applied to crossing this gives
\[
       0\ge I+bw^\top M_0 w>b(a+w^\top K w).
\]
Thus $a+A L^2+B V^2+C L V<0$. As in the dimension tests, the signs are simultaneous on each closed box, with all spins and the full OPE tails treated as in §5. No extremal ansatz enters.

Each record in `ope.jsonl` is `[kind,N,H,box,weights,bound,multiplier]`. Set $h=$ `bound`$/10^6$. The offsets are positive integer multiples of the following rational rows, using the least common denominator and the positive `multiplier`.

| kind | $(a,A,B,C)$ | implication |
|---|---|---|
| `xl` | $(h^2,-1,0,0)$ | $L>h$ |
| `xh` | $(-h^2,1,0,0)$ | $L<h$ |
| `rl` | $(0,h,0,-1)$ | $V/L>h$ |
| `rh` | $(0,-h,0,1)$ | $V/L<h$ |

**Computer-assisted (certified).** In `inequalities.py`, `identity` subtracts $a\exp(-ce)$ using the exponential enclosure of §6 with the worst error sign, valid since $0<e\le2$ on the OPE boxes. `subtract` deducts $(A,A,B,C)$ from the four stored light entries in matching units, including the common positive $Z_s Z_e$ and exponential scale. Both offsets use the positive derivative denominator in `weights.transform` and the common $2^N$ factor. A separate sweep for each bound checks the entire remaining dimension rectangle. The same support bounds can also be used for the dimension test below.

**Proved reduction, computer-assisted (certified) application.** Type `c` in `certificates.jsonl` is `["c",N,H,box,weights,lo,hi,multiplier]`. Let $l=$ `lo`$/10^6$, $h=$ `hi`$/10^6$. On the *whole box*, `check_support` first demands independent `rl` and `rh` records in `ope.jsonl` covering it, with at least as strong lower and upper bounds. These records have no dependence on any conditional exclusion. The single top edge already guarantees that $L\ne0$ before any mixed exclusion is used. Thus wherever such a candidate exists, $l<V/L<h$ holds. Use the row
\[
                  (0,-lh,-1,l+h)
\]
with the same positive multiplier convention. Its form is $(V-lL)(hL-V)\ge0$, whereas the functional proves that it is strictly negative. This excludes the entire box. The reduction uses the uniqueness of the relevant even scalar and no additional spectrum input. In particular a dependency on the final small rectangle is not used to prove that same rectangle.



**Proved reduction, computer-assisted (certified) application.** Type `v` is `["v",N,H,box,weights,lo,hi,multiplier,xl,xh]`. In addition to the same ratio support and the same $K$ as in `c`, require independent `xl`, `xh` records over the whole box proving $x_l<L<x_h$, with $x_l=$ `xl`$/10^6>0$, $x_h=$ `xh`$/10^6$. Write $u=(1,V/L)^\top$. Require
\[
             P(t)= t(M_0-K)+ \operatorname{diag}(I/b,0)
\]
to be positive semidefinite with some strictly positive slack in its first diagonal entry, at both $t=x_l^2,x_h^2$. This holds throughout the interval by affinity, including at $t=L^2$. Since $u_1=1$ we get
\[
          I/b+w^\top M_0w=u^\top P(L^2)u+w^\top K w>0.
\]
This contradicts crossing without a separate positivity test on $I$.

To check this in `light.py`, `joint_matrix` appends two entries to the matrix after the offset has been applied. These entries multiply $I$ by both bounds on $\exp(ce)=1/b$ from §6, and by the two light denominators. Here $c=-\log(4r_*)$. The positive scale agrees with that of the adjusted matrix. The minimum of the two lower Bernstein controls at each index is sufficient regardless of the sign of $I$. More explicitly, both endpoint approximants lower-bound their respective full functions after the coefficient errors are deducted. Nonnegative Bernstein interpolation of the coefficientwise minimum lies below both functions, hence below $I/b$ in the same units. The same operation works on the upper-left entry of the other matrix, where there are also two approximants. For `xl` or `xh` equal to an integer $z$ the checker tests the matrix multiplied by $10^{12}$, using $z^2$ on the matrix term and $10^{12}$ on the appended term. It subtracts one more integer unit in every upper-left control before the positivity test. This supplies the claimed strict slack since the Bernstein basis sums to one and all cleared scales are positive.



## 10. Prior work, inputs and limits of the claim

**Proved as comparisons of statements.** I used the [Physics Commons collection](https://openrsi.foundation/openrsi-physics/ising-3d/) and the supplied snapshots. I looked for earlier work in arXiv, journal records, Zenodo (including DataCite), GitHub, Hexagon and Physics Commons, using the 25 December 2026 cutoff. I make no claim of priority. The independent verification here is of the present certificates. I read the following nearby results and did not use their computer-verified conclusions as lemmas.

* [Reehorst, arXiv:2610.20701](https://arxiv.org/pdf/2610.20701), §2 and Theorem 2 (8.3), obtains $(0.5055,0.540)\times(1.23,1.55)$ from $[0.505,0.5405]$ with the $11/2$ assumption. The [deposit](https://doi.org/10.5281/zenodo.21708207) accompanies that result. I also read §10, (10.1)–(10.2), Lemmas 11–13 and Appendix G on the mixed extension. They set up bounds for a mixed implementation. Here the change to $H$ and the pointwise sign test on energies $\ge H$ avoid needing the geometric majorant of Lemma 12. The use of entire rectangles, exact arithmetic with $\sqrt2$, and Bernstein certificates owes much to this paper.
* The strongest wider starting interval among the nearby exact two-dimensional enclosures I found is [Physics Commons #6652](https://github.com/OpenRSI-Foundation/physics-commons/issues/6652), [pinned proof](https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/blob/05927cfa4ac309f3e62061de8c3c47c4a863c18a/PROOF.md), Theorem 1. It gives $(0.5095,0.5260)\times(1.2600,1.4800)$ from $[0.5005,1.1]$, retaining the spin gap. Our no-gap enlargement of N1 includes the lower endpoint $1/2$ but stops short of $1.1$. I inspected the proof and the Python checker and used its Lemma 1 diagonal recurrence as a cross-check of the independent radial calculation.
* [Physics Commons #4312, X. Huang](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312), [pinned proof](https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/blob/5da13683f99632b9cb051e06a761bdc562a4d6ac/proof.md), Theorems 1–3. In particular Theorem 2 gives $43/50<\lambda_{\sigma\sigma\epsilon}^2<79/50$ without a spin gap **assuming** the closed N1 output rectangle. Theorem 3 uses N1 to obtain localization and sharpens the upper bound with the spin gap. I read the issue and the OPE argument. Both accepted issues informed the distinction between region, dimension, spin and truncation checks. No code or weights from either issue were needed to certify the present result.
* H. Wang, [Radial certificates for scalar gaps and mixed crossing in three dimensions](https://github.com/whyqqe/ising-critical-bounds/blob/60e1aa921f42222be9d187901bfa25882447571f/papers/RadialBootstrap.tex), [deposit](https://doi.org/10.5281/zenodo.25156817), Theorems 1 and 2. The first gives a scalar below $1.47$ for $0.5181\le s\le0.5182$ without a spin gap, using low-level grouping and high-state positivity. The second gives a bound on $|\lambda_{\epsilon\epsilon\epsilon}|$ in a different, small rectangle. I read the theorem statements and method. The independent checks of (2) here generalize the group calculation to arbitrary levels in both types of pair.
* Y. Shmalo, [Exact Crossing Certificates for a Light Scalar in Three Dimensions](https://github.com/yspennstate/exact-crossing-certificates-for-a-light-scalar-in-three-dimensions/blob/965a0b258727f8032b1e4101d4cf95b5b8e84cfb/main.tex), [deposit](https://doi.org/10.5281/zenodo.25496546), Theorem 1, forces a scalar below $1.5$ up to $s=0.5295$. In [Computer-assisted exclusion of a light scalar in a three-dimensional crossing problem](https://github.com/yspennstate/ising-light-scalar-exclusion/blob/1cf310414780416b3b1f32f04b89d954aeb13ae1/light_scalar_exclusion.tex), [deposit](https://doi.org/10.5281/zenodo.25572019), Definition 1.1 and Theorem 1.2, the no-gap exclusion uses $e\ge2s$ and part (b) also uses a four-point upper bound. Corollary 1.4 combines with the spin-gap result. I read the light-scalar arguments including the polynomial averaging approach in Proposition 3.2. Neither extra hypothesis is imposed here.
* **Numerical comparisons.** KPS (2014), Figs. 2–5 and §5, already find the mixed island numerically. Their §3.4 explains the issue with a Ward condition in the absence of a gap and the rank-one constraint on the isolated scalar. Kos, Poland, Simmons-Duffin and Vichi (2016), (2.3)–(2.5), Fig. 1, give a much smaller numerical island scanning an OPE ratio. [Chang et al., arXiv:2411.15300](https://arxiv.org/pdf/2411.15300), Table 1 and §4, give very precise numerical bounds using also stress-tensor correlators. [Chang et al., arXiv:2612.29505](https://arxiv.org/pdf/2612.29505), Tables 1 and 3, report still more precise estimates with additional gaps. The numerical values are useful for deciding where to spend search time. They contribute no inequality to this proof. I use “certified” here only for the standard of the requested exact all-domain checker.


* **Numerical comparison.** [Atanasov, Hillman and Poland, arXiv:1807.05702](https://arxiv.org/pdf/1807.05702), §2, (2.2)–(2.3), Figs. 1–2, explore the other component at larger $s$ with derivative order 25. In particular they describe its tip close to $e=s+1$ and the limited effect there of scanning the ratio. I do not use a numerical frontier as a bound in the larger-$s$ calculation.
* **Numerical comparison.** [Ghosh and Zheng, arXiv:2608.06497](https://arxiv.org/pdf/2608.06497), §§5.2–5.3 and (11)–(13), discuss the free Majorana reference spectrum at external dimension two and the *leading* spin-two gap relative to the generalized-free value. The supplementary calculation in §11 allows the whole dimension-three sector and looks for weight strictly above it. Section 12 uses two copies of the bosonic Majorana algebra with an internal exchange symmetry. See also [Caron-Huot et al., arXiv:2008.04931](https://arxiv.org/pdf/2008.04931), §6, (6.12)–(6.14), on dispersive functionals for spin gaps. The continuity class in §8 matters when comparing to such approaches.


* **Comparison of statements.** In addition to the references in LIMIT, compare the large-spin expansion in [Komargodski and Zhiboedov, arXiv:1212.4103](https://arxiv.org/pdf/1212.4103), (1.7)–(1.8), and the Nachtmann monotonicity and convexity conditions in [Kundu, arXiv:2002.12390](https://arxiv.org/pdf/2002.12390), (3.17), (3.21). The attractive stress correction in the former motivates looking for twists strictly below the Wick threshold. I use no asymptotic expansion of the twists. The finite-jet argument in TWIST gives a statement about the existence of spectral weight in a broad spin range under the stated conditions.

## 11. Supplementary wider window and a spin-two weight bound

**Computer-assisted (certified), separate from the no-gap result.** I also extended the *initial* range further with a weaker restriction than in #6652. This calculation uses additional records in `extension.jsonl`. The main result of §1 has no dependency on these records or on a restriction on spin two. The default run of `python3 verify.py` includes this supplement at the end. It can be checked separately with `python3 extension.py`, or omitted using `python3 verify.py --main-only`.

<!-- extension-summary -->
Starting even from $1/2\le s\le 1.10$, the dimension and OPE conclusions of §§1, 9 and 17 follow if $\sigma\times\sigma$ has no coupled spin two in the open interval $(3,4.86)$ **when $s>0.588$**. In particular the uniform assumption $\Delta_{T'}\ge4.86$ suffices for that larger starting range. Under the original threshold $11/2$ the range reaches $1.345$. In these statements arbitrary degeneracy at dimension three is allowed. There is no need to isolate a stress operator or to assume anything about the spin-two spectrum in other OPEs.

For a more precise statement, consider the following list of $(b,g)$. Each row applies to $s$ between the preceding $b$ and this $b$ inclusive, beginning at $0.588$.

| $b$ | $g$ |
|---:|---:|
|0.60|3.60|
|0.65|3.75|
|0.70|3.85|
|0.75|4.00|
|0.80|4.13|
|0.85|4.27|
|0.90|4.40|
|0.95|4.53|
|1.00|4.66|
|1.05|4.79|
|1.10|4.86|
|1.15|5.05|
|1.20|5.17|
|1.25|5.29|
|1.30|5.41|
|1.345|5.50|
|1.395|5.68|
|1.40|5.75|
|1.44|5.82|
|1.51|6.00|
<!-- extension-summary-end -->

**Computer-assisted (certified).** With *no gap*, on each of those outer bands there must be spin-two weight in $(3,g)$. This particular implication uses only the identical-scalar four-point function and unitarity, even allowing multiple relevant scalars. More precisely, in the normalization of (1), write $\kappa_{\mathcal O}^2$ for the coefficient of the normalized spin-two block. For the indicated $g$ one has
\[
  \mathcal W(g) =
    \sum_{\ell_{\mathcal O}=2,\ 3<D_{\mathcal O}<g}
     \kappa_{\mathcal O}^2(4r_*)^{D_{\mathcal O}}
     (D_{\mathcal O}-3)(g-D_{\mathcal O})
    \ \ge\ \frac1C.                                             \tag{9}
\]
The exact positive integer $C$ for each row is the third entry of `bands.jsonl`, with the first two entries in units of $10^{-8}$. Thus a sufficiently small integrated weight can replace the gap. This statement does not require restricting *all* spin-two OPE coefficients individually. The weight does not count the stress tensor.

<!-- strength-summary -->
**Computer-assisted (certified).** A second cover in `strength.jsonl`, using the same record format for $(b,g,C)$ and the same sign and penalty check, prioritizes the size of the lower bound. It starts at $0.588$ as well.

| $b$ | $g$ | $C$ |
|---:|---:|---:|
|1.10|5.00|260|
|1.30|5.50|260|
|1.40|5.75|260|
|1.48|6.00|260|

**Proved consequence.** For instance throughout $0.588\le s\le1.10$ one has $\mathcal W(5)\ge1/260$. It follows that
\[
       \sum_{\ell=2,\ 3<D<5}\kappa^2>\frac{100}{5980}.
\]
Indeed $(4r_*)^D(D-3)(5-D)<23/100$. Write $z=D-3$, $a=47/125<c$ by the logarithm check of §6 and $b=6863/10000>4r_*$ by squaring. We have
\[
 e^{cz}\ge e^{az}\ge (27/20)\big(1+a(z-4/5)\big),\qquad 0\le z\le 2,
\]
by $e^u\ge1+u$ and the cubic Taylor lower bound for $e^{4a/5}>27/20$. For $q=(23/100)(27/20)$ the quadratic $q(1+a(z-4/5))-b^3z(2-z)$ has positive leading coefficient and discriminant $(2b^3-qa)^2-4b^3 q(1-4a/5)<-7/100000$. This proves the estimate. An upper bound on total OPE weight can therefore replace the gap for the wider starting interval. The stated spin normalization is important for this version.

<!-- strength-summary-end -->

**Proved reduction.** Each supplementary record `["g",N,H,box,weights,G]` is a single functional with the scalar interval equal to the full $[1/2,3]$, and $g'=G/10^8$. The ordinary nonnegative portion of the spectrum and the identity are checked as in §§3–6. The *same* inequality applies simultaneously to any number of scalars, since the identical positive linear functional on all their contributions does not need to depend on which scalars occur. For spin two the checker retains $D=3$, the constant coefficient in $z=D-3$. It also tests $z\ge\beta=g'-3$ by the translation $z=\beta+w$ in the polynomial lower bounds, with denominators cleared. All spin-two states at energy $\ge H$ outside the finite group are still treated individually.

To account for the omitted interval let $A_2(s,z)$ be the numerator of the grouped contribution, with positive denominator $Z(3+z)$, and $I(s)$ the identity contribution in the same functional units. The factors $(4r_*)^{3+z}$ have been stripped as in §4. On $0\le z\le\beta$ we prove
\[
        A_2(s,z)+C I(s) z(\beta-z) Z(3+z)\ \ge\ 0 .               \tag{10}
\]
Then applying the functional to crossing gives $0\ge I(s)[1-C\mathcal W(g')]$, since tail terms can only add to the lower bound. This gives (9) for $g'$, and $\mathcal W(g)$ is nondecreasing in $g$.

**Computer-assisted (certified).** In `extension.py` the function `split_penalty` bounds both $A_2$ and $I$ by `leg_bounds` at the two external corners of an $s$ interval. The common factor is $2q(4\cdot10^8)^N$ with $q=2^{384}$. The $I$ input is just the row $E^0J^0$ of the first functional. If these corner lower bounds on $I$ are positive and the ones on $A_2$ at $z=0,\beta$ nonnegative, the code constructs a sufficient $C$. Specifically write $\beta=p/d$ in lowest terms. Use the interval chart of §6 with $z=\beta y/(1+y)$ in both terms of (10), padding both to the same degree. Let $u_i$ be the resulting coefficients for the $A_2$ lower bound, and $v_i$ those for $z(p-dz)Z(3+z)$. The code requires $v_0=v_n=0$ and $v_i>0$ at every interior index. For each corner lower bound $L$ on $I$ choose
\[
     C\ge\max_{0<i<n}\left\lceil\frac{-d u_i}{L v_i}\right\rceil .
\]
This proves (10) at every point by the affine and chart arguments of §6. The code can also subdivide the external interval, always covering both halves. The final coverage sweep for each row accepts only records with $g'\le g$ and required $C$ no larger than the reported one. In particular a strict smallness condition $\mathcal W(g)<1/C$ excludes this entire candidate band when imposed there.


## 12. An actual counterexample if the initial upper bound is removed as well

**Refuted** (the unrestricted version of the combination with N2). Without an upper window *and* without the gap, the parity and relevance assumptions in the question do not imply Ising localization. There is an example with
\[
        s=e=2,\qquad \lambda_{\sigma\sigma\epsilon}=0.
\]
It has a unique **even** stress tensor, another conserved spin two which is odd, and next even spin-two primary of dimension **five**. The next spin-two dimension actually visible in $\sigma\times\sigma$ after the stress tensor is **six** in this example. The statement about the global gap is different from the statement about that OPE. The example is far outside the initial window of N3. It does not show that the upper endpoint of §1 is optimal.

**Proved construction.** Start with the bosonic local subalgebra of a massless free two-component Majorana fermion in three dimensions. Take the fields generated by even Wick monomials, with their derivatives, and the vacuum Hilbert space they generate. In particular this uses the invariant local algebra directly, and needs no assertion about defects of a gauged theory. It is closed under the OPE since contractions remove pairs. The mass operator $m$ has dimension two. See [Iliesiu et al., arXiv:1508.00012](https://arxiv.org/pdf/1508.00012), §4.1, (4.1)–(4.2) for the free theory and propagator, and [Osborn and Petkou, hep-th/9307010](https://arxiv.org/pdf/hep-th/9307010), (5.2)–(5.3) for the free fermion stress tensor in Dirac conventions. Here scalar means spin zero. The spacetime parity of a mass operator has no bearing on the internal symmetry.

Take the **tensor product of two copies of this bosonic subalgebra**, with internal $\mathbb Z_2$ interchanging the copies. Restricting to the even monomials separately is important, as it removes cross bilinears of single fermions. There is one dimension-two scalar per copy and no other relevant nonidentity state in the copy. Indeed each fermion costs one unit of dimension and derivatives increase this by integers. The two undifferentiated spinors at one point give just the exterior square of a two-dimensional space, a singlet. A product involving nonidentity states of both copies has dimension at least four. For unit-norm $m_i$ the only relevant scalar primaries are therefore
\[
        \sigma=(m_1-m_2)/\sqrt2,\qquad \epsilon=(m_1+m_2)/\sqrt2 .
\]
The mass three-point function vanishes by Wick's rule. Its spinor loop is proportional to the trace of three Pauli matrices contracted with the three consecutive displacement vectors, an alternating trilinear form with linearly dependent arguments. Terms across the factors with one unpaired mass also vanish. Thus $\lambda_{\sigma\sigma\epsilon}=0$. No nonzero value is an input in N3. The total stress tensor generates translations, and it couples to the normalized $\sigma$ by the Ward identity.

**Details of the free local construction and positivity.** Here is a direct way to check the field content and consistency used above. Use Hermitian Pauli matrices $\gamma_i$, $C=i\gamma_2$, $\Gamma(x)=x_i\gamma_i$ and the covariance
\[
    S(x-y)=\langle\psi(x)\psi(y)^{\mathsf T}\rangle
          =\Gamma(x-y) C/|x-y|^3 .
\]
Convention-dependent constants have been absorbed into the fermion. Use anticommuting Wick contractions. $S$ is symmetric in spinor indices, odd in its vector argument, and annihilated by the Dirac operator away from zero. At inversion $\iota x=x/|x|^2$ the covariance transforms as
\[
 S(\iota y-\iota x)= |y||x|\,\Gamma(y) S(y-x)\Gamma(x)^{\mathsf T}.
\]
This follows from $\Gamma(x)^2=|x|^2$ and $\Gamma(x)C=-C\Gamma(x)^{\mathsf T}$. With rotations, translations and dilations this gives conformal covariance, including that of Wick products by differentiation and coincidence after omitting internal contractions. The mass can be written $m={:\!\psi_1\psi_2\!:}$. Its two-point function is $-\det S(x)=|x|^{-4}$.

The radial adjoint is antilinear and reverses products. On the fermion it is $C^\dagger\Gamma(y)\psi(\iota y)/|y|^3$. This squares to the identity, has the required conjugation of two-point functions, and on $m$ gives $|y|^{-4}m(\iota y)$ including the reversal sign. Its inner-product kernel on the unit ball, up to the constant unitary conjugation by $C$, is
\[
 \frac{1-\Gamma(y)\Gamma(x)}{(1-2y\cdot x+|y|^2 |x|^2)^{3/2}}
  =(1+y\cdot\nabla_y+\boldsymbol\gamma\cdot\mathbf L_y)
      (1-2y\cdot x+|y|^2 |x|^2)^{-1/2},\qquad
       \mathbf L_y=-i\,y\times\nabla_y .
\]
Expand the last scalar factor in solid harmonics by the Legendre generating function. The degree-$j$ kernel is a positive constant times the sum over a complete orthonormal basis of spin $j$ by the addition formula. On tensoring with spin $1/2$, $\boldsymbol\gamma\cdot\mathbf L$ is the difference between total squared angular momentum and the two constituent squares. Its eigenvalues are $j$ and $-j-1$ (only the first at $j=0$). Thus the displayed operator keeps the upper spin with eigenvalue $2j+1$ and kills the lower. This proves positivity and gives the one-particle spaces of spin $j+1/2$ at energy $j+1$. For normal-ordered products the inner products are determinants, with the sign fixed by reversal. This yields exactly exterior powers of those spaces after quotienting nulls. The polynomial modes are all reached by derivatives at the origin. Wick expansion also gives convergence for products inside a separating sphere. After the internal contractions the remaining factors are Taylor expanded in the ball, with norm convergence from the displayed kernel on any slightly larger radius still inside the sphere. Exterior products and finitely many derivatives preserve this convergence. The same Wick rule in every channel gives crossing, with ordinary bosonic exchange for the even subalgebra.

**Stress and spin-two counting.** Up to normalization the stress tensor is the symmetric part of
\[
 U_{\mu\nu}={:\!\psi^{\mathsf T} C^{-1}\gamma_\mu\partial_\nu\psi\!:}.
\]
It is traceless and conserved by the Dirac equation, its square giving $\partial^2\psi=0$, and the symmetry of $C^{-1}\gamma_\mu$. One can verify its translation charge directly. In the contraction with $\psi(0)$ the two terms of $U_{ij}(x)$ are, writing the remaining spinor index as a row,
\[
 \psi(x)^{\mathsf T}C^{-1}\gamma_i\partial_j S(x)
 -(\partial_j\psi(x))^{\mathsf T}C^{-1}\gamma_i S(x).
\]
On $x=r n$ use $\partial_j S=(\gamma_j-3n_j\Gamma(n))C/r^3$. For the flux of $U_{\mu\nu}$ against $n_\mu$ the constant term of $\psi(x)$ integrates to zero. For the linear term, using the spherical mean $n_i n_j\mapsto\delta_{ij}/3$ and the Dirac equation, the two contributions after multiplying by $r^2$ average to $-\partial_\nu\psi^{\mathsf T}$ each. For $U_{\nu\mu}$ the averages are $-4\partial_\nu\psi^{\mathsf T}/3$ and $-2\partial_\nu\psi^{\mathsf T}/3$. Higher terms vanish in the limit. Thus the symmetric part has a nonzero normalization giving exactly the translation generator. Equivalently, on a fixed enclosing sphere the flux is independent of the insertion point except through translation of this local result. Differentiation gives its action on the derivatives, and Wick contraction gives the action on products. There is no lower-dimensional multiplet with a spin-two descendant at energy three, so this tensor is primary.

Here are additional details verifying the gap assertions. Denote spin $j$ by $[j]$. Through energy five the only nontrivial states in one copy of the even algebra are bilinears. Four particles already cost at least $1+1+2+2=6$. The spin-two multiplicities at energies three, four and five are respectively one, two, one, as follows from
\[
 \begin{array}{c|l}
 3 &[1/2]\otimes[3/2]\\
 4 &[1/2]\otimes[5/2]\ \oplus\ \wedge^2[3/2]\\
 5 &[1/2]\otimes[7/2]\ \oplus\ [3/2]\otimes[5/2] .
 \end{array}
\]
For example the exterior square here has spins zero and two, by adding distinct weights of $[3/2]$. At four, one spin two is the traceless second derivative of the mass (nonzero by the two-point function). The other is the spin-two descendant at level one of the stress tensor. Indeed the level-one Gram operator on spin one times spin $j$ is $2D+J_{\rm tot}^2-j(j+1)-2$ by $K=P^\dagger$ and $[K_i,P_k]$ on a primary, so its spin-two eigenvalue here is four. These two descendants are orthogonal since the parent multiplets are distinct. At five there is the nonzero Laplacian of the stress tensor. To see it is nonzero, trace over the two tensor slots in the stress two-point function. The action of the reflection on spin two has trace one (three positive and two negative eigenvalues), so this trace is a nonzero constant times $|x|^{-6}$, with nonvanishing Laplacian. Thus neither energy four nor five supports another spin-two primary in one copy.

In the product, the two stress tensors give only one exchange-even combination at three. At four the new states give only $m_1m_2$. At five the spin-two primaries from different factors are $m_1 T_2$ and $m_2 T_1$, and exactly their sum is even. The other possibilities with one derivative have spin one. The new spin-two primaries do not occur in $\sigma\times\sigma$. The cross term in that OPE would require a two-point function between $m_i$ and $T_i$, and same-copy terms cannot create an excitation in the other copy.

For completeness there is a nonzero coupling at six. In the product of the two mass multiplets write $p_i=z\cdot P_i$ with complex $z^2=0$, $\bar z\cdot z=1$ and $P_i$ the translation in the $i$th copy. Consider
\[
             (p_1^2+p_2^2-3p_1p_2)|m_1m_2\rangle .
\]
On the primary the total $K_\mu$ sends $p_i^2$ to $12 z_\mu p_i$ and $p_1p_2$ to $4 z_\mu(p_1+p_2)$. These follow from the conformal commutator, or from the radial kernel of a mass module, as in §8. In detail, pairing $p^k|m\rangle$ with $e^{x\cdot P}|m\rangle$ gives $(k+1)!(2\bar z\cdot x)^k$ by differentiating $(1-2x\cdot y+x^2y^2)^{-2}$ in $y$. Differentiation also in $x_\mu$ gives the stated lowering coefficients by adjointness. Thus this state is an even spin-two primary. Its squared norm is $48+48+9\cdot16=240$ by the same kernel, since the three terms have different energies in each copy. Its pairing with $\sigma(x)\sigma(0)|0\rangle$ is $-24(\bar z\cdot x)^2$. Indeed the cross contribution at this order is $-((x\cdot P_1)^2+(x\cdot P_2)^2)/4$ on the mass product and the single-copy terms are orthogonal. In the $P_2(\eta)$ convention this gives weight $(2/3)\cdot 24^2/240=8/5$ for this primary alone, using the traceless projection as in §13.

This proves all gap statements and the counterexample. It uses no assumption of irreducibility under tensor products or uniqueness of the stress tensor among both parities. Such assumptions would be additional to the question.

**Numerical diagnostics.** `search/fermion.py` checks the Clifford identities, samples the positive homogeneous kernels, checks the charge calculation on linear Dirac solutions, counts weights in the exterior powers, and checks the spin-two overlap at six. See `output/fermion.txt`. The analytic construction is independent of these tests.


## 13. How much spin-two weight is forced near three?

<!-- stress-summary -->
**Computer-assisted (certified).** Under §1, with the same normalization of spinning blocks as in §11, define
\[
  {\cal T}_{\le}(d)=\sum_{\ell=2,\ 3\le D\le3+d}\kappa^2(4r_*)^{D-3},
\]
and use $\mathcal T_{<}(d)$ for the version with strict upper endpoint. The following bounds are strict. The first two columns of bounds are on the weight itself. The last two incorporate the external dimension directly. The lower bound on a ratio $s^2/\mathcal T$ is interpreted by cross multiplication if the weight vanishes. A dash gives no bound. This constrains the total coefficient even if there are many nearly conserved operators. No gap is used.

| $d$ | Lower on $\mathcal T_{<}$ | Upper on $\mathcal T_{\le}$ | Lower on $s^2/\mathcal T_{\le}$ | Upper on $s^2/\mathcal T_{<}$ |
|---:|---:|---:|---:|---:|
|0|–|0.283657|0.946518|–|
|0.00001|–|0.28368|0.946518|–|
|0.00005|0.025|0.28368|0.9465|–|
|0.000075|0.06|0.28368|0.9465|–|
|0.0001|0.16|0.28368|0.9465|–|
|0.0002|0.18|0.28368|0.94648|–|
|0.001|0.268|0.28368|0.94648|–|
|0.01|0.282|0.283745|0.9464|0.953|
|0.05|0.282|0.284|–|0.9478|
|0.1|0.2833|0.284|–|0.947|
|0.25|0.2833|–|–|0.94672|
|0.5|0.2833|–|–|0.94664|
|1|0.2833|–|–|0.94663|

**Computer-assisted (certified), with the Ward normalization below.** For the total stress tensor and the coefficient $C_B$ of one free real scalar in the same convention, this gives
\[
    \frac{C_T}{C_B}>0.946518.
\]
The lower bound uses no further spin assumption. As a **separate conditional application**, suppose the stress tensor is the only spin two coupling to $\sigma\times\sigma$ with $3\le D<3.1$, including at dimension three. Then
\[
    \frac{C_T}{C_B}<0.947.
\]
The bounds in the table hold even if this uniqueness assumption fails.
<!-- stress-summary-end -->

**Proved Ward conversion.** Use the standard translation normalization and write $S_3$ for the area of the unit two-sphere. In the notation of [Osborn and Petkou, hep-th/9307010](https://arxiv.org/pdf/hep-th/9307010), eqs. (2.23), (3.1)–(3.2), (5.5), (6.14)–(6.15), (6.20), the stress tensor has two-point coefficient $C_T$ multiplying the standard traceless-symmetric inversion tensor. The coefficient for one real free scalar is $C_B=3/(2S_3^2)$. The two unit-normalized external scalars and $T$ have three-point coefficient $a$ multiplying $\hat X_i\hat X_j-\delta_{ij}/3$, with $2S_3 a=-3s$. Inserting a normalized stress state in (1) gives
\[
   \kappa_T^2=\frac{2a^2}{3C_T}=\frac{s^2}{C_T/C_B}.
\]
Indeed the contraction of the two traceless projectors made from unit axes is $\eta^2-1/3=(2/3)P_2(\eta)$. The same two separations as in §2 give the factor $(4r)^3$. As a check, the free-scalar coefficient in the rational expansion of `search/wick_test.py` is $1/4$. In an orthonormal basis with one axis in the direction of the Ward stress tensor, $\mathcal T_{\le}(0)\ge\kappa_T^2$. With only this axis contributing in $[3,3.1)$ equality also holds for $\mathcal T_{<}(0.1)$. This proves the two conversions. The general bounds on $\mathcal T$ do not use the Ward identity.

**Proved reduction to signs.** A record in `stress.jsonl` has the form `[kind,N,H,box,y,d,b,m]`. Use the first five entries as for a single exclusion, with $d,b$ in units of $1/U$, $U=10^8$. In the following formulas let $d,b$ denote the physical values after this conversion. Set $q=mU$ and $\alpha=+1$ for `th` (upper) or $-1$ for `tl` (lower). All ordinary, high-state and $\epsilon$ tests are unchanged except for the grouped spin two. With $A_2(D)$ its grouped action, impose
\[
 I>-\alpha q b(4r_*)^3,\quad
 A_2(D)\ge \alpha q\quad(3\le D\le3+d),\qquad
 A_2(D)\ge0\quad(D\ge3+d).
\]
Thus for an upper record $0>q(4r_*)^3(\mathcal T_{\le}(d)-b)$ and for a lower record $0>q(4r_*)^3(b-\mathcal T_{<}(d))$. The endpoint in the latter can be omitted by the sign on the upper ray. In particular the lower test uses $d>0$. Again all tails are covered separately by §5.

**Proved, normalized version.** For `cl` take $\alpha=+1$, for `ch` take $\alpha=-1$. In the formulas above replace $q$ by $m U b$ and the comparison value for $\mathcal T$ by $s^2/b$, where $b$ still denotes the positive record value after conversion. The strict identity test is now
\[
                         I>-\alpha m U s^2 (4r_*)^3 .
\]
Consequently `cl` gives $b\mathcal T_{\le}(d)<s^2$ and `ch` gives $b\mathcal T_{<}(d)>s^2$. As before the latter uses $d>0$. The ratio columns use these separate records and monotonicity in $d$. In particular this keeps the factor $s^2$ in the bound and in the Ward identity at the *same* dimension throughout.


**Computer-assisted (certified).** The checker `stress.py` forms the identity offset using $(4r_*)^3=6336-4480\sqrt2$ exactly. It subtracts $\alpha q$ times the shifted spin-two denominator from the numerator in the finite interval check. Both operations include the positive derivative denominator and the identity also includes the $2^N$ of `id_poly`. The two spin tests use respectively the chart of $[0,d]$ and a translation by $d$ in $z=D-3$. All signs are on closed boxes. The records selected for each target must cover the whole dimension rectangle of §1. A `tl` record of smaller width and a `th` record of larger width can be used by monotonicity. The lower and upper columns above include such implications of `stress_targets.jsonl`. Run `python3 stress.py` to check this supplement separately. The default checker includes it.


## 14. Wider window with an unrestricted spectrum near three

**Computer-assisted (certified).** The supplementary result of §11 can also be made insensitive to **both** ends of the spin-two spectrum. Use only unitarity and crossing of the identical scalar $\sigma$, in the setting of §11, again allowing any number of relevant scalars. For every row of the following table, define
\[
 {\cal W}(A,B)=
  \sum_{\ell=2,\ A<D<B} \kappa^2 (4r_*)^D(D-A)(B-D).
\]
Throughout the indicated initial range the indicated **open** interval must carry weight $\mathcal W(A,B)\ge1/C$.

<!-- interior-summary -->
| $s$ | $A$ | $B$ | $C$ |
|---|---|---|---:|
| $[0.587,1.1]$ | $3.135$ | $4.85$ | 335127890 |
| $[0.586,1.1]$ | $s+2.5$ | $2s+2.8$ | 3026 |
| $[0.586,1.1]$ | $3.1$ | $5$ | 325 |
| $[0.586,1.325]$ | $3.1$ | $5.5$ | 325 |
| $[0.586,1.352]$ | $3.1$ | $5.5$ | 266380696 |
<!-- interior-summary-end -->

**Proved corollary.** Under the assumptions of §1, replacing its upper endpoint by the upper endpoint of any such row is valid if the indicated spin-two weight is $<1/C$ when $s$ exceeds the upper endpoint of §1. In particular it suffices to have no coupled spin two in the corresponding open interval. All spins two at and sufficiently close to three, and those at and above the upper end of the interval, are unrestricted by this extra condition. The same conclusion follows if the additional condition is imposed throughout the starting range. The statement in §1 itself needs none of these restrictions.

**Proved reduction.** A record `["b",N,H,box,y,L,R]` of `intervals.jsonl` uses $L,R$ in units of $1/U$, with $U=10^8$. Its box is a closed $s$ interval times the full scalar interval $[1/2,3]$. The usual single test with threshold $R/U$ checks the identity, all other spins, all high states and the spin-two grouped action for $D\ge R/U$ and at $D=3$. Use $z=D-3$ and put $a=L-3U,\ b=R-3U$. In `intervals.py` the function `lower` additionally proves nonnegativity on $0\le z\le a/U$ using the same chart test as in §6. For $a/U\le z\le b/U$ one needs the analogue of (10) in §11, now with factor $(z-a/U)(b/U-z)$.

Specifically, at each of the two external corners of the affine lower bound let $Q>0$ be the lower identity value in the same units as the spin-two numerator. Use the interval chart on $[a/U,b/U]$, padding both polynomials to the same degree. Denote by $M_i$ the chart coefficients for the numerator lower bound, by $B_i$ those for
\[
              (Uz-a)(b-Uz)Z(3+z).
\]
Here $Z$ is the positive grouped denominator. Require $M_0,M_n\ge0,\ B_0=B_n=0,\ B_i>0$ for $0<i<n$. The checker uses an integer cost at least
\[
                 \max_{0<i<n}\left\lceil\frac{-U^2 M_i}{Q B_i}\right\rceil
\]
and at least one, for both corners and all subdivisions. It follows by the same crossing argument that the weight on $(L/U,R/U)$ is at least the reciprocal of the cost.

**Computer-assisted (certified).** Each row `[s0,s1,u,m,v,n,C]` of `windows.jsonl` requests a bound from $s_0/U$ through $s_1/U$ with $A=u/U+ms/100,\ B=v/U+ns/100$. An individual record can be used where $(L/U,R/U)$ is contained in $(A,B)$, since enlarging the interval increases the weight pointwise. The two linear inequalities are solved in `usable`, rounding the lower external endpoint up and the upper one down. Only records with computed cost at most $C$ are used. The resulting closed intervals must cover the whole requested range. Run `python3 intervals.py` for just this part. As with §§11 and 13, the default checker includes it.


## 15. Quantitative tests of the supposed gap

**Computer-assisted (certified).** Under §1 with no extra assumptions, let
\[
     {\cal M}_{\ell}(S)=\sum_{D\in S,\ {\rm spin}=\ell}
                            \kappa^2(4r_*)^{D-3}.
\]
This uses all coupled primaries of the given spin in $\sigma\times\sigma$. For scalars $\kappa^2$ is the usual squared scalar coupling. Here are strict lower bounds for $\mathcal M_\ell((a,b))$ and strict upper bounds for $\mathcal M_\ell([a,b])$. In particular even the spin-two sector well above conservation must be populated. The small upper bounds in the interior of the proposed gap constrain the effect of a possible extra operator. They do not prohibit an arbitrarily weak coupling in such an interval or exclude invisible operators.

**Computer-assisted (certified).** The second table bounds means of $D$ on each indicated interval, with the additional multiplier $1$ or $P(D)=(D-a)(b-D)$ on the measure $\mathcal M_\ell$. A bound in either direction also implies a nonzero denominator. Both endpoints can be included or omitted independently. The strict bounds apply to each such mean. In particular, the result need not identify an isolated operator at the estimated mean.

<!-- spectral-summary -->
| Spin | $a$ | $b$ | Lower, open interval | Upper, closed interval |
|---:|---:|---:|---:|---:|
| 0 | 3.55 | 4.15 | 0.0015 | 0.003 |
| 0 | 3.6 | 4 | 0.001 | 0.003 |
| 0 | 3.755 | 3.9 | 0.0001 | 0.003 |
| 2 | 3.001 | 5.5 | – | 0.014 |
| 2 | 3.01 | 5.5 | – | 0.00135 |
| 2 | 3.05 | 5.5 | – | 0.00036 |
| 2 | 3.1 | 5.2 | – | 0.00012 |
| 2 | 3.1 | 5.5 | – | 0.00023 |
| 2 | 3.3 | 5 | – | 0.00004 |
| 2 | 3.3 | 5.25 | – | 0.0001 |
| 2 | 4 | 7 | 0.000108 | 0.00016 |
| 2 | 4.5 | 6.5 | 0.000108 | 0.00014 |
| 2 | 4.9 | 6.1 | 0.00009 | 0.000128 |
| 2 | 5 | 6 | 0.00009 | 0.00012 |
| 2 | 5.2 | 5.8 | 0.00009 | 0.00012 |
| 2 | 5.3 | 5.7 | 0.00006 | 0.00012 |
| 2 | 5.35 | 5.65 | 0.000025 | 0.00012 |
| 2 | 5.37 | 5.63 | 0.000005 | 0.00012 |
| 4 | 5 | 5.05 | 0.002 | 0.01 |
| 4 | 5 | 5.1 | 0.002 | 0.02 |
| 4 | 5.001 | 5.05 | 0.002 | 0.01 |
| 4 | 5.005 | 5.04 | 0.0001 | 0.01 |
| 6 | 7 | 7.1 | 0.00001 | 0.01 |
| 6 | 7.005 | 7.05 | 0.00001 | 0.01 |
| 8 | 9.005 | 9.06 | 0.000001 | – |
| 10 | 11.002 | 11.1 | 0.0000001 | – |

| Spin | $a$ | $b$ | Weight | Mean above | Mean below |
|---:|---:|---:|:---|---:|---:|
| 0 | 3 | 5 | $P$ | 3.8 | 3.86 |
| 2 | 4 | 7 | $P$ | 5.4 | 5.6 |
| 2 | 4.5 | 6.5 | 1 | 5.3 | 5.7 |
| 2 | 5 | 6 | 1 | 5.465 | 5.545 |
| 4 | 5 | 5.15 | 1 | 5.015 | – |
| 4 | 5 | 5.2 | 1 | 5.02 | – |
| 6 | 7 | 7.1 | 1 | 7.015 | 7.045 |
<!-- spectral-summary-end -->

**Proved reduction.** In `spectral.jsonl` a record has the form `[kind,N,H,box,y,spin,a,b,h,m]` where $a,b,h$ are again stored in units of $1/U$, $U=10^8$. Use their physical values in this paragraph. Set $\alpha=+1$ for `wh`, $-1$ for `wl`. Impose the usual single test, with
\[
     I>-\alpha mU h(4r_*)^3,\qquad
     A_{\rm spin}(D)\ge \begin{cases}
          \alpha mU & (a\le D\le b),\\
          0 & (D\le a\text{ or }D\ge b).
       \end{cases}
\]
The second condition is on the grouped action at the recorded spin on its ordinary dimension range, with **both** inequalities required at $a,b$. For spin zero, the ordinary range begins at three and $\epsilon$ is tested separately with nonnegative action. Positive tails are treated exactly as in §5 and $b<H$ is required. Summing crossing gives the upper or lower bound claimed, with endpoints included for the upper result and excluded for the lower one.

**Proved reduction for the means.** Use the same record format with kinds `dl, dh` for the multiplier one and `pl, ph` for the multiplier $P$. Put $\alpha=-1,+1$ for lower and upper bounds respectively. Now require $I>0$ and replace the on-interval bound by
\[
  A_{\rm spin}(D)\ge
  \begin{cases}
     \alpha mU (D-h) &\text{for multiplier }1,\\
     \alpha mU^3 (D-h)(D-a)(b-D) &\text{for multiplier }P .
  \end{cases}
\]
Retain the exterior inequalities on both closed rays intersected with the ordinary dimension range. The right side after summation must give a strictly negative total, so the corresponding weight cannot vanish and the asserted mean follows by division. Each endpoint may instead use the zero lower bound. The polynomials to subtract have integer coefficients after substituting $D=\max(3,\ell+1)+z$ with the physical values $a,b,h$ on the $1/U$ grid.

**Computer-assisted (certified).** The checker `spectral.py` implements these tests with the same denominator and identity conventions as §13. It checks two finite intervals by the compact chart, and the remaining ray by translation. The record bounds must hold throughout the small dimension rectangle, with coverage for each target in `spectral_targets.jsonl`. For the weight tests the only implication used across different intervals is monotonicity of a nonnegative measure. Each mean is checked for the exact interval of use. The default checker includes this part and it can also be run with `python3 spectral.py`.


## 16. What is forced by just one scalar four-point function?

**Computer-assisted (certified).** There is a positive result for single-correlator crossing which complements the obstruction of §8. Here take ordinary identical-scalar crossing in three dimensions, with unit identity and the positivity, convergence and unitarity bounds of §§1–3. Use only $\langle\sigma\sigma\sigma\sigma\rangle$. There is no Ward, stress-exchange, spin-gap or odd-sector assumption. In particular we do not use any condition on $\sigma\times\epsilon$. Consider the measure
\[
         \mathcal S(a,b)=
              \sum_{\ell=0,\ a<D<b}
                      \lambda_{\sigma\sigma\mathcal O}^2(4r_*)^D .
\]
The intervals in this definition are **open**.

The first table allows **arbitrarily many scalars**. In particular on the whole N1 interval, $\mathcal S(1.001,1.479)>10^{-4}$. Every row forces coupled weight in the indicated interval. The second table assumes at most one relevant nonidentity scalar dimension coupling to $\sigma\times\sigma$. Under that extra assumption there is such a dimension and $a<e<b$. A row holds throughout its closed $s$ interval. No localization of $s$ inside an initial interval is claimed using the single correlator here.

<!-- solo-summary -->
| $s$ | $a$ | $b$ | Strict lower bound on $\mathcal S(a,b)$ |
|:---|---:|---:|---:|
| $[0.505,0.5405]$ | 1 | 1.479 | 0.0003 |
| $[0.505,0.5405]$ | 1.001 | 1.48 | 0.0002 |
| $[0.53,0.5405]$ | 1.003 | 1.48 | 0.00005 |
| $[0.5181,0.5182]$ | 1.002 | 1.414 | 0.0005 |
| $[0.5,0.5005]$ | 0.99 | 1.5 | 0.1 |
| $[0.50001,0.5005]$ | 1 | 1.5 | 0.00001 |
| $[0.505,0.5405]$ | 1.001 | 1.479 | 0.0001 |
| $[0.5005,0.505]$ | 1 | 1.5 | 0.0004 |
| $[0.505,0.5405]$ | 1 | 1.48 | 0.001 |
| $[0.505,0.5405]$ | 1 | 1.5 | 0.01 |
| $[0.505,0.5405]$ | 0.9 | 1.55 | 0.32 |
| $[0.505,0.5405]$ | 0.85 | 1.6 | 0.4 |
| $[0.5181,0.5182]$ | 1 | 1.4135 | 0.0001 |
| $[0.5181,0.5182]$ | 1 | 1.414 | 0.001 |
| $[0.5181,0.5182]$ | 1.005 | 1.42 | 0.000013 |
| $[0.53,0.5405]$ | 1.003 | 1.482 | 0.00007 |

| $s$ | $a$ | $b$ |
|:---|---:|---:|
| $[0.505,0.51]$ | 1 | 1.275 |
| $[0.51,0.515]$ | 1 | 1.375 |
| $[0.515,0.5175]$ | 1 | 1.42 |
| $[0.5175,0.52]$ | 1 | 1.43 |
| $[0.52,0.525]$ | 1 | 1.45 |
| $[0.525,0.53]$ | 1 | 1.46 |
| $[0.53,0.535]$ | 1.003 | 1.47 |
| $[0.535,0.5405]$ | 1.003 | 1.482 |
<!-- solo-summary-end -->

**Proved reduction.** Use the original single-correlator functional and coefficients of §4. For a type `f` record `["f",N,H,[s0,s1,a,b],y,q]` in `solo.jsonl`, divide the box entries and $q$ by $U=10^8$ to recover the physical values in the following argument. Require $q>0$ and $1/2<a<b<3$. Test the **same** $y$ on $[1/2,a]$ and $[b,3]$ in the scalar dimension. In particular it tests the identity and all ordinary and high-state signs. On $(a,b)$ impose the additional inequality
\[
                            q A_0(s,D) + I(s)>0 ,
\]
where $A_0$ is the grouped action on the scalar at $D$ through level $H-1$, stripped of $(4r_*)^D$. In `solo.light_bound`, `conv_even` on the single projection gives its numerator with the same positive derivative scale as `F[0][0]` for the identity. The latter is multiplied by the full scalar denominator $Z(D)$ by taking an outer product, and the checker clears the grid denominator and calls `light.test`. Summing the lower bounds in crossing gives
\[
       0\ \ge\ I(s)\big(1-\mathcal S(a,b)/q\big).
\]
If $\mathcal S(a,b)=0$ this contradicts $I>0$, and otherwise the inequality is strict because the inequality on $(a,b)$ was strict. This proves $\mathcal S(a,b)>q$. The argument applies also with a positive measure. It does not require $\mathcal S$ to be concentrated at the lowest scalar. The vanishing of any coupling at $D=1/2$ was proved in §3.

For the second table, type `s` records of §6 can cover the two sides using different functionals. In fact for an upper bound at $b$, a single functional valid at every $D\in[b,3]$ forces *some* nonidentity scalar below $b$, even allowing many scalars. Once there is just one relevant coupled dimension, it suffices to rule out $e\le a$ by a second functional. Any `f` record with an interval contained in $(a,b)$ can also be used in this argument.

**Computer-assisted (certified).** The target file `solo_targets.jsonl` stores `[kind,s0,s1,a,b,q]` with the same grid convention, using `f` for the first table and `s` with $q=0$ for the second. The checker tests closed coverage in $s$, including the two sides separately for the second table. It can use a higher price and a narrower interval in the first table by positivity. Run `python3 solo.py` to check this part separately. It is included by default.

**Proved comparison.** Such an interval for $e$ by itself would not suffice for an N1-type localization. For example throughout N1 the point $e=2s$ survives all finite single-correlator tests of §8, and $2s$ attains $1.01$ there. The primary application of the mixed calculation in §§1–7 is to exclude such an entire branch of scalar data.


## 17. Joint constraints on dimensions and couplings

**Computer-assisted (certified).** The interval products in §9 can be improved by keeping the dependence on the two dimensions. The simultaneous strict bounds below use the same assumptions and $L,V$ convention as in §§1 and 9. In this section $r=V/L$. The rows with subtractions of $s$ give, for instance, constraints on how much $r$ can vary **at fixed** $s$.

<!-- polish-summary -->
| expression | lower | upper |
|---|---:|---:|
| $L$ | 1.051825245 | 1.0518791807 |
| $r$ | 1.4565678432 | 1.4571671651 |
| $V$ | 1.5320858082 | 1.5327412435 |
| $L+2s$ | 2.0881288879 | 2.0881734712 |
| $r-12s$ | -4.7612127648 | -4.7606808349 |
| $V-10s$ | -3.6494097199 | -3.6487987565 |
| $20L+28s+e$ | 36.9574327559 | 36.9582507348 |
| $10r-90s-e$ | -33.4801480703 | -33.4748493506 |
| $10V-87s+3e$ | -25.5200766979 | -25.5140008705 |
<!-- polish-summary-end -->

**Proved reduction.** Take an integer mixed functional whose **ordinary** and **high-state** inequalities have been checked on a dimension box. It must satisfy
\[
       I/b+L^2\big(A+rC+r^2B\big)\le0,                        \tag{17}
\]
where $b=(4r_*)^e$, $M_0=\left(\begin{smallmatrix}A&C/2\\ C/2&B\end{smallmatrix}\right)$ is the low part of (5), and $I$ is its actual identity contribution. This is immediate from crossing, applying the functional and dropping nonnegative terms. There is no offset in (17). It is valid wherever the dimension box and the other assumptions hold, irrespective of how the functional was found or which OPE inequality it may have been used to prove.

The checker `polish.py` works on the four-dimensional box in $s,e,L,r$ stored as `reference` in `polish.json`. It checks the dimensions against the domain of every functional used here. Only the smaller region reaching this step of the proof has to be enclosed. The reference box simply sets units and coordinates for the next polynomial tests.

* Compute the controls of §9 for the light matrix and $I/b$, now with zero offsets and with degree six in each external dimension. As before one can take the smaller of the two lower bounds in the top left and for the identity. Take **lower** bounds for the other diagonal and twice the off-diagonal. All their multipliers in (17) are nonnegative. The scales, including the cleared light denominators, are the same for the four entries of each functional. This follows also from using `joint_matrix` exactly as in §9.
* In the two remaining coordinates keep quadratic Bernstein controls. If $x_0/D,x_1/D$ are the two $L$ endpoints, $D=10^6$, take pairs $(x,y)$ from $(x_0,x_0),(x_0,x_1),(x_1,x_1)$. Similarly use $(u,v)$ for $r$. The controls for $1,L,L^2$ are $1,(x+y)/(2D),xy/D^2$ and similarly for $r$. Thus, for the entries $A',B',C',I'$ from the preceding step, the array `product_jet` is
\[
        2D^4 I'+xy\big(2D^2 A'+D(u+v)C'+2uv B'\big).
\]
In the two dimension coordinates the controls from `external` still include the chart binomial factors. Divide by those two positive binomial coefficients. A single positive power of two per functional can also be divided out for convenience. Round **down** to integers. The result is a tensor with $7\cdot7\cdot3\cdot3$ entries in the usual Bernstein basis (normalized by partition of unity). It represents a polynomial $T_j$ which, up to a positive factor, lower-bounds the left side of (17). Consequently $T_j\le0$ is necessary. Different functionals may have completely different positive factors.
* To restrict from the unit interval to $[a/d,b'/d]$ in any of the four coordinates, the control of index $j$ at degree $n$ is a convex combination of the old controls. Use weights at index $i$ given by
\[
         d^{-n}[z^i] (d-a+az)^{n-j}(d-b'+b'z)^j .
\]
Indeed, summing the generating functions with degree-$n$ Bernstein weights for the new coordinate $t$ gives $(1-p+pz)^n$ at $p=((1-t)a+tb')/d$. This proves the formula as well as nonnegativity and unit sum. The checker may again round down, separately after each axis. The restricted tensor retains the necessary inequality.
* The data supply an integer vector $q$ for each target $q\cdot(1,s,e,L,r,V)<0$. The controls of these six functions on any cell, with $V=Lr$, are `coords` divided by the positive first entry $4\cdot6D^2$. This just uses the linear controls of the dimension coordinates and the above linear and product controls of the two couplings. With $X=(1,s,e,L,r,V)$ the verifier proves
\[
     \sum_j \frac{m_j}{10^{16}}\frac{T_j}{2^{90}}
              > \frac{q\cdot X}{10^{10}}
\]
by strict inequality at **every** control, using the restricted tensors and integer $m_j\ge0$. The displayed powers merely fix units for the saved multipliers. As each $T_j$ must be nonpositive, the advertised strict inequality follows.

**Computer-assisted (certified).** The `planes` array contains the vectors $q$ in table order, lower then upper. The `cells` array gives a closed dimension rectangle and one vector of multipliers per inequality. Each such rectangle is paired with the whole closed OPE bounds of §9. The union of these rectangles and the already excluded dimension rectangles must cover the closed dimension result of §1. The `supports` array indexes the functionals in `ope.jsonl` followed by `supplement.jsonl`, starting at one. The OPE records have already passed the entire checker. Each additional record goes through `verify.worker` as well. In this step even a type `v` functional is used **only** via (17), with no appeal to any exclusion conditional on an OPE sector. Thus these bounds do not feed back into §9 or the proof of the dimension rectangle. The default checker includes this step. The supporting weights can be found by a small floating-point linear program (`search/affine.py`). Only the integer comparisons just described establish the conclusion. The small-case diagnostic `audit.polish_test` tests the substitution and scales directly against uncompressed arithmetic.


## 18. Comparing the two spin-two couplings

**Computer-assisted (certified).** In the setting of §1 form two real vectors $X,Y$, indexed by the spin-two primaries in $3\le D\le 3+d$, with entries
\[
 X_{\mathcal O}=(4r_*)^{(D-3)/2}\kappa_{\sigma\sigma\mathcal O},\qquad
 Y_{\mathcal O}=(4r_*)^{(D-3)/2}\kappa_{\epsilon\epsilon\mathcal O}.
\]
Use the common spin normalization of (1), including zero couplings in either channel. Their norms are finite by radial convergence. Take $a=e/s$, the ratio of the two stress-tensor couplings by the Ward identity in §13. We **do not impose** that identity. The following strict inequalities hold independently of the dimension-three multiplicity and even without requiring the stress tensor in the crossing problem. The last column is a lower bound on $\cos\theta=X\cdot Y/(\|X\|\|Y\|)$.

<!-- angle-summary -->
| $d$ | $\|Y-aX\|^2$ below | $X\cdot Y$ above | $\|Y\|^2$ above | $\cos\theta$ above |
|---:|---:|---:|---:|---:|
| 0.01 | 0.85 | 0.279 | 0.276 | 0.77 |
| 0.1 | 1.25 | 0.177 | 0.11 | 0.637 |
<!-- angle-summary-end -->

**Proved consequences.** In particular there is a positive mixed contribution from at least one spin-two primary in the interval (or positive measure in the integral case). For a row with upper bound $b$ in the second column, take $a_0=1.41257/0.518154$ and let $t$ be the §13 strict lower bound on $\mathcal T_{<}(d)$, hence on $\|X\|^2$. We have $a>a_0$ and $a_0^2t>b$. Thus by Cauchy–Schwarz
\[
 X\cdot Y>\|X\|(a_0\|X\|-\sqrt b)>\sqrt t(a_0\sqrt t-\sqrt b)>0,\qquad
 \|Y\|>a_0\sqrt t-\sqrt b .
\]
The distance of $aX$ to the line spanned by $Y$ is at most $\|Y-aX\|$. This gives $\cos\theta>\sqrt{1-b/(a_0^2t)}$. The roundings in the final three columns can all be checked by rational squaring, as in `audit.angle_test`.

**Proved reduction.** In `angle.jsonl` the format is `["a",N,H,box,y,lo,hi,bound,m]`. Write $U=10^8$, $q=mU$, $b=$ `bound`$/U$. For each such record check the same signs as on a mixed tile with the replacement $I>-qb(4r_*)^3$. In addition, on the spin-two interval $3+\mathrm{lo}/U\le D\le 3+\mathrm{hi}/U$ check for its grouped action matrix $A_2$ that
\[
                A_2(D)\succeq q\begin{pmatrix}
                a^2&-a\\-a&1
                \end{pmatrix}.
\]
The right side is matrix convex in $a$, since only the first diagonal has curvature. For a dimension rectangle $[s_0,s_1]\times[e_0,e_1]$ the two tests at $e_0/s_1,e_1/s_0$ therefore suffice everywhere on the rectangle. Summing the signs in crossing gives $0>q(4r_*)^3(\|Y-aX\|^2-b)$ on this interval, with the obvious restriction of the two vectors to its indices.

**Computer-assisted (certified).** The checker `angle.py` uses the identity shift of §13 in `check_tile`, and the same positive derivative and grouped denominators for the added matrix check. At either ratio endpoint $u/v$, clear $v^2$ and subtract $q(u^2,v^2,-2uv)$ in the convention of storing twice the off-diagonal. Use the finite interval chart of §6 including both endpoints. A larger interval or a smaller bound implies the requested one by nonnegativity of the squares. `angle_targets.jsonl` gives the triples `[lo,hi,bound]` for which the dimension rectangle must be covered. This calculation is included by default and can be checked separately with `python3 angle.py`.


## 19. Reproduction, checks and limitations

### Verifying the certificates

**Computer-assisted (certified).** The command from `submission/` is

```sh
python3 verify.py
```

The default is eight workers on Linux using `fork`. The independent verifier only needs the Python modules at the top level, `intops.cpp`, the JSONL files at that level and `polish.json`. It compiles the integer extension from source and removes the temporary shared object. Use a writable directory. The verifier sets the numerical library thread counts to one. It validates every integer functional on the recorded box, including both the finite-dimensional polynomial inequalities and the signs at **all** energies above the chosen threshold. Neither choosing nor refining any functional is part of verification. See `output/environment.txt` for the environment used. The search directory, plots, outputs and mathematical literature are never consulted by the verifier.

* `python3 verify.py --main-only` checks all 1,298 dimension records and 29 unconditional OPE records, including all geometry and dependencies for the dimensions and the first bounds in §9. The 1,298 consist of 37 single, 980 mixed, two pole, 228 ratio-conditioned and 51 jointly conditioned records. The largest derivative order used here is 43 and the largest grouping threshold is 66. Counts are also given by order and threshold by the checker. The default run includes the additional bounds in §17.
* The further single-channel tests have their own files. There are 105 records for §11, 21 for §13, 185 for §14, 40 for §15 and 103 for §16 (including 91 with two pieces checked by the same functional). The highest order in these tests is 47 at threshold 72. The joint inequalities use four existing OPE records and two additional mixed functionals. Section 18 uses two mixed records. The short exact proofs of the order-three bounds in LIMIT.md §F and the two diagonal comparisons in DIAGONAL.md §2 are included as well.
* To inspect a particular functional one can put a line of `certificates.jsonl` into a fresh file and run `python3 verify.py --test-file FILE`. That mode proves no coverage or prerequisites. For a smaller but fully covered part of the numerical proof run the separate supplementary checkers identified in their sections, remembering that their targets can depend on the dimension enclosure.
* `python3 geometry.py` is a second sweep with the axes reversed. It reports the exact bounding rectangle of the complement of the main certificates and checks the support geometries, with the cost tests reserved for the full verifier. `python3 claims.py` independently checks decimal transcriptions in the tables, the directional consequences, the result statement and both widths with rational arithmetic. Neither command substitutes for proof of the signs.
* `atlas.html` is an offline interactive map from `search/atlas.py`. One can locate a certificate by line number, zoom to the boundary or inspect the prerequisites for a conditioned tile. The area left by the dimension tiles is computed by an integer sweep. The uncolored remainder within the bounding rectangle is only what has **not been excluded by those tiles**. It is neither a lower bound on the allowed region nor an estimate of where a solution must be concentrated.

**Computer-assisted (certified).** I ran the full verifier in an isolated directory containing the 34 files in `output/checker.sha256`, pinned to eight logical CPUs. The verifier reported PASS in 1876.9 seconds, with total elapsed time 31 minutes 34.43 seconds including cleanup. See [the verification log](output/verify.txt) and [the input check](output/manifest.txt).

### Additional tests and numerical discovery

**Numerical and exact diagnostics.** Run `python3 diagnostics.py` from this directory. The tests include a separate derivation of low-level moments from the uncleared angular equation, direct Taylor expansions, Wick contractions in both orderings, agreement of the accelerated tables with the Python version, rejection of altered inputs, pole removal and independent checks of interval formulas and signs. Some deliberately damaged test records emit `uncovered`. The diagnostics also exercise the analytic supplements at small orders. The Mellin tests include a numerical contour displacement and an exact check of the stress residues. The logs are in `output/`. For a higher-order spot check `python3 review.py` bypasses compression of all weight and moment arrays and checks one of the order-43 tiles with the full $\mathbb Z[\sqrt2]$ data. The independent replay of record 1293 passed in 46 minutes 5 seconds on a single logical CPU, as recorded in [output/review.txt](output/review.txt). Its purpose is to check the shortcuts on a difficult example. The proof uses the rigorous rounding bounds of §6 uniformly. I also repeated the signs of seven selected records, including both type `p` tiles and a conditional type `c` tile, with all C++ and compression disabled. Run `python3 baseline.py` for this optional check with Python integers. See [output/baseline.txt](output/baseline.txt).

**Heuristic and numerical.** For discovery I tried sampled conic problems, added violated constraints on progressively denser sets and tested integerized weights with exact all-domain tests. I subdivided boxes or changed order as needed, gave preference to boxes covering the remaining holes, and pruned the result by estimated verification cost. See [search/README.md](search/README.md) for programs, logs, provenance and instructions to repeat individual searches. The full integer outputs used to prove the bounds are supplied. Many different choices of solver tolerances, basis, chart subdivision and sampling density could work. No conclusion about a CFT is drawn from search failure.

### Unresolved issues and unsuccessful approaches

* **Proved limitation.** In finite-dimensional Euclidean tests even the requirement of a stress term with nonzero coupling cannot by itself exclude Wick dimensions by one correlator. The mixed calculation uses the isolated odd scalar in the other OPE. With Wick powers at $s\ge1$ even these mixed tests have the obstruction of §8. The stress coefficient in those constructions can tend to zero as the tests grow.
* **Numerical failures.** The identical-scalar search did not separate the desired island from the lower-$e$ branch. In the mixed problem treating the low three-point constants as a free matrix, or just increasing derivative order at fixed coarse box size, was inefficient near the island. Even with positive sampled margins, witnesses sometimes failed on the ordinary spin-two line, the varying odd legs, the tail square or the mixed light matrix. On the large-$s$ side the limiting trials near $e\simeq1.62$ were costly. I have no certified location of an optimal frontier. Some attempted bounds on the stress direction also failed the extra continuum test even after the ordinary checks passed. The final proof uses only successful records.
* **Heuristic limitation.** I tried building exact identical-scalar counterexamples with stress by deforming symmetric Wick expressions. Extra low scalars or signs of conformal-block coefficients obstructed the examples tested. I have neither an all-order positive solution with stress on the N1 Wick curve nor a proof ruling one out. Equations with singular boundary functionals, or a prior on the size of the central charge, are not covered by the finite-test impossibility result in general. The rigorous limitations proved in the attached files have the specific test classes and hypotheses stated there.
* **Refuted and open variants.** There is no unrestricted Ising localization under the stated assumptions if one also drops the upper initial dimension bound, by §12. The interval between this obstruction and the no-gap range proved here remains open in general. The broader conclusions of §§11 and 14 use their explicitly stated extra restrictions. No existence or uniqueness of a CFT in the small box, identification with a lattice model, or assertion of a true gap above the stress tensor follows from the excluded region.


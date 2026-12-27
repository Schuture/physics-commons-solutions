# Estimates for spherical layers on the lattice

**Proved.** In [germ.md](../scaling/germ.md), the first nonconstant dilation eigenvalue is simple in each spin parity sector. Here we transfer an estimate involving the **next** eigenvalue back to the lattice, without assuming a rate of approach to the continuum. Compare the odd-sector approximation in [Huang (16.2) and (16.21)](https://hexagonmath.org/pdf/2612.02399v2). We use a bound on two-by-two minors and the compactness argument of [screen.md](../scaling/screen.md) for both parities.

## D1. Joint limits across a gap

Use Euclidean spheres, and on the lattice take a layer of sites at distance at most 2 from a given Euclidean sphere about zero. Such a layer separates its inside and outside. Suppose $X_R,Y_R$ are real lattice variables of bounded second moments supported, respectively, within radius $(a+o(1))R$ and outside $(b-o(1))R$ as $R\to\infty$, $0<a<b$. Along a subsequence we have weak representatives $X,Y$ in the continuum $L^2$, i.e.
\[
   \mathbb E[X_R F_R]\longrightarrow\mathbb E[X F],\quad
   \mathbb E[Y_R F_R]\longrightarrow\mathbb E[Y F]
\]
for all fixed bounded continuous or polynomial cylinders in smooth spin smears. Indeed extract on a countable dense family by Cauchy–Schwarz and use N4 (the section on what observations determine) for convergence of the cylinder inner products. Extend by the same inequality and Riesz representation. Norms are at most the liminf along this subsequence, including for any fixed linear combination of finitely many variables treated at once. There is no initial assertion that $X$ is measurable on the inside.

For $a<c<b$ let $P_c$ be conditional expectation on the continuum germ of the sphere at $c$. Then
\[
   \lim\mathbb E[X_R Y_R]=\mathbb E[(P_c X)(P_c Y)].                    \tag{D1}
\]
For a fixed sufficiently thin open collar of that sphere, project each variable to an additional intervening lattice layer between its support and the collar, with gaps on both sides. These projections are uniformly bounded by the log ratio estimate of N1, with a constant depending on the gaps. This also works for variables of bounded first moment. The joint pairing, and the joint law of collar observations weighted by either one of the variables, are unchanged by projection due to separation. For readings of precision parameter $t$ in that collar, use (N4) to replace both projected variables by their posterior means at cost $C_N t^{-N}$ in limsup. For fixed $t$ the weighted data densities of these variables converge in $L^2$ of white noise. Indeed N4 gives compactness and the two displayed weak convergences identify the density limits, by integrating out noise in each finite cylinder of readings. The two posterior means are uniformly bounded and hence their product expectation converges as in N4. In the continuum the resulting posterior means are those of $X,Y$. First let $t\to\infty$, then shrink the collar, as in N4. This proves (D1). It includes a fixed cylinder on one side as a special case.

If $c<d<b$, apply (D1) to $X_R$ and any fixed cylinder supported strictly outside radius $c$, using that same sphere. Then
$\mathbb E[XF]=\mathbb E[(P_c X) F]$. Approximation of germ variables at $d$ gives $P_d X=P_d P_c X$. The corresponding relation for $Y$ holds towards smaller radii. In unit coordinates the map from $P_c X$ to $P_d X$ is $(c/d)^D$ by O1. Thus for all $a<c<d<b$,
\[
       \lim\mathbb E[X_R Y_R]=
         \langle (c/d)^D U_{1/c}P_c X,\ U_{1/d}P_d Y\rangle .             \tag{D2}
\]
The inequality $\|P_c X\|_2\le\liminf\|X_R\|_2$ has constant one even though an auxiliary bound for fixed intervening gaps was used. This feature allows iteration. Parity and zero mean are preserved.

## D2. Two singular values

Work in an odd or a centered even space. Put $\lambda=\Delta$ or $E$, respectively. Let $h>0$ be such that every other eigenvalue in this sector is at least $\lambda+h$, using O1, O2 and O10. For any fixed $q>1$ the conditional expectation across the lattice layers of radii $R,qR$ has second exterior power of operator norm at most
\[
                        q^{-2\lambda-h}+o(1).
\]
That norm is the supremum of absolute determinants of the two-by-two matrix of pairings of two orthonormal pairs on the respective layers (product of the two largest singular values, by singular value decomposition). For any sequence of such pairs extract representatives by D1. The two linear maps from pairs of coefficients to projected representatives at the intermediate spheres are contractions, by the norm-one bound for all linear combinations. In (D2) the second exterior power of $(c/d)^D$ has norm at most $(c/d)^{2\lambda+h}$, by the spectral decomposition. Let $c\downarrow1,\ d\uparrow q$. The estimate follows also if either radius is changed by $o(R)$.

For any fixed inner and outer support factors $C_0,c_0>0$, if $X_i$ are supported within radius $C_0 l$ and $Y_j$ outside radius $c_0 r$, $1\le l\le r$, all in the chosen sector, then
\[
 |\det(\mathbb E X_i Y_j)_{i,j=1}^2|
       \le C(l/r)^{2\lambda+h/2}\prod_i\|X_i\|_2\prod_j\|Y_j\|_2.      \tag{D3}
\]
Indeed take successive separating layers of doubled radii, starting beyond $C_0 l$ and above a fixed minimum radius, ending before $c_0 r$. Conditioning factors by the lattice Markov property. The exterior-power norm at each doubling is at most $2^{-2\lambda-h/2}$ for sufficiently large radius. All partial end steps cost at most one. This proves the estimate, with bounded or small radii covered by enlargement of the constant.

## D3. Calibrating a local variable

Use the spin or bond $A$ of [T3](charge.md), according to sector, with $N_l=\sqrt{g_l}$ or $d_l$ respectively. Then $C(r)=\mathbb E A_0 A_{r e_1}\asymp N_r^2$ by (Q4) or (E1) for the bond. By regular variation and iteration of a dyadic estimate,
\[
       N_l/N_r\le C_\epsilon (r/l)^{\lambda+\epsilon}.
\]
For $X_l$ in the sector supported in a ball of radius $C_0l$ with $\|X_l\|_2\le N_l$, and either choice of $\pm$, define
\[
 a_{l,r}^\pm=\frac{\mathbb E[X_l A_{\pm re_1}]}{C(r)} .
\]
For all $r\ge C_* l$ with $C_*$ sufficiently large, one has a limit $a_l^\pm$ as $r\to\infty$ with
\[
        |a_l^\pm|\le C,\qquad |a_{l,r}^\pm-a_l^\pm|\le C(l/r)^\zeta       \tag{D4}
\]
for some $\zeta>0$ independent of $X_l$. For $r\le r'\le2r$, use (D3) with rows $X_l,A_0$ and columns $A_{\pm re_1},A_{\pm r'e_1}$. Replace $A_0$ by its conditional mean on a small cube shell of radius comparable to $l$, and the column variables on shells of radii comparable to $r$. This preserves each entry separately, by separation. The norms are at most $C N_l,C N_r$ by (A2) (for small $l$ keep $A_0$ unchanged). Divide by $C(r)C(r')$ and get the bound $C(l/r)^{2\lambda+h/2}(N_l/N_r)^2\le C(l/r)^{h/4}$ for the absolute difference. Sum over doubled radii and one remaining step. The starting value at $r\asymp C_* l$ is bounded by Cauchy–Schwarz after the column replacement. This proves (D4).

**Numerical.** [charge.py](../tests/charge.py) and [output](../tests/charge.txt) check the exterior power bound on iterated conditional expectation for small strips by diagonalization and random determinants.

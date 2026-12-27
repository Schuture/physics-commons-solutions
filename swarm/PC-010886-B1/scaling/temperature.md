# A disk in complex temperature on the thermal scale

**Proved.** Write $\beta=\beta_c-t$, $t>0$ sufficiently small, $R$ the first dyadic crossing of [X3](../exponents.md), $W_R=R^3\sqrt{g_R}$. On the cubic torus of side $N\ge R$, the following polydisk in the **individual** complex parameters is free of partition function zeros for a fixed $c>0$ independent of $t,N$,
\[
              |K_e-\beta|< c/v_R,\qquad |h_i|<c/W_R .                 \tag{A8}
\]
There is also a fixed-size version at criticality, with base point $\beta_c$ and $R=N\to\infty$.

For common temperature and field increments $u,h$ in (A8) the infinite-volume pressure has a holomorphic continuation satisfying
\[
 \left|P(\beta+u,h)- P(\beta,0)-
                  u P_\beta(\beta,0)-\tfrac12 u^2 P_{\beta\beta}(\beta,0)\right|
                       \le C R^{-3}.                                 \tag{A9}
\]
In particular a thermal radius comparable with $t$ applies to every magnetic Taylor coefficient at zero field. For $a_j^\infty=(-1)^{j-1}\partial_h^{2j}P/(2j)!$ evaluated at zero field, write $\gamma_j=(j(6-p)-3)/Y$. Then, for every fixed $j\ge1$ and $l\ge1$,
\[
  \lim_{t\downarrow0}\frac{t^l\partial_\beta^l a_j^\infty(\beta_c-t)}
                            {a_j^\infty(\beta_c-t)}
           =\gamma_j(\gamma_j+1)\cdots(\gamma_j+l-1).                  \tag{A10}
\]
For $j=1$ this includes $\chi=2a_1^\infty$. In particular the radius of convergence of the temperature Taylor series of **each such coefficient** has logarithmic exponent one. We make no assertion that the radius of the pressure restricted to the zero-field temperature line is equal to $t$.

For comparison, [Ott, Theorem 1.3 and Corollary 1.4](https://arxiv.org/pdf/1905.12928) give local joint analyticity throughout the disordered region. See also the joint region from the strong-field expansion in [Wang, Corollary 8.2, (8.4)](https://hexagonmath.org/pdf/2612.07776v1). The point here is the size in both variables simultaneously at the critical point's approach. The argument combines the local grid integration of [J2–J5](grid.md) with a bound on complex marginal probabilities. The latter is applied only **after** integrating the small cells.

## A8. A bound on complex marginals of blocks

On the torus with zero field and coupling $\beta$ partition the sites into blocks of side comparable to $R$, with fixed upper and lower factors. Intervals of varying length in a rectangular grid are allowed. Let a perturbation consist of arbitrary complex functions $V_b$ of spins in each block $b$ and a fixed number of neighbouring layers of blocks, one function per block. There is a fixed $a_0>0$ such that if $\|V_b\|_\infty\le a_0$ for all $b$, then the tilted partition sum with weight $\exp\sum_b V_b$ does not vanish. Moreover its normalized log transform with value zero at $V=0$ is bounded in modulus by $C$ times the number of blocks. We first prove this for $N$ larger than a sufficiently large constant times $R$.

We use the following real input. Given **any** common pins, the conditional expectations of an observable $f$ of one block with $|f|\le1$ under two assignments at distance at least $L R$ from the block differ by at most $C e^{-cL}$, for large $L$ and $N\ge C_0 L R$. This includes complex-valued $f$. Indeed apply the log ratio proof after (G5) in [ghost.md](../ghost.md). With the common pins removed, the wired pair is at most $C e^{-cL}$ by the proof of (R5) in [response.md](../response.md), enclosing the block in a cube of a fixed multiple of $R$. To see directly why that proof applies on the torus, wire the exterior and inner sets separately, stop at half the separating distance, and select the disjoint enlarged crossing cubes strictly inside this annular chart, away from the inner wiring. Arbitrary identifications on their exterior are covered by (T2). The count and bound are the same. For a block larger than one $R$-cube by a fixed factor one can also add the costs of a fixed number of patches. The exponential log ratio gives the asserted oscillation by summation.

Now allow any subset of sites fixed at either sign, applying the perturbation also to terms involving pinned sites. For a complex probability on assignments of a block use norm equal to the sum of absolute values of its probabilities, equivalently the supremum of the absolute expectation over $|f|\le1$. Put $B=1+L^{-3}$. Choose a large fixed $L$ depending only on the preceding constants and geometry. Along the segment of tilts $\tau V$ from zero, suppose all pinned partition sums are nonzero and all the block marginal norms, again with any pins, are at most $B$. The norm on assignments of any union of $m$ blocks is then at most $B^m$ by successive conditioning. Indeed the conditional probabilities are quotients for the additional pins, and the same bound holds branch by branch.

For a test $f$ on block $b$ condition on all spins outside a cube around it with a margin of $L R$. The resulting conditional expectation depends only on a boundary strip of at most $C_1 L^3$ blocks. This strip accounts for both the lattice interactions and every $V$ meeting the cube. Inside the cube at most $C_2 L^3$ terms $V$ enter. The change in the conditional mean from the real law at $\tau=0$ is at most
\[
            2\delta/(1-\delta),\qquad \delta=e^{C_2 L^3 a_0}-1,
\]
if $\delta<1$. Indeed all relative weights differ from 1 by at most $\delta$ before normalization, including at any fixed exterior. By the real input the conditional function thus differs from a **constant** of modulus at most one (a reference real-law expectation) by at most $C e^{-cL}+2\delta/(1-\delta)$. Integrating this difference under the complex exterior law, the total block norm is at most
\[
         1+B^{C_1 L^3}\big(C e^{-cL}+2\delta/(1-\delta)\big)<B .         \tag{A11}
\]
Take $L$ large and next $a_0$ small, using $B^{C_1 L^3}\le e^{C_1}$. The argument is unchanged for a partially pinned block.

All the inequalities start strictly at zero. At a first obstruction the norms cannot reach $B$ by (A11). Nor can a pinned sum vanish, since on the interval up to that point the derivative of its log in $\tau$ is a sum of expectations of the $V_b$ and has absolute value at most $C\sum_b\|V_b\|_\infty$ by the bounded norms on their supports. Integrating gives a uniform lower bound at fixed finite volume for the modulus of each sum relative to its initial value. There are finitely many pins and blocks. This proves the assertions, including the log bound by integration. The log is holomorphic in the small polydisk by nonvanishing and simple connectivity. For $R\le N<C_0 L R$ the number of blocks is bounded, so decreasing $a_0$ gives the nonvanishing and log bound directly by expansion of the exponential. This last argument works also at $\beta_c$ with $R=N$.

## A9. Passing to the small perturbation of blocks

In the base torus law $\mu$ let $H$ be the formal log transform of the sum of **all** perturbation terms
\[
       V=\sum_e z_e B_e+\sum_i z_i\sigma_i .
\]
Write $H^*$ for $H$ less its pure-bond terms of degrees one and two. We prove a bound of $C N^3/R^3$ for the analytic sum of $H^*$ in (A8). This also proves analyticity of $H$ and nonvanishing of the partition function by exponentiating.

Use the shifted grid of J2 with top scale $\rho_* = 2^{n_*}$ a sufficiently small fixed fraction of $R$ up to rounding. Thus (A2), (A7) hold on its local scales using $t v_R\le C$ and (A1), and no small chart wraps around the torus. If $N$ is a multiple of $\rho_*$ the construction is unchanged except for periodicity. Here are details for other $N$. On each cyclic coordinate use $\lceil N/\rho_*\rceil$ intervals of as equal lengths as possible. Bisect each into integer halves differing by at most one down to scale 0. Equivalently partition by rounded dyadic subdivisions of each top interval, discarding duplicates. At scale $j$ the gaps are between $\max(1,c 2^j)$ and $2^j$ with an absolute $c>0$, and scale 0 puts every site in the grid. Take a uniform common translation of the resulting grid on the torus. The probability a fixed atom is within distance $y$ of the level-$j$ grid is at most $C y/2^j$ for $y\ge1$, by counting coordinate lines. This is the only geometric probability needed here. The open cells are rectangular, with at most eight children, possibly fewer near the bottom. Grid bonds having both ends on the grid are assigned to no open cell of that level.

Use $\rho_j=2^j$, $m_j=1+n_*-j$, $1<u<\ell$, $w=3-p_+/2>u$ as in J2. In this file the auxiliary exponent $u$ in estimates on the grid is distinct from the common temperature increment in (A9). Work at the radii $r_{n,a}$ of J2, suppressing the shift. The arguments of (J2)–(J6) are local and unchanged. The linear prediction uses the distance to the grid, and (J4) uses only the clearance of a smaller cell and its comparably sized enclosing cube, with the trivial estimate at bounded ratio. The number of descendants of side comparable to $\rho_j$ remains at most $C(\rho_n/\rho_j)^3$. Thus in particular, at $M_n=(\rho_n/R)^u$, $N_n=(\rho_n/R)^w$,
\[
      \|Y_P\|_n\le C\lambda m_n^6 M_n,\qquad
      \|E_P^1\|_n\le C\lambda^2m_n^{12} M_n N_n.
\]
For pure-bond terms of degree at least three we need an additional bound. In the first identity of (J2) retain only degrees at least two in the pure-bond part of $u_P$. It then contains only the terms estimated in (J6), hence
\[
 \|(u_P^0)_{\ge2}\|_n\le C\lambda^2 m_n^{18} M_n^2 .
\]
The same estimate holds for $(Y_P^0)_{\ge2}$ from the children. Consequently
\[
                \|(E_P^0)_{\ge3}\|_n\le C\lambda^3 m_n^{24} M_n^3.     \tag{A12}
\]
Use the majorant in J2. In a product of two factors one must have degree at least two, and all higher products cost at most a constant times the cube of the full norm.

As in (J7) integrate the top open cells simultaneously. Here the pure-bond constants are retained. Thus
\[
           H=\sum_{\rm top\ cells} c_P+\log\mu(e^{T_*}),
\]
where $T_*$ consists of the top centered functions and the original linear terms left on the top grid. Each $c_P$ has the sum in the second line of (J2). All these are genuine analytic identities at small radii by the norm estimates and exponentiation of the formal identities. Take top radii throughout. In $\sum c_P$, after removing pure-bond degrees one and two, linear spin means are zero. The remaining absolute sum is bounded by
\[
      C\frac{N^3}{R^3}\sum_{j\le n_*}m_j^{24}
       \big((\rho_j/R)^{u+w-3}+(\rho_j/R)^{3u-3}\big)
                        \le C'\frac{N^3}{R^3}.
\]
Here we used $O((N/\rho_j)^3)$ cells, (A12) and the bound for $E_P^1$. Both scale sums converge uniformly.

Group $T_*$ into functions on blocks given by the top grid rectangles (use half-open blocks including the lower faces), allowing adjacent blocks in their supports. By (J5) each centered top function costs $C\lambda$ in sup norm. The remaining $O(\rho_*^2)$ atoms assigned to each block have $\theta_{n_*}\le C\rho_*^{-3}$. Hence the required small bound $a_0$ holds when $\lambda$ is chosen small independently of the shift and all sizes. By A8 above the log is holomorphic and bounded by $C N^3/R^3$. The same bound holds for its remainder after removal of the pure-bond degrees one and two, by the scalar Cauchy estimate with the spin variables set to zero.

## A10. Getting rid of the weights

For each homogeneous Taylor polynomial $H^*_j$ of total degree $j\ge1$ we have the uniform bound $C N^3/R^3$ on every shifted polydisk of top radii, by the preceding estimates and one-variable Cauchy on lines. The polynomial itself is independent of shift. Its sup norm is logarithmically convex in the log radii. Indeed interpolate between any two positive vectors of radii by multiplying each component at the first by the ratio to the second raised to the strip variable (so the second is attained at 1), and hold arbitrary unit-disk factors fixed. The three-lines theorem applies on the strip since this is a finite polynomial. Maximize at the desired intermediate radii.

Consequently the **geometric mean** polyradius over shifts gives the same bound. By the probability estimate at the start of A9 and integration as at (J7),
$\mathbb E_{\rm shift}\log(1/\theta_j(a))\le C/m_j^2$.
Thus for each atom the geometric mean is at least $c\lambda/v_R$ or $c\lambda/W_R$. On halving all these radii the $j$-th polynomial gains $2^{-j}$. This gives a uniformly convergent sum with the required bound. This step does not replace a bound in sup norm by an absolute coefficient bound in arbitrarily many variables.

## A11. Infinite volume and derivatives

Divide by $N^3$ and restrict to homogeneous increments. At fixed $t>0$ the first two pure temperature derivatives per site are locally bounded at zero. One can see this without any torus correlation limit by evaluating the uniform remainder bound at two small distinct **real** increments. The pressures there and at zero converge by the boundary bond comparison of Z4, also when periodic boundary edges are added. Solving for the two lower coefficients gives boundedness. Thus normal families and agreement on real parameters prove convergence of the analytic functions and all derivatives on a smaller polydisk. Agreement on the real rectangle determines the limit by one-variable uniqueness twice. This proves (A9).

At fixed $j\ge1$, Cauchy in $h$ gives
\[
      \sup_{|z|\le c' t}|a_j^\infty(\beta+z)|\le C_j W_R^{2j}/R^3
                                \le C'_j a_j^\infty(\beta)
\]
by (Z2) and $tv_R\asymp1$. On a disk about 1 the functions
$a_j^\infty(\beta_c-\lambda t)/a_j^\infty(\beta_c-t)$
are thus uniformly bounded. On its positive real interval their limit is $\lambda^{-\gamma_j}$ by (Q1) and M3. Uniqueness of the holomorphic limit proves convergence with all derivatives, giving (A10). The same arguments give joint analytic convergence of the scaled pressure **change in field** (M7) near each $(s,0)$ with $s<0$ in its normalized thermal and field parameters. For this conclusion subtract the zero-field expression before multiplying by $R^3$ in (A9). For each fixed $s<0$ the first dyadic crossing corresponding to $-s/v_R$ is comparable to $R$.

Finally, the radius for each $a_j^\infty$ in temperature is at least $c't$ as just shown. It cannot exceed $t$ since continuation along the real disordered interval agrees by uniqueness with $a_j^\infty$ there, which tends to infinity at criticality. This proves the asserted logarithmic exponent.

**Numerical.** [complex_temp.py](../tests/complex_temp.py) and [output](../tests/complex_temp.txt) test the conditional estimate (A11) with arbitrary interior pins in a small ring, the norm bound on the exterior by conditioning one site at a time, three-lines interpolation on homogeneous polynomials and the cubic scale sums. The exact small-cell recursions used in (A12) are among those in [grid.py](../tests/grid.py) and [output](../tests/grid.txt).

## A12. Spatial moments and the second-moment length

**Proved.** Let $X$ be either $D_q=\sum_y |y|^q G_\beta(0,y)$ with $q\ge0$ real and **Euclidean** norm, or $\xi_2$. Let $b=(3-p+q)/Y$ in the first case and $1/Y$ in the second. The conclusions of (A10), including the radius statement, hold with $X,b$ in place of $a_j^\infty,\gamma_j$. We take $0^0=1$. The real-axis regular variation follows from (Q3) and its majorants, with $D_q\asymp R^q U_R$, $U_R=R^3g_R$. We give the complex bound needed to justify differentiation, treating $q>0$ since the case $q=0$ was just proved.

On a torus and for a Fourier mode $k\in(2\pi/N)\mathbb Z^3$ take $h_x=z_1 e^{ik\cdot x}+z_2 e^{-ik\cdot x}$. Differentiate the log partition sum once in each $z$ at zero and divide by volume. At any uniform coupling $\beta+u$, $|u|\le c't$, this gives
\[
     \left|\sum_{y\in\mathbb T_N}e^{-ik\cdot y} G_{\beta+u}^N(0,y)\right|
                   \le C W_R^2/R^3=C U_R .
\]
Here $G^N$ is the torus pair, which has zero one-point terms by spin reversal even at these complex couplings. The subtracted terms in A9 have no field dependence, so the bound follows from Cauchy in $z_1,z_2$ on disks of radius $c''/W_R$, using (A8)–(A10)'s finite-volume proof.

Choose a smooth nonnegative compactly supported function $\varphi$ in $1/2<|x|<2$ with $\sum_{S=2^j,\ j\in\mathbb Z}\varphi(x/S)=1$ off zero. This can be obtained by subtracting two dilates of a monotone radial cutoff with its transition compactly inside $(1,2)$. Write $f(x)=|x|^q\varphi(x)$. For $N>5S$ the weights $f(y/S)$ using centred representatives are the periodization of a function with absolute sum of Fourier coefficients bounded independently of $S,N$. Indeed the coefficients of the continuous periodization of period $N$ are bounded by
\[
          C (S/N)^3(1+|m|S/N)^{-5},\quad m\in\mathbb Z^3,
\]
by integration by parts. Their sum in absolute value is bounded and the series may be restricted to lattice sites.

It follows that for each $S\ge1$ the sum
$\sum_y f(y/S) G_{\beta+u}(0,y)$
has a holomorphic extension to $|u|<c't$ of modulus at most $C U_R$. Take $N\to\infty$ using the finite bounds, normal families and convergence on the real interval by uniqueness (any local subsequential limit satisfies the Gibbs specifications). For real $u$ in this interval and $S\ge R$ its absolute value is at most $C U_R e^{-c S/R}$ by (I5), since the corresponding crossing radii are comparable. The explicit interpolation in [Y4](edge.md) gives the same form of bound with a smaller $c$ on $|u|\le c't/10$. Multiply the bounds by $S^q$ and sum over dyadic $S\ge1$. No smaller scales contribute on the lattice. This gives a holomorphic continuation of $D_q$ bounded by $C_q R^q U_R$ on the smaller disk.

As in A11 this proves the derivative limits. Both $D_2$ and $D_0$ divided by their base values converge to nonvanishing functions on compact subdisks in the scaled variable. Thus their normalized quotient has a holomorphic square root with positive real base value there, giving the result for $\xi_2$ as well. Divergence at criticality again bounds all these radii from above by $t$.

**Numerical.** [fourier_moments.py](../tests/fourier_moments.py) and [output](../tests/fourier_moments.txt) test the complex mixed field derivative and the Fourier bound on small tori, and the scale-uniform absolute sums for annular weights. See [free_edge.py](../tests/free_edge.py) for the real-to-complex interpolation test.


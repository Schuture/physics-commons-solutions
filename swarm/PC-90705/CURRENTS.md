**Summary (verification supplement).** This file gives a second route to the spectral and local-operator inputs for the entropy calculation. It uses the plane six-vertex theorem [DKLM], the published crossing theorem [DST] and the estimates in `BETHE.md`. It does not assume the December torus limit theorem. The central issue in this route is exhaustion of all low-energy states. The heat trace at high temperature controls the number of copies of the oscillator representation but could miss individual additional states. The last step detects such a putative additional state by positive contractions on shrinking intervals.

# From plane currents to the full circle spectrum

We use the references, conventions, Appendices A, C and D.1–D.3 of [the main notes](NOTES.md), and the spectral estimate (E1) proved in [the Bethe supplement](BETHE.md). The argument in Appendix D for neutral probes only needs the strip bounds of Sections 2.2–2.3 and Appendix A and the locality bound (14), together with the specified plane input. In this file the sharp leading coefficient has not been used as an input.

## F.1. Uniform vacuum gap from random-cluster cuts — proved

We first establish for even $M\ge N$, $N$ sufficiently large,
\[
         1\le \operatorname{Tr}U_N^M\le1+C e^{-b M/N}             \tag{F1}
\]
with absolute $b>0$ of unspecified size. This is the weight-two version of the estimate [B, Proposition 6.1, (6.2)] used by [P, Section 5]. We verify it directly from [DST] using the cuts of C.1. The switching argument follows the idea of [B, Section 6.4].

Write $F(N,M)$ for the unnormalized critical random-cluster sum as in C.1. A horizontal dual cut prevents a handle in the thickening of the open primal graph, since that graph lies on a cylinder. In each of $\lfloor M/N\rfloor$ disjoint windows of height $N$ there is conditional probability at least $p_*>0$ of a cut in a band inside the window, uniformly in the other windows by C.1. Hence by the loop count there
\[
 Z_{N,M}=2^{-NM/2}F(N,M)\big(1+O(e^{-b M/N})\big).                 \tag{F2}
\]
We may decrease $b$ as necessary.

Compare two copies of the torus, each of height $M$, to the torus of height $2M$. They can be viewed as two sheets over the same base with the top and bottom glued by either the identity or the exchange. The total sums of random-cluster weights, in these two cases, are $F(N,M)^2$ and $F(N,2M)$. For $J=\lfloor M/N\rfloor$ windows as above use the three bands of C.1 in each, with local height parameter $N$. Call a window successful if there are bottom and top cuts in both sheets. By the uniform lower bound in C.1 this has conditional probability at least $p_*^4$ under either gluing given all other windows. Write $S$ for the set of successful windows.

Fix a nonempty set $S$. Record in its windows the lowest bottom and highest top cuts, as in C.1. For each $j\in S$ there are two bottom records $U_j^0,U_j^1$ and two top records $V_j^0,V_j^1$. Make all successive exterior pieces straight, i.e. go from $V_j^a$ to $U_{j'}^a$ for the next successful window $j'$ in cyclic order, using the same index $a=0,1$. This is just a choice of labels. Sum the exterior weights with all record conditions and the constraints that the intervening unsuccessful windows fail. For fixed records this gives a common nonnegative factor independent of how the interiors connect the sheets. The extreme-cut conditions are read entirely from these exterior pieces together with the cut edges. No independence of the two sheets under the failure constraints is needed.

The two possible interior factors in window $j$ are
\[
 L_j^d=\prod_{a=0,1} K(U_j^a,V_j^{a+d\bmod 2}),\qquad d=0,1.
\]
For any vector $(d_j)_{j\in S}$ the sum over records of the exterior factor times $\prod_j L_j^{d_j}$ is exactly the random-cluster sum restricted to this $S$ on the gluing with parity $\sum_jd_j\bmod2$. Indeed at a cut the two vertex sets are separated by closed edges of weight one. Thus the products count each glued graph with its full weight. To make the identification with the original sheets, choose the labels at one seam and follow them cyclically, relabelling after each switch. The net permutation at the seam is exactly the prescribed parity. This gives a bijection for each fixed switch vector, including when some records agree, since the labels in the bijection are fixed independently of the records. Translations between sheets preserve the grid because $M$ is even.

By (C3) in both directions $|L_j^0-L_j^1|\le\rho(L_j^0+L_j^1)$ for some $\rho<1$. Subtract and add the sums over the two parities. For fixed records these operations replace the interior factors by $\prod_j(L_j^0-L_j^1)$ and $\prod_j(L_j^0+L_j^1)$ respectively. Each parity occurs $2^{|S|-1}$ times. Thus the absolute difference of the two restricted sums is bounded by $\rho^{|S|}$ times their sum. For $S=\varnothing$ this last inequality is automatic. Under either gluing, by successive conditional expectations,
\[
            \mathbb E \rho^{|S|}\le (1-p_*^4(1-\rho))^J .
\]
Summing over $S$ yields
\[
 |F(N,M)^2-F(N,2M)|\le C e^{-b M/N}
                      (F(N,M)^2+F(N,2M)).
\]
By (F2), $Z_{N,M}^2/Z_{N,2M}=1+O(e^{-b M/N})$ for large $M/N$. Since $Z_{N,2M}\le\lambda_N^M Z_{N,M}$, this gives (F1) there. Bounded ratios are covered by (C2) and monotonicity of $\operatorname{Tr}U_N^M$. In particular by letting even $M\to\infty$ for fixed $N$ there is just one eigenvalue of absolute value one of $U_N$, and
\[
                        d_N\ge b/N .                                \tag{F3}
\]

## F.2. Small patches in the torus and cylinder — proved

We need the plane limit of height probes also at scales tending to infinity *inside* the larger rings. Here is a total variation comparison, specialized to $c=2$. For any square patch of arrows of diameter at most $r$, the unconditioned torus law and the plane law differ by at most
\[
        C\left(\frac{1+r}{\min(N,M)}\right)^{b'}                    \tag{F4}
\]
in total variation for an absolute $b'>0$. The same assertion with denominator $N$ holds in the stationary cylinder with the vacuum at the ends. Compare [P, Lemma 4.2] for the identification of the plane law on fixed sets.

Use the black-face graph of C.1. The law of the switches has random-cluster weight multiplied by $4^{-g}$ with $g$ the total genus. Given the switches, orientations are independent fair choices on the loops. The function $g$ is nondecreasing when edges are added. A handle, once present, has two intersecting homology classes in the thickening and these stay present in a larger thickening. Consequently, conditionally on any prescribed edge statuses, the switch law is stochastically dominated by the ordinary random-cluster law with the same prescriptions. This follows by positive association against the decreasing density. The random-cluster law in a planar box with arbitrary exterior is itself dominated by the wired law. These comparisons after partial edge revelation hold also by first conditioning on the entire exterior. We use [DST, Theorems 3 and 4, P1, P2, Proposition 1 and (2)] for the unique critical plane measure, absence of an infinite cluster and comparison. The critical plane law on switches will be the ordinary random-cluster law with $q=4$.

In an embedded square box of scale a sufficiently small fixed fraction of $\min(N,M)$, centered near the patch, compare both switch laws to an upper configuration with wired boundary. Reveal all primal components connected to the boundary of this upper configuration. Start with the boundary vertices, query incident unexamined edges, and whenever an open edge is found add its opposite end. At each query use the same uniform variable to sample the edge status for all three laws with their own conditional probabilities. Use a breadth-first order, or any deterministic order of incident unexamined edges given the discovered set. The order below the upper configuration persists. Indeed after the prescriptions already made, the wiring of remaining vertices in the upper configuration dominates the wiring for the other laws, and the genus factor can only decrease the open probability. This uses ordinary random-cluster comparison on the remaining graph with the prescribed open edges contracted and the prescribed closed edges deleted. The procedure is a coupling with the correct marginals since the next query depends only on past answers and unqueried coordinates are always sampled by the corresponding conditional rule. For a verification with this adaptive order, fix any bounded function of one of the three configurations in the box. After each revelation evaluate its expectation under that law conditioned just on its own prescribed edges. These values are a martingale in the **joint** exploration filtration, since the next edge is known given the past and has exactly the corresponding one-edge conditional law. One may complete each law with its prescribed conditional distribution at any stopping step. This gives the correct marginals also when the remaining configurations are coupled to agree.

By [DST, Proposition 2, P5a] as in C.1, there is a uniform positive lower bound for a dual circuit in a square annulus of ratio two, even given all edges outside a sufficiently large surrounding box. Apply this in the following direct exploration. With annulus radii $r_0,2r_0$ use the stopping step when a first vertex of the upper boundary cluster enters the box of radius $5r_0$. The smaller box of radius $4r_0$ is still untouched, since all queries up to that step were incident to vertices outside the larger box. Use successive $r_0$ decreasing by factors of eight, starting with $5r_0$ strictly inside the original wired box. Stop also if the exploration finishes. Reaching the next stopping radius requires failure of a surrounding dual circuit in the indicated annulus. The conditional probability of this circuit in the untouched box is bounded below by exactly the box comparison of C.1. Iterate this conditional bound on reaching the next radius, without querying the circuit events themselves, until the radius is a sufficiently large constant times $1+r$. This bounds the probability of reaching a buffer around the patch by the right side of (F4).

On the complementary event the edges queried in the upper exploration include a closed-primal dual circuit surrounding the buffer, with no edges strictly inside it queried. Indeed the outside edge boundary of the remaining region containing the patch gives a dual closed walk, from which one takes a surrounding simple circuit. All queried vertices of the growing cluster are accessible from the outside without crossing it. The crossed edges are closed in every configuration. The conditional laws strictly inside are identical free laws. The handle factor is determined outside since the enclosed patch is a disc separated by closed edges. Complete the coupling identically inside. A switch loop meeting the patch stays in this enclosed region, since the turns at a dual circuit run on its two separate sides. Thus the relevant loops agree and can also be oriented identically. In the plane the loops are finite almost surely by the same dual circuits around any fixed patch. This proves the comparison to the plane oriented loop law. All geometric estimates can use the square axes of the black lattice, with constant factors in diameter for their rotation by $45$ degrees.

To identify the plane law, first send $M$ to infinity through even values, at fixed sufficiently large even $N$. By (F1) and finite-dimensional spectral decomposition the unrestricted torus then has the stationary cylinder as local limit. The same limit holds conditioned on zero spatial period since the vacuum lies in that block. Now send $N$ to infinity. By [DKLM, Theorem 2.2 and (6)] after rotation this is exactly their plane measure. This proves (F4) with the stated law and also the cylinder comparison.

## F.3. Subsequence of spectra and a heat-trace constraint — proved

Use the rescaled generator $K_N=N(G H_N G^{-1}-E_0(N))/v$, with $v=\pi/2$. The spectral estimates (7), (8), (11), (12) are available without the torus limit, as in Appendix C. From any sequence of even $N\to\infty$ pass to a subsequence matching bounded windows of $K_N$ with multiplicity to the spectrum of a nonnegative diagonal operator $K$ on a separable Hilbert space $\mathcal E$. At this step the list of eigenvalues is unknown. Diagonalize also the row and the lattice translation. Order by energy and take limits of the successive levels. They have finite upper bounds at every fixed index by (E1) in sufficiently many fixed sectors. There are only finitely many indices in each bounded window by (11). Match the ordered bases to successive coordinate vectors of $\mathcal E$, extending embedded operators by zero. All spectral-window assertions use endpoints outside the limiting spectrum, other than including zero as the lower endpoint. The vacuum maps to a fixed vector $\Omega$ and is the unique zero-energy vector in the limit by (7),(F3).

For even $M$ with $M/N\to t>0$ we have
\[
 U_N^M\longrightarrow e^{-tK}\quad\text{in trace norm}.
\]
Indeed on a fixed window this is (7)–(8). The contributions from $ND\ge X$ to the row power are bounded by $C_t e^{-c_t X}$ using an even exponent near $M/2$, (C2) and (12). For large $N$ the indices with $ND<X$ are in the window of $K_N$ up to $X+1$ by (8). The trace tail of $e^{-tK}$ is small by (11). Rotate the same partition sum, using (E1) at $k=0$ and (F1) for $t$ small. We obtain
\[
 \operatorname{Tr} e^{-tK}
 =\exp\!\big(\tfrac{\pi}{6t}-\tfrac{\pi t}{6}\big)
             (1+O(e^{-b/t}))\qquad(t\downarrow0).                  \tag{F5}
\]
The constant $b$ can be decreased. Indeed $\operatorname{Tr}U_N^M=\lambda_N^{-M}\lambda_M^N\operatorname{Tr}U_M^N$. The same subsequence of widths works for each fixed $t$.

For use below define
\[
 O(t)=\prod_{p\ge1}(1-e^{-2\pi p t})^{-2},\qquad
 \mathcal Z(t)=O(t)\Big(\sum_{k\in\mathbb Z}e^{-\pi k^2t}\Big)^2 .
\]
These satisfy
\[
 \begin{split}
 O(t)&=t\exp\!\big(\tfrac{\pi}{6t}-\tfrac{\pi t}{6}\big)O(1/t),\\
 \mathcal Z(t)&=\exp\!\big(\tfrac{\pi}{6t}-\tfrac{\pi t}{6}\big)\mathcal Z(1/t).
 \end{split}                                                       \tag{F6}
\]
Here $O(1/t)$ on the first right-hand side denotes the product at reciprocal argument. Thus (F5) cannot accommodate $\mathcal Z(t)+e^{-Et}O(t)$ as a lower bound for all $t>0$, at any finite $E$, because the additional term divided by the exponential is asymptotic to $t$.

Here is an elementary verification of (F6). Put $q=e^{-2\pi t}$ and $(q)_n=\prod_{r=1}^n(1-q^r)$. Expanding by the finite $q$-binomial identity gives
\[
 \prod_{r=1}^n(1+zq^{r-1/2})(1+z^{-1}q^{r-1/2})
 =\sum_{l=-n}^n z^l q^{l^2/2}\frac{(q)_{2n}}{(q)_{n+l}(q)_{n-l}}.
\]
Indeed factor out $z^{-n}q^{n^2/2}$ from the reciprocal factors, and use that the coefficient of $y^j$ in $\prod_{i=0}^{m-1}(1+yq^i)$ is $q^{j(j-1)/2}(q)_m/((q)_j(q)_{m-j})$, by induction. Let $n\to\infty$ at fixed $z\ne0$, by absolute domination. Taking $z=1,-1,q^{1/2}$ gives products for the three sums
\[
 \sum_l q^{l^2/2},\qquad \sum_l(-1)^l q^{l^2/2},\qquad
 \sum_l q^{(l+1/2)^2/2}.
\]
In the last one include the factor $q^{1/8}$. Multiplying the products gives $2(q^{1/24}(q)_\infty)^3$, since $\prod_{j\ge1}(1-q^{2j-1})(1+q^j)=1$. The Fourier series of the periodized Gaussian gives the first sum at $t$ as $t^{-1/2}$ times its value at $1/t$, and interchanges the second and third in the same manner. This follows by integrating the Gaussian with frequency $l$ to obtain $t^{-1/2}e^{-\pi l^2/t}$ and shifting by $1/2$ for the alternating sign. Apply this to the product and take its positive cube root to get (F6).

**Space and time.** There is a selfadjoint generator $P$ for the limiting translations by even numbers of sites, commuting with $K$ and satisfying $|P|\le K$. Here and below a positive spatial translation shifts supports to the right, up to the arbitrary fixed orientation of the circle. To prove the bound, take a level with bounded $K_N$. Along a further subsequence the limit in the proof of (8) is
\[
 N g_N(x+iy)\longrightarrow
       (c_+ e^{\pi y}+c_-e^{-\pi y})\sin(\pi x),\qquad c_\pm\ge0,
\]
including first derivatives on the real segment, with $c_++c_-$ the limiting energy. Continue an argument of $r_N$ along $0\le x\le1/2$, on which the ratio is nonzero for large $N$. By the Cauchy–Riemann equations, $N$ times the change of argument tends to $c_+-c_-$. Since $r_N(1/2)$ is real and $r_N(0)$ a translation eigenvalue, the change times $N$ is in $2\pi\mathbb Z$ for even $N$. A diagonal subsequence therefore gives a momentum at each index, of absolute value bounded by its limiting energy. The sign is chosen to match the direction of translation. On the identified spaces the rescaled time evolutions and the spatial translations by even integers nearest to $Nx$ tend strongly, with adjoints, to $e^{itK}$ and $e^{ixP}$. This holds also when $t,x$ move to their limits.

A consequence used several times is the following uniqueness principle. A matrix element of a word
\[
 B_0 U(y_1)B_1 U(y_2)\cdots B_{r-1}U(y_r)\xi,\qquad
 U(y)=e^{i(tK+xP)},\quad y=(t,x)
\]
with fixed bounded operators and vector, which vanishes for all $(y_i)$ in a nonempty open set, vanishes everywhere. Indeed write each $y_i$ in coordinates along two independent future timelike directions. Each generator along those directions is nonnegative. In each coordinate separately one has a bounded analytic function in the upper half-plane continuous on the real axis. Boundary vanishing on an interval implies identical vanishing by reflection through zero. Start on an open rectangular subset and continue one coordinate at a time. This proof also works for products of conjugated operators acting on an invariant vacuum, since the cumulative positions and the relative positions are related by an invertible linear change.

## F.4. Compactness of smooth spin rotations — proved

Write $S^a$ for a spin component along any unit vector $a$, retaining the conjugation by $G$ in the transfer basis. The $z$ component is unchanged. For smooth real periodic $f$, consider
\[
 W_N^a(f)=\exp\!\left(-i\sum_j f(j/N)S_j^a\right).
\]
For $a=z$ we also consider $V_N(h)$ defined as in Section 5.1, now on the full Hilbert space, where in this supplement $h$ as **argument of $V$** denotes a real smooth compactly supported test on the universal cover $\mathbb R$, with $\int h=2\pi d$ for some integer $d$. Explicitly set $q_N=0$ on $[0,1/N)$ and give $q_N$ jump $-S_j^z$ at $j/N$ for all integers $j$ with spins repeated periodically. Then
\[
 V_N(h)=e^{i\int_{\mathbb R} h q_N},\qquad
 q_N(x+1)=q_N(x)+k_N,\qquad k_N=-\sum_j S_j^z .
\]
Use the analogous notation $V_N^a$ with axis $a$. The height prescription, which can equally be obtained by global spin rotation from the one for $z$, fixes the scalar phases. The support assertion in Section 5.1 applies to all sectors, by the known fractional part of the height at the starting face. In particular for a test in a lifted proper arc this operator has a local realization up to an enlargement by $O(1)$ sites. It is a product of single-site rotations times a scalar. The angles vary by cell integrals of the test, up to multiples of $2\pi$. For example this follows by summing the jumps from the origin and reducing the angle differences modulo $2\pi$ at the seam.

Denote the periodization of $h$ by $h^\circ$. Fix $h_0$ of integral $2\pi$ with $h_0^\circ=2\pi$ and $\int x h_0(x)\,dx=0$, for instance $2\pi$ times a convolution of the indicator of $[-1/2,1/2]$ with an even smooth compactly supported probability density. Put $L_N=V_N(h_0)$. Then exactly
\[
 V_N(h)=L_N^d W_N^z(f_h),\qquad
    -f_h'=h^\circ-2\pi d,\qquad \int_0^1 f_h=\int_{\mathbb R} x h(x)\,dx.       \tag{F7}
\]
Indeed $h-dh_0$ has integral zero and equals the negative derivative of a compactly supported function. Periodizing that function gives $f_h$, by integration by parts first against $x$, and then against $q_N$ for the operator identity. Conversely $W_N^a(f)$ can be written as a product on arbitrarily short arcs, by partitioning $f$ and taking lifted negative derivatives as tests. Any $V_N^a(h)$ can also be so written by subtracting one test of integral $2\pi d$ in a small arc and applying this rule to the rest.

For a product $V$ of rotations about a fixed axis with angles $f_j$ and nearest differences $\delta_j$ reduced modulo $2\pi$ into $[-\pi,\pi]$, one has
\[
 V^* K_N V + V K_N V^* \ \le\ 2K_N+\frac{N}{2v}\sum_j\delta_j^2.    \tag{F8}
\]
By global symmetry take the $z$ axis. On one bond the two conjugations cancel the sine term, and the change in the sum has norm at most $1-\cos\delta_j$, by the spin-flip matrix on the two unequal bits. The subtracted ground energy is scalar. This proves (F8). In particular each of these smooth rotations and its adjoint sends vectors of bounded energy expectation to vectors of bounded energy expectation, uniformly in $N$. The assertion holds also for a fixed finite number of such products. Their images of any fixed finite-dimensional energy subspace are precompact in the matched Hilbert space since squared tails above energy $R$ are $O(1/R)$.

We spell out continuity in the test, to avoid assuming field operators or termwise convergence of microscopic sums. Global spin rotations near identity converge uniformly to identity **on energy-bounded sets of vectors**, uniformly in $N$. Indeed after a fixed energy cutoff only bounded spins occur since the space has bounded dimension by (11) and is invariant under $SU(2)$. For example, an irreducible spin $j$ requires $2j+1$ dimensions by the spin raising and lowering relations. The norm of any generator there is bounded by the largest spin. The tail of a vector of bounded energy expectation is uniformly small.

For $\|g\|_{C^1}\le1$ and small $t>0$, the spin rotation at angle $t g(x)$ about $z$ is a product of two rotations of **constant** angle $t$ about axes varying smoothly with uniformly bounded first derivatives. In the two-dimensional spin representation let $R(a,t)=\cos(t/2)1-i\sin(t/2)\,a\cdot\sigma$. Take
\[
 u=\cot(t/2)\tan(tg(x)/4),\qquad a_1=(\sqrt{1-u^2},0,u).
\]
The trace of $R(z,tg(x))R(a_1,t)^*$ is $2\cos(t/2)$, so this matrix is $R(a_2,t)$ with a real unit axis. Both axes have uniformly bounded first derivatives by the formula, extracting $a_2$ by division of the Pauli coefficients by $-i\sin(t/2)$. The $x$ component of $a_2$ is $-\cos(tg/2)\sqrt{1-u^2}$. Thus each axis stays in a fixed chart away from the poles. The rotation taking $z$ to it can be chosen as two fixed-axis rotations with angles bounded in $C^1$, using polar and azimuthal angles on the appropriate hemisphere. Each spatially varying rotation at constant angle $t$ is consequently a conjugate of a global rotation by products satisfying (F8). By the preceding energy bound and telescoping the two small rotations, $W_N^z(tg)$ tends to identity on vectors of uniformly bounded energy expectation as $t\downarrow0$, uniformly in $N,g$. This proves the required continuity. Other axes follow by spin rotation. The dependence on the axis also follows by conjugating with nearby global rotations and using (F8).

By precompactness, diagonal extraction on countable dense families, and this continuity, we may take all $W_N^a(f), V_N^a(h)$ to converge strongly with their adjoints. Write $W^a(f),V^a(h),L,k$ for the limits, with $k$ defined by its global circle group $W^z(c)=e^{ick}$ on constant functions. This group has integral weights since the rings are even. Convergence holds on every fixed vector by density of finite-energy vectors. The limiting operators for rotations are unitary, since the embeddings' range projections tend strongly to one. We can take $k$ diagonal on our basis, since $k_N$ commutes with the row, translation and Hamiltonian and is bounded on each window. The compactness and continuity arguments also apply to simultaneous finite lists of tests and to small motions of the tests with fixed winding. Translation by even shifts preserves the lifted-test convention, as the starting heights then change by integers. Thus $U(0,x)$ translates the tests, and in particular conjugates $L$ to $e^{2\pi i kx}L$ by (F7).

Write $\alpha_t$ for conjugation by $e^{itK}$ and $V_t(h)=\alpha_t(V(h))$, omitting the axis for $z$. If a lifted test and its small time evolution are to lie in a given arc, we always leave an open spatial margin and take the time short enough in comparison to that margin. Then (14) allows deleting exterior bonds at a cost tending to zero in norm. The same is true on any larger ring using the same physical time. In particular two such limiting operators commute if the arcs are disjoint, for times sufficiently small relative to the separation. We will call a product of finitely many such rotations and their short evolutions local in the enlarged arc. This convention is used separately for each fixed finite product before taking strong closures.

## F.5. Local identities on the line — proved

Use $m$ for the scaling length and $N$ for a larger circumference, both even, with $m\to\infty$ and $m/N\to0$. Tests of fixed compact support on the line now use mesh $1/m$ in a lifted chart of the $N$-ring. Time $t$ uses physical time $tm/v$. We add subscripts $m,N$ if necessary. Denote translation of test functions by $\mathsf t_t h(x)=h(x-t)$ and put
\[
 C_t h=\frac{\mathsf t_t h+\mathsf t_{-t}h}{2},\qquad
 S_t h(x)=\frac12\int_{x-t}^{x+t} h(y)\,dy .
\]
Their Fourier multipliers are $\cos(tw)$ and $\sin(tw)/w$ for $w(\xi)=2\pi|\xi|$. The pairing $(h,g)$ in this section is the real integral of the product. We want the following two operator identities, written with the convention that the scalar on the right multiplies the identity when no other operator is specified,
\[
 \begin{split}
 V_t(h)V(g)V_t(h)^*V(g)^*
       &=\exp\big(i(h,S_tg)/(2\pi)\big),\\
 V_t(h)V_{-t}(h)
       &=\exp\big(i(h,S_{2t}h)/(4\pi)\big)\ V(2C_t h).
 \end{split}                                                       \tag{F9}
\]
Here each spatial test has mass in $2\pi\mathbb Z$, and the same spin axis is used throughout each identity. There is no restriction on that axis.

The precise assertion on the lattice is that each residual $B$ (left side minus right side) satisfies
\[
 \operatorname{Tr}(\rho_N B^*B)\longrightarrow0                    \tag{F10}
\]
for both the vacuum state and
$Q_N=U_N^{2AN}/\operatorname{Tr}U_N^{2AN}$
from (C4), with $A$ fixed as there. For the second state there is a detail about spin symmetry. At the isotropic point $Q_N$ commutes with all physical spin rotations in the conjugated basis. Indeed on conjugating the site bits of alternate factors one can turn the row into the usual rotation-invariant rational transfer up to phases. More explicitly let $Z$ denote the bit diagonal matrix with entries $1,-1$. In the basis of Appendix A,
\[
          L(u)=(Z\otimes1)(P-u1)(1\otimes Z).
\]
Here $P$ is the bit exchange. To check this, the exchange term is unchanged and the other term is $-u Z\otimes Z$. In the auxiliary product the factors on the site bits can be moved to the far right. Moving the auxiliary $Z$'s through the factors $P-u1$ in alternating pairs conjugates these factors by $Z$ on alternating sites. Thus
\[
 T_N(u)=G'\,\operatorname{Tr}_{\rm aux}\prod_j(P_{{\rm aux},j}-u1)
                    \,(G')^{-1} Z^{\otimes N}
\]
with $G'$ the product of $Z$ on one sublattice. Conjugation by either such $G'$ has the indicated action on the invariant transfer, since the latter commutes with $Z^{\otimes N}$. It agrees with conjugation by $G$ up to this choice and scalar signs. The last global factor disappears in every even power. This proves the symmetry, so it is enough to prove (F10) for $z$.

**Neutral probes.** Purify $\rho_N$ as a unit vector $\chi_N$, applying all operators to the physical copy only. Let $D$ denote the row logarithm as before. On the vector $\chi_N$,
\[
 \langle m(G H_NG^{-1}-E_0(N))/v\rangle=O(m/N).
\]
Indeed the first moment of $K_N$ under $Q_N$ is bounded by (C5), (C2), the bound $\|K_N\|=O(N^2)$ and exponential suppression of $D>D_*$ for sufficiently large $A$. For any two zero-integral tests, the moments
$\langle V_{m,N}(h)\chi_N, U_N^{mp} V_{m,N}(g)\chi_N\rangle$
at integer $p\ge0$ have the same plane limit as in D.1. In the vacuum this follows from the cylinder comparison (F4) and [DKLM, Theorem 2.8]. In the thermal case they are the expectation on the torus with $2AN+mp$ rows times
\[
   \operatorname{Tr} U_N^{2AN+mp}/\operatorname{Tr} U_N^{2AN}
        \longrightarrow1 .
\]
For the ratio, use $1-e^{-mpD}\le mpD$ and $\sum N D e^{-2AND}\le C_A$ by (C2), interpreting zero row eigenvalues by continuity. The two tests are bounded functions of the arrows in a patch of diameter $O_{p,h,g}(m)$, so again (F4) applies. The measure-valued tests and normalization are exactly those of D.1.

Thus the proof of D.2 applies to these vectors along every such sequence. It gives the plane Weyl operators and evolution for all finite products of neutral probes on $\chi_N$. One may use that proof on the enlarged Hilbert space of the purification, since it only uses Gram matrices and spectral multipliers on the displayed vectors. In particular for a finite list one can fix the countable total family of D.2 together with the list and all finite sums required for multiplication. With the notation there, the parameter of $V_t(h)$ is $e^{itw}u_h$, where $u_h=\widehat h/\sqrt{4\pi w}$. The two identities in (F9) follow from the Weyl rule since
\[
 \Im\langle e^{itw}u_h,u_g\rangle=-\frac{(h,S_tg)}{4\pi},
 \qquad
                (e^{itw}+e^{-itw})u_h=u_{2 C_t h}.
\]
This proves (F10) for the neutral tests.

**Charged probes.** For the first residual use $h-h_R,g-g_R$ where smooth compensators of the respective masses are rescaled into $[R,2R]$ and $[3R,4R]$. For large fixed $R$, the evolved compensators are separated from one another and from the probes by more than the required propagation distances. By (14), commuting and cancelling the extra factors costs $o(1)$ in norm for $m\to\infty$. The pairing on the right is unchanged by the finite spatial support of $S_t$ relative to the test support. The zero-mass formula and multiplication of tests therefore give (F10).

For the second residual take its unitary product form, multiplying the right-hand factor $V(2C_t h)^*$ onto the left. To infer the claim for the residual as written, we give the argument with the input vector shifted as well below. Compensate $h$ by $h_R(x)=R^{-1}\varphi(x/R)$ with $\varphi$ supported in $(1,2)$ and of the same mass as $h$. The scalar phase changes by $O_t(1/R)$ because $\|S_{2t}\|_{2\to2}\le 2|t|$. After commuting the remote factors past the near ones, the remote product
\[
 V_t(-h_R)V_{-t}(-h_R)V(2 C_t h_R)
\]
tends to the identity on $\chi_N$ in the order first $m,N\to\infty$, then $R\to\infty$. Indeed replace the time evolutions by identity starting from the right. Each partial product of the remaining unevolved remote factors on $\chi_N$ has expectation of the rescaled energy $O_t(m/N+1/R)$ by (F8) in units $m$ and the cell-integral bound of (D3). The squared norm cost for a single evolution through time $s$ is at most $2|s|$ times that expectation. With the evolutions removed, the product has test $2(C_t-1)h_R$ of zero mass. By D.1 its limiting Weyl norm squared is bounded by $C|t|\int h_R^2=O_t(1/R)$ since $|1-\cos(tw)|^2\le C |t|w$. This proves the assertion on the remote product.

To be explicit about the vector, for the difference in (F9) itself apply the neutral identity to $h-h_R$. Put $A=V_t(h)V_{-t}(h)$ and $D_0=V(2C_t h)$, and let $A_R,D_R$ have the same meanings for $-h_R$. After commuting remote factors we have $\|(A A_R-c_R D_0 D_R)\chi_N\|\to0$ at fixed $R$, where $c_R$ is the compensated scalar. We need $\|(A_R-D_R)\chi_N\|\to0$ in the successive limits. This follows by the very same removal of the time evolutions in $A_R$ on $\chi_N$ alone, since $D_R^*V(-2h_R)=V(2(C_t-1)h_R)$. Commuting $D_R$ to the left and using its unitarity now proves (F10) for the difference. This last reasoning works also for the adjoint versions by reversing the times and changing signs. All these uses of the larger ring are for the full Hilbert space and fixed support in scaled coordinates.

## F.6. Comparing local states in the spectral limit — proved

We now use $m$ as the circumference on which the spectral limit of F.3–F.4 was extracted. Let $I$ be an open arc of length $<1/2$. Consider uniformly bounded sequences of operators on its sites that converge strongly together with their adjoints in the identification with $\mathcal E$. They include the finite products local in $I$ in the sense of F.4, using cut dynamics. We may take any unital subalgebra of such sequences closed under adjoints and continuous functional calculus of its bounded selfadjoint elements. Denote the von Neumann algebra generated by the limiting operators by $\mathcal M$. The sequences on $I$ also act on the corresponding arc of sites of any even $N\ge m$ with the same origin and parity.

We record two precise continuity statements.

* Limits of either the $N$-vacuum or $Q_N$ expectations give normal states on $\mathcal M$, uniformly absolutely continuous on effects with respect to
\[
                  \vartheta(Y)=\frac{\operatorname{Tr}(e^{-2AK}Y)}
                                            {\operatorname{Tr}e^{-2AK}} .
\]
  The assertion holds for any $N\ge m$ depending on $m$. Uniform absolute continuity means an upper bound tending to zero with $\vartheta(Y)$ for $0\le Y\le1$.
* For the vacuum with $N/m$ bounded by a fixed $R$, the limiting state is also absolutely continuous on effects with respect to the vector state $\omega$ of $\Omega$. Here the estimate may depend on $R$.

First, for the vacuum the uniform bound follows at once from (C4) and the trace-norm convergence in F.3. For $Q_N$ it suffices to restrict to $ND\le X$ at a cost $C_A e^{-c_A X}$ in the state, by (C2). On any unit vector $\xi$ in this subspace and for an effect $Y$ as above, using $s=A m$,
\[
 \langle\xi,Y\xi\rangle^2
 \le e^{4sX/N}\|U_N^s Y U_N^s\|^2
 \le C_{A,X}\operatorname{Tr}(Q_mY).
\]
Indeed $U_N^{-s}$ on the subspace has norm at most $e^{sX/N}$, and the second step is (C4) with the preceding norm inequality from (18). Thus one can use the infimum over $X\ge1$ of $C_{A,X}'\sqrt{\vartheta(Y)}+C_A e^{-c_A X}$ as modulus, enlarged to a continuous majorant vanishing at zero if desired.

For the second assertion the precise row gap of (5) is not yet available. Instead compare two sizes $m'\le N'$ with $N'/m'\le1+\eta$. By (E1),
\[
 2m'\Delta_{m',N'}
   =\tfrac{\pi}{3}\left(1+\frac1{2r-1}-\frac2r\right)+o(1),
       \qquad r=N'/m' .
\]
By (F3) and continuity at $r=1$ we have $2\Delta_{m',N'}\le d_{m'}/2$ for all large $m'$ and a fixed sufficiently small $\eta>0$. Therefore the proof of (17) applies for this ratio. Iterate through a bounded number depending on $R$ of such comparisons from $m$ to $N$, taking even intermediate widths. The effect remains supported on at most half each width. We get an estimate $C_R\omega_m(Y)^{\alpha_R}$ for some $\alpha_R>0$.

Here are details on limits of states. To take limits of all bounded scalar sequences at once, use a positive norm-one extension of ordinary limits, obtained by a real Hahn–Banach extension of the limit on convergent sequences followed by complex linearity. Positivity follows from preservation of norm and value at $1$. This convention may equivalently be replaced by passing to subnets. If a bounded sequence tends strongly to zero, the bound just proved on its squared absolute value and Cauchy–Schwarz show that its limiting expectation vanishes. Hence the limits define functionals on the algebra of limiting operators. In using an effect there, take the selfadjoint part of a representative and clip its spectrum to $[0,1]$. This preserves the limit and gives a sequence of effects. This proves positivity, the norm-one property and the stated bounds for the functionals. These bounds extend them uniquely to normal states on $\mathcal M$. More explicitly, bounded approximations converging strongly with adjoints exist by the density argument of Section 7.1, applied to selfadjoints and then to real and imaginary parts. The Cauchy–Schwarz bound on differences in terms of $\vartheta$ makes their expectations Cauchy with limit independent of the approximation. For bounded strongly null families, $\vartheta(Y^*Y)\to0$ by trace-class tails. Positivity and the estimates pass by clipped approximations. They also give continuity under bounded increasing limits of positive operators, which proves normality. The same reasoning works on matrices, though only scalar expectations are used here.

Take $\mathcal M$ to include all the rotations and time translates local in $I$. For each fixed integer $R\ge1$ take the state from the vacuum at $N=Rm$ and then take a limit of these states as $R\to\infty$ on $\mathcal M$, using the same limit convention. Call it $\psi$. The uniform $\vartheta$ bound makes $\psi$ normal. Moreover
\[
                  P\in\mathcal M\ \text{a projection},\quad
                \omega(P)=0\quad\Longrightarrow\quad\psi(P)=0.   \tag{F11}
\]
Indeed each of the finite-$R$ states is zero on that fixed projection by the second comparison. No uniformity in its exponent as $R\to\infty$ is necessary.

Every residual $B$ of (F9) in a sufficiently small patch local in $I$ has $\psi(B^*B)=0$, as do its sufficiently small spacetime translates. This follows by (F10) and the cut approximation (14). More precisely, (F10) gives the assertion whenever $m,R\to\infty$ jointly, hence also for the two successive limits. The scalar bound for each expression is uniform once both parameters are large, since otherwise there would be a violating sequence. Crossing the coordinate origin is harmless by using a lift in $I$. To include a moved expression one may translate the whole product on the larger ring, cutting time evolutions with the same margins, and use invariance there.

For a normal state the support projection belongs to the algebra, and a bounded operator $B$ of zero squared expectation kills its range. For completeness, take the complement of the supremum of all projections of expectation zero. A finite join is still null by spectral calculus of the sum, then normality gives the assertion for the supremum. Apply the same observation to the spectral projections of $B^*B$ away from zero. Let $P_\psi$ be this support. By (F11) $\omega(P_\psi)>0$. Since $\alpha_t(B)P_\psi=0$ for $t$ in a neighbourhood of zero, $B e^{-itK}P_\psi=0$ there and hence for all real $t$ by positive-energy analyticity. Project to the vacuum by averaging over $t$, or take imaginary time tending to infinity in the decaying direction. Since the kernel of $K$ is one-dimensional and $P_\psi\Omega\ne0$, we have proved
\[
                         B\Omega=0 .                                \tag{F12}
\]
In particular this holds for every sufficiently short local relation anywhere on the circle.

## F.7. Extending identities from one patch — proved

Let $\mathcal E_0$ be the closed subspace generated by $\Omega$ using spacetime translations and all the smooth spin rotations $V^a(h)$ from F.4. It is reducing for these unitaries. For any real axis $a$ these rotations include the global rotations by the partition argument. We prove on $\mathcal E_0$ the identities (F9) on all sufficiently small patches. We will also need the following version with one additional vector.

Suppose $\xi\in\mathcal E$ is killed by all the residuals in one fixed nonempty open arc for all sufficiently small supports and times there, including sufficiently small spacetime translates of those residuals. Then the subspace $\mathcal E_1$ generated by $\Omega$ and $\xi$ in the same manner satisfies all the identities (F9) on sufficiently small patches anywhere, with the allowed patch size now possibly depending on that arc.

To see this, for a residual $B$ strictly inside the arc we have $B U(y)\xi=0$ on a neighbourhood of zero. Thus $B U(y)\xi=0$ everywhere by F.3, and likewise for $\Omega$ by (F12). Given any finite list of rotations supported on short arcs we can translate them independently so they all avoid the enlarged patch of $B$, leaving open margins. For all spacetime positions in a neighbourhood of these choices they commute with $B$ by (14). For either $\xi'=\xi$ or $\Omega$ we therefore have
\[
 B\, U(y_1)V_1 U(y_2)V_2\cdots U(y_j)V_j U(y_{j+1})\xi'=0
\]
on a nonempty open subset of relative positions. In fact commute $B$ through the operators at the successive cumulative positions and use $B U(\sum_i y_i)\xi'=0$. Analytic uniqueness in F.3 gives the identity for all the relative positions. Fragmentation in F.4 covers all rotation words. Thus $B$ kills the generated subspace, which is invariant under translations. This proves the assertion by translating each sufficiently short relation into the chosen arc. With $\xi=\Omega$ this proves the assertion about $\mathcal E_0$.

In F.8–F.10 we work on either such subspace, denoted by $\mathcal D$. On $\mathcal D$, (F9) holds for **all** lifted tests if $|t|$ is small enough, interpreting the pairings by periodization and integration on the circle. For the first identity, split both tests into sufficiently short pieces of integral in $2\pi\mathbb Z$. One can take differences between a test and a compact bump of equal integer mass in its support interval, partition the compact primitive of the difference, and take negative derivatives. Thus a finite splitting is possible on the cover itself. For a pair of pieces close on the circle, one can use common lifts with small span. If one piece is shifted by a whole turn to do this, (F7) gives a factor $e^{2\pi i k d}=1$ for the corresponding axis. Distant pieces commute by (14) and their pairing is zero. Multiply the commutation rules to obtain the first identity. For the second, add two tests using the first rule to commute the time-$t$ piece of the second with the time-$(-t)$ piece of the first. This adds precisely the cross term $(h,S_{2t}g)/(2\pi)$ in the exponent. Continue over a splitting. All statements are for times smaller than one common positive constant depending only on the patch size. Time translation gives the same rules with any time origin.

## F.8. The circle representation forced by the two identities — proved

Fix the $z$ axis first. For all real times $t,s$ the commutation angle of $V_t(h)$ past $V_s(g)$ is
\[
                 (h^\circ,S_{t-s}g^\circ)_{S^1}/(2\pi).             \tag{F13}
\]
Indeed write $t-s$ as an integer times a sufficiently short increment $r$. The second identity in (F9) expresses the operator at the next step in terms of those at the current step and the preceding step, up to a scalar. Thus the angles from the first identity propagate by
$S_{(i+1)r}=2 C_r S_{ir}-S_{(i-1)r}$. This proves (F13) without a small-time restriction.

**Constant modes.** Put $L_t=\alpha_t(L)$ and $Z_t=L_t L^*$. Using (F7), (F9) and (F13) gives
\[
 L_t L_s=e^{2\pi i(t-s)} L_s L_t,\qquad
 L_{t+r} L_{t-r}=e^{2\pi i r} L_t^2
\]
for all $t,s$ and sufficiently small $|r|$. Here $2C_r h_0$ has periodization $4\pi$ and first moment zero. Thus the $Z_t$ commute and $Z_{t+r}Z_{t-r}=Z_t^2$. With $Z_0=1$ this implies $Z_tZ_s=Z_{t+s}$ first for small $t,s$ by the midpoint identity, then everywhere since $Z_{nr}=Z_r^n$ for every integer $n$ and small $r$. The cocycle law $Z_{s+t}=\alpha_s(Z_t)Z_s$ shows that $Z_t$ commutes with $K$. We write
\[
                         Z_t=e^{2\pi i t(j-1/2)}.                   \tag{F14}
\]
This defines a real diagonalizable generator on the successive finite-dimensional eigenspaces of $K$, by continuity. It commutes with $k$ and the groups $W^z(f)$ and all their time translates, since derivatives of periodic functions have zero integral in (F13). The same commutation with $W^z(f)$ and its translates holds for $L$.

One has $L^*jL=j+1$ by (F13). On a joint vector of $K,j$ with eigenvalues $E,j_0$, the operator $L$ changes the two eigenvalues to
\[
                    E+\pi(2j_0+1),\qquad j_0+1,                    \tag{F15}
\]
by $e^{itK}L=Z_t L e^{itK}$. A global spin rotation flipping $z$ sends $L$ to $L^*$ and $Z_t$ to $e^{-2\pi it}Z_t^*$, hence $j$ to $-j$. Since the vacuum is a singlet and is the sole vector at energy zero up to multiples, $j\Omega=0$. At this point $j$ has not been assumed integral on other vectors.

**Oscillators.** Let $e$ be one of the real orthonormal cosine and sine functions of frequency $w=2\pi p$, $p\ge1$, and choose the mean-zero primitive with $-f'=e$. Set $X_t(a)=\alpha_t(W^z(af))$ for real $a$. It is strongly continuous in both parameters. The commutation angle of $X_t(a)$ past $X_s(b)$ is
\[
                  ab\,\sin(w(t-s))/(2\pi w).
\]
Different modes commute at all times, by (F13). By (F9) the following is a Weyl system on just two real coordinates. We include the reduction because an equation on a dense set of times alone could otherwise leave extra variables.

Take a real vector space with formal basis $x_t$, $t\in\mathbb R$, and alternating form $\sigma(x_t,x_s)=\sin(w(t-s))/(2\pi w)$. Define the Weyl product for a finite sum $v=\sum_i a_i x_{t_i}$ by
\[
 R(v)=\exp\!\left(-\tfrac i2 \sum_{i<l} a_i a_l\,\sigma(x_{t_i},x_{t_l})\right)
                   \prod_i X_{t_i}(a_i).
\]
The commutation rule makes this independent of order and grouping, with $R(v)R(v')=e^{i\sigma(v,v')/2}R(v+v')$. The vectors
$x_{t+r}+x_{t-r}-2\cos(wr)x_t$ for small $|r|$ are in the radical of the form. By the second equation in (F9), every real multiple of one has Weyl operator one, using a lifted negative derivative to represent $W^z(af)$ with mean-zero $f$. The primitive in (F7) after applying $C_r$ is just $C_r f$. Hence the system descends to the quotient by these relations. The same relations hold there for arbitrary $r$ by iterating with small equal increments, adding the recurrences in each direction. Put $y_t=x_t-\cos(wt)x_0$. The relations about centers $t,s,0$ imply
$y_{t+s}=\cos(ws)y_t+\cos(wt)y_s$. For instance subtract $x_{t-s}+x_{s-t}=2\cos(w(t-s))x_0$ from the sum of the equations about $t,s$ and divide by two. Taking $s=\pi/(2w)$ gives $y_t=\sin(wt)y_{\pi/(2w)}$ after shifting the argument. The two remaining coordinates are independent by their nonzero pairing.

Thus in Weyl notation we have a position $q_e$ from $x_0$ and momentum $\Pi_e$ from $2\pi w x_{\pi/(2w)}$, with
\[
 [q_e,\Pi_e]=i,\qquad
 \alpha_t(q_e)=q_e\cos(wt)+\Pi_e\frac{\sin(wt)}{2\pi w}.             \tag{F16}
\]
All such statements denote identities of the corresponding bounded one-parameter unitaries, with no differentiation of a lattice limit. The formula for $\Pi_e$ follows by the quarter-period shift. In particular the canonical pair $Q=\sqrt{2\pi w}\,q_e,\ P_0=\Pi_e/\sqrt{2\pi w}$ rotates by angle $wt$.

**Multiplicity and energy.** We give a verification of the oscillator representation fact used here. Write $R(z)$ for the Weyl operator with coordinates $z=(u,v)$ in the last canonical pair. It obeys $R(z)R(z')=e^{-i(u v'-v u')/2}R(z+z')$. The strong integral
\[
 E_*=\frac1{2\pi}\int_{\mathbb R^2} e^{-|z|^2/4}R(z)\,d^2z
\]
is a projection with $E_*R(a)E_*=e^{-|a|^2/4}E_*$. Indeed $E_*^*=E_*$, and in the product integral for $E_*R(a)E_*$ at fixed total Weyl argument $v$ substitute the two integration variables $z=(v-a)/2+y$, $z'=(v-a)/2-y$. The Gaussian factor is $e^{-|v-a|^2/8-|y|^2/2}$. The phase is the exponential of $-i/2$ times the determinant of $y,v+a$. The $y$ integral gives $2\pi e^{-|v+a|^2/8}$. This proves the identity, including idempotence at $a=0$. The translates $R(z)E_*\mathcal D$ span densely. In fact integrating $R(z)E_*R(z)^*$ against $e^{-\varepsilon |z|^2/2}d^2z/(2\pi)$ gives the integral of $e^{-|v|^2/4}R(v)$ against the Gaussian probability of covariance $\varepsilon 1$ in $v$, tending strongly to one.

These matrix elements identify the Hilbert space with one harmonic oscillator tensored with $E_*\mathcal D$. For example the oscillator can be taken as the one-mode version of D.1 with Weyl parameter $(u+iv)/\sqrt2$, which has exactly these vacuum matrix elements. Its coherent vectors are total by the power series there. Match $R(z)\xi$ for $\xi\in E_*\mathcal D$ to that coherent vector tensored with $\xi$ using equality of Gram matrices. The rotation is implemented on the oscillator by the energies $w n$, $n\ge0$, because the Weyl parameter rotates by $e^{itw}$. The remaining evolution on $E_*\mathcal D$ is the restricted evolution since $E_*$ is invariant, and its generator is nonnegative. This proves the energy additivity without a change of ground energy.

Apply this to any finite set of the commuting modes. The other mode groups commute with the corresponding projections and act on the remaining space. A vector of energy $E$ must be in the oscillator vacuum for every $w>E$, by the one-mode statement. Removing finitely many modes with $w\le E$ then expresses this vector in oscillator levels over the simultaneous vacuum space
$\mathcal R=\bigcap_e E_{*,e}\mathcal D$. This is consistent for increasing sets of modes by using the same vacuum vectors at each step. Since $K$ has discrete spectrum, we get the oscillator Fock space over $\mathcal R$, and
\[
 K|_{\mathcal D}\simeq
      \sum_{p\ge1}2\pi p(n_{p,+}+n_{p,-})+K|_{\mathcal R}.          \tag{F17}
\]
Here $+$ and $-$ just count two oscillators per frequency. The operators $k,j,L$ preserve $\mathcal R$ by commutation. The mean-free part of the position field has mode variances $1/(4\pi w)$, exactly those of (29). The position formulas extend from trigonometric polynomials to smooth tests by F.4, and the momentum unitaries extend by square summability on the oscillator vacuum and density of finite-mode vectors. We use $\Pi(1)=2\pi j$ for the mean momentum and $Q(f)$ for the spin field represented by $W^z(f)$, so
\[
 Q(f)=k\int f+\sum_e q_e\,(-f',e),\qquad
 \Pi(g)=2\pi j\int g+\sum_e\Pi_e\,(g,e).
\]
The sums of rapidly decreasing coefficients determine Weyl operators as just described. Every statement in this subsection holds for other axes by global rotation.

## F.9. Filling the charges by independent chiral spin rotations — proved

On $\mathcal D$ the group $e^{i\Pi(g)}$ is locally obtainable as in (32), now also before identifying the multiplicity space. Indeed for $g$ supported in a short arc take $h=2\pi g/s$ in a lift of the arc, with $\int g/s=d\in\mathbb Z$. Use $s\downarrow0$ through such values. In $V_s(h)V(h)^*$ the constant-coordinate factor from $L^d$ is $e^{i\pi s(2d j-d^2)}$ by (F14)–(F15), and any $k$ phase cancels. This converges after removing the scalar to $e^{i2\pi j\int g}$. In each oscillator (F16) gives a Weyl operator with coefficients
\[
 2\pi(g,e)\frac{\cos(ws)-1}{s},\qquad
 (g,e)\frac{\sin(ws)}{ws}
\]
of $q_e,\Pi_e$, up to scalar phase. After removing the phases the Weyl parameters tend to those of the momentum group, by the vacuum variances and rapid decrease for smooth tests. For each $s$ the scalar phases are convergent by the same decrease. Thus the unitary and its adjoint have the asserted strong limit on $\mathcal D$. This establishes locality against the corresponding unitaries of **all** axes with disjoint supports. Indeed for fixed sufficiently small times the precursors commute by (14) on the limiting space, and $\mathcal D$ reduces all of them. Take their strong limits on $\mathcal D$. This reasoning also applies to $W^a(f)$ with disjoint support.

Use the half-sum and half-difference convention solely in this paragraph and the next two, and denote the two fields for each axis by
\[
 R_\pm^a(f)=\tfrac12\big(Q^a(f)\pm\Pi^a(f)/(2\pi)\big).
\]
They are $1/\sqrt2$ times the currents in (33) on the oscillator part. Their groups are products of the two commuting groups at the same $f$ since $\int f'f=0$. By (F16) and conservation of $k,j$, their time evolution translates the test by $\mathsf t_{\pm t}$, respectively. Indeed $Q(f)$ evolves to $Q(C_t f)+\Pi(-S_t f')/(2\pi)$, and $\Pi(f)/(2\pi)$ to $\Pi(C_t f)/(2\pi)+Q(-S_t f')$. The translations in these formulas are exact for all times.

The two opposite chiralities commute even with **different spin axes**. First take both tests supported in short arcs. A common time translation puts the two supports in disjoint arcs because their velocities are opposite. Apply the preceding locality result and undo the time translation. Partition arbitrary tests into short ones, using the scalar Weyl phases within each axis and chirality, to get the general claim.

The unitary $D_+=e^{i\pi R_+^x(1)}$ commutes with $K$, since its test is constant. It sends $R_+^z(1)$ to its negative and leaves $R_-^z(1)$ unchanged. To see the first assertion about the charges, the product $D_+ e^{i\pi R_-^x(1)}$ is the physical rotation through $\pi$ about $x$ with the sign convention of $W$, hence reverses the $z$ fields by the lattice rotation law and the construction of the momenta. The second factor commutes with $R_+^z(1)$. The assertion for the other chirality is immediate from opposite commutation. Since $R_\pm^z(1)=(k\pm j)/2$, the effect on eigenvalue pairs is
\[
                           (k,j)\longmapsto (-j,-k).               \tag{F18}
\]
All these statements about generators can equivalently be read on the joint eigenvectors of their groups commuting with $K$.

For every integer $d$, $L^d\Omega$ lies at $(k,j)=(0,d)$ with energy $\pi d^2$ by (F15). Thus (F18) supplies a vector with $(k,j)=(-d,0)$ at the same energy. By (E1) the energy on the full limiting $k=-d$ sector is at least $\pi d^2$ in the rescaled units. This vector must therefore be in the oscillator vacuum space $\mathcal R$, by (F17). Applying the integer powers of $L$ to these vectors gives for every $k,j\in\mathbb Z$ a unit vector in $\mathcal R$ of energy $\pi(k^2+j^2)$ with those charges. They are orthogonal by their charges. All belong to $\mathcal E_0$ because $D_+$ is obtained there by the same limiting operations.

Consequently the heat trace on $\mathcal E_0$ is at least $\mathcal Z(t)$ for every $t>0$. On any $\mathcal D$ of F.7, a single extra independent oscillator vacuum vector, after choosing it to be an energy eigenvector in the orthogonal complement, would add $e^{-Et}O(t)$ for some $E<\infty$. This contradicts (F5)–(F6). Since (F17) exhausts that subspace, we have proved
\[
 \begin{gathered}
 \text{On }\mathcal E_0\text{ the spectrum is exactly (5), with the indicated multiplicities.}\\
 \text{Every vector }\xi\text{ satisfying the local annihilation condition of F.7 belongs to }\mathcal E_0 .
 \end{gathered}                                                     \tag{F19}
\]
In particular the oscillator vacuum is one-dimensional for each given integer pair $(k,j)$ and there are no other charges **on this subspace**. The identifications with (55) are canonical up to one phase for each $k$ once the phases along $j$ are chosen by $L$. In fact take the unit vector with $j=0$ as the constant rotor wave function and $L$ as multiplication by $e^{2\pi i\beta}$. By (F7) and the mode formulas the multiplier $V(h)$ then has the additional slope phase $k\int xh(x)\,dx$ and the oscillator part in (55).

## F.10. Point operators and possible remaining levels — proved

There are two consequences of (F19) needed to handle $\mathcal E\ominus\mathcal E_0$. In the following let $P_0$ denote the projection to $\mathcal E_0$.

**Local detection.** For every open arc $I$ of length $<1/2$, let $\mathcal M(I)$ be generated on $\mathcal E$ by the limiting rotations of all axes and their time translates local in $I$ as in F.4. Then
\[
                          P_0\in\mathcal M(I).                     \tag{F20}
\]
Indeed every operator commuting with $\mathcal M(I)$ sends $\mathcal E_0$ into vectors killed by the local residuals inside $I$ and their small translates, which are in $\mathcal M(I)$. By (F19) such vectors belong to $\mathcal E_0$. This applies to the adjoint as well, so $P_0$ commutes with the commutant, proving (F20).

**Point compression.** For a bounded sequence of local effects supported in arcs shrinking to a single point, take a weak operator limit $X$ on $\mathcal E$ along any further subsequence. Then
\[
                         P_0 X P_0=c P_0.                          \tag{F21}
\]
The compression to $\mathcal E_0$ commutes with $V^a(h),W^a(f)$ and the momentum groups supported away from the point, by disjointness and (14), followed by the local limit of F.9. For each axis the point cutoff from Section 6.3 extends commutation with the $W^a(f)$ and momentum groups to arbitrary smooth $f$. To recall the argument, translate the point to zero and let
\[
 u_m(x)=\bigg(\sum_{p=1}^m \frac1p\bigg)^{-1}\sum_{p=1}^m\frac{\cos(2\pi p x)}p .
\]
It is one at zero and tends to zero in the norm with squared Fourier weights $1+|p|$. Subtract $f(0)u_m$ from $f$, then cut to zero near the point with arbitrarily small $H^1$ error at fixed $m$. For the latter step the function vanishes linearly there, giving an $O(\sqrt\delta)$ derivative error with a cutoff of width $\delta$. Convergence of the groups on $\mathcal E_0$ follows from the vacuum variances of the oscillators, strong continuity of the zero-mode groups and density of finite-mode, finite-charge vectors. The argument for another axis follows also by conjugation with a global rotation on $\mathcal E_0$.

For $z$, this commutation forces the compression to be scalar in each $(k,j)$, since the global groups include the two charges and the oscillator groups are irreducible within each such pair. For example the Gaussian projections of F.8 and their translates give all finite-mode matrix elements, and the simultaneous oscillator vacuum at given charges is a line. By a $V(h)$ of integral $2\pi$ supported away from the point and (F7), the compression commutes with $L$ as well. Its scalar is therefore independent of $j$. By $D_+$ of (F18), built from the $x$ groups, it must be independent of $k$. This proves (F21).

## F.11. Exhaustion of the full Hilbert space — proved

We finish by excluding additional levels, even if they seem invisible from the vacuum. We do this by using F.6 at a second, intermediate circumference. The use of the thermal test state in (F10) is important in this step.

Suppose $P_0\ne1$ in the spectral limit extracted on a sequence of circumferences $N$. The state $\vartheta$ of F.6 on that limit space assigns strictly positive weight to $1-P_0$, since its density is injective. By (F20) and bounded strong approximation there are lattice effects $Y_N$ supported in arcs of $n_N=o(N)$ sites for which
\[
                 \omega_N(Y_N)\to0,\qquad
      \operatorname{Tr}Q_N Y_N\to\vartheta(1-P_0)>0 .               \tag{F22}
\]
In detail, take a sequence of open arcs of lengths tending to zero around the same point. For the $j$-th arc approximate $1-P_0$ in its two expectations to within $1/j$ by an effect built out of the local generators and continuous functional calculus, as in Section 7.1. Such an effect is realized by a strong limit of lattice effects there, using the cut evolutions and spectral clipping. Convergence holds in both expectations by the matching of $\Omega_N$ and the trace-norm convergence of $Q_N$. Pass to a diagonal sequence. We can center the lattice arcs at the origin by translation, keeping track of parity.

Take even $m=m_N$ with $n_N=o(m)$, $m\to\infty$ and $m=o(N)$, for instance an even integer close to $\sqrt{(1+n_N)N}$. Apply F.3–F.10 afresh on these **smaller** circumferences. Pass to a further subsequence throughout and use primes for the new limiting objects. The local operator $Y_N$ can also act on the $m$-ring, with the same support coordinates. Extract a weak limit $X$ in the new matching. By (F21), $P_0' X P_0'=cP_0'$.

Fix an arc $I$ of length $<1/2$ about the point. Smooth $Y_N$ in time in $m$ units with a smooth probability density $w$ supported in a sufficiently short interval about zero. This means the average on the $m$-ring of
$\exp(itK_m)Y_N\exp(-itK_m)$.
Cut the dynamics to $I$ by (14), which costs $o(1)$ in norm. Call the cut average $Y_N'$. It is the **same** bounded local matrix acting on either ring. On the $N$-ring its expectations in both states differ by $o(1)$ from those of $Y_N$, since there too we can restore the evolution at physical times $tm/v$ with norm error $o(1)$ and both states are invariant.

On the $m$-ring $Y_N'$ has a strong limit, with adjoints,
\[
                   X'=\int w(t)e^{itK'}X e^{-itK'}\,dt.
\]
Indeed on any fixed input eigenvector the matrix elements of the uncut average are multiplied by the Fourier transform of $w$ at the energy differences. The output tail above a large energy cutoff has norm bounded by the supremum of this multiplier there, uniformly small. The low entries converge by the weak limit and the finite windows. Density gives the assertion, and since $K'$ preserves $\mathcal E_0'$,
$P_0' X' P_0'=cP_0'$.

Include $Y_N'$ with all the local generators in F.6 on the $m$-ring. Take the two normal limiting states on this algebra given by the larger-ring expectations $\omega_N$ and $Q_N$. For **each** of these states $\nu$, its support projection $P_\nu$ has range contained in $\mathcal E_0'$. Indeed all residuals localized sufficiently far inside $I$, together with their small spacetime translates, have zero squared expectation by (F10) with $m/N\to0$ and the cut approximation. Thus they kill every vector in the support, and (F19) applies on the smaller-ring limit. Notice that this step needs no uniform exponent in (F11) for unbounded ratios. That statement was used only in the earlier construction of the subspace containing the vacuum.

It follows that $P_\nu X'P_\nu=cP_\nu$, so both limiting expectations of $Y_N'$ equal $c$. This contradicts (F22). Hence $\mathcal E=\mathcal E_0$.

**Result of the verification.** On every such subsequence the spectrum with multiplicities is (5), with the operator realization (30),(55) for all smooth tests in the conventions of F.4, and the gap satisfies $N d_N\to\pi$. The last assertion follows from (7),(8) and the first excited energy in (5). The identifications hold on bounded windows and as strong convergence of unitaries with adjoints. A sequence violating any assertion about counts or scalar limits would admit a further subsequence as above. When needed the identifications themselves can be made for the entire sequence, by matching a countable dense list on increasing windows and using the uniform continuity from F.4. The phase for the charge-zero ground vector is fixed to give $\Omega$.

Thus (E1) and this supplement supply the results of Sections 2.1 and 5 needed in Sections 6–9, and the identifications of Section 10.2, by a second argument. This establishes just the spectral, dynamical and operator consequences used for the spin chain. No conclusion about the full probability law of torus heights is needed in this argument.

## F.12. Numerical checks

**Numerical.** In addition to the checks of the main notes and `BETHE.md`, see `tests/long_torus.py` and `tests/wave.py` and their outputs. They test the switching inequality for the two parities, conditional dominance with a handle factor, long torus estimates, the phases of lattice translations, reciprocal heat traces, smooth spin rotations by two fixed-angle rotations, the energy estimate (F8), the symmetry of even powers of the transfer, both phases in (F9), the vanishing remote correction, rotor and oscillator identities, the Weyl integral projection and (F18). The analytic arguments above do not use floating-point estimates.

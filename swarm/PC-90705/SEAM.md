**Summary — proved.** This appendix supplies the spectral inputs of the wave argument without any outside critical-model theorem. An elementary estimate on a cylinder with a phase at one seam gives $\liminf N d_N\ge\pi/4$ for the absolute row gap. The useful feature of this estimate is the strict inequality $\pi/4>\pi/6$. It permits both a heat-trace bound by induction and a comparison of local states on rings of arbitrarily different circumferences. For the passage to a wave equation we use a square torus and the domination of its vacuum contribution. We do not require convergence of the lattice field in the plane.

# Appendix U. A phase on a capped cylinder

## U.1. Role of the estimate and preliminary facts — proved

Use the conventions of §§2.1–2.3 and Appendix A of [the main notes](NOTES.md). We give a replacement for Appendix C.1 and F.1–F.2 in the route through [WAVES.md](WAVES.md). In particular we supply the conclusions used there from the crossing theorem [DST]. The gap we first prove here is weaker than the eventual $Nd_N\to\pi$ from that route.

Use the elementary row proofs of Appendix A. The proofs of (7)–(10) need no pressure or counting estimate. In the proof in [BETHE.md](BETHE.md) of (E1), the only input from (C2) is
\[
                       \log\lambda_N=Nf+O(1/N).                     \tag{U1}
\]
Use (S5) of [FUSION.md](FUSION.md) for this, with $m=1$. For precision, its $R(z)$ is $P-z1$. As verified by multiplication in F.5 of [CURRENTS.md](CURRENTS.md), $T_N(z)$ of Appendix A is the corresponding physical row conjugated on alternate sites, times a unitary sign $Z^{\otimes N}$, with $Z=\operatorname{diag}(1,-1)$. Thus the two norms coincide. At $z=1/2$ account for the factor $2^N$ in $\mathcal T_N$, so $f$ is $\log 2$ plus the log of the bulk function of S.4 at $1/2$. The arguments of S.1–S.4 through (S5) are independent of the spectral count. We now have (E1), in particular
\[
               \log\lambda_N-Nf=(\pi/6+o(1))/N .
\]

We credit the twist and loop methods behind this argument. Compare [B, (6.1), Proposition 6.1 and Lemma 6.2] for twisted rows and the gap problem, and the oriented-loop calculation of Baxter, Kelland and Wu as presented by Pei in [*The critical Potts and random-cluster models on the torus*, Lemma 3.1](https://raw.githubusercontent.com/peabrane/peabrane.github.io/91b59cb98ce9331b3e130fe4eb4ae861d0a716c9/files/papers/25576210.pdf), also [*Six-vertex electric fields on the torus*, §2.2, (2.7)–(2.8)](https://raw.githubusercontent.com/peabrane/peabrane.github.io/91b59cb98ce9331b3e130fe4eb4ae861d0a716c9/files/papers/25617083.pdf). Here we give the calculation for the capped cylinder directly. We use the continuation and counting methods of [P] as explained and proved in E.2–E.6. The two extra papers are for comparison only. In particular we do not use a limit theorem for $q<4$ at $q=4$.

## U.2. A real analytic branch from loops — proved

Write $n=N/2$, $-\pi<\theta<\pi$, $\alpha=\theta/(2\pi)$. For $-1<x<1$ use the matrix
\[
       R_\theta(x)=2^N T_{[\theta]}((1-x)/2)
\]
in the zero magnetization sector. The weights are $1+x,1-x,2$, with an extra factor $e^{i\theta m(b)}$ from the horizontal bit on the seam as in Appendix A. In this appendix $D_{\rm cap}$ denotes the vector whose coefficients equal one if the bits are opposite on each pair $(1,2),(3,4),\ldots,(N-1,N)$ and zero otherwise. These are the arrows allowing a connection in arches at an end of the cylinder, with none of the arches crossing the seam. Define
\[
 B_h(\theta,x)=\langle D_{\rm cap},R_\theta(x)^h D_{\rm cap}\rangle,\qquad
          \Lambda_\theta(x)=\lim_{h\to\infty}B_h(\theta,x)^{1/h}.    \tag{U2}
\]
We show that this limit exists, is strictly positive and is jointly real analytic. We also show that for each $\theta$ it is a common eigenvalue function of the spin rows, meaning that one vector realizes it for all $x$.

At a vertex use either of the two pairings by turns of the four incident edges. Give the turn connecting south with west and north with east weight $1+x$, and the other choice weight $1-x$, with bit one pointing up on vertical and left on horizontal edges. On orientations respecting the arrows there is only the first option for equal auxiliary and vertical inputs going straight, only the other for unequal inputs going straight, and both for exchanged unequal inputs. The two weights in the last case add to two. Thus $B_h$ is the sum of the products of the turn weights, with a factor $2$ per contractible loop and $2\cos(\theta/2)$ per essential loop. Indeed summing the two orientations counts the signed crossings of the seam, zero in total on a contractible loop, and $1$ or $-1$ on an essential one. The loops are disjoint simple curves on an annulus, with the two turns separated at each vertex. A simple closed curve winds around a missing disc either once up to sign or zero times, by the inside and outside of the curve in the plane.

For clarity this is a finite nonnegative matrix calculation. Starting with the bottom cap and adding complete rows, keep the pairing of the current exposed endpoints, including for each pair the relative lift of its ends to the covering strip, or equivalently the signed count of crossings of the seam on the connecting arc with a specified orientation. Only finitely many such records are possible. In the cover the two lifted endpoints of a simple arc have horizontal distance less than $N$. Otherwise the arc and its translate by $N$ would have interlacing ends on the same boundary line, which forces an intersection. Equality of the distance to $N$ is excluded by distinct endpoints on the ring. The record determines all newly completed loop factors and the next record by following the paths and adding the displacements. The transition weights are analytic and the set of positive transitions is constant. Restrict the matrix to records reachable from the initial cap. From every record one row can produce the initial record, by forming the consecutive top pairs and the other alternating consecutive pairs on the bottom. This uses the two turn choices alternately and also gives a self-transition from the initial record. All factors are strictly positive. The final cap gives strictly positive evaluation on every record. Therefore the finite matrix is primitive and (U2) follows by Perron–Frobenius, with
\[
         c_{N,\theta,x}\Lambda_\theta(x)^h\le B_h(\theta,x)
                   \le C_{N,\theta,x}\Lambda_\theta(x)^h           \tag{U3}
\]
for some positive constants. Analyticity follows by simplicity of the leading eigenvalue.

At $\theta=0$, $\Lambda_0(x)$ is the Perron eigenvalue of the spin matrix in this sector by (U2) and the overlap of the cap with its positive left and right eigenvectors. In particular $\Lambda_0(0)=\lambda_N$. On a compact subinterval of $(-1,1)$, for sufficiently small $|\theta|$ at fixed $N$ the continuation of this spin eigenvalue is still simple and strictly dominant in modulus, with nonzero cap coefficient. Thus it gives $\Lambda_\theta(x)$ by (U2)–(U3), for example by taking the ratio at successive heights, which converges by primitivity on records. All the spin rows commute at fixed $\theta$ by Appendix A, so on a compact interval containing zero the same eigenline works, by simplicity at zero and continuity from the common Perron eigenline at $\theta=0$. In particular these values are given by a polynomial of degree at most $N$ in $x$.

Interpolate in $x$ at $N+1$ distinct points in such an interval with nonempty interior. For all $x$ there, equality with the interpolating polynomial continues to every $|\theta|<\pi$ by real analyticity, then to every $|x|<1$ by analyticity in $x$. Continue $\Lambda_\theta$ as this polynomial to the whole complex plane in $x$. The simultaneous eigenvector equations at the interpolation points have a nonzero solution for every $\theta$, since all full column minors vanish for $\theta$ near zero and hence identically. This proves the eigenvalue assertion. No simplicity of the twisted spin spectrum away from $\theta=0$ is required. In particular
\[
                    \overline{\Lambda_\theta(-\bar x)}
                              =\Lambda_\theta(x)
\]
by the adjoint identity in Appendix A.

## U.3. Bethe roots on this branch — proved

We claim that there are ordered real $u_1<\cdots<u_n$, with $q(x)=\prod_j(x-2i u_j)$, such that
\[
\begin{split}
 \Lambda_\theta(x)q(x)&=(-1)^n\big(e^{-i\theta/2}(1+x)^N q(x-2)
                            +e^{i\theta/2}(1-x)^N q(x+2)\big),\\
 F(t)&=\frac{1}{2\pi}\Big(N p(t)-\sum_j d(t-u_j)\Big)-\alpha ,
 \qquad F(u_j)=j-(n+1)/2 .                                       \tag{U4}
\end{split}
\]
Here $p(t)=2\arctan(2t)$, $d(t)=2\arctan t$ as in E.3. This continuation uses both a deformation to the free point and the cap construction.

First take a finite list of $x$'s in $(-1,1)$. Use the trigonometric rows of E.2–E.3 with the same seam insertion. At zero seam and at each $x$ the sector Perron eigenvalue is simple for the full compact range $0\le\zeta\le\pi/2$, using the rescaled weights of E.3. Thus for sufficiently small $|\theta|$, with the neighborhood allowed to depend on the list and $N$, the analytic branches from these values exist jointly along the entire range. Near $(\pi/2,0)$ in $(\zeta,\theta)$, replace $I_j$ by $I_j+\alpha$ in (E3). The roots exist by the same nonsingular implicit equations. The algebra (E2) is unchanged, and the eigenvalue (E4) picks up factors $e^{-i\theta/2}$ and $e^{i\theta/2}$ on its two terms respectively. Indeed those are the coefficients of $A,D$, and shifting $I_j$ supplies exactly the factor $e^{i\theta}$ in the ratio in the cancellation equation after (E3). The product vector is nonzero by continuity from the exterior-product proof of E.2. It realizes the eigenvalues just chosen by continuity and simplicity. As in E.3 one obtains (E5) with the two added phases, including any point with a vanishing factor $Q(x)$ by continuity.

For the $n+1$ unknown coefficients of $Q$ use the basis
\[
   e^{-in\zeta x/2}\left(\frac{e^{i\zeta x}-1}{i\zeta}\right)^j,\qquad
                          0\le j\le n ,
\]
equal at zero deformation to $x^j$ by continuity. Thus the full column minors of these linear equations vanish near the free point and continue to vanish down to $\zeta=0$, for $|\theta|$ sufficiently small. At $\zeta=0$ the chosen eigenvalues are $\Lambda_\theta$ by U.2. Therefore the minors at this endpoint vanish for **every** $|\theta|<\pi$ by the analyticity in U.2. The list was arbitrary. The first equation in (U4) has a nonzero polynomial solution of degree at most $n$ for each such $\theta$.

There is only one line of solutions. For two solutions the polynomial $q_1(x)q_2(x+2)-q_2(x)q_1(x+2)$ has degree less than $2n=N$. Eliminating $\Lambda_\theta$ as in E.3 gives a zero of order at least $N$ at $-1$ because the other coefficient there is nonzero. Thus the polynomial vanishes identically. A periodic rational function is constant, so the solutions are proportional. The line is locally analytic in $\theta$ by using $n$ independent equations and minors. At $\theta=0$ it has the required degree and simple imaginary zeros by E.3. The line is invariant under $q(x)\mapsto\overline{q(-\bar x)}$ by the symmetry in U.2. Hence simple imaginary zeros remain imaginary locally. At each such zero (U4) gives the exponentiated counting equation. Its real logarithm with the indicated continuous phases keeps the same integers or half-integers by continuity from $\theta=0$.

There is no obstruction to continuing these ordered roots up to any $|\theta|<\pi$. While they stay real in the $u$ coordinate, adjacent ones stay apart since $|F'|$ is bounded at fixed $N$. If $l\ge1$ largest ones escape to $+\infty$ along a sequence with extended-real limits, sum their equations, cancelling the internal phases, to get
\[
            N\pi-(n-l)\pi=\pi(n-l)+2\pi\alpha_* ,
\]
where $\alpha_*$ is the limiting shift. This would require $\alpha_*=l$. The negative end likewise requires $\alpha_*=-l$. Neither is possible. A bounded limiting list is determined uniquely by the solution line, by taking limits of the monic products. Its zeros remain simple and of full degree, so continuation is possible. This proves (U4).


## U.4. Cost of the seam — proved

For each fixed $|\alpha|<1/2$ we have
\[
 N\log\frac{\lambda_N}{\Lambda_\theta(0)}
  =\pi\alpha^2\left(1+\frac1{2\log N}\right)
       +O_\alpha\!\left(\frac{\log\log N}{\log^2 N}\right).          \tag{U5}
\]
Only the limit will be needed for the gap.

Use $E_\theta=\Lambda_\theta'(1)/\Lambda_\theta(1)-N/4$, with the prime differentiating in $x$. It is real by (U4), which gives the same formula
\[
                  E_\theta=N/4-\sum_j 2/(1+4u_j^2)
\]
as (E6). In fact the phase multiplying the first term is constant in $x$, and the other term vanishes to order at least two at $1$. To handle the two ends without reflection symmetry use $B,e,\rho,P,R$ of E.4 with $F$ as in (U4). Thus $B(t)=\#\{j:u_j<t\}-n/2$, $e=F-B$. At both infinities $e$ tends to $-\alpha$. The analogue of (E8), fixing the integration constant by that limit, is
\[
 F=NP-\alpha/2+R*e,\qquad
 \sum_j\delta_{u_j}=N\rho\,dt-e'+(R'*e)\,dt .                      \tag{U6}
\]
For $x>0$ put $e_R(x)=e(x)$, $e_L(x)=-e(-x)$. Either can play the role of the right half in E.4–E.5, using the reflected counting function $-F(-x)$ and parameter $-\alpha$ for the latter.

Here are details of the bounds following (U6). For the absolute maximum $M$ of $e$ in essential supremum norm we can reflect if necessary to have a positive maximum. If $M>1/2$ it occurs in a root gap, since all root limits are $\pm1/2$ and the end limits have smaller modulus. From the maximum point to the right endpoint of the gap $e$ stays nonnegative by increase of $P$ and $2\|R\|_1=1$. An infinite endpoint is impossible, since the decrease to the limit $-\alpha$ would be at most $M/2+\alpha/2$ by (U6), less than $M+\alpha$. For a finite endpoint both estimates of E.4 using the last unit interval or the overlap of translates of $R$ apply with unchanged constants, as the additive constant cancels. Hence $\|e\|_\infty\le C$. On $[-L,L]$, $L=\log(N)/\pi-C_0$ as in E.4, $F'\ge N\rho/2$ and $e=S_\delta(F)$ off the roots with $\delta=n\bmod 2$. The integration by parts of (E9),(E10) yields, with $i=R,L$,
\[
\begin{split}
 \left|\int_0^x e_i(t)\,dt\right|&\le C e^{-\pi(L-x)}\quad(0\le x\le L),\\
 N\int_0^\infty e_i b
    &=-\pi\left(e_i(0+)^2/2-1/24\right)+O(N^{-1}),
             \qquad b=\rho'+\pi\rho .
\end{split}                                                       \tag{U7}
\]
Indeed in (E10) evaluate the periodic primitive at $F(0)$, or $-F(0)$, in place of zero. It equals $S_\delta^2/2-1/24$ by the jumps from $1/2$ to $-1/2$, continuously extended there. We have $F'(0)=N/2+O(1)$ and $b(0)=\pi/2$.

In (E13) replace $k$ by $-\alpha$ on the right, by $\alpha$ for the reflected list. The same bounded-convolution argument gives a lower limit at least $-\alpha$ for $e_R$ as $x-L\to\infty$, and at least $\alpha$ for $e_L$. Both bounds exceed $-1/2$. Thus all roots satisfy $|u_j|\le L+C_\alpha$ using the right limits at roots in the respective lists. After the last root the corresponding inequality is equality, so subtraction of the limiting constant and the contraction proof of (E15) give for $x\ge L$
\[
                 |e_R(x)+\alpha|+|e_L(x)-\alpha|
                         \le C_\alpha/(1+x-L).
\]
Define
\[
     \mathcal J=-\int_0^\infty\!\int_0^\infty
                           e_R(x)R'(x+y)e_L(y)\,dx\,dy .
\]
The identity (E11) now reads
\[
       N\int_0^\infty e_i\rho
            =\alpha^2/4-e_i(0+)^2/2-\mathcal J,\qquad i=R,L .       \tag{U8}
\]
Indeed integrate the derivative of $e_i^2/2$, which has no jumps. The same-side term of the convolution leaves the square of the limiting constant divided by four by the antisymmetrization at infinity in E.5. The opposite side gives $\mathcal J$, the same on both sides by interchanging variables. By (U7) the part with either variable in $[0,L]$ is $O(L^{-2})$ as in (E12), integrating by parts in such a variable. On the remaining quadrant replace $e_R,e_L$ by $-\alpha,\alpha$ respectively. By the tail bound just given and (E7) the error is at most
\[
        C_\alpha\int_0^\infty\frac{dx}{(1+x)(1+2L+x)^2}
                    =O_\alpha((\log L)/L^2).
\]
The constant contribution is $-\alpha^2\int_{2L}^\infty R(z)\,dz$. Hence
\[
            \mathcal J=-\alpha^2/(8\log N)
                       +O_\alpha((\log\log N)/\log^2 N).
\]
The sign differs from the nonzero magnetization calculation because the reflected end constant has opposite sign.

By (U6) and the computation following (E15),
\[
\begin{split}
 N(E_\theta-Ne_\infty)
       &=-\pi N\int_0^\infty (e_R+e_L)\rho'\\
       &=2\pi^2\big(\alpha^2/4-1/24-\mathcal J\big)+O(N^{-1}).
\end{split}
\]
For the second equality use $\rho'=-\pi\rho+b$ and (U7)–(U8). Both central endpoint terms have cancelled. In particular $E_\theta-E_0(N)=O_\alpha(1/N)$.

To return to the row, use
\[
       g(u)=-\log\left|\frac{\Lambda_\theta(1-2u)}
                                      {\Lambda_0(1-2u)}\right| .
\]
By (A2) this is nonnegative in the strip. The modulus of the ratio at $0$ is one by the twisted shift, and $\partial_{\Re u}g(0)=2(E_\theta-E_0(N))$. The inversion estimate (3) still holds for the twisted numerator in the normalization of Appendix A. Indeed in the two auxiliary traces one now inserts the same phase matrix on both bits. Its tensor square acts as one on the invariant line, preserves the quotient with a diagonal unitary, and in the transposed product on the other edge still inserts a unitary. The bound by three and the order of vanishing of the quotient term are unchanged. Thus (7) gives $g(1/2)=O_\alpha(1/N)$, and (E17) applies to $g$ with precisely the same proof. Consequently
\[
 N g(1/2)=N(E_\theta-E_0(N))/v+O_\alpha((\log N)^2/N^2),
\]
which proves (U5).

## U.5. Connection and mixing on a fixed cylinder — proved

Fix $0<\alpha<1/2$, and take even $N$ sufficiently large that
\[
                  d(\theta,N)=\log(\lambda_N/\Lambda_\theta(0))>0 .
\]
Write $d=d(\theta,N)$ temporarily. We show that $d_N\ge d$ by studying a **fixed width** and letting vertical separations tend to infinity. Constants in this part may depend arbitrarily on the width and phase.

Take $h$ even in (U2) with $x=0$, and first use $\theta=0$. Place the black vertices on $h+1$ layers between ice rows, including the two ends. Each layer has $N/2$ black vertices, the centers between adjacent sites in alternating pairs, with the same parity of pairs as $D_{\rm cap}$ at the ends. There are $N$ edges between successive layers, one diagonal through each ice vertex. At a closed edge use the turns about the black corners, and at an open edge those about the white corners. The loops are the boundaries of the thickening of the open black graph, including isolated vertices. The end caps go around the black vertices on the outer side. This is the cylindrical version of C.1. For a set $A$ of open edges with $k(A)$ components on $V=(h+1)N/2$ vertices the number of loops is
\[
                             2k(A)-V+|A|.
\]
Indeed the thickening embeds in an annulus and has no genus. Thus the switches have weight proportional to $4^{k(A)}2^{|A|}$ with free boundary, and conditionally on the switches the loops have independent fair orientations.

A primal open path between the end layers excludes every essential loop contained strictly between the caps and avoiding the two end rows of vertical half-edges. Such an interior loop separates the two layers and is disjoint from all primal paths. This can also be seen by extending an end vertex outwards through its cap to reach the exterior of the band without meeting any interior loop. Any other essential loop must use a cap arch. Thus on the path event the number of essential loops is at most $N$. By (U2)–(U3), its probability is at most
\[
   \cos(\theta/2)^{-N} B_h(\theta,0)/B_h(0,0)\le C_{N,\theta} e^{-dh}.
\]
The same estimate holds for connections between **any** two layers at distance $l$, with $h$ in the exponent replaced by $l$. A path between them contains a subpath inside the band between them, and one can shorten the distance by one if needed to have even length. A cyclic relabeling makes both end pairings those of $D_{\rm cap}$. Conditional on the exterior edges, the relative weights on this band differ from the free ones only by identification of some of the at most $N$ end vertices, apart from a common factor. This changes any component count by at most $N$ and hence costs at most a width-dependent constant in probability. We have proved the bound
\[
       \Pr(\text{an open connection between layers }j,j+l)
                               \le C_{N,\theta}e^{-dl} .           \tag{U9}
\]

We need the rate $d$ also for correlations of arbitrary functions of the arrows of an entire layer. Cutting the band at its midpoint and estimating two separate error probabilities would lose a factor of two in the rate. Instead we use two explorations and sum over the distance reached in the first.

Here are the finite probability facts used in the explorations. Conditional on all other statuses, the open probability of an edge is $2/3$ if the ends are connected without it and $1/3$ otherwise, directly from the weights. In particular under ordered partial edge prescriptions, using closed for deleted edges, the marginal open probabilities on the common unqueried edges are ordered. For a proof, on each set of allowed configurations repeatedly select a uniformly random edge from the whole finite list and update it by the full conditional probability if free, leaving prescribed edges alone. Couple the choices and uniforms, and start ordered. The displayed probabilities preserve order, including edges fixed to zero only in the lower law or fixed to one only in the upper law. The chains have their conditional laws as stationary measures by the update rule and converge to them by finite irreducibility and aperiodicity. This gives the marginal claim. In using an adaptive common query order with fresh uniforms the marginals are correct. Indeed the conditional expectation of a fixed function under one law given its own revealed statuses, evaluated after each step, is a martingale for the joint exploration, since the next edge is determined by the past and its one-step marginal is the specified conditional probability. One can complete each configuration with its own remaining conditional law at a stopping step.

Take observables of modulus at most one on a lower and an upper layer at distance $t$. First reveal all open components touching the upper layer, including all edges incident to their vertex set $C$. This can be done by starting with that layer and repeatedly querying unexamined incident edges, adjoining the other ends of open edges. Give the boundary loops of these components their fair orientations. This determines the upper observable. In fact each vertical arrow belongs to the boundary at a black vertex of its layer, and following such a boundary requires only the edges incident to its component. The unexplored graph outside $C$ has free law on the induced subgraph, since every edge from $C$ to it is closed. Its own loops still have independent fair orientations.

Let the lowest vertex in $C$ be $s$ layers above the lower test. The event $s\le0$ has probability at most $C_{N,\theta}e^{-dt}$ by (U9). For each $1\le s\le t$ its particular value has probability at most $C_{N,\theta}e^{-d(t-s)}$. Given the first record with this $s$, compare the law outside $C$ to a **fresh full sample**. Use the full graph as upper law, and in the lower law delete all edges incident to $C$, treating the isolated vertices in $C$ as irrelevant. Explore the full components starting from $C$, coupling each query of a still free lower edge by the ordered marginal probabilities just proved. The full sample has the unconditioned law given the first record. At completion the edges from the union of explored full components to the untouched vertices are closed in both samples. All edges strictly among untouched vertices are unexamined. The two remaining laws there are identical free laws. Complete them identically with identical orientations of the loops on those components, and complete all other unrevealed orientations with the required fair laws. The lower test agrees in both unless the new full exploration reached its layer. Since $C$ starts at distance at least $s$, this has conditional probability at most $C_{N,\theta}e^{-ds}$ by (U9). This proves a bound on the change of the conditional mean of the lower observable, given the first record, by twice this probability. On $s\le0$ bound the change by two.

Multiply by the upper observable, measurable in the first record, and sum the bounds. We obtain
\[
             |\operatorname{Cov}(\text{upper},\text{lower})|
                      \le C'_{N,\theta}(1+t)e^{-dt}.                \tag{U10}
\]
No joint orientation law across the two samples on the queried components is required. Once an entire primal component has been explored, each of its boundary loops is determined by it and the orientations are chosen independently.

Send both cap distances from the tests to infinity with the total height even. In the neutral sector the positive Perron vector has nonzero cap overlap, and the untwisted row is primitive. The limiting covariance is therefore the centered vacuum matrix element with $U_N^t$ between two diagonal observables. Since the vacuum coefficients are strictly positive on this sector, diagonal observables on the vacuum span it. In particular any unit eigenvector perpendicular to the vacuum in this sector is the result of such an observable, with finite norm depending on $N$. Use it and its adjoint in (U10) after rescaling by that norm. Taking $t$-th roots gives $|\lambda|\le e^{-d}$ for its normalized row eigenvalue. Finally, $U_N^2$ is invariant under physical spin rotations in the conjugated basis by the factorization in F.5. Every spin multiplet for even $N$ has a zero weight, and the vacuum is a singlet. Thus the same bound holds off the vacuum for the entire row.

We conclude $d_N\ge d(\theta,N)$, and hence, by (U5) for each fixed $\alpha$ followed by $\alpha\uparrow1/2$,
\[
                           \liminf N d_N\ge\pi/4.                 \tag{U11}
\]


## U.6. The heat trace and a comparison at arbitrary ratios — proved

Write $a_N=\log\lambda_N-Nf$ and choose constants $\pi/6<b_1<b_2<\pi/4$. For all sufficiently large even $N$, $a_N\le b_1/N$ and $d_N\ge b_2/N$. For even $M$ let $Y(N,M)=e^{-NM f}Z_{N,M}$. Increasing the height by two multiplies each term of $\operatorname{Tr}U_N^M$ off the vacuum by at most $e^{-2b_2/N}$. Thus
\[
 Y(N,M+2)\le e^{2(a_N-b_2/N)}Y(N,M)
                 +(1-e^{-2b_2/N}) e^{(M+2)a_N}.
\]
For $M/N$ between $1/2$ and $2$ this right side is at most $(1-c/N)Y(N,M)+C/N$, for absolute $c,C>0$. Starting at a sufficiently large even square, increment one side by two, rotate, then increment the other by two. A constant at least $C/c$ and the initial value is preserved as upper bound. This proves $\operatorname{Tr}U_N^N\le C'$ using (U1). Rotation, (U1) and monotonicity in the even exponent now give (C2) and (12) as in §2.3. For example for $M\ge N$,
\[
       \operatorname{Tr}U_N^M-1
            \le e^{-b_2(M-N)/N}\big(\operatorname{Tr}U_N^N-1\big).
\]
This gives (F1),(F3). Thus we have (11), (C4),(C5), F.3–F.4 and (N1) by their proofs, all before using a plane limit theorem.

There is also a useful gain in the estimate (18). In that proof replace $\widetilde Y$ in the reflected copy by one as there, but then take square roots and use
\[
 \|U_m^s Y U_m^s\|^{1/2}=\|\sqrt Y U_m^s\|
                 \le \sqrt{\omega_m(Y)}+e^{-s d_m}.
\]
As in §3.3, $\Delta_{m,N}\le (\pi/6+o(1))/m\le b_1/m$ uniformly for even $N\ge m$ tending to infinity with $m$. For a unit vector $\xi$ in the spectral window $ND\le X$ on the larger ring, (18) through the middle inequality gives, with $q=\omega_m(Y)$,
\[
 \begin{split}
 \langle\xi,Y\xi\rangle
  &\le e^{2s X/N}\|U_N^s Y U_N^s\|\\
  &\le e^{s(2 X/N+b_1/m)}
                       \left(\sqrt q+e^{-s b_2/m}\right).
 \end{split}                                                       \tag{U12}
\]
The first inequality uses $U_N^{-s}$ on the indicated window. Here $Y$ is any effect in a common arc of at most $m/2$ sites.

For the vacuum set $X=0$ and allow every $N\ge m$. For the thermal state $Q_N$ of (C4) take $N/m\to\infty$ and first fix $X$, with the weight of the other levels at most $C_A e^{-c_A X}$ by the heat trace. In both cases eventually $2Xm/N+b_1\le b_3=(b_1+b_2)/2$. Take $s$ the ceiling of $m\log(1/q)/(2b_2)$ for $0<q<1$. The right side of (U12) is at most $Cq^{(1-b_3/b_2)/2}$, with the endpoints covered by taking $s\to\infty$ or the trivial bound. The exponent is positive and independent of $X$.

Consequently, on the $m$-circle spectral limit of F.3–F.4, all local states obtained as follows are normal and absolutely continuous on effects with respect to the small-ring vacuum vector state $\omega$.
* Use the larger-ring vacuum with arbitrary $N\ge m$, even taking $N\to\infty$ first for each $m$.
* Use the larger-ring thermal state $Q_N$ along any sequence with $N/m\to\infty$.

Indeed the power bound just proved passes to those limits, sending $X\to\infty$ in the thermal case after taking the size limit. Apply the extension argument of F.6 to the algebra of local sequences with strong limits together with their adjoints. All its approximation arguments work directly with the moduli in $\omega$, since $\omega(Y^*Y)\to0$ for bounded strongly null families. In particular, writing $\nu$ for any such limiting state on $\mathcal M$, we have
\[
          P\in\mathcal M\text{ a projection},\quad
             \omega(P)=0 \quad\Longrightarrow\quad \nu(P)=0.      \tag{U13}
\]
This holds when additional sequences are included in the local algebra as in F.11.

## U.7. The square torus gives the needed wave equation — proved

The remaining issue is the use of (F4), the comparison to a plane law in N.2–N.5 and N.9. We give a proof which only uses a pair of weak limits. Both measures are defined on the space of $(p,\lambda,\epsilon)$ of N.2. Here $\lambda$ is in $[-1,1]$ and $\epsilon$ is the physical energy above the vacuum.

On the $N$-ring, let $\mu_N$ be the vacuum measure $\frac1N\sum_p\delta_p\otimes\mu_{N,p}$ in N.2 through (N3). All those bounds follow without (F4). Use joint eigenvectors $v_i$ of row, Hamiltonian and shift, with normalized row eigenvalues $\lambda_i$, $D_i=-\log|\lambda_i|$ and physical energies $\epsilon_i$ above the ground state. Set
\[
 z_N=\operatorname{Tr}U_N^N,\qquad
 w_i=\lambda_i^N/z_N,\qquad
 \mu_N^*=\frac1N\sum_{p,i,j} w_i |\langle v_j,Z_p v_i\rangle|^2
             \delta_{(p,\operatorname{sgn}(\lambda_i)\lambda_j,\epsilon_j)}.
                                                                         \tag{U14}
\]
The asterisk here denotes the square torus measure. Terms with $\lambda_i=0$ are omitted. The terms with $v_i=\Omega_N$ give $\mu_N^*\ge z_N^{-1}\mu_N\ge c\mu_N$.

The mass in (U14) from each $i$ is $w_i/4$ by Fourier orthogonality. We have
\[
          \sum_i w_i(D_i+\epsilon_i)=O(1/N).                       \tag{U15}
\]
Indeed use the trace bound for an even exponent near $N/2$ to sum $N D_i$ with weight $w_i$. For $\epsilon_i$ use (C5) at small $D_i$, and at larger $D_i$ the bound $C N$ with exponentially small weight, using the same shorter trace. Thus the incoming energies and row logarithms tend to zero in measure in (U14).

For the first moment against $p$, first use $\epsilon_j-\epsilon_i$ in place of $\epsilon_j$. The double commutator of (N2) works in the stationary state with weights $w_i$, since it commutes with the Hamiltonian and is invariant under reflection. One can just bound the bond norm in that computation. Explicitly, taking the average for $p,-p$ and using stationarity gives half the expectation of $[Z_{-p},[H_N,Z_p]]$ in the physical basis. The two expressions are equal by reflection, or one can bound the symmetrized outgoing moment since both outgoing moments are nonnegative. The incoming correction summed over all $p$ with factor $1/N$ is at most $C/N$ by (U15). In particular for continuous $a\ge0$ on the momentum circle,
\[
      \int a(p)\epsilon\,d\mu_N^*
       \le \frac C N\sum_p a(p)\widehat p^{\,2}
                       +\frac{C\|a\|_\infty}N .
\]
For reflection here, one can use the physical row factorization in F.5 and the reality and transpose symmetry at $1/2$, so reversal of site order preserves the even power.

Take one common subsequence $N\to\infty$ along which $\mu_N\to\mu$ and $\mu_N^*\to\mu^*$ weakly, possible by the mass and first moment estimates. We have $\mu^*\ge c\mu$. The outgoing first moment of $\mu^*$ is bounded as a $p$-measure by $C\widehat p^{\,2}dp/(2\pi)$, by continuous truncations. On small $|p|$ its support obeys (N3) for small $d=-\log|\lambda|$, including the bound $|\epsilon/v-d|\le Cd^2$. Indeed a nonzero matrix element in (U14) requires a difference of shift phases equal to $p$ up to sign. Apply (N1) to both levels, including the exact vacuum case, discarding incoming $D_i$ bounded away from zero by (U15). The sign used in (U14) makes the reference phase for that difference $0$ or $\pi$ according to the sign of $\lambda$. This gives the same support restriction in the limit as in N.2. For $d\ge d_0$ use (7). It follows that on $0<|p|<p_0$ the mass density in $p$ is at most $C|p|$ and the large-$d$ part has density at most $Cp^2$. For instance start on compact subarcs off zero, divide the energy measure bound by the lower bound $c|p|$, and use the countable density construction in N.2. Any mass over $p=0$ must have $\epsilon=0$ and $\lambda=1$ by the same constraints. The vacuum measure $\mu$ has no such atom by (N2)–(N3).

Let $C_V(x,t)$ be the limit of the square torus vertical arrow covariances on this subsequence, at any fixed integer separation $(x,t)$. It exists and is
\[
                   C_V(x,t)=\int e^{ipx}\lambda^{|t|}\,d\mu^*.     \tag{U16}
\]
Indeed in the exact torus trace, for $r=|t|<N$, the two powers supply $\lambda_i^{N-r}\lambda_j^r/z_N$ after expanding the two spins in Fourier modes. For $r$ fixed the error in replacing this by $w_i(\operatorname{sgn}(\lambda_i)\lambda_j)^r$ is bounded after summation by
\[
 \frac1{4z_N}\sum_i |\lambda_i|^{N-r}(1-|\lambda_i|^r)=O_r(N^{-1})
\]
using the shorter trace again. The spatial sign is immaterial by reflection. Both expectations of single arrows are zero by reversal.

The exact conservation law and quarter turns of the **square** torus pass to these limiting covariances. Therefore (N5)–(N6) hold for $\mu^*$ on the punctured small momentum intervals with the same proof. A possible atom just discussed contributes only at $(p,q)=(0,0)$ and is annihilated by the multipliers of (N6). Apply all of N.3 to this one $\mu^*$. The estimates used there are precisely the support, mass and first moment estimates just proved and the symmetry (N6). Thus (N9) holds for $\mu^*$ off zero. It holds also for $\mu$ by $\mu\le C\mu^*$, since conditional measures using the common reference $dp/(2\pi)$ inherit this inequality almost everywhere by testing on a countable family. We need neither uniqueness of $\mu^*$ nor any uniformity across different choices of the pair.

We have consequently proved (N10) **along the chosen sequence of larger rings**, taking $N$ to infinity on that sequence at each fixed $m$ first. Indeed repeat N.4 up through the proof of (N10) with $\mu$, which has no atom at zero, using weak convergence at fixed $m$. We finish by detailing how to use this restricted version. This also specifies exactly which parts of the wave argument can be omitted.

## U.8. Passage to the circle and exhaustion — proved

Start on any subsequence of the small circumferences $m$ matched as in F.3–F.4. Take the local algebra $\mathcal M$ of N.5 and obtain a state $\psi$ by the **vacuum** expectations on the sequence of U.7. First take the limit in $N$ at each fixed $m$, then that in $m$, using the positive extensions in F.6 when needed. This state is normal and satisfies (U13). The small-circle generator bound (N12) uses only (F8) and (E1).

For this $\psi$ the proof of (N14) in N.5 applies with no need for (N11). Indeed every expectation of the bounded local rotations and their short time translates in $\psi$ is by definition the indicated iterated expectation. For each fixed product the same cut representatives may be used at every $N\ge m$, at a cost tending uniformly to zero with $m$ by (14). The squared norm bound for each field on the large vacuum and the vanishing norm for the linear residual are exactly the restricted (N10) of U.7. Thus $\psi(|e^{iuQ_j}-1|^2)\le C u^2$, and the sine quotients have limits in the seminorm of the state. Test the linear combination against any single rotation $A$ as in N.5. The tightness argument (N15) uses just (C4) and strong continuity on the small circle. Take its inner limsup only on the sequence of U.7. Subtracting the linear fields and bounding the tails as in N.5 gives the orthogonality to all the test rotations, hence (N14). These arguments apply on every axis by spin symmetry of the vacuum, and on all the small translates using the same iterated state.

Now apply N.6 to the bounded residual (N16) with this $\psi$. Property (U13) gives $\omega(P_\psi)>0$. We get (N18) on the subspaces specified there. N.7–N.8 and the beginning of N.9 use no further large-ring comparison. In particular we obtain the full desired tower on $\mathcal E_0$, the projection $P_0$ onto it in every short-arc algebra by (F20), and the scalar point compression (F21). The use of the projection $Z_f$ onto the zero value of a mean-zero field for proving (F20) is unchanged.

For the last comparison on an intermediate circumference in F.11 neither (N25) nor any joint-sequence version of (N10) is required. The local algebra with the additional time average contains $P_0'$ of the intermediate spectral limit by (F20). Both the vacuum and the thermal limiting states there have (U13) because $N/m\to\infty$. Since $\omega'(1-P_0')=0$, both states are supported on $P_0'$. Thus the scalar compression in F.11 immediately gives the same expectation in the two states, contradicting (F22) if there were any complementary space on the original circumference. This completes the spectral proof of (5), (30), (55) and $N d_N\to\pi$.

**Scope — proved.** In this route, use F.3–F.4, the elementary row factorization in F.5, the extension and analyticity arguments of F.6–F.7, and the representation arguments of F.8–F.11 as specified in N and U. No assertion about a plane height distribution, random-cluster crossing probabilities, or a full torus scaling limit is a premise. In particular (U11) and (U12) precede the use of a wave equation. Appendix U is not needed if following the main route with [P] or the previous proof using [DST].

**Numerical.** `tests/seam.py` checks the trigonometric and rational twisted eigenvalues, the derivative and inversion estimates, the two counting integrals and the capped-loop sums including the number of winding loops on the crossing event. `tests/annulus.py` checks the two-exploration bound by finite enumeration, the incoming correction and the moment estimates in (U14)–(U16), the diagonal trace recurrence and the stronger reflection estimate. Their outputs are in `output/`, with related tests in `tests/plane_spectrum.py`, `tests/twist.py` and `tests/bethe.py`. In computing the row logarithm in the first test both terms of (U4) must be retained, including the phase of the product of the shifted root factors. A test using only their moduli failed the small-size comparison and was corrected. These checks do not enter the proofs.


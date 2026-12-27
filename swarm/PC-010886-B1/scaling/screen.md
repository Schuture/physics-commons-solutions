# Predicting across a collar by noisy observations

**Proved.** This is a version of the screening estimates of [T. C. Huang, Construction, v2, Theorem 15.1, Lemma 15.2 and (15.17), (15.22)](https://hexagonmath.org/pdf/2612.02399v2), called H. We need to approximate conditioning on lattice spins uniformly even for small mesh. For the step from a field to a fixed boundary we use the positive projection argument of [G2](../ghost.md) in an annulus, with two extra wired vertices. This variant will also allow us to compare the exact cube response $d_R$ with a thermal unit in the continuum limit. All couplings here are critical. Use max norm unless referring to continuum spheres.

## N1. Saturation by a field in an annulus

Fix numbers $0<a<b<c<d$. Write $A=Q_{aR}$, $U=\partial Q_{dR}$, and put a field of size $t/W_R$ on $bR\le|z|\le cR$. As usual take integer parts for cubes. For the joint law of the spins on $A,U$ the maximum absolute log cross ratio of assignments satisfies
\[
                \lim_{t\to\infty}\limsup_{R\to\infty}
                              \Gamma_{A,U}(t)=0 . \tag{N1}
\]
It is enough that the annulus have a fixed positive relative width. All constants here can depend on these four radii.

First recall a consequence of the log cross-ratio argument after (G5). For sets at distance at least $c_0 R$, one contained in a cube of radius $C_0 R$, this log ratio is at most a constant even with arbitrary other fields and pins. Cover the bounded set by a fixed number of sufficiently small cubes, use (G5) against the exterior and add the costs. If one set is $Q_s$ and the other a **single** site at distance comparable to $R$ with $s/R$ small, the bound is $C g_R/\sqrt{g_s}$ by the single-site version. Against the entire exterior at that distance it is $C\sqrt{g_R/g_s}$.

The maximal ratio in (N1) is at the constant assignments. Condition each of $A,U$ to be constant and keep their two signs $i,j$ free. Equivalently wire to two different ghosts by bonds whose strengths tend to infinity. Each of the four sign probabilities is bounded below uniformly in $t,R$. At zero field this follows from bounded cross ratio and spin reversal. Tilting on the band changes each probability by bounded factors, since the band has bounded log cross ratio with the joint assignments on $A,U$ before conditioning and tilting. The covariance of the two signs is four times the determinant of the table. Thus it suffices to show this covariance is small.

Here are the changes to [the proof of (G8)](../ghost.md) for this purpose. Work on a large critical graph with the two attaching stars, with any finite positive strengths, and then take limits. Choose an integer $l$ with $W_l\asymp W_R/t$, possible for large $R$ at fixed $t\ge1$ by (A1) and consecutive bounded ratios. In particular $l/R\to0$ uniformly in the iterated limit, so take $l$ small compared with the width. Write $h$ for the field, $H$ for the graph before adding it, and $B$ for the ordinary part of the field ghost component in two vacua. Then
\[
  \mathbb E\,G_{H-B}(i,j)=K_h(i,j),\qquad
     \sum_{z\text{ in band}} K_h(i,z)\le C W_l.
\]
Use (G2) and concavity as in (G9), bounding the mean at $i$ by one. In the middle third of the band the estimate (G10) still holds in $H$ or after any further deletions, with the cube radius $u$ at most a sufficiently small fixed multiple of $R$. Indeed, for $u\le l/M$ all the local estimates are at distances at most $O(l)$, where the vertices are ordinary. For upper bounds restore any deleted vertices. The plus boundary mean estimate from (A2) at $l$ applies to both stars outside this cube. For the far part in the proof of (G10) wire everything outside radius $l$ to the field ghost, including the stars. For the near part, to estimate the plus pin on $Q_u$ at a site at distance $v$ between $Mu$ and $l$, use (A4) and bound the unpinned pair to the centre by $C g_v$ by disjoint conditioning with (A2). This gives $C g_v/\sqrt{g_u}$ as before. Thus the bound $C g_l/g_u$ on a visit, and hence (G11), hold with the present $i$.

Choose the separating layer uniformly in a fixed subinterval of the middle third. Use the first-failure construction of (PZ5)–(PZ6) at scale $R$ with sufficiently small top fraction. Only the following local properties are needed.

* Test failure in the ordinary graph with the two stars removed, after deleting $B$. If an enlarged cube at distance $u\asymp s(R/s)^{2\alpha}$ around a side-$s$ cube is intact, the cost of the loss there is at most $C g_u$ by (PZ2). Thus, choosing the factor in $u$ sufficiently large as in (G11), any failure requires a visit to that enlarged cube. The top cubes use the trivial indicator.
* In a passing cube the lower row in (PZ5) continues to hold on restoring the stars in the remaining graph, by Griffiths. Throughout such a cube the upper row against its uniform measure is $C g_s$, by restoring the entire wired graph and using disjoint conditioning at the pair separation. For the row to $i$ one may use $q=C\sqrt{g_R}$ by conditioning an ordinary cube around the test site. Therefore (PZ6) itself follows unchanged from (PZ3).

The sum at side $s$ for the expected squared prediction of $i$, including the probability $O(s/R)$ of meeting the layer, is consequently at most
\[
     C\,\frac{s\sqrt{g_R}}{R g_s}\frac{g_l}{g_u}
                  \frac{W_l}{s^3}
     \le C(s/R)^{2p_--2-2\alpha p_+}(l/R)^{3-3p_+/2}.
\]
At the top the constant absorbs the fixed fraction, using $1\le C g_l/g_u$. This is exactly the summable expression in G2. The squared prediction of $j$ is at most one. Now use the mixed bound (PZ2) and Cauchy–Schwarz on the layer and $B$. This proves (N1).

## N2. Reading spins

A reading of precision $\tau_i$ is $Y_i=\sqrt{\tau_i}\sigma_i+N_i$ with independent standard Gaussian noises. It adds a signed field to the posterior law. Independent increments of precision are equivalent to one reading at the summed precision, by orthogonal transformation. Let $F$ be an increasing observable. Under a prior field $h$ let $D_h(F,B)$ denote the difference between its means with the spins of $B$ set all plus and all minus. Write $C_h$ for covariance, and use $h,Y$ for posterior quantities. We use association in arbitrary real fields. It follows, for example, by constructing the law by deterministic sweeps of the heat bath from a fixed configuration. All spins are increasing in the independent uniform update variables, so association follows by conditioning on the variables successively and then taking limits. Infinite-volume uses here are under finite fields and pins, hence follow by critical free exhaustion.

Additional readings or exact pins, averaged over their observed values, cannot increase $D$ in expectation for observations off $B$. Indeed the posterior mean conditional on $B+$ is increasing in the data, whose conditional law given $B+$ dominates the original law by monotone coupling. The opposite comparison holds for $B-$. Readings inside $B$ have no effect once $B$ is assigned. This proves H (15.2).

Set $Z_B=\sigma(V_B)/\sqrt{g_d}$ for $B=Q_d$, where $V_B$ is uniform. Fix a sufficiently large integer $H_0$ and let $H_0B=Q_{H_0d}$ about the same centre. When $h,F$ are supported outside $H_0B$, for every $\delta>0$
\[
         D_h(F,B)\le\delta D_h(F,H_0B)+C_\delta C_h(F,Z_{H_0B}).
                      \tag{N2}
\]
To prove this, add a positive field on a band strictly between $B$ and $\partial(H_0B)$, as in (N1) with $R=d$. The mean given $B+$ can only increase. In the tilted law the difference between this new conditional mean and the unconditional mean costs at most $\delta D_h(F,H_0B)/4$ for sufficiently large fixed tilt parameter and $d$ large. Indeed (N1) bounds the ratio of the two exterior laws uniformly by factors arbitrarily close to one. Multiplication of both by $e^{h\cdot\sigma}$ and renormalization costs at most a square of this factor. Condition on $\partial(H_0 B)$ and use the oscillation there. The same holds in reverse with a negative tilt for $B-$. For the finitely many smaller $d$ take the tilt directly on $B$ strong enough to have this property uniformly over exterior assignments. This works by finiteness of the inner system at fixed $d$.

Write each tilt as $e^{\pm tX}$ where $X$ is a positive normalized spin sum with coefficients at most $C$ times those in $Z_{H_0B}$ and with support a fixed distance in units $d$ from the exterior of $H_0B$. The conditional mean bounds at scale $d$ give $|\mathbb E_h X|\le C$. The centered Laplace transform is bounded by $e^{C u^2}$ at argument $u$ by integrating the DSS covariance bound and (PZ1). Thus the normalization of each tilt is bounded below and its tail above a large fixed level has arbitrarily small first moment uniformly. In the covariance with $F$ the cost of truncation is at most that first moment times $D_h(F,H_0B)$ by conditioning on the spins there. The clipped function has finite Lipschitz constant, so its covariance in absolute value costs at most a constant times $C_h(F,Z_{H_0B})$ by association, adding and subtracting the function from a large multiple of $Z_{H_0B}$. This proves (N2).


For $b\ge0$ a coefficient vector positive on all read sites, put
$\lambda=\max_i\tau_i G(i,b)/b_i$ over those sites. Then
\[
    e^{-\lambda} C_h(F,\sigma(b))
       \le \mathbb E_h C_{h,Y}(F,\sigma(b))\le C_h(F,\sigma(b)).
\]
The covariance drop is the joint covariance of $F$ with the posterior mean $Z(Y)$ of $\sigma(b)$. By association and DSS, $0\le\partial_i Z\le\sqrt{\tau_i}G(i,b)$. The noises and spins are associated, so the drop lies between zero and $\sum_i \tau_i G(i,b) C_h(F,\sigma_i)$, by comparison with the linear function of $Y$ given by these upper derivative bounds. This costs at most $\lambda$ times the prior covariance. Divide each precision into $n$ equal rounds, obtaining $(1-\lambda/n)^n$ as a lower factor for large $n$, and take the limit.

Set $U_m=m^3g_m$. For $H_0 B$ as above and arbitrary readings with precisions at most $1/U_m$ inside $H_0 B$, where $m\ge d$, we have
\[
 \mathbb E_h D_{h,Y}(F,B)\le
 \delta\mathbb E_h D_{h,Y}(F,H_0 B)
         +C_\delta\mathbb E_h C_{h,Y}(F,Z_{H_0 B}) .       \tag{N3}
\]
The original $h,F$ are still supported outside $H_0B$. Condition first on the exterior readings. Drop inside readings on the left and use (N2). They have no effect on the oscillation on the right. To restore them in the covariance, the preceding bound has $\lambda\le C U_{H_0 d}/U_m\le C'$ by summing the pair function in the cube and (A1+).

## N3. Contraction and the uniform estimate

We include details as the small positive margin $p_--1$ matters. Choose a large fixed integer $H_1\ge 100 H_0$ and let $P=Q_{5H_1 L}\setminus Q_{2H_1 L}$. Suppose $h,F$ are supported off $Q_{8H_1 L}$. Read just $P$ at precision $1/U_m$. For any $\eta>0$, the expected posterior oscillation on $Q_L$ is at most $\eta D$, where $D=D_h(F,Q_{8H_1 L})$, for $1\le m\le c_\eta L$.

Write $K(X)=\mathbb E_h C_{h,Y}(F,X)$. By (N2) after the readings and the oscillation bound under observations it suffices to make $K(Z_{Q_{H_0 L}})$ an arbitrarily small multiple of $D$. Put $\epsilon=p_--1>0$, take an integer $q\ge 4/\epsilon$ and set $J=2q+3$. Choose $j\ge1$ and
\[
 d=\lfloor L H_0^{-(q+1)j}\rfloor,\quad m_*=H_0^j d,\qquad
 L\ge 2 H_0^{(q+1)j}.
\]
Use precision $1/U_{m_*}$ for now. Reveal the spins of a layer of integer radius chosen uniformly in $[3H_1 L,4H_1 L]$ in patches of side at most $d$ on a regular face grid. Assign edges and corners to just one patch, enclosing each patch in a cube $B$ of radius $d$ centred on it. Once revealed, the two tests are independent conditional on the layer and readings. Thus their posterior covariance is the sum of expected products of martingale increments. For $F$ the conditional range of an increment is bounded by the oscillation on the patch after the previous pins. Averaging over these pins at fixed readings and then enlarging to $B$ costs at most $D_{h,Y}(F,B)$. For a spin of the central test its log odds change by at most $C g_L/\sqrt{g_d}$ by the single-site bound in N1, even with those pins. Its mean is $1/2$-Lipschitz in the log odds. Hence, using $\mathbb E_v$ to average the layer,
\[
 K(Z_{Q_{H_0 L}})\le C\sqrt{g_L/g_d}\,
              \mathbb E_v\sum_B \mathbb E_h D_{h,Y}(F,B).
\]
Write $B_i$ for the concentric cube of radius $d_i=H_0^i d$. All lie in $P$ for $0\le i\le j$. By (N3) with $\delta=H_0^{-J}$, the summand is at most
\[
       C_J\sum_{i=1}^j H_0^{-J(i-1)} K(Z_{B_i})+H_0^{-Jj}D.
\]
Here and below $C_J$ can depend on the fixed geometric parameters. At a given site the fraction of radii admitting a covering $B_i$ is at most $C d_i/L$, with at most $C(d_i/d)^2$ overlaps at each. By nonnegativity of spin covariances with $F$,
\[
 \mathbb E_v\sum_B K(Z_{B_i})\le
           C (L/d)^2\sqrt{g_L/g_{d_i}} K(Z_P),
 \qquad Z_P=\sum_{x\in P}\sigma_x/(|P|\sqrt{g_L}).
\]
Use $\sqrt{g_d/g_{d_i}}\le C H_0^i$. To bound $K(Z_P)$ replace $F$ by its prior mean given the layer at $8H_1 L$, with range at most $D$. The estimator of $Z_P$ from the readings themselves, multiplied by $\sqrt{U_{m_*}}$ and normalized as for $Z_P$, has mean squared error at most $C U_{m_*}/U_L$. By conditional Cauchy–Schwarz and optimality of the posterior mean,
\[
 K(Z_{Q_{H_0 L}})\le C_J D (L/d)^2
      \left(\frac{g_L}{g_d}\sqrt{U_{m_*}/U_L}+(d/m_*)^J\right).
\]
The first term with the prefactor $(L/d)^2$ is bounded by
$C(m_*/L)^{\epsilon/2}(m_*/d)^{1-\epsilon}$ using $U_v/U_u\le C(v/u)^{2-\epsilon}$ for $v\ge u$. The second is at most $4 H_0^{-j}$. Thus both are $O(H_0^{-j})$. Choose $j$ large, then $c_\eta$ small enough that $U_m\le U_{m_*}$ for the stated range by (A1+). Extra precision can only decrease the expected oscillation.

In particular, if $F$ is supported outside $Q_D$ (here $D$ denotes a radius) and the prior field vanishes on $Q_D$, reading that cube at precisions at least $1/U_m$ gives
\[
 \mathbb E_h D_{h,Y}(F,Q_a)
       \le C_N ((m+a)/D)^N \|F\|_\infty ,\qquad 1\le a\le D .
\]
Arbitrary exterior readings are allowed. Start at radius $\max(a,\lceil m/c_\eta\rceil)$, iterate at ratio $8H_1$ with $\eta=(8H_1)^{-N}$, and stop before exceeding $D$. For each step retain the exterior readings off the larger cube and only the precision required on the band. The oscillation on the larger cube is unchanged by the omitted internal readings.

For bounded spin tests $F,L$ on opposite sides of a fixed separating collar $C$ with positive gaps in scaled coordinates, observe
\[
 \varphi_R(z)=\sigma_{\lfloor Rz\rfloor}/\sqrt{g_R},
             \qquad Y=(W+\sqrt t\,\varphi_R)|_C,
\]
where $W$ is independent real Gaussian white noise, with covariance the $L^2$ inner product. Take bounded open collars of spheres or cube boundaries. Each whole cell in $C$ has precision $t/U_R$ and partial cells have the corresponding fraction. In the critical law,
\[
 \limsup_{R\to\infty}\mathbb E\,|\operatorname{Cov}(F,L\mid Y)|
              \le C_N t^{-N}\|F\|_\infty\|L\|_\infty,\quad t\ge1. \tag{N4}
\]
Here the bound means uniformity over tests of unit norm. For increasing bounded tests, take $m=\lceil A R\,t^{-1/(2-\epsilon)}\rceil$ with fixed $A$ large, so $t/U_R\ge1/U_m$ for large $t$ at sufficiently fine mesh. Reveal a lattice separator in the collar in $O((R/m)^3)$ patches each in a cube of radius $O(m)$, each centre having a cube of radius $cR$ entirely read. For instance, thicken a middle surface by three lattice spacings and partition it with a grid. Apply the martingale calculation with the preceding estimate for one oscillation averaged over earlier pins as above, bounding the other by twice the norm. This gives (N4) by taking the power large enough. The bounded range of smaller $t$ is immediate.

For general tests project to two additional intermediate layers $I,J$ with gaps between these and both the collar and the respective tests. These projections have the same posterior covariance by separation. For the assignment $a$ on the support of $F$ let
$r_a(i)=\mathbb P(a\mid I=i)/\mathbb P(a)$. All assignment sets may be taken finite by exhaustion. With $b$ the uniform log cross-ratio bound, $r_a(i)\le e^b r_{a'}(i)$ by averaging over a second $I$ assignment, and $e^{-b}\le r_a(i)\le e^b$. For $i'\ge i$ the ratio $r_a(i')/r_a(i)$ increases in $a$ by ferromagnetic odds (vary one site and use association with all remaining assigned spins fixed). Its extremes bracket one. Consequently, writing $\nabla r_a=r_a(i')-r_a(i)$, one has $e^b\nabla r_-\le\nabla r_a\le e^b\nabla r_+$. For $\|F\|_\infty\le1$ both $e^b(r_+-r_-)\pm\mathbb E[F\mid I]$ are increasing. Do the same on $J$. By posterior association, adding the equal-sign inequalities and then the opposite-sign ones bounds the absolute covariance by that of the two bounded increasing majorants $e^b(r_+-r_-)$. This proves (N4), as in H (15.22).


## N4. What the observations determine

Use [the full tuple range of (B1)](../bootstrap/input.md) and hence the additional checked certificate. On every bounded cube $D$ the moment kernels $F_{R,k}=\mathbb E\varphi_R^{\otimes k}$ converge in $L^2(D^k)$ to $S_k$, taking the odd ones to be zero. Indeed almost every tuple has all coordinates distinct in each list. The normalized squared Wick majorant is integrable since the pair is bounded by $C_D |x-y|^{-p_+}$ by (A1+), including for one cell, and $2p_+<3$. Thus smears converge to a field $\Phi$ with these moments. More explicitly one takes a countable dense family of bounded compactly supported smears on each cube and passes to subsequences in finite-dimensional laws. All limits agree by the Gaussian moment bound for each linear combination from Wick domination, hence have a joint realization. The pair row bound extends the smears in mean square to $L^2$ on cubes. We use the completed sigma fields generated by them, writing $\mathcal F(O)$ for smears compactly supported in an open $O$. Smooth smears suffice by density. Polynomials are dense in their $L^2$ of random variables. Indeed, testing against an orthogonal vector gives measures on finite lists with vanishing Fourier transform by the exponential bounds.

For a bounded open collar $C$ let $Y_R=W+\sqrt t\,\varphi_R$ there and $Y=W+\sqrt t\,\Phi$ in the limit, interpreted on a countable dense family in $L^2(C)$. Data distributions can all be compared to the same white noise law $\gamma$. If $X_R$ is a spin weight, write $T_R X_R$ for the density of the weighted data law. We will use the following assertions at each fixed finite $t$.
* The densities for $\|X_R\|_2\le1$ are relatively compact in $L^2(\gamma)$, uniformly as $R\to\infty$.
* If $X_R$ is a fixed bounded continuous cylinder in smears converging to $X$, there is strong convergence of the densities to the corresponding $TX$. This includes the constant weight. The assertion holds also for smears alone and polynomials. For bounded weights with convergent densities, the posterior means converge in joint law and moments under the data laws, for any finite list. The assertions allow finite unions of disjoint collars.

Here is a proof following H, Lemmas 15.3–15.4. First, for even $k\ge2$,
\[
                  \|F_{R,k}\|_2^{1/k}\le C_D k^{p_+/6}. \tag{N5}
\]
With a second independent copy, the squared norm is the $k$-th moment of $Z=\int_D\varphi_R\varphi'_R$. Put $n=\lceil k^{1/3}\rceil$. For $R\le n$ take $|Z|\le C_D n^{p_+}$. Otherwise split sites into cubes of side $\lceil R/n\rceil$. On one piece $B$ the pair kernel has $L^2(B^2)$ norm at most $C n^{p_+-3}$ by integrating its square majorant. By Wick domination in $L^2(B^l)$, for even $l$,
\[
           \|Z_B\|_l^{l/2}\le(l-1)!!(C n^{p_+-3})^{l/2}.
\]
Consequently $\mathbb E\exp(|Z_B|/(C' n^{p_+-3}))\le2$ for $C'$ large by the series, rounding odd moments up. Divide into finitely many periodic classes with fixed relative separation. The joint density of the pieces of one class relative to their product is bounded by $\exp(C_D k)$ by successively using the separated ratio bound of N1 in each copy. Thus the exponential moment for the sum of absolute values in the class costs at most $\exp(C'_D k)$. Taking the term of degree $k$ and adding the norms across classes yields $\|Z\|_k\le C_D k n^{p_+-3}$. This proves (N5).

For a weight $X_R$ set $A_{R,j}X_R=\mathbb E[X_R\varphi_R^{\otimes j}]$ on $C^j$. Its operator norm squared is at most $\|F_{R,2j}\|_2$, by the kernel of $A_{R,j} A_{R,j}^*$. The images of the unit balls at fixed $j$ are relatively compact. Indeed the squared norm left after projecting out a finite-dimensional subspace is bounded by the Hilbert–Schmidt norm of the doubly projected kernel, uniformly small for suitable projections by the $L^2$ convergence above. For different meshes and weights one has
\[
 \langle T_R X_R,T_S X_S\rangle_{\gamma}
     =\sum_{j\ge0}\frac{t^j}{j!}
              \langle A_{R,j} X_R,A_{S,j} X_S\rangle_{L^2(C^j)}.
\]
This follows by multiplying two Gaussian shift densities with shifts $u,v$, integrating to obtain $\exp(\langle u,v\rangle)$ and expanding. Each mesh has only finitely many shifts. The tails are uniformly small on the unit balls by (N5) and $p_+/3<1$. This proves the first assertion by a diagonal extraction and the Cauchy criterion. For a cylinder as above, joint weak convergence with any finite list of readings identifies every subsequential density by testing against bounded continuous functions of those readings. The same holds for polynomials by uniform integrability. For uniformly bounded weights take ratios to the density of the unweighted law, defining them as zero when the denominator vanishes. On subsequences with almost sure convergence of the densities the ratios converge off a set of limiting data probability zero. Total variation convergence and boundedness finish the proof. For polynomial weights in the posterior conclusions one can truncate using conditional Jensen and uniform higher moments.

For the sphere $S$ separating two open regions let
$\mathcal G_S=\bigcap_{\delta>0}\mathcal F(C_\delta)$, where $C_\delta$ is its open $\delta$-collar. The inside and outside are conditionally independent given $\mathcal G_S$. Indeed apply (N4) to bounded continuous cylinders with fixed gaps to the collar. The density result passes the conditional covariance estimate to the limit at each $t$. As $t\to\infty$, the mean given $Y$ converges in mean square to the one given $\mathcal F(C_\delta)$. To see this, project first onto $\mathcal F(C_\delta)$ since the noise is independent. Approximate the projection by bounded continuous cylinders and predict each by the same function of $Y/\sqrt t$. The mean-square error tends to zero, and the conditional mean is optimal. Then let $\delta\downarrow0$ by decreasing conditional expectations in $L^2$. Apply this argument to both tests and their product, then use density. It also proves the statement for a cube surface, though spherical separation suffices below.

In particular if $X_R$ is any bounded lattice variable strictly inside with a fixed positive scaled gap, and $F_R$ a cylinder as above strictly outside, then
\[
  \limsup_R |\mathbb E[X_R F_R]|
       \le (\limsup_R\|X_R\|_\infty)
                  \|\mathbb E[F\mid\mathcal G_S]\|_2 .  \tag{N6}
\]
Use (N4) with the same limits and Cauchy–Schwarz on the two posterior means. The argument extends to polynomial cylinders by uniform approximation in $L^2$ with bounded truncations. One may also subtract expectations throughout.

**Numerical.** [screen.py](../tests/screen.py) and [output](../tests/screen.txt) check the extreme-assignment formula, wired covariance and log ratio, the oscillation and covariance inequalities at positive precisions and the Gaussian shift inner product on a path and a ladder. The reading integrals use Gauss–Hermite quadrature. These tests address finite identities and inequalities, not asymptotic smallness.


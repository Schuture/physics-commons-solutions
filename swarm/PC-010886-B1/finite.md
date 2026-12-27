# Finite-graph estimates

**Proved.** This file gives the finite part of the argument. Much of it is a rederivation of recent preprint material, included so that no unverified scaling or current theorem from December is a black box. Main credit goes to T. C. Huang, [one-bubble paper, Propositions 3.1–3.2 and Theorem 4.2](https://hexagonmath.org/pdf/2612.01421v1) and [Construction, v2](https://hexagonmath.org/pdf/2612.02399v2), here denoted H. The numbering in the cross-references to H is for v2 throughout. We will need a mixed upper estimate with an explicit constant and a deletion estimate with the actual test profiles, in place of unspecified constants depending on the supports.

## F1. Two currents

On a finite graph with strengths $K_e\ge0$, use the fair independent spin law as reference and let $Z$ be the partition function. Write $G$ for the spin Gram matrix, at zero field. A site in a multilinear argument means its unit vector. Set
\[
 2J(a,b,c,d)=\sum_{\{ij,kl\}}G(i,j)G(k,l)
   -\langle \sigma(a)\sigma(b)\sigma(c)\sigma(d)\rangle,\qquad
 \sigma(f)=\sum_x f_x\sigma_x .
\]
The sum is over the three partitions of the labels. In a graph with vertices deleted extend spin variables there by zero, even on a diagonal. Unless specified otherwise all tests below are nonnegative.

Expand each exponential in powers of $K_e\sigma_x\sigma_y$. The current weight is $\prod_e K_e^{n_e}/n_e!$. The mass on currents whose odd-degree set is $A$ equals $Z\langle\sigma_A\rangle$, by evenness at each vertex. Labels in a source set cancel in pairs. We use *normalized masses*, dividing by $Z$ per current. The superscripts on a probability or expectation specify conditioning on each current's sources, with $0$ denoting no sources. When the conditioning mass is zero the corresponding weighted expression is zero.

At fixed total counts distinguish all edge copies. Each allocation to current colours now gets the same mass, namely the total weight divided by the product of partition functions. With two colours the first colour can have any boundary with even cardinality in every component of the total. All such choices give equal counts, since toggling on paths implements the changes. This proves the Griffiths product inequality for spin moments by comparing any split with the one putting all sources in the first colour. In particular spin moments are nonnegative and increase in each coupling by differentiation. It also gives the upper bound by Wick pairings. Indeed, with a list of even length in the first colour and the second empty of sources, the component of the first label contains at least one other label. For each possible partner switch the two into the second colour, sum the upper bounds and iterate. In these arguments components count labels with multiplicity, even at a singleton.

In the $ab,0$ law let $C_{ab}$ be the component of $a$ in the union of the currents, and $G'$ the Gram matrix off that component. For sites put $d(i,l)=G(i,l)-G'(i,l)$. We record
\[
\begin{split}
 G(a,b)\Pr^{ab,0}(l\in C_{ab})&=G(a,l)G(l,b),\\
 J(a,b,i,l)&=G(a,b)G(i,l)\Pr^{ab,il}(\text{all together})\\
 &=G(a,b)\mathbb E^{ab,0}d(i,l),\\
 G(a,b)\Pr^{ab,0}(i,l\in C_{ab})
 &=G(i,l)[G(a,i)G(b,l)+G(a,l)G(b,i)]
      -G(a,b)\mathbb E^{ab,0}d(i,l)^2 .
\end{split} \tag{F1}
\]
For the first identity switch the pair $lb$. For the second count the possible splits of a four-source total. All three pairings occur if the marks are connected and exactly one otherwise. Revealing $C_{ab}$ leaves two independent vacua on its complement because every cut edge is vacant. Replacing one of these vacua by a current with sources $il$ multiplies mass by $G'(i,l)$ and counts exactly the disconnected contribution in the $ab,il$ law. Finally the mass of $i\leftrightarrow l$ in the $ab,0$ experiment equals $G(i,l)\langle\sigma_a\sigma_b\sigma_i\sigma_l\rangle$ by switching. Its part off the marked component is $G(a,b)\mathbb E^{ab,0}G'(i,l)^2$ by the first identity for two vacua. Subtract and expand to get the last line. These are H (2.4)–(2.7).

Write $D_l=G-G_{-C_{ll}}$ for deletion of the component at $l$ in two vacua. Then
\[
 \mathbb E D_l(a,b)=G(a,l)G(l,b),\qquad
 \mathbb E D_l(Y,Y)^2\le G(l,Y)J(l,Y,Y,Y). \tag{F2}
\]
The mean follows from (F1) with a repeated site. For the second bound, under the two vacua replace the exterior of $C_{ll}$ by the marked experiment $ab,0$ there and count visits to $i$. This gives
\[
 \mathbb E [G_{-C_{ll}}(a,i)G_{-C_{ll}}(i,b)]
   =G(a,b)\Pr^{ab,0}(i\in C_{ab},\,l\notin C_{ab}).
\]
Expanding and using (F1) gives
$\mathbb E[D_l(a,i)D_l(b,i)]=G(a,b)\mathbb E^{ab,0}d(i,l)^2
 \le G(i,l)J(a,b,i,l)$.
Sum in $a,b$ against $Y_aY_b$, use the triangle inequality in $L^2$ for the remaining sum over $i$ and then Cauchy–Schwarz with weights $Y_i$. This proves (F2), as in H Lemma 4.2.

### Monotonicity of $J$

For completeness here is the argument of H §2.1.5 and Lemma 4.3. Let $X,X'$ be two independent spin configurations and $\Sigma=X+X'$. For every test $H_0$,
\[
 \tfrac12\mathbb E (X_a-X'_a)(X_b-X'_b)H_0(\Sigma)
 =G(a,b)\mathbb E^{ab,0}\mathbb E_{-C_{ab}} H_0(\Sigma).
 \tag{F3}
\]
The inner expectation on the right uses two independent copies on the remaining graph. To see this put $s=\Sigma/2$, $t=(X-X')/2$. At each site exactly one of these is a sign. Expand the bonds $2K_{uv}(s_us_v+t_ut_v)$ in the exponent, with insertion $2t_a t_b$. The $t$-component at $a$ contains $b$, is disjoint from occupied $s$-bonds and has $\Sigma=0$ throughout it. At given component $C$ and multiplicities its weight before normalization is $2^{1-|C|+\sum n_e}\prod K_e^{n_e}/n_e!$. The exponent counts the free bits of a two-colour allocation on that connected multigraph, since all edges outside a spanning tree can be assigned freely and then tree edges are forced from the leaves. This proves (F3), also for $a=b$.

For field vector $h$ put $\Phi(h)=\langle e^{h\cdot X}\rangle$ and $m(v;h)=\partial_{h_v}\log\Phi$. Differentiate the field-dependent bond mean at $xy$ in $h_a$ and express the covariance with two replicas. Expanding the bond difference as $\frac12\sum_{(u,v)} (X_u-X'_u)\Sigma_v$ over the two orientations, (F3) with $\Sigma_v e^{h\cdot\Sigma}$ gives
\[
 \partial_{h_a}\langle X_xX_y\rangle_h
 =\sum_{(u,v)}G(u,a)\mathbb E^{ua,0}
       \big[m'(v;h)(\Phi'(h)/\Phi(h))^2\big],
\]
where primes denote the graph off $C_{ua}$. Apply $-\frac12\partial_{h_z}\partial_{h_w}\partial_{h_b}$ at zero. The left side is $\partial_{K_{xy}}J(a,z,w,b)$. In the expectation the result is
$J'(v,z,w,b)+\sum_{\rm cyc}G'(v,z)(G-G')(w,b)$ by oddness of $m'$ and the Hessian $2(G'-G)$ of the squared ratio. Every term is nonnegative. Hence deletion can only decrease $J$ on nonnegative tests, including terms lost at deleted sites.

## F2. Prediction and a mixed tree estimate

For $S$ a set of sites define
\[
 p_S(f)=\sup_{\lambda\ge0,\ {\rm supp}\,\lambda\subset S}
       G(f,\lambda)/\sqrt{G(\lambda,\lambda)}
\]
omitting zero predictors and using zero for $S=\varnothing$. Then
\[
  0\le G(f,f)-G_{-S}(f,f)\le p_S(f)^2. \tag{F4}
\]
We give H Theorem 3.1's positive-coefficient argument. Vary all couplings touching $S$ between zero and their given values. The minimum $V$ of $G(f-\lambda,f-\lambda)$ over the cone has a unique optimizer by strict positivity of the finite spin Gram matrix. It depends continuously on the couplings by compactness (the smallest eigenvalue has a positive minimum). Thus $V$ has the fixed-optimizer partial derivatives by sandwiching difference quotients. Write $W=f-\lambda$ and $h_i=G(W,i)$. Then $h_i\le0$ on $S$, with equality on the support of $\lambda$. Also
\[
 \partial_{K_{ij}}V=2h_ih_j-2J(W,W,i,j)\le2h_ih_j .
\]
Indeed [Ding, Song and Sun, Corollary 1.3, (1.4)](https://arxiv.org/pdf/2107.09243) says the truncated spin pair in an arbitrary real external field is maximal at the zero field. Its second derivative in direction $W$ there equals $-2J(W,W,i,j)$, valid for signed $W$.

Maximize $V-\epsilon\sum K_{ij}$ on the rectangle, summing only variable edges. Any positive variable edge must have $2h_i h_j\ge\epsilon$ by the allowed decrease. Every site with positive predictor coefficient is therefore isolated. At such a site $h_i=0$ forces $W_i=0$. Thus $W\ge0$, hence $h_i\ge0$ everywhere. This rules out all positive variable edges. Let $\epsilon\downarrow0$. At zero incident couplings the minimum is $G_{-S}(f,f)$, whereas at full strength it is $G(f,f)-p_S(f)^2$ by optimization on rays. This proves (F4). For a cover by sets $S_j$, splitting nonnegative coefficients gives $p_S(f)^2\le\sum_j p_{S_j}(f)^2$ by nonnegative cross terms and Cauchy–Schwarz.

### A comparison of misses

If $D_0,D_1$ have nonnegative couplings increasing from 0-index to 1-index and agreeing off $T$ (on edges internal to $T^c$), the mass $m_{ij}$ of missing $T$ in the component of the sources $ab$ on $D_i$ with a vacuum on $D_j$ satisfies
\[
 m_{11}\le m_{10}=m_{01}\le\sqrt{m_{00}m_{11}} . \tag{F5}
\]
Indeed on a miss the internal connected mass on $A\subset T^c$ is independent of graph choice. It is multiplied by $Z_{D_i-A}Z_{D_j-A}/(Z_{D_i}Z_{D_j})$. The individual ratios decrease by the Griffiths inequalities on differentiating their logarithms. Apply Cauchy–Schwarz to the sum over $A$. When a mark is in $T$ the miss masses vanish. This is H Lemma 4.6.

### A version with a test in one of the four slots

Fix symmetric neighbourhoods $N_z$ (so $z\in N_v$ iff $v\in N_z$), containing their centres. Write
\[
 B_z=\sum_{v\in N_z}G(v,z)^2,\quad B_*=\min_z B_z,\qquad
 h_f(v)=G(f,v),\quad h_f^*(v)=\max_{z\in N_v} h_f(z).
\]
We will use
\[
 J(P,Y,Y,Y)\ \le\ \frac6{B_*}\sum_v h_Y^*(v)^2 h_P(v)h_Y(v).
 \tag{F6}
\]
Here and below powers of a real-valued function are pointwise. For a predictor on $T$ count $Z_v=\sum_{z\in N_v\cap C_{vv}}\lambda_z/B_z$ in two vacua, and let $q(v,T)$ be the probability this component hits $T$. Then
\[
 G(Y,\lambda)\le\sum_v h_Y^*(v)\mathbb E Z_v,\qquad
 \sum_v\mathbb E Z_v^2\le
 2\sum_{z,w}\frac{\lambda_z\lambda_w G(z,w)}{\sqrt{B_zB_w}}
 \le\frac{2G(\lambda,\lambda)}{B_*}.
\]
These follow from (F1) and Cauchy–Schwarz in $v$ over $N_z\cap N_w$. Since $Z_v$ vanishes on a miss this gives
$p_T(Y)^2\le(2/B_*)\sum_v h_Y^*(v)^2 q(v,T)$.

Use the component $T$ of $a$ in a **single** current with sources $ab$, including $a$ if $a=b$. Its expectation is denoted by $\mathbb E^{ab}$. The outside is a vacuum on the complement. Adding a full vacuum gives
\[
 G(a,b)\mathbb E^{ab}q(v,T)\le 2G(a,v)G(v,b).
\]
Indeed conditionally the probability of missing $T$ from $v$ in the exterior plus full vacuum is at most $\sqrt{1-q(v,T)}$ by (F5) with repeated marks at $v$. Thus twice the conditional hit probability bounds $q(v,T)$. The unconditional hit is a visit, as in (F1).

With four labels $1,2,3,4$, summing $G(1,j)\mathbb E^{1j}G_{-T}(k,l)$ over $j=2,3,4$ with remaining labels $k,l$ counts at most the four-source moment. In fact the exterior replacement counts just those single-current configurations where the first label's component contains precisely $1,j$. They are disjoint even for repeated sites. Subtract from the pairing sum and integrate the first label against $P$ and the others against $Y$. Then $2J(P,Y,Y,Y)$ is at most three times
\[
 \sum_{a,b}P_aY_b G(a,b)\mathbb E^{ab}
       [G(Y,Y)-G_{-T}(Y,Y)] .
\]
Use (F4) and the last two bounds to get (F6). This is the argument of H Proposition 5.2, (5.5)–(5.7), with separate weights and local normalizations.

**Infinite volume in (F6).** On the full lattice take $N_z$ to be translates of a fixed finite symmetric set. To get the infinite-volume denominator $B$ use finite exhaustions, restricting the random single component to a fixed large box first. In the predictor estimate one only needs $\min B_z$ for $z$ in that box. The mass of the discarded event tends to zero uniformly by the excursion bound below at fixed marks. For the sum one can bound each finite-volume row by its full-lattice version. Pass first to infinite volume, then enlarge the box. This also works for finite-support tests that vary with scale, since the two limits are taken at each fixed scale.


## F3. Excursions and the reverse estimate for deletion

For any finite subgraph of $\mathbb Z^3$ with strengths in $[0,\beta_c]$, if $a,b$ lie a lattice distance at least $s$ on one side of an axial site mirror, then
\[
 G(a,b)\Pr^{ab,0}(C_{ab}\text{ meets mirror})\le
 \begin{cases}2g(2s)& a=b,\\4g(2s)&a\ne b,\end{cases} \tag{F7}
\]
where $g(n)$ is the full critical axial correlation. Here we give details because the minimizing graph used below may have many holes. This is H Theorem 4.4 and Lemma 4.7.

Take a larger finite symmetric box, filling absent edges with zero strengths. Retain the near-side edges, including those joining the mirror $P$, in $D_0$. Put in-plane edges and everything behind $P$ at full critical strength in $D_1$, keeping the same near side. The hit mass can only increase in this enlargement, since total mass increases and miss mass decreases by (F5) with $T$ the closed far half including $P$. In the enlarged graph the hit mass is at most twice the hit mass with only the vacuum restricted to $D_0$, by $2m_{10}\le m_{00}+m_{11}$ and $m_{00}\le G_1(a,b)$.

Separate the far-side strengths into a reflected copy of the near side and surplus parallel bonds, which is allowed by the binomial formula. Condition on all surplus and in-plane counts, and fold. Each labelled copy in the folded total can have one of three colours of equal weight, vacuum $X$, near $Y$, or reflected $Z$. Compatibility at $P$ fixes only the combined parity of $Y+Z$, already fixed by totals and evenness of $X$. Away from $P$ the parity of $Z$ is then forced by that of $Y$. Thus on compatible totals count colourings with $X$ even and $Y$ having boundary $ab$ off $P$. A hit is detectable in $X\cup Y$. If $a$ hits then $b$ does too, by parity, or $a=b$.

Order $P$ and take its first vertex $p$ reached by either mark in $X\cup Y$. Charge to one mark reaching it with a fixed preference, say $a$. Switch $X,Y$ along a path from $a$ to $p$ chosen by the union only. Now $X$ has boundary $ap$, so itself connects these vertices, and $Y$ has boundary $b$ off $P$. Freeze $X$ and every edge meeting the union $B$ of components of earlier mirror vertices in $X\cup Y$. This misses $a,b,p$. All edges leaving $B$ are $Z$. On remaining non-$X$ edges outside $B$, toggle $Y,Z$ along a fixed binary solution of the equation specifying boundary $b$ off $P$, determined by the remaining edge set and $b$. Such a solution exists since the current $Y$ there is one. This makes $Y$ even off $P$ and leaves the components of earlier vertices unchanged. Switch $X,Y$ back from $a$ to $p$ on the path chosen from the new union, so $X$ is even and $Y$ has boundary $a$ off $P$. The first mirror vertex seen from $a$ is still $p$. Thus one can undo the last switch, recover $B$ and the binary solution, undo the toggle and recover the input. When $a=b$ there is just this one charge.

The toggled parity also changes the source at the reflection of $b$. Hence after summing and dividing by $Z_0 Z_1$ the charged mass is at most $G_1(a,\theta b)$. Exchange the roles for the other possible charge. Monotonicity and axial comparison give (F7). In particular the two-vacuum probability of reaching any of the six faces at distance $s$ is at most $12g(2s)$. A single marked current excursion is bounded by adding a vacuum.

We need the following reverse to (F4). Suppose $P$ is a probability vector whose support lies in $T$ with all cubes of radius $s$ about it contained in $T$. For $b\ge0$ put $Y=f+bP$. In the critical lattice,
\[
\begin{split}
 G(f,f)-G_{-T}(f,f)
 &\ge 2b G(f,P)-b^2G(P,P)\\
 &\quad -2b\,[12g(2s)G(P,Y)J(P,Y,Y,Y)]^{1/4}.
\end{split} \tag{F8}
\]
Here $T,f,P$ are finite or of finite support. Start on a finite graph and minimize
$G_{-S}(u,u)$ over subsets $S\subseteq T$, with $u=f-tbP$, $0\le t\le1$. At zero the minimum is $G_{-T}(f,f)$ and at one it is at most $G(u,u)$. With $A$ a minimizing covariance, $(Au)_l^2=\mathbb E D_l(u,u)$ by (F2) in the minimizing graph, using zero if $l$ is deleted. Erasing the component costs a nonpositive loss for $u$ if the component remains in $T$, by minimality. Otherwise $D_l(u,u)\le D_l(Y,Y)$ by entrywise positivity. Therefore for $l$ charged by $P$,
\[
 |(Au)_l|^4\le 12g(2s) G(l,Y)J(l,Y,Y,Y)
\]
by (F2), (F7), Cauchy–Schwarz and monotonicity. Average the fourth root against $P$, first by concavity and then using Cauchy–Schwarz on the two square roots. This bounds $\sum P_l |(Au)_l|$ by the fourth root in (F8). The minimum is piecewise quadratic with derivative $-2b P^T A u$ almost everywhere. Integrate and pass by free exhaustion. This refines the bookkeeping in H Theorem 4.1, retaining the mixed moment.

## F4. A lower estimate for the fourth cumulant

For labelled sites $x_i$, set $a_i(v)=G(x_i,v)$,
$H_{ij}(u,v)=a_i(u)a_j(v)+a_i(v)a_j(u)$. For any nonnegative finitely supported $w$,
\[
 \left(\sum_u w(u)\prod_{i=1}^4 a_i(u)\right)^2
 \le J(x_1,x_2,x_3,x_4)
 \sum_{ij|kl}\sum_{u,v}w(u)w(v)G(u,v)^2 H_{ij}(u,v)H_{kl}(u,v),\tag{F9}
\]
where the outer sum uses **any two** distinct pairings. This is Huang's four-current inequality, H Propositions 2.1 and 2.2. We include a proof to specify the constants.

Fix a labelled total of four currents. Write $L$ for the count with all sources in the first colour and $R_\pi$ for the count with the two pairs of $\pi$ in distinct prescribed colours. Let $T$ count the latter allocations for which the two source colours together connect all four labels. Fixing the vacuum colours and using the two-colour argument in F1 gives the same $T$ for each pairing, $R_\pi\ge T$, and $L=\sum R_\pi-2T$.

Here are details of the less elementary counting step. At each vertex independently use two vectors $s_p,t_p$ of independent fair signs indexed by $p\in\mathbb F_2^2$. With $q(p)=p_1p_2$, $D(p)=(p_2,p_1)$, set
\[
 O_{ip}=\tfrac12(-1)^{q(i)+i\cdot p},\qquad
 V_{h,i}=\sum_p O_{ip}s_p t_{p+h}.
\]
All monomial means of $V$ are nonnegative. Write the sign exponents of $s,t$ as $a q(p)+u\cdot p+c$ and $b q(p)+v\cdot p+d$, respectively. The bits are independent and uniform since these are bases of the binary functions. Set $z=u+v$. For $a=b$, only $i=z+bDh$ contributes and then $V_{h,i}=2(-1)^{(v+bz)\cdot h+c+d+q(z)}$. Given $a,b,z$, the affine sign has uniform coefficients. For $a\ne b$, the identity $\frac12\sum_p(-1)^{q(p)+x\cdot p}=(-1)^{q(x)}$ gives
\[
 V_{h,i}=(-1)^{(Dz)\cdot i+(v+bz)\cdot h+c+d+q(z)+b\,i\cdot h}.
\]
Given $a\ne b$, the four coefficients $Dz,v+bz,c+d+q(z),b$ are independent and uniform. This proves the monomial assertion.

Form the product of dot products of $V$ at the ends of all labelled edges, inserting $V_{0,i}(x_i)$ for the four distinct indices $i$. Its mean is nonnegative by expansion. By orthogonality each dot product is the product of the two respective dot products of $s$ and of $t$. Expansion thus counts two independent allocations on the same total with source colours at the labels constrained to match between allocations. Every inserted colour must occur evenly many times. The coefficient of $L^2$ is $\sum_p\prod_i O_{ip}=-1/4$. For each specified pairing the coefficient of $R_\pi^2$ is $1/4$, since summing over the two colours without requiring them distinct gives zero by orthogonality. Thus $L^2\le\sum R_\pi^2$. Writing $B_\pi=R_\pi-T$ gives $\sum_{\pi<\rho}B_\pi B_\rho\le T^2$, hence $R_\pi R_\rho\le T(R_\pi+R_\rho)$.

For each $u$ count $N_u$ allocations with colour $i$ having sources $x_i u$. For each grouping $\pi=ij|kl$, switching within the two groups gives
\[
 S=\sum_u w(u)N_u=R_\pi\mathbb E_\pi Z,\qquad
 Z=\sum_{u\in C_1\cap C_2}w(u)
\]
where on the right each source colour has been grouped with one vacuum, $C_i$ are the two marked components in the groups, and the law is uniform on the $R_\pi$ choices (after relabelling colours). At fixed group totals a switch is possible precisely on a visit. Consequently $S^2\le T\sum_{\pi}R_\pi\mathbb E_\pi Z^2$ for the two specified pairings, by adding $S^2/R_\pi\le R_\pi\mathbb E_\pi Z^2$ and using the count inequality. If a count or $T$ vanishes, $S=0$. Take square roots and sum over labelled totals with their normalized weights by Cauchy–Schwarz. The $T$ sum is $J$, the sum of $S$ is the unsquared expression on the left in (F9), and after summation the two groups in the second moment are independent. Apply (F1) dropping its squared correction in each group. This proves (F9), which passes to free limits at fixed support.


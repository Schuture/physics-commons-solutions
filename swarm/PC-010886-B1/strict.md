# A strict upper bound on the magnetization exponent

**Proved from (A1+) and the checked lattice inputs.** For some $c,\omega>0$ and all $R\ge2$,
\[
        v_R g_R\ge c R^\omega,\qquad
        p<Y,\qquad \beta_{\rm mag}<\tfrac12,\qquad \nu<1/p .
        \tag{S1}
\]
This strengthens the mean-field comparison used at the end of [X2](exponents.md). Our starting point for the last summation is the deletion of a current component as in [Aizenman, Barsky and Fernández, §3, (3.5)–(3.17)](https://doi.org/10.1007/BF01007515). Here we work entirely at zero field with four ordinary sites, and keep **two** factors on the graph off a marked component. The proof of [Goel, Theorem 1.1(i)](https://hexagonmath.org/pdf/2612.04098v2) gives the formula for the spontaneous magnetization exponent in terms of two critical dimensions. [Goel, Remark 1.4](https://hexagonmath.org/pdf/2612.04100v2) gives the non-strict bound $E\le 3-p$, where $E=3-Y$. To get strictness here, the estimates needed in addition to [E1](energy.md) are the high probability and deterministic comparisons proved in [perforated.md](perforated.md), [ghost.md](ghost.md) and [moving.md](moving.md), in that order.

## S1. A typical remaining row

Let $u,x$ be different sites, $l=|u-x|$, $|u-v|\le1$, and $C$ the marked component in $ux,\varnothing$ at criticality. For each fixed $N>0$ there exists $\lambda>0$ such that except with probability $\le C_N l^{-N}$,
\[
        G_{F-C}(v,z)\le C_N l^{-\lambda}G(v,z)
                \qquad (|z-u|\ge l^{1/3}).
         \tag{S2}
\]
Translate $u$ to the origin. Use the scales in [G1](ghost.md) with $R=l$ and $\theta=1/4$. By (PZ7), except for another exceptional event of the stated size, all but at most a quarter of the scales have $\mathcal K_r(F-C)\le M$, by choosing $M$ sufficiently large. Indeed the number of scales is comparable to $\log l$. Thus (M1) holds for at least half. Omit the bounded number of radii below the threshold of (M2). Select an increasing subsequence, with every successive ratio greater than $2L/h$ from (M2), of length at least $c\log l$ for large $l$. This is possible by the geometric spacing, with constants depending on $N$. Starting in $F$, delete $C$ in the corresponding closed annuli successively. The previous deletions are in $Q_{\lfloor h r\rfloor}$. At every step $|z|\ge B_*r$ for large $l$. Inequality (M2) multiplies the remaining pair by at most $1-c$. Deleting the rest of $C$ can only reduce the pair. This proves (S2) simultaneously for all indicated $z$, including when the left side is zero.

## S2. Switching at the first visit

Write $J(x,y,z,w)$ for half the negative fourth cumulant as in (F1). Use finite graphs at first, general nonnegative strengths $K_{uv}$ and distinct marks. For any site set $A$,
\[
   G(x,w)-G_{-A}(x,w)\le 1_{\{x\in A\}}G(x,w)
       +\sum_{u,v}K_{uv} G_{-A}(x,u)1_{\{v\in A\}}G(v,w).
       \tag{S3}
\]
The sum uses both orientations. Suppose $x\notin A$. Take currents $xw,\varnothing$ in the full graph and the graph off $A$, respectively. In the part of the mass where $x,w$ are connected in the total **off** $A$, switch $xw$ there. This part is exactly $G_{-A}(x,w)$ since the second current after switching connects the marks. If $w\in A$ this part is empty. In the rest charge all edge copies $uv$ from the component of $x$ off $A$ into $A$ in the first current. There is at least one, by the source constraint. Removing a charged copy extracts $K_{uv}$ by $n K^n/n!=K K^{n-1}/(n-1)!$. Now switch $xu$ off $A$ and drop the remaining restrictions. This leaves the two masses $G(v,w)$ and $G_{-A}(x,u)$, proving (S3).

Take $A$ the marked component in $yz,\varnothing$. For a fixed oriented bond $uv$,
\[
  G(y,z)\mathbb E^{yz,0}[1_{\{v\in A\}}G_{-A}(x,u)]
       =G(x,u)\mathbb E^{xu,0}[G'(v,y)G'(v,z)],
        \qquad G'=G_{-C_{xu}}.
        \tag{S4}
\]
Both sides count two disjoint components in the two currents with sources $yz,xu$, with the $yz$ component containing $v$. Expose it first for the left side, and the $xu$ component first for the right side, using the first identity of (F1) on the remaining graph. This also works for $u=x$, where the required component is the one containing $x$ in the total. Combining (S3), (S4) and (F1) yields
\[
 J(x,y,z,w)\le G(x,w)G(x,y)G(x,z)
    +\sum_{u,v} K_{uv}\,G(v,w)G(x,u)
               \mathbb E^{xu,0}[G'(v,y)G'(v,z)] .
         \tag{S5}
\]
At criticality in dimension three this passes to infinite volume. Each component at fixed marks is tight by (F7) and each free pair with fixed deletions converges. The summands are dominated at large distance $k$ by $C g_k^4$, summable by (A1+). We use the upper bound
\[
            G(x,u)\mathbb E^{xu,0} G'(v,y)
              \le \operatorname{Cov}(\sigma_u\sigma_v,\sigma_x\sigma_y)
              \tag{S6}
\]
from (F1), also with $y,z$ interchanged. The second factor in the expectation of (S5) will give a strict gain.

## S3. Four fixed separated sites

Take $x=0,y=R e_1,z=R e_2,w=R e_3$ for integer $R$. Then $J\ge c g_R^2$. Indeed take the weight in (F9) to be one on a cube of side comparable to $R$ at distance comparable to $R$ from all four points and zero elsewhere. The left side is at least $c R^6 g_R^8$. The factor multiplying $J$ is at most $C R^6 g_R^6$ by (PZ1). The first term of (S5) costs $C g_R^3$.

Write $A_R=g_R^3 v_R$. We estimate the sum in (S5) in these units. Throughout, for the estimate without a gain, bound one remaining pair by its full value and use (S6) on the other.

* For $|u|\le 8R$ and all distances to the four marks at least $R/10$, the cost is at most $C A_R$ by (E1). Here each bond covariance is of order $d_R g_R$.
* Near $x$ let $k$ be dyadic with $k\le1+|u-x|<2k$, $|u-x|<R/10$. The covariance with $\sigma_x\sigma_y$ is at most $C d_k\sqrt{g_k g_R}$. For large $k$ condition on the complement of three disjoint cubes of radii comparable to $k,k,R$ around the bond and the two spins. Use independence of the interiors, (A2) for the spin means and (A2) for the oscillation of the bond mean. At bounded $k$ use the absolute bound for the local factors and the distant spin estimate. Thus the cost is at most
\[
       Cg_R^2 v_k\sqrt{g_k g_R}
          \le C A_R(k/R)^{\ell-p_+/2}
\]
by (A1), (A1+).
* Near $y$ use (S6) with $z$ in place of $y$, and conversely near $z$. Near $w$ either works. For shells defined as above about the respective mark, the covariance costs at most $C d_R g_R$ by (E1). The cost in the sum is at most
$C k^3 g_k g_R^2 d_R\le C A_R (k/R)^{3-p_+}$.
* Beyond $8R$ group by $k\le|u|<2k$. By (E1) the covariance in (S6) is bounded by $C d_k^2 g_R/d_R$. Thus the cost is at most
\[
            C A_R (k/R)^3(g_k/g_R)^2(d_k/d_R)^2 .
\]
This is geometrically summable uniformly in $R$. In fact (X2) gives $d_k/d_R\le C_\rho (k/R)^{-E+\rho}$, $E=3-Y>p>1$ by [D1](thermal.md), and $\rho$ can be taken arbitrarily small.

In particular the cost within distance $2\sqrt R$ of any mark is at most $C R^{-a} A_R$ for some $a>0$. Elsewhere apply (S2) with $l=|x-u|$ and $N=12$ to the factor previously bounded by its full value. Its far mark is at distance at least $l^{1/3}$ from $u$ for all large $R$, also beyond $8R$. This gains a factor $C R^{-\lambda/2}$ on the good event, after which we can use (S6) without restriction. On the exceptional event use the product of all four full pairs. Within $8R$ even bounding them by one costs at most $C R^{3-12/2}=C R^{-3}$, and beyond $8R$ the cost is at most $C\sum_{k\ge8R} k^{3-12} g_k^4$ for dyadic $k$. Since $2p_+<3$, both are $o(g_R^2)$.

Consequently $c g_R^2\le o(g_R^2)+C R^{-\omega}g_R^3 v_R$ for some $\omega>0$. Division and the logarithmic limits give $Y\ge p+\omega$. This proves (S1).

**Computer-assisted (certified for the finite cases).** [Current and pinning tests](tests/pin.py) and [output](tests/pin.txt) check (S3) for every deletion set on each test graph using $2(e^K-1)/(e^K+1)\le K$ in the right side, and (S4) for all choices of the five site labels. The current tests of [finite.md](finite.md) include the other switching and moment identities.


## S4. An obstruction to using just separate first moments

**Refuted on finite induced subgraphs of the cubic lattice.** Consider attempting to replace the expectation in (S5) by
\[
 \mathbb E^{xu,0}[G'(v,y)G'(v,z)]
       \ \stackrel{?}{\le}\ C\,\mathbb E^{xu,0}G'(v,y)\,
                                  \mathbb E^{xu,0}G'(v,z).
 \tag{S7}
\]
For example at four separated macroscopic positions $u,x,y,z$ in the full critical lattice, (S6) and (E1) bound the separate means by $O(d_R)$. Thus (S7) would be tempting when trying to reach $Y\ge3/2$, since in such a bulk region (S5) would cost $O(R^3 g_R^2 d_R^2)$. In using (S7) as a general switching inequality there is a problem even at fixed coupling. The following refutation does not settle its status on the **full** critical lattice.

Take a ladder with vertices $(i,j,0)$, $0\le i\le n,\ 0\le j\le1$. From the upper left vertex $(0,1,0)$ continue two straight arms of length $n$, in the positive second and third coordinate directions, ending at $y,z$. Use the induced nearest-neighbour graph at any fixed coupling $K>0$, including $K=\beta_c$. The marks are $x=(0,0,0)$, $u=(n,0,0)$ and $v=(n,1,0)$. In the law with sources $xu,\varnothing$ let $A$ denote the event that the marked component consists of precisely the bottom row.

The component contains a path from $x$ to $u$, hence a vertex in every column. If it visits the top row, in some column it must contain both vertices, cutting $v$ off from both arms or deleting it. Conversely on $A$ the remaining graph is a tree, so
\[
               G'(v,y)=G'(v,z)=1_A(\tanh K)^{2n}.
\]
Thus the ratio of the two sides in (S7) with $C=1$ is $1/\Pr^{xu,0}(A)$. The probability is positive, by putting one copy along the bottom in the first current and taking no other edges. Given all parities of both currents the multiplicities are independent with their respective parity restrictions. Every rung must be empty in both currents for $A$, which has conditional probability at most $(\cosh K)^{-2(n+1)}$. Consequently the ratio is at least $(\cosh K)^{2(n+1)}$ and no uniform constant works.

**Computer-assisted (certified for the finite cases).** [ladder.py](tests/ladder.py) and its [output](tests/ladder.txt) check the component argument by exact summation over occupied edge sets. For the longer examples, with the arm factors cancelled and $c=\cosh K,\ s=\sinh K$, the unnormalized mass of $A$ in the two currents is $(sc)^n c^{2n}$. Every bottom edge has odd parity in the first current, every other parity is even and rungs have zero counts. The total mass is $Z^2 G(x,u)$ for the ladder, computed by the four-state transfer matrix with the fair-spin normalization.

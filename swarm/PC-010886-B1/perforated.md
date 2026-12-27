# Projection estimates used for the strict bound on the magnetization exponent

**Proved from the stated lattice inputs.** Here are two tools of [T. C. Huang, Construction v2](https://hexagonmath.org/pdf/2612.02399v2), abbreviated H. We include proofs, in part to track exactly which statements from recent work are needed. The first is H Theorem 10.1, the second an application of H Lemma 12.1 to enlarged cubes on overlapping scales. The proofs here use (A1+), the first line of (A2) at criticality and [finite.md](finite.md). We will apply both tools to estimate losses of a two-point function when a random set is erased. All distances are in maximum norm.

Write $F$ for the full critical lattice, $G$ for its pair, $H_0$ for a subgraph with any weakenings and deletions, $G_0$ for its pair, and $D_0=G-G_0$. Missing sites have zero rows. Use $V_S$ for uniform probability on a finite nonempty **lattice** set, with no renormalization if some sites are missing. Put $d_0(B)=D_0(V_B,V_B)$. In particular
\[
 \sup_z G(z,V_B)\le C g_s,\qquad
 \sup_z \sum_{u\in B}G(z,u)^2\le C s^3 g_s^2
 \tag{PZ1}
\]
on any cube of side $s$. These follow by dyadic summation with $p_+<3/2$ in (A1+) and the axial comparison. They hold up to constants for any probability supported within a cube of side $Cs$ and with density at most $C/s^3$.

## PZ1. Cuts

For any two nonnegative tests $i,j$ and any site set $T$, abbreviate $\Delta_T=G_0-G_{H_0-T}$. Write $p_T$ for (F4) computed in $H_0$ and $m_0(i\mid T)$ for the plus pin in [fk.md](fk.md). Then
\[
 0\le \Delta_T(i,j)
   \le \min\big\{2p_T(i)p_T(j),\ m_0(i\mid T)m_0(j\mid T)\big\},
 \qquad p_T(i)\le m_0(i\mid T).
 \tag{PZ2}
\]
Use (F4) with $a i+j/a$, bounding its prediction by $a p_T(i)+p_T(j)/a$ and discarding the nonnegative diagonal losses. Optimize $a>0$. For the second upper bound use the Griffiths increase on plus pinning and (I2) or DSS on the complement with the induced fields. For the prediction bound apply Cauchy–Schwarz after conditioning on $T$, then monotonicity in the assigned signs. These statements include a separator where the deleted pair is zero. In particular $p_T(z)\le C\sqrt{g_l}$ at distance at least $l$ by conditioning on a cube around $z$ and using (A2), after increasing to $F$ by Griffiths with a ghost.

A useful two-visit bound follows by squaring the first moment of $\pi(C_{xy})$ in the unnormalized marked measure of (F1) with tests $i,j$, and using the last line of (F1) with the subtracted square dropped. For any $\pi\ge0$ it gives
\[
 \left(\sum_z\pi_z G_0(i,z)G_0(j,z)\right)^2
 \le 2G_0(i,j)\sum_{z,w}\pi_z\pi_w G_0(i,z)G_0(z,w)G_0(w,j).
 \tag{PZ3}
\]
In particular if the two rows on a cube of side $s$ are respectively comparable to $a$ and $b$, then $G_0(i,j)\ge c ab/g_s$, by (PZ1). The constants can depend on those in the comparisons.

Fix an origin $x$ and a grid of nested dyadic cubes of side the number of lattice sites in a row, including singletons. In this section let
\[
 \begin{split}
 E_m(x)&=\{2m\le |z-x|\le6m\},\qquad V_m(x)=V_{E_m(x)},\\
 \varepsilon&=p_--1,\qquad \alpha=\varepsilon/8,\\
 K_m(x,H_0)&=1+
    \sum_{s\le m}(s/m)^{3+\alpha}g_m^{-1}
         \sum_{B\subset E_m(x),\,\mathrm{side}(B)=s} d_0(B).
 \end{split}
\]
Side sums are dyadic. In subscripts the centre is sometimes suppressed. For $i\in Q_m(x), j\notin Q_{8m-1}(x)$ we have
\[
 \boxed{\quad G_0(i,j)\le C K_m(x,H_0)^{P}
            G_0(i,V_m)G_0(V_m,j)/g_m\quad} .\tag{PZ4}
\]
Here $P<\infty$ is fixed, independent of $m$ and the graph. The linear extension to tests on the two sides follows. When the band from radius $m$ through $7m$ is intact, $K_m\le C$. Indeed cutting the full lattice down to that band costs at most $C g_m$ anywhere in $E_m$ by (PZ2), and $\sum(s/m)^\alpha$ is bounded.

### Proof of (PZ4)

Call a grid cube $B$ of side $s$ passing if $d_0(B)\le (s/m)^\alpha g_s$. Take a surviving site $z$ and its ancestors $B_s$ in the grid. Put $a_s=G(z,V_{B_s})\asymp g_s$, $\lambda_s=G_0(z,V_{B_s})/a_s$. The following implication is H (10.4),
\[
   B_u\text{ passes for all }u\le s
    \quad\Longrightarrow\quad
   \lambda_s\ge1-C/\log_2(m/s)
       \quad(s/m\text{ sufficiently small}).\tag{PZ5}
\]
For $y\in B_u$, $u\le s$, translation gives
$|G(y,V_{B_s})-a_s|\le C(u/s)a_s$.
The symmetric difference after translation fits into a bounded number of face strips. In shells of dyadic radii $t\lesssim s$ each strip costs at most $C\min(t^3,ut^2)g_t$ before dividing by $s^3$. Sum using $p_+<2$.

Choose $0<6b<\alpha$ and put $l=\log_2(m/s)$. If $s<2^{bl}$ the relative loss in one row is bounded by $Cs^3 2^{-\alpha l}$ directly. Otherwise list the consecutive dyadic $u_k$ in $[s2^{-bl},s2^{-bl/2}]$, with $n\asymp l$ for large $l$. In the marked measure with endpoints $z,V_{B_s}$ on $H_0$, divided by $a_s$, the mass is $\lambda_s$. For the component $C$ put $Z_k=V_{B_{u_k}}(C)/a_{u_k}$. For some $c>0$,
\[
  \int Z_k\ge\lambda_{u_k}-O(2^{-cl}),\quad
  \int Z_k^2\le C_1,\quad
  \int Z_k Z_j\le\lambda_{u_k}+O(2^{k-j}+2^{-cl})\quad(k<j).
\]
For the first estimate (F1) averages $G_0(z,y)G_0(y,V_{B_s})/(a_{u_k}a_s)$ on $B_{u_k}$. In the second factor divided by $a_s$ the mean loss is at most $C2^{-(\alpha-3b)l}$ there and it is bounded. Cauchy–Schwarz and (PZ1) allow its replacement by the full row, then use the strip estimate. In the two-visit bound, for the term visiting the smaller cube first, increase the middle and last rows to their full values. The last costs $(1+O(2^{-bl/2}))a_s$ and the middle $(1+O(u_k/u_j))a_{u_j}$, leaving $\lambda_{u_k}$. For the other order average $G(z,w)G(w,y)$ on the larger cube in $w$. This costs $C g_{u_j}^2$ by (PZ1) and Cauchy–Schwarz, giving $C g_{u_j}/g_{u_k}\le C2^{k-j}$ after normalization. The same calculation for equal sides bounds the diagonal.

Integrating $(1-\sum Z_k/n)^2$ now gives
$\lambda_s\ge\sum_{k=1}^n(2k/n^2)\lambda_{u_k}-C/l\ge\min_k\lambda_{u_k}-C/l$.
At the smaller side the new $l$ is at least $(1+b/2)l$. Iteration to the direct bound proves (PZ5).

On a layer $S$ at integer radius in $[5m/2,5m]$, assign surviving sites to the first failed ancestor up to a top dyadic side $s_*\le\tau m$, or to the top cube if all pass. Use a sufficiently small absolute $\tau$. All cubes used lie in $E_m$. For a group $U$ assigned to $B$ of side $s$, if $G_0(i,z)\le q$ on $U$, then
\[
       p_U(i)^2\le (C q/g_s)\min\{q,G_0(i,V_B)\}.
       \tag{PZ6}
\]
Split a first failure among its children. Singletons of present sites always pass. On each piece take $W$ uniform on the child, or on $B$ for a final pass. By (PZ5), $c g_s\le G_0(z,W)\le C g_s$ on the piece. Pair a predictor there with $W$ and apply Cauchy–Schwarz to get the first bound. For the other apply (PZ3) with $i,W$ and that predictor $\pi$ to get $c g_s^2 G_0(i,\pi)^2\le C G_0(i,W)q g_s G_0(\pi,\pi)$. Sum the squared projection bounds using subadditivity from (F4) and $G_0(i,W)\le8G_0(i,V_B)$.

Take $s_*$ the largest dyadic side at most $\tau m$ and assume $m$ large. In an interval $I\subset[5m/2,5m]$ of length $wm\ge8$, average over its integer layers. Let $q$ be the maximum row from $i$ there, $h=G_0(i,V_m)$ and $K=K_m(x,H_0)$. Put $x_s=s/m$. The number of failures of side $s$ is at most $K x_s^{-3-2\alpha} g_m/g_s$, and the same count up to constants works for the passing groups at $s_*$. A cube meets a random layer with probability at most $C x_s/w$. The sum of $G_0(i,V_B)$ over such disjoint cubes of a fixed size is at most $C x_s^{-3} h$. Therefore the two bounds in (PZ6) give at side $s$ a cost at most
\[
 \frac C{w g_m}\min\{K q^2 x_s^{2(\varepsilon-\alpha)}, q h x_s^{-(1-\varepsilon)}\}.
\]
Splitting the geometric sums at $x_s^{2(\varepsilon-\alpha)+1-\varepsilon}=h/(Kq)$ gives
\[
 \mathbb E_I p_S(i)^2
 \le \frac C{w g_m} K^{1-\theta}q^{2-\theta} h^\theta,
 \qquad \theta=\frac{2(\varepsilon-\alpha)}
                         {2(\varepsilon-\alpha)+1-\varepsilon}.
\]
Zero cases follow directly. For a site $z$ strictly within this range of radii let $d$ denote the distance of its radius to the nearer endpoint of $[5m/2,5m]$. Maximize $(d/m)^{3/\theta} G_0(i,z)$. If $d<32$, the maximum is at most $C h$ by counting sites. Otherwise take the interval from $d/4$ to $d/2$ away from the maximizing radius towards the side containing $i$. Its maximum row is at most $2^{3/\theta}G_0(i,z)$. Apply (PZ2) to separate $i,z$, using $p_S(z)^2\le C(m/d)^2g_m$ there. The last display yields
\[
    G_0(i,z)^\theta\le C(m/d)^3 K^{1-\theta}h^\theta
\]
if the maximum is positive. Thus in $[7m/2,4m]$ the maximum row is at most $C K^{(1-\theta)/\theta} h$. Substitution bounds $\mathbb E p_S(i)^2$ by $C K^{2(1-\theta)/\theta} h^2/g_m$ there. Apply this to both sides in (PZ2) and use Cauchy–Schwarz. Bounded $m$ can use singletons on a layer. This proves (PZ4).


## PZ2. A bound on losses at many locations

Use the same grid and let $B^*$ be the cube obtained by adding $512s$ to each face of $B$ of side $s$. For dyadic $r$ put
\[
 \mathcal K_r(H_0)=1+
  \sum_{s\le r}(s/r)^{3+\alpha}g_r^{-1}
           \sum_{B\cap Q_{32r}\ne\varnothing,\,\mathrm{side}(B)=s}d_0(B^*).
\]
Centre these cubes $Q$ at the origin. Let $C$ be the marked component in two critical currents with sources $0y,\varnothing$, $R=|y|\ge2$. For any $N>0$, and any subset $\mathcal R$ of dyadic radii up to $R$,
\[
      \Pr^{0y,0}\left(\sum_{r\in\mathcal R}\mathcal K_r(F-C)>C_N\log R\right)
             \le C_N R^{-N}.\tag{PZ7}
\]
This estimate also permits the centres $Q_{32r}$ to be shifted deterministically.

Here is the exponential moment proof from H Lemma 12.1. For a symmetric nonnegative-entry positive semidefinite finite matrix $M$, use $Q_M(X)=X^TMX$, $M:D=\operatorname{tr}(MD)$, $\Lambda=\|G^{1/2}MG^{1/2}\|_{\rm op}$, $L^2=\operatorname{tr}(MGMG)$, restricting $G$ to the support. For $u\ge0$ with $u\Lambda\le c$,
\[
    G(0,y)\mathbb E^{0y,0} e^{uM:(G-G_{F-C})}\le C e^{C u^2 L^2}.
    \tag{PZ8}
\]
Work first in a finite graph with its own Gram matrix. For independent spins $X,X'$ put $s=(X+X')/2,\ t=(X-X')/2$. The support of $t$ is positively associated under inclusion. Its density is proportional to the product of the two Ising partition sums on the occupied and complementary sets, with couplings doubled. The logarithm of either partition sum using the fair reference measure has increasing increments on adding vertices. Turn on the extra bonds and use nonnegativity of first and mixed derivatives by Griffiths. Taking complements preserves this supermodularity, and the reference factors have constant product. The resulting association follows for instance by exposing membership successively, since conditional probabilities increase with earlier choices by coupled heat bath. The choices are increasing functions of independent uniforms. Conditional spin products in $s$ and $t$ are respectively decreasing and increasing functions of this support, by Griffiths and the zero extensions, and the two systems are conditionally independent. Thus their joint moments are bounded by products of the two separate moments.

Each separate moment is bounded by the Wick sum for $G$, by expanding into the two replicas and dropping signs before applying the pairing bound. Hence for either $B=s^TMt$ or $B=X^TMX'$ each even moment is at most that of the corresponding bilinear form in two independent Gaussians of covariance $G$. With $\lambda_j$ the eigenvalues of $G^{1/2}MG^{1/2}$ the Gaussian exponential moment at $v$ is
$\prod_j(1-v^2\lambda_j^2)^{-1/2}\le e^{C v^2 L^2}$ for $|v|\Lambda\le1/2$, by conditioning on one vector. The spin forms have the same upper bound up to factor two, by the series for $\cosh$. Since $Q_M(X)-Q_M(X')=4s^TMt$, Jensen in $X'$ also bounds the exponential moments of $\pm(Q_M(X)-\mathbb E Q_M(X))$. Expand $Q_M((X+X')/\sqrt 2)$ and use Hölder to obtain
\[
 \mathbb E e^{u(M:G-Q_M((X+X')/\sqrt 2))}\le C e^{C u^2 L^2}
\]
with a smaller $c$. By Jensen for the two independent spins **after deletion** in (F3), the left side of (PZ8) is at most this last expectation with insertion $2t_0t_y$. Its absolute value costs at most a factor two. This proves (PZ8). In free exhaustion the component is tight by (F7), permitting passage at each fixed $M$ by first restricting the component to a finite box. The norm conditions can be used with slack.

Take $M_r$ to be the indicated weighted sum of matrices $V_{B^*}V_{B^*}^T$ in $\mathcal K_r-1$ and sum over $r$ to give $M$. Each $M_r$ has sum of entries at most $C/g_r$, and its marginal is bounded by $C/(r^3g_r)$ in a cube of side $O(r)$ by the bounded overlap at each dyadic side and the weights $(s/r)^\alpha$. For $r\le t$ this gives
\[
   \operatorname{tr}(M_r G M_t G)\le C g_t/g_r .
\]
Indeed use Cauchy–Schwarz for the two pairs with respect to the product of the two matrices as measures, then (PZ1) for the marginal at the larger scale. Thus $L^2\le C|\mathcal R|$ and $\Lambda\le C$ uniformly. For the latter, factor through the direct sum via the block row of $G^{1/2}M_r^{1/2}$. The reversed product has blocks of operator norm bounded by the square roots of the trace estimates. Sum these geometric bounds in rows and columns. Now take a fixed sufficiently small $u>0$ in (PZ8), use $G(0,y)^{-1}\le C R^{p_+}$ and exponential Markov to obtain (PZ7).

**Numerical.** [Cube tests](tests/holes.py) with [output](tests/holes.txt) include the projection and two-visit bounds on induced subgraphs, Gaussian moment comparison through degree twelve, the Jensen step in (PZ8), and the block norm estimate. The algebra of (F1)–(F4) is tested separately in [finite.md](finite.md).


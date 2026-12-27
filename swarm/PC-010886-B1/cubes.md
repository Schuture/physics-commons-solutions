# A positive cubic representation and a localized thermal inequality

**Proved.** Here is an additional consequence of the deletion method of [Wang, Theorem 9.1, (9.2)–(9.4)](https://hexagonmath.org/pdf/2612.07776v1). The cited argument proves, in particular, a positive semidefinite matrix assertion for the fourth cumulant with two sites fixed. Keeping track of where each remainder occurs gives a positive mixture of third tensor powers with **one** site fixed. The same measures represent a local thermal derivative and the two-point function. This supplements [thermal.md](thermal.md). The exponent bound in (D1) needs only the unpolarized estimate there.

## D5. The simultaneous representation

On a finite ferromagnetic graph at zero field use the matrices $G,J$ from [F1](finite.md), symmetric strengths $K_{jk}$ for unordered bonds, and fix the first site $i$. For every site $j$ put
\[
 s_{ji}(f)=1_{\{i=j\}}G(j,f)
      +\sum_k K_{jk}\big[G(i,k)G(j,f)-J(i,k,j,f)\big],
 \qquad a_{ji}=s_{ji}(j).
\]
Here $j$ in a linear slot denotes the unit test there. For $f\ge0$ each bracket is nonnegative. Indeed by (F1) it is $G(i,k)$ times the mean of $G_{-C_{ik}}(j,f)$ in the $ik,0$ experiment. We have $s_{ii}(f)=G(i,f)$. Also
\[
                \sum_i f_i s_{ji}(f)=s_j
\]
of (D2), since $2[G(f,k)G(j,f)-J(f,k,j,f)]$ is the bond covariance with $\sigma(f)^2$. For an individual $i$ one must use the expression above. Replacing the bracket by half of a mixed bond covariance would lose an antisymmetric term.

There are finite positive measures $\omega_{ij}$ on pairs $(v,Q)$, with $0<v\le1$, $Q$ a nonnegative row, $Q_j=1$ and $Q_y\le G(j,y)$, such that
\[
 \begin{aligned}
 G(i,j)&=\int(2-v)\,d\omega_{ij},&
 s_{ji}(f)&=\int v Q(f)\,d\omega_{ij},\\
 J(i,f,g,h)&=\sum_j\int v^2 Q(f)Q(g)Q(h)\,d\omega_{ij}.
 \end{aligned}                                                     \tag{D5}
\]
The linear tests $f,g,h$ may be signed. The measure $\omega_{ii}$ is the point mass of weight one at $(1,G(i,\cdot))$.

### Proof

Use counting measure for $Z$ and the operator $\mathcal D_j$ in [D1](thermal.md). The induction there gives the following positive linear identity for **every** family of smooth odd functions $H$ of the real fields on induced subgraphs, zero on the empty graph. There are positive finite measures $\alpha_{ij}$ on pairs $(U,b)$ of induced vertex sets containing $j$ and real fields there such that
\[
 \frac{\partial_i H_F(0)}{Z_F(0)^2}
       =\sum_j \int \frac{\mathcal D_j H_U(b)}{Z_U(b)^2}\,
                                                   d\alpha_{ij}(U,b). \tag{D6}
\]
Importantly the measures can be chosen independently of $H$.

Here are details. Start with $\partial_i H_F(0)$ and a factor $1/Z_F(0)^2$. At each step the functional is a positive mixture of averages of $\partial_j H_U(X+\sum_l\epsilon_l P_l)$ for nonnegative vectors $X,P_l$ and independent fair signs. Keep the term with $\mathcal D_j$ in place of $\partial_j$ at the actual sampled field. In the other two terms of the definition of $\mathcal D_j$ use oddness and reverse all signs in the subtracted term. Write $D=U-\{j\}$ and $k=(K_{jy})_{y\in D}$. The rest is
\[
       4\cosh(2X_j)\prod_l\cosh(2P_{l,j})\
          \mathbb E H_D(k+\delta X|_D+\sum_l\epsilon_l P_l|_D).
\]
These signs are now independent with means $\tanh(2X_j)$ and $\tanh(2P_{l,j})$ respectively. Write each as deterministic plus with probability its mean, fair otherwise. Absorb deterministic shifts in the new nonnegative base $B$, including $k$. With $A$ the remaining fair sum, the expectation conditionally on those choices is
\[
    \int_0^1 \sum_{y\in D}B_y\,\mathbb E\partial_y H_D(t B+A)\,dt
\]
since $\mathbb E H_D(A)=0$. This is the next step on a strictly smaller graph. The construction has finitely many branches with compact field ranges and bounded weights, since the depth is at most the vertex count. For each kept term multiply the weight by $Z_U(b)^2$ to use the normalized remainder. This proves (D6). The first term is at $j=i$ in the original graph at zero field with weight one, and no other term can delete $i$ again.

At a kept term set $m=\langle\sigma_j\rangle_{U,b}$,
\[
       v=1-m^2,\qquad Q_y=\operatorname{Cov}_{U,b}(\sigma_j,\sigma_y)/v
\]
on $U$ and zero outside. Then $v>0$ by finite fields, and $Q_y$ is half the difference of the two means at $y$ given $\sigma_j=\pm1$. Thus $Q_j=1$, and $0\le Q_y\le G(j,y)$ by monotonicity, [Ding, Song and Sun, Theorem 1.1 (1.3)](https://arxiv.org/pdf/2107.09243) for changing the single pin with the rest of the fields in common, and restoring the deleted vertices at zero field. Push $\alpha_{ij}$ forward to these data.

Apply (D6) to each of the following families, restricting tests on deletion and setting an expression marked at a missing site to zero.

* For $Z^2\langle\sigma_l\rangle$ the normalized derivative at zero is $G(i,l)$. By (D3) the remainder is $1_{\{j=l\}}(2-v)$.
* For $B_l$ in (D3) with $Y=\sigma(f)$ the derivative at zero divided by $Z^2$ is $s_{li}(f)$. Differentiating $C_l$ twice in the $i,k$ coordinates gives after division $2G(i,k)G(l,f)-2J(i,k,l,f)$. The remainder is $1_{\{j=l\}}v Q(f)$.
* For $-Z^2 U_3(\sigma(f),\sigma(g),\sigma(h))/2$ the derivative at zero divided by $Z^2$ is $J(i,f,g,h)$. By polarization of (D3) the remainder is $v^2 Q(f)Q(g)Q(h)$.

This proves all three identities with the same measures.

## D6. Two consequences

**Proved.** For $f\ge0$ one has
\[
  \sum_{j:a_{ji}>0} \frac{2s_{ji}(f)^3}{a_{ji}(G(i,j)+a_{ji})}
                          \le J(i,f,f,f).                              \tag{D7}
\]
Indeed $a_{ji}=\int v\,d\omega_{ij}\le G(i,j)$, with zero implying zero measure. Apply Hölder to $vQ(f)=(v^2 Q(f)^3)^{1/3}v^{1/3}$. The squared integral of $\sqrt v$ is bounded by $a_{ji}\int 1\,d\omega_{ij}=a_{ji}(G(i,j)+a_{ji})/2$. This proves (D7). Replacing the denominator after division by two by $G(i,j)^2$, summing in $i$ against $f_i$, and using convexity with weights $f_i G(i,j)$ gives (D2). With distinct tests (D7) retains additional information on the spatial distribution.

**Proved.** The three-index array $J(P,x,y,z)$ for fixed $P\ge0$ is completely positive, in the sense of being a positive mixture of tensors $q^{\otimes3}$ with $q\ge0$. Thus if its three slots are sampled with weights proportional to this array (assuming nonzero mass), the ordered triple can be generated by three independent draws from a common random probability vector. To see this, normalize each nonzero row to sum one and include the cube of its sum in the mixing weight. The same holds for any finite list of nonnegative test functions in the three slots, and after taking a limit with a common positive normalization. Indeed the convex hull of the third powers of the probability simplex is compact in a finite-dimensional space. One can reduce a finite convex combination to at most one more than the dimension many terms by eliminating affine dependencies, and approximate a probability integral by finite sums. Zero total mass in the limit gives the zero tensor.

In particular the statement holds for bounded, compactly supported nonnegative spin smears of the normalized critical continuum kernel of [B1](bootstrap/input.md). Use independent rounding samples as in B2 and the disjoint Wick pair majorant of [Y2](mirror.md) on the original coordinates. Pass first from finite graphs to the critical lattice and then to the limit in all finitely many entries simultaneously. No assertion about pointwise repeated continuum sites is needed.

For example for five nonnegative tests $A_j$ indexed cyclically, $A=\sum_j A_j$, and any $P,L\ge0$,
\[
            J(P,L,A,A)\ge4\sum_{j=1}^5 J(P,L,A_j,A_{j+1}).            \tag{D8}
\]
For a given nonnegative row $q$ it suffices that $4\sum b_j b_{j+1}\le(\sum b_j)^2$ for $b_j=q(A_j)$. Fix the sum and maximize the edge sum with as few positive entries as possible. If two occupied sites are nonadjacent, the sum of their contributions is linear on redistributing their combined mass. One of them can be eliminated without decrease, a contradiction. Thus at most two adjacent sites remain and the assertion follows from the arithmetic-geometric mean inequality.

**Numerical.** [cubes.py](tests/cubes.py), [output](tests/cubes.txt), follows every branch of (D6) on two examples, integrates with positive ten-point Gauss–Legendre quadrature and compares all components of (D5) with direct spin moments. It also checks (D7) and (D8). In the first trial, using the mixed covariance without the antisymmetric term gave a discrepancy in the linear functional even though the cubic was correct. The displayed polarized formula fixes that issue. These finite tests give no error bound for arbitrary inputs.


## D7. Obstruction for four slots

**Refuted, even for the full critical lattice at fixed sites.** One cannot in general have a positive mixture of **fourth** tensor powers for the entire array $J$, even allowing real rows of either sign. For two sites $i,l$ with $g=G(i,l)\in(0,1)$ index a matrix by the pairs $ii,il,ll$ and take $J$ on each pair of pairs. Since each spin squares to one, this gives
\[
        \begin{pmatrix}
           1&g&g^2\\
           g&g^2&g\\
           g^2&g&1
        \end{pmatrix},
             \qquad \det=-g^2(1-g^2)^2<0 .
\]
A positive mixture would give a Gram matrix of products of two coordinates of the random row. Take nearest neighbours in the full critical model. Positivity follows by retaining just their bond, and strict inequality from one follows by conditioning on the six neighbouring spins at finite coupling. This is an obstruction for the lattice tensor with repeated sites. It makes no assertion about fourth powers after a continuum limit of smears. The [numerical test](tests/cubes.py) compares the determinant with the formula at all pairs in its two examples.


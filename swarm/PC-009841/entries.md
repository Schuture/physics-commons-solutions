# Nearly quadratic entry complexity for sampling

**Proved analytically.** Suppose $\alpha(3+\rho)<2$. A classical sampler accessing the network through at most
\[
                     m^2/(\log m)^{54} \tag{1}
\]
individual complex entries has TV error tending to **one** in Haar probability. The entries may be exact and chosen adaptively, with private randomness and arbitrary computation. Access to bits of individual entries is covered by giving the whole entry at its first use. In particular the exponent of entry access for fixed small errors is two. Reading the whole input gives an upper bound for entry complexity with unrestricted computation. This is a restriction on access, not a superpolynomial time lower bound.

The argument is independent of the forward-product theorem. Its probabilistic input from the optics is the separated singular value and macroscopic occupation in [spectrum.md](spectrum.md). The remainder uses changes of variables in Haar measure. A key point is that the set of queried positions may itself encode information. All changes of variables involving the adaptive transcript will be injective on the relevant pieces **including across distinct transcripts**.

We use the real Frobenius metric and scalar product $\langle H,K\rangle=\operatorname{Re}\operatorname{tr} H^\dagger K$. Matrix norms are denoted by $\|\cdot\|_{\rm F}$ and $\|\cdot\|_{\rm op}$. A bound for a derivative as a linear map of matrices uses the Frobenius norms unless specified. Write $A$ for conjugation on the active inputs and zero on the rest, viewed as a real self-adjoint operator. In what follows the letter $S$ is the full mask, $P_S$ its coordinate projection.

## 1. A function with strictly negative Haar Laplacian on true outputs

For fixed $S$ let $f(U)$ be the largest eigenvalue of the real self-adjoint map
\[
                  P_S U A U^\dagger P_S .
\]
It is the largest singular value in spectrum.md before squaring. In this section $f$ always uses the same fixed mask when differentiating. There are constants $c,\eta>0$ such that with probability tending to one under the true joint experiment,
\[
 \eta<f<1-\eta,\qquad
 f-\lambda_{\rm next}>\eta,\qquad \Delta f\le -c m, \tag{2}
\]
where $\lambda_{\rm next}$ is the second real eigenvalue and $\Delta$ is the Haar Laplacian on $U(m)$ with the stated metric. We will also use delocalization of four unit or subunit vectors specified below.

**Regularity.** On a slightly enlarged gap region (gap $\ge\eta/2$ and $f$ away from zero and one) use the same eigenvalue formula on the ambient matrix space. If $y$ is a unit real eigenvector, represented as a complex vector supported on $S$, set $v=A U^\dagger y$. The ambient real gradient is the complex rank-one matrix
\[
                         D=\nabla_{\rm amb} f=2y v^\dagger .
\]
The ambient Hessian $H$ obeys
\[
  |\langle E,H E\rangle|
               \le C(\|E v\|^2+\|E^\dagger y\|^2) . \tag{3}
\]
Indeed the second derivative of the operator contributes $2(y,E A E^\dagger y)_{\mathbb R}$, and the remainder uses twice the reduced resolvent at the top eigenvalue applied between the first variations on $y$, each of norm at most $\|E v\|+\|E^\dagger y\|$. The reduced resolvent is the inverse gap on the orthogonal complement and zero on the eigenline, by eigenvalue differentiation. The Hessian has rank $O(m)$: its bilinear form factors through $(Ev,E^\dagger y)$, by the same formula. The gradient and Hessian are locally Lipschitz in Frobenius distance with dimension-independent constants, and the gradient difference has rank at most two as a complex matrix. One verification uses the spectral projection as the contour integral of the resolvent on a circle of fixed radius within the gap, and the resolvent identity. Equivalently the top vector with locally chosen sign and the reduced resolvent have bounded derivatives by the gap. These estimates hold on balls of a fixed sufficiently small radius about the region in (2).

The tangent projection is $\mathcal P E=(E-U E^\dagger U)/2$. On the group
\[
             \nabla f=\mathcal P D,\qquad
             \Delta f=-m\langle U,D\rangle+\operatorname{Tr}(\mathcal P H), \tag{4}
\]
using the real trace on matrix space for $\operatorname{Tr}$. Indeed for a real Frobenius orthonormal basis of skew-Hermitian matrices $\sum X_i^2=-m\mathbf1$, by the basis in separation.md. Differentiate on the geodesics $e^{tX_i}U$. In particular $\Delta f/m$ is bounded and locally Lipschitz with a dimension-independent bound by the rank and norm estimates just given. Moreover $U v=f y+u$ with $u$ supported outside $S$ and
\[
                 \|u\|\ge\min(f,1-f),\qquad
                 \|\nabla f\|_{\rm F}^2=2\|u\|^2 .
\]
The first follows by applying $U A U^\dagger-f$ to $y$, since the ambient real spectrum is contained in $\{-1,0,1\}$. The second follows from $\mathcal P D=(y u^\dagger-u y^\dagger)U$.

**Typical sign.** Fix the true total $n=2l$ and mask with the typical limiting fractions, and consider the subspace tilt $T=g_l/G_l$ in containment.md. The top gap and interval in (2) hold with high tilted probability for some $\eta>0$ by spectrum.md. On that region
\[
         \langle\nabla f,\nabla\log T\rangle
                 =\frac{\mathbb E[N_1\mid U]}{f}\|\nabla f\|_{\rm F}^2, \tag{5}
\]
where $N_1$ is the photon occupation of the top Takagi mode in the normalized projected pair state at $n$. Indeed the directional variation along $\nabla f$ changes the compressed top singular value by $\|\nabla f\|^2$ and leaves the first derivatives of all bulk spectral traces unchanged when restricted to the bulk. In the Takagi basis the compression of the variation to two directions orthogonal over $\mathbb C$ to $y$ is zero, by the generator $y u^\dagger-u y^\dagger$ and $P_S u=0$. Trace differentiation of the determinant series therefore gives only the top derivative, also at bulk multiplicities. The logarithmic derivative in $f$ of the coefficient is $\mathbb E[N_1\mid U]/f$ by its nonnegative monomials. The right side of (5) divided by $m$ is nonnegative and exceeds a constant $a>0$ with tilted probability tending to one, by the macroscopic occupation result.

Take a nonnegative bounded Lipschitz cutoff $\varphi$ on the enlarged gap region equal to one on the smaller interval and gap in (2) when $\Delta f/m\ge-a/4$, and supported where $\Delta f/m\ge-a/2$. More precisely use piecewise linear ramps in $f$, gap and $\Delta f/m$, zero outside the enlarged region. It has bounded Lipschitz constant by the preceding estimates. Integration by parts gives
\[
  \mathbb E_T\varphi\left(\Delta f/m+\langle\nabla f,\nabla\log T\rangle/m\right)
                    =-m^{-1}\mathbb E_T\langle\nabla\varphi,\nabla f\rangle=o(1).
\]
This also holds with the Lipschitz ramps by approximation, using the vector field supported inside the gap region. The factor in parentheses on the support is bounded below by $-a/2$ and is at least $a/2$ except with probability $o(1)$. This proves (2) under the tilt. The inequalities in (2) are invariant under rotations within $S$ and its complement, including the Laplacian condition by isometry. Thus their probabilities are identical under exact support by the rotation identity in containment.md. Mixing over the typical totals and sizes establishes (2).

**Delocalization.** For later use, the four vectors
\[
                       y,\quad Uv,\quad U^\dagger y,\quad v \tag{6}
\]
can each be approximated in Euclidean norm to any fixed positive error by vectors with coordinate moduli at most $K/\sqrt m$, with probability tending to one for a sufficiently large fixed $K$. For $y$ use the empirical fourth-moment bound in Section 5 of spectrum.md. In $Uv=f y+u$ the exterior direction is uniform conditional on its length by rotation invariance in $S^c$. On the input side the active real and imaginary parts of $U^\dagger y$ are rotationally invariant separately under real orthogonal rotations, and the inactive part is unitarily invariant. This follows by right symmetry of the state, taking the top sign uniformly. The same bounds apply to $v$ by definition. The corresponding scaled empirical fourth moments are bounded with high probability by Gaussian sphere normalization. Truncating coordinates proves the assertion.


## 2. Transversality of sparse observations

Put $L=\log m$, $d=\lfloor m/L^{50}\rfloor$. A position set $T$ will be called sparse here if at most $d$ positions lie in any row or column. Write $E_T$ for the real isometric inclusion into complex matrices of the real and imaginary coordinates of the entries of $T$, and $E_T^*$ for restriction. With Haar probability tending to one,
\[
             \sup_{T\ {\rm sparse}}\|2E_T^*\mathcal P E_T-\mathbf1\|=o(1).
 \tag{7}
\]
The supremum is over all such patterns, without any independence requirement.

Here are details of the uniform estimate. It suffices to show
\[
         \sup_{M,H}|\langle H,U M^\dagger U\rangle|=o(1)
\]
for matrices of Frobenius norm at most one with sparse supports, possibly different. Decompose each matrix by clipping singular values. Write $C_a(M)$ for its nearest point in Frobenius norm in the operator-norm ball of radius $a$. It clips each singular value to $a$ by taking the matrix in its singular bases and dropping off-diagonal entries in the minimization. This projection is nonexpansive by convexity. Write $M$ as the telescoping sum of $C_{2^{-j}}(M)-C_{2^{-j-1}}(M)$ for $0\le j<\lceil\log_2 m\rceil$, and the final remainder of Frobenius norm at most $m^{-1/2}$. A piece at index $j$ has rank at most $r=\min(m,4^{j+1})$, operator norm at most $1/\sqrt r$, and Frobenius norm at most one. It can be written as $M B$ and also $B'M$ with contractions $B,B'$ of rank at most $r$, by the same singular bases.

We construct Frobenius nets of mesh $O(\epsilon)$ with $\epsilon=L^{-3}$ for each class of pieces, with log size $o(mr\epsilon^2)$. For $r\ge m/L^{24}$ use the full sparse-matrix net of log size $O(md\log m)$ and the 2-Lipschitz bound for a difference of projections. For this net count supports by at most $(m^2+1)^{md}$ and use the real volume bound in each coordinate subspace.

For $r<m/L^{24}$ set $t=\lceil r/\epsilon^2\rceil$. A piece $J=M B$ is within $\epsilon$ of a sum of $t$ normalized sparse columns times row vectors with sum of row norms at most $\sqrt r$. Indeed expand $MB$ in column-row products. The sum of the products of the norms is at most $\|M\|_{\rm F}\|B\|_{\rm F}\le\sqrt r$. Average $t$ independent terms with probabilities proportional to these products, dividing by the probability of each draw. The mean squared Frobenius error is at most $r/t$. The zero case is trivial. Thus $J$ is within $\epsilon$ of $V K$ with $V$ consisting of $t$ unit $d$-sparse columns and $\|K\|_{\rm F}\le\sqrt r$. The same holds on the right using $B'M$, with columns of a matrix $W$.

To avoid any conditioning assumption on these columns set $\lambda=\epsilon^2/r$ and
\[
      P_V=V(V^\dagger V+\lambda\mathbf1)^{-1}V^\dagger
\]
and likewise $P_W$. Both are contractions and $\|(1-P_V)V\|_{\rm op}\le\sqrt\lambda$ by singular values. Thus $\|J-P_V J P_W\|_{\rm F}\le4\epsilon$. The last approximation is of the form $V Z W^\dagger$ with $\|Z\|_{\rm F}\le1/\lambda$ by the filtered inverse singular values. Cover the sparse columns and this $t$-by-$t$ coefficient matrix on inverse-polynomial meshes, giving additional error at most $\epsilon$ by telescoping since all norms and dimensions are polynomially bounded. The log size is
\[
                O((td+t^2)\log m)=o(mr\epsilon^2)
\]
uniformly in this range. In either range take one actual piece from each nonempty net cell, doubling the radius but preserving the original operator and Frobenius bounds.

For fixed pieces of ranks bounded by $r_1,r_2$ with those norm bounds, the function $\langle H,U M^\dagger U\rangle$ has mean zero by global phase and Lipschitz constant at most $2/\sqrt{\max(r_1,r_2)}$. To see this telescope the two unitary factors and use either the operator bound for $M$ or that for $H$. The Haar concentration inequality in separation.md and the net estimates give a simultaneous $O(\epsilon)$ bound for every pair of pieces with probability tending to one, by the union bound over the nets and $O(L^2)$ pairs of scales. Passing from the nets costs just $O(\epsilon)$ per pair. Summing gives $O(L^2\epsilon)+o(1)=o(1)$, proving (7).

### Fixing heavy rows and columns

Allow two specified index sets $I,J$ of rows and columns respectively, of sizes at most $m/L^3$, to be completely revealed. Delete their positions from the remaining sparse pattern. Given these whole rows and columns, the action on the remaining spaces is Haar of dimension $M=m-|I|-|J|$ almost surely, by the conditional frame rule. Indeed the fixed input space is the span of the $J$ coordinate axes and $U^\dagger$ applied to the $I$ axes. Its image is the span of the $I$ axes and the $U$ images of the $J$ axes. Write $P_R,P_L$ for projections onto the orthogonal complements of these two fixed spaces, respectively. Put $V=P_L U P_R$. The conditional manifold consists of matrices with the fixed action and an arbitrary unitary isometry in place of $V$, with tangent projection
\[
              \mathcal P_0 X=(P_L X P_R - V X^\dagger V)/2 .
\]
The rank formula follows also from the small cross norms below. These projections are fixed along the conditional manifold.

Uniformly over all such $I,J$ and remaining sparse $T$, with Haar probability tending to one,
\[
              \|2E_T^*\mathcal P_0 E_T-\mathbf1\|=o(1). \tag{8}
\]
Indeed every submatrix of $U$ with at most $2m/L^3$ rows and at most $2m/L^3$ columns has vanishing operator norm with high probability simultaneously. Take fixed-mesh nets of unit vectors on the coordinate subsets, count subsets by the binomial bound, and apply Haar concentration to each bilinear form, with log net count $o(m)$ at fixed accuracy. In particular the two families spanning each fixed space have Gram matrix within $o(1)$ of identity. For any matrix $X$ supported on $T$, each column vanishes on $I$ and is $d$-sparse. Its projection onto the fixed output space therefore has norm $o(1)$ times its norm by the submatrix bound applied to the columns $J$. Similarly each row has vanishing relative projection onto the fixed input space. Hence $\|X-P_L X P_R\|_{\rm F}=o(1)\|X\|_{\rm F}$. Since $\mathcal P_0 X=\mathcal P(P_L X P_R)$, (7) proves (8).

On the same event, if (6) holds with sufficiently small fixed truncation error then
\[
                   \Delta_0 f\le -c m/2 \tag{9}
\]
whenever (2) holds, for all large $m$. Here $\Delta_0$ is the Laplacian on the conditional manifold. In detail, its formula is
$-M\langle V,D\rangle+\operatorname{Tr}(\mathcal P_0 H)$ as in (4). Put $r=m-M$. Delocalization of (6) implies $\|(1-P_L)y\|+\|(1-P_R)v\|$ is arbitrarily small by choosing the truncation error small and then $m$ large, since each fixed space is spanned by the two almost orthogonal families above. The change in the first term of (4) is bounded by $O(r)$ plus $O(m)$ times these small norms. For the trace loss, use a tangent basis $U X_i$ in input coordinates adapted to $P_R$. The missing generators have at least one index in the fixed $r$-space. The sum of $X_i^\dagger X_i$ over these is $m\mathbf1-M P_R$, by subtracting the two full basis sums. The same holds for $X_i X_i^\dagger$. Use (3) to bound the trace loss by
$C(2r+m\|(1-P_R)v\|^2+m\|(1-P_L)y\|^2)$.
This proves (9).


## 3. Lifting translations of the queried entries

In Sections 3–4 keep heavy rows and columns fixed and use the conditional Haar manifold above, possibly the whole group. Write $E=E_T$, and on the open region $\mathcal A=E^*\mathcal P_0 E>\mathbf1/4$ define
\[
     \mathcal R=\mathcal P_0 E\,\mathcal A^{-1},\qquad
     Y_b=\mathcal R b,\qquad Z_b=E\mathcal A^{-1}b.
\]
The vector field $Y_b$ for constant real coordinate vector $b$ translates the queried entries at constant velocity $b$ since $E^*Y_b=b$. Write $\operatorname{div}_0$ for divergence on the conditional manifold. There is a matrix $J_T$ supported on $T$ defined by
\[
                    \operatorname{div}_0 Y_b=\langle J_T,E b\rangle .
\]
On the stated open region one has absolute bounds
\[
 \|\mathcal R\|\le4,\qquad
 \|d J_T[H_0]\|_{\rm F}\le C(m+\|J_T\|_{\rm op})\|H_0\|_{\rm F}
                  \quad\text{for tangent }H_0 . \tag{10}
\]
It is important here to use the **operator norm** of $J_T$ on the right.

We supply the calculation. Write $E_j$ for the matrix basis columns of $E$ and $R_j$ for those of $\mathcal R$. For a tangent $H_0$,
\[
 d\mathcal P_0[H_0]X=-(H_0 X^\dagger V+V X^\dagger H_0)/2 .
\]
In differentiating $\mathcal P_0 Z_b$ with $Z_b$ held fixed, the divergence is $-M\langle V,Z_b\rangle$ by the Laplacian of the linear coordinate. Differentiating the inverse in $Z_b$ adds the trace on the tangent space of
$H_0\mapsto -\mathcal R E^*d\mathcal P_0[H_0] Z_b$.
Cycling this real trace to the coordinate space yields
$-\sum_j\langle E_j,d\mathcal P_0[R_j]Z_b\rangle$. Hence
\[
  C_0=-M V+\tfrac12\sum_j(V E_j^\dagger R_j+R_j E_j^\dagger V),
            \qquad J_T=E\mathcal A^{-1}E^* C_0. \tag{11}
\]

For clarity, if $Z_j=E\mathcal A^{-1} e_j$ with real coordinate units $e_j$, then
\[
 \left\|\sum_j Z_j^\dagger Z_j\right\|_{\rm op}
      +\left\|\sum_j Z_j Z_j^\dagger\right\|_{\rm op}\le C m .
\]
Indeed for $E_j$ each sum has norm at most $2m$, and a real coefficient change of norm at most four changes each quadratic bound by at most sixteen. The same bounds hold for $R_j=\mathcal P_0 Z_j$ by its two-term formula. Matrix Cauchy–Schwarz therefore gives $\|C_0\|_{\rm op}\le C m$. Moreover
\[
          \sum_j\|d R_j[H_0]\|_{\rm F}^2\le C m\|H_0\|_{\rm F}^2 .
\]
Use $d R_j[H_0]=(1-\mathcal R E^*)d\mathcal P_0[H_0] Z_j$ and sum the squares of the two displayed product terms in the projection derivative. Differentiating (11) now gives $\|d C_0[H_0]\|_{\rm F}\le C m\|H_0\|_{\rm F}$. For example $\|\sum E_j^\dagger dR_j\|_{\rm F}^2\le\|\sum E_j^\dagger E_j\|_{\rm op}\sum\|dR_j\|_{\rm F}^2$ by block multiplication. Finally
\[
           d J_T[H_0]= E\mathcal A^{-1}E^*
                   (d C_0[H_0]-d\mathcal P_0[H_0] J_T).
\]
The last projection derivative costs at most $\|H_0\|_{\rm F}\|J_T\|_{\rm op}$, proving (10).

## 4. Controlling the divergence even for adaptive choices

Consider a measurable decision rule on the conditional Haar manifold which reads entries in sequence and stops with a set $T$. Decisions and output depend only on the recorded answers and fixed private coins. Repeated queries may be removed. For this section no sparsity is necessary; we restrict the estimates to terminals where
\[
                          \mathcal A\ge 3\mathbf1/8 . \tag{12}
\]
For every fixed matrix $D_0$ and real $t>0$ use the time-$t$ flow on each terminal pattern with $b=E^*D_0$. Suppose on the terminals under consideration $t\|b\|\le c_*$ for a sufficiently small absolute constant. Then the flow stays inside the open region of (10), since its speed is at most $4\|b\|$ and $\mathcal A$ is Lipschitz with absolute constant. The log volume Jacobian of this flow on each pattern at its starting point is at least
\[
 t\langle J_T,D_0\rangle-
             C t^2 \|b\|^2(m+\|J_T\|_{\rm op}) . \tag{13}
\]
Indeed the Jacobian solves the scalar differential equation with log derivative equal to divergence, by differentiating the flow in local volume coordinates. Along this short flow (10) and integration bound $m+\|J_T\|_{\rm op}$ by a constant times its starting value (Gronwall). The derivative error of the divergence is at most $C\|b\|^2(m+\|J_T\|_{\rm op})$.

The integral of the exponential of (13) over eligible starting points, with their **actual adaptive patterns**, is at most one. To prove this assertion apply the change of variables separately on each pattern. The flow with fixed pattern and fixed $D_0$ is smooth and injective on the stated starting set, using uniqueness of its backward solution. The images for different patterns are disjoint. From the final matrix one can repeat the decision rule supplying at each queried location the final entry **minus** $t$ times that entry of $D_0$. This recovers the original answers in order, since the positions ultimately used have exactly these shifts. Heavy rows and columns are fixed and need no shift. The decision rule therefore recovers the original pattern. There are finitely many patterns and the argument works on arbitrary measurable subsets, with no regularity of the decisions. This is why the estimate does not lose a factor counting the possible adaptive query patterns.

Here are two consequences, each with conditional failure probability $\exp(-\Omega(m))$ for fixed constants, on terminals satisfying (12).

1. $\|J_T\|_{\rm op}\le C_1 m$ for an absolute constant $C_1$. Take $D_0$ from a fixed sufficiently fine constant-mesh net of complex rank-one matrices $u v^\dagger$ with unit vectors, of size at most $e^{C_2 m}$. One net member has $\langle J_T,D_0\rangle\ge\|J_T\|_{\rm op}/2$ by choosing phases and using the operator norm. In (13) take a sufficiently small constant $t$, using $\|b\|\le1$. At $\|J_T\|_{\rm op}>C_1m$ the bound for this member exceeds $(C_2+1)m$ by choosing $C_1$ sufficiently large. Use the integral bound and union over the net.
2. For every fixed $K,\delta>0$, on sparse terminals,
\[
      |\langle J_T,u v^\dagger\rangle|\le\delta m
 \tag{14}
\]
simultaneously for $\|u\|,\|v\|\le1$ with entries of modulus at most $K/\sqrt m$. Indeed take nets within these sets of mesh at most $\delta/(10(C_1+1))$, including signs. By the preceding bound it suffices to prove the assertion at net points with $\delta/2$. Now $\|b\|\le K^2\sqrt{d/m}=o(1)$ by sparsity. Take $t$ a large **fixed** constant so $t\delta/2$ exceeds the constant in the log net size divided by $m$ by at least two. The quadratic cost in (13) is $o(m)$ whenever the first bound holds, and the speed condition is satisfied eventually. The same union argument proves (14).

In particular $\langle J_T,D\rangle$ for the actual gradient in (3) is as small a fixed fraction of $m$ as desired on the delocalization event, by taking the truncation error small enough compared with $1/C_1$ and using (14) on the truncated vectors. $D$ may depend on the whole matrix and output. The simultaneous form of the estimates is essential.


## 5. A volume increase with all answers fixed

On each eligible pattern and fixed output $S$ consider the vector field
\[
           X=-\mathcal P_0 D+\mathcal R E^* D .
\]
It is tangent to the conditional manifold and $E^*X=0$, so this flow preserves every queried entry and also the heavy rows and columns. In the open region with the gap its speed is bounded by a constant. Its divergence is
\[
       \operatorname{div}_0 X=
          -\Delta_0 f+\langle J_T,D\rangle
                    +\operatorname{Tr}(\mathcal R E^* H). \tag{15}
\]
For the last term, differentiating the varying coefficient $E^*D$ first gives the trace of $\mathcal R E^* H$ **restricted to tangent directions**, which is the same as its full real trace since the range is tangent.

The last term is $O(d)$ uniformly. Here is a direct verification to account also for nontangent $E_j$. The Hessian bilinear formula used in (3) bounds $|\langle E_j,H R_j\rangle|$ by
\[
       C(\|E_j v\|+\|E_j^\dagger y\|)(\|R_j v\|+\|R_j^\dagger y\|).
\]
When the pattern is sparse, the two sums $\sum E_j^\dagger E_j$ and $\sum E_j E_j^\dagger$ have operator norms at most $2d$, since the real and imaginary units occur once in each queried position. The same control up to a constant applies to the $R_j$ by the argument after (11). Summing by Cauchy–Schwarz gives the bound for the trace.

Take a fixed small enough truncation error in (6) so (9) holds and the good divergence bounds of Section 4 give $|\langle J_T,D\rangle|\le c m/8$ initially. On (2), (8), (12) and these good events the right side of (15) is therefore at least $c m/4$ for large $m$. Furthermore for a sufficiently small **constant** time $t_0>0$ it stays above $c m/8$ along the flow. Indeed the gap and the lower bound $\mathcal A>\mathbf1/4$ persist by the speed bound. On this region $m^{-1}\Delta_0 f$ is uniformly locally Lipschitz as in (4), and $\langle J_T,D\rangle/m$ has a bounded derivative along the flow by (10), Gronwall, the operator norm bound at the start, and the bounded-rank Lipschitz change of $D$. The trace term stays $O(d)$ directly. All constants here are uniform over the heavy choices, patterns and outputs. The local flow exists on this interval by the stated bounds and smoothness inside the open region.

Consequently the volume expansion is at least $\exp(c t_0m/8)$. The integral argument of Section 4 applies now **without shifts**, since the observed entries are unchanged. In particular the whole decision path and the selected mask are unchanged, so the vector field for the inverse flow is determined by the endpoint. For each conditional experiment the Haar probability of the indicated good starting events is at most $\exp(-c t_0m/8)$. Including the exceptions from Section 4 still gives an exponentially small bound. This argument applies after fixing all private randomness and then averaging it.

## 6. Removing the choice of heavy positions

For any run obeying (1), call a row or column heavy if it contains more than $d$ different queried entries. Each heavy index set has size at most $m/L^3$ for large $m$. There are $\exp(o(m))$ possible pairs of these sets by the binomial bound. For each fixed pair consider the algorithm on the conditional Haar manifold after revealing those entire rows and columns. It may simply use these entries when requested and otherwise follow its original rule. We count only its terminal patterns having the indicated heavy sets. All other queried entries form a sparse pattern. The same disjoint-image argument applies to any subset of terminal patterns. The estimates of Sections 4–5 are uniform over the revealed values because $P_L,P_R$ and $V$ have norm at most one, and (12) is explicitly required only on the counted starting events. Integrate over the heavy observations and sum the exponentially small bounds over their subexponential index choices.

It follows that under the algorithm it is asymptotically impossible to have simultaneously (2), the indicated fixed delocalization tolerance in (6), and the uniform bounds in (8) and on the small submatrices of $U$ used in (9). These conditions use only $U,S$ and the fixed parameters. More explicitly one may require $\mathcal A\ge3\mathbf1/8$ for every indicated pattern and heavy choice, and a sufficiently small fixed upper bound on all the small submatrix norms. They have probability tending to one under the true law by Sections 1–2. Thus the joint TV tends to one. As in the other obstructions, the common Haar marginal proves convergence of the conditional TV to one in Haar probability.

No restriction on complexity of processing the read entries was needed. These tests in the proof of the lower bound need not themselves use few entries.


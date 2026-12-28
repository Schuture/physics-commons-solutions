# A test based on cycles of the optical covariance

**Proved analytically.** Let $s=\sinh^2 r>0$, $\alpha_m=k/m\to\alpha>0$, $\rho_m=\alpha_m s\to\rho$, and $p_m=\rho_m/(1+\rho_m)$. We include the finite-size centering to make all moment estimates uniform. Use
\[
 a=\frac{1+s}{(1+\rho)^2},\quad b=\frac{(1-\alpha)s}{(1+\rho)^2},\quad
 \beta=a+b,\quad d=a-b=\frac1{1+\rho},\qquad
 v_j=\frac{\beta^j+(-d)^j}{2j}.
\]
Subscripts $m$ on $a,b,\beta$ mean substitution of $\alpha_m,\rho_m$.

Let $\mathsf P$ draw $U$ from Haar measure and then the true mask from $P_U$. Let $\mathsf Q$ draw the same $U$ and, independently, a mask from $\overline P=\int P_V\,dV$. Sometimes we also retain the hidden total $n$ in both laws, drawing $(n,S)$ independently of $U$ under $\mathsf Q$ using its joint Haar average. The statistics below need only $(U,S)$.

## 1. Observable statistics and theorem

Let $R$ be the first $k$ columns of $U$, $H=RR^\dagger$, $G=RR^t$. Use matrices indexed by output modes, with two entries per mode. Define $Z$ by the blocks
\[
 Z_{ij}=\begin{pmatrix}q_{ij}&z_{ij}\\\bar z_{ij}&\bar q_{ij}\end{pmatrix},\quad
 q_{ij}=\frac{s(H_{ij}-\alpha_m\delta_{ij})}{(1+\rho_m)\sqrt{\rho_m}},\qquad
 z_{ij}=\frac{\sqrt{s(1+s)}G_{ij}}{(1+\rho_m)\sqrt{\rho_m}} .
\]
A common change of squeezing phase amounts to a common diagonal conjugation. For $Y_i=(\mathbf1_{i\in S}-p_m)/\sqrt{p_m(1-p_m)}$, use the following statistics.
\[
\begin{aligned}
 T_1&=\sum_i q_{ii}Y_i,\\
 T_2&=\sum_{i<j} (|q_{ij}|^2+|z_{ij}|^2-\beta_m/m)Y_iY_j,\\
 T_j&=\frac1{2j}\sum_{i_1,\ldots,i_j\ {\rm distinct}}
 \operatorname{tr}(Z_{i_1 i_2}\cdots Z_{i_j i_1})Y_{i_1}\cdots Y_{i_j},
 \quad j\ge3.
\end{aligned} \tag{1}
\]
The trace is real by the block structure and unchanged by reversal since $Z_{ji}=Z_{ij}^\dagger$. Thus each simple unoriented cycle for $j\ge3$ occurs once. The subtraction in $T_2$ is important. It removes a contribution from the total number of clicks.

**Cycle theorem.** For every fixed $K$, under $\mathsf Q$ the vector $(T_j)_{1\le j\le K}$ converges in all joint moments and in law to independent $N(0,v_j)$. Under $\mathsf P$ the limits are independent $N(v_j,v_j)$. A zero variance means a constant zero. Under $\mathsf Q$, two independent masks with the same $U$ give independent copies of the limiting vector. These assertions hold for every fixed positive squeezing and filling, on both sides of the transition.

## 2. Two local facts

**Haar entries.** On each fixed set of modes, the off-diagonal pairs $(\sqrt m q_{ij},\sqrt m z_{ij})$, $i<j$, converge jointly in moments to independent pairs of independent circular complex Gaussians of variances $b,a$ (variance means $\mathbb E|X|^2$). The $\sqrt m q_{ii}$ converge to independent real $N(0,b)$ independent of those pairs. The $\sqrt m z_{ii}$ also have all moments uniformly bounded.

Indeed for $l$ fixed rows write them as $(XX^\dagger/m)^{-1/2}X/\sqrt m$ with $X$ an $l\times m$ standard complex Gaussian array. This is Haar on orthonormal rows by right invariance. Let $A$ denote the diagonal projection on the first $k$ coordinates. Up to normalization by the same row matrix on both sides, the centered and scaled matrices are
\[
 m^{-1/2}X(A-\alpha_m\mathbf 1)X^\dagger,\qquad
 m^{-1/2}X A X^t.
\]
They are sums of centered independent column contributions. Pairing a column with itself gives variance $\alpha(1-\alpha)$ on the Hermitian diagonal and off diagonal, $\alpha$ on symmetric off diagonals and $2\alpha$ on symmetric diagonals. Other real covariances between the indicated distinct entries vanish by independence and phase symmetry, with circular complex limits off the Hermitian diagonal. The joint Gaussian limits with all moments follow by expanding fixed products, since columns appearing once give zero and only pairings can survive. For the normalization, $XX^\dagger/m-\mathbf 1$ has $L^p$ norm $O_p(m^{-1/2})$ for each fixed finite moment order $p$ by the same expansion. Here the constant may depend on $p$. When the norm is below $1/2$ the inverse square root differs from identity by at most a constant times this norm. The complementary event is smaller than any fixed inverse power by taking high moments, and the actual row-normalized entries after scaling are $O(\sqrt m)$. This proves the assertions after inserting the deterministic prefactors.

**Vacuum identity.** For a fixed set $D$ of output modes,
\[
 P_U(S\cap D=\varnothing)=(1+\rho_m)^{-|D|}
             \det(\mathbf 1+\sqrt{\rho_m} Z_{DD})^{-1/2}. \tag{2}
\]
One derivation uses the coherent-state density $\pi^{-m}|\langle w|\psi\rangle|^2$ with Lebesgue measure on complex coordinates. Integrating outside $D$ and evaluating the marginal at zero, multiplied by $\pi^{|D|}$, gives the vacuum probability by the coherent resolution of identity (integrate monomials against the complex Gaussian). On a squeezed input the density is proportional to $\exp(-|w|^2+\tanh(r)\operatorname{Re} w^2)$ in a choice of phase, by the squeezed pair exponential. Its moments $\mathbb E|w|^2,\mathbb E w^2$ are $1+s,\sqrt{s(1+s)}$. Vacuum gives $1,0$. Under $U$ this centered Gaussian is pushed forward by $w\mapsto Uw$. Thus the covariance in doubled complex coordinates on $D$ is $(1+\rho_m)(\mathbf1+\sqrt{\rho_m}Z_{DD})$. This is unitarily equivalent to the real covariance of the real and imaginary coordinates scaled by $\sqrt2$. The density at zero gives (2).

For distinct modes $D$ of size $l$, expand $Y_i=(1-(1+\rho_m)\mathbf1_{i\notin S})/\sqrt{\rho_m}$. By (2) and inclusion-exclusion,
\[
 \mathbb E_{P_U}\prod_{i\in D}Y_i
   =\sum_{\mathcal C}\prod_{\gamma\in\mathcal C} w_\gamma
     + O_{L^p(U)}(m^{-(l+1)/2}). \tag{3}
\]
Here $\mathcal C$ ranges over partitions of $D$ into unoriented cycles including loops and double edges. The $w_\gamma$ are exactly the coefficients of the $Y$ products in (1), except that the double edge uses $|q_{ij}|^2+|z_{ij}|^2$ **without** the subtraction. This holds for each fixed $p<\infty$. For the empty set the answer is one.

To verify (3), in each determinant use the exponential of $\sum_{j\ge1}(-1)^j\rho_m^{j/2}\operatorname{tr} Z^j/(2j)$ on the corresponding subset. Inclusion-exclusion discards all terms missing a vertex. At order $l$ each vertex occurs exactly once and the signs and powers of $\rho_m$ cancel. The exponential removes cycle ordering, and cyclic origins and reversals give precisely the factors in (1), including $\operatorname{tr}Z_{ii}/2$ and $\operatorname{tr}(Z_{ij}Z_{ji})/2$. The remainder for small norm is bounded by a constant times $\|Z_{DD}\|^{l+1}$. The preceding entry estimates give this order in every $L^p$. Outside a sufficiently small ball the probability is smaller than every inverse polynomial, while the exact left side and the retained polynomials are bounded for fixed $l$. In particular for either true or independent Haar-averaged masks, a product on $l$ distinct modes has conditional mean $O_{L^p(U)}(m^{-l/2})$.

## 3. Moment proof

Expand a fixed product of statistics into labeled configurations of cycles. Suppose their total length is $L$, with $v$ distinct vertices, $u$ of which occur exactly once. There are $O(m^v)$ labelings for each of finitely many identification patterns. The optical coefficient is $O_{L^p}(m^{-L/2})$. Since each $Y_i$ is binary-valued, any power equals a bounded constant plus a bounded multiple of $Y_i$ (with bounds for fixed powers). For the second power the constant is one. The $u$ singletons must remain. Equation (3) and Hölder's inequality bound the full contribution by order $m^{v-(L+u)/2}$. This exponent is nonpositive, with equality only for singleton and double occurrences. In the equality case only the constant terms at double occurrences can contribute.

Under $\mathsf P$, (3) now completes the singleton set with a family of additional cycles. Each vertex occurs exactly twice in the resulting graph. Evaluate the optical moments by the entry limit above after scaling out $m^{-1/2}$ per unit length. A loop has mean zero and must meet the same loop. Every edge of a simple cycle of length at least three has to be used elsewhere, by centering and independence of the entries indexed by unordered pairs. At each endpoint there is just one other cycle occurrence, so both of its neighbors must be the same as in the original cycle. Hence it is paired with an identical cycle. A tested double edge has a centered limiting coefficient and must also find the identical edge. An added double edge, although uncentered, uses singleton vertices which were already in tested cycles, and therefore must pair with the tested double edge. In particular no added cycle can be left over. Thus entire tested cycles are paired either with another tested copy or individually with their completion from (3). Distinct matched groups are vertex disjoint.

Under $\mathsf Q$ the optical moments are taken on the tested cycles alone, independently of the $Y$ moments. The same argument with centered tested edges forces pairing of tested cycles, with no singletons. For two independent masks sharing $U$, singleton counts must be taken separately for each mask, since the two mask moments factor. In the leading patterns no vertex can occur in both masks. In detail, sum the two bounds $v_i\le (L_i+u_i)/2$ but count labels by the size of the union. Every overlap gives strict inequality. This proves the claimed independence between the two copies.

The limiting contribution of a matched group, including labels, is $v_j$. For a loop it is $b$. For a double edge the centered variance is $a^2+b^2$, also the product expectation of centered with uncentered, and there are asymptotically $m^2/2$ choices. For a simple $j$-cycle the limiting second moment of the scaled trace is
\[
 \operatorname{tr}\begin{pmatrix} b&a\\a&b\end{pmatrix}^j
 =\beta^j+(-d)^j .
\]
Indeed in the squared modulus of the trace, each oriented edge matrix has four entries uncorrelated with each other in the complex covariance inner product, with variances given by this matrix. Independence across edges forces the two index sequences in the traces to agree. The number of choices is $m^{\underline j}/(2j)$. Requiring disjointness across matched groups changes the leading counts by a factor $1+o(1)$. The resulting sum over pairs and singles is exactly the Gaussian moment formula with the stated variances and means. Joint Gaussian moments determine the law. This proves the cycle theorem.


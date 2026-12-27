# 62. Exact gap by a slowly varying displacement

**Proved.** The deterministic part works for any separated anchor set with (61.3), for any finite list of bounded offsets at each anchor. In particular it does not require individual anchors to be close to specified lattice points. The displacement itself can have size of order one even as the gap is taken small. Its small **gradient** controls separation.

## 62.1 The equation

Use $P_K$ for a real radial convolution with smooth Fourier multiplier $\chi(q/K)$ equal to one on $|q|\le K$ and zero beyond $2K$, taking values in $[0,1]$. Use $Y_K$ of the same kind equal to one on $|q|\le 2K$ and vanishing beyond $4K$. Take the cutoffs of Section 34.2 or use any smooth such functions if only power tails are desired. Let $m$ be the number of points per anchor, and $w_{ji}$ their prescribed offsets, $|w_{ji}|\le1$. Seek final points
$$
       X_{ji}=x_j+v(x_j)+w_{ji},\qquad
       \mu=\frac1m\sum_{j,i}\delta_{X_{ji}}.
$$
For the unknown bounded vector field $y$ on space set $v=Y_K*y$. Write
$$
 \begin{split}
 A(v,w)&=\frac1m\sum_{j,i} C(x_j,v(x_j)+w_{ji}),\\
 y&=\mathcal F(y)
   :=P_K*\left(\frac{J}{\nu}+v\,dx-\frac{A(v,w)}{\nu}\right).
 \end{split}                                                    \tag{62.1}
$$
The fixed point has $v=y$ since $Y_K*P_K=P_K$. Thus $J-A$ vanishes on $|q|<K$ in Fourier space, by testing (62.1) against compactly supported smooth frequency tests there. Since $\mu-\nu\,dx=\operatorname{div}(J-A)$ this proves the exact gap, including the value of the mean density. For example the density follows deterministically by smoothing a large volume with a Schwartz approximate average supported inside the gap in frequency. Decoration by disjoint equal balls of volume $f$ gives mean $\phi=m\nu f$ and the same gap. The construction commutes with Euclidean isometries.

Here and below $0<K\le1$ is small with all constants of (61.3) and the geometry fixed. The map exists on the sup norm ball of fixed radius $M$ and is bounded there. Indeed the kernels obey for all fixed $l,N$
$$
      |\nabla^l P_K(x)|+|\nabla^l Y_K(x)|
           \le C_{l,N} K^{d+l}(1+K|x|)^{-N} .                 \tag{62.2}
$$
The same bound holds with $C_N C^l$ in place of $C_{l,N}$ by differentiating the compact symbols times monomials $l$ times in space and integrating by parts a fixed $N$ times in scaled frequency. The polynomial loss in $l$ is absorbed in $C^l$. These estimates hold with bounded shifts of the argument. Kernels with $l=0$ integrate with a uniform bound against any measure of uniformly bounded unit-ball variation, by summing cubes for $N>d$. In particular $\|\mathcal F(0)\|_\infty\le C_0$ uniformly over the offsets. Fix $M>4(C_0+1)$.

## 62.2 Contraction and locality

For an increment $h$ in $y$ put $H=Y_K*h$. In the derivative of $P_K*A$ each segment from $x_j$ contributes
$$
                     H(x_j)P_K(x-x_j)
$$
plus an error bounded by $C_M |H(x_j)| K^{d+1}(1+K|x-x_j|)^{-N}$ per segment. Indeed in $u\int_0^1 P_K(x-x_j-tu)\,dt$ replace the kernel by its value at zero shift and differentiate the remainder using (62.2), with $|u|\le C M+1$. The difference between the leading terms in $D_y\mathcal F$ is
$$
 P_K*(H\,dx-H\,d\mu_0/\nu)
     =-\nu^{-1}P_K*(H\,\operatorname{div}J).
                                                               \tag{62.3}
$$
For each component, integrate by parts, putting one derivative either on $P_K$ or on $H$. Thus (61.3), (62.2), $\|H\|_\infty\le C\|h\|_\infty$ and $\|\nabla H\|_\infty\le CK\|h\|_\infty$ bound the whole derivative by $C_M K\|h\|_\infty$. The Taylor error estimate follows from a second differentiation of the smoothed segments. Choose $K$ small. Iteration stays in the interior of the ball and converges with Lipschitz factor less than $1/2$. The iteration starting at zero uses measurable integrations, so yields a measurable solution. We have
$$
                \|v\|_\infty\le M,\qquad
                \|\nabla v\|_\infty\le C M K<1/4 .              \tag{62.4}
$$

We will use the locality of this solution. Group input and output quantities by unit cubes, using local sup norms and assigning each anchor to its original cube. The derivative estimate just proved has an **absolute** convolution majorant with mass $O_M(K)$ and with moments of every order at fixed $K$. In detail, take $p_K(i)=K^d(1+K|i|)^{-N}$ on the cube indices. For the error term the majorant is $C_M K(p_K*p_K)$, the second factor for $H$. The integration by parts in (62.3) gives this same majorant using a derivative on one of the two factors, and the bounded variation per cube. One may take instead the actual supremum majorants from (62.2), so all moments hold for a single sequence. Take $K$ small enough that the majorant has mass below $1/2$. For cutoffs of Section 34.2 the majorant is also summable with a weight $e^{c\Omega(|i|)}$ for some $c>0$ at fixed $K$, by the integration by parts proof of (36.4) and subadditivity. Decreasing $c$ makes the weighted mass less than one.

The direct derivative in the offsets has a summable majorant of this type without the small factor. Consequently the change of the solution in one cube due to bounded changes of the offsets at distance $\ge R$ is $O_n((1+R)^{-n})$ for every $n$, or $O(e^{-c\Omega(R)})$ with these cutoffs. Indeed iterate the derivative majorant by geometric series, using the moment bound for convolution powers in Section 1.2 or summing the weighted masses. The same locality holds if the entire anchor and current data outside that distance change. Subtract the maps first at common $y$ using their identical local data, which gives a tail of the kernel for the inhomogeneous term, and use contraction for the remaining difference. At a fixed geometry the map and solution have (34.2) in sup norm for arbitrary bounded changes of the offset array. For the map this follows already from (62.2) with the exponential constants and the linear dependence on $v,w$ in a segment, with all bounds also on a fixed neighborhood. Apply Section 34.1 for the solution. Differentiating a fixed finite number of times gives the same locality for parameter derivatives when the local data and their derivatives agree. In fact an equation for the derivative difference has the original contracting coefficient, with the differences of lower derivatives and local coefficient differences as inhomogeneous terms. Each differentiated segment uses a summable majorant, giving the assertion by induction.

## 62.3 Geometry for the waves

At each anchor use a frame $O_j$ from Section 61.2 and $m=4d$ offsets
$$
 w_{j,i,\pm,\pm}=\zeta_j+
                       (\pm\sqrt a\ \pm a b_j) O_j e_i ,
       \quad 1\le b_j\le2,\quad 1\le i\le d.                    \tag{62.5}
$$
The independent jitters $\zeta_j$ have, in the $O_j$ frame, products of the densities in Section 34.2 supported in a ball of radius $\delta$, by using small intervals. Take $\delta$ small compared with $\sigma$, and $a>0$ sufficiently small. By (62.4) distinct clusters have separation at least $\sigma/2$. Each pair has exact separation $2ab_j$. Distinct pairs in a cluster have separation at least $c\sqrt a$. Use balls of radius $r=\rho a$ for sufficiently small fixed $\rho>0$. All balls are disjoint. The choices of $b$ will use (28.8) with the winner rule in Section 63, or can simply use iid continuous variables for the point-process result. The values at distinct anchors are almost surely different by independent continuous $\xi_j$ in (28.8), conditional on everything but these variables. A period would have to carry a recognizable short pair to another with the same length and repeat indefinitely, impossible since that length occurs in only a finite cluster. This proves absence of periods with probability one, including nondeterministically chosen candidate periods.

Under bounded variation of $b$ with speed at most one, the forcing in the differentiated fixed point equation has norm $O(Ka)$, even $O(Ka^2)$. For the latter, the segment derivatives for opposite partner variations $\pm a O_j e_i$ are evaluated at arguments at distance $2ab_j$. The second derivative of the smoothed segment has majorant $C_M K^{d+1}(1+K|x-x_j|)^{-N}$ by (62.2). Thus the assertion follows by summing then using contraction. In particular the pair and velocity estimates (29.7) hold with axes $O_j e_i$ and error parameter $O(K)$.

## 62.4 Fixing clusters at the ends

In the spatial estimate (34.1) we fix actual positions near two cubes. Here are details because a large common displacement need not stay within the original cube. Take $\mathcal J$ to contain **all** anchors within $2M+20+4\sqrt d$ of either cube. Its cardinality is at most a fixed $J_0$ by packing, and the selection uses just the anchors. Define $v^0$ by (62.1) with every offset zero, for the given $J,\mu_0$. For the real offsets (62.5),
$$
                 \|v-v^0\|_\infty\le C(\delta+\sqrt a)
$$
by the uniform offset derivative. The constant is independent of sufficiently small $K$. Choose a fixed $r_0<\min(1/10,\sigma/100)$ and take $\delta,\sqrt a$ small enough that $\|v-v^0\|_\infty+\delta<r_0/4$.

Use the actual midpoint displacements $d_j=v(x_j)+\zeta_j$, $j\in\mathcal J$, as variables in the balls $|d_j-v^0(x_j)|\le r_0$. In (62.1) substitute $d_j$ for $v(x_j)+\zeta_j$ only in the corresponding segments. This changes the bound at zero by at most $C_M J_0 K^d$ and the derivative majorant mass by at most $C_M J_0 K^d$, by the kernel supremum bound and summable $Y_K$. It remains a contraction with the derivative and locality estimates above. Write $v^{\mathcal J}$ for its solution. Throughout this enlarged domain
$$
 \|v^{\mathcal J}-v^0\|_\infty
       \le C(\delta+\sqrt a)+ C_M J_0 K^d,\qquad
 \|\partial_{d_\mathcal J} v^{\mathcal J}\|_\infty\le C_M J_0 K^d .
                                                               \tag{62.6}
$$
We may require the first bound below $r_0/4$ and the second below $1/4$. All choices can be made by taking $\delta$ small, then $K$ small and later $a$ small. In particular all centers stay separated with the stated bounds, by comparing to $x_j+v^0(x_j)$. The exact gap follows from the modified (62.1). With $b_\mathcal J$ fixed, varying $b$ elsewhere gives the same velocity estimates off $\mathcal J$ and exactly zero velocities on it.

Recover the jitters by $\zeta_j=d_j-v^{\mathcal J}(x_j)$. This is injective with positive Jacobian $\det(1-\partial_{d_\mathcal J}v^{\mathcal J}|_{\mathcal J})$ by (62.6) and convexity of the domains. Every actual jitter in support arises by solving the original equation, and substitution verifies the inverse by uniqueness. The density vanishes near the boundary of the integration domain by (62.6) and $\delta<r_0/4$. The bounds (34.2) hold in these variables and in the common change of $b$ off $\mathcal J$, by the same contraction argument. The densities and Jacobian therefore have these bounds as well. The domains use only the anchor geometry and flow, independent of every hierarchy variable. This completes the replacement for Section 35.

**Numerical.** The [finite-torus test](../data/check_isotropic.txt) uses the longitudinal current $-iq\widehat{\mu_0}(q)/|q|^2$ at the nonzero retained modes in place of the segment current of Section 61, and sets its constant mode to zero. Both have the required divergence there. It tests the derivative with and without three fixed clusters, the displacement Jacobian, the gradient, sampling and the low-mode residual. It does not test a continuum of modes. Bounded local variation of the infinite-volume current is proved by (61.3).

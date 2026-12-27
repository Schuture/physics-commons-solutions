# The separate product Anosov example in §3.6

This appendix concerns an alternative norm on a torus. It supplies the compact-operator argument for the volume penalty. There are no billiard singularities or varying thermodynamic weights here.

Let $m=d-1\ge2$, $\phi=(1+\sqrt5)/2$, $\lambda=\phi^2$ and
$$
 A=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad T=A^{\times m}.
$$
In each factor the orthonormal stable and unstable axes are $(1,-\phi)/\sqrt{1+\phi^2}$ and $(\phi,1)/\sqrt{1+\phi^2}$. Write $\pi(s,u)$ for the projection of these coordinates to $\mathbb T^{2m}$. For $b=\lambda^n$ and $U f=f\circ T^{-1}$,
$$
 U^n f(\pi(s,u))=f(\pi(bs,b^{-1}u)).
$$

## The norm

Fix $0<\delta<1/4$, $C_P\ge\max(8\omega_{m-1},m\omega_m)$, $p>1$, $0<\beta<\alpha\le1$ and $0<\gamma<1/p$ and $\varepsilon_0>0$. Take all flat leaves with parameters $(D,u)$ where $D$ is open in an arbitrary radius-$\delta$ stable ball and $\operatorname{Per}(D)\le C_P\delta^{m-1}$. Write $I_{D,u}(f,\psi)=\int_D f(\pi(s,u))\psi(s)\,ds$. Use the completion of $C^1$ for the sum of the two seminorms
$$
 \|f\|_s=\sup |D|^{-1/p}|I_{D,u}(f,\psi)|,\qquad
 \|f\|_u=\sup \varepsilon^{-\gamma}
       |I_{D_1,u_1}(f,\psi)-I_{D_2,u_2}(f,\psi)|.
$$
The stable supremum uses nonempty $D$ and $\|\psi\|_{C^\beta}\le1$. The transverse supremum uses a common test of $C^\alpha$ norm at most one,
$|u_1-u_2|+\delta^{1-m}|D_1\triangle D_2|\le\varepsilon\le\varepsilon_0$, $\varepsilon>0$. Empty sets are allowed with integral zero in this second comparison. Tests can be taken on $\mathbb R^m$ by Hölder extension. The stable tests separate continuous functions, and both norms are finite there for $C^1$ inputs by the derivative bound in $u$ and the measure of the symmetric difference.

## Upper bound

For one or two such domains put $E_i=bD_i$. Intersect with a grid of open cubes of side $\delta/\sqrt m$, ignoring their null faces. At most $C b^m$ cubes are needed. The sum of the perimeters after intersection, in units of $\delta^{m-1}$, is at most $C b^m$. Indeed the old perimeters scale by $b^{m-1}$, and each cube introduces at most its surface area per set. The summed inequality follows, for instance, by multiplying smooth approximations of the old indicators by cube indicators and summing their derivative integrals over disjoint interiors as in (5.6).

Inside each cube bisect the **sum** of the two perimeter measures at each stage, using the argument of Lemma 5.1 of the solution. The combined normalized perimeter costs at most half the old sum plus $2\omega_{m-1}$ per child. Our threshold therefore gives at most $C b^m$ paired pieces in total, each admissible, with all cuts common. Denote the pieces by $E_{ij}$, including empty ones. These are cuts of the domains in the cover, so no injectivity of a long projected leaf is needed.

For a single domain, changing variables and using Hölder gives
$$
 b^{-m}|D|^{-1/p}\sum_j |E_j|^{1/p}
 \le b^{-m}|D|^{-1/p}(C b^m)^{1-1/p}(b^m|D|)^{1/p}\le C.
$$
The pulled-back test $\psi(\cdot/b)$ has norm at most one. Thus $\|U^n f\|_s\le C\|f\|_s$. For a pair, set
$\varepsilon_j=b^{-1}|u_1-u_2|+\delta^{1-m}|E_{1j}\triangle E_{2j}|$.
Then $\sum_j\varepsilon_j\le C b^m\varepsilon$ by the common partition. The local difference costs at most $C\varepsilon_j^\gamma(\|f\|_s+\|f\|_u)$, using the stable bound with a fixed $\varepsilon_0^{-\gamma}$ if $\varepsilon_j>\varepsilon_0$ and zero if $\varepsilon_j=0$. Concavity gives $b^{-m}\sum_j\varepsilon_j^\gamma\le C\varepsilon^\gamma$. Thus $\sup_n\|U^n\|<\infty$ in the combined norm. Since $U1=1$, the spectral radius is one.

## Lower bound modulo compact operators

Fix $n\ge1$ first. For arbitrarily large $M=L^m\ge b^{2m}$ choose $M$ centers on the regular $L$-by-$\cdots$-by-$L$ grid of an interior cube in $B_\delta(0)$ with side comparable to $\delta$. For $r=\delta M^{-1/(m-1)}$ the balls of radius $r$ about the centers are disjoint inside $B_\delta$ for large $M$. Denote their union by $D_M$ and its volume by $V_M$. As in §3.6 the perimeter is exactly $m\omega_m\delta^{m-1}$ and $V_M=\omega_m\delta^m M^{-1/(m-1)}$.

Use a rectangle $R=B_{b\delta}(0)\times B_\eta(0)$ in $(s,u)$ coordinates, where $\eta=(20 b\delta)^{-1}$. In a nonzero integer lattice factor $(P,Q)$ the product of the two coordinate magnitudes obeys
$$
 |s_i u_i|=\frac{\phi|P^2-PQ-Q^2|}{1+\phi^2}\ge1/\sqrt5 .
$$
Indeed the quadratic form has no nonzero integer zero because its two slopes are irrational. Two points in $R$ cannot differ by a nonzero lattice vector. Also a fixed stable ball $B_\delta(s_0)\times\{u_0\}$ can meet at most one lattice translate of $R$. Otherwise the difference of the translations would have each stable coordinate bounded by $2b\delta+2\delta\le3b\delta$ and each unstable coordinate bounded by $2\eta$, whose product is at most $3/10<1/\sqrt5$.

Let $f_M$ be the smooth function induced from
$$
 h_M\chi_M(s)\rho_\eta(u),\qquad h_M=V_M^{-1+1/p},
$$
compactly supported in $R$ and zero off its projection. Use cutoffs in $[0,1]$ with $\chi_M$ supported in $bD_M$ and equal to one on each concentric half-radius ball, $\rho_\eta(0)=1$, $|\nabla\rho_\eta|\le C/\eta$. A stable radius-$\delta$ ball meets at most $C(1+M^{1/m}/b)^m\le C M/b^m$ of the dilated grid balls, by spacing and $br\le\delta$. Consequently the support has volume at most $C V_M$ on every such flat test ball. The bound includes wrapping by the preceding lattice calculation. We obtain
$$
 \|f_M\|_s\le h_M(C V_M)^{1-1/p}\le C,\qquad
 \|f_M\|_u\le C\big(\eta^{-1}\varepsilon_0^{1-\gamma} V_M^{1/p}
                   +\delta^{(m-1)\gamma} V_M^{1/p-\gamma}\big)\to0 .
$$
For the transverse inequality integrate the $u$ derivative on the common part along the segment from $u_1$ to $u_2$, using the same support estimate at every intermediate $u$. The domain error is at most $C h_M\min(\delta^{m-1}\varepsilon,V_M)$ before division by $\varepsilon^\gamma$. The stable constant is independent of $n$, and the transverse limit is for fixed $n$.

The stable functional $F_M(g)=V_M^{-1/p}I_{D_M,0}(g,1)$ has norm at most one and satisfies $F_M(U^n f_M)\ge2^{-m}$ by the half-radius balls, whereas for **fixed** $M_0$, $|F_M(U^n f_{M_0})|\le V_M^{1-1/p}\|f_{M_0}\|_\infty\to0$. For any compact operator $K$ choose a subsequence with $K f_M$ Cauchy, discarding an initial segment to keep $\|f_M\|\le C+1$. Take $M_0$ far along it and then $M$ sufficiently farther that the cross evaluation and $\|K f_M-K f_{M_0}\|$ are each below $2^{-m}/4$. Testing $(U^n-K)(f_M-f_{M_0})$ on $F_M$ gives
$$
 \|U^n-K\|\ge \frac{2^{-m-1}}{2(C+1)}.
$$
This is uniform in $n$. The spectral radius formula in the quotient by compact operators yields $r_{\rm ess}(U)=r(U)=1$. The argument uses separated pairs. Convergence to zero in a weaker norm by itself would not imply $K f_M\to0$ in the strong norm. This example is independent of the billiard result and uses the volume penalty absent from (5.1).

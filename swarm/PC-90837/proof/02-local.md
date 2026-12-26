# II. Local expansion and the spin-wave Hessian

**Proved.** The estimates below are uniform in the number of strands and both periods. In this section \(c,C>0\) may change from line to line. They do not depend on the spin. All the expansions in \(\tau\) are at sufficiently small fixed \(|\tau|\), independent of \(S\).

## II.1 A linked expansion with uniform strand counting

Let \(R_x\) have trace one and trace norm bounded by a fixed \(B\ge1\). For one time slice write
\[
 T_n(R)=\operatorname{Tr}(G\bigotimes_x R_x^{\otimes n}).
\]
There is a logarithm zero at \(\tau=0\). The order-\(r\) coefficient of \(n^{-1}\log T_n\), \(r\ge1\), is a sum over connected spatial intervals of at most \(r\) bonds (including intervals closing around the circumference). The sum of supremum norms of terms containing a fixed site is at most \(C_B^r\). Each can be written
\[
 a_{r,0}+n^{-1}a_{r,1}+n^{-2}a_{r,2,n},                      \tag{II.1}
\]
with these same bounds after increasing \(C_B\). The terms are polynomials in the \(R\)'s. Any fixed finite number of derivatives on a smaller domain of trace-one matrices obeys the same type of bound. Intervals too short to detect a period have precisely the infinite-line formula. Terms can be assigned equally to the sites they contain. In particular the first-order term in \(-n^{-1}\log T_n\) is \(\tau\sum_x\operatorname{tr}(R_x R_{x+1})\).

Here are details of the expansion and the estimates. Edges in the following paragraph join individual strands. Expand the unrestricted exponential in ordered words, each letter carrying \(-\tau/n\). A word decomposes into connected components under sharing strand endpoints. Disjoint components commute and the expectation factorizes. The interleaving count cancels the multinomial part of the factorial. This is the gas of nonempty connected ordered words with activities
\[
 z(W)=(-\tau/n)^r\operatorname{Tr}\big(P_{e_1}\cdots P_{e_r}
                  \bigotimes_{\text{used strands }u}R_{x(u)}\big)/r!
\]
and exclusion at any common strand. Let \(|W|=r\). At a prescribed strand the order-\(r\) sum of \(|z(W)|e^{2r}\) is at most
\[
 \frac{(|\tau|B^2 e^2)^r}{r!}\ r^{r-1}4^r .
\]
Indeed choose a rooted labelled tree on the letters, the root touching the strand and each child touching its parent. There are at most \(2n\) root choices and \(4n\) at each child. The tree count follows for instance by repeatedly removing the least leaf and recording its neighbor, giving a word of length \(r-2\), and choosing the root (\(r=1\) is immediate).

For clarity, the connected logarithm bound used here and later has the following elementary proof. For labels with symmetric incompatibility, including self-incompatibility, expand the product of the factors \(1-1_{\rm incompatible}\) over a labelled list. Partition graphs into connected components. The exponential formula (expand the exponential and count partitions) gives the logarithm as the connected-graph sum with coefficient \(1/k!\) on lists of length \(k\). The absolute value of the alternating sum over connected spanning subgraphs of an incompatibility graph is at most its number of spanning trees. With a fixed strict edge order, group graphs by the greedy minimum spanning tree. Those giving a given tree consist of its edges plus an arbitrary subset of the other edges later than all tree edges on their path. Their alternating sum has modulus at most one. For nonnegative majorants \(z_a^+\), if
\[
 \sum_{b\not\sim a}z_b^+ e^{h_b}\le h_a ,
 \tag{II.2}
\]
the tree sum with root fixed at \(a\), root weight included and the other \(k-1\) labels divided by \((k-1)!\), is at most \(z_a^+e^{h_a}\). This follows by induction on height, as the unordered children give the exponential of their sum. These convergent series prove the logarithm identity by absolute convergence from zero, with a small spare margin when required. For the strand words take \(h_W=r\), use the site bound with \(|\tau|\) small, and count at most \(2r\) possible common strands. Rooting at a word containing a specified strand bounds every connected contribution there. The resulting estimates, with absolute coefficients at a fixed positive radius, give \(C_B^r\) after summing over \(n\) possible root strands at a spatial site and dividing by \(n\).

To obtain (II.1), collect the coefficient at a fixed spatial support before the norm is taken. A connected list with \(r\) letters uses at most \(r+1\) strands. For any fixed equality pattern of the strand labels, the number of realizations is a product of falling factorials of \(n\) of total degree at most \(r+1\). The trace for this pattern is independent of \(n\). Thus the coefficient is exactly a polynomial \(p(1/n)\) of degree at most \(r+1\). This assertion includes small \(n\) because the corresponding falling factorials then vanish.

We give the uniform interpolation detail to avoid estimating highly cancelled coefficients separately. For degree at most \(d=r+1\), on \([0,1]\) interpolate at the \(d+1\) equally spaced nodes. The product denominators in the Lagrange formula have magnitude \(d^{-d}j!(d-j)!\). Differentiating one or two factors and bounding all remaining factors by one gives \(\|p^{(k)}\|_\infty\le C_0^d\|p\|_\infty\) for \(k=1,2\) and an absolute \(C_0\). On \([0,1/N]\) use an extra factor \(N^k\). Take \(N=\lceil4C_0^d\rceil\). The points \(1/n,\ n\ge N\), and zero have spacing at most \(N^{-2}\), so the supremum on this interval is at most twice the bound on those points. Taylor with remainder now proves (II.1) there with an exponential cost. At \(n<N\), use the original bound and \(n^2\le N^2\) for the remainder. The argument also works for arrays with norm the sum of absolute suprema over the support list, by the same interpolation or by norm-one linear functionals. Differentiation in the \(R\)'s follows by Cauchy estimates with a larger fixed \(B\). This proves the expansion.

## II.2 Properties in spin variables

Initially take \(V=0\). Choose logarithms of the vertical trace and the plaquette factors near alignment by continuation from the positive trace and unit phase. At a bad vertical edge use the bounded angle variables of I.3. Only the real part of the logarithm of a scalar is needed away from the alignment charts. At all points the exponential of the sum is prescribed by (I.4). Subtract per-site constants equal to the values at a perfectly aligned input with the bulk coefficients. Period discrepancies of the logarithm are bounded by \(Cn e^{-c\ell}\) per site and can be kept separately. This convention also applies to derivatives on the regular charts.

The negative logarithm divided by \(b_*=n/4\) has a leading term \(A_0\), an order \(b_*^{-1}\) term, and an \(O(b_*^{-2})\) remainder. Apart from the bad-angle variables this is an expansion of the integrand, before integration. It follows directly from (II.1), \(b_i^n\), and \(F_i^{S s_x}\). The last factor uses its stated integer exponent, with the chosen argument on each plaquette. On aligned charts the terms are analytic in the spins, with exponential sums over their spatial range and with time extent one. This holds in a fixed complex neighborhood of any constant real field. On a chart containing finitely many consecutive small edges one can use local frames separately at each vertical link and plaquette, since the normalized \(R\)'s on good edges are frame independent. In particular the constants in the analytic estimates do not grow with the distance to the anchor except for the displayed summable range bounds.

At \(V=0\), a simultaneous proper rotation has no effect. Spin inversion conjugates the weight, as does reversal of the time axis. Translation by one spatial site acts by inversion on the spin arguments, and reflection through a site is an exact symmetry. For the plaquette prescription the last assertion follows because reflection reverses orientation and interchanges the two parities of the base. For the other factors it follows from the antiunitary on the spinors, the real swap matrices and self-adjointness of \(G\). These identities hold on the regular branches of the logarithms and for the exponentials globally, transporting \(\zeta\) to \(\bar\zeta\) where necessary. Thus the real part has period one and the imaginary part changes sign under a unit spatial translation on the regular branches. These observations concern the representations on real spin arguments.

Here and below let \(r_e=|q_y-q_x|\) for an edge \(e=xy\) in spacetime, distinguishing it from the overlap \(r_i\) in I.3. The leading action before a deformation has the real lower bound, up to the indicated period tails,
\[
 \Re A_0\ \ge\ c_1\sum_{e\parallel t}r_e^2+
                    c_2\tau\sum_{e\parallel x}r_e^2.         \tag{II.3}
\]
The same estimate with decreased constants holds for the full action divided by \(b_*\) at large spin. Indeed a good vertical link has \(-4\log r_i=-2\log(1-r_e^2/4)\ge r_e^2/2\), while a bad one has \(-4\log|b_i|\ge4\log(20/13)\). The plaquette phases have unit modulus. At equal adjacent times the first-order swap trace is \(r_{x,x+1}^2/4\), using antipodal parity. Perturbing the two top spins changes its real part in modulus by at most \(C(r_{x,x+1}v+v^2)\), where \(v\) is the sum of the two vertical chord lengths. To see this near alignment, the derivative in a vertical tilt at equal times vanishes at coincident spatial spins by the rotation stabilizer. Bounded second derivatives then give the estimate by the mean value formula. For large spatial separation and small \(v\) use the bounded first derivative. For \(v\) bounded below use boundedness, including at bad links. Absorb half the positive horizontal square and pay \(C v^2\). At order \(r\ge2\) the aligned value has already been removed. The first derivative there vanishes by rotation invariance. Each term is bounded by \(C^r\) times the sum of squared chords on its connected footprint, by Taylor in a common small chart, or by boundedness if one spin is far from the first. In the latter case the path inequality \(|q_y-q_x|^2\le d\sum_{\rm path}r_e^2\) with at most \(d=O(r+1)\) edges suffices. Polynomial factors in \(r\) are absorbed by increasing \(C\). Summing gives a cost \(C\tau^2\) times the Dirichlet sum. This proves (II.3) at sufficiently small \(\tau>0\). The proof bounds negative parts by individual local sums, a fact used for restricting the estimate to subregions.

## II.3 Exact leading Hessian

Work on tangent fields at the north pole, with real components \(u=(u_1,u_2)\). Let \(J_0(u_1,u_2)=(-u_2,u_1)\), let \(s\) mean multiplication by \(s_x\), and set \(T_\pm f(x,t)=f(x,t\pm1)\). For spatial and temporal momenta \(k,\omega\), put
\[
 c=2\cos k,\quad d^2=4-c^2,\quad
 A=\frac{c\,\sinh(d\tau)/d}{\cosh(d\tau)+2\sinh(d\tau)/d},\qquad
 B=\frac{1}{\cosh(d\tau)+2\sinh(d\tau)/d}.
\]
Use the removable values at \(d=0\). The Hessian of \(A_0\) is \(D+iJ\), where
\[
 D(k,\omega)=2(1-A-B\cos\omega),\qquad
 J=J_0 P,\quad P=s B(T_- -T_+).                              \tag{II.4}
\]
The real symmetric operator \(J\) has \(J^2=4B^2\sin^2\omega\). The spatial multiplier \(A\) changes sign under the shift \(k\mapsto k+\pi\), and \(B\) is unchanged. In this computation the action is the sum on the torus, so locally chosen plaquette logarithms can be replaced by the alternating vertical logarithms near a constant spin.

We justify (II.4) without a spin-wave approximation hypothesis. Use the even-site spinor \((1,z)/\sqrt{1+|z|^2}\), \(z=(u_1+i u_2)/2\) to first order, and its time reverse on the odd sites. A local basis is the reference spinor at zero followed by its orthogonal partner, taking the time reverse of both on the odd sublattice. In the corresponding occupation basis the coherent-state parameters to first order are \(z\) and \(\bar z\), respectively. Denote them by \(z_x^s\) in this paragraph, where the superscript denotes this choice, not an exponent.

For fixed circumference and fixed order in \(\tau\), evaluate the Taylor coefficients through degree two in the transverse spins scaled by \(n^{-1/2}\). Only finitely many occupation numbers occur. With \(a_x,a_x^\dagger\) the lowering and raising matrices having entries \(\sqrt r,\sqrt{r+1}\), the generator \((H_\ell+\ell S^2)/S\) tends on these columns to
\[
 Q=2\sum_x a_x^\dagger a_x-
      \sum_x (a_x a_{x+1}+a_x^\dagger a_{x+1}^\dagger).
\]
In fact the longitudinal bond divided by \(S\), including its shift, is \(r_x+r_{x+1}-r_xr_{x+1}/S\). Each pair creation or annihilation coefficient has the indicated negative sign from the odd-site partner and converges by the matrix elements in I.1. Each application changes the total occupation by at most two. The normalized coherent components at the scaled argument tend coefficientwise to \(\exp(-|z_x^s|^2/2)(z_x^s)^r/\sqrt{r!}\). The same coefficientwise limit holds for logarithms at zero time and zero field, since the constant there is one.

For independent unnormalized coherent bra and ket variables \(y,z\), the limiting kernel \(K\) satisfies
\[
 \partial_\tau K=\left[-2y\cdot\partial_y+
       (y^T C y+\partial_y^T C\partial_y)/2\right]K,\quad
 K|_{\tau=0}=e^{y^T z},
\]
where \(C\) is the spatial adjacency. Inserting
\(K=K_{00}\exp[(y^T A y+z^T A z)/2+y^T B z]\)
gives \(A'=C-4A+ACA=BCB,\ B'=-2B+ACB\), with \(A(0)=0,\ B(0)=1\), and a field-independent scalar derivative. The symbols above solve these equations, verified by differentiation. The differential equation determines the formal coefficients uniquely. Put \(y=\overline{z^s(t+1)}\), \(z=z^s(t)\) and include the normalization at both ends. Since \(A\) couples opposite parities and \(B\) equal parities, the sum of the two \(A\) terms is real over the time circle. The real part of the \(B\) term is the ordinary scalar product of successive transverse fields divided by four with multiplier \(B\). Its imaginary part is \(-\langle u(t+1),s B J_0u(t)\rangle/4\). Taking the negative logarithm and undoing the factor \(b_*/n=1/4\) gives (II.4). This identifies the coefficients of the leading Hessian at each power of \(\tau\). The analytic bounds in II.1 and the explicit analytic formulas near zero time prove equality on a fixed interval independent of circumferences. Equivalently the bulk coefficients periodize to the Hessian if coincident indices in sufficiently long walks are kept in the finite-volume formula. All differences involving orders detecting a period have an exponential bound as above.

## II.4 A real quadratic form obtained by a complex change of variables

Let \(D'=D(k+\pi,\omega)\), \(m^2=4B^2\sin^2\omega\) and set
\[
 W=\frac{2}{D+D'+\sqrt{(D+D')^2+4m^2}},\qquad
 K_\tau=D+m^2W(2-WD').                                      \tag{II.5}
\]
All of these are analytic on a fixed strip about the real momentum torus for fixed small \(\tau>0\). Indeed \(\cosh(d\tau)-1+(2-c)\sinh(d\tau)/d+1-\cos\omega\) is nonnegative and vanishes only at the origin. After multiplication by \(2B\) it is \(D\), so \(D+D'\) has a strictly positive minimum. The positive square root continues on a strip. These analytic periodic symbols have exponentially decreasing Fourier coefficients by shifting each contour a fixed small distance. The bounds apply uniformly on a compact positive time interval inside the region of validity of II.1.

The multiplier \(W\) commutes with \(P,J\) and satisfies
\[
 (D+D')W+m^2 W^2=1,\qquad 0\le DW\le1,\qquad
 \|WP\|=\|WJ\|<1.
\]
With the transpose of the complex linear change, direct multiplication using \(DJ=JD'\) gives
\[
 (1-iWJ)^T(D+iJ)(1-iWJ)=K_\tau\,1_{\mathbb R^2}.              \tag{II.6}
\]
The right side is scalar in the tangent coordinates. It is strictly positive except at zero, with
\[
 K_\tau=2\tau k^2+\frac{1}{2\tau}\omega^2+O((|k|+|\omega|)^4).
                                                                    \tag{II.7}
\]
Indeed \(D=2\tau k^2+(1+2\tau)^{-1}\omega^2+O(|(k,\omega)|^4)\), \(D'(0)=8\tau/(1+2\tau)\), \(B(0)=1/(1+2\tau)\). Hence (II.7) follows from (II.5). Compactness and (II.7) give two-sided comparability to the ordinary lattice Laplacian, with constants allowed to depend on \(\tau\). Formula (II.6) concerns the exact leading Hessian only.

# Higher products for the principal example

**Proved.** For the distribution in result.json and a fixed sufficiently small positive kick, the normalized temporal fluctuations of a physical spin correlation about its nonzero plateau have a Gaussian limit. The leading entanglement law holds for all Rényi orders from one to infinity. The step from two-factor to general fixed-degree phase separation uses a rank test for a matrix of derivatives at the two ends of an interval. Its leading coefficient satisfies a tensor product rule under joins. This appendix uses [PATHS](PATHS.md) and the finite arguments in [PROFILES](PROFILES.md). It does not need the degree-two gradient bound of PATHS §§3–5, though it reuses the path identity, the partition estimates and the two disk estimates there.

## 1. Statement — **proved**

Adopt the assumptions, notation and two convergence modes of the **leading laws** in PATHS §1. Thus convergence at arbitrary observation lengths \(N\) is in probability over disorder, and it is almost sure on the specified subsequence. Write \(d_s=2^{n_s}\), \(s=(\log\log N)^\delta\) and \(D(l)=C_{Z_0}(l)-{\cal M}_0\). In these modes the following hold.

* The empirical time law of \(\sqrt{d_s/\kappa_{Z_0}}\,D(l)\), \(0\le l<N\), tends weakly and in every fixed moment to the standard real normal law. This is for repeated powers of the same period in a fixed sample.
* The position estimate (PA5) holds with \(K_{0j}(l)\) in place of \(\mathbb E_l K_{0j}(l)\) and convergence in time probability. In particular the supremum over sites there is taken **before** testing the fraction of deviating times.
* The supremum in (PA6) can be extended to \(1\le q\le\infty\) with the same rates (PA22), including for the joint distributional limit. As in (PA6) the input is any fixed periodic pure product.

We will prove the following sufficient spacing estimate. For every fixed integer \(b\ge1\), list all products of \(b\) eigenvalues of the free step on \(B_s\), indexed by **multisets** of \(b\) levels. In the above modes,
\[
        -\log\min_{\text{different multisets}}|z_{i_1}\cdots z_{i_b}
                            -z_{j_1}\cdots z_{j_b}|
                                 =o(\log N).                        \tag{JT1}
\]
Allowing repetitions matters. No estimate uniform in \(b\) is used. The exponent \(b\) here is unrelated to the subsequence exponent of PATHS.

## 2. A rank test using the two ends — **proved**

Fix \(b\), put \(M=2b\), and take \(n_0\ge3\) with \(2^{n_0}>M\). Write \(a=1/\delta>1\) and retain \(k,\chi\) of MASS. Choose \(1<r<a\). For integer \(t\) we work in the window \([-e^{1.1t},e^{1.1t}]\). Use
\[
 c_2=.7,\quad c_3=.76,\quad c_4=.82,\quad c_5=.88,
 \qquad H=H_{c_2t},\qquad P=\lceil\exp(C_*t^r)\rceil,
\]
with \(C_*\) a sufficiently large fixed constant. All constants can depend on \(b,g,\lambda,\delta\). For a length \(n\ge n_0\) and simple levels, form the real matrix
\[
          R_{p,\nu}=\partial^\nu B(p),\qquad
         B(p)=\partial_{h_1}\partial_{h_n}\phi_p,\qquad
                         0\le \nu_j\le P .                          \tag{JT2}
\]
Here \(z_p=e^{-i\phi_p}\), sites in each interval are numbered from its left end, and the \(2n-1\) variables are the physical fields and Ising angles. A multiindex runs through all such integer choices. This finite list of derivatives is also called a jet. The cost is at most \(L\) if on **each** subset of \(1\le l\le M\) distinct rows the least singular value, meaning the minimum norm of a linear combination with coefficients of Euclidean norm one, is at least \(e^{-L}\). Real coefficients suffice by reality. We will show that almost surely eventually every such interval in the window with internal \(Y_e<H\) has cost at most
\[
                            \exp((c_4t)^a).                         \tag{JT3}
\]

### 2.1. Witness for full row rank on small subsets

At any fixed \(n\ge n_0\) there are real angles with gap at least \(\exp[-\exp(C_g n)]\) and cost at most \(\exp(C_g n)\) provided \(P\ge\exp(C_g n)\), enlarging the constant as needed. It is useful that the witness can have a disconnected final bond.

Take the witness on the first \(n-1\) sites from MOTION §3.1, also imposing the two endpoint tests and the mixed derivative test of PATHS §4.1. To check simultaneous choice, at each append choose the new field avoiding the comparisons of **types** in MOTION §3.1 with \(\Delta=\min(\eta/2,c_g16^{-m})\) for old length \(m\) and common lower bound \(\eta\). This already gives product level separation. The repeated types split at first order by (N10) with derivative differences at least \(c'_g\eta\). Taking the joining angle \(c''_g\Delta^6\) as in PATHS §4.1 satisfies those Taylor bounds too. Each added bond has \(|\sin(2J)|\ge c'''_g\Delta^6\). Thus one obtains a common lower bound \(\eta=\exp[-\exp(C_g n)]\) for these bond sines, the old ordered-transition separation from each other and 1, and the differences of the old left and right endpoint velocities.

Write \(D=2^{n-1}\), denote old eigenvalues by \(z_i\), and the matrix of \(Z_{n-1}\) in their eigenbasis by \(Q\). By the finite commutator and odd-cycle proof in PROFILES §3.1, at threshold \(\gamma=\exp[-\exp(C'_g n)]\) the doubled graph with vertices \(i\pm\) and edges \(i+,j-\) when \(i\ne j,\ |Q_{ij}|\ge\gamma\) is connected. Its hypotheses are exactly the old endpoint separations, bond sines, \(D\ge4\), and \(\sin(2g)\ne0\). In brief, the old graph is connected at a larger threshold \(\mu\) by peeling a commuting projection one site at a time. A bipartition at \(\mu\eta/(4D)\) contradicts separation of the two outer diagonal entries along a length-two path of the first graph, by \(Q^2=1\). The lifted graph is therefore connected.

Append the last spin at zero joining angle \(J\). Choose its field \(h\in[.3,.45]\) giving the same type of product level gap as in PATHS §4.1. Let \(v=e^{2iw(h)}\), \(\cos w=\cos g\cos h\). For any unit real vector \(d\) supported on at most \(M\) product labels, consider
\[
        f(v)=\left.\sum_{i,\sigma} d_{i\sigma}
                        \partial_J^2\phi_{i\sigma}\right|_{J=0}.
\]
The rational formula (O9) in PROFILES §3.2 applies by linearity for arbitrary \(d\). For \(i\ne j\) the only term with pole at \(r_{ij}=z_i/z_j\) is
\[
     i_{\rm im}\,(d_{i+}-d_{j-})\,|Q_{ij}|^2
           \,\frac{-4v\sin^2 g}{(v-1)^2}\,\frac{v+r_{ij}}{v-r_{ij}}.
\]
The other possible pole besides the distinct ratios is at 1, of order at most three. Here \(i_{\rm im}^2=-1\). Since \(M<2D\), there is a zero entry of \(d\), and a nonzero entry has modulus at least \(1/\sqrt{2D}\). A path of length at most \(2D-1\) gives an edge of the doubled graph with difference at least \((2D)^{-3/2}\).

Now differentiate in the **first** old field \(h_1\), keeping \(v\) fixed, and then in \(v\). The old coefficients and ratios vary differentiably by simple spectrum. The pole just identified becomes a pole of order three with coefficient of modulus
\[
         4\,|d_{i+}-d_{j-}|\, |Q_{ij}|^2
          \left|\frac{-4r_{ij}\sin^2g}{(r_{ij}-1)^2}\right|
                         |\partial_{h_1}r_{ij}| .
\]
Indeed the residue of the original term includes \(2r_{ij}\). Differentiation of the pole location supplies the double pole and the last derivative supplies the factor two. The speed of \(r_{ij}\) is the difference of the old left endpoint velocities, at least \(\eta\). This is why the left endpoint condition was imposed. Thus
\[
       W(v)=(v-1)^5\prod_{i\ne j}(v-r_{ij})^3\,
                              \partial_v\partial_{h_1} f(v)         \tag{JT4}
\]
is polynomial of degree at most \(m=5+3D(D-1)\), with modulus at the chosen ratio at least \(\exp[-\exp(C''_g n)]\). This follows by multiplying the triple coefficient by the remaining separated factors. There is no pole at infinity before clearing, by the rational formula. The differentiation of the moduli of matrix elements uses only real \(h_1\); it does not depend on \(v\).

Let \(v_0\) be the actual value at the chosen new field. A Taylor coefficient of \(W\) at \(v_0\) through order \(m\) has modulus at least this last lower bound divided by \((m+1)2^m\), since both arguments are on the unit circle. The clearing polynomial has sum of absolute Taylor coefficients there at most \(3^m\). For the other factor use the local analytic inverse \(h=h(v)\), so it equals
\[
             h'(v)\,(\partial_h\partial_{h_1} f)(h(v)).
\]
The notation on the right means first viewing \(f\) as a function of the physical field. Uniformly over the compact field interval this inverse is analytic in some radius \(c_g>0\) with bounded derivative, by the explicit cosine formula and the lower bound on \(w'\). On a smaller circle \(|h(v)-h(v_0)|\le1\). Thus the coefficient of order \(j\le m\) in this composition is bounded by
\[
        (m+1)C_g^{m+1}
                 \max_{0\le l\le m}|\partial_h^{l+1}\partial_{h_1} f|
\]
at the chosen angles, by truncating the outer Taylor expansion through \(j\) and applying Cauchy to each inner power times \(h'\). These derivatives are linear combinations with coefficients \(d\) of the columns of (JT2) with two extra derivatives in \(J\) and \(l\) in \(h\). Combining the bounds proves the required least singular value lower bound for every such \(d\). It does not require choosing the new field depending on the vector.

### 2.2. Analytic and polynomial cost of the tests

We give growth details because here the derivative order is allowed to grow. Put \(p_*=2nP+2\), bounding all orders used in (JT2), and let \(q\) be the number of roots in a collection, divided into clusters as in PATHS §4.3. Denote a root by \(z\), its monic factor by \(F\) and \(F_z(z)\) by \(B_0\). Clear each row by
\[
                         z^{p_*} B_0^{2p_*}.                       \tag{JT5}
\]
This works for every entry. In fact \(\phi_\mu=-i_{\rm im} F_\mu/(zB_0)\). Further differentiations at a simple root apply \(\partial_\lambda-(F_\lambda/B_0)\partial_z\) to rational expressions, where the first partial holds the spectral variable fixed. At derivative order \(j\) a common denominator is \(z^j B_0^{2j}\). Each extra derivative increases the required powers by at most one and two respectively. This follows also by differentiating the reciprocal factors separately. Numerators can be written as sums of at most \((C p_*)^{C p_*}\) products counting integer coefficients by repetitions, of at most \(C p_*\) factors each, consisting of \(z\) and derivatives of \(F\) at \(z\) of order at most \(p_*+1\). Indeed each step differentiates one of \(O(j)\) factors, including the denominator powers, and adds only boundedly many factors in clearing the next denominator. Unused denominator powers for (JT5) satisfy the same count.

At the full-system polynomial, with \(q=2^n\), this yields weight \(O(p_* q)\) for each cleared entry under the root and coefficient weighting of PATHS §4.1. For clusters on the disk in §4.3 there, the log modulus of each cleared entry and of (JT5) is at most
\[
                    C p_*^2(1+q+y+\log(p_*+n)).                   \tag{JT6}
\]
To see this allow simultaneous independent angle variations in disks of radius \(e^{-y}/(4n)\), also on joining angles after the radial substitution. The total variation still lies inside the contour margin. Each monic coefficient is bounded by \(3^q\). A partial of order \(j\) costs a factor at most \(j!(4n e^y)^j\), and \(\partial_z\) on the spectral polynomial costs at most a factor \(q\) per differentiation in the coefficient sum. Evaluation at \(|z|\le2\) costs at most \(2^q\). Use the preceding product count. The full-system physical-angle upper bound is the same with \(y=0\), using principal minors as in PATHS §4.1, each derivative costing at most \(2^n\) per minor.

For a chosen common list of columns, take each subset of \(1\le l\le M\) distinct roots. Use as a factor the sum of the **squares**, without conjugation, of all its cleared \(l\)-row square minors. Multiply over all these subsets. There are \(O_M((q+1)^M)\) factors. There are at most \((P+1)^{2n}\) columns, giving an additional log cost \(O_M(n\log(P+1))\) per factor. By expanding determinants, or the finite Cauchy–Binet identity, a sum of squares of minors of a real matrix equals the determinant of its row Gram matrix, hence the product of its squared singular values. Clearing contributes precisely the product of the squared row denominators. In particular they introduce a **common** complex factor, without cancellation among the real squares. The whole product is symmetric separately in each cluster and therefore analytic even through root collisions. For a single full polynomial the weight gives maximum absolute Laurent degrees at most \(C_M p_*(q+1)^{M+1}\).

The following bounds are useful at a real simple point. If some subset has least singular value below \(e^{-S}\) for the uncleared matrix, the log upper bound from (JT6), column count and factor count can be used with a subtraction of \(S\), enlarging fixed constants. Indeed multiplying rows by the clearing factors can increase the least singular value by at most their maximum modulus, by the variational characterization or its adjoint version. Bound the other singular values by the Frobenius norm of the cleared matrix. Conversely if all row subsets have lower bound \(e^{-L}\), and all root gaps are at least \(e^{-L_0}\), the negative log of the product is at most
\[
                    C_M(q+1)^M (L+p_* q L_0)                       \tag{JT7}
\]
by (JT5) and the Gram identity, since \(|z|=1\). The upper and lower estimates need only apply with these one-sided signs.

## 3. Proving the rank estimate — **proved**

For \(n_0\le n\le t^r\) take all the columns in (JT2). Choose \(C_*\) large enough for §2.1. The degree, logarithmic cost of a witness coefficient lower bound and logarithmic upper-bound cost in §2.2 are all \(\le \exp(C t^r)\). Indeed \(q=2^n\) and \(p_*\le\exp(C't^r)\), and the value at the witness by (JT7) can be divided by the number of Laurent monomials, whose log is \(O(n\log(p_* q))\). Here and below constants designated by \(C,C'\) can change between estimates. Conditional on heights with all \(Y_e<H\), the density bound on all physical angles is \(C_\lambda e^H\). Use (W11) as in PATHS §4.1 with \(S=\exp((c_3t)^a)\). The probability of failure of the rank test is at most
\[
               \exp\{H+C t^r-S\exp(-C' t^r)\}
\]
eventually. This is summable after the \(e^{O(t)}\) interval count since \(r<a\) and \(c_2<c_3\).

For longer intervals use exactly the intermediate partitions of PATHS §4.2, with \(1/r<\alpha_0<\alpha<\alpha'<1\) and \((\alpha')^k<\gamma<1\). In particular the new children have length at least \(n_0\) eventually at **every** such partition. We may use (PA14), (A42), the product gap \(\ge e^{-L_0}\), \(L_0=\exp(C t^k)\), cluster cardinality \(\le\exp(t^k)\), and the cluster contours, all independent of the selected multipliers on a given interval. Their simultaneous failures are summable as there. For each union of at most \(M\) clusters take the common columns in (JT2) using **only variables internal to the children**, including all site fields. We need a lower bound for this submatrix only. Including joining-angle derivatives here would spoil the following common order of vanishing. The submatrix lower bound passes to the full matrix since adjoining columns cannot decrease the norm of any row combination.

Write \(z\) now for the radial parameter of PATHS §4.3, \(x_i=z w_i,\ w_i=\lambda v_i e^{-Y_i}\), \(1/2\le v_i\le2\). If there are \(j\) joins then each entry of this submatrix vanishes at least to order \(j\) at zero. In fact as long as any join is absent the two-end derivative is zero, throughout a neighborhood of the child angles. By (PA11) differentiated at both ends, the coefficient matrix of \(z^j\) on all rows before clearing is
\[
                         \left(\prod_i w_i\right)
                                  \bigotimes_d R^{(d)},             \tag{JT8}
\]
with \(R^{(d)}\) the child's full matrix (JT2). The columns of this tensor product are precisely the allowed child multiindices, since the order cap is per physical coordinate. The product formula uses ordinary derivatives, so there is no multinomial loss between independent children.

For any \(l\le M\) distinct product labels first restrict on each child to just the **distinct** labels used there. If the children have maximum cost \(L\), the tensor product of these restricted matrices has least singular value at least \(e^{-nL}\). This follows by tensoring the positive lower bounds on their row Gram matrices. Taking the requested \(l\) rows amounts to a principal submatrix of that Gram matrix because the product labels are distinct. Hence each such submatrix of (JT8) has least singular value at least
\[
                    \exp[-nL-\sum_{\rm joins}Y_i-C_\lambda n].      \tag{JT9}
\]
The determinant sum in §2.2 for these \(l\) rows therefore has first nonzero order \(2jl\), with leading coefficient given by the sum of squares for (JT8) multiplied by the common squared clearing factors at zero. This calculation is done near the simple product point. Continuation elsewhere uses only symmetry.

At these intermediate steps \(\sum_{\rm joins}Y_i\le nH\). With \(q\le M\exp(t^k)\), (JT6), (JT7) applied to the leading matrix using (JT9), and the count of factors prove the following common bound on log supremum in radius 20 and on the negative log of the first nonvanishing coefficient:
\[
                     A=\exp(C_M(t^k+t^r))(1+H+L).                  \tag{JT10}
\]
Here \(\log n=O(t)\), \(\log p_*=O(t^r)\), \(y\le\exp(Ct^k)\), and the number of columns costs only its logarithm. As in PATHS §4.3 use \(1\le L\le\exp((c_4t)^a)\) as a condition on the children alone, with the actual maximum cost clipped below at one. These costs may equivalently be defined from the smallest of the singular values, setting cost infinite on failure of full rank. In the disk test divide the symmetric product by its vanishing power of \(z\), and require parent cost \(S=t^{a+3} n^5 A\). At real failure we then have log modulus \(\le A-S\). The additional error probability is bounded by
\[
                  \exp(C_M' n)\,C A\,\exp(-c t^{a+3}n^5)
\]
by the fixed-radius estimate in INPUTS §3, the radial volume bound and the number of cluster unions. Any requested tuple is contained in some such union. This error is summable since \(\log A=O(t^a)\). We bound each step on its own child success before intersecting such estimates. As before no independence between different steps is needed.

The recursion for cost has depth \(O(\log t)\). Starting at cost \(\exp((c_3t)^a)\), it gives log cost at most
\[
                (c_3t)^a+O((t^k+t^r)\log t)<(c_4t)^a
\]
eventually. This verifies the input condition throughout and proves (JT3).

## 4. From the rank bound to product separation — **proved**

We continue with integer \(t\) and the window of §2. Almost surely eventually no two bonds with \(\zeta_e\ge c_2t\) in this window are within \(n_0\) edges of each other. The union bound is \(C n_0 e^{(1.1-2c_2)t}\), summable. For \(s\in[t,t+1]\) the central \(B_s\) and its two exterior bonds are inside this window eventually by PATHS §2. Thus after splitting it at all internal \(\zeta_e\ge c_2t\), every child has length at least \(n_0\). The two exterior bonds themselves exceed this threshold.

Perform the next estimates simultaneously on deterministic intervals \(I\) within the window with all internal \(\zeta_e\le t+1\) and where the lengths after this split meet the lower bound. Write \(n=|I|\), and set
\[
                  A_I=10\sum_{\rm internal}Y_e+\exp((c_5t)^a).
\]
As in PATHS §5.1 the product gap is at least \(\exp[-\exp(Ct^k)]\) apart from summable failures. This follows by comparison to the free gap on the full interval, since the restoration changes the matrix by at most \(2n e^{-H}\). The product gap **test itself**, the children and (JT3) on them are independent of the restored multipliers conditional on the other data.

### 4.1. A large derivative involving only the child angles

Let \(\Phi\) be the sum of \(b\) eigenphases minus another such sum with different multisets, labeled at zero. Combine repeated terms, obtaining a nonzero integer vector of coefficients of Euclidean norm at least one on at most \(M\) labels. By (JT9), for some derivative taken in the variables internal to the children,
\[
                  \partial^\nu\partial_{h_1}\partial_{h_n}\Phi ,
\]
the modulus of the coefficient at order \(j\) in the radial variable, \(j\) the number of joins, is at least \(e^{-A_I}\). Indeed the cost in (JT9) is at most \(n\exp((c_4t)^a)+\sum_{\rm joins}Y_i+C_\lambda n\), and converting Euclidean norm to a maximum adds at most \(n\log(P+1)\) in the negative log. Lower orders vanish. If there are no joins, (JT3) already gives the corresponding derivative bound at the actual point.

For nonempty joins use the disk of radius \(\exp(H/4)\) of PATHS §5.1. All branches are simple, even allowing simultaneous changes of physical angles of radii \(e^{-H/2}/(4n)\). Cauchy's formula for local phase variations shows that the log upper bound for our derivative on this disk is at most
\[
                      C_M p_* (H+\log(n p_*+2))=o(A_I).
\]
This uses \(\log p_*=O(t^r)\), \(r<a\), and \(c_2<c_5\). Divide by the vanishing power of the radial variable and by the exponential of the log upper bound. Apply the large-disk estimate of PATHS §5.1 with \(A_I\). A real absolute derivative \(<e^{-10A_I}\) costs radial length at most \(C A_I e^{-cH}\) along each line. One may choose the first successful column at zero for each tuple and line, a measurable test. Alternatively take the union over columns with the stated initial bound. The logarithm of the Jacobian, ratio, tuple and column count is \(O_M(n+n\log(P+1))\), dominated by \(H\), and \(\log A_I=O((t+1)^a+t)\). These failures are summable.

Consequently almost surely eventually at the actual point, for every such signed sum of distinct multisets, **some** partial derivative of positive order \(m\le p_*\), in child coordinates only, has absolute value at least \(e^{-10A_I}\). In particular we need never integrate in a coordinate of a bond with \(Y_i\ge H\) in the following step.

### 4.2. Coarea at consecutive derivative orders

Condition only on heights. Suppose \(|1-e^{i_{\rm im}\Phi}|<e^{-20A_I}\), and use the indicated derivative, in some sequence of \(m\) differentiations. Set \(S_l=(20-10l/m)A_I\). Starting with the circle chord and then taking absolute values of the partials in succession, some order \(0\le l<m\) has value below \(e^{-S_l}\) and its next derivative has modulus at least \(e^{-S_{l+1}}\). At order zero use the speed of the circle map, which is \(|\partial\Phi|\). This step divides the **difference of log thresholds** by \(m\). It does not divide a log threshold by two repeatedly.

For a fixed choice of differentiations and the next variable \(x\), the total number of hits of a generic target on an angle section, summed over the tuples, is at most
\[
                          (p_*+1)^C (2^n)^{C_M}.                    \tag{JT11}
\]
For the circle test use the product over all tuples of the first product of \(b\) eigenvalues minus the target times the other product as in PATHS §5.2. At higher orders each partial phase derivative is rational in the roots by §2.2. For one tuple, multiply its partial sum minus the target by the product of (JT5) over its at most \(M\) occurrences, using the full characteristic polynomial. This gives weight \(O_M(p_*2^n)\). Multiply over the at most \((2^n)^M\) tuples. The result is symmetric and has at most the summed weight in absolute powers of the phase of \(x\). A generic target makes it nonzero by testing one point of simple spectrum. This suffices along almost every section, where multiple points are finite. The Laurent degree bounds the number of section points by a constant times this degree on the bounded support, and multiplying by the tuple count also allows all label multiplicities. This proves (JT11). These rational tests concern positive order derivatives only, so branch cuts of the eigenphase do not enter.

The conditional density of \(x\) is at most \(C_\lambda e^H\) since it is a child variable. The crossing integral of INPUTS §2, with an interval or arc of radius \(e^{-S_l}\), bounds the probability for this step by
\[
          C_\lambda (p_*+1)^C 2^{C_M n}
                         \exp(H-10A_I/m).
\]
This unconditional bound over the remaining angles tests the small value together with the next large derivative. We did not condition on the existence or the choice of that derivative. Sum over \(m,l\), variable sequences of length at most \(p_*\), and all intervals. The logarithm of the new count is \(O(p_*\log(2n+2)+t)\) per fixed length and window. Since
\[
        A_I/p_* \ge \exp((c_5t)^a-O(t^r+t))
                      \gg H+n+p_*\log(2n+2),
\]
the total is summable. Thus almost surely eventually all these product spacings exceed \(e^{-20A_I}\). In particular this holds for every \(B_s\) with \(s\in[t,t+1]\). Applying (PA8) in its two stated modes gives (JT1), since \(\exp((c_5t)^a)=o(H_s)\). Integer observation lengths on the leading-laws subsequence use the corresponding rounded \(s\), just as in PATHS §2.

## 5. Transfer to the three leading laws — **proved**

On \(B_s\) use the physical deletion and eigenbasis approximation of PATHS §6.1, both with errors beating every inverse power of \(d_s\) in the stated modes. Equation (JT1) gives (O10) from PROFILES for each fixed degree with error \(N^{-1+o(1)}\), also negligible against any fixed power of \(d_s\) since \(n_s=e^{s+o(s)}\) and \(\log N=e^{s^a}\). Indeed the normalized geometric sum vanishes to this precision unless the two multisets are identical, in which case it is one. In this paragraph and the following applications, the small errors hold in the two modes of §1. Only countably many degrees are needed for the almost sure subsequence.

* For the spin correlation use (O11) with \(d_s\) labels. The coefficient matrix there is the squared absolute entries of the spin in the finite basis off the diagonal. It is symmetric with row sums at most one. In a fixed moment of order \(b\), (JT1) allows precisely the balanced directed graphs of PROFILES §4.1, up to a vanishing error since the absolute coefficient sum is \(\le d_s^{b/2}\) after scaling by \(\sqrt{d_s}\). Summing a spanning tree in each component by row sums and bounding extra entries by one gives at most \(d_s\) per component before scaling. Components have at least two edges. Thus only disjoint opposite-edge pairs survive, giving moment zero in the limit at odd orders, and \((b-1)!!\,\kappa_{Z_0}^{b/2}+o(1)\) at even orders before the final normalization. Here we used the fourth-power limit of PATHS §6.1. The constant \(\kappa_{Z_0}\) is positive almost surely, so in probability one can first restrict to \(\kappa_{Z_0}\ge c>0\), then send \(c\) down to zero. Taylor approximation of the characteristic functions by these moments as in PROFILES §4.1 proves weak convergence as well.
* For the commutator use the disjoint supports of the proof of (PA5), on the isolated component. The weighted rectangular phases (O12) have four different indices and weights at most \(1/d_s\), with sum at most one. Each signed vector of indices occurs at most four times by choosing its initial positive vertex and the negative vertex reached by the first flip. Equation (JT1) with \(b=4\) bounds the time second moment of the complex oscillatory sum by \(4/d_s+N^{-1+o(1)}\), as in PROFILES §4.2. Union over at most \(n_s\) interior sites still gives convergence in time probability. The approximation errors in (PA5) are already uniform in time and sites, including exterior sites by deletion.
* For entropies use (PA22) and the whole proof of PROFILES §§6.1–6.3. Specifically (JT1) allows the balanced length-\(2b\) walks in (O18) at every fixed integer \(b\). The error for the full matrix or a rectangular piece is at most \(d_s^b N^{-1+o(1)}\). For equal multisets one sums over at most \(b!\) matchings. The connected-graph bound proved there gives \(b!\max(\sum P_L^b,\sum P_R^b)\), or \(b! w u^{b-1}\) for a piece of total mass \(w\) with all row and column masses \(\le u\). For any fixed \(q>1\) take \(b>q\), and apply (O20) by interpolation with power one, now with \(\theta=(q-1)/(b-1)\). The argument needs only the error raised to that fixed positive power to be negligible compared with \(d_s^{1-q}\). The product bounds at the cut and passage to the physical vector are those in PATHS §7.2–7.3. Thus (PA6) extends to every fixed finite \(q>1\), and the order-one proof is unchanged. At infinity use \((1-1/b)S_b\le S_\infty\le S_b\) and let \(b\to\infty\), using continuity of the rates in \(1/q\) from (PA22). Monotonicity and a finite mesh give the simultaneous convergence in time probability.

## 6. Checks and limits

**Numerical.** The script [verify_jets.py](verify_jets.py) checks the derivative of the endpoint matrix in the old field, the mixed rational derivative and triple poles in (JT4), a cleared polynomial's degree and singular values on proper row subsets, tensor row selection, the squared-minor identity including complex row factors, the derivative-threshold argument and the differentiated path coefficient. See [its output](verify_jets.out). The checks of the original poles, connectivity and balanced moments are in verify_products.py and verify_profiles.py. The clustering and radius tests also use verify_mass.py and verify_paths.py.

**Scope and failed simplifications.** Taking every angle derivative at an intermediate join inside the leading determinant would allow varying orders at zero. Using only the child columns for the lower bound recovers (JT8). A uniform split below a fixed short length would run into the full determinant relation of the child levels. At the top scale the lower bound on child size is supplied by the separation of the rare marks. Counting a density cost on a restored angle when descending through high derivatives could lose the estimate for (JT1). The derivative in §4.1 uses none of those angles. The argument treats fixed-degree moments. It does not resolve pointwise decay of the residual autocorrelation, common norm returns for this law, or generic disorder without the tail in (A30).

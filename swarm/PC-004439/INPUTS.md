# Short proofs of the inputs to the principal result

**Proved.** For checking result.json, these elementary arguments suffice for the references from MASS §§1–7 through (A48) to other appendices. The optional statements on rates, densities and strict positivity on spaces of linear combinations are separate. Section 4 below gives a direct proof of strictly positive memory without the cluster induction, for the weaker tail (P1) on bonds. This route uses scalar root counts for spectral projections. CURVATURE gives a different proof and a better dimension dependence. No result on random level statistics is assumed in either route.

## 1. Laurent polynomials and simple levels — **proved**

On \(n\) sites let \(D=2^n\) and \(U=K\,{\rm diag}(c_s u^s)\), \(K=\bigotimes_j e^{-ig_j X_j}\), \(u_j=e^{-ih_j}\), \(s\in\{-1,1\}^n\), \(|c_s|=1\). Fields are independent with the bounds of NOTES §1, independently of these other data. Suppose \(\cos g_j\ge c>0\).

For a Laurent polynomial \(P\) of maximum absolute powers \(d\ge1\) in \(n\) such variables and a coefficient of modulus \(a>0\), one has
\[
         \Pr\{|P|\le v\}\le C n(2d+1)(v/a)^{1/(2dn)}
                         \quad(0<v<a).                            \tag{W11}
\]
Indeed, in one angle remove negative exponents by multiplying by a monomial. On an arc of parameter length \(\le\pi\) where the sublevel set has length \(b>0\), take \(2d+1\) points of it separated by \(b/(2(2d+1))\) in angle, possible by greedy deletion. Their chords are at least \(b/(\pi(2d+1))\). The interpolation formula of degree \(2d\) bounds the supremum on the full circle and thus every coefficient by \((2d+1)v(2\pi(2d+1)/b)^{2d}\). Solve for \(b\), cover the field interval and use the density bound. For the several-variable result start with the specified coefficient. Successively release one variable, evaluating that angle while retaining the specified Fourier exponents in the remaining variables. At the first drop below or to \(a(v/a)^{j/n}\) use the one-variable estimate conditional on previous angles, whose preceding value was at least \(a(v/a)^{(j-1)/n}\). Sum over \(j\).

For the roots \(z_i\) of \(P_U(z)=\det(z-U)\), the discriminant \(\prod_{i<j}(z_i-z_j)^2\) is Laurent of maximum absolute powers \(d=D(D-1)\) and has a coefficient of modulus \(\ge c^{nd}\), which is (W10). For the degree statement, any symmetric polynomial of total degree \(\le d\) can be written in elementary symmetric polynomials with degrees weighted by their indices and total weight \(\le d\). Subtract their products successively to remove lexicographically leading monomials in each homogeneous part. Elementary symmetric polynomials of index \(r\) here are sums of order-\(r\) principal minors.

Order signs with plus first in lexicographic order. In fact in any order where a set of minus signs precedes its strict supersets, the leading \(r\times r\) principal minor of \(K\) has modulus at least \(c^{nr}\). Tensor the one-site lower-diagonal-upper factorizations from elimination, with diagonal pivots \(\cos g_j,1/\cos g_j\) and unit triangular factors. These factors stay triangular by subset inclusion, and the leading minor is a product of pivots.

Substitute \(u_j=\omega_j t^{2^{n-j}}\) with arbitrary \(|\omega_j|=1\). The signed weights \(w_i=\sum_j s_{ij}2^{n-j}\) decrease strictly. At index \(r\) only the first \(r\) labels maximize weight, so the leading term is \(b_r t^{\sum_{i\le r}w_i}\), with \(b_r\) the corresponding leading minor of \(K\) times \(\prod_{i\le r} c_{s_i}\omega^{s_i}\), \(b_0=1\). Under \(z=t^{w_i}v\), division by the highest power leaves the limit
\[
                   (-1)^{i-1}v^{D-i}(b_{i-1}v-b_i) .
\]
The nonzero root is simple, so persists analytically in \(1/t\) and small changes of \(\omega\), by the local simple-root formula. For example integrate the logarithmic derivative of the polynomial times \(v\) around this root and divide by \(2\pi i\). The resulting \(D\) roots \((b_i/b_{i-1}+o(1))t^{w_i}\) have distinct sizes. The leading power in the discriminant thus has coefficient \(\prod_{r<D} b_r^2\), a single monomial in \(\omega\) of the stated size. This proves (W10) and the differentiable leading-root calculation used in (A34). Simplicity holds almost surely by (W11).

## 2. Two uses of variation in one field — **proved**

Fix all inputs except \(h=h_x\). Along almost every such section the multiple points in the compact field interval are finite by §1 and the Laurent discriminant. On the intervening open intervals use local simple labels \(z_p=e^{-i\phi_p}\) and eigenprojections \(P_p\). Since \(U'=-i U Z_x\), differentiation gives
\[
        \phi_p'=d_x(p),\qquad
        |\langle q|P_p'|p\rangle|
                    =|\langle q|Z_x|p\rangle|/|z_p-z_q|\quad(q\ne p).
\]
For a differentiable real or circle-valued branch, the integral of a nonnegative weight at its value times its absolute speed is the integral of the weight against the count of crossings. For the bound needed here one simply splits the open set of nonzero speed into monotone pieces, subdivides at turns of the circle and uses substitution. The rest contributes zero. The analytic labels can be used on successive intervals without counting an endpoint twice in these integrals.

* For a target ratio \(u\) on the circle consider \(\prod_{p,q}(z_p-u z_q)\), symmetric of degree \(D^2\) and thus a Laurent polynomial in \(e^{-ih}\) of that degree bound. It is nonzero as a polynomial except for finitely many \(u\), by testing one \(h\). Hence there are at most \(C D^2\) values of \(h\) hitting a generic target and at most \(C D^4\) hits with all multiplicities. The speed for a pair is \(|d_x(p)-d_x(q)|\). Using weight \(|1-u|^{-1/2}\), integrable on the circle, gives the expectation bound \(C D^4\) for the sum of the weighted speeds. This suffices in (A42). With the indicator of a chord arc of radius \(v\), the bound is \(C D^4 v\). Thus
\[
        \Pr\{G\le v,\ V>w\}\le C^n v/w                            \tag{R7}
\]
by summing over \(x\) and using at least one coordinate speed \(>w\).
* For a fixed Hermitian contraction \(B\), apply the same count to \({\rm Tr}(B P_p)\in[-1,1]\). Its equality to \(u\) implies the vanishing of
\[
 \prod_p\Big[ {\rm Tr}\big(B\,{\rm adj}(z_p1-U)\big)
                                      -u P_U'(z_p)\Big] .
\]
Indeed the adjugate at a simple root equals \(P_U'(z_p)P_p\). The product has degree bound \(D(D-1)\) by symmetric reduction, and is nonzero for all but finitely many targets by testing at one simple point. There are at most \(C D^3\) hits counting all labels. Integrating speed and using the Hermitian probes for real and imaginary parts of each coordinate gives \(\mathbb E_h\sum_p\|P_p'\|\le C D^5\), since the operator norm is bounded by the sum of absolute entries.

Write \(S_N(U)\) for the stroboscopic mean of \(Z_x\), \(\Pi_U Z_x=S_\infty(U)\). The geometric series on each off-diagonal entry and the last variation estimate give
\[
 \mathbb E_h\sup_{N\ge1} N\|S_N(U)-\Pi_U Z_x\|
             \le 2D\,\mathbb E_h\sum_p\|P_p'\|\le C D^6.           \tag{A51}
\]
When \(U,\widetilde U\) have the same right field factor and distance at most \(d_0\), telescoping the first \(N_0\) steps and using (A51) from \(N_0\) onward yields
\[
   \mathbb E_h\sup_{1\le N\le\infty}\|S_N(U)-S_N(\widetilde U)\|
                         \le N_0 d_0+C D^6/N_0 .                  \tag{A52}
\]
Use that the \(N_0\)-means differ by at most \(N_0 d_0\), and both longer means can be compared through their respective infinite means to the \(N_0\)-means. The simplicity input holds for either period, allowing deletion of any bonds selected independently of the fields. In (A40) take \(N_0=\lceil e^{y/2}\rceil\). The factor \(D^6\) costs only \(e^{O(n)}\). Thus (A52) suffices there in place of (P9).

## 3. Disk estimate, matching and positive labeling — **proved**

**Disk estimate for (A44).** In the notation of MASS suppose \(\log |H|\le A\) for \(|s|\le 20\), \(\log |H(0)|\ge-A,\ A\ge1\). Divide out the zeros \(b\) in \(|s|\le5\) counted with multiplicity using \(7(s-b)/(49-\bar b s)\). The resulting \(G\) has modulus \(\le e^A\) throughout the disk of radius 7 since the factors have modulus one on its boundary. The number \(m\) of removed zeros is \(\le 2A/\log(7/5)\) by the value at zero. The nonnegative harmonic function \(A-\log|G|\) in radius 5 is \(\le2A\) at zero, hence \(\le(7/3)2A\) in radius 2. Indeed on the circle of radius \(r\in(2,5)\) its Poisson kernel at a point of modulus \(\le2\) is bounded by \((r+2)/(r-2)\) times the central kernel. Let \(r\uparrow5\). The formula follows also by integrating the power series of the analytic logarithm against the geometric series for this kernel. In particular \(\log|G|\ge-4A\) there. Each removed factor is \(\ge |s-b|/9\) in modulus. If \(\log |H(s)|\le-S,\ S\ge10A\) on \([1,2]\) then \(m>0\) and one distance is \(\le9\exp[-(S-4A)/m]\). The length bound \(C A e^{-c S/A}\) follows.

**Matching.** Two unitary matrices of norm distance \(d_0\) with one simple spectrum of gap \(s>4d_0\) can be paired at distance \(d_0\). Each eigenvalue of either is that close to the other spectrum, by expanding a unit eigenvector in the other basis. The disks are disjoint and the dimensions equal. The component of the paired eigenvector orthogonal to the original line has norm \(\le d_0/(s-d_0)\) by the same expansion. Aligning phases and summing squares gives basis distance at most \(3\sqrt D\,d_0/s\). Thus at (A47) on a given input \(O\) supported on \(I\), the basis changes its image in **either** direction by at most \(6|I|\|O\|\,2^{R/2}\Delta_R/\xi_R\), grouping the old columns by new components. Only groups meeting the original \(I\) matter in both comparisons. Outside successful joins choose arbitrary eigenbases. Summability after the local onset gives limits on all observables by isometry. The two limits are inverse by taking limits of the identity compositions using the isometries again. Products, adjoints and trace pass to the limit. Every label spin is conserved since it is conserved in each truncated system, whose dynamics eventually agrees on fixed local inputs with the actual step. One can use the \(l=0,1\) argument of UNIFORM §6, formula (Z30) at derivative order zero only, for norm convergence to diagonal deletion and the rate. Equivalently at consecutive successful joins on which the whole input is in one child, each coefficient \((1-z_j/z_i)^{-1}\), \(i\ne j\), changes by at most \(4\Delta_R/\xi_R^2\). The projectors change by at most \(C\Delta_R/\xi_R\). The old product formula reduces to the child formula since all spectator indices must coincide. There are at most \(4^R\) terms. This gives (A47) up to a constant. In the limit the difference between the input and its diagonal projection is \((1-\alpha)\) of the limiting inverse, whose averages telescope to zero. Extend the convergence by contractivity.

**Positive overlaps.** At \(n\le R\) use \(L=n+1\) and \(O_i=1,Z_1,\ldots,Z_n\). For \(1\le r\le L\) let \(F_{ri}\) be \(i_{\rm im}\) times the derivative at \(a=0\) of the order-\(r\) elementary symmetric coefficient of \(e^{-i_{\rm im}a O_i}U\), where \(i_{\rm im}^2=-1\). In the spin basis each principal minor is multiplied in this derivative by the sum of its selected diagonal entries of \(O_i\). Order the labels by decreasing signed weights using \(2^n+2^{j-1}\) per site. This gives distinct weights, all plus followed by the \(n\) single negatives, and respects minus-set inclusion. The largest Fourier weight in each row uses exactly that prefix minor. The determinant of the cumulative rows \((1,s)\) of signs in these prefixes has modulus \(2^n\) by differencing rows and subtracting the all-plus row. Hence \(\det F\) has a coefficient of modulus \(\ge 2^n c^{nL(L+1)/2}\), at degree at most \(L(L+1)/2\) per variable. By (W11) it exceeds \(e^{-R^6}\) in modulus except with probability \(C e^{-c'R^3}\).

In the eigenbasis \(F=B M\), with rows of \(M\) given by \((1,d(p))\) and \(B_{rp}\) the sum of the products of \(r\) eigenvalues including \(p\). This follows by differentiating the same minors at a diagonal matrix. Thus \(|B_{rp}|\le D^L\). Expanding by subsets of columns, some \(L\) rows of \(M\) have determinant of modulus at least \(e^{-R^6}/(D^L L!D^{L^2})\). Reserve these rows for all plus and the single negatives and assign all other strings arbitrarily. For a permutation \(\pi\) of the reserved rows numbered \(0,\ldots,n\), the unnormalized overlaps are \(b_i-2d_i(\pi(i))\), where \(b_i\) is fixed. The alternating sum of their products is exactly \((-2)^n\) times the reserved determinant, by the determinant formula with constant first column. Hence some product of normalized overlaps has modulus at least \(e^{-R^6-O(n^3)}\). Since each factor has modulus \(\le1\), the same lower bound holds for each. Reverse whole sign columns if needed. This proves the test of MASS §7.1.

## 4. Short route to the every-site result — **proved**

For independent bounded bonds assume \(\Pr\{|J_e|\le C_J e^{-y}\}\ge c y^{-\alpha_0}\) for large \(y\), with \(0<\alpha_0<1\), uniformly in \(e\), independently of all fields. Keep the kicks fixed independently of the fields with the cosine bound above. The example (A30) satisfies this criterion. Only §§1–2 of this file and NOTES §1 are needed in this paragraph.

Fix \(1<b<1/\alpha_0\). At dyadic \(R\) delete bonds of magnitude \(\le C_J e^{-(2R)^b}\). The probability of a component at a fixed \(i\) longer than \(R\) is bounded by \(C e^{-c R^{1-b\alpha_0}}\), by the chance of missing a cut for \(\lfloor R/2\rfloor\) consecutive bonds on one side. All components are finite almost surely. In this cut system let \(T_{i,R}\) be the finite-component mean of \(Z_i\). Compare the current component, of length \(\le R\) on length success, to the product there of the previous components. Their periods differ by at most \(C R e^{-R^b}\). The old means there are exactly those of the old component at \(i\), since every other factor cancels.

Apply (A52) with \(N_0=\lceil e^{R^b/2}\rceil\). Since \(b>1\), conditionally on the bonds on length success, the chance that **any** of the means, including the infinite one, changes by more than \(e_R=e^{-R^b/10}\) is \(\le e_R\) eventually. Sum the exceptional probabilities, including length failures, over the doublings. Thus almost surely all sufficiently late comparisons succeed. The means converge uniformly in the averaging index in norm. Every finite time has the true infinite-system limit by finite propagation, since nonzero bonds on fixed finite intervals eventually remain and exact zero bonds need never be restored. Taking the time limit then gives a norm limit \(T_i\) with \(\|T_i-T_{i,R}\|\le 2e_{2R}\) eventually. It is invariant by telescoping. The \(T_i\) commute by the almost sure simplicity in every finite component.

Finally the normalized trace \(\tau_B(U_B Z_i)\) on this component has a Laurent coefficient of modulus \(\ge(c/2)^{|B|}\) from the all-plus configuration. Use (W11) successively in single variables with degree 1. At each release the conditional probability of a ratio below \(v\in(0,1)\) to the preceding coefficient in modulus is \(\le C\sqrt v\). Thus the expected inverse fourth root of the ratio is bounded by \(C'\), by integrating this tail at \(v=t^{-4}\) for \(t>1\). Iteration gives the fractional inverse moment bound \(\mathbb E|\tau_B(U_B Z_i)|^{-1/4}\le C''^{|B|}\). In particular almost surely on all sufficiently large scales of length \(\le R\) this trace has modulus \(\ge e_R\), since \(C''^R e_R^{1/4}\) is summable. Its value is unchanged upon replacing \(Z_i\) by \(T_{i,R}\), by trace cyclicity. Therefore
\[
       \|T_i\|_{2,\tau}\ge e_R-2e_{2R}>0
\]
eventually. The memory equals its square by the projection identity in NOTES §1. Countable intersection gives strict memory at **every** site. This conclusion is independent of all the analytic joining tests of MASS.

**Numerical.** verify_short.py checks the exact kick parameterization, variation of individual projections, the weighted ratio integral, and matrix inequalities of (A51). The other elementary estimates here are tested in verify_rates.py, verify_encoder.py, verify_clusters.py, verify_hierarchy.py, verify_labels.py and verify_curvature.py. The estimates in §§1–3 have been presented together for use at (A33), (A40), (A42)–(A44), (A47) and (A48). Sharper estimates where needed elsewhere have their own proofs in the indicated appendices.

# Keeping whole components

**Proved, using the spatial lemmas cited in INTERVALS.** In the two-layer model under the single-logarithm bond condition, the fraction of sites missed by a joint set of independent conserved spins can be made smaller than **every** power of the kick. The proof uses the finite-chain conclusion of LONG_TIME to separate the joint eigenvalues of the spin means in initial components. Small changes of the spin means then suffice at all subsequent scales. The construction can allow a fraction of weak-tail bonds itself smaller than every power of the kick.

## 1. Statement — **proved**

Take the bond version of Theorem P for the original two layers. The fields have the bounded density and support in NOTES §1, independently of all the bond, mark and kick data. Use \(|g_i|\le g\), \(t=\log(1/g)\), \(0<g\) sufficiently small, independent marks as in (P1), and \(1<b<1/\alpha\). Then almost surely there is a trace-preserving automorphism \(\mathcal V\) and a set \(G\) with
\[
 \Pr\{i\notin G\}\le C e^{-c t\log t},\qquad
 \overline{\mathrm{dens}}(\mathbb Z\setminus G)
                                 \le C e^{-c t\log t}.             \tag{J20}
\]
Density is on centered intervals and the probability assertion is for fixed parameters. The following hold on \(G\).

* \(Q_i=\mathcal V(Z_i)\) are central invariant Hermitian involutions, independent in the trace sense of (P4), and
\[
           \tau(Z_i Q_i)\ge \exp(-2t^8).                          \tag{J21}
\]
  Their joint distribution in the trace is that of independent fair signs. Centrality here means commutation with every invariant observable.
* For \(O\) in the local algebra on finitely many sites of \(G\), the Cesàro means of \(\mathcal V(O)\) converge in operator norm to \(\mathcal V(\mathcal D O)\), with error \(O_O(1/N)\), where \(\mathcal D\) keeps only the diagonal in the original spin basis. The difference from the limiting observable admits the localized inverses of all orders in (H4) of [CENTER](CENTER.md). Norm convergence holds also on the norm closure of this algebra, as in (H5).
* Both conjugations satisfy the spatial tails of (P4) beyond radius \(C t^P\), for a fixed \(P\) chosen below. The assertions hold also with the simultaneous parameter quantifiers of Theorem Z in the family (Z1)–(Z2), with the same exception dimension bound. For the uniform fields and kicks of that example we may additionally require \(Q_i={\rm sgn}\,T_i\) and \(\tau(Q_i Z_i)\ge c g^{.04}\) except on a set of upper density at most \(C g^{1.03}\). This larger exceptional set concerns the stronger overlap and choice of axis.

This gives more spins than (V38) with a weaker worst-case overlap. For example, \(e^{-ct\log t}/g^m\to0\) for every fixed \(m>0\). The set \(G\) need not be the whole line at any nonzero \(g\). Strict positivity of the memory on **every** site already follows from (P2), independently of this appendix. Here it is the simultaneous labeling by independent conserved bits that is being improved.

A second version replaces (P1) by
\[
 \Pr\{A_e\le e^{-y}\}\ge c_0 p_g\,y^{-\alpha},\qquad
       y\ge y_0,\qquad p_g\ge\exp[-t(\log t)^{1/3}] .             \tag{J22}
\]
The constants \(c_0>0,y_0\) and \(\alpha\in(0,1)\) are fixed as \(g\) decreases. The other distribution and amplitude bounds remain uniform. The same (J20), (J21), centrality and convergence assertions hold for every prescribed parameter, with the radius for the two conjugation tails now \(C\exp(t\sqrt{\log t})\). No simultaneous parameter or improved-axis assertion is used in this varying-tail version.

Here is an example. Starting with iid bonds \(\lambda u_e\), \(0<\lambda\le1\), \(u_e\) uniform on \((0,1)\), keep them when \(u_e>p_g\). When \(u_e\le p_g\) replace \(u_e\) in the formula for the bond by
\[
                p_g\exp(1-(p_g/u_e)^{1/\alpha}).
\]
The new amplitude is positive almost surely, is at most \(p_g\) on this event and satisfies (J22) for \(y\ge1\), by conditioning on the event and using \((1+y)^{-\alpha}\ge 2^{-\alpha}y^{-\alpha}\). Taking \(p_g\) equal to its lower bound, both the changed fraction in probability and the maximum absolute change of any bond are smaller than every power of \(g\) as \(g\downarrow0\). The new law has unbounded density at zero for every fixed \(g\). The construction does not permit setting \(p_g=0\). The mixture version of (J22) likewise allows \(\lambda=g\) deterministic on the unreplaced bonds.

## 2. Two tests on ordinary finite intervals — **proved**

All estimates here are conditional on fixed kicks and bonds satisfying the stated bounds, with no weak-link condition. Work with a free interval of \(n\) sites,
\[
                1\le n\le 4\exp(t\sqrt{\log t}),\qquad D=2^n.
\]
Let \(T_{i,0}\) denote its exact spin means and \(d_i(p)\) their values at the eigenstates of the period. Its spectrum is simple almost surely by (W10)–(W11). There are fixed constants \(C_1,C_2\) such that, except with probability at most \(C e^{-ct\log t}\),
\[
 \begin{split}
     \min_{p\ne q}\max_i|d_i(p)-d_i(q)|&\ge e^{-C_1 t^2},\\
             \min_i \tau(T_{i,0}^2)&\ge e^{-C_2 t^2}.             \tag{J23}
 \end{split}
\]
These estimates also work with maximum kick \(2g\), adjusting constants. Throughout, any fixed power of \(n\) times \(e^{-ct\log t}\) is at most \(C e^{-c't\log t}\) with \(c'>0\) for small enough \(g\), by the length range.

For the first test use (T1) with \(\gamma=(2g)^{1/3}\), \(T=\log(1/\gamma)\), and the cutoff of LONG_TIME §2. If \(n\le n_*=\lfloor c_1 T\rfloor\), pad the interval to \(n_*\) by uncoupled spins with zero kicks, independent uniform fields and no bonds to the original interval. A bad pair from (I1) stays bad in this test, by taking identical spectator signs. A repeated eigenvalue also persists. Thus (C1) of CLUSTERS for a fixed \(p>0\) at length \(n_*\) gives the first bound, decreasing \(c_1\) to accommodate the common angular bounds. For \(n>n_*\), (T6) gives an exact nonterminating diagonalization with all metaspins of lengths \(\le C_K T\), except with probability \(C e^{-ct\log t}\). Indeed all creations in the retained history precede \(k_*\), and the order scale there is \(O(T)\). Now use the proof of (B12) in BOOTSTRAP §3.2. In this application the only varied coordinates are the fields, the test is exactly (I17) of INTERVALS, and the two-point estimate there is (I24)–(I25). To see explicitly that this use needs no extra pulse or induction hypothesis, take a disagreement of the final labels, move to an admissible box as in INTERVALS §5.2, and use the difference of the **full** diagonal entries of (T8). Their field quotient from remaining bare bonds is zero. The two labels agree in the outer collars at the stopping metaspin. The proof of (I24) then applies to the full difference as in (B12), using (I20) for its infinite sum. On a coordinate line one takes a sequence with the same history converging to the sample, which exists almost everywhere by the line-section argument at (B12). Simplicity identifies the branches there. The absolute velocity difference at the chosen coordinate is at least \(\gamma^{C_K T}\), as claimed. We do not apply Theorem B to this drive.

For the second test start with the box of radius \(r=\lfloor t^2\rfloor\) about \(i\) clipped to the interval. By (P10) and (W16) the normalized tracial norm of its spin mean is at least \(e^{-B r}\), except with probability \(C^{2r+1}e^{-B r/4}\). Choose \(B\) so large this is \(O(e^{-r})\). Compare to the given interval by doubling radii until the interval is exhausted. Equations (T9)–(T10) with the propagation constant there larger than \(2B+10\), followed by (D1) exactly as in LONG_TIME §4, bound the total norm error by \(6e^{-(2B+10)r}\). The total failure probability is bounded by
\[
            C e^{-r}+C\gamma^{c f(r)}+ C n\gamma^{c f(T)}
                       \le C' e^{-c' t\log t}.
\]
The sum of radii before exhaustion is \(O(n)\) if a doubling is needed. No final passage from finite to infinite averaging length in a larger ambient space is needed here. Sum over \(i\). This proves (J23).

For later use one may substitute the following single rational test for the first line of (J23), with only a change of constants and an extra \(D^{-1}n^{-1/2}\) in the resulting separation. On the Hilbert space of \(D\) by \(D\) matrices form
\[
 \mathcal L=\sum_i [T_{i,0},[T_{i,0},\,\cdot\,]],\qquad
     \det(y+\mathcal L)=\sum_l c_l y^l .
\]
Require
\[
           c_D\ne0,\qquad c_{D+1}/c_D\le D^2 e^{2 C_1t^2}.        \tag{J24}
\]
Indeed in the eigenmatrix basis the entries of this nonnegative operator are \(\sum_i(d_i(p)-d_i(q))^2\). There are always at least \(D\) zeros. With exactly \(D\), the coefficient ratio is the sum of the reciprocals of the positive values. Thus (J23) implies (J24), which guarantees maximum-coordinate separation at least \(e^{-C_1t^2}/(D\sqrt n)\).

## 3. Giving every label a spin overlap — **proved**

We label the eigenvectors by sign strings of length \(n\), using each string once. Write \(s_i(p)\) for bit \(i\) of the string assigned to level \(p\). Outside further failure probability \(C e^{-ct\log t}\), the assignment can achieve
\[
               D^{-1}\sum_p d_i(p)s_i(p)\ge e^{-3t^8/2}
                                      \quad\text{for all }i .      \tag{J25}
\]
Signs of entire columns can be reversed to make the left side nonnegative.

**Large intervals.** Put \(v=e^{-C_2 t^2}\), \(u=v/4\). Suppose \(n>A t^2\), with \(A\) fixed large enough in terms of \(C_2\). The real numbers \(d_i(p)\) belong to \([-1,1]\), have mean zero and mean square at least \(v\). Their positive and negative parts have equal means at least \(v/2\), since the mean modulus is at least the mean square. Hence at least \(uD\) are \(\ge u\) and at least \(uD\) are \(\le-u\) for each \(i\). Set \(k=\lfloor uD/(4n)\rfloor\), which is at least \(uD/(8n)\) for the chosen range by \(D=2^n\). In succession for each \(i\) reserve \(k\) pairs of levels with the high and low values for that column. This is possible with no level reused since \(2nk\le uD/2\).

Independently reserve \(k\) disjoint pairs of binary strings differing only in bit \(i\) for each \(i\), again without reuse. Indeed the \(D/2\) possible pairs for a given \(i\) form a matching and each earlier reserved string destroys at most one pair. Assign the reserved strings to their respective level pairs in either orientation, and the other strings arbitrarily to the remaining levels. For a given \(i\), simultaneously assigning the high levels in these pairs the plus sign or simultaneously assigning them the minus sign changes the unnormalized sum by at least \(4ku\), with no change to any other column. Choose the larger absolute value for each \(i\). This gives normalized absolute overlap at least \(2ku/D\ge u^2/(4n)\), sufficient for (J25).

**Small intervals.** Suppose now \(n\le A t^2\). Use \(L=n+1\), and (M4) of RANK with probes \(1,Z_1,\ldots,Z_n\) and rows \(1,\ldots,L\), writing \(F\) for the resulting \(L\) by \(L\) matrix. Its determinant has a Fourier coefficient of modulus at least
\[
                      2^n(\cos g)^{n l},\qquad l=L(L+1)/2
\]
for \(|g_i|\le g\). To verify the order of prefixes used here, give the \(i\)-th spin integer weight \(2^n+2^{i-1}\), \(1\le i\le n\), and sort configurations by decreasing signed weight. Distinct subsets of negative signs have distinct total weights by the binary remainders after removing the cardinality contribution. All configurations with one negative sign precede any with two. Also this ordering puts every subset before its strict supersets. Therefore the tensor triangular factors of (W10) stay triangular in this order, since their nonzero entries require inclusion of the sets of negative signs. The leading principal minors have the same lower bounds. As in (M4), the highest-weight rows of \(F\) are the corresponding prefix minors times the cumulative rows of the first \(L\) configurations, including the constant column. Their determinant after removing the prefix factors has modulus \(2^n\), by differencing consecutive rows and then subtracting the first configuration from each of the others. The leading term is one Fourier monomial.

The maximum degree per variable is \(l\). Thus (W11) gives
\[
               \Pr\{|\det F|\le e^{-t^8}\}\le C e^{-c t^2}.       \tag{J26}
\]
Indeed \(nl=O_A(t^6)\), the negative logarithm of the coefficient lower bound is at most \(C nl\), and the exponent in (W11) is \(1/(2nl)\). This proof works as well with \(2g\) as the kick ceiling.

In the eigenbasis let \(M\) have rows \((1,d_1(p),\ldots,d_n(p))\). Formula (M4) gives \(F=BM\), where \(|B_{qp}|\le D^L\), by summing the products of \(q\) eigenvalues containing level \(p\). Expanding the determinant by multilinearity and dropping repeated indices, some \(L\) rows of \(M\) have determinant of modulus at least
\[
                   e^{-t^8}/(D^L L! D^{L^2}).
\]
In fact the expansion groups by subsets of rows, with at most \(D^L\) choices, and the corresponding determinant of \(B\) is at most \(L!D^{L^2}\).

Assign these reserved levels the \(L\) strings with at most one negative sign, the others arbitrarily. For each permutation \(\sigma\) of the reserved levels numbered \(0,\ldots,n\), give the all-plus string to \(\sigma(0)\) and the string negative at \(i\) to \(\sigma(i)\). The unnormalized overlaps are \(b_i-2d_i(\sigma(i))\) with \(b_i\) independent of \(\sigma\). The alternating sum over permutations of their **product** is exactly \((-2)^n\) times the determinant of the reserved rows, by expanding a determinant with first column one and subtracting its multiples. Some permutation thus attains an absolute product at least \(2^n/L!\) times that determinant modulus. Divide by \(D^n\). Each normalized overlap has modulus at most one, so each is at least the absolute product in modulus. All additional logarithmic costs are \(O_A(t^6+t^2\log t)\). This proves (J25). The construction of an assignment can always be made measurable by finite enumeration.

## 4. Protecting the labeling through all joins — **proved**

First use the physical components of CURVATURE §4. Let \(R_0\) be the first dyadic number at least \(t^P\), where
\[
                    P>10,\qquad P(1-\alpha b)>2 .
\]
For (J22) use the first dyadic number at least \(\exp(t\sqrt{\log t})\). In both cases \(R_0^b\gg R_0+t^8\). Initially keep only components of length \(n\le R_0\) with simple spectrum passing (J24), the second requirement of (J23), and (J26)'s lower test if in the small interval range. For assigning labels use (J25). The complement probability at a prescribed site, apart from the length test, is \(O(e^{-ct\log t})\) by §§2–3, conditionally on the nonfield data, since the component choices do not use the fields.

At each later scale \(R\), require the length test and (P11) at **every** spin in the initial component, together with simplicity on that parent. Drop its labels forever on any failure. In particular the current parent of any retained component has length at most \(R\). The initial and all later length failures at the prescribed site have total probability at most
\[
                 C\exp(-c p_g R_0^{1-\alpha b})
                         \le C e^{-ct\log t},                     \tag{J27}
\]
where \(p_g=1\) for (P1). Indeed the missing-cut bound at \(R\) uses a cut probability at least \(c p_g R^{-\alpha b}\), also under (J22). Sum over doublings as in (W12). All members of the initial component have **the same** parent length test. At any larger scale there are at most \(R_0\) field comparisons to check for a site in a successful initial component. Their total failure probability, summed over scales, is at most \(C R_0 e^{-(2R_0)^b/10}\) conditionally on the other data, counting comparisons only on length success. Simplicity holds almost surely. The proof of (P3) in CURVATURE §5 applies to this selection. Length events use the independent marks. Initial and later field test failures conditional on the remaining data use fields inside \(O(R)\) of the tagged site, taking a zero failure indicator when there is no length success to test. There is no independence requirement between different scales. The variances sum by the same triangle inequality, since the bounds \(p_R\) just obtained satisfy \(\sum\sqrt{R p_R}<\infty\) over dyadic \(R\) for fixed \(g\). This proves (J20).

On each initially successful component \(B\) fix numbers \(a_i\in[-1,1]\) so that
\[
              A_{R_0}=\sum_{i\in B}a_i T_{i,0}
     \quad\text{has simple levels separated by at least}\quad
                 \Delta=\frac{e^{-C_1 t^2}}{2D^3\sqrt n}.         \tag{J28}
\]
Indeed uniform independent \(a_i\)'s violate the separation for any pair with probability at most \(1/(2D^2)\), varying a coordinate of maximum difference in (J24). There are fewer than \(D^2/2\) pairs. One may choose the first rational vector in a fixed enumeration giving strict separation. For each bit assign the signs of (J25) to the eigenlines of this operator.

At any later successful scale put \(A_R=\sum_{i\in B}a_i T_{i,R}\). It lies in the parent component. Its distance to the original \(A_{R_0}\), extended by identities, is at most \(2 n e_{2R_0}<\Delta/8\) by (P11). The spectral subsets inside circles of radius \(\Delta/3\) around the original levels are well-defined with constant ranks (relative to the identity extensions) by a straight-line interpolation. Assign the original signs to these subsets. Each resulting sign operator \(Q_{i,R}\) is a Hermitian involution, and they all commute, also for different retained initial components. Indeed every \(A_R\) is built from the common commuting family of scale-\(R\) means. The change between consecutive retained steps satisfies
\[
            \|Q_{i,R}-Q_{i,R/2}\|
                \le C D n e_R/\Delta\le e^{-R^b/20}.             \tag{J29}
\]
For each circle the two resolvent norms are at most \(5/\Delta\). Integrate the resolvent difference and sum the \(D\) circles. The last inequality uses \(\log(D n/\Delta)=O(R_0+t^2)\). These estimates also hold with (Z12) in place of (P11).

At \(R_0\) one component unitary takes the original spins to the assigned signs, since every sign string was used once. On an unsuccessful component use the identity. At later scales align all the signs kept in the new component by the polar average of CURVATURE §6. Their total cost is at most \(R e^{-R^b/20}\), so both maps converge with the tails stated in §1 by that proof. Signs on the surviving sites converge by (J29). They are invariant since the cut actions converge at fixed times and the signs commute with the respective cut periods. The trace identity follows from conjugation. The overlap in (J25) is the initial trace pairing of the assigned sign with \(Z_i\), by the definition of \(d_i(p)\). Its subsequent changes sum to \(o(e^{-2t^8})\) by (J29). This proves (J21).

For a surviving bit, take the projection onto its plus sector. In (H2) use \(I=B\). If two labels belong to different sectors then the corresponding \(A_R\) levels are in different original groups, thus at least \(\Delta/2\) apart. It follows that some \(d_i\), \(i\in B\), differs by at least \(\Delta/(2n)\) at the new scale. So (H2) holds with a fixed positive constant for this component, even if arbitrarily small. Equation (H5) and the centrality statement in CENTER apply. This proves all claims for fixed parameters apart from the optional improved axis.

## 5. Simultaneous parameters and the axis on most sites — **proved**

For Theorem Z work in the bins \(u/2\le g\le u\) of PARAMETERS §6 and on compact \(s\)-ranges as there. Use \(\log(1/u)\) in place of \(t\) for defining \(R_0\), thresholds and estimates. The exponent for (J27) is \(1-b/s_0>0\) in (Z5), so we can fix \(P\) accordingly. For small \(u\) the effective initial kick is at most \(2u\), and the approximated fields have uniform laws modulo \(2\pi\). The length and field test failures have the bounds used in §4 above, replacing later tests by the simplicity and (Z8) tests at every scale including \(R_0\) on all members of the candidate component. Count (H1) as well if needed. Now (Z12) suffices for all comparisons. In (J21) using the bin value in the proof only improves the final inequality.

All initial tests on successful lengths are polynomial sign tests of degree sum \(e^{O(R_0)}\) in the rational approximants. This is immediate for (J26) from (M4), since each entry uses products of at most \(R_0+1\) entries of the period and the same denominators can be used in a row. For (J23)'s second line use (Z10), and for (J24) take the determinant of size at most \(4^{R_0}\) with common entry denominator as in CENTER §1. We do not have to count choices of the labeling, the separating vector, or even order the eigenvalues in the tests. As in (Z17), count rejected sites up to the cutoff \(R\le N^{1/4}\), enlarging the finite dependence distances by a fixed factor to include every member of the initial component. If an initial or later length test fails, no longer component has to be inspected. The counted signs through these scales have total degree sum at most \(N^{C} e^{C N^{1/4}}\). Above this cutoff all the later tests for members of components under consideration already hold eventually on the windows by (Z9)–(Z10), (H1), and the length events with \(|i|\le R^5\). This proves the density estimate simultaneously by (Z17) and (Z4). The deterministic arguments (J28)–(J29) and (H2)–(H5) require no further count of choices. Use the countable unions of PARAMETERS. This establishes the simultaneous version of (J20)–(J21).

Finally for the uniform example with polynomial \(R_0\), one may use the following choice in §3 whenever it is available. Apply the initial frozen-spin tests of SPECTRUM §4.1 within each initial component, with the neighbors taken there, and use (V40) at every site in the component. Declare it favorable only if every site passes, including the adjacent-activity exclusions. These components are much shorter than the all-time radius of (V25) for small \(g\). On a favorable component the signs of the initial means \(T_{i,0}\) already give a valid labeling. Indeed the controlled rotations and the polar alignment of SPECTRUM §4.2 apply to the whole component since \(R_0 g^{.2}=o(1)\). They conjugate all original spins to these signs. Every initial level of every \(T_{i,0}\) then has absolute value at least \(2g^{.04}\), with comparable bounds in the bins. The overlap is at least this lower bound. At subsequent successful scales the labels of (J29) agree with the signs of \(T_{i,R}\). To check this, these latter signs are within \(C g^{-.04}n e_{2R_0}\) of their initial values by the separated-sign bound, and (J29)'s signs are also within \(o(1)\) of the same initial ones. At scale \(R\) the two signs commute. Two commuting Hermitian involutions at distance less than two are equal by simultaneous diagonalization. This proves the required identity in the limit.

For precision the exponent \(1.03\) in the discarded probability in (V25) for the short volumes can be increased to \(1.0304\). The limiting discard in RESONANCE §C has exponent \(1.05-1/500-(\log 4)/80>1.0306\), while (C1), (C4) there and the two-direction bound have exponents above \(1.04\) after absorbing their logarithms. The additional exclusions in SPECTRUM §4.1 have exponents \(1.04\) and \(1.6\). The probability of any such initial discard in the component of a prescribed site, on the length test, is thus at most \(C R_0 g^{1.0304}\le C' g^{1.03}\) conditional on its bond data. In the simultaneous version use the trace-power and sector tests of SPECTRUM §4.3. Their constant-factor margins absorb the replacement of \(g\) by the bin value and of the kick by its rational approximation. Counting unfavorable components by their sites costs the stated factor \(R_0\) and uses the same (Z17) argument. For fixed parameters use the finite-range variance bound as in §4. A component failing just these optional tests can still use the arbitrary labeling of §3. This finishes the proof.

**Numerical.** verify_labels.py tests the padded slope and gap comparison, the commutator pencil and coefficient ratio, the separating linear combination and contour costs, the prefix order with near-equal weights, minor expansion, the alternating permutation identity, and use of disjoint pairs of levels and strings. The finite time and averaging comparisons, ranks and centrality checks also use verify_longtime.py, verify_rank.py and verify_central.py. These are finite checks only.

**Limitations.** The interval error in (T6) proportional to length prevents using (J23) at arbitrarily large initial scales with \(g\) fixed. The proof propagates the labeling of the retained finite components. It supplies no independent bit for an initial component that fails the tests or for one later abandoned in a join.

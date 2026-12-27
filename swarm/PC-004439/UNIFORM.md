# Complete localization on a common disorder sample

**Proved.** The conclusion of MASS, including the choice of a full family with positive overlap at every site, holds simultaneously in the uniform kick outside a sample-dependent set of Hausdorff dimension zero. Joint variation of the bond strength, tail exponent and field biases is possible as well. The proof addresses an obstacle to using PARAMETERS directly. An interval of length \(n\) has comparison polynomials of degree exponential in \(n\), whereas the failure estimate (A32) has negative log of order only a power of \(\log n\). Below, large intervals have to satisfy only a one-step implication, with very small probability of failure. All other tests of **all possible histories** reduce to a common set of comparisons on much smaller intervals.

## 1. The sample, families and quantifiers — **proved**

Take independent primitive uniforms \(v_e\) on \((0,1)\), \(u_e\) on \([1,2]\), and \(h_x^0\) on \([-\pi,\pi]\). The same draws are used throughout. In the two layers of NOTES §1 put
\[
 \zeta_e=-\log v_e,\qquad Y_e(\delta)=\exp(\zeta_e^{1/\delta})-1,
 \qquad J_e=\lambda u_e\exp[-Y_e(\delta)],\qquad g_j=g,\qquad
 h_j=h_j^0+\sum_{\nu=1}^b c_{j\nu}w_\nu .                         \tag{Z20}
\]
The real coefficients are deterministic with \(\sum_\nu |c_{j\nu}|\le1\). Allow \(b=0\), and use \(|w_\nu|<1\) otherwise. This realizes precisely the (A30) tail. Fix any \(0<\delta_0<\delta_1<1\).

**Theorem Z20.** There exists \(g_*>0\) for the open range \(0<g<g_*,\ 0<\lambda<1,\ \delta_0<\delta<\delta_1\). Choose any nonempty subset of the displayed parameters \(g,\lambda,\delta,w_\nu\) to vary, fixing the others in advance in the indicated ranges. Let \(d\) be the number of free parameters and \(p\) their vector. Almost surely the following hold for every \(p\) outside a set of Hausdorff dimension at most \(d-1\).

1. There is a trace-preserving automorphism and its inverse with the spatial decay of MASS §1 after a sample-, support- and parameter-dependent onset. The images \(Q_j\) of the sign generators are exactly conserved commuting spins with the product trace law. They may be chosen with \(\tau(Z_j Q_j)>0\) at every site.
2. The physical Heisenberg step \(\alpha_p\) has operator-norm Cesàro limits on every quasi-local observable, given by the diagonal projection \(E_p\) in those coordinates. For a local \(O\) the rate is \(O_{p,O,\mathrm{sample}}(1/N)\), and
\[
   (1-\alpha_p)^l B_{l,p}(O)=O-E_p O,\qquad E_p B_{l,p}(O)=0
                      \quad(l=1,2,\ldots).                         \tag{Z21}
\]
In particular \(\mathcal M_j\ge\tau(Z_jQ_j)^2>0\) for every \(j\).
3. The set of parameters where we give the conclusions can be covered by countably many compact sets on each of which \(p\mapsto E_p O\) and \(B_{l,p}(O)\) admit \(C^\infty\) extensions for every local \(O\). All fixed derivatives of the extensions have the same type of spatial decay. This last assertion is about restrictions, without choosing continuously varying label permutations.

One can use \(0<g<g_{\max}<\pi/2\) instead, if \(0<\lambda<\lambda_*\) with sufficiently small \(\lambda_*>0\), by MASS §8 as specified below. Each fixed parameter also has the almost sure statement independently by MASS. The dimension bound for each prescribed slice is proved on that slice. The theorem permits a nonempty exceptional set. It does not imply a statement simultaneously for arbitrary additive changes of the individual couplings.

## 2. A version of the finite tests — **proved**

Work on a compact parameter rectangle inside the domain, then exhaust by countably many such rectangles. For partitioning use common marks
\[
                \underline Y_e=\min_{\delta_0\le s\le\delta_1}Y_e(s).
\]
For \(\zeta_e\ge1\) this is \(Y_e(\delta_1)\), and otherwise \(Y_e(\delta_0)\). In particular the lower tail in (A31) holds with \(\delta_1\) at large \(y\). For each fixed \(p\) choose all partitions by these marks and condition on the full \(\zeta_e\) when leaving out the \(u_e\)'s at restorations. Only the upper bound \(e^{-Y_e(\delta)}\le e^{-\underline Y_e}\) is needed in (A39)–(A44), with the prefactor in (Z20) understood. Deterministic disjoint intervals still use independent data.

Take parameters (A37) with \(1<k<1/\delta_1\) and with the additional slack
\[
               1/a_0<\ell<\chi=k\theta-B_0                         \tag{Z22}
\]
for some \(\ell\). This is possible by taking \(\theta,a_0,a,a'\) sufficiently close to one in the indicated order and \(B_0\) small. Use the shifted resolutions
\[
             F_n=F_*+10[\log(n+2)]^k+\sigma,\qquad
             \tau_n=\exp[-\exp F_n],\qquad 0\le\sigma\le1.          \tag{Z23}
\]
Use \(F_*=0\) in the small-kick case and the large constant of MASS §8 otherwise. We will sample an independent auxiliary \(\sigma\) uniformly only to avoid fine threshold coincidences in §4. It is one scalar shared by all tests. It has no effect on the physical gates.

All the probability estimates (A32)–(A46) used below hold at every fixed \((p,\sigma)\) uniformly in \(\sigma\) and in the rectangle. For clarity, the new offset is bounded. The child-to-parent ratio \(F_{m_i}/F_n\le(a')^k\) eventually still holds since its limit is \(a^k<(a')^k\). In (A39) this only changes constants. The slack in (A45) can still use \(r_0=10(1-b')\), with \(b'\) from (A37). The fixed finite initial lengths are handled uniformly by the zero-kick comparison of MASS §5 or the product comparison in §8, using \(\sigma=0\) for the largest \(\tau_n\). These choices of \(g_*\) or \(\lambda_*\) only need the bounds throughout the stated ranges, including the fixed bounds for fields and for the common marks.

Write \(D_B\) for (A36)'s combined charge with its \(C_*\), and \(h_n=\log(n+2)\) as in MASS. At a multiple spectrum assign infinite charge. Choose a large **integer** \(C_2\) as in (A38)'s large-\(s\) proof so that
\[
                         \Pr(D_B\ge s)\le e^{-e^{s/4}}
                     \quad(s\ge C_2 n).                            \tag{Z24}
\]
At a parent of length \(n\) we need only the following implication, up to events of the probabilities stated here. Its partition is chosen as in (A39) with threshold \(y=\exp(b'_{\rm cut} F_n)\), where \(b'_{\rm cut}\) is the parameter called \(b\) in (A37), distinct from the number of biases. This depends on \(\sigma\) and the marks, never on \(p\).

* A missing boundary costs at most \(\exp(-2 n^{a_0})\), simultaneously in \(p\), by (A39).
* When the partition succeeds, require \(D_B<C_2 n\), and \(D_i<C_2 m_i\) for every chosen child of length \(m_i\). If \(D_B>0\), require with \(s=\lfloor D_B\rfloor\)
\[
    \sum_{i:D_i>0}\lfloor D_i\rfloor
       \ \ge\ c_* \max\!\left(r_0 h_n^k,\frac{s}{1+6/C_*}\right),
                \qquad c_*=1-1/(C_*\log2)>0.                      \tag{Z25}
\]
The probability at fixed \(p,\sigma\) of a violation **on partition success** is at most \(\exp(-c n^2)\) for large \(n\). Indeed apply (Z24) to all possible children with \(m_i\ge\lfloor n^a\rfloor/2\), and to the parent. The costs in (A40), (A42), (A43) and the preliminary test on \(\max A_i\) are all at most \(C\exp(-c n^2)\). By (A45), rounding down loses at most the stated fraction since each positive charge is at least \(C_*\log2>1\). The weaker error in §4.3 of MASS included (A39), which is being paid separately.

## 3. Histories described by the bottom comparisons — **proved**

Take \(R\) large dyadic and \(M=\lceil h_R^\ell\rceil\). Consider all deterministic intervals of length at most \(R\) within \([-R^6,R^6]\). Their number is at most polynomial in \(R\). All the partition requirements above for lengths \(n>M\) succeed simultaneously eventually almost surely by \(M^{a_0}\gg\log R\). By §4 below the second, parameter-dependent requirements including (Z25) hold eventually outside a parameter set of dimension at most \(d-1\). We explain first what is left after using them.

Define statements \(Q(B,s)\) for integer \(1\le s\le C_2 |B|\).

* At \(n=|B|\le M\) use the actual event \(D_B\ge s\).
* At \(n>M\) take the union over nonempty lists of disjoint deterministic subintervals \(B_i\subset B\) with lengths \(m_i\in[\lfloor n^a\rfloor/2,2\lfloor n^a\rfloor]\) and integer costs \(1\le s_i\le C_2 m_i\) satisfying (Z25) with \(s_i\) on the left, of the intersections of the statements \(Q(B_i,s_i)\).

The recursion is finite, for large \(M\). These events depend only on data on their own intervals and the common fixed parameters. If the one-step requirements hold on all larger nodes, then \(D_B\ge s\) implies \(Q(B,s)\). This is immediate by induction with the chosen positive-charge children since the right side of (Z25) is increasing in \(s\).

At each fixed \((p,\sigma)\) the **recursive** statements themselves satisfy
\[
          \Pr(Q(B,s))\le\exp[-c_0 h_n^\chi-s^\theta/h_n^{B_0}].     \tag{Z26}
\]
Use (A38) at the bottom. The induction step is precisely the independent list sum of (A46), with \(s_i\) the indicated integers, and no other error term. In detail the probability bound for one list of size \(j\) has negative log at least
\[
             c_0 j(a h_n/2)^\chi+2c_0 h_n^\chi+s^\theta/h_n^{B_0}
\]
using (Z25) and the choices \(C_*,c_0\) there. The first term pays for the \((C n^3)^j\) lists and the sum over \(j\). Independence here holds at fixed common \(\sigma\). There is no conditioning on partition success.

To preclude \(V(B)\le\tau_R\) at any of these intervals it now suffices to discard three events.
1. For \(n\ge\sqrt R\) discard \(Q(B,1)\).
2. For \(M<n<\sqrt R\) discard \(Q(B,\lfloor F_R-F_n\rfloor)\), omitting the test if its index exceeds \(C_2 n\) since such a charge is already excluded. Indeed \(D_B\ge F_R-F_n\ge c h_R^k\) would be necessary.
3. For \(n\le M\) discard the bottom comparison \(D_B\ge C_2 M\). Here \(F_R-F_n>C_2 M\) for large \(R\), since \(\ell<\chi<k\).

By (Z24), (Z26) and the number of intervals their union has probability at most \(C\exp(-c h_R^\chi)\) at fixed \(p,\sigma\). The key point is that the entire union, regardless of the number of lists and internal nodes, is a Boolean function of the following comparisons only:
\[
         D_I\ge s,\qquad |I|\le M,\qquad 1\le s\le C_2 M.           \tag{Z27}
\]
The indices in step 2 are independent of \(\sigma\) by cancellation. In particular no large-interval spectrum has to be resolved to decide these recursive events.

## 4. Parameter covers — **proved**

### The uniform-kick slice in result.json

For this slice there is a shorter, exact argument. Fix \(\lambda,\delta\) and the bias data, use \(Y(\delta)\) as the common mark and set \(\sigma=0\) in (Z23). Change parameter to \(v=\tan(g/2)\), bi-Lipschitz on the indicated closed kick range. Each kick is exactly
\[
                 \frac{(1-v^2)1-2ivX}{1+v^2}.
\]
The field and bond gates are constant. Thus each period on at most \(H\) sites is a rational matrix with common denominator and degree at most \(2H\). Skip §4.1 and use the polynomial identities through (Z29) in §4.2 on the **exact** matrices. There are no errors or uncertainty intervals. The discriminants and chord and velocity comparison polynomials are nonzero almost surely. In fact evaluate them at \(v=0\). The bare spectrum is simple almost surely, and every bare chord avoids each prescribed positive threshold almost surely by varying a differing field. Coordinate velocity differences there have moduli 0 or 2, and every threshold used here lies strictly between 0 and 1. For a determinant comparison one can use constant truth if the cleared polynomial is identically zero. The analytic expression at zero is only used to check these polynomial identities, even on rectangles away from zero.

At any of the sizes \(H\) used in §4.3 there are therefore at most \(\exp(C H)\) real roots of all the nonconstant boundary polynomials together. This includes all deterministic subinterval tests needed by the Boolean operations in §3. Between consecutive roots all the required tests have constant truth. A set satisfying the probability bound \(C e^{-cL}\) in §4.3 has length at most \(e^{-c L/2}\) eventually almost surely by integration, Markov and summability. Cover each of its at most \(2\exp(C H)+1\) interval or singleton pieces by an interval of length \(2e^{-c L/2}\). For any \(s>0\) the sum over sizes of the \(s\)-powers of these lengths is finite, since \(H=o(L)\) and \(\sum e^{-c' L}<\infty\) for every \(c'>0\). This proves the dimension-zero bound for the limsup directly, by dropping finitely many sizes at a time. Now use the list of sizes and fixed-parameter bounds in §4.3, followed by §5. This route needs neither randomization of thresholds nor a multidimensional covering theorem. The extra assertions on smooth restrictions, error rates and densities are proved in §§6–7.

### Setup for several parameters

Here are details justifying application of (Z3)–(Z4) to the preceding sets. Use a comparison size \(H\), with the intervals involved of size \(\le H\) and the integer thresholds \(\le C_2 H\). Allow at most \(\exp(C H)\) such intervals and comparisons before applying arbitrary Boolean operations. The set of parameters satisfying the comparisons' designated Boolean condition has an **upper cover by a set** whose boundary is contained in the zero sets of nonzero real polynomials of total degree sum \(\le\exp(C' H)\), including the faces of the parameter rectangle. At each fixed parameter the probability of including it in excess of the required set is \(\le\exp[-\exp(cH)]\), integrating over disorder and \(\sigma\). This assertion concerns the comparisons below, including tests of \(G\) at \(\tau_H^2\) and \(V\) at \(\tau_H\). Choices among finite lists based on the sample and \(\sigma\) but independent of \(p\) are allowed. We bound all possible individual comparisons before any such selection.

### 4.1. Unitary approximations

Let \(\epsilon_H=\exp[-\exp(C_5 H)]\) with a sufficiently large fixed \(C_5\). Uniformly on the rectangle, approximate the gates to operator error such that each full interval period has error \(\le\epsilon_H^5\), by exactly unitary matrices rational in \(p\) with nonvanishing common denominator and degrees \(\le\exp(C_6 H)\). Here is a construction.

* Keep the factors in \(h_x^0\) exact. In a bond with \(\zeta\ge1,\ \zeta^{1/\delta_1}\ge 2 C_5 H\), replace its strength by zero. Its error is smaller than \(\epsilon_H^{10}\) for large \(H\).
* On remaining bonds the function \(v(s)=\zeta^{1/s}\) is analytic about the exponent interval in a complex tube of radius \(H^{-C_7}\), with \(|\operatorname{Im} v|<\pi/4\), for a sufficiently large \(C_7\). Indeed \(\operatorname{Re}(1/s)\) is bounded above and bounded below by a positive number there. For \(\zeta\le1\), \(v\) and \(v\log\zeta\) are bounded, while for \(\zeta>1\) they grow at most polynomially in \(H\) by the cutoff. Use \(v'=-v\log\zeta/s^2\) and decrease the radius. Consequently \(\exp[1-\exp(v(s))]\) is bounded in modulus by \(e\) in this tube. The Laurent approximation in PARAMETERS §3, after affine scaling of the rectangle side, with ellipse parameter \(1+cH^{-C_7}\), gives real polynomials to precision \(\epsilon_H^{10}\) with degree at most \(\exp(C H)\). If \(\delta\) is fixed use the exact real amplitude.
* Multiply by \(\lambda u_e\), then use the tangent approximation of PARAMETERS §3 on the polynomial angles, the kick and the biases. Angles to approximate have absolute value \(\le2+o(1)\), so the Taylor series of \(\tan(x/2)\) on \(|x|<\pi\), bounded on \(|x|=5/2\), suffices with degree at most \(\exp(C H)\). A real result \(q\) is used as \([(1-q^2)1-2iqP]/(1+q^2)\) for the corresponding Pauli product \(P\). Composing polynomial degrees and using common gate denominators for the products still costs just \(\exp(C_6 H)\). The desired errors follow by telescoping.

### 4.2. Comparisons and their boundaries

Use the elementary symmetric formulas on roots \(z_i\) of the approximated period. Outside its multiple locus, the local levels and velocities have continuous local labels. Velocities are the expectations of \(Z_x\) in the eigenstates, computed by (A35) on the approximant using the artificial right twist \(\exp(-it Z_x)\) at \(t=0\). Thus no parametric derivative of an approximation is needed. For the chord threshold \(b\) a zero test is
\[
                   \prod_{i<j}[(z_i-z_j)^2+b^2 z_i z_j]=0.
\]
For equality of a coordinate velocity difference in modulus to \(b\), use the product over pairs of
\[
       [a(z_i)z_j P'(z_j)-a(z_j)z_i P'(z_i)]^2
                      + b^2[z_i P'(z_i)z_j P'(z_j)]^2,              \tag{Z28}
\]
where \(P\) is the characteristic polynomial and \(a\) its coefficient derivative in that twist. At simple spectrum the zeros are exactly the stated equalities by (A35). These products are symmetric and have degree at most \(\exp(C H)\) after symmetric reduction and clearing common denominators, by the weight bound in (A34). Use squared modulus to obtain real polynomial zeros. Include the discriminant for multiplicities.

To evaluate \(D_I\ge s\), first determine the largest group size \(j\) of (A36) from the pairwise coordinate comparisons at \(\tau_{|I|}\), by testing membership of subsets. If \(s\le C_*\log j\) the inequality holds automatically. Otherwise compare \(V(I)\) to
\[
                  \exp[-\exp(F_{|I|}+s-C_*\log j)] .                \tag{Z29}
\]
We need only the pair comparisons for the at most \(2^{|I|}\) possible values of \(j\). Any permutations of local eigenlabels leave the resulting statements unchanged.

For the upper cover include outright all points where any approximant gap is \(\le2\epsilon_H\). Away from these the original gaps exceed \(\epsilon_H\) and the aligned eigenvalues and their coordinate velocities differ from the approximants by less than \(\epsilon_H^2\), by the isolated-line estimate in (W14). Include also any point where an approximant pairwise comparison quantity is within \(\epsilon_H\) of a threshold used above. Otherwise take the specified Boolean event evaluated on the approximants. The inclusions for uncertainty use the same zero tests with shifted thresholds. Away from all these polynomial zeros the truth values are locally constant, sufficient for the proof of (Z4) since grid cubes are connected. Almost surely the zero tests used here are nontrivial polynomials. At one fixed point of the parameter rectangle the approximants have simple spectra by (W10)–(W11), conditional on all nonfield data, as the independent \(h_x^0\) are retained exactly. Fixed positive small gap thresholds also have probability zero of equality there. For example in the leading substitution of (W10) the roots have different weights, so none of the factors for such a threshold can vanish identically in the field phases. The other thresholds avoid equality there almost surely by the auxiliary continuous \(\sigma\). Take the countable intersection over all required sizes, intervals and rectangles.

At fixed \(p\) the probability of the small-gap inclusion is at most \(\exp[-\exp(cH)]\) by (W10)–(W11) as in (W9), taking \(C_5\) large. For the remaining inclusions, the approximants on any deterministic interval are independent of \(\sigma\). All thresholds in (Z29), \(\tau_{|I|}\), \(\tau_H\), \(\tau_H^2\) are monotone in \(\sigma\) with absolute derivative at least \(\exp[-\exp(C_8 H)]\) with \(C_8<C_5\), since the exponents of the outer exponential use \(F_j=O(1+[\log(H+2)]^k)\) and \(s\le C_2 H\). Thus each uncertainty interval has probability at most \(2\epsilon_H\exp[\exp(C_8 H)]\) by the mean value theorem. Taking all intervals, roots, coordinates, \(s,j\) costs at most \(\exp(C H)\). This proves the upper-cover estimates. It is essential here to union over deterministic data locations before using the random partitions. No independence after a \(\sigma\)-dependent choice is asserted.

### 4.3. Using the covers at their own scales

The proof of (Z4) applies to any of these covers by their boundary property. If the expected volume is \(\le C e^{-cL}\), its volume is \(\le e^{-c L/2}\) eventually almost surely provided these latter bounds are summable. If \(H=o(L)\), the proof following (Z4) with grid width \(\exp(-cL/4)\) gives limsup Hausdorff dimension at most \(d-1\), whenever \(\sum e^{-c' L}<\infty\) for every \(c'>0\). Use the following scales.

* For (Z25), the two caps and simplicity on partition success at lengths \(n>M\), use \(H=n,\ L=n^2\). Union over all intervals of that length in the window. Their polynomial count in \(R\) is \(\exp(o(n))\) since \(n>M\gg\log R\). The sums over pairs \(R,n\) converge because \(\log R=O(n^{1/\ell})\). The test on the child caps and parent is decided by the integer flags of §4.2.
* For the union of bottom-history tests in §3 use \(H=M,\ L=h_R^\chi\) by (Z26) and (Z24). All of (Z27) involves only \(\exp(O(M))\) deterministic locations and tests. This is where (Z22) is used.
* For \(G(I)\le\tau_R^2\) while \(V(I)>\tau_R\), on any interval of length at most \(R\), use \(H=R,\ L=R^2\). The fixed-parameter estimate is at most \(C^R\tau_R\) per interval by (R7), much smaller than needed since \(k>1\).
* For failure of the overlap determinant bound in MASS §7.1 use \(H=R,\ L=R^3\). Its finite matrix of principal-minor sums in (M4) is a polynomial in entries of the interval period of degree at most \((R+1)(R+2)/2\). Replacing by the approximant changes the determinant by at most \(\exp(C R^3)\epsilon_R^5\), using the determinant expansion and the unitary product bound, using \(\binom{2^R}j\le 2^{Rj}\) for \(j\le R+1\). Enlarge the failure threshold \(e^{-R^6}\) to \(2e^{-R^6}\). The same probability \(C\exp(-c R^3)\) follows by (W11) on the approximant with exact \(h_x^0\), as in §7.1 of MASS. A single squared-modulus threshold test per interval suffices after clearing denominators. If such a polynomial comparison is constant in the parameters, simply use its constant truth value.

Thus the exceptional union has dimension at most \(d-1\) for almost every joint sample and \(\sigma\). By Fubini, for almost every physical sample a full measure of choices of the harmless offset work. Keep any one. The gate functions, and hence the conclusions about physical time averages, contain no such offset.

## 5. Passage to the line and the label assignments — **proved**

Use the dyadic components of MASS §6 with the common marks \(\underline Y\), cutting at \(y_{2R}\), where \(y_R=\exp(h_R^{k_1}),\ k<k_1<1/\delta_1\). For each \(R\) all components are finite almost surely, and every fixed finite interval is eventually in one component independent of \(p\). The probability bound for excessive length in MASS §6 holds with common marks. By a union bound in the polynomial windows, for all sufficiently large scales every component meeting \([-R^5,R^5]\) has length at most \(R\). It is contained in the larger tested window. By §§3–4 its minimum gap is at least \(\xi_R=\tau_R^2\), and it passes the determinant-based overlap test of MASS §7.1. This holds eventually for every \(p\) outside the exceptional set, with onset possibly depending on \(p\).

At a given scale set aside a failed length, gap or determinant test as a failure of that component. Use (A47) since the restored amplitudes are bounded by \(C e^{-y_R}\) and \(\exp F_R=o(y_R)\). The construction of both basis maps of MASS §6 thus works on the whole line simultaneously for the indicated parameters. It gives the same spatial error \(\le C|I|\exp[-\exp(c(\log r)^{k_1})]\) eventually for norm-one operators supported on a fixed interval \(I\). For the positive overlaps use the maximal intervals of MASS §7.2. The needed finiteness assertion now follows directly. A candidate covering a fixed \(x\) and assigned at scale \(R\) strictly above the chosen initial scale has an owner \(i\) with \(|x-i|\le R\) and a failure at \(R/2\). For large \(R\) this contradicts eventual window success at \(R/2\). Nesting gives the same locality check for the inverse permutation. The assigned overlaps \(\ge e^{-2R^6}\) exceed the later matching losses for each maximal element when the initial scale is chosen sufficiently large. Thus the positive overlaps and all the conclusions of parts 1 and 2 follow by the basis and difference-equation arguments of MASS §6 and TRAIN §4. Here is a verification of the latter argument together with its smooth version.

## 6. Smooth restrictions of the limiting projection and inverses — **proved**

For a fixed rectangle and a fixed good sample and offset, take the increasing compact sets of parameters for which, for every \(R\) from a specified dyadic scale on, all the relevant component gaps and determinant moduli in §5 are at least their thresholds. Start after the common length tests hold. These are closed conditions by continuous dependence of the spectra and coefficients, with components fixed throughout the rectangle. Their union contains the complement of the exceptional set. All the conclusions in §5 use only these eventual successes.

Let \(I\) be fixed and take a sufficiently late scale on the chosen compact set so \(I\) lies in a single child. On the component period \(U_R\) at the next scale write \(P_j,z_j\) for the simple eigenprojections and eigenvalues. For \(l=0\) use the pinching \(F_{0,R}(O)=\sum_j P_j O P_j\). For \(l\ge1\) use
\[
               F_{l,R}(O)=\sum_{i\ne j}
                   (1-z_j/z_i)^{-l} P_i O P_j .                    \tag{Z30}
\]
In the old product obtained by making the preceding cuts, exactly the corresponding child formulas tensored with identities result. Indeed the gap of the old product is at least \(\xi_R/2\) by perturbation on the good set. In its product basis a nonzero entry requires equal spectator labels, so the spectator ratio cancels. Pinching has the same reduction.

Every fixed real parameter derivative of an individual gate on a slightly larger rectangle is bounded uniformly in its disorder data. For a bond with \(\zeta\le1\), all derivatives of \(\zeta^{1/\delta}\) are bounded because \(\zeta^{1/\delta}|\log\zeta|^s\) is bounded for fixed \(s\). For \(\zeta>1\) differentiation of \(J\) gives \(\exp(-Y)\) times factors of at most polynomial growth in \(1+Y\) at each fixed order, using \(\zeta^{1/\delta}=\log(1+Y)\). Thus at a bond being restored the angle and all these derivatives are bounded by \(C_s e^{-y_R/2}\) as long as the larger rectangle stays inside the common exponent range. The site coefficients are bounded as well. For derivative order through \(s\), the period matrices on at most \(R\) sites have derivatives \(\le C_s R^s\) by the product rule. The difference of old and new matrices has derivatives \(\le C_s R^{s+1} e^{-y_R/2}\) by telescoping individual restorations. For zeroth order the bound without the half in the exponent also holds.

We give the details controlling differentiation at small gaps. On the open region of parent gaps \(>\xi_R/2\), take fixed circles around the eigenvalues at the point of calculation of radius \(\xi_R/8\). They isolate matched levels of the new and old matrices. Each resolvent along them has norm \(\le C/\xi_R\) by normality. Derivatives at the point are computed with the contours fixed in a neighborhood. Differentiating an inverse once inserts the matrix derivative between two resolvents. Repetition gives a finite number depending on \(s\) of products with at most \(s+1\) resolvents, and the difference between old and new expressions can be taken by telescoping each product and using the resolvent identity. Integration gives the bounds
\[
 \begin{array}{ll}
 \|\partial^\mu P_i\|,\ |\partial^\mu z_i|
                       &\le (C_s 2^R R/\xi_R)^{C_s},\\
 \|\partial^\mu (P_i-P_i^0)\|,\ |\partial^\mu(z_i-z_i^0)|
                       &\le (C_s 2^R R/\xi_R)^{C_s}e^{-y_R/2},
                     \qquad |\mu|\le s,                             \tag{Z31}
 \end{array}
\]
where 0 denotes the matched old level, using \(z_i={\rm Tr}(U_R P_i)\). The first line holds for both. Extra factors \(2^R\) allow the trace cost. The elementary difference of reciprocal powers at distances at least \(\xi_R/4\) and the product rule now give, for any fixed \(l,s\), the same second bound with \(C_{s,l}\) and a factor \(\|O\|\) for each derivative of \(F_{l,R}(O)-F_{l,R/2}(O)\). Indeed the sums in (Z30) have at most \(4^R\) terms. This holds independently of local relabelings since the sums are invariant under them. The factor preceding \(e^{-y_R/2}\) is \(\exp(o(y_R))\).

To extend smoothly, multiply each such difference by a smooth cutoff equal to one on the compact set, supported within distance \(c\xi_R/R\) of it. Here and for the initial term use a neighborhood inside the slightly larger rectangle. The gap condition needed for the displayed bounds holds there since the period is \(O(R)\)-Lipschitz in the parameters, and isolated simple eigenvalues of a unitary can be followed in their disjoint disks under smaller changes by (W13). One may convolve the indicator of the half-radius neighborhood with a nonnegative smooth function of integral one supported in a ball of a quarter of the radius, rescaled from a fixed such function. The derivative bounds are \(C_s(R/\xi_R)^s\) by differentiating this convolution. Set the resulting terms to zero outside the cutoff support. The initial finite expression can be handled in exactly this way at its own gap scale. For all large \(R\), the cutoff differences and every fixed derivative through order \(s\) now have norms \(\le \|O\| e^{-y_R/3}\). The series converges with all fixed derivatives, by uniform summability and termwise integration of the derivatives. At distance \(r\), keeping terms through the last scale \(R\le r\) gives the spatial estimate of §5 on every local unit ball after an onset.

On the compact set the series telescopes. The pinching limit is \(\mathcal W\mathcal D\mathcal W^{-1}\) by convergence of both basis maps. The limiting Heisenberg step fixes its image and (Z30) gives (Z21) since the finite steps converge on every observable for each fixed power and all maps in this passage are contractions (or powers of a difference bounded by \(2^l\)). For the normalization use convergence of the pinching maps on the converging sequence \(F_{l,R}(O)\), by contractivity. Taking \(l=1\) and telescoping gives the \(1/N\) error for local \(O\). Extend convergence in norm to every quasi-local \(O\) by density and contraction. Every invariant observable equals its own pinching limit. This proves the assertions, including the precise sense of simultaneous smoothness.

## 7. Simultaneous densities in the small-kick case — **proved**

One can keep the additional estimates
\[
 \begin{split}
 \overline{\rm dens}\{i: Q_i\ne{\rm sgn}\,E_p Z_i
                    \ \text{or}\ \tau(Z_i Q_i)<c g^{.04}\}
                                              &\le Cg^{1.03},\\
 \overline{\rm dens}\{i:\|Q_i-Z_i\|>C g^{5/8}\}
                                              &\le C(1+\log(1/g))g^{1/8}
                                                                    \tag{Z32}
 \end{split}
\]
for the same complete family with strictly positive overlaps **everywhere**. The upper densities use centered intervals. This part uses the short-box calculation in NOTES §2 and the finite comparison of RESONANCE and SPECTRUM, independently of the DHH expansion. It costs at most another exceptional parameter set of the same dimension. Part 3 of the theorem concerns the intrinsic projection and inverses, so the choice of signs in (Z32) does not affect its compact sets.

Use small dyadic bins \(u/2\le g\le u\) as in PARAMETERS §6, and the first dyadic \(R_0\ge\exp[(\log(1/u))^{\eta_0}]\) with \(1/\chi<\eta_0<1\). In each bin use this initial scale in §5. At a maximal interval assigned at \(R_0\), prefer the initial signs of all finite spin means if
* every absolute spin expectation on the component in every eigenstate is \(\ge c_1 u^{.04}\), and
* the vectors of signs are distinct on different levels.

Here \(c_1>0\) is a small numerical constant. The signs then give a labeling, and each overlap is at least \(c_1 u^{.04}\) by the tracial pairing. Thus this choice satisfies the determinant-based overlap requirement. From \(R_0\) onwards the matched bases change each spin and its pinching by less than any fixed power of \(u\) in total. As in MASS §7.3, by the crossed sign estimate or spectral calculus with the gap at zero, the limiting label \(Q_i\) and \({\rm sgn}\,E_p Z_i\) are within distance less than two and commute, so agree. If also the spin mean at \(i\) in that initial box is within \(C u^{5/8}\) of \(Z_i\), its sign has the same bound with a larger constant, by the spectral gap of \(Z_i\).

To count exclusions for a site \(i\), reject it for a component test failure of §5 at any scale \(R\ge R_0\) at any point within \(2R\) of \(i\). This is sufficient to charge all cases where its maximal interval is assigned later than \(R_0\), by the owner argument of §5. For the first bound in (Z32) reject it also for a failure of either initial sign condition anywhere on its component. For the second bound include additionally the initial mean-distance test at \(i\), with a sufficiently large constant.

Here are polynomial tests for an upper count uniform in the parameters. For a growing dyadic spatial radius \(N\), take \(H=\lfloor N^{1/4}\rfloor\) and count these events only through \(R\le H\). Compute them with the rational unitary approximants of §4.1 at precision \(\epsilon_H^5\). For length failures the marks are exact and one stops immediately. On components within the length limit, use the following enlargements.
1. Reject gaps below \(2\exp[-2\exp(F_*+10 h_R^k)]\), and determinant moduli below \(2e^{-R^6}\), counting equality as well. The chosen gap threshold here dominates the required one for **all** \(\sigma\). Reject absolute spin expectations at the initial scale below \(2c_1 u^{.04}\), including equality. Check distinct signs directly. For the additional mean test reject when the trace power of (Z15) on the approximant exceeds the bound in that equation.
2. For large \(N\) at fixed bin, this counts all actual rejections after adjusting the constant on the physical mean-distance test. Indeed the perturbation bounds in §§4.1–4.2 apply with the minimum gap of the retained components, since \(F_H=o(H)\). The determinant error is as in §4.3. At \(R_0\) the error in the pinching tends to zero uniformly on the retained gap event by (W14), and signs of the expectations cannot change. The trace root dominates the norm. Thus an accepted site meets the original tests, with room for the change of the norm-test constant.
3. The fixed-parameter probabilities of the enlarged length, gap and determinant failures at one position and scale \(R\) are bounded by \(C e^{-c h_R^\chi}\) uniformly in large \(H\ge R\). For the gap test compare to the physical gap threshold with the factor 2 increased to 3. Use (A38) with \(\sigma=0\) and the deterministic interval union of MASS §6, then (R7) with the enlarged gap threshold, which just multiplies its error by 3. For the determinant use (J26) as in §4.3. Thus even after multiplying by \(4R+1\) and summing \(R\ge R_0\) the cost is smaller than every power of \(u\) as \(u\downarrow0\). For the initial sign conditions the failure bound for a tagged component is \(C R_0 u^{1.0304}\le C u^{1.03}\). Indeed the approximant has a common kick in \([u/4,2u]\), independent uniform field phases conditional on the nonfield data, and length \(\le R_0\ll (2u)^{-1/500}\). Apply the finite argument in MASS §7.3 using (V40)–(V41) and the exponent check in LABELS §5. It gives separated signs and distinct sign strings at the indicated thresholds by choosing \(c_1\) small. For the additional test use (Z15)–(Z16) with the shorter component, giving \(C(1+\log(1/u))u^{1/8}\).
4. The full truncated count uses polynomial boundaries of total degree sum at most \(N^C\exp(C H)\). For sign comparison of one expectation to a constant \(t\), the symmetric product over roots of \(a(z_i)^2+t^2 z_i^2 P'(z_i)^2\) suffices for its absolute value. On simple spectra away from equality and zero, distinctness of the sign strings is locally constant. The zero polynomials are nontrivial for the random data, as before by testing one parameter and varying \(h_x^0\), using the limit of each coordinate velocity to a sign in (A34)–(A35) and \(0\le t<1\). The trace-power condition is rational by (Z10), on the simple spectrum. Threshold polynomials that are identically constant in \(p\) for this last rational comparison require only the constant truth decision on that locus. The determinant and length tests were handled in §§4–5.

Each counted indicator through \(H\) depends only on the independent inputs within \(4H+4\) of the specified site. For each parameter, (Z17)'s coloring and exponential Markov calculation therefore cost \(C N^{1/4}\exp(-c\varepsilon^2 N^{3/4})\) for exceeding the respective probability bounds by a fixed \(\varepsilon>0\). The grid argument of (Z4) now applies to each count, using the degree bound in item 4. The higher scales \(R>H\) pass all the required component tests eventually at distances \(\le N+2R\le R^5\) by §5. Thus the actual rejection fractions obey the same bounds in the limit on the dyadic spatial sequence, for every parameter outside an exceptional set of dimension \(\le d-1\), taking countably many rational tolerances and bins. Interpolate monotonically using the actual all-scale rejection counts, losing at most a factor two. This proves (Z32).

**Numerical.** verify_uniform.py tests the two polynomial identities for thresholds, charge decisions, perturbation and offset estimates, the common mark and analytic approximation, the recursive union on small nested lists, exponent inequalities including (Z22), and the values and first two derivatives of the matched finite maps. Its .out file includes comparisons of a dynamic count with direct enumeration. The grid, trace-power, label and matching checks are in verify_parameters.py, verify_cover.py, verify_signs.py and verify_mass.py. No finite set of samples is used to infer a Hausdorff dimension.

**Scope.** This conclusion gives simultaneity on the complement of a small set in the chosen parameter coordinates. It does not assert that the exceptional set is closed or empty, or that one can continue a chosen eigenbasis smoothly through it. The common marks retain the heavy tail at every parameter. The proof does not pass to the endpoint \(\delta=1\) by continuity.

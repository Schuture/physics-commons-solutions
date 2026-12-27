# Leading laws for the iid weak-bond dynamics

**Proved.** The rare bonds in (N1) determine joint leading laws of the spin fluctuations, the position reached by an operator, and the entropies across a cut. A finite-volume estimate on products of quasienergies supplies the phase averages. In particular one can obtain Gaussian fluctuations about a strictly positive infinite-time spin memory in a single localized chain. Here Gaussian refers to the normalized **time distribution**, conditional on the disorder. This appendix sharpens MOTION for its specific law. It is independent of the proof of the main phase in MASS.

## 1. Statements — **proved**

Use (N1), including the optional replacement with probability \(1-p\), and the coordinates and conventions of MOTION. Fix the cut \(0,1\), use site 0 for the spin measurement, and let \(N\to\infty,\ T=\log\log N\). Delete all links of height \(Y\ge T\). Write \(C_T\) for the component at 0, \(L,R\) for its site counts left and right of the cut (0 on the left), \(m=\min(L,R),\ n=L+R,\ d=2^n\). For an integer \(t\) chosen uniformly from \(0,\ldots,N-1\), write \(\mathbb E_t,\Pr_t\) for the empirical mean and proportion on a given sample.

**Theorem O.** The following limits are in probability over disorder. Along \(N=\lceil\exp\exp(2^l)\rceil,\ l\to\infty\), they hold almost surely over disorder. Vanishing in time probability means the fraction of times violating any fixed error tolerance tends to zero in that mode. The denominators involving \(m\) are used when \(m>0\), which occurs with probability tending to one and eventually on the indicated subsequence.

1. Put \(A=\mathcal W^{-1} Z_0=\sum_F X_F a_F\) in tracial \(L^2\) as in (N6) and let
\[
  \kappa=\sum_{F\ne\varnothing}\int |a_F(x)|^4\,d\nu(x),
  \qquad D(t)=C_{Z_0}(t)-{\cal M}_0.
\]
Then \(0<\kappa\le1\) almost surely and
\[
     d\,\mathbb E_t D(t)^2=\kappa+o(1),\qquad
      \sqrt{d/\kappa}\,D(t)\ \longrightarrow\ {\cal N}(0,1)          \tag{O1}
\]
in distribution under the empirical time law, including convergence of each fixed moment. In particular this is a statement about the same dynamics at every sampled time. The disorder is not resampled in the average.
2. For each fixed \(0<\xi<\alpha\), in time probability
\[
 \sup_{|j|> T^\xi}\left|
   \frac{\|[\beta^t(Z_0),Z_j]\|_2^2}
        {2(1-{\cal M}_0)(1-{\cal M}_j)}
                 -{\bf1}_{\{j\in C_T\}}\right|\ \longrightarrow\ 0 .  \tag{O2}
\]
3. Start with any fixed spatially periodic pure product state, including any common pure spin or the Néel state. There are deterministic \(0<h_\infty\le h_q\le\log2\), continuous in \(q\in[1,\infty]\) for the compactification by \(1/q\), such that in time probability
\[
            \sup_{1\le q\le\infty}
              \left|S_q(t)/m-h_q\right|\ \longrightarrow\ 0 .          \tag{O3}
\]
Here \(h_q\) is the Rényi entropy per site of the **initial label probabilities**, computed by the limit of finite-component expectations in §5. In particular it includes dependence on the spin orientation and the parameters without a random-phase postulate.

For instance, if \(E_-,E_+\) are independent exponentials of rate \(p\), one joint distributional limit under disorder and the choice of \(t\) is
\[
 \frac1{T^\alpha}
 \left(L,R,-\log \mathbb E_t D(t)^2,S_q(t)\right)
      \ \Longrightarrow\
 \left(E_-,E_+,(\log 2)(E_-+E_+),h_q\min(E_-,E_+)\right).             \tag{O4}
\]
Indeed, with \(v=pT^{-\alpha}\), \(L\) and \(R+1\) are independent geometric variables on \(1,2,\ldots\) of success probability \(v\). This uses disjoint bonds. Rescaling their tails gives the exponentials. Equations (O1), (O3) then give (O4), since the scaled counts are tight and \(0<\kappa\le1\) is fixed per sample. The two leading laws on the right involve the sum and the minimum of the **same** lengths.

## 2. An interval suited to the observation time — **proved**

Use \(\alpha<a<b<1,\ a+b<1+\alpha,\ L_T=\lceil T^a\rceil\) as in MOTION §2. With probability tending to one,
\[
 \begin{gathered}
     n\le L_T,\qquad m\ge T^{\alpha-\zeta}\quad(0<\zeta<\alpha),\\
   Y_e<T-T^b\ \text{internally},\qquad
   Y_e>T+T^b\ \text{on both boundary links}.                         \tag{O5}
 \end{gathered}
\]
For fixed \(\zeta\) the failures are summable along the subsequence of §1. Use geometric tails and a union bound on heights in \([T-T^b,T+T^b]\) within distance \(L_T+1\) of 0, costing \(O(T^{a+b-1-\alpha})\). All subsequent high probability estimates here have the same summability on that subsequence or hold eventually almost surely. This convention does not presume uniformity in a continuum of \(T\)'s.

Cutting the two boundaries in (O5) through time \(N\) costs
\[
                    \delta_T=C N\exp[-\exp(T+T^b)]                  \tag{O6}
\]
in vector norm, and \(2\delta_T\) on norm-one observables, by telescoping. It has \(N\delta_T\to0\), and even \(d^k N\delta_T\to0\) for any fixed \(k\). We work with the isolated component and pass back to stabilized thermodynamic observables. To label its eigenvectors, take the last dyadic \(S\le T\) and, if necessary, group the basis at \(S\) inside \(C_T\), matching and aligning as for (N5). The spacing lower bound \(s_{L_T}\) in (W9) holds there except with probability \(C\exp(-c L_T^2)\) on \(n\le L_T\), conditional on bonds and marks. The deviation throughout restoration is at most \(C L_T\exp(-e^S)\). Therefore the relative basis correction is \(\le C\exp(-c e^{T/2})\). Use \(W_T\) for this matrix on \(C_T\). By (N5) the basis in either direction on an operator supported there, leaving the exterior as identity in the finite calculation, agrees with the infinite basis up to
\[
                          C n\|O\|\exp(-c e^{T/2}).                 \tag{O7}
\]
This means a difference of **images** of the operator. In particular the comparison of the squared norms of the diagonal parts has this error for each norm-one operator. The much smaller error (O6) will be used for large times. We never multiply (O7) by \(N\).

By MOTION §6.3 both \(W_T\) and its inverse have product expansions across the central edge with sum of products of operator norms bounded by a sample constant. The extra non-dyadic join costs at most \(1+4^n C\exp(-c e^{T/2})\). For any accuracy the matrices can also be approximated uniformly in large \(T\) by unitaries of bounded operator Schmidt rank at that edge. Omit only the crossing corrections after a sufficiently large fixed scale. Their operator norm errors have arbitrarily small sum, and all kept later gates lie to one side or the other. The bound on rank can be random but is independent of \(T\) once the accuracy and sample are fixed.

## 3. Higher products of eigenvalues — **proved**

For every fixed positive integer \(k\) let the list consist of all degree-\(k\) products of the \(d\) eigenvalues, indexed by unordered multisets with repetitions allowed. The assertion is that with probability tending to one as above the minimum chord separation **between different multisets** is
\[
                  >\rho_T=\exp[-\exp(T-T^b/2)].                     \tag{O8}
\]
The \(k=2\) case is closely related to (N9). Even though the determinant of the step is fixed, the differences of exponents here have total sum zero.

### 3.1. Boundary transitions of the witness in MOTION

Use the witness of MOTION §3.1 on \(l=n-1\ge2\) old sites. Write \(D=2^l\), \(z_i=e^{-i\phi_i}\) for its levels, \(P_{ij}=\langle i|Z_l|j\rangle\). The old list (N8) and the diagonal entries \(P_{ii}\) have respective separations at least \(\eta=\exp[-\exp(C_g l)]\). We can also require \(|\sin(2J_j)|\ge\eta\) at every old bond, increasing \(C_g\), since each bond there was chosen to be a fixed small multiple of the fourth power of a lower gap bound with negative log at most exponential in \(l\).

We need edges of appreciable size in the matrix \(P\). First the graph on the old levels with edges \(|P_{ij}|\ge\mu,\ i\ne j\), is connected for \(\mu=\exp[-\exp(C'_g l)]\) with a suitable constant. Here is a quantitative argument. A nontrivial spectral projection \(Q\) onto a union of disconnected components would commute with \(U\) and have \(\|[Q,Z_l]\|\le D\mu\) by its matrix entries. In general let a matrix \(B\) commute up to norm \(e\) with the period and last \(Z\) of a current interval. It commutes up to \(3e\) with \(U Z_l U^*\), a linear combination of \(Z_l,Y_l\) with \(Y_l\) coefficient of absolute value \(\sin(2g)>0\). Thus all three Pauli commutators are bounded by \(C_g e\). Averaging over their conjugations and the identity shows
\[
                 \|B-B'\otimes 1\|\le C_g e
\]
for the normalized last partial trace \(B'\). For length greater than one, remove the last kick on the left of the period and the last field on the right, which commute with \(B'\otimes1\). In the two last-sign sectors this gives commutators of \(B'\) with \(U_{\rm short}e^{\pm iJ Z_{l-1}}\) of norm \(\le C'_g e\). Taking the adjoint of one unitary and multiplying by the other gives the same type of bound with \(e^{2iJ Z_{l-1}}\), as the commutator with the inverse has the same norm. Hence the new errors with the previous \(Z\) and with \(U_{\rm short}\) are \(\le C''_g e/\eta\). Iterate to a scalar. For \(B=Q\) the total distance to a scalar is at most \(l(C_g'''/\eta)^l D\mu<1/2\) by choosing the constant in \(\mu\). This is impossible for a nontrivial orthogonal projection.

At threshold \(\gamma=\mu\eta/(4D)\) the graph has an odd cycle. Otherwise take a bipartition. There are two successive edges in a spanning tree at threshold \(\mu\). Along each such edge \(i,j\), \(P^2=1\) implies
\[
          |P_{ii}+P_{jj}|\le D\gamma/\mu,
\]
because in every other summand \(P_{ir}P_{rj}\) one factor joins equal colors. The endpoints of the two edges would have diagonal difference \(\le\eta/2\), a contradiction. It follows that the graph on the doubled vertices \((i,\pm)\) joining \((i,+)\) to \((j,-)\) and \((i,-)\) to \((j,+)\) for each such off-diagonal edge at threshold \(\gamma\) is connected. Lifting a path changes sign at each step and an odd cycle switches the attainable sign.

### 3.2. A second derivative distinguishes all multisets

Append a spin of field \(h\in[.3,.45]\), phases \(\pm w\) as in (N10), with variable joining bond \(J\). At \(J=0\) the phases are \(\theta_{i\sigma}=\phi_i+\sigma w\). For any nonzero integer vector \(c\) on these doubled labels with \(\sum c=0\) and \(\sum |c|\le2k\), let \(f(J)\) be the sum of the continued phases with coefficients \(c\). Where the product levels are simple, by the calculation (P6) with generator \(Z_l Z_{l+1}\),
\[
 f''(0)=\sum_{\{i\sigma,j\tau\}}
 (c_{i\sigma}-c_{j\tau}) |P_{ij}|^2
          |\langle\sigma|Z|\tau\rangle|^2
                \cot((\theta_{i\sigma}-\theta_{j\tau})/2).           \tag{O9}
\]
Each unordered pair of different labels is included once. Treat the right side as a rational function of \(v=e^{2iw}\). The single-spin squared entries are \(u=-4v\sin^2(g)/(v-1)^2\) off the diagonal and \(1-u\) on it. For the pair \(i+,j-\) the cotangent is \(i_{\rm im}(v+r_{ij})/(v-r_{ij})\), with \(i_{\rm im}=\sqrt{-1}\) and \(r_{ij}=z_i/z_j\). For like signs the cotangent is constant in \(v\).

Multiplying by \((v-1)^3\prod_{i\ne j}(v-r_{ij})\) gives a polynomial of degree at most \(D(D-1)+3\). By connectivity there is an off-diagonal edge with \(|P_{ij}|\ge\gamma\) and \(c_{i+}\ne c_{j-}\), as \(c\) is nonconstant. At its \(r_{ij}\) all other terms vanish after multiplication because these old ratios are distinct and avoid 1. The surviving value has modulus at least
\[
             2\sin^2(g)\,\gamma^2\,\eta^{D(D-1)+2}.
\]
Here \(|u(r_{ij})|\ge\sin^2(g)\). Thus at least one coefficient has modulus at least \(\exp[-\exp(C_g l)]\) with a larger constant, by dividing by the number of coefficients. This bound did not require high-order separation on the old chain.

There are at most \((2D)^{2k}\) such vectors, since each is a difference of two length-\(k\) multisets after padding. With uniform \(h\) on the indicated interval the angle \(2w\) has bounded density by §3.1 of MOTION. Use (W11) in one variable. Taking the polynomial threshold \(\exp[-\exp(C_{g,k}l)]\) with sufficiently large constant makes the probability for any individual vector less than \(1/(4(2D)^{2k})\). The denominator on the unit circle is bounded by \(2^{D(D-1)+3}\). As in (N10) the set where distinct product levels come within \(\Delta=\min(\eta,c_g16^{-l})\) can be made to have probability \(\le1/4\) by decreasing \(c_g\). Hence there exists a common \(h\) with level separation \(\Delta\) and \(|f''(0)|\ge\sigma=\exp[-\exp(C'_{g,k}l)]\) for all the vectors.

Use now a common small \(J\). For \(0\le J\le j_0\le c\Delta/2\) the quadratic Taylor remainder of \(f\) is \(\le C k j_0^3/\Delta^2\) by the phase bounds in MOTION §3.1. Choose \(M=100(2D)^{2k}\), take \(j_0=c'\sigma\Delta^2/(k M^2)\) with small \(c'\), and put \(s=\sigma j_0^2/M^2\). The remainder is less than \(s\). The range of each phase sum on this interval has diameter \(<1\) since each phase speed is at most 1. There is at most one multiple of \(2\pi\) within \(s\) of this range. The set where the quadratic Taylor polynomial lies within \(2s\) of that multiple has length at most \(16\sqrt{s/\sigma}\). This follows by completing the square and subtracting the square roots of the positive endpoints, or just using the positive part at zero. Summing over vectors loses less than \(j_0\). We obtain a common \(J\) with all chord differences between distinct degree-\(k\) products at least \(s/2\ge\exp[-\exp(C''_{g,k} n)]\).

### 3.3. Application to the sample

The discriminant of the product list is a symmetric polynomial of the original roots of total degree \(k b_k(b_k-1)\), where \(b_k\le d^k\) is the number of multisets. As in (W10) this gives a Laurent polynomial in all physical angles \(h,J\) of absolute exponent at most \(\exp(C_k n)\) in each. Its value at the new witness yields a coefficient of modulus \(\ge\exp[-\exp(C_{g,k} n)]\) by the count in MOTION §3.2. That argument now gives (O8) on (O5), with (N11)'s constants allowed to depend on \(k\), conditioning only on heights. The restriction \(n\ge3\) holds eventually in the stated mode.

A useful consequence for any fixed \(k\) is that in **balanced** products of \(k\) eigenvalues and \(k\) conjugates, each raised to \(t\), the empirical time expectation agrees with the expectation for independent uniform phases up to
\[
                          \frac{2}{N\rho_T}.                        \tag{O10}
\]
Both expectations are one for identical multisets. Otherwise the latter vanishes and the former is bounded by a geometric sum. This error times \(d^C\) tends to zero for every fixed \(C\), since \(\log N=e^T\). This statement concerns a bounded degree at a time. It does not assume an independent random diagonal circuit.

## 4. Time fluctuations and propagation — **proved**

### 4.1. The Gaussian limit

On \(C_T\) set \(A_T=W_T^*Z_0 W_T\), and form \(B_{ij}=|(A_T)_{ij}|^2\) for \(i\ne j\), \(B_{ii}=0\). This symmetric matrix is nonnegative with row sums at most one. By (O6) and (O7) the variable \(\sqrt d\,D(t)\) differs uniformly by a negligible term from
\[
      d^{-1/2}\sum_{i\ne j} B_{ij}\,\overline{z_i^t}z_j^t .          \tag{O11}
\]
In fact the error before scaling is \(O(\delta_T+n\exp(-c e^{T/2}))\), smaller than every inverse power of \(d\). Thus each fixed moment is changed by \(o(1)\). We have
\[
       \kappa_T=d^{-1}\sum_{i,j}B_{ij}^2\ \longrightarrow\ \kappa .
\]
Indeed, using the decomposition by flips of \(A_T\) extended by identity, the displayed expression is exactly the sum of its off-diagonal integrated fourth powers. On contractions the coefficients are bounded by one (for limits take the diagonal of \(X_F A\)), their integrated squares sum to at most one, and the summed fourth powers change by at most four times the tracial Hilbert norm of a change, by Cauchy–Schwarz. Use (O7). The nonzero off-diagonal part in (N14) implies \(\kappa>0\).

By (O10) the \(r\)-th moment calculation for (O11) reduces to balance of directed edges \(i\to j\) under independent uniform phases. The total absolute expansion coefficient is at most \(d^{r/2}\). Only directed graphs with equal incoming and outgoing counts at each vertex contribute. There are finitely many equality patterns for the \(2r\) endpoint labels, depending only on \(r\). For any pattern the total weight before scaling is at most \(d^{\#\text{components}}\). In each connected component drop all but an undirected spanning tree, using \(B_{ij}\le1\); allow equal labels and sum leaves using the row bounds. There are no loops and every balanced component has at least two edges. Thus terms with a component larger than a pair are \(O_r(d^{-1/2})\) after scaling. For even \(r\) the remaining graphs pair the edge positions into oppositely directed edges. For each pairing the unrestricted weight is \(\kappa_T^{r/2}\) after scaling. Overlaps between different pairs have at most \(r/2-1\) connected components, so imposing disjointness costs \(O_r(1/d)\). There are \((r-1)!!\) pairings. This proves the centered Gaussian moments after division by \(\sqrt\kappa\). For this division one may first restrict to \(\kappa\ge c>0\), then let \(c\downarrow0\).

For clarity, convergence of these moments gives weak convergence here. The Taylor expansion of the characteristic function through order \(2r-1\) has remainder bounded by the \(2r\)-th absolute moment times \(|u|^{2r}/(2r)!\) at real \(u\). Its limit bound is \(|u|^{2r}/(2^r r!)\), which goes to zero, using the normal moments obtained by integration by parts. Tightness follows from the second moments. On a large compact interval any bounded continuous test can be extended to a bounded periodic continuous function agreeing there, and uniformly approximated by trigonometric polynomials via convolution with the normalized nonnegative triangular Fourier kernel in (N13). That kernel has integral one after the usual factor \(N\) and normalized angular integration, and integral away from any fixed neighborhood of 1 tending to zero by the geometric sum. This proves convergence for the tests. The same finite-tolerance argument applies to convergence in disorder probability. This proves (O1).

### 4.2. Uniform position at typical times

Deleting the two boundary bonds of \(C_T\) as in (O6) makes the spin evolved at 0 commute with every spin at \(j\) outside \(C_T\). For interior \(j\) with \(|j|>T^\xi\), take a dyadic \(S'\) of order \(T^\eta\) with \(0<\eta<\xi\). Use as in MOTION §7 the two disjoint label approximants at \(S'\) to the bare spins, now inside \(C_T\). Equations (N5), (O7) and the polynomial-window bound there give uniform \(o(1)\) operator errors for all such \(j\), since the \(S'\) components have size \(O((S')^a)\) and are contained in \(C_T\). Evolve the approximants by the isolated diagonal period.

For nonempty flips \(F,G\) on their respective disjoint supports, and a label \(x\) of \(C_T\), the expansion of the squared tracial commutator in MOTION §7 is a sum of terms
\[
     w_{xFG}\left(2-2\operatorname{Re}
         (z_x z_{x^{F\cup G}}\overline{z_{x^F}z_{x^G}})^t\right),
       \qquad w_{xFG}=d^{-1}|a_F(x)b_G(x)|^2.                      \tag{O12}
\]
The total weight is the product of the two off-diagonal masses by independence of signs on disjoint supports, and each weight is at most \(1/d\). The phase monomial has four different indices. Any one signed exponent vector occurs at most four times. Choose which of its two positive vertices is \(x\) and which of its two negative vertices is \(x^F\). This fixes both flips. Thus the mean square of the complex oscillatory sum (without the factor 2) is at most \(4/d+2/(N\rho_T)\) by (O10) with \(k=4\), grouping terms with the same signed vector. Sum the probability bound from this second moment over at most \(n\) positions. The total tends to zero. Equation (N14) bounds the denominator away from zero, and (O7), (N5) return the two masses to \(1-{\cal M}_0\) and \(1-{\cal M}_j\) with uniform \(o(1)\) error. This proves (O2).

## 5. Entropy of measured signs — **proved**

For any finite probability vector \(P\), use natural logs and
\[
 H_q(P)=\frac{\log\sum_i P_i^q}{1-q}\quad (q>0,\ q\ne1),\qquad
 H_1=-\sum_i P_i\log P_i,\qquad H_\infty=-\log\max_i P_i .
\]
Zeros contribute zero. This function is continuous on \([1/2,\infty]\) and nonincreasing by convexity of \(\log\sum_i P_i^q\) and the secant slope from 1. We will use a little of the interval below 1 for probabilities only.

### 5.1. Local changes of coordinates

Consider the sign distribution on a finite set of measured sites in an arbitrary state. A unitary gate acting on \(b\) of those sites and any unmeasured sites changes \(H_q\), uniformly for \(1/2\le q\le\infty\), by at most
\[
      \min\{ b\log 2,\ C\,4^b\|G-1\|^{1/4}\},                     \tag{O13}
\]
where \(G\) is the gate. The unaffected measured signs have unchanged distribution. Condition on any such word of positive probability. The probabilities \(p_i,p'_i\) of the \(s=2^b\) remaining measured words are obtained by applying \(G\) to a conditional state. Purify the state by diagonalizing and keeping an extra orthogonal index, if necessary. Then the two probability vectors are squared lengths of groups of amplitudes in unit vectors at distance \(\le e=\|G-1\|\). In particular \(\sum_i |p_i-p'_i|\le2e\). The coarse \(b\log2\) follows directly by the range of \(\sum p_i^q\) between \(1\) and \(s^{1-q}\) in either order, or by conditional Shannon entropy.

For \(1/2\le q\le2\), the functions \(u^q\log u\) on \([0,1]\) are uniformly \(1/4\)-Hölder. Their derivatives are bounded by \(C u^{-3/4}\) on \((0,1]\), by boundedness of \(u^{1/4}|\log u|\). Integrate in \(q\) starting from 1 to see that the difference of conditional power sums is at most \(|q-1| C s (2e)^{1/4}\). Each sum is at least \(1/s\), so their log ratio is bounded in absolute value by \(|q-1| C s^2 e^{1/4}\). This passes to the unconditional power sums by multiplying by the common exterior word probabilities to power \(q\) and adding. Divide by \(|q-1|\) and take continuity at 1. For \(q\ge2\), each new group length is at most the old one plus \(e\) times the sum of the old lengths. In vector \(\ell^{2q}\) norm the factor is at most \(1+s e\) by Hölder, also in the reverse direction. Thus the change costs at most \(4\log(1+s e)\), including the endpoint limit. This proves (O13), using the coarse bound if \(e>1\).

### 5.2. Summable changes per site

Use translation-covariant finite-component choices in (N5), for example the deterministic ordering rules of (W14) with internal sites numbered from left to right. Fix a large dyadic \(S\). For each later join \(D\to2D,\ D\ge S\), call a site bad if its new component exceeds \(L_{2D}\) or fails the gap bound of (W9) at that resolution. The probability is at most \(C e^{-cD^\theta}\) for some \(\theta>0\) by MOTION §2, and the event is decided in a window of radius \(L_{2D}+2\) by stopping the search when the bound on length is exceeded. Charge every measured site in that component
\[
   b_D(x)= (\log2){\bf1}_{\rm bad}(x)
              + C\,4^{L_{2D}}\exp(-c e^D).                         \tag{O14}
\]
Changing measured label probabilities from scale \(D\) to \(2D\) means applying the adjoint relative gate on each grouped component to the old state. On good components its distance from one is bounded as in (N5). By (O13) the sum of these charges on the measured sites bounds the total entropy change for every \(q\) in the range. A gate meeting none of them costs nothing.

Here are details of the spatial averaging used for these charges. For a prefix of length \(u\) from the fixed cut in either direction, the sum of \(b_D\) over scales \(S\le D\le u^{1/2}\) has average variance over disorder bounded by \(C(1+\log u)^2 u^{a/2-1}\). Indeed the summand per site has bound \(C(1+\log u)\), and distinct sites more than \(C u^{a/2}\) apart depend on disjoint iid data. For \(D>u^{1/2}\) the union bound on any bad site in the prefix is summable over integer \(u\), and the deterministic tail tends to zero. Apply Chebyshev on \(u=k^4\), where the variance is summable, and interpolate the nonnegative total charges by consecutive such lengths, whose ratio tends to one. This proves that the average charge tends almost surely to
\[
         e_S=\sum_{D\ge S\ {\rm dyadic}}\mathbb E b_D(0)
                          \le C\exp(-c' S^\theta).                 \tag{O15}
\]
This also proves the upper bound by \(e_S+o(1)\) for the average cost of any partial sequence of later joins, including the infinite limit by (N5) and continuity of finite-dimensional probabilities and entropies. At a real \(T\) one extra correction (O7) costs \(o(1)\) total on \(C_T\) by (O13). The almost sure prefix estimates hold for every sufficiently large prefix, so no independence from \(L,R\) or the boundary choices is needed.

### 5.3. Deterministic rates and a uniform positive lower bound

For the periodic input of period \(f\), let \(P_{B}\) be its label distribution in the finite basis of a component \(B\) at a fixed scale \(S\). Define
\[
 h_{q,S}=\frac1f\sum_{x=1}^f
           \mathbb E\!\left[\,H_q(P_{B_S(x)})/|B_S(x)|\,\right],
                    \qquad h_q=\lim_{S\to\infty\ {\rm dyadic}} h_{q,S}. \tag{O16}
\]
At fixed \(S\) the measured entropy on a long prefix divided by length tends to \(h_{q,S}\) almost surely. The state is a product over components, their entropy contributions add, and the at most two partial components have sizes \(o(u)\) almost surely by the exponential length tail at fixed \(S\). For a direct law of large numbers for the bounded scores in (O16), truncate the defining component search at distance \(u^{1/2}\), putting score zero on failure. The probability that any score in the prefix is changed is summable over \(u\) by the same length tail. The variance of their mean is \(O_S(u^{-1/2})\) by independence at distance. Apply the same subsequence and interpolation as for (O15) to the untruncated nonnegative sums. The expected scores are periodic, hence the limiting spatial mean is the displayed average in either direction. Each \(h_{q,S}\) is continuous in \(1/q\) by bounded convergence. Simultaneous convergence on a countable dense set including the endpoints gives uniformity by monotonicity and a finite mesh.

Equation (O15) shows that \(h_{q,S}\) is uniformly Cauchy in \(q\) and that its limit is continuous. For the marginals \(P_L,P_R\) on the two halves, obtained by transforming the initial product on \(C_T\) by \(W_T^*\),
\[
      H_q(P_L)/L=h_q+o(1),\qquad H_q(P_R)/R=h_q+o(1)               \tag{O17}
\]
uniformly in \(1/2\le q\le\infty\). Indeed first compare to fixed \(S\), then let \(S\to\infty\). For all smaller dyadic scales the components inside \(C_T\) are complete components of the original partitions. This proves the statement with the modes of §1.

In fact at any fixed dependence range \(d_0\) there is a uniform strictly positive lower rate for the min-entropy of either prefix, even for nonperiodic initial states of that range. Use the isolated intervals of (N16) of length \(l=d_0+2\) at a **fixed** large dyadic scale \(S\), on the separated grid of MOTION §5.2. Independently on each grid interval the probability of isolation with the prescribed interior is \(c_l' S^{-2\alpha}>0\). By the elementary variance and subsequence argument the number per unit length on either prefix is eventually bounded below by \(c_l'' S^{-2\alpha}\). Specifying a whole word forces the individual eigenvector outcomes on these intervals. Factorization on the separated supports bounds its probability by the product of the bounds \(1-c_l^2/36\) in MOTION §5.1. This gives a min-entropy rate \(\ge c'''_l S^{-2\alpha}\) there. Choose \(S\) large enough that (O15) is less than half that lower bound and pass to all later scales as above. This proves positivity in (O16) and strengthens (N19) to exponential suppression in the **actual** length of each prefix.

## 6. Entropies across the cut — **proved**

Let \(M\) be the coefficient matrix of \(W_T^*\psi\) on \(C_T\) with the initial product \(\psi\), so that the row and column sums of \(p_{\ell v}=|M_{\ell v}|^2\) are \(P_L,P_R\). Let \(M_t\) be obtained by multiplying its entries by \(z_{\ell v}^t\), and set \(F_q(M_t)=\operatorname{Tr}[(M_t M_t^*)^q]\). For \(q>1\) put
\[
             H=\max\left\{\sum_\ell P_L(\ell)^q,\sum_v P_R(v)^q\right\}.
\]
At all times \(F_q(M_t)\ge H\), since each diagonal entry of a reduced density matrix is a convex combination of its eigenvalues, and the weights sum to one in each column as well. The goal is a matching upper bound up to subexponential factors at typical times.

### 6.1. Matching products in higher moments

For an integer \(k\ge2\) expand \(F_k\) into closed walks alternating between the two sides. The coefficients have the form
\[
              \prod_{j=1}^k M_{\ell_j v_j}
                      \overline{M_{\ell_{j+1}v_j}},\qquad
                    \ell_{k+1}=\ell_1.                              \tag{O18}
\]
In the time mean, the error from unequal multisets is at most \(2d^k/(N\rho_T)\) by (O10) since there are \(d^k\) terms. This holds also if some entries of \(M\) have been set to zero. For equal multisets (O18) is \(\prod_j p_{\ell_j v_j}\). Sum with possible overcount over all \(k!\) matching permutations. For each permutation, identifying matched row and column labels leaves a **connected** bipartite multigraph with \(k\) edges counted with multiplicity. Indeed the alternating walk was connected, and matched forward and backward edges have identical endpoints after identification. One sums the product of the \(k\) edge weights over all assignments to the vertices.

For normalized \(p\), this sum for any one matching is at most \(H\) with \(q=k\). To prove it, explore edges starting from any first one, then choosing each next edge incident to a reached vertex. Assign the first edge by joint law \(p\). For each next one use the marginal weight of its reached endpoint times the conditional probability for the other label. If both endpoints are assigned, bound this last conditional probability by one. Otherwise use it to sample the new vertex. Zeros in a marginal are never sampled. Every sampled vertex has the correct marginal distribution by induction. What remains is an expectation of a product of \(k-1\) marginal weights at reached vertices. The product is bounded by the average of their \((k-1)\)-st powers, whose expectations are each at most \(H\). This proves the bound even with repeated edges. A version for a submatrix of total weight \(w\) and maximum row or column weight at most \(u\) is \(w u^{k-1}\), by the same exploration, normalizing the sampling distributions. This proves
\[
 \mathbb E_t F_k(M_t)\le k! H+\frac{2d^k}{N\rho_T},
 \qquad
 \mathbb E_t F_k(M_{t,\mathrm{part}})\le k!w u^{k-1}
                                      +\frac{2d^k}{N\rho_T}.        \tag{O19}
\]

### 6.2. Noninteger powers and transfer to physical coordinates

We use the triangle inequality for Schatten \(s\)-norms, \(1<s<\infty\), in finite dimension. Here is one proof. In a singular value decomposition, \(|\operatorname{Tr} A^*B|\) is bounded by a sum of products of singular values \(a_i b_j\) with weights \(|\langle u_i,x_j\rangle\langle y_j,v_i\rangle|\) from the two pairs of singular bases. Each row and column sum of weights is \(\le1\) by Cauchy–Schwarz. Scalar Hölder gives the bound \(\|A\|_{s/(s-1)}\|B\|_s\). Equality in the supremum over the first unit ball is obtained by matching singular bases with powers \(b_j^{s-1}\) and normalizing, which implies the triangle inequality. Left or right multiplication by an operator of norm at most one does not increase any singular value. Indeed the \(k\)-th singular value is the minimum operator-norm error of rank \(<k\) approximations, by truncating the decomposition and testing a vector in the kernel of the approximation in the top \(k\) right subspace. This also proves the product-expansion bound of MOTION §6.3 for every such norm.

Fix \(1<q<k\). Keep rows and columns of original weight \(>2^{-4n}\) and group each type in intervals \((2^{-a-1},2^{-a}]\), \(0\le a<4n\). For each resulting rectangular piece take \(u\) the larger of the two upper endpoints and \(w\) its total probability. Since \(F_1=w\), Hölder on the singular values and concavity for the time average give
\[
   \mathbb E_t F_q(\mathrm{piece})
       \le w^{1-\theta}(\mathbb E_t F_k(\mathrm{piece}))^\theta,
                         \qquad \theta=(q-1)/(k-1).
\]
By (O19) this costs \(\le C_k w u^{q-1}+(2d^k/(N\rho_T))^\theta\). At each entry in the piece \(u^{q-1}\le2^{q-1}(P_L(\ell)^{q-1}+P_R(v)^{q-1})\). Thus the sum of the first terms over pieces is at most \(C'_k H\). The discarded entries, treated as one matrix, have mass \(\le 2d\,2^{-4n}\), so their \(F_q\) is at most this mass to power \(q\). As \(H\ge d^{1-q}\), they cost \(o(H)\). Applying the Schatten \(2q\) triangle inequality and \((\sum_{j=1}^b x_j)^{2q}\le b^{2q-1}\sum x_j^{2q}\) with \(b\le16n^2+1\) gives
\[
                   H\le\mathbb E_t F_q(M_t)\le C_q n^{C_q} H          \tag{O20}
\]
eventually on the required good events. The error raised to the fixed power \(\theta>0\) beats all inverse powers of \(d\). This proof requires separation only up to a fixed integer higher than \(q\).

By (O20), its deterministic lower bound at each time and Markov's inequality, \(-\log F_q(M_t)/(q-1)\) differs from \(\min(H_q(P_L),H_q(P_R))\) by \(O_q(\log(n+1))\) in time probability, allowing a sufficiently large constant. Undoing the basis costs at most an additive sample constant for fixed \(q>1\) by the two product expansions in §2. Returning from the isolated physical vector to the full vector changes its Schatten \(2q\) norm by at most \(\delta_T\), by the triangle inequality and the Frobenius norm. Here the isolated state times the exterior evolutions has rank at most \(2^m\), so this is negligible even in relative error. Pass to the stabilized values. Since \(m\ge T^{\alpha-\zeta}\), (O17) proves (O3) for each fixed \(1<q<\infty\).

### 6.3. Endpoints

For \(q=\infty\) use \((1-1/k)S_k\le S_\infty\le S_k\), by the largest probability, and then \(k\to\infty\). For \(S_1\) the lower bound follows by taking \(q\downarrow1\) and continuity of \(h_q\). Here are details of the upper bound, where very small Schmidt probabilities in the far exterior must be treated with care.

In whichever half is shorter, let \(P\) denote its marginal on \(m\) sites. For any \(\varepsilon>0\), choose \(q<1\) sufficiently near 1 that \(h_q<h_1+\varepsilon/2\). By (O17) the total probability of words with \(P_i<\exp[-(h_1+\varepsilon)m]\) is at most
\[
  \exp\!\left(-(1-q)[(h_1+\varepsilon)m-H_q(P)]\right)=o(1).
\]
Discard these rows or columns, with \(o(1)\) vector error uniformly over time. The new vector has rank at most \(\exp[(h_1+\varepsilon)m]\). By §2, for arbitrary fixed \(v>0\) we can restore the basis to accuracy \(v\) by a unitary of bounded operator Schmidt rank \(b_v\). Thus up to vector error \(v+o(1)\) the full evolved vector has rank \(\le b_v\exp[(h_1+\varepsilon)m]\), allowing the exterior evolutions in the approximation. It is also within \(\delta_T\) of rank \(\le2^m\). As for (N20), the tail masses past these two ranks are at most \((v+o(1))^2\) and \(\delta_T^2\), respectively. Splitting into the corresponding bins gives
\[
 S_1(t)\le\log3+\log b_v+(h_1+\varepsilon)m+
            (v+o(1))^2 m\log2+\delta_T^2 N\log2 .
\]
If the first rank exceeds \(2^m\), simply use the smaller rank bound for the head. Divide by \(m\), send \(T\) to infinity and then \(v,\varepsilon\) to zero. This proves the upper estimate at 1 without a dimension-dependent continuity estimate on the infinite exterior. A finite mesh in \(1/q\), monotonicity of the entropies and continuity of \(h_q\) give the simultaneous assertion (O3).

## 7. Fixed subsystems and a diagnostic for localization — **proved**

For any initial state \(\omega\) of finite dependence range, the density matrix on each **fixed** finite subsystem evolves to that of the stationary state \(\omega E\) in trace norm in time mean square. Apply (N15) to each of finitely many matrix units and use the comparison of the trace and Hilbert–Schmidt norms in that fixed dimension. In particular this holds for every pure product input, with no spatial periodicity required. Every continuous function of this density matrix has the same mean-square convergence to its stationary value by compactness, boundedness and uniform continuity. Its nonzero temporal Fourier lines vanish in the sense
\[
       \lim_{N\to\infty}\frac1N\sum_{t<N} e^{i\theta t} f(\rho(t))=0,
                       \qquad e^{i\theta}\ne1 .                    \tag{O21}
\]
Use Cauchy–Schwarz after subtracting the stationary constant and a geometric sum for the latter. This includes the single-spin determinant, purity and entropy.

Almost surely **every** stationary state has mixed reduction on **every** site. Suppose a site is pure. It factors from the remaining sites, as follows on every finite restriction by positivity and support on a one-dimensional projection. A \(Z\)-eigenstate there is impossible since the diagonal layer preserves it and the kick changes it. Otherwise the off-diagonal entry is nonzero. Its absolute value right before the kick must be unchanged, since purity must be preserved and the diagonal entries are unchanged up to that point. Yet that coherence is multiplied in modulus by
\[
           \left|\sum_{s,s'=\pm1} p_{ss'}\,
                       \exp[-2i(J_{\rm left}s+J_{\rm right}s')]\right|
\]
with the two-neighbor sign probabilities in the exterior state. Almost surely these four phases are distinct for each site by independent continuous bonds. Equality to one requires a single sign pair with probability one. That would give a pure \(Z\)-eigenstate at a neighbor, already excluded.

Thus for the initial product the determinant returns arbitrarily close to zero along (N12), yet tends in time mean square to a **positive** constant and has (O21). This gives a counterexample to requiring nonzero-frequency lines of the single-site entanglement signal as a necessary diagnostic of localization in general. The static proposal using Eq. (2) in Azodi and Rabitz is discussed in [STATIC](STATIC.md). The present example concerns the interacting Floquet chain and normalized stroboscopic Fourier coefficients. It makes no identification of a singular continuous spectral measure with a smooth spectral density.

## 8. Checks and limitations

**Numerical.** See verify_products.py for the boundary commutators, graph, second derivatives, rational poles, coefficients, sublevel estimate and multiset products. See verify_profiles.py for matching permutations, weighted graphs, sliced matrices, duality, low-order centered moments and commutator rectangles. See verify_density.py for entropy variation on measured variables, rank estimates, stationary reductions, geometric lengths and scale probabilities. All have saved outputs. The tests are small-dimensional checks of analytic steps. None is an extrapolation of an entropy or of a phase boundary.

**Scope.** The limits for arbitrary \(N\) are in probability over the environment. Near a new exceptionally weak bond's activation scale a single draw can violate the margins in (O5). Passing from averaged statements to an all-times increase of the entropy would also contradict (N12). The proof of (O8) relies on the two layers and on a continuous conditional bond angle at internal links. Bounds on \(k\) varying with \(N\) are not assumed. The constants \(h_q\) are given by expectations of finite conditional label entropies and a convergent limit, with no closed formula in general.

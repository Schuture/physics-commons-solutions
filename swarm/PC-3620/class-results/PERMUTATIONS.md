# Binary gratings with fewer carriers and arbitrary phases

**Theorem 49 (proved).** Use the physical units, parameters \(K,A,Y,R\), test interval and \(U,D\) of [SPHERES.md](SPHERES.md) §1, for either 3D problem with \(0<\delta\le1/2\). Let \(U,D\) be periodic for \(\Lambda\supset\Gamma\). Take
\[
  m\ge\lceil\delta^{-1}\rceil,\qquad
            N=m^{20},\qquad a=\delta^2/(10N).
\]
Consider independent random choices of \(q_j\in\Gamma^*\), \(|q_j|=R\). Assume that the average law \(\mu\) of the \(m\) choices satisfies
\[
                   \sup_z\mu(B(z,a))\le K a^2                       \tag{P49}
\]
for closed balls. For \(\delta^{-1}\le m<\delta^{-2}\) assume also that \(D\) has no frequencies of length above \(1/4\). Then with probability at least \(1-\delta^{10}\) the following implication holds for the chosen list.

If it satisfies (S49) of SPHERES with this \(N\), then for **every** choice of phases \(\phi_j\) the profile
\[
    V(x)=U(x)+D(x)\operatorname{sgn}\left(
                       \sum_{j=1}^m\cos(q_j\cdot x+\phi_j)\right)
\]
has every gap with centre in \([1,2]\) of relative width
\[
                    w\le A^{1000}Y^{150}\delta^2 .                  \tag{P50}
\]
In particular the phases may be adjusted after choosing all directions. Section 5 below gives independent sampling laws for which (S49) holds **surely**, including one direction sampled per angular region. We need a sufficiently fine dictionary of possible directions, but (P49) is **not** a condition on the empirical distribution of the realization. Condition (S47) applied to an empirical distribution as in Theorem 46 requires \(m\ge 1/(K\delta^4)\). As there, the binary term has power at least \(1/3\) on the original signed carriers.

**Proof idea.** Approximate the sign by a trigonometric polynomial in all the phases. The arithmetic hypothesis removes cross terms. For each Fourier index average the remaining squared norms over assignments of the carriers to that index, using permutation symmetry. In a high moment, an assignment introducing even **one new carrier** can be estimated by the spherical smoothing of SPHERES. Repeated assignments with no fresh index are rare at small support sizes. For large support sizes the many signs give a sum of vectors with small probability to land in any fixed ball. The first harmonic alone would still require many waves. A separate estimate on one spectral weight gives the range down to \(m=\lceil\delta^{-1}\rceil\). All assertions through §5 are **proved**.

## 1. Two estimates on the reference weight

Apply §2 of SPHERES through (S52), with its test spacing, \(t=A^{700}Y^{140}\delta^2\) and \(Y>100\). As there, the complementary parameter range is trivial. At a fixed test \(\lambda\), write \(q_j'=q_j/\sqrt\lambda\) and
\[
                  T(v)=\|\mathcal T(D e^{iv\cdot x})\|^2
\]
in the normalized variables, for reciprocal \(v\). The \(D\) on the right is the rescaled function. All \(T(v)\) are nonnegative. Put \(d_p=\widehat D(p)\) in these variables. From (S52) and support of \(G\) on the ball of radius 2 at both ends,
\[
                  T(v)\le A^{30}Y\,t^{-1}
                            \sum_{p:\ |p+v|\le4}|d_p|^2 .           \tag{P51}
\]
Indeed one may delete all remaining Fourier entries before applying (S52).

For any reciprocal \(v\) and any integer \(1\le |j|\le N\), the law \(\mu\) satisfies
\[
                \int T(v+j q/\sqrt\lambda)\,d\mu(q)
                                        \le A^{100}Y^3 .            \tag{P52}
\]
Use the proof of (S54) with smearing on the sphere of radius \(|j|R/\sqrt\lambda\) by caps of radius \(|j|a/\sqrt\lambda\le t\). Each cap has probability area \(a^2/(4R^2)\) and the density is at most \(36 K\) after averaging, by (P49). In (S55) the larger radius improves the sinc estimate. This proves (P52) without a factor of \(|j|\).

### A bound for a single carrier

When the spectrum of \(D\) is in the ball of radius \(1/4\), we also have for all selected carriers, \(j\ne0\),
\[
                       T(j q_i')\le A^{60}Y^6\,\delta/t .           \tag{P53}
\]
In fact we prove this for the squared norm of \(\mathcal T(B)\) for any periodic \(B\) of root mean square at most 1 with no frequencies below \(1/4\). One can project \(B\) to frequencies of length \(\le4\). The assertion applies since the length after multiplication by the single carrier is at least \(1/\sqrt2-1/4\). The proof uses the projections of S.3 of [SECTORS.md](SECTORS.md) on the side of just one physical weight.

At label \(P\) use the physical radial pieces \(\Pi_L\) at \(\big||P|^2-1\big|\), with \(L=\delta,2\delta,\ldots\) through the first \(L\ge1\), the first piece starting at zero. They cover the support of \(G\). Then
\[
 \begin{split}
   \|\Pi_L G \Pi_L\|&\le 10^5(1/L+\delta^2/(t L^2)),\\
   \tau(\Pi_L B G\bar B\Pi_L)&\le A^{20}Y^3 L.                     \tag{P54}
 \end{split}
\]
For the first line work with each reference in D.1 of DECORRELATION before averaging. Its inner matrix has diagonal \(|P|^2-1-|y|^2\) plus a perturbation of norm \(\le\delta\), with \(|y|\le10\delta\), and the embeddings preserve momentum. For \(L\ge16\delta\), writing \(E\) for its projection to \([ -L/4,L/4]\), we have
\[
             (L/2-100\delta^2)\|\Pi_L E\|
                       \le (L/4)\|\Pi_L E\|+\delta ,
\]
since the matrix times \(E\) has range in \(E\). Thus \(\|\Pi_L E\|\le8\delta/L\) and the remaining weight is at most \(4/L\). For \(L<16\delta\) use \(1/t\). This proves the first line.

For the second line, change \(k\) to \(k-s-y\) in D.1, so \(P=p+s+y\) with all base labels \(p\) fixed in the \(y\) average. In the squared Hilbert–Schmidt norm defining the trace, enlarge the output projection to labels with \(\big||p+s|^2-1\big|\le40 L\), using \(|P|\le\sqrt3\) on the original output when \(L\le2\). All transfers are unchanged. This enlarged projection, the inner input shell, and the embedding at \(p+s\) are fixed as \(y\) varies. The final rotation of the input embedding to \(P\) in Maxwell has error of norm at most \(10|y|\) on each label. In the squared norm, separate this error by the squared sum inequality. The error costs at most \(2\cdot10^4\delta^2/t\) times the squared unweighted norm of the physical entries with the enlarged output restriction. Integrated in \(k\) that unweighted norm squared is bounded by \(10^5 L\), by unfolding the enlarged output volume, allowing three components and using \(\|B\|_2^2\le1\).

For the other term split input at \(\big||p+s|^2-1\big|\) into radial pieces \(J\) starting at \(\delta\). These projections too are fixed in \(y\). As in C.6 of [CURVED.md](CURVED.md) or by (S5) of SECTORS, the norm of the \(y\)-averaged squared weight (the average of the inverse of \(|D_\omega|+t\)) compressed to \(J\) is at most \(A^5Y/J\). For each fixed transfer of length \(Q\ge1/4\), (S7) bounds the volume of labels by \(2\pi (40L)J/Q\) after unfolding and translating by \(s\). The bound uses only the two squared radii, even when \(40L>1\). Thus the cost for one \(J\) is at most \(10^5 A^5 Y L\). Sum using the squared sum inequality with at most \(5Y\) pieces, and integrate over the remaining probability averages. This gives the second line of (P54).

Finally, insert \(\Pi_L\) between \(G^{1/2}\) and \(B\) on the output of \(G^{1/2} B G^{1/2}\). The squared norm for that piece is at most the product of the bounds in (P54). Since \(L\ge\delta,\ t\le\delta\), summing with the same \(5Y\) bound proves (P53). It was important to enlarge the output shell **before** the small displacement average. There was no selection of individual entries on the input depending on \(y\).

## 2. Phase approximation and distribution of the support size

Let \(S=\sum_{i=1}^m\cos z_i\) on the independent phase torus, \(N=m^{20}\). At each phase vector define \(P(z)\) to be the expectation of the sign of the average of \(N\) independent signs of mean \(S/m\). This is a polynomial in \(S/m\) of degree at most \(N\) by the binomial expansion, bounded by 1, symmetric under permutation and even in each \(z_i\). Use sign zero at zero in defining the polynomial. In particular its constant Fourier coefficient vanishes by shifting every phase by \(\pi\). Put \(u=m^{-6}\). When \(|S|\ge u\),
\[
                   |P-\operatorname{sgn} S|\le 2m^2/(N u^2)
                                                      =2m^{-6} .   \tag{P55}
\]
The variance of the sample mean is at most \(1/N\).

Under independent uniform phases, \(\Pr(|S|\le 3u)\le10\sqrt u\). Condition on all but one phase and integrate its cosine density \(1/(\pi\sqrt{1-x^2})\) over any interval of length at most \(6u\), splitting at zero. For the same bound up to constants on the physical cell under (S49), use the polynomial formed in just the same way by taking the probability that the sample mean times \(m\) has modulus \(\le 2u\). It is at least \(1-m^{-6}\) on \(|S|\le u\) and at most \(m^{-6}\) on \(|S|>3u\) by the same variance bound. Its expectation on the cell after substituting \(z_j=q_j'\cdot x+\phi_j\) equals the independent expectation, since every nonconstant harmonic used has zero average by (S49). Thus (P55) gives mean square error at most \(200m^{-3}\) for replacing the sign by \(P\), both for independent phases and on that cell, uniformly in the initial phases. By (S52) the squared norm of the error after multiplying by \(D\) and applying \(\mathcal T\) is at most \(200 A^{30}Y/(tm^3)\).

Write \(P=\sum c_n e^{in\cdot z}\) and \(s(n)=\#\{i:n_i\ne0\}\). We will use
\[
           \sum |c_n|^2\le1,\qquad
           \sum s(n)|c_n|^2\le 10^4\sqrt m.                          \tag{P56}
\]
Indeed the second left side is the sum of squared norms after projecting onto the nonconstant part in one variable, by Parseval. For the sign itself that projection vanishes unless the sum of the other cosines has modulus \(\le1\), and its conditional squared norm is at most 1. This event has probability at most \(40/\sqrt{m-1}\) by the independent-phase concentration calculation with the triangular weight in SPHERES §3. Apply the squared sum bound and the independent error estimate, paying the error at most \(m\) times. This proves (P56).

## 3. Assigning carriers to a Fourier index with small support

By (S49), the squared norm of the contribution of \(D P\) is exactly (S57) of SPHERES with all indices included. By symmetry under permutations and under \(n_i\mapsto -n_i\), that expression equals
\[
     \sum_n |c_n|^2 B_n,\qquad
     B_n=\mathbb E_{\pi,\sigma}
          T\left(\sum_{i=1}^m n_i\sigma_i q_{\pi(i)}'\right),       \tag{P57}
\]
where \(\pi\) is a uniform permutation and the \(\sigma_i\) independent fair signs. These are just auxiliary averages, leaving a random variable of the carriers. Define this last expression for **all** lists whether or not (S49) holds. It is independent of the initial phases. This avoids any conditioning of the sampling law on an arithmetic event.

Put \(p=\lceil40 Y\rceil\). We bound the \(L^p\) norm over the independent carrier draws for a fixed index of support \(1\le s\le m/(2p)\). In expanding the \(p\)-th moment of \(B_n\), sample the assignments and auxiliary signs independently \(p\) times, using the same carriers. At each step condition on the preceding assignments, signs, and carrier values at indices already used. A new assignment chooses \(s\) distinct indices. The chance that they are all old is at most
\[
                              (p s/m)^s .                           \tag{P58}
\]
Indeed at most \(ps\) indices have been used, and sampling without replacement only decreases the conditional fraction after each old index is taken.

If at least one is fresh, specify the positions of the old and fresh indices in this assignment, keep the first fresh position free, and expose all other positions, their carriers and all auxiliary signs. The free index is uniform among unused choices, numbering at least \(m-ps\ge m/2\), since the preceding steps used at most \((p-1)s\). Its unexposed carrier law is thus dominated by \(2\mu\) after averaging the index. Its coefficient has modulus from 1 to \(N\), and the rest is a given shift. By (P52) the conditional expected value of this factor of the product is at most \(2 A^{100}Y^3\).

On the all-old event use (P51). When \(s\ge2\), \((ps/m)^s\le 10(p/m)^2\) since \(s^2/2^{s-2}\le10\). The resulting conditional contribution is bounded by \(10 A^{30}Yp^2/(m^2t)\). For \(s=1\) and \(m\ge\delta^{-2}\), the analogous bound is \(A^{30}Y p/(mt)\). If \(s=1\) and \(m<\delta^{-2}\), use (P53) instead to obtain \(A^{60}Y^6 p\delta/(mt)\). All are bounded by \(A^{100}Y^8\) by \(m\ge\delta^{-1}\) and the definition of \(t\). Conditioning successively in the product of nonnegative factors proves
\[
                        \|B_n\|_{L^p}\le A^{105}Y^8
                                    \quad(1\le s\le m/(2p)).       \tag{P59}
\]

## 4. Indices with large support

Now \(s>m/(2p)\). Use the randomness of signs in (P57) first. We give an elementary bound that works for arbitrarily large integer multipliers on the chosen directions.

### Separated triples

Set \(\beta=A^{-1}\). For the directions \(q/R\), the probability under \(\mu\) of being within Euclidean distance \(\beta\) of a fixed plane through zero is at most \(36 K(\beta+a)\). Indeed smear by caps of chordal radius \(a\) on the sphere of radius \(R\), as in (P52). The density is at most \(36K\) and the points in question can move only into the belt of unit half-height \(\beta+a\). In the assignment, expose the indices and values of the carriers in groups of three among the \(s\) nonzero positions. Use just the first \(g=\lfloor s/6\rfloor\ge s/8\) triples. At every draw there remain at least \(m/2\) choices, hence the conditional law of the next vector is dominated by \(2\mu\). A triple has conditional probability at least \(1/2\) of having absolute determinant of the three **unit directions** at least \(\beta^2\). Indeed keep the second direction farther than \(\beta\) from one plane containing the first, then the third farther than \(\beta\) from their plane. The two failure probabilities sum to at most \(144K(\beta+a)<1/2\).

Write \(b\) for the number of such good triples. With the expectation over carriers and permutation,
\[
   \mathbb E\,2^{-b}\le(3/4)^g,\qquad
                       \Pr(b<g/4)\le e^{-s/100}.                   \tag{P60}
\]
This follows by conditional multiplication and \(2^{1/4}3/4<e^{-.1}\). It does not require independence of the triple tests.

### An estimate for the sum with random signs

For any assignment with \(b\ge g/4\), and any \(z\in\mathbb R^3\), we have
\[
        \Pr_\sigma\left(\left|\sum n_i\sigma_i q_{\pi(i)}'-z\right|
                                             \le4\right)
                                    \le 10^{12} A^2 s^{-3/2}.       \tag{P61}
\]
Indeed take independent triangular densities of support \([-1/4,1/4]\) in three Fourier coordinates (each density \(4(1-4|x|)\) there). Their characteristic function at a vector \(w\) is the nonnegative product \(\prod_j(\sin(w_j/8)/(w_j/8))^2\), at least \(1/2\) for \(|w|\le4\). Thus the probability is at most twice the integral with these densities of
\[
                        \prod_i |\cos(n_i q'_{\pi(i)}\cdot x)| .
\]
Drop factors outside the \(b\) triples. Apply Hölder with exponent \(b\) for the product of the \(b\) triple factors. For each triple change variables from \(x\) to its three linear forms. The absolute Jacobian is at least \(\beta^2\prod |n_i|/3\) by the determinant test and \(R/\sqrt\lambda\ge1/\sqrt2\). Each image coordinate lies in \([-2|n_i|,2|n_i|]\). The integral of \(|\cos u|^b\) there is at most \(30|n_i|/\sqrt b\). Indeed on \([-\pi/2,\pi/2]\), \(\cos u\le e^{-u^2/2}\) by integrating the tangent inequality, and there are at most \(4|n_i|\) periods or partial periods needed. Including the density bound \(4^3\) gives a cost at most \(10^7 A^2 b^{-3/2}\) per integral before taking the \(b\)-th root. Since \(b\ge s/32\), this proves (P61).

For each assignment satisfying the triple condition, (P51), (P61) and \(\sum|d_p|^2\le1\) give the same \(10^{12}A^2 s^{-3/2}\) factor multiplying \(A^{30}Y/t\) in the sign average. For any assignment use factor 1. Take \(L^p\) over the carriers after averaging the permutations. Jensen bounds the \(L^p\) norm of the conditional fraction of bad assignments by \(e^{-s/(100p)}\) using (P60). This is at most \(s^{-2}\), since \(s>m/(2p)\ge e^Y/(164Y)\) and \(Y>100\). For instance \(x/\log x\) is increasing here and \(e^Y/(164Y^2)\ge200p\). Thus
\[
                \|B_n\|_{L^p}\le A^{40}Y/(t s^{3/2}).              \tag{P62}
\]

### Conclusion

Sum (P59) and (P62) with the weights of (P57), using the triangle inequality in \(L^p\). By (P56) the large support contribution is at most
\[
           \frac{A^{40}Y}{t}\left(\frac{2p}{m}\right)^{5/2}
                                      10^4\sqrt m
                             \le A^{50}Y^4
\]
because \(m^2 t\ge1\). The whole \(L^p\) norm is at most \(A^{110}Y^8\). At each test the probability of the right side of (P57) exceeding \(4A^{110}Y^8\) is at most \(4^{-p}\). A union over the tests costs at most \(2\delta^{-2}4^{-40Y}\le\delta^{10}\). On the complementary event, whenever (S49) holds, the identity of §3 and the error of §2 imply (S53) for all phases simultaneously. This proves Theorem 49.

## 5. A finite explicit example of the sampling rule

Here are details to ensure the arithmetic condition may hold for every possible draw. Fix \(R=2,\ \Lambda=2\pi L\mathbb Z^3\) with any positive integer \(L\). Use the six cube faces in SPHERES §6 with grid size \(M=\lceil100/a\rceil\) and perturbation tolerance \(a/10\) instead of \(\delta^2/10\). At each centre, for each of the \(m\) lists separately, choose a rational vector of length 2 with that accuracy. Require the orders of \(L q\) modulo \(\mathbb Z^3\) for **all** the choices in this finite table to be pairwise coprime and above \(2N\). The explicit inductive selection of SPHERES §6 applies to this entire table. Choose a uniform entry of each list independently. Their average law satisfies (P49) with \(K=10\), and (S49) holds surely by the same divisibility argument as there. Alternatively choose \(M\) to be the first multiple of \(m\) at least \(100/a\) and partition the face centres into \(m\) equally numerous groups. Use just one rational perturbation per centre with the same order requirements and choose one uniformly in each group independently. The average law then has the same bound. When \(m\) is six times a square, one can take the groups to be equal square patches subdividing the six faces, taking \(M\) a multiple of their number per side.

The product of the orders in the finite table times \(L\sqrt{\lambda_{\rm mid}}\) is a sufficient cell side in wavelengths for any realization, with \(U,D\) chosen on \(\Lambda\). Alternatively use just the product for the carriers selected. The lists need only be finite. The construction can use very large period cells. For example take \(D=1/4\), add a bounded arbitrary low-frequency background on \(\Lambda\) of modulus at most \(1/4\), and include an offset \(1/2\) for Maxwell. This gives admissible profiles, with at least \(1/48\) power exactly on the chosen radius. The period \(L\) can grow arbitrarily fast with \(1/\delta\).

## 6. Checks and limitations

**Numerical.** In addition to the plane-wave pilot and the other tests of SPHERES, first_harmonic.py checks the two estimates of (P54), including a moving radial output selection and two orientations of transverse frames. The largest observed ratio to the tested spectral projection estimate was below .021. A first test used shifts parallel to the centre of the directions, for which the frame correction was very small. In the recorded oblique test the normalized correction was .00369 or less. Cylindrical volumes were also tested by sampling the output shell, with errors in the saturated estimates of up to about two percent. The exact bound is the change of variables (S7).

**Numerical and refuted.** In random_permutations.py an initial attempt to test the moment argument used a function bounded only in unconditional expectation. This version of the argument fails. For example take eight fair bits, assign three by a uniform ordered sample without replacement, and set the value to eight if all three bits are one and zero otherwise. Let \(B\) be the average value over assignments for the given bits. It has mean one. In a product of two assignments, the chance the second introduces no new index is \(1/56\). But \(\mathbb E B^2=69/28>2+8/56\), by averaging \(B^2=64\binom{j}{3}^2/\binom83^2\) against the binomial law of the number \(j\) of ones. Thus even allowing a cost of 2 for every assignment with some fresh index is insufficient in this example. The expectation conditional on one fresh coordinate of that function can be 4. Bound (P52) controls precisely such a conditional case, with no dependence on the other indices. The script also tests a valid three-valued example by exhaustive enumeration, phase polynomials and influence, and the signed sum integral on up to five disjoint triples. The tests of Fubini and embedding comparisons in DECORRELATION and COMPACT apply unchanged.

**Limitation.** Theorem 49 does not assert the conclusion for arbitrary deterministic carrier lists, for lists with many bounded integer relations, or for phases encoded in an additional spatially varying envelope depending on the directions. It is a high-probability obstruction with a uniform choice of the constant phases and fixed \(U,D\). The number of possible directions available before sampling can be far larger than the number used in a realization.

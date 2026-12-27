# An unconditional interval estimate for spacings and velocities

**Proved.** On logarithmic-size intervals the extra spectral input needed for treatment in INTERVALS can be bounded directly. The price in the probability exponent here is important. We obtain an exponent of order \(\log n\) at a threshold with exponent of order \(n\). We do not assert (I2). This proof does not use the multiscale expansion.

## 1. Statement — **proved**

Use the kicked unitary of NOTES on \(n\) spins with \(0<\gamma<1\), \(\max |g_x|\le\gamma\). Use independent fields with densities bounded by \(M\) supported on \([-H,H]\), and condition on all other inputs. The bonds can be arbitrary. In fact the diagonal layer can contain **any** fixed diagonal in addition to the longitudinal fields. Use the minimum \(m(B)\) from (I1) for this unitary, with zero assigned to a repeated level.

For every fixed \(p>0\) there exist \(c_1,c_2,\gamma_0>0\) depending only on \(p,H,M\) such that, with \(T=\log(1/\gamma)\),
\[
   1\le n\le c_1 T,\qquad 0<\gamma<\gamma_0
   \quad\Longrightarrow\quad
    \Pr\{m(B)<\gamma^{p n}\}\le\gamma^{c_2(1+\log n)}.           \tag{C1}
\]
The constants can be very small. No numerical window for a laboratory drive is implied.

The idea is to discard large bare level clusters by a rank estimate. For small clusters one can avoid dividing by a tiny unknown spacing. We construct a holomorphic product detecting both gaps and velocity collisions and estimate its small values on lines in field space. The product must be normalized separately in each cluster, even when comparing velocities of two clusters.

## 2. An elementary analytic estimate — **proved**

If \(F\) is holomorphic on \(|z|<10\), \(\sup_{|z|\le8}|F(z)|\le e^A\), \(|F(1)|\ge e^{-A}\), \(A\ge1\), then for \(S\ge 10 A\),
\[
   |\{x\in[-1,1]: |F(x)|\le e^{-S}\}|\le C A e^{-c S/A}.           \tag{C2}
\]
Here vertical bars on real sets denote length. Set \(w=z-1\) and divide \(F(1+w)\) by the factors \(7(w-b)/(49-\bar b w)\) for all zeros \(b\) of modulus at most 5, counted with multiplicity. They have modulus one on \(|w|=7\). By the maximum principle the quotient \(G\) has modulus at most \(e^A\) there and inside. At \(w=0\) this implies that the number \(k\) of removed zeros is at most \(2A/\log(7/5)\), and \(|G(0)|\ge e^{-A}\). On \(|w|<5\), \(A-\log|G|\) is nonnegative harmonic and at most \(2A\) at the center. On \(|w|\le2\) it is at most \((7/3)2A\). Indeed on the disk of radius \(r\in(2,5)\) the Poisson kernel at such points is bounded above by \((r+2)/(r-2)\) times its value at zero, and we can let \(r\uparrow5\). The formula here also follows by integrating the Taylor series of a holomorphic logarithm termwise against \(1+2\operatorname{Re}\sum_{j\ge1}(w e^{-i\theta}/r)^j\). Thus \(|G(w)|\ge e^{-4A}\) for \(|w|\le2\). Each removed factor has modulus at least \(|w-b|/9\) there. If \(k>0\), smallness requires distance at most \(9\exp(-(S-4A)/k)\) to a removed zero. For \(k=0\) it is impossible. Summing interval lengths gives (C2).

## 3. Small bare clusters — **proved**

Write the bare eigenvalues indexed by signs \(\sigma\in\{\pm1\}^n\) as
\[
                    u_\sigma(h)=e^{-i(h\cdot\sigma+b_\sigma)}
\]
for constants \(b_\sigma\). The physical matrix differs from the bare diagonal by at most \(n\gamma\) in operator norm, by telescoping the transverse factors. For real fields every eigenvalue is within \(n\gamma\) of the bare spectrum by expanding its unit eigenvector in the bare basis.

Set \(m=\lfloor n^{1/8}\rfloor\), a cluster size bound unrelated to the statistic \(m(B)\). First exclude a bare center having **more than** \(m\) bare configurations within chord radius \(\gamma^{1/4}\), including the center. Such a family has affine rank at least \(r=1+\lfloor\log_2 m\rfloor\), since an affine subspace of dimension \(d\) can be projected injectively onto \(d\) coordinates, giving at most \(2^d\) sign vectors. Fix the center and \(r\) linearly independent differences from it. For uniform fields modulo \(2\pi\) the corresponding phase differences are independently uniform modulo \(2\pi\), since the integer matrix of differences has full row rank. Indeed every nonzero integer Fourier character on the output pulls back to a nonconstant character and integrates to zero, and trigonometric polynomials determine these measures. Equivalently condition on all but a nonsingular minor and use translation invariance of its surjective torus map. With the actual densities the joint law of the inputs modulo \(2\pi\) is bounded by \(C_{H,M}^n\) times normalized Haar measure. Thus the probability of the discarded event is at most
\[
         C_{H,M}^n\,2^{n(r+1)}(C\gamma^{1/4})^r
                        \le \gamma^{r/8},                          \tag{C3}
\]
decreasing \(c_1,\gamma_0\) in (C1). In particular \(r\ge c(1+\log n)\).

First suppose \(n\ge n_0(p,H,M)\), where a fixed sufficiently large threshold will absorb constants below. At any remaining bad sample select the two levels witnessing the failure in (C1), and for each select a bare center within \(n\gamma\). We allow coincident centers. Put \(D=10^4 n^4\). Use a fixed list of \(2m+1\) scales
\[
                      L_j=\gamma^{1/2} D^{3j},\qquad 0\le j\le 2m .
\]
For small \(\gamma\) these lie in \([\gamma^{1/2},\gamma^{1/3}]\) and \(D L_j<\gamma^{1/4}\). This follows uniformly for \(n\le c_1 T\) from \((6m+1)\log D=o(T)\). The annuli \([L_j/D, D L_j]\) are disjoint. At most \(2m\) distances from the two centers can occupy these annuli, so for at least one \(L\) neither center has a distance in its annulus. Take each cluster to consist of *all* configurations within \(L/D\) of that center. The clusters are disjoint or identical. Indeed, if they intersect, all the members of either lie within \(3L/D<DL\) of both centers. Retain a single center and cluster in the identical case. All outside distances from each retained center exceed \(D L\).

In estimating the measure we can sum over the scale, the two centers, and the lists of at most \(m\) members of each cluster, including all information on coincidence. Their total number is at most \(\exp(C n m)\). For each such choice fix a real vector \(\xi\) of maximum norm one with
\[
     |\xi\cdot(\sigma-\tau)|\ge 1/(20m^2)
          \quad\text{for all distinct configurations in the union}.\tag{C4}
\]
Uniform independent components in \([-1,1]\) have failure probability for a fixed pair at most \(1/(40m^2)\), by conditioning on one differing component. There are fewer than \(2m^2\) pairs. Normalize by the maximum component modulus, which can only improve the bound.

## 4. Analytic comparison of two clusters — **proved**

Fix the data just described. Slice the field cube by lines parallel to \(\xi\), parameterized with speed \(\xi\), and partition each line into pieces of length at most \(L\) in this parameter. If a piece contains any of the bad samples under consideration choose one as \(h^0\). Use
\[
                        h=h^0+L z\xi ,\qquad |z|<10 .
\]
All samples on that piece have real \(z\in[-1,1]\). The following bounds are uniform in the choice of the starting point, so only estimates of slice lengths will be needed.

### 4.1. A normalized characteristic polynomial

Let \(c_A\) be the bare eigenvalue at \(h^0\) of the retained center of cluster \(A\). Throughout the complex disk, each bare entry moves by at most \(20nL\) and the kick changes the diagonal by at most \(2n\gamma\), since \(e^{10nL}\le2\). This compares the matrix at complex \(z\) with a diagonal normal matrix, although the kicked matrix itself can be nonnormal. The eigenvalues associated to \(A\) stay inside \(|\lambda-c_A|<50nL\) and all other eigenvalues outside \(|\lambda-c_A|>DL/2\), where the latter means their distances exceed \(DL/2\). To see this, take the resolvent contour of radius \(DL/2\) and start at the bare diagonal. The sum of the two norm perturbations is smaller than the distance to the contour. The rank within it is constant by continuity. The normal-matrix estimate for the original diagonal then gives the asserted localization. In the two-cluster case the inner disks are disjoint. In particular any selected levels at other bad samples of the same piece and data are among these eigenvalues. Their corresponding bare centers at the other samples differ from the original ones by at most \(20nL\), in addition to \(2L/D\) if centers were identified.

For each cluster use the normalized monic polynomial
\[
          P_A(w,z)=\prod_{i\in A}(w-w_i),\qquad
                    w_i=(\lambda_i-c_A)/L ,
\]
with eigenvalues counted with multiplicities. It is the multiset, not a fixed labeling of eigenvalues, that is used here. Its coefficients are holomorphic in \(z\). Indeed integrate \(((\lambda-c_A)/L)^q\operatorname{Tr}(\lambda-U(h))^{-1}\) around the fixed contour, divided by \(2\pi i\), to obtain the power sums by triangularization and residues. The elementary symmetric polynomials are polynomials in the power sums, for instance by equating coefficients after a logarithmic derivative of \(\prod_i(1-tw_i)\). The roots have modulus at most \(50n\), so the coefficients have modulus at most \((1+50n)^m\). Cauchy's integral formula with radius 1 gives this same bound for their first \(z\)-derivatives on \(|z|\le8\).

### 4.2. A separating point

At \(z=1\), distinct bare eigenvalues within each cluster have spacing at least \(c L/m^2\). Use (C4), the chord bound \(|1-e^{ix}|\ge 2|x|/\pi\) for \(|x|\le\pi\), and subtract at most \(2L/D\) for the initial diameter. The separation from the exterior is larger. Since \(n\gamma\ll L/m^2\), disjoint circles around these simple bare levels match the actual eigenvalues uniquely, with the same separation bound up to a constant. Their normalized gaps within a cluster are thus at least \(c/m^2\). In particular there must be at least two levels in the retained union when the data describe a bad pair.

At every simple real level, the derivative of its angle in the field direction \(\xi\) is the expectation of \(Z(\xi)=\sum_x\xi_x Z_x\), by the matrix derivative formula above (I2). At \(z=1\) the eigenprojection differs from its bare projection by at most \(C n\gamma m^2/L\), again by expanding the eigenvector in the old basis. Hence this velocity differs from \(\xi\cdot\sigma\) by at most \(C n^2\gamma m^2/L\). This is \(o(m^{-2})\) uniformly since \(L\ge\sqrt\gamma\), \(n\le c_1 T\). Thus all these velocities in the combined list, including **across** clusters, have pairwise separation at least \(c/m^2\). The argument needs no simplicity for levels outside this list.

### 4.3. Detecting small gaps or velocity differences

At a simple level \(i\in A\) set
\[
     a_i=(\partial_z P_A)(w_i,z),\qquad b_i=(\partial_w P_A)(w_i,z).
\]
Along the real line write \(v_i\) for its angle derivative in the direction \(\xi\) in field units. Since differentiating the rescaled root with respect to \(z\) cancels the factor \(L\), one has
\[
                 -a_i/b_i=-i\lambda_i v_i .
\]
This permits the following holomorphic function on the disk,
\[
 F(z)=
    \prod_A\prod_{i<j\ \text{in } A}(w_i-w_j)^2
       \ \cdot\!
    \prod_{i<j\ \text{in union}}
       (a_i b_j\lambda_j-a_j b_i\lambda_i)^2 .                     \tag{C5}
\]
Use the displayed polynomial expressions for \(a_i,b_i\) even at a multiple root. The product is polynomial and symmetric within each cluster, so it is a polynomial in the elementary symmetric functions there and the holomorphic coefficients and center data. For example this polynomial reduction follows by subtracting products of elementary symmetric functions to cancel the leading symmetric monomial successively in each set of variables. No individual complex eigenvalue continuation past a collision is necessary.

For a sufficiently large absolute \(C\), take \(A_0=C m^3\log(2+n)\). We have
\[
     \sup_{|z|\le8}|F(z)|\le e^{A_0},\qquad |F(1)|\ge e^{-A_0}.
                                                                    \tag{C6}
\]
Indeed \(|w_i|\le50n\), \(|\lambda_i|\le2\), and \(|a_i|,|b_i|\le(C n)^{C m}\) by §4.1. There are \(O(m^2)\) factors. At 1, \(|b_i|\ge(c/m^2)^{|A|-1}\) by the separated normalized roots, while
\[
           |a_i b_j\lambda_j-a_j b_i\lambda_i|
                          =|b_i b_j|\,|v_i-v_j|
\]
by unitarity and the derivative identity. This proves (C6). It is essential that these logarithmic size bounds contain no factor of \(T\).

At a bad sample of the prescribed piece and data, two levels less than \(\gamma^{p n}\) apart must be in the same cluster, since \(p n>1\) by the choice of \(n_0\) and distinct clusters are separated by more than \(L\). This gives a factor of modulus at most \((\gamma^{pn}/L)^2\) in (C5), including exact coincidence. For a velocity failure at simple spectrum we have \(|v_i-v_j|\le n\gamma^{pn}\) by (C1)'s definition of the event and \(\|\xi\|_\infty=1\). Therefore in both cases
\[
                 |F(z)|\le e^{A_0}(n\gamma^{pn}/L)^2
                                         \le e^{-p n T/2}           \tag{C7}
\]
after increasing the absolute constant in \(A_0\) and taking \(n_0\) and \(T\) large enough. This uses \(A_0=O(n^{3/8}\log(2+n))\) and \(L\ge e^{-T/2}\).

## 5. Summing the probabilities — **proved**

Apply (C2) to (C6)–(C7). The length in the line parameter is at most
\[
                    L C A_0\exp(-c p n T/A_0)
\]
on each piece. One coordinate of \(\xi\) has modulus one. Use that coordinate, with appropriate sign, for the line parameter and subtract its displacement from the other coordinates to label lines. The Jacobian has modulus one, line parameters lie in \([-H,H]\), and the labels in \([-2H,2H]^{n-1}\). There are \(O_H(1/L)\) pieces per line. Fubini and the joint density bound \(M^n\), followed by the sum over the data in §3, thus give an upper bound on this part of the probability of
\[
            \exp(C_{H,M} n m) C A_0\exp(-c p n T/A_0).
\]
The events are Borel. For example a witnessing pair can be selected from the eigenvalues with multiplicity in principal-angle order, using the simple projections for velocity tests. The choice of a point in a nonempty slice served only to prove a bound on that slice's length. Since \(T\ge n/c_1\) and \(m\le n^{1/8}\), the positive logarithmic terms are absorbed by half the negative exponent for \(n\ge n_0(p,H,M)\). Also \(n/A_0\gg 1+\log n\) as \(n\to\infty\). This gives (C1) in combination with (C3).

Finally, for each of the finitely many \(n<n_0\), outside a set of probability at most \(C_n(\gamma^{pn}+n\gamma)\), all bare gaps exceed \(4\gamma^{pn}+100 n\gamma\). This follows by varying any one differing field per pair in the bare angle and using its density bound. Each physical level then stays simple, within \(n\gamma\) of its assigned bare value, with projection distance below \(1/20\) as in §4.2. For each pair the velocity difference in a differing coordinate has magnitude at least \(2-4/20\). This proves the remaining cases by decreasing \(c_2,\gamma_0\), completing the proof.

**Numerical.** verify_clusters.py tests the integer rank and Haar mechanism on finite grids, the annulus choice, the normalized characteristic polynomial, the derivative identity and the analytic bounds for small deliberately clustered matrices. The examples are chosen to test individual inequalities with accessible scales, including larger multiplicities than the asymptotic cutoff would keep at such small \(n\). They give no numerical threshold for (C1).

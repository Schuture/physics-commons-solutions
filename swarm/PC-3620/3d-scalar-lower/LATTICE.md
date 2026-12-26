# Every lattice period must grow

**Summary [proved].** If there is any scalar gap in three dimensions and \(0<\delta\le10^{-4}\), then every nonzero vector of any lattice of periods has length at least
\[
 \boxed{\displaystyle \max\left\{.03\,\delta^{-1/2},\quad
   10^{-40}\,\delta^{-5/6}(1+\log(1/\delta))^{-5/2}\right\}}                \tag{L1}
\]
in wavelengths at the actual gap midpoint. This is a necessary condition on the medium, independent of the gap width. In particular the cell volume in those units is at least \(\pi/6\) times the cube of (L1), by packing balls of half the minimum distance. There is no separability hypothesis. The first bound is elementary. For the second I estimate a Fourier coefficient of the error in the free count. I use the large singular value estimate from DETUNING.md for interactions across momentum cubes. For interactions within cubes I deform a contour and exploit angular oscillation on the free sphere.

## 1. Counting in the fibers [proved]

Normalize the gap midpoint to 1. Use the notation in CROSSINGS.md §1 and TWOSCALE.md. The full operator in each momentum lattice \(\kappa+\Gamma^*\), with additional real shift \(k\), has the gap estimate (U2). Thus its negative count \(N\) is constant in \(\kappa+k\). Here one can use the following direct justification. On any bounded set of shifts the high momentum diagonal eventually exceeds 4 uniformly. The compressed operator there, including the bounded perturbation, is strictly positive. Complete the square using its inverse. The negative count, defined as the maximal dimension of a subspace with negative quadratic form, is the negative count of the finite Schur complement on the remaining indices. Indeed the triangular change of variables so obtained and its inverse preserve the diagonal domain, by the range of the outside inverse, and the outside form is positive. That inverse depends continuously in operator norm on the shift, by the Neumann series factoring out the high diagonal. The finite Schur complement is invertible by (U2), so its count is locally constant. This proves constancy by connectedness.

Let \(N_0\) count \(p\in\kappa+\Gamma^*\) with \(|p+k|<a_0\), where \(a_0=\sqrt{1+\delta\bar V}\), \(\bar V\) the cell mean. For \(R\in\Gamma\setminus\{0\}\), \(l=|R|\), and a fundamental domain \(\mathcal B\) of \(\Gamma^*\),
\[
 \int_{\mathcal B}\cos(R\cdot(\kappa+k))(N_0-N)\,d\kappa
        =4\pi\frac{\sin(a_0 l)-a_0 l\cos(a_0 l)}{l^3}.                    \tag{L2}
\]
The constant integrates to zero. Tile momentum space by the lattice and integrate over the ball by sections perpendicular to \(R\) for the other term. By direct quadratic form comparison both counts are between the free counts for squared radii \(1\pm\delta\), so the absolute value is at most the shell volume, less than \(14\delta\).

Given any period vector of length \(b\ge10\), either it or its double has \(|\cos(a_0 l)|\ge1/2\), by the double-angle identity. For this choice the absolute value in (L2) is at least \(4/l^2\). If a period had length below 10, first take an integer multiple with length between 10 and 20. Then \(l\le40\) would contradict \(4/l^2\le14\delta\). Therefore all lengths \(b\) are at least 10 and \(b\ge l/2\ge 1/\sqrt{14\delta}\). Dividing by \(2\pi\) proves the first bound in (L1).

For the second bound take \(\delta\le10^{-50}\), since for larger \(\delta\) in the statement it follows already from the first. From now on set
\[
 \epsilon=27\delta,\quad L=1+\log(1/\epsilon),\quad t=\epsilon^{5/3},
 \qquad a=\epsilon^{1/3}.
\]
We may assume \(b<\epsilon^{-5/6}\), as otherwise (L1) is immediate. Use the \(R\) just selected. Then
\[
         y:=1/l\in[\epsilon^{5/6}/2,\,2\sqrt\delta],\qquad 8\epsilon/y<.01. \tag{L3}
\]

### 1.1 The contribution of cube boundaries

Use the large cubes of side .01 in the annulus \(.75\le|p|\le1.25\), with random offset as in TWOSCALE.md. The letters \(D,W_0,W,J_t,m\) have the meanings of that proof. We use the estimate
\[
                    \langle m\rangle\le10^{49}L^5\epsilon^{5/3}             \tag{L4}
\]
of DETUNING.md §5, where \(m\) counts singular values of \(J_t(W_0+W)J_t\) above \(1/2\). To check applicability, its proof through the upper estimate of this count uses \(\epsilon\le10^{-48}\), \(\epsilon^2<t<s=\epsilon^{4/3}\) and \(\epsilon^2 s/t\le\epsilon^{5/3}\). All hold here. It uses no spectral gap for the upper estimate. In particular the contradiction assumption used there for **lower** bounding \(m\) is unnecessary. With this choice of \(t\) the same bound on the number of dyadic scales applies.

Let \(N_<\) count all momenta of length below .75 before the shift. We have
\[
 \big|N-N_<-\#\{D<0\}\big|\le m+\#\{|D|\le3t\}.                             \tag{L5}
\]
In fact the outside of the annulus has exactly \(N_<\) negative eigenvalues, since its free diagonal has magnitude above .35 and the perturbation has norm at most \(\delta\). One may check this by comparison on the positive and negative coordinate subspaces. Completing the square as above adds to \(D+W_0+W\) a correction of norm at most \(4\delta^2\) on the annulus. By congruence with \(J_t\), its norm becomes at most \(4\delta^2/t<.01\). Split the weighted off-block interaction into its rank-\(m\) part and a part of norm at most \(1/2\). The remaining normalized diagonal in the eigenbasis of \(D\) has entries of magnitude above \(3/4\) outside \([-3t,3t]\). Comparison on these two definite subspaces and the rank inequality of TWOSCALE.md §2 prove (L5).

Write \(d^0\) for the diagonal with entries \(|p+k|^2-a_0^2\) on the annulus. Then \(N_0=N_<+\#\{d^0<0\}\). On integrating (L5), use (A3) on the large cubes and annulus volume below 9 to bound the second count by \(200t\) on average. Thus
\[
 \left\langle\left|(N-N_0)-(\#\{D<0\}-\#\{d^0<0\})\right|\right\rangle
                        \le10^{50} L^5\epsilon^{5/3}.                      \tag{L6}
\]
The brackets include the full shift box \(Q=[-.01,.01]^3\) as well as the offset and \(\kappa\). This reduction avoids any assumption that the gap is wider than a truncation error.

## 2. Counting within a large cube [proved]

Set \(g(x)=(1-10^4 x^2)^6\) on \([-.01,.01]\), \(G(k)=\prod_{j=1}^3 g(k_j)\) on \(Q\). We will prove
\[
 \left|\big\langle G(k)\cos(R\cdot(\kappa+k))
          (\#\{D<0\}-\#\{d^0<0\})\big\rangle\right|
                              \le10^{49}L^3\epsilon^{5/3}.                 \tag{L7}
\]
Work on a single nonempty large cube with \(n\) indices, writing \(D=d^0+B\) there. The diagonal entries of \(B\) vanish, \(\|B\|\le2\delta\), and it is the compression of a convolution. The mean subtraction has been included in \(d^0\).

Take a signed coordinate direction \(e\) given by the largest absolute component of one momentum in the cube, with the corresponding sign. Then \((p+k)\cdot e>.4\) for every \(p\) of the cube and \(k\in Q\). Continue \(d^0(k+i u e)\) as a polynomial, so the imaginary part as a matrix is at least \(.8u\) for \(u>0\). Use
\[
   Z(k+i u e)=\int_0^1\operatorname{tr}
      [(d^0(k+i u e)+sB)^{-1}B],ds .
\]
This is holomorphic along the shifted coordinate. On the upper edge of the real axis its imaginary part divided by \(\pi\) equals the count difference in (L7) almost everywhere in \(k\). Indeed \(Z\) is the difference of the sums of principal logarithms of eigenvalues of the two matrices at \(s=1,0\), by differentiation of the determinant and continuation along \(s\). All their eigenvalues lie in the open upper half-plane. At invertible real endpoints the arguments tend to \(\pi\) for negative eigenvalues and zero otherwise. The exceptional real shifts have measure zero by strict monotonicity along \(e\).

For fixed transverse coordinates, shift the \(e\) integral of \(G\cos(R\cdot(\kappa+k)) Z\) upwards by \(i y e\). Both prefactors are analytically continued as written on \(Q\). Taking imaginary parts at the real boundary is legitimate because the sums of arguments are bounded by \(\pi n\) each. Real parts grow at most as \(O(n(1+|\log u|))\) by the eigenvalue lower bound \(.8u\), while the imaginary part of the prefactor is \(O(u)\) at fixed \(R\). On the two end segments of the contour one has
\[
        |G|\le(300u)^6,\qquad |\cos(R\cdot(\kappa+k+iue))|\le3,
                    \qquad |Z|\le 3n\epsilon/u .
\]
Thus the end errors together, including transverse integration, are bounded by \(10^{17} n\epsilon y^6\). The sum of the dimensions \(n\) integrated in \(\kappa\) equals the annulus volume, below 9.

On the shifted contour put \(R_p=(d^0_p(k+i y e))^{-1}\) and \(R_d=\operatorname{diag}R_p\). We have
\[
 |R_p|\le\frac2{\sqrt{(|p+k|^2-a_0^2-y^2)^2+y^2}},\qquad
 Z=\sum_{m\ge2}\frac{(-1)^{m+1}}m\operatorname{tr}(R_dB)^m .              \tag{L8}
\]
Here the index \(m\) is now a series degree. The first-order term vanishes by centering. The series follows by geometric expansion using (L3). Also
\[
 \int_Q|R_p|^2 dk\le100/y,\qquad
 \int_Q |R_p R_{p'}|\,dk\le10^4 L^2/|p-p'|\quad(p\ne p').                \tag{L9}
\]
For the first, integrate in direction \(e\), using free energy derivative at least .8. For the second use the two free energies shifted by \(-a_0^2-y^2\) and azimuth as in (A6). The energies have magnitude below 1 and the integral of \((x^2+y^2)^{-1/2}\) over \([-1,1]\) is at most \(4L\) by (L3).

The terms of degree at least 5, integrated in absolute value with the prefactors on the displaced contour, cost at most \(10^8 n\epsilon^5/y^4\). Indeed use two factors in Hilbert-Schmidt norm, the rest in operator norm \(\le4\epsilon/y\), and (L9). The continued prefactors together have modulus below 10 since \(y\le2\sqrt\delta\). By (L3) this sum is at most \(2\cdot10^9 n\epsilon^{5/3}\).

### 2.1 Degrees two to four, large transfers

For each remaining degree replace \(B\) by \(B_a\), the compression of the convolution with the cutoff of NORMAL.md §1.1 applied to the centered perturbation. It has norm at most \(2\epsilon\) by separating the constant mean, transfers at most \(4a\) and the same coefficients as \(B\) for transfers up to \(a\). The same properties hold at scale \(a/20\).

Telescope the difference of the products. Each term has a factor \(B-B_a\) with transfers larger than \(a\). In all other perturbation factors split off \(B_{a/20}\), expanding the product. If only these smaller factors occur besides the chosen one, the trace vanishes since the other at most three transfers of size \(\le a/5\) cannot close the path. Hence two factors are differences supported at transfers of magnitude at least \(a/20\).

Distribute the magnitudes of \(R_d\) equally on either side of each perturbation factor, using cyclicity for the trace. The diagonal phases have norm 1. Each resulting factor has operator norm bounded by \(8\epsilon/y<1\). For a difference \(U\) with the large transfers just specified, (L9) yields
\[
   \int_Q\||R_d|^{1/2}U|R_d|^{1/2}\|_2^2\,dk
         \le10^7 n L^2\epsilon^2/a .
\]
Indeed use \(1/|p-p'|\le20/a\) and squared row sum at most \(16\epsilon^2\). Put these two factors in Hilbert-Schmidt norm and use Cauchy-Schwarz in the shift. Including the prefactors and all the terms, the change costs at most \(10^{11} n L^2\epsilon^{5/3}\), since \(a=\epsilon^{1/3}\).

### 2.2 Degrees two to four, small transfers

Here the factor oscillating with \(R\) is essential. In the prefactor on the displaced contour replace \(G(k+i y e)\) by \(G(k)+i y\partial_e G(k)\), extending these two functions by zero off \(Q\). They are at least twice continuously differentiable across its boundary. On \(Q\) the error is below \(10^9 y^2\) by expansion of the degree-12 polynomial, or Taylor's bound from its second derivative on this strip. The same estimate as for the tail starting now at degree 2 gives a resulting error at most \(10^{15} n\epsilon^2 y\). Write the continued cosine as two exponentials with constant multipliers of modulus below 3 and oscillations \(e^{\pm i R\cdot k}\).

For a diagonal entry of \((R_d B_a)^m\) at momentum \(p\), only intermediate indices within \(16a\) of \(p\) can occur. Write \(p+k=\rho\omega\), \(\omega\in\mathbb S^2\), \(.7\le\rho\le1.4\) on the support. Take polar coordinates for \(\omega\) about \(R/l\) with angle \(\theta\) from this axis. At fixed \(\rho\) and azimuth, the amplitude \(f(\theta)\) consisting of this diagonal entry times the new cutoff satisfies
\[
     |\partial_\theta^j f|\le D(\rho)(1+a/y)^j\quad(0\le j\le2),\qquad
     D(\rho)=\frac{10^{32}\epsilon^m y^{1-m}}
                      {\sqrt{(\rho^2-a_0^2-y^2)^2+y^2}} .                 \tag{L10}
\]
For details, the first two angular derivatives of the free diagonal at \(p'\) involve only \(2\rho\omega\cdot(p'-p+i y e)\) and have modulus at most \(50(a+y)\). Thus each inverse entry has its derivatives bounded by its own modulus times \(10^5(1+a/y)^j\) for \(j=1,2\), by differentiation. Keep the first \(R_p\) estimate in (L8). Bound other diagonal factors by \(2/y\), each convolution compression by \(2\epsilon\) and take an operator norm for the product between the two coordinate unit vectors. The cutoff and its first two angular derivatives have bounds \(10^{12}\), by differentiating \(g\) through order three and \(\rho\omega\) through order two. In the product rule there are at most 25 choices for the differentiated factors and at most two occurrences of the multiplier \(10^5\). This gives (L10), with no length of a lattice row as a factor.

Let \(h=\max(y,a^2)\), \(B_*=1+a/y\), \(z=\cos\theta\). The integral against \(e^{\pm i l\rho z}\) in \(dz\) is bounded by
\[
                          10^4 D(\rho) L h.                               \tag{L11}
\]
On the two end intervals of length \(h\) just use the supremum. In the interior integrate twice by parts, using \(1/(l\rho)\le2y\) and
\[
 |f_z|\le D(\rho) B_*/\sqrt{1-z^2},\qquad
 |f_{zz}|\le D(\rho)\left(\frac{B_*^2}{1-z^2}
                          +\frac{B_*}{(1-z^2)^{3/2}}\right).
\]
The integrals of the two denominator factors on the interior are at most \(4L\) and \(4/\sqrt h\) respectively. Thus it suffices to use \(y^2 B_*^2\le4h\) and \(y^2 B_*/\sqrt h\le2h\), proving (L11) including the boundary terms.

Integrating over azimuth and radius with volume factor \(\rho^2\), the integral of the scalar denominator reciprocal in (L10) over the radius is at most \(10L\). Summing over degrees and indices, including both oscillations, gives a bound of
\[
           10^{42} n L^2\epsilon^2 h/y \le 10^{43} n L^2\epsilon^{5/3}.
\]
Here \(a^2/y\le2\epsilon^{-1/6}\) and \(\epsilon/y<1\). This proves (L7) by the dimension integral after summing all the bounds of §2, since also \(\epsilon y^6\le64\epsilon\delta^3\).

## 3. Conclusion [proved]

Integrate (L2) against \(G\) and average the offset. The absolute value of the result is at most \(10^{51}L^5\epsilon^{5/3}\) by (L6)–(L7), since \(0\le G\le1\) on the real box. It is at least \(4\cdot10^{-9}/l^2\), using \(\int_Q G>10^{-9}\) by restricting to \([-.005,.005]^3\). Since \(b\ge l/2\), \(\epsilon=27\delta\), \(L\le 1+\log(1/\delta)\), this proves the second part of (L1) after division by \(2\pi\). The packing assertion follows by integrating the indicator of one ball tiled by the lattice over a cell.

## 4. Checks and sources

**Numerical.** See scripts/lattice_count.py and its output. It checks the free Fourier coefficient and either-vector bound, compares inertias in 380 matrix tests, evaluates the complex contour including its two end segments against integrated moving eigenvalue counts, tests the separation of products into terms with two longer transfers, and checks a family of angular integrals and derivative bounds. In six line-integral tests the absolute errors were below \(2\cdot10^{-16}\). The numerical scales are chosen so that displacement and cutoff errors are visible.

**Dependencies [proved as used].** This uses (L4) from the general upper estimate and the finite-dimensional arguments cited in §1. The only other analytic tools here are elementary contour integration, angular coordinates, matrix inequalities and calculus. The condition concerns any lattice of periods and does not presume that the user specifies a primitive cell.

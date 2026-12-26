# A general obstruction from longitudinal crossings

**Summary [proved].** For the three-dimensional scalar problem, for any lattice and real measurable \(|V|\le1\), one has
\[
                    W_3(\delta)\le8000\,\delta^{3/2}.                     \tag{U1}
\]
The auxiliary problem is a compression to a ball in momentum space. Shifting the ball along its axis makes every compressed eigenvalue cross zero. The corresponding vectors, taken at their different crossing parameters, satisfy uniform frame bounds. They already include scattering by *all* Fourier modes within the ball. On cutting them off smoothly, the error has an extra factor equal to the momentum transfer at low frequencies. I use a free resolvent correction and an averaged overlap estimate at resolution \(\delta\) to control that error. The stronger obstruction in SEPARABLE.md applies under its additional separability hypothesis.

## 1. Reduction [proved]

Take a gap of relative width \(b\) and dilate to midpoint 1. As in (S8) of SEPARABLE.md, for \(H=-\Delta-1-\delta V\) we have
\[
                 \|Hy\|\ge g\|y\|,\qquad g=(1-\delta)b/2 .                 \tag{U2}
\]
Testing with cutoffs of unit-wavenumber plane waves gives \(g\le\delta\), hence \(b\le4\delta\). This proves (U1) for \(\delta\ge 1/4000000\). Until the very end we will only need \(\delta\le.05\).

Write \(\Gamma^*\) for the reciprocal lattice, including \(2\pi\). On the coefficients indexed by \(p\in k+\Gamma^*\), the potential term \(A\) is multiplication by \(-V\) in a cell Fourier series, so \(A_{p',p}=-\widehat V(p'-p)\), \(A=A^*\), \(\|A\|\le1\), \(\sum|\widehat V|^2\le1\), in cell-average normalization. For a fixed unit vector \(e\) and a real shift \(u\), let
\[
 r_u(p)=|p+ue|^2-1,\qquad H_u=r_u+\delta A.
\]
Then (U2) holds for **every** \(H_u\) and \(k\), for the diagonal-operator domain \(r_uy\in\ell^2\). Indeed for finite coefficient vectors apply (U2) on the linearly scaled support of a smooth cutoff multiplying \(\sum_p y_p e^{i(p+ue)\cdot x}\). Divide the squared norms by the volume scale and let the cutoff scale tend to infinity. Periodicity of the squared magnitudes gives their cell averages times the same cutoff integral, and the terms with differentiated cutoff vanish. This averaging follows by summing over cells, since the scaled cutoff varies by \(O(1/\text{scale})\) on a fixed cell. Then approximate arbitrary vectors in the indicated domain by truncation, using boundedness of \(A\).

## 2. All roots of a compressed pencil [proved]

Fix \(k\). Let \(E=\{p:|p-e|<1/5\}\) and use the finite set \(E\cap(k+\Gamma^*)\) for a compression denoted by a subscript \(E\). Put
\[
 D(u)= (H_u)_E =D(0)+u B+u^2 I,\qquad B_{pp}=2p\cdot e,\qquad -1/4\le u\le1/4.
\]
The operator \(B\) lies between \(1.6I\) and \(2.4I\). Throughout the interval
\[
 1.1 I\le D'(u)\le2.9 I,\qquad D(-1/4)<0<D(1/4).
\]
At the endpoints the shifted momentum lengths are respectively at most .95 and at least 1.05. The ordered eigenvalues are continuous and strictly increasing by comparison of quadratic forms (equivalently count the dimensions of maximal negative subspaces of \(D(u)-sI\)). Thus, counting kernel dimensions, there are exactly as many zero crossings as the dimension of the compression. At each crossing \(u_j\) take a basis of the kernel orthonormal in the \(B+2u_jI\) metric. Stack all these vectors as columns \(v_j\) of a square matrix \(X\), repeating the parameter according to multiplicity. An empty compression contributes zero to subsequent sums.

With \(U=\operatorname{diag}(u_j)\), \(G_0=X^*X\),
\[
             X^*BX+UG_0+G_0U=I.                                          \tag{U3}
\]
For distinct parameters use
\(v_i^*(D(u_i)-D(u_j))v_j=0\) divided by \(u_i-u_j\); at equal parameters use the normalization. Evaluating (U3) in a unit eigenvector of \(G_0\) with eigenvalue \(s\) gives \(1.1s\le1\le 2.9s\). Since \(X\) is square,
\[
                   I/2.9\le XX^*\le I/1.1 .                              \tag{U4}
\]

Split the interval of parameters into \(N=\lceil1/\delta\rceil\le1.1/\delta\) equal bins, assigning endpoints to one bin. In a bin with midpoint \(a\), let \(Y\) consist of its columns of \(X\) and \(U_Y\) of its parameters. Define the free weight
\[
 F_u(p)=\frac{\delta^2}{r_u(p)^2+\delta^2}.
\]
We have the matrix inequality on the compression
\[
                         YY^*\le 4(F_a)_E.                                \tag{U5}
\]
Indeed, using \(D(u_j)v_j=0\),
\[
 (r_a)_E Y=-\delta A_E Y+B Y(aI-U_Y)+Y(a^2I-U_Y^2).
\]
As \(|u_j-a|\le\delta/4\), this has operator norm at most
\(\delta(1+2.9/4)\|Y\|\). Hence
\(\|(F_a)_E^{-1/2}Y\|^2\le(1+(1+2.9/4)^2)/1.1<4\).
In addition \(F_{u_j}(p)\le3F_a(p)\) for **all** momenta. For \(|p+u_je|\le1.5\) the difference \(|r_a-r_{u_j}|\le.76\delta\), and \(1+(|x|+.76)^2\le3(1+x^2)\). At lengths \(s>1.5\) the relative change in \(r_{u_j}\) is bounded by \((2s+.0125).0125/(s^2-1)<.04\).

## 3. Correcting and averaging the vectors [proved]

Extend \(v_j\) by zero. Let \(\chi(p)=(1-5|p-e|)_+\), \(C=[A,\chi]=A\chi-\chi A\). Then
\[
 H_{u_j}\chi v_j=\delta C v_j ,
\]
since \(\chi H_{u_j}v_j=0\) by the compressed equation. Define \(G_u=r_u/(r_u^2+\delta^2)\) and
\[
 y_j=\chi v_j-\delta G_{u_j} C v_j,\qquad
 m_j=\|F_{u_j}^{1/2} C v_j\|^2.
\]
These are admissible test vectors because \(r_uG_u\) is bounded. One has
\[
 H_{u_j}y_j=\delta F_{u_j} C v_j-\delta^2 A G_{u_j} C v_j .
\]
By \(F_u^2+\delta^2G_u^2=F_u\),
\[
 \|H_{u_j}y_j\|\le\sqrt2\,\delta\sqrt{m_j},\qquad
 \|\chi v_j-y_j\|\le\sqrt{m_j}.
\]
Consequently for each \(k\),
\[
 g^2\sum_j\|\chi v_j\|^2\le (g+\sqrt2\,\delta)^2\sum_jm_j .               \tag{U6}
\]
Both sides can be bounded by expressions independent of choices of bases. By (U4), the sum on the left before the factor \(g^2\) is at least
\((1/2.9)\sum_{p\in k+\Gamma^*}\chi(p)^2\). By (U5) and \(F_{u_j}\le3 F_a\), the sum on the right before its factor is at most
\[
 12\sum_{a}\sum_{p,p'\in k+\Gamma^*}
       F_a(p')|C_{p'p}|^2 F_a(p),                                        \tag{U7}
\]
where \(a\) ranges over bin midpoints. To see this, first sum \(\|F_a^{1/2} CY\|_{\rm HS}^2\) in each bin, applying (U5) to \(YY^*\) extended by zeros, then enlarge the input sum to all momenta.

Integrate these two comparison expressions in (U6) over a reciprocal fundamental domain with unnormalized \(dk\). The translates tile \(\mathbb R^3\). The integrated lower bound for the first sum is
\[
 D_*=\frac1{2.9}\int_{\mathbb R^3}\chi(p)^2\,dp
     =\frac{4\pi(1/5)^3}{30\cdot2.9}>.00115 .
\]
For a transfer \(q=p'-p\), \(|C_{p'p}|^2\le\min(1,25|q|^2)|\widehat V(q)|^2\); in particular \(q=0\) gives zero. The integrated upper bound (U7) uses
\[
 \int_{\mathbb R^3} F_a(p) F_a(p+q)\,dp
          \le \frac{\pi^3\delta^2}{2|q|}\qquad(q\ne0).
\]
Translate \(p\) by \(ae\). With cylindrical coordinates along \(q\), set \(s=|p|^2-1,\ t=|p+q|^2-1\). The measure is \(ds\,dt\,d\theta/(4|q|)\). Enlarge the integration in \(s,t\) to the full plane and use \(\int\delta^2/(s^2+\delta^2)\,ds=\pi\delta\). This calculation works even for transfers tangent to the energy sphere. Since \(\min(1,25|q|^2)/|q|\le5\), the needed upper bound after integration is
\[
 M_*=12\,(1.1/\delta)\,5\pi^3\delta^2/2 <1024\delta.
\]
This use of the comparison expressions avoids any need to select the crossing eigenvectors measurably.

Now \(\sqrt{M_*/D_*}\le1000\sqrt\delta\). If \(\delta\le1/4000000\), (U6) gives \(g\le 2000\sqrt2\,\delta^{3/2}\). Recalling (U2) and the larger-\(\delta\) estimate proves (U1).

## 4. Audit

**Numerical.** The script crossings.py in scripts/ tests (U3)–(U7) on finite matrices including repeated roots, the free overlap by numerical angular integration, the weight comparison and the constants. See crossings.out. These finite tests are evidence only.

**Seed and source use [proved as used].** The correction and overlap ideas were suggested by attempt-B, Theorem D, steps 3–4, and attempt-C, Theorem A. The compressed crossings, frame identities and momentum cutoff argument here do not require those proofs. The only spectral inputs are the ones detailed in NOTES.md, in particular Proposition 3.16 and Theorems 3.8, 4.14 of K. Pankrashkin, [Spectral theory of differential operators (2022)](https://uol.de/f/5/inst/mathe/personen/konstantin.pankrashkin/spec22/spectral-2022-lectures.pdf). I use ordinary Fourier series and finite-dimensional linear algebra.

**Limit [heuristic].** The one-step correction leaves the norm of a shell error at resolution \(\delta\). The estimate counts Fourier overlap at that resolution even if the true gap is much smaller. The argument does not reach the square law for general media.

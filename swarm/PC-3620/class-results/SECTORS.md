# Large-scale modulation of three-dimensional media

**Theorem 7 (proved).** Use the mid-gap variables of [NOTES.md](NOTES.md) in 3D, for either equation. Here neither the slow part nor the rapid part needs to depend on fewer than three variables. Fix \(0<h\le1/4\), set \(A=10^5/h,\ Y=\log(2/\delta)\), and define
\[
      S^2=\sum_{0<|q|<h}|q|^2|v_q|^2 .
\]
Partition the reciprocal vectors with \(||q|-2|<h\) into a set \(Z\) and finitely many sets \(B_j\). Choose any centres \(\xi_j\in\mathbb R^3,\ 1\le|\xi_j|\le3\), and let
\[
   Z_0^2=\sum_{q\in Z}|v_q|^2,\qquad
   B_0=\sum_j\left[\sum_{q\in B_j}
                  \left(1+\frac{|q-\xi_j|}{\delta}\right)|v_q|^2\right]^{1/2}.
\]
Empty sets are allowed. Then for every admissible profile and \(0<\delta\le1/2\),
\[
         w\le A^{40}Y^6\big(\delta^2(1+B_0)+\delta S+\delta^{3/2}Z_0\big).
                                                                  \tag{S1}
\]

**Proved, examples.** If the low frequencies below \(h\) lie in \(|q|\le K\delta\), then \(S\le K\delta\). More generally the same hypothesis on \(S\) only bounds the root-mean-square gradient of this part of the profile. The conclusion is a square bound up to logarithms provided the exceptional annulus near 2 has squared Fourier mass at most \(K\delta\) outside \(N\) balls of radii \(K\delta\) centred in that annulus. Indeed \(B_0\le\sqrt{N(1+K)}\) by Cauchy–Schwarz and Parseval. This allows arbitrarily many slow harmonics in all directions, also as envelopes multiplying a fixed number of carrier plane waves, even at exact backscattering. It allows unlimited additional harmonics separated from 0 and 2, and the spread condition defining \(B_0\) permits tails. These examples require only the full profile to obey its original pointwise bound. The constants are independent of all periods. At the opposite extreme with arbitrary power on \(|q|=2\), just taking the whole annulus as \(Z\) would cost a term of order \(\delta^{3/2}\) up to logarithms.

**Proof guide.** Split the sphere into fixed angular sectors. Keep *all* couplings within each sector. Under a change of quasi-momentum by order \(\delta\), a sector has a uniformly positive velocity in its own direction. Two sectors separated from both coincidence and antipodal incidence admit an exact two-variable spectral average, proved below for arbitrary coupling matrices. At the angular boundaries charge small transfers in trace norm. At backscattering charge the area of the two spherical shells relevant to an entire cluster of transfers. In both cases a one-variable spectral average on each side suffices. The inertia comparison is related to seed C Lemma 1. It is included in the proof. All mathematical statements in S.1–S.6 are **proved**.

## S.1. Matrix spectral averages

For notation, \(\|M\|_{\rm HS}^2=\operatorname{tr}(M^*M)\), \(\|M\|_1=\operatorname{tr}\sqrt{M^*M}\) in this file. Other matrix norms without subscripts are operator norms. First let \(X(x)=X_0+xL\) be a finite Hermitian pencil with \(L\ge I\). For a bounded nonnegative integrable function \(\phi\) of compact support, continuous except at finitely many points,
\[
                    \int_\mathbb R \phi(X(x))\,dx
                            \ \le \|\phi\|_{L^1} I .             \tag{S2}
\]
Second, consider two Hermitian pencils on different finite spaces,
\[
   X=X_0+xL+yM,\qquad X'=X_0'+xL'+yM'.
\]
Suppose
\[
       \Delta=L\otimes\overline{M'}-M\otimes\overline{L'}\ge d I,\qquad d>0 .
\]
For a rectangular matrix \(F\) from the primed to the unprimed space, and \(\phi,\psi\) as above, we have
\[
   \int_{\mathbb R^2}\|\phi(X)^{1/2} F\psi(X')^{1/2}\|_{\rm HS}^2\,dx\,dy
      \le d^{-1}\|\phi\|_{L^1}\|\psi\|_{L^1}\|F\|_{\rm HS}^2 .   \tag{S3}
\]
For our application it suffices to take the weights continuous or indicators of closed intervals times continuous weights. In general in these two statements one may obtain bounds at discontinuities by upper continuous approximation.

Here is a proof. First assume the spectra are simple off null sets. For (S2) an eigenvalue has derivative \(\langle u,Lu\rangle\) for its normalized eigenvector \(u\). At all preimages of a fixed energy the vectors are mutually \(L\)-orthogonal, by subtracting eigenvalue equations. Changing variables from \(x\) to energy and summing the contributions gives the bound by the orthogonality of \(L^{1/2}u/\sqrt{\langle u,Lu\rangle}\) and \(\|L^{-1/2}\|\le1\).

For (S3) take one eigenvalue from each matrix with normalized eigenvectors \(u,v\), and put \(z=u\otimes\bar v\). The Jacobian of the two energies as functions of \(x,y\) is \(\langle z,\Delta z\rangle\), by differentiating each eigenvalue. The coefficient \(\langle u,Fv\rangle\) is the pairing of \(z\) with the vector of entries \(F_{ij}\) in tensor order. At two distinct preimages of the same two energies with vectors \(u,v\) and \(\tilde u,\tilde v\), the two rows
\[
 (\langle u,L\tilde u\rangle,\langle u,M\tilde u\rangle),\qquad
 \overline{(\langle v,L'\tilde v\rangle,\langle v,M'\tilde v\rangle)}
\]
annihilate the same real vector, the difference of parameters. Their determinant vanishes, giving \(\langle z,\Delta\tilde z\rangle=0\).
Thus after the change of variables the sum over preimages of the squared coefficients divided by the Jacobians is at most \(d^{-1}\|F\|_{\rm HS}^2\). This is just Bessel's inequality for the orthonormal vectors \(\Delta^{1/2}z/\sqrt{\langle z,\Delta z\rangle}\) applied to \(\Delta^{-1/2}\) times the vector of entries. The changes of variables can be performed on countably many local inverse neighborhoods of the simple eigenvalue branches made disjoint by taking successive differences. Locally, eigenvalues are smooth by the implicit equation for a simple polynomial root, and the derivative formulas follow by pairing the differentiated eigenvector equation (a normalized eigenvector may be chosen smoothly using a nonzero minor).

Finally approximate the constant matrices by ones having simple spectra at the origin, keeping the velocities fixed. The new exceptional sets have measure zero as zero sets of nonzero discriminant polynomials. For continuous nonnegative weights take the limit by finite-dimensional functional calculus and Fatou's inequality. Bounded weights of the stated type admit continuous majorants with integral arbitrarily close, giving (S2)–(S3) in general.

## S.2. Linearization and the supply of crossings

Suppose (S1) fails. By §2 of NOTES.md, \(w\le4\delta\). Set
\[
 t=w/64,\qquad r=10\delta,\qquad b=h^2/1000,\qquad \eta=h/100.
\]
Then \(\delta<4A^{-40}\), \(\delta^2<t\le\delta/16\), \(Y>100\). Let \(k\) run over a reciprocal cell \(\mathcal B\). Keep momenta \(p\in k+\Gamma^*\) in the fixed shell \(||p|^2-1|\le b\). Use one scalar degree of freedom per momentum, or in Maxwell two transverse components in some orthonormal frame at \(p\). Compress \(V\) in these coordinates to obtain a Hermitian contraction \(\mathcal V\). Its \(p,p'\) block has squared Hilbert–Schmidt norm at most \(2|v_{p-p'}|^2\).

Allow the additional displacement \(s\in\mathbb R^3,\ |s|\le r\). With \(k\) fixed we keep the same finite set and matrix and use
\[
       H(s)=F(s)-\delta\mathcal V,\qquad F_p(s)=|p|^2-1+2p\cdot s.
\]
We claim \(H(s)\) has no eigenvalues in \((-t,t)\).

Indeed embed a unit vector into the physical fibre at \(k+s\). In Maxwell rotate each frame by the shortest rotation taking \(p/|p|\) to \((p+s)/|p+s|\). The change in the embedding norm is at most \(3r\), by the chordal distance formula for the rotation and \(|p|\ge .99\). Thus the change of the compressed potential norm is at most \(6r\), and the free symbol differs just by \(|s|^2\). On the complement the free operator minus one has inverse bounded by \(2/b\). This follows from the shell cut and \(r\ll b\), using \(||p+s|-|p||\le r\) also for distant modes, and eigenvalue \(-1\) on all longitudinal Maxwell modes. Add the outside correction \(\delta(L-1)_{\rm out}^{-1}\Pi_{\rm out}V u\) to the embedded vector \(u\) as in L.1 of LAYERED.md, with \(L\) the free operator. The norm only increases. In the residual the outside term of order \(\delta\) cancels, leaving at most \(2\delta^2/b\) from acting on the correction with the potential. Thus (4) of NOTES.md gives
\[
                 w/4\le\|H(s)y\|+r^2+6\delta r+2\delta^2/b,\qquad \|y\|=1.
\]
This test passes to the cell first on finite Fourier sums and then by truncating the outside correction in the free graph norm. Our assumption on \(w\) proves the claim.

Take a maximal \(\eta\)-separated set of unit vectors \(n_i\) (Euclidean distance). It has at most \(16/\eta^2\le A^2\) members by disjointness of chordal caps of radius \(\eta/2\) and the area formula \(\pi a^2\) for chordal radius \(a\). Assign \(p\) to the nearest \(n_i\) in direction, breaking ties by index. The direction differs from \(n_i\) by at most \(\eta\). Write \(\mathcal V_d\) for the block diagonal part in these sectors and let \(D=F(s)-\delta\mathcal V_d\).

Use an overline on expressions depending on \(s\) for \(r^{-3}\int_{|s|\le r}(\cdot)\,ds\), of mass \(4\pi/3\). Then
\[
           \int_{\mathcal B}\overline{N_D(-t/3,t/3)}\,dk\ge t/100 ,       \tag{S4}
\]
where \(N_D\) counts eigenvalues with multiplicity. In each sector vary \(x=s\cdot n_i\) from \(-r/2\) to \(r/2\), keeping \(|s-xn_i|\le r/4\) fixed. The ordered eigenvalues are increasing with all secant slopes between 1 and 3 by the bounds on \(2p\cdot n_i\) and the finite variational principle. At the first endpoint the span of the modes \(|p|^2-1\le\delta\) has quadratic form below \(-t/3\) on unit vectors. At the other endpoint the span for \(|p|^2-1\ge-\delta\) has form above \(t/3\), using \(|2p\cdot(s-xn_i)|\le 3\eta r/4\) and \(\delta\|\mathcal V_d\|\le\delta\). Thus at least as many ordered levels as modes with \(||p|^2-1|\le\delta\) cross the interval, each spending length at least \(2t/9\) in it. The transverse area is \(\pi r^2/16\). After integrating in \(k\) the number of these modes is at least \(8\delta\), since summing over reciprocal translates unfolds the integral to \(d^3p\). These bounds give (S4).

## S.3. Radial estimates

Put \(R=(|D|+t)^{-1/2}\), with \(R_l,R_h\) its parts on \(|D|\le\delta\), \(|D|>\delta\), respectively. Use radial projections \(\Pi_L\) in the kept shell for \(||p|^2-1|\le\delta\) when \(L=\delta\), and \(L/2<||p|^2-1|\le L\) for \(L=2^j\delta,\ j\ge1\) up to the first radius covering the shell. Here \(L\) as an index denotes a number. We have
\[
 \begin{split}
   \|\Pi_L\overline{R_l^2}\Pi_L\|&\le A^3Y\delta/L^2,\\
   \|R_h\Pi_L\|^2&\le A^3/L,\qquad
   \|\Pi_L\overline{R^2}\Pi_L\|\le A^4Y/L .                     \tag{S5}
 \end{split}
\]
Also if a pair of sectors admits orthonormal parameter directions \(e_1,e_2\) in which the determinant of projected velocities \(2p,2p'\) is \(\ge h/2\) for **every** pair of momenta in the two sectors, then a fixed rectangular matrix \(M=\Pi_L M\Pi_J\) between them satisfies
\[
   \overline{\|R_l M R_l\|_{\rm HS}^2}
       \le A^4 Y^2\frac{\delta^2}{L^2J^2}\|M\|_{\rm HS}^2 .       \tag{S6}
\]
The \(R_l\)'s act in the respective sectors. All averages concern the fixed, unshifted sector sets. The matrices being estimated can depend on \(k\), but are independent of \(s\).

For (S5) first apply (S2) in direction \(n_i\) with
\(\phi(\lambda)=\mathbf1_{|\lambda|\le\delta}/(|\lambda|+t)\).
The integral of \(\phi\) is at most \(2Y\), so \(\|\overline{R_l^2}\|\le2\pi Y/r\). Before the radial improvement in (S6), (S3) in directions \(e_1,e_2\) with the third coordinate fixed gives an upper bound
\(16Y^2/(h r^2)\) times the squared Hilbert–Schmidt norm. Here the velocity matrices are diagonal, so the determinant condition gives the required positivity of the tensor matrix. We extended the one- or two-coordinate integrals to the full lines or planes for these nonnegative integrands.

To obtain radial factors consider an eigenvector \(u\) of \(D\) with eigenvalue \(\lambda\), \(|\lambda|\le\delta\). For \(L\ge512\delta\) and \(p\) in the indicated piece,
\[
 u_p=\frac{\delta}{|p|^2-1}\sum_{m\ge0}
       \left(\frac{\lambda-2p\cdot s}{|p|^2-1}\right)^m(\mathcal V_d u)_p .
\]
Expanding into monomials in \(\lambda/\delta,s_i/r\) expresses \(\Pi_L u\) as a sum of scalars of modulus at most 1 times fixed matrices applied to \(u\). The sum of their norms is at most
\[
  \frac{2\delta}{L}\sum_{m\ge0}
             \left[\frac{2(\delta+9r)}{L}\right]^m\le4\delta/L .
\]
Indeed each \(|2p_i|\le3\), and one can expand as words before combining like terms. For smaller \(L\) just use \(\Pi_L u\) itself. Thus in all cases the sum of norms is at most \(512\delta/L\). All these matrices stay in the same sector. Substitute this expansion at each relevant end of a matrix element in the eigenbasis. In the square root of the averaged sum of weighted squared elements, the triangle inequality permits summing over words outside the norm. Each scalar contraction can be dropped there, so (S2) or (S3) applies to each fixed matrix. This gives the first bound of (S5) and (S6), since \(512^4\cdot16/(100h)<A^4\).

For the high part use \(1/\delta\) for \(\|R_h\|^2\) when \(L<512\delta\). Otherwise \(P=\mathbf1_{|D|\le L/4}\) satisfies
\[
 (L/2-3r)\|\Pi_L P\|\le \|\Pi_L D P\|+\delta
                             \le (L/4)\|\Pi_L P\|+\delta .
\]
Here \(F\) commutes with \(\Pi_L\), and \(DP=PDP\). Hence \(\|\Pi_L P\|\le8\delta/L\), which gives \(\|R_h\Pi_L\|^2\le4/L+64\delta/L^2\) by splitting at \(L/4\). This completes (S5).

## S.4. Costs for a fixed block of transfers

Write \(\mathcal I(f)=\int_{\mathcal B}\overline f\,dk\). For a set \(E\) of transfers define \(M\) to be the part of \(\Pi_L(\mathcal V-\mathcal V_d)\Pi_J\) with \(p-p'\in E\). Denote \(\sigma_E^2=\sum_{q\in E}|v_q|^2\). No separate bound on the multiplication operator of a portion of the Fourier series will be needed.

**Geometric estimates.** For \(Q=|q|>0\), the volume where the two squared lengths of \(p,p-q\) are within \(L,J\) of 1 is at most \(2\pi LJ/Q\). Indeed cylindrical coordinates about \(q\) give the volume element \(d|p|^2\,d|p-q|^2\,d\theta/(4Q)\). Consequently, whenever all \(Q\ge h\),
\[
                     \int_{\mathcal B}\|M\|_{\rm HS}^2\,dk
                             \le (4\pi/h)LJ\,\sigma_E^2.          \tag{S7}
\]

We will use two additional estimates for special sets of transfers.

* For \(0<|q|\le u\) the two momenta can be in distinct sectors only if the segment between them meets one of the at most \(A^4\) bisecting planes through 0. Each end is then within distance \(u\) of that plane. Intersecting this belt with a shell of squared radial half-width \(L\) costs at most \(20Lu\) in volume, by spherical coordinates along the plane normal. Counting two components per momentum and allowing either end gives
  \[
    \int_{\mathcal B}\operatorname{rank}M\,dk\le A^5 u\min(L,J),\qquad
    \int_{\mathcal B}\|M\|_{\rm HS}^2\,dk
       \le A^5 u\min(L,J)\sigma_E^2.                             \tag{S8}
  \]
  For the rank just count the possible rows or columns. For the squared norm first fix \(q\) and then sum.
* Suppose \(|q-\xi|\le u\), \(1\le|\xi|\le3\), \(h\le|q|\). Every possible row has \(||p-\xi|^2-1|\le J+10u\), by the upper bounds on the lengths. Likewise columns satisfy the translated condition with \(L\). Using the two-shell bound with the **single centre** \(\xi\) thus gives
  \[
          \int_{\mathcal B}\operatorname{rank} M\,dk
                  \le 200\big(LJ+u\min(L,J)\big).                 \tag{S9}
  \]

**Trace norm.** For \(M=\Pi_L M\Pi_J\) fixed in \(s\), (S5) implies
\[
 \overline{\|R M R\|_1}\le\frac{A^4Y}{\sqrt{LJ}}\|M\|_1,\qquad
 \overline{\|R_l M R_l\|_1}\le\frac{A^3Y\delta}{LJ}\|M\|_1.         \tag{S10}
\]
Indeed factor \(M=C D_1\) by splitting its singular values into square roots, with \(\Pi_L C=C,\ D_1\Pi_J=D_1,\ \|C\|_{\rm HS}^2=\|D_1\|_{\rm HS}^2=\|M\|_1\). Use \(\|UV\|_1\le\|U\|_{\rm HS}\|V\|_{\rm HS}\), which follows by duality with contractions and Hilbert–Schmidt Cauchy–Schwarz, and then Cauchy–Schwarz in \(s\). The trace norm duality itself follows immediately by a singular value decomposition. Also
\[
           \int_{\mathcal B}\|M\|_1\,dk
             \le \Big(\int_{\mathcal B}\operatorname{rank}M\,dk\Big)^{1/2}
                    \Big(\int_{\mathcal B}\|M\|_{\rm HS}^2\,dk\Big)^{1/2}.
\]
For (S8), this and the first bound of (S10) give
\[
                   \mathcal I(\|R M R\|_1)\le A^9Y u\,\sigma_E .        \tag{S11}
\]
For (S9) use (S7) and the second bound of (S10), obtaining
\[
            \mathcal I(\|R_l M R_l\|_1)
                 \le A^5 Y\delta\sqrt{1+u/\delta}\,\sigma_E             \tag{S12}
\]
because \(L,J\ge\delta\).

**Squared Hilbert–Schmidt norm.** For any \(E\) with \(|q|\ge h\),
\[
 \mathcal I(\|R_h M R\|_{\rm HS}^2+\|R_l M R_h\|_{\rm HS}^2)
                   \le A^9Y\,\sigma_E^2 .                              \tag{S13}
\]
In the first term use \(\|R_h\Pi_L\|^2\le A^3/L\) pointwise, then average the remaining squared norm using (S5) on the right and (S7). The second term uses the reversed order. With both ends low, use \(1/t\) pointwise on one side and the low estimate in (S5) on the side with larger radial index. This gives
\[
               \mathcal I(\|R_l M R_l\|_{\rm HS}^2)
                       \le A^5 Y(\delta/t)\sigma_E^2 .                 \tag{S14}
\]
This last estimate will only be used on \(Z\).

For the transfers \(h\le |q|\) and \(||q|-2|\ge h\) the stronger result is
\[
               \mathcal I(\|R_l M R_l\|_{\rm HS}^2)
                       \le A^6 Y^2\sigma_E^2 .                         \tag{S15}
\]
To see this, \(|q|\le 2-h\) on any contributing pair by the thin shell. For their unit directions the chord length is in \([h-2b,2-h+2b]\). The sine of the angle is at least \(h/2\), by the formula \(a\sqrt{1-a^2/4}\) in terms of chord length \(a\) and checking both endpoints. Take axes in their plane with orientation giving positive determinant. For any other pair in those sectors the unit directions move at most \(2\eta\) each, so the projected determinant changes by at most \(4\eta\) for unit directions. Restoring the lengths \(2|p|,2|p'|\) gives determinant at least \(h/2\) for all pairs. Apply (S6) on each sector pair for which there is a contribution. Squared Hilbert–Schmidt norms add across the blocks since \(R_l\) preserves sectors. Now (S7) gives (S15), using \(\delta^2/(LJ)\le1\).

## S.5. Summing the bounds

Form the weighted perturbation
\[
                         X=-\delta R(\mathcal V-\mathcal V_d)R.
\]
We decompose it into a part \(X_1\) estimated in trace norm and a part \(X_2\) estimated in squared Hilbert–Schmidt norm. Taking their Hermitian parts at the end preserves the sum and does not increase either norm.

1. Put all \(0<|q|<h\) in \(X_1\). Group \(|q|\) dyadically with outer radii \(u=\delta,2\delta,\ldots\), the first group including everything up to \(\delta\). There are at most \(4Y\) radii for these and any of the dyadic groupings below (last needed radius at most 16, \(Y>100\)). Each \(u\sigma_E\le\delta+2S\), using Parseval in the first group. By (S11), after summing also over \(L,J\) and multiplying by \(\delta\) the cost in integrated trace norm is at most
   \(64 A^9 Y^4\delta(\delta+2S)\).
2. For the remaining transfers use \(R M R=R_h M R+R_l M R_h+R_l M R_l\). Put the first two terms in \(X_2\), with all these transfers considered together. For the last term, put the \(B_j\) in \(X_1\), grouping \(|q-\xi_j|\) dyadically as before for each \(j\). At any one radius \(u\) the sum over \(j\) of \(\sqrt{1+u/\delta}\,\sigma_E\) is at most \(\sqrt2 B_0\). Thus (S12) gives a cost at most \(64\sqrt2 A^5Y^4\delta^2 B_0\).
3. Put the remaining low-low terms in \(X_2\), with the \(Z\) transfers together and the transfers in (S15) together. Including the high terms of step 2 there are at most \(4(4Y)^2\) matrices. The square of the norm of a sum is at most this number times the sum of the squared norms. By (S13)–(S15), Parseval, and the prefactor \(\delta\),
   \[
        \mathcal I(\|X_2\|_{\rm HS}^2)
                 \le A^{12}Y^6\big(\delta^2+\delta^3 Z_0^2/t\big).
   \]
The first two steps give
\[
            \mathcal I(\|X_1\|_1)
                 \le A^{11}Y^4\big(\delta^2(1+B_0)+\delta S\big).
\]

## S.6. Inertia comparison

Since \(D-\delta(\mathcal V-\mathcal V_d)=H(s)\) has no spectrum in \((-t,t)\),
\[
            N_D(-t/3,t/3)\le8\|X_1\|_1+32\|X_2\|_{\rm HS}^2 .        \tag{S16}
\]
Indeed make the congruence by \(R\) on \(H(s)\mp t\), giving \(R(D\mp t)R+X_1+X_2\). Congruence preserves the negative and nonpositive counts by the maximal dimension of subspaces with the respective signs. Remove the spectral parts of the two Hermitian \(X_j\)'s above \(1/4\) in modulus. Their total rank is at most \(4\|X_1\|_1+16\|X_2\|_{\rm HS}^2\), and each count changes by at most that rank by passing to kernels. The remaining sum is bounded between \(\pm I/2\). Thus the strict negative count for the minus shift before the rank error is at least the number of eigenvalues of \(D\) below \(t/3\), by inspecting \((d-t)/(|d|+t)\). The nonpositive count for the plus shift is at most the number at or below \(-t/3\). The original counts agree because of the gap, proving (S16).

Integrate (S16) and apply (S4). Since \(64 t=w>A^{40}Y^6\delta^{3/2}Z_0\) we have \(\delta^3 Z_0^2/t\le\delta^{3/2}Z_0\). It follows that
\[
      t/100\le A^{14}Y^6\big(\delta^2(1+B_0)+\delta S+\delta^{3/2}Z_0\big),
\]
contradicting the assumed failure of (S1).

## S.7. Tests and limitations

**Numerical.** The Python scripts and corresponding text outputs are in scripts/ and output/. The tests use moderate constants to check the estimates well inside the analytic bounds.

* sector_pencils.py solves the two-parameter eigenvalue equations by vectorizing both pencils, independently differentiates the branches, checks orthogonality at common energies and also integrates (S2) and (S3) on a mesh. The maximum error in weighted orthogonality for the tested \(2\times3,4\times5,5\times4\) pairs was below \(3\cdot10^{-13}\). The one-variable midpoint rule differed from the full-line bound by up to \(5\cdot10^{-4}\) in relative value. It uses discontinuous weights.
* sector_weights.py tests the radial expansion, one- and two-sided weights, trace norm step, crossing lower bound and mixed inertia bound on finite matrices. Radial pieces include \(L/\delta=1,1024,8192\). The integrated crossing count in the small examples was about 1.5 times the lower bound.
* sector_geometry.py tests the determinant margins including pairs near the edge of the allowed annulus, the angular belt and translated-shell estimates, and Maxwell frame rotation and the outside lift. The largest ratio of the full residual error to \(\delta^2\) in the three small tests was about 106, with \(|s|=10\delta\). It also tests large-constant arithmetic.

**Refuted extension.** The two-variable estimate cannot simply omit transversality. With scalar \(X=x,\ X'=-x\) on \([-1,1]^2\), unit coupling and both weights \(\mathbf1_{[-a,a]}\), the integral equals \(4a\) for \(0<a<1\), so no constant times \(a^2\) suffices. This calculation is also in sector_pencils.py.

**Limitations.** Near backscattering it matters whether a cluster can be charged to a single pair of shells. Near zero, the angular boundary estimate pays \(\delta S\) up to logarithms. Thus (S1) by itself still allows an intermediate-scale example with \(S\gg\delta\) or power spread over a growing number of antipodal clusters to evade the square estimate. Failure of this estimate to give the square power for such a family is not evidence that a gap exists.

## S.8. Uniform estimate for an entire low-frequency annulus

**Theorem 8 (proved).** Keep every definition and hypothesis of Theorem 7. Suppose \(0<a\le h\) and the nonzero Fourier coefficients with \(0<|q|<h\) all have \(|q|\le a\). Put
\[
 U=a\sum_{0<|q|<h}\frac{|v_q|^2}{\max(|q|,\delta^2)}.
\]
Then (S1) strengthens to
\[
     w\le A^{40}Y^6\big[\delta^2(1+B_0)+\min(\delta S,\delta^2 U)
                                     +\delta^{3/2} Z_0\big].             \tag{S17}
\]
In particular **every** annulus \(a/K\le |q|\le a\) for the low part, \(K\ge1\), gives \(U\le K\), with constants independent of the radius \(a\), directions, amplitudes and number of modes. It may be combined with the higher frequencies in Theorem 7. The scale \(a\) can be much larger than \(\delta\) or much smaller. The estimate includes the entire ball out to \(a\) when Fourier power falls sufficiently towards the centre. For instance if the squared mass of nonzero low modes in \(|q|\le s\) is at most \(K(s/a)^{1+\epsilon}\) for \(0<s\le a,\ \epsilon>0\), grouping in \(2^{-j-1}a<|q|\le2^{-j}a\) gives \(U\le2K/(1-2^{-\epsilon})\).

**Idea.** The price \(1/|q|\) in the free-shell argument is now offset by a factor \(a\) from the volume of a strip around the sector boundaries. We only have to compare the interacting spectral weight with the free one in that strip. Bad singular values can be removed by linear constraints on successive enlargements of the strip. The following argument is independent of the trace norm bound (S11).

**Proof.** It suffices to prove the estimate with \(\delta^2 U\) in place of the minimum. Again assume failure and use S.2, now with the sector partition rotated by a uniform rotation. For the probability calculation, take the first vector of a rotated frame uniform on the unit sphere and the second uniform on the perpendicular circle, and take their oriented cross product for the third. The resulting law is invariant under left rotations, so every fixed plane normal becomes uniform. The lower bound (S4) holds for every such partition. Below, \(\mathcal I_*\) means \(\mathcal I\) followed by expectation over rotations.

No two momenta in a common sector have distance \(\ge h\) by the bounds on \(b,\eta\). Write
\[
    F_*=F-\delta v_0,\qquad T=|F_*|+t,\qquad
    D=F_* - D_1,\qquad D_1=\delta(\mathcal V_d-v_0 I).
\]
Every nonzero entry of \(D_1\) has transfer length at most \(a\), as do those of \(D_2\), defined as the \(0<|q|<h\) part of \(\delta(\mathcal V-\mathcal V_d)\). Choose \(N=\lceil4Y\rceil\). Let \(\Lambda_j\) denote the projection onto momenta within distance \((j+1)a\) of the union of all sector bisecting planes, \(0\le j\le N\). Then
\[
             D_2=\Lambda_0 D_2\Lambda_0,\qquad
             \Lambda_j D_1=\Lambda_j D_1\Lambda_{j+1}\quad(j<N).
\]
Define
\[
       B=T^{-1/2}\Lambda_N D_1\Lambda_N T^{-1/2},\qquad
       C=T^{-1/2}D_2T^{-1/2}.
\]
We have
\[
             \mathcal I_*(\|B\|_{\rm HS}^2+\|C\|_{\rm HS}^2)
                       \le A^6\delta^2 Y^3 U .                        \tag{S18}
\]
Indeed for each kept \(p\), its probability of inclusion in \(\Lambda_N\) is at most \(2 A^4(N+1)a\) by uniform spherical height. After this bound, unfold \(k\) and change variables to \(p+s\). For each \(s\), each weight \(1/T\) is the free weight with squared radius \(m=1+\delta v_0+|s|^2\), between .9 and 1.1. Both momenta are of length at most 2. The integral of the product of weights is at most
\[
                      \frac{200Y^2}{\max(|q|,t)}.
\]
For the bound with \(|q|\) use the cylindrical coordinates of (S7) and \(\int_0^4 dv/(|v-m|+t)\le6Y\). For the bound with \(t\) use Cauchy–Schwarz and integrate \(4\pi\sqrt v/2\) against the square of the same radial weight, giving at most \(8\pi/t\) for the squared integral norm. Sum over transfers, recalling the two-component bound in S.2, \(t\ge\delta^2,\ N\le5Y\) and the mass \(4\pi/3\) of the \(s\)-average. This gives (S18).

**Local weight comparison (proved).** For each fixed fibre and all fixed parameters, there is a subspace \(G\) of codimension at most \(1280 Y^2\|B\|_{\rm HS}^2\) on which
\[
               \|T^{1/2}\Lambda_0 R f\|\le16\sqrt Y\,\|f\|,
                       \qquad f\in G,\quad R=(|D|+t)^{-1/2}.          \tag{S19}
\]
To prove this, let \(B_r\) be the spectral part of \(B\) of modulus \(>1/8\), rank at most \(64\|B\|_{\rm HS}^2\). Split \(D\) by absolute energy, with dyadic outer radii \(u=t,2t,\ldots\) until covering its spectrum of modulus below 1. Include all energies of modulus \(\le t\) in the first piece and use disjoint pieces thereafter. There are at most \(4Y\) of them. With \(P_u\) denoting the projection on one such piece, impose for each \(u\), writing \(y=R P_u f\),
\[
                   B_r T^{1/2}\Lambda_{j+1} y=0\qquad(0\le j<N).
\]
This gives at most the stated codimension. Set \(m_j=\|T^{1/2}\Lambda_j y\|\). The portion with \(T\le2u\) costs at most \(\sqrt{2u}\,\|y\|\). On \(T>2u\), \(|F_*|=T-t\ge T/2\). Use \(F_*y=Dy+D_1 y\), with \(\|Dy\|\le u\|y\|\). The contribution there to \(m_j\) is at most
\[
    2(2u)^{-1/2}u\|y\|
       +2\|\Lambda_j B T^{1/2}\Lambda_{j+1} y\|
      \le \sqrt{2u}\|y\|+\tfrac14 m_{j+1}.
\]
In this step the original matrix \(D_1\) has the restricted transfers. The truncated matrix \(B-B_r\) need have no locality property because the constraints are imposed separately for each enlargement. Consequently
\[
     m_j\le3\sqrt u\,\|y\|+\tfrac14 m_{j+1},\qquad
     m_N\le2\|y\|,\qquad m_0\le5\sqrt u\,\|y\|.
\]
Here \(2\cdot4^{-N}\le\sqrt t\). Since \(\|y\|\le\sqrt{2/u}\|P_u f\|\), summing over \(u\) by Cauchy–Schwarz proves (S19).

**Completion (proved).** Let \(P_G\) be projection onto \(G\). The part \(-R D_2 R\) of the weighted perturbation compressed on both sides by \(P_G\) has squared Hilbert–Schmidt norm at most \(16^4Y^2\|C\|_{\rm HS}^2\), by factoring it through \(T^{1/2}\Lambda_0 R P_G\) and its adjoint. What is left has rank at most \(2\operatorname{codim}G\). Thus (S18) bounds the integrated rank and the integrated squared norm each by \(A^8\delta^2Y^5 U\). These are finite matrix operations, or can be bounded pointwise by the displayed measurable norms without choosing any subspace measurably.

For \(|q|\ge h\) keep S.5 steps 2 and 3, valid for every rotation. Add the newly estimated compressed part to \(X_2\), at most doubling both contributions to the squared norm. The extra rank adds at most twice itself in (S16). Integrating now gives
\[
     t/100\le A^{15}Y^6
                   \big(\delta^2(1+B_0+U)+\delta^{3/2}Z_0\big),
\]
by the same absorption of \(\delta^3 Z_0^2/t\) as in S.6. This contradicts the assumed failure and proves (S17).

**Numerical.** sector_walls.py tests the simultaneous kernel constraints, local weight recurrence, compressed norm and rank estimates on banded matrices, as well as (S18)'s spherical height and radial integral bounds. In a 216-dimensional case, the discarded spectral part of \(B\) had rank 2, the joint constraints had codimension 61 and the actual remainder rank was 6. The local norm divided by \(\sqrt u\) was at most .90 in this case. In other tests the constraints essentially zeroed the entire central strip. A first adaptive integral near \(|q|\sim t=10^{-8}\) gave convergence warnings. The final integration uses the signed logarithm of one plus the absolute radial deviation in units of \(t\). The largest scaled radial cost was below 20 versus the bound 200.

**Limitations.** A narrow strip is effective because *all* same-sector transfers are limited by \(a\). Two comparable portions of power at very different radii below \(h\) can make (S18) expensive even if both radii tend to zero. The proof as written needs a second argument to treat that case at the square power.

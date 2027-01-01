# A certified finite command, including downstream propagation

**Status. Computer-assisted proof.** We use **continuous piecewise linear interpolation**, zero outside a finite record. The signals have exactly the prescribed discrete data, including the normings, under ideal real-valued control. Each sample is specified by a dyadic number and, for a selected subset, by the unique solution in a very small interval about that number. These records have corners and hence no exact Fourier cutoff. The bandwidth-limited analog theorem in [exact-drive.md](exact-drive.md) and the clock, bandwidth, quantization and noise studies in [optics.md](optics.md) are separate.

The downstream certificate treats the actual interpolated pulse under the full-line focusing NLS, **including the radiation**. It uses neither time stepping nor a claim that the interpolation is reflectionless. The key is (G1) in [radiation.md](radiation.md), which bounds the excess part of the two Jost columns using only the energy left over after the selected eigenvalues. The local spectra are ordinary hard counts in the three disks of radius \(49/200\) centered at \(-1/2+i,i,1/2+i\).

## 1. Command definition

The two arms of a pair use identical stored lists of \(N\) poles. For each input archive `drive_N_A.npz` or `drive_N_B.npz`, possibly with a trial suffix, treat the numbers as exact binary data. The array `q` has \(m+1\) entries at the knots
\[
                       x_i=(i-m/2)h,\quad i=0,\ldots,m,\qquad W=mh.
\]
The first and last are zero. For the array `sel`, address \(s=2i\) means the real component of knot \(i\), and \(s=2i+1\) its imaginary component. Add the corresponding integer in `base` of the associated `drive_witness` file times \(2^{-220}\). These are the **centers** of the controls. All unselected components are fixed. The exact setting is the unique solution of the real equations below with the selected components in a closed max-norm ball of radius \(r\) about these centers. The radius is \(2^{-81}\) for \(N=32\) and \(2^{-105}\) for \(N=64,128\). The enclosure and the convergent iteration give real-valued commands to arbitrary precision. Programming the midpoints alone is a further, exceptionally small, physical rounding.

The entries `z,zet,y` define \(z_j,b_j=\zeta_j\exp(2\eta_j y_j)\) in (2) of [proof.md](proof.md). We use the same sampling law and seeds as the other experiments. The rigorous argument needs only these binary inputs and the control lists. [drive.py](code/drive.py) and [drive.cpp](code/drive.cpp) **numerically** generate candidates. They start with the sampled reflectionless wave with an inverse interpolation correction of minus one twelfth of the centered second difference. Newton steps use the full real Jacobian over the interior knots and the least-norm solution of the linearized equation, implemented through the row Gram matrix. Then pivoted QR selects \(4N\) real controls. Computed matching cuts, weights and controls are proposals. Their correctness does not depend on accuracy of this numerical design.

## 2. Certifying a solution with all specified eigenvalues

Let \(S(a,b;z)\) be the unnormalized ZS transfer from \(a\) to \(b\), also when \(a>b\). At the knot \(x_{c_j}\) of `cuts`, with \(k_j\) the corresponding integer in `scale`, impose
\[
   F_j=2^{-k_j}\left[
    S(-W/2,x_{c_j};z_j)e_1+
        b_j S(W/2,x_{c_j};z_j)e_2\right]=0 .                           \tag{K1}
\]
The two incoming free phases from the two ends coincide because the record is symmetric. Hence, after multiplication by that common phase, (K1) enforces exactly the decaying solution and the required proportionality \(-b_j\). The two vectors are nonzero by invertibility. The arbitrary power of two is a preconditioner. The \(4N\) rows are real and imaginary components of these equations. Only the selected \(4N\) variables move in the rigorous check.

[drivecheck.py](code/drivecheck.py) uses FLINT real and complex balls at 288 bits. One exact segment at the center, with values \(a,b\) and coordinate \(u\in[0,1]\), solves
\[
   T'(u)=(P+u Q)T(u),\quad
   P=h[-iz\sigma_3+R_a],\quad Q=h R_{b-a},\quad T(0)=I,\qquad
   R_c=\begin{pmatrix}0&c\\-\bar c&0\end{pmatrix}.
\]
Thus for coefficients \(T_{-1}=0,T_0=I\) use
\[
                   j T_j=P T_{j-1}+ Q T_{j-2}.
\]
Differentiate the recurrence for the selected real controls on that segment. Equivalently the pair \((T,\partial T)\) has a block triangular generator with diagonal copies of the original and the derivative below. In row-sum norm the two augmented coefficient matrices have bounds \(A=h(|z|+|a|+1)\), \(B=h(|b-a|+1)\). The variable changes one real quadrature of one endpoint. At Taylor radius \(s>1\), on complex \(|u|=s\), integration along a radius gives norm at most \(\exp(s A+s^2 B/2)\). Cauchy estimation can be sharpened here. The series of entry norms is coefficientwise bounded by that of \(\exp(Au+Bu^2/2)\) by the same recurrence. Consequently the **sum** of the tails in each entry at 1 beyond degree \(d\le72\) is at most
\[
                      s^{-d-1}\exp(s A+s^2 B/2).
\]
For 32 poles we use \(s=13,d=72\). At larger sizes the code can choose a different radius and a shorter series. In a segment with no selected variables the two extra 1's in the bounds for \(A,B\) can be dropped. The final tail bound must pass an explicit check against \(10^{-48}\) at every segment. The code adds this error to each real and imaginary component of the step and of each first derivative. For reverse propagation use the adjugate and its linear differential since the determinant is exactly one. Product-rule differentiation of the balanced matrix product tree encloses the exact \(F,J_F\) at the control center.

To control the entire box, write each transfer as a multivariate power series in the chosen real control changes. Use sums of row-sum norms of its coefficient matrices. For a node let \(w\) bound its constant matrix, \(k\) the coefficient sum of degree one and \(\ell\) the sum over degrees \(j\ge2\) weighted by \(R^{j-2}\), where \(R=2r\). In a segment the sum of generator perturbation norms is at most \(2h\) at each local time, since the two interpolation weights add to one and each endpoint has at most two quadratures. The ordered series of perturbations about the center has degree-\(j\) coefficient sum at most
\[
           e^{h(|z|+\max(|a|,|b|))}(2h)^j/j! .
\]
One uses the same argument for backward evolution. Thus one may take \(k=e(2h)\) and \(\ell=e(2h)^2\) with \(e=\exp(h(|z|+\max(|a|,|b|)+2))\), or both zero on a fixed segment. At a product \(B A\), use the norm of the actual ball product for its new constant bound, and for the two other bounds use
\[
   w_B k_A+w_A k_B,\qquad
   w_B\ell_A+w_A\ell_B+(k_B+R\ell_B)(k_A+R\ell_A).
\]
This follows by convolution, allowing variables shared by both factors. For each row of (K1) combine the resulting \(\ell\)'s with the absolute values of the scalar factors on its two sides. Let \(A_*\) bound the result over all rows.

On the radius-\(r\) box the Jacobian change in max-row-sum norm is at most \(2r A_*\), since \(j r^{j-1}\le2r R^{j-2}\) for \(j\ge2\). The verifier inverts the central Jacobian with balls. For \(K=J_F(0)^{-1}\) it checks
\[
               \|K F(0)\|_\infty<r/2,\qquad 2r\|K\|_\infty A_*<1/2.
\]
The map \(u\mapsto u-K F(u)\) is a contraction taking the box into itself. Its fixed point exists, is unique there and satisfies (K1). The witness file gives checked upper bounds on the powers of two needed in these inequalities. The optional refinement mode performs preliminary Newton corrections using the same enclosures, rounding to denominator \(2^{220}\). No refinement accuracy is assumed in verification.


## 3. No additional eigenvalues

This check also excludes multiplicity above one. Compute \(E\) exactly up to the central ball and box errors by adding
\[
        h\big(|a|^2+|b|^2+\Re(a\bar b)\big)/3
\]
over the segments, now using the box for the endpoints. With \(\Delta=E-4\sum\eta_j\), verify \(0<W\Delta<1/4\).

To prove that this suffices, the elementary Blaschke bound on any finite sublist of zeros and the coefficient of \(-\log|a_\infty(iY)|\) at infinity give \(4\sum\Im z\le E\) for such a sublist, counting multiplicity. An additional zero would therefore have height at most \(\Delta/4\). Divide the transmission by the known Blaschke product of the \(N\) distinct roots. This gives a contractive analytic scalar with log budget \(\Delta\) in (R5). Letting the line height go to zero by Fatou gives
\[
           \int_\mathbb R -\log |a_\infty(u)|\,du\le\pi\Delta/2 .
\]
On the closed upper half-plane the scalar has Lipschitz constant \(2W\), by Duhamel on the normalized contracted transfer whose generator has spectral derivative of norm 2. At the real part \(u_0\) of the proposed extra zero we would have \(|a_\infty(u_0)|\le W\Delta/2<1/8\). This also covers a real zero. Integrating \(-\log(1/8+2W|u-u_0|)\) where positive gives a lower bound
\[
            W^{-1}\,[1-(1+\log 8)/8]>\pi/(8W)
\]
on the same integral. This contradicts the verified upper bound. Thus every solution certified in §2 has exactly the claimed discrete data and there is no real zero.

## 4. Checking the propagated measurements

**Use [driveout.py](code/driveout.py) after verifying the inputs with [drivecheck.py](code/drivecheck.py).** The output check uses the preceding upper enclosure of the energy excess and the known \(z_j,b_j\), including the bound for unsampled between-knot locations. It works at both times \(0,L/2\), on \([-L,0]\) and \([0,L]\). Here \(L\) is the exact dyadic obtained from the floating \(N/M\), as stored in each result. The calculation uses (G2),(G4) of the [excess-energy identity](radiation.md).

The reference soliton at each end of a window is evaluated using the all-pole ball dressing and product polynomials of [finite-pairs.md](finite-pairs.md). Write
\[
     D(z)=P(z)/d(z),\qquad d(z)=\prod_j(z-\bar z_j).
\]
For the intensity error in (G2), the integral \(J\) is calculated by the residue theorem on the upper half-plane, since the rational integrand on the line decays as \(O(|z|^{-2})\). Explicitly
\[
      J=2i\sum_j
         \frac{P_{21}(z_j)}{d(z_j)}
           \frac{\overline{P_{21}(\bar z_j)}}{\prod_{a\ne j}(z_j-z_a)} .
\]
The integrated soliton intensity from the left edge of the line uses (11). Bound its change by (G2), subtract the resulting half-line enclosures, then divide by \(L\).

For a circle \(z=c+r w,\ |w|=1\), form the polynomial matrices \(P=P_{\rm left}(z),\,Q=P_{\rm right}(z)\) in \(w\). The normalized soliton transfer has numerator
\[
   V(w)=Q\operatorname{diag}(1,e^{2izL})\operatorname{adj}(P)
\]
and denominator \(d(z)\prod_j(z-z_j)\). This follows by writing \(D_{\rm right}\operatorname{diag}(1,e^{2izL})D_{\rm left}^{-1}\). The target contours avoid all denominator roots, as checked directly. Let \(U\) be the polynomial matrix replacing the exponential by its Taylor series at \(w=0\) through order \(k-1\) for \(k>2rL=s\). With \(v_{k-1}=e^{2icL}(2irL)^{k-1}/(k-1)!\), the uniform tail is at most \(|v_{k-1}|(s/k)/(1-s/(k+1))\). Multiply by the sum of absolute coefficient norms of all four polynomials multiplying that exponential. This gives a Frobenius error bound \(\epsilon\) for \(U-V\).

Take \(d_*=\sqrt{\Delta_{\rm up}/(4(\Im c-r))}\) and, for \(N=32\), \(\lambda=2d_* /(1-d_*)\), with \(d_*<1\) verified. The program proves strict positivity on the whole circle of the real trigonometric polynomial
\[
   |U_{11}|^2-\frac{11}{10}\lambda^2\sum_{a,b}|U_{ab}|^2
                         -11\epsilon^2(1+\lambda)^2 .                   \tag{K2}
\]
Indeed multiplication by \(w^m\), \(m\) the maximal degree of the entries, turns (K2) into a polynomial using conjugation and coefficient reversal. By repeated Graeffe squaring and strict dominance of one coefficient it has no unit-circle zero. More precisely \(p(w)=f(w^2)+w g(w^2)\) is replaced by \(f(w)^2-wg(w)^2\), whose roots are the squared roots with multiplicity. When a coefficient of degree \(k\) dominates all others together, Rouché gives \(k\) roots inside and none on the circle for the transformed and original polynomials. Check the count \(m\) for the shifted polynomial and check positivity at \(w=1\). Continuity gives the claimed sign.

Since \((a+b)^2\le(11/10)a^2+11b^2\), we have \(|U_{11}|>\lambda\|U\|_F+\epsilon(1+\lambda)\). Thus \(U_{11}\) and \(V_{11}\) have equal winding and \(|V_{11}|>\lambda\|V\|_F\). For the 32-pole calculation the normalized soliton transfer now passes (G4) with strict dominance. The modification at larger sizes is given just below. The actual disk count of the compact pulse under NLS is the winding of \(U_{11}\), obtained by another polynomial check, less the number of known poles inside the test circle. Although there are removable zeros in the transfer formula, counting this difference of windings only uses the identity on the boundary. It counts zeros of the entire cut transmission.

For \(N\ge64\) the code makes a sharper comparison. Put \(s=d_* /(1-d_*)\) and replace \(\lambda\) by \(s\sqrt{2+s^2}\) in (K2). In (G3), \(I+H_y\) and \(\operatorname{adj}(I+H_x)\) have both diagonal entries nonzero throughout the probe disk. Also the determinant of \(I+H_x\) is nonzero there, by the norm bound. After removal of these nonvanishing analytic scalar factors the actual entry has the form
\[
             (1,\alpha)T_s(1,\beta)^t,\qquad
                    |\alpha|,|\beta|\le s .
\]
Here one divides the first row of the left factor and first column of the adjugate by their first components. By Cauchy–Schwarz the difference from \((T_s)_{11}\) is at most \(\sqrt{2s^2+s^4}\|T_s\|_F\). The same inequality (K2) therefore proves the required Rouché comparison. The coarser test did not certify one probe on the first 64-pole A launch. We changed this bound while keeping the drive, probes and target fixed.

All decisions here are on ball enclosures. The degree of the exponential approximant, the proposed dominant index and some display diagnostics can use floating point. The approximation error, inequalities and root counts are separately checked. In each output record the intensity endpoints and \(J\) bounds are in units of \(10^{-8}\), and counts are integers.


## 5. Certified finite results

**Computer-assisted.** Each listed pair shares the full prescribed discrete spectrum. For \(W\Delta\) the table uses verified upper endpoints. The last column is \(L\mathcal S\) using the ordinary integer counts, first at launch and then at \(T=1/2\). Decimal contrast endpoints here are rounded outwards. The lengths \(L\) are the exact binary values in the output files, numerically \(N/1.003\).

| \(N\), trial | Segments | \(W\Delta\) A | \(W\Delta\) B | Launch \(\mathcal C\) | Propagated \(\mathcal C\) | \(L\mathcal S\) |
|---|---:|---:|---:|---:|---:|---:|
|32, 0|1536|.218746|.188263|[−.19314, −.17928]|[−.37750, −.35658]|−1, −1|
|32, 1|3072|.030441|.008782|[.09939, .10026]|[.21507, .21912]|−2, 2|
|64, 0|6144|.040066|.035014|[.01525, .01882]|[.11669, .11981]|−3, 3|
|128, 0|12288|.206022|.195594|[.19958, .20094]|[.60769, .61019]|−10, 11|

In the [128-pole output](results/drive_output_128_0.json) the propagated counts in spectral order left to right are \((5,17,12)\) and \((7,12,9)\) in the left and right cells of A, \((6,10,6)\) and \((12,14,8)\) in B. Thus \(L\mathcal S=(12-7)-(6-12)=11\). The first 32-pole example has a negative downstream contrast. Neither the signs of the finite realizations nor their launch intensity differences are fixed by the continuum design.

To repeat from the enclosing directory use `bash submission/reproduce.sh commands`. For just the larger pair, after building the libraries as in [README.md](README.md), run

~~~sh
python3 submission/code/drivecheck.py --n 128
python3 submission/code/driveout.py --n 128
~~~

The first checks both input files with their witness integers, the second checks both arms and planes and compares all recorded bounds. For new candidate generation see `check_commands create` in [reproduce.sh](reproduce.sh). The candidates at 32 poles use 8 and 16 segments per unit of physical \(x\), respectively. The larger ones use 16. The verification depends only on their stored dyadic values. The [digital extension](digital.md) verifies a specific rounded command even where a dyadic approximation to a root of (K1) no longer solves it.


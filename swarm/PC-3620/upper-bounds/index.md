# A lower bound for the period and the band index at every gap

**Proved.** Let \(0<\delta\le 2^{-2000}\) and put
\[
        a_3=5/6,\qquad a_2=8/9,\qquad a_{\rm M}=5/6 .
\]
At **every** gap in the three problems, every nonzero period vector has length at least \(2^{-500}\delta^{-a_d}\) in midgap wavelengths. For Maxwell use \(d=3\) and \(a_{\rm M}\). The band index below the gap for any lattice of periods is at least
\[
                  2^{-1600}\delta^{-d a_d}.                     \tag{I1}
\]
In particular the powers for the index are \(5/2\) in both 3D problems and \(16/9\) in the plane. The constants are very conservative. These are necessary conditions for a gap of **any** positive width, with no regularity or aspect ratio condition.

The starting observation is that the occupied band count in a gap has vanishing nonconstant Fourier coefficients as a function of quasi-momentum. The free count has an explicitly oscillating coefficient. To control their difference we use the rank estimates of [uniform.md](uniform.md) and calculate the signed count change of each first-order cylinder. In a period direction the calculation reduces to an oscillatory trace of a propagator at a *single time*, the period length. The proof includes a bound on that trace that accounts for all orders in the potential.

All statements in §§1–6 are **proved**. This proof uses the operator, trace and geometric conventions of [NOTES.md](NOTES.md) and [uniform.md](uniform.md).

## 1. Normalization and a comparison of counts

Use (1) of NOTES.md with normalized contrast \(e_{\rm old}\), potential \(V_{\rm old}\) and factor \(a\) as there. Remove the mean by one additional rescaling. If \(m\) is the cell mean of \(V_{\rm old}\), put
\[
  e=2e_{\rm old}/(1+e_{\rm old}m),\quad V=(V_{\rm old}-m)/2,\quad
    x'=\sqrt{a(1+e_{\rm old}m)\lambda_c}\,x .
\]
Here \(V\) is expressed in the new coordinates. Thus \(e\le4\delta,\ \|V\|_\infty\le1,\ V_0=0\). The mass is \(1+eV\) and the free energy being tested is 1. Denote the transverse dimension by \(n=d-1\), the number of polarizations by \(k=1,2\) as in the uniform proof, the base quasi-momentum by \(b\), and the reciprocal lattice by \(\Gamma\). For the rest of this file \(L\) is a length in the \(x'\) coordinates.

Except at the reciprocal lattice points there is a constant integer \(N\) of bands below the gap, with multiplicity. Here is a verification including the Maxwell convention. At every fibre the full \(H=H_0-eV\) has a positive lower norm bound at zero by (1) and the finite-vector continuity argument of §2 of [winding.md](winding.md), using continuity of the full free polynomial symbol in either problem. For Maxwell split into transverse and longitudinal spaces, with projections at the individual momenta \(b+q\ne0\). Eliminate the longitudinal part of the electric equation. At a positive spectral parameter \(\lambda\) this gives the transverse pencil with free diagonal \(|b+q|^2\) and mass
\[
  M_{\rm eff}=M_{TT}-M_{TL}M_{LL}^{-1}M_{LT},
                      \qquad M=1+eV .
\]
The mass lies between \(1-e\) and \(1+e\) by minimizing the mass form over the longitudinal input. It differs from \(M_{TT}\) by at most \(2e^2\). At 1 the reduced operator is invertible by the full lower bound and block inversion. The scalar case uses \(M\) directly. These positive mass pencils have discrete fibre spectra by compactness of the free transverse resolvent, or compactness of the form-domain unit ball in the cell \(L^2\) norm by Fourier truncation. For a form proof take the inverse at \(-1\) after mass conjugation. It maps the unit ball to a form-bounded set, compact after closure by that truncation and bounded multiplication by the square root of mass. The number below 1 is the negative index of the reduced operator there by congruence. In Maxwell the positive eigenvalues agree with the magnetic ones including multiplicity by curl as in (1), and at the indicated quasi-momenta the transverse Laplacian has no kernel.

The index is locally constant. To compare nearby transverse spaces use rotations at each label taking the old unit momentum to the new one, equal to the identity on the orthogonal complement of their plane. Their distances to identity tend uniformly to zero since the old momenta stay away from zero. After identification the mass varies continuously in operator norm, and the change of free diagonal times a fixed resolvent tends to zero by the diagonal formula. The resolvent identity on a contour around the lower spectrum now gives continuity of the negative projection. Projections at norm distance less than one have the same rank by injectivity of each on the range of the other. The complement of the lattice is path connected in these dimensions, proving the assertion. Use
\[
                   N_0(b)= k\sum_{q\in\Gamma}{\bf1}_{|b+q|<1}.
\]

Use the random sectors of §1 of the uniform proof. On **single** sectors we will choose fixed axes for which the same bounds in that section hold. On pairs no change of axes is made. Write \(C,C_i,C_{\rm diag}=\bigoplus_i C_i\) for the physical annular operators in that proof, and \(C_{i,0}\) for \(C_i\) with the potential omitted. Let \(\ell=\log_2(2/e)\). For later use we give the precise sufficient hypothesis on \(t\):
\[
 \begin{gathered}
  2^{300}\ell^{18} e^2\le t< e,\qquad D=|C_{\rm diag}|+16t,\\
  D^{-1/2}(C-C_{\rm diag})D^{-1/2}=K_s+K_r,\qquad
      \|K_s\|\le1/8,\qquad
      \mathbb E\int_{\mathcal B}\operatorname{rank}K_r\,db\le t .
 \end{gathered}                                                   \tag{I2}
\]
In particular (I2) holds with \(t=2^{400}e^{(n+3)/3}\) by §11 of the uniform proof, including the possibility of replacing the weights by \(|C_i|+16t\).

For a cylinder \(i\) use \(L_i,A_i\) of that proof and write
\[
 \Delta_i(b)=\sum_{\text{labels and components}}
       \left({\bf1}_{L_i<0}-{\bf1}_{A_i<0}\right)_{\nu\nu} .
\]
This sum of diagonal entries is absolutely convergent. At free diagonal value \(l\) the absolute difference is at most \(\min(1,e^2/l^2)\), since the coordinate vector has residual at most \(e\) at \(l\) by bounded perturbation, and the spectral mass on the wrong side of zero costs at least \(l^2\) per unit mass in the squared residual. The transverse aperture is bounded, so the diagonal majorant is summable by the bounded number of lattice points per fixed-size box for a fixed lattice. Its integral is finite also by unfolding. We claim
\[
          \mathbb E\int_{\mathcal B}
            \left|N-N_0(b)-\sum_i\Delta_i(b)\right|\,db
                             \le 2^{60}t .                        \tag{I3}
\]

We supply the comparison in detail. The complement of the physical annulus has free diagonal of modulus at least \(2^{-8}\). Its negative count stays unchanged by a perturbation of norm at most \(2e\), by the straight-line perturbation and the resolvent argument above. Its inverse after perturbation has norm at most 512. Eliminating this block on the reduced space gives \(C\) up to error of norm at most \(2^{12}e^2\), by the complementary inverse bound, the mass correction and the two off-diagonal factors of norm at most \(2e\). The total negative index is the sum of the complementary negative index and that of the Schur complement. Indeed subtract the solution to the off-diagonal equation as a triangular change of variables in the form to diagonalize the two blocks, preserving the index.

For a Hermitian matrix \(A\), changing it by a perturbation of norm at most \(1/4\) after weighting on both sides by \((|A|+s)^{-1/2}\), plus rank \(r\), changes its negative count by at most the count of \(|A|\le s\) plus \(r\). Use the positive and negative spectral subspaces outside the window, intersect with the kernel of the rank term after undoing the weights, and test the signs of the forms. Thus by (I2) it suffices so far to pay the rank in (I2) and the count of \(|C_{\rm diag}|\le16t\). The additional \(2^{12}e^2\) is within the norm budget by the lower bound on \(t\).

For any sector, (S18) and the derivation of (R25) give for the diagonal difference \(C_i^\sharp-L_i\), weighted on both sides by \((|L_i|+t)^{-1/2}\), norm at most \(1/16\) apart from a rank \(r_i\) costing at most \(t\) in integrated dimension. In fact (S18) holds with this \(t\), since its proof only uses \(e/\sqrt t\le 1,\ t<e\), the number of windows, and the chart geometry. Its small term \(2^{24}e/\sqrt t\) is less than \(1/32\) and truncation at \(1/32\) costs at most \(2^{111}\ell^{10}e^2\).

The count of \(|C_i|\le16t\) is at most \(r_i\) plus the count of \(|L_i|\le2^{16}t\). In fact (S17) sends that physical spectral subspace by \(Z_i\) to a space where \(\|C_i^\sharp x\|\le64t\|x\|\). Impose the kernel constraint for the rank error and write \(D_i=|L_i|+t\). Then
\[
 \|D_i^{1/2}x\|\le\|D_i^{-1/2}L_i x\|+\sqrt t\|x\|
       \le 65\sqrt t\|x\|+\tfrac1{16}\|D_i^{1/2}x\|,
\]
forcing the dimension bound by intersecting with the complement of the stated \(L_i\) window.

Also, writing \(n_-\) for the negative count,
\[
 \left|n_-(C_i)-n_-(C_{i,0})-\Delta_i(b)\right|
            \le r_i+\operatorname{rank}{\bf1}_{|L_i|\le2t}       \tag{I4}
\]
almost everywhere. Here a finite-section justification is useful because the full cylinders are unbounded below. Truncate \(A_i,L_i,C_i^\sharp\) to \(|A_i|\le m'\) and let \(m'\to\infty\). For large \(m'\) the negative count difference of \(C_i^\sharp\) and \(A_i\) on this section is exactly \(n_-(C_i)-n_-(C_{i,0})\), by (S17) and the identical free complement. The truncated \(L_i\) has resolvents, extended by zero, converging in norm to those of \(L_i\) at imaginary parts greater than \(2e\) in modulus. This follows by the geometric series and the norm convergence for the free diagonal, with factors of the perturbation between successive free resolvents. In particular the corresponding continuous functions of \(L_i\) vanishing at infinity converge in norm. For this last implication one may use the coordinate \((l-i)/(l+i)\) sending the real line with infinity to the unit circle. Laurent polynomials there approximate continuous functions uniformly by Fejér averaging. Subtract their value at infinity, and expand them in the two resolvents at \(\pm i\). Thus the truncated weighted differences converge in norm, since the unweighted difference is bounded and both weights converge. The singular count above \(1/8\) on the section is eventually at most \(r_i\) by the \(1/16\) bound. The count of \(|L_i|\le t\) there is eventually at most the full count in \(|L_i|\le 2t\), by continuous majorization equal to one on the smaller window and supported inside the larger (use the norm convergence and injectivity on the finite-dimensional space).

The negative count difference of the sections of \(L_i,A_i\) tends to \(\Delta_i\), by the same summable diagonal majorant. For almost every fibre there is no zero eigenvalue of \(L_i\), by (P5). The scalar spectral measures on each coordinate thus converge on the negative half-line by continuous approximation and tightness at infinity. Tightness follows from the bounded second moment there at fixed coordinate, again by the residual estimate. Applying the finite count argument gives (I4). By (P5) each of the cylinder counts just used costs at most \(2^{21}t\) after integration, even with the free complement in the bounded disk. Summing these estimates over at most \(2^{27}\) labels gives (I3).

## 2. Fourier coefficients of the signed count change

Fix a nonzero direct lattice vector \(X\) of length \(L\). For sector \(i\), if its reference has absolute cosine at least \(1/\sqrt2\) with \(X\), choose axis \(X/L\). Otherwise choose as axis the normalized projection of that reference onto \(X^\perp\). Both choices give the same bounds on the graphs, projection radii and edge estimates as §1 of the uniform proof. They depend only on the reference and \(X\), before the random shifts. The second choice makes the coefficient of \(\Delta_i\) at \(X\) zero. For the first choice we have
\[
 \int_{\mathcal B} e^{i b\cdot X}\Delta_i(b)\,db
       =\frac{\sigma}{iL}\ \tau\!\left(
                   e^{i\sigma L d(p)}(U(L)-I)\right),            \tag{I5}
\]
where \(U(s)=e^{is H_{f,\sigma}}e^{-is H_i}\) is the interaction representation on that sector.

To see this, unfold the diagonal entries at label zero as in (P5), since \(q\cdot X\in2\pi\mathbb Z\) for every reciprocal vector. Write the cylinder as \(L_i(p,0)+\sigma z\) at base point \((p,z)\). For each zero-label coordinate at \(p\), let \(\nu\) be the spectral measure of \(L_i(p,0)\) minus that for \(A_i(p,0)\). This is a difference of two probability measures with finite first absolute moments. At axial frequency zero the integral in \(z\) of the diagonal difference is
\(-\int l\,d\nu(l)=0\) by the zero mean of \(V\). At axial frequency \(L\) it is
\(\sigma\int e^{-i\sigma L l}\,d\nu(l)/(iL)\).
Both identities follow by integrating differences of half-line indicators, subtracting the one at \(l=0\) to make the individual integrals finite. They hold with the multiplicity sum as well. The free group on the zero label at \(z=0\) contributes \(e^{i\sigma L d(p)}\) on the left of the interaction representation. This proves (I5). No infinite trace of an individual negative projection is being used.

## 3. A trace estimate at a period length

For \(L\ge 16,\ e L\le2^{-100}\), we claim
\[
   \mathbb E\left|\tau\!\left(e^{i\sigma L d(p)}(U(L)-I)\right)\right|
                \le 2^{290} (eL)^2 L^{-n/2}\log_2^4(2+L).       \tag{I6}
\]
The expectation is over the random angular partition. This estimate uses two different cancellations. A pair of large transverse steps costs little after integration in their respective times. Away from \(p=0\) one also has oscillation in the leading phase \(L d(p)\).

Write \(P={\bf1}_{I_i}\), \(B=P M_\sigma^* V M_\sigma P\), and
\[
 B(s)=e^{isH_{f,\sigma}} B e^{-isH_{f,\sigma}} .
\]
The order \(m'\) term of the time series of \(U(L)-I\), without \((i\sigma e)^{m'}\), is the integral of \(B(s_1)\cdots B(s_{m'})\) on \(0\le s_{m'}\le\cdots\le s_1\le L\). Denote the order below by \(j\). The linear term has zero diagonal. The series is norm dominated by the exponential series, and the trace aperture has finite mass. We can use finite Fourier polynomials approximating \(V\) by the bounded means of NOTES.md. The series and the trace pass to the limit by strong convergence, testing the zero label and using the bounded disk. All estimates below are uniform for these approximations.

Use \(a_0=L^{-1/2}\). For \(Q>0\) multiply entries by
\[
 m_Q(u)=\prod_{l=1}^n \left(2(1-|u_l|/(2Q))_+
                                    -(1-|u_l|/Q)_+\right).
\]
The multiplier equals one in the cube of radius \(Q\) in maximum norm and vanishes outside radius \(2Q\), with values in \([0,1]\). Its operator action on a matrix costs at most \(3^n\), by writing each tent factor as an average of diagonal unitary conjugations. Indeed the tent is the normalized autocorrelation of an interval indicator, hence the Fourier transform of a probability by Plancherel. This works for transverse projections of arbitrary reciprocal lattices.

In the product of \(j\ge2\) factors start with all factors cut off at \(a_0\). Then telescope from \(Q\) to \(2Q\) for dyadic \(Q\ge a_0\) through a cutoff at least 2, at which point all entries in the sector are retained. At each step telescope the individual factors, so one has multiplier \(m_{2Q}-m_Q\) and every other factor either \(m_Q\) or \(m_{2Q}\). On the diagonal the term with **all other factors** replaced by \(m_{Q/(4j)}\) vanishes. Indeed the distinguished transverse step has maximum norm at least \(Q\) and the others could not sum to its negative. Subtract that term and telescope again. We have obtained at most \(j^2\) products per scale, each with at least two marked factors with \(|u|\ge Q/(4j)\). All steps have \(|u|\le6Q\). Every mask costs at most 18 in operator norm.

### 3.1. Differentiating in the base momentum

For each of these products and the all-small product (using \(Q=a_0\) for that one), write each factor as \(P K(s)P\), where \(K\) includes the smooth frames, the mask and the free conjugation. We use \(K\) on \(|p|,|p'|\le .81\). We can smooth \(P\) by convolution with a nonnegative kernel of arbitrarily small radius less than .005. In this argument denote the smoothed factor also by \(P\). It is supported in \(|p|\le .77\), and
\[
      0\le P\le1,\qquad
            \sup_p\mathbb E|\partial_l P(p)|\le 2^{18}.         \tag{I7}
\]
Indeed before smoothing the expected absolute change under a small displacement is bounded by \(2^{14}\) times the displacement by the edge estimate, and this persists by convolution. Take the limit of differences. After the estimates take the smoothing radius to zero by dominated convergence of the finite products with finite Fourier support, or by strong convergence.

The derivatives below are common translations in the transverse argument, not derivatives of the label cutoffs. On the fixed aperture for \(K\), differentiating \(K(s)\) through order \(l=0,1,2\) gives operator norm bounded by
\[
                   2^{6+24l}(1+LQ)^l .                         \tag{I8}
\]
Here the aperture is imposed *after* differentiation. To check this use the frame bounds of (S8), (R10) for the original frame, namely \(1,128,2^{16}\). Differentiating the phase costs a commutator with a diagonal \(\partial d\), times \(s\), and differentiating again costs either two such commutators or one with \(\partial^2d\). A commutator with a diagonal function of Lipschitz constant \(K_0\) on the disk costs at most \(2^{13}K_0 Q\) times the operator norm for a matrix supported on \(|u|\le6Q\). For example group into cubes of side \(6Q\). Each row and column cube has at most \(5^n\) neighbors. The diagonal functions on a pair differ from one common value by at most \(32K_0 Q\) on each side, giving the claim by Cauchy–Schwarz. One can also use the smaller side \(4Q\) since \(|u|_\infty\le4Q\). Now \(\partial d,\partial^2 d\) have Lipschitz bounds 32 and \(2^{10}\), respectively. These estimates and the product rule give (I8).

We record the radial integration bounds used with (I8). Partition the input momentum near zero and into shells of dyadic radii \(H\le1\), using a smooth cutoff one on \(|p|\le H\), zero on \(|p|\ge2H\) and differences between successive cutoffs. For example use the quintic of (R9) on the rescaled transition. On a shell \(H\le |p|\le4H\), integrate by parts in \(p\) against \(e^{i\sigma L d(p)}\) using
\[
               \nabla d/|\nabla d|^2=-d(p)p/|p|^2 .
\]
Only the region \(|p|<.8\) is needed. A step that differentiates a product factor costs at most \(2^{12}/(LH)\) in the other multiplier. A step on the cutoff or vector field costs at most \(2^{12}/(LH^2)\). For two steps the same bounds multiply with constant at most \(2^{32}\) in place of the product of \(2^{12}\)'s. Indeed the cutoff has derivatives through order two bounded by \(64 H^{-l}\) on the shell, and the vector field through order two by \(2^{10}H^{-1-l}\), directly by differentiation. These bounds also follow from the product rule in the divergence formula. All integrations are of the zero-label diagonal entries. Differentiating a product of covariant matrices differentiates its factors with the same common translation.

If a derivative hits \(P\), estimate that term immediately, with no further integration by parts. For input \(|p|\le4H\) and \(Q\le H\), every intermediate momentum lies within \((4+6j)H\) of zero. Thus inside the trace the differentiated \(P\) has expected first norm at most \(2^{30}j^2 H^n\) by (I7) and volume, after this restriction. Use cyclicity (P4) and operator norms for the other factors. In particular a cutoff derivative at the first step contributes at most \(2^{60+10j} H^n/(LH)\) per term before time integration. The same estimate with an extra factor \(2^{40}(1+LQ+1/H)/(LH)\) covers a first hit on the second step. These bounds also cover derivatives on the end projections. It is the product trace that is estimated this way, without estimating the absolute integral of an oscillatory kernel by its value at one point.

### 3.2. The all-small product

On \(|p|\le2a_0\) the volume bound gives \(2^{10+6j}a_0^n\) for the trace at fixed times. On each subsequent shell \(H\ge a_0\), integrate twice as above, stopping at the first hit on a \(P\). Since \(1/H\le\sqrt L=L a_0\), the contributions with a hit are bounded by \(2^{110+16j}a_0^n\) in expectation, using \(H^n/(LH)\le a_0^n\). The others cost at most
\[
   2^{110+16j} H^n
            \left(\frac{1+L a_0+1/H}{L H}\right)^2
               \le 2^{114+16j} a_0^n .
\]
Here we used (I8) and \(H^n(a_0/H)^2\le a_0^n\). The constants allow at most \(100j^2\) product-rule terms, summing over coordinate directions, by grouping all terms with derivatives on the exterior multiplier. Integrating in the ordered times costs at most \(L^j\).

### 3.3. Products with marked steps

At each scale \(Q\) of the telescoping sum, use the inner cutoff at \(H=Q\) and the shells \(H\ge Q\) of §3.1, stopping when the accumulated cutoff equals one on the aperture. If \(Q\ge1\) use just the inner part. On the outer shells integrate **once** by parts. For terms hitting \(P\) the estimate in §3.1, followed by the time volume bound \(L^j\), suffices. In fact \(H^n/(LH)\le a_0^n\) there. For the rest of the outer terms the cost of integration by parts, including the smooth derivative in (I8), is bounded by
\[
        2^{50+10j}\frac{1+LQ+1/H}{LH}
                 \le 2^{52+10j}Q/H .
\]
Here a differentiated \(K\) is regarded as normalized by \(1+LQ\) and the operators are bounded in operator norm, except that we still need to estimate the trace. For the inner terms take \(Q/H=1\) and no derivative.

For the trace use the following improvement on the two marked factors. Impose \(|p|,|p'|\le R=(4+6j)H\) on all the factors after differentiation, in addition to the fixed aperture restriction. This does not change the diagonal product by the step supports. At a marked factor, integrate in its time variable over any interval in \([0,L]\) of length \(s\). For the factor or its first derivative normalized as above, the **squared** transverse Hilbert–Schmidt norm of this integral is at most
\[
                 2^{60} j R^{n-1}\min(s^2,s/Q). 
\]
Indeed for the entry with transfer \((u,v)\) the oscillation is \(e^{i t'\Delta}\), with \(\Delta=v-\sigma(d(p+u)-d(p))\) and time \(t'\). Smooth amplitude and normalized derivative coefficients have Frobenius norm at most \(2^{14}|V_{(u,v)}|\), including the mask, by the frame bounds and \(|\nabla_p\Delta|\le 32\cdot 6 Q\). The derivative of the oscillation has supplied at most one factor \(t'/L\) in this statement. With or without this factor the time integral of the oscillation costs at most \(\min(s,2/|\Delta|)\), by integration by parts. For the bound \(s^2\) use area at most \(4R^{n-1}\) on the aperture. For the other bound slice along \(u\). On the intersection of the two disks the absolute slope of \(\Delta\) is at least \(|u|\ge Q/(4j)\), by \(-\nabla^2d\ge I\). Perpendicular measure is at most \(2R\) for \(n=2\) and one for \(n=1\). The integral on the line of \(\min(s^2,4/y^2)\) is \(8s\). Sum the squared estimates using Parseval. These arguments include the outer \(P\)'s of the marked factors, which are independent of time.

Fix the other \(j-2\) times. The range of the two marked times is a rectangle or an ordered triangle inside a square of side at most \(L\). On a rectangle the integrals factor in the matrix product by linearity, even when these two factors are separated in the product. Use (P4) with the two integrated factors in square norm and all others in operator norm. Thus the cost of the two marked factors together is at most \(2^{60}j R^{n-1}L/Q\). For an ordered triangle divide the interval into halves, take the rectangle ordered across the halves, and repeat in the two remaining triangles. Bound each level with half-length \(s\) by the same argument with \(\min(s^2,s/Q)\) in place of \(L/Q\) per rectangle. There are at most \(L/s\) rectangles on that level. The levels \(s\ge1\) cost at most a factor \(2\log_2(2+L)\). For \(s<1\) sum the bound with \(Ls\), using \(Q\le2\). The diagonal of times has measure zero. In either case we may use \(2^{64}j R^{n-1}(L/Q)\log_2(2+L)\) as the total cost of the two factors, also if one of them was differentiated with the stated normalization.

The remaining times cost at most \(L^{j-2}\). Consequently after division by \(L^j\) the terms with no hit on \(P\) for this product and shell or inner cutoff cost at most
\[
  2^{140+24j}\log_2(2+L)\frac{H^{n-1}}{L Q}\frac{Q}{H}
         \le 2^{140+24j}\log_2(2+L)\,a_0^n .
\]
This uses \(H^{n-2}/L\le a_0^n\) for \(n=1,2\) and \(H\ge a_0\), and allows the product-rule sum, \(R/H=4+6j\) and (I8). Both scale counts are at most \(3\log_2(2+L)\). With the terms hitting \(P\), the \(j^2\) choices of marked factors, and §3.2, a bound for order \(j\) including its coefficient is
\[
       2^{170+32j}(eL)^j a_0^n\log_2^4(2+L).
\]
It sums to (I6) since \(eL\le 2^{-100}\).

## 4. Discrepancy against the free ball

The integral of \(e^{ib\cdot X}N\) on the reciprocal cell is zero for every nonzero direct period \(X\) of the lattice. The integral with \(N_0(b)\) unfolds to the Fourier integral of the free ball with multiplicity \(k\). From (I3), (I5) and (I6), for \(L=|X|\ge16,\ e L\le2^{-100}\), we have
\[
  k\left|\int_{|p|\le1} e^{iX\cdot p}\,dp\right|
          \le 2^{60}t+
             2^{320}e^2 L^{1-n/2}\log_2^4(2+L).                 \tag{I9}
\]
Here the integral is in the full dimension \(d\). The estimate applies with **any** \(t\) satisfying (I2) in the indicated normalization.

For any \(R\ge2^{10}\), at one of the lengths \(R,2R\) the absolute integral on the left without \(k\) is at least \(2^{-8}R^{-(1+n/2)}\). In dimension three the integral at length \(L\) is \(4\pi(\sin L-L\cos L)/L^3\) by slicing. If \(|\cos R|<1/4\), then \(|\cos(2R)|>3/4\). In dimension two, slicing and contour integration give
\[
 2\int_{-1}^1 e^{iLx}\sqrt{1-x^2}\,dx
    =4\operatorname{Im}\left(
    e^{iL-i\pi/4}\int_0^\infty e^{-Ly}\sqrt{2y}\sqrt{1+iy/2}\,dy\right).
\]
Indeed close a rectangle upward, continuing the two factors \(\sqrt{1-x},\sqrt{1+x}\) with principal roots. The top side vanishes in the limit by exponential decay. The corner roots are continuous up to the corners so these may first be indented. On the right side the radical is \(e^{-i\pi/4}\sqrt{2y}\sqrt{1+iy/2}\) and on the left it is its conjugate. Replacing \(\sqrt{1+iy/2}\) by one incurs error at most \(8L^{-5/2}\), since the absolute difference is at most \(y/2\). The leading term is
\(2\sqrt{2\pi}\sin(L-\pi/4)L^{-3/2}\), using the Gaussian integral by squaring and polar integration, then integration by parts. If \(|\sin(R-\pi/4)|<1/8\), then \(|\sin(2R-\pi/4)|>1/4\) by double angle. This proves the two-length bound.

## 5. Periods and volume

Write \(a_d\) as in (I1). A direct period shorter than \(2^{-500}\delta^{-a_d}\) in the required units has length less than \(2^{-490} e^{-a_d}\) in our coordinates, since the length conversion is \(2\pi\sqrt{a(1+e_{\rm old}m)}\) and \(e\le4\delta\). If its length is below \(2^{10}\) take an integer multiple of length in \([2^{10},2^{11}]\). Denote the resulting length by \(R\). Both \(L=R,2R\) satisfy
\[
       L\le2^{-450} e^{-a_d},\qquad e L\le2^{-100}
\]
because \(e\le2^{-1998}\). Put \(t=2^{400}e^{(n+3)/3}\), which satisfies (I2) including the lower cutoff, by \(\ell=\log_2(2/e)\) and the same smallness of \(e\). Then \(a_d(1+n/2)=(n+3)/3\). After multiplication by \(L^{1+n/2}\), the right side of (I9) is bounded by
\[
  2^{460-675}+2^{320-900}e^{2-2a_d}\ell^4 < 2^{-8}.
\]
This contradicts §4. Every nonzero period vector can be used as one member of a basis of a lattice of periods, by choosing the remaining independent vectors among the original periods. The result therefore applies to all such vectors.

A ball of radius half the shortest lattice length packs under translations, so the volume of a cell is at least its volume, by integrating the sum of the translated indicators on the cell. Let \(v'\) be the direct cell volume in \(x'\) coordinates divided by \((2\pi)^d\). The conversion factor in length from midgap wavelengths to these volume units before taking powers is at least \(1/2\). Thus
\(v'\ge |B_d|2^{-502d}\delta^{-d a_d}\), with \(B_d\) the Euclidean unit ball. The mass lower bound \(1-e\) on the reduced pencil gives
\[
 N\ \ge\ k v' |B_d|(1-e)^{d/2}
\]
by testing the free modes with \(|p|^2<1-e\), integrating over the reciprocal cell and using its volume \(1/v'\). This gives (I1). Likewise testing the complementary subspace gives \(N\le k v' |B_d|(1+e)^{d/2}\).

## 6. Checks and limits

**Numerical.** See scripts/check_labels.py and scripts/check_cylinder_trace.py and their recorded outputs. Tests include block elimination, inertia, occupation tails, the axial transform and its signs, skew lattice unfolding, the disk contour formula, two-length bounds, two marked Fourier masks, differentiation and radial integrations by parts, slice estimates, ordered time integration and the scaling inequalities. They use small matrices or quadrature.

**Heuristic / failed approaches.** The unsmoothed estimate by the norm of \(U(L)-I\), even with the linear term removed, misses the factor \(L^{-n/2}\). Directly summing absolute products of Fourier coefficients in the higher orders can depend on the lattice. This is why the proof separates transverse sizes by bounded matrix multipliers and only uses the Fourier square sum for two factors. The bound (I9) controls frequencies of the occupied count, and the argument gives a necessary cell size condition. It leaves open the optimal cell size among arbitrary media.

**Sources.** The proof uses the same background operator facts as NOTES.md §6. No additional external result on discrepancy or periodic spectra is used.

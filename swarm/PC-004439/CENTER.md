# Central spin means and the loss of coherences

**Proved.** In the original two-layer bond version of Theorem P, the time averages \(T_i\) are central in the entire invariant algebra, even though we do not know whether that whole algebra is abelian. In fact we can invert the discrete difference operator to **every** fixed positive integer power on coherences between separated values of the spin means. This also holds with the simultaneous quantifiers of Theorem Z. This argument uses neither the spatial diagrams nor a minimum-gap hypothesis.

## 1. A ratio bound — **proved**

Use the physical components in CURVATURE §4 or the approximated components of PARAMETERS §§3–4. Write \(\alpha_R\) for their step and \(T_{i,R}\) for their spin means. The length, comparison and simplicity events of those proofs hold eventually at all fixed sites. In either case use exponents \(1<a<b\), taking exactly the parameters in PARAMETERS for its version. In the former choose any \(a\) strictly between 1 and the exponent of the cuts. Here, as in the cited proofs, any prescribed finite interval belongs to one component of at most \(R\) spins at all sufficiently large dyadic \(R\), almost surely. The length test need only be imposed at a single fixed member, since the finitely many intervening bonds are eventually present.

For a finite component of \(n\le R\) spins with simple eigenvalues \(z_p\) and orthonormal eigenvectors \(\psi_p\), let
\[
      d_i(p)=\langle\psi_p,Z_i\psi_p\rangle,\qquad
      L_i^2=\sum_{p\ne q}\frac{|d_i(p)-d_i(q)|^4}{|z_p-z_q|^2}.
\]
At every fixed set of parameters, condition on all data except the independent field of site \(i\). As the angle varies, the derivative of the angle difference is \(d_i(p)-d_i(q)\). By the ratio count in RATES §4, on almost every such line
\[
        \mathbb E_{h_i}\sum_{p\ne q}
        \frac{|d_i(p)-d_i(q)|}{|z_p-z_q|^{1/2}}\le C 4^n .
\]
Indeed use the change of variables there with the integrable circle function \(|1-z|^{-1/2}\). Almost sure simplicity at fixed parameters follows from (W10)–(W11) by integrating all fields. The ratio count uses the original or unaltered random field factor also in the rational approximants.
If \(w_{pq}=|d_i(p)-d_i(q)|/|z_p-z_q|^{1/2}\), then \(L_i^{1/2}=(\sum w_{pq}^4)^{1/4}\le\sum w_{pq}\). Thus on the length event, after averaging conditional on the marks,
\[
                      \Pr\{L_i>e^{R^a}\}
                                \le C4^R e^{-R^a/2}.               \tag{H1}
\]
Here and in (Z9) one sets the test aside on length failure. We used a fourth power in the squared norm to pay for the integrable singularity in the circle integral.

This is a polynomial sign test of degree at most \(e^{C R}\) in the setting of PARAMETERS. On matrices put \(\mathcal A(O)=U^* O U\), \(E\) its limiting mean, \(\mathcal R=(1-\mathcal A+E)^{-1}-E\), and \(\mathcal L(O)=[T_{i,R},O]\). Then
\[
                     L_i^2=\|\mathcal L^2\mathcal R\|_{\rm HS}^2
\]
on the Hilbert space of matrices with the usual trace inner product. This follows on eigenmatrix units. The matrix of \(E\) is rational with common denominators by applying (Z10) to a basis. Taking the inverse above uses a determinant of size at most \(4^R\) of a rational matrix with common denominator. The degree bound follows exactly as in (Z10). Thus (H1) can be added to (Z9), decreasing the constant in the exponent \(L_R\) there. Throughout this appendix it holds eventually at each site simultaneously for the parameters outside an exceptional set of the dimension in Theorem Z. For the ordinary fixed-parameter assertion simply sum (H1) over dyadic \(R\).

## 2. A projection criterion — **proved**

The following statements are on any sample with the eventual successes above. Let \(P_R\) be projections on the component containing a fixed finite interval \(I\), for all sufficiently large dyadic \(R\). Suppose that they commute with the component period, satisfy \(\|P_R-P_{R/2}\|\le C e^{-cR^b}\) and obey the separation rule
\[
 \text{if }P_R(p)\ne P_R(q),\qquad
           \max_{i\in I}|d_i(p)-d_i(q)|\ge u>0                    \tag{H2}
\]
for all such \(R\), where \(P_R(p)\) is the eigenvalue on \(\psi_p\). Constants \(u,c,C\) can depend on the sample, the parameter and the projection sequence. Let \(P=\lim_R P_R\), an invariant projection by fixed-time convergence. Then \(P\) is central in the invariant algebra.

More quantitatively, take \(X_R\) on these same components, converging to \(X\) with error at most \(C e^{-cR^b}\), such that
\[
              X_R=P_R X_R(1-P_R)+(1-P_R)X_R P_R .                 \tag{H3}
\]
For every integer \(k\ge1\) there is a quasi-local solution
\[
                     (1-\alpha_{\rm dyn})^k Y=X,\qquad
       \|Y-Y_R\|\le C_k e^{-c_k R^b},                              \tag{H4}
\]
with \(Y_R\) supported on the same scale-\(R\) component. In particular \(\|S_N(X)\|\le C_X/N\) by taking \(k=1\) and telescoping. All these statements hold for every such sequence on the same successful sample.

To prove this, (H1)–(H2) give \(|z_p-z_q|\ge u^2 e^{-R^a}\) across the two sectors. Invert \((1-\alpha_R)^k\) on the entries between the sectors to obtain \(Y_R\), taking zero within sectors. The inverse has norm for the operator norm of matrices at most
\[
                     2^R (e^{R^a}/u^2)^k ,
\]
since it acts entrywise, and the operator norm is at most dimension times the largest absolute entry. In particular \(\|Y_R\|\le C_k e^{C_kR^a}\).

On the scale-\(R\) component, the old period is the product of the old component periods and differs from the current one by \(C R e^{-R^b}\) or less by (Z7) or the proof of (P11). The old equation is still valid in this larger algebra by tensoring with identities. The two Heisenberg maps differ in induced operator norm by at most twice the period difference. Hence
\[
   \|(1-\alpha_R)^k (Y_R-Y_{R/2})\|
          \le \|X_R-X_{R/2}\|+ k2^k C R e^{-R^b}\|Y_{R/2}\|
          \le C_k e^{-c' R^b}.
\]
Here and below decrease the positive exponent constant if needed, using \(a<b\). The map selecting the two blocks in (H3) commutes with \(\alpha_R\) and has norm at most two. Apply it to this estimate and use the inverse bound. The remaining part of \(Y_R-Y_{R/2}\) has norm at most \(4\|P_R-P_{R/2}\|\|Y_{R/2}\|\), by subtracting the two block selections. Thus \(\|Y_R-Y_{R/2}\|\le C_k e^{-c'' R^b}\). Sum over doublings and pass to the equation by isometry and fixed-time convergence. This proves (H4).

For any strictly local \(O\) take \(X_R=[P_R,O]\), supported eventually as required even when \(O\) extends beyond \(I\). This gives norm convergence of the means of \([P,O]\) to zero, which extends to every observable in the norm closure by contractivity. For invariant \(O\) the means are \([P,O]\) itself. Thus \(P\) commutes with all invariant observables. This last commutation statement holds even for invariant vectors in the tracial Hilbert space, in the sense of equality of left and right multiplication by \(P\), by the same approximation in that norm.

## 3. Consequences — **proved**

For each spin mean \(T_i\), its spectrum is contained, for every large dyadic \(R\), in at most \(2^R\) intervals of length at most \(C e^{-c R^b}\), by (P12) or (Z13) and spectral stability of Hermitian matrices under norm limits. In particular it has Hausdorff dimension zero and contains no real interval. One can use arbitrarily fine finite partitions of \([-1,1]\) with all internal endpoints outside this spectrum. For any such endpoint the distance to the spectrum is positive. Half-line projections of \(T_{i,R}\) there converge at the same rate by the resolvent argument for separated signs in SPECTRUM §4.2, translated and scaled. They satisfy (H2). Thus the limiting half-line projections are central. Approximating the identity function on the spectrum by the resulting step functions shows that \(T_i\) itself is central. These spectral arguments also follow directly by placing small contours around the disjoint parts of the finite spectra and using norm convergence of the resolvents off those contours.

More generally suppose an automorphism \(\mathcal V\) is obtained by consecutive component rotations as in CURVATURE §6 in the bond model, with superexponentially small changes \(C_O e^{-cR^b}\) at all sufficiently large scales on each fixed local observable \(O\). Suppose that at selected sites the image of \(Z_i\) is invariant and that its two sectors at large finite scales are given by projections satisfying (H2) for some finite \(I\) for that site. Write \(\mathcal A_{\rm sel}\) for the norm closure of matrices on finite subsets of the selected sites. Then for every \(O\in\mathcal A_{\rm sel}\),
\[
               \lim_{N\to\infty} S_N(\mathcal V(O))
                      =\mathcal V(\mathcal D O)
                       \quad\text{in norm},                       \tag{H5}
\]
where \(\mathcal D\) deletes off-diagonal entries in the original sign basis. For finite supports the error is \(O_O(1/N)\), and \(\mathcal V(O-\mathcal D O)\) has the inverses (H4) of **all** positive integer orders.

Indeed expand a finite matrix in matrix units of the selected spins. Its diagonal units are sent to products of invariant projections. For an off-diagonal unit choose any index where the two signs differ. Its finite-scale images satisfy (H3) at that index by conjugation. They are supported eventually in the component containing the fixed finite input and \(I\), since component rotations on the bond partitions never leave the current component. Apply (H4) and sum finitely many terms. Extend (H5) by the norm-one bounds on both maps, with \(\mathcal D\) contractive on finite matrices by taking the maximum diagonal modulus. The separated signs in CURVATURE and SPECTRUM satisfy the hypotheses, as do the labels constructed in LABELS. Formula (H5) concerns the algebra after that automorphism. It does not identify the commutant left over from unselected sites.

**Numerical.** verify_central.py checks the weighted spectral ratio and its matrix formula, the inverse on crossed sectors, averaging, the change-of-period calculation and the ratio counting estimate in small dimensions. The finite probability argument also uses the checks in verify_encoder.py and verify_rates.py. The numerical integrations serve only as checks.

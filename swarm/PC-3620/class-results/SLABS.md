# A plane and a perpendicular line for Maxwell

**Theorem 23 (proved).** Use the Maxwell normalization \(V=(\varepsilon-1)/\delta\) of [NOTES.md](NOTES.md). Let \(0\le V_0\le1\) be any sum of two bounded real profiles, one periodic in a plane and the other periodic in the orthogonal coordinate. Then for \(0<\delta\le1/2\), with \(B=10^{100},\ Y=\log(2/\delta)\),
\[
            w_{\rm M}(V)\le B^{20}Y^2\delta^2+
                                  8\delta\|V-V_0\|_\infty .         \tag{B1}
\]
No uniform Fourier regularity is required. Thus complete gaps in this class obey the square bound up to two logarithms as the contrast goes to zero. The period lattices in the two summands are arbitrary. For scalar waves Theorem 22 removes the logarithms by exploiting exact separation.

**Idea.** At momenta making a fixed angle range with the axis, purely axial transfers can be resonant only near preservation of the absolute axial momentum. Planar transfers preserve it exactly. We first construct a corrected cutoff for this region. The correction allows us to use the full gap even on an artificial rectangular set of momentum labels. We then diagonalize a common axial operator on each axial sign. The two transverse polarizations require an extra first-order change of basis for this step. Interactions between opposite axial signs can be estimated in the original coordinates, while angular sectors in the plane are compared in the axial eigenbasis. At boundaries of those sectors a velocity change on a thin strip makes the determinant estimate uniform. Finally a local resolvent trace detects the spectrum through the cutoff. All the estimates in B.1–B.6 are **proved**.

## B.1. Local use of the gap

Write \(V_0=U(x_1,x_2)+W(x_3)\), with \(\|U\|_\infty,\|W\|_\infty\le1\) by shifting constants, as in E.2 of [ENERGY.md](ENERGY.md). Use the product lattice of these profiles. Suppose (B1) fails, and put
\[
                 t=w/B,\qquad a=10^{-6},\qquad M=10^{60}.
\]
Thus \(\delta<4 B^{-20}\), \(B^{19}Y^2\delta^2<t<\delta\) by (4) of NOTES.md. Use \(k\) in the product reciprocal cell, and independent uniform shifts \(s=(s_1,s_2,s_3)\in[-a,a]^3\). Write \(\int_*\) for integration in \(k\) with Lebesgue measure and the probability average in \(s\). Labels \((p,z)\) are the unshifted momenta with planar \(p\in k_\perp+\Gamma_\perp^*\), axial \(z\in k_3+\Gamma_3^*\), and we put
\[
                 u=p+(s_1,s_2),\qquad Z=z+s_3,\qquad
                 L=|u|^2+Z^2-1 .
\]
In this file real physical momenta are used in the transverse frames, with an analytic continuation only for estimates.

Keep first the large region \(.1\le|(p,z)|\le3\), two transverse components per label. Let
\[
                 H_L=L-\delta\mathcal V_0
\]
be the electric compression, where calligraphic multiplication includes the frame changes. Then \(\|H_L v\|\ge w\|v\|/4\). Indeed the exterior inverse bound for the free electric operator minus one is 2, including the longitudinal branch. Add the outside correction as in S.2 of [SECTORS.md](SECTORS.md) at physical momentum \((u,Z)\), costing \(2\delta^2\|v\|\) in the residual. The further error in testing the actual \(V\) is at most \(\delta\|V-V_0\|_\infty\) times the norm of the corrected wave. This comparison may be done after spatial cutoff, so no common period with \(V\) is necessary. Use (4) of NOTES.md with the Maxwell factor 1, the failure assumption on \(w\), and the lower norm bound \(\|v\|\) for the corrected wave.

Retain now the box of labels
\[
                 .5\le |p|\le1.1,\qquad .4\le |z|\le .8 ,
\]
and let \(H_b\) be the compression of \(H_L\) to this box. Denote inclusion by \(I_b\). Use the multiplier \(\chi=f(Z^2)\), where
\[
                     f(q)=\left(1-((q-.36)/.09)^2\right)_+^4 .
\]
We have for every box vector \(v\)
\[
      (w/4)\|\chi v\|\le 2\|H_b v\|+10^{20}\delta^2\|v\| .          \tag{B2}
\]

To prove this assertion take on the large region the corrected multiplier \(X=\chi-\delta C\). In physical components before compression, \(C\) is the matrix of \(W\) multiplied at each axial pair by the divided difference of \(f\) at \(Z^2,(Z')^2\), using the derivative for coincident arguments. Compress in the transverse frames. The norm is at most \(10^{12}\). Indeed for the Fourier integral of \(f\) the divided difference of an exponential is \(i\xi\) times the integral of the exponential on the affine segment of its arguments. This gives products of two unitary diagonal factors acting on multiplication, one on each side. The integral of \(|\xi||\widehat f(\xi)|\) in the inversion convention with \(1/(2\pi)\) is bounded by \(10^{12}\) by three integrations by parts for \(|\xi|>1\), using \(\|f'''\|_1<10^9\) directly from the polynomial. Since \(U\) preserves \(Z\), we have \([L,C]=[\chi,\mathcal V_0]\). Hence \(\|[H_L,X]\|\le 2\cdot10^{12}\delta^2\).

Write \(E=(1-I_b I_b^*)\mathcal V_0 I_b\). The support of \(\chi E\) has \(|L|\ge .14\) because the axial momentum on that support lies inside the axial interval of the box up to sign, so the planar radius is outside the planar interval before shift. On the low side use \((.5+2a)^2+.45<.86\), and on the high side \((1.1-2a)^2+.27>1.14\). Here we mean rows where the operator can be nonzero. Apply \(H_L\) to
\[
                    X I_b v+\delta L^{-1}\chi E v
\]
using the inverse just there. Since \(H_L I_b=I_b H_b-\delta E\), the result differs from \(X I_b H_b v\) by at most \(10^{13}\delta^2\|v\|\). The tested vector differs from \(\chi I_b v\) by at most \(2\cdot10^{12}\delta\|v\|\). The large-region bound, \(w\le4\delta\) and \(\|X\|\le2\) give (B2).

## B.2. The axial basis

For a physical mode in the box take the two unit frame columns
\[
    e_s,\qquad (Z e_r-|u| e_3)/\sqrt{|u|^2+Z^2},
        \qquad e_r=u/|u|,\quad e_s=e_3\times e_r ,
\]
with \(u\) embedded in the plane. Denote this frame by \(F(u,Z)\). All changes hereafter are in the box.

Split labels into the signs \(\eta=\pm1\) of \(z\), and also into the four planar quadrants of \(p\), using the positive side for a zero coordinate. Let \(W_{\eta}\) be scalar multiplication by \(W\) compressed to one axial sign in the axial interval, with the same matrix at every planar momentum. Set
\[
                           Z_\eta=Z^2-\delta W_\eta .
\]
Its eigenvalues \(\lambda\) lie in \([.15,.66]\). On each axial sign define an isometry \(\mathcal F_\eta\) as follows. In the axial eigenbasis, on each eigenspace of value \(\lambda\) it is the frame \(F(u,\eta\sqrt\lambda)\) at every planar label. This maps the two components into three, with the same axial basis used on both sides. Put
\[
    \widetilde U_\eta=\mathcal F_\eta^* U\mathcal F_\eta,\qquad
    H_*=\bigoplus_\eta \big[ |u|^2-1+Z_\eta-\delta\widetilde U_\eta\big]
                                   -\delta\mathcal W_{\rm opp},     \tag{B3}
\]
where \(\mathcal W_{\rm opp}\) is the part of axial multiplication between opposite signs in the original box frames. Multiplication by \(U\) in the formula is on physical components, compressed to the box. We claim
\[
         (w/4)\|\chi v\|\le 2\|H_* v\|+10^{40}\delta^2\|v\|
                      \quad\text{for every box vector }v.          \tag{B4}
\]

Here are details of the first-order corrections. Within an axial sign the difference \(C_\eta\) of the original compressed axial multiplication from \(W_\eta\) times the identity has only a second-component block. Its multiplier on the entry of \(W_\eta\) is
\[
     -\tfrac12\big[(g_1(Z^2)-g_1((Z')^2))^2+
                       (g_2(Z^2)-g_2((Z')^2))^2\big],
  \quad (g_1(q),g_2(q))=(\eta\sqrt q,|u|)/\sqrt{|u|^2+q} .
\]
There is a skew Hermitian \(S\), preserving each planar label and each axial sign, with \([S,L]=\bigoplus C_\eta\), \(\|S\|\le10^8\). Divide entries by the input minus output value of \(Z^2\), using zero at equality. Each single divided difference of a \(g_j\) has an expansion in products of row and column factors with sum of sup-norm products at most \(10^4\). Indeed \(g_j\) is holomorphic on the disk with centre .4 and radius .35, bounded by 10 there. Taylor-expand and telescope each difference of powers. The estimate follows by summing \(10n(.26)^{n-1}/(.35)^n,\ n\ge1\), since \(|Z^2-.4|\le.26\). The undivided difference in each square costs at most 2. Multiplication by separated factors preserves the matrix norm bound up to the sum of these products as in B.1. This proves the estimate on each planar label and hence on their direct sum.

Conjugate \(H_b\) by \(\exp(\delta S)\) on the left and its inverse on the right. This removes the difference \(C_\eta\) from the perturbation with error at most \(10^{20}\delta^2\) by the exponential series, since \(\|H_b\|\le3\) and the commutator costs at most \(2\|S\|\). The resulting planar multiplication can be replaced by \(\widetilde U_\eta\) with operator error at most \(10^6\delta\) before multiplying by \(\delta\). In fact the same series bound just used for divided differences applies to differences of matrix functions of \(Z^2\) and \(Z_\eta\) by telescoping their powers. Their distances from .4 are at most .26, and \(\|Z_\eta-Z^2\|\le\delta\). This gives the estimate first on the frames, then on the multiplication. Apply (B2) to \(\exp(-\delta S)v\). The loss in \(\|\chi v\|\) is at most \(2\cdot10^8\delta\|v\|\). This proves (B4).

## B.3. Reference matrices and analytic bounds

Let \(D\) be \(H_*\) compressed separately to the eight blocks of axial sign and quadrant, with a small velocity change added
\[
             M\delta\sum_{i=1}^2 s_i\,\operatorname{sgn}(p_i)
                                \mathbf1_{|p_i|\le M\delta}.       \tag{B5}
\]
The sign at zero is \(+1\). Thus \(D\) respects the axial eigenspaces of \(Z_\eta\). Write \(D_\lambda\) for the corresponding planar block, with sign and quadrant understood. Set
\[
                    R=(|D|+t)^{-1/2}.
\]
We prove the integrated estimate
\[
          \int_* n(R(H_*-D)R)\le B^3\delta^2Y^2,\qquad
                n(T)=\sum_j\min(1,\sigma_j(T)^2).                  \tag{B6}
\]
We use the one- and two-parameter bounds of M.2 of [MULTISCALE.md](MULTISCALE.md). A rectangle of parameters works just as a disk by the same proof using the secants on its convex hull. If the leading determinant \(\Delta_0\) in (M4) is diagonal with \(\Delta_0\ge d I\) and the secant error has separated bound \(\le d/2\), we may use \(2\|\Delta_0^{-1/2}\operatorname{vec}T\|^2\) in (S3) instead of \((2/d)\|T\|_{\rm HS}^2\). Indeed M.2 gives \(\|U\|^2\le2/d\) for its normalized columns, and then the same identity gives \(\|\Delta_0^{1/2}U\|^2\le2\). Take the adjoint on the vector of matrix entries. Here \(\operatorname{vec}\) uses the tensor order of S.1.

We give bounds on the analytic representations that will be used. The norm statements apply to a whole block, with no dimension factors.

* In the variables \(s\), the original frames, the frames in (B3) in the original axial basis, and the corresponding compressed planar and axial multiplications have holomorphic extensions on \(|s_i|\le .005\) with norms at most \(10^8\). For conjugate transposes use the holomorphic series of the adjoint on real parameters. Indeed \(|u|^2\) is continued as a sum of squares and has real part at least .22. For \(q\) in the disk \(|q-.4|\le.35\), \(F(u,\eta\sqrt q)\) has norm at most 100 by the explicit columns, and \(\|Z_\eta-.4\|\le.26\) throughout the parameter polydisk. The last bound follows from \(.4\le |z|\le .8\) and \(|2z s_3+s_3^2|\le .0081\). Summing the series in the operator \(Z_\eta-.4\) costs at most \(100/(1-.26/.35)\) in either frame, also for the whole direct sum. This proves the claims by composition. It also proves analyticity without needing analytic choices of axial eigenvectors.
* For \(D_\lambda\) the corresponding bounds apply when replacing \(\lambda\) by \(y-s_1^2-s_2^2\) with \(y\) real in \([.149,.661]\), extended to disks of radius .005 about this interval. The change keeps \(q=\lambda\) in the same disk around .4.
* In particular on the shift cube, or on a planar rectangle in \(y,s_i\) of radii at most \(10^{-5}\) about such real parameters, each of the functions just bounded and each first derivative has a power series of separated bound \(10^{16}\) on twice the stated real radii. Indeed sum the Cauchy coefficient bounds on disks of radius .002 in up to three variables and use the geometric series with ratio at most .01, including the differentiated series. Straight-segment averages of derivatives have the same bound in the two endpoints by expanding the convex combinations, as in M.2. The constants also cover a single selected entry of either multiplication after its Fourier coefficient has been factored out. For an interaction matrix consisting of such entries, the sum of the Hilbert–Schmidt norms of the series coefficients (including the radii) is at most \(10^{18}\) times the square root of the sum of squared scalar Fourier entries there. This follows from the uniform Cauchy bounds on each entry at the same radii, summing powers *after* the squared-entry estimate at each index. The same is true when a fixed positive diagonal weight on pairs of labels is included in the squared sum.

In particular in the axial shift \(s_3\), the original-basis block \(D\) has secant \(2z\) with error of separated bound \(\le 2a+10^{18}\delta\). For the negative sign reverse the parameter. By M.2,
\[
                 \|\mathbb E_s R^2\|\le10^{10}Y .                  \tag{B7}
\]
Use the weight \(\mathbf1_{[-4,4]}(x)/(|x|+t)\) of integral at most \(8Y\), one parameter of length \(2a\), and take the direct sum. In exactly the same way for \(G_D=t(D-it)^{-1}\),
\[
               \int_*\|G_D\|_{\rm HS}^2\le10^{12}t               \tag{B8}
\]
by the weight \(t^2/(x^2+t^2)\) of integral \(\pi t\) and unfolding the box rank, whose integral is below 100.

## B.4. Costs of changing the blocks

**Artificial velocities.** The integrated trace norm of (B5) weighted on both sides by \(R\) is at most
\[
    M\delta a\int_*\sum_i {\rm tr}\,R\mathbf1_{|p_i|\le M\delta} R
                   \le 10^{14}M^2\delta^2 Y.
\]
This is (B7) and unfolding the strips. This cost bounds \(n\).

**Opposite axial signs.** These couplings preserve the planar momentum and hence the quadrant. In their two blocks take parameters \(s_3\) and one planar coordinate along the diagonal of the quadrant pointing inward. The cube can be enlarged to a rectangle of half-width \(2a\) in the rotated planar coordinates for the relevant nonnegative integrals. Freeze the remaining coordinate. Orient the first block with positive \(z\). The unshifted determinant of the two velocities \(2(p,z),2(p',z')\) in the parameter plane is at least 1 for **all** pairs in the two blocks. Indeed each inward planar projection is at least \(.5/\sqrt2\) before the factor 2, and the axial components have opposite signs of magnitude at least .4. The free secant error has separated bound below \(10^{-3}\) in the determinant by the small shifts. The remaining error is bounded by \(10^{22}\delta+100 M\delta<.001\) by B.3 and (B5). The same power-series bounds of B.3 apply in the rotated coordinates by substitution on this small cube (the sum of radii in each original coordinate is \(\le4a\)).

Use (M4) with two weights as in (B7). For the interaction depending on the parameters expand by B.3, applying the triangle inequality to the square root of the weighted integrated square, as in M.2. This bounds the integrated squared Hilbert–Schmidt norm of the weighted axial interaction, including \(\delta\), by \(10^{60}\delta^2Y^2\). To see the constants, the change of parameters and averaging in two coordinates cost at most \(10^{14}\). The two weight integrals and (M4) cost at most \(128Y^2\). The series costs \(10^{36}\) inside the squared estimate. The integrated sum over blocks and squared scalar entries before that series factor is at most 100 by the compression of \(W\), unfolding and \(\|W\|_\infty\le1\).

**Different planar quadrants, same axial sign.** Choose a planar coordinate \(i\) with opposite signs and orient the pair so \(p_i\ge0,\ p_i'<0\) (the reverse ordered matrix is the adjoint). Work in the eigenbasis of \(Z_\eta\), common to all planar momenta. Both blocks and the connecting part of \(\widetilde U_\eta\) now act separately at each \(\lambda\). Holding \(k\) and the planar shifts fixed, the integral in \(s_3\) of a nonnegative expression summed over these eigenvalues is bounded by \(2n_\eta\) times the integral in \(\lambda\) over \([.15,.66]\), before normalizing by \(2a\). Here \(n_\eta\) is the number of unshifted axial labels of that sign. Indeed the ordered eigenvalues in the oriented parameter \(\eta s_3\) have secant slopes between .7 and 2 by the diagonal kinetic energies and the variational principle. Crucially the matrix expression at a given \(\lambda\) does not use its axial eigenvector. The \(k_3\) integral of \(n_\eta\) is .4 by unfolding.

Now fix the remaining planar shift \(s_j\), change \((s_i,\lambda)\) to
\[
                    (x,y)=(s_i,\lambda+s_i^2+s_j^2)
\]
with unit Jacobian, and enlarge the \(y\) domain to \([.149,.661]\). Partition this interval into at most \(10^6\) intervals of length at most \(10^{-5}\). On each rectangle the leading part of \(D_\lambda\), including (B5), has velocity in \(x,y\)
\[
       (v_p,1),\qquad v_p=2p_i+M\delta\,\operatorname{sgn}(p_i)
                                                  \mathbf1_{|p_i|\le M\delta}.
\]
Thus the leading determinant satisfies
\[
               v_p-v_{p'}\ge |p_i-p_i'|+M\delta .
\]
This includes zero on the positive side. The remaining secant determinant error has separated bound at most \(10^{22}\delta<M\delta/2\) by B.3. Use the weighted version of (M4) from B.3 and the expansion of the interaction entries before integration. As a result the squared integrated cost, with the factor \(\delta^2\), is bounded by
\[
  10^{65}\delta^2Y^2\int_{\mathcal B_\perp}
          \sum_{p,p'}\frac{|\widehat U(p-p')|^2}{|p_i-p_i'|+M\delta}
                                        \,dk_\perp,                 \tag{B9}
\]
for this ordered pair of quadrants and axial sign, with \(p,p'\) restricted accordingly. The factors here are bounded by \(10^{14}\) for the two normalized original shifts and axial integration, \(10^6\) rectangles, \(128Y^2\) from the weights and determinant, and \(10^{36}\) from the squared matrix expansion as above. The use of the determinant weight on the series is legitimate since it is independent of both new parameters. For fixed planar \(q=p-p'\), opposite signs confine \(p_i\) to an interval of length \(|q_i|\). \(q_i=0\) cannot contribute. The other coordinate ranges over length at most 2.2. Unfolding cancels the denominator and bounds the integral in (B9) by 3 by Parseval.

This accounts for every difference between the reference and (B3). The first cost uses \(n\le\|\cdot\|_1\), and the other two use \(n\le\|\cdot\|_{\rm HS}^2\). Combining the terms by (M8) of MULTISCALE.md, with fewer than 100 pieces, proves (B6).

## B.5. Reference mass through the axial cutoff

We claim
\[
                          \int_*\|\chi G_D^2\|_{\rm HS}^2
                                               \ge 10^{-20}t .     \tag{B10}
\]
For any unit vector at an axial eigenvalue \(\lambda\in[.35,.37]\) in a given sign block, the norm of \(Z^2-\lambda\) on this vector is at most \(\delta\). This remains true tensored with all planar labels and both components. The multiplier \(f(Z^2)\) therefore acts with norm at least .8 there, since \(f(\lambda)>.94\) and \(\sup|f'|\le100\). For \(|D_\lambda|\le t\) the modulus of \(G_D^2\) is at least \(1/2\).

For a quantitative count use positive unshifted axial labels \(.59\le z\le.61\) and all planar labels with
\[
          \big||p|^2+z^2-1\big|\le a/100 .
\]
They lie inside the box. For each fixed \(k\), take the ordered axial eigenvalue corresponding to each such \(z\) by the ordering of the free squares. Its value \(\lambda(s_3)\) differs from \((z+s_3)^2\) by at most \(\delta\), hence lies between .34 and .38. In fact for (B10) restrict further to \(.598\le z\le.602\), so it lies in \([.35,.37]\). Take \(|s_i|\le a/100\) for \(i=1,2\). In each planar quadrant the ordered eigenvalues of \(D_{\lambda(s_3)}\) increase with secant slopes between .5 and 3 in \(s_3\). This uses the axial slopes, the coefficient 1 of \(\lambda\) in the planar matrix, the bound \(10^{16}\delta\) on the planar perturbation derivative in \(\lambda\), and the independence of (B5) from \(s_3\). At \(s_3=-a\) the form is strictly below \(-t\) on the free span of labels \(|p|^2+z^2-1\le a/100\). At \(s_3=a\) it is above \(t\) on the span with \(|p|^2+z^2-1\ge-a/100\). Indeed the axial displacement has magnitude at least \(1.19a\) with the correct sign, the planar shift costs at most \(.04a\), and all potential and (B5) errors are at most \(2\delta+2M\delta a\). By the same ordered count as (S4), at least as many levels cross as the number of labels in the narrow shell just specified, and each spends length at least \(2t/3\) in \([-t,t]\).

The \(k\)-integral of the number of such labels is at least \(.004\cdot2\pi a/100\), by unfolding in the three coordinates. The planar shifts have probability \(10^{-4}\), the axial length factor after normalization is at least \(t/(3a)\), and we can use \((.8/2)^2\) in the squared norm per counted level, in an eigenbasis of \(D\) respecting the axial eigenvalues. This proves (B10).

## B.6. Resolvent comparison and conclusion

For a Hermitian matrix \(H\) write \(G_H=t(H-it)^{-1}\), a contraction. In our finite spaces we have
\[
            \|G_{H_*}-G_D\|_{\rm HS}^2
                      \le 256\, n(R(H_*-D)R) .                   \tag{B11}
\]
Indeed first keep only the part \(J\) of \(R(H_*-D)R\) of modulus \(\le1/4\), producing a perturbed matrix \(D+R^{-1}J R^{-1}\). The removed rank is at most \(16 n\) with \(n\) equal to the right-hand count. Restoring it changes the scaled resolvent by rank at most \(16 n\) by the resolvent identity, with norm at most 2. For the part kept write \(T=R(D-it)R\), \(\|T^{-1}\|\le\sqrt2\). Then \(\|(T+J)^{-1}\|\le3\), so
\[
   \|t R((T+J)^{-1}-T^{-1})R\|_{\rm HS}
                      \le 3\sqrt2\,\|J\|_{\rm HS},
\]
using \(t\|R\|^2\le1\). Squaring and combining gives (B11). For the difference of the squares of the two scaled resolvents we can multiply the squared bound by 4.

Equations (B6), (B8), (B10) and (B11) imply
\[
  \int_*\|G_{H_*}\|_{\rm HS}^2\le10^{13}t,\qquad
  \int_*\|\chi G_{H_*}^2\|_{\rm HS}^2\ge10^{-21}t,
\]
since \(t>B^{19}Y^2\delta^2\). For example the error in squared norms of differences here is bounded by \(1024 B^3\delta^2Y^2\). Use the triangle inequality in the integrated square norm. But (B4) applied to \(G_{H_*}^2\) column by column bounds the second integral by
\[
        \left(\frac{4(2t+10^{40}\delta^2)}w\right)^2
                                   \int_*\|G_{H_*}\|_{\rm HS}^2 ,
\]
using \(\|H_*G_{H_*}^2 v\|\le t\|G_{H_*}v\|\) by spectral calculus. This is a contradiction since \(t=w/B\). The scale \(w\) here is the actual width in the normalized variables, so (B1) follows for every lattice and band index.

## B.7. Tests and limitation

**Numerical.** In slabs_frame.py the axial generator, its commutator and skew symmetry, the exponential change of basis, the spectral functions of \(Z_\eta\) and exact preservation of its eigenspaces were tested for nearly coalescing labels. With axial frequency separation \(10^{-13}\) and \(\delta=10^{-6}\), the norm difference of the two box matrices after conjugation was about \(.93\delta^2\). In slabs_count.py the exterior correction, end of the cutoff support, commutator, axial and planar derivative bounds, crossing count, strip cancellation and (B11) were checked. The maximum squared-resolvent-difference ratio for (B11) before the factor 256 was below .89 in the test. The determinant estimates also use the tests for S.1 and M.2. Outputs have the same stems in output/.

**Limitation.** The corrected axial energy is available here because the plane term preserves the axial label and the axial term preserves the planar one. The two polarizations in (B3) can still mix in the plane. The proof does not reduce the full Maxwell spectrum to a sum of two scalar spectra.

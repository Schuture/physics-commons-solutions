# Averaging in energy and splitting off only one coordinate

**Theorem 10 (proved).** In the 3D scalar problem suppose \(V_0\), of absolute value at most 1, is the sum of an arbitrary real bounded periodic function on a plane and an arbitrary real bounded periodic function along its perpendicular direction. For any admissible scalar \(V\) and all \(0<\delta\le1/2\),
\[
     w(V)\le 10^{17}\delta^2\log^2(2/\delta)+4\delta\|V-V_0\|_\infty .
                                                                       \tag{E1}
\]
The constants are uniform in the plane lattice, line period and all harmonics. In particular this treats coupled planar profiles even if their power is distributed over arbitrarily many slow scales and over backscattering frequencies. All statements up to the numerical tests below are **proved**.

## E.1. A general estimate for distances to a scalar Schrödinger spectrum

Let \(1\le d\le3\), let \(U\) be real, \(|U|\le1\), periodic for any full-rank lattice in \(\mathbb R^d\), and set
\[
   H_U=-\Delta-\delta U,\qquad d_U(E)=\operatorname{dist}(E,\sigma(H_U)),
   \qquad I=[1/4,3/4],\qquad Y=\log(2/\delta).
\]
There is **no** separability assumption on \(U\). For \(0<\delta\le10^{-4}\), \(\delta^2\le t\le\delta\),
\[
      t\,|\{E\in I:d_U(E)>t+8\delta^2\}|
                                  \le10^{14}\delta^2Y^2 .             \tag{E2}
\]
Thus one can control the length of the set of energies deep inside gaps. The importance of the second variable in the calculation is that the energy plays this role exactly.

**Reduction to matrices.** Take momenta \(p\in k+\Gamma^*\) with \(1/4\le|p|\le2\), \(k\) in a reciprocal cell \(\mathcal B\), and allow a further shift \(s\) with \(|s|\le r=1/40\). Use
\[
              H(s)=\operatorname{diag}(|p+s|^2)-\delta \mathcal U,
                \qquad \mathcal U_{p,p'}=\hat U(p-p').
\]
For \(E\in I\), the free inverse off the kept set at the displaced momenta has norm at most 8, since \(1/4-(1/4+r)^2>1/8\) and \((2-r)^2-3/4>1/8\). As in S.2 of [SECTORS.md](SECTORS.md), add to a unit vector the outside correction given by the outside free inverse times the outside part of \(\delta U\) acting on the vector. This leaves an extra residual of norm at most \(8\delta^2\), without decreasing the vector norm. Use the line or space spectral test by cutoff as in §2 of NOTES.md, with Fourier truncation in the free graph norm if needed. Thus on the set in (E2), \(H(s)\) has no eigenvalue in \((E-t,E+t)\).

**Counting in orthants.** Partition \(p\) into \(2^d\) orthants, assigning zero coordinates to the nonnegative side. Let \(D(s)\) be the part of \(H(s)\) diagonal in these blocks, with all couplings inside each orthant kept. At every \(E\in I\) we have
\[
      \int_{\mathcal B}\!\!dk\,r^{-d}\int_{|s|\le r}
                         N_{D(s)-E}(-t/3,t/3)\,ds\ge 10^{-7}t .      \tag{E3}
\]
Indeed in each orthant let \(n\) be its unit diagonal direction, and write \(s=s_\perp+x n\) with \(|s_\perp|\le r/200,\ |x|\le r/2\). The diagonal free velocities \(2(p+s)\cdot n\) are between \(1/(2\sqrt 3)-2r>0\) and 5, and hence the ordered eigenvalues increase with secant slopes in that range by the finite variational principle. At \(x=-r/2\) the span of the modes with \(|p|^2\le E+.001\) lies strictly below \(E-t/3\) in quadratic form. At \(x=r/2\) the span with \(|p|^2\ge E-.001\) lies strictly above \(E+t/3\). For these inequalities the endpoint contribution \(r |p\cdot n|\) is at least \(r/(4\sqrt3)\), while the combined error besides .001 is at most \(4r/200+r^2+\delta\). Thus each mode in the middle shell \(||p|^2-E|\le.001\) contributes at least \(2t/15\) to the integrated count in \(x\), using both endpoint dimension inequalities as in S.2. The integral in \(k\) of the number of such modes is at least .002 by unfolding to the shell volume in each dimension. The transverse measure divided by \(r^{d-1}\) is at least \(\pi/200^2\) (one in dimension one). This gives (E3).

**The joint integral.** Write \(R=(|D(s)-E|+t)^{-1/2}\) and \(X=R(H(s)-D(s))R\). We claim
\[
     \int_I dE\int_{\mathcal B}dk\,r^{-d}
                           \int_{|s|\le r}\|X\|_{\rm HS}^2\,ds
                        \le 2\cdot10^5\,\delta^2Y^2.                \tag{E4}
\]
Fix two different orthants. Select a coordinate \(i\) whose signs differ, and orient it so the first orthant has the larger values of that coordinate. Keep \(s_\perp\) perpendicular to this coordinate fixed. Use \(x=s_i\) in this orientation and \(z=E-|s|^2\) as variables, of unit absolute Jacobian. The two matrices \(D(s)-E\) on the selected blocks are affine pencils in \(x,z\). Their velocities are respectively \(2p_i,-1\) and \(2p_i',-1\), with the \(p_i\)'s understood in oriented coordinates. Using the order of variables \(z,x\), the tensor determinant in S.1 is diagonal with entries \(2(p_i-p_i')=2|p_i-p_i'|>0\).

In (S3) we use the more precise estimate from its proof, namely the squared norm of \(\Delta^{-1/2}\) applied to the vector of matrix entries. This holds also in the simple-spectrum approximation since the velocities stay fixed. Both weights are \(\mathbf1_{[-8,8]}(\lambda)/(|\lambda|+t)\), with integral at most \(6Y\), sufficient on our parameter range. Extend the two-variable integral to the whole plane for this nonnegative integrand. The cost for this block is thus bounded before the remaining integrations by
\[
             (6Y)^2\delta^2\sum_{p,p'}\frac{|\hat U(p-p')|^2}{2|p_i-p_i'|}.
\]
Now sum over all ordered pairs of distinct orthants. For each choice of \(i\) the transverse volume is at most \((2r)^{d-1}\). Each ordered pair of momenta is used at most once. For any fixed \(q=p-p'\) with \(q_i\ne0\), in the **original** coordinates, opposite signs constrain \(p_i\) to an interval of length exactly \(|q_i|\), up to endpoints. The volume after unfolding the \(k\)-integral is therefore bounded by \(4^{d-1}|q_i|\). The other terms with \(q_i=0\) cannot cross that boundary. This cancels the denominator even at arbitrarily small transfers. By Parseval we get (E4), since
\[
                        36\,d\,8^{d-1}/(2r)\le2\cdot10^5 .
\]
All estimates are unaffected by sectors with no modes.

On the set in (E2) the inertia comparison of S.6 gives \(N_{D(s)-E}(-t/3,t/3)\le8\|X\|_{\rm HS}^2\), just cutting at singular value \(1/2\). Integrating and using (E3) and (E4) gives (E2).

## E.2. Application to a plane and a line

Work in the mid-gap coordinates of NOTES.md. We can write \(V_0=U(x_1,x_2)+B(x_3)\) in orthogonal coordinates with \(|U|,|B|\le1\). Indeed subtract the midpoint of the essential range of the plane term and add it to the line term. Then \(U\) has symmetric essential bounds \(\pm a\), \(a\le1\), and independence of coordinates gives \(|B|\le1-a\).

Take \(t=10^{15}\delta^2Y^2\). When \(\delta>10^{-4}\) or \(t>\delta\), (E1) follows from \(w\le4\delta\). Otherwise apply (E2) in both dimensions. There is some \(E\in I\) such that
\[
                    d_U(E)\le t+8\delta^2,\qquad
                    d_B(1-E)\le t+8\delta^2 ,
\]
since \(1-I=I\) and the total excluded length is at most .2. Products of approximate eigenvectors as in §5.2 of NOTES.md therefore show
\[
 \operatorname{dist}\big(0,\sigma(-\Delta-1-\delta V_0)\big)
                        \le 2(t+8\delta^2).
\]
Adding \(-\delta(V-V_0)\) in the residual and using (4) of NOTES.md proves (E1).

## E.3. Checks and scope

**Numerical.** energy_average.py tests the joint determinant including projected velocities as small as .00005, the quadrature of the weighted estimate and the opposite-sign strip, the crossing count in dimensions 1–3, a one-dimensional example with a positive gap, and the tensor sum for a genuinely nonseparable planar profile plus one line. The 1D sampled Bragg gap was about .04 for \(\delta=.04\) and the measured ratios \(t\,|\{d_U>t\}|/\delta^2\) at three thresholds were between .044 and .120. This example is outside the small range used in (E2), and is a test of the scaling. The tensor spectrum identity in the finite matrices had maximum error below \(5\cdot10^{-14}\). See output/energy_average.txt.

**Limitations.** The variable \(E\) in (E2) is for a fixed additive potential. Applied directly in three dimensions, that estimate controls an average and cannot by itself give a square bound for a single gap. In (E1) separation makes the extra variable available at one fixed energy of the original pencil. The proof does not require either factor to have widening bands or any lower bound on its spectral measure.

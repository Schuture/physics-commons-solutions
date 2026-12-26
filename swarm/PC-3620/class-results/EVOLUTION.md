# A velocity estimate without logarithmic loss

**Theorem 22 (proved).** In the scalar problem of [NOTES.md](NOTES.md), \(d=3,\ 0<\delta\le1/2\), let \(|V_0|\le1\) be any periodic profile on a plane plus any periodic profile in the perpendicular coordinate, with bounded real summands. Then for any admissible scalar \(V\),
\[
          w(V)\le 2\cdot10^5\delta^2+4\delta\|V-V_0\|_\infty .       \tag{U1}
\]
This removes the logarithms from Theorem 10. The constants work for all periods and lattices, and no condition on the Fourier spectrum of either summand is used. The separable lower bound of Theorem 6 applies inside this class as well.

The main ingredient is a log-free bound on velocity changes in a unitary time evolution. The velocity need not have separated eigenvalues. Even arbitrarily small spacings are allowed. A moving cutoff between any two velocities costs their inverse difference. Integrating over the cutoff cancels that cost. The estimate gives a weak \(L^1\) bound for the distance from the spectrum in dimensions one through three. Everything up to the last section of tests is **proved**.

## U.1. A matrix integral

Let \(H_0=H_0^*\) and \(V=\operatorname{diag}(v_j)\) be finite matrices of the same size with real \(v_j\), and put
\[
          U(x)=\exp(-iT(H_0+xV)),\qquad T>0 .
\]
The letter \(V\) in this section denotes velocity. We claim
\[
  \int_{\mathbb R} \sum_{i,j}|v_i-v_j|\, |U(x)_{ij}|^2\,dx
            \le 2\pi T \sum_{v_i\ne v_j}|(H_0)_{ij}|^2.             \tag{U2}
\]
Consequently the integral of \(\|[V,U(x)]\|_{\rm HS}^2\) has the same bound multiplied by \(\max v_i-\min v_j\).

Fix a real level \(c\) different from all velocities and take \(I=\{i:v_i>c\}\), with \(0<m=|I|<n\), \(n\) the matrix size. Let \(P\) be its coordinate projection. For complex \(z\), consider the entire function
\[
 F(z)=\exp(iT\,{\rm tr}(P(H_0+zV)))\,\det U(z)_{I,I}.
\]
The determinant is the compression of the induced evolution on the \(m\)-th exterior power to the unit basis vector \(e_I\). More explicitly, let \(A^{[m]}\) be the sum of \(A\) acting in one factor at a time on antisymmetric tensors. Differentiating the product of \(m\) copies of the evolution in time gives generator \(-i(H_0^{[m]}+z V^{[m]})\). Its matrix entry from \(e_I\) to itself in the exponential is the stated minor by the determinant expansion. Put
\[
       C=H_0^{[m]}-{\rm tr}(P H_0),\qquad
       D={\rm tr}(PV)-V^{[m]},
\]
subtracting scalars times the identity. The matrix \(C\) is Hermitian with zero \(I,I\) entry. The nonnegative diagonal \(D\) vanishes precisely on \(e_I\), since \(I\) gives the unique maximal sum of \(m\) velocities. Thus
\[
                    F(z)=\langle e_I,\exp(T(-i C+i zD)) e_I\rangle .
\]
For \({\rm Im}\,z\ge0\) the derivative of squared norm along this evolution is nonpositive, giving \(|F(z)|\le1\).

As \(y\to+\infty\) one has
\[
              F(iy)=1-\frac{T}{y}\,\mathcal E+o(1/y),\qquad
    \mathcal E=\sum_{i\in I,\ j\notin I}
                       \frac{|(H_0)_{ji}|^2}{v_i-v_j}.              \tag{U3}
\]
For the proof write the solution with initial vector \(e_I\) as \(a(t)e_I+b(t)\) in this orthogonal splitting. Write \(C_1,D_1\) for the complementary compressions and \(w=C e_I\) on the complement. Then
\[
 a'=-i w^* b,\qquad b(t)=-i\int_0^t e^{-(yD_1+i C_1)(t-s)} w a(s)\,ds .
\]
Since \(D_1\ge d\,1\) for some \(d>0\) here, the exponential norm is bounded by \(e^{-yd(t-s)}\), so \(\sup\|b\|\le\|w\|/(yd)\) and \(a(t)\to1\) uniformly for \(0\le t\le T\). Substitute \(u=y(t-s)\) to get \(yb(t)\to-iD_1^{-1}w\) for every \(t>0\) by dominated convergence. Integrate \(y a'\) on \([0,T]\). Each coordinate of \(w\) is zero except for a single replacement of an index \(i\in I\) by \(j\notin I\), where it is \(\pm (H_0)_{ji}\). On that coordinate \(D_1\) has value \(v_i-v_j\). This proves (U3). Only this limit for each fixed matrix uses \(d\), which does not occur in the final estimate.

It follows that
\[
                     \int_{\mathbb R} -\log|F(x)|\,dx\le \pi T\mathcal E.
                                                                      \tag{U4}
\]
Here are the details of the analytic inequality. Map the unit disk to the upper half-plane by \(z=iy(1+\zeta)/(1-\zeta)\), with \(y\) large enough that \(F(iy)\ne0\). On circles centred at 0 of radius \(r<1\) avoiding zeros, the mean of the log modulus of the composed function is at least its value at the centre. Indeed on that closed disk factor out the finitely many zeros. The zero-free part has a holomorphic logarithm, and each zero at \(\zeta_0\) contributes circle mean \(\log r\ge\log|\zeta_0|\), by expanding \(\log(1-\zeta_0/\zeta)\). Take \(r\uparrow1\) on such circles. Fatou's inequality for the nonnegative negative log and the boundary change of variable give
\[
  \frac1\pi\int_{\mathbb R}\frac{y}{x^2+y^2}(-\log|F(x)|)\,dx
                                   \le-\log|F(iy)|.
\]
Multiply by \(\pi y\), use monotone convergence, and apply (U3).

For real \(x\), the singular values \(\sigma_j\) of \(U_{I,I}\) are at most 1. The leakage from \(I\) to its complement satisfies
\[
          \sum_{i\in I,j\notin I}|U(x)_{ji}|^2
              =\sum_j(1-\sigma_j^2)\le -2\log|F(x)|.
\]
The reverse leakage is equal to the first by unitarity. Integrate the two over \(x\) and then over \(c\). A pair with \(v_i>v_j\) occurs over length \(v_i-v_j\), exactly cancelling the denominator on the right in (U3). Since \(H_0\) is Hermitian we obtain (U2), including the factor 2 for both orientations. Empty cuts give zero.

## U.2. A spectral tail bound

For \(H(x)=H_0+xV+x^2 1\), let \(E_j(x)\) be its eigenvalues in any orthonormal eigenbasis and \(V_{ij}(x)\) the entries of the velocity matrix in that basis. In this notation \(V\) still excludes the scalar derivative \(2x\). For \(t>0\),
\[
  \int_{\mathbb R}\sum_{|E_i(x)-E_j(x)|\ge2t}|V_{ij}(x)|^2\,dx
   \ \le\ \frac{\pi\,\operatorname{diam}(\sigma(V))}{t}
                             \sum_{v_i\ne v_j}|(H_0)_{ij}|^2 .        \tag{U5}
\]
The entries on the right are in the original basis. Indeed scalar terms do not affect the commutator norm in (U2). Average \(\|[V,\exp(-iT H(x))]\|_{\rm HS}^2\) over \(0\le T\le1/t\) with total mass one. In the eigenbasis the factor multiplying \(|V_{ij}(x)|^2\) becomes \(2(1-\sin s/s)\), \(s=(E_i-E_j)/t\), with its continuous value at zero. This factor is nonnegative and at least 1 on \(|s|\ge2\). The mean of \(T\) is \(1/(2t)\), proving (U5).

## U.3. Depth of gaps averaged over energy

Let \(d=1,2,3\), let \(U\) be real periodic with \(|U|\le1\), and set
\[
       d_U(E)=\operatorname{dist}(E,\sigma(-\Delta-\delta U)),
                  \qquad I_0=[1/4,3/4].
\]
For \(0<\delta\le10^{-4},\ t>0\) we claim
\[
    t\, |\{E\in I_0:d_U(E)>t+2\delta^2\}|\le 3000\delta^2 .          \tag{U6}
\]
Fix a unit direction \(e\), and for each \(k\) in a reciprocal cell \(\mathcal B\) keep \(p\in k+\Gamma^*\), \(|p|\le2\). Use
\[
 H(x)=\operatorname{diag}(|p+x e|^2)-\delta U_R,\qquad
               V=\operatorname{diag}(2p\cdot e),\qquad |x|\le1/4
\]
with \(U_R\) the compression of multiplication. For \(E\) in the set of (U6), \(H(x)\) has no eigenvalue within \(t\) of \(E\), including the endpoints. Indeed the free inverse on the exterior at \(E\) has norm at most 1 since \((2-1/4)^2-3/4>1\). For a unit eigenvector \(u\), with \(P\) the projection onto the kept labels, add
\[
         v=\delta\operatorname{diag}_{|p|>2}
               \big((|p+xe|^2-E)^{-1}\big)\,(I-P)Uu
\]
inserted in the exterior. Its norm is at most \(\delta\). The free part acting on it exactly cancels the exterior error from \(u\). This leaves an extra residual of at most \(\delta^2\) in the full problem, and the corrected vector has norm at least 1. The spectral test by cutoff in §2 of NOTES.md proves the assertion. It applies also to the additive operator by omitting the density factors. If necessary truncate the exterior correction first in the free graph norm on the cell.

Let \(P_E(x)=\mathbf1_{(-\infty,E)}(H(x))\). For each such \(E\),
\[
 \int_{\mathcal B}{\rm tr}\,V(P_E(-1/4)-P_E(1/4))\,dk\ \ge .4.        \tag{U7}
\]
At zero perturbation the left side equals the volume \(\omega_d E^{d/2}\) of the radius-\(\sqrt E\) ball, at least \(\pi/6\) in these dimensions. Indeed unfolding puts the entire ball centred at \(-xe\) inside the kept region and the integral of \(2p\cdot e\) on it is \(-2x\) times the volume. For the error at each endpoint, each diagonal occupation differs from the free one by at most \(\min(1,\delta^2/(|p+xe|^2-E)^2)\). This follows by testing the coordinate vector at its free eigenvalue and squaring the spectral bound on its projection to the other side. Multiply by 4 and integrate. For \(s=|p+xe|^2\ge1/8\) the volume density of \(s\) on the enlarged full ball up to \(s=(2.25)^2\) is \(d\omega_d s^{d/2-1}/2\le16\). The displayed minimum integrates to \(4\delta\) on the whole line in \(s\). For smaller \(s\) use \(64\delta^2\) on volume at most 34. Hence each endpoint error is at most \(300\delta\), proving (U7).

For fixed \(E\) in this set the projection is differentiable. Locally integrate \((z-H(x))^{-1}dz/(2\pi i)\) on a contour surrounding precisely the eigenvalues below \(E\), using the spectral decomposition to identify the integral. Differentiation under this integral is valid since the contour stays off the spectrum locally. Differentiating \(P_E^2=P_E\) shows that \(P_E'\) is off-diagonal between the two spectral subspaces. Differentiating \([H,P_E]=0\) then gives \((P_E')_{ij}=-V_{ij}(x)/(E_j-E_i)\) for \(E_i<E<E_j\), and the adjoint entries in the reverse block. This works also at repeated eigenvalues on either side. Thus
\[
          -{\rm tr}\,V P_E'(x)=
            2\sum_{E_i(x)<E<E_j(x)}
                  \frac{|V_{ij}(x)|^2}{E_j(x)-E_i(x)} .
\]
Only the off-diagonal part of \(H'=V+2x1\) enters here. Integrate over these \(E\). For a pair the length is at most \(E_j-E_i\), and only pairs with \(E_j-E_i\ge 2t\) occur. This bounds the integral by the sum in (U5), already accounting for both orientations. Now integrate in \(x\) on \([-1/4,1/4]\) and over \(k\), using (U7) on the left and the whole real line in (U5) on the right. The nonnegative sums are measurable, for instance by finite spectral calculus, and no choice of basis inside an eigenspace matters. The diameter of \(V\)'s spectrum is at most 8. The off-diagonal sum on the right of (U5) integrates over \(k\) to at most \(34\delta^2\), by the contraction bound on \(U_R\) and the volume of the kept ball. Thus
\[
        .4\,|\{E\in I_0:d_U(E)>t+2\delta^2\}|
                                 \le 8\pi\cdot34\,\delta^2/t ,
\]
which proves (U6).

## U.4. Application

Write \(V_0=U(x_1,x_2)+W(x_3)\) with \(|U|,|W|\le1\) by shifting constants between the factors. Indeed subtract the midpoint of the essential range of the plane function from that function and add it to the line term. If the new plane function has essential extremes \(\pm a\), the line term has modulus at most \(1-a\) by independence of the coordinates. Choose \(t=2\cdot10^4\delta^2\). For \(\delta\le10^{-4}\), (U6) in dimensions 2 and 1 and \(1-I_0=I_0\) give an \(E\in I_0\) with
\[
               d_U(E),\ d_W(1-E)\le t+2\delta^2 ,
\]
since the excluded lengths sum to at most .3. Take products of unit approximate eigenvectors in the two factors. The product belongs to the domain of the additive operator since each factor has two derivatives in \(L^2\). The product residual is the sum of the two one-factor residuals tensored with the other unit vector. Passing to the limit gives distance to zero for \(-\Delta-1-\delta V_0\) at most \(2(t+2\delta^2)\). Add the residual \(\delta\|V-V_0\|_\infty\) and apply (4) of NOTES.md, giving (U1). For larger \(\delta\) use \(w\le4\delta\).

## U.5. Checks and limits

**Numerical.** In evolution.py, for matrices up to size seven and repeated as well as distinct velocities, the exterior-power formula matched the direct minor to below \(3\cdot10^{-15}\). The ratios in the truncated negative-log integral reached .998 or less and the ratios for the velocity commutator reached .49 or less. A direct time quadrature tests (U5), including large separations. In an initial version of that last check an extra array axis led to an incompatible shape in quadrature. The corrected comparison has absolute differences below \(4\cdot10^{-6}\). In evolution_energy.py the finite differences, energy integration and endpoint error bounds were tested in dimensions 1–3 and on small Hermitian matrices. A two-mode crossing gave a deep energy window of length .048 and velocity flux about 2.78. Additional tests of the product and cutoff steps are in energy_average.py. See the matching output files.

**Limitation.** The cancellation of \(E_j-E_i\) in U.3 uses the energy integral. An individual gap of width \(t\) gives only a length of order \(t\) in this argument, which by itself would give an order-\(\delta\) obstruction. In U.4 the separate line factor supplies a full interval of adjustable energies at one fixed target.

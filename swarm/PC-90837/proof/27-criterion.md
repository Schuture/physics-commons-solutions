# XXVII. An explicit one-length criterion and unconditional convergence

**Proved.** For the Heisenberg ring of the question with *any* spin, and even \(n\ge4\), set \(B=(2S+1)^2\). Then
\[
 \boxed{\displaystyle
 \gamma_n(S)\ \ge\ 10^{15} B\,\frac{\log n}{n}
   \quad\Longrightarrow\quad D(n,n^2)\le1/200
   \quad\Longrightarrow\quad
     \inf_{\ell\ {\rm even},\,\ell\ge n}\gamma_\ell(S)
                                 \ge\frac{\log 2}{n^2}.}      \tag{XXVII.1}
\]
Only the first implication is new to this part of the argument. The size of the displayed numerical constant allows very crude bounds. In particular this is an analytic criterion using only the first spacing at **one** length. It does not assume a count of low-energy states or any comparison of ground energies. It is inefficient at the small spins for which numerical proofs are available.

Consequently the following alternative holds at each fixed spin.

* If \(\Delta(S)=0\), then \(\gamma_n(S)<10^{15}B(\log n)/n\) at every even \(n\).
* If \(\Delta(S)>0\), the first inequality of (XXVII.1) holds for every sufficiently large even \(n\), and XX applies.

In particular **the liminf is always a limit**, and
\[
          |\gamma_n(S)-\Delta(S)|\le C_S(1+\log n)/n          \tag{XXVII.2}
\]
at all even sizes. By XX and (XXIV.1) this bound also holds uniformly with an arbitrary proper rotation on the closing bond of any even ring. The argument does not use any hypothesis on ground states on the infinite line. It leaves open which alternative holds for the integer spins outside the range of XII and the earlier fixed-spin results.

## XXVII.1 Local approximation of a logarithm

Assume the first inequality of (XXVII.1) and write \(\delta=\gamma_n(S)\). Since \(\delta\le2\) by XX.2, we have \(B\le n,\ n\ge10^{12}\). Use
\[
     T=2n^2,\qquad J=n^{10},\qquad \tau=T/J=2n^{-8}.
\]
At either \(N=n\) or \(N=2n\) sites take the matrix \(L(\tau)\) of (XXVI.2), allowing a separate \(z\)-rotation on every bond. We claim there is a self-adjoint truncation \(L^{[20]}\) such that
\[
 \|L(\tau)-L^{[20]}\|\le n^{-100},\qquad
 \|L(\tau)-H\|,\ \|L^{[20]}-H\|\le n^{-3},                   \tag{XXVII.3}
\]
where \(H\) includes the bond rotations. Moreover, \(L^{[20]}\) is a sum of terms on intervals of at most 20 edges, depending only on the angles of those edges. The sum of norms touching any one site is at most \(3B\), and the derivative with respect to an angle has norm at most \(2B\). This truncation has the same local frame covariance and \(2\pi\)-periodicity in the angles as the exact \(L\).

Here are details. Replace the step by separate complex variables \(z_e\) on the edges, including the scalar of (XXVI.1), and allow the angles to have imaginary parts \(\le 1/(b+1)\) in modulus. Interpret the adjoint of the rotating unitary by analytic continuation as its inverse. At zero imaginary parts \(\|U_e(z_e)-1\|\le e^{2B|z_e|}-1\) from the product expansion and \(\|B_{a,a}\|=2\). The complex conjugation by rotations increases this by at most \(e^{2S/(b+1)}<3\). For \(|z_e|\le r=(1000NB)^{-1}\), the resulting bound is \(\le9B|z_e|\), also valid for the deviation of the analytic square root from 1 by the absolutely summed binomial series. Take the product of the square roots in the even layer. The argument of the logarithm differs from 1 by norm at most \(e^{18NBr}-1<1/10\). Its logarithm by the power series has norm \(\le1\) on the polydisk. On the common variable the coefficient of degree one in the negative logarithm is \(H\), by XXVI.1. Keep degrees through 20 and divide by \(\tau\) to define \(L^{[20]}\). The omitted tail and the tail after degree one are at most
\[
     2r^{-1}(\tau/r)^{20},\qquad 2r^{-1}\tau/r
\]
respectively, also for the latter sum if truncated, by Cauchy's formula. Since \(r^{-1}\le2000 n^2,\ \tau/r\le4000 n^{-6}\), this proves (XXVII.3).

A monomial with disconnected edge support in the logarithm has coefficient zero. Restricting to its support gives a tensor product over the components, whose logarithm is the sum of their logarithms near the identity, first for real small variables and then by analyticity. The same restriction shows that each coefficient acts on its support and uses only its angles. Each coefficient is self-adjoint at real angles since the multivariate logarithm at small real variables is. The frame identities hold coefficientwise. Per site there are at most \((k+1)2^{k-1}\) monomials of degree \(k\le20\) with connected support touching that site, by compositions of \(k\) and placement of the interval. Each is bounded before division by \(\tau\) by \((\tau/r)^k\), and differentiation in a single angle adds at most a factor \(b+1\) by Cauchy's formula. Thus even including that factor the total per site from \(k\ge2\) is at most
\[
  (b+1)r^{-1}\sum_{k=2}^{20}(k+1)(2\tau/r)^{k-1}<1 .
\]
The linear terms give the original bonds, of norm \(S(S+1)\) and angular derivative norm \(\le S(S+1)\) as in XXIV. This proves the claim.

## XXVII.2 Two separated twists

On the \(n\)-ring insert angles \(v,w\) at two opposite bonds. By local frame changes the operators at these angles are unitarily equivalent to those with one angle \(v+w\) on the closing bond. Indeed for two lists of angles with the same sum the differences are the consecutive increments of site angles. Write \(L_*=L^{[20]}(v,w)\) and let \(f(v+w)\) be its lowest energy. By (XXIV.1) and (XXVII.3), at **all** real angles the first spacing of \(L_*\) is at least
\[
    \delta-2\pi^2 S(S+1)/n-2n^{-3}\ge g:=\delta/2 .
\]
Here changes of eigenvalues are bounded by the operator norm of the change, by the variational characterization, or by testing on the span of the lowest levels and taking a vector orthogonal to any given smaller-dimensional subspace. In particular \(f\) is smooth by the local resolvent projection onto its simple level. Use \(A=\partial_v L_*,\ C=\partial_w L_*\). They act on at most 41 sites each, of mutual distance \(\ge n/3\), have norm \(\le2B\), and \(\partial_v\partial_w L_*=0\). For the normalized ground vector and \(Q\) its orthogonal complement projection, differentiation of the eigenvalue equation gives
\[
     f''(v+w)=-2\Re\langle A\, Q(L_*-f)^{-1}Q\, C\rangle ,    \tag{XXVII.4}
\]
with the inverse on the complement. Indeed the complementary derivative of the vector in \(w\) is \(-Q(L_*-f)^{-1} Q C\) applied to that vector, and a change of phase does not affect the derivative of the mean of \(A\).

We prove
\[
                        |f''|\le n^{-150}.                    \tag{XXVII.5}
\]
For clarity we give the locality and spectral estimates. Write \(\alpha_t(X)=e^{itL_*}X e^{-itL_*}\). The commutator satisfies
\[
 \|[\alpha_t(A),C]\|\le
  2\|A\|\|C\|\exp(1000B|t|-n/60).                             \tag{XXVII.6}
\]
In fact, for a site set \(D\) let \(u(D,t)\) be the supremum of this commutator norm over inputs of norm at most one on \(D\), keeping \(C\) fixed. Write \(L_*=\sum_X h_X\) using the intervals above. Only terms meeting \(D\) enter the derivative of \(\alpha_t(A)\) for such an input. The Jacobi identity expresses the derivative of the commutator as a commutator with \(i\sum_{X\cap D\ne\emptyset}\alpha_t(h_X)\), plus terms bounded by \(2\sum_{X\cap D\ne\emptyset}\|h_X\|u(X,t)\). Remove the first term by solving the homogeneous unitary conjugation equation. Integration gives the corresponding recursive bound by \(u(D,0)\) plus the integrated second sum, valid also in negative time with reversed parametrization. Iterate. Every nonzero initial commutator requires a chain of at least \(n/60\) overlapping interaction intervals to reach \(C\), since the distance is at least \(n/3\) and each diameter is at most 20. For length \(l\) the total bound is at most
\(2\|A\|\|C\|(2\cdot41\cdot3B |t|)^l/l!\)
by the norm sum and the time simplex. The remainder tends to zero by this same estimate. Multiply by \(e^{l-n/60}\ge1\) in the sum to get (XXVII.6).

Put \(t_*=n/(120000 B)\) and \(\sigma^2=t_*/g\). For a real centred normal variable of variance \(\sigma^2\) let \(w_\sigma(t)\) be the probability that its absolute value exceeds \(t\). Then for \(\omega\ge g\)
\[
 \int_0^\infty w_\sigma(t)\sin(\omega t)\,dt
             =(1-e^{-\sigma^2\omega^2/2})/\omega .
\]
Integrate first up to the random absolute value and use the Gaussian characteristic function, obtained by differentiating and integrating by parts. This approximates \(1/\omega\) with error \(\le g^{-1}e^{-g t_*/2}\). In (XXVII.4) the absolute sum of the coefficients in the reduced resolvent expansion before division by the excitation energies is at most \(\|A\|\|C\|\) by Cauchy–Schwarz. The sum of their real parts times the sines is
\[
    \frac1{4i}\left\langle[A,\alpha_t(C)]-[A,\alpha_{-t}(C)]\right\rangle ,
\]
by inserting the eigenbasis, with zero contribution from the ground level. Its modulus on \(0\le t\le t_*\) is bounded by \(\|A\|\|C\|e^{-n/120}\) by (XXVII.6). Beyond \(t_*\) it is bounded by \(\|A\|\|C\|\), and the integral of \(w_\sigma\) there is at most \(2g^{-1}e^{-gt_*/2}\) by integrating \(2e^{-t^2/(2\sigma^2)}\) with the extra factor \(t/t_*\). Thus the right side of (XXVII.4) in modulus is at most
\[
         8 B^2\left(t_*e^{-n/120}
                          +3 g^{-1} e^{-g t_*/2}\right).
\]
This proves (XXVII.5), since \(g^{-1},t_*,B\le n\), \(n\ge10^{12}\) and \(g t_*\ge10^{15}\log n/240000\).

## XXVII.3 Return to the exact traces

By periodicity the oscillation of \(f\) is at most \(2\pi^2 n^{-150}\) by Taylor expansion at its minimum. For \(L_{n,\phi}(\tau)\) in (XXVI.2) the oscillation of the ground energy is therefore at most \(3n^{-100}\), by (XXVII.3). Its gap is likewise at least \(g\). At \(T=2n^2\) the contribution of all excited levels divided by the largest Boltzmann weight is at most
\((b+1)^n e^{-Tg}\le n^{-200}\).
Consequently the log of the ratio inside (XXVI.4) has modulus at most \(3T n^{-100}+2n^{-200}\le n^{-96}\). Hence \(\epsilon\le n^{-95}\). With \(m=2Jb\le n^{11}\), the right side in (XXVI.4) is \(\le n^{-12}\) and the left side in (XXVI.5) is at most \(-2\log(1-n^{-12})\le4n^{-12}\).

On returning from \(L\) to the original Hamiltonian each log trace changes by at most \(T n^{-3}\) at **both** lengths \(n,2n\), by (XXVII.3) and the ordered eigenvalue bound. Thus
\[
                   q(n,2n^2)\le4n^{-12}+6/n .
\]
The original time defect \(p(n,n^2)\) is at most \(2(b+1)^n e^{-n^2\delta}\le 2n^{-200}\). Now (XII.2) gives \(D(n,n^2)\le1/200\), proving (XXVII.1). All estimates are on finite matrices. The use of degree 20 followed by a time evolution of polynomial length avoids multiplying the bit count in (XXVI.4) by an inadequate first-order product-formula error. Only after the concentration estimate do we use such a first-order bound.

Numerical tests of the rotation estimate, the two-seam derivative, the logarithm expansion, the filter, and the scalar powers appear in `diagnostics/rotation_checks.py`, `diagnostics/local_flux_checks.py` and `diagnostics/criterion_checks.py`. No numerical premise is used in (XXVII.1).


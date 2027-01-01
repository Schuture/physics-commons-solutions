# Fluctuations of the measured gas

**Status: proof.** This supplement predicts the sampling uncertainty, including the covariance between two different patterns using the *same* spectral list. It concerns actual intensity and window eigenvalues, in the scaling of [proof.md](proof.md). It also shows how the available space that limits the launch density reappears in the noise of a spectral measurement. This noise is due to the random ensemble, before any transmitter or receiver noise.

## 1. Statement

Use a shared i.i.d. sample \((z_i,r_i)\) of law
\(d\nu/M=m(z)dA(z)dr/M\), \(0<r<1\). For each target set \(U_i\) to its conditional launch quantile at \(r_i\). Different targets can share the annular variables or use independent ones. Define the centered random sum
\[
 Z_N(g)=\sum_i g(z_i,r_i)-L\int g\,d\nu .
\]
At each prescribed cut \((X,T)\), compute from the target
\[
 b=F(X,T,z)/m(z),\qquad p(z)=H_y(h-vT,z),\qquad
 \mathcal D\psi=\eta (I+K p)^{-1}(\psi/\eta).
\]
Here \(b=0\) where \(m=0\), operator \(Kp\) means \(K\) applied after multiplication by \(p\), and everything except the trial probe is on the compact spectral support. Use the cut function
\[
 A_\psi(X,T;z,r)=\psi(z)/2+
      (\mathcal D\psi)(z)\,[1_{r<b(z)}-1/2].                            \tag{1}
\]
In particular \(\mathcal D(4\eta)=4\eta h_X=4\eta(1-K f)\).

Let \(Y_\psi[A,B]\) be the sum of \(\psi\) at the measured window zeros for a real \(C^2_c(\mathbb H)\) test. Use the separate notation \(Y_{4\eta}\) for the **integrated field intensity** on the cell. In the latter case a single cumulative cut from minus infinity is allowed. For a fixed finite list of bounded cuts, times and tests, allowing moving cuts and times and windows as in the theorem, we have
\[
 Y_\psi[A,B]-L\int\psi(F_B-F_A)\,dA
   =Z_N(A_\psi(B,T)-A_\psi(A,T))+O(N^{2/5}\log N) .                     \tag{2}
\]
The error bound holds with failure probability \(O(N^{-P})\) for each fixed \(P\), with constants as in the theorem. In the cumulative case omit the left terms. The exponent in the remainder is a convenient bound.

For fixed macroscopic tests the left sides divided by \(\sqrt L\) thus converge jointly in distribution to centered Gaussians. If \(a,a'\) are the corresponding differences of cut functions, their covariance in the limit is
\[
 \int aa'\,d\nu - \frac{1}{M}\int a\,d\nu \int a'\,d\nu .               \tag{3}
\]
The subtraction accounts for fixed total pole number. Equation (3) follows by the ordinary multivariate central limit theorem. It specifies the leading variance of the field intensities as well, since the total intensity is deterministically \(O(N)\) and the exceptional probability is arbitrarily small polynomially. The same variance conclusion holds for compact spectral tests by the polynomial bound at the end of this supplement.

For a mesoscopic window shrinking to a fixed \((X,T)\) on the macroscopic scale with \(\ell/(N^{4/5}\log^2 N)\to\infty\), center as in (2) and divide instead by \(\sqrt\ell\). The limiting variance is
\[
 \int f(X,T,z)(\mathcal D\psi(z))^2\,dA(z).                               \tag{4}
\]
Indeed \(\mathcal D\psi\) changes by \(O(B-A)\) between the endpoints in sup norm. The leading jump of (1) has squared integral against \(\nu\) equal to \(\int (F_B-F_A)(\mathcal D_B\psi)^2dA\), and its integral in absolute value is \(O(B-A)\). All smooth changes, the cross terms with the jump and the correction for fixed number contribute \(O((B-A)^2)\) to the covariance per \(L\). Use the triangular-array CLT for bounded summands (or Chebyshev when the limiting variance is zero). In particular the local intensity variance per length contains a **square** of the available fraction \(1-Kf\). These are sufficient scale conditions, with no optimality claim. The structure in (4) is consistent with the usual dressed-charge fluctuation formula. The point here is a derivation from this random finite-waveform protocol and its measured observables.

## 2. One correction of the sign boundary

We prove the more accurate expansion (2). Denote the original sign by \(s_i=1_{d_i>0}\), as in §4 of the proof (here \(s_i\) is an indicator, unrelated to the transport speed). Equivalently \(s_i=1_{r_i<b(z_i)}\) almost surely. Use measures
\[
 E=L^{-1}\sum_i(s_i-1/2)\delta_{z_i}-(F-m/2)dA.
\]
In this section \(K_N\) is \(K\) with \(|z-w|\) in the logarithm replaced by \(\max(|z-w|,N^{-b_*})\), for a sufficiently large fixed \(b_*\) depending on the desired probability bounds. It acts on measures as well as densities. It differs from \(K\) on any bounded density by \(O(N^{-2b_*})\) uniformly, by radial integration. Introduce
\[
 \Delta_N=-(I+Kp)^{-1}K_N E,\qquad
 d_i'=d_i+\Delta_N(z_i),\qquad s_i'=1_{d_i'>0}.                          \tag{5}
\]
This is only a device for the proof. No sample-dependent adjustment is made in launching or measuring.

Here are the empirical estimates required below. Put \(\delta=N^{-1/8}\), \(R=N^{2/5}\). For any bounded deterministic real weight \(w\) on the spectral support, and also uniformly for the family \(w(\cdot)=K_N(z,\cdot)\) with \(z\) on that support, we have with high probability
\[
 \|\Delta_N\|_\infty\le C N^{-1/2}\log N,\quad
 \sup_{|z-z'|\le 2\delta}|\Delta_N(z)-\Delta_N(z')|
 \le C\left(\delta N^{-1/2}\log^2 N+N^{-1}\log^3 N\right)=:\omega_N,    \tag{6}
\]
\[
 \sum_i w(z_i)(s'_i-s_i)=L\int wp\Delta_N\,dA+O(R),\qquad
 \#\{i:|d'_i|\le t\}\le C Nt+C R\quad (t\ge0).                         \tag{7}
\]
All bounds allow any prescribed polynomial decay of the exceptional probability.

**Proof of (6).** The centered sum defining \(K_N E\) has uniform exponential moment bounds for individual terms as in §4. A polynomial net with mesh \(N^{-b_*-5}\) and the \(O(N^{b_*}+\log N)\) Lipschitz bound in the probe give \(\|K_N E\|_\infty\le C N^{-1/2}\log N\). For a pair of net probes within \(3\delta\), the increment of the kernel as a function of a sampled pole has second moment \(O(\delta^2\log^2 N)\). On a ball of radius \(6\delta\) use the uniform \(O(\log N)\) bound. Outside, integrate the square of \(C\delta(1+1/|z-w|+|\log |z-w||)\). All probe segments here lie in a bounded subset away from the real line. By Bernstein's inequality for the bounded increments and a union bound over net pairs, the modulus estimate in (6) follows for \(K_N E\). The correction from applying the inverse in (5) is a potential \(K(p\Delta_N)\). The inverse has bounded norm uniformly on compact \((X,T)\) sets by §2 and continuity in operator norm. The potential of a bounded density is Lipschitz on the spectral compact with norm bounded by a constant times the density bound, since the first derivative of the logarithm is locally integrable in the plane. This proves (6).

**Proof of (7).** Partition the support by squares of side \(\delta\). The pair \((z_i,d_i)\) has bounded density with respect to \(dA\,dd\) by boundedness of \(H_y\). In one square, for any fixed threshold \(|u|\le C N^{-1/2}\log N\), the deviation from expectation of
\[
 \sum_{z_i\text{ in square}} w(z_i)\,[1_{d_i+u>0}-1_{d_i>0}]
\]
is bounded by \(C(N^{1/8}\log^3 N+\log^3 N)\) with high probability. Indeed each term is bounded by \(C\log N\), and the total variance is at most \(C N\delta^2 N^{-1/2}\log^3 N\). Apply Bernstein simultaneously for a mesh of thresholds with spacing \(N^{-2}\), all squares, the stated weights and their absolute values and 1, using the same polynomial probe net. The expectation here is for deterministic thresholds. For an arbitrary shift satisfying (6), bracket it within each square by mesh values at distance at most \(2\omega_N+2N^{-2}\) from one another. The extra error is bounded by the absolute-weight count between them, whose expectation costs at most \(C N\delta^2\log N(\omega_N+N^{-2})\) per square in addition to the same deviation bound. This bracketing applies to the random shift because the bounds already hold for all mesh values. Summing over \(O(N^{1/4})\) squares gives \(O(N^{3/8}\log^4 N)=O(R)\). Probe interpolation costs \(o(1)\). In the integrated main term the Taylor remainder from replacing \(H(h-vT+\Delta_N,z)-F\) by \(p\Delta_N\) costs at most \(C N\log N\|\Delta_N\|_\infty^2=O(\log^3 N)\). This proves the first assertion. For the count use the same bracketing with boundaries \(\Delta_N\pm t\) for \(0\le t\le C N^{-1/2}\log N\), enlarging the fixed threshold range and moving endpoints out by one extra mesh step to cover ties. The integrated count costs at most \(C Nt\). For larger \(t\) the original §4 count and (6) suffice. This completes (7).

## 3. Refining the field estimates

With the corrected sign, the bracket in §4 of the proof becomes
\[
 a_i-\sum_{j\ne i}(2s'_j-1)G(z_i,z_j)=2\eta_i Ld_i'+O(R).              \tag{8}
\]
Indeed the correction to the continuum \(K(F-m/2)\) in the signed sum divided by \(2\eta_i L\) is
\(K_N E+K(p\Delta_N)+O(R/L)=-\Delta_N+O(R/L)\) by (5),(7). Distinct sample distances exceed \(N^{-b_*}\) with the requisite probability. Omitting a diagonal term of the truncated kernel costs only \(O(\log N)\) in the unscaled sum. These estimates hold unchanged with one label deleted, keeping the same corrected signs of the others.

Equations (15),(16) of the proof now hold with reference assignment \(s'\), distance \(d'\), and \(r_N,E_N\) replaced by \(R,R\log N\), respectively, by (7),(8) and the identical circle energy estimate. In particular the maximizing assignment differs from \(s'\) in at most \(C R\) entries. For a better phase bound use only indices with \(|d_i'|\le R\log^2 N/L\) as active. There are at most \(C R\log^2 N\) of them by (7). Outside, the maximizing assignment must agree with \(s'\). Indeed changing the reference neighbors to maximizing neighbors changes the bracket in (8) by at most \(C R\log N\), insufficient to alter the preferred channel outside. A flip of any \(k\ge1\) inactive indices from the maximum, keeping the active assignment fixed, has log cost at least \(c k R\log^2 N\). This follows by expanding at the maximum with this same bracket estimate and the circle energy bound on the quadratic error.

Fix the inactive phases arbitrarily. Factor the maximizing monomial in just the active phase variables, inverting circle orientations as necessary. The constant coefficient then has norm at least half the maximum term norm for large \(N\), since all other contributions to that coefficient involve only inactive flips and their relative norms sum to at most \(\sum_{k\ge1} N^k\exp(-c k R\log^2 N)\). Apply the proof of (17) to the active variables. Its loss is \(O(\sqrt R\log^2 N)=O(R)\) with high probability, using the bound on the number of active indices. This remains valid with one label deleted. The same proof works at physical shifts \(\pm R\) from the cut with the assignment and distances held fixed as in §7 of the proof, because the bracket then changes by only \(O(R)\).

It follows from §7 that the cumulative intensity is \(4\sum_i\eta_i s'_i+O(R)\). Equations (18),(19) hold with \(g_a\) now formed from the corrected assignment and error \(O(R\log N)\). In the one-pole argument use \(|d_j'|\le C_0 R/L\) and (8). Selection of the index still does not involve annular variables. The logarithms of the two terms of (12) are still separated as in (21), since the corrected Green sums differ from the continuum sums by \(O(\sqrt N\log^2 N)\) at a fixed probe with high probability. For this last assertion it suffices to use (6), the original count near zero, and sample-to-probe separation. Keep the *empirical* sums in the leading exponent. The same Fubini and disk argument as in §6 yields the \(L^1\) estimate with error \(O(R\log N)\) relative to
\[
 -\sum_i(s'_{i,B}-s'_{i,A})G(z,z_i).
\]
The \(L^2\) norm of this empirical potential on any fixed compact is \(O(N)\) by the uniform logarithmic integral bound, so the exceptional-area estimate still works. Applying the Laplacian gives the corresponding sum of test weights against the corrected signs to error \(O(R\log N)\).

## 4. Eliminating the corrected signs

For either observable, the corrected cumulative sum minus \(L\int \psi F\) is
\[
 Z_N(\psi 1_{r<b})+L\int\psi p\Delta_N\,dA+O(R)
\]
by (7). Write \(u=(I+Kp)^{-1}(\psi/\eta)\). Symmetry of \(K\) for the measure \(\eta\,dA\) and (5) yield
\[
 \int\psi p\Delta_N\,dA
  =\int\eta u p (I+Kp)\Delta_N\,dA
  =-\int\eta u p K_N E\,dA
  =-\int(\psi-\eta u)\,dE+O(N^{-2b_*}).
\]
For the last step use symmetry of the truncated logarithm numerator-minus-denominator kernel, exchange integrals with the finite signed measure \(E\), and untruncate on the bounded density \(up\). Now \(L\int g\,dE=Z_N(g(1_{r<b}-1/2))\). Substitution gives exactly (1),(2).

Finally the number of zeros of a cut in any fixed compact subset of \(\mathbb H\) is deterministically \(O(N^2)\), sufficient for moment convergence. One elementary bound uses the Volterra expansion of the 11 entry normalized as in §3 of the proof. For \(z=iY\), the terms have ordered pairs \(x_j<y_j\), with modulus factors \(|q(x_j) q(y_j)|e^{-2Y(y_j-x_j)}\) and all pairs disjoint in increasing order. Integrating each pair freely and dividing by the factorial of the number of pairs bounds the sum of nonconstant terms by \(\exp(\|q\|_2^2/(2Y))-1\), by the translation Cauchy–Schwarz bound on one pair. This expansion follows by iteration in the two components, since a transition to component 2 and back costs the free relative factor \(e^{2iz(y_j-x_j)}\). Take \(Y=C N\) large using (11), so \(|a(iY)|\ge1/2\). Jensen on concentric disks of radii \(2Y,3Y\) there, using (13), gives \(O(1+\ell Y)\) zeros in the smaller disk, which contains the compact. This proves the claimed polynomial bound and completes the supplement.

### Circle tests used by the numerical readout

**Corollary (proved).** Equations (7) of the main proof in its convergence sense, and (2) here with its stated remainder, also cover the following continuous compactly supported test. For \(0<r_1<r_2<\Im c\), use
\[
 \psi(z)=\min\{1,\max\{0,\log(r_2/|z-c|)/\log(r_2/r_1)\}\}
\]
with value 1 at the center. Integrating \(\log|a|\) on the outer circle in normalized angle and subtracting its inner mean, then dividing by \(\log(r_2/r_1)\), counts the zeros with exactly these weights by Jensen's formula. This identity holds also for zeros on a circle, by integrability and continuity of the logarithmic mean. Applied to \(-G\) it returns the same weight, as the image singularity is outside both disks.

For the estimates repeat the exceptional-set argument in §6 of the main proof with area on the good-point disk plus arc measure on the two fixed circles. The pointwise estimates apply on the entire compact. Each logarithmic singularity has uniformly bounded \(L^2\) norm on these curves since the arc length within distance \(r\) of any point is at most \(C r\) for small \(r\). This gives an \(O(E_N)\) bound for the integrated error for the main theorem (with a circle-dependent constant), and \(O(N^{2/5}\log N)\) in §3 here. The rest of the proof uses only boundedness of the test on the spectrum and, for the inverse on continuous functions, continuity. Finite angular quadrature is a separate numerical approximation.

## 5. Propagating fluctuations in a locally varying gas

**Corollary (proved for this launch ensemble).** Under the mesoscopic scaling in §1, take any fixed finite collection of intervals \([a,b]\), times \(\tau\) and tests \(\psi\). Measure each on the physical interval
\([LX+\ell a,LX+\ell b]\) at time \(LT+\ell\tau\), subtract its integrated continuum prediction at the corresponding time and divide by \(\sqrt\ell\). The joint limit is Gaussian. The covariance with a second such measurement \(([a',b'],\tau',\chi)\) is
\[
 \int f\,(\mathcal D\psi)(\mathcal D\chi)\,
 \left|[a-s\tau,b-s\tau]\cap [a'-s\tau',b'-s\tau']\right|\,dA ,
\]
where vertical bars denote length and all coefficients in the integrand are evaluated at the same macroscopic \((X,T,z)\). For intensity this integrates the ballistic delta-function prediction of [Charnay et al., Eq. (5)](https://arxiv.org/pdf/2601.21085v2) over two detector cells. We derive it here for a specific reflectionless preparation with locally varying macroscopic parameters. This does not give pointwise microscopic correlations or identify the experimental random wave measure with our preparation.

To prove it put \(\epsilon=\ell/L\). In (1) replace the dressing factors by their values at the base point. The omitted smooth-in-coordinate contributions to each summand are uniformly \(O(\epsilon)\) and disappear from the covariance divided by \(\epsilon\) as in §1. At fixed spectrum the remaining two jumps probe the *same* uniform coordinate \(m r\) on \([0,m]\), whose measure under \(d\nu\) is Lebesgue. The endpoints of the first jump interval are
\[
 F(X,T,z)+\epsilon f(X,T,z)(a-s\tau),\qquad
 F(X,T,z)+\epsilon f(X,T,z)(b-s\tau)
\]
up to uniform \(O(\epsilon^2)\), by (4) and Lipschitz differentiability of \(F\). The analogous formula holds for the second interval. Intersection length is Lipschitz in all four endpoints. Dividing by \(\epsilon\) gives the displayed integral in the limit, with no need to divide a Taylor error by \(m\). The fixed-number term is \(O(\epsilon^2)\) before division. The joint conclusion follows from (2) and the triangular-array argument applied to each linear combination.

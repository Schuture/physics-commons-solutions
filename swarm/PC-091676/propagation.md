# Finite bandwidth and stability through propagation

**Status: proof.** We bound the error **relative to the very same realization** of the gas. This also deals with an error that introduces a continuous spectrum or changes the global poles. In one space dimension use the full-line \(H^1\) norm, with complex field errors. All constants below are for a fixed admissible profile. The optical estimates for specified devices are separate numerical experiments.

## 1. Statements

Write \(q=q_N\) for the exact launch and flow of [the main proof](proof.md). Fix any finite \(T_*>0\) and \(P>0\). Except on an event of probability \(O(N^{-P})\), there are deterministic polynomial bounds as follows, with exponents depending on the requested probability.

1. For \(|s|,|t|\le T_* L\), the linearized evolution operator along \(q\) from \(s\) to \(t\) has norm at most \(N^C\) on \(L^2\) and on \(H^1\), as a real-linear operator.
2. For any \(k>0\), some finite \(D=D(k)\) suffices so that every initial perturbation of norm at most \(N^{-D}\) in \(H^1\) leads under focusing NLS to an error at most \(N^{-k}\) in \(H^1\) throughout these times. The statement also allows an additive forcing with \(L^1_t H^1_x\) norm at most \(N^{-D}\).
3. For any such accuracy one can use a finite list of \(O(N\log^2 N)\) complex samples at launch, each rounded to \(O(\log N)\) bits per quadrature, followed by fixed interpolation of bandwidth \(O(\log^2 N)\) in angular frequency. This is an existence bound for the signal, with ideal interpolation. A smooth time gate outside a sufficiently large \(O(N)\) interval is possible at the cost of a comparably small error and loss of exact band limitation.
4. In conjunction with [readout.md](readout.md), arbitrarily accurate inverse-power errors in the smooth or two-circle spectral sums and integrated intensity are attainable in probability for any prescribed growing cell in this time range. The readout compares with the exact realization. Statistical and finite-window errors relative to the target remain.

The exponents in these bounds are sufficient and may be very large. A fixed-percent tolerance independent of \(N\) does not follow. The argument works despite the exponentially small derivative of a large Blaschke product at a typical zero. The discrete part of the linear response contains a compensating factor on *both* sides of the propagator.

The ingredients are elementary dressing identities, a squared-eigenfunction expansion proved below, and a high-probability bound on a normalized dressing matrix. For context, [Kaup](https://doi.org/10.1016/0022-247X(76)90201-8) treats closure of squared Zakharov–Shabat eigenstates. [Koch and Tataru, Theorem 1.6](https://arxiv.org/pdf/2008.13352#page=11) prove stability relative to a nearby multisoliton, uniform over pole configurations in a compact for fixed \(N\), even allowing multiplicity. Here we use a random simple spectrum and quantify dependence on growing \(N\) over times of order \(N\).

## 2. Uniform control by choosing channels

Use the notation of (8)–(11) in [proof.md](proof.md) and (L6)–(L9) in [local-law.md](local-law.md). We will only use the finite identities and estimates there, including the elementary quotient factorization in its §6. In this proof “polynomial” means bounded above by \(C_1 N^{C_2}\) for fixed finite constants. These constants may increase a finite number of times.

With the stated probability, mutual pole distances are at least \(N^{-b}\), for some fixed \(b>1\), and \(\max_j\sum_{i\ne j}G(z_j,z_i)\le C N\), by the area and exponential moment estimates in the main proof. For \(|x|\ge C_* N\) and all times under consideration, choose all signs equal to \(\operatorname{sgn}(x)\). Since \(Y_j\) and the velocities are bounded, (L7) then gives \(d_j\ge c|x|\) by taking \(C_*\) large. All denominators of (L3) are bounded below, so (L3),(L8) give uniform exponential tails there for \(q\) and \(q_x\). For instance the forcing and matrix norms are exponentially small even after summing \(N^2\) terms, and the same holds for their first derivatives.

On the remaining rectangle of space-time use a grid of spacing at most 1 in both directions. At each grid point use the maximizing signs (L7). Retain the signs throughout its grid cell. In (L7), \(d_i\) now changes by at most a fixed constant, since the slopes of the raw log ratios are uniformly bounded. Call the labels with grid-point \(d_i\le R=C_0\log N\) active. At every grid point, with the stated probability, simultaneously
\[
 \#\{\text{active}\}\le C R,\qquad
 \max_{j\ \mathrm{active}}\sum_{i\ne j\ \mathrm{active}}G(z_j,z_i)\le C R .
                                                                    \tag{T1}
\]
To see this, expand the exponential of the sum over active points as a product of \(1+1_{d_i\le R}(e^{G}-1)\) and apply the factorial bound (L9), distinguishing the active probe \(j\) and summing over it. The bound is \(CR\exp(CR)\), since \(e^G\) is uniformly integrable in planar area for probes in the compact. Use exponential Markov, also with constant weights for the count, and the \(O(N^2)\) grid size. We can take \(C_0\) and then \(C\) in (T1) sufficiently large.

Let \(\rho=N^{-b-3}\). At every space-time point the indicated signs give a normalized dressing matrix
\[
 E(z)=D(z)\operatorname{diag}(1/B_+(z),1/B_-(z))
\]
of polynomial norm throughout the upper half-plane at distance at least \(\rho\) from all the \(z_i\). Indeed retain just the inactive labels in (L3) with unchanged marks. Its operator has norm bounded by \(C N^{1+b}e^{-R}\) and its forcing by \(C\sqrt N e^{-R/2}\) by the separation bound. Formula (L8) costs at most polynomial factors including \(1/\rho\), so this tail matrix is uniformly within \(1/2\) of identity for large \(C_0\). The quotient by it costs at most \(\exp(\sum_{\rm active}G(z,z_i))\) since after multiplication by the active Blaschke product it is contractive, by the factorization in §6 of the local proof. This sum is \(O(\log N)\). On a fixed large compact take the nearest active point \(z_j\) if one exists. Its own term is \(O(\log N)\), and for each other active point \(|z-z_i|\ge |z_j-z_i|/2\), so (T1) applies at an additive cost bounded per term. Outside the compact use the count. Far out in space the same matrix estimate uses only the exponentially small tail with all labels of one sign.

A related estimate gives high spatial derivatives. On the spectral circle \(|z|=C_3\log N\) the tail is uniformly bounded by (L8), including in the lower half-plane. The quotient factors from the local proof and the scalar inverses have norms at most \(1+C_4/|z|\), hence their product is bounded by a constant by (T1). All finite poles are interior to that circle. Writing \(E=I+\sum_{j\ge1}E_j z^{-j}\) near infinity, Cauchy estimates therefore give \(\|E_j\|\le H^j\) for \(H=C_5\log N\). For \(|x|\ge C_*N\) the coefficients gain a factor \(e^{-c|x|}\) by the tail calculation with no removed labels. Use
\[
 \partial_x E_j=R_q E_j-i[\sigma_3,E_{j+1}],\qquad R_q=i[\sigma_3,E_1]
\]
from §6 of the local proof, differentiating with the signs fixed. Inductively
\[
        \|\partial_x^m E_j\|\le 4^m m! H^{m+j}\qquad (j\ge1).
\]
In the induction the product term costs \(2(m+1)4^m m!\) and the commutator term \(2\cdot4^m m!\) after removing the common power of \(H\). The tail gain persists. At an edge between grid cells, take either representation for calculating derivatives. Thus, for every integer \(m\ge0\) on one and the same event,
\[
 \|\partial_x^m q(\cdot,t)\|_2 \le C\sqrt N\,4^m m! H^{m+1},\qquad
 \|q(\cdot,t)\|_\infty\le 2H .                                       \tag{T2}
\]

## 3. A fundamental basis at each pole

Put \(\sigma=\sigma_3\), \(R_q=\left(\begin{smallmatrix}0&q\\-\bar q&0\end{smallmatrix}\right)\). The fundamental matrix
\[
 \Psi(z)=D(z)e^{-i(zx+2z^2t)\sigma},\qquad
 U(z)=-iz\sigma+R_q,\quad V(z)=2zU(z)+i\sigma(R_{q,x}-R_q^2)
\]
solves both Lax equations from the main proof and has determinant \(B\). Its kernel at \(z_j\) is spanned by \(e_1+b_j e_2\), independent of \(x,t\). Define
\[
 a_j=\Psi(z_j)e_1=-b_j\Psi(z_j)e_2,\quad
 l_j=\partial_z\Psi(z_j)(e_1+b_j e_2),\quad H_j=(a_j,l_j).
\]
Both columns solve both equations at \(z_j\). In differentiating the second column the inhomogeneous terms vanish by the kernel equation. Differentiating the determinant of \((\Psi(z)e_1,\Psi(z)(e_1+b_j e_2))\) gives \(\det H_j=b_j B'(z_j)\ne0\).

For \(E_{ab}^0=e_a e_b^t\) the two matrices we need are
\[
 P_j=H_j E_{12}^0 H_j^{-1},\qquad Q_j=H_j E_{22}^0 H_j^{-1}.
\]
We show
\[
 \sup_{j,t}\left(\|[\sigma,P_j]\|_{H^1}+
                    \|[\sigma,Q_j]\|_{H^1}\right)\le N^C .             \tag{T3}
\]
Use the pointwise choice of signs from §2. Write \(g_a^{(j)}\) for the sum of \(G(z_j,z_i)\) over other labels in channel \(a\) and define
\[
 U_j^0=e^{\eta_j(x+4\xi_jt)-g_1^{(j)}},\qquad
 V_j^0=|b_j|e^{-\eta_j(x+4\xi_jt)-g_2^{(j)}}.
\]
Their product is \(2\eta_j|\det H_j|\). In the disk \(|z-z_j|\le\rho\), the columns of \(D\) have norm at most a polynomial times \(e^{-g_a^{(j)}}\). This follows first on the circle from the bound for \(E\), since the logarithms of the other Blaschke moduli vary in total by \(O(N N^b \rho)\), and the own factor has modulus at most 1. Use the maximum principle inside. By Cauchy estimates the same bounds with an extra \(1/\rho\) apply to the derivatives at the center. Thus
\[
 |a_j|\le N^C\min(U_j^0,V_j^0),\qquad
 |l_j|\le N^C(1+|x|)\max(U_j^0,V_j^0).
\]
In particular \(P_j\), with two copies of \(a_j\) over the determinant up to signs and transposition, has polynomial norm. The norm of \(Q_j\), with one copy of each column over the determinant, is at most \(N^C(1+|x|)\). This is the cancellation required at closely spaced eigenvalues, without a lower bound on \(|B'(z_j)|\) itself.

For either matrix \(A\), \(A_x=[U(z_j),A]\). The 12 entry solves
\((\partial_x+2iz_j)A_{12}=[R_q,A]_{12}\), so integrate from \(+\infty\) using the polynomial growth bound. The resulting one-sided kernel has modulus \(e^{-2\eta_j|x-y|}\). For the 21 entry integrate from \(-\infty\). The forcing has polynomial \(L^2\) norm by (T2), the large-space tails and the preceding pointwise estimates. Young's inequality and the equations themselves thus give (T3). This argument also gives polynomial bounds for any fixed finite number of spatial derivatives, using the matrix equation and the tail estimates.

## 4. Linear response, including the continuous spectrum

For clarity we derive the expansion, including the normalization of its discrete terms. Work first with a smooth compactly supported off-diagonal matrix \(F=R_{\delta q}\) at time \(s\). Set
\[
 W(y,z)=\Psi(y,s,z)^{-1} F(y)\Psi(y,s,z),\qquad
 W_0(z)=\int_{\mathbb R}W(y,z)\,dy.
\]
For real \(u\), \(W_0\) is traceless anti-Hermitian, since \(\Psi\) is unitary there. For \(\Im z>0\), at time \(s\) put
\[
 J^+(x,z)=\Psi(x,s,z)
 \left(\int_{-\infty}^x W(y,z) E_{11}^0\,dy
       -\int_x^\infty W(y,z) E_{22}^0\,dy\right)\Psi(x,s,z)^{-1}.       \tag{T4}
\]
Define \(J^-\) for \(\Im z<0\) by interchanging the two projectors. The jump on the real line is \(\Psi W_0\sigma\Psi^{-1}\). Also \(J^-(x,z)=\mathcal C(J^+(x,\bar z))\) where
\(\mathcal C(M)=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\bar M
\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
Indeed conjugate the real-axis formula, using unitarity, tracelessness for \(W\), and the exchange of projectors. The identities continue as meromorphic functions since \(F\) has compact support.

In the upper half-plane \(J^+\) has at most simple poles at \(z_j\). To see this, the factor \(\Psi(x,s,z)\Psi(y,s,z)^{-1}\) is the entire fundamental propagator on \([y,x]\) by the differential equation. The two columns to the left of the final inverse in (T4) are therefore analytic upstairs. At \(z_j\), their sum with coefficients \(1,b_j\) is
\[
       \int_{\mathbb R}H_j(x,s)H_j(y,s)^{-1} F(y)a_j(y,s)\,dy ,
\]
using the kernel relation and the fact that \(H_j\) is a fundamental basis at that point. The residue of \(\Psi(x,s,z)^{-1}\) is
\((e_1+b_j e_2)e_2^t H_j(x,s)^{-1}\). This follows by using \(e_1,e_1+b_j e_2\) as input basis and factoring \(z-z_j\) from the second output column. Thus, defining
\[
 c_{j,r}=\int_{\mathbb R}
    (H_j(y,s)^{-1}F(y)H_j(y,s))_{r1}\,dy,\qquad
 A_j(x,t)=c_{j,1}P_j(x,t)+c_{j,2}Q_j(x,t),                              \tag{T5}
\]
we have \(\operatorname{Res}_{z_j}J^+(x,z)=A_j(x,s)\). The two scalar integrands are respectively \(\operatorname{tr}((I-Q_j)F)\) and \(\operatorname{tr}(P_j F)\). Since \(F\) is off-diagonal, (T3) gives \(|c_{j,r}|\le N^C\|F\|_2\) by Cauchy–Schwarz. This controls the input projections with the same normalization as the output modes.

At large \(|z|\) in the closed upper half-plane,
\[
 i[\sigma,J^+(x,z)]= F(x)/z+O(|z|^{-2}).
\]
Here the expansion is for fixed finite \(N,x,s\). For detail, pull the exponentials of \(\Psi\) through (T4), leaving \(D(x)\) and \(D(x)^{-1}\) outside. The middle integrands use \(D(y)^{-1}F(y)D(y)=F(y)+O(1/z)\), also with two \(y\) derivatives by rationality and smoothness on the compact support. The diagonal integrals are \(O(1/z)\). The 21 integral has the factor \(e^{2iz(x-y)}\) for \(y\le x\). The 12 integral has the factor \(-e^{2iz(y-x)}\) for \(y\ge x\). Two integrations by parts give \(-F_{21}(x)/(2iz)\) and \(F_{12}(x)/(2iz)\) as leading terms, respectively. Outer multiplication by \(D=I+O(1/z)\) and its inverse only changes these by \(O(1/z^2)\). Symmetry gives the same expansion downstairs.

Integrate \(i[\sigma,J^\pm]\) on upper and lower semicircles and the intervening real segment, taking the segment left to right both times. Subtract the lower identity from the upper. The two arc contributions to this difference sum to \(2\pi i F\) in the limit. The diagonal part of \(W_0\) times \(\sigma\) is scalar, hence drops out. We obtain the following representation at \(t=s\), where \(F_t\) denotes the propagated perturbation and \(F_s=F\),
\[
 \begin{split}
 F_t(x)={}& i\sum_j[\sigma,A_j(x,t)+\mathcal C(A_j(x,t))]\\
 &-\frac1{2\pi}\int_{\mathbb R}
   [\sigma,\Psi(x,t,u)(W_0(u))_{\rm off}\sigma\Psi(x,t,u)^{-1}]\,du .
 \end{split}                                                          \tag{T6}
\]
The real integrand is rapidly decreasing for the specified smooth compact \(F\). Indeed integrate by parts in \(y\) in the off-diagonals of \(W_0\), whose phases have slopes \(\pm 2u\). On the support, arbitrary fixed \(y\) derivatives of \(D^{\pm1}\) are bounded uniformly for real \(u\) at each finite \(N\).

To verify (T6) for other times, if \(A_x=[U(z),A]\) and \(A_t=[V(z),A]\) at a fixed \(z\), then \(i[\sigma,A]\) solves the complexified linearized equation. In fact the infinitesimal gauge \(A/(\lambda-z)\) at variable spectral parameter \(\lambda\) changes \(U(\lambda),V(\lambda)\) by
\[
 \delta U=i[\sigma,A]=\delta R,\qquad
 \delta V=2\lambda\delta R-2A_x .
\]
This follows from \(J_x-[U(\lambda),J]\) and its time counterpart. By the off-diagonal and diagonal parts of the equation for \(A_x\),
\(-2A_x=i\sigma(\delta R_x-R_q\delta R-\delta R R_q)\).
Thus the two changes have the required form, and differentiating the zero-curvature equation under the gauge gives precisely the linearized equation. Every discrete term satisfies the commutator equations at \(z_j\) or \(\bar z_j\). So does the integrand at \(u\), with the overall constant absorbed by linearity. The conjugate terms and real integral preserve focusing symmetry. Differentiation on compact sets is justified by the stated decay. The bounds below also give the \(H^1\) solution, unique by the free Schrödinger Duhamel equation with smooth bounded coefficients and bounded first derivatives on the finite time interval.

### Continuous integral bound

We give the operator estimate to avoid assuming a uniform distorted Fourier theorem. Entries of \(D,D^{-1}\), products of a fixed number of them, and the same symbols with one \(x\) derivative, have the following form uniformly for real \(u\) and every \(x,t\),
\[
 h(x,u)=h_0(x)+h_1(x)\frac{u}{1+u^2}+h_2(x,u),\quad
 |h_0|+|h_1|+(1+u^2)(|h_2|+|\partial_u^2 h_2|)\le N^C.                 \tag{T7}
\]
For \(|u|\le C_6 N\) this follows with polynomial constants from the product of \(N\) unitary one-step factors in (10). Differentiating at most twice in \(u\) differentiates at most two factors at a time, with bounded derivatives by the height gap. For an \(x\) derivative use \(D_x=R_qD-iu[\sigma,D]\) and the inverse identity. At complex \(|z|\ge C_6 N/2\) the factors and inverses have norm at most \(1+C_7/|z|\), so the products are bounded for large \(C_6\). The \(x\) derivative is polynomially bounded on the circle by the same equation, and analytic at infinity by the Laurent expansion. Cauchy estimates then give the expansion through \(1/z\) with remainder bounded by a polynomial times \(|z|^{-2}\) for \(|z|\ge C_6 N\), with the corresponding derivative bounds by the series. Replacing \(1/u\) by \(u/(1+u^2)\) gives (T7).

The operators
\[
     f\longmapsto\int_{\mathbb R} e^{\pm 2iux}h(x,u)f(u)\,du
\]
and their adjoints have polynomial \(L^2\) norm. The first two terms use Plancherel and bounded multipliers. For the remainder first change the input to physical coordinates by the ordinary Fourier transform. The resulting kernel is bounded by \(C N^C/(1+|x-y|^2)\), by the integrals of \(|h_2|\) and \(|\partial_u^2 h_2|\) in (T7). Young's inequality gives the claim. The extra factors \(e^{\pm4iu^2t}\) are unitary input multipliers.

The analysis map \(F\mapsto(W_0)_{\rm off}\) and the synthesis integral in (T6) use exactly these operators and adjoints. For \(H^1\), estimate \(u(W_0)_{\rm off}\) by integration by parts in \(y\) once, using (T7) also for the differentiated symbols, and differentiate the output once, using the same bound and this additional input weight. This gives a polynomial \(H^1\) norm. For smooth compact inputs the integral is continuous in \(H^1\) in time, for example by the same argument with time differentiation using \(D_t=V D+2iu^2D\sigma\) and additional frequency weights. These weights are available from rapid decay. The discrete term has the asserted continuity by its ODEs and the spatial tails in §3. Thus (T6) is the desired propagator. The estimates hold uniformly in \(s,t\). By density, (T3),(T5) and the integral estimates prove part 1 of the theorem.

## 5. Nonlinear perturbations

Write \(r\) for the difference of the perturbed and exact fields. The equation after removal of its linearization has a remainder bounded in \(H^1\) by
\[
             C(\|q\|_{H^1}+\|r\|_{H^1})\|r\|_{H^1}^2 ,
\]
using the one-dimensional \(H^1\) algebra inequality. For completeness local existence and continuation while the norm is bounded follow from contraction of the usual Duhamel equation in continuous \(H^1\) on short intervals. The free propagator is unitary and the cubic is Lipschitz there on bounded sets. The same integral equation gives variation of constants with the linearized propagator by substitution and uniqueness. Use the uniform bound of part 1, (T2), and the \(O(N)\) time length. Up to the first time the supremum \(m\) of \(\|r\|_{H^1}\) exceeds 1, in either time direction we have
\[
             m\le N^A(\epsilon+m^2)
\]
for a fixed finite \(A\), where \(\epsilon\) is the sum of the initial error norm and integrated forcing norm. For \(4N^{2A}\epsilon<1\) and \(2N^A\epsilon<1\), continuity bounds \(m\) by \(2N^A\epsilon\) throughout the interval. Taking \(D\) sufficiently large proves part 2.

## 6. A finite list and interpolation

We use the Fourier convention \(\widehat q(u)=\int e^{-iux}q(x)\,dx\). Set \(m=\lceil a\log N\rceil\), \(K=B\log^2 N\). For any fixed required exponent \(D_0\), take the constants \(a,B\) large enough in that order. By (T2),
\[
 \int_{|u|>K}(1+u^2)|\widehat q(u,t)|^2\,du
 \le C K^{2-2m} N\,16^m(m!)^2 H^{2m+2} \le N^{-2D_0}.
\]
Indeed \(4mH/K\) can be kept below \(1/4\). Choose any fixed smooth real even taper \(\chi\) equal to 1 on \([-1,1]\), supported in \([-2,2]\), with \(0\le\chi\le1\). Sample at spacing \(h=\pi/(3K)\) and use the interpolation
\[
     \widehat q_{\rm rec}(u)=
           h\,\chi(u/K)\sum_{|jh|\le C_* N} q(jh,0)e^{-iujh}.          \tag{T8}
\]
For an infinite exact list, the expression before tapering is the periodization of \(\widehat q\) by \(6K\), by Fourier series (the finite solitons decay exponentially with all spatial derivatives at each fixed \(N\)). The \(H^1\) error from the omitted part of the original Fourier transform obeys the bound above. For the aliases use the triangle inequality in weighted \(L^2(|u|\le2K)\). The term shifted by \(6lK\), \(l\ne0\), costs at most \(C K (4|l|K)^{-m}\|\partial_x^m q\|_2\), giving the same accuracy by summation. Truncating the list costs exponentially little by the spatial tail estimate. The interpolation operator has \(H^1\) output norm at most \(C(1+K)(h\sum_j |a_j|^2)^{1/2}\) on a sample list \(a_j\) by Parseval on a period. Therefore absolute sample errors at most \(N^{-D_0-2}\) also suffice. Use (T2) for the dynamic range. Gating the reconstructed signal by a smooth function equal to 1 on \([-C_*N,C_*N]\), zero outside a unit enlargement, with bounded derivative, preserves the approximation by the spatial \(H^1\) tails of the original field.

The accuracy \(D_0\) can thus be chosen for any fixed requirements of part 2. The construction also applies at the receiver for the exact solution. If the receiver sees the solution with the launch error, \(H^1\) control gives uniform pointwise control by Sobolev embedding. On a list of length \(O(N/h)\) this costs only another polynomial factor under (T8). On a cell of length \(\ell=O(N)\), \(L^2\) control costs at most \(\sqrt\ell\) to pass to \(L^1\). Hence choosing the exponents in reverse order, starting with [the receiver theorem](readout.md), proves part 4. This is a statement about the signal and the continuous forward-scattering map. A bit bound for its implementation is addressed separately in [synthesis.md](synthesis.md).

### Dependencies

Parts 1–3 use only finite determinant identities, elementary probability bounds for the launch, and the finite part of the local reconstruction proof. They do not use the kinetic limit, any spectral stability conjecture, or the identification of the infinite conditional Poisson process. Part 4 also uses the measurement result for growing cells.

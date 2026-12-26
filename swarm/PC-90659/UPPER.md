**Proved (written proof of the one-sided upper bound).** For the Hamiltonian of the question I obtain an upper estimate \(e_c(r_s)\le A\log r_s+C+\lambda_1 r_s\log r_s+O(r_s)\). This gives the **lower** bound by \(\lambda_1\) on the liminf of the quotient, since \(r_s\log r_s<0\). The method uses a superposition of Slater determinants, with Gaussian weights determined by the ring problem. The two identical spin sectors make the overlap a real square. I give the construction and error estimates below. The comparison integral evaluated in Sections 7–8 of [NOTES.md](NOTES.md) occurs after retaining a term quartic in the two determinant variables. In particular, estimating every quartic term separately by its absolute size before accounting for this contribution would lose the coefficient.

# U1. Reduction and plan

We use \(g=k_F^{-1}=\alpha r_s\). Scale space by \(k_F\) and energies by \(k_F^2\). The density is \(\rho_*=1/(3\pi^2)\), and the interaction is \(g/|x|\). The high-density estimates are for \(0<g<g_0\) with fixed constants. Write \(z=1+|\log g|\). The following deliberately large polynomial size allows elementary quadrature estimates,
\[
 h=g^{4096},\qquad L=2\pi/h,\qquad V=L^3,\qquad
 R=g^{-1/2},\qquad \lambda=g^{20}.
 \tag{U1}
\]
Only the trial uses a finite periodic cell. Its energy is estimated to \(O(Vg^3)\) in the scaled units. Section U10 embeds it in neutral Dirichlet cubes of arbitrarily large size at the required density, at a cost \(o(g^3)\) per particle. Everything concerning the cell is fixed when taking this box limit.

Use the momentum lattice \(h\mathbb Z^3\). Denote by \(I=\{i:|i|\le1\}\) the holes and by \(J=\{a:1<|a|\le R\}\) the unfilled orbitals. Put \(n=\#I,\ \mathcal N=2n,\ \rho_h=\mathcal N/V=\rho_*+O(h)\) by cubical approximation. The periodic one-body kinetic operator is diagonal with eigenvalues \(|p|^2/2\). Take the Fourier coefficients
\[
 v_k=\frac{4\pi g}{V|k|^2}\quad(k\ne0),\qquad v_0=0 .
\]
For each pair of opposite nonzero transfers up to \(2R\) take the two real multipliers \(\sqrt2\cos(k\cdot x),\sqrt2\sin(k\cdot x)\). Write \(U\) for such a multiplier compressed to \(\mathcal H=I\oplus J\), using the same letters for orbital sets and their spans, and \(v_U=v_k\). Its real matrix in real orthonormal bases is
\[
 U=\begin{pmatrix}H&C^*\\ C&P\end{pmatrix},\qquad
 M_U X=PX-XH.
\]
Here and below star denotes the adjoint. The second quantization \(d\Gamma\) sums over both spins. The interaction on this subspace is exactly
\[
 \tfrac12\sum_U v_U\{d\Gamma(U)^2-d\Gamma(U^2)\}.
 \tag{U2}
\]
Indeed the same-particle terms cancel, and on distinct particles the factors can be compressed separately. No multiplier with \(|k|>2R\) connects two retained momenta. In particular \(U^2\) in (U2) is the square **after** compression. The expectation of the braces in the filled sea is \(-2\operatorname{tr}H^2\), since \(\operatorname{tr}H=0\). This is the mean-zero periodic interaction. Its use to estimate the bare neutral-box energy is justified in U10.

The particle–hole matrix space used below consists of maps *from* \(I\) *to* \(J\). Its scalar product is \(\langle X,Y\rangle=\operatorname{tr}X^*Y\) in real orbitals. In the plane-wave basis real maps satisfy \(X_{-a,-i}=\overline{X_{ai}}\). Complexification splits the space by oriented transfer \(k=a-i\), with coordinates indexed by
\[
 L_k=\{i\in I:i+k\in J\}.
\]
Calculations in a single transfer block always use this complexification. Thus the trace of a real operator respecting the blocks is the sum over **all** oriented transfers. For example the real sum \(\sum_U v_U |C\rangle\langle C|\) is \(v_k\mathbf1\mathbf1^*\) on each block, with \(\mathbf1\) the vector of ones on \(L_k\). This follows by expressing the sine and cosine as the two orthogonal linear combinations of opposite shifts. We write \(\|\cdot\|_p\) for Schatten norms, \(\|\cdot\|_{\rm op}\) for the operator norm, and \(\|\cdot\|_2\) in particular for the Hilbert–Schmidt norm. The letter \(C_*\) or an implicit comparison constant is independent of \(g\). Constants indexed by a fixed moment order may depend on the order.

The proof has four main steps.

1. U2–U4 construct the state, establish concentration and remove boundary terms in Gaussian integration by parts.
2. U5–U7 isolate the ring scalar and estimate the other terms in (U2), retaining all contributions through \(V g^3|\log g|\). A cancellation for \(M_U\) is proved in U7.
3. U8–U9 identify the retained terms with the continuum integrals, including the exchange inside the ring series.
4. U10 implements the boundary conditions and takes the limits in order.

# U2. Pair matrices and lattice estimates

We may add a positive energy \(\lambda\) to every occupied orbital of \(J\) when making an upper estimate. Relative to the sea the resulting excitation gaps are
\[
 D_i=D_i^k=(|i+k|^2-|i|^2)/2+\lambda,\qquad i\in L_k .
\]
Use \(D\) also for the diagonal matrix with these entries. Call \(|k|\ge g\) active. On each nonempty active block define
\[
 S=D^{-1/2}(D^2+4v_k D^{1/2}\mathbf1\mathbf1^*D^{1/2})^{1/2}D^{-1/2},\qquad
 T=(S-I_d)(S+I_d)^{-1},
\]
where \(I_d\) denotes an identity matrix. For inactive blocks set \(S=I_d,\ T=0\). Define
\[
 A=\frac T{1-T^2}=\frac{S-S^{-1}}4,\quad
 N=\frac{T^2}{1-T^2}=\frac{S+S^{-1}-2I_d}4,\quad
 B=A-N=\frac{I_d-S^{-1}}2,\quad b=B\mathbf1 .
 \tag{U3}
\]
The notation \(N\) here denotes a matrix, and \(\mathcal N\) is the particle number. Reflection identifies the opposite blocks. These matrices are real operators on the real matrix space. The identity \(SDS=D+4v_k\mathbf1\mathbf1^*\) on active blocks gives
\[
 DT+TD=2v_k(I_d-T)\mathbf1\mathbf1^*(I_d-T).
 \tag{U4}
\]
That is the same squeeze equation as for the two-spin ring problem in [Chen, Ma and Zhao (CMZ), (13) and Section 4.1](https://arxiv.org/pdf/2612.34140), using the spin-symmetric subspace without energy bins.

## U2.1 Resolvent formulas

For an active block put
\[
 \varepsilon_k(\omega)=1+4v_k\sum_{i\in L_k}\frac{D_i}{D_i^2+\omega^2},
 \quad W_k=1-\varepsilon_k^{-1},\quad
 P_{ij}=(D_i^2+\omega^2)(D_j^2+\omega^2).
\]
In this section all frequency integrals run from 0 to \(\infty\). The identities needed are
\[
 \begin{array}{ll}
 A_{ij}=\dfrac{2v_k}{\pi}\displaystyle\int\frac{D_iD_j+\omega^2}{P_{ij}\varepsilon_k}\,d\omega ,
 & B_{ij}=\dfrac{4v_k}{\pi}\displaystyle\int\frac{D_iD_j}{P_{ij}\varepsilon_k}\,d\omega ,\\[6pt]
 N_{ij}=\dfrac{2v_k}{\pi}\displaystyle\int
               \frac{D_iD_j-\omega^2}{P_{ij}} W_k\,d\omega ,
 & b_i=\dfrac1{\pi}\displaystyle\int\frac{D_i W_k}{D_i^2+\omega^2}\,d\omega .
 \end{array} \tag{U5}
\]
Indeed for \(Q>0\), \(Q^{-1/2}=(2/\pi)\int(Q+\omega^2)^{-1}d\omega\), and \(Q^{1/2}\) is given by inserting \(Q\) in the numerator. Subtract the formulas for \(D^2\) and its rank-one perturbation. In the inverse resolvent the difference is the outer product of \((D^2+\omega^2)^{-1}D^{1/2}\mathbf1\) with itself times \(-4v_k/\varepsilon_k\), verified by multiplication. This gives \(S-I_d\) with numerator \(8v_k\omega^2/\pi\), and \(I_d-S^{-1}\) with numerator \(8v_kD_iD_j/\pi\), over \(P_{ij}\varepsilon_k\) in both cases. In particular \(S\ge I_d\), \(0\le T<I_d\). For \(N=A-B\) use that \(\int(\omega^2-D_iD_j)/P_{ij}\,d\omega=0\), by partial fractions or continuity if the gaps coincide. Summing the formula for \(B\) gives the one for \(b\).

Write \(A^0_{ij}=2v_k/(D_i+D_j)\) on active blocks. Then
\[
 0\le N\le A\le A^0,\qquad
 0\le b_i\le\tfrac12,\qquad
 A_{ij}=A^0_{ij}(1-b_i-b_j).
 \tag{U6}
\]
The first inequalities are in quadratic form order. The upper one follows by dropping \(\varepsilon_k^{-1}\) in the positive rank-at-most-two integrand of \(A\) and integrating. The bound on \(b\) uses \(0\le W_k\le1\). The entry identity follows by multiplying \(SDS=D+4v_k\mathbf1\mathbf1^*\) by \(S^{-1}\) first on one side and then on the other and adding, giving \(DA+AD=v_k(\mathbf1\mathbf1^*S^{-1}+S^{-1}\mathbf1\mathbf1^*)\).

## U2.2 Counting and traces

For all the estimates of this section write \(r=|k|\) on active blocks. We use
\[
 \begin{split}
 &\# L_k\lesssim V\min(r,1),\qquad
 \frac1V\sum_{i\in L_k}D_i^{-1}\lesssim\min(1,r^{-2}),\\
 &c(r)=\min(\sqrt g/r,g/r^2,g/r^4),\qquad
 \operatorname{tr} A_k\lesssim c(r),\quad b_i^k\lesssim\min(1,g/r^2).
 \end{split} \tag{U7}
\]
We detail the elementary Riemann estimates also used later. Replace each lattice point by its cube of side \(h\). In a bounded domain the cubes touching a sphere of bounded radius have total volume \(O(h)\), by the annular volume formula, uniformly in the center. Off these cubes the error per unit volume is at most \(2h\) times a Lipschitz bound on the function. The convention for integral approximations to \(V^{-1}\sum\) is \(d^3p/(2\pi)^3\). For the first line of (U7) the region is inside the unit ball. If needed extend \(D_i\) by replacing its gap before adding \(\lambda\) by its positive part, so these comparisons use suprema at most \(1+\lambda^{-1}\) and Lipschitz constants \(\le 2R\lambda^{-2}\). A particle cutoff at \(R\) cannot increase an upper bound on a positive sum, and for \(r\le 1\) it has no effect. These errors are \(O(g^{4000})\). In the continuum for \(r\le4\) put \(u=i\cdot k/r+r/2\) on the lune. Then \(0<u\le1+r/2\) and the section has area at most \(2\pi r u\) by subtracting the two disks. The gap is \(ru+\lambda\). This proves the first line, using \(D_i\ge r^2/4\) at \(r\ge4\). The count bound holds also for \(h\le r<g\), by the volume of the shell thickened by \(2h\). For \(r\le1\) the slice \(1/4\le u\le1/2\) has area \(2\pi r u\) (up to endpoints). It contributes at least \(c_*Vr\) lattice points by the same comparison, with \(c_*>0\), since \(r\ge g\). On that set \(D_i\asymp r\). Consequently \(\varepsilon_k\ge 1+c_*g/(r^2+\omega^2)\) after adjusting \(c_*\).

The bound on \(b_i\) follows from (U5), the first line of (U7) and \(W_k\le \min(1,\varepsilon_k-1)\). For \(r\ge\sqrt g\) bound \(\operatorname{tr}A_k\) by \(\operatorname{tr} A^0_k=v_k\sum D_i^{-1}\). For \(g\le r<\sqrt g\), the lower bound on \(\varepsilon_k\) gives
\[
 A_{ii}\lesssim v_k\left(\frac{r^2}{g D_i}+\frac1{\sqrt g}\right)
\]
by bounding \(\varepsilon_k^{-1}\lesssim r^2/g+\omega^2/(g+\omega^2)\) in (U5). Summation proves (U7). In particular
\[
 \|A\|_{\rm op}\lesssim g^{-1/2},\quad
 \operatorname{tr} A\lesssim Vg,\quad
 \operatorname{tr}N\lesssim Vg^{3/2},\quad
 \operatorname{tr}A^3\lesssim V g^{3/2} z.
 \tag{U8}
\]
Indeed \(\operatorname{tr}N_k\le\min(\operatorname{tr}A_k,(\operatorname{tr}A_k)^2)\) by (U3). Sum \(c,\min(c,c^2),c^3\) using the ball bound \(\#\{|k|\le r\}\lesssim Vr^3\) for \(r\ge h\), on dyadic shells split at \(g,\sqrt g,1\). The log in the last bound comes from \(g\le r\le\sqrt g\).

## U2.3 One-body variances

For a Gaussian matrix of covariance \(A\), let \(\sigma_p\) denote the expected squared norm of row \(p\in J\) or column \(p\in I\), computed in momentum coordinates. These are diagonal entries of the two one-body second moments, which are diagonal by translation symmetry. They are sums of \(A^k_{ii}\) with the indicated endpoint fixed. We have
\[
 \begin{split}
 \sigma_p&\lesssim g(1+|\log(\delta_p+\lambda)|^2),\qquad
       \delta_p=\big||p|^2-1\big|/2,\quad |p|\le4,\\
 \sigma_p&\lesssim g/|p|^4\quad (|p|>4),\qquad
 \sum_p\sigma_p^m\lesssim_m Vg^m\quad (m\ge1\text{ an integer}).
 \end{split} \tag{U9}
\]
For the first two assertions use \(A^k_{ii}\le v_k/D_i\). For fixed \(p\), sum or integrate over the opposite endpoint \(p'\) with \(|p-p'|\ge g\). The kernel apart from \(4\pi g/V\) is bounded by
\[
 \frac{1}{|p-p'|^2(\delta_p+\delta_{p'}+\lambda)}.
\]
For \(|p|>4\) the other endpoint is a hole, giving the second bound. For bounded \(p\) the tail \(|p'|\ge10\) is summable by fourth-power decay. On the bounded part, clamping the distance from below at \(g\) gives a Riemann comparison as above, with Lipschitz constant \(O(g^{-44})\). When \(|p|\le1/2\) the denominator in energy is bounded away from zero and the inverse square is locally integrable. Otherwise integrate in \(p'=p+r\omega\) at fixed \(r\), using \(d(\delta_{p'}\text{ with sign})/d(\widehat p\cdot\omega)=|p|r\). The angular integral of the energy denominator's reciprocal is at most \(C_*r^{-1}\log(1+C_* r/(\delta_p+\lambda))\). Integration in \(r\) up to 14 gives (U9). For the last bound, the fixed powers of the log are integrable across the sphere, also with \(\lambda\) inserted. The Riemann error there is \(O_m(h g^{-21})\) by the derivative bound \(C_m\lambda^{-1}(1+|\log\lambda|^{2m})\). For every fixed \(m\) the remaining tail is summable.

We will also project onto subsets of particle momenta \(|p|\ge s\) with \(s\ge 2\). In any such row \(\sigma_p\lesssim g/|p|^4\) since the same estimate holds down to radius 2 after enlarging the constant. Each projected column has variance at most \(C_*g/s\), by summing the bound \(C_*g/(V |p|^4)\) over the rows. If the rows are further restricted to a ball of radius \(b\in[1,C_*s]\), the column bound improves to \(C_* g b^3/s^4\). These projections need not preserve the real subspace. The asserted moment matrices for projected rows and columns remain diagonal in the momentum basis.


# U3. Two elementary probability estimates

The needed concentration constants must be independent of the dimension. We include proofs to specify the hypotheses used with a cutoff, and to make the argument independent of any assertion about a thermodynamic functional integral.

## U3.1 Poincaré and convex comparison

Let \(\mu\) be the product of a centered Gaussian density of covariance \(D_0>0\) and an even log-concave weight, normalized to total mass one. We need only compact convex support with positive density in its interior. A zero weight is allowed at or beyond the boundary. Then
\[
 {\rm Var}_{\mu} f\le\mathbb E_\mu\langle\nabla f,D_0\nabla f\rangle,
 \qquad \mathbb E_\mu\Phi\le\mathbb E_{\gamma_{D_0}}\Phi
 \tag{U10}
\]
for smooth real \(f\) in a neighborhood of the support, and smooth convex \(\Phi\) of polynomial growth with polynomially bounded derivatives. The first estimate extends to complex \(f\) by adding its real and imaginary versions. Linear changes of variable reduce to \(D_0=I_d\). If using a Gaussian on a subspace we work on its range and interpret its covariance as zero on the complement.

Here are details of a short proof. We use the elementary marginal property of log concavity. To integrate out one variable, take two slices \(a(t),b(t)\) of a log-concave function with positive integrals \(A_0,B_0\). Transport \(a/A_0\) monotonically to \(b/B_0\) by matching distribution functions, calling the map \(T_0\). The slices are positive and continuous on the interiors of their interval supports, so \(T_0'=B_0 a/(A_0 b(T_0))\) there. In the slice at the convex combination with parameter \(\theta\in(0,1)\), integrate along \(t\mapsto(1-\theta)t+\theta T_0(t)\). The integrand is at least \(a(t)^{1-\theta}b(T_0(t))^\theta\) and the Jacobian at least \((T_0')^\theta\). The resulting lower bound on the integral is \(A_0^{1-\theta}B_0^\theta\). Slices of zero integral give a trivial inequality. Iteration proves the property for the compactly supported integrations used below.

Let \(Z\) have law \(\mu\), let \(G\) be an independent standard Gaussian, and condition on \(Y_s=sZ+\sqrt{s}\,G\) at \(s>0\). Write \(f_s(y)=\mathbb E[f(Z)\mid Y_s=y]\), \(m_s(y)=\mathbb E[Z\mid Y_s=y]\). The posterior is proportional to \(e^{y\cdot Z-s|Z|^2/2}\,d\mu(Z)\), with normalizer \(F_s(y)\), and \(Y_s\) has density \(p_s=\gamma_{s I_d} F_s\). Thus \(\nabla m_s=\nabla^2\log F_s\) is the posterior covariance \(V_s\). Completing the square, \(F_s(y)e^{-|y|^2/(2(1+s))}\) is log concave by the marginal property applied to the weight times the translated Gaussian with precision \(1+s\). Hence \(0\le V_s\le I_d/(1+s)\).

For a scalar or vector \(f\), write \(Df_s\) for its Jacobian in \(y\). A differentiation gives
\[
 \frac{d}{ds}\mathbb E\phi_s(f_s(Y_s))=
 \mathbb E\left[(\partial_s\phi_s)(f_s(Y_s))+
 \tfrac12\operatorname{tr}\left((\nabla^2\phi_s)(f_s(Y_s))\, Df_s(Df_s)^*\right)\right].
 \tag{U11}
\]
In fact \(F_s,f_s F_s\) satisfy the backward heat equation, so
\(\partial_s f_s=-\Delta f_s/2-m_s\cdot\nabla f_s\), and
\(\partial_s p_s=\Delta p_s/2-\operatorname{div}(p_s m_s)\).
Integrate by parts in \(y\). The compact support of \(Z\) gives bounded posterior moments and Gaussian tails on compact subintervals of \(s>0\), justifying these operations.

For \(R_s=\mathbb E\,{\rm Var}(f(Z)\mid Y_s)\), use \(\phi(a)=a^2\). Then
\[
 -R_s'=\mathbb E|\operatorname{Cov}(f(Z),Z\mid Y_s)|^2\le R_s/(1+s)
\]
by Cauchy–Schwarz in the direction of the covariance vector. Consequently \((1+s)R_s\) increases from \({\rm Var}_\mu f\). Extend \(f\) smoothly with bounded derivatives outside a neighborhood of the support. By using \(f(Y_s/s)\) as estimator,
\[
 \limsup_{s\to\infty}(1+s)R_s
 \le\lim_{s\to\infty}(1+s)\mathbb E|f(Z)-f(Z+G/\sqrt{s})|^2
 =\mathbb E|\nabla f(Z)|^2.
\]
This proves the first inequality. For the second take \(f(Z)=Z\) and \(\phi_s(a)=\mathbb E_G\Phi(a+G/\sqrt{1+s})\). The right side of (U11) is now the expectation of one half the trace of \(\nabla^2\phi_s\) times \(V_s^2-I_d/(1+s)^2\), hence is nonpositive. At \(s=0\) the value is \(\mathbb E\Phi(G)\), by evenness. At infinity \(m_s(Y_s)\to Z\) in mean square because the estimator \(Y_s/s\) has that property. The endpoint assertions follow by dominated convergence at zero and boundedness of the posterior means at infinity. This proves (U10).

## U3.2 Matrix moments

For a Hermitian Gaussian series \(W=\sum_j g_j A_j\) with independent real standard Gaussians and fixed Hermitian \(A_j\),
\[
 \mathbb E\operatorname{tr} W^{2m}
   \le(2m-1)^m\operatorname{tr}\left(\sum_j A_j^2\right)^m
 \qquad(m=1,2,\ldots).
 \tag{U12}
\]
For \(m=1\) this is equality. Otherwise integrate by parts in each Gaussian to express the left side as a sum of expectations of
\(\operatorname{tr} A_j W^\ell A_j W^{2m-2-\ell}\) for \(0\le\ell\le2m-2\). In an eigenbasis of \(W\), bound the two eigenvalue powers in absolute value by the convex combination of their powers \(2m-2\) with weights \(\ell/(2m-2)\) and \(1-\ell/(2m-2)\). Symmetry of the squared entries of \(A_j\) bounds each trace by \(\operatorname{tr}A_j^2 W^{2m-2}\). Sum and apply trace Hölder followed by scalar Hölder to get (U12). For a rectangular real or complex Gaussian matrix \(X\), use \(W=\left(\begin{smallmatrix}0&X\\ X^*&0\end{smallmatrix}\right)\). Thus \(2\mathbb E\|X\|_{2m}^{2m}\) is bounded by \((2m-1)^m\) times the sum of the traces of the \(m\)-th powers of the two one-body variance matrices. The same bound holds for any real-linear image of a law as in (U10), using the Gaussian variance matrices, since powers \(\|\cdot\|_{2m}^{2m}\) are convex polynomials in the real coordinates.

### U3.3 A second proof of (U12)

**Computer-assisted (certified).** The theorem `MatrixMoment.gaussian_moment` in [GaussianMoment.lean](lean/GaussianMoment.lean) gives (U12) on \(\mathbb R^d\) with the common normalizing factor \(\int_{\mathbb R^d} w(x)\,dx\), \(w=\exp(-|x|^2/2)\), retained on both sides. The inputs are only the finite array of Hermitian complex matrices and \(s\in\mathbb N\), where \(m=s+1\). Here is a way to avoid the trace and scalar Hölder steps.

* Put \(V_0=\sum_j A_j^2,\ r=2s+1\). For \(l+k=2s\) and real \(a,b\),
\[
 a^l b^k+b^l a^k \le a^{2s}+b^{2s}
\]
by taking absolute values and using \((|a|^l-|b|^l)(|a|^k-|b|^k)\ge0\). In the trace with \(A_j\) twice, the two products on the left give identical sums by cyclicity after weighting by the squared entries of \(A_j\) in the \(W\) basis. The two terms on the right both give \(\operatorname{tr}(A_j^2 W^{2s})\).
* For eigenvalues \(v_i\) of \(V_0\), \(b_j\) of \(W\) and the change of orthonormal basis \(U\), sum
\[
 (s+1)r v_i b_j^{2s}\le (r v_i)^{s+1}+s b_j^{2(s+1)}
\]
against \(|U_{ij}|^2\). This bounds \((s+1)r\operatorname{tr}(V_0 W^{2s})\) by \(r^{s+1}\operatorname{tr} V_0^{s+1}+s\operatorname{tr} W^{2(s+1)}\). [TraceYoung.lean](lean/TraceYoung.lean) checks the two comparisons and their sum over the \(r\) positions of the differentiated factor for every \(A_j\).
* [NormalForm.lean](lean/NormalForm.lean) checks integrability against \(w\) for smooth functions of temperate growth, and integration by parts for each coordinate. The function to differentiate in coordinate \(x_j\) is \(\operatorname{Re}\operatorname{tr}(A_jW^{2s+1})\). Summing the Gaussian identities gives \(\int w\operatorname{tr} W^{2(s+1)}\) as the integral with all \(r\) positions just bounded. Multiplying by \(s+1\) and canceling the term with coefficient \(s\) proves (U12).

See the [build and replay](audit/moment_lean.out) and independent [quadrature checks](audit/moment.out). The rectangular case in U3.2, with \(\sum_j A_j A_j^*\) and \(\sum_j A_j^* A_j\), is also checked for arbitrary complex coefficient arrays as `MatrixMoment.rectangular` in [RectMoment.lean](lean/RectMoment.lean). The application of (U10) is a written proof.

# U4. Trial vector and its norm law

Let \(X\) be a real \(J\times I\) matrix in the real bases, with centered Gaussian law \(\gamma_T\) on the range of \(T\). Write \(\Phi(X)\) for the product over the two spin species of the exterior products of the columns
\[
 \binom{I_d}{i X/\sqrt2}.
\]
Here \(i\) in front of \(X\) is the imaginary unit. We use the unnormalized vector and its norm
\[
 \Psi_b=\int_{\|X\|_{\rm op}\le b}\Phi(X)\,d\gamma_T(X),\qquad
 Z(b)=\|\Psi_b\|^2.
\]
The parameter \(b\) in this section is a scalar cutoff. The sea component is nonzero. The trial has exactly \(n\) electrons of each spin. Translations act by real orthogonal transformations on the two orbital groups and preserve the measure and the cutoff. The filled hole determinant has translation phase one since the sum of all filled momenta is zero. The vector is therefore translation invariant.

With two copies \(X,Y\), the overlap is
\[
 f(X,Y)=\langle\Phi(Y),\Phi(X)\rangle
       =\det(I_d+Y^*X/2)^2 .
\]
On the product of the two balls of radius \(b\le g^{1/3}\) the determinant is positive. Normalize \(f\) times the two restricted Gaussian measures by \(Z(b)\), and denote this probability law by \(\mu_b\). It is invariant under simultaneous sign reversal, simultaneous translations and interchange of \(X,Y\). For trace computations put
\[
 K=(I_d+Y^*X/2)^{-1}Y^*,\qquad \ell(F)=\operatorname{tr}K F .
\]
The first and second derivatives of \(f\) in the ket variable divided by \(f\), in constant directions \(F,G\), are
\[
 \ell(F),\qquad \ell(F)\ell(G)-\tfrac12\operatorname{tr}K F K G .
 \tag{U13}
\]
On removing the factor \(\exp\langle X,Y\rangle\) from \(f\) and incorporating it into the Gaussian, the joint Gaussian covariance becomes
\[
 \mathscr C=\begin{pmatrix}A&N\\N&A\end{pmatrix},
 \qquad F_0=\log f-\langle X,Y\rangle,\qquad
 G_X=\nabla_X F_0=K^*-Y ,
 \tag{U14}
\]
and \(G_Y\) is obtained by swapping \(X,Y\). To verify the covariance, diagonalize \(T\) and invert the two-by-two precision matrices on its range. We have \(\|\mathscr C\|_{\rm op}\le2\|A\|_{\rm op}\lesssim g^{-1/2}\). Also
\[
 dK=(I_d+Y^*X/2)^{-1}(dY)^*(I_d+XY^*/2)^{-1}
                       -K(dX)K/2.
 \tag{U15}
\]
All the resolvents have operator norm at most 2 and differ from the identity by at most \(b^2\) for small \(g\). Thus \(dK-(dY)^*\) has Hilbert–Schmidt norm \(O(b^2)(\|dX\|_2+\|dY\|_2)\). The Hessian of \(F_0\) in the joint Hilbert space is \(O(b^2)=o(\sqrt g)\). Relative to the Gaussian with covariance \(2\mathscr C\), the remaining weight, including the ball indicators, is even and log concave by (U14) and the Hessian bound. This is a statement on the range and needs no lower bound on the smallest positive eigenvalue of \(T\).

By (U9)–(U12), uniformly for all such cutoffs, with expectation under \(\mu_b\),
\[
 \begin{split}
 &\mathbb E\|X\|_{2m}^{2m}+\mathbb E\|Y\|_{2m}^{2m}\lesssim_m Vg^m,\\
 &\mathbb E(\|G_X\|_2^2+\|G_Y\|_2^2+\|XKX\|_2^2)\lesssim Vg^3.
 \end{split} \tag{U16}
\]
For the second line, \(K-Y^*=-Y^*XK/2\). Apply Schatten Hölder with three factors in norm 6, then Hölder for the expectations. We use \(\|K\|_p\le2\|Y\|_p\) and the same estimate with \(Y^*\) and \(K\) restricted on the right to particle momenta. If \(\Pi\) projects onto \(|p|\ge s\ge2\), the projected bounds of U2.3 similarly yield
\[
 \mathbb E\|\Pi X\|_4^4\lesssim Vg^2/s^2.
 \tag{U17}
\]
For a further restriction to a ball of radius \(b'\in[1,C_*s]\), the right side can be replaced by \(C_* Vg^2(b')^6/s^8\). Indeed the column variance squares sum to this order, and the row variance squares are at most \(C_* Vg^2(b')^3/s^8\). The same estimates apply to \(Y\).

## U4.1 The cutoff boundary

For each fixed \(m\), Markov's inequality at \(b_*=g^{1/3}\) bounds the probability under \(\mu_{b_*}\) that either matrix has operator norm above \(b_*/2\) by \(C_m Vg^{m/3}\). The size \(V\) in (U1) grows only polynomially. Taking \(m\) arbitrarily large proves
\[
 1-Z(b_*/2)/Z(b_*)=O(g^\infty)
\]
where \(O(g^\infty)\) means bounded by every fixed positive power with its own constant. By monotonicity and the mean-value theorem we can take \(b\in[b_*/2,b_*]\) with \(Z'(b)/Z(b)=O(g^\infty)\). The differentiability for \(b>0\) follows from scaling the bounded domain on the Gaussian range. Fix this choice and write \(\mu=\mu_b,\ \Psi=\Psi_b\).

In the integrations by parts below, a boundary term in an expectation divided by \(Z(b)\) is \(O(g^\infty)\) whenever its integrand after removing \(f\) is polynomially bounded in \(1/g\). To see this, approximate the two ball indicators by linear ramps from radius \(b\) to \(b+\epsilon\). Their gradients have norm at most \(1/\epsilon\) since the operator norm is 1-Lipschitz in Hilbert–Schmidt norm. The integral with either such gradient is at most a polynomial times \(2[Z(b+\epsilon)-Z(b)]/(\epsilon Z(b))\). One may use ordinary one-dimensional integration by parts on lines for the Lipschitz ramps. Let \(\epsilon\downarrow0\). All the applications need at most one differentiated indicator at a time. The dimensions, number of terms, \(D,\ T,\ \mathscr C\), resolvents, and the norms of the matrices in the balls have polynomial bounds. The formulas below use either \(f\) times such integrands or first derivatives of \(f\) divided by \(f\) as in (U13). There is no derivative on a reciprocal of the cutoff or on a small Gaussian eigenvalue.

Two consequences will be useful. For \(W=(X,Y)\) and a real linear operator \(J_0\) on this joint space of norm bounded by a constant,
\[
 \left|\mathbb E_\mu\langle W,J_0 W\rangle-
           \operatorname{tr}(J_0\mathscr C)\right|
       \lesssim Vg^{9/4}\sqrt z+O(g^\infty).
 \tag{U18}
\]
Indeed take the symmetric part. Gaussian integration by parts against the tilted measure gives the difference, up to the boundary error, as
\(\mathbb E\langle\nabla F_0,\mathscr C J_0 W\rangle\).
Use (U16) and
\[
 \mathbb E\|\mathscr C J_0 W\|_2^2\le
  2\operatorname{tr}(\mathscr C J_0\mathscr C J_0^*\mathscr C)
  \lesssim \operatorname{tr}\mathscr C^3\lesssim Vg^{3/2}z
\]
by (U10), trace Hölder and (U8). Here the norm on the joint space is Euclidean. Secondly, for any real matrix \(C\) and smooth test \(F\) of the indicated polynomial size, integration by parts in the same law gives
\[
 \mathbb E[\langle C,X-Y\rangle F]=
 \mathbb E\left[\partial_{(BC,-BC)}F+
       \langle BC,G_X-G_Y\rangle F\right]+O(g^\infty).
 \tag{U19}
\]
The signs in this identity use \(B=A-N\).


# U5. Exact differential calculation

All derivatives in this section act on the ket \(X\). The notation \(\partial_F\) means a directional derivative with the direction frozen at the point, extended complex-linearly when appropriate. For a differential operator squared by composition, the derivatives act on its coefficients as well. Set \(x_C=\langle C,X\rangle,\ F_C=XC^*X,\ M=M_U\). Then
\[
 d\Gamma(U)\Phi=
 \left[i\sqrt2(x_C-\partial_C)+\partial_{M X}
                   -\frac{i}{\sqrt2}\partial_{F_C}\right]\Phi .
 \tag{U20}
\]
To see this, act on the graph \(\binom{I_d}{Z}\), \(Z=iX/\sqrt2\), by \(I_d+tU\). Factoring the top block on the right gives determinant derivative \(2\operatorname{tr}(H+C^*Z)\) for the two spins. The bottom graph derivative is \(C+PZ-ZH-ZC^*Z\). This proves (U20), using \(\operatorname{tr}H=0\). The physical operator commutes with differentiation of a vector-valued polynomial, justifying squaring (U20). For the kinetic energy, after subtracting the sea value and increasing the particle energies by \(\lambda\), the action is \(\partial_{DX}\Phi\).

## U5.1 The ring scalar

For active multipliers collect the square of \(D_C=i\sqrt2(x_C-\partial_C)\) less \(2\|C\|_2^2\) and combine with the kinetic term. With \(Y\) the bra and \(f\) as in U4,
\[
 (D_C^2-2\|C\|_2^2) f=
 -2x_C^2 f+4x_C\partial_C f-2\partial_C^2 f.
\]
Under the original ket measure \(\gamma_T\) each \(x_C\) integrates as \(\partial_{TC}\). In \(x_C^2 f\) first differentiate \(x_C f\), then apply the rule to \(x_C\partial_{TC}f\). Thus after both integrations the expression can be replaced by
\[
 -2\langle C,TC\rangle f-2\partial_{(I_d-T)C}^2 f .
\]
These are successive first integrations, so each boundary term is covered by U4.1, including after integrating the bra. Likewise \(\partial_{DX}f\) integrates as contraction of the Hessian with \((DT+TD)/2\). Formula (U4) cancels the Hessians exactly after weighting by \(v_U/2\) and summing. We have obtained the scalar
\[
 E_{\rm r}^{h}=-\sum_{k\ {\rm active}}v_k\langle\mathbf1,T_k\mathbf1\rangle
  =\sum_{k\ {\rm active}}\frac1{2\pi}
     \int_0^\infty[\log\varepsilon_k-(\varepsilon_k-1)]\,d\omega .
 \tag{U21}
\]
For the equality, the ratio of the determinants of \(D^2+4v_kD^{1/2}\mathbf1\mathbf1^*D^{1/2}+\omega^2 I_d\) and \(D^2+\omega^2 I_d\) is \(\varepsilon_k\). The log integral divided by \(2\pi\) is \(\tfrac12\operatorname{tr}D(S-I_d)\), by integrating \(\log((\omega^2+a^2)/(\omega^2+b^2))\) to \(\pi(a-b)\) for \(a,b>0\). To evaluate this trace, multiply the equation \(SDS-D=4v_k\mathbf1\mathbf1^*\) by \((S+I_d)^{-1}\) and take the trace. The result is
\(\operatorname{tr}D(S-I_d)=2v_k\langle\mathbf1,(I_d-T)\mathbf1\rangle\).
The linear subtraction integrates to \(v_k\#L_k\).

## U5.2 Remaining terms

The excitation energy beyond (U21) is bounded above by \(\tfrac12\sum_U v_U\mathbb E \mathcal R_U\), up to \(O(g^\infty)\), where
\[
 \begin{split}
 \mathcal R_U={}&
 \langle C,F_C\rangle+
 2(x_C-\ell(C))\ell(F_C)-\tfrac12\ell(F_C)^2\\
 &+2\ell(XH^2-CC^*X-PXH)-\ell(XC^*XC^*X)\\
 &+\operatorname{tr}K C K F_C+\tfrac14\operatorname{tr}K F_C K F_C\\
 &+\ell(M X)^2-\tfrac12\operatorname{tr}K M(X)K M(X)\\
 &+{\bf1}_{\rm inactive}
    \left[-2\ell(C)^2+\operatorname{tr}K C K C\right].
 \end{split} \tag{U22}
\]
Here \(M(X)=PX-XH\) in each occurrence. This is an equality for the increased kinetic energy, modulo the small boundary errors.

For verification, the mixed product of \(D_C\) and \(-i\partial_{F_C}/\sqrt2\), summed over both orders, is
\[
 \langle C,F_C\rangle + 2x_C\partial_{F_C}
 -2\partial^2_{C,F_C}-\partial_{CC^*X+XC^*C}.
\]
The square of the latter differential term \(-i\partial_{F_C}/\sqrt2\) is
\(-\partial^2_{F_C,F_C}/2-\partial_{XC^*XC^*X}\).
The \(M\) square contributes the Hessian in direction \(M X\) and the derivative in direction \(P^2 X-2PXH+XH^2\). All mixed terms with one \(M\) vanish by simultaneous sign symmetry. The even terms from subtracting \(d\Gamma(U^2)\) give \(-2\operatorname{tr}(H^2+C^*C)\) and the derivative in direction \(-(P^2+CC^*)X+X(H^2+C^*C)\). The sea subtraction leaves the scalar \(-2\|C\|_2^2\) already used in U5.1. For inactive \(C\), \(x_C=0\) on the support and the \(D_C^2\) term less this scalar must be included. Substitution of (U13) gives (U22). In particular the inactive last line combines with the first line to give
\[
 \langle C,F_C\rangle+\operatorname{tr}K C K C
        -2(\ell(C)+\ell(F_C)/2)^2 .
 \tag{U23}
\]
All the entries in the square are real.

## U5.3 Independent determinant check, including spin factors

**Proved, with the finite identities also computer-assisted (certified).** Here is a second derivation of the even polynomial in U5. Take multiplicity \(d=2\) for the identical spin copies used here, or \(d=1\) with block diagonal graphs as in [S3.1](SPIN.md). Write \(a=1/d,\ z_0=i\sqrt a\) in this subsection only. Thus \(K=(I_d+aY^*X)^{-1}Y^*\) where \(I_d\) continues to denote an identity of the appropriate dimension. Define
\[
 B_{z_0}=(I_d-aKX)(H+z_0 C^*X)-z_0 K(C+z_0 PX).
\]
The normalized overlap after applying \(I_d+tU\) to **each** ket orbital is \(\det(I_d+tB_{z_0})^d\). Indeed multiply the inserted overlap on the left by \((I_d+aY^*X)^{-1}=I_d-aKX\), and use the bra row \((I_d,-z_0 Y^*)\). The second derivative is the normalized matrix element of the braces of (U2), since two derivatives on the same particle give zero. For \(p_B(t)=\det(I_d+tB)^d\) the first coefficient is \(d\operatorname{tr}B\), and
\[
 p_B(t)p_B(-t)=p_{-B^2}(t^2)
 \quad\Longrightarrow\quad
 2[t^2]p_B=(d\operatorname{tr}B)^2-d\operatorname{tr}(B^2).
\]
This computation does not require bounds on derivatives of a logarithm.

Put \(L_0=K(PX-XH)\), \(W_0=C^*X-KC-aKF_C\). Then \(B_{z_0}=H+aL_0+z_0 W_0\). Sign reversal of both graphs sends \(z_0\) to \(-z_0\) in this expression. Add the sea subtraction \(d\operatorname{tr}(H^2)\) and average the two signs. The answer is
\[
 (\operatorname{tr}L_0)^2-d(\operatorname{tr}W_0)^2
 -2\operatorname{tr}(H L_0)-a\operatorname{tr}(L_0^2)
 +\operatorname{tr}(W_0^2).
\]
Expanding, separate
\[
 -d(x_C-\ell(C))^2+\operatorname{tr}(K C K C)
\]
as the ring square for an active multiplier. By (U13) this is exactly \((D_C^2-d\|C\|_2^2)f/f\), using \(D_C=i\sqrt d(x_C-\partial_C)\) and the factor \(a\) in the Hessian. The other terms are (U22) without the inactive line when \(d=2\), and (S7) without the inactive line when \(d=1\). In particular the product \(2(x_C-\ell(C))\ell(F_C)\) has the **same** coefficient for both values of \(d\). When inactive, retain the ring square at \(x_C=0\).

[Overlap.lean](lean/Overlap.lean) and [Transition.lean](lean/Transition.lean) check the two polynomial coefficients and all terms of this expansion, with an arbitrary multiplicity for which \(da=1\) and \(z_0^2=-a\). The Lean identity is for the **sum** of the two signs, twice the displayed answer. Independently [Squeeze.lean](lean/Squeeze.lean) checks the matrix algebra for (U3), (U4), the entry identity (U6) and the trace of (U21), assuming the defining inverse and squeeze relations. [ExchangeSwap.lean](lean/ExchangeSwap.lean) covers the sum identity and product bound of (U38) below for any involution preserving the unscreened weight, with any window between zero and one in the product bound. Here the permutation swaps the holes, the weight is \(v_q A^0(k)\), the window is \({\bf1}_{|k|\ge g}\), and \(b\) in the code is \(\beta(k)\). Finally [FourSectors.lean](lean/FourSectors.lean) proves the frequency algebra for (U40) including the two diagonal sums. Use \(S_{ij}=v_{i-j}, C_{ij}=v_{i+k+j}\) in that file. The choice of labels in each application, the probabilistic identities and the bounds in volume are written arguments. The script `bash submission/lean/trial.sh` runs these checks.

# U6. Keeping the exchange terms

An acceptable cost below is \(O(Vg^3)\) **after summing** the multipliers with weights \(v_U\). We give the estimates before replacing any covariance by a Gaussian value. Useful scalar bounds, by the dyadic ball estimate, are
\[
 \sum_{0<|k|\le r}v_k\lesssim gr,\qquad
 \sum_{k\ {\rm active}} v_k b_{\max}(k)\lesssim g^{3/2},\qquad
 b_{\max}(k)=\max_{i\in L_k} b_i^k
 \tag{U24}
\]
with zero for empty blocks. The second estimate follows from (U7). Also for active \(U\), \(BC\) is a sum of two weighted shifts with coefficients bounded by \(b_{\max}(k)/\sqrt2\). In particular \(\|BC\|_{\rm op}\le\sqrt2 b_{\max}(k)\).

## U6.1 Single traces

In (U23) discard the negative square for an upper bound. The extra inactive trace is bounded in expectation by \(C_*\mathbb E\|Y\|_2^2\lesssim Vg\), an acceptable cost after multiplication by the first bound in (U24) at \(r=g\).

Each of the traces
\[
 \ell(XC^*XC^*X),\quad \operatorname{tr}K C K F_C,\quad
 \operatorname{tr}K F_C K F_C,\quad \operatorname{tr}K M(X) K M(X)
 \tag{U25}
\]
costs \(O(Vg^2)\) in expectation at \(|k|\le4\). Indeed take four factors from \(X,K\) in Schatten norm 4, using operator norms bounded by a constant for the remaining factors. Use (U16) and Hölder. For \(r=|k|>4\) the range of \(C\) is in the two balls of radius 1 about \(\pm k\). The first three traces have two occurrences of \(C\) or \(C^*\), each next to a distinct restricted factor \(K\Pi\) or \(\Pi X\) with \(\Pi\) projecting onto these balls. By (U17) in its localized form the fourth moments of the norm 4 of these factors are \(O(Vg^2/r^8)\). The first three estimates thus gain \(O(r^{-4})\).

For the fourth trace \(H=0\) at \(r>4\). It suffices to prove
\[
 \big(\mathbb E\|Y^*P X\|_2^2\big)^{1/2}
 \lesssim \sqrt V\,g/r .
 \tag{U26}
\]
If both particles connected by the shift have modulus at least \(r/4\), this follows by (U17) and Schatten Hölder, with (U16) when \(r\le8\). Otherwise decompose the smaller modulus into dyadic shells \(s\le|p|<2s\) starting at \(s=1\), retaining only \(|p|<r/4\). The other momentum has modulus at least \(3r/4\) and is in a ball of radius \(2s\) about \(k\) or \(-k\). Bound the two factors in the \(L^4\) norm of their Schatten 4 norms by
\[
 C_* V^{1/4} g^{1/2} s^{-1/2},
 \qquad C_* V^{1/4}g^{1/2}s^{3/2}/r^2 ,
\]
respectively, by (U16)–(U17). Sum their products using \(\sum_{s\ {\rm dyadic},\,s\le r}s\lesssim r\). The two possible orders and the two signs of the shift cost only fixed factors. This proves (U26). Squaring gives summable decay in \(r\) with the weights \(v_k\), and hence (U25) has acceptable total cost.

The integrated linear operator
\[
 \mathcal J X=\sum_U v_U (X H^2-CC^*X-PXH)
 \tag{U27}
\]
has norm \(O(g)\) on Hilbert–Schmidt space. The terms with \(H\) vanish for \(|k|>2\), and \(\sum_U v_U CC^*\) is diagonal on particles, with entries \(\sum_{j\in I} v_{a-j}\lesssim g\). To see the bound, for \(|a|\le4\) use (U24) up to 5 and otherwise use \(|a-j|\ge |a|/2\). Therefore in the term with this operator we may replace \(\ell(\mathcal J X)\) by \(\langle Y,\mathcal J X\rangle\), at cost
\(O(g)(\mathbb E\|G_X\|_2^2\,\mathbb E\|X\|_2^2)^{1/2}=O(Vg^3)\).

## U6.2 A product of traces

For any real matrix \(Z:I\to J\),
\[
 \sum_{U\ {\rm active}}v_U
       \left(|\langle C,Z\rangle|^2+|\langle BC,Z\rangle|^2\right)
   \lesssim \|Z\|_2^2 .
 \tag{U28}
\]
Indeed in momentum coordinates the sum for \(C\) is \(\sum_k v_k|\sum_{i\in L_k}Z_{i+k,i}|^2\), restricted to active \(k\), and the one for \(BC\) has the extra weights \(b_i\) inside. Apply Cauchy–Schwarz and use \(v_k\#L_k\lesssim g/r\lesssim1\) on active blocks.

Write \(Z=XKX\), so that \(\ell(F_C)=\langle C,Z\rangle\). By (U28) and (U16) the term \(\ell(F_C)^2\) for active \(C\) and the replacement of \(x_C-\ell(C)\) by \(\langle C,X-Y\rangle\) multiplying \(\ell(F_C)\) have acceptable costs. Apply (U19) to this remaining product. Its term containing the tilt gradient is again acceptable by (U28) with \(BC\) and \(C\), and (U16). For the derivative let \(E=BC,\ K_L=(I_d+Y^*X/2)^{-1},\ K_R=(I_d+XY^*/2)^{-1}\). By (U15),
\[
 \partial_{(E,-E)} Z
   = E K X+ X K E-X K_L E^* K_R X-\tfrac12 X K E K X .
\]
In the scalar product with \(C\), replace it by
\[
 E Y^* X+ X Y^* E-X E^* X . \tag{U29}
\]
Indeed \(K-Y^*=-Y^*XK/2,\ K_L-I_d=-Y^*XK_L/2,\ K_R-I_d=-XY^*K_R/2\). Each omitted trace contains at least four factors \(X,Y^*,K\), and one \(E\). It costs \(O(Vg^2 b_{\max}(k))\) by (U16), hence is acceptable by (U24).

## U6.3 Gaussian evaluation of the remaining quadratic terms

Use \(\mathbb E_0\) to denote expectation for the centered Gaussian (U14) of covariance \(\mathscr C\), without the tilt or cutoff. After U6.1–U6.2, all remaining terms except \(\ell(M X)^2\) are quadratic. We can replace their expectations by \(\mathbb E_0\) using (U18). Indeed after weighting, each of their quadratic form norms is \(O(g)\). This holds for (U27), and for (U29) by (U24) and the operator-norm bound on \(E\). For the first term of (U22) it follows from
\[
 \sum_U v_U\langle C,XC^* X\rangle
   =\sum_{\substack{i,j\in I,\ a,b\in J\\a+b=i+j}} v_{a-j} X_{ai} X_{bj}.
 \tag{U30}
\]
To check the indices, in momentum coordinates the two conjugate entries of \(C\) force \(a-j=-(b-i)\) after summing the sine and cosine. The sum of absolute coefficients for fixed \((a,i)\) is at most \(\sum_{j\in I}v_{a-j}\lesssim g\), and the other sum has the same bound. Use \(2|xy|\le |x|^2+|y|^2\). Thus (U18) costs \(O(Vg^{13/4}\sqrt z)=O(Vg^3)\). For the first two terms in (U29) the Gaussian average has absolute value bounded by \(C_* b_{\max}(k)\operatorname{tr} N\), since the covariance between \(X,Y\) is \(N\ge0\). Their total cost is \(O(Vg^3)\) by (U24) and (U8).

With the factor \(1/2\) for \(v_U\) in (U2) included, the three scalar terms we have kept beyond (U21) are
\[
 \begin{split}
 Q_1&=\tfrac12\sum_U v_U\mathbb E_0\langle C,XC^*X\rangle,\\
 Q_2&=\mathbb E_0\langle Y,\mathcal J X\rangle,\\
 Q_3&=-\sum_{U\ {\rm active}}v_U\mathbb E_0\langle C,X(BC)^*X\rangle .
 \end{split} \tag{U31}
\]
In particular \(Q_3\) is retained from a term of degree at least four in the original trace expansion.


# U7. Momentum shifts of particles and holes

We prove
\[
 \sum_U v_U\mathbb E_\mu \ell(M_U X)^2\lesssim Vg^3 .
 \tag{U32}
\]
A bound by the two shifts separately inside every block would allow an extra logarithm.

First consider \(\operatorname{tr}(K-Y^*)M_U X\). Its mean is zero, as is that of \(\operatorname{tr}Y^* M_U X\). Indeed these expressions are linear in a nonconstant Fourier multiplier. On translating both \(X,Y\) simultaneously their expectations are unchanged and \(U\) translates, with average zero. The squared Hilbert norm of the gradient of the first expression has expectation \(O(Vg^3)\). To check this, when differentiating \(M_U X\) use \(\|M_U\|\le 2\sqrt2\) and (U16). In \(dK-(dY)^*\) from (U15) the first part expands as
\[
 (K_L-I_d)(dY)^* K_R + (dY)^*(K_R-I_d).
\]
Each term in the derivative of the trace now has, besides the increment, three factors from \(X,Y^*,K\), allowing also \(M_U X\) as one such factor. Cauchy–Schwarz against the increment and Schatten Hölder on the three factors in norm 6 give the asserted bound by (U16). Apply (U10) with covariance \(2\mathscr C\) and use \(\|\mathscr C\|_{\rm op}\lesssim g^{-1/2}\). The contribution of its square is \(O(Vg^{5/2})\) per multiplier, hence \(O(Vg^3)\) after summation using \(\sum v_U\lesssim gR=\sqrt g\).

For the second expression (U10) and \(0\le\mathscr C\le 2\operatorname{diag}(A,A)\) give
\[
 \mathbb E|\operatorname{tr}Y^*M_U X|^2
   \lesssim \operatorname{tr}(A M_U^* A M_U).
\]
Indeed the two gradient components are \(M_U^*Y,M_U X\), and the marginal second moments are bounded by \(2A\). Thus the square of their sum with the previous expression is controlled by twice the sum of squares. In the complexified transfer representation, adding the cosine and sine traces gives the sum for the two oriented shifts \(q,-q\). For output \(l=k+q\), the map between the \(k,l\) blocks is
\[
 (M_{l k}f)(i)={\bf1}_{L_l}(i)[f(i)-f(i+q)]
 \tag{U33}
\]
with \(f\) extended by zero off \(L_k\). This follows from the \(PX-XH\) entries. For \(k,l\) active put
\[
 J_{lk}=\operatorname{tr}(A_k M_{lk}^* A_l M_{lk}).
\]
All other blocks give zero. Since \(\|M_{lk}\|\le2\), (U7) gives
\[
 J_{lk}\lesssim c'(|k|)c'(|l|),\qquad
 c'(u)=g\min(u^{-2},u^{-4}).
 \tag{U34}
\]

## U7.1 Gain at comparable small transfers

Write \(r=\max(|k|,|l|)\), \(m=\min(|k|,|l|)\). If \(r\le 1/16,\ m\ge r^{3/2}\), we claim
\[
 J_{lk}\lesssim \frac{g^2}{|k|^2|l|^2}\,r^{1/4}.
 \tag{U35}
\]
By positivity of each block and (U6), increase each \(A\) to \(A^0\) inside the trace. This is allowed with the other matrix fixed, regardless of the signs of \(M_{lk}\). Use
\[
 A^0_k=2v_k\int_0^\infty |F_k(t)\rangle\langle F_k(t)|\,dt,\qquad
 F_k(t,i)={\bf1}_{L_k}(i)e^{-t D_i^k}.
\]
Truncate \(t\) at \(T_*=r^{-1/4}\) divided by \(|k|\), and similarly the other parameter \(s\) at \(T_*/|l|\). The discarded matrix trace in the \(k\) block is at most \(C_* g |k|^{-2}/T_*\). In fact it is \(v_k\sum D_i^{-1}\exp(-2T_* D_i/|k|)\). The slice estimate of U2.2 bounds the normalized sum by \(C_*\int_0^2 e^{-2T_*u}\,du\) up to the cube error. In this application the Lipschitz bound on the lune is \(O(g^{-44})\) by \(D_i\ge\lambda\), \(T_*\le g^{-1/4}\), \(|k|\ge g\), and the boundary contribution has the same allowance. The errors in the trace product from the two tails are therefore within (U35).

The remaining trace is
\[
 4v_k v_l\int_0^{T_*/|k|}\!\!dt\int_0^{T_*/|l|}\!\!ds
 \left|\sum_i F_l(s,i)\,[F_k(t,i)-F_k(t,i+q)]\right|^2 .
\]
The crucial bound for the sum in absolute value is \(C_* V r^2(1+T_*)\). Divide by \(V\) and pass to an integral as in U2.2. The sets are intersections of finitely many translated unit balls and their complements, since the outer cutoff is irrelevant at these transfers. On each piece the Lipschitz bound is \(O(1+T_*)\), because \(t|k|,s|l|\le T_*\). The cube error is \(O(h(1+T_*))\).

Write \(i=(1-\delta)n_0\) in the integral, with \(|n_0|=1\). Only \(0\le\delta\le r\) is relevant, by \(i\in L_l\). A unit-ball condition \(|i+w|\le1\), \(|w|\le2r\), in this layer is \(\delta\ge e(w)\), where
\[
 e(w)=1+n_0\cdot w-\sqrt{1-|w|^2+(n_0\cdot w)^2}
       = n_0\cdot w+O(r^2).
\]
The other root of the quadratic lies outside the layer. Put \(a=n_0\cdot k,\ b=n_0\cdot l\). To \(O(r^2)\) in the measure of the symmetric difference on the ray, the two intersections in the sum are
\[
 [0,b]\cap[0,a],\qquad [0,b]\cap[b-a,b],
\]
where an interval with reversed endpoints is empty. In the second case \(i+q+k=i+l\) and \(n_0\cdot q=b-a\). Both lengths are \(\max(0,\min(a,b))\). On the common part of each set with its own approximation the exponential factors can be replaced by
\(\exp[-s(b+\lambda)-t(a+\lambda)]\)
with error \(O(T_* r)\). The two \(k\) gaps before adding the floor differ from \(a\) by at most \(C_* |k|r\), and likewise for \(l\). All the relevant exponential arguments are nonpositive. The radial Jacobian differs from one by \(O(r)\). The endpoint errors cost \(O(r^2)\) by boundedness of the integrands, and the two constant integrals cancel. Integration in \(n_0\) proves the crucial sum bound.

It follows that the retained double integral including the prefactors is at most
\[
 C_*\frac{g^2}{|k|^2 |l|^2}
       \frac{r^4(1+T_*)^2T_*^2}{|k||l|}
 \lesssim \frac{g^2}{|k|^2|l|^2}r^{1/2}.
\]
Together with the tails this proves (U35).

### Independent check of the cancellation on a ray

**Computer-assisted (certified).** [RayGeometry.lean](lean/RayGeometry.lean) and [RayCancel.lean](lean/RayCancel.lean) prove a version without computing any roots of quadratics. In this paragraph \(x\) is inward radial distance on a fixed unit ray \(n_0\). Set
\[
 d(v)=\tfrac12(\|(1-x)n_0+v\|^2-1),\qquad
 B(v)=\{0<x\le r,\ d(l)>0,\ d(v)\le0,\ d(v+k)>0\}.
\]
Define
\[
 H(v,x)={\bf1}_{B(v)}(1-x)^2
   \exp[-t(d(v+k)-d(v)+\lambda)-s(d(l)-d(0)+\lambda)].
\]
Then `Jellium.Ray.shift_cancellation` gives
\[
 \left|\int_\mathbb R[H(0,x)-H(l-k,x)]dx\right|
       \le64(1+T_*)r^2
\]
for \(\|k\|,\|l\|\le r\le1\), nonnegative \(s,t,\lambda\), and \(t\|k\|,s\|l\|\le T_*\). Here `leftWeight` is \(H\), and `δ` in the code is the gap floor \(\lambda\). The integrand in the continuum ray calculation vanishes outside the layer, with endpoint values immaterial. We use this result for \(r\le1/16\).

In fact \(d(w)=n_0\cdot w-x+\|w-xn_0\|^2/2\). For \(w=l,v,v+k\) the last term is at most \(5r^2\) in the layer for the two choices of \(v\). Hence the indicators agree with those on the intervals
\[
 \big(\max(0,n_0\cdot v),\ \min(n_0\cdot l,n_0\cdot(v+k))\big]
\]
off three strips of length \(10r^2\). The linearized exponents coincide, and the interval lengths agree by `flat_cancel`. The cost on the strips in each replacement is at most their length, as the two weights there are in \([0,1]\). Elsewhere the pointwise error is at most \((2+8T_*)r\) on the layer by the difference-of-squares formula, using that the exponential is 1-Lipschitz on nonpositive arguments. The [kernel replay](audit/ray_lean.out) covers these statements in any real inner product space. [ray.py](audit/ray.py) tests this estimate. Angular integration, the lattice approximation and the Laplace tails in (U35) are written arguments.

## U7.2 Summation

We need \(\sum_{k,l:k\ne l}v_{l-k}J_{lk}\lesssim Vg^3\). At \(r\le1\), for each dyadic shell of the larger radius \(r\asymp d\), the sum using just (U34) is \(O(Vg^3)\). Indeed if \(m\ge d/4\) and \(d/2<r\le d\), sum first the inverse square in \(l-k\) up to \(2d\), which gives at most \(C_*V d\), and then use the count \(C_* Vd^3\) and the factor \(C_* d^{-4}\). For \(m<d/4\), \(|l-k|\gtrsim d\) and the sum of \(1/m^2\) over the smaller vector up to radius \(D'\le d/4\) is bounded by \(C_* V D'\). This gives \(O(Vg^3 D'/d)\). Thus in the small shells the part \(m<r^{3/2}\) gains \(O(d^{1/2})\), and the rest gains \(O(d^{1/4})\) by (U35). At \(r\ge1\) the same bound with inverse squares gains \(O(d^{-2})\) from the larger vector by (U34). All dyadic sums now converge uniformly, including when a summation set is empty. This proves (U32).


# U8. Exchange algebra and the first-order insertion

At this point, for the periodic expectation \(E_h\) in the trial and the corresponding sea value \(E_{{\rm FS},h}\), we have
\[
 E_h-E_{{\rm FS},h}\le E_{\rm r}^{h}+Q_1+Q_2+Q_3+O(Vg^3).
 \tag{U36}
\]
Here \(E_h\) uses the original kinetic energy. We give the conversion of the three terms, keeping track of the shift of the ultraviolet Fock increment.

In a sum over quadruples use the variables
\[
 i,j\in I,\quad a=i+k\in J,\quad b=j-k\in J,\qquad q=a-j=i+k-j .
\]
Thus \(k\) is the direct transfer, \(q\) the other one. Use the notation
\[
 A(k)=A^k_{i,-j},\quad
 A^0(k)=\frac{2v_k}{D_i^k+D_{-j}^k},\qquad
 \beta(k)=b^k_i+b^k_{-j},\qquad
 \beta(q)=b^q_j+b^q_{-i}.
\]
The formula for \(A^0(k)\) can be used on inactive blocks too. The sum \(\sum_*\) below restricts \(k\) to be active, regardless of \(q\). In plane-wave coordinates the Gaussian contraction is
\(\mathbb E_0 X_{ai}\overline{X_{bj}}={\bf1}_{a-i=b-j} A^{a-i}_{i j}\), with \(N\) instead of \(A\) for \(X,\overline Y\). Without the conjugate on the second matrix, reflect its indices. This follows from (U14) by complexifying the real covariance and using reality of the maps. By (U30),
\[
 Q_1=\tfrac12\sum_* v_q A(k),\qquad
 Q_3=-\tfrac12\sum_* v_q A(k)\beta(q).
 \tag{U37}
\]
In the second identity the entry of \(BC\) at \(b,i\) gives \(b^{-q}_i\), and the change \((i,j,k)\mapsto (j,i,-k)\) gives the other term for the average. The two entries vanish for inactive \(q\).

The map \((i,j,k)\mapsto (j,i,q)\) swaps the transfers keeping \(a,b\) unchanged, and
\[
 v_q A^0(k)=v_k A^0(q)
 =\frac{2v_k v_q}{(|a|^2+|b|^2-|i|^2-|j|^2)/2+2\lambda}.
\]
In particular the floor does not break this equality. Let
\[
 X_h=\tfrac12\sum_* v_q A^0(k),\qquad
 Z_h=\sum_* v_q(A(k)-A^0(k)).
\]
By (U6)–(U37) there is an exact identity
\[
 \begin{split}
 Q_1+Q_3&=X_h+Z_h+E_\partial+E_\times,\\
 E_\partial&=\tfrac12\sum_{*,\, |q|<g} v_q A^0(k)\beta(k),\\
 E_\times&=\tfrac12\sum_{*,\, |q|\ge g} v_q A^0(k)\beta(k)\beta(q).
 \end{split} \tag{U38}
\]
In fact \(Q_1=X_h+Z_h/2\). In \(Q_3\) insert \(A(k)=A^0(k)(1-\beta(k))\), and interchange the holes in the term linear in \(\beta(q)\), where both transfers are active. This gives the other half of \(Z_h\) up to \(E_\partial\). Both displayed errors are \(O(Vg^3)\) as shown in U9. Of importance here is the factor one on \(Z_h\).

For \(Q_2\), write \(\sigma_F(p)=-\sum_{j\in I}v_{p-j}\) and \(\Delta\sigma_i=\sigma_F(i+k)-\sigma_F(i)\). Unlike the one-body variances of U2.3 this is a signed Fock potential. The result is
\[
 Q_2=\sum_{k\ {\rm active}}
 \left[\sum_{i\in L_k}\Delta\sigma_i\,N^k_{ii}
       -\sum_{i,j\in L_k} v_{i-j}N^k_{ij}\right].
 \tag{U39}
\]
The first two contributions of (U27) are diagonal multiplications by \(-\sigma_F(i),\sigma_F(i+k)\), respectively. In \(PXH\) both the row and column momentum shift by the same vector. This gives the last sum.

## U8.1 Frequency representation

It suffices to use \(g\le |k|\le R-1\) for the conversion of \(Z_h+Q_2\). Indeed for \(|k|>R-1\) all nonempty blocks have gaps \(\gtrsim |k|^2\), and \(|q|\ge |k|-2\). On these blocks \(X_h\) and the absolute sums for \(Z_h\) are bounded by
\[
 C_*\sum_{|k|>R-1} V^2
        \left(\frac{g}{V |k|^2}\right)^2 \frac1{|k|^2}
   \lesssim Vg^2/R^3.
\]
The absolute value of the \(Q_2\) block contribution is bounded by \(C_*g\operatorname{tr}N_k\), using the norm bound in (U27) on this block. The total tail is \(O(Vg^3/R^5)\) by (U7) and \(\operatorname{tr}N_k\le(\operatorname{tr}A_k)^2\). In particular all these errors are acceptable. The restriction is relevant because at the outer edge, a Fock increment still sums over all holes, whereas the particle cutoff may delete some transitions in the signed polarization.

For the remaining \(k\) put
\[
 d_p=n(p)-n(p+k),\quad n(p)={\bf1}_{|p|\le1},\qquad
 b_p(\omega)=\frac1{i\omega-d_p(|\,|p+k|^2-|p|^2\,|/2+\lambda)}
      \quad(d_p\ne0).
\]
Here \(b_p(\omega)\) is a frequency denominator, distinguished by its argument from the row sums in (U5). Define
\[
 \Pi_1^h(k,\omega)=\frac1V\sum_{p,p':\,d_p d_{p'}\ne0}
   v_{p-p'}d_p d_{p'}\,\operatorname{Re}[(b_p(\omega)-b_{p'}(\omega))^2] .
 \tag{U40}
\]
The real part here and in (F) is taken **after** squaring the complex difference. Then
\[
 Z_h+Q_2=\frac V{2\pi}\sum_{g\le |k|\le R-1} v_k
              \int_0^\infty W_k(\omega)\Pi_1^h(k,\omega)\,d\omega
           +O(Vg^3).
 \tag{U41}
\]

To verify the factor, the positive indices \(d_p=1\) are \(i\in L_k\), and the negative ones are \(p=-j-k\) with \(j\in L_k\). There are no deleted transitions in this range. The shift of variables in the Fock sum gives \(\Delta\sigma_i=\sum_p v_{i-p}d_p\). Expand the square in \(V\Pi_1^h/4\). Its diagonal terms sum to \(\sum_i\Delta\sigma_i\operatorname{Re} b_i(\omega)^2\) since reflecting \(p\mapsto-p-k\) reverses both signs in the two occupation factors. For the product term the two same-sign sectors together give
\(-\sum_{i,j\in L_k}v_{i-j}(D_iD_j-\omega^2)/P_{ij}\).
The two opposite-sign sectors give
\(-\sum_{i,j\in L_k}v_{i+k+j}(D_iD_j+\omega^2)/P_{ij}\).
Multiplication by \(2v_k W_k/\pi\) and integration now gives (U39) by (U5), plus \(Z_h\) by subtracting the unscreened integral for \(A^0\) from that for \(A\). This proves (U41).


# U9. Continuum limit with the parameters of the trial

We prove, in the notation of [NOTES.md](NOTES.md), in particular (I),
\[
 \begin{split}
 E_{\rm r}^{h}/V&=\rho_*g^2 e_{\rm ring}+O(g^3),\\
 X_h/V&=\rho_*g^2 X+O(g^3),\qquad
 (E_\partial+E_\times)/V=O(g^3),\\
 (Z_h+Q_2)/V&=\rho_*g^2\mathcal I_g(P)+O(g^3).
 \end{split} \tag{U42}
\]
Here and in the first line \(e_{\rm ring}\) is evaluated at \(r_s=g/\alpha\). We include the estimates needed for singular kernels, since choosing a different, arbitrarily fine mesh separately at each density would not by itself justify the use of (U16) to control the boundary.

## U9.1 Quadrature with the floor kept fixed

Write \(d\bar p=d^3p/(2\pi)^3\) and \(v(p)=4\pi g/|p|^2\). After division by volume the continuum rules are \(V^{-1}\sum_p\mapsto\int d\bar p,\ Vv_p\mapsto v(p)\). Use the same cutoffs and \(\lambda\) at this step. We need the following quadratures.

* In (U21) for \(g\le |k|\le R-1\), use
\[
 e_\lambda(k,\omega)=1+4v(k)\int_{L_k}\frac{D_i}{D_i^2+\omega^2}\,d\bar i
\]
in place of \(\varepsilon_k\), where \(L_k\) now denotes the continuum lune. In (U41) also replace (U40) by the corresponding continuum integral
\(\Pi_{1,\lambda}=\iint v(p-p')d_p d_{p'}\operatorname{Re}[(b_p-b_{p'})^2]\,d\bar p\,d\bar p'\).
* Use the continuum quadrature in \(X_h/V\) and its versions with the extra weight \({\bf1}_{|q|<g}\) or \(\min(1,g/|k|^2)^2\). In these three uses retain the whole particle cutoff. The weights suffice for (U38), by (U7), using \(2ab\le a^2+b^2\) and interchange of the transfers on the doubly active domain.

For precision we give conservative error bounds for these replacements. All errors are \(O(g^4)\) or smaller. In an internal Coulomb kernel with singularity at \(p-p'=0\) or \(i+k-j=0\), clamp the modulus from below at \(\xi=g^{100}\), keeping the clamped value even at zero. The integral in one variable of the absolute change over the affected ball is \(O(g\xi)\). The same estimate holds for \(V^{-1}\) times the lattice sum, since the center is on the mesh, \(h<\xi\), and \(V^{-1}\sum_{0<|w|\le \xi}|w|^{-2}\lesssim\xi\). This also bounds the inserted value at zero. In (U40) each denominator \(b_p\) has modulus at most \(2g^{-20}/(1+\omega)\). The support in \(p\) has bounded volume for each \(k\), also in the normalized lattice count. Hence clamping changes the inner polarization by at most \(C_*g\xi g^{-40}(1+\omega)^{-2}\). The outer weight has \(W_k\le1\) and \(\sum_{|k|\le 2R}v_k\lesssim g R\). For the exchange quadrature the reciprocal gap sum is at most \(1/(2\lambda)\), \(k\) is active, and the other hole runs over a bounded set. The same argument applies with \(g^{-20}\) in place of \(g^{-40}\). Thus clamping is harmless.

Here is a direct accounting for the mesh error. Use independent nearest cubes on every integration variable and compare the functions with their piecewise constant values at the cube centers. Every momentum is in a ball of radius \(4R+4\), of volume \(O(g^{-2})\). A cube where a sign or membership can change is within \(C_*h\) of a boundary \(|p|=1,\ |p+k|=1,\ |i+k|=R,\ |j-k|=R,\ |k|=g,\ |k|=R-1,\ |k|=2R\), or \(|i+k-j|=g\), or the reflected versions. Holding other variables fixed, a spherical strip in one of its arguments has volume \(O(h g^{-2})\). This estimate is uniform in the shift of the center. For integrals over at most three momentum variables, the union of such exceptional cubes has volume \(O(h g^{-6})\). The same volume allowance without the factor \(h\) bounds the entire domain. For a nested integral compare also the inner variable at the shifted outer cube center. For instance at an outer \(k\) fixed in the allowed interval and with its cube center \(k_h\) in that interval, any change in \(L_k\) compared to \(L_{k_h}\) is included in the just described strips in the inner argument. 

On cubes with the same memberships, a clamped Coulomb kernel and its Lipschitz bound are \(O(g^{-301})\). The outer active kernel \(v(k)\) has magnitude \(O(g^{-1})\) and Lipschitz bound \(O(g^{-2})\). These bounds hold between points of the allowed set by the scalar radial estimates. Each frequency denominator and its Lipschitz bound are \(O(g^{-43}/(1+\omega))\), by the resolvent difference identity and the gap Lipschitz bound \(O(1+R)\). This applies also to \(D_i/(D_i^2+\omega^2)\) as a real part up to sign. The reciprocal gap sum in the non-frequency integrals has Lipschitz bound \(O(g^{-42})\), and the auxiliary weight involving \(\min(1,g/|k|^2)\) has Lipschitz bound \(O(g^{-2})\). For example these bounds give, including the strips, inner quadrature errors at corresponding allowed \(k_h,k\) of at most
\[
 \frac{C_*h g^{-100}}{1+\omega}\quad\text{for }\varepsilon_k,\qquad
 \frac{C_*h g^{-500}}{(1+\omega)^2}\quad\text{for the clamped polarization}.
\]
The respective magnitudes after subtracting 1 in the first expression are bounded by the same quantities without \(h\). For \(x\ge0\), \(x/(1+x)\) is 1-Lipschitz and \(|(\log(1+x)-x)'|\le x\). This last factor restores a second inverse frequency power in (U21), where the magnitude is also bounded by \(x^2/2\). Consequently the final frequency-integrated errors, including the outer strips, are bounded by \(C_*h g^{-1000}\). The exchange quadrature uses only the product of the two potentials and one reciprocal gap sum on the indicated sets, so the same allowance works. This proves the replacements at (U1).

## U9.2 Direct and crossed second order

For \(r=|k|>R-1\), the radial tail in (U21) costs \(O(g^2/R^3)\) per volume. Indeed \(D_i\asymp r^2\), and the normalized count is bounded, giving
\(\varepsilon_k-1\lesssim g/(r^4+\omega^2)\).
Use \(|\log(1+x)-x|\le x^2/2\) and integrate. The same bound applies to the continuum with no particle cutoff. For \(r<g\), the missing continuum ring costs at most the integral of \(e_0-1\), which after frequency integration is bounded by \(C_*g/r\) by lune volume. Its integral in \(k\) is \(O(g^3)\). Removing the floor in between costs \(O(gR\lambda)\), since for \(D>0\)
\[
 \int_0^\infty\left|
 \frac{D+\lambda}{(D+\lambda)^2+\omega^2}
 -\frac D{D^2+\omega^2}\right|\,d\omega\le\frac{\pi\lambda}{2D}
\]
by differentiation, and the normalized integral of \(1/D\) for the unfloored gap is bounded by U2.2. The log subtraction has derivative bounded by one. With \(\omega=ru\),
\[
 e_0(k,ru)=1+\frac{4g}{\pi r^2}L(r,u).
\]
This follows by the disk slicing in Section 7 of the notes. The resulting continuum integral per volume has prefactor \(1/(4\pi^3)\) on \(\int r^3 dr\,du\) of the log subtraction. Dividing by \(\rho_* g^2\) gives exactly the direct ring in Section 2.

For the exchange sum set \(p=i,\ w=-j\) in the variables of Section 3 of the notes, with \(k\) there serving as the direct transfer and \(q=i+k-j\) as the alternate. The continuum for \(X_h/(\rho_* Vg^2)\) is the integral of \(3K/(32\pi^5)\) there, with multiplier \(H/(H+2\lambda)\) and the indicated cutoffs. Indeed
\((4\pi)^2/(\rho_*(2\pi)^9)=3/(32\pi^5)\). The missing regions are in \(r<g\) or \(r>R-1\). They cost \(O(g^2+R^{-3})\) in this normalization by (E) in the notes. The gap loss is \(O(\lambda(1+|\log\lambda|))\) by the estimate after (E−). Likewise \(E_\partial\) after normalization is \(O(g^2)\) by (E) on the alternate transfer. For \(E_\times\), after the square bound of U9.1 drop the cutoffs and floor in the positive continuum majorant and apply (S). With \(r\ge4\) estimated by the \(r^{-6}\) bound we obtain
\[
 \int K\min(1,g/r^2)^2\lesssim
      \int_0^4 r\min(1,g/r^2)^2\,dr+g^2=O(g).
\]
This proves the exchange assertions in (U42).

## U9.3 First-order insertion

Use the expression (U41) after U9.1. For gap \(D=|\,|p+k|^2-|p|^2\,|/2\) on the signed support, the continuum slice estimate with the reflected lune included gives
\[
 \int_{d_p\ne0}D^{-1}d\bar p\lesssim1,\qquad
 \int_{d_p\ne0}D^{-3/2}d\bar p\lesssim \max(1,r^{-1/2}) .
\]
For \(r\le4\) this uses \(r u\) for the gap and the bound \(2\pi r u\) on the transverse area. For \(r\ge4\) use \(D\ge r^2/4\). If \(b^\lambda,b^0\) are the floored and unfloored denominators, then
\[
 |b^\lambda|\le |b^0|,\qquad
 |b^\lambda-b^0|\le 2\lambda^{1/2}|b^0|^{3/2}
\]
by the minimum of \(2|b^0|\) and \(\lambda |b^0|^2\). The Coulomb integral in one variable on the signed support, a subset of two unit balls, is \(O(g)\) uniformly in the other variable, by splitting at distance 1. It follows that
\[
 \int_0^\infty|\Pi_{1,0}|\,d\omega\lesssim g,\qquad
 \int_0^\infty|\Pi_{1,\lambda}-\Pi_{1,0}|\,d\omega
 \lesssim g\sqrt\lambda \max(1,r^{-1/2}).
\]
For the difference use the difference of squares, bounding the integrand apart from the potential by \(C_*\sqrt\lambda (|b_p^0|^{5/2}+|b_{p'}^0|^{5/2})\). The power integrates to a constant times \(D^{-3/2}\). Also the difference between the two \(W\)'s is bounded uniformly in frequency by \(C_* (g/r^2)\sqrt\lambda\max(1,r^{-1/2})\) by the same denominator estimate. These errors integrated with the active outer weight \(v(k)\) up to \(R-1\) are \(O(g^3)\) or smaller, even using \(r\ge g\) and \(\int_{|k|\le R}v(k)d\bar k\lesssim gR\) separately.

For \(\omega=ru\) the change to centered momenta \(p+k/2,p'+k/2\) now gives
\(\Pi_{1,0}(k,ru)=gP(r,u)/\pi^3\) exactly by (F). Consequently (U41) per volume is, to this accuracy,
\[
 \frac{1}{2\pi}\int_{g\le |k|\le R-1}\!\!\! v(k)d\bar k
 \int_0^\infty
    \frac{(4g/(\pi r^2))L(r,u)}{1+(4g/(\pi r^2))L(r,u)}
    \frac{g}{\pi^3}P(r,u)\, r\,du.
\]
Dividing by \(\rho_*g^2\) gives the prefactor \(12g/\pi^4\) in (I). In that normalized integral the omitted part \(r<g\) is \(O(g^2)\) by (P) and \(L/(1+\kappa L/r^2)\le r^2/\kappa\). The omitted part above \(R-1\) is \(O(g/R^3)\) by \(L\le2\) and the large-\(r\) bound of Section 7.3. This proves the last assertion of (U42).


# U10. Transfer to neutral Dirichlet boxes

We supply the finite-size bounds explicitly. The coordinate warp is of the type in CMZ Section 4.3 and Lemma C.8. The quantitative comparison below uses translation invariance and the structure factor of the trial. The finite volume \(V\) is allowed to be very large. The constants in this step do not grow with the number of copies.

## U10.1 Structure factor and position-space correlations

Use \(\rho_k=d\Gamma(e^{ik\cdot x})\) on the full one-body space of the periodic cell. Define
\[
 S_h(k)=\langle \rho_k^*\rho_k\rangle_\Psi/\mathcal N\quad(k\ne0),
 \qquad S_h(0)=0
\]
where the expectation is normalized. We claim
\[
 0\le S_h(k)\lesssim g^{-1/2}\quad(k\ne0),\qquad
 S_h(k)=1\quad(|k|>2R).
 \tag{U43}
\]
For each uncompressed real multiplier \(U\) of U1, the transition one-body matrix of one spin, extended by zero, is
\[
 \Gamma=\binom{I_d}{i X/\sqrt2}
          (I_d+Y^*X/2)^{-1}
          (\,I_d,\,-iY^*/\sqrt2\,).
\]
It has rank \(n\) and bounded operator norm on the two balls. The normalized transition second moment of \(d\Gamma(U)\) (here \(d\Gamma\) still means second quantization) is
\[
 4(\operatorname{tr} U\Gamma)^2+
  2\operatorname{tr}\Gamma U(I_d-\Gamma) U .
\]
This follows by differentiating twice the squared overlap determinant with \(e^{tU}\) inserted between the two graph matrices. The second trace is \(O(n)\). The first trace inside the square has zero mean by translation symmetry. To bound the norm of its gradient in \(X,Y\) by \(O(\sqrt n)\), differentiate each of the three matrix factors, pair the increment by trace duality, and use that the remaining product has bounded operator norm and rank at most \(n\) or a fixed multiple of \(n\). By (U10) its mean squared modulus is \(O(n g^{-1/2})\). Adding the cosine and sine estimates bounds the two oriented moments and proves the first assertion. For \(|k|>2R\) a nonzero shift has zero compression and the distinct-particle expectation vanishes, giving the second assertion exactly.

Let \(\rho^{(2)}(x,y)\) be the spin-summed ordered pair density for distinct particles. The mean density is \(\rho_h\) and translation invariance gives
\[
 \rho^{(2)}(x,y)-\rho_h^2
   =\frac{\mathcal N}{V^2}\sum_{k\in h\mathbb Z^3}
           (S_h(k)-1)e^{ik\cdot(x-y)} .
 \tag{U44}
\]
Indeed the Fourier coefficients of the distinct-particle part subtract \(\mathcal N\) from the full density moment. At \(k=0\) the integral of the left side is \(-\mathcal N\), consistent with the convention above. The expansion is finite by the support bound.

## U10.2 A Dirichlet cell and its electrostatic comparison

In \([0,L]\) take the sine ramp
\[
 w(x)=\frac1{\sqrt{1-\epsilon}}
       \sin\left(\frac\pi2\min\left(1,\frac x{\epsilon L},
                        \frac{L-x}{\epsilon L}\right)\right),
 \qquad \epsilon=L^{-3/2}.
\]
Then \(a=w^2\) has mean one and \(F(x)=\int_0^x a(y)\,dy\) maps the interval onto itself. Write \(F\) componentwise in the cube and \(a_3(x)=\prod_{\alpha=1}^3 a(x_\alpha)\). The orbital map \(u\mapsto\sqrt{a_3}\,u\circ F\) is isometric by change of variables, with zero trace and finite Dirichlet energy on the finite orbital space. The trial one-body matrix is diagonal in plane waves by translation invariance. For the normalized waves the warped kinetic integrals have no amplitude-phase cross term. Since \(L^{-1}\int w^6\le(1-\epsilon)^{-2}\) and \(L^{-1}\int|w'|^2\lesssim1/(\epsilon L^2)\), the kinetic increase per electron is \(O(\epsilon R^2+1/(\epsilon L^2))\).

The connected pair density after the map equals (U44) evaluated at \(F(x),F(y)\), times \(a_3(x)a_3(y)\). Thus its Coulomb integral per particle including interaction and factor \(1/2\) is
\[
 \frac{g}{2V}\sum_k (S_h(k)-1) W_\epsilon(k),\qquad
 W_\epsilon(k)=\frac1V\int_{[0,L]^6}
  \frac{a_3(x)a_3(y)e^{ik\cdot(F(x)-F(y))}}{|x-y|}\,dx\,dy .
\]
The periodic interaction per particle has the same expression with \(W_{\rm per}(k)=4\pi/|k|^2\) for \(k\ne0\), zero at zero. We prove
\[
 \frac1V\sum_{|k|\le 2R}|W_\epsilon(k)-W_{\rm per}(k)|
 \lesssim d+R^3\left[d^{-2}(\sqrt\epsilon+R\epsilon L)
                             +d^{-5/2} L^{-1/2}\right],
 \qquad d=L^{-1/16}.
 \tag{U45}
\]
For this estimate set \(f_k(x)=a_3(x)e^{ik\cdot F(x)}{\bf1}_{[0,L]^3}(x)\) and use the transform \(\widehat f(p)=\int e^{-ip\cdot x}f(x)\,dx\). The whole-space Coulomb identity gives
\[
 W_\epsilon(k)=V^{-1}\int \frac{4\pi}{|p|^2}|\widehat f_k(p)|^2\,d\bar p .
\]
This identity follows for compactly supported bounded densities by integrating the Gaussian transform in the representation \(1/r=(2/\sqrt\pi)\int_0^\infty e^{-t^2r^2}dt\), with absolute convergence on the position side. The warped orbitals \(V^{-1/2}\sqrt{a_3}e^{ik\cdot F}\) are orthonormal, so Bessel applied to \(\sqrt{a_3}e^{ip\cdot x}\) gives \(\sum_k|\widehat f_k(p)|^2\le V^2\). Replacing the Coulomb multiplier by \(m_d(p)=4\pi/\max(d,|p|)^2\) thus costs at most \(C_* d\) in the normalized sum. The discrete replacement \(W_{\rm per}(k)\mapsto m_d(k)\) costs the same by the dyadic ball estimate, including \(O(1/(V d^2))\) at zero.

We have \(\|a_3-1\|_2\lesssim\sqrt{V\epsilon}\) on the cube in the usual function norm, and \(\sup |F(x)-x|\lesssim \epsilon L\). Thus the \(L^2\) distance from \(f_k\) to the plain windowed wave is \(O(\sqrt V(\sqrt\epsilon+R\epsilon L))\). Plancherel and Cauchy–Schwarz bound the change with the capped multiplier by \(C_* d^{-2}(\sqrt\epsilon+R\epsilon L)\) for each \(k\). For the plain window the Fourier probability measure is the product of three densities \(L\,{\rm sinc}^2(L(p_j-k_j)/2)/(2\pi)\) with respect to \(dp_j\), with \({\rm sinc}(t)=\sin(t)/t\). Its moment of \(|p-k|^{1/2}\) is \(O(L^{-1/2})\) by scaling. Since
\[
 |m_d(p)-m_d(k)|\lesssim
   \min(d^{-2},d^{-3}|p-k|)\le d^{-5/2}|p-k|^{1/2},
\]
the remaining error per wave is bounded by the last term in brackets in (U45). Counting the modes proves (U45). By (U1) and (U43), the resulting error in the interaction per electron is \(o(g^3)\). In particular the estimates here apply before any infinite replication.

## U10.3 Density and replication

The density of the cell so far is \(\rho_h a_3\). To bound the electrostatic energy of its discrepancy from the uniform background, use the vector field with components
\[
 E_j(x)=\rho_h (F(x_j)-x_j)\prod_{\alpha>j}a(x_\alpha).
\]
It has zero normal component on the boundary, divergence \(\rho_h(a_3-1)\), and \(\int |E|^2\lesssim V(\epsilon L)^2\). In a union of disjoint cells one can use the piecewise fields extended by zero, since the normal traces vanish. For a compactly supported divergence \(\sigma=\operatorname{div} E\) the full quadratic Coulomb form without the \(1/2\) is bounded by \(4\pi\int |E|^2\), directly from the Fourier identity and \(|p\cdot\widehat E|\le |p|\,|\widehat E|\). This bounds the total discrepancy energy, **including all interactions between cells**, by \(O(g(\epsilon L)^2)\) per particle.

Dilation by \(s=(\rho_h/\rho_*)^{1/3}=1+O(h)\) gives the required average density and a cell of side \(sL\). Under this dilation kinetic energies scale by \(s^{-2}\) and both electrostatic terms by \(s^{-1}\). The extra changes are \(o(g^3)\) per particle since the kinetic energy is \(O(R^2+1)\), the absolute periodic interaction per particle is \(O(g^{1/2} R)\) by (U43) and (U24), and (U45) controls the warped correction.

Tile a cube of side \(m sL\), \(m\in\mathbb N\), with these cells. Use their tensor product in the fermionic space of the orthogonal sum of the disjoint orbital spaces, with the fixed particle numbers in each cell. Equivalently antisymmetrize separately for the two spins over cells and normalize. There is no transition density joining disjoint supports in the distinct-cell pair density, which factors into the two one-body densities. This follows also by expanding the exterior products, since every nonzero position component fixes which particles belong to each cell. The connected part is therefore the sum of the single-cell connected terms, and the discrepancy term was already bounded for the union. The trial has zero boundary values and the correct balanced spin counts. If the form core is used, approximate by smooth Dirichlet functions in the one-body Sobolev norm and take the finite exterior products. The Coulomb forms converge by the Hardy estimate as in Section 1 of the notes.

At this **fixed** \(g\), let \(m\to\infty\). Existence of the thermodynamic limit for neutral Dirichlet cubes (CMZ Theorem 1.1) allows this sequence. It gives the scaled physical energy per electron at most \(E_h/\mathcal N+o(g^3)\), with the small error just obtained independent of \(m\). There is no limit in which the strength of the Coulomb interaction is diminished at fixed density to justify a replacement of the Hamiltonian.

## U10.4 Subtraction of the reference and conclusion

The sea energy per volume satisfies
\[
 E_{{\rm FS},h}/V
 =\rho_*\left(\frac3{10}-\frac{3g}{4\pi}\right)+O(g^4).
\]
Indeed the kinetic sum is the cubical approximation to \(2\int_{|p|\le1} (|p|^2/2)\,d\bar p\), and the exchange energy per volume is \(-V^{-1}\sum_{i,j\in I}v_{i-j}\). The quadrature follows by clamping at \(\xi\) as in U9.1. The volume of intersection of two unit balls at distance \(t\le2\) is \(\frac{4\pi}3(1-3t/4+t^3/16)\), by two spherical caps. Integrating this against \(4\pi g/t^2\) with the two momentum measure factors gives the displayed exchange magnitude. Replacing \(\rho_h\) by \(\rho_*\) when dividing by density costs \(o(g^3)\) since \(\rho_h-\rho_*=O(h)\).

Subtract the reference, divide by \(g^2\), and use (U36), (U38) and (U42). We obtain
\[
 e_c(r_s)\le e_{\rm ring}(r_s)+X+\mathcal I_g(P)+O(g).
 \tag{U46}
\]
By (I1) of the notes, this is the proposed upper bound. The statement concerns a variational inequality and gives no lower estimate at this accuracy.


# A lower bound with one common screened covariance at unequal spin populations

**Proved (written proof).** The notation for the spin coefficients and box limits is in [SPIN.md](SPIN.md). For every fixed \(\zeta\in[-1,1]\) I obtain
\[
 e^-_{c,*}\ \ge\ R_*+X+I_*-O_\zeta(g).
 \tag{V1}
\]
Thus (S2)–(S3) and (V1) give, for both the limsup and the liminf in the box limit,
\[
 \left|e^\pm_{c,*}-A_*\log r_s-C_*-\Lambda_* r_s\log r_s\right|
 \le K_\zeta r_s.
 \tag{V2}
\]
For the different expansion (W2) in [UNIFORM.md](UNIFORM.md) the constants are independent of polarization. The constants in (V2) are uniform on compact subintervals of \((-1,1)\). At full polarization the coefficients are those at exactly one positive radius. An existence theorem for the additional spin sectors is proved separately in [SECTORS.md](SECTORS.md). The bounds here are independent of it.

The loss of Cauchy–Schwarz in (S11) occurs already for the free bubbles. We avoid it by a Fourier estimate **before** taking absolute values. Enforce simultaneous bounds on a finite family of linear functions of the entire space-time field. We pay a negligible logarithmic price by using the supremum of a Fourier transform, even for a complex measure. The resulting cutoff permits a different proof of the determinant comparison, with the soft field held fixed. A covariance formed from the sum of both responses then occurs throughout the argument.

This proof uses L1–L4, T1–T6, D1–D6 and P1–P8 with changes detailed here. In particular it does not require (L16) for a product of different absolute determinants. In referring to the balanced argument, \(C_z\) allows powers of \(1+|\log g|\), as in P1. Fixed constants may now depend on the positive radii. We first give the Fourier argument on the actual finite system.

## V1. A Fourier bound for the complex measure

Use the cell, cutoffs and inverse temperature of L1, with the changes of kinetic tangent, chemical potentials and sea from S4.1. The reduction L2–L3 is exactly the one there. Work first with just the present species. For fixed full polarization this means only one species. We explain at the end how to handle any subextensive population of the missing species. For each positive radius \(a\), take
\[
 E_a(p)=(1-\lambda)(|p|^2-a^2)/2+\sigma_a(p)-\sigma_a(a),\qquad c_a=-\sigma_a,\qquad
 \sigma_a(p)=a\sigma(p/a).
\]
Here \(\sigma\) in L2 has coupling \(g\), and \(\sigma_a\) is the Fock multiplier of the ball of radius \(a\). The scaled kinetic energy is unchanged except for the fraction \(\lambda\) reserved in L2.

Whiten the spatial field in one time slice as in L4.2. Write \(x_j\) for its independent standard real normal coordinates, so \(\phi_j=\Delta^{-1/2}v^{1/2}x_j\). The multiplication variance is that of L4. Put
\[
 T(x)=\bigotimes_{a}\Gamma(I-\Delta(E_a+c_a)+i\sqrt\Delta M(v^{1/2}x)),
 \qquad D(x_1,\ldots,x_n)=\operatorname{Tr}\prod_{j=1}^n T(x_j),
\]
where \(n=n_t\) is even. Let \(\gamma\) be the joint standard Gaussian law and let \(\mu=D\gamma\), a finite complex measure. Its mass is positive by (L14) with these one-body matrices. The corresponding pressure differs from \(p_\beta\) by \(O(g^{10})\) as in L4. The factors in \(D\) are the one-species determinants including the free normalizations. For whitened real arrays \(b,h\), set
\[
 \widehat\mu(b+ih)=\int e^{i\langle b+ih,x\rangle}d\mu(x),\qquad
 M_*=\sup_{b\ {\rm real}}|\widehat\mu(b)| .
\]
The desired bound is
\[
 |\widehat\mu(b+ih)|\le M_* e^{\|h\|^2}.
 \tag{V3}
\]
The norm here is Euclidean in all whitened coordinates.

### V1.1 Transfer proof of (V3)

For one slice put \(P(u)=\mathbb E T(x+u)\). For a complex vector \(s\) of that slice its Fourier transfer is
\[
 A(s)=\mathbb E\, e^{i\langle s,x\rangle}T(x)
       =e^{-s\cdot s/2}P(is).
 \tag{V4}
\]
Use the bilinear dot product on the complexification. The equality follows by differentiating the Gaussian generating function for every monomial of \(T\). Independence gives \(\widehat\mu(s)=\operatorname{Tr}\prod_j A(s_j)\). For real \(b\), \(P(ib)\) is Hermitian since \(T(x+ib)^*=T(-x+ib)\) on real \(x\). This identity uses the same sign of the coupling in all the tensor factors.

We record bounds uniform over the real parameters of (V3). Let \(\mathfrak d=g^{-5000}\) and take the step of L4.1. That subsection's geometric count with an extra insertion of a whitened slice vector \(u\) gives
\[
 P(u)=P(0)+\sum_{k=1}^{D_0}P_k(u),\quad
 \|P(0)-I\|\le C\Delta\mathfrak d^6,\quad
 \|P_k(u)\|\le 2(\mathfrak d^8\sqrt\Delta\,\|u\|)^k,\qquad
 D_0\le2\mathfrak d .
 \tag{V5}
\]
Here and in this paragraph the plain matrix norm is the operator norm on the finite Fock space. The estimate holds termwise with a product of the norms of different vectors in the \(k\) ordered slots when expanding \(u\) as a sum. Indeed compared to the \(f\)-insertions in L4.1 one replaces \(\Delta\|f\|\) by \(\sqrt\Delta\|v^{1/2}u\|\le\sqrt{\mathfrak d\Delta}\|u\|\). For complex vectors one can use the same Fourier bound on multiplication, or increase the constant in the count by a factor two per slot. This proves (V5) with room in the exponent, also when the test vectors are unbounded.

For \(\|b\|\le1\), \(P(ib)\ge I/2\) by (V5). Normalize \(P(ib-h)\) on both sides by \(P(ib)^{-1/2}\). The constant term in \(h\) is identity, the linear term is skew-adjoint, and the degree-\(k\) coefficient for \(k\ge1\) is bounded by \(2(\mathfrak d^{10}\sqrt\Delta\|h\|)^k\). For the latter, sum over all original degrees \(l\ge k\) in (V5), with at most \(2^l\) choices of slots. The adjoint relation reverses the sign of \(h\). By the scalar estimate of L4.2 the norm is at most \(\exp(\mathfrak d^{23}\Delta\|h\|^2)\). Hence, now denoting Schatten norms by subscripts,
\[
 \|A(b+ih)\|_n\le e^{\|h\|^2}\|A(b)\|_n\qquad(\|b\|\le1)
 \tag{V6}
\]
by the modulus of the Gaussian factor in (V4), \(\mathfrak d^{23}\Delta\le1/2\), and the product inequality with both outside exponents \(2n\).

For \(\|b\|>1\), bound the polynomial in (V5) by
\[
 (1+C\Delta\mathfrak d^6)
 \exp(4\mathfrak d^9\sqrt\Delta\,(\|b\|+\|h\|)).
\]
Indeed \(1+2\sum_{j=1}^{D_0}t^j\le(1+2t)^{D_0}\) for \(t\ge0\). Multiplication by \(e^{-\|b\|^2/2+\|h\|^2/2}\) gives at most \((3/4)e^{\|h\|^2}\) for small \(g\), by completing the square in \(\|h\|\) and using the small linear coefficient in \(\|b\|\). Since \(A(0)\ge(3/4)I\), we obtain (V6) with \(A(0)\) on its right in place of \(A(b)\).

For completeness the finite matrix product inequalities here follow from singular values. The product of the first \(k\) singular values in decreasing order is the operator norm of the \(k\)-th exterior power, by singular value decomposition. Therefore for a matrix product the sums of the first \(k\) logs are at most the corresponding sums after adding the ordered lists of logs of its factors. For each real \(t\), summing \((x-t)_+\) over such a list amounts to maximizing the partial sum less \(kt\), including \(k=0\). Integrate against \(p^2 e^{pt}dt\) to get the comparison of sums of \(e^{px}\), \(p>0\). Zero singular values are included by the value \(-\infty\) for their logs. Scalar Hölder proves the product bound for reciprocal exponents adding to \(1/p\), with the supremum for any infinite exponent. Also \(|\operatorname{Tr} A|\le\|A\|_1\) by the singular value decomposition.

In the product of \(n\) transfers use these inequalities with all exponents \(n\). For each real \(b\), \(\|A(b)\|_n^n=\operatorname{Tr} A(b)^n\le M_*\) by Hermiticity, even \(n\) and use of the same \(b\) on all slices. Combining the two cases of (V6) proves (V3). In particular, optimizing the real Fourier argument avoids dividing any bound on the absolute integral by a possibly much smaller signed mass.

### V1.2 A reflection proof at any even length

**Proved, also computer-assisted (certified) from the single-slice bounds below.** The argument for (V3) admits a proof using just matrix Cauchy–Schwarz. Put \(B=A(b+ih)e^{-\|h\|^2}\). We have shown the single-slice bound
\[
 B=D_1 C D_1,\qquad D_1^*=D_1,\quad
 D_1^2=A(r),\quad r\text{ real},\quad\|C\|_{\rm op}\le1 .
 \tag{V6a}
\]
Indeed for \(\|b\|\le1\) take \(r=b\) and the positive square root of \(A(b)\). The normalized polynomial estimate preceding (V6) gives the bound on \(C\) since the Gaussian modulus ratio contributes only \(e^{\|h\|^2/2}\). For \(\|b\|>1\) take \(r=0\) and use the norm bound \(3/4\) against \(A(0)\ge(3/4)I\).

For arbitrary matrices \(B_j\) of the same size and \(n=2k>0\),
\[
 \left|\operatorname{Tr}\prod_{j=1}^n B_j\right|
 \le\max_j\operatorname{Tr}(B_j B_j^*)^k.
 \tag{V6b}
\]
Maximize the trace modulus over words of length \(n\) in these matrices and their adjoints, allowing repeats. Splitting a maximizing word into two halves \(U,V\), both \(UU^*\) and \(VV^*\) also maximize, by trace Cauchy–Schwarz. Here a word adjoint reverses the letters and takes their adjoints. Cyclic rotation also preserves the maximum. Start with a letter \(B\) at the front of a maximizing word. If the front is an alternating run of length \(l\le k\) in \(B,B^*,B,\ldots\), move the last \(k-l\) letters to the front and reflect the first half. After rotating the run back to the front this gives the alternating run of length \(2l\). We can use just a prefix of that run for the next step. Hence we can reach \(l=k\) and then \(2k\). The two orientations have equal trace by rotation, proving (V6b).

Apply (V6b) to \(B_j\) of (V6a). On an alternating word the square root \(D_1\) is common to all factors, with middle contractions alternating between \(C\) and \(C^*\). Thus the cyclic product estimate of L4.2 bounds its trace by \(\operatorname{Tr}A(r)^n\le M_*\). This proves (V3). In Lean [MaxWord.lean](lean/MaxWord.lean) checks (V6b), and [MixedTrace.lean](lean/MixedTrace.lean) handles the different sandwich matrices and scalar normalizations.

## V2. Simultaneous scalar cutoffs

Here is a finite-dimensional consequence of (V3). Suppose real vectors \(u_i,\ 1\le i\le m_0\), satisfy
\[
 \sum_i |\langle u_i,x\rangle|^2\le B_0\|x\|^2,\qquad B_0\ge1 .
 \tag{V7}
\]
For \(K>1\), choose a smooth step \(\theta\) zero on \((-\infty,0]\), one on \([1,\infty)\), strictly between on the interior. Two continuous derivatives suffice. Write
\[
 F_K(x)=\prod_i\left[1-\theta(\langle u_i,x\rangle-K)
                           -\theta(-\langle u_i,x\rangle-K)\right].
\]
If \(m_0\) is polynomial in \(1/g\) and \(B_0\) bounded independently of \(g\), take \(K=z=1+|\log g|\). Then
\[
 0<\int d\mu\le M_*\le 2\int F_K |D|\,d\gamma .
 \tag{V8}
\]

**Proof.** For a subset of \(k\ge1\) selected factors and signs \(\epsilon_i\in\{\pm1\}\), estimate the transform of the term containing one tail at each selected factor. For \(T=K/(2B_0)\ge1\), the function \(a(s)=e^{-Ts}\theta(s-K)\) has Fourier inversion norm \((2\pi)^{-1}\int|\widehat a|\le C(1+T)^2 e^{-TK}\). Indeed use its \(L^1\) norm for frequencies \(\le1\) in modulus and twice integrate by parts for the remaining frequencies. The \(L^1\) norms of \(a,a''\) have the asserted allowance. In the product insert the Fourier inversions of \(a(\epsilon_i\langle u_i,x\rangle)\) and recover the tails with the factor \(e^{T\sum_i\epsilon_i\langle u_i,x\rangle}\). Exchange the finite measure integral and the Fourier integrals by the Gaussian tail times polynomial bound. By duality in (V7), \(\|\sum_i\epsilon_i u_i\|^2\le B_0 k\). Thus by (V3) the absolute transform is bounded uniformly in the real argument by
\[
 M_*[C(1+T)^2e^{-TK+B_0T^2}]^k
 =M_*[C(1+T)^2e^{-K^2/(4B_0)}]^k .
\]
Expanding the product \(1-F_K\) and summing gives at most \(M_*[(1+2C(1+T)^2e^{-K^2/(4B_0)})^{m_0}-1]=o(M_*)\). By the triangle inequality the supremum of the transform of \(F_K\mu\) is at least \(M_*/2\), and at most its total variation. This proves (V8). Only after this step do we replace the product of determinants by its absolute value.

### V2.1 The family of vectors

We describe a family with (V7) and the particular bounds that hold throughout the support of \(F_K\). Fourier coordinates of the space-time field are those of D1. In a real orthonormal basis the whitened variables of V1 give \(\widehat\phi(q,s)=\sqrt{v_q}\,\widehat x(q,s)\), using unitary discrete Fourier transforms in the spatial and time indices, with real coordinates represented by conjugate symmetry. Include the real and imaginary parts of **all** \(\widehat x(q,s)\) in the family. Thus
\[
 |\widehat\phi(Q)|\le C_z\sqrt{v_q}.
 \tag{V9}
\]
In particular the support in whitened coordinates is bounded.

Separately for soft and hard transfers divide the spatial range into dyadic shells \(l/2<|q|\le l\) and time frequencies into dyadic shells \(T/2<|s|\le T\), with a lowest shell including zero and width comparable with \(\vartheta=\beta^{-1}\). Intersect any endpoint shells with the required range, without changing the reference widths. Regard each part as a trigonometric polynomial on the continuous space-time torus, using the representatives from T1 including a single choice for the Nyquist label. Real and imaginary parts are used even if that extension is not real between time points. Include their sampled values divided by
\[
 \sqrt{g l T}\, e^{-l^2/(32B^2)}
\]
as linear functions of \(x\). Use an equally spaced grid of \(2m+1\) nodes in each variable where \(m\) is the integer part of the respective reference bound \(l/h\) or \(T\beta/(2\pi)\) on the integer frequency index. The number of grid points is at most \(C{\cal V}l^3 T\). The mean square on this grid is exactly \({\cal V}^{-1}\) times the sum of the squared moduli of the Fourier coefficients by orthogonality. Since on the spatial shell \(v_q\le Cg l^{-2} e^{-l^2/(16B^2)}\), the sum of the squares of these normalized samples is at most \(C\sum_{Q\ {\rm in\ shell}}|\widehat x(Q)|^2\). The shells are disjoint. Together with (V9) this proves (V7), with a number of samples polynomial in \(1/g\).

The maximum between samples costs at most a product of logarithms. In one variable use interpolation by the Dirichlet kernel divided by \(2m+1\), bounded by \(C\min(1,1/((2m+1)\operatorname{dist}(t,2\pi\mathbb Z)))\) in angle. The sum of absolute translates over the grid is at most \(C(1+\log(2m+1))\) by ordering the distances. Iterate over the four variables. We obtain
\[
 \|\phi_{l,T}\|_\infty\le C_z\sqrt{g l T}\,e^{-l^2/(32B^2)} .
 \tag{V10}
\]
Here the logarithms of all four grid sizes are \(O(z)\). The same estimates hold typically for an independent centered Gaussian field with Fourier multipliers bounded by \(2v\), by scalar Gaussian tail bounds and a union bound. They then hold for differences on the corresponding shells by the triangle inequality. Summing lower time shells costs at most another logarithmic factor. These bounds will be used for the fixed soft field, and for the hard displacement from the independent Gaussian.

**Numerical.** [fourier_cut.py](audit/fourier_cut.py) tests (V4), the sandwich and trace inequalities, the cutoff in two-time examples with unequal dispersions, and the sampling frame. It uses a polynomial step on \([0,1]\) with two continuous derivatives.


### V2.2 A second cutoff with a finite certificate

**Proved, also computer-assisted (certified) subject to the stated inputs.** Here is an alternative giving a simple numerical criterion for (V8). List both signs of the vectors in (V7), writing the resulting list as \(v_i\), with \(m=2m_0\) and frame bound \(B'=2B_0\). For \(T>0\) let
\[
 t(y)=\min(1,e^{2T(y-K)})=e^{-TK}e^{Ty}e^{-|Ty-TK|},\qquad
 F_K^{\rm c}(x)=\prod_i[1-t(\langle v_i,x\rangle)] .
\]
It is continuous and even, between zero and one, and positive precisely when all original projections have modulus less than \(K\). Then
\[
 \sup_{b\ {\rm real}}
  |\widehat{F_K^{\rm c}\mu}(b)-\widehat\mu(b)|
 \le M_*[(1+e^{B'T^2-TK})^m-1] .
 \tag{V8a}
\]
For a selected set of \(k\) indices the product of the first two factors in \(t\) has constant \(e^{-kTK}\) and a tilt with squared norm at most \(B'T^2 k\) by (V7). The multipliers in the last factor can only decrease the Fourier supremum. Indeed
\[
 e^{-|s|}=\int_{\mathbb R} e^{2\pi i y s}\frac{2\,dy}{1+(2\pi y)^2}
\]
by Fourier inversion, using the two elementary exponential integrals on the half-lines. This is an average of phase shifts of modulus one. Fubini applies since each tilted measure is finite in total variation. Now expand as in V2. The sum of the nonempty subset bounds gives (V8a). With \(T=K/(2B')\) the bracket is \((1+e^{-K^2/(8B_0)})^{2m_0}-1\), eventually at most \(1/2\). This proves (V8) with \(F_K^{\rm c}\). The subsequent argument applies with \(K\) in place of \(K+1\) in the support description in V3. Only continuity, boundedness, positivity on the interior and the support and symmetry conditions on the cutoff are used.

Run `bash submission/lean/cut.sh` after `shift.sh`. The theorem `SpinCut.spin_cut` in [SpinProduct.lean](lean/SpinProduct.lean) proves (V8) for this continuous alternative, with a product probability law on the \(n\) slices, matrix-valued \(T(x)\) and the actual trace of the product as complex density. Its hypotheses are finite entry integrals after every single-slice exponential and Fourier tilt, (V6a) for the actual tilted single-slice means, even positive \(n\), (V7) for the supplied list and a bracket at most \(1/2\) in (V8a). The sign in `tilt` corresponds to replacing \(h\) by \(-h\) in (V3). The theorem `transform_strip` proves (V3) with any valid upper bound on the real Fourier supremum. The application of (V6a) to the Fock matrices in the Gaussian and the grid proof of (V7) remain written proofs.

[FourierCut.lean](lean/FourierCut.lean) proves (V8a) and the total variation consequence for general complex densities. [CutTail.lean](lean/CutTail.lean) proves the subfamily and support bounds, [DampTransform.lean](lean/DampTransform.lean) checks the contraction by damping, and [LaplaceKernel.lean](lean/LaplaceKernel.lean) checks the Fourier inversion and the mass of the kernel. [fourier_cut.py](audit/fourier_cut.py) tests the two cutoffs, including individual subset estimates and the reflection bound (V6b).

## V3. The positive law after the cutoff

For the moment sum only over the positive radii, with multiplicities. Write \(G_a\) for (T1)'s propagator with dispersion \(E_a\), and put
\[
 \begin{split}
 p_0^*&=\frac1{\cal V}\sum_{a,p}\log(1+(1-\Delta E_a(p))^n),\\
 \chi_a(Q)&=-2\int_P G_a(P)G_a(P+Q),\qquad \chi_*=\tfrac12\sum_a\chi_a,\\
 w&=v/(1+v\chi_*),\qquad W=1-w/v\quad(v>0),\\
 w_h&={\bf1}_{|q|\ge g^b}w,\qquad b=.51,\qquad u=v-w_h,\\
 R_*^{\rm det}(\phi)&=\sum_a\log|\det(I+G_a(c_a+iM(\phi)))|
                         +\tfrac12\langle\phi,\chi_*\phi\rangle.
 \end{split}
 \tag{V11}
\]
The use of \(\chi_a\) for a **doubled** single species simplifies comparison with T1–T6. The two-point part of the log modulus for one determinant is \(-\langle\phi,\chi_a\phi\rangle/4\). The pressure bound from (V8) and the Gaussian change in T1 is
\[
 p_\beta\le p_0^*-\tfrac12\int_Q\log(1+v_q\chi_*(Q))
       +Z_K/{\cal V}+O(g^{10}),\qquad
 Z_K=\log\mathbb E_{\gamma_w} F_K e^{R_*^{\rm det}} .
 \tag{V12}
\]
Here \(F_K\) is evaluated in the *original* whitened coordinates of \(\phi\). The cost \((\log 2)/{\cal V}\) is absorbed in the error. The denominator is bounded below by \(1/2\) as in T1, since the contact errors add with positive coefficients. T1's exact contact, including when summing the linear term, is used separately for each species.

If one spin has zero limiting proportion, include it in \(T(x)\) in V1 with the empty-sea prescription \(\mu=-1\) of S4.1, \(E_0=1+(1-\lambda)|p|^2/2,\ c_0=0\). Its transfer causes no change in the proofs of (V3)–(V10). On the cutoff, its relative determinant has log modulus \(O(g^{10})\) even **before** division by \({\cal V}\). Indeed all its momenta have energy at least one. The high-block bound proved in V5.1 below, with the smallest spatial band now \(|p|\le4\) of scale one, gives \(\|G_0^{1/2} i M(\phi) G_0^{1/2}\|\le C_zg^{.16}\). The log series tail costs less than any given power by taking a sufficiently large fixed order since the dimension is polynomial. Each fixed-order trace also costs less than any such power by the proof of T5.1 with all \(E_0\ge1\), as the field entries have polynomial bounds by (V9). The empty free log is exponentially small for the same reason. This justifies omitting this factor when applying (V12) without imposing exact absence of its particles in the physical boxes.

Let \(\nu_K\) be the law with density \(F_K\exp(R_*^{\rm det}-Z_K)\) relative to \(\gamma_w\). It is even, and
\[
 Z_K\le\mathbb E_{\nu_K}R_*^{\rm det}-{\rm Ent}(\nu_K\mid\gamma_w).
 \tag{V13}
\]
Indeed the missing term is \(\mathbb E\log F_K\le0\). The integrals are finite by bounded support and boundedness of \(x|\log x|\) at zero. In the original field variables the density relative to Lebesgue measure is a constant times a Gaussian times the cutoff times absolute values of polynomials. None of the polynomials vanishes identically by the zero-field transfer. As in (P2) we can couple
\[
 \phi=\eta+\xi+\psi,\qquad
 \eta={\bf1}_{|q|<g^b}\phi,\qquad
 \xi\sim\gamma_{w_h}\ \text{independent of }\eta,\qquad
 \mathbb E\|\psi\|^2_{w_h^{-1}}\le2{\rm Ent}(\nu_K\mid\gamma_w),
 \tag{V14}
\]
with \(\psi\) hard. The quantile proof there works as follows. In the interior of the polytope \(|\langle u_i,x\rangle|<K+1\) the cutoff is positive. Condition on the soft variables and successive hard coordinates. For almost every fixed prefix the fiber has nonempty relative interior and the restricted polynomial product is not identically zero. The scalar marginal in the next coordinate is continuous in the interior of its interval, by integration of bounded continuous functions on a common compact set. It is strictly positive except possibly at finitely many points, since a whole open slice of polynomial zeros forces every coefficient in the remaining variables to vanish. The monotone transport from a scalar normal is bounded, smooth in the sense of continuous differentiability outside the finitely many exceptional values, and locally absolutely continuous. For the last assertion, its derivative integrates to the increment on each intervening interval by taking inner limits and using continuity and monotonicity. The density change and the integration by parts in P1 therefore hold, with no tail term. Conditional entropies are finite almost surely by the chain rule and finiteness of the joint one. Summing proves (V14).

The following is the version of (T22) we need. Use \({\cal L}_{4,a}\) for T5 with \(G_a\) on the four lines. Then
\[
 Z_K/{\cal V}\le
 \frac12\sum_a\left(\frac{2}{\cal V}\operatorname{Tr}G_ac_a
                         -\tfrac12{\cal L}_{4,a}(w_h,w_h)\right)+O_\zeta(g^3).
 \tag{V15}
\]
In V4–V6 we prove this bound. We specify the deterministic thermal estimates used in it here.

* In T1–T3 replace the sea of each propagator by its ball of radius \(a\). On rescaling by \(p=a p',\ t=a^2t'\), the one-species free estimates are exactly those at unit radius with \(g'=g/a\) and the parameters of S4.1. For example (T9) follows from the same cap area bound on each sphere. Thus (T8) also holds for their weighted sum, adjusting constants and, if convenient, the fixed splitting radius 5 in intermediate estimates. Uniformly on compact positive radius intervals, all changes in kinetic slopes away from the origin, the mesh, scales, floor and cutoff are bounded factors. The same argument gives (T10) for each single species with its own thermal occupation.
* For (T12) use \(d_a(P)=c_a(p)+\int_Q w_h(Q)G_a(P+Q)\). The instantaneous convolution with \(v\) cancels \(c_a\) up to the same errors by the one-species occupation estimate. The part with \(u\) uses only (T13), evenness in the frequency and radiality in the spatial continuum replacement. These properties hold for the **common** multiplier by (T8) and T2 applied to the sum. In particular the angular slope in (T15) is \(|p|r\asymp_a r\) for \(a/2\le|p|\le 2a\), and the cancellation of opposite increments uses only the fixed species' Fock modulus. In the estimate off this interval one may split at \(r=\min(1,a/4)\). Hence all three assertions of (T12) and the additional bounds there hold. The small changes of the thresholds \(g^b,\sqrt g\) under rescaling are by bounded factors, and the powers in (T15) are unchanged.
* High momenta in all arguments can still start above 4, since \(a\le2^{1/3}\). The constants at fixed nonzero radii are harmless even if a small transfer estimate requires a smaller fixed upper endpoint. The finite-mesh estimates in L4.1 are unchanged.

## V4. The finite Taylor polynomials for a fixed soft field

For each species use the doubled polynomial of D1 for its own \(G_a,c_a,\chi_a\), at the same hard Gaussian \(\xi\). The polynomial for (V11) is their half-sum. Conditional on \(\eta\) the following version of (D2) holds with constants uniform over soft fields satisfying (V9),
\[
 \begin{split}
 {\cal V}^{-1}\mathbb E_\xi R_{M,a}(\xi)
 &=2{\cal V}^{-1}\operatorname{Tr}G_ac_a
         -\tfrac12{\cal L}_{4,a}(w_h,w_h)+O_M(g^3),\\
 {\cal V}^{-1}|\mathbb E_\xi R_{M,a}''(\xi)[\eta,\eta]|&\lesssim_M g^3,\\
 {\cal V}^{-1}\mathbb E_\xi\left(\|\nabla_h R_{M,a}(\xi)\|_{w_h}^2+
                 \|\nabla_h R_{M,a}'(\xi)[\eta]\|_{w_h}^2\right)&\lesssim_M g^3 .
 \end{split}\tag{V16}
\]
As in D1 the spatial line cutoff is \(P_0\), with the negligible changes in the displayed leading terms allowed by P2.2. For the first line, the proofs D1–D4 need only the bounds just checked, \(0\le w_h\le2v\), and \(\int_q\sup_s |u|\lesssim g^{3/2}\). In the other two lines, averaging in \(\xi\) forces the two \(\eta\) labels to be opposites because all Gaussian transfers cancel in pairs and the differentiated hard labels cancel in the squared norm. Thus \( |\widehat\eta(Q)|^2\le C_z v_q\) by (V9) suffices with a logarithmic loss. In the two-circle calculation one may use Cauchy–Schwarz on the gradients of different species first. Only the estimate for identical species on each such pair of circles is needed.

Here is the detail on the logarithms in this argument. In D6 the cost is at most \(C_z g^{4-.69}\). For two crossing links a hard and a soft label cannot sum to zero. In D5 the single-pair unmarked case has soft cost \(C_z(g^{2+2b}+g^{5/2+b})\), and the no-internal-pair case costs \(C_z g^{5/2+b}\). These powers exceed 3. With a mark on the fused primitive circle of at least two pairs the estimates of D4 also have a strict power gain (at two pairs they give \(C_z(g^{7/2}+g^4P_0)\)). It remains to improve the soft restriction **only** for an unmarked primitive fused circle with at least three pairs. After removing the all-spatially-high part as in D4, use (D5) on spatial scales, allowing logarithms. The base row can be chosen spatially bounded in scale by a constant, since some spatial momentum is bounded by 4 and we first select the smallest scale. For three pairs the full high exponent is zero before the base, and at larger orders it is negative. Proper high exponents are nonpositive. The low exponents are at least one at every nonempty lower set. All pair transfers, including the prescribed one on fusing, are independent at fixed base. For the pivot assigned to the prescribed transfer of radius \(l\le g^b\), retain the D2 gain
\[
  \min(1,l/\min(d_i,\sqrt{d_i}))
       \le g^{b/2}\min(1,d_{\min})^{-1/2}.
\]
This reduces the low exponents by at most \(1/2\). Summing thus costs at most \(C_z g^{3+b/2}\). In applying this argument to \(\int v|H|\), include the phase of \(\overline H\) exactly as in D5. It does not affect the time sum at fixed transfers. These improvements absorb (V9)'s logarithm. This proves (V16) including the second line, where a mere bound by \(C_z g^3\) would not suffice.


## V5. Matrix estimates without a subgaussian law for the tilt

Work on one species, suppressing its index, with the notation \(J=G^{1/2}, A(f)=J iM(f)J\) from P2. Use the bands of P2 with energy distances to that species' sphere. In this section \(a,d,f\) as **band indices** denote the low sizes, and \(Q,R\) as high indices denote spatial radii. Use \(\vartheta=g^{3/2},\ \tau=g^{.755}\). The soft field \(\eta\) satisfies (V9)–(V10), and \(\xi\) is an independent hard Gaussian. The actual field \(\phi\) satisfies (V9)–(V10), so the hard difference \(\psi\) in (V14) satisfies them on a typical event by V2.1. We use no higher moment assertion for this difference.

### V5.1 Bare operators

For \(\xi\) all Gaussian estimates of P2.1 and P3 continue to hold as written. For the fields controlled just by (V9)–(V10), replace (P7) on low-low blocks by
\[
 \|A(\psi)_{df}\|\le C_z\sqrt{g/\min(d,f)} .
 \tag{V17}
\]
It holds for \(\phi\) as well. On low-high and high-high blocks the original (P7) holds, and (P8) holds throughout for \(\eta\).

To prove these assertions, subdivide the top low band and each high spatial band dyadically in time. With \(a_i=1\) or \(R^2\) there, use the scale \(D_i=\max(a_i,|t|)\) up to dyadic factors. On other low bands put \(D_i=a_i\). Thus \(\|J_i\|\lesssim1/\sqrt{D_i}\). A matrix between such pieces uses field time frequency at most \(C\max(D_i,D_j)\), also for cyclic differences. We may retain entire dyadic field shells meeting the allowed frequencies. By (V10) the supremum norm of the retained field is at most
\[
 C_z\sqrt{g\min(R_*,B)\max(D_i,D_j)},
\]
where \(R_*\) here is the larger spatial radius bound, at least one. Indeed the transfers have radius at most \(2R_*\) and the larger dyadic radii are suppressed by the exponential when \(R_*>B\). For the soft field replace \(\min(R_*,B)\) by \(g^b\). Multiply by the two \(J\) bounds and sum the logarithmically many pieces. This gives (V17), (P8), and the other assertions, in particular the high-high norm \(C_z g^{.16}\). The high-high argument works also for the empty dispersion as described after (V12).

The Hilbert–Schmidt bounds (P9) follow on squaring entries by (V9) and (P5) directly. In particular
\(\|A(\eta)_{di}\|_2\le C_z\sqrt{{\cal V}d}\,\tau\).
High-only traces and the reduction of the spatial cutoff in P2.2 still use just the high-high norm, polynomial bounds, (V9) with its large transfer tail, and T5.1. Thus that reduction is unchanged.

### V5.2 A time estimate for one fixed soft factor

We prove the substitute for probabilistic comparison in (P11) and (P23). Use the space-time measure of L4. If a map \(Y\) takes values in the space-time one-body space, \(Y(t)\) denotes its composition with evaluation on the time slice \(t\), with output norm now the spatial \(L^2\) norm. A band including its projection is understood when writing \(G_a,J_f\).

First,
\[
 \|J_f(t)\|\le C_z,\qquad
 Y=G_a iM(\eta) J_f\quad\Longrightarrow\quad
 \sup_t\|Y(t)\|\le C_z\tau/\sqrt a .
 \tag{V18}
\]
Both bounds hold with either of the diagonal factors conjugated. The first follows by Cauchy–Schwarz at each spatial label, since \(\int_\omega |G_f|\le C_z\). For \(f\ge a\) the second follows at once by \(Y=J_a A(\eta)_{af}\), the first bound and (P8). Consider \(f<a\). Here the input frequencies after \(J_f\) are bounded by \(C f\). If \(a=1\), split the output time frequencies as in V5.1. For an output time piece at scale \(D\) (\(D=a\) for \(a<1\)), the corresponding time-convolution kernel \(K_D\) of \(G_a\), acting in spatial \(L^2\), obeys
\[
 \int_{\rm time}\|K_D(t)\|\,dt\le C_z/D .
 \tag{V19}
\]
The time integral denotes \(\Delta\) times the finite sum. To verify this, for each fixed momentum the allowed frequencies are a bounded number of intervals in the cyclic list. On each, the multiplier \(G_a\) has supremum \(O(1/D)\) and total variation \(O(1/D)\). Indeed the resolvent difference identity bounds the difference on successive retained frequencies by \(C\vartheta/D^2\), and there are \(O(D/\vartheta)\) of them. Jumps at endpoints have the same allowance. By summation by parts and the direct size bound, the inverse time transform with normalization \(1/\beta\) is bounded by
\[
 C\min\big(1,1/(D\,\operatorname{dist}(t,\beta\mathbb Z))\big).
\]
At distance zero take the first bound. This estimate is uniform in spatial momentum, so it controls the spatial operator norm. Summing gives (V19). Only time frequencies of \(\eta\) up to \(C D\) are used, giving spatial and temporal supremum \(C_z\tau\sqrt D\) by (V10). Combining with the first bound of (V18) gives \(C_z\tau/\sqrt D\), proving (V18).

For the use of (P23) in P5 we now have the alternative
\[
 \sup_x\|(J_d i M(\eta)G_a)(\cdot,x)\|_2\le C_z\tau .
 \tag{V20}
\]
Here \(x\) is a space-time point. Apply (V18) to the adjoint, with \(f=d\), followed by spatial evaluation. The spatial support of band \(a\) has normalized volume \(O(a)\) by the shell count, so this evaluation costs at most \(C\sqrt a\).

Next, for \(d<a\) we claim exactly (P11),
\[
 \|A(\xi)_{da} A(\eta)_{af}\|\le C_z\sqrt{g}\,\tau/\sqrt{\min(d,f)}
 \tag{V21}
\]
typically, uniformly in the conditional failure probability at each allowed \(\eta\). Write \(X=A(\xi)_{da}, R=A(\eta)_{af}\). The product \(XR\) is a linear Gaussian matrix. By (P5) the input variance satisfies
\[
 \|\mathbb E_\xi R^*X^*X R\|
     \le C_z(g d/a)\tau^2/\min(a,f)
     \le C_z g\tau^2/\min(d,f).
\]
For the output use \(Y=J_a R\) as in (V18). Denote spatial and time modulation by \(U_q,U_s\), multiplication by the corresponding unit complex exponentials, with spatial compression where necessary. By the covariance and \(w_h\le2v\),
\[
 \mathbb E_\xi XR R^*X^*
 \ \le\ 2J_d\int_q v_q U_q
           \left(\int_s U_s YY^* U_s^*\right)U_q^* J_d^* .
\]
The inner sum is the time-diagonal multiplication by \(Y(t)Y(t)^*\). Indeed \(\beta^{-1}\sum_s e^{is(t-t')}=\Delta^{-1}{\bf1}_{t=t'}\), canceling the factor \(\Delta\) in kernel multiplication. Each diagonal value is bounded by \(C_z\tau^2/a\) times the projection onto the spatial support of band \(a\), by (V18). Integrating the translated projection costs at most \(C_z g a\) by (P5). With the outside factors the norm is at most \(C_z g\tau^2/d\). Now apply (U12) on the Hermitian dilation as in P2 step 2. For the reversed orientation take adjoints and use (V18) with conjugated multipliers. This proves (V21) without any distributional hypothesis on the fixed field. All ensuing typical events conditional on \(\eta\) have the probability bounds of P2 after averaging in \(\eta\).

### V5.3 The reference and the perturbed background

The comparison at the hard Gaussian reference \(\xi\) in (P13)–(P20) is unchanged. In particular all applications of (P6) there are to polynomials in the hard Gaussian alone. The proof of (P21) uses (V21) for one mixed product, and the bare operator and Hilbert–Schmidt estimates of V5.1 for the soft field. The other factors in that proof depend only on \(\xi\). Thus (P21) with the indicated gains holds in all three norms. For a low-high soft block we will use the additional bound, in the notation of (P18),
\[
 C_d={\cal A}(\eta)_{dH},\qquad
 C_d^0=A(\eta)_{dH},\qquad
 \|C_d-C_d^0\|\le C_z\tau\sqrt{g/d}.
 \tag{V22}
\]
The same bounds hold in reverse order. Indeed \(C_d^0\) vanishes unless \(d=1\) and the high radius is bounded (say by 8), by the support of the soft transfers. The triangular correction has cost \(C_z\sqrt{g/d}\,\tau\) since the soft edge begins on band 1. The term \(Y_{\xi,dH} A(\eta)_{HH}\) has the leading row bound \(C_z\sqrt{g m_R/d}\) at radius \(R\) by (P15), followed by the soft edge of norm \(C_z\tau/R\) on comparable high radii. The remainder from (P17) costs \(C_zg^{.66}\tau/\sqrt d\). These give (V22). In particular
\[
 \|C_d\|\le C_z\tau\left({\bf1}_{d=1}+\sqrt{g/d}\right)
              \le C_z g^{.505}.
 \tag{V23}
\]
We will not need (P22), whose kernel column estimate in the balanced proof uses a Gaussian comparison in \(\eta\).

The identities (P24) hold as written at \(e=\xi+\eta\), with \(\|\Omega_e\|\le2\) by (P21). For the two outside maps use directly
\[
 (T_e-T)_d=-C_d K_e J_H,
\]
and its column counterpart. The factor preceding \(J_H\) costs \(C_z g^{.505}\) in norm by (V23). In the first line of (P28) all terms with no such factor use just (P19) and (P26). With one such factor against \(T\) or \(T'\) on the opposite side use the kernel column or row of that opposite side in (P19), which costs at most \(C_z\). Against a high \(J_H\) or with two such factors use the high-high Hilbert–Schmidt estimate in (P26). The exponent \(.505-.345=.16\) proves the required gain. For the second line of (P28) use its proof up to the application of (P23). The latter is needed only for \(d<g^{.9}\) and \(a,j\ge g^{.9}\), including \(j=1\) in the application to a low-high block. Now (V20) followed by the operator bound \(C/\sqrt j\) gives
\[
 C_z\tau/\sqrt j\le C_z g^{.305},
\]
sufficient for the same proof. All uses of (P27) are the same shell-intersection estimates on the relevant sphere. This verifies (P28).

### V5.4 The hard variation

For (P29) the trace estimate follows from (P28) and \(\|K_\phi-I\|\le C_z g^{.16}\). In the Hilbert–Schmidt estimate first use the terms with \(T,T'\) instead of \(T_e,T'_e\). Their contributions to \(B_e(\psi)_{dH}\) or the reverse block have operator norm at most \(C_z g^{.16}/\sqrt d\) and Hilbert–Schmidt norm at most \(C_z\sqrt d\|\psi\|_2\). The former follows by the low-high and high-high bounds of V5.1, with the triangular and high corrections of \(\xi\) as in P5. The latter follows by (P19). Estimate the smaller endpoint band in Hilbert–Schmidt norm and the other in operator norm. When \(T_e-T\) or its counterpart occurs, use operator norm \(C_z g^{.505+.16}\) at that end by (V23) and the high-high bound on \(A(\psi)\), and (P28) in Hilbert–Schmidt norm at the other end. This proves (P29).

In place of (P30) use
\[
 \|A(\psi)_{ll}^2\|_2\le C_z g^{.245}\|\psi\|_2 .
 \tag{V24}
\]
For a block whose smaller endpoint has size \(s\), its Hilbert–Schmidt norm is bounded by \(C_z\sqrt{s/g^b}\|\psi\|_2\). Indeed this is the intersection argument *before* the restriction on sizes in (P27), or (P26) if one size is one. For each two-block product let the smaller sizes be \(s\le t\), relabeling the two factors. Use this Hilbert–Schmidt estimate on the block with size \(s\) and (V17) on the one with size \(t\), for a cost at most
\[
 C_z\sqrt{g/t}\sqrt{s/g^b}\|\psi\|_2\le C_z g^{(1-b)/2}\|\psi\|_2 .
\]
This proves (V24). The power is sufficient for (P31) and (P3), since it exceeds .06. The displacement argument in P6 is otherwise unchanged. In particular it is applied to the actual field \(\phi\) on the support of the cutoff, where no lower bound on a determinant is required.


### V5.5 The Taylor coefficients with a hard variation

In P7 the scalar bound (P32) and all tails in (P33) except the use of (P35) already follow. We replace (P35) as follows. For an arbitrary hard direction \(b_1\), write \(A_H=A(b_1)_{HH}\). For the preceding soft block \(C_d\) of (V22) we have
\[
 \begin{split}
 \|C_d K_\xi A_H\|_2&\le C_z(\tau/\sqrt d)\|b_1\|_2,\\
 \|C_d K_\xi A_H-C_d^0 A_H\|_2
     &\le C_z g^{.155}(\tau/\sqrt d)\|b_1\|_2 .
 \end{split}\tag{V25}
\]
The reversed expressions with the other soft block obey the same bounds. For \(C_d-C_d^0\) the second claim is immediate from (V22), (P26) and \(1/2-.345=.155\). For \(C_d^0\), its high endpoint is in \(P=\{4<|p|\le8\}\) and it is supported on \(d=1\). We have
\[
 \|P A_H\|_2\le C_z\|b_1\|_2,\qquad
 \|P(K_\xi-I) A_H\|_2\le C_z g^{.16}\|b_1\|_2 .
 \tag{V26}
\]
For the first estimate use the bounded column of \(P J_H\), by \(\int_t |G|\le C_z\) on this fixed spatial set. For the second it suffices that \(P(K_\xi-I)J_H\) has columns bounded by \(C_z g^{.16}\). To see this, write \(K_\xi-I=-(C_H+A(\xi)_{HH})K_\xi\), where \(C_H=G_H c\) is the diagonal counterterm of P2. One has
\[
 \|P C_H\|_2\le C_z\sqrt{\cal V}g,\qquad
 \|P A(\xi)_{HH}\|_2\le C_z\sqrt{{\cal V}gB}.
\]
The first follows from (T6) with the square of \(G\). The second is the variance calculation of (P9) with the endpoint in a bounded spatial set and \(\int_q v_q\lesssim gB\). Equivalently sum entries by (V9) on the typical Gaussian event. Multiply by the bounded \(K_\xi,J_H\). Now use (P6) on the hard Gaussian, with the geometric truncation of the inverse as explained after (P20). This proves (V26), including the reversed row estimate by taking adjoints. Since the bare soft block costs \(C_z\tau\), (V25) follows.

In the trace of (P33) with a high-high \(b_1\) edge and no other high-high edge, let the two adjacent soft edges have low endpoints \(d,f\). Use (V25) on the side with larger low size, say \(d\ge f\). The other soft edge in Hilbert–Schmidt norm costs \(C_z\sqrt{\cal V}\tau\sqrt f\) by (P21). Thus their product of bounds is at most \(C_z\sqrt{\cal V}\tau^2\|b_1\|_2\), as needed in (P34). All intervening inverse blocks are bounded, and the other soft factors cost \(C_z g^{.005}\) each in operator norm. For the term with exactly two soft edges the bare trace is purely imaginary by the real structure, as in P7.1. To gain at least \(g^{.01}\) in the telescoping sum for the difference from this trace, use (V25) as a unit, (P21) on the opposite soft edge, and the inverse comparisons for the remaining factors. When there is another high-high edge or the \(b_1\) edge is low-touching the original proof of (P34) does not need (P35).

We have now verified all replacements in (P3)–(P4). The analytic truncation P7.2 uses only the hard reference estimates and polynomial bounds on the inserted directions, so it holds for this choice of field as well. On exceptional events the polynomial and positive-log moment bounds in P1 follow from (V9) and Gaussian moments of \(\xi\). There are only one or two determinants. By taking the half-sum of their doubled expressions we obtain the same inequalities for \(R_*^{\rm det}\). In (P4) the scalar odd orders vanish on averaging over \(\xi\) at fixed \(\eta\). Apply (V16), then the square inequality in P1 to the linear direction and (V14) to the displacement cost. The leftover coefficient \(C_zg^{.05}\|\psi\|_2^2\) can still be absorbed since \(w_h\le Cg^{-.02}\). This proves (V15) by (V13).

**Numerical.** [multipliers.py](audit/multipliers.py) checks the time-kernel estimates, the temporal modulation identity and its variance bound, and the band powers used for (V21)–(V25).


## V6. The common screening factor and the coefficients

It remains to evaluate the right side of (V12) with (V15). We give the spin normalizations explicitly. The following three identities use the **same** \(v,w,W\) for all spins,
\[
\begin{split}
 p_0^*+{\cal V}^{-1}\sum_a\operatorname{Tr}G_a c_a
                  -\tfrac12\int_Q v_q\chi_*
   &=-\langle{\cal H}\rangle_F/V+O_\zeta(g^3),\\
 \tfrac12\int_Q[\log(1+v_q\chi_*)-v_q\chi_*]
   &=\rho_*g^2(R_*+I_{*,{\rm se}})+O_\zeta(g^3),\\
 \tfrac14\sum_a{\cal L}_{4,a}(w_h,w_h)
   &=\rho_*g^2(X+I_{*,{\rm v}})+O_\zeta(g^3).
\end{split}\tag{V27}
\]
Here \(I_{*,{\rm se}},I_{*,{\rm v}}\) denote the two components of \(I_*\) in (S3) by using in \(P_*\) the corresponding \(P_{\rm se},P_{\rm v}\) of Sections 7–8. The first line is the half-sum of the proof of (T16), by the contact identity and the thermal bounds after (V15). The sea exchange is the sum within species and \(v_0=0\).

For the second, the frequency quadrature in T4 uses nonnegative decreasing thermal responses after the time-step replacement, preserved under the sum. Replacing each occupation by its sea costs \(O_\zeta(\vartheta)\) in \(L^1(ds)\) for the bubble, and the static bound and the integral of \(v\min(1,v)\) have the same powers as before. The cutoff changes also work by the lune volumes at the fixed radii. At zero temperature with free dispersion write \(r=|q|,\ s=ru\) for \(s>0\). The response and its linear correction due to the change of dispersion are
\[
 \chi_{*,0}=\frac{L_*(r,u)}{\pi^2},\qquad
 \delta\chi_*=-\frac g{\pi^3}\,\frac12\sum_a P_{\rm se}(r/a,u/a).
 \tag{V28}
\]
Indeed in the doubled bubble, scaling the momentum by \(a\) and energy by \(a^2\) gives the factor \(a^3/a^2=a\). The dimensionless Fock perturbation then has coupling \(g/a\), so the linear term has no radius prefactor apart from the arguments. The \(L^1(ds)\) and supremum estimates of T4 for the response change and the error hold on summing. The quadratic remainder in the log uses the product of the two norms of the **sum**, with the same \(O_z(g^4)\) bound. Thus the zeroth term is \(R_*\) by the prefactor in U9.2, and the first variation uses the derivative \(-v W_0\) with \(W_0=(4g L_*/(\pi r^2))/(1+4g L_*/(\pi r^2))\). Equation (V28) gives precisely \(I_{*,{\rm se}}\) by the prefactor in U9.3. The integral below \(r=g\) obeys the same estimate by (P) at each fixed positive radius.

For the third line of (V27), expand each crossed trace by (T19) and T5.1. The two-changed term obeys \(O_\zeta(g^3)\) using (T13) for the common screening and the single-species gap surfaces for the four propagators. Specifically, the improvement for the smallest two gaps uses the same \(C d^2/r\) intersection measure at any fixed positive radius. Peripheral regions in T5.1 and the all-high cancellation are unchanged. For \({\cal L}_{4,a}(v,v)/2\), the zero-temperature opposite-gap integral in T5 has factor \(a^{9-4-2}=a^3\) at free dispersion after rescaling all momenta. The thermal, multiplier and dispersion corrections are within the same \(O_\zeta(g^3)\) by (S),(E) of the notes at scaled thresholds and the estimates of T5. Thus the exchange contribution to (V27) is \(\rho_*g^2 X\sum_a a^3/2=\rho_*g^2 X\).

In each mixed term the frequency integrand for the bare pair of lines after (T19) is the single-species \(V_{1,a}\). All estimates (T10),(T20) concern that species. In the replacements of \(W\) in T5 the frequency derivative bound follows from the sum of nonnegative responses, and the absolute thermal errors add. The relative change from dispersion in each positive summand, excluding the negligible gaps less than \(g^{10}\) as in T5, gives the same relative bound for the sum. Hence the mixed term is given with the errors of (T21) by the free expression
\[
 \int_q\int_{\mathbb R} v_q W_0(q,s)
                    V_{1,a}(q,s)\frac{ds}{2\pi},\qquad
 V_{1,a}(q,ru)=-\frac g{2\pi^3}P_{\rm v}(r/a,u/a)
\]
with the full outer Coulomb multiplier. For the inner scaling there are two momentum integrals, one Coulomb factor and two gap denominators, giving \(a^{6-2-4}=1\). The normalization of (T21), with the common \(W_0\), gives \(I_{*,{\rm v}}\) in the half-sum, with a plus sign after the subtraction of the two mixed terms. This proves (V27).

Substitute (V27) into (V12) and (V15). We get precisely (L3) with \(\mathcal B=\rho_*g^2(R_*+X+I_*)\) and the two chemical potentials of S4.1. Its transfer to arbitrary prescribed spin populations is the localization of S4.1, including its tangent for an asymptotically empty species. The pressure argument above has replaced the use of (S11). It follows that (V1) holds. Using S3 for the upper bound and the fixed-radius expansion (S3) proves (V2), with the box limit first and no change in the bare interaction.

**Scope.** The finite checks for the alternative cutoff in V2.2 use (V6a). Its application to the model and the fixed-field estimates are written proofs. The finite matrix and frequency checks cited in the balanced proof still apply where their hypotheses are used. This proof also works with two equal radii and avoids the use of the convex comparison theorem for general subgaussian laws in that case.


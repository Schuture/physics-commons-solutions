# A polynomial evaluator at logarithmic harmonic degree

**Proved analytically.** This theorem allows order-one variations of the covariance between sites of a centered detector. Under strict spin inequalities, any fixed inverse polynomial accuracy in the conditional Haar mean square costs polynomial time. Direct enumeration of all order-$\log m$ tensors would cost quasipolynomial time. Instead we contract quadratic exponentials exactly, allowing only boundedly many higher-order factors. See [fixedplane.md](fixedplane.md) for applications.

## 1. Hypotheses

Use $h\asymp m$ modes, $n\asymp m$ even photons, $B_m=n(1+n/h)/m\to B>0$, $D=D_n(h)$. Consider
\[
     L(V)=D\operatorname{tr}(M V\tau V^\dagger),\qquad
         M=\Pi_n\nu\Pi_n/p_n,\quad \nu=\bigotimes_i\nu_i,\quad
         p_n=\operatorname{tr}\Pi_n\nu.
\]
$V$ is Haar on $h$ modes with its Fock action. $\tau$ is a trace-one projector on a sector of a pair exponential. Write $p_\tau(J),p_M(J),p_F(J)$ for the spin weights of [twocopy.md](twocopy.md) in dimension $h$. Assume the following.
* Each $\nu_i$ is a density matrix with $\operatorname{tr}\nu_i a_i=0$ and $\operatorname{tr}\nu_i e^{\epsilon N_i}\le C_0$ for fixed $\epsilon>0$, where $a_i$ annihilates and $N_i$ counts at the site. A positive fraction have probabilities bounded below by a positive constant on two consecutive numbers. On a positive fraction also require
\[
         1-|\operatorname{tr}[\nu_i^{\otimes2}\Gamma(U_0)]|
                                      \ge c\|U_0-I\|^2
\]
for every two-color unitary $U_0$. Use $p_n\ge m^{-P}$ for some fixed $P>0$.
* With $n_i=\operatorname{tr}\nu_i N_i,\ \zeta_i=\operatorname{tr}\nu_i a_i^2$, assume
\[
             C_m=m^{-1}\sum_i(n_i+n_i^2+|\zeta_i|^2)\to C,
                           \quad B\le C<2B.
\]
There are $b>1/B-1/C$ and $c_0>0$ such that $p_\tau(J)\le m^P e^{-bJ^2/m}$ through $J\le c_0m$. For every fixed $c>0$ assume that for some $b_c>0$
\[
          \max_{J\ge cm}p_\tau(J)\le e^{-b_c m},\qquad
          \max_{J\ge cm}p_\tau(J)p_M(J)/p_F(J)\le e^{-b_c m}.    \tag{1}
\]
* The one-site matrix entries and pair data are accessible as in Section 5.

**Conclusion.** For any fixed $A>0$ one can evaluate $L_*(V)$ in polynomial time with $\mathbb E_V|L_*-L|^2\le m^{-A}$ for sufficiently large size. Uniform hypotheses give uniform bounds. The estimates do not require recognizing good spectra in the algorithm. They are conditional results, and depend on the Haar assumption for the rotation after fixing the detector factors.

## 2. Exponential accuracy in degree

Write $M^{[d]}$ for the sum of harmonic projections through labels $(j,j)$ with $j\le d$ in [rectangular.md](rectangular.md) using all $h$ modes. First we show that $d=\lceil K\log m\rceil$ for sufficiently large fixed $K$ gives
\[
       \mathbb E_V|D\operatorname{tr}[(M-M^{[d]})V\tau V^\dagger]|^2
                                                    \le m^{-A-2}. \tag{2}
\]
For any Hermitian sector operator $H$ define $f_H(z)=\sum_J p_H(J)P_J(\cosh z)$ as in [harmonics.md](harmonics.md), including signed operators in the bilinear spin weights. Put $w=\tanh^2(z/2)$. We have
\[
          f_H(z)=\cosh^{2n}(z/2)\sum_{j\le n}
                        c_j(H) w^j G_{n-j,n-j,h+2j}(w),          \tag{3}
\]
where $G$ is (5) of rectangular.md and
\[
            c_j(H)=\binom n j^2
             \|\operatorname{proj}_{\mathcal H_{jj}}\mathcal R_j H
                                                    \|_{\rm HS}^2 .
\]
Here $\mathcal R_j=(E^*)^{n-j}$ is particle reduction. The nonnegative coefficients and the rule retaining exactly $j\le d$ for $H^{[d]}$ follow from (5)–(6) there. The identity has polynomial interpretation at zeros of the cosh.

For real small $\lambda$,
\[
                 f_M(\lambda)\le m^{2P}
                        e^{m(C_m\lambda^2/4+O(|\lambda|^3))}.     \tag{4}
\]
Indeed dephase both color totals of $\nu^{\otimes2}$ before testing with $\Gamma(e^{\lambda\sigma_x/2})$. Every diagonal sector contributes nonnegatively. Commuting the phases to the test gives a product of traces with phase-conjugates of this positive matrix. The centered hypothesis makes the first derivatives zero, and the variance of the hopping generator is $(n_i+n_i^2+|\zeta_i|^2\cos(2\theta))/2$ where $\theta$ is the relative phase. Exponential number moments bound third derivatives since the generator norm is at most half the two-color total. By (3) of twocopy.md at $\lambda=2J/[m(C+\sigma)]$, for any small fixed $\sigma>0$ we have
\[
                  p_M(J)\le m^{C_1} e^{-J^2/[m(C+\sigma)]}
                                         \quad(J\le c_\sigma m) .\tag{5}
\]
We prove the same for $|p_{M^{[d]}}(J)|$ with polynomial power independent of $K$.

At real small $w\ge0$ take $z=2\operatorname{atanh}\sqrt w$ in (3). Through $j\le d$ the cosh power times the flat factor has log $mB_m w+O(mw^2+(1+d)w+1)$ by (7) of rectangular.md, uniformly since the saddle stays in a compact set. Positivity and (4) give, for each small fixed $\sigma_1>0$ and $0\le w\le c_{\sigma_1}$,
\[
        \sum_{j\le d}c_j(M) w^j
                        \le C' m^{2P}\exp[m(C-B+\sigma_1)w].     \tag{6}
\]
Now use the same flat estimate for complex $z=\lambda+i\theta$ small, applying (6) at $|w|$. Since $w=z^2/4+O(|z|^4)$ and $2n\log\cosh(z/2)=nz^2/4+O(m|z|^4)$, this gives
\[
        |f_{M^{[d]}}(\lambda+i\theta)|
          \le C'm^{2P}\exp[\tfrac m4((C+\sigma)\lambda^2-c_1\theta^2)] .
                                                                    \tag{7}
\]
Indeed the coefficient of $\theta^2$ tends from above to $C-2B<0$ with vanishing allowances. Take a sufficiently small fixed rectangle $|\theta|\le\theta_0,\ |\lambda|\le\lambda_0$. On $\theta_0\le|\theta|\le\pi$ the flat trace on $h+2j$ modes with counts $n-j$ in (3) costs $e^{-cm}$ by the proof of (8) of rectangular.md, since the reference unitary has off-diagonal modulus bounded away from zero. Reduce $\lambda_0$ for the perturbation. The remaining factors $c_j(M)\sinh^{2j}(z/2)$ cost $\exp[O_K(\log^2m)]$ by $c_j(M)\le\binom nj^2$. Apply the contour of Section 3 in twocopy.md with $\lambda=2\max(J,1)/(m(C+\sigma))$. The Cauchy kernel costs a polynomial times $e^{-\lambda J}$, giving (5) for the projected part through a sufficiently small linear cutoff. At every spin, $|p_{M^{[d]}}(J)|/p_F(J)\le\exp[O_K(\log^2m)]$ by the proof of (4) of rectangular.md, since changing factorial arguments by $O(d)$ costs $O(d\log m)$ in log and the spin projector has rank $D^2p_F(J)$.

The original transform $f_M$ satisfies (7) as well, with the same type of far estimate. Here details of the complex-angle bound matter. Extract the two color numbers on each side of $\nu^{\otimes2}$ with four independent Fourier integrals. At $\lambda=0$ each site has unitary test $U_0=\operatorname{diag}(e^{i\phi_i})e^{i\theta\sigma_x/2}\operatorname{diag}(e^{i\psi_i})$. If $|\theta|\ge\theta_0$ through $\pi$, or the combined phases $\phi_i+\psi_i$ are away from zero at small $\theta$, the unitary loss hypothesis on a positive fraction gives $e^{-cm}$ for the product. This persists for sufficiently small $|\lambda|$ by the uniform moment bound. Near alignment the matrix is a diagonal phase times the exponential of $(\lambda+i\theta)$ times a phase-conjugate of $\sigma_x/2$. In the log modulus the linear real derivative is zero by centering, and the quadratic in $\lambda$ is half the hopping variance. The imaginary variables have quadratic minus half the variance of their joint Hermitian generator, strictly negative definite after averaging by the unitary loss hypothesis. There is no real mixed term in $\lambda,\theta$ by the real variance. Mixed terms of $\lambda$ with diagonal phases vanish because in the product with a number operator one color still has zero one-point function. The exponential moment bounds give uniform third derivatives. Integrate the bounds and divide by $p_n^2$, proving (7) for the original transform.

For the applications, positive geometric distributions supported on strictly positive counts have the unitary loss property by the site argument in Section 1 of displacement.md. For (2) in recenter.md at any nonzero finite clicked amplitude the state is strictly positive on each finite number subspace by Section 1 of opposite.md. Its support therefore projects onto each such space. This holds also for the tensor product. Since the color operation preserves total, equality would require scalar action on every number sector with the same scalar, implying $U_0=I$ from vacuum and one particle. The variance of every nonzero Hermitian generator is positive by the same reasoning. Taylor and compactness give uniform loss on any compact interval of nonzero field magnitudes and all phases.

By (2) of harmonics.md, (2) here has signed summands $p_\tau(J)[p_M(J)-p_{M^{[d]}}(J)]/p_F(J)$. Use (1) and the all-spin estimate at $J\ge cm$. For $T_0\sqrt{m\log m}<J<cm$ apply (5) and its projected version together with $p_F(J)^{-1}\le m^{C_3}\exp[(1/B+\sigma)J^2/m]$ by Stirling for small enough $c$. Take $\sigma$ so $b+1/(C+\sigma)>1/B+\sigma$, then $T_0$ sufficiently large for the prescribed error, independently of $K$. For lower spins invert the **difference** on the preceding contour. Above angle $T_1\sqrt{\log m/m}$ in modulus use (7) and the far bounds for both functions, taking $T_1$ sufficiently large after $T_0$ to cover the polynomial factors including $1/p_F$. Below that angle $|w|\le T_2\log m/m$. In (3) the difference consists of the terms $j>d$. Since all $G$ coefficients are nonnegative, evaluation at $w_0=2T_2\log m/m$ bounds the absolute difference by
\[
         2^{-d}|\cosh(z/2)|^{2n} f_M(2\operatorname{atanh}\sqrt{w_0}).
\]
This is $2^{-d}$ times a fixed polynomial by (4). Choose $K$ large enough last. This proves (2).

## 3. Low-order tensors without enumerating them

Use two sets of independent variables $X,Y$ and the factorial norm on polynomials, with squared norm of $X^\gamma Y^\delta$ equal to $\gamma!\delta!$ and different monomials orthogonal. Identify bidegree $(j,j)$ in the normalized monomial basis with matrices on $\operatorname{Sym}^j$. The generating polynomial of an $n$-sector matrix $H$ is
\[
                        \operatorname{tr}H e^{a^\dagger X}e^{Y a}.
\]
Its bidegree $(j,j)$ part represents $\binom nj\mathcal R_j H$ up to transpose, by the annihilation formula or testing on coherent powers. Use the same convention for both matrices. Harmonic projection is onto the kernel of $\mathcal D=\sum_i\partial_{X_i}\partial_{Y_i}$. The projected squared norm is $c_j(H)$ in (3).

For real phase $\phi$ define $B_i(X_i,Y_i;\phi)=\operatorname{tr}\nu_i e^{i\phi N_i} e^{a_i^\dagger X_i}e^{Y_i a_i}$. The bidegree $(j,j)$ part of
\[
          \frac1{p_n}\int e^{-in\phi}\prod_i B_i(X_i,Y_i;\phi)
                                                 \frac{d\phi}{2\pi} \tag{8}
\]
represents $\binom nj\mathcal R_j M$ since the selected bidegree preserves total number. Near zero phase, with $B_{i0}=B_i(0,0;\phi)$ bounded away from zero, write
\[
                   B_i=B_{i0}[e^{Q_i(X_i,Y_i)}+D_i(X_i,Y_i;\phi)] .
\]
Use as $Q_i$ the homogeneous quadratic at phase zero, $n_iX_iY_i+(\bar\zeta_i X_i^2+\zeta_i Y_i^2)/2$. The error $D_i$ has zero constant term, linear and quadratic coefficients $O(|\phi|)$ by centering and exponential moments, and uniformly bounded fixed higher coefficients.

In (8) on $|\phi|\le m^{-0.45}$ keep products with at most a fixed $k_0$ of the $D_i$ terms, using the quadratic exponential at every other site. On the rest of the circle use zero. Extract bidegrees through $d$ and project on the harmonics. If $\widetilde H_j$ are the resulting tensors and $H_j$ the corresponding exact ones, then for any fixed $A_1$, choosing $k_0$ sufficiently large at fixed $K$ gives
\[
                  \|\widetilde H_j-H_j\|^2
                    \le m^{-A_1}(m/d)^j,\qquad j\le d.            \tag{9}
\]

Indeed use a weighted factorial norm giving the homogeneous part of total degree $r$ squared-norm weight $\delta^r$, $\delta=\sqrt{d/m}$. Disjoint variable sets have multiplicative norms. The normalized one-mode coefficients of total degree $r$ are bounded by $C_4^{r+1}$ uniformly in phase. For powers $p,q$ summing to $r$, Cauchy–Schwarz in the density matrix after commuting the phase gives the bound
\[
   \left[\operatorname{tr}\nu_i\binom{N_i}p\
                    \operatorname{tr}\nu_i\binom{N_i}q\right]^{1/2}.
\]
Apply the binomial theorem within the exponential moment bound. The quadratic exponential has a bound of the same form by the exponential series. For $|\lambda|\le m^{0.1}$ and $|\phi|\le m^{-0.45}$, by orthogonality to the constant term and the squared triangle bound on the rest,
\[
       \|e^{Q_i}+\lambda D_i\|_\delta^2
          \le1+C_5[\delta^2+|\lambda|^2(\delta|\phi|^2+\delta^3)] .
\]
The product has squared norm at most $e^{C_6d}$ since $m^{1.2}(\delta m^{-0.9}+\delta^3)=o(1)$. The product of the $B_{i0}$ costs at most one. Cauchy in $\lambda$ bounds the omitted terms at $\lambda=1$ by $2e^{C_6 d}m^{-0.1(k_0+1)}$ in weighted norm. Selecting degree $2j$ in ordinary norm costs $\delta^{-j}$.

Off this phase interval, each monomial through degree $2d$ uses at most $2d$ nonconstant factors. The remaining product includes order $m$ sites with two consecutive atoms uniformly positive, giving modulus $\le\exp(-cm\phi^2)$ for $|\phi|\le\pi$ by the elementary characteristic function bound. The monomial count and coefficient costs are $\exp[O_K(\log^2 m)]$. Thus this region is negligible to every power. Include $p_n^{-1}\le m^P$ and use contractivity of harmonic projection. This proves (9).


## 4. Error amplification by the input

For the input tensors use the same convention with $\tau$ or $V\tau V^\dagger$ in place of $M$. By (3) with real $w=d/m$,
\[
                          c_j(\tau)\le m^{C_7}(m/d)^j
                                                   \quad(j\le d). \tag{10}
\]
Indeed all terms are nonnegative and $G\ge1$. Since $P_J(\cosh z)\le e^{Jz}$ for $z\ge0$, the input spin bound in Section 1 implies $f_\tau(2\operatorname{atanh}\sqrt{d/m})\le m^{C_7}$ by completing the square at $J=O(\sqrt{md})$, using (1) past $c_0m$. The exponent may depend on $K$.

The harmonic term in the estimator is the Hilbert–Schmidt pairing of $\widetilde H_j$ with the projected input tensor for $V\tau V^\dagger$, multiplied by
\[
                     D/D_{n-j}(h+2j).
\]
Indeed the projection factor of (2) of rectangular.md is $1/\lambda_{jj}(n-j)$ and $\lambda_{jj}(n-j)\binom n j^2=D_{n-j}(h+2j)$. Schur orthogonality in $\mathcal H_{jj}$ makes the mean square error from (9) the sum over $j\le d$ of
\[
       \left[\frac{D}{D_{n-j}(h+2j)}\right]^2
      \frac{\|\widetilde H_j-H_j\|^2 c_j(\tau)}
                           {D_j(h)^2-D_{j-1}(h)^2}.
\]
For these logarithmic degrees the dimension square root is comparable to $h^j/j!$ and $D_{n-j}(h+2j)/D$ to $[n(h+n)/h^2]^j$, by shifting factorials with $O(d^2/m)=o(1)$ log error. Using (9)–(10) the sum is at most
\[
         C_8 m^{-A_1+C_7}\sum_{j\le d}
                           [(j!/d^j) B_m^{-j}]^2 .
\]
The sum costs only a fixed polynomial since $j\le d$. Taking $A_1$ large and combining with (2) proves the desired error for the formal evaluator. The order of choices is the degree constant $K$, then $A_1$, then $k_0$.

## 5. Polynomial computation

We describe the contractions explicitly, including how to implement (8). It suffices that the one-site number matrix elements through any polynomial cutoff be computable to $b'$ bits of absolute accuracy in time polynomial in $b'$ and the size, and that the sector pair matrices be similarly accessible, bounded in operator norm and with unnormalized sector norm at least $2^{-m^{C_9}}$ for a fixed $C_9$. For the latter one can rescale the largest singular value to one, giving squared norm at least $\binom n{n/2}2^{-n}$ by the top term. In the applications the original matrices either have unit top singular value or are bounded below by a fixed positive constant in the estimates. The positive geometric states have elementary number entries. For the one-mode states of recenter.md use the coherent kernel of the displaced thermal operator from (2) there,
\[
       t\,\exp[-t|\mu|^2+t(\bar z\mu+\bar\mu w)+a\bar z w],
\]
subtract the coherent kernel $R_i\exp[-|\mu_0|^2+\bar z\mu_0+\bar\mu_0w]$, divide by $1-R_i$ and extract coefficients with the square-root factorial factors. Here $\mu,\mu_0$ denote the two displacements there and $a=1-t$. The field norm may be assumed polynomially bounded, as follows already from the empirical second moment condition in that application. The denominator is bounded away from zero.

The scalar $p_n$ is the $n$th coefficient of the product of one-site number generating functions, requiring only degrees through $n$. For the small arc in (8) one may equivalently expand each difference using
\[
                        B_{i0}D_i=B_i-B_{i0}e^{Q_i},
\]
avoiding division by any complex scalar. Truncate the number phases in $B_i$, including $B_{i0}$, to frequencies up to $m^3$. These frequencies are nonnegative by construction. In the normalized coefficient bound of Section 3 the omitted part gains $e^{-c m^3}$ for degrees through $2d$, by using the exponential moment on the omitted tail in at least one factor of Cauchy–Schwarz. For clarity, write the trace as a sum over initial occupation $l$ and final occupation $l+p-q$ after the monomial, with $\nu_{l,l+p-q}$ and the phase of the latter occupation. The matrix element is bounded by the geometric mean of the two diagonal probabilities, and the annihilators supply the two binomial factors. Omitted frequencies have both indices above $m^3-2d$. The norm estimates above, or the elementary $\exp[O_K(\log^2 m)]$ bound at the retained degrees and fixed $k_0$, absorb the errors. The harmonic pairing and normalization cost at most $\exp[O_K(\log^2 m)]$ on unit sector states before the $p_n$ divisor. This latter bound follows directly from $c_j(\tau)\le\binom n j^2$ and the factorial ratios. Integrate each Fourier monomial on the arc by the elementary sine formula, using the arc length at frequency zero. The number of frequencies is $O(m^4)$.

There are $O(m^{k_0})$ choices of exceptional sites and at most $(2d+1)^{2k_0}$ monomials in their two variables through the required degree. For each, the remaining generator is an exponential of a quadratic form in the site variables, multiplied by the exceptional monomial and scalar number polynomials. When expanding the difference formula one either uses the truncated $B_i$ as a polynomial in the exceptional variables or returns that quadratic exponential to the other sites. We give details of evaluating its pairing with the input harmonic so that no list of size $m^{\log m}$ is required.

* At bidegree $(j,j)$ the harmonic projection is a linear combination of $(X\cdot Y)^l\mathcal D^l$, $0\le l\le j$. Its coefficient at zero is one and the coefficient at $l+1$ is that at $l$ divided by $-(l+1)(h+2j-l-2)$. This follows by applying the Laplacian and the raising-lowering commutator of rectangular.md. The resulting polynomial is harmonic and the change is divisible by $X\cdot Y$, so the projection is orthogonal. In the pairing, move all raising factors across as lowerings. It suffices to apply $l$ internal contractions on both sides and then take their ordinary factorial pairing.
* The input tensor before projection is a fixed-sector coefficient in the normal generating function of a squeezed ket and bra. With independent scalar factors $u_1,u_2$ on their pair matrices, use the coefficient of $u_1^{n/2}u_2^{n/2}$ and divide by the unnormalized sector norm squared. The matrices are the rotated pair matrix and its conjugate. The function before coefficient selection is an exponential of quadratics with Gaussian contractions. For example in Bargmann variables $z$ the ket is $e^{u_1 z^t G z/2}$, the annihilation exponential translates $z$ by the source vector, and the creation exponential multiplies by $e^{X\cdot z}$. Pair with $e^{u_2\bar z^t\bar G\bar z/2}$ by the normalized complex Gaussian integral. This proves the assertion including all cross terms.
* Use two scalar degree markers on each of the two tensors for selecting bidegree $(j,j)$, before any contractions. To generate the internal contractions apply $\exp(s\mathcal D)$ on each side with its own marker and take order $l$, multiplying by $l!$. Pair corresponding variables across the two polynomials by $\exp(\sum_i\partial_{X_i}\partial_{X'_i}+\partial_{Y_i}\partial_{Y'_i})$ evaluated at zero (conjugate coefficients on one side). This is exactly the factorial pairing. Supply the exceptional monomial by derivatives in at most $2 k_0$ linear sources, evaluated at zero. All contractions together are a single formal Gaussian with symmetric covariance matrix $V_0$ encoding the indicated pairs, including the Bargmann pairing. For an exponential of a quadratic $\frac12 x^t H_0 x$ and linear part $b_0^t x$ its evaluation is
\[
     \det(I-V_0H_0)^{-1/2}
        \exp\big(\tfrac12 b_0^t(I-V_0H_0)^{-1}V_0 b_0\big).
\]
This follows by ordinary real Gaussian integration for positive covariance and small symmetric $H_0$, then polynomial identity in the entries for each coefficient. Quadratic terms are marked by degree or pair variables, so the inverse has the identity constant term. Equivalently give a temporary marker to each quadratic occurrence, specializing it at one through the maximum possible number of occurrences $O(n+d)$. The displayed expression is evaluated as a formal series with the square root of constant term one.

Thus the number of scalar variables is fixed even when $d=K\log m$. All truncation orders are polynomial. Determinants and inverses use polynomial-size matrices and ordinary truncated polynomial arithmetic, for instance trace-log and the geometric series. For precision, each expanded monomial uses at most polynomially many input coefficients, factorials and inverse integers of polynomial argument, with at most exponentially many in a polynomial such terms including differentiation. Truncated intermediate series have the same bound by their explicit sum and power formulas. All coefficients and their first perturbation bounds cost $2^{\operatorname{poly}(m)}$ on input balls of polynomial radii, allowing also the two stated normalization bounds. Computing the sine, number entries and roots to polynomially many bits with polynomial guard bits therefore suffices for any inverse polynomial absolute error. One may clip or use zero if the norm or probability denominators are smaller than half their assumed bounds. This finishes the algorithmic proof.


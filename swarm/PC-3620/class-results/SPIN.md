# Sixth power up to logarithms for three Maxwell pairs

**Theorem 29 (proved).** In the three-dimensional Maxwell problem with \(0<\delta\le1/2\), suppose the permittivity has at most \(N\ge1\) nonconstant Fourier pairs. In mid-gap variables put \(\kappa=\max |q|\) over the occupied frequencies, with zero used for a constant. Then
\[
  w\le F_N\delta^4 \min\big(1,(\kappa+\delta)^4\big),
      \qquad K=10^{20}(2N+1)^{100},\qquad F_N=K^{10^{25}}.          \tag{Z1}
\]
In particular for \(N\le3\), with no bound at all on the frequencies, one has
\[
                   w\le F_3 M_{10002}\delta^6\log^{194}(2/\delta)    \tag{Z2}
\]
with \(M_j\) from Theorem 27 at \(h=1/4\). If using only the elementary period estimate in W.6 of [PATHS.md](PATHS.md), the same proof gives \(w\le10^{100}F_3\delta^5\) without logs or \(M_{10002}\).

**Idea.** For small frequencies the first polarization correction is a skew matrix describing the turning of a frame. It can be divided by the free energy difference with no small-divisor loss. For nearly opposite transfers a cancellation permits the next correction to leave only a matrix remainder of size \(O_N(\delta^2(\kappa+\delta)^2)\). We work to first order in *that entire remainder*, retaining high orders in the scalar problem. Products of two remaining matrix perturbations are the only obstacle to ordinary scalar commutation at the same momentum. Discarding those products during the calculation, then estimating them in the final commutator, squares the size of the remainder. The resulting cutoff acts as the identity on one central label, so W.3–W.4 of PATHS.md apply. All statements through Z.6 are **proved**.

## Z.1. Local symbols for the electric problem

The constant case gives no gap by a plane wave. If \(\kappa>K^{-8}\), (Z1) follows from Theorem 18 of [FLUX.md](FLUX.md). If \(\delta\ge K^{-10^{20}}\), use \(w<2\) and \(\min(1,(\kappa+\delta)^4)\ge\delta^4\). Thus we take
\[
              0<\kappa\le K^{-8},\qquad \delta<K^{-10^{20}}.
\]
Use \(b=1/K,\ a=b/1000\), and W.1 of PATHS.md. Choose a unit \(e\) such that
\[
                     |e\cdot q|\ge100 b|q|\quad(q\in\mathcal Q_{10}).
\]
Uniform spherical height gives this since the number of words of order at most 10, counted as distinct transfers, is at most \((2N+1)^{10}\). At \(|p-e|\le b,\ |x|\le a,\ 0\ne q\in\mathcal Q_{10}\), for \(P=p+xe\) we have
\[
       |2P\cdot q|\ge150 b|q|,\qquad
             |d_q(p)|\ge100 b|q|,\qquad d_q(p)=2P\cdot q+|q|^2 .    \tag{Z3}
\]
Use the exact shell operator \(H(x)\) from (W4). We will construct an operator \(X(x)\) on the shell for each real \(x\), with both indices supported in \(p\cdot e>1/2\), that is the identity on vectors at \(p=e\), and satisfies
\[
      \|X(x)\|\le2,\qquad
       \|[H(x),X(x)]\|\le K^{10^{18}}\delta^4(\kappa+\delta)^4 .     \tag{Z4}
\]
Here and in the construction all bounds are uniform in \(x\). The choice of transverse orthonormal frames at a real \(x\) is immaterial for (Z4). We conjugate back to the frames of W.1 before using (W7).

For local calculations take the smooth two-column frame \(U(P)\) with first column \((P\times v)/|P\times v|\) for a fixed unit \(v\perp e\), and second column \(\widehat P\) crossed with the first. A coefficient \(B_q(p)\) acts from the label \(p\) to \(p+q\). We suppress \(x\). For a symbol supported on shifts in \(\mathcal Q_j\) use the maximum of the block norms of its coefficients and of their \(p\)-derivatives through the indicated order. For the local formulas the variable \(p\) varies continuously before evaluation on the discrete set.

Use a formal contrast variable \(z\), working modulo \(z^8\). On the shell take the first seven orders in the actual series in W.2,
\[
                    T=T_0+\sum_{j=1}^7 z^j T_j,\qquad
                     T_0=(|P|^2-1)I_2 .
\]
On setting \(z=\delta\) the full series tail has norm at most \(2\delta(10\delta/b)^7\). In the neighborhood used for the cutoff, every path of at most seven transfers stays inside the shell. Thus intermediate components in the eliminated space on such a path are exclusively longitudinal, and the free inverse there is \(-1\). In particular locally
\[
 \begin{split}
    T_{1,q}&=-v_q U(P+q)^{\mathsf T}U(P)=L_q+R_q,\\
    L_q&=-v_q I_2,\qquad R_q=-v_q B_q,\quad
                B_q=U(P+q)^{\mathsf T}U(P)-I_2 ,\\
    \|T_{j,q}\|_{C^{16}}&\le K^{1000}\kappa^2\qquad(2\le j\le7).
 \end{split}                                                       \tag{Z5}
\]
Here \(v_q\) denotes the scalar Fourier coefficient. For the last inequality the first and last transfers on each path have overlaps between longitudinal and transverse frames. Each overlap vanishes at zero shift, hence costs \(O(\kappa)\), also with derivatives. The interior factors are bounded smooth overlaps. We give explicit allowances for these estimates and all subsequent bounds in Z.5.

Take a scalar cutoff \(\chi\) equal to 1 on \(|p-e|\le b/40\), zero on \(|p-e|\ge b/20\), between zero and one everywhere. An explicit choice interpolates as a function of squared radius between the two squared thresholds by the normalized integral from the rescaled argument to 1 of \(u^{30}(1-u)^{30}\). Write \(X_0=\chi I_2\). All symbols used below on \(|p-e|\le b/5\) are given by their local formulas. Any term of degree at most 7 involving \(X_0\) consists of walks of at most seven initial transfers through a point of its support. The same is true on expanding the coefficient of a generator recursively, because it uses entries of that degree with the same endpoints. Thus all required labels and even the segments of the short translations used to bound finite differences lie in \(|p-e|< b/5\), where \(\big||p|^2-1\big|< b\). One may take the generators to be zero outside a somewhat larger patch of radius \(b/4\) or whenever an endpoint leaves the shell. These choices have no effect on the formal coefficients of the corrected cutoff or on commutation through degree 7. The argument is the local multiplication rule (H8) of FLUX.md. Smooth estimates are only on the smaller patch, with room for the short translations.

## Z.2. Two preliminary conjugations

Use the bracket \([S,T]=ST-TS\) and \(\exp(\operatorname{ad} S)\) as the truncated exponential of this derivation, with a positive power of \(z\) in the generator. It preserves products and has inverse given by the negative generator, by the binomial rule as in H.4 of FLUX.md. First apply \(\exp(z\operatorname{ad} S)\), with
\[
                         S_q=R_q/d_q\quad(q\ne0),\qquad S_0=0 .
\]
Here \(S_0\) denotes only the zero transfer of this generator. Equation (Z3) and the vanishing in \(B_q\) give a bounded smooth symbol. We have \([S,T_0]=-R\). The first-order coefficient becomes \(L\), the scalar convolution with constant symbols from (Z5), and the next coefficient becomes
\[
                        D=T_2+[S,L]+\tfrac12[S,R].
\]
We claim that for every shift \(u\) including zero,
\[
                         \|D_u\|_{C^{12}}\le K^{5000}(|u|+\kappa^2).
                                                                    \tag{Z6}
\]
To see the cancellation, write
\[
   B_q=B^1_q+O(|q|^2),\qquad
   B^1_q=((q\cdot\nabla)U(P))^{\mathsf T}U(P),\qquad
   s_q=B_q/d_q=\ell_q+O_K(|q|),\qquad
   \ell_q=B^1_q/(2P\cdot q),                                        \tag{Z7}
\]
with derivatives. Each \(B^1_q\) is a real skew \(2\times2\) matrix by differentiating \(U^{\mathsf T}U=I_2\). All such matrices commute. Thus in the summand for \([S_q,R_r]\) the pointwise commutator costs \(O_K(\kappa^2)\), also after differentiating the identity for the leading terms. Replacing the shifted arguments by the same argument costs \(O_K(\kappa^2)\) as well, since the \(R_r\) symbol including its derivatives costs \(O(|r|)\), by (H8).

The summands in \([S,L]\) with shifts \(q,r\ne0\) have the common scalar factor \(v_qv_r\). After pairing both orders, the remaining sum is
\[
   s_q(p+r)-s_q(p)+s_r(p+q)-s_r(p)
               =(r\cdot\nabla)\ell_q+(q\cdot\nabla)\ell_r
                         +O_K(\kappa^2).                            \tag{Z8}
\]
Use half the sum over all ordered pairs to include equal shifts correctly. A zero shift contributes nothing since \(S_0=0\) and \(L_0\) is a scalar constant. For \(u=q+r\), write the leading part in (Z8) as
\[
                (u\cdot\nabla)\ell_q+
                         (q\cdot\nabla)(\ell_r-\ell_q).
\]
The first term is \(O_K(|u|)\). For the second, \(\ell_r=\ell_{-r}\) by evenness. Subtracting the explicit ratios of linear forms gives
\[
            \|\ell_r-\ell_q\|_{C^{13}}
                      \le K^{500} |u|/|q|.
\]
Indeed use the denominator at \(q\) for the difference of numerators, and multiply the difference of denominators divided by the one at \(q\) by \(\ell_{-r}\) in the other term. Differentiation in \(p\) of the denominator normalized by \(|q|\) only costs bounded powers of \(1/b\). This proves (Z6) by (Z5), (Z7) and (Z8).

Next take \(\exp(z^2\operatorname{ad} J)\), with \(J_u=D_u/d_u\) when \(|u|\ge\kappa^2\), and zero otherwise. It is uniformly bounded with derivatives by (Z6). Write the result as
\[
       T'=T_0+z L+\sum_{j=2}^7 z^j C_j,\qquad
       \|C_j\|_{C^{10}}\le K^{10^6}\,c_j,\qquad
                 c_2=\kappa^2,\quad c_3=\kappa,\quad c_j=1\ (j\ge4).
                                                                    \tag{Z9}
\]
Indeed only the smaller shifts of \(D\) remain in \(C_2\). For \(C_3\), the contribution from the second conjugation is \([J,L]\), of order \(\kappa\) by the translation difference because \(L\) is scalar with constant coefficients. The first conjugation contributes \(T_3,[S,T_2]\), and nested brackets starting with \([S,L]\) or \([S,R]\) (using \([S,T_0]=-R\)). All of these cost at most a constant times \(\kappa\) by the bounds just proved. The higher orders in (Z9) only need boundedness.

## Z.3. Formal calculation to first order in the matrix remainder

Introduce a second formal parameter \(\epsilon\) with \(\epsilon^2=0\). Replace \(C_j\) in (Z9) by \(\epsilon C_j\). In all subsequent transverse operations each symbol has the form
\[
                           l I_2+\epsilon B .
\]
In particular at the **same** argument any two such symbols commute exactly in this algebra. They need not commute as operators because of the shifts. Work also modulo \(z^8\). We will construct
\[
       X^\flat=X^s+\epsilon X^r,\qquad
       X^s=\sum_{i=0}^7 z^i X_i^s,\qquad X^r=\sum_{i=2}^7 z^i X_i^r,
                         \quad X^s_0=X_0
\]
commuting with the modified \(T'\). The coefficient bounds needed are
\[
       \|X_i^s\|\le K^{10^{15}},\qquad
       \|X_i^r\|\le K^{10^{15}}\sum_{2\le j\le i} c_j .              \tag{Z10}
\]

Use exactly the descending order of H.5 in FLUX.md, now up to degree 7. Namely, list \((j,q)\) for \(1\le j\le7,\ 0\ne q\in\mathcal Q_j\) in decreasing \(|q|/4^{j-1}\). At its turn take the current coefficient \(D_{j,q}\) and apply the bracket exponential with generator \(z^j D_{j,q}/d_q\) on that transfer. This erases the coefficient through the bracket with \(T_0\). In brackets with positive degrees the ordering value of the resulting shift is at most half the larger ordering value, since
\[
   \frac{|q+r|}{4^{i+j-1}}
        \le(4^{-i}+4^{-j})
             \max\big(|q|/4^{j-1},|r|/4^{i-1}\big).
\]
Thus earlier entries stay erased. This leaves a symbol of zero transfer only, commuting with \(X_0\). Apply the inverse operations to \(X_0\) in reverse order to get \(X^\flat\).

To check uniformity write a generator without its formal contrast as \(B_q/|q|\), \(B_q=D_{j,q}|q|/d_q\). In the bracket against a symbol \(E_r\) the numerator is exactly
\[
            (B_q(p+r)-B_q(p))E_r(p)
                        +(E_r(p)-E_r(p+q))B_q(p) .                  \tag{Z11}
\]
The pointwise commutator vanishes. The other indicated arguments \(x\) of the symbols have been suppressed. Every such use has \(|r|\le 7\cdot4^6 |q|\). In the forward operations this follows by the ordering, also in nested brackets, after the replacement of a bracket with \(T_0\) by the erased term. In the inverse operations all previously applied shifts have ordering value at most the current one, and at most seven occur in any sum. Therefore the two differences in (Z11) cost one derivative and cancel the divisor. Since the \(\epsilon\) term in any product uses just one matrix remainder, the factor \(c_j\) from that one input is retained. This proves the calculation and (Z10) with the allowances below.

## Z.4. Restoring the true products

Use \(X'=X^s+X^r\). Since the preceding calculation was exact modulo both \(\epsilon^2\) and \(z^8\), the true commutator of \(T'\) with \(X'\) through degree 7 is just
\[
                \left[\sum_{j=2}^7 z^j C_j,\ X^r\right]\pmod{z^8}.  \tag{Z12}
\]
Indeed the previously discarded product of two terms proportional to \(\epsilon\) is the only possible new term in the commutator of these particular two polynomials. This return to a true product is done **after** constructing the bounded observable. We make no estimate of a product of two generators with singular denominators.

For a polynomial let its norm at scale \(\delta\) mean the sum of the coefficient operator norms times \(\delta^j\). We use this for localized terms. In (Z12) the coefficients \(C_j\) are needed only near the support of \(X^r\), and the norm may be taken after restriction of their two labels to \(|p-e|\le b/5\). Each of the two factors has this polynomial norm bounded by
\[
                      K^{10^{16}}\delta^2(\kappa+\delta)^2
\]
by (Z9)–(Z10), counting all shifts. The same bound squared times two therefore bounds the commutator through degree 7.

Undo the two preliminary conjugations on \(X'\),
\[
            X=\exp(-z\operatorname{ad} S)
                     \exp(-z^2\operatorname{ad} J)X'\pmod{z^8},
\]
then set \(z=\delta\) in this polynomial. Since these two generators have bounded coefficients, their inverse operations increase the last weighted commutator estimate by at most a factor two, by \(\delta<K^{-10^{20}}\). This gives the commutator with the original \(T\) through degree 7. All terms involving the cutoff remain supported in the patch. The terms of degree 8 and higher in the actual commutator with \(H(x)\) cost at most \(K^{10^{17}}\delta^8\), by (W4), the series estimates of W.2 and the bounded coefficients of \(X\). This proves the commutator estimate of (Z4).

At \(p=e\) the corrected cutoff acts as the identity exactly. Indeed each positive-degree term in the inverse operations on \(X_0\) begins with a bracket against the scalar \(\chi I_2\) at two labels of the walk, hence is zero when \(\chi\) is constant on that walk. All walks from the central label through order 7 have this property. The same argument, or direct support of the formula, gives zero rows and columns outside the enlarged patch. The polynomial norm of the positive-degree part at scale \(\delta\) is less than one by the same coefficient bounds, giving the norm in (Z4).

## Z.5. Explicit allowances in the estimates

Here we detail the bounds used above, in particular the number of derivative losses in (Z11). They are independent of the lattice and of the smallest nonzero transfer.

* For derivatives through order 20 the frame and its longitudinal column are bounded by \(K^{40}\) on the patch. For instance in coordinates along \(e,v\) and a perpendicular axis, the normalized vectors in Z.1 are analytic with bound 10 in complex coordinate disks of radius \(10^{-3}\) around the real arguments, by expansion of the inverse square roots. The ordinary Cauchy derivative estimates give the stated bounds. The translation to shifted momentum does not change them. The cutoff through order 16 costs at most \(K^{100}\) by expansion of its polynomial, using \(\int_0^1 u^{30}(1-u)^{30}du\ge(1/3)^{61}\). The latter follows by restricting to \([1/3,2/3]\) and \(u(1-u)\ge1/9\) there.
* A normalized divisor \(|q|/d_q\) or \(|q|/(2P\cdot q)\) and its derivatives through order 16 cost at most \(K^{100}\) by (Z3) and the affine denominators. For the product rule through order 16 on two factors use at most \(2^{16}\) times the product of their bounds. In (Z5) one may multiply the two end overlaps using the mean-value estimate through one additional derivative, and use the undifferentiated-in-shift smooth bounds for all other overlaps. There are at most seven overlaps per path, at most \((2N+1)^7<K\) paths, and each overlap costs at most \(K^{90}\) after taking out the indicated small lengths at the ends. This gives (Z5).
* In (Z7), through order 14, the first remainder costs \(K^{100}|q|^2\) by Taylor expansion and the second \(K^{400}|q|\). For the latter use \(|q|^2\) as the difference of the two unnormalized divisors. The leading term \(\ell_q\) has bound \(K^{200}\), so its difference with \(\ell_{-r}\) has the stated \(K^{500}|u|/|q|\) bound. For (Z8) the error is bounded by \(K^{600}\kappa^2\) including two Taylor differences and derivatives through order 12. For \([S,R]\) use twice the product of the bounds on the remainder in one factor and the full bound in the other, plus the two shift differences, giving at most \(K^{1000}\kappa^2\) per shift pair. Summing and adding \(T_2\) proves (Z6). Thus \(J\) costs at most \(K^{6000}\) through order 12. At the two preliminary conjugations all coefficients are sums of nested brackets. There are at most seven generator occurrences in a product, besides the initial coefficient, and fewer than \(K^{20}\) choices of degrees and shifts per final shift before distributing the brackets. Using \(2^{16}\) per product differentiation and the bounds just obtained proves (Z9), including the shift difference for \([J,L]\) through order 10.
* For (Z10), the basic terms are \(L\), the \(C_j\) and the cutoff. A single bracket as in (Z11), including forming \(B_q\) from its input, costs at most \(K^{1000}\) times the product of its two input bounds and consumes at most one derivative. This follows from the normalized divisor estimate, at most \(7\cdot4^6\) for the ratio of shift lengths, and the product rule, allowing both choices of where the \(\epsilon\)-factor occurs. On a fully expanded term the number of positive-degree brackets, after replacing each initial bracket with \(T_0\) by the coefficient that it erases with a minus sign, is at most \(i-1\) at Hamiltonian degree \(i\), and \(i\) at observable degree \(i\). To see this, the generator numerator has the same degree as its Hamiltonian input, and every bracket left adds two degrees, one of which is positive and both of which are positive for the Hamiltonian. Induction gives the claimed counts, including nested brackets. The derivative order 10 in (Z9) is more than sufficient. The shifts in differentiating at translated arguments move the neighborhoods by at most \(7\kappa\) per bracket, so even \(1000\kappa\) of room is sufficient within Z.1.
* For the number of terms, there are at most \(7(2N+1)^7<K\) forward operations in Z.3 and as many inverse ones. At a given degree and transfer a Hamiltonian entry is its input in (Z9), possibly erased, plus any additions since erasure. An addition from an exponential is a bracket or nested bracket on a positive-degree input after the replacement involving \(T_0\). There are fewer than \(K^{20}\) choices for the operation, depth, transfers, input degrees and the location of a matrix coefficient at this step, before expanding inputs. Each positive-degree input in an addition has smaller degree, and the degrees sum to the output degree. For the observable, allow also the input of degree zero with the other inputs from Hamiltonian generators. Expanding all such terms uses at most seven positive-degree leaves and one cutoff, with at most seven nontrivial bracket stages. Choices of initial terms add at most a factor two per stage. The number after expanding is therefore less than \(K^{500}\) (even \(K^{1000}\) suffices). The input bounds \(K^{10^6}\) per leaf and the bracket costs fit (Z10) by a wide margin. The argument bounds each term separately when the one matrix input contributes its factor \(c_j\).
* The same bounded preliminary generators, with the same count as in (Z9), give coefficient norms at most \(K^{10^{16}}\) for the final \(X\), by summing over transfers. A single shift has norm bounded by its maximum block norm. The degree tail in Z.4 now follows from the geometric bound on the first seven coefficients and the remainder of \(H(x)\) in Z.1. For the commutator through the retained degrees the bound \(2K^{2\cdot10^{16}}\delta^4(\kappa+\delta)^4\) from (Z12) survives the preliminary inverse operations up to the stated factor two, since the sum of their generator norms times the corresponding positive powers of \(\delta\) is at most \(2K^{7000}\delta\). This justifies (Z4).

## Z.6. Applying the one-label test

For each \(x\) choose the cutoff of (Z4) in the original frames of W.1. In W.3 the ratio estimate (W7) uses only the exact cap compression, so we can choose the shift before using the cutoff. In W.4 the inequalities \(\|Xu-u\|\le 5c\|u\|/\eta\) and \(\|X u\|\ge .8\|u\|\) follow verbatim with \(c=K^{10^{18}}\delta^4(\kappa+\delta)^4\) by (Z4) and the support on both sides inside the cap. The bound for the residual becomes \(\|H X u\|\le(10\eta+c)\|u\|\) since \(\|X\|\le2\). Taking \(\eta=32c\) as there gives \(w\le10^4 c\), sufficient for (Z1). This uses no derivative in \(x\) of the constructed cutoff.

For three pairs put \(Q=\min(1,\kappa)\) and \(Y=\log(2/\delta)\). For (Z2) let \(D_*=10 M_{10001}\delta Y^{90}\) as in W.6. First suppose \(Q^2\le 10^{40}Y^7 D_*\). As \(D_*\ge\delta\), (Z1) gives
\[
                 w\le 10^{82} F_3\delta^4 Y^{14}D_*^2 .
\]
This proves (Z2) since \(M_{10002}=M_{10001}^{10^6}\). If \(Q^2>10^{40}Y^7 D_*\), take \(m=\lceil Y\rceil\le2Y\). Then \(m^7D_*\le10^{-24} Q^2\) as required in W.6, and \(10^{10}m^5\delta/Q^2\le10^{-25}\). Its \(m\)-th power is bounded by \(e^{-10Y}\), so (W14) proves (Z2) in this case too.

For the elementary version take \(D_*=10^3\sqrt\delta\). If \(Q^2\le10^{40}D_*\), use (Z1) as before with the factor \(Y^7\) deleted, giving \(10^{82}F_3\delta^4 D_*^2\le10^{100}F_3\delta^5\). Otherwise use \(m=8\) in (W13)–(W14). The ratio in that bound is less than \(10^{-20}\sqrt\delta\), again sufficient.

## Z.7. Checks and remaining limitation

**Numerical.** slow_spin.py tests the skew first variation and the symmetrized second-order cancellation on pairs of almost opposite transfers. In the first run a complex-step derivative used a Hermitian norm, which failed the skew check. The corrected continuation uses the bilinear square as in W.1. The largest ratio for the sum of the two first differences in (Z8) to \(\kappa^2\) in the test was below 10.5. The finite matrices labelled first and second norm test the identities of the preliminary conjugations only. They have arbitrary couplings without the translation rule of (Z5) and do not exhibit uniform derivative control. A separate test with translated symbols and resultant transfer of order \(\kappa^2\) had second-generator differences divided by \(\kappa\) below .37. In spin_series.py the degree-seven calculation retaining one matrix remainder had identity errors below \(3\cdot10^{-17}\). The discarded fourth-degree terms divided by \(\kappa^4\) were below .00034. The single-label, word and period estimates are tested as in PATHS.md and PERIOD.md.

**Limitation.** The small-transfer gain in (Z1) uses the polarization structure twice. For unrestricted lengths with more than three frequency pairs the geometric reduction in W.6 need not apply. This argument gives no lower bound in the finite-support classes.

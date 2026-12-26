# One logarithm in the Maxwell lower bound

**Theorem 19 (proved).** For \(0<\delta\le1/2,\ Y=\log(2/\delta)\), smooth scalar permittivities in \([1,1+\delta]\) give
\[
                W_{\rm M}(\delta)\ge e^{-101000}\delta^4/Y .        \tag{I1}
\]
A cubic cell of side at most \(2\cdot10^{13}\lceil e^{100000}\delta^{-4}Y\rceil\) in mid-gap wavelengths suffices. This improves the logarithmic dependence of Theorem 12. Its numerical constant is smaller. One may take the larger of the two bounds at any given contrast.

**Idea.** The factorization of V.1–V.2 in [MAXWELL.md](MAXWELL.md) reduces the problem to creating a first-order differential term \(\mathcal C\) in addition to the local tensor \(W\). In Theorem 12 both parts of each fast oscillation were anisotropic, costing two powers of contrast in the scalar mixture for each amplitude. Here only one part is anisotropic. A much stronger scalar wave in quadrature with it creates the desired term. The price is that a second-order differential term and a fourth-order term in the amplitudes now matter. We cancel them using the axes and body diagonals, with specific weights to make the second-order effect isotropic on the transverse shell. The remaining estimates allow the one-dimensional trace bound for \(Q\) alone to determine the power of the logarithm. All statements through I.5 are **proved**. We use [LADDER.md](LADDER.md) and V.1–V.2, V.5–V.6 of MAXWELL.md.

## I.1. Scales and coefficients

Use
\[
    M=\lceil e^{100000}\delta^{-4} Y\rceil,\qquad
    h=\log M,\qquad \gamma=M^{-1/4},\qquad r=e^{-200}/M .
\]
In particular \(10^5\le h\le10^5Y\). In V.1–V.2 use this value of \(M\), with the same \(T=2\cdot10^{13}M\), \(L=10^{10} h,\ b=e^{620}h^3/\sqrt M\), and functions \(a_i=a(x_i),Q(x_i),W,\mathcal C\) and their truncated versions with a superscript circle. The proofs of (V2)–(V8) use \(M\) only through the bound \(h\ge30000\). We use the comparison (V10) as well. Its proof uses just these estimates, \(b^3M\ll1\) and the stated \(r\), without the carrier scales in (V9).

Let \(k\) be the smallest multiple of \(2\pi/T\) at least \(\gamma^{-4/5}\). Here are useful bounds with slack
\[
 \begin{split}
 &\gamma^{-4/5}\le k\le 2\gamma^{-4/5},\qquad 10^{10}L< k,\qquad
     b\le\gamma^{1.96},\qquad 10^{80}\gamma^{4.1}<e^{-300}\gamma^4,\\
 &\|W^\circ\|_\infty\le500\sqrt h\,\gamma^2,\qquad
       \max_{j\le3}\|(a^\circ)^{(j)}\|_\infty\le b .                \tag{I2}
 \end{split}
\]
For the numerical bounds use \(620+3\log h\le .01h\) in this range, and \(\gamma=e^{-h/4}\). For the bound on \(W^\circ\) use \(\|Q\|_\infty\le30\sqrt h\,\gamma^2\) from (V2), \(a'=a^2-Q\), and (V5)'s error \(\le M^{-10}\).

Use \(P_n=nn^{\mathsf T}/|n|^2\) for \(n\ne0\), and \(P_i=e_i e_i^{\mathsf T}\) for a coordinate index. Let
\[
 {\cal N}=\{\pm e_i\}\cup\{(\pm1,\pm1,\pm1)\},
 \qquad
 c_n=\begin{cases}1& |n|=1,\\ \sqrt{27/8}& |n|=\sqrt3.\end{cases}
\]
Define the linear map and the constant real matrix
\[
 \begin{split}
 \mathcal L(C)&=\sum_{n\in{\cal N}} c_n^2 P_n C P_n,\qquad
                    \mathcal L(I)=11I,\\
 C_4&=\sum_{\substack{n_1,\ldots,n_4\in{\cal N},\ \sum n_j=0\\ n_1+n_2\ne0}}
       c_{n_1}c_{n_2}c_{n_3}c_{n_4}\,P_{n_4}P_{n_1+n_2}P_{n_1}.
 \end{split}                                                        \tag{I3}
\]
The first identity follows by changing individual coordinate signs and permuting axes, then taking the trace. Reversing the order of the vectors in a term of \(C_4\) proves symmetry since \(P_{-n}=P_n\). The bound \(10^6\) follows by counting all \(14^4\) tuples and using \(c_n\le2\).

Write \(f_i=a_i^\circ\), using primes for differentiation in an entry's own coordinate. Set
\[
 D_i=\sum_{j\ne i} f_i f_j' P_j,\quad
 G_{ii}=-(f_i')^2,\qquad
 G_{ij}=-\tfrac12(f_i f_j''+ f_j f_i'')\quad(i\ne j).
\]
Our local and fast multiplication operators are
\[
 \begin{split}
 C_0&=W^\circ-11\gamma^2 I,\\
 B_s&= C_0+G+11\gamma^2 k^{-2} I-\gamma^2\mathcal L(C_0)-\gamma^4 C_4,\\
 F_0&=\gamma\sum_{n\in{\cal N}}c_n e^{ik n\cdot x},\\
 F_1&=\sum_{i=1}^3\sum_{\sigma=\pm1} e^{i\sigma k x_i}
                                \frac{i_{\mathbb C}\sigma k}{2\gamma} D_i,\qquad
 B=B_s+F_0 I+F_1,\qquad \varepsilon_*=I-B ,
 \end{split}                                                        \tag{I4}
\]
with \(i_{\mathbb C}=\sqrt{-1}\) (ordinary \(i\) also denotes it in exponentials). These are real and symmetric. All envelope and local coefficients have Fourier support in \(|\xi|\le2L\) by the truncation in V.1. In particular no fine structure has yet been used to realize \(\varepsilon_*\).

For operator estimates through Sobolev order 3, the following bounds suffice. A multiplier with derivatives through order \(j\le3\) of norm \(\le m_0\) has \(H^j\) norm at most \(10^3 m_0\), by the product rule and the Fourier weights of V.2. For \(B_s\) and the coefficients of \(F_1\) we will use the bounds below on the derivatives, **excluding the exponentials**
\[
 \begin{array}{c|c|c}
 & j=0,1,2,3 &\text{supremum alone}\\ \hline
 B_s & \gamma^{1.95} &10^4\sqrt h\,\gamma^2\\
 \dfrac{k}{2\gamma}D_i & \gamma^{2.11} & \gamma^{2.11}.
 \end{array}                                                        \tag{I5}
\]
Indeed (I2) gives the latter from \(10 k b^2/\gamma\le 20\gamma^{2.12}\) up to order 2. For the extra derivatives of \(f_i\) in order 3 of \(D_i\) or orders up to 3 of \(B_s\), a trigonometric polynomial of bandwidth \(L\) costs at most \(eL\) per further derivative by the argument of (V5), with \(e\) here the exponential constant. Thus the bounds \(10^5(1+L)^2 b,\ 10^5(1+L)^2\gamma^{2.12}\) cover the respective columns with derivatives, and fit (I5) by \(h\ge10^5\). The sharper supremum bound follows from (I2) in (I4). In particular \(\|B\|_\infty\le50\gamma\). We will also use
\[
    \|B_s-C_0\|_\infty\le 10^8\gamma^{3.6},\qquad
    \|B_s\|_{H^j\to H^j}\le 10^4 b\quad(j\le 2).                    \tag{I6}
\]
For the second bound, the derivatives through order 2 of \(W^\circ\) are bounded by \(10 b\) by (V5), including the sum over the three coordinates and the diagonal term. More explicitly their bounds are at most \(5b+12b^2\), and the other terms of \(B_s\) cost at most \(b\) more by (I2) and the derivative estimates for the quadratic products.

## I.2. Elimination at high frequencies

We claim
\[
              \|(\operatorname{curl}^2-I+B)E\|\ge r\|E\|            \tag{I7}
\]
on the free electric domain. Use \(\Pi(\xi)=P_\xi,\ P=I-\Pi\), as in V.3 for the longitudinal and transverse projections. Let \(P_0\) denote the cutoff to \(|\xi|\le k/4\), and put
\[
 J=(I-P_0)R(D),\qquad
 R(\xi)=\Pi(\xi)-\frac{P(\xi)}{|\xi|^2-1},\qquad D=-i_{\mathbb C}\nabla .
\]
Here \(R\) is used only at high frequencies. There it is the negative free inverse at energy 1, and \(\|J\|\le1\). Suppose \(E\) is a unit vector violating (I7), with residual \(F_*\) of norm \(<r\). Set \(u_0=P_0 E,\ u=P u_0\). We have
\[
    E-u_0=J(B E-F_*),\quad
    \|\Pi E\|\le51\gamma,\quad \|(-\Delta-1)P E\|\le51\gamma .
\]
In particular \(.8\le\|u\|\le1,\ \|u\|_{H^2}\le3,\ \|u\|_{H^3}\le10\). The last estimate uses the cutoff on the residual for \(u\), since
\(\|u\|_{H^3}\le 2\|u\|_{H^1}+(1+k/4)51\gamma\).
Substitute the first identity into the low equation by geometric series. The remainder after four factors in the effective multiplication has norm bounded by \(2(50\gamma)^5\), and terms in the equation arising from \(F_*\) have combined norm at most \((1+100\gamma)r\). Therefore with
\[
                T=\sum_{m=1}^4 P_0 B (J B)^{m-1}P_0
\]
(using \(T\) locally for an operator), we have
\[
        \|(\operatorname{curl}^2-I)u_0+T u_0\|\le2r .                \tag{I8}
\]

Expand \(T\) into strings with each \(B\) chosen from (I4). The vector of a fast exponential is its index \(n\), and \(B_s\) has index zero. Only strings with sum zero can contribute, because the total shift differs from \(k\sum n\) by at most \(8L\). After sliding the exponentials to the left, every internal \(J\) acts on the slow Fourier variable shifted by \(k\) times the current partial sum of indices in input-to-output order. It is a contraction in every \(H^j\) in these variables. Thus
\[
 \|T\|_{H^j\to H^j}\le 10^5 b\quad(0\le j\le2),\qquad
 \|T\|_{H^3\to H^3}\le \gamma^{1.94}.
\]
Indeed the total multiplier costs at one step after removing the exponentials are at most \(50\gamma\) by (I5), including the sum over terms. For \(m\ge2\) this gives at most \(2(50\gamma)^2\) after summation, and for \(m=1\) use (I5)–(I6) on \(B_s\) alone. From (I8), projecting on the longitudinal part and absorbing the term with \(\Pi u_0\) using these estimates gives
\[
 \|u_0\|_{H^3}\le 20,\qquad \|\Pi u_0\|_{H^2}\le10^7 b,\qquad
                            \|(-\Delta-1)u\|\le10^6 b .            \tag{I9}
\]
For the absorbed estimates the residual in \(H^j\) is at most \(2r(1+k/4)^j\). The last estimate uses the \(L^2\) bound for \(T\).

To avoid artifacts of the cutoff, note that
\[
           \|{\bf1}_{k/8\le |D|\le k/4} E\|\le 2r+(50\gamma)^5.      \tag{I10}
\]
In fact for these frequencies and all points reachable from them by up to five shifts of the support of \(B\), the distance to \(k\mathbb Z^3\) is at least \(k/8-10L>k/10\). There the free inverse has norm \(\le1\). Projecting the full equation on the successive regions thus bounds the norm on each by \(r+(50\gamma)\,\|\cdot\|_{\rm next}\). Iteration gives (I10). This is a bound for the longitudinal components as well.

We can now evaluate \(T\) on \(u_<={\bf1}_{|D|< k/8}u_0\). In (I8) this change in the \(T\) term costs at most \(10^5 b(2r+(50\gamma)^5)\). On such input the partial-sum condition on \(J\) has a simple form. A zero partial index means the term vanishes, and nonzero means its multiplier is \(R(k n+D)\) for that partial index \(n\). The final cutoff is redundant at zero total index. When comparing the result to \((W^\circ+\mathcal C^\circ)u_0\), the cost of restoring the removed part of \(u_0\) is at most
\[
       (10 b+100 b^2(1+k/4))(2r+(50\gamma)^5)
\]
by (V5)–(V7). Both costs here are less than \(r/100\).

## I.3. The surviving terms

We record explicitly the expansion of the high inverse. For \(n\ne0,\ l=k|n|,\ v=\widehat n,\ |\xi|\le k/3\), put \(u'=v\cdot\xi\) and
\[
 \begin{split}
 B_v(\xi)&=v\xi^{\mathsf T}+\xi v^{\mathsf T}-2u' P_n,\\
 A_v(\xi)&=\xi\xi^{\mathsf T}-2u'(v\xi^{\mathsf T}+\xi v^{\mathsf T})
             +(4(u')^2-|\xi|^2)P_n-(I-P_n).
 \end{split}
\]
Then
\[
 R(kn+\xi)=P_n+l^{-1}B_v(\xi)+l^{-2}A_v(\xi)+R_3(\xi),\qquad
        \|R_3(\xi)\|\le 10^4(1+|\xi|)^3/k^3 .                      \tag{I11}
\]
For \(\Pi\) multiply out the numerator and denominator \(|v+\xi/l|^2\). The product of that denominator with the truncated expression for \(\Pi\) agrees with the numerator through degree 2, leaving cubic and quartic terms bounded by \(100|\xi/l|^3\). The denominator is at least \(4/9\). For the transverse inverse part subtract \(-(I-P_n)/l^2\) directly, using \(\|\Pi(kn+\xi)-P_n\|\le4|\xi|/l\) and \(|kn+\xi|^2-1\ge l^2/3\). This proves (I11). Keeping through degree zero or one gives errors \(\le 10^5 ((1+|\xi|)/k)^j\) for the first omitted order \(j=1,2\). All slow frequencies in a string on \(u_<\) are within \(k/3\) before adding the indicated carrier index.

For \(m=1\) we have exactly \(B_s\). For \(m=2\) both indices must be nonzero and opposite. Consider the two scalar factors first. Their total operator through second order of (I11) is
\[
        11\gamma^2 I+\frac{\gamma^2}{k^2}
                     \big[3DD^{\mathsf T}-(|D|^2+10)I\big] .         \tag{I12}
\]
Indeed the odd term cancels. For weights \(w_n=c_n^2/|n|^2\), \(\sum w_n=15\) and \(\sum w_n vv^{\mathsf T}=5I\). The weighted fourth moments of the directions \(v\) are 3 in a single coordinate and 1 for the product of squares of two different coordinates. Odd moments in any coordinate vanish. This follows from the eight body diagonals of weight \(9/8\) and the six signed axes of weight 1. In particular \(\sum w_n(v\cdot\xi)^2 vv^{\mathsf T}=|\xi|^2 I+2\xi\xi^{\mathsf T}\). Inserting in \(A_v\) gives (I12). By (I9) its second term, applied to \(u_<\), can be replaced by \(-11\gamma^2 k^{-2} u_<\) with error at most \(10^8 b\gamma^2/k^2\). The third-order remainder is bounded by \(10^8\gamma^2/k^3\) by (I9) and (I11).

For one \(F_0\) and one \(F_1\), only axes contribute and the constant term in (I11) cancels between the signs. The linear term summed in the two orders for an axis \(i\) is
\[
              i_{\mathbb C}\big(B_{e_i}(D)D_i-D_i B_{e_i}(D)\big).
\]
For each \(j\ne i\) this gives
\[
 f_i f_j'(e_i e_j^{\mathsf T}-e_j e_i^{\mathsf T})\partial_j
                                  + f_i f_j'' e_i e_j^{\mathsf T}.
\]
Thus the sum over axes **plus \(G\) in \(B_s\)** equals \(\mathcal C^\circ\) of (V7), including its diagonal \(-(f_i')^2\). The Taylor remainder of these products has norm on \(u_<\) at most \(10^{12}\gamma^{3.11}/k^2\), by (I5), (I9) and (I11) in \(H^2\). The terms containing two \(F_1\)'s have norm at most \(10^5\gamma^{4.22}\) without any expansion.

At \(m=3\) all three fast factors are impossible because the coordinate sum of every index of \({\cal N}\) is odd. A slow term at either end would give a zero internal partial index. Therefore the only contribution is a slow term between two opposite carriers. To the required accuracy this gives \(\gamma^2\mathcal L(C_0)\). Indeed using an \(F_1\) at either end gives at most \(10^{10}\gamma^{1+2.11+1.95}\) in total. Replacing \(B_s\) by \(C_0\) for two scalar ends costs at most \(10^{12}\gamma^{5.6}\) by (I6). Replacing the two inverses by their constant terms in this last expression costs at most \(10^{15}\gamma^{3.95}/k\), by (I11) with one derivative, (I9) and the \(H^1\) bound \(10^4\gamma^{1.95}\) on \(C_0\).

At \(m=4\) the four scalar terms give \(\gamma^4 C_4\) with an error at most \(10^{15}\gamma^4/k\). In fact zero total index and the nonzero partial sums select exactly the tuples in (I3), with the input factor labelled first. Replace their three high multipliers by the constant projections of (I11), using the same one-derivative estimate. All other terms cost at most \(10^{12}\gamma^{4.95}\) by (I5).

The corrections in \(B_s\) cancel the scalar and local matrix terms just computed. All errors in I.3 sum to at most \(10^{20}\gamma^{4.1}<r/100\) by (I2). The two cutoff costs at the end of I.2, and replacing \(W^\circ,\mathcal C^\circ\) by \(W,\mathcal C\) using (V5), still give in (I8)
\[
                   \|(\operatorname{curl}^2-I+W+\mathcal C)u_0\|
                                                       \le 3r .
\]
By (I9), \(u,u_0\) would now satisfy (V10) with \(E=u_0\), a contradiction. This proves (I7).

## I.4. Realizing by a scalar

The scalar part \(D_s(x)=1-F_0(x)\) satisfies \(\|D_s-1\|_\infty\le 30\gamma <10^{-6}\delta\). The remaining tensor is much smaller. With \(\tau=10^{-8}\delta\), (I2),(I5) give
\[
     \|\varepsilon_*/D_s-I\|_\infty
          \le 2\big(10^4\sqrt h\,\gamma^2+6\gamma^{2.11}\big)
                             < \tau^2/100 .
\]
Here use \(\gamma^2\le e^{-50000}\delta^2/\sqrt Y\) and \(h\le10^5Y\). Apply V.5 to the tensor \(\varepsilon_*/D_s\), obtaining its smooth periodic amplitudes in the nine directions. Put, as there, \(\alpha=(1+\sqrt{1+6\tau^2})/2,\ m=1+\delta/3\), and use the scalar permittivities
\[
         \varepsilon_N(x)=m D_s(x)\{\alpha+ U(x,2\pi N x/T)\}.
\]
The same bounds \(1\le\varepsilon_N\le1+\delta\) follow from \(\|U\|_\infty\le12\tau\), \(0\le\alpha-1\le 2\tau^2\), and the displayed bound on \(D_s-1\).

For precision we detail the change in the averaging proof. In V.5 take
\[
       G_*= \varepsilon_*-\alpha I,\qquad
       G(x,\theta)=\{\alpha(D_s(x)-1)+D_s(x) U(x,\theta)\}I,\qquad
       G_N=G(x,2\pi N x/T).
\]
These have norms \(<1/10\). In the two-scale space solve \(Z=(I+\alpha^{-1}\boldsymbol\Pi G)^{-1}v\) for transverse \(v\) independent of the fast variable, as in V.5. The nonzero fast modes of \(Z\) are longitudinal at their respective indices. On those modes \(D_s\) commutes with the projection in the fast variable. Their equation is
\[
              \alpha D_s(Z-\langle Z\rangle)
                               =-D_s \Pi_\theta U Z .
\]
Cancel \(D_s>0\), obtaining \(Z=\mathcal F\langle Z\rangle\) with precisely (V18)'s frame for the tensor \(\varepsilon_*/D_s\). It follows that
\[
       \langle G Z\rangle
          =\big[\alpha(D_s-1)I+D_s(\varepsilon_*/D_s-\alpha I)\big]
                               \langle Z\rangle=G_*\langle Z\rangle .
\]
The zero fast equation and the identification with \(G_* T_{G_*}\) are unchanged. The truncation argument proving (V19) permits a zero fast index among the finitely many shifts at each step, with exactly the same rule for each partial sum. All slow coefficients are smooth for each fixed contrast. This proves (V19) for the present tensors, so the rest of V.5 with (I7) gives a residual lower bound \(r/100\) for \(\operatorname{curl}^2-\varepsilon_N/m\) for all sufficiently large integers \(N\).

## I.5. The gap

Exactly as in V.6, the scalar-dielectric gap about \(1/m\) has positive finite ends, relative width at least \(r/100\) and centre below 4. This is sufficient for (I1) since \(M\le2e^{100000}\delta^{-4}Y\). Its cell has side \(T\sqrt{\lambda_{\rm mid}}/(2\pi)\le 2\cdot10^{13}M\) mid-gap wavelengths. The choice of the final mixing scale is quantified separately in I.7.

## I.6. Numerical checks and limitations

**Numerical.** mixed_pilot.py uses plane-wave electric matrices at the design energy, eliminating the complement of the transverse free shell by the finite Schur complement. It compares with two copies of the corresponding scalar Schur complement. The trials use two-harmonic first-order factors and scalar carrier amplitude \(.23d\), with factor size \(d^2\), making the terms visible at small wavenumbers \(k=10,20,40,80\). The retained labels include all the single transfers from the free shell and all sums of two scalar carrier transfers. At the six-momentum crossing the largest observed error divided by \(d^4\) at \(k=80\) was about .752 for the raw tensor, 51.0 with corrections omitted from the mixed version, and .0076 with them included. The first draft used a real accumulator for a complex Fourier coefficient, corrected before the run. The computations use sampled momenta and finite truncations. They do not certify a gap.

**Numerical.** mixed_terms.py independently tests the Taylor bound on the high electric inverse, the weighted second and fourth moments, the phase quadrature identity, the 734 retained four-carrier paths, the low-cutoff separation, scale inequalities and the variable scalar factor in the final mixture. The isotropy formula in (I12) had maximum scaled discrepancy below \(7\cdot10^{-15}\). The remaining numerical checks are those of V.1, V.2 and V.5.

**Limitation.** The tensor term \(W\) is still realized by order-\(\delta^2\) variation in a scalar mixture. Improving the efficiency of the polarization correction does not make that term available at order \(\delta\). This leaves two powers between this lower bound and the conjectured Maxwell order.

## I.7. Explicit final mixing scale for Theorems 12 and 19

**Proved.** For either construction, using the respective \(T=2\cdot10^{13}M\), it suffices in the scalar approximation to take
\[
                  N=\left\lceil e^{300}M T/(2\pi)\right\rceil ,
              \qquad N\le e^{332} M^2 .                            \tag{I13}
\]
Thus even the last averaging argument can be made quantitative. This specifies the oscillatory factor in the profile, not a finite Fourier support condition on its smooth envelopes.

Use \(D_s=1\) for Theorem 12, and the notation of I.4 in both cases. Expand
\(G(x,\theta)=\sum_n G_n(x)e^{in\cdot\theta}\). We first check that
\[
          A_0:=\sum_n\|G_n\|_\infty\le1/4,\qquad
          A_1:=\sum_n\|\nabla G_n\|_\infty\le1.                     \tag{I14}
\]
Here one may sum the three spatial derivative norms in \(A_1\). For \(A_0\) use the separate cosine coefficient bounds \(|c_\ell|\le1.3\tau\), \(D_s\le2\), and \(\|D_s-1\|_\infty\le10^{-6}\delta\). For \(A_1\), put \(Z_*=\varepsilon_*/D_s-I\). The fixed point equation in V.5 has contraction constant at most \(1/2\). Subtracting at two spatial points gives a Lipschitz bound \(48/\tau^2\) on \(s\) as a function of \(Z_*\), since \(\|\mathcal L^{-1}\|\le6,\ \alpha<2\) in that equation. Hence
\[
       A_1\le 4\|\nabla D_s\|_\infty+
                            (10^4/\tau)\|\nabla Z_*\|_\infty .
\]
In V.3, the tensor's coefficients have support within \(4K\), so \(\|\nabla Z_*\|_\infty\le10^5 K\beta\) by the trigonometric polynomial derivative bound in V.1, applied along each coordinate. By (V9), \(K\beta\le4e^{3020}h^{12} e^{-h/2}\), \(\tau\ge 10^{-8}e^{-h/4}\), \(h\ge30000\). This proves (I14). In (I4), \(\|\nabla D_s\|_\infty\le 100 k\gamma\), and \(Z_*=-(B_s+F_1)/D_s\) gives \(\|\nabla Z_*\|_\infty\le10^5\gamma^{1.30}\) by (I2),(I5). Again \(\tau\ge10^{-8}\gamma\), now \(h\ge10^5\), sufficient for (I14).

Let \(\kappa=2\pi N/T\). In the series comparison of V.5 and I.4 we claim
\[
       \|G_N T_{G_N}-G_*T_{G_*}\|_{H^1\to H^{-1}}\le 100/\kappa       \tag{I15}
\]
on transverse inputs, allowing projection of the output. Consider a string of \(j\ge1\) multiplications, interspersed with \(j-1\) projections, and move its fast exponentials to the left. Ignore the common factor \((-\alpha^{-1})^{j-1}\) of modulus at most 1. For a fixed choice of the indices \(n_1,\ldots,n_j\), the shifted projections are contractions on \(L^2\) and \(H^1\), since they are Fourier multipliers. If the fast index total is nonzero, the final oscillation pairs with a unit \(H^1\) test at a cost at most
\[
             \kappa^{-1}\big(2\prod_i b_i+
                            \sum_l d_l\prod_{i\ne l} b_i\big),
 \qquad b_i=\|G_{n_i}\|_\infty,\quad d_i=\|\nabla G_{n_i}\|_\infty ,
\]
on unit \(H^1\) inputs. Indeed integrate by parts along the unit direction of that total index, using the product rule and commutation of the multipliers with derivatives. This holds first for smooth inputs and tests and by density for \(H^1\). Such strings are absent from the fast average.

If the total is zero, inner partial sums \(n=0\) use identical projections in both series. For \(n\ne0\), the difference at that position has norm at most \(8/\kappa\) from \(H^1\) to \(L^2\), since
\[
              \|\Pi(\xi+\kappa n)-P_n\|\le 8|\xi|/\kappa .
\]
For \(|\xi|\le\kappa/2\) use the Lipschitz estimate for the unit directions, and otherwise use the triangle inequality. Telescope the product. Before each difference one needs \(H^1\) bounds, costing at most one differentiated coefficient or the undifferentiated product, and afterwards just \(L^2\) bounds. Both kinds of strings, summed over indices by (I14), therefore cost at most
\[
       \frac{4^{1-j}}{\kappa}\big[ 2(1+j)+8(j-1)(1+2j)\big].
\]
Here one may even use \(1+j\) in the last parentheses in place of \(1+2j\). Summing the geometric series with its first two derivatives gives a total \(<100/\kappa\). This proves (I15) using the identification of the fast average in I.4 or V.5. Under (I13) this is below \(r/100\) in the weaker \(H^2\)-to-\(H^{-2}\) norm in (V19), which gives the asserted scale.

**Numerical.** mixture_scale.py checks shifted projections, the derivative margins, summation and a three-component test of (I15) with nonzero fast and slow shifts and a constant term. It uses nonconstant slow coefficients in a one-dimensional Fourier expansion with a fixed transverse momentum. The first seven terms of the two series are compared including all the possible intermediate shifts. The largest observed error times \(\kappa\) was below .041.

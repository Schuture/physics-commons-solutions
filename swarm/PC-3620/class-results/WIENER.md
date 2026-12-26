# Small tails in the absolute Fourier norm

**Theorem 30 (proved).** In either 3D problem of [NOTES.md](NOTES.md), for \(0<\delta\le1/2\), let \(0<A=\sum_{q\ne0}|v_q|<\infty\) and set \(b=\delta A\). Split the nonconstant modes into a finite symmetric set \(S\) and its complement, and put
\[
 \epsilon=A^{-1}\sum_{q\ne0,\ q\notin S}|v_q|,\quad
 J=10^4(1+\#(S\cup(S+S))),\quad L=10^5(1+\log J),\quad X=(bJ)^{1/3}.
\]
Then
\[
                       w\le 10^{20}b^2(\epsilon+X L^6).             \tag{W30}
\]
The key property is the coefficient of \(\epsilon\), independent of \(S\). In particular if \(A\) stays bounded and for every \(u>0\) the absolute sum outside some \(N(u)\) pairs is at most \(u\), uniformly over the family, then
\[
                         w=o(\delta^2)                               \tag{W31}
\]
uniformly. Indeed \(J\le10^4(2N(u)+1)^2\) for such a selection, and \(A^2\epsilon\le A u\). First take the upper limit as \(\delta\to0\), then send \(u\to0\). Zero absolute sum is covered by Theorem 1. Examples include every family obtained by arbitrary invertible linear changes of variables from a fixed periodic profile with absolutely summable Fourier coefficients. One can also move the modes independently, provided the medium remains periodic. This rules out attainment of a fixed positive multiple of the square order by these families, including for Maxwell. It does not bound the supremum over all bounded media by this smaller order.

**Idea.** First remove the scalar potential through first order by an exponential, using Theorem 1's angular choice also on the omitted tail. For second order, products involving the tail can be left as errors. Among products using only \(S\), some transfers can be arbitrarily small even when the original modes were short waves. Near zero we use transport by a Hermitian matrix along a line, with a real correction supplied by the scalar current. At intermediate transfers we solve only for the transverse components. A separate electric gradient removes the remaining longitudinal terms. The wave is localized in a large ball which need not contain a period. All steps in §§1–5 are **proved**.

## 1. First-order wave

Use \(D=-i\nabla\), \(\mu=1+\delta v_0\), \(r=\sqrt\mu\in[1/\sqrt 2,\sqrt{3/2}]\) and
\[
       \rho=\mu+b f,\qquad f=(V-v_0)/A=f_c+f_t
\]
with parts supported on \(S\) and the tail respectively. Write \(|\!|\cdot|\!|\) for the sum of Euclidean (or Hilbert–Schmidt) lengths of Fourier coefficients, using operator norms where indicated. Thus \(|\!|f|\!|=1\), \(|\!|f_t|\!|=\epsilon\). Products and contracted tensor products obey the product bound with these norms, except that scalar multiplication by the identity has the dimension factor if using Hilbert–Schmidt norms. We may assume
\[
                             X L^6\le 10^{-10} ,                     \tag{W32}
\]
since otherwise (W30) follows from Theorem 1. In particular \(b=X^3/J<X^3\).

Take \(k=rn\) with \(n\) unit and define
\[
  d_q=|q|+2k\cdot q/|q|,\qquad \Delta_q=|q| d_q \qquad(q\ne0).
\]
Retain \(S\). In the tail retain pairs with both \(|d_{\pm q}|\ge t=100 b\epsilon\), dropping the others. Denote the omitted function by \(f_d\). A zero tail requires no choices or estimates involving it. Form
\[
      \widehat F(q)=\widehat f(q)/\Delta_q\quad\text{on retained modes},
             \qquad g=DF ,
\]
using zero elsewhere including at zero. Subscripts \(c,t\) denote the contributions from \(f_c,f_t\). We can choose \(n\) such that
\[
\begin{split}
 & |d_q|\ge 1/J\qquad (q\in S\cup(S+S),\ q\ne0),\\
 &|\!|g_c|\!|\le L/1000,\quad |\!|Dg_c|\!|\le L/100,\quad
       |\!|\operatorname{Re} F_c|\!|\le JL/1000,\\
 &\|g_c\|_4\le100,\quad \|Dg_c\|_4\le400,\qquad
       \|g_t\|_4\le100\epsilon,\quad \|Dg_t\|_4\le400\epsilon,\\
 & |\!|f_d|\!|\le10^4 b\epsilon^2,\qquad
               \|b\operatorname{Re} F\|_\infty\le 1 .
\end{split}                                                        \tag{W33}
\]
Here fourth norms are cell means, and \(Dg\) is the matrix \((D_i g_j)\).

Indeed use uniform \(n\) as in §3 of NOTES.md. Failure of the simultaneous lower bounds costs probability \(\le 1/(2r\cdot10^4)\). The expectation of \(\sum_{q\in S,\ |d_q|\ge1/J}|\widehat f(q)|/|d_q|\) is at most \(1+\log J\), integrating the density \(1/(4r)\) on \(1/J\le |d|\le1\) and bounding the rest by 1. Thus exceeding \(L/1000\) costs probability at most .01. Use \(|q|/|d_q|\le1+2r/|d_q|\) for \(Dg_c\) and the paired formula \(\widehat{\operatorname{Re} F_c}(q)=\widehat f_c(q)/(d_qd_{-q})\) of (7). On each of the two sets separately use the capped sum \(Z\) of (6) with denominator \(100|d_q|\) times the absolute mass of that set. Its expectation is at most \(2/(100r)\). When it is less than one the fourth-mean estimate of §3.2 gives the desired bounds, using the same inequality for \(|q|/|d_q|\). The expected dropped mass is at most \(t\epsilon/r\) and the expected \(b|\!|\operatorname{Re} F_t|\!|\) at most \(b\epsilon/(2rt)\), as in §3.1. Impose respectively \(100t\epsilon\) and \(1/2\) as upper bounds. All failure probabilities sum to less than 1. Use \(bJL=X^3L\) and (W32) for the last claim.

As in Theorem 1, \(F\) is twice continuously differentiable for each fixed lattice, without a uniform bound on its imaginary part. The scalar wave \(u=\exp(ik\cdot x+bF)\) has modulus between \(e^{-1}\) and \(e\) and satisfies
\[
  (D^2-\rho)u/u=b^2 g\cdot g-b f_d,\qquad u^{-1}D u=D+k+b g=:\mathcal D
                                                                    \tag{W34}
\]
where the latter is conjugation of operators. Dot products in the differential expressions are bilinear.

## 2. The slow part of the quadratic term

For Maxwell put \(P=I-kk^{\mathsf T}/\mu\). For scalar use a one-dimensional component space, \(P=1\), and omit every longitudinal term including terms with \(k^{\mathsf T}\) on a component index. Define
\[
           M=(g_c\cdot g_c)I+
            \mu^{-1}f_c\big[(D+k)g_c^{\mathsf T}\big].                \tag{W35}
\]
Omit the second term for scalar. Brackets mean a matrix of functions, with differentiation applied only to the indicated coefficient. We have \(|\!|M|\!|\le L^2\) by (W33). Use the frequency thresholds
\[
                      s=b X^2,\qquad d=X,\qquad T=1/(b^2 X).
\]
A subscript \(<s\) or \(<d\) on a function keeps exactly the corresponding Fourier lengths including zero. Write
\[
        H=\tfrac12 P(M_{<s}+M_{<s}^*)P,\qquad a=\operatorname{Re}F_c,
           \qquad B_s=-(a^2)_{<s}P,\qquad \mathscr L=D^2+2k\cdot D .
\]
We claim
\[
        |\!|P M_{<s} P - H+\mathscr L B_s|\!|
                                      \le 10^3 L^2 X .              \tag{W36}
\]
This is important because the transport using \(H\) must preserve length for times much longer than \(b^{-2}\).

For the scalar part let \(p=\nabla\operatorname{Im} F_c\), so \(g_c=p-i\nabla a\), \(|\!|p|\!|\le L/1000\). The imaginary part of \(\mathscr L F_c=f_c\) gives \(\operatorname{div}p=-2k\cdot\nabla a\). Consequently
\[
 \operatorname{Im}(g_c\cdot g_c)=-2\operatorname{div}(a p + k a^2).
\]
The term \(-2i k\cdot\nabla(a^2)_{<s}\) cancels with \(2k\cdot D B_s\) on \(P\). The rest costs at most \(10 L^2(sJ+s^2J^2)\) by (W33).

For the second term of (W35), projecting on both sides leaves the convolution of \(f_c\) and the modes of \(f_c\) multiplied by \(P m(q)P/\mu\) where \(m(q)=q q^{\mathsf T}/\Delta_q\). In the adjoint at total index \(Q=q+q'\), exchange the two indices after reversing signs. Reality of \(f_c\) gives the same coefficient product with \(m(-q')\) instead. For \(0\le |Q|<s\),
\[
 \|m(q)-m(-q')\|_{\rm HS}\le
     100|Q|\,(1+1/|d_q|)(1+1/|d_{-q'}|).
\]
In fact let \(z=\max(|q|,|q'|)\), \(w'=\min(|q|,|q'|)\), and subtract the numerators over the denominator belonging to the larger length. This term costs at most twice \(|Q|\) divided by the corresponding \(|d|\). The remaining term costs at most
\[
     \frac{(w'/z)(2z+2r)|Q|}{|d_q d_{-q'}|}
\]
by subtracting the denominators. For \(z\le10\) this suffices, and for \(z>10\) both \(|d|\)'s are at least \(z/2\) since \(s<1\). Summing uses \(\sum |\widehat f_c(q)|/|d_q|=|\!|g_c|\!|\) also for reversed signs. This costs at most \(200sL^2\). Since \(sJ=X^5\), (W36) follows.

## 3. The other transfers and slow transport

Let \(B=B_s+B_1\), defining \(B_1\) by its modes
\[
 (B_1)_q=
 \begin{cases}
  -M_q P/\Delta_q & |q|\ge d,\\
  -P M_q P/\Delta_q & s\le |q|<d,\\
   0 & |q|<s .
 \end{cases}
\]
Use zero at unoccupied modes. For Maxwell also set \(C=k^{\mathsf T} M_{<d}P/\mu^2\), a row. Thus \(\mu k C=(I-P)M_{<d}P\). In the scalar convention take the whole term zero. We have
\[
 \begin{split}
 & |\!|\mathscr L B+M P-H-\mu kC|\!|\le10^3L^2 X,\qquad
       |\!|C|\!|\le10L^2,\quad |\!|D C|\!|\le10XL^2,\\
 & b^2 |\!|B|\!|\le 4X L^2,\qquad
     b^2(|\!|DB|\!|+|\!|D^2 B|\!|)\le 20 b X^3 L^2,\\
 & b^2|\!|k^{\mathsf T}B|\!|\le 2 b X^2 L^2.                        \tag{W37}
 \end{split}
\]
Here the bound involving \(D^2 B\) holds also with all second derivatives as a tensor. The first estimate is (W36) after exact cancellation on larger lengths. For the others use \(b^2 J/s=X\), \(b^2 J/d=b X^2\) and \(|q|/|d_q|\le1+2rJ\) for \(B_1\). For \(B_s\) the corresponding costs for derivatives of orders \(j=0,1,2\) are at most \(2b^2 (JL)^2 s^j\), and \(k^{\mathsf T}B_s=0\). This proves (W37).

Choose a centre \(x_0\) so that on its radius \(T\) ball, with all norms now using normalized ball measure,
\[
   \|g_c\|_4,\|g\|_4\le 10^3,\quad \|Dg_c\|_4,\|Dg\|_4\le 4\cdot10^3,
       \qquad \|g_t\|_4\le10^3\epsilon,\quad \|Dg_t\|_4\le4\cdot10^3\epsilon .
\]
Indeed averaging in \(x_0\) over a period cell recovers the fourth powers of the cell norms. Use (W33), the triangle inequality and the union bound.

In the strip \(|n\cdot(x-x_0)|\le T\) solve the transport equation
\[
                        2 k\cdot D z+b^2 H z=0                       \tag{W38}
\]
with constant initial data a unit vector in \(P\) on the central plane. Here and below a vector in \(P\) means one in its range. The ordinary equation along the direction \(n\) has coefficient \(-ib^2H/(2r)\) which is skew-Hermitian and preserves \(P\). Thus \(Pz=z\), \(|z|=1\). With
\[
        Z=(1-|x-x_0|^2/T^2)_+^4 z
\]
extended by zero, we have
\[
 \begin{split}
 &PZ=Z,\quad \|Z\|_2\ge .1,\quad \|Z\|_\infty\le1,\quad
       \|2k\cdot D Z+b^2 H Z\|_\infty\le 40 b^2X,\\
 &\|D Z\|_\infty\le10^3 b X L^2,\quad
                    \|\nabla^2 Z\|_\infty\le10^5 b^2 X^2 L^4 .
 \end{split}                                                       \tag{W39}
\]
Indeed the half-radius ball gives the norm lower bound. Since \(|\!|H|\!|\le L^2\) and derivative costs for \(H\) are at most \(s\) per order, one transverse derivative of \(z\) costs at most \(Tb^2 s L^2=b X L^2\), by variation of constants with a unitary evolution. Two derivatives cost at most \(Tb^2 s^2 L^2+2(Tb^2 s L^2)^2\) by the same argument. Differentiations can be justified by termwise differentiation of the iterated integral series on this finite strip. For derivatives in the longitudinal direction use (W38) and its first derivatives. The cutoff costs \(8/T\) and \(100/T^2\), respectively, giving (W39).

## 4. Residual through order two

Set \(Y=(I+b^2 B)Z\), using \(Y\) here for a field. Equations (W37) and (W39) give
\[
\begin{split}
 &\|Y-Z\|_\infty\le4X L^2,\quad \|Y\|_\infty\le2,\quad
          \|\nabla Y\|_\infty\le 10^4 b X L^2,\quad
                  \|\nabla^2 Y\|_\infty\le 10^6 b X L^4,\\
 &\|k^{\mathsf T}Y\|_\infty\le 2 b X^2 L^2,\\
 &\|\mathscr L Y+b^2 M Z-b^2\mu k C Z\|_\infty
                                         \le 10^7 b^2 X L^4 .
\end{split}                                                       \tag{W40}
\]
For the last bound expand
\[
   \mathscr L Y=(I+b^2 B)\mathscr L Z+
              b^2(\mathscr L B) Z+2 b^2\sum_j(D_j B)D_j Z.
\]
The terms \(-b^2 H Z\) in \(\mathscr L Z\) and \(+b^2 H Z\) in the equation for \(b^2\mathscr L B\) cancel. The other terms are bounded using \(\|D^2 Z\|_\infty\le 2\cdot10^5 b^2 X^2 L^4\), the transport cutoff error, \(\|b^2B\|_\infty\le4XL^2\) and the bounds on derivatives in (W37),(W39).

For Maxwell take the field
\[
            E=u Y-\mu^{-1} D(D\cdot(uY))+b^2 D(u C Z).               \tag{W41}
\]
For scalar take just \(E=uY\). As in (5) of NOTES.md the gradient terms are in the free electric domain, since they are in \(L^2\) with zero curl in distributions. For \(\mathcal D=D+k+b g\) introduce
\(G=\mathcal D(\mathcal D\cdot Y)\). We have in Maxwell
\[
                    \|G-b[(D+k)g^{\mathsf T}]Z\|_2
                                           \le 10^9 b X L^4.        \tag{W42}
\]
Indeed \(Q=D\cdot Y+k^{\mathsf T}Y\) has \(\|Q\|_\infty+\|\nabla Q\|_\infty\le10^7 b X L^4\) by (W40). Write
\[
 G=\mathcal D Q+b[(D+k)g^{\mathsf T}]Y+
                      b\big(g^{\mathsf T} D_i Y\big)_{i=1}^3
                       +b^2 g(g^{\mathsf T} Y).
\]
The ball fourth-norm bounds from §3, (W40), and \(b<X\) prove (W42). Also
\[
    \|\mathcal D(C Z)-k C Z\|_2\le 10^6 X L^4,qquad
    \|\rho\mathcal D(C Z)-\mu k C Z\|_2\le 10^7 X L^4,               \tag{W43}
\]
by (W37),(W39) and \(\|\rho-\mu\|_\infty\le b\).

Consequently \(\|E\|_2\ge .01\) in either case. Indeed \(\|u Z\|_2\ge .1/e\), the change to \(uY\) costs \(4e X L^2\), and (W42)–(W43) bound the other terms of (W41) together by
\[
       2e\big(10^9 b X L^4+10^4 b\big)+e b^2(20 L^2+10^6 X L^4).
\]
This is below .01 under (W32).

For Maxwell put \(L_0=\operatorname{curl}^2\) and for scalar \(L_0=D^2\). By (W34), (W41) and \(\operatorname{curl}^2=D^2 I-DD^{\mathsf T}\),
\[
  \frac{(L_0-\rho)E}{u}
     = \mathscr L Y+2 b\, g\cdot D Y+(b^2 g\cdot g-b f_d)Y
          + b\mu^{-1} f G-b^2\rho\mathcal D(C Z),                    \tag{W44}
\]
where the last two terms are used only for Maxwell. In particular no derivative of \(f\) occurs.

## 5. Price of the tail

In (W44) replace \((b^2 g\cdot g-b f_d)Y+b\mu^{-1} f G\) by \(b^2 M Z\), using the conventions for scalar. The error in ball norm is at most
\[
                     10^{11} b^2 (\epsilon+X L^4).
\]
To check this, (W42) costs at most \(2\cdot10^9 b^2 X L^4\) after the prefactor. In the other products after extracting \(b^2\), dropping \(f_d/b\) costs at most \(2\cdot10^4\epsilon^2\), replacing \(Y\) by \(Z\) in the scalar square costs \(4\cdot10^6 X L^2\), and
\[
 \|g\cdot g-g_c\cdot g_c\|_2\le 2\cdot10^6\epsilon,\qquad
 \| f[(D+k)g^{\mathsf T}]- f_c[(D+k)g_c^{\mathsf T}]\|_2
                                          \le 2\cdot10^4\epsilon .
\]
Use the ball bounds, \(\|f\|_\infty\le1\), \(\|f_t\|_\infty\le\epsilon\) and Hölder. This is where a supremum bound on the initial differentiated phase depending on \(J\) would have been too expensive.

The cross term \(2 b\,g\cdot D Y\) costs at most \(2\cdot 10^7 b^2 X L^2\). Use (W43) on the final term and (W40) for the cancellation. It follows that
\[
                 \|(L_0-\rho)E\|_2\le 10^{13} b^2(\epsilon+X L^4).
\]
The field is supported on the ball, so division by the same volume in the numerator and denominator of (4) has no effect. The lower bound for its norm proves (W30).

## 6. Tests and limitations

**Numerical.** [wiener_transport.py](scripts/wiener_transport.py) tests the angular estimates, near cancellation of integer labels at three transfer scales, the scalar current identity, (W36)–(W39) using the differentiated transport equation, and the electric lift and residual before the final spatial cutoff. It includes an example with an extra tail of absolute mass .08. In these small tests the empirical denominator cutoff is \(J=100\) and the contrasts are enlarged from the smallness range of the proof. The scalar current identity agreed to within \(10^{-16}\), and direct application of the second derivative matrix to the field agreed with (W44) to within \(10^{-12}\). See [output](output/wiener_transport.txt). The calculation with a tail gave a residual about .14 times \(b^2(X+\epsilon)\). The finite-mode estimates in Theorems 2 and 18 have better powers at fixed mode count. The purpose of this argument is uniform treatment of the remaining modes.

**Limit.** Boundedness of \(A\) alone does not imply the uniform tail hypothesis. For example the trigonometric polynomials \(N^{-1}\sum_{j=1}^N\cos(jx_1)\) have \(A=1\), and every selection of \(m<N\) pairs leaves mass at least \(1-m/N\). This example tests the hypothesis only.

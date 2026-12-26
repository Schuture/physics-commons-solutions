# A shorter propagation time and a bound for interactions at the filtering scale

**Lemma 26a (proved).** Set
\[
 A=10^5/h,\quad 0<h\le1/4,\qquad M_0=A^{10^{10}},
       \qquad M_{j+1}=M_j^{10^6},\qquad 0<\delta<4/M_{10000} ,
\]
\[
     Y=\log(2/\delta),\qquad a=\delta^{3/4},\qquad
               \rho=M_{4000}\delta^{5/4},\qquad R=10^6/\rho .
\]
Use the full-space scalar operator
\[
     H=-\Delta-1-\delta U,\qquad R_H=(|H|+\rho)^{-1/2}
\]
and trace per volume \(\tau\) of [RAYS.md](RAYS.md) R.1. Let \(U\) be real periodic with \(\|\partial^\gamma U\|_\infty\le M_0 a^{|\gamma|}\) for \(|\gamma|\le200\), and \(W\) real periodic on the same cell, \(\|W\|_\infty\le M_0\), with \(\|W\|_2^2\) the cell mean of its square. We have
\[
 \tau|R_H W R_H|^2\le M_{3000}Y^6
  \begin{cases}
        a^{-1},& \widehat W(q)=0\ \text{for }|q|<a,\\
        \|W\|_2^2+\delta^2,&\widehat W(q)=0\ \text{for }|q|<1 .
  \end{cases}                                                       \tag{O1}
\]
In particular the first bound applies even at frequencies comparable to those of \(U\), where the derivative estimate on the amplitude alone in R.6 can be too expensive.

**Plan.** In the product of two energy kernels, oscillatory terms are handled exactly as in R.6. In the nonoscillating term we isolate the first variation of the amplitude from straight rays. Its integral involves the two factors \(W\) evaluated at the ends of a segment and a derivative of \(U\) at an intermediate point. Using that point as origin makes **both** endpoints amenable to a line-average estimate. All higher variations have a bound quadratic in primitives along a straight line. The same line-average estimate suffices for these. All steps in O.1–O.5 are **proved**.

## O.1. Propagator bounds on the shorter time interval

We use the notation and proofs of R.1–R.6 with the present \(a, R, M_j\) and with \(\rho\) in place of the energy cutoff \(t\). We give the changes in detail. The relevant smallness bounds are
\[
          \delta a^2(10^4 R)^2\le M_{3900}^{-1},\qquad
          10^4 R a^2\le\delta^{1/4},\qquad
              a\sqrt{10^4 R}<1 .                                   \tag{O2}
\]
Thus the action estimates (R5)–(R8) hold. In (R9) carry the recursion through \(A_{27}\) in place of \(A_5\), so in the defect use \(\Delta_x A_{27}\). There is no change to the determinant \(A_0\). Use (R7) through 150 derivatives, which follows as there by the scaled-path induction through order 155 with constants \(M_{400}\). The scaled potential derivative bound \(M_0\) suffices. The powers in the constants cover the product rule and composition through order 200 by the same Taylor expansion estimates as in R.1 (even \(10^{10000}\) summands per operation suffice). Start the amplitude bounds through order 140 and lose two orders for each recursion. Thus (R10) through order 70 holds with \(M_{800}\) for all the amplitudes and with the powers \((s a^2)^j\) up to \(j=27\), using ten indices per recursion. For real time \(A_j\) is \(i^j\) times a real function. The proof of (R11) gives the bounds on the defect and difference from the unitary evolution with powers 27 and 28 replacing 5 and 6. Since \((Ra^2)^{28}\le\delta^7\), (R12) still holds with the displayed \(\delta^6,\delta^{12}\) and constants at most \(M_{950}\). This uses the graph argument there with \(a^2(Ra^2)^{27}\le\delta^6\).

For each \(\rho\le L\le1\) let \(B_L=b(H/L)\), \(b(z)=2\operatorname{sinc}^{64}(z/16)\), and use the kernel \(K_L\) of \(\widetilde B_L\) from R.4–R.5. The bounds (R14)–(R17) hold with \(M_{1500}\), since R.5 uses just (O2), the action and amplitude bounds and the fixed smooth time density \(\rho_b\) there. This includes the formula on \(r/2\le d=|x-y|\le 2r\), \(r\) dyadic, \(r\ge1\),
\[
    K_L(x,y)=\frac Lr\left(e^{i\phi(x,y)}c_{+,L}(x,y)
                        +e^{-i\phi(x,y)}\overline{c_{+,L}(x,y)}\right)
                                         +E_L(x,y) .               \tag{O3}
\]
The kernel is real by the choice of negative times. In this formula \(E_L\) has the bound \(M_{1500} Ld^{-6}\), and the oscillatory amplitudes and their first ten spatial derivatives have the bounds in (R15), with support requiring \(r\le10R\) and \(r L\le 10^4\). We will also use the pointwise consequence
\[
                    \int |K_L(x,y)|^2dy\le M_{1510} L               \tag{O4}
\]
and the corresponding bound in the other variable, by absolute integration of (R14) and the bounds just stated.

As in R.6, to prove (O1) at these energies it suffices to estimate
\(\tau B_L W B_J W\) for \(\rho\le L,J\le1\). This notation includes multiplication by the function \(W\). Replacement of both \(B\)'s by the approximating kernels costs at most \(M_{1000}\delta^6\) by (R12) and trace Cauchy–Schwarz. Divided by \(LJ\), this is at most \(\delta^2\). The kernel pairing from (R3) uses \(W(x) W(y)K_L(x,y) K_J(y,x)\) with periodic averaging in \(x\) and integration in \(y\). Terms with an error \(E\) and the range \(d\le2\) cost at most \(M_{1520}LJ\|W\|_2^2\) by absolute integration, using
\(\langle |W(x)W(x+z)|\rangle_x\le \|W\|_2^2\).
The terms with oscillations \(e^{\pm 2i\phi}\) cost \(M_{1600}LJ Y\|W\|_2^2\) by the proof of (R19) for these signs. The derivative and mixed-Hessian bounds used there are unchanged, including \(\sqrt r(a+1/r)\le2\). For the second case of (O1), the nonoscillating term also costs at most \(M_{1600}LJ Y\|W\|_2^2\). Indeed use four integrations by parts at both ends as in R.6 with \(W=\Delta^2 G\), \(\|G\|_2\le\|W\|_2\). We have \(r(a+1/r)^8\le 2^8(1+10Ra^8)\le 2^{10}\) on every annulus.

## O.2. Leading amplitude in the nonoscillating term

For the first case of (O1), the annuli \(1\le r\le1/a\) already cost at most \(M_{1600}LJ Y/a\) by absolute integration. Fix an annulus above that scale with \(r\le10R\). We will approximate the **sum of the two nonoscillating products** in (O3), after the factor \(LJ/r^2\). Up to a pointwise error of at most \(M_{1700}/(ar)\), this sum is
\[
                         f(d/r) A_0(d/2,x,y)^2 .                    \tag{O5}
\]
Here and below a smooth dyadic distance cutoff is included in \(f\), supported in \([1/2,2]\) with derivatives through order eight bounded by \(M_{1700}\) in its argument. This function may depend on \(Lr,Jr\). The pointwise error costs at most \(M_{1710}LJ/a\) in the pairing. If either time coefficient is outside the support range in O.1 and the critical part vanishes, the annulus can be omitted.

To verify (O5), use the time coordinate \(v=s/r\) in R.5, with phase \(rP(v)\) and stationary point \(v_0\). After removing the phase at that point, the positive-time coefficient of (O3) has value
\[
   (4\pi i)^{-3/2}\frac{\sqrt{2\pi}e^{i\pi/4}}{\sqrt{P_{vv}(v_0)}}
       v_0^{-3/2}\rho_b(Lr v_0)\sum_{j=0}^{27} A_j(rv_0,x,y)
                           +O(M_{1620} r^{-1/2}).                  \tag{O6}
\]
In fact the interval \([1/32,8]\) used in R.5 has \(P_{vv}\ge1/40000\), the time cutoff for the critical part is supported in its interior and equals one at the stationary point, and all needed time derivatives through order six are bounded by \(M_{1500}\). With the increasing coordinate
\(z=\operatorname{sgn}(v-v_0)\sqrt{2(P(v)-P(v_0))}\)
Taylor's integral formula gives a smooth change with derivatives and inverse derivatives through order four bounded by \(M_{1550}\). For instance the squared quotient \(z^2/(v-v_0)^2\) is a weighted mean of \(P_{vv}\), and \(z'=P_v/z\) is bounded below. The amplitude in the new variable is its value at zero times a smooth cutoff equal to one there, plus \(z\) times a compactly supported function bounded with one derivative. The latter contributes \(O(M_{1600}/r)\) before multiplication by \(\sqrt r\), by integrating the derivative of the quadratic exponential. The first term uses the full Gaussian oscillatory integral with an error of the same order from one integration by parts outside the cutoff. The integral \(\sqrt{2\pi/r}e^{i\pi/4}\) follows by positive Gaussian damping and its limit, or by analytic continuation of the elementary Gaussian integral. This proves (O6).

Replace \(v_0\) by \(d/(2r)\) and \(P_{vv}\) by the free second derivative there, at error \(O(M_{1630}\delta)\) by R.5. The scalar coefficient now depends only on \(d/r,Lr\) with a common constant phase for both energy cutoffs. The other positive-time coefficient is evaluated at \((y,x)\). The determinant \(A_0\) at free time is symmetric by (R6) and the determinant of a transpose. In the sum of the nonoscillating products, which uses twice the real part with one conjugate, every term with just \(A_1\) and \(A_0\) vanishes since \(A_1\) is imaginary. All terms of total order at least two cost \(O(M_{1650}(ra^2)^2)\) by (R10). The scalar product of the two free factors, using \(\rho_b\) and the dyadic cutoff, gives the stated \(f\). Finally
\[
                  r^{-1/2}+\delta+(r a^2)^2\le 4/(a r)
\]
by \(r\le10R,\ a=\delta^{3/4}\). In particular \(r^3a^5\le1\), which explains the choice of filtering scale. This proves (O5).

## O.3. Deviation of the determinant from its linear term

Write \(x=y+d\theta\), with \(|\theta|=1\), and \(X_0(v)=y+vd\theta\). Define
\[
 \Xi=\sum_{j=1}^3\sup_{0\le u\le1}
        \left|\int_0^u a^{-j}\nabla^j U(X_0(v))\,dv\right| ,
\]
using Euclidean norms of the tensors. We need the following integrated estimate for each fixed \(r/2\le d\le2r\)
\[
              \mathbb E_\theta\langle\Xi^2\rangle_y
                           \le M_{1720}Y^2/(ar).                   \tag{O7}
\]
For any interval of length \(l\le1\) and for a frequency \(q\ne0\), the average over uniform directions of the squared modulus of the integral of \(e^{i v d\theta\cdot q}\) on that interval is at most \(10l/(d |q|)\). Indeed the integrand after squaring the integral is bounded by \(\min(l^2,4/(d\theta\cdot q)^2)\). Use the uniform height coordinate. By Parseval the corresponding integrated square for the scaled \(j\)-th derivatives of \(U\) is thus at most \(M_1 l/(ar)\). We used
\[
   \sum_{q\ne0}(|q|/a)^{2j-1}|\hat U(q)|^2\le M_1/100 ,
\]
which follows by the zero and \(j\)-th derivative bounds. For the supremum split \([0,u]\) into at most one dyadic interval of each length down through the first length \(\le1/(ar)\), and one incomplete piece. At each level bound the squared contribution by the sum of the squared norms over all intervals of that level, with integrated cost \(M_1/(ar)\). The last piece costs at most \(100 M_0^2/(ar)^2\) pointwise and there are fewer than \(10Y\) levels. This proves (O7).

At time \(s=d/2\) take \(\eta=\delta a^2s^2\). Then
\[
 A_0(s,x,y)^2=1-2\eta\int_0^1 v(1-v)a^{-2}\Delta U(X_0(v))\,dv
                                 +O(M_{1800}\eta^2\Xi^2).           \tag{O8}
\]
We verify the quadratic dependence on \(\Xi\). Write \(Z=a(X-X_0)\) in (R5). Then
\[
                \|Z\|_{C^1([0,1])}\le M_{1730}\eta\Xi .
\]
In fact applying \(\mathcal G\) to a function costs at most 4 times the supremum of its primitive in this norm, by solving the Dirichlet problem by two integrations. At \(X_0\) use the first primitive in \(\Xi\), and for the difference absorb \(10\eta M_0\|Z\|_\infty\). Put \(Y_1=\partial_y X\) with \(x,s\) fixed, and \(H_2(X)=a^{-2}\nabla^2 U(X)\). We have
\[
        Y_1=(1-v)I+2\eta\mathcal G(H_2(X)Y_1),\qquad
               \|Y_1-(1-v)I\|_{C^1}\le M_{1740}\eta\Xi .
\]
Here the first inhomogeneous term relative to \((1-v)I\) uses the second primitive times a linear function, controlled by integration by parts, and \(H_2(X)-H_2(X_0)\) costs at most \(10M_0\|Z\|_\infty\). Again absorb the term with the unknown difference.

By (R8), \(-2s\partial_x\partial_y S=-Y_1'(1)\) in matrix notation, up to transpose. Thus the matrix whose determinant gives the square is
\[
                     I-2\eta\int_0^1 v H_2(X(v))Y_1(v)\,dv .
\]
Replacing its integral by \(\int v(1-v)H_2(X_0)\) costs at most \(M_{1750}\eta\Xi^2\) inside the integral estimate. To see this, pair the primitive of \(H_2(X_0)\) with \(v(Y_1-(1-v)I)\) by parts. In \(H_2(X)-H_2(X_0)\) the linear term is the scaled third derivative at \(X_0\) contracted with \(Z\), and integration by parts against its primitive and \(v Z Y_1\) has the same bound. The Taylor remainder uses \(10 M_0\|Z\|_\infty^2\). Finally the reference integral has size at most \(4\Xi\), and the determinant differs from its linearization by a constant times the squared matrix increment by the finite polynomial formula. This proves (O8). In pairing against the bounded \(W\)'s at the two ends of a segment the remainder costs, after the factor \(LJ/r^2\) and volume at this scale, at most \(M_{1810}LJ Y^2/a\) by (O7).

## O.4. The two endpoints of a segment

It remains to pair the first two terms of (O8) times (O5)'s scalar amplitude, where \(W\) has frequencies of length at least \(a\). The constant term gives convolution with \(r^{-2} f(|x-y|/r)\), whose Fourier multiplier is bounded by \(M_{1820} r/(1+r|q|)\) by rescaling and one integration by parts. This costs at most \(M_{1830}LJ/a\).

In the linear term use \(s=d/2\) and put \(G=a^{-2}\Delta U\), \(z=y+vd\theta\), \(p=vd/r,\ q=(1-v)d/r\), using \(p,q\) locally as **lengths**. For fixed \(d,v,\theta\) the change from averaging in \(y\) to averaging in \(z\) is a translation. Spherical measure in \(x-y\) gives \(4\pi d^2\,dd\) times probability in \(\theta\). Since \(d=r(p+q)\) we have \(dd\,dv=r\,dp\,dq/(p+q)\). Thus, after extracting a factor of modulus at most \(10^2 L J r\) using \(\delta a^2r^2\le1\), the pairing has the form
\[
  \mathbb E_\theta\left\langle
          G(z)\int_{[0,2]^2} F(p,q) W(z-rp\theta)W(z+rq\theta)
                     \,dp\,dq\right\rangle_z .                    \tag{O9}
\]
Here one can take \(F=(p+q)pq f(p+q)\), from the radial volume, the factor \(s^2\), \(v(1-v)\) and the Jacobian. This expression has a smooth extension to a square of side 8, zero near the boundary, with derivatives through order four bounded by \(M_{1840}\), by multiplying by fixed cutoffs equal to one on \([0,2]^2\). Its Fourier coefficients have absolute sum at most \(M_{1850}\), by four integrations by parts in a largest coordinate and summation on \(\mathbb Z^2\). Use that Fourier series inside the original square.

For any real \(\sigma\), either sign of the direction, and a given \(\theta\), take the line integral
\[
                   Z_\sigma(z,\theta)=\int_0^2
                        e^{i\sigma v}W(z\pm rv\theta)\,dv .
\]
By Parseval and uniform spherical height,
\[
 \mathbb E_\theta\langle |Z_\sigma|^2\rangle_z
     \le 20 \sum_{|k|\ge a}\frac{|\widehat W(k)|^2}{r|k|}
                                \le 20\|W\|_2^2/(ra).
\]
In fact the integral in the height of
\(\min(4,4/|\sigma\pm r|k|\cos\beta|^2)\) is bounded by extending the shifted variable to the whole real line. Each Fourier term of \(F\) therefore costs at most \(20\|G\|_\infty\|W\|_2^2/(ra)\) in (O9), by Cauchy–Schwarz. Including the extracted factor gives at most \(M_{1860}LJ/a\). The use of segment integrals for measurable periodic functions is justified by Fubini, or by approximation in squared mean for the two copies of \(W\).

## O.5. Summation

The preceding bounds give, for \(\rho\le L,J\le1\),
\[
     0\le\tau B_L W B_J W\le M_{1900} L J Y^3\,\mathcal P ,
\]
with \(\mathcal P\) the appropriate right-hand factor in (O1), since there are at most \(10Y\) annuli. For the part of the squared norm in (O1) with \(|H|\le1\) at both ends, sum dyadically using (R20)'s argument. This costs at most \(M_{1910}Y^5\mathcal P\). For cross terms with one end above 1, use the pointwise bound (O4). In fact
\[
 \tau|W\mathbf1_{|H|\le L}|^2\le \tau|W B_L|^2
                    \le M_{1920}(L\|W\|_2^2+\delta^{12})
\]
by \(B_L^2\ge\mathbf1_{|H|\le L}\), (R12) and (R3). This proves the required estimate after summation.

With both ends above 1 use
\[
      (|H|+\rho)^{-1}\mathbf1_{|H|>1}
                                \le 6(1-\Delta)^{-1}.
\]
Indeed \(1-\Delta=H+2+\delta U\) implies \(1-\Delta\le 4(|H|+1)\) in forms and also \(1-\Delta\le3(|H|+1)\), since \(\delta\|U\|_\infty<1\). Inversion reverses the latter order by testing the supremum of \(2\operatorname{Re}\langle f,g\rangle-\langle g,Tg\rangle\) for a positive invertible \(T\) on its form domain. Now use the scalar bound above energy 1. By positivity in the trace, both factors can be enlarged in turn. In the Fourier basis
\[
 \tau (1-\Delta)^{-1} W (1-\Delta)^{-1} W
   =\sum_k |\widehat W(k)|^2 (2\pi)^{-3}
         \int\frac{dp}{(1+|p|^2)(1+|p-k|^2)}
   \le \|W\|_2^2
\]
by Cauchy–Schwarz. Positive trace comparisons can first use finite sums on the smaller projection and then increase them. This proves (O1). Tensoring all scalar operators with the identity in three components multiplies the bound by three.

## O.6. Tests

**Numerical.** In filtered_rays.py, using the independent differential-equation solver of ray_action.py, the determinant remainder in (O8) divided by \(\eta^2\Xi^2\) was below .015 for the tested parameters with \(ar\) up to 65. The quadrature of (O9) on both sides of the change of variables agreed within \(4\cdot10^{-13}\), and the scaled line-average and maximal primitive integrals stayed below four in the single-frequency test. A critical-time test includes an imaginary amplitude correction and a smaller real term. Tests from R.8 apply for the other kernel and propagation estimates. No growing-time conclusion is drawn from the numerical solver.

### A strength of the second bound (proved)

For the second case of (O1), one may take an arbitrary finite Fourier sum \(W\) with \(|q|\ge1\), with no supremum assumption and with the sharper factor \(\|W\|_2^2\) alone. For real \(W\), only the replacement with approximate kernels needs checking. Write \(E_L=\widetilde B_L-B_L\) here for the operator error. Evaluation at any \(x\) after this operator has norm at most \(M_{950}\delta^6\), by the graph estimate (R12) and the Cauchy–Schwarz bound for evaluation after \((1-\Delta)^{-1}\), whose squared norm is \((2\pi)^{-3}\int(1+|p|^2)^{-2}dp<1\). These are bounded functionals with kernel rows in \(L^2\), depending continuously on \(x\) by translation continuity of the free kernel. Therefore (R3) gives \(\tau |W E_L|^2\le M_{951}\delta^{12}\|W\|_2^2\). By (O4) and the triangle inequality, \(\tau|W B_L|^2\le M_{1520}L\|W\|_2^2\). Use trace Cauchy–Schwarz on the products of the operators \(W E_L,W B_J\) and their variants. This bounds the replacement errors after division by \(LJ\) by \(M_{1530}\|W\|_2^2\). All remaining bounds for this case were already proportional to that squared norm. Complex sums follow by splitting real and imaginary parts, since the frequency range is symmetric and the triangle inequality costs at most a factor two in the squared norm. We allow \(M_{3001}\) for the constant in this form.

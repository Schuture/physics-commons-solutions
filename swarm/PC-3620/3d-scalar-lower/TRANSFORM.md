# A complex tilt and a quadratic statistic

**Summary [proved].** I obtain \(W_3(\delta)\ge .00929\,\delta^2/\log(2/\delta)\) with smooth additive media for \(0<\delta\le .106\). A complex exponential tilt of the root distribution gives a sharper bound on the integral of a characteristic function near zero. For the larger Fourier arguments I use the random edges from [RICE.md](RICE.md). A separate exponential tilt by a quadratic statistic gives the needed control on the curvature at high levels. This improves the coefficient in a single-log bound, with the same limitations for the exponent.

## 1. Parameters and notation [proved]

Use the centered ramp and the proof of RICE.md §§1–2 and 5 with
\[
 d_0=.106,\quad A=53.68,\quad L=\log(2/\delta),\quad
 n=\lceil A L/\delta^2\rceil,\qquad P=300 n.
\]
The side of the cubic cell in actual gap midpoint wavelengths is between \(P/8\) and \(P/4\). The definitions of \(L_0,N,B,M,v,y,G\) are as in RICE.md §5. Their bounds, by substitution, are
\[
 \begin{gathered}
 N>14033,\quad M/d_0<.00627,\quad .5649<v<.565,\qquad .32985<y<.32986,\\
 A L_0 y^2/v>30.37,\quad G/((1+d_0)B)>.009292,\\
 \frac{\exp(A L_0y^2/(2v))}{300(N+1)}>.934,\qquad
 \frac{\exp(A L_0y^2/(2\cdot .51))}{300(N+1)}>4.79 .                     \tag{Z1}
 \end{gathered}
\]
Use the same elementary series bounds specified there throughout this note. Put \(u=y\delta\). If the variance bound in (I3) satisfies \(nV\le.51\), use RICE.md §4 with .51 replacing \(v\). Its estimates use only the upper bound .568 on \(v\), \(nV\le v\), \(m/u\le.022\), \(t=u/v\le.08\) and \(ntu\ge30\), all valid in this case. Then (I10) suffices by the last inequality of (Z1), using the same monotonicity in \(L\) as in RICE.md §5.

Thus assume \(.51<nV\le v\), and keep \(t=u/v\le .0625\). The site variables \(x_i=n\mu_i\), gap endpoints \(A_i=n a_i,B_i=n b_i\), and \(S=\sigma n W,\ \sigma=\pm1\), are as in RICE.md §3. Write \(\mathcal D=\bigcup_i(A_i,B_i)\) for the adjusted gaps in these units. Each is contained in \((i-1+.0205,i-.0205)\). Indeed with \(q=(i-1)/n\), (J7) gives a containing centered gap of length at most
\[
  1-(.042+.286q)+2\pi\sqrt{q+1/n}/300+\pi^2/(2\cdot300^2 n)\le .959
\]
by completing the square in \(\sqrt{q+1/n}\) and using \(n\ge14000\). We also have containing lengths \(1-(.021+.286q)\) by the .0105 endpoint bound of RICE.md.

## 2. A pole in the energy form [proved]

Use the real Hilbert space completion of tests on \(\mathcal D\) in the energy norm of (E4) in [ENERGY.md](ENERGY.md). Take tests smooth on the open gaps, equal to a square root of interior distance times a smooth function near each end, and zero off the gaps. Write \(\mathcal A\) for the operator to the dual space of this energy inner product \(\mathcal E\), and \(K\) for the Hilbert transform, with kernel \(1/(\pi x)\). In a pairing on this space extend functions by zero and integrate over the line. The kernels \(K_y\) of (E4) converge strongly on \(L^2\) to the skew operator \(K\) of norm 1, by their Fourier multipliers \(-\mathrm i\operatorname{sgn}(\xi)e^{-y|\xi|}\) for transform convention \(e^{-\mathrm i x\xi}\), obtained by integrating the exponential on each half-axis. For tests \(h\), \(K h'\) in the sense of the limit with \(K_y\) represents \(\mathcal A h\) by (E4).

Let \(u_0=\mathcal A^{-1}1\) be the reference function of ENERGY.md §2 and put
\[
 J=\int u_0,\qquad nV=4J/(\pi n),\qquad \ell(h)=\int h(x)\,dx/x.
\]
The middle equality uses the energy scaling of (M1). The periodic comparison of (E5) gives \(0\le u_0\le\operatorname{arcosh}(1/\sin(.041\pi/2))/\pi<1.1\). Testing with \(h^2/u_0\) as in (M3) of [MOMENTUM.md](MOMENTUM.md) gives
\[
 \|h\|_2^2\le1.1\,\mathcal E(h,h).
\]
The quotient is admissible since the reference function is positive inside and has a nonzero leading square-root coefficient at both ends by (E3). The bounds extend by completion. We need
\[
                  Q=\|\ell\|_{\mathcal A^*}^2\le8.1,                     \tag{Z2}
\]
where a dual norm subscript refers to the inner product in use.

Enlarge the gaps to the full centered intervals of length .959, with the same \(L^2\) bound, and put \(a=.0205,\ b=1-a,\ r=\sqrt{ab}\). On the first interval alone take the solution \(h\) for right hand side \(1/x\), extended by zero. From (D6) of [RAMP.md](RAMP.md) at zero tilt, or by the same Cauchy formula with \((z-r)/(z\sqrt{(z-a)(z-b)})\), it has
\[
 h'(x)=\frac{r-x}{x\sqrt{(x-a)(b-x)}}\qquad(a<x<b).
\]
The integral of this derivative is zero by \(x=(a+b+(b-a)\cos\theta)/2\). On \(x>b\), the residual \(1/x-Kh'(x)\) equals
\[
                         H(x)=\frac{x-r}{x\sqrt{(x-a)(x-b)}} .
\]
On the first interval the residual is zero. For any original test \(f\) we consequently have
\[
 2\ell(f)-\mathcal E(f,f)
   =\ell(h)+2\int_{x\ge 1+a}H(x)(f-h)(x)\,dx-\mathcal E(f-h,f-h)
   \le \ell(h)+1.1\int_{1+a}^\infty H(x)^2 dx .
\]
The energy inequality for \(f-h\) on enlarged intervals also follows directly by the same square inequality. For clarity, if interior square-root points occur in a test, the equation for the comparison function can still be integrated against the bounded quotient. The quotient is continuous, piecewise smooth with at most interior square-root terms and has finite energy by the difference-quotient proof in (E4). The same argument gives the pairing with \(h\). This avoids a density assumption when passing between domains.

Put \(z=(b-a)/(a+b+2r)\). Integration by parts gives
\[
 \ell(h)=\int_0^\pi (1-r/x)\log x\,d\theta
        =-2\pi\log(1-z^2)<5.135 .
\]
Indeed \(x\) is a constant times \(|1+ze^{\mathrm i\theta}|^2\), and \(r/x=1+2\sum_{k\ge1}(-z)^k\cos(k\theta)\). Expand the two logarithms by their absolutely convergent series. With \(T_0=1+a\), partial fractions give
\[
 \int_{T_0}^\infty H(x)^2 dx
 =\frac1{T_0}+\frac{1-2r}{b-a}
     \left(\frac1b\log\frac{T_0}{T_0-b}-\frac1a\log\frac{T_0}{T_0-a}\right)
 <2.693 .
\]
Taking the supremum over \(f\) proves (Z2).

Define the symmetric operator
\[
      \mathcal S=\mathcal A-\ell^*\ell/(4\pi),\qquad
      c_0=1-8.1/(4\pi)>.355 .
\]
Here the subtracted quadratic form is \(\ell(f)^2/(4\pi)\). Then \(\mathcal S\ge c_0\mathcal A\). In the rest of the proof \(\|\cdot\|\) and \(\|\cdot\|_*\) use this inner product and its dual. We have
\[
         \|\ell\|_*<4.8,\qquad
         \|K f\|_*\le C\|f\|,\qquad C=1.85 .                             \tag{Z3}
\]
The first bound is \(\sqrt{8.1/c_0}\). For the second, on the real plane spanned by two test vectors take an orthonormal basis for \(\mathcal S\) with the first vector in the kernel of \(\ell\). Their \(L^2\) norms are bounded respectively by \(\sqrt{1.1}\) and \(\sqrt{1.1/c_0}\). The matrix of the skew form on this plane has norm equal to its absolute off-diagonal entry, at most \(1.1/\sqrt{c_0}<1.85\). The case of collinear vectors is immediate. Complexification does not increase the operator norm, as is seen by adding the squared real and imaginary norms.

Write \(f=\mathcal S^{-1}1\), \(R=\int f\). Solving for the scalar \(\ell(f)\) gives
\[
 R=\|f\|^2=J+\frac{\ell(u_0)^2}{4\pi-Q},\quad
 \ell(u_0)\le1.1\log(n/.0205),\quad R\le .45n .
\]
Indeed \(J\le.568\pi n/4\), and \(\log^2(n/.0205)/n\) decreases for \(n\ge14000\). With \(r_0=\sqrt J>74.8\) from §1,
\[
      (R-J)^{1/2}\le .094r_0,\qquad \sqrt R\le1.005r_0.                  \tag{Z4}
\]

## 3. The analytic equation [proved]

Write \(X=\sum x_i\) and let \(Z(z)=\mathbb E e^{zX}\) under the true distribution (8) of NOTES.md. This is entire. At any point where \(Z(z)\ne0\) form the monic polynomial \(C_z(\zeta)=\mathbb E[e^{zX}\prod_i(\zeta-x_i)]/Z(z)\) and the quotient \(H_z=C_z/\sqrt{R_*}\) of (E3). On the cuts write \(2\mathrm i g_z\) for its jump, upper minus lower. The upper and lower values sum to zero. The interchange in (T2)–(T3) still applies, hence \(\int e^{zx}g_z(x)\,dx/\sqrt{x}=0\) separately on each interval. Set
\[
 w_z(x)=\sqrt{x}\, e^{-zx}\int_{A_i}^x e^{zq}g_z(q)\frac{dq}{\sqrt q}
                \quad (A_i<x<B_i)
\]
and zero elsewhere. This is a complex test, \(g_z=w_z'+(z-1/(2x))w_z\). Cauchy's formula at infinity, and then averaging its values at \(x\pm\mathrm i y\) and letting \(y\downarrow0\), give
\[
 \begin{split}
 F'(z)&:=Z'(z)/Z(z)-\tfrac12\sum_i(A_i+B_i)
               =\frac1\pi\left(z\int w_z-\tfrac12\ell(w_z)\right),\\
 T_z w_z&=1,\qquad
 T_z h=\mathcal A h-\tfrac12 K(h/x)+zKh .                               \tag{Z5}
 \end{split}
\]
The second equation is weak on the gaps. Averaging the two values in the Cauchy integral gives \(1-K_y g_z\). The inverse square-root majorant near the edges and convergence of the derivative pairing are as in (E4).

For real \(s\), the symmetric part of \(T_s\) is \(\mathcal S\). Indeed symmetrizing with the kernels \(K_y\) gives \(\int h K(h/x)=\ell(h)^2/(2\pi)\). The operators are bounded into the dual, as \(x\ge.0205\) on the gaps. Thus \(T_s\) has an inverse of norm at most 1 from the dual. After identification by the inner product it is identity plus a bounded skew operator, which has closed range by the lower norm bound and dense range by the same bound for its adjoint. The geometric series and (Z3) give invertibility also for \(z=s+\mathrm i b,\ |b|C<1\). In this strip \(Z\) has no zero. Otherwise the logarithmic derivative in (Z5) would have a pole, whereas the right hand side stays bounded in a neighborhood of that point by the inverse formula. We may therefore use (Z5) throughout the strip.

For real \(s\), \(J_s=\int w_s=\|w_s\|^2\), so \(\|w_s-f\|^2=R-J_s\). The same identity holds for \(T_s^{-*}1\), where the inverse uses the adjoint operator, since the scalar pairing with 1 is unchanged. At zero we have
\[
                              J_0\ge J.
\]
Indeed take the momentum coordinate \(p=\sqrt x\) and the momentum function \(v_{\rm mom}\) of (M2) for the scaled edges \(A_i,B_i\). Then \(w_0(x)=2\sqrt x\,v_{\rm mom}(\sqrt x)\) by the primitive formula in (M5) at zero. Thus \(J_0=2\int_{\mathbb R}p^2v_{\rm mom}(p)dp\), and (M3) bounds this from below by \(2\cdot\frac12\int u_0\). The inverse identity \(w_s-w_0=-sT_s^{-1}K w_0\) now shows for \(|s|\le .125\)
\[
      \|w_s-f\|,\ \|T_s^{-*}1-f\|\le D_0 r_0,\qquad
                   D_0=.094+.125 C\cdot1.005 .                          \tag{Z6}
\]

For \(z=s+\mathrm i b\), write \(w_z=h+\mathrm i j\) with real \(h,j\). Then
\[
 j=-b T_s^{-1}K h,\quad h=w_s+bT_s^{-1}Kj,\quad
 \|Kh\|_*\le U r_0,\quad \|h-w_s\|\le E r_0,\quad
 U=\frac{1.005 C}{1-b^2 C^2},\quad E=b^2 C U.
\]
These inequalities follow by substitution and (Z3)–(Z4). Testing the two equations gives
\[
 \int h=\|h\|^2-\|j\|^2=R-\|h-f\|^2+\|j\|^2 .
\]
Consequently, for \(0<|b|\le.28\),
\[
 \begin{split}
 \pi\frac{\operatorname{Im}F'(s+\mathrm i b)}b
 &=\int h-\left\langle T_s^{-*}(s1-\ell/2),K h\right\rangle\\
 &\ge J\left[1-(D_0+E)^2-
              \left(.125(2D_0+E)+\frac{4.8}{2\cdot74.8}\right)U\right].  \tag{Z7}
 \end{split}
\]
For the term with \(s1\), subtract \(h\) from \(T_s^{-*}1\) inside the pairing, using skew symmetry. The bracket decreases with \(|b|\) and exceeds .632 at .11 and .11 at .28.

## 4. Integrating the characteristic function [proved]

For \(\phi\) as in (I5) take \(s=-2\sigma t\), \(b=-2\sigma\tau\). Its modulus is \(|Z(s+\mathrm i b)/Z(s)|\). The derivative of \(\log|Z(s+\mathrm i b)|\) in \(b\) is \(-\operatorname{Im} F'(s+\mathrm i b)\). Thus by (Z7) and \(4J/(\pi n)>.51\),
\[
 |\phi(\tau)|\le
 \begin{cases}
   e^{-.32 n\tau^2/2},& |\tau|\le .055,\\
   e^{-.32 n(.055)^2/2},& .055\le|\tau|\le .14 .
 \end{cases}
\]
For larger arguments use the last table of RICE.md §3. For the tail of \(e^{-.0155n\tau^2}\) above .14, insert \(\tau/.14\) and integrate. Hence \(\sqrt n\int_{-1000}^{1000}|\phi|/(2\pi)\) is at most
\[
 \frac1{\sqrt{.64\pi}}+\frac{\sqrt n}{\pi}\left(
 .085 e^{-.16 n(.055)^2}+\frac{e^{-.0155 n(.14)^2}}{.031 n\cdot.14}
 +.15e^{-.015 n(.25)^2}+.6 e^{-.011 n(.4)^2}
 +e^{-.0013n}+998 e^{-.0044 n}\right)<.72 .
\]
The terms after the constant decrease for \(n\ge14000\), and substitution there gives less than .718. Use (I8) with 2.32 and 2.36 replaced by .73 and .74 respectively, since \(.72e^{.2t}<.73\) and \(.72 e^{.4t}/.9999<.74\).

## 5. A quadratic tilt [proved]

Write \(T=\sum_i(a_i^2+b_i^2-2\mu_i^2)\) as in (I9). We claim
\[
        \mathbb E e^{\sigma n\lambda T}
         \le \exp\big(\lambda+.70 n\lambda^2/2\big),
                \qquad 0\le\lambda\le.065,\quad \sigma=\pm1.             \tag{Z8}
\]
For the plus sign use the true law. For the minus sign it suffices to prove this under the reference law, since the extra factor \(\prod_i x_i^{-1/2}\) decreases and \(e^{-n\lambda T}\) increases in every coordinate. Use the covariance argument in MOMENTUM.md §4. Set \(\beta=1/2\) for the plus sign and \(\beta=0\) for the minus sign, \(\alpha=4\sigma\lambda/n\). Denote by \(\mathbb E_*\) the expectation for the respective law tilted by \(e^{\sigma n\lambda T}\), so its extra weight relative to the original reference law is proportional to
\[
                     \prod_i x_i^{-\beta}e^{-\alpha x_i^2/2}.
\]

Repeat the polynomial construction in (Z5), with this positive weight. For the jump \(2\mathrm i g\) the weighted integrals vanish separately, the polynomial has a simple zero in each interval, and as in (E3) the sign of \(g\) changes from positive to negative. Define \(w\) by the same primitive, integrating \(x^{-\beta}e^{-\alpha x^2/2}g\) from the left end and dividing by \(x^{-\beta}e^{-\alpha x^2/2}\). Thus \(w\ge0,\ g=w'-\alpha x w-\beta w/x\). Put
\[
     J_w=\int w,\quad U_w=\int x w,\quad I_w=\int x^2w,\quad H_w=\ell(w).
\]
The coefficient of \(\zeta^{-2}\) in the quotient gives
\[
 \mathbb E_* T+\tfrac12\mathbb E_* W^2
             =\frac4{\pi n^2}\left((1+\beta)J_w+\alpha I_w\right).        \tag{Z9}
\]
Indeed before averaging, the logarithm of \(\prod(\zeta-x_i)/\sqrt{R_*(\zeta)}\) at infinity has coefficients \(nW/2\) and \(n^2T/4\) in orders 1 and 2. Exponentiate and average, and equate the second coefficient with \(-\int xg(x)dx/\pi\).

The weak equation \(Kg=1\) gives
\[
 \begin{split}
 \mathcal E(w,w)&=J_w-\alpha J_w^2/(2\pi)+\beta H_w^2/(2\pi),\\
 \mathcal E(xw,xw)&=I_w+
      \frac{J_w^2+\alpha U_w^2+\beta(2U_w H_w+J_w^2)}{2\pi}.               \tag{Z10}
 \end{split}
\]
For the latter use (M4) with \(x\) replacing \(p\). In the pairing against \(x^2 w\), the symmetrized numerators divided by \(x-y\) for the \(xw\) and \(w/x\) terms are \(xy\) and \(x/y+1+y/x\) respectively, apart from the common factor \(w(x)w(y)\). Both identities follow using \(K_y\) and passage to the limit as for (M6).

For the plus sign, \(\|w\|^2\le J_w\) by the first equation, so \(J_w\le R\) by Cauchy with \(f\) of §2, and \(H_w\le4.8\sqrt{J_w}\). For the minus sign, Cauchy with \(u_0\) gives \(J_w\le J/(1+\alpha J/(2\pi))\), less than \(.47n\) by \(4J/(\pi n)\le.568\) and \(\lambda\le.065\). Thus in both cases \(J_w\le .47n,\ U_w\le n J_w\).

To control \(I_w\), apply the vertical-strip proof of (I4) to the nonnegative trace \(xw\) and the centered enclosing intervals of lengths \(1-\ell_i'\), where \(\ell_i'=.021+.286(i-1)/n\). Its harmonic extension has energy \(\mathcal E(xw,xw)\), either by the Fourier formula for the Poisson kernel and (E4), or by integration by parts as there. For each strip the integral of \(xw\) on the bottom equals the gradient pairing with the periodic solution, since the trace vanishes outside the enclosing gap. Bound the other \(x\) by \(i\) in that integral, then use Cauchy. This proves
\[
 I_w^2\le I_*\mathcal E(xw,xw),\qquad
 I_*=\sum_{i=1}^n i^2\frac{-\log\sin(\pi\ell_i'/2)}{\pi},\qquad
                         \frac{16 I_*}{\pi n^3}<.6 .
\]
For the numerical bound bin \((i-1)/n\) into 50 equal intervals. An explicit upper bound is
\[
 \frac{16}{\pi^2}\left(\frac1{50}+\frac1{14000}\right)
 \sum_{k=0}^{49}\left(\frac{k+1}{50}+.0001\right)^2
     \left(-\log\sin\left(\frac\pi2(.021+.286 k/50)\right)\right)<.599 .
\]
One can substitute the degree-seven lower sine polynomial followed by the log series used at (Z1).

If \(I_w^2\le I_*(I_w+e)\) with \(e\ge0\), then \(I_w\le I_*+e\). For the plus sign use the correction term of (Z10) as \(e\). Its contribution to \(16 I_w/(\pi n^3)\) is at most, for \(j=.47\),
\[
 \frac{16}\pi\left(\frac{3j^2}{4\pi n}
 +\frac{4.8j\sqrt j}{2\pi\sqrt n}+\frac{4\cdot.065 j^2}{2\pi}\right)<.058.
\]
For the minus sign discard the nonpositive term with \(\alpha\), so the correction after scaling is at most \(16j^2/(2\pi^2 n)<.0001\). In particular (Z9) for the plus sign already yields \(\mathbb E_* T\le1/n+.70\lambda\) since \(6j/\pi<1\).

For the minus sign we also need \(\mathbb E_* W^2\). Under the tilted reference law for \(-T\), \(W\) lies in stochastic order between its values under the reference law tilted by \(-2n\lambda W\) in the exponential and under the untilted reference law. Indeed \(-T\) increases in the roots and \(-T+2W\) decreases, by \(0\le\mu_i\le1\). Apply the same covariance proof as at the start of this section to the corresponding density ratios. For the positive part squared use \(\mathbb E_{\rm ref} W^2\le v/n\) by (E6)'s proof with \(4J/(\pi n)\le v\). For the negative part under the linear tilt, the tail of \(-W\) above \(2v\lambda+x\), \(x\ge0\), is at most \(e^{-nx^2/(2v)}\). In fact for \(s\ge0\) the derivative of \(\log\mathbb E_{\rm ref}e^{-nsW}\) is at most \(nvs\) by (E3)–(E4). Integrate from \(2\lambda\) to \(2\lambda+x/v\) and use the exponential bound. Integrating the tail gives
\[
 \mathbb E_* W^2\le (2v\lambda)^2
         +4v\lambda\sqrt{\pi v/(2n)}+3v/n .
\]
Half this is bounded by \(.052\lambda+1/n\) on our range. Therefore (Z9) yields \(-\mathbb E_* T\le1/n+.70\lambda\) also. Integrating the two signed mean bounds from zero proves (Z8).

## 6. Finishing the excursion estimate [proved]

Use the notation of RICE.md §4, in particular \(D=e^{-ntu/2}/\sqrt n\), the functions \(k,H\) and mass \(a>.9999\). Use (Z8) with \(\lambda=1.8u\le.065\), obtaining
\[
 \mathbb E(\sigma T-1.28u)_+
 \le\frac{\exp(.065-nu^2(1.28\cdot1.8-1.62\cdot.70))}{1.8nu}
 \le .004\,uD/t .                                                       \tag{Z11}
\]
For the last inequality divide by \(vD\) and use \(nu^2\ge30v\ge16.74\) and \(1/(2v)\le1/(2\cdot.558)\). This gives a ratio below .00265.

Since \(\mathbb E(T-W^2)=0\), the identity in (I9) and \(0\le H\le1\) now give
\[
 \begin{split}
 \mathbb E[k(S)(S')^2]
 &\le2n\left(1.28u\mathbb E H(S)+
     \mathbb E[H(S)(S/n)^2]+\mathbb E(\sigma T-1.28u)_+\right)\\
 &\le2nu(1.321\cdot .74+.004) D/t.
 \end{split}
\]
Here \(P_2\le(1.022^2+.070+.003)u^2\) in (I8), \(u\le.036\), and we use the constants of §4. With \(\mathbb E k(S)\le.73 D\) this replaces (I10)'s prefactor by at most
\[
 \frac{P}{.9999}\left(\sqrt{2\cdot.568(1.321\cdot .74+.004)\cdot.73}
             +\frac{2\cdot.74}{P}\sqrt{.568/30}\right)<.91P .
\]
By (Z1) this proves positive probability of success, since \(2+1/L_0<A y^2/(2v)\) as required for the same decreasing estimate in \(L\). Apply the tensor-sum construction in RICE.md §5 to conclude.

## 7. Checks and scope

**Numerical.** The script scripts/analytic_tilt.py with output scripts/analytic_tilt.out checks the pole solution and exterior residual, compares the complex primitive with the derivative of the moment determinant, and tests (Z9)–(Z10) and the strip Cauchy bound for one through twelve gaps. Principal-value quadrature for the two weighted energies gives discrepancies below \(10^{-11}\). The script also evaluates the margins at each threshold. For instance the upper bound for the squared dual norm in (Z2) is about 8.09661 and the two sides in the final prefactor comparison, after division by \(P\), are bounded by .91 from above and .934 from below respectively.

**Failed approach [refuted as a justification].** An earlier idea for (Z2) was to map the first vertical strip to the half-plane and use a single Dirichlet interval there. It would require zero trace on the vertical sides or a zero normal derivative for the comparison function there. The mapped Dirichlet solution need not have this normal derivative, and the original test trace on the sides is unrestricted. Section 2 instead treats the first interval on the full line and includes its exterior term.

**Dependencies [proved as used].** All inputs are specified above, with the period construction and tensor-sum argument inherited from RICE.md. No additional specialized published theorem is used. This argument does not give a logarithm-free width.

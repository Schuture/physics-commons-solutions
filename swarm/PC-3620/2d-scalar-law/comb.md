# Nearly optimal periods for separable media

**Proved.** The construction below improves the period and the width constant in Theorem 1 of [NOTES.md](NOTES.md). For \(0<\delta\le 1/2\), set
\[
       L=\log(2/\delta),\qquad m=\left\lceil(200+36L)/\delta^2\right\rceil .
\]
There is a separable medium with
\[
 \begin{split}
       w&\ge\frac{.192\delta^2}{(1+\delta)(201+36 L)}
                       \ge 7\cdot10^{-4}\delta^2/L,\\
       \text{square side in wavelengths}&=
                2\cdot10^8 m\sqrt{\lambda_{\rm mid}}/(2\pi),
 \end{split}                                                     \tag{F1}
\]
with the same midpoint bounds as in Theorem 1. Conversely, in a separable medium with **any positive width gap**, each coordinate period in wavelengths is at least \(5\cdot10^{-8}\delta^{-2}\) for \(0<\delta\le10^{-4}\). Thus both the gap and the period of this construction have the best possible powers in the separable class, up to logarithms.

The estimate on necessary periods is independent of the construction. To attain (F1) we vary the endpoints of a one-dimensional finite-gap spectrum to make the translation frequencies commensurate. We give the quantitative deformation argument in full. It uses real integrals over the gaps, one polynomial identity and an estimate on the primitive of a square root differential. No inverse spectral theorem about prescribed periods is assumed.

## 1. Necessary periods (proved)

Use §5 of [NOTES.md](NOTES.md). In coordinates with gap midpoint 1, after subtracting the two means we have zero mean real periodic potentials of norms at most \(2\delta\) with spectra \(\Sigma_1,\Sigma_2\). By (2)–(3) some \(E_0\in[1-\delta,1+\delta]\) lies outside their sum. Use \(\delta\le10^{-4}\). For each spectrum (16) gives
\[
    \int_{1/5}^{4/5}\operatorname{dist}(t,\Sigma_j)\,dt
                                      \le2800\delta^2 .
\]
Consider gaps of \(\Sigma_2\) meeting \(E_0-[.3,.7]\). They lie inside \([1/5,4/5]\), since every positive energy is within \(2\delta\) of the spectrum by cutoff plane waves. Indeed this also gives spectral points on both sides within \(5\delta\) of any energy in the indicated interior interval. For their lengths \(b_i\),
\(\sum b_i^2\le11200\delta^2\)
by integrating the two linear pieces of the distance on each gap.

Let \(N\) be the number of these gaps. All points of \(\Sigma_1\) in \([.3,.7]\) must lie in the gaps reflected by \(t\mapsto E_0-t\). Put \(r=28000\delta^2<.05\). At least \(.2\) in measure of \([.35,.65]\) lies within \(r\) of \(\Sigma_1\), by the integral bound. The closest points used here lie in \([.3,.7]\). Thus for finite \(N\)
\[
                  .2\le\sum_i b_i+2rN
                     \le\sqrt{11200N}\delta+56000N\delta^2 .
\]
It follows that \(N>10^{-6}\delta^{-2}\).

For a period \(P\) of the second potential, \(N\le2P+2\). To check this, each of the distinct left endpoints has a periodic or antiperiodic solution on the cell. Indeed the determinant-one monodromy of §5.1 of the notes gives spectrum wherever its trace lies strictly between \(-2\) and 2. Outside the closed trace interval its two real multipliers give opposite exponentially decreasing solutions at the two ends. A Green kernel as in §2.1 there then has a bound \(C\exp(-c|x-y|)\) for some \(c>0\), by writing the solutions cell by cell. It gives a bounded inverse on \(L^2\) by integration of this majorant and the differential equation, first for compactly supported input and then by closedness and self-adjointness. Thus an endpoint has trace \(\pm2\) and a multiplier \(\pm1\). For each boundary condition the endpoint energies at most 1 supply orthogonal functions by integration by parts. On their span the free kinetic form is at most \(1+2\delta<2\) times the squared norm. Projection onto free waves of squared frequency at most 2 is injective there. These waves have frequencies \(2\pi(k+\alpha)/P\), with \(k\) integral and \(\alpha=0,1/2\), so each count is at most \(1+\sqrt2P/\pi\). This proves the bound on \(N\). It yields \(P\ge .49\cdot10^{-6}\delta^{-2}\), and division by \(2\pi\) gives the stated period bound. Interchange the factors for the other period. As in §5.2 of the notes, nonzero projections of oblique periods are themselves periods of the corresponding factors.

## 2. Gap parameters and frequencies (proved)

Use \(m\ge2,\ h=(m-1/2)^{-1}\). For now take any endpoints satisfying
\[
   \left|e_j^\pm-(j-\tfrac12\pm .299)h\right|\le .001h,\qquad
             1\le j\le m .                                      \tag{F2}
\]
Use \(J_j=(e_j^-,e_j^+)\) with center \(c_j\), half-width \(a_j\), \(\mu_j=c_j+a_j\cos\phi_j\),
\[
 \mathcal R(z)=z\prod_j(z-e_j^-)(z-e_j^+),\qquad
 D_j(t)=\prod_{k\ne j}\operatorname{sgn}(j-k)
                         \sqrt{(t-e_k^-)(t-e_k^+)}
                   \quad(t\in\overline J_j).
\]
For any polynomial \(p\) set
\[
 \mathcal L_j(p)=
    \frac1\pi\int_0^\pi
            \frac{p(\mu_j)}{\sqrt{\mu_j}\,D_j(\mu_j)}\,d\phi_j
    =\frac{(-1)^{m-j}}\pi\int_{J_j}\frac{p(t)\,dt}{\sqrt{-\mathcal R(t)}} .
                                                               \tag{F3}
\]

The proof of (5)–(8) in the notes applies verbatim to this list, replacing \(a\) by \(a_j\) in \(\mu_j\) and by \(a_k\) in the individual factors of \(D_j\). Specifically \(X_j=2\sqrt{\mu_j}D_j(\mu_j)/\prod_{k\ne j}(\mu_j-\mu_k)\), \(Q=2\sum(c_j-\mu_j)\), and \(F_x(\mu_j)^2=-4\mathcal R(\mu_j)\) follows by differentiating \(\mu_j\). The proof of the spectral inclusion (5) uses precisely this identity and the disjoint positive gaps. The interpolation for \(AX=\nu\) and the Vandermonde formula (8) hold for arbitrary distinct ordered centers and \(\mu_j\) in their respective closed gaps. Hence the Abel map is still a diffeomorphism, with averaged matrix \(\bar A\) invertible and rows given by
\[
      \bar A_{ij}=\sqrt{c_i}\mathcal L_j(p_i),\qquad
                 p_i(z)=\prod_{k\ne i}(z-c_k).
\]
On the flat torus with coordinates \(\bar A^{-1}\mathcal A(\phi)\) and periods \(2\pi\) the velocity is \(2k\), where
\[
        \ell(p):=\sum_j k_j\mathcal L_j(p)=[z^{m-1}]p
                       \quad\text{for }\deg p\le m-1.            \tag{F4}
\]
In fact \(2k=\bar A^{-1}\nu,\ \nu_i=2\sqrt{c_i}\), so (F4) holds on the basis \(p_i\). The entries of \(k\) are smooth functions of the endpoints by (F3) in angular coordinates and invertibility. We use \(\ell\) for the weighted integral also on polynomials of higher degree, without the last equality of (F4).

## 3. Differentiating the frequencies (proved)

There is a unique monic polynomial \(P\) of degree \(m\) with \(\mathcal L_j(P)=0\) for all \(j\), by the invertibility in (F4). It has one simple root \(d_j\) in each \(J_j\) since it must change sign there. For any endpoint \(e=e_j^\pm\),
\[
       \sum_l(\partial_e k_l)\mathcal L_l(p)
              =p(e)\frac{P(e)}{2\mathcal R'(e)}
                    \qquad (\deg p\le m-1).                     \tag{F5}
\]
Here the derivative varies that one endpoint alone.

For a polynomial held fixed in differentiation, we first have
\[
  (\partial_e\mathcal L_l)(p)=
      \frac12\mathcal L_l\!\left(\frac{p(z)-p(e)}{z-e}\right)
                                  +p(e)(\partial_e\mathcal L_l)(1).
\]
For example, apply the integral formula to a polynomial \((z-e)q(z)\) allowing \(e\) to vary with the endpoint. The derivative of the integral is \(-\mathcal L_l(q)/2\), including the derivative of \((z-e)\). If \(l=j\) the integrand vanishes like a square root at the moving end and its derivative is integrable. One can remove a piece of length \(\epsilon\) there first, with the moving boundary term \(O(\sqrt\epsilon)\) and the differentiated tail \(O(\sqrt\epsilon)\) uniformly near the chosen parameters. This proves the formula by linearity.

Introduce the antisymmetric polynomial
\[
   B(z,t)=\frac{\mathcal R'(z)+\mathcal R'(t)}{z-t}
                  -2\,\frac{\mathcal R(z)-\mathcal R(t)}{(z-t)^2}.
\]
It is the difference of the two partial derivatives of the first divided difference. Since \(\mathcal L_l(\mathcal R')=0\) by integrating a derivative, differentiate this zero and use
\(\partial_e\mathcal R'(z)=-(d/dz)(\mathcal R(z)/(z-e))\).
The preceding formula gives
\[
  2\mathcal R'(e)(\partial_e\mathcal L_l)(1)
                              =(\mathcal L_l)_z B(z,e).
\]
Moreover
\[
                        P(t)=-\ell_z B(z,t).                    \tag{F6}
\]
Indeed \(B\) has total degree \(2m-1\). Its terms of degree \(>m\) in \(t\) are annihilated by \(\ell_z\) using (F4), and the coefficient of \(z^{m-1}t^m\) is \(m-(m+1)=-1\) by the divided difference. The right side of (F6) is therefore monic of degree \(m\). Each double integral \((\mathcal L_i)_t(\mathcal L_l)_z B(z,t)\) is zero. For \(i=l\) use antisymmetry. For \(i\ne l\), after division by \(\sqrt{-\mathcal R(t)}\sqrt{-\mathcal R(z)}\), the two parts
\[
    \frac{\mathcal R'(z)}{z-t}
                     -\frac{2\mathcal R(z)}{(z-t)^2},
       \qquad
    \frac{\mathcal R'(t)}{z-t}
                     +\frac{2\mathcal R(t)}{(z-t)^2}
\]
are derivatives in \(z,t\), respectively. Their primitives are \(-2\sqrt{-\mathcal R(z)}/((z-t)\sqrt{-\mathcal R(t)})\) and the analogous expression with the square roots interchanged and the same \(z-t\). They vanish at both ends of integration. This proves (F6). Finally differentiate (F4). The term with the divided difference of \(p\) vanishes by its degree, and the formulas above give (F5).

For later use, under the pullback of uniform measure from the flat torus,
\[
             \mathbb E\prod_j(z-\mu_j)=P(z),\qquad
             \mathbb E Q=2\sum_j(c_j-d_j).                     \tag{F7}
\]
To see the first assertion, by (8) the density with respect to the product of the uniform angular measures is proportional to the Vandermonde determinant in the \(\mu_j\)'s times the product of the absolute weights in (F3). Multiplication by \(\prod_j(z-\mu_j)\) gives the Vandermonde with one extra variable \(z\). Integrating \(z\) by \(\mathcal L_i\) makes two of its integration measures proportional and hence gives zero. The expectation is monic, proving the assertion by uniqueness. Comparing the next coefficients gives the mean formula.

## 4. Uniform bounds on the differential (proved)

Pass to the momentum variable \(\zeta\). Let \(\mathcal I\) consist of the \(2m\) slits \(I_j=[l_j,r_j]=[\sqrt{e_j^-},\sqrt{e_j^+}]\) and \(-I_j\). Use
\[
 Y(\zeta)=
    \frac{P(\zeta^2)}{\prod_j\sqrt{(\zeta^2-e_j^-)(\zeta^2-e_j^+)}}.
\]
Each square root is the composition with \(\zeta^2\) of the branch growing as \(z\) on the energy plane cut along the gap. For example use \((z-e_j^-)\sqrt{(z-e_j^+)/(z-e_j^-)}\) with the principal inner root. Thus \(Y\) is even, real positive on the uncut real intervals, with purely imaginary upper boundary values on the slits. On \(I_j\) the upper imaginary part is positive to the left of \(\sqrt{d_j}\), negative to its right. Reflection \(t\mapsto-t\) negates that imaginary part, giving the same ordering of signs on \(-I_j\). Its integral over each slit is zero by \(\mathcal L_j(P)=0\) and the change of variable \(z=t^2\).

There is a single-valued primitive \(K\) of \(Y\) off the slits with \(K(\zeta)=\zeta+O(\zeta^{-1})\) at infinity. Indeed \(Y=1+O(\zeta^{-2})\) and its period around each slit vanishes by the preceding integral. One can deform a simple contour onto the enclosed slit boundaries by the plane integration formula for holomorphic functions, with the endpoint arcs tending to zero because the singularity is only an inverse square root. General polygonal loops can be split into simple ones, which suffices for constructing the primitive by integration along polygonal paths. This normalization gives conjugation symmetry. The primitive has continuous upper and lower values up to the endpoints, real on the uncut real intervals. Across a slit \(I=[l,r]\) its upper value is \(K_I+i v(t)\) with \(K_I\) real constant and \(v(t)\) positive inside, zero at the ends, by the order of signs just proved.

Write \(D_I(\zeta)=\sqrt{(\zeta-l)(\zeta-r)}\sim\zeta\) and \(B_I=(K-K_I)/D_I\). The latter extends holomorphically through \(I\). In its interior numerator and denominator both change sign in the determination from the opposite side. At either endpoint each is a square root times an analytic function and the denominator's analytic factor is nonzero. The jump of \(K\) on the slits is \(2iv\), and that of \(B_I\) on the other slits is \(2iv/D_I\). Therefore
\[
 \begin{split}
   K(\zeta)&=\zeta+\frac1\pi\sum_{I\in\mathcal I}
                         \int_I\frac{v(t)\,dt}{t-\zeta},\\
 B_I(x)&=\frac{v(x)}{\sqrt{(x-l)(r-x)}}=
      1+\frac1\pi\sum_{I'\ne I}
              \int_{I'}\frac{v(t)\,dt}{(t-x)D_I(t)}\qquad(x\in I).
 \end{split}                                                     \tag{F8}
\]
The ratios at endpoints denote limits. For either formula subtract the polynomial part at infinity, divide by the variable minus the evaluation point and integrate on a large circle with small regions around the slits and evaluation point removed. The boundary integral is zero by the Cauchy–Riemann equations and plane integration by parts. The outer contribution vanishes in the limit, the small clockwise circle gives \(-2\pi i\) times the value, and only the stated jumps remain. Also, comparing the coefficients of \(\zeta^{-2}\) in \(Y=K'\),
\[
                      \sum_j(c_j-d_j)=\frac1\pi\sum_I\int_I v.
                                                                  \tag{F9}
\]

Here are details of a contraction estimate for (F8). Let \(w_I\) be the half-length. Define \(g(u)=(1+u)/\sqrt{1+2u}-1\) for \(u\ge0\). We will show
\[
     \max_I\sum_{I'\ne I}
      g\left(\frac{w_{I'}}{\operatorname{dist}(I,I')}\right)
                                        <\frac23 .              \tag{F10}
\]
In fact \(0\le g(u)\le u^2/2\) and \(g\) is increasing, by \(g'(u)=u/(1+2u)^{3/2}\). For \(x\in I,\ t\in I'\ne I\), the denominator \((t-x)D_I(t)\) is positive and at least \(\operatorname{dist}(t,I)^2\). For \(w=w_{I'}\) and \(D=w+\operatorname{dist}(I,I')\),
\[
 \frac1\pi\int_{-w}^w \frac{\sqrt{w^2-y^2}}{(D+y)^2}\,dy
         =\frac{D}{\sqrt{D^2-w^2}}-1 =g\left(\frac{w}{D-w}\right).
\]
For instance the version with first power in the denominator equals \(D-\sqrt{D^2-w^2}\), by \(y=w\cos t\) and polynomial division, using \(\int_0^\pi (D+w\cos t)^{-1}\,dt=\pi/\sqrt{D^2-w^2}\) by \(\tan(t/2)\). Differentiate in \(D\). Thus (F10) and the factorization of \(v\) in (F8) imply \(1\le B_I\le3\) on each slit, by taking the maximum over all of them.

For the proof of (F10) take \(I=I_j\) by symmetry, and write \(\alpha=.30,\ b=.5+\alpha=.8\). Enclose \(I_k\) in
\(\sqrt h[\sqrt{k-b},\sqrt{k-.5+\alpha}]\), of half-length
\(\alpha\sqrt h/(\sqrt{k-b}+\sqrt{k-.5+\alpha})\).
We use \(\sum_{s\ge2} s^{-2}<.65\) by summing through 10 and integrating thereafter. The negative slit for \(k=1\) has ratio \(w_{I_1}/\operatorname{dist}(I_j,-I_1)\le1/4\), since the distance is at least \(2\sqrt{.2h}\). The remaining negative slits have distances at least \(\sqrt{h(k-b)}\). Thus all negative slits together contribute at most
\[
        1/32+\alpha^2\sum_{k\ge2}(k-1)^{-2}/8
                       \le 1/32+\alpha^2/4<.054 .
\]

For \(k>j\), rationalizing the lower bound on the distance gives
\(w_{I_k}/\operatorname{dist}(I_j,I_k)\le\alpha/(s-2\alpha)\)
where \(s=|j-k|\). For \(k<j\) there is an extra factor bounded by
\((1+\sqrt{1+s/(k-b)})/2\).
Indeed the ratio after rationalizing has numerator \(\sqrt{j-b}+\sqrt{k-.5+\alpha}\) and denominator \(\sqrt{k-b}+\sqrt{k-.5+\alpha}\). The square of this factor is at most \(1+s/(2(k-b))\). The positive slits at \(s=1\) therefore contribute at most
\[
          g(.75)+g\big(.75(1+\sqrt6)/2\big)<.107+.212.
\]
For \(s\ge2\) use \(g(u)\le u^2/2\) and \(s-2\alpha\ge(1-\alpha)s\). The sum of \(1/(s(k-b))\) over \(k<j,\ s\ge2\) is bounded by \(1/(2(1-b))+1\). Indeed separate \(k=1\) and bound the rest by the full convolution of \(1/r\) at \(j-1\), equal to \(2\sum_{r=1}^{j-2}(1/r)/(j-1)\le1\) for \(j\ge3\) by induction. Thus the contribution at \(s\ge2\) is at most
\[
  \frac{\alpha^2}{2(1-\alpha)^2}
         \left(2\cdot.65+\frac12\left(\frac1{2(1-b)}+1\right)\right)<.281.
\]
This proves (F10). Since \(\int_I v\le 3\pi w_I^2/2\) by the semicircle integral, (F7) and (F9) give
\[
         0\le\mathbb E Q\le6\sum_{j=1}^m w_{I_j}^2
             \le .135h(6+\log m).                              \tag{F11}
\]
Indeed \(w_{I_j}^2\le\alpha^2 h/(4(j-b))\). This last bound on the mean is less than \(.06/\sqrt m\) when \(m\ge900\), by evaluation at 900 and monotonicity of \((6+\log m)/\sqrt m\) and \(mh\).

On \(\overline J_j\) put
\[
    A_j(t)=\prod_{k\ne j}
          \frac{|t-d_k|}{\sqrt{(t-e_k^-)(t-e_k^+)}} .
\]
At either endpoint \(e\) of this gap, comparison of the absolute coefficients of \(1/\sqrt{|\zeta-\sqrt e|}\) in \(Y=K'\) gives
\[
   |e-d_j|A_j(e)=a_j B_{I_j}(\sqrt e)
          \sqrt{\frac{2\sqrt e}{r_j+l_j}}\ \in\
                    [.8a_j,3.5a_j].                              \tag{F12}
\]
Specifically the respective coefficients are \(|e-d_j|A_j(e)/(2\sqrt{a_j\sqrt e})\) and \(B_{I_j}(\sqrt e)\sqrt{r_j-l_j}/2\), and \(l_j/r_j\ge1/2\). In particular \(A_j(e)\ge.4\), and at the endpoint farther from \(d_j\) we have \(A_j(e)\le3.5\). To control \(A_j\) across the full interval, note that
\[
  |(\log A_j)'(t)|\le\frac12\sum_{k\ne j}
                   \left|\frac1{t-e_k^+}-\frac1{t-e_k^-}\right|.
\]
Indeed \(1/(t-d_k)\) lies between the two reciprocals. Upon integrating over \(J_j\), the \(k\) contribution is half the log of the cross ratio of the intervals. As in §3.1 of [NOTES.md](NOTES.md), one can enlarge each to half-width \(.30 h\) about its nominal center \((j-1/2)h\) or \((k-1/2)h\), since the absolute reciprocal difference is the integral of the positive inverse square distance. For \(s=|j-k|\) this gives \(-\tfrac12\log(1-.36/s^2)\). Thus the total variation of \(\log A_j\) is at most
\[
           -\log(1-.36)+\frac{.36}{.91}\cdot.65 <.72 ,
\]
using \(-\log(1-x)\le x/(1-x)\) for \(s\ge2,\ x=.36/s^2\). Hence \(A_j(t)\le3.5\exp(.72)<8\).

## 5. A deformation with bounded speed (proved)

We give a right inverse of the differential (F5) that is uniformly bounded in maximum norm. At the given configuration take the polynomial basis \(q_i(z)=P(z)/(z-d_i)\) and put \(M_{ij}=\mathcal L_j(q_i)\). Since the \(d_i\) are distinct this too is an invertible matrix. From (F3) the diagonal entries are averages of \(A_j(t)/\sqrt t\) against the arcsine law on \(\overline J_j\), hence at most \(18/\sqrt{jh}\) since \(t\ge.2jh\). For \(i\ne j\), the extra factor in the same average is \((t-d_j)/(t-d_i)\). Subtract \((t-d_j)/(d_j-d_i)\), which contributes zero by \(\mathcal L_j(P)=0\). This gives
\[
   \left|\frac{-(t-d_j)^2}{(t-d_i)(d_j-d_i)}\right|
          \le\frac{2.25}{|i-j|^2},\qquad
   |M_{ij}|\le \frac{18}{\sqrt{jh}}\frac{2.25}{|i-j|^2}.
\]

In (F5) use \(q_i\) held fixed at the given configuration. The derivative column for \(e=e_j^\pm\) after multiplying by \(M\) has components \(b_{j\pm} v_{ij\pm}\), with
\[
       b_{j\pm}=\frac{|e-d_j|A_j(e)^2}{4a_j e}
                   \ge \frac1{13jh},\qquad
       v_{ij\pm}=\frac{e-d_j}{e-d_i}.
\]
Indeed \(q_i(e)=q_j(e)v_{ij\pm}\), the sign of \(\mathcal R'(e)\) agrees with the sign of \(e-d_j\), and the lower bound uses (F12) and \(A_j(e)\ge.4\).

Average the two \(v\) columns with weights \(\rho_{j+}=(d_j-e_j^-)/(2a_j)\), \(\rho_{j-}=1-\rho_{j+}\). The resulting matrix is \(I-C\), with \(C_{jj}=0\), and for \(i\ne j\)
\[
    0\le C_{ij}=
      \frac{(e_j^+-d_j)(d_j-e_j^-)}
                       {(e_j^+-d_i)(e_j^--d_i)}
            \le\frac{.09}{(s-.60)(s-.002)},\qquad s=|i-j|.
\]
For the numerator use \(a_j^2\le.09h^2\). In the denominator the nearer distance is at least \((s-.60)h\) and the farther at least \((s-.002)h\), by (F2).

Use the norm \(\|u\|_*=\max_i\sqrt{ih}\,|u_i|\). Then
\[
       \sum_{j\ne i}\frac{\sqrt{i/j}}{|i-j|^2}\le 7 .
\]
Indeed use \(1\) for \(j>i\), \(1+\sqrt{(i-j)/j}\) for \(j<i\), and \(\sum_{s\ge1}s^{-3/2}\le3\). Thus \(\|M\Delta k\|_*\le310\|\Delta k\|_\infty\) for any desired velocity \(\Delta k\). For \(C\), use the same computation but separate \(s=1\), where the weights sum to at most \(1+\sqrt2\). At \(s\ge2\) use \(\sum_{s\ge2}s^{-3/2}\le 1.77\) by summing the first term and integrating from 2. This gives
\[
 \|C\|_*\le
   \frac{.09(1+\sqrt2)}{.4\cdot.998}+
   \frac{.09(2\cdot.65+1.77)}{.7\cdot.999}<.94 .
\]
Thus \(\|(I-C)^{-1}\|_*\le17\) by the geometric series.

Start at the central values of (F2), put \(P_0=2\cdot10^8m\), and let \(\Delta k\) be the difference between the nearest componentwise multiple of \(\pi/P_0\) and the initial \(k\). Solve the following equations in the parameter \(\tau\), recalculating the matrices, roots and weights at the current endpoints, with \(\Delta k\) held fixed,
\[
         u=(I-C)^{-1}M\Delta k,\qquad
              \dot e_j^\pm=\rho_{j\pm}u_j/b_{j\pm}.              \tag{F13}
\]
Then \(M\dot k=(I-C)u=M\Delta k\), so \(\dot k=\Delta k\). Also
\[
        |\dot e_j^\pm|\le 13\sqrt{4/3}\cdot17\cdot310\,
          \|\Delta k\|_\infty\le 9\cdot10^4\frac{\pi}{2P_0}<.001h.
\]
The right side of (F13) is smooth on an open neighborhood of the closed parameter box by (F3), the linear systems, simplicity of the \(d_j\) and the strict estimates on denominators. Thus we can continue to \(\tau=1\). For example, on a compact neighborhood use a uniform short time on which successive integrations of the equation contract the supremum of differences, and repeat using the displacement estimate. At the final endpoints all \(P_0 k_j\) are multiples of \(\pi\). The actual flow of §2 is now periodic with period \(P_0\) for every initial condition.

## 6. The potential and the gap (proved)

Choose the initial point uniformly in the flat coordinates of §2. The law is invariant under the flow. We adapt the conditional argument of §3.1 of the notes, using the actual mean (F11). The only factor of the density (8) coupling different sites is still the Vandermonde. As in the estimate for \(\log A_j\), one can use the common enlargements of the gaps. For \(i\ne j,\ s=|i-j|\), the conditional total variation bound becomes
\[
       -\tfrac14\log(1-.36/s^2).
\]
The sum over \(i>j\) at each \(j\) is at most
\[
                 \tfrac14\left(-\log(1-.36)+.36\cdot .65/.91\right)<.178 .
\]
The same bound applies to the other side, so the column sums are at most \(.356\).

Reveal in increasing order. In the coupling argument following (12) in the notes, the one differing revealed value influences only the sites strictly to its right. Thus the additive term in the bound for the updated expected number of disagreements is at most \(.178\) divided by the number of remaining sites. For disagreements already among the remaining sites the full column bound \(.356\) applies. Iterating exactly as there gives limiting upper bound \(.178/(1-.356)\) on the expected number of disagreements among the remaining sites. Each site costs at most \(1.2h\) in \(Q\). Consequently the successive conditional expectations have increments of conditional range at most
\(1.2h(1+.178/.644)<1.54h\).
The centered exponential estimate gives, for \(m\ge900\),
\[
 \mathbb P(|Q-\mathbb E Q|>u)
          \le2\exp(-2u^2/(1.54^2mh^2))\le 2\exp(-.84m u^2).
\]

Along every trajectory, \(|dQ/dx|\le9m^{3/2}\). In fact
\[
 X_j\le2\sqrt{4/3}\prod_{k\ne j}
       \left(1+\frac{.30}{.4|j-k|}\right)
     \le 2\sqrt{4/3}\exp(1.5(1+\log m))
\]
by bounding the geometric mean of the two distances to the endpoints by the distance to the center of the other gap and using \(|\mu_k-c_k|\le.30h\). Now \(2\sum a_j\le.8\) suffices.

Use \(u=\sqrt{1.2(23+3\log m)/m}\) on a mesh of spacing \(1/(20m^2)\) in the period \(P_0=2\cdot10^8m\). The probability of any violation is at most \(8\cdot10^9 m^3\exp(-.84m u^2)<1\). Choose a good initial point and let \(U(x)=Q(\phi(x))\) on its orbit. By (F11) and interpolation from a nearest mesh point with error at most \(.225/\sqrt m\), we have
\[
            \|U\|_\infty\le u+.29/\sqrt m,\qquad
           4m\|U\|_\infty^2\le5.2(23+3\log m).
\]
The last inequality uses \(4.8(1+.29/\sqrt{1.2(23+3\log900)})^2<5.2\).

For \(m\) as in (F1), \(m\ge900\) and
\[
   \log m\le \log(201+36L)+2L-\log4\le4+2.2L .
\]
Use \(\log(201+36L)\le\log201+36L/201\). Hence
\(5.2(23+3\log m)<200+36L\le m\delta^2\),
so \(\delta V(x,y)=-U(x)-U(y)\) is admissible. Both one-dimensional spectra are nonnegative and avoid all \(J_j\) by (5). Any point of either spectrum up to \(1+.096h\) is within \(.202h\) of \(h\mathbb Z\) by (F2), since each gap contains the open interval of radius \(.298h\) about its nominal center. Their sum therefore misses \(|t-1|<.096h\), since \(1/h\) is a half integer. Equations (2)–(3) in the notes now give \(w\ge.192h/(1+\delta)\). Using \(m\le(201+36L)/\delta^2\), \(L\ge\log4\) and \(1+\delta\le1.5\) proves (F1).

**Numerical checks.** [The test program](scripts/comb.py) and [its output](output/comb.txt) include finite differences of all frequency derivatives with up to 29 gaps, checks on the moment at infinity, slit and matrix bounds, integration of (F13) with a shorter test period, the sum of the allowed bands, and small examples of the period counts. They also test the semicircle integral, the one-sided influence estimate, the improved width and period constants, and the all-contrast deduction of [NOTES.md](NOTES.md). Tests for an earlier parameter set are in [comb_old.py](scripts/comb_old.py) with [output](output/comb_old.txt). No floating point calculation is used to prove (F1).

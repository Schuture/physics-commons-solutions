# Theorem 6. A lower bound on the separable subclass

**Proved.** For \(0<\delta\le1/2\), in scalar dimension \(d=3\) or \(2\) there is a smooth cubic-periodic (respectively square-periodic) sum of identical one-coordinate profiles with \(|V|\le1\) and a complete gap of relative width at least
\[
             10^{-7}\frac{\delta^2}{\log(2/\delta)}.       \tag{L1}
\]
With \(M=\lceil10^5\delta^{-2}\log(2/\delta)\rceil\), one can take a cell of side at most \(2\cdot10^{13}M\) mid-gap wavelengths. Theorem 3 of [NOTES.md](NOTES.md) gives the matching power of \(\delta\) from above on this class. The logarithm in (L1) comes from controlling an entire period of the potential.

**Method and dependence on the seed.** I use the Dubrovin equations and trace polynomial from seed B §5 Lemma F, deriving the required identities below. The paragraph after that seed's Theorem C suggests the need for a short closed orbit. Here there are \(M\) prescribed one-dimensional gaps with total length of order one. I tune their endpoints to close every orbit with a common linear-in-\(M\) period, and select a translate on the phase torus using concentration of the trace. Control by total gap length alone would give no weak-contrast estimate. Neither the periodization lemma nor the spectral conclusion from the seed is assumed.

## L.1. Target bands

**Proved.** In the intermediate construction \(M\ge4\) is any integer. Use
\[
 g=(M-3/2)^{-1},\quad a_j^0=(j-1+.162)g,\quad b_j^0=(j-.162)g,\quad
 \max(|a_j-a_j^0|,|b_j-b_j^0|)\le .001g,\qquad 1\le j\le M.
\]
Write \(I_j=(a_j,b_j)\), \(S=[0,\infty)\setminus\bigcup I_j\). Each gap lies within \(cg\) of \((j-1/2)g\), \(c=.34\), and has length between \(.67g\) and \(.68g\). Below \(b_M\), every point of \(S\) is within \(.163g\) of a multiple of \(g\). Since \(b_M\ge 1+1.337g\) and \(1/g\) is half-integral,
\[
       \operatorname{dist}\big(1,\underbrace{S+\cdots+S}_{d}\big)
             \ \ge\ (.5-.163d)g\ \ge\ .011g.                    \tag{L2}
\]
Thus the problem is to place a line spectrum inside \(S\) with a small potential.

## L.2. The phase torus

**Proved.** Define
\[
 R(z)=z\prod_{j=1}^M(z-a_j)(z-b_j),\qquad
 w_j(u)=\left[u\prod_{\ell\ne j}(u-a_\ell)(u-b_\ell)\right]^{-1/2}
       \quad(u\in\overline I_j),\qquad s_j=(-1)^{M-j}.
\]
On the torus of angles of period \(2\pi\), set
\[
 \mu_j=\frac{a_j+b_j+(b_j-a_j)\cos\varphi_j}{2},\qquad
 \frac{d\varphi_j}{dx}=
 \frac{2}{w_j(\mu_j)\prod_{\ell\ne j}|\mu_j-\mu_\ell|}.
                                                               \tag{L3}
\]
This is a positive smooth vector field on a compact torus. Put
\[
 F(z,x)=\prod_j(z-\mu_j(x)),\qquad Q(x)=\sum_j(a_j+b_j-2\mu_j(x)).
\]
Then
\[
 R=\tfrac12 F F_{xx}-\tfrac14 F_x^2+(z-Q)F^2.                  \tag{L4}
\]
Indeed (L3) gives \(F_x(\mu_j,x)^2/4=-R(\mu_j)\) since
\((\mu_j-a_j)(b_j-\mu_j)=(b_j-a_j)^2\sin^2\varphi_j/4\).
Hence \(R+F_x^2/4=F U\) for a monic polynomial \(U\) of degree \(M+1\) in \(z\) with smooth coefficients. Differentiating in \(x\) gives \(F_x(F_{xx}/2-U)=F U_x\). Away from isolated times, \(F_x\) is nonzero at every root of \(F\), as each angle moves strictly forward. Then \(F_{xx}/2-U\) is divisible by \(F\), with quotient \(-(z-q(x))\). Comparing coefficients of \(z^{2M}\) in the resulting identity gives \(q=Q\). This proves (L4) by continuity.

Use indices \(r=0,\ldots,M-1\) for polynomial coefficients. Write
\[
 d_j(\theta)=\big(s_j w_j(\mu_j(\theta))\mu_j(\theta)^r\big)_r,\qquad
 B_j(f)=s_j\int_0^{2\pi}f(\mu_j(\theta))w_j(\mu_j(\theta))\,d\theta ,
 \qquad B_{rj}=B_j(u^r).
\]
Here \(\mu_j(\theta)\) means the cosine formula in (L3) with angle \(\theta\).
The determinant with columns \(d_j(\varphi_j)\) has fixed nonzero sign by the Vandermonde formula and ordering of the gaps. Its integral is \(\det B\), by multilinearity. In particular
\[
 y=B^{-1}\sum_j\int_0^{\varphi_j}d_j(\theta)\,d\theta
       \pmod{\mathbb Z^M}
\]
is a diffeomorphism onto the torus of period one. Indeed a full turn adds the \(j\)-th unit vector. The positive Jacobian has integral one. A local diffeomorphism of compact connected tori is onto by openness and closedness and has constant finite multiplicity. For the latter, take pairwise disjoint inverse neighborhoods of the finitely many preimages of a point and exclude the image of the remaining compact set. Integration of the Jacobian then gives multiplicity one.

Interpolation of a polynomial of degree \(\le M-1\) at the \(\mu_j\)'s gives leading coefficient \(\sum_j f(\mu_j)/\prod_{\ell\ne j}(\mu_j-\mu_\ell)\), where leading means the coefficient at degree \(M-1\) even if it is zero. Thus (L3) gives
\[
                     y'=\nu,\qquad B\nu=2 e_{M-1}.              \tag{L5}
\]
In particular \(T\nu\in\mathbb Z^M\) implies period \(T\) for every initial phase.
Denote by \(\Lambda\) the invariant probability obtained from uniform measure in \(y\). In angle variables its density is \(\det(d_j)/\det B\). In the \(\mu\)'s the probability is proportional to
\[
        \prod_{i<j}(\mu_j-\mu_i)\ \prod_i
          \frac{d\mu_i}{\sqrt{|R(\mu_i)|}}\quad\text{on }\prod_i I_i .       \tag{L6}
\]
This follows by the cosine substitution in each angular integral.

## L.3. Concentration of the trace

**Proved.** Write \(S_1=\sum_j\mu_j\), and tilt \(\Lambda\) by the density proportional to \(e^{tS_1}\) for any real \(t\). Denote tilted expectations by \(\mathbb E_t\), and set
\[
               P_t(z)=\mathbb E_t\prod_j(z-\mu_j).
\]
This is a monic polynomial of degree \(M\). For each \(i\),
\[
         \int_{I_i}P_t(u)e^{tu}\frac{du}{\sqrt{|R(u)|}}=0.       \tag{L7}
\]
Indeed multiplying the Vandermonde in (L6) by \(\prod_j(u-\mu_j)\) appends \(u\) as the last variable. Swapping \(u\) and \(\mu_i\) reverses its sign and preserves every other factor and the integration domain. Integrals are absolutely convergent. It follows that \(P_t\) has one simple root \(z_i=z_i(t)\) in each \(I_i\), since a sign change is required in each of \(M\) disjoint intervals. The coefficients and the simple roots are smooth in \(t\).

By (L7), \(z_i\) is the mean of \(u\) under the probability on \(I_i\) proportional to
\[
               e^{tu}\prod_{\ell\ne i}|u-z_\ell|
                         \frac{du}{\sqrt{|R(u)|}}.
\]
Differentiate this mean. Writing \(\operatorname{Cov}_i,\operatorname{Var}_i\) for this one-variable law gives
\[
   z_i'=\operatorname{Var}_i u+
       \sum_{\ell\ne i} C_{i\ell} z_\ell',
   \qquad C_{i\ell}=\operatorname{Cov}_i\!\left(u,\frac{-1}{u-z_\ell}\right).
\]
The second function is increasing, so the covariance is nonnegative, by averaging the product of differences over two independent copies. Absolute covariance is bounded by a quarter of the product of ranges, by Cauchy–Schwarz and measuring each variance about the midpoint of its range. For \(k=|i-\ell|\),
\[
  \operatorname{Var}_i u\le c^2g^2,\quad
  C_{i\ell}\le \frac{(b_i-a_i)^2}{4|(a_i-z_\ell)(b_i-z_\ell)|}
        \le\frac{c^2}{k(k-2c)} .
\]
For the last inequality one may first extend the range of each function to the full centered interval of radius \(cg\), and take \(z_\ell\) at the closest endpoint of its own enlarged interval. This gives the stated bound even when the actual \(a_i,b_i\) are asymmetric. The row sums obey
\[
     \sum_{\ell\ne i}C_{i\ell}
       \le 2c^2\left(\sum_{k=1}^{10}\frac{1}{k(k-2c)}
                       +\frac{1}{10-2c}\right)<.92               \tag{L8}
\]
by comparison of the tail with \(\int_{10}^\infty(x-2c)^{-2}dx\).
Thus \(\max_i|z_i'|\le c^2g^2/.08<2g^2\), uniformly in \(t\).

Comparing the next-to-leading coefficient in \(P_t\) gives \(\mathbb E_t S_1=\sum_i z_i(t)\). Its derivative is \(\operatorname{Var}_t S_1\le 2 M g^2\). Since \(Q=\sum(a_i+b_i)-2S_1\), the second derivative of \(\log\mathbb E_0\exp(rQ)\) is at most \(8Mg^2\), for all real \(r\). Integrating twice and applying the exponential Markov inequality with \(|r|=u/(8Mg^2)\) yields
\[
 \mathbb E_0\exp(r(Q-\mathbb E_0 Q))\le e^{4Mg^2 r^2},\qquad
 \Lambda\{|Q-\mathbb E_0 Q|\ge u\}\le 2 e^{-u^2/(16Mg^2)},\qquad u>0.   \tag{L9}
\]

## L.4. Differentiating the frequencies

**Proved.** We show that the Jacobian of \(\nu\) in all endpoints has a uniformly bounded right inverse. Write \(P=P_0\), \(A(z)=\mathbb E_0[1/F(z,\cdot)]\) off the closed gaps. For \(f\) defined on the gaps write \(B(f)=(B_i(f))_i\) as a row and \(L(f)=B(f)\nu\).

First, \(L(f)\) is twice the expected coefficient of degree \(M-1\) of the interpolation polynomial for \(f\) at the \(\mu_i\)'s. Indeed replace the final row of \(B\) by \(B(f)\) and divide the new determinant by \(\det B\). By (L5) the ratio is \(L(f)/2\). Multilinearity and the angle density in L.2 give the expected ratio of the corresponding pointwise determinants. By interpolation that ratio is the claimed coefficient. Thus for \(\deg f\le M-1\) and \(z\) off the closed gaps,
\[
       L\left(\frac{f(u)}{u-z}\right)=-2f(z) A(z).              \tag{L10}
\]
In fact \((f(u)-f(z))/(u-z)\) has degree at most \(M-2\). For \(1/(u-z)\) the interpolation polynomial is \((1-F(u)/F(z))/(u-z)\).

Next, on any real open band away from 0 and the endpoints, we have
\[
                     R'(z)A(z)+2R(z)A'(z)=P(z).                \tag{L11}
\]
Take locally \(\zeta^2=-R(z)\) and \(m=F_x/(2F)+\zeta/F\). By (L4),
\(m_x+m^2=Q-z\). Differentiate in \(z\), multiply by \(F\) and rearrange to get
\[
                         (F m_z)_x+2\zeta m_z=-F .
\]
Invariance under (L3) kills the first term in expectation, and \(\mathbb E_0 m=\zeta A\) by averaging the \(x\)-derivative of \(\log|F|\). Differentiation is legitimate on compact subintervals since all angle-dependent functions here and the required derivatives are bounded. We obtain \(2\zeta(\zeta A)'=-P\), giving (L11). In particular
\[
             A(b_j+h)=C_j h^{-1/2}+\frac{P(b_j)}{R'(b_j)}+O(\sqrt h),
                 \qquad h\downarrow0.                          \tag{L12}
\]
Indeed \((\zeta A)'=-P/(2\zeta)\), whose singularity is integrable. Substitute \(\zeta(b_j+h)=c_j\sqrt h(1+O(h))\) with \(c_j^2=-R'(b_j)\), integrate from \(0\) to \(h\) in this variable and divide by \(\zeta\).

For a fixed polynomial \(f\), let \(\operatorname{fp}\) mean the constant term after removing the \(h^{-1/2}\) term as \(h\downarrow0\). We have
\[
       \partial_{b_j}B_i(f)=\tfrac12\operatorname{fp}
                          B_i\left(\frac{f(u)}{u-b_j-h}\right).
                                                               \tag{L13}
\]
For \(i\ne j\) this follows by differentiating \(w_i\). For \(i=j\) put \(a=a_j,\ b=b_j,\ G(u)=f(u)w_j(u)\), which as a function of \(u\) does not depend on \(b\). Write \(u=a+(b-a)v,\ d\gamma=dv/\sqrt{v(1-v)}\) for \(0<v<1\). Now \(B_j(f)=2s_j\int G(u)d\gamma\). The constant \(G(b)\) in the numerator of the pole integral contributes
\(-2\pi s_jG(b)/\sqrt{h(b-a+h)}\), by setting \(v=1/(1+t^2)\), with no constant term. The rest converges by dominated convergence. Integration by parts gives
\[
       \int\frac{G(u)-G(b)}{u-b}\,d\gamma
                =2\int v G'(u)\,d\gamma .
\]
Here one uses \((\sqrt{v/(1-v)})'=1/(2\sqrt v(1-v)^{3/2})\). The difference in the numerator vanishes at \(v=1\) so the endpoint terms are zero. This is exactly (L13), including the factor \(1/2\).

Differentiate (L5), equivalently \(B(f)\nu=2[u^{M-1}]f\), keeping \(f\) fixed. Combining (L10), (L12) and (L13) yields
\[
                B(f)\,\partial_{b_j}\nu
                      = f(b_j)P(b_j)/R'(b_j).
\]
This also applies to the lower endpoint \(a_j\), taking the exterior limit from the left, by reflecting the integration variable about zero in (L13). In (L12) the constant term at either endpoint \(e\) is \(P(e)/R'(e)\), by the same one-sided integration (on the left the sign change in the parameter cancels the sign change in \(\zeta^2\)). Thus for simultaneous endpoint velocities the formula reads
\[
 B(f)\dot\nu=\sum_{j=1}^M\sum_{e\in\{a_j,b_j\}}
                         f(e)\frac{P(e)}{R'(e)}\dot e.           \tag{L14}
\]
All such identities apply also to test polynomials chosen at the instantaneous endpoints, by first proving them for fixed polynomials. We now construct a uniformly bounded right inverse for this derivative. This strengthens the polynomial-period argument that would follow from varying only \(b\).

### L.4.1. Two bounds for the normalization of the differentials

In what follows \(z_i=z_i(0)\) and \(\gamma_i\) is arcsine probability on \(I_i\), of density \(1/(\pi\sqrt{(u-a_i)(b_i-u)})\). Write
\[
 W_i(u)=u^{-1/2}\prod_{\ell\ne i}
       \frac{|u-z_\ell|}{\sqrt{(u-a_\ell)(u-b_\ell)}},\qquad
 p_i=2\pi\int W_i\,d\gamma_i .
\]
Every square root in this product is positive on \(\overline I_i\). The probability giving the mean \(z_i\) is proportional to \(W_i\,d\gamma_i\). We need
\[
  p_i\le \frac{200}{\sqrt{i g}},\qquad
  W_i(u)\ge\frac{1}{30\sqrt{i g}}\quad(u\in\overline I_i),\qquad
  \min(z_i-a_i,b_i-z_i)\ge (b_i-a_i)/30 .                        \tag{L15}
\]

For the first bound, use the basis \(f_i=P(u)/(u-z_i)\). Put \(C_{ii}=0\), with the other entries of \(C\) from L.3 at zero tilt. Then
\[
 \mathcal B_{ij}:=B_j(f_i)
       =\big[(I-C^{\mathsf T})\operatorname{diag}(p_j)\big]_{ij}.
\]
Indeed the off-diagonal entry divided by \(p_j\) is the \(j\)-th weighted mean of \((u-z_j)/(u-z_i)\), equal to \(-C_{ji}\). Both row and column sums of \(C\) are at most .92 by the entrywise bound in L.3. Since \(\mathcal B\nu=2\mathbf 1\) by (L5), this implies \(p_i\nu_i\le25\).

On open bands in \(E>0\) put \(k(E)=\sqrt{R(E)}\,|A(E)|\). Its square has derivative \(A(E)P(E)\) by (L11), at least 1 by Cauchy–Schwarz since \(F(E)\) has fixed sign on the phase torus. We have \(k(0)=0\) by continuity. At either endpoint of the \(j\)-th gap the band limit of \(k\) is \(\pi\nu_j\). To see this use (L10) with \(f=1\). Only the \(j\)-th term of the sum can be singular. At distance \(h\) from an endpoint \(e\), its \(B_j\) integral has absolute leading term \(2\pi w_j(e)/\sqrt{h(b_j-a_j)}\), as in (L13), while \(\sqrt{R}\) is asymptotic to \(\sqrt{h(b_j-a_j)}/w_j(e)\). Also \(\nu_j>0\) by (L3) and (L5), as each \(y_j-\varphi_j/(2\pi)\) is bounded along a lifted orbit. Summing the increases of \(k^2\) on the first \(i\) bands gives
\[
                \pi^2\nu_i^2\ge .16\,i g.
\]
In particular \(p_i\le 25\pi/(.4\sqrt{i g})\).

For the other bounds in (L15), first set \(U_i(u)=\sqrt u\,W_i(u)\), using the product formula to extend this to \(u=0\) if \(i=1\). At \(r=(i-1)g\) the following product over **all** gaps is at least 1
\[
 \prod_{\ell=1}^M\frac{|r-z_\ell|}{\sqrt{(r-a_\ell)(r-b_\ell)}}
       =1+\sum_j\int_{I_j}\frac{(u-z_j)\sqrt u}{r-u}\,W_j(u)\,d\gamma_j(u)
       \ \ge\ 1.                                                \tag{L16}
\]
For the equality take independent \(Y_j\) with laws \(\gamma_j\) in
\[
 \frac{P(r)}{\prod(r-Y_j)}
     =1+\sum_j\frac{P(Y_j)}{(r-Y_j)\prod_{\ell\ne j}(Y_j-Y_\ell)}.
\]
Use the elementary integral \(\int d\gamma_j(u)/(s-u)=\operatorname{sgn}(s-b_j)/\sqrt{(s-a_j)(s-b_j)}\) off the closed gap, by the substitution used for (L13). Signs on each side cancel as the roots are in their own gaps. Each correction in (L16) is nonnegative because \(\sqrt u/(r-u)\) is increasing on each \(I_j\) for \(r\ge0\), and the weighted mean of \(u-z_j\) vanishes.

Here are details bounding variation of the products. Each log factor of \(U_i\) with index \(\ell\ne i\) has derivative bounded in absolute value by
\[
    \tfrac12\left|\frac1{u-a_\ell}-\frac1{u-b_\ell}\right|,
\]
since \(1/(u-z_\ell)\) lies between the other two reciprocals. On \(\overline I_i\) this costs at most \(.34/(g k(k-.68))\), \(k=|i-\ell|\), by enlarging both intervals. Hence \(|(\log U_i)'|\le .92/(.34g)\) there by (L8). The ratio of the largest to smallest \(W_i\) is consequently at most
\(\sqrt{.84/.16}\exp(.68\cdot.92/.34)<15\). Comparing the weighted mean's distance to each endpoint with the arcsine mean's distance, which is half the interval length, proves the last bound in (L15).

To compare \(U_i(r)\) with \(U_i(u)\) on the gap, integrate the same derivative bound from \(r\) to \(u\), a distance at most \(.84g\). For \(\ell>i\) the sum of the bounds is at most \(.92/(.68g)\), now using only one side in (L8). For \(\ell\le i-2\) both endpoint distances are at least \((i-\ell-1)g\), and \(\sum_{j\ge1}j^{-2}\le 2\) suffices to give \(.68/g\). For \(\ell=i-1\) if present integrate the half difference directly, costing at most \(\tfrac12\log(.84/.16)\). It follows that
\[
  \frac{U_i(r)}{U_i(u)}\le
      \exp\big(.84(.92/.68+.68)+\tfrac12\log(.84/.16)\big)<13.
\]
In (L16) the factor indexed \(i\) is at most \(\sqrt{.84/.16}\). Thus \(U_i(u)\ge1/(13\sqrt{.84/.16})>1/30\). Since \(u\le i g\), this proves (L15).

### L.4.2. A lift of frequency velocities

For \(e=a_j,b_j\) put
\[
 d_e=\frac{P(e)^2}{R'(e)},\qquad
 h_j=\frac{(b_j-z_j)(z_j-a_j)}{b_j-a_j}.
\]
Then \(d_{a_j}<0<d_{b_j}\) and \(|d_e|=(e-z_j)^2 W_j(e)^2/(b_j-a_j)\). By (L15),
\[
                         h_j/|d_e|\le 30^3 jg.
\]
For endpoint motions \(\dot e=h_j\alpha_j/|d_e|\) with the same \(\alpha_j\) for both endpoints of gap \(j\), (L14) applied to \(f_i\) becomes
\[
    \mathcal B\dot\nu=H\alpha,\qquad
    H_{ij}=h_j\left(\frac{1}{b_j-z_i}-\frac{1}{a_j-z_i}\right).
\]
The diagonal of \(H\) is 1. For \(i\ne j\) the absolute entries are bounded by \(.34^2/(k(k-.68))\) with \(k=|i-j|\), since \((b_j-z_j)(z_j-a_j)\le .34^2g^2\) and the product of the two endpoint distances is at least \(g^2 k(k-.68)\). The latter bound follows by using the actual endpoint locations \(a_j\in(j-1+[.161,.163])g\), \(b_j\in(j-[.161,.163])g\), and \(z_i\) at least \(.67g/30\) from its own endpoints by (L15). Thus the farther endpoint distance is at least \(kg\) and the nearer one at least \((k-.68)g\).

Use the weighted maximum norm with weights \(\tau_i=\sqrt{i+10^4}\). Both \(C^{\mathsf T}\) and \(I-H\) have operator norms at most
\[
       .92+\frac{2\cdot.34^2}{.32\cdot100}\sum_{k\ge1}k^{-3/2}<.95,
\]
by \(\tau_i/\tau_j\le1+\sqrt{k}/100\), (L8), and integral comparison. Consequently for a prescribed velocity \(\dot\nu=v\), choose \(\alpha=H^{-1}\mathcal B v\). By the geometric series for the inverse and (L15),
\[
    \max_j\tau_j|\alpha_j|\le 20\cdot 2\cdot 200\cdot101\,g^{-1/2}\|v\|_\infty .
\]
Since \(j\sqrt g/\tau_j\le\sqrt{Mg}\le\sqrt2\), we have constructed a linear right inverse \(\mathcal L\) mapping \(v\) to all endpoint velocities with
\[
                    \|\mathcal L v\|_\infty\le3.1\cdot10^{10}\|v\|_\infty .   \tag{L17}
\]
It depends smoothly on the endpoints. Indeed angle integrals are smooth in the interior of the domain of separated positive gaps and the roots of \(P\) are simple.

## L.5. Closing the orbits and selecting a small potential

**Proved.** Denote the vector of all endpoints by \(q\), initially \(q^0\). Set \(T=2\cdot10^{13} M\), and round \(T\nu(q^0)\) coordinatewise to the nearest integers \(n\). Solve
\[
      q'(s)=\mathcal L(q(s))\big(n/T-\nu(q^0)\big),\qquad q(0)=q^0 .
\]
For \(0\le s\le1\) the displacement before exiting the box is at most \(3.1\cdot10^{10}/(2T)<.001g\), so by compactness the solution continues to 1. By the chain rule \(\nu(q(1))=n/T\). Fix these endpoints. Every resulting \(Q\) is \(T\)-periodic.

For a crude derivative bound, each factor in the product in (L3) with \(\ell\ne i\) after expanding \(1/w_i\) is at most \(\sqrt{k/(k-.68)}\), where \(k=|i-\ell|\), by dividing the farthest endpoint distance by the nearest and taking a square root. Thus the product is at most
\(\prod_{k=1}^{M-1} k/(k-.68)\le M/.32\), using \(k-1\) as a lower bound for the denominator when \(k\ge2\). As \(i g\le2\), it follows that
\[
                 \|Q'\|_\infty\le .68g M\cdot 2\sqrt2 M/.32\le13 M.
\]
Now take \(M\ge500000\), so \(g\le1.01/M\). Use an initial phase distributed according to \(\Lambda\). At each of \(T M^2\) equally spaced points of this period the tail (L9) with \(u=10\sqrt{(\log M)/M}\) is at most \(2M^{-6}\). Invariance suffices, with no independence assumption. The union bound is \(4\cdot10^{13}M^{-3}<1\), so some initial phase obeys the estimate on the grid. The mesh \(M^{-2}\) costs at most \(13/M\) in the supremum. Consequently
\[
     \sup_x|Q(x)-\mathbb E_0 Q|\le11\sqrt{(\log M)/M}.
\]
By (L4) at \(z=0\), \(v(x)=\sqrt{|F(0,x)|}\) is strictly positive, periodic and solves \(-v''+Qv=0\). Integrating gives \(\int_0^T Qv=0\). Hence the range of \(Q\) contains zero and we have
\[
                         \|Q\|_\infty\le22\sqrt{(\log M)/M}.             \tag{L18}
\]

## L.6. Spectral verification on the line

**Proved.** Let \(H=-\partial_x^2+Q\). It is nonnegative because for compactly supported smooth \(u\) integration by parts against the positive solution \(v\) gives
\[
      \int (|u'|^2+Q|u|^2)=\int v^2|(u/v)'|^2 .
\]
This extends by approximation to the operator domain. We show directly that \(\sigma(H)\subset S\), with no division by \(F\) at a gap energy.

For real \(E\) write \(F=F(E,x)\) and
\[
   A_E=\begin{pmatrix}0&1\\Q-E&0\end{pmatrix},\qquad
   K_E=\begin{pmatrix}-F_x/2&F\\(Q-E)F-F_{xx}/2&F_x/2\end{pmatrix}.
\]
Equation (L4) gives \(\det K_E=R(E)\). Its derivative in \(x\), first taken as a polynomial identity and divided by the polynomial \(F\), gives \(F_{xxx}=2 Q'F+4(Q-E)F_x\). Thus \(K_E'=[A_E,K_E]\). If \(\Phi_E'=A_E\Phi_E,\ \Phi_E(0)=I\), then \(\Phi_E^{-1}K_E\Phi_E\) is constant and \(U_E=\Phi_E(T)\) commutes with \(K_E(0)\) by periodicity.

Throughout each \(I_j\), \(R(E)<0\), so \(K_E(0)\) is traceless with two distinct real eigenvalues. The real matrix \(U_E\) preserves both eigenlines and has determinant one. Its eigenvalues are therefore real, with a unit-modulus eigenvalue possible only if \(U_E=\pm I\). This exceptional case cannot occur inside \(I_j\). Indeed, differentiability in \(E\) follows from the iterated integral series on \([0,T]\), and
\[
 U_E^{-1}\partial_E U_E
  =\int_0^T\Phi_E^{-1}\begin{pmatrix}0&0\\-1&0\end{pmatrix}\Phi_E\,dx
  =\int_0^T\begin{pmatrix}u_1u_2&u_2^2\\-u_1^2&-u_1u_2\end{pmatrix}dx
  =:B_E,
\]
where \(u_1,u_2\) are the first-row entries of \(\Phi_E\). We have \(\operatorname{tr} B_E=0,\ \det B_E>0\) by strict Cauchy–Schwarz for independent solutions. At \(U_E=\pm I\) the real discriminant of \(U_{E+h}\), calculated as the squared difference of the diagonal entries plus four times the product of the off-diagonal entries, is \(-4h^2\det B_E+o(h^2)<0\) for nearby \(h\ne0\). This contradicts reality of the two multipliers there.

The two solutions corresponding to these reciprocal multipliers decay exponentially at opposite ends of the line. More explicitly choose \(u_+\) decaying at \(+\infty\), \(u_-\) decaying at \(-\infty\). Their values and first derivatives are bounded by \(C e^{\mp\eta x}\) respectively for some \(\eta>0\), by translating a single period. With
\(W=u_-'u_+-u_-u_+'\ne0\), the kernel
\[
            G(x,y)=u_-(\min(x,y))u_+(\max(x,y))/W
\]
is bounded by \(C' e^{-\eta|x-y|}\). It defines a bounded \(L^2\) operator by Cauchy–Schwarz with weight \(e^{-\eta|x-y|}\) followed by integration. The derivative jump is \(-1\), so \((H-E)G f=f\) distributionally, first for compactly supported smooth \(f\), then by continuity. As \(Q\) is bounded, \(G f\) has second derivative in \(L^2\), hence belongs to \(H^2\) by Fourier transform. Neither nonzero solution that decays at one end is square integrable at the other end. Thus \(E\) is in the resolvent. This proves the spectral inclusion.

## L.7. The scalar pencil and constants

**Proved.** Put \(Y=\log(2/\delta)\) and \(M=\lceil10^5 \delta^{-2}Y\rceil\). Then \(M\ge500000\) and \(\log M\le11Y\) since \(Y\ge\log 4,\ \log Y\le Y\), and
\[
        \log M\le \log(10^5+1)-\log 4 +2Y+\log Y.
\]
By (L18), \(3\|Q\|_\infty\le66\sqrt{11/10^5}\,\delta\le\delta\).
Use \(V=-\delta^{-1}\sum_{j=1}^d Q(x_j)\), \(\rho=1+\delta V\). The self-adjoint operator
\[
           -\Delta-\rho=\sum_{j=1}^d(-\partial_j^2+Q(x_j))-1
\]
has spectrum in the closure of \(S+\cdots+S-1\) by Theorem 4.17 of [Teschl, second edition](https://www.mat.univie.ac.at/~gerald/ftp/book-schroe/schroe2.pdf) applied to a linear polynomial. The tensor-sum closure equals this operator, as they agree on products from the one-dimensional domains, the closure is self-adjoint and the \(H^2\) realization is self-adjoint. Thus its inverse has norm at most \(1/(.011g)\) by (L2). Conjugating that inverse on both sides by \(\rho^{1/2}\) gives the inverse of \(\rho^{-1/2}(-\Delta)\rho^{-1/2}-1\), with norm at most \((1+\delta)/(.011g)\). This guarantees a symmetric interval free of weighted spectrum about 1 of radius \(r=.011g/(1+\delta)\).

There are positive spectral points on both sides. In fact at each \(\lambda>0\) a cut-off free plane wave with \(|k|^2=\lambda(1-\delta^2)\) gives a spectral point in \([\lambda(1-\delta),\lambda(1+\delta)]\), since pointwise \(|\,|k|^2/\rho-\lambda|\le\delta\lambda\). This follows from the first quotient of (4) in NOTES.md at \(\lambda\), taking the cutoff radius to infinity. Use \(\lambda=1/4,3\). The connected gap containing 1 therefore has positive finite spectral ends and its centre satisfies \(1/2<\lambda_{\rm mid}<3\). The cell side in the requested units is \(T\sqrt{\lambda_{\rm mid}}/(2\pi)<2\cdot10^{13}M\). Relative width is increasing in the upper edge and decreasing in the lower edge for positive endpoints. Hence it is at least \(2r\ge .014/M\ge10^{-7}\delta^2/Y\), proving (L1).

## L.8. Tests and limitations

**Numerical.** All scripts have matching text in output/. The band-structure simulations were performed for small \(M\) only. Their contrasts exceed the admissible weak-contrast range. They test the mechanism and the spectral formulas. The weak-contrast conclusion uses the estimates for large \(M\).

* The pilot in scripts/ladder_demo.py used a larger gap fraction, with initial allowed-band half-width \(.06g\), and searched for short periods before the quantitative proof. With \(M=3,5,8,12\) it closed the frequencies and checked the one-dimensional Hill spectra by plane waves, including nine sampled Floquet parameters and sums of numerical band intervals. At \(M=12\) the largest edge error fell from \(2.16\cdot10^{-5}\) to \(3.06\cdot10^{-7}\) on increasing the basis from 729 to 983 waves.
* scripts/ladder_spectrum.py uses the actual tolerances of L.1, \(M=4,T=1853.74\). The largest movement of an endpoint was \(0.000813g\) or less. At 1773 waves the threefold distance was underestimated at \(0.00403g\). At 2539 it was \(0.01375g\), with maximum edge error \(4.13\cdot10^{-5}\). The test also checks (L4), transfer conjugacy, the discriminant expansion at a free double multiplier, the positive zero mode, and the pencil norm and width conversions.
* scripts/ladder_calculus.py checks the determinant-law identity, tilted variance and log moment by direct quadrature in three dimensions, and the endpoint and tilt derivatives through \(M=100\). The largest relative error of the frequency directional derivative was below \(10^{-7}\). It also tests the absolute estimates and closure with shorter trial periods. In a first test of (L11) one quadrature point was inside a gap, where the integral of \(1/F\) is not defined as used in that equation. The corrected test uses points off the closed gaps.

* scripts/ladder_period.py tests the simultaneous endpoint motion in (L14)–(L17), the band integral and (L16), and the constants including those used for (L18) and the final contrast. At \(M=120\), the largest directional error for a finite difference of the lifted frequency motion was \(1.08\cdot10^{-7}\). With a trial \(T=15000M\), the final maximum shift of either endpoint was below \(.000152g\). The proof uses a much larger constant in \(T\) for uniform control.

**Limitations and failed approaches.** Generic recurrence gives no polynomial orbit length here. Even a concentration bound at a single point then gives no useful uniform bound by the grid argument. In the proof the freedom to adjust each endpoint separately supplies the short period. The proof still pays \(\sqrt{\log M}\) in amplitude at the last union bound and uses a very long cell. It gives no Maxwell lower bound. In 2D the separable obstruction is stronger than the heuristic unrestricted power \(4/3\), so the construction alone cannot decide that conjecture.


**Numerical, an attempt to remove the logarithm.** In ladder_angles.py I differentiated the map from the straight torus coordinates to the trace and tested its first and second derivatives against finite differences. Relative Hessian discrepancies for the small checks were below \(6\cdot10^{-9}\). The sampled linear trigonometric approximation still had relative trace error about .42 at \(M=256\), and even fits including nearby coordinates had error above .16 in that test. The off-diagonal second derivatives also showed sizeable tails. Thus direct balancing of trigonometric sums has no demonstrated implication here for the maximum of the nonlinear trace through a period. No assumption on these diagnostics enters the argument.


**Numerical.** In ladder_adjust.py I tested peak reduction by moving the initial straight phases of closed orbits. It differentiates the inverse Abel map by linear solves, uses a smooth maximum on a subset of time samples, and compares with a finer direct ODE solution. The adjusted fine-grid maxima multiplied by \(\sqrt M\) at \(M=8,16,32\) were about 2.25, 1.94 and 2.03. The coarser optimizer underestimated them. At \(M=8\) a 1377-wave calculation gave a maximum band-edge error of about \(.000024g\) after the adjustment. These diagnostic examples use different gap fractions and shorter periods than the proof, and do not establish a uniform improvement to (L18).

**Numerical and heuristic, a different attempt to avoid the logarithm.** In [chirp_pilot.py](scripts/chirp_pilot.py) I tested a pair of chirped reflectors in one period. With \(D=\pi M\), \(K=1.25\) and \(C=.65\) or \(1.05\), the line potential on \([-KD,KD]\) is
\[
        Q(x)=4C D^{-1/2} (|x|/D)\cos(x^2/D).
\]
Its maximum modulus is bounded by \(4 CK/\sqrt D\). The heuristic was that at line energy \(E=k^2\) the local Bragg points would be \(x=\pm Dk\), and the round-trip propagation phase in between, after subtracting the phases at the mirrors, would be \(2D k^2\). This would favor clustering modulo \(1/M\) in energy. There is also an outer region between adjacent copies on the periodic line, with no such prediction for its levels.

The plane-wave pilot at three Bloch parameters classifies modes by their mean mass inside \(|x|<D\sqrt E\) and compares the modulus of the mean of \(\exp(2\pi i M E)\) for the two families. At \(M=120\), \(C=.65\), the fractionally aligned interior modes (mass above .65) gave .910, while the outer modes (mass below .35) gave .176. Using sampled intervals from **all** modes yielded no detected gap of their threefold sums in \([.9,1.1]\) in any run. A cutoff of three times the unit wavenumber had moved some centres substantially. At \(M=64\) increasing it from 5 to 7 changed the sampled band centres by at most \(.000019/M\). See [output](output/chirp_pilot.txt). This test concerns an alternative additive line construction. It supplies neither a proof of absence of gaps nor an estimate for the lower example of Theorem 6.

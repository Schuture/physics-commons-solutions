# A scalar dielectric from the one-dimensional ladders

**Theorem 12 (proved).** For \(0<\delta\le1/2,\ Y=\log(2/\delta)\),
\[
 W_{\rm M}(\delta)\ \ge\ e^{-31000}\frac{\delta^4}{Y^{12}}.              \tag{V1}
\]
One can use smooth scalar media with cubic cell of side at most \(2\cdot10^{13}M\) in mid-gap wavelengths, with \(M=\lceil e^{30000}\delta^{-4}Y^{12}\rceil\). The constants give large margins in estimates at very small amplitudes. There is no lower bound on the required feature size. The last step uses a limit. An explicit sufficient mixing frequency is given in [MIXED.md, I.7](MIXED.md).

**Strategy.** A sum of the scalar potentials in [LADDER.md](LADDER.md) has a gap. The same is true if we replace one of the one-dimensional factors \(d^*d\) by \(dd^*\). The resulting three sums are the components of a Witten Laplacian on vector fields. On vectors in the kernel of a modified divergence the latter gives a useful Maxwell test after changing the longitudinal component. A first-order differential term, quadratic in the profile amplitudes, is large enough to spoil the gap. We realize it by the first correction to the longitudinal projection at a high spatial frequency, using two different tensor entries in phase quadrature. Finally we realize the entire small tensor by an even finer scalar mixture. The role of scalar mixtures here was suggested by seed B §3.1 Lemma 1. We need general symmetric entries with unrestricted spatial dependence and prove the version used here. The separation proposition of that seed is not used. All statements and estimates in V.1–V.6 are **proved**. The use of (V1) is as a lower bound, leaving a gap in powers from the proposed square law for Maxwell.

## V.1. Stronger control of a ladder and its positive solution

Write \(h=\log M\ge 30000,\ T=2\cdot10^{13}M,\ g=(M-3/2)^{-1}\). In this file \(T\) denotes the period. Use the closed frequencies and endpoints of L.1–L.5 of LADDER.md. We will choose one orbit of the phases. We use \(Q\) for its one-dimensional potential and
\[
   a=-v'/v,\qquad v=\sqrt{|F(0,x)|},\qquad Q=a^2-a'.
\]
This follows from the positive solution in L.5. We claim that one can choose the orbit so that
\[
       \|Q\|_\infty\le 30\sqrt{h/M},\qquad
       \|a\|_\infty\le e^{540} h^3/\sqrt M .                         \tag{V2}
\]
Controlling this logarithmic derivative separately matters here. The bound by \(\sqrt{\|Q\|_\infty}\) from its differential equation alone would lose a power of \(M\).

### Concentration for nonidentical functions of the gap points

For the invariant probability (L6) and \(Z=\sum_i f_i(\mu_i)\) with \(f_i\) real Lipschitz on its own interval of constant \(c_i\), one has
\[
       \mathbb E\exp(t(Z-\mathbb EZ))\le
                              \exp(t^2 g^2\sum_i c_i^2),\qquad t\in\mathbb R .
                                                                    \tag{V3}
\]
Here is a direct coupling proof. Tilt by \(\exp(t Z)\). The conditional density in coordinate \(i\) given the others is proportional on \(I_i\) to
\[
              e^{t f_i(u)}\prod_{\ell\ne i}|u-\mu_\ell|/\sqrt{|R(u)|}.
\]
Vary just the outside coordinate \(\mu_j\) upwards. The conditional distribution shifts stochastically to the right. Indeed the derivative of the mean of any increasing bounded function is its covariance with \(-1/(u-\mu_j)\), nonnegative as in L.3. Under the common uniform quantile coupling, the mean absolute displacement is therefore the change in mean of \(u\). Its derivative is at most \(C_{ij}=.34^2/[k(k-.68)]\) for \(k=|j-i|\) by (L8)'s range estimate. Put \(C_{ii}=0\). To vary the tilt \(t\) alone, the derivative of each distribution function has modulus at most \(.68g c_i/4\), by the indicator covariance and the range bound. In the quantile coupling, mean absolute displacement is the integral in \(u\) of the absolute difference of the distribution functions. This follows by integrating the difference of interval indicators for the two ordered quantiles at each uniform input, or equivalently using nested events at each threshold. The cost from 0 to \(t\) is thus at most \(.12g^2 c_i |t|\). All differentiations here use bounded functions and the disjointness of the intervals.

Start the original and tilted point processes each with their own law. Repeatedly choose a common uniformly random coordinate to update by the two conditional distributions using the same uniform input. Each marginal law is stationary since the exact conditional distributions are used. By the triangle inequality for the quantile integrals, the vector of expected absolute differences \(d\) after each step satisfies
\[
       d_{\rm new}\le(1-1/M)d+M^{-1} C d + .12 g^2 |t| c/M .
\]
The Euclidean operator norm of the symmetric nonnegative \(C\) is at most .92 by (L8). Iteration gives \(\limsup\|d\|_2\le1.5g^2 |t|\|c\|_2\). In particular the absolute difference of expectations of \(Z\) in the two laws is at most \(1.5g^2 |t|\|c\|_2^2\) by Cauchy–Schwarz. Integrate the logarithmic moment derivative from 0 to \(t\) to get (V3).

### The velocities and the signs

At \(r_i=(i-1)g\) put
\[
 L_i=\sum_{j=1}^M
       \log\frac{|r_i-\mu_j|}{\sqrt{(r_i-a_j)(r_i-b_j)}}.
\]
We have \(\mathbb E e^{L_i}\ge1\) by (L16) and \(P(z)=\mathbb E F(z)\), since the sign at a band point is fixed. The squared Lipschitz constants of the summands, times \(g^2\), sum to at most 200. Indeed use \(1/(k-.84)\) for \(k=|j-i|\ge1\) and \(1/.16\) at zero, and integral comparison. Thus \(\mathbb E L_i\ge-200\) by (V3). For \(D=\lceil h\rceil\), the terms with \(k\le D\) have total range below \(24+2\log h\), by the same Lipschitz bounds times .68, summing the harmonic series. For the rest the sum of squared constants times \(g^2\) is below \(8/h\). By (V3) and exponential Markov, the latter sum falls below its expectation by more than 100 with probability at most \(\exp(-100^2 h/32)\). It follows that except on an event of probability at most \(M^{-100}\), simultaneously for all \(i\),
\[
                             L_i\ge-400-2\log h .
\]
In the product of (L3) we may pass from \(r_i\) to \(\mu_i\) for all factors except its own using the log derivative bounds of L.4.1. The same proof gives the ratio bound 13 since it only used that the roots \(z_j\) there lie in their own intervals, here replaced by \(\mu_j\). The removed factor at \(r_i\) is at most \(\sqrt{.84/.16}\). Hence simultaneously
\[
     \frac{\dot\varphi_i}{2\sqrt{\mu_i}}
       =\prod_{j\ne i}\frac{\sqrt{(\mu_i-a_j)(\mu_i-b_j)}}{|\mu_i-\mu_j|}
         \le 40 e^{-L_i}\le e^{410}h^2,                              \tag{V4}
\]
where the dot is differentiation in \(x\).

Conditional on the \(\mu_i\)'s, the signs of \(\sin\varphi_i\) are independent fair signs, by the invariant angle density in L.2. The quantity \(a=-\tfrac12\sum_i\dot\mu_i/\mu_i\) is a signed sum, and the individual magnitudes are bounded by \(.34g\, e^{410}h^2/\sqrt{\mu_i}\) on (V4). Their squared sum is at most \(e^{830}h^5/M\) by \(\mu_i\ge .16 i g\). The elementary inequality \(\cosh s\le e^{s^2/2}\) by power series and the exponential Markov inequality now show
\[
            \Pr\{|a|>e^{530} h^3/\sqrt M\}\le 2 M^{-90}.
\]
This includes the exceptional probability for (V4). Use the same \(T M^2\) grid as in L.5 and the union bound there for \(Q\), along with this new bound for \(a\). The sum of the two failure probabilities is less than 1. The deterministic bound \(\|Q\|_\infty\le2\) follows from the total lengths of the gaps. At extrema of \(a\) one has \(a'=0\), hence \(\|a\|_\infty\le\sqrt2\) and \(\|a'\|_\infty\le4\). Interpolate between grid points and apply L.5's argument for \(Q\), obtaining (V2) for a common orbit.

### Analytic strip and Fourier truncation

Both \(Q,a\) extend analytically to \(|\operatorname{Im}x|<10^{-6}\) with bound 100. We give details to avoid a smoothness estimate depending on the number of gaps. For \(|z|=4\) put
\[
 J(z,x)=\left(\frac{F(z,x)}
                       {\sqrt{\prod_j(z-a_j)(z-b_j)}}\right)^{1/2},
 \qquad J=1+\frac{Q(x)}{4z}+O(z^{-2})
\]
using the branches near infinity, continued to this circle by the logarithmic series in \(1/z\). For real \(x\), \(1/2<|J|<2\), since \(\sum_j(b_j-a_j)\le1\), all endpoints are below 2, and \(|\partial_u\log(1-u/z)|\le1/2\) on their range. The identity (L4) gives
\[
               J_{xx}=(Q-z)J+z/J^3,\qquad
               Q=4\int_0^{2\pi} zJ(z,x)\,\frac{d\theta}{2\pi},
                       \quad z=4e^{i\theta}.
\]
Thus \(|J_{xx}|\le44\) and \(|J_x|\le26\) for real \(x\) by Taylor's formula over a unit interval. For completeness solve the first-order system for \(J,J_x,a\), with \(a'=a^2-Q\), by integral iteration in the disk of radius \(10^{-6}\) about any real point, with values continuous in the circle variable. In the supremum ball of radius \(1/4\) around the initial triple, \(|J|\ge1/4,\ |Q|\le36\), and the right side is bounded by \(10^3\) with Lipschitz constant \(10^4\) or less by the displayed formulas. Integration along radii is a strict contraction on this ball of holomorphic functions continuous up to its boundary. The solution agrees with the real functions by uniqueness, and the disks agree on overlaps. This proves the strip claim.

Put \(L=10^{10}h\) and take \(a^\circ\) to be the Fourier truncation of \(a\) to \(|q|\le L,\ q\in(2\pi/T)\mathbb Z\). We have, with \(b=e^{620} h^3/\sqrt M\),
\[
 \max_{j\le3}\|(a-a^\circ)^{(j)}\|_\infty\le M^{-10},\qquad
 \max_{j\le3}\big(\|a^{(j)}\|_\infty+\|(a^\circ)^{(j)}\|_\infty\big)\le b.   \tag{V5}
\]
In fact for either \(a\) or \(Q\), translation of the Fourier integral by imaginary part \(\pm 10^{-6}/2\) gives coefficients bounded by \(100e^{-5\cdot10^{-7}|q|}\). The sum of these bounds times \(1+|q|^3\) beyond \(L\) is at most \(10^{60} M e^{-10^{-7}L}<M^{-10}\) by summing a geometric series after absorbing the cubic. For the first two derivatives of the truncation of \(Q\) use \(j!e L^j\) times its real-axis supremum. Indeed a trigonometric polynomial of highest frequency \(\le L\) grows by at most \(e^{L|y|}\) at imaginary part \(y\), by multiplying it by the extremal exponential and applying the maximum principle in the disk in each orientation. Apply the Cauchy estimate at radius \(1/L\). Thus \(\|Q^{(j)}\|_\infty\le 200 L^j\sqrt{h/M}\) for \(j\le2\) (or use 300 here). Using (V2) and \(a'=a^2-Q\), then its first two derivatives, gives (V5). In particular \(a^2\) is bounded by \(\sqrt{h/M}\) in this range of \(h\).

## V.2. A vector comparison using first-order factors

We work on \(\mathbb R^3\), with the usual \(L^2\) norms and Sobolev norms from \((1+|\xi|^2)^{s/2}\). Put \(a_i=a(x_i)\) and now also write \(a\) for the column of the \(a_i\)'s. A prime on \(a_i\) differentiates its single coordinate. Define on scalars and vectors, respectively,
\[
 \begin{split}
     d&=\nabla+a,\qquad d^*=-\operatorname{div}+a^{\mathsf T},\\
     Q_\Sigma&=\sum_i(a_i^2-a_i'),\qquad
     W=Q_\Sigma I+2\operatorname{diag}(a_i'),\\
     L_0&=d^*d=-\Delta+Q_\Sigma,\qquad L_1=-\Delta+W,\qquad
     T_1=L_1-I .
 \end{split}                                                        \tag{V6}
\]
Both \(L_j\) have spectrum at distance \(\ge .011g\) from 1. For \(L_0\) this is L.6–L.7 and (L2). For \(L_1\) each component uses one of the one-dimensional factors \((\partial+a)(-\partial+a)\) in place of \((-\partial+a)(\partial+a)\). The nonzero spectra agree by polar decomposition, and 0 belongs to the allowed closed set \(S\) in L.1. The first-order realizations on \(H^1\) are closed adjoints, and the products have domain \(H^2\) by boundedness of \(a,a'\). Apply the same tensor-sum argument as in L.7, using Teschl Theorems 4.10 and 4.17 in the edition cited in NOTES.md.

Define the first-order, formally self-adjoint operator \(\mathcal C\) by
\[
  \mathcal C_{ij}
   =\sum_{\ell=1}^3 (a_i\partial_\ell a_j-a_j\partial_\ell a_i)\partial_\ell
     +\tfrac12(a_i\Delta a_j-a_j\Delta a_i)
     -\nabla a_i\cdot\nabla a_j.                                      \tag{V7}
\]
In this formula derivatives of a coefficient in parentheses act only on the coefficient. We prove a comparison to be applied to a smooth test field below. Let
\[
     H_0=\operatorname{curl}^2-I+W,\qquad B=T_1-dd^*,\quad
     S_0=I-d a^{\mathsf T},\qquad R=a a^{\mathsf T}.
\]
The following identities hold on smooth fields and distributionally
\[
 \begin{split}
       L_1d=dL_0,\qquad d^*L_1=L_0d^*,\qquad Bd=-d,\\
       H_0+\mathcal C+\mathcal C_3
         = S_0^*B S_0+\tfrac12(T_1 R+R T_1),\qquad
                (\mathcal C_3)_{ij}=(a_i'+a_j')a_i a_j.             \tag{V8}
 \end{split}
\]
For the intertwining, differentiate \(Q_\Sigma\) and use \(\partial_iQ_\Sigma=2a_i a_i'-a_i''\) in component \(i\). Next,
\[
  S_0^*BS_0=B+d a^{\mathsf T}+a d^*-a L_0 a^{\mathsf T},\qquad
  H_0=B+d a^{\mathsf T}+a d^*-R .
\]
Here \(\operatorname{curl}^2=-\Delta+\nabla\operatorname{div}\) and \(\nabla=d-a\). In \(a(I-L_0)a^{\mathsf T}+(T_1 R+R T_1)/2\) the second derivatives on the vector cancel and the product rule leaves (V7) and \(\mathcal C_3\).

Set the scales
\[
 \begin{gathered}
 K=\text{least multiple of }2\pi/T\ \text{at least }e^{1600}h^6,\qquad
 \beta=b\sqrt K,\qquad r=e^{-200}/M .\\
 \beta\le e^{-1000}\delta^2,\quad \beta^3+b^2/K+M^{-10}< e^{-350}/M,
                  \qquad L<K/10^4.                                \tag{V9}
 \end{gathered}
\]
For these inequalities use \(K\le2e^{1600}h^6,\ 30000\le h\le 30000Y\), \(M\ge e^{30000}\delta^{-4}Y^{12}\). In particular \(\beta\le 2 e^{1420}h^6 e^{-h/2}\), \(b^2/K\le e^{-360}/M\), and \(h^{18}e^{-h/2}\) decreases in the range used.

**Comparison claim.** There cannot be a transverse \(u\in H^2\) (meaning \(\operatorname{div}u=0\)) and a field \(E\in H^1\) with \(\operatorname{curl}^2 E\in L^2\) satisfying
\[
 \begin{gathered}
      .8\le\|u\|\le 2,\qquad
      \|(-\Delta-1)u\|\le10^6 b,\qquad
      \|E-u\|_{H^1}\le10^{10} b,\\
                    \|(H_0+\mathcal C)E\|\le e^{100} r .            \tag{V10}
 \end{gathered}
\]
To see this, let \(w=(L_1-dd^*)u\). Since \(d^*u=a^{\mathsf T}u\), we have \(\|w-u\|\le10^7 b\) using (V5) and \(\|u\|_{H^2}\le 5\). The intertwining gives \(d^*w=0\). With \(U=T_1^{-1} w\) we have
\[
         \|U\|_{H^2}\le 2000 M,\qquad d^*U=0 .
\]
Indeed \(\|T_1^{-1}\|\le100 M\) and \(T_1=-\Delta-1+W\) with \(\|W\|\le10b\). Also \((L_0-1)d^*U=0\), and \(d^*U\in H^1\) is then in \(H^2\) by the scalar equation, hence zero by the spectral bound.

Test (V8) on \(E\) against \(\widetilde U=U+d(a^{\mathsf T}U)\). Put \(q=a^{\mathsf T}d(a^{\mathsf T}U)\). We have
\[
 S_0\widetilde U=U-d q,\qquad B S_0\widetilde U=w+d q .
\]
Consequently
\[
  \langle\widetilde U,S_0^*BS_0 E\rangle
       =\langle w,E\rangle+\langle d q,S_0 E\rangle .
\]
All these tests are valid weakly. For example, the expression \(B S_0\widetilde U\) is in \(L^2\) by \(Bd=-d\), \(q\in H^1\), and \(U\in H^2\). Equivalently prove the tested identity for smooth fields, writing \(B U=T_1U-dd^*U\) before using \(d^*U=0\), then approximate \(U\) in \(H^2\) and \(E\) in \(H^1\). The displayed products after using \(Bd=-d\) are continuous in these norms.

Here are explicit error bounds. For multiplication by a matrix with all derivatives through order \(j\le2\) bounded in operator norm by \(m_0\) use \(30 m_0\) as an \(H^j\) bound by the product rule. This also applies to \(H^{-1}\) by duality when \(j=1\). Thus
\[
 \begin{split}
 &\|\widetilde U\|_{H^1}\le 3000M,\quad
       \|\widetilde U-U\|_{H^1}\le10^6 bM,\quad
       \|q\|_{H^1}\le10^9 b^2 M,\\
 &\|S_0 E\|\le 4,\quad \|d^*E\|\le10^{11} b,\quad
       \|T_1 E\|_{H^{-1}}\le10^{11}b .
 \end{split}
\]
For the last two estimates use (V10), \(\operatorname{div}u=0\) and \(\|T_1 u\|\le2\cdot10^6 b\). The term with \(d q\) costs at most \(10^{22} b^3 M\), by using \(\langle d q,E\rangle=\langle q,d^*E\rangle\) and \(\|d(a^{\mathsf T} E)\|\le10^3 b\). For the anticommutator term in (V8), write
\[
 \langle\widetilde U,T_1 R E\rangle
     =\langle w,R E\rangle+\langle\widetilde U-U,T_1 R E\rangle .
\]
Use \(\|R\|_{H^1\to H^1}\le10^3 b^2\), \(\|T_1\|_{H^1\to H^{-1}}\le2\) and the preceding bounds. The cost, including \(\langle R\widetilde U,T_1 E\rangle\) and the cubic term, is at most \(10^{22}(b^2+b^3M)\). Finally \(|\langle w,E\rangle|\ge .6\) by the bounds on \(w-u,E-u\). This contradicts the residual in (V10), since
\[
    3000 M e^{100} r+10^{23}(b^2+b^3 M)<.1 .
\]
This proves the comparison.

## V.3. The intermediate tensor

Use (V5)'s real trigonometric polynomial \(a^\circ\). In a formula with a superscript circle all occurrences of \(a\) and its derivatives are replaced by those of \(a^\circ\), including in \(W^\circ\) and \(\mathcal C^\circ\). Let \(P_i=e_i e_i^{\mathsf T}\) on the three components. For every ordered \(i\ne j\) use the vector \(k_{ij}e_i\), where \(k_{ij}\) is \(2K\) for \(j=i+1\) cyclically and \(3K\) for the other \(j\). Define
\[
 \begin{split}
       A_{ij}&=\sqrt{k_{ij}/2}\left(a_i^\circ P_i+
                                 i_{\mathbb C}(a_j^\circ)' P_j\right),\\
       F&=\sum_{i\ne j}\big[e^{i_{\mathbb C} k_{ij}x_i} A_{ij}
                            +e^{-i_{\mathbb C} k_{ij}x_i}\overline{A_{ij}}\big],
                                                        \tag{V11}
 \end{split}
\]
where \(i_{\mathbb C}=\sqrt{-1}\). The real symmetric local matrix \(G\) is
\[
 \begin{split}
     G_{ii}&=-\sum_{j\ne i}k_{ij}(a_i^\circ)^2-((a_i^\circ)')^2,\\
     G_{ij}&=-\tfrac12\left(a_i^\circ(a_j^\circ)''
                           +a_j^\circ(a_i^\circ)''\right),\qquad i\ne j .
 \end{split}                                                         \tag{V12}
\]
Set
\[
     B_1=W^\circ+G+F,\qquad \varepsilon_*=I-B_1 .
\]
This is a smooth real symmetric periodic tensor. Directly from the definitions
\[
  \|W^\circ\|_\infty\le10b,\qquad
  \|G\|_\infty\le 20\beta^2,\qquad
  \|F\|_\infty\le40\beta,\qquad\|B_1\|_\infty\le100\beta.
\]
In particular it is positive definite. We will prove
\[
            \|(\operatorname{curl}^2-\varepsilon_*)E_*\|
                              \ge r\|E_*\| .                         \tag{V13}
\]
The operator domain throughout is the free electric domain.

### The constant and linear terms from two fast factors

Write \(\Pi\) for the longitudinal projection on vector fields, symbol \(\Pi(\xi)=\xi\xi^{\mathsf T}/|\xi|^2\), and \(P=I-\Pi\). Assign any value at zero, a null set. Write \(D=-i_{\mathbb C}\nabla\). For a coordinate axis \(e_i\) and any \(\xi\),
\[
 \left\|\Pi(\pm k e_i+\xi)-P_i\mp k^{-1}B_i(\xi)\right\|
       \le20|\xi|^2/k^2,\quad
 B_i(\xi)=e_i\xi_\perp^{\mathsf T}+\xi_\perp e_i^{\mathsf T},\quad
 \xi_\perp=\xi-(\xi\cdot e_i)e_i .                                 \tag{V14}
\]
For \(|\xi|\le k/2\) multiply out the denominator, which divided by \(k^2\) is at least \(1/4\). For larger \(|\xi|\) use norm bounds for the three terms separately.

Let \(P_0\) denote the frequency cutoff to \(|\xi|\le K/4\). If \(u=P_0u,\ \|u\|_{H^2}\le5\), then
\[
        \|P_0(G+F\Pi F)u-P_0\mathcal C^\circ u\|
                               \le10^{10}b^2/K .                     \tag{V15}
\]
Only the opposite carriers in each individual pair in (V11) contribute since the envelopes have support radius \(L\) and any other sum of signed carriers has length \(\ge K\). Before the final projection the surviving expression for a pair is
\[
 \overline{A_{ij}}\,\Pi(k_{ij} e_i+D) A_{ij}
          + A_{ij}\,\Pi(-k_{ij} e_i+D)\overline{A_{ij}} .
\]
By (V14) its remainder after the linear term is bounded on \(u\) by \(10^8 b^2/K\), using (V5) on the two derivatives of the amplitudes. The constant term gives \(k_{ij}(a_i^\circ)^2P_i\). For the linear term abbreviate \(f=a_i^\circ,\ g_1=(a_j^\circ)'\). The only nonzero cross terms in \(B_i\) have derivative index \(j\), giving
\[
  f g_1(e_i e_j^{\mathsf T}-e_j e_i^{\mathsf T})\partial_j
                         + f g_1' e_i e_j^{\mathsf T}.
\]
Indeed one composition has \(f\partial_j(g_1\,\cdot)\), the other has \(-g_1\partial_j(f\,\cdot)\), and \(\partial_j f=0\). Adding the reverse ordered pair and (V12) gives exactly (V7) with the truncated coefficients. This proves (V15).

## V.4. Removing the high and longitudinal modes

Suppose (V13) fails at a unit vector \(E_*\), with residual \(f_*=(\operatorname{curl}^2-I+B_1)E_*\), \(\|f_*\|<r\). Put \(v=P E_*\), \(D_0=-\Delta-1\). The longitudinal equation is \(E_*=v+\Pi B_1 E_*-\Pi f_*\), so \(\|E_*-v\|\le 101\beta\). Also \(\|D_0 v\|\le 101\beta\) and \(\|v\|_{H^2}\le3\). Using the longitudinal equation twice in the transverse one gives
\[
      \|D_0 v+P(B_1+B_1\Pi B_1)v\|\le 2r+10^7\beta^3 .
\]
In fact the term with \(E_*-v\) after extracting \(B_1\Pi B_1 v\) is bounded by \((100\beta)^2\cdot101\beta\). The residual terms cost at most \((1+100\beta)r\).

Set \(u=P_0 v\). We have \(.8\le\|u\|\le1\), and the norm of \(v\) beyond \(K/8\) is at most \(2\cdot10^4\beta/K^2\) from the bound on \(D_0v\). Thus we may apply \(P_0\) to the displayed equation and replace \(v\) by \(u\) in the last terms at cost \(10^8\beta^2/K^2\). All quadratic terms involving \(G\) cost at most \(10^5\beta^3\). In the other quadratic terms the ones with just one fast factor vanish after projection, as does the first-order fast term by frequency support. Use (V15) on the two-fast term. It follows that
\[
 \big\|D_0 u+ P_0 P (W^\circ+W^\circ\Pi W^\circ+\mathcal C^\circ)u\big\|
        \le 2r+10^{12}(\beta^3+b^2/K).
\]
To drop \(P_0\) from the second term it suffices to estimate its inputs beyond \(K/8\). Indeed the total transfer of the displayed operators is below \(K/8\). For \(W^\circ+W^\circ\Pi W^\circ\) use the \(L^2\) estimate on that part of \(v\) just proved. For the first-order term, the same bound on \(D_0 v\) gives \(H^1\) norm at most \(2\cdot10^4\beta/K\) there. Use \(\|\mathcal C^\circ\|_{H^1\to L^2}\le 100 b^2\). Replace the truncated coefficients by the original ones using (V5). Combining with (V9),
\[
       \|D_0 u+P(W+W\Pi W+\mathcal C)u\|\le 3r,\qquad
                           \|D_0u\|\le 10^6 b .                     \tag{V16}
\]
For instance the errors accumulated in this paragraph aside from \(2r\) are at most \(10^{16}(\beta^3+b^2/K+M^{-10})<r\).

Now use
\[
            E=u+\Pi W u+\Pi W\Pi W u+\Pi\mathcal C u .
\]
The extra fields are longitudinal, so \(\operatorname{curl}^2 E=\operatorname{curl}^2 u\). By (V5)–(V7), \(\|W\|_{H^1\to H^1}\le10^3 b\), \(\|\mathcal C\|_{H^2\to H^1}\le10^5 b^2\), and \(\Pi\) is a contraction in each of these Sobolev norms. Consequently \(\|E-u\|_{H^1}\le 10^{10} b\). In \((H_0+\mathcal C)E\) the negative of the added terms cancels all longitudinal contributions through second order, and the expression left through second order is (V16). The remainder is \(W(\Pi W\Pi W u+\Pi\mathcal C u)+\mathcal C(E-u)\), bounded by \(10^{14} b^3\). This contradicts (V10), proving (V13).

## V.5. Realizing the tensor by scalar media

We give the approximation argument including the electric longitudinal fields. Set
\[
           \tau=10^{-8}\delta,\qquad
           \alpha=\frac{1+\sqrt{1+6\tau^2}}2,\qquad m=1+\delta/3 .
\]
We have \(\|\varepsilon_*-I\|_\infty\le\tau^2/100\) by (V9). We will use a scalar of the form
\[
    \varepsilon_N(x)=m\{\alpha+U(x,2\pi Nx/T)\},\qquad
        U(x,\theta)=\sum_{\ell\in\mathcal D} c_\ell(x)\cos(\ell\cdot\theta),
 \quad \mathcal D=\{e_i\}\cup\{e_i\pm e_j:i<j\},\quad N\in\mathbb N .
                                                                    \tag{V17}
\]
There are nine directions. The \(c_\ell\)'s will be smooth \(T\)-periodic real functions with \(\sum |c_\ell|\le12\tau\). This gives \(1\le\varepsilon_N\le1+\delta\) since \(0\le\alpha-1\le2\tau^2\). Denote averages on the fast torus by angular brackets in this section. Let \(\Pi_\theta\) be the Fourier multiplier of symbol \(\Pi(n)\) for \(n\in\mathbb Z^3\setminus\{0\}\) and zero at 0. At each \(x\) set
\[
  \mathcal F=(I+\alpha^{-1}\Pi_\theta U)^{-1}I,\qquad
  \mathcal E=\alpha I+\langle U\mathcal F\rangle ,                    \tag{V18}
\]
where the rightmost \(I\) in the first equation is the constant frame of three columns. The inverse exists by geometric series, and \(\mathcal E\) is real symmetric since \(U(I+\alpha^{-1}\Pi_\theta U)^{-1}\) is self-adjoint by its series.

### Choosing the nine amplitudes

Write \(P_\ell=\ell\ell^{\mathsf T}/|\ell|^2\). For the three minus pairs use \(c_\ell=\tau\), and for the six remaining vectors put \(c_\ell=\tau\sqrt{1+s_\ell}\), \(\|s\|_\infty\le1/2\). Since \(\sum_{\mathcal D}P_\ell=3I\) and \(\alpha-3\tau^2/(2\alpha)=1\), expansion of (V18) gives
\[
 \mathcal E=I-\frac{\tau^2}{2\alpha}\mathcal L(s)+\mathcal R(s),\qquad
    \mathcal L(s)=\sum_{\text{six}} s_\ell P_\ell .
\]
The quadratic term uses the orthogonal cosine averages \(1/2\). The inverse of \(\mathcal L\) on symmetric matrices has norm at most 6 from matrix operator norm to maximum norm. In fact the plus-pair coefficients are twice the off-diagonal entries, and then subtract the diagonal contributions of the pairs to get the remaining coefficients. The geometric series gives
\[
   \|\mathcal R(s)\|\le 10^4\tau^3,\qquad
   \|\mathcal R(s)-\mathcal R(s')\|\le 10^5\tau^3\|s-s'\|_\infty .
\]
Indeed \(\|U\|_\infty\le12\tau\), its difference is bounded by \(12\tau\|s-s'\|_\infty\), and the terms with \(n\ge3\) factors have difference bounded by \(n(12\tau)^n\|s-s'\|_\infty\). The fixed point equation
\[
        s=\frac{2\alpha}{\tau^2}\mathcal L^{-1}
                        (I-\varepsilon_*+\mathcal R(s))
\]
therefore sends the closed half-unit box strictly inside itself with Lipschitz constant \(<1/2\). It has a unique solution, smooth in the entries of \(\varepsilon_*\) since the equation is smooth with invertible derivative after subtraction of the right side. The amplitudes are periodic, and we now have \(\mathcal E(x)=\varepsilon_*(x)\) exactly.

### Passage to the electric equation

For \(G=\varepsilon_*- \alpha I\) or \(G=U_N I:=U(x,2\pi Nx/T)I\) write
\[
     T_G=(I+\alpha^{-1}\Pi G)^{-1},\qquad
     H_G=(-\Delta-\alpha)-P G T_G
\]
on transverse fields with domain transverse \(H^2\). Here \(\|G\|_\infty<1/10,\ \|T_G\|\le2\). The bounded term on this subspace is self-adjoint since \(G T_G\) is self-adjoint. Denote the two choices by the subscripts \(*\) and \(N\), respectively, so \(H_*\) here denotes the transverse operator. For transverse \(v\), \(P T_G v=v\), \(\Pi(\alpha I+G)T_G v=0\). Thus
\[
       (\operatorname{curl}^2-\alpha I-G)T_G v=H_G v .
\]
In particular by (V13), \(\|H_* v\|\ge r\|v\|\). This self-adjoint operator has inverse of norm \(\le 1/r\) and the inverse has norm \(\le4/r\) from transverse \(L^2\) to \(H^2\) by the equation.

We claim
\[
         \|H_N-H_*\|_{H^2\to H^{-2}}\longrightarrow0                 \tag{V19}
\]
on the transverse subspace. Here both the input and test are allowed two derivatives. We include a proof of the averaging. In the space \(L^2(\mathbb R^3_x\times\mathbb T^3_\theta)\), define the projection \(\boldsymbol\Pi\) which acts by \(\Pi(n)\) on each fast Fourier index \(n\ne0\), and by \(\Pi(D)\) in \(x\) on the zero index. For transverse \(v=v(x)\) solve
\[
       Z=(I+\alpha^{-1}\boldsymbol\Pi U)^{-1} v .
\]
The nonzero fast modes give \(Z=\mathcal F\langle Z\rangle\), by (V18). The zero mode then gives
\[
  \langle Z\rangle=v-\alpha^{-1}\Pi(D)\langle U Z\rangle,\qquad
  \langle U Z\rangle=(\varepsilon_*-\alpha I)\langle Z\rangle ,
\]
so \(\langle U Z\rangle=G_* T_{G_*}v\).

For the identification of this limit with that of \(U_N T_{U_N I}\), first truncate both geometric series to finitely many factors. The operator norm error on \(L^2\) is uniformly small for long series by the same norm bounds. Approximate the finitely many slow coefficients in \(U\) uniformly by trigonometric polynomials, giving arbitrarily small additional norm error by telescoping (smooth periodic coefficients have summable Fourier series by integration by parts). Cut input and test Fourier supports to \(|\xi|\le R\) at cost \(O((1+R^2)^{-1})\) in the \(H^2\)-to-\(H^{-2}\) estimate by the \(L^2\) norm bounds. With these three truncations fixed there are only finitely many strings of shifts, each a sum of a bounded slow shift and \(2\pi N n/T\) for some integer vector \(n\). At a partial sum with \(n=0\) the multiplier \(\Pi(D)\) in the physical calculation acts exactly on the current slow frequency. For \(n\ne0\) its symbol tends uniformly on the bounded slow frequencies to \(\Pi(n)\). The final shift can pair with the test only for total fast index 0 when \(N\) is large. Thus term by term in operator norm between the cutoffs we obtain the fast average just computed. This proves (V19) by arbitrarily small errors in the three truncations. In particular it does not require convergence in operator norm without any derivatives.

For sufficiently large \(N\) take the norm in (V19) below \(r/100\). Suppose \(\|E\|=1\) and \(f=(\operatorname{curl}^2-\alpha I-U_N I)E\) has norm below \(r/100\). Then \(v=P E\) has \(\|v\|_{H^2}\le4\) and
\[
   E=T_{U_N I}(v-\alpha^{-1}\Pi f),\qquad
      \|v\|\ge .4,\qquad \|H_N v\|\le 2\|f\|.
\]
These follow by projecting the equation and using \(\|U_N\|_\infty<1/10\). By duality against \(H_*^{-1}\) applied to unit transverse \(L^2\) vectors,
\[
  \|v\|\le (4/r)\|H_* v\|_{H^{-2}}
         \le (4/r)(2\|f\|+4 r/100)<.4 .
\]
This contradiction proves the uniform electric lower bound \(r/100\) for \(\varepsilon_N/m\).

## V.6. Gap and period

We have proved a lower bound at the single energy \(\lambda_0=1/m\). Conjugating by \(\varepsilon_N^{-1/2}\) shows that the electric operator \(\varepsilon_N^{-1/2}\operatorname{curl}^2\varepsilon_N^{-1/2}\) has distance at least \(r/[100(1+\delta)]\) from \(\lambda_0\), by the self-adjoint spectral test. Its positive spectrum agrees with that of the magnetic operator by §2 of NOTES.md. Positive spectral points exist on either side. Indeed for any \(\lambda>0\), use a transverse cutoff plane wave of squared wave number \(2\lambda(1+\delta)/(2+\delta)\) in the electric test. Pointwise \(\big||k|^2/\varepsilon_N-\lambda\big|\le\lambda\delta/(2+\delta)\). Taking the cutoff radius to infinity gives a spectral point in the corresponding interval about \(\lambda\), by the first quotient in (4) at this energy. Take \(\lambda=1/4,3\). The gap containing \(\lambda_0\) therefore has positive finite ends, and its relative width is at least \(r/100\) by the symmetric interval just obtained. Its centre is \(<4\), and the side in mid-gap wavelengths is \(\le T\sqrt{4}/(2\pi)<2\cdot10^{13} M\). The definition of \(M\) gives (V1).

## V.7. Numerical tests and limitations

**Numerical.** The initial plane-wave pilot in maxwell_pilot.py tested the anisotropic tensor with small two-harmonic first-order factors. It compares the sampled near-zero electric levels of \(\operatorname{curl}^2-\varepsilon_*\) with two copies of the scalar sum for a simple plane wave and two crossings with four and six momenta respectively. Its truncation keeps the modes reachable by one application of the potential from the selected free shell. For the six-momentum crossing the largest paired error divided by the square of the test amplitude at \(K=24\) was .752 for the raw diagonal design and .0144 for the corrected one. These are local spectral comparisons, with no numerical claim of a complete gap.

* maxwell_profiles.py checks (V3) in small dimension, the conditional order, the speed factors, the signed sum bound, the Riccati and analytic differential equations through \(M=192\), and the scale choices in (V9). One adversarial phase configuration at \(M=192\) yielded a speed factor above 38, illustrating the reason for the product estimate.
* maxwell_identities.py checks (V8) by Fourier differentiation and the symbol expansion and projected correction (V14)–(V15) on small Fourier amplitudes. The product \(K\) times the observed correction error divided by squared amplitude was between .96 and .97 in four runs.
* maxwell_mixture.py tests the tensor inverse, the nine amplitudes, the electrostatic iteration (V18), the longitudinal elimination and convergence to the compressed symbol with a constant slow tensor. At test \(\tau=.01\) the observed compressed error divided by \(\tau^2\) decreased from .035 at \(N=3\) to \(2.2\cdot10^{-6}\) at \(N=400\). Scales in the numerical tests are enlarged for floating point arithmetic. The matching outputs are in output/.

**Limitations.** Simply taking the three diagonal potentials from (V6) leaves a quadratic differential error in (V8). Its bound in terms of the supremum of \(a\) and derivatives is too large for the target scalar gap. The fast carriers and longitudinal correction address that problem. The passage to a scalar permittivity still costs two powers of amplitude in the effective anisotropy. This construction does not attain a Maxwell square lower bound. See [MIXED.md](MIXED.md) for the logarithmic improvement and a quantitative refinement of the final mixing step.

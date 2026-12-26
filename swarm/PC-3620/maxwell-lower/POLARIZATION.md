# A quantitative polarization obstruction for the grid construction

**Proved by hand.** For the profiles in [NOTES.md](NOTES.md) I show that matching even a family of first-order reflection amplitudes in the two transverse polarizations, in a specified square-sum norm, requires anisotropy of size at least \(10^{-5}\sqrt q\) in a local tensor. A scalar perturbation supplemented by repeated scattering through a uniformly bounded smooth inverse has the same obstruction up to an error of order the squared contrast. This explains a fourth power in this realization strategy. It is a conditional obstruction, with no upper-bound claim on gaps for general Maxwell media.

All claims below are **proved** except the final numerical paragraph. Equations cited by number refer to `NOTES.md`. Assume its (2) with \(N\ge10^{65}\), (6), the exact period (10), and the orbit estimates (3). The proof of the grid lemma applies to such \(N\) independently of how \(N\) is later related to \(\delta\). Write \(\langle f\rangle\) for a spatial mean over one period, including for fields on a cube. Fourier coefficients have mean normalization, so the sum of their squared moduli equals the mean squared norm.

## 1. A portion of the power must occur at oblique reflection frequencies

We first prove
\[
 \sum_{\substack{g\in (2\pi/L)\mathbb Z\\.4\le g\le.8}}
         |\widehat{w_0'}(g)|^2\ \ge\ 10^{-8}q .                         \tag{P1}
\]
It matters that the power is at \(.4\le g\le.8\), where transverse reflection distinguishes the two polarizations. The proof uses a pair of trace identities which hold along individual periodic orbits, even when there are many invariant tori for the time translation.

For \(s>0\) use \(m_s=w_s+\rho_s\) as in (29)–(30), defined by the same formulas at every positive scale. Its spatial mean is independent of the initial angles. Indeed for any continuous \(f\) on the intervals,
\[
 \left\langle\sum_j\frac{f(\mu_j)}{\prod_{k\ne j}(\mu_j-\mu_k)}\right\rangle
                 =\sum_j\omega_j L_j(f).
\]
By (7) the left integrand is the sum of the derivatives of the Abel primitives in §2.1 with entries \(f\) in place of the monomials. Over a period the angular winding vector is \(L\omega\) since its image under \(A\) is \(L{\bf e}_{\rm last}\). Thus each primitive contributes the claimed period integral. Taking \(f(y)=1/(-s^2-y)\) and using partial fractions proves the assertion for \(\langle1/F(-s^2,\cdot)\rangle\). Now \(\rho_s\) is a constant multiple of that reciprocal, and \(\langle w_s\rangle=0\).

Differentiating \(m_s'=W+s^2-m_s^2\) in \(s\), with dot denoting that derivative, gives
\[
        (\dot m_s/\rho_s)' + 2\dot m_s=2s/\rho_s
\]
by \(\rho_s'=-2 w_s\rho_s\). Hence \(\partial_s\langle m_s\rangle=\langle T(-s^2,\cdot)\rangle\), in the notation of §5.3. Since the left side is independent of the orbit, average the right side under (11) and use (12). The result is \(p'(\mathrm i s)\) of §3.2. At infinity \(\langle m_s\rangle=s+O(1/s)\) directly from the formula for \(\rho_s\). It follows by the Cauchy representation that
\[
 \langle m_s\rangle=\operatorname{Im} p(\mathrm i s)
                 =s+\frac1\pi\int_{\mathbb R} \frac{s v(u)}{u^2+s^2}\,du .
\]
Put \(b_s=m_s-s\). For \(s^2>\|W\|_\infty\) the function \(m_s\) is positive by its positive mean and the upward derivative at every possible zero. At its extrema \(m_s^2=s^2+W\), so \(\|b_s\|_\infty\le\|W\|_\infty/s\). The equation
\[
                     b_s'+2s b_s=W-b_s^2
\]
gives \(\langle W\rangle=2\pi^{-1}\int v\) by averaging and passing to \(s\to\infty\). Substitution now gives the exact identities
\[
 \langle b_s^2\rangle=\frac2\pi\int_{\mathbb R}\frac{u^2 v(u)}{u^2+s^2}\,du,\qquad
 \langle W^2\rangle=\frac8\pi\int_{\mathbb R}u^2 v(u)\,du\le1100 q .     \tag{P2}
\]
For the second, \(2s b_s\to W\) uniformly, by integrating the first-order equation with kernel \(2s e^{-2s x}\) on \(x>0\), an approximate identity. Use dominated convergence and \(v_i\le100\ell_i\) from §3.3, since on each \(I_i\) we have \(u^2\le i q,\ |I_i|\le\ell_i\) and \(Nq<2\).

### A frequency window

We use the first identity in (P2) also at complex \(s\) with \(a=\operatorname{Re}s>\sqrt{\|W\|_\infty}\), where \(b_s\) can be defined as follows. On periodic functions put \(R_s=(\partial_x+2s)^{-1}\), given by convolution with \(\mathbf1_{x>0}e^{-2s x}\) on the periodic extension. Its sup norm and mean-square operator norms are at most \(1/(2a)\). Iterate
\(b\mapsto R_s(W-b^2)\)
starting at 0. It preserves the ball of radius \(\|W\|_\infty/a\) in sup norm and has Lipschitz constant at most \(\|W\|_\infty/a^2<1\) there. The limit is analytic in \(s\) by locally uniform convergence, and agrees with the real \(b_s\) above by its bound and uniqueness. Thus
\[
 \langle b_s^2\rangle=\frac8\pi\int_{\mathbb R}
                             \frac{u^2 v(u)}{4u^2+4s^2}\,du
\]
by analytic continuation. The square is bilinear here. With \(\|\cdot\|_2\) denoting root mean square,
\(\|b_s\|_2\le\|W\|_2/a\), by the fixed point equation and the sup bound. Also \(\|b_s-R_sW\|_2\le\|b_s\|_\infty\|b_s\|_2/(2a)\). Consequently
\[
 \left|\sum_g\frac{|\widehat W(g)|^2}{g^2+4s^2}
           -\frac8\pi\int_{\mathbb R}\frac{u^2 v(u)}{4u^2+4s^2}\,du\right|
  \le \frac{\|W\|_\infty\langle W^2\rangle}{a^4}.                      \tag{P2a}
\]
The sum is \(\langle(R_s W)^2\rangle\) by pairing opposite frequencies of the real potential \(W\).

Take \(\epsilon=2\cdot10^{-4}\), \(s=\tfrac12\sqrt{-z-\mathrm i h}\) for \(1/4\le z\le9/16\), with positive real part, where \(h=j\epsilon,\ j=1,2,3,4\). Then \(a>6\cdot10^{-5}\) by the square-root formula. We have \(\|W\|_\infty<6\cdot10^{-30}\) by (3), \(q<2e^{-B}\) and \(B\ge65\log10\), so (P2a) holds with right side \(<6\cdot10^{-10}q\). Take imaginary parts and integrate in \(dz/\pi\), combining the four formulas with coefficients \((c_1,c_2,c_3,c_4)=(14,-14,6,-1)/5\). This replaces the two resolvents by the window function at \(g^2\) and \(4u^2\), respectively, where
\[
 P_{\rm win}(v_0)=\frac1\pi\int_{1/4}^{9/16}
    \frac{1008\epsilon^7\,dz}{\prod_{j=1}^4((v_0-z)^2+j^2\epsilon^2)}.
\]
Indeed the integrand is the sum of \(c_j j\epsilon/((v_0-z)^2+j^2\epsilon^2)\) by partial fractions. It is positive and integrates to \(\pi\) over the line. Thus the window is between 0 and 1. It is at least \(1/2\) on \([.32,.48]\) by keeping \(|v_0-z|\le\epsilon\), giving \(2\sum_j c_j\arctan(1/j)/\pi> .7\) (use the alternating series for \(j\ge2\)). It is at most \(3\cdot10^{-15}\) outside \([.16,.64]\) by the distance bound \(.07\).

To bound the integral from below use all intervals \(I_i\) with \(.09\le i q\le .11\). Throughout them \(.08\le u^2\le .12\). In the part where \(a_i+.04q\le u^2\le a_i+.10q\),
\[
 v(u)=\tfrac12\int_{a_i}^{u^2}(c_i-y)H_i(y)\,dy
                  \ \ge 10^{-4}\ell_i,\qquad \ell_i=\sqrt{q/i}.
\]
Indeed use just the first \(.04q\) in this integral. There \(c_i-y\ge .159q\) by (14), and \(H_i(y)\ge .034/(q\sqrt{iq})\) since \(h_i\ge .012/\sqrt{iq}\) by (13),(14),(19). This part of \(I_i\) has length at least \(.03\ell_i\). There are at least \(.019/q\) such indices. Including their negative reflections, this puts mass at least \(8\cdot10^{-8} q\) of \(u^2v(u)\,du\) where the window is at least \(1/2\), using \(\ell_i^2\ge q^2/.11\).

It follows that
\[
 \sum_{.4\le |g|\le .8}|\widehat W(g)|^2
 \ \ge\ \frac8\pi\cdot\frac12\cdot8\cdot10^{-8}q
             -7\cdot .1\cdot6\cdot10^{-10}q-3\cdot10^{-15}\cdot1100q
 \ >\ 8\cdot10^{-8}q .
\]
The two subtractions use the coefficient absolute sum 7, the length of the window divided by \(\pi\) and Parseval on the discarded frequencies. Finally \(\|w_0^2\|_\infty\le10^{-19}\sqrt q\) here by (3). Apply Parseval to \(w_0'=W-w_0^2\), the triangle inequality in square norm and symmetry of the Fourier power to prove (P1).


## 2. Two amplitudes at the same pair of momenta

For \(g\) in (P1) let
\[
 c_g=\sqrt{1-g^2/4},\qquad
 p=(-g/2,c_g,0),\quad p'=(g/2,c_g,0),\quad
 u=(c_g,g/2,0),\quad u'=(c_g,-g/2,0),\quad e=(0,0,1).
\]
These momenta belong to one fiber since \(p'-p=g{\bf e}_1\), and \(e,u\) and \(e,u'\) are orthonormal transverse bases. Both have free squared frequency 1. Denote by \(A_g\) a \(3\times3\) interaction from \(p\) to \(p'\). Let its two amplitudes be \(e^{\mathsf T} A_g e\) and \({u'}^{\mathsf T} A_g u\). For a collection take the norm equal to the square root of the sum over \(g\) of the squared maximum of the two absolute amplitudes. For multiplication by \(U(x)\) the matrix is \(\widehat U(g{\bf e}_1)\). The terms \(A+A^*\) in (36) give zero amplitudes, as does any change \(T R+R^* T\) on these free waves.

For the linear \(V\) in (36) the two amplitudes are
\((b,-b)\) with \(b=\widehat{w_0'}(g)\), since \(\widehat V(g{\bf e}_1)=b(I-2{\bf e}_1{\bf e}_1^{\mathsf T})\). Any scalar multiplier gives a pair \((d,(1-g^2/2)d)\). For any complex \(d\) the maximum modulus of the two errors is at least \(|b|\). With \(t=1-g^2/2>0\), take \(t\) times the first error minus the second, obtaining \((1+t)b\). By (P1), the distance in the stated norm from the grid amplitudes to **any** scalar multiplier is at least \(10^{-4}\sqrt q\).

A matrix multiplier \(U=m I+R\) changes the scalar amplitudes by norm at most \(\langle\|R\|_{\rm F}^2\rangle^{1/2}\), by Parseval using Frobenius norms. Hence to match \(V\) within \(10^{-5}\sqrt q\), one needs
\[
                     \|R\|_{L^\infty({\rm op})}\ge 10^{-5}\sqrt q . \tag{P3}
\]
This condition is relevant to the actual step (46). There \(I-\mathcal E=V+M_0+F_{\rm fast}\), where the fast amplitudes give zero here by the support calculation, and \(M_0\) contributes at most \(\sqrt3\cdot101\alpha^2<10^{-5}\sqrt q\) for (31). A pointwise tensor realization with \(\|R\|_\infty\le C\delta^2\) meeting the same tolerance would require \(q\le10^{10}C^2\delta^4\).

## 3. A variant with a smooth intermediate inverse

Allow a scalar periodic multiplier \(b(x)\), \(\|b\|_\infty\le\delta\), and add the returns
\[
         b\,G_g(I-bG_g)^{-1}b.
\]
Here the reciprocal indices are measured relative to the input momentum \(p(g)\), so the input mode has index zero. Assume \(G_g\) is a continuously differentiable family of operators on the sequence space of vector Fourier coefficients, for real \(0\le g\le1\). Suppose \(\|G_g\|,\|\partial_g G_g\|\le K\) and \(K\delta\le1/2\). For instance a free inverse cut off smoothly outside a fixed neighborhood of its unit-sphere singularity has such bounds as a multiplier at \(p(g)+\xi\) with reciprocal index \(\xi\).

The amplitudes of all these extra terms together have norm at most \(20K\delta^2\). Indeed let \(D(g)\) be the entire output column on the three constant vector inputs to the return, keeping all output indices. The square-sum norm over indices with Frobenius matrix norm is at most \(2\sqrt3 K\delta^2\) by the geometric series and Parseval. Its derivative has norm at most \(4\sqrt3 K\delta^2\) by differentiating the inverse, since the derivative of \(G_g(I-bG_g)^{-1}\) is \((I-G_g b)^{-1}G'_g(I-bG_g)^{-1}\). For a single row block \(D_\xi(g)\), its supremum in Frobenius norm is bounded by its \(L^2([0,1])\) norm plus that of its derivative, by integrating from a point at or below the root mean square. Sum these estimates in square norm before selecting the individual indices \(g{\bf e}_1\). This proves the bound.

In this variant the tolerance \(10^{-5}\sqrt q\) therefore implies \(q\le10^{11}K^2\delta^4\). The hypotheses matter. In particular this result does not exclude designs using singular near-resonant intermediate propagation, or designs producing a gap without these reflection amplitudes.

**Numerical.** `scripts/test_polarization.py` tests the orbit trace identities, the Riccati resolvent comparison, the oblique amplitude inequality and the return estimate. The two trace errors on three small periodic trajectories were below \(10^{-12}\). The corresponding output is `output/test_polarization.txt`. These computations do not enter the proof. `scripts/test_window.py` also tests (P2a), an earlier two-pole window and the smallness arithmetic for it. Its output is `output/test_window.txt`.

 The strengthened four-pole window and its estimates are checked in `scripts/test_budget65.py`.

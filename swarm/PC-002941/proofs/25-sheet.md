# 25. Spatial attenuation of the coherent Green function

**Proved.** This and [Sections 26](26-exterior.md) and [27](27-boundary.md) give a spatial version of the bulk results. We use a planar source in the infinite medium with **no cutoff on its normal momentum**. The result at real energies allows a smooth frequency window shrinking even relative to the linewidth. It gives exponential attenuation in a scaling limit with an explicit coefficient. It leaves open an infinite-distance exponent at a single fixed real frequency in these fully nonperiodic examples.

## 25.1 Statement

Use either scalar law from Section 16 or either vector law from Section 19. Set
$$
 \begin{array}{c|ccc}
 &t&\Gamma&c\\\hline
 \text{scalar}&\kappa^4&\kappa^{d+6}&c_*\\
 \text{Maxwell}&\kappa^2&\kappa^{d+2}&c_{\rm M}
 \end{array}
 \qquad
 U_0=\kappa^2/\Gamma,\qquad \mathscr L=1+|\log\kappa|.
$$
Here $U_0$ is a scale local to Sections 25–27. In both cases $\Gamma=t^2\kappa^{d-2}$. Use the corresponding $m^2$ in (16.1) or Section 19.1. Fix the unit normal $n$. Use any transverse mode $e_j$ and its center $E_{*,j}$ for incoming $\kappa n$, with $e_j=1$ and $E_{*,j}=E_*$ in the scalar case. Let $T=T(n)$ denote transverse projection or scalar identity. For $y>0$ and $\operatorname{Im}z>0$ put
$$
  \mathcal P(y,z)=
    \int_{\mathbb R} e^{ipy}\,T G_{pn}(z)T\,\frac{dp}{2\pi},\qquad
  \mathcal A_\kappa(u,\zeta)=
    2\kappa e^{-i\kappa y}\mathcal P(y,E_{*,j}+\Gamma\zeta),\qquad
                 y=\frac{2\kappa}{\Gamma}u .
 \tag{25.1}
$$
The center in $\mathcal A_\kappa$ is kept fixed for the chosen $j$ in the whole momentum integral. Equation (25.1) is the coherent response between parallel planes, in the forcing convention $[A(-i\nabla)-z w]F=\text{source}$ of (8.3). In fact the averaged resolvent is translation invariant, with multiplier $G_q$ by (8.2)–(8.5) and superposition. More explicitly, integrate the constant-input stationary resolvent solutions with smooth compact Fourier amplitudes, splitting into bounded momentum cubes. Formula (8.5) gives the physical solution in mean square on each such input, by uniqueness in the physical space and the lifted equation. For other momentum cubes use the translated Fourier cube in Parseval, which changes no norm. Include the uniform random origin when taking the expectation. This gives the stated multiplier. One can restrict to waves in direction $n$ by superposition of individual plane sources or by approximating the transverse momentum delta, since $G_q(z)$ is continuous for $\operatorname{Im}z>0$. For this continuity, the free resolvent at negative constant energy is norm continuous under shifts, from its smooth bounded symbol with bounded derivatives. This includes the longitudinal part, using the smooth full inverse at momentum zero. A resolvent identity for bounded material multiplication and the uniform upper half-plane inverse bound give the assertion. The sheet has constant normal Fourier amplitude. On transverse inputs its integral is absolutely convergent at infinity at fixed such $z$, as verified below. It can thus be obtained by removing a smooth momentum cutoff. These definitions contain no material boundaries or randomness in the source.

For any smooth real $\varphi$ supported in $(-1,1)$ with integral one put
$$
     \omega=\mathscr L^{-1/4},\qquad
     \varphi_\omega(x)=\omega^{-1}\varphi(x/\omega).
$$
Writing $+i0$ for the distributional boundary in the scaled energy variable, the result is
$$
 \boxed{\displaystyle
     \int \varphi_\omega(x)\,\mathcal A_\kappa(u,x+i0)e_j\,dx
                          = i e^{-cu} e_j+o(1) .}
 \tag{25.2}
$$
Convergence is uniform on compact subintervals of $0<u<\infty$. The same limit holds at the single complex argument $\zeta=i\mathscr L^{-1/2}$. More generally on upper half-plane compacts the corresponding answer is $i\exp(i m^2\zeta u-cu)e_j$. In (25.2) one first takes the infinite-medium response and the outgoing boundary at each $\kappa$. The measured amplitude decays on distances of order $2\kappa/\Gamma$ with spatial attenuation coefficient
$$
                \boxed{\displaystyle
        \frac{c\Gamma}{2\kappa}=
      \begin{cases}
                (c_*/2)\kappa^{d+5},\\
                (c_{\rm M}/2)\kappa^{d+1}
      \end{cases}}
 \tag{25.3}
$$
in this precise sense. For instance between two fixed positive scaled distances separated by $\log(3)/c$, the ratio of measured moduli is below $1/2$ for every sufficiently small $\kappa$, and the negative logarithm of that ratio divided by the physical distance difference is asymptotic to (25.3). This concerns attenuation of the **ensemble mean**. The real frequency resolution in $k=\sqrt E$ is of order $\omega\,\Gamma/\kappa$, so loss of coherence from integrating the different free phases disappears in (25.2).

## 25.2 Notation and quantitative estimates on the upper side

We start with $|\operatorname{Re}\zeta|\le1$, $h_0\le h=\operatorname{Im}\zeta\le 2h_0$ with $h_0$ sufficiently large as in Section 17, and put $z=E_{*,j}+\Gamma\zeta$, $\eta=h\Gamma$, $\delta=h/U_0$. Constants may depend on fixed $h_0$. All power error statements below use a positive exponent $\beta$ that can decrease at successive occurrences, absorbing fixed powers of $\mathscr L$. All are uniform on this rectangle, in the normal, and in the choice of the finitely many branches.

Use the multiplier notation of Section 16 for the scalar problem with $A_z(q)=|q|^2-m^2z$ and $B=\lambda z V$. For Maxwell use (19.6), $B=\lambda z I$. Write $L,L'$ for the two cutoff radii in scaled momentum, $2,3$ or $L,2L$ respectively, and $X=\chi((D+q)/\kappa)$ in the fiber with input $q$. All the multipliers on stationary fields use $D+q$ as argument. Define
$$
 R_H=(1-X^2)A_z^{-1},\qquad
 \mathcal K=B(\mathbf1-R_H B)^{-1},\qquad
 \mathcal U=X\mathcal K X,\qquad O=(A_z-\mathcal U)^{-1}.
$$
This uses the full exact high inverse in both cases. As in (16.6) and (19.7), $\|O\|\le C/\eta$ and $\|\mathcal K\|\le C\kappa^2$, including for arbitrary real input $q$. Indeed the low-high cancellations in Section 16 use **differences** between frequencies in low supports, independent of $q$. Also
$$
       \|\nabla_q\mathcal K\|\le C\kappa .
 \tag{25.4}
$$
The differentiated high inverse multiplier costs $C\kappa^{-3}$ and is multiplied on both sides by $\mathcal K$, by differentiation of the inverse. These bounds for $\mathcal K$ hold throughout a complex disk of radius a small fixed multiple of $\kappa^2$ about the real center, by (16.6) or (19.6). For $|q|\le L'\kappa$ the matrix $\mu(q,z)$ used earlier satisfies
$$
           \mu(q,z)=\chi(q/\kappa)^2 P_0\mathcal K P_0
                   +O(\kappa^{10})
$$
in the scalar case and the error is zero for Maxwell. This follows by applying the two cutoffs to the mean as in (16.8), (19.9). Let $r(q)$ be (17.1)'s corrected resolvent or (23.5), formed with the original fixed cutoff scale $\kappa$. We use the following facts.

1. On $|q|\le L\kappa$, the scaled correction $\Sigma(q)/\Gamma$ differs by $O(\kappa^\beta)$ from $(b+i c)\mathbf1$, for the corresponding $b=b_*$ or $b_{\rm M}$. On the full support it is uniformly bounded.
2. For all $|q|\le L'\kappa$,
$$
           P_0 O P_0=(\mathbf1+O(\kappa^\beta))r(q),\qquad
           \|O P_0\|\le C\mathscr L^C\|r(q)\|.
 \tag{25.5}
$$
In this formula $O$ in the left members denotes the operator, while inside the parenthesis on the right the $O(\kappa^\beta)$ is an error matrix of the indicated order. The corresponding solution norm bound holds for the adjoint operator too.
3. On every ray $0\le p\le L'\kappa$, $q=pn$,
$$
   \sup\|r\|\le C/\Gamma,\qquad
   2\kappa\int\|r(pn)\|\,dp\le C\mathscr L,\qquad
   2\kappa\Gamma\int\|r(pn)\|^2\,dp\le C .
 \tag{25.6}
$$

Here are details on the rates and uniformity. For assertion 1 in the scalar case test the map (17.2) at its limiting fixed point $\chi^2(b_*+ic_*)$. The convergence (16.9) on this rectangle has power error in each fixed derivative. The two-insertion word has a fixed high cutoff and bounded moments of every order, so replacing its phases at scaled momenta by one costs $O(\kappa)$ in the cumulant estimate (use also the $R_*$ bound there for the lattice phase). The change of its high kernel and prefactor costs $O(\kappa^2)$ by the same proof. The longer words have that extra power by Section 16.3. In the annular radial change of variables in Section 17.1 the real part is a $C^2$ perturbation of size $O(\kappa^2)$ of $|v|^2-1$. The imaginary factor replacement there costs $O(\delta|\log\delta|)$, and the limit after subtracting the numerator at the root has that same error for a uniformly smooth numerator, by integrating $C\delta/(|s|+\delta)$. Use a fixed smooth cutoff in the new variable. Off the annulus all errors also have positive power. The contraction then gives assertion 1. For Maxwell (22.2) already has a power error. In (22.10) the $L^1$ convergence of the logarithm has power error as well. On $|s|\le\kappa^{1/4}$ the two logarithms have integrals of absolute values bounded by $C\kappa^{1/4}\mathscr L$ using the slope bounds or the cutoff $\delta'$. Outside, their difference is bounded by $C\sqrt\kappa/|s|$ by the eigenvalue estimate. All other errors in Section 22.2 have a power, so the test at $S_\infty$ in (23.4) does as well.

For assertion 2 repeat (17.4)–(17.6) or Section 23.2 with the two exterior momenta now $q$. Exterior cutoff factors have modulus at most one, the counterterm is exactly the same function of momentum, and the estimates on the path integrals are uniform in the end currents. Hence (17.5) applies unchanged. With $v_0$ the identity on constants, the sum $V_N=\sum_{i=0}^N v_i$ has norm at most $C\mathscr L^C$, and $P_0 V_N=\mathbf1+O(\kappa^\beta)$. Taking the multiple of $|\log\kappa|$ in $N$ sufficiently large, the two last terms have norm smaller than any prescribed fixed power of $\kappa$. The residual of $V_N r(q)$ before the right multiplication by $r(q)$ is then bounded by
$$
             O(\kappa^M)+O(\kappa^{10}\mathscr L^C)
$$
for $M$ as large as needed, with the second term only in the scalar problem from (16.6). Precisely, $(A_z-\mathcal U)V_N r(q)=\mathbf1+\mathrm{residual}\cdot r(q)$ on the constant input. Multiplication from the left by $O$ keeps the residual before $r(q)$ of positive power size, since $\kappa^{10}/\Gamma\le\kappa$ in the scalar case. This proves (25.5). Adjoint bounds use the conjugate parameter and adjoint counterterm, by the same proof. Assertion 3 is just the radial inverse estimates of Sections 17.1 and 22.2, rescaled.

## 25.3 The two rays near the wavenumber of the wave

For $0\le p\le L\kappa$, $G_{pn}=P_0 O P_0$ by (16.5) or (19.7). The same is true at $-pn$. In fact $G_{-pn}=G_{pn}$ for the scalar equation, since complex conjugation exchanges $q,z$ with $-q,\bar z$, and adjoint symmetry removes the conjugation of the parameter. For the vector law the inversion symmetry of Section 19.1 implies the same identity: spatial inversion sends momentum to its negative and acts by $-\mathbf1$ on both constant vector factors. Thus the two contributions differ only in the Fourier phases.

Change variables on the positive ray:
$$
          \ell=\frac{2\kappa(p-\kappa)}{\Gamma},\qquad
          D_*(\ell)=\ell\left(1+\frac{\ell}{4U_0}\right)
                            =\frac{p^2-\kappa^2}{\Gamma}.
$$
In this whole range we have
$$
 \int_{-2U_0}^{2(L-1)U_0}
     \left\|\Gamma G_{pn}(z)e_j-
        \frac{e_j}{D_*(\ell)-m^2\zeta-i c}\right\|\,d\ell
                            \le C\kappa^\beta .
 \tag{25.7}
$$
By (25.5)–(25.6) we can work with $r$. At $(\kappa n,E_{0,j})$ take the reference unit kernel vector $a_j$ of Section 19.4, or the scalar 1. For all $0\le p\le L\kappa$ the matrix $\Gamma^{-1}r(pn)^{-1}$ applied to $a_j$ differs from
$(D_*(\ell)-m^2\zeta-ic)a_j$ by at most $C\kappa^\beta(1+|\ell|)$. To verify this, first change the parameter at fixed momentum $\kappa n$ as in (17.3) or (23.7), with the rate of assertion 1. The term $-\Sigma(pn)/\Gamma$ has the same constant leading value throughout. For the change in momentum the free term is $D_*(\ell)T$, with $T a_j=a_j+O(\sqrt\kappa)$. For the mean the scaled first derivative of $\mu(\kappa v,z)/\kappa^2$ on $|v|\le L$ is $O(\kappa^2)$ or $O(\sqrt\kappa)$ by (16.7) or (19.10), since $D_\rho(v)=\mathbf1$ in that inner ball. After division by $\Gamma$ the error is at most $C\sqrt\kappa\,|\ell|$.

On this range $|D_*(\ell)-m^2\zeta-i c|\ge c'(1+|\ell|)$ with $c'>0$. Multiply the error estimate by $\Gamma r(pn)$ and divide by that scalar denominator. Replacing $a_j$ by $e_j$ now costs $O(\sqrt\kappa)$ times the two corresponding inverse bounds. The integrals of $\Gamma\|r(pn)\|$ and $1/(1+|\ell|)$ are $O(\mathscr L)$, proving (25.7) after decreasing $\beta$.

In the Fourier integral of the rational term in (25.7), replace $D_*(\ell)$ by $\ell$ on $|\ell|\le\sqrt{U_0}$. This costs $O(U_0^{-1/2})$ by the denominator lower bounds. The tails of both integrals with phases $e^{\pm i\ell u}$ are $O(U_0^{-1/2})$ by one integration by parts, since $|D_*'|$ is bounded here and $u$ stays away from zero. Extend the linear-denominator integral to the full line. Its Fourier transform at positive $u$ is
$$
   \int_{\mathbb R}\frac{e^{i\ell u}}{\ell-m^2\zeta-i c}
                         \,\frac{d\ell}{2\pi}
                 =i e^{i m^2\zeta u-cu},
 \tag{25.8}
$$
and at negative $u$ it is zero, by closing in the corresponding half-plane. For example on the closing semicircle the integral tends to zero by the bound on the denominator and dominated convergence in the angle. Thus in (25.1) the two rays give just (25.8) times $e_j$ with $O(\kappa^\beta)$ error. The factor $e^{-2i\kappa y}$ from the opposite ray has modulus one.

We also need a comparison with **no** Fourier phases on the imaginary parts. On $|p|\le L'\kappa$ the matrix $r(pn)^{-1}$ has imaginary part of norm $O(\Gamma)$ by the analytic bounds for the mean, the real-axis symmetry, and bounded $\Sigma/\Gamma$. Hence $\|\operatorname{Im}r(pn)\|\le C\Gamma\|r(pn)\|^2$ by the inverse identity. Equations (25.5)–(25.6) imply
$$
           2\kappa\int_{|p|\le L\kappa}\|\operatorname{Im}G_{pn}(z)\|\,dp
                                \le C .
 \tag{25.9}
$$
This uses the full matrix at the single center $E_{*,j}$ even if the other branch has a different center.

**Numerical.** [The spatial checks](../data/check_spatial.txt) test the two Fourier signs in (25.8) and the quadratic-to-linear replacement on the physical ray.

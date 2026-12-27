# 49. Resolving nearby or separated anisotropic modes

**Proved.** Here we complete (47.1). We give the group limits explicitly because a polarization with two distinct propagation speeds need not have a single demodulation frequency.

## 49.1 The full resolvent and the real centers

For the parameters of Section 48, (23.8) holds with $S$ from (23.4) approximated by $S_{\operatorname{Re}\rho}$ in (48.2). To see this, the proof of Section 23.2 through (23.8) uses the following inputs.

* The exact high elimination and the bounds on the inverses and on $\mu,W$ in the centered expansion hold by Section 47.1.
* The cumulant and pair bounds, and the absolute convergence arguments for each fixed graph order, hold by Sections 47.2–47.3. In case 2 all output and input blocks refer to fixed unit cubes and the endpoints are included in the same way. The pair replacement is still (23.4).
* The estimates on $b$ and $v$ have the same powers as in Section 23.2, except that the exponent $1/64$ in the four-edge bound can be replaced by a smaller positive number by (48.4). The counting proof (18.3)–(18.7) requires only some fixed power per selected leaf. All the costs from blocks of size $\ge3$ still have the bound from (21.1) and are absorbed by $v^{1/2}\kappa^{-15\varepsilon}$ per unit of excess as in Section 23.2.

Thus the same summation and residual estimates give (23.8) uniformly for $\operatorname{Re}\rho$ in the stated interval and $h_0<h<2h_0$ fixed sufficiently large. In particular the wave number $\kappa n$ and the energy can be varied within these estimates.

At the incident momentum define
$$
    D_\kappa(\rho)=H^{-1/2}
          \left(T(n)-\rho(\mathbf1+C^\kappa_n)\right)H^{-1/2},
      \qquad D_\kappa(\rho)=
                 H^{-1/2}T(n)H^{-1/2}-\rho\mathbf1+O(\sqrt\kappa)
                                                               \tag{49.1}
$$
with the dependence of $C^\kappa_n$ on $\rho$ as in (19.8). The error includes the first derivative in $\rho$ in a complex neighborhood by (19.10). Choose $\|H-\mathbf1\|$ small enough that the $d-1$ positive eigenvalues of the first term on the right are in $(0.95,1.05)$, the last being zero. For real $\rho$ the matrix is Hermitian. As in Section 19.4, the $d-1$ decreasing branches have roots $\rho_{i\kappa}$ near those positive values, counted with multiplicity. Choose unit kernel vectors $v_{i\kappa}$ orthonormal at coincident roots. The difference quotient argument there gives pairwise inner products $O(\sqrt\kappa)$ for different roots. Include one extra column $v_{0\kappa}=H^{1/2}n/\|H^{1/2}n\|$, orthogonal up to $O(\sqrt\kappa)$ to those vectors by (49.1). Set $\rho_{0\kappa}=0$ only for use in the following factorization. With $V_\kappa$ the square matrix of these columns, for $\operatorname{Re}\rho$ near a positive root and small imaginary part,
$$
       D_\kappa(\rho) V_\kappa
             =(V_\kappa+O(\sqrt\kappa))\,
                   \operatorname{diag}_i(\rho_{i\kappa}-\rho).
                                                               \tag{49.2}
$$
For a positive root column integrate the derivative from that root. For the extra column use (49.1) and $|\rho|$ bounded below. The error is thus **relative to the distance from each individual root**, without dividing by a branch spacing.

## 49.2 Limits along arbitrary sequences

Along any sequence $\kappa\downarrow0$ and directions $n$, pass to a subsequence on which the directions, columns, positive roots and each
$(\rho_{i\kappa}-\rho_{j\kappa})/\kappa^d$
converge, using the extended line for the last limits. Group positive roots by finite scaled differences. In one such group let $j$ represent the group, $\rho_b>0$ be its common limiting root and $v_i$ the limiting columns in it. Write
$$
   l_i=\lim\frac{\rho_{i\kappa}-\rho_{j\kappa}}{\kappa^d},
   \quad E_{j\kappa}=\kappa^2\rho_{j\kappa},\qquad
   e_i=\frac{T(n_b)H^{-1/2} v_i}{\sqrt{\rho_b}},
$$
where $n_b$ is the limiting unit direction. Over all groups the $e_i$ form an orthonormal transverse basis at $n_b$. This follows by pairing (49.1) in the limit between the orthonormal limiting $v_i$'s. Use transverse inputs at $n$ tending to these vectors, for example by transverse projection followed by orthonormalization. Write $U_b$ for the rectangular matrix of $e_i$ in our group and $V_b$ for the corresponding $v_i$. Set
$$
      B_b=\operatorname{diag}(l_i)-
                 V_b^* H^{-1/2}S_{\rho_b}^0 H^{-1/2}V_b .
$$
It has strictly negative definite imaginary part by (48.3).

Then for $z=E_{j\kappa}+\Gamma\zeta$, $\operatorname{Im}\zeta>0$,
$$
       \Gamma T(n)G_{\kappa n}(z) T(n)
                 \longrightarrow
                 \rho_b U_b (B_b-\zeta\mathbf1)^{-1}U_b^* .
                                                               \tag{49.3}
$$
First take $\zeta$ in the open rectangle used for (23.8). For the approximating multiplier, scale its inverse denominator by $1/\Gamma$ and conjugate by $H^{-1/2}$ on both sides. The result is
$$
           \kappa^{-d} D_\kappa(\rho)
               -H^{-1/2} S_{\rho_b}^0 H^{-1/2}+o(1)
$$
by (48.2) and continuity, since $\rho=z/\kappa^2$. Multiply on the right by $V_\kappa$ and on the left by the inverse of the first factor on the right of (49.2). These matrices tend to a unitary and its adjoint. The resulting diagonal term tends to $\operatorname{diag}(l_i)-\zeta$ in the group, while the moduli of all other diagonal entries go to infinity, and the remaining perturbation is bounded and convergent. Block elimination of the exterior indices gives the inverse limit in the group alone. Undoing the two changes, the $H^{-1/2}$ factors and the transverse projections gives exactly (49.3). Apply (23.8). Analytic continuation of the convergence to all fixed upper $\zeta$ follows by the locally uniform bound $C/\operatorname{Im}\zeta$ for the scaled propagator as in Section 18.4.

## 49.3 Coherent amplitudes

Let $U_{b,\kappa}$ be the chosen varying transverse basis columns of the group. At $s=2\kappa T/\Gamma$ we obtain, for $T\ge0$,
$$
            e^{is\sqrt{E_{j\kappa}}}\mathcal A_{\kappa n}(s)
                                     U_{b,\kappa}
                 \longrightarrow U_b\exp(-i T B_b/\sqrt{\rho_b}).
                                                               \tag{49.4}
$$
For $T<0$ replace the small exponential by the adjoint at $-T$. Indeed (23.9) converts the propagator measure of (49.3) into the signal measure with a factor $\kappa^2/E\to1/\rho_b$ on compact scaled intervals. In this frame the limiting group density has (44.7)'s form with $C=-\operatorname{Im}B_b$, and has unit group mass by the same contour proof. Positivity gives tightness on those input columns and convergence for the other rows as in Section 23.3. The rescaled phase on compact sets of $x=(E-E_{j\kappa})/\Gamma$ now has limit $T x/\sqrt{\rho_b}$. This proves (49.4) uniformly on bounded time sets. Thus each subsequence has a description by attenuating finite matrices on mutually orthogonal output subspaces, with possibly very different scalar phases.

One can use in (47.1)
$$
 c=\min_{0.9\le\rho\le1.1}
       \frac{\lambda_{\min}\big(
               H^{-1/2}\operatorname{Im} S_\rho^0 H^{-1/2}\big)}
                  {\sqrt\rho}>0 .                            \tag{49.5}
$$
Apply the norm bound of Section 44.3 and orthogonality of the limiting output subspaces to (49.4). The estimate holds uniformly before taking subsequences by the arbitrary-sequence argument, since failure would persist along a subsequence. The same reasoning gives a lower bound $e^{-C|T|}-o(1)$ on the smallest amplitude singular value, with the maximum and largest eigenvalue in (49.5). Indeed the derivative of the squared norm along each limiting exponential is bounded below by $-2C$ times that squared norm. This proves the claimed order of attenuation.

**Numerical.** The [two-mode checks](../data/check_anisotropy.txt) test the normalizations of the two frames and the exponential inequality, including a small splitting. As in Sections 16–23 the infinite-medium estimates above rely on a graph sum and analytic bounds. No linewidth has been fitted from finite bulk transport.

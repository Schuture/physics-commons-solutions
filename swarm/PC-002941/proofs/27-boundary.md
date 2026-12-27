# 27. Shrinking the energy window in the plane response

**Proved.** We finish (25.2). The following step is needed because the estimates of the compensated expansion were obtained away from the real axis. It also indicates how much of the real axis has been tested.

Let $\zeta_0=3i h_0/2$ and fix a compact positive range of scaled distances $u$. Sections 25–26 give
$$
 \begin{split}
   \left\| \mathcal A_\kappa(u,\zeta)e_j
                      -i e^{i m^2\zeta u-cu}e_j\right\|
         &\le C\kappa^\beta,\quad
              |\operatorname{Re}\zeta|\le1,\quad h_0\le\operatorname{Im}\zeta\le2h_0,\\
   2\kappa\int_{\mathbb R}\|T\operatorname{Im}G_{pn}
              (E_{*,j}+\Gamma\zeta_0)T\|\,dp&\le C .
 \end{split}
 \tag{27.1}
$$
We keep the **same** weight frequency $\zeta_0$ in the second bound for the entire transverse matrix. The integral is a bound on positive spectral weights.

For any $\zeta$ with imaginary part $h>0$ and any real $x$,
$$
 \left|\frac1{x-\zeta}-\frac1{x-\zeta_0}\right|
    \le \frac{|\zeta-\zeta_0|}{\operatorname{Im}\zeta_0}
        \left(1+\frac{|\zeta-\zeta_0|}{h}\right)
                     \operatorname{Im}\frac1{x-\zeta_0}.
 \tag{27.2}
$$
This follows from $|x-\zeta_0|\le |x-\zeta|+|\zeta-\zeta_0|$. Each $T G_{pn}T$ has a positive matrix spectral measure in the convention $(E-z)^{-1}$ by Section 8.2. Changing to $x=(E-E_{*,j})/\Gamma$ and applying (27.2) controls the norm of its difference by the right side with the corresponding imaginary part norm. For cross entries use spectral Cauchy–Schwarz with the positive weight in (27.2). This argument uses no assumption on smoothness of the spectral density. By (27.1), subtraction at $\zeta_0$ gives
$$
   \|\mathcal A_\kappa(u,\zeta)e_j\|
              \le C\big(1+|\zeta|+(1+|\zeta|)^2/h\big).
 \tag{27.3}
$$
The integral is analytic on the upper half-plane by the same estimates on compacts, or the high-momentum bound in Section 26.1. The local upper half-plane bounds and the open-set convergence in (27.1) give convergence to the stated limit function there. Indeed the analytic error functions form an equicontinuous bounded family on compacts by the Cauchy formula, and every locally uniformly converging subsequence has zero limit by uniqueness of analytic continuation. This also proves uniformity on the specified $u$ sets and in $n$, by taking arbitrary sequences of these parameters.

### An explicit height tending to zero

Denote a scalar entry of the error in (27.1) by $F$. Put $h_c=\mathscr L^{-1/2}$, $\mathscr L=1+|\log\kappa|$, and use the rectangle $|x|\le 0.8$, $h_c/2\le h\le h_1=3h_0/2$ in coordinates $\zeta=x+ih$. On its top $|F|\le C\kappa^\beta$ and everywhere on it $|F|\le C'/h_c$. A harmonic function vanishing on the sides and bottom and between zero and one on the top is
$$
        b(x,h)=\cos(\pi x/1.6)\,
            \frac{\sinh(\pi(h-h_c/2)/1.6)}
                 {\sinh(\pi(h_1-h_c/2)/1.6)}.
$$
On $|x|\le1/2$, $h_c\le h\le h_1$ it is at least a fixed positive multiple of $h_c$. The maximum modulus bound on the rectangle gives
$$
 |F(x+ih)|\le (C'/h_c) \left(C\kappa^\beta h_c/C'\right)^{b(x,h)}
             \le C''\mathscr L^{1/2} e^{-c'\sqrt{\mathscr L}}
 \tag{27.4}
$$
there. For example multiply $F$ by the exponential whose log modulus is the negative of the harmonic interpolant of the two log bounds given by $b$. This proves the assertion at $\zeta=i h_c$ since the limit function there tends to its real-axis value.

### Boundary values

For each fixed $\kappa$ the outgoing distribution exists against smooth compactly supported tests in $x$ by (27.3) and (10.6). To check, apply (10.6) first to the function shifted upwards by $i\epsilon$ and let $\epsilon\downarrow0$, dominating the extension integral using $C/h$. For real-axis tests at fixed positive frequencies these are ordinary outgoing boundary values in energy, by the scaling in (25.1).

Apply the same formula to the error with test $\varphi_\omega$, extension order $M=4$, and a smooth height cutoff supported below $h_1$, equal to one near zero. The $x$ support lies in $[-1/2,1/2]$ for small $\kappa$. On $0<h<h_c$ the $L^1(dx)$ norm of the $\partial_{\bar\zeta}$ derivative of the extension is bounded by $C_\varphi h^M\omega^{-M-1}$, by direct differentiation. With (27.3) the contribution is at most
$$
                   C_\varphi h_c^M\omega^{-M-1}
                                      =C_\varphi\mathscr L^{-3/4}.
$$
On $h_c\le h\le h_1$ the extension costs only a fixed power of $\mathscr L$ in $L^1$, so (27.4) tends to zero even with that cost. The limiting analytic function averaged against $\varphi_\omega$ tends uniformly to its value at zero on the stated $u$ sets. This proves (25.2).

In fact any $\omega=\mathscr L^{-q}$ with $0<q<1$ works, by using $h_c=\mathscr L^{-q'}$ with $q<q'<1$ and choosing $M$ so $M(q'-q)>q$. Then (27.4) has an exponential in $-\mathscr L^{1-q'}$ and the small-height error still vanishes. This argument does not bound boundary values at individual real energies.

**Numerical.** The [spatial checks](../data/check_spatial.txt) include (27.2) for finite matrix measures and the height barrier.

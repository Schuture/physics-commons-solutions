# 7I. Ballistic escape transverse to the stacking direction

**Proved.** In the examples of Sections 5 and 7F there is a stronger physical conclusion than absence of point spectrum. The following holds **for each sample**, in fact for every weight (7H.1). It involves transport in $\mathbb R^d$ parallel to the rows. This addresses dynamical confinement, including the possibility of a packet moving more slowly than every positive multiple of the elapsed time.

## I1. Statement

Use the physical scalar or Maxwell operator $H$ of Section 7H on its weighted space, or (7H.2) on the magnetic space. Write $x\in\mathbb R^{d-1}$ for transverse position, $y$ for the stacking coordinate, $U(t)=\exp(-it\sqrt H)$ for positive-frequency evolution, and $I_0=(0,E_0)$ for the interval in Section 7H. The following holds for every physical state $u$ with spectral support in $I_0$, meaning $u=\mathbf1_{I_0}(H)u$:
$$
 \boxed{\displaystyle
  \lim_{\delta\downarrow0}\ \limsup_{|t|\to\infty}
  \left\|\mathbf1_{\{|x|<\delta |t|\}\,\cup\,\{|x|>|t|/\delta\}}
                                       U(t)u\right\|=0.}       \tag{7I.1}
$$
For instance any nonzero such $u$ has $\liminf_{|t|\to\infty}\||x|U(t)u\|/|t|>0$ allowing infinite norms. All the $y$ coordinates are included when taking these norms. There is no restriction on how the wave moves, or fails to move, in $y$. The conclusion also holds with $\exp(-it H)$.

Here is a local bound underlying (7I.1). Write $P_j$ for restriction to $(j+[0,1)^{d-1})\times\mathbb R$ extended by zero. In transverse Bloch variables use a smooth multiplier $g(p)$ of compact support in $0<|p|<s_0$ of 7H, and take $\chi\in C_c^\infty(I_0)$. The supports are in compact subintervals of the ranges of $s,E$ of (7H.8). There exist $c,C>0$ such that for every $N$
$$
  \|P_j U(t) \chi(H) g(p) P_l\|
                  \le C_N(1+|t|+|j-l|)^{-N}                    \tag{7I.2}
$$
when $|j-l|\le c |t|$ or $|j-l|\ge C |t|$. For $t>0$, the first condition can even be replaced by
$$
   (j-l)\cdot p/|p|\le c t\quad\text{for all }p\in\operatorname{supp}g ,
$$
using the second condition for $|j-l|\ge C t$. Thus a packet selected in a small angular sector travels into the forward half-space. The constants can depend on the compact bands and cutoffs. No positive lower speed uniform down to zero transverse momentum is asserted. In particular a normally incident plane wave itself is outside the Hilbert space in (7I.1).

## I2. Uniform continuations

Work in the common cylinder spaces of 7H. Let $A(p,z)$ denote either form pencil there. Put $s=|p|$, $n=p/s$. We use slightly larger compact bands with the same restrictions. There are $a,v_0,\eta_0>0$ with
$$
 \left\|A((s-i v)n,E+i\eta-i a v)^{-1}\right\|_{H^{-1}\to H^1}
                         \le C/(\eta+v)                         \tag{7I.3}
$$
for $0\le v\le v_0$, $0\le\eta\le\eta_0$, $v+\eta>0$. Indeed start with (7H.8) and its limit as $\eta\downarrow0$ when $v>0$. The energy change $-i a v$ costs at most $C a v$ as an operator $H^1\to H^{-1}$. Choose $a$ small and use the inverse series. This is the continuation of the **upper** inverse. For the lower inverse at real $p$ use $E-i\eta-i a v$, with the same bound by the self-adjoint form estimate. We may always decrease $v_0,\eta_0$.

A second pair of bounds, for $e$ any unit transverse vector and $A_1$ a large fixed constant, is
$$
 \left\|A(p+i v e,E\pm i(\eta+A_1 v))^{-1}\right\|_{H^{-1}\to H^1}
                         \le C/(\eta+v).                        \tag{7I.4}
$$
Indeed at real $p$ and either height the inverse bound is $C/(\eta+A_1 v)$, by coercivity after the fixed energy shift and by taking the imaginary part as in 7H.1, keeping the heights small. The change of $p$ costs $C v$ in form norm. Choose $A_1$ first, then $v_0$ small. The inverses in these formulas are analytic locally along the deformations by the inverse series.

For the scalar equation take $\mathcal R=A^{-1}w$ as the resolvent of the weighted operator. Use $\mathcal R=A^{-1}$ for (7H.2). For the electric Maxwell equation use its isometric representation $H=BB^*$ in unweighted space from 7H.1. Multiplication by $w^{1/2}$ and its inverse preserve all cell restrictions and commute with Bloch multipliers. In that representation take instead
$$
    \mathcal R(p,z)=B_p A(p,z)^{-1}B_p^\natural,\qquad
    B_p=w^{-1/2} C_p,\quad B_p^\natural=C_p w^{-1/2} ,
$$
with the magnetic pencil. The outside factors act $H^1\to L^2$ and $L^2\to H^{-1}$, respectively. The polynomial formulas give the correct continuation, including on the right. For real $p$, this expression equals $H(p)(H(p)-z)^{-1}$. In fact $B_p$ kills gradients, so the added gradient part of (7H.2) drops out by the orthogonal decomposition in 7H.1. The identity follows from the isometry there, first on the domain of the adjoint and then by boundedness. The three choices of $\mathcal R$ obey the same bounds (7I.3)–(7I.4) in $L^2$ norm, with a changed constant.

## I3. Wave packet estimate

Identify the two endpoint cells with the reference cylinder, let $m=j-l$, and put $V_p h(x,y)=e^{ip\cdot x}h(x,y)$ on that cylinder with $x$ in the unit cube. These multipliers and inverses are analytic and uniformly bounded on our complex neighborhoods. By the partial Fourier transform of 7H.1 the operator in (7I.2) is the limit of
$$
 \int e^{ip\cdot m-it\sqrt E}\,g(p) f(E)\,
 V_p\,\frac{\mathcal R(p,E+i\eta)-\mathcal R(p,E-i\eta)}{2\pi i}
 V_p^{-1}\,dE\,\frac{dp}{(2\pi)^{d-1}},
                                                               \tag{7I.5}
$$
where $f=\chi$ except for the electric calculation, in which $f(E)=\chi(E)/E$. For the cell phases, the transform of data in cell $l$ at the reference cube uses $e^{-ip\cdot l} V_p^{-1}$ and reconstruction at $j$ uses $e^{ip\cdot j}V_p$. The energy formula follows by the spectral theorem and the Poisson approximate identity. In the electric case the Poisson convolution of $f(E)e^{-it\sqrt E}$ is multiplied by the spectral variable. This converges uniformly as well, since outside a fixed larger interval the extra factor costs at most $C\eta$ in the tail. In all cases first let $\eta\downarrow0$ at fixed $t$. It suffices to get uniform norm bounds on (7I.5).

We detail an integration estimate. In variables $r,E$ from the real integration, translate to $r+i\beta v,E+i\zeta v$ for fixed real $\beta,\zeta$ with all other parameters fixed. Continue the smooth compact amplitude $F(r,E)$ by the finite sum
$$
       F^a(r,E,v)=\sum_{b=0}^M
         \frac{(iv)^b}{b!}(\beta\partial_r+\zeta\partial_E)^b F(r,E).
$$
For an analytic factor evaluated on the translated pair, its $v$ derivative equals $i(\beta\partial_r+\zeta\partial_E)$ applied to the factor. Thus the derivative of the whole integral after integrations by parts contains only
$$
 (\partial_v-i\beta\partial_r-i\zeta\partial_E)F^a
    =-i(iv)^M(\beta\partial_r+\zeta\partial_E)^{M+1}F/M! .
$$
There are no boundary terms. This argument holds for each $\eta>0$ including for operator integrals, by analyticity on the compact ranges. The extension has unchanged real support. If the remaining factors including the exponentials are bounded by $C(\eta+v)^{-1}e^{-c_1 L v}$, the original integral has norm bounded for $L\ge1$ by
$$
 C_M\left(v_0^{-1}e^{-c_1 L v_0}
                      +\int_0^{v_0}v^{M-1}e^{-c_1 L v}\,dv\right)
                       \le C'_M L^{-M},\qquad M\ge1 .          \tag{7I.6}
$$
The analytic exponential uses the translated integration variable $E+i\zeta v$, **without** the resolvent regularization $\pm i\eta$. Use the branch of the square root positive on the real support. Its imaginary part has the sign of $\zeta$ and magnitude between $c_2|\zeta|v$ and $C_2|\zeta|v$ by the compact positive energy range.

Take $t>0$. For the inner estimate use polar $p=s n$, $r=s$, $F=s^{d-2}g(s n)f(E)$ for each $n$. In transverse dimension one sum over the two signs. For the upper term take $(\beta,\zeta)=(-1,-a)$, and for the lower term $(0,-a)$. The upper exponential is bounded by $\exp(v m\cdot n-c_2 a v t)$, the lower by $\exp(-c_2 a v t)$. By (7I.3) and (7I.6) we get arbitrary powers of $t^{-1}$ if $m\cdot n\le c_2 a t/2$ in the indicated directions. For the outer estimate let $e=m/|m|$, $r=p\cdot e$ at fixed orthogonal coordinates, $F=g(p)f(E)$ and $(\beta,\zeta)=(1,\pm A_1)$ on the respective terms. The exponential is bounded by $\exp(-v|m|+C_2 A_1 v t)$, so (7I.4) and (7I.6) give arbitrary powers of $|m|^{-1}$ for $|m|\ge 2 C_2 A_1 t$. All integrations in the remaining real coordinates have uniformly bounded volume. This proves (7I.2), using the real spectral bound for small times and distances. Negative times follow by adjoints. For $\exp(-it H)$ the proof uses the same two translations with $E$ in the phase in place of $\sqrt E$.

To finish, first take $\chi(H)g(p)u_0$ with $u_0$ supported on finitely many transverse cells. Summing the squares of (7I.2) over the inner and outer cells gives vanishing norm on $|x|\le c |t|/2$ and $|x|\ge 2C |t|$ as $|t|\to\infty$. The extra constants absorb the finitely many offsets and unit cell diameters. These data and their finite sums are dense in the indicated physical spectral subspace. Indeed the point $p=0$ has measure zero, larger $|p|$ do not contribute by 7H.1, and smooth cutoffs increasing to one on the two open ranges approximate by bounded convergence in the fiber spectral theorem. Truncate the input in transverse cells before applying the cutoffs, using their boundedness. For finite sums take the minimum inner speed and maximum outer speed. Approximate general data to arbitrary accuracy and use unitarity to prove (7I.1).

**Numerical.** [The small tests](../scripts/check_ballistic.py) check both displaced inverses and the electric spectral factor on finite matrices. In two dimensions they propagate a packet with positive transverse quasimomenta and a lowest-band filter in a finite axial approximation. See [output](../data/check_ballistic.txt). The repeated axial cell is a numerical convenience and is absent from the proof.

# 30. Reaching the real axis by averaging over a common direction

**Proved.** We give estimates at nonzero imaginary energy which will be integrable down to the real axis. The labels averaged here have very long dependence ranges, whereas the map **from their values to the ball centers** is rapidly local. It is essential to keep the two scales separate.

## 30.1 Statement and finite packets

Use the notation of (28.1)–(29.5), and $0<\eta\le E/4$ with $E$ small. Let $n\ge n_0$ be any sufficiently large integer such that
$$
                  R_{n+2}\ge 1000\,\eta^{-40},                \tag{30.1}
$$
and the later radii at least this large. No relation to the wavelength beyond this inequality is needed yet. For momentum $p$ (a vector here), set
$$
 \mathcal L_p(z)=P_0 [K_z+z K_z X S(z)^{-1}X K_z] P_0
$$
on stationary space at $p$, thus with $D+p$ throughout. With $\partial^j$ any mixed derivatives in $z$ and the components of $p$ of total order $0\le j\le6$ we have
$$
 \begin{split}
   \|\partial^j G_p(E+i\eta)\|&\le
               C_j(E^\mu H_n)^{-j-1} \quad (|p|\le b_0/4),\\
   \|\partial^j\mathcal L_p(E+i\eta)\|
             &\le C_j E\left(\frac{1+|p|}{E^\mu H_n}\right)^{j+1}
                           \quad (p\in\mathbb R^d).
 \end{split}                                                   \tag{30.2}
$$
In particular the full upper-half-plane resolvent at high transverse momentum will not be estimated just by $1/\eta$. To avoid any issue at the free poles, $\mathcal L$ is used in the second identity of (29.4) only away from those poles.

To prove (30.2) test the first expression using $Y S^{-1}Y$ with $Y$ a smooth cutoff equal to one on a neighborhood of $|p|\le b_0/4$ and supported where $X=1$. The second uses the operator in brackets defining $\mathcal L$. Denote either operator by $\mathcal O$. At real label values these operators and all fixed mixed $p,z$ derivatives of order $j$ are bounded by $C_j\eta^{-1-j}$ in both physical and stationary space. For the momentum derivatives use conjugation $U_p^*\mathcal O U_p$ on physical space, where $U_p$ multiplies by $e^{ip\cdot x}$. This shifts the Fourier variables of the multipliers. The derivative bounds follow from (29.5), the inverse derivative formula, bounded $A_b$ derivatives, and Section 29.2 for the other factors. The estimates in stationary space also follow directly from the same symbol and block estimates. These real-label bounds for momentum derivatives do not require a smooth boundary of $I$.

Let $\psi$ be smooth, of $L^2$ norm one, supported in the unit ball. Put $r_1=\eta^{-16}$, $\psi_{r_1}(x)=r_1^{-d/2}\psi(x/r_1)$. We can replace the desired averaged matrix by
$$
     \mathbb E\,\langle U_p\psi_{r_1},\mathcal O\,U_p\psi_{r_1}\rangle
                                                               \tag{30.3}
$$
in physical space, with entrywise error $\le C\eta^8$ also for the indicated derivatives. The brackets stand for the matrix between constant components of the packet. In fact (30.3) is the convolution of the stationary compression with the normalized squared Fourier transform of the packet, reflected if necessary. Its first absolute moment is $O(1/r_1)$. Use the bound just proved through order seven. For the convolution identity one may first check finite combinations of bounded translation multipliers and multiplication by $I$. Acting on superposed plane waves replaces each multiplier by its stationary symbol at $D+p$, by (8.2) and the stationary origin. More explicitly, the superposition of $e^{ip\cdot x}u_p(T_x\omega)$ has expected global squared norm equal to $\int\|u_p\|^2\,dp/(2\pi)^d$ by invariance in $\omega$ separately at every $x$ and Plancherel. Convolution acts by the shifted symbol, first for smooth integrable kernels and then by bounded strong approximation. For inverses in (29.4) one may apply the direct intertwining to the solution, using uniqueness, or approximate an inverse of a bounded operator $B$ with bounds on it and its inverse by polynomials in $B,B^*$ using the geometric series for $(B^*B)^{-1}$. This proves the identity for (30.3).

We can also replace the raw $b$'s outside $\|j\|_\infty\le r_2=\lceil\eta^{-40}\rceil$ by arbitrary allowed values at a cost smaller than any power of $\eta$ in (30.3), including the derivatives, with an extra factor $(1+|p|)$ allowed for $\mathcal L$. Here are details. Section 29.2 gives the local small-change bounds for $S$ and $Y$, their $z$ and twisted derivatives. The norm of each $m$th position commutator of a twisted inverse is $\le C_m\eta^{-1-m}$ by differentiation, equivalently by differentiating $S^{-1}S=1$. Hence a packet passed through that inverse and any fixed number of the indicated factors has tails of arbitrarily small power at distance $r_2/10$. For example after $j$ differentiations a bound for the norm outside is
$$
        C_{m,j}\eta^{-1-j-m}
                ((1+r_1)/(r_2/10))^m,
$$
by moving $m$ powers of each position coordinate through the product. This argument for moments can be justified by differentiating the phase group on the input packet in $L^2$. For changes of the inverse insert the local difference of $S$ between two inverses. Separate the box of radius $r_2/2$ and sum the rapid local estimates there, and use the packet tails elsewhere.

For $\mathcal L$ use the ball restriction formula of Section 29.2. At each external end the ball data in untwisted physical coordinates are the evaluation of $U_p\psi_{r_1}$ at $x_B+v$ with $|v|\le r$ and center $x_B$. Within the inner box, moving the centers by a rapidly small amount changes these factors by a rapidly small amount times $C(1+|p|)$ by the mean-value formula and the smooth packet envelope. In changing the integrand change only one factor at a time. Internal compressed kernels in moving coordinates satisfy the same local estimates, by the bounds there. For derivatives in $p$ one can also differentiate just the two external exponentials, costing a fixed power of $r_1$ since the packet is compact. For the tails, moving coordinates differ from the clustered lattice coordinates by a fixed bound, and the position-moment argument applies to $K_z$ using the same block majorants. This proves the asserted replacement error uniformly over the exterior. In particular a change made conditionally on the other labels is permitted. All these estimates can include the bounded common origin shift.

## 30.2 One direction in the active variables

Use the levels $n+2\le l\le 2n+4$. Fix the priorities and let the active variables be the $U$'s winning at some site of the $r_2$ box at these levels, $m_l$ of them at level $l$. Conditional on the priorities and everything else, these have product density $w_0=\prod_i g(u_i)$. Use the direction $v$ in this space with components
$$
          v_i=a_l/h_n\quad\text{at level }l,\qquad
          h_n=\left(\sum_{l=n+2}^{2n+4}a_l^2\right)^{1/2}
                         \asymp H_n.                          \tag{30.4}
$$
Thus $\|v\|^2=\sum_l m_l (a_l/h_n)^2$ has uniformly bounded fixed moments after averaging over priorities by Section 28.2 and convexity. Relative to a parameter $t$ on lines of direction $v$, the derivative of every $b_j$ in the box equals $h_n$. Disintegrate Lebesgue measure along those lines, as $du=\|v\|\,dt\,du^\perp$. On the interval of a line in the support cube use as reference the midpoint $t_0$. Throughout the whole lattice replace the raw field by
$$
                          b(t_0)+h_n(t-t_0)\mathbf1 .           \tag{30.5}
$$
It is unchanged in the box. The length of any such interval is at most $2/\max_i|v_i|\le C\sqrt n$, so the replacement is admissible throughout by the slack of (28.8) for $n_0$ large enough. There is no change to auxiliary displacements and no readjustment of $h$. Thus the exterior replacement argument applies. The interval and direction are independent of the label values on lower levels.

For $0\le j\le12$ we have
$$
                  \mathbb E_{\rm priorities}
                     \int |\partial_v^j w_0|\,du \le C_j.       \tag{30.6}
$$
For verification, divide by the density in its interior and expand the derivative. Products with different sets of differentiated indices are orthogonal in $L^2(w_0\,du)$ because $\int g^{(l)}=0$ for $1\le l\le j$. Each ratio $g^{(l)}/g$ has finite second moment, bounded in terms of $j$ only, since $80-2j>-1$. For a single set of indices the finite sum over positive derivative orders has a number of terms bounded by $C_j$. Cauchy–Schwarz and the multinomial expansion bound the squared norm by $C_j(\sum_i v_i^2)^j$. Take a square root and average. The vanishing of derivatives at the faces also permits integration on each whole line without endpoint terms.

## 30.3 Extension of the operator off the line

Use a Taylor continuation in $t$ through degree 10, at $t+i\varsigma y$ with $\varsigma$ from (29.5). For an operator or function $F$ write
$$
           F^a(t,y)=\sum_{\nu=0}^{10}
                       \frac{(i\varsigma y)^\nu}{\nu!}\partial_t^\nu F(t),
 \qquad (\partial_t+i\varsigma\partial_y) F^a
          =\frac{(i\varsigma y)^{10}}{10!}\partial_t^{11}F .
                                                               \tag{30.7}
$$
Here $F^a$ denotes an extension, unrelated to the small spacing parameter $a$. Extend $S$ itself, then **invert** it. Extend the density by (30.7). Use $y\le y_0$ with fixed small $y_0>0$.

The key numerical-range estimate, in physical space, is
$$
   -\operatorname{Im} S^a\ge
      c\eta\,\mathbf1+c E^\mu h_n y X^2,\qquad
              \|(S^a)^{-1}\|\le \frac C{\eta+ E^\mu h_n y}.      \tag{30.8}
$$
In the term linear in $i\varsigma y$ the sign is exactly (29.5) at $z=E$ to leading order in $E$. With complex $z$ use $\operatorname{Re}z^\mu\ge c E^\mu$ for $\eta\le E/4$, and $V_z=V_0+O(E)$ including the compressed first derivative by analyticity. The terms of Taylor order $\ge2$ are bounded as forms by $C E^\mu (h_n y)^2 X^2$ in absolute value. Take $E,y_0$ small enough. This proves the first estimate. For the second let $F=S^a u$. On $|q|>b_0/2$ the free bounded symbol has inverse bounded by $C/E$ after subtracting $z$. The other terms in (29.3) beyond that free part have norms on $u$ bounded by $CE\|Xu\|$, including the change to $M$. Thus
$$
         \|u\|\le C(\|Xu\|+\|F\|/E).
$$
Use the first estimate to control $(\eta+E^\mu h_n y)\|Xu\|^2$ by $C\|F\|\|u\|$. This proves the second estimate for the lower norm bound, and the identical argument for the adjoint gives surjectivity. The twisted operator is unitarily equivalent, so the constants are independent of momentum.

Let $r_y=\eta+E^\mu h_n y$. Derivatives of order $j$ of the inverse in $z,p$ cost at most $C_j r_y^{-1-j}$. Indeed fixed derivatives of $S^a$ are bounded. Those of order $l$ of $(\partial_t+i\varsigma\partial_y) S^a$ are bounded by
$$
                      C_l y^{10} h_n^{11} E^{\mu-l}.           \tag{30.9}
$$
This uses the factor $z^\mu$ and analytic coefficient bounds, since the remaining $t$ dependence comes only through (30.5). The estimates after momentum twists follow by the same commutator bounds as in Section 29.2. Differentiating the inverse identity gives an extra factor of the inverse for a term with (30.9). Because $r_y\le C E$ and $r_y\ge E^\mu h_n y$, it follows that applying $\partial_t+i\varsigma\partial_y$ after $j$ momentum and energy derivatives of the inverse costs at most $C_j y^9 r_y^{-1-j}$.

For the $K_z$ factors tested on a packet in $\mathcal L$, it is useful to specify the extension. Regard both the untied matrix element $\langle U_p\psi_{r_1},K_z U_p\psi_{r_1}\rangle$ and the two exterior maps adjoining $(S^a)^{-1}$ as separate factors, moving the twist across them so that this inverse is in twisted coordinates. Extend each by (30.7) before taking their products. Use the Taylor coefficients of the **row** functional on the left, so no conjugation of the continuation variable is introduced. Their derivatives of order $m$ in $t$ for $m\le11$, also after up to six $p,z$ derivatives, are bounded in norm by
$$
                     C (h_n(1+|p|))^m .                       \tag{30.10}
$$
To verify, on the external balls use $e^{ip\cdot(x_B+v)}\psi_{r_1}(x_B+v)$ as above. An envelope derivative of any fixed order is bounded by $C r_1^{-d/2}$, supported in a ball of radius $r_1$ up to a fixed enlargement. The sum of squared norms on the external balls is bounded independently of $r_1$. The $m$ derivatives in $t$ of positions introduce the factor $h_n^m$ and at most $m$ powers of $p$. Internal ball kernels and the adjoining cutoff kernel are differentiated as in Section 29.2. For a $p$ derivative the phases occur only as differences between successive input and output positions: distribute the twist through all factors by inserting multiplication by $e^{ip\cdot(x_B+v)}$ and its inverse on each intermediate ball. Each difference costs a fixed moment of the block majorant. Derivatives of the phase differences in $t$ have the same bound as just described. For a self block the phase difference is independent of its center and differentiation in momentum is bounded coordinate multiplication on the two sides. This proves (30.10) without losing the packet radius. Consequently up to height $y_*=y_0/(1+|p|)$ the continued factors are bounded and application of $\partial_t+i\varsigma\partial_y$ costs $C y^{10}(1+|p|)^{11}$. For $Y S^{-1}Y$ use $y_*=y_0$ and the end factors are independent of $t$.

## 30.4 Integration

For a product continued as above including $w_0^a$, its integral at zero in $t$ equals the integral at $y_*$ plus the integral from zero to $y_*$ of $i\varsigma(\partial_t+i\varsigma\partial_y)$ of the product integrated in $t$. This is just integration in the rectangle with the density derivatives vanishing at both ends. It applies after taking the momentum and energy derivatives. At the top, (30.6) and (30.8) bound the low packet integral by $C(E^\mu h_n)^{-j-1}$ and the $\mathcal L$ integral by $CE(E^\mu h_n y_*)^{-j-1}$, including for any derivatives of the explicit $z$ factor there by $r_y\le CE$. For the area term use $r_y\ge E^\mu h_n y$. The differentiated density or inverse inserts at worst $C y^9$ after (30.6), which is integrable against $y^{-1-j}$ even at $j=6$. For (30.10) the area integral to estimate in addition is bounded by
$$
    CE(E^\mu h_n)^{-j-1}
           \int_0^{y_*} y^{10}(1+|p|)^{11}y^{-j-1}\,dy
       \le C E \left(\frac{1+|p|}{E^\mu h_n}\right)^{j+1}.
$$
These estimates use (30.6) after Fubini with the line disintegration. Restoring the real packet and exterior errors proves (30.2). In particular the constants do not grow with the number of active variables.

**Numerical.** [check_hierarchy.py](../scripts/check_hierarchy.py) and [output](../data/check_hierarchy.txt) test the directional density derivatives and a finite noncommuting inverse with a sign acting only in a subspace. They compare direct real integration with the top and area terms for both the averaged inverse and its energy derivative.

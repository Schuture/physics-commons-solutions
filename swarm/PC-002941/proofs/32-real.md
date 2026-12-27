# 32. The real-frequency peak

**Proved.** This section proves (28.3) and (28.4). First we derive boundary estimates that also apply away from the peak. The last subsection gives a time-domain consequence.

## 32.1 From (30.2) to boundary regularity

Use $L=L(E)$ and write $W=W_E$. For $E^{10}\le\eta\le E/4$ take $n=L$ in (30.1), which is allowed by (31.5)–(31.6). For smaller heights take $n=L(\eta^{1/10})$. Then (30.1) holds as well, and
$$
      L\le n\le L+1+\log_2(E/\eta^{1/10}),\qquad
      H_n^{-1}\le C H_L^{-1}(1+\log(E^{10}/\eta))^{3/2}.       \tag{32.1}
$$
For the first bound use $T_{L+1}\le E$ and $T_{j+1}\le T_j/2$. The second follows by tail summation in (28.2). Thus each of the bounds in (30.2) of order $j$ is integrable in $\eta$ from zero to $E^{10}$ with integral at most $C_j E^{10}$ times that bound with $n=L$. The constants are uniform, since any fixed power of $1+|\log y|$ is integrable on $(0,1)$.

Consequently, through derivative order five, the bounds (30.2) with $n=L$ hold down to and including $\eta=0$, with the following minor qualification for arbitrarily large $|p|$ in the $\mathcal L$ estimate. For the first line simply integrate the next derivative from $E^{10}$ down, using $E^{10}\ll W$. This also proves local uniform convergence on compact sets and continuity of the derivatives up to the boundary. For the second line at large $p$ start instead at
$\eta_* = E^{10}(1+|p|)^{-1}$. In (32.1) the extra logarithm at $\eta_*$ and in the integral up to that height costs at most
$$
                 C (1+\log(2+|p|))^{3(j+2)/2}
                                                               \tag{32.2}
$$
multiplying the second line with $n=L$. Indeed $\eta_*(1+|p|)/W\le C$. This suffices throughout. In obtaining estimates also at all positive heights below $E/4$ one may use (32.2) between $\eta_*$ and $E^{10}$. These arguments give the derivatives in real $E,p$ by locally uniform convergence and the fundamental theorem of calculus. The estimates on compact positive energy intervals are unaffected by jumps of the auxiliary integer $L(E)$.

In particular for small fixed real $E>0$, $G_p$ is $C^5$ in energy and momentum locally at every real momentum, including at the free poles. Use the first line of (30.2) for $|p|\le b_0/4$ and (29.4) away from this set, with the second line. Its positive spectral measure on this open energy range has density $\pi^{-1}\operatorname{Im}G_p(E+i0)$. To verify, the imaginary part upstairs is the Poisson integral of the finite matrix measure described in Section 8.2. Integrate against a continuous compact test and use the Poisson approximate identity and locally uniform boundary convergence. Thus there is no coherent spectral atom for **any** momentum on this range. The assertion concerns the indicated matrix measure only. For example a smooth compactly supported filter of energy on this range gives coherent time decay $O((1+|t|)^{-5})$ by integration by parts, also using physical frequency $\sqrt E$ on a positive compact interval.

We record a further bound for the spatial proof. On the ray $pn$, for $|p|\ge b_0/4$ and $0\le\eta\le E/4$,
$$
 \begin{split}
 G^\perp_{pn}(z)&=(p^2-z)^{-1}\mathbf1+
              \frac{z}{(p^2-z)^2}T_n\mathcal L_{pn}(z)T_n ,\\
 \int_{|p|\ge b_0/4}\|G^\perp_{pn}(z)\|\,dp
     &\le C\big(1+E^2/W\big).
 \end{split}                                                    \tag{32.3}
$$
The first is (29.4), and the power $p^{-4}$ in the second term absorbs both the linear growth and all the logarithms above. For fixed $E$ the first $p$ derivative is also integrable there since its new growth is at most quadratic times logarithms.

## 32.2 Freezing the long scales

Take $\delta>0$ fixed and $z=E+i\delta W$. Let $p$ be in the low region $|p|\le b_0/4$. In this section $G_p^{<L,s}$ is the compression for the stationary law truncated before $L$, shifted by the common $s$ with the same $h$. Set
$$
             S_L^0=\sum_{l\ge L+2}a_l U_l ,
$$
where $U_l$ are independent with density $g$ of Section 28 and independent of the truncated law. Its standard deviation is $H_L$.

We justify approximation by $G_p^{<L,S_L^0}$, first on the scale of (28.3). Use the packet (30.3) for the low operator. The probability of any level $l\ge L+2$ having more than one winner in the $r_2$ box there is at most
$$
                 C r_2\sum_{l\ge L+2}R_l^{-1}
                         \le C r_2 T_{L+2}^{1000}.              \tag{32.4}
$$
This follows from Section 28.2 and geometric summation. For $\eta\ge E^{10}$ it is $O(E^{600})$. Off this event these levels give a common value in the box, with precisely the law of $S_L^0$, since the conditioning only involves priorities. Replace them by this constant everywhere by the exterior argument of Section 30.1. The exceptional event has negligible cost by the $C/\eta$ bound. The levels $L,L+1$ change $b$ by at most $C L^{-2}$. Drop them in the whole modified field. By (29.3) and Section 29.2 the change of $S(z)$ in norm is at most $CE^\mu L^{-2}$, since the deterministic first scalar term uses only the gap. Thus the change in the packet's matrix element is at most $C E^\mu L^{-2}/\eta^2$ by the inverse identity. Returning from the packet to the averaged compression now gives
$$
 \sup_{|p|\le b_0/4} W\big\|G_p(z)-
                  \mathbb E_{S_L^0}G_p^{<L,S_L^0}(z)\big\|
             \ \le C_\delta L^{-2}/H_L+o(1)=o(1).              \tag{32.5}
$$
In Section 33 we use a sharper, integrated version of the comparison. Uniform convergence of the scaled peak alone does not suffice for the unbounded Fourier integral.

## 32.3 Limit and loss

Let $m^2=1+\lambda\phi$ in the scalar case and $m^2=1+C$ in the vector case. By (31.2),
$$
 C_{<L}(S_L^0)=C+D_* S_L^0+O(L^{-2}) ,                         \tag{32.6}
$$
uniformly, since $|S_L^0|\le C_1/L$. Also $S_L^0/H_L$ converges in distribution to a standard Gaussian. For instance for a smooth test with three bounded derivatives, replace the independent summands one at a time by Gaussians with the same means and variances. Taylor expansion with the first two moments matched bounds the difference by a constant times
$\sum_{l\ge L+2}a_l^3/H_L^3=O(L^{-1/2})$.
Infinite sums follow by mean-square convergence and the test bound. The sum of the normal variables has variance one after normalization. This proves the needed convergence, in particular for the resolvent tests below.

Use now scalar $p>0$ with $p^2=P(E)^2+W x$. The resonant denominator of $A_L(pn,z,S_L^0)$ in Section 31.2, divided by $W$, equals
$$
              x-D_* S_L^0/H_L-i m^2\delta+o(1) .               \tag{32.7}
$$
For vectors this is the transverse block. The longitudinal block is separated from zero by $c E$ in modulus. In (32.7) use (32.6) and $\mu=1$ or $2$ respectively in (28.2), with $L^{-2}=o(H_L)$. The errors in the denominator approximation (31.5) are $o(W)$ as well. All estimates are uniform for bounded $x$, including over directions. Since $\delta>0$, inversion, (32.5) and the normal approximation give
$$
 W G^\perp_{pn}(E+i\delta W)
             =\left(\mathbb E\frac{1}{x-D_*Z-i m^2\delta}\right)
                      \mathbf1+o(1).
                                                               \tag{32.8}
$$
The left side differs from its outgoing boundary by at most $C\delta$ by the **first derivative** estimate of Section 32.1. The right side has a continuous limit as $\delta\downarrow0$, uniformly on compact $x$ intervals. In fact the integral can be written
$$
        i\int_0^\infty e^{-i x t-m^2\delta t-D_*^2 t^2/2}\,dt .
$$
This follows by elementary integration and the Gaussian characteristic function. At $\delta=0$ its imaginary part is $\sqrt{\pi/2}|D_*|^{-1}e^{-x^2/(2D_*^2)}$ and its real part vanishes at $x=0$. Taking $\delta$ to zero proves (28.3). On each stated compact set the limiting scalar is bounded, with imaginary part bounded below by a strictly positive constant, so matrix inversion gives the asserted order of the loss and (28.4). In particular these are estimates **at every sufficiently small real frequency**, after taking the infinite-volume and outgoing limits.

## 32.4 Time consequence

For completeness, take $p=P(E)n$, a transverse unit polarization $e$ and $g_0=w^{-1}e$. Let $\nu$ be its spectral measure in the weighted space of Section 8.2. The measure for
$\langle g_0,\exp(-it\sqrt{H_p})e\rangle_w$
is the probability measure $(|p|^2/x)\,d\nu(x)$ on $x>0$, since $H_p e=|p|^2g_0$ and $g_0$ is orthogonal to the kernel. Use the same conventions for transverse input as in (19.3). On writing $x=E+W u$ and using (28.3) at frequency squared $x$, the scaled probability densities converge uniformly on compact $u$ intervals to
$$
       \frac{m^2}{\sqrt{2\pi}|D_*|}
                   \exp\left(-\frac{m^4 u^2}{2D_*^2}\right).
$$
Indeed $W_x/W_E\to1$ even across a threshold because $W_E=o(E)$, the thresholds are at least a factor two apart and $H_{L+1}/H_L\to1$. Also $(P(E)^2-P(x)^2)/W_x\to-m^2 u$. This limiting density integrates to one. Hence the rescaled law is tight, and for time $t=2\sqrt E\,T/W$ its characteristic wave signal is
$$
      e^{-it\sqrt E}
          \left[\exp\left(-\frac{D_*^2 T^2}{2m^4}\right)+o(1)\right]
$$
uniformly for bounded $T$, by Taylor expansion on compact $u$ intervals and then discarding tails. This conclusion does not require any approximation of a typical realization by a homogeneous medium at all distances.

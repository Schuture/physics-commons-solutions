# 26. Controlling all other momentum inputs to the sheet

**Proved.** In the notation of Section 25, the two remaining estimates, on its upper rectangle, are
$$
 \begin{split}
  2\kappa\left\|\int_{|p|\ge L\kappa}e^{ipy} T G_{pn}(z)T\,dp\right\|
                   &\le C\kappa^\beta,\\
  2\kappa\int_{|p|\ge L\kappa}\|T\operatorname{Im}G_{pn}(z)T\|\,dp&\le C .
 \end{split}
 \tag{26.1}
$$
We give the details because a high momentum can map into a low momentum through the material. A norm estimate using only the imaginary part of the spectral parameter on this entire range would be insufficient.

## 26.1 Formula for a general source

Use $q=pn$, writing $A_z$ for the fiber multiplier at $D+q$. With no support restriction on the source the inverse identity is
$$
 (A_z-B)^{-1}
 = R_H + R_H\mathcal K R_H+
    (X+R_H\mathcal K X)\,O\,(X+X\mathcal K R_H).
 \tag{26.2}
$$
Indeed if $g$ is the source and $\psi$ the full solution, put $u=A_z^{-1}X(g+B\psi)$. Then $\psi=R_H(g+B\psi)+Xu$, whence $B\psi=\mathcal K R_H g+\mathcal K X u$. The equation for $u$ gives $u=O(X+X\mathcal K R_H)g$, proving the identity.

On transverse constants $R_H$ acts by
$$
     d_H(p)=\frac{1-\chi(q/\kappa)^2}{p^2-m_0^2 z},
       \qquad m_0^2=m^2\ \text{in the scalar problem},\quad
                     m_0^2=1\ \text{in Maxwell}.
$$
On $|p|\ge L\kappa$ this has modulus at most $C p^{-2}$ and derivative bounded by $C |p|^{-3}$. The first two terms of (26.2) between transverse constants are $d_H T+d_H^2 T h(q)T$, with $h(q)=P_0\mathcal K P_0$ as a matrix. Their contribution to (26.1) satisfies even the absolute integral bound $C$ after multiplication by $2\kappa$, by (25.4). The oscillatory integral is bounded by $C/(\kappa y)=O(1/U_0)$ by integration by parts. In fact the integral of the derivative and the two finite endpoint values cost $C\kappa^{-2}$, using both bounds of (25.4).

Let $P_{\rm per}$ be expectation over labels in the anchored representation, i.e. the periodic sector of Section 8.2. For the last term in (26.2) define
$$
 H=X\mathcal K P_0,\qquad
 H^b=P_{\rm per}H,\qquad H^\circ=H-H^b .
$$
Use $H_-$ for the same quantities at $\bar z$. The last term, with transverse compressions on the two sides understood, is
$$
     \big(\chi(q/\kappa)P_0+d_H H_-^*\big)
                   O\big(\chi(q/\kappa)P_0+d_H H\big) .
 \tag{26.3}
$$
Here $P_0$ at an endpoint includes the constant input or its adjoint as appropriate. For $|p|\ge\kappa^{-2}$ the cutoff on the external plane is zero. Using $\|H\|,\|H_-\|\le C\kappa^2$ and $\|O\|\le C/\eta$ gives an absolute scaled integral at most $C\kappa^{11}/\Gamma=O(\kappa^2)$. In particular the integral converges at infinity. For general fixed upper $z$ one can also see this directly from the twice iterated free resolvent identity
$$
 (A_z-B)^{-1}=A_z^{-1}+A_z^{-1}B A_z^{-1}
                   +A_z^{-1}B(A_z-B)^{-1} B A_z^{-1},
$$
the two transverse factors at large $|p|$ each costing $C_z |p|^{-2}$ and the full inverse bounded by $C/\operatorname{Im}z$.

For $L\kappa\le |p|\le L'\kappa$, $H^b=\chi(q/\kappa)h(q)$ on the constants, since no other reciprocal mode is in the support. For $|p|>L'\kappa$ the periodic part is zero unless
$$
                |pn-2\pi j|\le L'\kappa
                     \quad\text{for some }j\in\mathbb Z^d\setminus\{0\}.
 \tag{26.4}
$$
At most one such $j$ exists. The remaining estimates use a fixed small $P>0$ with $P<\rho$ in Section 16.2 in the scalar case and $P<1$ in both cases.

## 26.2 Centered input estimates

Here and below bounds for $O H^\circ$ also hold for $O^* H_-^\circ$. We will use
$$
 \begin{array}{ll}
   \|H^\circ\|\le Ct\kappa^{d/2},&
     \|O H^\circ\|\le C\mathscr L^C,\quad
     \|P_0 O H^\circ\|\le C\kappa^\beta
                    \quad ( L\kappa\le |p|\le L'\kappa),\\[2mm]
   \|H^\circ\|\le C t_p\kappa^{d/2-0.06},&
     \|O H^\circ\|\le C(t_p/t)\kappa^{-0.2}
                    \quad ( L'\kappa< |p|\le \kappa^{-2}),
 \end{array}
 \qquad
 t_p=\begin{cases}
       t& |p|\le P,\\
       \kappa^2& |p|>P .
 \end{cases}
 \tag{26.5}
$$
The small losses on the second range allow us to use weaker cumulant bounds when one of the momenta is large. We detail how to obtain (26.5) from the earlier graph estimates.

### External kernels

On vectors entering from constants, write
$$
                 H^\circ=t_p X L_{\rm in}^\circ P_0
                                   +O(\kappa^{10}).
 \tag{26.6}
$$
This notation uses centered physical lift operators as in (16.8), (20.7). For the scalar case $|p|\le P$ use the retained kernel $L^\circ$ of Section 16, without an input cutoff. The same word count applies. Indeed $X B P_0=R_s B P_0=0$ by the gap, since the input has physical momentum $q$ with $|q|\le P$ and $P+\rho<K$. For $|p|>P$ retain words up to and including ten occurrences of $B$ in $\mathcal K$ and divide by $\kappa^2$ before centering. Even without either exterior cancellation, a surviving word of length $l$ uses at most $\lfloor l/2\rfloor$ slow inverses $R_s$, since none can be adjacent across one $B$. This gives the bound $C^l\kappa^{2l-2\lfloor l/2\rfloor}$ before division, so the omitted terms have norm $O(\kappa^{12})$. The physical kernels of the retained terms obey (16.10), also for cumulants mixed with the old $L^\circ$, by the same absolute weight and label argument with ten in place of six. The external moments $q$ can be large since all phases have modulus one.

For Maxwell use the exact kernel of Section 20 with no error in (26.6). On $|p|\le L'\kappa$ the bounds including those on pairs are exactly as in Section 23. On the larger range the mixed-difference proof of (20.8) needs one change. A plane factor on the external leg can have frequency as large as $\kappa^{-2}$. For a change at distance $l$ its phase change is at most
$$
        \min(2,C\kappa^{-2}e^{-c\sqrt l})
                           \le C\kappa^{-0.01} e^{-c'\sqrt l}
$$
by taking the geometric mean with weight $1/200$ on the second bound. For mixed differences apply this estimate first to the farthest label acting on the phase, as in (20.9). There is only one such endpoint plane factor per external insertion in (20.7), even after the product rule. The other plane frequency is in the low support. Hence (21.1) holds with a further cost $\kappa^{-0.01}$ per external insertion. All spatial moments and derivatives used for smooth Fourier identities are still finite at fixed $\kappa$.

In particular the Fourier sum (17.7) of a pair containing an external insertion is bounded by $C\kappa^{-0.12}$ by the absolute cumulant bound at size two with $\varepsilon=0.01$, allowing both legs to be external insertions. This estimate works for the scalar problem too. On the transition range $|p|\le L'\kappa$ use the uniform pair bound, including the non-reversed momenta of Section 23.2. Internal pairs always have the uniform bound. At fixed parameter the adjoint kernels are again centered kernels at $\bar z$ with the same splitting on output anchors. In the scalar case this uses reversal of the full retained words, whose sets before the exterior cutoff are invariant under reversal. Terms that would be killed only on the actual input or output can simply be included with zero contribution. For $|p|\le P$ the low-input count can equivalently be enforced before forming the kernel, retaining just words with first and last inverse fast. For $|p|>P$ keep all words with no adjacent slow inverses.

The squared norm of $X L_{\rm in}^\circ P_0$ is bounded by a constant times $\kappa^d$ on the transition and $\kappa^{d-0.12}$ beyond it. Indeed the two-insertion formula for the norm has one free momentum, between the two insertions, with weight $\chi^2$, and a single pair cumulant with the indicated bound. The two fixed exterior momenta cancel. This follows by the lift calculation of (17.9), with no denominator on the middle edge. It proves the two estimates on $H^\circ$ in (26.5).

### Compensating the first pair

Let
$$
     J=t X L_{\rm in}^\circ P_0,\qquad
     \Lambda=P_{\rm per} W R J .
$$
Here $W$ is the old centered internal operator of (16.8) or Section 23.2, and $R=r(D+q)$. The periodic vector $\Lambda$ has at most one harmonic, namely $q'=q-2\pi j$ in the low support, with $j=0$ allowed. Its matrix norm obeys
$$
       \|\Lambda\|\le C\Gamma\mathscr L
          \begin{cases}
            1 & |p|\le L'\kappa,\\
            \kappa^{-0.12}& |p|> L'\kappa .
          \end{cases}
 \tag{26.7}
$$
To compute the coefficient on that harmonic, test against its plane as in (17.9). Only one intervening momentum is integrated. The product of the two integrated coefficients has zero means individually, giving exactly the corresponding pair cumulant. The lattice sum fixes equality of incoming and outgoing momentum modulo $2\pi\mathbb Z^d$. The absolute integral of the intervening resolvent with cutoffs is bounded by $C\kappa^{d-2}\mathscr L$ by (25.6) and the radial Jacobian. Multiplying the pair estimate and $t^2$ gives (26.7).

Use the recurrence
$$
 v_1=R J,\qquad v_2=RW v_1-R\Lambda,\qquad
 v_{i+1}=R W v_i-R\Sigma v_{i-1}\quad(i\ge2).
 \tag{26.8}
$$
In its squared column norms the two ends of the word now use the external insertions instead of the old $W$. A consecutive same-side pair containing the initial external insertion collapses exactly to $\Lambda$ in place of $W R J$, or to its adjoint on the other half. In fact if this block occurs, the net condition fixes the next momentum to $q'$ as above. When there is no such harmonic the term is zero. With a harmonic, the remaining free edge in the pair gives the coefficient in (26.7)'s calculation. Subsequent insertions see precisely that periodic input with no further change in the earlier calculation. Pairs not at the ends use (17.1) or (23.4). Thus all the exclusions of Section 17.4 hold, also when a whole half consists of the one external pair. If both ends belong to one block across the middle in a squared norm, the two exterior momenta cancel in its constraint as usual. This block is retained.

More explicitly, for rules (17.7)–(17.8) at larger $p$, keep the external momenta in the integrated plane factors but reduce the external momentum to $[-\pi,\pi]^d$ modulo $2\pi\mathbb Z^d$ **in the integer phases**. No other change is needed. A vertex carrying just one exterior end has net momentum of sup norm at most $\pi+2l L'\kappa<2\pi$ for the required lengths. Without an end or with both ends, the old bound $2lL'\kappa$ applies. Hence the conservation laws on the reduced currents are again ordinary linear equations. This is also a direct proof of the claimed pair replacement when reciprocal translations are possible.
The powers, integrations and counting of Section 18 apply to (26.8). On $|p|\le L'\kappa$ these are precisely the old bounds with the two exterior cutoffs omitted, so (17.5) holds for $i\ge1$ including the mean estimate. There is no division by a cutoff that might be small. At $|p|>L'\kappa$ we need only squared norms. For $l=2i$, all internal pair bounds are unchanged. The total additional cost in the sum of squares is at most $\kappa^{-0.24}$, from at most two pairs containing external insertions, or from the smaller extra powers for external insertions on larger blocks. For larger blocks the old factor $\kappa^{-15\varepsilon E}$ in the vector estimate is absorbed just as in Section 23.2. Hence the first bound of (17.5) holds with the additional factor $\kappa^{-0.24}$ and the same choice of a sufficiently large $h_0$. The spanning tree argument and the angular estimate allow arbitrary end currents.

Choose $N$ as in (25.5) and write $V=\sum_{i=1}^N v_i$. Telescoping gives
$$
    (A_z-\mathcal U)V=J-\Lambda-Wv_N+\Sigma(v_{N-1}+v_N)
                                     +(U-\mathcal U)V ,
$$
where $U$ is the old retained internal operator (equal to $\mathcal U$ for Maxwell). The end terms can again be made smaller than any prescribed fixed power by taking the multiple of $|\log\kappa|$ sufficiently large. The last term, only for the scalar case, is $O(\kappa^{10}\mathscr L^C\kappa^{-0.12})$. Multiplication by $O$ makes both errors of positive power. By (26.7) $\|O\Lambda\|\le C\mathscr L\kappa^{-0.12}$ in general, with no power loss on the transition. There, $\Lambda$ has only the constant harmonic, so $\|P_0 O\Lambda\|\le C\kappa^{-2}\Gamma\mathscr L$ by (25.5) off the resonance, since $L\ge2$. Combining with the mean estimate on $P_0 V$ in the transition proves (26.5) by (26.6), as $H^\circ=(t_p/t)J+O(\kappa^{10})$. This argument also proves the adjoint assertion by conjugate parameters and adjoint multipliers throughout.

## 26.3 Integrating the bounds

On the transition $L\kappa\le|p|\le L'\kappa$ the deterministic end factors in (26.3), including the periodic parts, are matrices on constants with bounded norm and first derivative $O(\kappa^{-1})$ by (25.4). Terms with one centered end have norm at most $C\kappa^{-2}\kappa^\beta$ by the last estimate of the first line of (26.5) and its adjoint version. Two centered ends cost at most $C\kappa^{-4} t\kappa^{d/2}\mathscr L^C$ by that same line. These give $O(\kappa^\beta)$ after integration with $2\kappa$. For the term with two deterministic ends replace $P_0 O P_0$ by $(A_z(q)-\mu(q,z))^{-1}$. The error is $O(\kappa^{\beta-2})$ by (25.5) and $\|\Sigma\|\le C\Gamma$, since the uncorrected matrix has bounded inverse after scaling by $\kappa^{-2}$ throughout this range, by (16.7) or (22.6). The replacement has norm $O(\kappa^{-2})$ and derivative $O(\kappa^{-3})$, so the scaled integral is absolutely bounded by a constant and the oscillatory integral gains $C/(\kappa y)$ as in Section 26.1.

On $L'\kappa<|p|\le P$ only two centered ends remain. By (26.5) the absolute scaled integral costs
$$
     C\kappa\int_{L'\kappa}^{P} p^{-4}t\kappa^{d/2-0.26}\,dp
                                  \le C\kappa^{d/2-0.26}
$$
since $t\le\kappa^2$. On $P<|p|\le\kappa^{-2}$ any term with at least one centered end has scaled integral at most
$$
             C\kappa\int_P^\infty p^{-4}\kappa^2
                      (\kappa^2/t)\kappa^{-0.2}\,dp
                                      \le C\kappa^{0.8}.
$$
Here apply the solution estimate to a centered end, passing to the adjoint if necessary, and the general bound $C\kappa^2$ to the other end.

### The reciprocal harmonics

For the two periodic ends in the last range, on a segment (26.4) the matrix of $O$ on the selected harmonic is $P_0 O P_0$ formed at $q'=pn-2\pi j$. Indeed conjugation by the periodic phase shifts the fiber parameter by that reciprocal vector, leaving the multiplication operators unchanged. Thus the absolute scaled integral is bounded by
$$
            C\kappa^5\sum_{j\ne0}|j|^{-4}
                  \int_{\{p:\,|pn-2\pi j|\le L'\kappa\}}
                             \|r(pn-2\pi j)\|\,dp ,
 \tag{26.9}
$$
using (25.5) at this new input. The sum of weights is finite since $d<4$, by counting lattice shells. In Maxwell, the integral in (26.9) is at most $C\kappa/\Gamma$ by the length and supremum. Thus the cost is $O(\kappa^{4-d})$.

For scalar waves keep track of a possible tangent chord, on which the radial estimate alone cannot be used as a bound in the new variable. In units of $\kappa$ the line is $v=(pn-2\pi j)/\kappa$. Along any such chord of the fixed support ball, the real part
$$
   g(v)=\operatorname{Re}
             (|v|^2-m^2z/\kappa^2-\mu(\kappa v,z)/\kappa^2)
$$
has directional second derivative at least one, by the scaled derivatives of (16.7). The scalar estimate of Section 17.1 gives $\kappa^2 |r(\kappa v)|\le C/(|g(v)|+\delta)$. The length on the chord with $|g|\le h'$ is at most $C\sqrt{h'}$. Indeed its intersection with the two monotone pieces has at most two intervals, each with the bound by integrating the derivative increasing at speed at least one (use either endpoint with smaller absolute derivative). Summing over the interval $|g|\le\delta$ and successive dyadic shells gives the integral bound $C\kappa^{-1}\delta^{-1/2}$ in (26.9). Thus the total is $O(\kappa^4\delta^{-1/2})=O(\kappa^{(4-d)/2})$, still a positive power in three dimensions. This finishes the estimate for every term in (26.3), proving (26.1).

**Numerical.** [The spatial checks](../scripts/check_spatial.py) test (26.2) on scalar and vector problems, (26.8)'s exclusions in an exactly enumerable cyclic model with a different initial random input, and the chord bound through tangency. See [output](../data/check_spatial.txt).

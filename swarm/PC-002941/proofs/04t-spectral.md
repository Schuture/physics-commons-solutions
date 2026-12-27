# 4T. Local spectral averaging and localization on the full chart

**Proved.** Use any limiting law from [4S](04s-chart.md) and either equation (2.1). Fix $0<q_0<1$, $C<\infty$ and the compact slab contrast bound of Section 4. For small enough $a>0$ and then small enough $\epsilon_0>0$ at fixed $a,b$, on the set $\mathcal J$ in (C1) we have the following.

1. The expected density of states is locally bounded. This holds uniformly also for long Dirichlet blocks.
2. $\gamma(E)>0$ at **every** $E\in\mathcal J$.
3. All conclusions (C2)–(C3) hold, with the stretched exponential exponent $1/8$ replaced by $1/32$ in (C3) and the mean-power estimate. Thus there are localized modes densely in a low band of any fixed nontrivial dielectric. The point-potential version includes any prescribed compact subinterval of $0<E<1/4$ at small enough fixed nonzero strength and suitable $q_0$.

The proof does not require a rate of mixing in 4S. The density bound and the exclusion of isolated zeros below also apply to the independent separations of Section 1, for the parameters of this section. Here all constants on an enlarged compact interval $J_1\Subset\mathcal J$ can depend on the interval and the physical parameters. Take $J_0$ in its interior for statements requiring slack.

## T1. Bounds on the real matrices

Work in the traveling normal form of Section 2. At fixed $Y$ all bounds on sensitivity of $c$ to $A$ apply. In (2.5) add to the prescription for $u_j^*$ the multiplier
$$
       -2 e^{-ip} f r\,\frac{1-\chi_*(t)}{e^{it}-e^{iq}}
                 \quad\text{applied to } aY .
$$
Here $\chi_*$ is smooth, one on a neighborhood of $[-q_0,q_0]$ and supported in $(-1,1)$. Indeed (4S.1) contributes $-2e^{-ip}faY$ to $x$, and $\chi_*(D)Y=0$. This term in the gauge is $O_{q_0}(a)$ with no separation derivative. Thus (2.4)–(2.8) hold with the new gauge. In particular, for the dot denoting the simultaneous separation derivative,
$$
 \dot g_j=-1+O_{q_0}(a),\qquad
 \dot B_j=-i e^{-ip}+O(a).
$$
We will also use the individual versions. In real scaled coordinates put $P_j=M'_j$ of (2.6). Define
$$
 C^{-1} L_* C =
 \begin{pmatrix}-i&-i e^{-ip}\\ i e^{ip}&i\end{pmatrix},
            \qquad Q_*=J L_* .                               \tag{4T.1}
$$
Here $C$ in the display denotes the basis matrix of Section 2. There is a nonnegative summable majorant $h$ of bounded mass, such that
$$
 \left\|\epsilon^{-1}P_j^T J\,\partial_{A_l}P_j
                    -\mathbf1_{j=l} Q_* \right\|
       \le C'\,(a+o(1)) h(j-l) .                             \tag{4T.2}
$$
The constant on $a$ depends on $q_0$, and $o(1)\to0$ as $\epsilon_0\to0$ at fixed $a,b$. To see this with the indicated order of choices, the center sensitivity kernel in Section 1 has mass $O(a)$ with its division by $a$ dominated by a common summable kernel for $a\le.01$. Use the individual position estimates for $B$ in 2.3. For $p\operatorname{Im} Y_{11}$ of (2.7) the individual position derivatives in that same proof are $\pm1/2+O(a)$ with the right position negative. The off-diagonal $x$ has separation derivative $O(a)$ from (2.3), while its center derivative is bounded. The gauge in (2.5) has separation derivative with a majorant of mass $O(a)$ since its nonconstant series starts with $m_2$. This proves the corresponding bound for the derivative of $L_j$ in (2.6). The differentiated remainder there costs $O_{a,b}(\epsilon |W|)$ with summable majorant by 2.1–2.2. Use $R(p)^TJR(p)=J$ and $P_j=R(p)+O(\epsilon)$. All majorants here can be taken common for the small parameters at the stage of use, by the absolute factorial bounds, convolution and smooth divided differences of Section 2. For clarity the matrix in (4T.1) satisfies
$$
 Q_*=2 e e^T,\qquad e=(\cos(p/2),\sin(p/2))^T ,
$$
by direct multiplication in real coordinates.

Fix a long segment of length $L$ and vary all $A_i$ in a containing block $I$ at speed one, leaving the exterior fixed. There is a uniform integer $L_0$ on $J_1$ such that for $L_0\le L\le2L_0$ the derivative of the **physical** segment transfer $M$ satisfies
$$
                    M^T J\,\partial M\ \ge\ c I_2 .            \tag{4T.3}
$$
Here $I_2$ is the identity, and the lower bound may be small. Indeed take $L_0\ge\sup_{J_1}\epsilon^{-1}$. The proof of (C5)–(C6) gives the estimate for every input vector. Specifically, in the sum of crossing forms for all labels the oscillatory cross term in traveling coordinates costs $O((\epsilon+L^{-1})/p)$ relative to $\epsilon S$. The $O(a+o(1))$ errors in (4T.2) are small. The endpoint gauge derivatives cost $O(|W|(\epsilon+L^{-1}) S)$ because the norm estimate of (C6) includes both ends. Restricting to $I$ costs $O((|W|/p)(\epsilon+L^{-1})S)$ by the first moment of $H$, just as in C2, since the excluded labels are outside the segment. None of these estimates uses an endpoint eigenvalue condition. The left input is held fixed and the raw derivative is exactly the telescoped form. The fixed physical change of scale multiplies the form by $p>0$. Finally $S$ dominates the squared norm of the initial vector up to constants on $J_1$, proving (4T.3).

## T2. A bounded density of states by local spectral averaging

Take a finite block $I=[l,r)$, $N=r-l$, with Dirichlet conditions. For $j$ at distance at least $L_0$ from either end define
$$
 d_i=(1+\delta|i-j|)^{-2}\mathbf1_{i\in I},\qquad
                   X_i(z)=X_i+z d_i .                        \tag{4T.4}
$$
Hold $Y$ and the exterior fixed. We will choose small positive $\delta$ independent of $N,j$. We give details because even infinitely small tails outside a chosen neighborhood could interfere with a spectral window of arbitrary width.

Partition each side of $j$ into segments of lengths between $L_0$ and $2L_0$, by appending any remainder to one segment. For each segment with first site $s$, its physical transfer $M(z)$ satisfies at zero
$$
                M^T J M'(0) \ge c_1 d_s I_2 .                \tag{4T.5}
$$
In fact $d_s^{-1}$ times its derivative tends uniformly to the simultaneous $X$ derivative on $I$ as $\delta\downarrow0$. For $i\in I$ the ratio $d_i/d_s$ lies between $(1+\delta|i-s|)^{-2}$ and $(1+\delta|i-s|)^2$. Use the derivative majorant with finite second moment in Section 1 for the centers, and the fixed upper bound $2L_0$ on the number of physical matrices and their derivatives. The estimate follows by summable domination, and (4T.3) gives (4T.5) since $\partial_X=a\partial_A$. The jump in the weights to zero at the block ends is covered by (4T.3).

There is a uniform complex disk about zero of positive radius for this parameter. Indeed (4S.1) is a contraction also on a small enlarged complex box, by the slack in (1.5), with the same type of derivative majorant and finite moments. Uniform iteration proves holomorphic dependence. The analytically continued segment matrices have determinant one by their formulas (use complex host lengths in the formula of Section 3.2). They and their inverses are uniformly bounded, and their first two $z$ derivatives are $O(d_s)$ on a smaller disk by the ratio bound, the fixed segment length and Cauchy's formula applied to the first derivative. Constants may depend on $L_0$. For some uniform $R>0$, at $|z|<2R$, $\tau=\operatorname{Im}z>0$, we get
$$
        \frac{M(z)^* J M(z)-J}{2i}
                           \ \ge\ c_2 \tau d_s I_2 .           \tag{4T.6}
$$
On the real diameter the left side is zero by symplecticity. Its upward derivative there is $M^T J M'$ by differentiation and is within $O(R d_s)$ of (4T.5). Throughout the disk the same control on the upward derivative follows from the two derivative bounds. This proves (4T.6), also centered at any physical point of a real parameter fiber.

For real $E\in J_1$ let $G(z)$ be the diagonal Dirichlet Green function at $j$ at that energy, with parameter $z$. Concretely let $L,B$ denote transfers to $j$ from $l$ and from $j$ to $r$. Then
$$
          G(z)=\frac{L_{12} B_{12}}{(BL)_{12}} .
$$
It is the value at $j$ for a continuous field with derivative jump $-1$ there. On the upper half-disk the denominator cannot vanish because by (4T.6) the flux $\operatorname{Im}(\bar u u')$ strictly increases along the homogeneous segments, whereas the endpoint fluxes are zero. The jump changes the flux by $\operatorname{Im}G$. Telescoping and keeping just the segment starting at $j$ proves
$$
          -\operatorname{Im} G(z)\ \ge\ c_2\tau |G(z)|^2,
            \qquad |G(z)|\le 1/(c_2\tau).                    \tag{4T.7}
$$

Here is the elementary pole estimate used with (4T.7). A holomorphic function on the upper half-disk of radius $R$, of nonnegative imaginary part and meromorphic on the diameter, has only simple real poles with residues $-b_u\le0$. This follows by inspecting the argument of the leading Laurent term on semicircles. The **sum** of $b_u$ over $|u|\le R/2$ is bounded by $C R$ times the imaginary part at $iR/2$. Indeed the map
$$
             w=-(z/R+R/z)
$$
maps the half-disk conformally to the upper half-plane (the two preimages are reciprocal after scaling, and the sign of the imaginary part selects the upper interior). In that half-plane the nonnegative imaginary part dominates the sum of the positive Poisson kernels for any finite set of boundary poles, with coefficients their negative residues. To verify, move the boundary up by a height tending to zero and integrate the values over small disjoint intervals around the poles against the half-plane Poisson kernel. The integral for nonnegative continuous data cut off on those intervals is a lower bound by the maximum principle on large half-disks, since the Poisson extension decays at infinity. At each pole the imaginary part contributes the concentrated mass $\pi$ times the coefficient, by the Laurent expansion. A possible pole at $z=0$ maps to a term $(b_0/R)w+O(1)$ at infinity. The same comparison includes this linear term by subtracting its imaginary part before applying the maximum principle, since the bounded remainder has imaginary part tending to zero at infinity when the constant term is real, as here (in general its imaginary part is nonnegative by the real boundary limit at infinity). At $z=iR/2$ we have $w=3i/2$. Each contribution for $u\ne0$ is
$$
 \frac{b_u}{R}\,
 \frac{(3/2)(1-v^2)}{(1+v^2)^2+(9/4)v^2},\qquad v=u/R ,
$$
bounded below by a positive constant times $b_u/R$ for $|v|\le1/2$. Alternatively one can move the center slightly to avoid a pole there. This proves the estimate.

Apply this to $-G$. On a real fiber $X+t d$ across the cube, the parameter length is at most one since $d_j=1$. Cover it by at most $C_R$ intervals of radius $R/2$ with centers on the fiber. By (4T.7) the sum of absolute residues on this fiber is bounded by a constant independent of the block, $E$ and all conditioning. To identify them, at an eigenvalue $E_s(t)\in J_1$, for the normalized eigenfunction in $L^2(w\,dx)$,
$$
                E_s'(t)>0,\qquad
       b_t=\frac{|u_s(j;t)|^2}{E_s'(t)}
                        \quad\text{when }E_s(t)=E .            \tag{4T.8}
$$
The sign follows from summing (4T.5) over the segments and dividing by the strictly positive energy norm as in (4.4). The finite Dirichlet roots are simple. The diagonal Green function has singular part $|u_s(j;t)|^2/(E_s(t)-E)$ as a function of energy, by variation of constants and differentiation of the Wronskian, or by the spectral expansion. For detail, the expansion follows by testing the resolvent at a point evaluation, a bounded functional in the positive shifted form norm by the interval trace bound. The eigenfunction expansion then converges for the resolvent pairing by comparison with the shifted inverse form. The pole coefficient depends continuously on $t$ by the transfer formula and normalization. At a node the pole is removable and the contribution is zero. This proves (4T.8). Hence for any subinterval $D\subset J_0$, changing variables to energy along each eigenvalue curve on the part in $D$ gives
$$
 \int_{\rm fiber}\ \sum_{E_s(t)\in D}|u_s(j;t)|^2\,dt\le C |D|.
                                                               \tag{4T.9}
$$
One can split into open crossings inside $J_1$ and ignore endpoints. There are only finitely many relevant levels by (3.7).

Integrate over the cube conditional on the exterior and $Y$. For clarity, each line enters through a lower coordinate face, except for null sets, with volume element $d_i\,dt\,dS$ on entry face $i$, by the triangular Jacobian. Along the line its density is bounded by the entry density times $e^{C\sum d_i}$ by (4S.5). The integral of the entry density over **each** face is at most $e^C$, by moving in just the normal coordinate through the unit interval and using (4S.5). Since $\sum d_i$ is bounded independently of $N$, (4T.9) proves a conditional bound $C|D|$ for the local spectral weight at $j$.

For $N\ge 2L_0+2$ sum over interior $j$. The sampled squared values of a normalized eigenfunction there sum to at least a constant. Indeed consecutive values determine the boundary data with uniformly bounded inverse by the physical $12$ lower bound in C4. Use (3.4) and bounded transfers over the remaining fixed lengths at the two ends. Thus
$$
 \boxed{\displaystyle
       \mathbb E\{\#(\sigma_{\rm D}\cap D)\mid Y,X_{I^c}\}
                               \le C N |D| .}                 \tag{4T.10}
$$
This is valid also as an estimate against nonnegative continuous tests by approximation, so a simultaneous version for arbitrary interval endpoints follows from rational endpoints. The density of states measure in (3.8) has the same local bound per length. Indeed the eigenvalue counts for Dirichlet and twist $i$ on the same actual cells differ by at most two at either energy, by inserting the endpoint cut as in 3.3. Pass to the vague limit using open intervals. In particular $\gamma$ is continuous on the interior by (3.8) and
$$
  0\le\gamma(E+i\eta)-\gamma(E)\le C\eta                      \tag{4T.11}
$$
on smaller compact intervals, by integration of the Poisson kernel against this bounded density, using (3.7) on the tail.

## T3. Why even a single zero would lead to a contradiction

Fix one energy in the interior of $J_0$. Suppose $\gamma(E)=0$. By (4T.11), $\gamma(E+i\eta)/\eta$ stays bounded. This has an important consequence for the actual bi-infinite cocycle.

**An invariant ray with finite second moment.** Normalize the future ray of Section 3.2 at the left cut of the cell to have flux one. Its flux only decreases forward, so $|u|^2\le1/a_+$ throughout the cell. By (3.4)–(3.5) the expected squared Euclidean norm at the cut is bounded uniformly as $\eta\downarrow0$. In the compact product of input space and projective line take a weak subsequential limit of the joint laws. It is invariant under shift and real transfer at $E$ by continuity. It still has the original input law. It is supported with probability one on rays of positive flux and has finite expected squared norm after flux normalization. Indeed for a unit representative the reciprocal of the positive flux, extended as infinity at nonpositive flux, is lower semicontinuous. Apply the integral bound to truncations.

We turn this measure into a measurable invariant ray. For a flux-one representative $v$ the matrix $\operatorname{Re}(v v^*)$ is real positive definite with determinant one, since the real and imaginary columns have determinant one. Take its conditional expectation $H$ given the input. It is integrable and transforms by $H\mapsto M H M^T$ under shift and physical transfer, by the invariance just proved and invertibility of the shift. It has determinant at least one. For instance conditionally conjugate every matrix by $H^{-1/2}$, then apply trace at least twice square root of determinant and average. Thus $H/\sqrt{\det H}$ is integrable and transforms in the same way. There is exactly one positive-flux ray with that matrix, since two oriented real factorizations differ by a rotation. A measurable representative for a target matrix $S$ is
$$
            (\sqrt{S_{11}},(S_{21}+i)/\sqrt{S_{11}})^T .
$$
Use the fixed scaling and the real symplectic gauge in (2.6), normalizing to flux one in those coordinates. This changes the moment bound by fixed factors. We obtain a stationary measurable ray for $P_j$ with a flux-one representative $v_0$, $\mathbb E\|v_0\|^2<\infty$. Propagate $v_j$ by $v_{j+1}=P_j v_j$ in both directions. These vectors agree with the stationary representatives up to phases. In particular $v_jv_j^*$ is stationary.

**The variation identity.** For each $l$ one must have
$$
             \sum_{j\in\mathbb Z} v_j^T P_j^T J
                      (\partial_{A_l}P_j)v_j=0
                        \quad\text{almost surely}.             \tag{4T.12}
$$
The transpose on the first vector is **bilinear**, without conjugation. Here is a proof which needs no assumption of smooth dependence of the invariant ray on the medium.

Restrict $A_l$ to a closed interval in the interior of its allowed interval, and consider $A_l'=A_l+s$ for sufficiently small $s\ne0$, with all other inputs fixed. On this event the primed law, as a subprobability, is dominated by a constant times the original law, uniformly in $s$, by (4S.5). Use the same measurable choice at zero in the primed sample and propagate exactly in both directions. Then
$$
 v_{j+1}^T J v'_{j+1}-v_j^T J v'_j
       =v_j^T P_j^T J(P'_j-P_j)v'_j .                        \tag{4T.13}
$$
The right sides divided by $s$ have summable $L^1$ bounds independent of $s$ by Cauchy–Schwarz, the moment bound, domination and the summable derivative majorant. For fixed $s$, at either end $v_j^T J v'_j$ tends to zero in probability. To see this take the **stationary** flux-one representatives there. Approximate the representative at zero in $L^2$ by a continuous finite-coordinate vector and translate the approximation to $j$. Its values for the two samples agree exactly when $|j-l|$ is large. The two approximation errors remain small in $L^2$ by stationarity and domination. Thus the determinant tends to zero in $L^1$, by Cauchy–Schwarz, and the phases from propagation do not affect its modulus. Summing (4T.13) gives zero for the total sum. Finally as $s\to0$ the primed representative at zero tends to the original in $L^2$ on the restricted event, by the same continuous approximation. At each fixed $j$ this persists after propagation by bounded finite products. The difference quotient of $P_j$ tends to its derivative and is bounded. Pass term by term in $L^1$ and then through the summable tails. Exhaust the label interior to obtain (4T.12). This argument only uses quasi-invariance under a change of an **input**. The induced position changes extend to arbitrary distances.

**Contradiction.** Put $T=\mathbb E(v_0v_0^*)$ and $m_0=\operatorname{tr}T\in(0,\infty)$. Since $P_j=R(p)+O(\epsilon)$, stationarity gives
$$
                 \|T-R(p)T R(p)^T\|\le C\epsilon m_0 .
$$
On real symmetric traceless matrices the conjugation is a rotation of angle $2p$ up to sign, so the traceless part of $\operatorname{Re} T$ has norm at most $C\epsilon m_0/p$. In particular
$$
      \mathbb E |v_l^T Q_* v_l|
        = 2\mathbb E|e^T v_l|^2 \ge (1-C\epsilon/p)m_0 .
$$
On the other hand (4T.12) and (4T.2) bound the same quantity by $C'(a+o(1))\|h\|_1 m_0$. First choose $a$ small, then $\epsilon_0$ small, using $\epsilon/p\to0$ in (C1). This is impossible. The argument applies to each energy separately with those same choices. Since $\gamma$ is deterministic and continuous, it is bounded below by a strictly positive constant on every compact subinterval of $\mathcal J$.

## T4. Localization without independent blocks

We give the changes to Section 4C for these dependent fields. Use (4T.10) in place of (C7). At complex energy with $0<\eta\le1$, the observable $\log |D_{l,N}(E+i\eta)|$ has Lipschitz constant at most $C\sqrt N/\eta$ in the Euclidean input coordinates. Indeed the single-cell variation estimate after (C10) bounds the change by $C/\eta$ times the sum of absolute changes of the physical parameters in the block. Use Cauchy–Schwarz and the $\ell^2$ derivative bound in S2. In finite periods larger than $N$ this gives the same bound on the constrained section. Hence (4S.4) applies also in the limit by continuity. The same argument gives constant $C\sqrt N/r$ for
$$
                        \sum_s f((E_s-E)/r)
$$
with $E_s$ the Dirichlet eigenvalues and $f$ a fixed nonnegative smooth cutoff equal to one on $[-2,2]$, supported in $[-3,3]$. In fact for each changed cell the absolute eigenvalue derivatives summed over the enlarged compact interval are bounded by a constant times the absolute parameter speeds. This is exactly the normalized trace-functional estimate following (4.7), now with Dirichlet endpoints. It holds by the same form bound and initial host trace inequality including the first and last cells. The expectation of the cutoff sum is at most $C N r$ by (4T.10).

Choose
$$
         \eta=N^{-1/8},\qquad r=N^{-1/16},\qquad
                 t_N=\exp(-N^{1/32}).
$$
By (4S.4), exponential Markov with the minimizing parameter gives tails $2\exp(-m u^2/(4L^2))$ for deviation $u$ with Lipschitz constant $L$. For any fixed $\delta>0$, (C10), (4T.11) and the first concentration bound give the damped log estimate to within $\delta N/2$ of $N\gamma(E)$ simultaneously on $J_0$, with failure probability $C_\delta e^{-c_\delta N^{3/4}}$. Use the mesh $\eta^2$ and energy derivative $CN/\eta$ of C3. By the second bound with deviation $N r$, and a mesh of size $r$, except for a probability at most $C e^{-c N r^4}$, every interval of radius $r$ centered on $J_0$ contains at most $C N r$ levels. Under $\operatorname{dist}(E,\sigma_{\rm D})>t_N$ the loss in (C11) is therefore at most
$$
             C N r (1+N^{1/32})+C N\eta^2/r^2=o(N).
$$
For the far part use (3.7) outside a bounded energy range. This proves both estimates (C8) with the new distance cutoff.

For two blocks in C4 keep all $Y$ fixed. Replace just the $X$ coordinates of the second block by constants when computing the **first** spectrum. The change on the enlarged interval is at most $C e^{-c\sqrt R}$ by (C4) and the stability argument following (C7), even for the enlarged center equation at fixed $Y$. This is smaller than either spectral window. Conditional on $Y$ and the exterior $X$ of the second block, the modified first spectrum is fixed. Apply (4T.10) to the actual second block around the $O(R)$ relevant first levels. This gives the double-resonance estimate with exponent $1/32$. No factorization of the constrained input law has been used.

Equations (C12)–(C13) now hold as in C4 and the probabilities are summable. The almost sure upper norm bound at all energies uses the continuous-observation law of S3 for shift powers. The eigenfunction and dynamical arguments in C5 use only these bounds and the form estimates. For occurrence of arbitrarily long segments close to the constant background, apply the continuous-observation law to a nonnegative continuous test supported in each prescribed neighborhood of that support element and positive there. This gives the Weyl sequences of C5. Finally the single-block estimate (C8) and (4T.10) imply the same stretched exponential for the mean transmitted power by (3.2). This proves the claims.

**Numerical.** [The parameter checks](../data/check_chart_loc.txt) test the two signs of the Green function identity, scaled flux lower bounds for complex transfers, the parameter and energy residues at a Dirichlet level, the half-disk kernel, the projection weights and the determinant scales. [The variation checks](../data/check_variation_chart.txt) test the bilinear formula, the leading matrix, the conjugacy moment calculation and the near-rotation average. These finite checks do not infer spectral type from a simulated density of modes.

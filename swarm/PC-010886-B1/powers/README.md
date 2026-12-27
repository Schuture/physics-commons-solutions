# A conditional pure-power theorem

**Proved as an implication.** In addition to the inputs for [regular variation](../scaling/README.md), suppose

> **P.** The spin-even subspace of the unit sphere germ has no primary of dilation dimension exactly three invariant under $O(3)$.

"Primary" means killed by the three lowering operators of [O3](../scaling/germ.md). No restriction on additional relevant scalars is made. In the same spin-generated theory P follows, for example, from the stronger even scalar gaps $\Delta_{\epsilon'}\ge 3.4$ or $3.8$ studied in [El-Showk et al., §5.2, Fig. 5(b,c)](https://arxiv.org/pdf/1203.6064), if imposed on the full sector. A restriction on the spectrum visible in a **single** pair expansion would require further justification, and a weak inequality $\Delta_{\epsilon'}\ge3$ such as the threshold in [Chang et al., Table 6](https://arxiv.org/pdf/2411.15300) alone allows the obstructing value. We do not use the numerical evidence for a gap.

There are positive constants $a_s,a_b,\delta$ such that for the critical spin and a transverse unit bond $B_z=\sigma_z\sigma_{z+e_2}$,
\[
 \begin{split}
        g_r &=a_s r^{-p}(1+O(r^{-\delta})),\\
        \operatorname{Cov}(B_0,B_{r e_1})&=a_b r^{-2E}(1+O(r^{-\delta})).
 \end{split}                                                           \tag{P1}
\]
Consequently $d_r\sim(\sqrt{a_b}/a)r^{-E}$ with $a$ from (Q4). The critical pair in every direction is asymptotic to $a_s |x|^{-p}$ uniformly by [V1](../variation.md), and (Q4) gives the analogous bond result. For $t\downarrow0$, with disordered lengths and susceptibility at $\beta_c-t$ and the plus magnetization at $\beta_c+t$, all four limits
\[
      \lim t^\nu\xi,\quad \lim t^\nu\xi_2,\quad \lim t^{-\beta_{\rm mag}}m_+,
                  \quad\lim t^\gamma\chi                               \tag{P2}
\]
are finite and strictly positive. Indeed $n(t)\sim (a/(t\sqrt{a_b}))^{1/Y}$ in (Q1). The power error in (P1) is asserted for these two **axial** critical observables. No rate in (P2) is required.

This argument uses the infinitesimal translation construction of [Huang, Chapters 17, 33 and 34](https://hexagonmath.org/pdf/2612.02399v2). We use a gradient to make the antisymmetric tensor unnecessary. The second-mode estimate for a centered bond allows us to use the same calculation for the thermal exponent. Read [locality.md](locality.md), [charge.md](charge.md), [channel.md](channel.md), [obstruction.md](obstruction.md) before the following proof.

## P1. A bound on the change of slope

Put $A,C,N,\lambda$ as in D3, so $C(r)\asymp N_r^2$ and $C(r)=r^{-2\lambda+o(1)}$ at integer $r$. Use the spectral continuation in T3. Put
\[
     b_j=2^{3j} q_U(\max(1,\lfloor c_0 2^j\rfloor)),\qquad
     s(r)=r C'(r)/C(r)
\]
for a sufficiently small fixed $c_0>0$, with $U=\operatorname{tr} J$ as in T3. We claim that for some $\delta_0>0$ and all large $n$,
\[
 \sup_{2^n\le r\le r'\le 2^{n+1}}|s(r')-s(r)|
       \le C 2^{-\delta_0 n}+ C\sum_{j\ge0}2^{-\delta_0 |j-n|} b_j.       \tag{P3}
\]
Here the letter $C$ without its argument is an estimate constant. This estimate uses only the **first** bound of (R1), which is independent of P.

First consider integer $r$ and use $l=2^{\lfloor n/2\rfloor}$, $M\ge100\cdot 2^{n+1}$. Let $\chi_L(z)=\chi(z/L)$, with $\chi$ smooth radial, equal to one on the Euclidean unit ball and zero outside radius two. For the two marks $a=0,r e_1$ take the potential
\[
      f(z)=\tfrac12|z|^2\chi_M(z)
               -\sum_a \tfrac12 |z-a|^2\chi_l(z-a).
\]
The centered gradient equals $a$ near each mark and has uniformly bounded first differences. Apply (T5). The centered discrete Hessian of the uncut quadratic is exactly the identity. Thus, apart from the outer cutoff at $M$, the coefficients of $J_{ij}$ are
\[
 \begin{split}
    \delta_{ij}\big(1-\textstyle\sum_a\chi_l(z-a)\big)
                  +\sum_a H_{ij,l}(z-a),\\
 H_{ij,l}(y)=\delta_{ij}\chi_l(y)-\delta_i\delta_j\big(\tfrac12|y|^2\chi_l(y)\big).
 \end{split}                                                           \tag{P4}
\]
Here $\delta_{ij}$ denotes the identity matrix. The $H_{ij,l}$ are bounded independently of $l$, vanish outside $l-2\le|y|\le2l+2$, and depend on $l$ alone.

Throughout we divide pairings with the two marks by $C(r)$. Here are the details of the estimates with this normalization.

1. In any group at clearance comparable to $u\ge c l$ from the marks, a current observable can be truncated in a max cube of radius $c_0u/2$, centered and predicted by its conditional expectation given the boundary at $\lfloor c_0 u\rfloor$. Rounding can be taken inward on the truncated support. For small fixed $c_0$ the other marks are exterior. The cost per insertion before division is $O(e^{-cu})$, by the supremum tails and the Markov property. The resulting variable has norm at most the corresponding $q$ at that radius plus $O(e^{-cu})$, by conditioning on the entire exterior first. All these errors are summable and give $O_N(2^{-nN})$ after division, since even $O(u^3)$ terms per dyadic scale are allowed and $C(r)$ is at least inverse polynomial. Use smaller fixed $c_0$ as needed for the finitely many separation factors below.

2. At $u\gg r$ the marks can both be projected on disjoint small shells of radii comparable with $r$, giving a product bounded by $C N_r^2$ by (A2). Its expectation conditional on the exterior of a cube about both marks at radius comparable with $u$ differs from its mean by at most $C N_r^2(r/u)^k$, by (A7) as in [R1 of response.md](../response.md). Choose this cube short of the predicted current, which is centered. Thus for bounded weights in an outer annulus of radius $u$ the normalized total costs $C_\epsilon u^\epsilon(r/u)^k$ for $J$, by (R1). Let $M\to\infty$ to remove the outer cutoff in (P4), taking $\epsilon<k$. For a trace-only weight the better bound at $u=2^j$ is $C b_j(r/u)^k$, plus the rapid errors. At distances from the closest mark comparable to $r$, use three disjoint predictive shells of radii comparable to $r$ instead, giving $C b_j$ at the finitely many such dyadic scales.

3. For a bounded profile of one tensor entry on an annulus about one mark $a$ at distances comparable with $u\ll r$, pair it first with that mark. More explicitly, sum the predicted entries from step 1 against the profile. Multiply by the conditional mean of $A_a$ on a small disjoint shell about $a$ of radius comparable with $u$. After translation to the origin this gives $X_u$, supported in a fixed multiple of $u$, with norm at most $C_\epsilon N_u u^\epsilon$ for $J$, or $C N_u b_j$ for $U$ at $u=2^j$, up to the rapid errors. This follows by summing the bounds in step 1 over at most $C u^3$ terms and using (A2). We may center $X_u$, since the far mark has mean zero. Its spin parity is the same as that of $A$. All constructions are by translation of fixed choices, independent of the distant mark. Thus (D4), after division by $C(r)$, gives a coefficient independent of $r$ with an error at most
\[
       C_\epsilon u^\epsilon (u/r)^\zeta\quad\text{or}\quad
       C b_j(u/r)^\zeta
\]
respectively, plus rapid errors. The sign in (D4) is opposite at the two ends.

Apply step 3 to $H_{ij,l}$ in (P4), so comparing $r,r'$ in the same dyadic interval cancels the coefficients. The error is $O(2^{-\delta n})$ for some $\delta>0$ by taking $\epsilon<\zeta$. For the remaining trace split the sites according to the dyadic distance $u=2^j\le\min_a|z-a|<2^{j+1}$ to their nearer mark. Where $2^j$ is below a small fixed multiple of $2^n$, the groups are full disjoint annuli with weights $1-\chi_l$ relative to their centres for **both** distances $r,r'$. Again step 3 cancels the coefficient and the error costs $C b_j 2^{-\zeta(n-j)}$. Groups well below $l$ vanish. The other groups are covered by step 2. The error of (T5) is rapid as well. This proves (P3) on the integers.

For real $r\ge2$, the spectral continuation satisfies $r^m |C^{(m)}(r)|\le C_m C(r/2)$ by maximizing $x^m e^{-x/2}$ on the nonnegative line. By monotonicity and (A1), $C(r/2)\le C C(r)$. Hence $|s'(r)|\le C/r$ and interpolation gives (P3).

## P2. Integrating the bound

Under P we have $b_j=O(2^{-\rho j})$ by (R1). Equation (P3) makes the oscillations $O(2^{-\delta n})$ with a possibly smaller positive $\delta$. Telescope and identify the limit $-2\lambda$ of $s$ by the known logarithmic exponent. The integral of $s(r)+2\lambda$ from $r$ to infinity in $d\log r$ is $O(r^{-\delta})$. Thus $\log(C(r)r^{2\lambda})$ tends to a finite real number with that error, proving (P1). In fact just
\[
                   \sum_{j\ge0}(1+j)b_j<\infty                           \tag{P5}
\]
would suffice for positive finite amplitudes in (P1)–(P2) without an error rate. Indeed the sum over $n$ of the right side of (P3) weighted by $1+n$ is then finite, hence its unweighted tails are summable.

## P3. What a weaker estimate gives

**Proved as a separate implication.** The following illustrates the difference between (P5) and an unweighted bound. It is not used for any of the results above. Assume the trace-visit estimate of [Huang, Theorem 43.2 (43.3), with (34.3), (34.37) and (41.1)](https://hexagonmath.org/pdf/2612.02399v2) along convergence to the conformal law, taking the same equivariant choices for (T3) as in that construction, i.e. square truncations with their energy means taken in the original state. One may use square differences and a sufficiently large fixed cube multiple in T2 throughout. More precisely the additional hypothesis needed here is the following inequality for our trace. There are fixed integers $K>1$, $n_0$, numbers $\theta\in(0,1]$ and $C<\infty$, and a sequence $\epsilon_i\to0$ with
\[
 K^{3i}q_U(K^i)\le \epsilon_i,\qquad
       \sum_{i=n}^m\epsilon_i\le C(\epsilon_n^\theta+\epsilon_m^\theta)
                                  \qquad(m\ge n\ge n_0).
\]
This is the content used from that preprint, whose entire proof I have not independently verified. In its notation $d(K^i)$ is the quantity on the left, and a sufficiently late interval stays in the neighbourhood in Theorem 43.2. Its (34.37) and the discount (41.1) give $\epsilon_i\to0$ there.

Send $m\to\infty$. The tails $T_n$ satisfy $T_n\le C(T_n-T_{n+1})^\theta$, hence $T_n=O(n^{-\alpha})$ for some $\alpha>0$. For $\theta=1$ they decrease geometrically. Otherwise with $p_0=1/\theta-1>0$ the increments of $T_n^{-p_0}$ are bounded below by a positive constant by convexity, unless the tail already vanishes. Monotonicity of $q_U$ transfers the same tail bound to $b_j$ by grouping dyadic scales inside successive $K$ intervals. The convolution in (P3) has the same tail order, splitting the input below and above half the starting index. Thus, possibly decreasing $\alpha$ into $(0,1)$,
\[
       s(r)=-2\lambda+O((\log r)^{-\alpha}),\qquad
       \log C(r)=-2\lambda\log r+O((\log r)^{1-\alpha}).
\]
By (Q4), the all-integer inverse and (Q1) the corresponding logarithms in (P2) are $O(|\log t|^{1-\alpha})$ as well. This argument by itself does not show finite amplitudes. For example $\epsilon_n=(1+n)^{-2}$ satisfies the abstract interval inequality with $\theta=1/2$ but has divergent first moment.

**Numerical and finite checks.** [slopes.py](../tests/slopes.py) with [output](../tests/slopes.txt) tests the dyadic convolution on rational data, the discounted-tail inequalities and interpolation and integration on trial Laplace transforms. [charge.py](../tests/charge.py) checks the discrete Hessian and the contact sign. These examples are independent of any measured exponents.

**Gap.** Neither P nor (P5) has been established here for the actual lattice. The possible existence of a marginal scalar matters even in the presence of convergence of all normalized spin moments. The argument therefore leaves unconditional single-power amplitudes open.

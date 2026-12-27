# PC-005690 · Finite-temperature initial conditions in spherical mixed spin glasses

**Partial result.** We establish an obstruction to an exact one-step marginal response at a continuous onset and derive a conditional relation $\nu=s\eta$ between the overlap and energy exponents using a one-step weak reference and hypotheses on the *full limiting response* below the transition. We also note a weak-side lower bound $2\lambda\chi_W$ for $p=2$ in the formally continued equations (1)–(4); because weak-glass marginal stability gives $2\lambda\chi_W\le\sqrt{2\lambda}$ and the equilibrium paramagnet is unstable below $\sqrt{2\lambda}$, this bound gives no information about $T_{cu}$ for the Gibbs protocol in the problem. Establishing the dynamical response hypotheses and determining $T_{cu}$, $\eta$, and $\nu$ remain open.

## Summary

1. The initial-overlap identity of Folena, Franz and Ricci-Tersenghi, our Eq. (5), separates the susceptibility term from the response to early times. We use it at finite time and take the long-time limit **before** varying the initial temperature.
2. For $p=2$, positive non-increasing $C(t,0)$, nonnegative causal response and convergence of the total susceptibility to $\chi_W$ on the weak side imply $T_{cu}^{\rm cont}\ge 2\lambda\chi_W$ for the **formally continued** equations (1)–(4). However, weak-glass marginal stability gives $\chi_W\le 1/\sqrt{2\lambda}$ and hence $2\lambda\chi_W\le\sqrt{2\lambda}$, whereas for $T<\sqrt{2\lambda}$ the equilibrium paramagnet is unstable and (1)–(4) no longer describe a Gibbs start. This bound therefore gives no information about $T_{cu}$ for the Gibbs protocol in the problem.
3. Under the regularity and fixed-time assumptions of Section 2.3, a full marginal step of height $X_{\rm mg}$ with zero response between the initial and aging overlaps must also satisfy (8). As $q_0\downarrow0$ it gives $T\to 0$ for $p\ge3$ and $T\to 2\lambda\chi_W$ for $p=2$. This excludes such a step at a continuous onset above those limits—in particular, at any continuous onset in the paramagnetic Gibbs regime, where $T_{cu}>\sqrt{2\lambda}\ge 2\lambda\chi_W$ for $p=2$.
4. At a continuous onset relative to a one-step weak reference, with marginal radial reaction and unchanged short-time susceptibility, write $h=X_{\rm mg}-X_q$ for the deficit in the full response density, including early times. If $h$ is uniformly bounded on $[q_0,Kq_0]$ for fixed $K>1$ and $\int_{Kq_0}^1 c^{s-1}|h(c)|\,dc=o(q_0^s)$, then $E_W-E=O(q_0^s)$. If also $h\ge0$ on that interval and $\beta_{cu}>X_{\rm mg}$, the gap has a matching positive lower bound of order $q_0^s$. **If both power laws exist**, this gives $\nu=s\eta$. Section 2.4 treats signed deviations and the required memory. The response hypotheses remain unverified for the dynamics.
5. The finite-time calculations in Section 3 test the step and the energy threshold. They distinguish a high-temperature Gibbs start in $(2+3,1/2)$ from a formal continuation of the equations in $(2+5,1/2)$.

## 1. Model, scope and prior results

Let $H_N$ be centered Gaussian on the sphere $\|\sigma\|^2=N$, with covariance $Nf(\sigma\cdot\sigma'/N)$, where $f(c)=\lambda c^p+(1-\lambda)c^s$, $1<p<s$ are integers and $0<\lambda<1$. Draw the initial configuration from the Gibbs law at inverse temperature $\beta=1/T$, quench the bath to zero and follow spherical gradient descent. The dynamical mean-field equations (DMFE) take $N\to\infty$ first. Write $C$ for the two-time spin correlation, $R$ for the causal linear response, $\mu$ for the multiplier enforcing the sphere, and $E(t)$ for the energy per spin.

Set $Q(t)=C(t,0)$, $q=q_0(T)=\lim_{t\to\infty}Q(t)$ and $E(T)=\lim_{t\to\infty}E(t)$. At the upper transition $T_{cu}$ the high-temperature weak glass with $q=0$ and $E=E_W$ gives way upon cooling to a strong glass with $q>0$ and $E<E_W$. The question concerns the temperature dependence of $q$ and $E_W-E$ as $T\uparrow T_{cu}$, after the long-time limit.

We use the paramagnetic initial-condition term of [Lang, Sachdev and Diehl, arXiv:2504.06849v2, Eqs. (7)–(8)](https://arxiv.org/pdf/2504.06849v2#page=3). For $t>v\ge0$ and $K(t,u)=f''(C(t,u))R(t,u)$ they read
$$
\partial_t C(t,v)=-\mu(t)C(t,v)+\int_0^t K(t,u)C(u,v)\,du
+\int_0^v f'(C(t,u))R(v,u)\,du+\beta f'(Q(t))Q(v), \tag{1}
$$
$$
\partial_t R(t,v)=-\mu(t)R(t,v)+\int_v^t K(t,u)R(u,v)\,du, \tag{2}
$$
$$
\mu(t)=\int_0^t [c f''(c)+f'(c)]_{c=C(t,u)}R(t,u)\,du+\beta Q(t) f'(Q(t)), \tag{3}
$$
$$
E(t)=-\int_0^t f'(C(t,u)) R(t,u)\,du-\beta f(Q(t)). \tag{4}
$$
Here $C$ is symmetric, $C(t,t)=1$, $R(v^+,v)=1$ and $R(t,v)=0$ for $t<v$. These equations describe a quench from the equilibrium Gibbs measure only in the paramagnetic phase above the static replica-symmetry-breaking transition $T_c$ ([Folena, Franz and Ricci-Tersenghi, Sec. IV](https://arxiv.org/pdf/1903.01421v3#page=4)); for $p=2$, the paramagnet is locally unstable below $\sqrt{2\lambda}$ ([Crisanti and Leuzzi, Eq. (21)](https://arxiv.org/pdf/cond-mat/0505748#page=4)), so $T_c\ge\sqrt{2\lambda}$. When equilibrium requires a symmetry-broken initial state, continuing (1)–(4) alone does not implement the Gibbs protocol in the question.

We use the random-start results of [Lang, Citro, Leuzzi and Ricci-Tersenghi, arXiv:2608.20623, Eqs. (8)–(13)](https://arxiv.org/pdf/2608.20623#page=2) as weak-glass inputs. Transferring a weak-glass susceptibility or response profile to finite initial $T$ is an assumption. In the one-step (1-RSB) weak glass set
$$
\omega=\sqrt{f''(1)},\qquad a=1/\omega,\qquad
m=X_{\rm mg}=\omega/f'(1)-a,\qquad
\chi_W=a+m,\qquad \mu_W=2\omega,\qquad E_W=-a f'(1)-m.
$$
Here $a$ is the short-time susceptibility. The total susceptibility also includes aging. For $0<\lambda<1$ and $s>p\ge 2$ one has $m>0$. Sections 2.3–2.4 use this one-step reference. More general random-start hierarchies need their own reference profile. The numerical benchmarks of [Citro and Ricci-Tersenghi](https://arxiv.org/abs/2504.12367) and the [DYNAMITE solver](https://arxiv.org/abs/2604.06309) concern finite-time integration. The open question here is the finite-$T$ onset and its singularities.

## 2. Constraints on the transition

### 2.1 Initial response and memory

[Folena, Franz and Ricci-Tersenghi (FFRT), Appendix C](https://arxiv.org/pdf/1903.01421v3#page=14) give the identity
$$
Q(t)=R(t,0)+\beta\int_0^t R(t,u) f'(Q(u))\,du. \tag{5}
$$
Indeed, the difference $D$ of the two sides satisfies $D(0)=0$ and $\dot D(t)=-\mu(t)D(t)+\int_0^t K(t,u)D(u)\,du$ by (1)–(2) and the response jump. Uniqueness on finite intervals for locally bounded kernels gives $D=0$.

Define $\chi_t=\int_0^t R(t,u)\,du$ and
$$
\Delta_{\rm mem}(t)=\beta\int_0^t R(t,u)[f'(Q(u))-f'(Q(t))]\,du . \tag{6}
$$
Then
$$
Q(t)=R(t,0)+\beta\chi_t f'(Q(t))+\Delta_{\rm mem}(t). \tag{7}
$$
At fixed $T$, suppose $\chi_t\to\chi<\infty$ and response is nonnegative. If $R(t,0)\to0$ and the integrated response on every fixed interval $[0,L]$ tends to zero, then $\Delta_{\rm mem}(t)\to0$. The compact part of (6) vanishes by boundedness of $f'$. For $t\ge L$ the remaining absolute contribution is at most $2\beta\chi_t\sup_{u\ge L}|f'(Q(u))-f'(q)|$, which tends to zero as $L$ increases. Hence for $q>0$ under these hypotheses
$$
q=\beta\chi f'(q),\qquad T=\chi\,\frac{f'(q)}q. \tag{8}
$$
This argument needs control of response mass, beyond a pointwise limit alone.

### 2.2 A weak-side bound for $p=2$ in the formally continued equations

This subsection concerns only the **formally continued** integro-differential equations (1)–(4), with onset temperature denoted $T_{cu}^{\rm cont}$. As shown below, the resulting lower bound gives **no information about $T_{cu}$ for the equilibrium Gibbs protocol in the problem**.

For $p=2$ ($f(c)=\lambda c^2+(1-\lambda)c^s$, $s\ge3$, $0<\lambda<1$), consider temperatures on the weak side of (1)–(4) arbitrarily close to $T_{cu}^{\rm cont}$. Assume $Q(t)>0$ is non-increasing to zero, $R(t,u)\ge0$ throughout the history, and $\chi_t\to\chi_W$. Since $f'(c)=2\lambda c+s(1-\lambda)c^{s-1}\ge2\lambda c$ for $c\ge0$, we have $f'(Q(u))\ge 2\lambda Q(u)\ge2\lambda Q(t)$ for $u\le t$. Dividing (5) by $Q(t)$ and dropping the nonnegative term $R(t,0)/Q(t)$ gives $1\ge 2\lambda\beta\chi_t$. Taking $t\to\infty$ first and then $T\downarrow T_{cu}^{\rm cont}$ yields
$$
T_{cu}^{\rm cont}\ \ge\ T_{\rm lin}=2\lambda\chi_W. \tag{9}
$$
This bound need not be the onset temperature of the continued equations.

**Why (9) gives no bound for the Gibbs protocol.** Weak-glass marginal stability implies $\chi_W\le 1/\sqrt{2\lambda}$, and hence
$$
T_{\rm lin}=2\lambda\chi_W\le\sqrt{2\lambda},
$$
for every $(2+s)$ mixture ($s\ge3$, $0<\lambda<1$). In the random-start asymptotic theory of [Lang, Citro, Leuzzi and Ricci-Tersenghi, arXiv:2608.20623, Eqs. (8)–(12) and End Matter Eqs. (A.11), (A.15), (A.18), (A.22)](https://arxiv.org/pdf/2608.20623#page=7), the zero-overlap endpoint equation (A.11) for $\chi_W=a-F[0]$ and $\kappa_W=\omega+H[0]$ gives $\kappa_W\chi_W=1$, while nonnegativity of the zero-overlap stability (replicon) eigenvalue—whose vanishing is the instability/marginality condition (A.15) at $a_1^*=0$—requires $\kappa_W-f''(0)\chi_W\ge0$, i.e., $\chi_W^{-1}-2\lambda\chi_W\ge0$ and therefore $\chi_W\le 1/\sqrt{2\lambda}$. Explicitly across the three $p=2$ weak-glass phases:

- In the one-step (1-RSB) weak glass, which holds for $0<\lambda\le\lambda_{\text{1-1F}}=s/[3(s-2)]$ (covering all $0<\lambda<1$ when $s=3$), $\chi_W=\omega/f'(1)$ satisfies the exact identity
$$
f'(1)^2-2\lambda f''(1)=[2\lambda+s(1-\lambda)]^2-2\lambda[2\lambda+s(s-1)(1-\lambda)]=s(1-\lambda)\big[s-3(s-2)\lambda\big]\ge0,
$$
so $\chi_W\le 1/\sqrt{2\lambda}$, strictly for $\lambda<\lambda_{\text{1-1F}}$ and with equality at the 1-RSB to 1-FRSB instability boundary $\lambda=\lambda_{\text{1-1F}}$.
- In the 1-FRSB ($\lambda_{\text{1-1F}}<\lambda<\lambda_{\text{1F-F}}$) and FRSB ($\lambda\ge\lambda_{\text{1F-F}}$) phases (for $s\ge4$), the continuous branch down to zero overlap satisfies $F[0]=a-1/\sqrt{2\lambda}$, giving $\chi_W=1/\sqrt{2\lambda}$ and $2\lambda\chi_W=\sqrt{2\lambda}$ identically.

Meanwhile, for the equilibrium Gibbs distribution at temperature $T$, the replica-symmetric paramagnetic saddle point ($q=0$) has stability eigenvalue $\Lambda_1=1-\beta^2 f''(0)=1-2\lambda/T^2$ ([Crisanti and Leuzzi, arXiv:cond-mat/0505748, Eq. (21)](https://arxiv.org/pdf/cond-mat/0505748#page=4)). For all $T<\sqrt{2\lambda}$ the paramagnet is locally unstable ($\Lambda_1<0$), equilibrium breaks replica symmetry (so the static transition $T_c$ and dynamical transition $T_d$ satisfy $T_d\ge T_c\ge\sqrt{2\lambda}$), and Eqs. (1)–(4) no longer describe a Gibbs start ([FFRT, Sec. IV](https://arxiv.org/pdf/1903.01421v3#page=4)). Because $2\lambda\chi_W\le\sqrt{2\lambda}\le T_c$, every temperature where (1)–(4) implement the Gibbs protocol already exceeds $2\lambda\chi_W$ automatically, while below $\sqrt{2\lambda}$ Eqs. (1)–(4) no longer represent the Gibbs protocol. Equation (9) therefore gives no information about $T_{cu}$ for the Gibbs protocol in the problem; it applies only as a statement about the formally continued equations (1)–(4).

The table below illustrates $\chi_W\le 1/\sqrt{2\lambda}$ and $T_{\rm lin}\le\sqrt{2\lambda}\le T_c$ across the $p=2$ models in `data/theory_table.json` (with $T_c=T_K$ for discontinuous 1-RSB transitions and $T_c=\sqrt{2\lambda}$ for continuous transitions, cf. [Crisanti and Leuzzi, Sec. II](https://arxiv.org/pdf/cond-mat/0505748#page=5); verified in `verify_revision.py` alongside exact rational checks of the 1-RSB identity):

| $(2+s,\lambda)$ | Weak phase | $\chi_W$ | $1/\sqrt{2\lambda}$ | $T_{\rm lin}=2\lambda\chi_W$ | $\sqrt{2\lambda}$ | $T_c$ |
|---|---|---:|---:|---:|---:|---:|
| $(2+3,0.30)$ | 1-RSB | 0.811441 | 1.290994 | 0.486864 | 0.774597 | 0.918006 |
| $(2+3,0.50)$ | 1-RSB | 0.800000 | 1.000000 | 0.800000 | 1.000000 | 1.018497 |
| $(2+3,0.70)$ | 1-RSB | 0.777763 | 0.845154 | 1.088868 | 1.183216 | 1.183216 |
| $(2+5,0.20)$ | 1-RSB | 0.920384 | 1.581139 | 0.368154 | 0.632456 | 0.694364 |
| $(2+5,0.50)$ | 1-RSB | 0.947607 | 1.000000 | 0.947607 | 1.000000 | 1.000000 |
| $(2+5,0.70)$ | 1-FRSB | 0.845154 | 0.845154 | 1.183216 | 1.183216 | 1.183216 |
| $(2+5,0.95)$ | FRSB | 0.725476 | 0.725476 | 1.378405 | 1.378405 | 1.378405 |

A weak-side power law in time for (1)–(4) would require additional scaling assumptions. If $Q(t)\sim A t^{-\alpha}$, $R(t,0)=o(Q(t))$, the nonlinear convolution with $Q(u)^{s-1}$ is $o(Q(t))$ and $R(t,u)\,du$ in $\theta=u/t$ has limiting measure $a\delta_1+\rho(\theta)d\theta$ with a uniformly negligible $\theta\downarrow0$ tail after weighting by $Q(u)/Q(t)$, (5) gives
$$
1=2\lambda\beta\left[a+\int_0^1\theta^{-\alpha}\rho(\theta)\,d\theta\right]. \tag{10}
$$
This is a conditional statement about decay in time in the weak glass of (1)–(4) (and applies to the Gibbs protocol only for $T>T_c\ge\sqrt{2\lambda}$). It does not determine the strong-side temperature exponent $\eta$.

### 2.3 Fixed earlier times and a response gap

For fixed $T$ with $q>0$, denote the limits at fixed $v$ by $c_\infty(v)=\lim_t C(t,v)$ and $r_\infty(v)=\lim_t R(t,v)$. To keep track of **all** contributions, use the response measure on overlaps
$$
\int g(c)\,dM_t(c)=\int_0^t g(C(t,u))R(t,u)\,du .
$$
Assume $R\ge0$, $0\le C\le1$, weak convergence $M_t\Rightarrow M$, and locally uniform convergence of $C(t,\cdot), R(t,\cdot)$ to continuous limits. Thus $\chi=M([0,1])$ and $\int_0^\infty r_\infty(u)\,du\le\chi$. In the step calculation assume $c_\infty(v)\in[q,C_1]$ and $c_\infty(v)\to C_1$ as $v\to\infty$, with $C_1<1$. Thus $C_1$ is the limiting overlap at the end of the fixed-time sector. If correlations increase with waiting time, the aging density $X(c)$ represents $R(t,u)/\partial_u C(t,u)$ in the change of variables $c=C(t,u)$. The measure definition also keeps track of any atoms.

Under the stated convergence assumptions the compact-interval and tail split in Section 2.1 gives
$$
\Delta_{\rm mem}(\infty)=\beta\int_0^\infty r_\infty(u)[f'(Q(u))-f'(q)]\,du .
$$
In particular, the memory term is constrained by the fixed-time response.

**What the exact step excludes.** For
$$
dM=a\,\delta_1+m\,{\bf1}_{(C_1,1)}(c)\,dc
$$
there is no atom at either end of $[q,C_1]$. For any finite $L$, all $C(t,u)$ with $u\le L$ lie below $C_1+\epsilon$ at sufficiently large $t$. Hence $\limsup_t\int_0^L R(t,u)\,du\le M([0,C_1+\epsilon])=m\epsilon$ for $0<\epsilon<1-C_1$. Sending $\epsilon$ to zero gives $r_\infty\equiv0$, including $r_\infty(0)=0$ by continuity. Section 2.1 gives $\Delta_{\rm mem}(\infty)=0$ and (8). The [supplementary proof](STEP_PROOF.md) also shows how the finite-time response equation controls the endpoint $v=0$ under pointwise overlap bounds. A step fitted only to late aging times would omit any separate early response. Such a fit cannot be substituted as the entire measure in (3)–(4).

**Conditional fixed-time equations.** For clarity, assume also $\mu(t)\to\mu_\infty$ and vanishing first-time derivatives at fixed $v$. Put
$$
\kappa=\mu_\infty-\int f''(c)\,dM(c)
+\int_0^\infty f''(c_\infty(u))r_\infty(u)\,du .
$$
For any bounded measurable $b(u)\to b_\infty$, split $\int_0^t K(t,u)b(u)\,du$ into the constant part and the part weighted by $b-b_\infty$. The former converges by the measure limit. In the latter use local convergence on compact intervals and bound the tail by $\|f''\|_\infty\chi_t\sup_{u\ge L}|b(u)-b_\infty|$. Applying this with $b(u)=R(u,v)$ (zero before $v$) and $b(u)=Q(u)$ gives
$$
\kappa r_\infty(v)=\int_v^\infty f''(c_\infty(u))r_\infty(u)R(u,v)\,du, \tag{11}
$$
$$
\kappa q=\int_0^\infty f''(c_\infty(u))r_\infty(u)Q(u)\,du+\beta f'(q). \tag{12}
$$
The last term in $\kappa$ removes the fixed-time contribution from the integral being subtracted, avoiding double counting.

For a step of arbitrary height $y>0$ with the same $a$, zero response below $C_1$ and $\mu_\infty=2\omega$, (8) and (12) imply $\kappa\chi=1$. Here $\kappa=\omega-y[f'(1)-f'(C_1)]$, $\chi=a+y(1-C_1)$. The positive-height branch gives
$$
\chi=\frac{\omega(1-C_1)}{f'(1)-f'(C_1)},\qquad C_1-q^2=\chi^2 f'(C_1). \tag{13}
$$
For the second equality take (1) first at fixed $v$. The same splitting gives $\kappa c_\infty(v)=\int_0^v f'(c_\infty(u))R(v,u)\,du+\beta f'(q)Q(v)$. As $v\to\infty$ the integral tends to $\chi f'(C_1)$ by the compact-interval argument above. These are the one-step state-following constraints of [FFRT, Appendix D, Eq. (D2)](https://arxiv.org/pdf/1903.01421v3#page=14). This reduction uses the full step assumptions.

### 2.4 Marginality and the order of the energy gap

**The step calculation and its limits.** [FFRT, Sec. VII, Eq. (10) and Appendix E, Eq. (22)](https://arxiv.org/html/1903.01421v3#A5) derive the following balance. Their $(q_{12},q_0,\chi_{\rm mg},y_0)$ are our $(q,C_1,a,m)$. With $\mu_\infty=2\omega$, short-time susceptibility $a$, slope $m$ above $C_1$ and zero response between $q$ and $C_1$, subtracting the weak values in (3)–(4) gives
$$
m C_1 f'(C_1)=\beta q f'(q), \tag{14}
$$
$$
E_W-E(T)=\beta f(q)-m f(C_1). \tag{15}
$$
FFRT also give the energy difference after their Eq. (22), with the opposite sign convention. Their **second** overlap relation $q_{12}=q_{12,\rm SF}\,q_0$ (our $q=q_{\rm cl}C_1$, $q_{\rm cl}=\sqrt{1-f'(1)/f''(1)}$) is an empirical closure based on the susceptibility plots, Appendix E, Eq. (24). In the [PDF](https://arxiv.org/pdf/1903.01421v3#page=16) Eqs. (22) and (24) are (E1) and (E3). We do not impose the second relation.

The full step, with the fixed-time sector specified in Section 2.3, must also satisfy (8). Eliminating $\beta$ between (8) and (14) gives
$$
q^2=m\,\chi(C_1)\,C_1 f'(C_1),\qquad
\chi(C_1)=a+m(1-C_1),\qquad
T=\chi(C_1)\left[p\lambda q^{p-2}+s(1-\lambda)q^{s-2}\right].
$$
Since $\chi(C_1)\ge a>0$ and $c f'(c)$ increases strictly from zero, $q\downarrow0$ forces $C_1\to0$. Therefore $T\to0$ for $p\ge3$ and $T\to2\lambda\chi_W$ for $p=2$. The exact step is inconsistent with a continuous onset above those limits—in particular, for $p=2$ Section 2.2 gives $2\lambda\chi_W\le\sqrt{2\lambda}$, so any continuous onset in the paramagnetic Gibbs regime ($T_{cu}>T_c\ge\sqrt{2\lambda}$) lies above $2\lambda\chi_W$ and excludes this step. Even at equality these necessary conditions do not establish a branch of solutions.

**Allowing response at small overlap.** Retain the convergence assumptions on $M_t$, $C$ and $R$ of Section 2.3, and drop the step and the conditions on $C_1$. Suppose $q\downarrow0$ as $T\uparrow T_{cu}>0$, $\mu_\infty=2\omega$ and the full limiting response has the representation
$$
dM=a\,\delta_1+{\bf1}_{[q,1)}(c)X_q(c)\,dc .
$$
It includes the response at fixed earlier times. Any extra singular mass would have to be included explicitly. No gap, kink position, or identification of a particular value of $c/q$ with the end of fixed-time response is assumed. Define the signed deficit $h_q(c)=m-X_q(c)$, $b=\beta-m$, and for $k=p,s$ set
$$
D_k(q)=\frac{k}{q^k}\int_q^1 c^{k-1}h_q(c)\,dc,\qquad
A_k(q)=q^k[b-D_k(q)].
$$
For a monomial $c^k$ the short-time terms in (4) cancel upon subtracting the weak reference. The remaining contribution to the gap, before multiplication by its mixture weight, is
$$
\beta q^k+k\int_q^1 c^{k-1}X_q(c)\,dc-m
=(\beta-m)q^k-k\int_q^1 c^{k-1}h_q(c)\,dc=A_k.
$$
In (3) it contributes $k$ times that amount to $\mu_\infty-\mu_W$, since $(c(c^k)')'=k^2c^{k-1}$. Thus
$$
\begin{aligned}
E_W-E &= \lambda A_p+(1-\lambda)A_s,\\
0 &= p\lambda A_p+s(1-\lambda)A_s,\\
p(E_W-E) &=(s-p)(1-\lambda)\,q^s[D_s(q)-b].
\end{aligned} \tag{16}
$$
This cancellation keeps the full $s$-moment. Marginality alone fixes neither its sign nor its size.

**Sufficient hypotheses for the ratio.** For some fixed $K>1$ and $H<\infty$, assume
$$
|h_q(c)|\le H\quad(q\le c\le Kq),\qquad
\int_{Kq}^1 c^{s-1}|h_q(c)|\,dc=o(q^s). \tag{17}
$$
The inner integrals give at most $H(K^k-1)$ to $|D_k|$. The outer contributions are $o(1)$ for both $k$, since $c^{k-s}\le(Kq)^{k-s}$ there. Hence $E_W-E=O(q^s)$ and marginality gives $D_p=b+O(q^{s-p})\to b_*=\beta_{cu}-m$, where $\beta_{cu}=1/T_{cu}$.

To see when a lower bound follows, change variables to $z=c/q$. Then
$$
D_s-\frac{s}{p}D_p
=s\int_1^K z^{p-1}(z^{s-p}-1)h_q(qz)\,dz+o(1).
$$
If $b_*>0$ and $h_q\ge0$ on $[q,Kq]$, the integral is nonnegative and $\liminf(D_s-b)\ge(s/p-1)b_*>0$. For a signed change it suffices to assume $\liminf(D_s-D_p)>0$. For example, when $b_*>0$ this still holds if the limsup of the same weighted integral with $h_q$ replaced by $\max(-h_q,0)$, including the factor $s$, is less than $(s/p-1)b_*$. Without control of cancellation the gap can be smaller. Under either positive lower bound,
$$
0<\liminf_{q\downarrow0}\frac{E_W-E}{q^s}
\le\limsup_{q\downarrow0}\frac{E_W-E}{q^s}<\infty . \tag{18}
$$
If $q\sim A(T_{cu}-T)^\eta$ and $E_W-E\sim B(T_{cu}-T)^\nu$ with $A,B,\eta,\nu>0$, (18) requires $\nu=s\eta$. A limiting amplitude would require convergence of the scaled moment. There is no fixed amplitude prediction here.

**Memory is required.** Equation (17) implies $\chi=\chi_W+O(q)$ by bounding $\int_q^1|h_q(c)|\,dc$ the same way. Therefore (7) requires
$$
\frac{r_\infty(0)+\Delta_{\rm mem}(\infty)}{q}
=1-\beta\chi\,\frac{f'(q)}q
\quad\longrightarrow\quad
\begin{cases}
1,&p\ge3,\\
1-2\lambda\chi_W/T_{cu},&p=2 .
\end{cases} \tag{19}
$$
The right side is positive for an onset above the corresponding step limit (which for $p=2$ holds automatically at any onset in the paramagnetic Gibbs regime, since $T_{cu}>T_c\ge\sqrt{2\lambda}\ge2\lambda\chi_W$). A bounded response density can have order-$q$ mass on an overlap interval of width $O(q)$, while its contribution weighted by $c^{s-1}$ is only $O(q^s)$. Condition (17) localizes the *change* of density. Response to early times may extend to larger overlaps.

In fact, for $p\ge3$ one cannot additionally confine all the fixed-time response to $c_\infty(u)\le K' q$ for a fixed $K'$ under the assumptions of (11)–(12). In that case $\int r_\infty\,du=O(q)$ by the measure bound $M([q,K'q])=O(q)$ from (17), applied first on compact time intervals. Also $\int f''\,dM=\omega+m f'(1)+o(1)$, so $\kappa\to\omega-m f'(1)=1/\chi_W>0$. Yet on this support $f''(c_\infty)=O(q^{p-2})$, making the right side of (12) $O(q^{p-1})$ while its left side is asymptotic to $q/\chi_W$. Thus interpreting (17) as a cutoff on early response would reintroduce an inconsistency. We have not shown that a solution of the full equations meets (17)–(18).

### 2.5 Checks of the two calculations

**Exact step.** Let $T_{\rm step}^{\sup}$ denote the supremum allowed by (8) and (14) alone, with $0<q\le C_1<1$. It is an upper bound for this closure. Further DMFE constraints such as (13) can only reduce the admissible set. The last column comes from `step_certificate.py`, which brackets each supremum by a rational witness and a cover of $0\le C_1\le1$ with rational interval bounds. This includes the $C_1\to0$ endpoint missed by a scan with a positive lower cutoff in $q$.

| $(p+s,\lambda)$ | $m$ | $\chi_W$ | $E_W$ | $T$ at $q\to0$ in the step | Bracket for $T_{\rm step}^{\sup}$ |
|---|---:|---:|---:|---:|---:|
| $(2+3,0.50)$ | 0.300000 | 0.800000 | −1.550000 | 0.800000 | (0.968895, 0.968896) |
| $(2+5,0.20)$ | 0.673452 | 0.920384 | −1.759955 | 0.368154 | (0.717333, 0.717334) |
| $(2+5,0.50)$ | 0.646096 | 0.947607 | −1.701385 | 0.947607 | (0.947607, 0.947608) |
| $(3+4,0.50)$ | 0.523810 | 0.857143 | −1.690476 | 0 | (0.798502, 0.798503) |

The estimates in `data/theory_table.json` (legacy field `T_nogo_M1`) come from parameterizing the same two equations by $C_1$ in `theory_exact.py`. The independent enclosures are in `data/step_bounds.json`. The separate `T_fol` field uses FFRT's empirical second relation. Neither calculation selects $T_{cu}$.

**Nonzero response.** To check what (16) can imply, `moment_tests.py` integrates piecewise constant densities using exact rational arithmetic. These are tests of the scalar moment equations only. For example, take $(2+3,1/2)$ and $\beta_*=0.9$. Prescribe $h_q=d$ on $[q,Lq]$ and zero elsewhere, where $d=0.6/(L^2-1)$. Both $L=2$ and $L=3$ give $X_q=m-d>0$ inside and $D_2=0.6$. Solve marginality for $b=(2D_2+3qD_3)/(2+3q)$. In the two cases $D_3$ equals $1.4$ and $1.95$, respectively. The resulting limits of $(E_W-E)/q^3$ are $0.2000$ and $0.3375$ despite the same $\beta_*$. Equation (19) requires the same limiting relative memory $0.28$ for both.

A signed deficit with values $(18-7q)/114$ on $[q,3q)$ and $(-10.8+8q)/114$ on $[3q,4q]$ instead gives $D_2=0.6$, $D_3=0.6+q$. The density stays positive and (17) holds, yet the scalar gap is $q^4/(4+6q)$. This illustrates why non-cancellation matters. `data/moment_tests.json` also includes $(3+4,1/2)$ checks. None of these test densities is asserted to solve (1)–(2).

## 3. Finite-time checks

### 3.1 Integration and benchmarks

`dmfe_fast.cpp` uses a uniform implicit trapezoidal startup to $t=2$, followed by variable-step BDF2 in $\log t$ on a mapped grid in $\theta=u/t$ with spline quadrature and modified Newton iteration. Here $n$ is the number of grid points (the solver argument `N`) and $d$ is the **target** log step (`du`). Rejected steps may reduce the actual step. Neither parameter is the physical spin count. The mapping depends on the requested end time. We use $D(t)$ from (5), printed as `Delta_Volt`, as a consistency check. Small $D$ alone gives no error bound on $E$.

For the pure two-spin random start, write $H=-\sigma^\top J\sigma/2$ with GOE off-diagonal variance $2/N$. The normalized flow is proportional to $e^{tJ}\sigma(0)$. Averaging over the limiting semicircle of radius $2\sqrt2$ gives $Z(t)=I_1(2\sqrt2 t)/(\sqrt2 t)$, with $I_1$ a modified Bessel function. Thus $Q(t)=Z(t)/\sqrt{Z(2t)}$ and $E(t)=-Z'(2t)/(2Z(2t))$. At $t=10^4$ the analytic values are $0.0006887783$ and $-1.41417606$. The `bench_p2_inf` run gives $0.0006882777$ and $-1.41417106$. The energy differs by $5.00\times10^{-6}$ even though (5) reduces to $Q=R(t,0)$ and is satisfied to roundoff.

`dmfe_uniform.cpp` uses a uniform implicit trapezoidal scheme throughout. For $(2+5,1/2)$ at $T=0.96$, $t=20$, the energies at steps $0.05$, $0.025$ and $0.0125$ are $-1.66955910$, $-1.67317325$ and $-1.67408584$ (difference ratio $3.960$), and the corresponding initial overlaps $Q(20)$ are $0.609677$, $0.608545$ and $0.608264$ (difference ratio $4.024$). The second-order extrapolations $(4 E_{0.0125}-E_{0.025})/3=-1.67439003$ and $(4 Q_{0.0125}-Q_{0.025})/3=0.608170$ differ from the mapped result $-1.67440955$ and $0.608165$ ($n=128$, $d=0.04$) by $1.95\times10^{-5}$ and $5.74\times10^{-6}$, respectively. These short-time checks in `data/short/` do not estimate the error at $10^4$ or later.

### 3.2 Resolution and the energy threshold

These are endpoint values at $t=10^4$ and $\lambda=1/2$. The gap column uses the unrounded reference in Section 1. Varying $n$ at fixed $d$ and $d$ at fixed $n$ separates two sensitivity checks.

| $p+s$ | $T$ | $n$ | $d$ | $Q(t)$ | $E(t)$ | $10^4(E_W-E(t))$ | $10^6D(t)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2+3 | 1.06 | 128 | 0.04 | 0.261044 | −1.55090432 | 9.0432 | 5.581 |
| 2+3 | 1.06 | 160 | 0.04 | 0.261174 | −1.55091378 | 9.1378 | 1.379 |
| 2+3 | 1.06 | 192 | 0.04 | 0.261154 | −1.55091839 | 9.1839 | −0.315 |
| 2+3 | 1.06 | 256 | 0.04 | 0.261151 | −1.55092083 | 9.2083 | −1.319 |
| 2+3 | 1.06 | 160 | 0.07 | 0.261207 | −1.55091488 | 9.1488 | −0.691 |
| 2+3 | 1.06 | 160 | 0.035 | 0.261168 | −1.55091420 | 9.1420 | 1.522 |
| 2+3 | 1.06 | 160 | 0.02 | 0.261143 | −1.55091378 | 9.1378 | 2.383 |
| 2+5 | 0.96 | 128 | 0.08 | 0.389115 | −1.70167421 | 2.8877 | 5.203 |
| 2+5 | 0.96 | 128 | 0.04 | 0.389008 | −1.70167194 | 2.8650 | 16.670 |
| 2+5 | 0.96 | 128 | 0.02 | 0.388932 | −1.70166772 | 2.8228 | 22.140 |
| 2+5 | 0.96 | 192 | 0.04 | 0.389225 | −1.70171053 | 3.2508 | −0.313 |
| 2+5 | 0.96 | 256 | 0.04 | 0.389242 | −1.70171478 | 3.2934 | −2.481 |

For $2+3$ and $2+5$ respectively, the $192\to256$ energy changes are $2.45\times10^{-6}$ and $4.25\times10^{-6}$. The step changes $0.035\to0.02$ at $n=160$ for $2+3$ and $0.04\to0.02$ at $n=128$ for $2+5$ shift $E$ by $4.18\times10^{-7}$ and $4.22\times10^{-6}$. The map itself matters. At $2+3$, $n=160$ and $d=0.07$, using the $10^6$ mapping for the run to $10^4$ (Section 3.3) shifts $E$ by $+2.58\times10^{-5}$. These shifts are smaller than the observed deficits. They do not bound all systematic error.

For spherical gradient descent the energy derivative per spin is $-\|\nabla_{\rm sph}H\|^2/N\le0$. Thus an **exact** crossing below $E_W$ at finite time would exclude a weak-glass limit with energy $E_W$. This argument does not measure the limiting overlap.

- **Gibbs example.** In $2+3$ at $\lambda=1/2$, the starting temperature $1.06$ is above $T_d=\sqrt{25/24}\simeq1.02062$. Here $T_d^2=\max_{0\le x\le1}(1-x)f'(x)/x$ from [FFRT, Appendix A, Eq. (A2)](https://arxiv.org/pdf/1903.01421v3#page=10), using the continuous extension at zero. The energy gives evidence of a departure from the weak glass in a regime where the paramagnetic initial term applies and the exact step is excluded by Section 2.5.
- **Continued equations.** In $2+5$ at $\lambda=1/2$, the paramagnet has stability eigenvalue $1-\beta^2 f''(0)=1-1/T^2$ ([Crisanti and Leuzzi, Eq. (21)](https://arxiv.org/pdf/cond-mat/0505748#page=4)). Both the continued-equation bound $T_{\rm lin}=0.947607$ (Section 2.2) and the tested temperature $0.96$ lie below $\sqrt{2\lambda}=1$, where the paramagnet is unstable. For (1)–(4) continued literally, the observed deficit $3.29\times10^{-4}$ is in tension with the reported $0.9230\pm0.0002$ in [Lang, Sachdev and Diehl, Table I](https://arxiv.org/pdf/2504.06849v2#page=4). If the crossing survives discretization, energy is non-increasing and the limit is $E_W$ at and above the onset, it would place that onset above $0.96$ **for the continued equations**. Neither Eq. (9) nor this comparison gives a bound for a symmetry-broken Gibbs start.

### 3.3 Testing the response gap

Use the measured $Q(t)$ in (14) and solve it for $\widehat C_1(t)$. Compute the step estimate $\widehat G(t)=\beta f(Q(t))-m f(\widehat C_1(t))$ from (15). For the first crossing $C(t,u_\times)=\widehat C_1(t)$ define
$$
S(t)=\int_0^{u_\times} R(t,u)\,du,\qquad
M_{\rm rel}(t)=\frac{R(t,0)+\Delta_{\rm mem}(t)}{Q(t)}.
$$
$S$ tests response in the proposed empty interval. $M_{\rm rel}$ weights the history differently and includes the direct response. The numerical value used for (6) is $Q(t)-R(t,0)-\beta\chi_t f'(Q(t))-D(t)$, with $\chi_t=-F(t,0)$ from the spline quadrature in the trace. The profile's cumulative `F` column instead uses trapezoids. For $2+3$ at $10^6$ with $n=160$, these give $\chi_t=0.696416$ and $0.701286$, respectively.

| $p+s$ | $T$ | $t$ | $n$ | $Q(t)$ | $\widehat C_1$ | $S(t)$ | $\Delta_{\rm mem}(t)$ | $M_{\rm rel}$ | $\widehat G$ | $E_W-E(t)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2+3 | 1.06 | $10^4$ | 160 | 0.261207 | 0.426709 | 0.006260 | 0.030221 | 0.11996 | 0.001624 | 0.000915 |
| 2+3 | 1.06 | $10^5$ | 128 | 0.232514 | 0.381834 | 0.006187 | 0.028430 | 0.12605 | 0.001211 | 0.001077 |
| 2+3 | 1.06 | $10^6$ | 160 | 0.216611 | 0.356838 | 0.006292 | 0.027291 | 0.12950 | 0.001011 | 0.001129 |
| 2+5 | 0.96 | $10^4$ | 128 | 0.389008 | 0.471060 | 0.006658 | 0.085601 | 0.24296 | 0.004280 | 0.000286 |
| 2+5 | 0.96 | $10^4$ | 192 | 0.389225 | 0.471299 | 0.006660 | 0.085682 | 0.24307 | 0.004289 | 0.000325 |
| 2+5 | 0.96 | $10^4$ | 256 | 0.389242 | 0.471318 | 0.006661 | 0.085692 | 0.24310 | 0.004290 | 0.000329 |
| 3+4 | 0.835521 | $10^4$ | 128 | 0.329425 | 0.422134 | 0.004888 | 0.151210 | 0.46132 | 0.000423 | −0.000412 |

All rows have $\lambda=1/2$. The $2+3$ runs use $d=0.07$ at $n=160$ and $0.06$ at $n=128$. The others use $d=0.04$. For $2+5$, changing $n$ from 128 to 256 shifts $S$ by less than $3\times10^{-6}$. At 256 points, trapezoidal integration up to the crossing gives $0.006668$ compared with $0.006661$ using splines.

**A fixed interval and a common grid.** The integration window in $S$ moves with $t$. To separate this effect from changes in the grid, we repeated the $2+3$ comparison at $T=1.06$, $n=160$, $d=0.07$ with identical $\theta$ nodes. We held the product of target time and `scale` at $10^6$, changing the mapping of the shorter runs relative to the preceding table. Define $S_1(t)=\int_0^1 R(t,u)\,du$ on a fixed interval of earlier times.

| $t$ | `scale` | $R(t,0)$ | $u_\times$ | $S(t)$ | $S_1(t)$ | $\Delta_{\rm mem}(t)$ |
|---|---:|---:|---:|---:|---:|---:|
| $10^4$ | 100 | 0.0011129 | 9.816 | 0.0062582 | 0.0008857 | 0.0302074 |
| $10^5$ | 10 | 0.0008750 | 13.424 | 0.0061889 | 0.0006946 | 0.0284119 |
| $10^6$ | 1 | 0.0007614 | 16.745 | 0.0062921 | 0.0006035 | 0.0272907 |

Over two decades in $t$, $S$ changes little as $u_\times$ grows, while both $R(t,0)$ and $S_1(t)$ fall. The integral to a moving overlap cutoff cannot establish a nonzero limiting $r_\infty$.

The discrepancy between $\widehat G$ and the observed gap also involves the finite-time deviation from marginality. For the raw measure $M_t$, define
$$
A_{k,t}=\beta Q(t)^k+k\int c^{k-1}\,dM_t(c)-ka-m.
$$
The finite-time counterpart of (16) is $p(E_W-E(t))=\mu(t)-2\omega-(s-p)(1-\lambda)A_{s,t}$. For $2+5$ at $n=256$, the two terms on the right, divided by $p$, are $-0.00182947$ and $+0.00215881$. Dropping the first term would substantially overestimate the gap. The code checks the identity on the raw profiles, then reconstructs the logged energies with the solver's clipping of arguments of $f'$ and $f''$ to $[-1,1]$. The direct effect on this endpoint energy is $2.47\times10^{-9}$. This does not estimate accumulated evolution error.

At $n=160$ in $2+3$ the last printed energy rises by $2.31\times10^{-6}$ between $8.62\times10^5$ and $10^6$, a numerical defect. The $n=128$ long $2+5$ sweeps also have endpoint artifacts, including $|D|\simeq2.03\times10^{-4}$ at $T=0.96$, $t=10^5$. We use the $10^4$ resolution study for the energy comparison. In $3+4$ at $T=0.835521$, $\lambda=1/2$, the `p34_8355_1e5` run still has $Q(10^5)=0.251881$ and $E(10^5)-E_W=9.42\times10^{-5}$. Positive finite-time overlap alone does not distinguish slow decay from a plateau.

## 4. What remains open

The $p=2$ weak-side inequality (9) is a necessary condition only for the formally continued equations (1)–(4); because weak-glass marginal stability gives $\chi_W\le 1/\sqrt{2\lambda}$ and hence $2\lambda\chi_W\le\sqrt{2\lambda}$, below which the equilibrium paramagnet is unstable and (1)–(4) no longer describe a Gibbs start, it gives no information about $T_{cu}$ for the Gibbs protocol in the problem (and even for the continued equations, it gives no selection rule for $T_{cu}$). The moment argument concerns only one-step weak-glass references. It leaves the transient and the distribution of response over overlaps undetermined. The finite-time checks establish neither a nonzero limiting memory nor the weighted tail estimate (17). Non-monotone response profiles, as seen in [Lang, Sachdev and Diehl, Supplemental Fig. S2](https://arxiv.org/pdf/2504.06849v2#page=9), also motivate keeping track of possible sign cancellation. Ratios of fitted exponents cannot verify the hypotheses. The existence and form of the singularities, the individual values of $\eta$ and $\nu$, and their variation with $p,s$ and continuity in $\lambda$ at fixed $p,s$ remain unresolved here.

## 5. Reproduction

Run from the directory containing this file with Python 3, NumPy and SciPy. Integration also requires Bash and a C++17 compiler (`g++`). The default output directory is `repro_out` and can be changed with `OUT_DIR`.

```bash
bash run_all.sh --audit
bash run_all.sh --smoke
bash run_all.sh --short
bash run_all.sh --case p25_096_N256_du04
bash run_all.sh --full
```

`--audit` recalculates the scalar checks and the diagnostics from archived data without integration and verifies every table row against `solution.md`. Use `python3 tables.py` to print the rows. `--smoke` compiles both integrators and runs short tests. `--short` adds uniform-grid refinement. `--case` regenerates a run specified in `cases.tsv`. `--full` runs the main tables and resolution study serially and can take much longer. The revised summary and limits are in `README.md`, and the archived data, precision conventions and other modes are described in `data/README.md`.

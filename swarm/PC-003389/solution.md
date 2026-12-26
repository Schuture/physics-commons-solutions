# Relativistic Finite-Volume Quantization Condition and Integral Equations for Coupled $N\pi$ and $N\pi\pi$ Channels (PC-003389)

## 1. Result and assumptions

This is a **partial result** for PC-003389. In the isospin limit we obtain a candidate coupled quantization condition, Eqs. (5.2)–(5.9), and amplitude equations, Eqs. (6.0a)–(6.7), for $I=1/2$ and $3/2$. The two- and three-particle interactions are unspecified functions. The construction keeps the nucleon spin and allows $N\leftrightarrow N\pi$ vertices. The nested equations determine the $N\pi$ elastic amplitude, both transitions and the connected $N\pi\pi$ amplitude. Section 6.3 gives a conditional optical-theorem argument and Sec. 9.2 tests the spectator sums in a discrete model. No continuum numerical solution is assumed.

The box is cubic and periodic with side $L$, total momentum $P=(E,\bm P)$, $\bm P\in(2\pi/L)\mathbb Z^3$ and $E^\star=\sqrt{E^2-\bm P^2}$. Use natural units. Take a local relativistic low-energy field theory with stable spin-$1/2$ nucleons and pseudoscalar pions, exact isospin and baryon number, parity and time reversal, and strong-interaction $G$ parity in the meson sector. Assume $M_N>3M_\pi$, no additional stable pair bound state furnishing an open channel (in particular no stable $\Delta$), and
$$
 M_N+M_\pi<E^\star<E_{\rm top}
 =\min(M_N+3M_\pi,M_N+M_\eta,M_\Lambda+M_K,M_\Sigma+M_K,3M_N).
$$
The target region is $M_N+2M_\pi<E^\star<E_{\rm top}$. In the $I=1/2$ sector the positive-parity channel includes $P_{11}$. The one-nucleon state is below the window but can be exchanged internally.

We use the relativistic field theory (RFT) separation of on-shell propagation from principal-value (PV) kernels, with the following qualifications.

* The only unsuppressed sum-minus-integral differences are assumed to come from the displayed two- and three-body cuts. This requires smooth pole-subtracted functions, including the subthreshold continuation on the cutoff support, and a consistent modified PV prescription without unhandled pair $K$ poles in the integral sewings. Sections 3–4 address specific obstructions. We have not established that assumption for every higher-loop graph.
* The quantization condition retains the power-law volume effects. It has the requested exponential accuracy **if** the discarded remainders obey the RFT exponential estimate at fixed energy. Smooth compact switching alone yields suppression faster than any inverse power for sufficiently regular summands, without giving a particular exponential rate. In particular we do not infer an $e^{-M_\pi L}$ bound from the cutoff test. See Sec. 8.
* Use the same prescription for the spectrum and amplitudes. In our convention the determinant has $1+\mathcal F\mathcal K$, and the open two-body inverse amplitude contains $\rho_2=-i q_2^\star/(8\pi E^\star)$.

Define $E_{\min}=\sqrt{M_N^2+2M_\pi^2}+M_\pi$. With the chosen cutoffs the three-body sector drops out below $E_{\min}$, giving spinful elastic Lüscher quantization. Between $E_{\min}$ and $M_N+2M_\pi$ the closed three-body sector can already contribute. Its elimination gives the elastic matching constraint (6.5). The positive safety margin can postpone the actual turn-on within that interval.

To use the condition, supply the pair amplitudes in the convention of (6.0a,b) and the four coupled kernels of (5.3) in the same subtraction scheme. The argument $E^\star$ in (5.2) suppresses the external momenta and spin labels. Evaluate the projections (5.6)–(5.9) at the allowed box momenta for the determinant. Use the same functions at continuous momenta in (6.1)–(6.4) for scattering.

---

## 2. Relation to the open problem

[HRS] develops the spinful $N\pi\pi$ formalism at maximal isospin. Its nonmaximal-isospin three-body blocks omit the coupling to $N\pi$ [HRS, App. A.5]. [Wu et al.] construct a phenomenological unitary Roper amplitude. Here the object of interest is the map from box energies to **coupled**, cutoff-dependent kernels and from these kernels to the scattering amplitudes, without selecting a parametrization. The numerical trial interactions in Sec. 9 are only diagnostics.

The $N\pi$ channel is explicit. Extracting it solely as a bound-state pole inside $N\pi\pi$ would require continuation past the $u$-channel left-hand branch point at $M_N^2+2M_\pi^2$ discussed by [HRS]. We instead combine the treatment of number-changing vertices in the scalar construction [BHS], the coupled-block organization in [RS], and the spin and isospin conventions of [HRS]. Sections 3.4 and 5.2 detail how these steps fit together. The nucleon pole stays outside the support of the three-body pair projections.


---

## 3. Dirac On-Shell Renormalization, Class 2PI+, and the $s$-Channel Nucleon

### 3.1 Single-Nucleon Self-Energy and Arbitrary Self-Energy Chains
In the kinematic window $E^\star < M_N + 3M_\pi$, the pion self-energy receives no two-particle cut ($\pi\to\pi\pi$ is forbidden by $G$-parity). Its lowest cuts are $\pi\to 3\pi$ (giving $N+3\pi$ at $M_N + 3M_\pi$) and $\pi\to N\bar N$ (at $3M_N > M_N + 3M_\pi$). Thus **only the nucleon propagator** carries a two-particle self-energy ($N \to N\pi \to N$) that opens a three-particle $N\pi\pi$ cut below $M_N + 3M_\pi$.

Use $S_0(p)=i(\not p+M_N)/(p^2-M_N^2+i\epsilon)$. A parity-conserving renormalized insertion, with label $i$ including the choice of irreducibility class or an explicit subtracted bubble, has the form
$$
-i\Sigma_i(p) = -i\big[A_i(p^2)\not p + B_i(p^2) M_N \mathbf{1}_4\big].
$$
We allocate mass and field counterterms order by order to each class, with their sum giving the ordinary on-shell subtractions. For the infinite-volume insertion these are
$$
A_i(M_N^2) + B_i(M_N^2) = 0, \qquad A_i(M_N^2) + 2M_N^2\big[A_i'(M_N^2) + B_i'(M_N^2)\big] = 0. \tag{3.1}
$$
Set $\delta=p^2-M_N^2$ and use $(\not p-M_N)(\not p+M_N)=\delta$. Writing $\Sigma_i=A_i(\not p-M_N)+(A_i+B_i)M_N$ gives
$$
(\not p + M_N)\Sigma_i(p)(\not p + M_N) = \big[A_i(p^2) + B_i(p^2)\big] M_N (\not p + M_N)^2 + A_i(p^2)\delta(\not p + M_N).
$$
Notice $(\not p + M_N)^2 = 2M_N(\not p + M_N) + \delta$, so
$$
(\not p + M_N)\Sigma_i(p)(\not p + M_N) = \Big\{2M_N^2[A_i(p^2)+B_i(p^2)] + \delta A_i(p^2)\Big\}(\not p + M_N) + \delta M_N [A_i(p^2)+B_i(p^2)].
$$
Substituting $A_i(p^2) + B_i(p^2) = (A_i'+B_i')\delta + \mathcal{O}(\delta^2)$ and applying the second condition in Eq. (3.1), the $\mathcal{O}(\delta)$ coefficient of $(\not p + M_N)$ vanishes identically. Thus
$$
(\not p + M_N)\Sigma_i(p)(\not p + M_N) = \mathcal{O}\big((p^2 - M_N^2)^2\big). \tag{3.2}
$$
For a chain, use the local spectral projectors $\Lambda_\pm=(1\pm\not p/\sqrt{p^2})/2$ near $p^2=M_N^2$ on the positive square-root branch. The propagator eigenvalues are $i/(\pm\sqrt{p^2}-M_N)$, and $\Sigma_i$ has eigenvalues $\pm\sqrt{p^2} A_i+M_N B_i$. By (3.1) the $+$ self-energy eigenvalue is $O(\delta^2)$. In the $-$ sector even the propagator is regular. Thus for $n\ge1$,
$$
 S_0\prod_{j=1}^n(-i\Sigma_{i_j}S_0)
 = \Lambda_+ O(\delta^{n-1})+\Lambda_- O(1).
 \tag{3.3}
$$
This argument uses $p^2$ and applies near either energy pole. Regular propagator dressings satisfying the same subtractions preserve the conclusion. In the CMF of $p = (W, \bm 0)$, the positive-energy component $\sigma_+(W) = W A_i(W^2) + M_N B_i(W^2)$ has a double zero at $W = M_N$ with quadratic coefficient
$$
c_2 = 4M_N^3 a_2 + 4M_N^3 b_2 + 2M_N a_1 - \frac{a_0}{2M_N},
$$
where $A_i = a_0 + a_1\delta + a_2\delta^2 + \cdots$ and $B_i = b_0 + b_1\delta + b_2\delta^2 + \cdots$ subject to Eq. (3.1). Both Eq. (3.2) and the $n=2$ divisibility of the $4\times 4$ Dirac numerator by $(p^2 - M_N^2)^3$ are verified symbolically in SymPy with exact zero remainder (`verify_algebra_and_spin.py` `[2]`).

### 3.2 Free Dirac Propagator Partial Fraction (No Instantaneous Term)
For any momentum $p = (p^0, \bm p)$ with $\omega_N(\bm p) = \sqrt{\bm p^2 + M_N^2}$,
$$
\frac{i(\not p + M_N)}{p^2 - M_N^2 + i\epsilon} = \frac{i}{2\omega_N(\bm p)}\left[\frac{\not p_+ + M_N}{p^0 - \omega_N(\bm p) + i\epsilon} + \frac{\not p_- + M_N}{-p^0 - \omega_N(\bm p) + i\epsilon}\right], \tag{3.4}
$$
where $p_\pm^\mu = (\pm\omega_N(\bm p), \bm p)$ are on shell ($p_\pm^2 = M_N^2$). Equation (3.4) uses the distributional $\epsilon\to0^+$ limit on both sides. Because the numerator is linear in $p^0$ and the denominator is quadratic in $p^0$, there is **zero** instantaneous contact term (verified identically as a $4\times 4$ matrix in SymPy). Momentum dependence in the vertices, for example in a pseudovector $N\pi N$ coupling, can generate terms polynomial in the loop energy. These give contact terms in time and are included in the smooth time-ordered perturbation theory (TOPT) vertices [BHS, App. B].

### 3.3 The two roles of a single nucleon

**Total momentum.** In the window $E^\star>M_N+M_\pi$ the pole denominator obeys $P^2-M_N^2>2M_N M_\pi+M_\pi^2$. In the $I=1/2$ sector one may have a sequence $\Gamma_{a1}S_N^{\rm 3PI}(P)\Gamma_{1b}$ for **each** $a,b\in\{2,3\}$. Here the single line is irreducible through *both* the two- and three-particle cuts. For example, an $N\pi$ bubble on a line carrying $P$ must be exposed as a two-cut. Absorbing a fully dressed propagator with such a cut into a smooth vertex would lose its volume dependence. Contract just the 3PI line and its adjacent vertices at the Feynman level, before time ordering, as in [BHS, App. B.3]. This effective vertex can depend on $P$. It preserves the Dirac contraction and need not be a polynomial. The $I=3/2$ projection kills this total-channel one-nucleon contribution.

In the CM frame $\not P+M_N=(E^\star+M_N)(1+\gamma^0)/2+(M_N-E^\star)(1-\gamma^0)/2$. The positive-energy pole has $J^P=1/2^+$, hence the $P_{11}$ coupling to $N\pi$. The spinor example in Sec. 9.1 tests this selection rule. It does not locate a pole by analytically continuing a fitted elastic $K$ matrix.

**Pair momentum.** In a three-cut with a pion of momentum $\bm p$ as spectator, the pair invariant $\sigma_\pi(\bm p)$ must exceed $\sigma_\pi^{\min,\rm mod}\ge M_N^2+2M_\pi^2$ on the support of $H_\pi^{\rm mod}$. Thus a single $N$ with momentum $P-p$ is away from its pole and $H_2^{(N\pi)}(\bm P-\bm p)=0$. The corresponding exchange contributes to the $N\pi$ pair kernel. Neither the support condition nor a nucleon pole in a propagator implies a zero of an extrapolated $K^{-1}$ at $M_N$. Below threshold the pole condition would involve the real continuation of phase space as well, and the left-hand cut limits that continuation.

### 3.4 Partial reduction of class 2PI+

Use [BHS, App. B.1–B.7] with the following replacements. A line that occurs only in cuts with at least three particles may be fully dressed. On a two-cut use 2PI dressing, keeping any additional two-particle-reducible self-energy explicit. On a one-cut the dressing is 3PI as above. External legs are amputated. The subtractions in Eq. (3.1) apply to each grouped insertion together with its counterterms.

1. **Which graphs.** Class 2PI+ means graphs with at least one *explicit two-particle-reducible* self-energy on a 2PI-dressed line in a two-body loop [BHS, Fig. 9]. A 2PI dressing alone does not qualify. Here the insertion is on the nucleon, for example $N\to N\pi\to N$ with an outer spectator pion. This classification concerns internal loops, irrespective of the two external channel labels. The pion has no analogous two-pion decay.
2. **Before TOPT.** For each such outer $N(\bm k)\pi(\bm P-\bm k)$ loop insert $1=H_2(\bm k)+(1-H_2(\bm k))$ **once**, even for a chain of insertions on that line [BHS, (B3)]. Independent loops get separate splits. On the $H_2$ term the spectator is shared with every possible inner three-cut. By Sec. 4.2,
   $$
   H_2(\bm k)\,H_3(\bm a,\bm k-\bm a,\bm P-\bm k)=0 .
   $$
   The cutoff acts on the outer momentum. The inner momentum $\bm a$ remains integrated over its whole domain. Since $H_3=1$ at a physical three-cut, the inner sums have no such on-shell pole here. Under the smooth-remainder assumption of Sec. 1 replace them by integrals. Now Eqs. (3.1)–(3.3) cancel the outer nucleon poles, replacing [BHS, (B4)]. Shrink this chain into a regular vertex including its $H_2$ factor. Applying the cancellation to a single time ordering would omit contributions required by on-shell renormalization.
3. **Surviving pieces.** Keep the $1-H_2$ terms through time ordering. The flat zero of this factor removes repeated outer two-cut poles. The inner three-cut can survive. Split that cut with $1=H_3+(1-H_3)$ [BHS, (B6)]. For the shared momentum $(1-H_2)H_3=H_3$. For example the time ordering in [BHS, Fig. 14(a)] gives a contribution $B_{23}C_3^H B_{32}$ and an integrated contribution to $B_{22}$, with $C_3^H$ the regulated three-cut. No fraction of $1-H_2$ is assigned arbitrarily to either mixed vertex. The term with both complements is smooth at these cuts. Apply the ordinary cut splits to the remaining, unmarked loops. On a positive-energy nucleon cut insert $\not p_++M_N=\sum_s u(\bm p,s)\bar u(\bm p,s)$ with the $1/(2\omega_N)$ of Eq. (3.4). This passes one lab spin through the cut.
4. **Rejoining.** Separating a time ordering at each retained cut and summing the fragments gives the iteration of the same amputated kernels at every position [BHS, (B7)–(B14)]. A disconnected $2\leftrightarrow3$ transition would leave a common spectator between adjacent regulated two- and three-cuts and is killed by $H_2H_3=0$, also for an on-shell external state. Connected mixed kernels remain. In $33$ a spectator delta times a two-body interaction **does** survive. Include these terms to make the iteration uniform, then subtract the purely spectator-disconnected series when defining the connected amplitude. In Sec. 5.2 these two operations give $B$ and the subtraction $M$ respectively. The symbol $B$ there denotes the on-shell spectator-diagonal pair matrix, distinct from the diagram kernels $B_{ab}$ here.

In this argument factors $1-H_2$ that remain after the shared-spectator reductions belong to integrated loops. Virtual lower-multiplicity states can occur inside the kernels. Neither the reduction nor the later symmetrization sets the mixed blocks to zero.

---

## 4. Support of the cutoffs and selected subthreshold tests

### 4.1 A smooth lower boundary

Write $M=M_N$, $m=M_\pi$, $W=E^\star$ in this section. With spectator $X$ put
$$
 \sigma_X(\bm p)=(P-p)^2,\quad p=(\omega_X(\bm p),\bm p),\qquad
 s_0=M^2+2m^2,\quad s_t=(M+m)^2 .
$$
For a pion spectator the lower boundary must avoid the left-hand cut starting at $s_0$. There is a further restriction from [HRS, App. B]. In **their** labeling $(1,2,3)=(\pi,N,\pi)$ take a real pion 1, with $s=M_{23}^2=\sigma_\pi<s_t$. In the pair rest frame the relative momentum is imaginary. For the orthogonal configuration of [HRS] the pion-3 energy in the total CM is $(W-\omega_1)(s+m^2-M^2)/(2s)$, with $\omega_1=(W^2+m^2-s)/(2W)$. At other real directions this gives the real part of that energy. It follows that
$$
 u(s,W)=\mathrm{Re}\,M_{12}^2
 =\frac{W^2+M^2+2m^2-s}{2}
   +\frac{(W^2-m^2)(M^2-m^2)}{2s}.
$$
It decreases strictly with positive $s$ and increases with $W$. Let $s_L(W)$ be the positive root of $u=(M+2m)^2$ even when it lies below $s_0$. With $t=W^2+M^2+2m^2-2(M+2m)^2$ it is
$$
 s_L=\frac{t+\sqrt{t^2+4(W^2-m^2)(M^2-m^2)}}{2}.
$$
Since $(M+2m)^2-u(s_t,M+3m)=3m^3/(M+m)>0$, both gaps $a=s_t-s_0$, $c=s_t-s_L$ are positive throughout the window. To avoid a kink in $W$ at the crossover, use
$$
 g=(a^{-32}+c^{-32})^{-1/32},\qquad
 \sigma_\pi^{\min,\rm mod}=s_t-(1-\delta_s)g,\qquad \delta_s=0.05 .
 \tag{4.1}
$$
Indeed $2^{-1/32}\min(a,c)\le g\le\min(a,c)$, so this is a smooth upper envelope of the two lower bounds with a positive margin below $s_t$. The integer 32 is a scheme choice. It keeps the gap close to that for the sharp maximum with the same safety fraction. For the nucleon spectator choose
$$
 \sigma_N^{\min,2+3}=\tfrac52 m^2,\qquad
 \sigma_N^{\rm th}=4m^2,\qquad \sigma_\pi^{\rm th}=s_t .
 \tag{4.2}
$$
Use the smooth function $J(x)=\exp[-x^{-1}\exp(-(1-x)^{-1})]$ for $0<x<1$, extended by zero for $x\le0$ and one for $x\ge1$. Abbreviate the two lower bounds as $s_X$. With $\epsilon_H\ge 0$ define
$$
 \begin{aligned}
 H_X(\bm p)&=J\left((1+\epsilon_H)
         \frac{\sigma_X(\bm p)-s_X}{\sigma_X^{\rm th}-s_X}\right),\\
 H_3^{(N\pi\pi)}(\bm p_N,\bm p_{\pi_1},\bm p_{\pi_2})
 &=H_N(\bm p_N)H_\pi(\bm p_{\pi_1})H_\pi(\bm p_{\pi_2}) .
 \end{aligned}\tag{4.3}
$$
Here $H_N=H_N^{2+3}$ and $H_\pi=H_\pi^{\rm mod}$. For the two-cut take $\bm k$ to be the nucleon momentum and put
$$
 H_2^{(N\pi)}(\bm k)=
 J\left(\frac{s_N-\sigma_N(\bm k)}{s_N-m^2}\right)
 J\left(\frac{s_\pi-\sigma_\pi(\bm P-\bm k)}{s_\pi-M^2}\right) .
 \tag{4.4}
$$

### 4.2 Non-overlap, normalization and the elastic limit

When $E=\omega_N(\bm k)+\omega_\pi(\bm P-\bm k)$ the two arguments in (4.4) are one. The three-particle shell has $\sigma_X\ge\sigma_X^{\rm th}$ for all spectators and $H_3=1$. If a real shared momentum has $H_X>0$, it has $\sigma_X>s_X$. The corresponding factor of (4.4) is then zero, for **either** species. Thus $H_2H_3=0$ for every shared momentum. Varying $\epsilon_H$ changes where $H_X$ reaches one and leaves its lower boundary fixed. The functions have flat endpoints, which also removes poles of higher finite order when multiplying by $1-H_2$ at a two-cut. $H_2$ tends to one at very large momentum. A separate UV prescription is needed as in (5.7).

For real on-shell spectators $\sigma_X\le(W-M_X)^2$. At $W\le E_{\min}$ we have $\sigma_\pi\le s_0$ and
$$
 \sigma_N\le (\sqrt{M^2+2m^2}-M+m)^2
 < m^2(1+m/M)^2<16m^2/9<s_N .
$$
Thus **both** spectator factors vanish, including in the single-spectator $F$'s of Sec. 5. The active three-particle space is empty, which leaves the elastic condition with the two-particle block alone.

For a numerical check, [1] in `verify_cutoffs_and_unitarity.py` uses 80 energies from $E_{\min}+10^{-4}m$ to $E_{\max}-10^{-4}m$, with $E_{\max}=M+3m$, and 200 nucleon and 300 pion momenta at each energy, $\epsilon_H=0$. The table uses the [HRS] labels above. The two gaps are $(s_t-s_\pi)/m^2$ and $(s_\pi-M^2)/m^2$. The excesses are $(M_{12}-M-2m)/m$ and $(M_{13}-4m)/m$ in the orthogonal configuration. The overlap is the maximum product of the two conflicting factors. The maximum residual on reinserting $s_L$ into the energy formulas, in units of $m^2$, is $2.28\times10^{-14}$.

| Masses $M,m$ in GeV | $m/M$ | $E_{\min}$ [GeV] | $E_{\max}$ [GeV] | Min gap 1 | Min gap 2 | Max excess 12 | Max excess 13 | Overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Physical, 0.93892, 0.13957 | 0.1486 | 1.0990 | 1.3576 | 0.342 | 2.623 | $-0.0042$ | $-1.4741$ | 0 |
| HRS App. B, 1.000, 0.200 | 0.2000 | 1.2392 | 1.6000 | 0.437 | 2.450 | $-0.0059$ | $-1.4518$ | 0 |
| HRS Sec. 5, 1.100, 0.300 | 0.2727 | 1.4790 | 2.0000 | 0.563 | 2.317 | $-0.0098$ | $-1.4227$ | 0 |
| Heavy pion, 1.000, 0.320 | 0.3200 | 1.4176 | 1.9600 | 0.643 | 2.263 | $-0.0071$ | $-1.4070$ | 0 |

### 4.3 Ten two-versus-three partitions

Return to the ordering used for the kernels, $N(k_1)\pi(k_2)\leftarrow\pi(p_1)\pi(p_2)N(p_3)$. Take the **two-body** momenta $k_1,k_2$ real and on shell. On the three-body side allow real momenta or the following pair continuation. For a real spectator $p_i$ with $s=(P-p_i)^2\ge s_X$ below pair threshold, boost a purely imaginary relative momentum along a real unit vector in the pair CM. Then
$$
 \mathrm{Re}\,p_j=\frac{\omega_j^\star}{\sqrt s}(P-p_i),\qquad
 \omega_j^\star=\frac{s+M_j^2-M_k^2}{2\sqrt s},\qquad p_j^2=M_j^2.
$$
The ten choices of two legs give the following checks on $v=\mathrm{Re}\,q^2$. We list the nucleon or pion pole and specific higher thresholds that must be avoided in the corresponding variables. Elastic pair cuts to be iterated explicitly are excluded from this list.

| Partition | $q$ | Test |
|---|---|---|
| P1 | $P$ | $v>M^2$ |
| P2, P3 | $k_1-p_i$, $i=1,2$ | $v<M^2$ |
| P4 | $k_1-p_3$ | $v<m^2$ |
| P5, P6 | $k_2-p_i$, $i=1,2$ | $v<4m^2$ |
| P7 | $p_3-k_2$ | $v<M^2$ |
| P8 | $p_1+p_2$ | $v<16m^2$ |
| P9, P10 | $p_i+p_3$, $i=1,2$ | $M^2<v<(M+2m)^2$ |

Here are bounds for these particular tests. Use $a\cdot b\ge\sqrt{a^2 b^2}$ on future timelike real vectors. For real three-particle momenta this bounds every crossed difference by the squared mass difference, while a direct pair mass lies between its threshold and $W$ minus the spectator mass. P1 holds throughout. For continued momenta proceed as follows.

* For P2, P3 the distance from $M^2$ is $2k_1\cdot\mathrm{Re}\,p_i-m^2$. With a real nucleon spectator this is at least $M\sqrt s-m^2>0$. If the other pion is real, the continued pion has $\omega_\pi^\star\ge3m^2/(2\sqrt{s_0})$ by monotonicity, so the distance is at least $m^2(3M/\sqrt{s_0}-1)>0$. For P5, P6 the distance from $4m^2$ is $2m^2+2k_2\cdot\mathrm{Re}\,p_i>0$.
* For P4 with a real pion spectator and $w=\sqrt s>M$,
  $$
   m^2-v\ge m^2-2M^2+2M\omega_N^\star
   =\frac{(w-M)[M(w-M)+m^2]}{w}>0 .
  $$
  With the physical masses the right side at $s=s_0$ is $0.0425\,m^2$. For P7, $M^2-v\ge 2m\sqrt{M^2-m^2}-m^2>0$ since $\omega_N^\star\ge\sqrt{M^2-m^2}$.
* For P8 with real nucleon spectator $v=s<4m^2$. With real pion spectator put $D=M^2-m^2$, $B=W^2-m^2$. Then $v=2m^2+(s-D)(B-s)/(2s)\le 2m^2+(\sqrt B-\sqrt D)^2/2<16m^2$, since $\sqrt B-\sqrt D<3m+m^2/(M+\sqrt D)<10m/3$.
* For P9, P10 with real nucleon spectator $v=M^2+m^2+p_3\cdot(P-p_3)=(W^2+M^2+2m^2-s)/2$. This exceeds $M^2$ and lies below $(M+2m)^2$ by at least $Mm-m^2/4$ using $s\ge 5m^2/2$. With a real pion spectator one invariant is $s\in[s_\pi,s_t)$, the other is $u(s,W)$ in Sec. 4.1. Its upper bound follows from (4.1), its lower bound from positivity of $p_i\cdot\mathrm{Re}\,p_3$ for the real pion $i$.

Test [2] samples 50 energies over the interval in Sec. 4.2 and up to 50 real spectator momenta per choice and energy, including the closure of the cutoff support. It skips inaccessible pairs, takes the extremal real dot products over angles for each test separately, and includes both pion labelings. These are **grid minima** of the indicated margins in units of $m^2$. For a two-sided test the smaller distance is shown.

| Mass set | P1 | P2, P3 | P4 | P5, P6 | P7 | P8 | P9, P10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Physical | 17.947 | 2.524 | 0.110 | 2.613 | 14.586 | 9.641 | 0.0196 |
| HRS App. B | 14.311 | 2.297 | 0.167 | 2.785 | 10.703 | 9.501 | 0.0252 |
| HRS Sec. 5 | 11.565 | 2.075 | 0.260 | 3.015 | 7.635 | 9.374 | 0.0327 |

These bounds concern the listed variables with one real spectator. They do not exclude other singularities of subdiagrams, for example simultaneous pinches at higher loop order.

---

## 5. Coupled-channel quantization condition

### 5.1 Flavor and spectator conventions

Fix $I_z=+1/2$. In the two-body charge order $(p\pi^0,n\pi^+)$ the rotation to $I=3/2,1/2$ is
$$
 C_2=\begin{pmatrix}\sqrt{2/3}&\sqrt{1/3}\\-\sqrt{1/3}&\sqrt{2/3}\end{pmatrix}.
 \tag{5.1}
$$
The phases here use Clebsch–Gordan coupling order $(\pi,N)$ for the external two-body state. For three particles use [HRS, (A.3)–(A.6)]. There are five ordered charge assignments for $(\pi_1,\pi_2,N)$ with this $I_z$. They give five slots with a nucleon spectator (using even and odd charge combinations) and five with a specified pion spectator. The second pion assignment in a physical amplitude will be evaluated by permutation. In each isospin block write $N_t=[(\pi_1\pi_2)_t N]_I$ and $\pi_a=[(N\pi_2)_a\pi_1]_I$. The ten three-particle slots and the two-particle slots decompose as follows.

| $I$ | Two-particle slot | Three-particle slots, in order |
|---|---|---|
| $5/2$ | absent | $N_2,\pi_{3/2}$ |
| $3/2$ | $[N\pi]_{3/2}$ | $N_2,N_1,\pi_{3/2},\pi_{1/2}$ |
| $1/2$ | $[N\pi]_{1/2}$ | $N_1,N_0,\pi_{3/2},\pi_{1/2}$ |

For example, let $m_1,m_2,n$ denote the pion and nucleon isospin components and use real Condon–Shortley coefficients. On the five product states form rows
$$
 \begin{aligned}
 N_t(m_1,m_2,n)
 &=\langle 1m_1,1m_2\mid t,m_1+m_2\rangle
   \langle t,m_1+m_2,\tfrac12 n\mid I,\tfrac12\rangle,\\
 \pi_a(m_1,m_2,n)
 &=\langle\tfrac12 n,1m_2\mid a,n+m_2\rangle
   \langle a,n+m_2,1m_1\mid I,\tfrac12\rangle .
 \end{aligned}
$$
Overlaps with the corresponding charge rows give $C_{10}$. The recoupling coefficients used below are $N_t\pi_a^{\mathsf T}$ (row times transpose), with $t$ even for $S$ and odd for $A$. Exchanging the pions gives $(-1)^t$ in this overlap. Spin labels do not participate in the rotation.

Bose symmetry restricts $N_{0,2}$ to even $\ell$ and $N_1$ to odd $\ell$. Write $\mathbb P_\ell=(-1)^\ell$, $\mathbb P_e=(1+\mathbb P_\ell)/2$, $\mathbb P_o=(1-\mathbb P_\ell)/2$ in angular momentum space. We keep their order relative to switches that mix orbital parities. Test [1] in `verify_algebra_and_spin.py` constructs the rotations from the product states, checks the charge-basis matrices symbolically, and verifies that the $N\pi$ transition has zero projection on $I=5/2$ for an isospin-invariant input.

### 5.2 From TOPT to the symmetric kernels

Fix $I=1/2$ or $3/2$ and put the outgoing channel first. We use [BHS] for the reduction in Sec. 3.4, [RS, (D.14)–(D.33)] for the two-channel organization, [BS, (96)–(114), Apps. C,D] and [DS, App. G] for the spectator identities and their resummation. Here [BS] denotes Blanton and Sharpe, arXiv:2011.05520, and [DS] denotes Draper and Sharpe, arXiv:2403.20064. The changes to those steps for this system are given below. In particular, there is no sign appropriate to three identical antisymmetric pions multiplying the entire switch matrix.

In the field-theory reduction, equalities that replace pole-subtracted sums by integrals hold up to the remainders specified in Sec. 1. Given the cut identities (5.1d), the subsequent matrix manipulations are algebraic. Section 9.2 [3] tests this latter step separately.

#### 5.2a Isolating the pair amplitude

After Sec. 3.4 a cut with momenta $\bm k_i$ has a pole proportional to
$$
 \frac{\prod_i (2\omega_i)^{-1}}{E-\sum_i\omega_i}
$$
with momentum conservation, one factor $L^{-3}$ per independent sum, a lab-spin identity, and the appropriate $H_2$ or $H_3$. Subtract the value of the adjacent kernels at the positive-energy pole, continuing the pair angular factors with solid harmonics. The difference cancels the denominator. Integrate this remainder and the PV part of the projected cut into the kernels. Iterating, the off-shell sum has the form $\mathbb B(1+\mathbb I\,\mathbb B)^{-1}$ in the positive-sign convention [RS, (D.18)–(D.22)]. Here $\mathbb B$ collects the amputated fragments of Sec. 3.4 including the spectator-disconnected $33$ part, and $\mathbb I$ denotes those **first** cut subtractions. Only the two particle numbers give diagonal cut entries. There is no open single-nucleon cut. The momentum labels of the unswitched spectator are held fixed on a pair interaction. The projected iteration with no change of spectator and only that pair interacting gives the pair $K$ matrix. What remains after extracting it is called $U$.

Use the following short notation, suppressing the spin, partial-wave and spectator indices in products.
$$
 \begin{aligned}
 B&={\rm diag}(0,\widehat{\mathcal K}_{2,L}),&
 U&=\begin{pmatrix}U_{22}&U_{23}^{(,u)}\\ U_{32}^{(u,)}&U_{33}^{(u,u)}\end{pmatrix},\\
 F_d&={\rm diag}(F_2,\widehat F),&
 Q&=F_d+{\rm diag}(0,\widehat G^H),&
 \Pi&={\rm diag}(1,\tfrac13).
 \end{aligned} \tag{5.1a}
$$
The $u$ marks a leg with a specified spectator. The PV pair input in $B$ is the shifted matrix of Eqs. (5.6), (6.0a). In $Q$ a non-switch three-cut is $\widehat F$ and a switch is $\widehat G^H$. For example the singular part of a two-source correlator has the form $i\mathcal A' Q[1+(B+U)Q]^{-1}\mathcal A$ up to source conventions. For the corresponding amputated iteration define
$$
 M=(1+BF_d)^{-1}B,\qquad D=(1+BQ)^{-1}B,\qquad Q_r=Q-QDQ .
$$
Only their $33$ blocks are nonzero for $M,D$. They are $\widehat{\mathcal M}_{2,L}$ and $\widehat{\mathcal D}_{23,L}=\widehat{\mathcal M}_{2,L}+\widehat{\mathcal D}_L^{(u,u)}$, respectively. Thus $D-M$ contains at least one switch. Grouping each string of $B$'s between successive $U$'s gives
$$
 \begin{aligned}
 \mathcal A_u&=(B+U)[1+Q(B+U)]^{-1}\\
 &=D+(1-DQ)U(1+Q_r U)^{-1}(1-QD).
 \end{aligned} \tag{5.1b}
$$
This follows also by multiplication on the right by $1+Q(B+U)$. Subtract $M$ for the connected amplitude [RS, (D.25)–(D.30)]. Equation (5.1b) alone has **not** changed the spectator convention.

#### 5.2b Sum and reproject a three-body leg

Write $X={\rm diag}(X_2,X_3)$ for reconstruction in on-shell momenta and $Y={\rm diag}(Y_2,Y_3)$ for partial-wave projection. $X_2$ uses $\sqrt{4\pi}Y_{\ell m}$ and $Y_2$ uses $\int d\Omega\,Y_{\ell m}^*/\sqrt{4\pi}$. For a three-particle leg $X_{ijk}$ evaluates the expansion at spectator $p_i$ with $\hat{\bm p}^{\,\star}_j$ in the pair CM, and $Y_{ijk}$ projects in those coordinates. The three momentum labels are $(\pi_1,\pi_2,N)$. Write $x=S,A$, $\eta_S=1,\eta_A=-1$, and $a=3/2,1/2$ for the isospin of an $N\pi$ pair. In the ordering of Sec. 5.1 let $n(x)$ select the $N$-spectator slot of parity $x$. It selects slot 2 for $S$ at $I=1/2$ and slot 1 for $S$ at $I=3/2$, and the other slot for $A$. The real recoupling matrices, rows $S,A$ and columns $a$, are
$$
 C_{1/2}=\frac1{\sqrt3}
 \begin{pmatrix}\sqrt2&-1\\1&\sqrt2\end{pmatrix},
 \qquad
 C_{3/2}=\frac1{\sqrt6}
 \begin{pmatrix}-1&-\sqrt5\\-\sqrt5&1\end{pmatrix}.
$$
For a column $u$ of asymmetric amplitudes and functions $g_x$ with $g_x(p_2,p_1,p_3)=\eta_x g_x(p_1,p_2,p_3)$, the maps are [HRS, (A.45)–(A.47), (A.54)–(A.59)]
$$
 \begin{aligned}
 (X_3 u)_x &=
 \sqrt2 X_{312} u_{n(x)}
 +\sum_a C_{I,xa}(X_{132}+\eta_x X_{231})u_{\pi,a},\\
 (Y_3 g)_{n(x)}&=Y_{312}g_x/\sqrt2,\qquad
 (Y_3 g)_{\pi,a}=\sum_x C_{I,xa}Y_{132}g_x .
 \end{aligned} \tag{5.1c}
$$
The even or odd projector is implicit on $u_{n(x)}$. In the two pion assignments the same $u_{\pi,a}$ is evaluated at *different momenta*. Each of these operations keeps the spin at $p_3$ fixed. For instance at fixed outgoing $N\pi$ momentum and spins, the incoming mixed row gets a $\sqrt2$ times its $N$ component and a sum (difference for $A$) of its two pion evaluations, with the coefficients in (5.1c) and conjugate harmonics. Recoupling changes neither the momentum of the nucleon nor its lab spin. If the pair interaction is specified in CM spin, first use $D(\bm p)$ and $\overline D(\bm p)$ in Eq. (5.6). There is one contracted lab spin on every joined pair of legs, and no fermion interchange sign.

Using $C_I C_I^t=1$, the nucleon term gives one copy of $g_x$, and the pion terms give $g_x+\eta_x^2g_x$. Thus $X_2Y_2=1$, $X_3Y_3=3$ on the indicated functions. Define
$$
 S_R=YX,\qquad S_L=X^\dagger Y^\dagger,\qquad X\Pi S_R=X,\qquad S_L\Pi X^\dagger=X^\dagger.
$$
$S_R$ sums a column and reprojects in **each** spectator coordinate system. $S_L$ does the row operation. Daggers on leg maps indicate the incoming dual, with the subthreshold continuation specified below Eq. (5.9). These operators act on functions with continuous kinematics before sampling the allowed lattice momenta. A permutation of a finite list of lattice modes would miss the angular reprojection.

There is a qualification below pair threshold. Interchanging a real spectator with a member of a continued pair can give a complex spectator momentum. Use (5.1c) on real on-shell triples to fix the pole residue. For a closed pair we assume a common smooth continuation of the Bose-summed functions in each set of pair coordinates after stripping the threshold powers. Restore the factors $(q_X^\star)^\ell$ in the partial waves. The cutoffs themselves act on the real summation or integration momenta. This prescription does not require evaluating the flat switch $J(x)$ of Sec. 4 at complex $x$. A change of regular continuation must be carried through the integral remainders of Sec. 5.2c and the fitted kernels. Existence of the needed smooth subtractions for all graphs is part of the assumption in Sec. 1.

**Counting the spectator assignments at the first step.** In a connected three-body leg with no preferred spectator distribute the function equally among the three assignments, with the phase and identical-pion normalizations of (5.1c). In momentum coordinates this is just relabeling before projection. Denote the corresponding operation by $\Pi Y$ when writing the on-shell ends. A connected fragment $b$ with physical channel labels then has the representative
$$
 \mathbb B_{\rm c}\ \longrightarrow \begin{pmatrix}
 Y_2 b_{22}Y_2^\dagger & Y_2 b_{23}Y_3^\dagger/3\\
 Y_3 b_{32}Y_2^\dagger/3 & Y_3 b_{33}Y_3^\dagger/9
 \end{pmatrix}.
$$
One has $X\Pi Y=1$. Thus the three choices on **one** mixed leg give one copy of the diagram. For example, after the shared-momentum simplification in Sec. 3.4 the two mixed fragments bordering a retained three-cut carry $1/3$ each. On its pole the contraction is $b_{23}(Y_3^\dagger/3)Q_{33}(Y_3/3)b_{32}$ with the two-body projections suppressed. The common pole residue, summed over spectator assignments, has precisely the identical-pion measure of Sec. 6.3. The term with the integrated cut goes into the first kernel subtractions. This explains the counterparts of the $1/9$ terms in [RS, (D.20)–(D.23)]. A disconnected pair interaction **already** specifies the spectator. Its spectator delta is $2\omega_X L^3\delta_{\bm p'\bm p}$ and it has no $1/3$. For the $\pi\pi$ pair the two $\sqrt2$ reconstruction factors require $1/2$ on the pair matrix. Both pion-spectator choices of an $N\pi$ interaction are supplied by (5.1c).

More precisely $B+U$ is the on-shell part of $\mathbb B(1+\mathbb I\mathbb B)^{-1}$. For example the first terms in its $23$ block are $\mathbb B_{23}-\mathbb B_{22}\mathbb I_2\mathbb B_{23}-\mathbb B_{23}\mathbb I_3\mathbb B_{33}$, with the analogous reversed products in $32$. Here $\mathbb B_{33}$ includes the disconnected part. The fixed-spectator series defining $B$ uses only that part and the no-switch pair integral. Its pair irreducible input can contain time orderings with the $1-H_3$ complement. At fixed spectator these recombine with the integrated $H_3$ cut since $(1-H_3)+H_3=1$ before the PV convention is chosen. Amputating and putting the pair on shell removes the endpoint time orderings proportional to external inverse propagators [BHS, (C25)–(C29)]. The residual shift is precisely the modified PV choice (6.0a). A change of spectator or a connected vertex breaks this fixed-spectator series and belongs in $U$. In particular the initial $1/3$ shares are not a prescription to average the resulting asymmetric kernels again at each vertex.

#### 5.2c The integral remainders and the mixed blocks

For a smooth row and column, the needed identities are
$$
 Q-J_R=F_d S_R,\qquad Q-J_L=S_L F_d,\qquad
 Q-J_0=S_L\Pi F_d S_R .
 \tag{5.1d}
$$
The integral remainders can be specified without using a volume-dependent kernel. Temporarily label both pions. For spectator choices $i,j$ write $[v_i]_k$ for the same underlying function reexpanded in coordinates $k$. Put $q_{ii}=F_i$, $q_{ij}=G_{ij}$ for $i\ne j$ in this labeled space. At fixed outside labels compare
$$
 [v_i]_i q_{ij}[z_j]_j
 \quad\text{with}\quad
 [v_i]_k F_k [z_j]_k .
$$
Let $g_{ij}$ and $u_k$ be the corresponding **double-sum integrands**, including all $1/(2\omega)$ factors, harmonics, regulators and contracted spin indices, without the $L^{-6}$ or the integral subtractions. For the diagonal term $g_{ii}=u_i$. Relabel to the same three momenta, of which two are independent. With $d\nu_a=d^3p_a/(2\pi)^3$, use
$$
 \mathcal I h=\int d\nu_a\,d\nu_b\,h,\qquad
 \mathcal P_k h=\int d\nu_k\left[\widetilde{\mathrm{PV}}\int d\nu_l\,h\right]_{\bm p_k\ \mathrm{fixed}} .
$$
Here $a,b$ are any two distinct particle labels. For $\mathcal P_k$, take $l$ the primary particle of the pair opposite $k$, with the same angular and modified PV prescription as for $F_k$. Define
$$
 \mathcal J_{ij}^{(k)}[v,z]
   =\mathcal I(g_{ij}-u_k)+\mathcal P_k u_k-\delta_{ij}\mathcal P_i u_i.
$$
Indeed the difference of the two double sums gives the first integral, while the single-sum PV subtractions give the last two terms. The ordinary integral acts only on the **combined** integrand. Take $k=i$ for $(J_R)_{ij}$, $k=j$ for $(J_L)_{ij}$ and average over all three $k$ for $(J_0)_{ij}$. The diagonal terms with $i=j\ne k$ matter in this last average. All three operators vanish in the two-body sector. They are distinct from $\mathbb I$ in Sec. 5.2a.

To see the cancellation, put $\bm p_c=\bm P-\bm p_a-\bm p_b$. The common positive-energy denominator including normalizations is
$$
 8\omega_a\omega_b\omega_c(E-\omega_a-\omega_b-\omega_c).
$$
At the pole the solid harmonics divided by $q^{\star\ell}$ reconstruct the same $v_i(\{p\})z_j(\{p\})$ in both terms, separately for each lab-spin contraction. If the primary pair member is interchanged include $(-1)^\ell$. The triple cutoff equals one there. Differences of off-pole extensions enter the regular part of the first integral. For $i\ne j$, $k=i$, the prescription amounts to integrating the switch with the $j$ momentum PV-integrated first at fixed $i$, using $u_i$ as a pole subtraction. For $k=j$ reverse the order. For the third choice the prescription uses the spectator-$k$ subtraction, including the difference of ordered PV integrals when comparing two $F$'s. These steps correspond to [BS, (C5)–(C8), (C9)–(C14), (C15)–(C23)] with the masses and cutoffs of Sec. 4. Smoothness of the subtractions and the sum-to-integral step is assumed as in Sec. 1. Sections 9.2 [7] and 9.3 [7] work out open-pair examples, including the switch from a pion to a nucleon spectator on a mixed leg.

Restrict to Bose states and rotate to isospin. At a given unordered triple the non-switch weights relative to its identical-pion measure are $(2,1,1)$ for the $N,\pi_1,\pi_2$ evaluations. The nucleon-to-pion residues are $\sqrt2 C_I$ and $\sqrt2\,{\rm diag}(\eta) C_I$ in $S,A$ order. The pion-to-pion switch is $C_I^t{\rm diag}(\eta) C_I$. These follow by multiplying the terms in (5.1c) and give (5.5a,b) after returning to the slot order there and including the angular reversals. This folding yields (5.1d) with $S_R,S_L$ as above. For $U_{23}^{(,u)}$ the two-body row is just an outside label in the subtraction, and for $U_{32}^{(u,)}$ the two-body column is an outside label. Nothing is averaged over the two-particle leg.

Now set
$$
 \begin{aligned}
 A&=1+B J_R,\qquad C=1+J_L B,\qquad
 W=J_0+J_L B J_R,\\
 Z&=A^{-1} U C^{-1},\qquad K'=Z(1+WZ)^{-1},\\
 \mathcal F&=\Pi F_d-F_d D F_d,\qquad
 \mathcal K=S_R K' S_L .
 \end{aligned}\tag{5.1e}
$$
$C$ here is a dressing operator, distinct from the recoupling matrix $C_I$. In the integral products in $A,C,W$, the $2\omega L^3$ spectator delta of $B$ cancels the spectator measure. They sew infinite-volume functions into new infinite-volume functions [DS, (G.4)–(G.8)]. We assume a consistent PV scheme with regular pair input for these sewings. In particular the switch contribution feeds all four entries through this dressing.

For clarity, let $a=A_{33},c=C_{33},w=W_{33}$ and $s_R=(S_R)_{33},s_L=(S_L)_{33}$. The actual block construction is
$$
 \begin{aligned}
 Z_{22}&=U_{22},& Z_{23}&=U_{23}c^{-1},&
 Z_{32}&=a^{-1}U_{32},& Z_{33}&=a^{-1}U_{33}c^{-1},\\
 h&=w(1+Z_{33}w)^{-1},&&
 K'_{ij}=Z_{ij}-Z_{i3}h Z_{3j}\quad(i,j=2,3).
 \end{aligned}
$$
In particular, the matrix in Eq. (5.3) is
$$
 \begin{pmatrix}
 U_{22}-Z_{23}h Z_{32} & (Z_{23}-Z_{23}h Z_{33})s_L\\
 s_R(Z_{32}-Z_{33}h Z_{32}) & s_R(Z_{33}-Z_{33}h Z_{33})s_L
 \end{pmatrix}. \tag{5.1f}
$$
Thus even the $22$ entry receives an integral correction. With PV adjoints $J_L=J_R^\dagger$, $J_0=J_0^\dagger$ and Hermitian $B,U$, the two mixed blocks are adjoints on real kinematics. Before projection, the underlying functions in Eq. (5.9) are the components of $X K' X^\dagger$. For example, with $X_3^x$ the row in (5.1c),
$$
 \mathcal K_{23;s's}^{I;x}=[X_2 K'_{23} X_3^{x\dagger}]_{s's},
 \qquad
 \mathcal K_{32;s's}^{I;x}=[X_3^x K'_{32} X_2^\dagger]_{s's},
 \qquad
 \mathcal K_{33;s's}^{I;x,y}=[X_3^x K'_{33} X_3^{y\dagger}]_{s's}.
$$
In particular $SA$ and $AS$ are allowed. The two pion parities apply independently on the two three-body legs.

#### 5.2d Checking the transformation and reading off the poles

Since $(1-DQ)B=B(1-QD)=D$, expanding the products and using (5.1d) gives
$$
 \begin{aligned}
 C Q_r A
 &= Q-(Q-J_L)D(Q-J_R)+J_L B J_R\\
 &= W+S_L\mathcal F S_R ,\\
 (1-DQ)A &= 1-D F_d S_R,\qquad
 C(1-QD)=1-S_L F_d D .
 \end{aligned} \tag{5.1g}
$$
Insert $U=AZC$ into (5.1b) and absorb $W$ into $K'$. The middle resolvent is now $K'[1+S_L\mathcal F S_R K']^{-1}$ between $A,C$. After applying $X,X^\dagger$ at the ends use $X\Pi S_R=X$ and its dual. This gives
$$
 X(\mathcal A_u-M)X^\dagger
 =
 X\left[D-M+(\Pi-D F_d)\,
 \mathcal K(1+\mathcal F\mathcal K)^{-1}
 (\Pi-F_d D)\right]X^\dagger .\tag{5.1h}
$$
This is the mixed-channel version of [BS, (105)–(111)], with the exterior factors of [RS, (D.31)–(D.33)]. For a finite representation satisfying the cut identities, the determinant bookkeeping is
$$
 \det[1+Q(B+U)]
 =\det(1+QB)\,\det(1+W Z)\,\det(1+\mathcal F\mathcal K).
 \tag{5.1i}
$$
It follows by factoring $1+QB$ and using $\det(1+AB)=\det(1+BA)$ twice. In the field-theory argument the $J$ products are integral sewings, and it is the **poles** of (5.1h) that are used. No equality of bare determinants or determinant of an unregulated integral operator is required.

For the box spectrum one can also do the transformation directly **between sources**. Denote the cut-dependent part of the correlator, with the outside source vectors and the common $i$ removed, by $\mathscr P_L$. Let $V=S_L\mathcal F S_R$. The resolvent identity gives
$$
 \begin{aligned}
 \mathscr P_L
 &=Q[1+(B+U)Q]^{-1}=Q_r(1+U Q_r)^{-1},\\
 C\mathscr P_L A
 &=(W+V)[1+Z(W+V)]^{-1}\\
 &=W(1+ZW)^{-1}
  +(1+WZ)^{-1} S_L\,
       \mathcal F(1+\mathcal K\mathcal F)^{-1}
       S_R (1+ZW)^{-1}.
 \end{aligned}\tag{5.1j}
$$
To get the last line, expand in $V$. Between consecutive $V$'s one finds $-Z(1+WZ)^{-1}=-K'$, so $S_R K' S_L$ is exactly the kernel iterated with $\mathcal F$. The term without $V$ contains only integral sewings. Undoing $A,C$ and absorbing the remaining exterior integral operators into regular source functions leaves the middle volume-dependent factor. In the regulated theory this manipulation is understood on smooth end functions, to the accuracy of (5.1d). In particular, at zero pair and connected interactions the source contraction retains the free cut poles.

For generic interacting levels away from singular factors, the condition in the notation of Sec. 5.1 is

$$
\boxed{\det\!\Big(\widehat{\mathbf{1}} + \widehat{\mathcal{F}}^I(E, \bm P, L)\,\widehat{\mathcal{K}}^I(E^\star)\Big) = 0,} \tag{5.2}
$$
subject to the remainder assumptions of Secs. 1 and 8. At poles of $\mathcal F$ or at singular pivots use (5.1j) or the pole form $(\mathcal F^{-1}+\mathcal K)^{-1}$ with continuation on the affected subspace. For example when the divergence-free interactions vanish, pair-only levels can occur at poles of $D$ even though the last determinant in (5.1i) is one. One must keep such levels in the decoupled limit and check for cancellations and nonzero source overlap. The matrices are
$$
\widehat{\mathcal{F}}^I = \begin{pmatrix} F_2^{(N\pi)} & 0 \\ 0 & \widehat F_3^I \end{pmatrix}, \qquad
\widehat{\mathcal{K}}^I = \begin{pmatrix} \mathcal{K}_{22}^{N\pi, I} & \widetilde{\mathcal{K}}_{23}^I \\ \widetilde{\mathcal{K}}_{32}^I & \widetilde{\mathcal{K}}_{33}^I \end{pmatrix}. \tag{5.3}
$$

### 5.3 Finite-volume matrices and spin

Use a spectator momentum, pair $\ell m$ and lab spin $m_s$ for each three-body slot. The spectator labels are absent on the two-body side. With the volume factors in Sec. 5.2a, the three-body block in (5.3) is
$$
 \begin{aligned}
 \widehat F_3
 &=\tfrac13\widehat F-\widehat F(1+\widehat{\mathcal M}_{2,L}\widehat G^H)^{-1}
                  \widehat{\mathcal M}_{2,L}\widehat F\\
 &=\tfrac13\widehat F-\widehat F
 \big[\widehat{\mathcal K}_{2,L}^{-1}+\widehat F+\widehat G^H\big]^{-1}
 \widehat F .
 \end{aligned}\tag{5.4}
$$
The second form is used where the pair inverse exists. In the $I=1/2$ order of Sec. 5.1,
$$
 \widehat F=\mathrm{diag}(\mathbb P_o F_N\mathbb P_o,\mathbb P_e F_N\mathbb P_e,F_\pi,F_\pi).
$$
Interchange the first two entries for $I=3/2$. Write $\mathcal Z_{ab}(Q)$ for the spin-diagonal two-particle sum-minus-integral of (5.7) with four-momentum $Q$, masses $m_a,m_b$, primary momentum $a$ and **without** its $H_2$ factor. Then
$$
 [F_X]_{\bm p',\bm p}=\delta_{\bm p'\bm p}
 \frac{H_X(\bm p)}{2\omega_X(\bm p)L^3}\,\mathcal Z_{ab}(P-p),\qquad
 (a,b)=\begin{cases}(\pi,\pi)&X=N,\\(N,\pi)&X=\pi .\end{cases}
$$
At a pair pole the two other factors of the original $H_3$ equal one. Changing those inner factors to a smooth UV prescription is part of the regular subtractions of Sec. 5.2. Here $q_X^\star=\lambda^{1/2}(\sigma_X,m_a^2,m_b^2)/(2\sqrt{\sigma_X})$ with $\lambda(s,a,b)=(s-a-b)^2-4ab$ and the branch $\mathrm{Im}\,q_X^\star\ge0$. Continue the real PV integral smoothly through threshold after removing the external barrier denominators. In this convention the below-threshold subtraction differs from the ordinary integral by $-|q_X^\star|/(8\pi\sqrt{\sigma_X})$ in each diagonal partial wave, before the overall spectator factor. This produces $+\rho_{H,X}$ in the infinite-volume limit. Section 9.3 [6] checks the sign.

For the switch from spectator $Y$ at $r$ to $X$ at $p$, let $b=P-p-r$ and $Z$ be the remaining species. A star with subscript $X$ means the boost to the rest frame of $P-p$. Define $\mathcal Y_{\ell m}(\bm a)=\sqrt{4\pi}\,|\bm a|^\ell Y_{\ell m}(\hat{\bm a})$ and use the momentum shown in each harmonic. Before the parity factors in (5.5), take
$$
 [G^H_{XY}]_{\bm p\ell'm'm_s',\bm r\ell m m_s}
 =\frac{\delta_{m_s'm_s}}{(2\omega_X(\bm p)L^3)(2\omega_Y(\bm r)L^3)}
 \frac{\mathcal Y_{\ell'm'}^*(\bm r_X^\star)}{(q_X^\star)^{\ell'}}
 \frac{H_X(\bm p) H_Y(\bm r) H_Z(\bm b)}{b^2-M_Z^2}
 \frac{\mathcal Y_{\ell m}(\bm p_Y^\star)}{(q_Y^\star)^\ell}.
$$
The third switch factor uses the positive-energy on-shell momentum with spatial part $\bm b$. This off-pole choice agrees with (4.3) on the pole. If defining regular terms in the total CM, one can evaluate that factor by first boosting $b$ to the total CM and putting it on shell there. Any change of the regular extension must be included in the kernel convention. The negative-energy pole is absent on the stated support. It would require $\sigma_X=(r+b)^2\le(M_Y-M_Z)^2$ in conflict with (4.1)–(4.2). Thus the difference from the TOPT denominator is regular at the positive-energy pole. In $G_{\pi\pi}^H$ the boosted momentum is that of the *other pion*. Reversal to the primary nucleon direction at the pole requires $\mathbb P_\ell$ on **each** side.

For readability put $G_{e,o}=\mathbb P_{e,o}G^H_{N\pi}$, $\bar G_{e,o}=G^H_{\pi N}\mathbb P_{e,o}$ and $G_p=\mathbb P_\ell G^H_{\pi\pi}\mathbb P_\ell$. The flavor matrices in (5.1a) are
$$
 \widehat G^{H,1/2}=\begin{pmatrix}
 0&0&\sqrt{2/3}\,G_o&\sqrt{4/3}\,G_o\\
 0&0&\sqrt{4/3}\,G_e&-\sqrt{2/3}\,G_e\\
 \sqrt{2/3}\,\bar G_o&\sqrt{4/3}\,\bar G_e&G_p/3&-2\sqrt2 G_p/3\\
 \sqrt{4/3}\,\bar G_o&-\sqrt{2/3}\,\bar G_e&-2\sqrt2 G_p/3&-G_p/3
 \end{pmatrix},
 \tag{5.5a}
$$
$$
 \widehat G^{H,3/2}=\begin{pmatrix}
 0&0&-\sqrt{1/3}\,G_e&-\sqrt{5/3}\,G_e\\
 0&0&-\sqrt{5/3}\,G_o&\sqrt{1/3}\,G_o\\
 -\sqrt{1/3}\,\bar G_e&-\sqrt{5/3}\,\bar G_o&-2G_p/3&\sqrt5 G_p/3\\
 -\sqrt{5/3}\,\bar G_e&\sqrt{1/3}\,\bar G_o&\sqrt5 G_p/3&2G_p/3
 \end{pmatrix}.
 \tag{5.5b}
$$

**Pair input.** In each $N_t$ slot use $\tfrac12\mathcal K_{2,L}^{\pi\pi,t}$ and in each $\pi_a$ slot use $\mathcal K_{2,L}^{N\pi,a}$. These are diagonal in the spectator momentum. The $\pi\pi$ block has $2\omega_N L^3$ times its pair matrix and a spectator spin identity. Its allowed partial waves follow the projectors above. The $N\pi$ block is
$$
 [\mathcal K_{2,L}^{N\pi,a}]_{\bm p',\bm p}
 =2\omega_\pi(\bm p)L^3\delta_{\bm p'\bm p}\,
 D(\bm p)\,\mathcal K_{2,H}^{N\pi,a,\star}(q_\pi^\star)\,\overline D(\bm p).
 \tag{5.6}
$$
Here the starred matrix is diagonal in $j,\ell$ in the coupled orbital and spin basis. Its inverse is
$$
 \left[\mathcal K_{2,H;j\ell}^{N\pi,a,\star}\right]^{-1}
 =\frac{q_\pi^\star\cot\delta^{N\pi,a}_{j\ell}
       +|q_\pi^\star|[1-H_\pi(\bm p)]}{8\pi\sqrt{\sigma_\pi}} .
$$
If the effective-range function is given as $q^{2\ell+1}\cot\delta$, divide that function by $q^{2\ell}$ to obtain $q\cot\delta$. There is no additional barrier denominator on the whole inverse in this basis. Equations (6.0a,b) fix the convention for both pair species.

To define $D$, let $\bm a$ be the on-shell nucleon momentum and $\bm\beta=-(\bm P-\bm p)/(E-\omega_\pi(\bm p))$ the boost to the pair CM. Use
$$
 S(\bm\beta) u(\bm a,s)=\sum_\sigma u(\bm a^\star,\sigma)\,
             \mathcal D_{\sigma s}(\bm a,\bm p).
$$
For real momenta and canonical spin in the Dirac representation, put $\gamma_a=\omega_N(\bm a)/M_N$, $\gamma_{a^\star}=\omega_N(\bm a^\star)/M_N$ and $d_0=\sqrt{2(1+\gamma_\beta)(1+\gamma_a)(1+\gamma_{a^\star})}$. The sign convention verified with spinor boosts is
$$
 \mathcal D=\frac{(1+\gamma_\beta+\gamma_a+\gamma_{a^\star})\mathbf1_2
             +i\gamma_\beta(\bm\beta\times\bm a)\cdot\bm\sigma/M_N}{d_0}.
$$
The projections [HRS, Sec. 2] are
$$
 D_{\ell m s,\lambda\nu\sigma}
 =\int d\Omega_{a^\star}\,Y_{\ell m}^*(\hat{\bm a}^\star)
       [\mathcal D^{-1}]_{s\sigma}Y_{\lambda\nu}(\hat{\bm a}^\star),
$$
with $\overline D$ obtained by reversing the projection and using $\mathcal D$. A conventional Clebsch–Gordan transformation couples $\lambda\nu,\tfrac12\sigma$ to $j\mu$ in the pair matrix. $\overline D D=1$ before truncation. A lab spin identity connects the two adjacent amplitudes across a free cut.

**Two-body cut.** With $\bm k_2=\bm P-\bm k_1$, let $\bm k_1^\star$ be the nucleon momentum in the total CM and $q_2^\star=\lambda^{1/2}(E^{\star2},M_N^2,M_\pi^2)/(2E^\star)$. A representative form is
$$
 \begin{aligned}
 [F_2^{(N\pi)}]_{\ell' m' s',\ell m s}
 &=\delta_{s's}\left[\frac{1}{L^3}\sum_{\bm k_1}
               -\mathrm{PV}\int\frac{d^3 k_1}{(2\pi)^3}\right]
 \frac{\mathcal Y^*_{\ell'm'}(\bm k_1^\star)}{(q_2^\star)^{\ell'}}
 \frac{H_2^{(N\pi)}(\bm k_1)\,e^{-\alpha(k_1^{\star2}-q_2^{\star2})}}
 {2\omega_N(\bm k_1)\,2\omega_\pi(\bm k_2)\,(E-\omega_N-\omega_\pi)}
 \frac{\mathcal Y_{\ell m}(\bm k_1^\star)}{(q_2^\star)^\ell}.
 \end{aligned}\tag{5.7}
$$
The real-energy PV difference has no additional $-i q_2^\star/(8\pi E^\star)$. This term arises in the ordered limit of Sec. 6. In evaluating the difference one can drop $H_2$ **after** the shared-spectator reduction and replace $[2\omega_\pi(E-\omega_N-\omega_\pi)]^{-1}$ by $[(P-k_1)^2-M_\pi^2]^{-1}$. The latter adds the regular term $-[2\omega_\pi(E-\omega_N+\omega_\pi)]^{-1}$. Both changes leave the pole residue unchanged. Apply the same prescription in the sum and the integral, discarding regular differences only to the accuracy of Sec. 1. Analogous choices define $\mathcal Z_{ab}$ for the spectator cut. We use a common UV regulator in both terms and check the regulator sensitivity in Sec. 9.3.

With $D_2,\overline D_2$ built using $\bm\beta=-\bm P/E$, the total two-body block in lab spin is written
$$
 \mathcal K_{22}^{N\pi,I}(E,\bm P)=D_2\,\mathcal K_{22}^{N\pi,I,\star}(E^\star)\,\overline D_2 .
 \tag{5.8}
$$
This notation specifies how to represent CM input with lab spin in a common subtraction scheme. It is distinct from the pair matrix (5.6). If changing off-pole conventions between frames, the associated regular subtractions have to be matched as well.

**Projected interactions.** Let $Y_3^{I;x}$ be column $x$ of (5.1c) and let $Y_2$ denote the two-particle projection. For the functions constructed below (5.1f) one obtains
$$
 \begin{aligned}
 \widetilde{\mathcal K}_{23}^I
 &=\sum_x Y_2\circ\mathcal K_{23}^{I;x}\circ Y_3^{I;x\dagger},\\
 \widetilde{\mathcal K}_{32}^I
 &=\sum_x Y_3^{I;x}\circ\mathcal K_{32}^{I;x}\circ Y_2^\dagger,\\
 \widetilde{\mathcal K}_{33}^I
 &=\sum_{x,y}Y_3^{I;x}\circ\mathcal K_{33}^{I;x,y}\circ Y_3^{I;y\dagger}.
 \end{aligned}\tag{5.9}
$$
The $\circ$ denotes action on the adjacent external variables. Each function is a matrix in the two lab spins $s',s$, for instance $\bar u(\bm k_1,s')\Gamma u(\bm p_3,s)$ in the $23$ entry. Equation (5.9) just projects the kernels. The *amplitude* requires additional final and initial pair rescattering as in (5.1h).

**Adjoints and closed pairs.** At $q^\star=i|q^\star|$ conjugate only the harmonic in the row of a cut, continuing both denominators $(q^\star)^\ell$ analytically. The dual in (5.9) denotes continuation of the real-momentum adjoint. In a closed slot $F^\dagger=\mathbb P_\ell F\mathbb P_\ell$. Equivalently set $\Xi=i^\ell$ on closed partial waves and $1$ on open ones. Use $\Xi F\Xi$, $\Xi G\Xi$ and $\Xi^{-1}K\Xi^{-1}$, transforming all legs consistently. This removes the phases from the continued powers of $q$ and changes $1+FK$ by similarity. Use ordinary adjoints in this rephased basis in Sec. 6.3. Take threshold limits after combining barrier factors.

### 5.4 Conventions used in the comparisons

Use $1+FK$ throughout, including the **minus** rescattering term in (5.4). This fixes the sign by expanding the resolvent in (5.1b), independently of how $F$ and $G$ are named in other conventions. With the left and right factors of (5.1h), a $23$ block ends in $R$ and a $32$ block begins with $L$, as in [BHS] and the finite-volume ordering [RS, (D.31)–(D.33)]. One cannot interchange them at fixed definitions. The identical-input control in Sec. 9.2 quantifies this effect in the finite model. We use the angular normalizations of (5.1c) and the boost sign in (5.6). For the spinor comparison with [HRS, Table 2], the code uses $I_4,I_5\mapsto-I_4,-I_5$ in that table with the stated boost direction.

---

## 6. Nested Integral Equations and Physical Amplitudes

### 6.1 Pair input, ladder and nested solve

Take $L\to\infty$ at fixed positive $\epsilon$ in the **sum** denominators, keeping the modified PV subtraction fixed, and then take $\epsilon\to0^+$. Thus $F_2^{(N\pi)}\to\rho_2=-i q_2^\star/(8\pi E^\star)\,\mathbf1$, $\widehat F\to\widehat\rho_H\bar\delta$ and $\widehat G^H\to\widehat G_\infty^H$. We use $\bar\delta(\bm p-\bm k)=2\omega_X(\bm p)(2\pi)^3\delta^3(\bm p-\bm k)$ and $\int_r=\int d^3r/[(2\pi)^3 2\omega_Y(\bm r)]$, with $X,Y$ the relevant spectators. The factors $2\omega_X L^3$ in Eq. (5.6) have thus been stripped off. For $\widehat G_\infty^H$ use the switch of Sec. 5.3 with both factors $1/(2\omega L^3)$ removed, as the measures now supply them, and with $b^2-M_Z^2+i0$ in the denominator. The cutoffs and the parity operators are retained. In the spectator normalization of Eq. (5.4), set
$$
 \rho_{{\rm tot},X}=\frac{1}{8\pi\sqrt{\sigma_X}}
 \begin{cases}
 -i q_X^\star,&\sigma_X\ge\sigma_X^{\rm th},\\
 |q_X^\star|,&\sigma_X<\sigma_X^{\rm th},
 \end{cases}
 \qquad \rho_{H,X}=H_X\rho_{{\rm tot},X}.
$$
Use two distinct pair matrices. In each pair CM partial wave, define the **unshifted** matrix by
$$
 (\widehat{\mathcal K}_{2,0})^{-1}=\frac{q_X^\star\cot\delta}{8\pi\sqrt{\sigma_X}},
 \qquad
 (\widehat{\mathcal K}_{2,H})^{-1}
 =(\widehat{\mathcal K}_{2,0})^{-1}+\widehat\rho_{\rm tot}-\widehat\rho_H .
 \tag{6.0a}
$$
The first expression denotes analytic continuation of the effective-range function, with the usual $q^{-2\ell}$ if written in terms of $q^{2\ell+1}\cot\delta$. The second is the **shifted** input of Sec. 5, including Eq. (5.6). For spectator $N$ both hatted matrices include the factor $1/2$ multiplying the conventional $\pi\pi$ matrix (whose inverse has $16\pi\sqrt{\sigma_N}$ in the denominator). For spectator $\pi$ both carry the same lab spin rotations. On shell $H_X=1$. Below threshold the shift is $|q_X^\star|(1-H_X)/(8\pi\sqrt{\sigma_X})$. Consequently
$$
 \widehat{\mathcal M}_2
 =\big[(\widehat{\mathcal K}_{2,H})^{-1}+\widehat\rho_H\big]^{-1}
 =\big[(\widehat{\mathcal K}_{2,0})^{-1}+\widehat\rho_{\rm tot}\big]^{-1}.
 \tag{6.0b}
$$
Adding $\widehat\rho_{\rm tot}$ to the shifted inverse would count the shift twice. Equations (6.0a,b) are given before the optional rephasing. If using $\Xi$ of Sec. 5.3, transform the inverse matrix and **both** phase-space terms by the same congruence $A\mapsto\Xi A\Xi$. For a closed diagonal wave they all acquire $(-1)^\ell$. The pair amplitude then transforms by the inverse congruence.

All products below sum flavor, partial waves and lab spin and integrate over each intermediate spectator. Suppress $I$ when unambiguous. The pair rescattering contribution with at least one spectator switch obeys
$$
\widehat{\mathcal{D}}^I(\bm p, \bm k) = -\widehat{\mathcal{M}}_2^I(\bm p)\,\widehat G_\infty^{H,I}(\bm p, \bm k)\,\widehat{\mathcal{M}}_2^I(\bm k) - \int_r \widehat{\mathcal{M}}_2^I(\bm p)\,\widehat G_\infty^{H,I}(\bm p, \bm r)\,\widehat{\mathcal{D}}^I(\bm r, \bm k). \tag{6.1}
$$
Write $d_3(\bm p,\bm k)=\widehat{\mathcal M}_2(\bm p)\bar\delta(\bm p-\bm k)+\widehat{\mathcal D}(\bm p,\bm k)$. Define the exterior factors and the three-particle integral kernel by
$$
 \begin{aligned}
 \widehat{\mathcal L}(\bm p,\bm k)
 &=\tfrac13\bar\delta(\bm p-\bm k)\mathbf1-d_3(\bm p,\bm k)\widehat\rho_H(\bm k),\\
 \widehat{\mathcal R}(\bm p,\bm k)
 &=\tfrac13\bar\delta(\bm p-\bm k)\mathbf1-\widehat\rho_H(\bm p)d_3(\bm p,\bm k),\\
 f(\bm p,\bm k)&=\widehat F_{3,\infty}(\bm p,\bm k)
 =\widehat\rho_H(\bm p)\widehat{\mathcal L}(\bm p,\bm k)
 =\widehat{\mathcal R}(\bm p,\bm k)\widehat\rho_H(\bm k).
 \end{aligned}\tag{6.2}
$$
The $1/3$ is present also at nonzero pair interaction. Write $K_{22}=\mathcal K_{22}^{N\pi,I}$ and $K_{23},K_{32},K_{33}$ for the **projected** tilded blocks of (5.3). The limit of the middle resolvent in (5.1h) gives
$$
 \mathcal T=(1+\widehat{\mathcal K}\widehat{\mathcal F}_\infty)^{-1}\widehat{\mathcal K},
 \qquad \widehat{\mathcal F}_\infty={\rm diag}(\rho_2,f).
$$
First eliminate the two-body channel. With $A_2=1+K_{22}\rho_2$ and $C_2'=1+\rho_2 K_{22}$, the second column gives $A_2\mathcal T_{23}=K_{23}(1-f\mathcal T_{33})$ and $\mathcal T_{33}=K_{33}(1-f\mathcal T_{33})-K_{32}\rho_2\mathcal T_{23}$. Substitution gives the first two steps of the nested solve,
$$
 \widehat{\mathcal V}(\bm p,\bm k)=
 K_{33}(\bm p,\bm k)-K_{32}(\bm p)\rho_2 A_2^{-1}K_{23}(\bm k),
 \tag{6.3a}
$$
$$
 \mathcal T_{33}(\bm p,\bm k)=
 \widehat{\mathcal V}(\bm p,\bm k)
 -\int_r\int_s\widehat{\mathcal V}(\bm p,\bm r) f(\bm r,\bm s)\mathcal T_{33}(\bm s,\bm k).
 \tag{6.3b}
$$
Back substitute, using also $\mathcal T=\widehat{\mathcal K}-\mathcal T\widehat{\mathcal F}_\infty\widehat{\mathcal K}$ for (6.3d). This gives
$$
 \mathcal T_{23}(\bm k)=A_2^{-1}
 \left[K_{23}(\bm k)-\int_r\int_s K_{23}(\bm r) f(\bm r,\bm s)\mathcal T_{33}(\bm s,\bm k)\right],
 \tag{6.3c}
$$
$$
 \mathcal T_{32}(\bm p)=
 \left[K_{32}(\bm p)-\int_r\int_s\mathcal T_{33}(\bm p,\bm r) f(\bm r,\bm s)K_{32}(\bm s)\right](C_2')^{-1},
 \tag{6.3d}
$$
$$
 \mathcal T_{22}=A_2^{-1}
 \left[K_{22}-\int_r\int_s K_{23}(\bm r) f(\bm r,\bm s)\mathcal T_{32}(\bm s)\right].
 \tag{6.3e}
$$
Finally apply (5.1h) with the reconstruction maps of (5.1c). The $X_3$ on an outgoing leg and $X_3^\dagger$ on an incoming leg each include the sum over the three assignments. The amplitudes, with the spectator-disconnected term removed from $33$, are
$$
 \begin{aligned}
 \mathcal M_{22}&=X_2\mathcal T_{22}X_2^\dagger,\\
 \mathcal M_{23}&=X_2\left[\int_r \mathcal T_{23}(\bm r)\widehat{\mathcal R}(\bm r,\bm k)\right]X_3^\dagger,
 \end{aligned}\tag{6.4a}
$$
$$
 \begin{aligned}
 \mathcal M_{32}&=X_3\left[\int_r \widehat{\mathcal L}(\bm p,\bm r)\mathcal T_{32}(\bm r)\right]X_2^\dagger,\\
 \mathcal M_{33}&=X_3\left[\widehat{\mathcal D}(\bm p,\bm k)
  +\int_r\int_s \widehat{\mathcal L}(\bm p,\bm r)\mathcal T_{33}(\bm r,\bm s)
                   \widehat{\mathcal R}(\bm s,\bm k)\right]X_3^\dagger .
 \end{aligned}\tag{6.4b}
$$
These expressions retain the nucleon lab spin. A change to total CM spin on external states uses the corresponding single-particle Wigner rotations of Sec. 5.3.

### 6.2 Elastic matching in the overlap window

For $E_{\min}<E^\star<M_N+2M_\pi$ use $f=\widehat\rho_H\widehat{\mathcal L}=\widehat{\mathcal R}\widehat\rho_H$ from (6.2). Return to the first column of
$\mathcal T=\widehat{\mathcal K}-\widehat{\mathcal K}\,{\rm diag}(\rho_2,f)\mathcal T$, the same block system as Eqs. (6.3). It gives
$$
 \begin{aligned}
 \mathcal T_{22}&=K_{22}(1-\rho_2\mathcal T_{22})-K_{23} f\mathcal T_{32},\\
 (1+K_{33}f)\mathcal T_{32}&=K_{32}(1-\rho_2\mathcal T_{22}).
 \end{aligned}
$$
Substituting the second line into the first gives $\mathcal T_{22}=K_{\rm eff}(1-\rho_2\mathcal T_{22})$. Matching to the elastic $N\pi$ amplitude in the **same** partial-wave and spin basis therefore requires
$$
 \boxed{\displaystyle
 \mathcal K_{2,\rm el}^{N\pi,I}(E^\star)=K_{\rm eff} =
 \mathcal K_{22}^{N\pi,I}
 -\widetilde{\mathcal K}_{23}^I\, f
 \big(1+\widetilde{\mathcal K}_{33}^I f\big)^{-1}
 \widetilde{\mathcal K}_{32}^I .}
 \tag{6.5}
$$
Here $f(1+K_{33} f)^{-1}=(1+f K_{33})^{-1} f$ with all intermediate integrations understood. The inverse contains the **kernel** $K_{33}$. The solution $\mathcal T_{33}$ already includes iterations through both channels. In particular $\mathcal T_{22}=(1+K_{\rm eff}\rho_2)^{-1}K_{\rm eff}$, or $[(K_{\rm eff})^{-1}+\rho_2]^{-1}$ where invertible. These eliminations hold away from singular pivots, with continuation from the coupled equations elsewhere.

The left side is the elastic matrix at the **total** energy, without a spectator. In a moving frame represent it with the same $D_2,\overline D_2$ as the right side, or rotate both sides back to CM spin. Its phase shifts also determine the unshifted $N\pi$ input in Eq. (6.0a) at the corresponding **pair** energy. In the stated window the three-body cut is closed, so $f$ has no absorptive part in a real analytic basis and the Schur correction is Hermitian. This is a constraint when fitting the two sets of input functions. The correction can be nonzero even below breakup. It vanishes for zero mixing or $f=0$, including below $E_{\min}$ for the cutoffs specified here.

The same pivot is forced by the finite-volume block determinant. For $F_3=\widehat F_3^I$ and an invertible lower diagonal block in (5.2),
$$
 \frac{\det(1+\widehat{\mathcal F}\widehat{\mathcal K})}
      {\det(1+F_3 K_{33})}
 =\det\!\left[1+F_2\big\{K_{22}-K_{23} F_3(1+K_{33} F_3)^{-1}K_{32}\big\}\right].
$$
At fixed energy below breakup, where the closed sector is regular, replacing its sums by integrals gives the right side with $F_3$ replaced by $f$ under the assumptions of Sec. 1. The two-body box cut $F_2$ is left untouched. This relates the elastic matching condition to the two-body quantization condition. A singular lower block requires the original coupled expression.

### 6.3 What is checked by unitarity

The $33$ entry in Eq. (6.4b) is **connected**. With the identity part of the $S$ matrix stripped off, the amplitude in the full optical theorem is
$$
 \mathcal A=\mathcal M_{\rm conn}+
 {\rm diag}\!\left(0,X_3\,\widehat{\mathcal M}_2\bar\delta\, X_3^\dagger\right)
 = X\,[d+L\mathcal T R]\,X^\dagger ,
 \tag{6.6}
$$
where $\mathcal M_{\rm conn}$ collects (6.4a,b), $d={\rm diag}(0,\widehat{\mathcal M}_2\bar\delta+\widehat{\mathcal D})$, $r={\rm diag}(\rho_2,\widehat\rho_H\bar\delta)$, $L=\Pi-dr$, $R=\Pi-rd$, and $\mathcal F_\infty=rL=Rr$. Thus the $33$ part of $d$ includes the spectator-disconnected pair term exactly once. The additive form also specifies how to check unitarity of the connected amplitudes alone, by expanding the optical theorem and retaining every term involving this pair contribution.

Use the sign convention $\mathcal A-\mathcal A^\dagger=2i\mathcal A^\dagger\Phi\mathcal A$, and write $\mathrm{Im}\,a=(a-a^\dagger)/(2i)$. In the ordered physical momentum variables, with spin and isospin summed, the measure is
$$
 \Phi={\rm diag}\left(\tfrac12 d\Gamma_2,\ \tfrac1{2\cdot 2!} d\Gamma_3\right),\qquad
 d\Gamma_j=(2\pi)^4\delta^4\!\left(P-\sum_i p_i\right)
                \prod_i \frac{d^3p_i}{(2\pi)^3 2\omega_i}.
$$
Here $1/2$ comes from using $\mathrm{Im}$, and $1/2!$ counts the identical pions. The following is a **conditional cut argument**. It uses Hermitian PV kernels in the convention of Sec. 5, the ordinary two- and three-body on-shell cuts only, and consistent untruncated projections. The use of the exchange discontinuity follows the scalar argument of [BHSS, arXiv:1905.11188], here with the lab-spin identity and both isospin structures.

Define $\Omega=-{\rm Im}\,r$ and $\mathcal C=X^\dagger\Phi X$. Then the needed cut rules are
$$
 \mathcal C=\Omega-{\rm Im}\,{\rm diag}(0,\widehat G_\infty^H),
 \qquad \mathcal C\Pi Y=\Omega Y,\qquad
 Y^\dagger\Pi\mathcal C=Y^\dagger\Omega .
 \tag{6.7}
$$
To see the first equality, expand the two spectator sums in (5.1c). For equal assignments use $d\Gamma_3=d^3p/[(2\pi)^3 2\omega_X]\,d\Gamma_2(P-p)$ and angular orthogonality. In the nucleon term $(\sqrt2)^2$ cancels $2!$. In the pion terms the two equal-assignment integrals coincide after relabeling and $C_I^t C_I=1$. These diagonal contributions give $\Omega$. For different assignments the two spectator momenta are fixed and the remaining phase-space integral gives $2\pi\delta_+(b^2-m_b^2)$ where $b=P-p-k$ and $\delta_+=\theta(b^0)\delta$. The $1/2$ for $\mathrm{Im}$ leaves the $\pi\delta_+$ of the switch pole with $+i0$. Counting the two pion orderings against $2!$ gives the cross coefficients of Sec. 5.2c, including the sign of the odd wave. All on-cut regulators are one. In particular the switch cut is generally nonzero even for a real PV exchange kernel.

For the other two identities one can hold an unordered triple fixed. In $S,A$ order on the nucleon slots, denote $\eta={\rm diag}(1,-1)$. Suppressing angular coordinate changes and the spin identity, the reconstruction row is $(\sqrt2\,1,C_I,\eta C_I)$ and the projection column has vertically stacked blocks $1/\sqrt2,C_I^t,C_I^t\eta$. The equal-assignment weights are $(2,1,1)$ times the orbit weight. Multiplying those weights into the projection gives the dual reconstruction times the orbit weight. With $X_3Y_3=3$ this gives (6.7). Restoring the coordinates uses the same phase-space factorization and harmonic completeness as above. Closed pairs carry zero cut weight. For example, for a constant $S$ kernel and zero pair interactions the coefficient of the labeled three-particle cut is $(1/3)(1/2+2/3+1/3)=1/2$ at $I=1/2$.

Here is the remaining operator algebra. From (6.1), $d$ on sector 3 is the resolvent with inverse $\widehat{\mathcal K}_{2,H}^{-1}+\widehat\rho_H+\widehat G_\infty^H$ in operator notation. Thus
$$
 d-d^\dagger=2i d^\dagger\mathcal C d,\qquad
 \mathcal T-\mathcal T^\dagger
 =2i\mathcal T^\dagger(-{\rm Im}\,\mathcal F_\infty)\mathcal T .
$$
Only the second relation follows from a Hermitian $\mathcal K$ and a block inverse alone. Since $\mathcal K$ has the external projections $Y,Y^\dagger$, so does $\mathcal T$. Using (6.7) on those ends gives
$$
 \begin{aligned}
 (L-R^\dagger)Y&=2i d^\dagger\mathcal C L Y,\qquad
 Y^\dagger(R-L^\dagger)=2iY^\dagger L^\dagger\mathcal C d,\\
 Y^\dagger(-{\rm Im}\,\mathcal F_\infty)Y
 &=Y^\dagger \left[\Pi\Omega-\Omega d r-r^\dagger d^\dagger\Omega+
       r^\dagger d^\dagger\mathcal C d r\right]Y
 =Y^\dagger L^\dagger\mathcal C L Y .
 \end{aligned}
$$
In fact, writing $U_T=L\mathcal T R$,
$$
 \begin{aligned}
 U_T-U_T^\dagger
 &=(L-R^\dagger)\mathcal T R
   +R^\dagger(\mathcal T-\mathcal T^\dagger) R
   +R^\dagger\mathcal T^\dagger(R-L^\dagger)\\
 &=2i\left[d^\dagger\mathcal C U_T
   +U_T^\dagger\mathcal C U_T
   +U_T^\dagger\mathcal C d\right].
 \end{aligned}
$$
Adding $d-d^\dagger$ and applying $X,X^\dagger$ gives the stated relation for (6.6). This explains why neither the intermediate $\mathcal T$ identity nor a single-spectator check establishes the physical cut relation. Section 9.2 tests the summed relations on a finite set of on-shell cells. It does not evaluate a continuum singular exchange integral.

---

## 7. Spin structures near threshold

Write a $23$ kernel for $N(k_1)\pi(k_2)\leftarrow\pi(p_1)\pi(p_2)N(p_3)$ as $\bar u(\bm k_1,s')G(k,p)u(\bm p_3,s)$. Let $p^P=(p^0,-\bm p)$. The extra pseudoscalar pion requires $\mathcal K_{23}(k^P,p^P)=-\mathcal K_{23}(k,p)$. Choose spin phases with $T=-\gamma^1\gamma^3$ and $T u(\bm p,s)^*=(-1)^{1/2-s}u(-\bm p,-s)$. In the channel phases used here the $PT$ relation is
$$
 [\mathcal K_{23}]_{s's}=(-1)^{1-s'-s}[\mathcal K_{23}]^*_{-s',-s}.
$$
For real momenta the reverse block uses $G^\ddagger=\gamma^0 G^\dagger\gamma^0$ with the two ends interchanged, giving $\mathcal K_{32}=\mathcal K_{23}^\dagger$. Examples of allowed structures are
$$
 \begin{aligned}
 S:\quad &i\gamma_5,\quad i\not k_2\gamma_5,\quad
 i\gamma_5\, k_2\cdot(p_1+p_2),\\
 A:\quad &i(\not p_1-\not p_2)\gamma_5,\quad
 \sigma^{\mu\nu}\gamma_5 k_{2,\mu}(p_1-p_2)_\nu .
 \end{aligned}
$$
Here $\sigma^{\mu\nu}=i[\gamma^\mu,\gamma^\nu]/2$. The signs under $G\mapsto G^\ddagger$ are $(+,-,+)$ and $(-,-)$, respectively. These signs specify the reverse covariants. They do not constrain a mixed block to be Hermitian by itself. This list illustrates the even and odd exchange sectors without assuming that these terms span the kernel.

For a real constant $c_S$ and $G=i c_S\gamma_5$, take the total CM, a nucleon spectator $\bm p_3=\bm p$, and a $\pi\pi$ pair in the $s$ wave. Before including the $1/\sqrt2$ of $Y_{312}$ in (5.1c), the orbital projection on the two-body leg is
$$
 [\mathcal K_{23}^{(0),S}]_{\ell_2 m_2;\bm p,0,0}
 =i c_S\sqrt{(\omega_{k_1}+M_N)(\omega_p+M_N)}
 \begin{cases}
 \dfrac{\bm\sigma\cdot\bm p}{\omega_p+M_N}, &(\ell_2,m_2)=(0,0),\\[5pt]
 -\dfrac{k_{\rm cm}}{\sqrt3(\omega_{k_1}+M_N)}\sigma_{(m_2)},&\ell_2=1,\\[5pt]
 0,&\ell_2>1 .
 \end{cases}
$$
Here $\sigma_{(-1)}=(\sigma_x+i\sigma_y)/\sqrt2$, $\sigma_{(0)}=\sigma_z$ and $\sigma_{(+1)}=-(\sigma_x-i\sigma_y)/\sqrt2$. At three-particle threshold $\bm p=0$ and $k_{\rm cm}>0$. The $s$-wave term vanishes and the $p$-wave term couples to $j=1/2$. For $I=1/2$ this is the $P_{11}$ transition. Section 9.3 also projects this term for the two pion-spectator slots.

---

## 8. Limitations

1. **Analyticity.** The shared-momentum exclusion and the self-energy cancellation address specific singularities. The $M_{12}$ test in Sec. 4 concerns a particular [HRS] subthreshold configuration. The ten-partition bounds cover the specified exchanges for a real spectator. They do not exhaust the Landau equations for higher-loop $2\leftrightarrow3$ or $3\to3$ graphs. Additional cuts on the chosen support would require a revised reduction.
2. **Accuracy in $L$.** At the highest sampled energy the physical-mass gap in $\sigma_\pi$ is about $0.342\,M_\pi^2$. This squared-mass gap does not determine the decay rate in $L$. Fourier decay of analytic pole-subtracted terms permits exponential estimates when there is a strip of analyticity. A flat $C^\infty$ switch need not have such a strip. The estimates of Sec. 1, especially close to the four-particle threshold, and control of the cutoff's energy dependence are separate issues from the matrix algebra.
3. **Spectator sums and unitarity.** The integral identities in (5.1d) use smooth, untruncated functions. The finite tests in Sec. 9.2 check the transformation given these identities and the optical theorem with an explicit switch cut. Their real PV parts and kernels are trial matrices. The switch examples in Secs. 9.2 [7] and 9.3 [7] illustrate one ordered subtraction. These tests do not compute all regular integral operators or solve the continuum one-particle-exchange pole problem with contour deformation. The radial convergence test is only for a smooth scalar example.
4. **Truncation and thresholds.** In Table 1 the Wigner rotation error on the fixed low-partial-wave subspace falls to roundoff, while the error on the entire truncated matrix grows slightly. The spectra use finite truncations and test couplings. A stable $\Delta$ or other open bound-state channel would require separate treatment.

---

## 9. Verification results

Run from the folder containing this file. The scripts require Python, NumPy, SciPy with `sph_harm_y` and SymPy. The recorded runs use Python 3.10.19 and the versions in `requirements.txt` (NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0).

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_algebra_and_spin.py &&
python3 verify_cutoffs_and_unitarity.py &&
python3 verify_fv_qc23.py
```

Each of these three scripts runs assertions and rewrites its `verify_partN_results.json` next to the script. Residuals near machine precision can vary with the numerical libraries. The absolute matrix norm used below is the maximum entry magnitude.

For a separate check of transcription and rounding, run `python3 verify_tables.py` on the archived outputs **before** regenerating them. It compares the numerical columns in Sections 4 and 9 with the three JSON files. In particular, entries reporting roundoff are specific to the recorded runs.


### 9.1 Part 1 — Isospin, Dirac algebra and spin

* **Isospin.** The first test builds the rotations $C_2,C_{10}$ independently from charge products as in Sec. 5.1. It checks their orthogonality, that of their direct sum, and the two pion assignments in $C_I$ and $C_I^t\eta C_I$. A symbolic comparison checks every entry of (5.5) after charge rotation, with independent even/odd entries in each switch. The cut and pair operators are block diagonal in $I$. The mixed test checks the charge transform of an invariant ansatz, including the absence of the $5/2$ transition. The normalization checks give $X_3Y_3=3$ on each symmetry type and $\tfrac13\sum_i|Y_i^{I;x}|^2=1/2$ for the three-body flavor projection coefficients.
* **Self-energy.** The $\sigma_+(W)$ double zero, its coefficient in Sec. 3.1 and the partial fraction (3.4) hold symbolically. With momentum along the $z$ direction the $4\times4$ matrix division gives zero remainders for one and two insertions, with denominators $(p^2-M^2)^2$ and $(p^2-M^2)^3$, respectively. The two insertions have independent coefficients. Changing the derivative subtraction gives a nonzero remainder.
* **Spin and threshold operators.** The maximum error for the spinor boost is $1.49\times10^{-14}$ and the maximum relative error for the bilinear is $2.47\times10^{-13}$. With the sign convention of Sec. 5.4 the comparison to [HRS, Table 2] gives $1.57\times10^{-12}$. Projection of the $i\gamma_5$ vertex in Sec. 7 agrees to $2.05\times10^{-15}$. All five structures in Sec. 7 are tested at four on-shell configurations with total CM energies $1.24,1.28,1.32,1.35$ GeV. Their largest parity, $PT$, reverse-block or pion-exchange error is $8.33\times10^{-17}$.

For the single-nucleon contribution in Sec. 3.3, define $V=\bar u(\bm k)\not k_2\gamma_5u(\bm 0)/\sqrt{2M_N}$ with $\bm k_2=-\bm k$ and $|\bm k|=0.2$ GeV. Its product with the reverse vertex inserts the rest projector $(1+\gamma^0)/2$. The angular projection uses both spins and both $j$ values of the $p$ wave. The $P_{11}$ component of $V V^\dagger$ in this normalization has magnitude $0.09672$. The largest entries after left projection onto $S_{11}$ and $P_{13}$ are $2.87\times10^{-18}$ and $2.47\times10^{-16}$. This is an angular test at fixed real momentum. It makes no continuation of the external $N\pi$ pair to the one-nucleon pole.

**Table 1.** Maximum entry of $\overline D^{(0)}D^{(0)}-\mathbf 1$ on the fixed $\ell^\star\le1$ subspace and on the whole truncated space at $E^\star=1.30$ GeV and $|\bm P|=0.40$ GeV.

| $\ell_{\max}$ | Error on $\ell^\star \le 1$ | Error on full truncated matrix |
|---:|---:|---:|
| 1 | $4.017\times 10^{-4}$ | $4.017\times 10^{-4}$ |
| 2 | $3.168\times 10^{-8}$ | $4.303\times 10^{-4}$ |
| 3 | $8.392\times 10^{-12}$ | $4.462\times 10^{-4}$ |
| 4 | $1.577\times 10^{-14}$ | $4.564\times 10^{-4}$ |
| 5 | $1.865\times 10^{-14}$ | $4.634\times 10^{-4}$ |
| 6 | $1.865\times 10^{-14}$ | $4.685\times 10^{-4}$ |

### 9.2 Part 2 — Spectator sums, cuts and elastic matching

In `verify_cutoffs_and_unitarity.py`, [1] and [2] produce the grids in Sec. 4. The remaining tests are recorded in `verify_part2_results.json`.

**[3] Conversion of the kernels.** For each $I$ the test starts with an asymmetric Hermitian $U$, spin-dependent pair matrices, and three momentum cells with two spins per cell. The two pion evaluations correspond to distinct arguments of the same pion-spectator slots. Fixed regular matrices stand in for the PV integrals. Three changes of the pole weights ($-0.65,0.32,0.72$ times a fixed profile) test that the *same* $K'$ works in all cases. The pole residues are built from (5.5) independently of $X,Y$. The test constructs (5.1e) and (5.1f) separately and compares the connected amplitudes $X(\mathcal A_u-M)X^\dagger$ from (5.1b) and (5.1h). The determinant comparison includes both prefactors in (5.1i).

| $I$ | Largest block-formula error | Largest connected amplitude error | Largest relative determinant error | Smallest error omitting $J$'s | Smallest error reusing $U$ |
|---|---:|---:|---:|---:|---:|
| $1/2$ | $2.34\,10^{-16}$ | $6.93\,10^{-16}$ | $2.56\,10^{-15}$ | 0.118 | 0.441 |
| $3/2$ | $2.21\,10^{-16}$ | $8.91\,10^{-16}$ | $2.22\,10^{-15}$ | 0.147 | 0.611 |

The $22$ entry itself changes by 0.0145 and 0.0178, respectively. Direct comparison of the correlator with both source factors in (5.1j) gives a largest absolute error of $1.78\times10^{-15}$. The output also separates the raw resolvent check, the three cut identities, each of the four amplitude errors, and the nested versus direct inverse. This is a matrix test of the transformation **given** a representation of the cut identities.

A second run within [3], recorded under `fragment_test`, starts with connected physical fragments and a separate fixed-spectator pair vertex. It compares a **single** solve with all cuts $\mathbb I+Q$ against extracting $B,U$, transforming to $\mathcal K$ and using (5.1h). The largest of the four block errors over three pole weights is $1.95\times10^{-16}$ for $I=1/2$ and $4.37\times10^{-16}$ for $I=3/2$. Omitting the initial $1/3$ for every connected three-particle leg multiplies the tree blocks $22,23,32,33$ by $1,3,3,9$. After iteration it changes the result by at least $1.66$. The first subtractions in this test are trial matrices too.

**[4] Summed optical theorem.** At $E^\star=1.32$ GeV with the physical masses of Sec. 4, take two radial nodes for the first pion and four tetrahedral $N\pi$ pair directions per node. Use both pion assignments on each interchange orbit, both lab spins, $S,A$ and the two $N\pi$ pair isospins. The $N\pi$ two-body external map uses the same four directions for $\ell=0,1$. The orbital coordinates for the three-body states are collocation values on the eight pion-exchange orbits. For each orbit the first pion direction is fixed, the nucleon is boosted from the pair frame and the other pion momentum follows by momentum conservation. The largest energy-conservation error is $2.22\times10^{-16}$ GeV and the smallest separation of the two pion momenta is $0.126$ GeV. In this representation $X_3$ and $Y_3$ act by the three blocks in Sec. 6.3. If $p$ is the first pion momentum and $dp$ its radial weight, the cell weight is
$$
 \frac{p^2dp}{4\pi^2\omega_\pi(p)}\,
 \frac{q_\pi^\star}{8\pi\sqrt{\sigma_\pi}}\,\frac{1}{2!\,4} .
$$
The last factors divide by the pion factorial and the number of pair directions. The diagonal cut weights relative to this weight are $(2,1,1)$ and the cross terms have the coefficients of Sec. 5.2c. The model includes spin rotations of a nonzero pair interaction and a Hermitian PV switch. Its imaginary switch part is built from the independent coefficients of (5.5) with the shared phase-space weights. The relative error of the first identity (6.7) is $2.74\,10^{-16}$ in both sectors.

All physical tests use $L_3=1/3-d_3\rho_H$, $R_3=1/3-\rho_H d_3$ and $f=\rho_H L_3$ unless a specific factor is deliberately changed in a control. The code forms (6.4) with the exterior maps on **both** ends, then adds the disconnected term only for (6.6). For $A=\sqrt\Phi\,\mathcal A\sqrt\Phi$ report $\|A-A^\dagger-2i A^\dagger A\|_{\max}/\|2i A^\dagger A\|_{\max}$. The connected column uses the corresponding expanded equation for $\mathcal M_{\rm conn}$ with the disconnected terms on the right. The last four columns change one ingredient at a time with the **same** inputs.

| $I$ | Full | Connected | Swap $L,R$ | Omit switch cut | Use $1$ for $1/3$ | Keep only $N$ externally |
|---|---:|---:|---:|---:|---:|---:|
| $1/2$ | $1.15\,10^{-15}$ | $2.03\,10^{-15}$ | 0.148 | 0.431 | 0.647 | 0.946 |
| $3/2$ | $6.26\,10^{-16}$ | $1.21\,10^{-15}$ | 0.232 | 0.240 | 0.650 | 0.913 |

With the unscaled measure the largest relative error across the four blocks of (6.6) is $9.88\,10^{-16}$. The zero-mixing and zero-pair-interaction limits give relative residuals below $1.1\,10^{-15}$. Setting $f=0$ reproduces the elastic amplitude to the recorded precision. The calculation tests finite on-shell cells with prescribed cut weights and a trial PV kernel. It is not a continuum quadrature of a singular exchange propagator.

There is also an independent solve in the physical coordinates of this **all-open** model. Let $k$ be the trial physical kernel before projection by $Y$, $B_3$ the pair input, and $G_{\rm PV}$ the Hermitian switch part. Set
$$
 V=(1+B_3G_{\rm PV})^{-1}B_3,\qquad
 u=\sqrt\Phi\,[k+{\rm diag}(0,X_3 V X_3^\dagger)]\sqrt\Phi .
$$
In these cells $r=-i\Omega$ and $\Omega Y=X^\dagger\Phi$. Thus $X L Y=1+iXdX^\dagger\Phi$ and $Y^\dagger r L Y=-i\Phi+\Phi XdX^\dagger\Phi$. Equivalently one can first absorb the real switches into $V$ and iterate the two resulting physical kernels together with the cut $-i\Phi$. The code computes $(1-iu)^{-1}u$ without forming any $L,R,f$ or $\mathcal T$. The relative differences of the **amplitudes** from the spectator construction are $4.31\times10^{-16}$ and $5.21\times10^{-16}$. This simplification uses the absence of real closed-pair entries in $r$.

**[5] Table 2.** A separate scalar model has one spectator integration and a smooth exchange-like kernel. The radial integral is split at the pair threshold with a square-root change of variables on each side. The square roots of the quadrature weights are placed on the two ends of each kernel. This makes the identity tested here $\mathcal T-\mathcal T^\dagger=-2i\mathcal T^\dagger({\rm Im}\,\mathcal F_\infty)\mathcal T$, an **intermediate** resolvent test. Differences from 64 nodes measure numerical stability, without providing an error bound.

| Total nodes | $\mathrm{Re}\,T_{22}$ | $\mathrm{Im}\,T_{22}$ | Absolute identity residual | Difference from 64 |
|---:|---:|---:|---:|---:|
| 6 | 45.833805966087 | 24.782856272505 | 7.44e-15 | 6.69e-09 |
| 10 | 45.833805974196 | 24.782856279717 | 2.13e-14 | 4.40e-09 |
| 14 | 45.833805971338 | 24.782856275393 | 7.17e-15 | 7.81e-10 |
| 18 | 45.833805971555 | 24.782856275725 | 7.11e-15 | 3.85e-10 |
| 24 | 45.833805971820 | 24.782856276130 | 7.76e-15 | 9.93e-11 |
| 32 | 45.833805971760 | 24.782856276038 | 2.14e-14 | 1.06e-11 |
| 48 | 45.833805971766 | 24.782856276047 | 7.50e-15 | 8.32e-13 |
| 64 | 45.833805971766 | 24.782856276047 | 2.13e-14 | 0.00e+00 |

**[6] Closed channel.** At $E^\star=1.19$ GeV, the six subthreshold pair samples have $0.0738\le H\le0.953$ (rounded). The two forms of (6.0b) agree to $3.55\,10^{-15}$, while adding $\rho_{\rm tot}$ to the shifted inverse changes the pair amplitude by $7.01$. With noncommuting matrices $\|[K_{33},f]\|_{\max}=0.0327$. Comparing the elastic amplitude from (6.5) with the full block solve gives $7.32\,10^{-15}$, versus $0.204$ on substituting $\mathcal T_{33}$ in that inverse. Independently extracting $K_{\rm eff}=\mathcal T_{22}(1-\rho_2\mathcal T_{22})^{-1}$ gives agreement to $3.97\,10^{-15}$. The correction to $K_{22}$ in this example has size $5.26$. For the determinant identity below (6.5) we also set $F_3=f$ and use a Hermitian trial $F_2=\mathrm{diag}(0.010,0.010,-0.006,-0.006)$. The relative factorization error is $2.22\times10^{-16}$ with the kernel and $1.05\times10^{-3}$ with the amplitude in the inverse. The residuals and scales here refer to the specified trial matrices.


**[7] An ordered PV integral.** As a separate check on (5.1d), take the $N$ spectator at rest at $W_{\rm tot}=1.32$ GeV, with physical masses. Keep one labeled pion switch, dividing out the outer spectator weight, spin delta and flavor coefficient. Put $w=W_{\rm tot}-M_N$, $q^2=w^2/4-M_\pi^2$, $h(k)=H_\pi(k)^2$ and
$$
 D(k)=\frac{h(k)}{4\omega_\pi(k)^2[w-2\omega_\pi(k)]},\quad
 v_0=1,\quad v_1=\sqrt3\, k_z/q,\quad
 z(k)=1+0.6 x+0.15 x^2,\quad x=\frac{k^2-q^2}{M_\pi^2}.
$$
Use the TOPT extension with the same $h$ in both terms. The right leg expressed in the left coordinates is $v_\ell z(k)$. Reprojection on the pair shell gives $v_\ell z(q)=v_\ell$. Write $S=L^{-3}\sum_{\bm k}$ and $I=\mathrm{PV}\int d^3k/(2\pi)^3$. The two quantities compared are
$$
 S[D v_\ell^2 z]-(S-I)[D v_\ell^2]
 \quad\text{and}\quad J_R=I[D v_\ell^2 z] .
$$
Their difference is a sum-minus-integral of a regular function because $z-1$ cancels the pole. The script does the two PV integrals separately by Cauchy quadrature and also integrates the pole-cancelled difference. The latter comparison has error below $10^{-15}$. The table gives absolute errors of the displayed comparison. All eleven sizes are in the JSON.

| $M_\pi L$ | $\ell=0$ | $\ell=1$ |
|---:|---:|---:|
| 6 | 8.02e-4 | 1.30e-3 |
| 10 | 2.36e-5 | 1.97e-4 |
| 14 | 1.05e-4 | 3.04e-4 |
| 40 | 1.43e-6 | 5.43e-6 |
| 80 | 2.36e-7 | 6.63e-7 |
| 160 | 4.89e-9 | 1.44e-8 |
| 240 | 4.43e-10 | 1.23e-9 |

The errors oscillate with $L$. Dropping $J_R$ leaves $0.00860$ and $0.0203$ at $M_\pi L=240$. This one open-pair example illustrates the ordered subtraction. It supplies neither a general rate nor the full regular operators used in the formal derivation.

**[8] Open and closed pair momenta together.** At the same $E^\star$ as in [4], add two subthreshold radial nodes in each of the $N$-even and two pion-spectator $s$-wave slots, with both spins. These have real $\rho_H$, $0.2756\le H\le0.9923$, and zero external phase-space weight. They couple to open states through the interaction kernels. In this test the switch has support only between open nodes. This choice permits a reference calculation independent of the enlarged nested solve.

In the nested solve use shifted pair inverses throughout. For the reference use the unshifted inverse and $\rho_{\rm tot}$ in the closed pair amplitude $d_c$, where $c$ labels the extra nodes. With $r_c=\rho_{H,c}$ including quadrature weights, set $f_c=r_c/3-r_c d_c r_c$. First replace the physical input $k$ of [4] by
$$
 k_{oo}-k_{oc} f_c(1+k_{cc} f_c)^{-1} k_{co},
$$
where $o$ collects **both** physical channels. Then perform the direct physical solve of [4]. The table reports relative errors in the same unit-flux normalization. The last two columns repeat the nested solve with the subthreshold shift counted twice, keeping the reference fixed.

| $I$ | Amplitude vs reference | Optical theorem | Amplitude with duplicate shift | Optical theorem with duplicate shift |
|---|---:|---:|---:|---:|
| $1/2$ | 4.35e-16 | 8.60e-16 | 4.55e-4 | 4.30e-16 |
| $3/2$ | 5.08e-16 | 6.37e-16 | 8.71e-4 | 4.25e-16 |

The duplicate **real** shift preserves Hermiticity in this test. Thus a small unitarity residual alone would miss the normalization error identified by elastic matching.

### 9.3 Part 3 — Finite-volume examples

Tests [1]–[6] in `verify_fv_qc23.py` use $M_N=1.1$ GeV and $M_\pi=0.3$ GeV. Test [7] uses the physical masses of Sec. 4. The trial spectra in `verify_part3_results.json` illustrate the implementation only. In particular, their pair interactions need not be those of QCD at these masses.

**Prescription for [1]–[4] and [6].** For pair four-momentum $P_2$ the code uses the on-shell-equivalent denominator $2\omega_1[(P_2-k_1)^2-m_2^2]$ with $k_1^0=\omega_1$. The same Gaussian regulator is used in sum and subtraction. This keeps the positive-energy residue of (5.7), dropping its smooth off-pole changes as described there. In the CM let $s=P_2^2$, $t=q^{\star2}$, $\omega_k=\sqrt{m_1^2+k^2}$ and $\omega_q=(s+m_1^2-m_2^2)/(2\sqrt s)$. The diagonal integral is
$$
 -\frac{1}{8\pi^2\sqrt{s}}\,\widetilde{\mathrm{PV}}
 \int_0^\infty dk\, k^2(k^2/t)^\ell e^{-\alpha(k^2-t)}
          \frac{1+\omega_q/\omega_k}{k^2-t}.
$$
The code splits the numerator as $2-(k^2-t)/[\omega_k(\omega_k+\omega_q)]$, handles the pole term by polynomial division and error functions, and uses 96 Gauss–Legendre nodes for the regular term. For $t<0$ the continued subtraction is the ordinary integral **minus** $\sqrt{-t}/(8\pi\sqrt s)$. At $\sqrt s=1.32$ GeV the shift is $0.00559218$. Test [6] checks this against direct quadrature for $\ell=0,1,2$ and $\alpha=1.5,4$ GeV$^{-2}$ with maximum error $1.04\times10^{-16}$. In a moving closed pair $\mathrm{Im}\,F_{00,10}=1.98\times10^{-4}$ and the parity-adjoint residual of Sec. 5 is $1.58\times10^{-18}$.

**Table 3.** Test [1] uses $M_\pi L=6$, $\bm P=(0,0,1)2\pi/L$, and lab energy $E=1.55$ GeV. The first three entries are diagonal matrix elements of $F_2$. The last column is the largest change of the four listed elements from $\alpha=0.80$ GeV$^{-2}$. The momentum cube encloses the inverse boost of the sphere of radius $k_c=\sqrt{\max(0,t)+40/\alpha}$. This uses the lab bound $(E k_c+|\bm P|\sqrt{k_c^2+M_N^2})/\sqrt{s}$. Changing the Gaussian tail from exponent $-40$ to $-52$ changes the matrix by at most $2.50\times10^{-16}$ here. Increasing the radial rule from 96 to 160 nodes changes the subtraction by at most $8.33\times10^{-17}$.

| $\alpha$ [GeV$^{-2}$] | $n_{\max}$ | $F_{00}$ | $F_{10}$ | $F_{11}$ | $F_{00,10}$ | Max change |
|---:|---:|---:|---:|---:|---:|---:|
| 12.00 | 8 | 0.0031676213 | 0.0138399464 | $-0.0021743769$ | $-0.0074320455$ | 1.04e-5 |
| 6.00 | 11 | 0.0031673163 | 0.0138298019 | $-0.0021639598$ | $-0.0074322991$ | 3.10e-8 |
| 3.00 | 15 | 0.0031673152 | 0.0138298325 | $-0.0021639438$ | $-0.0074322950$ | 2.91e-10 |
| 1.50 | 21 | 0.0031673152 | 0.0138298328 | $-0.0021639436$ | $-0.0074322950$ | 1.94e-11 |
| 0.80 | 28 | 0.0031673152 | 0.0138298328 | $-0.0021639436$ | $-0.0074322950$ | 0 |

**Table 4.** Test [2] uses the same $L,\bm P$ and $\alpha=3$ GeV$^{-2}$. It compares the $N\pi$ level coupling to the $j=3/2$, $\ell^\star=1$, $\mu=+3/2$ component ($G_2$) using lab spin with Wigner rotations and the pure CM-spin calculation. **Both energies are lab energies.** The reference is $E_{\rm ref}=1.6331631431$ GeV. The CM interaction is truncated to $s,p$ waves and only the lab truncation changes.

| $\ell_{\max}$ | $E$ with lab spin [GeV] | $\lvert E-E_{\rm ref}\rvert$ [GeV] |
|---:|---:|---:|
| 1 | 1.6331614239 | 1.719e-6 |
| 2 | 1.6331635072 | 3.641e-7 |
| 3 | 1.6331631360 | 7.068e-9 |
| 4 | 1.6331631430 | 4.022e-11 |

**Maximal-isospin comparison [3].** At $M_\pi L=5$, $\bm P=0$, $I=5/2$ and zero divergence-free three-body kernel, the script searches for a pole of $(\widehat{\mathcal K}_{2,L}^{-1}+\widehat F+\widehat G^H)^{-1}$ overlapping the $N(\bm 0)$, $\pi\pi$ $s$-wave spin-up basis state. The poles for $\alpha=6,3$ GeV$^{-2}$ are 1.72300364 and 1.72300172 GeV. At the first root the squared projection onto the two near-zero eigenvectors is 0.365. This diagnostic uses parameters motivated by [HRS, Sec. 5], including $g_{\rm BW}=14.5$, $s_\Delta=(4.5M_\pi)^2$, their lower boundaries $0,M_N^2+2M_\pi^2$, a trial $P_{31}$ background and the triple switch regulator. It is a separate illustration with a stable $\Delta$. It supplies no check of the treatment of an open bound-state channel in the coupled derivation.

**Table 5.** Test [4] uses a reduced **coupled** $I=1/2$, $G_{1g}$ model with $M_\pi L=5$, $\bm P=0$ and $1.711\le E\le1.729$ GeV, above breakup at 1.700 GeV. Only zero spectator momentum lies in the support of (4.3). Lower bounds on the energies for a nonzero spectator shell are 1.76871 GeV ($N$) and 1.73104 GeV ($\pi$). Keep the $P_{11}$ two-body wave, three-body pair $s$ waves in the order $N$-even, $\pi$ with pair isospin $3/2$, $\pi$ with pair isospin $1/2$, and two spin rows. Take $q^\star\cot\delta=(-1.15,-0.90,-2.00)$ GeV for those three pairs, $K_{33}=0$, and $K_{22}=k_{\rm shift}+15\,\mathrm{GeV}/(E-M_N)$. The projection of Sec. 7 gives the mixed row for each spin,
$$
 B_i=-i c_{23} k^\star\sqrt{\frac{\omega_{N,i}+M_N}{\omega_{k}+M_N}}\,y_i,
 \qquad y=(1/\sqrt2,\sqrt{2/3},-1/\sqrt3).
$$
Here $k^\star$ is the two-body nucleon momentum magnitude, $\omega_k=\sqrt{M_N^2+k^{\star2}}$, $\omega_{N,1}=M_N$ and $\omega_{N,2}=\omega_{N,3}=(s+M_N^2-M_\pi^2)/(2\sqrt s)$ with $s=(E-M_\pi)^2$. The incoming pion-spectator pair has a moving nucleon even at zero spectator momentum. Both spin rows agree with direct angular projection of $\bar u i\gamma_5 u$ within $2.23\times10^{-15}$ before multiplying by $c_{23}$.

With $J=\widehat{\mathcal K}_{2,L}^{-1}+\widehat F+\widehat G^H$ and $f_2$ the two-channel cut in this wave, the script finds zeros of
$$
 \det\begin{pmatrix}
 1+f_2K_{22}-f_2B\widehat F B^\dagger/3 & f_2B\widehat F\\
 -\widehat F B^\dagger & J
 \end{pmatrix}
 =\det J\,(1+f_2K_{22}-f_2B\widehat F_3 B^\dagger).
$$
This restores the pair pole factor when locating the decoupled crossing. At $\alpha=5$ GeV$^{-2}$, tuning $k_{\rm shift}=-481.96088037$ gives the two decoupled roots at $1.72113136$ GeV. Their numerical separation is $8.88\times10^{-13}$ MeV, which rounds to zero in the table. At every nonzero coupling the code checks both spin null vectors of the original $8\times8$ matrix $1+\widehat{\mathcal F}\widehat{\mathcal K}$. The maximum residual is $9.81\times10^{-13}$. Changing to $\alpha=3$ GeV$^{-2}$ at the same $k_{\rm shift}$ moves these roots by at most $5.39\times10^{-7}$ GeV. This variation is a regulator check for the example.

| $c_{23}$ [GeV$^{-2}$] | Lower level [GeV] | Upper level [GeV] | Splitting [MeV] |
|---:|---:|---:|---:|
| 0 | 1.72113136 | 1.72113136 | 0.00000 |
| 1000 | 1.72060160 | 1.72164119 | 1.03959 |
| 2000 | 1.72005198 | 1.72213116 | 2.07918 |
| 4000 | 1.71889382 | 1.72305212 | 4.15830 |
| 6000 | 1.71765937 | 1.72389626 | 6.23689 |

Finally [5] checks the support at $E=1.45$ GeV below $E_{\min}=1.47898$ GeV. The two gaps $s_X-\max\sigma_X$ are 0.1025 and 0.0960 GeV$^2$, respectively, so both spectator cutoffs vanish.

**Spinful reprojection [7].** This check uses the two-body sum function and the $G^H_{N\pi}$ routine of this script, with the physical masses and kinematics of Sec. 9.2 [7]. Keep the $N(\bm 0)$ row of (5.1d) and divide out its spectator measure. Use a test $32$ column with only pion-spectator components, in the $N\pi$ pair $s$ wave. For each pair isospin $a$ take
$$
 u_{\pi,a}(\bm k)=z(k)\,[U_{a0}+v_1(\bm k)U_{a1}]
$$
with independent complex $2\times2$ lab-spin matrices, and $z,v_1$ as in Sec. 9.2 [7]. The projected side evaluates both pion terms of $X_3$ at $\pm q\hat{\bm k}$, integrates over $\hat{\bm k}$ with $Y_{312}/\sqrt2$, and applies $F_N$. The switch side uses (5.5) and subtracts the ordered PV integral. This time $G$ uses $H_\pi(k)^2/[2\omega_\pi(k)(w^2-2w\omega_\pi(k))]$ while the $F$ summand has the Gaussian with $\alpha=45$ GeV$^{-2}$ in place of $H_\pi(k)^2$.

For these $\ell=0,1$, $m=0$ rows, complete cubic shells average $v_1$ to zero and $v_1^2$ to $k^2/q^2$. At $M_\pi L=6,14,20$ a direct vector sum and shell grouping agree within $6.15\times10^{-16}$. The larger volumes use shell grouping. The maximum entry errors for $I=1/2,3/2$ are $1.75\times10^{-5},1.49\times10^{-5}$ at $M_\pi L=40$ and $4.71\times10^{-9},4.02\times10^{-9}$ at 240. Dropping the PV integral at 240 leaves $0.0385,0.0329$. These are checks of a specific mixed leg with two different regular extensions. The large volumes distinguish a persistent missing integral from a finite-volume remainder.

---

## References

* **[BHS]** R. A. Briceño, M. T. Hansen and S. R. Sharpe, [Relating the finite-volume spectrum and the two-and-three-particle $S$ matrix for relativistic systems of identical scalar particles](https://arxiv.org/abs/1701.07465), Phys. Rev. D 95, 074510 (2017). See Sec. II and Apps. B–C.
* **[HRS]** M. T. Hansen, F. Romero-López and S. R. Sharpe, [Finite-volume formalism for $N\pi\pi$ at maximal isospin](https://arxiv.org/abs/2509.24778v2). See Secs. 2–3, Apps. A–B and D.
* **[RS]** F. Romero-López and S. R. Sharpe, [Accessing the Wess-Zumino-Witten term using Lattice QCD](https://arxiv.org/abs/2609.05006). See App. D for the coupled scalar blocks.
* **[BS]** T. D. Blanton and S. R. Sharpe, [Relativistic three-particle quantization condition for nondegenerate scalars](https://arxiv.org/abs/2011.05520), Phys. Rev. D 103, 054503 (2021). See Sec. VIII and Apps. C–D.
* **[DS]** Z. T. Draper and S. R. Sharpe, [Three-particle formalism for multiple channels](https://arxiv.org/abs/2403.20064), JHEP 07 (2024) 083. See App. G.
* **[BHSS]** R. A. Briceño, M. T. Hansen, S. R. Sharpe and A. P. Szczepaniak, [Unitarity of the infinite-volume three-particle scattering amplitude arising from a finite-volume formalism](https://arxiv.org/abs/1905.11188), Phys. Rev. D 100, 054508 (2019).
* **[Wu et al.]** J. Wu, M. Döring and M. Mai, [Three-body dynamics of the Roper resonance](https://arxiv.org/abs/2611.17139).
* Related background includes D. Severt, M. Mai and U.-G. Meißner, [Particle-dimer approach for the Roper resonance in a finite volume](https://arxiv.org/abs/2212.02171), and S. R. Sharpe, [Three-particle scattering amplitudes from lattice QCD](https://arxiv.org/abs/2601.04147).

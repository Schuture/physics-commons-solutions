# Sharp Lower Bounds, Exact Low-Dimensional Optima, and Exact Witnesses for Instantaneously Lumped Markov Dissipation (PC-011484)

**Verdict: `partial`.** We obtain four rigorous theorems on $V_n(P)$ and $V_\infty(P)=\inf_Q \sigma(Q)$ (in units of $k_B=1$ per unit time, over all finite irreducible bidirectional jump generators $Q$ of arbitrary dimension and unrestricted rates reproducing $P$ exactly), certify a continuous dual lower bound for the special-branch infimum $V_\infty^{\mathrm{spec}}(P_{1/20})$, and exhibit 13 exact rational special-branch witnesses—including an exact $N=3$ ($n=4$) witness refuting the Sec. 8 statement of `arXiv:2609.14623v2` that the special-branch optimum did not improve from two to three phases. What remains open is clearly delineated in Section 8: (i) whether $V_\infty(P_{1/20})=V_\infty^{\mathrm{spec}}(P_{1/20})$, (ii) closing the remaining gap $V_\infty(P_{1/20})\in[2.470313,\,2.732016]$ (exact rational upper bound; numerical $N=36$ special-branch optimum $2.727792$), (iii) whether $V_\infty(P_q)$ is attained at finite hidden dimension (for unrestricted or special-branch realizations), and (iv) an exact closed-form characterization of $V_\infty(P)$ for general lumped Markov laws.

---

## 1. Setup, Notation, and Prior Literature

Let $P$ be the stationary ergodic path law of an instantaneously lumped finite irreducible bidirectional CTMC $(Q,\pi,h)$ on a finite state space $\mathcal{X}$ with lumping map $h:\mathcal{X}\to\mathcal{A}$, where labels are even under time reversal, off-diagonal rates satisfy $Q_{xy}>0 \iff Q_{yx}>0$, $\pi Q=0$, $\sum_x\pi_x=1$, and microscopic entropy production rate is
$$
\sigma(Q) = \sum_{\{x,y\}\subset\mathcal{X}:\, Q_{xy}>0} J(\pi_x Q_{xy}, \pi_y Q_{yx}), \qquad J(x,y) := (x-y)\log\frac{x}{y} \quad (x,y>0),\quad J(0,0):=0.
$$
Note that $J$ is jointly convex and positively $1$-homogeneous on $\mathbb{R}_{\ge 0}^2$, hence subadditive: $J(\sum_a x_a,\sum_a y_a)\le\sum_a J(x_a,y_a)$ (by summing the log-sum inequality for $(x_a,y_a)$ and $(y_a,x_a)$).

For the time-symmetric two-block renewal family $P_q$ ($0<q<1$) of `arXiv:2609.14623v2` on $\mathcal{A}=\{A,B\}$, consecutive dwells alternate independently between $A\sim\mathrm{Exp}(s)$ and $B\sim f_q$, where
$$
s=1+q,\quad d=2s,\quad c=1+q+q^2,\quad b=\frac{2q}{s},\quad p(z)=z^2+dz+c=(z+\ell_q)(z+H_q),
$$
with $\ell_q=s-\sqrt{q}$, $H_q=s+\sqrt{q}$, and Laplace transform
$$
\hat f_q(z) = \frac{bz+c}{p(z)} = \int_0^\infty e^{-zu} f_q(u)\,du.
$$
The $B$-dwell density is
$$
f_q(u) = e^{-su}\!\left[\frac{2q}{s}\cosh(\sqrt{q}\,u) + \frac{1-q+q^2}{\sqrt{q}}\sinh(\sqrt{q}\,u)\right] \qquad (u>0),
$$
with exact moments directly from $p(z)\hat f_q(z)=bz+c$:
$$
f_q(0+) = \lim_{z\to\infty} z\hat f_q(z) = b = \frac{2q}{s}, \qquad m_B = -\hat f_q'(0) = \frac{d-b}{c} = \frac{2}{s}, \qquad m_{2,B} = \hat f_q''(0) = \frac{6}{c},
$$
(check: $p(z)\hat f_q(z)=bz+c\implies p(0)m_B=d-b=\frac{2s^2-2q}{s}=\frac{2c}{s}\implies m_B=\frac{2}{s}$, and $2m_B d - c m_{2,B} = 2\implies c m_{2,B} = \frac{4d}{s}-2 = 8-2 = 6\implies m_{2,B}=\frac{6}{c}$). Consequently:
- Cycle transition rate $r_B = \frac{1}{m_A+m_B} = \frac{1}{1/s+2/s} = \frac{s}{3}$, stationary probability $\pi(A)=\frac{1}{3}$, $\pi(B)=\frac{2}{3}$.
- Squared coefficient of variation $\mathrm{CV}_B^2 = \frac{m_{2,B}}{m_B^2}-1 = \frac{3s^2}{2c}-1 = \frac{1+4q+q^2}{2c}\in(\frac12,1)$, and $\lambda_B := \frac{1-\mathrm{CV}_B^2}{1+\mathrm{CV}_B^2} = \frac{m_B^2-a^2}{a^2} = \frac{(1-q)^2}{3s^2}$ where $a^2=\frac12 m_{2,B}=\frac{3}{c}$.
- Onset parameter $\rho_B := \sqrt{f_q(0+)m_B} = \frac{2\sqrt{q}}{s}\in(0,1)$, so $1-\rho_B^2 = \left(\frac{1-q}{s}\right)^2 = 3\lambda_B$.
- Renewal cycle ($A\to B$) Fano factor $F_{\mathrm{cyc}} = \frac{\mathrm{Var}(T_A)+\mathrm{Var}(T_B)}{(m_A+m_B)^2} = \frac{1/s^2+6/c-4/s^2}{9/s^2} = \frac{1+3q+q^2}{3c}$.
- Pooled traffic ($A\leftrightarrow B$, rate $2r_B$) waiting-time squared coefficient of variation $\varepsilon_{\mathrm{traf}}^2 = \frac{(m_{2,A}+m_{2,B})/2}{((m_A+m_B)/2)^2}-1 = \frac{1/s^2+3/c}{9/(4s^2)}-1 = \frac{7+19q+7q^2}{9c}$.
- Three-state ring realization ($N=2$ phases in $B$, $(t_1,t_2)=(q,1)$): $\sigma_{\mathrm{ring}}(q)=(1-q)\log(1/q)$, giving $2.8459456599\ldots$ at $q=1/20$.

**Prior literature actually opened and checked:**
- **Aznagulov (`arXiv:2609.14623v2`, Nov 2026):** Proves fixed-$n$ attainment and lower semicontinuity (Theorems 1–3), priced phase-diagram representation $G_\kappa(P)=\min_n[V_n(P)+\kappa n]$ (Theorem 5), phase-type cancellation equations for $P_q$ (Theorem 6), the four-phase off-special-branch example (Proposition 7), the uniform floor $\sigma\ge 4r_C D_{\mathrm{CM}}(f_C)$ (Theorem D) giving $V_\infty(P_{1/20})\ge 0.1025$ (Table 1; TV witness $0.0304$), and exact rational witnesses $\sigma_{N=4}<2.760419$, $\sigma_{N=5}<2.739512$, $\sigma_{N=6}<2.736108$ (Proposition 11, Sec. 8, line 409). Sec. 8 (line 425) writes that in their searches the special-branch optimum "did not improve when passing from two to three phases, and improved at four, five and six phases." (The unpublished citation `AznagulovTwoPrices` referenced in v2's bibliography was not opened.) We also inspected the abstracts of `arXiv:2609.37205` and `arXiv:2611.27406` (no overlap with these dissipation bounds).
- **Skinner & Dunkel (`arXiv:2105.08681`, PRL 127, 198101, 2021):** Waiting-time estimator for coarse-grained two-state Markov processes. In `Supplementary_information.tex` (line 325), assuming $N=2$ internal states in $A$ with $\langle t\rangle_A=\langle t\rangle_B=1$ ($r_A=1/2$), they obtain the small-$\sigma$ expansion $\theta = \langle t^2\rangle_A = 1+\mathrm{CV}_A^2 \sim 2-\sigma/4$ (note line 269 of their SI has a typo `1-\sigma/16`, while line 325 gives `2-\sigma/4`).
- **Pietzonka & Coghi (`arXiv:2305.15392`, PRE 109, 064128, 2024):** Level-2.5 bounds on general counting observables, including the multi-edge flow Fano bound Eq. (`eq:localbound_flow`) (explicitly proved valid for multi-edge flow observables in Sec. `sec:multiedge_fano`, line 856) and the multi-edge traffic waiting-time bound Eq. (`eq:localbound_wtd`) (proved valid for multi-edge traffic observables in Sec. `sec:multiedge_wtd`). Note that the flow waiting-time bound Eq. (`eq:localbound_flow_wtd`) is weaker than `eq:localbound_flow` below $\bar\sigma_c\simeq 7.1763$, whereas for $P_q$ the renewal property ensures $F_{\mathrm{cyc}}=\mathrm{CV}_{\mathrm{cyc}}^2$ identically, so the stronger `eq:localbound_flow` applies rigorously.
- **Dieball & Godec (`arXiv:2412.02675v3`, JCP 2025), Ehrich (`arXiv:2105.08803v2`, J. Stat. Mech. 2021), and Seifert (`arXiv:2512.07772`, Nat. Rev. Phys. 8, 493–507, 2026):** Reviewed to confirm that no sharper closed-form universal all-$n$ lower bound on $V_\infty(P_q)$ or exact $V_3(P_q)$ proof was already known.

---

## 2. Main Results Summary

1. **Theorem 1 (Exact Single-Reset Reduction):** For any stationary ergodic alternating renewal process $P$ on $\{A,B\}$ with $\mathrm{Exp}(s)$ $A$-dwells and finite-mean $B$-dwell density $f_B$, $V_{N+1}^{\mathrm{unrestricted}}(P)=V_N^{\mathrm{reset}}(P)$ for all $N\ge 1$, and $V_\infty^{\mathrm{unrestricted}}(P)=V_\infty^{\mathrm{reset}}(P)$. This eliminates multi-$A$ architectures completely for $P_q$.
2. **Theorem 2 (Universal Observable Onset, $\mathrm{CV}^2$, and Coupled Dissipation Floor):** For any stationary ergodic finite-alphabet law $P$ and proper nonempty subset $C$ with visit rate $r_C$, onset density $f_C(0+)\in[0,\infty)$, mean $m_C$, and $\mathrm{CV}_C^2$, setting $\rho_C=\sqrt{f_C(0+)m_C}$, $\lambda_C=\frac{1-\mathrm{CV}_C^2}{1+\mathrm{CV}_C^2}$, and $h(y)=2\sqrt{y}\log\frac{1+\sqrt{y}}{1-\sqrt{y}}$, every finite irreducible bidirectional realization of any dimension and unrestricted rates satisfies:
   $$
   V_\infty(P) \ge r_C \inf_{S_2\in(\lambda_C,1)} \left[\max\!\big(h(S_2),\,\mathbf{1}_{\rho_C<1}h(1-\rho_C^2)\big) + \frac{4\lambda_C S_2}{S_2-\lambda_C}\right] \quad (\mathrm{CV}_C^2<1),
   $$
   plus standalone onset bound $r_C h(1-\rho_C^2)$ ($\rho_C<1$) and internal bound $2r_C(1-\mathrm{CV}_C^2)/\mathrm{CV}_C^2 > 4r_C\lambda_C$ ($\mathrm{CV}_C^2<1$). **Corollary for $P_q$ ($0<q<1$):**
   $$
   V_\infty(P_q) \ge \frac{2}{3}(1-q)\log\frac{1}{q} + \frac{2(1-q)^2}{3(1+q)}.
   $$
   At $q=1/20$, this yields $V_\infty(P_{1/20})\ge 2.4703129796\ldots$, which is **24.1×** above `2609.14623v2`'s floor $0.1025$ (and **54.9×–57.6×** above v2 Table 1 at $q\in[0.3,0.8]$), strictly beating Pietzonka–Coghi (`eq:localbound_flow`: $1.54116$; `eq:localbound_wtd`: $0.72630$) and rigorously establishing Skinner–Dunkel's small-$\sigma$ expansion $\theta\ge 2-\sigma/4$ for all $N$.
3. **Theorem 3 (Exact Three-State Optimum for all $0<q<1$):** $V_3(P_q)=(1-q)\log(1/q)$, uniquely attained (up to relabeling) by the 3-state ring ($N=2$, $(t_1,t_2)=(q,1)$).
4. **Theorem 4 (Exact Asymptotics as $q\to 1^-$ and $q\to 0^+$):**
   - As $q\to 1^-$ ($\epsilon=1-q$): $V_\infty(P_q)=\epsilon^2+\frac12\epsilon^3+O(\epsilon^4)$, with $0\le V_3(P_q)-V_\infty(P_q)\le \frac{1}{36}\epsilon^4+O(\epsilon^5)$.
   - As $q\to 0^+$: $\lim_{q\to 0^+}\frac{V_\infty(P_q)}{(1-q)\log(1/q)}=\frac23$. Explicitly, an $N=3$ ($n=4$) birth-death special-branch chain (strictly positive for all $0<q\le e^{-5}$) achieves
     $$
     V_4(P_q) \le \frac{2}{3}\log\frac{1}{q} + \frac{2}{3}\log\log\frac{1}{q} + \frac{2+\log 2}{3} + o(1).
     $$
5. **Exact Rational Special-Branch Witnesses & Refutation of `2609.14623v2` Sec. 8:** 13 exact rational witnesses verified by `fractions.Fraction` Theorem 6 identities, strict positivity, full reset CTMC stationarity, exact `sympy` transfer functions ($N=3$), and 40-digit `mpmath.iv` enclosures of $\sigma$. In particular, `exact_q05_N3.json` proves $V_4(P_{1/20})\le 2.7660136386 < 2.8459456599 = V_3(P_{1/20})$ (directly refuting v2 Sec. 8), and `exact_q05_N8.json` proves $V_9(P_{1/20})\le 2.7320152827$ (improving v2's best exact witness $2.736108$ by $0.00409$).
6. **Certified Continuous Dual Bound on the Special Branch:** Using the exact rational dual certificate `spec_dual_q05.json` verified in `verify_spec_dual.py` (30-digit `mpmath.iv` on objective, $\psi(0)>0$, boundary, corner, cross strips, and both diagonal bands; vectorized outward-rounded float64 intervals with $\ge 10^{-14}$ padding on basic ops, $10^{-13}$ on `exp`/`log`/`k*`, and $10^{-12}$ on $\Phi$ for the bulk square), we prove
   $$
   V_\infty^{\mathrm{spec}}(P_{1/20}) \ge 2.72371972733.
   $$
   Combined with `reproduce_special_branch.py` ($N=36$ optimal grid: $2.72779217$, `max_res=3.87e-9`), the special-branch infimum is bracketed within $0.00407$ ($0.15\%$): $V_\infty^{\mathrm{spec}}(P_{1/20})\in[2.723720,\,2.727793]$.

---

## 3. Proofs of Theorems 1–4

### Theorem 1 (Exact Single-Reset Reduction)

**Statement.** Let $P$ be a stationary ergodic alternating renewal process on $\{A,B\}$ with $A$-dwells $\sim\mathrm{Exp}(s)$ ($s>0$) and finite-mean $B$-dwell density $f_B$ ($m_B\in(0,\infty)$). Let $V_n^{\mathrm{unrestricted}}(P)$ be the infimum of $\sigma(Q)$ over all $n$-state finite irreducible bidirectional CTMCs $(Q,h)$ realizing $P$ exactly, and $V_N^{\mathrm{reset}}(P)$ the infimum over $(1+N)$-state ones with $|h^{-1}(A)|=1$. Then $V_{N+1}^{\mathrm{unrestricted}}(P)=V_N^{\mathrm{reset}}(P)$ for every $N\ge 1$, and $V_\infty^{\mathrm{unrestricted}}(P)=V_\infty^{\mathrm{reset}}(P)$.

**Proof.** The inequality $V_{N+1}^{\mathrm{unrestricted}}(P)\le V_N^{\mathrm{reset}}(P)$ is immediate because every $N$-phase reset realization has $1+N$ states.

Conversely, let $(Q,\pi,h)$ be any $(N+1)$-state irreducible bidirectional realization of $P$, with $A=h^{-1}(A)$, $B=h^{-1}(B)$, $|A|\ge 1$, $|B|=m\le N$. Set $r:=\sum_{a\in A,j\in B}\pi_a Q_{aj}$. Since $A$-dwells have mean $1/s$, ergodicity gives $r/\pi(A)=s$. Define a $(1+m)$-state chain $(Q^{\mathrm{reset}},\pi^{\mathrm{reset}},h^{\mathrm{reset}})$ on $\{a^*\}\cup B$ ($h^{\mathrm{reset}}(a^*)=A$, $h^{\mathrm{reset}}(B)=\{B\}$) by
$$
\pi^{\mathrm{reset}}_{a^*}=\pi(A),\quad \pi^{\mathrm{reset}}_j=\pi_j,\quad Q^{\mathrm{reset}}_{a^*,j}=\frac{1}{\pi(A)}\sum_{a\in A}\pi_a Q_{aj},\quad Q^{\mathrm{reset}}_{j,a^*}=\sum_{a\in A}Q_{ja},\quad Q^{\mathrm{reset}}_{ij}=Q_{ij}\ (i,j\in B),
$$
with $Q^{\mathrm{reset}}_{a^*,a^*}=-\sum_{j\in B}Q^{\mathrm{reset}}_{a^*,j}=-r/\pi(A)=-s$ and $Q^{\mathrm{reset}}_{ii}=Q_{ii}$.
- **Stationarity:** For $j\in B$, $\pi^{\mathrm{reset}}_{a^*}Q^{\mathrm{reset}}_{a^*,j}+\sum_{i\in B}\pi_i Q_{ij}=\sum_{a\in A}\pi_a Q_{aj}+\sum_{i\in B}\pi_i Q_{ij}=0$. For $a^*$, $\sum_{j\in B}\pi_j Q^{\mathrm{reset}}_{j,a^*}=\sum_{j\in B,a\in A}\pi_j Q_{ja}=\sum_{a\in A,j\in B}\pi_a Q_{aj}=r=\pi(A)s=-\pi^{\mathrm{reset}}_{a^*}Q^{\mathrm{reset}}_{a^*,a^*}$ (summing $\pi Q=0$ over $a\in A$ cancels the internal $A$–$A$ sum).
- **Irreducibility and bidirectionality:** Since $\pi_x>0$ for all $x$, $Q^{\mathrm{reset}}_{a^*,j}>0\iff \exists a\in A:Q_{aj}>0\iff\exists a\in A:Q_{ja}>0\iff Q^{\mathrm{reset}}_{j,a^*}>0$, and $Q^{\mathrm{reset}}_{ij}=Q_{ij}$ on $B$. Any path in $Q$ projects to a path in $Q^{\mathrm{reset}}$, so $Q^{\mathrm{reset}}$ is irreducible and bidirectional.
- **Exact path law:** Because $h^{-1}(A)=\{a^*\}$ is a singleton, successive $A$- and $B$-dwells of $Q^{\mathrm{reset}}$ are independent and alternating. Every $A$-dwell is $\mathrm{Exp}(-Q^{\mathrm{reset}}_{a^*,a^*})=\mathrm{Exp}(s)$. Every $B$-dwell starts from the stationary Palm entrance distribution $\alpha_j := r^{-1}\sum_{a\in A}\pi_a Q_{aj}$, evolves under $Q_{BB}$, and exits at rate $t_j=\sum_{a\in A}Q_{ja}$; this is identically the stationary marginal $B$-dwell law of $(Q,h)$, which equals $f_B$ because $P$ is a renewal process. Hence $Q^{\mathrm{reset}}$ realizes $P$ exactly.
- **Dissipation:** Writing $F_{xy}=\pi_x Q_{xy}$ and $F^{\mathrm{reset}}_{a^*,j}=\sum_{a\in A}F_{aj}$, $F^{\mathrm{reset}}_{j,a^*}=\sum_{a\in A}F_{ja}$, subadditivity of $J$ yields $J(F^{\mathrm{reset}}_{a^*,j},F^{\mathrm{reset}}_{j,a^*})\le\sum_{a\in A:\,Q_{aj}>0}J(F_{aj},F_{ja})$. Summing over $j\in B$, retaining $\sigma_{BB}$ unchanged, and dropping $\sigma_{AA}\ge 0$ gives $\sigma(Q^{\mathrm{reset}})\le\sigma(Q)$.
- **Embedding $m\le N$:** If $m<N$, iteratively split any $B$-state $i$ into two identical copies $i_1,i_2$ with $\alpha_{i_k}=\frac12\alpha_i$, $\pi_{i_k}=\frac12\pi_i$, $t_{i_k}=t_i$, $Q_{i_k,j}=Q_{ij}$, $Q_{j,i_k}=\frac12 Q_{j,i}$ ($j\ne i_1,i_2$), and symmetric internal rate $Q_{i_1,i_2}=Q_{i_2,i_1}=\epsilon>0$. This preserves stationarity, irreducibility, bidirectionality, the exact path law (by lumpability of $\{i_1,i_2\}$), and $\sigma$ identically (zero added internal EP since $\pi_{i_1}Q_{i_1,i_2}=\pi_{i_2}Q_{i_2,i_1}$). Hence $V_N^{\mathrm{reset}}(P)\le V_{N+1}^{\mathrm{unrestricted}}(P)$, and taking $N\to\infty$ gives $V_\infty^{\mathrm{unrestricted}}(P)=V_\infty^{\mathrm{reset}}(P)$. $\square$

---

### Theorem 2 (Universal Observable Onset, $\mathrm{CV}^2$, and Coupled Dissipation Floor)

**Statement.** Let $P$ be a stationary ergodic finite-alphabet càdlàg law, and let $C\subsetneq\mathcal{A}$ be a proper nonempty subset with transition rate $r_C\in(0,\infty)$, Palm sojourn density $f_C$, onset density $f_C(0+)\in[0,\infty)$, mean $m_C\in(0,\infty)$, second moment $m_{2,C}\in(0,\infty)$, and $\mathrm{CV}_C^2=m_{2,C}/m_C^2-1$. Set
$$
\rho_C=\sqrt{f_C(0+)m_C}, \qquad \lambda_C=\frac{1-\mathrm{CV}_C^2}{1+\mathrm{CV}_C^2}, \qquad h(y)=2\sqrt{y}\log\frac{1+\sqrt{y}}{1-\sqrt{y}}=\sum_{k=1}^\infty\frac{4}{2k-1}y^k \quad (y\in[0,1)).
$$
Every finite irreducible bidirectional realization $(Q,\pi,h)$ of $P$ of arbitrary size and unrestricted rates satisfies:
- **(a) Onset bound:** If $\rho_C<1$, then $\sigma_{C,C^c}(Q)\ge r_C h(1-\rho_C^2)=4r_C\sqrt{1-\rho_C^2}\operatorname{artanh}\sqrt{1-\rho_C^2}$.
- **(b) Internal $\mathrm{CV}^2$ bound:** If $\mathrm{CV}_C^2<1$, then $\sigma_{CC}(Q)\ge 2r_C\frac{1-\mathrm{CV}_C^2}{\mathrm{CV}_C^2}>4r_C\lambda_C$.
- **(c) Coupled all-edge bound:** If $\mathrm{CV}_C^2<1$, then
  $$
  V_\infty(P) \ge r_C \inf_{S_2\in(\lambda_C,1)}\!\left[\max\!\big(h(S_2),\,\mathbf{1}_{\rho_C<1}h(1-\rho_C^2)\big) + \frac{4\lambda_C S_2}{S_2-\lambda_C}\right].
  $$

**Proof.** Let $B=h^{-1}(C)$, $A=h^{-1}(C^c)$, $S=Q_{BB}$, and $r_C=\sum_{a\in A,i\in B}\pi_a Q_{ai}=\sum_{i\in B,a\in A}\pi_i Q_{ia}$. Define for $i\in B$:
$$
\alpha_i := r_C^{-1}\sum_{a\in A}\pi_a Q_{ai},\quad \gamma_i := r_C^{-1}\sum_{a\in A}\pi_i Q_{ia},\quad \beta_i := \frac{\pi_i}{r_C},\quad t_i := \sum_{a\in A}Q_{ia},\quad L_{ij}:=\beta_i Q_{ij}\ (i\ne j\in B).
$$
Then $\gamma_i=\beta_i t_i$, $\sum_B\alpha_i=\sum_B\gamma_i=1$, $\sum_B\beta_i=m_C$, and by bidirectionality $\alpha_i>0\iff \gamma_i>0\iff t_i>0$; write $B_+:=\{i\in B:\alpha_i>0\}$. Stationarity $\pi Q=0$ on $i\in B$ gives
$$
\sum_{j\in B\setminus\{i\}}(L_{ij}-L_{ji}) = \alpha_i - \gamma_i.
$$
Set $\tilde p_i := \frac{\alpha_i+\gamma_i}{2}$ (a probability vector on $B_+$), $s_i := \frac{\alpha_i-\gamma_i}{\alpha_i+\gamma_i}\in(-1,1)$, and $S_2 := \sum_{i\in B_+}\tilde p_i s_i^2\in[0,1)$. By subadditivity of $J$,
$$
\frac{\sigma_{C,C^c}(Q)}{r_C} \ge \sum_{i\in B_+} J(\alpha_i,\gamma_i) = \sum_{i\in B_+}\tilde p_i\cdot 2s_i\log\frac{1+s_i}{1-s_i} = \sum_{i\in B_+}\tilde p_i h(s_i^2).
$$
Since $h(y)=\sum_{k=1}^\infty\frac{4}{2k-1}y^k$ is strictly increasing and strictly convex on $[0,1)$, Jensen's inequality gives $\sigma_{C,C^c}(Q)/r_C \ge h(S_2)$.

*Proof of (a).* Since $f_C(0+)=\alpha t=\sum_{B_+}\alpha_i t_i$ and $m_C=\sum_B\beta_i\ge\sum_{B_+}\beta_i$, Cauchy–Schwarz gives
$$
B_C := \sum_{i\in B_+}\sqrt{\alpha_i\gamma_i} = \sum_{i\in B_+}\sqrt{(\alpha_i t_i)\beta_i} \le \sqrt{f_C(0+)m_C} = \rho_C.
$$
Writing $w_i := 1-\sqrt{1-s_i^2}\in[0,1)$, we have $\sqrt{\alpha_i\gamma_i}=\tilde p_i\sqrt{1-s_i^2}$, so $\sum_{B_+}\tilde p_i w_i = 1-B_C$. Define $g(w):=h(2w-w^2)=4u\operatorname{artanh}u$ with $u=\sqrt{2w-w^2}$ ($1-u^2=(1-w)^2$, $\frac{du}{dw}=\frac{1-w}{u}$). Then $g'(w)=4\frac{1-w}{u}\operatorname{artanh}u+\frac{4}{1-w}>0$ and
$$
g''(w) = \frac{4}{u^3}\!\left(-\operatorname{artanh}u + u + \frac{u^3}{1-u^2}\right) = \frac{4}{u^3}\sum_{k=1}^\infty\frac{2k}{2k+1}u^{2k+1} = 4\sum_{k=1}^\infty\frac{2k}{2k+1}u^{2k-2} > 0
$$
on $(0,1)$. (Verified numerically at $w=0.3$ against `mpmath.diff`: difference $0.0$.) If $\rho_C<1$, then $1-B_C\ge 1-\rho_C>0$, so Jensen and monotonicity yield $\sigma_{C,C^c}(Q)/r_C \ge \sum_{B_+}\tilde p_i g(w_i) \ge g(1-B_C)\ge g(1-\rho_C)=h(1-\rho_C^2)$.

*Proof of (b) and (c).* Since $Q$ is irreducible and $A\ne\emptyset$, $-S$ is a nonsingular M-matrix and $\tau:=(-S)^{-1}\mathbf{1}>0$ exists. Notice $\beta(-S)=\alpha$ gives $\beta=\alpha(-S)^{-1}$, so $\alpha\tau=\sum_B\beta_i=m_C$ and $\beta\tau=\alpha(-S)^{-2}\mathbf{1}=\frac12 m_{2,C}=:a^2$. Assume $\mathrm{CV}_C^2<1$, so $a^2<m_C^2$ and $\lambda_C=\frac{m_C^2-a^2}{a^2}\in(0,1)$. Multiplying $(-S\tau)_i=1$ by $\beta_i\tau_i$ and summing over $i\in B$ gives, with $\bar L_{ij}:=\frac{L_{ij}+L_{ji}}{2}$ and $j_{ij}:=L_{ij}-L_{ji}$,
$$
a^2 = \sum_{i\in B}\beta_i\tau_i = \sum_{i\in B_+}\gamma_i\tau_i^2 + \sum_{i<j\in B}\Big[\bar L_{ij}(\tau_i-\tau_j)^2 + \tfrac12 j_{ij}(\tau_i^2-\tau_j^2)\Big] = \sum_{i<j\in B}\bar L_{ij}(\tau_i-\tau_j)^2 + \sum_{i\in B_+}\tilde p_i\tau_i^2,
$$
where we used $\frac12\sum_{i<j}j_{ij}(\tau_i^2-\tau_j^2)=\frac12\sum_i\tau_i^2\sum_{j\ne i}(L_{ij}-L_{ji})=\frac12\sum_{B_+}(\alpha_i-\gamma_i)\tau_i^2$. Put $\bar\mu_1:=\sum_{B_+}\tilde p_i\tau_i$. Note $\bar\mu_1^2\le\sum_{B_+}\tilde p_i\tau_i^2\le a^2<m_C^2$, so $m_C-\bar\mu_1>0$. Also $\sum_{i<j}j_{ij}(\tau_i-\tau_j)=\sum_{B_+}(\alpha_i-\gamma_i)\tau_i=\alpha\tau-\gamma\tau=2(\alpha\tau-\bar\mu_1)=2(m_C-\bar\mu_1)$. By Cauchy–Schwarz on $\tilde p_i$,
$$
2(m_C-\bar\mu_1) = 2\sum_{B_+}\tilde p_i s_i(\tau_i-\bar\mu_1) \implies (m_C-\bar\mu_1)^2 \le S_2\sum_{B_+}\tilde p_i(\tau_i-\bar\mu_1)^2 = S_2\!\left(\sum_{B_+}\tilde p_i\tau_i^2 - \bar\mu_1^2\right).
$$
In particular $S_2>0$ and $0\le\sum_{i<j}\bar L_{ij}(\tau_i-\tau_j)^2 \le a^2-\bar\mu_1^2-\frac{(m_C-\bar\mu_1)^2}{S_2}$. Because $\mathrm{CV}_C^2<1$, this sum is strictly positive: if it vanished, $\tau$ would take a constant value $c_r>0$ on each connected component $B_r$ of $Q_{BB}$, so $(-S\mathbf{1})_i=c_r^{-1}$ on $B_r$ and $f_C$ would be a convex mixture $\sum_r p_r\mathrm{Exp}(c_r^{-1})$ ($p_r=\sum_{i\in B_r}\alpha_i$), which by Cauchy–Schwarz satisfies $\frac12 m_{2,C}=\sum_r p_r c_r^2 \ge (\sum_r p_r c_r)^2 = m_C^2$ (i.e., $\mathrm{CV}_C^2\ge 1$), contradicting $\mathrm{CV}_C^2<1$. Dividing by $(m_C-\bar\mu_1)^2$ gives $0<F(\bar\mu_1)-1/S_2$, where $F(x):=\frac{a^2-x^2}{(m_C-x)^2}$ satisfies the exact identity (verified in `sympy`)
$$
\frac{1}{\lambda_C} - F(x) = \frac{a^2}{m_C^2-a^2} - \frac{a^2-x^2}{(m_C-x)^2} = \frac{(m_C x - a^2)^2}{(m_C-x)^2(m_C^2-a^2)} \ge 0.
$$
Hence $0<F(\bar\mu_1)-1/S_2\le 1/\lambda_C-1/S_2=\frac{S_2-\lambda_C}{\lambda_C S_2}$, so $S_2\in(\lambda_C,1)$. Using $J(x,y)=2\bar L s\log\frac{1+s}{1-s}\ge 4\bar L s^2=\frac{(x-y)^2}{\bar L}$ and Cauchy–Schwarz across internal $B$–$B$ edges:
$$
\frac{\sigma_{CC}(Q)}{r_C} = \sum_{i<j\in B}J(L_{ij},L_{ji}) \ge \sum_{i<j\in B}\frac{j_{ij}^2}{\bar L_{ij}} \ge \frac{\big(\sum_{i<j}j_{ij}(\tau_i-\tau_j)\big)^2}{\sum_{i<j}\bar L_{ij}(\tau_i-\tau_j)^2} \ge \frac{4}{F(\bar\mu_1)-1/S_2} \ge \frac{4\lambda_C S_2}{S_2-\lambda_C}.
$$
Since $S_2<1$, $\frac{4\lambda_C S_2}{S_2-\lambda_C}>\frac{4\lambda_C}{1-\lambda_C}=2\frac{1-\mathrm{CV}_C^2}{\mathrm{CV}_C^2}>4\lambda_C$, proving (b). Adding $\sigma_{C,C^c}(Q)/r_C\ge\max(h(S_2),\mathbf{1}_{\rho_C<1}h(1-\rho_C^2))$ and taking the infimum over $S_2\in(\lambda_C,1)$ proves (c). $\square$

**Corollary (Closed-form bound for $P_q$).** For every $q\in(0,1)$, $1-\rho_B^2=\left(\frac{1-q}{1+q}\right)^2=3\lambda_B$. On $(\lambda_B,3\lambda_B]$, $\max(h(x),h(3\lambda_B))=h(3\lambda_B)$ while $\frac{4\lambda_B x}{x-\lambda_B}$ is strictly decreasing. On $[3\lambda_B,1)$, $\frac{d}{dx}\left[h(x)+\frac{4\lambda_B x}{x-\lambda_B}\right]=h'(x)-\frac{4\lambda_B^2}{(x-\lambda_B)^2}\ge 4-1=3>0$ (since $h'(x)\ge 4$ on $[0,1)$ and $x-\lambda_B\ge 2\lambda_B$). Hence $x=3\lambda_B$ is the unique global minimum, giving
$$
V_\infty(P_q) \ge \frac{1+q}{3}\!\left[h\!\left(\left(\frac{1-q}{1+q}\right)^2\right)+6\lambda_B\right] = \frac{2}{3}(1-q)\log\frac{1}{q} + \frac{2(1-q)^2}{3(1+q)}.
$$

**Relation to Skinner & Dunkel (`arXiv:2105.08681`).** For a two-state law with $r_A=\frac12$ and $\mathrm{CV}_A^2=1-\delta$ ($\delta\downarrow 0$), $\lambda_A=\delta/(2-\delta)=\frac{\delta}{2}+O(\delta^2)$. Evaluating Theorem 2(c) at $S_2\approx 2\lambda_A$ gives $\sigma\ge\frac12(4S_2+8\lambda_A+O(\lambda_A^2))=8\lambda_A+O(\lambda_A^2)=4\delta+O(\delta^2)$, i.e., $\theta=1+\mathrm{CV}_A^2\ge 2-\sigma/4+O(\sigma^2)$—recovering SI line 325 of `arXiv:2105.08681` rigorously for **all** $N$. At large $\hat\sigma:=\sigma/(2r_C)$, putting $S_2=1-\epsilon$ gives $\hat\sigma \ge \log(4/\epsilon) + \frac{2\lambda_C(1-\epsilon)}{2\mathrm{CV}_C^2/(1+\mathrm{CV}_C^2)-\epsilon} = \frac{1}{\mathrm{CV}_C^2}+2\log\frac{1}{\mathrm{CV}_C^2}+O(1)$, i.e., $\mathrm{CV}_C^2\ge\frac{1}{\hat\sigma}+\frac{2\ln\hat\sigma}{\hat\sigma^2}+O(\hat\sigma^{-2})$ for all $N$. (Verified numerically at $\mathrm{CV}_C^2=0.01$: $\min(\sigma/r_C)/2=109.89$ vs $1/c+2\ln(1/c)=109.21$.)

**Regularity caveat.** The onset density $f_C(0+)$ is not continuous in the $J_1$ path topology used in Theorem A of `arXiv:2609.14623v2` (a vanishing-probability fast state can produce a boundary spike in $f_C(0+)$). However, for any exact realization of $P_q$, $f_q(0+)=b$ is fixed; moreover, the variant of Theorem 2(c) obtained by omitting $\mathbf{1}_{\rho_C<1}h(1-\rho_C^2)$ depends only on $r_C$ and $\mathrm{CV}_C^2$, avoiding $f_C(0+)$ entirely.

---

### Theorem 3 (Exact Three-State Optimum for all $0<q<1$)

**Statement.** For every $0<q<1$, $V_3(P_q)=(1-q)\log(1/q)$, uniquely attained (up to relabeling) by the 3-state ring ($N=2$, $(t_1,t_2)=(q,1)$).

**Proof.** By Theorem 1, $V_3(P_q)=V_2^{\mathrm{reset}}(P_q)$. Because $\hat f_q(z)=(bz+c)/p(z)$ is an irreducible rational function of degree $2$, any $2$-phase realization has characteristic polynomial $p(z)$ for $S$; by Cayley–Hamilton, $p(S)=0$, so $p(S)\mathbf{1}=0$ (the special branch is exhaustive at $N=2$).

Order exits $t_1\le t_2$ (if $t_1=t_2$, $p(S)\mathbf{1}=0$ forces $p(-t_1)=0$, giving $S_{12}=S_{21}=0$, reducible). Solving the six linear equations $\sum\alpha_i=1$, $\alpha t=b$, $\sum\beta_i=2/s$, $\alpha+L^\top\mathbf{1}=L\mathbf{1}+\beta t$, and $S_{12}(t_2-t_1)=p(-t_1)$, $S_{21}(t_1-t_2)=p(-t_2)$ (where $p(-t)=t^2-dt+c=(t-\ell_q)(t-H_q)$) gives:
$$
\alpha_1=\frac{t_2-b}{t_2-t_1},\quad \alpha_2=\frac{b-t_1}{t_2-t_1},\quad \beta_1=\frac{u}{s(t_2-t_1)},\quad \beta_2=\frac{v}{s(t_2-t_1)},\quad L_{12}=\frac{u\,p(-t_1)}{s(t_2-t_1)^2},\quad L_{21}=\frac{v(-p(-t_2))}{s(t_2-t_1)^2},
$$
with $u:=2t_2-s$ and $v:=s-2t_1$ ($t_2-t_1=(u+v)/2$). Note $\ell_q-b=\frac{(1-\sqrt{q})^2(1+\sqrt{q}+q)}{1+q}>0$ for all $q\in(0,1)$ (verified in `sympy`), so strict positivity of $\alpha_i,\beta_i,L_{12},L_{21}$ restricts the domain to the open connected rectangle $t_1\in(0,b)$ and $t_2\in(\ell_q,H_q)$ (since $t_2>\ell_q=s-\sqrt{q}\implies u=2t_2-s>(1-\sqrt{q})^2>0$ and $t_1<b\implies v=s-2t_1>(1-q)^2/s>0$; boundaries send an edge flux to $0$ and $\sigma\to+\infty$).

Set $r_0=\sqrt{q}\in(0,1)$. First,
$$
\frac{L_{12}}{L_{21}} = \frac{p(-t_1)}{v}\cdot\frac{u}{-p(-t_2)} = \left(1+\frac{(t_1-q)^2}{v}\right)\!\left(\frac{1}{q}+\frac{(t_2-1)^2}{q(-p(-t_2))}\right) \ge \frac{1}{q},
$$
with equality uniquely at $(t_1,t_2)=(q,1)$ (verified identically in `sympy`). Second, put $A:=4u\,p(-t_1)$, $B:=4v(-p(-t_2))$, $C:=(1-r_0)^2(u+v)^2$. Exact factorization in `sympy` (`verify_all.py`) gives
$$
(A+B-C)^2 - 4AB = (u+v)^2\big(r_0^4-r_0^2 u+r_0^2 v-2r_0^2+2r_0 u-2r_0 v-uv-u+v+1\big)^2 \ge 0.
$$
At $(t_1,t_2)=(q,1)$ ($u=v=1-q$), $A+B-C=8r_0(1-r_0^2)^2=2\sqrt{AB}>0$. Since $A,B>0$ and the domain is connected, $A+B-C$ cannot change sign (if $A+B-C=0$, then $-4AB\ge 0$, contradiction), so $A+B-C\ge 2\sqrt{AB}$ everywhere, hence $\sqrt{A}-\sqrt{B}\ge\sqrt{C}$, i.e., $\sqrt{L_{12}}-\sqrt{L_{21}}\ge\frac{1-\sqrt{q}}{\sqrt{s}}$.

Writing $J(x,y)=(\sqrt{x}-\sqrt{y})^2\psi_{\mathrm{m}}(x/y)$ where $\psi_{\mathrm{m}}(R)=\frac{\sqrt{R}+1}{\sqrt{R}-1}\log R = 2\theta\coth\theta$ ($\theta=\frac12\log R$) is strictly increasing for $R>1$, we obtain
$$
r_B J(L_{12},L_{21}) \ge \frac{s}{3}\cdot\frac{(1-\sqrt{q})^2}{s}\cdot\frac{1+\sqrt{q}}{1-\sqrt{q}}\log\frac{1}{q} = \frac{1}{3}(1-q)\log\frac{1}{q}.
$$
Adding Theorem 2(a) ($r_B\sigma_{\mathrm{bd}}\ge\frac{2}{3}(1-q)\log\frac{1}{q}$) gives $\sigma\ge(1-q)\log(1/q)$, with unique equality at $(t_1,t_2)=(q,1)$. $\square$

---

### Theorem 4 (Exact Asymptotics as $q\to 1^-$ and $q\to 0^+$)

**(a) Near-equilibrium ($q\to 1^-$).** Putting $\epsilon=1-q$, exact Taylor expansion (`verify_all.py`) gives
$$
\text{Thm 2 LB} = \epsilon^2 + \frac12\epsilon^3 + \frac{11}{36}\epsilon^4 + \frac{5}{24}\epsilon^5 + O(\epsilon^6), \qquad
\sigma_{\mathrm{ring}} = \epsilon^2 + \frac12\epsilon^3 + \frac{1}{3}\epsilon^4 + \frac{1}{4}\epsilon^5 + O(\epsilon^6).
$$
Thus $\lim_{q\to 1^-}\frac{V_\infty(P_q)}{(1-q)^2}=1$, even the $(1-q)^3$ term matches, and $0\le V_3(P_q)-V_\infty(P_q)\le\frac{1}{36}(1-q)^4+O((1-q)^5)$.

**(b) Far-from-equilibrium ($q\to 0^+$).** Consider the explicit $N=3$ ($n=4$) birth-death special-branch chain ($L_{13}=L_{31}=0$, irreducible and bidirectional via the reset state $a^*$) with
$$
t_1=q,\quad t_2=1-\varepsilon,\quad t_3=1,\quad \alpha_3=\frac{q}{2},\quad \beta_3=2\varepsilon,\qquad \varepsilon:=\frac{1}{\log(1/q)}.
$$
Solving $\sum\alpha_i=1$, $\alpha t=b$, $\sum\beta_i=2/s$, $\beta t=1$, balance, and $p(S)\mathbf{1}=0$ gives (with $D:=(q+1)(1-\varepsilon-q)$):
$$
\alpha_1 = \frac{2(1-\varepsilon-q)+\varepsilon q(1-q)}{2D},\quad \alpha_2 = \frac{q(1-q)^2}{2D},\quad \beta_1 = \frac{1-q-2\varepsilon+2\varepsilon^2(1+q)}{D},\quad \beta_2 = \frac{(1-q)(1-2\varepsilon-2\varepsilon q)}{D},
$$
$$
L_{12} = \frac{(1-q)\beta_1}{1-\varepsilon-q},\quad L_{32} = 2q(1-q),\quad L_{23} = 2\varepsilon + q\Big(\frac32-2q\Big),\quad L_{21} = \frac{N_{21}}{2(q+1)(1-\varepsilon-q)^2},
$$
where $N_{21}=2\varepsilon^2+q(2-5\varepsilon+7\varepsilon^2-4\varepsilon^3)-q^2(4-4\varepsilon-3\varepsilon^2+4\varepsilon^3)+q^3(2+\varepsilon-4\varepsilon^2)$. All 10 balance and $p(S)\mathbf{1}=0$ equations vanish identically in `sympy` (`verify_all.py`). For all $0<q\le e^{-5}$ ($\varepsilon\in(0,1/5]$, $q<0.0068$), we have $1-\varepsilon-q>0.79$, $1-2\varepsilon-2\varepsilon q>0.59$, $1-q-2\varepsilon>0.59$, and $N_{21}>2\varepsilon^2+q(0.96-4.04q)>2\varepsilon^2>0$, so all 10 variables ($\alpha_i,\beta_i,L_{12},L_{21},L_{23},L_{32}$) are strictly positive. (Setting $L_{13}=L_{31}=0$ leaves the 4-state graph $a^*\leftrightarrow\{1,2,3\}$ and $1\leftrightarrow 2\leftrightarrow 3$ irreducible and bidirectional.) Writing $L=\log(1/q)$ ($\varepsilon=1/L$):
- $J(\alpha_1,\beta_1 q) = L + O(\varepsilon)$,
- $J(\alpha_2,\beta_2(1-\varepsilon)) = (1-2\varepsilon)(L+\log 2) + O(\varepsilon\log(1/\varepsilon)) = L + \log 2 - 2 + O(\varepsilon\log L)$,
- $J(\alpha_3,\beta_3) = 2\varepsilon\log(4\varepsilon/q) + O(qL) = 2 + O(\varepsilon\log L)$,
- $J(L_{12},L_{21}) = (1+O(\varepsilon))\log(1/\varepsilon^2) + O(1) = 2\log L + O(\varepsilon\log L)$,
- $J(L_{23},L_{32}) = 2\varepsilon\log(\varepsilon/q) + O(qL) = 2 + O(\varepsilon\log L)$.

Multiplying by $r_B=(1+q)/3$ yields
$$
\frac{2}{3}(1-q)\log\frac{1}{q} + \frac{2(1-q)^2}{3(1+q)} \le V_\infty(P_q) \le V_4(P_q) \le \frac{2}{3}\log\frac{1}{q} + \frac{2}{3}\log\log\frac{1}{q} + \frac{2+\log 2}{3} + o(1),
$$
proving $\lim_{q\to 0^+}\frac{V_\infty(P_q)}{(1-q)\log(1/q)}=\frac23$. (Numerical check in `verify_all.py`: at $q=10^{-30}$, `sigma=49.678755`, `ratio=0.7191736`, `rem=0.803566` approaching $(2+\ln 2)/3=0.897716$.) $\square$

---

## 4. Quantitative Comparison Table (Theorem 2 vs. Prior Bounds)

All values below are reproduced verbatim by `verify_all.py` (40-digit `mpmath`, except `v2 TV` and `v2 UB`, copied verbatim from Table 1 of `arXiv:2609.14623v2`, where `v2 TV` denotes $\max\{\text{floor (D.4)},\text{three-point TV witness}\}$). `PC_flow` is Pietzonka & Coghi (`arXiv:2305.15392`) Eq. (`eq:localbound_flow`) applied to the renewal cycle $A\to B$ ($F_{\mathrm{cyc}}=(1+3q+q^2)/(3c)$, rate $r_B$); `PC_traf` is Eq. (`eq:localbound_wtd`) applied to pooled $A\leftrightarrow B$ waiting times ($\varepsilon_{\mathrm{traf}}^2=(7+19q+7q^2)/(9c)$, rate $2r_B$).

| $q$ | Ring $(1-q)\ln(1/q)$ | **Thm 2 LB** | Thm 2 / Ring | `PC_flow` | `PC_traf` | `v2` LB | Thm 2 / `v2` | `v2` UB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0001 | 9.209419 | **6.806080** | 0.739035 | 1.84054 | 1.01697 | — | — | — |
| 0.0010 | 6.900848 | **5.265234** | 0.762984 | 1.83491 | 1.01139 | — | — | — |
| 0.0100 | 4.559118 | **3.686343** | 0.808565 | 1.77906 | 0.95633 | 0.1417 | **26.0×** | 4.320 |
| 0.0500 | 2.845946 | **2.470313** | 0.868011 | 1.54116 | 0.72630 | 0.1025 | **24.1×** | 2.7361 |
| 0.1000 | 2.072327 | **1.872460** | 0.903555 | 1.26314 | 0.46859 | 0.0698 | **26.8×** | 2.028 |
| 0.2000 | 1.287550 | **1.213922** | 0.942816 | 0.75839 | 0.03359 | 0.0326 | **37.2×** | 1.276 |
| 0.3000 | 0.842781 | **0.813136** | 0.964825 | 0.31595 | 0.00000 | 0.0148 | **54.9×** | 0.8397 |
| 0.5000 | 0.346574 | **0.342160** | 0.987266 | 0.00000 | 0.00000 | 0.00594 | **57.6×** | 0.3465 |
| 0.7000 | 0.107002 | **0.106629** | 0.996511 | 0.00000 | 0.00000 | 0.00189 | **56.4×** | 0.1070 |
| 0.8000 | 0.044629 | **0.044567** | 0.998624 | 0.00000 | 0.00000 | 0.00079 | **56.4×** | 0.0446 |
| 0.8500 | 0.024378 | **0.024360** | 0.999268 | 0.00000 | 0.00000 | — | — | — |
| 0.9000 | 0.010536 | **0.010533** | 0.999692 | 0.00000 | 0.00000 | — | — | — |
| 0.9500 | 0.002565 | **0.002564** | 0.999927 | 0.00000 | 0.00000 | — | — | — |
| 0.9900 | 0.000101 | **0.000101** | 0.999997 | 0.00000 | 0.00000 | — | — | — |

At $q=1/20$, the ratio of upper to lower bound on $V_\infty(P_{1/20})$ drops from **27×** (`arXiv:2609.14623v2`) to **1.106×** using our exact rational witness `exact_q05_N8.json` ($2.732015 / 2.470313$) and **1.104×** using the $N=36$ optimal special-branch grid ($2.727792 / 2.470313$). Theorem 2 strictly dominates both `PC_flow` and `PC_traf` across all $q\in(0,1)$ (`PC_flow` vanishes when $F_{\mathrm{cyc}}\ge 1/2$, and `PC_traf` vanishes when $\varepsilon_{\mathrm{traf}}^2\ge 1$).

**Random CTMC sanity check (`verify_all.py`, 5,000 irreducible bidirectional multi-$A$ chains, $n_A\in\{1,2,3\}$, $n_B\in\{2,3,4\}$, rates spanning $e^{[-3,3]}$, 25% sparse, seed `20261225`):**
- $\min((\sigma_{\mathrm{tot}}-\sigma_{\mathrm{reset}})/r) = -6.050\times 10^{-15}$ (Theorem 1 reset inequality)
- $\min(\sigma_{\mathrm{bd}}/r - h(S_2)) = +2.861\times 10^{-15}$
- $\min(\sigma_{\mathrm{bd}}/r - h(1-\rho^2)) = +1.545\times 10^{-4}$ ($n=1502$ trials with $\rho<1$)
- $\min(\sigma_{\mathrm{in}}/r - 2(1-\mathrm{CV}^2)/\mathrm{CV}^2) = +4.946\times 10^{-4}$ ($n=1406$ trials with $\mathrm{CV}^2<1$)
- $\min(\sigma_{\mathrm{in}}/r - 4\lambda S_2/(S_2-\lambda)) = +8.749\times 10^{-5}$
- $\min((\sigma_{\mathrm{bd}}+\sigma_{\mathrm{in}})/r - \text{master LB}) = +7.881\times 10^{-4}$ (zero violations).

---

## 5. Exact Rational Witnesses & Refutation of `2609.14623v2` Sec. 8

Each witness file `exact_*.json` stores exact rationals `(q, N, n_total, t, alpha, beta, S)`. Verification in `verify_all.py` uses pure `fractions.Fraction` (zero floating-point solvers) to check:
1. Strict positivity of every $\alpha_i,\beta_i,t_i$ and every off-diagonal $S_{ij}$ ($i\ne j$), which guarantees a complete irreducible bidirectional reset graph and strict row diagonal dominance of $-S$ (hence Hurwitz transience).
2. $\sum_i\alpha_i=1$, $\sum_i\alpha_i t_i=b$, $\sum_i\beta_i=2/s$, $S\mathbf{1}=-t$, $\beta(-S)=\alpha$, and $p(S)\mathbf{1}=0$ (i.e., $St+dt-c\mathbf{1}=0$).
3. Note why $p(S)\mathbf{1}=0$ implies the exact transfer function $\alpha(zI-S)^{-1}t=\frac{bz+c}{p(z)}$ for every $N$: from $S\mathbf{1}=-t$ and $S^2\mathbf{1}+dS\mathbf{1}+c\mathbf{1}=0$, $(zI-S)((z+d)\mathbf{1}-t) = (z^2+dz)\mathbf{1}-(z+d)S\mathbf{1}-zt+St = (z^2+dz+c)\mathbf{1} = p(z)\mathbf{1}$, so $(zI-S)^{-1}\mathbf{1}=\frac{(z+d)\mathbf{1}-t}{p(z)}$, and therefore $\alpha(zI-S)^{-1}t=\alpha(zI-S)^{-1}(-S)\mathbf{1}=\alpha(I-z(zI-S)^{-1})\mathbf{1}=1-z\frac{z+d-b}{p(z)}=\frac{bz+c}{p(z)}$.
4. Full $(N+1)$-state reset CTMC $Q=\begin{pmatrix}-s & s\alpha\\ t & S\end{pmatrix}$ and $\pi=(\frac13, r_B\beta)$ verified to satisfy row sums $0$, off-diagonals $>0$, $\sum\pi=1$, and $\pi Q=0$, plus exact `sympy` transfer-function check `cancel(alpha*(zI-S)^{-1}*t - (bz+c)/p(z))==0` for all $N=3$ witnesses.
5. 40-digit `mpmath.iv` interval enclosure of $\sigma(Q)$.

| File | $q$ | $N$ ($n=N+1$) | Rigorous $\sigma(Q)$ (40-digit `mpmath.iv`) | $\sigma_{\mathrm{ring}}-\sigma$ | Check |
|---|---:|---:|---:|---:|---|
| `exact_q05_N3.json` | 1/20 | 3 (4) | `2.76601363859` | +0.079932 | `sympy`+Thm6 |
| `exact_q05_N4.json` | 1/20 | 4 (5) | `2.74702263225` | +0.098923 | Thm6 (exact `Fraction`) |
| `exact_q05_N5.json` | 1/20 | 5 (6) | `2.73943889028` | +0.106507 | Thm6 (exact `Fraction`) |
| `exact_q05_N6.json` | 1/20 | 6 (7) | `2.73557884920` | +0.110367 | Thm6 (exact `Fraction`) |
| `exact_q05_N8.json` | 1/20 | 8 (9) | `2.73201528268` | +0.113930 | Thm6 (exact `Fraction`) |
| `exact_q01_N3.json` | 1/100 | 3 (4) | `4.29945782392` | +0.259661 | `sympy`+Thm6 |
| `exact_q10_N3.json` | 1/10 | 3 (4) | `2.03755596282` | +0.0347706 | `sympy`+Thm6 |
| `exact_q20_N3.json` | 1/5 | 3 (4) | `1.27774140686` | +0.00980892 | `sympy`+Thm6 |
| `exact_q30_N3.json` | 3/10 | 3 (4) | `0.839552000926` | +0.00322896 | `sympy`+Thm6 |
| `exact_q50_N3.json` | 1/2 | 3 (4) | `0.346220710945` | +0.000352879 | `sympy`+Thm6 |
| `exact_q70_N3.json` | 7/10 | 3 (4) | `0.106978430822` | +2.40524e-5 | `sympy`+Thm6 |
| `exact_q80_N3.json` | 4/5 | 3 (4) | `0.0446250287692` | +3.68149e-6 | `sympy`+Thm6 |
| `exact_q85_N3.json` | 17/20 | 3 (4) | `0.0243768143900` | +1.02503e-6 | `sympy`+Thm6 |

Key consequences:
- **Refutation of `2609.14623v2` Sec. 8:** `exact_q05_N3.json` proves $V_4(P_{1/20})\le 2.7660136386 < 2.8459456599 = V_3(P_{1/20})$. (The likely reason v2's search missed it is that `anc/special_branch.py` used `np.logspace(-2.5, 1.5, N)`, which places almost all exit nodes outside $(0, H_q)\approx(0,1.2736)$.)
- **Beating v2's exact witnesses at every $N\in\{4,5,6\}$ and extending to $N=8$:** $2.747023$ vs $2.760419$ ($N=4$), $2.739439$ vs $2.739512$ ($N=5$), $2.735579$ vs $2.736108$ ($N=6$), and $2.732015$ ($N=8$, $n=9$).
- **Tightening the phase-diagram envelope $G_\kappa(P_{1/20})=\min_n[V_n(P_{1/20})+\kappa n]$:**
  $$
  2.470313 \le G_\kappa(P_{1/20}) \le \min\big\{2.845946+3\kappa,\ 2.766014+4\kappa,\ 2.747023+5\kappa,\ 2.739439+6\kappa,\ 2.735579+7\kappa,\ 2.732016+9\kappa\big\}.
  $$
- **Beating v2 Table 1 at $q=0.01,0.30,0.50,0.70,0.80$ with exact $N=3$ witnesses** (e.g., $4.29946<4.320$ at $q=0.01$, $0.83955<0.8397$ at $q=0.30$, $0.34622<0.3465$ at $q=0.50$, $0.10698<0.1070$ at $q=0.70$, $0.044625<0.044629$ at $q=0.80$).

---

## 6. Special-Branch Convergence and Certified Continuous Dual Bound ($q=1/20$)

### 6.1 Numerical convergence table (`reproduce_special_branch.py`, Clarabel `tol=1e-10`)

| Configuration | $N$ | $\sigma$ | Max constraint residual | Clarabel status |
|---|---:|---:|---:|---|
| `exact_ring` $(q,1)$ | 2 | 2.84594566 | `1.10e-10` | `optimal` |
| `exact_N3_nodes` | 3 | 2.76601330 | `4.61e-11` | `optimal` |
| `exact_N4_nodes` | 4 | 2.74702178 | `1.21e-10` | `optimal` |
| `exact_N5_nodes` | 5 | 2.73943751 | `5.82e-11` | `optimal` |
| `exact_N6_nodes` | 6 | 2.73557607 | `5.40e-11` | `optimal` |
| `exact_N8_nodes` | 8 | 2.73194803 | `3.75e-11` | `optimal` |
| `grid_N16` ($\{0.0475\}\cup\text{lin}[0.50,H_q-0.005]$) | 16 | 2.72911451 | `6.56e-11` | `optimal` |
| `grid_N25` ($\{0.0475\}\cup\text{lin}[0.50,H_q-0.005]$) | 25 | 2.72809699 | `1.33e-09` | `optimal` |
| `grid_N36` ($\{0.0475\}\cup\text{lin}[0.50,H_q-0.005]$) | 36 | 2.72779217 | `3.87e-09` | `optimal` |

(Note: for $N\ge 5$, CVXPY's reported `cvx` objective prints `inf` at the final barrier iterate while the solver exits `optimal` with constraint residual $\le 1.21\times 10^{-10}$; $\sigma$ is always computed directly from the returned primal `(alpha, beta, L)`.) All 15, 25, and 36 grid nodes are active ($\beta_i>10^{-7}$), supporting an isolated atom near $t_1\approx 0.0475$, a gap $(0.0475, \approx 0.50)$, and continuous support approaching $H_q$.

### 6.2 Weak duality theorem for the special branch (`verify_spec_dual.py`)

For any finite irreducible realization $(\alpha,\beta,L,t)$ on the special branch $p(S)\mathbf{1}=0$, note every $t_i\in[0,H_q)$: indeed $p(-t_i)=(t_i-\ell_q)(t_i-H_q)$, and irreducibility precludes $t_i\ge H_q$ because if $t_{\max}=\max_i t_i>H_q$ then $0\ge\sum_{j\ne i}L_{ij}(t_j-t_{\max})=\beta_i p(-t_{\max})>0$ (contradiction), while $t_{\max}=H_q$ forces $L_{ij}=0$ for all $t_j<H_q$ (reducible). Let $\Phi(u,v):=\sup_{k>0}[uk+v-(k-1)\log k]=u+v+w+w^{-1}-2$, where $w=W_0(e^{1-u})>0$ satisfies $\log w+w=1-u$.

**Weak duality.** Given dual variables $\mu_0,\mu_1\in\mathbb{R}$ and functions $\phi,\psi:[0,H_q)\to\mathbb{R}$ ($\psi(0)>0$), multiply the primal constraints by multipliers:
- $\mu_0(1-\sum_i\alpha_i)+\mu_1(b-\sum_i\alpha_i t_i)$,
- $+\sum_i\phi(t_i)(\beta_i t_i-\alpha_i+\sum_{j\ne i}(L_{ij}-L_{ji}))$,
- $-\sum_i\psi(t_i)\big(\sum_{j\ne i}L_{ij}(t_j-t_i)-\beta_i p(-t_i)\big)$.

Adding these zeros to $\sigma/r_B=\sum_i J(\alpha_i,\beta_i t_i)+\sum_{i<j}J(L_{ij},L_{ji})$ and grouping by edge yields
$$
\frac{\sigma}{r_B} = \mu_0+b\mu_1 + \sum_{i:\,t_i>0}\beta_i t_i\big[J(k_i,1)-u_{\mathrm{bd}}(t_i)k_i-v_{\mathrm{bd}}(t_i)\big] + \sum_{i:\,t_i=0}\big[J(\alpha_i,0)+\psi(0)c\beta_i-(\mu_0+\phi(0))\alpha_i\big] + \sum_{i<j}L_{ji}\big[J(k_{ij},1)-u_{\mathrm{in}}(t_i,t_j)k_{ij}-v_{\mathrm{in}}(t_i,t_j)\big],
$$
where $k_i=\alpha_i/(\beta_i t_i)$, $k_{ij}=L_{ij}/L_{ji}$,
$$
u_{\mathrm{bd}}(t)=\mu_0+\mu_1 t+\phi(t),\quad v_{\mathrm{bd}}(t)=-\phi(t)-\psi(t)\frac{p(-t)}{t},\quad u_{\mathrm{in}}(t,t')=\phi(t')-\phi(t)+\psi(t)(t'-t),\quad v_{\mathrm{in}}(t,t')=u_{\mathrm{in}}(t',t).
$$
(Verified numerically to machine precision against `exact_q05_N3.json` and `exact_q05_N8.json`: identity residuals $1.1\times 10^{-15}$ and $-5.1\times 10^{-16}$, with every boundary and internal edge gap strictly positive.) Hence $\sigma\ge r_B(\mu_0+b\mu_1)$ whenever:
- (0) $\psi(0)>0$ (so at $t_i=0$, finite $\sigma$ forces $\alpha_i=0$, and $+\psi(0)c\beta_i\ge 0$);
- (B) $\Phi(u_{\mathrm{bd}}(t),v_{\mathrm{bd}}(t))\le 0$ for all $t\in(0,H_q]$;
- (I) $\Phi(u_{\mathrm{in}}(t,t'),v_{\mathrm{in}}(t,t'))\le 0$ for all $t,t'\in[0,H_q)$.

In `spec_dual_q05.json`, we use the exact rational ansatz $\psi(t)=\frac{4}{H_q-t}+\psi_0(t)$ ($\deg\psi_0=7$) and $\phi'(t)+\psi_0(t)=-(H_q-t)g(t)$ ($\deg g=6$). The standalone script `verify_spec_dual.py` certifies:
- Objective $r_B(\mu_0+b\mu_1)\in[2.7237197273333, 2.7237197273333]$ (30-digit `mpmath.iv`);
- `[PASS] psi(0) in [1.541227, 1.541227] > 0` (30-digit `mpmath.iv`);
- `[PASS] Boundary (0, 0.005]`: $\max\Phi\le -2.175053\times 10^2 < 0$ (30-digit `mpmath.iv`);
- `[PASS] Boundary [0.005, H_q]` (3,360 adaptive intervals): $\max\Phi\le -6.985456\times 10^{-7} < 0$ (30-digit `mpmath.iv`);
- `[PASS] Internal Corner [H_q-0.04, H_q)^2` (500 slices, 30-digit `mpmath.iv`): exact all-$k>0$ proof splitting $T_{\mathrm{pole}}=4(w-1)^2-4(ws'-s)^2/(ss')-(k-1)\log k\le -4(ws'-s)^2/(ss')$ ($k=w^2$) and $T_{\mathrm{rem}}=-(k-1)D\frac{s+s'}{2}\bar g-D^2(\tilde p+\frac{k-1}{2}\bar p)$, verifying $g\in[0.1000,0.1234]>0$, $\psi_0'\in[0.4612,0.7958]$, $2c_p-P_1=0.12656\ge 0$, and $g_{\max}\delta^2=1.9743\times 10^{-4}\le 4$;
- `[PASS] Internal Cross strips` ($[0,H_q-0.04]\times[H_q-0.02,H_q)$ and transpose, 2,726 adaptive boxes, 30-digit `mpmath.iv`): $\max\Phi\le -2.988632\times 10^{-6} < 0$;
- `[PASS] Internal Diag1 [0, 1.11]` ($|t'-t|\le 0.002$, 2,000 slices, 30-digit `mpmath.iv`, 3rd-order Taylor with $C_4=0.0721$): min slack $=9.614577\times 10^{-3} > 0$;
- `[PASS] Internal Diag2 [1.108, H_q-0.02]` ($|t'-t|\le 0.006$, 100 slices, 30-digit `mpmath.iv`, exact local Corner 2a pole-split): min margin $=1.390067\times 10^{-2} > 0$;
- `[PASS] Internal Bulk [0, H_q-0.02]^2` (remaining region, vectorized IEEE-754 float64 outward-rounded intervals with $\ge 10^{-14}$ padding on basic ops [`>40x` unit roundoff $1.11\times 10^{-16}$], $10^{-13}$ on `exp`/`log`/`k*`, and $10^{-12}$ on $\Phi$, using exact 2nd-order Taylor Hessian via $d\Phi/du=k^*$, $dk^*/du=(k^*)^2/(1+k^*)$): 99,950 boxes, `max_depth=6`, $\max\Phi\le -1.096183\times 10^{-11}\le 0$.

---

## 7. Reproduction Commands

All commands run on 1 CPU core with no external solvers beyond Clarabel (used only in `reproduce_special_branch.py`; `verify_all.py` and `verify_spec_dual.py` are completely solver-free).

```bash
# 1. Exact witness checks (13 JSONs), Theorems 3 & 4 symbolic checks, Table 1, and 5,000 random CTMCs (~30 s)
TMPDIR="$PWD/.tmp/PC-011484" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-011484/verify_all.py

# 2. Continuous dual certificate for V_inf^spec(P_{1/20}) >= 2.72371972733 (~22 s)
TMPDIR="$PWD/.tmp/PC-011484" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-011484/verify_spec_dual.py

# 3. Special-branch numerical convergence table N=2..36 at q=1/20 (~4 s)
TMPDIR="$PWD/.tmp/PC-011484" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-011484/reproduce_special_branch.py
```

Directory contents of `submission/PC-011484/`: `solution.md`, `verify_all.py`, `verify_spec_dual.py`, `reproduce_special_branch.py`, `spec_dual_q05.json`, and 13 exact rational witnesses (`exact_q05_N{3,4,5,6,8}.json`, `exact_q{01,10,20,30,50,70,80,85}_N3.json`).

---

## 8. Weakest Steps and What Remains Open

1. **Off-special-branch optimality is open:** We do not prove $V_\infty(P_{1/20})=V_\infty^{\mathrm{spec}}(P_{1/20})$. Because `arXiv:2609.14623v2` Proposition 7 exhibits feasible realizations off the special branch ($p(S)\mathbf{1}\ne 0$), ruling out cheaper off-special-branch architectures remains open. (Our `verify_spec_dual.py` certifies $V_\infty^{\mathrm{spec}}(P_{1/20})\ge 2.723720$, whereas the unrestricted certified lower bound is Theorem 2's $2.470313$.)
2. **Remaining gap on $V_\infty(P_{1/20})$:** The unrestricted exact interval is $[2.470313,\,2.732016]$ (gap $0.2617$, ratio $1.106\times$). Closing this requires going beyond the 6 moments/constraints used in Theorem 2 (for instance exploiting the non-quadraticity of $J$ or higher transform moments of $f_q$).
3. **Finite-dimension attainment vs. nonattainment:** We do **not** prove whether $V_\infty(P_q)$ is attained at finite hidden dimension $n$ or only approached as $n\to\infty$ (either unrestrictedly or on the special branch, though the special-branch dual certificate's continuous active region on $[\approx 0.50, H_q)$ strongly suggests nonattainment along $p(S)\mathbf{1}=0$).
4. **General closed-form characterization of $V_\infty(P)$:** Theorem 1 reduces alternating renewal laws with exponential $A$-dwells to single-reset models, and Theorem 2 gives a sharp universal observable lower bound; a general exact variational/spectral characterization of $V_\infty(P)$ across arbitrary lumped Markov laws remains open.
5. **Hybrid precision in `verify_spec_dual.py`:** While the objective, $\psi(0)>0$, boundary, corner, cross strips, and both diagonal bands are certified in 30-digit `mpmath.iv`, the remaining bulk square `[0, H_q-0.02]^2` uses vectorized IEEE-754 float64 outward-rounded intervals with conservative padding ($\ge 10^{-14}$ on basic ops [`>40x` float64 unit roundoff $1.11\times 10^{-16}$], $10^{-13}$ on `exp`/`log`/`k*`, and $10^{-12}$ on $\Phi$) rather than `mpmath.iv` or directed hardware rounding mode.

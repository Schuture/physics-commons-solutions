# Power-Law Convergence Rate of the Radial Critical-Percolation Exploration to Radial $\mathrm{SLE}_6$ (PC-009124)

**Status / Verdict:** `result` (complete rigorous proof for bounded simply connected $\alpha$-Hölder domains $\Omega$ — including every piecewise smooth domain with nonzero interior angles — and any fixed $0 < \varepsilon < \operatorname{dist}(b, \partial\Omega)$, under Werner's canonical discrete radial percolation exploration).  
*Scope caveats explicitly noted:* (i) zero-angle outward cusps are piecewise smooth but fail the $\alpha$-Hölder condition (capacity-parametrized convergence in the uniformized disk $\mathbb{D}$ still holds without any boundary regularity hypothesis); (ii) the non-degenerate radius regime is $0 < \varepsilon < \operatorname{dist}(b, \partial\Omega)$ (if $\varepsilon > \operatorname{dist}(a, b)$ then $\tau_\varepsilon = \tau_\varepsilon^n = 0$ trivially; if $\operatorname{dist}(b, \partial\Omega) \le \varepsilon < \operatorname{dist}(a, b)$ the unstopped capacity-parametrized theorem on $[0, T]$ still holds with $\tau_\varepsilon, \tau_\varepsilon^n \le T$ deterministically, and the boundary-tangency hitting-time transfer is not claimed); (iii) we do not claim the sharp planar one-arm asymptotic of Du–Gao–Li–Zhuang (`arXiv:2205.15901`, Remark 1.1).

---

## Executive Summary and Main Theorem

Consider critical Bernoulli site percolation ($p_c = 1/2$) on the triangular lattice $\mathbb{T}_\eta$ of mesh (edge length) $\eta > 0$, whose dual hexagonal lattice $\mathbb{T}_\eta^*$ has hexagon diameter $h = \frac{2}{\sqrt{3}}\eta =: 1/n$ (so $\eta = \frac{\sqrt{3}}{2} n^{-1}$ and power-law bounds in $n^{-1}$ and $\eta$ are equivalent up to constants). Let $\Omega \subset \mathbb{C}$ be a bounded simply connected domain, $a \in \partial\Omega$ an accessible boundary prime end, and $b \in \Omega$ an interior point. Let $\mathfrak{p} : (\Omega; a, b) \to (\mathbb{D}; -1, 0)$ be the unique conformal map with $\mathfrak{p}(a) = -1$ and $\mathfrak{p}(b) = 0$, and let $\psi := \mathfrak{p}^{-1} : (\mathbb{D}; -1, 0) \to (\Omega; a, b)$.

Let $\Omega^n \subset \Omega$ be a $1/n$-discrete approximation of $(\Omega, a, b)$ in the radial sense of Binder–Richards (`arXiv:2407.10243`, Appendix 7, citing Definition 1.3(2)–(4)): $\Omega^n$ is a simply connected union of hexagons of $\mathbb{T}_\eta^*$ contained in $\Omega$ with $b \in \Omega^n$, boundary vertex $a^n \in \partial\Omega^n$ within $1/n$ of $a$ in Carathéodory distance $\operatorname{dist}_C^\Omega(\cdot, \cdot)$ (basepoint $b$), and interior vertex $b^n \in \Omega^n$ with $|b^n - b| \le 1/n$. Write $\mathfrak{p}^n : (\Omega^n; a^n, b^n) \to (\mathbb{D}; -1, 0)$ for the unique uniformizing map, and $\gamma^n$ for **Werner's canonical discrete radial percolation exploration** (`arXiv:0710.0856`, §13) from $a^n$ to $b^n$ (recalled precisely in §1.1), parameterized by radial capacity $t = -\log |((\varphi_t^n)^{-1})'(0)|$. Write $\gamma = \psi(\tilde{\gamma})$ for radial $\mathrm{SLE}_6$ from $a$ to $b$ in $\Omega$, where $\tilde{\gamma}$ is driven by $W(t) = -e^{i\sqrt{6} B(t)}$ in $(\mathbb{D}, -1, 0)$.

For any $r > 0$, define the first entrance times
\[
\tau_r := \inf\{t \ge 0 : |\gamma(t) - b| \le r\}, \qquad \tau_r^n := \inf\{t \ge 0 : |\gamma^n(t) - b^n| \le r\},
\]
and the curve metric (reparameterization-invariant uniform distance)
\[
d_{\mathcal{S}}(\beta_1, \beta_2) := \inf_{\theta} \sup_{s \in [0, t_1]} |\beta_1(s) - \beta_2(\theta(s))|,
\]
where the infimum runs over all increasing homeomorphisms $\theta : [0, t_1] \to [0, t_2]$.

> **Main Theorem (Power-law convergence rate for radial critical-percolation exploration).**  
> Let $\Omega \subset \mathbb{C}$ be a bounded simply connected domain, $a \in \partial\Omega$ an accessible prime end, $b \in \Omega$, $R > 0$, and $R_1 < \infty$ with $\operatorname{Crad}(\mathfrak{p}) = |\psi'(0)| > R$ and $\operatorname{diam}(\Omega) \le R_1$.
> 1. **(Unstopped capacity-parametrized convergence in $\mathbb{D}$.)** For every $T \ge 1$, there exist an exponent $u_{\mathbb{D}} > 0$ (depending only on absolute percolation exponents, independent of $T, R, R_1, \Omega$) and a threshold $N_{\mathbb{D}} = N_{\mathbb{D}}(T, R, R_1) < \infty$ such that for all $n \ge N_{\mathbb{D}}$, there is a coupling of $\gamma^n$ and $\tilde{\gamma}$ satisfying
>    \[
>    \mathbb{P}\!\left(\sup_{t \in [0, T]} |\tilde{\gamma}^n(t) - \tilde{\gamma}(t)| > n^{-u_{\mathbb{D}}}\right) < n^{-u_{\mathbb{D}}},
>    \]
>    where $\tilde{\gamma}^n := \mathfrak{p}^n(\gamma^n)$ is parameterized by radial capacity. (No cutoff $\sigma_\varepsilon$ and no boundary regularity on $\Omega$ are required.)
> 2. **(Physical-domain convergence in $\alpha$-Hölder domains.)** If $\psi : \mathbb{D} \to \Omega$ extends to an $\alpha$-Hölder map on $\overline{\mathbb{D}}$ for some $\alpha \in (0, 1]$ (in particular, if $\partial\Omega$ is piecewise smooth with all interior angles strictly positive), then for every $T \ge 1$ there exist $\lambda = \frac{1}{2}\min\{\alpha^2/100, \alpha u_{\mathbb{D}}\} > 0$ and $N_{\Omega} = N_{\Omega}(T, R, R_1, \alpha, \|\psi\|_\alpha) < \infty$ such that for all $n \ge N_{\Omega}$, under the same coupling,
>    \[
>    \mathbb{P}\!\left(\sup_{t \in [0, T]} |\gamma^n(t) - \gamma(t)| > n^{-\lambda}\right) < n^{-\lambda}.
>    \]
> 3. **(Convergence in $d_{\mathcal{S}}$ stopped at first entrance into $B(b, \varepsilon)$.)** Under the hypotheses of (2), fix any $0 < \varepsilon < \operatorname{dist}(b, \partial\Omega)$. Choosing $T = \max\{1, \log(2/\delta_\varepsilon)\}$ where $\psi(B(0, \delta_\varepsilon)) \subset B(b, \varepsilon/2)$ ensures $\tau_{\varepsilon/2}, \tau_{\varepsilon/2}^n \le T$ deterministically for all sufficiently large $n$. Then there exist $u = u(\alpha, u_{\mathbb{D}}) > 0$ (in fact $u = \lambda/10$) and $C = C(\Omega, a, b, \varepsilon) < \infty$ such that for all sufficiently small mesh $\eta > 0$, under the same coupling,
>    \[
>    \mathbb{P}\!\left(d_{\mathcal{S}}\!\left(\gamma^n|_{[0, \tau_\varepsilon^n]},\, \gamma|_{[0, \tau_\varepsilon]}\right) > \eta^u\right) \le C\, \eta^u.
>    \]

*(If one also assumes the problem's variant $\tau_\varepsilon^n = \inf\{t \ge 0 : |\gamma^n(t) - b| \le \varepsilon\}$, the proof holds verbatim since $|b^n - b| \le 1/n \le \delta/2$.)*

### Relation to Prior Work and What Is New Here

- **Du–Gao–Li–Zhuang (`arXiv:2205.15901`, *CMP* 405, 182 (2024)):** poses the radial power-law convergence rate (Remark 1.1 / `rmk:planeonearm`) and proves a chordal stopping-time transfer via half-plane 3-arm bounds (Proposition `prop:couple-SLE`, `chap2.tex` lines 483–510).
- **Binder–Richards (`arXiv:2407.10243`, Nov 2026 revision):** proves the chordal power-law rate for critical triangular site percolation (Theorem 6.13, `percmain`) and states a radial framework theorem (Appendix 7, Theorem 7.2, `mainthmradial`), verifying radial admissibility only for radial LERW, not percolation. Notice that in `mainthmradial`:
  1. The stopping time $\sigma_\varepsilon := \inf\{t \ge 0 : |g_t(1) - W(t)| \le \varepsilon\} \wedge T$ enters **only** through the radial $\mathrm{SLE}_\kappa$ derivative bound (Step 1, event $B_n$, citing Viklund `arXiv:1205.5734` Prop. A.5).
  2. The radial admissibility framework (`def:family` in Appendix 7) fixes witnessing configurations $\mathfrak{v}^{(1)}, \mathfrak{v}^{(2)} \in \mathcal{V}_{\mathrm{rad}}$, which matches percolation **only up to the first disconnection time** $\tau_1$ (directly via chordal Theorem 6.13 applied to the chordal exploration from $a^n$ to $\mathfrak{p}^{-1}(1)^n$, up to $\sigma_\varepsilon$). After disconnection, the active free boundary arc $I_t$ shrinks dynamically and can become arbitrarily close to $1$, destroying fixed-configuration admissibility and causing the naive macroscopic RSW cost $c_0^{C(R_1/\theta_0^2)^2}$ of `BR` Lemma 6.10 (`lem:macroRSW`) to blow up faster than any power of $n$.
  3. Theorem 7.2 outputs the supremum norm on $[0, \sigma_\varepsilon]$ in capacity parametrization, not $d_{\mathcal{S}}$ stopped at $\tau_\varepsilon = \inf\{t : |\gamma(t) - b| \le \varepsilon\}$.

**New ingredients proved completely in this document:**
1. **§2:** Complete 4-circuit proof of the radial KS condition (Definition 1.4 / `cond:KS`) for Werner's radial exploration across *all* wall-color pairs $(\gamma_L, \gamma_R, I_\tau)$ and disconnection resets, including the exact strip-crossing orientation argument.
2. **§3:** Radial Cardy–Smirnov observable, verification of the radial BPZ equation (7.3) at $\kappa = 6$, and exact uniform $\theta_0$-scaling of $B_{\mathrm{rad}}, C_{\mathrm{rad}}, \det M$, and derivatives for all active-arc separations $\theta_0 \in (0, \pi]$.
3. **§4:** A 4-line KS boundary Hölder bound valid uniformly over all simply connected hexagonal domains of any mesh $h > 0$ and any diameter (Lemma 4.1); a uniform rough-quad Cardy/RSW lower bound $\mathbb{P}(A \xleftrightarrow{\text{blue}} B) \ge c_0(M_0)$ for $\mathrm{EL}_{\mathrm{cont}}(\Omega; A, B) \le M_0$ (Lemma 4.2); polynomial RSW connection bounds from continuum harmonic measure for both single and disjoint double connections (Proposition 4.3, Sub-lemma A); and the resulting $\theta_0$-uniform BCL observable estimate for all $\theta_0 \ge n^{-\gamma_{\mathrm{arc}}}$ (Theorem 4.4), carefully checking every link (1)–(7) and the non-circular exponent hierarchy.
4. **§5:** Bridge lemma handling excursions where $\theta_0 < \theta_* = n^{-\gamma_{\mathrm{arc}}}$ via disjoint-quad Lemma 4.2 crosscut sealing and exact conformal capacity/driving jump bounds (Lemma 5.1); an adaptive-step Skorokhod martingale-to-Brownian coupling lemma via exact MGF induction and Freedman's inequality (Lemma 5.2); a sub-Gaussian disconnection count bound $K_0 = \lceil C\sqrt{T\log n}\rceil$ (Lemma 5.3); and unstopped driving convergence on $[0, T]$ (Theorem 5.4).
5. **§6:** Complete **unstopped** radial $\mathrm{SLE}_6$ derivative estimate on $[0, T]$ (eliminating $\sigma_\varepsilon$ completely!) using the exact radial backward local martingale at $\kappa = 6, \nu = 5/9$, an exact $D_s^r$ Itô drift inequality with coming-down-from-infinity ODE $g(t) \le (9/10)^{5/54} t^{-5/54}$ (with $c_2 - c_0 = 0$ identically), and a grid + Brownian modulus + backward ODE/Koebe union bound.
6. **§7–§8:** Capacity-parametrized convergence on $[0, T]$ via Viklund's radial Lemma 3.4 (`arXiv:1205.5734`) and `BR` Lemma 7.1, plus a **radial hitting-time continuity lemma** (Proposition 8.2) proving $\mathbb{P}(\operatorname{diam}(\gamma[\tau_{\varepsilon+2\delta}, \tau_{\varepsilon-\delta}]) > \delta^{1/6}) \le C(\Omega, a, b, \varepsilon)\delta^{0.2}$ via tilted half-plane 3-arm bounds, a $c_s$-shifted-half-plane reduction (avoiding cone exponents), and an $M^{K_0} = \delta^{-o(1)}$ exponential-moment induction over the loop sequence!

Symbolic and numerical checks of §§3, 5, and 6 are reproducible via [verify_radial_sle.py](file://verify_radial_sle.py).

---

## 1. Exact Setup, Discrete Radial Exploration, and Audit of Binder–Richards Theorem 7.2

### 1.1 Canonical Discrete Radial Percolation Exploration (Werner `arXiv:0710.0856`, §13)

Color each hexagon of $\mathbb{T}_\eta^* \cap \Omega^n$ independently **blue** (open) or **yellow** (closed) with probability $1/2$. Maintain at each vertex step $t$ of the exploration path $\gamma^n$:
- the current unexamined simply connected component $\Omega_t^n$ containing the interior target hexagon $h_{b^n}$ centered at $b^n$ (equivalently, the geometric slit domain $D_t^n := \Omega^n \setminus \gamma^n[0, t]$; by the exploration-slit argument of `BR`, $\partial\Omega_t^n$ and $\partial D_t^n$ stay within $Ch$ of each other, with separate prime-end sides retained);
- a partition of $\partial\Omega_t^n$ into three contiguous arcs: the explored **yellow** boundary $\gamma_L$ (on the left of $\gamma^n$ looking into $\Omega_t^n$), the explored **blue** boundary $\gamma_R$ (on the right of $\gamma^n$), and the **active free** boundary arc $I_t$ (initially at $t = 0$, $I_0 = \partial\Omega^n \setminus \{a^n\}$, with $\gamma_L$ and $\gamma_R$ reduced to the two sides of the starting edge at $a^n$, facing into $\Omega^n$).

The evolution proceeds hexagon-by-hexagon:
1. When the tip hexagon ahead of $\gamma^n$ lies strictly inside $\Omega_t^n$, reveal its i.i.d. color: turn **left** (keeping blue on the right) if blue, and **right** (keeping yellow on the left) if yellow.
2. When $\gamma^n$ hits a site on $\gamma_L$ (yellow) or $\gamma_R$ (blue), it respects that boundary color and turns accordingly (always staying in the component containing $b^n$).
3. When $\gamma^n$ hits a vertex $p \in I_t$ on the active free arc, it turns **in the direction toward $b^n$**: the sub-arc of $I_t$ cut off from $b^n$ by $\gamma^n[0, t]$ is discarded, and the newly exposed side of $p$ facing into $\Omega_t^n$ inherits the color consistent with the turn (yellow if discarded on the left, blue if discarded on the right).
4. **Disconnection reset ($\tau_m$):** At the first step $\tau_m$ when $I_t$ becomes empty (i.e., $\gamma^n$ disconnects $b^n$ from all of $I_{\tau_{m-1}}$, closing a monochromatic loop around $b^n$ — blue if wound clockwise, yellow if wound counterclockwise — or connecting $\gamma_L$ to $\gamma_R$ / hitting the last point of $I_{\tau_{m-1}}$), move one step ($\le h$) onto the boundary of the unexamined component $\Omega_{\tau_m}^n$ containing $b^n$, **forget** the colors of $\partial\Omega_{\tau_m}^n$, reset $I_{\tau_m} := \partial\Omega_{\tau_m}^n \setminus \{\gamma^n(\tau_m)\}$, and restart the procedure inside $\Omega_{\tau_m}^n$ using the unexamined i.i.d. percolation configuration on $\Omega_{\tau_m}^n$.

*(The stopping rule halts when $\gamma^n$ enters $B(b^n, \varepsilon)$, or at any earlier vertex stopping time. Note that all hexagons strictly inside $\Omega_t^n$ are unrevealed and i.i.d. $\mathrm{Bernoulli}(1/2)$ at every vertex stopping time $\tau$, giving the exact **domain Markov property** in the state $\mathfrak{S}_\tau^n = (\Omega_\tau^n, \gamma_L, \gamma_R, I_\tau, \gamma^n(\tau), b^n)$.)*

We remark on the **exact** correspondence with chordal exploration: for any vertex $c \in I_t$, let $\hat{\gamma}^n$ be the chordal exploration in $\Omega_t^n$ from $\gamma^n(t)$ to $c$ obtained by coloring the sub-arc $(\gamma^n(t), c)_{\mathrm{ccw}}$ of $\partial\Omega_t^n$ blue (extending $\gamma_R$) and $(c, \gamma^n(t))_{\mathrm{ccw}}$ yellow (extending $\gamma_L$). Coupling $\gamma^n$ and $\hat{\gamma}^n$ to share the same i.i.d. colors inside $\Omega_t^n$, their paths coincide **identically** up to the first vertex time $\tau_c$ at which $\gamma^n$ disconnects $b^n$ from $c$ (because every hit on $I_t$ before $\tau_c$ discards a sub-arc not containing $c$, turning in the direction of $c$, which agrees with the fictitious color on that sub-arc!).

### 1.2 Hypothesis-by-Hypothesis Audit of Binder–Richards Theorem 7.2 (`arXiv:2407.10243`)

| Hypothesis of BR Thm. 7.2 (`mainthmradial`) | Status for Critical Triangular Site Percolation | Resolution in This Proof |
|---|---|---|
| Discrete radial approximation ($b \in D^n$, $|b^n - b| \le 1/n$, Def. 1.3(2)–(4), $a^n$ $1/n$-Carathéodory close, $\operatorname{Crad}(\mathfrak{p}) > R$, $\operatorname{diam}(D) \le R_1$) | Assumed verbatim | Lemma 7.1 gives $\operatorname{Crad}_t^n = e^{-t}\operatorname{Crad}_0^n \ge e^{-T} R/6$ for $t \le T$. |
| Domain Markov property at vertex stopping times | Exact (unrevealed hexagons i.i.d.) | §1.1 (valid across all disconnections $\tau_m$). |
| Uniform radial KS condition (Def. 1.4 / `cond:KS` with interior target $b^n$) | **Not verified in BR for radial percolation** | **Proved in §2** (4-circuit block across all $(\gamma_L, \gamma_R, I_\tau)$ and resets). |
| Radial tip structure modulus on $[0, T]$ | Follows from radial KS + BR Appendix 7 | §2 (`BR` Appendix 7 lines 2274–2282 + `KS` Prop. 2.6). |
| Weak radial $6$-admissibility (Def. 3.1, $\mathcal{X}_{\mathrm{rad}}^{m,l}$, radial BPZ (7.3), non-degeneracy, almost-martingale, dynamic closeness) | **Fails verbatim** after first disconnection (fixed $\mathfrak{v}^{(1)}, \mathfrak{v}^{(2)}$ conflict with shrinking $I_t$); **holds up to $\tau_1$** (directly via chordal Thm. 6.13 up to $\sigma_\varepsilon$) | Replaced for full $[0, T]$ by dynamic $c_2 \in I_{t_k}$ (§3) + Sub-lemma A & $\theta_0$-uniform BCL (§4) + bridge lemma & adaptive Skorokhod coupling (§5). |
| Radial $\mathrm{SLE}_6$ derivative estimate | BR invokes Viklund `[V, Prop. A.5]`, **only on $[0, \sigma_\varepsilon]$** | **Improved to unstopped $[0, T]$ in §6** ($\beta = 99/100$, $q = 1/60$). |
| Radial Viklund comparison (`[V, Lemma 3.4]`, `arXiv:1205.5734`) & Hölder transfer (`BR` Lem. 7.1 + Lem. 3.21) | Holds verbatim on $[0, T]$ once above 3 inputs hold | §7 (giving $\sup_{t\in[0,T]} |\gamma^n(t) - \gamma(t)| \le n^{-\lambda}$). |
| Transfer from capacity-parametrized $[0, T]$ to $d_{\mathcal{S}}$ stopped at $\tau_\varepsilon$ | **Not in BR Thm. 7.2** | **Proved in §8** (hitting-time continuity lemma for radial $\mathrm{SLE}_6$). |

*(Remark on the first-disconnection regime: up to $\tau_1 \wedge \sigma_\varepsilon$, the radial exploration coincides identically with the chordal exploration from $a^n$ to $c_0^n := \mathfrak{p}^{-1}(1)^n$, so `BR` Theorem 6.13 (`percmain`) already gives a power-law rate up to $\tau_1 \wedge \sigma_\varepsilon$ — though note $\tau_1$ itself is a random stopping time whose continuity requires the same hitting-time analysis if stopped in $d_{\mathcal{S}}$.)*

---

## 2. Radial KS Condition and Radial Tip Structure Modulus

> **Proposition 2.1 (Uniform radial KS condition).**  
> There exists an absolute constant $C_{\mathrm{KS}} > 1$ (independent of $n, \Omega, \Omega^n, a^n, b^n$) such that for every vertex stopping time $\tau$ of Werner's radial exploration $\gamma^n$ and every annulus $A = A(z_0, r, R)$ with $r \ge h$ and $R \ge C_{\mathrm{KS}} r$,
> \[
> \mathbb{P}\!\left(\gamma^n[\tau, \tau_{\mathrm{end}}] \text{ makes a crossing of } A \text{ contained in } \overline{A_\tau^{D^n}} \;\middle|\; \mathcal{F}_\tau^n\right) < \frac{1}{2} \qquad \text{a.s.},
> \]
> where $A_\tau^{D^n}$ is defined as in `BR` Definition 1.4 (`def:unforcros`) with target $b^n$.

**Proof.** Let $q \in (0, 1)$ be the universal RSW lower bound such that for every $s \ge C_{\mathrm{RSW}} h$ (with an absolute constant $C_{\mathrm{RSW}} \ge 1$), the probability in i.i.d. critical site percolation on $\mathbb{T}_\eta$ that $A(z_0, s, 3s)$ contains a monochromatic blue circuit separating $B(z_0, s)$ from $\infty$ is at least $q$ (and by color symmetry, the same for yellow; cf. `arXiv:1212.6215`, §4.2, eq. `ie: percolation choking surface`). Choose an integer $k_0 \ge 1$ such that $(1 - q^4)^{k_0} < 1/2$, and set
\[
C_{\mathrm{KS}} := 81^{3 k_0} C_{\mathrm{RSW}}.
\]
Let $\tilde{r} := \max\{r, C_{\mathrm{RSW}} h\}$. Since $r \ge h$, we have $R / \tilde{r} \ge 81^{3 k_0}$. Any crossing of $A(z_0, r, R)$ contained in $\overline{A_\tau^{D^n}}$ contains a crossing of $A(z_0, \tilde{r}, R)$ contained in $\overline{A_\tau^{D^n}}$. Partition $A(z_0, \tilde{r}, 81^{3 k_0}\tilde{r})$ into $3 k_0$ disjoint concentric annuli $A_j := A(z_0, 81^{j-1}\tilde{r}, 81^j \tilde{r})$ ($j = 1, \dots, 3 k_0$). By pigeonhole, deleting the at most $2$ annuli containing $\gamma^n(\tau)$ or $b^n$ leaves at least $k_0$ disjoint annuli $A_{j_1}, \dots, A_{j_{k_0}}$, each avoiding $\{\gamma^n(\tau), b^n\}$. (In fact, keeping even the first $k_0$ such annuli suffices; they are disjoint and depend only on $\mathcal{F}_\tau^n$.)

For each $A_* = A(z_0, r', 81 r') \in \{A_{j_1}, \dots, A_{j_{k_0}}\}$, subdivide $A_*$ into four disjoint concentric annuli
\[
B_1 := A(z_0, r', 3r'), \quad B_2 := A(z_0, 3r', 9r'), \quad B_3 := A(z_0, 9r', 27r'), \quad B_4 := A(z_0, 27r', 81r').
\]
Extend the unrevealed i.i.d. percolation configuration $\omega_\tau$ on $\Omega_\tau^n$ independently to all of $\mathbb{T}_\eta^*$, and define the event $\mathcal{E}(A_*)$ that $B_1$ contains a yellow circuit $C_{Y,1}$, $B_2$ contains a blue circuit $C_{B,1}$, $B_3$ contains a yellow circuit $C_{Y,2}$, and $B_4$ contains a blue circuit $C_{B,2}$, each separating $B(z_0, r')$ from $\infty$. By independence across the disjoint annuli $B_1, \dots, B_4$, $\mathbb{P}(\mathcal{E}(A_*) \mid \mathcal{F}_\tau^n) \ge q^4$.

We claim that $\mathcal{E}(A_*)$ **deterministically forbids** $\gamma^n[\tau, \tau_{\mathrm{end}}]$ from making an unforced crossing of $A(z_0, r, R)$ in $D_\tau^n$ (i.e., a crossing contained in $\overline{Q}$ for some connected component $Q$ of $A(z_0, r, R) \cap D_\tau^n$ that does not disconnect $\gamma^n(\tau)$ from $b^n$ in $D_\tau^n$). Assume for contradiction that $\mathcal{E}(A_*)$ occurs and such a crossing exists; let $W$ be the connected component of $D_\tau^n \setminus Q$ containing both $\gamma^n(\tau)$ and $b^n$. Let $Q_0 \subset Q \cap A_*$ be a connected component of $A_* \cap D_\tau^n$ that is crossed by $\gamma^n[\tau, \tau_{\mathrm{end}}]$ from $\partial B(z_0, 81r')$ to $\partial B(z_0, r')$ (or vice versa), and let $t_{\mathrm{out}} \ge \tau$ be the **first** time $\gamma^n[\tau, \tau_{\mathrm{end}}]$ reaches the side of $Q_0$ not bordering $W$ (we first check $Q_0$ separates $W$ from that side!).

- **Case 1: $Q_0$ is doubly connected** (it contains a closed loop separating $B(z_0, r')$ from $\mathbb{C} \setminus B(z_0, 81r')$). Then $C_{Y,1}$ and $C_{B,1}$ lie completely inside $Q_0 \subset D_\tau^n$ as closed monochromatic loops surrounding $z_0$. Since $Q_0 \subset Q$ does not disconnect $\gamma^n(\tau)$ from $b^n$, both points lie in the same component of $\mathbb{C} \setminus A_*$ (either both outside $\overline{B(z_0, 81r')}$ or both inside $B(z_0, r')$). To cross $Q_0$ from the side containing $\{\gamma^n(\tau), b^n\}$ to the opposite circle, $\gamma^n$ must cross both $C_{Y,1}$ and $C_{B,1}$, impossible since a blue–yellow interface cannot cross a closed monochromatic hexagon circuit strictly inside $\Omega_\tau^n$.
  *(Note: even if a disconnection reset $\tau_m$ occurred before reaching $C_{Y,1}$, the new domain $\Omega_{\tau_m}^n$ contains $b^n$ and therefore lies strictly on the $\{\gamma^n(\tau), b^n\}$-side of $C_{Y,1}$; the closed loop $C_{Y,1}$ stays strictly inside $\Omega_\tau^n$ and is never reached.)*

- **Case 2: $Q_0$ is simply connected.** Then $Q_0$ is a topological rectangle with two opposite ends on $\partial B(z_0, r')$ and $\partial B(z_0, 81r')$ and two opposite side boundary arcs $\sigma_1, \sigma_2 \subset \partial D_\tau^n$ (indexed so that, facing from the $W$-end into $Q_0$, $\sigma_1$ lies on the **right** and $\sigma_2$ lies on the **left**). Moreover, $D_\tau^n \setminus Q_0$ has exactly two connected components (otherwise a path in $D_\tau^n \setminus Q_0$ joining the two ends of $Q_0$, closed through $Q_0$, would form a Jordan curve in $D_\tau^n$ enclosing one of $\sigma_1, \sigma_2 \subset \partial D_\tau^n$, contradicting simple connectivity of $D_\tau^n$). Because $Q_0 \subset Q$ does not disconnect $\gamma^n(\tau)$ from $b^n$, both $\gamma^n(\tau)$ and $b^n$ lie in the same component $W_0 \supset W$ of $D_\tau^n \setminus Q_0$; call the other end of $Q_0$ the *far end* $E_{\mathrm{far}}$.

  Without loss of generality assume $W_0$ borders the outer circle $\partial B(z_0, 81r')$ (the inner-circle case is identical, using $B_1, B_2$ with the pair $(C_{Y,1}, C_{B,1})$ in place of $(C_{B,2}, C_{Y,2})$). Since $C_{B,2}$ and $C_{Y,2}$ are closed loops around $z_0$ separating the two ends of $Q_0$, there exist minimal crosscuts (hexagon chains) $\beta_4 \subset C_{B,2} \cap \overline{Q_0}$ (blue, in $B_4$) and $\beta_3 \subset C_{Y,2} \cap \overline{Q_0}$ (yellow, in $B_3$), each joining a point of $\sigma_1$ to a point of $\sigma_2$ and separating the $W_0$-end from $E_{\mathrm{far}}$ inside $Q_0$, with $\beta_4$ closer to $W_0$ than $\beta_3$. Write $u_4 := \beta_4 \cap \sigma_2$, $v_4 := \beta_4 \cap \sigma_1$, $u_3 := \beta_3 \cap \sigma_2$, $v_3 := \beta_3 \cap \sigma_1$, and let $S_{34} \subset Q_0$ be the strip between $\beta_4$ and $\beta_3$.

  Recall that $\gamma^n$ always keeps **yellow on its left** and **blue on its right** (and cannot step across a blue or yellow hexagon strictly inside $\Omega_\tau^n$, nor re-enter a component cut off from $b^n$!).
  1. Let $s_3 \in (\tau, t_{\mathrm{out}})$ be the **first** time $\gamma^n[\tau, t_{\mathrm{out}}]$ exits $S_{34}$ into the $E_{\mathrm{far}}$-side of $\beta_3$ (this must occur since $\gamma^n(\tau) \in W_0$ lies on the $W_0$-side of $\beta_4$ and $\gamma^n(t_{\mathrm{out}}) \in E_{\mathrm{far}}$ lies on the $E_{\mathrm{far}}$-side of $\beta_3$). Because $\beta_3$ is a solid yellow chain separating $S_{34}$ from $E_{\mathrm{far}}$ and $\gamma^n$ keeps yellow on its left, $\gamma^n$ can cross from the $S_{34}$-side to the $E_{\mathrm{far}}$-side of $\beta_3$ **only** at its right-hand endpoint $v_3 \in \sigma_1$ (and cannot do so at all if $v_3 \in \gamma_L$). Hence $\gamma^n(s_3) = v_3 \in \sigma_1$.
  2. Let $s_4 \in (\tau, s_3)$ be the **last** time before $s_3$ that $\gamma^n$ enters $S_{34}$ from the $W_0$-side of $\beta_4$. Because $\beta_4$ is a solid blue chain separating $W_0$ from $S_{34}$ and $\gamma^n$ keeps blue on its right, $\gamma^n$ can cross from the $W_0$-side to the $S_{34}$-side of $\beta_4$ **only** at its left-hand endpoint $u_4 \in \sigma_2$ (and cannot do so at all if $u_4 \in \gamma_R$). Hence $\gamma^n(s_4) = u_4 \in \sigma_2$.
  3. *(Note that a disconnection reset $\tau_m \in (\tau, s_3)$ cannot alter the colors of the unvisited hexagons of $\beta_4$ or $\beta_3$ strictly inside $\Omega_{\tau_m}^n$, nor let $\gamma^n$ leave $S_{34}$ except through $\sigma_1 \cup \sigma_2$. If a reset $\tau_m \in (\tau, s_3]$ occurred, $\Omega_{\tau_m}^n$ is the component containing $b^n \in W_0$: if $\tau_m \in (s_4, s_3]$, then $\gamma^n[s_4, s_3]$ is checked below; if $\tau_m \le s_4$, then at $\tau_m$ the boundary resets to free, which only widens the allowed endpoints on $\sigma_1, \sigma_2$ without violating orientation steps 1–2!)*
  4. Now the continuous sub-arc $\gamma^n[s_4, s_3] \subset \overline{S_{34}} \subset \overline{Q_0}$ joins $u_4 \in \sigma_2$ (left wall) to $v_3 \in \sigma_1$ (right wall). Therefore $\gamma^n[s_4, s_3]$ separates the $W_0$-end of $Q_0$ (and hence all of $W_0$, including **$b^n$**!) from the $E_{\mathrm{far}}$-side of $Q_0$ (including **$\gamma^n(t_{\mathrm{out}})$**!). Since $\gamma^n$ always stays in the connected component containing $b^n$ (whether or not a disconnection reset fires at $s_3$ or earlier!), $\gamma^n$ can never reach $\gamma^n(t_{\mathrm{out}}) \in E_{\mathrm{far}}$ after time $s_3$, contradicting $s_3 < t_{\mathrm{out}}$.

  *(Check the special case where $\gamma^n$ already touched $v_3$ earlier or where $u_4$ lies on $\partial\Omega_\tau^n$: because $s_3$ is a vertex time where $\gamma^n[s_4, s_3] \subset \overline{S_{34}}$ crosses $Q_0$ from $\sigma_2$ to $\sigma_1$, even in the limit where $u_4$ and $v_3$ are touched via free boundary $I_\tau$ — turning toward $b^n$ at $u_4 \in I_\tau$ or $v_3 \in I_\tau$ — the curve $\gamma^n[s_4, s_3]$ is a geometric barrier cutting $Q_0$ into the $W_0$-side containing $b^n$ and the $E_{\mathrm{far}}$-side containing $t_{\mathrm{out}}$, so the $E_{\mathrm{far}}$-side is discarded immediately at $s_3$.)*

Thus $\mathcal{E}(A_{j_m})$ blocks the unforced crossing for every $m = 1, \dots, k_0$. By independence across the disjoint annuli $A_{j_1}, \dots, A_{j_{k_0}}$, the conditional probability of an unforced crossing is at most $(1 - q^4)^{k_0} < 1/2$. $\square$

*(Remark on the exploration-slit lattice curve: passing from the hexagon-boundary path $\gamma^n$ on $\Omega_t^n$ to the uniformized curve $\tilde{\gamma}^n = \mathfrak{p}^n(\gamma^n)$ in $\mathbb{D}$, Kemppainen–Smirnov `arXiv:1212.6215` Proposition 2.6 preserves the KS condition with an absolute disk modulus $M_{\mathrm{KS}}$, and `BR` Lemma `lem:G3` gives the power bound with $\Delta_{\mathrm{KS}} = \log 2 / \log(2 M_{\mathrm{KS}}) > 0$. By the radial transfer in `BR` Appendix 7 (`RateOfConvergence.tex`, lines 2274–2282; Corollary `cor:tip`), for every $T \ge 1$ and $p_\star \in (0, 1/2)$, there exists $c_{\mathrm{tip}} > 0$ (depending only on $M_{\mathrm{KS}}$ and $p_\star$) such that for fixed $\bar{\delta}_n = n^{-a}$ and sufficiently large $n$, the radial tip structure modulus satisfies $\mathbb{P}(\eta_{\mathrm{tip}}^{(n)}(\bar{\delta}_n) \le \bar{\delta}_n^{p_\star}) \ge 1 - C(T)\bar{\delta}_n^{c_{\mathrm{tip}}}$.)*

*(Subtle check on $r < h$: for $\gamma^n$ in $\Omega^n$, all edges have length $h/\sqrt{3}$, so for $r \in [h/2, h)$ replacing $C_{\mathrm{KS}}$ by $2 C_{\mathrm{KS}}$ works identically. In `KS` Prop. 2.6, the lattice curve's unforced crossings are defined for annuli with $R \ge C_{\mathrm{KS}}' r$ and $r \ge h/2$, matching `arXiv:1212.6215` §4.2 lines 1180–1215 verbatim.)*

---

## 3. Radial Cardy–Smirnov Observable, Radial BPZ ($\kappa = 6$), and Uniform $\theta_0$-Scaling

At any vertex time $t_k$ of $\gamma^n$, let $\varphi_{t_k}^n : (\Omega_{t_k}^n, b^n) \to (\mathbb{D}, 0)$ be the radial uniformizing map normalized so that $\varphi_{t_k}^n(\gamma^n(t_k)) = W_{t_k}^n = e^{i\xi^n(t_k)}$ (with $\xi_0^n = \pi$ so $W_0^n = -1$, matching `BR`; for convenience in local centered coordinates we rotate by $(W_{t_k}^n)^{-1}$ so the tip sits at $1 = e^{i\cdot 0}$ and the radial angle lift satisfies $\xi^n(t) = \arg(W_t^n / W_{t_k}^n)$ with $\xi^n(t_k) = 0$).

In centered coordinates on $\partial\mathbb{D}$, the active free arc $I_{t_k}$ maps to an open arc $(e^{i\alpha_k}, e^{i\beta_k}) \subset \partial\mathbb{D} \setminus \{1\}$ with $0 < \alpha_k < \beta_k < 2\pi$; matching the orientation convention of §§1.1 and 2 (yellow on the left and blue on the right looking into $\Omega_{t_k}^n$ from $1$), the explored arcs are $\gamma_R \mapsto [1, e^{i\alpha_k}]$ ccw (blue) and $\gamma_L \mapsto [e^{i\beta_k}, 1]$ cw (yellow). Define the **active-arc separation parameter**
\[
\theta_0(t_k) := \sup_{\theta \in (\alpha_k, \beta_k)} \min\{\theta,\; 2\pi - \theta\} \in (0, \pi].
\]
*(Observe that $\theta_0(t_k) = \pi$ whenever $-1 \in \varphi_{t_k}^n(I_{t_k})/W_{t_k}^n$ — in particular, $\theta_0(\tau_m) = \pi - O(n^{-1/2})$ at $t = 0$ and immediately after every disconnection reset $\tau_m$! On the other hand, $\theta_0(t_k) < \theta_*$ means that all of $\varphi_{t_k}^n(I_{t_k})/W_{t_k}^n$ lies inside $\{e^{i\theta} : |\theta| < \theta_*\}$.)*

### 3.1 Choice of Auxiliary Prime Ends When $\theta_0(t_k) \ge \theta_*$

Fix a threshold $\theta_* := n^{-\gamma_{\mathrm{arc}}}$ (with small absolute $\gamma_{\mathrm{arc}} > 0$ specified in §4.4). Suppose $\theta_0 := \theta_0(t_k) \ge \theta_*$. By reflection symmetry $\theta \mapsto 2\pi - \theta$ (which flips blue $\leftrightarrow$ yellow and leaves all bounds identical), assume without loss of generality that there exists a point $c_2 \in I_{t_k}$ whose centered angle satisfies $\theta_2 = 2\pi - \theta_0' \in [\pi, 2\pi - \frac{9}{10}\theta_0]$ (for notational simplicity write $\theta_0$ for $\theta_0' \in [\frac{9}{10}\theta_*, \pi]$).

Define two witnessing triples $(\theta_1, \theta_2, \theta_3^{(\ell)})$ ($\ell = 1, 2$) in counterclockwise order $0 < \theta_1 < \theta_2 < \theta_3^{(\ell)} < 2\pi$ by:
\[
\theta_1 := \begin{cases} \pi & \text{if } \theta_0 \in (0, \pi/2], \\ \pi/2 & \text{if } \theta_0 \in (\pi/2, \pi], \end{cases}
\qquad
\theta_2 := 2\pi - \theta_0,
\qquad
\theta_3^{(\ell)} := 2\pi - c_\ell \theta_0,
\quad c_1 := \tfrac{1}{2},\; c_2 := \tfrac{1}{4}.
\]
*(Choose discrete boundary prime ends $c_1^n, c_2^n, c_3^{(\ell),n} \in \partial\Omega_{t_k}^n$ with $c_2^n \in I_{t_k}$ whose centered angles lie within $O_T(n^{-1/2}) \ll \theta_0/100$ of $\theta_1, \theta_2, \theta_3^{(\ell)}$; note $c_1^n \in \gamma_R \cup I_{t_k}$ and $c_3^{(\ell),n} \in I_{t_k} \cup \gamma_L$.)*

In centered coordinates, the four points $1, e^{i\theta_1}, e^{i\theta_2}, e^{i\theta_3}$ are in counterclockwise order and satisfy:
\[
\min\big\{\theta_1,\; \theta_2 - \theta_1,\; \theta_3 - \theta_2,\; 2\pi - \theta_3\big\} \;\ge\; \frac{1}{4}\theta_0,
\]
and the continuum harmonic measure from $0$ of each of the four boundary arcs between consecutive points is at least $\frac{\theta_0}{8\pi}$.

Define the **radial Cardy–Smirnov observable** $\mathfrak{h}(\theta_1, \theta_2, \theta_3) := H_{(\mathbb{D};\, e^{i\theta_1}, e^{i\theta_2}, e^{i\theta_3})}(1)$, where $H_{(\mathbb{D};\, \eta_1, \eta_2, \eta_3)} : \mathbb{D} \to T$ is the conformal map onto the equilateral triangle $T = \operatorname{conv}(1, \tau, \tau^2)$ ($\tau = e^{2\pi i/3}$) sending $(\eta_1, \eta_2, \eta_3) \mapsto (1, \tau, \tau^2)$. By Schwarz–Christoffel representation,
\[
\mathfrak{h}(\theta_1, \theta_2, \theta_3) = A_0 + B_0\, G(u), \qquad G'(u) = (-u)^{-2/3}(1 - u)^{-2/3},
\]
where $A_0, B_0 \in \mathbb{C}$ ($|B_0| = \frac{\sqrt{3}}{B(1/3, 1/3)} = \text{const} > 0$) and $u$ is the real negative Möbius cross-ratio
\[
u(\theta_1, \theta_2, \theta_3) = \frac{(e^{i\theta_1} - 1)(e^{i\theta_2} - e^{i\theta_3})}{(e^{i\theta_1} - e^{i\theta_2})(1 - e^{i\theta_3})} = \frac{\sin(\theta_1/2)\sin((\theta_2 - \theta_3)/2)}{\sin((\theta_1 - \theta_2)/2)\sin(-\theta_3/2)} < 0.
\]
*(Let $S_{t}^n$ denote the corresponding discrete Cardy–Smirnov crossing-probability observable on $\Omega_{t}^n$ with marked points $(c_1^n, c_2^n, c_3^{(\ell),n})$.)*

### 3.2 Exact Match Along Local Blocks, Radial BPZ ($\kappa = 6$), and Uniform $\theta_0$-Scaling

Set the local block stopping threshold
\[
\delta_k := \frac{\theta_0}{\pi} n^{-v} \qquad (\text{with } v := s_1 / 4,\text{ where } s_1 \text{ is the absolute exponent of Theorem 4.4}).
\]
Define $t_{k+1}$ to be the first vertex stopping time $t > t_k$ at which either $|\Delta\xi| := |\xi^n(t) - \xi^n(t_k)| \ge \delta_k$ or $\Delta t := t - t_k \ge \delta_k^2$.

> **Lemma 3.1 (Deterministic localization, martingale identity, BPZ, and uniform $\theta_0$-scaling).**  
> Assume $\operatorname{Crad}_{t_k}^n \ge r := e^{-(T+2)} R/6$, $\theta_0 \in [\frac{9}{10}\theta_*, \pi]$, and $v + \gamma_{\mathrm{arc}} < 1/2$. For all sufficiently large $n \ge N(T, R, R_1)$:
> 1. *(One-step overshoot and hull containment.)* $|\Delta\xi| \le 2\delta_k$, $\Delta t \le 2\delta_k^2$, and the radial hull $\widetilde{K} := \varphi_{t_k}^n(\gamma^n[t_k, t_{k+1}]) / W_{t_k}^n$ lies deterministically inside $\overline{B(1, \theta_0/4)}$. Consequently, throughout $[t_k, t_{k+1}]$: (a) $\gamma^n$ cannot disconnect $b^n$ from $c_2^n$, (b) the centered angles $\theta(t) = (\theta_1(t), \theta_2(t), \theta_3^{(\ell)}(t))$ stay inside the box $\mathcal{N}_k^{(\ell)} := \prod_{j=1}^3 [\theta_j(t_k) - \frac{1}{16}\theta_0, \theta_j(t_k) + \frac{1}{16}\theta_0]$, and (c) the radial exploration agrees identically with the chordal exploration in $\Omega_{t_k}^n$ from $\gamma^n(t_k)$ to $c_2^n$ (with $\gamma_R \cup (I_{t_k} \cap (\gamma^n(t_k), c_2^n)_{\mathrm{ccw}})$ colored blue and its complement yellow), so by `BR` Lemma `lem:localexploration` (applied with $c_2^n \in I_{t_k}$), the discrete observable $S_{t}^n$ is an exact martingale on $[t_k, t_{k+1}]$.
> 2. *(Radial BPZ equation at $\kappa = 6$.)* With $\Theta := \sum_{j=1}^3 \partial_{\theta_j}$, $B_{\mathrm{rad}}(\mathfrak{h}) := \Theta \mathfrak{h}$, $C_{\mathrm{rad}}(\mathfrak{h}) := \frac{1}{2}\Theta^2\mathfrak{h}$, and $A_{\mathrm{rad}}(\mathfrak{h}) := \sum_{j=1}^3 \cot(\theta_j/2)\partial_{\theta_j}\mathfrak{h}$, we have $A_{\mathrm{rad}}(\mathfrak{h}) + 6 C_{\mathrm{rad}}(\mathfrak{h}) = 0$ identically (matching `BR` eq. (7.3) at $\kappa = 6$).
> 3. *(Uniform $\theta_0$-scaling.)* There exist absolute constants $0 < c_{\mathrm{nd}} \le C_{\mathrm{nd}} < \infty$ such that uniformly over all $\theta_0 \in (0, \pi]$ and all $\theta \in \mathcal{N}_k^{(\ell)}$ ($\ell = 1, 2$):
>    \[
>    |\partial^\alpha \mathfrak{h}(\theta)| \le C_{\mathrm{nd}}\, \theta_0^{-|\alpha|} \quad (1 \le |\alpha| \le 3), \qquad
>    |B_{\mathrm{rad}}(\mathfrak{h})(\theta^{(\ell)})| \le C_{\mathrm{nd}}\, \theta_0^{-1}, \qquad
>    |C_{\mathrm{rad}}(\mathfrak{h})(\theta^{(\ell)})| \le C_{\mathrm{nd}}\, \theta_0^{-2},
>    \]
>    and for the $2 \times 2$ matrix $M := \begin{pmatrix} B_{\mathrm{rad}}(\mathfrak{h})(\theta^{(1)}) & C_{\mathrm{rad}}(\mathfrak{h})(\theta^{(1)}) \\ B_{\mathrm{rad}}(\mathfrak{h})(\theta^{(2)}) & C_{\mathrm{rad}}(\mathfrak{h})(\theta^{(2)}) \end{pmatrix}$ (taking the real part of the normalized scalar coordinate $\Re(e^{-i\alpha_0}\mathfrak{h})$ with $B_0 = 1$):
>    \[
>    |\det M| \;\ge\; c_{\mathrm{nd}}\, \theta_0^{-3}.
>    \]

**Proof.**  
*(1)* By `BR` Appendix 7 (radial `lem:onestep`, `RateOfConvergence.tex` line 2371), while $\operatorname{Crad}_t^n \ge r$, a single hexagon step produces angular increment $O_r(n^{-1/2})$ and radial capacity increment $O_r(n^{-1})$. Since $v + \gamma_{\mathrm{arc}} < 1/2$, for $n \ge N(T, R, R_1)$ these are smaller than $\delta_k$ and $\delta_k^2$ respectively, giving $|\Delta\xi| \le 2\delta_k$ and $\Delta t \le 2\delta_k^2$. For any $z \in \overline{\mathbb{D}}$ with $|z - 1| \ge \theta_0/8$, as long as $|g_u(z) - 1| \ge \theta_0/16$, we have $|g_u(z) - \zeta_u| \ge \theta_0/16 - 2\delta_k \ge \theta_0/32$ (for large $n$), so the radial Loewner ODE gives $|\partial_u g_u(z)| = |g_u(z)| \frac{|g_u(z)+\zeta_u|}{|g_u(z)-\zeta_u|} \le 64/\theta_0$, hence $|g_u(z) - z| \le (64/\theta_0) \cdot 2\delta_k^2 = \frac{128}{\pi^2}\theta_0 n^{-2v} < \theta_0/16$. Thus $T(z) > \Delta t$, proving $\widetilde{K} \subset \overline{B(1, \theta_0/8)}$. Since $\min\{\theta_1, \theta_2 - \theta_1, \theta_3^{(\ell)} - \theta_2, 2\pi - \theta_3^{(\ell)}\} \ge \theta_0/4$, every marked point satisfies $|e^{i\theta_j} - 1| \ge 2\sin(\theta_0/8) \ge \frac{1}{2\pi}\theta_0 > \frac{1}{8}\theta_0$ (for $\theta_0 \le \pi$), so the hull cannot swallow $c_1^n, c_2^n$, or $c_3^{(\ell),n}$ (or disconnect $b^n$ from $c_2^n$). For the angle drift, $\dot{\theta}_j = +\cot(\theta_j/2) - \dot{\xi}^n$ satisfies $|\cot(\theta_j/2)| \le C\theta_0^{-1}$, so $|\theta_j(t) - \theta_j(t_k)| \le C\theta_0^{-1}(2\delta_k^2) + 2\delta_k \le \frac{3}{\pi}\theta_0 n^{-v} \le \frac{1}{16}\theta_0$ for large $n$ (independently confirming that $c_1^n, c_2^n, c_3^{(\ell),n}$ remain strictly ordered and unswallowed throughout $[t_k, t_{k+1}]$). Finally, since $c_2^n \in I_{t_k}$ is never disconnected from $b^n$ during $[t_k, t_{k+1}]$, every boundary hit on $I_{t_k}$ during $[t_k, t_{k+1}]$ discards a sub-arc not containing $c_2^n$ and turns toward $c_2^n$, agreeing identically with the chordal coloring from $\gamma^n(t_k)$ to $c_2^n$; thus `BR` Lemma `lem:localexploration` yields the exact martingale property of the fresh Cardy–Smirnov observable $M_t = S_t^n$ on $[t_k, t_{k+1}]$.

*(2)* Writing $\eta_j = e^{i\theta_j}$, we have $\frac{1+\eta_j}{1-\eta_j} = i\cot(\theta_j/2)$ and $\eta_j \partial_{\eta_j} = -i\partial_{\theta_j}$, so the first-order term in `BR` eq. (7.3) for real-valued $F(\theta_1, \theta_2, \theta_3)$ is $\sum_{j=1}^3 \cot(\theta_j/2)\partial_{\theta_j} F$, and at $\kappa = 6$ the equation reads $A_{\mathrm{rad}}(F) + 3\Theta^2 F = 0$. Since $u$ is a real Möbius cross-ratio of $(1, e^{i\theta_1}, e^{i\theta_2}, e^{i\theta_3})$ and $G$ solves the hypergeometric ODE $u(1-u)G'' + \frac{2}{3}(1-2u)G' = 0$, the radial BPZ equation follows directly from `BR` eq. (7.3) (and from Möbius equivalence to the chordal BPZ equation via the Cayley map $z \mapsto i\frac{1-z}{1+z}$, which preserves $\kappa = 6$ Brownian-motion covariance of the tip!). It is also verified directly to machine precision ($\le 10^{-15}$) in [verify_radial_sle.py](file://verify_radial_sle.py).

*(3)* On $\mathcal{N}_k^{(\ell)}$, we have $\sin(\theta_1/2) \asymp 1$, $|\sin((\theta_1 - \theta_2)/2)| \asymp 1$, $|\sin((\theta_2 - \theta_3)/2)| \asymp \theta_0$, and $|\sin(-\theta_3/2)| \asymp \theta_0$ uniformly in $\theta_0 \in (0, \pi]$. Hence $-u(\theta) \asymp 1$ uniformly, $G'(u)$ and its derivatives are $O(1)$, and $|\partial^\alpha u| \le C_\alpha \theta_0^{-|\alpha|}$, yielding the derivative bounds by the chain rule. For the determinant lower bound, shifting all $\theta_j \mapsto \theta_j + s$ is equivalent (by Möbius invariance of $u$) to shifting the basepoint $1 = e^{i\cdot 0} \mapsto e^{-is}$; setting $s = \sigma\theta_0$ and letting $\theta_0 \downarrow 0$ gives the exact scaling limit
\[
u(\sigma\theta_0) \longrightarrow \frac{c_\ell - 1}{c_\ell - \sigma}, \qquad
\theta_0 \frac{C_{\mathrm{rad}}(\mathfrak{h})}{B_{\mathrm{rad}}(\mathfrak{h})} \longrightarrow \frac{1 + c_\ell}{3 c_\ell} = \begin{cases} 1 & (c_1 = 1/2), \\ 5/3 & (c_2 = 1/4), \end{cases}
\]
and $\theta_0^3 \det M \to \frac{4}{3} 3^{1/3} \approx 1.922999$ (verified symbolically in [verify_radial_sle.py](file://verify_radial_sle.py)). By continuity, there exists $\epsilon_0 > 0$ such that $\theta_0^3 |\det M| \ge 1$ for all $\theta_0 \in (0, \epsilon_0]$ and all perturbations in $\mathcal{N}_k^{(\ell)}$ (note that at $\theta_0 = 0$ the rescaled ratios $(1, 5/3)$ are separated by $2/3$ and $\theta_0 |B_{\mathrm{rad}}| \to 2^{1/3} \approx 1.259921$). On the compact intervals $[\epsilon_0, \pi/2]$ (with $\theta_1 = \pi$) and $[\pi/2, \pi]$ (with $\theta_1 = \pi/2$), a 200-point log-spaced sweep over the full perturbation box $\mathcal{N}_k^{(\ell)}$ (in `verify_radial_sle.py`) confirms $\theta_0^3 |\det M| \ge 0.85$ (small regime, $\ge 1.73$ at center) and $\ge 1.69$ (large regime, $\ge 3.27$ at center), and $\theta_0 |B_{\mathrm{rad}}| \ge 1.01$ throughout; hence $c_{\mathrm{nd}} = 1/2$ suffices for all $\theta_0 \in (0, \pi]$. $\square$

---

## 4. Uniform Rough-Quad RSW, Sub-Lemma A, and $\theta_0$-Uniform BCL Estimate

To apply the Binder–Chayes–Lei (`arXiv:1210.1917`, `BCL`) seven-link chain on $D^n = \Omega_{t_k}^n$ uniformly for all $\theta_0 \ge n^{-\gamma_{\mathrm{arc}}}$, we must replace the naive macroscopic RSW lower bound $c_0^{C(R_1/\eta_R)^2}$ of `BR` Lemma `lem:macroRSW` (which decays as $\exp(-cn^{4\gamma_{\mathrm{arc}}})$!) by a **polynomial** bound $c(\Delta, R_1)\theta_0^{C_0}$. We prove this cleanly in three completely self-contained steps.

### 4.1 Uniform Rough-Quad Cardy/RSW Lower Bound

> **Lemma 4.1 (Uniform KS boundary continuity for Smirnov observables).**  
> There exist absolute constants $K, \epsilon_{\mathrm{KS}} > 0$ such that the following holds for **every** finite simply connected hexagonal domain $U \subset \mathbb{C}$ (of arbitrary hexagon diameter $h > 0$ and arbitrary Euclidean diameter), equipped with three counterclockwise boundary arcs $\mathcal{A}, \mathcal{B}, \mathcal{C}$ meeting at $a = \mathcal{C}\cap\mathcal{A}$, $b = \mathcal{A}\cap\mathcal{B}$, $c = \mathcal{B}\cap\mathcal{C}$. Write $u_U(z) := \mathbb{P}(\exists\text{ blue path }\mathcal{A}\leftrightarrow\mathcal{B}\text{ separating }z\text{ from }\mathcal{C})$ and symmetrically $v_U, w_U$ (with $v_U$ for $\mathcal{B}\leftrightarrow\mathcal{C}$ sep. from $\mathcal{A}$, $w_U$ for $\mathcal{C}\leftrightarrow\mathcal{A}$ sep. from $\mathcal{B}$). Let $\psi : R = (0, L)\times(0, 1) \to U$ be a conformal map sending $\mathcal{C}$ to $C = (0, L)\times\{1\}$. Then for any $\zeta \in C$ and any $z = \psi(\zeta_z) \in U$ with $r := |\zeta_z - \zeta| < \rho_0 := \min\{\operatorname{dist}(\zeta, \psi^{-1}(\mathcal{A}\cup\mathcal{B})), 1\}$,
> \[
> 0 \le u_U(z) \le K\left(\frac{r}{\rho_0}\right)^{\epsilon_{\mathrm{KS}}/\pi} \qquad\text{and}\qquad
> 1 - 2K\left(\frac{r}{\rho_0}\right)^{\epsilon_{\mathrm{KS}}/\pi} \le v_U(z) + w_U(z) \le 1.
> \]

**Proof.** By Kemppainen–Smirnov (`arXiv:1212.6215`, Prop. 2.6 and §4.2 lines 1180–1215), critical site percolation on any admissible hexagonal domain satisfies the conformal power-law unforced-crossing bound with universal constants $K, \epsilon_{\mathrm{KS}} > 0$: for any avoidable quadrilateral $Q$, $\mathbb{P}(\eta \text{ crosses } Q) \le K e^{-\epsilon_{\mathrm{KS}} m(Q)}$. Take $Q := \psi(R \cap \{w : r < |w - \zeta| < \rho_0\})$, which has two opposite sides on $\mathcal{C} \subset \partial U$ and modulus $m(Q) = \frac{1}{\pi}\log(\rho_0 / r)$.

1. Color $\mathcal{C}$ yellow and $\mathcal{A}\cup\mathcal{B}$ blue, and let $\eta$ be the percolation interface in $U$ from $c$ to $a$. Both endpoints lie outside $\psi(B(\zeta, \rho_0))$, so $Q$ is avoidable for $\eta$. Let $s_z \subset R \cap B(\zeta, r)$ be the straight segment from $\zeta_z$ to $\zeta$. If the event defining $u_U(z)$ occurs, a blue path $\beta$ joins $\mathcal{A}$ to $\mathcal{B}$ and separates $z$ from $\mathcal{C}$, so $\beta$ intersects $\psi(s_z)$. Since $\beta$ lies in the blue cluster of $\mathcal{A}\cup\mathcal{B}$ and $\zeta \in \mathcal{C}$ lies on the yellow boundary, $\eta$ must intersect $\psi(s_z)$, hence enters $\psi(R \cap B(\zeta, r))$ and crosses $Q$. Thus $u_U(z) \le K(r/\rho_0)^{\epsilon_{\mathrm{KS}}/\pi}$.
2. Split $\mathcal{C}$ at $\zeta$ into $\mathcal{C}_1 = (c, \zeta)_{\mathrm{ccw}}$ and $\mathcal{C}_2 = (\zeta, a)_{\mathrm{ccw}}$. Since the four boundary sets $\mathcal{C}_1, \mathcal{C}_2, \mathcal{A}, \mathcal{B}$ appear in cyclic counterclockwise order, by the Jordan curve theorem a blue path $\mathcal{B} \leftrightarrow \mathcal{C}_2$ and a yellow path $\mathcal{A} \leftrightarrow \mathcal{C}_1$ cannot coexist; thus the events for $v_U^B(z)$ and $w_U^Y(z)$ are disjoint, giving $v_U(z) + w_U(z) = v_U^B(z) + w_U^Y(z) \le 1$ (using color symmetry $w_U^Y = w_U$). On the other hand, by exact planar duality on the quad $(U; \mathcal{B}, \mathcal{C}_2, \mathcal{C}_1, \mathcal{A})$, either $E_1 := \{\mathcal{B} \xleftrightarrow{\text{blue}} \mathcal{C}_2\}$ or $E_2 := \{\mathcal{A} \xleftrightarrow{\text{yellow}} \mathcal{C}_1\}$ occurs. If $E_1$ occurs but $v_U^B(z)$ fails, the blue path $\mathcal{B} \leftrightarrow \mathcal{C}_2$ must intersect $\psi(s_z)$, forcing the same interface $\eta$ (from $c$ to $a$, $\mathcal{C}$ yellow, $\mathcal{A}\cup\mathcal{B}$ blue) to cross $Q$ (prob. $\le K(r/\rho_0)^{\epsilon_{\mathrm{KS}}/\pi}$). Symmetrically, if $E_2$ occurs but $w_U^Y(z)$ fails, the color-flipped interface $\eta'$ ($\mathcal{C}$ blue, $\mathcal{A}\cup\mathcal{B}$ yellow) must cross $Q$ (prob. $\le K(r/\rho_0)^{\epsilon_{\mathrm{KS}}/\pi}$). Hence $v_U(z) + w_U(z) \ge 1 - 2K(r/\rho_0)^{\epsilon_{\mathrm{KS}}/\pi}$. $\square$

> **Lemma 4.2 (Uniform rough-quad crossing lower bound).**  
> For every $M_0 > 0$, there exists a constant $c_0(M_0) > 0$ such that for **every** finite simply connected hexagonal domain $U \subset \mathbb{C}$ (of arbitrary hexagon diameter $h > 0$ and arbitrary Euclidean diameter) and any four counterclockwise boundary arcs $A, C, B, D \subset \partial U$ with continuum extremal length $L := \mathrm{EL}_{\mathrm{cont}}(U; A, B) \le M_0$,
> \[
> \mathbb{P}_{\mathrm{perc}, h}\big(A \xleftrightarrow{\text{blue}} B \text{ in } U\big) \;\ge\; c_0(M_0).
> \]

**Proof.** First assume $L \le \Lambda_0 := \min\!\left\{\frac{\epsilon_{\mathrm{KS}}}{2\log(2K)},\, 1\right\}$ (with $K, \epsilon_{\mathrm{KS}}$ from Lemma 4.1). Let $\psi : (0, L)\times(0, 1) \to U$ be conformal sending left/top/right/bottom to $A, C, B, D$. Color $C$ yellow and $A\cup D\cup B$ blue, and run the exploration $\eta$ from $\psi(0, 1)$ to $\psi(L, 1)$. A yellow crossing $C \leftrightarrow D$ forces $\eta$ to hit $D$, hence to cross the avoidable quadrilateral $Q' := \psi((0, L)\times(1/4, 3/4))$, which has modulus $m(Q') = \frac{1/2}{L} \ge \frac{1}{2\Lambda_0}$. By `KS`, $\mathbb{P}(C \xleftrightarrow{\text{yellow}} D) \le K e^{-\epsilon_{\mathrm{KS}}/(2\Lambda_0)} \le 1/2$, so by planar duality $\mathbb{P}(A \xleftrightarrow{\text{blue}} B) \ge 1/2$.

Now suppose for contradiction that there exists a sequence $(U_m; A_m, C_m, B_m, D_m)$ of finite simply connected hexagonal domains with hexagon diameters $h_m > 0$ and $L_m := \mathrm{EL}_{\mathrm{cont}}(U_m; A_m, B_m) \in [\Lambda_0, M_0]$ such that $\mathbb{P}_{\mathrm{perc}, h_m}(A_m \xleftrightarrow{\text{blue}} B_m \text{ in } U_m) \to 0$. Passing to a subsequence, $L_m \to L \in [\Lambda_0, M_0]$. Let $\psi_m : R_m := (0, L_m)\times(0, 1) \to U_m$ be the conformal map, set $\delta := \min\{\Lambda_0/4, 1/8\}$, $K_m := [\delta, L_m - \delta]\times[\delta, 1-\delta]$, and define
\[
R_m^{\mathrm{int}} := \max_{z \in K_m} \operatorname{dist}(\psi_m(z), \partial U_m).
\]
After passing to a subsequence, there are two cases:

- **Case 1: $R_m^{\mathrm{int}} / h_m \le C_* < \infty$ along the subsequence.** Fix $q_m := \psi_m(L_m/2, 1/2)$. By Koebe's $1/4$ theorem applied on disks of radius $\delta/2$ covering $K_m$, $\operatorname{diam}(\psi_m(K_m)) \le C_1(\delta, M_0) C_* h_m =: \rho_m$. Let $\Lambda_1(M_0) := \sup_{L' \in [\Lambda_0, M_0]} \mathrm{EL}_{\mathrm{cont}}(R'; \{0\}\times[0,1], [\delta, L'-\delta]\times[\delta, 1-\delta]) < \infty$, and set $M_* := 2 e^{2\pi \Lambda_1(M_0)}$. There must exist a curve $\gamma_{A,m} \subset U_m \cap B(q_m, M_* \rho_m)$ joining $A_m$ to $\psi_m(K_m)$ (otherwise every curve in $U_m$ from $A_m$ to $\psi_m(K_m)$ crosses the annulus $A(q_m, \rho_m, M_* \rho_m)$, forcing $\Lambda_1(M_0) \ge \frac{1}{2\pi}\log M_* > \Lambda_1(M_0)$, a contradiction). Similarly there exists $\gamma_{B,m} \subset U_m \cap B(q_m, M_* \rho_m)$ joining $B_m$ to $\psi_m(K_m)$. Then the union of all hexagons of $U_m$ meeting $\gamma_{A,m} \cup \psi_m(K_m) \cup \gamma_{B,m}$ is a connected set inside $U_m$ joining $A_m$ to $B_m$, and all these hexagons lie in $B(q_m, (M_* C_1 C_* + 1) h_m)$. By area comparison, there are at most $C_2(C_*, M_0)$ such hexagons, so coloring them all blue yields $\mathbb{P}_{\mathrm{perc}, h_m}(A_m \xleftrightarrow{\text{blue}} B_m \text{ in } U_m) \ge 2^{-C_2(C_*, M_0)} > 0$, a contradiction.

- **Case 2: $R_m^{\mathrm{int}} / h_m \to \infty$.** Pick $z_m \in K_m$ achieving $R_m^{\mathrm{int}}$, translate and rescale by $(R_m^{\mathrm{int}})^{-1}$ to obtain domains $\widetilde{U}_m$ with hexagon diameter $\tilde{h}_m := h_m / R_m^{\mathrm{int}} \to 0$, conformal maps $\tilde{\psi}_m : R_m \to \widetilde{U}_m$ with $\tilde{\psi}_m(z_m) = 0$ and $\operatorname{dist}(0, \partial\widetilde{U}_m) = 1$, and marked arcs $\widetilde{A}_m, \widetilde{C}_m, \widetilde{B}_m, \widetilde{D}_m$. On $\widetilde{U}_m$, form the three-arc partition $\mathcal{A}_1 := \widetilde{A}_m$, $\mathcal{B}_1 := \widetilde{D}_m \cup \widetilde{B}_m$, $\mathcal{C}_1 := \widetilde{C}_m$ (corners $a = (0,1)$, $b = (0,0)$, $c = (L_m, 1)$ in $R_m$, with fourth point $d = (L_m, 0) \in \mathcal{B}_1$), and consider Smirnov's triple $(u_m, v_m, w_m)$ pulled back via $\tilde{\psi}_m$ to $R_m$: $(\tilde{u}_m, \tilde{v}_m, \tilde{w}_m) := (u_m, v_m, w_m) \circ \tilde{\psi}_m$.
  - *Compactness via Montel and local Smirnov limit:* By Koebe's $1/4$ theorem on $B(z_m, \delta/2)$ and on $\tilde{\psi}_m^{-1}(B(0, 1))$, we have $1/2 \le |\tilde{\psi}_m'(z_m)| \le 8/\delta$ uniformly in $m$. By Koebe's distortion theorem along chains of disks covering any compact $K' \subset R := (0, L)\times(0, 1)$, we obtain uniform bounds $c(K') \le |\tilde{\psi}_m'(z)| \le C(K')$, $|\tilde{\psi}_m(z)| \le C'(K')$, and $\operatorname{dist}(\tilde{\psi}_m(K'), \partial\widetilde{U}_m) \ge c_1(K') > 0$ for all large $m$. By Montel's and Hurwitz's theorems, passing to a subsequence, $\tilde{\psi}_m \to \tilde{\psi}$ locally uniformly on $R$, where $\tilde{\psi} : R \to \widetilde{U} := \tilde{\psi}(R)$ is conformal (univalent). Since $\tilde{h}_m \to 0$ and every compact $V \subset \widetilde{U}$ satisfies $\operatorname{dist}(V, \partial\widetilde{U}_m) \ge c_V > 0$ for all large $m$, standard RSW gives uniform interior Hölder equicontinuity of $(u_m, v_m, w_m)$ on $V$, and Smirnov's purely local discrete Cauchy–Riemann identities (`Smirnov 2001`; `Beffara 2007`; `arXiv:1004.4676` §3) require no upper bound on $\operatorname{diam}(\widetilde{U}_m)$. Passing to a further subsequence, $(u_m, v_m, w_m) \to (u, v, w)$ locally uniformly on $\widetilde{U}$, where $F_{\widetilde{U}} := u + \tau v + \tau^2 w$ is holomorphic on $\widetilde{U}$ and $u + v + w \equiv \mathrm{const}$ (indeed, $\partial_1 u = \partial_\tau v = \partial_{\tau^2} w$ and cyclic shifts imply $\nabla(u + v + w) \equiv 0$). Pulling back by $\tilde{\psi}$, $(\tilde{u}_m, \tilde{v}_m, \tilde{w}_m) \to (\tilde{u}, \tilde{v}, \tilde{w}) := (u, v, w) \circ \tilde{\psi}$ locally uniformly on $R$, so $F := F_{\widetilde{U}} \circ \tilde{\psi} = \tilde{u} + \tau\tilde{v} + \tau^2\tilde{w}$ is holomorphic on $R$ with $\tilde{u} + \tilde{v} + \tilde{w} \equiv \mathrm{const}$.
  - *Boundary and corner continuity:* By **Lemma 4.1** (whose constants $K, \epsilon_{\mathrm{KS}}$ are completely independent of $m, \tilde{h}_m$, and $\operatorname{diam}(\widetilde{U}_m)$!), $\tilde{u}, \tilde{v}, \tilde{w}$ extend continuously to the open edges of $\partial R$ with $\tilde{u} = 0$ on $C$, $\tilde{v} = 0$ on $A$, $\tilde{w} = 0$ on $B \cup D$ (including the point $d = (L, 0)$ strictly inside $\mathcal{B}_1$), and $\tilde{u} + \tilde{v} + \tilde{w} = 1$ on $C$ (hence identically on $R$!). Near the corner $a = (0, 1)$, where $\rho_0 \to 0$ in Lemma 4.1, set $\rho_a := \min\{\Lambda_0/2, 1/2\}$ and let $z = \tilde{\psi}_m(\zeta_z)$ with $r := |\zeta_z - a| < \rho_a$. Coloring $\mathcal{B}_1$ blue and $\mathcal{A}_1 \cup \mathcal{C}_1$ yellow, the exploration $\eta_{bc}$ from $b$ to $c$ avoids $Q_a := \tilde{\psi}_m(R_m \cap \{r < |\zeta - a| < \rho_a\})$ (modulus $\frac{2}{\pi}\log(\rho_a/r)$). On the event defining $u_m(z)$, a blue path joins $\mathcal{B}_1$ to the segment from $\zeta_z$ to $C$ inside $B(a, r)$ while $a \in \mathcal{A}_1 \cup \mathcal{C}_1$ is yellow, forcing $\eta_{bc}$ to cross $Q_a$; thus $u_m(z) \le K(r/\rho_a)^{2\epsilon_{\mathrm{KS}}/\pi}$. Running the color-flipped interface $\eta_{bc}$ ($\mathcal{B}_1$ yellow, $\mathcal{A}_1 \cup \mathcal{C}_1$ blue) symmetrically gives $v_m(z) \le K(r/\rho_a)^{2\epsilon_{\mathrm{KS}}/\pi}$. Passing to $m \to \infty$ and $r \to 0$ gives $\tilde{u}(a) = \tilde{v}(a) = 0$ and hence $\tilde{w}(a) = 1 - \tilde{u}(a) - \tilde{v}(a) = 1$, i.e. $F(a) = \tau^2$. The identical argument at $b = (0, 0)$ (using $\eta_{ca}$) and $c = (L, 1)$ (using $\eta_{ab}$) gives $F(b) = 1$ and $F(c) = \tau$. Thus $F$ maps the counterclockwise boundary $b \to d \to c \to a \to b$ of $R$ into the sides $[1, \tau] \to [\tau, \tau^2] \to [\tau^2, 1]$ of $\partial T$ with winding number $+1$ about every point of $\operatorname{int}(T)$ and $0$ outside $\overline{T}$. By the argument principle, $F : R \to \operatorname{int}(T)$ is the unique conformal map $H_{(R; (0,0), (L,1), (0,1))}$. In particular, $\tilde{u}(L, 0) = F_{\mathrm{Cardy}}(R; A, D, B, C) \ge c_{\mathrm{Cardy}}(M_0) > 0$, uniformly in $L \in [\Lambda_0, M_0]$.
  - *Extracting $A_m \leftrightarrow B_m$:* Fix $r_0 = r_0(L) \in (0, \Lambda_0/4)$ small enough that $\tilde{u}(L - r_0, r_0) \ge \frac{1}{2} c_{\mathrm{Cardy}}(M_0)$ and $K(2 r_0 / \rho_L)^{2\epsilon_{\mathrm{KS}}/\pi} \le \frac{1}{4} c_{\mathrm{Cardy}}(M_0)$, where $\rho_L := \min\{L/2, 1/2\}$. On the event defining $u_m(\tilde{\psi}_m(L_m - r_0, r_0))$, there is a blue path $\beta$ in $\widetilde{U}_m$ from $\widetilde{A}_m$ to $\widetilde{D}_m \cup \widetilde{B}_m$ separating $\tilde{\psi}_m(L_m - r_0, r_0)$ from $\widetilde{C}_m$. Either $\beta$ hits $\widetilde{B}_m$ (giving $\widetilde{A}_m \xleftrightarrow{\text{blue}} \widetilde{B}_m$), or $\beta$ ends on $\widetilde{D}_m$ without hitting $\widetilde{B}_m$, in which case $\tilde{\psi}_m^{-1}(\beta)$ passes above $(L_m - r_0, r_0)$ and terminates on $[0, L_m]\times\{0\}$, so it must cross the horizontal segment $[L_m - r_0, L_m] \times \{r_0\} \subset B((L_m, 0), 2r_0)$ (since $\sqrt{2} r_0 < 2 r_0$). Running the interface $\eta$ in $\widetilde{U}_m$ from $\tilde{\psi}_m(0, 1)$ to $\tilde{\psi}_m(0, 0)$ (with $\widetilde{A}_m$ blue and $\widetilde{D}_m\cup\widetilde{B}_m\cup\widetilde{C}_m$ yellow), the second alternative forces $\eta$ to enter $\tilde{\psi}_m(B((L_m, 0), 2r_0))$ and hence cross the avoidable quarter-annulus quadrilateral $\tilde{\psi}_m(R_m \cap \{2r_0 < |w - (L_m, 0)| < \min\{L_m/2, 1/2\}\})$ (modulus $\frac{2}{\pi}\log(\min\{L_m/2, 1/2\}/(2r_0))$), whose probability is at most $K(2 r_0 / \min\{L_m/2, 1/2\})^{2\epsilon_{\mathrm{KS}}/\pi} \to K(2 r_0 / \rho_L)^{2\epsilon_{\mathrm{KS}}/\pi} \le \frac{1}{4} c_{\mathrm{Cardy}}(M_0)$. Therefore
    \[
    \liminf_{m\to\infty} \mathbb{P}_{\mathrm{perc}, \tilde{h}_m}(\widetilde{A}_m \xleftrightarrow{\text{blue}} \widetilde{B}_m \text{ in } \widetilde{U}_m) \;\ge\; \tilde{u}(L - r_0, r_0) - \frac{1}{4} c_{\mathrm{Cardy}}(M_0) \;\ge\; \frac{1}{4} c_{\mathrm{Cardy}}(M_0) > 0,
    \]
    contradicting $\mathbb{P} \to 0$. $\square$

### 4.2 Sub-Lemma A: Polynomial RSW Connections from Harmonic Measure

> **Proposition 4.3 (Sub-lemma A: single and double connections).**  
> There exists an absolute constant $C_0 > 0$ such that for every $\Delta > 0$ and $R_1 > \Delta$, there exist $c_{\mathrm{A}}(\Delta, R_1) > 0$ and $h_{\mathrm{A}}(\Delta, R_1) > 0$ with the following property. Let $D \subset \mathbb{C}$ be a finite simply connected union of hexagons of diameter $h \le h_{\mathrm{A}}(\Delta, R_1)$ with $D_\Delta := B(w_0, \Delta) \subset D$ and $\operatorname{diam}(D) \le R_1$, and let $\theta \in [h^{1/8}, 1/2]$.
> 1. *(Single connection.)* If $\alpha \subset \partial D$ is a boundary arc with $\omega_{\mathrm{cont}}(w_0, \alpha, D) \ge \theta$, then
>    \[
>    \mathbb{P}_{\mathrm{perc}, h}\!\big(D_\Delta \xleftrightarrow{\text{blue}} \alpha \text{ in } D\big) \;\ge\; c_{\mathrm{A}}(\Delta, R_1)\, \theta^{C_0}.
>    \]
> 2. *(Disjoint double connection.)* If $\alpha_1, \alpha_2 \subset \partial D$ are disjoint boundary arcs such that $\alpha_1, \alpha_2$ and both components of $\partial D \setminus (\alpha_1 \cup \alpha_2)$ have continuum harmonic measure at least $\theta$ from $w_0$, then
>    \[
>    \mathbb{P}_{\mathrm{perc}, h}\!\big(D_\Delta \xleftrightarrow{\text{blue}} \alpha_1 \text{ and } D_\Delta \xleftrightarrow{\text{yellow}} \alpha_2 \text{ in } D\big) \;\ge\; c_{\mathrm{A}}(\Delta, R_1)\, \theta^{C_0}.
>    \]

**Proof.** Let $\varphi : \mathbb{D} \to D$ be the conformal map with $\varphi(0) = w_0$. By Koebe's $1/4$ theorem applied to $\varphi^{-1}$ on $B(w_0, \Delta)$ and Schwarz's lemma ($|\varphi'(0)| \le R_1$), $\varphi^{-1}(D_\Delta) \supset B(0, \delta_0)$ with $\delta_0 := \Delta/(4 R_1)$.

*Hexagon diameter bound in $\mathbb{D}$:* We first verify that every closed hexagon $H \subset D$ of diameter $h \le \Delta/16$ satisfies
\begin{equation}\label{eq:hex-diam-D}
\operatorname{diam}_{\mathbb{D}}\big(\varphi^{-1}(H)\big) \;\le\; C_H(\Delta, R_1)\, h^{1/4}.
\end{equation}
Let $z_H$ be the center of $H$ and $d := \operatorname{dist}(z_H, \partial D)$.
- If $d > \sqrt{h\Delta}$, then $H \subset B(z_H, h) \subset B(z_H, d/2) \subset D$. By Schwarz's lemma on $B(z_H, d) \to \mathbb{D}$, $|(\varphi^{-1})'(z_H)| \le 1/d$, and by Koebe's distortion theorem on $B(z_H, d)$, $|(\varphi^{-1})'(w)| \le \frac{1 + 1/2}{(1 - 1/2)^3} \frac{1}{d} = \frac{12}{d} \le \frac{12}{\sqrt{h\Delta}}$ for all $w \in H$, so $\operatorname{diam}_{\mathbb{D}}(\varphi^{-1}(H)) \le 12(h/\Delta)^{1/2}$.
- If $d \le \sqrt{h\Delta}$, connect $z_H$ to a closest point of $\partial D$ by a straight segment $\tau$ of length $d$. Since $h \le \Delta/16$, we have $d \le \Delta/4$ (so $|z_H - w_0| \ge \frac{3}{4}\Delta$) and $2\sqrt{h\Delta} \le \Delta/2$, so $E := H \cup \tau \subset B(z_H, 2\sqrt{h\Delta})$ is a continuum in $\overline{D}$ hitting $\partial D$ and avoiding $B(w_0, \Delta/4)$. Since $\partial D$ connects $\partial B(z_H, d)$ to $\infty$, Beurling's projection theorem in $D$ gives $\omega_{\mathrm{cont}}(w_0, E, D) \le C(2\sqrt{h\Delta}/(\Delta/4))^{1/2} = C\sqrt{8}\,(h/\Delta)^{1/4}$. On the other hand, $\varphi^{-1}(E) \subset \overline{\mathbb{D}} \setminus B(0, \delta_0/2)$ is a continuum meeting $\partial\mathbb{D}$, so Beurling's projection theorem in $\mathbb{D}$ (projecting radially or circularly onto $[1 - \rho/4, 1]$ or an arc of length $\rho/2$) yields $\omega_{\mathrm{cont}}(0, \varphi^{-1}(E), \mathbb{D}) \ge c(\delta_0)\operatorname{diam}_{\mathbb{D}}(\varphi^{-1}(E))$. Conformal invariance gives \eqref{eq:hex-diam-D}.

*Proof of (1):* The arc $J := \varphi^{-1}(\alpha) \subset \partial\mathbb{D}$ has length $\ge 2\pi\theta$; let $e^{i\phi_0}$ be its midpoint, so $J \supset \{e^{i\phi} : |\phi - \phi_0| \le \pi\theta\}$. Choose $K \in \mathbb{N}$ such that $2^{-K} \in [\theta/4, \theta/2]$ (so $K \le \log_2(4/\theta)$), and define the end sector
\[
R_{\mathrm{end}} := \big\{r e^{i\phi} : 1 - 2\cdot 2^{-K} \le r \le 1,\; |\phi - \phi_0| \le \tfrac{1}{2}\pi\theta\big\}
\]
and the interior barrier arc $\Gamma_0 := \big\{(1 - \frac{3}{2}\cdot 2^{-K}) e^{i\phi} : |\phi - \phi_0| \le \frac{3}{4}\pi\theta\big\}$. Note that $1 - 2^{-K}\cdot\frac{3}{2} \in [1 - \frac{3}{4}\theta, 1 - \frac{3}{8}\theta]$ and every point $z$ on the radial segment $\sigma := \{r e^{i\phi_0} : \delta_0 \le r \le 1 - \frac{3}{2}\cdot 2^{-K}\}$ or on $\Gamma_0$ satisfies $1 - |z| \ge \frac{3}{8}\theta$.

Cover $\sigma \cup \Gamma_0$ by a chain of $N = O(\log(1/\theta)) + O_{\Delta, R_1}(1)$ points $\zeta_j \in \sigma \cup \Gamma_0$ such that $|\zeta_{j+1} - \zeta_j| \le \frac{1}{32} s_j$ (where $s_j := 1 - |\zeta_j| \ge \frac{3}{8}\theta$), starting at $\zeta_0 = \delta_0 e^{i\phi_0} \in \overline{B(0, \delta_0)}$ and covering all of $\Gamma_0$ with $O(1)$ points (the hyperbolic length of $\Gamma_0$ is $\le \frac{3\pi\theta/2}{2^{-K}\cdot 3/2} \le 4\pi$). By Koebe's $1/4$ and distortion theorems on $B(\zeta_j, s_j/2) \subset \mathbb{D}$:
- setting $\rho_j := \frac{1}{32} s_j |\varphi'(\zeta_j)|$, we have $B(\varphi(\zeta_j), \rho_j) \subset \varphi(B(\zeta_j, s_j/8)) \subset D$;
- $\rho_j \ge \frac{1}{32} s_j \cdot \frac{s_j}{8} |\varphi'(0)| \ge \frac{\Delta}{256} (\frac{3}{8}\theta)^2 \ge c\Delta h^{1/4} \gg h$ (for $h \le h_{\mathrm{A}}(\Delta, R_1)$, since $\theta \ge h^{1/8}$!);
- consecutive balls $\varphi(B(\zeta_j, s_j/8))$ overlap uniformly (and for $\zeta_j \in \Gamma_0$, $s_j / 8 = \frac{3}{16}\cdot 2^{-K} < \frac{1}{4}\cdot 2^{-K}$), so standard Euclidean RSW on a chain of $N$ annuli $A(\varphi(\zeta_j), \frac{1}{4}\rho_j, \frac{1}{2}\rho_j) \subset D$ and $N$ connecting bounded-aspect-ratio rectangles inside $\varphi(B(\zeta_j, s_j/8) \cup B(\zeta_{j+1}, s_{j+1}/8)) \subset D$ produces (with probability $\ge c_{\mathrm{RSW}}^{2N} \ge c_1(\Delta, R_1)\theta^{C_0}$) a connected blue cluster $\mathcal{C}_{\mathrm{int}} \subset D$ that:
  - intersects $D_\Delta = B(w_0, \Delta)$, and
  - contains a continuous blue curve $\Gamma_B \subset \varphi\big(\{1 - \frac{7}{4}\cdot 2^{-K} \le r \le 1 - \frac{5}{4}\cdot 2^{-K},\; |\phi - \phi_0| \le \frac{3}{4}\pi\theta\}\big)$ spanning from $\phi = \phi_0 - \frac{3}{4}\pi\theta$ to $\phi = \phi_0 + \frac{3}{4}\pi\theta$ (Event $E_{\mathrm{int}}$).

Next, define $Q_{\mathrm{end}}^{+(h)}$ to be the union of all closed hexagons $H \subset D$ intersecting $\varphi(R_{\mathrm{end}})$, together with all bounded complementary components (since $D$ is simply connected, these remain inside $D$). Set $A_{\mathrm{end}}^{(h)} := \bigcup\{H \subset D : H \cap \varphi(\{r = 1 - 2\cdot 2^{-K},\; |\phi - \phi_0| \le \frac{1}{2}\pi\theta\}) \ne \emptyset\}$ and $B_{\mathrm{end}}^{(h)} := \partial Q_{\mathrm{end}}^{+(h)} \cap \alpha$. By \eqref{eq:hex-diam-D}, for $h \le h_{\mathrm{A}}(\Delta, R_1)$ we have $C_H(\Delta, R_1) h^{1/4} < \frac{1}{100}\theta$ (since $\theta \ge h^{1/8}$!), so:
- $\varphi^{-1}(Q_{\mathrm{end}}^{+(h)}) \subset \{r e^{i\phi} : 1 - \frac{21}{10}\cdot 2^{-K} \le r \le 1,\; |\phi - \phi_0| \le \frac{55}{100}\pi\theta\}$;
- $\varphi^{-1}(A_{\mathrm{end}}^{(h)}) \subset \{r \le 1 - \frac{19}{10}\cdot 2^{-K},\; |\phi - \phi_0| \le \frac{55}{100}\pi\theta\}$;
- every point of $\partial Q_{\mathrm{end}}^{+(h)} \cap \partial D$ lies inside $\varphi(\{r = 1, |\phi - \phi_0| \le \pi\theta\}) \subset \alpha$.

Let $E_{\mathrm{end}}$ be the event that $Q_{\mathrm{end}}^{+(h)}$ contains a blue crossing from $A_{\mathrm{end}}^{(h)}$ to $B_{\mathrm{end}}^{(h)}$. By Rayleigh monotonicity (since $Q_{\mathrm{end}}^{+(h)} \supset \varphi(R_{\mathrm{end}})$),
\[
\mathrm{EL}_{\mathrm{cont}}\!\big(Q_{\mathrm{end}}^{+(h)};\; A_{\mathrm{end}}^{(h)},\; B_{\mathrm{end}}^{(h)}\big) \;\le\; \mathrm{EL}_{\mathrm{cont}}\!\big(R_{\mathrm{end}};\; \{r = 1 - 2\cdot 2^{-K}\},\; \{r = 1\}\big) \;=\; \frac{-\log(1 - 2\cdot 2^{-K})}{\pi\theta} \;\le\; \frac{4\cdot 2^{-K}}{\pi\theta} \;\le\; \frac{2}{\pi} < 1,
\]
using $-\log(1 - x) \le 2x$ for $x \in [0, 1/2]$ (since $2\cdot 2^{-K} \le \theta \le 1/2$).
Hence **Lemma 4.2** yields $\mathbb{P}(E_{\mathrm{end}}) \ge c_0(1) > 0$. By the Jordan curve theorem in $\mathbb{D}$, every crossing in $E_{\mathrm{end}}$ starts at $r \le 1 - \frac{19}{10}\cdot 2^{-K}$, ends at $r = 1$, and stays in $|\phi - \phi_0| \le \frac{55}{100}\pi\theta$, so it **must** intersect $\Gamma_B$ (which spans $|\phi - \phi_0| \le \frac{3}{4}\pi\theta$ inside $1 - \frac{7}{4}\cdot 2^{-K} \le r \le 1 - \frac{5}{4}\cdot 2^{-K}$). Thus $E_{\mathrm{int}} \cap E_{\mathrm{end}} \subset \{D_\Delta \xleftrightarrow{\text{blue}} \alpha \text{ in } D\}$, and since both events are increasing in blue, the FKG inequality gives $\mathbb{P}(D_\Delta \xleftrightarrow{\text{blue}} \alpha) \ge c_0(1) c_1(\Delta, R_1) \theta^{C_0}$.

*Proof of (2):* Let $e^{i\phi_1}, e^{i\phi_2}$ be the midpoints of $J_j = \varphi^{-1}(\alpha_j)$ ($j = 1, 2$); by hypothesis, each $J_j$ contains $\{|\phi - \phi_j| \le \pi\theta\}$, and the cyclic angular separation satisfies $d_{12} := \operatorname{dist}_{\mathbb{R}/2\pi\mathbb{Z}}(\phi_1, \phi_2) \ge 4\pi\theta$. Let $\phi_m$ be the midpoint of the shorter arc between $\phi_1, \phi_2$ (so $\phi_1 = \phi_m - d_{12}/2, \phi_2 = \phi_m + d_{12}/2$ after swapping labels if needed). Define two piecewise smooth radial curves $\sigma_1, \sigma_2 \subset \mathbb{D}$ from $r = \delta_0$ to $r = 1 - \frac{3}{2}\cdot 2^{-K}$ by:
- for $r \in [1 - \min(d_{12}/2, 1/2),\, 1 - \frac{3}{2}\cdot 2^{-K}]$: constant angles $\phi_1, \phi_2$ (angular separation $d_{12} \ge 2(1-r)$);
- for $r \in [1/2,\, 1 - d_{12}/2]$ (only if $d_{12} < 1$): angles $\phi_m \mp (1 - r)$ (angular separation $2(1-r)$, matching continuously at $r = 1 - d_{12}/2$ and reaching $\phi_m \mp 1/2$ at $r = 1/2$);
- for $r \in [\delta_0,\, 1/2]$: constant angles $\phi_m \mp \max(d_{12}/2, 1/2)$ (angular separation $\ge 1$, Euclidean separation $\ge \frac{2}{\pi}\delta_0$).

In all three segments, the Euclidean distance between $\sigma_1$ and $\sigma_2$ at radius $r = 1 - s$ is at least $\frac{2}{\pi}\min\{r, 1\} s$ (and $\ge \frac{2}{\pi}\delta_0$ for $r \le 1/2$), while the end sectors $Q_{\mathrm{end}}^{(1)}, Q_{\mathrm{end}}^{(2)}$ (enlarged by $\frac{1}{100}\theta$ from \eqref{eq:hex-diam-D}) have angular separation $\ge (4 - 1.1)\pi\theta = 2.9\pi\theta$. Choosing ball radii $s_j/8$ (capped at $\delta_0/8$ for $r \le 1/2$), the $\mathbb{D}$-neighborhoods of the blue chain (for $\alpha_1$) and the yellow chain (for $\alpha_2$) are **completely disjoint**! Since $\varphi$ is injective, their images in $D$ use completely disjoint sets of hexagons. By independence, $\mathbb{P}(D_\Delta \xleftrightarrow{\text{blue}} \alpha_1,\; D_\Delta \xleftrightarrow{\text{yellow}} \alpha_2) \ge (c_0(1) c_1(\Delta, R_1) \theta^{C_0})^2$. Replacing $C_0$ by $2 C_0$ and $c_{\mathrm{A}}$ by $\min\{c_0(1) c_1, (c_0(1) c_1)^2\}$ proves both (1) and (2). $\square$

### 4.3 $\theta_0$-Uniform BCL Observable Convergence for $\theta_0 \ge n^{-\gamma_{\mathrm{arc}}}$

> **Theorem 4.4 ($\theta_0$-uniform Binder–Chayes–Lei estimate).**  
> Fix $r > 0$ and $R_1 < \infty$. There exist absolute constants $\gamma_0 > 0$ and $s_1 > 0$, and constants $C_{\mathrm{obs}}(r, R_1) < \infty$ and $N_{\mathrm{obs}}(r, R_1) < \infty$, such that for every simply connected hexagonal domain $D^n \subset \mathbb{C}$ (hexagon diameter $h = 1/n$) with $\operatorname{diam}(D^n) \le R_1$, basepoint $w_0 = b^n$ satisfying $\operatorname{Crad}_{b^n}(D^n) \ge r$ (hence $\operatorname{dist}(b^n, \partial D^n) \ge r/4$ by Koebe's $1/4$ theorem), and four counterclockwise boundary prime ends $(a^n, c_1^n, c_2^n, c_3^n)$ whose harmonic-measure arc separations from $b^n$ are all at least $\frac{\theta_0}{8\pi}$ with $\theta_0 \ge n^{-\gamma_0}$: for all $n \ge N_{\mathrm{obs}}(r, R_1)$,
> \[
> \big|S^n(a^n) - H(a)\big| \;\le\; C_{\mathrm{obs}}(r, R_1)\, n^{-s_1}.
> \]

**Proof.** We follow the seven-link chain of `BR` §6.1 (`RateOfConvergence.tex`, lines 2035–2165) and `BCL` (`arXiv:1210.1917`), taking $D_\Delta := B(b^n, \Delta)$ with $2\Delta := \operatorname{dist}(b^n, \partial D^n) \ge r/4$ (so $\Delta \ge r/8$ is independent of $\theta_0$!), and checking the exact dependence on $\theta_0$ in every link.

1. **Absolute exponent hierarchy (non-circular):**
   - Fix the absolute exponents $a_1 \in (0, 1)$, $t, r, a_5, \sigma, \vartheta = \sigma, \beta, a_2, \theta_{\mathrm{BR}} = \frac{1}{2}(1-a_1)$ from `BR` §6.1 (`Prop. sfp`, `s1`, `Uniformity of (3)` — where $0 < a_5 < r$, $1 - a_1 < t$, $r + t < \sigma$, $2r < t\sigma$, and $\beta := \min\{\sigma - r - t, t\sigma - 2r, \sigma(r - a_5)\} > 0$), together with the absolute Harris exponents $\Gamma, V, \vartheta_H, M > 0$ (and $c_H := 1/\log M$) from `BCL` (`Thm. 3.10` `hreg`, `Prop. 3.11` `pts`, `Lemma 3.12` `dp`). All of these depend only on the model and RSW constants, and **not** on $\theta_0$ or $\eta_R$.
   - Set $a_3 := \frac{1}{2}\min\{\beta/2, a_5\} > 0$, $a_4 := \frac{1}{2}\min\{\beta/2, \sigma a_3/2, \frac{3}{4}\Gamma\log\frac{1}{1-\vartheta_H}\} > 0$, $\eta_H := \frac{1}{2}\min\{\Gamma, c_H a_3, a_4/V\} > 0$, $\gamma_{\mathrm{ring}} := \frac{1}{4}\min\{a_4/V, \Gamma, \eta_H\} > 0$, and $\kappa_{\mathrm{dp}} := \frac{1}{4}\min\{a_4/V, \Gamma\} > 0$.
   - Let $C_0 > 0$ be the absolute exponent of Proposition 4.3 (Sub-lemma A), and set $C_1 := C_0 / \log\frac{1}{1 - \vartheta_H}$.
   - Fix the absolute constant $\gamma_0 > 0$ small enough that:
     \[
     \gamma_0 < \min\!\left\{\frac{1 - a_1}{8},\; \frac{a_5}{2},\; \frac{r}{2},\; \frac{t}{2},\; \frac{\beta}{4\sigma},\; \frac{a_3}{4},\; \frac{a_4}{4(V C_1 + C_0)},\; \frac{\min\{\eta_H, \kappa_{\mathrm{dp}}, \gamma_{\mathrm{ring}}, \Gamma\}}{4 C_1},\; \frac{a_1}{4},\; \frac{1}{16}\right\}.
     \]

2. **Carathéodory separation $\eta_R$:** In $\mathbb{D}$ (under $\varphi : (D^n, b^n) \to (\mathbb{D}, 0)$), the four marked points are separated by arc length $\ge \theta_0/4$, so every crosscut separating two of them from $0$ has $\mathbb{D}$-diameter $\ge \theta_0/8$. By Beurling's projection theorem in $D^n$ (since $\operatorname{diam}(D^n) \le R_1$ and $\operatorname{dist}(b^n, \partial D^n) \ge r/4$), any crosscut of $D^n$ of diameter $d$ separating two marked points from $b^n$ maps to a set of $\mathbb{D}$-diameter $\le C_B(r, R_1) d^{1/2}$. Hence $\operatorname{dist}_C^{D^n}(x, y) \ge c_B(r, R_1)\theta_0^2 =: \eta_R$ for distinct $x, y \in \{a^n, c_1^n, c_2^n, c_3^n\}$.

3. **Links (1) and (7) (`BR` Lemma `s1`):** Set $\ell := n^{a_1 - 1}$ and $s := n^{-\theta_{\mathrm{BR}}} = n^{-(1-a_1)/2}$. Since $\gamma_0 < (1 - a_1)/8$, we have $s \ll \eta_R/16$ for all $n \ge N_1(r, R_1)$. Hence the RSW circuit comparison in `BR` `s1` (at scale $s$ around each marked cap of diameter $C\ell$) gives $|S^n(a^n) - S^n_\square(a^n_\square)| \le C_2(r, R_1) n^{-a_2}$ and $|H(a) - H^n_\square(a^n_\square)| \le C_2(r, R_1) n^{-a_2}$, with $a_2$ absolute.
   *Harmonic measure preservation on $D^n_\square$:* Let $\alpha_j$ be one of the four boundary arcs of $D^n$ and $\alpha_j^{\mathrm{mid}} \subset \alpha_j$ its middle half (harmonic measure $\ge \theta_0/(16\pi)$, at $\mathbb{D}$-distance $\ge \theta_0/16$ from the marked points). A planar Brownian motion from $b^n$ hitting $\alpha_j^{\mathrm{mid}}$ in $D^n$ exits $D^n_\square$ at some $p \in \partial D^n_\square$; if it leaves $B(p, s)$ before hitting $\partial D^n$, Beurling's projection theorem bounds this probability by $C(\ell/s)^{1/2} = C n^{-(1-a_1)/4} \ll \theta_0/(32\pi)$ (since $\gamma_0 < (1-a_1)/8$). Otherwise $p$ connects to $\alpha_j^{\mathrm{mid}}$ in $D^n$ within diameter $s \ll \eta_R/16$, so $p \in \alpha_j^\square$. Thus each of the four arcs $\alpha_j^\square \subset \partial D^n_\square$ satisfies $\omega_{\mathrm{cont}}(b^n, \alpha_j^\square, D^n_\square) \ge \frac{\theta_0}{32\pi} \ge h^{1/8}$ (since $\gamma_0 < 1/16$).

4. **Link (3) (`BR` `Prop. sfp` & Lemma `ci`):** By `BR` `Prop. sfp` (`RateOfConvergence.tex`, lines 1994–1997), with $\eta := \eta_R/2$ and scale $\epsilon := \eta_R/16$, we need $n \ge C/\eta_R$ and $d_1 = n^{-a_5}, d_2 = n^{-r}, \ell_n = n^{-t} < \eta_R/16$, all of which hold for $n \ge N_2(r, R_1)$ because $2\gamma_0 < \min\{a_5, r, t, 1\}$. All three error terms in `BR` `Uniformity of (3)` (lines 2084–2095) are multiplied by $\eta_R^{-\sigma} \le C(r, R_1) n^{2\sigma\gamma_0}$. Since $\gamma_0 < \beta/(4\sigma)$, this gives
   \[
   |S^n_\square(z) - F^n_\square(z)| \;\le\; C_3(r, R_1)\, n^{2\sigma\gamma_0 - \beta} \;\le\; C_3(r, R_1)\, n^{-\beta/2}
   \]
   for all $z \in D^n_\square$ with $\operatorname{dist}(z, \partial D^n_\square) > n^{-a_5}$.

5. **Link (4) (`BR` Lemma `cdmd`):** With $d = n^{-a_3}$ (note $a_3 < \min\{\beta/2, a_5\}$, so step 4 applies on $\Gamma^n$ and $d \ll \eta_R/16$), the jump error is $O((d/\eta_R)^\sigma) \le C(r, R_1) n^{-\sigma(a_3 - 2\gamma_0)} \le C(r, R_1) n^{-\sigma a_3/2}$ (since $\gamma_0 < a_3/4$). Since $a_4 < \min\{\beta/2, \sigma a_3/2\}$, this yields $|F^n_\square(z) - H^n_\vardiamond(z)| \le C n^{-a_4}$ uniformly on $\overline{D^n_\vardiamond}$ (and $\partial[S^n_\square(\partial D^n_\vardiamond)]$ lies within $C(r, R_1)(n^{-a_4} + n^{-\beta/2}) \le C'(r, R_1) n^{-a_4}$ of $\partial T$).

6. **Links (2), (5), and (6) (`BR` Lemma `dia2`; `BCL` Prop. 3.11 `pts`, Lemma 3.12 `dp`, Lemma 3.18 `s3`):** By step 3, Proposition 4.3 (Sub-lemma A) applies directly to $D^n_\square$ with basepoint $b^n$, $\Delta \ge r/8$, and $\theta = \frac{\theta_0}{32\pi}$, giving probability $\ge c(\Delta, R_1)\theta_0^{C_0}$ for every single macroscopic connection from $D_\Delta$ to one of the four marked arcs and for every disjoint double connection (blue and yellow) from $D_\Delta$ to two distinct marked arcs. Every non-conduit Harris segment separates $D_\Delta$ from an entire marked arc $\alpha_j^\square$ of harmonic measure $\ge \theta_0/(32\pi)$, so by independence across Harris rings and Sub-lemma A(1), $(1 - \vartheta_H)^\Upsilon \ge c(\Delta, R_1)(\theta_0/(32\pi))^{C_0}$, giving the probabilistic non-conduit count
   \[
   \Upsilon \;\le\; C_1 \log(1/\theta_0) + C_2(\Delta, R_1) \;\le\; C_1 \gamma_0 \log n + C_2(\Delta, R_1).
   \]
   Inspecting `BCL` directly (`arXiv:1210.1917/RESUBMISSION.tex`, lines 891–915, 920–970, 1082–1140):
   - In **`Prop. 3.11` (`pts`)**, consider the last conduit ring enclosing $B_n^\vardiamond$ in the Harris system stationed at $B_n^\square$. If fewer than $\gamma_{\mathrm{ring}}\log n$ Harris rings enclose $B_n^\vardiamond$, then at most $\gamma_{\mathrm{ring}}\log n + \Upsilon \le (\gamma_{\mathrm{ring}} + C_1\gamma_0)\log n + C_2$ rings separate that conduit ring from $D_\Delta$ (and if $B_n^\vardiamond$ lies outside the Harris system at $B_n^\square$, at most $\Upsilon + 1$ rings/steps reach $D_\Delta$ via the same construction). Combining per-ring cost $e^{-V}$ with Sub-lemma A(1) from $D_\Delta$ to $[C_n^\square, D_n^\square]$ yields a blue-connection lower bound $\ge c(\Delta, R_1) n^{-V(\gamma_{\mathrm{ring}} + C_1\gamma_0) - C_0\gamma_0} \ge c(\Delta, R_1) n^{-a_4/2}$ (since $\gamma_{\mathrm{ring}} \le a_4/(4V)$ and $(V C_1 + C_0)\gamma_0 < a_4/4$), contradicting $1 - S_B^\square(B_n^\vardiamond) \le C'(r, R_1) n^{-a_4}$ for large $n$. Thus $B_n^\vardiamond$ (and symmetrically $C_n^\vardiamond, D_n^\vardiamond$) lies in the Harris system of its counterpart with at least $\gamma_{\mathrm{ring}}\log n$ enclosing rings, of which at least $\frac{3}{4}\gamma_{\mathrm{ring}}\log n - C_2$ are conduits, giving $|H_n^\square(B_n^\vardiamond) - 1|, |H_n^\square(C_n^\vardiamond) - \tau|, |H_n^\square(D_n^\vardiamond) - \tau^2| \le C n^{-\frac{3}{4}\gamma_{\mathrm{ring}}\log\frac{1}{1-\vartheta_H}}$.
   - In **`Lemma 3.12` (`dp`)**, Case 1 (outside the Harris system at $z(s)$) uses Sub-lemma A(2) from $D_\Delta$, costing $\ge c(\Delta, R_1) n^{-C_0\gamma_0} \gg n^{-a_4}$ (since $C_0\gamma_0 < a_4/4$); Case 2 ($s, z$ in the same ring of depth $\Gamma\log n$) retains at least $\Gamma\log n - \Upsilon \ge \frac{3}{4}\Gamma\log n - C_2$ conduits, giving error $\le C n^{-\frac{3}{4}\Gamma\log\frac{1}{1-\vartheta_H}} \ll n^{-a_4}$ (since $C_1\gamma_0 < \Gamma/4$ and $a_4 < \frac{3}{4}\Gamma\log\frac{1}{1-\vartheta_H}$); the main case uses a double-bond path through at most $\kappa_{\mathrm{dp}}\log n + \Upsilon$ rings plus Sub-lemma A(2), costing $\ge c(\Delta, R_1) n^{-V(\kappa_{\mathrm{dp}} + C_1\gamma_0) - C_0\gamma_0} \ge c(\Delta, R_1) n^{-a_4/2} \gg n^{-a_4}$ (since $\kappa_{\mathrm{dp}} \le a_4/(4V)$ and $(V C_1 + C_0)\gamma_0 < a_4/4$). Thus every $s \in \partial D^n_\vardiamond$ has at least $\kappa_{\mathrm{dp}}\log n$ enclosing Harris rings stationed at $z(s)$.
   - In **`dia2` (links (2) and (6))** and **`Lemma 3.18` (`s3`, link (5))**, since $C_1\gamma_0 < \frac{1}{4}\min\{\eta_H, \kappa_{\mathrm{dp}}, \gamma_{\mathrm{ring}}\}$ and $\eta_H < \min\{\Gamma, c_H a_3, a_4/V\}$ (so $a^n_\diamondsuit \in D^n_\vardiamond$ with $\operatorname{dist}(a^n_\diamondsuit, \partial D^n_\square) > n^{-a_5}$), we retain at least $\frac{3}{4}$ of the Harris conduits in all three estimates; combined with the $\theta_0$-independent distortion lemma (`BCL` Lemma 3.17), this yields links (2), (5), and (6) with absolute exponents $\gamma_{\mathrm{BCL}}', a_6' > 0$ and prefactors depending only on $(r, R_1)$.

*(Notice that in link (5), `BCL` Lemma 3.18 also holds at all finer meshes $N \ge n$ for the fixed polygon $D^n_\square$ because Sub-lemma A holds uniformly for all $h \le h_{\mathrm{A}}(\Delta, R_1)$, hence for all $N \ge n$!)*

Concatenating links (1)–(7) and choosing any absolute $s_1 \in (0, \min\{a_2, \beta/2, a_4, \gamma_{\mathrm{BCL}}', a_6'\})$ completes the proof. $\square$

---

## 5. Bridge Lemma, Disconnection Count, Adaptive Coupling, and Unstopped Driving Convergence

Fix $T \ge 1$, $R > 0$, $R_1 < \infty$, and set $r := e^{-(T+2)} R/6$ (so $\operatorname{Crad}_t^n \ge r$ for all $t \le T + 2$ by `BR` Lemma 7.1). Let $s_1, \gamma_0 > 0$ be the absolute exponents of Theorem 4.4. Fix absolute exponents:
\[
v := \frac{s_1}{4}, \qquad \gamma_{\mathrm{arc}} := \min\!\left\{\frac{\gamma_0}{2},\; \frac{v}{4},\; \frac{1}{16}\right\}, \qquad u_b := \frac{\gamma_{\mathrm{arc}}}{4},
\]
and set $\theta_* := n^{-\gamma_{\mathrm{arc}}}$ and $r_2 := n^{-u_b}$. (Notice $v < 1/4$ and $v + \gamma_{\mathrm{arc}} < 1/2$ hold automatically.)

Decompose the radial exploration $\gamma^n$ into alternating **normal segments** $[\tau_m, \sigma_m^-]$ and **bridge segments** $[\sigma_m^-, \tau_{m+1}]$ ($m = 0, 1, 2, \dots$), where:
- $\tau_0 = 0$, and $\tau_{m+1}$ is the $(m+1)$-st disconnection reset time of Werner's radial exploration (§1.1);
- $\sigma_m^- := \inf\{t_i \in [\tau_m, \tau_{m+1}] : \theta_0(t_i) < \theta_*\} \wedge \tau_{m+1}$ (the first block time $t_i$ in $[\tau_m, \tau_{m+1}]$ when the active-arc separation drops below $\theta_*$, matching the stopping event $\mathcal{S}_i := \{\theta_0(t_i) < \theta_*\}$ in Theorem 5.4; note $\theta_0(\tau_m) = \pi - O(n^{-1/2}) > \pi/2 > \theta_*$, so $\tau_m < \sigma_m^-$ strictly).

### 5.1 Bridge Lemma (When $\theta_0 < \theta_*$)

> **Lemma 5.1 (Bridge estimate).**  
> Let $\Delta_0 := \frac{\log(1/(1 - c_0(5)))}{\log 4} > 0$ and $C_b := (1 - c_0(5))^{-1}$ (with $c_0(5) > 0$ from Lemma 4.2), and let $\mathcal{B}_m := \{\tau_{m+1} - \sigma_m^- \le 4 r_2^2 \text{ and } \sup_{s \in [\sigma_m^-, \tau_{m+1}]} |\xi^n(s) - \xi^n(\sigma_m^-)| \le 14 r_2\}$. Assume $\operatorname{Crad}_{\sigma_m^-}^n \ge r = e^{-(T+2)}R/6$ and $\operatorname{diam}(\Omega_{\sigma_m^-}^n) \le R_1$. For all sufficiently large $n \ge N_{\mathrm{br}}(T, R, R_1)$ (so $r_2 \le 1/20$, $16\theta_* < r_2$, and $C_H(r/8, R_1) n^{-1/4} < \theta_*/100$),
> \[
> \mathbb{P}\big(\mathcal{B}_m^c \;\big|\; \mathcal{F}_{\sigma_m^-}^n\big) \;\le\; C_b\left(\frac{16\theta_*}{r_2}\right)^{\Delta_0} \;=\; C_b 16^{\Delta_0}\, n^{-(\gamma_{\mathrm{arc}} - u_b)\Delta_0} \qquad \text{a.s.}
> \]

**Proof.** If $\sigma_m^- = \tau_{m+1}$, then $\mathcal{B}_m$ holds trivially. Otherwise, in centered disk coordinates at time $\sigma_m^-$ (tip at $1 = e^{i\cdot 0}$, target $b^n$ at $0$), the active free arc $\widetilde{I} := \varphi_{\sigma_m^-}^n(I_{\sigma_m^-}) / W_{\sigma_m^-}^n = (e^{i\alpha}, e^{i\beta})$ lies entirely inside $\{e^{i\theta} : |\theta| < \theta_*\}$. Since $1 \notin \widetilde{I}$, either (i) $0 < \alpha < \beta < \theta_*$ or (ii) $2\pi - \theta_* < \alpha < \beta < 2\pi$. In case (i), matching the orientation convention of §§1.1 and 3 ($\gamma_R$ blue = $[1, e^{i\alpha}]$ ccw, $\gamma_L$ yellow = $[e^{i\beta}, 1]$ cw), the explored **yellow** boundary $\gamma_L$ covers all of $[e^{i\beta}, 1]_{\mathrm{cw}} \supset \partial\mathbb{D} \setminus \{e^{i\theta} : 0 \le \theta < \theta_*\}$; case (ii) is the exact blue mirror image (with $\gamma_R$ covering $\partial\mathbb{D} \setminus \{e^{i\theta} : 2\pi - \theta_* < \theta \le 2\pi\}$).

In case (i), set $s_j := 4\theta_* \cdot 4^j$ for $j = 0, 1, \dots, J - 1$, where $J := \lfloor \log_4(r_2 / (4\theta_*)) \rfloor \ge 1$ (so $2.01 s_{J-1} \le 0.51 r_2 < r_2$). For each $j$, let $R_j := \{z \in \mathbb{D} : s_j < |z - 1| < 2 s_j\}$, take the closure of the connected component of the interior of all closed hexagons $H \subset \Omega_{\sigma_m^-}^n$ intersecting $(\varphi_{\sigma_m^-}^n / W_{\sigma_m^-}^n)^{-1}(R_j)$, and fill any bounded complementary components (which stay inside the simply connected domain $\Omega_{\sigma_m^-}^n$) to form a finite simply connected hexagonal domain $Q_j^{+(h)} \subset \Omega_{\sigma_m^-}^n$. Since $\operatorname{Crad}_{b^n}(\Omega_{\sigma_m^-}^n) \ge r$ and $\operatorname{diam}(\Omega_{\sigma_m^-}^n) \le R_1$, the hexagon diameter bound \eqref{eq:hex-diam-D} (with $\Delta = r/8$) guarantees $\operatorname{diam}_{\mathbb{D}}(\varphi_{\sigma_m^-}^n(H)) \le C_H(r/8, R_1) n^{-1/4} < \theta_*/100 \le s_j / 400$ (since $\gamma_{\mathrm{arc}} \le 1/16 < 1/4$). Therefore:
- the normalized images of $Q_j^{+(h)}$ lie in $\{0.99 s_j \le |z - 1| \le 2.01 s_j\} \cap \overline{\mathbb{D}}$ (neither $\{|z-1| < 0.99 s_j\}$ nor $\{|z-1| > 2.01 s_j\}$ can be enclosed in a bounded complementary component since both meet $\partial\mathbb{D}$), so the domains $Q_0^{+(h)}, \dots, Q_{J-1}^{+(h)}$ are **pairwise disjoint** (gap $> s_j$);
- writing $A_j^{(h)} := \partial Q_j^{+(h)} \cap (\varphi_{\sigma_m^-}^n / W_{\sigma_m^-}^n)^{-1}(\{e^{i\theta} : 1.01 s_j \le 2\sin(\theta/2) \le 1.99 s_j,\; \theta \in (0, \pi)\})$ and $B_j^{(h)} := \partial Q_j^{+(h)} \cap (\varphi_{\sigma_m^-}^n / W_{\sigma_m^-}^n)^{-1}(\{e^{i\theta} : 1.01 s_j \le 2\sin((2\pi-\theta)/2) \le 1.99 s_j,\; \theta \in (\pi, 2\pi)\})$, both $A_j^{(h)}$ and $B_j^{(h)}$ are connected boundary arcs contained entirely in $\gamma_L$ (since $1.01 s_j > 4\theta_* > \theta_* > \beta$);
- under $w = \log(z - 1)$, the region $\{z \in \mathbb{D} : 1.01 s_j < |z - 1| < 1.99 s_j\}$ maps to $\{x + iy : \log(1.01 s_j) < x < \log(1.99 s_j),\; \frac{\pi}{2} + \arcsin(e^x/2) < y < \frac{3\pi}{2} - \arcsin(e^x/2)\}$, whose vertical segments all have length $\le \pi$ and join the north and south arcs; by Rayleigh monotonicity and Cauchy–Schwarz,
  \[
  \mathrm{EL}_{\mathrm{cont}}\big(Q_j^{+(h)}; A_j^{(h)}, B_j^{(h)}\big) \;\le\; \frac{\pi}{\log(1.99 / 1.01)} \;<\; 5.
  \]
By color symmetry and **Lemma 4.2**, each $Q_j^{+(h)}$ independently contains a yellow hexagon chain $\Gamma_Y \subset Q_j^{+(h)}$ joining $A_j^{(h)} \subset \gamma_L$ to $B_j^{(h)} \subset \gamma_L$ with conditional probability at least $c_0(5) > 0$.

If such a yellow crosscut $\Gamma_Y$ occurs in any $Q_j^{+(h)}$, let $p_+ \in A_j^{(h)}$ and $p_- \in B_j^{(h)}$ be its endpoints on $\gamma_L$; then $\Gamma_Y$ separates $\Omega_{\sigma_m^-}^n$ into a component $U_1$ containing $\{1, \gamma_R, \widetilde{I}\}$ (all contained in $\overline{B(1, r_2)}$ in $\mathbb{D}$) and a component $U_0$ containing $b^n$. Because $\Gamma_Y \cup \gamma_L$ forms a solid yellow barrier separating $U_1$ from $U_0$, the exploration $\gamma^n$ (which keeps yellow on its left and cannot step through a yellow hexagon) stays strictly inside $U_1$: any hit on the arc $(p_-, 1)_{\mathrm{ccw}} \subset \gamma_L$ only discards a boundary pocket not containing $\widetilde{I}$ or $b^n$, while any hit on $(e^{i\beta}, p_+]_{\mathrm{ccw}} \subset \gamma_L$ disconnects $b^n$ from all of $\widetilde{I}$ and triggers $\tau_{m+1}$ immediately inside $U_1 \subset \overline{B(1, r_2)}$. (In particular, $\gamma^n$ cannot enter $U_0$ or exit $\overline{B(1, r_2)}$ before $\tau_{m+1}$.) By independence across $j = 0, \dots, J - 1$,
\[
\mathbb{P}\!\left(\tilde{\gamma}^n[\sigma_m^-, \tau_{m+1}] \not\subset \overline{B(1, r_2)} \;\middle|\; \mathcal{F}_{\sigma_m^-}^n\right) \;\le\; \big(1 - c_0(5)\big)^J \;\le\; C_b\left(\frac{16\theta_*}{r_2}\right)^{\Delta_0}.
\]
Now assume $\widetilde{K}_s := \varphi_{\sigma_m^-}^n(\gamma^n[\sigma_m^-, s]) / W_{\sigma_m^-}^n \subset \overline{B(1, r_2)}$ for all $s \in [\sigma_m^-, \tau_{m+1}]$. Apply the Cayley map $C(z) = i\frac{1-z}{1+z} : \mathbb{D} \to \mathbb{H}$ ($C(1)=0$, $C(0)=i$, $C(-1)=\infty$). For $|z-1| \le r_2$ we have $|C(z)| \le \frac{r_2}{2-r_2} \le r_2$, so $C(\widetilde{K}_s) \subset \overline{B(0, r_2)}$. The map $\tilde{h}(w) := \frac{w + r_2^2/w}{1 - r_2^2}$ takes $\mathbb{H} \setminus \overline{B(0, r_2)}$ conformally onto $\mathbb{H}$ with $\tilde{h}(i) = i$ and $\tilde{h}'(i) = \frac{1+r_2^2}{1-r_2^2}$. By Schwarz/monotonicity of conformal radius (since $\mathbb{D}\setminus\overline{B(1, r_2)} \subset \mathbb{D}\setminus\widetilde{K}_s$),
\[
g_{\widetilde{K}_s}'(0) \;\le\; \frac{1 + r_2^2}{1 - r_2^2} \;\le\; 1 + 4 r_2^2 \implies s - \sigma_m^- = \log g_{\widetilde{K}_s}'(0) \;\le\; 4 r_2^2 \qquad (r_2 \le 1/2).
\]
For the driving angle $\Delta\xi_s := \xi^n(s) - \xi^n(\sigma_m^-)$, note that $g_{\widetilde{K}_s}(e^{\pm 2i r_2})$ lie on opposite sides of $e^{i\Delta\xi_s}$ and are unswallowed since $|e^{\pm 2i r_2} - 1| = 2\sin r_2 > r_2$. By monotonicity of harmonic measure, letting $\psi_s := \arg g_{\widetilde{K}_s}(-1)$ ($\psi_{\sigma_m^-} = \pi$), both arcs $[g_{\widetilde{K}_s}(e^{2ir_2}), g_{\widetilde{K}_s}(-1)]$ and $[g_{\widetilde{K}_s}(-1), g_{\widetilde{K}_s}(e^{-2ir_2})]$ have harmonic measure from $0$ at least
\[
\omega_{\mathrm{cont}}\!\left(i, [\tan r_2, \infty), \mathbb{H}\setminus\overline{B(0, r_2)}\right) = \frac{1}{2} - \frac{1}{\pi}\arctan\!\big(\tilde{h}(\tan r_2)\big) \ge \frac{1}{2} - \frac{1}{\pi}\arctan(3 r_2) \ge \frac{1}{2} - 2 r_2 \qquad (r_2 \le 1/20),
\]
(since $C(e^{2ir_2}) = \tan r_2 > r_2$ and $\tilde{h}(\tan r_2) = \frac{\tan r_2 + r_2^2/\tan r_2}{1 - r_2^2} \le 3 r_2$ for $r_2 \le 1/20$, with $\frac{3}{\pi} < 2$), so (since their sum is $\le 1$) each lies in $[\frac{1}{2} - 2r_2, \frac{1}{2} + 2r_2]$. Because $e^{i\Delta\xi_s}$ lies strictly between $g_{\widetilde{K}_s}(e^{-2ir_2})$ and $g_{\widetilde{K}_s}(e^{2ir_2})$, we get $|\Delta\xi_s - (\psi_s - \pi)| \le 4\pi r_2$. Meanwhile, by the radial Loewner ODE $\dot{\psi}_s = +\cot((\psi_s - \Delta\xi_s)/2)$; bootstrapping up to the first time $|\Delta\xi_s|$ reaches $\pi/4$ (where $|\psi_s - \pi| \le \pi/4$, so $|\cot((\psi_s - \Delta\xi_s)/2)| \le 1$ and hence $|\psi_s - \pi| \le 4 r_2^2$) yields $|\Delta\xi_s| \le 4\pi r_2 + 4 r_2^2 \le 14 r_2 < \pi/4$ for $r_2 \le 1/20$, closing the bootstrap. $\square$

### 5.2 Adaptive-Step Skorokhod Coupling Lemma

> **Lemma 5.2 (Adaptive-step martingale-to-Brownian coupling).**  
> Let $T \ge 1$ and $\eta_0 \in (0, 1/4)$. Let $(\mathcal{G}_j)_{j \ge 0}$ be a filtration, $(\Delta\xi_j, \Delta t_j)$ be $\mathcal{G}_{j+1}$-measurable increments with $\Delta t_j \ge 0$, and $(\delta_j)_{j \ge 0}$ be $\mathcal{G}_j$-measurable step scales with $\delta_{\min} \le \delta_j \le \eta_0$ (for some deterministic $\delta_{\min} > 0$). Let $J := \inf\{i \ge 0 : \sum_{j < i} \mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \ge 2T \text{ or } t_i \ge T \text{ or } \mathcal{S}_i\}$, where $t_i := \sum_{j < i} \Delta t_j$, $\xi_i := \sum_{j < i} \Delta\xi_j$, and $\mathcal{S}_i \in \mathcal{G}_i$ is any stopping event. Suppose that for some constant $C_* \ge 1$ and almost surely on $\{j < J\}$:
> 1. $|\Delta\xi_j| \le 2\delta_j$, $\Delta t_j \le 2\delta_j^2$, and ($\Delta t_j \ge \delta_j^2$ or $|\Delta\xi_j| \ge \delta_j$);
> 2. $|\mathbb{E}[\Delta\xi_j \mid \mathcal{G}_j]| \le C_* \eta_0^{1/2}\, \mathbb{E}[\Delta t_j \mid \mathcal{G}_j]$;
> 3. $|\mathbb{E}[(\Delta\xi_j)^2 - 6\Delta t_j \mid \mathcal{G}_j]| \le C_* \eta_0\, \delta_j^2$.
>
> Then for $\eta_0 \le \eta_*(C_*)$, on an enlargement of the probability space there exists a standard Brownian motion $\widehat{B}$ such that, outside an event of probability at most $5 e^{-c_3 \eta_0^{-1}} + C_3 T^{1/2} \eta_0^{3/2}$ — specifically at most $C_5 T^{1/2} n^{-3v/2}$ when $\eta_0 = n^{-v}$ with $v \in (0, 1/4)$ and $n \ge N(T, C_*)$ (with $C_5 = C_5(C_*)$) — we have:
> - $\sum_{j < J} \mathbb{E}[\Delta t_j \mid \mathcal{G}_j] < 2T$ whenever $t_J < T$ (in particular, if $\mathcal{S}_i$ did not occur, $t_J \ge T$);
> - $\sup_{i \le J} |\xi_i - \widehat{B}(6 t_i)| \le C_4 (1 + T)\, \eta_0^{1/4} \sqrt{\log(1/\eta_0)}$,
> where $c_3 > 0$ and $C_4 < \infty$ depend only on $C_*$.

**Proof.** Set $\Delta\xi_j = \Delta t_j = 0$ for $j \ge J$. For $j < J$, condition (1) gives $\Delta t_j + (\Delta\xi_j)^2 \ge \delta_j^2$, while (3) gives $\mathbb{E}[(\Delta\xi_j)^2 \mid \mathcal{G}_j] \le 6\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] + C_* \eta_0 \delta_j^2$. For $C_* \eta_0 \le 1/2$, this implies $\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \ge \frac{1}{14}\delta_j^2 \ge \frac{1}{14}\delta_{\min}^2$, so $J \le \lceil 42 T \delta_{\min}^{-2}\rceil =: N_{\max}$ deterministically (and $\sum_{j<J}\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \le 2T + 2\eta_0^2 \le 3T$).

Put $\mu_j := \mathbb{E}[\Delta\xi_j \mid \mathcal{G}_j]\mathbf{1}_{j<J}$ and $\Delta M_j := (\Delta\xi_j - \mu_j)\mathbf{1}_{j<J}$. For small $\eta_0$, $|\mu_j| \le 2 C_* \eta_0^{5/2} \le \delta_j$, so $|\Delta M_j| \le 3\delta_j \le 3\eta_0$. By (2), the accumulated drift satisfies
\[
\sup_{i \le J} |\xi_i - M_i| \;\le\; \sum_{j<J} |\mu_j| \;\le\; C_* \eta_0^{1/2} \sum_{j<J} \mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \;\le\; 3 C_* T \eta_0^{1/2}.
\]
Embed $M_i = \sum_{j<i}\Delta M_j$ into a standard Brownian motion $\widehat{B}$ via conditional Skorokhod stopping times $0 = \sigma_0 \le \cdots \le \sigma_{N_{\max}}$ (as in `BR` Lemma `lem:coupling` Step 3), with filtration $\mathcal{H}_j = \sigma(\mathcal{G}_j, \sigma_0, \dots, \sigma_j, \widehat{B}[0, \sigma_j])$, so $\Delta\sigma_j := \sigma_{j+1} - \sigma_j \le \tau_{3\delta_j} := \inf\{s \ge 0 : |B_s| \ge 3\delta_j\}$ and $\mathbb{E}[\Delta\sigma_j \mid \mathcal{H}_j] = \mathbb{E}[(\Delta M_j)^2 \mid \mathcal{G}_j]$.

Decompose $\sigma_i - 6 t_i = S_i^{(1)} + S_i^{(2)} + S_i^{(3)}$ as in `BR` Lemma `lem:coupling` Step 4:
- **Deterministic variance-bias $S_i^{(2)}$:** Each term $e_j := \mathbb{E}[(\Delta M_j)^2 - 6\Delta t_j \mid \mathcal{G}_j] = \mathbb{E}[(\Delta\xi_j)^2 - 6\Delta t_j \mid \mathcal{G}_j] - \mu_j^2$ satisfies $|e_j| \le C_*\eta_0\delta_j^2 + (2C_*^2\eta_0^3)\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \le 15 C_*\eta_0\mathbb{E}[\Delta t_j \mid \mathcal{G}_j]$ (using $\delta_j^2 \le 14\mathbb{E}[\Delta t_j \mid \mathcal{G}_j]$ and $\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \le 2\eta_0^2$). Hence $\sup_{i \le J} |S_i^{(2)}| \le 45 C_* T \eta_0$.
- **Skorokhod clock fluctuation $S_i^{(1)} = \sum_{j<i}(\Delta\sigma_j - \mathbb{E}[\Delta\sigma_j \mid \mathcal{H}_j])$:** For any $\tau \le \tau_\delta$, the strong Markov property gives by induction $\mathbb{E}[\tau^k] = k\mathbb{E}[\int_0^\tau \mathbb{E}_{B_s}[\tau_\delta^{k-1}]\,ds] \le k \cdot (k-1)!\delta^{2(k-1)}\mathbb{E}[\tau] = k!\delta^{2(k-1)}\mathbb{E}[\tau]$ for all $k \ge 1$ (using $\mathbb{E}_x[\tau_\delta] = \delta^2 - x^2 \le \delta^2$). Thus $\mathbb{E}[|\tau - \mathbb{E}\tau|^k] \le \mathbb{E}[\tau^k] + (\mathbb{E}\tau)^k \le 2 k!\delta^{2(k-1)}\mathbb{E}\tau$ for $k \ge 2$ (for $k=2$, $\operatorname{Var}(\tau) \le \mathbb{E}[\tau^2] \le 2\delta^2\mathbb{E}\tau$), so for all $|\lambda| \le 1/(2\delta^2)$,
  \[
  \mathbb{E}\!\left[e^{\lambda(\tau - \mathbb{E}\tau)}\right] \le 1 + 2\lambda^2\delta^2\mathbb{E}[\tau]\sum_{m=0}^\infty (|\lambda|\delta^2)^m \le 1 + 4\lambda^2\delta^2\mathbb{E}[\tau] \le e^{4\lambda^2\delta^2\mathbb{E}\tau}.
  \]
  *(Verified in [verify_radial_sle.py](file://verify_radial_sle.py).)* Applying this with $\delta = 3\delta_j \le 3\eta_0$ gives $\mathbb{E}[e^{\lambda(\Delta\sigma_j - \mathbb{E}[\Delta\sigma_j|\mathcal{H}_j])} \mid \mathcal{H}_j] \le \exp(36\lambda^2\eta_0^2 \mathbb{E}[\Delta\sigma_j \mid \mathcal{H}_j])$ for $|\lambda| \le 1/(18\eta_0^2)$. Since $\sum_{j<J}\mathbb{E}[\Delta\sigma_j \mid \mathcal{H}_j] \le 6\sum_{j<J}\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] + \sup_{i\le J}|S_i^{(2)}| \le 19T$ (for small $\eta_0$), Doob's maximal inequality on the exponential supermartingale stopped at $J$ with $x := T^{1/2}\eta_0^{1/2}$ and $\lambda := \pm x / (1368 T \eta_0^2)$ (which satisfies $|\lambda| \le 1/(18\eta_0^2)$ for small $\eta_0$) gives
  \[
  \mathbb{P}\!\left(\max_{i \le J} |S_i^{(1)}| \ge T^{1/2}\eta_0^{1/2}\right) \;\le\; 2 \exp\!\left(-\frac{1}{2736\,\eta_0}\right).
  \]
- **Capacity clock fluctuation $S_i^{(3)} = 6\sum_{j<i}(\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] - \Delta t_j)$:** Each summand $D_j$ satisfies $|D_j| \le 12\eta_0^2$ and $\sum_{j<J}\mathbb{E}[D_j^2 \mid \mathcal{G}_j] \le 36 \cdot 2\eta_0^2 \sum_{j<J}\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \le 216 T \eta_0^2$. By Freedman's maximal inequality with $x = T^{1/2}\eta_0^{1/2}$,
  \[
  \mathbb{P}\!\left(\max_{i \le J} |S_i^{(3)}| \ge T^{1/2}\eta_0^{1/2}\right) \;\le\; 2 \exp\!\left(-\frac{T\eta_0}{432 T\eta_0^2 + 24 T^{1/2}\eta_0^{5/2}}\right) \;\le\; 2 \exp\!\left(-\frac{1}{456\,\eta_0}\right).
  \]

On the intersection of these good events (failure $\le 4 e^{-c_3/\eta_0}$), we have $\sup_{i\le J} |\sigma_i - 6 t_i| \le 3 T^{1/2}\eta_0^{1/2} =: \bar{h}$. In particular, if $\sum_{j<J}\mathbb{E}[\Delta t_j \mid \mathcal{G}_j] \ge 2T$, then $t_J \ge 2T - \frac{1}{6}T^{1/2}\eta_0^{1/2} > T$, so that stopping clause cannot trigger while $t_J < T$. Finally, apply the Brownian modulus of continuity (`BR` eq. `\eqref{eq:bmodulus}` with $\epsilon = 0.1$) to $\widehat{B}$ on $[0, 6T + 2]$ at scale $\bar{h}$ with $w := \sqrt{4.2\log(1/\eta_0)}$: outside probability $\le \frac{C(6T+2)}{\bar{h}} \eta_0^{2}$, we have $|\widehat{B}(\sigma_i) - \widehat{B}(6 t_i)| \le \sqrt{4.2\bar{h}\log(1/\eta_0)} \le C_4 T^{1/4}\eta_0^{1/4}\sqrt{\log(1/\eta_0)}$ for all $i \le J$. Combining with $|\xi_i - M_i| \le 3 C_* T \eta_0^{1/2}$ completes the proof. $\square$

### 5.3 Disconnection Count Bound

> **Lemma 5.3 (Sub-Gaussian tail on disconnection count).**  
> Consider any radial Loewner evolution driven by $\xi(t)$ ($t \in [0, T]$) with disconnection resets $\tau_0 = 0 < \tau_1 < \cdots$ such that at each $\sigma_m^- \in [\tau_m, \tau_{m+1}]$, the harmonic measure satisfies $\omega_{\mathrm{cont}}(0, \varphi_{\sigma_m^-}(I_{\sigma_m^-}), \mathbb{D}) \le 1/2$. Let $K := \max\{m : \tau_m < T\}$. If $\sup_{t \in [0, T]} |\xi(t) - \sqrt{6} B(t)| \le \frac{1}{32}$ for a standard Brownian motion $B$, then for every $K_0 \ge 512 T$,
> \[
> \mathbb{P}\!\left(K > K_0,\; \sup_{t \in [0, T]} |\xi(t) - \sqrt{6} B(t)| \le \tfrac{1}{32}\right) \;\le\; \exp\!\left(-c_{\mathrm{disc}} \frac{K_0^2}{T} + K_0 \log 5\right),
> \]
> where $c_{\mathrm{disc}} := \frac{1}{4 \cdot 8 \cdot 64^2 \cdot 6} = \frac{1}{786432} > 0$. In particular, for $K_0 := \lceil C_{\mathrm{disc}}\sqrt{T\log n} \rceil$ (with $C_{\mathrm{disc}} := \sqrt{20/c_{\mathrm{disc}}}$) and $n \ge N(T)$, this probability is at most $n^{-10}$.

**Proof.** On the unit disk $\mathbb{D}$, the function $v(z) := \frac{\log(2/|z-1|)}{\log 8}$ is harmonic on $\mathbb{D} \setminus \overline{B(1, 1/4)}$, satisfies $v \ge 0$ on $\partial\mathbb{D}$ (since $|z-1| \le 2$), $v = 1$ on $\partial B(1, 1/4)$, and $v(0) = \frac{\log 2}{\log 8} = \frac{1}{3}$. Thus if a hull $\widetilde{K} \subset \overline{\mathbb{D}}$ containing $1$ satisfied $\widetilde{K} \subset \overline{B(1, 1/4)}$, then by the maximum principle $\omega(0, \partial\mathbb{D} \setminus I, \mathbb{D}\setminus\widetilde{K}) \le v(0) = \frac{1}{3}$, forcing $\omega(0, I, \mathbb{D}\setminus\widetilde{K}) \ge \frac{2}{3} > \frac{1}{2}$. Therefore $\omega(0, I_{\sigma_m^-}) \le \frac{1}{2}$ forces $\operatorname{diam}(\widetilde{K}_{\sigma_m^- - \tau_m}) \ge \frac{1}{4}$.

In the radial Loewner ODE $\partial_u g_u(z) = -g_u(z)\frac{g_u(z)+\zeta_u}{g_u(z)-\zeta_u}$ (with $\zeta_u = e^{i\theta_u}$, $\theta_0 = 0$), if $s < \frac{1}{256}$ and $\sup_{u \in [0, s]} |\theta_u| \le \frac{1}{16}$, then for every $|z - 1| \ge \frac{1}{4}$ and as long as $|g_u(z) - 1| \ge \frac{1}{8}$, we have $|g_u(z) - \zeta_u| \ge \frac{1}{16}$, hence $|\partial_u g_u(z)| \le 32$ and $|g_u(z) - z| \le 32 s < \frac{1}{8}$, so $z \notin \widetilde{K}_s$. Thus $\operatorname{diam}(\widetilde{K}_{\sigma_m^- - \tau_m}) \ge \frac{1}{4}$ forces either $\tau_{m+1} - \tau_m \ge \frac{1}{256}$ or $\sup_{t \in [\tau_m, \tau_{m+1}]} |\xi(t) - \xi(\tau_m)| \ge \frac{1}{16}$.

On $\{\sup_{t\in[0,T]} |\xi(t) - \sqrt{6}B(t)| \le \frac{1}{32}\}$, the second alternative forces $\sup_{t \in [\tau_m, \tau_{m+1}]} |B(t) - B(\tau_m)| \ge \frac{1}{32\sqrt{6}} =: 2 c_B$ (with $c_B := \frac{1}{64\sqrt{6}}$). Define Brownian stopping times $S_0 := 0$, $S_{j+1} := \inf\{t > S_j : |B(t) - B(S_j)| \ge c_B\}$. By the triangle inequality, every interval $[\tau_m, \tau_{m+1}]$ with oscillation $\ge 2 c_B$ contains at least one $S_j$. At most $256 T$ intervals in $[0, T]$ have length $\ge \frac{1}{256}$, so $\{K > K_0\} \subset \{S_N \le T\}$ where $N := K_0 - \lfloor 256 T\rfloor \ge \lceil K_0/2\rceil$. Since $\Delta S_j := S_j - S_{j-1}$ are i.i.d. with $\mathbb{P}(\Delta S_1 \le s) \le 4 e^{-c_B^2/(2s)}$, Markov's inequality with $\lambda := c_B^2 N^2 / (8 T^2)$ and $s := c_B / \sqrt{2\lambda} = 2T/N$ yields
\[
\mathbb{P}(S_N \le T) \le e^{\lambda T}\big(e^{-\lambda s} + 4 e^{-c_B^2/(2s)}\big)^N \le e^{\lambda T}\big(5 e^{-c_B\sqrt{\lambda/2}}\big)^N = \exp\!\left(-\frac{c_B^2 N^2}{8 T} + N\log 5\right). \quad \square
\]

### 5.4 Unstopped Radial Driving Convergence on $[0, T]$

> **Theorem 5.4 (Unstopped radial driving convergence).**  
> For every $T \ge 1$ and $R, R_1 > 0$, setting $r_0 := \frac{1}{4}\min\{v/5,\, u_b,\, (\gamma_{\mathrm{arc}} - u_b)\Delta_0\} > 0$ (an absolute positive constant, with $\Delta_0$ from Lemma 5.1!), there exists $N_{\mathrm{dr}}(T, R, R_1) < \infty$ such that for all $n \ge N_{\mathrm{dr}}$, there is a coupling of $\gamma^n$ with a standard Brownian motion $B$ satisfying
> \[
> \mathbb{P}\!\left(\sup_{t \in [0, T]} \big|\xi^n(t) - \sqrt{6} B(t)\big| > n^{-r_0}\right) \;\le\; n^{-r_0}.
> \]

**Proof.** On each normal segment $[\tau_m, \sigma_m^-]$ ($m = 0, 1, \dots, K_0 - 1$, where $K_0 := \lceil C_{\mathrm{disc}}\sqrt{T\log n}\rceil$), apply Lemma 3.1 to every block $[t_j, t_{j+1}]$ starting at $t_j \in [\tau_m, \sigma_m^-)$ with $t_j < T$ (so $\operatorname{Crad}_{t_j}^n \ge r = e^{-(T+2)}R/6$ and $\theta_0(t_j) \ge \theta_*$). Taylor expanding $\mathfrak{h}(\theta(t_{j+1})) - \mathfrak{h}(\theta(t_j))$ around $\theta(t_j)$ for the two real normalized observables $\ell = 1, 2$ and using Lemma 3.1(1)–(3) plus the radial BPZ identity $A_{\mathrm{rad}}(\mathfrak{h}) + 6 C_{\mathrm{rad}}(\mathfrak{h}) = 0$:
- Theorem 4.4 gives $|\mathbb{E}[\mathfrak{h}(\theta(t_{j+1})) - \mathfrak{h}(\theta(t_j)) \mid \mathcal{F}_{t_j}^n]| \le 2 C_{\mathrm{obs}}(r, R_1) n^{-s_1}$;
- the drift discrepancy $|\partial_{\theta_i}\mathfrak{h}| \cdot |\cot(\theta_i(t)/2) - \cot(\theta_i(t_j)/2)| \cdot \Delta t$ is $O(\theta_0^{-1} \cdot \theta_0^{-2}\delta_j \cdot \delta_j^2) = O(\theta_0^{-3}\delta_j^3) = O(n^{-3v})$;
- the third-order $\Delta\xi$, cross $(\Delta\xi)(\Delta\theta_{\mathrm{drift}})$, and $(\Delta\theta_{\mathrm{drift}})^2$ remainders are $O(\theta_0^{-3}\delta_j^3) + O(\theta_0^{-4}\delta_j^4) = O(n^{-3v})$.

Since $s_1 = 4v > 3v$, we obtain the $2 \times 2$ linear system $M \binom{\mathbb{E}[\Delta\xi_j]}{\mathbb{E}[(\Delta\xi_j)^2 - 6\Delta t_j]} = \binom{e_1}{e_2}$ with $|e_\ell| \le C(r, R_1) n^{-3v}$. Inverting $M$ by Cramer's rule using $|B_{\mathrm{rad}}| \le C_{\mathrm{nd}}\theta_0^{-1}$, $|C_{\mathrm{rad}}| \le C_{\mathrm{nd}}\theta_0^{-2}$, and $|\det M| \ge c_{\mathrm{nd}}\theta_0^{-3}$ (Lemma 3.1(3)) yields:
\[
\big|\mathbb{E}[(\Delta\xi_j)^2 - 6\Delta t_j \mid \mathcal{F}_{t_j}^n]\big| \le C' \theta_0^2 n^{-3v} = C'' n^{-v}\,\delta_j^2,
\]
\[
\big|\mathbb{E}[\Delta\xi_j \mid \mathcal{F}_{t_j}^n]\big| \le C' \theta_0 n^{-3v} = C''' \theta_0^{-1} n^{-v}\,\delta_j^2 \le C_* n^{-v/2}\,\mathbb{E}[\Delta t_j \mid \mathcal{F}_{t_j}^n],
\]
using $\delta_j^2 \le 14\mathbb{E}[\Delta t_j \mid \mathcal{F}_{t_j}^n]$ and $\theta_0^{-1} n^{-v} \le \theta_*^{-1} n^{-v} = n^{\gamma_{\mathrm{arc}} - v} \le n^{-v/2}$ (since $\gamma_{\mathrm{arc}} \le v/4$).

Thus **Lemma 5.2** applies to each normal segment $m < K_0$ with $\eta_0 := n^{-v}$, $\delta_{\min} := \frac{\theta_*}{\pi} n^{-v}$, and stopping event $\mathcal{S}_i := \{\theta_0(t_i) < \theta_*\}$, splicing the coupled Brownian segment $\widehat{B}^{(m)}$ continuously at $6\tau_m$ (using fresh conditional Skorokhod randomness given $(\mathcal{F}_{\tau_m}^n, \widehat{B}[0, 6\tau_m])$, and continuing $\widehat{B}$ as an independent Brownian increment during each bridge $[\sigma_m^-, \tau_{m+1}]$, so by the Markov property the spliced process $\widehat{B}$ is a genuine standard Brownian motion). By Lemma 5.2, the single-segment failure probability is $\le C_5 T^{1/2} n^{-3v/2}$ and the driving error at all block times is $\le C_4(1+T) n^{-v/4}\sqrt{\log n}$; within any block $[t_j, t_{j+1}]$, $|\xi^n(t) - \xi^n(t_j)| \le 2\delta_j \le 2 n^{-v}$ and $6(t_{j+1}-t_j) \le 12 n^{-2v} \le \bar{h}$, adding at most $C_4 n^{-v/4}\sqrt{\log n}$.

On each bridge $[\sigma_m^-, \tau_{m+1}]$ ($m < K_0$), Lemma 5.1 gives $\tau_{m+1} - \sigma_m^- \le 4 r_2^2$ and $\sup_{s \in [\sigma_m^-, \tau_{m+1}]} |\xi^n(s) - \xi^n(\sigma_m^-)| \le 14 r_2$ outside probability $\le C_b 16^{\Delta_0} n^{-(\gamma_{\mathrm{arc}} - u_b)\Delta_0}$. On the same event, $\sup_{s \in [\sigma_m^-, \tau_{m+1}]} |\widehat{B}(6s) - \widehat{B}(6\sigma_m^-)| \le 10 r_2 \sqrt{\log n}$ outside probability $\le 4 e^{-25\log n / 12} \le 4 n^{-2}$.

Let $\mathcal{G}$ be the intersection of the good events for all $m = 0, \dots, K_0 - 1$. By a union bound (using $r_0 \le v/20 \ll 3v/2$),
\[
\mathbb{P}(\mathcal{G}^c) \;\le\; K_0\!\left(C_5 T^{1/2} n^{-3v/2} + C_b 16^{\Delta_0} n^{-(\gamma_{\mathrm{arc}} - u_b)\Delta_0} + 4 n^{-2}\right) \;\le\; \frac{1}{2} n^{-r_0}
\]
for large $n$. On $\mathcal{G}$, the total error on $[0, T \wedge \tau_{K_0}]$ is at most
\[
\sup_{t \in [0, T \wedge \tau_{K_0}]} \big|\xi^n(t) - \widehat{B}(6t)\big| \;\le\; K_0\!\left(2 C_4(1+T) n^{-v/4}\sqrt{\log n} + 14 r_2 + 10 r_2\sqrt{\log n}\right) \;\le\; n^{-r_0}
\]
for large $n$. Finally, at each $\sigma_m^- < \tau_{m+1}$, we have $\theta_0(\sigma_m^-) < \theta_*$, which implies $\omega_{\mathrm{cont}}(0, \varphi_{\sigma_m^-}(I_{\sigma_m^-}), \mathbb{D}) \le \frac{2\theta_*}{2\pi} = \frac{\theta_*}{\pi} \le \frac{1}{2}$. (And if $\sigma_m^- = \tau_{m+1}$, the harmonic measure dropped to $0 \le \frac{1}{2}$!) Writing $B(t) := \widehat{B}(6t)/\sqrt{6}$, Lemma 5.3 gives $\mathbb{P}(\tau_{K_0} < T,\; \mathcal{G}) \le n^{-10} \le \frac{1}{2} n^{-r_0}$. Hence $\mathbb{P}(\sup_{t\in[0,T]} |\xi^n(t) - \sqrt{6}B(t)| > n^{-r_0}) \le n^{-r_0}$. $\square$

---

## 6. Unstopped Radial $\mathrm{SLE}_6$ Derivative Estimate on $[0, T]$

To remove the stopping time $\sigma_\varepsilon$ of `BR` Theorem 7.2 completely, we prove an unstopped radial $\mathrm{SLE}_6$ derivative estimate on every fixed horizon $[0, T]$.

> **Theorem 6.1 (Unstopped radial $\mathrm{SLE}_6$ derivative bound).**  
> Let $(f_t, W_t)$ be the forward radial $\mathrm{SLE}_6$ Loewner flow in $(\mathbb{D}, -1, 0)$ driven by $W_t = -e^{i\sqrt{6} B_t}$. For every $T \ge 1$, there exists a constant $C_{\mathrm{der}}(T) < \infty$ such that for every $d_* \in (0, 1/8]$,
> \[
> \mathbb{P}\!\left(\forall\, d \in (0, d_*],\; \sup_{t \in [0, T]} d\,\big|f_t'\big((1 - d) W_t\big)\big| \;\le\; 50\, d^{1/100}\right) \;\ge\; 1 - C_{\mathrm{der}}(T)\, d_*^{1/60}.
> \]

**Proof.** All algebraic identities below are verified symbolically (and cross-checked by Euler–Maruyama Monte Carlo) in [verify_radial_sle.py](file://verify_radial_sle.py).

**Step 1: Exact backward radial $\mathrm{SLE}_\kappa$ martingale.** Fix $t > 0$ and $d \in (0, 1/4]$. By time-reversal of Brownian motion, letting $\tilde{f}_s$ solve the backward radial Loewner ODE
\[
\partial_s \tilde{f}_s(z) = \tilde{f}_s(z)\,\frac{\tilde{f}_s(z) + \widetilde{W}_s}{\tilde{f}_s(z) - \widetilde{W}_s}, \qquad \tilde{f}_0(z) = z, \qquad \widetilde{W}_s = e^{i\sqrt{\kappa}\widetilde{B}_s},
\]
we have $|f_t'((1-d)W_t)| \overset{d}{=} |\tilde{f}_t'(z_0)|$ at $z_0 := 1 - d$. Put $Z_s := \tilde{f}_s(z_0)/\widetilde{W}_s =: e^{-a_s + i y_s}$ ($a_0 = -\log(1-d) \in [d, 2d]$, $y_0 = 0$) and $D_s := \cosh a_s - \cos y_s =: A_s + B_s$, where $A_s := \cosh a_s - 1 \ge 0$ and $B_s := 1 - \cos y_s \in [0, 2]$. Then
\[
da_s = \frac{\sinh a_s}{D_s}\,ds, \qquad dy_s = -\frac{\sin y_s}{D_s}\,ds - \sqrt{\kappa}\,d\widetilde{B}_s, \qquad
\partial_s \log\frac{|\tilde{f}_s'(z_0)|}{|Z_s|} = -\frac{\cosh a_s \cos y_s - 1}{D_s^2}.
\]
In particular, $a_s$ is strictly increasing, so $a_s \ge a_0 > d$ and $D_s \ge \frac{1}{2} d^2$ **deterministically** for all $s \in [0, t]$. For any $\nu \in \mathbb{R}$, set
\[
\lambda := \nu\!\left(2 + \frac{\kappa}{2} - \frac{\kappa}{2}\nu\right), \qquad \mu := -\frac{\kappa}{2}\nu^2, \qquad c_0 := \frac{\kappa}{2}\nu^2 - \nu,
\]
and define
\[
M_s := e^{c_0 s}\left(\frac{|\tilde{f}_s'(z_0)|}{|Z_s|}\right)^\lambda (\sinh a_s)^\mu D_s^\nu.
\]
Direct application of Itô's formula shows that the drift of $M_s$ vanishes identically (symbolically verified to $0$). Moreover, $d(\log M_s) = -\sqrt{\kappa}\nu \frac{\sin y_s}{D_s}\,d\widetilde{B}_s$ has volatility bounded deterministically by $2\sqrt{\kappa}|\nu|/d^2$, so Novikov's condition holds deterministically and $(M_s)_{s \in [0, t]}$ is a true martingale defining the probability measure $d\mathbb{Q} := (M_t / M_0)\,d\mathbb{P}$.

**Step 2: Choice $\kappa = 6, \nu = 5/9$ and exact coming-down-from-infinity ODE.** Substituting $\kappa = 6$ and $\nu = 5/9$ yields
\[
\lambda = \frac{50}{27}, \qquad \mu = -\frac{25}{27}, \qquad c_0 = \frac{10}{27}, \qquad r := -\frac{\mu + 2\nu}{2} = -\frac{5}{54}.
\]
By Girsanov's theorem, under $\mathbb{Q}$ we have $d\widetilde{B}_s = dB_s^{\mathbb{Q}} - \frac{5\sqrt{6}}{9}\frac{\sin y_s}{D_s}\,ds$, so $dy_s = \frac{7}{3}\frac{\sin y_s}{D_s}\,ds - \sqrt{6}\,dB_s^{\mathbb{Q}}$. Applying Itô's formula to $D_s^r$ (using $\sinh^2 a_s = A_s(A_s + 2)$ and $\sin^2 y_s = B_s(2 - B_s)$) gives
\[
\mathrm{drift}_{\mathbb{Q}}(D_s^r) = r D_s^{r-2} P(A_s, B_s), \qquad
P(A, B) = A^2 - 3AB + 5A - \frac{37}{18} B^2 + \frac{10}{9} B.
\]
Since
\[
P(A, B) - \left(\frac{10}{9} D - 4 D^2\right) = 5 A^2 + 5 AB + \frac{35}{9} A + \frac{35}{18} B^2 \;\ge\; 0 \qquad \forall\, A, B \ge 0
\]
and $r = -5/54 < 0$, we obtain
\[
\mathrm{drift}_{\mathbb{Q}}(D_s^r) \;\le\; -\frac{25}{243}\, D_s^{r-1} + \frac{10}{27}\, D_s^r.
\]
Because $D_s \ge d^2/2$ deterministically, all terms are bounded and the martingale part of $D_s^r$ has mean zero. Setting $g(t) := e^{-(10/27)t}\,\mathbb{E}_{\mathbb{Q}}[D_t^r] > 0$, Jensen's inequality (since $(r-1)/r = 59/5 > 1$) yields
\[
g'(t) \;\le\; -\frac{25}{243}\, e^{-(10/27)t}\,\mathbb{E}_{\mathbb{Q}}[D_t^{r-1}] \;\le\; -\frac{25}{243}\, e^{4t}\, g(t)^{59/5} \;\le\; -\frac{25}{243}\, g(t)^{59/5}.
\]
Dividing by $g(t)^{59/5}$ and integrating over $[0, t]$ (using $\frac{54}{5}\cdot\frac{25}{243} = \frac{10}{9}$) gives the uniform coming-down-from-infinity bound
\[
g(t) \;\le\; \left(\frac{9}{10}\right)^{5/54} t^{-5/54} \qquad \forall\, t > 0.
\]

**Step 3: Moment bound on $|f_t'((1-d)W_t)|^{50/27}$.** Since $|Z_t| = e^{-a_t}$,
\[
|\tilde{f}_t'(z_0)|^{50/27} = e^{-(10/27)t}\, M_t\, e^{-(50/27)a_t}\, (\sinh a_t)^{25/27}\, D_t^{-5/9}.
\]
We claim $e^{-(50/27)a}(\sinh a)^{25/27} D^{-5/9} \le 4\, D^{-5/54}$ for all $a > 0$ and $D = A + B$ with $B \in [0, 2]$:
- for $D \le 2$: $\sinh a = \sqrt{A(A+2)} \le \sqrt{D(D+2)} \le 2\sqrt{D}$ and $e^{-(50/27)a} \le 1$, giving $\le 2^{25/27} D^{25/54 - 30/54} < 2 D^{-5/54}$;
- for $2 < D \le 4$: $\sinh a \le \sqrt{24}$, $D^{-5/9} \le 2^{-25/54} D^{-5/54}$, giving $\le (2\sqrt{6})^{25/27} 2^{-25/54} D^{-5/54} < 4 D^{-5/54}$;
- for $D > 4$: $A \ge D - 2 > D/2$, so $e^a \ge \cosh a > D/2$ and $\sinh a \le e^a/2$, giving $\le 2^{-25/27} e^{-(25/27)a} D^{-5/9} \le (D/2)^{-25/27} 2^{-25/27} D^{-5/9} = D^{-40/27} < D^{-5/54}$.

*(Numerically, the exact global supremum is $1.378498$.)* Taking expectations under $\mathbb{P}$ (using $d\mathbb{P} = (M_0/M_t)\,d\mathbb{Q}$ and $M_0 = (\sinh a_0)^{-25/27} D_0^{5/9} \le d^{-25/27} (8 d^2)^{5/9} = 8^{5/9} d^{5/27}$) yields, for all $t > d^2$,
\[
\mathbb{E}_{\mathbb{P}}\!\left[|f_t'((1-d)W_t)|^{50/27}\right] \;\le\; 4\, M_0\, e^{-(10/27)t}\,\mathbb{E}_{\mathbb{Q}}[D_t^{-5/54}] \;=\; 4\, M_0\, g(t) \;\le\; C_1 \left(\frac{d^2}{t}\right)^{5/54}.
\]
(Note the exact cancellation $e^{-c_0 t} e^{(10/27)t} = 1$!) For $t \in [0, d^2]$, $|\partial_s \log|\tilde{f}_s'(z_0)|| \le \frac{2}{d} + \frac{2}{d^2} \le \frac{4}{d^2}$ deterministically, so $|f_t'((1-d)W_t)| \le e^4$. Hence for all $t \ge 0$ and $d \in (0, 1/4]$,
\[
\mathbb{E}_{\mathbb{P}}\!\left[|f_t'((1-d)W_t)|^{50/27}\right] \;\le\; C_2 \left(\frac{d^2}{t + d^2}\right)^{5/54}.
\]

**Step 4: Grid union bound, Brownian modulus, and dyadic interpolation.** Fix $d \in (0, 1/4]$, set $h_d := c_0 d^2 / \log(1/d)$ with $c_0 := 1/15360$, and let $t_k := k h_d$ for $k = 1, \dots, K_d := \lceil T/h_d \rceil$. By Markov's inequality with $\beta = 99/100$,
\[
\sum_{k=1}^{K_d} \mathbb{P}\!\left(d\,|f_{t_k}'((1-d)W_{t_k})| > d^{1/100}\right) \;\le\; C_2\, d^{(50/27)(99/100) + 5/27} \sum_{k=1}^{K_d} (k h_d + d^2)^{-5/54} \;\le\; C_3 T^{49/54} \log(1/d)\, d^{1/54},
\]
since $\frac{50}{27}\cdot\frac{99}{100} + \frac{5}{27} - 2 = \frac{1}{54} > 0$. Define the Brownian modulus event $\mathcal{M}_d := \{\sup_{0\le t\le T}\sup_{0\le u\le h_d} |\sqrt{6}(B_{t+u} - B_t)| \le d/16\}$. By `BR` eq. `\eqref{eq:bmodulus}` (with $v^2 = \frac{d^2}{6\cdot 256 h_d} = 10\log(1/d)$ and $\epsilon = 0.5$), $\mathbb{P}(\mathcal{M}_d^c) \le C_4 T \log(1/d)\, d^2$.

On $\mathcal{M}_d$, for any $t \in [0, T]$ choose $t_k \in \{0, h_d, \dots, K_d h_d\}$ with $u := t - t_k \in [0, h_d]$. Factor $f_t = f_{t_k} \circ \tilde{h}_u$, where $\tilde{h}_s$ solves the backward radial Loewner ODE driven by $W(t - s)$. Put $z_0 := (1-d)W_t$, $z_s := \tilde{h}_s(z_0)$. Because $|z_s| \le 1 - d$ for all $s \in [0, u]$, we have $|z_s - W(t-s)| \ge d$, so $|\partial_s z_s| \le 2/d$ and $|\partial_s\log|\tilde{h}_s'(z_0)|| \le 4/d^2$. Hence $|z_u - z_0| \le 2 h_d/d \le d/16$, $|\tilde{h}_u'(z_0)| \le e^{4 h_d/d^2} \le 2$, and $|z_u - (1-d)W_{t_k}| \le d/16 + d/16 = d/8$. By Koebe's distortion theorem on $B((1-d)W_{t_k}, d) \subset \mathbb{D}$, $|f_{t_k}'(z_u)| \le \frac{1 + 1/8}{(1 - 1/8)^3} |f_{t_k}'((1-d)W_{t_k})| < 2 |f_{t_k}'((1-d)W_{t_k})|$. The chain rule gives $d|f_t'((1-d)W_t)| \le 4 d|f_{t_k}'((1-d)W_{t_k})| \le 4 d^{1/100}$ (and for $t_k = 0$, $d|\tilde{h}_u'(z_0)| \le 2d \le 4 d^{1/100}$).

Finally, apply this to $d_m := 2^{-m}$ for all $m \ge m_*$ (where $d_{m_*} \le d_* < 2 d_{m_*}$). For any $d \in [d_{m+1}, d_m]$, Koebe's distortion theorem on $B((1-d_m)W_t, d_m) \subset \mathbb{D}$ gives $|f_t'((1-d)W_t)| \le \frac{1+1/2}{(1-1/2)^3} |f_t'((1-d_m)W_t)| = 12 |f_t'((1-d_m)W_t)|$, so
\[
d\,|f_t'((1-d)W_t)| \;\le\; 12 d_m\,|f_t'((1-d_m)W_t)| \;\le\; 48 d_m^{1/100} \;\le\; 48 \cdot 2^{1/100} d^{1/100} \;<\; 50\, d^{1/100}.
\]
Summing the exceptional probabilities over $m \ge m_*$ gives $\le C_5(T) \log(1/d_*)\, d_*^{1/54} \le C_{\mathrm{der}}(T)\, d_*^{1/60}$. $\square$

---

## 7. Capacity-Parametrized Convergence on $[0, T]$ and Transfer to $\alpha$-Hölder Domains

**Proof of Parts (1) and (2) of the Main Theorem.** Fix $T \ge 1$, $R > 0$, $R_1 < \infty$. Under the coupling of Theorem 5.4, with probability $\ge 1 - n^{-r_0}$,
\[
\sup_{t \in [0, T]} |W^n(t) - W(t)| \;\le\; \sup_{t \in [0, T]} |\xi^n(t) - \sqrt{6} B(t)| \;\le\; n^{-r_0} =: \epsilon_n.
\]
Apply Viklund's radial Loewner comparison (`arXiv:1205.5734`, Lemma 3.4 / `dec3.2`, in the refined form recorded in `BR` Lemma `Vmain`, `RateOfConvergence.tex` line 1372, with $\mathbb{D}$-Loewner pairs $(\tilde{f}^n, W^n)$ and $(f, W)$):
- $\beta := 99/100$, $L := 2 > 1 + \beta$ (and $\rho_0 = 1$ for $X = \mathbb{D}$ in Viklund eq. (22)), $p := 1/4 \in (0, 1/2)$, so $d_* := \epsilon_n^{1/4} = n^{-r_0/4}$, $p(1-\beta) = 1/400$, $1 - Lp = 1/2$, and $\bar{\delta}_n := C_0 \max\{\epsilon_n^{1/400}, \epsilon_n^{1/2}\} = C_0 n^{-r_0/400}$;
- by Theorem 6.1, $\sup_{t\in[0,T]} d|f_t'((1-d)W_t)| \le 50 d^{1/100}$ for all $d \le d_*$ outside probability $\le C_{\mathrm{der}}(T) n^{-r_0/240}$;
- by Proposition 2.1 and the radial transfer of the tip structure modulus (`BR` Appendix 7, lines 2274–2282; Corollary `cor:tip`), taking $r_{\mathrm{tip}} := p_\star = 1/4$, the tip modulus of $\tilde{\gamma}^n$ on $[0, T]$ satisfies $\eta_{\mathrm{tip}}^{(n)}(\bar{\delta}_n) \le \bar{\delta}_n^{1/4}$ outside probability $\le C(T)\bar{\delta}_n^{c_{\mathrm{tip}}}$ (with absolute $c_{\mathrm{tip}} > 0$ depending only on $M_{\mathrm{KS}}$).

On the intersection of these three events (for $n \ge N_{\mathbb{D}}(T, R, R_1)$), Viklund's Lemma 3.4 yields
\[
\sup_{t \in [0, T]} |\tilde{\gamma}^n(t) - \tilde{\gamma}(t)| \;\le\; c''(T)\, \epsilon_n^{r_{\mathrm{tip}} \cdot p(1-\beta)} \;=\; c''(T)\, n^{-r_0 / 1600}.
\]
Choosing any absolute $u_{\mathbb{D}} \in \big(0,\, \min\{r_0/1600,\, r_0/240,\, c_{\mathrm{tip}} r_0/400\}\big)$ and absorbing constants into $N_{\mathbb{D}}(T, R, R_1)$ proves **Part (1)**.

For **Part (2)**, assume $\psi : \mathbb{D} \to \Omega$ extends to an $\alpha$-Hölder map on $\overline{\mathbb{D}}$ ($0 < \alpha \le 1$). Put $\psi^n := (\mathfrak{p}^n)^{-1} : (\mathbb{D}; -1, 0) \to (\Omega^n; a^n, b^n)$. By `BR` Appendix 7 (`lem:discreteCradRad` and the radial normalization bound immediately after it, `RateOfConvergence.tex` lines 2296–2300, together with `BR` Lemma `lem:discrete`), $\sup_{z \in \mathbb{D}} |\psi(z) - \psi^n(z)| \le n^{-\beta_{\mathrm{map}}}$ with $\beta_{\mathrm{map}} := \alpha^2/100$ for all $n \ge N(R, R_1, \alpha, \|\psi\|_\alpha)$. Therefore, on the good event of Part (1),
\[
\sup_{t \in [0, T]} |\gamma^n(t) - \gamma(t)| \;\le\; \sup_{t\in[0,T]} |\psi^n(\tilde{\gamma}^n(t)) - \psi(\tilde{\gamma}^n(t))| + \|\psi\|_\alpha \sup_{t\in[0,T]} |\tilde{\gamma}^n(t) - \tilde{\gamma}(t)|^\alpha \;\le\; n^{-\beta_{\mathrm{map}}} + \|\psi\|_\alpha n^{-\alpha u_{\mathbb{D}}}.
\]
Setting $\lambda := \frac{1}{2}\min\{\beta_{\mathrm{map}}, \alpha u_{\mathbb{D}}\}$ and increasing $N_\Omega$ proves **Part (2)**. $\square$

*(Remark: by Koebe's $1/4$ theorem, `arXiv:0710.0856` eq. `e.koebe`, $\operatorname{dist}(0, \widetilde{K}_t) \le e^{-t}$ for every radial Loewner chain. Thus for any fixed $\varepsilon > 0$, choosing $\delta_\varepsilon \in (0, 1)$ with $\psi(B(0, \delta_\varepsilon)) \subset B(b, \varepsilon/4)$ and $T := \max\{1, \log(2/\delta_\varepsilon)\}$, at time $t = T$ we have $\operatorname{dist}(0, \widetilde{K}_T) \le e^{-T} \le \delta_\varepsilon/2$, so $\gamma(T) \in B(b, \varepsilon/4)$ and — for $n$ large enough that $n^{-\beta_{\mathrm{map}}} < \varepsilon/8$ and $1/n < \varepsilon/8$ — also $\gamma^n(T) \in B(b^n, \varepsilon/2)$. Hence $\tau_{\varepsilon/2}, \tau_{\varepsilon/2}^n \le T$ **deterministically**!)*

---

## 8. Hitting-Time Continuity Lemma and Proof of Part (3) (Distance $d_{\mathcal{S}}$)

To convert $\sup_{t \in [0, T]} |\gamma^n(t) - \gamma(t)| \le n^{-\lambda}$ into a bound on $d_{\mathcal{S}}(\gamma^n|_{[0,\tau_\varepsilon^n]}, \gamma|_{[0,\tau_\varepsilon]})$, we prove a quantitative no-grazing estimate for continuum radial $\mathrm{SLE}_6$ across the circle $\partial B(b, \varepsilon)$.

### 8.1 Tilted Half-Plane and Shifted-Half-Plane 3-Arm Bounds

For a unit vector $\nu \in \partial\mathbb{D}$ and center $x \in \mathbb{C}$, write $H_{\nu, x} := \{y \in \mathbb{C} : \langle y - x, \nu \rangle \ge 0\}$. Let $\pi_{3, m}^{\nu}(r, R)$ denote the probability, under critical site percolation on $\mathbb{T}_{1/m}$, that there exist three site-disjoint arms of alternating colors `(Y, B, Y)` crossing $H_{\nu, 0} \cap A(0, r, R)$ from $\partial B(0, r)$ to $\partial B(0, R)$.

> **Lemma 8.1 (Uniform tilted half-plane and exterior-circle 3-arm upper bounds).**  
> 1. There exists an absolute constant $C_{\mathrm{HP}} < \infty$ such that for every unit vector $\nu \in \partial\mathbb{D}$ and all $10/m \le r \le R/4$,
>    \[
>    \pi_{3, m}^\nu(r, R) \;\le\; C_{\mathrm{HP}}\left(\frac{r}{R}\right)^2.
>    \]
> 2. Fix $\varepsilon > 0$ and $C_1' := C_{\mathrm{HP}} \cdot 4$, and pick an absolute constant $K_{\mathrm{ann}} \ge 10$ such that $4 C_{\mathrm{HP}} / (K_{\mathrm{ann}} - 1)^2 \le K_{\mathrm{ann}}^{-1.8}$. Then for all $\eta \in (0, 2\varepsilon / K_{\mathrm{ann}}^2]$, all $\delta \in (0, \eta/100]$, all $z_0 \in \partial B(b, \varepsilon + 3\delta)$, all $12\delta \le r < R \le \eta/8$, and all $m \ge 10/\delta$, the probability that there exist three site-disjoint alternating arms crossing $H^+_{\mathrm{ext}} \cap A(z_0, r, R)$ (where $H^+_{\mathrm{ext}} := \{w \in \mathbb{C} : |w - b| > \varepsilon - 3\delta\}$) is at most
>    \[
>    C_{\mathrm{ext}}\left(\frac{r}{R}\right)^{1.8}, \qquad C_{\mathrm{ext}} := K_{\mathrm{ann}}^{1.8}.
>    \]

**Proof.**  
*(1)* This is the orientation-uniform version of the half-plane 3-arm bound in Werner (`arXiv:0710.0856`, §4 exercise `Three-arm exponent in the half-plane` and §14 line 2342) and Du–Gao–Li–Zhuang (`arXiv:2205.15901`, `lem:H-sep` and `appendix.tex` line 17). If $r \in (R/16, R/4]$ the bound holds trivially by taking $C_{\mathrm{HP}} \ge 256$; if $r \in [10/m, 150/m]$, then either $R \le 2400/m$ (trivial, $(r/R)^2 \ge 240^{-2}$) or $R > 2400/m$ (in which case monotonicity gives $\pi_{3,m}^\nu(r, R) \le \pi_{3,m}^\nu(150/m, R) \le C_{\mathrm{HP}}'(150/(mR))^2 \le 225 C_{\mathrm{HP}}'(r/R)^2$). Thus assume $150/m \le r \le R/16$ (so $2r \ge 300/m = 100j/m$ with $j = 3$, matching `DGLZ` `lem:H-sep` verbatim). Pack $\ge c (R/r)^2$ points $c_k \in B(0, R/4) \cap \{y : \langle y, \nu\rangle \ge 3r\}$ whose balls $B(c_k, 3r)$ are pairwise disjoint (all contained in $B(0, 7R/16) \cap H_{\nu, 0} \subset B(0, R/2) \cap H_{\nu, 0}$). For each $k$, let $G_k$ be the event that there exists a blue cluster $C$ of $\omega|_{B(0, R)\cap H_{\nu, 0}}$ intersecting $B(c_k, 3r)$ and reaching $\partial B(0, R)$ whose unique $\nu$-lowest vertex (minimizing $\langle y, \nu\rangle$, tie-broken lexicographically) lies in $B(c_k, 3r)$. Because each cluster has at most one unique $\nu$-lowest vertex and the balls $B(c_k, 3r)$ are disjoint, $\sum_k \mathbb{P}(G_k)$ is at most the expected number of distinct blue clusters of $\omega|_{B(0, R)\cap H_{\nu, 0}}$ crossing $A(0, R/2, R) \cap H_{\nu, 0}$, which is bounded by an absolute constant $C_{\mathrm{BK}} < \infty$ via the BK inequality and RSW (`arXiv:0710.0856`, §4 `Five-arm exponent`, item 1(a)).

Conversely, consider the 3-arm event in $H_{\nu, c_k} \cap A(c_k, 2r, 2R)$ (which reaches $\partial B(0, R)$ since $B(0, R) \subset B(c_k, 2R)$). Rotate coordinates temporarily so $c_k = (0, 0)$ and $\nu = (0, 1)$, so $B(0, 2r) \subset H_{\nu, 0}$ strictly (since $\langle c_k, \nu\rangle \ge 3r$). Explore the three alternating arms $(Y_1, B, Y_2)$ inward from $\partial B(0, 2R)$ to $\partial B(0, 2r)$, leaving $B(0, 2r)$ unrevealed. By the half-plane separation lemma (`arXiv:2205.15901`, `lem:H-sep`, whose proof uses only RSW, FKG, and independence — hence holds uniformly in all orientations $\nu \in \partial\mathbb{D}$ on $\mathbb{T}_{1/m}$, since any tilted $2:1$ rectangle is covered by $O(1)$ lattice-aligned rectangles), with conditional probability $\ge c_{\mathrm{sep}} > 0$ the three arms land on $\partial B(0, 2r)$ in the separated upper-semicircle arcs $\arg \in [11\pi/16, 13\pi/16]$ ($Y_1$), $[7\pi/16, 9\pi/16]$ ($B$), and $[3\pi/16, 5\pi/16]$ ($Y_2$). Inside the unrevealed disk $B(0, 2r)$, prescribe two disjoint regions:
- a **yellow U-shaped corridor** $\mathcal{U}_Y \subset B(0, 1.9r)$ connecting the $Y_1$-landing wedge $\{r' \in [1.6r, 2r],\, \arg \in [11\pi/16, 13\pi/16]\}$ via the left vertical strip $[-1.25r, -0.95r]\times[-1.30r, 1.25r]$, the bottom bar $[-1.25r, 1.25r]\times[-1.30r, -1.00r]$ (note $\sqrt{1.25^2 + 1.30^2} = 1.803 < 2$), and the right vertical strip $[0.95r, 1.25r]\times[-1.30r, 1.25r]$ to the $Y_2$-landing wedge $\{r' \in [1.6r, 2r],\, \arg \in [3\pi/16, 5\pi/16]\}$;
- a **blue central prong** $\mathcal{U}_B := [-0.25r, 0.25r]\times[-0.85r, 1.98r] \cap B(0, 2r)$ descending from the $B$-landing wedge to the bottom box $[-0.25r, 0.25r]\times[-0.85r, -0.55r] \subset \{y \in (-r, -r/2)\}$.

Since $\mathcal{U}_Y$ and $\mathcal{U}_B$ are separated by Euclidean gap at least $0.15r \ge 22/m$, their site configurations are independent. By RSW and FKG, with conditional probability $\ge c_{\mathrm{tube}} > 0$ (absolute), $\mathcal{U}_Y$ carries a yellow path $\beta_Y$ joining $Y_1$ to $Y_2$ underneath $\mathcal{U}_B$ while $\mathcal{U}_B$ carries a blue path $\beta_B$ joining $B$ into $\{y \in (-r, -r/2)\}$. Now the blue cluster $C$ of $B$ in $B(0, R) \cap H_{\nu, 0}$ contains a vertex with $y < -r/2 < 0$ (along $\beta_B$); on the other hand, $Y_1 \cup \beta_Y \cup Y_2$ separates $\mathcal{U}_B$ from the region $\{y < 0\} \setminus B(0, 2r)$ inside $H_{\nu, c_k} \cup B(0, 2r)$, so every vertex of $C$ outside $B(c_k, 2r)$ lies in $H_{\nu, c_k} = \{y \ge 0\}$. Therefore the unique $\nu$-lowest vertex of $C$ in $B(0, R) \cap H_{\nu, 0}$ lies strictly inside $B(c_k, 2r) \subset B(c_k, 3r)$. Hence $\mathbb{P}(G_k) \ge c_{\mathrm{sep}} c_{\mathrm{tube}} \pi_{3, m}^\nu(2r, 2R)$, and summing over $k$ yields $\pi_{3, m}^\nu(2r, 2R) \le C_{\mathrm{HP}} (r/R)^2$. (Replacing $2r$ by $r$ adjusts $C_{\mathrm{HP}}$ by $4$.)

*(2)* Let $r_s := K_{\mathrm{ann}}^s r$ for $s = 0, 1, \dots, L - 1$, where $L := \lfloor \log_{K_{\mathrm{ann}}}(R/r)\rfloor$ (if $L = 0$, $C_{\mathrm{ext}}(r/R)^{1.8} \ge 1$ holds trivially; for $L \ge 1$, note $12\delta K_{\mathrm{ann}} \le K_{\mathrm{ann}} r \le R \le \eta/8$). Rotate and translate coordinates so $z_0 = (0, 0)$ and $b = (0, -(\varepsilon + 3\delta))$. For any $(x, y) \in H^+_{\mathrm{ext}} \cap B(0, K_{\mathrm{ann}} r_s)$ (noting $K_{\mathrm{ann}} r_s \le \eta/8 \le \varepsilon/8$ and $3\delta \le \varepsilon/2$),
\[
y + \varepsilon + 3\delta > \sqrt{(\varepsilon - 3\delta)^2 - x^2} \ge (\varepsilon - 3\delta)\!\left(1 - \frac{x^2}{(\varepsilon - 3\delta)^2}\right) \ge \varepsilon - 3\delta - \frac{2 x^2}{\varepsilon},
\]
so $y > -6\delta - \frac{2 K_{\mathrm{ann}}^2 r_s^2}{\varepsilon}$. Set $c_s := (0, -6\delta - \frac{2 K_{\mathrm{ann}}^2 r_s^2}{\varepsilon})$ and let $\nu := (0, 1)$. Since $r_s \ge 12\delta$ and $r_s \le \eta/8 \le \varepsilon/(4 K_{\mathrm{ann}}^2)$, we have $|c_s| \le r_s/2 + r_s/2 = r_s$. Therefore:
- $H^+_{\mathrm{ext}} \cap B(0, K_{\mathrm{ann}} r_s) \subset H_{\nu, c_s}$;
- $\overline{B(0, r_s)} \subset \overline{B(c_s, 2 r_s)}$ and $B(c_s, (K_{\mathrm{ann}} - 1) r_s) \subset B(0, K_{\mathrm{ann}} r_s)$.

Hence three alternating arms crossing $H^+_{\mathrm{ext}} \cap A(0, r_s, K_{\mathrm{ann}} r_s)$ contain three alternating arms crossing the **genuine** half-plane annulus $H_{\nu, c_s} \cap A(c_s, 2 r_s, (K_{\mathrm{ann}} - 1) r_s)$. By part (1) and the choice of $K_{\mathrm{ann}}$, this event has probability $\le 4 C_{\mathrm{HP}}/(K_{\mathrm{ann}} - 1)^2 \le K_{\mathrm{ann}}^{-1.8}$. Because the annuli $A(0, r_s, K_{\mathrm{ann}} r_s)$ ($s = 0, \dots, L - 1$) are pairwise disjoint, independence yields probability $\le K_{\mathrm{ann}}^{-1.8 L} \le K_{\mathrm{ann}}^{1.8}(r/R)^{1.8}$. $\square$

### 8.2 Hitting-Time Continuity Lemma for Radial $\mathrm{SLE}_6$

> **Proposition 8.2 (No grazing / hitting-time continuity for radial $\mathrm{SLE}_6$).**  
> Let $\gamma$ be radial $\mathrm{SLE}_6$ from $a$ to $b$ in a bounded simply connected domain $\Omega$ with $\operatorname{Crad}(\mathfrak{p}) > R$, $\operatorname{diam}(\Omega) \le R_1$, and $\psi = \mathfrak{p}^{-1} : \mathbb{D} \to \Omega$ extending to an $\alpha$-Hölder map on $\overline{\mathbb{D}}$ for some $\alpha \in (0, 1]$, and fix $0 < \varepsilon < \operatorname{dist}(b, \partial\Omega)$. Then there exists a constant $C_{\mathrm{hit}} = C_{\mathrm{hit}}(\Omega, a, b, \varepsilon) < \infty$ such that for all sufficiently small $\delta > 0$,
> \[
> \mathbb{P}\!\left(\operatorname{diam}\!\big(\gamma[\tau_{\varepsilon + 2\delta},\, \tau_{\varepsilon - \delta}]\big) > \delta^{1/6}\right) \;\le\; C_{\mathrm{hit}}\, \delta^{1/5}.
> \]

**Proof.** Set $\eta := \delta^{1/6}$, and assume $\delta$ is small enough that $\eta/8 < \min\{\varepsilon/4,\, \operatorname{dist}(\partial B(b, \varepsilon), \partial\Omega)/2,\, 2\varepsilon/K_{\mathrm{ann}}^2\}$ and $100\delta < \eta/8$. Let $T_\varepsilon := \max\{1, \log(8 R_1 / \varepsilon)\}$; by Koebe's $1/4$ theorem (`arXiv:0710.0856` eq. `e.koebe`), $\tau_{\varepsilon - 2\delta} \le T_\varepsilon$ deterministically.

Let $\gamma^{(m)}$ be Werner's discrete radial exploration in an inner $1/m$-approximation $\Omega^m$ of $(\Omega, a, b)$ (with $m \to \infty$ for fixed $\delta, \eta, \varepsilon$). By Part (2) of the Main Theorem (since $\psi$ extends $\alpha$-Hölder on $\overline{\mathbb{D}}$), $\gamma^{(m)} \Rightarrow \gamma$ in $C([0, T_\varepsilon], \mathbb{C})$. By the Portmanteau theorem (if $\|\gamma^{(m)} - \gamma\|_\infty < \delta/2$ on $[0, T_\varepsilon]$ and $|b^{(m)} - b| < \delta/2$, then $|\gamma^{(m)}(t) - b^{(m)}| \in (|\gamma(t) - b| - \delta,\, |\gamma(t) - b| + \delta)$ for all $t \in [0, T_\varepsilon]$, so $\tau_{\varepsilon+3\delta}^{(m)} \le \tau_{\varepsilon+2\delta}$ and $\tau_{\varepsilon-2\delta}^{(m)} \ge \tau_{\varepsilon-\delta}$),
\[
\mathbb{P}\!\left(\operatorname{diam}\!\big(\gamma[\tau_{\varepsilon + 2\delta},\, \tau_{\varepsilon - \delta}]\big) > \eta\right) \;\le\; \liminf_{m\to\infty} \mathbb{P}\!\left(\operatorname{diam}\!\big(\gamma^{(m)}[\tau_{\varepsilon + 3\delta}^{(m)},\, \tau_{\varepsilon - 2\delta}^{(m)}]\big) > \frac{\eta}{2}\right).
\]
Fix $m$ sufficiently large that $1/m \ll \delta/10$ and $\mathbb{P}(K^{(m)} > K_0,\; \tau_{\varepsilon - 2\delta}^{(m)} \le T_\varepsilon) \le \delta^{10}$, where $K^{(m)}$ is the number of disconnection resets of $\gamma^{(m)}$ before $T_\varepsilon$ and $K_0 := \lceil C_{\mathrm{disc}}\sqrt{T_\varepsilon \log(1/\delta)} \rceil$ (by Theorem 5.4 and Lemma 5.3, this holds for all sufficiently large $m$!).

If $\operatorname{diam}(\gamma^{(m)}[\tau_{\varepsilon+3\delta}^{(m)}, \tau_{\varepsilon-2\delta}^{(m)}]) > \eta/2$, cover the circle $\partial B(b, \varepsilon + 3\delta)$ by $N \le \lceil 4\pi\varepsilon / \delta\rceil$ points $z_1, \dots, z_N$. Then for some $j \in \{1, \dots, N\}$, the event $\mathcal{E}_j$ occurs: $\gamma^{(m)}$ enters $\overline{B(z_j, \delta)}$ at $t_1 := \tau_{\varepsilon + 3\delta}^{(m)}$ and subsequently exits $B(z_j, \eta/8)$ at some time $t_2 \in (t_1, \tau_{\varepsilon - 2\delta}^{(m)})$ without ever entering $B(b, \varepsilon - 2\delta)$. (Note that all hexagons adjacent to $\gamma^{(m)}[0, t_2]$ stay inside $H^+_{\mathrm{ext}} := \{w : |w - b| > \varepsilon - 3\delta\}$ since $1/m \ll \delta$.)

Fix one $z_j$, let $\tau_0 = 0 < \tau_1 < \cdots$ be the disconnection reset times of $\gamma^{(m)}$ with active components $\Omega_{\tau_i}^m$, and define
\[
R_i := \min\!\left\{\frac{\eta}{8},\; \operatorname{dist}\big(z_j,\, \partial\Omega_{\tau_i}^m\big)\right\}, \qquad
\widetilde{X}_i := \log_2 \frac{\eta/8}{R_i \vee 6\delta} \in \left[0, \log_2\!\frac{\eta}{48\delta}\right].
\]
Note that $R_0 = \eta/8$ and $\widetilde{X}_0 = 0$ because $\operatorname{dist}(z_j, \partial\Omega) > \eta/8$. Furthermore, whenever $\tau_i < t_1$, we have $B(b, \varepsilon + 3\delta) \subset \Omega_{\tau_i}^m$, so $B(z_j, R_i)$ intersects $\Omega_{\tau_i}^m$ and misses $\partial\Omega_{\tau_i}^m$, hence **$B(z_j, R_i) \subset \Omega_{\tau_i}^m$**!

**Topological 3-arm extraction claim.** Let $D \subset \Omega$ be a simply connected domain, $B(z_j, R') \subset D$ with $r < R'/2$, and let $\alpha_1, \alpha_2$ be two vertex-disjoint simple dual-lattice paths in $H^+_{\mathrm{ext}} \cap A(z_j, 2r, R')$ crossing from $\partial B(z_j, 2r)$ to $\partial B(z_j, R')$, each separating blue and yellow hexagons of a single i.i.d. percolation configuration $\omega$ on $D$. Then $\omega$ contains **three site-disjoint alternating arms** `(Y, B, Y)` or `(B, Y, B)` crossing $H^+_{\mathrm{ext}} \cap A(z_j, 2r, R')$.  
*(Proof of claim: $H^+_{\mathrm{ext}} \cap A(z_j, 2r, R')$ is a topological rectangle with inner and outer arcs opposite each other. Choose two adjacent crossings $\alpha_1, \alpha_2'$ from the collection so that the middle vertical strip $S_2$ between them contains no edge of either path; let $S_1$ and $S_3$ be the disjoint strips left of $\alpha_1$ and right of $\alpha_2'$. Let $c_1 \in \{B, Y\}$ be the color of the hexagon chain hugging $\alpha_1$ inside $S_1$ (so $\bar{c}_1$ hugs $\alpha_1$ inside $S_2$), and let $c_2$ be the color hugging $\alpha_2'$ inside $S_2$ (so $\bar{c}_2$ hugs $\alpha_2'$ inside $S_3$). If $c_2 = \bar{c}_1$, the chains $(c_1 \text{ in } S_1,\, \bar{c}_1 \text{ in } S_2,\, c_1 \text{ in } S_3)$ are 3 site-disjoint alternating arms in pairwise disjoint strips (since $\alpha_1, \alpha_2'$ are vertex-disjoint on the 3-regular hexagonal lattice). If $c_2 = c_1$, the chains $(c_1 \text{ in } S_1,\, \bar{c}_1 \text{ in } S_2,\, c_1 \text{ in } S_2,\, \bar{c}_1 \text{ in } S_3)$ are 4 site-disjoint alternating arms — $\bar{c}_1$ and $c_1$ in $S_2$ have opposite colors, and $\bar{c}_1$ in $S_2$ separates $c_1$ in $S_1$ from $c_1$ in $S_2$ — so dropping the fourth yields 3!)*

**Step A: Exponential moment recursion for $\widetilde{X}_i$.** Fix $i \ge 0$ and condition on $\mathcal{F}_{\tau_i}^m$ on the event $\{\tau_i < t_1,\; R_i > 6\delta\}$. For any $r \in [6\delta, R_i/4]$, if $\{R_{i+1} \le r,\; \tau_{i+1} \le t_1\}$ occurs, then there is a point $p \in \partial\Omega_{\tau_{i+1}}^m \cap \overline{B(z_j, r)}$. Since $B(z_j, R_i) \subset \Omega_{\tau_i}^m$, $p$ lies on the new boundary component $L_{i+1} := \partial\Omega_{\tau_{i+1}}^m \setminus \partial\Omega_{\tau_i}^m \subset \gamma^{(m)}[\tau_i, \tau_{i+1}]$, which is either a simple closed loop surrounding $b \notin B(z_j, R_i)$ or a crosscut with both endpoints on $\partial\Omega_{\tau_i}^m$ outside $B(z_j, R_i)$. Since $\tau_{i+1} \le t_1$, $L_{i+1}$ stays in $H^+_{\mathrm{ext}}$, and following $L_{i+1}$ in both directions from $p$ to $\partial B(z_j, R_i)$ yields two vertex-disjoint simple dual-lattice crossings of $H^+_{\mathrm{ext}} \cap A(z_j, 2r, R_i)$ inside $\Omega_{\tau_i}^m$ (all hexagons in $B(z_j, R_i) \subset \Omega_{\tau_i}^m$ are unrevealed i.i.d. at $\tau_i$!). By the claim and Lemma 8.1(2) (color-summing a factor of $2$ for `(Y,B,Y)` vs `(B,Y,B)`),
\[
\mathbb{P}\big(R_{i+1} \le r,\; \tau_{i+1} \le t_1 \;\big|\; \mathcal{F}_{\tau_i}^m\big) \;\le\; 2 C_{\mathrm{ext}}\left(\frac{2r}{R_i}\right)^{1.8} \qquad \forall\, r \in [6\delta, R_i/4].
\]
(Notice $2r \ge 12\delta$, matching Lemma 8.1(2)!) For $r \in (R_i/4, R_i]$ the bound holds trivially by increasing the prefactor to $C_1 := \max\{2 C_{\mathrm{ext}} 2^{1.8},\, 4^{1.8}\}$. Since $\widetilde{X}_{i+1} - \widetilde{X}_i \le k$ whenever $R_{i+1} \ge 2^{-k} R_i$, summing over $k \ge 1$ gives
\[
\mathbb{E}\!\left[2^{1.5\widetilde{X}_{i+1}}\mathbf{1}_{\tau_{i+1} \le t_1} \;\middle|\; \mathcal{F}_{\tau_i}^m\right] \;\le\; 2^{1.5\widetilde{X}_i}\!\left(1 + \sum_{k=1}^\infty 2^{1.5 k} \cdot C_1 2^{-1.8(k-1)}\right) \;=:\; M\, 2^{1.5\widetilde{X}_i},
\]
where $M \ge 2$ is an **absolute constant** (independent of $m, \delta, \eta, \varepsilon, i, z_j$). (On $\{R_i \le 6\delta\}$, $\widetilde{X}_{i+1} = \widetilde{X}_i$, so the inequality holds since $M \ge 2$.) By induction, $\mathbb{E}[2^{1.5\widetilde{X}_i}\mathbf{1}_{\tau_i \le t_1}] \le M^i$ for all $i \ge 0$ (hence also $\mathbb{E}[2^{1.5\widetilde{X}_i}\mathbf{1}_{\tau_i < t_1}] \le M^i$).

**Step B: Bounding $\mathcal{E}_j$ on $\{K^{(m)} \le K_0\}$.** Let $k$ be the unique index with $\tau_k < t_1 \le \tau_{k+1}$. (If $t_1 = \tau_k$, then $R_k \le \delta < 6\delta$, covered by Case 1 below.)
- **Case 1:** $R_i \le 6\delta$ for some $i \le K_0$ with $\tau_i \le t_1$. By Markov's inequality (noting $R_i \le 6\delta \iff \widetilde{X}_i = \log_2(\eta/(48\delta))$ and $\sum_{i=0}^{K_0} M^i \le 2 M^{K_0}$ since $M \ge 2$),
  \[
  \mathbb{P}\!\left(\exists\, i \le K_0 : \tau_i \le t_1,\; R_i \le 6\delta\right) \;\le\; \sum_{i=0}^{K_0} \left(\frac{48\delta}{\eta}\right)^{1.5} \mathbb{E}[2^{1.5\widetilde{X}_i}\mathbf{1}_{\tau_i \le t_1}] \;\le\; 2 M^{K_0}\left(\frac{48\delta}{\eta}\right)^{1.5}.
  \]
- **Case 2:** $R_k > 6\delta$ and $\mathcal{E}_j$ occurs. Condition on $\mathcal{F}_{\tau_k}^m$; then $B(z_j, R_k) \subset \Omega_{\tau_k}^m$ is unrevealed i.i.d. Let $t_0 \in (\tau_k, t_1)$ be the last visit to $\partial B(z_j, R_k)$ before $t_1$ (exists since $\gamma^{(m)}(\tau_k) \notin B(z_j, R_k)$). Let $t_2' \in (t_1, t_2]$ be the first visit to $\partial B(z_j, R_k)$ after $t_1$ (exists since $R_k \le \eta/8$).
  - *Subcase 2a:* $\tau_{k+1} \ge t_2'$. Then $\gamma^{(m)}[t_0, t_1]$ and $\gamma^{(m)}[t_1, t_2']$ are two vertex-disjoint dual-lattice crossings of $H^+_{\mathrm{ext}} \cap A(z_j, 12\delta, R_k)$ in the single configuration $\omega_{\tau_k}$ (if $R_k \le 24\delta$ the bound $\le 1$ is trivial). By the claim and Lemma 8.1(2), the conditional probability is $\le 2 C_{\mathrm{ext}}(12\delta / R_k)^{1.8}$.
  - *Subcase 2b:* $\tau_{k+1} \in (t_1, t_2')$. Then $\gamma^{(m)}$ forms a new boundary arc $L_{k+1} = \gamma^{(m)}[s_1, \tau_{k+1}]$ (either a monochromatic loop around $b$ closing at a hexagon $h_q \subset \Omega_{\tau_k}^m$, or a crosscut terminating at a boundary point $h_q \in \partial\Omega_{\tau_k}^m$). Set $s := \operatorname{dist}(z_j, h_q) \ge 0$; note that in the crosscut case $h_q \in \partial\Omega_{\tau_k}^m$ automatically forces $s \ge \operatorname{dist}(z_j, \partial\Omega_{\tau_k}^m) \ge R_k$. (Also $L_{k+1}$ stays in $H^+_{\mathrm{ext}}$ because $\tau_{k+1} < t_2 < \tau_{\varepsilon - 2\delta}^{(m)}$.)
    - If $s \le 32\delta$: $L_{k+1}$ is a closed loop passing through $B(z_j, 33\delta)$ and enclosing $b \notin B(z_j, R_k)$, giving two crossings of $H^+_{\mathrm{ext}} \cap A(z_j, 66\delta, R_k)$ (prob. $\le 2 C_{\mathrm{ext}}(66\delta / R_k)^{1.8}$; trivial if $R_k \le 66\delta$).
    - If $s \ge R_k/8$ (which includes the crosscut case $s \ge R_k$): if $s_1 < t_1$, the two sub-arcs $\gamma^{(m)}[s_1, t_1]$ and $\gamma^{(m)}[t_1, \tau_{k+1}]$ cross $H^+_{\mathrm{ext}} \cap A(z_j, 12\delta, R_k/16)$ (since both $s_1$ and $\tau_{k+1}$ lie at distance $\ge R_k/8 - 1/m > R_k/16$ from $z_j$); if $s_1 \ge t_1$, the two sub-arcs $\gamma^{(m)}[t_0, t_1]$ and $\gamma^{(m)}[t_1, s_1]$ cross $H^+_{\mathrm{ext}} \cap A(z_j, 12\delta, R_k/16)$ (since $\gamma^{(m)}(t_0) \in \partial B(z_j, R_k)$ and $\gamma^{(m)}(s_1)$ touches $h_q$ at distance $> R_k/16$). In both cases, prob. $\le 2 C_{\mathrm{ext}}(192\delta / R_k)^{1.8}$.
    - If $s \in (32\delta, R_k/8)$: $L_{k+1}$ is a closed loop, and choosing the unique integer $\ell \ge 5$ with $s \in [2^\ell\delta, 2^{\ell+1}\delta]$, the inner annulus $A_{\mathrm{in}} := H^+_{\mathrm{ext}} \cap A(z_j, 12\delta, 2^{\ell-1}\delta)$ and the outer annulus $A_{\mathrm{out}} := H^+_{\mathrm{ext}} \cap A(z_j, 2^{\ell+2}\delta, R_k)$ are non-empty, valid for Lemma 8.1(2), and **completely disjoint** (since $12\delta < 2^{\ell-1}\delta \le s/2 < 2s \le 2^{\ell+2}\delta < R_k$). For $A_{\mathrm{in}}$: if $s_1 < t_1$, then $\gamma^{(m)}[s_1, t_1]$ and $\gamma^{(m)}[t_1, \tau_{k+1}]$ both join $t_1 \in \overline{B(z_j, \delta)}$ to $h_q \notin B(z_j, s/2)$ and thus cross $A_{\mathrm{in}}$; if $s_1 \ge t_1$, then $\gamma^{(m)}[t_0, t_1]$ and $\gamma^{(m)}[t_1, s_1]$ join $t_1$ to $\partial B(z_j, R_k)$ and $h_q$ respectively and thus cross $A_{\mathrm{in}}$. Meanwhile, for $A_{\mathrm{out}}$, $L_{k+1}$ passes through $h_q \subset B(z_j, 2^{\ell+2}\delta)$ and encloses $b \notin B(z_j, R_k)$, giving two vertex-disjoint crossings of $A_{\mathrm{out}}$. By **independence** and Lemma 8.1(2), summing over all $\ell \ge 5$ with $2^{\ell+2}\delta < R_k$ (at most $\log_2(R_k/\delta)$ terms) gives conditional probability at most
      \[
      \sum_{\ell} 2 C_{\mathrm{ext}}\!\left(\frac{12\delta}{2^{\ell-1}\delta}\right)^{1.8} \cdot 2 C_{\mathrm{ext}}\!\left(\frac{2^{\ell+2}\delta}{R_k}\right)^{1.8} \;=\; \sum_{\ell} 4 C_{\mathrm{ext}}^2 \cdot 96^{1.8}\left(\frac{\delta}{R_k}\right)^{1.8} \;\le\; C_2 \log\!\left(\frac{1}{\delta}\right)\left(\frac{\delta}{R_k}\right)^{1.8}.
      \]
  In all subcases, since $\delta / R_k \le 1$, we have $(\delta/R_k)^{1.8} \le (\delta/R_k)^{1.5} = (8\delta/\eta)^{1.5} 2^{1.5\widetilde{X}_k}$. Summing over $k = 0, \dots, K_0$ and using $\mathbb{E}[2^{1.5\widetilde{X}_k}\mathbf{1}_{\tau_k < t_1}] \le M^k$ yields
  \[
  \mathbb{P}(\text{Case 2},\; K^{(m)} \le K_0) \;\le\; C_3 \log(1/\delta)\, M^{K_0}\left(\frac{\delta}{\eta}\right)^{1.5}.
  \]

**Step C: Union bound over $z_1, \dots, z_N$.** Summing over all $N \le \lceil 4\pi\varepsilon/\delta\rceil$ points $z_j$ and adding $\mathbb{P}(K^{(m)} > K_0) \le \delta^{10}$ gives
\[
\mathbb{P}\!\left(\operatorname{diam}\!\big(\gamma^{(m)}[\tau_{\varepsilon+3\delta}^{(m)},\, \tau_{\varepsilon-2\delta}^{(m)}]\big) > \frac{\eta}{2}\right) \;\le\; \delta^{10} + C_4 \varepsilon \log(1/\delta)\, M^{C_{\mathrm{disc}}\sqrt{T_\varepsilon \log(1/\delta)}}\, \frac{\delta^{0.5}}{\eta^{1.5}}.
\]
Since $\eta = \delta^{1/6}$, we have $\delta^{0.5}/\eta^{1.5} = \delta^{0.25}$, while $M^{C_{\mathrm{disc}}\sqrt{T_\varepsilon \log(1/\delta)}} \log(1/\delta) \le C_5(\varepsilon, R_1) \delta^{-0.05}$ for all $\delta > 0$ (because $\sqrt{\log(1/\delta)} = o(\log(1/\delta))$!). Taking $m \to \infty$ completes the proof. $\square$

*(Remark: for the edge case $\tau_i = t_1$ in Step B, if $\gamma^{(m)}$ lands in $\overline{B(z_j, \delta)}$ right at a disconnection reset $\tau_k$, then $R_k \le \delta < 6\delta$, which is included in Case 1 because Step A's induction holds for all $\tau_i \le t_1$!)*

### 8.3 Completion of the Proof of Part (3) of the Main Theorem

Fix $0 < \varepsilon < \operatorname{dist}(b, \partial\Omega)$, choose $T = \max\{1, \log(2/\delta_\varepsilon)\}$ so $\tau_{\varepsilon/2}, \tau_{\varepsilon/2}^n \le T$ deterministically for all sufficiently large $n$, and let $\lambda > 0$ be the exponent from Part (2). Set $\delta := n^{-\lambda}$ and $\eta := \delta^{1/6} = n^{-\lambda/6}$. Take $n$ large enough that $1/n \le \delta$ and $\tau_{\varepsilon + 2\delta} > 0$ (i.e., $\varepsilon + 2\delta < \operatorname{dist}(a, b)$).

Consider the good event
\[
\mathcal{G}_{\mathrm{final}} := \left\{\sup_{t \in [0, T]} |\gamma^n(t) - \gamma(t)| \le \delta\right\} \cap \left\{\operatorname{diam}\!\big(\gamma[\tau_{\varepsilon + 2\delta},\, \tau_{\varepsilon - 2\delta}]\big) \le \eta\right\}.
\]
*(Applying Proposition 8.2 with $2\delta$ in place of $\delta$ gives failure probability $\le C_{\mathrm{hit}} (2\delta)^{1/5}$ for $\operatorname{diam}(\gamma[\tau_{\varepsilon+4\delta}, \tau_{\varepsilon-2\delta}]) \le (2\delta)^{1/6}$; adjusting constants slightly, replace $\varepsilon + 2\delta$ by $\varepsilon + 4\delta$ below!)*

On $\mathcal{G}_{\mathrm{final}}$ (with $|b^n - b| \le 1/n \le \delta$):
1. For all $t < \tau_{\varepsilon + 2\delta}$, $|\gamma(t) - b| > \varepsilon + 2\delta$, hence $|\gamma^n(t) - b^n| \ge |\gamma(t) - b| - |\gamma^n(t) - \gamma(t)| - |b^n - b| > \varepsilon$. Thus $\tau_\varepsilon^n \ge \tau_{\varepsilon + 2\delta} > \tau_{\varepsilon + 4\delta}$.
2. At $t = \tau_{\varepsilon - 2\delta}$, $|\gamma(t) - b| = \varepsilon - 2\delta$, hence $|\gamma^n(t) - b^n| \le \varepsilon - 2\delta + \delta + \delta = \varepsilon$. Thus $\tau_\varepsilon^n \le \tau_{\varepsilon - 2\delta}$.
3. Trivially, $\tau_{\varepsilon + 4\delta} < \tau_\varepsilon \le \tau_{\varepsilon - 2\delta}$.

Define an increasing homeomorphism $\theta : [0, \tau_\varepsilon^n] \to [0, \tau_\varepsilon]$ by setting $\theta(t) := t$ on $[0, \tau_{\varepsilon + 4\delta}]$ and mapping $[\tau_{\varepsilon + 4\delta}, \tau_\varepsilon^n]$ linearly onto $[\tau_{\varepsilon + 4\delta}, \tau_\varepsilon]$ (both intervals have strictly positive length!). Then:
- for $t \in [0, \tau_{\varepsilon + 4\delta}]$: $|\gamma^n(t) - \gamma(\theta(t))| = |\gamma^n(t) - \gamma(t)| \le \delta$;
- for $t \in [\tau_{\varepsilon + 4\delta}, \tau_\varepsilon^n]$: both $t$ and $\theta(t)$ lie in $[\tau_{\varepsilon + 4\delta}, \tau_{\varepsilon - 2\delta}]$, so
  \[
  |\gamma^n(t) - \gamma(\theta(t))| \;\le\; |\gamma^n(t) - \gamma(t)| + |\gamma(t) - \gamma(\theta(t))| \;\le\; \delta + \operatorname{diam}\!\big(\gamma[\tau_{\varepsilon + 4\delta}, \tau_{\varepsilon - 2\delta}]\big) \;\le\; \delta + (2\delta)^{1/6} \;\le\; 3\delta^{1/6}.
  \]
Hence $d_{\mathcal{S}}(\gamma^n|_{[0,\tau_\varepsilon^n]}, \gamma|_{[0,\tau_\varepsilon]}) \le 3 n^{-\lambda/6}$. Meanwhile, by Part (2) and Proposition 8.2 (at scale $2\delta$),
\[
\mathbb{P}(\mathcal{G}_{\mathrm{final}}^c) \;\le\; n^{-\lambda} + C_{\mathrm{hit}} (2 n^{-\lambda})^{1/5} \;\le\; C'(\Omega, a, b, \varepsilon)\, n^{-\lambda/5}.
\]
Setting $u := \lambda/10$ and recalling $h = \frac{2}{\sqrt{3}}\eta = n^{-1}$ (so $3 n^{-\lambda/6} \le \eta^u$ and $C' n^{-\lambda/5} \le C \eta^u$ for all sufficiently small mesh $\eta > 0$) completes the proof of Part (3) and the Main Theorem. $\square$

---

## 9. Verification Summary and Scope Remarks

1. **Reproducible script:** [verify_radial_sle.py](file://verify_radial_sle.py) (1 CPU core, exit code 0) verifies:
   - Exact symbolic zero Itô drift of the radial backward $\mathrm{SLE}_\kappa$ local martingale $M_s$.
   - Exact symbolic identity for $P(A, B) = A^2 - 3AB + 5A - \frac{37}{18} B^2 + \frac{10}{9} B$, positivity of $P(A,B) - (\frac{10}{9}D - 4D^2) = 5A^2 + 5AB + \frac{35}{9}A + \frac{35}{18}B^2$, exact cancellation $c_2 - c_0 = 0$, ODE constant $\frac{10}{9}$, global bound $\sup e^{-(50/27)a}(\sinh a)^{25/27} D^{-5/9}/D^{-5/54} = 1.378498 < 4$, union-bound exponent $\frac{1}{54} > \frac{1}{60}$, and Euler–Maruyama Monte Carlo check (1500 paths, $a_0 = 0.05$, $dt = 2\times 10^{-4}$): $g_{\mathrm{est}}(t) \le (9/10)^{5/54} t^{-5/54}$ at all checkpoints $t \in \{0.05, 0.10, 0.25, 0.50, 1.00\}$ (ratios $0.865, 0.856, 0.822, 0.770, 0.661$).
   - Exact Möbius cross-ratio identity, radial BPZ eq. (7.3) at $\kappa = 6$ (relative residuals $\le 9.2 \times 10^{-16}$ across all test points), exact symbolic scaling limits $\theta_0 C_{\mathrm{rad}}/B_{\mathrm{rad}} \to \frac{1+c}{3c} \in \{1, 5/3\}$ and $\theta_0^3 \det M \to \frac{4}{3} 3^{1/3} \approx 1.922999$, and uniform lower bounds over all $\theta_0 \in (0, \pi]$.
   - Harmonic barrier $v(0) = \log 2/\log 8 = 1/3 < 1/2$ and Skorokhod MGF induction geometric factor $2/(1 - |\lambda|\delta^2) \le 4$.

2. **Edge cases / scope remarks:**
   - **Piecewise smooth vs. $\alpha$-Hölder domains:** Every bounded simply connected domain with piecewise smooth boundary and strictly positive interior angles $\theta_j \in (0, 2\pi]$ (including inward cusps/slits of angle $2\pi$, where $\psi$ is Lipschitz) is $\alpha$-Hölder for some $\alpha \in (0, 1]$. Only zero-angle **outward cusps** fail $\alpha$-Hölder regularity; there Part (1) (capacity-parametrized convergence in $\mathbb{D}$) still holds unconditionally.
   - **Condition $\varepsilon < \operatorname{dist}(b, \partial\Omega)$:** For $\varepsilon > \operatorname{dist}(a, b)$, $\tau_\varepsilon = \tau_\varepsilon^n = 0$ trivially. For $\operatorname{dist}(b, \partial\Omega) \le \varepsilon < \operatorname{dist}(a, b)$, Part (2) still gives $\sup_{t\in[0,T]} |\gamma^n(t)-\gamma(t)| \le n^{-\lambda}$ with $\tau_\varepsilon, \tau_\varepsilon^n \le T$ deterministically, though Proposition 8.2 assumes $\operatorname{dist}(\partial B(b, \varepsilon), \partial\Omega) > 0$.
   - **Non-explicit exponent $u$:** Because $u$ depends on $s_1$ (from `BCL`/`BR` §6.1), $c_0(5)$ (from Lemma 4.2, giving $\Delta_0$), $\Delta_{\mathrm{KS}}$ (from `KS` Prop. 2.6, giving $c_{\mathrm{tip}}$), and $\alpha$ (the Hölder exponent of $\psi$), we prove existence of an explicit functional relation $u = u(s_1, \Delta_0, \Delta_{\mathrm{KS}}, \alpha) > 0$ rather than a numerical lower bound on $u$.

3. **Weakest step for independent audit:** The single most intricate steps to scrutinize closely are (a) the exact transfer of `BCL` Prop. 3.11 / Lemma 3.12 / Lemma 3.18 (`arXiv:1210.1917`) to $\theta_0 \ge n^{-\gamma_0}$ using Proposition 4.3 (Sub-lemma A) and the probabilistic conduit count $\Upsilon \le C_1\log(1/\theta_0) + C_2$ (Theorem 4.4), (b) the Case 2 Smirnov boundary-value convergence in Lemma 4.2 when $\operatorname{diam}(\widetilde{U}_m) \to \infty$, and (c) the orientation-uniform tilted half-plane 3-arm bound in Lemma 8.1(1) and the Case 2a/2b loop-closing extraction in Proposition 8.2.

---

## References (All Opened and Verified)

- **[BR]** I. Binder and L. Richards, *Power rate of convergence of discrete curves: framework and applications*, `arXiv:2407.10243` (Nov 2026 revision). Specifically: Def. 1.3 (`def:approx`), Def. 1.4 (`def:unforcros`, `cond:KS`), Lemma `lem:coupling`, eq. `\eqref{eq:bmodulus}`, Lemma `Vmain`, Lemma `lem:G3`, Lemma `lem:discrete`, §6.1 (`s1`, `ci`, `cdmd`, `lem:macroRSW`, `dia2`, `lem:localexploration`, `percmain`), and Appendix 7 (`lem:discreteCradRad`, eq. (7.3) `eq:radBPZ`, `mainthmradial`).
- **[DGLZ]** X. Du, Y. Gao, Z. Li, and X. Zhuang, *Sharp asymptotics for arm probabilities in critical planar percolation*, Commun. Math. Phys. 405, 182 (2024), `arXiv:2205.15901`. Specifically: `chap1.tex` (`rmk:planeonearm`), `chap2.tex` (`lem:H-sep`, `prop:couple-SLE`), and `appendix.tex` (proof of Lemma `prior_1`).
- **[BCL]** I. Binder, L. Chayes, and H. K. Lei, *On the rate of convergence for critical crossing probabilities*, `arXiv:1210.1917` (RESUBMISSION). Specifically: Theorem 3.10 (`hreg`), Prop. 3.11 (`pts`), Lemma 3.12 (`dp`), Def. 3.13, Prop. 3.14 (`dia2`), Lemma 3.17 (`distort`), Lemma 3.18 (`s3`).
- **[KS]** A. Kemppainen and S. Smirnov, *Random curves, scaling limits and Loewner evolutions*, `arXiv:1212.6215` (v3). Specifically: Prop. 2.6 (`prop: equiv conditions`), §4.2 (Percolation verification via $O_n \cap O'_{3n}$).
- **[V]** F. Johansson Viklund, *Convergence rates for loop-erased random walk and other Loewner curves*, Ann. Probab. 43(1):119–165 (2015), `arXiv:1205.5734`. Specifically: eq. (22) (`q0`), Prop. 2.4 (`rough`), Prop. 2.5 (`1031`), Prop. 3.2 (`nov4.1`), Lemma 3.4 (`dec3.2`).
- **[W]** W. Werner, *Lectures on two-dimensional critical percolation*, `arXiv:0710.0856`. Specifically: §4 (`Three-arm exponent in the half-plane`, `Five-arm exponent`), §11 (`e.koebe`), §12 (`radchor`), §13 (discrete radial exploration), §14 (uniform 3-arm upper bound).
- **[SLEII]** I. Binder, L. Chayes, and H. K. Lei, *On convergence to SLE$_6$ II: Discrete approximations and extraction of Cardy's formula for general domains*, `arXiv:1004.4676`. Specifically: §3 (`bv_prop`, `cardy_sup`).
- **[CN]** F. Camia and C. M. Newman, *Two-dimensional critical percolation: the full scaling limit* / *Critical percolation exploration path and SLE$_6$: a proof of convergence*, `arXiv:math/0604487` (`conv-to-sle-1`).
- *(Additional contextual references checked: D. Chelkak, `arXiv:1212.6205`; D. Chelkak–H. Duminil-Copin–C. Hongler, `arXiv:1312.7785`; H. Duminil-Copin–V. Sidoravicius–V. Tassion, `arXiv:1505.04159`.)*

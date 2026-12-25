# Domain-wall displacement and return period in cyclically driven lossy Kerr chains (PC-005247)

## Summary

For cycles whose folds each lead to one stable state, displacement and return period follow from a branch-transition graph; for AAH detuning pumps with single-site jumps this gives $1/p$ and $1/(q-p)$ cells per cycle. The setting is a slowly cycled, coherently driven, lossy 1D chain of Kerr resonators without fast-time dispersion, carrying a domain wall between a low- and a high-intensity state.

The graph is built from the computed steady-state branches and from the dynamics after each fold. It is not a bulk topological invariant.

1. **Return period and mean displacement (Theorem 1).** Under the stated assumptions the wall returns to a translate of itself after $m$ pump cycles with a net shift of $P$ unit cells, so the mean displacement is $P/m$ per cycle. $P$ and $m$ are read from the directed cycle of the graph.
2. **AAH pumps (Corollary 2).** For $\delta_n(\theta) = \delta_0 + \Delta_\delta \cos(2\pi p n/q - \theta)$ with $\gcd(p,q)=1$, single-site up-jumps and no avalanche, a forward sweep gives $+1/p$ and a backward sweep $+1/(q-p)$ unit cells per cycle, with periods $m_+ = p$ and $m_- = q-p$, so $m_+ + m_- = q$. Both sweep directions move the wall the same way.
3. **Static disorder (Theorem 3).** Bounded detuning disorder below a threshold $\xi_*$ leaves the mean displacement unchanged in the limit $\Omega_p\to0$. For `AAH(3,1)` and `AAH(3,2)` at $(\delta_0,\Delta_\delta,J_0,F)=(4.25,1.05,-0.35,2.5)$ the numerical estimates are $\xi_* \approx 0.0580$ and $0.0581$ ($N=32$, 360 angles, selected sign patterns). $\xi_*$ applies as $\Omega_p\to0$; at $\Omega_p=0.005$ worst-case disorder at $0.057$ can already stop the wall. Independent uniform draws, which rarely realize the worst case, kept the displacement in 40 of 40 trials up to $\xi=0.06$ at $\Omega_p=0.005$.
4. **BdG Chern numbers do not determine the displacement here.** In the Rice–Mele chain ($q=2$) four cycles with the same single-domain Bogoliubov–de Gennes (BdG) Chern numbers $(+1,-1)$ and open gaps give four different (forward, backward) displacements: $(-1,+1)$, $(+1,+1)$, $(-1,-1)$ and $(0,0)$.

That domain walls can be moved by instabilities rather than by Chern-number transport, that linear Chern numbers then fail, and that the motion can be independent of the sweep direction was shown earlier in conservative and mechanical systems (Bestler and Zilberberg, arXiv:2508.12101; Omidvar et al., PRL 136, 166601). Added here are the driven, lossy Kerr chain, the return after several cycles with the $1/p$ and $1/(q-p)$ law, the four displacement signatures at one BdG Chern number, and the static-disorder criterion.

---

## 1. Driven-Dissipative Kerr Resonator Chain Model

In dimensionless units ($\kappa/2 = 1$, Kerr coefficient $g = 1$, time $\tau = \kappa t/2$), matching Tusnin, Tikan & Kippenberg (*Phys. Rev. A* **102**, 023518, 2020, Eq. (2)) at zero fast-time dispersion ($d_2 = 0$) and Ravets et al. (*Phys. Rev. Lett.* **134**, 093801, 2025, Eq. (2)) up to detuning sign and loss normalization:
$$\frac{d\psi_n}{d\tau} = G_n(\psi; \theta) \equiv -\bigl(1 + i\delta_n(\theta)\bigr)\psi_n + i|\psi_n|^2\psi_n + i\bigl(J_n(\theta)\psi_{n+1} + J_{n-1}(\theta)\psi_{n-1}\bigr) + F_n(\theta), \tag{1}$$
with $\theta(\tau) = \theta_0 + s\Omega_p\tau$ ($s \in \{+1,-1\}$, $\Omega_p \ll 1$, period $T_p = 2\pi/\Omega_p$).

- **Sign convention and bistability:** For $J_n = 0$ and real $F > 0$, steady states satisfy $[1 + (I - \delta)^2]I = F^2$ ($I = |\psi|^2$), which is bistable for $\delta > \sqrt{3}$ and $F^2 > 8\sqrt{3}/9 \approx 1.53960$. Setting $u = \delta - I > 0$ gives the exact fold condition $(u^2+1)^2/(2u) = F^2$, $I = (u^2+1)/(2u)$, $\delta = I + u$. At $F = 2.5$ ($F^2 = 6.25$), the single-site folds are $(\delta_{\rm lo}, I_{\rm lo}) = (3.2500, 1.2500)$ (lower branch snaps UP for $\delta < \delta_{\rm lo}$) and $(\delta_{\rm hi}, I_{\rm hi}) = (6.2903, 6.2092)$ (upper branch snaps DOWN for $\delta > \delta_{\rm hi}$).
- **Ferromagnetic domain-wall stability ($J < 0$):** In Eq. (1), $J_n < 0$ corresponds to tight-binding hopping $+|J_n|(|n\rangle\langle n+1| + \text{h.c.})$ and is gauge-equivalent via $\tilde\psi_n = (-1)^n \psi_n$ to standard $J_n > 0$ with a $\pi$-staggered pump $F_n = (-1)^n F$. For a uniform bulk state, $\delta_{\rm eff} = \delta - 2J = \delta + 2|J|$, so the bulk lower fold shifts *down* to $\delta_{\rm lo} + 2J$ (e.g. $2.550$ at $F=2.5, J=-0.35$) and the bulk upper fold shifts *up* to $\delta_{\rm hi} + 2J$ (e.g. $5.590$ for the uniform curve; exact single-site bulk defect fold is $\delta_{\rm up}^{\rm bulk} = 2.9036$ at $\delta_{\rm bulk} = 4.25$), while the kink-adjacent sites destabilize *first*: at $\delta_{\rm bulk} = 4.25, J = -0.35, F = 2.5$, we find $\delta_{\rm up}^{\rm kink} = 3.3365 > \delta_{\rm up}^{\rm bulk} = 2.9036$ and $\delta_{\rm dn}^{\rm kink} = 6.3635$.
- **Boundary conditions:** We study both (i) an open chain ($N = 24\text{–}72$) pinned at its ends to the bulk steady states $\psi_H(\delta_0, J_0, F)$ (left) and $\psi_L(\delta_0, J_0, F)$ (right) isolating a single domain wall at index $k = \#\{n : |\psi_n|^2 > I_{\rm mid}\}$ ($I_{\rm mid} = (I_L + I_H)/2$), and (ii) a **periodic ring ($N = 60$, zero pinned ends)** hosting a kink–antikink high-intensity slab.
- **Parameter families:**
  1. **Driven-dissipative Rice–Mele ($q=2$):** $\delta_{2j}(\theta) = \delta_0 + \Delta_\delta\sin\theta$, $\delta_{2j+1}(\theta) = \delta_0 - \Delta_\delta\sin\theta$, $J_{2j}(\theta) = J_0 - \Delta_J\cos\theta$, $J_{2j+1}(\theta) = J_0 + \Delta_J\cos\theta$, $F_n = F$.
  2. **Driven-dissipative AAH ($q, p$ coprime, $1 \le p \le q-1$):** $\delta_n(\theta) = \delta_0 + \Delta_\delta\cos(2\pi p n/q - \theta)$, $J_n = J_0$, $F_n = F$.

---

## 2. Theory

### 2.1 Branch-transition graph

Let $\dot\psi = G(\psi; \theta)$ be a $C^1$ family of ODEs on $\mathbb{C}^{\mathbb{Z}}$ (or a single-kink domain-wall sector approaching asymptotic $q$-periodic steady states $\psi_{H,L}(\theta)$ as $n \to \mp\infty$), parameterized by $\theta \in S^1 = \mathbb{R}/2\pi\mathbb{Z}$, and equivariant under unit-cell translation $T_q$ ($(T_q\psi)_n = \psi_{n-q}$):
$$G(T_q \psi; \theta) = T_q G(\psi; \theta).$$
A *branch* $b$ is a maximal connected component of hyperbolically stable equilibria $\{(\psi, \theta) : G(\psi; \theta) = 0,\; \max\operatorname{Re}\sigma(D_\psi G(\psi;\theta)) < 0\}$ modulo $T_q$. Fix a canonical lift $\psi_b(\theta)$ for each $b$ in a finite accessible subset $\mathcal{B}$.

For sweep orientation $s \in \{+1, -1\}$, define the **directed branch-transition graph** (called automaton in the code) $\mathcal{A}_s = (\mathcal{B}, \mathcal{E}_s, \Delta x, w_s)$:
- If $b$ remains hyperbolically stable for all $\theta \in S^1$, place a self-loop $e = (b \to b)$ with $\Delta x(e) = 0$ and $w_s(e) = 1$.
- Otherwise, assume each non-self-loop branch $b$ is a **single-valued graph over a proper open interval of $S^1$ of length $< 2\pi$** (no multi-sheeted covering/spiral branch winding $\ge 2\pi$ before bifurcating, and no degree-$d>1$ self-loop). Continuing $b$ in orientation $s$ terminates at a unique first bifurcation angle $\theta_s(b) \in [0, 2\pi)$ where $\max\operatorname{Re}\sigma(D_\psi G) = 0$. Assuming the bifurcation is generic and the frozen-parameter ODE $\dot\psi = G(\psi; \theta_s(b))$ (started just past the bifurcation on the unstable manifold) relaxes to a **unique** hyperbolically stable branch $b' \in \mathcal{B}$ lifted to $T_q^{\Delta x_s(b)} \psi_{b'}(\theta_s(b))$ ($\Delta x_s(b) \in \mathbb{Z}$), place the directed edge $e = (b \to b')$ with displacement label $\Delta x(e) = \Delta x_s(b)$ and **phase-wrap label** (for any non-self-loop edge, $\theta_s(b)$ lies in the strict interior of $b'$'s stability interval, so $\theta_s(b') \ne \theta_s(b)$):
$$w_+(b \to b') = \mathbf{1}\{\theta_+(b') < \theta_+(b)\}, \qquad w_-(b \to b') = \mathbf{1}\{\theta_-(b') > \theta_-(b)\}. \tag{2}$$

> **Theorem 1 (displacement and return period).**
> Suppose $\mathcal{A}_s$ is a finite functional digraph (every reachable vertex has out-degree $1$) whose non-self-loop branches are single-valued graphs over proper open intervals of $S^1$ of length $< 2\pi$, whose bifurcations are isolated transverse crossings (e.g., generic saddle-node folds) with unique hyperbolically stable post-bifurcation attractors, and whose branches stay uniformly separated from basin boundaries away from the bifurcation points. Then:
> 1. *Attractor entry:* In the quasi-static limit $\Omega_p \to 0^+$, starting on any $b_{\rm init} \in \mathcal{B}$ at $\theta_0$, the trajectory shadows $\mathcal{A}_s$ and enters (after at most $|\mathcal{B}|$ jumps) the **unique directed cycle $C = (b_0 \to b_1 \to \dots \to b_{K-1} \to b_0)$ of the weakly connected component of $\mathcal{A}_s$ containing $b_{\rm init}$**.
> 2. *Exact period-$m$ return and rational displacement:* Define
> $$P(C) := \sum_{r=0}^{K-1} \Delta x(b_r \to b_{r+1}) \in \mathbb{Z}, \qquad m(C) := \sum_{r=0}^{K-1} w_s(b_r \to b_{r+1}) \in \mathbb{Z}_{\ge 1}. \tag{3}$$
> For any non-trivial cycle ($K \ge 2$), $1 \le m(C) \le K - 1$. The lifted trajectory returns to $T_q^{P(C)} \psi_{b_0}(\theta_0)$ after exactly $m(C)$ pump cycles (with a strictly $m(C)$-periodic per-cycle displacement sequence), so
> $$\lim_{\Omega_p \to 0^+} \lim_{L \to \infty} \frac{x(L T_p) - x(0)}{L} = \frac{P(C)}{m(C)} \in \frac{1}{m(C)}\mathbb{Z}. \tag{4}$$
> 3. *Independence of labels:* Relabeling branch lifts $\psi_b \mapsto T_q^{a_b} \psi_b$ ($a_b \in \mathbb{Z}$) shifts $\Delta x(b \to b') \mapsto \Delta x(b \to b') + a_{b'} - a_b$, leaving $P(C)$ invariant. Shifting the phase origin $\theta \mapsto \theta + \phi_0 \pmod{2\pi}$ shifts $w_s(b \to b') \mapsto w_s(b \to b') + c_{b'} - c_b$ (where $c_b \in \{0,1\}$ tracks whether $\theta_s(b)$ crosses the branch cut), leaving $m(C)$ invariant. Thus $(P(C), m(C))$ does not depend on these choices. It is determined by the cycle $\gamma$, the sweep direction $s$, the accessible steady states and the landing state after each fold.

*Proof.*
(1) Every vertex has out-degree $1$ in the finite set $\mathcal{B}$, so by the pigeonhole principle every forward walk hits a previously visited vertex within $|\mathcal{B}|$ steps and remains forever in the unique directed cycle $C$ of its component. Standard Tikhonov / Fenichel singular perturbation theory guarantees that away from the fold points, the slow-time solution stays $O(\Omega_p)$-close to the normally hyperbolic branch $\psi_b(\theta)$; at each generic fold, the solution exits along the unique unstable center manifold (lag $\Delta\theta_{\rm lag} = O(\Omega_p^{2/3})$) and enters the basin of attraction of the unique hyperbolically stable target branch $b'$ before the next bifurcation occurs (since $\theta_s(b') \ne \theta_s(b)$).
(2) Moving from $\theta_s(b_r)$ to $\theta_s(b_{r+1})$ in orientation $s$ traverses the unique open arc inside $b_{r+1}$'s proper stability interval of length $< 2\pi$, which crosses the cut $\theta = 0$ exactly $w_s(b_r \to b_{r+1}) \in \{0,1\}$ times. Summing over $r = 0, \dots, K-1$ yields total phase advance $s \cdot 2\pi m(C)$ and total lattice shift $P(C)$ unit cells. If $K \ge 2$, the angles $\theta_s(b_r) \in [0, 2\pi)$ cannot satisfy $\theta_s(b_{r+1}) < \theta_s(b_r)$ for all $r$ nor $\theta_s(b_{r+1}) > \theta_s(b_r)$ for all $r$ (either would yield a contradiction by transitivity), proving $1 \le m(C) \le K - 1$. For a self-loop ($K=1$), $m(C)=1$ and $P(C)=0$.
(3) Telescoping: $\sum_{r=0}^{K-1}(a_{b_{r+1}} - a_{b_r}) = 0$. For the phase cut, lift $\theta_s(b) \in [0, 2\pi)$ to $\hat\theta_s(b) = \theta_s(b) + \phi_0 - 2\pi c_b \in [0, 2\pi)$ with $c_b = \mathbf{1}\{\theta_s(b) + \phi_0 \ge 2\pi\}$ (for $0 < \phi_0 < 2\pi$). For $s=+1$, $\hat\theta(b') < \hat\theta(b) \iff \theta(b') - \theta(b) < 2\pi(c_{b'} - c_b)$, and since $|\theta(b') - \theta(b)| < 2\pi$ and $c_{b'} - c_b \in \{-1,0,1\}$, checking the three cases gives $\mathbf{1}\{\hat\theta(b') < \hat\theta(b)\} = \mathbf{1}\{\theta(b') < \theta(b)\} + c_{b'} - c_b$, whose sum around $C$ telescopes to $m(C)$. The case $s=-1$ is identical. $\square$

### 2.2 AAH pumps

> **Corollary 2 (Single-Site-Stepping AAH Domain-Wall Ratchet).**
> Consider Eq. (1) with $\delta_n(\theta) = \delta_0 + \Delta_\delta \cos(2\pi p n/q - \theta)$ ($\gcd(p,q)=1$, $1 \le p \le q-1$), uniform $J < 0$ and $F$. Suppose that along the cycle: (i) every kink-at-$n$ branch loses stability strictly once per cycle at a unique lower-branch fold $\theta_n^{(s)} \in [0, 2\pi)$ triggering a single-site jump $n \to n+1$ ($\Delta k = +1$), (ii) no upper-branch (down-snap) fold or bulk fold is crossed, and (iii) no avalanche occurs ($\delta_{n+1}(\theta_n^{(s)})$ remains above its fold). By $1$-site shift equivariance $\delta_{n+1}(\theta) = \delta_n(\theta - 2\pi p/q)$:
> $$\theta_{n+1}^{(s)} \equiv \theta_n^{(s)} + \frac{2\pi p}{q} \pmod{2\pi}. \tag{5}$$
> Because $\gcd(p,q)=1$, the minimal cycle closes after $K = q$ steps with total shift $P = +1$ unit cell ($q$ sites). Summing the wrap count around $r = 0, \dots, q-1$:
> - Forward ($s = +1$): each increment is $+2\pi p/q \in (0, 2\pi)$, so total advance is $2\pi p$, giving **$m_+ = p$** and **$\bar{\Delta x}_+ = +1/p$** unit cells/cycle ($+q/p$ sites/cycle).
> - Backward ($s = -1$): each increment in decreasing $\theta$ is $2\pi(q - p)/q \in (0, 2\pi)$, giving **$m_- = q - p$** and **$\bar{\Delta x}_- = +1/(q - p)$** unit cells/cycle.
> - **Period sum rule:** **$m_+ + m_- = q$** (and reversing spatial orientation $n \mapsto -n$ on the antikink wall of a slab exchanges $p \leftrightarrow q - p$, so the two walls of a single slab propagate at $-1/m_-$ and $+1/m_+$ simultaneously).
> *(For a down-snap-only cycle with $\Delta k = -1$, the same derivation gives $P = -1$, $m_+ = q-p$, $m_- = p$, $\bar{\Delta x}_+ = -1/(q-p)$, $\bar{\Delta x}_- = -1/p$.)*

### 2.3 Static disorder, including non-periodic disorder

> **Theorem 3 (static detuning disorder, $\Omega_p\to0$).**
> Let $\delta_n(\theta) \to \delta_n(\theta) + \eta_n$ with arbitrary (possibly **non-periodic**) static disorder satisfying $\|\eta\|_\infty < \xi_*$, where $\xi_*$ is defined globally over $\theta \in S^1$ as the infimum of $\|\eta\|_\infty$ over four failure modes:
> 1. *Pinning ($\xi_{\rm pin}$):* some kink-at-$n$ branch survives hyperbolically stable for all $\theta \in S^1$;
> 2. *Avalanche ($\xi_{\rm av}$):* at the destabilization angle $\theta_n^{(s)}$ of site $n$, site $n+1$ is already unstable (so $\Delta k \ge 2$);
> 3. *Reversal ($\xi_{\rm rev}$):* some high-side kink site $n-1$ crosses its upper fold (giving $\Delta k = -1$);
> 4. *Bulk collapse ($\xi_{\rm bulk}$):* a bulk site away from the kink crosses a bulk fold.
>
> Suppose additionally that the principal-branch jump phases satisfy $|\delta\theta_n| < \frac{\pi}{q}\min(p, q-p)$ so no consecutive increment wraps outside $(0, 2\pi)$. Then in the quasi-static limit $\Omega_p \to 0^+$, every site snaps up sequentially exactly once ($\Delta k = +1$), and the lifted jump phases $\tilde\theta_n \in \mathbb{R}$ satisfy $\tilde\theta_{n+1} - \tilde\theta_n = \frac{2\pi p}{q} + (\delta\theta_{n+1} - \delta\theta_n) \in (0, 2\pi)$. Telescoping over $N_{\rm j}$ jumps gives
> $$\tilde\theta_{N_{\rm j}} - \tilde\theta_0 = \frac{2\pi p}{q} N_{\rm j} + \delta\theta_{N_{\rm j}} - \delta\theta_0 \implies \lim_{L \to \infty} \frac{N_{\rm j}}{qL} = \frac{1}{p} \quad \text{with zero drift.} \tag{6}$$

*Remark (numerical).* A single-angle estimate $\mu_{\rm pin}^{(\theta_*)} = \delta_{\rm up}^{\rm kink}(\theta_*) - \min_\theta \delta_n(\theta)$ is not exact because neighboring sites $\delta_{n\pm 1}(\theta)$ also vary between $\theta_*$ and $\theta_{\min} = \pi$. For `AAH(3,1)` it **overestimates** the true threshold ($0.1271$ vs exact single-site $\eta_{\rm pin} = 0.07479$), while for `AAH(3,2)` it **underestimates** it ($0.0341$ vs $\eta_{\rm pin} = 0.07502$). Evaluating $\xi_{\rm pin}$ globally over $\theta \in S^1$ removes both discrepancies.

---

## 3. Numerical results

Code: `kerr_chain.py`, `run_all.py`, `run_robustness_exact.py`. Data: `results_data.json`, `results_robustness_exact.json`.

### 3.1 Graph prediction, time integration and BdG Chern numbers ($F = 2.5, N = 64, \Omega_p = 0.02, \Delta\tau = 0.05$)

In all 22 clean single-kink cases the graph result $P/m$ agrees with the mean displacement in the time integration after transients. All detected instabilities in these 22 cases are localized real saddle-node folds (`Im(λ_0) = 0`, symplectic chirality `sign(ds^2) = 0` = overdamped exceptional-point collapse in the sense of Villa et al. 2024, `IPR = 0.44–0.90` peaked at the kink site $k$ or $k-1$). Single-domain BdG Chern numbers (`C_low`, `C_high`) are computed on $31 \times 31$ $(k,\theta)$ grids via symplectic Fukui–Hatsugai–Suzuki plaquette curvature (matching Ravets et al. 2025, Ref. [41]).

| Case | Parameters $(\delta_0, \Delta_\delta, J_0, \Delta_J)$ | Dir $s$ | Automaton $P/m$ ($K$) | ODE shifts (sites/cycle, tail) | ODE $\bar{\Delta x}$ | $C_{\rm low}$ (gap) | $C_{\rm high}$ (gap) |
|---|---|---|---|---|---|---|---|
| `AAH_q3_p1_fwd` | $(4.25, 1.05, -0.35, 0)$ | $+1$ | $1/1$ ($3$) | $[3,3,3,\dots]$ | $+1.0000$ | $[1,-2,1]$ ($0.571$) | $[1,-2,1]$ ($0.067$) |
| `AAH_q3_p1_bwd` | $(4.25, 1.05, -0.35, 0)$ | $-1$ | **$1/2$** ($3$) | $[1,2,1,2,\dots]$ | **$+0.5000$** | $[1,-2,1]$ ($0.571$) | $[1,-2,1]$ ($0.067$) |
| `AAH_q3_p2_fwd` | $(4.25, 1.05, -0.35, 0)$ | $+1$ | **$1/2$** ($3$) | $[1,2,1,2,\dots]$ | **$+0.5000$** | $[-1,2,-1]$ ($0.571$) | $[-1,2,-1]$ ($0.067$) |
| `AAH_q3_p2_bwd` | $(4.25, 1.05, -0.35, 0)$ | $-1$ | $1/1$ ($3$) | $[3,3,3,\dots]$ | $+1.0000$ | $[-1,2,-1]$ ($0.571$) | $[-1,2,-1]$ ($0.067$) |
| `AAH_q3_p1_trap` | $(4.45, 1.05, -0.35, 0)$ | $+1$ | **$0/1$** ($1$) | $[0,0,0,\dots]$ | **$0.0000$** | $[1,-2,1]$ ($0.565$) | $[1,-2,1]$ ($0.068$) |
| `AAH_q5_p1_fwd` | $(4.25, 1.05, -0.35, 0)$ | $+1$ | $1/1$ ($5$) | $[2,5,5,5,\dots]$ | $+1.0000$ | $[1,1,-4,1,1]$ ($0.142$) | $[1,1,-4,1,1]$ ($0.003$) |
| `AAH_q5_p2_fwd` | $(4.25, 1.05, -0.35, 0)$ | $+1$ | **$1/2$** ($5$) | $[2,3,2,3,\dots]$ | **$+0.5000$** | $[-2,3,-2,3,-2]$ ($0.051$) | $[-2,3,-2,3,-2]$ ($0.003$) |
| `AAH_q5_p2_bwd` | $(4.25, 1.05, -0.35, 0)$ | $-1$ | **$1/3$** ($5$) | $[2,2,1,2,2,1,\dots]$ | **$+0.3333$** | $[-2,3,-2,3,-2]$ ($0.051$) | $[-2,3,-2,3,-2]$ ($0.003$) |
| `AAH_q5_p3_fwd` | $(4.25, 1.05, -0.35, 0)$ | $+1$ | **$1/3$** ($5$) | $[2,2,1,2,2,1,\dots]$ | **$+0.3333$** | $[2,-3,2,-3,2]$ ($0.051$) | $[2,-3,2,-3,2]$ ($0.003$) |
| `AAH_q5_p4_fwd` | $(4.25, 1.05, -0.35, 0)$ | $+1$ | **$1/4$** ($5$) | $[1,2,1,1,1,2,1,1,\dots]$ | **$+0.2500$** | $[-1,-1,4,-1,-1]$ ($0.142$) | $[-1,-1,4,-1,-1]$ ($0.003$) |
| `RM_up_dJ0` | $(4.25, 1.05, -0.35, 0)$ | $+1/-1$ | $+1/+1$ ($2$) | $[2,2,\dots]$ / $[2,2,\dots]$ | $+1/+1$ | ill-def. (gap $0.000$) | ill-def. (gap $0.000$) |
| `RM_dn_dJ0` | $(5.15, 1.15, -0.35, 0)$ | $+1/-1$ | $-1/-1$ ($2$) | $[-2,-2,\dots]$ / $[-2,-2,\dots]$ | $-1/-1$ | (not evaluated; $\Delta_J=0$) | (not evaluated; $\Delta_J=0$) |
| `RM_dJ025` | $(4.45, 1.40, -0.35, 0.25)$ | $+1/-1$ | **$-1/+1$** ($2$) | $[-2,\dots]$ / $[+2,\dots]$ | **$-1/+1$** | $[1,-1]$ ($1.002$) | $[1,-1]$ ($0.243$) |
| `RM_up_dJ025` | $(4.25, 1.05, -0.35, 0.25)$ | $+1/-1$ | **$+1/+1$** ($2$) | $[+2,\dots]$ / $[+2,\dots]$ | **$+1/+1$** | $[1,-1]$ ($1.003$) | $[1,-1]$ ($0.180$) |
| `RM_dn_dJ025` | $(5.05, 1.25, -0.35, 0.25)$ | $+1/-1$ | **$-1/-1$** ($2$) | $[-2,\dots]$ / $[-2,\dots]$ | **$-1/-1$** | $[1,-1]$ ($1.001$) | $[1,-1]$ ($0.263$) |
| `RM_dJ025_trap` | $(4.45, 0.90, -0.35, 0.25)$ | $+1/-1$ | **$0/0$** ($1$) | $[0,\dots]$ / $[0,\dots]$ | **$0/0$** | $[1,-1]$ ($1.002$) | $[1,-1]$ ($0.167$) |

Key checks:
- **Period sum rule:** `AAH(3,1)`: $m_+ + m_- = 1 + 2 = 3$; `AAH(3,2)`: $2 + 1 = 3$; `AAH(5,2)`: $2 + 3 = 5$.
- **Single-domain BdG Chern numbers do not fix the displacement:** The bottom four Rice–Mele rows all share identical $C_{\rm low} = C_{\rm high} = [+1, -1]$ with large open gaps ($\ge 1.001$ lower, $\ge 0.167$ upper on the $31\times 31$ grid), yet realize **all four** $(\text{fwd}, \text{bwd})$ transport signatures $(-1,+1)$, $(+1,+1)$, $(-1,-1)$, and $(0,0)$. Meanwhile `AAH_q3_p2_fwd` reverses $C$ from $(1,-2,1)$ to $(-1,2,-1)$ yet yields $+1/2$ (period-2), and `RM_up_dJ0`/`RM_dn_dJ0` yield $\pm 1$ ratchets despite a closed BdG gap ($\Delta_J = 0$, where Chern numbers are ill-defined; stored as `null` in `results_data.json`).

Representative refined bifurcation events (`AAH_q3_p2_fwd`, $N=64$):
- $k: 8\to 9$ at $\theta_* = 285.3533^\circ$, $\lambda_0 = -5\times 10^{-6}+0i$, $\text{IPR} = 0.4432$ (peak site $8$);
- $k: 9\to 10$ at $\theta_* = 165.3497^\circ$, $\lambda_0 = 0$, $\text{IPR} = 0.4432$ (peak site $9$; **wrap $+1$** since $165.35 < 285.35$);
- $k: 10\to 11$ at $\theta_* = 45.3504^\circ$, $\lambda_0 = 0$, $\text{IPR} = 0.4432$ (peak site $10$; **wrap $+1$** since $45.35 < 165.35$);
- back to $8\pmod 3$ at $285.3533^\circ$ (wrap $0$ since $285.35 > 45.35$). Total: $P = 3/3 = +1$, $m = 1 + 1 + 0 = 2$, $\bar{\Delta x} = +1/2$.

For `RM_dJ025_fwd` ($\Delta k = -1$), the instability localizes sharply on the *high-intensity* kink site $k-1$ ($\text{IPR} = 0.9012$, $\theta_* = 197.59^\circ, 17.59^\circ$); for `RM_dJ025_bwd` ($\Delta k = +1$), it localizes on the *low-intensity* kink site $k$ ($\text{IPR} = 0.5896$, $\theta_* = 296.68^\circ, 116.68^\circ$).

### 3.2 Displacement phase diagrams (`fig_phase_diagrams.png`)

Computed on $19 \times 15$ (`AAH`) and $19 \times 17$ (`RM`) grids ($N=40, \Omega_p = 0.04, 6$ cycles):
- **`AAH (q=3, p=1)` vs `(q=3, p=2)`** ($J_0=-0.35, F=2.5$): Quantized stripes of $0$, $+1$, and $-1/2$ (`p=1`), mirrored into $0$, $+1/2$, and $-1$ (`p=2`), bounded by the bulk-collapse curve. Isolated boundary pixels at the bulk-collapse edge occur in `aah_p1` (`-2.0`: 2 pixels, `-0.1667`: 1, `0.5`: 1) and `aah_p2` (`-0.5`: 1). Above the bulk-fold line ($\delta_0 \in [4.0, 4.6], \Delta_\delta \ge 1.5$), `AAH(3,1)` also displays a **bulk-defect-assisted $+2/3$ plateau** (at $\delta_0=4.30,\Delta_\delta=1.70$, shifts are `[16, 2, 2, 2, 2, 2, 2, 2, 2, 2]` on $N=64$; on $N=40$ the wall hits the boundary after 7 cycles), flagged `clean_kink = False` by `build_automaton` because temporary multi-site nucleation occurs when $\delta_{\min} = 2.60 < \delta_{\rm up}^{\rm bulk} = 2.90$.
- **`Rice–Mele (q=2)`** ($\delta_0=4.55, J_0=-0.50, F=2.5$): Shows the sharp transition between the trapped $0$ region, the unidirectional $-1$ ratchet (extending all the way to $\Delta_J = 0$), and the reversible $(-1, +1)$ corner at large $(\Delta_J, \Delta_\delta)$—all within the same $C = (+1, -1)$ plane for $\Delta_J > 0$.

### 3.3 Disorder threshold and random draws (`fig_robustness_lag.png`)

Parameters: `AAH(3,1)` and `AAH(3,2)` at $\delta_0 = 4.25, \Delta_\delta = 1.05, J_0 = -0.35, F = 2.5$, with i.i.d. uniform static detuning disorder $\eta_n \sim \mathcal{U}[-\xi, \xi]$.

Static persistence thresholds, evaluated over the whole cycle (`run_robustness_exact.py`, $N=32, k=9$, 360 angles around $S^1$, gradient sign computed along the continued stable branch from $\theta_0$ to the bottleneck $\theta_b$):
- **`AAH(3,1)`**: single-site $\eta_{\rm pin} = 0.074846$, 2-neighbor box $\xi_{\rm pin,2nb} = 0.062942$, `(all +xi, k+1=-xi)` corner `0.058032`, **gradient-sign alternating corner (`+xi` for $j\le k$, `(-1,+1,-1,+1,...)` for $j\ge k+1$) $\xi_* = 0.058018$**. (The single-angle estimate gave $\mu_{\rm pin}^{(\theta_*)} = 0.1271$, overestimating due to $\delta_{k-1}(\theta)$ rising from $4.278$ at $151.5^\circ$ to $4.775$ at $180^\circ$.) Check: `0/100` random hypercube corners survive at $\xi_* - 5\times 10^{-4}$; the gradient-sign corner at $\xi = 0.0598$ survives statically across all 720 angles ($\max\operatorname{Re}\lambda = -0.23358$) and **pins** at $k=9$ in continuous-time RK4 at $\Omega_p=0.005$ (`pos = [9,9,9,9,9,9]`).
- **`AAH(3,2)`**: single-site $\eta_{\rm pin} = 0.074870$, 2-neighbor box $\xi_{\rm pin,2nb} = 0.063004$, `(all +xi, k+1=-xi)` corner `0.058121`, **gradient-sign alternating corner $\xi_* = 0.058107$**. (The single-angle estimate gave $\mu_{\rm pin}^{(\theta_*)} = 0.0341$, underestimating due to $\delta_{k-1}(\theta)$ dropping from $4.988$ at $165.4^\circ$ to $4.775$ at $180^\circ$.) Check: `0/100` random corners survive at $\xi_* - 5\times 10^{-4}$; the gradient-sign corner at $\xi = 0.0598$ survives statically ($\max\operatorname{Re}\lambda = -0.23358$) and **pins** (`pos = [9,9,9,9,9,9]`).
- $\xi_*$ applies as $\Omega_p\to0$; at $\Omega_p=0.005$ worst-case disorder at $0.057$ can already stop the wall.
- Other margins: $\mu_{\rm av} = 1.818$ (`p=1`), $1.294$ (`p=2`); $\mu_{\rm rev} = 1.064$; bulk-collapse thresholds of the modulated chain (`run_robustness_exact.py`; the field `mu_bulk` in `results_data.json` holds a cruder uniform-bulk estimate, `0.650`): $\xi_{\rm bulk}^{\rm unif} = 0.2766$ (uniform `all -xi`) and $\xi_{\rm bulk}^{\rm def} = 0.2583$ (single-site defect `eta[18] = -xi`) for both `AAH(3,1)` and `AAH(3,2)`. Pinning ($\xi_* \approx 0.0580$) strictly dominates all other failure modes by $>4\times$.

Slow ($\Omega_p = 0.005$, 40 trials/$\xi$, $N=36$, 6 cycles) vs finite-rate ($\Omega_p = 0.04$, 300 trials/$\xi$, $N=42$, 8–10 cycles) random draws:
- At $\Omega_p = 0.005$: both `AAH(3,1)` and `AAH(3,2)` keep $\bar{\Delta x}$ in 40/40 trials (Wilson 95% CI `[0.912, 1.000]`) at $\xi = 0.02, 0.04, 0.05, 0.06$ (every point $\le 0.05$ is strictly below $\xi_* \approx 0.0580$; uniform draws do not probe the worst case, because simultaneous worst-case sign alignment across $k-1, k-2, \dots$ and $k+1$ is rare). Immediately above, exact fraction drops sharply: at $\xi = 0.08$, `16/40` (`0.400`) for `p=1` and `27/40` (`0.675`) for `p=2`; at $\xi = 0.10$, `4/40` and `16/40`; at $\xi = 0.14$, `1/40` and `3/40`.
- At $\Omega_p = 0.04$ (finite rate): **300/300** at $\xi = 0.00, 0.04$, dropping early at $\xi = 0.08$ (`22/300` for `p=1`, `46/300` for `p=2`) because of **saddle-node ghost critical slowing down** when a site clears the fold only marginally ($\Delta\mu \lesssim c\,\Omega_p$): saved reproducibly in `results_robustness_exact.json["ghost_slowing_demo"]` (`seed=20261224, trial_index=1, N=42, xi=0.08, stuck_site=7, eta[6:9]=[-0.003676, 0.069363, -0.056115]`): shifts `[1,0,0,0,0,0,0,0]` at $\Omega_p = 0.04, 0.02$, recovering exact `[2,3,3,3,3,3,3,3]` at $\Omega_p = 0.01, 0.005, 0.002$.

### 3.4 Periodic ring, convergence, lag scaling and integrator comparison

- **PBC kink–antikink slab ($N=60$, initial high slab $[12, 24)$, zero pinned sites):**
  - `AAH(3,1)`: $L = [12,10,9,7,6,4,3,1,0]$ ($-3/2$ sites/cycle, $m_L=2$) and $R = [24,26,29,32,35,38,41,44,47]$ ($+3$ sites/cycle, $m_R=1$) ; the two walls have $m_L + m_R = 2 + 1 = 3 = q$.
  - `AAH(3,2)`: $L$ moves $-3$ sites/cycle ($m_L=1$), $R$ moves $+3/2$ sites/cycle ($m_R=2$).
  - `AAH(5,3)`: $L$ moves $-5/2$ sites/cycle ($m_L=2$), $R$ moves $+5/3$ sites/cycle ($m_R=3$).
  - `RM_up_dJ0`: $L$ moves $-2$, $R$ moves $+2$ (both outward, expanding slab).
  - **`RM_dJ025` (reversible translation of the slab):** For $+\theta$, $L=[12,10,8,6,4,2,0,58,56]$, $R=[24,23,21,19,17,15,13,11,9]$ (constant width **13**, rigid shift **$-1$ unit cell/cycle** around the ring). For $-\theta$, $L=[12,13,15,17,19,21,23,25,27]$, $R=[24,26,28,30,32,34,36,38,40]$ (constant width **13**, rigid shift **$+1$ unit cell/cycle**).
- **Convergence (`AAH(3,2)`):**
  - Chain size $N \in \{24, 36, 48, 72\}$: $P=1, m=2$, $\theta_0 = 285.353327^\circ$ **identical to all 6 decimal places**.
  - Time step $\Delta\tau \in \{0.1, 0.05, 0.025, 0.0125\}$ ($\Omega_p = 0.02$): shifts $[1,1,2,1,2,1,2,1]$; the `1.227e-5` residual is the smooth-`tanh` kink-position floor, while direct comparison of $\Delta\tau=0.1$ vs $0.0125$ gives $\max|\Delta\psi| = 1.580\times 10^{-9}$ and $\max|\Delta(\text{shift})| = 1.741\times 10^{-13}$.
  - Sweep rate $\Omega_p \in \{0.1, 0.05, 0.02, 0.01, 0.005\}$: all yield $[1,1,2,1,2,1,2,1]$, $\bar{\Delta x} = 0.5000$.
- **Saddle-node bifurcation delay scaling (`AAH(3,2)`):** $\Delta\theta_{\rm lag} = \theta_{\rm cross} - \theta_{\rm static}$ over $\Omega_p \in [0.002, 0.08]$ scales from $0.0354$ to $0.4676$ rad; log-log fit exponent $= \mathbf{0.6980}$ (local slope between $0.002$ and $0.01$ is $\sim 0.687$, approaching theoretical saddle-node normal-form exponent $2/3 = 0.6667$).
- **Comparison with a second integrator:** `scipy.integrate.solve_ivp` (`DOP853`, `rtol=1e-9, atol=1e-11`) vs Numba RK4 on `AAH(3,2)` ($N=32, \Omega_p=0.05$, 4 cycles): $\max_n |\psi_{\rm DOP853} - \psi_{\rm RK4}| = \mathbf{6.50 \times 10^{-10}}$, identical cycle shifts $[1, 1, 2, 1]$.

---

## 4. Relation to earlier work

- **Bestler and Zilberberg, *Quantized nonlinear kink movement through topological boundary state instabilities*, [arXiv:2508.12101](https://arxiv.org/abs/2508.12101) (2025):** a conservative chain of bistable dimers. It already shows quantized kink shifts caused by boundary-mode instabilities, the failure of linear Chern numbers, direction-independent kink motion and tests with disorder. It does not treat drive and loss or a return after several cycles.
- **Omidvar, Bestler, Zahedi Fard, Zilberberg and Serra-Garcia, *Phys. Rev. Lett.* 136, 166601 (2026), [arXiv:2509.01706](https://arxiv.org/abs/2509.01706):** domain-wall motion in an elastic metamaterial, triggered by instabilities rather than by Chern-number transport, one cell per cycle.
- **Ravets et al., *Phys. Rev. Lett.* 134, 093801 (2025), [arXiv:2407.02627](https://arxiv.org/abs/2407.02627):** Thouless pumping of Bogoliubov excitations around one steady state, below bistability, in the same type of driven, lossy Kerr chain.
- **Villa et al., [arXiv:2406.16591](https://arxiv.org/abs/2406.16591) (2024):** a graph index for the flow of a single driven-dissipative resonator at fixed parameters. Here graphs of branches are used for cyclic pumping of a multi-site chain.
- **Jürgensen and Rechtsman, *Phys. Rev. Lett.* 128, 113901 (2022), [arXiv:2110.08696](https://arxiv.org/abs/2110.08696):** conservative solitons whose transport follows the band Chern number.
- **Price et al., *Roadmap on Topological Photonics*, *J. Phys. Photonics* 4, 032501 (2022), [arXiv:2201.06315](https://arxiv.org/abs/2201.06315):** poses the classification of slowly modulated, bifurcated steady states.
- **Tusnin, Tikan and Kippenberg, *Phys. Rev. A* 102, 023518 (2020):** source of the chain equation.

Instability-driven motion, the failure of Chern numbers and the locking of the direction are due to the first two papers. Added here are the driven, lossy Kerr chain, the return after several cycles with the $1/p$ and $1/(q-p)$ law, the four displacement signatures at one BdG Chern number, and the static-disorder criterion.

---

## 5. Limitations and what remains open

- **Input needed:** the landing state after each fold must be computed from the dynamics, so the graph is not a prediction from bulk quantities alone. Corollary 2 avoids this only by assuming single-site jumps and no avalanche.
- **Assumptions:** Theorem 1 requires that every non-self-loop branch is a single-valued graph over a proper open interval of $S^1$ of length $< 2\pi$ and that every encountered bifurcation is isolated, transverse, and relaxes deterministically to a *unique* hyperbolically stable branch (excluding Hopf/limit-cycle attractors, chaotic attractors, and basin-boundary splitting between competing post-bifurcation attractors). Theorem 3's numerical box bound $\xi_* = 0.058018 / 0.058107$ evaluates the gradient-sign corner (plus `all +xi, k+1=-xi`, 2-neighbor corners, and 100 random corners) on a 360-angle grid for $N=32$ rather than providing an interval-arithmetic proof over the entire hypercube $[-\xi,\xi]^N$.
- **Still open:** a prediction from bulk quantities, and extending the branch-transition graph to (i) non-unique/stochastic post-bifurcation basins (Markov/weighted transition digraphs), (ii) Hopf/breather and chaotic intermediate states, (iii) full continuous fast-time dispersion $d_2 > 0$ (temporal solitons), and (iv) analytic lower bounds on the finite-$\Omega_p$ saddle-node ghost threshold for disordered chains.

---

## 6. Reproduction

Run in this folder (needs numpy, scipy, numba, matplotlib):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 run_all.py                # about 22 minutes on one core
python3 run_robustness_exact.py   # reads and updates the two results files
```

- `kerr_chain.py`: chain solver, BdG Jacobian, Chern numbers and branch-transition graph.
- `run_all.py`: Secs. 3.1, 3.2 and 3.4 and the $\Omega_p=0.04$ random draws.
- `run_robustness_exact.py`: thresholds of Sec. 3.3 and `fig_robustness_lag.png`. It keeps the saved $\Omega_p=0.005$ random draws from `results_robustness_exact.json`.
- `results_data.json`, `results_robustness_exact.json`: numerical output.
- `fig_phase_diagrams.png`, `fig_robustness_lag.png`: figures.

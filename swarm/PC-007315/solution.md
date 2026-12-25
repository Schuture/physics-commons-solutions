# PC-007315: Time-Reparametrization Softness in Random Constraint Satisfaction Problems

## Summary of Results (Verdict: `partial`)

We concretize the conjecture of Ghimenti, Berthier, Kurchan, and van Wijland (PNAS 123, e2520818123, 2026; [arXiv:2409.17121](https://arxiv.org/abs/2409.17121)) on two canonical sparse random CSP ensembles — **random $(3,3)$-regular $3$-XORSAT** (diluted $3$-spin glass) and **random Erdős–Rényi $q=4$ graph coloring / antiferromagnetic Potts** — combining exact analytical results with exact equilibrium (quiet-planted) Monte Carlo simulations, transition-matrix stationarity proofs, finite-size scaling up to $N=12000$, and the single-clock mismatch diagnostic of Pica Ciamarra ([arXiv:2610.16168](https://arxiv.org/abs/2610.16168)).

Our main findings are:

1. **Theorem 1 (Rigorous counterexample for unrestricted stationary-preserving chains with matched plateaus).** For *any* random CSP ensemble and stationary measure $\mu$ whose reference dynamics $\mathcal{L}_1$ crosses plateaus $(q_A, q_B)$ and follows a nonlinear slow parametric curve $C_B^{(1)} = F_0(C_A^{(1)}) \not\equiv (q_B/q_A) C_A^{(1)}$, adding exact global equilibrium resampling at rate $\varepsilon = \lambda / \tau_\alpha^{(1)}$ ($\mathcal{L}_\varepsilon = \mathcal{L}_1 + \varepsilon(\Pi - I)$) preserves $\mu$ (and detailed balance if $\mathcal{L}_1$ is reversible), crosses the **exact same plateau heights** $(q_A, q_B)$, yet satisfies $C_A^{(\varepsilon)}(t) = e^{-\varepsilon t} C_A^{(1)}(t)$ identically for all centered observables, all $N$, and all $t \ge 0$, producing a $\lambda$-dependent family of parametric curves $F_\lambda \neq F_0$ that linearizes to $(q_B/q_A) C_A$ as $\lambda \to \infty$ (and produces an $O(N)$ peak in $\chi_4^{(\varepsilon)}$). Because $\Pi$ is a non-local oracle (e.g., uniform $\ker_{\mathbb{F}_2}(A)$ coset shift in $T=0$ $k$-XORSAT), this rules out an unrestricted conjecture over *all* stationary-preserving chains and sharpens the question to local, finite-cluster, Kempe-chain, and non-reversible updates.

2. **Random $(3,3)$-regular $3$-XORSAT ($T_d = 0.2545 \pm 0.0005$): tight collapse across 6 relaxing reversible and non-reversible local algorithms spanning a $33\times$–$45\times$ speedup.**
   - At $T=0.30$ ($N=1500$, 100–150 instances per algorithm), single-spin Glauber (`tau05 = 3832`), 2-copy non-reversible Ichiki–Ohzeki Suwa–Todo (`tau05 = 3989`), 2-spin clause-preserving Glauber (`tau05 = 926`), 8-state joint clause heat-bath (`tau05 = 240`), **non-reversible** 8-state Suwa–Todo clause update (`tau05 = 158`), and 32-state joint two-clause heat-bath (`tau05 = 118`) collapse tightly onto a single **nonlinear** parametric curve $Q_{d2}(Q)$ (distance-2 non-clause pair overlap), $C_s(Q)$ (local clause-energy autocorrelation), $C_{\mathrm{adj}}(Q)$ (adjacent-clause satisfaction correlation), $C_{\mathrm{cl}}(Q)$ (explained by the exact identity in Proposition 2), and even the four-point susceptibility $\chi_4(Q)$.
   - Applying the clock-mismatch test of [arXiv:2610.16168](https://arxiv.org/abs/2610.16168), $\Delta \log_{10} h = \log_{10} h^{(Q_{d2})} - \log_{10} h^{(Q)}$ is consistent with zero everywhere across $Q \in [0.50, 0.90]$: $|\Delta \log_{10} h| \le 0.0052 \pm 0.0054$ across all accelerated algorithms (and $\le 0.0033 \pm 0.0037$ for `block2cl`), far smaller than the $\sim 0.10$ mismatch resolved in 3D polydisperse soft-sphere swap MC.
   - Finite-size scaling at $T=0.30$ across $N = 500, 1500, 4500, 12000$ confirms $N$-independent relaxation times, saturating $\chi_4(Q=0.50) \approx 67$ ($\chi_4/N$ drops $14\times$ from $0.076$ to $0.0056$), and a strictly non-trivial asymptotic curve $Q_{d2}(0.50) = 0.321\text{--}0.325$ (at $N=12000$: $+0.065$ above $\langle Q^2\rangle = 0.25 + \chi_4/N = 0.256$, and $-0.156$ below the linear secant $0.477$), with `block_cl_ST` and `block2cl` matching `glauber` within $0.0044 \pm 0.0031$ ($\le 1.4\sigma$).
   - **Short-time non-universality heals in the slow regime:** `clause2` preserves the chosen clause's parity, causing a $+6.0\sigma$ excess in $C_s(Q=0.95)$ ($+0.0402 \pm 0.0067$) that decays to $+0.0147 \pm 0.0108$ at $Q=0.90$ and $+0.0020 \pm 0.0139$ at $Q=0.80$.
   - At $T=0.28$ ($N=1500$, closer to $T_d = 0.2545$, $45\times$ speedup on $\tau_{0.8}$: `5916` to `133`), `glauber`, `block_cl`, `block_cl_ST`, and `block2cl` again collapse on $Q_{d2}(Q)$ to $\le 0.0037 \pm 0.0039$ for $Q \in [0.80, 0.95]$.

3. **Random Erdős–Rényi $q=4$ coloring / antiferromagnetic Potts ($G(N, c/N)$, $c_d \in (8.30, 8.35)$ at $T=0$):**
   - At $T=0$ and $c=8.0$ (below $c_d$) and $c=8.4$ (above $c_d$), single-vertex Glauber traps at a **strictly higher** kinetically blocked plateau ($Q_M = 0.651$ at $c=8.0$ for both $N=2000$ and $N=4000$, and $Q_M = 0.706$ at $c=8.4$, close to $p_{\mathrm{1block}}(c)^2 = (1 - 3e^{-c/3} + 3e^{-2c/3})^2 = 0.650, 0.687$, and above the $1$RSB value $q_{\mathrm{1RSB}}^2 = 0$ at $c=8.0$ and $0.467$ at $c=8.4$), violating the equal-plateau precondition relative to multi-vertex moves.
   - Multi-vertex moves (`edge_hb`, size-capped `kempe_small` with $K_{\max}=6$, and unrestricted single-cluster WSK/`kempe` flipping $\sim 0.42 N$ vertices per giant-cluster move) all bypass this single-vertex blocking and collapse tightly onto each other on the $S_q$-invariant distance-2 and distance-3 same-color correlations $Q_2(Q_M)$ and $Q_3(Q_M)$ for $Q_M \le 0.60$ (within $\sim 0.003$ across $N=2000$ and $N=4000$; `kempe` shows a short-time $+0.007$ excess at $Q_M=0.65$ occurring at $t \approx 3$).
   - At finite temperature $T=0.30, c=10.0$ (ergodic regime where Glauber does relax), `glauber`, `edge_hb`, and `kempe` collapse on $Q_2, Q_3$, and edge-energy autocorrelation $C_e$ for $Q_M \le 0.60$ (after a short-time $+0.031$ `kempe` excess in $C_e(0.70)$).

**Why `partial` rather than `result`:** Theorem 1 proves exact non-uniqueness only with a non-local global-resampling oracle $\Pi$, not a strictly local or finite-radius algorithm. For local and Kempe-chain dynamics, we provide strong finite-size-converged numerical evidence and exact stationarity/algebraic results, but we do **not** have a closed-form analytical proof of full $\alpha$-relaxation time-reparametrization invariance for `clause2`, `block_cl`, `block_cl_ST`, `block2cl`, or `kempe` in the joint limit $N \to \infty$, $T \downarrow T_d^+$.

---

## 1. Exact Analytical Results

### 1.1 Theorem 1 (Global-Resampling Non-Uniqueness with Matched Plateaus)

Let $(\Omega, \mu)$ be a finite state space with probability measure $\mu$ (e.g., $\mu(\sigma) \propto e^{-\beta H_G(\sigma)}$ for a CSP instance $G$ at $T>0$, or uniform over solutions $H_G(\sigma)=0$ at $T=0$). Let $\mathcal{L}_1$ be the infinitesimal generator of a continuous-time Markov chain on $\Omega$ with unique stationary measure $\mu$ ($\mu \mathcal{L}_1 = 0$, $\mathcal{L}_1 \mathbf{1} = 0$). Define the rank-$1$ equilibrium-resampling projection $(\Pi f)(\sigma) = \mu(f) = \sum_{\sigma'\in\Omega}\mu(\sigma') f(\sigma')$, and for $\varepsilon \ge 0$ define
$$\mathcal{L}_\varepsilon = \mathcal{L}_1 + \varepsilon(\Pi - I).$$

**Claims:**
1. **Valid stationary-preserving dynamics:** $\mathcal{L}_\varepsilon$ is a valid Markov generator with $\mu \mathcal{L}_\varepsilon = 0$; it obeys detailed balance with respect to $\mu$ if and only if $\mathcal{L}_1$ does.
2. **Exact correlation factorization:** For every non-constant observable $A : \Omega \to \mathbb{R}$, letting $\tilde{A} = A - \mu(A)$ and $C_A^{(\varepsilon)}(t) = \langle \tilde{A}(t)\tilde{A}(0)\rangle_\varepsilon / \langle \tilde{A}^2\rangle_\mu$,
   $$C_A^{(\varepsilon)}(t) = e^{-\varepsilon t} C_A^{(1)}(t) \qquad \forall t \ge 0,\ \forall N,\ \forall G.$$
   The same identity holds after disorder averaging over $G$ (when numerator and denominator are averaged separately, or when $\langle \tilde{A}^2\rangle_\mu$ is normalized per instance).
3. **Matched plateaus and distinct parametric curves:** Suppose along a slow-dynamics sequence ($\tau_\alpha^{(1)} / \tau_\beta \to \infty$) we have: (i) $C_A^{(1)}(t) \to q_A > 0$, $C_B^{(1)}(t) \to q_B > 0$ for $\tau_\beta \ll t \ll \tau_\alpha^{(1)}$; and (ii) $C_{A,B}^{(1)}(u\tau_\alpha^{(1)}) \to \Phi_{A,B}(u)$ with $\Phi_A$ continuous, strictly decreasing, $\Phi_A(0^+)=q_A$, $\Phi_A(\infty)=0$, defining $\Phi_B = F_0(\Phi_A)$ on $(0,q_A)$. Set $\varepsilon = \lambda / \tau_\alpha^{(1)}$ with fixed $\lambda > 0$. Then:
   - In the plateau regime ($\tau_\beta \ll t \ll \tau_\alpha^{(1)}$), $e^{-\varepsilon t} \to 1$, so $C_{A,B}^{(\varepsilon)}$ cross the **exact same plateau heights** $(q_A, q_B)$. (Choosing $\varepsilon = \omega / \tau_\alpha^{(1)}$ with $1 \ll \omega \ll \tau_\alpha^{(1)}/\tau_\beta$ gives an arbitrarily large speedup while preserving $(q_A, q_B)$.)
   - In the $\alpha$-scaling limit $t = u\tau_\alpha^{(1)}$, $\Phi_{A,B}^{(\lambda)}(u) = e^{-\lambda u}\Phi_{A,B}(u)$, defining a curve $\Phi_B^{(\lambda)} = F_\lambda(\Phi_A^{(\lambda)})$ on $(0,q_A)$.
   - As $\lambda \to \infty$ (with $s = \lambda u$ fixed), $F_\lambda(x) \to (q_B/q_A) x$ uniformly on $[0,q_A]$. Therefore, if $F_0(x) \not\equiv (q_B/q_A) x$, then $F_\lambda \not\equiv F_0$ for all sufficiently large $\lambda$ (and for every $\lambda > 0$ whenever $F_0(x)/x$ is strictly monotone on $(0,q_A)$; assuming $F_0 \in C^1$, the requirement $F_\lambda \equiv F_0$ for all $\lambda \ge 0$ implies $x F_0'(x) = F_0(x)$ by differentiating $e^{-\lambda u}\Phi_B(u) = F_0(e^{-\lambda u}\Phi_A(u))$ at $\lambda=0$).
4. **Four-point susceptibility:** For $Q(t) = N^{-1}\sum_i \sigma_i(t)\sigma_i(0)$ with $\mu(\sigma_i) = 0$ (as in the zero-field RS paramagnet of $3$-XORSAT; the same argument applies to centered spins $\tilde{\sigma}_i$), writing $Q(t)^2 = N^{-2}\sum_{i,j} A_{ij}(t)A_{ij}(0)$ with $A_{ij}(\sigma)=\sigma_i\sigma_j$ gives $\langle Q(t)^2\rangle_\varepsilon = e^{-\varepsilon t}\langle Q(t)^2\rangle_1 + (1-e^{-\varepsilon t})q_2$, where $q_2 = \mathbb{E}_{\mu\times\mu}[Q^2] = N^{-2}\sum_{i,j}\mu(\sigma_i\sigma_j)^2$ (with $i=j$ diagonal terms contributing $1/N$, so $q_2 = 1/N$ on a tree where $\mu(\sigma_i\sigma_j)=0$ for $i\neq j$). Hence
   $$\chi_4^{(\varepsilon)}(t) = N\big(\langle Q^2\rangle_\varepsilon - \langle Q\rangle_\varepsilon^2\big) = e^{-\varepsilon t}\chi_4^{(1)}(t) + N e^{-\varepsilon t}(1 - e^{-\varepsilon t})\langle Q(t)\rangle_1^2 + (1 - e^{-\varepsilon t}) N q_2,$$
   which exhibits an $O(N)$ peak on the plateau even when $\chi_4^{(1)}$ is $O(1)$.

**Proof.** (1) $(\mu\Pi)(\sigma') = \sum_\sigma \mu(\sigma)\mu(\sigma') = \mu(\sigma')$, so $\mu(\Pi - I) = 0$ and $\mu\mathcal{L}_\varepsilon = 0$; off-diagonal entries gain $\varepsilon\mu(\sigma') \ge 0$ and row sums stay $0$. Self-adjointness of $\Pi$ in $L^2(\mu)$ follows from $\mu(\sigma)\Pi(\sigma,\sigma') = \mu(\sigma)\mu(\sigma')$. (2) For all $g$, $\Pi\mathcal{L}_1 g = (\mu\mathcal{L}_1)(g)\mathbf{1} = 0$ and $\mathcal{L}_1\Pi g = \mu(g)\mathcal{L}_1\mathbf{1} = 0$, so $[\mathcal{L}_1, \Pi - I] = 0$. Hence $e^{t\mathcal{L}_\varepsilon} = e^{t\mathcal{L}_1}e^{\varepsilon t(\Pi-I)}$. On $\tilde{A}$ with $\Pi\tilde{A}=0$, $(\Pi-I)\tilde{A}=-\tilde{A}$, so $e^{t\mathcal{L}_\varepsilon}\tilde{A} = e^{-\varepsilon t} e^{t\mathcal{L}_1}\tilde{A}$. (3) Follows immediately from $e^{-\varepsilon t} = e^{-\lambda u}$; if $g(x)=F_0(x)/x$ is strictly monotone, then $e^{-\lambda u}\Phi_A(u) < \Phi_A(u)$ implies $F_\lambda(e^{-\lambda u}\Phi_A(u))/(e^{-\lambda u}\Phi_A(u)) = g(\Phi_A(u)) \neq g(e^{-\lambda u}\Phi_A(u))$, so $F_\lambda \not\equiv F_0$ for all $\lambda > 0$. (4) Apply (2) to each centered observable $\tilde{A}_{ij} = A_{ij} - \mu(A_{ij})$, noting $\langle A_{ij}(t)A_{ij}(0)\rangle_\varepsilon = e^{-\varepsilon t}\langle A_{ij}(t)A_{ij}(0)\rangle_1 + (1-e^{-\varepsilon t})\mu(A_{ij})^2$ and summing over $i,j$. $\square$

**Concrete CSP realization and scope caveat:** In $T=0$ random $k$-XORSAT ($A x = b \bmod 2$ over $\mathbb{F}_2^N$), $\Pi$ is adding a uniformly random element of $\ker_{\mathbb{F}_2}(A)$, a genuine stationary-preserving coset move; at $T>0$ on $(3,3)$-regular $3$-XORSAT, our simulations below show $F_0$ is strictly nonlinear ($Q_{d2}(0.50) = 0.321 \ll 0.477$). However, $\Pi$ is a non-local oracle. Similarly, in exploratory parallel-tempering runs at $T_0=0.30, N=1500$ ($K=10$, $T_{\max}=0.50$, swap acceptance $0.29\text{--}0.40$, $\langle E\rangle = 0.0343$ vs $\varepsilon=0.03445$), tracking slot $0$ produced a markedly elevated $Q_{d2}(0.50) \approx 0.382\text{--}0.389$ (vs $0.336$ for Glauber) and $\chi_4(0.50) \approx 140\text{--}149$ (vs $45$), though we exclude PT from the main claim because slot-0 mixes distinct walkers across temperatures and $K \propto \sqrt{N}$ implies $\tau_{\mathrm{RT}} = \mathrm{poly}(N)$ at fixed $T_0 > T_d$.

**Exact numerical check (`verify_theorem1.py`):** On an $N=6, M=6$ $3$-XORSAT instance at $T=0.35$ via `scipy.linalg.expm`: `max_stat_err = 2.26e-17`, `max_db_err = 8.67e-19`, `max_identity_err = 1.17e-15`. Claim 4 holds to machine precision: `max|mu(s_i)| = 3.90e-17`, `N*q_2 = 1.261377`, and `max_chi4_identity_err = 5.11e-14` across `eps in [0.05, 0.2, 1.0]` and `t in [0.5, 2, 10, 100]`. At matched $C_{s_0}(t^*) = 0.50$, $C_{s_0 s_1}(t^*)$ varies continuously from `0.210196` ($\varepsilon=0$) to `0.283910` ($\varepsilon=0.02$), `0.387153` ($\varepsilon=0.10$), `0.457315` ($\varepsilon=0.50$), and `0.484585` ($\varepsilon=2.00$).

### 1.2 Proposition 2 (Exact Same-Clause Pair Identity in $3$-XORSAT)

Let $s_a(t) = J_a \sigma_{i_a}(t)\sigma_{j_a}(t)\sigma_{k_a}(t) \in \{\pm 1\}$ be the parity of clause $a = \{i_a,j_a,k_a\}$, and $\tau_i(t) = \sigma_i(t)\sigma_i(0) \in \{\pm 1\}$. Since $J_a^2 = 1$ and $\tau_k^2 = 1$,
$$\tau_{i_a}(t)\tau_{j_a}(t) = \tau_{k_a}(t)\,\big[\tau_{i_a}(t)\tau_{j_a}(t)\tau_{k_a}(t)\big] = \tau_{k_a}(t)\,s_a(t)s_a(0).$$
Verified with zero error across $1000 \times 6$ random state pairs (`verify_theorem1.py`). Consequently, the same-clause pair overlap $C_{\mathrm{cl}}(t) = (3M)^{-1}\sum_a \sum_{\{i,j\}\subset a}\langle \tau_i\tau_j\rangle$ is tightly tethered to $m_s^2 Q(t)$ (at $T=0.30$, $m_s^2 = (1-2\varepsilon)^2 = 0.8669$; observed $C_{\mathrm{cl}}(0.50) = 0.4714\text{--}0.4730$ across all algorithms, sitting $+0.039$ above $m_s^2 \times 0.50 = 0.4335$ due to the positive correlation $\langle \tau_k\,\delta(s_a(t)s_a(0))\rangle$). Therefore, **non-clause distance-2 pair overlap** $Q_{d2}(t) = \langle \tau_i\tau_j\rangle_{d=2}$ (pairs sharing no clause) is the proper non-trivial structural two-time correlation to test time reparametrization in $3$-XORSAT. (Implementation note: in `xorsat_sim.cpp`, sampling `x, y` off pivot `v` uses `if (x==v) x=clauses[a][(clauses[a][0]==v)?1:0]`, creating a `(2/3, 1/3)` index-position bias within a clause; since clause variable indices are identically distributed on the random regular hypergraph, this leaves $Q_{d2}$ unbiased.)

### 1.3 Exact Equilibrium Planting and Stationarity Proofs

**Ensemble 1 — Random $(3,3)$-regular $3$-XORSAT:**
$$H(\sigma) = \sum_{a=1}^{M} \frac{1 - J_a \sigma_{i_a}\sigma_{j_a}\sigma_{k_a}}{2}, \qquad M = N,\ \sigma_i \in \{\pm 1\},$$
on a simple random $3$-regular $3$-hypergraph (cf. Franz, Mézard, Ricci-Tersenghi, Weigt, Zecchina, EPL 55, 465 (2001), [cond-mat/0103026](https://arxiv.org/abs/cond-mat/0103026)). Note the factor of $2$ energy unit relative to $\pm J$ Ising spins: $T_{\mathrm{ours}} = T_{\mathrm{Ising}}/2$. By the $\mathbb{Z}_2$ gauge symmetry $\sigma_i \mapsto \sigma_i\sigma_i^*$, $J_a \mapsto J_a \sigma_{i_a}^*\sigma_{j_a}^*\sigma_{k_a}^*$, setting $\sigma_i(0)=+1$ and drawing $J_a = s_a(0) = 1 - 2 e_a(0)$ with $e_a(0) \sim \mathrm{Bernoulli}(\varepsilon)$, $\varepsilon = (1+e^{1/T})^{-1}$, yields likelihood ratio $P_{\mathrm{pl}}/P_{\mathrm{true}} = Z_{G,J}(\beta)/Z_{\mathrm{ann}}(\beta)$ with $Z_{\mathrm{ann}} = (1+e^{-\beta})^N$. Both simulation temperatures ($T=0.30, 0.28$) lie strictly above the $1$RSB dynamic transition $T_d = 0.2545 \pm 0.0005$ (Sec. 2), where quiet planting is exact in the RS paramagnetic phase; we additionally burn in for $20$ Glauber sweeps and verify $\langle E(0)\rangle, \langle E(t_{\mathrm{end}})\rangle = \varepsilon(T)$.

**Algorithms for $3$-XORSAT (1 sweep = $N$ proposals):**
- `glauber`: single-spin heat-bath (reversible).
- `clause2`: pick random clause $a$, flip 2 of its 3 spins with Glauber probability (preserves $s_a$, reversible).
- `clause3`: pick random clause $a$, flip all 3 spins with Glauber probability (flips $s_a$; reversible; at `param=1.0` without single-spin flips it is kinetically jammed at $Q(5000)=0.9983$).
- `block_cl`: exact 8-state joint heat-bath on the 3 spins of a random clause (reversible).
- `block_cl_ST`: non-reversible Suwa–Todo cyclic allocation ([arXiv:1007.2262](https://arxiv.org/abs/1007.2262)) on the 8 **fixed absolute** spin states of a random clause, shifted mod $1$ by $w_{k_0} = \max_s w_s$. Satisfies global balance without detailed balance.
- `block2cl`: exact $2^5=32$-state joint heat-bath on the union of two distinct clauses sharing a random vertex (reversible).
- `ichiki`: non-reversible 2-copy coupled Suwa–Todo 4-state vortex on fixed absolute states $\{(+,+),(+,-),(-,-),(-,+)\}$ (discrete analog of Ohzeki & Ichiki 2015, cited as [68] in [arXiv:2409.17121](https://arxiv.org/abs/2409.17121)), using an independent second disorder instance `g2`.

**Ensemble 2 — Random Erdős–Rényi $q=4$ coloring / AF Potts:**
$$H(\sigma) = \sum_{(i,j)\in E} \delta_{\sigma_i,\sigma_j}, \qquad \sigma_i \in \{0,1,2,3\},$$
on $G(N, c/N)$ (cf. Zdeborová & Krzakala, PRE 76, 031131 (2007), [arXiv:0704.1269](https://arxiv.org/abs/0704.1269)). Planting draws uniform $\sigma_i \in \{0,\dots,q-1\}$ (introducing an $O(1/\sqrt{N})$ color-class-size tilt from uniform pair sampling, while remaining exact Boltzmann for the generated graph), $\mathrm{Poisson}(m_{\mathrm{tot}} f_{\mathrm{same}})$ monochromatic edges, and $\mathrm{Poisson}(m_{\mathrm{tot}}(1-f_{\mathrm{same}}))$ bichromatic edges ($m_{\mathrm{tot}} = cN/2$, $f_{\mathrm{same}} = w/(q-1+w)$, $w = e^{-1/T}$), rejecting self-loops and multi-edges. Observables are $S_q$-invariant: partition overlap $Q_M = (q^2 \sum_{a,b} q_{ab}^2 - 1)/(q-1)$ where $q_{ab} = N^{-1}\sum_i \delta_{\sigma_i(0),a}\delta_{\sigma_i(t),b}$ (at random finite $N$, $Q_M(0) \approx 1 + q/N$ and $Q_M(\infty) = (q+1)/N = O(q/N)$), baseline-shifted distance-2 and distance-3 same-color pair correlations $Q_{2,3}(t) = (P(\sigma_u(0)=\sigma_v(0)\wedge\sigma_u(t)=\sigma_v(t)) - f_{2,3}^{(0)}/q)/(f_{2,3}^{(0)}(1-1/q))$, and edge-energy autocorrelation $C_e(t)$. *(Note: subtracting $f_{2,3}^{(0)}/q$ instead of $(f_{2,3}^{(0)})^2$ leaves nonzero $t\to\infty$ floors $Q_2(\infty) = +0.1111$ and $Q_3(\infty) = -0.0370$ at $c=8, T=0$, and $+0.1009, -0.0321$ at $c=10, T=0.30$; because this is a fixed affine rescaling, algorithm collapse is identical — e.g., at $c=8, N=2000, Q_M=0.50$, the strictly connected values $(Q_{2,3}-Q_{2,3}(\infty))/(1-Q_{2,3}(\infty))$ are $Q_2^{\mathrm{conn}} = 0.5623/0.5653/0.5635$ and $Q_3^{\mathrm{conn}} = 0.5816/0.5825/0.5817$ for `edge_hb`/`kempe_small`/`kempe`.)*

**Algorithms for $q=4$ coloring (1 sweep = $N$ vertex/edge proposals plus optional cluster attempts):**
- `glauber`: single-vertex heat-bath.
- `edge_hb`: exact $q^2=16$-state joint heat-bath on both endpoints of a random edge.
- `kempe` / `kempe_small`: single-vertex Glauber sweep plus $n_c$ single-cluster Wang–Swendsen–Kotecký (WSK; PRL 63, 109 (1989)) / Kempe-chain moves: pick uniform vertex $i$ and partner color $b \neq \sigma_i$, grow the connected component $C$ of $i$ in the bichromatic $(a,b)$ subgraph keeping each bichromatic edge independently with probability $p_{\mathrm{bond}} = 1 - w$ (never bonding monochromatic edges). In `kempe_small`, flip $C$ iff $|C| \le K_{\max}=6$. Because any boundary edge $(u\in C, v\notin C)$ with $\sigma_v\in\{a,b\}$ contributes factor $1-p_{\mathrm{bond}}=w$ when switching bichromatic $\to$ monochromatic and factor $1$ in reverse, and $|C|$ is identical before and after the flip, $\pi(x)P(x\to y) = \pi(y)P(y\to x)$ holds **exactly** for all $T \ge 0$ and all $K_{\max}$.

**Exact transition-matrix verification (`verify_balance.py`):**

| Model / $T$ | Update | $\max|\sum_j P_{ij}-1|$ | $\|\pi P - \pi\|_\infty$ | $\max|\pi_i P_{ij} - \pi_j P_{ji}|$ |
|---|---|---:|---:|---:|
| $3$-XORSAT $N=6, T=0.30$ | `glauber` | `1.11e-16` | `1.39e-17` | `1.08e-19` |
| $3$-XORSAT $N=6, T=0.30$ | `clause2` | `2.22e-16` | `2.78e-17` | `6.78e-21` |
| $3$-XORSAT $N=6, T=0.30$ | `clause3` | `0.00e+00` | `1.39e-17` | `1.08e-19` |
| $3$-XORSAT $N=6, T=0.30$ | `block_cl` | `2.22e-16` | `2.78e-17` | `2.17e-19` |
| $3$-XORSAT $N=6, T=0.30$ | `block_cl_ST` | `2.68e-11` | `1.39e-17` | **`2.15e-03`** (non-rev.) |
| $3$-XORSAT $N=6, T=0.30$ | `block2cl` | `2.22e-16` | `2.78e-17` | `6.51e-19` |
| $3$-XORSAT $N=6, T=1.50$ | `block_cl_ST` | `1.89e-15` | `1.39e-17` | **`1.34e-02`** (non-rev.) |
| $3$-XORSAT $N=3\times 2, T=1.50$ | `ichiki_ST` | `1.22e-15` | `3.47e-18` | **`2.64e-03`** (non-rev.) |
| Potts $N=4, q=3, T=0.50$ | `kempe_1cl` | `1.11e-16` | `1.39e-17` | `2.17e-19` |
| Potts $N=4, q=3, T=0.50$ | `kempe_K2` | `1.11e-16` | `1.39e-17` | `2.17e-19` |
| Potts $N=4, q=3, T=0.50$ | `edge_hb` | `2.22e-16` | `2.78e-17` | `4.34e-19` |
| Potts $N=4, q=3, T=0.00$ | `kempe_1cl`, `kempe_K2`, `edge_hb` | `0.00e+00` | `0.00e+00` | `0.00e+00` |

(The `2.68e-11` row-sum rounding in `block_cl_ST` at $T=0.30$ comes from dividing an overlap by the smallest Boltzmann weight $w_{c_{\mathrm{cur}}}$ inside a cyclic sum of size $1$; stationary error remains `1.39e-17`.)

---

## 2. Nishimori $m=1$ 1RSB Dynamic Thresholds (`compute_thresholds.py`)

Population dynamics on the planted tree (averaging the last 20/15 iterations; $M=80000$, 200 iters for $3$-XORSAT; $M=40000$, 150 iters with exact $S_{q-1}$ symmetrization for $q=4$ coloring):

- **$(3,3)$-regular $3$-XORSAT ($H = \#\text{unsat}$):** $T = 0.254 \implies q_{\mathrm{EA}} = 0.9601 \pm 0.0023$; $T = 0.255 \implies q_{\mathrm{EA}} = 0$. Hence **$T_d = 0.2545 \pm 0.0005$** ($2T_d = 0.509 \pm 0.001$, matching Franz et al. 2001). Exact paramagnetic energy: $\varepsilon(0.30) = 0.03445$, $\varepsilon(0.28) = 0.02735$; RS entropy $s_{\mathrm{RS}}(T) = \ln(1+e^{-1/T}) + \varepsilon/T > 0$ for all $T>0$.
- **ER $q=4$ proper coloring ($T=0$):** $c = 8.30 \implies q_{\mathrm{1RSB}} = 0.0087 \pm 0.0027$; $c = 8.35 \implies q_{\mathrm{1RSB}} = 0.6235 \pm 0.0020$; $c = 8.40 \implies q_{\mathrm{1RSB}} = 0.6837 \pm 0.0022$. Hence **$c_d \in (8.30, 8.35)$**. Meanwhile, the exact fraction of vertices seeing all $q-1=3$ other colors among their neighbors in a planted proper $4$-coloring is
  $$p_{\mathrm{1block}}(c) = \mathbb{E}_{d\sim\mathrm{Poi}(c)}\!\left[1 - 3\left(\tfrac{2}{3}\right)^d + 3\left(\tfrac{1}{3}\right)^d\right] = 1 - 3e^{-c/3} + 3e^{-2c/3},$$
  giving $p_{\mathrm{1block}}(8.0)^2 = 0.6497$ and $p_{\mathrm{1block}}(8.4)^2 = 0.6867$ (whereas $q_{\mathrm{1RSB}}^2 = 0$ at $c=8.0$ and $0.467$ at $c=8.4$).

**Exact equilibrium sanity checks in MC:**
- $3$-XORSAT $T=0.30$ ($\varepsilon = 0.03445$): $E_0 = 0.03464\text{--}0.03469$, $E_{\mathrm{end}} = 0.03350\text{--}0.03469$.
- $3$-XORSAT $T=0.28$ ($\varepsilon = 0.02735$): $E_0 = 0.02680$, $E_{\mathrm{end}} = 0.02614\text{--}0.02730$.
- Coloring $q=4, c=8.0, T=0$: $E \equiv 0$; exact tree $f_2^{(0)} = 1/3 = 0.3333$ (obs. `0.3329`), $f_3^{(0)} = 2/9 = 0.2222$ (obs. `0.2218`).
- Coloring $q=4, c=10.0, T=0.30$: exact $p_{\mathrm{same,eq}} = w/(3+w) = 0.01175$ (obs. $E_0 = 0.01148$, $E_{\mathrm{end}} = 0.01164\text{--}0.01171$); exact tree $f_2^{(0)} = \frac{1}{4} + \frac{3}{4}r^2 = 0.3257$ (obs. `0.3242`), $f_3^{(0)} = \frac{1}{4} + \frac{3}{4}r^3 = 0.2260$ (obs. `0.2252`), where $r = (w-1)/(3+w)$.

---

## 3. Main Results: Random $(3,3)$-Regular $3$-XORSAT

### 3.1 Seven Algorithms at $T=0.30, N=1500$ (500-resample instance-level bootstrap)

| Algorithm | $n_{\mathrm{inst}}$ | $\tau_{0.8}$ | $\tau_{0.5}$ | Speedup vs Glauber | $E_{\mathrm{end}}$ | Note |
|---|---:|---:|---:|---:|---:|---|
| `clause3` | 100 | — | — | jammed | 0.03469 | $Q(5000)=0.9983$ (no single-spin moves) |
| `glauber` | 150 | 775.5 | 3832.1 | $1.00\times$ | 0.03437 | reference, reversible |
| `ichiki` | 100 | 793.3 | 3988.9 | $0.96\times$ | 0.03397 | non-reversible 2-copy |
| `clause2` | 150 | 187.0 | 925.6 | $4.14\times$ | 0.03350 | reversible 2-spin |
| `block_cl` | 150 | 50.0 | 240.2 | $16.0\times$ | 0.03370 | reversible 3-spin HB |
| `block_cl_ST` | 150 | 30.9 | 158.3 | $24.2\times$ | 0.03461 | non-reversible 3-spin ST |
| `block2cl` | 150 | 23.6 | 117.6 | $32.6\times$ | 0.03425 | reversible 5-spin HB |

Parametric collapse in $Q_{d2}(Q)$, $C_s(Q)$, and $\chi_4(Q)$ (differences relative to `glauber` in parentheses, $\pm$ bootstrap SE):

| $Q$ | $Q_{d2}$: `glauber` | `ichiki` | `clause2` | `block_cl` | `block_cl_ST` | `block2cl` |
|---:|---:|---:|---:|---:|---:|---:|
| 0.95 | 0.9065 | 0.9065 (`+0.0001±0.0008`) | 0.9069 (`+0.0003±0.0007`) | 0.9059 (`-0.0007±0.0007`) | 0.9066 (`+0.0001±0.0007`) | 0.9063 (`-0.0002±0.0007`) |
| 0.90 | 0.8248 | 0.8249 (`+0.0005±0.0012`) | 0.8250 (`+0.0003±0.0012`) | 0.8252 (`+0.0004±0.0010`) | 0.8246 (`-0.0002±0.0011`) | 0.8248 (`+0.0001±0.0010`) |
| 0.80 | 0.6812 | 0.6809 (`-0.0002±0.0015`) | 0.6813 (`+0.0002±0.0014`) | 0.6817 (`+0.0005±0.0014`) | 0.6821 (`+0.0011±0.0015`) | 0.6813 (`+0.0001±0.0014`) |
| 0.70 | 0.5531 | 0.5528 (`+0.0000±0.0022`) | 0.5548 (`+0.0018±0.0019`) | 0.5555 (`+0.0025±0.0020`) | 0.5530 (`+0.0001±0.0021`) | 0.5548 (`+0.0018±0.0019`) |
| 0.60 | 0.4394 | 0.4394 (`+0.0004±0.0028`) | 0.4408 (`+0.0016±0.0029`) | 0.4397 (`+0.0004±0.0023`) | 0.4379 (`-0.0014±0.0027`) | 0.4386 (`-0.0006±0.0025`) |
| 0.50 | 0.3367 | 0.3372 (`+0.0008±0.0038`) | 0.3401 (`+0.0035±0.0032`) | 0.3363 (`-0.0002±0.0031`) | 0.3362 (`-0.0003±0.0034`) | 0.3364 (`-0.0000±0.0031`) |
| 0.40 | 0.2450 | 0.2490 (`+0.0038±0.0043`) | 0.2491 (`+0.0043±0.0040`) | 0.2462 (`+0.0015±0.0039`) | 0.2427 (`-0.0019±0.0040`) | 0.2441 (`-0.0005±0.0038`) |

- **Short-time non-universality vs slow-regime collapse in $C_s(Q)$:** At $Q=0.95$, `clause2` preserves the chosen clause's parity and sits $+0.0402 \pm 0.0067$ (**$6.0\sigma$**) above `glauber` (`0.4524` vs `0.4131`, and `C_adj` = `0.5023` vs `0.4813`). By $Q=0.90$ this shrinks to $+0.0147 \pm 0.0108$ (`0.2319` vs `0.2166`), and by $Q=0.80$ all 6 algorithms agree within $0.4\sigma$ (`0.0717` to `0.0762`, SE `0.014–0.016`). By $Q=0.50$, $C_s \approx 0.003$ (already largely decayed at $T=0.30$).
- **Four-point susceptibility $\chi_4(Q)$:** Unlike swap MC in 3D hard spheres ([arXiv:2610.16168](https://arxiv.org/abs/2610.16168)), $\chi_4(Q)$ collapses within $\sim 1.2\sigma$ across all 6 algorithms: at $Q=0.70$, `19.8±2.1` (`glauber`), `19.1±2.6` (`ichiki`), `21.5±2.3` (`clause2`), `21.7±2.1` (`block_cl`), `21.2±2.3` (`block_cl_ST`), `20.8±2.1` (`block2cl`); at $Q=0.50$, `45.3±4.7`, `41.2±5.4`, `45.0±4.5`, `41.1±4.0`, `38.8±3.9`, `42.5±4.4`.
- **Same-clause overlap $C_{\mathrm{cl}}(Q)$:** matches across all algorithms to $\le 0.0018$ (`Q=0.50`: `0.4714–0.4730`, SE `0.0005–0.0008`), reflecting Proposition 2.

**Single-clock mismatch test ($\Delta \log_{10} h = \log_{10} h^{(Q_{d2})} - \log_{10} h^{(Q)}$, metric of [arXiv:2610.16168](https://arxiv.org/abs/2610.16168)):**

| Algorithm | $Q=0.90$ | $Q=0.85$ | $Q=0.80$ | $Q=0.70$ | $Q=0.60$ | $Q=0.50$ |
|---|---:|---:|---:|---:|---:|---:|
| `ichiki` | `-0.0003±0.0080` | `-0.0028±0.0048` | `+0.0010±0.0043` | `+0.0015±0.0044` | `+0.0002±0.0053` | `+0.0004±0.0061` |
| `clause2` | `-0.0014±0.0081` | `-0.0016±0.0047` | `-0.0002±0.0046` | `-0.0034±0.0038` | `+0.0002±0.0049` | `-0.0052±0.0054` |
| `block_cl` | `-0.0026±0.0071` | `-0.0024±0.0042` | `-0.0019±0.0050` | `-0.0047±0.0039` | `+0.0009±0.0044` | `+0.0009±0.0053` |
| `block_cl_ST` | `+0.0004±0.0067` | `-0.0049±0.0047` | `-0.0023±0.0046` | `+0.0002±0.0043` | `+0.0029±0.0055` | `+0.0017±0.0059` |
| `block2cl` | `+0.0004±0.0071` | `+0.0005±0.0047` | `-0.0020±0.0049` | `-0.0033±0.0037` | `+0.0015±0.0047` | `+0.0007±0.0053` |

Every single point is within $1.3\sigma$ of zero ($|\Delta\log_{10} h| \le 0.0052$; largest $|z| = 1.23$ for `block_cl` at $Q=0.70$). (For $C_s$, the clock mismatch SEs are larger, `0.04–0.24`, because $C_s$ decays close to $0$ at $T=0.30$.)

### 3.2 Finite-Size Scaling at $T=0.30$ ($N = 500, 1500, 4500, 12000$)

| $N$ | Algo ($n_{\mathrm{inst}}$) | $\tau_{0.5}$ | $Q_{d2}(0.50)$ | $\Delta Q_{d2}$ vs Glauber | $\chi_4(0.50)$ | $\chi_4/N$ | $Q_{d2} - \langle Q^2\rangle$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| 500 | `glauber` (200) | 4276 | `0.3705±0.0043` | — | `38.2±2.9` | 0.0764 | `+0.0441` |
| 500 | `block2cl` (200) | 126 | `0.3617±0.0038` | `-0.0088±0.0057` | `34.0±2.5` | 0.0681 | `+0.0436` |
| 1500 | `glauber` (150) | 3832 | `0.3367±0.0024` | — | `45.3±4.7` | 0.0302 | `+0.0565` |
| 1500 | `block_cl_ST` (150) | 158 | `0.3362±0.0021` | `-0.0003±0.0034` | `38.8±3.9` | 0.0259 | `+0.0603` |
| 1500 | `block2cl` (150) | 118 | `0.3364±0.0023` | `-0.0000±0.0031` | `42.5±4.5` | 0.0283 | `+0.0581` |
| 4500 | `glauber` (60) | 4011 | `0.3278±0.0020` | — | `62.1±11.1` | 0.0138 | `+0.0640` |
| 4500 | `block_cl_ST` (80) | 153 | `0.3295±0.0015` | `+0.0018±0.0025` | `58.7±7.6` | 0.0130 | `+0.0664` |
| 4500 | `block2cl` (80) | 127 | `0.3282±0.0016` | `+0.0004±0.0025` | `68.3±9.2` | 0.0152 | `+0.0630` |
| 12000 | `glauber` (15) | 4275 | `0.3254±0.0025` | — | `69.4±19.4` | 0.0058 | `+0.0696` |
| 12000 | `block_cl_ST` (30) | 166 | `0.3219±0.0014` | `-0.0034±0.0028` | `65.5±11.8` | 0.0055 | `+0.0665` |
| 12000 | `block2cl` (30) | 130 | `0.3209±0.0018` | `-0.0044±0.0031` | `67.1±13.5` | 0.0056 | `+0.0653` |

*(Non-triviality check: at $N=12000$, $Q_{d2}(0.50) = 0.3209$ lies $+0.0653$ above the independent-plus-global-variance value $0.25 + \chi_4/N = 0.2556$, and $-0.1562$ below the linear secant $(Q_{d2}(0.95)/0.95)\times 0.50 = 0.4771$. Thus the collapsed curve encodes genuine thermodynamic-limit spatial dynamic correlations, neither trivial $Q^2$ nor trivial linear jumping.)*

### 3.3 Deeper Shoulder Closer to $T_d$: $T=0.28, N=1500$ ($n_{\mathrm{inst}}=60$ each)

At $T=0.28 \approx 1.10\,T_d$, `glauber` exhibits a pronounced slow shoulder ($Q(100)=0.9611$, $Q(316)=0.9453$, $Q(1000)=0.9146$, $Q(10000)=0.7391$, $\tau_{0.8}=5916$), while accelerated local updates reach $Q < 0.3$ ($\tau_{0.8}$: `block_cl = 297`, `block_cl_ST = 175`, `block2cl = 133`, a **$44.6\times$ speedup**). Across the jointly covered range $Q \in [0.80, 0.95]$, all four algorithms collapse on both $Q_{d2}(Q)$ and $C_s(Q)$:

- $Q_{d2}(0.95)$: `0.9094` (`glauber`), `0.9093` (`block_cl`), `0.9097` (`block_cl_ST`), `0.9089` (`block2cl`); max $|\Delta| = 0.0005$ vs `glauber` (bootstrap diff SE `0.0011–0.0013`).
- $Q_{d2}(0.85)$: `0.7593`, `0.7603`, `0.7609`, `0.7602`; max $|\Delta| = 0.0016$ vs `glauber` (bootstrap diff SE `0.0020–0.0023`).
- $Q_{d2}(0.80)$: `0.6927`, `0.6951`, `0.6926`, `0.6964`; max $|\Delta| = 0.0037$ vs `glauber` (bootstrap diff SE `0.0032–0.0039`).
- $Q_{d2}(0.50)$ (3 fast algos): `0.3832` (`block_cl`), `0.3798` (`block_cl_ST`), `0.3876` (`block2cl`); $C_s(0.50)$: `0.049`, `0.054`, `0.068`; $\chi_4(0.50)$: `131.7`, `128.3`, `149.9`.

---

## 4. Main Results: Random Erdős–Rényi $q=4$ Coloring ($G(N, c/N)$)

### 4.1 Proper $q=4$ Coloring ($T=0$): Glauber Plateau Mismatch vs Multi-Vertex Collapse

At $T=0$, single-vertex Glauber freezes at a **higher** plateau than multi-vertex updates both below $c_d$ ($c=8.0$) and above $c_d$ ($c=8.4$), violating the equal-plateau precondition:

| $(c, N, n_{\mathrm{inst}})$ | Algorithm | $Q_M(10)$ | $Q_M(100)$ | $Q_M(1000)$ | $Q_M(t_{\mathrm{end}})$ | $\langle\text{cl work}\rangle / N$ |
|---|---|---:|---:|---:|---:|---:|
| $(8.0, 2000, 60)$ | `glauber` | 0.6865 | 0.6530 | 0.6513 | 0.6539 | 0.0 |
| $(8.0, 2000, 60)$ | `edge_hb` | 0.6213 | 0.5517 | 0.5056 | 0.4926 | 0.0 |
| $(8.0, 2000, 60)$ | `kempe_small` ($K_{\max}=6$) | 0.6782 | 0.5960 | 0.4977 | 0.4514 | 3.4 |
| $(8.0, 2000, 60)$ | `kempe` (unrestricted) | 0.5937 | 0.4895 | 0.3987 | 0.3448 | 1665.6 |
| $(8.0, 4000, 30)$ | `glauber` | 0.6881 | 0.6544 | 0.6505 | 0.6489 | 0.0 |
| $(8.0, 4000, 30)$ | `kempe_small` ($K_{\max}=6$) | 0.6826 | 0.6182 | 0.5156 | 0.4669 | 1.7 |
| $(8.0, 4000, 30)$ | `kempe` (unrestricted) | 0.5975 | 0.4845 | 0.3859 | 0.3307 | 1663.5 |
| $(8.4, 2000, 40)$ | `glauber` | 0.7272 | 0.7119 | 0.7050 | 0.7062 | 0.0 |
| $(8.4, 2000, 40)$ | `kempe_small` ($K_{\max}=6$) | 0.7208 | 0.6623 | 0.5917 | 0.5630 | 3.8 |
| $(8.4, 2000, 40)$ | `kempe` (unrestricted) | 0.6597 | 0.5867 | 0.5405 | 0.5244 | 1708.9 |

The Glauber plateau matches the single-vertex $1$-blocking estimate $p_{\mathrm{1block}}(c)^2$ ($0.650$ at $c=8.0$, $0.687$ at $c=8.4$, slightly lifted by rattling correlation), far above $q_{\mathrm{1RSB}}^2$ ($0$ at $c=8.0$, $0.467$ at $c=8.4$). Note that at $c=8.0 < c_d$, the multi-vertex runs decay smoothly without a flat $q_{\mathrm{1RSB}}^2=0$ plateau (while `glauber` remains frozen at `0.651`). Meanwhile, `edge_hb`, `kempe_small`, and unrestricted `kempe` (which flips giant bichromatic components of size $\sim 0.42 N$ per move!) collapse onto each other on $Q_2(Q_M)$ and $Q_3(Q_M)$:

- **$c=8.0, N=2000$:** at $Q_M=0.60$, $Q_2 =$ `0.6998±0.0016` (`edge_hb`), `0.6995±0.0018` (`kempe_small`), `0.7023±0.0020` (`kempe`); $Q_3 =$ `0.6766±0.0021`, `0.6785±0.0016`, `0.6741±0.0021`. At $Q_M=0.50$, $Q_2 =$ `0.6109±0.0023`, `0.6136±0.0022`, `0.6120±0.0017`; $Q_3 =$ `0.5661±0.0023`, `0.5670±0.0020`, `0.5662±0.0025`.
- **$c=8.0, N=4000$:** at $Q_M=0.60$, $Q_2 =$ `0.7020±0.0014` (`kempe_small`), `0.7037±0.0016` (`kempe`); at $Q_M=0.50$, $Q_2 =$ `0.6140±0.0020`, `0.6148±0.0020`; $Q_3 =$ `0.5665±0.0019`, `0.5699±0.0019`. (Short-time `kempe` excess at $Q_M=0.65$: `+0.0075` at $N=4000$, occurring around $t \approx 3$.)
- **$c=8.4, N=2000$:** at $Q_M=0.60$, $Q_2 =$ `0.6989±0.0022` (`kempe_small`), `0.6990±0.0021` (`kempe`); $Q_3 =$ `0.6745±0.0028`, `0.6699±0.0020`.

### 4.2 Finite-$T$ Ergodic $q=4$ Coloring ($c=10.0, T=0.30, N=2000, n_{\mathrm{inst}}=50$)

All three algorithms (`glauber`, `edge_hb`, `kempe` with $2$ WSK clusters/sweep) relax to $Q_M \approx 0.49$ by $t=1500$ with $E_{\mathrm{end}} = 0.01164\text{--}0.01171$ (exact `0.01175`). After a short-time `kempe` excess in $C_e(0.70)$ (`0.3897±0.0083` vs `0.3585±0.0086` for `glauber` and `0.3463±0.0087` for `edge_hb`), all three collapse for $Q_M \le 0.60$: at $Q_M=0.50$, $Q_2 =$ `0.5939±0.0018`, `0.5936±0.0022`, `0.5929±0.0023`; $Q_3 =$ `0.5454±0.0028`, `0.5435±0.0029`, `0.5435±0.0025`; $C_e =$ `0.1467±0.0055`, `0.1527±0.0061`, `0.1497±0.0052`.

---

## 5. Limitations and Open Questions

1. **Theorem 1 uses a non-local oracle $\Pi$:** it leaves open whether any strictly local (bounded-radius) reversible or non-reversible algorithm, or Kempe-chain algorithm, produces a genuinely algorithm-dependent asymptotic slow parametric curve as $N \to \infty$ and $T \downarrow T_d^+$.
2. **No closed-form $\alpha$-relaxation proof for local multi-spin updates:** proving exact update-rule independence of the full $\alpha$-relaxation parametric curve (beyond the local $\beta$/von Schweidler regime) for `clause2`, `block_cl`, `block_cl_ST`, `block2cl`, and `kempe` remains open.
3. **Proximity to $T_d$ and energy correlation $C_s$:** our full-decay $3$-XORSAT simulations sit at $T=0.30 \approx 1.18\,T_d$ (and $T=0.28 \approx 1.10\,T_d$, where `glauber` reaches only $Q=0.74$ in $10^4$ sweeps), where $C_s$ decays substantially before $Q$ leaves its shoulder; testing `C_s` deep inside a flat, long-lived energy plateau requires $T$ closer to $T_d = 0.2545$.
4. **Coloring scope:** at $c=8.0, T=0$, `kempe` reached $Q_M=0.33$ in $4000$ sweeps (not full decay to $0$); at $c=8.4$, we did not independently compute $c_K$ (only $c_d \in (8.30, 8.35)$) or run a second system size; and at $c=10.0, T=0.30$, we ran only $N=2000$ and reached $Q_M=0.49$.
5. **Minor caveat on `ichiki` and `block_cl_ST`:** `ichiki` at $T=0.30$ provided no speedup (`0.96×`) because the 4-state minimum weight is small; non-reversible acceleration came from `block_cl_ST` ($1.5\times$ faster than reversible `block_cl`, $24\times$ over `glauber`). Note also that small-$N$ `block_cl_ST` at $T=0.30$ had `row_err = 2.68e-11` (from floating-point cancellation at the smallest weight) while `stat_err = 1.39e-17`.

---

## 6. Files and Exact Reproduce Commands

All files live in `submission/PC-007315/`:
- `xorsat_sim.cpp` — C++17 equilibrium simulator for $(3,l)$-regular $3$-XORSAT (7 updates + per-instance dump).
- `coloring_sim.cpp` — C++17 equilibrium simulator for ER $q$-coloring / AF Potts (4 updates + per-instance dump).
- `verify_balance.py` — exact transition-matrix row-sum, stationarity, and detailed-balance verifier.
- `verify_theorem1.py` — exact `expm` verification of Theorem 1 and Proposition 2.
- `compute_thresholds.py` — Nishimori $m=1$ 1RSB population dynamics for $T_d$ ($3$-XORSAT) and $c_d, p_{\mathrm{1block}}$ (ER $q=4$ coloring).
- `analyze.py` — instance-level bootstrap parametric & clock-mismatch analysis producing `data/summary.json`.
- `run_all.sh` — end-to-end single-core reproduction script (~25 min total).
- `data/` — compact `.dat` mean+SE tables for all 32 production runs plus `summary.json`.

**Exact commands (run from workspace root):**
```bash
# Fast exact analytical & stationarity checks (< 2 min):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-007315/verify_balance.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-007315/verify_theorem1.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-007315/compute_thresholds.py

# Full simulation + bootstrap reproduction (~25 min, 1 CPU core):
bash submission/PC-007315/run_all.sh
```

## 7. References (Opened in This Session)

1. F. Ghimenti, L. Berthier, J. Kurchan, and F. van Wijland, *"Clever algorithms for glasses work by time reparametrization"*, Proc. Natl. Acad. Sci. U.S.A. **123** (4), e2520818123 (2026); [arXiv:2409.17121](https://arxiv.org/abs/2409.17121) (full PDF read, incl. SI).
2. M. Pica Ciamarra, *"Length-scale dependence of collective time reparameterization in swap dynamics"*, [arXiv:2610.16168v1](https://arxiv.org/abs/2610.16168) (12 Oct 2026; J. Chem. Phys. DOI `10.1063/5.0356410`) (full PDF read).
3. L. dos Santos Vitoria, *"Time reparametrization across kinetic rules in a glass-forming liquid"*, [arXiv:2611.17092v1](https://arxiv.org/abs/2611.17092) (12 Nov 2026) (full PDF read).
4. R. Cipolloni and L. F. Cugliandolo, *"Coupling spherical $p$-spin systems"*, [arXiv:2609.17522](https://arxiv.org/abs/2609.17522) (Sep 2026) (abstract read).
5. S. Franz, M. Mézard, F. Ricci-Tersenghi, M. Weigt, and R. Zecchina, *"A ferromagnet with a glass transition"*, Europhys. Lett. **55**, 465 (2001); [arXiv:cond-mat/0103026](https://arxiv.org/abs/cond-mat/0103026) (abstract read).
6. L. Zdeborová and F. Krzakala, *"Phase transitions in the coloring of random graphs"*, Phys. Rev. E **76**, 031131 (2007); [arXiv:0704.1269](https://arxiv.org/abs/0704.1269) (abstract read).
7. H. Suwa and S. Todo, *"Markov chain Monte Carlo method without detailed balance"*, Phys. Rev. Lett. **105**, 120603 (2010); [arXiv:1007.2262](https://arxiv.org/abs/1007.2262) (abstract read).
8. M. Ohzeki and A. Ichiki, Phys. Rev. E **92**, 012105 (2015) (cited as ref. [68] in [arXiv:2409.17121](https://arxiv.org/abs/2409.17121)).
9. J.-S. Wang, R. H. Swendsen, and R. Kotecký, *"Antiferromagnetic Potts models"*, Phys. Rev. Lett. **63**, 109 (1989) (bibliographic summary verified via web search).

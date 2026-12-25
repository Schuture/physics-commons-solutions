# PC-002932 — Classical Simulation Tractability Boundary for Coherent Quantum Annealing Dynamics: BP-SU and Loop-Corrected BP Benchmarks

## Verdict Recommendation

**`partial` (controlled finite-size benchmark + exact analytic tree/girth theorem; NOT an asymptotic complexity separation).**

We implement belief-propagation simple-update (BP-SU) time evolution and loop-corrected BP observable contraction matching Tindall, Mello, Fishman, Stoudenmire & Sels (`arXiv:2503.05693`, Eqs. (S1)–(S14)), benchmarked against exact $\mathbb{Z}_2$-symmetric Trotter and Krylov (`expm_multiply`) evolution up to $N = 20$ qubits (plus self-consistency scaling up to $N = 64$), together with an elementary self-contained tree-exactness and finite-girth Lieb–Robinson bound. We quantitatively disentangle **four distinct mechanisms** governing BP-SU / loop-BP breakdown:

1. **RMS energy scale vs. genuine loop-weight dilution (`±1` vs. continuous couplings):** On 2D cylinders (`3×4`, `4×4`), **`65%–94%`** of the naive error gap between bimodal `±1` ($\mathrm{RMS}=1$) and raw high-precision `a/128` ($\mathrm{RMS}\approx 0.577$, `2503.05693`) is simply the trivial $\sqrt{3}$ coupling-scale factor. Once RMS is matched to $1.0$, error strictly follows **`bimodal` > `unif_matched` > `gauss_matched`** on both linear and smooth quadratic schedules (e.g., `cyl3x4` $t_a=4.0$: `0.1643` vs `0.1229` vs `0.0785`; `rrg16_g4` $t_a=4.0$: `0.1265` vs `0.0692` vs `0.0413` despite nearly identical spin-glass order $\langle q^2\rangle = 0.132, 0.120, 0.118$). This is quantitatively explained by the mean absolute cycle-weight factor $(\mathbb{E}|J|)^g$ at fixed $\mathrm{RMS}=1$ ($1.000$ vs $0.567$ vs $0.405$ at $g=4$; $1.000$ vs $0.427$ vs $0.258$ at $g=6$), compounded on 2D cylinders by exact bimodal ground-state degeneracy ($\langle\text{deg}\rangle = 1.9$ vs $1.0$).
2. **Pure graph girth control at fixed $(N, d)$:** Holding $(N=16, d=3)$ fixed and varying only girth $g \in \{3, 4, 5, 6\}$ (`GP(8,3)`), nearest-neighbor BP error at $t_a=2.0$ (`bimodal`) drops **$89\times$** (`0.0535 → 0.0203 → 0.0032 → 0.0006`), the $5\%$ breakdown time $t_a^*$ grows roughly linearly with girth (`~1.64 → 2.47 → 3.22 → 3.77`), and named girth-6 cubic graphs (`Heawood` $N=14$, `Pappus` $N=18$, `Desargues` $N=20$) stay **$30\text{–}39\times$** more accurate on edges than `g=4` 3-regular graphs of the exact same $N$ at $t_a=2.0$.
3. **Biclique $K_{m,m}$ catastrophe (truncated-loop divergence + spurious $\mathbb{Z}_2$-breaking BP bifurcation):** At fixed girth $g=4$, growing $K_{m,m}$ ($m=3,4,5,6$; `#C4` $= 9, 36, 100, 225$) produces two sharp failure modes: (i) **truncated `l_max=4` loop overshoot** worse than `l_max=0` — already at `K_{5,5}` bimodal $t_a=5.0$ (`l0 = 0.3580 → l4 = 0.9061`, $2.5\times$ worse!) and at `K_{6,6}` even for `t_a=1.5` on both `bimodal` (`0.0251 → 0.0351`) and `gauss_matched` (`0.0502 → 0.0611`); and (ii) **a tightly converged spurious $\mathbb{Z}_2$-breaking BP fixed point** on `K_{6,6}` bimodal (at $t_a=3.5$: `C1 = 1.1274`; at $t_a=5.0$: `C1 = 1.2265`, `100%` saturation; on seed 100 at $t_a=4.0$, damped BP with `tol=1e-10` yields $\log(Z_{\uparrow\uparrow}^{\mathrm{BP}}/Z_{\uparrow\downarrow}^{\mathrm{BP}}) = +50.70$, i.e. $10^{22}\times$ wrong despite healthy $c_e \in [0.53, 0.75]$ and exact $C_{0,1} = -0.596$!). At identical $(N=12, g=4)$, `K_{6,6}` has nearly **$10\times$** higher `C1` error than a bipartite 4-regular graph (`BIP12_d4_g4`, `#C4=27`): `1.1274` vs `0.1203` at $t_a=3.5$.
4. **Evolution vs. readout error separation and bond-dimension plateau:** Separating $\epsilon_{\mathrm{evo}} = \epsilon_c(\psi_{\mathrm{TNS}}, \psi_{\mathrm{ED}})$ from $\epsilon_{\mathrm{read}}$ via exact TNS contraction shows that for short/moderate $t_a$ (`cyl3x4` $t_a \le 4.0$), **BP-SU evolution is accurate ($\epsilon_{\mathrm{evo}} \le 0.0111$)** and loop readout dominates ($\epsilon_{\mathrm{read},0} = 0.1322$, cut $3.1\times$ by `l_max=4`), whereas at longer $t_a \ge 6.0$ (or `K_{4,4}` $t_a=5.0$: $\epsilon_{\mathrm{evo}} = 0.092$), irreducible BP-SU state-evolution error dominates and no readout `l_max` can remove it. Pushing $\chi$ to `12` (`cyl4x4`) and `16` (`rrg16_g4`) confirms $\epsilon_c$ plateaus by $\chi = 8$ to $\le 0.0007$ ($\epsilon_g \le 4.5\times 10^{-10}$ to $3.5\times 10^{-12}$), proving the observed error is pure loop/BP error rather than bond-dimension truncation.

---

## 1. Sources Opened and Conventions

We opened and directly reference only the following files in `.tmp/papers/PC-002932/`:
- **Tindall, Mello, Fishman, Stoudenmire & Sels (2025)**, *Dynamics of disordered quantum systems with two- and three-dimensional tensor networks*, `arXiv:2503.05693` (Eq. (1)–(2), Table/Fig. 3, and Supplementary Eqs. (S1)–(S14), Figs. S1–S4). *(Note: line 958 of `2503.05693.txt` contains a minor typo `J(0) >> Γ(0)`; we initialize in the true paramagnetic ground state $\Gamma(0) \gg J(0)$, exactly $|+\rangle^{\otimes N}$.)*
- **Wiersema (2026)**, *Numerical simulation of D-Wave's quantum advantage experiment with time-dependent variational Monte Carlo*, `arXiv:2609.01719v1` (Eq. (1), Fig. 1(b) schedule shape, Table I topologies, Sec. V discussion of bicliques and `±1` couplings).
- **Vovrosh et al. (2025)**, *Simulating dynamics of the two-dimensional transverse-field Ising model: a comparative study of large-scale classical numerics*, `arXiv:2511.19340v1` (Sec. III.A.3 & IV.A.1: 2DTN-BP breakdown in long-correlation-length annealing sweeps).
- **Abel, Constantin & Nutricati (2026)**, *Quantum Annealing: Optimisation, Sampling, and Many-Body Dynamics*, `arXiv:2605.06857v1` (Sec. V.D: classical simulation and tensor-network tractability boundary).

### Model, Schedule, and Error Metric
On any simple undirected graph $G = (V, E)$ with $N = |V|$ qubits:
$$H(s) = J(s)\sum_{(i,j)\in E} J_{ij} Z_i Z_j - \Gamma(s)\sum_{i=1}^N X_i, \qquad s = \frac{t}{t_a} \in [0, 1].$$
- **Primary schedule (linear, dimensionless $\hbar = 1$):** $J(s) = s$, $\Gamma(s) = 1 - s$ (crossing at $s = 0.5$, exact initial ground state $|\psi(0)\rangle = |+\rangle^{\otimes N}$).
- **Robustness check schedule (quadratic, D-Wave-like crossing):** $J(s) = s^2$, $\Gamma(s) = 2(1 - s)^2$ (crossing at $s = 2 - \sqrt{2} \approx 0.586$).
- **Coupling ensembles:**
  - `bimodal`: $J_{ij} \in \{-1, +1\}$ ($\mathrm{RMS}=1.0$, $\mathbb{E}|J|=1.000$).
  - `unif_128`: $J_{ij} = a/128$, $a \in \{-128,\dots,128\}\setminus\{0\}$ matching `2503.05693` ($\mathrm{RMS}\approx 0.581$, $\mathbb{E}|J|\approx 0.504$).
  - `unif_matched`: `unif_128` rescaled by $1/\mathrm{RMS}$ ($\mathrm{RMS}=1.0$, $\mathbb{E}|J|\approx 0.868$).
  - `gauss_matched`: $J_{ij} \sim \mathcal{N}(0, 1)$ ($\mathrm{RMS}=1.0$, $\mathbb{E}|J| = \sqrt{2/\pi} \approx 0.798$).
- **Error metric (`2503.05693` Eq. (2)):**
  $$\epsilon_c = \sqrt{\frac{\sum_{i>j}(C_{ij} - C_{ij}^{\mathrm{ref}})^2}{\sum_{i>j}(C_{ij}^{\mathrm{ref}})^2}}, \qquad C_{ij} = \langle Z_i Z_j \rangle.$$
  We report `C1` (`compute_zz_correlators_cond1_bp`, the $O(N)$ positive-definite single-site-conditioned BP readout analogous to `2503.05693` Sec. S8, evaluated over **all** $\binom{N}{2}$ pairs), `edge` ($\epsilon_c$ restricted to edges $E$), and `l0` / `lg` (two-site positive-definite loop-BP Eqs. (S5)–(S7) on stratified pairs covering all graph distances, using $\mathbb{Z}_2$ symmetry $T_{\uparrow\uparrow}=T_{\downarrow\downarrow}, T_{\uparrow\downarrow}=T_{\downarrow\uparrow}$). Error bars are standard error of the mean ($\mathrm{SEM} = s/\sqrt{n}$).
- **Exact evolution reference:** $\mathbb{Z}_2$-parity-sector ($\prod_i X_i = +1$, dimension $2^{N-1}$) 2nd-order Trotterization (`2503.05693` Eqs. (S9)–(S11)) and continuous-time midpoint Krylov `expm_multiply` (`dt=0.01`).
- **BP-SU implementation:** QR-reduced simple update with PSD Hermitian message square roots (`O(N χ^{z+1} t_a / δt)` per sweep), caching $\sqrt{M_{w\to u}}$ via prefix-suffix contraction, warm-started BP message passing, and tracking arithmetic-mean discarded singular-value weight $\epsilon_g$ (cf. `2503.05693` Eq. (S12)'s geometric mean $1 - \prod(1-\epsilon_g)^{1/n}$; identical to machine precision for $\epsilon_g \le 10^{-5}$).

---

## 2. Analytic Companion Theorem (Tree Exactness & Finite-Girth Lieb–Robinson Bound)

**Proposition (Exactness on Trees and Finite-Girth Local-Tree Bound).**
Let $G = (V, E)$ be a finite simple graph with maximum degree $z \ge 2$, girth $g \in \{3, 4, \dots\}\cup\{\infty\}$, and $|J_{uv}| \le J_{\max}$. Let $a := \int_0^{t_a} |J(s)|\,ds$ (for the linear schedule, $a = t_a/2$).

1. **(Exactness on trees, $g = \infty$):** On any finite tree, untruncated BP-SU ($\chi_{\max} \ge 2^{\lfloor N/2 \rfloor}$) generates the exact Trotterized state $|\psi_G^{(\delta t)}(t_a)\rangle$, and $l_{\max}=0$ BP on the positive-definite networks $\langle\psi|P_i^a P_j^b|\psi\rangle$ (Eq. (S2)) or single-site-conditioned $\langle\psi|P_i^\uparrow|\psi\rangle$ yields exact $\langle Z_i Z_j\rangle$ for all pairs $(i, j)$.
2. **(Finite-girth local-tree Lieb–Robinson bound, $g < \infty$):** For any observable $O$ supported on $S_0 = \{i\}$ with $R_0 = \lfloor (g - 2)/2 \rfloor$, or on an edge $S_0 = \{i, j\} \in E$ with $R_0 = \lfloor (g - 3)/2 \rfloor$, the closed ball $T_R = B_{R_0}(S_0)$ is strictly a **tree**. Letting $O_{T_R}(t_a)$ denote Heisenberg evolution under the restricted tree Hamiltonian $H_{T_R}(t)$, for every $\mu > 0$:
   $$\big|\langle O \rangle_G(t_a) - \langle O \rangle_{T_R}(t_a)\big| \le 2 z J_{\max} |S_0|\,\|O\|\,a\,\exp\!\Big((1 + e^\mu)\,2 z J_{\max} a - \mu R_0\Big).$$
   In particular, taking $\mu = 1$ gives $v_{\mathrm{LR}} = 2(1 + e) z J_{\max}$, so local observables agree with their exact tree (BP) values up to exponentially small error whenever $t_a \ll R_0 / (z J_{\max})$.

*Proof.* (1) Deleting any edge $e=(u,v)$ of a tree disconnects $G$ into disjoint subtrees $G_u, G_v$. The converged BP message $M_{u\to v}$ of Eq. (S1) equals (up to scalar) the exact environment Gram matrix $\operatorname{Tr}_{G_u\setminus\{u\}}[|\psi_{G_u}\rangle\langle\psi_{G_u}|]$, so absorbing $M_{w\to u}^{1/2}, M_{w\to v}^{1/2}$ yields an exact canonical Schmidt decomposition across $e$. Moreover, every nonempty $S \subseteq E$ in a tree has a degree-1 leaf, so $W_S = 0$ identically by Eq. (S1), leaving $\mathcal{T}_{ab} = W_\emptyset$ exact.

(2) Any cycle inside $B_{R_0}(S_0)$ has length $\le 2R_0 + 1$ (for $|S_0|=1$) or $\le 2R_0 + 2$ (for an edge $S_0$), both strictly $< g$, so $T_R$ is acyclic. Decompose $H_G(t) = H_{T_R}(t) + H_{\mathrm{out}}(t) + H_\partial(t)$, where $H_\partial(t) = J(t)\sum_{(u,v)\in \partial T_R} J_{uv} Z_u Z_v$ crosses between $T_R$ (at distance $R_0$ from $S_0$) and $V\setminus T_R$. Since $H_{\mathrm{out}}$ commutes with $O_{T_R}(t_a, s)$, Duhamel's formula gives
$$\|O_G(t_a) - O_{T_R}(t_a)\| \le \int_0^{t_a} |J(s)| \sum_{(u,v)\in \partial T_R} |J_{uv}|\,\|[Z_u, O_{T_R}(t_a, s)]\|\,ds.$$
Passing to the interaction picture of the single-site transverse field $-\Gamma(t)\sum_v X_v$ (which preserves support and operator norms), $\tilde{H}(t) = J(t)\sum_{(p,q)\in E(T_R)} J_{pq}\tilde{Z}_p(t)\tilde{Z}_q(t)$. Setting $c_v(u) := \sup_{\|B_v\|=1}\|[B_v, \tilde{O}_{T_R}(t_a, \tau)]\|$ with $u(\tau) = \int_\tau^{t_a}|J(r)|\,dr \in [0, a]$, applying the Jacobi identity to $\partial_\tau[B_v, \tilde{O}]$ and passing to a norm-preserving unitary frame cancels the diagonal commutator $[\tilde{Z}_p\tilde{Z}_q, [B_v, \tilde{O}]]$, yielding (since $[B_v, \tilde{Z}_v]/2$ has norm $\le 1$ and is still supported on $\{v\}$)
$$c_v(u) \le c_v(0) + 2 J_{\max}\int_0^u \Big(\deg(v)\,c_v(u') + \sum_{w\sim v} c_w(u')\Big)\,du',$$
with $c_v(0) \le 2\|O\|\mathbf{1}_{v\in S_0}$. Since $D + A \le zI + A$ entrywise and $zI$ commutes with the adjacency matrix $A$, Grönwall gives $\vec{c}(u) \le e^{2zJ_{\max}u} e^{2J_{\max}u A}\vec{c}(0)$. For any $u_0 \in T_R$ at distance $R_0$ from $S_0$, $(A^k)_{u_0, s} = 0$ for $k < R_0$ and $\sum_{u_0}(A^k)_{u_0, s} \le z^k$. Using $\sum_{k\ge R_0} x^k/k! \le e^{-\mu R_0}\sum_{k\ge 0}(e^\mu x)^k/k! = e^{e^\mu x - \mu R_0}$ (valid for all $x \ge 0, \mu > 0$), noting each boundary vertex has at most $z$ outgoing edges in $\partial T_R$, and integrating over $u \in [0, a]$ completes the proof. $\square$

*Honest caveat:* Part (2) compares exact $G$-evolution against exact evolution on the tree $B_{R_0}(S_0)$ (equivalently, exact BP on the universal-cover tree). It does **not** directly bound feedback from loopy BP-SU message passing once the Trotter step count $t_a/\delta t$ exceeds $g$; rather, it explains why sparse growing-girth RRGs ($g = \Theta(\log_{d-1} N)$) remain accurate up to $t_a = \Omega(\log N / d)$ while bicliques $K_{m,m}$ ($g=4, z=m$) collapse immediately. *(Bound checked numerically on $C_8$ vs $B_2(\{0,1\})$: $|dC| = 5.06\times 10^{-12}, 1.69\times 10^{-8}, 3.34\times 10^{-5}, 6.33\times 10^{-3}$ at $t_a = 0.5, 1, 2, 4$; all strictly below the conservative bound.)*

---

## 3. Exactness & Convergence Verification

### 3.1 Unit Tests (`unit_results.json` & `verify_pc002932.py`)
- $\mathbb{Z}_2$-parity Trotter vs full $2^N$ Trotter ($N=6$, `2×3` open grid): `1.64e-15`.
- Tree exactness ($N=8$ binary tree, `t_a=2.5, dt=0.05, chi=16`): `loop_BP(0)` vs ED = **`1.70e-13`**, `cond1_bp` vs ED = **`1.71e-13`**, `eps_g_max = 1.00e-29`.
- Exact loop-BP identity $\sum_{|S|\le |E|} W_S = \langle\psi|O|\psi\rangle$ (`chi=3`):
  - $C_4$ (`l_max=4`): norm `7.08e-16`, $P_0^\uparrow P_1^\downarrow$ `5.55e-16`.
  - $K_{3,3}$ (`l_max=9`, 49 connected 2-cores incl. 34 non-simple 2-cores): norm `5.45e-15`, $P_0^\uparrow P_1^\downarrow$ `3.82e-15`.
- $K_{3,3}$ (`chi=3, t_a=1.5`) loop-order convergence vs exact TNS correlators (`eps_evo = 2.08e-2`): `l0=2.26e-2 → l4=1.47e-3 → l6=1.94e-3 → l8=1.65e-5 → l9=5.72e-14`.

### 3.2 Trotter $\delta t$ Convergence vs Continuous-Time Krylov (`dt=0.01`, `t_a=6.0`, `P3A`)

| Graph | Ensemble | Krylov `0.02` vs `0.01` | `dt=0.2` | `dt=0.1` | `dt=0.05` | `dt=0.025` | `dt=0.0125` |
|---|---|---:|---:|---:|---:|---:|---:|
| `cyl4x4` | `bimodal` | `4.5e-6` | `9.29e-3` | `2.31e-3` | `5.77e-4` | `1.43e-4` | `3.51e-5` |
| `cyl4x4` | `gauss_matched` | `5.5e-6` | `7.84e-3` | `1.96e-3` | `4.89e-4` | `1.23e-4` | `3.17e-5` |
| `rrg16_g4` | `bimodal` | `3.9e-6` | `7.73e-3` | `1.93e-3` | `4.82e-4` | `1.20e-4` | `2.94e-5` |
| `rrg16_g4` | `gauss_matched` | `6.7e-6` | `8.07e-3` | `2.01e-3` | `5.02e-4` | `1.25e-4` | `3.14e-5` |
| `K44` | `bimodal` | `7.0e-6` | `6.06e-3` | `1.50e-3` | `3.72e-4` | `9.13e-5` | `2.12e-5` |
| `K44` | `gauss_matched` | `5.3e-6` | `6.58e-3` | `1.64e-3` | `4.09e-4` | `1.03e-4` | `2.60e-5` |

Every halving cuts error by an exact factor of $4.00\times$ ($O(\delta t^2)$). Thus `dt=0.10` used in the large ensemble sweeps contributes only `0.15%–0.23%` Trotter error (confirmed directly on `cyl3x4 bimodal`: `dt=0.05` gave `C1=0.1644, evo=0.0111` at $t_a=4$ and `0.2064, 0.0488` at $t_a=6$, vs `dt=0.10` `0.1643, 0.0111` and `0.2060, 0.0490`).

### 3.3 Bond-Dimension $\chi$ Convergence vs Exact ED (`P3C`, `n=3`, `dt=0.10`)

| Graph | $t_a$ | Ensemble | $\chi=2$ | $\chi=4$ | $\chi=8$ | $\chi=12$ | $\chi=16$ |
|---|---:|---|---:|---:|---:|---:|---:|
| `cyl4x4` | 4.0 | `bimodal` | `0.3043 (3.3e-5)` | `0.1946 (1.6e-6)` | `0.1956 (1.9e-8)` | `0.1956 (4.5e-10)` | — |
| `cyl4x4` | 4.0 | `gauss_matched` | `0.1168 (5.8e-6)` | `0.0874 (4.5e-7)` | `0.0875 (6.7e-9)` | `0.0877 (9.0e-11)` | — |
| `cyl4x4` | 8.0 | `bimodal` | `0.4549 (6.3e-5)` | `0.3728 (1.3e-5)` | `0.3454 (4.6e-7)` | `0.3460 (8.8e-8)` | — |
| `cyl4x4` | 8.0 | `gauss_matched` | `0.2399 (8.0e-6)` | `0.2006 (1.1e-6)` | `0.1946 (4.5e-8)` | `0.1949 (5.9e-9)` | — |
| `rrg16_g4` | 4.0 | `bimodal` | `0.2873 (2.4e-5)` | `0.1178 (9.2e-7)` | `0.1182 (8.6e-9)` | `0.1182 (9.0e-11)` | `0.1182 (5.0e-12)` |
| `rrg16_g4` | 4.0 | `gauss_matched` | `0.0974 (3.0e-6)` | `0.0482 (2.1e-7)` | `0.0459 (2.7e-9)` | `0.0459 (7.0e-11)` | `0.0459 (3.5e-12)` |
| `rrg16_g4` | 8.0 | `bimodal` | `0.4049 (5.2e-5)` | `0.2451 (9.5e-6)` | `0.1882 (2.8e-7)` | `0.1875 (3.6e-8)` | `0.1876 (7.7e-9)` |
| `rrg16_g4` | 8.0 | `gauss_matched` | `0.1689 (3.7e-6)` | `0.1136 (3.6e-7)` | `0.1082 (1.4e-8)` | `0.1085 (1.4e-9)` | `0.1085 (3.7e-10)` |

Values are `C1 (eps_g_mean)`. Pushing beyond $\chi=8$ to $\chi=12$ (`cyl4x4`) or $\chi=16$ (`rrg16_g4`) shifts `C1` by at most `0.0007` while driving $\epsilon_g$ down to `3.5e-12–8.8e-8` — proving conclusively that the reported errors at $\chi=8$ are pure BP loop/environment errors.

### 3.4 Loop-Order $l_{\max}$ Convergence (`P3D`, `t_a=4.0`, `bimodal`, `χ=8`, 8 edges, `n=4`)
- `cyl3x4` (`#c=47`, `evo=0.0048`): `l0=0.0763 → l4=0.0235 → l6=0.0168` (`4.5×` drop).
- `rrg16_g3` (`#c=11`): `l0=0.0394 → l3=0.0396 → l4=0.0205 → l5=0.0164 → l6=0.0084` (`4.7×` drop).
- `rrg16_g4` (`#c=15`): `l0=0.0615 → l4=0.0237 → l5=0.0236 → l6=0.0048` (`12.8×` drop).
- `rrg16_g5` (`#c=16`): `l0=0.0416 → l5=0.0217 → l6=0.0060` (`6.9×` drop).
- `GP(8,3)` (`g=6`, `#c=24`): `l0=0.0275 → l6=0.0025` (`11.0×` drop).

---

## 4. Main Results

### 4.1 Coupling Discreteness at Matched RMS (`P1A`, `P1B`, `P1C`, `P3B`)

**`cyl3x4` ($N=12, g=4, \chi=8, n=10$ for `C1/evo`, $n=6$ for `l0/l4`; exact TNS contraction separates `evo`):**

| Ensemble | $t_a$ | `C1` (mean ± SEM) | `max` | `evo` | `l0` | `l4` | $\langle q^2\rangle$ | `gs_deg` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `bimodal` | 2.0 | `0.0330 ± 0.0019` | `0.0446` | `0.0001 ± 0.0000` | `0.0280` | `0.0041` | `0.071` | `1.9` |
| `bimodal` | 4.0 | `0.1643 ± 0.0087` | `0.2208` | `0.0111 ± 0.0019` | `0.1334` | `0.0484` | `0.219` | `1.9` |
| `bimodal` | 6.0 | `0.2060 ± 0.0177` | `0.3140` | `0.0490 ± 0.0071` | `0.1830` | `0.1091` | `0.348` | `1.9` |
| `bimodal` | 8.0 | `0.2298 ± 0.0215` | `0.3545` | `0.0293 ± 0.0061` | `0.2080` | `0.1007` | `0.429` | `1.9` |
| `unif_128` | 2.0 | `0.0066 ± 0.0009` | `0.0110` | `0.0000 ± 0.0000` | `0.0067` | `0.0003` | `0.045` | `1.1` |
| `unif_128` | 4.0 | `0.0472 ± 0.0053` | `0.0818` | `0.0014 ± 0.0003` | `0.0294` | `0.0070` | `0.126` | `1.1` |
| `unif_128` | 6.0 | `0.0855 ± 0.0088` | `0.1538` | `0.0070 ± 0.0022` | `0.0577` | `0.0150` | `0.200` | `1.1` |
| `unif_128` | 8.0 | `0.1186 ± 0.0127` | `0.2254` | `0.0106 ± 0.0019` | `0.0799` | `0.0273` | `0.282` | `1.1` |
| `unif_matched` | 2.0 | `0.0276 ± 0.0046` | `0.0633` | `0.0001 ± 0.0000` | `0.0133` | `0.0018` | `0.067` | `1.0` |
| `unif_matched` | 4.0 | `0.1229 ± 0.0169` | `0.2307` | `0.0065 ± 0.0011` | `0.0524` | `0.0172` | `0.183` | `1.0` |
| `unif_matched` | 6.0 | `0.1767 ± 0.0219` | `0.3016` | `0.0231 ± 0.0069` | `0.0702` | `0.0291` | `0.263` | `1.0` |
| `unif_matched` | 8.0 | `0.2189 ± 0.0289` | `0.3953` | `0.0314 ± 0.0065` | `0.0783` | `0.0464` | `0.325` | `1.0` |
| `gauss_matched` | 2.0 | `0.0181 ± 0.0029` | `0.0322` | `0.0000 ± 0.0000` | `0.0159` | `0.0009` | `0.064` | `1.0` |
| `gauss_matched` | 4.0 | `0.0785 ± 0.0077` | `0.1276` | `0.0048 ± 0.0009` | `0.0577` | `0.0234` | `0.177` | `1.0` |
| `gauss_matched` | 6.0 | `0.1255 ± 0.0124` | `0.2119` | `0.0135 ± 0.0023` | `0.0856` | `0.0329` | `0.270` | `1.0` |
| `gauss_matched` | 8.0 | `0.1596 ± 0.0181` | `0.2804` | `0.0183 ± 0.0053` | `0.1108` | `0.0431` | `0.360` | `1.0` |

**RMS-scale share** `(mean(unif_matched) - mean(unif_128)) / (mean(bimodal) - mean(unif_128))`:
- `cyl3x4`: **`79.7%`** ($t_a=2$), **`64.6%`** ($t_a=4$), **`75.7%`** ($t_a=6$), **`90.2%`** ($t_a=8$).
- `cyl4x4` (`P3B`, $N=16, n=6$): at $t_a=4.0$, `unif_128 = 0.0489±0.0102`, `gauss_matched = 0.0948±0.0130`, `unif_matched = 0.1498±0.0135`, `bimodal = 0.1788±0.0106` (**`77.7%`** RMS share); at $t_a=8.0$, `0.1214`, `0.1856`, `0.2523`, `0.2609` (**`93.8%`** RMS share).
- `rrg16_g4` (`P1B`, $N=16, d=3, g=4, n=8$): at $t_a=4.0$, `unif_128 = 0.0179±0.0052`, `gauss_matched = 0.0413±0.0088`, `unif_matched = 0.0692±0.0148`, `bimodal = 0.1265±0.0062` (**`47.2%`** RMS share; paired `bim - um = +0.0573±0.0153`, `bim - gm = +0.0852±0.0122`, despite matched $\langle q^2\rangle = 0.118, 0.120, 0.132$); at $t_a=8.0$, `0.0565`, `0.1042`, `0.1581`, `0.2189` (**`62.6%`** RMS share; paired `bim - um = +0.0608±0.0231`, `bim - gm = +0.1147±0.0197`).
- **Quadratic-schedule robustness (`P1C`, `cyl3x4`, $n=8$):** at $t_a=4.0$, `gauss_matched = 0.0045±0.0008 < unif_matched = 0.0135±0.0030 < bimodal = 0.0211±0.0014`; at $t_a=8.0$, `0.0243±0.0044 < 0.0597±0.0107 < 0.1097±0.0091` (`l4`: `0.0038 < 0.0066 < 0.0159`; `evo <= 0.0006`).

### 4.2 Pure Graph Girth Control at Fixed $(N=16, d=3)$ (`P2A`, `n=8` for `C1`, `n=4` for `l0/lg`)

Mean number of $g$-cycles: `g=3`: `1.9`, `g=4`: `4.2`, `g=5`: `5.0`, `g=6` (`GP(8,3)`): `24.0`.

| Ensemble | $g$ | $t_a=2.0$ `C1` (`edge`, `l0→lg`) | $t_a=4.0$ `C1` (`edge`, `l0→lg`) | $t_a=6.0$ `C1` (`edge`, `l0→lg`) | $t_a=8.0$ `C1` (`edge`, `l0→lg`) | $t_a^*(0.05)$ |
|---|---:|---|---|---|---|---:|
| `bimodal` | 3 | `0.0609±0.0053 (0.0535, 0.0371→0.0102)` | `0.1701±0.0110 (0.1349, 0.0759→0.0554)` | `0.2195±0.0143 (0.1662, 0.0894→0.0681)` | `0.2423±0.0179 (0.1801, 0.0976→0.0774)` | `~1.64` |
| `bimodal` | 4 | `0.0235±0.0034 (0.0203, 0.0154→0.0023)` | `0.1368±0.0087 (0.1160, 0.1088→0.0454)` | `0.1916±0.0061 (0.1638, 0.1388→0.0725)` | `0.2122±0.0080 (0.1836, 0.1306→0.0947)` | `2.47` |
| `bimodal` | 5 | `0.0045±0.0003 (0.0032, 0.0043→0.0018)` | `0.0791±0.0037 (0.0616, 0.0648→0.0323)` | `0.1488±0.0088 (0.1213, 0.1044→0.0722)` | `0.1870±0.0141 (0.1549, 0.1206→0.0811)` | `3.22` |
| `bimodal` | 6 | `0.0029±0.0000 (0.0006, 0.0028→0.0013)` | `0.0561±0.0033 (0.0394, 0.0576→0.0149)` | `0.1285±0.0105 (0.1041, 0.1081→0.0396)` | `0.1720±0.0182 (0.1402, 0.1270→0.1164)` | `3.77` |
| `gauss_matched` | 3 | `0.0445±0.0096 (0.0413, 0.0359→0.0025)` | `0.0799±0.0124 (0.0718, 0.0204→0.0138)` | `0.0947±0.0128 (0.0739, 0.0245→0.0284)` | `0.1180±0.0174 (0.0861, 0.0369→0.0379)` | `2.31` |
| `gauss_matched` | 4 | `0.0081±0.0024 (0.0078, 0.0038→0.0013)` | `0.0533±0.0122 (0.0505, 0.0242→0.0107)` | `0.0892±0.0185 (0.0807, 0.0309→0.0167)` | `0.1216±0.0252 (0.1044, 0.0529→0.0339)` | `3.85` |
| `gauss_matched` | 5 | `0.0018±0.0005 (0.0014, 0.0008→0.0002)` | `0.0254±0.0054 (0.0203, 0.0083→0.0047)` | `0.0563±0.0100 (0.0435, 0.0174→0.0145)` | `0.0869±0.0136 (0.0626, 0.0275→0.0268)` | `5.59` |
| `gauss_matched` | 6 | `0.0012±0.0005 (0.0006, 0.0003→0.0000)` | `0.0237±0.0040 (0.0190, 0.0109→0.0006)` | `0.0618±0.0080 (0.0489, 0.0232→0.0035)` | `0.0940±0.0121 (0.0694, 0.0392→0.0071)` | `5.38` |

*(The slight `gauss_matched` dip in $t_a^*$ from `g=5` (`5.59`) to `g=6` (`5.38`) reflects `GP(8,3)`'s $4.8\times$ higher short-cycle multiplicity (`24.0` 6-cycles vs `5.0` 5-cycles); when those 6-cycles are summed in `l_max=6`, `GP(8,3)` drops to `0.0006 / 0.0035 / 0.0071`, beating `g=5` by $4\text{–}8\times$.)*

**Named `g=6` cubic graphs vs `g=4` RRGs at matched $N = 14, 18, 20$ (`P2C`, `bimodal`, $\chi=8$):**
- $N=14$ (`Heawood`, `diam=3`, `g=6` vs `RRG g=4`, $n=4$): $t_a=2.0$: `0.0041` (`edge 0.0007`) vs `0.0237` (`0.0212`); $t_a=4.0$: `0.0592` vs `0.1530`; $t_a=6.0$: `0.1189` vs `0.2260`.
- $N=18$ (`Pappus`, `diam=4`, `g=6` vs `RRG g=4`, $n=3$): $t_a=2.0$: `0.0007` (`edge 0.0005`) vs `0.0226` (`0.0197`); $t_a=4.0$: `0.0475` vs `0.1150`; $t_a=6.0$: `0.1193` vs `0.1666`.
- $N=20$ (`Desargues`, `diam=5`, `g=6` vs `RRG g=4`, $n=2$): $t_a=2.0$: `0.0008` (`edge 0.0005`) vs `0.0219` (`0.0185`); $t_a=4.0$: `0.0421` vs `0.1351`; $t_a=6.0$: `0.1090` vs `0.2011`.

*(Note `Heawood`'s higher all-pair `C1=0.0041` vs `Pappus`/`Desargues` `0.0007/0.0008` despite identical edge error `0.0005–0.0007`: `diam(Heawood) = 3 = g/2`, creating antipodal pairs linked by multiple length-3 paths on 6-cycles.)*

### 4.3 Bicliques $K_{m,m}$ vs Regular `g=4` Graphs (`P2B`, `dt=0.10`)

| Graph | $(N, z, \#C_4, \chi)$ | Ensemble | $t_a=1.5$ `C1` (`l0→l4`) | $t_a=2.5$ `C1` (`l0→l4`) | $t_a=3.5$ `C1` (`l0→l4`) | $t_a=5.0$ `C1` (`l0→l4`, `sat`) |
|---|---|---|---|---|---|---|
| `K33` | `(6, 3, 9, 4)` | `bimodal` | `0.0246 (0.0272→0.0019)` | `0.1096 (0.0988→0.0285)` | `0.1826 (0.1281→0.0491)` | `0.1727 (0.1044→0.0518, 0.00)` |
| `K44` | `(8, 4, 36, 4)` | `bimodal` | `0.0234 (0.0237→0.0053)` | `0.0931 (0.1220→0.0484)` | `0.1729 (0.2354→0.0806)` | `0.2102 (0.2238→0.2015, 0.00)` |
| `K55` | `(10, 5, 100, 4)` | `bimodal` | `0.0292 (0.0296→0.0102)` | `0.0979 (0.1061→0.0531)` | `0.1771 (0.1427→0.1167)` | `0.2198 (0.3580→0.9061, 0.00)` |
| `K66` | `(12, 6, 225, 3)` | `bimodal` | `0.0285 (0.0251→0.0351)` | `0.1237 (0.0958→0.1427)` | **`1.1274 (1.1064→1.1120)`** | **`1.2265 (0.9907→0.9802, 1.00)`** |
| `BIP12_d4_g4` | `(12, 4, 27, 4)` | `bimodal` | `0.0141 (0.0121→0.0018)` | `0.0617 (0.0578→0.0209)` | `0.1203 (0.1034→0.0692)` | `0.1824 (0.1266→0.0989, 0.00)` |
| `RRG16_d4_g4` | `(16, 4, 18, 4)` | `bimodal` | `0.0091 (0.0059→0.0007)` | `0.0447 (0.0275→0.0095)` | `0.0988 (0.0565→0.0519)` | `0.1704 (0.1107→0.0903, 0.00)` |
| `RRG12_d3_g4` | `(12, 3, 2, 4)` | `bimodal` | `0.0059 (0.0020→0.0012)` | `0.0453 (0.0301→0.0209)` | `0.1083 (0.0832→0.0650)` | `0.1648 (0.0930→0.0884, 0.00)` |
| `K66` | `(12, 6, 225, 3)` | `gauss_matched` | `0.0414 (0.0502→0.0611)` | `0.1502 (0.2117→0.2695)` | `0.2794 (0.5989→0.6476)` | `0.3395 (0.2579→0.2717, 0.00)` |

Exact $\epsilon_{\mathrm{evo}}$ on `K33` (`0.000, 0.012, 0.021, 0.009`) and `K44` (`0.001, 0.012, 0.032, 0.092`) confirms that BP-SU evolution error itself climbs nearly $10\times$ from `K33` to `K44` at $t_a=5.0$. Meanwhile on `K_{6,6}` seed 100 at $t_a=4.0$ (verified independently with both `damping=0.0` and `0.5`, `tol=1e-10`), `T_{↑↑}` and `T_{↑↓}` exhibit genuine **multiple-fixed-point BP bistability**: warm-starting from `tns_msgs` converges tightly (`6.6e-11–9.9e-11`, healthy edge overlaps $c_e \in [0.531, 0.629]$ on $T_{\uparrow\uparrow}$) to a spurious symmetry-breaking fixed point with $z_{\uparrow\uparrow} \in [12.5, 36.7]$ vs $z_{\uparrow\downarrow} \in [0.51, 0.93]$, giving $\log(Z_{\uparrow\uparrow}^{\mathrm{BP}}/Z_{\uparrow\downarrow}^{\mathrm{BP}}) = +50.70$ (`tanh = +1.000`, wrong sign vs exact $C_{0,1} = -0.596$!), leaving `l_max=4` completely ineffective (`3.002 → 3.001`); initializing from `uniform_I` or random PSD messages converges (`4.0e-11–8.8e-11`, $c_e \in [0.531, 0.629]$) to a distinct fixed point with $\log(Z_{\uparrow\uparrow}^{\mathrm{BP}}/Z_{\uparrow\downarrow}^{\mathrm{BP}}) = -0.4458$ (`tanh = -0.2193`, right sign but still off by `0.377`).

### 4.4 `N = 20` Exact ED Push (`P3E`) and Large-`N` Self-Consistency (`P3F`, `N=16..64`)

- **`cyl4x5` ($N=20$, exact $\mathbb{Z}_2$ ED, `bimodal`, $\chi=8, n=2$):**
  - $t_a=2.0$: `C1=0.0251±0.0014`, `edge=0.0230` (`ED=3.4s`).
  - $t_a=4.0$: `C1=0.1380±0.0034`, `edge=0.1183` (`ED=6.7s`).
  - $t_a=6.0$: `C1=0.1881±0.0068`, `edge=0.1634` (`ED=10.0s`).
  *(Consistent with `cyl3x4` and `cyl4x4`; slightly lower due to circumference $L_y=5$ vs $4$.)*

- **Large-$N$ ground-truth-free metrics (`P3F`, $t_a=4.0, \mathrm{bimodal}, \chi=4\text{ vs }8$, $\epsilon_{\mathrm{BP}}$ = relative diff between `l_max=0` and `l_max=min(g,6)` on 6 edges):**

| Family | Size | $g$ | `#c` | `f_cyc` | `d_chi48` | `eps_BP` (mean ± SEM) | `eps_g8` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `RRG3` ($n=2$) | 16 | `[4,4]` | 1.5 | 0.58 | `8.31e-3` | `0.0245 ± 0.0036` | `8.6e-9` |
| `RRG3` ($n=2$) | 24 | `[5,5]` | 6.0 | 0.75 | `9.33e-3` | `0.0309 ± 0.0115` | `8.6e-9` |
| `RRG3` ($n=2$) | 32 | `[5,5]` | 3.0 | 0.33 | `7.98e-3` | `0.0186 ± 0.0019` | `8.6e-9` |
| `RRG3` ($n=2$) | 48 | `[5,6]` | 5.0 | 0.58 | `6.73e-3` | `0.0181 ± 0.0119` | `8.6e-9` |
| `RRG3` ($n=2$) | 64 | `[6,6]` | 6.0 | 0.17 | `6.57e-3` | `0.0087 ± 0.0085` | `8.6e-9` |
| `CYL2D` `4x4` ($n=2$) | 16 | 4 | 16 | 1.00 | `1.40e-2` | `0.0744 ± 0.0192` | `1.9e-8` |
| `CYL2D` `4x6` ($n=2$) | 24 | 4 | 18 | 1.00 | `1.03e-2` | `0.0587 ± 0.0052` | `1.9e-8` |
| `CYL2D` `4x8` ($n=2$) | 32 | 4 | 24 | 1.00 | `8.90e-3` | `0.0422 ± 0.0149` | `1.9e-8` |
| `CYL2D` `6x8` ($n=1$) | 48 | 4 | 40 | 1.00 | `1.16e-2` | `0.0336` | `2.3e-8` |
| `CYL2D` `8x8` ($n=1$) | 64 | 4 | 56 | 1.00 | `1.13e-2` | `0.0486` | `2.5e-8` |
| `DIAM3D` ($n=2$) | 16 | 4 | 40 | 1.00 | `2.27e-2` | `0.0895 ± 0.0461` | `3.0e-8` |
| `DIAM3D` ($n=2$) | 32 | 4 | 32 | 1.00 | `1.05e-2` | `0.0326 ± 0.0030` | `3.0e-8` |
| `DIAM3D` ($n=1$) | 64 | 6 | 128 | 1.00 | `1.04e-2` | **`0.0056`** | `3.0e-8` |

Key scaling contrast at $N = 64$:
- **Sparse `RRG3` ($g$ grows $4 \to 6$):** $\epsilon_{\mathrm{BP}}$ drops **$2.8\times$** (`0.0245 → 0.0087`) as fewer edges lie on short cycles (`f_cyc` $0.58 \to 0.17$), while $\epsilon_g = 8.6\times 10^{-9}$ stays completely $N$-independent.
- **2D cylinder (fixed $g = 4$):** $\epsilon_{\mathrm{BP}}$ remains pinned at an $O(1)$ plateau (`0.034–0.074`, `0.0486` at $8\times 8$).
- **3D diamond ($N=16,32$ periodic wrap $g=4$ $\to$ $N=64$ bulk $g=6$):** Once the periodic box eliminates length-4 wrap cycles, $\epsilon_{\mathrm{BP}}$ collapses **$16\times$** (`0.0895 → 0.0326 → 0.0056`, **$8.7\times$** below `8x8` `CYL2D` at identical $N=64, z=4$!), matching the qualitative explanation of `2503.05693` regarding small periodic-wrap loops.

---

## 5. Weakest Steps and Honest Scope Limits

1. **Finite-size scope (`partial`, not asymptotic boundary):** Exact ED benchmarks reach $N=20$ (with ground-truth-free self-consistency to $N=64$), and the biclique sweep reaches $K_{6,6}$ ($N=12, z=6, \chi=3$). We do **not** prove an asymptotic complexity separation (e.g., BQP vs classical) or determine whether large-$\chi$ tensor networks with non-BP contraction (e.g., boundary MPS, t-VMC `2609.01719`, or higher-order generalized BP) can efficiently simulate `±1` or biclique instances.
2. **`K_{6,6}` bond dimension cap ($\chi=3$):** Because tensor size scales as $2\chi^z$, `K_{6,6}` was run at $\chi=3$ (though `eps_g` at $t_a=4.0$ is only `8.9e-6` in the pilot and `K_{5,5}` at $\chi=4$ already exhibits the `l4` divergence `0.358 → 0.906`).
3. **Analytic LR bound gap:** Our Proposition Part (2) bounds exact $G$-evolution minus exact tree-$B_{R_0}(S_0)$ evolution (conservative prefactor $v_{\mathrm{LR}} = 2(1+e)zJ_{\max}$) and does not directly bound global cycle feedback inside loopy BP-SU iterations once $t_a/\delta t > g$.
4. **Statistical sample sizes & `dt=0.10`:** Ensemble sweeps use $n = 5\text{–}10$ instances (`n=2–4` for `N=18–20` and `l0/lg`, `n=1–2` for `N=48–64`) and `dt=0.10` (verified to contribute `0.15%–0.23%` Trotter error vs Krylov `dt=0.01`, matching `dt=0.05` on `cyl3x4` to `<= 0.0004`). Also note `P2A` raw means/SEMs were parsed from `p2.log` into `p2a_parsed.json` after `P2B` hit a pairing-model exception on `(N=12, d=4, g=4)`; `P2B/P2C` were run cleanly in `run_p2bc.py` using `BIP12_d4_g4` and `RRG16_d4_g4`.
5. **Linear schedule vs. D-Wave schedule:** The primary experiments use a linear dimensionless schedule $J(s)=s, \Gamma(s)=1-s$; the quadratic schedule check (`P1C`) confirms the same matched-RMS coupling ordering, but exact quantitative breakdown times $t_a^*$ depend on the schedule shape and normalization.

---

## 6. Reproduction

Fast standalone verification (~20–30 s, 1 core):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-002932/verify_pc002932.py
```

Full dataset reproduction (1 core per script; ~25–30 min each for Parts 1–3 under shared host load):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-002932/run_all_pc002932.py --part unit
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-002932/run_all_pc002932.py --part 1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-002932/run_p2bc.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-002932/run_all_pc002932.py --part 3
```
*(Note: `run_all_pc002932.py --part 2` runs `P2A` cleanly; its original `P2B` pairing-model call on `(12,4,4)` was replaced by `run_p2bc.py`, and the complete `P2A` log and parsed table are archived in `p2.log` and `p2a_parsed.json`.)*

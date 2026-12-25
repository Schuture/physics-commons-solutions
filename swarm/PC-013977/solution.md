# PC-013977: Stationary Sleeper Pattern Limit in Centred Intervals for Symmetric Activated Random Walk

**Verdict:** `partial`

The full problem—proving that for fixed $\lambda > 0$ and every finite window $W \subset \mathbb{Z}$, the finite-dimensional distributions $\pi_{[-L,L]}(\sigma|_W = \xi)$ converge as $L \to \infty$ (and even the entry point that $\pi_{[-L,L]}(\sigma(0) = s)$ converges as $L \to \infty$)—remains **open**. We prove no unproved conjecture as a theorem.

What we establish rigorously here is:

1. **Exact Reduction Theorem (Theorem 1):** Using Forien's ejector-seat construction [For25, Sec. 3.2–3.3] at the right endpoint $n+1$ with a rightmost-first toppling rule, **the entire conjecture PC-013977** (plus coordinatewise nesting $\pi_{n+1}|_{J_{1,n}} \succeq_{\mathrm{st}} \pi_n$, translation and reflection invariance of the bulk limit $\pi$, and $\pi(\sigma(0)=s) = \rho_{\mathrm{FE}}(\lambda)$) reduces to a single finite-volume monotonicity statement on $J_{1,n}$: adding one active particle at $n$ to any active configuration $\eta : J_{1,n} \to \mathbb{N}$ increases $\mathbb{P}(\mathrm{Stab}_{J_{1,n}}(\eta)|_W \equiv s)$ for every $W \subseteq J_{1,n}$ (Conjecture **M**).
2. **Exact Hierarchy of Sufficient Conditions (Proposition 2):** We formulate stronger and alternative generalizations on arbitrary finite digraphs $G = (V \cup \{z\}, E)$—edge-diversion monotonicity (**E**), active-plus-mixed domination (**M+S**), adding-a-sleeper domination (**S**), visit-conditioned domination (**$\mathbf{E}_y$**), and the substochastic-matrix inequality (**V1**)—and give short rigorous proofs of the implications $\mathbf{E} \Rightarrow \mathbf{M}$, $\mathbf{E} \Rightarrow$ subgraph domination $\pi_V|_W \succeq_{\mathrm{st}} \pi_W$, $\mathbf{E} \Rightarrow$ Forien's Sec. 2.5 question, $\mathbf{M{+}S} \Rightarrow \mathbf{S}, \mathbf{M}$, $\mathbf{E}_y \Rightarrow \mathbf{S} \Rightarrow \mathbf{M}$, and $\mathbf{V1} \Rightarrow \mathbf{M}$.
3. **Rigorous Proofs of Key Special Cases (Theorems 3–6):**
   - **Theorem 3 ($|\eta| = 1$, arbitrary finite digraphs):** Conjectures **M**, **S**, **E**, and **$\mathbf{E}_y$** hold on every finite digraph $G = (V \cup \{z\}, E)$ (allowing self-loops), every $(s_v) \in [0,1]^V$, and every upper set $U \subseteq \{0,s\}^V$.
   - **Theorem 4 (all finite DAGs):** Conjectures **M**, **S**, **M+S**, and **E** (off-diagonal edges; self-loops $<1$ allowed for **M**, **S**, **M+S**) hold on every finite DAG via a 3-line topological pathwise coupling.
   - **Theorem 5 (all $|V| = 2$ finite digraphs):** Conjectures **M**, **S** (with arbitrary self-loops), and **E** (off-diagonal edges, allowing fixed self-loops) hold on every $|V|=2$ digraph, all $(s_0,s_1) \in [0,1]^2$, and all upper sets $U$, via explicit factored rational identities (**M**, **S**) and exact degree-bump-0 multivariate Bernstein certificates on $[0,1]^4$ (**E**). As a corollary of Theorems 1 and 5, $\pi_3|_{J_{1,2}} \succeq_{\mathrm{st}} \pi_2$ coordinatewise for all $\lambda > 0$.
   - **Theorem 6 (1D symmetric $J_{1,3}$, exact Sturm certification):** Conjecture **M** holds on $J_{1,3}$ for all active $\eta$, all $y \in J_{1,3}$, all 18 nontrivial upper sets, and all $\lambda > 0$, certified via exact `DomainMatrix` arithmetic over $\mathbb{Q}(s)$ and Sturm root isolation (`verify_proofs.py`). As corollaries, $\pi_4|_{J_{1,3}} \succeq_{\mathrm{st}} \pi_3$ coordinatewise and $\pi_3(\sigma(2)=s) > \pi_3(\sigma(1)=s) = \pi_3(\sigma(3)=s)$ for all $\lambda > 0$.
4. **Exact Weak-Sleep and Strong-Sleep Asymptotics (Theorem 7):** For fixed finite $G$ and $s_v = \varepsilon \alpha_v \to 0^+$, $\mathbb{P}(\mathrm{Stab}_V(\eta)(v)=s) = \varepsilon \alpha_v G(v,v)\bigl[1 - \prod_{x\in V}(1-H(x,v))^{\eta(x)}\bigr] + O_{G,\eta}(\varepsilon^2)$, yielding $\pi_n(\sigma(i)=s) = s\,\frac{2i(n+1-i)}{n+1} + O_n(s^2)$ on $J_{1,n}$. For fixed $n$ and $\varepsilon = 1-s = \frac{1}{1+\lambda} \to 0^+$, $\pi_n(\sigma = s\mathbf{1}_{J_{1,n}\setminus\{x\}}) = \frac{\varepsilon}{2}(\frac{1}{x} + \frac{1}{n+1-x}) + O_n(\varepsilon^2)$ and $\pi_n(\sigma = s\mathbf{1}_{J_{1,n}}) = 1 - H_n\varepsilon + O_n(\varepsilon^2)$, giving $\pi_n(\sigma(i)=0) = \frac{\varepsilon}{2}(\frac{1}{i}+\frac{1}{n+1-i}) + O_n(\varepsilon^2)$ and strict monotonicity $\pi_{n+1}(\sigma|_W \equiv s) > \pi_n(\sigma|_W \equiv s)$ for every nonempty $W \subseteq J_{1,n}$ and all $\lambda > \lambda_0(n)$.
5. **Verified Obstructions and Empirical Truth Table (Section 7):** Exact reproducible counterexamples ruling out deterministic jump stacks $J$, deterministic sleep bits $B$, non-decreasing step-dependent sleep probabilities $s_{v,j}$, non-abelian variants ($p_2 \neq p_1$ or capacity $2$ with $s_1 \neq s_2$), mixed initial states $\eta + \delta_y$, $\mathbf{1}_S + s\delta_x + s\delta_y \succeq_{\mathrm{st}} \mathbf{1}_S + s\delta_x$, $\mathbf{E}_y$ restricted to exact $K=1$, $F(\eta+\delta_y) \ge F(\eta+s\delta_y)$, monotonicity in $s_v$, Holley/FKG on $\pi_2$, Strong Rayleigh on $\pi_V$, and finite-time CTMC monotonicity of occupancy and $\mathbb{E}[|\eta_t(i)|]$.

---

## 1. Setup, Notation, and Literature Triage

### 1.1 Literature Status (Open through Dec 2026)

In Levine–Silvestri [LS24] (`arXiv:2306.01698`, Probab. Surv. 2024), PC-013977 is Conjecture 13 in dimension $d=1$ (together with Conjecture 15 identifying $\pi(\sigma(0)=s) = \zeta_s$). Prior work proves:
- Exact sampling and uniqueness of the driven-dissipative stationary law $\pi_V = \mathrm{Law}(\mathrm{Stab}_V(\mathbf{1}_V))$ independent of driving sequence [LL24, Theorem 1 and Lemma 6] (`arXiv:2110.14008`).
- The 1D density conjecture $\lim_{n\to\infty} \mathbb{E}_{\pi_n}[|\sigma|]/n = \rho_{\mathrm{FE}}(\lambda)$ with exponential upper and lower tail bounds [HJJ24, Theorem 8.4, Propositions 8.5, 8.6, 8.10, 8.11] (`arXiv:2406.01731`), and an alternative superadditivity proof [For25, Proposition 1 and Theorem 2] (`arXiv:2502.02579`).
- Cutoff at $\rho_{\mathrm{FE}} n$ [HJJM25] (`arXiv:2501.17938`), the hockey-stick conjecture [HJJ24b] (`arXiv:2411.02541`), and self-organized criticality overview [HJJM26] (`arXiv:2605.00207`, Conclusions: explicitly notes local convergence of the driven-dissipative stationary distribution remains open).
- Local density convergence $\mathbb{P}(\mathrm{Stab}_{\mathbb{Z}}(n\delta_0)(i(n)) = s) = \rho_c + o(1)$ for $|i(n)| \le (1-\varepsilon)n/2$ in the **point-source** model [HRS26, Theorem 1.1] (`arXiv:2601.07816`); Section 6 explicitly notes that the finite-interval driven-dissipative analogue is open because particles hit the sinks at different times in coupled systems.
- Density concentration on all subintervals $I \subseteq J_{1,n}$ of length $m$ down to logarithmic scale: $\mathbb{P}_{\pi_n}(|\rho_{\mathrm{FE}} m - |\sigma(I)|| \ge \epsilon m) \le C n^6 e^{-cm}$ [JJM26, Theorem 1.1] (`arXiv:2609.31843`), plus the spatial Markov property [JJM26, Lemma 3.1], expected avalanche odometer [JJM26, Proposition 5.8], and endpoint bounds $\frac{\lambda}{1+\lambda} \le \mathbb{P}_{\pi_n}(\sigma(n)=s) \le 1 - \frac{1/2}{1+\lambda}$ [JJM26, Lemma 5.10].

None of these papers (nor our arXiv/web searches covering 2025–Dec 2026; see `draft_result.json`) prove convergence of $\pi_{[-L,L]}(\sigma|_W = \xi)$ or even $\pi_{[-L,L]}(\sigma(0) = s)$ as $L \to \infty$.

### 1.2 General Finite-Digraph Formulation and Notation

Let $G = (V \cup \{z\}, E)$ be a finite directed graph with absorbing sink $z \notin V$, a substochastic transition matrix $P = (P(v,w))_{v,w \in V}$ extended to $V \cup \{z\}$ by $P(v,z) = 1 - \sum_{w \in V} P(v,w) \ge 0$ and $P(z,z)=1$, and vertex-dependent sleep probabilities $s_v \in [0,1]$ (setting $q_v := 1 - s_v$). We assume throughout that **every $v \in V$ can reach $z$ under $P$** (i.e., for each $v \in V$ there exists a path $v = v_0, v_1, \dots, v_k = z$ with $P(v_j, v_{j+1}) > 0$). Note that self-loops $P(v,v) \in [0,1)$ are permitted.

Configurations are maps $\sigma : V \to \mathbb{N} \cup \{s\}$ ($\mathbb{N} = \{0,1,2,\dots\}$) with ordering $0 < s < 1 < 2 < \cdots$, addition $0+s=s+0=s$ and $s+k=k+s=|k|+1$ for $k \ge s$ (where $|s|=1$). A configuration $\eta$ is **active** if $\eta(v) \in \mathbb{N}$ for all $v \in V$ (no sleeping particles). Let $\delta_v$ be the indicator of site $v$, $\mathbf{1}_S = \sum_{v\in S} \delta_v$, and $s\mathbf{1}_A$ the configuration with one sleeper on each site of $A$ and $0$ elsewhere.

In the Diaconis–Fulton sitewise construction [LL24, Sec. 1.3; For25, Sec. 2.4], when $s_v \in [0,1)$ for all $v \in V$, let $\tau = (\tau_{v,j})_{v\in V, j\ge 1}$ be independent instructions where $\tau_{v,j}$ is `sleep` with probability $s_v$ and a jump to $w \in V \cup \{z\}$ with probability $q_v P(v,w)$. Toppling an unstable site $v$ executes $\tau_{v, h(v)+1}$ (a `sleep` instruction turns $1 \mapsto s$ and leaves $\ge 2$ unchanged; a jump to $w \in V$ decrements $v$ by $1$ and adds $1$ to $w$, waking any sleeper at $w$; a jump to $z$ removes the particle) and increments the odometer $h(v)$ by $1$. To include boundary vertices with $s_v = 1$ without introducing infinite sleep loops at occupancy $\ge 2$, attach to each site $v$ with $s_v = 1$ the equivalent IDLA rule (separate deterministic sleep coins $B_{v,j} \equiv 1$ consumed only at occupancy $1$, and independent jump instructions $J_{v,r} \sim P(v,\cdot)$ consumed whenever jumping at occupancy $\ge 2$). Note that for any $s_v \in [0,1)$, skipping consecutive `sleep` instructions at occupancy $\ge 2$ produces the exact same jump distribution $P(v,\cdot)$ (and preserves the law of $\mathrm{Stab}_V(\eta)$), while for $s_v = 1$ the IDLA rule remains abelian (since $B_{v,j} \equiv 1$ identically, every singly-occupied toppling sleeps and every multiply-occupied toppling consumes the next $J_{v,r}$). Equivalently, under any fixed legal toppling rule (e.g., topple the smallest site with occupancy $\ge 2$ if any, else the smallest site with occupancy $1$), the finite-state Markov chain jumps via $P(v,\cdot)$ at occupancy $\ge 2$, and sleeps w.p. $s_v$ or jumps via $P(v,\cdot)$ w.p. $q_v$ at occupancy $1$. Because $V$ is finite and every $v \in V$ can reach $z$, this chain is absorbing on all of $[0,1]^V$ (a.s. finite termination) with transition probabilities polynomial in $(s_v)$; hence $\mathrm{Stab}_V(\eta)$ is well-defined by the Abelian property and $\mathbb{P}(\mathrm{Stab}_V(\eta) = \sigma)$ is continuous (indeed rational) on all of $[0,1]^V$. (Note that in PC-013977 itself, $\lambda \in (0,\infty)$, so $s = \frac{\lambda}{1+\lambda} \in (0,1)$ strictly.)

On $\{0,s\}^V$ equipped with the product order ($0 < s$), a subset $U \subseteq \{0,s\}^V$ is an **upper set** if $\sigma \in U$ and $\sigma' \ge \sigma$ coordinatewise imply $\sigma' \in U$. We write $\mu \succeq_{\mathrm{st}} \nu$ if $\mu(U) \ge \nu(U)$ for every upper set $U \subseteq \{0,s\}^V$. We denote $J_{1,n} := \{1,\dots,n\}$ and, for 1D symmetric ARW with sleep rate $\lambda > 0$, set $s = \frac{\lambda}{1+\lambda} \in (0,1)$, $q = 1-s = \frac{1}{1+\lambda}$, $P(v, v\pm 1) = 1/2$ (with sinks $0$ and $n+1$), and $\pi_n := \mathrm{Law}(\mathrm{Stab}_{J_{1,n}}(\mathbf{1}_{J_{1,n}}))$. By [LL24, Theorem 1 and Lemma 6], the stationary law $\pi_{[-L,L]}$ of PC-013977 is unique and equals the shift of $\pi_{2L+1}$ to $[-L,L]$.

Let $P_{\mathrm{kill}}(v,w) := q_v P(v,w)$ for $v,w \in V$. Since $0 \le P_{\mathrm{kill}} \le P$ entrywise and every $v \in V$ reaches $z$ under $P$, $\max_{v\in V} \sum_{w\in V} P_{\mathrm{kill}}^{|V|}(v,w) < 1$: take a shortest path $v = v_0, \dots, v_k = z$ ($k \le |V|$) under $P$; if some vertex on it has sleep probability $1$, let $j^* \le k-1$ be the *first* index with $s_{v_{j^*}} = 1$, so the killed walk follows $v_0 \to \dots \to v_{j^*}$ with strictly positive probability and dies at step $j^* + 1 \le |V|$; otherwise it follows $v_0 \to \dots \to v_k = z$ and exits at step $k \le |V|$ with strictly positive probability. Thus $\rho(P_{\mathrm{kill}}) < 1$ and the killed Green's function
$$\widetilde{G} := (I - P_{\mathrm{kill}})^{-1} = \sum_{k=0}^{\infty} P_{\mathrm{kill}}^k$$
is well-defined, finite, and entrywise nonnegative on $V \times V$ with $\widetilde{G}(v,v) \ge 1$ for all $v \in V$. For any $u \in V$, let $\widetilde{H}(x,u) := \widetilde{G}(x,u)/\widetilde{G}(u,u)$ be the probability that the walk started at $x$ (killed upon sleeping or entering $z$) hits $u$ before dying; let $\widetilde{G}_u$ be the Green's function of the walk additionally killed upon hitting $u$ (so $\widetilde{G}_u(x,u) = 0$ and $\widetilde{G}_u(u,w) = 0$); and let $\widetilde{p}(x,z)$ (resp. $\widetilde{p}_u(x,z)$) be the probability of exiting to $z$ before dying (resp. before hitting $u$ or dying).

### 1.3 IDLA Flattening Lemma

**Lemma 0 (Reduction to binary active configurations).** *Let $G = (V \cup \{z\}, E)$ be a finite digraph with $z$ reachable from all $v \in V$ and $(s_v) \in [0,1]^V$. If $\mathrm{Stab}_V(\mathbf{1}_{T \cup \{w\}}) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\mathbf{1}_T)$ holds for all $T \subsetneq V$ and all $w \in V \setminus T$, then $\mathrm{Stab}_V(\eta + \delta_y) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\eta)$ holds for all active $\eta : V \to \mathbb{N}$ and all $y \in V$.*

*Proof.* Starting from $\eta$, repeatedly topple any site containing $\ge 2$ active particles (a legal partial execution; sleep instructions are ignored while occupancy is $\ge 2$, and termination is a.s. finite since every vertex reaches $z$) until every site has at most $1$ active particle. Denote the resulting configuration by $\mathbf{1}_T$ and odometer by $g$. The exact same toppling sequence is legal for $\eta + \delta_y$ and produces $\mathbf{1}_T + \delta_y$ with odometer $g$. By the Strong Markov Property for quenched instructions [LL24, Lemma 1], conditioned on $(T, g)$, the future stacks $\tau^g$ are i.i.d. with the original law.
- If $y \notin T$, then $\mathbf{1}_T + \delta_y = \mathbf{1}_{T \cup \{y\}}$, so the hypothesis applies directly.
- If $y \in T$, perform the same flattening step on $(\mathbf{1}_T + \delta_y, \tau^g)$: repeatedly topple the unique site with $2$ active particles until either it exits to $z$ (producing $\mathbf{1}_T$) or hits some $w \in V \setminus T$ (producing $\mathbf{1}_{T \cup \{w\}}$), with stopping odometer $g' \ge g$. By [LL24, Lemma 1], conditioned on this outcome and $g'$, the remaining stacks $\tau^{g'}$ are i.i.d., so $\mathrm{Law}(\mathrm{Stab}_V(\mathbf{1}_T, \tau^{g'}) \mid \text{outcome}, g') = \mathrm{Law}(\mathrm{Stab}_V(\mathbf{1}_T))$. Comparing against $\mathbf{1}_T$ on exit and against $\mathbf{1}_{T \cup \{w\}}$ on hitting $w$ finishes the proof. $\square$

---

## 2. Exact Reduction Theorem (Conjecture M $\implies$ Full PC-013977)

Define the central conjecture:

> **Conjecture M (Monotonicity in active initial configurations).** For every finite digraph $G = (V \cup \{z\}, E)$ with sink $z$ reachable from all $v \in V$, every $(s_v) \in [0,1]^V$, every active $\eta : V \to \mathbb{N}$, and every $y \in V$,
> $$\mathrm{Stab}_V(\eta + \delta_y) \;\succeq_{\mathrm{st}}\; \mathrm{Stab}_V(\eta) \quad \text{coordinatewise on } \{0,s\}^V.$$

For PC-013977 we only need the specialized 1D symmetric case:
$$\text{(}\mathbf{M}_{1\mathrm{D}}\text{)} \quad \forall n \ge 1,\; \forall \text{ active } \eta : J_{1,n} \to \mathbb{N},\; \forall W \subseteq J_{1,n}: \quad \mathbb{P}\bigl(\mathrm{Stab}_{J_{1,n}}(\eta + \delta_n)|_W \equiv s\bigr) \ge \mathbb{P}\bigl(\mathrm{Stab}_{J_{1,n}}(\eta)|_W \equiv s\bigr).$$

**Theorem 1 (Exact Reduction).** *Fix $\lambda > 0$ (so $s = \frac{\lambda}{1+\lambda} \in (0,1)$).*
*(a) If for a given $n \ge 1$, $\mathrm{Stab}_{J_{1,n}}(\eta + \delta_n) \succeq_{\mathrm{st}} \mathrm{Stab}_{J_{1,n}}(\eta)$ holds for all active $\eta : J_{1,n} \to \mathbb{N}$, then $\pi_{n+1}|_{J_{1,n}} \succeq_{\mathrm{st}} \pi_n$ coordinatewise on $\{0,s\}^{J_{1,n}}$. (More generally, for any fixed family $\mathcal{U}$ of upper sets on $\{0,s\}^{J_{1,n}}$, $\mathbb{P}(\mathrm{Stab}_{J_{1,n}}(\eta+\delta_n)\in U) \ge \mathbb{P}(\mathrm{Stab}_{J_{1,n}}(\eta)\in U)$ for all active $\eta$ and all $U \in \mathcal{U}$ implies $\pi_{n+1}|_{J_{1,n}}(U) \ge \pi_n(U)$ for all $U \in \mathcal{U}$.)*
*(b) If $(\mathbf{M}_{1\mathrm{D}})$ holds for all $n \ge 1$, then for every finite $W \subset \mathbb{Z}$ and every pattern $\xi \in \{0,s\}^W$, the limit $\lim_{L \to \infty} \pi_{[-L,L]}(\sigma|_W = \xi)$ exists and defines a unique bulk probability measure $\pi$ on $\{0,s\}^{\mathbb{Z}}$ (resolving PC-013977 in full).*
*(c) Under $(\mathbf{M}_{1\mathrm{D}})$, $\pi$ is translation invariant and reflection invariant.*
*(d) Under $(\mathbf{M}_{1\mathrm{D}})$, $\pi(\sigma(0) = s) = \rho_{\mathrm{FE}}(\lambda)$.*

*Proof.*
**(a)** Set $V := J_{1,n+1}$ with sinks $0$ and $n+2$, and let $\tau = (\tau_{x,j})_{x \in V, j \ge 1}$ be i.i.d. instructions with parameters $(s, \frac{1-s}{2}, \frac{1-s}{2})$. Adapting Forien's ejector-seat construction [For25, Sec. 3.2–3.3] to the right endpoint $n+1$, for each integer $k \ge 1$ define the modified array $\tau_k$ by setting
$$(\tau_k)_{x,j} := \begin{cases} \mathrm{right} & \text{if } x = n+1 \text{ and } j \ge k, \\ \tau_{x,j} & \text{otherwise,} \end{cases}$$
so that every instruction at $n+1$ with index $j \ge k$ jumps directly to the sink $n+2$. Set $\sigma_k := \mathrm{Stab}_V(\mathbf{1}_V, \tau_k)|_{J_{1,n}}$.

- For $k = 1$, every instruction at $n+1$ jumps straight to the sink $n+2$, so site $n+1$ acts as an absorbing sink for $J_{1,n}$ and $\sigma_1 = \mathrm{Stab}_{J_{1,n}}(\mathbf{1}_{J_{1,n}}, \tau|_{J_{1,n}}) \sim \pi_n$.
- Since $m_V(\mathbf{1}_V, \tau)(n+1) < \infty$ almost surely, $\sigma_k = \mathrm{Stab}_V(\mathbf{1}_V, \tau)|_{J_{1,n}} \sim \pi_{n+1}|_{J_{1,n}}$ for all $k > m_V(\mathbf{1}_V, \tau)(n+1)$. Hence $\sigma_k \to \mathrm{Stab}_V(\mathbf{1}_V, \tau)|_{J_{1,n}}$ a.s., and because $\{0,s\}^{J_{1,n}}$ is finite, $\mathbb{P}(\sigma_k \in U) \to \pi_{n+1}|_{J_{1,n}}(U)$ for every $U \subseteq \{0,s\}^{J_{1,n}}$.

Fix $k \ge 1$ and $U \in \mathcal{U}$. We show $\mathbb{P}(\sigma_{k+1} \in U) \ge \mathbb{P}(\sigma_k \in U)$ by conditioning on $\tau_{n+1,k}$ (note $\tau_k$ and $\tau_{k+1}$ agree everywhere except at $(n+1, k)$, where $\tau_k$ has `right` and $\tau_{k+1}$ has $\tau_{n+1,k}$):

- *Case 1: $\tau_{n+1,k} = \mathrm{right}$.* Then $\tau_k = \tau_{k+1}$ identically, so $\sigma_{k+1} = \sigma_k$.
- *Case 2: $\tau_{n+1,k} = \mathrm{sleep}$.* Starting from $\mathbf{1}_V$, legally topple unstable sites in $J_{1,n}$ and allow up to $k-1$ legal topplings at $n+1$, stopping when either (i) $V$ is stable (so the odometer at $n+1$ is $< k$ and $\tau_{n+1,k}$ is never used, giving $\sigma_{k+1} = \sigma_k$), or (ii) $J_{1,n}$ is stable and site $n+1$ has $c \ge 1$ active particles with odometer $k-1$. In subcase (ii), execute the $k$-th instruction at $n+1$: if $c = 1$, under $\tau_{k+1}$ the particle sleeps at $n+1$ and $V$ is stable, whereas under $\tau_k$ it exits to $n+2$ and $V$ is stable; if $c \ge 2$, the sleep instruction is ignored under $\tau_{k+1}$ and all subsequent instructions at $n+1$ (index $j \ge k+1$ in $\tau_{k+1}$ and $j \ge k$ in $\tau_k$) are `right`, so all $c$ particles exit to $n+2$ without touching $J_{1,n}$. Thus $\sigma_{k+1} = \sigma_k$ identically in Case 2 as well.
- *Case 3: $\tau_{n+1,k} = \mathrm{left}$.* Starting from $\mathbf{1}_V$, run Step 1: repeatedly topple the **rightmost** unstable site in $V$, stopping as soon as either (i) $V$ is stable, or (ii) the odometer at $n+1$ equals $k-1$ and site $n+1$ is unstable. (Step 1 uses only instructions in $\tau$ with index $< k$ at $n+1$, so it is identical under $\tau_k$ and $\tau_{k+1}$, and never reads $\tau_{n+1,k}$.)

  We verify by induction on Step 1 topplings the invariant: **no sleeping particle lies strictly to the left of any active particle.** Initially $\mathbf{1}_V$ has no sleepers. Suppose the invariant holds and we topple the rightmost unstable site $x \in V$; then $\{1,\dots,x-1\}$ contains no sleepers and $\{x+1,\dots,n+1\}$ contains no active particles.
  - If $\tau$ puts the particle at $x$ to sleep, $x$ becomes $s$ and all remaining active particles lie in $\{1,\dots,x-1\}$.
  - If it jumps right to $x+1$ (or sink $n+2$), any sleeper at $x+1$ wakes (becoming active), $x$ is empty or active, all active particles lie in $\{1,\dots,x+1\}$, and all sleepers lie in $\{x+2,\dots,n+1\}$.
  - If it jumps left to $x-1$, since $\{1,\dots,x-1\}$ had no sleepers, all sleepers remain in $\{x+1,\dots,n+1\}$ while all active particles lie in $\{1,\dots,x\}$.
  Thus the invariant is preserved at every step.

  On stopping event (i), the odometer at $n+1$ is $\le k-1$, so $\tau_{n+1,k}$ is never used and $\sigma_{k+1} = \sigma_k$. On stopping event (ii), let $h_1 : V \to \mathbb{N}$ be the Step 1 odometer (with $h_1(n+1) = k-1$), let $\eta_1$ be the resulting configuration restricted to $J_{1,n}$, and let $c \ge 1$ be the number of active particles at $n+1$. Because $n+1$ is active, the invariant guarantees that **$\eta_1 : J_{1,n} \to \mathbb{N}$ is purely active (zero sleepers in $J_{1,n}$)**. Since $h_1(n+1) = k-1$, the stopping event (ii) and $(\eta_1, c, h_1)$ belong to $\mathcal{F}_{h_1}$ and are independent of $\tau_{n+1,k}$; by [LL24, Lemma 1], conditioned on (ii), $(\eta_1, c, h_1)$, and $\{\tau_{n+1,k} = \mathrm{left}\}$, the remaining stacks $\tau' := \tau^{h_1}|_{J_{1,n}}$ on $J_{1,n}$ are i.i.d. with the original instruction law.

  Now execute instruction $(n+1, k)$ and finish stabilization. In both $\tau_k$ and $\tau_{k+1}$, all instructions at $n+1$ with index $j \ge k+1$ are `right` (straight to sink $n+2$), so the remaining $c-1$ particles at $n+1$ and every particle subsequently entering $n+1$ from $n$ exit immediately to $n+2$ without sleeping or jumping left. By the Abelian property,
  $$\sigma_k = \mathrm{Stab}_{J_{1,n}}(\eta_1, \tau'), \qquad \sigma_{k+1} = \mathrm{Stab}_{J_{1,n}}(\eta_1 + \delta_n, \tau').$$
  By hypothesis, $\mathbb{P}(\sigma_{k+1} \in U \mid \text{(ii)}, \eta_1, c, h_1, \tau_{n+1,k} = \mathrm{left}) \ge \mathbb{P}(\sigma_k \in U \mid \text{(ii)}, \eta_1, c, h_1, \tau_{n+1,k} = \mathrm{left})$.

Combining Cases 1–3 and averaging gives $\mathbb{P}(\sigma_{k+1} \in U) \ge \mathbb{P}(\sigma_k \in U)$ for all $k \ge 1$. Telescoping and letting $k \to \infty$ yields $\pi_{n+1}|_{J_{1,n}}(U) \ge \pi_n(U)$.

**(b)** By (a) applied to the family of upper sets $\mathcal{U}_n = \{ \{\sigma : \sigma|_W \equiv s\} : W \subseteq J_{1,n} \}$, we obtain $\pi_{[a, b+1]}(\sigma|_W \equiv s) \ge \pi_{[a, b]}(\sigma|_W \equiv s)$ whenever $W \subseteq [a,b]$. By reflection symmetry, $\pi_{[a-1, b]}(\sigma|_W \equiv s) \ge \pi_{[a, b]}(\sigma|_W \equiv s)$. Hence for every finite $W \subset \mathbb{Z}$, the sequence $L \mapsto \pi_{[-L,L]}(\sigma|_W \equiv s)$ (for $W \subseteq [-L,L]$) is non-decreasing and bounded in $[0,1]$, so it converges to a limit $\mu(W) \in [0,1]$ (with $\mu(\emptyset) = 1$). For any finite $W \subset \mathbb{Z}$ and any $\xi \in \{0,s\}^W$, set $A := \{x \in W : \xi(x) = s\}$ and $B := W \setminus A$. By inclusion-exclusion,
$$\pi_{[-L,L]}(\sigma|_W = \xi) = \sum_{C \subseteq B} (-1)^{|C|} \pi_{[-L,L]}(\sigma|_{A \cup C} \equiv s) \xrightarrow{L \to \infty} \sum_{C \subseteq B} (-1)^{|C|} \mu(A \cup C) =: \pi_W(\xi).$$
Because each $\pi_{[-L,L]}|_W$ is a probability measure on the finite set $\{0,s\}^W$, the pointwise limits $(\pi_W)_W$ form a consistent family of probability measures; by Kolmogorov's extension theorem, they determine a unique probability measure $\pi$ on $\{0,s\}^{\mathbb{Z}}$ with $\pi_{[-L,L]}|_W \to \pi|_W$ for every finite $W$.

**(c)** Reflection symmetry $\pi_{[-L,L]}(\sigma|_{-W} \equiv s) = \pi_{[-L,L]}(\sigma|_W \equiv s)$ passes to the limit, giving $\mu(-W) = \mu(W)$. For any finite $W \subset \mathbb{Z}$ and $L$ large enough that $W \cup (W-1) \subseteq [-L,L]$, part (a) and translation invariance of the interval chain give
$$\pi_{[-L,L]}(\sigma|_W \equiv s) \le \pi_{[-L,L+1]}(\sigma|_W \equiv s) = \pi_{[-L-1,L]}(\sigma|_{W-1} \equiv s) \le \pi_{[-L-1,L+1]}(\sigma|_{W-1} \equiv s).$$
Letting $L \to \infty$ gives $\mu(W) \le \mu(W-1)$ for all finite $W \subset \mathbb{Z}$. Applying this to $-W$ and using reflection symmetry gives $\mu(W) = \mu(-W) \le \mu(-W-1) = \mu(W+1)$ for all $W$; replacing $W$ by $W-1$ yields $\mu(W-1) \le \mu(W)$, hence $\mu(W) = \mu(W-1)$ for all finite $W$. Inclusion-exclusion implies that $\pi$ is translation and reflection invariant.

**(d)** By [HJJ24, Theorem 8.4 and Propositions 8.5, 8.10, 8.11] (or [For25, Theorem 2]), $|\sigma|/(2L+1) \to \rho_{\mathrm{FE}}(\lambda)$ in probability under $\pi_{[-L,L]}$, and by bounded convergence $\frac{1}{2L+1}\mathbb{E}_{\pi_{[-L,L]}}[|\sigma|] \to \rho_{\mathrm{FE}}(\lambda)$.
- *Upper bound:* Fix $K \ge 1$. For any $L > K$ and any $i \in [-(L-K), L-K]$, $[i-K, i+K] \subseteq [-L,L]$, so repeated application of (a) (and reflection) gives $\pi_{[-L,L]}(\sigma(i)=s) \ge \pi_{[i-K,i+K]}(\sigma(i)=s) = \pi_{[-K,K]}(\sigma(0)=s)$. Averaging over $|i| \le L-K$ gives
  $$\pi_{[-K,K]}(\sigma(0)=s) \le \frac{1}{2(L-K)+1} \mathbb{E}_{\pi_{[-L,L]}}[|\sigma|].$$
  Letting $L \to \infty$ yields $\pi_{[-K,K]}(\sigma(0)=s) \le \rho_{\mathrm{FE}}(\lambda)$; letting $K \to \infty$ yields $\pi(\sigma(0)=s) \le \rho_{\mathrm{FE}}(\lambda)$.
- *Lower bound:* Fix $L \ge 1$. For any $i \in [-L,L]$, pick $M = L + |i|$ so that $[-L,L] \subseteq [i-M, i+M]$. By (a) and reflection, $\pi_{[-L,L]}(\sigma(i)=s) \le \pi_{[i-M,i+M]}(\sigma(i)=s) = \pi_{[-M,M]}(\sigma(0)=s) \le \pi(\sigma(0)=s)$. Averaging over $i \in [-L,L]$ gives $\frac{1}{2L+1}\mathbb{E}_{\pi_{[-L,L]}}[|\sigma|] \le \pi(\sigma(0)=s)$; letting $L \to \infty$ yields $\rho_{\mathrm{FE}}(\lambda) \le \pi(\sigma(0)=s)$. $\square$

---

## 3. Hierarchy of Stronger and Alternative Conjectures

On arbitrary finite digraphs $G = (V \cup \{z\}, E)$ with sink $z$ reachable from all $v \in V$ and arbitrary $(s_v) \in [0,1]^V$, empirical testing (Section 7.2) uncovered a remarkable hierarchy of conjectures that all pass with zero failures across tens of thousands of exact checks:

- **Conjecture E (Edge-diversion monotonicity):** If $P'$ is obtained from $P$ by reducing some entry $P(u,v)$ ($u,v \in V$) to $P'(u,v) \le P(u,v)$ and transferring the mass to $P'(u,z) = P(u,z) + P(u,v) - P'(u,v)$ (keeping $z$ reachable from all vertices), then $\mathrm{Stab}_V(\eta; P) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\eta; P')$ for every active $\eta : V \to \mathbb{N}$.
- **Conjecture M+S (Active-plus-mixed minimum):** For every active $\eta : V \to \mathbb{N}$ and every $\xi : V \to \mathbb{N} \cup \{s\}$, $\mathrm{Stab}_V(\eta + \xi) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\eta)$.
- **Conjecture S (Adding one sleeper):** For every active $\eta : V \to \mathbb{N}$ and every $y \in V$ with $\eta(y) = 0$, $\mathrm{Stab}_V(\eta + s\delta_y) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\eta)$.
- **Conjecture $\mathbf{E}_y$ (Visit-conditioned monotonicity):** For every active $\eta : V \to \mathbb{N}$ and every $y \in V$ with $\mathbb{P}(E_y) > 0$, where $E_y := \{\eta \text{ visits } y \text{ during stabilization on } V\}$,
  $$\mathrm{Law}\bigl(\mathrm{Stab}_V(\eta + \delta_y) \mid E_y\bigr) \;\succeq_{\mathrm{st}}\; \mathrm{Law}\bigl(\mathrm{Stab}_V(\eta) \mid E_y\bigr).$$
- **Conjecture V1 (Substochastic contraction inequality):** For every active $\eta : V \to \mathbb{N}$ and every upper set $U \subseteq \{0,s\}^V$, writing $F(\xi) := \mathbb{P}(\mathrm{Stab}_V(\xi) \in U)$ and $D(\eta; y) := F(\eta + \delta_y) - F(\eta)$,
  $$D(\eta; y) - \sum_{u \in V} K_\eta(y, u) D(\eta; u) \ge 0 \qquad \forall y \in V,$$
  where $K_\eta(y,u) := \mathbb{E}_{\sigma = \mathrm{Stab}_V(\eta)}\bigl[\mathbf{1}\{u \in A(\sigma)\}\,\widetilde{H}_{A(\sigma)}(y, u)\bigr]$, $A(\sigma) := \{v \in V : \sigma(v)=s\}$, and $\widetilde{H}_A(y,u)$ is the probability that a $P$-walk started at $y$ (killed on sleeping in $V \setminus A$ or exiting to $z$) first hits $A$ at $u$ (with $\widetilde{H}_A(y,u) = \delta_{y,u}$ for $y \in A$).

**Proposition 2 (Exact Implications).** *Over the class of all finite digraphs $G = (V \cup \{z\}, E)$ with sink $z$ reachable from all $v \in V$ and all $(s_v) \in [0,1]^V$:*
1. $\mathbf{E} \implies \mathbf{M}$ *(and also implies $\pi_V|_W \succeq_{\mathrm{st}} \pi_W$ for every nonempty $W \subseteq V$, where $\pi_W$ treats $V \setminus W$ as sink, and implies an affirmative answer to Forien's open question [For25, Sec. 2.5]).*
2. $\mathbf{M{+}S} \implies \mathbf{S}$ and $\mathbf{M{+}S} \implies \mathbf{M}$.
3. $\mathbf{E}_y \implies \mathbf{S} \implies \mathbf{M}$.
4. $\mathbf{V1} \implies \mathbf{M}$.

*Proof.*
1. **$\mathbf{E} \implies \mathbf{M}$:** Given $G$, active $\eta$, and $y \in V$, form $\widehat{V} = V \cup \{x\}$ by adding a new vertex $x$ with $s_x = 0$ and $P(x,y) = 1$ (so $x$ reaches $z$ via $y$). Let $P'$ divert $x \to y$ to $x \to z$ (so $x$ reaches $z$ directly). Then $\mathrm{Stab}_{\widehat{V}}(\eta + \delta_x; P)|_V = \mathrm{Stab}_V(\eta + \delta_y; P)$ while $\mathrm{Stab}_{\widehat{V}}(\eta + \delta_x; P')|_V = \mathrm{Stab}_V(\eta; P)$. For $\pi_V|_W \succeq_{\mathrm{st}} \pi_W$, divert all edges $(u,w)$ with $u \in V \setminus W$ and $w \in W$ to $(u,z)$: every vertex in $V \setminus W$ then reaches $z$ in one step (hence every $w \in W$ still reaches $z$), no particle from $V \setminus W$ enters $W$, and particles leaving $W$ cannot return, so $\mathrm{Stab}_V(\mathbf{1}_V; P')|_W = \mathrm{Stab}_W(\mathbf{1}_W; P_W)$. Finally, $|\sigma| = \sum_{v\in V} \mathbf{1}\{\sigma(v)=s\}$ is an increasing function on $\{0,s\}^V$, so $\mathbf{E}$ immediately yields stochastic decrease of $|\mathrm{Stab}_V(\eta)|$ under diverting any oriented edge to $z$, answering [For25, Sec. 2.5].
2. **$\mathbf{M{+}S} \implies \mathbf{S}, \mathbf{M}$:** Take $\xi = s\delta_y$ and $\xi = \delta_y$, respectively.
3. **$\mathbf{E}_y \implies \mathbf{S}$:** Fix active $\eta$ and $y \in V$ with $\eta(y)=0$. Stabilize $\eta$ on $V \setminus \{y\}$ first, yielding $(\sigma', k\delta_y)$ with $\sigma' \in \{0,s\}^{V \setminus \{y\}}$ and $k \in \mathbb{N}$. Note $E_y = \{k \ge 1\}$. On $E_y^c = \{k = 0\}$, $\mathrm{Stab}_V(\eta + s\delta_y) = \sigma' + s\delta_y \ge \sigma' = \mathrm{Stab}_V(\eta)$ pointwise. On $E_y = \{k \ge 1\}$, $\eta + s\delta_y$ reaches $\sigma' + (s+k)\delta_y = \sigma' + (k+1)\delta_y$, matching $\eta + \delta_y$ after stabilizing $V \setminus \{y\}$, so $\mathrm{Stab}_V(\eta + s\delta_y) = \mathrm{Stab}_V(\eta + \delta_y)$ pointwise (equivalently by the preemptive abelian property [HJJM25, Lemma 3.1]). Thus for any upper set $U$,
   $$\mathbb{P}(\mathrm{Stab}_V(\eta+s\delta_y)\in U) - \mathbb{P}(\mathrm{Stab}_V(\eta)\in U) \ge \mathbb{P}(E_y)\bigl[\mathbb{P}(\mathrm{Stab}_V(\eta+\delta_y)\in U \mid E_y) - \mathbb{P}(\mathrm{Stab}_V(\eta)\in U \mid E_y)\bigr] \ge 0.$$
   **$\mathbf{S} \implies \mathbf{M}$:** Fix active $\eta$ and upper set $U$, and write $D_y := F(\eta + \delta_y) - F(\eta)$. Toppling one active particle at $y$ first in $\eta + \delta_y$:
   - If $\eta(y) \ge 1$, the site has $\ge 2$ active particles and ignores sleep instructions, giving $F(\eta + \delta_y) = \sum_{w \in V} P(y,w) F(\eta + \delta_w) + P(y,z) F(\eta)$, i.e., $D_y = \sum_{w \in V} P(y,w) D_w$.
   - If $\eta(y) = 0$, the particle sleeps w.p. $s_y$ or jumps w.p. $q_y$, giving $D_y = s_y\bigl[F(\eta + s\delta_y) - F(\eta)\bigr] + q_y \sum_{w \in V} P(y,w) D_w \ge q_y \sum_{w \in V} P(y,w) D_w$ by $\mathbf{S}$.

   Thus $(I - M_\eta) D \ge 0$, where $M_\eta(y,w) := P(y,w)$ if $\eta(y) \ge 1$ and $q_y P(y,w)$ if $\eta(y) = 0$. Clearly $0 \le M_\eta \le P$ entrywise. For every $y \in V$, take a shortest path $y = v_0, \dots, v_k = z$ ($k \le |V|$) under $P$: if some $v_j$ ($j < k$) satisfies $\eta(v_j) = 0$ and $s_{v_j} = 1$, let $j^*$ be the *first* such index, so the $M_\eta$-chain follows $v_0 \to \dots \to v_{j^*}$ with strictly positive probability and dies at step $j^* + 1 \le |V|$ (row $v_{j^*}$ of $M_\eta$ is identically $0$); otherwise every step satisfies $M_\eta(v_j, v_{j+1}) > 0$ and the chain exits to $z$ at step $k \le |V|$ with strictly positive probability. Hence $\max_{y\in V} \sum_{w\in V} M_\eta^{|V|}(y,w) < 1$, so $\rho(M_\eta) < 1$ and $(I - M_\eta)^{-1} = \sum_{m=0}^{\infty} M_\eta^m \ge 0$. Multiplying $(I - M_\eta) D \ge 0$ by $(I - M_\eta)^{-1}$ gives $D \ge 0$.
4. **$\mathbf{V1} \implies \mathbf{M}$:** Assume first $(s_v) \in [0,1)^V$. Then every particle of $\eta$ has strictly positive probability to exit to $z$ along a shortest path without sleeping, so $\mathbb{P}(\sigma = 0) > 0$. On $\{\sigma = 0\}$ we have $A(\sigma) = \emptyset$ and $\sum_{u \in A(\sigma)} \widetilde{H}_{A(\sigma)}(y,u) = 0$, while for every $\sigma \neq 0$ we have $\sum_{u \in A(\sigma)} \widetilde{H}_{A(\sigma)}(y,u) \le 1$. Hence for every $y \in V$,
   $$\sum_{u \in V} K_\eta(y,u) = \mathbb{E}_\sigma\Bigl[\sum_{u \in A(\sigma)} \widetilde{H}_{A(\sigma)}(y,u)\Bigr] \le 1 - \mathbb{P}(\sigma = 0) < 1.$$
   Since $K_\eta \ge 0$ has $\|K_\eta\|_\infty < 1$, $(I - K_\eta)^{-1} = \sum_{m=0}^\infty K_\eta^m \ge 0$, so $(I - K_\eta) D \ge 0$ implies $D \ge 0$. For boundary values with some $s_v = 1$, $F(\eta)$ and $F(\eta+\delta_y)$ are continuous on $[0,1]^V$ (Section 1.2); taking $s_v \uparrow 1$ completes the proof. $\square$

---

## 4. Rigorous Proofs of Special Cases

### 4.1 Theorem 3: Single-Particle Base Case ($|\eta| = 1$, Arbitrary Digraphs)

**Theorem 3.** *Let $G = (V \cup \{z\}, E)$ be any finite digraph with sink $z$ reachable from all $v \in V$ (self-loops permitted), let $(s_v) \in [0,1]^V$, and let $x, y \in V$. Then:*
*(a) (**M**) $\mathrm{Stab}_V(\delta_x + \delta_y) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\delta_x)$.*
*(b) (**S**) If $x \neq y$, $\mathrm{Stab}_V(\delta_x + s\delta_y) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\delta_x)$.*
*(c) (**E**) If $P'(v,w) \le P(v,w)$ for all $v,w \in V$ (mass moved to $z$), $\mathrm{Stab}_V(\delta_x; P) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\delta_x; P')$.*
*(d) (**$\mathbf{E}_y$**) If $x \neq y$ and $\widetilde{H}(x,y) > 0$, $\mathrm{Law}(\mathrm{Stab}_V(\delta_x + \delta_y) \mid E_y) \succeq_{\mathrm{st}} \mathrm{Law}(\mathrm{Stab}_V(\delta_x) \mid E_y)$.*

*Proof.* Fix any upper set $U \subseteq \{0,s\}^V$ and write $F(\xi) := \mathbb{P}(\mathrm{Stab}_V(\xi) \in U)$. If $0 \in U$, then $U = \{0,s\}^V$ and $F \equiv 1$, making (a)–(d) trivial. Assume $0 \notin U$, so $F(0) = 0$. Let $W_U := \{u \in V : s\delta_u \in U\}$. For a single active particle started at $x$, the probability of sleeping at $u$ is $s_u \widetilde{G}(x,u)$ (and exiting to $z$ is $\widetilde{p}(x,z)$), so
$$g(x) := F(\delta_x) = \sum_{u \in W_U} s_u \widetilde{G}(x,u) = \sum_{u \in W_U} s_u \widetilde{G}(u,u)\,\widetilde{H}(x,u).$$

**(a)** By continuity of $F$ on $[0,1]^V$ (as in Proposition 2(4)), assume first $(s_v) \in [0,1)^V$. Write $d(x,y) := F(\delta_x + \delta_y) - F(\delta_x)$. Stabilize $\delta_x$ first to $\sigma \in \{0\} \cup \{s\delta_u : u \in V\}$, and then release $\delta_y$ (stopping if it hits the sleeper at $u$):
- If $\sigma = 0$ (prob $\widetilde{p}(x,z)$), $\delta_y$ stabilizes to $\mathrm{Stab}_V(\delta_y)$, contributing $g(y)$.
- If $\sigma = s\delta_u$ (prob $s_u \widetilde{G}(x,u)$), $\delta_y$ either hits $u$ before sleeping or exiting (prob $\widetilde{H}(y,u)$, waking $u$ into $2\delta_u$, contributing $F(2\delta_u) = g(u) + d(u,u)$), sleeps at $w \neq u$ before hitting $u$ or exiting (prob $s_w \widetilde{G}_u(y,w)$, contributing $F(s\delta_u + s\delta_w)$), or exits to $z$ before hitting $u$ or sleeping (prob $\widetilde{p}_u(y,z)$, contributing $F(s\delta_u) = \mathbf{1}_{u \in W_U}$).

(Note: when $y = u$, $\widetilde{H}(u,u) = 1$ and $\widetilde{G}_u(u,w) = \widetilde{p}_u(u,z) = 0$, so this formula holds for all $x, y, u \in V$.) Subtracting $g(x)$ yields the exact identity
$$d(x,y) = B(x,y) + \sum_{u \in V} s_u \widetilde{G}(x,u)\,\widetilde{H}(y,u)\,d(u,u),$$
where
$$B(x,y) := \widetilde{p}(x,z) g(y) + \sum_{u \in V} s_u \widetilde{G}(x,u)\Bigl[\widetilde{H}(y,u) g(u) + \sum_{w \neq u} s_w \widetilde{G}_u(y,w) F(s\delta_u + s\delta_w) + \widetilde{p}_u(y,z)\mathbf{1}_{u \in W_U}\Bigr] - g(x).$$
Because $U$ is an upper set, $F(s\delta_u + s\delta_w) \ge 1$ for $u \in W_U$ and $F(s\delta_u + s\delta_w) \ge \mathbf{1}_{w \in W_U}$ for $u \notin W_U$. Also note two identities obtained by stopping the killed walk from $y$ at the hitting time $\tau_u$ of $u$:
$$\sum_{w \neq u} s_w \widetilde{G}_u(y,w) + \widetilde{p}_u(y,z) = 1 - \widetilde{H}(y,u), \qquad \widetilde{H}(y,u) g(u) + \sum_{w \neq u} s_w \widetilde{G}_u(y,w)\mathbf{1}_{w \in W_U} = g(y).$$
Substituting into the bracket gives $\ge 1 - \widetilde{H}(y,u)(1 - g(u))$ for $u \in W_U$ and $\ge g(y)$ for $u \notin W_U$. Using $\widetilde{p}(x,z) + \sum_{u \notin W_U} s_u \widetilde{G}(x,u) = 1 - \sum_{u \in W_U} s_u \widetilde{G}(x,u) = 1 - g(x)$, we obtain
$$\begin{aligned}
B(x,y) &\ge (1 - g(x)) g(y) + g(x) - \sum_{u \in W_U} s_u \widetilde{G}(x,u)\,\widetilde{H}(y,u)(1 - g(u)) - g(x) \\
&= \sum_{u \in W_U} s_u \widetilde{G}(u,u)\,\widetilde{H}(y,u)\Bigl[(1 - g(x)) - \widetilde{H}(x,u)(1 - g(u))\Bigr],
\end{aligned}$$
where we substituted $g(y) = \sum_{u \in W_U} s_u \widetilde{G}(u,u)\widetilde{H}(y,u)$ and $\widetilde{G}(x,u) = \widetilde{G}(u,u)\widetilde{H}(x,u)$. For every $u \in V$, stopping the killed walk from $x$ at $\tau_u$ gives
$$1 - g(x) = \mathbb{P}_x(\text{does not sleep in } W_U) \ge \mathbb{P}_x(\tau_u < \tau_{\mathrm{end}}) \cdot \mathbb{P}_u(\text{does not sleep in } W_U) = \widetilde{H}(x,u)(1 - g(u)).$$
Hence $B(x,y) \ge 0$ for all $x, y \in V$. Setting $y = x$, define the matrix $K(x,u) := s_u \widetilde{G}(x,u)\widetilde{H}(x,u) \ge 0$. For every $x \in V$, $\sum_{u \in V} K(x,u) \le \sum_{u \in V} s_u \widetilde{G}(x,u) = 1 - \widetilde{p}(x,z) < 1$ (since $s_v < 1$ for all $v$). Thus $\|K\|_\infty < 1$ and $(I - K)^{-1} = \sum_{m=0}^\infty K^m \ge 0$. From $(I - K) d_{\mathrm{diag}} = B_{\mathrm{diag}} \ge 0$ we get $d(u,u) \ge 0$ for all $u \in V$. Plugging back into $d(x,y) = B(x,y) + \sum_u s_u \widetilde{G}(x,u)\widetilde{H}(y,u)d(u,u)$ gives $d(x,y) \ge 0$ for all $x, y \in V$. Letting $s_v \uparrow 1$ covers all $(s_v) \in [0,1]^V$.

**(b)** Run $\delta_x$ on $s\delta_y$ until hitting $y$, sleeping in $V \setminus \{y\}$, or exiting to $z$. Comparing with $F(\delta_x)$ stopped at the same time gives
$$F(\delta_x + s\delta_y) - F(\delta_x) = \widetilde{H}(x,y)\bigl[F(2\delta_y) - F(\delta_y)\bigr] + \sum_{w \neq y} s_w \widetilde{G}_y(x,w)\bigl[F(s\delta_w + s\delta_y) - F(s\delta_w)\bigr] + \widetilde{p}_y(x,z) F(s\delta_y) \ge 0,$$
using (a) for the first term and that $U$ is an upper set for the second and third terms.

**(c)** We have $0 \le P'_{\mathrm{kill}} \le P_{\mathrm{kill}}$ entrywise, so $\widetilde{G}_{P'} = \sum_{k=0}^\infty (P'_{\mathrm{kill}})^k \le \sum_{k=0}^\infty P_{\mathrm{kill}}^k = \widetilde{G}_P$ entrywise, hence $\sum_{u \in W_U} s_u \widetilde{G}_{P'}(x,u) \le \sum_{u \in W_U} s_u \widetilde{G}_P(x,u)$.

**(d)** Stabilize $\delta_x$ on $V \setminus \{y\}$ first. On $E_y = \{\delta_x \text{ hits } y \text{ before sleeping in } V\setminus\{y\} \text{ or exiting}\}$, the resulting state is $\delta_y$ (from $\delta_x$) and $2\delta_y$ (from $\delta_x + \delta_y$), with fresh i.i.d. remaining stacks by [LL24, Lemma 1]. Thus $\mathrm{Law}(\mathrm{Stab}_V(\delta_x+\delta_y)\mid E_y) = \mathrm{Law}(\mathrm{Stab}_V(2\delta_y)) \succeq_{\mathrm{st}} \mathrm{Law}(\mathrm{Stab}_V(\delta_y)) = \mathrm{Law}(\mathrm{Stab}_V(\delta_x)\mid E_y)$ by (a) with $x=y$. $\square$

---

### 4.2 Theorem 4: All Finite DAGs

**Theorem 4.** *Let $G = (V \cup \{z\}, E)$ be a finite directed acyclic graph (no directed cycles among distinct vertices in $V$; self-loops $P(v,v) \in [0,1)$ are allowed), with arbitrary $(s_v) \in [0,1]^V$. Then:*
*(a) Conjectures **M**, **S**, and **M+S** hold for all active $\eta : V \to \mathbb{N}$ and all $\xi : V \to \mathbb{N} \cup \{s\}$.*
*(b) Conjecture **E** holds for all off-diagonal edge diversions $P'(u,v) \le P(u,v)$ ($u \neq v$, keeping $P(v,v)$ fixed, mass moved to $z$) and all active $\eta$.*

*Proof.* Conditioning out self-loops at each $v \in V$ replaces $s_v$ by $s_v^{\mathrm{eff}} := \frac{s_v}{1 - q_v P(v,v)} \in [0,1]$ and $P(v,w)$ ($w \in (V\setminus\{v\})\cup\{z\}$) by $P^{\mathrm{eff}}(v,w) := \frac{P(v,w)}{1 - P(v,v)}$; this preserves the exact law of stabilization both at occupancy $1$ (since $q_v^{\mathrm{eff}} P^{\mathrm{eff}}(v,w) = \frac{q_v P(v,w)}{1 - q_v P(v,v)}$) and at occupancy $\ge 2$ (where sleep instructions are ignored).

Order $V = \{v_1, \dots, v_n\}$ topologically so that $P^{\mathrm{eff}}(v_i, v_j) > 0 \implies j > i$. At each $v_i$, sample independently a sleep indicator $B_i \sim \mathrm{Ber}(s_{v_i}^{\mathrm{eff}})$ and an i.i.d. sequence of outgoing destinations $(X_{i,r})_{r \ge 1}$ with law $P^{\mathrm{eff}}(v_i, \cdot)$ on $\{v_{i+1}, \dots, v_n, z\}$. Stabilize in topological order $i = 1, \dots, n$: when reaching $v_i$, no later site can send particles back to $v_i$. Let $k_i \in \mathbb{N}$ be the number of active particles accumulated at $v_i$ and $\beta_i \in \{0,1\}$ indicate whether a pre-existing sleeper sits at $v_i$ (so $\beta_i = 0$ for active $\eta$, and $\beta_i = \mathbf{1}\{\xi(v_i)=s\}$ for $\eta + \xi$).
- If $k_i = 0$: site $v_i$ outputs $\sigma(v_i) = s\beta_i$ and emits $m_i = 0$ outgoing particles.
- If $k_i \ge 1$: total particles at $v_i$ is $n_i = k_i + \beta_i \ge 1$ (all active, since if $\beta_i = 1$ the arrival wakes the sleeper). The first $n_i - 1$ particles jump (cannot sleep) to $X_{i,1}, \dots, X_{i, n_i-1}$; the last particle sleeps ($\sigma(v_i)=s$) if $B_i = 1$, or jumps to $X_{i, n_i}$ if $B_i = 0$. Thus $\sigma(v_i) = s B_i$ and the emitted multiset is $\{X_{i,1}, \dots, X_{i, m_i}\}$ with $m_i = n_i - B_i$.

**(a)** Couple $\eta$ and $\eta + \xi$ using the same $(B_i, (X_{i,r}))$. Write $(k_i, \beta_i = 0, m_i)$ for $\eta$ and $(k'_i, \beta'_i, m'_i)$ for $\eta + \xi$. Assume inductively $k'_i \ge k_i$ (after adding $\xi(v_i)$'s active particles, which only increases $k'_i$). If $k_i = 0$, then $\sigma(v_i) = 0 \le \sigma'(v_i)$ and $m_i = 0 \le m'_i$. If $k_i \ge 1$, then $k'_i \ge k_i \ge 1$, so $\sigma'(v_i) = s B_i = \sigma(v_i)$ and $m'_i = k'_i + \beta'_i - B_i \ge k_i - B_i = m_i$. Hence the emitted multiset for $\eta + \xi$ contains that for $\eta$, preserving $k'_j \ge k_j$ for all $j > i$. Thus $\sigma' \ge \sigma$ coordinatewise a.s.

**(b)** With $P'(v_i, v_j) \le P(v_i, v_j)$ ($j > i$) and $P(v_i, v_i)$ fixed, we have $s_{v_i}^{\mathrm{eff}}$ unchanged and $(P')^{\mathrm{eff}}(v_i, v_j) \le P^{\mathrm{eff}}(v_i, v_j)$ for all $j > i$. Couple $(X'_{i,r}, X_{i,r})$ identically across $i,r$ so that $X'_{i,r} = v_j \implies X_{i,r} = v_j$ (and diverted mass maps $X'_{i,r} = z$ while $X_{i,r} \in V$), sharing the same $B_i$. Induction on $i$ yields $k'_i \le k_i$, hence $m'_i \le m_i$ and $\sigma'(v_i) \le \sigma(v_i)$ coordinatewise a.s. $\square$

---

### 4.3 Theorem 5: All $|V| = 2$ Finite Digraphs (and $\pi_3|_{J_{1,2}} \succeq_{\mathrm{st}} \pi_2$)

**Theorem 5.** *Let $G = (\{0,1,z\}, E)$ be any 2-vertex digraph with sink $z$ reachable from both $0$ and $1$ (allowing arbitrary self-loops $P(0,0), P(1,1) \in [0,1)$), and let $(s_0, s_1) \in [0,1]^2$. Then:*
*(a) Conjectures **M** and **S** hold for all active $\eta : \{0,1\} \to \mathbb{N}$ and all upper sets $U \subseteq \{0,s\}^2$.*
*(b) Conjecture **E** holds for all off-diagonal edge diversions $P'(u,v) \le P(u,v)$ ($u \neq v$, keeping $P(0,0), P(1,1)$ fixed) and all active $\eta$.*
*(c) In particular, for 1D symmetric ARW and every $\lambda > 0$, $\pi_3|_{J_{1,2}} \succeq_{\mathrm{st}} \pi_2$ coordinatewise on $\{0,s\}^2$.*

*Proof.* Conditioning out self-loops as in Theorem 4 defines effective sleep probabilities $s_i^{\mathrm{eff}} = \frac{s_i}{1 - q_i P(i,i)} \in [0,1]$ (relabeled $s_0, s_1$ below, with $q_i = 1 - s_i$) and effective jump probabilities $a := \frac{P(0,1)}{1 - P(0,0)} \in [0,1]$ and $b := \frac{P(1,0)}{1 - P(1,1)} \in [0,1]$. Because $z$ is reachable from both $0$ and $1$, we cannot have $a = b = 1$; thus $ab < 1$, and both denominators
$$D_1 := 1 - ab(1 - s_0 s_1) \ge 1 - ab > 0, \qquad D_2 := 1 - ab q_0 q_1 \ge 1 - ab > 0$$
are strictly positive on all of $[0,1]^2$.

For any target $\sigma \in \{0,s\}^2$, write $f_{\eta} := \mathbb{P}(\mathrm{Stab}_V(\eta) = \sigma)$. First-step decomposition (toppling a site with count $2$ first, else site $0$) gives the linear system:
$$\begin{aligned}
f_{10} &= s_0 \mathbf{1}_{\sigma=(s,0)} + q_0 a f_{01} + q_0(1-a)\mathbf{1}_{\sigma=(0,0)}, &
f_{01} &= s_1 \mathbf{1}_{\sigma=(0,s)} + q_1 b f_{10} + q_1(1-b)\mathbf{1}_{\sigma=(0,0)}, \\
f_{s1} &= s_1 \mathbf{1}_{\sigma=(s,s)} + q_1 b f_{20} + q_1(1-b)\mathbf{1}_{\sigma=(s,0)}, &
f_{1s} &= s_0 \mathbf{1}_{\sigma=(s,s)} + q_0 a f_{02} + q_0(1-a)\mathbf{1}_{\sigma=(0,s)}, \\
f_{20} &= a f_{11} + (1-a) f_{10}, \quad f_{02} = b f_{11} + (1-b) f_{01}, &
f_{11} &= s_0 f_{s1} + q_0 a f_{02} + q_0(1-a) f_{01}.
\end{aligned}$$
Solving explicitly (verified symbolically in `verify_proofs.py` [1]) gives, for the 4 nontrivial upper sets $U \subseteq \{0,s\}^2$:
$$\begin{aligned}
\mathbb{P}_{11}(s,s) - \mathbb{P}_{10}(s,s) &= \frac{s_0 s_1}{D_1} \ge 0, \\
\mathbb{P}_{11}(0=s) - \mathbb{P}_{10}(0=s) &= \frac{ab s_0 s_1 q_0 (1 - b q_1)}{D_1 D_2} \ge 0, \\
\mathbb{P}_{11}(1=s) - \mathbb{P}_{10}(1=s) &= \frac{s_1 (1 - a q_0)(1 - ab q_0)}{D_1 D_2} \ge 0, \\
\mathbb{P}_{11}(\neq(0,0)) - \mathbb{P}_{10}(\neq(0,0)) &= \frac{s_1 q_0 \bigl[(1-a)(1 - ab q_0) + ab s_0 q_1 (1-b)\bigr]}{D_1 D_2} \ge 0.
\end{aligned}$$
Every factor in every numerator and denominator is manifestly nonnegative on $[0,1]^4$ (with $D_1, D_2 > 0$). By relabeling $0 \leftrightarrow 1$ ($a \leftrightarrow b$, $s_0 \leftrightarrow s_1$), $\mathrm{Stab}_V(\mathbf{1}_{\{0,1\}}) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\mathbf{1}_{\{1\}})$ as well; $\mathbf{1}_{\{0\}}, \mathbf{1}_{\{1\}} \succeq_{\mathrm{st}} 0$ are trivial. By Lemma 0, this proves **M** for all active $\eta : \{0,1\} \to \mathbb{N}$.

For **S**, substituting $f_{02} = b f_{11} + (1-b) f_{01}$ into $f_{1s}$ and comparing with $f_{11} - f_{10} = s_1(f_{1s} - f_{10}) + q_1 b (f_{20} - f_{10})$ (since $f_{20} - f_{10} = a(f_{11} - f_{10})$) gives the exact identity
$$s_1 \bigl(\mathbb{P}_{1s}(U) - \mathbb{P}_{10}(U)\bigr) = (1 - ab q_1)\bigl(\mathbb{P}_{11}(U) - \mathbb{P}_{10}(U)\bigr)$$
(verified directly for all 4 upper sets in `verify_proofs.py` [1], including the limit $s_1 = 0$ where the factor $s_1$ cancels identically from the 4 right-hand sides above). Thus $\mathbb{P}_{1s}(U) - \mathbb{P}_{10}(U) \ge 0$ for all $U$ and all $(s_0, s_1, a, b) \in [0,1]^4$ with $ab < 1$. By symmetry, $\mathbf{S}$ holds for $(0,1)+(s,0)$ vs $(0,1)$, and for $|\eta|=1$ with multiplicity $\ge 2$ the extra particle flattens to $(1,1)$ (where $\mathbf{S}$ is vacuous) or $(1,0)$ (already covered; $\eta = (0,0)$ is trivial).

**(b)** From the linear system above, the distributions of $\mathrm{Stab}_V(\mathbf{1}_S)$ are:
- $S = \{0\}$: $\mathbb{P}_{10}(s,s) = 0$, $\mathbb{P}_{10}(0=s) = s_0/D_2$, $\mathbb{P}_{10}(1=s) = a q_0 s_1/D_2$, $\mathbb{P}_{10}(\neq(0,0)) = (s_0 + a q_0 s_1)/D_2$. Each is manifestly non-decreasing in $(a, b)$ (numerators non-decreasing, $D_2 = 1 - ab q_0 q_1$ non-increasing). By symmetry, the same holds for $S = \{1\}$.
- $S = \{0,1\}$: $\mathbb{P}_{11}(s,s) = s_0 s_1 / D_1$ is manifestly non-decreasing in $(a,b)$. For the remaining three upper sets, write
  $$\mathbb{P}_{11}(0=s) = \frac{s_0}{D_2} + \frac{ab s_0 s_1 q_0(1 - b q_1)}{D_1 D_2}, \qquad \mathbb{P}_{11}(\neq(0,0)) = 1 - \frac{q_0 q_1\bigl(1 - 2ab + a^2 b^2 + ab(a + b - 1 - ab)s_0 s_1\bigr)}{D_1 D_2}$$
  (with exact form verified in `verify_proofs.py` [1]), and $\mathbb{P}_{11}(1=s)$ equals $\mathbb{P}_{11}(0=s)$ with $(0,a) \leftrightarrow (1,b)$. Clearing $D_1^2 D_2^2 > 0$ and factoring out nonnegative prefactors yields four polynomials $Q \in \mathbb{Z}[s_0, s_1, a, b]$:
  - $D_1^2 D_2^2\, \frac{\partial}{\partial a}\mathbb{P}_{11}(0=s) = b s_0 (1 - s_0) Q_1(s_0, s_1, a, b)$, multidegree $(2,4,2,3)$;
  - $D_1^2 D_2^2\, \frac{\partial}{\partial b}\mathbb{P}_{11}(0=s) = a s_0 (1 - s_0) Q_2(s_0, s_1, a, b)$, multidegree $(1,3,2,2)$;
  - $D_1^2 D_2^2\, \frac{\partial}{\partial a}\mathbb{P}_{11}(\neq(0,0)) = b(1-s_0)(1-s_1) Q_3(s_0, s_1, a, b)$, multidegree $(3,3,2,3)$;
  - $D_1^2 D_2^2\, \frac{\partial}{\partial b}\mathbb{P}_{11}(\neq(0,0)) = a(1-s_0)(1-s_1) Q_4(s_0, s_1, a, b)$, multidegree $(3,3,3,2)$.

  Any polynomial $Q(x_1,\dots,x_4) = \sum_{i \le d} c_i \prod_{r=1}^4 x_r^{i_r} \in \mathbb{Z}[x_1,\dots,x_4]$ expands via $x^i = x^i(x + (1-x))^{d-i} = \sum_{k=i}^d \binom{d-i}{k-i} x^k(1-x)^{d-k}$ as
  $$Q(x_1,\dots,x_4) = \sum_{k_1=0}^{d_1}\cdots\sum_{k_4=0}^{d_4} \widetilde{b}_k \prod_{r=1}^4 x_r^{k_r}(1-x_r)^{d_r-k_r}, \qquad \widetilde{b}_k = \sum_{i \le k} \Bigl(\prod_{r=1}^4 \binom{d_r - i_r}{k_r - i_r}\Bigr) c_i \in \mathbb{Z}.$$
  Exact integer evaluation in `verify_proofs.py` [1] confirms $\widetilde{b}_k \ge 0$ for **all** entries of $Q_1, Q_2, Q_3, Q_4$ (0 negative out of 180, 72, 192, and 192 coefficients, respectively; minimum $0$ in every case). Thus $Q_1, Q_2, Q_3, Q_4 \ge 0$ everywhere on $[0,1]^4$, proving $\mathbb{P}_{11}(U)$ is non-decreasing in $(a,b)$ for all 4 upper sets (and by symmetry for $\mathbb{P}_{11}(1=s)$).

  Finally, for arbitrary active $\eta : \{0,1\} \to \mathbb{N}$ and $a' \le a$, $b' \le b$: if $\mathrm{supp}(\eta)$ is $\emptyset$ or $\{0,1\}$, flattening gives $\mathbf{1}_{\mathrm{supp}(\eta)}$ identically under both $P$ and $P'$; if $\eta = k\delta_0$ ($k \ge 1$), couple the $k-1$ excess particles using i.i.d. $U_j \sim \mathrm{Unif}[0,1]$ so particle $j$ hits $1$ under $P$ iff $U_j < a$ and under $P'$ iff $U_j < a' \le a$. This produces flattened sets $T' \subseteq T \subseteq \{0,1\}$ pointwise; combining (a) with the monotonicity of $\mathbb{P}_{10}$ and $\mathbb{P}_{11}$ gives $\mathrm{Stab}_V(\eta; P) \succeq_{\mathrm{st}} \mathrm{Stab}_V(\eta; P')$ (and symmetrically for $\eta = k\delta_1$).

**(c)** Immediate from (a) and Theorem 1(a) with $n = 2$. $\square$

---

### 4.4 Theorem 6: Exact Sturm Certification on Symmetric 1D $J_{1,3}$ (and $\pi_4|_{J_{1,3}} \succeq_{\mathrm{st}} \pi_3$)

**Theorem 6 (Computer-assisted, exact rational arithmetic).** *For 1D symmetric ARW on $J_{1,3}$ with any sleep rate $\lambda > 0$ ($s = \frac{\lambda}{1+\lambda} \in (0,1)$):*
*(a) Conjecture **M** holds for all active $\eta : J_{1,3} \to \mathbb{N}$, all $y \in J_{1,3}$, and all 18 nontrivial upper sets $U \subseteq \{0,s\}^3$.*
*(b) Consequently (by Theorem 1(a)), $\pi_4|_{J_{1,3}} \succeq_{\mathrm{st}} \pi_3$ coordinatewise for all $\lambda > 0$.*
*(c) $\pi_3(\sigma(2)=s) > \pi_3(\sigma(1)=s) = \pi_3(\sigma(3)=s)$ for all $\lambda > 0$, and $\pi_3|_{J_{1,2}} \succeq_{\mathrm{st}} \pi_2$ strictly on $(0,1)$.*

*Proof.* By Lemma 0, part (a) reduces to checking the 12 pairs $(\mathbf{1}_S, \mathbf{1}_S + \delta_w)$ ($S \subsetneq J_{1,3}$, $w \in J_{1,3} \setminus S$) across all 18 nontrivial upper sets of $\{0,s\}^3$ ($216$ rational functions of $s$). In `verify_proofs.py` [2], each distribution $\mathrm{Stab}_{J_{1,3}}(\mathbf{1}_S)$ is solved exactly over the rational function field $\mathbb{Q}(s)$ via `sympy.polys.matrices.DomainMatrix.lu_solve`. For each of the 216 differences $\Delta(s) = N(s)/D(s)$ (with $D(1/2) > 0$):
1. Sturm root counting (`sympy.count_roots`) verifies $D(s)$ has 0 roots in $[0,1]$ and $D(0), D(1) > 0$.
2. After dividing out all exact factors of $s$ and $1 - s$ from $N(s)$, Sturm root counting verifies the remaining polynomial $\widetilde{N}(s)$ has 0 roots in $[0,1]$ and $\widetilde{N}(1/2) > 0$.

Thus 186 of the 216 differences are strictly positive on $(0,1)$ and 30 are identically $0$ (namely 24 cases with $\eta = 0$ and $U$ containing no weight-$1$ state $s\delta_u$, plus 6 cases with $|\eta|=1$ and $U = \{(s,s,s)\}$); all 216 are nonnegative on $[0,1]$. In particular,
$$\pi_2(\sigma = (s,s)) = \frac{4s^2}{s^2+3}, \qquad \pi_2(\sigma(1)=s) = \frac{2s(s^2+s+2)}{(s+1)(s^2+3)}, \qquad \pi_3(\sigma = (s,s,s)) = \frac{6s^3}{s^3+2s^2+3},$$
and the same Sturm check certifies $\pi_3(\sigma(2)=s) - \pi_3(\sigma(1)=s) > 0$ and $\pi_3|_{J_{1,2}}(U) - \pi_2(U) > 0$ on $(0,1)$ for all 4 nontrivial upper sets $U \subseteq \{0,s\}^2$. Part (b) follows immediately from (a) and Theorem 1(a). $\square$

---

## 5. Exact Weak-Sleep and Strong-Sleep Asymptotics

**Theorem 7.**
*(a) **(Weak-sleep limit, arbitrary finite digraph.)** Let $G = (V \cup \{z\}, E)$ be a finite digraph with $z$ reachable from all $v \in V$, let $\alpha_v \ge 0$ be fixed, and set $s_v = \varepsilon \alpha_v$ with $\varepsilon \to 0^+$. Let $G_0 := (I - P)^{-1}$ be the unkilled Green's function and $H_0(x,v) := G_0(x,v)/G_0(v,v)$ the hitting probability of $v$ before $z$. For any active $\eta : V \to \mathbb{N}$ and any $v \in V$,*
$$\mathbb{P}\bigl(\mathrm{Stab}_V(\eta)(v) = s\bigr) = \varepsilon \alpha_v\, G_0(v,v)\Bigl(1 - \prod_{x \in V}\bigl(1 - H_0(x,v)\bigr)^{\eta(x)}\Bigr) + O_{G,\eta,\alpha}(\varepsilon^2).$$
*In particular, on $J_{1,n}$ with $\alpha \equiv 1$ and $s = \frac{\lambda}{1+\lambda} \to 0^+$ (fixed $n$),*
$$\pi_n(\sigma(i) = s) = s\,\frac{2i(n+1-i)}{n+1} + O_n(s^2) \qquad (i \in J_{1,n}).$$

*(b) **(Strong-sleep limit, 1D symmetric $J_{1,n}$.)** Fix $n \ge 1$ and let $\varepsilon := 1 - s = \frac{1}{1+\lambda} \to 0^+$. Then for every $x, i \in J_{1,n}$,*
$$\pi_n\bigl(\sigma = s\mathbf{1}_{J_{1,n}\setminus\{x\}}\bigr) = \frac{\varepsilon}{2}\Bigl(\frac{1}{x} + \frac{1}{n+1-x}\Bigr) + O_n(\varepsilon^2), \qquad \pi_n\bigl(\sigma = s\mathbf{1}_{J_{1,n}}\bigr) = 1 - H_n\varepsilon + O_n(\varepsilon^2),$$
*where $H_n = \sum_{k=1}^n \frac{1}{k}$, and $\pi_n(\sigma(i) = 0) = \frac{\varepsilon}{2}(\frac{1}{i} + \frac{1}{n+1-i}) + O_n(\varepsilon^2)$ (strictly concave in $i$ for fixed $n \ge 3$ and sufficiently large $\lambda$, since $i \mapsto \frac{1}{i} + \frac{1}{n+1-i}$ is strictly convex). Consequently, for every fixed $n \ge 1$ and every nonempty $W \subseteq J_{1,n}$, there exists $\lambda_0(n) < \infty$ such that $\pi_{n+1}(\sigma|_W \equiv s) > \pi_n(\sigma|_W \equiv s)$ for all $\lambda > \lambda_0(n)$.*

*Proof.*
**(a)** List the $m = |\eta|$ initial active particles in arbitrary order at starting sites $x_1, \dots, x_m \in V$. Release and stabilize them one at a time using the Abelian property: $\mathrm{Stab}_V(\delta_{x_1}+\cdots+\delta_{x_m})$ is obtained by adding $\delta_{x_1}$ and stabilizing, then adding $\delta_{x_2}$ to the resulting sleeping configuration and stabilizing, and so on through $\delta_{x_m}$ (adding $\delta_{x_j}$ to a site containing a sleeper immediately wakes it, and both particles are stabilized before adding $\delta_{x_{j+1}}$). Generate the dynamics dynamically: at the $r$-th singly-occupied toppling (at site $u_r$), flip a coin $C_r \sim \mathrm{Ber}(\varepsilon \alpha_{u_r})$ (sleeping if $C_r = 1$, else taking a fresh $P$-jump from $u_r$); at multiply-occupied topplings take a fresh $P$-jump directly. Couple each $C_r \le Y_r$ with i.i.d. $Y_r \sim \mathrm{Ber}(\varepsilon \alpha_{\max})$ independent of all jump directions, where $\alpha_{\max} := \max_{u \in V} \alpha_u$. Let $\gamma_1, \dots, \gamma_m$ be the pure $P$-walk trajectories (lengths $T_1, \dots, T_m$ until hitting $z$, independent of $Y$, with total length $T_{\mathrm{tot}} := \sum_{i=1}^m T_i$). Since every $u \in V$ reaches $z$ under $P$, each $T_i$ has exponential tails, so $\mathbb{E}[T_{\mathrm{tot}}^2] < \infty$.

Let $M$ be the total number of singly-occupied `sleep` events ($C_r = 1$), and let $r_1 := \inf\{r \ge 1 : C_r = 1\}$ (so $\{M \ge 1\} = \{r_1 < \infty\}$). Strictly before $r_1$, no sleeper exists on $V$, so every singly-occupied toppling executes a step of $\gamma_1, \dots, \gamma_m$ (at most $T_{\mathrm{tot}}$ in total); thus $r_1 \le T_{\mathrm{tot}} + 1$ on $\{M \ge 1\}$, giving
$$\mathbb{P}(M \ge 1) \le \mathbb{P}\Bigl(\sum_{r=1}^{T_{\mathrm{tot}}+1} Y_r \ge 1\Bigr) \le \varepsilon \alpha_{\max}\,\mathbb{E}[T_{\mathrm{tot}} + 1].$$
Condition on $\{M \ge 1\}$ and the history $\mathcal{F}_{r_1}$ right after the first sleep event at $r_1$. At that instant, at most $m$ particles remain in $V$ (one sleeping particle plus the remaining active and unreleased particles). Continuing the stabilization dynamically, reserve an independent pure $P$-walk trajectory $\widetilde{\gamma}_1, \dots, \widetilde{\gamma}_{m'}$ ($m' \le m$, lengths $\widetilde{T}_1, \dots, \widetilde{T}_{m'}$ until hitting $z$, total $\widetilde{T}_{\mathrm{tot}} := \sum_{j=1}^{m'} \widetilde{T}_j$) for each particle remaining in $V$ (including the sleeper, in case it is woken), and couple subsequent singly-occupied sleep coins $\widetilde{C}_s \le \widetilde{Y}_s$ with i.i.d. $\widetilde{Y}_s \sim \mathrm{Ber}(\varepsilon \alpha_{\max})$ independent of $\widetilde{\gamma}$ and $\mathcal{F}_{r_1}$. Before any *second* sleep event occurs, the first sleeper may be woken at most once (consuming no extra sleep coin) and thereafter no sleeper exists on $V$, so every subsequent singly-occupied toppling either consumes one step of $\widetilde{\gamma}_1, \dots, \widetilde{\gamma}_{m'}$ (at most $\widetilde{T}_{\mathrm{tot}}$ in total) or is the second sleep event. Hence on $\{M \ge 2\}$, the second sleep occurs at some index $s \le \widetilde{T}_{\mathrm{tot}} + 1$, giving
$$\mathbb{P}(M \ge 2 \mid M \ge 1, \mathcal{F}_{r_1}) \le \mathbb{P}\Bigl(\sum_{s=1}^{\widetilde{T}_{\mathrm{tot}}+1} \widetilde{Y}_s \ge 1 \,\Big|\, \mathcal{F}_{r_1}\Bigr) \le \varepsilon \alpha_{\max}\bigl(m \max_{u \in V} \mathbb{E}_u[T_z] + 1\bigr),$$
where $T_z$ is the hitting time of $z$ for a single $P$-walk. Multiplying by $\mathbb{P}(M \ge 1)$ yields
$$\mathbb{P}(M \ge 2) \le (\varepsilon \alpha_{\max})^2\,\mathbb{E}[T_{\mathrm{tot}} + 1]\bigl(m \max_{u \in V} \mathbb{E}_u[T_z] + 1\bigr) = O_{G,\eta,\alpha}(\varepsilon^2).$$
On $\{M = 0\}$, $\sigma = 0$. For $1 \le i \le m$ and $t \ge 0$, let $R_{i,t} := \sum_{j<i} T_j + t + 1$ and $L_{i,t} := R_{i,t} + \sum_{j>i} T_j \le T_{\mathrm{tot}} + 1$, and let $A_{i,t}$ be the event that $t < T_i$, $\gamma_i(t) = v$, no particle in $\{i+1,\dots,m\}$ visits $v$ (i.e., $v \notin \{\gamma_j(r) : j > i,\, 0 \le r < T_j\}$; note this excludes $x_j = v$), coin $C_{R_{i,t}} = 1$, and all other coins $C_r$ ($1 \le r \le L_{i,t}$, $r \neq R_{i,t}$) equal $0$. On $A_{i,t}$, particles $1,\dots,i-1$ exit along $\gamma_1,\dots,\gamma_{i-1}$ with no sleepers, particle $i$ reaches $v$ alone at step $t$ and sleeps, and each subsequent particle $j > i$ exits along $\gamma_j$ without hitting $v$ or sleeping—so $M = 1$ and $\sigma(v) = s$ (and the total number of singly-occupied topplings is exactly $L_{i,t}$). Conversely, on $\{M = 1\}$, if the unique sleep occurs at some $u \neq v$ then $\sigma(v) = 0$; if it occurs at $v$ during stage $i$ at step $t$ and some $j > i$ hits $v$, it wakes $v$ and both exit with no further sleeps, giving $\sigma(v) = 0$. Thus $\{M = 1, \sigma(v) = s\} = \bigsqcup_{i,t} A_{i,t}$ is a disjoint union. Conditioning on $(\gamma_1,\dots,\gamma_m)$ and using $1 - \varepsilon \alpha_{\max} T_{\mathrm{tot}} \le \prod_{r \le L_{i,t},\, r \neq R_{i,t}} (1 - \varepsilon \alpha_{u_r}) \le 1$, we get
$$\sum_{i=1}^m \sum_{t=0}^\infty \mathbb{P}(A_{i,t}) = \varepsilon \alpha_v \sum_{i=1}^m G_0(x_i, v) \prod_{j=i+1}^m \bigl(1 - H_0(x_j, v)\bigr) + O(\varepsilon^2 \alpha_v \alpha_{\max} \mathbb{E}[T_{\mathrm{tot}}^2]),$$
since $\sum_{i=1}^m \sum_{t=0}^{T_i-1} \mathbf{1}\{\gamma_i(t)=v\} \le T_{\mathrm{tot}}$. Adding $\mathbb{P}(M \ge 2) = O_{G,\eta,\alpha}(\varepsilon^2)$ and substituting $G_0(x_i, v) = H_0(x_i, v) G_0(v, v)$ telescopes the sum to $G_0(v,v)\bigl[1 - \prod_{j=1}^m (1 - H_0(x_j,v))\bigr] = G_0(v,v)\bigl[1 - \prod_{x\in V} (1 - H_0(x,v))^{\eta(x)}\bigr]$. For $\pi_n$ on $J_{1,n}$ ($\eta = \mathbf{1}_{J_{1,n}}$, $\alpha \equiv 1$), $H_0(i,i) = 1$ and the standard 1D killed SRW Green's function is $G_0(i,i) = \frac{2i(n+1-i)}{n+1}$. *(Note that the leading $O(\varepsilon)$ term is strictly non-decreasing in $\eta$ and in $P(u,w)$, consistent with **M** and **E**.)*

**(b)** Sample $\pi_n$ as $\mathrm{Stab}_{J_{1,n}}(\mathbf{1}_{J_{1,n}})$ and let $K := \#\{x \in J_{1,n} : \tau_{x,1} \text{ is a jump}\}$. Then $\mathbb{P}(K=0) = (1-\varepsilon)^n$, $\mathbb{P}(K=1, \text{jumper}=x) = \varepsilon(1-\varepsilon)^{n-1} = \varepsilon + O_n(\varepsilon^2)$, and $\mathbb{P}(K \ge 2) \le \binom{n}{2}\varepsilon^2$. On $\{K=0\}$, $\sigma = s\mathbf{1}_{J_{1,n}}$. On $\{K=1, \text{jumper}=x\}$, every $y \neq x$ sleeps on $\tau_{y,1}$, while $x$ jumps to $W_0 \sim \mathrm{Unif}\{x-1, x+1\}$. If $W_0 \in \{0, n+1\}$, stabilization ends immediately at $s\mathbf{1}_{J_{1,n}\setminus\{x\}}$. Otherwise $W_0$ wakes the sleeper there, producing $2$ active particles at $W_0$ with $x$ empty and all other sites sleeping. Repeatedly topple the unique site $W_t$ carrying $2$ active particles until a jump fires (moving $W_t \to W_{t+1} \sim \mathrm{Unif}\{W_t \pm 1\}$; sleep instructions are ignored while occupancy is $2$), and immediately topple the single particle left at $W_t$: with probability $1 - \varepsilon$ it sleeps right back at $W_t$; with probability $\varepsilon$ it jumps (call this bad event $B$). Stop at $T := \inf\{t \ge 0 : W_t \in \{0, x, n+1\}\}$; if $W_T = x$, topple the single particle at $x$ once more (sleeping w.p. $1-\varepsilon$, else declare $B$). By gambler's ruin, $\mathbb{E}[T] = \frac{1}{2}(x-1) + \frac{1}{2}(n-x) = \frac{n-1}{2}$, so
$$\mathbb{P}(B \mid K=1, \text{jumper}=x) \le \varepsilon\,\mathbb{E}[T + 1] = \frac{n+1}{2}\varepsilon.$$
On $B^c$, the final configuration is $s\mathbf{1}_{J_{1,n}\setminus\{x\}}$ if $W_T \in \{0, n+1\}$ (which by gambler's ruin has probability $\frac{1}{2}\cdot\frac{1}{x} + \frac{1}{2}\cdot\frac{1}{n+1-x}$) and $s\mathbf{1}_{J_{1,n}}$ if $W_T = x$. Multiplying by $\mathbb{P}(K=1, \text{jumper}=x) = \varepsilon + O_n(\varepsilon^2)$ and adding $\mathbb{P}(K \ge 2) = O_n(\varepsilon^2)$ gives all three asymptotic formulas (noting $\sum_{x=1}^n \frac{1}{2}(\frac{1}{x} + \frac{1}{n+1-x}) = H_n$). For any nonempty $W \subseteq J_{1,n}$,
$$\pi_{n+1}(\sigma|_W \equiv s) - \pi_n(\sigma|_W \equiv s) = \frac{\varepsilon}{2}\sum_{x \in W}\Bigl(\frac{1}{n+1-x} - \frac{1}{n+2-x}\Bigr) + O_n(\varepsilon^2) > 0$$
for all sufficiently small $\varepsilon > 0$, i.e., all $\lambda > \lambda_0(n)$. $\square$

---

## 6. Exact Small-$n$ Table and Numerical Checks

Reproduced by `submission/PC-013977/verify_proofs.py` [4] (exact sparse linear solves for $\pi_n = \mathrm{Stab}_{J_{1,n}}(\mathbf{1}_{J_{1,n}})$):

| $\lambda$ | $n$ | $\mathbb{P}_{\pi_n}(\sigma(i) = s)$ for $i = 1, \dots, n$ |
|---|---|---|
| $0.1$ | $1$ | $[0.090909]$ |
| $0.1$ | $2$ | $[0.116300,\; 0.116300]$ |
| $0.1$ | $3$ | $[0.126556,\; 0.161587,\; 0.126556]$ |
| $0.1$ | $4$ | $[0.131565,\; 0.182416,\; 0.182416,\; 0.131565]$ |
| $0.1$ | $5$ | $[0.134370,\; 0.193351,\; 0.209859,\; 0.193351,\; 0.134370]$ |
| $0.1$ | $6$ | $[0.136105,\; 0.199774,\; 0.224914,\; 0.224914,\; 0.199774,\; 0.136105]$ |
| $1.0$ | $1$ | $[0.500000]$ |
| $1.0$ | $2$ | $[0.564103,\; 0.564103]$ |
| $1.0$ | $3$ | $[0.585366,\; 0.650547,\; 0.585366]$ |
| $1.0$ | $4$ | $[0.595323,\; 0.681685,\; 0.681685,\; 0.595323]$ |
| $1.0$ | $5$ | $[0.600877,\; 0.696998,\; 0.718053,\; 0.696998,\; 0.600877]$ |
| $1.0$ | $6$ | $[0.604326,\; 0.705820,\; 0.736535,\; 0.736535,\; 0.705820,\; 0.604326]$ |
| $10.0$ | $1$ | $[0.909091]$ |
| $10.0$ | $2$ | $[0.929754,\; 0.929754]$ |
| $10.0$ | $3$ | $[0.936723,\; 0.951687,\; 0.936723]$ |
| $10.0$ | $4$ | $[0.940200,\; 0.959157,\; 0.959157,\; 0.940200]$ |
| $10.0$ | $5$ | $[0.942276,\; 0.962905,\; 0.966843,\; 0.962905,\; 0.942276]$ |
| $10.0$ | $6$ | $[0.943652,\; 0.965151,\; 0.970713,\; 0.970713,\; 0.965151,\; 0.943652]$ |

Notice that across all three values of $\lambda$, $n \mapsto \mathbb{P}_{\pi_n}(\sigma(i)=s)$ is strictly increasing for every fixed $i$, and $i \mapsto \mathbb{P}_{\pi_n}(\sigma(i)=s)$ is strictly concave for $n = 3, 4, 5, 6$. (Theorem 7 confirms strict concavity at fixed $n$ for both $\lambda \to 0^+$ and $\lambda \to \infty$; note that uniform concavity of $i \mapsto \pi_{[-L,L]}(\sigma(i)=s)$ for all $L$ and fixed $\lambda$ would also immediately prove the entry point $\pi_{[-L,L]}(\sigma(0)=s) \to \rho_{\mathrm{FE}}(\lambda)$ via [JJM26, Theorem 1.1]!)

At $\varepsilon = 10^{-4}$ for $n = 2, 3, 4, 5$, `verify_proofs.py` [4] confirms $\pi_n(\sigma(i)=s)/s$ matches $G_0(i,i) = \frac{2i(n+1-i)}{n+1}$ to $< 5 \times 10^{-3}$, and $(1 - \pi_n(\sigma(i)=s))/\varepsilon$ matches $\frac{1}{2}(\frac{1}{i} + \frac{1}{n+1-i})$ to $< 5 \times 10^{-3}$.

---

## 7. Verified Obstructions and Empirical Evidence for Conjectures M / S / E / $\mathbf{E}_y$ / V1

### 7.1 Verified Counterexamples Ruling Out Naive Proof Strategies

Every counterexample below is reproduced exactly by `submission/PC-013977/verify_proofs.py` [1, 5] (except items flagged as from exploratory `.tmp/` checks):

1. **Deterministic jump stacks $J$ with i.i.d. sleep bits $B$:** On $n=2$ with $J_0 = [1,1,1,1,-1,-1]$, $J_1 = [0,0,0,0,2,2]$, $s = 0.1$: $\mathbb{P}(\mathrm{Stab}(1,1)(0)=s) = 0.135464 < 0.342801 = \mathbb{P}(\mathrm{Stab}(1,0)(0)=s)$. (Thus **M** cannot be proved pathwise conditionally on $J$.)
2. **Deterministic sleep bits $B$ with i.i.d. symmetric jumps $J$:** On $n=2$ with $B_0 = [1,0,0,\dots]$, $B_1 = [0,0,0,\dots]$: $\mathbb{P}(\mathrm{Stab}(1,1)(0)=s) = 1/2 < 1 = \mathbb{P}(\mathrm{Stab}(1,0)(0)=s)$. (Thus **M** cannot be proved pathwise conditionally on $B$.)
3. **Non-decreasing step-dependent sleep probabilities $s_{v,j}$:** On $n=2$ with $P(0,1)=P(1,0)=0.9$, $s_{0,j} \equiv 0.9$, and $s_{1,1} = 0$, $s_{1,j} = 0.9$ ($j \ge 2$) (found independently by `@lrfpp-thresh`): $\mathbb{P}(\mathrm{Stab}(2,0)(0)=s) = 0.965826 < 0.973495 = \mathbb{P}(\mathrm{Stab}(1,0)(0)=s)$. (Thus **M** cannot follow from odometer monotonicity plus non-decreasing $s_{v,j}$; it requires exact constancy of $s_v$.)
4. **Mixed initial configurations $\eta + \delta_y$:** On $n=2$ with $P(0,1)=P(1,0)=1/2$, $s_0=s_1=1/2$: $\mathbb{P}(\mathrm{Stab}(1,s)(1)=s) = 0.887179 < 1 = \mathbb{P}(\mathrm{Stab}(0,s)(1)=s)$.
5. **Adding a second sleeper (**SS**):** On $n=3$ with $P(0,2)=P(1,0)=0.9$, $P(2,1)=0.01$, $s=(0, 0.01, 0.99)$: $\mathbb{P}(\mathrm{Stab}(\mathbf{1}_1 + s\delta_2 + s\delta_0)(2)=s) = 0.991249 < 0.992045 = \mathbb{P}(\mathrm{Stab}(\mathbf{1}_1 + s\delta_2)(2)=s)$. (Thus **S** cannot be applied inductively to mixed states.)
6. **$\mathbf{E}_y$ restricted to exact flux $K = 1$:** On $n=3$ with $P = \bigl(\begin{smallmatrix}0&0&0.92\\0.432&0&0.516\\0&0.59&0\end{smallmatrix}\bigr)$, $s = (0.5, 0.01, 0.99)$, $\eta = (1,1,0)$, $y = 2$, $U = \{|\sigma| \ge 2\}$ (found independently by `@lrfpp-thresh`): conditioned on exactly $K=1$ particle entering site $2$ when stabilizing $\eta$ on $\{0,1\}$, $\mathbb{P}(\mathrm{Stab}(\eta+\delta_2) \in U \mid K=1) = 0.763086 < 0.853225 = \mathbb{P}(\mathrm{Stab}(\eta) \in U \mid K=1)$ ($\mathrm{diff} = -0.090140$). (Thus any proof of $\mathbf{E}_y$ must average over all $K \ge 1$.)
7. **Inequality $F(\eta + \delta_y) \ge F(\eta + s\delta_y)$:** On $n=2$ symmetric with $s=1/2$, $\eta=(1,0)$, $y=1$, $U=\{1=s\}$: $\mathbb{P}(\mathrm{Stab}(1,1)(1)=s) = 0.564103 < 0.887179 = \mathbb{P}(\mathrm{Stab}(1,s)(1)=s)$.
8. **Monotonicity in $s_v$:** On $n=2$ with $P(0,1)=P(1,0)=0.9$, $s_0=0.5$: $\mathbb{P}_{\pi_2}(0=s)$ drops from $0.824027$ at $s_1 = 0.05$ to $0.805897$ at $s_1 = 0.15$.
9. **Holley / FKG property for $\pi_2$:** On symmetric $J_{1,2}$ at $s = 1/2$: $\pi_2(s,s) = 4/13 \approx 0.307692 < (22/39)^2 \approx 0.318212 = \pi_2(0=s)^2$. (Consistent with negative correlations between sleepers.)
10. **Other exploratory failures (tested in `.tmp/` only, not in `verify_proofs.py`):** Non-abelian variants ($p_2 \neq p_1$ or capacity-$2$ with $s_1 \neq s_2$); Strong Rayleigh / real-stability of $\pi_V$ on general digraphs; finite-time CTMC monotonicity of occupancy $\mathbb{P}(\eta_t(i) \neq 0)$ and expected particle count $\mathbb{E}[|\eta_t(i)|]$; **V1** on mixed $\eta$ and with unkilled hitting kernel $\widetilde{H}^{\mathrm{raw}}_A$.

### 7.2 Empirical Status of Conjectures M / S / E / M+S / $\mathbf{E}_y$ / V1

Across all exploratory exact linear-system tests in this session (together with independent verification by `@lrfpp-thresh`), **zero failures** were observed for:
- **Conjecture M** (including $n=2,3,4$ random/extreme sparse digraphs, $n=5$ subset moments, capacity-$2$ ARW with constant $s_v$, and 1D symmetric $\pi_{n+1}|_{J_{1,n}} \succeq_{\mathrm{st}} \pi_n$ for $n \le 6$ across $\lambda \in \{0.1, 0.3, 1, 3, 10\}$);
- **Conjecture E** (including $n=3,4$ random/extreme digraphs, single-instruction edge diversion at $j=1,2$ and $j \ge k$, self-loops on $n=2,3$, and capacity-$2$ on $n=2$);
- **Conjecture M+S** ($n=3$, 6,444 checks; $n=4$ $\mathbf{1}_S + s\mathbf{1}_A \succeq_{\mathrm{st}} \mathbf{1}_S$, 1,485 checks);
- **Conjecture S** ($n=3,4$, $>12,000$ checks incl. targeted extreme cycles; capacity-$2$ $n=2$, 3,150 checks);
- **Conjecture $\mathbf{E}_y$** ($n=3,4$, $>5,500$ checks incl. `@lrfpp-thresh` independent tests);
- **Conjecture V1** ($n=3,4,5$, $>32,000$ checks; capacity-$2$ $n=2$, 1,280 checks).

Any proof of **M** (even solely for 1D symmetric $J_{1,n}$ with $y=n$), **S**, **E**, **M+S**, **$\mathbf{E}_y$**, or **V1**—or a proof of uniform concavity of $i \mapsto \mathbb{P}_{\pi_{[-L,L]}}(\sigma(i)=s)$—would resolve PC-013977. Notably, the obstructions in Section 7.1 show that any proof of **M** must simultaneously exploit (i) the Abelian property, (ii) exact constancy (memorylessness) of $s_v$, (iii) randomness of both jump directions and sleep coins, and (iv) purely active initial state (no sleepers).

---

## 8. Reproducibility

Run (single CPU core, ~2 min due to exact multivariate Bernstein + `DomainMatrix` Sturm checks):
```bash
TMPDIR=.tmp/PC-013977 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013977/verify_proofs.py
```

---

## References

- **[For25]** N. Forien, *A new proof of superadditivity and of the density conjecture for Activated Random Walks on the line*, arXiv:2502.02579v2 (2025).
- **[HJJ24]** C. Hoffman, T. Johnson, and M. Junge, *The density conjecture for activated random walk*, arXiv:2406.01731 (2024).
- **[HJJ24b]** C. Hoffman, T. Johnson, and M. Junge, *The hockey-stick conjecture for activated random walk*, arXiv:2411.02541 (2024).
- **[HJJM25]** C. Hoffman, T. Johnson, M. Junge, and J. Meisel, *Cutoff for activated random walk*, arXiv:2501.17938 (2025).
- **[HJJM26]** C. Hoffman, T. Johnson, M. Junge, and J. Meisel, *Activated random walk exhibits self-organized criticality*, arXiv:2605.00207 (2026).
- **[HRS26]** C. Hoffman, J. Richey, and H. Son, *Local density of activated random walk on $\mathbb{Z}$*, arXiv:2601.07816 (2026).
- **[JJM26]** T. Johnson, M. Junge, and J. Meisel, *Stationary activated random walk: regularity, heavy tails, and remixing*, arXiv:2609.31843v1 (2026).
- **[LL24]** L. Levine and F. Liang, *Exact sampling and fast mixing of activated random walk*, Electron. J. Probab. 29 (2024), Paper No. 1; arXiv:2110.14008v3.
- **[LS24]** L. Levine and V. Silvestri, *Universality conjectures for activated random walk*, Probab. Surv. 21 (2024), 1–27; arXiv:2306.01698v2.

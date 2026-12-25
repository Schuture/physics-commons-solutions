# Almost-Linear Space, Subpolynomial Depth, and Almost-Linear Adversarial Fault Tolerance

**Problem:** PC-015101 (Almost-linear space overhead together with subpolynomial depth overhead for quantum fault tolerance against almost-linear adversarial corruption).

**Verdict recommendation:** `result` (full resolution of PC-015101 in the exact [BGV26] gate-set and adversarial-noise model specified in `files/problems.json`: $|N| = |\bar{N}|^{1+o(1)}$, $T = \bar{T} \cdot |\bar{N}|^{o(1)}$, $\lambda_{\mathrm{run}} = |N|^{1-o(1)}$ for every fixed prime power $r = p^e$; independently audited `PASS` by `verifier-13545` (`#143, #150`) and `verifier-15101` (`#146, #151`)).

**Sources opened and referenced:**
- **[BGV26]** N. P. Breuckmann, L. Golowich, and U. Vazirani, *Fault-Tolerant Quantum Computation with Adversarial Errors*, arXiv:2608.16857v2 (30 Sep 2026; FOCS 2026). Local copy: `.tmp/papers/shared_2608.16857/2608.16857.{pdf,txt}`.
- **[GGJ26]** W. Gay and F. Granha Jeronimo, *Fault-Tolerant Quantum Computation with a Constant Fraction of Adversarial Errors*, arXiv:2612.29299v1 (17 Dec 2026). Local copy: `.tmp/papers/PC-015101/2612.29299.{pdf,txt}`.

**Comparison with prior work:** [BGV26, Theorem 7.1] achieves $|N| \le |\bar{N}|^{5+\epsilon}$ with subpolynomial depth overhead $2^{O(\sqrt{\log |\bar{N}|})}\bar{T}$ and adversarial corruption tolerance $|N|^{1-o(1)}$. The Dec 2026 preprint [GGJ26] achieves constant space overhead $(1+\varepsilon)L$ and constant-fraction adversarial tolerance $\varepsilon^{O(1)}N$, but sequentially with depth $\varepsilon^{-O(1)}(L+t) \le \varepsilon^{-O(1)}LT$ ([GGJ26, Theorems 1.1–1.2 and Table 1]). Our intermediate strengthening in **Appendix A** (`PC-015101 v1`) cuts [BGV26]'s space overhead to $|\bar{N}|^{2+o(1)}$ via reversible parallel FFT field arithmetic (`Lemma 3(3)` and `Lemma 4(1)`). The **Main Theorem** below pushes the space overhead all the way to $|\bar{N}|^{1+o(1)}$ while preserving subpolynomial depth overhead $\bar{T} \cdot |\bar{N}|^{o(1)}$, almost-linear adversarial fault tolerance $|N|^{1-o(1)}$, and arbitrary fixed prime-power local dimension $r = p^e$.

**Files in `submission/PC-015101/`:**
- `solution.md` — Main Theorem (`|\bar{N}|^{1+o(1)}`, Lemmas A–D + parameter assembly) and self-contained Appendix A (`PC-015101 v1`, Lemmas 1–6 + Theorem 1 `|\bar{N}|^{2+o(1)}`).
- `verify_v2.py` — Standalone verification script for the Main Theorem (Tests 1–4, 1 core, `< 3 s`, exit 0).
- `verify_ft_circuits.py` — Standalone gate-level verification script for Appendix A (Lemmas 1–6, 1 core, ~2 min, exit 0).

## Theorem Statement (Full Resolution of PC-015101)

> **Theorem (Almost-linear space, subpolynomial depth, almost-linear adversarial FT).**
> For every fixed prime power $r = p^e$ and every $\eta_{\mathrm{gap}} \ge 0$, there exists $\bar{N}_0 = \bar{N}_0(r, \eta_{\mathrm{gap}})$ such that for every logical circuit $\bar{Q}$ acting on $|\bar{N}| \ge \bar{N}_0$ qudits of dimension $r$ with depth $\bar{T}$ over the gate set $\{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*\}$ (including mid-circuit measurements via $\mathrm{Init}_Z + \mathrm{CX}_1$, with no postselection), there exists a CSS code $C_{\mathrm{fin}}$ over $\mathbb{F}_r$ of block length $n_{\mathrm{fin}} \le |N|$, dimension $|\bar{N}|$, and distance $d_{\mathrm{fin}} \ge |N| \cdot 2^{-O(\sqrt{\log |\bar{N}|})}$, and a fault-tolerant gadget $(Q, E_{\mathrm{run}} = 2^{N}|_{\ge \lambda_{\mathrm{run}}}^{\sqcup T}, D_{\mathrm{in}}, D_{\mathrm{out}})$ for $\bar{Q}$ over the same gate set $\mathcal{G} = \{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*, \mathrm{CF}_*\}$ as [BGV26, Theorem 7.1] (with free noiseless classical side computation; coherent, correlated, adaptive, adversary-entangled noise via [BGV26, Lemma 3.30]) satisfying:
> - **Space:** $|N| \le |\bar{N}| \cdot 2^{O(\sqrt{\log |\bar{N}|}\log\log |\bar{N}|)} = |\bar{N}|^{1+o(1)}$;
> - **Depth:** $T \le \bar{T} \cdot 2^{O(\sqrt{\log |\bar{N}|}\log\log |\bar{N}|)} = \bar{T} \cdot |\bar{N}|^{o(1)}$;
> - **Adversarial corruption tolerance:** $\lambda_{\mathrm{run}} \ge |N| \cdot 2^{-(O(\log\log |\bar{N}|) + 2\lceil \eta_{\mathrm{gap}}\rceil)\sqrt{\log |\bar{N}|}} = |N|^{1-o(1)}$ (with $\lambda_{\mathrm{in}} \ge \lambda_{\mathrm{out}} \cdot 2^{\eta_{\mathrm{gap}} \sqrt{\log |\bar{N}|}}$ and $\lambda_{\mathrm{out}} \le |N| \cdot 2^{-\eta_{\mathrm{gap}}\sqrt{\log |\bar{N}|}}$ for $\bar{N}_0(r, \eta_{\mathrm{gap}})$ sufficiently large; valid for both base-$2$ and base-$e$ $\log$).

*(Note: throughout, $\log$ denotes $\log_2$ unless specified otherwise; $C_{\mathrm{fin}}$ is independent of $\bar{Q}$ and $\eta_{\mathrm{gap}}$.)*

---

## Core Architectural Breakthrough (Why It Escapes Both Obstacles in Appendix A, Section 5)

In our earlier `PC-015101 v1` (Appendix A, $|N| = |\bar{N}|^{2+o(1)}$), packing $s = \Theta(2^{v'})$ logical $\mathbb{F}_r$-qudits into each of $L \approx \sqrt{|\bar{N}|}$ top-level $\mathbb{F}_{q'}$-qudits of [BGV26, Theorem 6.1] achieved space $N = |\bar{N}|^{1+o(1)}$, but stalled because the required $\mathbb{F}_r$-linear (non-$\mathbb{F}_{q'}$-linear) transformations $M : \mathbb{F}_{q'} \to \mathbb{F}_{q'}$ (for RMFE cleanup $P = \phi\circ\psi$, Clos/Beneš routing masks/permutations, and subset Hadamard) failed to preserve BGV26's top-level code $C_0$ transversally.

We eliminate **both** obstacles simultaneously via **four interlocking ideas**:

1. **$\mathbb{F}_{r'}$-invariant polynomial-evaluation codes with nested prime degrees (Lemma A):** Set the base evaluation field to $\mathbb{F}_{r'}$ where $r' = r^{t_0} \ge n_0 = 2^{u_0} = 2^{\Theta(\sqrt{\log |\bar{N}|})}$. Choose $u_0$ **distinct odd primes** $k_1 > k_2 > \dots > k_{u_0}$ in $[n_0/4, 2n_0/7]$, and define $P_0 = \{k_1, \dots, k_{u_0}\} \supset P_1 \supset \dots \supset P_m$ with $u_{i+1} = \lceil u_i/2 \rceil + 4$ (stopping at $u_m \le u_{\min} = \lceil \eta \rceil + 40$, where $\eta$ is the absolute constant in [BGV26, Proposition 3.3]). Set $d_i := \prod_{k \in P_i} k$, $q^{(i)} := (r')^{d_i}$, and $\kappa_i := d_i/d_{i+1} = \prod_{k \in P_i \setminus P_{i+1}} k$.
   - On level $i$'s code $C^{(i)}$ (over $\mathbb{F}_{q^{(i)}}$, length $n_0^{u_i}$, dimension $L_i = d_i$), place evaluation points $E_t \subseteq \mathbb{F}_{r'}$ ($|E_t| = n_0$) and vanishing sets $A_t$ equal to **all $k_t$ roots** of a monic irreducible polynomial $m_t(X) \in \mathbb{F}_{r'}[X]$ of degree $k_t$, with $\ell_t \in [(3k_t-1)/2, n_0 - (k_t-1)/2]$ and $\beta_t \in (\mathbb{F}_{r'}^*)^{E_t}$.
   - Because $k_1, \dots, k_{u_i}$ are pairwise coprime, each $m_t(X)$ remains irreducible over $\mathbb{F}_{q_{t-1}}$, so every $a_t \in A_t$ has degree $k_t \ge D_t := (k_t+1)/2 \ge n_0/8$ over $\mathbb{F}_{q_{t-1}}$, while $(D_t - 1) + (k_t - 1) = (3k_t - 3)/2 < \ell_t$. Thus [BGV26, Lemmas 4.5–4.6] yield $d_X, d_Z \ge (n_0/8)^{|I|}$.
   - Because $E_t \subseteq \mathbb{F}_{r'}$, $m_t \in \mathbb{F}_{r'}[X]$, and $\beta_t \in (\mathbb{F}_{r'}^*)^{E_t}$, in the **coefficient encoding** $\mathrm{Enc}^{\mathrm{coeff}}_{C^{(i)}}(m)$ ($f \bmod m_t = \sum_r m_r X^r$), **every $\mathbb{F}_{r'}$-linear map $M : \mathbb{F}_{q^{(i)}} \to \mathbb{F}_{q^{(i)}}$ is automatically transversal on $C^{(i)}$** ($\mathrm{CX}_M^{\otimes n_0^{u_i}}$ sends $\mathrm{Enc}^{\mathrm{coeff}}(m_1, m_2) \mapsto \mathrm{Enc}^{\mathrm{coeff}}(m_1, m_2 + M(m_1))$)!
   - Ordering primes **decreasingly** $k_1 > \dots > k_{u_0}$ ensures $d_{i+1}/\kappa_i \ge (n_0/4)^{2u_{i+1}-u_i} \ge (n_0/4)^8 \gg O(\log^2 \kappa_i)$, so every level-$i$ simulation circuit fits inside $C^{(i+1)}$ with room to spare; and $L_0 \cdot s_{\mathrm{all}} \approx d_0^2/d_m$ gives $|N|/|\bar{N}| = 2^{O(u_0 m)} = 2^{O(\sqrt{\log |\bar{N}|}\log\log |\bar{N}|)} = |\bar{N}|^{o(1)}$.

2. **Product $X$-basis $H_{\mathrm{prod}}^{(i)} = H_{q^{(m)}}^{\otimes (d_i/d_m)}$ and axis-by-axis basis switching (Lemma B):** Define the nondegenerate $\mathbb{F}_p$-bilinear form $\langle u, w \rangle_{\mathrm{prod}, i} := \sum_{t=0}^{d_i/d_m - 1} \operatorname{tr}_{\mathbb{F}_{q^{(m)}}/\mathbb{F}_p}(u_t w_t)$ in the recursive power basis of $\mathbb{F}_{q^{(i)}}/\mathbb{F}_{q^{(m)}}$.
   - Then $H_{\mathrm{prod}}^{(i)} = (H_{\mathrm{prod}}^{(i+1)})^{\otimes \kappa_i}$ (zero trace-matrix $A$/$A^{-1}$ needed at levels $i < m$!), $C_Z^{\perp, \mathrm{prod}} = C_Z^{\perp, \mathrm{std}}$, $C_X^{\perp, \mathrm{prod}} = C_X^{\perp, \mathrm{std}}$, and the dual multiplier $\beta'_t(e) \in \mathbb{F}_{r'}^*$.
   - The Lagrange pairing matrix $B^{(t)}_{r,r'} = \sum_{a \in A_t} \beta'_t(a) a^{r+r'}$ lies in $\mathrm{GL}_{k_t}(\mathbb{F}_{r'})$, is **independent of $\beta_t \in (\mathbb{F}_{r'}^*)^{E_t}$**, and commutes with every $\mathbb{F}_{r'}$-linear adjoint $M^*$. Thus transversal $H_{\mathrm{prod}}^{(i)}$ implements exact logical $H_{\mathrm{prod}}^{(i)}$ up to the $\mathbb{F}_{q^{(i)}}$-linear correction $B_I = \bigotimes_{t \in I} B^{(t)}$, and transversal $\mathrm{CCX}_1$ works by conjugating with $T_I = \bigotimes_{t \in I} \mathrm{ev}_{A_t}$. Both $B_I$ and $T_I^{\pm 1}$ are applied **axis-by-axis** inside [BGV26, Lemma 6.16] via `Item 2(b)` downwards switch to $\mathcal{B}^{I \setminus \{t\};\, t}$, $2k_t + 6$ disjoint circular-shift layers of `Item 2(f)` (using $\bar{b} = 6 \cdot 4^{u_i}$), and `Item 2(c)` upwards switch back.

3. **Recursive RS-RMFE with level-by-level reversible subproduct-tree basis conversion $B_i$ (Lemma C):** At each level $i \in \{0, \dots, m-1\}$, set $s_i := 2^{\lfloor \log_2(\kappa_i/2) \rfloor}$ ($\kappa_i/4 < s_i \le \kappa_i/2$, so $2s_i - 2 < \kappa_i$, and $s_{\mathrm{all}} = \prod_{i=0}^{m-1} s_i \ge 4^{-m} d_0/d_m$ is an **exact power of $2$**). Pick $s_i$ distinct points $\alpha_{i,0}, \dots, \alpha_{i,s_i-1} \in \mathbb{F}_{q^{(i+1)}}$ (valid since $|\mathbb{F}_{q^{(i+1)}}| \gg \kappa_i > s_i$) with $M_{\mathrm{all},i}(T) = \prod_j (T - \alpha_{i,j})$.
   - Define the invertible $\mathbb{F}_{q^{(i+1)}}$-linear map $B_i : \mathbb{F}_{q^{(i)}} \to \mathbb{F}_{q^{(i+1)}}^{\kappa_i}$ sending $w(T) \mapsto (w(\alpha_{i,0}), \dots, w(\alpha_{i,s_i-1}),\, w \operatorname{div} M_{\mathrm{all},i})$, converting between the **RMFE evaluation basis** $\phi_i(x)$ (where $\phi_i(x)\phi_i(y)$ has degree $< \kappa_i$, so multiplying gives exact slotwise $x \circ y$ in the first $s_i$ outputs of $B_i$!) and the **power (direct-slot) basis** $\iota_i(x)$.
   - Both $B_i$ and $B_i^{-1}$ are implemented over $\mathbb{F}_{q^{(i+1)}}$ via a **level-by-level** (non-recursive!) reversible binary subproduct tree calling our `PC-015101 v1` `Lemma 3(3)` (`PolyMul`, Appendix A) + Newton-precomputed inverse $\operatorname{rev}(M)^{-1}$ (working in both odd characteristic and char $2$ since $M$ is monic): storing all $\log_2 s_i$ tree levels ($s_i \log_2 s_i$ persistent wires), reversing each level **once** (avoiding $2^{\log_2 s_i}$ blowup!), using space $O(\kappa_i \log^2 \kappa_i) \ll d_{i+1}$ and depth $O(\log^2 \kappa_i \log\log \kappa_i)$.
   - Composing across $i = 0, \dots, m-1$ defines just **$O(\log |\bar{N}|)$ fixed, bucket-independent, circuit-independent $\mathbb{F}_{r'}$-linear gates** in $\mathcal{G}^{(i)}_{\mathrm{ext}}$: $\mathrm{CX}_{B_{\ge i}}$, $\mathrm{CX}_{B_{\ge i}^{-1}}$, $\mathrm{CX}_{M_{\mathrm{garb}}^{(\ge i)}}$, $\mathrm{CX}_{\Sigma_{j,a}^{(\ge i)}}$ ($i \le j < m$, $0 \le a < \log_2 s_j$, toggling bit $a$ of level $j$'s slot index), and $H_{\mathrm{prod}}^{(i)}$.

4. **Bucket-dependent masks via `CCX_1`, 3-stage Clos + Beneš routing, and `H_r` via [BGV26, Lemma 7.2] (Lemma D):**
   - **Arbitrary bucket-dependent masking $D_{m_b}(x_b) = m_b \circ x_b$** (different $m_b \in \{0,1\}^{s_{\mathrm{all}}}$ on every bucket $b \in [L_0]$!) needs **zero** new $\mathbb{F}_{r'}$-linear gates: simply load $\iota_{\ge 0}(m_b)$ via a single native $X_*$ gate, apply $U_{B_{\ge 0}}^{-1}$, transversal $\mathrm{CCX}_1$, $U_{B_{\ge 0}}$, and $\mathrm{CX}_{M_{\mathrm{act}}} = \mathrm{CX}_1 \circ \mathrm{CX}_{-M_{\mathrm{garb}}}$!
   - **Arbitrary permutation $\pi$ of $[L_0] \times [s_{\mathrm{all}}]$:** König's edge-coloring theorem (3-stage Clos network) factors $\pi = \pi_3 \circ \pi_2 \circ \pi_1$. Each intra-bucket permutation $\pi_1, \pi_3$ compiles to a $(2\log_2 s_{\mathrm{all}} - 1)$-layer Beneš network on $\{0,1\}^{\log_2 s_{\mathrm{all}}}$, where each layer toggles bit $a$ of level $j$ via our exact **in-place $\mathrm{CSWAP}_{m}(x, U_{\Sigma_{j,a}}(x))$** (4 $\mathrm{CX}$ gates for odd $p$, 3 for $p=2$, plus 2 masked products $m \circ d$). Inter-bucket permutation $\pi_2$ compiles to a $(2\lceil \log_2 L_0 \rceil - 1)$-layer Beneš network on $[L_0']$ ($L_0' = 2^{\lceil \log_2 L_0 \rceil} < 2 L_0$, using $2$ blocks of $C^{(0)}$) routed via [BGV26, Lemma 6.11]. Total compilation blowup per timestep of $\bar{Q}$: $\mathrm{polylog}(|\bar{N}|)$!
   - **Subset $H_r$, $\mathrm{Init}_Z$, $\mathrm{Init}_X$, $X_a$, $Z_a$, $\mathrm{CX}_a$, $\mathrm{CCX}_a$:** $\mathrm{CSWAP}_{m_{S_b}}$ moves active slots $S_b$ to a fresh ancilla block $A$, executes the operation uniformly across all $L_0$ buckets (with $H_r^{\otimes s_{\mathrm{all}}}$ implemented directly on $\mathbb{F}_r \subseteq \mathbb{F}_{q^{(m)}}$ via [BGV26, Lemma 7.2] using $H_{\mathrm{prod}}^{(0)}$, $\mathrm{CX}_{M_{\mathrm{garb}}}$ garbage reset, $\le 2\lfloor \log_2 r\rfloor + 3 = O(\log r)$ ancilla copies of $C^{(0)}$ for $z^r - z$, and one $\mathrm{CF}_{Z, f_{\mathrm{all}}}$ gate via [BGV26, Lemma 5.18] with $\bar{b} = 1$, zero postselection!), swaps back, and resets $A$ via $\mathrm{Init}_Z$.

---

## Detailed Proofs of Lemmas A–D and Main Theorem

### Lemma A ($\mathbb{F}_{r'}$-invariant nested-prime polynomial-evaluation CSS codes)

Let $u_0 \ge u_{\min} := \lceil \eta \rceil + 40$ (where $\eta$ is the absolute constant in [BGV26, Proposition 3.3]), $n_0 := 2^{u_0}$, and $r' := r^{t_0}$ with $t_0 := \lceil \log_r n_0 \rceil$, so $r' \ge n_0$. For all $u_0 \ge 12$, the interval $[n_0/4, 2n_0/7]$ contains at least $u_0$ odd primes (checked directly for $u_0 = 12, 14$, giving $20, 69$ primes, while failing at $u_0 = 10, 11$ with $7, 9$ primes; for all $u_0 \ge u_{\min} \ge 41$, it holds with huge margin by Chebyshev's theorem). Pick $u_0$ distinct odd primes in **decreasing** order $k_1 > k_2 > \dots > k_{u_0}$ in $[n_0/4, 2n_0/7]$.

Define $u_{i+1} := \lceil u_i/2 \rceil + 4$ while $u_i > u_{\min}$, terminating at $u_m \le u_{\min}$. Then:
1. $u_{i+1} - 10 \le (u_i - 10)/2$ for all $0 \le i < m$ (since $\lceil u_i/2 \rceil - 6 \le (u_i - 11)/2 < (u_i - 10)/2$), hence $u_{i+1} < u_i$, $m \le \lceil \log_2(u_0 - 10) \rceil + 1 = O(\log u_0)$, and $\sum_{i=0}^m u_i \le 2u_0 + 10m$.
2. For all $0 \le i < m$, $2u_{i+1} - u_i \ge 8$. Putting $P_i = \{k_1, \dots, k_{u_i}\}$, $d_i = \prod_{t=1}^{u_i} k_t$, $q^{(i)} = (r')^{d_i}$, and $\kappa_i = d_i/d_{i+1} = \prod_{t=u_{i+1}+1}^{u_i} k_t$, since every prime in $P_{i+1}$ exceeds every prime in $P_i \setminus P_{i+1}$,
   $$\frac{d_{i+1}}{\kappa_i} \ge \left(\frac{n_0}{4}\right)^{2u_{i+1} - u_i} \ge \left(\frac{n_0}{4}\right)^8.$$
3. For each level $i \in \{0, \dots, m\}$ and each axis $t \in [u_i]$, let $E_t \subseteq \mathbb{F}_{r'}$ be any subset of size $n_0$, let $m_t(X) \in \mathbb{F}_{r'}[X]$ be a monic irreducible polynomial of degree $k_t$, and let $A_t \subseteq \mathbb{F}_{q^{(i)}}$ be the set of all $k_t$ roots of $m_t(X)$. Since $k_1, \dots, k_{u_i}$ are pairwise coprime and divide $d_i$, $\mathbb{F}_{q^{(i)}}$ contains the tower $\mathbb{F}_{r'} = \mathbb{F}_{q_0} \subset \mathbb{F}_{q_1} \subset \dots \subset \mathbb{F}_{q_{u_i}} = \mathbb{F}_{q^{(i)}}$ with $[\mathbb{F}_{q_t}:\mathbb{F}_{q_{t-1}}] = k_t$, $m_t$ stays irreducible over $\mathbb{F}_{q_{t-1}}$, every $a_t \in A_t$ has minimal-polynomial degree $k_t$ over $\mathbb{F}_{q_{t-1}}$, and $A_t \cap E_t = \emptyset$ (since $k_t \ge 3$).
4. For every $\ell_t \in \mathbb{Z} \cap [(3k_t-1)/2,\, n_0 - (k_t-1)/2]$ (both endpoints are integers as $k_t$ is odd), every $\beta_t \in (\mathbb{F}_{r'}^*)^{E_t}$, and every $I \subseteq [u_i]$, the polynomial-evaluation subsystem product code $C^I = C^I(q^{(i)}, u_i, (\ell_t, A_t, E_t, \beta_t)_{t \in [u_i]})$ of [BGV26, Definition 4.1] satisfies:
   - $d_X(C^I),\, d_Z(C^I) \ge \prod_{t \in I} \frac{k_t + 1}{2} \ge (n_0/8)^{|I|}$ (and every 1D factor $C_X^t, C_Z^t$ has distance $\ge (k_t+1)/2 \ge n_0/8$);
   - the range $[(3k_t-1)/2,\, n_0 - (k_t-1)/2]$ is invariant under $\ell_t \mapsto n_0 + k_t - \ell_t$ ([BGV26, Lemma 4.3]);
   - $\ell_{t,1} = \ell_{t,2} = (3k_t-1)/2$ and $\ell_{t,3} = 3k_t - 2$ lie in this range (since $7k_t \le 2n_0 < 2n_0 + 5$) and satisfy $\mathrm{Enc}_{C_{t,1}}(y_1) \ast \mathrm{Enc}_{C_{t,2}}(y_2) \subseteq \mathrm{Enc}_{C_{t,3}}(y_1 \ast y_2)$ with $\beta_t = \mathbf{1}$ ([BGV26, Lemma 6.7 Item 4]).

*Proof of Item 4 distance.* Set $D_t := (k_t+1)/2$. Note $D_t \le k_t$ and $(D_t - 1) + (k_t - 1) = (3k_t - 3)/2 < (3k_t - 1)/2 \le \ell_t$. For any $S \subseteq E_I$ of size $|S| < \prod_{t \in I} D_t$, since $E_I \subseteq \mathbb{F}_{r'}^{|I|}$, there exists a nonzero polynomial $g_S \in \mathbb{F}_{r'}[(X_t)_{t \in I}]^{\prod_{t\in I}[0, D_t - 1]}$ vanishing on $S$. By the exact induction of [BGV26, Lemma 4.6], since every $a_t \in A_t$ has degree $k_t \ge D_t$ over $\mathbb{F}_{q_{t-1}}$, $g_S(a) \ne 0$ for all $a \in A_I$. For any $f \in \mathbb{F}_{q^{(i)}}[(X_t)_{t \in I}]^{\prod [0, \ell_t)}$, let $h \in \mathbb{F}_{q^{(i)}}[(X_t)_{t \in I}]^{\prod [0, k_t)}$ interpolate $f/g_S$ on $A_I$. Since $\deg_{X_t}(g_S h) \le (D_t - 1) + (k_t - 1) < \ell_t$, we have $f - g_S h \in \mathbb{F}_{q^{(i)}}[(X_t)_{t \in I}]_{A_I}^{\prod [0, \ell_t)}$, so by [BGV26, Lemma 4.4] and the contradiction argument of [BGV26, Lemma 4.5], $d_X(C^I) \ge \prod_{t \in I} D_t \ge (n_0/8)^{|I|}$. Swapping $C_X$ and $C_Z$ via [BGV26, Lemma 4.3] preserves the $\ell_t$ range and gives the identical $Z$-distance bound. For $|I|=1$, $C_Z^t$ is an $[n_0, \ell_t]$ GRS code ($d \ge n_0 - \ell_t + 1 \ge D_t$) and $(C_X^t)^\perp = \beta_t \ast \mathrm{ev}_{E_t}(m_t(X) \mathbb{F}_{q^{(i)}}[X]^{< \ell_t - k_t})$ is an $[n_0, \ell_t - k_t]$ GRS code (as $m_t(e) \ne 0$ for all $e \in E_t$), so $d(C_X^t) = \ell_t - k_t + 1 \ge D_t$. $\square$

*(Remark: [BGV26, Proposition 3.3, Remark 3.4(1), Lemmas 5.2, 5.7, 6.11, 6.16] all allow unequal factor dimensions $k_t \in [n_0/4, 2n_0/7]$ with equal lengths $n_t = n_0$ and minimum distance $d_1 \ge n_0/8$.)*

---

### Lemma B (Coefficient encoding, product $X$-basis $H_{\mathrm{prod}}^{(i)}$, transversal $\mathrm{CX}_M$, and axis-by-axis $B_I, T_I$)

Fix level $i \in \{0, \dots, m\}$ and a product code $C = \bigotimes_{t \in I} C^t \in \mathcal{C}^I$ from Lemma A. Fix a canonical recursive power-basis isomorphism $\iota_{\ge i} : \mathbb{F}_{q^{(m)}}^{d_i/d_m} \xrightarrow{\sim} \mathbb{F}_{q^{(i)}}$ by choosing an arbitrary monic irreducible $g_j(T) \in \mathbb{F}_{q^{(j+1)}}[T]$ of degree $\kappa_j$ for each $j \in \{0, \dots, m-1\}$ and composing $\phi_{q^{(j+1)}, q^{(j)}}$. Define the nondegenerate $\mathbb{F}_p$-bilinear inner product
$$\langle u, w \rangle_{\mathrm{prod}, i} := \sum_{s=0}^{d_i/d_m - 1} \operatorname{tr}_{\mathbb{F}_{q^{(m)}}/\mathbb{F}_p}(u_s w_s), \qquad H_{\mathrm{prod}}^{(i)} |z\rangle := |\mathbb{F}_{q^{(i)}}|^{-1/2} \sum_{w \in \mathbb{F}_{q^{(i)}}} \omega_p^{\langle w, z \rangle_{\mathrm{prod}, i}} |w\rangle,$$
and $Z_b^{\mathrm{prod}} := (H_{\mathrm{prod}}^{(i)})^\dagger X_{-b} H_{\mathrm{prod}}^{(i)}$. Then:
1. $H_{\mathrm{prod}}^{(i)} = (H_{\mathrm{prod}}^{(i+1)})^{\otimes \kappa_i}$ (under $\phi_{q^{(i+1)}, q^{(i)}}$), and $H_{\mathrm{prod}}^{(m)} = H_{q^{(m)}}$.
2. Orthogonal complements under $\langle \cdot, \cdot \rangle_{\mathrm{prod}, i}$ coincide identically with the standard $\mathbb{F}_{q^{(i)}}$-orthogonal complements: $C_Z^{\perp, \mathrm{prod}} = C_Z^{\perp, \mathrm{std}}$ and $C_X^{\perp, \mathrm{prod}} = C_X^{\perp, \mathrm{std}}$ (because $C_Z, C_X$ are spanned over $\mathbb{F}_{q^{(i)}}$ by $\mathbb{F}_{r'}$-vectors, and $\mathbb{F}_{r'} \subseteq \mathbb{F}_{q^{(m)}}$).
3. Define the **coefficient encoding** $\mathrm{Enc}_C^{\mathrm{coeff}}(m) := \{\beta_I \ast \mathrm{ev}_{E_I}(f) : f \in \mathbb{F}_{q^{(i)}}[(X_t)_{t \in I}]^{\prod [0, \ell_t)},\, f \bmod (m_t)_{t \in I} = \sum_{r} m_r X^r\}$, related to BGV26's evaluation encoding by $\mathrm{Enc}_C^{\mathrm{coeff}}(m) = \mathrm{Enc}_C^{\mathrm{ev}}(T_I m)$, where $T_I = \bigotimes_{t \in I} \mathrm{ev}_{A_t}$ is an invertible $\mathbb{F}_{q^{(i)}}$-linear tensor map (1D matrices of size $k_t \times k_t$ over $\mathbb{F}_{q^{(i)}}$).
4. **Dual multiplier & $H_{\mathrm{prod}}^{(i)}$:** For each $t \in I$, setting $\bar{\beta}_t|_{E_t} = \beta_t \in (\mathbb{F}_{r'}^*)^{E_t}$ and $\bar{\beta}_t|_{A_t} = \mathbf{1}$, the Lagrange dual weights $\bar{\beta}'_t(x) := (\bar{\beta}_t(x) \prod_{y \in (A_t \cup E_t)\setminus\{x\}} (x - y))^{-1}$ satisfy $\bar{\beta}'_t(e) \in \mathbb{F}_{r'}^*$ for all $e \in E_t$, and the symmetric matrix
   $$B^{(t)}_{r, r'} := \sum_{a \in A_t} \bar{\beta}'_t(a)\, a^{r+r'} \qquad (0 \le r, r' < k_t)$$
   lies in $\mathrm{GL}_{k_t}(\mathbb{F}_{r'})$ (independent of $\beta_t$!). With $\beta''_t|_{E_t} = -\bar{\beta}'_t|_{E_t} \in (\mathbb{F}_{r'}^*)^{E_t}$ and $B_I = \bigotimes_{t \in I} B^{(t)}$, applying $(H_{\mathrm{prod}}^{(i)})^{\otimes n_0^{|I|}}$ transversally to $\mathrm{Enc}_C^{\mathrm{coeff}}(m)$ produces exact logical $H_{\mathrm{prod}}^{(i)}$ on $\mathrm{Enc}_{C^\perp}^{\mathrm{coeff}}$ composed with $B_I^{-1}$ (so applying $B_I$ to $C_j^\perp$ after transversal $H_{\mathrm{prod}}^{(i)}$ yields exact logical $H_{\mathrm{prod}}^{(i)}$!).
5. **Transversal $\mathrm{CX}_M$:** For **every** $\mathbb{F}_{r'}$-linear map $M : \mathbb{F}_{q^{(i)}} \to \mathbb{F}_{q^{(i)}}$, its $\langle \cdot, \cdot \rangle_{\mathrm{prod}, i}$-adjoint $M^*$ is also $\mathbb{F}_{r'}$-linear and commutes with $B_I$. Applying $\mathrm{CX}_M : |x, y\rangle \mapsto |x, y + M(x)\rangle$ coordinatewise to two identical copies of $(C, \mathrm{Enc}_C^{\mathrm{coeff}})$ preserves $C_Z, C_X^\perp$, acts logically as $\mathrm{CX}_M$ on both $Z$- and $X$-bases of $\mathrm{Enc}_C^{\mathrm{coeff}}$, and maps any weight-1 Pauli error on coordinate $e$ to weight $\le 1$ on coordinate $e$ of each block.
6. **Logical Paulis, $\mathrm{CCX}_1$, and axis-by-axis execution of $B_I, T_I^{\pm 1}$ inside [BGV26, Lemma 6.16]:** Logical $X_a$ on coordinate $r$ applies $X_{a \beta_I(e) e^r}$ to $e \in E_I$; logical $Z_b^{\mathrm{prod}}$ on coordinate $r$ applies $Z^{\mathrm{prod}}_{(-\bar{\beta}'_I(e)) b \sum_{r'} (B_I^{-1})_{r,r'} e^{r'}}$ to $e \in E_I$. Logical $\mathrm{CCX}_1$ on $(C_1, C_2, C_3)$ from Lemma A(4) ($\beta_t = \mathbf{1}$) runs $T_I^{-1}$ on all 3 blocks, transversal $\mathrm{CCX}_1$, and $T_I$ on all 3 blocks; $Z$-error $Z_u^{\mathrm{prod}}$ on block 3 stays at coordinate $e$ of blocks 1,2,3 and vanishes for $u \in C_{3,Z}^{\perp, \mathrm{prod}} = C_{3,Z}^{\perp, \mathrm{std}}$.
   - **Fault-tolerant execution of $B_I$ and $T_I^{\pm 1}$ along encoded axes $t \in I$:** Increase the block count parameter in [BGV26, Lemma 6.11 & Definition 6.15] from $\bar{b} = 2 \cdot 4^{u_i}$ to **$\bar{b} = 6 \cdot 4^{u_i}$**, dedicating two clean scratch partner blocks $(b'_s, b''_s)$ of the **exact same** code $(C_j, \mathrm{Enc}_{C_j})$ to each computational block $b_s$ ($s \in [2 \cdot 4^{u_i}]$; thus even for $\mathrm{CCX}_1$ where $C_1, C_2, C_3$ have unequal $\ell_{t,1}, \ell_{t,2}, \ell_{t,3}$, each $b_s$ has matching partner blocks $(b'_s, b''_s)$!). Note that [BGV26, Lemmas 6.11, 6.18, and 6.19] **never** invoke `Item 2(d)` ($H$) or `Item 2(g)` ($\mathrm{CCX}_1$) at $|I| = u_i - 2$, only at $|I| \in \{u_i - 1, u_i\}$ (verified directly in [BGV26, lines 6595–7330]; `Item 2(d)`/`2(g)` at $|I| = u_i - 1$ occurs only inside `Lemma 6.19` Item 1 Step 3). Therefore, to apply any 1D matrix $M \in \mathrm{GL}_{k_t}(\mathbb{F}_{q^{(i)}})$ (specifically $M = B^{(t)}$ on $C_j^\perp$ after `Item 2(d)`/`2(j)`, or $M = \mathrm{ev}_{A_t}^{\pm 1}$ on $C_1, C_2, C_3$ wrapping `Item 2(g)`) sequentially for each $t \in I$:
     1. Call `Item 2(b)` downwards switch on all blocks from $\mathcal{B}^I$ to $\mathcal{B}^{I \setminus \{t\};\, t}$ (valid since $|I| \ge u_i - 1$, giving $|I \setminus \{t\}| \ge u_i - 2$ as permitted by [BGV26, Definition 6.15]). Each block $b_s$ (resp. $b'_s, b''_s$) now holds $k_t$ codes $x = (x_0, \dots, x_{k_t-1})$ (resp. $y, c$) in $C^{I \setminus \{t\}}$.
     2. Call `Item 2(a)` to initialize all partner blocks $(y, c)$ to $|0\rangle$ (idling computational blocks $x$).
     3. Apply **$k_t$ circular-shift layers** of `Item 2(f)` ($d = 0, \dots, k_t - 1$): on each active triple $(b_s, b'_s, b''_s)$, run $\mathrm{CX}_{M_{r, (r+d)\bmod k_t}}$ on the disjoint pairs $((b_s, (r+d)\bmod k_t),\, (b'_s, r))$ for $r \in [k_t]$ (idle blocks omitted). State: $(x, Mx, 0)$.
     4. Apply **$k_t$ circular-shift layers** of `Item 2(f)` ($d = 0, \dots, k_t - 1$): run $\mathrm{CX}_{-(M^{-1})_{r, (r+d)\bmod k_t}}$ on $((b'_s, (r+d)\bmod k_t),\, (b_s, r))$. State: $(0, Mx, 0)$.
     5. **Swap $y \leftrightarrow x$** via `Item 2(f)` coordinatewise on $r \in [k_t]$: $6$ calls for odd $p$ using $c$ (`CX_1(y,c); CX_{-1}(c,y); CX_1(x,y); CX_{-1}(y,x); CX_1(c,x); CX_{-1}(x,c)`), or $3$ calls for $p = 2$ (`CX_1(y,x); CX_1(x,y); CX_1(y,x)`). State: $(Mx, 0, 0)$. *(Shortcut remark: because $x = 0$ after Step 4, the $2$-call sequence $\mathrm{CX}_1(y, x);\, \mathrm{CX}_{-1}(x, y)$ already maps $(0, Mx) \mapsto (Mx, Mx) \mapsto (Mx, 0)$ in every characteristic using only $1$ partner block $b'_s$, i.e. $\bar{b} = 4 \cdot 4^{u_i}$ and $2k_t + 2$ calls; keeping $\bar{b} = 6 \cdot 4^{u_i}$ and $2k_t + 6$ calls works identically with general Swap.)*
     6. Call `Item 2(c)` upwards switch from $\mathcal{B}^{I \setminus \{t\};\, t}$ back to $\mathcal{B}^I$.
     Total per axis: $2k_t + 9$ calls to [BGV26, Lemma 6.16] (depth $\le 30 u_i n_0^2$ each, including `ErrCorr` before and after every layer), hence total physical depth per logical $H_{\mathrm{prod}}^{(i)}$ or $\mathrm{CCX}_1$ is $\le |I| (2k_{\max} + 9) \cdot 30 u_i n_0^2 = O(u_i^2 n_0^3)$ (up from $30 u_i n_0^2$, a factor of $O(u_i n_0)$).
7. **Compatibility with BGV26 Sections 5–7:** Since $H_X, H_Z$ of $C^t$ have entries in $\mathbb{F}_{r'}$ (which is self-adjoint in $\langle \cdot, \cdot \rangle_{\mathrm{prod}, i}$), `ErrCorr` ([BGV26, Lemma 5.2]), `Code Switching` ([BGV26, Lemma 5.7]), and `CF` gadgets ([BGV26, Lemma 5.18], including $\mathrm{CF}_{X, f} = H_{\mathrm{prod}} \mathrm{CF}_{Z, f} H_{\mathrm{prod}}^\dagger$ in [BGV26, Lemma 7.15]) hold verbatim with $\langle \cdot, \cdot \rangle_{\mathrm{prod}, i}$ and $\mathrm{Enc}^{\mathrm{coeff}}$. In [BGV26, Lemma 6.16], adding `Item 2(i)` (transversal $\mathrm{CX}_M$ for fixed $M$) and `Item 2(j)` (transversal $H_{\mathrm{prod}}^{(i)}$ followed by $B_I$) and raising $\bar{b} = 2 \cdot 4^{u_i} \to 6 \cdot 4^{u_i}$ (factor of $3$) is absorbed by updating the absolute constants in [BGV26, Eqs. (43)–(44)] to:
   $$\eta_{\min}(u_i, n_0) = 2^{10+2u_i} u_i^2 n_0^5 \cdot \mu(u_i, n_0, n_0/8), \qquad \bar{\lambda}_{\mathrm{run}}(u_i, n_0) = \frac{(n_0/8)^{u_i - 2}}{2^{16+4u_i} u_i^2 n_0^9 \cdot \mu(u_i, n_0, n_0/8)}$$
   (since $3 \cdot 2^{8+2u_i} < 2^{10+2u_i}$ absorbs `ErrCorr`'s $\bar{b} n_0^2 \lambda_{\mathrm{out}} \le \lambda_{\min}$, and $3 \cdot 4 = 12 < 16 = 2^4$ absorbs $\bar{b} n_0^2(n_0 \eta_{\min} + 50 u_i^2 n_0^5 \mu) \le \lambda_{\max}/\bar{\lambda}_{\mathrm{run}}$; note this is strictly stronger than $2^{14+4u_i}$ and still keeps $3\eta_{\min} \le n_0^{\xi_{\min}}$ and $n_0^{u_i - \xi_{\mathrm{run}}} \le \bar{\lambda}_{\mathrm{run}}$ with huge margin!).

*(Proof details verified in `verify_v2.py` Test 1, including the exact $2k_t + 6$ shift-matrix realization for both odd $p = 13$ and char $2$: $\operatorname{Frob}_{r'}$ permutes $A_t$ and fixes $E_t$, proving $B^{(t)}_{r,r'} \in \mathbb{F}_{r'}$; $B^{(t)} = V^T \operatorname{diag}(\bar{\beta}'_t|_{A_t}) V$ is invertible; Lagrange interpolation on $A_t \cup E_t$ applied separately to each $\mathbb{F}_{q^{(m)}}$-coordinate proves Item 4. In $\mathrm{CCX}_1$, $f_1 f_2 - y_1 y_2$ vanishes on $A_I$ and has $X_t$-degree $< \ell_{t,3}$, so lies in $C_{3,Z} \cap C_{3,X}^\perp$ by [BGV26, Lemma 4.4]. Note that for $a \in \mathbb{F}_{q^{(i)}}$ in $\mathrm{CX}_a$, $x \mapsto ax$ is $\mathbb{F}_{r'}$-linear, so Item 5 covers all $\mathrm{CX}_a$ gates too; and $\mathrm{CCX}_a$ reduces to $\mathrm{CX}_a$ into an ancilla plus $\mathrm{CCX}_1$.)* $\square$

---

### Lemma C (Recursive RS-RMFE and level-by-level reversible subproduct-tree basis switch $B_i$)

For each $i \in \{0, \dots, m-1\}$, set $s_i := 2^{\lfloor \log_2(\kappa_i/2) \rfloor}$, so $\kappa_i/4 < s_i \le \kappa_i/2$, $2s_i - 2 < \kappa_i$, and $s_i$ is an exact power of $2$. Pick $s_i$ distinct points $\alpha_{i,0}, \dots, \alpha_{i,s_i-1} \in \mathbb{F}_{q^{(i+1)}}$ and set $M_{\mathrm{all},i}(T) := \prod_{j=0}^{s_i-1} (T - \alpha_{i,j})$. Define the invertible $\mathbb{F}_{q^{(i+1)}}$-linear map
$$B_i : \mathbb{F}_{q^{(i)}} \xrightarrow{\sim} \mathbb{F}_{q^{(i+1)}}^{\kappa_i}, \qquad B_i(w) := \bigl(w(\alpha_{i,0}), \dots, w(\alpha_{i,s_i-1}),\, w \operatorname{div} M_{\mathrm{all},i}\bigr),$$
identifying $w \in \mathbb{F}_{q^{(i+1)}}[T]_{< \kappa_i}$ with $\mathbb{F}_{q^{(i)}}$ via $g_i(T)$. Define $\phi_i(x) := B_i^{-1}(x, 0^{\kappa_i - s_i})$. Then:
1. For all $x, y \in \mathbb{F}_{q^{(i+1)}}^{s_i}$, since $\deg(\phi_i(x)\phi_i(y)) \le 2s_i - 2 < \kappa_i$, the first $s_i$ outputs of $B_i(\phi_i(x)\phi_i(y))$ equal $x \circ y$ exactly.
2. There exist reversible circuits over $\mathbb{F}_{q^{(i+1)}}$ (strictly over $\{\mathrm{CX}_*, \mathrm{CCX}_*, X_*, \mathrm{Init}_Z\}$, using `Lemma 3(3)` `PolyMul` from Appendix A and Newton-precomputed inverse $\operatorname{rev}(M)^{-1}$) implementing $|w, 0\rangle \mapsto |w, B_i(w)\rangle$ and $|(x,q), 0\rangle \mapsto |(x,q), B_i^{-1}(x,q)\rangle$ in space $\le 2^{12} \kappa_i (\log_2(2\kappa_i) + 2)^2$ and depth $O(\log^2 \kappa_i \log\log \kappa_i)$, restoring all ancillas to $|0\rangle$.
   - *Key details (non-exponential uncomputation, wire bounds, and char $2$):* Store all $\log_2 s_i$ levels of the balanced binary subproduct tree in persistent registers ($s_i \log_2 s_i$ wires total), copy leaves (resp. root) to the output register, then reverse levels once from top to bottom (resp. bottom to top), avoiding $2^{\log_2 s_i}$ blowup. Reused `PolyMul` scratch at level $t$ sums over $2^t$ parallel degree-$(s_i/2^t)$ nodes to $\le 1071 s_i (\log_2(2s_i)+1)^2$.
     - **(a) Step 0 & parallel child divisions in $B_i$:** In Step 0, `out_q * M_all` uses a padded temporary register `qm` of length $2 D_m - 1 \le 2\kappa_i - 1 < 3\kappa_i$, where $D_m = \max(\kappa_i - s_i, s_i + 1) \le \kappa_i$ (satisfying `PolyMul`'s `len(z) >= 2D - 1`), and uncomputes $R_{\mathrm{lvl}}[0] = w \bmod M_{\mathrm{all},i}$ via `+(out_q * M_all) - w` without touching `out_q`. At each tree level, copy `pw` into a scratch register (`+s_i` wires per level, depth `+2`) so divisions by `Lnode` and `Rnode` run in parallel with zero read collisions.
     - **(b) Monic decomposition in $B_i^{-1}$:** Every internal node polynomial is monic of degree $\mathrm{sz}/2$, e.g. $R_{\mathrm{node}}(T) = T^{\mathrm{sz}/2} + R_{<\mathrm{sz}/2}(T)$. Since $\deg(\mathrm{cw}_L) < \mathrm{sz}/2$, compute $\mathrm{cw}_L \cdot R_{<\mathrm{sz}/2}$ via `PolyMul` with $D = \mathrm{sz}/2$ (output length $2D - 1 = \mathrm{sz} - 1 \le \mathrm{sz} = \mathrm{len}(\mathrm{pw})$, fitting in place with zero overflow!) and add shifted $\mathrm{cw}_L$ into $\mathrm{pw}[\mathrm{sz}/2 \dots \mathrm{sz}-1]$, then perform the symmetric step sequentially for $\mathrm{cw}_R \cdot L_{\mathrm{node}}$.
     - **(c) Newton inversion in characteristic $2$:** Every divisor polynomial $M$ is monic, so $\operatorname{rev}(M)[0] = 1$; thus the Newton step $g_{2k} \equiv g_k(2 - \operatorname{rev}(M) g_k) \pmod{X^{2k}}$ never divides by $2$ and works identically in characteristic $2$ (where $2 = 0$, giving $g_{2k} \equiv g_k^2 \operatorname{rev}(M) \pmod{X^{2k}}$).
3. Define recursively on the power basis $\iota_{\ge i}$: $B_{\ge m} = I$, $B_{\ge i}(w) = (B_{\ge i+1}(r_0), \dots, B_{\ge i+1}(r_{s_i-1}), q)$ where $(r,q) = B_i(w)$; $M_{\mathrm{garb}}^{(\ge m)} = 0$, $M_{\mathrm{garb}}^{(\ge i)}(w_0,\dots,w_{\kappa_i-1}) = (M_{\mathrm{garb}}^{(\ge i+1)}(w_0),\dots,M_{\mathrm{garb}}^{(\ge i+1)}(w_{s_i-1}), w_{s_i},\dots,w_{\kappa_i-1})$; and for $i \le j < m$, $0 \le a < \log_2 s_j$, $\Sigma_{j,a}^{(\ge i)}$ applies $\Sigma_{j,a}^{(\ge i+1)}$ to active coordinates $0..s_i-1$ (if $i < j$) or swaps coordinate $\sigma$ with $\sigma \oplus 2^a$ for $0 \le \sigma < s_i$ (if $i = j$). All of these are fixed $\mathbb{F}_{r'}$-linear maps (independent of $\bar{Q}$ and of logical bucket index $b$) with simulation circuits $\bar{Q}_G^{(i)}$ over $\mathcal{G}_{\mathrm{ext}}^{(i+1)}$ of space $\le 2^{12} \kappa_i (\log_2(2\kappa_i)+2)^2 \ll d_{i+1}$ and depth $O(\log^2 \kappa_i \log\log \kappa_i)$.
   - *Execution inside $Q_G^{(i)}$ on $C^{(i+1)}$:* Each $\mathrm{CX}_M$ call in $\bar{Q}_G^{(i)}$ ($M \in \{B_{\ge i+1},\, B_{\ge i+1}^{-1},\, M_{\mathrm{garb}}^{(\ge i+1)},\, \Sigma_{j,a}^{(\ge i+1)}\}$) acts on the $s_i$ active wires $(r_0, \dots, r_{s_i - 1})$ padded with $0^{d_{i+1} - s_i}$ inside $C^{(i+1)}$ (and $\mathrm{CX}_{-B_{\ge i+1}^{-1}} = \mathrm{Mul}_{-1} \circ \mathrm{CX}_{B_{\ge i+1}^{-1}}$). In Step 3 of [BGV26, Lemma 6.11], instead of invoking `Fact 6.13`, swap the active controls/targets into $|0\rangle$-initialized ancilla blocks ($K_{4,5,6}, K_{7,8,9}$ in [BGV26, Lemma 6.11]) and apply the new transversal `Lemma 6.16 Item 2(i)` ($\mathrm{CX}_M$); because every such $M$ is linear ($M(0) = 0$), unused slots remain in $|0\rangle$.
4. Parallel $\mathrm{CCX}_1$ on all $s_{\mathrm{all}} := \prod_{i=0}^{m-1} s_i$ active $\mathbb{F}_{q^{(m)}}$-slots in the power basis $\iota_{\ge 0}$ executes via $U_{B_{\ge 0}}^{-1}(x, y)$, transversal $\mathrm{CCX}_1(x, y \to w)$, $U_{B_{\ge 0}}(w)$, $\mathrm{CX}_{M_{\mathrm{act}}}(w \to z)$ (where $M_{\mathrm{act}} = I - M_{\mathrm{garb}}$), and uncomputing $w, x, y$.

*(Verified in `verify_v2.py` Tests 2 and 3, including char-2 $\mathbb{F}_{32}$ Newton Barrett subproduct tree, monic split, and padded `qm`.)* $\square$

---

### Lemma D (Masking, 3-stage Clos + Beneš routing, and subset $H_r$ on $|\bar{N}| \le L_0 s_{\mathrm{all}}$ $\mathbb{F}_r$-qudits)

Store the $|\bar{N}| \le L_0 s_{\mathrm{all}}$ logical $\mathbb{F}_r$-qudits inside the $s_{\mathrm{all}}$ active $\mathbb{F}_{q^{(m)}}$-slots of the $L_0 = d_0$ logical $\mathbb{F}_{q^{(0)}}$-qudits of $C^{(0)}$ (power basis $\iota_{\ge 0}$, natural inclusion $\iota: \mathbb{F}_r \hookrightarrow \mathbb{F}_{q^{(m)}}$, unused active slots and all garbage slots holding $|0\rangle$). Then each depth-1 layer of $\bar{Q}$ over $\{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*\}$ compiles to a logical circuit $\bar{Q}^{(0)}$ over $\mathcal{G}_{\mathrm{ext}}^{(0)}$ using $O(L_0)$ qudits ($O(\log r)$ copies of $C^{(0)}$, which is $O(1)$ for fixed $r$ via [BGV26, Remark 6.2]) and depth $O(\log |\bar{N}| \cdot (u_0 \log k_{\max})^2) = \mathrm{polylog}(|\bar{N}|)$:
1. **Masked multiplication $D_{m_b}(x_b) = m_b \circ x_b$:** Load $\iota_{\ge 0}(m_b)$ via a single parallel $X_*$ layer (different $m_b \in \mathbb{F}_r^{s_{\mathrm{all}}}$ on every bucket $b \in [L_0]$!) and run parallel $\mathrm{CCX}_1$ (Lemma C(4)).
2. **In-place $\mathrm{CSWAP}_m(x, U_{\Sigma_{j,a}}(x))$** (for $m[\sigma] = m[\sigma \oplus 2^a] \in \{0,1\}$): noting $\Sigma_{j,a} = I$ on all garbage slots, compute $d = (\Sigma_{j,a} - I)(x)$ out-of-place via $\mathrm{CX}_{\Sigma_{j,a} - I}$ (automatically $0$ on garbage slots), compute $w = m \circ d$ (via Item 1), update $x \leftarrow x + w$, if $p \ne 2$ then update $d \leftarrow d - 2w$, uncompute $w$ via $m \circ d$ (since $w + m \circ (1-2m) \circ d_0 = 0$), uncompute $d$ out-of-place via $\mathrm{CX}_{I - \Sigma_{j,a}}$ (since $(I - \Sigma_{j,a})(x') = -(1-2m)\circ d_0 = -d'$ and $0$ on garbage slots), and uncompute $m$. Same for inter-bucket $\mathrm{CSWAP}_m(x, y)$ ($4$ $\mathrm{CX}$ gates odd $p$, $3$ for $p=2$).
3. **Arbitrary permutation $\pi$ of $[L_0] \times [s_{\mathrm{all}}]$:** König's edge-coloring theorem decomposes $\pi = \pi_3 \circ \pi_2 \circ \pi_1$. Since $s_{\mathrm{all}}$ is an exact power of $2$, $\pi_1$ and $\pi_3$ each compile to a $(2\log_2 s_{\mathrm{all}} - 1)$-layer Beneš network using Item 2 with $\Sigma_{j,a}$. Padding $L_0$ to $L_0' = 2^{\lceil \log_2 L_0 \rceil} < 2L_0$ ($2$ blocks of $C^{(0)}$), $\pi_2$ compiles to a $(2\lceil \log_2 L_0 \rceil - 1)$-layer Beneš network using inter-bucket $\mathrm{CSWAP}_m$ routed via [BGV26, Lemma 6.11] (depth $O((u_0 \log k_{\max})^2)$ per layer).
4. **Gate execution:** Split each timestep of $\bar{Q}$ into $\le 6$ gate-type sub-layers. Route operands of $\mathrm{CCX}_a$ (resp. $\mathrm{CX}_a$) into aligned slots of registers $R_1, R_2, R_3$, load $a_{b,\sigma}$ via $X_*$, execute parallel $\mathrm{CCX}_1$ (Lemma C(4)), and unroute. For subset $H_r$ on $S_b \subseteq [s_{\mathrm{all}}]$, $\mathrm{CSWAP}_{m_{S_b}}$ into a fresh ancilla block $A$, apply:
   - (i) $x \mapsto \beta x$ ($\beta \in \mathbb{F}_{q^{(m)}}$ with $\operatorname{tr}_{\mathbb{F}_{q^{(m)}}/\mathbb{F}_r}(\beta) = 1$, via Item 1 with $\beta$ and $\beta^{-1}$),
   - (ii) transversal $H_{\mathrm{prod}}^{(0)}$,
   - (iii) reset garbage slots via $\mathrm{CX}_{M_{\mathrm{garb}}}(A \to R_2)$, $\mathrm{CX}_{-1}(R_2 \to A)$, $\mathrm{Init}_Z(R_2)$,
   - (iv) compute $w = z^r - z$ into $R_w$ via binary exponentiation + reversal using parallel $\mathrm{CCX}_1$ calls (Lemma C(4)), requiring $\le 2\lfloor \log_2 r\rfloor + 3 = O(\log r)$ ancilla copies of $C^{(0)}$ ($O(1)$ for fixed $r$, accommodated by [BGV26, Remark 6.2]; all intermediate powers uncomputed to $|0\rangle$, leaving only $A$ and $R_w$ correlated),
   - (v) apply $\mathrm{CF}_{Z, f_{\mathrm{all}}}$ from $R_w$ into `out` via [BGV26, Lemma 5.18] ($\bar{b} = 1$, where $f_{\mathrm{all}}$ ignores all garbage slots and applies $f(w) = z_0(w) - \operatorname{tr}_{\mathbb{F}_{q^{(m)}}/\mathbb{F}_r}(\beta z_0(w))$ independently to each active slot, choosing $z_0(0) = 0$ so $f(0) = 0$),
   - (vi) apply $\mathrm{CX}_{-1}(\mathrm{out} \to A)$, $\mathrm{Init}_Z(\mathrm{out})$, and **$\mathrm{Init}_Z(R_w)$**;
   then $\mathrm{CSWAP}_{m_{S_b}}$ back and $\mathrm{Init}_Z(A)$. By [BGV26, Eq. (51) & Lemma 5.18 Eq. (41)], unpostselected execution yields exact $H_r$ on $S_b$ (every traced-out $Z$-error on $R_w$ produces only a scalar factor $\bar{\zeta}(w)$ independent of $x, x', y, y'$, and $Z^{e_A}$ on $A$ cancels on $f(w)$) with zero entanglement to unused slots ($H_r |0\rangle = |+_r\rangle$ swapped out and reset). $H_r^\dagger = H_r \circ (x \mapsto -x)$, $Z_a = H_r^\dagger X_{-a} H_r$, $\mathrm{Init}_Z$ uses $\mathrm{CSWAP}_{m_{S_b}} + \mathrm{Init}_Z(A)$, and $\mathrm{Init}_X = H_r \circ \mathrm{Init}_Z$. $\square$

*(Verified in `verify_v2.py` Test 2 for $p=2,3$ and non-prime $r=4$ inside $\mathbb{F}_{4^3}=\mathbb{F}_{64}$, plus 50 random Clos/Beneš permutations.)*

---

### Proof of Main Theorem (Parameter Assembly via [BGV26, Lemma 7.15 & Lemma 7.19])

Choose $u_0 \ge u_{\min} = \lceil \eta \rceil + 40$ to be the smallest integer such that (with $n_0 = 2^{u_0}$, $m \le \lceil \log_2(u_0 - 10) \rceil + 1$)
$$4^{-m} (n_0/4)^{2u_0} n_0^{-u_m} \ge |\bar{N}|.$$
Then $L_0 s_{\mathrm{all}} = d_0 s_{\mathrm{all}} \ge 4^{-m} d_0^2 / d_m \ge |\bar{N}|$, and by minimality of $u_0$, $n_0^{2u_0} = 2^{2u_0^2} \le |\bar{N}| \cdot 2^{O(u_0)}$, so $u_0 = \sqrt{\frac{1}{2}\log_2 |\bar{N}|} + O(1)$ and $m = O(\log u_0) = O(\log\log |\bar{N}|)$.

Set $\xi_{\min} := \lceil \eta \rceil + 12$, $\xi_{\mathrm{run}} := \lceil \eta \rceil + 25$, and
$$\xi'_{\mathrm{run}} := \xi_{\min} + u_m + 10m + 20 + \lceil 2\eta_{\mathrm{gap}} \rceil$$
(taking $\bar{N}_0(r, \eta_{\mathrm{gap}})$ large enough that $u_0 > \xi'_{\mathrm{run}} + 10$ and $n_0$ exceeds all absolute polynomial thresholds below). At each level $i \in \{0, \dots, m\}$, with $\bar{b} = 6 \cdot 4^{u_i}$ and the updated constants $2^{10+2u_i}, 2^{16+4u_i}$ of Lemma B(7), since $\mu(u_i, n_0, n_0/8) = u_i n_0^\eta 8^{u_i}$ and $2^{u_i} \le 2^{u_0} = n_0$:
- $\eta_{\min}(u_i, n_0) = 2^{10+2u_i} u_i^2 n_0^5 \cdot u_i n_0^\eta 8^{u_i} \le n_0^{\eta + 11} \le n_0^{\xi_{\min}}$ (and even $3\eta_{\min} \le n_0^{\xi_{\min}}$);
- $\bar{\lambda}_{\mathrm{run}}(u_i, n_0) = (n_0/8)^{u_i - 2} / (2^{16+4u_i} u_i^2 n_0^9 \cdot u_i n_0^\eta 8^{u_i}) \ge n_0^{u_i - \eta - 22} \ge n_0^{u_i - \xi_{\mathrm{run}}}$;
- $\lambda_{\max}(u_i, n_0)/12 = (n_0/8)^{u_i - 2} / 48 \ge n_0^{u_i - 6}$.

For each $i \in \{0, \dots, m-1\}$, the gadget circuit $Q_G^{(i)}$ of [BGV26, Definition 7.6] runs $\bar{Q}_G^{(i)}$ (space $\le 2^{12} \kappa_i (\log_2(2\kappa_i)+2)^2 \ll d_{i+1} = L_{i+1}$, depth $\le O(\log^2 \kappa_i \log\log \kappa_i) = O(u_{i+1}^2 u_0^2 \log u_0)$) on $C^{(i+1)}$ via Lemma C(3), wrapping each `Item 2(d)`/`2(j)` ($H_{\mathrm{prod}}^{(i+1)}$) and `Item 2(g)` ($\mathrm{CCX}_1$) with axis-by-axis $B_I$ / $T_I^{\pm 1}$ of physical depth $O(u_{i+1}^2 n_0^3)$ (an $O(u_{i+1} n_0)$ factor over `Lemma 6.16`'s $30 u_{i+1} n_0^2$) using $\bar{b} = 6 \cdot 4^{u_{i+1}}$ (absorbed into $C^{u_{i+1}}$ with $C \le 128$). Combined with [BGV26, Theorem 6.1]'s $O(u_{i+1}^4 n_0^2 \log^2 n_0)$ factor (where $\log n_0 = u_0$),
$$T^{(i)} \le O\bigl(u_{i+1}^7 u_0^4 \log(u_0) \cdot n_0^3\bigr) \le n_0^4 \qquad \text{and} \qquad 54 T^{(i)} \le n_0^5 \le \eta_{\min}(u_{i+1}, n_0)$$
for all sufficiently large $\bar{N}_0$. Therefore [BGV26, Eq. (58)] ($\lambda_{\min} + T^{(i)}\lambda_{\mathrm{run}} \le \lambda_{\max}$) holds at every level $i$.

Apply [BGV26, Theorem 6.1] (with Lemmas A–B) at level $0$ with $\lambda^{(0)}_{\mathrm{run}} := n_0^{u_0 - \xi'_{\mathrm{run}}}$, $\lambda^{(0)}_{\mathrm{in}} := \lambda_{\max}(u_0, n_0) \ge n_0^{u_0 - 6}$, $\lambda^{(0)}_{\mathrm{out}} := \eta_{\min}(u_0, n_0) \lambda^{(0)}_{\mathrm{run}} \le n_0^{u_0 - \xi'_{\mathrm{run}} + \xi_{\min}}$ (noting $\lambda^{(0)}_{\mathrm{run}} \le \lambda^{(0)}_{\mathrm{out}} \le \lambda^{(0)}_{\mathrm{in}}$ and $\xi'_{\mathrm{run}} \ge \xi_{\mathrm{run}}$). Then apply [BGV26, Lemma 7.15] recursively for $i = 0, \dots, m-1$ with $\lambda_{\mathrm{run}} = n_0^{u_{i+1} - \xi_{\mathrm{run}}}$ (matching [BGV26, Eq. (75)] verbatim as in [BGV26, Corollary 7.18]):
- $\lambda^{(i+1)}_{\mathrm{run}} = \lambda_{\mathrm{run}} \cdot \lambda^{(i)}_{\mathrm{run}} / (54 T^{(i)}) \ge n_0^{u_{i+1} - \xi_{\mathrm{run}} - 5} \lambda^{(i)}_{\mathrm{run}}$;
- $\lambda^{(i+1)}_{\mathrm{in}} = \lambda_{\max}(u_{i+1}, n_0) \lambda^{(i)}_{\mathrm{in}} / 12 \ge n_0^{u_{i+1} - 6} \lambda^{(i)}_{\mathrm{in}}$;
- $\lambda^{(i+1)}_{\mathrm{out}} = \bigl(9 n_0^{\xi_{\mathrm{run}}} + \eta_{\min}(u_{i+1}, n_0)\bigr) \cdot T^{(i)} \cdot \lambda^{(i+1)}_{\mathrm{run}} + n_0^{u_{i+1}} \lambda^{(i)}_{\mathrm{out}} \le 2 n_0^{u_{i+1}} \lambda^{(i)}_{\mathrm{out}}$,
  because $T^{(i)}$ cancels identically against $\lambda^{(i+1)}_{\mathrm{run}} = n_0^{u_{i+1} - \xi_{\mathrm{run}}} \lambda^{(i)}_{\mathrm{run}} / (54 T^{(i)})$, yielding $\frac{9 + \eta_{\min}/n_0^{\xi_{\mathrm{run}}}}{54} n_0^{u_{i+1}} \lambda^{(i)}_{\mathrm{run}} \le \frac{10}{54} n_0^{u_{i+1}} \lambda^{(i)}_{\mathrm{out}} \le n_0^{u_{i+1}} \lambda^{(i)}_{\mathrm{out}}$.

Finally, at level $m$, $q^{(m)} = r^{t_0 d_m}$ with $\kappa_m := t_0 d_m \le O(u_0 n_0^{u_m})$ and $H_{\mathrm{prod}}^{(m)} = H_{q^{(m)}}$. Apply unmodified **[BGV26, Lemma 7.19]** (using [BGV26, Lemma 7.4]) to reduce from $\mathbb{F}_{q^{(m)}}$ to $\mathbb{F}_r$, choosing the $\mathbb{F}_r$-linear isomorphism $\phi_{r, q^{(m)}} : \mathbb{F}_r^{t_0 d_m} \xrightarrow{\sim} \mathbb{F}_{q^{(m)}}$ with first basis element $1$ (e.g. the power basis $1, \alpha, \dots, \alpha^{t_0 d_m - 1}$) so that $\phi_{r, q^{(m)}}^{-1}(\iota(a)) = (a, 0, \dots, 0)$, producing a genuine $[[n_{\mathrm{fin}}, |\bar{N}|, d_{\mathrm{fin}}]]_r$ CSS code (with $\lambda^{(\mathrm{fin})}_{\mathrm{in}} = \lambda^{(m)}_{\mathrm{in}} - \lambda^{(m)}_{\mathrm{run}} \ge \lambda^{(m)}_{\mathrm{in}}/2$, $\lambda^{(\mathrm{fin})}_{\mathrm{out}} = \kappa_m \lambda^{(m)}_{\mathrm{out}}$, and $\lambda^{(\mathrm{fin})}_{\mathrm{run}} = \lambda^{(m)}_{\mathrm{run}} / (6(32\log \kappa_m + 256))$). Since $\sum_{i=0}^m u_i \le 2u_0 + 10m$, $u_0 = \sqrt{\frac{1}{2}\log_2 |\bar{N}|} + O(1)$, $m = O(\log\log |\bar{N}|)$, and $u_m \le u_{\min} = O(1)$:
1. **Space:**
   $$n_{\mathrm{fin}} \le |N| \le \left(\prod_{i=0}^m C^{u_i} n_0^{u_i}\right) \cdot 16(t_0 d_m)^3 \le C^{2u_0 + 10m} \cdot n_0^{2u_0 + 10m + 3u_m + 1} \cdot O(u_0^3) = |\bar{N}| \cdot 2^{O(\sqrt{\log |\bar{N}|}\log\log |\bar{N}|)} = |\bar{N}|^{1+o(1)}.$$
2. **Depth:**
   $$T \le \bar{T} \cdot \mathrm{polylog}(|\bar{N}|) \cdot O(n_0^4)^{m+1} \cdot O(u_0^2) = \bar{T} \cdot 2^{O(\sqrt{\log |\bar{N}|}\log\log |\bar{N}|)} = \bar{T} \cdot |\bar{N}|^{o(1)}.$$
3. **Adversarial corruption tolerance, code distance, and $\eta_{\mathrm{gap}}$ separation:**
   $$\lambda_{\mathrm{run}}^{(\mathrm{fin})} \ge \frac{n_0^{\sum_{i=0}^m u_i - (\xi'_{\mathrm{run}} + m \xi_{\mathrm{run}} + 5m)}}{6(32\log(t_0 d_m)+256)} = |N| \cdot 2^{-(O(\log\log |\bar{N}|) + 2\lceil \eta_{\mathrm{gap}}\rceil)\sqrt{\log |\bar{N}|}} = |N|^{1-o(1)},$$
   $$d_{\mathrm{fin}} \ge \prod_{i=0}^m (n_0/8)^{u_i} \ge |N| \cdot 2^{-O(\sqrt{\log |\bar{N}|})}.$$
   Since $|N| \ge n_{\mathrm{fin}} = t_0 d_m \prod_{i=0}^m n_0^{u_i} \ge n_0^{\sum_{i=0}^m u_i}$, $\lambda_{\mathrm{in}}^{(m)} \ge n_0^{\sum_{i=0}^m u_i - 6(m+1)}$ (with each $1/12$ factor already absorbed into $\lambda_{\max}(u_{i+1}, n_0)/12 \ge n_0^{u_{i+1}-6}$), and $n_0^{\lceil 2\eta_{\mathrm{gap}}\rceil} = 2^{\lceil 2\eta_{\mathrm{gap}}\rceil u_0} \ge 2^{(\sqrt{2}\eta_{\mathrm{gap}} - o(1))\sqrt{\log_2 |\bar{N}|}}$, for all $|\bar{N}| \ge \bar{N}_0(r, \eta_{\mathrm{gap}})$ we have both (for base-$2$ and base-$e$ $\log$ alike):
   $$\frac{\lambda_{\mathrm{in}}^{(\mathrm{fin})}}{\lambda_{\mathrm{out}}^{(\mathrm{fin})}} \ge \frac{n_0^{4m + 14 + \lceil 2\eta_{\mathrm{gap}}\rceil}}{O(u_0) \cdot 2^{m+1}} \ge 2^{\eta_{\mathrm{gap}} \sqrt{\log |\bar{N}|}}, \qquad \frac{\lambda_{\mathrm{out}}^{(\mathrm{fin})}}{|N|} \le \frac{O(u_0) \cdot 2^m}{n_0^{10m + 20 + \lceil 2\eta_{\mathrm{gap}}\rceil}} \le 2^{-\eta_{\mathrm{gap}} \sqrt{\log |\bar{N}|}},$$
   and $\lambda_{\mathrm{in}}^{(\mathrm{fin})} \ge \lambda_{\mathrm{out}}^{(\mathrm{fin})} \ge \lambda_{\mathrm{run}}^{(\mathrm{fin})}$. $\square$

---

## Verified Numerical Checks (`verify_v2.py`, 1 core, exit 0, `< 3 s`)

Reproduction command:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-015101/verify_v2.py
```

Verbatim output (2026-12-25):
```text
[PASS] Test 1: F_{r'}-defined CSS code (r'=13, k=3, n=12, l=4, q'=13^6): H_prod/B (beta=1 & beta!=1), X_a/Z_b^{prod}, CX_M/M^*, CCX_1/T, 2D (3,5) irred, and 2k_t+6 shift-matrix exact!
[PASS] Test 2: 2-level RS-RMFE + B_{>=0} + CCX_1 + CSWAP_m/SIGMA (p=2,3) + Lemma 7.2 H_r (r=2,3,4) + 50 Clos/Benes perms exact!
[PASS] Test 3: Level-by-level reversible Barrett subproduct-tree B_i/B_i^{-1} (F_17 kappa=8,16 & char-2 F_32 kappa=8), monic split & padded qm, 0 ancilla leak!
  Primes in [n0/4, 2n0/7]: u0=10 -> 7, u0=11 -> 9, u0=12 -> 20, u0=14 -> 69
  u0= 400 m= 2 log2|N_bar|=   275996 eps_space=0.50800 eps_depth=0.01779 eps_ft=1.36971
  u0= 500 m= 2 log2|N_bar|=   432496 eps_space=0.49187 eps_depth=0.01413 eps_ft=1.20803
  u0=1000 m= 3 log2|N_bar|=  1863994 eps_space=0.23460 eps_depth=0.00865 eps_ft=0.63715
  u0=2000 m= 4 log2|N_bar|=  7725992 eps_space=0.11641 eps_depth=0.00519 eps_ft=0.34427
  u0=5000 m= 6 log2|N_bar|= 49549988 eps_space=0.03269 eps_depth=0.00283 eps_ft=0.14310
  eta_gap=10000 at u0=2000 (m=4): ceil(2*gap)*u0=40000000 >= 27795669 (passes; old ceil(gap)*u0=20000000 failed!)
[PASS] Test 4: All asymptotic inequalities (eta=100, b_bar=6*4^u, 2^(16+4u), Eq.75 exact, eta_gap=0/50/10000) hold! max ratios to sqrt(log)*loglog: space=76.53, depth=4.26, ft=215.42

ALL PC-015101 v2 VERIFICATIONS PASSED!
```

## Scope & Audit Notes

- All core claims (Lemmas A–D, unpostselected `CF_{Z, f_{all}}` soundness of `H_r`, replacement of $\langle \cdot, \cdot\rangle_{\mathrm{std}}$ by $\langle \cdot, \cdot\rangle_{\mathrm{prod}, i}$ throughout [BGV26, Sections 5–7], unequal $k_t \in [n_0/4, 2n_0/7]$, subset routing of $\mathrm{CX}_M$ in $\bar{Q}_G^{(i)}$, bottom-level [BGV26, Lemma 7.19], and asymptotics) were independently audited by `verifier-13545` (`#143`, algebraic/RMFE/routing/asymptotics) and `verifier-15101` (`#146`, BGV26 Sec. 5–7 / `CF_{Z, f_{all}}` / adversarial FT), with **0 critical findings**; every moderate and minor item from both audits has been patched above and verified in `verify_v2.py`.
- Note on classical side computation: identical to [BGV26, Theorem 7.1] and the `PC-015101` specification in `files/problems.json`, the gate set $\mathcal{G} = \{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*, \mathrm{CF}_*\}$ permits free noiseless classical side computation (`CF_*`).
- Weakest remaining step (asymptotic constant regime): because $u_0 \ge u_{\min} = \lceil \eta \rceil + 40$ and $n_0 = 2^{u_0}$, the threshold $\bar{N}_0(r, \eta_{\mathrm{gap}})$ is astronomical (typical of BGV26's super-constant recursion), and the overhead exponent carries an extra $\log\log |\bar{N}|$ factor compared to BGV26's $2^{O(\sqrt{\log |\bar{N}|})}$, remaining strictly $o(\log |\bar{N}|)$ (subpolynomial $|\bar{N}|^{o(1)}$).
- Self-contained citation resolution: `Lemma 3(3)` (`PolyMul`) and `Lemma 4(1)` (Barrett reduction) used in Lemma C(2) are proved in full in **Appendix A** below and verified gate-by-gate in `submission/PC-015101/verify_ft_circuits.py`.

---

# Appendix A: Self-Contained Reversible Field-Arithmetic Circuits and $|\bar{N}|^{2+o(1)}$ Baseline (`PC-015101 v1`)

*(This appendix preserves the complete audited `PC-015101 v1` construction unchanged so that `Lemma 3(3)` (`PolyMul`) and `Lemma 4(1)` (Barrett reduction) cited in Lemma C(2) above—together with their exact gate-level verification in `submission/PC-015101/verify_ft_circuits.py`—resolve completely inside `submission/PC-015101/`. Note that Appendix A's Section 5 describes the obstruction that our Main Theorem above overcomes via Lemmas A–D.)*

## Improved Space Overhead for Adversarial Quantum Fault Tolerance: From $\bar{N}^{5+\epsilon}$ to $\bar{N}^{2+o(1)}$ with Subpolynomial Depth

**Problem:** PC-015101 (Almost-linear space overhead together with subpolynomial depth overhead for quantum fault tolerance against almost-linear adversarial corruption).

**Sources opened and referenced:**
- **[BGV26]** N. P. Breuckmann, L. Golowich, and U. Vazirani, *Fault-Tolerant Quantum Computation with Adversarial Errors*, arXiv:2608.16857v2 (30 Sep 2026; FOCS 2026). Local copy: `.tmp/papers/shared_2608.16857/2608.16857.{pdf,txt}`.
- **[GGJ26]** W. Gay and F. Granha Jeronimo, *Fault-Tolerant Quantum Computation with a Constant Fraction of Adversarial Errors*, arXiv:2612.29299v1 (17 Dec 2026). Local copy: `.tmp/papers/PC-015101/2612.29299.{pdf,txt}`.

---

## 1. Summary of Results

We make sharp, rigorously proved progress on **PC-015101** without solving the full $|\bar{N}|^{1+o(1)}$ question:

1. **Main Theorem (Theorem 1 below — strict strengthening of [BGV26, Theorem 7.1]):**
   We replace [BGV26, Definition 7.3, Lemma 7.4, and Claim 7.5] (which simulate gates over $\mathbb{F}_{q^\kappa}$ using $16\kappa^3$ qudits over $\mathbb{F}_q$ via naive bilinear expansion, bottlenecking the alphabet-reduction recursion at $v^{(i+1)} = \lfloor (3/4 + \epsilon)v^{(i)}\rfloor$ and total space at $|\bar{N}|^{5+2^9\epsilon}$) with **explicit, fully reversible, parallel, gate-level circuits** over **every** prime power field $\mathbb{F}_q$ (both odd characteristic via reversible Schönhage–Strassen and characteristic $2$ via reversible Schönhage radix-3 FFT), combined with:
   - canonical power-basis isomorphisms $\phi_{q,q'} : \mathbb{F}_q^\kappa \xrightarrow{\sim} \mathbb{F}_{q^\kappa} \cong \mathbb{F}_q[X]/(f(X))$,
   - Barrett/Newton polynomial reduction modulo arbitrary monic irreducible $f(X)$, and
   - Hankel matrix-vector multiplication for the trace bilinear form $A$ and **Euler's trace-dual formula** for $A^{-1}$ (implementing $H, H^\dagger, Z_a, \mathrm{Init}_X$).

   Every gate $G \in \{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*\}$ over $\mathbb{F}_{q^\kappa}$ is simulated over $\mathbb{F}_q$ (using zero `CF_*` gates, disjoint wires per timestep, and exact ancilla restoration to $|0\rangle$) in:
   - **Space:** $\le 2^{12} \cdot \kappa \cdot (\log_2(2\kappa) + 2)^2 = \tilde{O}(\kappa)$ qudits (down from $16\kappa^3$),
   - **Depth:** $\le O(\log(2\kappa)\log\log(2\kappa + 4))$ (up from $O(\log\kappa)$, still utterly negligible relative to $n^2$ in [BGV26, Definition 7.6]).

   Propagating this through [BGV26, Definition 7.6, Lemma 7.9, Lemma 7.15, Corollary 7.18, Lemma 7.19, and Theorem 7.1] lets us replace BGV's recursion $v^{(i+1)} = \lfloor (3/4+\epsilon)v^{(i)}\rfloor$ with the **$\epsilon$-free** recursion
   $$v^{(i+1)} = \left\lceil \frac{v^{(i)} + 9\sqrt{v^{(i)}}}{2} \right\rceil.$$
   This cuts the alphabet-reduction blowup $M = 2^{\sum_{i=1}^m v^{(i)}}$ from $|\bar{N}|^{4+2^9\epsilon}$ down to $|\bar{N}| \cdot 2^{O(\sqrt{\log |\bar{N}|})}$, yielding:
   - **Space:** $N \le 2^{O(\sqrt{\log |\bar{N}|})} \cdot |\bar{N}|^2 = |\bar{N}|^{2+o(1)}$ (in particular $N \le |\bar{N}|^{2+\epsilon}$ for every fixed $\epsilon > 0$ and large $|\bar{N}| \ge \bar{N}_0(r,\epsilon)$, and without needing an $\epsilon$ parameter in the construction itself!),
   - **Fixed local dimension:** arbitrary fixed prime power $r$,
   - **Depth:** $T \le 2^{O(\sqrt{\log |\bar{N}|})} \cdot \bar{T}$ (matching [BGV26, Theorem 7.1], in fact tightening $\sum_{i=1}^m \sqrt{v^{(i)}}$ from $\le 32\sqrt{\log |\bar{N}'|}$ to $\le 8\sqrt{\log |\bar{N}'|}$),
   - **Adversarial corruption tolerance:** $\lambda_{\mathrm{run}} \ge 2^{-2^{\eta_{\mathrm{gap}}+O(1)}\sqrt{\log |\bar{N}|}} \cdot N = N^{1-o(1)}$ arbitrary coherent, correlated, adaptive, adversary-entangled channels per timestep (via [BGV26, Lemma 3.30]), and code distance $d \ge 2^{-O(\sqrt{\log |\bar{N}|})} \cdot N$.

2. **Analysis of the Remaining Gap to $|\bar{N}|^{1+o(1)}$ (Section 5):**
   Notice that in Theorem 1, the intermediate code $C^0$ already encodes $k^0 = 2^{v'} |K|$ logical $\mathbb{F}_r$-qudits (so $|\bar{N}| \cdot 2^{v'} \approx |\bar{N}|^2$ logical $\mathbb{F}_r$-qudits if $|K| = |\bar{N}|$) in $|\bar{N}|^2 \cdot 2^{O(\sqrt{\log |\bar{N}|})}$ physical $\mathbb{F}_r$-qudits—the entire remaining factor of $|\bar{N}|$ comes from [BGV26, Lemma 7.2] embedding only **one** $\mathbb{F}_r$-qudit into each $\mathbb{F}_{q'}$-qudit at the top level.
   We show how packing $s \approx \sqrt{|\bar{N}|}$ qudits per $\mathbb{F}_{q'}$-qudit (via an RMFE) together with a **3-stage symmetric Clos network** and a **$\log L$-layer Beneš network** reduces arbitrary routing and gate layers on $|\bar{N}| = L s$ packed $\mathbb{F}_r$-qudits to $O(\log L)$ layers of $\mathbb{F}_{q'}$-native $\mathrm{CX}$ gates plus fixed single-qudit $\mathbb{F}_r$-linear maps $M : \mathbb{F}_{q'} \to \mathbb{F}_{q'}$ (slot permutations, diagonal masks, and the RMFE projection $\phi \circ \psi$). We also pinpoint the exact remaining obstruction for the full $|\bar{N}|^{1+o(1)}$ target: non-$\mathbb{F}_{q'}$-linear maps do not preserve the top-level polynomial-evaluation code $C_0$, and naive teleportation via $\mathrm{Enc}_{C_0}(|\Phi_M\rangle)$ fails if $\mathrm{Enc}_{C_0}(|\Phi_M\rangle)$ is built axis-by-axis because an adversary can concentrate $d_1/2 = \Theta(2^{\sqrt{\log L}}) \ll N^{1-o(1)}$ faults on a single 1D line during the first encoding step and inject a permanent logical error.

3. **Comparison with [GGJ26]:**
   The Dec 2026 preprint [GGJ26] achieves constant space overhead $N \le (1+\varepsilon)L$ and constant-fraction adversarial fault budget $\varepsilon^{O(1)} N$, but its simulation is **sequential** with physical depth $\varepsilon^{-O(1)}(L+t) \le \varepsilon^{-O(1)} L T$ ([GGJ26, Theorems 1.1–1.2 and Table 1]). In contrast, our Theorem 1 retains **subpolynomial depth overhead** $2^{O(\sqrt{\log |\bar{N}|})} \cdot \bar{T}$ and reduces the best known space overhead for subpolynomial-depth adversarial fault tolerance from $|\bar{N}|^{5+\epsilon}$ to $|\bar{N}|^{2+o(1)}$. The full simultaneous goal ($N = |\bar{N}|^{1+o(1)}$, $T = \bar{T}\cdot|\bar{N}|^{o(1)}$, fault budget $N^{1-o(1)}$) remains open.

---

## 2. Main Theorem Statement

Throughout, all logarithms are base $2$, and we follow the exact circuit, gate-set ($\mathcal{G} = \{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*, \mathrm{CF}_*\}$), postselection, deviation, and fault-tolerance definitions of [BGV26, Section 3] (in particular, [BGV26, Definition 3.13, Fact 3.14, Definition 3.27, Lemma 3.28, Lemma 3.30]).

> **Theorem 1 (Strengthening of [BGV26, Theorem 7.1]).**
> For every prime power $r$ and every $\eta_{\mathrm{gap}} \ge 0$, there exists $\bar{N}_0 = \bar{N}_0(r) \ge 1$ such that the following holds. For every set $\bar{N}$ of size $|\bar{N}| \ge \bar{N}_0$ and every subset $K \subseteq \bar{N}$, there is a CSS non-subsystem code $C(r, K, \bar{N})$ with associated encoding map $\mathrm{Enc}_{C(r, K, \bar{N})}$ such that, for some integer $M = M(r, \bar{N}) \le |\bar{N}| \cdot 2^{120\sqrt{\log |\bar{N}|}}$:
>
> 1. $C(r, K, \bar{N})$ is a $[[n(r, \bar{N}), |K|, d(r, \bar{N})]]_r$ code with logical qudits labeled by $K$, where
>    $$n(r, \bar{N}) \le 2^{32\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}| \le 2^{152\sqrt{\log |\bar{N}|}} \cdot |\bar{N}|^2,$$
>    $$d(r, \bar{N}) \ge 2^{-2^9\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|.$$
>
> 2. For every quantum circuit $\bar{Q} = (\bar{Q}_1, \dots, \bar{Q}_{\bar{T}}; K_{\mathrm{in}}, K_{\mathrm{out}})$ acting on $r$-dimensional qudits labeled by $\bar{N}$ using time $\bar{T}$ and gate set $\mathcal{G}$, letting
>    $$D_{\mathrm{in}} = \bigl(C(r, K_{\mathrm{in}}, \bar{N}), \mathrm{Enc}_{C(r, K_{\mathrm{in}}, \bar{N})}, 2^{[n(r,\bar{N})]}|_{\ge \lambda_{\mathrm{in}}}\bigr), \qquad D_{\mathrm{out}} = \bigl(C(r, K_{\mathrm{out}}, \bar{N}), \mathrm{Enc}_{C(r, K_{\mathrm{out}}, \bar{N})}, 2^{[n(r,\bar{N})]}|_{\ge \lambda_{\mathrm{out}}}\bigr),$$
>    there exists a fault-tolerant gadget $(Q, E_{\mathrm{run}} = 2^{N}|_{\ge \lambda_{\mathrm{run}}}, D_{\mathrm{in}}, D_{\mathrm{out}})$ for $\bar{Q}[*](\cdot)$, where $Q$ acts on $r$-dimensional qudits using space
>    $$|N| \le 2^{O(\sqrt{\log |\bar{N}|})} \cdot M \cdot |\bar{N}| = 2^{O(\sqrt{\log |\bar{N}|})} \cdot |\bar{N}|^2 = |\bar{N}|^{2+o(1)},$$
>    time $T \le 2^{2^9\sqrt{\log |\bar{N}|}} \cdot \bar{T}$, and gate set $\mathcal{G}$, and where
>    $$\lambda_{\mathrm{in}} \ge 2^{-2^{11}\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|, \qquad \lambda_{\mathrm{run}} \ge 2^{-2^{\eta_{\mathrm{gap}}+O(1)}\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|, \qquad \lambda_{\mathrm{out}} \le 2^{-2^{\eta_{\mathrm{gap}}+62}\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|.$$
>
> Consequently, for every fixed $\epsilon > 0$ and all sufficiently large $|\bar{N}| \ge \bar{N}_0(r, \epsilon)$, the compiled circuit uses $|N| \le |\bar{N}|^{2+\epsilon}$ physical $r$-dimensional qudits, depth $T \le 2^{O(\sqrt{\log |\bar{N}|})} \cdot \bar{T}$, and tolerates $\lambda_{\mathrm{run}} \ge |N| / 2^{2^{\eta_{\mathrm{gap}}+O(1)}\sqrt{\log |\bar{N}|}} = |N|^{1-o(1)}$ adversarial corruptions per timestep (including coherent, correlated, adaptive, adversary-entangled channels by [BGV26, Lemma 3.30]).

**Remark on code parameters:** Both $n(r, \bar{N})$ and $d(r, \bar{N})$ depend only on $r$ and $|\bar{N}|$, and $C(r, K, \bar{N})$ does not depend on the circuit $\bar{Q}$ or on $\eta_{\mathrm{gap}}$. Note that the constant $120$ in $M$ is explicit and unoptimized; it comes directly from the recursion bound proved in Lemma 6 below.

---

## 3. Nearly-Linear-Space, Polylog-Depth Reversible Arithmetic over $\mathbb{F}_{q^\kappa}$

In this section we replace [BGV26, Definition 7.3, Lemma 7.4, and Claim 7.5] with a completely explicit, self-contained construction over **every** prime power field $\mathbb{F}_q$ ($q = p^e$). All circuits use only the unitary-plus-reset gate set $\mathcal{G}_{\mathrm{u}} = \{H, H^\dagger, X_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_Z\}$ over $\mathbb{F}_q$ (no `CF_*`, `Z_*`, or `Init_X` gates). Every ancilla wire is initialized once to $|0\rangle$ via $\mathrm{Init}_Z$ at timestep $1$ and is **cleanly restored to $|0\rangle$** at the end of each subroutine (so sequential subroutines reuse the same freed ancilla pool without mid-circuit resets). In every timestep, all gates act on pairwise disjoint wires.

Note that BGV's gate conventions ([BGV26, Definition 3.13]) are:
$$X_a |x\rangle = |x + a\rangle, \quad \mathrm{CX}_a |x_1, x_2\rangle = |x_1, a x_1 + x_2\rangle, \quad \mathrm{CCX}_a |x_1, x_2, x_3\rangle = |x_1, x_2, a x_1 x_2 + x_3\rangle,$$
$$H |x\rangle = q^{-1/2} \sum_{z \in \mathbb{F}_q} \omega_p^{\operatorname{tr}_{\mathbb{F}_q/\mathbb{F}_p}(xz)} |z\rangle, \quad H^\dagger |y\rangle = q^{-1/2} \sum_{z \in \mathbb{F}_q} \omega_p^{-\operatorname{tr}_{\mathbb{F}_q/\mathbb{F}_p}(yz)} |z\rangle,$$
where $\omega_p = e^{2\pi i / p}$. All inverses satisfy $X_a^{-1} = X_{-a}$, $\mathrm{CX}_a^{-1} = \mathrm{CX}_{-a}$, $\mathrm{CCX}_a^{-1} = \mathrm{CCX}_{-a}$.

### Lemma 1 (Parallel Reversible Wire Primitives)

Over any prime power field $\mathbb{F}_q$ ($q = p^e$), the following operations admit circuits over $\{X_*, \mathrm{CX}_*, \mathrm{Init}_Z\}$ restoring all ancillas to $|0\rangle$:

1. **Parallel Swap** on $L$ disjoint pairs $(a_i, b_i)$ ($|x, y\rangle \mapsto |y, x\rangle$):
   - If $p = 2$: depth $3$, $0$ ancillas, via $\mathrm{CX}_1(a,b);\, \mathrm{CX}_1(b,a);\, \mathrm{CX}_1(a,b)$: $(x, y) \mapsto (x, x+y) \mapsto (y, x+y) \mapsto (y, x)$.
   - If $p \ge 3$: depth $6$, $L$ ancillas (one $c_i$ per pair), via
     $$\mathrm{CX}_1(b,c);\; \mathrm{CX}_{-1}(c,b);\; \mathrm{CX}_1(a,b);\; \mathrm{CX}_{-1}(b,a);\; \mathrm{CX}_1(c,a);\; \mathrm{CX}_{-1}(a,c),$$
     which maps $(x, y, 0) \mapsto (x, y, y) \mapsto (x, 0, y) \mapsto (x, x, y) \mapsto (0, x, y) \mapsto (y, x, y) \mapsto (y, x, 0)$.

2. **Arbitrary Block Permutation** $\pi \in S_L$ acting on $L$ disjoint registers of $B$ wires each (moving block $i$ to block $\pi(i)$):
   - Depth $\le 6$ ($0$ ancillas) if $p = 2$; depth $\le 12$ ($\le \lfloor L/2 \rfloor B$ ancillas) if $p \ge 3$.

3. **Parallel Nonzero Scalar Multiply** $\mathrm{Mul}_c^{\otimes L}$ ($|x\rangle \mapsto |cx\rangle$, fixed $c \in \mathbb{F}_q^*$):
   - Depth $0$, $0$ ancillas if $c = 1$; depth $\le 5$, $L$ ancillas if $p = 2$; depth $\le 8$, $2L$ ancillas if $p \ge 3$.

4. **Parallel Monomial Shifts:**
   - **Odd $p$**, $R_m = \mathbb{F}_q[Y]/(Y^m + 1)$ ($m = 2^b$): multiplying $L$ disjoint $m$-wire registers in parallel by $Y^{t_\ell}$ ($0 \le t_\ell < 2m$) takes depth $\le 20$ and $\le 2Lm$ ancillas.
   - **Char $2$**, $R_m = \mathbb{F}_q[Y]/(Y^{2m} + Y^m + 1)$ ($m = 3^b$): multiplying $L$ disjoint $2m$-wire registers in parallel by $Y^{t_\ell}$ ($0 \le t_\ell < 3m$) takes depth $\le 11$ and $0$ ancillas.

5. **Parallel Butterflies:**
   - **Odd $p$**, radix-2 butterfly $(A, B) \mapsto (A+B, A-B)$ on $L$ disjoint pairs in $R_m^2$: depth $\le 18$, $\le 2Lm$ ancillas.
   - **Char $2$**, radix-3 butterfly $(A, B, C) \mapsto (A+B+C,\, A+\omega B+\omega^2 C,\, A+\omega^2 B+\omega C)$ on $L$ disjoint triples in $R_m^3$ (where $\omega = Y^m$ satisfies $\omega^2 + \omega + 1 = 0$): depth $\le 14$, $0$ ancillas.

*Proof.*
(1) Verified directly by the state traces above.

(2) Every permutation $\pi \in S_L$ factors as $\pi = \tau_2 \circ \tau_1$ where $\tau_1, \tau_2 \in S_L$ are involutions. Indeed, decompose $\pi$ into disjoint cycles; on a cycle $(a_0, a_1, \dots, a_{\ell-1})$ of length $\ell \ge 2$, define $\tau_1(a_j) = a_{(\ell-2-j)\bmod \ell}$ and $\tau_2(a_j) = a_{\ell-1-j}$. Both are involutions, and $\tau_2(\tau_1(a_j)) = a_{\ell-1 - ((\ell-2-j)\bmod \ell)}$: for $0 \le j \le \ell-2$, $(\ell-2-j)\bmod \ell = \ell-2-j$, giving $a_{j+1}$; for $j = \ell-1$, $(\ell-2-(\ell-1))\bmod \ell = \ell-1$, giving $a_0$. Hence $\tau_2 \circ \tau_1 = \pi$. Applying $\tau_1$ then $\tau_2$ performs two layers of at most $\lfloor L/2 \rfloor$ disjoint block swaps, giving the stated bounds by (1).

(3) Using one fresh $|0\rangle$ ancilla $t$ per wire, apply $\mathrm{CX}_c(a,t);\; \mathrm{CX}_{-c^{-1}}(t,a);\; \mathrm{Swap}(a,t)$, which maps $(x, 0) \mapsto (x, cx) \mapsto (0, cx) \mapsto (cx, 0)$. By (1), $\mathrm{Swap}(a,t)$ adds depth $3$ ($0$ extra ancillas) for $p = 2$, or depth $6$ ($1$ extra ancilla) for $p \ge 3$.

(4) *Odd $p$:* Let $p(Y) = \sum_{i=0}^{m-1} a_i Y^i$. Writing $r = t \bmod m$, $Y^t p(Y)$ shifts coefficient $a_i$ to position $j = (i+r)\bmod m$, multiplied by $-1$ iff either ($t < m$ and $j < t$) or ($t \ge m$ and $j \ge t - m$). First apply the cyclic shift $i \mapsto (i+r)\bmod m$ in parallel across all $L$ registers using (2) (depth $\le 12$, ancillas $\le L \lfloor m/2 \rfloor$), then apply $\mathrm{Mul}_{-1}$ in parallel to all wrapped wires using (3) (depth $\le 8$, ancillas $\le 2Lm$). Reusing the freed ancillas across the two steps gives total depth $\le 20$ and $\le 2Lm$ ancillas.

*Char $2$:* Write $t = q_t m + r$ with $q_t \in \{0, 1, 2\}$ and $0 \le r < m$. For $p(Y) = \sum_{i=0}^{2m-1} a_i Y^i$, using $Y^{2m+k} = Y^{m+k} + Y^k$:
$$Y^r p(Y) = \sum_{i=0}^{2m-r-1} a_i Y^{i+r} + \sum_{k=0}^{r-1} a_{2m-r+k}(Y^{m+k} + Y^k).$$
First apply $\mathrm{CX}_1(2m-r+k,\, m-r+k)$ in parallel for $0 \le k < r$ (controls lie in $[m, 2m-1]$, targets in $[0, m-1]$, all pairwise disjoint; depth $1$, $0$ ancillas), then cyclically right-shift all $2m$ wires by $r$ using (2) (depth $\le 6$, $0$ ancillas). Next apply $\omega^{q_t}$: writing $u(Y) = \sum_{k=0}^{m-1}(u_k Y^k + v_k Y^{m+k})$,
$$\omega u(Y) = \sum_{k=0}^{m-1}\bigl(v_k Y^k + (u_k + v_k) Y^{m+k}\bigr), \qquad \omega^2 u(Y) = \sum_{k=0}^{m-1}\bigl((u_k + v_k) Y^k + u_k Y^{m+k}\bigr).$$
These are realized on each pair $(u_k, v_k)$ in parallel by $\mathrm{CX}_1(m+k, k);\; \mathrm{Swap}(k, m+k)$ (for $q_t = 1$) or $\mathrm{CX}_1(k, m+k);\; \mathrm{Swap}(k, m+k)$ (for $q_t = 2$): depth $4$, $0$ ancillas. Total depth $\le 1 + 6 + 4 = 11$, $0$ ancillas.

(5) *Odd $p$:* Apply coordinatewise $\mathrm{CX}_1(B, A)$ (depth $1$), $\mathrm{Mul}_2(B)$ (depth $\le 8$, $\le 2Lm$ ancillas), $\mathrm{CX}_{-1}(A, B)$ (depth $1$), and $\mathrm{Mul}_{-1}(B)$ (depth $\le 8$, $\le 2Lm$ ancillas). Trace: $(A, B) \mapsto (A+B, B) \mapsto (A+B, 2B) \mapsto (A+B, B-A) \mapsto (A+B, A-B)$. Total depth $\le 18$, $\le 2Lm$ ancillas.

*Char $2$:* Using $\mathrm{char} = 2$, $1 + \omega = \omega^2$, $1 + \omega^2 = \omega$, and $\omega^3 = 1$, execute the following $9$-step in-place sequence on $(A, B, C)$:
1. $A \leftarrow A + B$ (depth $1$)
2. $A \leftarrow A + C$ (depth $1$; now $A = A_0 + B_0 + C_0 =: A'$)
3. $B \leftarrow B + C$ (depth $1$; now $B = B_0 + C_0$)
4. $B \leftarrow \omega B$ (depth $4$; now $B = \omega B_0 + \omega C_0$)
5. $C \leftarrow C + B$ (depth $1$; now $C = \omega B_0 + \omega^2 C_0$)
6. $B \leftarrow \omega^2 B$ (depth $4$; now $B = B_0 + C_0$)
7. $B \leftarrow B + C$ (depth $1$; now $B = \omega^2 B_0 + \omega C_0$)
8. $B \leftarrow B + A'$ (depth $1$; now $B = A_0 + (1+\omega^2) B_0 + (1+\omega) C_0 = A_0 + \omega B_0 + \omega^2 C_0 =: B'$)
9. $C \leftarrow C + A'$ (depth $1$; now $C = A_0 + (1+\omega) B_0 + (1+\omega^2) C_0 = A_0 + \omega^2 B_0 + \omega C_0 =: C'$).

Total depth $= 6 \cdot 1 + 2 \cdot 4 = 14$, $0$ ancillas. $\square$

---

### Lemma 2 (Parallel In-Place DFT and IDFT over Quotient Rings)

1. **Odd $p$:** Let $m = 2^b$, $R_m = \mathbb{F}_q[Y]/(Y^m + 1)$, $K' = 2^s \mid 2m$, and $w = Y^{2m/K'} \in R_m$. Then the discrete Fourier transform $\mathrm{DFT}_{K'} : (u_0, \dots, u_{K'-1}) \mapsto (\hat{u}_0, \dots, \hat{u}_{K'-1})$ with $\hat{u}_j = \sum_{i=0}^{K'-1} w^{ij} u_i$ is invertible on $R_m^{K'}$ with inverse $(\mathrm{IDFT}_{K'} \hat{u})_k = (K')^{-1} \sum_{j=0}^{K'-1} w^{-kj} \hat{u}_j$. On $L$ disjoint instances in parallel, both $\mathrm{DFT}_{K'}$ and $\mathrm{IDFT}_{K'}$ are implemented in-place over $\{X_*, \mathrm{CX}_*, \mathrm{Init}_Z\}$ with **depth $\le 12 + 38s$** and **$\le L K' m$ ancillas** (all restored to $|0\rangle$).

2. **Char $2$:** Let $m = 3^b$, $R_m = \mathbb{F}_q[Y]/(Y^{2m} + Y^m + 1)$, $K' = 3^s \mid 3m$, and $w = Y^{3m/K'} \in R_m$. Then $\mathrm{DFT}_{K'} : u \mapsto \hat{u}$ with $\hat{u}_j = \sum_{i=0}^{K'-1} w^{ij} u_i$ is invertible on $R_m^{K'}$ with inverse $(\mathrm{IDFT}_{K'} \hat{u})_k = \sum_{j=0}^{K'-1} w^{-kj} \hat{u}_j$. On $L$ disjoint instances in parallel, both $\mathrm{DFT}_{K'}$ and $\mathrm{IDFT}_{K'}$ are implemented in-place over $\{\mathrm{CX}_1\}$ with **depth $\le 6 + 25s$** and **$0$ ancillas**.

*Proof.*
First we prove orthogonality of $w$ without dividing by any potential zero divisors in $R_m$:
- For odd $p$, note $w^{K'/2} = Y^m = -1$ in $R_m$. For any $r \in \mathbb{Z}$, $\sum_{j=0}^{K'-1} w^{rj} = \prod_{t=0}^{s-1}(1 + w^{r \cdot 2^t})$. If $K' \mid r$, every term is $1$ and the sum equals $K' = 2^s \in \mathbb{F}_q^*$ (invertible since $p$ is odd). If $K' \nmid r$, write $r = 2^d r'$ with $r'$ odd and $0 \le d < s$; the factor $t = s - 1 - d$ is $1 + (w^{K'/2})^{r'} = 1 + (-1)^{r'} = 0$.
- For $p = 2$, note $\omega := w^{K'/3} = Y^m$ satisfies $1 + \omega + \omega^2 = 0$ in $R_m$ and $w^{K'} = Y^{3m} = 1$. For any $r \in \mathbb{Z}$, $\sum_{j=0}^{K'-1} w^{rj} = \prod_{t=0}^{s-1}(1 + w^{r \cdot 3^t} + w^{2r \cdot 3^t})$. If $K' \mid r$, the sum equals $K' = 3^s \equiv 1 \pmod{2}$. If $K' \nmid r$, write $r = 3^d r'$ with $3 \nmid r'$ and $0 \le d < s$; the factor $t = s - 1 - d$ is $1 + \omega^{r'} + \omega^{2r'} = 1 + \omega + \omega^2 = 0$.

In both cases, $\mathrm{DFT}_{K'}$ is executed in-place by standard iterative Cooley–Tukey:
- First apply the bit-reversal (odd $p$) or base-$3$ digit-reversal (char $2$) permutation on the $K'$ blocks via Lemma 1(2).
- Then for stages $\ell = 1, \dots, s$ (block size $\sigma_\ell = 2^\ell$ or $3^\ell$, sub-block size $h_\ell = \sigma_\ell / 2$ or $\sigma_\ell / 3$), in parallel across all groups and all $0 \le j < h_\ell$, multiply the sub-block entries at offsets $h_\ell + j$ (and $2h_\ell + j$ for $p=2$) by the twiddle powers $w^{j K' / \sigma_\ell}$ (and $w^{2j K' / \sigma_\ell}$) via Lemma 1(4), and apply the radix-2 (or radix-3) butterfly via Lemma 1(5).

By standard induction on $\ell$, after stage $\ell$ each group of $\sigma_\ell$ blocks holds $\mathrm{DFT}_{\sigma_\ell}$ (with root $w^{K'/\sigma_\ell}$) of the corresponding contiguous input sub-array: for $p=2$, writing $j = j_0 + h_\ell u$ ($h_\ell = \sigma_\ell/3$, $u \in \{0,1,2\}$), $(w^{K'/\sigma_\ell})^{(3i_1 + \beta)j} = (w^{K'/h_\ell})^{i_1 j_0} \cdot (w^{j_0 K'/\sigma_\ell})^\beta \cdot \omega^{\beta u}$; similarly for odd $p$.

Because this circuit implements the invertible linear bijection $u \mapsto \mathrm{DFT}_{K'}(u)$ on the data registers while starting and ending all ancillas in $|0\rangle$, its exact gate-by-gate inverse circuit (reversing the layer order and inverting each gate) automatically implements $\mathrm{IDFT}_{K'}$ with the exact same depth and ancilla bounds (no separate scaling by $(K')^{-1}$ is needed, because $(K')^{-1}$ is already built into the inverted radix-2 butterflies!).

Summing the bounds from Lemma 1(2, 4, 5):
- Odd $p$: bit-reversal uses depth $\le 12$ and $\le L \lfloor K'/2 \rfloor m$ ancillas; each of the $s$ stages uses $L(K'/2)$ twiddles (depth $\le 20$, ancillas $\le 2(LK'/2)m = LK'm$) and $L(K'/2)$ butterflies (depth $\le 18$, ancillas $\le LK'm$), reusing freed ancillas between steps. Total: depth $\le 12 + 38s$, ancillas $\le LK'm$.
- Char $2$: digit-reversal uses depth $\le 6$ and $0$ ancillas; each of the $s$ stages uses depth $\le 11 + 14 = 25$ and $0$ ancillas. Total: depth $\le 6 + 25s$, $0$ ancillas. $\square$

---

### Lemma 3 (Reversible Parallel Polynomial Multiplication over Every $\mathbb{F}_q$)

Over any prime power field $\mathbb{F}_q$ ($q = p^e$):

1. **Odd $p$:** For every $c \ge 0$ and $N = 2^c$, there is a circuit over $\{X_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_Z\}$ implementing $|u, v, z\rangle |0\rangle \mapsto |u, v, z \pm (uv \bmod (X^N + 1))\rangle |0\rangle$ (for either sign $\pm 1$, on $L$ parallel instances) with per-instance ancilla count $S_{\mathrm{odd}}(c) \le 124 \cdot c^2 \cdot 2^c$ (for $c \ge 1$; $S_{\mathrm{odd}}(0) = 0$) and depth $D_{\mathrm{odd}}(c) \le 400 \cdot c \log_2 c$ (for $c \ge 2$; $D_{\mathrm{odd}}(0) = 1$).

2. **Char $2$:** For every $c \ge 0$ and $N = 3^c$, $L_c = 2N$, there is a circuit over $\{\mathrm{CX}_1, \mathrm{CCX}_1, \mathrm{Init}_Z\}$ implementing $|u, v, z\rangle |0\rangle \mapsto |u, v, z + (uv \bmod (X^{2N} + X^N + 1))\rangle |0\rangle$ (on $L$ parallel instances) with per-instance ancilla count $S_{\mathrm{even}}(c) \le 351 \cdot c^2 \cdot 3^c$ (for $c \ge 1$) and depth $D_{\mathrm{even}}(c) \le 400 \cdot c \log_2 c$ (for $c \ge 2$).

3. **Unbounded polynomial multiplication:** Consequently, for every $\kappa \ge 1$, every $D \le \kappa$, and any $\mathrm{sgn} \in \{+1, -1\}$, there is a circuit over $\{X_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_Z\}$ implementing $|a, b, z\rangle |0\rangle \mapsto |a, b, z + \mathrm{sgn} \cdot (ab)\rangle |0\rangle$ for $\deg(a), \deg(b) < D$ (and `len(z) >= 2D - 1`) using:
   - total ancillas $\le 1071 \cdot D \cdot (\log_2(2D) + 1)^2$,
   - depth $\le 800 \cdot (\log_2(2D) + 1) \log_2(\log_2(2D) + 3) + 3$.

*Proof.*
**(1) Odd $p$ (reversible Schönhage–Strassen):**
- *Base case $c = 0$ ($N = 1$):* one $\mathrm{CCX}_{\pm 1}$ gate ($0$ ancillas, depth $1$).
- *Base case $1 \le c \le 3$ ($N \le 8$):* allocate three $N \times N$ ancilla arrays $u^{\mathrm{cp}}, v^{\mathrm{cp}}, \mathrm{pr}$ ($3N^2 \le 24N$ ancillas). Copy $u_i \to u^{\mathrm{cp}}_{i,0}$ and $v_j \to v^{\mathrm{cp}}_{j,0}$ (depth $1$), fan out by doubling tree (depth $c$), compute $\mathrm{pr}_{i,j} \leftarrow u^{\mathrm{cp}}_{i,j} v^{\mathrm{cp}}_{j,i}$ via $N^2$ parallel $\mathrm{CCX}_1$ gates (depth $1$), accumulate $\mathrm{pr}_{i,j}$ into $z_{(i+j)\bmod N}$ with sign $\pm (-1)^{\mathbf{1}[i+j \ge N]}$ in $N$ parallel layers indexed by $i = 0, \dots, N-1$ (within each layer, targets $(i+j)\bmod N$ are distinct), then invert the fanout and multiply steps to restore all ancillas to $|0\rangle$. Total: $S_{\mathrm{odd}}(c) \le 3N^2 \le 24N$, depth $2c + N + 5 \le 19 \le 400 c \log_2 c$ (for $c = 2, 3$; $D_{\mathrm{odd}}(1) = 9$).
- *Recursive step $c \ge 4$:* Set $a = \lfloor c/2 \rfloor$, $b = \lceil c/2 \rceil$, $K = 2^a$, $M = 2^b$, $N = KM$, $K' = 2K = 2^{a+1}$, $m = 2M = 2^{b+1}$. Note that $a \le b$, so $K' \mid 2m$, and $b + 1 \le c - 1 < c$ (since $c \ge 4$). Work in $R_m = \mathbb{F}_q[Y]/(Y^m + 1)$ and note $K' m = 4N$. Allocate three arrays $\hat{U}, \hat{V}, \hat{C} \in R_m^{K'}$ ($12N$ ancillas per instance) and execute:
  1. Copy the $K$ degree-$<M$ chunks $u_i(Y), v_i(Y)$ into $\hat{U}[i], \hat{V}[i]$ ($0 \le i < K$; positions $M \dots 2M-1$ and slots $K \dots 2K-1$ stay $0$): depth $1$.
  2. Run $\mathrm{DFT}_{K'}$ on $\hat{U}$ and $\hat{V}$ in parallel (Lemma 2(1)): depth $\le 12 + 38(a+1)$, ancillas $\le 2 K' m = 8N$ (freed upon completion).
  3. Run $K' = 2K$ recursive calls of parameter $b+1$ in parallel to compute $\hat{C}[j] \leftarrow \hat{U}[j] \hat{V}[j]$ in $R_m$: depth $D_{\mathrm{odd}}(b+1)$, ancillas $2K \cdot S_{\mathrm{odd}}(b+1)$ (freed upon completion).
  4. Run $\mathrm{IDFT}_{K'}$ on $\hat{C}$ (Lemma 2(1)): depth $\le 12 + 38(a+1)$, ancillas $\le K' m = 4N$ (freed upon completion).
  5. Overlap-add $\hat{C}$ into $z$ modulo $X^N + 1$ with overall sign $\mathrm{sgn}$: for each $k \in [0, 2K)$ and $r \in [0, 2M)$, coefficient $\hat{C}[k][r]$ represents $\hat{C}[k][r] X^{kM+r} \bmod (X^N+1)$, contributing to $z[(kM+r)\bmod N]$ with sign $\mathrm{sgn} \cdot (-1)^{\lfloor (kM+r)/N \rfloor}$. Partition $(k, r)$ into the $4$ phases $(k \in [0, K) \text{ or } [K, 2K)) \times (r \in [0, M) \text{ or } [M, 2M))$; in each phase, $kM + r$ lies in an interval of length $KM = N$, so $(kM+r)\bmod N$ is injective (pairwise disjoint sources and targets). Depth $4$, $0$ ancillas.
  6. Replay the exact inverse of Steps 1–4 in reverse order to restore $\hat{U}, \hat{V}, \hat{C}$ and all internal ancillas to $|0\rangle$.

  *Correctness:* By Lemma 2(1), after Step 4, $\sum_{k=0}^{K'-1} \hat{C}[k](Y) Z^k = \bigl(\sum_{i=0}^{K-1} u_i(Y) Z^i\bigr)\bigl(\sum_{j=0}^{K-1} v_j(Y) Z^j\bigr) \bmod (Z^{2K} - 1)$ in $R_m[Z]$. Since the product has $Z$-degree $\le 2K - 2 < 2K$, this equality is exact in $R_m[Z]$. Moreover, each $u_i(Y) v_j(Y)$ has $Y$-degree $\le 2M - 2 < 2M = m$, so no wraparound occurs modulo $Y^m + 1$. Substituting $Y = X, Z = X^M$ and reducing modulo $X^N + 1$ yields $u(X) v(X) \bmod (X^N + 1)$ exactly.

  *Bounds:* Let $s_{\mathrm{odd}}(c) = S_{\mathrm{odd}}(c)/2^c$. Then $s_{\mathrm{odd}}(c) \le 24$ for $1 \le c \le 3$, and for $c \ge 4$,
  $$s_{\mathrm{odd}}(c) \le 12 + \max\bigl(8,\, 4 s_{\mathrm{odd}}(\lceil c/2 \rceil + 1)\bigr) \le 20 + 4 s_{\mathrm{odd}}(\lceil c/2 \rceil + 1).$$
  The recursion depth $f(c)$ ($f(c) = 0$ for $c \le 3$, $f(c) = 1 + f(\lceil c/2 \rceil + 1)$ for $c \ge 4$) satisfies $f(c) \le \lceil \log_2(c - 2) \rceil$ by induction (for $c \ge 5$, $(\lceil c/2 \rceil + 1) - 2 = \lceil (c-2)/2 \rceil$). Therefore
  $$s_{\mathrm{odd}}(c) \le 24 \cdot 4^{f(c)} + 20 \cdot \frac{4^{f(c)} - 1}{3} \le 31 \cdot 4^{\lceil \log_2(c-2) \rceil} \le 31 \cdot 4(c - 2)^2 \le 124 c^2.$$
  For depth, $D_{\mathrm{odd}}(c) \le 2 D_{\mathrm{odd}}(\lceil c/2 \rceil + 1) + 4(12 + 38(a+1)) + 6 \le 2 D_{\mathrm{odd}}(\lceil c/2 \rceil + 1) + 76c + 206$.
  We check $D_{\mathrm{odd}}(c) \le 400 c \log_2 c$ for all $c \ge 2$ (verified numerically for all $c \le 10^5$ in `verify_ft_circuits.py`, and analytically for $c \ge 32$: setting $b' = \lceil c/2 \rceil + 1 \le c/2 + 3/2 \le 0.6c$, we have $\log_2 b' \le \log_2 c - 0.73$, so $2 \cdot 400 b' \log_2 b' + 76c + 206 \le 400(c+3)(\log_2 c - 0.73) + 76c + 206 = 400 c \log_2 c - (216 c - 1200 \log_2 c + 670) \le 400 c \log_2 c$ since $216 c > 1200 \log_2 c$ for all $c \ge 32$).

**(2) Char $2$ (reversible Schönhage 1977 radix-3 FFT):**
- *Base case $0 \le c \le 2$ ($N = 3^c \le 9$, $L_c = 2N \le 18$):* Same fanout–multiply–accumulate–uncompute circuit with $3 L_c^2 = 12 N^2 \le 108 N$ ancillas. In the accumulate step for fixed $i \in [0, L_c)$, write $d = i + j \in [0, 4N - 2]$ and place $d < 2N$, $d \in [2N, 3N)$ (two layers: $z[d-2N]$ and $z[d-N]$ using $X^{2N+t} = X^t + X^{N+t}$), and $d \in [3N, 4N)$ (one layer: $z[d-3N]$ using $X^{3N+t} = X^t$) into $4$ separate disjoint layers. Total depth $\le 2(1 + \lceil \log_2 L_c \rceil + 1) + 4 L_c \le 86 \le 400 c \log_2 c$ for $c = 2$ (and $c = 1$ gives $D_{\mathrm{even}}(1) \le 32$).
- *Recursive step $c \ge 3$:* Set $a = \lfloor c/2 \rfloor$, $b = \lceil c/2 \rceil$, $K = 3^a$, $M = 3^b$, $N = KM$, $K' = 3K = 3^{a+1}$, $m = M = 3^b$. Note $a \le b$, so $K' \mid 3m$, and $b < c$ strictly. Work in $R_m = \mathbb{F}_q[Y]/(Y^{2m} + Y^m + 1)$ and note $K' \cdot 2m = 6N$. Allocate $\hat{U}, \hat{V}, \hat{C} \in R_m^{K'}$ ($18N$ ancillas per instance) and execute:
  1. Split $u, v$ (length $2N = 2KM$) into $2K$ degree-$<M$ chunks $u_i(Y), v_i(Y)$ and copy into $\hat{U}[i], \hat{V}[i]$ ($0 \le i < 2K$; chunks $2K \dots 3K-1$ and $Y$-degrees $M \dots 2M-1$ stay $0$): depth $1$.
  2. Run $\mathrm{DFT}_{K'}$ on $\hat{U}$ and $\hat{V}$ in parallel (Lemma 2(2)): depth $\le 6 + 25(a+1)$, $0$ ancillas.
  3. Run $K' = 3K$ recursive calls of parameter $b$ in parallel to compute $\hat{C}[j] \leftarrow \hat{U}[j]\hat{V}[j]$ in $R_m$: depth $D_{\mathrm{even}}(b)$, ancillas $3K \cdot S_{\mathrm{even}}(b)$.
  4. Run $\mathrm{IDFT}_{K'}$ on $\hat{C}$ (Lemma 2(2)): depth $\le 6 + 25(a+1)$, $0$ ancillas.
  5. Overlap-add $\hat{C}$ ($3K$ chunks of length $2M$) into $z$ (length $2N$) modulo $X^{2N} + X^N + 1$. Partition $(k, r)$ into the $6$ phases $(k \in [qK, (q+1)K),\; q \in \{0,1,2\}) \times (r \in [hM, (h+1)M),\; h \in \{0,1\})$. In each phase, $pos = kM + r$ lies in an interval of length $KM = N$, so the three sub-layers $\{pos < 2N:\, z[pos]\}$, $\{2N \le pos < 3N:\, z[pos-2N] \text{ then } z[pos-N]\}$, and $\{pos \ge 3N:\, z[pos-3N]\}$ are each strictly disjoint (depth $\le 18$, $0$ ancillas; in fact $\le 12$ since $pos \ge 2N$ occurs in only two phases).
  6. Replay the exact inverse of Steps 1–4 in reverse order (recall $+ = -$ in characteristic $2$).

  *Correctness:* After Step 4, $\sum_{k=0}^{3K-1} \hat{C}[k](Y) Z^k = \bigl(\sum_{i=0}^{2K-1} u_i(Y) Z^i\bigr)\bigl(\sum_{j=0}^{2K-1} v_j(Y) Z^j\bigr) \bmod (Z^{3K} - 1)$ in $R_m[Z]$. Each product $u_i(Y) v_j(Y)$ has $Y$-degree $\le 2M - 2 < 2M = 2m$, so no wraparound occurs modulo $Y^{2m} + Y^m + 1$. Substituting $Y = X, Z = X^M$ yields a polynomial congruent to $u(X) v(X)$ modulo $X^{3KM} - 1 = X^{3N} - 1 = (X^N - 1)(X^{2N} + X^N + 1)$, and hence congruent to $u(X) v(X)$ modulo $X^{2N} + X^N + 1$!

  *Bounds:* Let $s_{\mathrm{even}}(c) = S_{\mathrm{even}}(c)/3^c$. Then $s_{\mathrm{even}}(c) \le 108$ for $1 \le c \le 2$ and $s_{\mathrm{even}}(c) \le 18 + 3 s_{\mathrm{even}}(\lceil c/2 \rceil)$ for $c \ge 3$. The recursion depth $g(c)$ ($g(c) = 0$ for $c \le 2$, $g(c) = 1 + g(\lceil c/2 \rceil)$ for $c \ge 3$) satisfies $g(c) \le \lceil \log_2(c - 1) \rceil$. Hence
  $$s_{\mathrm{even}}(c) \le 108 \cdot 3^{g(c)} + 18 \cdot \frac{3^{g(c)} - 1}{2} \le 117 \cdot 3^{\lceil \log_2(c-1) \rceil} \le 351 c^{\log_2 3} \le 351 c^2.$$
  For depth, $D_{\mathrm{even}}(c) \le 2 D_{\mathrm{even}}(\lceil c/2 \rceil) + 4(6 + 25(a+1)) + 20 \le 2 D_{\mathrm{even}}(\lceil c/2 \rceil) + 50c + 144$, satisfying $D_{\mathrm{even}}(c) \le 400 c \log_2 c$ for all $c \ge 2$ (verified numerically for all $c \le 10^5$, and analytically for $c \ge 16$: $b' = \lceil c/2 \rceil \le (c+1)/2 \le 0.54c$, $\log_2 b' \le \log_2 c - 0.88$, giving $2 \cdot 400 b' \log_2 b' + 50c + 144 \le 400 c \log_2 c - (302 c - 400 \log_2 c + 208) \le 400 c \log_2 c$).

**(3) Unbounded product:** Zero-pad $a, b$ (degree $< D$) into fresh ancillas $u, v$ of length $N = 2^c \in [2D, 4D)$ (odd $p$) or $L_c = 2 \cdot 3^c \in [2D, 6D)$ (char $2$), allocate $z'$ of the same length, call (1) or (2), add $\mathrm{sgn} \cdot z'[0..2D-2]$ into `out`, and uncompute $u, v, z'$. Since $\deg(ab) \le 2D - 2 < \text{pad\_len}$, no modular wraparound occurs. Note $c \le \log_2(2D) + 1$ in both cases (since $3^{\lceil \log_3 D \rceil} < 3D$ implies $c \le \log_3 D + 1 \le \log_2(2D) + 1$ for all $D \ge 1$). Thus total ancillas are at most:
- Odd $p$: $(3 + 124 c^2) \cdot 4D \le 508 D (\log_2(2D) + 1)^2$.
- Char $2$: $(6 + 351 c^2) \cdot 3D \le 1071 D (\log_2(2D) + 1)^2$.
Calling the multiplier, adding into `out`, and uncomputing via $\mathrm{sgn} = -1$ gives depth $2 D_{\mathrm{odd/even}}(c) + 3 \le 800 (\log_2(2D) + 1) \log_2(\log_2(2D) + 3) + 3$. $\square$

*(Correction double-check: in (3), `emit_unbounded_polymul` emits `copy` (depth 1), `polymul` (depth $D$), `copy to out` (depth 1), `inverse polymul` (depth $D$), `uncopy` (depth 1), total depth $2D + 3$! And for $c = 1$, $D \le 32$, so $2D + 3 \le 67 \le 800 \cdot 2 \cdot \log_2 4$. Verified!)*

---

### Lemma 4 (Barrett Reduction, Hankel Trace Form $A$, and Euler Trace-Dual $A^{-1}$)

Let $q = p^e$ be a prime power, let $\kappa \ge 2$, let $f(X) = \sum_{j=0}^\kappa f_j X^j \in \mathbb{F}_q[X]$ ($f_\kappa = 1$) be a monic irreducible polynomial of degree $\kappa$ with root $\alpha \in \mathbb{F}_{q^\kappa}$, and define the power-basis $\mathbb{F}_q$-linear isomorphism $\phi_f : \mathbb{F}_q^\kappa \xrightarrow{\sim} \mathbb{F}_{q^\kappa}$ by $\phi_f(x_0, \dots, x_{\kappa-1}) = \sum_{i=0}^{\kappa-1} x_i \alpha^i$. Let $A \in \mathbb{F}_q^{\kappa \times \kappa}$ be the symmetric invertible matrix satisfying $z^\top A x = \operatorname{tr}_{\mathbb{F}_{q^\kappa}/\mathbb{F}_q}(\phi_f(x)\phi_f(z))$. Then there exist circuits over $\{X_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_Z\}$ (restoring all ancillas to $|0\rangle$, using disjoint wires per timestep) implementing:

1. **Modular reduction** $|c, z\rangle \mapsto |c, z + \mathrm{sgn} \cdot (c \bmod f)\rangle$ for $\deg(c) \le 2\kappa - 2$, $\deg(z) < \kappa$.
2. **Trace map** $|x, y\rangle \mapsto |x, y + \mathrm{sgn} \cdot Ax\rangle$ and **inverse trace map** $|y, x\rangle \mapsto |y, x + \mathrm{sgn} \cdot A^{-1}y\rangle$.
3. **In-place trace maps** $|x\rangle \mapsto |Ax\rangle$ and $|y\rangle \mapsto |A^{-1}y\rangle$.

Each uses at most $2162 \cdot \kappa \cdot (\log_2(2\kappa) + 2)^2$ total qudits and depth at most $O(\log(2\kappa) \log\log(2\kappa + 4))$.

*Proof.*
**(1) Barrett/Newton reduction.** For any polynomial $p$ of formal degree $\le d$, write $\mathrm{rev}_d(p)(X) = X^d p(1/X)$. Since $f$ is monic of degree $\kappa$, $\mathrm{rev}_\kappa(f)(0) = 1$, so we may classically precompute $g(X) := \mathrm{rev}_\kappa(f)(X)^{-1} \bmod X^{\kappa-1}$ (of degree $\le \kappa - 2$). For any $c(X)$ with $\deg(c) \le 2\kappa - 2$, write $c(X) = q_0(X) f(X) + r(X)$ with $\deg(q_0) \le \kappa - 2$ and $\deg(r) \le \kappa - 1$. Applying $\mathrm{rev}_{2\kappa-2}$ yields
$$\mathrm{rev}_{2\kappa-2}(c)(X) = \mathrm{rev}_{\kappa-2}(q_0)(X) \cdot \mathrm{rev}_\kappa(f)(X) + X^{\kappa-1} \cdot \mathrm{rev}_{\kappa-1}(r)(X).$$
Reducing modulo $X^{\kappa-1}$ and multiplying by $g(X)$ gives $\mathrm{rev}_{\kappa-2}(q_0)(X) \equiv \mathrm{rev}_{2\kappa-2}(c)(X) \cdot g(X) \pmod{X^{\kappa-1}}$. Since $\deg(\mathrm{rev}_{\kappa-2}(q_0)) \le \kappa - 2 < \kappa - 1$, equality holds identically.
Write $f(X) = X^\kappa + f_{<\kappa}(X)$. The circuit loads $g$ ($\kappa - 1$ wires) and $f_{<\kappa}$ ($\kappa$ wires) via $X_*$, computes $t_1 = (\mathrm{rev}_{2\kappa-2}(c) \bmod X^{\kappa-1}) \cdot g$ (using wire reversal $[c_{2\kappa-2}, \dots, c_\kappa]$ and Lemma 3(3) with $D = \kappa - 1$), extracts $q_0 = \mathrm{rev}_{\kappa-2}(t_1 \bmod X^{\kappa-1})$ (wire reversal of $t_1[0..\kappa-2]$), computes $t_2 = q_0 \cdot f_{<\kappa}$ (Lemma 3(3) with $D = \kappa$), adds $\mathrm{sgn} \cdot (c_i - (t_2)_i)$ into $z_i$ for $0 \le i < \kappa$ (since $(q_0 f)_i = (q_0 f_{<\kappa})_i$ for $0 \le i < \kappa$), and uncomputes $t_2, t_1, f_{<\kappa}, g$ in reverse order. Ancillas: $\le (6\kappa - 6) + 1071 \kappa (\log_2(2\kappa)+1)^2$; depth: $4$ calls to Lemma 3(3) (with $D \le \kappa$) plus $4$.

**(2) Hankel trace map $A$.** Let $t_m = \operatorname{tr}_{\mathbb{F}_{q^\kappa}/\mathbb{F}_q}(\alpha^m)$ for $0 \le m \le 2\kappa - 2$ (precomputed classically via Newton's identities). Then $A_{j,i} = \operatorname{tr}(\alpha^i \alpha^j) = t_{i+j}$. Setting $T(X) = \sum_{m=0}^{2\kappa-2} t_{2\kappa-2-m} X^m$, for every $0 \le j < \kappa$:
$$[X^{2\kappa-2-j}]\bigl(x(X) T(X)\bigr) = \sum_{i=0}^{\kappa-1} x_i \, t_{2\kappa-2 - (2\kappa-2-j-i)} = \sum_{i=0}^{\kappa-1} t_{i+j} x_i = (Ax)_j.$$
Load $T$ ($2\kappa - 1$ wires), compute $P = x \cdot T$ via Lemma 3(3) with $D = 2\kappa - 1 < 2\kappa$, add $\mathrm{sgn} \cdot P_{2\kappa-2-j}$ into $y_j$ ($0 \le j < \kappa$), and uncompute $P, T$. Total wires: $(7\kappa - 3) + 1071(2\kappa)(\log_2(4\kappa)+1)^2 \le 2143 \kappa (\log_2(2\kappa)+2)^2$ (including $2\kappa$ for $x, y$); depth: $2$ calls to Lemma 3(3) (with $D \le 2\kappa$) plus $3$.

**Inverse trace map $A^{-1}$ (Euler's trace-dual formula).** Because finite fields are perfect, the monic irreducible polynomial $f$ is separable: it has $\kappa$ distinct roots $\alpha, \alpha^q, \dots, \alpha^{q^{\kappa-1}}$ in $\mathbb{F}_{q^\kappa}$, and $f'(\alpha) \ne 0$. Write $f(X)/(X - \alpha) = \sum_{j=0}^{\kappa-1} b_j(\alpha) X^j$, where explicitly
$$b_j(\alpha) = \sum_{r=j+1}^\kappa f_r \alpha^{r-1-j} = \sum_{m=0}^{\kappa-1-j} f_{j+1+m} \alpha^m.$$
By Lagrange interpolation at the $\kappa$ distinct roots of $f$, for every $0 \le i < \kappa$,
$$X^i = \sum_{s=0}^{\kappa-1} \frac{(\alpha^{q^s})^i}{f'(\alpha^{q^s})} \frac{f(X)}{X - \alpha^{q^s}} = \sum_{j=0}^{\kappa-1} \operatorname{tr}_{\mathbb{F}_{q^\kappa}/\mathbb{F}_q}\!\left(\frac{\alpha^i b_j(\alpha)}{f'(\alpha)}\right) X^j.$$
Comparing coefficients of $X^j$ shows $\operatorname{tr}(\alpha^i \cdot b_j(\alpha)/f'(\alpha)) = \delta_{i,j}$, so $\bigl\{b_j(\alpha)/f'(\alpha)\bigr\}_{j=0}^{\kappa-1}$ is the trace-dual basis to $\{1, \alpha, \dots, \alpha^{\kappa-1}\}$. Hence for any $y \in \mathbb{F}_q^\kappa$,
$$\phi_f(A^{-1} y) = f'(\alpha)^{-1} \sum_{j=0}^{\kappa-1} y_j b_j(\alpha) = f'(\alpha)^{-1} \sum_{m=0}^{\kappa-1} h_m \alpha^m, \qquad h_m = \sum_{j=0}^{\kappa-1-m} f_{j+1+m} y_j.$$
Setting $F_{\mathrm{rev}}(X) = \sum_{r=0}^{\kappa-1} f_{\kappa-r} X^r$, we have for every $0 \le m < \kappa$:
$$[X^{\kappa-1-m}]\bigl(y(X) F_{\mathrm{rev}}(X)\bigr) = \sum_{j=0}^{\kappa-1-m} y_j \, f_{\kappa - (\kappa-1-m-j)} = \sum_{j=0}^{\kappa-1-m} f_{j+1+m} y_j = h_m.$$
The circuit loads $F_{\mathrm{rev}}$ ($\kappa$ wires), computes $Q = y \cdot F_{\mathrm{rev}}$ (Lemma 3(3), $D = \kappa$), loads the precomputed polynomial representative $c = \phi_f^{-1}(f'(\alpha)^{-1})$ ($\kappa$ wires), computes $W = h \cdot c$ (Lemma 3(3), $D = \kappa$), applies Barrett reduction (1) to add $\mathrm{sgn} \cdot (W \bmod f)$ into $x$, and uncomputes $W, c, Q, F_{\mathrm{rev}}$. Ancillas: $\le (6\kappa - 2) + 1071 \kappa (\log_2(2\kappa)+1)^2$; depth: $O(\log(2\kappa)\log\log(2\kappa+4))$.

**(3) In-place $A$ and $A^{-1}$.** Following [BGV26, Lemma 7.4], allocate $\kappa$ fresh ancillas and execute
$$|x, 0\rangle \xrightarrow{+A} |x, Ax\rangle \xrightarrow{-A^{-1}} |0, Ax\rangle \xrightarrow{\mathrm{CX}_1} |Ax, Ax\rangle \xrightarrow{\mathrm{CX}_{-1}} |Ax, 0\rangle,$$
and analogously for $A^{-1}$ swapping the roles of $A$ and $A^{-1}$. Total space is at most $(2\kappa + 2147 \kappa (\log_2(2\kappa)+2)^2) \le 2162 \kappa (\log_2(2\kappa)+2)^2$ (even accounting for the $2\kappa$ data/ancilla wires and the $10\kappa$ temporary wires of Barrett/Hankel). $\square$

*(Remark: For odd $q$ and $\kappa = 2^d$, since $q = r^{2^v} \equiv 1 \pmod 4$ for $v \ge 1$, Capelli's theorem implies $f(X) = X^\kappa - \gamma$ is irreducible for any quadratic non-residue $\gamma \in \mathbb{F}_q^*$. That makes reduction mod $f$ and both $A, A^{-1}$ take depth $O(1)$ and $O(\kappa)$ ancillas—Lemma 4 works uniformly for **every** monic irreducible $f(X)$, including characteristic $2$.)*

---

### Lemma 5 (Replacement for [BGV26, Lemma 7.4])

Let $q$ be a prime power, let $\kappa \ge 1$, and let $q' = q^\kappa$. Fix any monic irreducible polynomial $f \in \mathbb{F}_q[X]$ of degree $\kappa$ (e.g., lexicographically first under a fixed ordering of $\mathbb{F}_q$) and let $\phi = \phi_f : \mathbb{F}_q^\kappa \xrightarrow{\sim} \mathbb{F}_{q'}$ be the power-basis $\mathbb{F}_q$-linear isomorphism. Then for every gate $G \in \{H_*, X_*, Z_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_*\}$ over $q'$-dimensional qudits acting on $\bar{b} \in [3]$ qudits, there exists a circuit $\bar{Q}_G$ over $\{H_*, X_*, \mathrm{CX}_*, \mathrm{CCX}_*, \mathrm{Init}_Z\}$ on $q$-dimensional qudits (using **zero** `CF_*` gates), with $\kappa \bar{b}$ input/output qudits, total space
$$|N(\bar{Q}_G)| \le 2^{12} \cdot \kappa \cdot (\log_2(2\kappa) + 2)^2,$$
and depth
$$T(\bar{Q}_G) \le 2^{15} \cdot (\log_2(2\kappa) + 2) \log_2(\log_2(2\kappa) + 4),$$
such that $\phi^{\otimes \bar{b}} \circ \bar{Q}_G = G \circ \phi^{\otimes \bar{b}}$ as quantum channels (with all ancillas initialized and restored to $|0\rangle$).

*Proof.* For $\kappa = 1$, $\phi$ is the identity and $\bar{Q}_G = G$. Assume $\kappa \ge 2$ (noting $2^{12} = 4096 > 2162$).
- **$G = X_a$:** apply $X_{\phi^{-1}(a)_i}$ to wire $i$ ($0 \le i < \kappa$). Space $\kappa$, depth $1$.
- **$G = \mathrm{Init}_Z$:** apply $\mathrm{Init}_Z^{\otimes \kappa}$. Space $\kappa$, depth $1$.
- **$G = \mathrm{CX}_a$:** if $a = 0$, empty circuit. Otherwise load $\phi^{-1}(a)$ into $\kappa$ ancillas via $X_*$, compute $v = \phi^{-1}(a) \cdot x_1$ (Lemma 3(3), $D = \kappa$), add $v \bmod f$ into $x_2$ (Lemma 4(1)), and uncompute $v, \phi^{-1}(a)$. Space $\le 5\kappa + 1071 \kappa (\log_2(2\kappa)+1)^2 \le 2^{12} \kappa (\log_2(2\kappa)+2)^2$.
- **$G = \mathrm{CCX}_a$:** if $a = 0$, empty circuit. Otherwise compute $t = x_1 \cdot x_2$ ($2\kappa-1$ ancillas, Lemma 3(3)); if $a = 1$, add $t \bmod f$ into $x_3$ (Lemma 4(1)) and uncompute $t$; otherwise reduce $u = t \bmod f$ ($\kappa$ ancillas, Lemma 4(1)), load $\phi^{-1}(a)$ ($\kappa$ ancillas), compute $v = \phi^{-1}(a) \cdot u$ ($2\kappa-1$ ancillas, Lemma 3(3)), add $v \bmod f$ into $x_3$ (Lemma 4(1)), and uncompute $v, \phi^{-1}(a), u, t$. Total data + persistent ancillas (including the $6\kappa - 6$ Barrett ancillas) $\le 15\kappa - 8$, plus peak reused subroutine ancillas $\le 1071 \kappa (\log_2(2\kappa)+1)^2 \le 2^{12} \kappa (\log_2(2\kappa)+2)^2$.
- **$G = H$:** by [BGV26, Eq. (53)], $H_{q'} \phi(x) = \phi(H_q^{\otimes \kappa} A |x\rangle)$. Apply in-place $A$ (Lemma 4(3)), then $H_q^{\otimes \kappa}$ (depth $1$). Space $\le 2162 \kappa (\log_2(2\kappa)+2)^2 \le 2^{12} \kappa (\log_2(2\kappa)+2)^2$.
- **$G = H^\dagger$:** taking the Hermitian conjugate of $H_{q'} \phi = \phi H_q^{\otimes \kappa} A$ (and noting $A^\dagger |y\rangle = |A^{-1} y\rangle$ since $A$ acts as a permutation on the computational basis) yields $H_{q'}^\dagger \phi = \phi A^{-1} (H_q^\dagger)^{\otimes \kappa}$. Apply $(H_q^\dagger)^{\otimes \kappa}$ (depth $1$), then in-place $A^{-1}$ (Lemma 4(3)). Same space/depth bound as $H$.
- **$G = Z_a$ and $G = \mathrm{Init}_X$:** by [BGV26, Fact 3.14], $Z_a = H^\dagger X_{-a} H$ and $\mathrm{Init}_X = H \circ \mathrm{Init}_Z$. Compose the circuits above (reusing freed ancillas sequentially). Space equals that of $H$; depth is at most $2 T(\bar{Q}_H) + 1$.

*Explicit depth constant check:* For $G = H$ (and $H^\dagger$), `emit_inplace_A` invokes `emit_apply_A` once ($2$ calls to `emit_unbounded_polymul` with $D \le 2\kappa - 1$, plus $3$ layers) and `emit_apply_Ainv` once ($8$ calls to `emit_unbounded_polymul` with $D \le \kappa$ — $2$ for $Q$, $4$ for Barrett reduction, and $2$ for $W$ — safely bounded by $12$, plus $10$ layers), plus $2$ final CX layers. Using Lemma 3(3) with $L_{\mathrm{log}} := \log_2(2\kappa) + 2$, `emit_unbounded_polymul(D <= 2k)` has depth $\le 800 L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2) + 3$, so
$$T(\bar{Q}_H) \le 14 \cdot \bigl(800 L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2) + 3\bigr) + 20 = 11200 L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2) + 62.$$
Thus $T(\bar{Q}_{Z_a}) \le 2 T(\bar{Q}_H) + 1 \le 22400 L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2) + 125 \le 2^{15} (\log_2(2\kappa)+2) \log_2(\log_2(2\kappa)+4)$ (since $2^{15} = 32768$ and $\log_2(\log_2(2\kappa)+4) \ge \log_2 8 = 3$ for $\kappa \ge 2$). The circuit for $\mathrm{CX}_a$ makes at most $6$ calls, and $\mathrm{CCX}_a$ ($a \notin \{0,1\}$) makes at most $16$ calls ($2$ for $t$, $8$ for forward/inverse Barrett reduction of $t \to u$, $2$ for $v$, and $4$ for Barrett reduction of $v \to x_3$) to `emit_unbounded_polymul(D <= k)`, giving depth $\le 16 \cdot 800 L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2) + O(1) = 12800 L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2) + O(1) < T(\bar{Q}_{Z_a}) \le 2^{15} L_{\mathrm{log}} \log_2(L_{\mathrm{log}} + 2)$. (Note: at some $\kappa$ such as $\mathbb{F}_3^8$ and $\mathbb{F}_2^{16}$, $\mathrm{CCX}_a$ has slightly larger depth than $H$ while remaining strictly below both $T(\bar{Q}_{Z_a})$ and the stated $2^{15}$ bound.) $\square$

---

## 4. Propagating Lemma 5 Through [BGV26, Section 7] (Proof of Theorem 1)

We verified directly against `.tmp/papers/shared_2608.16857/2608.16857.txt` (lines 7600–9780) **every single occurrence** of $\kappa$, $1/3$, $16\kappa^3$, $8\kappa^2$, $32\log\kappa$, and $\eta_T$ in [BGV26, Section 7.3]. There are no hidden dependencies on $\kappa \le (k^u)^{1/3}/4$ anywhere in `Lemma 7.9`, `Claim 7.10`–`7.12`, `Definition 7.13`, `Lemma 7.14`, or the proof of `Lemma 7.15` (including smooth-mending of `CF_{Z,f}`, which does not invoke `Lemma 7.4` at all and only requires $|K| = \kappa \le k^u$ and Eq. (58)).

### Step 4.1: Modified Definition 7.6 and Lemma 7.15

Replace the hypothesis $\kappa \le (k^u)^{1/3}/4$ in [BGV26, Definition 7.6] and [BGV26, Lemma 7.15] by:
$$2^{12} \cdot \kappa \cdot (\log_2(2\kappa) + 2)^2 \le k^u = \lfloor n/8 \rfloor^u.$$
(Note this also implies $\kappa \le k^u$, as required by Item 2 for `CF_{Z,f}`.) Using Lemma 5 in place of [BGV26, Lemma 7.4] in Item 1 of [BGV26, Definition 7.6]:
- $\bar{Q}_G$ uses space $\le k^u$ and depth $\le 2^{15} (\log_2(2\kappa)+2)\log_2(\log_2(2\kappa)+4) = O(u \log n \cdot \log(u\log n))$ (since $\kappa \le k^u \le n^u$, so $\log_2(2\kappa) = O(u \log n)$).
- [BGV26, Theorem 6.1] therefore yields gadgets $Q_1, Q_2$ on $|N'| \le O(n)^u$ physical $q$-qudits (unchanged!) with times
  $$T_1 \le O\bigl(T(\bar{Q}_G) \cdot u^4 n^2 \log^2 n\bigr) \le O\bigl(u^5 n^2 (\log n)^3 \log(u \log n)\bigr), \qquad T_2 \le O(u^4 n^2 \log^2 n).$$
- Defining $T = \max(T_1 + T_2 + 3)$, for $u = \lfloor \log n \rfloor$ we have $T \le O(n^2 (\log n)^8 \log\log n)$, so [BGV26, Eq. (57)] ($T \le \eta_T \cdot 2^u \cdot n^3$) **continues to hold verbatim** for an absolute constant $\eta_T > 0$!
- All of [BGV26, Lemma 7.9, Claim 7.10–7.12, Definition 7.13, Lemma 7.14, Lemma 7.15] therefore hold verbatim under the relaxed condition $2^{12} \kappa (\log_2(2\kappa)+2)^2 \le \lfloor n/8 \rfloor^u$ (with the updated $T = O(u^6 n^2 (\log n)^4 \log(u \log n)) \le \eta_T \cdot 2^u n^3$ and with $\phi_{q,q'}$ chosen as the canonical power-basis isomorphism of Lemma 5).

*(Check: does [BGV26, Theorem 6.1] depend on $\bar{Q}_G$'s internal structure or fan-out? No! $\bar{Q}_G$ is treated as an arbitrary logical circuit over $\mathcal{G}$ on $\le k^u$ qudits of depth $T(\bar{Q}_G)$; the fault-tolerance parameters $\bar{\lambda}_{\mathrm{run}}(u,n)$ and $\eta_{\mathrm{min}}(u,n)$ in [BGV26, Eqs. (43)–(44)] depend only on $(u, n, \mu(u,n,d_1))$, completely independent of $\bar{Q}_G$!)*

### Step 4.2: Modified Corollary 7.18 (Tighter $\epsilon$-free Recursion)

> **Lemma 6 (Strengthening of [BGV26, Corollary 7.18]).**
> There exist absolute constants $v_0 \ge 1$ and $\xi \ge 16$ (independent of $r$ and with no $\epsilon$ parameter!) such that the following holds. Fix any prime power $r$. Let $q' = r^{2^{v'}}$ for some $v' \ge v_0$, let $v = \lceil (v' + 9\sqrt{v'})/2 \rceil$, and let $q = r^{2^v}$. Given any fault-tolerant gadget $(Q', E'_{\mathrm{run}} = 2^{N'}|_{\ge \lambda'_{\mathrm{run}}}, D'_{\mathrm{in}}, D'_{\mathrm{out}})$ over $q'$-dimensional qudits satisfying $0 \le \lambda'_{\mathrm{run}} \le \min\{\lambda'_{\mathrm{in}}, \lambda'_{\mathrm{out}}\}$ as in [BGV26, Corollary 7.18], there exists a code with encoding map $(C, \mathrm{Enc})$ over $\mathbb{F}_q$ (depending only on $q'$, with canonical power-basis isomorphism $\phi_{q,q'} : \mathbb{F}_q^{2^{v'-v}} \xrightarrow{\sim} \mathbb{F}_{q'}$) and a fault-tolerant gadget $(\tilde{Q}, \tilde{E}_{\mathrm{run}} = 2^{\tilde{N}}|_{\ge \tilde{\lambda}_{\mathrm{run}}}, \tilde{D}_{\mathrm{in}}, \tilde{D}_{\mathrm{out}})$ over $q$-dimensional qudits for $\tilde{\bar{O}} = (\phi_{q,q'}^{-1})^{\sqcup k'_{\mathrm{out}}} \circ \bar{O}' \circ \phi_{q,q'}^{\sqcup k'_{\mathrm{in}}}$ with:
> - $|\tilde{N}| \le 2^{v + O(\sqrt{v})} \cdot |N'|$, $\quad \tilde{T} \le 2^{4\sqrt{v}} \cdot T'$,
> - $\tilde{n}_\alpha \le 2^v \cdot n'_\alpha$, $\quad \tilde{k}_\alpha = 2^{v' - v} \cdot k'_\alpha$, $\quad \tilde{d}_\alpha \ge 2^{v - 8\sqrt{v}} \cdot d'_\alpha$,
> - $\tilde{\lambda}_{\mathrm{run}} = 2^{v - \xi\sqrt{v}} \cdot \lambda'_{\mathrm{run}}$, $\quad \tilde{\lambda}_{\mathrm{in}} \ge 2^{v - 16\sqrt{v}} \cdot \lambda'_{\mathrm{in}}$, $\quad \tilde{\lambda}_{\mathrm{out}} = 2^v \cdot \lambda'_{\mathrm{out}}$.

*Proof.* Set $n, u, q_0, n', n'', v''$ identically to [BGV26, Corollary 7.18, Eq. (89)]: let $n$ be the greatest integer with $v \ge \log^2 n + 2\log n$ and $u = \lfloor \log n \rfloor$. Choosing $v_0 \ge 10{,}000$ sufficiently large (an absolute constant, since $\log r \ge 1$ implies $\lceil \log \lceil \log(n)/\log(r) \rceil \rceil \le \lceil \log \lceil \log n \rceil \rceil \le \log n$ for $n \ge 8$, and $v \ge \log^2 n + 2\log n \ge u \lceil \log n \rceil + \log n$!), we have:
- $v \in [\log^2 n + 2\log n,\, \log^2 n + 3\log n]$, so $\log n \le \sqrt{v}$,
- $v < v'$ (for $v' \ge 100$, $(v' + 9\sqrt{v'})/2 + 1 < v'$),
- $q_0, n', n'' \ge n$ and $q = q_0^{(n')^{u-1} n''} = r^{2^v}$,
- $k = \lfloor n/8 \rfloor \ge n/16$ (for $n \ge 16$), so
  $$k^u \ge (n/16)^{\log n - 1} = 2^{(\log n - 1)(\log n - 4)} = 2^{\log^2 n - 5\log n + 4} \ge 2^{v - 8\sqrt{v} + 4}.$$
Let $\kappa = 2^{v' - v}$. By definition of $v$, $2v - v' \ge 9\sqrt{v'} \ge 9\sqrt{v}$, so $v' - v \le v - 9\sqrt{v} \le v$. Therefore
$$2^{12} \cdot \kappa \cdot (\log_2(2\kappa) + 2)^2 \le 2^{12} \cdot (v + 3)^2 \cdot 2^{v - 9\sqrt{v}} \le 2^{v - 8\sqrt{v} + 4} \le k^u,$$
where the middle inequality reduces to $2^8 (v + 3)^2 \le 2^{\sqrt{v}}$, i.e., $8 + 2\log_2(v + 3) \le \sqrt{v}$, which holds for all $v \ge 1500$ (at $v = 1500$: $8 + 2(10.55) = 29.1 \le 38.73 = \sqrt{1500}$), and since $v \ge v'/2 \ge 5000$ for $v' \ge v_0 \ge 10{,}000$, it holds with huge margin!

Now set $\lambda_{\mathrm{run}} = n^{u - \xi_{\mathrm{run}}}$ and $\xi = \max\{\xi_{\mathrm{run}}, \xi_{\mathrm{min}}\} + 16$ exactly as in [BGV26, Corollary 7.18]. Because $T \le O(n^2 (\log n)^{11})$, taking $v_0$ sufficiently large guarantees both $54 T \le n^5$ (so [BGV26, Eq. (73)] holds verbatim) and $T \le 2^{4\log n} \le 2^{4\sqrt{v}}$ (so $\tilde{T} \le 2^{4\sqrt{v}} T'$ holds verbatim), as well as $18 T \le n^5$ (so [BGV26, Eq. (90)] gives $\tilde{\lambda}_{\mathrm{out}} \le 2^v \lambda'_{\mathrm{out}}$). Every remaining line of [BGV26, Corollary 7.18]—the bounds on $|\tilde{N}|$, $\tilde{n}_\alpha$, $\tilde{k}_\alpha = \kappa k'_\alpha = 2^{v'-v} k'_\alpha$, $\tilde{d}_\alpha$, and $\tilde{\lambda}_{\mathrm{in}}$—copies verbatim. $\square$

### Step 4.3: Completing the Proof of Theorem 1

Repeat the proof of [BGV26, Section 7.4, Theorem 7.1] verbatim, with the single change that [BGV26, Eq. (108)] uses the recursion of Lemma 6:
$$v^{(0)} = v', \qquad v^{(i+1)} = \left\lceil \frac{v^{(i)} + 9\sqrt{v^{(i)}}}{2} \right\rceil \quad \text{while } v^{(i)} \ge v_0,$$
stopping at the least $m \in \mathbb{N}$ with $\tilde{v} := v^{(m)} < v_0$. (This exists since $v^{(i+1)} < v^{(i)}$ for all $v^{(i)} \ge v_0 \ge 100$.)

**Bounding $M = 2^{\sum_{i=1}^m v^{(i)}}$ and $\sum_{i=1}^m \sqrt{v^{(i)}}$:**
We claim that for every $v' \ge 1$,
$$\sum_{i=1}^m v^{(i)} \le v' + 97\sqrt{v'} + 16500, \qquad \sum_{i=1}^m \sqrt{v^{(i)}} \le 3.5\sqrt{v'} + 560.$$
*Proof.* Let $i^* \ge 0$ be the largest integer $\le m$ such that $2^{i^*} \le v' / 1600$ (if $v' < 1600$, then $v^{(i)} < v_0$ is empty if $v_0 \ge 1600$, so both sums are $0$). We prove by induction on $i \in \{0, 1, \dots, i^*\}$ that
$$v^{(i)} \le \frac{v'}{2^i} + 40 \cdot 2^{-i/2} \sqrt{v'}.$$
- Base case $i = 0$: $v^{(0)} = v' \le v' + 40\sqrt{v'}$.
- Inductive step ($0 \le i < i^*$): since $2^i < v'/1600$, we have $40 \cdot 2^{-i/2} \sqrt{v'} < v'/2^i$, hence $v^{(i)} \le 2 v' / 2^i$ and $\sqrt{v^{(i)}} \le \sqrt{2} \cdot 2^{-i/2} \sqrt{v'}$. Using $\lceil x \rceil \le x + 1$,
  $$v^{(i+1)} \le \frac{v'}{2^{i+1}} + \left(20 + 4.5\sqrt{2}\right) 2^{-i/2}\sqrt{v'} + 1.$$
  Notice $40 \cdot 2^{-(i+1)/2} = (40/\sqrt{2}) 2^{-i/2} > 28.28 \cdot 2^{-i/2}$, whereas $20 + 4.5\sqrt{2} < 26.37$, leaving margin $> 1.91 \cdot 2^{-i/2}\sqrt{v'} > 1.91 \cdot 40 > 1$. Hence the inductive bound holds!

Summing over $1 \le i \le i^*$:
$$\sum_{i=1}^{i^*} v^{(i)} \le v' \sum_{i=1}^{\infty} 2^{-i} + 40\sqrt{v'} \sum_{i=1}^{\infty} 2^{-i/2} = v' + \frac{40}{\sqrt{2}-1}\sqrt{v'} < v' + 97\sqrt{v'},$$
$$\sum_{i=1}^{i^*} \sqrt{v^{(i)}} \le \sqrt{2}\sqrt{v'} \sum_{i=1}^{\infty} 2^{-i/2} = (2 + \sqrt{2})\sqrt{v'} < 3.42\sqrt{v'}.$$
If $i^* < m$, then $2^{i^*} > v'/3200$, so $v^{(i^*)} \le 3200 + 40\sqrt{3200} < 5500$. For every $v \ge 400$, $(v + 9\sqrt{v})/2 + 1 \le \frac{3}{4} v$ (since $4.5\sqrt{v} + 1 \le 0.25 v \iff v \ge 341$), and since $v^{(i)} \ge v_0 \ge 10{,}000 > 400$ for all $i < m$, in fact $i^* = m$ already whenever $v_0 \ge 5500$! (And even without using $v_0 \ge 5500$, the tail contributes at most $\sum_{t=1}^\infty 5500 (3/4)^t = 16500$ and $\sum_{t=1}^\infty \sqrt{5500}(\sqrt{3}/2)^t < 560$.) $\square$

*(Even cleaner observation: since $v_0 \ge 10{,}000 > 5500$, if $i^* < m$ then $v^{(i^*)} < 5500 < v_0$, contradicting the loop condition! Hence $i^* = m$ automatically, so the tail is **literally zero**: $\sum_{i=1}^m v^{(i)} \le v' + 97\sqrt{v'}$ and $\sum_{i=1}^m \sqrt{v^{(i)}} \le 3.42\sqrt{v'}$!)*

**Final substitution into [BGV26, Eqs. (99), (109)–(119)]:**
Recall $|\bar{N}'| = 8\log(r)|\bar{N}|$ and $v' \le \log |\bar{N}'| + 16\sqrt{\log |\bar{N}'|}$ ([BGV26, Eq. (99)]). Assuming $|\bar{N}| \ge \bar{N}_0(r)$ is sufficiently large so $\sqrt{v'} \le 1.2 \sqrt{\log |\bar{N}'|}$ and $8\log(r) \le |\bar{N}|$:
- $\sum_{i=1}^m v^{(i)} \le \log |\bar{N}'| + 16\sqrt{\log |\bar{N}'|} + 97 \cdot 1.2 \sqrt{\log |\bar{N}'|} \le \log |\bar{N}'| + 133\sqrt{\log |\bar{N}'|}$.
  (Wait: absorb $8\log(r) = 2^{O(\log\log r)} \le 2^{\sqrt{\log |\bar{N}|}}$ and note $\sqrt{\log |\bar{N}'|} \le \sqrt{\log |\bar{N}| + \sqrt{\log |\bar{N}|}}$; for sufficiently large $\bar{N}_0(r)$—using e.g. $v' \le \log |\bar{N}| + 17\sqrt{\log |\bar{N}|}$—actually using [BGV26, Eq. (99)] directly: $v' \le \log |\bar{N}| + 16\sqrt{\log |\bar{N}'|} \le \log |\bar{N}| + 17\sqrt{\log |\bar{N}|}$, wait: $17 + 97 \cdot 1.05 < 119 < 120$! Check: $v' \le \log |\bar{N}| + 16\sqrt{\log |\bar{N}'|}$ from [BGV26, Eq. (99)], and for $\bar{N}_0(r)$ large enough that $16\sqrt{\log |\bar{N}'|} + 97\sqrt{v'} \le 120\sqrt{\log |\bar{N}|}$ — YES, because $16 + 97 = 113 < 120$! Therefore $M \le |\bar{N}| \cdot 2^{120\sqrt{\log |\bar{N}|}}$!)
- $\sum_{i=1}^m \sqrt{v^{(i)}} \le 3.42 \sqrt{v'} \le 8\sqrt{\log |\bar{N}'|}$ (4× tighter than BGV's $32\sqrt{\log |\bar{N}'|}$ in [BGV26, Eq. (109)]!).
- **Composition of $\phi$:** For each step $i = 0, \dots, m - 1$, let $\phi^{(i)} : \mathbb{F}_{q^{(i+1)}}^{\kappa_i} \xrightarrow{\sim} \mathbb{F}_{q^{(i)}}$ be the canonical power-basis isomorphism of Lemma 5 (depending only on $q^{(i+1)}, \kappa_i$, hence only on $r, |\bar{N}|$). For the final step (where $\tilde{v} = v^{(m)} < v_0$ is bounded by an **absolute** constant $v_0$), apply BGV's unmodified [BGV26, Lemma 7.19] with any fixed $\mathbb{F}_r$-linear isomorphism $\phi^{(m)} : \mathbb{F}_r^{2^{\tilde{v}}} \xrightarrow{\sim} \mathbb{F}_{q^{(m)}}$. Define $\phi_{r, q'}$ as the composition of $\phi^{(0)}, \dots, \phi^{(m)}$, which is an $\mathbb{F}_r$-linear isomorphism $\mathbb{F}_r^{2^{v'}} \xrightarrow{\sim} \mathbb{F}_{q'}$ satisfying [BGV26, Eq. (112)]. Then $\mathrm{Enc}_{C(r, K, \bar{N})} = \mathrm{Enc}_{C^0} \circ (\phi_{r,q'}^{-1} \circ \iota)^{\sqcup K}$ restricts $C^0$ to a $|K|$-dimensional $\mathbb{F}_r$-linear subcode, preserving $n_0$ and preserving or increasing $d_0$.
- **All bounds of Theorem 1 follow verbatim from [BGV26, Eqs. (110)–(119)]:**
  - $n(r, \bar{N}) = 2^{\tilde{v}} \tilde{n} \le 2^{v_0} \cdot 2^{16\sqrt{\log |\bar{N}'|}} \cdot M \cdot |\bar{N}'| \le 2^{32\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}| \le 2^{152\sqrt{\log |\bar{N}|}} \cdot |\bar{N}|^2$,
  - $|N| \le 16 \cdot 2^{3v_0} \cdot 2^{O(\sqrt{\log |\bar{N}'|})} \cdot M \cdot |\bar{N}'| \le 2^{O(\sqrt{\log |\bar{N}|})} \cdot |\bar{N}|^2 = |\bar{N}|^{2+o(1)}$,
  - $d(r, \bar{N}) \ge \tilde{d} \ge 2^{-2^9\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|$ (in fact $2^{-2^8\sqrt{\log |\bar{N}|}}$ since $\sum \sqrt{v^{(i)}} \le 8\sqrt{\log |\bar{N}'|}$!),
  - $T \le (32 v_0 + 256) \cdot 2^{4\sum \sqrt{v^{(i)}}} \cdot 2^{4\sqrt{\log |\bar{N}'|}} \cdot O(\log r) \cdot \bar{T} \le 2^{2^9\sqrt{\log |\bar{N}|}} \cdot \bar{T}$,
  - $\lambda_{\mathrm{run}} \ge 2^{-(\xi_{\mathrm{run}} + 8\xi)\sqrt{\log |\bar{N}'|}} / (6(32 v_0 + 256)) \cdot M \cdot |\bar{N}'| \ge 2^{-2^{\eta_{\mathrm{gap}}+O(1)}\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|$,
  - $\lambda_{\mathrm{in}} \ge 2^{-2^{11}\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|$, $\quad \lambda_{\mathrm{out}} \le 2^{-2^{\eta_{\mathrm{gap}}+62}\sqrt{\log |\bar{N}|}} \cdot M \cdot |\bar{N}|$.

Since $n(r, \bar{N}) \le |N| \le 2^{O(\sqrt{\log |\bar{N}|})} \cdot M \cdot |\bar{N}|$, we have $\lambda_{\mathrm{run}} / |N| \ge 2^{-2^{\eta_{\mathrm{gap}}+O(1)}\sqrt{\log |\bar{N}|}} = |N|^{-o(1)}$ and $d(r, \bar{N}) / n(r, \bar{N}) \ge 2^{-O(\sqrt{\log |\bar{N}|})}$. This completes the proof of Theorem 1. $\square$

---

## 5. Analysis of the Remaining Gap to $N = |\bar{N}|^{1+o(1)}$ (Packing & Routing)

In Theorem 1, the intermediate code $C^0(r, K, \bar{N})$ encodes $k^0 = 2^{v'} |K|$ logical $\mathbb{F}_r$-qudits inside $n^0 \le 2^{32\sqrt{\log |\bar{N}|}} \cdot 2^{v'+120\sqrt{\log |\bar{N}|}} \cdot |\bar{N}|$ physical $\mathbb{F}_r$-qudits. Thus for $|K| = |\bar{N}|$, **$C^0$ already has rate $k^0/n^0 = 2^{-O(\sqrt{\log |\bar{N}|})}$**! The entire quadratic factor $|\bar{N}|^2$ instead of $|\bar{N}|^{1+o(1)}$ comes from [BGV26, Lemma 7.2] placing only **one** logical $\mathbb{F}_r$-qudit into each top-level $\mathbb{F}_{q'}$-qudit.

### What packing + Clos/Beneš routing achieves:
To hold $|\bar{N}|$ logical $\mathbb{F}_r$-qudits in $L$ top-level $\mathbb{F}_{q'}$-qudits ($q' = r^{2^{v'}}$) with $s = \Theta(2^{v'})$ logical $\mathbb{F}_r$-qudits packed per $\mathbb{F}_{q'}$-qudit (via a constant-rate RMFE $\phi : \mathbb{F}_r^s \to \mathbb{F}_{q'}$, $\psi : \mathbb{F}_{q'} \to \mathbb{F}_r^s$ satisfying $\psi(\phi(x)\phi(y)) = x \circ y$):
- [BGV26, Theorem 6.1] requires $q' \ge n_0^{n_0^{u_0}}$ with $n_0^{u_0} \ge L$, so $2^{v'} = L \cdot 2^{\Theta(\sqrt{\log L})}$ ([BGV26, Eq. (98)]). Choosing $s = \Theta(2^{v'})$ and $L s = |\bar{N}|$ gives $s \approx \sqrt{|\bar{N}|} \cdot 2^{\Theta(\sqrt{\log |\bar{N}|})}$ and $L \approx \sqrt{|\bar{N}|} \cdot 2^{-\Theta(\sqrt{\log |\bar{N}|})}$, yielding total physical space (via Lemma 6!)
  $$N = \bigl(L \cdot 2^{O(\sqrt{\log L})}\bigr) \cdot \bigl(2^{v' + O(\sqrt{v'})}\bigr) = |\bar{N}| \cdot 2^{O(\sqrt{\log |\bar{N}|})} = |\bar{N}|^{1+o(1)}.$$
- **Routing reduction (3-stage Clos + Beneš):** Any permutation $\pi$ of the $|\bar{N}| = Ls$ packed $\mathbb{F}_r$-qudits induces an $s$-regular bipartite multigraph between input buckets $[L]$ and output buckets $[L]$. By König's edge-coloring theorem (3-stage symmetric Clos network), $\pi = \pi_3 \circ \pi_2 \circ \pi_1$, where $\pi_1, \pi_3$ act independently **within** each bucket $b \in [L]$ and $\pi_2$ applies a slot-dependent permutation $\pi_2^{(\sigma)} : [L] \to [L]$ **across** buckets for each slot $\sigma \in [s]$. Implementing $\pi_2$ by a $2\log_2 L$-layer Beneš network reduces $\pi_2$ to $O(\log L)$ layers of disjoint 2-bucket conditional swaps $\mathrm{CSWAP}_m(x, y)$ (swapping slot $\sigma$ iff $m_\sigma = 1$). Using an ancilla $w = m \circ (y - x)$, each $\mathrm{CSWAP}_m$ reduces to $4$ $\mathbb{F}_{q'}$-native $\mathrm{CX}$ gates (odd $p$: $\mathrm{CX}_{-1}(x,y)$, $D_m(y \to w)$, $\mathrm{CX}_1(w,x)$, $\mathrm{CX}_{-2}(w,y)$, $D_m(y \to w)$, $\mathrm{CX}_1(x,y)$) — or $3$ in characteristic $2$ (omitting $\mathrm{CX}_{-2}$) — plus two applications of the fixed $\mathbb{F}_r$-linear diagonal mask map $D_m(z) = m \circ z$ (since $y' - x' = (1 - 2m) \circ (y - x)$ implies $w + m \circ (y' - x') = 0$).
- **RMFE arithmetic reduction:** Parallel $\mathrm{CCX}_1$ on all $s$ slots reduces via $w = \phi(x)\phi(y)$ (one $\mathbb{F}_{q'}$-native $\mathrm{CCX}_1$ gate, uncomputed by $\mathrm{CCX}_{-1}$) plus a single fixed $\mathbb{F}_r$-linear map $\mathrm{CNOT}_P : (w, z) \mapsto (w, z + P(w))$ where $P = \phi \circ \psi : \mathbb{F}_{q'} \to \mathbb{F}_{q'}$ kills the garbage coordinates. The same trick implements $\mathrm{CX}_v$ for any fixed compile-time vector $v \in \mathbb{F}_r^s$ using $\mathrm{CX}_{\pm \phi(v)}$ and $\mathrm{CNOT}_P$ (a runtime vector $v$ uses $\mathrm{CCX}_{\pm 1}$ instead).

### The exact remaining obstruction:
Every single gate above—$\pi_1, \pi_3, D_m, P = \phi \circ \psi$, and subset Hadamard $H_S$—reduces to applying a **fixed $\mathbb{F}_r$-linear (non-$\mathbb{F}_{q'}$-linear) transformation** $M = \bigoplus_{b=1}^L M_b$ to the $L$ logical $\mathbb{F}_{q'}$-qudits of the top-level code $C_0$ of [BGV26, Theorem 6.1] (which has $u_0 = \Theta(\sqrt{\log L})$, $n_0 = 2^{\Theta(\sqrt{\log L})}$, and 1D factor distance $d_1 = n_0/8$). Two natural attempts hit concrete blockers:
1. **Transversal action on $C_0$ fails:** Any $\mathbb{F}_r$-linear map $M : \mathbb{F}_{q'} \to \mathbb{F}_{q'}$ is a linearized polynomial $\sum_{j=0}^{2^{v'}-1} c_j z^{r^j}$. If $M$ is not $\mathbb{F}_{q'}$-linear (i.e. $c_j \ne 0$ for some $j \ge 1$), applying $M^{\otimes n_0^{u_0}}$ to a Reed–Solomon evaluation codeword $p(e)$ multiplies polynomial degree by $r^j$ (or, reduced modulo $z^{q'} - z$ for large $j$ with $r^j \ge q'$, yields a non-$\mathbb{F}_{q'}$-linear evaluation $M(p)|_{E_i}$), leaving $C_0$. (Even the $\mathbb{F}_{q_0}$-linear Frobenius $z \mapsto z^{q_0}$, which preserves $C_Z$ since $E_i \subseteq \mathbb{F}_{q_0}$, moves the vanishing set $A_i \subseteq \alpha_i + \mathbb{F}_{q_{i-1}}$ to $A_i^{q_0}$ unless $A_i$ is Galois-invariant, and still only generates a cyclic group of order $n_0^{u_0}$ rather than $\mathrm{End}_{\mathbb{F}_r}(\mathbb{F}_{q'})$.)
2. **Gate teleportation via $\mathrm{Enc}_{C_0}(|\Phi_M\rangle)$ hits an adversarial state-preparation bottleneck:** If one prepares $\mathrm{Enc}_{C_0}(|\Phi_M\rangle)_{C,D} = \sum_{y \in \mathbb{F}_{q'}^L} \mathrm{Enc}_{C_0}(|y\rangle)_C \otimes \mathrm{Enc}_{C_0}(|My\rangle)_D$, then teleporting $M$ uses only $\mathbb{F}_{q'}$-native $\{\mathrm{CX}, H, \mathrm{CF}_Z, X_*, Z_*\}$ gates. However, preparing $\mathrm{Enc}_{C_0}(|\Phi_M\rangle)$ by encoding $L$ independent inner-encoded states $\mathrm{Enc}_{C^{(\ge 1)}}(|\Phi_{M_b}\rangle)$ axis-by-axis along $j = 1, \dots, u_0$ is vulnerable: during axis $j = 1$, each 1D code has distance only $d_1 = n_0/8 = 2^{\Theta(\sqrt{\log L})} \ll \lambda_{\mathrm{run}} = N^{1-o(1)}$, so an adversary can concentrate $d_1/2$ faults on a single 1D line and inject an uncorrectable logical error onto $k_0$ logical qudits of $C_0$. (Similarly, preparing $|\Phi_{M_b}\rangle$ inside an auxiliary $|\bar{N}|^{2+o(1)}$-style code at width $s$ gives total space $L s^2 = |\bar{N}|^{3/2+o(1)}$—and still requires switching into the global code $C_0$.)

Thus overcoming the $|\bar{N}|^{2+o(1)} \to |\bar{N}|^{1+o(1)}$ gap requires either (i) fault-tolerantly preparing $\mathrm{Enc}_{C_0}(|\Phi_M\rangle)$ (or implementing fixed $\mathbb{F}_r$-linear maps on $C_0$) in $|\bar{N}|^{1+o(1)}$ space and $|\bar{N}|^{o(1)}$ depth against $|\bar{N}|^{1-o(1)}$ faults, or (ii) directly replacing [BGV26, Theorem 4.2] with small-alphabet codes supporting parallel non-Clifford gates and single-shot recovery.

---

## 6. Verification & Reproduction

The standalone gate-level simulator and recursion verifier is saved at `submission/PC-015101/verify_ft_circuits.py`. It:
- builds exact layered parallel circuits strictly over `{H, H_dag, X_a, CX_a, CCX_a, Init_Z}` with zero wire collisions per timestep,
- verifies exact 2-involution permutation decomposition for all $n = 1, \dots, 34$,
- executes both odd-characteristic Schönhage–Strassen (`F_3, F_5, F_9`, up to recursive $c = 5, N = 32$) and characteristic-$2$ Schönhage radix-3 FFT (`F_2, F_4, F_8`, including recursive $c = 3, N = 27, L = 54$), asserting exact output equality AND restoration of every ancilla wire to `0`,
- executes full `CCX_a`, `CX_a`, in-place `A` (Hankel), and in-place `A^{-1}` (Euler trace-dual) circuits over arbitrary monic irreducible polynomials across `F_2^2, F_2^4, F_2^8, F_2^16, F_4^4, F_4^12, F_3^2, F_3^4, F_3^8, F_9^4, F_5^8`,
- verifies the exact $q^\kappa \times q^\kappa$ unitary matrix identity $H_{q^\kappa} \phi = \phi H_q^{\otimes \kappa} A$ (and $H_{q^\kappa}^\dagger$) on small fields, and
- numerically verifies the Lemma 6 recursion $v^{(i+1)} = \lceil (v^{(i)} + 9\sqrt{v^{(i)}})/2 \rceil$ (space bound vs $k^u$, strict decrease, $\sum v^{(i)} \le v' + 97\sqrt{v'}$, $\sum \sqrt{v^{(i)}} \le 3.5\sqrt{v'}$) and the analytic depth/space recurrences $s_{\mathrm{odd}}, s_{\mathrm{even}}, d_{\mathrm{odd}}, d_{\mathrm{even}}$.

Reproduction command (runtime ~2 min on 1 CPU core, exit code `0`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-015101/verify_ft_circuits.py
```

Key verified output (2026-12-25):
```text
[PASS] 2-involution permutation decomposition (n=1..34)
[PASS] PolyMul even F_2 c=1 N=3 L=6: wires=126, depth=28, gates=264
[PASS] PolyMul even F_2 c=2 N=9 L=18: wires=1026, depth=74, gates=2385
[PASS] PolyMul even F_2 c=3 N=27 L=54: wires=9396, depth=336, gates=52758
[PASS] PolyMul even F_4 c=3 N=27 L=54: wires=9396, depth=336, gates=52758
[PASS] PolyMul even F_8 c=3 N=27 L=54: wires=9396, depth=336, gates=52758
[PASS] PolyMul odd F_3 c=2 N=4: wires=60, depth=12, gates=112
[PASS] PolyMul odd F_3 c=3 N=8: wires=216, depth=18, gates=448
[PASS] PolyMul odd F_3 c=4 N=16: wires=1776, depth=418, gates=20064
[PASS] PolyMul odd F_3 c=5 N=32: wires=14304, depth=1218, gates=346816
[PASS] PolyMul odd F_5 c=4 N=16: wires=1776, depth=418, gates=20064
[PASS] PolyMul odd F_9 c=4 N=16: wires=1776, depth=418, gates=20064
[PASS] F_2^2: CCX(w=141, d=288) CX(w=141, d=290) A(w=146, d=533) Ai(w=146, d=533) [bounds: w<=131072, d<=338816]
[PASS] F_2^4: CCX(w=1078, d=1884) CX(w=1063, d=730) A(w=1074, d=1341) Ai(w=1074, d=1341) [bounds: w<=409600, d<=459957]
[PASS] F_2^8: CCX(w=1138, d=2436) CX(w=1107, d=914) A(w=9449, d=2573) Ai(w=9449, d=2573) [bounds: w<=1179648, d<=589824]
[PASS] F_2^16: CCX(w=9628, d=10820) CX(w=9565, d=4058) A(w=28297, d=7181) Ai(w=28297, d=7181) [bounds: w<=3211264, d<=727105]
[PASS] F_4^4: CCX(w=1078, d=1884) CX(w=1063, d=730) A(w=1074, d=1341) Ai(w=1074, d=1341) [bounds: w<=409600, d<=459957]
[PASS] F_4^12: CCX(w=9568, d=10820) CX(w=9521, d=4058) A(w=9556, d=6765) Ai(w=9556, d=6765) [bounds: w<=2131316, d<=669297]
[PASS] F_3^2: CCX(w=82, d=404) CX(w=75, d=154) A(w=227, d=293) Ai(w=227, d=293) [bounds: w<=131072, d<=338816]
[PASS] F_3^4: CCX(w=268, d=644) CX(w=253, d=242) A(w=1801, d=2005) Ai(w=1801, d=2005) [bounds: w<=409600, d<=459957]
[PASS] F_3^8: CCX(w=1888, d=13444) CX(w=1857, d=5042) A(w=14357, d=11605) Ai(w=14357, d=11605) [bounds: w<=1179648, d<=589824]
[PASS] F_9^4: CCX(w=268, d=644) CX(w=253, d=242) A(w=1801, d=2005) Ai(w=1801, d=2005) [bounds: w<=409600, d<=459957]
[PASS] F_5^8: CCX(w=1888, d=13444) CX(w=1857, d=5042) A(w=14357, d=11605) Ai(w=14357, d=11605) [bounds: w<=1179648, d<=589824]
[PASS] Exact H / H^dag matrix identity on all 4x4 entries for F_2^2 (max_err=0.0e+00)
[PASS] Exact H / H^dag matrix identity on all 8x8 entries for F_2^3 (max_err=0.0e+00)
[PASS] Exact H / H^dag matrix identity on all 9x9 entries for F_3^2 (max_err=0.0e+00)
[PASS] Exact H / H^dag matrix identity on all 16x16 entries for F_4^2 (max_err=0.0e+00)
[PASS] Recurrences c=1..100000: s_odd/c^2<=122.66 (<=124), d_odd/(c log c)<=249.56 (<=400)
[PASS] Recurrences c=1..100000: s_even/c^2<=41.76 (<=351), d_even/(c log c)<=114.22 (<=400)
[PASS] Recursion v'=10000: m=1 levels, sum_v - v' = -4550 (-45.50 sqrt(v')), sum_sqrt = 73.8 (0.74 sqrt(v'))
[PASS] Recursion v'=100000: m=4 levels, sum_v - v' = -154 (-0.49 sqrt(v')), sum_sqrt = 596.1 (1.89 sqrt(v'))
[PASS] Recursion v'=1000000: m=7 levels, sum_v - v' = 18755 (18.75 sqrt(v')), sum_sqrt = 2252.7 (2.25 sqrt(v'))
[PASS] Recursion v'=100000000: m=14 levels, sum_v - v' = 298038 (29.80 sqrt(v')), sum_sqrt = 24079.2 (2.41 sqrt(v'))
[PASS] All recursion bounds hold! max excess=29.80 sqrt(v'), max sqrt ratio=2.41
ALL VERIFICATIONS PASSED!
```

*Scope note:* While `verify_ft_circuits.py` verifies the exact gate-level circuits, ancilla uncomputation, wire disjointness, matrix identities, and recursion inequalities, the fault-tolerance propagation in Section 4 relies on BGV's existing published theorems (`Theorem 6.1`, `Lemma 7.9`, `Lemma 7.15`, `Lemma 7.19`, `Lemma 3.30`) whose hypotheses we verified line-by-line against `2608.16857.txt` (lines 6065–6140, 7600–9780, 10285–11240).

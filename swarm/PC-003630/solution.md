# PC-003630: Disconnected Sectors of Quantum Dimer Models with Longer Loop Flips

**Status / Verdict:** Partial resolution (`partial`) — complete exact proofs for the **square** and **honeycomb** tori for all even $\ell$ above the elementary plaquette length (both strict interior and boundary winding sectors); exact finite-size enumerations and rigorous non-ergodicity lower bound for the **triangular** torus at $\ell = 4, 6$; and rigorous **area-law exponential** ($\ell = 4$, all even $L \ge 4$) and **linear-exponential** ($\ell = 4, 6, 8, 10$, all even $L \ge 4$) lower bounds on the **periodic 3D cubic** torus in the zero-winding sector and at fixed flux density. Upper bounds on $N_\ell(L)$ for the cubic torus ($\ell \ge 4$), behavior of $N_\ell^{\mathrm{cubic}}(L)$ for $\ell \ge 12$, and general-$L$ upper bounds / $N_8^{\triangle}(L)=1$ proof for the triangular torus remain open.

---

## 1. Definitions and Winding Conventions

Let $G$ be a periodic lattice of linear size $L$ (torus). A close-packed dimer covering is a perfect matching $M$ of $G$. For even $\ell \ge 4$, define the flip graph $\mathcal{G}_\ell(G)$ whose vertices are perfect matchings of $G$ and whose edges toggle dimers along simple alternating cycles of length at most $\ell$ (note the factor-of-2 difference from `arXiv:2304.10930`, where $\mathcal{D}_\ell$ allows lengths $\le 2\ell$; their $\mathcal{D}_3$ is our $\ell = 6$). Let $N_\ell(L; \mathbf{W})$ be the number of connected components of $\mathcal{G}_\ell(G)$ within one fixed winding sector $\mathbf{W}$.

Because the problem asks for "fixed winding per unit length," we explicitly distinguish the topological winding group and normalization on each lattice:

- **Square torus $T_{L,L}$** ($L \ge 4$ even, $V = L^2$, bipartite $B$: $x+y$ even, $W$: $x+y$ odd): $\mathbf{W} = (W_x, W_y) \in \mathbb{Z}^2$ is the signed flux of dimers oriented $B \to W$ crossing a cut $x = x_0$ or $y = y_0$. It satisfies $|W_x| + |W_y| \le L/2$; fixed winding per unit length is $w_i = W_i/L$.
- **Honeycomb torus $H_{L,L}$** ($L \ge 2$ unit cells, $V = 2L^2$, bipartite $A, B$): unit cell $(x,y)$ has edges $e_0: A(x,y)\!-\!B(x,y)$, $e_1: A(x,y)\!-\!B(x-1,y)$, $e_2: A(x,y)\!-\!B(x,y-1)$. Letting $N_i = k_i L$ be the number of $e_i$-dimers, the cut fluxes satisfy $W_x = -k_1$, $W_y = -k_2$, and $k_0 = L - k_1 - k_2 = L + W_x + W_y$, with $k_0, k_1, k_2 \ge 0$ and $k_0 + k_1 + k_2 = L$. Fixed winding per unit length is $p_i = k_i/L$ (equivalently $w_x = W_x/L, w_y = W_y/L$).
- **Triangular torus $T^{\triangle}_{L_x, L_y}$** ($L_x, L_y$ even, $V = L_x L_y$, non-bipartite, edges $(1,0), (0,1), (1,-1)$): there is no $\mathbb{Z}^2$ height winding; winding lies in $\mathbb{Z}_2 \times \mathbb{Z}_2$ (4 parity sectors $(w_x, w_y) \in \{0,1\}^2$, counting dimer crossings mod 2 across $x=L_x-1 \to 0$ and $y=L_y-1 \to 0$).
- **Cubic torus $\mathbb{T}_L^3$** ($L \ge 4$ even, $V = L^3$, bipartite $B$: $x+y+z$ even, $W$: $x+y+z$ odd): $\mathbf{W} = (W_x, W_y, W_z) \in \mathbb{Z}^3$ is the signed flux of $B \to W$ dimers across a 2D plane of area $L^2$, satisfying $|W_x| + |W_y| + |W_z| \le L^2/2$. We explicitly distinguish zero winding $\mathbf{W}=(0,0,0)$, fixed flux per unit **area** $w_i = W_i/L^2$, and fixed $W_i/L = O(1)$ (which corresponds to $w_i = O(1/L) \to 0$).

Throughout, $H_2(p) = -p\ln p - (1-p)\ln(1-p)$ denotes the binary entropy in **nats**.

---

## 2. Summary of Main Results

| Lattice | Sector | Loop cutoff $\ell$ | Exact result / bound on $N_\ell(L)$ | Status |
|---|---|---|---|---|
| **Square** $T_{L,L}$ ($L\ge 4$ even) | Strict interior: $\|w_x\|+\|w_y\| < \frac12$ | Any even $\ell \ge 4$ | **$N_\ell(L) = 1$** | Exact theorem (Sec. 3.1) |
| **Square** $T_{L,L}$ ($L\ge 4$ even) | Boundary: $\|W_x\|+\|W_y\| = \frac{L}{2}$, $k=\|W_y\|$, $p=2\|w_y\|$ | Any even $\ell \ge 4$ | **$N_\ell(L) = \binom{L/2}{k}$** ($\sim \frac{1}{\sqrt{\pi p(1-p)L}} e^{\frac{L}{2}H_2(p)}$ for $0<p<1$; $1$ at corners $p=0,1$) | Exact theorem (Sec. 3.2) |
| **Honeycomb** $H_{L,L}$ ($L\ge 3$) | Strict interior: $k_0, k_1, k_2 \ge 1$ | Any even $\ell \ge 6$ | **$N_\ell(L) = 1$** | Exact theorem (Sec. 4.1) |
| **Honeycomb** $H_{L,L}$ ($L\ge 2$) | Boundary: one $k_i=0$, others $k, L-k$, $p=k/L$ | Any even $\ell \ge 6$ | **$N_\ell(L) = \binom{L}{k}$** ($\sim \frac{1}{\sqrt{2\pi p(1-p)L}} e^{L H_2(p)}$ for $0<p<1$; $1$ at corners) | Exact theorem (Sec. 4.2) |
| **Triangular** $T^{\triangle}_{L,L}$ | $\mathbb{Z}_2\times\mathbb{Z}_2$, $4\mid L$ | $\ell \in \{4, 6\}$ | **$N_\ell \ge 5$** in $(0,1),(1,0),(1,1)$ ($L\equiv 4\pmod 8$); **$N_\ell \ge 13$** in $(0,0)$ ($L\equiv 0\pmod 8$) | Exact lower bound (Sec. 5.1); upper bound open |
| **Triangular** $T^{\triangle}_{L,L}$ | All 4 sectors | $\ell = 4,6,8$ | $6\times 6$: **all 4 sectors $N_\ell = 1$**; $4\times 4, 4\times 6, 4\times 8$: **$N_8 = 1$** | Exact enumeration (Sec. 5.2); general-$L$ $N_8=1$ open |
| **Cubic** $\mathbb{T}_L^3$ ($L\ge 4$ even) | $\mathbf{W}=\mathbf{0}$ (and fixed $(w_x,0,0)$, $\|w_x\|<\frac13$) | $\ell = 4$ | **$N_4(L;\mathbf{0}) \ge \binom{L^2/3}{L^2/6} \sim \sqrt{\frac{6}{\pi}}\frac{2^{L^2/3}}{L}$** ($6\mid L$); **$\ge \exp(\frac{\ln 2}{3}L^2 - O(L))$** (all even $L\ge 4$) | Exact area-law bound (Sec. 6.1); upper bound open |
| **Cubic** $\mathbb{T}_L^3$ ($L\ge 4$ even) | $\mathbf{W}=\mathbf{0}$ ($4\mid L$), fixed $(w_x,w_y,0)$ with $\|w_x\|,\|w_y\|<\frac14$, or fixed $W_i/L$ | All $\ell \in \{4,6,8,10\}$ | **$N_\ell(L;\mathbf{0}) \ge \binom{L/2}{L/4}^2 \sim \frac{4}{\pi L}2^L$** ($4\mid L$; at $L\equiv 2\pmod 4$, $\binom{L/2}{(L-2)/4}^2$ in $(\pm\frac{L}{2},\pm\frac{L}{2},0)$) | Exact lower bound (Sec. 6.2); upper bound & $\ell\ge 12$ open |

**Key contrast with open planar/box results:**
- On open hole-free square and honeycomb patches, elementary flips connect all coverings (`arXiv:2303.04817`). On periodic tori, this remains true in the **strict interior** winding sectors, but **fails** on the boundary of the winding polygon, where $N_\ell(L)$ grows exponentially in $L$ for **every** fixed $\ell$ (because no homology-0 alternating cycle of any length exists).
- On open triangular parallelogram boxes, moves of length 4 and 6 already suffice (`arXiv:2304.10930`, Theorem `th:triangular`). On the periodic triangular torus, length 4 and 6 **fail** to be ergodic for every $4\mid L$ due to exact `2x4` butterfly-only frozen configurations (Sec. 5.1).
- On open cubic boxes $\mathbb{Q}_\mathbf{n}^3$, `arXiv:2304.10930` Theorem `th:counting` rules out isolated vertices at $\ell=6$ because boundary corners push the average dimers per unit cube above $2$. On the periodic torus $\mathbb{T}_L^3$, the average is **exactly** $2$, and we construct $\Omega(2^L/L)$ strictly isolated vertices in $\mathbf{W}=\mathbf{0}$ for **every** $\ell \in \{4, 6, 8, 10\}$ (Sec. 6.2).
- `arXiv:2508.03802` (*Phys. Rev. D* 112, 114512 (2025)) proved exponential-in-$L$ fragmentation at $\ell = 4$ in the **maximal-winding** sector $|W_z| = L^2/2$. Theorem 4A upgrades this to **area-law** $\exp(\frac{\ln 2}{3}L^2 - O(L))$ fragmentation at $\ell = 4$ in the **zero-winding** sector $\mathbf{W}=\mathbf{0}$, and Theorem 4B extends exponential-in-$L$ fragmentation in $\mathbf{W}=\mathbf{0}$ up to $\ell = 10$.

---

## 3. Theorem 1: Square Torus $T_{L,L}$ (and Rectangular $T_{L_x, L_y}$)

**Statement.** Let $L_x, L_y \ge 4$ be even integers and let $(W_x, W_y)$ be an admissible winding sector ($|W_x|/L_y + |W_y|/L_x \le \frac12$).
1. **Strict interior** ($|W_x|/L_y + |W_y|/L_x < \frac12$): $N_4^{\mathrm{sq}}(L_x, L_y; W_x, W_y) = 1$, hence $N_\ell^{\mathrm{sq}} = 1$ for all even $\ell \ge 4$.
2. **Boundary** ($|W_x|/L_y + |W_y|/L_x = \frac12$, specialized to $L_x = L_y = L$ and $k = |W_y| \in \{0,\dots,L/2\}$): every covering is an isolated vertex with respect to **all** homology-0 simple alternating cycles of any length, and
   $$N_\ell^{\mathrm{sq}}(L; W_x, W_y) = \binom{L/2}{k} \qquad \text{for all even } \ell \ge 4.$$
   At fixed boundary density $w_y = W_y/L$ with $p = 2|w_y| \in (0,1)$, Stirling's formula gives $N_\ell^{\mathrm{sq}}(L) \sim \frac{1}{\sqrt{\pi p(1-p)L}}\exp[\frac{L}{2}H_2(p)]$. At the 4 corners ($p \in \{0,1\}$), $N_\ell^{\mathrm{sq}} = 1$.

### 3.1 Proof (Strict Interior)

Define the Thurston height function $h_M$ on the dual torus faces $f(x,y) = [x,x+1]\times[y,y+1]$: crossing a primal edge oriented $B\to W$ with $B$ on the left changes $h_M$ by $+3$ if occupied in $M$ and $-1$ if empty. Every vertex is incident to one dimer and three empty edges, so the discrete curl around every primal vertex is $3 + 3(-1) = 0$.

- Crossing East from $f(x,0)$ to $f(x+1,0)$ crosses vertical edge $(x+1,0)\!-\!(x+1,1)$: for $x+1$ even, $(x+1,0)\in B$ lies on the right ($\Delta h = -3$ dimer, $+1$ empty); for $x+1$ odd, $(x+1,1)\in B$ lies on the left ($\Delta h = +3$ dimer, $-1$ empty). Comparing to all-empty ($0$), each dimer contributes $\mp 4$ matching its signed contribution to $W_y$, giving the period $\Delta_E h_M = -4W_y$.
- Crossing North from $f(0,y)$ to $f(0,y+1)$ similarly gives $\Delta_N h_M = +4W_x$.

Both identities and zero curl are verified numerically in `verify_theorems.py` on $T_{6,6}$.

Let $M_1 \neq M_2$ share the same $(W_x, W_y)$ with $|W_x|/L_y + |W_y|/L_x < \frac12$. Then $d = h_{M_1} - h_{M_2}$ is single-valued on $T_{L_x,L_y}^*$ and satisfies $d(f) \equiv 0 \pmod 4$ everywhere after fixing a base face $d(f_0) = 0$. Shift $h_{M_1}$ by a constant multiple of $4$ so that $\min_f d(f) = 0$, and let $m = \max_f d(f) \ge 4$ and $T = \{f : d(f) = m\}$.

For any $f \in T$ and adjacent $f' \notin T$, $d(f') \le m-4$ together with $|\Delta h_{M_i}| \in \{1,3\}$ forces $\Delta h_{M_1}(f\to f') = -3$ and $\Delta h_{M_2}(f\to f') = +1$. Form the directed graph $G_T$ on $T$ with edge $f \to f'$ whenever $f,f' \in T$ are adjacent and $\Delta h_{M_1}(f\to f') > 0$.

- **If some $f \in T$ has out-degree $0$ in $G_T$:** then $\Delta h_{M_1}(f\to f') < 0$ for all four neighbors $f'$, which holds iff the two $B$-on-left boundary edges are empty ($-1$) and the two $B$-on-right boundary edges are dimers ($-3$). Thus $f$ is a down-flippable plaquette in $M_1$; flipping it changes $h_{M_1}(f)$ (and hence $d(f)$) by $-4$, preserving $\min d \ge 0$ and strictly decreasing $(\max d - \min d, |T|)$ lexicographically.
- **If every $f \in T$ has out-degree $\ge 1$ in $G_T$:** then $G_T$ contains a directed cycle $\gamma$ whose every step has $\Delta h_{M_1} \in \{+1, +3\}$. Color dual faces by $(x+y)\bmod 2 \in \{0,1\}$. On type-$0$ faces, E/W steps have $B$ on the left (positive only for $+3$) and N/S steps have $B$ on the right (positive only for $+1$); on type-$1$ faces the two swap. Let $a_0$ (resp. $b_0$) be the number of E/W (resp. N/S) steps leaving type-$0$ faces, and $a_1$ (resp. $b_1$) be the number of N/S (resp. E/W) steps leaving type-$1$ faces. Since $\gamma$ alternates face colors, $a_0 + b_0 = a_1 + b_1$. Total horizontal steps are $n_E + n_W = a_0 + b_1$, total vertical steps are $n_N + n_S = a_1 + b_0$, and
  $$\Delta h_{M_1}(\gamma) = 3a_0 + b_0 + 3a_1 + b_1 = 2(a_0+b_1) + 4a_1 = 2(a_1+b_0) + 4a_0.$$
  Let $(p,q)\in\mathbb{Z}^2$ be the homology class of $\gamma$. Then $n_E + n_W \ge |p|L_x$ and $n_N + n_S \ge |q|L_y$, so $\Delta h_{M_1}(\gamma) \ge 2\max(|p|L_x, |q|L_y)$. Since $\Delta h_{M_1}(\gamma) > 0$ and $h_{M_1}$ has zero curl, $(p,q)\neq (0,0)$. On the other hand, by the period identities,
  $$\Delta h_{M_1}(\gamma) = 4(qW_x - pW_y) \le 4\left(\frac{|W_x|}{L_y}|q|L_y + \frac{|W_y|}{L_x}|p|L_x\right) \le 4\left(\frac{|W_x|}{L_y} + \frac{|W_y|}{L_x}\right)\max(|p|L_x, |q|L_y) < 2\max(|p|L_x, |q|L_y),$$
  contradiction.

By lexicographic induction, $M_1$ reaches $M_2$ by elementary 4-cycle flips. $\square$

*(Remark: This gives a self-contained proof on tori without relying on the unopened proof of Saldanha–Tomei–Casarin–Romualdo (1995), cited as secondary in `arXiv:2307.08332`.)*

### 3.2 Proof (Boundary)

By $D_4$ symmetry take $W_x, W_y \ge 0$ with $W_x + W_y = L/2$ and $k = W_y$. Let $N_{\pm\hat x}, N_{\pm\hat y}$ be the total counts of $B\to W$ dimers along the four lattice directions. Averaging the cut fluxes over all $L$ cuts gives $L W_x = N_{+\hat x} - N_{-\hat x}$ and $L W_y = N_{+\hat y} - N_{-\hat y}$, while $N_{+\hat x} + N_{-\hat x} + N_{+\hat y} + N_{-\hat y} = L^2/2$. Thus $W_x + W_y = L/2$ holds **iff** $N_{-\hat x} = N_{-\hat y} = 0$, i.e., every dimer connects a site with $x+y$ even to $(x+1,y)$ or $(x,y+1)$.

This decomposes $T_{L,L}$ into $L/2$ disjoint diagonal zigzag strips $S_j = \{(x,y) : x+y \in \{2j, 2j+1\}\pmod L\}$ ($j=0,\dots,L/2-1$). Each strip is a single even cycle of length $2L$ admitting exactly two matchings: all $+\hat x$ (contributes $(1,0)$ to $(W_x,W_y)$) or all $+\hat y$ (contributes $(0,1)$). Choosing $k$ strips of type $+\hat y$ yields exactly $\binom{L/2}{k}$ matchings.

For any such matching $M$, every dimer oriented $B\to W$ has $\Delta(x+y) = +1$, while every empty edge oriented $W\to B$ has $\Delta(x+y) \in \{-1, +1\}$. In any homology-0 simple alternating cycle of length $2m$, the total $\Delta(x+y)$ is $0$, so the $m$ empty edges must **all** satisfy $\Delta(x+y) = -1$. Consequently every step stays inside a single strip $S_j$, where the only simple cycle is the entire strip of homology $(1,-1) \neq (0,0)$. Hence no homology-0 alternating cycle of any length exists, and $N_\ell^{\mathrm{sq}}(L; W_x, W_y) = \binom{L/2}{k}$ for all even $\ell \ge 4$. $\square$

*(Check: on rectangular $T_{4,6}$, the boundary condition $|W_x|/6 + |W_y|/4 = 1/2$ has only the corners $(\pm 3, 0)$ and $(0, \pm 2)$, so every non-corner sector including $(\pm 1, \pm 1)$ is strictly interior and has $N_4 = 1$, matching Sec. 7. On $T_{8,8}$, `verify_theorems.py` confirmed zero homology-0 cycles of length $\le 12$ for all $k=0,\dots,4$.)*

---

## 4. Theorem 2: Honeycomb Torus $H_{L,L}$

**Statement.** Let $L \ge 2$ and let $(k_0, k_1, k_2) \in \mathbb{Z}_{\ge 0}^3$ satisfy $k_0 + k_1 + k_2 = L$.
1. **Strict interior** ($k_0, k_1, k_2 \ge 1$, requiring $L \ge 3$): $N_6^{\mathrm{hc}}(L; k_0, k_1, k_2) = 1$, hence $N_\ell^{\mathrm{hc}} = 1$ for all even $\ell \ge 6$.
2. **Boundary** (one $k_i = 0$ and the other two equal $k, L-k$): every covering is isolated with respect to **all** homology-0 simple alternating cycles of any length, and
   $$N_\ell^{\mathrm{hc}}(L) = \binom{L}{k} \qquad \text{for all even } \ell \ge 6.$$
   At fixed $p = k/L \in (0,1)$, $N_\ell^{\mathrm{hc}}(L) \sim \frac{1}{\sqrt{2\pi p(1-p)L}}\exp[L H_2(p)]$; at the 3 corners ($p\in\{0,1\}$), $N_\ell^{\mathrm{hc}} = 1$.

### 4.1 Proof (Strict Interior)

Define the dual height $h_M$ on hexagons $H(x,y)$ (bounded CCW by $A(x,y)\xrightarrow{e_0} B(x,y)\xrightarrow{-e_2} A(x,y+1)\xrightarrow{e_1} B(x-1,y+1)\xrightarrow{-e_0} A(x-1,y+1)\xrightarrow{e_2} B(x-1,y)\xrightarrow{-e_1} A(x,y)$): crossing an edge oriented $A\to B$ with $A$ on the left changes $h_M$ by $+2$ if occupied in $M$ and $-1$ if empty. Every vertex has 1 dimer and 2 empty edges, so the curl around every triangular dual plaquette is $2 + 2(-1) = 0$.

The three outgoing type-I steps from $H(x,y)$ are $v_0 = (1,-1)$ (across $e_0$ of $(x,y)$), $v_1 = (0,1)$ (across $e_1$ of $(x,y+1)$), and $v_2 = (-1,0)$ (across $e_2$ of $(x-1,y+1)$), with $\Delta h_M \in \{+2, -1\}$; the three type-II steps are $-v_i$ with $\Delta h_M \in \{-2, +1\}$. Summing along a closed loop of $L$ steps in direction $v_i$ crosses $L$ edges of type $e_i$, of which $k_i$ are dimers, giving
$$\Delta h_M(L v_i) = 2k_i - (L - k_i) = 3k_i - L = L(3p_i - 1), \qquad p_i = k_i/L \in (0,1).$$
(Verified with zero curl and exact local-max characterization in `verify_theorems.py` on $H_{3,3}$ interior $(1,1,1)$ and $H_{5,5}$ corners.)

Since $v_0 + v_1 + v_2 = 0$ and $\sum_i (3p_i - 1) = 0$, there exists a unique linear function $\lambda$ on $\mathbb{Z}^2$ with $\lambda(v_i) = 3p_i - 1$. The tilted height $\tilde h_M = h_M - \lambda$ is **single-valued** on the torus, and its step increments are:
- Type-I ($+v_i$): $+3(1-p_i) > 0$ (dimer) or $-3p_i < 0$ (empty).
- Type-II ($-v_i$): $+3p_i > 0$ (empty) or $-3(1-p_i) < 0$ (dimer).

Because $p_i \in (0,1)$, $\Delta\tilde h_M$ has the exact same sign as $\Delta h_M$ on every dual edge (and never vanishes).

Given $M_1 \neq M_2$ in the same interior sector, shift $h_{M_1}$ so that $d = h_{M_1} - h_{M_2}$ (single-valued, divisible by $3$) has $\min d = 0$ and $m = \max d \ge 3$, and let $T = \arg\max d$. Pick $f^* \in T$ maximizing the single-valued function $\tilde h_{M_1}$ over $T$. For every neighbor $f'$ of $f^*$:
- if $f' \in T$, $\Delta\tilde h_{M_1}(f^*\to f') \le 0 \implies \Delta h_{M_1}(f^*\to f') < 0$;
- if $f' \notin T$, $d(f') \le m - 3$ together with $|\Delta h_{M_i}| \in \{1,2\}$ forces $\Delta h_{M_1}(f^*\to f') < 0$ ($-1$ on type-I, $-2$ on type-II).

Thus all three type-I edges of $f^*$ are empty and all three type-II edges are dimers: $f^*$ is a down-flippable hexagon in $M_1$. Flipping it lowers $d(f^*)$ by $3$ (preserving $\min d \ge 0$) and strictly decreases $(\max d - \min d, |T|)$ lexicographically until $M_1 = M_2$. $\square$

### 4.2 Proof (Boundary)

By $C_3$ symmetry set $k_1 = 0$, $k_2 = k$, $k_0 = L-k$. Then no $e_1$-dimer exists, so every dimer preserves $x$. The $L$ columns $x = 0,\dots,L-1$ decouple into $L$ independent even cycles of length $2L$, each matched entirely by $e_0$ or entirely by $e_2$, yielding $\binom{L}{k}$ matchings. In any such matching, orienting dimers $A\to B$ gives $\Delta x = 0$ on every dimer, and orienting empty edges $B\to A$ gives $\Delta x \in \{0, +1\}$ (with $+1$ on empty $e_1$-edges). Thus any homology-0 simple alternating cycle satisfies $\sum \Delta x = 0 \implies \Delta x = 0$ on every step, confining it to a single column, whose only simple cycle has length $2L$ and homology $(0,\pm 1)\neq (0,0)$. Hence $N_\ell^{\mathrm{hc}}(L) = \binom{L}{k}$ for all even $\ell \ge 6$. $\square$

---

## 5. Triangular Torus $T^{\triangle}_{L_x, L_y}$

### 5.1 Theorem 3: Non-Ergodicity for $\ell = 4$ and $\ell = 6$ (All $4 \mid L$)

Construct the periodic butterfly-only tiling ($r=0$) by translating the 4-dimer cell (periods $\mathbf{p}_1 = (2,0)$, $\mathbf{p}_2 = (0,4)$; invariant under $(1,2)$):
$$((0,0),(0,1)), \quad ((0,2),(1,1)), \quad ((0,3),(-1,4)), \quad ((1,2),(1,3)).$$
Applying the $C_3$ rotation $R(x,y) = (-y, x+y)$ yields three orientations $r \in \{0, 1, 2\}$ (matching the butterfly-only reference motif of `arXiv:2303.04817` Fig. 5, here embedded periodically). Orientation $r=0$ fits $T^{\triangle}_{L_x,L_y}$ iff $2\mid L_x$ and $4\mid L_y$ (4 distinct translates, winding $((L_y/4)\bmod 2,\, (L_x/2)\bmod 2)$); $r=1$ fits iff $4\mid L_x$ and $2\mid L_y$ (4 translates); $r=2$ fits iff $4\mid L_x$ and $4\mid L_y$ (4 translates).

**Claim (verified exhaustively in `verify_theorems.py`):** Every butterfly-only tiling has **zero** homology-0 alternating cycles of length $\le 6$ (shortest homology-0 cycles have length $8$, and flipping one 8-cycle creates 4-cycles, proving it lies in a distinct component from all butterfly-only states). Because any cycle of length $\le 6$ has diameter $\le 3$, checking $T^{\triangle}_{8,8}$ proves zero homology-0 cycles of length $\le 6$ for **all** $(L_x, L_y)$ with $L_x, L_y \ge 8$ admitting orientation $r$; checking $4\times 4, 4\times 6, 4\times 8, 6\times 4, 6\times 8$ covers all smaller torus sizes. Consequently, on square-shaped $T^{\triangle}_{L,L}$ with $4\mid L$:
- If $L \equiv 4 \pmod 8$: $r=0,1,2$ place $4$ isolated states each in $(1,0)$, $(0,1)$, and $(1,1)$, so $N_4^{\triangle}(L), N_6^{\triangle}(L) \ge 5$ in each of those three sectors (e.g., $4\times 4, 12\times 12$).
- If $L \equiv 0 \pmod 8$: all $12$ isolated states lie in $(0,0)$, so $N_4^{\triangle}(L), N_6^{\triangle}(L) \ge 13$ in $(0,0)$ (e.g., $8\times 8$).

Note that this does **not** grow with $L$ (only $12$ distinct translates exist for fixed $r\in\{0,1,2\}$). Whether additional families give growing $N_4^{\triangle}(L)$ or $N_6^{\triangle}(L)$, or whether $N_8^{\triangle}(L)=1$ holds for all even $L\ge 4$, remains open.

### 5.2 Exact Enumeration on Triangular Tori

From `enum_results.txt` (and `tri_6x6.out`, generated by `dimer_enum.cpp`, runtime 8m43s for $6\times 6$):

- **$4\times 4$** (1,920 matchings): $\ell = 4, 6$: $(0,0)$ has $N_\ell = 1$ ($576$); $(0,1),(1,0),(1,1)$ each have **$N_\ell = 5$** (sizes `444, 4x1`, matching $r=1,0,2$ above). At $\ell = 8$: all 4 sectors have $N_8 = 1$.
- **$4\times 6$** (59,040 matchings): $\ell = 4, 6$: $(0,0),(0,1),(1,0)$ have $N_\ell = 1$ ($16720, 12592, 15696$); $(1,1)$ has **$N_\ell = 5$** (sizes `14028, 4x1`, matching $r=1$). At $\ell = 8$: all 4 sectors have $N_8 = 1$.
- **$4\times 8$** (1,826,944 matchings; previous `dimer_enum` run, raw stdout not archived in `enum_results.txt`; total count confirmed independently by Kasteleyn determinant and the 12 isolated states `(0,0):4, (0,1):8` confirmed independently by butterfly check): $\ell = 4, 6$: $(0,0)$ has **$N_\ell = 5$** (sizes `520252, 4x1`, matching $r=0$); $(0,1)$ has **$N_\ell = 9$** (sizes `389176, 8x1`, matching $r=1,2$); $(1,0),(1,1)$ have $N_\ell = 1$. At $\ell = 8$: all 4 sectors have $N_8 = 1$.
- **$6\times 6$** (10,045,824 matchings; `tri_6x6.out`): since $4 \nmid 6$, no `2x4` butterfly-only tiling fits, and **all 4 sectors have $N_4 = N_6 = N_8 = 1$** (sector sizes: $2514112$ for $(0,0),(0,1),(1,0)$ and $2503488$ for $(1,1)$).

*(Exact butterfly-only counts from `verify_theorems.py` account for 100% of all isolated vertices observed on $4\times 4, 4\times 6, 4\times 8$, and $6\times 6$.)*

---

## 6. Periodic 3D Cubic Torus $\mathbb{T}_L^3$

### 6.1 Theorem 4A: Area-Law Exponential Lower Bound for $\ell = 4$ (All Even $L \ge 4$)

**Statement.** On the periodic cubic torus $\mathbb{T}_L^3$, for $\ell = 4$ (elementary square plaquette flips only):
1. **Exact density-$1/3$ ($6 \mid L$):**
   $$N_4^{\mathrm{cubic}}(L;\, \mathbf{W}=\mathbf{0}) \ge \binom{L^2/3}{L^2/6} \sim \sqrt{\frac{6}{\pi}}\,\frac{2^{L^2/3}}{L} = \exp\!\left(\frac{\ln 2}{3}L^2 - \ln L + O(1)\right).$$
   For fixed flux per unit area $(w_x, 0, 0)$ with $|w_x| < \frac13$ (even $W_x = w_x L^2$),
   $$N_4^{\mathrm{cubic}}(L;\, W_x, 0, 0) \ge \binom{L^2/3}{\frac12(L^2/3 + W_x)} \sim \sqrt{\frac{3}{2\pi p(1-p)}}\,\frac{1}{L}\exp\!\left[\frac{L^2}{3} H_2(p)\right], \qquad p = \frac12 + \frac32 w_x.$$
2. **Exact density-$1/4$ ($4 \mid L$):**
   $$N_4^{\mathrm{cubic}}(L;\, \mathbf{W}=\mathbf{0}) \ge \binom{L^2/4}{L^2/8} \sim \sqrt{\frac{8}{\pi}}\,\frac{2^{L^2/4}}{L} = \exp\!\left(\frac{\ln 2}{4}L^2 - \ln L + O(1)\right).$$
3. **All even $L \ge 4$ (patched density-$1/3$ families):** Using width-4 seams and a $4\times 4$ corner gadget (zero extra $x$-lines), there exist independent sets $S \subset \mathbb{Z}_L^2$ of size $|S| = \frac13 L(L-4)$ for all $L = 6k+4$ ($k\ge 1$) and $|S| = \frac13 L(L-8)$ for all $L = 6k+14$ ($k\ge 0$), yielding $W_y = W_z = 0$ identically, zero 4-cycles for all $2^{|S|}$ independent $x$-line shifts, and $|S_B| = |S_W| = |S|/2$. Combined with (1) and (2) (which cover $L=4,8$ and all $6\mid L$), **every** even $L \ge 4$ satisfies
   $$N_4^{\mathrm{cubic}}(L;\, \mathbf{W}=\mathbf{0}) \ge \binom{|S|}{|S|/2} = \exp\!\left(\frac{\ln 2}{3}L^2 - O(L)\right),$$
   and every fixed $(w_x, 0, 0)$ with $|w_x| < \frac13$ (subject to even $W_x = w_x L^2$, since $|S|$ is always even; likewise fixed $W_x/L$) satisfies $N_4^{\mathrm{cubic}}(L; W_x, 0, 0) \ge \exp\!\left[\frac{L^2}{3} H_2(\frac12 + \frac32 w_x) - O(L)\right]$ for all sufficiently large even $L$.

*(Concrete zero-winding lower bounds: $L=4$: $6$; $L=6$: $924$; $L=8$: $12{,}870$; $L=10$: $184{,}756$; $L=12$: $3.225\times 10^{13}$; $L=14$: $4.012\times 10^7$; $L=16$: $1.833\times 10^{18}$; $L=18$: $2.486\times 10^{31}$.)*

#### Construction and Proof

Every 4-cycle in a close-packed dimer covering of $\mathbb{T}_L^3$ ($L\ge 4$) consists of two parallel dimers separated by one lattice vector perpendicular to their axis. In all constructions below, $S \subset \mathbb{Z}_L^2$ is an independent set (no two $(y,z)\in S$ at Manhattan distance $1$), and each $(y,z)\in S$ carries a straight 1D line of $x$-dimers `((x+a_{y,z},y,z),(x+a_{y,z}+1,y,z))` ($x$ even) with an independent binary phase $a_{y,z} \in \{0,1\}$. On the complement $\mathbb{Z}_L^2 \setminus S$, even-$x$ slices carry a matching $M_0$ and odd-$x$ slices carry a matching $M_1$ such that $M_0, M_1$ are edge-disjoint and neither contains two parallel adjacent dimers. Thus zero 4-cycles hold for **all** $2^{|S|}$ choices of $\{a_{y,z}\}$: every such covering is an isolated vertex of $\mathcal{G}_4(\mathbb{T}_L^3)$! Moreover, each line contributes $(-1)^{y+z+a_{y,z}}$ to $W_x$, so whenever $|S_B| = |S_W|$, choosing $a_{y,z}$ gives exact $W_x = 0$ in $\binom{|S|}{|S|/2}$ ways.

- **Case $6 \mid L$:** Set $S = \{(y,z) : y+z \equiv 0 \pmod 3\}$ ($|S| = L^2/3$, independent since shifting $y$ or $z$ by $\pm 1$ changes $y+z$ by $\pm 1$). For $(y,z)$ with $y+z \equiv 1 \pmod 3$, place a $y$-dimer $((x,y,z),(x,y+1,z))$ if $x$ is even ($M_0$) and a $z$-dimer $((x,y,z),(x,y,z+1))$ if $x$ is odd ($M_1$), covering all $y+z \equiv 2 \pmod 3$ sites exactly once. No two $y$-dimers lie at distance $1$ (shifting $x$ hits odd $x$; shifting $z$ changes $y+z$ by $\pm 1$); symmetrically for $z$-dimers. On slice $y = y_0$, $W_y = \frac{L}{2}\sum_{z:\,y_0+z\equiv 1\,(3)} (-1)^{y_0+z} = 0$ because $L/3$ is even and consecutive $z$ alternate parity; similarly $W_z = 0$. Since $|S| = L^2/3$ is even and $6\times 6$ tiles have 6 even and 6 odd sites in $S$, $|S_B|=|S_W|=L^2/6$. *(Has 6-cycles: `c6_x<2 = 72` on $L=6$, `288` on $L=12$.)*

- **Case $4 \mid L$ (period $2\times 2\times 4$, from `v[12]`):** For even $z$, let $z_2 = (z/2)\bmod 2$: sites with $y - z_2 \equiv 1 \pmod 2$ are $x$-lines ($|S| = L^2/4$); sites with $y - z_2 \equiv 0 \pmod 2$ carry $z$-dimers to $z + \mathrm{dz}$ where $\mathrm{dz} = -1$ if $x + (y-z_2)/2 + z_2$ is even and $+1$ if odd. For odd $z$, let $z_2 = ((z-1)/2)\bmod 2$: place $y$-dimers $((x,y,z),(x,y+1,z))$ for even $y$ with $x + y/2 + z_2 \equiv 0 \pmod 2$. Shifting any $x$-dimer by $\pm\hat y,\pm\hat z$ hits non-$x$-lines; shifting any $y$-dimer by $\pm\hat x$ flips $x$-parity and by $\pm\hat z$ hits even $z$; shifting any $z$-dimer by $\pm\hat x$ flips $\mathrm{dz}$ (antiparallel) and by $\pm\hat y$ hits an $x$-line. Verified on $L=4, 8, 12$ in `verify_theorems.py`.

- **Patched cases $L = 6k+4$ ($k\ge 1$, seam list `[L-4]`) and $L = 6k+14$ ($k\ge 0$, seam list `[3, L-4]`):** Replace the periodic mod-3 bulk by bulk bands whose widths are positive multiples of $3$ (phase $0 \to 2$), bridged by width-4 $y$-seams (each tiling blocks of 3 columns) with
  $$S_s = \{(1,1),(3,1)\}, \quad M_{0,s} = \{((0,0),z),\, ((1,2),z),\, ((2,0),y),\, ((2,1),z)\},$$
  $$M_{1,s} = \{((0,0),y),\, ((0,1),z),\, ((1,2),y),\, ((2,0),z),\, ((3,2),z)\}$$
  (plus the forced bulk edge $((3,2),(4,2))$ in $M_0$, where $((a,b),d)$ denotes the unit edge from $(a,b)$ in direction $+d$), transposed $z$-seams ($y\leftrightarrow z, M_0\leftrightarrow M_1$), and the exact $4\times 4$ corner patch (`CM0`, `CM1` in `verify_theorems.py`, with **zero** extra $x$-lines):
  - `CM0`: `((4,3),(3,3)), ((0,0),(0,1)), ((0,2),(1,2)), ((1,4),(1,3)), ((1,1),(2,1)), ((2,0),(3,0)), ((2,2),(2,3)), ((3,1),(3,2))`.
  - `CM1`: `((4,1),(3,1)), ((0,0),(1,0)), ((0,2),(0,3)), ((1,1),(1,2)), ((1,3),(2,3)), ((2,0),(2,1)), ((2,2),(3,2)), ((3,4),(3,3))`.
  (Indices relative to seam origin $(y_s, z_s)$; index $4$ exits to $(y_s+4, \cdot)$ or $(\cdot, z_s+4)$.)

  *Counts and balance:* For $L=6k+4$, $|S| = \frac13(L-4)^2 + 2\cdot\frac23(L-4) = \frac13 L(L-4)$; each seam has $2k$ (even) blocks of 3 columns with alternating parity, so $|S_B|=|S_W|$. For $L=6k+14$, the two bulk bands have widths $3$ and $6k+3$ (both odd multiples of $3$), giving $|S| = \frac13(L-8)^2 + 4\cdot\frac23(L-8) = \frac13 L(L-8)$; the four bulk rectangles contribute $(-1+1+1-1)=0$ to $\sum_S (-1)^{y+z}$, and each seam contributes $\pm(2-2)=0$, so $|S_B|=|S_W|$.

  *Vanishing $W_y, W_z$:* For any $c_0$, $W_y(c_0+1)-W_y(c_0) = \sum_{x\in\{0,1\}}\sum_{z:\,(c_0+1,z)\notin S}(-1)^{x+c_0+1+z} = 0$ identically (the $x=0$ and $x=1$ terms cancel), so $W_y(c_0)$ is independent of $c_0$. At $c_0 = 0$: for $L=6k+4$, the bulk gives $2k$ alternating terms summing to $0$, and the $z$-seam contributes $(x=0, z=L-2, +1)$ and $(x=1, z=L-4, -1)$, sum $0$; for $L=6k+14$, the two bulk bands give $-1$ and $+1$ (sum $0$), and the two $z$-seams at $z_s=3$ and $z_s=L-4$ give $(-1,+1)$ and $(+1,-1)$ (sum $0$). By $(y\leftrightarrow z, M_0\leftrightarrow M_1)$ symmetry, $W_z(c_0) = -W_y(c_0) = 0$.

  *Zero 4-cycles:* Every radius-1 local configuration occurring for any $k\ge 1$ ($L=6k+4$) or $k\ge 0$ ($L=6k+14$) already occurs in $L=10$ or $L\in\{14,20\}$ (since all bulk band widths are $\ge 3 > 2$). `verify_theorems.py` verified zero 4-cycles on $2\times L\times L$ for $L=10,16,22,28,14,20,26,32$ and on the full 3D tori $\mathbb{T}_{10}^3$ and $\mathbb{T}_{14}^3$. $\square$

*(Comparison of sizes: for $L=4,8,20$, density-$1/4$ gives larger $|S|$ than patched density-$1/3$; for $L=10,14$, patched gives $|S|=20,28$; for $L=16,32$, they tie; for all $L\ge 22$ with $6\mid(L-4)$ and all $L\ge 38$ with $6\mid(L-2)$, patched exceeds $L^2/4$.)*

---

### 6.2 Theorem 4B: Exponential-in-$L$ Isolated Vertices for All $\ell \in \{4, 6, 8, 10\}$

**Statement.** On the periodic cubic torus $\mathbb{T}_L^3$ (even $L \ge 4$), for every $\ell \in \{4, 6, 8, 10\}$:
1. If $4 \mid L$,
   $$N_\ell^{\mathrm{cubic}}(L;\, \mathbf{W}=\mathbf{0}) \ge \binom{L/2}{L/4}^2 \sim \frac{4}{\pi L}\,2^L = \exp\!\left(L\ln 2 - \ln L + O(1)\right).$$
   (For $L \equiv 2\pmod 4$, the same family gives $\binom{L/2}{(L-2)/4}^2$ isolated vertices in each sector $(\pm L/2, \pm L/2, 0)$, where $W_i/L^2 = \pm 1/(2L) \to 0$.)
2. For fixed flux per unit area $(w_x, w_y, 0)$ with $|w_x|, |w_y| < \frac14$ (subject to parity $2w_i L \equiv L/2 \pmod 2$),
   $$N_\ell^{\mathrm{cubic}}(L;\, w_x L^2, w_y L^2, 0) \ge \binom{L/2}{k_+}\binom{L/2}{m_+} \sim \frac{1}{\pi L\sqrt{p_x(1-p_x)p_y(1-p_y)}}\exp\!\left[\frac{L}{2}\bigl(H_2(p_x)+H_2(p_y)\bigr)\right],$$
   with $p_{x,y} = \frac12 + 2w_{x,y}$ and $k_+ = p_x L/2$, $m_+ = p_y L/2$. For fixed $W_i/L = \alpha_i = O(1)$ (and $W_z=0$), the bound remains $\sim \frac{4}{\pi L}\,2^L$.

#### Construction and Proof

Choose $(\mathbf{c}, \mathbf{d}) \in \{0,1\}^{L/2} \times \{0,1\}^{L/2}$ freely. Fill each layer $z$ with a 2D staggered square-lattice matching:
- Even layer $z = 2k$: $x$-dimers `((x,y,2k),(x+1,y,2k))` for $x+y \equiv c_k \pmod 2$. Oriented $B\to W$, **every** dimer in layer $2k$ equals $(-1)^{c_k}\hat x$, contributing $(-1)^{c_k} L/2$ to $W_x$.
- Odd layer $z = 2k+1$: $y$-dimers `((x,y,2k+1),(x,y+1,2k+1))` for $x+y \equiv d_k \pmod 2$. Oriented $B\to W$, **every** dimer in layer $2k+1$ equals $-(-1)^{d_k}\hat y$, contributing $-(-1)^{d_k} L/2$ to $W_y$.
- There are no $z$-dimers, so $W_z = 0$ identically.

All $2^L$ configurations are distinct (for $L\ge 4$), and choosing $k_+$ entries $c_k=0$ and $m_+$ entries $d_k=1$ yields $\binom{L/2}{k_+}\binom{L/2}{m_+}$ configurations in sector $(W_x, W_y, 0)$ with $W_x = (2k_+ - L/2)L/2$ and $W_y = (2m_+ - L/2)L/2$.

We prove **no homology-0 simple alternating cycle $\gamma$ of length $2m \le 10$ ($m \le 5$) exists** for any $(\mathbf{c}, \mathbf{d})$. Orient all $m$ dimers of $\gamma$ from $B\to W$ and all $m$ empty edges from $W\to B$; because $\gamma$ is homology-0, the sum of all $2m$ unit displacement vectors equals $\mathbf{0}$. Let $n_z$ be the number of empty $z$-steps (since there are no $z$-dimers, every $z$-step is empty). Because $\gamma$ closes in $z$ and $n_z \le m \le 5$, $n_z$ is even and $n_z \in \{0, 2, 4\}$.

- **$n_z = 0$:** $\gamma$ stays in one staggered layer, say even $z = 2k$. All $m$ dimers have the same unit vector $\mathbf{u} = (-1)^{c_k}\hat x$, so the $m$ empty edges must sum to $-m\mathbf{u}$, forcing **every** empty edge to equal $-\mathbf{u}$. This retraces the preceding dimer backwards, impossible in a simple cycle.
- **$n_z = 2$:** $\gamma$ alternates between two adjacent layers $z, z+1$ (one even, one odd) with $m_z \ge 1$ and $m_{z+1} \ge 1$ dimers ($m_z + m_{z+1} = m$). Because all dimers in $z$ share one unit vector along $\hat x$ (or $\hat y$) and all dimers in $z+1$ share one unit vector along the **orthogonal** axis, $|\Delta x_{\mathrm{dim}}| + |\Delta y_{\mathrm{dim}}| = m_z + m_{z+1} = m$. Only $m - n_z = m - 2 < m$ empty horizontal edges remain, contradiction.
- **$n_z = 4$ (so $m \in \{4, 5\}$):** The sequence of four $z$-steps in $\{\pm 1\}$ sums to $0$, so up to cyclic shift and reflection $z\mapsto -z$ there are only two possibilities, each decomposing $\gamma$ into $4$ horizontal segments (each containing $\ge 1$ dimer):
  1. `+-+-` ($z \to z+1 \to z \to z+1 \to z$): again only two adjacent layers of opposite parity, so $|\Delta x_{\mathrm{dim}}| + |\Delta y_{\mathrm{dim}}| = m > m - 4$, contradiction.
  2. `++--` ($z \to z+1 \to z+2 \to z+1 \to z$): the middle layer $z+1$ is visited twice, so $m_{z+1} \ge 2$. All dimers in $z+1$ share the same unit vector orthogonal to those of $z$ and $z+2$ (say $\pm\hat y$), so $|\Delta y_{\mathrm{dim}}| = m_{z+1} \ge 2$. Only $m - 4 \le 1 < 2$ empty horizontal edges remain, contradiction. $\square$

*(Check: `verify_theorems.py` exhaustively confirmed zero homology-0 cycles of length $\le 10$ across all 16 local `(c0,d0,c1,d1)` patterns on $L=12$.)*

#### Sharpness at $\ell = 12$ (and why slab-melting fails!)

The proof fails precisely at $m = 6$ ($\ell = 12$): whenever $c_k \neq c_{k+1}$, there exists a homology-0 alternating 12-cycle traversing $z=2k, 2k+1, 2k+2$ with dimer counts `{2k: 2, 2k+1: 2, 2k+2: 2}` (explicitly found on $L=12$ by `verify_theorems.py`: `[(0,0,0),(1,0,0),(1,1,0),(2,1,0),(2,1,1),(2,0,1),(2,0,2),(1,0,2),(1,1,2),(0,1,2),(0,1,1),(0,0,1)]`). Flipping this single 12-cycle on $L=12$ immediately unlocks short homology-0 cycles of lengths **4, 6, and 8** (`{4: 4, 6: 2, 8: 15}` counted from `x=0,1, y=0, z=0..11`). Thus staggered-layer interfaces cannot be treated as frozen under repeated $\ell \ge 12$ moves, and whether $N_\ell^{\mathrm{cubic}}(L;\mathbf{0})$ stays exponential in $L$ for $\ell \ge 12$ remains open.

---

## 7. Exact Enumeration Summary (`enum_results.txt` & `tri_6x6.out`)

All runs below were executed with `submission/PC-003630/dimer_enum` (exact MRV matching enumerator with `Key128` edge bitset, open-addressing hash map, per-sector DSU, and fatal `exit(3)` assertion if any flipped matching is missing).

| Lattice | $V, E$ | Total matchings | Sectors | Key $N_\ell$ verification |
|---|---:|---:|---:|---|
| Square $4\times 4$ | 16, 32 | 272 | 13 | Matches `2307.08332` ($T(4,4,4)$, the $4\times 4$ square torus with twist $4$: 12 singletons + 5 non-singletons = 17 components); interior `N_4=N_6=N_8=1`, boundary `k=1`: `2x1` |
| Square $4\times 6$ | 24, 48 | 3,108 | 15 | All 15 sectors have `N_4=N_6=N_8=1` (corners `(-3,0),(0,-2)` are size 1; all other 13 sectors are strictly interior!) |
| Square $6\times 6$ | 36, 72 | 90,176 | 25 | Interior: `N_4=N_6=N_8=1`; boundary `k=1,2`: `3x1`; corners `k=0,3`: `1` |
| Honeycomb $3\times 3$ | 18, 27 | 42 | 10 | Interior `(-1,-1)`: `N_6=N_10=1` (21 states); boundary `k=1,2`: `3x1`; corners: `1` |
| Honeycomb $4\times 4$ | 32, 48 | 417 | 15 | Interior (3 sectors): `N_6=N_10=N_14=1` (124); boundary: `4x1, 6x1`; corners: `1` |
| Honeycomb $5\times 5$ | 50, 75 | 7,623 | 21 | Interior (6 sectors): `N_6=N_10=N_14=1` (605, 1905); boundary: `5x1, 10x1`; corners: `1` |
| Honeycomb $6\times 6$ | 72, 108 | 263,640 | 28 | Interior (10 sectors): `N_6=N_10=1` (2736, 20586, 131727); boundary: `6x1, 15x1, 20x1`; corners: `1` |
| Triangular $4\times 4$ | 16, 48 | 1,920 | 4 | $\ell=4,6$: `(0,0):1`, others `5 (444,4x1)`; $\ell=8$: all `1` |
| Triangular $4\times 6$ | 24, 72 | 59,040 | 4 | $\ell=4,6$: `(1,1):5 (14028,4x1)`, others `1`; $\ell=8$: all `1` |
| Triangular $4\times 8$ | 32, 96 | 1,826,944 | 4 | $\ell=4,6$: `(0,0):5 (520252,4x1)`, `(0,1):9 (389176,8x1)`, others `1`; $\ell=8$: all `1` |
| Triangular $6\times 6$ | 36, 108 | 10,045,824 | 4 | $\ell=4,6,8$: **all 4 sectors `N_comp=1`** (`tri_6x6.out`) |
| Cubic $3\times 3\times 2$ | 18, 45 | 1,120 | 2 ($\mathbb{Z}_2^3$) | $\ell=4$: `(0,0,0):19 (802,18x1)`, `(1,1,0):14 (2x144,12x1)`; $\ell=6,8$: all `1` *(note: open along $z$ since $L_z=2$ skips wrap duplicate; non-bipartite since $L_x=L_y=3$!)* |

*(Caution on `dimer_enum.cpp` for $L_i = 2$: `if (Lx >= 3 || x == 0)` skips wrap-around duplicate edges, so any axis of length $2$ has **open** boundary conditions — e.g., `cubic 2 4 4` and `cubic 3 3 2` are open along the length-2 axis, not fully periodic tori!)*

---

## 8. Open Questions Remaining

1. **Cubic $\mathbb{T}_L^3$, upper bounds on $N_\ell(L)$:** Does $N_4^{\mathrm{cubic}}(L;\mathbf{0})$ grow as $\exp(\Theta(L^2))$ or $\exp(\Theta(L^3))$? (Our Theorem 4A gives $\ge \exp(\frac{\ln 2}{3}L^2 - O(L))$; note the volume is $L^3$.) Similarly, is $N_\ell^{\mathrm{cubic}}(L;\mathbf{0})$ bounded above by $\exp(O(L))$ or $\exp(O(L^2))$ for $\ell \in \{6, 8, 10\}$?
2. **Cubic $\mathbb{T}_L^3$, $\ell \ge 12$:** Does $N_\ell^{\mathrm{cubic}}(L;\mathbf{0})$ remain exponential in $L$ for $\ell = 12$ (or some larger fixed $\ell$), or collapse to polynomial / $1$ above a finite $\ell_c$?
3. **Cubic open boxes (`arXiv:2507.22625` `Question qn:localbox`):** Still undecided whether flips + trits ($\ell = 4, 6$) connect all coverings of an open box $[0,L]\times[0,M]\times[0,N]$.
4. **Triangular torus $T^{\triangle}_{L,L}$:** Prove (or disprove) $N_8^{\triangle}(L) = 1$ for all even $L \ge 4$ in all 4 $\mathbb{Z}_2\times\mathbb{Z}_2$ sectors; determine whether $N_4^{\triangle}(L), N_6^{\triangle}(L)$ remain $O(1)$ (from the 12 butterfly-only states) or grow with $L$.

---

## 9. Literature Context (Opened Primary Sources Only)

- **`arXiv:2206.11528`** — Chandran, Iadecola, Khemani, Moessner, *Annu. Rev. Condens. Matter Phys.* **14**, 443 (2023): states in Sec. 3.2 that no general scaling law for disconnected QDM sectors versus loop length was known. *(Cites Sikora et al., PRB 84, 115129 (2011) and Cépas & Akhmetiev, SciPost Phys. 10, 42 (2021) as secondary references; not independently opened.)*
- **`arXiv:2303.04817`** — Røising & Zhang, *SciPost Phys. Core* **6**, 054 (2023): proves sufficiency of local ring-exchange moves on open hole-free Archimedean patches (square $\ell=4$, honeycomb $\ell=6$, triangular $L+B$ i.e. lengths $4,8$); Fig. 5 gives the butterfly-only motif extended periodically in our Theorem 3.
- **`arXiv:2307.08332`** — Liu, Zhang, Zhang, *Components of domino tilings under flips in quadriculated tori* (exact $T(4,4,4)$ count 272 = 12 singletons + 5 non-singletons; $\ge 4+2^{n+1}$ singletons on $T(2n,2n,2n)$). *(Quotes Saldanha, Tomei, Casarin, Romualdo, DCG 14, 207 (1995) as secondary; our Theorem 1 gives a self-contained torus proof.)*
- **`arXiv:2508.03802`** — Steinegger, Banerjee, Huffman, Rammelmüller, *Phys. Rev. D* **112**, 114512 (2025): proves weak fragmentation with $\exp(\Theta(L))$ sectors in the **maximal-winding** sector $(W_x, W_y, L^2/2)$ of the 3D cubic dimer model at $\ell = 4$.
- **`arXiv:2507.22625`** — Klivans & Saldanha, *Domino tilings beyond 2D* (survey preprint): defines 3D flip/trit/twist invariants on open boxes, cites Freire–Klivans–Milet–Saldanha *(secondary)*, and states `qn:localbox` as open.
- **`arXiv:2304.10930`** — Hartarsky, Lichev, Toninelli, *Local dimer dynamics in higher dimensions* (2023; uses $\mathcal{D}_\ell$ for length $\le 2\ell$): proves no isolated vertices at $\ell=6$ in open cubic boxes (`th:counting`), minimum degree $\Omega(n^{d-2})$ at $\ell=10$ in open even-$n$ boxes (`th:degree:size`), and $\ell=6$-ergodicity on open triangular parallelogram boxes (`th:triangular`).
- **`arXiv:2607.09580`** — Feng, Ren, Yan, *Thermalization in a Height-Conserving Quantum Dimer Model* (July 2026): studies Krylov thermalization in square hQDM with pairwise plaquette flips; does not address $N_\ell(L)$ versus $\ell$.

---

## 10. Reproduce Commands & Primary Files

```bash
# Build exact enumerator (C++17, 1 core)
g++ -O3 -std=c++17 -o submission/PC-003630/dimer_enum submission/PC-003630/dimer_enum.cpp

# Run consolidated verification of all theorems, height rules, butterfly orientations,
# cubic ell=4 all-even-L bounds, and cubic ell<=10 + ell=12 melting checks (~15s, 1 core)
python3 submission/PC-003630/verify_theorems.py

# Re-run exact enumerations (fast suite ~10s; triangular 4x8 ~70s; triangular 6x6 ~8m43s)
./submission/PC-003630/dimer_enum square 6 6 --ells 4,6,8
./submission/PC-003630/dimer_enum honeycomb 6 6 --ells 6,10
./submission/PC-003630/dimer_enum triangular 4 4 --ells 4,6,8
./submission/PC-003630/dimer_enum triangular 4 6 --ells 4,6,8
./submission/PC-003630/dimer_enum triangular 4 8 --ells 4,6,8
./submission/PC-003630/dimer_enum triangular 6 6 --ells 4,6,8
```

**Primary files in `submission/PC-003630/`:**
- `solution.md` — this report.
- `verify_theorems.py` — consolidated verification script (all 5 checks pass cleanly).
- `dimer_enum.cpp` / `dimer_enum` — exact MRV matching enumerator and per-sector DSU.
- `enum_results.txt` — saved output of exact runs (square $4\times 4, 4\times 6, 6\times 6$; honeycomb $3\times 3, 4\times 4, 5\times 5, 6\times 6$; triangular $4\times 4, 4\times 6, 6\times 6$; cubic $3\times 3\times 2$ open-$z$).
- `tri_6x6.out` — raw output of the 8m43s `triangular 6 6 --ells 4,6,8` run.

**Exploratory scratch scripts/binaries in `submission/PC-003630/`** (used during discovery; superseded by `verify_theorems.py`): `probe_counts.py`, `cubic_staggered_check.py`, `probe_cycles_and_small.py`, `analyze_tri_and_cubic.py`, `inspect_tri_and_cubic_families.py`, `check_tri_butterflies_and_cubic_sa.py`, `verify_2d_heights_and_cubic_density.py`, `verify_cubic_third_and_tri.py`, `search_frozen.{cpp,}`, `check_cubic_vol_exp.{cpp,}`, `inspect_cubic_f4.{cpp,}`, `test_xlines.{cpp,}`, `check_cubic_other_f4.{cpp,}`.

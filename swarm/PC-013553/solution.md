# PC-013553: Coupling Dense Boolean Oracles with a Computationally Hidden Set of Bit Flips

**Recommended verdict:** `partial` (universal optimal exponent upper bound $b \le 1/2$ for Conjecture 7.1 of Liu–Mutreja [1]; complete unconditional proofs of CHFS — removing the $(\log(e/\delta))^T$ factor of [1, Thm. 8.7] — for four broad structural classes of $(1-\delta)$-dense distributions: all exchangeable laws, all affine sources and their mixtures, all bounded-degree MRFs/DAGs, and arbitrary block-products thereof or of arbitrary small blocks $n_j \le \delta^{-(1/2-\epsilon)}$; full Conjecture 7.1 for arbitrary $(1-\delta)$-dense distributions remains open because it implies the Aaronson–Ambainis Simulation Conjecture via [1, Lem. 7.2 & Thm. 5.5]).

---

## 1. Problem Setup and Main Results Summary

Let $D$ be a $(1-\delta)$-dense probability distribution on $\{0, 1\}^N$ ($0 < \delta < 1$), meaning that for every subset $S \subseteq [N]$ and every pattern $r \in \{0, 1\}^S$,
$$\Pr_{V \sim D}\bigl[V|_S = r\bigr] \le 2^{-(1-\delta)|S|}.$$
The **Computationally Hidden Flipped Set (CHFS) Conjecture** ([1, Conj. 7.1]) asks whether there exist universal constants $C > 0$, $a \ge 0$, $b > 0$ such that for every $N$ and every $(1-\delta)$-dense $D$ on $\{0, 1\}^N$, there is a coupling $(U, V)$ with $U \sim \mathrm{Unif}(\{0, 1\}^N)$ and $V \sim D$ such that every adaptive $T$-query ($T \ge 1$) quantum algorithm $\mathcal{A}$ outputting $i \in [N]$ (given oracle access only to $U$) satisfies
$$\Pr_{U, V, \mathcal{A}}\bigl[\mathcal{A}^U \to i \wedge U_i \ne V_i\bigr] \le C\,T^a\,\delta^b.$$
By [1, Lem. 7.2 & Thm. 5.5], a positive resolution of Conj. 7.1 implies the Dense Indistinguishability Conjecture ([1, Conj. 4.20]), which in turn implies the Aaronson–Ambainis Simulation Conjecture ([1, Conj. 4.18]).

We prove five self-contained, exact theorems (and two corollaries), all numerically verified in `verify_chfs_theorems.py`:

1. **Theorem 1 (Universal Exponent Barrier $b \le 1/2$).** On the even-length middle slice $D = \nu_{N, 1/2}$ ($N = 2m \ge 8$), we have $\delta(\nu_{N, 1/2}) \le \delta_N := \frac{2 + \ln N}{N \ln 2} \in (0, 1)$ (so $D$ is $(1-\delta_N)$-dense), yet for *every* coupling $(U, V)$ of $\mathrm{Unif}(\{0, 1\}^N)$ and $\nu_{N, 1/2}$, even a $T = 1$ dummy-query algorithm outputting $i \sim \mathrm{Unif}([N])$ satisfies
   $$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \ge \frac{1}{2\sqrt{2N}} \ge \frac{\sqrt{\ln 2}}{4\sqrt{2}}\sqrt{\frac{\delta_N}{\ln(1/\delta_N)}} \qquad (N \ge 256).$$
   Hence any universal exponent in Conj. 7.1 must satisfy **$b \le 1/2$** (and even for $T = 0$ algorithms).

2. **Theorem 2 (All $(1-\delta)$-Dense Exchangeable Laws — Optimal $C = 12, a = 0, b = 1/2$).** For *every* $N \ge 1$, *every* $\delta \in (0, 1)$, and *every* permutation-invariant $(1-\delta)$-dense distribution $D$ on $\{0, 1\}^N$ (including single slices of arbitrary bias and arbitrary convex combinations of slices), there is an explicit coupling $(U, V)$ satisfying
   $$\mathbb{E}_U\Bigl[\max_{i \in [N]} \Pr[U_i \ne V_i \mid U]\Bigr] \le 12\sqrt{\delta},$$
   hence $\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le 12\sqrt{\delta}$ for **every** algorithm $\mathcal{A}$ (even computationally unbounded $T = \infty$). This strictly generalizes [2, Lem. 3.9] (a single fixed-weight slice) to all exchangeable dense laws and matches the Theorem 1 exponent $b = 1/2$ up to a logarithmic factor.

3. **Theorem 3 (All $(1-\delta)$-Dense Affine Sources & Mixtures — Optimal $C = 1, a = 0, b = 1$).** For any $(1-\delta)$-dense uniform distribution $D = \mathrm{Unif}(C + c_0)$ on a coset of a linear subspace $C \subseteq \mathbb{F}_2^N$, Edmonds' matroid independent-set polytope theorem yields an explicit coupling $(U, V)$ such that
   $$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le \delta$$
   for **every** algorithm $\mathcal{A}$ (even $T = \infty$). The bound extends immediately to arbitrary mixtures of $(1-\delta)$-dense affine sources (and, by the same independent-of-$U$ coupling with $B = [N]\setminus F$, to random bit-fixing sources where each bit is fixed with probability $\le \delta$) and to arbitrary finite fields $\mathbb{F}_q$.

4. **Theorem 4 (Bounded-Degree MRFs & DAGs $\Rightarrow$ Santha–Vazirani Sources — Optimal $a = 0, b = 1$).** For any $(1-\delta)$-dense undirected Markov random field on $\{0, 1\}^N$ with Markov blanket sizes $|\partial i| \le \Delta$ (or any Bayesian network/DAG with in-degrees $|\mathrm{pa}(i)| \le \Delta$), $D$ is automatically a Santha–Vazirani source with bias $\le C_\Delta \delta$ ($C_0 = 1/2$; $C_\Delta = 2\Delta 2^\Delta$ for $\Delta \ge 1$). Reversing Algorithm 1 of [1] gives a coupling $(U, V)$ satisfying the pointwise guarantee
   $$\max_{u \in \{0,1\}^N,\, i \in [N]} \Pr[V_i \ne u_i \mid U = u] \le 2C_\Delta\,\delta,$$
   hence $\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le 2C_\Delta\,\delta$ for **every** algorithm $\mathcal{A}$ (even $T = \infty$). (For example, $\Delta = 0$ covers biased product measures with $\le \delta$; $\Delta = 1$ covers inhomogeneous 1D Markov chains with $\le 8\delta$; $\Delta = 4$ covers 2D square-lattice Ising/spin-glass Gibbs states with $\le 256\delta$ at any inverse temperature where $(1-\delta)$-density holds.)

5. **Theorem 5 (Block-Product Composition — Eliminating $(\log(e/\delta))^T$).** Let $D = \bigotimes_{j=1}^M D_j$ on $[N] = B_1 \sqcup \dots \sqcup B_M$, where each factor $D_j$ admits a coupling $(U_j, V_j)$ with $\eta_j := \mathbb{E}_{U_j}[\max_{i \in B_j}\Pr[U_i \ne V_i \mid U_j]]$. Coupling blocks independently yields, for **every** adaptive $T$-query ($T \ge 1$) quantum algorithm $\mathcal{A}$,
   $$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le (2 + 8T^2)\max_{1 \le j \le M} \eta_j \le 10\,T^2 \max_{1 \le j \le M} \eta_j.$$
   Consequently (with constants completely independent of $M$, $N$, and all block sizes $n_j = |B_j|$):
   - **Corollary 5(a):** Arbitrary block-products of $(1-\delta)$-dense exchangeable laws satisfy CHFS with $C = 120, a = 2, b = 1/2$ (and mixtures thereof, including with Theorem 3 and Theorem 4 blocks).
   - **Corollary 5(b):** Arbitrary block-products of *arbitrary* $(1-\delta)$-dense blocks of size $n_j \le \delta^{-(1/2 - \epsilon)}$ ($\epsilon \in (0, 1/2)$) satisfy CHFS with $C = 10\sqrt{\frac{\ln 2}{2}} < 6$, $a = 2$, $b = \epsilon$, via [1, Thm. 6.5] reversed per block.

**What remains open:** Full Conjecture 7.1 for arbitrary (non-exchangeable, non-affine, unbounded-degree, large-block-entangled) $(1-\delta)$-dense distributions remains open (and cannot be resolved in the positive without proving the Aaronson–Ambainis Simulation Conjecture). No counterexample to Conj. 7.1 or to the coupling $\mathcal{M}_U^*$ of [1, Cor. 6.10] was constructed.

---

## 2. Relation to Opened Literature

- **Liu and Mutreja (2026), `arXiv:2608.20297v2` [1]:**
  - Sec. 6.3, **Theorem 6.5** & Algorithm 1 construct a sequential coupling $\mathcal{M}$ mapping any $(1-\delta)$-dense $O_X$ to $O_U$ with $\mathbb{E}[|\mathrm{Flip}_{O, \mathcal{M}}|] \le \sqrt{\frac{\ln 2}{2}\delta}\,N$.
  - Sec. 6.3, **Theorem 6.9** & **Corollary 6.10** randomize the coordinate order to obtain $\mathcal{M}_U^*$ mapping $O_U$ to $O_X$ with per-coordinate flip probability $\Pr[\mathcal{M}_U^*\text{ flips }O(i)] \le \sqrt{\frac{\ln 2}{2}\delta} + o(1)$ for every $i \in [N]$. (Minor paper typo noticed in proof of Thm. 6.9: the induction hypothesis prints $(i-1)\varepsilon$ instead of $(N-1)\varepsilon$; harmless.)
  - Sec. 7, **Conjecture 7.1** poses CHFS; **Lemma 7.2** and **Theorem 5.5** show that Conj. 7.1 implies Dense Indistinguishability (Conj. 4.20) and hence the Aaronson–Ambainis Simulation Conjecture (Conj. 4.18).
  - Sec. 8.2, **Theorem 8.7** proves (via vector-valued hypercontractivity, Lemma 8.10) that $\mathcal{M}_U^*$ satisfies $\Pr[\mathcal{A}^O \to i \wedge i \in \mathrm{Flip}_{O, \mathcal{M}_U^*}] \le (C\log(e/\delta))^T \delta^b$ (with the proof yielding $\sqrt{\delta}\,O(\log(e/\delta))^T$).
- **Girish, Mittal, Nehoran, and Raz (2026), `arXiv:2609.35327v1` [2]:**
  - Sec. 3.2, **Lemma 3.9** couples the uniform/biased product measure $\mu_{n,p}$ with a *single* fixed-weight slice $\nu_{n,p}$ (Hamming weight $\lfloor pn \rfloor$), giving $\Pr[Y_i \ne X_i \mid X] \le 4/\sqrt{\min(p,1-p)n}$ a.s. (Reversing it for $p = 1/2$ yields the problem's settled baseline.)

Our search through December 25, 2026 found no subsequent paper establishing the universal $b \le 1/2$ barrier or eliminating the $(\log(e/\delta))^T$ factor for exchangeable, affine, bounded-degree MRF/DAG, or block-product dense distributions.

---

## 3. Complete Proofs

### Proof of Theorem 1 (Universal Exponent Barrier $b \le 1/2$)

Let $N = 2m$ ($m \ge 1$) and let $D = \nu_{N, 1/2}$ be the uniform distribution over all strings $v \in \{0, 1\}^{2m}$ of Hamming weight $m$.

**Step 1 (Upper bound on density parameter $\delta$).** Fix any subset $S \subseteq [N]$ of size $s \in \{1, \dots, N\}$ and any pattern $r \in \{0, 1\}^S$ of Hamming weight $w \in \{0, \dots, s\}$. Then
$$\Pr_{V \sim \nu_{N,1/2}}[V|_S = r] = \frac{\binom{2m - s}{m - w}}{\binom{2m}{m}}$$
(interpreted as $0$ when $m - w \notin \{0, \dots, 2m - s\}$). By unimodality of binomial coefficients, for fixed $s$ this is maximized at $w = \lfloor s/2 \rfloor$.

- *Even $s = 2t$ ($1 \le t \le m$):*
  $$R(2t) := \frac{\binom{2m-2t}{m-t}}{\binom{2m}{m}} = \frac{(2m-2t)!(m!)^2}{((m-t)!)^2 (2m)!} = \prod_{j=0}^{t-1} \frac{(m-j)^2}{(2m-2j)(2m-2j-1)} = 2^{-2t}\prod_{j=0}^{t-1}\left(1 + \frac{1}{2m-2j-1}\right).$$
  Thus the subset density deficit is
  $$\delta_{2t} := 1 + \frac{\log_2 R(2t)}{2t} = \frac{1}{2t\ln 2}\sum_{j=0}^{t-1}\ln\left(1 + \frac{1}{2m-2j-1}\right) \le \frac{1}{2t\ln 2}\sum_{j=0}^{t-1}\frac{1}{2m-2j-1}.$$
  - If $1 \le t \le m/2$, every denominator obeys $2m - 2j - 1 \ge 2m - 2t + 1 > m = N/2$, so $\delta_{2t} \le \frac{t}{2tm\ln 2} = \frac{1}{N\ln 2} < \frac{2+\ln N}{N\ln 2}$.
  - If $m/2 < t \le m$, we bound the sum by the full odd harmonic sum:
    $$\sum_{j=0}^{t-1}\frac{1}{2m-2j-1} \le \sum_{r=1}^{m}\frac{1}{2r-1} \le 1 + \int_1^m \frac{dx}{2x-1} = 1 + \frac{1}{2}\ln(2m-1) < 1 + \frac{1}{2}\ln N.$$
    Dividing by $2t\ln 2 > m\ln 2 = \frac{N}{2}\ln 2$ gives $\delta_{2t} < \frac{2+\ln N}{N\ln 2}$.

- *Odd $s = 2t + 1$ ($0 \le t \le m - 1$):* Since $\binom{2m-2t-1}{m-t} = \frac{m-t}{2m-2t}\binom{2m-2t}{m-t} = \frac{1}{2}\binom{2m-2t}{m-t}$, we have $R(2t+1) = \frac{1}{2}R(2t)$. For $t = 0$, $\delta_1 = 1 + \log_2(1/2) = 0$. For $t \ge 1$,
  $$\delta_{2t+1} = 1 + \frac{\log_2 R(2t) - 1}{2t+1} = \frac{2t}{2t+1}\,\delta_{2t} < \delta_{2t} < \frac{2+\ln N}{N\ln 2}.$$

Therefore, setting $\delta_N := \frac{2+\ln N}{N\ln 2}$, we have $\delta(\nu_{N,1/2}) \le \delta_N$, so $\nu_{N,1/2}$ is $(1-\delta_N)$-dense (with $\delta_N \in (0, 1)$ for all even $N \ge 8$, and $\delta_N \to 0$ as $N \to \infty$).

**Step 2 (Universal coupling lower bound).** Let $(U, V)$ be *any* coupling with $U \sim \mathrm{Unif}(\{0, 1\}^{2m})$ and $V \sim \nu_{N, 1/2}$. Consider the $T = 1$ algorithm $\mathcal{A}$ that makes one ignored query and outputs $i \sim \mathrm{Unif}([N])$. Writing $W = |U| \sim \mathrm{Binom}(2m, 1/2)$ and noting $|V| = m$ deterministically,
$$\Pr_{U,V,\mathcal{A}}[\mathcal{A}^U \to i \wedge U_i \ne V_i] = \frac{1}{N}\,\mathbb{E}\bigl[\mathrm{Ham}(U, V)\bigr] \ge \frac{1}{N}\,\mathbb{E}\bigl[|W - m|\bigr].$$
By symmetry of $W$ around $m$ and the standard identities $\sum_{k=0}^{m-1}\binom{2m}{k} = \frac{1}{2}(2^{2m} - \binom{2m}{m})$, $\sum_{k=1}^{m-1}\binom{2m-1}{k-1} = 2^{2m-2} - \binom{2m-1}{m-1}$, and $\binom{2m-1}{m-1} = \frac{1}{2}\binom{2m}{m}$:
$$\mathbb{E}[|W - m|] = 2\cdot 2^{-2m}\sum_{k=0}^{m-1}(m - k)\binom{2m}{k} = 2\cdot 2^{-2m}\left(m\cdot\frac{2^{2m}-\binom{2m}{m}}{2} - 2m\left(2^{2m-2} - \frac{1}{2}\binom{2m}{m}\right)\right) = m\binom{2m}{m}2^{-2m}.$$
Next, $\binom{2m}{m}2^{-2m} \ge \frac{1}{2\sqrt{m}} = \frac{1}{\sqrt{2N}}$ for all $m \ge 1$ by induction: equality holds at $m = 1$ ($1/2 = 1/2$), and the step ratio satisfies $\frac{2m+1}{2m+2} > \sqrt{\frac{m}{m+1}}$ since $(2m+1)^2(m+1) = 4m^3 + 8m^2 + 5m + 1 > 4m^3 + 8m^2 + 4m = (2m+2)^2 m$. Hence
$$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \ge \frac{1}{2}\binom{2m}{m}2^{-2m} \ge \frac{1}{2\sqrt{2N}}.$$
For all $N \ge 8$, $2 + \ln N \le 2\ln N$, so $N = \frac{2+\ln N}{\delta_N \ln 2} \le \frac{2\ln N}{\delta_N \ln 2}$, giving $\frac{1}{2\sqrt{2N}} \ge \frac{\sqrt{\ln 2}}{4}\sqrt{\frac{\delta_N}{\ln N}}$. For all $N \ge 256$, $\ln(1/\delta_N) = \ln N + \ln\ln 2 - \ln(2+\ln N) \ge \frac{1}{2}\ln N$, so
$$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \ge \frac{\sqrt{\ln 2}}{4\sqrt{2}}\sqrt{\frac{\delta_N}{\ln(1/\delta_N)}}.$$
If Conjecture 7.1 holds with universal constants $C, a, b$, evaluating at $T = 1$, $D = \nu_{N,1/2}$, and $\delta = \delta_N \to 0$ gives $C\,\delta_N^b \ge \Omega\bigl(\sqrt{\delta_N/\ln(1/\delta_N)}\bigr)$, which forces $b \le 1/2$. $\square$

---

### Proof of Theorem 2 (All $(1-\delta)$-Dense Exchangeable Laws)

Let $D$ be any permutation-invariant $(1-\delta)$-dense distribution on $\{0, 1\}^N$ ($N \ge 1, \delta \in (0, 1)$). Let $p_K(k) = \Pr_{V\sim D}[|V|=k]$ and $p_W(k) = \binom{N}{k}2^{-N}$ ($W \sim \mathrm{Binom}(N, 1/2)$). Applying $(1-\delta)$-density to $S = [N]$ gives $D(x) \le 2^{-(1-\delta)N}$ for every $x \in \{0, 1\}^N$, hence by permutation invariance
$$p_K(k) = \binom{N}{k} D(x_k) \le 2^{\delta N} p_W(k) \qquad \forall k \in \{0, \dots, N\}.$$

**Coupling construction.** Choose a joint law $(W, K)$ with marginals $(p_W, p_K)$ as follows:
- If $\delta \le 1/N$, let $(W, K)$ be a **maximal coupling** of $(p_W, p_K)$, so $\Pr[K \ne W] = \mathrm{TV}(K, W) = \frac{1}{2}\sum_k |p_K(k) - p_W(k)|$.
- If $\delta > 1/N$, let $W$ and $K$ be **independent**.

Given $U \sim \mathrm{Unif}(\{0, 1\}^N)$ with weight $W = |U|$, sample $K$ from the conditional law of $K \mid W$ (using fresh coins independent of any algorithm $\mathcal{A}$). If $K = W$, set $V = U$; if $K > W$, flip $K - W$ uniformly random $0$-coordinates of $U$ to $1$; if $K < W$, flip $W - K$ uniformly random $1$-coordinates of $U$ to $0$.

**Exact marginal.** Conditioned on $K = k$ (and any $W = w$), the distribution of $V$ is invariant under all coordinate permutations and supported on strings of Hamming weight $k$, hence uniform on $\{v : |v| = k\}$. Averaging over $K \sim p_K$ yields $V \sim D$ identically.

**Flip-probability bound.** Given $U$ (with $W = |U|$) and $K$, a $0$-bit flips with probability $(K-W)_+/(N-W)$ (when $W < N$) and a $1$-bit flips with probability $(W-K)_+/W$ (when $W > 0$). Thus $q(U) := \max_{i\in[N]}\Pr[U_i \ne V_i \mid U] \in [0, 1]$ satisfies:
- $q(U) \le \Pr[K \ne W \mid W]$, and
- whenever $|W - N/2| \le N/4$ (so both $W \ge N/4$ and $N - W \ge N/4$), $q(U) \le \frac{4}{N}\mathbb{E}\bigl[|K - W|\mathbf{1}[K \ne W] \mid W\bigr]$.

Note that because $V \mid U$ is sampled independently of $\mathcal{A}$'s randomness, for *every* algorithm $\mathcal{A}$ (even $T = \infty$), $\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] = \mathbb{E}_U[\sum_i \Pr[\mathcal{A}^U \to i]\Pr[U_i \ne V_i \mid U]] \le \mathbb{E}_U[q(U)]$.

Recall that by convexity of $x \mapsto 2^x - 1$ on $[0, 1]$, $2^x - 1 \le x$ for all $x \in [0, 1]$. Thus whenever $\delta N \le 1$,
$$\mathrm{TV}(K, W) = \sum_{k : p_K(k) > p_W(k)} (p_K(k) - p_W(k)) \le (2^{\delta N} - 1)\sum_{k=0}^N p_W(k) = 2^{\delta N} - 1 \le \delta N.$$
We analyze three exhaustive cases (covering all $N \ge 1$ and $\delta \in (0, 1)$):

- **Case 1 ($\delta \le N^{-2}$):** Here $\delta N \le 1$ and $\sqrt{\delta} \le N^{-1}$, so
  $$\mathbb{E}_U[q(U)] \le \Pr[K \ne W] = \mathrm{TV}(K, W) \le \delta N \le \sqrt{\delta} < 12\sqrt{\delta}.$$

- **Case 2 ($N^{-2} < \delta \le N^{-1}$):** Here $\delta N \le 1$ and $N^{-1} < \sqrt{\delta}$. Let $B = \{|W - N/2| > N/4\}$. By Hoeffding's inequality and $xe^{-x} \le e^{-1}$ (at $x = N/8$),
  $$\Pr[B] \le 2\exp(-N/8) \le \frac{16}{eN} < \frac{16}{e}\sqrt{\delta}.$$
  On $B^c$, applying Cauchy–Schwarz and the $L^2$ triangle inequality together with $\mathbb{E}[(W - N/2)^2] = N/4$ and $\mathbb{E}[(K - N/2)^2] \le 2^{\delta N}\mathbb{E}[(W - N/2)^2] \le N/2$ (as $\delta N \le 1$) gives
  $$\mathbb{E}\bigl[q(U)\mathbf{1}_{B^c}\bigr] \le \frac{4}{N}\sqrt{\Pr[K \ne W]}\Bigl(\sqrt{\mathbb{E}[(K-N/2)^2]} + \sqrt{\mathbb{E}[(W-N/2)^2]}\Bigr) \le \frac{4}{N}\sqrt{\delta N}\left(\sqrt{\frac{N}{2}} + \sqrt{\frac{N}{4}}\right) = (2\sqrt{2}+2)\sqrt{\delta}.$$
  Summing yields $\mathbb{E}_U[q(U)] \le \bigl(\frac{16}{e} + 2\sqrt{2} + 2\bigr)\sqrt{\delta} < 10.72\sqrt{\delta} < 12\sqrt{\delta}$.

- **Case 3 ($\delta > N^{-1}$):** Here $N^{-1/2} < \sqrt{\delta}$ and $N\delta > 1$. Using $\sqrt{x}e^{-x} \le (2e)^{-1/2}$ (maximized at $x = 1/2$) with $x = N/8$,
  $$\Pr[B] \le 2\exp(-N/8) \le \frac{4}{\sqrt{eN}} < \frac{4}{\sqrt{e}}\sqrt{\delta}.$$
  On $B^c$, $\mathbb{E}[q(U)\mathbf{1}_{B^c}] \le \frac{4}{N}(\mathbb{E}|W - N/2| + \mathbb{E}|K - N/2|)$. First, $\frac{1}{N}\mathbb{E}|W - N/2| \le \frac{1}{2\sqrt{N}} < \frac{1}{2}\sqrt{\delta}$. Second, by $p_K \le 2^{\delta N}p_W$ and Hoeffding's inequality, for every $t \ge 0$,
  $$\Pr[|K - N/2| \ge tN] \le 2\cdot 2^{\delta N}e^{-2t^2 N} = 2\exp\bigl(-N(2t^2 - (\ln 2)\delta)\bigr).$$
  For $t \ge \sqrt{\delta}$, since $\ln 2 < 1$, we have $2t^2 - (\ln 2)\delta > t^2 \ge \sqrt{\delta}\,t$. Integrating from $t = 0$ and noting $e^{-y}/y < e^{-1}$ for $y = N\delta > 1$:
  $$\frac{1}{N}\mathbb{E}|K - N/2| \le \sqrt{\delta} + 2\int_{\sqrt{\delta}}^\infty e^{-N\sqrt{\delta}\,t}\,dt = \sqrt{\delta} + \frac{2\sqrt{\delta}}{N\delta}e^{-N\delta} < \left(1 + \frac{2}{e}\right)\sqrt{\delta}.$$
  Summing yields $\mathbb{E}_U[q(U)] \le \bigl(6 + \frac{4}{\sqrt{e}} + \frac{8}{e}\bigr)\sqrt{\delta} < 11.37\sqrt{\delta} < 12\sqrt{\delta}$. $\square$

---

### Proof of Theorem 3 (Affine Sources and Mixtures via Edmonds' Matroid Polytope)

Let $D = \mathrm{Unif}(C + c_0)$, where $C \subseteq \mathbb{F}_2^N$ ($N \ge 1$) is a linear subspace of dimension $k$ with generator matrix $G \in \mathbb{F}_2^{k \times N}$ (columns $g_1, \dots, g_N \in \mathbb{F}_2^k$). If $k = 0$, picking $S = \{1\}$ gives $\Pr[V_1 = (c_0)_1] = 1 = 2^0$, forcing $\delta \ge 1$ and making $\Pr \le \delta$ trivial; assume $k \ge 1$.

For any $S \subseteq [N]$ and any pattern $r \in \mathbb{F}_2^S$ in the image of the restriction map $v \mapsto v|_S$ ($v \in C + c_0$), the fiber size is $|C| / 2^{\mathrm{rank}(G_S)}$, so $\Pr_{V\sim D}[V|_S = r] = 2^{-\mathrm{rank}(G_S)}$ (and $0$ outside the image). Therefore, $D$ is $(1-\delta)$-dense if and only if
$$(1 - \delta)|S| \le \mathrm{rank}(G_S) \qquad \forall S \subseteq [N].$$

Let $\mathcal{M}_G$ be the linear matroid on ground set $[N]$ with rank function $r(S) = \mathrm{rank}(G_S)$. By Edmonds' matroid independent-set polytope theorem (1970),
$$P_{\mathrm{ind}}(\mathcal{M}_G) := \operatorname{conv}\{\mathbf{1}_I : I \subseteq [N]\text{ independent in }\mathcal{M}_G\} = \bigl\{x \in \mathbb{R}_{\ge 0}^N : x(S) \le r(S)\ \forall S \subseteq [N]\bigr\}.$$
Hence $(1-\delta)\mathbf{1} \in P_{\mathrm{ind}}(\mathcal{M}_G)$, so there exists a probability distribution $D_I$ over independent sets of $\mathcal{M}_G$ such that $\Pr_{I\sim D_I}[i \in I] = 1 - \delta$ for every $i \in [N]$. Extend each independent set $I$ deterministically to a basis $B(I) \supseteq I$ of $\mathcal{M}_G$; then $\Pr_{I\sim D_I}[i \notin B(I)] \le \Pr_{I\sim D_I}[i \notin I] = \delta$ for all $i \in [N]$.

**Coupling.** Sample $I \sim D_I$ independently of $U \sim \mathrm{Unif}(\mathbb{F}_2^N)$, set $B = B(I)$, and let $V$ be the unique element of $C + c_0$ satisfying $V|_B = U|_B$. (Because $B$ is a basis of columns of $G$, the projection $\pi_B : C + c_0 \to \mathbb{F}_2^B$ is a bijection.)

**Exact marginal and flip bound.** For every fixed basis $B$, $U|_B \sim \mathrm{Unif}(\mathbb{F}_2^B)$ implies $V = \pi_B^{-1}(U|_B) \sim \mathrm{Unif}(C + c_0) = D$; averaging over $I$ preserves $V \sim D$. For any algorithm $\mathcal{A}$ (even $T = \infty$), since $I$ is independent of $(U, \mathcal{A})$ and $U_i = V_i$ whenever $i \in B(I)$,
$$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le \Pr[\mathcal{A}^U \to i \wedge i \notin B(I)] = \sum_{j=1}^N \Pr[\mathcal{A}^U \to j]\Pr[j \notin B(I)] \le \delta.$$

**Extensions.** (i) If $D = \sum_a \lambda_a D_a$ is any mixture of $(1-\delta)$-dense affine sources, draw $a \sim \lambda$ independently of $U$ and apply the coupling for $D_a$; both exact marginal and $\Pr \le \delta$ persist. (ii) Random bit-fixing sources with fixed set $F$ and fixed assignment $z_F$ satisfying $\Pr[i \in F] \le \delta$ for all $i \in [N]$ (which are *not* mixtures of $(1-\delta)$-dense affine sources when $|F| \ge 1$) obey the same $\Pr \le \delta$ bound directly by drawing $(F, z_F)$ independently of $U$, setting $B = [N]\setminus F$, and defining $V|_F = z_F, V|_B = U|_B$. (iii) Over any finite field $\mathbb{F}_q$ (with $q$-ary density $\Pr[V|_S = r] \le q^{-(1-\delta)|S|}$ and $U \sim \mathrm{Unif}(\mathbb{F}_q^N)$), the identical argument yields $\Pr \le \delta$. $\square$

---

### Proof of Theorem 4 (Bounded-Degree MRFs and DAGs $\Rightarrow$ Santha–Vazirani Sources)

Let $D$ be a $(1-\delta)$-dense distribution on $\{0, 1\}^N$ ($0 < \delta < 1$). Assume either:
- **(MRF)** For each $i \in [N]$, there is a Markov blanket $\partial i \subseteq [N] \setminus \{i\}$ with $|\partial i| \le \Delta$ such that $V_i \perp V_{[N]\setminus(\{i\}\cup\partial i)} \mid V_{\partial i}$ (whenever the conditioning event has positive probability); or
- **(DAG)** There is a topological ordering $(1, \dots, N)$ and parent sets $\mathrm{pa}(i) \subseteq \{1, \dots, i-1\}$ with $|\mathrm{pa}(i)| \le \Delta$ such that $V_i \perp V_{<i} \mid V_{\mathrm{pa}(i)}$.

Set $C_0 := 1/2$ and $C_\Delta := 2\Delta 2^\Delta$ for $\Delta \ge 1$. Write $P_i$ for $\partial i$ (in the MRF case) or $\mathrm{pa}(i)$ (in the DAG case), and let $d := |P_i| \le \Delta$.

**Step 1 (Local conditional bias bound).** We claim $\Pr[V_i = b \mid V_{P_i} = u] \le \frac{1}{2} + C_\Delta \delta$ for every $b \in \{0, 1\}$ and every $u \in \{0, 1\}^{P_i}$ with $\Pr[V_{P_i} = u] > 0$.
- If $d = 0$: $(1-\delta)$-density on $\{i\}$ and $2^\delta - 1 \le \delta$ ($\delta \in (0, 1)$) give $\Pr[V_i = b] \le 2^{-(1-\delta)} = \frac{1}{2}\cdot 2^\delta \le \frac{1}{2} + \frac{1}{2}\delta \le \frac{1}{2} + C_\Delta\delta$ (since $C_\Delta \ge 1/2$ for all $\Delta \ge 0$).
- If $1 \le d \le \Delta$: if $\delta \ge \frac{1}{4\Delta 2^\Delta}$, then $\frac{1}{2} + C_\Delta\delta \ge 1$ holds trivially. Otherwise $0 < \delta < \frac{1}{4\Delta 2^\Delta}$, so $\delta d < \frac{1}{4\cdot 2^\Delta} < 1$ and $\delta(d+1) \le 2\delta\Delta < \frac{1}{2} < 1$. By $(1-\delta)$-density on $P_i$, every $v \in \{0, 1\}^{P_i}$ obeys $\Pr[V_{P_i} = v] \le 2^{-(1-\delta)d}$, so
  $$\Pr[V_{P_i} = u] = 1 - \sum_{v \ne u}\Pr[V_{P_i} = v] \ge 1 - (2^d - 1)2^{-(1-\delta)d} = 2^{-d}\bigl(1 - (2^d - 1)(2^{\delta d} - 1)\bigr).$$
  Set $y := 2\Delta\delta$ and $z := \Delta 2^\Delta\delta$. Note $y \le z < 1/4 < 1/2$ (since $\Delta \ge 1 \implies 2^\Delta \ge 2$). Using $2^x - 1 \le x$ on $[0, 1]$, we get $(2^d-1)(2^{\delta d}-1) \le 2^d \delta d \le z$ (so $\Pr[V_{P_i}=u] \ge 2^{-d}(1-z) > 0$) and $\Pr[V_i=b, V_{P_i}=u] \le 2^{-(1-\delta)(d+1)} = 2^{-(d+1)}2^{\delta(d+1)} \le 2^{-(d+1)}(1+y)$. Dividing yields
  $$\Pr[V_i = b \mid V_{P_i} = u] \le \frac{1}{2}\cdot\frac{1+y}{1-z} = \frac{1}{2} + \frac{y + z}{2(1-z)} \le \frac{1}{2} + \frac{2z}{2\cdot(1/2)} = \frac{1}{2} + 2\Delta 2^\Delta\delta = \frac{1}{2} + C_\Delta\delta.$$

**Step 2 (Santha–Vazirani property).** For any prefix $w \in \{0, 1\}^{i-1}$ with $\Pr[V_{<i} = w] > 0$, conditional independence gives $\Pr[V_i = b \mid V_{<i} = w, V_{P_i} = u] = \Pr[V_i = b \mid V_{P_i} = u]$ (since $\{<i\} \setminus P_i$ is disjoint from $\{i\} \cup P_i$ in the MRF case, and $P_i \subseteq \{<i\}$ in the DAG case). By the law of total probability,
$$q_{w, b} := \Pr[V_i = b \mid V_{<i} = w] = \sum_u \Pr[V_{P_i}=u \mid V_{<i}=w]\,\Pr[V_i = b \mid V_{P_i} = u] \le \frac{1}{2} + C_\Delta\delta.$$

**Step 3 (Reversed Algorithm 1 coupling).** Draw $U \sim \mathrm{Unif}(\{0, 1\}^N)$. Sequentially for $i = 1, \dots, N$, given $V_{<i} = w$ and $U_i = c \in \{0, 1\}$, independently flip $c$ to $V_i = 1 - c$ with probability
$$f(w, c) := 2\max\!\left(0,\, q_{w, 1-c} - \frac{1}{2}\right) \in [0, 1],$$
and set $V_i = c$ otherwise. (This is the exact reverse of [1, Alg. 1].)

By induction on $i$, $V_{\le i} \sim D_{\le i}$: for any $w$ with $\Pr[V_{<i}=w]>0$, pick $b \in \{0, 1\}$ with $q_{w, b} \ge 1/2$ (so $q_{w, 1-b} \le 1/2$, $f(w, b) = 0$, $f(w, 1-b) = 2q_{w, b} - 1$). Since $U_i \sim \mathrm{Bern}(1/2)$ is independent of $(U_{<i}, V_{<i})$,
$$\Pr[V_i = b \mid V_{<i} = w] = \frac{1}{2}(1 - 0) + \frac{1}{2}(2q_{w, b} - 1) = q_{w, b},$$
and $\Pr[V_i = 1 - b \mid V_{<i} = w] = 1 - q_{w, b} = q_{w, 1-b}$. Thus $V \sim D$ identically.

Finally, because $V_i$ depends only on $(V_{<i}, U_i)$ and fresh coins, and $U_1, \dots, U_N$ are independent, for *every* $u \in \{0, 1\}^N$ and *every* $i \in [N]$,
$$\Pr[V_i \ne u_i \mid U = u] = \mathbb{E}_{V_{<i} \mid U_{<i} = u_{<i}}\bigl[f(V_{<i}, u_i)\bigr] \le \max_{w, c} f(w, c) \le 2C_\Delta\delta.$$
Hence $\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le 2C_\Delta\delta$ for every algorithm $\mathcal{A}$ (even $T = \infty$). $\square$

---

### Proof of Theorem 5 (Block-Product Composition) and Corollaries 5(a,b)

Let $[N] = B_1 \sqcup \dots \sqcup B_M$ and $D = \bigotimes_{j=1}^M D_j$. Couple each block independently via $(U_j, V_j)$ with $U_j \sim \mathrm{Unif}(\{0, 1\}^{B_j})$, $V_j \sim D_j$, and define $q_j(u_j) := \max_{i \in B_j}\Pr[U_i \ne V_i \mid U_j = u_j]$ and $\eta_j := \mathbb{E}_{U_j}[q_j(U_j)]$.

Let $\mathcal{A}$ be any adaptive $T$-query ($T \ge 1$) quantum algorithm outputting $i \in [N]$. Purify $\mathcal{A}$ (deferring all measurements to the end) and conjugate the target qubit of each bit-flip query by $H$ so each query acts as the controlled-phase oracle $\widehat{O}_U = I \otimes |0\rangle\langle 0| + O_U \otimes |1\rangle\langle 1|$, where $O_U|x, w\rangle = (-1)^{U_x}|x, w\rangle$. For $t = 1, \dots, T$, write $|\phi_t^U\rangle$ for the state immediately before the $t$-th query, write $|\psi_T^U\rangle = U_T \widehat{O}_U |\phi_T^U\rangle$ for the final state before measurement, and let $\Pi_j = \sum_{i \in B_j}\Pi_i$ be the orthogonal projector onto output indices in block $B_j$ (so $\sum_{j=1}^M \Pi_j = I$).

For each $j \in [M]$, sample an independent uniform block $U_j' \sim \mathrm{Unif}(\{0, 1\}^{B_j})$ and let $\widetilde{U}^{(j)}$ be $U$ with block $U_j$ replaced by $U_j'$. Note that $\widetilde{U}^{(j)} \sim \mathrm{Unif}(\{0, 1\}^N)$ and $U_j \perp \widetilde{U}^{(j)}$.

Since $V_j \perp U_{-j} \mid U_j$,
$$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] = \sum_{j=1}^M \mathbb{E}_U\Bigl[\sum_{i \in B_j}\|\Pi_i|\psi_T^U\rangle\|^2\,\Pr[U_i \ne V_i \mid U_j]\Bigr] \le \sum_{j=1}^M \mathbb{E}_{U, U_j'}\Bigl[q_j(U_j)\,\|\Pi_j|\psi_T^U\rangle\|^2\Bigr].$$
Using $\|a\|^2 \le 2\|b\|^2 + 2\|a - b\|^2$ and $\|\Pi_j\| \le 1$,
$$\|\Pi_j|\psi_T^U\rangle\|^2 \le 2\|\Pi_j|\psi_T^{\widetilde{U}^{(j)}}\rangle\|^2 + 2\bigl\||\psi_T^U\rangle - |\psi_T^{\widetilde{U}^{(j)}}\rangle\bigr\|^2.$$
By the hybrid (BBBV) telescoping identity and unitarity, since $\widehat{O}_U$ and $\widehat{O}_{\widetilde{U}^{(j)}}$ agree outside $(B_j, |1\rangle)$ and differ by magnitude at most $2$ on differing entries inside $B_j$,
$$\bigl\||\psi_T^U\rangle - |\psi_T^{\widetilde{U}^{(j)}}\rangle\bigr\| \le \sum_{t=1}^T \bigl\|(\widehat{O}_U - \widehat{O}_{\widetilde{U}^{(j)}})|\phi_t^{\widetilde{U}^{(j)}}\rangle\bigr\| \le 2\sum_{t=1}^T \sqrt{W_j(|\phi_t^{\widetilde{U}^{(j)}}\rangle)},$$
where $W_j(|\phi\rangle) = \sum_{x \in B_j}\|P_{x,1}|\phi\rangle\|^2$ is the query weight on block $B_j$ in the $|1\rangle$ target branch (so $\sum_{j=1}^M W_j(|\phi\rangle) \le 1$ for every unit state $|\phi\rangle$). By Cauchy–Schwarz,
$$\bigl\||\psi_T^U\rangle - |\psi_T^{\widetilde{U}^{(j)}}\rangle\bigr\|^2 \le 4T\sum_{t=1}^T W_j(|\phi_t^{\widetilde{U}^{(j)}}\rangle).$$
Substituting this back, using $U_j \perp \widetilde{U}^{(j)}$ to factor out $\mathbb{E}[q_j(U_j)] = \eta_j$, and using $\widetilde{U}^{(j)} \stackrel{d}{=} U$:
$$\Pr[\mathcal{A}^U \to i \wedge U_i \ne V_i] \le \sum_{j=1}^M \eta_j\,\mathbb{E}_U\Bigl[2\|\Pi_j|\psi_T^U\rangle\|^2 + 8T\sum_{t=1}^T W_j(|\phi_t^U\rangle)\Bigr] \le \bigl(\max_j \eta_j\bigr)\,\mathbb{E}_U\Bigl[2\sum_{j=1}^M\|\Pi_j|\psi_T^U\rangle\|^2 + 8T\sum_{t=1}^T\sum_{j=1}^M W_j(|\phi_t^U\rangle)\Bigr] \le (2 + 8T^2)\max_j \eta_j.$$
For $T \ge 1$, $2 + 8T^2 \le 10T^2$.

- **Corollary 5(a):** If every $D_j$ is $(1-\delta)$-dense and exchangeable (arbitrary sizes $n_j \ge 1$), Theorem 2 gives $\eta_j \le 12\sqrt{\delta}$, hence $\Pr \le 12(2 + 8T^2)\sqrt{\delta} \le 120\,T^2\sqrt{\delta}$.
- **Corollary 5(b):** If every $D_j$ is an *arbitrary* $(1-\delta)$-dense distribution of size $n_j \le \delta^{-(1/2-\epsilon)}$ ($\epsilon \in (0, 1/2)$), reversing Algorithm 1 of [1, Thm. 6.5] on block $B_j$ gives a coupling $(U_j, V_j)$ with $\mathbb{E}[|\mathrm{Flip}_{U_j, V_j}|] \le \sqrt{\frac{\ln 2}{2}\delta}\,n_j$. Then
  $$\eta_j = \mathbb{E}_{U_j}\bigl[\max_{i\in B_j}\Pr[U_i \ne V_i \mid U_j]\bigr] \le \mathbb{E}_{U_j}\Bigl[\sum_{i\in B_j}\Pr[U_i \ne V_i \mid U_j]\Bigr] = \mathbb{E}[|\mathrm{Flip}_{U_j, V_j}|] \le \sqrt{\frac{\ln 2}{2}}\,\delta^\epsilon,$$
  hence $\Pr \le (2 + 8T^2)\sqrt{\frac{\ln 2}{2}}\,\delta^\epsilon \le 10\sqrt{\frac{\ln 2}{2}}\,T^2\delta^\epsilon < 6\,T^2\delta^\epsilon$. (The same Theorem 5 bound holds for any mixture of block-product laws — with arbitrary combinations of blocks from Theorems 2, 3, 4, and Corollary 5(b) — provided the mixture index is sampled independently of $U$ and every component satisfies $\max_j \eta_j \le \eta$.) $\square$

---

## 4. Exact Numerical Verification

All checks were run with `submission/PC-013553/verify_chfs_theorems.py` on 1 CPU core (`< 1 s`, exit 0). Verbatim output:

### 4.1 Theorem 1 (Middle Slice $\nu_{N, 1/2}$ Barrier)

| $N$ | $\delta_{\mathrm{full}}$ | $\mathbb{E}[|W - N/2|/N]$ | ratio to $\sqrt{\delta/\ln(1/\delta)}$ | $E/\sqrt{\delta}$ |
|---:|---:|---:|---:|---:|
| 16 | 0.146767 | 0.098190 | 0.3550 | 0.2563 |
| 64 | 0.052053 | 0.049673 | 0.3743 | 0.2177 |
| 256 | 0.016903 | 0.024910 | 0.3870 | 0.1916 |
| 1024 | 0.005201 | 0.012464 | 0.3963 | 0.1728 |
| 4096 | 0.001544 | 0.006233 | 0.4035 | 0.1586 |

The ratio to $\sqrt{\delta/\ln(1/\delta)}$ grows slowly and stays bounded away from $0$, while $E/\sqrt{\delta}$ decays with $N$. All exact identity assertions (`lb == lb_id`, `delta_full <= delta_ub`, `lb >= 1/(2 sqrt(2N))`) pass.

### 4.2 Theorem 2 (Exchangeable Laws, All Three Cases, Bound $\le 12\sqrt{\delta}$)

| Instance | Case | $\delta$ | $\mathrm{TV}(K, W)$ | $\mathbb{E}[\max_i q]$ | $E/\sqrt{\delta}$ |
|---|---|---:|---:|---:|---:|
| `mid_slice(N=20)` | C3 | 1.252e-01 | 8.238e-01 | 1.388e-01 | 0.3922 |
| `shift0.6(N=20)` | C3 | 2.630e-01 | 8.799e-01 | 2.064e-01 | 0.4025 |
| `bimodal(N=20)` | C3 | 1.029e-01 | 7.597e-01 | 2.064e-01 | 0.6436 |
| `nearUnif_c2(N=20)` | C2 | 1.968e-02 | 5.526e-02 | 9.312e-03 | 0.0664 |
| `noExtremes_c1(N=20)` | C1 | 1.376e-06 | 1.907e-06 | 9.537e-07 | 0.0008 |
| `nearUnif_c1(N=20)` | C1 | 8.432e-07 | 2.060e-06 | 3.470e-07 | 0.0004 |
| `mid_slice(N=40)` | C3 | 7.489e-02 | 8.746e-01 | 1.052e-01 | 0.3846 |
| `shift0.6(N=40)` | C3 | 2.630e-01 | 9.428e-01 | 1.953e-01 | 0.3808 |
| `bimodal(N=40)` | C3 | 7.822e-02 | 8.857e-01 | 1.953e-01 | 0.6984 |
| `nearUnif_c2(N=40)` | C2 | 1.031e-02 | 4.149e-02 | 4.992e-03 | 0.0492 |
| `noExtremes_c1(N=40)` | C1 | 1.311e-12 | 1.823e-12 | 9.095e-13 | 0.0000 |
| `nearUnif_c1(N=40)` | C1 | 1.573e-07 | 5.466e-07 | 6.578e-08 | 0.0002 |
| `mid_slice(N=80)` | C3 | 4.364e-02 | 9.111e-01 | 7.827e-02 | 0.3747 |
| `shift0.6(N=80)` | C3 | 2.630e-01 | 9.819e-01 | 1.931e-01 | 0.3764 |
| `bimodal(N=80)` | C3 | 1.046e-01 | 9.638e-01 | 1.931e-01 | 0.5968 |
| `nearUnif_c2(N=80)` | C2 | 5.327e-03 | 3.056e-02 | 2.625e-03 | 0.0360 |
| `nearUnif_c1(N=80)` | C1 | 2.887e-08 | 1.424e-07 | 1.223e-08 | 0.0001 |

*(At $N = 80$, `noExtremes_c1` is skipped in float64 because $2^{-80}$ underflows normal precision relative to $1$. Note that `exchangeable_coupling_bound` in `verify_chfs_theorems.py` evaluates the valid upper bound $\mathbb{E}_{W,K}[\max(\dots)] \ge \mathbb{E}_U[\max_i \Pr[U_i \ne V_i \mid U]]$.)*

### 4.3 Theorem 3 (Affine Sources via Edmonds' Base-Polytope LP, Exact Marginal Checked)

| Linear code | $N$ | $k$ | #bases | $\delta$ | $\max_i \Pr[i \notin B]$ |
|---|---:|---:|---:|---:|---:|
| `parity_check(N=6)` | 6 | 5 | 6 | 0.16667 | 0.16667 |
| `parity_check(N=8)` | 8 | 7 | 8 | 0.12500 | 0.12500 |
| `two_parity(N=8,k=6)` | 8 | 6 | 16 | 0.25000 | 0.25000 |
| `Hamming_[7,4,3]` | 7 | 4 | 28 | 0.42857 | 0.42857 |
| `asym_parity3+5free` | 8 | 7 | 3 | 0.33333 | 0.33333 |

Every LP is feasible with $\max_i \Pr[i \notin B] = \delta$ and exact uniform codeword marginals.

### 4.4 Theorem 4 (Bounded-Degree MRFs & 1D Markov Chains, Exact Marginal $< 10^{-12}$)

| Model ($\Delta$) | Parameter | $\delta$ | SV bias | $\max_{u,i}\Pr[\mathrm{flip}\mid u]$ | ratio $/ \delta$ | Bound $2C_\Delta$ |
|---|---|---:|---:|---:|---:|---:|
| `Ising_3x3_sg` (4) | $\beta = 0.02$ | 0.03332 | 0.02019 | 0.04038 | 1.212 | 256 |
| `Ising_3x3_sg` (4) | $\beta = 0.05$ | 0.08200 | 0.05113 | 0.10214 | 1.246 | 256 |
| `Ising_3x3_sg` (4) | $\beta = 0.10$ | 0.15946 | 0.10387 | 0.20690 | 1.298 | 256 |
| `Ising_3x3_sg` (4) | $\beta = 0.25$ | 0.36245 | 0.25789 | 0.50802 | 1.402 | 256 |
| `Markov1D` (1) | $\gamma = 0.01$ | 0.02827 | 0.00989 | 0.01979 | 0.700 | 8 |
| `Markov1D` (1) | $\gamma = 0.05$ | 0.08037 | 0.04955 | 0.09910 | 1.233 | 8 |
| `Markov1D` (1) | $\gamma = 0.15$ | 0.26593 | 0.13930 | 0.27859 | 1.048 | 8 |

### 4.5 Theorem 5 (Block-Product Composition, Stronger Block-Level Grover Oracle)

Each block is $\nu_{4, 1/2}$ ($\eta = \mathbb{E}[q_j] = 0.22917$); the simulated adversary performs $T$ Grover iterations using a strictly stronger block-weight oracle marking all-$1$ blocks ($w_j = 4$, where $q_j = 1/2$).

| $M$ | $T$ | `win` | $\mathbb{E}[q_j]$ | $(2 + 8T^2)\eta$ |
|---:|---:|---:|---:|---:|
| 4 | 1 | 0.27360 | 0.22917 | 2.2917 |
| 4 | 2 | 0.22917 | 0.22917 | 7.7917 |
| 8 | 1 | 0.30693 | 0.22917 | 2.2917 |
| 8 | 2 | 0.30358 | 0.22917 | 7.7917 |
| 8 | 3 | 0.24977 | 0.22917 | 16.9583 |
| 16 | 2 | 0.37411 | 0.22917 | 7.7917 |
| 16 | 3 | 0.33613 | 0.22917 | 16.9583 |

---

## 5. Files and Reproduction

Directory: `submission/PC-013553/`
- `solution.md` — this report.
- `verify_chfs_theorems.py` — exact numerical verification of Theorems 1–5.

**Reproduction command (from repository root, 1 CPU core, `< 1 s`):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013553/verify_chfs_theorems.py
```

---

## 6. Weakest Step and Remaining Open Problem

1. **Weakest step in our proved results:** The numerical factor $C_\Delta = 2\Delta 2^\Delta$ in Theorem 4 is exponentially loose in $\Delta$ (e.g. $256\delta$ vs observed $1.402\delta$ on the $3\times 3$ frustrated Ising grid); likewise, whether the $T^2$ query dependence in Theorem 5 can be tightened to $T$ (or improved further) remains open. In Theorem 1, the barrier leaves open a $\sqrt{\ln(1/\delta)}$ gap between $\Omega(\sqrt{\delta/\ln(1/\delta)})$ and Theorem 2's $O(\sqrt{\delta})$ (on `mid_slice` itself, $\mathbb{E}[|W-N/2|/N] = \Theta(\sqrt{\delta/\ln(1/\delta)})$, so the exponent $b = 1/2$ is tight up to log factors).
2. **Note on Theorem 5 test script:** `verify_chfs_theorems.py` evaluates Theorem 5 using exact analytical Grover success probabilities over a single-block-level oracle ($n_b = 4$, $\nu_{4,1/2}$, strictly stronger than bit queries); it does not simulate an explicit $2^{4M}$-dimensional bit-query statevector. (Theorem 5's proof itself is unconditional and holds for all adaptive bit-query quantum algorithms.)
3. **Remaining open gap preventing `solved`:** Our theorems do not establish Conj. 7.1 for arbitrary $(1-\delta)$-dense distributions (e.g., global parity-free nonlinear constraints or high-degree Gibbs states whose blocks grow faster than $\delta^{-1/2}$). By [1, Lem. 7.2 & Thm. 5.5], proving full Conj. 7.1 would resolve the Aaronson–Ambainis Simulation Conjecture.

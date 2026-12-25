# PC-007272: Improved Exact-Satisfaction Thresholds for Arbitrary Prime-Field MDS Max-LINSAT

## Summary and Scope

The full conjecture of Sun and Wootters (`arXiv:2604.09533v2`, Question 1.14) — whether every prime-field MDS Max-LINSAT instance with input lists $|S_i| = \rho p$ and rate $R = 2\mu \ge 2\mu_1(\rho)$ admits a perfectly satisfying codeword ($s = 1$) — remains **open**.

This submission establishes a **strict, rigorously certified improvement** over the best known exact-satisfaction ($s = 1$) rate bound for **arbitrary MDS codes** (`arXiv:2607.14650v2`, Theorem 7.1) across every tested list density $\rho \in [0.05, 0.730]$, by a completely elementary, self-contained **Split Weighted Johnson–Chernoff + MDS Brascamp–Lieb (`split-WJX_q + BL`)** theorem:

- **Balanced lists ($\rho = 1/2$):** exact satisfaction $s = 1$ holds for all rates $R \ge 0.661$ (with $1 - R = \Omega(1)$), improving `arXiv:2607.14650v2` Theorem 7.1 ($R > 0.71576\ldots$) by **$\approx 0.0548$** and `arXiv:2604.09533v2` Corollary 1.6 ($R \ge 0.7496$) by **$\approx 0.0886$**.
- **Peak gain ($\rho = 0.25$–$0.35$):** nearly **$0.10$** in rate over `arXiv:2607.14650v2` Theorem 7.1 (e.g., $\rho = 0.25$: $0.9158 \to 0.818$, gain $+0.0978$; $\rho = 0.30$: $0.8766 \to 0.777$, gain $+0.0996$; $\rho = 0.35$: $0.8353 \to 0.739$, gain $+0.0963$; $\rho = 0.40$: $0.7937 \to 0.707$, gain $+0.0867$).
- **High-density regime ($\rho = 0.70$–$0.75$):** continues to improve `arXiv:2607.14650v2` Theorem 7.1 at every tested $\rho \le 0.75$, and beats **both** `arXiv:2607.14650v2` Theorem 7.1 and the DQI threshold $2(1-\rho)$ at $\rho = 0.725$ ($R \ge 0.546 < 0.54977 \approx R_{\mathrm{HY}} < 0.550 = 2(1-\rho)$).
- **Weaker field-size hypothesis:** holds for all prime-power fields $\mathbb{F}_{q_{\mathrm{f}}}$ with $q_{\mathrm{f}} = p^e$, $p = \omega(1)$, **arbitrary $e \ge 1$**, and **no $\log q_{\mathrm{f}} \le \mathrm{poly}(n)$ assumption** (eliminating any $(\log q_{\mathrm{f}})/n$ error via exact cancellation $\gamma = 1/\hat{t}_1'$). Over prime fields $\mathbb{F}_p$, $p = \omega(1)$ is automatic for every MDS code with $1 - R = \Omega(1)$.
- **Non-uniform / larger lists:** immediately holds whenever $|S_i| \ge \rho q_{\mathrm{f}}$ for all $i \in [n]$ (by shrinking each $S_i$ to a subset of size $\lfloor \rho q_{\mathrm{f}} \rfloor$).

**Comparison with RS-specific bounds and extension-field barriers.**
- For **Reed–Solomon codes** specifically over prime fields, Sun and Wootters (`arXiv:2610.12357v2`) prove strictly stronger results: Theorem 1.11 guarantees $s = 1$ for arbitrary evaluation points whenever $R > 1/2$, or $R + \rho > 1$, or ($R > 1/2 - \delta$ and $\rho \ge 1/2 - \delta$); Theorem 1.13 covers all $(R, \rho) \in (0, 1)^2$ for random evaluation points when $\log p = n^{\Omega(1)}$. Those proofs rely on Reed–Solomon-specific structure and do not apply to arbitrary MDS codes. Our theorem applies to **all MDS codes** (e.g., GRS, non-RS MDS, and arbitrary prime-power fields $\mathbb{F}_{p^e}$ with $p = \omega(1)$).
- For **fixed characteristic** extension fields, `arXiv:2604.09533v2` (Sec. 3.2) cites `[GW16]` (full-length RS code of rate $\le 1/2$ over $\mathbb{F}_{2^t}$ with codimension-$1$ subspaces) as negative evidence for Question 1.14, and Remark 4.13 notes that fixed $p$ permits Fourier biases of size $|S|/p$. When $p = \omega(1)$, Lemma 1(c) below (following `arXiv:2607.14650v2` Lemma 4.4) rules out large biases uniformly in $e \ge 1$.
- Our theorem uses **non-constructive existence** (via $\tau = 1$ Fourier energy), not an efficient algorithm.

---

## 1. Setup and Exact Fourier Reduction

Let $q_{\mathrm{f}} = p^e$ be a prime power with prime characteristic $p$ and integer $e \ge 1$, let $n, k$ be positive integers with $n/2 < k < n$, and set $R = k/n$. Let $C \subseteq \mathbb{F}_{q_{\mathrm{f}}}^n$ be any $[n, k]$ MDS code (so $C^\perp$ is an $[n, n-k]$ MDS code with rate $T := 1 - R$, parameter $Q := 1/T > 2$, and minimum Hamming distance $d_{\min}(C^\perp) = k + 1 > Rn$).

> **Observation (automatic $p = \omega(1)$ for prime-field MDS codes).** If $q_{\mathrm{f}} = p$ is prime and $2 \le k \le n - 2$, shortening $C$ on any $k - 2$ coordinates (fixing those coordinates to $0$) yields an $[n - k + 2, 2]$ MDS code over $\mathbb{F}_p$. Its $p^2 - 1$ nonzero codewords have minimum weight $n - k + 1$, so by counting coordinates with $x_i = 0$ (or equivalently the classical MDS bound $q_{\mathrm{f}} \ge n - k + 1$), $p = q_{\mathrm{f}} \ge (1 - R)n + 1$. Thus $1 - R = \Omega(1)$ automatically implies $p = \omega(1)$.

Given nonempty subsets $S_1, \dots, S_n \subseteq \mathbb{F}_{q_{\mathrm{f}}}$, define $\rho_i := |S_i| / q_{\mathrm{f}}$, $\omega_p := e^{2\pi i / p}$, the absolute trace $\mathrm{Tr}: \mathbb{F}_{q_{\mathrm{f}}} \to \mathbb{F}_p$, and the normalized Fourier coefficients
$$\mu_i(a) := \frac{1}{|S_i|} \sum_{x \in S_i} \omega_p^{-\mathrm{Tr}(ax)}, \qquad h_i(a) := |\mu_i(a)| \quad (a \in \mathbb{F}_{q_{\mathrm{f}}}).$$
Note that $h_i(0) = 1$, $h_i(-a) = h_i(a)$, and for odd $p$ every nonzero $a \in \mathbb{F}_{q_{\mathrm{f}}}^\times$ satisfies $-a \ne a$.

**Exact $\tau = 1$ identity** (`arXiv:2607.14650v2`, Lemma 7.3 and Eq. (39)). Set $W_i(x) = \mathbf{1}_{S_i}(x)/\sqrt{|S_i|}$ and $W(x) = \prod_{i=1}^n W_i(x_i)$. By character orthogonality on $\mathbb{F}_{q_{\mathrm{f}}}^n$, $\mathbf{1}_C(x) = q_{\mathrm{f}}^{-(n-k)} \sum_{u \in C^\perp} \omega_p^{-\sum_{i=1}^n \mathrm{Tr}(u_i x_i)}$. Summing $|W(x)|^2 = \prod_{i=1}^n \mathbf{1}_{S_i}(x_i)/|S_i|$ over $x \in \mathbb{F}_{q_{\mathrm{f}}}^n$ gives
$$q_{\mathrm{f}}^{n-k} \sum_{x \in C} |W(x)|^2 = \sum_{u \in C^\perp} \prod_{i=1}^n \left(\frac{1}{|S_i|} \sum_{x_i \in S_i} \omega_p^{-\mathrm{Tr}(u_i x_i)}\right) = 1 + \sum_{u \in C^\perp \setminus \{0\}} \prod_{i=1}^n \mu_i(u_i). \tag{1}$$
This identity is exact over $\mathbb{C}$ for every finite field $\mathbb{F}_{q_{\mathrm{f}}}$ with **no $\log q_{\mathrm{f}} \le \mathrm{poly}(n)$ assumption**. Setting
$$Z' := \sum_{u \in C^\perp \setminus \{0\}} \prod_{i=1}^n h_i(u_i), \tag{2}$$
the triangle inequality implies that if $Z' < 1$, then $\sum_{x \in C} |W(x)|^2 > 0$, so there exists $x \in C$ with $x_i \in S_i$ for all $i \in [n]$ (exact satisfaction $s = 1$). We prove $Z' \le \mathrm{negl}(n)$ (in fact $Z' \le 2^{-cn}$ for an explicit constant $c > 0$).

---

## 2. Explicit Finite-Characteristic Fourier Moment Bounds

**Lemma 1 (Fourier moment and tail bounds).** *Let $q_{\mathrm{f}} = p^e$ with prime $p \ge 3$ and $e \ge 1$. For any nonempty proper subset $S_i \subseteq \mathbb{F}_{q_{\mathrm{f}}}$ with $\rho_i = |S_i|/q_{\mathrm{f}}$ and $\rho_{i,0} = \min\{\rho_i, 1 - \rho_i\}$,*
1. *(Exact $L_2$, `arXiv:2607.14650v2` Lemma 4.2)* $\displaystyle\sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a)^2 = \frac{1 - \rho_i}{\rho_i}$.
2. *(Explicit $L_4$, from `arXiv:2607.14650v2` Lemmas 4.7–4.8)* $\displaystyle\sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a)^4 \le \frac{\rho_{i,0}^3(2/3 - \rho_{i,0})}{\rho_i^4} + \frac{1}{\rho_i^2 p}$.
3. *(Explicit $L_\infty$, from `arXiv:2607.14650v2` Lemma 4.4)* $\displaystyle\max_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a) \le \frac{\sin(\rho_i \pi)}{\rho_i \pi}\left(1 + \frac{\pi^2}{4 p^2}\right)$.

*Proof.* Define the unitary Fourier transform $\hat{\mathbf{1}}_S(a) = q_{\mathrm{f}}^{-1/2} \sum_{x \in S} \omega_p^{-\mathrm{Tr}(ax)}$, so $h_i(a) = |\hat{\mathbf{1}}_{S_i}(a)| / (\rho_i \sqrt{q_{\mathrm{f}}})$.

1. By Parseval, $\sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}} |\hat{\mathbf{1}}_{S_i}(a)|^2 = |S_i|$, while $|\hat{\mathbf{1}}_{S_i}(0)|^2 = |S_i|^2 / q_{\mathrm{f}}$. Subtracting and dividing by $\rho_i^2 q_{\mathrm{f}}$ gives $(1 - \rho_i)/\rho_i$.

2. Let $S = S_i$ if $\rho_i \le 1/2$, and $S = \mathbb{F}_{q_{\mathrm{f}}} \setminus S_i$ if $\rho_i > 1/2$. Then $|S| = \rho_{i,0} q_{\mathrm{f}} \le q_{\mathrm{f}}/2$, and $|\hat{\mathbf{1}}_{S_i}(a)| = |\hat{\mathbf{1}}_S(a)|$ for all $a \ne 0$ (since $\hat{\mathbf{1}}_{S_i}(a) + \hat{\mathbf{1}}_{S_i^c}(a) = 0$). By `arXiv:2607.14650v2` Lemmas 4.7 and 4.8 (which apply the Green–Ruzsa theorem to the additive group $(\mathbb{Z}/p\mathbb{Z})^e$, whose largest proper subgroup has size $p^{e-1}$), the additive energy $E(S) = q_{\mathrm{f}} \sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}} |\hat{\mathbf{1}}_S(a)|^4$ satisfies
$$E(S) \le \frac{2|S|^3 + 3 p^{e-1} |S|^2 + (1 - 3p^{e-1})|S|}{3} \le \frac{2|S|^3 + 3 p^{e-1} |S|^2}{3},$$
using $1 - 3p^{e-1} \le -2 < 0$ for all $p \ge 3, e \ge 1$. Dividing by $q_{\mathrm{f}}^3$, subtracting $|\hat{\mathbf{1}}_S(0)|^4/q_{\mathrm{f}}^2 = \rho_{i,0}^4$, and dividing by $\rho_i^4$ yields
$$\sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a)^4 \le \frac{\rho_{i,0}^3(2/3 - \rho_{i,0})}{\rho_i^4} + \frac{\rho_{i,0}^2}{\rho_i^4 p} \le \frac{\rho_{i,0}^3(2/3 - \rho_{i,0})}{\rho_i^4} + \frac{1}{\rho_i^2 p},$$
since $\rho_{i,0} \le \rho_i$.

3. First, for any subset $T \subseteq \mathbb{F}_p$ of size $t$, rotate $\sum_{x \in T} \omega_p^{-x}$ by $e^{i\theta}$ to be real and nonnegative: $\big|\sum_{x \in T} \omega_p^{-x}\big| = \sum_{x \in T} \cos(2\pi x/p - \theta)$. Since the $t$ angles are separated by multiples of $2\pi/p$, replacing $T$ by $t$ consecutive residues centered closest to $0$ only increases the sum. A block of $t$ consecutive angles shifted by $\phi$ from symmetry satisfies
$$\sum_{j=0}^{t-1} \cos\!\left(\frac{2\pi}{p}\!\left(j - \frac{t-1}{2}\right) - \phi\right) = \cos\phi \cdot \frac{\sin(\pi t/p)}{\sin(\pi/p)} \le \frac{\sin(\pi t/p)}{\sin(\pi/p)}.$$
(For $t = 0$ both sides vanish.) For $x = \pi/p \in (0, \pi/3]$, $\sin x \ge x - x^3/6$ gives $\frac{x}{\sin x} \le \frac{1}{1 - x^2/6} \le 1 + \frac{x^2}{4}$ (since $(1 - x^2/6)(1 + x^2/4) = 1 + x^2/12 - x^4/24 \ge 1$ for $x^2 \le 2$, and $(\pi/3)^2 \approx 1.097 < 2$). Hence
$$\frac{1}{p}\left|\sum_{x \in T} \omega_p^{-x}\right| \le \frac{\sin(\pi t/p)}{\pi}\left(1 + \frac{\pi^2}{4p^2}\right).$$
Now let $e \ge 1$ and $a \in \mathbb{F}_{q_{\mathrm{f}}}^\times$. As in `arXiv:2607.14650v2` Section 4.2, set $c_t = |\{x \in S_i : \mathrm{Tr}(ax) = t\}| \le p^{e-1}$ for $t \in \mathbb{F}_p$, and $T_j = \{t \in \mathbb{F}_p : c_t \ge j\}$ for $j \in [p^{e-1}]$, with $\rho_{i,j} = |T_j|/p$. Then $\frac{1}{p^{e-1}} \sum_{j=1}^{p^{e-1}} \rho_{i,j} = |S_i|/q_{\mathrm{f}} = \rho_i$, and by the triangle inequality and concavity of $u \mapsto \sin(\pi u)$ on $[0, 1]$,
$$h_i(a) = \frac{1}{\rho_i p^{e-1}} \left|\sum_{j=1}^{p^{e-1}} \frac{1}{p}\sum_{t \in T_j} \omega_p^{-t}\right| \le \frac{1 + \pi^2/(4p^2)}{\rho_i \pi} \cdot \frac{1}{p^{e-1}} \sum_{j=1}^{p^{e-1}} \sin(\rho_{i,j}\pi) \le \frac{\sin(\rho_i\pi)}{\rho_i\pi}\left(1 + \frac{\pi^2}{4p^2}\right). \qquad \square$$

**Corollary 1 (Uniform inflated moment caps).** *Fix $\rho \in (0, 1)$ and $\eta > 0$, set $\rho_0 = \min\{\rho, 1 - \rho\}$, and define*
$$s_2^+ := \frac{1 - \rho}{\rho} + \eta, \qquad s_4^+ := \frac{\rho_0^3(2/3 - \rho_0)}{\rho^4} + \eta, \qquad v_0^+ := \frac{\sin(\rho\pi)}{\rho\pi} + \eta.$$
*By continuity of the three leading terms in $\rho_i$ (noting both branches of $\rho_0^3(2/3 - \rho_0)$ agree at $\rho = 1/2$), there exists $P_0 = P_0(\rho, \eta)$ such that for all prime powers $q_{\mathrm{f}} = p^e$ with $p \ge P_0$ (arbitrary $e \ge 1$) and every subset $S_i \subseteq \mathbb{F}_{q_{\mathrm{f}}}$ with $|S_i| = \rho q_{\mathrm{f}} + O(1)$ (in particular $|S_i| = \lfloor \rho q_{\mathrm{f}} \rfloor$, $\lceil \rho q_{\mathrm{f}} \rceil$, or $\rho q_{\mathrm{f}}$),*
$$\sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a)^2 \le s_2^+, \qquad \sum_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a)^4 \le s_4^+, \qquad \max_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a) \le v_0^+. \tag{3}$$
*(All bounds are completely uniform in $e$, $q_{\mathrm{f}}$, $n$, and $S_i$.)*

Note also that if $|S_i| \ge \rho q_{\mathrm{f}}$ for all $i$ (possibly unequal sizes), shrinking each $S_i$ to an arbitrary subset $S_i' \subseteq S_i$ of size $\lfloor \rho q_{\mathrm{f}} \rfloor$ reduces immediately to Corollary 1, since any solution for $\{S_i'\}$ also satisfies $\{S_i\}$.

---

## 3. Top-$2m$ Decomposition and Split Weighted Johnson–Chernoff Bound

Fix an integer $m \ge 1$ and set $q := 1 + 2m$. Assume $p \ge \max\{3, P_0(\rho, \eta)\}$ and $q_{\mathrm{f}} > 2m$ (automatic once $p > 2m$).

For each coordinate $i \in [n]$, since $p$ is odd and $h_i(-a) = h_i(a)$, partition $\mathbb{F}_{q_{\mathrm{f}}}^\times$ into $(q_{\mathrm{f}} - 1)/2$ antipodal pairs $\{a, -a\}$ and order them by non-increasing $h_i(a)$ (breaking ties arbitrarily). Let $L_i \subseteq \mathbb{F}_{q_{\mathrm{f}}}$ consist of $0$ together with the top $m$ pairs, so $|L_i| = q = 1 + 2m$ and $L_i = -L_i$. Define
$$t_{1,i} := \max_{a \in \mathbb{F}_{q_{\mathrm{f}}}^\times} h_i(a) \in [0, v_0^+], \qquad t_{m,i} := \min_{a \in L_i \setminus \{0\}} h_i(a), \qquad u_{2,i} := \sum_{a \in L_i \setminus \{0\}} h_i(a)^2.$$
For any $a \notin L_i$, the $2m$ nonzero elements of $L_i$ together with the distinct pair $\{a, -a\}$ form $2m + 2$ distinct nonzero elements with $h_i(\cdot) \ge h_i(a)$, so (3) yields the universal tail cap
$$h_i(a) \le h_{\mathrm{tail}}^+ := \min\!\left\{v_0^+,\; \sqrt{\frac{s_2^+}{2m + 2}},\; \left(\frac{s_4^+}{2m + 2}\right)^{1/4}\right\} \qquad \forall i \in [n],\; \forall a \notin L_i. \tag{4}$$

For $u \in C^\perp \setminus \{0\}$, write $w(u) := \prod_{i=1}^n h_i(u_i)$, $I_0(u) := \{i \in [n] : u_i = 0\}$, $I_1(u) := \{i \in [n] : u_i \in L_i \setminus \{0\}\}$, and $B(u) := \{i \in [n] : u_i \notin L_i\}$. Partition the positive-weight codewords of $C^\perp \setminus \{0\}$ by Hamming weight $w = |I_1(u)| + |B(u)| \in \{k+1, \dots, n\}$ and tail count $b = |B(u)| \in \{0, \dots, w\}$:
$$X_{w,b} := \{u \in C^\perp \setminus \{0\} : \mathrm{wt}(u) = w,\; |B(u)| = b,\; w(u) > 0\}, \qquad Z'_{w,b} := \sum_{u \in X_{w,b}} w(u).$$
Write $\omega := w/n \in (R, 1]$, $\beta := b/n \in [0, \omega]$, and $Z'_b := \sum_{w=\max(k+1,b)}^n Z'_{w,b}$. Then $Z' = \sum_{w=k+1}^n \sum_{b=0}^w Z'_{w,b}$ has at most $(n+1)^2$ terms.

### Lemma 2 (Ball-Size Bound)
*Fix $b \in \{0, \dots, n\}$ with $\beta = b/n$ satisfying $(1 - \beta)^2 > 1 - R$. Define*
$$t_J(\beta, R, q) := \frac{(1 - \beta) + \sqrt{\max\!\big\{0,\; (q - 1)\big(q(1 - R) - (1 - \beta)^2\big)\big\}}}{q}.$$
*Then $t_J(\beta, R, q) \in \big[\frac{1-\beta}{q}, 1 - \beta\big)$, and $t_J(\beta, R, q)$ is non-increasing in $R$ (strictly decreasing when $q(1 - R) > (1 - \beta)^2$). For any subinterval $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ with $(1 - \beta_{\mathrm{hi}})^2 > 1 - R$, any $\delta > 0$, and*
$$t_{\mathrm{box}} := \max\!\left\{\frac{1 - \beta_{\mathrm{lo}}}{q},\; t_J(\beta_{\mathrm{hi}}, R, q)\right\} + \delta < 1 - \beta_{\mathrm{hi}},$$
*every $\beta \in [\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ satisfies $t_{\mathrm{box}} > \frac{1 - \beta}{q}$ and*
$$t_{\mathrm{box}}^2 + \frac{(1 - \beta - t_{\mathrm{box}})^2}{q - 1} - (1 - R) \ge \varepsilon_{\mathrm{box}} := t_{\mathrm{box}}^2 + \frac{(1 - \beta_{\mathrm{hi}} - t_{\mathrm{box}})^2}{q - 1} - (1 - R) \ge \frac{q}{q - 1}\delta^2 > \delta^2.$$
*Consequently, for any center $c \in \prod_{i=1}^n L_i$ and any $b$ with $\beta = b/n \in [\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$, the ball $\mathcal{B}_c := \{u \in \bigcup_w X_{w,b} : |\{i \in [n] : u_i = c_i\}| \ge t_{\mathrm{box}} n\}$ satisfies $|\mathcal{B}_c| \le R / \varepsilon_{\mathrm{box}}$.*

*Proof.* Set $T := 1 - R$, $x := 1 - \beta$, and $x_0 := 1 - \beta_{\mathrm{hi}} \le x$. First check $t_J(\beta_{\mathrm{hi}}, R, q) < x_0$: if $qT \le x_0^2$ then $t_J = x_0/q < x_0$; if $qT > x_0^2$ then $\sqrt{(q-1)(qT - x_0^2)} < (q-1)x_0$ (since $T < x_0^2$), so $t_J < x_0$. Clearly $t_{\mathrm{box}} > \frac{1 - \beta_{\mathrm{lo}}}{q} \ge \frac{x}{q}$. Because $x \ge x_0 > t_{\mathrm{box}}$, we have $(x - t_{\mathrm{box}})^2 \ge (x_0 - t_{\mathrm{box}})^2$, giving the first inequality defining $\varepsilon_{\mathrm{box}}$. Moreover, letting $s_0 := \max\{x_0/q, t_J(\beta_{\mathrm{hi}}, R, q)\} = t_J(\beta_{\mathrm{hi}}, R, q)$ and $f_{x_0}(s) := s^2 + \frac{(x_0 - s)^2}{q-1} - T$, we have $t_{\mathrm{box}} \ge s_0 + \delta$, $f_{x_0}(s_0) \ge 0$ (with equality when $qT \ge x_0^2$), and $f'_{x_0}(s) = \frac{2(qs - x_0)}{q-1} \ge 0$ for all $s \ge x_0/q$. Expanding at $s_0 + \delta$ gives
$$\varepsilon_{\mathrm{box}} = f_{x_0}(t_{\mathrm{box}}) \ge f_{x_0}(s_0 + \delta) = f_{x_0}(s_0) + \frac{2(qs_0 - x_0)}{q-1}\delta + \frac{q}{q-1}\delta^2 \ge \frac{q}{q-1}\delta^2 > \delta^2.$$

Now bound $|\mathcal{B}_c|$. If $|\mathcal{B}_c| = 0$ the claim is trivial. Otherwise let $U, V$ be independent uniform draws from $\mathcal{B}_c$, and let $p_i(a) := \Pr[U_i = a]$. Since distinct codewords of $C^\perp$ agree in at most $n - d_{\min}(C^\perp) = n - k - 1 < (1 - R)n$ coordinates,
$$\sum_{i=1}^n \|p_i\|_2^2 = \mathbb{E}[|\{i : U_i = V_i\}|] \le \frac{n}{|\mathcal{B}_c|} + \left(1 - \frac{1}{|\mathcal{B}_c|}\right)(1 - R)n = (1 - R)n + \frac{Rn}{|\mathcal{B}_c|}.$$
On the other hand, let $S := \frac{1}{n}\sum_{i=1}^n p_i(c_i) = \frac{1}{n}\mathbb{E}[|\{i : U_i = c_i\}|] \ge t_{\mathrm{box}}$. Every $u \in \mathcal{B}_c$ has $|\{i : u_i \in L_i\}| = (1 - \beta)n$, so $\frac{1}{n}\sum_{i=1}^n \sum_{a \in L_i \setminus \{c_i\}} p_i(a) = x - S \ge 0$. Applying Cauchy–Schwarz to $\{p_i(c_i)\}_{i=1}^n$ ($n$ terms) and to $\{p_i(a)\}_{i \in [n],\, a \in L_i \setminus \{c_i\}}$ ($n(q-1)$ terms) gives
$$\frac{1}{n}\sum_{i=1}^n \|p_i\|_2^2 \ge S^2 + \frac{(x - S)^2}{q - 1}.$$
Since $S \ge t_{\mathrm{box}} > x/q$ and $s \mapsto s^2 + \frac{(x - s)^2}{q - 1}$ is strictly increasing on $[x/q, \infty)$, we get $\frac{1}{n}\sum_{i=1}^n \|p_i\|_2^2 \ge t_{\mathrm{box}}^2 + \frac{(x - t_{\mathrm{box}})^2}{q-1} \ge 1 - R + \varepsilon_{\mathrm{box}}$. Combining with the upper bound gives $\varepsilon_{\mathrm{box}} \le R/|\mathcal{B}_c|$, i.e., $|\mathcal{B}_c| \le R/\varepsilon_{\mathrm{box}}$. $\square$

### Lemma 3 (Zero-Infinity KL Lower Bound)
*Let $I$ be a finite index set of size $N \ge 1$, let $X_i \sim \mathrm{Bern}(r_i)$ be independent with $r_i \in (0, 1]$, and let $m_0 \in \{0, \dots, N\}$ with $\hat{t}' := m_0 / N$. Define $D_{\mathrm{KL}}(\hat{t}' \| \min(\hat{t}', r_i)) := 0$ when $r_i \ge \hat{t}'$ (including $r_i = 1$), and $-H_2(\hat{t}') - \hat{t}'\log_2 r_i - (1-\hat{t}')\log_2(1-r_i)$ when $r_i < \hat{t}'$ (with $H_2(p) = -p\log_2 p - (1-p)\log_2(1-p)$, $H_2(0) = H_2(1) = 0$). Then*
$$\log_2 \Pr\!\left[\sum_{i \in I} X_i \ge m_0\right] \ge -\log_2(N + 1) - \sum_{i \in I} D_{\mathrm{KL}}\!\big(\hat{t}' \| \min(\hat{t}', r_i)\big). \tag{5}$$

*Proof.* If $m_0 = 0$, the LHS is $0$ and the RHS is $-\log_2(N+1) \le 0$. If $m_0 = N$, $\hat{t}' = 1$, the LHS is $\sum_{i \in I} \log_2 r_i$, and the RHS is $-\log_2(N+1) + \sum_{i \in I} \log_2 r_i \le \text{LHS}$ (since $r_i = 1$ gives $0$). Now assume $1 \le m_0 \le N - 1$, so $\hat{t}' \in (0, 1)$. Set $\tilde{r}_i := \min(\hat{t}', r_i) \in (0, \hat{t}']$, and couple independent $\tilde{X}_i \sim \mathrm{Bern}(\tilde{r}_i)$ with $X_i$ so that $\tilde{X}_i \le X_i$ surely. Let $E := \{\sum_{i \in I} \tilde{X}_i = m_0\}$, and let $Q := \mathrm{Bern}(\hat{t}')^{\otimes I}$. Then $\Pr[\sum X_i \ge m_0] \ge \Pr[\sum \tilde{X}_i \ge m_0] \ge \Pr[E]$, and by Jensen's inequality on the concave function $\log_2$,
$$\log_2 \Pr[E] = \log_2\!\left(\Pr_Q[E] \cdot \mathbb{E}_{Q(\cdot \mid E)}\!\left[\prod_{i \in I} \frac{\tilde{r}_i^{\tilde{X}_i}(1 - \tilde{r}_i)^{1 - \tilde{X}_i}}{(\hat{t}')^{\tilde{X}_i}(1 - \hat{t}')^{1 - \tilde{X}_i}}\right]\right) \ge \log_2 \Pr_Q[E] + \sum_{i \in I} \mathbb{E}_{Q(\cdot \mid E)}\!\left[\tilde{X}_i \log_2 \frac{\tilde{r}_i}{\hat{t}'} + (1 - \tilde{X}_i)\log_2 \frac{1 - \tilde{r}_i}{1 - \hat{t}'}\right].$$
Since $Q(\cdot \mid E)$ is exchangeable over $I$ and $\sum_{i \in I} \tilde{X}_i = m_0$ on $E$, we have $\mathbb{E}_{Q(\cdot \mid E)}[\tilde{X}_i] = m_0/N = \hat{t}'$ for every $i \in I$. Thus the sum equals $-\sum_{i \in I} D_{\mathrm{KL}}(\hat{t}' \| \tilde{r}_i)$. Finally, $m_0 = \mathbb{E}_Q[\sum_{i\in I}\tilde{X}_i]$ is the unique mode of $\mathrm{Bin}(N, \hat{t}')$, which is supported on $N + 1$ outcomes, so $\Pr_Q[E] \ge 1/(N+1)$. $\square$

### Lemma 4 (Split Weighted Johnson–Chernoff Bound, `split-WJX_q`)
*Fix $b, w \in \{0, \dots, n\}$ with $b \le w$, $w \ge k + 1$, $\beta = b/n$, $\omega = w/n$, and $(1 - \beta)^2 > 1 - R$. Choose any $t_{\mathrm{box}} \in \big(\max\{\frac{1-\beta}{q}, t_J(\beta, R, q)\}, 1 - \beta\big)$, let $\varepsilon := t_{\mathrm{box}}^2 + \frac{(1-\beta-t_{\mathrm{box}})^2}{q-1} - (1-R) > 0$, choose integers $m_0 \in \{0, \dots, n - w\}$ and $m_1 \in \{1, \dots, w - b\}$ with $m_0 + m_1 \ge t_{\mathrm{box}} n$ (assuming $w > b$), set $\hat{t}_0' := m_0/(n - w)$ (with $\hat{t}_0' := 0$ if $n = w$), $\hat{t}_1' := m_1/(w - b) \in (0, 1]$, and set*
$$\gamma := \frac{1}{\hat{t}_1'} \in [1, \infty).$$
*Fix any $\alpha > 0$. Define*
$$f_0(s; t') := \begin{cases} 0 & \text{if } t' = 0 \text{ or } s = 0 \text{ or } \frac{1}{1+s} \ge t', \\ \log_2(1 + s) & \text{if } t' = 1, \\ -H_2(t') + t'\log_2(1 + s) + (1 - t')\log_2\frac{1+s}{s} & \text{otherwise,} \end{cases}$$
$$f_1(c, s; t') := \begin{cases} \log_2(1 + s) & \text{if } t' = 1, \\ -H_2(t') + t'\log_2(1 + s) + (1 - t')\log_2\frac{1+s}{1+s-c} & \text{if } t' \in (0, 1). \end{cases}$$
*Then (with $S_i := \sum_{a \in L_i \setminus \{0\}} (\alpha h_i(a))^\gamma$ and $c_i(a) := (\alpha h_i(a))^\gamma$),*
$$\frac{1}{n}\log_2 Z'_{w,b} \le \frac{\log_2(R/\varepsilon) + 2\log_2(n + 1)}{n} + (1 - \omega)\max_{i \in [n]} f_0(S_i; \hat{t}_0') + (\omega - \beta)\!\left(\max_{i \in [n],\, a \in L_i \setminus \{0\}} f_1(c_i(a), S_i; \hat{t}_1') - \log_2 \alpha\right) + \beta \log_2 h_{\mathrm{tail}}^+. \tag{6}$$

*Proof.* On each $L_i$, define the probability distribution $r_i(0) := 1/Z_i$ and $r_i(a) := c_i(a)/Z_i$ ($a \in L_i \setminus \{0\}$), where $Z_i := 1 + S_i$. Sample $c = (c_1, \dots, c_n) \sim r := \prod_{i=1}^n r_i$, and let
$$\mathcal{B}_c^{\mathrm{split}} := \big\{u \in X_{w,b} : |\{i \in I_0(u) : c_i = 0\}| \ge m_0 \;\text{ and }\; |\{i \in I_1(u) : c_i = u_i\}| \ge m_1\big\}.$$
Since $m_0 + m_1 \ge t_{\mathrm{box}} n$, $\mathcal{B}_c^{\mathrm{split}} \subseteq \mathcal{B}_c$, so Lemma 2 gives $|\mathcal{B}_c^{\mathrm{split}}| \le R/\varepsilon$ for every $c$. For each $u \in X_{w,b}$, since $w(u) > 0$, we have $h_i(u_i) > 0$ and thus $r_i(u_i) > 0$ for all $i \in I_0(u) \cup I_1(u)$, so $p_u := \Pr_{c \sim r}[u \in \mathcal{B}_c^{\mathrm{split}}] > 0$. Therefore
$$Z'_{w,b} = \sum_{u \in X_{w,b}} \mathbb{E}_{c \sim r}\!\left[\mathbf{1}_{u \in \mathcal{B}_c^{\mathrm{split}}}\frac{w(u)}{p_u}\right] = \mathbb{E}_{c \sim r}\!\left[\sum_{u \in \mathcal{B}_c^{\mathrm{split}}} \frac{w(u)}{p_u}\right] \le \frac{R}{\varepsilon} \max_{u \in X_{w,b}} \frac{w(u)}{p_u}.$$
(If $X_{w,b} = \emptyset$, $Z'_{w,b} = 0$ and (6) is trivial.)

Fix any $u \in X_{w,b}$. Because $I_0(u)$ and $I_1(u)$ are disjoint and coordinates of $c$ are independent under $r$,
$$p_u = \Pr_{c \sim r}\!\left[\sum_{i \in I_0(u)} \mathbf{1}_{c_i = 0} \ge m_0\right] \cdot \Pr_{c \sim r}\!\left[\sum_{i \in I_1(u)} \mathbf{1}_{c_i = u_i} \ge m_1\right].$$
Apply Lemma 3 to each factor (using $\log_2(|I_0| + 1) + \log_2(|I_1| + 1) \le 2\log_2(n + 1)$; when $I_0 = \emptyset$ and $m_0 = 0$, the first factor is $1$ with zero loss):
$$\log_2 \frac{w(u)}{p_u} \le 2\log_2(n + 1) + \sum_{i \in I_0(u)} D_{\mathrm{KL}}\!\big(\hat{t}_0' \| \min(\hat{t}_0', r_i(0))\big) + \sum_{i \in I_1(u)} \!\Big(\log_2 h_i(u_i) + D_{\mathrm{KL}}\!\big(\hat{t}_1' \| \min(\hat{t}_1', r_i(u_i))\big)\Big) + \sum_{i \in B(u)} \log_2 h_i(u_i).$$
- For $i \in I_0(u)$, $r_i(0) = 1/(1 + S_i)$ and $1 - r_i(0) = S_i/(1 + S_i)$, so $D_{\mathrm{KL}}(\hat{t}_0' \| \min(\hat{t}_0', r_i(0))) = f_0(S_i; \hat{t}_0')$ identically.
- For $i \in I_1(u)$, write $c_i := c_i(u_i) = (\alpha h_i(u_i))^\gamma > 0$. By symmetry $L_i = -L_i$ and odd $p$, both $u_i$ and $-u_i$ lie in $L_i \setminus \{0\}$ with equal weight, so $S_i \ge 2 c_i$, hence $r_i(u_i) = c_i/(1 + S_i) < 1/2 < 1$. Therefore the unclipped divergence $D_{\mathrm{KL}}(\hat{t}_1' \| r_i(u_i))$ is finite and nonnegative (by Gibbs' inequality), so $D_{\mathrm{KL}}(\hat{t}_1' \| \min(\hat{t}_1', r_i(u_i))) \le D_{\mathrm{KL}}(\hat{t}_1' \| r_i(u_i))$ holds **even when $r_i(u_i) \ge \hat{t}_1'$**. Since $\gamma = 1/\hat{t}_1'$, we have $\log_2 h_i(u_i) = \hat{t}_1' \log_2 c_i - \log_2 \alpha$, so $\hat{t}_1' \log_2 c_i$ cancels **identically**:
  $$\log_2 h_i(u_i) + D_{\mathrm{KL}}(\hat{t}_1' \| r_i(u_i)) = -H_2(\hat{t}_1') + \hat{t}_1' \log_2(1 + S_i) + (1 - \hat{t}_1')\log_2\frac{1 + S_i}{1 + S_i - c_i} - \log_2 \alpha = f_1(c_i, S_i; \hat{t}_1') - \log_2 \alpha.$$
  (For $\hat{t}_1' = 1$, $\gamma = 1$, and $\log_2 h_i(u_i) - \log_2\frac{\alpha h_i(u_i)}{1+S_i} = \log_2(1+S_i) - \log_2\alpha = f_1(c_i, S_i; 1) - \log_2\alpha$.)
- For $i \in B(u)$, (4) gives $\log_2 h_i(u_i) \le \log_2 h_{\mathrm{tail}}^+$.

Since $|I_0(u)| = (1 - \omega)n$, $|I_1(u)| = (\omega - \beta)n$, and $|B(u)| = \beta n$, dividing by $n$ yields (6). $\square$

*Remark (why splitting $(m_0, m_1)$ helps sharply).* Setting $m_0/n$ near $1 - \omega$ ($\hat{t}_0' \approx 1$) and $m_1/n$ smaller matches the zero pattern of low-weight dual codewords near $w \approx Rn$ (recovering the $\binom{n}{Rn}$ combinatorial saving lost by Brascamp–Lieb at $w = R$), while automatically reducing to the standard Johnson–Chernoff weighting as $\omega \to 1$. At $\rho = 1/2, R = 0.64, \omega = 0.64, m = 30$, splitting lowers the flat-spectrum bound from $+0.0466$ to $-0.4763$.

---

## 4. Parameterized MDS Brascamp–Lieb Bound

**Lemma 5 (Parameterized `BL`).** *For any $\lambda \ge 0$, $\nu \in \mathbb{R}$, and $b \in \{0, \dots, n\}$ with $\beta = b/n$,*
$$\frac{1}{n}\log_2 Z'_b \le -\lambda R - \nu\beta + T \max_{i \in [n]} \log_2\!\left(1 + 2^{\lambda Q} M_{L,i} + 2^{(\lambda + \nu)Q} M_{T,i}\right), \tag{7}$$
*where $M_{L,i} := \sum_{a \in L_i \setminus \{0\}} h_i(a)^Q$ and $M_{T,i} := \sum_{a \notin L_i} h_i(a)^Q$.*

*Proof.* Define nonnegative functions $g_i : \mathbb{F}_{q_{\mathrm{f}}} \to \mathbb{R}_{\ge 0}$ by $g_i(0) = 1$, $g_i(a) = 2^\lambda h_i(a)$ for $a \in L_i \setminus \{0\}$, and $g_i(a) = 2^{\lambda + \nu} h_i(a)$ for $a \notin L_i$. Every $u \in C^\perp \setminus \{0\}$ with $|B(u)| = b$ has $\mathrm{wt}(u) \ge k + 1 > Rn$, so (as $\lambda \ge 0$) $\prod_{i=1}^n g_i(u_i) = 2^{\lambda \mathrm{wt}(u) + \nu b} w(u) \ge 2^{\lambda Rn + \nu \beta n} w(u)$. Applying the MDS Brascamp–Lieb inequality (`arXiv:2607.14650v2`, Theorem 3.1) to the $[n, n-k]$ MDS code $C^\perp$ (rate $T = 1/Q$) gives
$$Z'_b \le 2^{-\lambda Rn - \nu \beta n} \sum_{u \in C^\perp} \prod_{i=1}^n g_i(u_i) \le 2^{-\lambda Rn - \nu \beta n} \prod_{i=1}^n \left(1 + 2^{\lambda Q} M_{L,i} + 2^{(\lambda + \nu)Q} M_{T,i}\right)^{T}.$$
Taking $\frac{1}{n}\log_2$ yields (7). $\square$

---

## 5. Analytical Monotonicity and Interval-Enclosure Lemmas

For any $h_{\mathrm{hi}}, u_2, s_4 \ge 0$ and exponent $Q > 2$, define $s_{4c} := \min\{s_4, h_{\mathrm{hi}}^2 u_2\}$ and
$$M_{\mathrm{bound}}(h_{\mathrm{hi}}, Q, u_2, s_4) := \begin{cases} \min\!\left\{h_{\mathrm{hi}}^{Q-2} u_2,\; u_2^{(4-Q)/2} s_{4c}^{(Q-2)/2}\right\} & \text{if } 2 < Q \le 4, \\ \min\!\left\{h_{\mathrm{hi}}^{Q-2} u_2,\; h_{\mathrm{hi}}^{Q-4} s_{4c}\right\} & \text{if } Q > 4. \end{cases}$$

**Lemma 6 (Rigorous box enclosures).**
1. *(Moment bound.)* If $0 \le x_j \le h_{\mathrm{hi}}$, $\sum_j x_j^2 \le u_2$, and $\sum_j x_j^4 \le s_4$, then $\sum_j x_j^Q \le M_{\mathrm{bound}}(h_{\mathrm{hi}}, Q, u_2, s_4)$ for all $Q > 2$. The bound is non-decreasing in each of $(h_{\mathrm{hi}}, u_2, s_4)$, and each component term inside $\min\{\cdot, \cdot\}$ is exponential (hence monotone) in $Q$ on $(2, 4]$ and $[4, \infty)$. Thus on any interval $Q \in [Q_{\mathrm{lo}}, Q_{\mathrm{hi}}]$, $\sup_Q \min(b_1, b_2) \le \min(\sup_Q b_1, \sup_Q b_2)$ is rigorously enclosed by evaluating $b_1, b_2$ at the endpoints of each sub-regime $(2, 4]$ and $[4, \infty)$.
2. *(Residual sum $S_i$.)* For any $i \in [n]$ with $t_{1,i} \in [a, b]$ and $\gamma \ge 1$,
   $$S_i \le \alpha^\gamma\!\left(2 b^\gamma + \mathrm{rem}_{\mathrm{hi}}(a, b, \gamma)\right),$$
   where, setting $r_2 := \max\{0, s_2^+ - 2a^2\}$ and $r_4 := \max\{0, s_4^+ - 2a^4\}$ (and $0$ if $m = 1$),
   $$\mathrm{rem}_{\mathrm{hi}}(a, b, \gamma) := \min\!\left\{(2m - 2)b^\gamma,\; \begin{cases} (2m - 2)^{1 - \gamma/2} r_2^{\gamma/2} & \text{if } 1 \le \gamma \le 2, \\ M_{\mathrm{bound}}(b, \gamma, r_2, r_4) & \text{if } \gamma > 2. \end{cases}\right\}$$
   On any interval $\gamma \in [\gamma_{\mathrm{lo}}, \gamma_{\mathrm{hi}}]$, evaluating each component at regime endpoints over $[1, 2]$, $[2, 4]$, $[4, \infty)$ and taking $\min(\sup_\gamma \mathrm{cap}, \sup_\gamma \mathrm{val})$ gives a valid enclosure.
3. *(Monotonicity of $f_0$.)* For any $s \in [0, s_{\mathrm{hi}}]$ and $t' \in [0, t'_{\mathrm{hi}}]$, $f_0(s; t') \le f_0(s_{\mathrm{hi}}; t'_{\mathrm{hi}})$.
4. *(Quasiconvexity of $f_1$.)* For any $c_{\mathrm{hi}} > 0$, $s_{\mathrm{hi}} \ge 2 c_{\mathrm{hi}}$, $0 \le c \le c_{\mathrm{hi}}$, $2c \le s \le s_{\mathrm{hi}}$, and $t' \in [t'_{\mathrm{lo}}, t'_{\mathrm{hi}}] \subseteq (0, 1]$,
   $$f_1(c, s; t') \le \max_{t^* \in \{t'_{\mathrm{lo}}, t'_{\mathrm{hi}}\}} \max\!\big\{f_1(c_{\mathrm{hi}}, 2 c_{\mathrm{hi}}; t^*),\; f_1(c_{\mathrm{hi}}, s_{\mathrm{hi}}; t^*)\big\}.$$
5. *(Parameterized `BL` enclosure.)* For any $i \in [n]$, $t_{m,i} \in [0, t_{m,\max}^+]$ where $t_{m,\max}^+ := \min\{v_0^+, (s_2^+/(2m))^{1/2}, (s_4^+/(2m))^{1/4}\}$, and $u_{2,i} \in [2m t_{m,i}^2, s_2^+]$ (with $2m t_{m,i}^4 \le s_4^+$). On any box $(t_{m,i}, u_{2,i}) \in [a_1, b_1] \times [a_2, b_2]$ (skipping infeasible boxes with $2m a_1^2 > s_2^+$ or $2m a_1^4 > s_4^+$), letting $b_{2,\mathrm{eff}} := \min(b_2, s_2^+)$, $r_{2,\mathrm{hi}} := \max(0, s_2^+ - a_2)$, and $r_{4,\mathrm{hi}} := \max(0, s_4^+ - 2m a_1^4)$,
   $$M_{L,i} \le \min\!\big\{2m (v_0^+)^Q,\; M_{\mathrm{bound}}(v_0^+, Q, b_{2,\mathrm{eff}}, s_4^+)\big\}, \qquad M_{T,i} \le M_{\mathrm{bound}}\!\left(\min\!\big\{b_1, \sqrt{r_{2,\mathrm{hi}}/2}\big\},\, Q,\, r_{2,\mathrm{hi}},\, r_{4,\mathrm{hi}}\right).$$

*Proof.*
1. Clearly $\sum_j x_j^4 \le \min\{s_4, h_{\mathrm{hi}}^2 \sum_j x_j^2\} \le s_{4c}$, and $\sum_j x_j^Q \le h_{\mathrm{hi}}^{Q-2} \sum_j x_j^2 \le h_{\mathrm{hi}}^{Q-2} u_2$. For $2 < Q \le 4$, Hölder's inequality with $\theta = (Q-2)/2 \in (0, 1]$ gives $\sum_j x_j^Q \le (\sum_j x_j^2)^{1-\theta}(\sum_j x_j^4)^\theta \le u_2^{(4-Q)/2} s_{4c}^{(Q-2)/2}$. For $Q > 4$, $\sum_j x_j^Q \le h_{\mathrm{hi}}^{Q-4} \sum_j x_j^4 \le h_{\mathrm{hi}}^{Q-4} s_{4c}$. Every exponent of $(h_{\mathrm{hi}}, u_2, s_4)$ is nonnegative, so monotonicity holds; each term has the form $C \cdot K^Q$, hence is monotone in $Q$ on each regime.
2. Since $L_i$ contains the top antipodal pair attaining $t_{1,i} \in [a, b]$ (two distinct nonzero elements for odd $p$), $S_i = 2(\alpha t_{1,i})^\gamma + \alpha^\gamma \sum_{a' \in L_i \setminus \{0, \pm a_{i,1}\}} h_i(a')^\gamma$. The remaining $2m - 2$ elements each lie in $[0, b]$ with $\sum h^2 \le r_2$ and $\sum h^4 \le r_4$; the cap $(2m-2)b^\gamma$ is trivial, $\gamma \le 2$ follows from Hölder's inequality, and $\gamma > 2$ follows from part 1.
3. For $t' \in (0, 1)$ and $s > (1-t')/t'$, $\frac{\partial f_0}{\partial s} = \frac{t's - (1-t')}{s(1+s)\ln 2} > 0$ and $\frac{\partial f_0}{\partial t'} = \log_2\frac{t's}{1-t'} > 0$; at $t' = 1$, $f_0 = \log_2(1+s)$ is increasing in $s$, and at $t' = 0$ or $s \le (1-t')/t'$, $f_0 = 0$.
4. Fix $t' \in (0, 1]$ (at $t' = 1$, $f_1 = \log_2(1+s)$ is strictly increasing in $s$, so the claim is immediate). For fixed $c$, $\frac{\partial f_1}{\partial s} = \frac{t'(1+s) - c}{(1+s)(1+s-c)\ln 2}$, whose numerator is linear and strictly increasing in $s$; hence $s \mapsto f_1(c, s; t')$ is quasiconvex and attains its maximum on any interval at the endpoints. For fixed $s$, $\frac{\partial f_1}{\partial c} = \frac{1-t'}{(1+s-c)\ln 2} \ge 0$, so $c \mapsto f_1(c, s; t')$ is non-decreasing. Along $s = 2c$, $\frac{d}{dc}f_1(c, 2c; t') = \frac{1 + t' + 2t'c}{(1+2c)(1+c)\ln 2} > 0$. Therefore:
   - if $s \ge 2 c_{\mathrm{hi}}$, then $f_1(c, s; t') \le f_1(c_{\mathrm{hi}}, s; t') \le \max\{f_1(c_{\mathrm{hi}}, 2c_{\mathrm{hi}}; t'), f_1(c_{\mathrm{hi}}, s_{\mathrm{hi}}; t')\}$;
   - if $2c \le s < 2 c_{\mathrm{hi}}$, then $c \le s/2 < c_{\mathrm{hi}}$, so $f_1(c, s; t') \le f_1(s/2, s; t') \le f_1(c_{\mathrm{hi}}, 2c_{\mathrm{hi}}; t')$.
   Finally, for fixed $(c, s)$, $\frac{\partial^2 f_1}{\partial (t')^2} = \frac{1}{t'(1-t')\ln 2} > 0$, so $t' \mapsto f_1(c, s; t')$ is convex and attains its maximum on $[t'_{\mathrm{lo}}, t'_{\mathrm{hi}}]$ at the endpoints.
5. Since $L_i \setminus \{0\}$ has $2m$ elements each in $[t_{m,i}, v_0^+]$, we have $2m t_{m,i}^2 \le u_{2,i} \le s_2^+$ and $2m t_{m,i}^4 \le s_4^+$, giving $t_{m,i} \le t_{m,\max}^+$. For $M_{L,i}$, use part 1 with $h_{\mathrm{hi}} = v_0^+$ and $u_{2,i} \le b_{2,\mathrm{eff}}$, plus the trivial bound $2m(v_0^+)^Q$. For $M_{T,i}$, every $a \notin L_i$ appears with $-a \notin L_i$ (odd $p$) and satisfies $h_i(a) \le t_{m,i} \le b_1$ and $2 h_i(a)^2 \le \sum_{a' \notin L_i} h_i(a')^2 = \sum_{a' \ne 0} h_i(a')^2 - u_{2,i} \le r_{2,\mathrm{hi}}$; also $\sum_{a' \notin L_i} h_i(a')^4 \le s_4^+ - \sum_{a' \in L_i\setminus\{0\}} h_i(a')^4 \le s_4^+ - 2m t_{m,i}^4 \le r_{4,\mathrm{hi}}$. Apply part 1. $\square$

---

## 6. Main Theorem and Certified Rate Table

**Theorem 1 (Split Weighted Johnson–Chernoff + MDS Brascamp–Lieb bound for MDS Max-LINSAT).**
*For every row $(\rho, R_0, m, \eta, \mathrm{margin})$ in the certified table below (with $\eta = 10^{-5}$, $\mathrm{margin} = 5 \times 10^{-4}$, $\delta = 10^{-4}$, $\delta_n = 10^{-5}$), the following holds. Let $q_{\mathrm{f}} = p^e$ be a prime power with $p = \omega(1)$ (arbitrary $e \ge 1$; no $\log q_{\mathrm{f}} \le \mathrm{poly}(n)$ assumption required), and let $n, k$ be positive integers with $R = k/n \in [R_0, 1)$ and $1 - R = \Omega(1)$. Then for every $[n, k]$ MDS code $C \subseteq \mathbb{F}_{q_{\mathrm{f}}}^n$ and every family of subsets $S_1, \dots, S_n \subseteq \mathbb{F}_{q_{\mathrm{f}}}$ satisfying $|S_i| \ge \rho q_{\mathrm{f}}$ (or $|S_i| = \rho q_{\mathrm{f}} + O(1)$) for all $i \in [n]$, there exists a codeword $x \in C$ with $x_i \in S_i$ for all $i \in [n]$ ($s = 1$) for all sufficiently large $n$ (and all sufficiently large $p \ge P_0(\rho, \eta)$).*

*Proof.* By shrinking each $S_i$ if necessary, assume $|S_i| = \rho q_{\mathrm{f}} + O(1)$. For $p \ge \max\{3, 2m + 1, P_0(\rho, \eta)\}$, Corollary 1 gives (3). First verify the theorem at $R = R_0$. The interval-arithmetic certificate (`certify_wjx_bl.py`, generated in `mpmath.iv` at 30 decimal digits, stored in `certified_table.json`, and independently re-verified at 50 decimal digits by `verify_certificates.py`) partitions $[0, 1]$ into contiguous subintervals $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ with zero gaps, each certified by either:
- **Type `BL`:** fixed $(\lambda, \nu)$ with $\lambda \ge 0$, where Lemma 5 and Lemma 6(5) (covering $[0, t_{m,\max}^+] \times [2m t_m^2, s_2^+]$ with zero gaps, using $-\nu\beta \le \max(-\nu\beta_{\mathrm{lo}}, -\nu\beta_{\mathrm{hi}})$) certify $\frac{1}{n}\log_2 Z'_b \le -\mathrm{margin}$ for every $b/n \in [\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$; hence $Z'_{w,b} \le Z'_b \le 2^{-\mathrm{margin}\cdot n}$.
- **Type `split-WJX`:** $(1 - \beta_{\mathrm{hi}})^2 > 1 - R_0$, constant $t_{\mathrm{box}} > \max\{\frac{1 - \beta_{\mathrm{lo}}}{q}, t_J(\beta_{\mathrm{hi}}, R_0, q)\} + \delta$ with $t_{\mathrm{box}} < 1 - \beta_{\mathrm{hi}}$ (giving $\varepsilon_{\mathrm{box}} > \delta^2 = 10^{-8}$ uniformly on $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ by Lemma 2), and a gap-free partition of $[\max(R_0, \beta_{\mathrm{lo}}), 1]$ into subintervals $[\omega_{\mathrm{lo}}, \omega_{\mathrm{hi}}]$. On each box $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}] \times [\omega_{\mathrm{lo}}, \omega_{\mathrm{hi}}]$ with certificate $(t_0, \alpha)$ and all $n \ge 1/\delta_n = 10^5$, choosing
  - if `t0_ex = True`: $m_0 = n - w$ ($\hat{t}_0' = 1$ identically), $t_1 = t_{\mathrm{box}} - (1 - \omega_{\mathrm{hi}})$, and $m_1 = w - b$ (if `t1_ex = True`) or $m_1 = \lceil t_1 n \rceil$ (otherwise), so $m_0 + m_1 \ge t_{\mathrm{box}} n$ and $\hat{t}_1' \in [t'_{1,\mathrm{lo}}, t'_{1,\mathrm{hi}}]$;
  - if `t0_ex = False`: $m_0 = 0$ (if $t_0 = 0$) or $m_0 = \lceil t_0 n \rceil$ (if $t_0 > 0$), and $m_1 = w - b$ (if `t1_ex = True`) or $m_1 = \lceil (t_{\mathrm{box}} - t_0)n \rceil$ (otherwise), so $m_0 + m_1 \ge t_{\mathrm{box}} n$, $\hat{t}_0' \le t'_{0,\mathrm{hi}}$, and $\hat{t}_1' \in [t'_{1,\mathrm{lo}}, t'_{1,\mathrm{hi}}]$;

  Lemma 4 and Lemma 6(2)–(4) (covering $t_1 \in [0, v_0^+]$ with zero gaps, bounding $(1-\omega)M_{f_0} \le (1-\omega_{\mathrm{lo}})M_{f_0}$, $(\omega-\beta)A \le \max\{(\omega_{\mathrm{lo}}-\beta_{\mathrm{hi}})A, (\omega_{\mathrm{hi}}-\beta_{\mathrm{lo}})A\}$, and $\beta\log_2 h_{\mathrm{tail}}^+ \le \beta_{\mathrm{lo}}\log_2 h_{\mathrm{tail}}^+$ since $h_{\mathrm{tail}}^+ < 1$) certify
  $$\frac{1}{n}\log_2 Z'_{w,b} \le -\mathrm{margin} + \frac{\log_2(R_0/\delta^2) + 2\log_2(n+1)}{n}$$
  for every $(w, b)$ in the box.

Summing over all at most $(n+1)^2$ pairs $(w, b)$ with $k + 1 \le w \le n$ and $0 \le b \le w$ gives $Z' \le (n+1)^4 (R_0/\delta^2) 2^{-\mathrm{margin}\cdot n} \to 0$ as $n \to \infty$, so $Z' < 1$ and (1) gives $s = 1$.

Finally, **monotonicity to all $R \in [R_0, 1)$ with $1 - R = \Omega(1)$:** set $T = 1 - R \in (0, T_0]$ and $Q = 1/T \ge Q_0 = 1/T_0$ (where $T_0 = 1 - R_0$).
- On every `BL` segment with certificate $(\lambda, \nu)$ ($\lambda \ge 0$), apply Lemma 5 at rate $R$ with rescaled parameters $\tilde{\lambda} := \frac{T}{T_0}\lambda \ge 0$ and $\tilde{\nu} := \frac{T}{T_0}\nu \in \mathbb{R}$. Then $\tilde{\lambda}Q = \lambda Q_0$ and $(\tilde{\lambda}+\tilde{\nu})Q = (\lambda+\nu)Q_0$. Since $v_0^+ < 1$ (verified for every row in the table), every $a \ne 0$ satisfies $h_i(a)^Q \le h_i(a)^{Q_0}$, so $M_{L,i}^{(Q)} \le M_{L,i}^{(Q_0)}$ and $M_{T,i}^{(Q)} \le M_{T,i}^{(Q_0)}$. Since $\lambda \ge 0$ and $R \ge R_0$, $-\tilde{\lambda} R \le -\frac{T}{T_0}\lambda R_0$ and $-\tilde{\nu}\beta = -\frac{T}{T_0}\nu\beta$. Therefore $\frac{1}{n}\log_2 Z'_b \le -\frac{T}{T_0}\cdot\mathrm{margin} < 0$.
- On every `split-WJX` box, every $(w, b)$ with $w > Rn$ satisfies $w > R_0 n$, and the exact same $(t_{\mathrm{box}}, m_0, m_1, \alpha)$ yields $\varepsilon' = \varepsilon_{\mathrm{box}} + (R - R_0) > \delta^2$ and the exact same upper bound $\le -\mathrm{margin} + O(\frac{\log n}{n})$.

Since $1 - R = \Omega(1)$, we have $\frac{T}{T_0}\cdot\mathrm{margin} = \Omega(1)$, so $Z' \le (n+1)^4 (R/\delta^2) 2^{-\Omega(n)} < 1$ for all sufficiently large $n$. $\square$

### Certified Rate Table (`mpmath.iv`, generated at `iv.dps = 30`, independently re-verified at `iv.dps = 50`; $\eta = 10^{-5}$, $\mathrm{margin} = 5 \times 10^{-4}$, $\delta = 10^{-4}$, $\delta_n = 10^{-5}$)

| $\rho$ | $R_{\mathrm{HY}}$ (`2607.14650v2` Thm. 7.1, `iv` lb) | $R_{\mathrm{DQI}} = \min(1, 2(1-\rho))$ | **$R_0$ (ours, $s=1$ for all $R \ge R_0$)** | Gain $R_{\mathrm{HY}} - R_0$ | $m$ ($q=1+2m$) | Worst `iv` ub ($\le -5\times 10^{-4}$) | $\beta$-segs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.050` | `0.99838` | `1.000` | **`0.972`** | `+0.0264` | `15` (`31`) | `-0.00093` | `7` |
| `0.100` | `0.99109` | `1.000` | **`0.937`** | `+0.0541` | `10` (`21`) | `-0.00053` | `11` |
| `0.150` | `0.97522` | `1.000` | **`0.896`** | `+0.0792` | `10` (`21`) | `-0.00050` | `16` |
| `0.200` | `0.94964` | `1.000` | **`0.862`** | `+0.0876` | `7` (`15`) | `-0.00050` | `16` |
| `0.250` | `0.91575` | `1.000` | **`0.818`** | `+0.0978` | `10` (`21`) | `-0.00050` | `15` |
| `0.300` | `0.87662` | `1.000` | **`0.777`** | `+0.0996` | `14` (`29`) | `-0.00050` | `16` |
| `0.350` | `0.83528` | `1.000` | **`0.739`** | `+0.0963` | `35` (`71`) | `-0.00050` | `14` |
| `0.400` | `0.79367` | `1.000` | **`0.707`** | `+0.0867` | `75` (`151`) | `-0.00050` | `12` |
| `0.450` | `0.75229` | `1.000` | **`0.684`** | `+0.0683` | `70` (`141`) | `-0.00050` | `14` |
| **`0.500`** | `0.71576` | `1.000` | **`0.661`** | **`+0.0548`** | `50` (`101`) | `-0.00050` | `14` |
| `0.550` | `0.67679` | `0.900` | **`0.637`** | `+0.0398` | `25` (`51`) | `-0.00050` | `13` |
| `0.600` | `0.63825` | `0.800` | **`0.614`** | `+0.0243` | `20` (`41`) | `-0.00050` | `10` |
| `0.650` | `0.60154` | `0.700` | **`0.588`** | `+0.0135` | `20` (`41`) | `-0.00050` | `7` |
| `0.700` | `0.56666` | `0.600` | **`0.563`** | `+0.0037` | `20` (`41`) | `-0.00052` | `6` |
| `0.725` | `0.54977` | `0.550` | **`0.546`** | `+0.0038` | `15` (`31`) | `-0.00050` | `12` |
| `0.730` | `0.54642` | `0.540` | **`0.543`** | `+0.0034` | `15` (`31`) | `-0.00051` | `6` |
| `0.750` | `0.53311` | `0.500` | **`0.532`** | `+0.0011` | `15` (`31`) | `-0.00050` | `10` |

*Notes:* At $\rho = 0.500$, `arXiv:2604.09533v2` Corollary 1.6 guarantees $s = 1 - o(1)$ for $R \ge 0.7496$, so $R_0 = 0.661$ improves it by $+0.0886$. At $\rho = 0.730$ and $0.750$, the table beats `arXiv:2607.14650v2` Theorem 7.1 while DQI already achieves $s = 1 - o(1)$ at $R > 2(1-\rho)$; at $\rho = 0.725$, $R_0 = 0.546$ strictly beats **both** $R_{\mathrm{HY}} \approx 0.54977$ and $R_{\mathrm{DQI}} = 0.550$. (Also, an alternative smaller-$m$ certificate for $\rho = 0.500$ gives $R_0 = 0.663$ with $m = 30$, $q = 61$, and `12` segments.)

---

## Verification and Reproduction

- `submission/PC-007272/verify_lemmas.py`: standalone numerical verification of (1) the exact $\tau = 1$ Fourier identity on an explicit MDS (GRS) code over $\mathbb{F}_{13}$, (2) Lemmas 4.2–4.4 on $\mathbb{F}_{101}$ and prime-power $\mathbb{F}_{11^2}$ (including the coset-union extremal set), (3) the ball-size lemma on an explicit $\mathbb{F}_{13}$ MDS dual code, (4) exact DP verification of the zero-infinity KL lower bound (including $r_i > \hat{t}'$, $r_i = 1$, and $r_i = 2^{-1000}$), (5) per-coordinate `split-WJX` cancellation to `1e-50` precision (including $h_i = 2^{-1000}$ and boundary cases $t_0' \in \{0, 1\}, t_1' = 1$), (6) end-to-end verification of $Z'_{w,b} \le (R/\varepsilon)\max w(u)/p_u \le$ analytic `split-WJX` bound on $\mathbb{F}_{13}$, and (7) monotonicity/box-enclosure checks for $f_0, f_1, \mathrm{rem}_{\mathrm{hi}}, M_L, M_T$.
- `submission/PC-007272/certify_wjx_bl.py`: generates and validates `submission/PC-007272/certified_table.json` in `mpmath.iv` at 30 decimal digits (also certifying the `arXiv:2607.14650v2` Theorem 7.1 baseline brackets `[R_HY_iv_lo, R_HY_iv_hi]`).
- `submission/PC-007272/verify_certificates.py`: proposal-free re-verification of every stored `BL` and `split-WJX` segment in `certified_table.json` (plus gap-free coverage of $\beta \in [0, 1]$ and $\omega \in [\max(R_0, \beta_{\mathrm{lo}}), 1]$, $v_0^+ < 1$, and HY baseline brackets) at **50-digit** `mpmath.iv` precision.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007272/verify_lemmas.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007272/verify_certificates.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007272/certify_wjx_bl.py  # regenerates certified_table.json from scratch
```

## Weakest Step / Open Gap

1. **Gap to Question 1.14:** The full conjecture (`arXiv:2604.09533v2` Question 1.14: $s = 1$ for all $R \ge 2\mu_1(\rho)$ on arbitrary prime-field MDS codes) remains open; at $\rho = 1/2$, we lower the arbitrary-MDS bound from `0.7158` to `0.661`, still above the DQI improvement threshold $2\mu_0(1/2) \approx 0.6225$ (and above the RS-specific $R > 0.5$ threshold of `arXiv:2610.12357v2` Theorem 1.11).
2. **Tightness of the `split-WJX_q + BL` analysis:** We use only a single top-$2m$ cutoff $L_i$ and the $q$-ary Johnson collision bound in Lemma 2. Multi-scale cutoffs (or tighter constant-weight/list-size bounds inside $\mathcal{B}_c$) and optimizing the sampling distribution beyond $r_i(a) \propto h_i(a)^\gamma$ may push $R_{\mathrm{new}}(1/2)$ lower still.
3. **Asymptotic $n, p$ regime:** As in `arXiv:2607.14650v2` Theorem 7.1, the certificate guarantees $s = 1$ for sufficiently large $n$ (explicitly $n \ge \max\{10^5, N_0\}$ where $(n+1)^4 (R/\delta^2) 2^{-\frac{T}{T_0}\cdot 5\times 10^{-4}\cdot n} < 1$) and sufficiently large $p \ge \max\{2m+1, P_0(\rho, 10^{-5})\}$ (explicit constants available from Lemma 1(b)–(c)).

## References

- **[SW26a]** Yihang Sun and Mary Wootters, *On Worst-Case Optimal Polynomial Intersection*, `arXiv:2604.09533v2` [cs.DM], 27 Nov 2026 (Corollary 1.6, Theorem 1.8, Question 1.14, Section 3.2 citing `[GW16]`, Remark 4.13).
- **[HY26]** Shuji Horinaga and Takashi Yamakawa, *Worst-Case Quantum Algorithm for Optimal Polynomial Intersection Beyond Decoded Quantum Interferometry*, `arXiv:2607.14650v2` [quant-ph], 22 Oct 2026 (Theorem 3.1, Lemmas 4.2–4.4, Theorem 4.5, Lemmas 4.7–4.8, Section 4.2, Theorem 7.1, Lemma 7.3, Eq. (39)).
- **[SW26b]** Yihang Sun and Mary Wootters, *Improved Local Leakage Resilience of Shamir Secret Sharing and Worst-Case Optimal Polynomial Intersection*, `arXiv:2610.12357v2` [quant-ph], 3 Nov 2026 (Theorems 1.9, 1.11, 1.13).

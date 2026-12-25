# PC-015091 — Partial Results on Alphabet Cardinality for the Binary-Output Triangle Network

**Status / verdict:** `partial` (does **not** decide whether $k = 6$ is universally necessary vs. $k \le 5$ for all full-support non-symmetric binary-output triangle-local distributions).

We study the minimal triangle network $\Delta$ with three parties $A, B, C$ having no inputs and binary outputs $a, b, c \in \{0, 1\}$, sharing three mutually independent classical sources $\alpha$ (to $B, C$), $\beta$ (to $A, C$), and $\gamma$ (to $A, B$):
$$
P(a, b, c) = \int_{\Omega_\alpha}\!\int_{\Omega_\beta}\!\int_{\Omega_\gamma} P_A(a|\beta,\gamma)\, P_B(b|\gamma,\alpha)\, P_C(c|\alpha,\beta)\; d\rho_\alpha(\alpha)\,d\rho_\beta(\beta)\,d\rho_\gamma(\gamma).
$$
Rosset, Gisin, and Wolfe (`arXiv:1709.00707`, Prop. 3 / `Prop:BetterBound`) proved that every triangle-local $P$ admits a model with $|\Omega_\alpha|, |\Omega_\beta|, |\Omega_\gamma| \le 6$ by applying Fenchel's variant of Carathéodory's theorem sequentially to each source. Da Silva, Pozas-Kerstjens, and Parisio (`arXiv:2503.16654`) numerically characterized the party-permutation-symmetric slice using models of cardinalities `333`, `322`, `422`, and `332`, leaving open whether non-symmetric distributions saturate the bound of $6$.

*(Note: All cited papers—`arXiv:1709.00707` and `arXiv:2503.16654`—were opened directly from source. Zenodo record `25392208` was HTTP 403/anti-bot gated and was neither accessed nor relied upon.)*

---

## Summary of Results

We prove three exact structural theorems and report targeted numerical findings:

1. **Theorem 1 (Zero-entry cardinality reduction — rigorous proof).** Every binary-output triangle-local distribution with at least one zero probability ($z = |\{t \in \{0,1\}^3 : P(t) = 0\}| \ge 1$) admits a model with all sources of cardinality at most $5$ (and smaller bounds for $z \ge 2$). In particular, any binary triangle-local distribution requiring alphabet size $6$ on *any* source must have **strictly full support** ($P(a,b,c) > 0$ for all eight outcomes).
2. **Theorem 2 (Binary-source reduction and one-side collapse — rigorous proof).**
   - If a binary triangle-local distribution admits a local model (with arbitrary measurable spaces for the other two sources) in which at least one source is binary (say $|\Omega_\beta| = 2$), then it admits a $(4, 2, 4)$ model (and $(4, 2, 2)$ if two sources are binary). Hence any distribution requiring cardinality $\ge 5$ on any source requires all three sources to have cardinality $\ge 3$.
   - *One-side collapse:* Two values of a source with identical conditional response probabilities on *either* connected party (regardless of the other party's response) merge exactly into one source value without altering $P(a,b,c)$.
3. **Theorem 3 (Sharp exact-rational dichotomy for the single-source step of `Prop:BetterBound` in `arXiv:1709.00707` — computer-certified in exact $\mathbb{Q}$ arithmetic).**
   - **(a) Exact $(3,3)$ obstruction to `6 -> 5`:** We construct an explicit rational $(P_\beta, P_\gamma, P_A)$ with $|\Omega_\beta| = |\Omega_\gamma| = 3$ and deterministic $A \in \{0,1\}^{3\times 3}$, and an explicit full-support distribution $P$ ($\min P = 21/2000 = 0.0105 > 0$) in $\operatorname{conv}(U_\alpha)$, such that **every** representation of $P$ keeping $(P_\beta, P_\gamma, P_A)$ fixed requires **all $6$** values of $\alpha$. Thus `Prop:BetterBound` cannot be lowered from $6$ to $5$ one source at a time once $\min(|\Omega_\beta|, |\Omega_\gamma|) \ge 3$. When $(P_\beta, P_\gamma, P_A)$ are allowed to vary, the exact same $P$ admits an explicit exact rational $(2, 2, 1)$ model.
   - **(b) Exact $(2,2)$ tightness:** We construct an explicit rational $(P_\beta, P_\gamma, P_A)$ with $|\Omega_\beta| = |\Omega_\gamma| = 2$ and full-support barycenter $P$ ($\min P = 3/70 > 0$) in $\operatorname{conv}(U_\alpha)$ requiring all $4$ values of $\alpha$ when $(P_\beta, P_\gamma, P_A)$ are held fixed, matching the upper bound of Theorem 2.
4. **Numerical findings (not global infeasibility proofs):**
   - Across 1,221 diverse non-symmetric targets (716 nonlocal) and 300 targeted perturbations around asymmetric $W$ models (208 nonlocal), plus 4 adversarial minimax hunts, we found **zero** distributions appearing to require cardinality $5$ or $6$ (and zero requiring $(4,4,3)$ or $(4,4,4)$).
   - We found non-symmetric full-support $(4,3,3)$ and $(3,4,3)$ boundary candidates (`aW17_b3`: $d_{433} = 0.008425158$ vs. $d_{333}(24\text{k}) = 0.008735847$, gap $+3.107\times 10^{-4}$; `aWDD_53`: $d_{343} = 0.030069850$ vs. $d_{333}(24\text{k}) = 0.030905281$, gap $+8.354\times 10^{-4}$) that resist one-side collapse and generalize the `W2` $(4,2,2)$ structure of `arXiv:2503.16654`.
   - On the `W2` $(4,2,2)$ surface of `arXiv:2503.16654` Eq. (W2), we find a $(3,3,2)$ fit at $(x, y) = (0.5497562303851395, 0.90)$ with Euclidean probability distance $8.233 \times 10^{-8}$ (whereas $(3,2,2)$ gives $2.162 \times 10^{-3}$), and continuation fits 405/420 sampled `W2` points in $(3,3,2)$ to $\le 10^{-6}$ (with 15 remaining points up to $5.865\times 10^{-4}$, maximum at $(0.562923, 0.95)$).

All exact theoretical claims are independently re-checked in pure rational arithmetic by `submission/PC-015091/certify_theorems.py`. Numerical checks are reproduced by `submission/PC-015091/reproduce_numerics.py` (using `submission/PC-015091/fast_fit.c`).

---

## Exact Proofs

### Preliminary Lemma (Fenchel–Bunt, self-contained proof)
Let $S \subset \mathbb{R}^d$ ($d \ge 1$) be a compact set with at most $d$ connected components, and let $x \in \operatorname{conv}(S)$. Then $x$ is a convex combination of at most $d$ points of $S$.

*Proof.* By Carathéodory's theorem, write $x = \sum_{i=1}^m w_i x_i$ with $x_i \in S$, $w_i > 0$, $\sum_{i=1}^m w_i = 1$, and $m \le d + 1$ minimal. Suppose for contradiction that $m = d + 1$. Then $\{x_1, \dots, x_{d+1}\}$ must be affinely independent (otherwise a nontrivial affine dependence $\sum c_i x_i = 0$, $\sum c_i = 0$ eliminates one point). Since $S$ has at most $d$ connected components, by pigeonhole two points—say $x_1, x_2$—lie in the same compact connected component $S_1 \subseteq S$.

For any $a \in \mathbb{R}^d$, define the determinant
$$
D(a) := \det\!\begin{bmatrix} a - x_{d+1} & x_2 - x_{d+1} & \cdots & x_d - x_{d+1} \end{bmatrix},
$$
and for $i = 1, \dots, d + 1$, let $N_i(a)$ be the determinant obtained by replacing column $i$ of $[a - x_{d+1}, x_2 - x_{d+1}, \dots, x_d - x_{d+1}]$ (for $i \le d$) with $x - x_{d+1}$, and set $N_{d+1}(a) := D(a) - \sum_{i=1}^d N_i(a)$. By Cramer's rule, whenever $D(a) \neq 0$, $c_i(a) = N_i(a)/D(a)$ are the unique affine coordinates of $x$ in terms of $(a, x_2, \dots, x_{d+1})$. Flipping the sign of $D$ and all $N_i$ if needed, assume $D(x_1) > 0$. Then $N_i(x_1) = w_i D(x_1) > 0$ for all $i = 1, \dots, d+1$. Note that $N_1(a) \equiv N_1(x_1) =: N_1 > 0$ is constant in $a$, and each $N_i(a)$ is continuous in $a$.

Consider the two closed subsets of $S_1$:
$$
U_+ := \{a \in S_1 : N_i(a) \ge 0 \text{ for all } i = 2, \dots, d+1\}, \qquad
U_- := \{a \in S_1 : \min_{2 \le i \le d+1} N_i(a) \le 0\}.
$$
Clearly $U_+ \cup U_- = S_1$ and $x_1 \in U_+$. At $a = x_2$, the matrix has two identical columns so $D(x_2) = 0$, whence $\sum_{i=2}^{d+1} N_i(x_2) = D(x_2) - N_1 = -N_1 < 0$; therefore $\min_{2 \le i \le d+1} N_i(x_2) \le -N_1 / d < 0$, so $x_2 \in U_-$. Since $S_1$ is connected, there exists $a^* \in U_+ \cap U_-$. At $a^*$, we have $N_i(a^*) \ge 0$ for all $i \ge 2$ with equality for at least one $k \ge 2$, and
$$
D(a^*) = N_1 + \sum_{i=2}^{d+1} N_i(a^*) \ge N_1 > 0.
$$
Thus $c_i(a^*) = N_i(a^*)/D(a^*) \ge 0$ for all $i$, $\sum c_i(a^*) = 1$, $c_k(a^*) = 0$, and $x = c_1(a^*) a^* + \sum_{i=2}^{d+1} c_i(a^*) x_i$, expressing $x$ as a convex combination of at most $d$ points of $S$, contradicting minimality. $\blacksquare$

*(In particular, taking one connected component gives Fenchel's theorem: compact connected $S \subset \mathbb{R}^d$ has Carathéodory number $\le d$.)*

---

### Notation for Single-Source Slices
Given a finite local model $(\Omega_\alpha, \Omega_\beta, \Omega_\gamma, P_\alpha, P_\beta, P_\gamma, P_A, P_B, P_C)$ of $P$ (which exists by `arXiv:1709.00707`, Prop. 1/2), drop any source value with zero probability so $P_\alpha, P_\beta, P_\gamma > 0$ everywhere. Fix $(P_\beta, P_\gamma, P_A)$ and parameterize any choice of $(P_B, P_C)$ for a single value of $\alpha$ by $y = (y_\gamma)_{\gamma\in\Omega_\gamma} \in [0,1]^{\Omega_\gamma}$ with $y_\gamma = P_B(1|\gamma,\alpha)$ and $z = (z_\beta)_{\beta\in\Omega_\beta} \in [0,1]^{\Omega_\beta}$ with $z_\beta = P_C(1|\alpha,\beta)$. Define the continuous bilinear-in-$(y,z)$ map
$$
\Phi_A(y, z)(a, b, c) := \sum_{\beta \in \Omega_\beta}\sum_{\gamma \in \Omega_\gamma} P_\beta(\beta)P_\gamma(\gamma) P_A(a|\beta,\gamma) \big(b y_\gamma + (1-b)(1-y_\gamma)\big) \big(c z_\beta + (1-c)(1-z_\beta)\big).
$$
Then $P = \sum_{\alpha \in \Omega_\alpha} P_\alpha(\alpha)\, \Phi_A(y^{(\alpha)}, z^{(\alpha)})$, and every $\Phi_A(y, z)$ satisfies the marginal constraint $\sum_{b,c} \Phi_A(y, z)(a,b,c) = P(a)$.

Equivalently, in $\pm 1$ spin coordinates ($a,b,c \in \{+1,-1\}$, mapping $0 \mapsto +1$ and $1 \mapsto -1$; $\tilde{y}_\gamma = 1 - 2y_\gamma \in [-1,1]$, $\tilde{z}_\beta = 1 - 2z_\beta \in [-1,1]$, $\tilde{A}_{\beta\gamma} = P_A(0|\beta,\gamma) - P_A(1|\beta,\gamma) \in [-1,1]$), $\langle a \rangle = \sum_{\beta,\gamma} P_\beta(\beta) P_\gamma(\gamma) \tilde{A}_{\beta\gamma}$ is constant in $(\tilde y, \tilde z)$, and the remaining 6 correlator coordinates are
$$
\tilde\Phi_A(\tilde y, \tilde z) = \big(\langle b\rangle,\, \langle c\rangle,\, \langle bc\rangle,\, \langle ab\rangle,\, \langle ac\rangle,\, \langle abc\rangle\big) \in \mathbb{R}^6,
$$
where
$$
\langle b\rangle = \sum_\gamma P_\gamma(\gamma)\tilde y_\gamma,\quad
\langle c\rangle = \sum_\beta P_\beta(\beta)\tilde z_\beta,\quad
\langle bc\rangle = \langle b\rangle\langle c\rangle,
$$
$$
\langle ab\rangle = \sum_{\beta,\gamma} P_\beta(\beta)P_\gamma(\gamma)\tilde A_{\beta\gamma}\tilde y_\gamma,\quad
\langle ac\rangle = \sum_{\beta,\gamma} P_\beta(\beta)P_\gamma(\gamma)\tilde A_{\beta\gamma}\tilde z_\beta,\quad
\langle abc\rangle = \sum_{\beta,\gamma} P_\beta(\beta)P_\gamma(\gamma)\tilde A_{\beta\gamma}\tilde z_\beta\tilde y_\gamma.
$$
By symmetry of the triangle, analogous maps $\Phi_B, \Phi_C$ hold for sources $\beta$ (fixing $P(b)$) and $\gamma$ (fixing $P(c)$).

---

### Theorem 1 (Zero-Entry Cardinality Bounds)
Let $P(a,b,c)$ be a binary-output triangle-local distribution, and let $Z := \{t \in \{0,1\}^3 : P(t) = 0\}$ with $z := |Z| \ge 1$.
1. If any single-party marginal vanishes (e.g., $P(a = a_0) = 0$), then $P$ admits a model of cardinality $(2, 1, 1)$ (up to permutation of sources). In particular, this holds whenever $z \ge 6$ (since for $z = 6$ with all marginals strictly positive, the two support points must be antipodal, forcing $P_\alpha = P$ for all $\alpha$ and hence $P(b,c) = P(b)P(c)$, a contradiction).
2. If all single-party marginals are strictly positive ($0 < P(a=1), P(b=1), P(c=1) < 1$), then $P$ admits a finite model with cardinalities (up to permutation of sources) bounded by:
   - $z = 1$: $(5, 5, 5)$;
   - $z = 2$: $(4, 4, 4)$ if the two zeros have Hamming distance $d_H = 1$; $(5, 4, 4)$ if $d_H = 2$; $(5, 5, 5)$ if $d_H = 3$;
   - $z = 3$: $(4, 4, 4)$ in general, and $(3, 3, 3)$ if all three zeros share the same value of one party's output;
   - $z = 4$: $(3, 3, 3)$;
   - $z = 5$: $(2, 2, 2)$.

In particular, every binary-output triangle-local distribution with $z \ge 1$ admits a $(5, 5, 5)$ model.

*Proof.*
**(1)** If $P(a = a_0) = 0$, then $P(a,b,c) = \delta_{a, 1-a_0} P(b,c)$, which is realized by taking $|\Omega_\alpha| = 2$ with $P_\alpha = P_b$, $|\Omega_\beta| = |\Omega_\gamma| = 1$, $A$ deterministically outputting $1-a_0$, $B$ outputting $\alpha$, and $C$ sampling $c \sim P(c|b=\alpha)$. For $z = 7$, at least two marginals vanish. For $z = 6$, the two support points must differ in all three coordinates if no marginal vanishes (say $(0,0,0)$ and $(1,1,1)$ with probabilities $p, 1-p \in (0,1)$); then $\operatorname{affdim}(V_A) = 0$ below forces $P_\alpha = P$ for every $\alpha$, hence $P(b,c) = P_\alpha(b,c) = P_\alpha(b) P_\alpha(c) = P(b)P(c)$, contradicting $P(0,1) = 0 < p(1-p) = P(b=0)P(c=1)$.

**(2)** Start with a finite local model of $P$ with strictly positive source probabilities. Since $P(t) = 0$ for all $t \in Z$ and all summands are nonnegative, every $\alpha \in \Omega_\alpha$ satisfies $P_\alpha(t) = 0$ for all $t \in Z$, as well as $P_\alpha(a=1) = P(a=1) \in (0,1)$ and $\sum P_\alpha = 1$. Let
$$
V_A := \{Q \in \mathbb{R}^8 : \textstyle\sum_{t} Q(t) = 1,\; Q(a=1) = P(a=1),\; Q(t) = 0 \;\forall t \in Z\}.
$$
Partitioning $Q$ into $Q_0 = Q(0,\cdot,\cdot)$ and $Q_1 = Q(1,\cdot,\cdot)$, let $z_0 = |\{t\in Z : t_a = 0\}|$ and $z_1 = |\{t\in Z : t_a = 1\}|$. Since $P(a=0), P(a=1) > 0$, we have $z_0, z_1 \le 3$, so the affine subspaces $\{Q_0 : \sum Q_0 = P(a=0),\, Q_0|_Z = 0\}$ and $\{Q_1 : \sum Q_1 = P(a=1),\, Q_1|_Z = 0\}$ have dimensions $3 - z_0$ and $3 - z_1$, respectively. Hence
$$
\operatorname{affdim}(V_A) = (3 - z_0) + (3 - z_1) = 6 - z.
$$
By ordinary Carathéodory's theorem in $V_A$, every source can be reduced to cardinality $\le 7 - z$ without changing the other two sources (and leaving $P$ unchanged, hence preserving $Z$ and all marginals). This immediately yields $(5,5,5)$ for $z=2$, $(4,4,4)$ for $z=3$, $(3,3,3)$ for $z=4$, and $(2,2,2)$ for $z=5$.

To sharpen $z = 1$ (and $z = 2$ with $d_H \le 2$, and $z = 3$ sharing a coordinate), define the compact subset
$$
U_\alpha^Z := \{\Phi_A(y, z) : y \in [0,1]^{\Omega_\gamma},\; z \in [0,1]^{\Omega_\beta},\; \Phi_A(y,z)(t) = 0 \;\forall t \in Z\} \subset V_A.
$$
Note that $P \in \operatorname{conv}(U_\alpha^Z)$, and every point in $U_\alpha^Z$ is realized by a valid $(y,z)$ for source $\alpha$ holding $(P_\beta, P_\gamma, P_A)$ fixed.

- **Case $z = 1$, $Z = \{(a_0, b_0, c_0)\}$.** For any $(y, z)$ with $\Phi_A(y,z) \in U_\alpha^Z$ and any $\nu \in [0, 1]$, define $y_\nu := (1-\nu)y + \nu(1-b_0)\mathbf{1} \in [0,1]^{\Omega_\gamma}$ and $z_\nu := (1-\nu)z + \nu(1-c_0)\mathbf{1} \in [0,1]^{\Omega_\beta}$. Then
  $$
  \Phi_A(y_\nu, z_\nu)(a_0, b_0, c_0) = (1-\nu)^2 \Phi_A(y, z)(a_0, b_0, c_0) = 0
  $$
  for all $\nu \in [0,1]$, while at $\nu = 1$, $\Phi_A(y_1, z_1)(a,b,c) = P(a)\delta_{b,1-b_0}\delta_{c,1-c_0}$, independent of $(y,z)$. Thus $U_\alpha^Z$ is compact and path-connected in $V_A$ ($\operatorname{affdim} = 5$). By the Preliminary Lemma (Fenchel), $|\Omega_\alpha|$ reduces to $\le 5$. Repeating sequentially for $\beta$ and $\gamma$ yields $(5, 5, 5)$.

- **Case $z = 2$, $d_H = 1$.** Say $Z = \{(0, b_0, c_0), (1, b_0, c_0)\}$. For source $\alpha$, the same simultaneous path $y_\nu = (1-\nu)y + \nu(1-b_0)\mathbf{1}$, $z_\nu = (1-\nu)z + \nu(1-c_0)\mathbf{1}$ gives $\Phi_A(y_\nu, z_\nu)(a, b_0, c_0) = (1-\nu)^2 \Phi_A(y,z)(a, b_0, c_0) = 0$ for both $a \in \{0,1\}$, ending at $P(a)\delta_{b,1-b_0}\delta_{c,1-c_0}$; Fenchel on $\operatorname{affdim}(V_A) = 4$ gives $|\Omega_\alpha| \le 4$. For source $\beta$ (controlling $a, c$), use a **two-step path**: first interpolate $P_C'(c|\alpha,\beta)$ toward $\delta_{c, 1-c_0}$ while holding $P_A$ fixed (multiplying both $P_\beta(0, b_0, c_0)$ and $P_\beta(1, b_0, c_0)$ by $(1-\nu)$, so both stay $0$, arriving at $\delta_{c, 1-c_0} P_\beta(a, b)$); second, with $c = 1-c_0$ fixed deterministically (so both entries in $Z$ remain $0$ identically), interpolate $P_A'(a|\beta,\gamma)$ toward $\delta_{a,0}$, arriving at $\delta_{a,0} P(b) \delta_{c,1-c_0}$, independent of $\beta$. Hence $U_\beta^Z$ is path-connected in $V_B$ ($\operatorname{affdim} = 4$), giving $|\Omega_\beta| \le 4$; symmetrically $|\Omega_\gamma| \le 4$. Thus $(4,4,4)$.

- **Case $z = 2$, $d_H = 2$.** Say both zeros share $a = a_0$. For sources $\beta$ and $\gamma$, the same two-step path (first force $a \to 1-a_0$ holding the other connected output fixed, multiplying every $P(a_0,b,c)$ by $(1-\nu)$, hence keeping all zeros in $Z$ identically $0$; then force the other connected output to $0$) contracts $U_\beta^Z$ to $\delta_{a,1-a_0} P(b)\delta_{c,0}$ and $U_\gamma^Z$ to $\delta_{a,1-a_0}\delta_{b,0} P(c)$. Since $\operatorname{affdim}(V_B) = \operatorname{affdim}(V_C) = 4$, Fenchel gives $|\Omega_\beta|, |\Omega_\gamma| \le 4$, and Carathéodory gives $|\Omega_\alpha| \le 5$, yielding $(5, 4, 4)$.

- **Case $z = 3$ sharing one party's value.** Say $Z = \{(a_0, b_i, c_i)\}_{i=1}^3$, with unique remaining outcome $(a_0, b^*, c^*)$ for $a = a_0$. Then $\operatorname{affdim}(V_A) = \operatorname{affdim}(V_B) = \operatorname{affdim}(V_C) = 3$. For $\beta$ and $\gamma$, the two-step path (first force $a \to 1-a_0$) gives path-connectedness, hence $|\Omega_\beta|, |\Omega_\gamma| \le 3$. For $\alpha$, since $\Phi_A(y,z)(a_0, b^*, c^*) = P(a_0) = \sum_{\beta,\gamma} P_\beta(\beta)P_\gamma(\gamma) P_A(a_0|\beta,\gamma)$ and $P_\beta, P_\gamma > 0$, every pair $(\beta,\gamma)$ with $P_A(a_0|\beta,\gamma) > 0$ must satisfy $y_\gamma = b^*$ and $z_\beta = c^*$. Thus, along the simultaneous path $y_\nu = (1-\nu)y + \nu b^*\mathbf{1}$, $z_\nu = (1-\nu)z + \nu c^*\mathbf{1}$, we have $y_{\nu,\gamma} = b^*$ and $z_{\nu,\beta} = c^*$ identically for all $\nu \in [0,1]$ whenever $P_A(a_0|\beta,\gamma) > 0$, so every $(a_0, b_i, c_i) \in Z$ remains identically $0$ while $\Phi_A(y_1, z_1) = P(a)\delta_{b,b^*}\delta_{c,c^*}$ is independent of $(y,z)$. Hence $|\Omega_\alpha| \le 3$, yielding $(3,3,3)$. $\blacksquare$

---

### Theorem 2 (Binary-Source Reduction and One-Side Collapse)
1. **(Binary-source reduction.)** Let $P(a,b,c)$ be a binary-output triangle-local distribution admitting a model with $|\Omega_\beta| = 2$ (and arbitrary measurable spaces $\Omega_\alpha, \Omega_\gamma$). Then $P$ admits a model of cardinality $(4, 2, 4)$. If additionally $|\Omega_\gamma| = 2$, then $P$ admits a $(4, 2, 2)$ model.
2. **(One-side collapse.)** In any finite model, if two source values $\alpha_1, \alpha_2 \in \Omega_\alpha$ satisfy either $P_B(1|\gamma,\alpha_1) = P_B(1|\gamma,\alpha_2)$ for all $\gamma \in \Omega_\gamma$, or $P_C(1|\alpha_1,\beta) = P_C(1|\alpha_2,\beta)$ for all $\beta \in \Omega_\beta$, then replacing $\alpha_1, \alpha_2$ by a single value $\alpha^*$ with weight $P_\alpha(\alpha_1) + P_\alpha(\alpha_2)$ and probability-weighted average response on the other party leaves $P(a,b,c)$ identically unchanged. (Analogously for $\beta$ and $\gamma$.)

*Proof.*
**(1)** Write $\Omega_\beta = \{0, 1\}$. For each $\alpha \in \Omega_\alpha$, Charlie's response is the pair $(z_0(\alpha), z_1(\alpha)) = (P_C(1|\alpha,0), P_C(1|\alpha,1)) \in [0,1]^2$. For each $v = (v_0, v_1) \in \{0,1\}^2$, define the measurable weight
$$
\lambda_v(\alpha) := \big(v_0 z_0(\alpha) + (1-v_0)(1-z_0(\alpha))\big)\big(v_1 z_1(\alpha) + (1-v_1)(1-z_1(\alpha))\big) \ge 0,
$$
so $\sum_{v\in\{0,1\}^2} \lambda_v(\alpha) = 1$, and for each $\beta \in \{0,1\}$ and $c \in \{0,1\}$, $\sum_v \lambda_v(\alpha) P_C^{(v)}(c|\beta) = P_C(c|\alpha,\beta)$, where $P_C^{(v)}(c|\beta) := c v_\beta + (1-c)(1-v_\beta)$. Set $P'_\alpha(v) := \int_{\Omega_\alpha} \lambda_v(\alpha)\,d\rho_\alpha(\alpha)$, and for each $v$ with $P'_\alpha(v) > 0$, define
$$
P'_B(1|\gamma, v) := \frac{1}{P'_\alpha(v)} \int_{\Omega_\alpha} \lambda_v(\alpha) P_B(1|\gamma, \alpha)\, d\rho_\alpha(\alpha) \in [0, 1]
$$
(defined everywhere in $[0,1]$ by modifying on a $\rho_\gamma$-null set if needed; measurable by Fubini–Tonelli). Since $P_B(b|\gamma,\alpha)$ is affine in $P_B(1|\gamma,\alpha)$,
$$
\sum_{v} P'_\alpha(v) P'_B(b|\gamma, v) P_C^{(v)}(c|\beta) = \int_{\Omega_\alpha} P_B(b|\gamma, \alpha)\!\left(\sum_v \lambda_v(\alpha) P_C^{(v)}(c|\beta)\right)\!d\rho_\alpha(\alpha) = \int_{\Omega_\alpha} P_B(b|\gamma, \alpha) P_C(c|\alpha, \beta)\, d\rho_\alpha(\alpha).
$$
Integrating against $P_\beta(\beta)\,d\rho_\gamma(\gamma)\,P_A(a|\beta,\gamma)$ reproduces $P(a,b,c)$ exactly with $|\Omega'_\alpha| \le 4$, keeping $|\Omega_\beta| = 2$ and $\Omega_\gamma$ unchanged. Repeating the same step for $\gamma$ (using $|\Omega_\beta| = 2$ and keeping $|\Omega'_\alpha| \le 4$) yields $(4, 2, 4)$ (and if $|\Omega_\gamma| = 2$ already, the first step alone yields $(4, 2, 2)$).

**(2)** Suppose $P_C(c|\alpha_1, \beta) = P_C(c|\alpha_2, \beta) =: P_C(c|\alpha^*, \beta)$ for all $\beta, c$. Let $w = P_\alpha(\alpha_1) + P_\alpha(\alpha_2) > 0$ and define $P_B(b|\gamma, \alpha^*) := [P_\alpha(\alpha_1) P_B(b|\gamma, \alpha_1) + P_\alpha(\alpha_2) P_B(b|\gamma, \alpha_2)]/w$. Then for every $\beta, \gamma, b, c$,
$$
\sum_{i=1}^2 P_\alpha(\alpha_i) P_B(b|\gamma, \alpha_i) P_C(c|\alpha_i, \beta) = w\, P_B(b|\gamma, \alpha^*) P_C(c|\alpha^*, \beta),
$$
so $P(a,b,c)$ is unchanged. The case where $P_B$ matches is identical. $\blacksquare$

---

### Theorem 3 (Exact Rational Dichotomy for the Single-Source Step of `Prop:BetterBound`)
Consider fixing $(P_\beta, P_\gamma, P_A)$ and reducing $\alpha$ to represent $P \in \operatorname{conv}(U_\alpha)$, where $U_\alpha = \{\tilde\Phi_A(\tilde y, \tilde z) : \tilde y \in [-1,1]^{\Omega_\gamma},\, \tilde z \in [-1,1]^{\Omega_\beta}\} \subset \mathbb{R}^6$.

- **If $\min(|\Omega_\beta|, |\Omega_\gamma|) = 2$:** Theorem 2 implies $|\Omega_\alpha| \le 4$ always suffices, and this bound is strictly attained at $|\Omega_\beta| = |\Omega_\gamma| = 2$.
- **If $\min(|\Omega_\beta|, |\Omega_\gamma|) = 3$:** The bound $6$ of `Prop:BetterBound` (`arXiv:1709.00707`) **cannot** be lowered to $5$ while holding $(P_\beta, P_\gamma, P_A)$ fixed, even for full-support $P$ and deterministic $A$.

*Exact Proof (certified in `certify_theorems.py` using exclusively `fractions.Fraction`).*
For any $w \in \mathbb{Q}^6$, the functional $f(\tilde y, \tilde z) := w \cdot \tilde\Phi_A(\tilde y, \tilde z)$ is multilinear on the compact hypercube $[-1,1]^{\Omega_\beta} \times [-1,1]^{\Omega_\gamma}$. Every point $(\tilde y, \tilde z)$ in this hypercube is a convex combination of vertices $v \in \{-1, +1\}^{\Omega_\beta + \Omega_\gamma}$ with strictly positive product weights on the vertex set of the minimal face $F$ containing $(\tilde y, \tilde z)$. Hence if $f(v) \ge m$ for all vertices, with equality only on a subset $S$ such that flipping any single coordinate from any $v \in S$ strictly increases $f$ (so no two vertices of $S$ share an edge), then $\dim(F)$ cannot be $\ge 1$ whenever $\operatorname{vert}(F) \subseteq S$; therefore $S$ is the **exact** global minimizer set of $f$ over the entire continuous hypercube $[-1,1]^{\Omega_\beta + \Omega_\gamma}$. Consequently, if $\tilde\Phi_A(S)$ is affinely independent and $P = \frac{1}{|S|}\sum_{v\in S}\Phi_A(v)$, then any convex decomposition of $P$ into points of $U_\alpha$ must have support inside $\tilde\Phi_A(S)$ (since $w \cdot Q \ge m$ on $U_\alpha$ with equality only on $\tilde\Phi_A(S)$) and must therefore use all $|S|$ points (with unique uniform weights $1/|S|$).

1. **Theorem 3(a) — $(3,3)$ witness attaining $6$:** Take
   $$
   P_\beta = \left(\tfrac{7}{25}, \tfrac{7}{50}, \tfrac{29}{50}\right),\quad
   P_\gamma = \left(\tfrac{37}{100}, \tfrac{2}{25}, \tfrac{11}{20}\right),\quad
   \tilde A = \begin{pmatrix} 1 & -1 & 1 \\ -1 & -1 & -1 \\ -1 & 1 & 1 \end{pmatrix},
   $$
   $$
   w = \left(\tfrac{1827446}{10247875},\; -\tfrac{142149}{819830},\; -\tfrac{311}{514},\; -\tfrac{177273}{1639660},\; \tfrac{362953}{1639660},\; 1\right),
   $$
   and the 6 vertex pairs $(\tilde z, \tilde y) \in \{-1,1\}^3 \times \{-1,1\}^3$:
   $$
   S_6 = \big\{
     ((-1,-1,1),(1,-1,-1)),\;
     ((-1,1,-1),(-1,-1,1)),\;
     ((-1,1,1),(1,-1,1)),\;
     ((1,-1,-1),(-1,1,-1)),\;
     ((1,1,-1),(-1,1,1)),\;
     ((1,1,1),(1,1,-1))
   \big\}.
   $$
   Exact rational checking over all $2^6 = 64$ vertices (`certify_theorems.py`) verifies:
   - All 6 vertices in $S_6$ achieve $m = -579/1028 \approx -0.563229571984$.
   - All 58 remaining vertices exceed $m$ by at least $203/32125 \approx 6.319066 \times 10^{-3} > 0$.
   - Every single-coordinate flip from every vertex in $S_6$ increases $f$ by at least $203/32125 > 0$.
   - The 6 points $\tilde\Phi_A(S_6) \subset \mathbb{Q}^6$ are affinely independent (exact nonzero $5\times 5$ determinant in columns `(0,1,2,3,4)`, value $\approx -0.190870$).
   - The barycenter $P$ has correlators $E = (123/500,\, 0,\, 7/150,\, 0,\, 121/1500,\, -7/150,\, -62/125)$ and full-support probabilities (in lexicographic order $000, \dots, 111$):
     $$
     P = \left(\tfrac{623}{6000},\; \tfrac{623}{3000},\; \tfrac{623}{3000},\; \tfrac{623}{6000},\; \tfrac{89}{500},\; \tfrac{21}{2000},\; \tfrac{203}{6000},\; \tfrac{58}{375}\right),
     \qquad \min P = \tfrac{21}{2000} = 0.0105 > 0.
     $$
   - **Contrast (varying $(P_\beta, P_\gamma, P_A)$):** The exact same $P$ is reproduced by the exact rational $(2,2,1)$ model
     $$
     P_\alpha = (\tfrac{1}{2}, \tfrac{1}{2}),\quad P_\beta = (\tfrac{377}{1000}, \tfrac{623}{1000}),\quad P_\gamma = (1),
     $$
     $$
     P_A(1|\beta,0) = (1, 0),\quad P_B(1|0,\alpha) = (0, 1),\quad P_C(1|\alpha,\beta) = \begin{pmatrix} 21/377 & 2/3 \\ 32/39 & 1/3 \end{pmatrix}.
     $$
     (Verified identically in `Fraction` arithmetic.)

2. **Theorem 3(b) — $(2,2)$ witness attaining $4$:** Take
   $$
   P_\beta = \left(\tfrac{2}{5}, \tfrac{3}{5}\right),\quad
   P_\gamma = \left(\tfrac{3}{7}, \tfrac{4}{7}\right),\quad
   \tilde A = \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix},\quad
   w = \left(0,\, 0,\, \tfrac{1}{3},\, 0,\, 0,\, 1\right),
   $$
   and $S_4 = \{((1,-1),(1,-1)),\, ((-1,-1),(1,1)),\, ((1,1),(-1,-1)),\, ((-1,1),(-1,1))\}$.
   Exact checking over all 16 vertices verifies:
   - All 4 vertices in $S_4$ achieve $m = -68/105 \approx -0.647619047619$.
   - All 12 remaining vertices exceed $m$ by at least $16/105 \approx 0.152381 > 0$.
   - Every single-coordinate flip from every vertex in $S_4$ increases $f$ by at least $16/105 > 0$.
   - Exact affine rank $3$ (nonzero $3\times 3$ minor in columns `(0,1,2)`, value $\approx 1.410612$).
   - Barycenter $E = (11/35, 0, 0, 0, -17/35, 0, -17/35)$, $P = (3/70, 2/7, 2/7, 3/70, 3/35, 3/35, 3/35, 3/35)$, $\min P = 3/70 > 0$. $\blacksquare$

---

## Numerical Investigation (Exploratory Evidence Only)

We implemented a single-core C Spectral Projected Gradient fitter (`fast_fit.c`, gradient checked against central finite differences to $4.35\times 10^{-12}$) minimizing the probability-space squared Euclidean error $\sum_{a,b,c} (p - p^*)^2 = \frac{1}{8}\|E - E^*\|_2^2$, followed by `scipy` `L-BFGS-B` polishing, greedy drop/merge simplification, and exact one-side collapse (Theorem 2(2)).

### 1. Non-symmetric Boundary Scans and Minimax Hunts
- **1,221-target diverse scan** (`sup2..6` uniform and random support mixtures, asymmetric $W$ / $GHZ$ perturbations, `W2` pushes, Dirichlet(0.25/0.5), biased vertex mixtures, near-face targets; 505 matched by `(3,3,3)` within $10^{-5}$, 716 nonlocal):
  - Reduced minimal-cardinality histogram (sorted): `{(3,3,3): 242, (3,2,2): 221, (3,3,2): 130, (2,2,2): 104, (2,2,1): 12, (4,3,3): 7}`.
- **300-target zoomed scan** around the `(4,3,3)` hits (`aW_17`, `dir_217`, asymmetric $W$ + noise, asymmetric $W + D_+ + D_-$; 92 local, 208 nonlocal):
  - One-side-collapsed minimal-cardinality histogram: `{(3,2,2): 118, (2,2,2): 35, (3,3,2): 29, (3,3,3): 19, (4,3,3): 4, (2,2,1): 3}`.
- **4 adversarial minimax hunts** pushing $P \in \mathcal{L}_{c_{\text{big}}}$ away from $\mathcal{L}_{c_{\text{small}}}$ for `(4,3,3) vs (3,3,3)`, `(4,4,4) vs (3,3,3)`, `(5,5,5) vs (4,4,4)`, and `(6,6,6) vs (5,5,5)` (30–40 trials each): every best candidate collapsed under polish + one-side collapse to `(2,2,2)` or `(3,2,3)` with distance $\le 10^{-8}$.
- **Strongest non-symmetric `(4,3,3)` / `(3,4,3)` boundary candidates** (reproduced by `reproduce_numerics.py`; note these are *numerical* gaps against 24,000 restarts of `(3,3,3)`, **not** proofs of global infeasibility of `(3,3,3)`):
  - `aW17_b3` ($E^* = [-0.29470987, 0.46848551, 0.75910298, -0.69675576, 0.2978972, -0.43827909, -0.86983417]$): `(4,3,3)` achieves $d = 0.008425158$ ($\min P_{\text{model}} = 0.01005$, min one-side spin diff $1.997$), vs. best `(3,3,3)` over 24,000 restarts $d = 0.008735847$ (gap $+3.107\times 10^{-4}$); dropping any single value of $\alpha$ increases $d$ by at least $+3.107\times 10^{-4}$.
  - `aWDD_53` ($E^* = [0.33406002, -0.04318954, 0.64703982, -0.58601054, -0.28782246, 0.08048388, -0.84733365]$): `(3,4,3)` achieves $d = 0.030069850$ ($\min P_{\text{model}} = 0.01390$, min one-side spin diff $1.007$), vs. best `(3,3,3)` over 24,000 restarts $d = 0.030905281$ (gap $+8.354\times 10^{-4}$); dropping any single value of $\beta$ increases $d$ by at least $+8.354\times 10^{-4}$.
  - Both share the same structural motif generalizing `W2`: two opposite deterministic pairs `((0,0,0),(1,1,1))` and `((1,1,1),(0,0,0))`, plus two distinct strategies splitting the corner `((0,1,0),(0,1,0))` along the two connected parties.

*Important caveat on optimization basins:* We observed that even on the symmetric `GHZ` distribution $(0,0,0,1,1,1,0)$, random restarts of `(3,3,3)` with `fast_fit.c` missed the known optimal `Eq. (GHZ)` basin ($d = 0.3889498$) in 10,000 trials (landing at $d = 0.3947833$), whereas `(4,4,4)` and `(5,5,5)` found it cleanly and reduced to `(3,3,3)`. Thus a gap against random `(3,3,3)` restarts alone never certifies global infeasibility of `(3,3,3)`.

### 2. Re-examining the `W2` $(4,2,2)$ Surface of `arXiv:2503.16654`
On a 420-point grid covering the valid $(x,y)$ domain of `arXiv:2503.16654` Eq. (W2), we tested `(3,3,2)` fits:
- At $(x, y) = (0.5497562303851395, 0.90)$ (the point with largest naive `(3,2,2)` distance $2.162\times 10^{-3}$), `(3,3,2)` achieves Euclidean probability distance $8.233\times 10^{-8}$ (using $A = \bigl[\begin{smallmatrix}0&1\\1&0\\1&1\end{smallmatrix}\bigr]$, $C = \bigl[\begin{smallmatrix}0&1&0\\1&0&1\\0&1&1\end{smallmatrix}\bigr]$, $B \approx \bigl[\begin{smallmatrix}0.900&0.900&0\\1&0&0.906\end{smallmatrix}\bigr]$, $s \approx [0.441, 0.559]$).
- Nearest-neighbor continuation from this seed across all 420 sampled `W2` points reached $d \le 10^{-6}$ on 405/420 points; the remaining 15 points had distances up to $5.865 \times 10^{-4}$ (maximum at $(x, y) = (0.562923, 0.95)$; unresolved). This `(3,3,2)` template alone matches $x = 0.85$ at $y \in \{0.50, 0.80, 0.90, 0.95\}$ to $\le 2.6\times 10^{-8}$, but fails for small $x$ near $y = 0$, where another `(3,3,2)` branch succeeded in continuation.
- Thus we do **not** claim all of `W2` lies in $\mathcal{L}_{3,3,2}$; rather, we demonstrate numerically that substantial parts of `W2` (including $(0.5498, 0.90)$) admit `(3,3,2)` models to $\sim 10^{-8}$.

---

## What Remains Open
The central question of `PC-015091` remains **open**:
- Does every **full-support**, non-symmetric binary-output triangle-local distribution admit a $(5, 5, 5)$ model (or even $(4,4,4)$ or $(3,3,3)$), or does some full-support distribution strictly require $k = 6$ on at least one (or all three) sources?
- By Theorems 1–3, settling `6` vs. `<= 5` must confront **full-support** distributions with all three sources having cardinality $\ge 3$, and any proof lowering `6 -> 5` must vary **more than one source/response simultaneously** (or exploit global boundary optimality conditions across all three sources).
- Analytically settling whether `aW17_b3` / `aWDD_53` lie strictly outside $\mathcal{L}_{3,3,3}$ (proving $k \ge 4$) and whether the entire `W2` surface lies in $\mathcal{L}_{3,3,2}$ also remain open.

---

## Reproduction Commands
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015091/certify_theorems.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015091/reproduce_numerics.py
```

## References (Opened Directly)
- D. Rosset, N. Gisin, and E. Wolfe, *Universal bound on the cardinality of local hidden variables in networks*, Quantum Inf. Comput. 18, 0910–0926 (2018), `arXiv:1709.00707` (Prop. 1–3 / `Prop:BetterBound`, Appendix A–B).
- J. M. da Silva, A. Pozas-Kerstjens, and F. Parisio, *Local models and Bell inequalities for the minimal triangle network*, Phys. Rev. A 112, L030403 (2025), `arXiv:2503.16654` (Eqs. (1)–(3), Appendix B `W1`–`W5`, `GHZ`).

# PC-009988 — Approximate Classical Sampling Hardness of Constant-Temperature Bounded-Degree Quantum Gibbs States

**Verdict recommendation: `partial`**  
*(Do **not** write `result.json` until independent verification finishes.)*

## Executive Summary

Problem **PC-009988** asks whether there exist constants $k \ge 2$, $\Delta \ge 2$, and $\beta > 0$ (independent of $n$), a polynomial-time uniform Hamiltonian family $H = \sum_a h_a$ on $n$ qubits with $\|h_a\| \le 1$, locality $\le k$, and max degree $\le \Delta$, and a polynomial $q(n)$, such that no polynomial-time randomized classical algorithm can sample within total-variation (TV) distance $1/q(n)$ of the single-qubit-basis measurement distribution $D_{\beta, H}$ of $\rho_\beta = e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$, unless $\mathrm{PH}$ collapses (or under standard average-case $\#\mathrm{P}$-hardness conjectures). The problem is posed in Nelson–Rajakumar–Yin–Zhang–Gullans (**NRYZG26**, `arXiv:2610.00548v2`, Sec. 1.3 & Footnote 4), directly following Rajakumar–Watson (**RW26**, `arXiv:2408.01516v4`, *Quantum* 2026), whose 6-local family $\mathcal{F}_2$ achieves $O(1)$ TV hardness under average-case partition-function conjectures but uses repetition-flag degree $\Delta = O(\log n)$, while their 5-local 3D-lattice family $\mathcal{F}_1$ has bounded degree $\Delta = O(1)$ but only inverse-exponential TV hardness.

The entry point asks whether the growing-degree repetition flags in RW26's 6-local construction can be replaced by a bounded-degree fault-tolerant gadget preserving fixed-error hardness. We do **not** construct a positive solution for quantum-preparable / parent-Hamiltonian Gibbs states (and we explain below why we do **not** claim `result` via classical antiferromagnetic spin models such as Sly–Sun 2012). Instead, we prove **four self-contained, rigorous theorems** (all verified numerically in [`verify_pc009988.py`](verify_pc009988.py)) that sharply pinpoint why every natural flag-encoder, code-supported IQP, transversal-`CCZ`, and bounded-degree Gibbs-state-preparation route hits a structural barrier:

1. **Theorem N1 (General Classical-Input Bounded-Degree Flag-Encoder No-Go):** For **any** diagonal-in-$Z$ Hamiltonian $H_0 = \sum_a h_a$ ($\|h_a\| \le 1$, locality $\le k_0$, max degree $\le \Delta_0$ — covering arbitrary classical CNOT or Toffoli encoding circuits $B$) and **any** unitary $U = U_L \otimes I_F$ leaving flag qubits $F$ untouched, every (even randomized, unbounded) estimator $A^*(x_F, x_{L \setminus \{i\}})$ of any data input bit $x_i$ suffers Bayes error $\ge (1 + e^{2\beta \Delta_0})^{-1}$. When $H_0 = B H_{\mathrm{NI}} B^\dagger$ for any $B|s\rangle = |Ms\rangle$ ($M \in \mathrm{GL}_N(\mathbb{F}_2)$), this tightens to $\ge (1 + e^{\beta c_i})^{-1} = q^{c_i}/(q^{c_i} + (1-q)^{c_i})$ where $c_i = \operatorname{wt}(\operatorname{col}_i(M^{-1})) = \deg_{H_0}(i)$ and $q = e^{-\beta}/(1+e^{-\beta})$, forcing $\Delta_0 \ge \beta^{-1} \ln((1-\varepsilon)/\varepsilon) = \Omega(\beta^{-1} \log n)$ for $\varepsilon = O(1/n)$ (matching RW26 Theorem 9 / Lemma 19 up to a $\beta$-dependent constant approaching $2$ as $\beta \to \infty$). Moreover, for any IQP circuit $U_L = H^{\otimes |L|} D H^{\otimes |L|}$, there exists an independent set $I \subseteq L$ of size $|I| \ge \lceil |L| / (\Delta_0(k_0 - 1) + 1) \rceil$ on which the output satisfies $z_I = \tilde{z}_I \oplus e_I$ with $e_I \sim \mathrm{Bern}(p)^{\otimes |I|}$, $p = (1 + e^{2\beta \Delta_0})^{-1}$, strictly independent of $(\tilde{z}_L, x_F)$.
2. **Theorem N2 (Degree–Distance No-Go for Linear-Code-Supported Bounded-Degree IQP on $|+^N\rangle$):** Let $U = H^{\otimes N} e^{i\phi(x)} H^{\otimes N}$ be an IQP circuit whose phase $\phi(x) = \sum_{S: |S| \le k_D} \theta_S \prod_{j \in S} x_j$ ($\theta_S \in \mathbb{R}$) has neighborhood $N(i)$ of qubits sharing a nonzero degree-$\ge 2$ monomial with $i$ ($|N(i)| \le d(k_D - 1)$), and assume $\operatorname{supp}(P_U) \subseteq C_X$.
   - *(Cor 2a, classical code $C_X$):* If $d(C_X) > d(k_D - 1) + 1$ (or $> d(k_D - 1)$ when $\theta_S \in \pi\mathbb{Z}$ for all $S$), then $\phi(x)$ is affine-linear mod $2\pi$ and $U|0^N\rangle$ is a product state (trivially samplable in $O(N)$ time). The $+1$ is sharp for general real $\theta_S$ ($N=2$, $C_X=\{00,11\}$, $\phi = \frac{\pi}{2}(x_1+x_2) + \pi x_1 x_2$ yields a Bell state).
   - *(Cor 2b, CSS code $(C_X, C_Z)$, hypergraph phases $\theta_S \in \pi\mathbb{Z}$):* If $\min_{w \in C_X \setminus C_Z^\perp} \operatorname{wt}(w) > d(k_D - 1)$, then on every coset $x_0 + C_Z$, $e^{i\phi(x_0 \oplus u)} = e^{i\phi(x_0)} (-1)^{c_{x_0}\cdot u}$ for some $c_{x_0} \in \mathbb{F}_2^N$ — all entangling/non-Clifford structure on $C_Z$ vanishes.
   - *(Cor 2c, $k_D = 2$, $\theta_S \in \{0, \pi\}$, `CZ`+`Z` IQP):* Under the same CSS hypothesis, the adjacency matrix factors as $Q = H_Z^T M H_Z \pmod 2$ ($M = G^T Q G$ symmetric), so $c_{x_0} = c_0$ is constant and $\operatorname{supp}(P_U) \subseteq c_0 + \operatorname{im}(H_Z^T)$ (and $U|0^N\rangle$ is a stabilizer state, classically samplable by Gottesman–Knill). Furthermore, for *any* distribution over $z = c_0 \oplus H_Z^T y$ with row weight $\le w$ (including non-Clifford syndrome phases $\phi_{\mathrm{syn}}(H_Z x)$), independent $\mathrm{Bern}(q)$ output noise satisfies the pointwise likelihood-ratio bound $P(\tilde{z}\mid y\oplus e_f, y_{-f})/P(\tilde{z}\mid y, y_{-f}) \in [(q/(1-q))^w, ((1-q)/q)^w]$, forcing minimax (and balanced-prior Bayes) error $\ge (1 + ((1-q)/q)^w)^{-1} = \Omega(1)$.
3. **Theorem 3 (Exact 0-TV-Error Transversal-`CCZ` Noise Absorption and Logical-Splitting Obstruction):** For any CSS code $C = (C_X, C_Z)$ admitting transversal `CCZ` and any 3-uniform hypergraph circuit $U_{\mathrm{CCZ}}$ on $n$ code blocks $Q_1, \dots, Q_n$, let $|\Psi\rangle = U_{\mathrm{CCZ}} |+_L\rangle^{\otimes n}$ and let $\mathrm{Dec}$ be any $C_X$ decoder.
   - *(Positive half):* For **every** pre-$U_{\mathrm{CCZ}}$ Pauli error $X^x Z^z$, $E_{x,z} = U_{\mathrm{CCZ}} X^x Z^z U_{\mathrm{CCZ}}^\dagger = X^x U_D$ where $U_D$ is diagonal in $Z$ and supported exclusively on $\bigsqcup_{i=1}^n S_i(x,z)$ with $S_i(x,z) = \operatorname{supp}(z_i) \cup \bigcup_{\{i,j,k\} \in E} (\operatorname{supp}(x_j) \cup \operatorname{supp}(x_k))$. Whenever $\mathrm{Dec}$ corrects all $X$-basis errors supported on $S_i(x,z)$ for each $i$ (e.g. $|S_i(x,z)| \le \lfloor (d_Z^{\log} - 1)/2 \rfloor$, where $d_Z^{\log} := \min_{C_X \setminus C_Z^\perp} \operatorname{wt}$), we have $E_{x,z}^\dagger \Pi_{\mathrm{Dec}=m} E_{x,z} |\Psi\rangle = \Pi_{\mathrm{Dec}=m} |\Psi\rangle$, giving **exact TV distance $0$** from the ideal logical distribution (even including simultaneous $X_i X_j$ and $X_i X_j X_k$ overlaps).
   - *(Negative half):* Replacing $|+_L\rangle$ by the maximally mixed logical state $I_L/2$ collapses the output to the exact uniform distribution $2^{-n}$. Yet by Knill–Laflamme, $\langle +_L| O |+_L\rangle = \langle -_L| O |-_L\rangle$ for every operator $O$ on $Q_i$ of weight $< d_X^{\log} := \min_{C_Z \setminus C_X^\perp} \operatorname{wt}$ (and $\langle +_L| O |-_L\rangle = 0$ for weight $< d_Z^{\log}$), so every $k$-local Hamiltonian $H_i$ on $Q_i$ satisfies $\langle +_L| H_i^r |+_L\rangle = \langle -_L| H_i^r |-_L\rangle$ for all $rk < d_X^{\log}$. Thus no $O(1)$-local Hamiltonian on $Q_i$ splits $|+_L\rangle$ from $|-_L\rangle$ below order $d_X^{\log}/k$.
4. **Theorem N4 (Universal Single-Qubit and $t$-Qubit Thermal Min-Entropy Bound):** For **every** Hamiltonian $H = \sum_a h_a$ on $N$ qubits (commuting or non-commuting) with $\|h_a\| \le 1$ and max degree $\Delta$, every $\beta > 0$, every qubit $i$, and every rank-1 single-qubit projector $P_i$, $\operatorname{Tr}(P_i \rho_\beta) \ge \frac{1}{2} e^{-2\beta \Delta}$. More generally, for any subset $S$ of size $t$ and any rank-1 projector $P_S$ on $S$, $\operatorname{Tr}(P_S \rho_\beta) \ge 2^{-t} e^{-2\beta t \Delta}$; in particular, no $t$-qubit stabilizer or parity check can hold on a constant-degree, constant-temperature Gibbs state with error below $2^{-t} e^{-2\beta t \Delta} = \Omega(1)$.

### Transparent Remark on Literal vs. Intended Wording (Sly–Sun 2012)

We explicitly opened and checked Sly & Sun (2012), `arXiv:1203.2602v1` (already cited in RW26 as `[27]`). Theorems 1 and 2 of `1203.2602v1` prove that for $d \ge 3$ and antiferromagnetic Ising parameters $\beta < \beta_{c,\mathrm{af}}(B, d) < 0$ (or hard-core fugacity $\lambda > \lambda_c(d)$), there is no FPRAS for the *partition function* on $d$-regular graphs unless $\mathrm{NP} = \mathrm{RP}$ (the abstract also mentions approximate sampling). In our convention $H = \sum_{(i,j)\in E} Z_i Z_j$ with $\|h_a\| = 1$, $k = 2$, $\Delta = d$, and positive inverse temperature $\beta > |\beta_{c,\mathrm{af}}(0,d)|$ matches Eq. (1.2) of `1203.2602v1`. However, we **do not** claim `result` via Sly–Sun (2012) for three reasons:
1. The hardness in `1203.2602v1` is for an *arbitrary input-indexed* $d$-regular graph $H^G$ built from a 3-regular MAX-CUT instance $G$, rather than a single size-indexed uniform Hamiltonian family $\{H_n\}_{n \ge 1}$ as stated in PC-009988.
2. The formal statements of Theorems 1 and 2 in `1203.2602v1` prove partition-function inapproximability (`no fpras`), not directly $1/\mathrm{poly}(n)$-TV sampling hardness (the standard JVV counting-to-sampling reduction requires pinning/edge-deletion gadgets).
3. Most importantly, as confirmed by RW26 (Sec. 1 & Sec. 3.4) and NRYZG26 (Sec. 1.3 & Footnote 4), the intended PC-009988 question concerns *quantumly* generated Gibbs states (such as constant-depth parent Hamiltonians $H = \sum_i U |0\rangle\langle 0|_i U^\dagger$ that are efficiently preparable on a quantum computer) exhibiting constant-temperature bounded-degree approximate-sampling quantum advantage.

Hence we honestly recommend **`partial`**.

---

## 1. Exact Context in RW26 and NRYZG26

From `arXiv:2408.01516v4` (**RW26**, opened directly):
- **Lemma 3 / Lemma 16 (Parent Hamiltonian Gibbs State):** For any circuit $C$ on $N$ qubits and $H_{\mathrm{NI}} = \sum_{j=1}^N \frac{1 - Z_j}{2}$, the parent Hamiltonian $H_C = C H_{\mathrm{NI}} C^\dagger$ satisfies
  $$\frac{e^{-\beta H_C}}{\operatorname{Tr}(e^{-\beta H_C})} = C\bigl(\mathcal{D}_q^{\otimes N}(|0\rangle\langle 0|^{\otimes N})\bigr) C^\dagger, \qquad q = \frac{e^{-\beta}}{1 + e^{-\beta}},$$
  where $\mathcal{D}_q(\rho) = (1-q)\rho + q X\rho X$. Notice $Z = (1+e^{-\beta})^N$ is non-interacting.
- **Lemma 4 (Efficient Quantum Gibbs Preparation, citing Bergamaschi–Chen–Liu FOCS 2024):** For a depth-$d$, gate-locality-$\ell$ circuit $C$, $\rho(H_C, \beta)$ is preparable in time $O(2^{4\ell} 2^d e^\beta N \operatorname{poly}(\log(N/\epsilon), \ell, \beta))$.
- **Lemma 5 & Theorem 6 (Family $\mathcal{F}_1$):** On a 3D cubic lattice, a depth-4 IQP circuit (one layer of $e^{iZ\pi/8}$, four layers of nearest-neighbor $e^{iZZ\pi/4}$, from Fujii–Tamate 2016) gives a 5-local Hamiltonian $H_C$ whose Gibbs state at $q < 0.134$ ($\beta \gtrsim 1.87$) cannot be classically sampled within $\ell_1$ error $(1-q)^n 2^{-6n-4}/5$ unless $\mathrm{PH}$ collapses to the third level. *(Minor internal discrepancy in RW26: Theorem 1 writes "at most 4 Hamiltonian terms", while Sec. 3.1 writes "degree 5".)*
- **Lemma 7, Lemma 8 / Lemma 19, & Theorem 9 (Family $\mathcal{F}_2$):** Take a constant-depth ($d=4$) 2D-lattice IQP circuit $C$ on $n$ qubits (Hangleiter et al. 2018, hard to $\ell_1$ error $\delta = 1/192$ under average-case partition-function hardness and non-collapse of $\mathrm{PH}$). Replace each logical qubit $i$ by $r$ physical qubits $i_1, \dots, i_r$, apply the star CNOT network $B = \prod_{i=1}^n \prod_{j=2}^r \mathrm{CNOT}_{i_1, i_j}$, then apply $C$ on $\{1_1, \dots, n_1\}$, defining $C^* = C_1 B$. Then $B H_{\mathrm{NI}} B^\dagger = \sum_i \frac{1-Z_{i_1}}{2} + \sum_{i, j\ge 2} \frac{1-Z_{i_1} Z_{i_j}}{2}$, so $H_{C^*}$ has locality $k \le d + 2 = 6$, degree $\Delta \le r(d+1) = 5r$, and postprocessing decoder $A^*$ achieving $A^*(P_{C^*, q}) = P_{C, p_{\mathrm{fail}}}$ with $p_{\mathrm{fail}} \le (4q(1-q))^{r/2}$. To achieve $p_{\mathrm{fail}} = O(1/n)$ (and total error $< 1/192$), Theorem 9 sets $r = O(\log n)$, yielding **growing degree $\Delta = O(\log n)$**. *(Minor internal discrepancy in RW26: prose on p. 7 writes "$r = O(1)$", whereas Theorem 9's proof on p. 8 requires $r = O(\log n)$.)*
- **Lemma 18 & Appendix C remark:** RW26 prove that the Bremner–Montanaro–Shepherd (2017), Bergamaschi–Chen–Liu (2024), and star-CNOT encodings are all equivalent up to classical CNOT postprocessing, remarking that further improvements likely require moving beyond the repetition code.
- **Sec. 6 Item 5:** RW26 explicitly note that it remains open whether $\mathcal{F}_1$'s noisy 3D IQP output distributions anticoncentrate (which would yield $1/\mathrm{poly}(n)$ TV hardness at constant degree).

From `arXiv:2610.00548v2` (**NRYZG26**, Sec. 1.3 & Footnote 4, opened directly):
- NRYZG26 highlight three obstructions to constant-depth noisy cluster-state approximate-sampling hardness: (1) existing hard cluster states become easy under noise, (2) known non-adaptive fault-tolerance protocols for cluster states cannot handle magic gates/states, and (3) standard worst-to-average reductions fail in constant depth. They then explicitly state that *"an even easier problem is open — Hamiltonians with constant locality and degree, whose constant-temperature thermal states are hard-to-approximately-sample"* (with Footnote 4 noting that a noise-robust constant-depth quantum circuit $U$ would solve it via $H = \sum_i U |0\rangle\langle 0|_i U^\dagger$).

---

## 2. Theorem N1 — General Classical-Input Bounded-Degree Flag-Encoder No-Go

**Theorem N1.** Let $N = |L| + |F|$ with disjoint data qubits $L$ and flag qubits $F = [N] \setminus L$. Let $H_0 = \sum_{a=1}^M h_a$ be any Hamiltonian diagonal in the computational $Z$ basis, with $\|h_a\| \le 1$, each term acting nontrivially on at most $k_0$ qubits, and each qubit $i \in [N]$ participating in $d_i \le \Delta_0$ nonzero terms. Let $U = U_L \otimes I_F$ be any unitary acting only on $L$, let $\beta > 0$, and let $\rho_\beta = e^{-\beta H} / \operatorname{Tr}(e^{-\beta H})$ for $H = U H_0 U^\dagger$. Measuring $F$ in the $Z$ basis yields $x_F$, and conditioned on $x_F$, the input to $U_L$ is drawn from the conditional Gibbs distribution $\mu(x_L \mid x_F)$ of $\mu(x) = Z^{-1} e^{-\beta H_0(x)}$. Then:

1. **(Universal Bayes-error lower bound for arbitrary flag decoders.)** For every data qubit $i \in L$ and every (possibly randomized, computationally unbounded) estimator $A^*(x_F, x_{L \setminus \{i\}}) \in \{0, 1\}$ predicting $x_i$ from all flags and all other data bits,
   $$\Pr\bigl[A^*(x_F, x_{L \setminus \{i\}}) \ne x_i\bigr] \;\ge\; \frac{1}{1 + e^{2\beta d_i}} \;\ge\; \frac{1}{1 + e^{2\beta \Delta_0}}.$$
   In particular, any flag-only decoder $A^*(x_F)$ also satisfies this bound.

2. **(Exact column-weight bound for invertible $\mathbb{F}_2$-linear encoders.)** Suppose $H_0 = B H_{\mathrm{NI}} B^\dagger$ where $H_{\mathrm{NI}} = \sum_{j=1}^N \frac{1-Z_j}{2}$ and $B|s\rangle = |Ms\rangle$ for any $M \in \mathrm{GL}_N(\mathbb{F}_2)$ (i.e., any CNOT encoding circuit $B$). Let $c_i := \operatorname{wt}(\operatorname{col}_i(M^{-1})) = d_i$ and $q := e^{-\beta}/(1 + e^{-\beta})$. Then for every $i \in L$ and every estimator $A^*(x_F, x_{L \setminus \{i\}})$,
   $$\Pr\bigl[A^*(x_F, x_{L \setminus \{i\}}) \ne x_i\bigr] \;\ge\; \frac{1}{1 + e^{\beta c_i}} \;=\; \frac{q^{c_i}}{q^{c_i} + (1 - q)^{c_i}},$$
   and this conditional probability is attained exactly when $x_{-i} = 0$. Consequently, achieving $\Pr[A^* \ne x_i] \le \varepsilon$ for all $i \in L$ requires
   $$\Delta_0 \;\ge\; \max_{i \in L} c_i \;\ge\; \frac{1}{\beta} \ln\!\left(\frac{1 - \varepsilon}{\varepsilon}\right).$$
   In particular, $\varepsilon = O(1/n)$ forces $\Delta_0 = \Omega(\beta^{-1} \log n)$.

3. **(Independent-set i.i.d. $\mathrm{Bern}(p)$ output noise for IQP circuits.)** Suppose $U_L = H^{\otimes |L|} D H^{\otimes |L|}$ is any IQP circuit ($D$ diagonal in $Z$) and $\rho_\beta$ is measured in the $Z$ basis to obtain $(z_L, x_F)$, with $\Delta_0, k_0 \ge 1$. Let $p := (1 + e^{2\beta \Delta_0})^{-1} \in (0, 1/2)$. There exists a subset $I \subseteq L$ of size
   $$|I| \;\ge\; \left\lceil \frac{|L|}{\Delta_0(k_0 - 1) + 1} \right\rceil$$
   such that the marginal on $I$ satisfies $z_I = \tilde{z}_I \oplus e_I$, where $e_I \sim \mathrm{Bern}(p)^{\otimes |I|}$ is **strictly independent** of $(\tilde{z}_L, x_F)$ (i.e., $z_I$ is obtained from a valid distribution $(\tilde{z}_L, x_F)$ by passing every bit of $\tilde{z}_I$ through an independent binary symmetric channel $\mathrm{BSC}(p)$).

**Proof.**  
Since $H_0$ is diagonal in the $Z$ basis, $\rho_0 := e^{-\beta H_0}/Z = \sum_{x \in \{0,1\}^N} \mu(x) |x\rangle\langle x|$ with $\mu(x) = Z^{-1} e^{-\beta H_0(x)}$, and $\rho_\beta = \sum_{x_L, x_F} \mu(x_L, x_F) (U_L |x_L\rangle\langle x_L| U_L^\dagger) \otimes |x_F\rangle\langle x_F|$.

*(1)* Fix $i \in L$ and any $x_{-i} \in \{0,1\}^{N-1}$. Write $x^{(b)}$ for the string agreeing with $x_{-i}$ on $[N]\setminus\{i\}$ and having $x_i = b \in \{0,1\}$. Only the $d_i \le \Delta_0$ terms $h_a$ touching qubit $i$ differ between $x^{(0)}$ and $x^{(1)}$. Since $\|h_a\| \le 1$, each term changes by at most $2$, so $|H_0(x^{(0)}) - H_0(x^{(1)})| \le 2 d_i \le 2\Delta_0$. Hence for both $b \in \{0,1\}$,
$$\mu(x_i = b \mid x_{-i}) = \frac{1}{1 + \exp\bigl(\beta(H_0(x^{(b)}) - H_0(x^{(1-b)}))\bigr)} \ge \frac{1}{1 + e^{2\beta d_i}} \ge \frac{1}{1 + e^{2\beta \Delta_0}} = p.$$
For any (possibly randomized) estimator $A^*(x_{-i}) \in \{0,1\}$,
$$\Pr\bigl[A^*(x_{-i}) \ne x_i \mid x_{-i}\bigr] = \mathbb{E}_{a \sim A^*(x_{-i})}\bigl[\mu(x_i = 1 - a \mid x_{-i})\bigr] \ge \min_{b \in \{0,1\}} \mu(x_i = b \mid x_{-i}) \ge \frac{1}{1 + e^{2\beta d_i}}.$$
Averaging over $x_{-i}$ yields (1). Any flag-only estimator $A^*(x_F)$ is a special case.

*(2)* Since $B Z_j B^\dagger |x\rangle = B Z_j |M^{-1} x\rangle = (-1)^{(M^{-1} x)_j} |x\rangle$, we have $H_0(x) = \sum_{j=1}^N h_j(x)$ with $h_j(x) = (M^{-1} x)_j \in \{0, 1\}$. Qubit $i$ appears nontrivially in $h_j$ if and only if $(M^{-1})_{j,i} = 1$, so the number of terms touching $i$ is $c_i = \operatorname{wt}(\operatorname{col}_i(M^{-1})) = d_i$. Each term $h_j$ changes by at most $1$ when $x_i$ flips, so $|H_0(x^{(0)}) - H_0(x^{(1)})| \le c_i$. Repeating the calculation in (1) gives $\mu(x_i = b \mid x_{-i}) \ge (1 + e^{\beta c_i})^{-1}$. Using $q/(1-q) = e^{-\beta}$, we have $q^{c_i}/(q^{c_i} + (1-q)^{c_i}) = (1 + ((1-q)/q)^{c_i})^{-1} = (1 + e^{\beta c_i})^{-1}$. When $x_{-i} = 0$, $H_0(x^{(0)}) = 0$ and $H_0(x^{(1)}) = c_i$, attaining equality. Solving $(1 + e^{\beta c_i})^{-1} \le \varepsilon$ gives $c_i \ge \beta^{-1} \ln((1-\varepsilon)/\varepsilon)$.

*(3)* Consider the interaction graph on $L$ joining distinct $i, j \in L$ whenever some term $h_a$ acts nontrivially on both. Each vertex $i \in L$ participates in at most $\Delta_0$ terms, each containing at most $k_0 - 1$ other vertices, so its degree in this graph is at most $\Delta_0(k_0 - 1)$. A greedy independent set $I \subseteq L$ therefore has size $|I| \ge \lceil |L|/(\Delta_0(k_0 - 1) + 1) \rceil$. Because no term $h_a$ contains two distinct vertices of $I$, we can decompose
$$H_0(x) = H_{\mathrm{rest}}(x_{-I}) + \sum_{i \in I} f_i(x_i, x_{-I}),$$
where $f_i$ sums the terms touching $i$ and does not depend on $x_j$ for any $j \in I \setminus \{i\}$. Thus, conditioned on any $x_{-I}$, the bits $\{x_i\}_{i \in I}$ are **mutually independent** Bernoulli random variables with parameters $q_i(x_{-I}) := \mu(x_i = 1 \mid x_{-I})$. By (1), $q_i(x_{-I}) \in [p, 1-p]$ for all $i \in I$ and all $x_{-I}$. Since $p \in (0, 1/2)$, set $\tilde{q}_i(x_{-I}) := (q_i(x_{-I}) - p)/(1 - 2p) \in [0, 1]$. Then for independent $\tilde{x}_i \sim \mathrm{Bern}(\tilde{q}_i(x_{-I}))$ and $e_i \sim \mathrm{Bern}(p)$, we have $\Pr[\tilde{x}_i \oplus e_i = 1] = \tilde{q}_i(1-p) + (1-\tilde{q}_i)p = q_i$. Taking $e_I \sim \mathrm{Bern}(p)^{\otimes |I|}$ independently across $I$ and independently of $(\tilde{x}_I, x_{-I})$, the joint law of $(\tilde{x}_I \oplus e_I, x_{-I})$ equals $\mu$. Finally, for any IQP unitary $U_L = H^{\otimes |L|} D H^{\otimes |L|}$, $X_i$ commutes with $U_L$ (since $H X_i H = Z_i$ commutes with diagonal $D$). Hence
$$U_L |\tilde{x}_I \oplus e_I, x_{L \setminus I}\rangle = (X^{e_I} \otimes I_{L \setminus I}) U_L |\tilde{x}_I, x_{L \setminus I}\rangle.$$
Measuring $L$ in the $Z$ basis yields $z_L = \tilde{z}_L \oplus (e_I, 0_{L \setminus I})$ with $e_I \sim \mathrm{Bern}(p)^{\otimes |I|}$ strictly independent of $(\tilde{z}_L, x_F)$, where $(\tilde{z}_L, x_F)$ is the output of measuring $U_L |\tilde{x}_L\rangle\langle \tilde{x}_L| U_L^\dagger \otimes |x_F\rangle\langle x_F|$. $\square$

**Remarks.**
- *Sharpness vs. RW26 Lemma 19:* In RW26's star CNOT network, $M^{-1} = M$ has $c_1 = r = \Delta_0$ and upper bound $p_{\mathrm{fail}} \le (4q(1-q))^{r/2} = \exp\bigl(-r(\frac{\beta}{2} - \ln 2 + \ln(1+e^{-\beta}))\bigr)$. Thus achieving $p_{\mathrm{fail}} \le \varepsilon$ takes $r \le \bigl(\frac{\beta}{2} - \ln 2 + \ln(1+e^{-\beta})\bigr)^{-1} \ln(1/\varepsilon)$, matching our universal lower bound $\beta^{-1} \ln((1-\varepsilon)/\varepsilon)$ within a $\beta$-dependent constant that approaches $2$ as $\beta \to \infty$ (and at $\beta = 1.87$, $q \approx 0.1335$, the ratio is $\approx 4.8547$).
- *Why the independent set $I$ is necessary in (3):* If $i, j \in L$ share a Hamiltonian term, $e_i$ and $e_j$ are correlated, and applying the single-qubit deconvolution inverse $T_p^{-1} \otimes T_p^{-1}$ need not produce a valid nonnegative distribution.
- *Scope note:* Part (1) rules out suppressing input bit-flip noise below $\Omega(1)$ with *any* bounded-degree classical encoding Hamiltonian $H_0$ (including arbitrary Toffoli/expander-graph encodings). Note we do **not** claim Part (3) alone implies classical simulability for every fixed IQP circuit (sparse-Fourier classical simulation of noisy IQP works for *random* IQP circuits, not worst-case ones).

---

## 3. Theorem N2 — Degree–Distance No-Go for Linear-Code-Supported Bounded-Degree IQP on $|+^N\rangle$

One way to bypass Theorem N1 is to let $U$ entangle data and flag qubits together, creating a state $U|0^N\rangle$ whose computational-basis output $P_U(z) = |\langle z| U |0^N\rangle|^2$ is supported on an error-detecting/correcting code $C_X$ so that $Z$-basis noise can be decoded after measurement. Theorem N2 shows that constant-locality, bounded-degree IQP circuits cannot produce nontrivial code states on high-distance codes.

**Theorem N2.** Let $U = H^{\otimes N} D H^{\otimes N}$ be an IQP circuit with $D = \operatorname{diag}(e^{i\phi(x)})$, where
$$\phi(x) = \sum_{S \subseteq [N],\, |S| \le k_D} \theta_S \prod_{j \in S} x_j \qquad (\theta_S \in \mathbb{R}).$$
For each qubit $i \in [N]$, let $N(i) := \{j \ne i : \exists S \supseteq \{i, j\},\, |S| \ge 2,\, \theta_S \ne 0\}$ be the set of qubits sharing a nonzero degree-$\ge 2$ monomial with $i$. If each qubit appears in at most $d$ nonzero monomials of size $\ge 2$, then $|N(i)| \le d(k_D - 1)$. Suppose $\operatorname{supp}(P_U) \subseteq C_X$ for a linear code $C_X \subseteq \mathbb{F}_2^N$. Then:

- **Corollary 2a (Classical code $C_X$, general real $\theta_S$).** If $d(C_X) > \max_i |N(i)| + 1$ (e.g. $d(C_X) > d(k_D - 1) + 1$) — or, when $\theta_S \in \pi\mathbb{Z}$ for all $S$, if $d(C_X) > \max_i |N(i)|$ (e.g. $d(C_X) > d(k_D - 1)$) — then $e^{i\phi(x)} = e^{i\phi(0)} \prod_{j=1}^N e^{i\theta_{\{j\}} x_j}$, so $U|0^N\rangle$ is a single-qubit product state (trivially samplable in $O(N)$ time). Moreover, the $+1$ for general $\theta_S$ is sharp: for $N = 2$ and $C_X = \{00, 11\}$ ($d(C_X) = 2 = |N(i)| + 1$), $\phi(x) = \frac{\pi}{2}(x_1 + x_2) + \pi x_1 x_2$ satisfies $\operatorname{supp}(P_U) = C_X$ and outputs an entangled Bell state.

- **Corollary 2b (CSS code $(C_X, C_Z)$, hypergraph phases $\theta_S \in \pi\mathbb{Z}$).** Suppose $C_Z^\perp \subseteq C_X$ is a CSS code with $d_Z^{\log} := \min_{w \in C_X \setminus C_Z^\perp} \operatorname{wt}(w) > \max_i |N(i)|$ (e.g. $d_Z^{\log} > d(k_D - 1)$), and suppose $\theta_S \in \pi\mathbb{Z}$ for all $S$ (arbitrary $k_D \ge 1$, covering all $Z, CZ, CCZ, C^r Z$ hypergraph circuits). Then on every coset $x_0 + C_Z$, there exists $c_{x_0} \in \mathbb{F}_2^N$ such that
  $$e^{i\phi(x_0 \oplus u)} = e^{i\phi(x_0)} (-1)^{c_{x_0} \cdot u} \qquad \forall\, u \in C_Z.$$
  That is, all entangling and non-Clifford phase structure vanishes on every coset of $C_Z$.

- **Corollary 2c (`CZ`+`Z` IQP on a CSS code: $k_D = 2$, $\theta_S \in \{0, \pi\}$).** Under the hypothesis of Corollary 2b with $k_D = 2$ and $\theta_S \in \{0, \pi\}$, write $\phi(x) = \pi\bigl(a\cdot x + \sum_{i < j} Q_{ij} x_i x_j\bigr)$ with symmetric $Q \in \mathbb{F}_2^{N \times N}$, $\operatorname{diag}(Q) = 0$. Let $H_Z \in \mathbb{F}_2^{m \times N}$ be any full-row-rank parity-check matrix for $C_Z$ (so $\operatorname{rowspan}(H_Z) = C_Z^\perp$), and let $G \in \mathbb{F}_2^{N \times m}$ satisfy $H_Z G = I_m \pmod 2$. Then:
  1. $Q = H_Z^T M H_Z \pmod 2$ for the symmetric matrix $M = G^T Q G \in \mathbb{F}_2^{m \times m}$.
  2. $c_{x_0} = c_0$ is **independent** of $x_0$, and $\operatorname{supp}(P_U) \subseteq c_0 + C_Z^\perp = c_0 + \operatorname{im}(H_Z^T)$. (Moreover, since $U$ is Clifford, $U|0^N\rangle$ is a stabilizer state, exactly samplable in polynomial time via Gottesman–Knill.)
  3. For *any* distribution over $z = c_0 \oplus H_Z^T y$ ($y \in \mathbb{F}_2^m$) where every row $h_f$ of $H_Z$ has weight $\le w$, passing $z$ through independent $\mathrm{BSC}(q)$ noise ($\tilde{z} = z \oplus e$, $e \sim \mathrm{Bern}(q)^{\otimes N}$, $q \in (0, 1/2)$) satisfies the pointwise likelihood-ratio bound
     $$\left(\frac{q}{1-q}\right)^w \;\le\; \frac{\Pr[\tilde{z} \mid y \oplus e_f, y_{-f}]}{\Pr[\tilde{z} \mid y, y_{-f}]} \;\le\; \left(\frac{1-q}{q}\right)^w$$
     for all $y \in \mathbb{F}_2^m$, $f \in [m]$, and $\tilde{z} \in \mathbb{F}_2^N$. Hence the minimax (and balanced-prior Bayes) error for recovering any syndrome bit $y_f$ from $\tilde{z}$ is at least $(1 + ((1-q)/q)^w)^{-1} = \Omega(1)$ for $w = O(1)$.

**Proof.**  
*Fourier invariance equivalence.* We have $\langle z| U |0^N\rangle = 2^{-N} \sum_{x \in \mathbb{F}_2^N} (-1)^{z\cdot x} e^{i\phi(x)} = \widehat{g}(z)$ for $g(x) := e^{i\phi(x)}$. If $\operatorname{supp}(\widehat{g}) \subseteq C_X$, then $g(x) = \sum_{z \in C_X} \widehat{g}(z)(-1)^{z\cdot x}$, so $g(x \oplus s) = g(x)$ for every $s \in C_X^\perp$ and $x \in \mathbb{F}_2^N$; equivalently,
$$\phi(x \oplus s) \equiv \phi(x) \pmod{2\pi} \qquad \forall\, x \in \mathbb{F}_2^N,\; s \in C_X^\perp.$$
(Conversely, invariance forces $\widehat{g}(z) = (-1)^{z\cdot s}\widehat{g}(z)$, killing all $z \notin C_X$.)

*Derivative-subspace lemma.* Fix $i \in [N]$. Define $\Delta_i \phi : \mathbb{F}_2^{N(i)} \to \mathbb{R}/2\pi\mathbb{Z}$ by
$$\Delta_i \phi(y) := \phi(x|_{x_i = 1, x_{N(i)} = y}) - \phi(x|_{x_i = 0, x_{N(i)} = y}) \equiv \sum_{S \ni i} \theta_S \prod_{j \in S \setminus \{i\}} y_j \pmod{2\pi},$$
which is well-defined independently of $x_{[N] \setminus (N(i)\cup\{i\})}$ because every monomial containing $x_i$ depends only on variables in $N(i)$. Note that for general $x \in \mathbb{F}_2^N$,
$$\phi(x \oplus e_i) - \phi(x) \equiv (1 - 2x_i)\,\Delta_i\phi(x|_{N(i)}) \pmod{2\pi}.$$
Define the $\mathbb{F}_2$-subspace of periods
$$P_i := \bigl\{t \in \mathbb{F}_2^{N(i)} : \Delta_i\phi(y \oplus t) \equiv \Delta_i\phi(y) \pmod{2\pi}\ \forall\, y \in \mathbb{F}_2^{N(i)}\bigr\} \subseteq \mathbb{F}_2^{N(i)},$$
and let $K_i^0 := \{s|_{N(i)} : s \in C_X^\perp,\, s_i = 0\} \subseteq \mathbb{F}_2^{N(i)}$. For any $s \in C_X^\perp$ with $s_i = 0$ and any $y \in \mathbb{F}_2^{N(i)}$, choose $x$ with $x_i = 0$ and $x|_{N(i)} = y$. Then $(x \oplus s)_i = 0$, so
$$\Delta_i\phi(y \oplus s|_{N(i)}) = \phi(x \oplus e_i \oplus s) - \phi(x \oplus s) \equiv \phi(x \oplus e_i) - \phi(x) = \Delta_i\phi(y) \pmod{2\pi}.$$
Thus $K_i^0 \subseteq P_i$, so $P_i^\perp \subseteq (K_i^0)^\perp$ (orthogonal complements in $\mathbb{F}_2^{N(i)}$).

Take any $w \in P_i^\perp$ and extend it by zeros outside $N(i)$ to $\tilde{w} \in \mathbb{F}_2^N$. The linear functional $\lambda(s) := \tilde{w} \cdot s \pmod 2$ on $C_X^\perp$ vanishes whenever $s_i = 0$. Any two vectors $s, s' \in C_X^\perp$ with $s_i = s'_i = 1$ satisfy $(s \oplus s')_i = 0$, hence $\lambda(s) = \lambda(s')$. Therefore either:
- $\lambda(s) = 0$ for all $s \in C_X^\perp$, so $\tilde{w} \in (C_X^\perp)^\perp = C_X$ with $\operatorname{wt}(\tilde{w}) \le |N(i)|$; or
- $\lambda(s) = s_i$ for all $s \in C_X^\perp$, so $\tilde{w} \oplus e_i \in C_X$ with $\operatorname{wt}(\tilde{w} \oplus e_i) = \operatorname{wt}(\tilde{w}) + 1 \le |N(i)| + 1$ (since $i \notin N(i)$).

Moreover, if $\theta_S \in \pi\mathbb{Z}$ for all $S$ (including $|S|=1$), then $\Delta_i\phi(y) \in \{0, \pi\} \pmod{2\pi}$, so $-\Delta_i\phi \equiv +\Delta_i\phi \pmod{2\pi}$, and therefore $\phi(x \oplus e_i) - \phi(x) \equiv \Delta_i\phi(x|_{N(i)}) \pmod{2\pi}$ regardless of $x_i$. Thus the full projection $K_i := \{s|_{N(i)} : s \in C_X^\perp\}$ lies in $P_i$, forcing $\tilde{w} \in C_X$ directly with $\operatorname{wt}(\tilde{w}) \le |N(i)|$.

*(Corollary 2a.)* Under $d(C_X) > |N(i)| + 1$ (or $> |N(i)|$ when all $\theta_S \in \pi\mathbb{Z}$), for every $w \in P_i^\perp$ the element $\tilde{w} \oplus e_i$ is nonzero (since $i \notin N(i)$) of weight $\le |N(i)| + 1 < d(C_X)$, so it cannot lie in $C_X$; and $\tilde{w} \in C_X$ has weight $\le |N(i)| < d(C_X)$, so $\tilde{w} = 0$, hence $w = 0$. Thus $P_i = \mathbb{F}_2^{N(i)}$, which means $\Delta_i\phi(y) \equiv \Delta_i\phi(0) = \theta_{\{i\}} \pmod{2\pi}$ for all $y \in \mathbb{F}_2^{N(i)}$. Consequently $\phi(x \oplus e_i) - \phi(x) \equiv (1 - 2x_i)\theta_{\{i\}} \pmod{2\pi}$ for all $x$ and $i$. Flipping coordinates one by one from $0^N$ to $x$ yields $\phi(x) \equiv \phi(0) + \sum_{j=1}^N \theta_{\{j\}} x_j \pmod{2\pi}$, so $U|0^N\rangle = e^{i\phi(0)} \bigotimes_{j=1}^N H e^{i\theta_{\{j\}} |1\rangle\langle 1|_j} |+\rangle$ is a product state. For sharpness, $N = 2$, $\phi(x) = \frac{\pi}{2}(x_1+x_2) + \pi x_1 x_2$ takes values $(0, \frac{\pi}{2}, \frac{\pi}{2}, 2\pi)$ on $(00, 01, 10, 11)$ (invariant under $s = 11$), and $H^{\otimes 2} e^{i\phi}|++\rangle = \frac{1+i}{2}|00\rangle + \frac{1-i}{2}|11\rangle$ (up to normalization, $\frac{1}{\sqrt{2}}(|00\rangle - i|11\rangle)$), a Bell state supported on $C_X = \{00, 11\}$.

*(Corollary 2b.)* Since all $\theta_S \in \pi\mathbb{Z}$, for every $i \in [N]$ and $w \in P_i^\perp$ we have $\tilde{w} \in C_X$ with $\operatorname{wt}(\tilde{w}) \le |N(i)| < d_Z^{\log} = \min_{C_X \setminus C_Z^\perp} \operatorname{wt}$, so $\tilde{w} \in C_Z^\perp$. Hence for every $u \in C_Z$, $w \cdot u|_{N(i)} = \tilde{w} \cdot u = 0 \pmod 2$ for all $w \in P_i^\perp$, giving $u|_{N(i)} \in (P_i^\perp)^\perp = P_i$. Therefore, for all $x \in \mathbb{F}_2^N$, $i \in [N]$, and $u \in C_Z$,
$$\phi(x \oplus e_i \oplus u) - \phi(x \oplus u) \equiv \Delta_i\phi((x \oplus u)|_{N(i)}) \equiv \Delta_i\phi(x|_{N(i)}) \equiv \phi(x \oplus e_i) - \phi(x) \pmod{2\pi}.$$
Given any $x_0 \in \mathbb{F}_2^N$ and $u, v \in C_Z$, write $v = e_{i_1} \oplus \dots \oplus e_{i_t}$ and set $x^{(r)} = x_0 \oplus e_{i_1} \oplus \dots \oplus e_{i_r}$. Telescoping gives
$$\bigl(\phi(x_0 \oplus v \oplus u) - \phi(x_0 \oplus v)\bigr) - \bigl(\phi(x_0 \oplus u) - \phi(x_0)\bigr) = \sum_{r=1}^t \Bigl[\bigl(\phi(x^{(r)} \oplus u) - \phi(x^{(r)})\bigr) - \bigl(\phi(x^{(r-1)} \oplus u) - \phi(x^{(r-1)})\bigr)\Bigr] \equiv 0 \pmod{2\pi}.$$
Thus $u \mapsto \phi(x_0 \oplus u) - \phi(x_0) \pmod{2\pi}$ is a group homomorphism $(C_Z, \oplus) \to (\{0, \pi\}, + \bmod 2\pi)$, so it extends to a linear functional $u \mapsto \pi(c_{x_0} \cdot u) \pmod{2\pi}$ for some $c_{x_0} \in \mathbb{F}_2^N$, giving $e^{i\phi(x_0 \oplus u)} = e^{i\phi(x_0)} (-1)^{c_{x_0} \cdot u}$.

*(Corollary 2c.)* Here $\Delta_i\phi(y) \equiv \pi\bigl(a_i + \sum_{j \in N(i)} Q_{ij} y_j\bigr) \pmod{2\pi}$, so $t \in P_i \iff \sum_{j \in N(i)} Q_{ij} t_j = 0 \pmod 2$. Hence the $i$-th row of $Q$ lies in $P_i^\perp$ (extended by zeros), so by Corollary 2b every row of $Q$ lies in $C_Z^\perp = \operatorname{rowspan}(H_Z)$. Write $Q = R H_Z \pmod 2$ for some $R \in \mathbb{F}_2^{N \times m}$. Multiplying on the right by $G$ (where $H_Z G = I_m$) gives $R = Q G$. Since $Q = Q^T$, we have $R^T = G^T Q = G^T R H_Z = (G^T Q G) H_Z$, so setting $M := G^T Q G$ (clearly symmetric) yields $Q = Q^T = H_Z^T R^T = H_Z^T M H_Z \pmod 2$.

Now define $f_Q(x) := \sum_{i < j} Q_{ij} x_i x_j \pmod 2$. For any $x_0 \in \mathbb{F}_2^N$ and $u \in C_Z$, using $x_{0,i} \oplus u_i \equiv x_{0,i} + u_i \pmod 2$,
$$f_Q(x_0 \oplus u) \equiv f_Q(x_0) + f_Q(u) + x_0^T Q u \pmod 2.$$
Because $u \in C_Z = \ker(H_Z)$, we have $Q u = H_Z^T M H_Z u = 0 \pmod 2$, so the cross term $x_0^T Q u$ vanishes identically. Similarly, $f_Q(u \oplus v) - f_Q(u) - f_Q(v) \equiv u^T Q v = 0 \pmod 2$ for all $u, v \in C_Z$, so $f_Q(u) \equiv c_Q \cdot u \pmod 2$ for some $c_Q \in \mathbb{F}_2^N$ independent of $x_0$. Setting $c_0 := a \oplus c_Q$ gives $\phi(x_0 \oplus u) \equiv \phi(x_0) + \pi(c_0 \cdot u) \pmod{2\pi}$ for all $x_0 \in \mathbb{F}_2^N$ and $u \in C_Z$. Partitioning $\mathbb{F}_2^N$ into cosets $x_0 + C_Z$ in the Fourier transform,
$$\langle z| U |0^N\rangle = 2^{-N} \sum_{x_0} e^{i\phi(x_0)} (-1)^{z\cdot x_0} \sum_{u \in C_Z} (-1)^{(z \oplus c_0)\cdot u},$$
which vanishes unless $z \oplus c_0 \in C_Z^\perp = \operatorname{im}(H_Z^T)$. Finally, flipping $y_f$ changes $z = c_0 \oplus H_Z^T y$ to $z \oplus h_f$, altering at most $\operatorname{wt}(h_f) \le w$ coordinates. Under $\mathrm{BSC}(q)$, each altered coordinate multiplies the likelihood ratio by either $q/(1-q)$ or $(1-q)/q$, giving the stated pointwise bound. For any estimator $\hat{y}_f(\tilde{z})$, its worst-case error on $\{y, y\oplus e_f\}$ is at least the balanced-prior Bayes error $\frac{1}{2}\sum_{\tilde{z}} \min(P_0(\tilde{z}), P_1(\tilde{z})) \ge \frac{1}{2}\sum_{\tilde{z}} \frac{1}{1 + ((1-q)/q)^w}(P_0(\tilde{z}) + P_1(\tilde{z})) = (1 + ((1-q)/q)^w)^{-1}$. $\square$

*(Remark on Steane $[[7,1,3]]$.)* When $d_Z^{\log} = 3$ is violated — e.g., on Steane $[[7,1,3]]$ where logical operators $\ell_Z^{(1)}, \ell_Z^{(2)}$ yield a degree-2 invariant $\ell_Z^{(1)}(x)\ell_Z^{(2)}(x)$ with $|N(i)| = 4 > 3$ — $c_{x_0}$ can depend on the coset $x_0$, while still remaining affine-linear on each coset $x_0 + C_Z$.

---

## 4. Theorem 3 — Exact 0-TV-Error Transversal-`CCZ` Noise Absorption and Logical-Splitting Obstruction

To avoid convention ambiguity for CSS codes $C = (C_X, C_Z)$ ($C_Z^\perp \subseteq C_X$, $C_X^\perp \subseteq C_Z$) on $m$ physical qubits encoding $1$ logical qubit, define explicitly:
$$d_Z^{\log} := \min_{w \in C_X \setminus C_Z^\perp} \operatorname{wt}(w), \qquad d_X^{\log} := \min_{w \in C_Z \setminus C_X^\perp} \operatorname{wt}(w).$$
(On the `[[15,1,3]]` quantum Reed–Muller code, $C_X^\perp$ is the $[15,4,8]$ simplex code, $C_Z = \operatorname{span}(C_X^\perp, \mathbf{1}^{15})$ is $[15,5,7]$, $C_X$ is the $[15,11,3]$ Hamming code, so $d_Z^{\log} = 3$ and $d_X^{\log} = 7$.) Let $\ell_Z \in C_X \setminus C_Z^\perp$ and $\ell_X \in C_Z \setminus C_X^\perp$ satisfy $\ell_X \cdot \ell_Z = 1 \pmod 2$. Set $\ell(c) := \ell_Z \cdot c \bmod 2$ on $C_Z$, and define
$$|+_L\rangle = |C_Z|^{-1/2} \sum_{c \in C_Z} |c\rangle_Z = |C_Z|^{1/2} 2^{-m/2} \sum_{b \in C_Z^\perp} |b\rangle_X, \qquad |-_L\rangle = Z^{\ell_Z}|+_L\rangle = |C_Z|^{-1/2} \sum_{c \in C_Z} (-1)^{\ell(c)} |c\rangle_Z.$$
Assume $C$ admits **transversal `CCZ`**: for any three copies $Q_i, Q_j, Q_k$, $\overline{\mathrm{CCZ}}_{ijk} := \bigotimes_{a=1}^m \mathrm{CCZ}_{(i,a),(j,a),(k,a)}$ satisfies $\overline{\mathrm{CCZ}}_{ijk} |c_i, c_j, c_k\rangle_Z = (-1)^{\ell(c_i)\ell(c_j)\ell(c_k)} |c_i, c_j, c_k\rangle_Z$ for all $c_i, c_j, c_k \in C_Z$.

**Theorem 3.** Let $H_{\mathrm{hyp}} = ([n], E)$ be any 3-uniform hypergraph (each triple $\{i,j,k\} \in E$ has distinct vertices) of max degree $\Delta_H$. Set $U_{\mathrm{CCZ}} := \prod_{\{i,j,k\} \in E} \overline{\mathrm{CCZ}}_{ijk}$ and $|\Psi\rangle := U_{\mathrm{CCZ}} |+_L\rangle^{\otimes n}$. Let $\mathrm{Dec}: \mathbb{F}_2^m \to \{0,1\}$ be any $C_X$-code decoder satisfying $\mathrm{Dec}(b) = \ell_X \cdot b \bmod 2$ for all $b \in C_X$, applied independently to each block after measuring all $nm$ qubits in the $X$ basis, with outcome projector $\Pi_{\mathrm{Dec}=m}$ for $m \in \{0,1\}^n$.

1. **(Exact 0-TV-error absorption of pre-`CCZ` Pauli noise.)**
   - *(a) Ideal support and output:* For every $i \in [n]$ and $s \in C_X^\perp$, $X_s^{(i)} |\Psi\rangle = |\Psi\rangle$, so $|\Psi\rangle$ is supported strictly on $\{|b\rangle_X : b \in C_X^n\}$, and the distribution $P_{\mathrm{ideal}}(m) = \langle \Psi| \Pi_{\mathrm{Dec}=m} |\Psi\rangle$ equals the exact logical output distribution $2^{-2n} \bigl|\sum_{y \in \{0,1\}^n} (-1)^{\sum_{\{i,j,k\}\in E} y_i y_j y_k + m\cdot y}\bigr|^2$.
   - *(b) Exact error propagation and 0-TV invariance:* For **every** Pauli operator $X^x Z^z$ on $(\mathbb{C}^2)^{\otimes nm}$,
     $$E_{x,z} := U_{\mathrm{CCZ}} X^x Z^z U_{\mathrm{CCZ}}^\dagger = X^x U_D,$$
     where $U_D$ is unitary, diagonal in the $Z$ basis, and acts nontrivially only on qubits $\{(i,a) : a \in S_i(x,z)\}$, with
     $$S_i(x,z) := \operatorname{supp}(z_i) \cup \bigcup_{\{i,j,k\} \in E} \bigl(\operatorname{supp}(x_j) \cup \operatorname{supp}(x_k)\bigr).$$
     Whenever $\mathrm{Dec}$ satisfies $\mathrm{Dec}(b_i \oplus f_i) = \mathrm{Dec}(b_i)$ for every $i \in [n]$, every $b_i \in C_X$, and every $f_i \in \mathbb{F}_2^m$ with $\operatorname{supp}(f_i) \subseteq S_i(x,z)$ (for instance, whenever $|S_i(x,z)| \le \lfloor (d_Z^{\log} - 1)/2 \rfloor$ for a minimum-weight decoder on $C_X$), we have
     $$E_{x,z}^\dagger \Pi_{\mathrm{Dec}=m} E_{x,z} |\Psi\rangle = \Pi_{\mathrm{Dec}=m} |\Psi\rangle \qquad \forall\, m \in \{0,1\}^n,$$
     so the noisy distribution $P_{x,z}(m) = \langle \Psi| E_{x,z}^\dagger \Pi_{\mathrm{Dec}=m} E_{x,z} |\Psi\rangle$ equals $P_{\mathrm{ideal}}(m)$ with **exact TV distance $0$**.
   - *(c) Sub-threshold error rate:* Under i.i.d. pre-`CCZ` noise $\Pr[x_{i,a}=1] = q_X$, $\Pr[z_{i,a}=1] = q_Z$, each coordinate satisfies $\Pr[a \in S_i(x,z)] \le 1 - (1-q_Z)(1-q_X)^{2\Delta_H} \le q_Z + 2\Delta_H q_X$.

2. **(Logical-splitting obstruction for preparing $|+_L\rangle$.)**
   - *(a) Mixed-input triviality:* Replacing $|+_L\rangle^{\otimes n}$ by $(I_L/2)^{\otimes n}$ gives the exact uniform output distribution $P_{\mathrm{mix}}(m) = 2^{-n}$ for all $m \in \{0,1\}^n$.
   - *(b) Exact Knill–Laflamme indistinguishability:* For all $u, v \in \mathbb{F}_2^m$,
     $$\langle +_L| X^u Z^v |+_L\rangle - \langle -_L| X^u Z^v |-_L\rangle = \bigl(1 - (-1)^{\ell_Z \cdot u}\bigr)\,\mathbf{1}[u \in C_Z]\,\mathbf{1}[v \in C_Z^\perp],$$
     $$\langle +_L| X^u Z^v |-_L\rangle = \mathbf{1}[u \in C_Z]\,\mathbf{1}[v \in \ell_Z + C_Z^\perp].$$
     Hence for every operator $O$ on $Q_i$: $\langle +_L| O |+_L\rangle = \langle -_L| O |-_L\rangle$ whenever $\operatorname{wt}(O) < d_X^{\log}$, and $\langle +_L| O |-_L\rangle = 0$ whenever $\operatorname{wt}(O) < d_Z^{\log}$. In particular, for any $k$-local Hamiltonian $H_i$ supported on $Q_i$, $\langle +_L| H_i^r |+_L\rangle = \langle -_L| H_i^r |-_L\rangle$ for all integers $r \ge 0$ with $rk < d_X^{\log}$.

**Proof.**  
*(1a)* Fix $i \in [n]$ and $s \in C_X^\perp$. For any $c_i, c_j, c_k \in C_Z$, transversality of $\overline{\mathrm{CCZ}}_{ijk}$ and $\ell(s) = 0$ give
$$s \cdot (c_j \ast c_k) \equiv \ell(c_i \oplus s)\ell(c_j)\ell(c_k) - \ell(c_i)\ell(c_j)\ell(c_k) = 0 \pmod 2,$$
where $\ast$ denotes coordinatewise multiplication. Since $U_{\mathrm{CCZ}} X_s^{(i)} U_{\mathrm{CCZ}}^\dagger = X_s^{(i)} \prod_{\{i,j,k\}\in E} \overline{\mathrm{CZ}}_{jk}^{\operatorname{supp}(s)}$ acts on $|c\rangle_Z$ as $(-1)^{\sum_{\{i,j,k\}\in E} s\cdot(c_j \ast c_k)} X_s^{(i)} |c\rangle_Z = X_s^{(i)} |c\rangle_Z$, we get $X_s^{(i)} |\Psi\rangle = U_{\mathrm{CCZ}} X_s^{(i)} |+_L\rangle^{\otimes n} = |\Psi\rangle$. Thus every $|b\rangle_X$ with nonzero overlap with $|\Psi\rangle$ satisfies $s \cdot b_i = 0$ for all $s \in C_X^\perp$, i.e., $b \in C_X^n$. For any $b \in C_X^n$,
$$\langle b|_X |\Psi\rangle = 2^{-nm/2} |C_Z|^{-n/2} \sum_{c \in C_Z^n} (-1)^{\sum_{\{i,j,k\}\in E} \ell(c_i)\ell(c_j)\ell(c_k) + \sum_i b_i \cdot c_i}.$$
Decomposing $c_i = y_i \ell_X \oplus s_i$ ($y_i \in \{0,1\}$, $s_i \in C_X^\perp$) and using $b_i \in C_X$ gives $b_i \cdot c_i = (\ell_X \cdot b_i) y_i = \mathrm{Dec}(b_i) y_i$ independently of $s_i$. Also $\ell(c_i) = \ell_Z \cdot (y_i \ell_X \oplus s_i) = y_i$ (since $\ell_Z \cdot \ell_X = 1$ and $\ell_Z \cdot s_i = 0$). Thus $|\langle b|_X |\Psi\rangle|^2 = |C_Z|^{-n} |C_X^\perp|^{2n} 2^{-nm} \bigl|\sum_y (-1)^{\sum y_i y_j y_k + \mathrm{Dec}(b)\cdot y}\bigr|^2$, and since each $m_i \in \{0,1\}$ corresponds to $|C_Z^\perp| = 2^m / |C_Z|$ vectors $b_i \in C_X$ (with $|C_Z| = 2 |C_X^\perp|$), summing over $\{b \in C_X^n : \mathrm{Dec}(b) = m\}$ gives the factor $(|C_Z^\perp| |C_X^\perp|^2 / (2^m |C_Z|))^n = (|C_X^\perp| / |C_Z|)^{2n} = 2^{-2n}$.

*(1b)* Since $U_{\mathrm{CCZ}}$ acts independently on each coordinate $a \in [m]$ and $Z$ commutes with $U_{\mathrm{CCZ}}$, inspect a single triple $\{i,j,k\} \in E$ at coordinate $a$. For any $(u_i, u_j, u_k) \in \{0,1\}^3$ and $(x_i, x_j, x_k) \in \{0,1\}^3$,
$$\mathrm{CCZ}\, X_i^{x_i} X_j^{x_j} X_k^{x_k}\, \mathrm{CCZ}\, |u_i, u_j, u_k\rangle = (-1)^{u_i u_j u_k + (u_i \oplus x_i)(u_j \oplus x_j)(u_k \oplus x_k)} |u_i \oplus x_i, u_j \oplus x_j, u_k \oplus x_k\rangle.$$
Moving $X_i^{x_i} X_j^{x_j} X_k^{x_k}$ to the left yields a diagonal phase $(-1)^{\phi_a(u_i, u_j, u_k)}$. Using $u_r \oplus x_r = u_r + x_r - 2u_r x_r$, the term $u_r$ appears in $\phi_a$ only when at least one of the other two bits $\{x_{r'}, x_{r''}\}$ is $1$ (explicitly, $u_i$ enters via $u_i(x_j u_k + x_k u_j + x_j x_k) \bmod 2$). Thus block $i$ at coordinate $a$ is acted on nontrivially by the diagonal phase only if $a \in \operatorname{supp}(x_j) \cup \operatorname{supp}(x_k)$ for some $\{i,j,k\} \in E$ (or $a \in \operatorname{supp}(z_i)$ from $Z^z$). Taking the product over all triples and coordinates yields $E_{x,z} = X^x U_D$ with $U_D$ diagonal in $Z$ and supported on $S := \bigsqcup_{i=1}^n S_i(x,z)$.

Expand $U_D$ in the Pauli-$Z$ basis on $S$: $U_D = \sum_{f:\, \operatorname{supp}(f_i) \subseteq S_i(x,z)} \alpha_f Z^f$. For any $b \in C_X^n$ and any such $f$, $Z^f |b\rangle_X = |b \oplus f\rangle_X$, and by hypothesis $\mathrm{Dec}(b_i \oplus f_i) = \mathrm{Dec}(b_i)$ for all $i$. Hence
$$\Pi_{\mathrm{Dec}=m} Z^f |b\rangle_X = \mathbf{1}[\mathrm{Dec}(b) = m]\, |b \oplus f\rangle_X = Z^f \Pi_{\mathrm{Dec}=m} |b\rangle_X.$$
Summing over $f$ gives $\Pi_{\mathrm{Dec}=m} U_D |b\rangle_X = U_D \Pi_{\mathrm{Dec}=m} |b\rangle_X$ for all $b \in C_X^n$. Because $|\Psi\rangle$ is supported on $C_X^n$ and $X^x$ is diagonal in the $X$ basis (hence commutes with $\Pi_{\mathrm{Dec}=m}$),
$$\Pi_{\mathrm{Dec}=m} E_{x,z} |\Psi\rangle = X^x \Pi_{\mathrm{Dec}=m} U_D |\Psi\rangle = X^x U_D \Pi_{\mathrm{Dec}=m} |\Psi\rangle = E_{x,z} \Pi_{\mathrm{Dec}=m} |\Psi\rangle.$$
By unitarity of $E_{x,z}$, $\langle \Psi| E_{x,z}^\dagger \Pi_{\mathrm{Dec}=m} E_{x,z} |\Psi\rangle = \|\Pi_{\mathrm{Dec}=m} E_{x,z} |\Psi\rangle\|^2 = \|E_{x,z} \Pi_{\mathrm{Dec}=m} |\Psi\rangle\|^2 = \|\Pi_{\mathrm{Dec}=m} |\Psi\rangle\|^2 = P_{\mathrm{ideal}}(m)$.

*(1c)* Block $i$ participates in at most $\Delta_H$ triples, involving at most $2\Delta_H$ distinct neighbor blocks; coordinate $a$ belongs to $S_i(x,z)$ iff $z_{i,a} = 1$ or some neighbor block $j$ has $x_{j,a} = 1$. Independence and union bound give $\Pr[a \in S_i(x,z)] \le 1 - (1-q_Z)(1-q_X)^{2\Delta_H} \le q_Z + 2\Delta_H q_X$.

*(2a)* Write $I_L/2 = \frac{1}{2}(|+_L\rangle\langle +_L| + |-_L\rangle\langle -_L|) = \frac{1}{2}\sum_{a \in \{0,1\}} Z^{a\ell_Z}|+_L\rangle\langle +_L| Z^{a\ell_Z}$. Since $Z^{a\cdot\ell_Z}$ commutes with $U_{\mathrm{CCZ}}$ and flips $\mathrm{Dec}(b_i) = \ell_X \cdot b_i \bmod 2$ by $a_i$ (as $\ell_X \cdot \ell_Z = 1$ and $Z^{\ell_Z}|b_i\rangle_X = |b_i \oplus \ell_Z\rangle_X$), we obtain $P_{\mathrm{mix}}(m) = 2^{-n} \sum_{a \in \{0,1\}^n} P_{\mathrm{ideal}}(m \oplus a) = 2^{-n}$.

*(2b)* Compute directly:
$$\langle +_L| X^u Z^v |+_L\rangle = |C_Z|^{-1} \sum_{c \in C_Z} (-1)^{v \cdot c}\, \mathbf{1}[c \oplus u \in C_Z] = \mathbf{1}[u \in C_Z]\,\mathbf{1}[v \in C_Z^\perp],$$
$$\langle -_L| X^u Z^v |-_L\rangle = |C_Z|^{-1} \sum_{c \in C_Z} (-1)^{\ell_Z \cdot (c\oplus u) + v\cdot c + \ell_Z \cdot c}\, \mathbf{1}[c\oplus u \in C_Z] = (-1)^{\ell_Z \cdot u}\,\mathbf{1}[u \in C_Z]\,\mathbf{1}[v \in C_Z^\perp],$$
$$\langle +_L| X^u Z^v |-_L\rangle = |C_Z|^{-1} \sum_{c \in C_Z} (-1)^{(v \oplus \ell_Z)\cdot c}\, \mathbf{1}[c\oplus u \in C_Z] = \mathbf{1}[u \in C_Z]\,\mathbf{1}[v \in \ell_Z + C_Z^\perp].$$
Subtracting the first two yields $(1 - (-1)^{\ell_Z \cdot u})\,\mathbf{1}[u \in C_Z]\,\mathbf{1}[v \in C_Z^\perp]$, which is nonzero iff $u \in C_Z \setminus C_X^\perp$ (weight $\ge d_X^{\log}$) and $v \in C_Z^\perp$. The third is nonzero iff $u \in C_Z$ and $v \in \ell_Z + C_Z^\perp \subseteq C_X \setminus C_Z^\perp$ (weight $\ge d_Z^{\log}$). Linearity over the Pauli basis gives the claims for arbitrary $O$, and since $H_i^r$ is a linear combination of Paulis of weight $\le rk$, $\langle +_L| H_i^r |+_L\rangle = \langle -_L| H_i^r |-_L\rangle$ whenever $rk < d_X^{\log}$. $\square$

*(Remark on `[[15,1,3]]`.)* On the `[[15,1,3]]` quantum Reed–Muller code, since $15$ is odd, $\mathbf{1}^{15} \in (C_X \setminus C_Z^\perp) \cap (C_Z \setminus C_X^\perp)$ satisfies $\mathbf{1}^{15} \cdot \mathbf{1}^{15} = 1$, so one may choose $\ell_X = \ell_Z = \mathbf{1}^{15}$ (giving $\mathrm{Dec}(b) = \operatorname{wt}(b) \bmod 2$ on $C_X$ and $\ell(c) = \operatorname{wt}(c) \bmod 2$ on $C_Z$), while $d_Z^{\log} = 3$ and $d_X^{\log} = 7$.

---

## 5. Theorem N4 — Universal Single-Qubit and $t$-Qubit Thermal Min-Entropy Bound

**Theorem N4.** Let $H = \sum_a h_a$ be any Hamiltonian on $N$ qubits (commuting or non-commuting) with $\|h_a\| \le 1$ and each qubit participating in at most $\Delta$ nonzero terms. Let $\beta > 0$ and $\rho_\beta = e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$. For every subset $S \subseteq [N]$ of size $|S| = t$ and every rank-1 projector $P_S = |\psi\rangle\langle\psi|_S \otimes I_{[N]\setminus S}$ on $S$,
$$\operatorname{Tr}(P_S \rho_\beta) \;\ge\; 2^{-t} e^{-2\beta t \Delta}.$$
In particular, for any single qubit $i$ ($t = 1$) and any single-qubit measurement basis, every outcome occurs with probability $\ge \frac{1}{2} e^{-2\beta \Delta}$; and for any $t$-qubit projector $\Pi_S$ of rank $\le 2^t - 1$ (e.g., a $t$-qubit parity check or stabilizer projector), $\operatorname{Tr}((I - \Pi_S)\rho_\beta) \ge 2^{-t} e^{-2\beta t \Delta} = \Omega(1)$.

**Proof.**  
Split $H = H_1 + H_0$, where $H_1$ sums all terms acting nontrivially on at least one qubit in $S$, and $H_0$ sums all remaining terms. Then $[P_S, H_0] = 0$, and since $H_1$ contains at most $t\Delta$ terms of norm $\le 1$, $\|H_1\| \le t\Delta$, i.e., $-t\Delta I \le H_1 \le t\Delta I$.

By Weyl's monotonicity theorem, $\lambda_r(H) \ge \lambda_r(H_0) - t\Delta$ for all eigenvalues $r = 1, \dots, 2^N$. Since $x \mapsto e^{-\beta x}$ is decreasing,
$$Z(H) = \sum_{r=1}^{2^N} e^{-\beta \lambda_r(H)} \le e^{\beta t \Delta} \sum_{r=1}^{2^N} e^{-\beta \lambda_r(H_0)} = e^{\beta t \Delta} Z(H_0).$$
For the numerator, let $\{|\phi_m\rangle\}_{m=1}^{2^{N-t}}$ be an orthonormal eigenbasis of $H_0|_{[N]\setminus S}$ with eigenvalues $E_m$, so $Z(H_0) = 2^t \sum_m e^{-\beta E_m}$. The states $|u_m\rangle := |\psi\rangle_S \otimes |\phi_m\rangle$ form an orthonormal basis of $\operatorname{im}(P_S)$. Writing the spectral decomposition $H = \sum_r \lambda_r |v_r\rangle\langle v_r|$ and applying Jensen's (Peierls') inequality to the convex function $x \mapsto e^{-\beta x}$,
$$\langle u_m| e^{-\beta H} |u_m\rangle = \sum_r |\langle u_m | v_r\rangle|^2 e^{-\beta \lambda_r} \ge \exp\!\bigl(-\beta \langle u_m| H |u_m\rangle\bigr) = \exp\!\bigl(-\beta(E_m + \langle u_m| H_1 |u_m\rangle)\bigr) \ge e^{-\beta t \Delta} e^{-\beta E_m}.$$
Summing over $m$ yields $\operatorname{Tr}(P_S e^{-\beta H}) \ge e^{-\beta t \Delta} \sum_m e^{-\beta E_m} = 2^{-t} e^{-\beta t \Delta} Z(H_0)$. Dividing by $Z(H) \le e^{\beta t \Delta} Z(H_0)$ gives $\operatorname{Tr}(P_S \rho_\beta) \ge 2^{-t} e^{-2\beta t \Delta}$. For any projector $\Pi_S$ of rank $\le 2^t - 1$ on $S$, pick any unit vector $|\psi\rangle_S \in \ker(\Pi_S)$; then $I - \Pi_S \ge P_S$ gives the final claim. $\square$

*(Tightness: For $H = \Delta Z_i$ ($t = 1$), $\operatorname{Tr}(|1\rangle\langle 1|_i \rho_\beta) = (1 + e^{2\beta\Delta})^{-1} \sim e^{-2\beta\Delta}$ as $\beta\Delta \to \infty$, within a factor of $2$ of $\frac{1}{2} e^{-2\beta\Delta}$ and matching it with equality at $\beta\Delta = 0$.)*

---

## 6. Synthesis of Tested Bounded-Degree Constructions & Remaining Open Frontier

| Candidate gadget / approach | Locality / Degree | Failure mode proved or identified |
|---|---|---|
| 1D Ising chain $H_0 = x_1 + \sum_{j=2}^r (x_{j-1}\oplus x_j)$ | $O(1)$ / $2$ | Thm N1(2): $c_1 = 2 \implies p_{\mathrm{fail}} \ge q^2/(q^2+(1-q)^2) = \Omega(1)$ |
| Binary-tree CNOT encoder $B_{\mathrm{tree}}$ | $O(1)$ / $3$ | Thm N1(2): flipping an upper node corrupts $\Theta(r)$ leaves; non-local terms or $c_i = O(1)$ |
| Expander / Toffoli classical encoder $B$ | $O(1)$ / $O(1)$ | Thm N1(1)–(3): $p_{\mathrm{fail}} \ge (1+e^{2\beta\Delta_0})^{-1} = \Omega(1)$; $\mathrm{Bern}(p)$ noise on linear-size $I$ |
| Bounded-degree IQP supported on high-distance code $C_X$ | $O(1)$ / $O(1)$ | Thm N2 (Cor 2a, 2b): trivial product state (classical) or affine-linear on $C_Z$ (CSS) |
| Syndrome-encoded `CZ`-IQP $\phi(x) = \phi_{\mathrm{syn}}(H_Z x)$ | $O(1)$ / $O(1)$ | Thm N2 (Cor 2c): stabilizer state (for $k_D=2$); $\mathrm{BSC}(q)$ LR forces $\Omega(1)$ minimax error for $w = O(1)$ |
| CSS + transversal $U_{\mathrm{CCZ}}$ with $O(1)$-local $H_i$ | $O(1)$ / $O(1)$ | Thm 3(2): $|+_L\rangle$ vs $|-_L\rangle$ unsplit below order $d_X^{\log}/k$; $I_L/2$ gives uniform $2^{-n}$ |
| Preparing clean code states $|+_L\rangle$ directly in $\rho_\beta$ | $O(1)$ / $O(1)$ | Thm N4: every $t$-qubit stabilizer check fails with probability $\ge 2^{-t} e^{-2\beta t \Delta} = \Omega(1)$ |
| 3D/4D cluster-state preparation of $|+_L\rangle$ | $O(1)$ / $O(1)$ | Measuring $Z$-check ancillas gives random syndromes $s_f$, producing weight-$\Theta(m)$ $X^{R(s)}$ errors |

**What remains open (genuine path to a full positive solution):**
1. Proving anticoncentration for the constant-degree 3D-lattice noisy IQP family $\mathcal{F}_1$ (RW26 Sec. 6 Item 5; NRYZG26 Sec. 1.3), which would upgrade $\mathcal{F}_1$ from $\exp(-O(n))$ to $1/\mathrm{poly}(n)$ TV hardness directly at $k = 5, \Delta = O(1)$.
2. Constructing non-adaptive fault-tolerant magic gates (or a constant-depth noise-robust circuit $U$ hard to approximately sample, NRYZG26 Footnote 4) without growing flag degree.
3. Exploiting correlated/syndrome-decodable *non-classical* (non-diagonal $H_0$, non-IQP $U$) bounded-degree Gibbs states where neither Theorem N1 (which assumes diagonal $H_0$ and untouched $F$) nor Theorem N2 (which assumes exact code support $\operatorname{supp}(P_U) \subseteq C_X$) applies.

---

## 7. Numerical Verification

Script: [`verify_pc009988.py`](verify_pc009988.py) (uses only standard library + `numpy`, `< 1 s`, 1 core).

**Reproduction command:**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-009988/verify_pc009988.py
```

**Observed output (exit code 0):**
```text
[PASS] N1 star r=5 beta=1.87: c0=5, bayes_err=1.9299e-02 >= lb=8.6958e-05, q=0.1335
[PASS] N1 independent-set exact Bern(p)^|I| deconvolution (p=1.2339e-04) & nonlinear 3-local bounds
[PASS] N2 Cor 2a on [6,3,3] classical code: dim=6, 32 nonlinear invariants all have max|N(i)|>=3, supp(P_U) subset C_X exact
[PASS] N2 Cor 2a real-theta sharpness: N=2 Bell state at d=|N(i)|+1=2; [6,3,3] kills disjoint-pair real-theta invariants (d=3 > 2)
[PASS] N2 Cor 2b+2c on Shor [[9,1,3]]: |N(i)|=2 < d_X=3, Q=H_Z^T M H_Z exact, |supp(P_U)|=4 in C_Z^perp (d(C_Z^perp)=2), LR>=(q/(1-q))^2
[PASS] N2 Cor 2b affine-linearity on all cosets x_0 + C_Z verified on Steane [[7,1,3]]
[PASS] Thm 3 [[15,1,3]] RM code: all 1024 c2*c3 in C_X; all 2048 b in C_X satisfy exact 0-TV absorption for |S_i|<=1 (TV=0.0e+00); wt-2 X_(1,0)X_(1,1) gives TV=0.2188; KL exact (d_Z^log=3, d_X^log=7)
[PASS] N4 universal single-qubit thermal min-entropy bound on random non-commuting 2-local H (n=4,5; beta=0.5..3): min(prob/lb)=7.389 >= 1.0

ALL PC-009988 VERIFICATIONS PASSED!
```

*Note on `wt-2 X_(1,0)X_(1,1)` TV check in Theorem 3:* For $E_2 = U_{\mathrm{CCZ}} X_{(1,0)} X_{(1,1)} U_{\mathrm{CCZ}}^\dagger = X_{(1,0)} X_{(1,1)} \mathrm{CZ}_{(2,0),(3,0)} \mathrm{CZ}_{(2,1),(3,1)}$, expanding in $Z^{f_2}_2 Z^{f_3}_3$ ($f_2, f_3 \in \operatorname{span}(e_0, e_1)$) produces no cross terms because $d(C_X) = 3$ ensures $f_2 \oplus f_2' \notin C_X$ for all distinct $f_2, f_2' \in \operatorname{span}(e_0, e_1)$. Each $(f_{20}, f_{21}, f_{30}, f_{31}) \in \{0,1\}^4$ has exact weight $1/16$ and flips $(m_2, m_3)$ by $(f_{20}\wedge f_{21}, f_{30}\wedge f_{31})$, giving exact $\mathrm{TV}(P_{\mathrm{noisy},2}, P_{\mathrm{ideal}}) = 7/32 = 0.21875$, matching the script output `0.2188`.

---

## 8. References (Directly Opened)

- **[RW26]** Joel Rajakumar and James D. Watson, *"Gibbs Sampling gives Quantum Advantage at Constant Temperatures with $O(1)$-Local Hamiltonians"*, *Quantum* 10, 1981 (2026), `arXiv:2408.01516v4` (19 Jan 2026). *(Cites Bergamaschi–Chen–Liu FOCS 2024 as `[1]`, Sly–Sun FOCS 2012 as `[27]`, Fujii–Tamate Sci. Rep. 2016 as `[38]`, Bremner–Montanaro–Shepherd Quantum 2017 as `[39]`, Hangleiter et al. Quantum 2018 as `[40]`, Rajakumar–Watson–Liu SODA 2025 as `[42]`, and Hangleiter et al. PRX Quantum 2025 as `[47]` — these secondary citations were read only via RW26.)*
- **[NRYZG26]** Jon Nelson, Joel Rajakumar, Chao Yin, Yifan F. Zhang, and Michael J. Gullans, *"A polynomial-time classical sampler for noisy quantum circuits from statistical mechanics"*, `arXiv:2610.00548v2` (5 Oct 2026).
- **[SS12]** Allan Sly and Nike Sun, *"The computational hardness of counting in two-spin models on $d$-regular graphs"*, `arXiv:1203.2602v1` (12 Mar 2012; published FOCS 2012).

# Solution to PC-005135: Combinatorial Gap Amplification Without Postselection by Honest Players

## Summary and Main Theorem

We **remove the friendly postselection filter $A_\eta$ completely ($\eta = 1/2$, so $A_{1/2} = \frac{1}{\sqrt{2}} I$)** from the noncommuting combinatorial gap-amplification construction of Bafna, Nguyen, and Zhang (`arXiv:2610.04952`, Theorem 9.3), obtaining a protocol in which **honest players apply only unitary / trace-preserving (CPTP) operations** while preserving soundness against **all** non-unitary and postselecting fault patterns allowed by the Anshu–Breuckmann–Nguyen (ABN) tensor-network circuit-to-Hamiltonian map (using the unmodified Section 8.2 Hamiltonian $H_{\mathrm{TN}}$; Section 8.4 is no longer needed).

Two new ingredients replace $A_\eta$:

1. **Low-gap regime ($\varepsilon_{\mathrm{in}} \le (\ln n)^{-(2b+1.01)}$, covering all $\varepsilon_{\mathrm{in}} = 1/\mathrm{poly}(n)$):** we replace the symmetric noisy repetition readout $\mathrm{NRep}(\gamma)$ (Protocol 13 of `2610.04952`) by an **asymmetric noisy repetition readout** $\mathrm{ANRep}(\gamma_0, \alpha)$ (**Protocol 13'**), which maps
   $$|0\rangle \mapsto \mathrm{Ber}(\gamma_0)^{\otimes d}, \qquad |1\rangle \mapsto \mathrm{Ber}(\alpha)^{\otimes d}$$
   with $\gamma_0 = 2^{-L}$, $L = \lceil (\ln n)^K \rceil$ (for completeness $\le 2^{-\mathrm{polylog}\,n}$) and $\alpha = 2^{-s} = \Theta\!\big(\frac{1}{d (\ln n)^b}\big)$ (constant-suppressed in $n$ only by $(\ln n)^{-b}$). We prove that $\mathrm{ANRep}$ is implemented by exact unitary zero-error quantum MPC (`Theorem 4.15` of `2610.04952`, gate set $\{H, X, \mathrm{CNOT}, \mathrm{CCZ}, \mathrm{Init}\}$) with $\mathrm{polylog}(n)$ overhead, and that using the global bad-vertex bound $|W_G| \le \frac{2(d-1)}{\delta}\mu(E)M$, the adversarial postselection tilt at $\eta = 1/2$ is beaten simultaneously for **both** $o'_j = 0$ and $o'_j = 1$ faults. To bridge $\varepsilon_{\mathrm{in}}$ between $\lambda^2$ and $(\ln n)^{-(2b+1.01)}$ while keeping $d = O(1)$, we also prove a self-contained $k$-tuple vertex concentration lemma on $d$-partite $\lambda$-HDXs.
2. **High-gap regime ($\varepsilon_{\mathrm{in}} \ge (\ln n)^{-(2b+1.01)}$ up to $\varepsilon_{\max}(n) = 1/\mathrm{polylogloglog}\,n$, or $\Theta(1)$ assuming good qLTCs):** we keep symmetric $\mathrm{NRep}(\gamma)$ with $\eta = 1/2$ ($\Gamma = 1$), but set the noise rate **just below $1/2$**, namely the exact dyadic rational $\gamma = \frac{1}{2} - \alpha$ with $\alpha = 2^{-s} = \Theta\!\big(\frac{\delta}{d (\ln n)^b}\big)$ (where $d = \Theta((\ln\ln n)^3)$, or $\Theta((\ln\ln n)^2)$ with good qLTCs, and $s = O(\ln\ln n)$). Using the global bad-vertex bound $|W_G| \le \frac{2(d-1)}{\delta}\mu(E)M$ and $\mu(E) \le C_{\mathrm{err}} \tilde{\varepsilon}(\ln n)^b$, we get $W_g(y'_G)/W_g(y_G) \le \beta^{-|W_G|} \le 2^{r'' \tilde{\varepsilon} M / 2}$ uniformly over **all** $y_G, y'_G \in \{0,1\}^G$ and **all** $o'_G$ (avoiding any inverted monotonicity on $\beta < 1$), while spherical-building vertex degrees $C_{\min} = \ell [d]_q! \ge \ell q^{\binom{d}{2}}$ (from Bafna–Minzer–Vyas `arXiv:2407.12762`, Theorem D.2) keep completeness $\le 2^{-\mathrm{polylog}\,n}$ and threshold-check soundness $\ge 1/250 \ge \varepsilon_{\max}(n)$.

We also prove a **no-go lemma (Lemma 1)** showing that the *original* symmetric $\mathrm{NRep}(\gamma)$ protocol (Protocol 14 of `2610.04952`) at $\eta = 1/2$ fails combinatorial soundness in the low-gap regime ($\varepsilon_{\mathrm{in}} = 1/\mathrm{poly}(n)$, $d = O(1)$) for **every** $\gamma \in (0, 1/2)$ and **every** family of single-vertex checks $0 \le h_v \le I$ achieving completeness $\le 2^{-\mathrm{polylog}\,n}$, confirming that changing the readout encoding is necessary.

### Main Theorem (Filter-Free Version of Theorem 9.3 of `2610.04952`)

**Theorem 1.** *Let $H_{\mathrm{in}} = \sum_{i=1}^M h_i$ be a noncommuting $n$-qubit local Hamiltonian satisfying Assumption 9.1 of `2610.04952` (constant locality $k$, constant intersection degree $D_{\mathrm{in}}$, projectors from a fixed finite set $\mathfrak{h}$), with promise either ground energy $0$ (YES) or normalized ground energy at least $\varepsilon_{\mathrm{in}}$ (NO, i.e., $\lambda_{\min}(H_{\mathrm{in}}) \ge \varepsilon_{\mathrm{in}} M$). Fix any desired amplification exponent $b \ge 1$ and completeness exponent $K \ge 2$ (no larger than the completeness exponent of Proposition 8.3 of `2610.04952`), and let $\varepsilon_{\max}(n) = 1/\mathrm{polylogloglog}\,n$ (unconditionally, using Dinur–Lin–Vidick almost-good qLTCs) or $\varepsilon_{\max}(n) = \Theta(1)$ (assuming asymptotically good qLTCs satisfying Assumption 4.2 of `2610.04952`). Set $\varepsilon_{\mathrm{out}} := \min(\varepsilon_{\mathrm{in}} (\ln n)^b, \varepsilon_{\max}(n))$.*

*For all sufficiently large $n$ and all $\varepsilon_{\mathrm{in}} \in (0, 1]$ with $\varepsilon_{\mathrm{in}} (\ln n)^b \ge 2^{-\frac{1}{4}(\ln n)^K}$ (in particular, all inverse-polynomial $\varepsilon_{\mathrm{in}} = n^{-O(1)}$ up to $1$), there exists a polynomial-time reduction compiling a distributed protocol in which **honest players apply only unitary/CPTP operations ($\eta = 1/2$, no filter $A_\eta$)** via the unmodified Section 8.2 tensor-network circuit-to-Hamiltonian map $H_{\mathrm{TN}}(P, \delta_{\mathrm{vertex}}, \delta_{\mathrm{edge}})$ into a 2-local Hamiltonian*
$$H = \frac{1}{2} H_{\mathrm{TN}} + \frac{1}{2} \mathbb{E}_{v \sim X(1)}[h_v]$$
*on $O(n)$ qudits of interaction degree $D$ and alphabet size $\Sigma$, such that:*
1. *(Degree and alphabet)*
   - *If $\varepsilon_{\mathrm{in}} \le (\ln n)^{-(2b+1.01)}$ (i.e., $\varepsilon_{\mathrm{out}} \le (\ln n)^{-(b+1.01)}$; Protocol A): $D, \log \Sigma = \mathrm{polylog}(n)$.*
   - *If $\varepsilon_{\mathrm{in}} \ge (\ln n)^{-(2b+1.01)}$ (Protocol B): $D, \log \Sigma = 2^{\mathrm{polyloglog}(n)}$.*
2. *(Completeness)* *If $\lambda_{\min}(H_{\mathrm{in}}) = 0$, then $\lambda_{\min}(H) \le 2^{-\mathrm{polylog}\,n}$ (specifically $\le 2^{-\frac{1}{2}(\ln n)^K}$ plus the $2^{-\mathrm{polylog}\,n}$ trace-distance error of Proposition 8.3).*
3. *(Combinatorial soundness)* *If $\lambda_{\min}(H_{\mathrm{in}}) \ge \varepsilon_{\mathrm{in}} M$, then every normalized state $|\psi\rangle$ violates (has nonzero trace against) terms of $H$ of total weight at least $\varepsilon_{\mathrm{out}}$ (in fact $\mathbb{E}_{i}[ \mathrm{Tr}(\Pi_i |\psi\rangle\langle\psi|) ] \ge \varepsilon_{\mathrm{out}}$).*

> **Scope note on the degree/alphabet transition.** In `2610.04952`, Proposition 5.6 item 1 (`d = O(1)`, `D, log Σ = polylog(n)`) requires corrupted-edge density $\mu \le 1/\log^{c+1} n$ where $c \ge b$ is the gap-amplification exponent, i.e., $\varepsilon_{\mathrm{out}} \le (\ln n)^{-(b+1)}$ (Theorem 9.3 item 1 writes $\varepsilon \lesssim 1/\log n$ as shorthand for this split). Our Protocol A covers $\varepsilon_{\mathrm{out}} \le (\ln n)^{-(b+1.01)}$, matching Proposition 5.6 item 1 up to $(\ln n)^{0.01}$ without using $A_\eta$. The narrow window $\varepsilon_{\mathrm{out}} \in ((\ln n)^{-(b+1.01)}, (\ln n)^{-1}]$ for fixed $b \ge 1$ is handled by Protocol B with $D, \log \Sigma = 2^{\mathrm{polyloglog}(n)}$ (note: if $b$ is allowed to be $< 1$, our proof gives $\varepsilon_{\mathrm{out}} \le (\ln n)^{-(b+1.01)}$ for every fixed $b > 0$, e.g. $b = 1/2$ gives $\varepsilon_{\mathrm{out}} \le (\ln n)^{-1.51}$). Closing $(\ln n)^{-(b+1.01)} < \varepsilon_{\mathrm{out}} \le (\ln n)^{-1}$ with $D, \log \Sigma = \mathrm{polylog}(n)$ for $b \ge 1$ would require improving Proposition 5.6 item 1 itself.

---

## 1. Exact Source-Paper Bottleneck and No-Go for Symmetric $\mathrm{NRep}(\gamma)$ at $\eta = 1/2$

In `2610.04952` (`.tmp/papers/PC-005135/2610.04952.txt`):
- Protocol 13 (lines 4798–4811) applies symmetric Bernoulli noise $\mathrm{NRep}(\gamma)$: $|0\rangle \mapsto \mathrm{Ber}(\gamma)^{\otimes d}$, $|1\rangle \mapsto \mathrm{Ber}(1-\gamma)^{\otimes d}$, purifying the flip string $x$ inside $\mathrm{Enc}_Q(|x\rangle)$.
- Protocol 14 (lines 4875–4895) applies $A_\eta = \sqrt{1-\eta}|1\rangle\langle 1| + \sqrt{\eta}|0\rangle\langle 0|$ to every measurement bit.
- Lemma 7.10, Eqs. (82)–(88) (lines 5461–5515) and **Remark 7.14** (lines 5753–5758) identify Eq. (88) as the **only** place where $A_\eta$ is used:
  $$\frac{\tilde{\Lambda}'_{g,\mathrm{low}}}{\tilde{\Lambda}'_{g,\mathrm{high}}} \le 2^{-r'' \varepsilon_{\mathrm{in}} M} \left(\Gamma^{0.98} \beta^{2.02 \varepsilon_0/\delta}\right)^{-c_{\mathrm{DL}} \varepsilon_{\mathrm{in}} M d}, \qquad \Gamma = \frac{(1-\gamma)(1-\eta)+\gamma\eta}{\gamma(1-\eta)+\eta(1-\gamma)}, \quad \beta = \frac{\gamma}{1-\gamma}.$$
  At $\eta = 1/2$, $\Gamma = 1$ and the tilting factor $\beta^{-2.02(\varepsilon_0/\delta) c_{\mathrm{DL}} \varepsilon_{\mathrm{in}} M d}$ can overwhelm $2^{-r'' \varepsilon_{\mathrm{in}} M}$.

The following lemma shows this is not merely a proof artifact for symmetric $\mathrm{NRep}(\gamma)$ in the low-gap regime.

**Lemma 1 (Failure of symmetric $\mathrm{NRep}(\gamma)$ at $\eta = 1/2$ in the low-gap regime).** *Consider Protocol 14 of `2610.04952` with $\eta = 1/2$, any $\gamma \in (0, 1/2)$, $d > 2/\varepsilon_0$ (with $d = O(1)$, so $C_{\max} = \mathrm{polylog}(n)$), and **any** family of single-vertex checks $0 \le h_v \le I$ acting on $M_v$ whose YES-case energy satisfies $\mathbb{E}_v \mathrm{Tr}(h_v |\Psi_0\rangle\langle\Psi_0|) \le 2^{-(\ln n)^K}$ ($K \ge 2$). Then for any $\varepsilon_{\mathrm{in}} = 1/\mathrm{poly}(n)$ (more generally, any $\varepsilon_{\mathrm{in}}$ with $\varepsilon_{\mathrm{in}} C_{\max}^2 = o((\ln n)^b)$), there exists a valid NO instance $H_{\mathrm{in}}$ with ground energy $\ge c_p \varepsilon_{\mathrm{in}} M$ ($c_p = 2\sin^2(\pi/8) = \frac{2-\sqrt{2}}{2} \approx 0.2929$), a valid input state $|\psi\rangle = |0^n\rangle$, and an adversarial edge-fault pattern $E$ with $\mu(E) = O(\varepsilon_{\mathrm{in}})$ (with $o'_j = 0$ postselection on one bad vertex per violated clique) such that*
$$\mathbb{E}_v \mathrm{Tr}(h_v |\Psi_{\mathrm{NO}}\rangle\langle\Psi_{\mathrm{NO}}|) \le 2 \cdot 2^{-(\ln n)^K} + O(\varepsilon_{\mathrm{in}}^2 C_{\max}^2) = o\!\big(\varepsilon_{\mathrm{in}} (\ln n)^b\big).$$

*Proof.* Construct $H_{\mathrm{in}}$ with $t = \lceil \varepsilon_{\mathrm{in}} M \rceil$ disjoint noncommuting single-qubit pairs $(|1\rangle\langle 1|_a, |-\rangle\langle -|_a)$ (each pair has minimum eigenvalue $2\sin^2(\pi/8) = \frac{2-\sqrt{2}}{2} \approx 0.2929$), and set all remaining $M - 2t$ terms to $|1\rangle\langle 1|$ on distinct remaining qubits (so $\lambda_{\min}(H_{\mathrm{in}}) \ge c_p t \ge c_p \varepsilon_{\mathrm{in}} M$). Assign the $t$ terms $|-\rangle\langle -|_a$ to $t$ cliques $C_1, \dots, C_t$ chosen independently and uniformly at random from $X(d)$.

On the input state $|\psi\rangle = |0^n\rangle$:
- Every $|1\rangle\langle 1|$ term deterministically yields measurement outcome $y = 0$ and leaves $|0\rangle$ unchanged.
- Each of the $t$ terms $|-\rangle\langle -|_a$ (measured after $|1\rangle\langle 1|_a$) independently yields $y_j = 0$ with probability $1/2$ and $y_j = 1$ with probability $1/2$.

For each $j \in [t]$, pick one vertex $v_j \in C_j$ uniformly at random and add **all $d - 1$ edges** incident to $v_j$ inside $C_j$ to $E$. Then:
- $\mu(E) \le \frac{t (d - 1)}{N \binom{d}{2}} = \frac{2t}{Nd} = O(\varepsilon_{\mathrm{in}})$.
- Provided $d > 2/\varepsilon_0$ (still $d = O(1)$), any clique $C_j$ meeting no other chosen clique's corrupted edges has $\mu(E_{C_j}) = \frac{d-1}{\binom{d}{2}} = \frac{2}{d} < \varepsilon_0$ (good) and $v_j \in W_{C_j}$ (since $\deg_{E_{C_j}}(v_j) = d - 1 > \delta d / 2$). Moreover, having all $d - 1$ edges incident to $v_j$ corrupted lets the adversary implement the local postselection $P_{\mathrm{post}}$ (normalized by $c_F = 2^{-t/2}$) applying $(I + Z_L)/2$ on the $Q$-block $B_{v_j}$ regardless of the code distance $\Delta_Z$. (The expected fraction of pairs $(j, j')$ with $j \neq j'$ whose cliques share an edge is at most $t \cdot d^2 C_{\max}/N = O(\varepsilon_{\mathrm{in}} C_{\max})$; let $\mathcal{B}_{\mathrm{ov}}$ be the event that a vertex $v$ hits an overlapping pair, contributing at most $O(\varepsilon_{\mathrm{in}}^2 C_{\max}^2)$ to $\mathbb{E}_v \mathrm{Tr}(h_v)$.)

On every non-overlapping $C_j$, the adversary's fault pattern (supported on $E$) applies the postselection $|0\rangle\langle 0|$ ($o'_j = 0$) **only** on the single measurement bit $(C_j, v_j)$ and leaves all other wires $(C, v_j)$ ($C \neq C_j$) untouched ($I$, preserving $p_0$). Because the noise bit $x_{j, u}$ is purified in $\mathrm{Enc}_Q(|x\rangle)$, the postselected conditional distribution of $y_j$ is
$$\Pr[y_j = 1 \mid o'_j = 0] = \frac{\frac{1}{2} \gamma}{\frac{1}{2}(1 - \gamma) + \frac{1}{2} \gamma} = \gamma.$$
Consequently, for each honest vertex $u \in C_j \setminus \{v_j\}$, the marginal distribution of its bit from $C_j$ is $p_1 = \mathrm{Ber}(2\gamma(1-\gamma))$; for the bad vertex $v_j$, its bit is $\delta_0$ (deterministic $0$). Every other clique contributes $p_0 = \mathrm{Ber}(\gamma)$ independently. For **every** $\gamma \in (0, 1/2)$ and **both** $z \in \{0, 1\}$:
- $\frac{p_1(1)}{p_0(1)} = 2(1-\gamma) \le 2$,
- $\frac{p_1(0)}{p_0(0)} = \frac{1 - 2\gamma + 2\gamma^2}{1 - \gamma} = 1 - \gamma + \frac{\gamma^2}{1-\gamma} \le 1 \le 2$ (since $\gamma < 1 - \gamma$),
- $\frac{\delta_0(0)}{p_0(0)} = \frac{1}{1-\gamma} \le 2$, and $\frac{\delta_0(1)}{p_0(1)} = 0 \le 2$.

Thus **both** $p_1 \le 2 p_0$ and $\delta_0 \le 2 p_0$ hold pointwise. For any vertex $v$ touching $k_v$ of the cliques $\{C_1, \dots, C_t\}$ (and not in $\mathcal{B}_{\mathrm{ov}}$):
- If $k_v = 0$, $\mathrm{Tr}(h_v \rho_v) = \mathrm{Tr}(h_v p_0^{\otimes |M_v|})$.
- If $k_v = 1$, $\rho_v \le 2 p_0^{\otimes |M_v|}$ entrywise, so $\mathrm{Tr}(h_v \rho_v) \le 2\,\mathrm{Tr}(h_v p_0^{\otimes |M_v|})$.
- If $k_v \ge 2$, $\mathrm{Tr}(h_v \rho_v) \le 1$.

Since $C_1, \dots, C_t$ are chosen uniformly at random (distinct) from $X(d)$ and each vertex lies in $C_{\max}/\ell = d N / |V|$ cliques,
$$\mathbb{E}[\Pr_v[k_v \ge 2]] \le \mathbb{E}_v\!\left[\binom{k_v}{2}\right] = \binom{t}{2} \frac{\frac{C_{\max}}{\ell}\left(\frac{C_{\max}}{\ell}-1\right)}{N(N-1)} \le \frac{1}{2} (\varepsilon_{\mathrm{in}} C_{\max})^2.$$
Moreover, for any fixed $v$ and any clique $C \in M_v$, the probability that $C$ is chosen as some $C_j$ and that some $C_{j'}$ ($j' \neq j$) shares a vertex with $C$ is at most $\frac{t}{N} \cdot \frac{(t-1) d C_{\max}/\ell}{N-1} \le d \varepsilon_{\mathrm{in}}^2 C_{\max}$; summing over the $C_{\max}/\ell$ cliques in $M_v$ yields $\mathbb{E}[\Pr_v[v \in \mathcal{B}_{\mathrm{ov}}]] \le d \varepsilon_{\mathrm{in}}^2 C_{\max}^2 = O(\varepsilon_{\mathrm{in}}^2 C_{\max}^2)$.

Fixing a realization of $(C_1, \dots, C_t)$ achieving at most twice the expected value of $\Pr_v[k_v \ge 2] + \Pr_v[v \in \mathcal{B}_{\mathrm{ov}}]$ (and placing the $t$ pairs on distinct qubits of $H_{\mathrm{in}}$ associated with the $t$ distinct cliques), we obtain
$$\mathbb{E}_v \mathrm{Tr}(h_v |\Psi_{\mathrm{NO}}\rangle\langle\Psi_{\mathrm{NO}}|) \le 2\,\mathbb{E}_v \mathrm{Tr}(h_v |\Psi_0\rangle\langle\Psi_0|) + O(\varepsilon_{\mathrm{in}}^2 C_{\max}^2) \le 2 \cdot 2^{-(\ln n)^K} + O(\varepsilon_{\mathrm{in}}^2 C_{\max}^2).$$
(Note: if the check is specifically the OR check $\Pi_v$ with any $\gamma \in (0, 1/2)$ and $K \ge 2$, then $2 \cdot 2^{-(\ln n)^K} + O(\varepsilon_{\mathrm{in}}^2 \mathrm{polylog}\,n) = o(\varepsilon_{\mathrm{in}} (\ln n)^b)$ whenever $\varepsilon_{\mathrm{in}} \in [2^{-\frac{1}{2}(\ln n)^K}, (\ln n)^{b - 2c_{\max} - 1}]$, covering all $\varepsilon_{\mathrm{in}} = 1/\mathrm{poly}(n)$.) $\square$

*(Remark: for Protocol 14's exact OR check $\Pi_v$, notice $\mathbb{E}_v \mathrm{Tr}(\Pi_v |\Psi_{\mathrm{NO}}\rangle\langle\Psi_{\mathrm{NO}}|) \le 2\gamma C_{\max}$ unconditionally for all $t$ and all $\varepsilon_{\mathrm{in}}$, regardless of $k_v \ge 2$!)*

---

## 2. Asymmetric Noisy Repetition Readout $\mathrm{ANRep}(\gamma_0, \alpha)$ (Protocol 13')

Fix positive integers $L, s$ and set dyadic parameters $\gamma_0 := 2^{-L}$ and $\alpha := 2^{-s}$, with $0 < \gamma_0 < \alpha \le 1/2$. Define the ideal classical readout channel
$$\mathrm{ANRep}(\gamma_0, \alpha) : \quad |0\rangle \mapsto \big((1-\gamma_0)|0\rangle\langle 0| + \gamma_0 |1\rangle\langle 1|\big)^{\otimes d}, \qquad |1\rangle \mapsto \big((1-\alpha)|0\rangle\langle 0| + \alpha |1\rangle\langle 1|\big)^{\otimes d}.$$

**Protocol 13' (Strictly unitary/CPTP $\mathrm{ANRep}(\gamma_0, \alpha)$ readout on a $d$-clique $D_i$).**
- **Input:** A distributed $Q$-codeblock $B_0 = \mathrm{Enc}_Q(|y\rangle)$ jointly held by the $d$ players in $D_i$ (the measurement output wire of gate $G_{i,t}$, promised to be a Pauli $\beta d$-deviation of $\mathrm{Enc}_Q(|y\rangle)$ with $\beta \le \beta_{\mathrm{out}}^*(\delta)$).
- **Step 1 (Logical copy inside $Q$):** Run Steps 1–2 of Protocol 10 (`2610.04952`, Lemma 4.16) on $B_0$ to prepare $d$ blocks $Y_1, \dots, Y_d$, each a $t_{\mathrm{es}}$-deviation of $\mathrm{Enc}_Q(|y\rangle)$ with $t_{\mathrm{es}} = T_{\mathrm{es}} \sqrt{\varepsilon_0}\, d \le \delta d / 4$.
- **Step 2 (Exact dyadic asymmetric purification via zero-error MPC):** For each $j \in [d]$ in parallel, let $V_{\gamma_0, \alpha}$ be the unitary circuit acting on one logical input $|y\rangle$ and clean $|0\rangle$ ancillas that implements:
  $$V_{\gamma_0, \alpha} |y\rangle |0^L\rangle |0^s\rangle |0\rangle_x |0\rangle_z |0\rangle_{\mathrm{out}} = |y\rangle \frac{1}{2^{(L+s)/2}} \sum_{\substack{u \in \{0,1\}^L \\ v \in \{0,1\}^s}} |u\rangle |v\rangle |x(u)\rangle |z(v)\rangle |f(y, x(u), z(v))\rangle,$$
  where:
  - $u$ and $v$ are prepared in $|+\rangle^{\otimes L}$ and $|+\rangle^{\otimes s}$ via $L + s$ Hadamards;
  - $x(u) = \bigwedge_{\ell=1}^L u_\ell$ ($\Pr_u[x(u)=1] = 2^{-L} = \gamma_0$) and $z(v) = \bigwedge_{\ell=1}^s v_\ell$ ($\Pr_v[z(v)=1] = 2^{-s} = \alpha$) are computed using $L - 1$ and $s - 1$ Toffoli gates (with clean ancillas uncomputed afterward so they return to $|0\rangle$);
  - $f(y, x, z) = (1 - y) x \oplus y z$ is computed into $|0\rangle_{\mathrm{out}}$ via two Toffoli gates ($\mathrm{CCNOT}(\neg y, x, \mathrm{out})$ and $\mathrm{CCNOT}(y, z, \mathrm{out})$), leaving $|y, u, v, x, z\rangle$ unchanged.

  Since Toffoli $= (I \otimes I \otimes H)\,\mathrm{CCZ}\,(I \otimes I \otimes H)$, $V_{\gamma_0, \alpha}$ consists of $T = O(L + s)$ gates from the universal gate set $\{\mathcal{G}, \mathrm{Init}\}$ of Theorem 4.15 of `2610.04952`. Run the zero-error MPC protocol of Theorem 4.15 on $(Y_j, |0\rangle^{\otimes O(L+s)})$ (with error threshold $\varepsilon_0$ chosen below), and then run Protocol 3 (error suppression, Proposition 4.5) once on each resulting block $\mathrm{out}_j$.
- **Step 3 (Local unencoding to players):** For each $j \in [d]$, all players send their physical qubit of $\mathrm{out}_j$ along their edge in $D_i$ to player $j$, who applies the reversible decoding unitary $U_Q$ (Definition 3.13 of `2610.04952`) to extract the single qubit $\mathrm{out}_j$ (keeping the syndrome register as ancilla garbage).

*(No filter $A_\eta$ is applied: $\eta = 1/2$, $A_{1/2} = \frac{1}{\sqrt{2}} I$. All operations by honest players are unitary/CPTP.)*

### Fault Tolerance and Decoherence of Protocol 13'

Choose $\varepsilon_0$ (as in Eq. (63) of `2610.04952`, still $\varepsilon_0 = \mathrm{poly}(\delta)$) to satisfy:
$$\varepsilon_0 \le \min\!\left\{\varepsilon_{\mathrm{comp}}^*,\, \varepsilon_{\mathrm{out}}^*,\, \beta_{\mathrm{route}},\, \left(\frac{c_{\mathrm{es}}(\delta)}{4 c_{\mathrm{comp}}}\right)^2,\, \left(\frac{\delta}{4 c_{\mathrm{comp}}}\right)^2,\, \left(\frac{\delta}{4 T_{\mathrm{es}}}\right)^2,\, \frac{\delta}{10}\right\},$$
where $\beta_{\mathrm{route}}$ is the routing bad-clique threshold from Proposition 5.6 (note $c_{\mathrm{es}}(\delta)/4 = \beta_{\mathrm{out}}^*(\delta)$ in Lemma 4.16). Let $W_i(E) := \{v \in D_i : \deg_{E_i}(v) > \delta d / 2\}$ (Definition 7.7 of `2610.04952`).

- **Noiseless output (analogue of Claim 7.1):** Letting $r = (u, v) \in (\{0,1\}^{L+s})^{Md}$ with uniform distribution $p(r) = 2^{-Md(L+s)}$ (completely **independent of $y$**!), on input $\mathrm{Enc}_Q(|\psi\rangle)$ with $C|\psi\rangle = \sum_y \alpha_y |y\rangle |\xi_y\rangle$, the protocol outputs
  $$\sum_{y \in \{0,1\}^M} \alpha_y \sum_{r} \sqrt{p(r)}\; |f(y, r)\rangle_{\mathrm{meas}} \otimes \mathrm{Enc}_Q\!\big(|y\rangle |r\rangle |x(r)\rangle |z(r)\rangle\big) \otimes |\xi_y\rangle \otimes |\mathrm{rest}\rangle,$$
  where $f(y, r)_j = f(y_{i(j)}, x(u_j), z(v_j))$ and $i(j) \in [N] \times [\ell]$ is the measurement wire corresponding to physical bit $j$.
- **Fault tolerance (analogue of Proposition 7.8):** On any good clique $D_i$ ($\mu(E_i) < \varepsilon_0$) outside the lightcone $\mathrm{LC}(L_1, \dots, L_\ell)$:
  1. By Theorem 4.15 (note $\varepsilon_{\mathrm{comp}}^*, c_{\mathrm{comp}}$ are **independent** of the gate count $T$ and output block count $k'$ — verified verbatim at lines 3022–3048 of `2610.04952.txt`), every output $Q$-codeblock of $V_{\gamma_0, \alpha}$ ($Y_j, u_j, v_j, x_j, z_j$) is a Pauli $\tau d$-deviation with $\tau \le c_{\mathrm{comp}}\sqrt{\varepsilon_0} \le \delta / 4 < \delta / 2$. Including corrupted vertices $v \in S_V \cap D_i$ acting on local $u_j, v_j, x_j, z_j$ after Step 2 ($|S_V \cap D_i| \le \mu(E_i) d < \varepsilon_0 d$), the total block error weight is at most $(c_{\mathrm{comp}}\sqrt{\varepsilon_0} + \varepsilon_0) d \le (\frac{1}{4} + \frac{1}{10})\delta d = 0.35\,\delta d < \delta d / 2$.
  2. By Proposition 4.5, after Protocol 3 each $\mathrm{out}_j$ block is a $t_{\mathrm{es}}$-deviation with $t_{\mathrm{es}} = T_{\mathrm{es}} \sqrt{\varepsilon_0}\, d \le \delta d / 4$. During Step 3, any good player $j \notin W_i(E)$ receives at most $t_{\mathrm{es}} + \deg_{E_i}(j) \le \frac{3}{4}\delta d < \delta d$ corrupted qubits on $\mathrm{out}_j$, so $U_Q$ recovers the exact qubit $|f(y_{i(j)}, x(u_j), z(v_j))\rangle$. Hence the Pauli error on the measurement register of $D_i$ is supported strictly inside $W_i(E)$.
- **Work complexity per vertex:** Each clique runs $d$ calls of Theorem 4.15 with $T = O(L + s)$ gates, using $\mathrm{poly}(d) \cdot O(L + s)$ qubits per player per clique. Across at most $C_{\max} = (1/\lambda)^{O(d^2)}$ cliques per vertex, the total protocol size per vertex is $m = m_0 + O(C_{\max} d (L + s) \mathrm{poly}(d))$. For $d = O(1)$, $\lambda = (\ln n)^{-c}$, $L = \lceil (\ln n)^K \rceil$, $s = O(\ln\ln n)$, this remains $m = \mathrm{polylog}(n)$, so $\log \Sigma = O(m) = \mathrm{polylog}(n)$.
- **Analogues of Claims 7.11–7.13 (at $\eta = 1/2$, no $A_\eta$):**
  - *Claim 7.11':* Because every $Q$-codeblock in $G$ has error weight $\le 0.35\,\delta d < \delta d / 2$ (hence $\mathrm{wt}(E'_{G,q}{}^\dagger E_{G,q}) \le 0.70\,\delta d < \delta d$), the inner product $\langle y'_G, r'_G, x', z' | E'_G{}^\dagger E_G | y_G, r_G, x, z \rangle$ factorizes across individual codeblocks and vanishes unless $(y'_G, r'_G) = (y_G, r_G)$ and $E'_G \equiv E_G$ modulo stabilizers (by Knill–Laflamme). Since $o'_G = f(y_G, r_G)_{W_G}$ is uniquely determined by $(y_G, r_G)$, there are no cross terms between distinct $g = (o, o'_G, E_G)$:
    $$P(z) = \sum_{g = (o, o'_G, E_G)} \big\| \langle z | \Psi_g \rangle \big\|^2.$$
    *(In particular, even coherent non-unitary operators $M = \sum_{o, o'} m_{o, o'} |o\rangle\langle o'|$ acting on $W_G$ decohere to an incoherent convex combination weighted by $|m_{o, o'}|^2$.)*
  - *Claim 7.12':* Because $p(r_B)$ and $p(r_G)$ are uniform and **completely independent of $y_B, y_G$**, factoring out $G$-registers leaves an uncorrupted $\mathrm{Enc}_Q(|r_G, x(r_G), z(r_G)\rangle)$ whose norm is independent of $r_G$, and distinct $(y_G, r_G)$ yield orthogonal states $|Y_{g, y_G, r_G}\rangle$:
    $$|\Phi_g\rangle = \sum_{y_G \in \{0,1\}^G} \sum_{r_G} \sqrt{p(r_G)}\, \Lambda_{g, y_G} |f(y_G, r_G)\rangle \otimes |Y_{g, y_G, r_G}\rangle,$$
    with $|\Lambda_{g, y_G}|^2 = \|\langle y_G | \chi_g \rangle\|^2$, where $|\chi_g\rangle = \sum_{o'_B, E_{Bw}} O_{o'_B, E_{Bw}} U |\psi_{o'_B, E_{Bw}}\rangle$. Here $U$ is the depth-$\ell$ unitary sequential measurement circuit (extended by $I$ on spectator registers $R'$ containing $r_B, x(r_B), z(r_B), \mathrm{rest}'$), and each linear operator $O_{o'_B, E_{Bw}}$ acts **only** on $y_B$ and the data qubits $F$ touched by bad cliques (plus $R'$).
    To verify the Robust Detectability Lemma applies to $|\chi_g\rangle$ with zero norm assumptions on $O_{o'_B, E_{Bw}}$: if $|\chi_g\rangle = 0$ the term drops out of $P(z)$; otherwise write $|\chi_g\rangle / \||\chi_g\rangle\| = U(|\Phi\rangle_{S, K_A, R'} \otimes |0\rangle_{A \setminus K_A})$, where $K_A$ is the set of input ancillas in the backward lightcone of $y_B \cup F$ ($|K_A| \le \beta_{\mathrm{back}} |y_B \cup F| = O(|B|)$). Setting $\rho' := \mathrm{Tr}_{K_A, R'}(|\Phi\rangle\langle\Phi|) \otimes |0\rangle\langle 0|_A$ (a valid normalized state on $S$ with all ancillas in $|0\rangle$), Lemma A.7 guarantees $y_G$ has the same marginal as on $C(\rho')$ outside the forward lightcone $B_{\mathrm{forw}}$ of $K_A$ ($|B_{\mathrm{forw}}| \le \beta_{\mathrm{forw}} |K_A| = O(|B|)$). Provided $|B| + |B_{\mathrm{forw}}| \le \frac{\varepsilon_{\mathrm{in}} M}{2r'}$ (ensured by $|B|/M \le c_B \varepsilon_{\mathrm{in}}$ with $c_B := \frac{1}{2r' C_B}$), setting $t_2 := c_{\mathrm{DL}} \varepsilon_{\mathrm{in}} M$ with $c_{\mathrm{DL}} := 1/r'$ and $t_1 := c' \varepsilon_{\mathrm{in}} M$ ($0 < c' \le c_{\mathrm{DL}}$) and invoking Lemma A.5 / Lemma A.9 (lines 8245–8306 of `2610.04952.txt`) yields:
    $$\Pr_{\chi_g}\!\big[|y_G| < c_{\mathrm{DL}} \varepsilon_{\mathrm{in}} M\big] \le \Pr_{C(\rho')}\!\left[|y| \le \frac{3 \varepsilon_{\mathrm{in}} M}{2 r'}\right] \le \begin{cases} \frac{1}{1 + \kappa \varepsilon_{\mathrm{in}} M} & \text{if } \varepsilon_{\mathrm{in}} M < 2r'/3, \\ 2^{-r'' \varepsilon_{\mathrm{in}} M} & \text{if } \varepsilon_{\mathrm{in}} M \ge 2r'/3, \end{cases}$$
    where $r', r'', \kappa > 0$ are constants depending **only** on $(k, D_{\mathrm{in}}, \mathfrak{h})$ (Assumption 9.1), independent of $n, \varepsilon_{\mathrm{in}}, d, \lambda, \gamma_0, \alpha$.
    *(Note: we split at $2r'/3$ rather than $r'/2$, halving $r''$ if needed, to avoid the floor slip $\lfloor 3x/(2r')\rfloor = 0$ on $x \in (r'/2, 2r'/3)$ in `2610.04952` Lemma A.9: for $\varepsilon_{\mathrm{in}} M < 2r'/3$, $t_2 + |B| + |B_{\mathrm{forw}}| \le \frac{3\varepsilon_{\mathrm{in}}M}{2r'} < 1$, so $\{|y| \le 3\varepsilon_{\mathrm{in}}M/(2r')\} = \{y = 0^M\}$ and $|y_G| < 1 \iff y_G = 0^G$, whereas for $\varepsilon_{\mathrm{in}}M \ge 2r'/3$, $\lfloor 3\varepsilon_{\mathrm{in}}M/(2r')\rfloor \ge 1$.)*
  - *Claim 7.13':* Projecting $|\Phi_g\rangle$ onto $|z\rangle\langle z|_{W^c}$ and $|o\rangle\langle o'_G|_{W_G}$ (with $\eta = 1/2$, no $A_\eta$) and summing over $r_G$ incoherently (using orthogonality of $|Y_{g, y_G, r_G}\rangle$) yields the exact formula
    $$\big\|\langle z | \Psi_g \rangle\big\|^2 = \sum_{y_G \in \{0,1\}^G} P_{y_G, W^c}(z) \cdot W_g(y_G) \cdot |\Lambda_{g, y_G}|^2,$$
    where
    $$P_{y_G, W^c}(z) := \prod_{j \in W^c} p_{y_{G, i(j)}}(z_j), \qquad W_g(y_G) := \prod_{j \in W_G} p_{y_{G, i(j)}}(o'_j),$$
    with $p_0 = \mathrm{Ber}(\gamma_0)$ and $p_1 = \mathrm{Ber}(\alpha)$.

---

## 3. Core Technical Lemmas

### Lemma 2 (Global Bad-Vertex Count and Filter-Free Asymmetric Tilt Bound)

*Let $E \subseteq X(2)$ be any corrupted edge set with measure $\mu(E)$, and let $G \subseteq [N] \times [\ell]$ be any set of good measurement wires (each clique $D_i$ in $G$ has $\mu(E_i) < \varepsilon_0$). Then:*
1. *(Global count)* $|W_G| = \sum_{(i,t) \in G} |W_i| \le \frac{2(d-1)}{\delta}\,\mu(E)\,M$.
2. *(Tilt bound)* *For any $0 < \gamma_0 = 2^{-L} < \alpha = 2^{-s} \le 1/2$, any $g = (o, o'_G, E_G)$, any $y_G, y'_G \in \{0,1\}^G$ with $|y'_G| < k$,*
   $$\frac{W_g(y'_G)}{W_g(y_G)} \le \left(\frac{\alpha}{\gamma_0}\right)^{d(k-1)} (1 - \alpha)^{-|W_G|} \le 2^{(L - s) d k + \frac{4 d \alpha}{\delta \ln 2} \mu(E) M}.$$
3. *(Parameter choice)* *Suppose $\mu(E) \le C_{\mathrm{err}} \varepsilon_{\mathrm{in}} (\ln n)^b$. Choose $\alpha = 2^{-s}$ satisfying*
   $$\alpha \le \frac{r'' \delta \ln 2}{16 d C_{\mathrm{err}} (\ln n)^b}, \qquad \text{and} \qquad k := \max\!\left(1,\, \left\lfloor \frac{r'' \varepsilon_{\mathrm{in}} M}{4 d L} \right\rfloor\right).$$
   *Then the normalized tilted distribution $q_g(y_G) \propto W_g(y_G) |\Lambda_{g, y_G}|^2$ satisfies:*
   - *If $\varepsilon_{\mathrm{in}} M \ge \max(2r'/3, 2/r'')$:* $\Pr_{y_G \sim q_g}[|y_G| \ge k] \ge \frac{1}{2}$.
   - *If $\varepsilon_{\mathrm{in}} M < \max(2r'/3, 2/r'')$ (so $k = 1$ for sufficiently large $n$):* $\Pr_{y_G \sim q_g}[|y_G| \ge 1] \ge c_0 \min(1, \varepsilon_{\mathrm{in}} M)$ *for a constant $c_0 = c_0(r', r'', \kappa) > 0$ independent of $n, \varepsilon_{\mathrm{in}}, d, L$.*

*Proof.*
1. Inside each clique $D_i$, every $v \in W_i$ has $\deg_{E_i}(v) > \delta d/2$, so
   $$|W_i| \cdot \frac{\delta d}{2} \le \sum_{v \in D_i} \deg_{E_i}(v) = 2 |E_i| = d(d-1)\mu(E_i) \implies |W_i| \le \frac{2(d-1)}{\delta}\mu(E_i).$$
   Since $M = \ell N$ and $\mu(E) = \mathbb{E}_{D \sim \mu_d}[\mu(E|_D)] = \frac{1}{N} \sum_{i=1}^N \mu(E_i)$ (Definition 3.1 of `2610.04952`),
   $$|W_G| \le \ell \sum_{i=1}^N |W_i| \le \frac{2(d-1)}{\delta} \ell N \mu(E) = \frac{2(d-1)}{\delta}\,\mu(E)\,M.$$
2. Factor out $W_g(0^G) = \prod_{j \in W_G} p_0(o'_j) > 0$:
   $$\frac{W_g(y)}{W_g(0^G)} = \left(\frac{1-\alpha}{1-\gamma_0}\right)^{|\{j \in W_G : o'_j = 0,\, \mathrm{Rep}(y)_j = 1\}|} \left(\frac{\alpha}{\gamma_0}\right)^{|\{j \in W_G : o'_j = 1,\, \mathrm{Rep}(y)_j = 1\}|}.$$
   Since $0 < \gamma_0 < \alpha \le 1/2$, we have $\frac{1-\alpha}{1-\gamma_0} \in (1-\alpha, 1)$ and $\frac{\alpha}{\gamma_0} = 2^{L-s} > 1$. For any $y_G$, dropping the second ($\ge 1$) factor gives $W_g(y_G)/W_g(0^G) \ge (1-\alpha)^{|W_G|}$. For any $y'_G$ with $|y'_G| < k$, dropping the first ($\le 1$) factor and using $|\mathrm{Rep}(y'_G)_{W_G}| \le d |y'_G| < dk$ gives $W_g(y'_G)/W_g(0^G) \le 2^{(L-s)dk}$. Dividing and applying $(1-\alpha)^{-1} \le e^{2\alpha} = 2^{(2/\ln 2)\alpha}$ (valid for $0 < \alpha \le 1/2$) together with item 1 gives item 2.
3. Let $x := \varepsilon_{\mathrm{in}} M$. With our choice of $\alpha$, the second exponent satisfies $\frac{4 d \alpha}{\delta \ln 2} \mu(E) M \le \frac{r''}{4} x$.
   - *Subcase 3a ($x \ge \frac{4dL}{r''}$):* Then $k = \lfloor \frac{r'' x}{4dL} \rfloor \le \frac{r'' x}{4dL} < c_{\mathrm{DL}} x$ (for large $n$, since $L = \lceil (\ln n)^K \rceil \to \infty$), and $(L-s)dk < Ldk \le \frac{r''}{4} x$. Hence $W_g(y'_G)/W_g(y_G) \le 2^{r'' x / 2}$ for all $|y'_G| < k$ and $|y_G| \ge c_{\mathrm{DL}} x$. Since $x \ge \frac{4dL}{r''} \ge \max(2r'/3, 2/r'')$ for large $n$, Claim 7.12' gives $\Lambda_{\mathrm{low}, k} / \Lambda_{\mathrm{high}} \le \frac{2^{-r'' x}}{1 - 2^{-r'' x}} \le 2 \cdot 2^{-r'' x}$. Thus
     $$\frac{\tilde{\Lambda}_{\mathrm{low}, k}}{\tilde{\Lambda}_{\mathrm{high}}} \le 2 \cdot 2^{-r'' x} \cdot 2^{r'' x / 2} = 2 \cdot 2^{-r'' x / 2} \le 1,$$
     giving $\Pr_{q_g}[|y_G| \ge k] \ge \frac{\tilde{\Lambda}_{\mathrm{high}}}{\tilde{\Lambda}_{\mathrm{high}} + \tilde{\Lambda}_{\mathrm{low}, k}} \ge \frac{1}{2}$.
   - *Subcase 3b ($x < \frac{4dL}{r''}$):* Then $k = 1$, so the only string with $|y'_G| < k$ is $y'_G = 0^G$, which has $|\mathrm{Rep}(0^G)_{W_G}| = 0$ and thus **zero** $o'_j = 1$ boost: $W_g(0^G)/W_g(y_G) \le 2^{r'' x / 4}$ for all $y_G$. Let $p_{\mathrm{high}} := \Lambda_{\mathrm{high}} / \|\chi_g\|^2$.
     - If $x \ge \max(2r'/3, 2/r'')$, then $p_{\mathrm{high}} \ge 1 - 2^{-r'' x} \ge 3/4$ and $\Lambda_0 / \Lambda_{\mathrm{high}} \le \frac{4}{3} 2^{-r'' x}$, so $\tilde{\Lambda}_0 / \tilde{\Lambda}_{\mathrm{high}} \le \frac{4}{3} 2^{-3 r'' x / 4} < 1$, giving $\Pr_{q_g}[|y_G| \ge 1] \ge 1/2$.
     - If $2r'/3 \le x < 2/r''$, then $p_{\mathrm{high}} \ge 1 - 2^{-r'' x} \ge 1 - 2^{-2r'' r'/3} > 0$, and $2^{r'' x / 4} \le 2^{1/2} = \sqrt{2}$, so $\Pr_{q_g}[|y_G| \ge 1] \ge \frac{p_{\mathrm{high}}}{p_{\mathrm{high}} + \sqrt{2}(1 - p_{\mathrm{high}})} = \Omega(1)$.
     - If $x < 2r'/3$, then $p_{\mathrm{high}} \ge \frac{\kappa x}{1 + \kappa x}$ and $2^{r'' x / 4} \le 2^{r'' r'/6}$, so $\Pr_{q_g}[|y_G| \ge 1] \ge \frac{\kappa x}{\kappa x + 2^{r'' r'/6}} = \Omega(x) = \Omega(\varepsilon_{\mathrm{in}} M)$. $\square$

*(Notice how cleanly Subcase 3b handles even $\varepsilon_{\mathrm{in}} = 1/n^{100}$: the factor $\varepsilon_{\mathrm{in}} M$ in $\Pr[|y_G| \ge 1]$ multiplies $\mu(S) \ge 1/M$, so $M$ and $1/M$ cancel identically!)*

### Lemma 3 ($k$-Tuple Vertex Concentration on a $d$-Partite $\lambda$-HDX)

*Let $X$ be a $d$-partite $\lambda$-one-sided local spectral expander (`2610.04952`, Definition 3.3), and let $s$ be an upper bound on the second largest singular value $\sigma_2(B_{I; i, j})$ of every induced bipartite link graph $(X_{I, i}(1), X_{I, j}(1))$ ($|I| \le d - 2$, $i \neq j \in [d] \setminus \mathrm{col}(I)$) normalized in $L^2(\mu_{I, 1|i}) \to L^2(\mu_{I, 1|j})$. Then:*
1. $s \le (d - 1)\lambda$ *from Definition 3.3 alone (and for the LSV complex of `2407.12762`, Theorem D.2 item 5, directly $s \le 2/\sqrt{q}$).*
2. *For any $T \subseteq X(1)$ with color densities $p_i := \mu_{1|X_i}(T \cap X_i(1))$, total density $p := \mu_1(T) = \frac{1}{d}\sum_{i=1}^d p_i$, and any $k$-subset of colors $S = \{i_1, \dots, i_k\} \subseteq [d]$ ($2 \le k \le d$),*
   $$\Pr_{C \sim \mu_d}[C_S \subseteq T] \le \prod_{j=1}^k p_{i_j} + \frac{k(k-1)}{4}\, s.$$
3. *Consequently,*
   $$\Pr_{C \sim \mu_d}[|C \cap T| \ge k] \le \binom{d}{k}\!\left((d p)^k + \frac{k(k-1)}{4}\, s\right).$$

*Proof.*
1. Fix any link $X_I$ with $d' := d - |I| \ge 2$ remaining colors and any distinct remaining colors $i, j$. Note each remaining color has marginal weight $1/d'$ in $\mu_{I, 1}$, and $\{i, j\}$ has weight $1/\binom{d'}{2} = \frac{2}{d'(d'-1)}$ in $\mu_{I, 2}$. Let $u \in L^2(X_{I, i}, \mu_{I, 1|i})$ and $w \in L^2(X_{I, j}, \mu_{I, 1|j})$ be unit vectors orthogonal to $\mathbf{1}$ attaining $\langle u, B_{I; i, j} w \rangle = \sigma_2(B_{I; i, j})$. Define $f : X_I(1) \to \mathbb{R}$ equal to $u$ on $X_{I, i}$, $w$ on $X_{I, j}$, and $0$ elsewhere. Then $\langle f, \mathbf{1} \rangle = 0$, $\|f\|_2^2 = 2/d'$, and $\langle f, A_{X_I} f \rangle = \frac{2}{d'(d'-1)} \langle u, B_{I; i, j} w \rangle$. Since $\lambda_2(A_{X_I}) \le \lambda$, we obtain $\sigma_2(B_{I; i, j}) \le (d' - 1)\lambda \le (d - 1)\lambda$.
2. Induct on $k$. For $k = 1$, $\Pr[v_{i_1} \in T] = p_{i_1}$ (error constant $C_1 = 0$). For $k \ge 2$, condition on $v := v_{i_1} \sim \mu_{1|i_1}$. Applying the inductive hypothesis inside the link $X_v$ to the remaining $k - 1$ colors gives
   $$\Pr[C_S \subseteq T] \le \mathbb{E}_v\!\left[\mathbf{1}_{T_{i_1}}(v) \prod_{j=2}^k g_j(v)\right] + p_{i_1} C_{k-1} s,$$
   where $g_j(v) := (B_{i_1, i_j} \mathbf{1}_{T_{i_j}})(v) \in [0, 1]$ satisfies $\mathbb{E}_v[g_j(v)] = p_{i_j}$. Write $g_j = p_{i_j} + h_j$, where $h_j := B_{i_1, i_j}(\mathbf{1}_{T_{i_j}} - p_{i_j}\mathbf{1})$. Since $\mathbf{1}_{T_{i_j}} - p_{i_j}\mathbf{1} \perp \mathbf{1}$ and $\sigma_2(B_{i_1, i_j}) \le s$,
   $$\|h_j\|_2 \le s \|\mathbf{1}_{T_{i_j}} - p_{i_j}\mathbf{1}\|_2 = s\sqrt{p_{i_j}(1 - p_{i_j})} \le \frac{s}{2}.$$
   Telescoping $\prod_{j=2}^k g_j - \prod_{j=2}^k p_{i_j} = \sum_{r=2}^k (\prod_{j=2}^{r-1} g_j)\, h_r\, (\prod_{j=r+1}^k p_{i_j})$ and using $0 \le \mathbf{1}_{T_{i_1}}, g_j, p_{i_j} \le 1$ together with Cauchy–Schwarz gives
   $$\mathbb{E}_v\!\left[\mathbf{1}_{T_{i_1}} \prod_{j=2}^k g_j\right] \le \prod_{j=1}^k p_{i_j} + \sum_{r=2}^k \mathbb{E}[|h_r|] \le \prod_{j=1}^k p_{i_j} + \sum_{r=2}^k \|h_r\|_2 \le \prod_{j=1}^k p_{i_j} + \frac{k-1}{2}\, s.$$
   Since $p_{i_1} \le 1$, we get $C_k = C_{k-1} + \frac{k-1}{2} = \frac{k(k-1)}{4}$.
3. Follows by a union bound over all $\binom{d}{k}$ subsets $S \subseteq [d]$ of size $k$ and $p_i \le \sum_{j=1}^d p_j = d p$. $\square$

---

## 4. Proof of Theorem 1: Protocol A (Low-Gap Regime, $\varepsilon_{\mathrm{in}} \le (\ln n)^{-(2b+1.01)}$)

Fix $b \ge 1$ and $K \ge 2$. Set:
- $k_0 := \lceil 100(K + 2b + 2) \rceil = O(1)$, and $d := \max(d_0, 2 k_0) = O(1)$ (where $d_0$ is from Proposition 5.6 item 1 of `2610.04952`, and $d$ is large enough that $1/4 - O(1/d) \ge 1/8$ in Lemma 3.10).
- Choose HDX parameter $q = \Theta((\ln n)^{2c})$ with $c := 2K + 4b + 10$ in Theorem 3.4 of `2610.04952` (`2407.12762`, Theorem D.2), giving $\lambda \le 1/\sqrt{q} = O((\ln n)^{-c})$ and $s \le 2/\sqrt{q} = O((\ln n)^{-c})$.
- Let $\delta = \delta(d) = \Theta(1)$ and $\varepsilon_0 = \varepsilon_0(d) = \Theta(1)$ satisfy Eq. (63) and Section 2 above (note $\varepsilon_0 \le \delta / 10$, so $2\varepsilon_0/\delta \le 1/5 < 1/2$).
- Let $C_{\mathrm{err}} = 2 c_{\mathrm{TN}} (2 + 1/c_{\mathrm{code}}) = O(1)$ be the constant converting a $2\varepsilon_{\mathrm{out}}$-combinatorial state of $H_{\mathrm{TN}}$ (via Proposition 8.3 and unweighting, lines 7350–7361 of `2610.04952.txt`) into edge corruption $\mu(E) \le C_{\mathrm{err}} \varepsilon_{\mathrm{out}} = C_{\mathrm{err}} \varepsilon_{\mathrm{in}} (\ln n)^b$.
- Set $L := \lceil (\ln n)^K \rceil$ ($\gamma_0 = 2^{-L}$) and $s_\alpha := \lceil \log_2\!\big(\frac{16 d C_{\mathrm{err}} (\ln n)^b}{r'' \delta \ln 2}\big) \rceil = O(\ln\ln n)$ ($\alpha = 2^{-s_\alpha} = \Theta((\ln n)^{-b})$).
- Run **Protocol 13' ($\mathrm{ANRep}(\gamma_0, \alpha)$)** with $\eta = 1/2$, compile via the unmodified **Section 8.2** tensor-network map $H_{\mathrm{TN}}(P, \delta_{\mathrm{vertex}}, \delta_{\mathrm{edge}})$, and use the **vertex OR check** $\Pi_v$ (Definition 7.2 of `2610.04952`):
  $$H = \frac{1}{2} H_{\mathrm{TN}} + \frac{1}{2} \mathbb{E}_{v \sim X(1)}[\Pi_v].$$

**Degree, alphabet, and runtime:** $C_{\max} = q^{O(d^2)} = \mathrm{polylog}(n)$, so $D = \mathrm{polylog}(n)$ and $m = O(C_{\max} d (L + s_\alpha) \mathrm{poly}(d)) = \mathrm{polylog}(n)$, giving $\log \Sigma = O(m) = \mathrm{polylog}(n)$. Qudit count is $|V| = O(n)$. Construction runs in $\mathrm{poly}(n)$ time (Theorem 3.4, Proposition 5.6, Theorem 4.15 with $T = O(L + s_\alpha)$ gates).

**Completeness:** For a zero-energy ground state $|\xi_0\rangle$ of $H_{\mathrm{in}}$, the ground state $|\Psi_{P, \xi_0}\rangle$ of $H_{\mathrm{TN}}$ has energy $0$ on $H_{\mathrm{TN}}$ and reduced state on the measurement register $e^{-\mathrm{polylog}(m, |V|)} = 2^{-\mathrm{polylog}\,n}$-close in trace distance to $|\Psi_0\rangle$ (Proposition 8.3 with $\varepsilon = 0$). On $|\Psi_0\rangle$, all measurement bits are i.i.d. $\mathrm{Ber}(\gamma_0)$, so by a union bound,
$$\mathbb{E}_v \mathrm{Tr}(\Pi_v |\Psi_0\rangle\langle\Psi_0|) \le \gamma_0 C_{\max} = 2^{-\lceil (\ln n)^K \rceil} \cdot \mathrm{polylog}(n) \le 2^{-\frac{1}{2}(\ln n)^K}.$$
Hence $\lambda_{\min}(H) \le 2^{-\mathrm{polylog}\,n}$.

**Soundness:** Suppose for contradiction that a normalized state $|\psi\rangle$ violates terms of $H$ of total weight strictly less than $\varepsilon_{\mathrm{out}} := \varepsilon_{\mathrm{in}} (\ln n)^b$. Then $|\psi\rangle$ is a $2\varepsilon_{\mathrm{out}}$-combinatorial state of $H_{\mathrm{TN}}$ and satisfies $\mathbb{E}_v \mathrm{Tr}(\Pi_v |\psi\rangle\langle\psi|) \le \Pr_v[\mathrm{Tr}(\Pi_v |\psi\rangle\langle\psi|) > 0] < 2\varepsilon_{\mathrm{out}}$. (Note that if $2\varepsilon_{\mathrm{out}} < 1/(2|V|)$, then $|\psi\rangle$ violates $0$ terms of $H_{\mathrm{TN}}$, so Proposition 8.3 applies at $\varepsilon = 0$ with $E = \emptyset$ and $\mu(E) = 0$, avoiding the cutoff in Proposition 8.3/8.6.) Otherwise, by Proposition 8.3 and unweighting, the reduced state of $|\psi\rangle$ on the measurement register is $e^{-\mathrm{polylog}(m, |V|) \max(2\varepsilon_{\mathrm{out}}|V|, 1)}$-close in trace distance to a mixture of faulty executions $\{|\Psi_i\rangle\}$ with edge-corruption measure $\mu(E) \le C_{\mathrm{err}} \varepsilon_{\mathrm{out}} = C_{\mathrm{err}} \varepsilon_{\mathrm{in}} (\ln n)^b$.

*(Bad-clique routing bound without assuming $\mu(E) \le \lambda$):* Applying Lemma 3.10 of `2610.04952` directly (as in Proof of Proposition 5.6 item 1, lines 3832 and 3864, with $O(\ln N)$ paths per clique and $\ell = O(1)$ layers):
$$\frac{|B| + |B_{\mathrm{forw}}|}{M} \le O_d(\ln n) \cdot \mu(E) \cdot (\mu(E) + 4\lambda).$$
Substituting $\mu(E) \le C_{\mathrm{err}} \varepsilon_{\mathrm{in}} (\ln n)^b$, we have:
- $O_d(\ln n) C_{\mathrm{err}}^2 \varepsilon_{\mathrm{in}}^2 (\ln n)^{2b} \le \frac{c_B}{2} \varepsilon_{\mathrm{in}}$ since $\varepsilon_{\mathrm{in}} \le (\ln n)^{-(2b+1.01)}$ (for sufficiently large $n$), and
- $4 O_d(\ln n) C_{\mathrm{err}} \varepsilon_{\mathrm{in}} (\ln n)^b \lambda \le \frac{c_B}{2} \varepsilon_{\mathrm{in}}$ since $c = 2K + 4b + 10 > b + 2$.

Thus $|B| + |B_{\mathrm{forw}}| \le c_B \varepsilon_{\mathrm{in}} M = \frac{\varepsilon_{\mathrm{in}} M}{2r'}$, and Lemma 2 applies to every $|\Psi_i\rangle$. (Also $\mu(E) \le C_{\mathrm{err}} (\ln n)^{-(b+1.01)} < \varepsilon_0$ for large $n$.)

Fix any $|\Psi_i\rangle$, any $g = (o, o'_G, E_G)$, and any $y_G \in \{0,1\}^G$ with $|y_G| \ge k := \max(1, \lfloor \frac{r'' \varepsilon_{\mathrm{in}} M}{4 d L} \rfloor)$. Let $S := \{i \in [N] : \exists t \in [\ell],\, (i, t) \in \mathrm{supp}(y_G)\}$. Then $\mu(S) = |S|/N \ge |y_G|/(\ell N) = |y_G|/M$. Every clique $i \in S$ is good, so $|W_i| \le \frac{2\varepsilon_0}{\delta} d \le \frac{d}{5}$, leaving at least $\frac{4}{5} d$ good vertices in $D_i$. Let $T := \{v \in X(1) : \exists i \in S,\, v \in D_i \setminus W_i\}$. Because $\Pi_v$ is monotone, every $v \in T$ contains at least one good bit $j^* \in M_v \cap W^c$ with $y_{G, i(j^*)} = 1$, hence $\Pr_{z \sim P_{y_G, W^c}}[\Pi_v(z) = 1] \ge \Pr[z_{j^*} = 1] = \alpha$. Therefore,
$$\mathbb{E}_v \mathrm{Tr}(\Pi_v |\Psi_i\rangle\langle\Psi_i|) \ge \alpha \cdot \mathbb{E}_g\!\left[\Pr_{y_G \sim q_g}[|y_G| \ge k] \cdot \min_{|y_G| \ge k} \mu(T(y_G))\right].$$
We lower-bound the product in two cases:
- **Case 1 ($\varepsilon_{\mathrm{in}} M < \max(2r'/3, 2/r'')$):** Then $k = 1$, so $\mu(S) \ge 1/M$. By Lemma 3.10 (with threshold $1/2$, since $4d/5 \ge d/2$), $\mu(T) \ge \Omega_d(\min(\sqrt{\mu(S)}, \mu(S)/\lambda))$. Since $1/M = O(1/n) \ll \lambda^2 = (\ln n)^{-2c}$, $\mu(T) \ge \Omega_d(1/(M\lambda)) = \Omega_d((\ln n)^c / M)$. By Lemma 2 item 3, $\Pr_{q_g}[|y_G| \ge 1] \ge c_0 \min(1, \varepsilon_{\mathrm{in}} M) \ge c_0 \varepsilon_{\mathrm{in}} M$. Multiplying gives
  $$\alpha \cdot \Pr_{q_g}[|y_G| \ge 1] \cdot \mu(T) \ge \Omega_d\!\left((\ln n)^{-b} \cdot \varepsilon_{\mathrm{in}} M \cdot \frac{(\ln n)^c}{M}\right) = \Omega_d\!\left(\varepsilon_{\mathrm{in}} (\ln n)^{c - b}\right) \ge 4 \varepsilon_{\mathrm{in}} (\ln n)^b,$$
  since $c - b = 2K + 3b + 10 > b$.
- **Case 2 ($\varepsilon_{\mathrm{in}} M \ge \max(2r'/3, 2/r'')$):** By Lemma 2 item 3, $\Pr_{q_g}[|y_G| \ge k] \ge \Omega(1)$, and $\mu(S) \ge k/M \ge \frac{r'' \varepsilon_{\mathrm{in}}}{8 d L} \ge \Omega_d(\varepsilon_{\mathrm{in}} (\ln n)^{-K})$ (using $\max(1, \lfloor u \rfloor) \ge u/2$ for all $u > 0$).
  - *Subcase 2a ($\mu(S) \le \lambda^2$):* By Lemma 3.10, $\mu(T) \ge \Omega_d(\mu(S)/\lambda) \ge \Omega_d(\varepsilon_{\mathrm{in}} (\ln n)^{c - K})$, so
    $$\alpha \cdot \mu(T) \ge \Omega_d\!\left(\varepsilon_{\mathrm{in}} (\ln n)^{c - K - b}\right) = \Omega_d\!\left(\varepsilon_{\mathrm{in}} (\ln n)^{2b + 10}\right) \ge 8 \varepsilon_{\mathrm{in}} (\ln n)^b.$$
  - *Subcase 2b ($\lambda^2 < \mu(S)$ and $\varepsilon_{\mathrm{in}} \le (\ln n)^{-(K + 4b + 2)}$):* By Lemma 3.10, $\mu(T) \ge \Omega_d(\sqrt{\mu(S)}) \ge \Omega_d(\sqrt{\varepsilon_{\mathrm{in}}} (\ln n)^{-K/2})$, so
    $$\alpha \cdot \mu(T) \ge \Omega_d\!\left(\varepsilon_{\mathrm{in}} \cdot \frac{(\ln n)^{-K/2 - b}}{\sqrt{\varepsilon_{\mathrm{in}}}}\right) \ge \Omega_d\!\left(\varepsilon_{\mathrm{in}} (\ln n)^{b + 1}\right) \ge 8 \varepsilon_{\mathrm{in}} (\ln n)^b.$$
  - *Subcase 2c ($(\ln n)^{-(K + 4b + 2)} < \varepsilon_{\mathrm{in}} \le (\ln n)^{-(2b + 1.01)}$):* Here $\mu(S) \ge \Omega_d((\ln n)^{-(2K + 4b + 2)})$. Every clique in $S$ has at least $\frac{4}{5} d \ge k_0 = \lceil d/2 \rceil$ vertices in $T$. Applying **Lemma 3** gives
    $$\mu(S) \le \Pr_{C \sim \mu_d}[|C \cap T| \ge k_0] \le \binom{d}{k_0}\!\left((d\,\mu(T))^{k_0} + \frac{k_0(k_0-1)}{4}\, s\right).$$
    Since $s = O((\ln n)^{-c})$ with $c = 2K + 4b + 10$, we have $s \ll \frac{\mu(S)}{2\binom{d}{k_0} k_0^2}$ for large $n$. Then
    $$\mu(T) \ge \frac{1}{d}\left(\frac{\mu(S)}{2\binom{d}{k_0}}\right)^{1/k_0} \ge \Omega_d\!\left((\ln n)^{-(2K + 4b + 2)/k_0}\right) \ge \Omega_d\!\left((\ln n)^{-0.02}\right)$$
    (since $k_0 = \lceil 100(K + 2b + 2) \rceil$). Hence
    $$\alpha \cdot \mu(T) \ge \Omega_d\!\left((\ln n)^{-(b + 0.02)}\right) \gg 8 (\ln n)^{-(b + 1.01)} \ge 8 \varepsilon_{\mathrm{in}} (\ln n)^b.$$

Finally, subtracting the Proposition 8.3 trace-distance error $\eta_{\mathrm{TN}} = e^{-\mathrm{polylog}(m, |V|)} \le 2^{-(\ln n)^K} \le \varepsilon_{\mathrm{in}} (\ln n)^b$ (since $\varepsilon_{\mathrm{in}} (\ln n)^b \ge 2^{-\frac{1}{4}(\ln n)^K}$):
$$\mathbb{E}_v \mathrm{Tr}(\Pi_v |\psi\rangle\langle\psi|) \ge 4\varepsilon_{\mathrm{in}} (\ln n)^b - 2^{-(\ln n)^K} \ge 3\varepsilon_{\mathrm{out}} > 2\varepsilon_{\mathrm{out}},$$
contradicting $< 2\varepsilon_{\mathrm{out}}$. This proves Protocol A. $\square$

---

## 5. Proof of Theorem 1: Protocol B (High-Gap Regime, $\varepsilon_{\mathrm{in}} \ge (\ln n)^{-(2b+1.01)}$)

Set:
- Prime $q = \Theta((\ln n)^{2c})$ with $c := \max(2K + 4b + 10, 10)$, giving $\lambda \le 1/\sqrt{q} = O((\ln n)^{-c})$.
- HDX parameter $d = \Theta((\ln\ln n)^3)$ unconditionally (Proposition 5.6 item 2, using Dinur–Lin–Vidick almost-good qLTCs with $\delta = 1/\mathrm{polylog}(d)$ and $\varepsilon_0 = \mathrm{poly}(\delta) = 1/\mathrm{polylogloglog}\,n$), or $d = C_d^2 (\ln\ln n)^2$ assuming good qLTCs ($\delta, \varepsilon_0 = \Theta(1)$, Proposition 5.6 item 3, with constant $C_d$ large enough that $c' \min(\beta_{\mathrm{route}}/2, \delta/4, 0.49)^2 C_d \ge c + 1$).
- Enforce $\varepsilon_0 \le \min(\beta_{\mathrm{route}}/2, \delta/4000)$ (for Proposition 5.6 items 2–3 and Lemma 7.15 Event 2: $1000\mu(E) \le \delta/4$), and set $\varepsilon_{\max}(n) := \min(\varepsilon_0 / C_{\mathrm{err}},\, 1/600)$ (so $\varepsilon_{\max}(n) = 1/\mathrm{polylogloglog}\,n$ unconditionally, or $\Theta(1)$ assuming good qLTCs). Set $\tilde{\varepsilon} := \min(\varepsilon_{\mathrm{in}}, \varepsilon_{\max}(n))$.
- Run **symmetric $\mathrm{NRep}(\gamma)$ (Protocol 13)** with $\eta = 1/2$ ($\Gamma = 1$, no $A_\eta$) and **exact dyadic bias**
  $$\gamma := \frac{1}{2} - \alpha, \qquad \alpha := 2^{-s}, \qquad s := \left\lceil \log_2\!\left(\frac{20 d C_{\mathrm{err}} (\ln n)^b}{r'' \delta \ln 2}\right) \right\rceil = O(\ln\ln n)$$
  (note $0 < \alpha \le 1/10$ for large $n$).
  *Exact unitary preparation of $\mathrm{Ber}(\frac{1}{2} - 2^{-s})$:* initialize $s$ ancillas in $|+\rangle^{\otimes s}$ and flip the target qubit $|0\rangle \mapsto |1\rangle$ iff $u_1 = 0$ and $\neg(u_2 = \dots = u_s = 1)$. This yields probability $\frac{1}{2} - 2^{-s}$ exactly using $O(s) = O(\ln\ln n)$ gates from $\{H, X, \mathrm{CNOT}, \mathrm{CCZ}, \mathrm{Init}\}$ (zero Solovay–Kitaev error, 100% unitary).
- Compile via the unmodified **Section 8.2** map $H_{\mathrm{TN}}$ and apply the **vertex threshold check** $\Pi_v^{\tau_{\mathrm{out}}}$ (Definition 7.2 of `2610.04952`) with $\tau_{\mathrm{out}} := \gamma + \frac{\kappa \alpha}{2}$, where $\kappa := \frac{c_{\mathrm{DL}} \tilde{\varepsilon}}{10 \ell}$ (since $|y_G| \ge c_{\mathrm{DL}}\tilde{\varepsilon} M = c_{\mathrm{DL}}\tilde{\varepsilon} \ell N$ produces a layer $t^*$ with $\mu(S_{t^*}) \ge c_{\mathrm{DL}}\tilde{\varepsilon}$, giving at least $\frac{c_{\mathrm{DL}}\tilde{\varepsilon}}{10\ell}$ fraction of $M_v$ across all $\ell$ layers in Lemma 7.15).

**Lower bound on $C_{\min}$:** In the LSV complex of Bafna–Minzer–Vyas (`2407.12762`, Theorem D.2 items 2–3), all vertex links are isomorphic to type-$A$ spherical buildings over $\mathbb{F}_q$ (for $d$-cliques, vertex links are $A_{d-1}$ buildings of flags of proper nonzero subspaces in $\mathbb{F}_q^d$, so each vertex belongs to exactly $[d]_q!$ maximal flags, where $[m]_q! = \prod_{r=1}^m \frac{q^r - 1}{q - 1} \ge q^{\binom{m}{2}}$; the edge-clique count inside a link is $[j]_q![d-j]_q! \ge q^{\lfloor (d-2)^2/4 \rfloor}$, a smaller conservative lower bound). Thus
$$C_{\min} = \ell [d]_q! \ge \ell\, q^{\binom{d}{2}} = 2^{\Omega((\ln\ln n)^7)}$$
unconditionally (and $2^{\Omega((\ln\ln n)^5)}$ for $d = \Theta((\ln\ln n)^2)$ with good qLTCs). *(Verified directly on $PG(3,2)$: $315 = [4]_2!$ flags, vertex degrees $\{21, 9, 21\}$ inside the link.)*

**Degree, alphabet, and runtime:** $C_{\max} = q^{O(d^2)} = 2^{\mathrm{polyloglog}(n)}$ and $s = O(\ln\ln n)$, so $D, \log \Sigma = 2^{\mathrm{polyloglog}(n)}$ and $|V| = O(n)$.

**Filter-free tilt check (global bound replacing Eq. (88) at $\eta = 1/2$):** At $\eta = 1/2$, $p_0 = \mathrm{Ber}(\gamma)$ and $p_1 = \mathrm{Ber}(1 - \gamma)$ with $\gamma = \frac{1}{2} - \alpha$ and $\beta = \frac{\gamma}{1-\gamma} = \frac{1-2\alpha}{1+2\alpha} \in (0, 1)$. Because $\beta < 1$, we do **not** drop the $|y_G|$ dependence as in Eq. (88) of `2610.04952`; instead we use the exact pointwise ratio $\max_{z \in \{0,1\}} p_0(z)/p_1(z) = \max_{z \in \{0,1\}} p_1(z)/p_0(z) = \beta^{-1}$ together with Lemma 2 item 1 ($|W_G| \le \frac{2(d-1)}{\delta}\mu(E)M$) and $\mu(E) \le C_{\mathrm{err}}\varepsilon_{\mathrm{out}} \le C_{\mathrm{err}}\tilde{\varepsilon}(\ln n)^b$ (valid whether $\varepsilon_{\mathrm{out}} = \varepsilon_{\mathrm{in}}(\ln n)^b = \tilde{\varepsilon}(\ln n)^b$ or $\varepsilon_{\mathrm{out}} = \varepsilon_{\max}(n) = \tilde{\varepsilon} \le \tilde{\varepsilon}(\ln n)^b$). Since $\beta^{-1} = \frac{1+2\alpha}{1-2\alpha} \le e^{5\alpha}$ for all $0 < \alpha \le 1/10$, **every** pair $y_G, y'_G \in \{0,1\}^G$ and **every** $o'_G$ satisfies
$$\frac{W_g(y'_G)}{W_g(y_G)} \le \beta^{-|W_G|} \le \exp(5\alpha |W_G|) \le \exp\!\left(\frac{10 d C_{\mathrm{err}} (\ln n)^b \alpha}{\delta}\,\tilde{\varepsilon} M\right) \le \exp\!\left(\frac{1}{2} r'' (\ln 2) \tilde{\varepsilon} M\right) = 2^{\frac{1}{2} r'' \tilde{\varepsilon} M},$$
by our choice of $\alpha = 2^{-s}$. Thus (with the factor of $2$ from $\Lambda_{\mathrm{high}}/\|\chi_g\|^2 \ge 1 - 2^{-r''\tilde{\varepsilon} M} \ge 1/2$),
$$\frac{\tilde{\Lambda}'_{g, \mathrm{low}}}{\tilde{\Lambda}'_{g, \mathrm{high}}} \le 2 \cdot 2^{-r'' \tilde{\varepsilon} M} \cdot 2^{\frac{1}{2} r'' \tilde{\varepsilon} M} = 2 \cdot 2^{-\frac{1}{2} r'' \tilde{\varepsilon} M} = 2^{-\Omega(n / \mathrm{polylog}\,n)} = o(1).$$

**Completeness:** On $|\Psi_0\rangle$, each vertex's $M_v$ bits are i.i.d. $\mathrm{Ber}(\gamma)$. By Hoeffding's additive Chernoff bound,
$$\mathbb{E}_v \mathrm{Tr}(\Pi_v^{\tau_{\mathrm{out}}} |\Psi_0\rangle\langle\Psi_0|) \le \exp\!\left(-2 (\tau_{\mathrm{out}} - \gamma)^2 C_{\min}\right) = \exp\!\left(-\frac{1}{2} \kappa^2 \alpha^2 C_{\min}\right).$$
Since $\kappa \alpha = \Omega(\frac{\delta}{\ell d (\ln n)^{3b+1.01}}) = 2^{-O(\ln\ln n)}$ while $C_{\min} = 2^{\Omega((\ln\ln n)^5)}$, we have $\frac{1}{2} \kappa^2 \alpha^2 C_{\min} = 2^{\Omega((\ln\ln n)^5)} \gg (\ln n)^K$ for every fixed constant $K$. Adding the Proposition 8.3 error $2^{-\mathrm{polylog}\,n}$ yields $\lambda_{\min}(H) \le 2^{-\mathrm{polylog}\,n}$.

**Soundness:** Suppose $|\psi\rangle$ violates strictly less than $\varepsilon_{\mathrm{out}} = \min(\varepsilon_{\mathrm{in}} (\ln n)^b, \varepsilon_{\max}(n))$ of $H$. Then $|\psi\rangle$ is a $2\varepsilon_{\mathrm{out}}$-combinatorial state of $H_{\mathrm{TN}}$, so $\mu(E) \le C_{\mathrm{err}} \varepsilon_{\mathrm{out}} \le \varepsilon_0$ (with $E = \emptyset, \mu(E) = 0$ if $2\varepsilon_{\mathrm{out}} < 1/(2|V|)$, as in Protocol A). By Proposition 5.6 items 2–3, $\mu(B) \cdot O(\ln N) \le O((\ln n)^{-c + 1}) \ll c_B \tilde{\varepsilon}$, so Claim 7.12 and the global tilt bound above give $\Pr_{y_G \sim q_g}[|y_G| \ge c_{\mathrm{DL}} \tilde{\varepsilon} M] \ge 1 - o(1) \ge 9/10$.

Fix any $y_G$ with $|y_G| \ge c_{\mathrm{DL}} \tilde{\varepsilon} M$. Averaging over layers $t \in [\ell]$ yields a layer $t^*$ with $\mu(S_{t^*}) \ge c_{\mathrm{DL}} \tilde{\varepsilon} \ge \Omega((\ln n)^{-(2b+1.01)}) \gg \Omega((\ln n)^{-c})$. Since $d = \Omega(c^2 (\ln\ln n)^2)$ and $\varepsilon_0 \le \delta/4000$, **Lemma 7.15** of `2610.04952` applies to $S_{t^*}$ and produces a set $T$ of measure $\mu(T) \ge 1/100 - 2/1000 = 0.008$ (with soundness $\ge 0.008 \cdot 0.9 \cdot 0.9 > 1/200$, so setting $\varepsilon_{\max} \le 1/600$ guarantees $2\varepsilon_{\mathrm{out}} \le 1/300 < 1/200$). For each $v \in T$:
- At least $\kappa = \frac{c_{\mathrm{DL}} \tilde{\varepsilon}}{10\ell}$ fraction of $M_v$ are good bits from $S_{t^*}$ (each $\mathrm{Ber}(\gamma + 2\alpha)$).
- At most $O((\ln n)^{-c})$ fraction of $M_v$ are bad bits (contributing at least $0$ instead of $\gamma$).
- All remaining bits are good bits with $y_i = 0$ (each $\mathrm{Ber}(\gamma)$).

Thus the expected fraction of $1$'s in $M_v$ is at least
$$\big(1 - \kappa - O((\ln n)^{-c})\big)\gamma + \kappa(\gamma + 2\alpha) = \gamma + 2\kappa\alpha - O(\gamma (\ln n)^{-c}) \ge \gamma + \kappa\alpha,$$
since $c = \max(2K + 4b + 10, 10) > 3b + 2$ implies $(\ln n)^{-c} \ll \kappa\alpha = \Omega(\frac{\delta}{\ell d (\ln n)^{3b+1.01}})$. By Hoeffding's inequality,
$$\Pr_{z}[\Pi_v^{\tau_{\mathrm{out}}}(z) = 0] \le \exp\!\left(-2 (\kappa\alpha/2)^2 C_{\min}\right) = \exp\!\left(-2^{\Omega((\ln\ln n)^5)}\right) \le \frac{1}{10}.$$
Hence $\mathbb{E}_v \mathrm{Tr}(\Pi_v^{\tau_{\mathrm{out}}} |\Psi_i\rangle\langle\Psi_i|) \ge 0.008 \cdot \frac{9}{10} \cdot \frac{9}{10} = 0.00648 > \frac{1}{200}$. Subtracting $2^{-\mathrm{polylog}\,n}$ gives $\mathbb{E}_v \mathrm{Tr}(\Pi_v^{\tau_{\mathrm{out}}} |\psi\rangle\langle\psi|) > \frac{1}{300} \ge 2\varepsilon_{\mathrm{out}}$, contradiction. This proves Protocol B and completes the proof of Theorem 1. $\square$

---

## 6. Verification, Weakest Steps, and Scope Audit

### Weakest Steps (for independent verifier to scrutinize most closely)
1. **Protocol 13' integration with Theorem 4.15 and Claim 7.12':** Check that keeping the $O(d(L+s))$ purification $Q$-codeblocks $(u_j, v_j, x_j, z_j)$ inside each clique does not affect `Proposition 4.5` / `Theorem 4.15` (our check confirms lines 3022–3048 of `2610.04952.txt` make $\varepsilon_{\mathrm{comp}}^*, c_{\mathrm{comp}}$ independent of $T, k, k'$) and that in Claim 7.12' the operator $O_{o'_B, E_{Bw}}$ moves cleanly behind $U$ without norm assumptions (since we normalize $|\chi_g\rangle / \||\chi_g\rangle\|$ before invoking Lemma A.7 and Lemma A.5).
2. **Degree/alphabet boundary for $b \ge 1$:** Protocol A covers $\varepsilon_{\mathrm{out}} \le (\ln n)^{-(b+1.01)}$ with $D, \log \Sigma = \mathrm{polylog}(n)$, matching `Proposition 5.6` item 1's own bound $\mu \le (\ln n)^{-(c+1)}$ ($c \ge b$) up to $(\ln n)^{0.01}$, while Protocol B covers $\varepsilon_{\mathrm{out}} \in ((\ln n)^{-(b+1.01)}, \varepsilon_{\max}(n)]$ with $D, \log \Sigma = 2^{\mathrm{polyloglog}(n)}$. We explicitly flag the narrow window $((\ln n)^{-(b+1.01)}, (\ln n)^{-1}]$ relative to the shorthand $\varepsilon \lesssim 1/\log n$ in Theorem 9.3 item 1.
3. **Exact constant in `Theorem D.2` of `2407.12762` for $C_{\min}$:** `2407.12762` Theorem D.2 states vertex links are type-$A$ spherical buildings over $\mathbb{F}_q$ (for $d$-cliques, $A_{d-1}$ over $\mathbb{F}_q^d$), giving $C_{\min} = \ell [d]_q! \ge \ell q^{\binom{d}{2}}$ (while edge-clique counts inside a link are $[j]_q![d-j]_q! \ge q^{\lfloor (d-2)^2/4 \rfloor}$). Verify `d`-partite indexing of `LSV05` matches `d`-cliques in `2610.04952` Theorem 3.4.
4. **Lemma 1 overlap term:** Verify the exact bound $\mathbb{E}[\Pr_v[v \text{ touches an overlapping clique}]] \le O(\varepsilon_{\mathrm{in}}^2 C_{\max}^2)$ for random distinct cliques $C_1, \dots, C_t$.
5. **Underlying paper assumption:** Notice `2610.04952` Theorem 9.3 completeness is $2^{-\mathrm{polylog}\,n}$, so $\varepsilon_{\mathrm{in}} \gg 2^{-\mathrm{polylog}\,n}$ (as noted in the problem statement, "in particular in the low-gap regime starting from inverse-polynomial $\varepsilon_{\mathrm{in}}$") is inherently required to have a nontrivial gap; also `Proposition 8.3` requires $\delta_{\mathrm{edge}}, \delta_{\mathrm{vertex}} \le e^{-\mathrm{poly}(m, \log|V|)}$, which scales with our $m = \mathrm{polylog}(n)$ (Protocol A) and $m = 2^{\mathrm{polyloglog}(n)}$ (Protocol B) identically to `2610.04952`.

### Reproduction Command and Verification Output

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-005135/verify_pc005135.py
```

Key verified checks (all passing, runtime < 1 s):
- Exact unitary output distributions of $V_{2^{-L}, 2^{-s}}$ for $(L, s) \in \{(3, 2), (4, 3)\}$ and dyadic $\mathrm{NRep}(1/2 - 2^{-s})$ for $s \in \{2, 3, 4, 5\}$.
- Exact 128-dim coherent state verification of Claim 7.11'/7.13' decoherence ($< 10^{-14}$ error) under $|00\rangle\langle 00|$, $|++\rangle\langle ++|$, $H \otimes |0\rangle\langle 0|$, $|11\rangle\langle 11|$, and a random non-unitary contraction $\|M\|_2 = 1$.
- Exact pointwise bound $p_1(b), \delta_0(b) \le 2 p_0(b)$ for symmetric $\mathrm{NRep}(\gamma)$ across $\gamma \in [10^{-29}, 0.499]$, plus immunity of $\mathrm{ANRep}(\gamma_0, \alpha)$ ($p_{\mathrm{eff}} \ge 0.43$ for $o'_j = 0^w$, $> 0.999999$ for $o'_j = 1^w$).
- Exact verification of Lemma 3 on the complete 3-partite complex ($s = 0$, max violation $0.00$) and the exact $PG(3, 2)$ type-$A_3$ spherical building ($315 = [4]_2!$ flags, vertex degrees $\{21, 9, 21\}$, $s_{\max} = 0.5345$, max violation $-0.216$).
- Exact verification of $[d]_q! \ge q^{\binom{d}{2}}$ and $\min_k [k]_q![d-k]_q! \ge q^{\lfloor(d-2)^2/4\rfloor}$, Regime 3 global tilt bound ($\mathrm{tilt}/r'' \le 0.3248 \le 0.5$ across $\log_2 n = 100..10^5$, $\ln(\text{Chernoff exp}) \ge 2.48 \times 10^5 \gg 17$, plus good-qLTC worst-case check), Regime 1 tilt margins ($\mathrm{tilt}_0/r'' \le 0.1106 < 0.25$, $\mathrm{tilt}_1/r'' = 0.25$, completeness $\le 2^{-4.1 \times 10^5}$ at $\log_2 n = 1000$ to $2^{-4.8 \times 10^9}$ at $\log_2 n = 10^5$), tiny-gap $x = 1/M \ll 1$ inequality, and Regime 2 exponents ($k = 1200, d = 2400, \alpha \mu(T) \sim (\ln n)^{-1.005} \gg \varepsilon_{\mathrm{out}} \sim (\ln n)^{-3}$).

### References (all opened and read directly)
- M. Bafna, Q. T. Nguyen, T. Zhang, *Gap Amplification for Local Hamiltonians with Combinatorial Soundness*, `arXiv:2610.04952v1` (4 Oct 2026). Saved at `.tmp/papers/PC-005135/2610.04952.{pdf,txt}`.
- M. Bafna, D. Minzer, N. Vyas (appendix by Z. Yun), *Quasi-Linear Size PCPs with Small Soundness from HDX*, `arXiv:2407.12762` (Theorem D.2). Saved at `.tmp/PC-005135/2407.12762.{pdf,txt}`.

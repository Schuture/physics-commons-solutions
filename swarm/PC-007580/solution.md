# Membrane-Cluster Estimation of OTOCs with U(1) Conservation Laws and Trotterized Mixed-Field Ising Tests (`PC-007580`)

## Verdict Recommendation: `partial`

We resolve the **conserved-charge random-circuit core** of `PC-007580` (the exact entry point suggested in `files/problems.json`) with a self-contained **rigorous theorem** for 1D U(1)-conserving Haar-random brickwork circuits ($\mathcal{H}_{\mathrm{site}} = \mathbb{C}^2 \otimes \mathbb{C}^d$, $q = 2d$) in the $d \to \infty$ limit (with finite-$d$ ensemble and typical-circuit corollaries), showing that **no stretched-exponential bubble suppression with exponent $\gamma > 1/2$**—and in particular **not Assumption 1 (Eq. (B1)) of Liu–Quek–Vardhan–Zhou (`arXiv:2611.12773v1`)**—holds for:
1. the unmodified single-domain-wall subspace $S^{(0)}$ (both in expectation and for typical individual circuit realizations as $d \to \infty$),
2. **any** fixed-particle-number charge-augmented subspace $S^{(r)} = \{(y, S_1, S_2) : |S_1| + |S_2| \le 2r\}$ ($r \ge 0$, $\dim = O(N^{2r} t)$), and
3. **any** fixed-range charge-augmented subspace $S^{(\mathrm{loc}, R)} = \{(y, S_1, S_2) : S_1 \cup S_2 \subseteq [w(y)-R, w(y)+R]\}$ ($R \ge 0$, $\dim = O(4^{2R+1} t)$).

We complement the proof with exact zero-sign-problem Monte Carlo data in the $d \to \infty$ Markov chain (`r=0` to $T=40$, $N=6\times 10^7$; `r=1,2,3` to $T=36,44,48$, $N=2\times 10^7$), converged MPS tables for finite $d=1$ ($q=2$) and $d=2$ ($q=4$), individual random-circuit comparisons ($q=2$, $dt \le 5$), and exact Choi-purity computations for the deterministic Trotterized mixed-field Ising chain $H = \sum_j (Z_j Z_{j+1} + 0.9 Z_j + 1.1 X_j)$ up to $dt=7$ against kicked-Ising controls.

**Why `partial` rather than `result`:** The rigorous theorem proves failure of exponential (and $\gamma > 1/2$ stretched-exponential) bubble suppression for U(1)-conserving Haar-random brickwork circuits in the $d \to \infty$ limit (with finite-$d$ uniform-failure and typical-circuit corollaries) and rules out two natural classes of charge-augmented subspaces ($S^{(r)}$ and $S^{(\mathrm{loc}, R)}$). It does **not** prove the same result at fixed finite $d$ (e.g., $d=1$, $q=2$), for the deterministic non-random energy-conserving mixed-field Ising chain itself, for fixed nonzero butterfly velocity $v = v_B$, or against *every* conceivable $\mathrm{poly}(N,t)$-dimensional modified retained subspace (e.g., coarse-grained hydrodynamic/EFT-adapted bases or subspaces whose particle cap/range grows slowly with $t$).

---

## 1. Prior Literature Opened & Closest Prior Results

Only opened papers are cited:
1. **Liu, Quek, Vardhan, and Zhou**, *"An efficient classical algorithm for OTOCs in chaotic quantum dynamics"*, `arXiv:2611.12773v1` (9 Nov 2026; saved at `.tmp/papers/PC-007580/2611.12773.{pdf,txt}`).
   - **Sec. II / App. A.1 (Eqs. (A1)–(A3)):** Permutation states $|e\rangle = |+\rangle$, $|\eta\rangle = |-\rangle$ and 4-copy OTOC$^{(1)}$ representation.
   - **App. B.1 (Eqs. (B1)–(B5), Theorem 1):** States **Assumption 1 (Bubble suppression)**: there exist $\lambda > 0$ and polynomially bounded $A(T)$ such that for all $1 \le t_1 < t_2 \le T$ and $x_1 \in \mathcal{X}_{t_1}, x_2 \in \mathcal{X}_{t_2}$,
     $$|W(t_1, x_1; t_2, x_2)| \le A(T) e^{-\lambda(t_2 - t_1)} |Z(t_1, x_1; t_2, x_2)|. \tag{B1}$$
   - **App. B.2 (Fig. 6, Eqs. (B36)–(B41)):** Pyramid geometry for $Z(t, x)$ and $W(t, x)$. Without conservation laws, $\mathbb{E}[Z(t, x)] = K^t \binom{t}{(t+x)/2}$ with $K = q/(q^2+1)$, $\mathbb{E}[W(t, x)] = 0$ for all $t \ge 2$, and $\mathbb{E}[W^2] \sim q^{-4t}$ at large $q$.
   - **Sec. VI (Outlook):** Explicitly leaves open how conservation laws affect the algorithm for Hamiltonian evolution and whether a modified basis works (citing [85–90]).
2. **Mishra, Wang, Pappalardi, and Delacrétaz**, *"Theory of Out-of-Time-Ordered Transport"*, `arXiv:2512.11198v3` (30 Sep 2026; saved at `.tmp/papers/PC-007580/2512.11198.{pdf,txt}`), Table I and Sec. V–VI (hydrodynamic power-law tails of OTOCs in systems with diffusive conservation laws).

**Web / arXiv searches performed** (during triage on 2026-12-25): searched for follow-ups to `2611.12773` and `2512.11198`, membrane-cluster expansion with U(1)/energy conservation, and mixed-field Ising OTOC algorithms; no paper solving `PC-007580` was found.

---

## 2. Exact Statement of Main Theorem

### Model
Let $\mathcal{H}_{\mathrm{site}} = \mathbb{C}^2 \otimes \mathbb{C}^d$ (local dimension $q = 2d$) with orthonormal basis $\{|s, a\rangle : s \in \{0,1\},\, a \in \{1,\dots,d\}\}$ and conserved charge $Q = \sum_j s_j$. Each gate in a 1D brickwork circuit of depth $t$ is an independent two-site U(1)-conserving Haar-random unitary $U = U_0 \oplus U_1 \oplus U_2$ acting independently on the two-site charge sectors $Q_2 = s_L + s_R \in \{0,1,2\}$ of dimensions $D_0 = d^2$, $D_1 = 2d^2$, $D_2 = d^2$.

In the pyramid geometry of `2611.12773` App. B.2 (Fig. 6), on the 4-copy replicated space $(\mathcal{H}_{\mathrm{site}} \otimes \mathcal{H}_{\mathrm{site}}^*)^{\otimes 2}$ define $|+\rangle = |e\rangle$, $|-\rangle = |\eta\rangle$ via $\langle i_1 i_1' i_2 i_2'|+\rangle = \delta_{i_1 i_1'}\delta_{i_2 i_2'}$ and $\langle i_1 i_1' i_2 i_2'|-\rangle = \delta_{i_1 i_2'}\delta_{i_2 i_1'}$. At slice $\tau$ ($\tau$ two-site blocks, $2\tau$ active sites), the single-domain-wall states are $|D_y(\tau)\rangle = |-\rangle^{\otimes 2y}|+\rangle^{\otimes 2(\tau-y)}$ ($y \in \{0,\dots,\tau\}$) with dual states $|D_y^*(\tau)\rangle = (|(--)^*\rangle)^{\otimes y}(|(++)^*\rangle)^{\otimes(\tau-y)}$, where $|(pp)^*\rangle = (|pp\rangle - q^{-2}|\bar p \bar p\rangle)/(q^4-1)$, and projector $\hat d_\tau = \sum_{y=0}^\tau |D_y(\tau)\rangle\langle D_y^*(\tau)|$. Let
$$Z_U(t, y) = \langle D_0(0)|U_1\cdots U_t|D_y^*(t)\rangle, \qquad W_{0,U}(t, y) = \langle D_0(0)|\hat b_1 \cdots \hat b_{t-1}|D_y^*(t)\rangle \ (t \ge 2),$$
with $\hat b_\tau = U_\tau(I - \hat d_\tau)$ and $W_{0,U}(1,y) = Z_U(1,y) = K = q/(q^2+1)$. Notice $U_t|D_y^*(t)\rangle = |D_y^*(t)\rangle$, so layer $t$ acts trivially on $|D_y^*(t)\rangle$.

### Theorem 1 (Failure of stretched-exponential bubble suppression for $\gamma > 1/2$)
Define the rescaled $d \to \infty$ limits $u(t,y) := \lim_{d\to\infty}(d/2)^t \mathbb{E}_d[Z_U(t,y)]$, $f(t,y) := \lim_{d\to\infty}(d/2)^t \mathbb{E}_d[W_{0,U}(t,y)]$, and their wall-summed totals $u_t = \sum_{y=0}^t u(t,y)$, $f_t = \sum_{y=0}^t f(t,y)$ (with $u_0 = 1$). Then:

- **(a) Exact $d \to \infty$ renewal dynamics and subexponential sandwich.** For every fixed $t \ge 1$ and $0 \le y \le t$, the limits exist with error $O_t(d^{-2})$, satisfy $u(t,y) \ge 0$, $f(t,y) \ge 0$, $f_1 = 1/2$, obey the exact scalar and spatiotemporal renewal identities
  $$u_t = \sum_{s=1}^t f_s u_{t-s}, \qquad u(t,y) = \sum_{s=1}^t \sum_{y'=0}^s f(s,y') u(t-s, y-y'),$$
  (with $u(0,0)=1$ and $u(r,y)=0$ outside $0 \le y \le r$), and satisfy:
  $$\frac{9}{16}\,4^{-(2\lceil 4\sqrt{t\ln t}\rceil + 9)} \le u_t \quad (t \ge 64), \qquad u_t \le 4\,e^{-t^{1/3}/32} \quad (t \ge 512),$$
  and for even $t \ge 64$, $u(t, t/2) \ge \frac{1}{2\sqrt{t}}\cdot\frac{3}{4}\,4^{-(2\lceil 4\sqrt{t\ln t}\rceil + 9)} = \exp(-O(\sqrt{t\ln t}))$.

- **(b) Unmodified subspace $S^{(0)}$ (ensemble and typical individual circuits).** For any constants $C_0, c_1 > 0$ and $\gamma > 1/2$, the inequality $f_t \le C_0 e^{-c_1 t^\gamma} u_t$ cannot hold for all $t \ge 1$. Consequently, there exist $t^* \ge 1$, $y^* \in \{0,\dots,t^*\}$ with $u(t^*, y^*) > 0$, and $d_0$ such that for all $d \ge d_0$,
  $$\mathbb{E}_d[W_{0,U}(t^*, y^*)] > C_0 e^{-c_1 (t^*)^\gamma}\,\mathbb{E}_d[Z_U(t^*, y^*)] > 0.$$
  Moreover, $\mathrm{Var}_d(Z_U(t_1,y_1;t_2,y_2)) = O_{t^*}(d^{-2})\,(\mathbb{E}_d[Z_U(t_1,y_1;t_2,y_2)])^2$ whenever $u(t_2-t_1, y_2-y_1) > 0$, so by finite recursion $W = I - Z^{-1}$ and Chebyshev's inequality,
  $$\lim_{d\to\infty} \mathbb{P}_d\!\left(\frac{|W_{0,U}(t^*, y^*)|}{|Z_U(t^*, y^*)|} > C_0 e^{-c_1 (t^*)^\gamma}\right) = 1.$$
  In particular, Assumption 1 (Eq. (B1) of `2611.12773`) with any $A(T) = O(T^\alpha)$ and $\lambda > 0$ cannot hold uniformly in $d$, even for individual typical U(1)-Haar circuits.

- **(c) Fixed-particle-number charge-augmented subspaces $S^{(r)}$ ($d \to \infty$ ensemble).** For any fixed integer $r \ge 0$, let $S^{(r)}$ be the retained subspace in the $Z$-monomial basis (Lemma 2) consisting of all single-wall-plus-charge configurations $(y, S_1, S_2)$ with $|S_1| + |S_2| \le 2r$ (dimension $O(N^{2r} t)$). For any $C_0, c_1 > 0$ and $\gamma > 1/2$, there exist $s \ge 1$, $T = 6s + 6r + 4$, $1 \le t_1 < t_2 = t_1 + s \le T$, and reachable $x_1, x_2 \in S^{(r)}$ strictly inside the causal diamond of $(0,0) \to (T,0)$ such that $Z^{(r)}(t_1, x_1; t_2, x_2) > 0$ and
  $$\frac{W^{(r)}(t_1, x_1; t_2, x_2)}{Z^{(r)}(t_1, x_1; t_2, x_2)} = \frac{f(s, y^*)}{u(s, y^*)} > C_0 e^{-c_1 s^\gamma}.$$
  In particular, Assumption 1 (Eq. (B1)) fails on $S^{(r)}$ for every fixed $r \ge 0$ in the $d \to \infty$ ensemble (and hence uniformly in $d$).

- **(d) Finite-range charge-augmented subspaces $S^{(\mathrm{loc}, R)}$ ($d \to \infty$ ensemble).** For any fixed integer $R \ge 0$, let $S^{(\mathrm{loc}, R)}$ retain all $(y, S_1, S_2)$ with $S_1 \cup S_2 \subseteq [w(y)-R, w(y)+R]$ (arbitrary particle number, $K_R = 4^{2R+1}$ relative configurations modulo wall translation). For any $C_0, c_1 > 0$ and $\gamma > 1/2$, the inequality
  $$W^{(\mathrm{loc}, R)}(t_1, x_1; t_2, x_2) \le C_0 e^{-c_1 (t_2 - t_1)^\gamma} Z^{(\mathrm{loc}, R)}(t_1, x_1; t_2, x_2)$$
  cannot hold for all reachable $x_1, x_2 \in S^{(\mathrm{loc}, R)}$ inside the causal diamond (with $t_2 - t_1 \ge 1$). In particular, Assumption 1 (Eq. (B1)) fails on $S^{(\mathrm{loc}, R)}$ for every fixed $R \ge 0$ in the $d \to \infty$ ensemble.

*(Remark on $q=2$ / fixed $d$: part (b) establishes failure for any fixed $C_0, c_1, \gamma > 1/2$ at all sufficiently large $d \ge d_0(C_0, c_1, \gamma)$; it does **not** prove the claim for a fixed finite $d$ such as $d=1$. Section 4 gives numerical evidence for $d=1, 2$.)*

---

## 3. Complete Proof

### Lemma 1 (Exact 4-copy gate and $d \to \infty$ limit with $O_t(d^{-2})$ error)
Define the 8 single-site U(1)-refined states $|p_{s_1, s_2}\rangle$ ($p \in \{+,-\}$, $s_1, s_2 \in \{0,1\}$) by
$$\langle (s_1,a_1)(s_1',a_1')(s_2,a_2)(s_2',a_2') | +_{s_1^0,s_2^0}\rangle = \delta_{s_1 s_1^0}\delta_{s_1' s_1^0}\delta_{s_2 s_2^0}\delta_{s_2' s_2^0}\delta_{a_1 a_1'}\delta_{a_2 a_2'},$$
$$\langle (s_1,a_1)(s_1',a_1')(s_2,a_2)(s_2',a_2') | -_{s_1^0,s_2^0}\rangle = \delta_{s_1 s_1^0}\delta_{s_2' s_1^0}\delta_{s_2 s_2^0}\delta_{s_1' s_2^0}\delta_{a_1 a_2'}\delta_{a_2 a_1'}.$$
Note $|p\rangle = \sum_{s_1, s_2} |p_{s_1, s_2}\rangle$. In the rescaled basis $|\tilde p_{s_1, s_2}\rangle := d^{-1}|p_{s_1, s_2}\rangle$, the single-site Gram matrix is
$$\langle \tilde p_{s_1,s_2} | \tilde p'_{t_1,t_2}\rangle = \delta_{s_1 t_1}\delta_{s_2 t_2}\bigl(\delta_{pp'} + d^{-1}\delta_{p\neq p'}\delta_{s_1 s_2}\bigr).$$

By Schur–Weyl duality on $U(D_0) \times U(D_1) \times U(D_2)$, the two-site average $E^{(d)} = \mathbb{E}[U^{\otimes 2,2}]$ projects onto the span of the invariant states $|\sigma^p_{Q, Q'}\rangle = \sum_{s_1+t_1=Q,\, s_2+t_2=Q'} |p_{s_1,s_2}, p_{t_1,t_2}\rangle$ ($Q, Q' \in \{0,1,2\}$, $p \in \{+,-\}$):
$$E^{(d)} = \sum_{Q \neq Q'} \frac{1}{D_Q D_{Q'}} \sum_{p\in\{+,-\}} |\sigma^p_{Q,Q'}\rangle\langle\sigma^p_{Q,Q'}| + \sum_{Q=0}^2 \sum_{p,p'\in\{+,-\}} \mathrm{Wg}_{S_2}(p^{-1}p'; D_Q)\,|\sigma^p_{Q,Q}\rangle\langle\sigma^{p'}_{Q,Q}|,$$
where $\mathrm{Wg}_{S_2}(e; D) = (D^2-1)^{-1}$ and $\mathrm{Wg}_{S_2}(\tau; D) = -D^{-1}(D^2-1)^{-1}$ for $D \ge 2$ (and $1$ for $D=1$). Thus the 64-dimensional span of $\{|\tilde p_{s_1,s_2}, \tilde p'_{t_1,t_2}\rangle\}$ is **exactly closed** under $E^{(d)}$. Evaluating matrix elements directly using $D_Q = \binom{2}{Q} d^2$:
1. **Bulk ($p = p'$):** $\langle\sigma^p_{Q,Q'} | \tilde p_{s_1,s_2}, \tilde p_{t_1,t_2}\rangle = d^2 \delta_{s_1+t_1,Q}\delta_{s_2+t_2,Q'}$, while $\langle\sigma^{-p}_{Q,Q}|\tilde p_{s_1,s_2},\tilde p_{t_1,t_2}\rangle = \delta_{s_1 s_2}\delta_{t_1 t_2}\delta_{s_1+t_1,Q}$. Hence
   $$E^{(d)} |\tilde p_{s_1,s_2}, \tilde p_{t_1,t_2}\rangle = E_{\mathrm{bulk}}|\tilde p_{s_1,s_2}, \tilde p_{t_1,t_2}\rangle + O(d^{-2}),$$
   where $E_{\mathrm{bulk}}$ preserves $p$ on both sites and independently randomizes $(s_1, t_1)$ uniformly given $Q = s_1+t_1$ and $(s_2, t_2)$ uniformly given $Q' = s_2+t_2$ (with $p$-flipping entries of size $O(d^{-2})$).
2. **Wall $(-, +)$:** $\langle\sigma^+_{Q,Q'}|\tilde -_{s_1,s_2}, \tilde +_{t_1,t_2}\rangle = d\,\delta_{s_1 s_2}\delta_{s_1+t_1,Q}\delta_{s_1+t_2,Q'}$, and $\langle\sigma^-_{Q,Q'}|\tilde -_{s_1,s_2}, \tilde +_{t_1,t_2}\rangle = d\,\delta_{t_1 t_2}\delta_{s_1+t_1,Q}\delta_{s_2+t_1,Q'}$. For $Q \neq Q'$ the factor is exact; for $Q=Q'$, $\mathrm{Wg}(e) + \mathrm{Wg}(\tau) = D_Q^{-2}(1 - D_Q^{-1})/(1 - D_Q^{-2}) = D_Q^{-2}(1 + O(d^{-2}))$. Hence
   $$E^{(d)}|\tilde -_{s_1,s_2}, \tilde +_{t_1,t_2}\rangle = \frac{1}{d}(E_R + E_L)|\tilde -_{s_1,s_2}, \tilde +_{t_1,t_2}\rangle + O(d^{-3}),$$
   where $E_R$ outputs $(+,+)$ with total weight $\delta_{s_1 s_2}$ and uniform charges with sums $(s_1+t_1, s_1+t_2)$, and $E_L$ outputs $(-,-)$ with total weight $\delta_{t_1 t_2}$ and uniform charges with sums $(s_1+t_1, s_2+t_1)$. By symmetry, $E^{(d)}|\tilde +, \tilde -\rangle = O(d^{-1})$.
3. **Dual block projector $P^{(d)} = |++\rangle\langle(++)^*| + |--\rangle\langle(--)^*|$:** With $q = 2d$, $\langle(pp)^*|\tilde p_{s_1,s_2}, \tilde p_{t_1,t_2}\rangle = \frac{d^2}{16d^4-1}(1 - \frac{1}{4d^4}\delta_{s_1 s_2}\delta_{t_1 t_2}) = \frac{1}{16d^2}(1 + O(d^{-4}))$, $\langle(-p,-p)^*|\tilde p_{s_1,s_2}, \tilde p_{t_1,t_2}\rangle = O(d^{-2})$, and $\langle(pp)^*|\tilde -_{s_1,s_2},\tilde +_{t_1,t_2}\rangle = O(d^{-3})$, so after multiplying by $|pp\rangle = d^2\sum|\tilde p,\tilde p\rangle$:
   $$P^{(d)}|\tilde p,\tilde p\rangle = P_\infty|\tilde p,\tilde p\rangle + O(d^{-2}), \qquad P^{(d)}|\tilde -,\tilde +\rangle = O(d^{-1}),$$
   where $P_\infty$ preserves $p$ and resets $(s_1,s_2,t_1,t_2)$ to the uniform distribution on $\{0,1\}^4$ (error $O(d^{-4})$ on $p\to p$, $O(d^{-2})$ on $p\to -p$).

(All four scaling constants are verified numerically in `verify_u1_dinf_output.txt` Section `[1]`: `bulk*d^2 -> 0.125 = 1/8`, `mp*d^3 -> 1.0`, `Psame*d^2 -> 0`, `Popp*d^2 -> 0.046875 = 3/64`, `Pmp*d -> 0.0625 = 1/16`, and single-gate leakage ratio $\|(1-\hat d)E|-,+\rangle\|^2 / \|E|-,+\rangle\|^2 \to 0.20000$.)

Now expand $\mathbb{E}_d[Z_U(t,y)]$ and $\mathbb{E}_d[W_{0,U}(t,y)]$ in the $\{|\tilde p_{s_1,s_2}\rangle\}$ basis across the $t$ layers of the pyramid (with layer $t$ acting trivially on $|D_y^*(t)\rangle$). Because every gate $E^{(d)}$ and every projector $P^{(d)}$ outputs block-paired spins $(p_1, p_1, \dots, p_{\tau-1}, p_{\tau-1})$, adding the fixed left/right boundaries $(-, +)$ feeds $(-, p_1), (p_1, p_2), \dots, (p_{\tau-1}, +)$ into layer $\tau$. Every such sequence has an **odd** number $N_{w,\tau} \in \{1,3,5,\dots\}$ of sign changes. Each sign-changing gate contributes $O(d^{-1})$, each sign-preserving-input gate that flips $(p,p)\to(-p,-p)$ contributes $O(d^{-2})$, and each block flip in $P^{(d)}$ or $|D_y^*(t)\rangle$ contributes $O(d^{-2})$. Therefore every history in the pyramid contributes $O(d^{-t})$ if and only if $N_{w,\tau}=1$ with zero bulk/projector/boundary flips at all layers $\tau=1,\dots,t$, and every other history is $O_t(d^{-t-2})$ (since any odd $N_{w,\tau} > 1$ adds $\ge 2$, and any flip adds $\ge 2$). Multiplying by $(d/2)^t$ leaves the exact limiting single-wall Markov evolution with bulk gate $E_{\mathrm{bulk}}$, wall gate $(E_R + E_L)/2$, and projector $P_\infty$ (exact for every fixed $t$ with error $O_t(d^{-2})$). $\square$

*(Remark: exact $O_t(d^{-2})$ convergence is confirmed with zero MPS truncation for $t=1,\dots,4$ and $d=1,2,4,8,16,32,100,\infty$ in `verify_u1_dinf_output.txt` Section `[2]`.)*

### Lemma 2 (Exact $Z$-monomial basis, positivity, and renewal equations)
On each active two-site block with charge bits $s = (s_{1L}, s_{1R}, s_{2L}, s_{2R}) \in \{0,1\}^4$, define the unnormalized two-site $d\to\infty$ operators $M_B = E_{\mathrm{bulk}}$, $M_R = 2 E_R$, $M_L = 2 E_L$, so that the rescaled layer applies $M_B$ on every non-wall pair and $\frac{1}{4}(M_R + M_L)$ on the wall pair $(w, w+1)$ (shifting $w \mapsto w-1, y \mapsto y$ for $M_R$ and $w \mapsto w+1, y \mapsto y+1$ for $M_L$). Notice that in the wall-centered frame, active pairs at step $\tau$ always satisfy $p \equiv w_{\tau-1} \pmod 2$ (since $w_\tau = w_{\tau-1} \pm 1$ flips parity each step), so the kernel is **strictly translation-invariant** in $w$.

Define the Walsh–Hadamard transform $H_{m, s} = (-1)^{\sum_{k: m_k = 1} s_k}$ ($m \in \{0,1\}^4$), representing a weight function $\rho(s)$ by its $Z$-monomial coefficients $c_m = \sum_s H_{m,s} \rho(s)$ (with $m$ identifying a pair of subsets $(S_1, S_2)$). In this basis,
$$Z_B = \frac{1}{16} H M_B H^T, \qquad Z_R = \frac{1}{16} H M_R H^T, \qquad Z_L = \frac{1}{16} H M_L H^T.$$
Direct evaluation (checked in `verify_u1_dinf_output.txt` Section `[3]`, and tabulated in `z_tables.h`) establishes:
1. $Z_B, Z_R, Z_L$ are **entrywise nonnegative** ($\min = 0$), with all row and column sums equal to $1, 2, 2$ respectively. Hence $T = \frac{1}{4}(Z_R + Z_L)$ (with $Z_B$ on bulk pairs) is an exact **doubly stochastic Markov chain** with zero sign problem.
2. $Z_B$ strictly conserves $(|S_1|, |S_2|)$ separately (two independent lazy simple exclusion / interchange walks); $Z_R, Z_L$ conserve $(|S_1|+|S_2|) \bmod 2$.
3. $c_{\emptyset, \emptyset} = \sum_s \rho(s)$ is the total weight in wall sector $y$, and $I - P_\infty$ sets $c_{\emptyset, \emptyset} := 0$ in each sector $y$ while leaving all $(S_1, S_2) \neq (\emptyset, \emptyset)$ unchanged.

By nonnegativity, $u(t,y) = \mathbb{P}((S_1(t),S_2(t)) = (\emptyset,\emptyset),\, y_t = y) \ge 0$ and $f(t,y) = \mathbb{P}((S_1(r),S_2(r)) \neq (\emptyset,\emptyset)\ \forall 1\le r < t,\; (S_1(t),S_2(t)) = (\emptyset,\emptyset),\, y_t = y) \ge 0$. Decomposing at the first return time $s \in \{1,\dots,t\}$ to $(\emptyset,\emptyset)$ gives
$$u_t = \sum_{s=1}^t f_s u_{t-s}, \qquad u(t,y) = \sum_{s=1}^t \sum_{y'=0}^s f(s,y') u(t-s, y-y'),$$
with $u(0,0)=1$, $f(1,0)=f(1,1)=1/4$, and $f_1 = 1/2$. $\square$

### Lemma 3 (Exact $s$-basis coincidence identity and subexponential sandwich on $u_t$)
Start an infinite 1D chain with two independent i.i.d. $\mathrm{Bern}(1/2)$ configurations $s_1(\cdot,0), s_2(\cdot,0)$, wall position $w_0 = 0$, and $y_0 = 0$. At each step $r = 1,\dots,t$:
1. Sample $h_r \in \{0,1\}$ independently and uniformly (prob $1/2$), set $c_r := w_{r-1} + h_r$, and check $s_1(c_r, r-1) = s_2(c_r, r-1)$.
2. Apply independent unbiased swap coins $\eta_1(r), \eta_2(r)$ on all pairs $(p, p+1)$ with $p \equiv w_{r-1} \pmod 2$ (including the wall pair $(w_{r-1}, w_{r-1}+1)$) to obtain $s_1(\cdot, r), s_2(\cdot, r)$.
3. Update $w_r = w_{r-1} + (2h_r - 1)$ and $y_r = y_{r-1} + h_r$.

On the event $\{s_1(c_r, r-1) = s_2(c_r, r-1)\}$, setting $s_2(c_r) := s_1(c_r)$ (as in $E_R$ for $h_r=0$ and $E_L$ for $h_r=1$) is a no-op; bulk pairs outside the wall cone preserve the i.i.d. $\mathrm{Bern}(1/2)$ product measure, so prepending fresh uniform sites in the pyramid is identical in law to the infinite chain. Since $\frac{1}{2} E_R + \frac{1}{2} E_L = \mathbb{E}_{h}[\mathbf{1}[s_1(w+h)=s_2(w+h)] \cdot E_{\mathrm{bulk}}]$, we obtain the exact identity
$$u(t, y) = \mathbb{P}_{\mathrm{pure}}\!\left(y_t = y \;\text{ and }\; s_1(c_r, r-1) = s_2(c_r, r-1)\ \forall\, 1 \le r \le t\right), \tag{1}$$
and $u_t = \sum_y u(t,y)$ drops the constraint $y_t = y$. (Verified at $t=1,\dots,4$ against exact enumeration and $t=1,\dots,6$ in `verify_u1_dinf_output.txt` Sections `[3]–[4]`.)

**Shifted-position SRW potential.** Track any single tagged walker $X(r)$ under the alternating-parity pure interchange process ($\eta_1$ or $\eta_2$). Define $\sigma(r) = +1$ if $X(r)$ is the left site of its upcoming active pair at step $r+1$ (i.e., $X(r) \equiv w_r \pmod 2$), and $\sigma(r) = -1$ if it is the right site. Set $\tilde X(r) := X(r) + \frac{1}{2}\sigma(r)$. Then $|\tilde X(r) - X(r)| = \frac{1}{2}$ always, and if $X(r)$ belongs to active pair $(p, p+1)$:
- staying at $X(r+1) = p$ places it as the right site of $(p-1, p)$ at step $r+2$, so $\tilde X(r+1) = p - \frac{1}{2} = \tilde X(r) - 1$;
- moving to $X(r+1) = p+1$ places it as the left site of $(p+1, p+2)$ at step $r+2$, so $\tilde X(r+1) = p + \frac{3}{2} = \tilde X(r) + 1$.
Thus $\tilde X(r) - \tilde X(0)$ is an **exact** simple random walk with i.i.d. $\pm 1$ increments (and the identical argument holds in backward time).

**Lower bound ($t \ge 64$).** Set $L = \lceil 4\sqrt{t\ln t}\rceil + 4$ and $h_w = \lfloor L/2\rfloor - 2$. Consider the three mutually independent events:
- $A_1$: $s_1(j,0) = s_2(j,0) = 0$ for all $j \in [-L, L]$, so $\mathbb{P}(A_1) = 4^{-(2L+1)}$.
- $A_2$: $\max_{0\le r\le t} |w_r| \le h_w$. By the reflection principle and Hoeffding's inequality for $\pm 1$ steps ($\mathbb{P}(w_t \ge a) \le e^{-a^2/(2t)}$), since $h_w + 1 \ge 2\sqrt{t\ln t}$,
  $$\mathbb{P}(A_2^c) \le 4\mathbb{P}(w_t \ge h_w + 1) \le 4 e^{-2\ln t} = 4 t^{-2} \le \frac{1}{4} \quad (t \ge 64).$$
- $A_3$: no initial `1` at $L < |j| \le L + t$ (in either copy; at most $4t$ walkers) ever enters $[-L/2, L/2]$ during $0 \le r \le t$. Entering $[-L/2, L/2]$ requires $|\tilde X(r) - \tilde X(0)| \ge (L+1) - (L/2 + 1/2) - 1/2 = L/2 > 2\sqrt{t\ln t}$, so by reflection, Hoeffding, and a union bound,
  $$\mathbb{P}(A_3^c) \le 4t \cdot 4 e^{-2\ln t} = \frac{16}{t} \le \frac{1}{4} \quad (t \ge 64).$$

Initial `1`s at $|j| > L+t$ cannot reach $[-L/2, L/2]$ by speed-$1$ locality. On $A_1 \cap A_2 \cap A_3$, every site in $[-L/2, L/2]$ remains `0` in both copies for all $0 \le r \le t$, and every checked site $c_r = w_{r-1} + h_r \in [-h_w, h_w + 1] \subseteq [-L/2, L/2]$. Hence
$$u_t \ge \mathbb{P}(A_1)\mathbb{P}(A_2)\mathbb{P}(A_3) \ge \frac{9}{16}\,4^{-(2L+1)}.$$
For even $t \ge 64$, using $\binom{2n}{n} 2^{-2n} \ge \frac{1}{2\sqrt{n}} = \frac{1}{\sqrt{2t}}$ (by induction on $n \ge 1$), $\mathbb{P}(A_2 \cap \{w_t = 0\}) \ge \frac{1}{\sqrt{2t}} - \frac{4}{t^2} \ge \frac{1}{2\sqrt{t}}$, giving $u(t, t/2) \ge \frac{3}{8\sqrt{t}}\,4^{-(2L+1)} = \exp(-O(\sqrt{t\ln t}))$.

**Upper bound ($t \ge 512$).** Condition on $(w, h)$, all swap coins $\eta_1, \eta_2$, and $s_2(0)$; only $s_1(0) \sim \mathrm{i.i.d.\ Bern}(1/2)$ remains random. For each $r \in \{1,\dots,t\}$, let $J(r) \in \mathbb{Z}$ be the initial site of the copy-1 particle sitting at $(c_r, r-1)$. Then $u_t = \mathbb{E}[2^{-R(t)}]$, where $R(t) = |\{J(1),\dots,J(t)\}|$.

Set $M = \lfloor t^{1/3}/4\rfloor \ge 2$, $\Delta = \lfloor t/M\rfloor$, $K = \lfloor M/2\rfloor$, and $t_m = m\Delta$ ($m=1,\dots,M$). Note $M \le t^{1/3}/4 \implies t/M \ge 64 M^2 \implies \Delta \ge 63 M^2$. Let $\mathcal{F}_m = \sigma(w, h, \eta_1(1),\dots,\eta_1(t_m-1))$ and let $\mathrm{RED}(t_{m-1})$ be the set of sites at slice $t_{m-1}-1$ carrying labels in $\{J(1),\dots,J(t_{m-1})\}$ (empty for $m=1$). Because $\eta_1$ is a bijection at every step, $|\mathrm{RED}(t_{m-1})| = R(t_{m-1})$.

For each $m \ge 2$, trace the particle at $(c_{t_m}, t_m - 1)$ backward through the $\Delta$ independent layers $\tau = t_m-1, \dots, t_{m-1}$ to site $X_m(t_{m-1}-1)$. Its shifted coordinate executes an exact $\Delta$-step unbiased $\pm 1$ SRW independent of $\mathcal{F}_{m-1}$. Using $\binom{\Delta}{\lfloor \Delta/2\rfloor}2^{-\Delta} \le \Delta^{-1/2}$ (for $\Delta=2n$: $\le (\pi n)^{-1/2} < \Delta^{-1/2}$; for $\Delta=2n+1$: $\frac{2n+1}{2n+2}\binom{2n}{n}2^{-2n} \le \frac{2n+1}{2n+2}(\pi n)^{-1/2} < (2n+1)^{-1/2}$ since $(2n+1)^3 < 4\pi n(n+1)^2$ for all $n \ge 1$) and the fact that each value of $\tilde X_m$ maps to at most two integer sites (conservatively; in fact parity fixes $\sigma_{\mathrm{bwd}}$ uniquely so $\Delta^{-1/2}$ already holds),
$$\max_{x \in \mathbb{Z}} \mathbb{P}\bigl(X_m(t_{m-1}-1) = x \mid \mathcal{F}_{m-1}\bigr) \le \frac{2}{\sqrt{\Delta}}.$$
Define the $\mathcal{F}_m$-measurable indicator $Y_m := \mathbf{1}[X_m(t_{m-1}-1) \notin \mathrm{RED}(t_{m-1}) \text{ or } R(t_{m-1}) \ge K]$ (with $Y_1 = 1$). On $\{R(t_{m-1}) < K\}$, $\mathbb{P}(Y_m = 0 \mid \mathcal{F}_{m-1}) \le \frac{2K}{\sqrt{\Delta}} \le \frac{M}{\sqrt{63}\,M} < \frac{1}{4}$, so $\mathbb{P}(Y_m = 1 \mid \mathcal{F}_{m-1}) \ge \frac{3}{4}$ always. Since $\{R(t) < K\} \subseteq \{\sum_{m=1}^M Y_m < K\}$ and $K \le M/2$, coupling to i.i.d. $\mathrm{Bern}(3/4)$ variables and applying Hoeffding gives
$$\mathbb{P}(R(t) < K) \le \mathbb{P}(\mathrm{Binom}(M, 3/4) < M/2) \le e^{-2M(1/4)^2} = e^{-M/8}.$$
Therefore, using $K \ge (M-1)/2$, $\frac{\ln 2}{2} > \frac{1}{8}$, and $M > t^{1/3}/4 - 1$,
$$u_t = \mathbb{E}[2^{-R(t)}] \le 2^{-K} + e^{-M/8} \le \sqrt{2}\,2^{-M/2} + e^{-M/8} \le 3 e^{-M/8} \le 3 e^{1/8} e^{-t^{1/3}/32} < 4 e^{-t^{1/3}/32}. \quad \square$$

### Proof of Theorem 1(b) (Unmodified subspace $S^{(0)}$ and typical-circuit corollary)
By Lemma 3, $U := \sum_{t=0}^\infty u_t < \infty$. Summing the renewal equation $u_t = \sum_{s=1}^t f_s u_{t-s}$ over $t \ge 1$ gives $U - 1 = p U$, where $p := \sum_{s=1}^\infty f_s$; thus $p = 1 - 1/U < 1$ unconditionally.

Suppose for contradiction that $f_s \le C_0 e^{-c_1 s^\gamma} u_s$ for all $s \ge 1$ with some $C_0, c_1 > 0$ and $\gamma > 1/2$. Fix $\beta \in (1/2, \min(\gamma, 1))$ (strict inequality $\beta < \gamma$, so $c s^\beta - c_1 s^\gamma \to -\infty$ for all $c > 0$). For every $c > 0$, $\tilde f_s(c) := e^{c s^\beta} f_s \le C_0 e^{c s^\beta - c_1 s^\gamma} u_s$ is summable, and $F(c) := \sum_{s=1}^\infty \tilde f_s(c) \to p < 1$ as $c \to 0^+$ by dominated convergence. Pick $c > 0$ such that $F(c) < 1$. Because $(s + r)^\beta \le s^\beta + r^\beta$ for $0 < \beta \le 1$, the sequence $\tilde u_t := e^{c t^\beta} u_t$ satisfies $\tilde u_t \le \sum_{s=1}^t \tilde f_s(c) \tilde u_{t-s}$ for all $t \ge 1$. Summing from $t=0$ to $M$ gives $\sum_{t=0}^M \tilde u_t \le 1 + F(c)\sum_{t=0}^M \tilde u_t$, hence $u_t \le (1 - F(c))^{-1} e^{-c t^\beta}$ for all $t \ge 0$. Since $\beta > 1/2$, this contradicts the lower bound $u_t \ge \frac{9}{16} 4^{-(2\lceil 4\sqrt{t\ln t}\rceil + 9)}$ of Lemma 3.

Hence there exists $t^* \ge 1$ with $f_{t^*} > 2 C_0 e^{-c_1 (t^*)^\gamma} u_{t^*}$. By the mediant inequality ($u, f \ge 0$), there exists $y^* \in \{0,\dots,t^*\}$ with $u(t^*, y^*) > 0$ and $f(t^*, y^*)/u(t^*, y^*) > 2 C_0 e^{-c_1 (t^*)^\gamma}$. By Lemma 1, $\mathbb{E}_d[W_{0,U}(t^*,y^*)]/\mathbb{E}_d[Z_U(t^*,y^*)] \to f(t^*,y^*)/u(t^*,y^*) > 2 C_0 e^{-c_1(t^*)^\gamma}$, so the ensemble inequality holds for all $d \ge d_0$.

**Typical-circuit concentration ($S_4$ geodesic gap).** Assume $d \ge 2$ so that $D_q \ge d^2 \ge 4 = \max m_q$ and all $S_{m_q}$ Weingarten functions below are nonsingular. To evaluate $\mathbb{E}_d[Z_U(t_1, y_1; t_2, y_2)^2]$, apply the 8-copy twirl $\mathbb{E}[U^{\otimes 4,4}]$ on copies $A = \{1,2\}$ and $B = \{3,4\}$ at each gate of the pyramid of depth $t = t_2 - t_1$. On each gate $g$, partitioning $\{1,2,3,4\} = \bigsqcup_{q=0}^2 S_q$ by ket charge $Q_a = q$ ($m_q = |S_q|$, $\sum m_q = 4$), a permutation pair $(\pi_g, \sigma_g) \in S_4 \times S_4$ with $\pi_g(S_q) = \sigma_g(S_q)$ carries Weingarten weight
$$\prod_{q: m_q \ge 1} \mathrm{Wg}_{S_{m_q}}(\pi_g|_{S_q}^{-1}\sigma_g|_{S_q}; D_q) = \left(\prod_q D_q^{-m_q}\right)\!\bigl(\mathrm{Moeb}(\pi_g^{-1}\sigma_g) d^{-2 d(\pi_g, \sigma_g)} + O(d^{-2 d(\pi_g,\sigma_g)-4})\bigr),$$
where $d(\pi, \sigma) := 4 - \#\mathrm{cycles}(\pi^{-1}\sigma)$ is the Cayley distance on $S_4$ (additive over disjoint blocks $S_q$) and $D_q \in \{d^2, 2d^2\}$. Contracting the neutral $\mathbb{C}^d$ indices with parent outputs $(a_{\tau-1,g-1}, a_{\tau-1,g})$ contributes $d^{8 - d(\sigma_g, a_{\tau-1,g-1}) - d(\sigma_g, a_{\tau-1,g})}$, and each bottom-cut block $b_g \in \{e, \eta_{AB}\}$ expanded into $b_g^{(f)} \in S_2(A)\times S_2(B)$ carries $(-q^{-2})^{d(b_g, b_g^{(f)})}/(q^4-1)^2 = O(d^{-8 - 2d(b_g, b_g^{(f)})})$. Summing the negative $d$-exponents across layers $\tau = 1,\dots,t-1$ and the bottom cut $\tau = t$ yields
$$E = \sum_{\tau=1}^{t-1}\sum_{g=1}^{\tau}\bigl[d(\sigma_{\tau,g}, a_{\tau-1,g-1}) + d(\sigma_{\tau,g}, a_{\tau-1,g}) + 2d(\pi_{\tau,g}, \sigma_{\tau,g})\bigr] + \sum_{g=1}^t\bigl[d(a_{t-1,g-1}, b_g^{(f)}) + d(b_g^{(f)}, a_{t-1,g}) + 2d(b_g, b_g^{(f)})\bigr].$$
By the triangle inequality, each layer contributes $\ge d(\eta_{AB}, e) = 2$, so $E \ge 2t$. Exhaustive check over all $24$ permutations in $S_4$ (`verify_u1_dinf_output.txt` Section `[5]`) shows
$$\min_{a,b \in S_2(A)\times S_2(B),\;\pi \notin S_2(A)\times S_2(B)} \bigl[d(a,\pi) + d(\pi,b) - d(a,b)\bigr] = 2.$$
Therefore, if any $\pi_{\tau,g}$ or $\sigma_{\tau,g}$ leaves $S_2(A)\times S_2(B)$, the earliest such layer $\tau_0$ incurs cost $\ge 4$ (either via $\sigma_{\tau_0,g} \notin S_2(A)\times S_2(B)$ or via $2d(\pi_{\tau_0,g},\sigma_{\tau_0,g}) \ge 2$), giving $E \ge 2t + 2$. When all $\pi_{\tau,g}, \sigma_{\tau,g} \in S_2(A)\times S_2(B)$, the leading Weingarten term factorizes exactly into the $S_2(A) \times S_2(B)$ product $\mathrm{Wg}_{S_2(A)}\mathrm{Wg}_{S_2(B)}$ up to relative error $O(d^{-4})$. Since there are finitely many terms for fixed $t$, $\mathbb{E}_d[Z_U(t_1,y_1;t_2,y_2)^2] = (\mathbb{E}_d[Z_U(t_1,y_1;t_2,y_2)])^2 + O_t(d^{-2t-2})$. Because $(\mathbb{E}_d[Z_U])^2 = (2/d)^{2t}(u(t_2-t_1, y_2-y_1)^2 + O_t(d^{-2}))$, we get $\mathrm{Var}_d(Z_U)/(\mathbb{E}_d[Z_U])^2 = O_t(d^{-2}) \to 0$ whenever $u(t_2-t_1, y_2-y_1) > 0$ (and $Z_U(t_1,y_1;t_2,y_2) = O_t(d^{-t})$ in $L^2$ even when $u = 0$). Finally, by the finite recursion
$$w_U(t,y) = z_U(0,0;t,y) - \sum_{s=1}^{t-1}\sum_{y'=0}^s w_U(s,y') z_U(s,y';t,y)$$
for $z_U = (d/2)^{t_2-t_1}Z_U$ and $w_U = (d/2)^t W_{0,U}$, convergence in probability of all $O((t^*)^4)$ entries $z_U(t_1,y_1;t_2,y_2) \to u(t_2-t_1, y_2-y_1)$ implies $(z_U(t^*,y^*), w_U(t^*,y^*)) \xrightarrow{P} (u(t^*,y^*), f(t^*,y^*))$, hence $\mathbb{P}_d(|W_{0,U}(t^*,y^*)|/|Z_U(t^*,y^*)| > C_0 e^{-c_1(t^*)^\gamma}) \to 1$. $\square$

*(Numeric note: exact sampling at $t=2, y=1$ in `verify_u1_dinf_output.txt` Section `[5]` finds the actual concentration is even faster: $\mathrm{std}(Z_1)/\mathbb{E}[Z_1] = 0.509, 0.107, 0.0238, 0.0104$ for $d=1,2,4,6$, scaling as $O(d^{-2})$.)*

### Proof of Theorem 1(c) (Fixed-particle-number subspaces $S^{(r)}$)
Fix $r \ge 0$, and let $s \ge 1, y^* \in \{0,\dots,s\}$ be chosen by Theorem 1(b) so that $u(s, y^*) > 0$ and $f(s, y^*)/u(s, y^*) > C_0 e^{-c_1 s^\gamma}$. Set $t_1 = 3s + 3r + 2$, $t_2 = t_1 + s = 4s + 3r + 2$, and $T = 6s + 6r + 4$. Define $x_1 = (y_1, S_1, S_2) \in S^{(r)}$ with wall position $w_1 = -s - r$ (so $y_1 = (t_1 + w_1)/2 = s + r + 1$) and $S_1 = S_2 = \{s+1, \dots, s+r\}$ (empty if $r=0$).

1. **Reachability inside $S^{(r)}$ and the causal diamond:** From $(0, (0, \emptyset, \emptyset))$, increment the wall position $w \mapsto w+1$ ($Z_L$ hop, $y \mapsto y+1$) for $s$ steps to $w = s$; if $r \ge 1$, emit $r$ contiguous pairs using $Z_L[10,0]=1/4$ (creating $\{s+1\}$ and shifting $w \to s+1$) followed by $r-1$ steps of $Z_L[15,5]=1$ (reaching $S_1=S_2=\{s+1,\dots,s+r\}$, $w=s+r$); step back ($Z_R$ hop, $w \mapsto w-1$) using $Z_R[5,5]=1/4$ and $r-1$ steps of $Z_R[15,15]=1$ to $w=s$; take $2s+r$ $Z_R$ steps ($w \mapsto w-1$) to $w=-s-r$ (all active bulk pairs touching $\{s+1,\dots,s+r\}$ have inputs $5, 10$, or $15$, whose diagonal $Z_B$ entries are $1/4, 1/4, 1 > 0$, verified in `verify_u1_dinf_output.txt` Section `[3]`); take one $Z_L$ and one $Z_R$ step to reach $t_1 = 3s+3r+2$. Throughout this path $|S_1|+|S_2| \le 2r$, so $Z^{(r)}(0, D_0; t_1, x_1) > 0$.
2. **Exact disjoint-light-cone factorization on $[t_1, t_2]$:** Over the $s$ steps from $t_1$ to $t_2$, the wall gate touches only sites in $[w_1 - s, w_1 + s] = [-2s-r, -r]$, while the $r$ bulk pairs starting in $[s+1, s+r]$ touch only sites in $[1, 2s+r]$. Since $-r < 1$ (separated by $\ge r+1$ sites), the $s$-step evolution factorizes exactly as $T_{\mathrm{wall}} \otimes T_{\mathrm{bulk}}$. Moreover, all wall positions $w_2 \in [-2s-r, -r]$ and particle positions lie strictly inside $[-(T-t_2), T-t_2] = [-(2s+3r+2), 2s+3r+2]$.
3. **Exact equality of ratios:** By Lemma 2, $Z_B$ strictly conserves $(|S_1|, |S_2|)$, so throughout $[t_1, t_2]$ the bulk sector maintains $|S_1(\tau)| + |S_2(\tau)| = 2r$ deterministically. Therefore, at every slice $\tau \in [t_1, t_2]$, the combined configuration lies in $S^{(r)}$ **if and only if** the wall subsystem is in $(\emptyset, \emptyset)$! Taking $x_2 = (y_1 + y^*, S_1, S_2)$ gives $P_{\mathrm{bulk}}(S_1 \to S_1) P_{\mathrm{bulk}}(S_2 \to S_2) > 0$ (via diagonal $Z_B$ entries $\ge 1/4$) and identically
   $$Z^{(r)}(t_1, x_1; t_2, x_2) = u(s, y^*)\,P_{\mathrm{bulk}}(S_1\to S_1)^2, \qquad W^{(r)}(t_1, x_1; t_2, x_2) = f(s, y^*)\,P_{\mathrm{bulk}}(S_1\to S_1)^2,$$
   so $W^{(r)}/Z^{(r)} = f(s, y^*)/u(s, y^*) > C_0 e^{-c_1 s^\gamma}$. Since $s = \Theta(T)$, Assumption 1 with any $A(T)=O(T^\alpha)$ and $\lambda > 0$ also fails for every fixed $r \ge 0$. $\square$

### Proof of Theorem 1(d) (Finite-range subspaces $S^{(\mathrm{loc}, R)}$)
Fix $R \ge 0$, and index relative configurations $\sigma = (S_1, S_2)$ supported in $[-R, R]$ around the wall $w$ ($K_R = 4^{2R+1}$ states). Let $\mathcal{R}_R$ be the subset of states reachable from $0 = (\emptyset, \emptyset)$ in finite time ($t(\sigma) \le t_0(R) < \infty$). By wall-translation invariance (Lemma 2), define the $|\mathcal{R}_R| \times |\mathcal{R}_R|$ nonnegative matrices
$$Z_t[\sigma_2, \sigma_1] := \sum_{y_2} Z(0, (0, \sigma_1); t, (y_2, \sigma_2)), \qquad W_s[\sigma_2, \sigma_1] := \sum_{y_2} W^{(\mathrm{loc}, R)}(0, (0, \sigma_1); s, (y_2, \sigma_2)).$$
They satisfy the exact matrix renewal equation $Z_t = I\delta_{t,0} + \sum_{s=1}^t Z_{t-s} W_s$ (note $Z_t[0, 0] = u_t$ exactly, and intermediate states of any path from $0$ to $\mathcal{R}_R$ remain in $\mathcal{R}_R$).

**Uniform Fourier upper bound on $Z_t$.** For a final wall position $w_2 = 2y_2 - t$, let $I_{w_2} = [w_2 - R, w_2 + R]$ ($|I_{w_2}| = 2R+1$). For any initial state $\sigma_1 = (S_1, S_2) \neq 0$, define the nonnegative initial density $\rho_0(s_1, s_2) = 4^{-N}(1 + Z_1^{S_1} Z_2^{S_2}) \in [0, 2\cdot 4^{-N}]$ (and for $\sigma_1 = 0$, take $\rho_0 = 4^{-N}$ directly, giving $4^{2R+1} u_t$ below), whose $Z$-coefficients are $c_0 = 1$ and $c_{\sigma_1} = 1$ (others $0$). Because the pure-interchange + coincidence evolution of Lemma 3 is linear and preserves pointwise nonnegativity, $(T^t \rho_0)(s_1, s_2) \le 2 (T^t \mathrm{Unif})(s_1, s_2)$ pointwise. Summing over all $y_2$ and all $\sigma_2$ supported in $I_{w_2}$ (Walsh–Hadamard inversion):
$$\sum_{\sigma_2 \in \mathcal{R}_R} Z_t[\sigma_2, \sigma_1] \le \sum_{y_2} \sum_{\sigma_2 \subseteq I_{w_2}} \bigl(c_{\sigma_2}(T^t \mathrm{Unif}) + c_{\sigma_2}(T^t \rho_{\sigma_1})\bigr) = 4^{2R+1} \sum_{y_2} \sum_{s: s_1=s_2=0 \text{ on } I_{w_2}} (T^t \rho_0)(s, y_2) \le 2\cdot 4^{2R+1} \sum_{y_2} u(t, y_2) = 2\cdot 4^{2R+1} u_t.$$
(For $\sigma_1 = 0$, $u_t \le \sum_{y_2}\sum_{\sigma_2 \subseteq I_{w_2}} Z(0,(0,0); t, (y_2,\sigma_2)) \le 4^{2R+1} u_t$; checked for $R=1, t=1,2,3$ in `verify_u1_dinf_output.txt` Section `[3]`.) By Lemma 3, $Z_t \to 0$ entrywise as $t \to \infty$ (in fact $O_R(e^{-t^{1/3}/32})$, so $Z(1) = \sum_{t=0}^\infty Z_t < \infty$).

**Contradiction.** Suppose $W_s \le C_0 e^{-c_1 s^\gamma} Z_s$ entrywise for all $s \ge 1$ with $\gamma > 1/2$ (implied by Assumption 1 on $S^{(\mathrm{loc}, R)}$, placing $t_1 = \max(1, t(\sigma_1)) \le t_0(R)+1$, $t_2 = t_1 + s$, and $T = 2t_0(R) + 2s + 2R + 4$ so every $y_2 \in [y_1, y_1+s]$ and $\sigma_2 \in \mathcal{R}_R$ lies strictly inside the causal diamond of $(0,0) \to (T,0)$). Then $W(z) := \sum_{s=1}^\infty z^s W_s$ converges entrywise for all $z \in [0, 1]$ with finite first moment $\sum_{s=1}^\infty s W_s < \infty$, and $Z(z) := \sum_{t=0}^\infty z^t Z_t = (I - W(z))^{-1}$ for all $|z| < 1$. Let $\rho = \rho(W(1))$ be the spectral radius of $W(1) \ge 0$.
- If $\rho > 1$, continuity of $\rho(W(z))$ on $[0,1]$ (with $\rho(W(0))=0$) gives $z_* \in (0,1)$ with $\rho(W(z_*))=1$, contradicting boundedness/convergence of $Z(z_*)$.
- If $\rho = 1$, letting $z \to 1^-$ in $Z(z)(I - W(z)) = I$ directly gives $Z(1)(I - W(1)) = I$ (since $Z(1) = \sum_{t=0}^\infty Z_t < \infty$ by Lemma 3's $O_R(e^{-t^{1/3}/32})$ bound), immediately contradicting singularity of $I - W(1)$! (Equivalently, placing $W(1)$ in block-upper-triangular Frobenius normal form and taking an irreducible diagonal block $W^{(a)}(1)$ with $\rho(W^{(a)}(1)) = 1$, let $v > 0$ satisfy $v^T W^{(a)}(1) = v^T$, and for $z \in (0,1)$ let $u(z) \ge 0$ ($\|u(z)\|_1 = 1$) satisfy $W^{(a)}(z) u(z) = \lambda(z) u(z)$ with $\lambda(z) < 1$. Then $(1 - \lambda(z)) v^T u(z) = v^T(W^{(a)}(1) - W^{(a)}(z)) u(z) = \sum_{s=1}^\infty (1 - z^s) v^T W_s^{(a)} u(z) \le (1 - z) M$ with $M := \|v^T \sum_{s=1}^\infty s W_s^{(a)}\|_\infty < \infty$, giving $(1 - z) v^T Z^{(a)}(z) u(z) \ge (\min_i v_i)^2 / M > 0$, contradicting $(1-z)Z^{(a)}(z) \to 0$.)
- If $\rho < 1$, fix $\beta \in (1/2, \min(\gamma, 1))$. Then $\tilde W(c) := \sum_{s=1}^\infty e^{c s^\beta} W_s$ converges for all $c > 0$ and $\tilde W(c) \to W(1)$ as $c \to 0^+$. Choose $c > 0$ so that $\rho(\tilde W(c)) < 1$. By subadditivity $(s+r)^\beta \le s^\beta + r^\beta$, $\tilde Z_t := e^{c t^\beta} Z_t$ obeys $\tilde Z_t \le I\delta_{t,0} + \sum_{s=1}^t \tilde Z_{t-s}\tilde W_s$ entrywise. Summing $t=0,\dots,N$ gives $S_N(I - \tilde W(c)) \le I$; multiplying on the right by $(I - \tilde W(c))^{-1} = \sum_{k=0}^\infty \tilde W(c)^k \ge 0$ yields $S_N \le (I - \tilde W(c))^{-1}$ entrywise for all $N$. Hence $u_t = Z_t[0,0] \le [(I - \tilde W(c))^{-1}]_{0,0} e^{-c t^\beta}$, contradicting Lemma 3's lower bound $u_t \ge \exp(-O(\sqrt{t\ln t}))$. $\square$

---

## 4. Numerical Results and Convergence Tables

### 4.1 Exact $d \to \infty$ $Z$-basis Markov chain: `r = 0` and `r = 1, 2, 3` (`u1_dinf_mc_output.txt`)
Compiled with `gcc -O3` using full 128-bit random bulk masks (exact for $T \le 62$). On $\tau = 1,\dots,4$, MC agrees with exact enumeration to $\sim 5 \times 10^{-4}$ (e.g., $\tau=4$: `cZ*4^4 = 1.00160, 5.94676, 10.70632, 5.93978, 0.99987` vs exact `1, 5.9375, 10.71094, 5.9375, 1`; `cW0*4^4 = 0, 0.06305, 0.71189, 0.06201, 0` vs exact `0, 0.0625, 0.71094, 0.0625, 0`).

**Unmodified subspace $S^{(0)}$ (`r = 0`, $T = 40$, $N = 6 \times 10^7$):**

| $\tau$ | $u_\tau$ (all) | $f_\tau$ (all) | $f_\tau / u_\tau$ (all) | $u(\tau, x=0)$ | $f(\tau, x=0)$ | $f/u$ ($x=0$) | `cntW0` | $\langle n_Z \rangle$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `2.8127e-1` | `3.1305e-2` | `0.11130 ± 0.00008` | `1.5626e-1` | `3.1305e-2` | `0.20034 ± 0.00013` | 1878306 | 1.750 |
| 4 | `9.6072e-2` | `3.2693e-3` | `0.03403 ± 0.00008` | `4.1822e-2` | `2.7808e-3` | `0.06649 ± 0.00016` | 166849 | 2.922 |
| 8 | `1.3929e-2` | `3.5372e-4` | **`0.02539 ± 0.00017`** | `4.7961e-3` | `2.1992e-4` | **`0.04585 ± 0.00039`** | 13195 | 4.676 |
| 12 | `2.5050e-3` | `7.7150e-5` | `0.03080 ± 0.00045` | `7.7257e-4` | `3.9217e-5` | `0.05076 ± 0.00102` | 2353 | 6.059 |
| 16 | `5.5387e-4` | `2.1433e-5` | `0.03870 ± 0.00106` | `1.6072e-4` | `9.2833e-6` | `0.05776 ± 0.00238` | 557 | 7.236 |
| 20 | `1.4648e-4` | `7.4333e-6` | `0.05075 ± 0.00234` | `4.0900e-5` | `2.9333e-6` | `0.07172 ± 0.00521` | 176 | 8.280 |
| 24 | `4.4667e-5` | `2.5500e-6` | `0.05709 ± 0.00448` | `1.2217e-5` | `9.0000e-7` | `0.07367 ± 0.00965` | 54 | 9.227 |
| 28 | `1.5817e-5` | `1.0667e-6` | `0.06744 ± 0.00814` | `4.4000e-6` | `4.0000e-7` | `0.09091 ± 0.01769` | 24 | 10.101 |
| 32 | `5.4667e-6` | `3.8333e-7` | `0.07012 ± 0.01410` | `1.6000e-6` | `1.3333e-7` | `0.08333 ± 0.02821` | 8 | 10.915 |
| 36 | `1.9667e-6` | `2.3333e-7` | `0.11864 ± 0.02977` | `5.1667e-7` | `1.0000e-7` | `0.19355 ± 0.07096` | 6 | 11.681 |
| 40 | `1.0667e-6` | `1.1667e-7` | `0.10938 ± 0.03901` | `2.1667e-7` | `1.6667e-8` | `0.07692 ± 0.07391` | 1 | 12.406 |

Unweighted least-squares fits to $\ln u_\tau$ on $\tau \in \{8,10,\dots,36\}$:
- Exponential $a + b\tau$: RMSE $= 0.25563$ ($b = -0.3097$).
- Stretched exponential $a + b\tau^{0.5}$: RMSE $= \mathbf{0.02485}$ ($10.3\times$ smaller; $a = 3.657$, $b = -2.790$).
- Combined $a + b\tau + c\tau^{0.5}$: $b = -0.0109$, $c = -2.693$, RMSE $= 0.02307$.
- Heuristic asymptote: $\sum_{t=0}^{40} u_t \approx 2.196 \implies 1 - p \approx 0.455 \implies (1-p)^2 \approx 0.207$ (consistent with $f_\tau/u_\tau$ climbing from $0.0254$ at $\tau=8$ toward $\sim 0.11\text{–}0.19$ at $\tau=34\text{–}40$; we do **not** claim $f_\tau/u_\tau \to (1-p)^2$ as proved).

**Charge-augmented subspaces $S^{(r)}$ with initial pairs adjacent to the wall (`N = 2 \times 10^7`):**
(Tests the *harder* near-wall case directly, beyond the separated-pair proof of Theorem 1(c); $S_1 = S_2 = \{65\}, \{65,67\}, \{65,67,69\}$ with $w_0 = 64$.)

| $r$ | $\tau_{\min}$ | $W/Z(\text{all})$ at $\tau_{\min}$ | $\tau_{\max}$ | $W/Z(\text{all})$ at $\tau_{\max}$ | $W/Z(x=0)$ at $\tau_{\min}\to\tau_{\max}$ | `cntW`($\tau_{\max}$) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 12 | `0.00654 ± 0.00008` | 36 | **`0.01231 ± 0.00149`** | `0.01013 (16) -> 0.01248 ± 0.00301 (36)` | 67 |
| 2 | 24 | `0.00415 ± 0.00009` | 44 | **`0.00580 ± 0.00049`** | `0.00545 (36) -> 0.00759 ± 0.00117 (44)` | 142 |
| 3 | 36 | `0.00293 ± 0.00009` | 48 | **`0.00309 ± 0.00018`** | `0.00380 (36) -> 0.00469 ± 0.00050 (48)` | 297 |

Every $r \in \{0,1,2,3\}$ exhibits a turnaround at $\tau^*(r)$ scaling consistently with $c(r+1)^2$ ($\tau^* \approx 8, 12, 24, 36$), matching the growth $\langle n_Z(\tau)\rangle \sim 2\sqrt{\tau}$.

### 4.2 Finite-$d$ converged MPS (`u1_d1_mps_output.txt`)
Exact single-wall basis (6D for $d=1, q=2$; 8D for $d=2, q=4$), bond dimensions $\chi_{\max} = 60, 120, 220$ (`cutoff=1e-10`). Note truncation error `eW(220)` is machine-zero up to $t=6$ ($d=1$) and $t=4$ ($d=2$), then rises to $0.12\text{–}0.22$ ($d=1$, $t=7\text{–}10$) and $0.0045\text{–}0.093$ ($d=2$, $t=5\text{–}8$); we report it transparently alongside $\chi$-convergence.

**$d = 1$ ($q = 2$):**

| $t$ | $Z_0(220)$ | $W_0(220)$ | $W_0/Z_0(60)$ | $W_0/Z_0(120)$ | $W_0/Z_0(220)$ | $W_a/Z_a(220)$ | $Z_a(t)/Z_a(t-1)$ | `eW(220)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `3.874e-1` | `6.741e-2` | `0.173996` | `0.173996` | `0.173996` | `0.038932` | `0.83241` | `2.2e-17` |
| 4 | `2.117e-1` | `7.680e-3` | `0.036272` | `0.036272` | `0.036272` | `0.009267` | `0.84280` | `3.1e-16` |
| 6 | `1.284e-1` | `2.092e-3` | `0.017109` | `0.016369` | `0.016286` | `0.004425` | `0.84751` | `4.8e-15` |
| 8 | `8.213e-2` | `7.984e-4` | `0.009771` | `0.009539` | `0.009722` | `0.002675` | `0.85069` | `1.6e-1` |
| 10 | `5.419e-2` | `3.546e-4` | `0.005897` | `0.006533` | `0.006545` | `0.002258` | `0.85344` | `2.2e-1` |

(Odd $t=3,5,7,9$ have $W_0/Z_0(220) = 0.000681, 0.003269, 0.003826, 0.003831$, already rising for odd $t$.)

**$d = 2$ ($q = 4$):** $W_a/Z_a(220)$ levels off by $t=7\text{–}8$ (`0.082014 (2), 0.017988 (3), 0.020379 (4), 0.012971 (5), 0.013487 (6), 0.011629 (7), 0.011784 (8)`), $W_0/Z_0(220) = 0.018465 (7) \to 0.025536 (8)$ (`eW(220)=0.081, 0.093`), and $Z_a(t)/Z_a(t-1)$ climbs monotonically from `0.47059 (1)` to `0.54652 (8)`.

### 4.3 Individual random-circuit realizations, $q = 2$ (`ising_wz_output.txt` Section `[4]`, $n_{\mathrm{samp}}=160$)
Unconstrained Haar vs U(1) Haar ($d=1$) without left-right symmetry assumption (exact per-realization matrix inversion $W = I - Z^{-1}$):

| $dt$ | $x$ | Haar $\mathbb{E}[W]$ | Haar `rmsW/rmsZ` | Haar `med\|W/Z\|` | U(1) $\mathbb{E}[W]$ | U(1) `rmsW/rmsZ` | U(1) `med\|W/Z\|` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | `-8.99e-4` | `0.28043` | `0.20887` | `+5.68e-2` | `0.49386` | `0.39190` |
| 3 | 1 | `+4.68e-4` | `0.08950` | `0.05435` | `+1.56e-3` | `0.11209` | `0.05792` |
| 4 | 0 | `+6.85e-4` | `0.06811` | `0.02813` | `+8.05e-3` | `0.17062` | `0.05593` |
| 5 | 1 | `-1.94e-4` | `0.03896` | `0.01625` | `+1.24e-3` | `0.07017` | `0.03087` |

At $dt = 4, 5$, U(1) individual-circuit `rmsW/rmsZ` and `med|W/Z|` are already $\sim 1.8\text{–}2.5\times$ larger than unconstrained Haar, and U(1) exhibits a nonzero positive bias $\mathbb{E}[W]$ matching the MPS average (`+7.68e-3` at $dt=4, x=0$).

### 4.4 Deterministic Trotterized mixed-field Ising vs kicked Ising (`ising_wz_output.txt`, `ising_wz_dt7_output.txt`)
Exact Choi-purity $Z(dt, y)$ and recursion-inverted $W(dt, y)$ for the space-time translation-invariant brickwork Trotterization of $H = \sum_j (Z_j Z_{j+1} + 0.9 Z_j + 1.1 X_j)$ at $\delta t = 0.2, 0.4, 0.8, 1.2, 1.6$ (with periodic $L=4$ commutator check $\|[U_{\mathrm{step}}, H]\|_F / \|H\|_F = 0.0820, 0.2939, 0.7789, 1.0014, 1.0285$, vs `1.3817` for `Kicked_Ising_1.0` and `1.2417` for `SelfDual_KI_h=0.9`):

| Model | `\|W/Z\|(x=0)` ($dt=2,3,4,5,6[,7]$) | `sum\|W\|/sumZ` ($dt=6[,7]$) | `max_int\|W/Z\|` ($dt=6[,7]$) |
|---|---|---|---|
| `Ising_Trotter_dt=0.2` | `0.650, 0.392, 0.0022, 0.0368, 0.0950` | `0.1087` | **`972.03`** |
| `Ising_Trotter_dt=0.4` | `0.552, 0.122, 0.211, 0.0716, 0.0733, 0.0588` | `0.0426, 0.0640` | `0.139, `**`2.423`** |
| `Ising_Trotter_dt=0.8` | `0.259, 0.0836, 0.0595, 0.0435, 0.0228, 0.0181` | `0.0335, 0.0228` | `0.0403, 0.0347` |
| `Ising_Trotter_dt=1.2` | `0.272, 0.190, 0.114, 0.0032, 0.0041` | `0.0115` | `0.0175` |
| `Ising_Trotter_dt=1.6` | `0.00033, 0.0124, 0.124, 0.00067, 0.0156` | `0.0151` | `0.0203` |
| `Kicked_Ising_1.0` | `0.396, 0.0693, 0.0522, 0.0889, 0.0115` | `0.0277` | `0.0423` |
| `SelfDual_KI_h=0.9` | `0.258, 0.429, 0.417, 0.193, 0.194, 0.132` | `0.1271, 0.0875` | `0.194, 0.132` |

**Honest assessment:** At $dt \le 7$ (only physical time $t_{\mathrm{phys}} = 2.8$ for $\delta t = 0.4$), these exact results are **inconclusive** regarding asymptotic hydrodynamic tails: the non-conserving `SelfDual_KI_h=0.9` control actually shows larger $|W/Z|(x=0)$ at $dt=3\text{–}7$ due to space-time periodicity/coherent revivals. What the data cleanly demonstrate is the **small-$\delta t$ Trotter pathology**: near $\delta t \to 0$ (where energy is best conserved), $u(\delta t) \approx I$ drives near-zeros of $Z(dt, y)$ inside the light cone and causes `max_int|W/Z|` to explode (`972.0` at $\delta t=0.2, dt=6$; `2.423` at $\delta t=0.4, dt=7$), directly breaking naive unrescaled permutation-basis truncation at small Trotter step size.

---

## 5. Weakest Step & What Remains Open

### Weakest Step (for Independent Referee Scrutiny)
1. **In Theorem 1(b) (typical-circuit concentration):** verify the exact mixed-charge Weingarten factorization when $Q_1, \dots, Q_4$ split into unequal blocks $S_q = S_q^A \sqcup S_q^B$ and $\pi_g, \sigma_g \in S_2(A)\times S_2(B)$ (in particular, $\prod_q \mathrm{Wg}_{S_{m_q}}(\tau_A|_{S_q^A} \sqcup \tau_B|_{S_q^B}; D_q) = \prod_q \mathrm{Wg}_{S_{m_q^A}}(\tau_A|_{S_q^A}; D_q)\mathrm{Wg}_{S_{m_q^B}}(\tau_B|_{S_q^B}; D_q)(1+O(d^{-4}))$), and verify that expanding $Z_U(t_1,y_1;t_2,y_2)^2$ in the $S_4$ permutation basis gives $O_t(d^{-2t-2})$ uniformly over all $s$-bit assignments and bottom-cut flips $b_g^{(f)}$.
2. **In Theorem 1(d) ($S^{(\mathrm{loc}, R)}$):** check the Case $\rho = 1$ step that $W^{(a)}(z)$ has the same irreducibility and strictly smaller norm than $W^{(a)}(1)$ for $z \in (0,1)$, and verify that the uniform Fourier bound $Z_t[\sigma_2, \sigma_1] \le 2\cdot 4^{2R+1} u_t$ properly handles the exact definition of $Z^{(\mathrm{loc}, R)}$ (restriction of the full transfer operator $T$, not re-normalized).
3. **In Lemma 3 (upper bound):** check the index alignment of the $\Delta = t_m - t_{m-1}$ coin layers $\tau = t_m-1, \dots, t_{m-1}$ between slice $t_{m-1}-1$ and slice $t_m-1$, and the submartingale coupling for $Y_m$.

### Still Open (`still_open`)
- Fixed finite local dimension $d$ (especially $d=1$, qubits $q=2$): rigorous proof that $u_t(d=1)$ decays subexponentially and violates Assumption 1 (note `Za(t)/Za(t-1)` climbs `0.800 -> 0.853` at $t=1..10$).
- Deterministic, non-random energy-conserving mixed-field Ising chain $H = \sum_j (Z_j Z_{j+1} + 0.9 Z_j + 1.1 X_j)$ at large $dt$ (and continuous time $\delta t \to 0$).
- Fixed nonzero butterfly velocity $v = v_B > 0$ (our proof establishes violation at some $y^* \in \{0,\dots,t^*\}$, and numerics confirm it at $x=0$, not at $v = v_B$).
- Modified $\mathrm{poly}(N,t)$ retained subspaces outside $S^{(r)}$ and $S^{(\mathrm{loc}, R)}$ (e.g., coarse-grained hydrodynamic/EFT-adapted bases, non-permutation bases, or subspaces with slowly growing $r(t)$ or $R(t)$).
- Higher-order OTOC$^{(k)}$ ($k \ge 2$).

---

## 6. Files & Reproduction Commands

All files live in `submission/PC-007580/` (no `result.json` written yet; awaiting independent verification):

- `verify_u1_dinf.py` + `verify_u1_dinf_output.txt` (~60s, 1 core):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-007580/verify_u1_dinf.py
  ```
- `z_tables.h` + `u1_dinf_mc.c` + `u1_dinf_mc_output.txt` (~4 min, 1 core):
  ```bash
  gcc -O3 submission/PC-007580/u1_dinf_mc.c -lm -o submission/PC-007580/u1_dinf_mc && ./submission/PC-007580/u1_dinf_mc all 60000000 20000000
  ```
- `u1_d1_mps.py` + `u1_d1_mps_output.txt` (~2 min, 1 core):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-007580/u1_d1_mps.py
  ```
- `ising_wz_exact.py` + `ising_wz_output.txt` (~47s, 1 core; add `--dt7` for ~16 min `dt=7` run saved in `ising_wz_dt7_output.txt`):
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-007580/ising_wz_exact.py
  ```

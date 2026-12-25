# PC-003653: Logarithmic Temporal Entanglement Away from the Dual-Unitarily Solvable Point in Interacting XXZ Circuits

## Verdict: `partial`

We do **not** prove or refute the asymptotic $t \to \infty$ conjecture $\max_\tau S_\tau(t) = O(\log t)$ for generic interacting Trotterized spin-1/2 XXZ brickwork circuits quenched from the Néel state $|01\rangle^{\otimes\infty}$. Neither an asymptotic bound on an open interacting parameter region away from the dual-unitary ($J \in \frac{\pi}{4} + \frac{\pi}{2}\mathbb{Z}$), free-fermion ($J_z \in \frac{\pi}{2}\mathbb{Z}$), and classical Ising ($J \in \frac{\pi}{2}\mathbb{Z}$) lines, nor a rigorous proof/counterexample of super-logarithmic growth, is achieved here.

Instead, this submission contributes:
1. **Two rigorous analytical theorems** for the Néel-quench influence matrix (IM), verified numerically to machine precision ($10^{-16}$–$10^{-15}$) and asymptotic scaling precision:
   - **Theorem 1 (Exact symmetries and fundamental domain):** Exact tensor-level and spectral parameter symmetries reduce all $(J, J_z) \in \mathbb{R}^2$ to the fundamental square $[0, \pi/4]^2$ while preserving all singular values and Rényi/von Neumann temporal entropies across every even and odd cut.
   - **Theorem 2 (Exact near-dual-unitary perturbation theory):** Around the dual-unitary line $J = \pi/4 - \epsilon$, $J_z = \pi/4 + K$, we derive the exact $O(\epsilon)$ IM state $|F_t^{(1)}\rangle$, prove that the leading temporal entanglement entropy is strictly $K$-independent and obeys $S_{\tau_c}(t) = -p_0 \ln p_0 - 2p_1 \ln p_1 + O_{t,K}(\epsilon^4 \ln(1/\epsilon))$ with $p_1 = p_2 = \frac{1}{2}\sin^2(2\epsilon)\,\tau_c(t-\tau_c)$ and $p_0 = 1 - 2p_1$ (no $O(\epsilon^3)$ term), and verify both the tensor amplitudes and the $\epsilon^4 \ln(1/\epsilon)$ remainder coefficient. (This is strictly a fixed-$t$, $\epsilon t \ll 1$ result and does **not** control $t \to \infty$ at fixed $\epsilon > 0$.)
2. **A regularization-free exact free-fermion ($\epsilon = 0$, $J_z = 0$) Grassmann Schur-complement solver**, eliminating the pure-Néel pole with $O(1)$ conditioning, cross-checked to $3.38 \times 10^{-9}$ against $U(1)$ MPS evolution at $t = 30$.
3. **A converged multi-Rényi numerical survey across the full fundamental domain $[0, \pi/4]^2$** using a $U(1)$-symmetric light-cone growth algorithm (LCGA) MPS solver (up to $D = 512$ at $t = 35$–$50$, $D = 256$ at $t = 60$, and exact/$D = 1024$ at $t \le 10$), including full $D$-convergence tables, exact $S_{\max}(t=7)$ mapping, weak-$J_z$ bulk excess scaling, SWAP-neighborhood $\epsilon t$ collapse, near-Ising $J^4 \ln(1/J)$ scaling, classical-slice vs. quantum coherence diagnostics, and quantitative model-comparison fits (log vs. power-law vs. linear vs. exponential saturation).
4. **A sharp methodological truncation-artifact warning** using non-integrable dimerized XXZ controls verified via symmetry-resolved Floquet level-spacing ratios $\langle r \rangle$: at truncation error $\mathrm{te} \gtrsim 0.05$, non-integrable circuits produce visually convincing fake $\log t$ curves and flat plateaus well below $\ln D$.

---

## 1. Model, Conventions, and $R$-Matrix Mapping

We study an infinite spin-1/2 chain with Floquet unitary
$$U = U_{\mathrm{odd}} U_{\mathrm{even}}, \qquad U_{\mathrm{even}} = \prod_{n \in \mathbb{Z}} U_{2n-1, 2n}, \qquad U_{\mathrm{odd}} = \prod_{n \in \mathbb{Z}} U_{2n, 2n+1},$$
with the two-site gate
$$U_{a,b}(J, J_z) = \exp\!\big[-i J (X_a X_b + Y_a Y_b) - i J_z Z_a Z_b\big],$$
matching Giudice et al. (PRL **128**, 220401 (2022), `arXiv:2112.14264`, where $J_x = J_y = J$ and $J' = J_z$). The initial Néel state is $|\Psi_0\rangle = \bigotimes_{k \in \mathbb{Z}} |k \bmod 2\rangle$ (site $0$ in $|0\rangle$, odd sites $\pm 1, \pm 3, \dots$ in $|1\rangle$, even sites $\pm 2, \pm 4, \dots$ in $|0\rangle$).

Viewing site $j = 0$ as the probe system, the **right influence matrix** (IM) tensor $F_t(J, J_z) \in (\mathbb{C}^4)^{\otimes 2t}$ is obtained by contracting the right half-chain ($k \ge 1$) of the folded real-time network ($U \otimes U^*$) over $t$ Floquet steps with boundary trace $\mathrm{Tr}$ at step $t$. Each Floquet step applies: (i) $U_{\mathrm{even}}$ on bonds $(1,2),(3,4),\dots$, (ii) $U_{\mathrm{odd}}$ on bonds $(2,3),(4,5),\dots$, and (iii) $U_{\mathrm{int}} = U_{0,1}$, exposing folded input/output legs $(\sigma_\tau, s_\tau)$ at time slice $\tau \in \{0,\dots,t-1\}$ with folded index $f = 2 n^+ + n^- \in \{0,1,2,3\}$. All entropies use **natural logarithms (nats)**, $S = -\sum_j p_j \ln p_j$, where $p_j = \lambda_j^2 / \sum_k \lambda_k^2$ are normalized squared singular values of the normalized state $|F_t\rangle / \|F_t\|$. Even cuts $\tau_c \in \{1,\dots,t-1\}$ separate $\{(\sigma_j, s_j)\}_{j < \tau_c}$ from $\{(\sigma_j, s_j)\}_{j \ge \tau_c}$; odd cuts sit between $\sigma_{\tau_c}$ and $s_{\tau_c}$.

*Left vs. right IM convention:* Because $U_{\mathrm{even}}$ acts first on $(-1,0)$ for the left half-chain versus $(1,2)$ (before $U_{0,1}$) for the right half-chain, $F_t^{(L)}$ and $F_t^{(R)}$ differ by a half-step shift; e.g. at $t=3$, $(J, J_z)=(0.43, 0.61)$, `R_even = [1.125271, 0.793758]` while `L_even = [0.575143, 0.645099]` (`max|F_R - F_L| = 0.473323`, verified in `verify_checks.json`). All results below use the right IM $F_t^{(R)}$.

### Integrable XXZ $R$-matrix mapping

Let $P$ be the SWAP operator and let the trigonometric six-vertex XXZ $R$-matrix be
$$R_{\mathrm{xxz}}(u, \eta) = \begin{pmatrix} 1 & 0 & 0 & 0 \\ 0 & \frac{\sinh u}{\sinh(u+\eta)} & \frac{\sinh\eta}{\sinh(u+\eta)} & 0 \\ 0 & \frac{\sinh\eta}{\sinh(u+\eta)} & \frac{\sinh u}{\sinh(u+\eta)} & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}.$$
Matching diagonal and off-diagonal entries of $e^{iJ_z} U(J, J_z)$ against $P R_{\mathrm{xxz}}(u, \eta)$ gives
$$\frac{\sinh\eta}{\sinh(u+\eta)} = e^{2iJ_z}\cos(2J), \qquad \frac{\sinh u}{\sinh(u+\eta)} = -i e^{2iJ_z}\sin(2J).$$
Taking the ratio and enforcing unitarity yields the exact anisotropy parameter
$$\Delta = \cosh\eta = \frac{\sin(2J_z)}{\sin(2J)}.$$
The gapless regime $|\Delta| < 1$ corresponds to $\eta = i\gamma$ ($\gamma \in \mathbb{R}$), $u \in \mathbb{R}$ with $\sinh u = \sin\gamma \tan(2J)$; the isotropic XXX line $\Delta = 1$ ($J_z \equiv \pm J \pmod{\pi/2}$) is the rational limit $u, \eta \to 0$ with $u/\eta = -i\tan(2J)$; the gapped regime $|\Delta| > 1$ has $\eta \in \mathbb{R}$, $u \in i\mathbb{R}$ with $\tan(\operatorname{Im} u) = -\operatorname{sgn}(\Delta)\tan(2J)\sinh\eta / (\cos(2J_z)/\cos(2J))$; and the dual-unitary (DU) line $J = \pi/4$ corresponds to $u \to \infty$ (where the direct $\sinh u$ parametrization overflows numerically). In particular, the main interacting Néel quench parameters in `arXiv:2112.14264` Fig. 2(c)–(d) ($J = \pi/4 + 0.05, 0.08$, $J_z = 1$) have $\Delta = 0.9139, 0.9211$ (gapless). Across 8 representative interior, free-fermion, and gapped points tested in `reproduce.py`, $\max |e^{iJ_z} U(J,J_z) - P R_{\mathrm{xxz}}(u,\eta)| = 6.40 \times 10^{-16}$.

---

## 2. Exact Analytical Results

### Theorem 1 (Exact Symmetries, Fundamental Domain, and Charge Structure)

For every $t \ge 1$ and all $(J, J_z) \in \mathbb{R}^2$, the right Néel-quench IM tensor $F_t(J, J_z)$ satisfies:
1. $F_t(-J, J_z) = F_t(J, J_z)$.
2. $F_t(-J, -J_z) = F_t(J, J_z)^*$ and hence $F_t(J, -J_z) = F_t(J, J_z)^*$.
3. $F_t(J + \tfrac{\pi}{2}, J_z) = F_t(J, J_z + \tfrac{\pi}{2}) = Z_\sigma\, F_t(J, J_z)$, where $Z_\sigma = \bigotimes_{\tau=0}^{t-1} (Z \otimes Z)_{\sigma_\tau}$ acts diagonally as $[+1, -1, -1, +1]$ on each folded input leg $\sigma_\tau$.
4. Consequently, $F_t(\tfrac{\pi}{2} - J, J_z) = Z_\sigma\, F_t(J, J_z)$ and $F_t(J, \tfrac{\pi}{2} - J_z) = Z_\sigma\, F_t(J, J_z)^*$.
5. All singular values and all Rényi/von Neumann entropies $S_\tau^{(\alpha)}(t)$ across every even and odd cut are strictly invariant under the group generated by $(J, J_z) \mapsto (-J, J_z)$, $(J, -J_z)$, $(J + \frac{\pi}{2}, J_z)$, and $(J, J_z + \frac{\pi}{2})$. Every $(J, J_z) \in \mathbb{R}^2$ maps isospectrally into the fundamental square $[0, \pi/4]^2$.
6. Exact $U(1)$ charge conservation enforces $Q = \sum_{\tau=0}^{t-1} [-(n_{\sigma_\tau}^+ - n_{\sigma_\tau}^-) + (n_{s_\tau}^+ - n_{s_\tau}^-)] = 0$ on $|F_t\rangle$, and Hermiticity of the density matrix (bra-ket swap $f: 1 \leftrightarrow 2$, complex conjugation) forces exact $Q \leftrightarrow -Q$ symmetry of every bond's Schmidt spectrum.

**Proof.**
- *(1)* Let $V_Z = \prod_{k \ge 1,\; k \text{ odd}} Z_k$ act on all odd sites of the right environment ($k = 1, 3, 5, \dots$). Every brickwork gate $U_{a,b}(J, J_z)$ connects one odd site and one even site, so $V_Z (X_a X_b + Y_a Y_b) V_Z = -(X_a X_b + Y_a Y_b)$ and $V_Z (Z_a Z_b) V_Z = Z_a Z_b$. Thus $V_Z U_{a,b}(J, J_z) V_Z = U_{a,b}(-J, J_z)$ on every environment gate $(a,b)$ with $a,b \ge 1$, and $Z_1 U_{0,1}(J, J_z) Z_1 = U_{0,1}(-J, J_z)$ on $U_{\mathrm{int}}$. Since $V_Z$ is diagonal in the $Z$-basis, $V_Z |\Psi_0^R\rangle = \pm |\Psi_0^R\rangle$ is a global phase (which cancels between ket and bra in the folded IM), and $V_Z^2 = I$ cancels in the final trace $\mathrm{Tr}_R[V_Z (\cdot) V_Z] = \mathrm{Tr}_R[\cdot]$. Hence $F_t(-J, J_z) = F_t(J, J_z)$.
- *(2)* The two-site generator $H_{a,b} = J(X_a X_b + Y_a Y_b) + J_z Z_a Z_b$ is real symmetric in the computational basis (since $Y \otimes Y$ is real). Therefore $U_{a,b}(-J, -J_z) = e^{+i H_{a,b}} = U_{a,b}(J, J_z)^*$, and since the Néel state is real, $F_t(-J, -J_z) = F_t(J, J_z)^*$. Combining with (1) gives $F_t(J, -J_z) = F_t(J, J_z)^*$.
- *(3)* Because $[X \otimes X + Y \otimes Y, Z \otimes Z] = 0$, we have $\exp[-i\frac{\pi}{2}(XX+YY)] = Z \otimes Z$ and $\exp[-i\frac{\pi}{2} ZZ] = -i Z \otimes Z$. The factor $-i$ cancels in $U \otimes U^*$. Thus shifting either $J \mapsto J + \pi/2$ or $J_z \mapsto J_z + \pi/2$ multiplies every brickwork gate (up to global phase) by $Z_a Z_b$. Consider the product over all gates in one Floquet step on the right half-chain: every interior site $k \ge 1$ enters **exactly two** gates per step ($U_{\mathrm{even}}$ and $U_{\mathrm{odd}}$ for $k \ge 2$, and $U_{\mathrm{even}}(1,2)$ and $U_{\mathrm{int}}(0,1)$ for $k = 1$), so $Z_k^2 = I$ cancels identically on every environment site $k \ge 1$! Only site $0$ enters just one gate ($U_{\mathrm{int}}(0,1)$) per step, leaving an uncancelled factor $Z_0$ on the input leg $\sigma_\tau$ (equivalently on the output leg $s_\tau$, since exact $U(1)$ charge conservation $Q = 0$ from part (6) gives $Q_s^+ - Q_s^- = Q_\sigma^+ - Q_\sigma^-$, hence $Q_\sigma^+ + Q_\sigma^- + Q_s^+ + Q_s^- \equiv 0 \pmod 2$, i.e. $Z_\sigma F_t = Z_s F_t$). In the folded network this multiplies every leg $\sigma_\tau$ by $Z \otimes Z$, yielding $Z_\sigma F_t(J, J_z)$.
- *(4)* Combine (1) and (3) for $F_t(\frac{\pi}{2} - J, J_z) = Z_\sigma F_t(-J, J_z) = Z_\sigma F_t(J, J_z)$; combine (2) and (3) for $F_t(J, \frac{\pi}{2} - J_z) = Z_\sigma F_t(J, -J_z) = Z_\sigma F_t(J, J_z)^*$.
- *(5)* Both $Z_\sigma$ (a tensor product of single-leg unitaries) and elementwise complex conjugation preserve all singular values of every bipartition of $F_t$. Shifting by multiples of $\pi/2$ maps $(J, J_z)$ into $[-\pi/4, \pi/4]^2$, and reflections $J \mapsto -J$, $J_z \mapsto -J_z$ map it into $[0, \pi/4]^2$. Note that the parameters of `2112.14264` Fig. 2(c), $(\pi/4 + 0.05, 1.0)$, map to $(\pi/4 - 0.05, \pi/2 - 1.0) \approx (0.7354, 0.5708)$, and the isotropic XXX line $J = J_z$ is isospectral to $J_z = \pi/2 - J$.
- *(6)* $[X_a X_b + Y_a Y_b, Z_a + Z_b] = [Z_a Z_b, Z_a + Z_b] = 0$ implies $Q^+ = \sum n^+$ and $Q^- = \sum n^-$ are separately conserved on the right half-chain (initial state has equal $Q^+ = Q^-$), so every flux crossing site $0$ satisfies $Q^+ - Q^- = 0$, giving $Q = 0$ in the convention where input legs $\sigma_\tau$ carry sign $-1$ and output legs $s_\tau$ carry sign $+1$. Swapping ket and bra and conjugating maps $F_t \mapsto F_t$ (since the Néel state is Hermitian and $U$ acts symmetrically on ket and bra) while sending $Q \mapsto -Q$. $\square$

*Numerical verification (`verify_checks.json`):* At $t=3$, $(J_0, J_{z0}) = (0.43, 0.61)$, all 7 tensor identities hold to `0.00e+00`–`2.78e-15`; at $t=4$, all 7 spectral identities hold to `0.00e+00`–`1.78e-15`.

---

### Theorem 2 (Exact Leading-Order Perturbation Theory Around the Dual-Unitarily Solvable Line)

Fix any integer $t \ge 2$, any even cut $\tau_c \in \{1, \dots, t-1\}$, and any $K \in \mathbb{R}$. Along $J = \pi/4 - \epsilon$, $J_z = \pi/4 + K$, define
$$p_1(\epsilon) = \frac{1}{2}\sin^2(2\epsilon)\,\tau_c (t - \tau_c), \qquad p_0(\epsilon) = 1 - 2 p_1(\epsilon).$$
Then as $\epsilon \to 0$ (for fixed $t$ and $K$), the normalized IM tensor has exact expansion $|F_t\rangle = |F_t^{(0)}\rangle + |F_t^{(1)}\rangle + O_{t,K}(\epsilon^2)$ with (in leg ordering $(\sigma_0, s_0, \dots, \sigma_{t-1}, s_{t-1})$ and unnormalized base $|\phi_+\rangle = |00\rangle + |11\rangle$, $|\phi_t(K)\rangle = e^{-2iK}|00\rangle + e^{+2iK}|11\rangle$):
$$|F_t^{(0)}\rangle = \bigotimes_{j=0}^{t-1} \big(|\phi_+\rangle_{\sigma_j} \otimes |00\rangle_{s_j}\big),$$
$$|F_t^{(1)}\rangle = \sum_{0 \le \tau \le m < t} \Big[ -i\sin(2\epsilon)\, e^{-2iK(m-\tau+1)} \big|\Omega_{\tau,m}^{(01)}\big\rangle + i\sin(2\epsilon)\, e^{+2iK(m-\tau+1)} \big|\Omega_{\tau,m}^{(10)}\big\rangle \Big],$$
where $|\Omega_{\tau,m}^{(01)}\rangle$ replaces $\sigma_\tau \to |01\rangle$, $s_m \to |01\rangle$, and $\sigma_j \to |\phi_t(K)\rangle$ for $\tau < j \le m$ (keeping $|\phi_+\rangle$ on remaining $\sigma_j$ and $|00\rangle$ on remaining $s_j$), and $|\Omega_{\tau,m}^{(10)}\rangle$ is obtained by replacing $01 \to 10$ and $\phi_t(K) \to \phi_t(K)^*$.

Consequently, the von Neumann temporal entanglement entropy across cut $\tau_c$ is **independent of $K$ at leading order**, has **no $O(\epsilon^3)$ correction**, and satisfies
$$S_{\tau_c}\!\big(t; \tfrac{\pi}{4}-\epsilon, \tfrac{\pi}{4}+K\big) = -p_0(\epsilon)\ln p_0(\epsilon) - 2 p_1(\epsilon)\ln p_1(\epsilon) + O_{t,K}\!\big(\epsilon^4 \ln(1/\epsilon)\big).$$

**Proof.**
1. *Exact gate decomposition.* Since $[XX+YY, ZZ]=0$ and $XX+YY+ZZ = 2S - I$ ($S = \mathrm{SWAP}$),
   $$U\!\big(\tfrac{\pi}{4}-\epsilon, \tfrac{\pi}{4}+K\big) = e^{-i\pi/4} S\, e^{-iK ZZ}\, e^{i\epsilon(XX+YY)}.$$
   The global phase $e^{-i\pi/4}$ cancels in the folded gate $U \otimes U^*$. Using $e^{i\epsilon(XX+YY)} = \Pi_{\mathrm{even}} + \cos(2\epsilon)\Pi_{\mathrm{odd}} + i\sin(2\epsilon)(|01\rangle\langle 10| + |10\rangle\langle 01|)$, we get
   $$e^{i\pi/4} U = e^{-iK ZZ} \big[ \Pi_{\mathrm{even}} S + \cos(2\epsilon)\Pi_{\mathrm{odd}} S + i\sin(2\epsilon)\Pi_{\mathrm{odd}} \big] = U^{(0)} + i\sin(2\epsilon)\, D + O(\epsilon^2),$$
   where $U^{(0)} = S\, e^{-iK ZZ}$ is a phased SWAP and the defect operator $D = e^{-iK ZZ} \Pi_{\mathrm{odd}}$ acts without swapping on the $\{|01\rangle, |10\rangle\}$ subspace.
2. *Zeroth order ($\epsilon = 0$).* At $U^{(0)}$, left-moving and right-moving rays propagate ballistically without scattering. Each output leg $s_j$ traces straight back to the unentangled initial spin $|0\rangle$ at even site $2j+2$; because diagonal ket-bra pairs cancel the $ZZ$ phase ($e^{-iK Z_a Z_b} e^{+iK Z_a Z_b} = 1$), $s_j$ is pinned to $|00\rangle$. Each input leg $\sigma_j$ propagates straight to the final trace $\mathrm{Tr}$ at time $t$, pinning $\sigma_j$ to $|\phi_+\rangle = |00\rangle + |11\rangle$. Thus $|F_t^{(0)}\rangle = \bigotimes_{j=0}^{t-1} (|\phi_+\rangle_{\sigma_j} \otimes |00\rangle_{s_j})$ with $\|F_t^{(0)}\|^2 = 2^t$.
3. *First order ($O(\epsilon)$).* A single insertion of $D$ on either the $+$ (ket) branch ($+i\sin 2\epsilon$) or the $-$ (bra) branch ($-i\sin 2\epsilon$) replaces one crossing $(a,b) \mapsto (b,a)$ by $(a,b) \mapsto (a,b)$ on that branch only. Consider the $+$ branch first (the $-$ branch follows by Hermiticity $f: 1 \leftrightarrow 2$ and complex conjugation):
   - Any defect at a crossing between an initial odd-site $|1\rangle$ ray (moving right toward $\mathrm{Tr}$) and an initial even-site $|0\rangle$ ray (moving left toward some $s_m$) sends $|0\rangle$ on $+$ and $|1\rangle$ on $-$ into the final trace, yielding $\langle 0|1\rangle = 0$ and vanishing identically. (Crossings of identical spins are annihilated by $\Pi_{\mathrm{odd}}$.)
   - The surviving defects are uniquely indexed by crossings between a right-going ray from $\sigma_\tau$ and a left-going ray heading to $s_m$ with $0 \le \tau \le m < t$ (including $m = \tau$ inside $U_{\mathrm{int}}(0,1)$ at step $\tau$). Since the incoming even-site ray carries $|0\rangle$ on both $+$ and $-$, $\Pi_{\mathrm{odd}}$ requires $\sigma_\tau^+ = 1$, sends $1$ on $+$ to $s_m^+$, and sends $0$ on $+$ to the trace (forcing $\sigma_\tau^- = 0$ so ket matches bra at $\mathrm{Tr}$). Thus both $\sigma_\tau$ and $s_m$ become $|10\rangle$.
   - *Exact $K$-phase:* At the defect gate itself, $e^{-iK ZZ}|10\rangle_+ \cdot e^{+iK ZZ}|00\rangle_- = e^{+2iK}$. As the mismatched $(1,0)$ ray moves from $\sigma_\tau$ to the defect, it crosses the $m-\tau$ left-going $|00\rangle$ rays destined for $s_\tau, \dots, s_{m-1}$, contributing $(e^{-iK(-1)(+1)} e^{+iK(+1)(+1)})^{m-\tau} = e^{+2iK(m-\tau)}$. As the mismatched $(1,0)$ ray moves from the defect to $s_m$, it crosses the $m-\tau$ right-going rays from $\sigma_{\tau+1}, \dots, \sigma_m$; on a diagonal state $|b,b\rangle$ ($b \in \{0,1\}$), this contributes $e^{-iK(-1)Z_b} e^{+iK(+1)Z_b} = e^{+2iK Z_b}$, turning $|\phi_+\rangle_{\sigma_j}$ into $|\phi_t(K)^*\rangle_{\sigma_j} = e^{+2iK}|00\rangle + e^{-2iK}|11\rangle$ for $\tau < j \le m$. After the defect, the outgoing ray to the trace carries $|00\rangle$, so all subsequent phases cancel.
   - Multiplying by $+i\sin(2\epsilon)$ gives the exact $|\Omega_{\tau,m}^{(10)}\rangle$ term, and Hermiticity gives the $-i\sin(2\epsilon) e^{-2iK(m-\tau+1)}|\Omega_{\tau,m}^{(01)}\rangle$ term.
4. *Schmidt spectrum across cut $\tau_c$.* Let $A = \{0,\dots,\tau_c-1\}$ and $B = \{\tau_c,\dots,t-1\}$. Every term in $|F_t^{(1)}\rangle$ with $m < \tau_c$ or $\tau \ge \tau_c$ has charge $Q_A = 0$ and takes the form $|A_1\rangle|B_0\rangle + |A_0\rangle|B_1\rangle$. Hence $|F_t^{(0)}\rangle + |F_t^{(1, Q_A=0)}\rangle = (|A_0\rangle + |A_1\rangle)(|B_0\rangle + |B_1\rangle) + O(\epsilon^2)$ is **rank 1** up to $O(\epsilon^2)$. Therefore the matrix block $M_0(\epsilon)$ in the $Q_A = 0$ sector satisfies $\sigma_j(M_0(\epsilon)) = O_{t,K}(\epsilon^2)$ for all $j \ge 2$, so all subleading eigenvalues in $Q_A = 0$ are $O_{t,K}(\epsilon^4)$.
   Only the $\tau_c(t-\tau_c)$ pairs with $0 \le \tau < \tau_c \le m < t$ cross the cut, carrying $Q_A = -1$ (on $|\Omega^{(10)}\rangle$) and $Q_A = +1$ (on $|\Omega^{(01)}\rangle$). On $Q_A = -1$, the amplitude factorizes **identically** as a rank-1 tensor product:
   $$|F_t^{(1, Q_A=-1)}\rangle = i\sin(2\epsilon)\,\Big(\sum_{\tau=0}^{\tau_c-1} |\psi_{\tau,\tau_c}^+\rangle_A\Big) \otimes \Big(\sum_{m=\tau_c}^{t-1} |\chi_{m,\tau_c}^+\rangle_B\Big),$$
   where $|\psi_{\tau,\tau_c}^+\rangle_A$ places $|10\rangle$ at $\sigma_\tau$, $|\phi_t^*\rangle$ on $\sigma_{\tau+1\dots\tau_c-1}$, and phase $e^{+2iK(\tau_c-\tau)}$; and $|\chi_{m,\tau_c}^+\rangle_B$ places $|\phi_t^*\rangle$ on $\sigma_{\tau_c\dots m}$, $|10\rangle$ at $s_m$, and phase $e^{+2iK(m-\tau_c+1)}$. Because $|\psi_{\tau,\tau_c}^+\rangle_A$ are mutually orthogonal across $\tau$ and $|\chi_{m,\tau_c}^+\rangle_B$ are mutually orthogonal across $m$, and because $\||\phi_t(K)^*\rangle\|^2 = |e^{2iK}|^2 + |e^{-2iK}|^2 = 2 = \||\phi_+\rangle\|^2$ independent of $K$, we obtain
   $$\|F_t^{(1, Q_A=-1)}\|^2 = \sin^2(2\epsilon) \cdot \big(\tau_c 2^{\tau_c-1}\big)\cdot\big((t-\tau_c) 2^{t-\tau_c}\big) = \sin^2(2\epsilon)\,\tau_c(t-\tau_c)\, 2^{t-1}.$$
   Dividing by $\|F_t^{(0)}\|^2 = 2^t$ yields $p_1^{(0)} = p_2^{(0)} = \frac{1}{2}\sin^2(2\epsilon)\,\tau_c(t-\tau_c)$, strictly independent of $K$.
5. *Absence of $O(\epsilon^3)$ term and $O_{t,K}(\epsilon^4 \ln(1/\epsilon))$ remainder.* By Theorem 1(4), $F_t(\pi/4+\epsilon, J_z) = Z_\sigma F_t(\pi/4-\epsilon, J_z)$, so every singular value $\lambda_j(\epsilon)$ and squared eigenvalue $p_j(\epsilon)$ is strictly an **even** function of $\epsilon$. Since $M_{\pm 1}(\epsilon)$ has a unique leading singular value of order $\epsilon$ and subleading singular values $O(\epsilon^2)$ (from $F_t^{(2)}$), while every block $|Q_A| \ge 2$ satisfies $M_q(\epsilon) = O(\epsilon^{|q|}) = O(\epsilon^2)$ (since each single defect shifts $Q_A$ by at most $\pm 1$), analytic perturbation theory for the normalized reduced density matrix $\rho_A(\epsilon) = \bigoplus_q M_q(\epsilon) M_q(\epsilon)^\dagger / \|F_t(\epsilon)\|^2$ gives $p_1(\epsilon) = p_2(\epsilon) = p_1^{(0)}(\epsilon) + O_{t,K}(\epsilon^4)$, tail mass $\delta(\epsilon) = \sum_{j \ge 3} p_j(\epsilon) = O_{t,K}(\epsilon^4)$, and $p_0(\epsilon) = 1 - 2p_1 - \delta = p_0^{(0)}(\epsilon) + O_{t,K}(\epsilon^4)$.
   Let $N_t = 4^{2\tau_c}$ bound the rank of $\rho_A$. By Jensen's inequality on the concave function $-x \ln x$,
   $$0 \le -\sum_{j \ge 3} p_j \ln p_j \le -\delta \ln(\delta / N_t) = O_{t,K}\!\big(\epsilon^4 \ln(1/\epsilon)\big).$$
   By the mean value theorem, $|p_1\ln p_1 - p_1^{(0)}\ln p_1^{(0)}| \le |p_1 - p_1^{(0)}|\,(|\ln p_1^{(0)}| + 1) = O_{t,K}(\epsilon^4 \ln(1/\epsilon))$, and $|p_0\ln p_0 - p_0^{(0)}\ln p_0^{(0)}| = O_{t,K}(\epsilon^4)$. Summing completes the proof. $\square$

*Scope caveat:* The remainder constant grows with $t$; Theorem 2 controls $\epsilon \to 0$ at fixed $t$ (specifically $\epsilon t \ll 1$) and does **not** bound $S_{\tau_c}(t)$ as $t \to \infty$ at fixed $\epsilon > 0$.

*Numerical verification (`verify_checks.json`):*
- Explicit tensor check at $t=3$, $K=0.4$, $\epsilon = 10^{-5}$: $\|F_{\mathrm{num}} - (F_0 + F_1)\|/\|F_0\| = 5.035 \times 10^{-9}$ (`err / eps^2 = 50.354`; verified across $t \in \{2,3,4\}$ and $K \in \{-0.7, 0.0, 0.4, 1.1\}$).
- Entropy formula at $t=5$, $\epsilon = 10^{-4}$: `max_rel_err = 7.70e-7` ($K=0$), `4.44e-7` ($K=0.2146$), `1.51e-6` ($K=0.5$).
- Remainder scaling at $t=4$, $K=0.5$, $\tau_c=2$ (`eps = 1e-2, 3e-3, 1e-3, 3e-4, 1e-4`): `(p1 - p1_pred)/eps^4 = +485.4, +488.1, +488.3, +488.3, +488.3`; `p3/eps^4 = 65.00, 64.09, 64.01, 64.00, 64.00`; and `(S - S_pred)/eps^4 = 8.079e3, 1.081e4, 1.328e4, 1.599e4, 1.845e4`, fitting linearly as `2.252e3 * ln(1/eps) - 2.281e3` (matching the exact leading log coefficient `4*488.344 + 4*73.353 = 2246.79`, with `delta_coef = 73.353` comprising `p_3 = 64.00` plus subleading modes `p_4 = p_5 = 4.67`, Fig. 2(d)).

---

### Exact Regularization-Free Free-Fermion Solver ($J_z = 0$)

At $J_z = 0$, the Jordan–Wigner transformation maps $U_{a,b}(J, 0)$ to a Gaussian matchgate with single-particle block $\begin{pmatrix}\cos 2J & -i\sin 2J \\ -i\sin 2J & \cos 2J\end{pmatrix}$. In the Grassmann coherent-state Keldysh representation for a product initial state with site occupations $p_k \in [0, 1]$, the initial-time boundary relation gives $A_{ii}[\text{ip}(0), \text{ip}(0)] = -I$ and $A_{ii}[\text{ip}(0), \text{im}(0)] = \mathrm{diag}(r_k)$ with $r_k = p_k/(1 - p_k)$, which diverges at pure Néel occupations $p_k \in \{0, 1\}$. Multiplying row $\text{ip}(0)_k$ of both $A_{ii}$ and $A_{ie}$ (which vanishes at $\tau=0$) by $(1 - p_k)$ leaves the Schur complement $B = A_{ee} - A_{ei} A_{ii}^{-1} A_{ie}$ strictly invariant while replacing those diagonal entries by $-(1 - p_k)$ and $+p_k$ with no regularization parameter and $O(1)$ conditioning (`ff_im_exact_zero_eps` in `im_solver.py`). From $B$, the Gaussian correlation matrix $P = W (W^\dagger W)^{-1} W^\dagger$ with $W = \begin{pmatrix} B^* \\ I \end{pmatrix}$ yields all exact even-cut entropies.

*Verification:* Matches $U(1)$ MPS at $J = \pi/4 - 0.05$, $t = 30$ to `max|FF - MPS| = 3.38e-9` across all 29 cuts, and at $J = 0.5$, $t = 25$ to `1.37e-4` (MPS $D=256$ truncation error). Exact $S_{\max}(t=40)$ values: `0.942339` (cut `4`, $J=0.5$), `1.306243` (cut `6`, $J=0.7$), and `1.339962` (cut `10`, $J=\pi/4-0.05$).

---

### Near-Ising Scaling ($J \to 0$) and Quantum-Coherence Diagnostics

- **Near-Ising $J \to 0$ ($t = 5$, $J_z = 0.5$):** At $J = 0$ (classical Ising circuit), even cuts have $S_e^{(0)} = 0$ and odd cuts have $S_{\mathrm{odd}}^{(0)} = \ln 4 \approx 1.386294$ (rank-2 Schmidt spectrum). Turning on $J > 0$, both $S_e$ and $S_{\mathrm{odd}} - \ln 4$ vanish as $O(J^4 \ln(1/J))$ (`S_e / (J^4 ln(1/J)) = 1658.50, 1862.04, 1985.49, 2059.26` for $J = 3\times 10^{-2}, 10^{-2}, 3\times 10^{-3}, 10^{-3}$), with an asymmetric profile peaking at $\tau = 3/5$ (`[0.428, 0.850, 1.000, 0.954]` at $J = 10^{-3}$).
- **Classical slice vs. full quantum IM ($t = 4$, `verify_checks.json`):** Restricting $F_t$ to the classical diagonal slice ($s^+ = s^-$, $\sigma^+ = \sigma^-$) shows that $> 99\%$ of temporal entanglement near DU and in the gapped regime resides in quantum coherences:

| Point $(J, J_z)$ | $S_{\mathrm{full}}$ | $S_{\mathrm{cl}}$ | $\|F_{\mathrm{cl}}\|^2 / \|F\|^2$ |
|---|---:|---:|---:|
| Free $(0.7354, 0)$ | 0.23492 | 0.00144 | 0.8829 |
| Gapless $(0.7354, 0.2)$ | 0.22714 | 0.00141 | 0.8871 |
| DU+0.05 $(0.7354, 0.571)$ | 0.19242 | 0.00129 | 0.9056 |
| XXX $(0.7354, 0.7354)$ | 0.18335 | 0.00127 | 0.9102 |
| $K=0$ $(0.5, \pi/4)$ | 1.25923 | 0.27978 | 0.5572 |
| Gapped $(0.1, 0.5)$ | 0.16358 | 0.00085 | 0.0840 |

---

## 3. Numerical Method, Validation, and Convergence Control

We implement a $U(1)$-symmetric ($Q = Q^+ - Q^-$) light-cone growth algorithm (LCGA) MPS solver (`U1MPSFast` in `im_solver.py`) using two-site SVD updates with canonical QR sweeping and SVD cutoff $10^{-11}$. We record even-cut max von Neumann entropy $S_{\max}^{\mathrm{even}}(t)$, cut index, midpoint entropy $S_{\mathrm{mid}}$, all-cut max $S_{\max}^{\mathrm{all}}$, Rényi-2 ($S_2$) and Rényi-1/2 ($S_{1/2}$), intermediate sweep barrier entropies ($S_{\mathrm{bar}}$), and max single-gate truncation error $\mathrm{te} = \max \sqrt{\sum_{\mathrm{dropped}} s_k^2}$ across both even and odd sweeps.

**Exact validation (`verify_checks.json`):** At $t = 3$, comparing `U1MPSFast` (untruncated) against exact dense statevector contraction at 4 parameter points (`DU_eps0.05_Jz1.0`, `(0.5, 0.8)`, `(0.5, 0.0)`, `(0.5, pi/4)`) gives light-cone error `lc_diff <= 2.78e-15`, normalized vector error `vec_diff <= 4.17e-16`, and `log_norm_err <= 1.55e-15`.

### Bond-dimension convergence summary ($D = 256$ vs. $D = 512$, from `fits_summary.json`)

| Regime | $t$ | $S_{\max}(D=256)$ | $S_{\max}(D=512)$ | $S_{512}-S_{256}$ | $\mathrm{te}_{256}$ | $\mathrm{te}_{512}$ |
|---|---:|---:|---:|---:|---:|---:|
| `DU_eps+0.05_Jz1.0` | 20 | 1.942937 | 1.942975 | +0.000038 | 6.35e-4 | 8.53e-5 |
| `DU_eps+0.05_Jz1.0` | 30 | 2.897816 | 2.913273 | +0.015457 | 9.82e-3 | 3.36e-3 |
| `DU_eps+0.05_Jz1.0` | 35 | 3.230903 | 3.291020 | +0.060117 | 1.80e-2 | 8.27e-3 |
| `DU_eps+0.05_Jz1.0` | 40 | 3.451541 | 3.585935 | +0.134394 | 2.59e-2 | 1.48e-2 |
| `XXX_eps-0.05` | 25 | 1.883899 | 1.885474 | +0.001575 | 3.18e-3 | 1.06e-3 |
| `XXX_eps-0.05` | 30 | 2.489907 | 2.510626 | +0.020719 | 8.87e-3 | 4.25e-3 |
| `XXX_eps-0.05` | 35 | 3.050907 | 3.143221 | +0.092314 | 1.69e-2 | 1.04e-2 |
| `XXX_eps-0.05` | 40 | 3.457024 | 3.672566 | +0.215542 | 2.49e-2 | 1.83e-2 |
| `K0_eps0.05` | 30 | 1.937097 | 1.940048 | +0.002951 | 3.50e-3 | 1.46e-3 |
| `K0_eps0.05` | 35 | 2.338981 | 2.361947 | +0.022966 | 6.85e-3 | 3.73e-3 |
| `K0_eps0.05` | 40 | 2.734092 | 2.817846 | +0.083754 | 1.11e-2 | 7.30e-3 |
| `K0_eps0.10` *(unconv. $\ge 20$)* | 20 | 2.855215 | 2.962047 | +0.106832 | 3.38e-2 | 2.26e-2 |
| `K0_eps0.10` *(unconv. $\ge 20$)* | 25 | 3.516927 | 3.827298 | +0.310371 | 5.73e-2 | 4.74e-2 |
| `K0_eps0.10` *(unconv. $\ge 20$)* | 30 | 3.820798 | 4.280528 | +0.459730 | 7.06e-2 | 6.41e-2 |
| `Gapless_eps0.05_Jz0.20` | 40 | 1.842828 | 1.842987 | +0.000159 | 8.92e-4 | 1.87e-4 |
| `Gapless_eps0.05_Jz0.20` | 45 | 1.933299 | 1.933881 | +0.000582 | 1.42e-3 | 3.64e-4 |
| `Gapless_eps0.05_Jz0.35` | 45 | 2.471652 | 2.478164 | +0.006512 | 5.09e-3 | 1.75e-3 |
| `Gapless_eps0.05_Jz0.35` | 50 | 2.530196 | 2.544533 | +0.014337 | 6.70e-3 | 2.69e-3 |
| `Gapped_J0.1_Jz0.5` | 30 | 0.839330 | 0.843819 | +0.004489 | 8.85e-3 | 3.68e-3 |
| `Gapped_J0.1_Jz0.5` | 35 | 0.879545 | 0.886824 | +0.007279 | 9.90e-3 | 4.27e-3 |
| `J0.5_Jz0.20` | 30 | 1.492457 | 1.502012 | +0.009555 | 1.54e-2 | 7.36e-3 |
| `J0.5_Jz0.20` | 40 | 1.497437 | 1.511822 | +0.014385 | 1.60e-2 | 8.41e-3 |
| `J0.5_Jz0.10` | 30 | 1.106644 | 1.114754 | +0.008110 | 8.46e-3 | 3.86e-3 |

Full tables including $D = 64, 128, 1024$ are stored in `results_all.json`. For `DU_eps+0.05_Jz1.0` at $t=20$, `D = 64, 128, 256, 512` give `1.930824, 1.941804, 1.942937, 1.942975`. For `J=0.5, Jz=pi/4` at $D=1024$, $t=6,7,8$ are exact (`te=0`: `2.176423, 2.577595, 2.929043`), while $t=9,10$ have `te_o = 1.59e-2, 3.59e-2`. For `J=pi/8, Jz=pi/4` at $D=1024$, $t=5..8$ are exact (`2.083101, 2.313085, 2.471022, 2.664252`), while $t=9,10$ have `te_o = 1.98e-2, 3.24e-2`.

### Methodological warning: non-integrable dimerized controls

To test whether finite-$D$ LCGA curves can masquerade as logarithmic or saturating growth, we break integrability via bond-dimerized Ising couplings $J_{z,\mathrm{even}} \neq J_{z,\mathrm{odd}}$ (preserving $U(1)$, 2-site translation $T_2$, spin-flip $Z_2$, and bond-centered reflection $R_f: b \mapsto L-1-b$; note that a uniform or bipartite-staggered $Z$ field failed to break integrability). Floquet quasienergy spacing ratios $\langle r \rangle$ at $L = 12$:
- In $(S^z = 0,\; k = 0,\; Z_2 = +1,\; R_f = +1)$ (`dim = 64`): integrable `(0.5, 0.20)` gives `<r> = 0.3710` (Poisson `~0.386`), while dimerized `(0.5; 0.20/0.60)` gives `<r> = 0.5029` (COE `~0.531`); integrable `XXX eps=0.05` gives `0.2817` (residual $SU(2)$ multiplet degeneracy, 1 exact deg), while dimerized `(0.7354; 0.7354/0.3354)` gives `0.4323`.
- In $(S^z = +1,\; k = 2\pi/6)$ (`dim = 132`, no $Z_2$/$R_f$, zero exact degeneracies): integrable `(0.5, 0.20)` gives `0.3825` vs. dimerized `0.4669`; integrable `XXX eps=0.05` gives `0.3027` vs. dimerized `0.4199`.

At $D = 256$ (`results_all.json`):
- `dimer_J0.5_Jz0.20_0.60` jumps to `2.3090 (t=5, exact)` and `3.0853 (t=10, te=0.172)`, then **fakes a flat plateau** `3.1326, 3.1496, 3.1576, 3.1644` ($t = 15..30$, far below $\ln 256 = 5.55$!).
- `dimer_J0.7354_Jz0.7354_0.3354` gives `0.3128 (5), 1.0132 (10), 1.8751 (15), 2.5811 (20), 3.0096 (25, te=0.050), 3.1937 (30, te=0.058)` — **visually mimicking a $\log t$ curve** solely due to truncation at `te ~ 0.05`!

Therefore, we enforce an operational trust threshold $\mathrm{te} \lesssim 10^{-2}$ (where $|S_{512}-S_{256}| \lesssim 0.02$ for all regimes above except `K0_eps0.05` at $t=40$ where $\mathrm{te}_{512}=7.3\times 10^{-3}$ while $\mathrm{te}_{256}=1.11\times 10^{-2}$ yields `0.084` shift, reflecting sensitivity during an accelerating surge!) and refuse to fit or interpret `K0_eps0.10` ($t \ge 20$) or high-`te` points.

---

## 4. Results Across the Fundamental Domain $[0, \pi/4]^2$

See [fig1_domain_and_regimes.png](fig1_domain_and_regimes.png) and [fig2_weak_jz_and_convergence.png](fig2_weak_jz_and_convergence.png).

### Global landscape: exact $S_{\max}(t=7)$ map (`results_all.json`)
Over an $8 \times 9$ grid in $(0, \pi/4]^2$ at $D = 512$, the largest short-time TE sits strictly along the **$K = 0$ ridge** ($J_z = \pi/4$, peaking at $J = 0.5$: `S_e(7) = 2.578`, and $J = \pi/8$: `2.471`), well above both the XXX diagonal (`1.982` at $J=J_z=0.5$) and the `2112.14264` Fig. 2(c) point (`0.393` at $(0.7354, 0.7854)$ corner; `~0.44` near $0.57$).

### Regime A — Weakly interacting gapless ($J = \pi/4 - 0.05$, $J_z \in \{0, 0.05, 0.10, 0.20, 0.35\}$, $\Delta \in [0, 0.648]$)
- Two competing peaks appear: a free-fermion left shoulder near $\tau \approx 10$–$13$ and an interaction-driven bulk dome near $\tau \approx t/2$. At $J_z = 0.20$ ($D = 512$, $\mathrm{te} \le 3.6\times 10^{-4}$), the global peak **switches from cut `13/40` to `22/45`** (`1.933881`, `|S_512-S_256| = 0.000582`, Fig. 2(b)); at $J_z = 0.10$ ($D = 256$, $\mathrm{te} \le 7.9\times 10^{-4}$), it switches from `11/45` to `24/50`.
- The interaction excess $[S_{\mathrm{mid}}(t; J_z) - S_{\mathrm{mid}}(t; 0)]/J_z^2$ collapses across $J_z = 0.05, 0.10, 0.20$ up to $t \approx 45$ (`t=20: 5.25, 5.01, 4.97`; `t=40: 14.35, 13.70, 14.14`; `t=45: 16.20, 15.94, 16.00`) with a beat period $\approx \pi/(4\epsilon) \approx 15.7$, before bending downward at $J_z = 0.35$ (`8.89` at $t=45$, `9.31` at $t=50$, Fig. 2(a)).
- Extending $J_z = 0.20$ to $t = 60$ ($D=256$, $\mathrm{te}=3.0\times 10^{-3}$): `Smax_e = 1.8428 (40), 1.9333 (45), 2.0069 (50), 2.0651 (55), 2.1082 (60)`, with sliding slope $dS/d(\ln t)$ declining `0.768 -> 0.698 -> 0.610 -> 0.496`.
- Far from DU at weak $J_z$ (`J=0.5, Jz=0.20`, $D=512$, $\mathrm{te} \le 8.4\times 10^{-3}$): `1.2646 (10), 1.4045 (15), 1.4629 (20), 1.4898 (25), 1.5020 (30), 1.5084 (35), 1.5118 (40)` with peak pinned at cut `7` for $t = 20..40$ ($S_2 = 0.9028 \to 0.9071$, $dS/d(\ln t) = 0.026$ on $35 \to 40$). At $D=256$ out to $t=60$ ($\mathrm{te}=1.6\times 10^{-2}$), $S(7)$ stays at `1.4983` while $S_{\mathrm{mid}}$ slowly drifts down `1.395 -> 1.360`. *Caveat:* we do **not** claim an asymptotic area law — a very small log slope or long plateau cannot be excluded at $t \le 40$–$60$.

### Regime B — Benchmark `2112.14264` Fig. 2(c) ($J = \pi/4 + 0.05, J_z = 1.0 \equiv (0.7354, 0.5708)$, $\Delta = 0.9139$)
- Our $D = 512$ run reproduces the published curve: `0.2691 (5), 0.7566 (10), 1.3504 (15), 1.9430 (20), 2.4650 (25), 2.9133 (30), 3.2910 (35), 3.5859 (40)` ($\mathrm{te} = 8.3\times 10^{-3}$ at $t=35$, $1.48\times 10^{-2}$ at $t=40$). Sliding $dS/d(\ln t)$ plateaus near `2.46` ($25\to 35$) before dipping to `2.21` ($35\to 40$).

### Regime C — Isotropic XXX ($J = J_z = \pi/4 - \epsilon$, $\Delta = 1$) and $K = 0$ ridge ($J = \pi/4 - \epsilon, J_z = \pi/4$)
*(Sign-label note: the dataset key `XXX_eps-0.05` and labels $\epsilon = -0.05$ in `fig1`/`fig2` use the `2112.14264` convention $J = \pi/4 + \epsilon$ with $\epsilon = -0.05$, whereas Theorem 2 and `K0_eps0.05` use $J = \pi/4 - \epsilon$ with $\epsilon = +0.05$; both denote $J = \pi/4 - 0.05 \approx 0.7354$, and by Theorem 1(4) `DU_eps+0.05_Jz1.0` at $J = \pi/4 + 0.05$ is strictly isospectral to $J = \pi/4 - 0.05$.)*
- **SWAP-neighborhood scaling collapse** (`results_all.json`): At fixed $\epsilon t \in \{0.4, 0.8, 1.2\}$ across $\epsilon \in \{0.04, 0.05, 0.08, 0.10\}$, $S_{\max}$ collapses to $F(\epsilon t, \gamma)$ (with $K = \gamma\epsilon$): e.g. at $\epsilon t = 0.4$, `XXX` gives `0.468, 0.469, 0.476, 0.469` and `K=0` gives `0.464, 0.464, 0.462, 0.446`.
- **Delayed surge overtaking Fig. 2(c):**
  - `XXX_eps-0.05` ($D = 512$): `0.9799 (15), 1.3766 (20), 1.8855 (25), 2.5106 (30), 3.1432 (35), 3.6726 (40)` ($\mathrm{te} = 1.04\times 10^{-2}$ at $t=35$, $1.83\times 10^{-2}$ at $t=40$). Between $t=15$ and $t=35$, $dS/d(\ln t)$ **increases** `1.38 -> 2.28 -> 3.43 -> 4.10` ($dS/dt = 0.079 \to 0.102 \to 0.125 \to 0.127$).
  - `K0_eps0.05` ($D = 512$, $\mathrm{te} \le 7.3\times 10^{-3}$): `0.6002 (10), 1.2609 (20), 1.5748 (25), 1.9400 (30), 2.3619 (35), 2.8178 (40)`; $dS/dt$ is still **accelerating** at $t = 40$ (`0.066 -> 0.063 -> 0.073 -> 0.084 -> 0.091`).
  - Away from $\epsilon \to 0$ on the $K = 0$ ridge (`J = pi/8, Jz = pi/4`, $D = 1024$ exact for $t \le 8$), growth bends sharply downward already at $t = 5..8$ (`2.083, 2.313, 2.471, 2.664`). Thus the dramatic surge in `XXX_eps-0.05` and `K0_eps0.05` is consistent with a transient $\epsilon t \sim O(1)$ crossover rather than proof of asymptotic super-logarithmic growth—yet $t \le 40$ does not reach past the surge for `K0_eps0.05`.

### Regime D — Deeply gapped Ising-like ($J = 0.05, 0.10$, $J_z = 0.5$, $\Delta = 8.43, 4.24$)
- Peaks pin near the late-time edge `cut = t - O(1)` (`28/35` for $J=0.1$; `32/40` for $J=0.05$), with $S_1(t) \approx 0.131$ constant and $S_{\mathrm{odd}} - S_{\mathrm{even}} \approx 1.31$ (near $\ln 4$).
- `Gapped (0.1, 0.5)` ($D = 512$, $\mathrm{te} \le 4.3\times 10^{-3}$): `0.6170 (15), 0.7173 (20), 0.7906 (25), 0.8438 (30), 0.8868 (35)`, with $dS/d(\ln t)$ declining monotonically `0.349 -> 0.329 -> 0.292 -> 0.279` past $t^* \sim 1/(4J^2) = 25$.
- `Gapped (0.05, 0.5)` ($D = 256$, $\mathrm{te} \le 1.4\times 10^{-3}$): `0.0278 (5), 0.0851 (10), 0.1408 (15), 0.1838 (20), 0.2196 (25), 0.2526 (30), 0.2820 (35), 0.3096 (40)` (still below $t^* \sim 100$).

### Quantitative model-comparison fits (`fits_summary.json`)

Fits compare $a + b\ln t$ (`log`, $k=2$), $a + bt$ (`lin`, $k=2$), $a + bt^\alpha$ (`pow`, $k=3$, $\alpha \in [0.01, 2.5]$), and $a - be^{-t/\tau}$ (`sat`, $k=3$) via Gaussian $\mathrm{AIC} = n\ln(\mathrm{RSS}/n) + 2k$ (lower is better):

| Converged series & window | `log` ($b$, RMSE, AIC) | `lin` ($b$, RMSE, AIC) | `pow` ($\alpha$, RMSE, AIC) | `sat` ($A$, $\tau$, RMSE, AIC) |
|---|---|---|---|---|
| `Gapless Jz=0.20` ($D=256, t=20..60$) | 0.622, 0.0095, **−79.8** | 0.0167, 0.0345, −56.6 | 0.03, 0.0095, −77.7 | 2.45, 36.5, 0.0112, −74.9 |
| `Gapless Jz=0.35` ($D=512, t=20..50$) | 0.916, 0.0291, −31.4 | 0.0275, 0.0665, −23.1 | 0.04, 0.0307, −28.8 | 2.73, 17.8, 0.0036, **−50.4** |
| `DU+0.05, Jz=1` ($D=512, t=15..35$) | 2.299, 0.0274, −32.0 | 0.0970, 0.0602, −24.1 | 0.30, 0.0072, −43.4 | 5.70, 33.8, 0.0030, **−52.0** |
| `XXX eps=-0.05` ($D=512, t=15..35$) | 2.530, 0.1671, −13.9 | 0.1092, 0.0721, −22.3 | 1.76, 0.0149, **−36.0** | 49.2, 433, 0.0772, −19.6 |
| `K=0, eps=0.05` ($D=512, t=10..40$) | 1.522, 0.2005, −15.3 | 0.0732, 0.0557, −30.7 | 1.36, 0.0203, **−40.8** | 49.8, 659, 0.0606, −27.6 |
| `Gapped (0.1, 0.5)` ($D=512, t=15..35$) | 0.319, 0.0045, −50.1 | 0.0133, 0.0163, −37.2 | 0.01, 0.0047, −47.7 | 1.00, 16.8, 0.0008, **−65.0** |
| `Gapped (0.05, 0.5)` ($D=256, t=15..40$) | 0.172, 0.0035, −63.8 | 0.0067, 0.0046, −60.5 | 0.43, 0.0003, **−92.2** | 0.53, 45.0, 0.0006, −82.8 |
| `(0.5, 0.20)` ($D=512, t=10..40$) | 0.170, 0.0290, −45.5 | 0.0071, 0.0435, −39.9 | 0.01, 0.0292, −43.5 | 1.51, 6.1, 0.0010, **−90.2** |
| `(0.5, 0.10)` ($D=512, t=10..35$) | 0.134, 0.0029, −66.0 | 0.0065, 0.0116, −49.5 | 0.01, 0.0029, −63.9 | 1.18, 17.7, 0.0017, **−70.7** |
| `(pi/8, pi/4)` ($D=1024, t=2..8$, exact) | 1.476, 0.0410, −40.7 | 0.3269, 0.1636, −21.3 | 0.07, 0.0480, −36.5 | 3.07, 3.4, 0.0288, **−43.7** |

Because these finite-$t$ fits span saturating-like, logarithmic-like, and superlinearly accelerating crossovers *depending strongly on parameter location*, no finite-$t \le 60$ study can resolve the asymptotic $t \to \infty$ scaling.

---

## 5. Literature Audit

We checked the 5 cited source PDFs directly (downloaded and read) plus 4 newer 2025–2026 arXiv papers via their abstract pages:
- **Giudice et al., PRL 128, 220401 (2022), `arXiv:2112.14264`:** Poses the conjecture; solves the DU point $J = \pi/4$ for $|+\rangle^{\otimes L}$ (bond dimension $2t+1 \implies S_{\max} \le \ln(2t+1)$); presents Fig. 2(c)–(d) Néel numerics at $J'=1$, $\epsilon = 0.05$ ($t \le 50$) and $0.08$ ($t \le 40$).
- **Bertini, Claeys, Prosen, RMP 98, 025001 (2026), `arXiv:2505.11489`:** Reviews space-time duality and dual-unitary circuits; cites `2112.14264` without resolving generic interacting XXZ temporal entanglement.
- **Vilkoviskiy & Matirko, `arXiv:2508.13883v3` (Sep 2026, SciPost Phys. submission):** Embeds the XXZ temporal transfer matrix into a commuting integrable family, conjectures perimeter-Bethe-ansatz roots for the stationary IM of the homogeneous diagonal boundary state $\rho_b \propto (q^{\sigma^z})^{\otimes \infty}$ (not Néel), and notes generic logarithmic TE away from DU remains a conjecture.
- **Wang, Vilkoviskiy, Abanin, PRX (2025/v2 Nov 2026), `arXiv:2510.21927`:** Establishes temporal complexity hierarchies for controlled-unitary circuits; does not resolve generic interacting XXZ away from DU.
- **Yang, Wang, Wang, `arXiv:2606.19430v2` (Sep 2026):** Constructs exact finite-$\chi$ IM MPS via generalized zipper conditions for the Rule 201 Floquet-PXP cellular automaton; leaves generic XXZ open.
- **Additional 2025–2026 checks (abstract pages read):** Vilkoviskiy et al. (`arXiv:2511.03846`, PRX Quantum 2026, temporal entanglement transition under coarse-graining in chaotic/kicked-Ising baths); Li, Bertini, Klobas, Zhou (`arXiv:2605.12665`, low-rank reduced transition matrix for DU circuits); Pickering et al. (`arXiv:2607.25969`, solvable non-Markovian matchgate-dressed circuits); Yang & Huang (`arXiv:2610.31676`, Euclidean-time LSM remnants in critical XXZ chains). None resolves `PC-003653`.

---

## 6. Files and Exact Reproduction Commands

Inside `submission/PC-003653/`:
- `im_solver.py`: Self-contained exact dense IM builder, regularization-free $\epsilon=0$ free-fermion solver, and $U(1)$ LCGA MPS solver (uniform and dimerized).
- `reproduce.py`: Runs all 6 analytical/numerical verification suites and writes `verify_checks.json` (`--full` additionally reruns the long $D=256/512$ sweeps, ~30 min).
- `verify_checks.json`: Exact outputs of `reproduce.py` (default mode).
- `results_all.json`: Compiled exact datasets (all $D$-convergence tables, $8 \times 9$ $S_e(t=7)$ map, weak-$J_z$ profiles, SWAP $\epsilon t$ collapse, and dimerized controls).
- `analyze_and_plot.py`: Recomputes all model-comparison fits, weak-$J_z$ bulk collapse, $D$-convergence differences, writes `fits_summary.json`, and generates `fig1_domain_and_regimes.png` and `fig2_weak_jz_and_convergence.png`.

Exact reproduction commands (1 CPU core, $<300$ MB RAM):
```bash
TMPDIR=$PWD/.tmp/p-003653 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-003653/reproduce.py
TMPDIR=$PWD/.tmp/p-003653 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-003653/analyze_and_plot.py
```
Default `reproduce.py` runs in ~1 min 42 s; `analyze_and_plot.py` runs in ~2 s.

## 7. What Remains Open

Resolving `PC-003653` requires an **asymptotic $t \to \infty$** argument valid for fixed interacting parameters $(J, J_z)$ away from the DU, free-fermion, and Ising lines—for example, proving $O(\log t)$ (or super-logarithmic) scaling via the integrable temporal transfer matrix / perimeter Bethe ansatz of `2508.13883` extended to the Néel boundary state, rigorous quasi-local parent-Hamiltonian bounds, or controlled resummation across the $\epsilon t \gtrsim 1$ crossover in the XXX/$K=0$ neighborhood and weak-$J_z$ regime.

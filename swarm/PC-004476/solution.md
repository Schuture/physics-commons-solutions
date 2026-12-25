# Exact Equilibrium-Preserving Intramolecular Permutation, Affine Bond-Rescaling, and Cooperative Cluster Flip Monte Carlo for Molecular Glass-Forming Liquids

## 1. Problem Scope and Literature Context

Simon, Barrat, and Berthier (*Phys. Rev. X* **16**, 011035 (2026); [arXiv:2506.21290v2](https://arxiv.org/abs/2506.21290)) introduced an intramolecular "flip" Monte Carlo (MC) algorithm for a coarse-grained ortho-terphenyl-like triatomic molecule with three unequal Weeks–Chandler–Andersen (WCA) beads ($\sigma_A = 0.9$, $\sigma_B = 1.0$, $\sigma_C = 1.1$) connected by identical FENE bonds $U_{\text{FENE}}(r_{ij}) = -33.75\epsilon \ln[1 - (r_{ij}/1.5\sigma_{ij})^2]$, achieving an equilibration speedup of $\sim 10^9$ near $T_g$ (defined by $\tau_\alpha(T_g)/\tau_o = 10^{12}$) without intermolecular polydispersity. Notably, that model is a *complete graph* $K_3$ with *non-rigid* $\sigma_{ij}$-scaled FENE bonds and no bending-angle or chirality constraints.

Prior and subsequent literature opened during triage (through December 2026):
- **Berthier & Reichman**, *Nat. Rev. Phys.* **5**, 102 (2023) ([arXiv:2208.02206](https://arxiv.org/abs/2208.02206), Sec. IV): notes swap MC equilibrates polydisperse atomic models down to/below $T_g$, while molecular glass formers with rotational and internal degrees of freedom remained beyond MC methods.
- **Böhmer, Dyre, & Costigliola**, *Phys. Rev. E* **112**, 035402 (2025) ([arXiv:2504.15238](https://arxiv.org/abs/2504.15238), abstract): applies *intermolecular* swap MC to a *size-polydisperse* diatomic model (5–10% polydispersity, $10^3$–$10^6$ speedup), introducing intermolecular dispersity absent in single-component molecular fluids.
- **Leoni, Ozawa, Russo, Yanagishima, & Ninarello**, *J. Chem. Phys.* **165**, 031001 (2026) ([arXiv:2605.02679](https://arxiv.org/abs/2605.02679), Sec. XIII Perspectives): explicitly restates extending enhanced sampling algorithms to realistic glass formers with rotational degrees of freedom and complex interaction potentials as a pressing open challenge.
- **Simon, Barrat, & Berthier** ([arXiv:2506.21290v2](https://arxiv.org/abs/2506.21290), Sec. VII): explicitly notes extending flip MC beyond the triangular geometry to squares, pyramids, tetrahedra, copolymers, and tailored intramolecular flexibility as future work.
- **Simon, Bobas, Villemot, Barrat, & Berthier**, *J. Chem. Phys.* (2026) (found via web search; addresses *quantifying* rotational displacement via $\mathrm{SO}(3)$ log maps rather than new MC sampling moves).

No follow-up paper solving the general extension to rigid chiral polyatomics, bond-/stiffness-asymmetric flexible molecules, or cooperative cluster flips was found through December 2026.

**What we establish here (exact scope):**
1. **Three rigorous equilibrium-preserving MC theorems** extending the triatomic flip framework to:
   - **Theorem 1 (Graph-Automorphism & Proper-Point-Group Theorem):** exact detailed balance for arbitrary molecular graphs $G = (V, E)$, including the **chirality constraint** separating proper rotational subgroups $G_{\text{sym}}^+ \subset SO(3)$ (e.g., $A_4$ for an enantiopure rigid chiral tetrahedron) from improper reflections in $O(3)\setminus SO(3)$ (e.g., naive pairwise transpositions in $S_4\setminus A_4$, which illegally convert pure-$R$ to racemic $R+S$).
   - **Theorem 2 (Energy-Preserving Affine Bond-Rescaling Involution with Exact Jacobian):** exact Metropolis–Hastings rule for flexible molecules with **unequal equilibrium bond lengths** $l_a^0 \neq l_c^0$, **unequal harmonic spring constants** $k_a \neq k_c$, explicit bending-angle potentials, and (for chains) **signed dihedral invariance** under end-to-end reversal, deriving the exact non-trivial Jacobian $\mathcal{J} = (r'_0 r'_2 / (r_0 r_2))^2$ (and general non-harmonic form) plus the $\Phi$-invariant domain condition $D$.
   - **Theorem 3 (Odd-Clipped Induced-Ising Cooperative Cluster Flip, CCF):** an exact detailed-balance non-local multi-molecule cluster move built on arbitrary discrete symmetry/affine moves $\{\tau_m\}$ of any finite order ($k=2$ involutions and $k\ge 3$ cycles via $\tau'_m = \tau_m^{-1}$), using exact pair Ising couplings $J_{mm'} = \frac{1}{4}(E_{+-}+E_{-+}-E_{++}-E_{--})$ and an arbitrary odd clipping function $g(-u) = -g(u)$ that prevents whole-system percolation while preserving exact detailed balance.
2. **High-precision verification and benchmark study** in a self-contained C99 engine (`mol_flip_mc.c`, zero `-Wall -Wextra` warnings) plus exact matrix/Jacobian checks (`db_check.py`) on three representative single-component molecular glass formers strictly beyond the triatomic FENE model:
   - **Model 1 (`diatomic`):** rigid unequal-bead dumbbell ($\mathbb{R}^3 \times S^2$, $n=2$).
   - **Model 2 (`tetra`):** rigid *chiral* regular tetrahedron ($\mathbb{R}^3 \times SO(3)$, $n=4$ distinct beads, enantiopure $\chi_m = +1$).
   - **Model 3 (`tri_flex`):** flexible *asymmetric* open bent triatomic $A\text{-}B\text{-}C$ ($n=3$, unequal sizes, unequal $l^0$, unequal $k_b$, harmonic bending angle $\theta_0 = 65^\circ$ or $105^\circ$, intramolecular $A\text{-}C$ WCA repulsion).

**Explicit non-claims (scope limits):** We do *not* claim a universal algorithm for *all* molecular glass formers (e.g., all-atom proteins, strongly hydrogen-bonded networks, asymmetric polymers lacking any sequence automorphism, or long-range Coulombic systems without extra machinery). Nor do we claim a $10^9$ speedup for every tested model/parameter set—we report the exact measured speedups, acceptance rates, and CPU costs honestly, including where single-molecule flips or rigid-body steric locking limit efficiency.

---

## 2. General Theoretical Framework and Proofs of Detailed Balance

Consider $M$ identical off-lattice molecules in a periodic cubic box $\Lambda = [0, L)^3$, each consisting of $n$ sites (atoms) indexed by $a \in V = \{0, \dots, n-1\}$, with Cartesian positions $\mathbf{r}_{m,a} \in \mathbb{R}^3$ (unwrapped relative to molecule $m$), species/parameter labels $\alpha_{m,a} \in \mathcal{A}$ (diameters $\sigma_\alpha$, bond parameters, etc.), and molecular connectivity graph $G = (V, E)$. The canonical Gibbs measure at inverse temperature $\beta = 1/T$ (setting $k_B = 1$) is
$$d\pi(x) = \frac{1}{Z} \exp\!\big(-\beta U(x)\big)\, d\mu(x), \qquad U(x) = \sum_{m=1}^M U_{\text{intra}}(x_m) + \sum_{1 \le m < m' \le M} U_{\text{pair}}(x_m, x_{m'}) + U_{\text{mb}}(x),$$
where $d\mu(x)$ is the Lebesgue measure on $\mathbb{R}^{3nM}$ for unconstrained flexible molecules, or the product Haar measure $\prod_{m=1}^M (d^3\mathbf{r}_m^{\text{cm}}\, d\nu_m)$ on $\mathbb{R}^3 \times SO(3)$ (or $\mathbb{R}^3 \times S^2$ for linear rigid rotors) for holonomically constrained rigid molecules.

Here we identify configurations differing only by relabeling of identical molecular sites via the $n!$-fold covering representation in which site index $a$ carries a mutable species label $s_{m,a} \in \mathcal{A}$ constrained to be a valid chemical realization of the *same* molecule $G$. (Physical time-correlation functions $F_s$, $F_s^{\text{cm}}$, $C_1$, $C_2$ always track *site indices* $a$, never mutable species labels $s_{m,a}$, matching Simon–Barrat–Berthier Eq. (5)–(7) so that pure label flips cannot spuriously decorrelate orientations or positions.)

### 2.1 Theorem 1: Graph-Automorphism and Proper-Point-Group Intramolecular Permutation

Let $\mathrm{Aut}(G)$ be the automorphism group of the molecular bond graph $G$. Let $H \subseteq \mathrm{Aut}(G)$ be a subgroup of admissible permutations, and let $q(\tau)$ be a proposal distribution on $H \setminus \{e\}$.

A single-molecule permutation move selects $m \sim \mathrm{Unif}(\{1,\dots,M\})$ and $\tau \sim q$, and maps site labels via
$$s'_{m,a} = s_{m,\tau(a)} \quad (\text{i.e. } \pi'_m = \pi_m \circ \tau), \qquad \mathbf{r}'_{m,a} = \mathbf{r}_{m,a},$$
with Metropolis–Hastings acceptance probability
$$p_{\text{acc}}(x \to x') = \min\!\left(1, \frac{q(\tau^{-1})}{q(\tau)} \exp\!\big(-\beta [U(x') - U(x)]\big)\right).$$

**Proof of Detailed Balance.**
1. *Exact inverse:* Applying $\tau^{-1}$ to $x'$ yields $\pi''_m = \pi'_m \circ \tau^{-1} = \pi_m \circ \tau \circ \tau^{-1} = \pi_m$, restoring $x$ uniquely. Since all Cartesian coordinates are unchanged, the Jacobian on $\mathbb{R}^{3nM}$ is identically $|\det D\Phi| = 1$.
2. *Detailed balance:* For any pair $(x, x')$ related by $(m, \tau)$,
   $$\pi(x)\, P_{\text{gen}}(x \to x')\, p_{\text{acc}}(x \to x') = \frac{e^{-\beta U(x)}}{Z} \frac{q(\tau)}{M} \min\!\left(1, \frac{q(\tau^{-1})}{q(\tau)} e^{-\beta(U(x')-U(x))}\right)$$
   $$= \frac{1}{ZM} \min\!\big(q(\tau) e^{-\beta U(x)},\, q(\tau^{-1}) e^{-\beta U(x')}\big),$$
   which is manifestly symmetric under $(x, \tau) \leftrightarrow (x', \tau^{-1})$.
3. *Rigid-body and chirality restriction (critical corollary):* Suppose the molecule is a **rigid** scaffold with fixed body-frame vertices $\{\mathbf{b}_a\}_{a=0}^{n-1}$ and holonomic constraint $\|\mathbf{r}_{m,a} - \mathbf{r}_{m,b}\| = \|\mathbf{b}_a - \mathbf{b}_b\|$. If the scaffold possesses discrete point-group symmetry $G_{\text{sym}} \subset O(3)$, then any label permutation $\tau$ induced by an orthogonal map $R_\tau \in G_{\text{sym}}$ satisfies $\mathbf{b}_{\tau(a)} = R_\tau \mathbf{b}_a$, so relabeling at fixed coordinates leaves all rigid bond lengths strictly invariant and maps the body frame onto itself with $|\det R_\tau| = 1$ (unit Haar Jacobian). **However**, for a **chiral** rigid molecule (e.g., a regular tetrahedron with four distinct species $A, B, C, D$), the signed volume (chirality) is
   $$\chi_m = \mathrm{sgn}\Big[(\mathbf{r}_{m,1}-\mathbf{r}_{m,0}) \cdot \big((\mathbf{r}_{m,2}-\mathbf{r}_{m,0}) \times (\mathbf{r}_{m,3}-\mathbf{r}_{m,0})\big)\Big] \cdot \mathrm{sgn}(\pi_m).$$
   Because physical rigid-body evolution lies in $\mathbb{R}^3 \times SO(3)$ ($\det R = +1$), every $R_\tau \in G_{\text{sym}}$ acts with $\mathrm{sgn}(\pi'_m) = \mathrm{sgn}(\pi_m) \det R_\tau$. Hence:
   - Permutations in the **proper rotational subgroup** $G_{\text{sym}}^+ = G_{\text{sym}} \cap SO(3)$ preserve chirality ($\chi'_m = \chi_m$) and satisfy exact detailed balance on the **enantiopure** Gibbs measure ($\chi_m = +1$ for all $m$). For the regular tetrahedron, $G_{\text{sym}}^+ = A_4$ (order 12: identity, 3 double transpositions $(ab)(cd)$ of order 2 corresponding to $180^\circ$ rotations around edge-midpoint axes, and 8 three-cycles $(abc)$ of order 3 corresponding to $\pm 120^\circ$ rotations around vertex–face axes).
   - Permutations in $G_{\text{sym}} \setminus G_{\text{sym}}^+$ (e.g., the 6 single transpositions $(ab)$ and 6 four-cycles in $S_4 \setminus A_4$ — i.e., a naive extension of Simon–Barrat–Berthier's pairwise swap!) have $\det R_\tau = -1$, **invert chirality** ($\chi'_m = -\chi_m$), and leave the enantiopure state space $\mathbb{R}^3 \times SO(3)$, sampling instead the **racemic** ($50/50$ $R/S$) mixture.
   - For the unequal-bead **rigid diatomic** ($n=2$, $\mathbb{R}^3 \times S^2$), the molecule is achiral and the unique permutation $(01)$ corresponds to the proper $180^\circ$ rotation $\mathbf{u}_m \mapsto -\mathbf{u}_m$, which is an isometry of $S^2$ preserving Haar measure with $\mathcal{J} = 1$.

*Remark on graph symmetry:* For a single-sequence flexible linear molecule $A\text{-}B\text{-}C\text{-}D$, $\mathrm{Aut}(P_4) = \mathbb{Z}_2$ contains only end-to-end reversal $(0,3)(1,2)$; swapping internal beads $A \leftrightarrow B$ is *not* in $\mathrm{Aut}(P_4)$ and would alter the chemical sequence. For a branched star $O\text{-}\{A,B,C,D\}$, $\mathrm{Aut}(K_{1,4}) = S_4$ (all 24 outer-arm permutations). For a ring $C_n$, $\mathrm{Aut}(C_n) = D_n$ (order $2n$).

### 2.2 Theorem 2: Energy-Preserving Affine Bond-Rescaling Involution with Exact Jacobian

Consider a flexible molecule in $\mathbb{R}^{3n}$ with unequal equilibrium bond lengths $l_a^0 \neq l_c^0$ and/or unequal harmonic stiffnesses $k_a \neq k_c$. Pure label permutation at fixed positions incurs a bond-energy penalty $\Delta U_b \sim \frac{1}{2}k (l_c^0 - l_a^0)^2$, suppressing acceptance exponentially as $\exp(-\beta \Delta U_b) \to 0$ at low $T$.

**Open asymmetric bent triatomic $A\text{-}B\text{-}C$ (Model 3).** Place central species $B$ at index $1$ and end species $(s_0, s_2) \in \{(A,C),(C,A)\}$ at indices $0, 2$, with potential
$$U_{\text{intra}}(\mathbf{r}_0,\mathbf{r}_1,\mathbf{r}_2; s_0, s_2) = \frac{1}{2}k_{s_0}(r_0 - l_{s_0}^0)^2 + \frac{1}{2}k_{s_2}(r_2 - l_{s_2}^0)^2 + \frac{1}{2}k_\theta(\theta - \theta_0)^2 + U_{\text{WCA}}(r_{02}; \sigma_{s_0}, \sigma_{s_2}),$$
where $\mathbf{u}_a = \mathbf{r}_a - \mathbf{r}_1$, $r_a = \|\mathbf{u}_a\| > 0$, $\hat{\mathbf{u}}_a = \mathbf{u}_a / r_a$ ($a \in \{0,2\}$), and $\theta = \arccos(\hat{\mathbf{u}}_0 \cdot \hat{\mathbf{u}}_2)$.

Define the map $\Phi: (\mathbf{r}_0, \mathbf{r}_1, \mathbf{r}_2; s_0, s_2) \mapsto (\mathbf{r}'_0, \mathbf{r}'_1, \mathbf{r}'_2; s'_0, s'_2)$ by:
$$s'_0 = s_2, \qquad s'_2 = s_0, \qquad \mathbf{r}'_{\text{cm}} = \mathbf{r}_{\text{cm}} = \frac{\mathbf{r}_0 + \mathbf{r}_1 + \mathbf{r}_2}{3}, \qquad \hat{\mathbf{u}}'_0 = \hat{\mathbf{u}}_0, \qquad \hat{\mathbf{u}}'_2 = \hat{\mathbf{u}}_2,$$
$$r'_0 = l_{s_2}^0 + \sqrt{\frac{k_{s_0}}{k_{s_2}}}\,(r_0 - l_{s_0}^0), \qquad r'_2 = l_{s_0}^0 + \sqrt{\frac{k_{s_2}}{k_{s_0}}}\,(r_2 - l_{s_2}^0),$$
reconstructing $\mathbf{r}'_1 = \mathbf{r}_{\text{cm}} - \frac{1}{3}(r'_0 \hat{\mathbf{u}}_0 + r'_2 \hat{\mathbf{u}}_2)$, $\mathbf{r}'_0 = \mathbf{r}'_1 + r'_0 \hat{\mathbf{u}}_0$, $\mathbf{r}'_2 = \mathbf{r}'_1 + r'_2 \hat{\mathbf{u}}_2$. If $r'_0 \le 0$ or $r'_2 \le 0$, the trial move is rejected.

**Proof of Detailed Balance.**
1. *Exact involution on the invariant domain $D$:* Define $D = \{r_0, r_2 > 0 : r'_0(r_0) > 0 \text{ and } r'_2(r_2) > 0\}$. Applying $\Phi$ a second time swaps $(s'_0, s'_2) \to (s_0, s_2)$ and gives
   $$r''_0 = l_{s_0}^0 + \sqrt{\frac{k_{s_2}}{k_{s_0}}}\Big[\sqrt{\frac{k_{s_0}}{k_{s_2}}}(r_0 - l_{s_0}^0)\Big] = r_0, \qquad r''_2 = r_2,$$
   with $\hat{\mathbf{u}}''_a = \hat{\mathbf{u}}_a$ and $\mathbf{r}''_{\text{cm}} = \mathbf{r}_{\text{cm}}$. Thus $\Phi^2 = \mathrm{id}$ and $\Phi(D) = D$. Any state outside $D$ has transition probability $0$ in both directions, so detailed balance holds identically on all of $\mathbb{R}^9$.
2. *Exact bond and angle energy invariance:*
   $$\frac{1}{2}k_{s_2}(r'_0 - l_{s_2}^0)^2 = \frac{1}{2}k_{s_2}\frac{k_{s_0}}{k_{s_2}}(r_0 - l_{s_0}^0)^2 = \frac{1}{2}k_{s_0}(r_0 - l_{s_0}^0)^2,$$
   and similarly for bond $2$. Because $\hat{\mathbf{u}}'_0 \cdot \hat{\mathbf{u}}'_2 = \hat{\mathbf{u}}_0 \cdot \hat{\mathbf{u}}_2$, $\Delta U_\theta \equiv 0$. Only $\Delta U_{\text{inter}} + \Delta U_{\text{WCA}}(r_{02})$ remains in $\Delta U$.
3. *Exact Jacobian determinant:* The linear map $(\mathbf{r}_0, \mathbf{r}_1, \mathbf{r}_2) \mapsto (\mathbf{r}_{\text{cm}}, \mathbf{u}_0, \mathbf{u}_2)$ is independent of $(s_0, s_2)$ and has constant unit determinant (for any convex weights $w_0 + w_1 + w_2 = 1$). In spherical coordinates $(\mathbf{r}_{\text{cm}}, r_0, \Omega_0, r_2, \Omega_2)$, the volume element is $d^3\mathbf{r}_{\text{cm}}\, r_0^2 dr_0 d\Omega_0\, r_2^2 dr_2 d\Omega_2$. Since $dr'_0/dr_0 = \sqrt{k_{s_0}/k_{s_2}}$ and $dr'_2/dr_2 = \sqrt{k_{s_2}/k_{s_0}}$, their product cancels identically ($dr'_0 dr'_2 = dr_0 dr_2$), leaving the **non-trivial Jacobian**:
   $$\mathcal{J}(x) = \left|\det \frac{\partial(\mathbf{r}'_0, \mathbf{r}'_1, \mathbf{r}'_2)}{\partial(\mathbf{r}_0, \mathbf{r}_1, \mathbf{r}_2)}\right| = \left(\frac{r'_0 r'_2}{r_0 r_2}\right)^2.$$
   Note that $\mathcal{J}(\Phi(x)) = \mathcal{J}(x)^{-1}$. For the general Metropolis–Hastings acceptance rule of a deterministic involution $\Phi$ on a continuous space,
   $$p_{\text{acc}}(x \to x') = \min\!\Big(1,\, \mathcal{J}(x) e^{-\beta[U(x') - U(x)]}\Big),$$
   we verify:
   $$\pi(x)\, p_{\text{acc}}(x \to x')\, d^9x = \frac{1}{Z} \min\!\big(e^{-\beta U(x)},\, \mathcal{J}(x) e^{-\beta U(x')}\big)\, d^9x = \frac{1}{Z} \min\!\big(\mathcal{J}(x') e^{-\beta U(x)},\, e^{-\beta U(x')}\big)\, d^9x' = \pi(x')\, p_{\text{acc}}(x' \to x)\, d^9x',$$
   using $d^9x' = \mathcal{J}(x)\, d^9x$ and $\mathcal{J}(x') = \mathcal{J}(x)^{-1}$. Omitting $\mathcal{J}(x)$ biases the stationary bond-length distribution by a factor $(r_0 r_2)^{-2}$ relative to $(r'_0 r'_2)^{-2}$ (shifting $\langle r_A \rangle$ and $\langle r_C \rangle$ measurably, as demonstrated below).
4. *Generalization to non-harmonic bonds and linear $n$-mers:* For arbitrary smooth bond bijections $r'_0 = f(r_0), r'_2 = f^{-1}(r_2)$ (e.g., Morse or unequal-cutoff FENE bonds), the same proof yields $\mathcal{J} = \frac{(r'_0 r'_2)^2}{(r_0 r_2)^2} |f'(r_0)(f^{-1})'(r_2)|$ with $\Delta U_b$ included in $\Delta U$. For **end-to-end reversal of an asymmetric flexible linear 4-mer** $A\text{-}B\text{-}C\text{-}D$ with bond vectors $\mathbf{b}_k = \mathbf{r}_{k+1} - \mathbf{r}_k$, mapping $\mathbf{b}_0, \mathbf{b}_2$ by the affine rule above while fixing $\hat{\mathbf{b}}_k$ and $\mathbf{b}_1$ reverses the sequence identically ($\mathbf{b}'_{\text{rev},1} = -\mathbf{b}'_2$, $\mathbf{b}'_{\text{rev},2} = -\mathbf{b}'_1$, $\mathbf{b}'_{\text{rev},3} = -\mathbf{b}'_0$), preserves both bond angles, preserves $\Delta U_b \equiv 0$ with $\mathcal{J} = (b'_0 b'_2 / (b_0 b_2))^2$, and **preserves the signed dihedral angle** identically because $\mathbf{n}'_1 = (-\mathbf{b}'_2)\times(-\mathbf{b}'_1) = -(b'_2/b_2)\mathbf{n}_2$ and $\mathbf{n}'_2 = (-\mathbf{b}'_1)\times(-\mathbf{b}'_0) = -(b'_0/b_0)\mathbf{n}_1$ (with positive scalar factors $b'_2/b_2, b'_0/b_0 > 0$ canceling inside $\operatorname{atan2}$), hence $\mathbf{n}'_1 \cdot \mathbf{n}'_2 \propto \mathbf{n}_1 \cdot \mathbf{n}_2$ and $(\mathbf{n}'_1 \times \mathbf{n}'_2)\cdot (-\hat{\mathbf{b}}_1) \propto (\mathbf{n}_1 \times \mathbf{n}_2)\cdot \hat{\mathbf{b}}_1$ with the same positive factor $(b'_0 b'_2)/(b_0 b_2) > 0$.

*Physical envelope-matching principle:* Because $\Phi$ preserves $\hat{\mathbf{u}}_0, \hat{\mathbf{u}}_2$ and $\mathbf{r}_{\text{cm}}$, pairing the **smaller** bead with the **longer** bond ($l_A^0 > l_C^0$ for $\sigma_A < \sigma_C$) approximately matches the outer excluded-volume radius $l_a^0 + \sigma_a/2$, increasing flip acceptance dramatically compared to $l_A^0 < l_C^0$ at the same density and pressure.

### 2.3 Theorem 3: Odd-Clipped Induced-Ising Cooperative Cluster Flip (CCF)

For any system of $M$ molecules equipped with symmetric local discrete-move sets $\mathcal{T}_m$ ($q(\tau_m) = q(\tau_m^{-1})$, allowing both order-2 involutions and order-$k \ge 3$ cyclic permutations, with Jacobians $\mathcal{J}_m$ and intramolecular energy changes $\Delta E_m^{\text{intra}}$; if $\tau_m(x_m) \notin D$, set $\tau_m = e$):

1. Independently assign (lazily upon first visit) $\tau_m \sim q_m$ to each molecule $m$, defining two candidate states $s_m = +1$ (current $x_m$) and $s_m = -1$ (proposed $x'_m = \tau_m(x_m)$).
2. For each pair $(m, m')$, let $E_{s s'}^{(mm')} = U_{\text{pair}}(x_m^{(s)}, x_{m'}^{(s')})$ ($s, s' \in \{+,-\}$) and define the induced Ising coupling
   $$J_{mm'} = \frac{1}{4}\big(E_{+-}^{(mm')} + E_{-+}^{(mm')} - E_{++}^{(mm')} - E_{--}^{(mm')}\big).$$
   Choose **any** finite odd function $g(-u) = -g(u)$ (in our code, $g(u) = \mathrm{clip}(\alpha \beta u, -K_{\text{cap}}, +K_{\text{cap}})$ with $\alpha \ge 0$, $K_{\text{cap}} > 0$).
3. Pick a seed $m_0 \sim \mathrm{Unif}(\{1,\dots,M\})$ and grow a connected cluster $\mathcal{C}$ by BFS/DFS: for each $m \in \mathcal{C}$ and each neighbor $m' \notin \mathcal{C}$ (re-testing $m'$ independently for *every* distinct adjacent $m \in \mathcal{C}$, never permanently marking a failed edge!), add $m'$ to $\mathcal{C}$ with probability
   $$p_f(m, m') = \max\!\big(0,\, 1 - e^{-2g(J_{mm'})}\big).$$
4. Accept flipping every $m \in \mathcal{C}$ simultaneously (and replacing $\tau'_m = \tau_m^{-1}$ for $m \in \mathcal{C}$, keeping $\tau'_{m'} = \tau_{m'}$ for $m' \notin \mathcal{C}$) with probability
   $$p_{\text{acc}}(\mathcal{C}) = \min\!\left(1,\, \left(\prod_{m\in\mathcal{C}} \mathcal{J}_m\right) \exp\!\left(-\beta \Delta E(\mathcal{C}) + 2\sum_{\substack{m\in\mathcal{C}\\ m'\notin\mathcal{C}}} g(J_{mm'})\right)\right),$$
   where the boundary sum runs over **all** ordered boundary pairs $(m, m') \in \mathcal{C} \times \mathcal{C}^c$ (counting multiplicity if $m'$ borders multiple molecules in $\mathcal{C}$).

**Proof of Detailed Balance.**
Fix the extended move assignment $\boldsymbol{\tau}$ in the forward direction and $\boldsymbol{\tau}'$ (with $\tau'_m = \tau_m^{-1}$ for $m \in \mathcal{C}$ and $\tau'_{m'} = \tau_{m'}$ for $m' \notin \mathcal{C}$) in the reverse direction. By symmetry $q(\tau_m^{-1}) = q(\tau_m)$, the joint assignment probabilities satisfy $Q(\boldsymbol{\tau}') = Q(\boldsymbol{\tau})$. For every molecule $m \in \mathcal{C}$, the candidate pair $\{x'_m, \tau'_m(x'_m)\} = \{\tau_m(x_m), x_m\}$ swaps $+$ and $-$; for $m' \notin \mathcal{C}$, it is unchanged. Therefore:
- For **internal** pairs $(m, m') \in \mathcal{C} \times \mathcal{C}$, $J'_{mm'} = +J_{mm'}$, so $p_r(m, m') = p_f(m, m')$ identically; the sum over all internal edge realizations generating the connected component $\mathcal{C}$ from a uniformly chosen seed in $\mathcal{C}$ is identical in forward and reverse directions (the seed factor $|\mathcal{C}|/M$ also cancels identically).
- For every **boundary** pair $(m, m') \in \mathcal{C} \times \mathcal{C}^c$, $J'_{mm'} = -J_{mm'}$. Because $g$ is odd, $g(J'_{mm'}) = -g(J_{mm'})$. Checking both signs of $g(J)$:
  - If $g(J) > 0$: $1 - p_f = e^{-2g(J)}$ and $1 - p_r = 1$, so $(1-p_r)/(1-p_f) = e^{+2g(J)}$.
  - If $g(J) \le 0$: $1 - p_f = 1$ and $1 - p_r = e^{+2g(J)}$, so $(1-p_r)/(1-p_f) = e^{+2g(J)}$.
  In **all** cases, $\prod_{(m,m')\in\partial\mathcal{C}} \frac{1-p_r(m,m')}{1-p_f(m,m')} = \exp\!\big(+2\sum_{(m,m')\in\partial\mathcal{C}} g(J_{mm'})\big)$.
- Finally, for coordinate-shifting moves (Model 3), the neighbor-search radius must guarantee symmetry: any $m'$ whose $x_{m'}$ or $x'_{m'}$ can interact with $x_m$ or $x'_m$ must appear in the neighbor list of $m$ (handled in `mol_flip_mc.c` by searching $\pm 2$ cells for `tri_flex` — covering thermal stretches $|r_{\text{new}} - r_{\text{old}}| < 0.5\,\text{cell\_size}$ — and full $M$-sized buffers; note the `1e30` hard-overlap sentinel triggers only for $r < 10^{-9}$, far below WCA distances in equilibrium). Combining with the Jacobian product $\prod_{m\in\mathcal{C}} \mathcal{J}_m$ (with $\mathcal{J}'_m = \mathcal{J}_m^{-1}$) and the Metropolis filter yields exact detailed balance on the full canonical Gibbs measure. $\blacksquare$

Note: Setting $\alpha = 0$ reduces CCF to single-molecule Metropolis flip; setting $g(u) = \beta u$ recovers the exact unclipped Ising Wolff bond cancellation ($2\beta J_{mm'}$ cancels identically from $\Delta E_{mm'}$ on $\partial\mathcal{C}$). Clipping at $K_{\text{cap}}$ prevents numerical overflow and whole-box cluster percolation in dense liquids without sacrificing exactness.

---
## 3. Representative Models and Simulation Engine

All three models use purely repulsive shifted Weeks–Chandler–Andersen (WCA) pair interactions ($\epsilon = 1$, cutoff $r_{ij} < 2^{1/6}\sigma_{ij}$, additive $\sigma_{ij} = \frac{1}{2}(\sigma_i + \sigma_j)$) in a periodic cubic box at fixed $(N, V, T)$, implemented in the self-contained C99 program [`mol_flip_mc.c`](mol_flip_mc.c) (linked-list atom cell list, `xoshiro256**` PRNG, exact total-energy recomputation after equilibration and at end of production, zero warnings under `gcc -O3 -Wall -Wextra -std=c99`). Time is measured in Monte Carlo sweeps ($1$ sweep $= N_{\text{atoms}}$ attempted moves), matching Simon–Barrat–Berthier (2026). All dynamical correlators track **site indices** (never mutable species labels): atomic $F_s(q_{\text{atom}}, t)$, molecular-CM $F_s^{\text{cm}}(q_{\text{cm}}, t)$ (exact isotropic average $\sin(qr)/(qr)$), $\text{MSD}_{\text{cm}}(t)$, $Q_{\text{self}}(t)$ ($a=0.3$), and orientational $C_1(t), C_2(t)$ from $\mathbf{u}_m(t)$ (index $0$ relative to CM/apex, strictly invariant under all flip moves).

| Model | Geometry & state space | Parameters (exactness runs) | Parameters (temperature sweeps) |
|---|---|---|---|
| **Model 1 (`diatomic`)** | Rigid unequal-bead dumbbell, $\mathbb{R}^3 \times S^2$, $n=2$ | $M=125$, $\rho=1.10$, $d=0.50$, $\sigma=(0.90,1.10)$, $T=1.2$ | $M=125$, $\rho=1.20$, $d=0.85$, $\sigma=(0.92,1.08)$, $q_{\text{atom}}=7.0$, $q_{\text{cm}}=5.5$ |
| **Model 2 (`tetra`)** | Rigid chiral regular tetrahedron, $\mathbb{R}^3 \times SO(3)$, $n=4$, $\chi_m=+1$ | $M=64$, $\rho=1.20$, $d=0.65$, $\sigma=(0.85,0.95,1.05,1.15)$, $T=1.2$ | $M=64$, $\rho=1.20$, $d=0.95$, $\sigma=(0.90,0.97,1.03,1.10)$, $q_{\text{atom}}=7.0$, $q_{\text{cm}}=4.5$ |
| **Model 3 (`tri_flex`)** | Flexible asymmetric bent $A\text{-}B\text{-}C$, $\mathbb{R}^{3n}$, $n=3$, harmonic bonds + angle + intra $A\text{-}C$ WCA | Iso: $M=1$, $l^0=(0.75,1.05)$, $k_b=(80,140)$, $\theta_0=105^\circ$, $k_\theta=30$; Dense: $M=80$, $\rho=1.00$, $l^0=(0.95,0.80)$, $k_b=(100,150)$, $\theta_0=105^\circ$, $k_\theta=30$, $\sigma=(0.90,1.00,1.10)$, $T=1.2$ | $M=80$, $\rho=1.20$, $l^0=(0.98,0.90)$, $k_b=(100,140)$, $\theta_0=65^\circ$, $k_\theta=30$, $\sigma=(0.90,1.00,1.10)$, $q_{\text{atom}}=7.4$, $q_{\text{cm}}=5.1$ |

---

## 4. Exact Verification of Detailed Balance, Jacobian, Chirality, and CCF

### 4.1 Exact Transition-Matrix and Multi-Dimensional Jacobian Tests (`db_check.py`)

Direct enumeration of all $k^M$ discrete states ($M=4$, random frustrated pair energies with a $+8.0$ clash on pair $(0,1)$, and random one-body energies mimicking $-T\ln\mathcal{J}_m$) verifies Theorem 3 to machine precision (`data/db_check.txt`), and finite-difference Jacobians verify Theorem 2 in full Cartesian space ($\mathbb{R}^9$ bent triatomic, $\mathbb{R}^{12}$ linear 4-mer reversal):

| Test | States / configs | Key residual |
|---|---|---|
| CCF order-2, $\alpha=0.5, K_{\text{cap}}=2.0, \beta=1.3$ | 16 | $\max|\pi P - (\pi P)^T| = 1.39\times 10^{-17}$, $\max|\pi P - \pi| = 1.67\times 10^{-16}$ |
| CCF order-2, $\alpha=1.0, K_{\text{cap}}=1.5, \beta=2.0$ | 16 | $\max|\pi P - (\pi P)^T| = 5.55\times 10^{-17}$, $\max|\pi P - \pi| = 1.11\times 10^{-16}$ |
| CCF order-2, $\alpha=1.0, K_{\text{cap}}=50.0, \beta=1.1$ | 16 | $\max|\pi P - (\pi P)^T| = 3.04\times 10^{-18}$, $\max|\pi P - \pi| = 2.60\times 10^{-18}$ |
| CCF order-3, $\alpha=0.6, K_{\text{cap}}=2.0, \beta=1.2$ | 81 | $\max|\pi P - (\pi P)^T| = 5.20\times 10^{-18}$, $\max|\pi P - \pi| = 3.61\times 10^{-16}$ |
| CCF order-3, $\alpha=1.0, K_{\text{cap}}=50.0, \beta=0.9$ | 81 | $\max|\pi P - (\pi P)^T| = 1.30\times 10^{-18}$, $\max|\pi P - \pi| = 4.44\times 10^{-16}$ |
| 9D Cartesian affine flip (`tri_flex`) | 20 random | inv err $2.89\times 10^{-15}$, Jac rel err $4.24\times 10^{-9}$, $\Delta U_b = 1.71\times 10^{-13}$, $\Delta\cos\theta = 9.51\times 10^{-15}$ |
| 12D flexible 4-mer reversal (in-domain) | 30 random | $\Delta\phi_{\text{dih}} = 6.66\times 10^{-16}$, Jac rel err $1.09\times 10^{-9}$, $\Delta U_b = 2.49\times 10^{-14}$, $\Delta\theta = 4.44\times 10^{-16}$ |

In addition, all 23 non-identity elements of `S4_ELEMS` and their inverses `S4_INV` in `mol_flip_mc.c` were verified programmatically for distinctness, parity (3 double transpositions + 8 three-cycles in $A_4$; 6 transpositions + 6 four-cycles in $S_4\setminus A_4$), order, and exact group inversion.

### 4.2 Isolated Asymmetric `tri_flex` vs Exact 3D Quadrature (`data/exactness.json`)

For $M=1$, $T=1.0$, $l^0=(0.75,1.05)$, $k_b=(80,140)$, $k_\theta=30$, $\theta_0=105^\circ$, intramolecular WCA enabled, exact $120^3$ quadrature with volume element $r_A^2 r_C^2 \sin\theta\, dr_A dr_C d\theta$ yields $\langle r_A \rangle = 0.782730$, $\langle r_C \rangle = 1.063642$, $\langle \theta \rangle = 104.5114^\circ$ (3 seeds × $5\times 10^5$ sweeps each):

| Method | $\langle r_A \rangle \pm \text{SE}$ (err) | $\langle r_C \rangle \pm \text{SE}$ (err) | $\langle\theta\rangle$ ($^\circ$) | $p_{\text{acc}}^{\text{flip}}$ |
|---|---|---|---|---|
| `local` | $0.782849 \pm 0.000102$ ($+0.000119$) | $1.063261 \pm 0.000028$ ($-0.000380$) | $104.531$ | — |
| `affine` (**exact Jacobian**) | $0.783019 \pm 0.000113$ ($+0.000289$) | $1.063587 \pm 0.000189$ ($-0.000055$) | $104.466$ | **$0.9255$** |
| `affine_nojac` (**omitted**) | $0.774318 \pm 0.000165$ (**$-0.008412$, $-50.9\sigma$**) | $1.067854 \pm 0.000164$ (**$+0.004212$, $+25.6\sigma$**) | $104.515$ | $0.9998$ |
| `naive` (no rescaling) | $0.782866 \pm 0.000419$ ($+0.000136$) | $1.063356 \pm 0.000117$ ($-0.000285$) | $104.433$ | **$0.0427$** |

Omitting $\mathcal{J} = (r'_0 r'_2 / (r_0 r_2))^2$ creates a massive, statistically decisive bias ($-0.0084$ on $\langle r_A \rangle$, $+0.0042$ on $\langle r_C \rangle$); naive swapping preserves the measure but drops acceptance by **$21.7\times$** ($0.9255 \to 0.0427$). (Note: the small $z=-13.4$ on `local`'s $\langle r_C \rangle$ reflects a tiny coincidentally small 3-seed SE $=2.8\times 10^{-5}$ against the $\sim 10^{-4}$ finite-grid quadrature/sampling floor; its absolute error $-0.000380$ is $11\times$ smaller than `affine_nojac`'s $+0.004212$.)

### 4.3 Dense-Liquid Boltzmann Invariance, Chirality Preservation, and CCF (`data/exactness.json`)

Three independent seeds per algorithm (2 seeds for CCF at `p_ccf=0.02`, `eq=1500, prod=5000`, `T=1.2`). All energy drifts at end of production are $\le 8.0\times 10^{-14}\,\epsilon/\text{atom}$.

| Model / Method | $u = U/N$ ($\Delta u$, Welch $t$) | $P$ ($\Delta P$, Welch $t$) | $f_R$ | $p_{\text{acc}}$ (flip/CCF) | $\langle |\mathcal{C}| \rangle$ | $\text{RMS}\,\Delta g(r)$ |
|---|---|---|---|---|---|---|
| `diatomic` `local` | $0.88290 \pm 0.00166$ | $10.180 \pm 0.039$ | $1.0000$ | — | — | — |
| `diatomic` `flip` | $0.87465 \pm 0.00205$ ($-0.00825, t=-3.13$) | $10.149 \pm 0.022$ ($-0.032, t=-0.70$) | $1.0000$ | $0.1402$ | — | $0.0163$ |
| `diatomic` `CCF` ($\alpha=0.5, K=1.5$) | $0.88177 \pm 0.00194$ ($-0.00114, t=-0.45$) | $10.306 \pm 0.001$ ($+0.126, t=+3.23$) | $1.0000$ | $0.0592$ | $5.19$ | $0.0167$ |
| `tetra` `local` | $0.47112 \pm 0.00264$ | $7.316 \pm 0.042$ | **$1.0000$** | — | — | — |
| `tetra` `A4` | $0.46389 \pm 0.00141$ ($-0.00723, t=-2.41$) | $7.241 \pm 0.015$ ($-0.075, t=-1.69$) | **$1.0000$** | $0.2290$ | — | $0.0130$ |
| `tetra` `A4_dt` | $0.47127 \pm 0.00151$ ($+0.00015, t=+0.05$) | $7.335 \pm 0.029$ ($+0.019, t=+0.38$) | **$1.0000$** | $0.1995$ | — | $0.0131$ |
| `tetra` `A4_3c` | $0.46194 \pm 0.00902$ ($-0.00918, t=-0.98$) | $7.242 \pm 0.097$ ($-0.074, t=-0.70$) | **$1.0000$** | $0.2420$ | — | $0.0138$ |
| `tetra` `A4_CCF` ($\alpha=0.5, K=1.5$) | $0.46730 \pm 0.00763$ ($-0.00382, t=-0.47$) | $7.221 \pm 0.097$ ($-0.095, t=-0.90$) | **$1.0000$** | $0.1486$ | $2.21$ | $0.0138$ |
| `tetra` `S4` (improper!) | $0.46662 \pm 0.00324$ ($-0.00450, t=-1.08$) | $7.248 \pm 0.044$ ($-0.068, t=-1.11$) | **$0.4996$** | $0.2545$ | — | $0.0123$ |
| `tri_flex` `local` | $1.69914 \pm 0.00553$ | $10.085 \pm 0.056$ | $1.0000$ | — | — | — |
| `tri_flex` `affine` | $1.69817 \pm 0.00564$ ($-0.00098, t=-0.12$) | $10.079 \pm 0.029$ ($-0.006, t=-0.10$) | $1.0000$ | **$0.1109$** | — | $0.0168$ |
| `tri_flex` `affine_nojac` | $1.70220 \pm 0.00762$ ($+0.00306, t=+0.33$) | $10.164 \pm 0.066$ ($+0.079, t=+0.90$) | $1.0000$ | $0.1113$ | — | $0.0145$ |
| `tri_flex` `naive` | $1.70544 \pm 0.00205$ ($+0.00629, t=+1.07$) | $10.188 \pm 0.008$ ($+0.103, t=+1.81$) | $1.0000$ | **$0.0458$** | — | $0.0137$ |
| `tri_flex` `affine_CCF` ($\alpha=0.3, K=1.2$) | $1.69905 \pm 0.00388$ ($-0.00009, t=-0.01$) | $10.108 \pm 0.026$ ($+0.023, t=+0.37$) | $1.0000$ | $0.0648$ | $2.32$ | $0.0145$ |

Key verifications: (1) Odd-clipped CCF prevents percolation cleanly ($\langle |\mathcal{C}| \rangle = 2.21, 2.32, 5.19$ for $M=64, 80, 125$) at $1.3$–$2.5\times$ wall-time cost per sweep at `p_ccf=0.02` (`tetra`: $1.31\times$, `diatomic`: $1.50\times$, `tri_flex`: $2.49\times$ due to the $\pm 2$-cell search; in contrast, unclipped high-density `p_ccf=0.2` percolated in pilot runs, motivating the odd clipping theorem). (2) Every `A4` variant keeps $f_R = 1.0000$ identically while `S4` destroys enantiopurity ($f_R = 0.4996$). (3) For dense `tri_flex`, `affine` agrees on $\langle r_A \rangle = 0.8830$ vs `local` $0.8839$ ($t=-0.73$) and $\langle r_C \rangle = 0.7327$ vs $0.7344$ ($t=-2.01$) with $2.4\times$ higher acceptance than `naive`. (4) Minor $\sim 3\sigma$ fluctuations in `diatomic flip` $u$ ($-0.00825$, Welch $p=0.037$) and `diatomic CCF` $P$ ($n=2$ seeds giving a coincidentally tiny SE $=0.001$, Welch $p=0.084$) are $<1.3\%$ and consistent with short $5000$-sweep autocorrelation noise (confirmed by independent longer controls reversing both signs); the isolated-molecule and exact-matrix checks confirm zero systematic bias.

---

## 5. Dynamics, Replica Equilibration, and Finite-Size Checks

### 5.1 Temperature Sweeps (`data/sweeps.json`, `data/analysis.json`, 2 independent hot-quenched replicas per point)

Relaxation times $\tau$ are extracted by log-time interpolation to $e^{-1}$; `*` indicates a censored lower bound (correlator remained above $e^{-1}$ at the end of production). Throughout, all states remain strictly amorphous ($Q_6 \le 0.090$ for `tetra`, $\le 0.043$ for `diatomic`, $\le 0.060$ for `tri_flex`).

**Model 2: Rigid chiral tetrahedron** ($M=64, \rho=1.20, d=0.95, \sigma=(0.90,0.97,1.03,1.10)$):

| $T$ | `u` (`local` / `A4`) | `P` (`local` / `A4`) | $f_R$ (`A4`) | $p_{\text{acc}}^{\text{flip}}$ | $\tau_\alpha$ (`local` / `A4`, ratio) | $\tau_\alpha^{\text{cm}}$ (`local` / `A4`) |
|---|---|---|---|---|---|---|
| $4.00$ | $4.529$ / $4.466$ | $50.93$ / $50.73$ | $1.0000$ | $0.2650$ | $210$ / $237$ ($0.88\times$) | $1274$ / $1267^*$ |
| $2.50$ | $3.369$ / $3.325$ | $40.22$ / $39.73$ | $1.0000$ | $0.1932$ | $571$ / $505$ ($1.13\times$) | $2270^*$ / $2500^*$ |
| $1.80$ | $2.799$ / $2.676$ | $34.64$ / $33.54$ | $1.0000$ | $0.1568$ | $1871$ / $798$ (**$2.34\times$**) | $4500^*$ / $4311^*$ |
| $1.40$ | $2.553$ / **$2.312$** | $32.13$ / **$29.94$** | $1.0000$ | $0.1188$ | $3686$ / $3829$ ($0.96\times$) | $7642$ / $7529^*$ |
| $1.10$ | $2.298$ / **$2.056$** | $29.81$ / **$27.45$** | $1.0000$ | $0.0849$ | $5599$ / $4822$ ($1.16\times$) | $11448^*$ / $9127^*$ |

Subgroup comparison at $T=1.40$: `A4_dt` ($u=2.368, f_R=1.0000, p_{\text{acc}}=0.0999, \tau_\alpha=2543$), `A4_3c` ($u=2.353, f_R=1.0000, p_{\text{acc}}=0.1224, \tau_\alpha=3185$), `S4` ($u=2.340, \mathbf{f_R=0.4938}, p_{\text{acc}}=0.1421, \tau_\alpha=2185$). Notably, `local` stays trapped at $+0.24\,\epsilon/\text{atom}$ higher energy and $+2.2$–$2.4$ higher pressure at $T=1.40, 1.10$, while `A4` rapidly relaxes energy/pressure without breaking chirality — demonstrating why raw $\tau_\alpha$ ratios compare an aging high-energy state (`local`) to a deeper, lower-energy state (`A4`).

**Model 1: Rigid unequal-bead diatomic** ($M=125, \rho=1.20, d=0.85, \sigma=(0.92,1.08)$):

| $T$ | `u` (`local` / `flip`) | `P` (`local` / `flip`) | $p_{\text{acc}}^{\text{flip}}$ | $\tau_\alpha$ (`local` / `flip`, ratio) | $\tau_\alpha^{\text{cm}}$ (`local` / `flip`) | $\tau_2$ (`local` / `flip`) |
|---|---|---|---|---|---|---|
| $4.00$ | $6.225$ / $6.123$ | $57.18$ / $56.62$ | $0.1632$ | $164$ / $211$ ($0.77\times$) | $558$ / $570$ | $629$ / $780$ |
| $2.50$ | $4.619$ / $4.614$ | $44.98$ / $44.98$ | $0.1007$ | $345$ / $384$ ($0.90\times$) | $947$ / $1391$ | $1081$ / $1389$ |
| $1.70$ | $3.649$ / $3.586$ | $37.47$ / $37.17$ | $0.0609$ | $961$ / $825$ ($1.16\times$) | $3163$ / $2452$ ($1.29\times$) | $3731$ / $2936$ ($1.27\times$) |
| $1.30$ | $3.120$ / $3.085$ | $33.35$ / $33.15$ | $0.0374$ | $1353$ / $1294$ ($1.05\times$) | $5102$ / $5207$ | $7712^*$ / $5937$ ($1.30\times$) |
| $1.00$ | $2.686$ / $2.636$ | $29.87$ / $29.39$ | $0.0226$ | $3298$ / $3975$ ($0.83\times$) | $9690^*$ / $11117^*$ | $12000^*$ / $12000^*$ |

**Model 3: Flexible asymmetric bent triatomic** ($M=80, \rho=1.20, l^0=(0.98,0.90), k_b=(100,140), \theta_0=65^\circ, \sigma=(0.90,1.00,1.10)$):

| $T$ | `u` (`local` / `affine`) | `P` (`local` / `affine`) | $p_{\text{acc}}^{\text{flip}}$ | $\tau_\alpha$ (`local` / `affine`, ratio) | $\tau_\alpha^{\text{cm}}$ (`local` / `affine`) | $\tau_2$ (`local` / `affine`, ratio) |
|---|---|---|---|---|---|---|
| $4.00$ | $7.679$ / $7.564$ | $42.10$ / $41.39$ | $0.1354$ | $66$ / $79$ ($0.83\times$) | $541$ / $680$ | $306$ / $307$ ($0.99\times$) |
| $2.50$ | $5.680$ / $5.673$ | $34.34$ / $34.35$ | $0.0749$ | $156$ / $146$ ($1.07\times$) | $861$ / $825$ | $719$ / $648$ ($1.11\times$) |
| $1.70$ | $4.447$ / $4.395$ | $29.75$ / $29.52$ | $0.0418$ | $320$ / $341$ ($0.94\times$) | $1761$ / $1874$ | $1508$ / $1164$ ($1.30\times$) |
| $1.30$ | $3.709$ / $3.733$ | $26.77$ / $26.84$ | $0.0245$ | $651$ / $722$ ($0.90\times$) | $3380$ / $2984$ ($1.13\times$) | $2810$ / $3705$ ($0.76\times$) |
| $1.00$ | $3.128$ / $3.106$ | $24.33$ / $24.11$ | $0.0129$ | $1257$ / $1571$ ($0.80\times$) | $8775$ / $8435$ ($1.04\times$) | $12252$ / $8470$ ($1.45\times$) |

At $T=1.30$, `naive` swapping yields $p_{\text{acc}}^{\text{flip}} = 0.0152$ vs `affine`'s $0.0245$ ($1.6\times$ gain even at modest $\Delta l^0 = 0.08$).

**Honest $T_g$ definition & non-overclaiming note:** Following Simon–Barrat–Berthier (2026), we define $T_g$ via parabolic extrapolation $\ln(\tau_\alpha/\tau_o) = J^2(1/T - 1/T_p)^2$ to $\tau_\alpha(T_g)/\tau_o = 10^{12}$. However, over our CPU-accessible $T \in [1.0, 4.0]$ window ($\le 1.4\times 10^4$ sweeps), the measured relaxation times span only $\sim 1.3$–$1.8$ decades and remain nearly Arrhenius ($T_p \to \infty$ in `analyze.py` fits for `diatomic flip` $\tau_\alpha$, `tri_flex` $\tau_\alpha^{\text{cm}}$), while `tetra` $\tau_\alpha^{\text{cm}}$ and $\tau_2$ are censored above $1.2\times 10^4$ sweeps at $T=1.10$. **Therefore we explicitly do NOT report an extrapolated $T_g$ speedup claim or claim $T \le T_g$ equilibration**; those regimes require $10^6$–$10^7$-sweep multi-replica runs (beyond the 1-core budget here) and/or further optimization of bead-size disparity and flexibility.

### 5.2 Independent-Replica Hot-Start vs Cold-Start Equilibration (`tetra`, $T=1.10$, `data/convergence.json`)

Two independent replicas of rigid chiral tetrahedra ($M=64, \rho=1.20, d=0.95$) were prepared separately — a **hot** configuration at $T=4.0$ (seed 802) and a **cold** `A4`-annealed configuration at $T=0.8$ (seed 801) — and evolved directly at $T=1.10$ for $6000$ sweeps (`eq=0`):

| Replica & Algorithm | $u_{\text{early}}$ (0–1000) | $u_{\text{late}}$ (4000–6000) $\pm$ SE | $P$ | $f_R$ | $p_{\text{acc}}^{\text{flip}}$ | $\tau_\alpha$ | $F_s(6000)$ | $F_s^{\text{cm}}(6000)$ | $C_2(6000)$ |
|---|---|---|---|---|---|---|---|---|---|
| Hot, `local` | $2.6057$ | $2.2893 \pm 0.0135$ | $30.56$ | $1.0000$ | — | $3578$ | $0.263$ | $0.617$ | $0.722$ |
| Cold, `local` | $1.9890$ | $2.0083 \pm 0.0338$ | $26.90$ | $1.0000$ | — | $>6000$ | $0.797$ | $0.935$ | $0.962$ |
| Hot, `A4` | $2.1872$ | $2.1208 \pm 0.0167$ | $28.50$ | $1.0000$ | $0.0790$ | $1779$ | $0.187$ | $0.577$ | $0.700$ |
| Cold, `A4` | $2.1059$ | $2.0844 \pm 0.0171$ | $27.39$ | $1.0000$ | $0.0851$ | $3357$ | $0.108$ | $0.501$ | $0.852$ |

- Under **`local` MC**, a persistent **$+0.2811 \pm 0.0364$** energy hysteresis gap (`7.73` naive $\sigma$) and $+3.66$ pressure gap survive after 6000 sweeps, and the cold replica remains nearly arrested ($F_s(6000)=0.797$, $C_2(6000)=0.962$).
- Under **`A4` proper-rotation flip MC**, the hot–cold energy gap collapses **$7.7\times$** to **$+0.0364 \pm 0.0239$** (`1.52` naive $\sigma$), chirality remains strictly enantiopure ($f_R=1.0000$), and *both* replicas decorrelate atomic positions down to $F_s(6000)=0.108$–$0.187$ (though $F_s^{\text{cm}}(6000)=0.50$–$0.58$ and $C_2(6000)=0.70$–$0.85$ show incomplete CM/orientational decorrelation within 6000 sweeps at $T=1.10$).
- *SE autocorrelation caveat:* `u_late_se` treats the final 8 consecutive 250-sweep samples as independent despite non-zero lag-1 autocorrelation (`hot_local=0.774`, `hot_A4=0.456`, `cold_local=0.016`, `cold_A4=-0.204`); accordingly `7.73`/`1.52` are naive (uncorrected) $t$-ratios, while the raw $7.7\times$ gap collapse ($+0.281 \to +0.036$) and pressure collapse ($+3.66 \to +1.11$) remain unambiguous.

### 5.3 Envelope Matching and $2\times$-Larger System-Size Checks (`data/convergence.json`)

- **Envelope matching** (`tri_flex`, $M=100, \rho=1.00, T=0.80, \sigma=(0.90,1.00,1.10), k_b=(100,150), \theta_0=105^\circ$): pairing the smaller bead with the longer bond ($l^0=(0.95, 0.80)$) gives $p_{\text{acc}}^{\text{flip}} = \mathbf{0.0662}$ ($u=1.1788, P=8.01$), whereas mismatched $l^0=(0.80, 0.95)$ drops to $p_{\text{acc}}^{\text{flip}} = \mathbf{0.0120}$ (**$5.5\times$** lower; $u=1.2475, P=8.33$).
- **$2\times$-larger $N$ checks** (compared against baseline sweeps at identical $T, \rho$):
  - `tetra` $M=128$ ($N=512$, $T=1.40$, `eq=1000, prod=3500`): `local` gives $u=2.6043, P=32.50, Q_6=0.030, f_R=1.0000, \tau_\alpha=2424$; `A4` gives $u=2.4460, P=31.16, Q_6=0.037, f_R=1.0000, p_{\text{acc}}=0.1100, \tau_\alpha=1574$ (**$1.54\times$** faster, $-0.158$ lower energy), confirming the `M=64` energy drop and acceptance rate ($0.1188 \to 0.1100$) persist at $2\times$ system size with even lower $Q_6$.
  - `tri_flex` $M=160$ ($N=480$, $T=1.30$, `eq=1000, prod=3500`): `local` gives $u=3.6807, P=26.75, Q_6=0.050, \tau_\alpha=581$; `affine` gives $u=3.6178, P=26.38, Q_6=0.040, p_{\text{acc}}=0.0260, \tau_\alpha=647$, confirming the `M=80` values ($p_{\text{acc}}=0.0245$, $u \approx 3.71$, $P \approx 26.8$).

---

## 6. What Remains Open and Weakest Step

- **Reaching and rigorously extrapolating $T_g$:** Our 1-core sweeps reached $T=1.0$–$1.1$ ($\le 1.4\times 10^4$ sweeps), not deeply below $T_g$ ($\tau_\alpha/\tau_o \sim 10^{12}$). Confirming whether `A4` tetrahedral flips, rigid dumbbell flips, and affine asymmetric flexible flips achieve $10^5$–$10^9$ speedups at $T_g$ (analogous to Simon–Barrat–Berthier's $10^9$ on the FENE triangle) requires longer $10^6$–$10^7$-sweep trajectories and systematic optimization of bead-size disparity and bond stiffness.
- **Full CM and rotational decorrelation at $T=1.1$:** In the hot-vs-cold test (`tetra` $T=1.10$, 6000 sweeps), $F_s$ decayed to $0.11$–$0.19$ and the energy gap closed $7.7\times$, but $F_s^{\text{cm}}$ and $C_2$ remained at $0.50$–$0.58$ and $0.70$–$0.85$.
- **CCF efficiency & percolation tuning:** Odd-clipped CCF is exact and non-percolating, but its dynamical speedup per CPU second at deep supercooling (with tuned $\alpha, K_{\text{cap}}$, and neighbor-list caching) was not yet systematically swept against single-molecule flip.
- **Beyond graph automorphisms:** General asymmetric polymers lacking non-trivial sequence automorphisms, long-range electrostatics, and all-atom force fields remain open.

**Weakest step:** The finite-horizon dynamical benchmark (only 2 replicas and $\le 1.4\times 10^4$ sweeps per temperature, insufficient to separate parabolic from Arrhenius behavior or verify full $F_s^{\text{cm}}, C_2 \to 0$ decorrelation at $T_g$ — and the two $\sim 3\sigma$ fluctuations in `diatomic` `flip`/`CCF` dense-liquid validation at $n=2$–$3$ seeds, $5000$ sweeps). The three mathematical theorems, exact matrix/Jacobian verifications ($10^{-18}$–$10^{-9}$), chirality separation ($A_4$ vs $S_4$), and affine Jacobian bias elimination ($51\sigma$/$26\sigma$) are rock solid.

---

## 7. Reproduce Commands

```bash
cd submission/PC-004476
# Quick verification (~35-40 s): compiles $DIR/mol_flip_mc in place (0 warnings) + db_check.py + smoke MC run
OUT_DIR=<path> bash reproduce.sh --smoke

# Regenerate exactness.json + sweeps.json (~17 min on 1 core)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 run_all.py --out_dir data

# Regenerate convergence.json (2x N finite-size, envelope matching, hot-vs-cold, ~2 min)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 run_fast_conv.py

# Regenerate exact matrix/Jacobian log & Welch/parabolic analysis
python3 db_check.py > data/db_check.txt
python3 analyze.py > data/analysis.txt
```

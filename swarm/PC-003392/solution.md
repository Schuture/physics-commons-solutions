# Second-Order Transport of Near-Resonant Mixing Fermions in Electroweak Baryogenesis (PC-003392)

## 1. Executive Summary and Scope

We derive, symbolically verify, and numerically evaluate the coupled two-flavor Dirac fermion Kadanoff–Baym (KB) constraint, kinetic, and continuity equations through second order in planar bubble-wall gradients, $\mathcal{O}((L_w T)^{-2})$, retaining:

1. **Full $2\times 2$ diagonal and off-diagonal flavor correlations** in both the flavor basis and the local biunitary mass eigenbasis ($m_d = U m V^\dagger$, with gauge-covariant connections $\Xi_L = (\partial_z U)U^\dagger$, $\Xi_R = (\partial_z V)V^\dagger$),
2. **Full spin ($s = \pm 1$) and chirality ($L, R$) structure** across the $8\times 8$ $(\text{Dirac}\otimes 2\text{-flavor})$ system in the Weyl basis,
3. **Leading-order thermal self-energies**, including both Hermitian dispersive shifts ($a_I \not\!k P_I + b_I \not\!u P_I$, with wave-function factors $Z_I = 1 - a_I$, and optional exact 1-loop fermionic HTL self-energy with particle + plasmino branches) and **non-universal, flavor- and chirality-asymmetric anti-Hermitian damping widths** $\Gamma_L = \mathrm{diag}(\Gamma_{L1},\Gamma_{L2})$, $\Gamma_R = \mathrm{diag}(\Gamma_{R1},\Gamma_{R2})$ without assuming $|\Delta\omega| \gg \gamma_1 + \gamma_2$ (physical pole half-width $\gamma_{Ii} = 2\Gamma_{Ii}/Z_{Ii}$),
4. **A leading-order KMS-consistent bath collision matrix** $\Sigma^{\lessgtr}(k) = \pm 2 n_F^{\rm eq}(k\cdot u) \Sigma_A$ (matching the bath-model scope of Ning, `arXiv:2611.38991`), **not** full momentum-dependent SM/MSSM $2\to 2$ gauge/Yukawa collision integrals.

Two complementary, independently derived numerical solvers span the entire $(\Delta m / T, \gamma / T, L_w T)$ parameter space for mass splittings $\Delta m / T \in [10^{-4}, 10]$:

- **Solver A** ([ctp_resummed_solver.py](file://ctp_resummed_solver.py)): exact $8\times 8$ plasma-rest-frame resummed matrix CTP solver through $\mathcal{O}(\partial^2)$ using the exact Moyal recursion (no narrow-width assumption, no $|\Delta\omega|\gg\gamma_1+\gamma_2$ assumption, no boosted-frame transverse-velocity approximation). Valid for $L_w^{-1} \ll \gamma_i$.
- **Solver B** ([kinetic_bvp_solver.py](file://kinetic_bvp_solver.py)): vectorized Crank–Nicolson nonlocal coupled matrix kinetic solver in the conserved-spin basis $S_z = \pm 1$ generalizing Konstandin, Prokopec, and Schmidt (KPS, `hep-ph/0410135`) to include Hermitian shifts $(a_c, b_c)$, unequal chiral/flavor widths $(\Gamma_L, \Gamma_R)$, exact per-eigenstate $k^0$-integration Jacobians $\tilde{k}_{0,i}/E_i$, and KPS spin-projected currents $j_L^z = \sum_s (-s) g_L^s$, $j_R^z = \sum_s (+s) g_R^s$. Valid for arbitrary $L_{\rm osc}/L_w$ when $\Delta m \gtrsim \gamma_i$.

### Main Quantitative Findings

1. **Exact Degenerate $U(2)$ Chiral-Phase Theorem (New):** For non-commuting left/right flavor rotations $m(z) = U_L^\dagger(z) m_d(z) U_R(z)$ in the overlapping-pole limit $\Delta m \ll \gamma_1 + \gamma_2$, both the KPS local-mass-basis approximation (`hep-ph/0410135` Eq. (`Green:short`)) and the on-shell kinetic truncation (Solver B) collapse as $\Delta m / \Gamma^2$ (underpredicting Solver A by **4.45×** at $\gamma=0.04T$, **13.0×** at $\gamma=0.08T$, and **68.6×** at $\gamma=0.20T$ for $\Delta m=0.08T, L_w T=40$; and **51.2×** on Scan C at $\Delta m=10^{-4}T, \gamma=0.08T, L_w T=20$), while the flavor-diagonal semiclassical force (`2607.28321`) vanishes identically ($\theta_1' = \theta_2' = 0$). In contrast, for flavor-universal $(\Gamma_L, \Gamma_R)$, Solver A approaches the exact, finite non-Abelian chiral-phase limit (exact at finite $\Gamma_L, \Gamma_R$, not merely $\mathcal{O}(\Gamma^0)$):
   $$\lim_{\Delta m \to 0} j_{L,a}^{z,[1]} = \mathrm{Tr}[\tau_a \mathcal{A}_L]\, m_0^2 K_3(m_0, \Gamma_L, \Gamma_R), \qquad \mathcal{A}_L \equiv \frac{i}{2 m_0^2}(m' m^\dagger - m m'^\dagger),$$
   verified to ratios `0.999963`, `0.999999`, `1.000000`, `1.000000` across $\gamma/T \in \{0.04, 0.08, 0.20, 0.50\}$ ([u2_and_ab_crosscheck.json](file://data/u2_and_ab_crosscheck.json)).
2. **Exact Matching Across All Three Regimes ($\Delta m/T \in [10^{-4}, 10]$):**
   - **Scan C (exact-eigenvalue rotation, fixed $\theta_L', \theta_R'$):** At $\gamma=0.01T < L_w^{-1}=0.05T$, Solver B rises **14.7×** from `1.452e-6` ($\Delta m=10^{-4}T$) to a nonlocal resonance peak `2.132e-5` ($\Delta m=0.464T$). At $\gamma=0.08T$, Solver B's spatial peak rises **54×** from `4.166e-7` to `2.267e-5` ($\Delta m=1.0T$; downstream-shifted peak vs `z=0` value `1.921e-5`, 16% below `A_eq_jLz3(z=0)=2.285e-5`; peak within **0.8%** of `2.285e-5` and `S3`: `1.160e-6` vs `1.119e-6`, **3.7%**). In the hierarchical regime ($\Delta m=2.0, 5.0T$, $\gamma=0.02T$, $L_w T=40$), Solvers A and B (`z=0`) agree to **0.055%** and **0.47%**.
   - **Scan A (physical Yukawa/chargino splitting):** Across all five decades $\Delta/T \in [10^{-4}, 10]$ with matched odd-in-$k^0$ $b_c$ convention (`a_c=0.05, b_c=0.35, gamma=0.08`), Solver A's total chiral source `A_full_S3_L` matches the Hermitian-shifted flavor-diagonal semiclassical force (`2607.28321`) to **4.6%** ($\Delta=10^{-4}T$, where $|\theta_i'| \approx 1.81\times 10^{-7}$ and both scale as $\Delta^2$ with $\mathrm{diag}(\mathcal{A}_L)\approx 0$), **3.0%** ($\Delta=1.0T$), and **1.0%** ($\Delta=10.0T$), and `A_full_nL` agrees to **1.1–1.2%**.
   - **Scan B (KPSS avoided crossing, fixed $y_1=0.3, y_2=0.6$):** At $\delta M=0$ ($\Delta m_{\rm phys}(0)=0.396T$), `A_full_S3_L` agrees with `SC2607_S3_L` to **4.3%** (and **0.26–0.59%** for $\delta M \in [4,10]T$); omitting $\Sigma_{\mathcal{H}}$ (tree-level KPS) overpredicts by **+19%** at $\delta M=0$ and **+29%** at $\delta M=10T$.
3. **Constant $b_I$ Breaks $C$ Symmetry:** A frequency-independent (even-in-$k^0$) shift $b_I \gamma^0 P_I$ as in `2611.38991` Eq. (4.10) acts like a vector chemical potential $\mu_V = b_I$ and generates a large CP-even charge shift (`-2.568e-3` at $b_c=0.4, \gamma=0.01T$ and `-3.828e-3` at $a_c=0.1, b_c=0.4$). Enforcing the physical odd-in-$k^0$ parity $b_I(k^0) = b_I k^0/\sqrt{(k^0)^2 + \epsilon_b^2 T^2}$ (or exact 1-loop HTL) restores exact $C$ invariance (`CP-even ~ 10^{-16}`), while shifting `SC2607_S3_L` at $\Delta=10T$ from `3.821e-5` to `2.793e-5` (`ratio A/SC2607 = 0.9899`).
4. **Unequal Widths $\Gamma_{L1}, \Gamma_{L2}, \Gamma_{R1}, \Gamma_{R2}$:** Flavor-asymmetric widths induce a non-vanishing **flavor-total** CP-odd source (`A_uneq_S3_L` up to `2.45e-8` on Scan C and `5.90e-8` at $\gamma_2/\gamma_1=4.0$, vs `1.2e-14` for equal widths). Note that the nonzero real-wall density in the `se2` symmetry test (`unequal_widths_real_wall_nL_CPeven = -6.775e-6`, `nV = -8.381e-6`, and `unequal_widths_CPeven_nL_sigma0 = -6.703e-6` in [exact_limits_and_continuity.json](file://data/exact_limits_and_continuity.json)) is caused **100% by the $C$-breaking constant $b_I$** inside `se2`, not by $\Gamma_L \neq \Gamma_R$: direct ablation on the identical real wall yields `nL = +1.32e-21, nV = +2.71e-20` with odd-in-$k^0$ $b_I$, and `nL = +6.80e-21, nV = -3.90e-20` with $b_I = 0, \Gamma_L \neq \Gamma_R$ (consistent with `2611.38991` Sec. 4.5, where the $\Gamma_L - \Gamma_R$ term multiplies the **CP-odd** phase gradient $\partial_t \alpha$ and therefore vanishes on a real wall).
5. **Exact Continuity, Symbolic Limits, and Wall-Thickness Scaling:** Pointwise SymPy continuity holds to $9.2\times 10^{-19}$–$2.5\times 10^{-16}$ at $\mathcal{O}(\partial^0, \partial^1, \partial^2)$ with $\mu \neq 0$; numerical 3D 2-flavor continuity holds to `5.0e-6`–`8.4e-6` (`sigma0` full, `1.0e-10`–`6.6e-10` single-mode) and `4.0e-4`–`2.2e-3` (`sigma3` thermal-only, `1.5e-13` for vector `V`). Across $L_w T \in \{5, 10, 20, 40\}$, Solver A preserves $L_w j_{L,3}^z$ and $L_w^2 S_{L,3}^3$ to all 16 digits in all three regimes.

---

## 2. Literature Context and Exact Conventions

We opened and directly cross-checked six primary references:
- **KPS (2004):** T. Konstandin, T. Prokopec, and M. G. Schmidt, *Kinetic description of fermion flavor mixing and CP-violating sources for baryogenesis*, Nucl. Phys. B 716 (2005) 373 [`hep-ph/0410135`].
- **KPSS (2005):** T. Konstandin, T. Prokopec, M. G. Schmidt, and M. Seco, *MSSM Electroweak Baryogenesis and Flavour Mixing in Transport Equations*, Nucl. Phys. B 738 (2006) 1 [`hep-ph/0505103`].
- **Cirigliano, Lee, & Tulin (2011):** *Resonant Flavor Oscillations in Electroweak Baryogenesis*, Phys. Rev. D 84 [`arXiv:1106.0747`].
- **van de Vis, de Vries, & Postma (2026):** *Bubble Trouble: a Review on Electroweak Baryogenesis*, Prog. Part. Nucl. Phys. 150, 104244 [`arXiv:2508.09989v2`].
- **Endo, Mura, & Tsuji (2026):** *Systematic derivation of the Boltzmann equation for electroweak baryogenesis*, JHEP 11 (2026) 215 [`arXiv:2607.28321v1`].
- **Ning (2026):** *CP-violating currents from resummed mass mixing in electroweak baryogenesis* [`arXiv:2611.38991v1`].

### Metric, Spinor, Wall-Frame, and Mass Conventions
- Signature $\eta_{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$, Weyl basis ordering $(\psi_L, \psi_R)$ with $\gamma^5 = \mathrm{diag}(-I_2, +I_2)$, $P_{L,R} = (1 \mp \gamma^5)/2$, and $P_a^{\rm dual} = \gamma^0 P_a \gamma^0$ (so $P_L^{\rm dual}=P_R$, $P_R^{\rm dual}=P_L$, $P_V^{\rm dual}=P_V$, $P_A^{\rm dual}=-P_A$).
- **Wall frame:** $z = z_{\rm lab} + v_w t$, broken phase at $z > 0$, symmetric phase at $z < 0$, plasma 4-velocity $u^\mu = \gamma_w(1,0,0,v_w)$, $\partial_t^{\rm plasma} = v_w \partial_z$, and $k\cdot u = \gamma_w(k^0 - v_w k_z)$.
- **Mass dictionary:** $\mathcal{L}_m = -\bar\psi_L m(z) \psi_R - \bar\psi_R m^\dagger(z) \psi_L$, so $M(z) = m(z) P_R + m^\dagger(z) P_L$. For a single Dirac fermion with $m(z) = m_D(z) e^{-i\alpha(z)}$, our convention matches `2611.38991` directly, relates to KPS via $m_{\rm KPS} = m^\dagger$ ($\theta_{\rm KPS} = -\alpha$), and matches `2607.28321` Eq. (82) with $M_5 = +m_D \sin\alpha$.
- **Conserved-spin basis $S_z = \gamma^0\gamma^3\gamma^5$:** In the Lorentz-boosted frame removing $\mathbf{k}_\parallel$ ($\tilde{k}_0 = \mathrm{sgn}(k_0)\sqrt{k_0^2 - k_\perp^2}$), $S_z$ commutes with $\not\!\tilde{k}$ and $\tilde{u}^0\gamma^0$ (verified symbolically in [symbolic_checks.json](file://symbolic_checks.json)), yielding two decoupled $4\times 4$ blocks ($s = \pm 1$). **Crucial subtlety:** $S_z$ does *not* commute with the transverse plasma-velocity term $\tilde{\mathbf{u}}_\parallel\cdot\vec\gamma_\parallel$ (`Sz_breaks_for_transverse_u_perp: true`). Solver A works in the full $8\times 8$ plasma rest frame and avoids this approximation entirely.
- **Weldon factor of 2:** Writing $\Sigma_A = 2\Gamma_L \gamma^0 P_L + 2\Gamma_R \gamma^0 P_R$, the retarded amplitude pole half-width is $\gamma_{Ii} = 2\Gamma_{Ii}/Z_{Ii}$, diagonal density relaxation rate is $2\gamma_{Ii} = 4\Gamma_{Ii}/Z_{Ii}$, and off-diagonal coherence damping rate is $\gamma_1 + \gamma_2 = 2(\Gamma_1 + \Gamma_2)/Z$.

### Benchmark Mass Matrices ($T = 1.0$, $f(z) = \frac{1}{2}[1 + \tanh(z/L_w)]$)
- **Benchmark A (physical Yukawa/chargino splitting, $\Delta \in [10^{-4}, 10]$):** $M_1 = 1$, $y_1 = 0.3\Delta$, $y_2 = 0.6\Delta$, $\phi = \pi/3$,
  $$m_A(z) = \begin{pmatrix} M_1 & y_2 f(z) e^{i\phi} \\ y_1 f(z) & M_1 + \Delta \end{pmatrix}.$$
- **Benchmark B (KPSS avoided crossing, $\delta M \in [-0.8, 10]$):** Same structure with $M_1 = 1.5$, fixed $y_1 = 0.3$, $y_2 = 0.6$, $\phi = \pi/3$, $m_{22} = M_1 + \delta M$ (minimum physical splitting $\Delta m_{\rm phys}(0) = 0.396\,T$ at $\delta M = 0$).
- **Benchmark C (exact-eigenvalue resonant flavor rotation, $\Delta \in [10^{-4}, 10]$):**
  $$m_C(z) = U_L^\dagger(z)\,\mathrm{diag}(e^{-i\alpha_0 f}, e^{+i\alpha_0 f})\,\mathrm{diag}(m_0, m_0 + \Delta)\,U_R(z),$$
  with $\theta_L(z) = 0.25 f(z)$, $\theta_R(z) = 0.15 f(z)$, $m_0 = 1.0$, $\alpha_0 = 0$, $\phi = \pi/3$ in $U_L$. Here $m_2 - m_1 = \Delta$ is strictly constant across the wall while $\theta_L', \theta_R'$ remain fixed, cleanly isolating the $L_{\rm osc} \sim L_w$ resonance and overlapping-pole physics.
- **Benchmark D (decoupled $M_{12}\to 0$ single Dirac):** $m_D = 0.7$, $m_D' = 0.04$, $m_D'' = -0.008$, $\alpha = 0.2$, $\alpha' = 0.015$, $\alpha'' = -0.003$ (matched directly against `2611.38991` Eqs. (4.14)–(4.15) & App. E and `2607.28321` Eqs. (111)–(113)).

---

## 3. Analytic Derivation Through $\mathcal{O}((L_w T)^{-2})$

### 3.1 Full $8\times 8$ Matrix Kadanoff–Baym Equations and Exact Moyal Recursion (Solver A)

Let $A_\mp(k,x) = \not\!k - M(x) - \Sigma_{\mathcal{H}}(k) \pm i\Sigma_A(k)$, with retarded/advanced inverses $R = A_-^{-1}$, $A = A_+^{-1}$, and statistical function $F = i(S^< + S^>) = R \star W \star A$ (more precisely, solving the exact matrix CTP Dyson equations $A_- \star R = \mathbb{I}$, $A \star A_+ = \mathbb{I}$, and $A_- \star F - F \star A_+ = W \star A - R \star W$ order by order in the Moyal product $(X\star Y) = X \exp[\frac{i}{2}(\overleftarrow{\partial}_x\cdot\overrightarrow{\partial}_k - \overleftarrow{\partial}_k\cdot\overrightarrow{\partial}_x)] Y$).

For a KMS-consistent bath at temperature $T$ with $W(k) = 2 w(k^0) \Sigma_A(k)$, where $w(k^0) = \tanh(k^0/2T)$ (full vacuum+thermal) or $w_{\rm th}(k^0) = \tanh(k^0/2T) - \mathrm{sgn}(k^0)$ (UV-finite thermal-only), and denoting $D_\sigma \equiv \eta_{\sigma\sigma}\partial_{k^\sigma}$ ($D_0 = +\partial_{k^0}$, $D_3 = -\partial_{k^3}$), the exact Moyal recursion through $\mathcal{O}(\partial^2)$ (for derivatives along direction $\sigma$) is:

- **$\mathcal{O}(\partial^0)$:** $R_0 = A_-^{-1}$, $A_0 = A_+^{-1}$, $F_0 = R_0 W_0 A_0$.
- **$\mathcal{O}(\partial^1)$:**
  $$R_1 = \frac{i}{2}\bigl[(D R_0) M_1 R_0 - R_0 M_1 (D R_0)\bigr], \qquad A_1 = \frac{i}{2}\bigl[(D A_0) M_1 A_0 - A_0 M_1 (D A_0)\bigr],$$
  $$F_1 = X_1 A_0 + X_0 A_1 - \frac{i}{2}\bigl[(\partial X_0)(D A_0) - (D X_0)(\partial A_0)\bigr], \qquad X_0 = R_0 W_0,\; X_1 = R_1 W_0 - \frac{i}{2}(\partial R_0) W_1,$$
  with the IBP-equivalent Eq. (A.9) form (eliminating $W_1$ derivatives so no $\delta(k^0)$ jump enters the thermal-only integral): $F_1^{(\rm A9)} = -i[(D R_0) M_1 F_0 - F_0 M_1 (D A_0)]$.
- **$\mathcal{O}(\partial^2)$:**
  $$R_2 = R_0\Bigl[\frac{i}{2}(-M_1 D R_1 - (D A_-)\partial R_1) - \frac{1}{8} M_2 D^2 R_0\Bigr], \qquad A_2 = \Bigl[\frac{i}{2}((\partial A_1)(D A_+) + (D A_1) M_1) - \frac{1}{8}(D^2 A_0) M_2\Bigr] A_0,$$
  $$F_2 = X_2 A_0 + X_1 A_1 + X_0 A_2 - \frac{i}{2}\bigl[(\partial X_1)(D A_0) - (D X_1)(\partial A_0) + (\partial X_0)(D A_1) - (D X_0)(\partial A_1)\bigr] - \frac{1}{8}\bigl[(\partial^2 X_0)(D^2 A_0) - 2(\partial D X_0)(\partial D A_0) + (D^2 X_0)(\partial^2 A_0)\bigr],$$
  where $X_2 = R_2 W_0 - \frac{i}{2}(\partial R_1) W_1 - \frac{1}{8}(\partial^2 R_0) W_2$.

Notice **no** assumption $|\Delta\omega| \gg \gamma_1 + \gamma_2$ or $\Gamma_1 = \Gamma_2$ is made anywhere: the full $8\times 8$ matrix inverses $A_\mp^{-1}$ retain overlapping poles, non-universal damping widths $\Gamma_{L1}, \Gamma_{L2}, \Gamma_{R1}, \Gamma_{R2}$, Hermitian shifts $(a_I, b_I)$ or 1-loop HTL $\Sigma_{\rm HTL}(k^0, |\mathbf{k}|) = a(k^0,k)\not\!k + b(k^0,k)\gamma^0$ with $Q_0(x) = \frac{1}{2}\ln\bigl|\frac{x+1}{x-1}\bigr|$ ($x=k^0/k$, regulated near the $|k^0|=k$ light-cone cusp by $\epsilon = \text{htl\_eps}\cdot\max(m_T, 0.1)$), and full chirality/spin mixing.

### 3.2 Exact Continuity Equation and Wave-Function Factor $Z_I = 1 - a_I$

Projecting the anti-Hermitian part of $A_- \star F - F \star A_+ = W \star A - R \star W$ with $P_a^{\rm dual}$ on the left and $P_a$ on the right gives the exact continuity equation separately for $\sigma = 0$ (temporal, $\propto v_w^2$) and $\sigma = 3$ (spatial, $\propto v_w^0$):
$$\partial_\sigma J_a^{\sigma,[1]} = S_a^{\rm mix,[2]} + S_a^{\Sigma_{\mathcal{H}},[2]} + S_a^{d,[2]},$$
where $J_a^{\sigma,[1]} = \frac{1}{2}\mathrm{Re}\int\frac{d^4 k}{(2\pi)^4}\mathrm{Tr}[P_a \gamma^\sigma F_1]$ and (at each $k$):
$$\begin{aligned}
S_a^{\rm mix} &= \frac{1}{2}\mathrm{Re}\,\mathrm{Tr}\bigl[P_a^{\rm dual}(-i M_0 F_2) - P_a(-i F_2 M_0)\bigr], \\
S_a^{\Sigma_{\mathcal{H}}} &= \frac{1}{2}\mathrm{Re}\,\mathrm{Tr}\Bigl[P_a^{\rm dual}\Bigl(-i\Sigma_{\mathcal{H}} F_2 + \frac{1}{2}(D\Sigma_{\mathcal{H}})\partial F_1\Bigr) - P_a\Bigl(-i F_2 \Sigma_{\mathcal{H}} - \frac{1}{2}(\partial F_1)(D\Sigma_{\mathcal{H}})\Bigr)\Bigr], \\
S_a^d &= \frac{1}{2}\mathrm{Re}\,\mathrm{Tr}\Bigl[P_a^{\rm dual}\Bigl(-\Sigma_A F_2 - i W A_2 + \frac{1}{2}W_1 \partial A_1 + \frac{i}{8}W_2 \partial^2 A_0\Bigr) - P_a\Bigl(+F_2\Sigma_A - i R_2 W - \frac{1}{2}(\partial R_1)W_1 + \frac{i}{8}(\partial^2 R_0)W_2\Bigr)\Bigr].
\end{aligned}$$
For flavor-diagonal $\Sigma_{\mathcal{H}} = \sum_I (a_I \not\!k + b_I\gamma^0)P_I$, the dispersive source satisfies $S_I^{\Sigma_{\mathcal{H}}} = +a_I\,\partial_\sigma J_I^{\sigma,[1]}$, giving the exact wave-function factor $Z_I = 1 - a_I$ on the left-hand side:
$$Z_I\,\partial_\sigma J_I^{\sigma,[1]} = S_I^{\rm mix,[2]} + S_I^{d,[2]} \qquad (\text{e.g. } S_{L1}^{\Sigma_{\mathcal{H}}} = -1.4201\times 10^{-8} = +0.08 \times (-1.7751\times 10^{-7})).$$
For the total vector current $V = L + R$, $S_V^{\rm mix} = 0$ identically (`-3.85e-22` numerically).

### 3.3 Coupled Local-Mass-Basis Kinetic Equations Through $\mathcal{O}(\partial^2)$ (Solver B)

In the conserved-spin basis $S_z = \pm 1$, rotating to the local mass eigenbasis $g_{Ld}^s = U g_L^s U^\dagger$, $g_{Rd}^s = V g_R^s V^\dagger$ with $m_d = U m V^\dagger = \mathrm{diag}(m_1, m_2) \ge 0$, $\Xi_L = (\partial_z U)U^\dagger$, $\Xi_R = (\partial_z V)V^\dagger$ (parallel-transported so $\Xi_{L,ii} = -\Xi_{R,ii} = -\frac{i}{2}\theta_i'$, where $\theta_i' = i(\Xi_{L,ii}-\Xi_{R,ii})$ is the gauge-invariant phase gradient), and $m_{{\rm eff},i} = m_i / Z$, the coupled $2\times 2$ matrix kinetic equation for each chirality ($A \in \{R, L\}$) reads:
$$\partial_z g_{Ad}^s = [\Xi_A, g_{Ad}^s] - \frac{i}{2 k_z}[m_{{\rm eff}}^2, g_{Ad}^s] - \frac{2(k\cdot u)}{k_z}\{\Gamma_{Ad}, g_{Ad}^s\} + S_{Ad}^{s,(1)} + S_{Ad}^{s,(2)},$$
where $\Gamma_{Ld} = U \Gamma_L U^\dagger$, $\Gamma_{Rd} = V \Gamma_R V^\dagger$ (so non-universal widths $\Gamma_1 \neq \Gamma_2$ couple diagonal populations to off-diagonal coherence!), $S_{Ad}^{s,(1)}$ contains the exact $\mathcal{O}(\partial)$ flavor-rotation, classical-force-transverse, and chiral-coupling terms from KPS Eq. (`gR:2nd-order`), and $S_{Ad}^{s,(2)}$ contains all four $\mathcal{O}(\partial^2)$ KPS terms including the diagonal semiclassical force $-\frac{i}{8}\big(M_A^{\prime\prime\dagger}\partial_{k_z}(g_B/k_z)M_A - \text{h.c.}\big) \to \pm\frac{s}{2\tilde{k}_0}(m_{\rm eff}^2 \alpha_i')'\partial_{k_z} n_0$. We include the exact per-eigenstate $k^0$-integration Jacobian $\tilde{k}_{0,i}/E_i$ inside $g_{Rd}^{(0)}, g_{Ld}^{(0)}$ and extract the exact KPS spin-projected currents $j_L^z = \sum_s (-s) g_{Lf}$ and $j_R^z = \sum_s (+s) g_{Rf}$. The $\mathcal{Q}$-odd (CP-odd) part is isolated via $g^{\slash{\mathcal{Q}}} = \frac{1}{2}[g(q=+1) - g(q=-1)]$ where $q\to -q$ flips $m_{\rm eff}^2$ and $S^{(2)}$.

---

## 4. Symbolic and Numerical Verification of All Exact Limits

### 4.1 Symbolic SymPy Checks ([symbolic_checks.json](file://symbolic_checks.json))

| Check | Result / Max Error |
|---|---|
| Clifford algebra, $\gamma^5$, $S_z$ block-diagonality & $[S_z, \gamma^3\gamma^0]=0$ | All `true` (`Sz_rot_diag = [1, 1, -1, -1]`) |
| Transverse velocity breaks $S_z$: $[S_z, \tilde{\mathbf{u}}_\parallel\cdot\vec\gamma_\parallel] \neq 0$ | `true` |
| Equilibrium KB constraint / kinetic / collision cancellation (equal & unequal widths) | `5.55e-17` / `1.67e-16` / `1.14e-16` / `7.66e-17` / `8.74e-19` |
| Unequal-width commutator cancellation (individual norm `0.0532`) | `7.32e-17` |
| Exact KPS `hep-ph/0410135` Eq. (`gR:2nd-order`) at $\mathcal{O}(\partial^{0,1,2})$ | `1.48e-16`, `3.39e-16`, `2.22e-16` (from `KE:gR:exact`: `2.29e-16`, `5.38e-14`, `2.33e-10`) |
| Moyal associativity / Hermiticity $\mathcal{O}(\partial^{0,1,2})$ / KB residual $\mathcal{O}(\partial^{0,1,2})$ | `2.23e-16` / `[5.65e-16, 3.24e-17, 3.90e-18]` / `[3.07e-16, 2.26e-17, 3.24e-18]` |
| Pointwise continuity $\partial_\mu J^\mu_a = S_a^{\rm mix} + S_a^{\rm coll}$ with $\mu\neq 0$ (`L1, L2, R1, R2`) | `5.9e-19` – `2.46e-16` across orders 0, 1, 2 |
| Constant-wall current vanishing | `0.0` |
| `2611.38991` Eq. (4.29) temporal/spatial & `2607.28321` Eqs. (90), (111)–(113) + boost | All exact `"0"` (`dOmega_const_ab = alpha_p*m_D^2*s*(1-a_c)/(a_c*kt0+b_c-kt0)`) |

### 4.2 Numerical Continuity, Decoupled Limits, and Symmetries ([exact_limits_and_continuity.json](file://data/exact_limits_and_continuity.json), [u2_and_ab_crosscheck.json](file://data/u2_and_ab_crosscheck.json))

- **2-flavor general-SE continuity** ($a_L=[0.08,-0.04], a_R=[-0.03,0.05], b_L=[0.3,0.5], b_R=[0.2,0.45], \Gamma_L=[0.08,0.16], \Gamma_R=[0.13,0.06]$):
  - `sigma0` (full vac+th, 3D): `rel_err` = `6.25e-6` (`L1`), `5.04e-6` (`L2`), `8.37e-6` (`L`), `8.23e-6` (`R`), `8.09e-6` (`V`, `S_mix = -3.85e-22`). Single-mode `sigma0`: `1.05e-10`–`6.56e-10`.
  - `sigma3` (thermal-only, 3D): `rel_err` = `4.03e-4` (`L1`), `8.02e-4` (`L2`), `1.94e-3` (`L`), `2.21e-3` (`R`), `1.50e-13` (`V`, `S_mix = 2.68e-22`).
- **Decoupled $M_{12}\to 0$ convergence onto `2611.38991` Eqs. (4.14)–(4.15) & App. E** ($\Gamma_L = 0.09 s$, $\Gamma_R = 0.17 s$):
  - `scale = 1.0 -> 0.3 -> 0.1 -> 0.04`: `nL` err `31.0% -> 9.33% -> 2.95% -> 1.16%`; `jLz` err `19.0% -> 5.64% -> 1.86% -> 0.75%`; `dz_jLz` err `25.9% -> 7.93% -> 2.63% -> 1.06%`.
- **Single-flavor match onto `2607.28321` with Hermitian shifts $(a_c, b_c)$ at $\gamma = 0.01T$:**
  - Const (even-in-$k^0$) $b_c$: `(0,0)` `nL=7.34e-5`, `jLz=0.72%`, `dz_jLz=1.03%`; `(0,0.4)` `nL=6.79e-5`, `jLz=1.02%`, `dz_jLz=1.72%` (**C-breaking CP-even = `-2.568e-3`**!); `(0.1,0)` `nL=1.12e-4`, `jLz=0.64%`, `dz_jLz=0.94%`; `(0.1,0.4)` `nL=1.04e-4`, `jLz=0.94%`, `dz_jLz=1.60%` (**C-breaking CP-even = `-3.828e-3`**!).
  - Odd-in-$k^0$ (`cp_symmetric_b=True`, apples-to-apples): `(0,0.4)` `nL=0.38%`, `jLz=0.86%`, `dz_jLz=1.43%`, `CP-even = +4.74e-16`; `(0.1,0.4)` `nL=0.37%`, `jLz=0.73%`, `dz_jLz=1.15%`, `CP-even = +1.18e-15`.
- **Symmetries & $\gamma\to 0$ finiteness:** Constant wall `max |J1| = 0.0`; real wall with equal widths `max |J1| = 2.87e-19`; static wall $v_w=0$: `nL = 0.0`, `jLz = +1.057e-5`. As $\gamma: 0.20 \to 0.01T$, 1-flavor equal-width `nL` saturates cleanly (`-7.993e-6 -> -7.863e-6`), and Benchmark C `dz_jLz_3` saturates (`+1.224e-6 -> +1.347e-6`).
- **Exact Degenerate $U(2)$ Theorem ($\Delta m = 0$, $m = m_0 U_L^\dagger U_R$, $L_w T = 20$):**

| $\gamma/T$ | $j_{L,3}^{z}$ (2-flavor Solver A) | $2\,j_{L,1}^{z}$ (exact $U(2)$ formula) | Ratio |
|---:|---:|---:|---:|
| `0.04` | `+2.663566e-05` | `+2.663666e-05` | `0.999963` |
| `0.08` | `+2.611372e-05` | `+2.611373e-05` | `0.999999` |
| `0.20` | `+2.446391e-05` | `+2.446391e-05` | `1.000000` |
| `0.50` | `+2.023856e-05` | `+2.023856e-05` | `1.000000` |

- **Direct Solver A vs Solver B Cross-Check ($L_w T = 40$, $a_c=b_c=0$, $v_w=0$, Benchmark C):**

| $\Delta m/T$ | $\gamma/T$ | `A_jLz3` | `B_local_jLz3_z0` | `B_full_jLz3_z0` | `A / B_full` | Regime |
|---:|---:|---:|---:|---:|---:|---|
| `0.08` | `0.04` | `+1.371e-05` | `+3.233e-06` | `+3.083e-06` | `4.45×` | Overlapping poles ($\Delta m \sim \gamma$) |
| `0.08` | `0.08` | `+1.346e-05` | `+1.052e-06` | `+1.032e-06` | `13.04×` | Overlapping poles ($\Delta m = \gamma$) |
| `0.08` | `0.20` | `+1.265e-05` | `+1.852e-07` | `+1.845e-07` | `68.59×` | Deep overlap (KPS $\propto \Delta m/\Gamma^2$) |
| `0.50` | `0.02` | `+1.493e-05` | `+1.459e-05` | `+1.465e-05` | `1.019` | Separated poles |
| `2.00` | `0.02` | `+1.294e-05` | `+1.293e-05` | `+1.294e-05` | `1.0005` | Hierarchical |
| `2.00` | `0.08` | `+1.292e-05` | `+1.271e-05` | `+1.272e-05` | `1.016` | Hierarchical |
| `5.00` | `0.02` | `+7.491e-06` | `+7.456e-06` | `+7.456e-06` | `1.0047` | Hierarchical |

---

## 5. Mass-Splitting Scans, Unequal Widths, HTL, and Wall-Thickness Scaling

### 5.1 Scan C — Exact-Eigenvalue Resonant Flavor Rotation ([scan_C_resonant_rotation.csv](file://data/scan_C_resonant_rotation.csv))
Representative points ($L_w T = 20$, $a_c=0.05$, $b_c=0.35$, $v_w=0.1$, `cp_symmetric_b=True`):

| $\Delta m/T$ | `A_eq_jLz3` ($\gamma=0.08$) | `A_eq_S3_L3` | `A_kps_S3_L3` | `A_uneq_S3_L` | `B_sm_full_jLz3_peak` ($\gamma=0.01$) | `B_fn_full_jLz3_peak` ($\gamma=0.08$) | `B_fn_full_S3_peak` | `B_fn_diag_jLz_peak` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0e-4` | `2.134e-5` | `1.045e-6` | `1.278e-6` | `+2.450e-8` | `1.452e-6` | `4.166e-7` | `5.176e-8` | `1.362e-11` |
| `1.0e-2` | `2.141e-5` | `1.048e-6` | `1.283e-6` | `+2.390e-8` | `1.823e-6` | `4.036e-7` | `5.237e-8` | `1.333e-9` |
| `4.64e-2` | `2.167e-5` | `1.061e-6` | `1.302e-6` | `+1.963e-8` | `9.084e-6` | `7.684e-7` | `6.245e-8` | `6.324e-9` |
| `0.215` | `2.259e-5` | `1.106e-6` | `1.370e-6` | `-9.915e-9` | `2.055e-5` | `8.219e-6` | `4.091e-7` | `3.197e-8` |
| `0.464` | `2.324e-5` | `1.138e-6` | `1.427e-6` | `+1.197e-8` | **`2.132e-5`** | `1.750e-5` | `8.861e-7` | `7.499e-8` |
| `1.00` | `2.285e-5` | `1.119e-6` | `1.435e-6` | `+8.498e-9` | `2.026e-5` | **`2.267e-5`** | `1.160e-6` | `1.752e-7` |
| `2.15` | `1.899e-5` | `9.294e-7` | `1.232e-6` | `-1.513e-9` | `1.598e-5` | `1.982e-5` | `1.016e-6` | `3.616e-7` |
| `4.64` | `1.184e-5` | `5.794e-7` | `7.875e-7` | `-6.443e-9` | `8.498e-6` | `1.213e-5` | `6.246e-7` | `5.733e-7` |
| `10.0` | `6.070e-6` | `2.971e-7` | `4.061e-7` | `-4.692e-9` | `2.494e-6`\* | `5.908e-6` | `3.072e-7` | `7.373e-7` |

\*At $\Delta m=10T, \gamma=0.01T$, the reduction of `B_sm_full_jLz3_peak` (`2.494e-6`, `z=0`: `9.093e-7`) relative to `A_nw_jLz3 = 5.912e-6` is **not** numerical under-resolution (independent verifier `@sol-002346` confirmed refining to $N_z=1201$ shifts `pk` by only `0.03%`, to `2.4951e-6`, and $L=15 L_w$, $k_{\max}=15$, $(14,20)$ grids agree within `0.8%`). It is **exact physical destructive interference** between the $\mathcal{O}(1)$ off-diagonal/gradient current (`include_order2=False`: `z=0` `+5.304e-6`, `pk` `5.935e-6`, matching `A_nw` to **0.38%**; `vw=0`: `z=0` `+5.567e-6`, `pk` `6.185e-6`) and the transported $\mathcal{O}(v_w/\gamma)$ semiclassical-force diagonal current (`order_mode="diagonal"`: `z=0` `-4.395e-6`; sum `+5.304e-6 - 4.395e-6 = +0.9094e-6` vs `full z=0 = +0.90934e-6`). At $\Delta m=1.0T$, note `B_fn_full_jLz3_peak = 2.267e-5` is the downstream-shifted spatial peak (`z=0`: `1.921e-5`, 16% below `A_eq_jLz3(z=0) = 2.285e-5`; peak within **0.8%**, and `B_fn_full_S3_peak = 1.160e-6` within **3.7%** of `A_eq_S3_L3 = 1.119e-6`).

### 5.2 Scan A — Physical Yukawa/Chargino Splitting ([scan_A_physical_splitting.csv](file://data/scan_A_physical_splitting.csv))
Representative points ($L_w T = 20$, $a_c=0.05$, $b_c=0.35$, $\gamma=0.08$, $v_w=0.1$, matched `cp_symmetric_b=True`):

| $\Delta/T$ | `A_full_nL` | `SC2607_nL` | `A_full_S3_L` | `SC2607_S3_L` | `A / SC2607` | `A_kps_S3_L` | `SC2607_const_S3_L` | `B_full_jLz3_peak` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0e-4` | `-1.719e-14` | `-1.699e-14` | `+1.659e-14` | `+1.738e-14` | `0.954` | `+1.844e-14` | `+2.301e-14` | `3.556e-14` |
| `1.0e-2` | `-1.710e-10` | `-1.690e-10` | `+1.655e-10` | `+1.734e-10` | `0.955` | `+1.841e-10` | `+2.296e-10` | `6.360e-10` |
| `0.215` | `-7.104e-08` | `-7.025e-08` | `+7.281e-08` | `+7.588e-08` | `0.959` | `+8.202e-08` | `+1.014e-07` | `3.573e-06` |
| `1.00` | `-1.036e-06` | `-1.026e-06` | `+1.219e-06` | `+1.257e-06` | `0.970` | `+1.421e-06` | `+1.719e-06` | `2.853e-05` |
| `4.64` | `-8.440e-06` | `-8.362e-06` | `+1.159e-05` | `+1.188e-05` | `0.976` | `+1.369e-05` | `+1.630e-05` | `2.955e-05` |
| `10.0` | `-2.177e-05` | `-2.152e-05` | `+2.765e-05` | `+2.793e-05` | **`0.990`** | `+3.249e-05` | `+3.821e-05` | `1.775e-05` |

### 5.3 Scan B — KPSS Avoided Crossing ([scan_B_avoided_crossing.csv](file://data/scan_B_avoided_crossing.csv))
At fixed off-diagonal couplings ($y_1=0.3, y_2=0.6, M_1=1.5, \gamma=0.10, a_c=0.05, b_c=0.35$), `A_full_S3_L` smoothly traverses the avoided crossing at $\delta M = 0$ ($\Delta m_{\rm phys}=0.396T$):

| $\delta M/T$ | $\Delta m_{\rm phys}/T$ | `A_full_S3_L` | `A_full_S3_L3` | `A_kps_S3_L` | `SC2607_S3_L` | `A_full / SC2607` |
|---:|---:|---:|---:|---:|---:|---:|
| `-0.8` | `0.892` | `1.425e-6` | `-4.620e-7` | `1.575e-6` | `1.533e-6` | `0.930` |
| `0.0` | `0.396` | `1.244e-6` | `-2.638e-8` | `1.479e-6` | `1.301e-6` | `0.957` |
| `+0.2` | `0.444` | `1.179e-6` | `+4.910e-8` | `1.404e-6` | `1.218e-6` | `0.968` |
| `+2.0` | `2.039` | `6.629e-7` | `+3.118e-7` | `8.363e-7` | `6.669e-7` | `0.994` |
| `+4.0` | `4.020` | `4.084e-7` | `+2.959e-7` | `5.231e-7` | `4.074e-7` | `1.003` |
| `+10.0` | `10.008` | `1.853e-7` | `+1.728e-7` | `2.384e-7` | `1.842e-7` | `1.006` |

### 5.4 Unequal Widths, 1-Loop HTL Comparison, and Wall-Thickness Scaling
- **Unequal widths & 1-loop HTL** ([overlap_and_htl_comparison.csv](file://data/overlap_and_htl_comparison.csv), Benchmark C, $\Delta m=0.08T, \gamma_1=0.08T, L_w T=20$; HTL uses $m_{TL}=[0.55,0.65], m_{TR}=[0.45,0.55]$, `htl_eps=0.05`, grid `(12,16,24)`):
  - Constant $(a_c=0.05, b_c=0.35)$: `const_S3_L3_CPodd` varies smoothly `1.084e-6 -> 1.080e-6 -> 1.072e-6 -> 1.055e-6 -> 1.019e-6` across $\gamma_2/\gamma_1 \in \{0.25, 0.5, 1.0, 2.0, 4.0\}$; `const_S3_L_CPodd` crosses zero cleanly (`-1.28e-8, -8.49e-9, 1.2e-14, +1.83e-8, +5.90e-8`); `const_nL_CPeven` stays `<= 2.6e-19`.
  - 1-loop HTL (`r >= 1.0`): `htl_S3_L3_CPodd` = `+9.10e-7` (`r=1.0`), `+9.11e-7` (`r=2.0`), `+9.02e-7` (`r=4.0`) — **15% smaller** than constant $(a,b)$, while `htl_nL3_CPodd = -1.44e-6` (`r=1.0`) is **59% larger** in magnitude than `-9.09e-7`. For `r=0.5`, `S3_L3` is converged to ~5% (`+9.41e-7` at `(12,16,24)` vs `+9.90e-7` at `(15,20,28)`). **Caveat for `r=0.25`:** because $\gamma_2 = 0.02T < \text{htl\_eps}\cdot m_T \approx 0.03T$, the regulated $|k^0|=k$ logarithmic cusp is *under-resolved* (`S3_L3 = +3.32e-7` at `(12,16,24)` vs `+1.13e-6` at `(15,20,28)`); we report that value strictly as a flagged quadrature limitation.
- **Wall-thickness scaling** ([wall_thickness_scaling.csv](file://data/wall_thickness_scaling.csv), $L_w T \in \{5,10,20,40\}$, $\gamma=0.10T$, $a_c=0.05, b_c=0.35$):
  - **Solver A** exhibits exact scaling to all 16 digits across $L_w T \in \{5,10,20,40\}$:
    - `near_deg (1e-3)`: $L_w j_{L,3}^z = 4.232868\times 10^{-4}$, $L_w^2 S_{L,3}^3 = 4.144313\times 10^{-4}$;
    - `resonant (0.08)`: $L_w j_{L,3}^z = 4.343978\times 10^{-4}$, $L_w^2 S_{L,3}^3 = 4.253099\times 10^{-4}$;
    - `hierarchical (5.0)`: $L_w j_{L,3}^z = 2.244425\times 10^{-4}$, $L_w^2 S_{L,3}^3 = 2.197470\times 10^{-4}$.
  - **Solver B** in the `hierarchical (5.0)` regime converges smoothly onto Solver A: $L_w j_{L,3}^{z,\rm peak} = 1.99\times 10^{-4} \to 2.19\times 10^{-4} \to 2.31\times 10^{-4} \to 2.36\times 10^{-4}$ (**5.1%** from Solver A at $L_w T = 40$) and $L_w^2 S_{L,3}^{\rm peak} = 2.02\times 10^{-4} \to 2.25\times 10^{-4} \to 2.38\times 10^{-4} \to 2.45\times 10^{-4}$ (**11%**). In `near_deg (1e-3)`, Solver B's KPS truncation drops as $j_{L,3}^z \propto L_w^{-2}$ and $S_{L,3} \propto L_w^{-3}$ (`B_Lw_jLz3_peak`: `1.94e-5 -> 3.58e-6`, **118×** below Solver A at $L_w T = 40$).

---

## 6. Convergence Tables ([convergence_tables.json](file://data/convergence_tables.json))

### Solver A (Benchmark C, $\Delta m=0.08T, \gamma=0.08T, a_c=0.05, b_c=0.35, L_w T=20$)
| Config | $(n_{k_\perp}, n_{k_z}, n_{k^0})$ | $(k_{\max}, k^0_{\max})/T$ | `nL3` | `S3_L3` | Rel. err `nL3` | Rel. err `S3_L3` |
|---|---|---|---:|---:|---:|---:|
| `coarse` | `(6, 10, 12)` | `(7, 12)` | `-9.18781e-7` | `1.07601e-6` | `1.04%` | `0.33%` |
| **`prod` (relied-on)** | `(10, 14, 16)` | `(9, 16)` | `-9.09442e-7` | `1.07175e-6` | **`0.015%`** | **`0.071%`** |
| `fine` | `(13, 18, 20)` | `(11, 20)` | `-9.09343e-7` | `1.07234e-6` | `0.0042%` | `0.016%` |
| `extra_fine` (ref) | `(16, 22, 24)` | `(13, 24)` | `-9.09305e-7` | `1.07251e-6` | `0` | `0` |
| `kmax_only_11` | `(10, 14, 16)` | `(11, 16)` | `-9.10077e-7` | `1.07246e-6` | `0.085%` | `0.0044%` |
| `kmax_only_14` | `(10, 14, 16)` | `(14, 16)` | `-9.09488e-7` | `1.07259e-6` | `0.020%` | `0.0075%` |
| `k0max_only_24` | `(10, 14, 16)` | `(9, 24)` | `-9.09442e-7` | `1.07173e-6` | `0.015%` | `0.072%` |

Analytic `dJ1` vs central finite difference $(J_1(z+h)-J_1(z-h))/(2h)$ ($h = 10^{-3} L_w$): `dt_nL` rel. err **`1.44e-6`**, `dz_jLz` rel. err **`1.37e-6`**.

### Solver B (Benchmark C, $\Delta m=0.08T, \gamma=0.01T, a_c=0.05, b_c=0.35, L_w T=20$)
| Config | $N_z$ | $L/L_w$ | $(n_{k_\perp}, n_{k_z})$ | $k_{\max}/T$ | `jLz3_peak` | `jLz3_z0` | `S3_peak` | Err `jLz3_pk` | Err `jLz3_z0` | Err `S3_pk` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `coarse` | `121` | `4.0` | `(6, 8)` | `7.0` | `1.41169e-5` | `1.15093e-5` | `5.24257e-7` | `0.32%` | `0.82%` | `1.14%` |
| **`prod` (relied-on)** | `181` | `6.0` | `(7, 10)` | `8.5` | `1.41419e-5` | `1.14695e-5` | `5.21151e-7` | **`0.50%`** | **`0.47%`** | **`0.54%`** |
| `fine` | `321` | `8.0` | `(10, 14)` | `11.0` | `1.40871e-5` | `1.14257e-5` | `5.18110e-7` | `0.11%` | `0.089%` | `0.043%` |
| `extra_fine` (ref) | `481` | `10.0` | `(12, 18)` | `13.0` | `1.40718e-5` | `1.14155e-5` | `5.18332e-7` | `0` | `0` | `0` |
| `Nz_481_only` | `481` | `6.0` | `(8, 12)` | `8.5` | `1.40417e-5` | `1.13884e-5` | `5.17929e-7` | `0.21%` | `0.24%` | `0.078%` |
| `L_10_only` | `241` | `10.0` | `(8, 12)` | `8.5` | `1.40464e-5` | `1.13824e-5` | `5.15890e-7` | `0.18%` | `0.29%` | `0.47%` |
| `kmax_12_only` | `241` | `6.0` | `(8, 12)` | `12.0` | `1.40428e-5` | `1.14118e-5` | `5.18610e-7` | `0.21%` | `0.033%` | `0.054%` |

### HTL Light-Cone Convergence ($\gamma_1=0.08T, \gamma_2=0.04T, \text{htl\_eps}=0.05$)
| Config | $(n_{k_\perp}, n_{k_z}, n_{k^0})$ | `nL_CPodd` | `nL3_CPodd` | `S3_L_CPodd` | `S3_L3_CPodd` |
|---|---|---:|---:|---:|---:|
| `coarse` | `(8, 12, 18)` | `-3.39e-10` | `-1.431e-6` | `+1.27e-9` | `+9.670e-7` |
| `prod` | `(12, 16, 24)` | `-5.36e-8` | `-1.436e-6` | `+2.64e-8` | `+9.408e-7` |
| `fine` | `(15, 20, 28)` | `-5.30e-8` | `-1.634e-6` | `-3.59e-8` | `+9.898e-7` |

*(For `r=0.25` with $\gamma_2=0.02T < \text{htl\_eps}\cdot m_T=0.03T$, `S3_L3` shifts from `+3.32e-7` to `+1.13e-6` between `(12,16,24)` and `(15,20,28)` — flagged explicitly as under-resolved.)*

---

## 7. Honest Assessment: Assumptions, `weakest_step`, and `still_open`

- **Assumptions & Scope:** Planar steady wall ($v_w = 0.1$ benchmark, zero chemical potentials in the bath equilibrium except in the $\mu\neq 0$ SymPy continuity check), fixed self-energy parameters $(a_I, b_I, \Gamma_I)$ or 1-loop HTL dispersive shifts with constant damping widths, and a **leading-order KMS-consistent bath collision matrix** rather than full momentum-dependent SM/MSSM $2\to 2$ gauge/Yukawa collision integrals.
- **Weakest Step:** The separation between Solver A (local wall-gradient expansion through $\mathcal{O}(\partial^2)$ valid for $L_w^{-1}\ll\gamma_i$, retaining the full off-shell overlapping-pole $U(2)$ current) and Solver B (nonlocal KPS on-shell matrix BVP valid for $\gamma_i \lesssim L_w^{-1}$ and $\Delta m \gtrsim \gamma_i$, missing the exact finite-width overlapping-pole $U(2)$ current when $\Delta m \ll \gamma_1+\gamma_2$). In the triple-coincident corner $\Delta m \sim \gamma_i \sim L_w^{-1}$, a unified nonlocal *and* off-shell CTP solver is not yet constructed. Secondary numerical limitation: the regulated HTL $|k^0|=k$ logarithmic cusp exhibits slow algebraic convergence at $\gamma_2/\gamma_1 = 0.25$ ($\gamma_2 < \text{htl\_eps}\cdot m_T$).
- **Still Open:**
  1. Replacing the KMS-consistent bath relaxation matrix with full momentum-dependent $2\to 2$ SM/MSSM gauge/Yukawa collision integrals (including off-diagonal flavor decoherence kernels computed from first principles and momentum-transfer isotropization),
  2. Building a single nonlocal off-shell matrix CTP solver bridging $L_w^{-1} \sim \gamma_i \sim \Delta m$ simultaneously (no local-gradient expansion *and* no on-shell $\Gamma\to 0$ constraint collapse),
  3. Incorporating full HTL Landau-damping imaginary parts for $|k^0| < k$ (removing the `htl_eps` regulator) and feeding the resulting CP-odd source into a coupled SM/MSSM diffusion + electroweak sphaleron network to compute $Y_B / Y_B^{\rm obs}$.

---

## 8. Files and Exact Reproduction Command

- Scripts: [derive_and_verify.py](file://derive_and_verify.py), [ctp_resummed_solver.py](file://ctp_resummed_solver.py), [kinetic_bvp_solver.py](file://kinetic_bvp_solver.py), [run_scans.py](file://run_scans.py)
- Data: [symbolic_checks.json](file://symbolic_checks.json), [exact_limits_and_continuity.json](file://data/exact_limits_and_continuity.json), [scan_C_resonant_rotation.csv](file://data/scan_C_resonant_rotation.csv), [scan_A_physical_splitting.csv](file://data/scan_A_physical_splitting.csv), [scan_B_avoided_crossing.csv](file://data/scan_B_avoided_crossing.csv), [wall_thickness_scaling.csv](file://data/wall_thickness_scaling.csv), [overlap_and_htl_comparison.csv](file://data/overlap_and_htl_comparison.csv), [convergence_tables.json](file://data/convergence_tables.json), [u2_and_ab_crosscheck.json](file://data/u2_and_ab_crosscheck.json)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003392/derive_and_verify.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-003392/run_scans.py --stages 1,2,3,4,5,6,7
```
*(Total runtime ~16 min on 1 core, or ~10 min splitting `--stages 2,4,7` and `--stages 1,3,5,6` across 2 single-core processes; all CSV/JSON files verified finite with 0 `NaN`/`Inf`.)*

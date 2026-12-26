# Microscopic Origin, No-Go Bounds, FFLO Competition, and Discriminating Bulk Observables for the In-Plane Q Phase of $\mathrm{CeCoIn}_5$

**Problem ID:** `PC-002065`
**Date:** 2026-12-26

---

## Executive Summary and Exact Scoped Claims

We address all three parts of `PC-002065` within a unified microscopic 2D single-band tight-binding Bogoliubov–de Gennes (BdG) and coupled-channel Random Phase Approximation (RPA) framework calibrated across three representative Fermi-surface geometries—nodal-nested (`ModelA_nodal`, Kato–Batista–Vekhter type), hot-spot-gapped $\mathrm{CeCoIn}_5$ $\alpha$-sheet (`ModelB_hotspot`, spin gap $\omega_{\text{edge}} = 0.557\,t$), and curved off-nodal (`ModelC_curved`, $2k_N > Q_1$)—with basal-plane magnetic field $\mathbf{H} \parallel \hat{\bar d} = [1\bar{1}0]$ and ordering wavevector $\mathbf{Q}_1 = (0.44, 0.44)\,2\pi \parallel \hat d = [110]$ (exact rational supercell approximants $L=9$ [$q=4/9$], $L=25$ [$q=11/25=0.4400$], and $L=8$ [$q=3/8$]):

1. **Theorem 1 (Exact Static $3\times 3$ Block Decomposition & Microscopic Origin of Non-Unitary Coupling):** Without spin-orbit coupling (SOC), the static ($\omega=0$) bare susceptibility matrix at $\mathbf{Q}_1$ decouples **identically** into a closed $3\times 3$ block spanning $\{S^z_{\mathbf{Q}_1},\; P^{\text{Im}, d_z}_{\mathbf{Q}_1},\; P^{\text{Re}, d_d}_{\mathbf{Q}_1}\}$ with the unique odd $p$-wave orbital form factor $f_-(\mathbf{p}) = \sin(k_x+Q_x/2)-\sin(k_y+Q_y/2)$ ($\pi$-triplet / $d_1$-symmetry); $S^{\bar d}$, $d_{\bar d}$, $f_+ = \sin p_x+\sin p_y$, and singlet $s/d$-PDW decouple identically at $\omega=0$. We derive microscopically: (i) the time-reversal-odd $\Gamma_1$ coupling $\chi_{S^z,\text{Im}\,d_z} \propto \Delta_0 \neq 0$ at $h=0$ (antinodal-driven; non-divergent as $T\to 0$ due to destructive nodal coherence $|u|^2-|v|^2=\varepsilon/E$), (ii) the field-linear $\Gamma_4$ couplings $\chi_{S^z,\text{Re}\,d_d} \propto h\Delta_0$ and $\chi_{\text{Im}\,d_z,\text{Re}\,d_d} \propto h$ (constructive nodal coherence $|u|^2+|v|^2=1$, giving a microscopic derivation of the phenomenological $i\lambda H_{\bar d}\Psi_d^*\Psi_z$ term in Tam et al., `arXiv:2611.30395` Eq. (1)), and (iii) an exact $\pi/2$ real-space phase shift between $S^z(\mathbf{r})\propto\cos(\mathbf{Q}_1\cdot\mathbf{r})$ and $\Delta^t(\mathbf{r})\propto\sin(\mathbf{Q}_1\cdot\mathbf{r})$ forced by the odd parity of $f_-(\mathbf{p})$.
2. **Theorem 2 (Two-Part No-Go / Dominance Bound Against an Independently Condensing Triplet PDW):** Within static weak-coupling BdG/RPA with field- and gap-independent bare interactions $(J, V_t)$, an independently condensing triplet PDW ($J=0$) **cannot** drive a Q-phase confined to $H_Q < H < H_{c2}$:
   - *(a) Uniform-triplet preemption:* For any smooth triplet attraction $V_t(\mathbf{q})$, the non-unitary $2\times 2$ triplet pairing eigenvalue $\lambda_{\text{PP}}(\mathbf{q}, h)$ peaks sharply at $\mathbf{q}=\mathbf{0}$ (un-Pauli-limited equal-spin uniform $p$-wave SC: $\lambda_{\text{PP}}^{\text{NM}}(\mathbf{0}) = 1.0091$ vs $0.5034$ at $q=0.44$ in Model A [$2.00\times$]; $0.8506$ vs $0.2434$ in Model B [$3.49\times$]), whereas $\chi_{SS}^{\text{SC}}(\mathbf{q},h)$ peaks at the incommensurate nesting vector $\mathbf{Q}^*\approx (0.44\text{--}0.465, 0.44\text{--}0.465)\,2\pi$.
   - *(b) Normal-state persistence above $H_{c2}$:* Even for an artificially $\mathbf{Q}_1$-peaked interaction $V_t(\mathbf{Q}_1)$, $\lambda_{\text{PP}}(\text{SC}) < \lambda_{\text{PP}}(\text{NM})$ throughout the entire superconducting phase $0 \le h \le h_{c2}^u$ in Model A (`0.4564 < 0.5733` at self-consistent $h_{c2}^u = 0.3972$, $-20.4\%$) and Model C (`0.3450 < 0.3879` at $h=0.35$, $-11.1\%$), and across all $h \le 0.3116$ at fixed $\Delta_0 = 0.40$ in Model B (with only a tiny $+0.72\%$ sliver `0.2496` vs `0.2478` at the self-consistent upper-critical-field edge $h_{c2}^u = 0.3116, \Delta_d = 0.3678$, which cannot produce onset at $H_Q/H_{c2} \approx 0.82$, i.e., $h \approx 0.255$ where `0.2348 < 0.2434`). Conversely, $\chi_{SS}^{\text{SC}} > \chi_{SS}^{\text{NM}}$ at high fields in **all three models**. Enforcing normal-state stability ($J < J_{\text{NM}}, V_t < V_{t,\text{NM}}$) yields strict quantitative bounds on the minimum magnetic coupling $J_{\min}(h)$ and maximum PDW eigenvector weight $w_{\text{PDW}}^{\max}(h)$ (`w_PDW^max = 0.396`, `J_min = 1.341` at $h=0.25$ in Model A; `0.604`, `1.244` in Model C). Self-consistent 4-order-parameter nonlinear BdG solutions ($L=9$ calibrated to $h_Q \approx 0.32 \approx 0.81\,h_{c2}^u$, strictly below the nonlinear first-order normal-state boundary $J_{\text{NM}}^{1\text{st}}(h=0.40) = 1.7774 < J_{\text{NM}}^{\text{lin}} = 1.9633$, converged to $\le 3\times 10^{-15}$ and verified against exact $L=25$ [$q=0.4400$] to $0.36\%$) map Regimes I ($V_t=0$, pure SDW with induced triplet pair amplitude $F_t = 0.0112 \to 0.0579$ and $\Delta^t \equiv 0$), II ($V_t = 0.5\,V_{t,\text{NM}}$, $|\Delta^t|/M = 0.241\text{--}0.258$), and III ($V_t = 0.9\,V_{t,\text{NM}}$, $|\Delta^t|/M = 0.730\text{--}0.767$, with $\Delta_{\text{Re}\,d_d} > |\Delta_{\text{Im}\,d_z}|$ near $h_{c2}$).
3. **Direct Test for Singlet $d$-Wave FFLO Modulation:** Both Model A ($V_d=2.0092, T_{c0}=0.3261, h_{c2}^u=0.3972$) and Model B ($V_d=2.9663, T_{c0}=0.2693, h_{c2}^u=0.3116$) exhibit a first-order Pauli-limited transition at low $T$ and a genuine nonlinear Larkin–Ovchinnikov (LO) FFLO ground state in exact $2L\times 2L$ supercells starting at $h_{\text{FFLO}}^{\text{low}} \approx 0.348$ ($L=20\to 12$, $\mathbf{q}\parallel[100]$) in Model A and $h_{\text{FFLO}}^{\text{low}} \approx 0.276$ ($L=48\to 32$, **nodal-aligned $\mathbf{q}\parallel[110]$**) in Model B. Crucially, $|\mathbf{q}^*_{\text{FFLO}}(h)|$ grows linearly with $h$ ($0\to 0.070\cdot 2\pi$ in Model A; $0\to 0.030\cdot 2\pi$ in Model B), whereas $\mathbf{Q}^*_{\text{SDW}}(h)$ remains pinned at $(0.440,0.440)\,2\pi$ (Model A) or $(0.465,0.465)\,2\pi$ (Model B)—consistent with the FFLO $B_K$ anomaly seen for $B\parallel c$ where SDW is absent (Kittaka et al., `arXiv:2306.12207`), while excluding singlet FFLO as the driver of the field-pinned $\mathbf{Q}_1$ Bragg wavevector.
4. **Theorem 3 (Finite-$\mathbf{Q}_1$ Kinematic Mismatch Theorem for Thermal Conductivity, Overturning Kim et al. PRX 2016 Appendix B):** Exact $4L\times 4L$ BdG Kubo calculations (converged to $0.0039\%$ at $N_{\text{eff}} = 540 \to 720$, verified against Wiedemann–Franz to $3.64\times 10^{-4}$ and $L=1/9/25$ supercell invariance to $2.49\times 10^{-14}$) prove that the $\mathbf{Q}=0$ approximation of Kim et al. (`arXiv:1606.05015` Appendix B, which gives $\Delta\kappa_\perp = -92.8\%, \kappa_\parallel/\kappa_\perp = 13.3$) fails qualitatively at the physical wavevector $\mathbf{Q}_1 = (0.44, 0.44)\,2\pi$. A pure finite-$\mathbf{Q}_1$ $\Gamma_1$ `Im_dz` triplet PDW of amplitude $0.15 = 0.375\,\Delta_0$ produces essentially **zero** suppression of $\kappa_\perp$ across all three models (`+0.11%` Model A, `+0.42%` Model B, `-0.16%` Model C), because $-\mathbf{k}_{N2}\pm\mathbf{Q}_1$ misses the Fermi surface and $f_-(\mathbf{p})=0$ on the $\pm\mathbf{k}_{N1}$ nodal line. In nodal-nested Models A and B, even maximally cooperative SDW+PDW (`Regime III`) yields $\kappa_\parallel/\kappa_\perp = 0.26\text{--}0.76 < 1$ (opposite sign to experiment!). We identify two exact microscopic mechanisms that **do** reproduce $\kappa_\parallel/\kappa_\perp > 1$ with both components suppressed: (i) curved-FS off-nodal SDW nesting (`Model C`, where **pure SDW alone** at $M=0.10\text{--}0.16$ yields $\Delta\kappa_\parallel = -4.7\%$ to $-10.8\%$, $\Delta\kappa_\perp = -23.7\%$ to $-40.8\%$, $\kappa_\parallel/\kappa_\perp = 1.25\text{--}1.51$, further assisted by field-induced `Re_dd`, NOT `Im_dz`), and (ii) long-wavelength nodal-locked singlet LO-FFLO ($\mathbf{q}_{\text{FFLO}}\perp\mathbf{Q}_1$, $L=32\text{--}48$ in Model B, matching the exact energetic LO wavelength of Section 3, yielding $\kappa_\parallel/\kappa_\perp = 1.08\text{--}1.46$).
5. **Dynamical $7\times 7$ RPA Spin Resonance ($H < H_Q$) & Theorem 4 (Exact $\mathcal{S}_{\text{Q}}$ Polarization Selection Rule for the Nov 2026 Central Mode):**
   - Below $H_Q$ (Model B, verified to $1.56\times 10^{-15}$ vs $4\times 4$ `eigh`, converged to $0.035\%$ across $N_k=96\dots 320$), pure Heisenberg SDW produces symmetric $I_-/I_+ \approx 0.99$ and a huge unobserved low-field $\chi_{\bar d\bar d}$ mode; pure strong-Ising SDW ($J_d=J_{\bar d}=0$) suppresses $\chi_{\bar d\bar d}$ but loses the upward branch ($I_-/I_+ > 40$); primary triplet PDW ($V_t = 4.505 > V_{t,\text{NM}}$) is $33\times$ weaker in neutron weight (`wt = 0.191` vs `6.275`), symmetric ($I_-/I_+ = 1.00$), and violates normal-state stability. By contrast, **partial-Ising SDW ($J_{\bar d} < J_d < J_z$) + subdominant triplet PDW ($V_t < V_{t,\text{NM}}$)** simultaneously reproduces linear two-branch splitting, the experimental intensity asymmetry $I_-/I_+ \approx 1.6\text{--}2.3$, and complete absence of a low-field $\chi_{\bar d\bar d}$ mode, while buffering Ising-anisotropy sensitivity by $\sim 5\times$ ($J_d/J_z = 0.96\text{--}0.97$ vs $0.985$ at $V_t=0$).
   - Inside the Q-phase ($H > H_Q$), we prove **Theorem 4**: the composite unitary operator $\mathcal{S}_{\text{Q}} = T_{\pi/\mathbf{Q}_1}\,e^{i\pi\hat{N}/2}\,M_{\bar d}$ is an **exact symmetry** of the ordered Q-phase Hamiltonian to all orders in interactions and arbitrary $M_{\bar d}$-preserving SOC, enforcing
     $$\chi_{S^z_{\mathbf{Q}_1}, A_g}(\omega) \equiv 0, \qquad \chi_{S^d_{\mathbf{Q}_1}, A_g}(\omega) \equiv 0, \qquad \chi_{S^{\bar d}_{\mathbf{Q}_1}, B_{1g}}(\omega) \equiv 0.$$
     Verified numerically with strong SOC ($\lambda_{\text{SOC}} = 0.20\,t$) on $L=8$ (`1.07e-17`, $\max|\Delta\operatorname{Im}\chi_{zz}| = 0.000$) and $L=9$ (umklapp $\sim 10^{-10}$), this yields a sharp experimental test of Tam et al. (`arXiv:2611.30395`): their $A_g$ central mode **must** be strictly longitudinally polarized ($\delta\mathbf{S} \parallel \mathbf{H} = [1\bar{1}0]$, active exclusively in $\chi_{\bar d\bar d}(\mathbf{Q}_1,\omega)$). Furthermore, with SOC present, even a **purely SDW-driven Q-phase ($V_t=0$)** already induces nonzero $\chi_{S^{\bar d}, A_g}$ (`0.00152` on $L=8$; `0.00545` on $L=9$) via SOC-mixed induced $\Psi^e_{\bar d}$ pair amplitude, enhanced up to `0.00625–0.00658` when explicit $\Psi^e_{\bar d}$ order condenses.

**Scope & Caveats:** All quantitative bounds hold within 2D single-band tight-binding mean-field BdG/RPA models with static, bare interactions $(V_d, J_\alpha, V_t)$ and Zeeman-only field coupling (omitting 3D $k_z$ dispersion, multi-sheet $\alpha/\beta/\gamma$ bands of $\mathrm{CeCoIn}_5$, Abrikosov vortex-lattice orbital effects, and beyond-RPA dynamical spin-fluctuation-mediated $V_t(\omega, \Delta_d)$). These open extensions are analyzed explicitly in Section 7.

---

## 1. Microscopic Model and Theorem 1: Exact Static $3\times 3$ Block Decomposition

### 1.1 Hamiltonian and Three Representative Fermi-Surface Models

We consider clean tetragonal ($P4/mmm$) 2D electrons on a square lattice with nearest-neighbor hopping $t=1$, next-nearest $t'$, third-nearest $t''$, chemical potential $\mu$, in-plane Zeeman field $\mathbf{H} \parallel \hat{\bar d} = [1\bar{1}0]$ (Zeeman energy $h = \frac{1}{2}g\mu_B H$), and homogeneous $d_{x^2-y^2}$ ($B_{1g}$) singlet pairing $\Delta_d(\mathbf{k}) = \Delta_0 \eta_d(\mathbf{k})$ with $\eta_d(\mathbf{k}) = \cos k_x - \cos k_y$. Working in the rotated orthogonal spin triad
$$(\hat e_1, \hat e_2, \hat e_3) = (\hat d, \hat z, \hat{\bar d}) = \left(\tfrac{\hat x+\hat y}{\sqrt{2}},\; \hat z,\; \tfrac{\hat x-\hat y}{\sqrt{2}}\right), \qquad \sigma_d = \tfrac{\sigma_x+\sigma_y}{\sqrt{2}}, \quad \sigma_{\bar d} = \tfrac{\sigma_x-\sigma_y}{\sqrt{2}},$$
the bare 4-component Nambu spinor $\Psi_{\mathbf{k}} = (c_{\mathbf{k}\uparrow}, c_{\mathbf{k}\downarrow}, c^\dagger_{-\mathbf{k}\uparrow}, c^\dagger_{-\mathbf{k}\downarrow})^T$ obeys $H_0 = \frac{1}{2}\sum_{\mathbf{k}} \Psi^\dagger_{\mathbf{k}} \mathcal{H}_{\mathbf{k}} \Psi_{\mathbf{k}}$ with
$$\mathcal{H}_{\mathbf{k}} = \begin{pmatrix} \varepsilon_{\mathbf{k}} \sigma_0 - h\sigma_{\bar d} & \Delta_d(\mathbf{k})(i\sigma_y) \\ \Delta_d(\mathbf{k})(i\sigma_y)^\dagger & -\varepsilon_{\mathbf{k}} \sigma_0 + h\sigma_{\bar d}^T \end{pmatrix},$$
$$\varepsilon_{\mathbf{k}} = s_t \cdot 2(\cos k_x + \cos k_y) - 4t'\cos k_x\cos k_y - 2t''(\cos 2k_x + \cos 2k_y) - \mu.$$

To test sensitivity to band geometry and nodal vs. antinodal nesting, all core calculations are performed across three models:

| Model | $(s_t, t', t'', \mu)$ | Physical Regime | Spin Gap at $\mathbf{Q}_1$ ($\Delta_0=0.4, h=0$) |
| :--- | :--- | :--- | :--- |
| `ModelA_nodal` | $(+1, 0, 0, +0.749)$ | Nodal-nested (Kato–Batista–Vekhter [2]): $2\mathbf{k}_{N1} = \mathbf{Q}_1 = (0.88\pi, 0.88\pi)$ | Gapless nodal nesting ($\omega_{\text{edge}}=0$) |
| `ModelB_hotspot` | $(-1, +0.35, -0.10, -0.800)$ | $\mathrm{CeCoIn}_5$ $\alpha$-sheet hot-spot gapped ($k_N = 0.468\pi$) | Clean spin-exciton gap $\omega_{\text{edge}} = 0.557\,t$ |
| `ModelC_curved` | $(+1, +0.40, 0, +0.250)$ | Curved FS with $2k_N > Q_1$ ($k_N = 0.479\pi$, off-nodal nesting) | Gapped at $\mathbf{Q}_1$ ($\omega_{\text{edge}} = 0.424\,t$) |

### 1.2 Operator Normalization and Exact Bare Susceptibility Tensor

At modulation wavevector $\mathbf{Q}_1 = (0.88\pi, 0.88\pi) \parallel \hat d$, we introduce the seven $M_{\bar d}$-symmetry-classified spin and triplet-PDW bilinear operators $O_a(\mathbf{Q}_1) = \frac{1}{2}\sum_{\mathbf{k}} \Psi^\dagger_{\mathbf{k}+\mathbf{Q}_1} M_a(\mathbf{k},\mathbf{Q}_1) \Psi_{\mathbf{k}}$:
- **Spin density waves** ($S^\alpha$, $\alpha \in \{z, d, \bar d\}$): $M_{S^\alpha} = \operatorname{diag}(\sigma_\alpha, -\sigma_\alpha^T)$.
- **Triplet PDWs** with odd $M_{\bar d}$-odd orbital form factor $f_-(\mathbf{p}) = \sin p_x - \sin p_y$ ($\mathbf{p} = \mathbf{k} + \mathbf{Q}_1/2$) and spin $\mathbf{d}$-vectors $\hat z$ or $\hat d$:
  $$M_{P^\dagger_\alpha} = \begin{pmatrix} 0 & f_-(\mathbf{p})(\sigma_\alpha i\sigma_y) \\ 0 & 0 \end{pmatrix}, \quad M_{\text{Re}\,d_\alpha} = \frac{M_{P^\dagger_\alpha} + M_{P_\alpha}}{\sqrt{2}}, \quad M_{\text{Im}\,d_\alpha} = \frac{i(M_{P^\dagger_\alpha} - M_{P_\alpha})}{\sqrt{2}},$$
  together with the $M_{\bar d}$-even orbital form factor $f_+(\mathbf{p}) = \sin p_x + \sin p_y$ for $\Psi^e_{\bar d}$ ($W_{\bar d} = \sigma_{\bar d} i\sigma_y$), and singlet $d$-wave FFLO ($W_0 = i\sigma_y$, $f_d(\mathbf{p}) = \cos p_x - \cos p_y$).

The retarded bare susceptibility matrix is
$$\chi^R_{ab}(\mathbf{Q}_1, \omega) = \frac{1}{2 N_k^2} \sum_{\mathbf{k},\alpha,\beta} \frac{f(E_{\mathbf{k}+\mathbf{Q}_1,\beta}) - f(E_{\mathbf{k},\alpha})}{\omega + i\eta + E_{\mathbf{k},\alpha} - E_{\mathbf{k}+\mathbf{Q}_1,\beta}} \langle \mathbf{k}+\mathbf{Q}_1,\beta | M_a | \mathbf{k},\alpha \rangle \langle \mathbf{k}+\mathbf{Q}_1,\beta | M_b | \mathbf{k},\alpha \rangle^*.$$
In the $\sigma_{\bar d}$-quantized basis $(c_{\mathbf{k},+}, c^\dagger_{-\mathbf{k},-}, c_{\mathbf{k},-}, c^\dagger_{-\mathbf{k},+})^T$, $\mathcal{H}_{\mathbf{k}}$ splits into two exact $2\times 2$ blocks with eigenvalues $\pm E_{\mathbf{k}} - h$ (Block 1) and $\pm E_{\mathbf{k}} + h$ (Block 2), where $E_{\mathbf{k}} = \sqrt{\varepsilon_{\mathbf{k}}^2 + \Delta_d(\mathbf{k})^2}$, $u_{\mathbf{k}}^2 = \frac{1}{2}(1+\varepsilon_{\mathbf{k}}/E_{\mathbf{k}})$, $v_{\mathbf{k}}^2 = \frac{1}{2}(1-\varepsilon_{\mathbf{k}}/E_{\mathbf{k}})$, $\operatorname{sgn}(u_{\mathbf{k}}v_{\mathbf{k}}) = \operatorname{sgn}(\Delta_d(\mathbf{k}))$.

### 1.3 Proof of Theorem 1 and Limiting/Convergence Checks

**Theorem 1.** *For $\mathcal{H}_{\mathbf{k}}$ with $\mathbf{H}\parallel\hat{\bar d}$, $\mathbf{Q}_1\parallel\hat d$, and $\lambda_{\text{SOC}}=0$:*
1. *In the $\sigma_{\bar d}$ eigenbasis, $\{S^z, S^d, \text{Re}\,d_z, \text{Im}\,d_z, \text{Re}\,d_d, \text{Im}\,d_d\}$ connect exclusively Block $1 \leftrightarrow$ Block $2$ (spin-flip / equal-spin pairing), whereas $\{S^{\bar d}, \text{singlet } d\text{-FFLO}, \Psi^e_{\bar d}\}$ act purely within Block $1\leftrightarrow 1$ and Block $2\leftrightarrow 2$ and decouple identically at all $\omega$.*
2. *At $\omega=0$, particle-hole and mirror-$M_{\bar d}$ symmetries block-diagonalize the $6\times 6$ spin-flip sector into two strictly decoupled $3\times 3$ blocks: **Block A** $= \{S^z_{\mathbf{Q}_1},\; P^{\text{Im}, d_z}_{\mathbf{Q}_1},\; P^{\text{Re}, d_d}_{\mathbf{Q}_1}\}$ and **Block B** $= \{S^d_{\mathbf{Q}_1},\; P^{\text{Re}, d_z}_{\mathbf{Q}_1},\; P^{\text{Im}, d_d}_{\mathbf{Q}_1}\}$, with identical eigenvalues at $h=0$.*
3. *Within Block A, the exact Bogoliubov coherence factors between $\mathbf{k}$ and $\mathbf{k}'=\mathbf{k}+\mathbf{Q}_1$ satisfy ($c_{\pm} = u_2 u_1 \pm v_2 v_1$, $s_{\pm} = u_2 v_1 \pm v_2 u_1$):*
   - *$\chi_{S^z, \text{Im}\,d_z}(0)$ is purely imaginary ($\propto -i\Delta_0$), nonzero already at $h=0$, and driven by the **antinodal** coherence product $c_+ s_- \propto (u_2^2 v_1^2 - v_2^2 u_1^2) \sim \varepsilon_2\Delta_1 - \varepsilon_1\Delta_2$, which vanishes linearly at the $d$-wave nodes ($|u|^2-|v|^2 = \varepsilon/E$); hence $\chi_{S^z,\text{Im}\,d_z}(0)$ exhibits **no** $T\to 0$ logarithmic divergence even under exact nodal nesting.*
   - *$\chi_{S^z, \text{Re}\,d_d}(0) \propto i h \Delta_0$ and $\chi_{\text{Im}\,d_z, \text{Re}\,d_d}(0) \propto h$ vanish identically at $h=0$ and carry **constructive** nodal coherence ($c_+ s_+ \sim \Delta_1 + \Delta_2$ and $s_- s_+ \sim \varepsilon_1-\varepsilon_2$, with $c_-^2 + s_+^2 = 1$). The off-diagonal bilinear $\chi_{\text{Im}\,d_z, \text{Re}\,d_d}(0) \propto h$ provides the exact microscopic derivation of the non-unitary field-linear matrix element $i\lambda H_{\bar d}(\Psi_d^{e*}\Psi_z^e - \Psi_z^{e*}\Psi_d^e)$ postulated phenomenologically in Eq. (1) of Tam et al. (`arXiv:2611.30395`).*
4. *Because $\chi_{S^z, \text{Im}\,d_z}(\pm\mathbf{Q}_1)$ and $\chi_{S^z, \text{Re}\,d_d}(\pm\mathbf{Q}_1)$ are purely imaginary (odd under $\mathbf{Q}_1 \to -\mathbf{Q}_1$ due to $f_-(-\mathbf{p}) = -f_-(\mathbf{p})$), a real cosine SDW $S^z(\mathbf{r}) \propto \cos(\mathbf{Q}_1\cdot\mathbf{r})$ couples exclusively to a **sine-modulated** triplet PDW $\Delta^t(\mathbf{r}) \propto \sin(\mathbf{Q}_1\cdot\mathbf{r})$ ($\pi/2$ spatial phase shift), while the cos–cos bilinear vanishes identically.*

**Verification & Convergence (`script1_susceptibility_and_nogo.py`):**
- *Analytical Bogoliubov vs. brute-force $4\times 4$ `eigh` (`ModelB_hotspot`, $N_k=64, h=0.20, T=0.015$):* $\max|\chi^{\text{fast}}_{3\times 3} - \chi^{\text{eigh}}_{3\times 3}| = 5.55\times 10^{-17}$, $|\Delta\chi_{S^{\bar d}}| = 0.00$, $|\Delta\chi_{\text{FFLO}}| = 5.55\times 10^{-17}$.
- *2D Free-Electron Pauli Limit ($\Delta_0=0, h=0, \mathbf{Q}=0, T=0.005, N_k=1024$):* Exact complete elliptic integral $2 N(\mu=0.749) = \frac{1}{\pi^2}K(\sqrt{1-(\mu/4)^2}) = 0.312070$ vs. numerical $\chi_{SS}(0,0) = 0.311972$ (relative error $3.15\times 10^{-4}$).
- *Zero-field symmetry check ($h=0$, Model A):* $|\chi_{S^z,\text{Re}\,d_d}| = 0.000\times 10^0$, $|\chi_{\text{Im}\,d_z,\text{Re}\,d_d}| = 0.000\times 10^0$.
- *Supercell Hessian consistency (`script2` Check 0b):* Finite-difference linear response of the $4L\times 4L$ supercell ($L=9, N_{\text{eff}}=108$) matches $|\chi^{\text{script1}}(\mathbf{Q}_{4/9})|$ ($N_k=256$) to $5.83\times 10^{-3}$ (pure finite-mesh spacing) with exact matching signs.
- *$T\to 0$ scaling in `ModelA_nodal` ($h=0.25, N_k=1024$):* As $T$ decreases $32\times$ from $0.0800 \to 0.0025$, $\chi_{SS}$ grows monotonically ($0.538641 \to 0.601571$, $+11.7\%$) and $|\chi_{S,\text{Re}}|$ grows ($0.071054 \to 0.086303$, $+21.5\%$), whereas $\chi_{\text{Im}\,d_z}$ **saturates downward** ($0.170822 \to 0.168389$, $-1.4\%$), confirming Theorem 1(3).

**Table 1.1: $N_k$ Convergence of Static Block A Susceptibilities ($T=0.015, \Delta_0=0.40, h=0.25, \mathbf{Q}_1=(0.88\pi,0.88\pi)$, including $N_k=1536$ beyond $1024$).**

| Model | $N_k$ | $\chi_{SS}$ | $\chi_{\text{Im}\,d_z}$ | $\chi_{\text{Re}\,d_d}$ | $|\chi_{S,\text{Im}}|$ | $|\chi_{S,\text{Re}}|$ | $|\chi_{\text{Im},\text{Re}}|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ModelA_nodal` | 128 | 0.582071 | 0.168426 | 0.352380 | 0.163244 | 0.082795 | 0.054729 |
| | 256 | 0.581764 | 0.168418 | 0.352373 | 0.163237 | 0.082789 | 0.054727 |
| | 512 | 0.581785 | 0.168418 | 0.352373 | 0.163237 | 0.082789 | 0.054727 |
| | 1024 | 0.581785 | 0.168418 | 0.352373 | 0.163237 | 0.082789 | 0.054727 |
| | **1536** | **0.581785** | **0.168418** | **0.352373** | **0.163237** | **0.082789** | **0.054727** |
| `ModelB_hotspot` | 128 | 0.388727 | 0.179049 | 0.221079 | 0.089617 | 0.029558 | 0.027612 |
| | 512 | 0.388635 | 0.179055 | 0.221090 | 0.089621 | 0.029567 | 0.027613 |
| | 1024 | 0.388635 | 0.179055 | 0.221090 | 0.089621 | 0.029567 | 0.027613 |
| | **1536** | **0.388635** | **0.179055** | **0.221090** | **0.089621** | **0.029567** | **0.027613** |
| `ModelC_curved` | 128 | 0.601730 | 0.162182 | 0.305797 | 0.109262 | 0.067851 | 0.041424 |
| | 512 | 0.601446 | 0.162118 | 0.305732 | 0.109415 | 0.067721 | 0.041480 |
| | 1024 | 0.601446 | 0.162118 | 0.305732 | 0.109415 | 0.067721 | 0.041480 |
| | **1536** | **0.601446** | **0.162118** | **0.305732** | **0.109415** | **0.067721** | **0.041480** |

All entries are converged to 6 significant digits by $N_k = 512$ and unchanged at $N_k = 1024$ and $1536$.

---

## 2. Theorem 2: Primary Order No-Go Bounds and Self-Consistent Q-Phase Regimes

### 2.1 Coupled Linearized Instability and Two-Part No-Go Theorem

Consider a static coupled-channel interaction $H_{\text{int}} = -\frac{1}{2N}\bigl[J (O_{S^z}^{\cos})^2 + V_t (O_{\text{Im}\,d_z}^{\sin})^2 + V_t (O_{\text{Re}\,d_d}^{\sin})^2\bigr]$. The continuous Q-phase transition occurs when the largest eigenvalue of $V^{1/2}\chi_0^{\text{SC}}(\mathbf{Q}_1, h)V^{1/2}$ reaches unity, where $V = \operatorname{diag}(J, V_t, V_t)$, equivalently $\det(V^{-1} - \chi_0^{\text{SC}}) = 0$.

Experimentally, $\mathrm{CeCoIn}_5$ has **no** magnetic or superconducting order in the normal state immediately above $H_{c2}$ (nor at $H=0$ for any triplet channel). In linearized static RPA, absence of any continuous normal-state instability at $\mathbf{Q}_1$ enforces two strict upper bounds:
$$J < J_{\text{NM}}^{\text{lin}}(h) \equiv \frac{1}{\chi_{SS}^{\text{NM}}(\mathbf{Q}_1, h)}, \qquad V_t < V_{t,\text{NM}}(h) \equiv \frac{1}{\lambda_{\text{PP}}^{\text{NM}}(\mathbf{Q}_1, h)},$$
where $\lambda_{\text{PP}} \equiv \lambda_{\max}\!\left(\chi_{\text{PP}}\right)$ is the largest eigenvalue of the $2\times 2$ non-unitary triplet PDW submatrix $\chi_{\text{PP}} = \chi_{[1:3,1:3]}$ (and nonlinearly, a first-order normal-state SDW transition can further tighten the magnetic ceiling to $J < J_{\text{NM}}^{1\text{st}} < J_{\text{NM}}^{\text{lin}}$, as verified explicitly in Section 2.2 where $J_{\text{NM}}^{1\text{st}}(h=0.40) = 1.77738 < J_{\text{NM}}^{\text{lin}} = 1.96325$ in `ModelA_nodal`). By Schur complement, whenever $\lambda_{\text{PP}}^{\text{SC}} < \lambda_{\text{PP}}^{\text{NM}}$, the matrix $V_{t,\text{NM}}^{-1} I_2 - \chi_{\text{PP}}^{\text{SC}}$ is strictly positive definite, proving that **no purely PDW-driven ($J=0$) instability can occur inside the superconducting phase without first condensing in the normal state above $H_{c2}$**. Moreover, the minimum magnetic coupling $J_{\min}$ required for onset at $V_t \to V_{t,\text{NM}}^-$ and the corresponding upper bound on the energy-normalized PDW eigenvector weight $w_{\text{PDW}}^{\max} = |v_1|^2 + |v_2|^2$ (with $v$ the top eigenvector of $V_{\text{edge}}^{1/2}\chi_0^{\text{SC}}V_{\text{edge}}^{1/2}$) are exact:
$$J_{\min}^{-1}(h) = \chi_{SS}^{\text{SC}} + \mathbf{v}_{SP}^\dagger \!\left(V_{t,\text{NM}}^{-1} I_2 - \chi_{\text{PP}}^{\text{SC}}\right)^{-1}\!\mathbf{v}_{SP}.$$

**Theorem 2 (Two-Part No-Go Bound on Independent Triplet PDW in Static BdG/RPA):**
1. **Part (a) — Uniform-Triplet Preemption ($q$-scan, `script1`):** Because equal-spin triplet pairing ($\mathbf{d} \perp \mathbf{H}$) is **not Pauli limited**, its bare Cooper logarithm peaks at zero center-of-mass momentum $\mathbf{q}=\mathbf{0}$. Across $q \in [0, 0.5]$ along $[110]$ at $h=0.25, T=0.015$ ($N_k=512$):
   - `ModelA_nodal`: $\lambda_{\text{PP}}^{\text{NM}}(0) = 1.0091$ vs. $\lambda_{\text{PP}}^{\text{NM}}(0.44) = 0.5034$ ($2.00\times$ larger; in SC: $0.7189$ vs. $0.3674$), whereas $\chi_{SS}^{\text{SC}}(q)$ peaks sharply at $q = 0.440$ ($0.5818$ vs. $0.0538$ at $q=0$, $10.8\times$ enhancement).
   - `ModelB_hotspot`: $\lambda_{\text{PP}}^{\text{NM}}(0) = 0.8506$ vs. $\lambda_{\text{PP}}^{\text{NM}}(0.44) = 0.2434$ ($3.49\times$ larger; in SC: $0.6684$ vs. $0.2348$), whereas $\chi_{SS}^{\text{SC}}(q)$ peaks at $q = 0.460$ ($0.4134$ vs. $0.0508$ at $q=0$, $8.1\times$ enhancement).
   Any smooth triplet attraction $V_t(\mathbf{q})$ therefore condenses uniform $p$-wave SC at $H=0$ and above $H_{c2}$ long before a finite-$\mathbf{Q}_1$ triplet PDW.
2. **Part (b) — Normal-State Persistence Above $H_{c2}$ (even for $\mathbf{Q}_1$-peaked $V_t$, Table 2.1):** Even if $V_t(\mathbf{q})$ is artificially restricted to $\mathbf{Q}_1$, the $d$-wave gap suppresses the non-unitary triplet PDW eigenvalue relative to the normal state ($\lambda_{\text{PP}}^{\text{SC}} < \lambda_{\text{PP}}^{\text{NM}}$) throughout the entire superconducting phase of `ModelA_nodal` (at self-consistent $h_{c2}^u=0.3972, \Delta_d=0.3704$: $\lambda_{\text{PP}}^{\text{SC}} = 0.45638 < \lambda_{\text{PP}}^{\text{NM}} = 0.57332$, $-20.4\%$) and `ModelC_curved` (all $h \le 0.35$: $0.3450 < 0.3879$, $-11.1\%$), and across all $h \le 0.3116$ at fixed $\Delta_0=0.40$ in `ModelB_hotspot`. In `ModelB_hotspot` at the exact self-consistent upper critical field ($h_{c2}^u=0.3116, \Delta_d=0.3678$), $\lambda_{\text{PP}}^{\text{SC}} = 0.24964$ barely exceeds $\lambda_{\text{PP}}^{\text{NM}} = 0.24785$ by $+0.72\%$; however, at the experimental onset ratio $H_Q/H_{c2} \approx 0.82$ ($h \approx 0.255$), `ModelB_hotspot` strictly obeys $\lambda_{\text{PP}}^{\text{SC}} = 0.2348 < \lambda_{\text{PP}}^{\text{NM}} = 0.2434$ ($-3.5\%$). In sharp contrast, $\chi_{SS}^{\text{SC}} > \chi_{SS}^{\text{NM}}$ at high field in **all three models** (`+14.9%` Model A, `+8.5%` Model B, `+0.27%` to `+3.8%` Model C for $h \in [0.25, 0.35]$).

**Table 2.1: SC vs. Normal-State Susceptibilities and Exact Normal-State Stability Bounds at $\mathbf{Q}_1$ ($N_k=512, T=0.015, \Delta_0=0.40$).**

| Model | $h$ | $\chi_{SS}^{\text{SC}}$ / $\chi_{SS}^{\text{NM}}$ | $\lambda_{\text{PP}}^{\text{SC}}$ / $\lambda_{\text{PP}}^{\text{NM}}$ | $J_{\text{pure}}^{\text{SC}}$ / $J_{\text{NM}}$ | $V_{t,\text{NM}}$ | $J_{\min}$ (at $V_{t,\text{NM}}$) | $w_{\text{PDW}}^{\max}$ | $|\Delta^t/M|^{\max}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ModelA_nodal` | 0.00 | 0.5230 / 0.5048 | 0.3257 / 0.4226 | 1.912 / 1.981 | 2.367 | 1.633 | 0.189 | 0.582 |
| | 0.20 | 0.5657 / 0.5058 | 0.3521 / 0.4843 | 1.768 / 1.977 | 2.065 | 1.430 | 0.337 | 0.857 |
| | 0.25 | 0.5818 / 0.5065 | 0.3674 / 0.5034 | 1.719 / 1.974 | 1.987 | 1.341 | 0.396 | 0.985 |
| | 0.35 | 0.6126 / 0.5082 | 0.4092 / 0.5481 | 1.632 / 1.968 | 1.824 | 1.156 | 0.510 | 1.281 |
| `ModelB_hotspot` | 0.00 | 0.3690 / 0.3575 | 0.2129 / 0.2265 | 2.710 / 2.797 | 4.416 | 1.938 | 0.553 | 1.678 |
| | 0.25 | 0.3886 / 0.3582 | 0.2348 / 0.2434 | 2.573 / 2.792 | 4.109 | 1.043 | 0.939 | 7.773 |
| | 0.30 | 0.3976 / 0.3585 | 0.2435 / 0.2470 | 2.515 / 2.790 | 4.049 | 0.477 | 0.982 | 21.70 |
| | 0.3116 | 0.3994 / 0.3585 | 0.2456 / 0.2478 | 2.504 / 2.789 | 4.035 | 0.319 | 0.989 | 34.40 |
| `ModelC_curved` | 0.00 | 0.5710 / 0.5982 | 0.2869 / 0.3311 | 1.751 / 1.672 | 3.021 | 1.585 | 0.149 | 0.579 |
| | 0.25 | 0.6014 / 0.5998 | 0.3169 / 0.3696 | 1.663 / 1.667 | 2.706 | 1.244 | 0.604 | 1.822 |
| | 0.35 | 0.6244 / 0.6014 | 0.3450 / 0.3879 | 1.602 / 1.663 | 2.578 | 0.965 | 0.774 | 3.025 |

**Physical conclusion:** Within static BdG/RPA, a strictly independent ($J=0$) triplet PDW cannot be the primary driver of the Q-phase. The magnetic interaction $J$ is indispensable—either as the sole primary driver ($V_t = 0$) or as an essential cooperative partner with a subcritical triplet attraction ($V_t < V_{t,\text{NM}}$).

### 2.2 Exact Self-Consistent Nonlinear Q-Phase Across Three Regimes (`script2`)

To quantify the distinction between an **induced** triplet pair amplitude ($F_t \neq 0, \Delta^t \equiv 0$ at $V_t=0$) and a **cooperatively enhanced** triplet PDW gap ($\Delta^t = V_t F_t \neq 0$ for $0 < V_t < V_{t,\text{NM}}$), we solve the exact coupled 4-order-parameter BdG self-consistency equations in $4L\times 4L$ supercells (`ModelA_nodal`, $V_d = 2.0092$, $T=0.015$, $L=9$ [$q=4/9$], $N_k = 8\times 36$, selecting the strictly lowest-$\Omega$ stationary solution across multiple seeds, all residuals $\le 2.7\times 10^{-15}$).

**Global nonlinear normal-state stability check (`script2` Check 3A):** In `ModelA_nodal` ($L=9, q=4/9, T=0.015$), the normal-state SDW transition ($V_d=0$) is **first-order** at $J_{\text{NM}}^{1\text{st}}(h=0.40) = 1.77738$, strictly below the linearized Stoner threshold $J_{\text{NM}}^{\text{lin}} = 1.96325$. We therefore calibrate all three regimes to linearized onset at $h_Q = 0.32$ ($h_Q/h_{c2}^u = 0.806$, closely matching $\mathrm{CeCoIn}_5$'s experimental $H_Q/H_{c2} \approx 0.82$), so that **every regime satisfies $J < J_{\text{NM}}^{1\text{st}} = 1.77738$ and $V_t < V_{t,\text{NM}} = 1.7442$**, and we verify global normal-state stability explicitly via both a 1D $M$-scan ($M \in [0.15, 0.90]$) and full large-seed 3-channel normal-state solves (`init=(0, 0.85, -0.15, 0.15)`) at $h=0$ and $h=0.40 > h_{c2}^u$ (asserting $\Delta\Omega_{\text{NM}}^{\text{hi}} > 0$, i.e., $M_{\text{NM}} \equiv 0$ is the unique global normal-state ground state across all fields):

- **Regime I (Pure SDW-driven, $J = 1.7506, V_t = 0$):** Globally normal-state-free ($\Delta\Omega_{\text{NM}}^{\text{hi}}(h=0) = +0.00461$, $\Delta\Omega_{\text{NM}}^{\text{hi}}(h=0.40) = +0.00269 > 0$). Inside the superconducting state, smooth SDW order grows monotonically ($M_{\text{SDW}} = 0.0579 \to 0.2893$ for $h = 0.28 \to 0.39$; $M=0$ at $h=0.24$). The triplet gap vanishes identically ($\Delta^t \equiv 0$), **yet** the coexistence of $\Delta_d$ and $M_{\text{SDW}}$ induces a substantial anomalous triplet pair **amplitude** $F_t = \sqrt{F_{\text{Im}\,d_z}^2 + F_{\text{Re}\,d_d}^2} = 0.0112 \to 0.0579$.
- **Regime II (SDW-dominated + weak triplet pairing, $J = 1.6075, V_t = 0.50\,V_{t,\text{NM}} = 0.8721$):** Globally normal-state-free ($\Delta\Omega_{\text{NM}}^{\text{hi}}(h=0) = +0.01638$, $\Delta\Omega_{\text{NM}}^{\text{hi}}(h=0.40) = +0.01427 > 0$). Both $\Delta_{\text{Im}\,d_z}$ and $\Delta_{\text{Re}\,d_d}$ condense cooperatively with opposite signs above $h=0.28$, maintaining $|\Delta^t|/M_{\text{SDW}} = 0.241\text{--}0.258$ across $h = 0.30 \to 0.39$.
- **Regime III (Maximally cooperative, $J = 1.4025, V_t = 0.90\,V_{t,\text{NM}} = 1.5698$):** Globally normal-state-free (even the metastable large-$M$ normal-state stationary point disappears: $M_{\text{meta}} = 0.000$). $|\Delta^t|/M_{\text{SDW}}$ reaches $0.730\text{--}0.767$, and the field-induced TR-even component $\Delta_{\text{Re}\,d_d}$ (`+0.08975` at $h=0.39$) **exceeds** the TR-odd component $|\Delta_{\text{Im}\,d_z}|$ (`0.07942`, ratio $1.13$) near $h_{c2}$—demonstrating strongly **non-unitary** triplet PDW character at high fields!

**Table 2.2: Exact Self-Consistent Nonlinear Q-Phase Solutions (`ModelA_nodal`, $L=9$, $N_k=8\times 36$, $T=0.015$, all globally $M_{\text{NM}}=0$ verified with residuals $\le 2.7\times 10^{-15}$).**

| Regime | $h$ | $\Delta_d$ | $M_{\text{SDW}}^{\text{rms}}$ | $\Delta_{\text{Im}\,d_z}^{\text{rms}}$ | $\Delta_{\text{Re}\,d_d}^{\text{rms}}$ | $F_t^{\text{tot}}$ | $|\Delta^t|/M_{\text{SDW}}$ | $\Delta\Omega_{\text{vs NM}}$ | $\Delta\Omega_{\text{NM}}^{\text{hi}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **I: Pure SDW** | 0.24 | 0.39479 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.000 | $-0.01208$ | $+0.0039$ |
| ($J=1.7506$, | 0.30 | 0.38888 | 0.09610 | 0.00000 | 0.00000 | 0.01890 | 0.000 | $-0.00774$ | $+0.0037$ |
| $V_t=0$) | 0.36 | 0.37464 | 0.19384 | 0.00000 | 0.00000 | 0.03969 | 0.000 | $-0.00315$ | $+0.0032$ |
| | 0.39 | 0.35939 | 0.28930 | 0.00000 | 0.00000 | 0.05790 | 0.000 | $-0.00101$ | $+0.0028$ |
| **II: Weak $V_t$** | 0.28 | 0.39223 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.000 | $-0.00925$ | $+0.0160$ |
| ($J=1.6075$, | 0.32 | 0.38517 | 0.08964 | $-0.01725$ | $+0.01340$ | 0.02505 | 0.244 | $-0.00617$ | $+0.0156$ |
| $V_t=0.8721$) | 0.36 | 0.37141 | 0.16280 | $-0.03170$ | $+0.02627$ | 0.04721 | 0.253 | $-0.00316$ | $+0.0150$ |
| | 0.39 | 0.35765 | 0.20712 | $-0.04051$ | $+0.03493$ | 0.06134 | 0.258 | $-0.00104$ | $+0.0145$ |
| **III: Max Coop** | 0.30 | 0.39000 | 0.00000 | 0.00000 | 0.00000 | 0.00000 | 0.000 | $-0.00773$ | $0.0000^*$ |
| ($J=1.4025$, | 0.34 | 0.37653 | 0.08929 | $-0.04347$ | $+0.04861$ | 0.04154 | 0.730 | $-0.00464$ | $0.0000^*$ |
| $V_t=1.5698$) | 0.36 | 0.36478 | 0.12426 | $-0.06124$ | $+0.06860$ | 0.05858 | 0.740 | $-0.00319$ | $0.0000^*$ |
| | 0.39 | 0.34578 | 0.15620 | $-0.07942$ | $+0.08975$ | 0.07634 | 0.767 | $-0.00119$ | $0.0000^*$ |

*Note: In Regime III, even the metastable large-$M$ normal-state root vanishes ($M_{\text{meta}}=0$, returning to the trivial $M=0$ global minimum with $\Delta\Omega_{\text{NM}}^{\text{hi}} = 0$ and 1D $M$-scan strictly $> 0$).*

**Table 2.3: Supercell $k$-Mesh & Commensurate-Approximant Convergence (Regime III, $h=0.36, T=0.015$, including $N_k=(16\times 72)$ and exact $q=11/25=0.4400$ at $L=25$).**

| $L$ ($q=p/L$) | $N_{k,\parallel}\times N_{k,\perp}$ ($N_{\text{eff}}$) | $\Delta_d$ | $M_{\text{SDW}}^{\text{rms}}$ | $\Delta_{\text{Im}\,d_z}^{\text{rms}}$ | $\Delta_{\text{Re}\,d_d}^{\text{rms}}$ | $\Omega$ | Max Residual |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 9 (0.4444) | $4\times 18$ (36) | 0.36418 | 0.10541 | $-0.05352$ | $+0.06142$ | $-2.524885$ | $5.6\times 10^{-17}$ |
| 9 (0.4444) | $6\times 27$ (54) | 0.36696 | 0.12445 | $-0.06068$ | $+0.06763$ | $-2.523752$ | $1.1\times 10^{-16}$ |
| 9 (0.4444) | $8\times 36$ (72) | 0.36478 | 0.12426 | $-0.06124$ | $+0.06860$ | $-2.523623$ | $6.9\times 10^{-17}$ |
| 9 (0.4444) | $12\times 54$ (108) | 0.36481 | 0.12508 | $-0.06135$ | $+0.06862$ | $-2.523751$ | $3.5\times 10^{-17}$ |
| **9 (0.4444)** | **$16\times 72$ (144)** | **0.36479** | **0.12314** | **$-0.06069$** | **$+0.06808$** | **$-2.523743$** | **$3.3\times 10^{-16}$** |
| 25 (0.4400) | $2\times 24$ (50) | 0.36575 | 0.11310 | $-0.05485$ | $+0.06406$ | $-2.523698$ | $4.4\times 10^{-16}$ |
| **25 (0.4400)** | **$4\times 48$ (100)** | **0.36280** | **0.12269** | **$-0.05898$** | **$+0.06854$** | **$-2.523872$** | **$5.6\times 10^{-17}$** |

$L=9$ ($16\times 72$) agrees with exact $L=25$ ($q=0.4400, 4\times 48$) to $0.36\%$ in $M_{\text{SDW}}$, $0.67\%$ in $\Delta_{\text{Re}\,d_d}$, and $5\times 10^{-5}$ in $\Omega$.

---

## 3. Direct Test for Singlet $d$-Wave FFLO Modulation

We directly test whether a clean Pauli-limited $d_{x^2-y^2}$ superconductor stabilizes a singlet FFLO modulation $\Delta_d(\mathbf{r}) = \sqrt{2}\,\Delta_{\text{LO}}\cos(\mathbf{q}_{\text{FFLO}}\cdot\mathbf{r})$ in `ModelA_nodal` ($V_d = 2.009214$, exact $T_{c0} = 0.326142$, $2\Delta_{\max}/T_{c0} = 4.906$) and `ModelB_hotspot` ($V_d = 2.966261$, exact $T_{c0} = 0.269349$, $2\Delta_{\max}/T_{c0} = 5.940$). As an exact normalization check, $1/(V_d \chi_{\text{FFLO}}(0,0,T_{c0})) = 1.00000000$ in both models, and the $L=1$ supercell LO-FFLO free energy matches the uniform grand potential to $4.44\times 10^{-16}$.

**Table 3.1: Uniform First-Order Pauli Field $h_{c2}^u(T)$ vs. Linearized Singlet FFLO Upper Critical Field $h_{c2}^{\text{FFLO}}(T)$ (`script2`).**

| Model | $T$ ($T/T_{c0}$) | $h_{c2}^u$ | $\Delta_{\text{jump}}(h_{c2}^u)$ | $h_{c2}^{\text{FFLO}}$ | Preferred $\hat{\mathbf{q}}_{\text{FFLO}}$ | FFLO Gain |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ModelA_nodal` | 0.015 (0.046) | 0.3972 | 0.3687 | 0.6001 | $[100]$ | $+51.1\%$ |
| | 0.050 (0.153) | 0.3930 | 0.3579 | 0.5269 | $[100]$ | $+34.1\%$ |
| | 0.120 (0.368) | 0.3785 | 0.2687 | 0.4112 | $[100]$ | $+8.6\%$ |
| | 0.200 (0.613) | 0.3506 | 0.0660 | 0.3513 | $[110]$ | $+0.2\%$ |
| `ModelB_hotspot` | 0.015 (0.056) | 0.3116 | 0.3655 | 0.6679 | $[110]$ | $+114.3\%$ |
| | 0.050 (0.186) | 0.3076 | 0.3486 | 0.5023 | $[110]$ | $+63.3\%$ |
| | 0.120 (0.446) | 0.2968 | 0.1893 | 0.3137 | $[110]$ | $+5.7\%$ |
| | 0.200 (0.743) | 0.2544 | 0.0628 | 0.2561 | $[110]$ | $+0.7\%$ |

**Exact Nonlinear LO-FFLO Free Energy (`script2` Part 2, $T=0.015$):** Minimizing the exact $2L\times 2L$ BdG grand potential $\Omega_{\text{LO}}(\Delta_{\text{LO}}; L, h)$ over $L \in \{12,16,20,24,32\}$ (`ModelA_nodal`, $\mathbf{q}\parallel [100]$) and $L \in \{16,24,32,40,48\}$ (`ModelB_hotspot`, $\mathbf{q}\parallel [110]$) proves that **nonlinear LO-FFLO beats uniform $d$-wave superconductivity below $h_{c2}^u$ and extends superconductivity well above $h_{c2}^u$**:
- `ModelA_nodal`: Uniform wins at $h=0.3372$ ($\Delta\Omega_u = -0.005033$ vs. $\Delta\Omega_{\text{LO}} = -0.004529$); LO-FFLO takes over between $0.337$ and $0.357$ ($h_{\text{FFLO}}^{\text{low}} \approx 0.348 \approx 0.88\,h_{c2}^u$): at $h=0.3572$, $\Delta\Omega_{\text{LO}} = -0.003835 < \Delta\Omega_u = -0.003406$ ($L=20, \Delta_{\text{LO}}=0.287$), progressing smoothly through $L=16$ ($h=0.3772\text{--}0.4172$) to $L=12$ ($h=0.4372\text{--}0.4772$, $\Delta\Omega_{\text{LO}}=-0.000538$).
- `ModelB_hotspot`: Uniform wins for $h \le 0.2716$ ($\Delta\Omega_u = -0.001590$ vs. $\Delta\Omega_{\text{LO}} = -0.001453$); **nodal-aligned ($\mathbf{q}\parallel[110]$) LO-FFLO** takes over near $h_{\text{FFLO}}^{\text{low}} \approx 0.276 \approx 0.89\,h_{c2}^u$: at $h=0.2916$, $\Delta\Omega_{\text{LO}} = -0.001252 < \Delta\Omega_u = -0.000809$ ($L=48, \Delta_{\text{LO}}=0.254$), tightening monotonically through $L=40$ ($h=0.3116\text{--}0.3516$) to $L=32$ ($h=0.3716\text{--}0.3916$, $\Delta\Omega_{\text{LO}}=-0.000291$).

**Sharp Wavevector Discriminator (`script1` Part 6):** Across $h = 0 \to 0.35$ ($N_k=256, T=0.015$), the optimal FFLO wavevector scales **linearly with field**, $q^*_{\text{FFLO}}(h) \approx \frac{2h}{v_F}$: $q^*_{\text{FFLO}}[100] = 0.000 \to 0.070$ in Model A and $q^*_{\text{FFLO}}[110] = 0.000 \to 0.030$ in Model B. In stark contrast, the SDW susceptibility peak remains **field-pinned** at $Q^*_{\text{SDW}}[110] = 0.440$ across $h=0\text{--}0.30$ in Model A ($0.435$ at $h=0.35$) and locked identically at $Q^*_{\text{SDW}}[110] = 0.465$ across all $h=0\text{--}0.35$ in Model B. This explains simultaneously why clean Pauli-limited $\mathrm{CeCoIn}_5$ exhibits a field-tunable FFLO anomaly for $B \parallel c$ where SDW is absent (`arXiv:2306.12207` [6]), while the field-pinned $\mathbf{Q}_1 = (0.44, 0.44, 0.5)$ wavevector for $H \parallel ab$ cannot arise from singlet FFLO alone (though a coexisting long-wavelength nodal LO-FFLO with $\mathbf{q}_{\text{FFLO}}\perp\mathbf{Q}_1$ remains energetically viable and has a decisive thermal-transport signature established in Section 4).

---

## 4. Theorem 3: Finite-$\mathbf{Q}_1$ Kinematic Mismatch in Thermal Conductivity

### 4.1 Exact $4L\times 4L$ BdG Kubo Formula and Limiting Checks

Rotating-field thermal conductivity measurements by Kim et al. (`arXiv:1606.05015` [4], *Phys. Rev. X* **6**, 041059) demonstrated sharp domain switching at $\theta = \pm 45^\circ$ inside the Q-phase with **both** orientations suppressed relative to the extrapolated uniform $d$-wave state, and $\kappa_\parallel(\mathbf{Q}_1 \parallel \mathbf{J}) > \kappa_\perp(\mathbf{Q}_1 \perp \mathbf{J})$ ($\Delta\kappa_\parallel \approx -8\%$, $\Delta\kappa_\perp \approx -19\%$, ratio $\kappa_\parallel/\kappa_\perp \approx 1.14$). In Appendix B of [4], this anisotropy was attributed to a secondary $p$-wave PDW of amplitude $a \approx 0.2$ using a **uniform ($\mathbf{Q}=0$) gap** $|\Delta_d| + i a |\Delta_p|$, which directly gaps the perpendicular nodes $\pm\mathbf{k}_{N2} \parallel [1\bar{1}0]$.

We evaluate the **exact finite-$\mathbf{Q}_1$** BdG Kubo thermal conductivity in $4L\times 4L$ supercells (`script3_thermal_conductivity.py`):
$$\frac{\kappa_{\alpha\alpha}}{T} = \frac{1}{2 L N_{k,\text{red}}} \sum_{\mathbf{k}\in\text{RBZ}} \int_{-\infty}^{\infty} dE \left(\frac{E}{T}\right)^2 \left(-\frac{\partial f}{\partial E}\right) \pi \sum_{n,m=1}^{4L} \left|\langle \mathbf{k},n | \hat V_\alpha(\mathbf{k}) | \mathbf{k},m \rangle\right|^2 A_n(\mathbf{k},E) A_m(\mathbf{k},E),$$
with $\hat V_\alpha = \partial\mathcal{H}/\partial k_\alpha$, Lorentzian spectral function $A_n(E) = \frac{\Gamma/\pi}{(E-E_n)^2+\Gamma^2}$ ($\Gamma = 0.05\,t = 0.0625\,\Delta_{\max}$), and 48-point Gauss–Legendre energy quadrature on $u = E/(2T) \in [-10, 10]$ (exact $\int u^2\operatorname{sech}^2 u\,du = \pi^2/6$ to $3.97\times 10^{-5}$).

**Limiting Checks & Convergence (`script3`):**
1. *Free-electron Wiedemann–Franz limit ($\Delta_0=0, h=0, \Gamma=0.05, T=0.001, N_{\text{eff}}=512$):* $\kappa_\parallel/T = \kappa_\perp/T = 24.929376$ vs. exact $T\to 0$ integral $\frac{2\pi^3}{3}\langle v_d^2 A(0)^2\rangle = 24.920300$ (**relative error $3.64\times 10^{-4}$**).
2. *Supercell invariance (uniform $d$-wave, $h=0.25$, matched $N_{\text{eff}}=225$):* $L=1$: `7.052868603419909`, $L=9$: diff $= 4.44\times 10^{-15}$, $L=25$: diff $= 2.49\times 10^{-14}$.
3. *Kim et al. $\mathbf{Q}=0$ approximation ($L=1, \Delta_{\text{Im}\,d_z} = 0.10, N_{\text{eff}}=360$):* $\Delta\kappa_\parallel = -4.47\%$, $\Delta\kappa_\perp = -92.83\%$, $\kappa_\parallel/\kappa_\perp = 13.33$ — faithfully reproducing Appendix B of [4] when $\mathbf{Q}$ is artificially set to zero.
4. *Half-filling $L=2$, $\mathbf{Q}=(\pi,\pi)$ $C_4$ symmetry limit ($\mu=0, N_{\text{eff}}=360$):* Pure SDW ($M=0.10$): $\kappa_\parallel/\kappa_\perp = 1.000000000000000$ ($\Delta\kappa = -75.57\%$); pure PDW ($\Delta_{\text{Im}\,d_z}=0.10$): $\kappa_\parallel/\kappa_\perp = 0.999999999999999$ ($\Delta\kappa = +1.17\%$).
5. *$k$-mesh convergence (`ModelA_nodal`, $M=0.12, \Delta_{\text{Im}\,d_z}=0.08, \Delta_{\text{Re}\,d_d}=0.05, \Gamma=0.05, T=0.02$, including $N_{\text{eff}}=720$ beyond $540$ and exact $L=25$ [$q=0.4400$]):*

| $L$ ($q$) | $N_{\text{eff},\parallel}\times N_{\text{eff},\perp}$ | $\kappa_\parallel/T$ | $\kappa_\perp/T$ | $\kappa_\parallel/\kappa_\perp$ | $N(0)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 9 (0.4444) | $180\times 180$ | 3.180188 | 6.733721 | 0.472278 | 0.113913 |
| 9 (0.4444) | $270\times 270$ | 3.195718 | 6.774770 | 0.471709 | 0.113666 |
| 9 (0.4444) | $360\times 360$ | 3.201148 | 6.844532 | 0.467694 | 0.113287 |
| 9 (0.4444) | $540\times 540$ | 3.201233 | 6.849650 | 0.467357 | 0.113203 |
| **9 (0.4444)** | **$720\times 720$** | **3.201250** | **6.849953** | **0.467339** | **0.113213** |
| **25 (0.4400)** | **$350\times 350$** | **2.488679** | **6.847751** | **0.363430** | **0.105210** |

The $L=9$ ratio converges to **5 significant digits** ($0.0039\%$ change from $540\to 720$), while exact $q=11/25=0.4400$ ($L=25$, hitting exact nodal nesting $2\mathbf{k}_{N1}=\mathbf{Q}_1$) suppresses $\kappa_\parallel$ even further ($\kappa_\parallel/\kappa_\perp = 0.3634$), strengthening Theorem 3.

### 4.2 Statement of Theorem 3 and Two Viable Mechanisms for $\kappa_\parallel/\kappa_\perp > 1$

**Theorem 3 (Finite-$\mathbf{Q}_1$ Kinematic Mismatch Theorem):** *In a $d_{x^2-y^2}$ superconductor at finite $\mathbf{Q}_1 = (0.44, 0.44)\,2\pi$, a triplet PDW with form factor $f_-(\mathbf{p}) = \sin p_x - \sin p_y$ cannot open a first-order gap at the perpendicular nodal quasiparticles $\pm\mathbf{k}_{N2} \parallel [1\bar{1}0]$ (which dominate $\kappa_\perp$), because the partner state $-\mathbf{k}_{N2}\pm\mathbf{Q}_1$ lies far off the Fermi surface ($\varepsilon_{-\mathbf{k}_{N2}\pm\mathbf{Q}_1} = O(t) \gg \Delta^t$). Meanwhile, along the parallel nodal line $\pm\mathbf{k}_{N1} \parallel [110]$, $f_-(\mathbf{k}_{N1}+\mathbf{Q}_1/2) \equiv 0$, and the TR-odd $\Gamma_1$ component $\Delta_{\text{Im}\,d_z}$ further suffers the destructive nodal coherence factor of Theorem 1. Consequently, at physical finite $\mathbf{Q}_1$, $\Delta_{\text{Im}\,d_z}$ produces virtually zero suppression of $\kappa_\perp$ (and $\kappa_\parallel$) across all three Fermi-surface models, overturning the $\mathbf{Q}=0$ gap estimate of Kim et al. [4] Appendix B.*

**Table 4.1: Converged Exact $4L\times 4L$ Thermal Conductivity Across Models A, B, C ($L=9$, $N_{\text{eff}}=360\times 360$, $\Delta_0=0.40, h=0.25, \Gamma=0.05, T=0.02$).**

| State ($M_{\text{SDW}}, \Delta_{\text{Im}\,d_z}, \Delta_{\text{Re}\,d_d}$) | `ModelA_nodal` ($\Delta\kappa_\parallel$, $\Delta\kappa_\perp$, ratio) | `ModelB_hotspot` ($\Delta\kappa_\parallel$, $\Delta\kappa_\perp$, ratio) | `ModelC_curved` ($\Delta\kappa_\parallel$, $\Delta\kappa_\perp$, ratio) |
| :--- | :---: | :---: | :---: |
| Pure SDW ($0.10, 0, 0$) | $-44.59\%, -3.66\%$, **0.575** | $-12.21\%, -3.64\%$, **0.911** | $-4.71\%, -23.68\%$, **1.249** |
| Pure SDW ($0.16, 0, 0$) | $-70.15\%, -7.45\%$, **0.323** | $-24.53\%, -8.21\%$, **0.822** | $-10.83\%, -40.84\%$, **1.507** |
| **Pure finite-$\mathbf{Q}_1$ `Im_dz` ($0, -0.15, 0$)** | **$+0.67\%, +0.11\%$, 1.006** | **$+0.54\%, +0.42\%$, 1.001** | **$+0.34\%, -0.16\%$, 1.005** |
| Pure finite-$\mathbf{Q}_1$ `Re_dd` ($0, 0, +0.15$) | $-4.91\%, -1.26\%$, 0.963 | $-3.85\%, -1.00\%$, 0.971 | $-0.88\%, -9.98\%$, **1.101** |
| Rep. Coop. Weak-$V_t$ ($0.201, -0.035, +0.022$) | $-82.87\%, -12.05\%$, **0.195** | $-34.21\%, -11.10\%$, **0.740** | $-15.61\%, -51.06\%$, **1.724** |
| Rep. Coop. Strong-$V_t$ ($0.173, -0.068, +0.057$) | $-77.31\%, -11.74\%$, **0.257** | $-29.79\%, -7.57\%$, **0.760** | $-12.32\%, -49.11\%$, **1.723** |
| Large PDW ($0.10, -0.15, +0.15$) | $-55.43\%, -10.57\%$, **0.498** | $-18.87\%, +0.08\%$, **0.811** | $-5.36\%, -40.64\%$, **1.594** |

This anisotropy sign is robust across scattering rate $\Gamma \in [0.03, 0.08]$ and temperature $T \in [0.015, 0.04]$ (`script3` sensitivity sweep for Regime III): `ModelA_nodal` remains strictly $\kappa_\parallel/\kappa_\perp \in [0.125, 0.501] < 1$, whereas `ModelC_curved` remains strictly $\kappa_\parallel/\kappa_\perp \in [1.509, 1.950] > 1$!

**Two Exact Microscopic Mechanisms Reproducing Kim et al. ($\kappa_\parallel/\kappa_\perp > 1$, both suppressed):**
1. **Mechanism 1 — Curved-FS Off-Nodal SDW Nesting (`ModelC_curved`, Table 4.1):** When $2k_N > Q_1$ ($k_N = 0.479\pi > 0.44\pi$), $\mathbf{Q}_1$ misses the parallel node $\pm\mathbf{k}_{N1}$ but connects hot spots straddling the **perpendicular** nodal flanks $\mathbf{k}_{N2}$ where $\mathbf{v}_F \parallel \hat{\bar d}$. Consequently, **pure SDW alone ($V_t=0, M=0.10$)** reproduces Kim et al. quantitatively ($\Delta\kappa_\parallel = -4.71\%, \Delta\kappa_\perp = -23.68\%, \kappa_\parallel/\kappa_\perp = 1.249$) without requiring any primary PDW, and the field-induced TR-even triplet component `Re_dd` (NOT TR-odd `Im_dz`!) reinforces the same sign ($\Delta\kappa_\perp = -9.98\%, \kappa_\parallel/\kappa_\perp = 1.101$).
2. **Mechanism 2 — Long-Wavelength Nodal-Locked Singlet LO-FFLO ($\mathbf{q}_{\text{FFLO}} \parallel [1\bar{1}0] \perp \mathbf{Q}_1$, Table 4.2):** When an LO-FFLO modulation locks along the perpendicular nodal axis (as energetically selected in `ModelB_hotspot` in Section 3, and qualitatively proposed in [4] Appendix C), Andreev–Bragg reflections off the periodic FFLO nodal planes suppress heat flow **normal** to the planes ($\mathbf{J} \parallel \mathbf{q}_{\text{FFLO}} \perp \mathbf{Q}_1$, i.e., $\kappa_\perp$) far more strongly than parallel to them ($\kappa_\parallel$):

**Table 4.2: Exact Converged Thermal Conductivity of Nodal-Locked Singlet LO-FFLO ($\mathbf{q}_{\text{FFLO}}\parallel[1\bar{1}0]\perp\mathbf{Q}_1$, $\Gamma=0.05, T=0.02$, $N_{\text{eff}}\ge 312$).**

| Model ($\Delta_{\text{LO}}, h$) | $L_{\text{FFLO}}$ ($q_{\text{FFLO}}$) | $\Delta\kappa_\parallel$ | $\Delta\kappa_\perp$ | $\kappa_\parallel/\kappa_\perp$ | $N(0)$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `ModelA_nodal` (0.30, 0.36) | 16 (0.0625) | $-15.44\%$ | $+7.75\%$ | 0.785 | 0.221 |
| | 24 (0.0417) | $-9.49\%$ | $-41.56\%$ | **1.549** | 0.186 |
| | 32 (0.0313) | $-6.34\%$ | $-61.56\%$ | **2.437** | 0.171 |
| | 48 (0.0208) | $-2.21\%$ | $-48.35\%$ | **1.893** | 0.205 |
| `ModelB_hotspot` (0.25, 0.30) | 24 (0.0417) | $-33.50\%$ | $-9.66\%$ | 0.736 | 0.174 |
| | **32 (0.0313)** | **$-44.64\%$** | **$-48.78\%$** | **1.081** | 0.124 |
| | **40 (0.0250)** | **$-43.00\%$** | **$-59.73\%$** | **1.416** | 0.109 |
| | **48 (0.0208)** | **$-39.34\%$** | **$-58.51\%$** | **1.462** | 0.115 |

Remarkably, in `ModelB_hotspot`, the exact energetic LO-FFLO wavelengths from Section 3 ($L=32\text{--}48$) sit right inside the $\kappa_\parallel/\kappa_\perp = 1.08\text{--}1.46$ window with both $\kappa_\parallel$ and $\kappa_\perp$ strongly suppressed!

---

## 5. Dynamical $7\times 7$ RPA Spin Resonance ($H < H_Q$) and Theorem 4: Exact Selection Rule for the Nov 2026 Central Mode

### 5.1 Low-Field Spin Resonance Splitting and Intensity Asymmetry (`script4` Part 1)

Below $H_Q$, inelastic neutron scattering on $\mathrm{CeCoIn}_5$ observes a zero-field resonance at $E_0 \approx 0.6$ meV splitting into two linearly dispersing branches with intensity asymmetry $I_-/I_+ \approx 2$ and **no** observable low-field central mode in $\chi_{\bar d\bar d}$ (`arXiv:2611.30395` [5]). We evaluate the exact $7\times 7$ dynamical RPA susceptibility $\chi^{\text{RPA}}(\mathbf{Q}_1,\omega) = [I_7 - \chi^R(\mathbf{Q}_1,\omega) V]^{-1}\chi^R(\mathbf{Q}_1,\omega)$ with $V = \operatorname{diag}(J_z, J_d, J_{\bar d}, V_t, V_t, V_t, V_t)$ in `ModelB_hotspot` ($\omega_{\text{edge}}=0.557\,t$, $\eta=0.008, T=0.01$), calibrated to $\omega_0(h=0) = 0.280\,t$ using the exact full-block Schur complement (including dynamical $\chi_{S^z, \text{Re}\,d_z}(\omega) \propto i\omega\Delta_0$).

**Verification & Convergence (`script4`):**
- *Check 0 (Fast $7\times 7$ analytical dynamical $\chi^R$ vs. brute-force $4\times 4$ `eigh`, $\omega=0.20, h=0.10$):* $\max|\chi^{\text{fast}} - \chi^{\text{eigh}}| = 1.556\times 10^{-15}$.
- *$N_k$ convergence ($h=0.05, J_d = 0.985 J_z, J_{\bar d}=0.80 J_z, V_t=0$, including $N_k=320$ beyond $256$):*

| $N_k$ | $\omega_-$ (weight $I_-$) | $\omega_+$ (weight $I_+$) | $I_-/I_+$ |
| :---: | :---: | :---: | :---: |
| 96 | 0.21554 (4.5095) | 0.41948 (1.9704) | 2.2887 |
| 128 | 0.21369 (4.5551) | 0.41829 (1.9747) | 2.3068 |
| 192 | 0.21438 (4.5060) | 0.42067 (1.9763) | 2.2800 |
| 256 | 0.21464 (4.5083) | 0.42013 (1.9725) | 2.2855 |
| **320** | **0.21477 (4.5061)** | **0.42017 (1.9723)** | **2.2847** |

Converged to $0.035\%$ from $N_k=256 \to 320$.

**Table 5.1: Five-Regime Dynamical RPA Spin Resonance Comparison (`ModelB_hotspot`, $N_k=192$, $V_{t,\text{NM}}(h=0.20) = 4.170$).**

| Regime ($J_z, J_d, J_{\bar d}, V_t$) | $\omega_0(0)$ (wt) | $h=0.06$: $\omega_-$ (wt), $\omega_+$ (wt) | $I_-/I_+$ ($h=0.03\text{--}0.09$) | Low-$h$ $\chi_{\bar d\bar d}$ Mode? | Matches INS + $H>H_{c2}$? |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **1. Heisenberg SDW** (2.657, 2.657, 2.657, 0) | 0.280 (6.275) | 0.166 (3.140), 0.391 (3.181) | 0.99 – 0.96 | **YES** ($\omega=0.278$, wt=6.30) | No (huge $\chi_{\bar d\bar d}$, $I_-/I_+\approx 1$) |
| **2. Strong-Ising SDW** (2.657, 0, 0, 0) | 0.280 (6.275) | 0.245 (6.441), cont. (0.140) | 49.2 – 40.4 | No (`[]`) | No (no upward branch, $\Delta\omega\propto -h^2$) |
| **3. Partial-Ising SDW** (2.657, $0.985 J_z$, $0.80 J_z$, 0) | 0.280 (6.275) | 0.197 (4.391), 0.436 (2.166) | **3.55 – 1.84** | Edge bump (0.552, wt=0.05) | **Yes** (narrow $J_d/J_z \approx 0.985$ window) |
| **4. Coop Ising SDW + Subdom. PDW** (2.180, $0.98 J_z$, $0.80 J_z$, 3.50) | 0.280 (3.265) | 0.184 (2.052), 0.423 (1.303) | **2.24 – 1.49** (2.23 at $0.96 J_z$) | **No** (`[]`!) | **Best fit** (broad $J_d/J_z \in [0.95, 0.98]$, $V_t < V_{t,\text{NM}}$) |
| **5. Primary Triplet PDW** (0.797, 0.797, 0.797, **4.505**) | 0.261 (**0.191**) | 0.142 (0.096), 0.380 (0.096) | 1.00 – 0.99 | No (`[]`) | **Ruled out** ($33\times$ weaker, $V_t > V_{t,\text{NM}}$!) |

**Fine Ising-anisotropy sweep at $h=0.06$ (`script4` Part 1B):** At $V_t=0$, reducing $J_d/J_z$ from $1.00 \to 0.99 \to 0.985 \to 0.98 \to 0.96 \to 0.94$ drives $I_-/I_+ = 0.987 \to 1.666 \to 2.027 \to 2.401 \to 4.518 \to 14.726$ (extreme fine-tuning to $1.5\%$ anisotropy). Turning on subdominant $V_t = 3.50 < V_{t,\text{NM}} = 4.170$ buffers this sensitivity by $\sim 5\times$: $I_-/I_+ = 0.993 \to 1.274 \to 1.422 \to 1.575 \to 2.232 \to 3.042$ with zero low-field $\chi_{\bar d\bar d}$ mode across the entire range.

### 5.2 Theorem 4: Exact $\mathcal{S}_{\text{Q}}$ Polarization Selection Rule for the Nov 2026 Central Mode

Tam et al. (`arXiv:2611.30395` [5]) discovered a third, nearly field-independent "central" INS mode inside the Q-phase ($H > H_Q = 9.8$ T, vanishing at $H_{c2} \approx 12$ T) and attributed it to a transition from a condensed triplet PDW to a homogeneous spin-singlet $A_g$ ($s$-wave) excitation. We prove a model-independent, all-orders symmetry selection rule that directly tests this assignment.

**Theorem 4 (Exact $\mathcal{S}_{\text{Q}}$ Polarization Selection Rule).** *Consider the ordered Q-phase Hamiltonian $H_{\text{Q}} = H_0 + H_Z(\mathbf{H}\parallel\hat{\bar d}) + H_{\text{SOC}} + H_{\Delta_d} + H_{S^z_{\mathbf{Q}_1}} + H_{\Psi^e_{d,\bar d,z}(\mathbf{Q}_1)} + H_{\text{int}}$ with arbitrary $M_{\bar d}$-preserving spin-orbit coupling (including bulk $P4/mmm$ multiband $\mathbf{L}\cdot\mathbf{S}$ and locally noncentrosymmetric $C_{4v}$ Rashba $H_{\text{SOC}}(\mathbf{k}) = \lambda_{\text{SOC}}(\sin k_y\sigma_x - \sin k_x\sigma_y)$) and arbitrary $M_{\bar d}$-preserving interactions. Define the composite unitary operator*
$$\mathcal{S}_{\text{Q}} \equiv T_{\pi/\mathbf{Q}_1}\, e^{i\pi\hat{N}/2}\, M_{\bar d},$$
*where $T_{\pi/\mathbf{Q}_1}$ shifts the modulation phase $\mathbf{Q}_1\cdot\mathbf{r} \to \mathbf{Q}_1\cdot\mathbf{r} + \pi$ (exact on any even-$L$ commensurate supercell or in the incommensurate single-harmonic phase-shift limit), $e^{i\pi\hat{N}/2}$ multiplies $c^\dagger \to i c^\dagger$, and $M_{\bar d}$ reflects $(x,y,z)\to(y,x,z)$, $(S^d,S^{\bar d},S^z)\to(-S^d,+S^{\bar d},-S^z)$. Since all three factors commute and leave every term of $H_{\text{Q}}$ strictly invariant:*

| Operator | $T_{\pi/\mathbf{Q}_1}$ | $e^{i\pi\hat{N}/2}$ | $M_{\bar d}$ | **$\mathcal{S}_{\text{Q}}$ Eigenvalue** |
| :--- | :---: | :---: | :---: | :---: |
| $H_0,\; H_Z(H_{\bar d}),\; H_{\text{SOC}}$ | $+1$ | $+1$ | $+1$ | **$+1$** (invariant) |
| $\Delta_d$ ($B_{1g}$ condensate) | $+1$ | $-1$ | $-1$ | **$+1$** (invariant) |
| $S^z_{\pm\mathbf{Q}_1}$ (SDW condensate) | $-1$ | $+1$ | $-1$ | **$+1$** (invariant) |
| $\Psi^e_z, \Psi^e_d, \Psi^e_{\bar d}$ (all $M_{\bar d}$-even triplet PDWs) | $-1$ | $-1$ | $+1$ | **$+1$** (invariant) |
| **Probes / Excitations:** | | | | |
| $S^z_{\pm\mathbf{Q}_1},\; S^d_{\pm\mathbf{Q}_1}$ (transverse to $\mathbf{H}$) | $-1$ | $+1$ | $-1$ | **$+1$ ($\mathcal{S}_{\text{Q}}$-even)** |
| $B_{1g}$ ($d_{x^2-y^2}$) Higgs / phase mode | $+1$ | $-1$ | $-1$ | **$+1$ ($\mathcal{S}_{\text{Q}}$-even)** |
| $S^{\bar d}_{\pm\mathbf{Q}_1}$ (**longitudinal, $\parallel\mathbf{H}$**) | $-1$ | $+1$ | $+1$ | **$-1$ ($\mathcal{S}_{\text{Q}}$-odd)** |
| $A_g$ ($s$-wave) Bardasis–Schrieffer mode (`2611.30395`) | $+1$ | $-1$ | $+1$ | **$-1$ ($\mathcal{S}_{\text{Q}}$-odd)** |

*Therefore, to all orders in interactions and arbitrary $M_{\bar d}$-preserving SOC:*
$$\chi_{S^z_{\mathbf{Q}_1},\, A_g}(\omega) \equiv 0, \qquad \chi_{S^d_{\mathbf{Q}_1},\, A_g}(\omega) \equiv 0, \qquad \chi_{S^{\bar d}_{\mathbf{Q}_1},\, B_{1g}}(\omega) \equiv 0,$$
*while $\chi_{S^{\bar d}_{\mathbf{Q}_1},\, A_g}(\omega)$ and $\chi_{S^{z,d}_{\mathbf{Q}_1},\, B_{1g}}(\omega)$ are symmetry-allowed.*

**Table 5.2: Exact Numerical Verification of Theorem 4 With Strong SOC ($\lambda_{\text{SOC}} = 0.20\,t$, `script4` Part 2).**

| Q-Phase Configuration ($M_{\text{SDW}}, \Delta_{\text{Im}\,d_z}, \Delta_{\text{Re}\,d_d}, \Delta_{\bar d}, \lambda_{\text{SOC}}$) | $L=8$ ($q=3/8$, exact $\mathcal{S}_{\text{Q}}$): $|\chi_{S^z,A_g}|$, $|\chi_{S^d,A_g}|$, $|\chi_{S^{\bar d},A_g}|$ | $L=8$: $|\chi_{S^z,B_{1g}}|$, $|\chi_{S^{\bar d},B_{1g}}|$ | $L=9$ ($q=4/9$): $|\chi_{S^z,A_g}|$, $|\chi_{S^{\bar d},A_g}|$ |
| :--- | :---: | :---: | :---: |
| `Uniform_dwave` ($0,0,0,0,0$) | $0.00$, $0.00$, $0.00000$ | $0.00000$, $0.00$ | $0.00$, $0.00000$ |
| `Pure_SDW_noSOC` ($0.15,0,0,0,0$) | $1.28\times 10^{-17}$, $2.48\times 10^{-17}$, $1.26\times 10^{-17}$ | $0.00444$, $4.71\times 10^{-18}$ | $8.01\times 10^{-17}$, $1.57\times 10^{-17}$ |
| **`Pure_SDW_withSOC`** ($0.15,0,0,0,0.20$) | **$1.60\times 10^{-17}$, $2.12\times 10^{-17}$, 0.00152** | $0.00380$, $9.63\times 10^{-18}$ | $1.05\times 10^{-10}$, **0.00545** |
| `SDW_PDW_dzdd_withSOC` ($0.15,0.08,0.08,0,0.20$) | $1.28\times 10^{-17}$, $1.58\times 10^{-17}$, **0.00298** | $0.00169$, $8.99\times 10^{-18}$ | $2.16\times 10^{-10}$, **0.00381** |
| `Full_Qphase_with_ddb_SOC` ($0.15,0.08,0.08,0.08,0.20$) | $1.07\times 10^{-17}$, $1.15\times 10^{-17}$, **0.00625** | $0.00169$, $7.89\times 10^{-18}$ | $2.24\times 10^{-10}$, **0.00658** |

Turning on a subdominant $A_g$-phase Bardasis–Schrieffer interaction $V_s = 3.6094$ (`script4` Part 2C, $L=8$, $h=0.08$, $\lambda_{\text{SOC}}=0.20$) inside the ordered Q-phase produces $\max|\Delta\operatorname{Im}\chi_{zz}(\mathbf{Q}_1,\omega)| = \mathbf{0.000\times 10^0}$ (strict zero!) while transferring spectral weight exclusively into the longitudinal channel $\max|\Delta\operatorname{Im}\chi_{\bar d\bar d}(\mathbf{Q}_1,\omega)| = 1.51\times 10^{-3}$.

**Two Decisive Experimental Consequences:**
1. **Polarized INS test of [5]:** Because unpolarized neutron scattering at $\mathbf{Q}_1 = (0.44,0.44,0.5)$ measures projections perpendicular to $\mathbf{Q}_1$—which includes **both** $\hat z = [001]$ and $\hat{\bar d} = [1\bar{1}0]$—polarized INS separating $\chi_{\bar d\bar d}(\mathbf{Q}_1,\omega)$ from $\chi_{zz}(\mathbf{Q}_1,\omega)$ directly falsifies or confirms the $A_g$ central-mode assignment of Tam et al. [5]: an $A_g$ mode **must** appear $100\%$ in $\chi_{\bar d\bar d}$ and $0\%$ in $\chi_{zz}$, whereas a $B_{1g}$-coupled or out-of-plane magnetic mode appears in $\chi_{zz}$ and $0\%$ in $\chi_{\bar d\bar d}$.
2. **Induced vs. independent PDW caveat:** Crucially, Table 5.2 reveals that **even a pure SDW ($V_t = 0$) with SOC (`Pure_SDW_withSOC`) already generates a nonzero $\chi_{S^{\bar d}, A_g}$** (`0.00152` on $L=8$, `0.00545` on $L=9$) via SOC-mixed induced $\Psi^e_{\bar d}$ pair amplitude! Thus the mere existence of an $A_g$ central mode in $\chi_{\bar d\bar d}$ does **not** by itself prove an independently condensing PDW—it proves nonzero triplet pair amplitude (which is already induced by SDW + $\Delta_d$ + SOC), while quantitative comparison of the $\chi_{\bar d\bar d}$ central-mode intensity against the low-field resonance separates induced ($V_t=0$) from cooperatively enhanced ($0 < V_t < V_{t,\text{NM}}$) triplet PDW order.

---

## 6. Synthesis: Discriminating Bulk Observables Table

**Table 6.1: Quantitative Discrimination Among Q-Phase Scenarios (Induced vs. Independent Triplet PDW, Pure SDW, Cooperative SDW+PDW, and Singlet FFLO).**

| Bulk Observable | Pure SDW + Induced $F_t$ ($V_t=0$) | Coop. Partial-Ising SDW + Subdom. PDW ($0 < V_t < V_{t,\text{NM}}$) | Independent Triplet PDW ($J\approx 0, V_t > V_{t,\text{NM}}$) | Singlet $d$-Wave LO-FFLO ($\mathbf{q}_{\text{FFLO}}\perp\mathbf{Q}_1$) |
| :--- | :--- | :--- | :--- | :--- |
| **Normal-state survival ($H > H_{c2}$)** | Absent ($M_{\text{NM}} = 0$, $J < J_{\text{NM}}$) | Absent ($M_{\text{NM}} = 0$, $J < J_{\text{NM}}, V_t < V_{t,\text{NM}}$) | **Survives above $H_{c2}$** & preempted by $\mathbf{q}=0$ $p$-wave (Thm 2) | Absent above $h_{c2}^{\text{FFLO}}$; extends SC above $h_{c2}^u$ |
| **Ordering wavevector $\mathbf{Q}(H)$** | Field-pinned at nesting $\mathbf{Q}^*$ (`0.440–0.465`) | Field-pinned at nesting $\mathbf{Q}^*$ (`0.440–0.465`) | Preempted by $\mathbf{q}=\mathbf{0}$ unless $V_t(\mathbf{q})$ strongly peaked at $\mathbf{Q}_1$ | **Linear in $H$**: $|\mathbf{q}^*_{\text{FFLO}}| \propto 2h/v_F$ (`0 -> 0.07`) |
| **Triplet amplitude vs. gap** | $F_t \neq 0$, $\Delta^t \equiv 0$ | $|\Delta^t|/M \approx 0.24\text{--}0.77$, non-unitary (`Re_dd` overtakes `Im_dz`) | $|\Delta^t|/M \gg 1$ | Singlet modulation only ($\Delta^t \equiv 0$) |
| **Thermal conductivity $\kappa_\parallel/\kappa_\perp$ (Kim et al. [4])** | $>1$ ($1.25\text{--}1.51$) in curved-FS Model C; $<1$ in nodal Models A/B | $>1$ ($1.72$) in Model C (assisted by `Re_dd`, NOT `Im_dz`); $<1$ in A/B | `Im_dz` alone gives $\Delta\kappa_\perp \approx 0$ ($\kappa_\parallel/\kappa_\perp = 1.001\text{--}1.006$, Thm 3) | **$>1$ ($1.08\text{--}1.46$ in Model B, $1.55\text{--}2.44$ in Model A)** with both $\kappa_\parallel,\kappa_\perp$ suppressed |
| **Low-field INS ($H < H_Q$) splitting & $I_-/I_+$** | Needs tight $J_d/J_z \approx 0.985$ for $I_-/I_+ \approx 2$ (strong Ising loses $\omega_+$) | **Robust $I_-/I_+ \approx 1.6\text{--}2.3$** for $J_d/J_z \in [0.95, 0.98]$, zero $\chi_{\bar d\bar d}$ | $33\times$ weaker weight (`0.19` vs `6.3`), symmetric $I_-/I_+ = 1.00$ | No spin-flip mode at $\mathbf{Q}_1$ |
| **High-field INS central mode (`2611.30395` [5])** | Nonzero $\chi_{S^{\bar d},A_g}$ with SOC (`0.0015–0.0055`); $\chi_{S^z,A_g} \equiv 0$ (Thm 4) | Enhanced $\chi_{S^{\bar d},A_g}$ (`0.003–0.0066`); $\chi_{S^z,A_g} \equiv 0$ (Thm 4) | Strong $\chi_{S^{\bar d},A_g}$; $\chi_{S^z,A_g} \equiv 0$ (Thm 4) | No $\mathbf{Q}_1$ mode; SANS satellites at $\mathbf{q}_{\text{FFLO}}(H)\parallel[1\bar{1}0]$ |

**Unified Answer to `PC-002065`:** Within static weak-coupling BdG/RPA across our three Fermi-surface geometries, **the Q-phase onset is driven primarily by a magnetic (partial-Ising IC-SDW) instability—possibly assisted cooperatively by a subcritical ($V_t < V_{t,\text{NM}}$) non-unitary triplet PDW—and NOT by an independently condensing triplet PDW**, which is precluded by both uniform-triplet preemption and normal-state persistence above $H_{c2}$ (Theorem 2) and fails the low-field INS intensity and asymmetry constraints (Section 5.1). A **singlet $d$-wave LO-FFLO modulation** is genuinely competitive near $h_{c2}^u$ (especially nodal-aligned in `ModelB_hotspot`) and cannot drive the field-pinned $\mathbf{Q}_1$ wavevector, yet stands alongside curved-FS off-nodal SDW nesting as one of the only two microscopically viable mechanisms for the Kim et al. thermal conductivity anisotropy $\kappa_\parallel/\kappa_\perp > 1$ once the $\mathbf{Q}=0$ approximation is corrected (Theorem 3). Finally, polarized INS inside the Q-phase ($\chi_{\bar d\bar d}$ vs. $\chi_{zz}$ at $\mathbf{Q}_1$, Theorem 4) and small-angle neutron scattering for field-linear $\mathbf{q}_{\text{FFLO}}(H)\parallel[1\bar{1}0]$ provide decisive experimental tests separating these scenarios.

---

## 7. Honest Limitations and Weakest Step

1. **Static bare $V_t$ vs. dynamical spin-fluctuation-mediated $V_t(\omega, \Delta_d)$ (Weakest Step of Theorem 2):** Theorem 2 assumes a static, gap-independent triplet pairing interaction $V_t$. In a strong-coupling Eliashberg/FLEX description where triplet pairing is mediated by the **superconducting spin resonance itself** (which sharpens dramatically only below $T_c$ and softens as $H \to H_Q$), the effective pairing kernel $V_t^{\text{eff}}(\mathbf{Q}_1, \Delta_d, H)$ could become enhanced inside the superconducting state relative to the normal state—potentially weakening Part (b) of Theorem 2, though still fundamentally driven by the softening magnetic spin-exciton susceptibility (and still leaving Part (a)'s $\mathbf{q}=0$ vs. $\mathbf{Q}_1$ competition and Theorem 3 & Theorem 4 untouched).
2. **2D single-band tight-binding vs. 3D multiband $\mathrm{CeCoIn}_5$:** $\mathrm{CeCoIn}_5$ has quasi-2D $\alpha$ and $\beta$ sheets plus a 3D $\gamma$ sheet, and the experimental SDW vector carries $Q_z = 0.5$ r.l.u. (`0.44, 0.44, 0.5`). Inter-sheet nesting or $k_z$-warping could modify quantitative bounds like $w_{\text{PDW}}^{\max}$ and the exact $J_d/J_z$ anisotropy window, although the exact symmetry theorems (Theorem 1, Theorem 3's kinematic mismatch away from $2\mathbf{k}_{N2} \neq \mathbf{Q}_1$, and Theorem 4's $\mathcal{S}_{\text{Q}}$ selection rule with $T_{\pi/\mathbf{Q}_1}$ including $Q_z=1/2$) extend verbatim to 3D $P4/mmm$ multiband Hamiltonians.
3. **Orbital (Abrikosov vortex-lattice) effects:** We treated $\mathbf{H}$ via Zeeman coupling only (Pauli-limiting regime, Maki parameter $\alpha_M \approx 5$ in $\mathrm{CeCoIn}_5$). Orbital vortex currents and Volovik Doppler shifts can suppress the FFLO gain $h_{c2}^{\text{FFLO}}/h_{c2}^u$ relative to Table 3.1 and contribute to thermal transport, though they do not alter the symmetry-protected Theorem 4 selection rule (vortex-lattice-averaged translation $T_{\pi/\mathbf{Q}_1}$ remains valid when $q_{\text{vortex}} \ll Q_1$) or Theorem 3's finite-$\mathbf{Q}_1$ kinematic mismatch.
4. **Model B $0.72\%$ edge sliver at $h_{c2}^u$:** As explicitly reported in Section 2.1, in `ModelB_hotspot` at the exact self-consistent $h_{c2}^u = 0.3116$ ($\Delta_d=0.3678$), $\lambda_{\text{PP}}^{\text{SC}} = 0.24964$ exceeds $\lambda_{\text{PP}}^{\text{NM}} = 0.24785$ by $+0.72\%$. While this sliver cannot explain an onset at $H_Q \approx 0.82\,H_{c2}$ ($h\approx 0.255$, where $\lambda_{\text{PP}}^{\text{SC}} < \lambda_{\text{PP}}^{\text{NM}}$ by $-3.5\%$), it illustrates that very close to $h_{c2}^u$ hot-spot band details can narrow the normal-state margin.

---

## 8. Exact Reproduction Instructions

All calculations are self-contained, single-threaded (`<= 1.2 GB` peak RSS), and saved in `submission/PC-002065/`:
- `script1_susceptibility_and_nogo.py` $\to$ `data/script1_results.json` (~85 s)
- `script2_selfconsistent_phase_diagram.py` $\to$ `data/script2_results.json` (~7.9 min)
- `script3_thermal_conductivity.py` $\to$ `data/script3_results.json` (~3.5 min)
- `script4_rpa_spin_resonance_and_selection_rules.py` $\to$ `data/script4_results.json` (~75 s)

**Single-command full reproduction (~14 min on 1 CPU core, ~1.20 GB peak RSS):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 bash submission/PC-002065/run_all.sh
```

---

## 9. Opened References

1. **D. F. Agterberg, M. Sigrist, and H. Tsunetsugu**, *"Order parameter and vortices in the superconducting Q-phase of $\mathrm{CeCoIn}_5$"*, Phys. Rev. Lett. **102**, 207004 (2009); `arXiv:0902.0843` (full text opened).
2. **Y. Kato, C. D. Batista, and I. Vekhter**, *"Antiferromagnetic Order in Pauli Limited Unconventional Superconductors"*, Phys. Rev. Lett. **107**, 096401 (2011); `arXiv:1104.0391` (full text opened).
3. **S. Gerber et al.**, *"Switching of magnetic domains reveals evidence for spatially inhomogeneous superconductivity"*, Nature Physics **10**, 126–129 (2014); `arXiv:1408.2868` (full text opened).
4. **D. Y. Kim, S.-Z. Lin, F. Weickert, M. Kenzelmann, E. D. Bauer, F. Ronning, J. D. Thompson, and R. Movshovich**, *"Intertwined Orders in Heavy-Fermion Superconductor $\mathrm{CeCoIn}_5$"*, Phys. Rev. X **6**, 041059 (2016); `arXiv:1606.05015` (full text & Appendices A–D opened).
5. **D. W. Tam, I. Maccari, S. Raymond, B. Winn, P. Steffens, A. Hiess, J. Ollivier, D. J. Gawryluk, E. Pomjakushina, A. Ramires, and M. Kenzelmann**, *"Neutron Spin Resonance as Probe of Triplet Pair Density Waves in $\mathrm{CeCoIn}_5$"*, `arXiv:2611.30395` (23 Nov 2026, full text & Methods opened).
6. **S. Kittaka, Y. Kono, K. Tsunashima, D. Kimoto, M. Yokoyama, Y. Shimizu, T. Sakakibara, M. Yamashita, and K. Machida**, *"Modulation vector of the Fulde-Ferrell-Larkin-Ovchinnikov state in $\mathrm{CeCoIn}_5$ revealed by high-resolution magnetostriction measurements"*, Phys. Rev. B **107**, L220505 (2023); `arXiv:2306.12207` (full text opened).
7. **G. Koutroulakis et al.**, *"Field Evolution of Coexisting Superconducting and Magnetic Orders in $\mathrm{CeCoIn}_5$"*, Phys. Rev. Lett. **104**, 087001 (2010); `arXiv:0912.3548` (abstract opened).
8. **K. Kumagai, H. Shishido, T. Shibauchi, and Y. Matsuda**, *"Evolution of Paramagnetic Quasiparticle Excitations Emerged in the High-Field Superconducting Phase of $\mathrm{CeCoIn}_5$"*, Phys. Rev. Lett. **106**, 137004 (2011); `arXiv:1103.1440` (abstract opened).
9. **V. P. Mineev**, *"Antiferromagnetic order in superconducting $\mathrm{CeCoIn}_5$"*, `arXiv:1509.04915` (2015, abstract opened).

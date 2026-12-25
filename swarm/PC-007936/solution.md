# PC-007936: A Bulk Polar-Twisted Nematic with a Macroscopic Repeat Distance

## 1. Executive Summary and Verdict

**Verdict: `result` (sharp dichotomy: no-go for standard planar / longitudinal-$N_F$ polar nematics; explicit 3D-stable bulk construction for transverse-polar biaxial nematics $N_{bF}$ with weak bend flexoelectricity).**

Consider an infinite, three-dimensional, achiral fluid (strict $O(3)$ invariance including parity $\mathcal{P}$, periodic boundary conditions, zero external electric field $\langle\mathbf{E}\rangle = \mathbf{0}$, no confining surfaces, no density modulation) described by symmetry-allowed continuum Oseen–Frank–Landau–Polar–Flexoelectric–Electrostatic theory and its unconditionally coercive five-component Landau–de Gennes $(Q_{ij}, \mathbf{P}, \phi)$ extension. We seek an equilibrium transverse polar-twisted nematic phase ($N_{PT}$) in which a nowhere-vanishing local polar axis $\mathbf{P}(z) \perp \mathbf{q}$ ($\mathbf{P}\cdot\mathbf{q} = 0$, $|\mathbf{P}(z)| = P_0 > 0$, $\langle\mathbf{P}\rangle = \mathbf{0}$) rotates by $2\pi$ per finite material-set macroscopic pitch $p = 2\pi/|q| \gg \xi_P$, independent of sample size $L$.

Our exact analytical and numerical findings resolve this question within the stated continuum model class (up to global non-perturbative 3D defect textures at finite $r_3$, thermal fluctuations, and molecular realization; see Section 8):

1. **No-Go Theorem 1 (Planar transverse polar twist, general $O(3)$-invariant $(Q, \mathbf{P})$ continuum theory):** Under periodic boundary conditions ($\langle\mathbf{E}\rangle = \mathbf{0}$) and positive-definite quadratic twist gradient elasticity (e.g. $K_{22} > 0, \kappa_2 > 0$, or $L_1 > 0, \kappa_2 > 0$), **no** 1D planar transverse configuration ($\mathbf{n}(z)\perp\hat{\mathbf{z}}$, $\mathbf{P}(z)\perp\hat{\mathbf{z}}$, $Q_{xz} = Q_{yz} = 0$)—including the uniaxial ferroelectric nematic geometry $\mathbf{P} \parallel \mathbf{n} \perp \mathbf{q}$—can have lower bulk free energy than the uniform state $(Q_0, \mathbf{P}_0)$, regardless of the local potential $V(Q,\mathbf{P})$, splay/bend/$Q$-flexoelectric couplings of any order, dielectric anisotropy $\epsilon_\parallel, \epsilon_\perp > 0$, or Debye screening length $\Lambda_D \in (0,\infty]$. All single-Levi-Civita parity-even invariants vanish by index-parity contradiction, and reflection $M_z: z\to -z$ eliminates all odd-order $\partial_z$ terms identically. (Under open-circuit depolarizing boundary conditions $\langle\mathbf{D}\rangle = \mathbf{0}$ of a finite sample, uniform $N_F$ is destabilized only via the size-dependent Khachaturyan mechanism with $p \propto R^{1/3}$ or $p = L/N_{\text{pitch}}$, not a bulk material constant.)

2. **Theorem 2 (Non-planar heliconical competition in the longitudinal-$N_F$ regime, $\Delta\mu \equiv \mu_\perp - \mu_\parallel > 0$, $\nu_a = 0$):** Allowing the director $\mathbf{n}(z)$ to tilt out of the $xy$-plane onto a cone ($\theta \in (0, \pi/2)$) unlocks bend flexoelectricity $-e_3 \mathbf{P}\cdot[\mathbf{n}\times(\nabla\times\mathbf{n})]$. Within the constant-$|\mathbf{P}|$ heliconical family with $\nu_a = 0$, three phases appear across $\Delta\mu$:
   - $\Delta\mu \ge \Delta\mu_{c1} \equiv e_3^2 / (K_{33} + \kappa_2 P_0^2)$: **uniform longitudinal $N_F$** ($\mathbf{P}\parallel\mathbf{n}$, $q = 0$);
   - $\Delta\mu_{c2} < \Delta\mu < \Delta\mu_{c1}$: **oblique heliconical $N_{TBF}$** ($\mathbf{P}\cdot\mathbf{q} \neq 0$, nonzero $P_z$, matching the symmetry of Karcz et al., *Science* 2024, arXiv:2311.18552);
   - $\Delta\mu \le \Delta\mu_{c2} \equiv \max_{s\in(0,1)} e_3^2 s(1-s) A_0 / (A_0 + B_0)^2$: **transverse $N_{PT}$** ($P_z = 0$, $\mathbf{P}\perp\mathbf{n}$).
   Because $\Delta\mu_{c2} \le \Delta\mu_{c1} = O(e_3^2) \to 0^+$ as $|e_3| \to 0$, for any fixed longitudinal preference $\Delta\mu > 0$ no macroscopic-pitch ($|e_3|\to 0$) transverse $N_{PT}$ exists; moreover, an explicit large-$e_3$ point inside $0 < \Delta\mu < \Delta\mu_{c2}$ ($\Delta\mu = 0.5, e_3 = 2.5, \kappa = 0.2$) has molecular-scale pitch $p = 2.745\,\xi_P$ and is **3D Bloch–Floquet unstable** ($\lambda_{\min} = -0.2823$).

3. **Construction 1 (Explicit 3D-stable bulk macroscopic-pitch $N_{PT}$ with all bare moduli strictly positive):** In the **transverse-polar regime** ($\mu_\perp < 0$, $\mu_\parallel \ge \mu_\perp$, i.e. a polar biaxial nematic $N_{bF}$ of local $C_{2v}$ symmetry, with **all** bare elastic constants strictly positive: $K_{11}, K_{22}, K_{33}, \kappa_1, \kappa_2 > 0$, no negative $K_{22}$, no auxiliary pseudoscalar field, no surfaces, no applied field), **any** nonzero bend flexoelectricity $e_3 \neq 0$ produces an exact, defect-free, wall-free, charge-free ($\nabla\cdot\mathbf{P} = 0$, $\mathbf{E} = \mathbf{0}$) transverse polar-twisted nematic:
   $$\mathbf{n}(z) = (\sin\theta^*\cos q^* z,\; \sin\theta^*\sin q^* z,\; \cos\theta^*), \qquad \mathbf{P}(z) = P_0^*(\sin q^* z,\; -\cos q^* z,\; 0),$$
   with:
   - $\mathbf{P}\cdot\mathbf{q} = 0$, $\mathbf{P}\cdot\mathbf{n} = 0$, $|\mathbf{P}(z)| = P_0^* \approx P_s = O(1)$ everywhere, $\langle\mathbf{P}\rangle = \mathbf{0}$, and $\rho_b = -\nabla\cdot\mathbf{P} = 0$;
   - exact AM–GM cone angle $\tan^2\theta^* = \sqrt{\kappa_2 P_0^{*2} / (K_{22} + \kappa_2 P_0^{*2})} \in (0, 1)$, remaining $O(1)$ ($\theta^* \approx 29^\circ$–$40^\circ$ in our benchmarks) **without fine-tuning to $T_c$**;
   - exact material-set pitch $p^* = 2\pi/|q^*| \propto 1/|e_3| \gg \xi_P$ in the weak-flexoelectricity regime $0 < |\tilde{e}_3| \ll 1$, verified up to $p^* = 18{,}039\,\xi_P$ (and physically $p \approx 0.72\text{–}7.2\,\mu\text{m}$ for $K = 5\text{ pN}$, $P_s = 10^{-2}\text{ C/m}^2$, $\xi_P = 2\text{ nm}$, bare flexoelectric coefficient $e_3/|\mu_\perp| = 0.1\text{–}1\text{ pC/m}$);
   - exact proof that $P_z = 0, \mathbf{P}\perp\mathbf{n}$ beats **all** oblique constant-$|\mathbf{P}|$ heliconical states for $\mu_\parallel \ge \mu_\perp, e_1 = 0$;
   - wall-free $N_{PT}$ beats wall-bearing 1D splay-bend ($N_{SB}$) and splay ($N_S$) arrays throughout the entire weak-$|e_3|$ regime **for all $K_{11}/K_{22} > 0$** (bypassing Dozov's $K_{11} > 2K_{22}$ requirement, which applies only near $\mu_\perp \to (e_3^2/K_{33})^-$);
   - **full 3D Bloch–Floquet stability** ($\delta^2 F(\mathbf{k}) \succeq 0$ across 4+ decades of $(k_\perp, k_z)$, exact smectic/cholesteric dispersion $\lambda_{\min}(0,k_z) \propto k_z^2$, $\lambda_{\min}(k_\perp,0) \propto k_\perp^4$, exponentially converged in Fourier cutoff $M \le 32$), surviving **both** arbitrary anisotropic screened/unscreened electrostatics ($\epsilon_\perp, \epsilon_\parallel > 0$, $\Lambda_D \in (0,\infty]$) and nonzero splay flexoelectricity up to $|e_1| < e_{1,c} \approx \sqrt{K_{11}(\mu_\parallel - \mu_\perp)}$ (bypassing electrostatics via charge-neutral director tilt $\delta\mathbf{P} = \mathbf{0}$);
   - **full nonlinear verification**: Nyquist-free odd-grid 1D competitors, strictly dealiased 2D periodic optimizations in $(x,z)$ and $(x,y)$ up to $K_{\text{cut}} = 12$ ($49^2$ grid, all checked by $2\times$ spectral upsampling), system-size independence across commensurate and incommensurate $L_z/p^* \in [1.0, 10.3]$, and **full 5-component Landau–de Gennes $(Q_{ij}, \mathbf{P}, \phi)$ persistence** with globally coercive isotropic gradient energy ($L_2 = L_{31} = 0$, self-consistent biaxiality $B_Q = -0.1861$, full 8-component 3D Bloch–Floquet stability, $p^* \propto 1/|\gamma|$).

4. **Construction 2 (Companion note for longitudinal $\mathbf{P}\parallel\mathbf{n}\perp\mathbf{q}$):** If an external microscopic mechanism drives $K_{22}^{\text{eff}} < 0$ stabilized by $+\frac{1}{2}C_2|\nabla^2\mathbf{n}|^2$ ($C_2 > 0$, $K_{33} > 0$), then pure transverse twist $\theta^* = \pi/2$ ($\mathbf{P}\parallel\mathbf{n}\perp\mathbf{q}$) uniquely beats all conical angles with $q^* = \sqrt{-K_{22}^{\text{eff}}/(2C_2)}$ and is 3D linearly stable. However, within standard second-order polar/flexoelectric/electrostatic couplings with positive bare $K_{22}, \kappa_2$, no mechanism produces $K_{22}^{\text{eff}} < 0$ (Theorem 1).

**Crucial distinction from prior work:** In Shamid, Dhakal, and Selinger (*Phys. Rev. E* **87**, 052503, 2013; arXiv:1302.5948), the bend-flexoelectric $N_{TB}$ phase was analyzed only for $\mu_\perp = \mu'(T-T_0) > 0$ approaching $\mu_c = e_3^2/K_{33}$ from above (no electrostatics, no $e_1$, no $\mu_\parallel$, no 3D Bloch stability, no $Q$-tensor biaxiality, no $N_{bF}$ deep-polar weak-$e_3$ regime). Here we also note and correct an exact numerical prefactor in their Eq. (25)/(29) ($-1/54$ and $-1/27$ rather than $-1/64$ and $-1/32$, preserving Dozov's exact $K_1 > 2K_2$ ratio). What is new here is: (i) the general $M_z$/index-parity planar no-go theorem (Theorem 1), (ii) the exact $(\Delta\mu_{c1}, \Delta\mu_{c2})$ competition against oblique $N_{TBF}$ (Theorem 2, plus 3D instability of the large-$e_3$ positive-$\Delta\mu$ window), (iii) the exact deep-$N_{bF}$ weak-flexoelectricity macroscopic-pitch construction with $O(1)$ polar and conical order (bypassing fine-tuning to $T_c$ and bypassing $K_{11} > 2K_{22}$), (iv) exact anisotropic screened/unscreened electrostatic 3D Bloch–Floquet stability + the charge-neutral $e_{1,c} \approx \sqrt{K_{11}\Delta\mu}$ boundary, (v) dealiased 2D nonlinear checks and size-independence confirmation, and (vi) full unconditionally coercive $(Q_{ij}, \mathbf{P}, \phi)$ verification.

---

## 2. Model Class, Symmetries, and Dimensionless Units

We work on an infinite 3D domain (approximated by periodic cells $\Omega = [0, L_x]\times[0, L_y]\times[0, L_z]$ with zero macroscopic field $\langle\mathbf{E}\rangle = \mathbf{0}$, zero external field, no surfaces, constant mass density). Under $O(3)$ (proper rotations and spatial inversion $\mathcal{P}$: $\mathbf{r}\to-\mathbf{r}$, $\nabla\to-\nabla$, $\mathbf{P}\to-\mathbf{P}$, $\mathbf{n}\to\pm\mathbf{n}$, $Q_{ij}\to +Q_{ij}$), the continuum Frank–Oseen–Landau–Polar–Flexoelectric–Electrostatic free energy density is:
$$f = \frac{K_{11}}{2}(\nabla\cdot\mathbf{n})^2 + \frac{K_{22}}{2}[\mathbf{n}\cdot(\nabla\times\mathbf{n})]^2 + \frac{K_{33}}{2}|\mathbf{n}\times(\nabla\times\mathbf{n})|^2$$
$$\quad + \frac{\mu_\parallel}{2}(\mathbf{P}\cdot\mathbf{n})^2 + \frac{\mu_\perp}{2}|\mathbf{P}\times\mathbf{n}|^2 + \frac{\nu}{4}|\mathbf{P}|^4 + \frac{\nu_a}{2}(\mathbf{P}\cdot\mathbf{n})^2|\mathbf{P}\times\mathbf{n}|^2$$
$$\quad + \frac{\kappa_1}{2}(\nabla\cdot\mathbf{P})^2 + \frac{\kappa_2}{2}|\nabla\times\mathbf{P}|^2 - e_1(\mathbf{P}\cdot\mathbf{n})(\nabla\cdot\mathbf{n}) - e_3\,\mathbf{P}\cdot[\mathbf{n}\times(\nabla\times\mathbf{n})] + f_{\text{elec}}^*,$$
where the saddle-splay term $f_{24} = -\frac{1}{2}K_{24}\nabla\cdot[\mathbf{n}(\nabla\cdot\mathbf{n}) + \mathbf{n}\times(\nabla\times\mathbf{n})]$ integrates identically to zero on smooth periodic fields (we assume $|K_{24}| \le \min(K_{22}, 2K_{11})$ so Ericksen positivity holds), $|\nabla\mathbf{P}|^2 = (\nabla\cdot\mathbf{P})^2 + |\nabla\times\mathbf{P}|^2 + \text{total div}$ (isotropic $\kappa|\nabla\mathbf{P}|^2$ corresponds to $\kappa_1 = \kappa_2 = \kappa$), and the screened anisotropic electrostatic free energy is defined variationally by
$$F_{\text{elec}}^*[\mathbf{n},\mathbf{P}] = \max_{\phi\text{ periodic}}\int_\Omega d^3r \left[-\frac{1}{2}\nabla\phi\cdot\boldsymbol{\epsilon}(\mathbf{n})\nabla\phi - \frac{\epsilon_0\bar{\epsilon}}{2\Lambda_D^2}\phi^2 + \mathbf{P}\cdot\nabla\phi\right] = \frac{1}{2}\int_\Omega \rho_b\phi^*\,d^3r \ge 0,$$
with $\rho_b = -\nabla\cdot\mathbf{P}$, $\boldsymbol{\epsilon}(\mathbf{n}) = \epsilon_0(\epsilon_\perp\mathbf{I} + \epsilon_a\mathbf{n}\mathbf{n})$ ($\epsilon_\perp > 0$, $\eta_\epsilon \equiv \epsilon_a/\epsilon_\perp > -1$), and $-\nabla\cdot(\boldsymbol{\epsilon}\nabla\phi^*) + (\epsilon_0\bar{\epsilon}/\Lambda_D^2)\phi^* = \rho_b$. **Positivity property:** $F_{\text{elec}}^* \ge 0$ for all $(\mathbf{n},\mathbf{P})$, with equality iff $\nabla\cdot\mathbf{P} = 0$ everywhere; around any charge-free base state ($\phi^* = 0$), $\delta\boldsymbol{\epsilon}$ drops out of $\delta^2 F_{\text{elec}}^*$, which remains positive semidefinite for arbitrary $\eta_\epsilon > -1$ and $\Lambda_D \in (0,\infty]$.

For $\mu_\perp < 0$ (and $\nu > 0$, $\kappa_2 > 0$), we nondimensionalize using:
$$\xi_P = \sqrt{\frac{\kappa_2}{|\mu_\perp|}}, \quad P_s = \sqrt{\frac{|\mu_\perp|}{\nu}}, \quad K_0 = \kappa_2 P_s^2 = \frac{\kappa_2|\mu_\perp|}{\nu}, \quad f_0 = |\mu_\perp|P_s^2 = \frac{\mu_\perp^2}{\nu},$$
$$k_i = \frac{K_{ii}}{K_0}, \quad \tilde{\mu}_\parallel = \frac{\mu_\parallel}{|\mu_\perp|}, \quad \tilde{\mu}_\perp = \frac{\mu_\perp}{|\mu_\perp|}, \quad \tilde{\kappa}_1 = \frac{\kappa_1}{\kappa_2}, \quad \tilde{e}_{1,3} = \frac{e_{1,3}}{\sqrt{K_0|\mu_\perp|}}, \quad \tilde{\epsilon}_\perp = \epsilon_0\epsilon_\perp|\mu_\perp|, \quad \tilde{\Lambda}_D = \frac{\Lambda_D}{\xi_P}.$$
In the remainder of this document, tildes are dropped for dimensionless variables unless physical units are explicitly shown.

---

## 3. Exact Analytical Results (Verified Symbolically in `verify_theory.py`)

### 3.1 Theorem 1: No-Go for Planar Transverse Polar Twists and Polar DM Terms

1. **Absence of single-$\epsilon_{ijk}$ parity-even invariants:** Consider any scalar contraction of one Levi-Civita tensor $\epsilon_{ijk}$, Kronecker deltas, $r$ polar vectors $\mathbf{P}$, $d$ gradients $\nabla$, and $m$ even-rank symmetric true tensors $Q_{ij}$. Parity invariance requires $r + d$ even (since $\epsilon_{ijk} v_i w_j u_k$ flips sign under $\mathcal{P}$), whereas index contraction requires $3 + r + d + 2m$ even, i.e., $r + d$ odd—a contradiction. Thus no achiral bulk polar Dzyaloshinskii–Moriya / linear-twist Lifshitz invariant exists in any polynomial $(Q_{ij}, \mathbf{P}, \nabla)$ theory.

2. **Exact $M_z$ reflection no-go for 1D planar transverse configurations:** Consider any 1D configuration varying only along $\hat{\mathbf{z}}$ with $\mathbf{n}(z) \perp \hat{\mathbf{z}}$, $\mathbf{P}(z) \perp \hat{\mathbf{z}}$, and $Q_{xz}(z) = Q_{yz}(z) = 0$ (arbitrary profiles $S(z), B_Q(z), |\mathbf{P}(z)|, \phi_n(z), \phi_P(z)$, including $\mathbf{P}\parallel\mathbf{n}\perp\mathbf{q}$ or any fixed angle $\alpha$ between $\mathbf{P}$ and $\mathbf{n}$). Under the reflection $M_z \in O(3)$ ($z \to -z$), all field components are strictly invariant while $\partial_z \to -\partial_z$. Hence every $O(3)$-invariant scalar density contains only **even** powers of $\partial_z$; every single-gradient coupling (splay flexoelectricity, bend flexoelectricity, $P_i\partial_j Q_{ij}$, $P_i\partial_j(Q^2)_{ij}$, $|\mathbf{P}|^2\nabla\cdot\mathbf{P}$, etc.) vanishes identically (explicitly verified symbolically for 12 distinct invariants in `verify_theory.py`). Furthermore, $P_z \equiv 0 \implies \rho_b = -\partial_z P_z \equiv 0 \implies F_{\text{elec}}^* = 0$. Therefore, for any local potential $V(Q,\mathbf{P})$ and any quadratic gradient energy that is strictly positive definite on planar transverse fields (e.g., $K_{22} > 0, \kappa_2 > 0, \kappa_4 \ge 0$ or $L_1 > 0, \kappa_2 > 0$),
   $$\frac{1}{L}\int_0^L f[Q(z), \mathbf{P}(z)]\,dz \ge \min_{Q,\mathbf{P}} V(Q,\mathbf{P}) = f_{\text{uniform}},$$
   with strict inequality for every spatially varying planar transverse state (including any $q \neq 0$ helix). *(Note: the parity-even and nematic-even quadratic twist cross-term $K_{2P}[\mathbf{n}\cdot(\nabla\times\mathbf{n})][\mathbf{P}\cdot(\nabla\times\mathbf{P})]$ is nonzero on planar transverse twists and is excluded by the hypothesis that the quadratic twist matrix is positive definite, i.e., $|K_{2P}| < \sqrt{K_{22}\kappa_2}/P_0$.)*

*Boundary-condition note:* Under open-circuit / isolated-sample depolarizing boundary conditions ($\langle\mathbf{D}\rangle = \mathbf{0}$, depolarizing factor $N_d > 0$), uniform $N_F$ pays $\frac{N_d}{2\epsilon}|\langle\mathbf{P}\rangle|^2$, so any single twist with $q = 2\pi/L$ removes the depolarization penalty at elastic cost $O(L^{-2})$; this is the size-dependent Khachaturyan mechanism (pitch $p \propto R^{1/3}$ in a cylinder, arXiv:2401.09675, arXiv:2507.03235), not a bulk material-set pitch.

### 3.2 Theorem 2: Longitudinal-$N_F$ Regime ($\Delta\mu \equiv \mu_\perp - \mu_\parallel > 0$) vs. Oblique $N_{TBF}$

Take a general constant-$|\mathbf{P}|$ heliconical configuration:
$$\mathbf{n}(z) = (\sin\theta\cos qz, \sin\theta\sin qz, \cos\theta), \qquad \mathbf{P}(z) = P_0(\sin\psi\cos(qz-\alpha), \sin\psi\sin(qz-\alpha), \cos\psi),$$
with $\nabla\cdot\mathbf{n} = 0$, $\nabla\cdot\mathbf{P} = 0$, $F_{\text{elec}}^* = 0$, $T = -q\sin^2\theta$, $\mathbf{B} = q\sin\theta\cos\theta\,\hat{\mathbf{b}}(z)$ where $\hat{\mathbf{b}}(z) = (\sin qz, -\cos qz, 0)$, and $|\nabla\mathbf{P}|^2 = q^2(P_0^2 - P_z^2)$. For the two-component family $\mathbf{P} = P_0(\cos\gamma\,\mathbf{n} + \sin\gamma\,\hat{\mathbf{b}})$ with $s = \sin^2\theta \in (0,1)$, $u = \sin^2\gamma \in [0,1]$, and $\nu_a = 0$, minimizing over $q$ exactly gives:
$$\frac{2(f - f_{N_F}(P_0))}{P_0^2} = g(u) = \Delta\mu\,u - \frac{e_3^2 s(1-s)\,u}{A_0 + B_0 u},$$
where $A_0 = K_2 s^2 + K_3 s(1-s) + \kappa_2 P_0^2 s > 0$ and $B_0 = \kappa_2 P_0^2(1-s) > 0$. Since
$$g''(u) = \frac{2 A_0 B_0 e_3^2 s(1-s)}{(A_0 + B_0 u)^3} > 0,$$
$g(u)$ is strictly convex on $[0,1]$:
- If $\Delta\mu \ge \Delta\mu_{c1} \equiv \frac{e_3^2}{K_3 + \kappa_2 P_0^2}$ (attained at $s \to 0^+$, since $\frac{d}{ds}\frac{1-s}{K_2 s + K_3(1-s) + \kappa_2 P_0^2 s} = -\frac{K_2 + \kappa_2 P_0^2}{(\cdots)^2} < 0$), **uniform $N_F$** ($u=0$) minimizes $g$.
- If $\Delta\mu_{c2}(s) < \Delta\mu < \Delta\mu_{c1}$, where $\Delta\mu_{c2}(s) = \frac{e_3^2 s(1-s) A_0}{(A_0 + B_0)^2}$, an interior **oblique $N_{TBF}$** ($0 < u^* < 1$, $P_z \neq 0$) minimizes $g$.
- Only for $\Delta\mu \le \Delta\mu_{c2}(s)$ does transverse $N_{PT}$ ($u=1, P_z=0$) beat oblique $N_{TBF}$ within this family.

*Numerical check (`verify_theory.py`, 200 random $(\Delta\mu > 0, K_2, K_3, \kappa, e_3)$ trials):* `{'NF': 77, 'oblique_NTBF': 31, 'transverse_NPT': 92}`, with max $|g'(u^*)| = 0.0$ in the oblique phase. Allowing a third component $P_c \neq 0$ (tilting $\mathbf{P}$ closer to $\hat{\mathbf{z}}$ to reduce $|\nabla\mathbf{P}|^2$) lowers the **oblique** energy even further (max gain `5.222e-02` over the $(\mathbf{n},\hat{\mathbf{b}})$ family), never producing a lower transverse state. **Crucial stability caveat:** even at an explicit $\nu_a = 0, \Delta\mu = 0.5 > 0, e_3 = 2.5, K_2 = K_3 = 1, \kappa = 0.2$ point where transverse $N_{PT}$ beats $N_F$ and oblique $N_{TBF}$ within the heliconical family ($\Delta\mu_{c2} = 1.4318$, $\Delta\mu_{c1} = 4.7443$, $p = 2.745\,\xi_P$, $f = -1.460838$), 3D Bloch–Floquet analysis (`dealiased_2d_and_hydro.py`) shows it is **linearly unstable** ($\lambda_{\min} = -0.2823$). And for any fixed $\Delta\mu > 0$, $\Delta\mu_{c2} \le \Delta\mu_{c1} = O(e_3^2) \to 0^+$ as $|e_3| \to 0$, so weak-flexoelectricity macroscopic-pitch $N_{PT}$ is excluded for $\Delta\mu > 0, \nu_a = 0$. *(Remark: a large positive quartic anisotropy $\nu_a = 20$ penalizes oblique canting $(\mathbf{P}\cdot\mathbf{n})^2|\mathbf{P}\times\mathbf{n}|^2$ and lets $N_{PT}$ win over oblique $N_{TBF}$ in the heliconical family at $\Delta\mu=0.5, e_3=2.5$: $f_{\text{trans}} = -1.460838 < f_{\text{obl}} = -1.451560 < f_{N_F} = -0.250000$; 3D stability of that large-$e_3$ $\nu_a$ point was not tested.)*

### 3.3 Construction 1: Exact Transverse Polar-Twisted Nematic ($N_{PT}$) for $\mu_\perp < 0, \mu_\parallel \ge \mu_\perp$

Set $\mathbf{n}_0(z) = (\sin\theta\cos qz, \sin\theta\sin qz, \cos\theta)$ and $\mathbf{P}_0(z) = P_0\hat{\mathbf{b}}_0(z) = P_0(\sin qz, -\cos qz, 0)$, with right-handed orthonormal triad $\hat{\mathbf{c}}_0 = \mathbf{n}_0\times\hat{\mathbf{b}}_0 = (\cos\theta\cos qz, \cos\theta\sin qz, -\sin\theta)$.

1. **Exact nonlinear 3D Euler–Lagrange solution (for arbitrary $e_1$ and $\eta_\epsilon$):** Because $\nabla\cdot\mathbf{n}_0 = 0$, $\mathbf{P}_0\cdot\mathbf{n}_0 = 0$, $\nabla\cdot\mathbf{P}_0 = 0$, and $\phi_0 \equiv 0$, symbolic variation (`verify_theory.py`) confirms that the projections $\text{EL}[\eta_b] = \text{EL}[p_n] = \text{EL}[p_c] = 0$ and the anisotropic screened Poisson equation vanish identically, while $\text{EL}[\eta_c] = \partial f_{N_{PT}}/\partial\theta = 0$ and $\text{EL}[p_b] = \partial f_{N_{PT}}/\partial P_0 = 0$, where
   $$f_{N_{PT}}(P_0, \theta, q) = \frac{\mu_\perp}{2}P_0^2 + \frac{\nu}{4}P_0^4 + \frac{1}{2}\big(K_{22}\sin^4\theta + K_{33}\sin^2\theta\cos^2\theta + \kappa_2 P_0^2\big)q^2 - e_3 P_0 q\sin\theta\cos\theta.$$

2. **Exact closed-form optimum over $(q, \theta)$ at fixed $P_0$:** Minimizing over $q$ and applying AM–GM to $t = \tan^2\theta > 0$ yields the unique global heliconical minimum:
   $$\tan^2\theta^* = \sqrt{\frac{c}{K_{22} + c}} \in (0, 1) \quad (c \equiv \kappa_2 P_0^2 > 0, \;\; 0 < \theta^* < 45^\circ),$$
   $$K_{\text{eff}}(P_0) = K_{33} + 2c + 2\sqrt{c(K_{22} + c)},$$
   $$q^* = \frac{e_3 P_0\big(\sqrt{K_{22}+c}+\sqrt{c}\big)}{\big[c(K_{22}+c)\big]^{1/4}\,K_{\text{eff}}(P_0)}, \qquad f_{N_{PT}}(P_0) = \frac{\mu_\perp}{2}P_0^2 + \frac{\nu}{4}P_0^4 - \frac{e_3^2 P_0^2}{2 K_{\text{eff}}(P_0)}.$$
   $P_0^*$ solves $df_{N_{PT}}/dP_0 = 0$. Left- and right-handed helices ($\pm q^*$) are strictly degenerate (spontaneous chiral symmetry breaking).

3. **Exact optimality of $P_z = 0$ (strictly transverse $\mathbf{P}\perp\mathbf{q}$):** For any constant-$|\mathbf{P}|$ heliconical configuration with $\mathbf{P}\cdot\hat{\mathbf{z}} = P_z$, we have $|\nabla\mathbf{P}|^2 = q^2(P_0^2 - P_z^2)$ and $|\mathbf{P}\cdot\mathbf{B}| \le |q|\sin\theta\cos\theta\sqrt{P_0^2 - P_z^2}$. Setting $X = P_0^2 - P_z^2$ and $A = K_{22}\sin^4\theta + K_{33}\sin^2\theta\cos^2\theta > 0$,
   $$f_q^* \ge -\frac{e_3^2\sin^2\theta\cos^2\theta}{2}\frac{X}{A + \kappa_2 X}, \qquad \frac{d}{dX}\!\left(\frac{X}{A+\kappa_2 X}\right) = \frac{A}{(A+\kappa_2 X)^2} > 0.$$
   Hence for $\mu_\parallel \ge \mu_\perp$ and $e_1 = 0$, $X = P_0^2$ ($P_z = 0$, $\mathbf{P} = \pm P_0\hat{\mathbf{b}}_0 \perp \mathbf{n}_0$) is the **unique** global optimum among all constant-$|\mathbf{P}|$ heliconical states.

4. **Macroscopic pitch without fine-tuning ($0 < |\tilde{e}_3| \ll 1$, $\mu_\perp < 0$):** As $\tilde{e}_3 \to 0$, $\tilde{P}_0^* = 1 + O(\tilde{e}_3^2)$, $\theta^* = \arctan[(k_2 + 1)^{-1/4}] + O(\tilde{e}_3^2) = O(1)$, $\tilde{f}_{N_{PT}} = -\frac{1}{4} - \frac{\tilde{e}_3^2}{2 K_{\text{eff}}(1)} + O(\tilde{e}_3^4) < \tilde{f}_{N_{bF}} = -\frac{1}{4}$, and
   $$\frac{p^*}{\xi_P} = \frac{2\pi}{|\tilde{q}^*|} \propto \frac{1}{|\tilde{e}_3|} \to \infty.$$
   Meanwhile, any 1D splay-bend ($N_{SB}$) domain-wall array reversing $P_x$ across walls of finite tension $\sigma_w > 0$ incurs wall energy $2\sigma_w/L$ while gaining at most $O(|e_3|^2)$ locally (for small $\Delta\theta$ and $K_{11}=K_{33}$, $\Delta f_{N_{SB}} \sim \frac{1}{2}K_{33}(4\theta_0/L)^2 - (4 e_3 P_0\theta_0 - 2\sigma_w)/L > 0$ until $|e_3| P_0 \gtrsim \sigma_w/\pi$). Thus wall-free $N_{PT}$ strictly beats wall-bearing $N_{SB}$ throughout the entire weak-$|e_3|$ macroscopic-pitch regime **even for $K_{11} \le 2 K_{22}$**.

5. **Near-$T_c$ limit check (comparison with Shamid–Dhakal–Selinger 2013):** Setting $\mu_\perp = e_3^2/K_{33} - \delta\mu$ ($\delta\mu \to 0^+$) gives $P_0^* = K_{33}^2\delta\mu/(3\sqrt{\kappa_2 K_{22}}\,e_3^2)$, $q^* = \sqrt{\delta\mu/(3\kappa_2)}$, $\theta^* = K_{33}\sqrt{\delta\mu/(3K_{22}e_3^2)}$, and $f_{N_{PT}}^* = -K_{33}^4\delta\mu^3/(54 K_{22} e_3^4 \kappa_2)$ (numerically verified at $\delta\mu=10^{-4}$: ratio to $-\delta\mu^3/54$ is `1.00006667`; Shamid et al. PRE **87**, 052503 (2013) Eq. (25) prints $1/64$, off by $32/27$, and Eq. (29) prints $1/32$ instead of $1/27$, with the matching mismatch $a q/(\lambda p/K_3) = 1/\sqrt{3}$ in their Eq. (24), leaving the exact stability ratio $f_{N_{PT}}^*/f_{N_{SB}}^* = K_{11}/(2K_{22})$ unchanged, i.e., $K_{11} > 2K_{22}$ in their electrostatics-free ansatz).

6. **Pointwise Cauchy–Schwarz lower bound as $r_3 \equiv \kappa_2 P_s^2 / K_{33} \to 0$:** For any 3D field with $|\mathbf{P}| = P_s$, $\mathbf{P}\perp\mathbf{n}$, and $e_1 = 0$, completing the square gives $f \ge V(P_s) - e_3^2 P_s^2 / (2 K_{33})$. $N_{PT}$ achieves the fraction $[1 + 2r_3 + 2\sqrt{r_3(r_2+r_3)}]^{-1} \to 1$ as $r_3 \to 0$ (e.g., $81.9\%$ at $r_3 = 0.01, r_2 = 1$).

### 3.4 Construction 2: Longitudinal $\mathbf{P}\parallel\mathbf{n}\perp\mathbf{q}$ via $K_{22}^{\text{eff}} < 0 + C_2|\nabla^2\mathbf{n}|^2$

If a separate mechanism renders $K_{22}^{\text{eff}} < 0$ (with $K_{33} > 0$, stabilized by $+\frac{1}{2}C_2|\nabla^2\mathbf{n}|^2$, $C_2 > 0$), optimizing $f(s, q) = \frac{1}{2}(K_{22}^{\text{eff}}s^2 + K_{33}s(1-s))q^2 + \frac{1}{2}C_2 s q^4$ yields $q^{*2}(s) = -(K_{22}^{\text{eff}}s + K_{33}(1-s))/(2C_2)$ and $f^*(s) = -s(K_{22}^{\text{eff}}s + K_{33}(1-s))^2/(8C_2)$, which is **uniquely minimized at $s = 1$ ($\theta^* = \pi/2$, transverse $\mathbf{P}\parallel\mathbf{n}\perp\mathbf{q}$)** with $q^* = \sqrt{-K_{22}^{\text{eff}}/(2C_2)}$, $f^* = -(K_{22}^{\text{eff}})^2/(8C_2)$. Verified 3D linearly stable in `qtensor_check.py` for $K_1=K_3=C_2=1, K_{22}^{\text{eff}}=-0.04$ ($q^*=0.141421, p^*=44.429, f^*=-2.0\times 10^{-4}$, Goldstone $2.71\times 10^{-20}$, min nonzero eigenvalue $-1.59\times 10^{-20}$, $\lambda(0, 0.01q^*) = 8.000\times 10^{-8}$). Note: Theorem 1 proves standard positive-elasticity polar/flexoelectric/electrostatic terms do *not* yield $K_{22}^{\text{eff}} < 0$.

---

## 4. Full 3D Bloch–Floquet Linear Stability (`stability_bloch.py`)

Expressing perturbations in the right-handed co-rotating frame $(\eta_b, \eta_c, p_n, p_b, p_c)$ with Bloch wavevector $\mathbf{k} = (k_\perp, 0, k_z)$ (WLOG by continuous screw symmetry) and Fourier harmonics $m \in [-M, M]$ on an alias-free extended basis ($M_{\text{ext}} = M+4$, $M_{\text{el}} = M+8$), we eliminate $\delta\phi$ exactly via Schur complement of the anisotropic screened Poisson matrix $A = -\nabla\cdot[(\mathbf{I}+\eta_\epsilon\mathbf{n}_0\mathbf{n}_0)\nabla] + \Lambda_D^{-2}$.

**Independent finite-difference validation** (raw lab-frame 2D supercell, 4th-order central difference, `eta_eps = 2.0, e1 = 0` and `eta_eps = 5.0, e1 = 0.3`):
- C1 (`eta_eps=2.0, e1=0.0`): $|d_1 F| = 0.00\times 10^{0}$, $d^2 F_{\text{FD}} = 44.8232554700$, $d^2 F_{\text{Bloch}} = 44.8232554710$, **rel. err. $= 2.23\times 10^{-11}$**.
- C2 (`eta_eps=5.0, e1=0.3`): $|d_1 F| = 0.00\times 10^{0}$, $d^2 F_{\text{FD}} = 43.9774597444$, $d^2 F_{\text{Bloch}} = 43.9774597533$, **rel. err. $= 2.02\times 10^{-10}$**.

### 4.1 Stability Across 8 Parameter Cases ($M = 16$, sweep $(k_\perp/q, k_z/q) \in \{0\}\cup[10^{-2}, 31.6]$ plus BZ grid and BZ-folded $(50q, 0)$ at $M=12$)

| Case | Key parameters ($\nu=1, \kappa_2=1$) | $P_0^*$ | $\theta^*$ (deg) | $p^*/\xi_P$ | $f_{N_{PT}} - f_{\text{unif}}$ | $\lambda_{\min}(0,0)$ | $\lambda(0,q)$ (BZ copy) | $\lambda(50q,0)$ (folded, $M=12$) | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| C1 (primary) | $K_i=1, \mu_\perp=-1, \mu_\parallel=1, e_3=0.05, \epsilon_\perp=1, \eta_\epsilon=2, \Lambda_D=\infty$ | 1.000063 | 40.061 | 360.791 | $-2.145\times 10^{-4}$ | $-1.57\times 10^{-16}$ | $1.49\times 10^{-17}$ | $0.3754$ | STABLE |
| C2 ($e_1,\eta_\epsilon,\Lambda_D$) | C1 with $e_1=0.3, \eta_\epsilon=5, \Lambda_D=10$ | 1.000063 | 40.061 | 360.791 | $-2.145\times 10^{-4}$ | $-1.91\times 10^{-17}$ | $-1.19\times 10^{-16}$ | $0.3644$ | STABLE |
| C3 (no elec.) | C1 with $\epsilon_\perp=\infty$ | 1.000063 | 40.061 | 360.791 | $-2.145\times 10^{-4}$ | $1.48\times 10^{-16}$ | $-2.65\times 10^{-16}$ | $0.3623$ | STABLE |
| C4 (aniso. $K,\eta_\epsilon<0$) | $K=(2,1,1.5), \mu=(-1,0.5), \kappa=(1.5,1), e=(0.2,0.2), \epsilon_\perp=0.5, \eta_\epsilon=-0.5$ | 1.001099 | 40.068 | 97.970 | $-3.162\times 10^{-3}$ | $-6.85\times 10^{-16}$ | $-8.60\times 10^{-16}$ | $5.1583$ | STABLE |
| C5 (small $r_3$) | $K_i=10, e=(0.2,0.1), \epsilon_\perp=1, \eta_\epsilon=2, \Lambda_D=\infty$ | 1.000187 | 28.773 | 493.924 | $-2.684\times 10^{-4}$ | $1.47\times 10^{-16}$ | $-4.59\times 10^{-17}$ | $0.2073$ | STABLE |
| C6 (near $T_c$) | $K=(3,1,1), \mu=(0.95,2), e_3=1, \epsilon_\perp=1, \Lambda_D=\infty$ | 0.016950 | 7.417 | 49.089 | $-2.374\times 10^{-6}$ | $-2.09\times 10^{-16}$ | $-1.71\times 10^{-16}$ | $20.1765$ | STABLE |
| C7 ($K_1<2K_2$) | $K=(1,1.5,1), \mu_\perp=-1, e_3=0.05, \epsilon_\perp=1, \Lambda_D=\infty$ | 1.000064 | 38.495 | 377.257 | $-2.029\times 10^{-4}$ | $2.92\times 10^{-16}$ | $9.29\times 10^{-17}$ | $0.3461$ | STABLE |
| C8 (ultra-macro.) | C1 with $e_3=0.01, \eta_\epsilon=0$ | 1.000003 | 40.060 | 1803.905 | $-8.579\times 10^{-6}$ | $4.30\times 10^{-17}$ | $-4.68\times 10^{-17}$ | $0.0150$ | STABLE |

*(Note: $\lambda(0, q) \approx 0$ is the exact Brillouin-zone shifted copy of the $(0,0)$ phase-shift Goldstone mode; the lowest non-Goldstone mode at $(0,0)$ is strictly positive in every case, e.g., $1.4719\times 10^{-4}$ for C1 and $5.8883\times 10^{-6}$ for C8.)*

### 4.2 Fourier Cutoff Convergence Table (Case C1, lowest mode at $(k_\perp/q, k_z/q) = (0, 1)$ and $(1.0, 0.5)$)

| $M$ | $\lambda_0(0, q)$ (Goldstone BZ copy) | $\lambda_0(q, 0.5q)$ |
|---:|---:|---:|
| 4 | $-1.796424532228\times 10^{-18}$ | $1.587140166026\times 10^{-4}$ |
| 8 | $-2.791973130313\times 10^{-16}$ | $1.587129975171\times 10^{-4}$ |
| 12 | $-1.761829859899\times 10^{-16}$ | $1.587129975167\times 10^{-4}$ |
| 16 | $1.488861575117\times 10^{-17}$ | $1.587129975168\times 10^{-4}$ |
| 24 | $1.431132386893\times 10^{-16}$ | $1.587129975169\times 10^{-4}$ |
| 32 | $5.932529595342\times 10^{-17}$ | $1.587129975166\times 10^{-4}$ |

Converged to 13 significant digits by $M = 8$ (verified through $M = 32$ across all 8 cases).

### 4.3 Hydrodynamic Dispersion, Splay-Flexoelectric Boundary $e_{1,c}$, and Pitch Scaling

**Long-wavelength Lubensky–de Gennes dispersion (C1, `dealiased_2d_and_hydro.py`):**
- Along $\hat{\mathbf{z}}$ ($k_z/q = 0.002, 0.005, 0.010, 0.020, 0.040$): $B_{\text{eff}} = 2\lambda_0|u_G|^2/k_z^2 = 1.37265935, 1.37266002, 1.37265997, 1.37266006, 1.37266028$ (exact $k_z^2$ scaling; $B_{\text{sm}} = q^2 B_{\text{eff}}$).
- Transverse ($k_\perp/q = 0.010, 0.020, 0.040, 0.080, 0.160$): $K_{\text{sm}} = 2\lambda_0|u_G|^2 q^2/k_\perp^4 = 1.07780, 1.07797, 1.07715, 1.07381, 1.06060$ (exact $k_\perp^4$ scaling, yielding penetration length $\lambda_{\text{sm}} = \sqrt{K_{\text{sm}}/B_{\text{sm}}} = 50.882\,\xi_P = 0.1410\,p^*$).

**Splay-flexoelectricity stability boundary $e_{1,c}$ (around C1, dense grid incl. $(10q,10q)$, $M=12$, cross-checked at $M=16$):**
- No electrostatics ($\epsilon_\perp=\infty$): $e_{1,c} = 1.412396$.
- Screened ($\epsilon_\perp=1, \Lambda_D=10$): $e_{1,c} = 1.413150$.
- Unscreened ($\epsilon_\perp=1, \Lambda_D=\infty$): $e_{1,c} = 1.413158$.
- Unscreened strong electrostatics ($\epsilon_\perp=0.1, \Lambda_D=\infty$): $e_{1,c} = 1.413213$.
*Physical explanation:* All four thresholds sit tightly near $\sqrt{K_{11}(\mu_\parallel - \mu_\perp)} = \sqrt{2} = 1.41421$ because a charge-neutral director tilt perturbation ($\delta\mathbf{P} = \mathbf{0}$, $\eta_b, \eta_c \neq 0$) still produces $\delta(\mathbf{P}\cdot\mathbf{n}) = P_0\eta_b$ and $\nabla\cdot\delta\mathbf{n} \neq 0$, completely bypassing electrostatics! At $e_1 = 1.45 > e_{1,c}$ ($M=16$, `dealiased_2d_and_hydro.py`), the most unstable Bloch mode on the checked grid is $\lambda_0 = -2.786\times 10^{-3}$ at $(k_\perp/q, k_z/q) = (20, 15)$ with component weights $[\eta_b, \eta_c, p_n, p_b, p_c] = [0.0492, 0.9384, 0.0122, 0.0, 0.0002]$.

**Macroscopic pitch scaling $p^*(e_3)$ and physical units (C1):**
| $\tilde{e}_3$ | 0.20 | 0.10 | 0.05 | 0.02 | 0.01 | 0.005 | 0.001 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $p^*/\xi_P$ | 90.24 | 180.41 | 360.79 | 901.96 | 1803.90 | 3607.81 | 18039.02 |
| $\tilde{e}_3\,p^*/\xi_P$ | 18.0473 | 18.0411 | 18.0395 | 18.0391 | 18.0390 | 18.0390 | 18.0390 |
| $\theta^*$ (deg) | 40.067 | 40.062 | 40.061 | 40.060 | 40.060 | 40.060 | 40.060 |

*Illustrative physical units:* For $K = 5.0\text{ pN}$, $P_s = 0.01\text{ C/m}^2$, $\xi_P = 2.0\text{ nm}$ ($\implies |\mu_\perp| = 1.25\times 10^{10}\text{ J}\cdot\text{m/C}^2$, $\sqrt{K_0|\mu_\perp|} = 0.250\text{ V}$, $\tilde{\epsilon}_\perp = 5.53$ at $\epsilon_r = 50$): $\tilde{e}_3 = 0.005$ gives $e_3 = 1.25\text{ mV}$ (bare bend flexoelectric coefficient $e_3/|\mu_\perp| = 0.1\text{ pC/m}$), pitch **$p^* = 7.22\,\mu\text{m}$**, and $\theta^* = 40.1^\circ$; $\tilde{e}_3 = 0.05$ gives $e_3/|\mu_\perp| = 1.0\text{ pC/m}$ and **$p^* = 0.72\,\mu\text{m}$**.

---

## 5. Full Nonlinear 1D/2D Competitors, Aliasing Control, and Size Independence

### 5.1 Spectral Gradient Validation and Nyquist Aliasing Control
In `nonlinear_competitors.py`, exact analytical FFT gradients (including screened electrostatics via envelope theorem and exact $d/dL_a$) pass 2D finite-difference checks to `rel_err = 5.57e-11`. Crucially, initial tests on **even** grids exposed a textbook spectral Nyquist nullspace artifact: $P_z(z_j) = (-1)^j P_0$ yields $\text{Re}[i k_{\text{Nyq}} \hat{P}_z] = 0$ identically, allowing sawtooth grid states to mimic $\nabla\cdot\mathbf{P} = 0$ and beat $N_{PT}$. We eliminate this completely by (i) using **odd** grids ($N_z = 17\text{–}257$, $N_{2D} = 25^2\text{–}49^2$), (ii) performing **2× zero-padded spectral upsampling** verification (`f_up2x`) on every returned candidate, and (iii) running **strictly dealiased 2D optimization** (`dealiased_2d_and_hydro.py`) where fields are parameterized directly by Fourier modes $|m_a| \le K_{\text{cut}}$ on oversampled grids ($N_{\text{grid}} = 4 K_{\text{cut}} + 1$).

### 5.2 1D Competitors & Grid Convergence (`nonlinear_competitors.py`, primary $e_3 = 0.05, \eta_\epsilon = 0, f_{N_{PT}} = -0.2502144700$)
- **`NPT_1D`** ($N_z = 65$): $f = -0.2502144700$, $f_{\text{up2x}} = -0.2502144700$, $f - f_{N_{PT}} = +5.55\times 10^{-17}$, $L = 360.791$.
- **`NSB_1D_planar`** (variation along $z$, multi-start sinusoidal & $\tanh$ walls): $f = -0.2499724367$ ($f_{\text{up2x}} = -0.241345$), $\Delta f = +2.420\times 10^{-4}$, $L = 3607.909$ (upper bound $10 p^*$, walls pushed apart).
- **`NS_1D_along_x`** (splay along $x$): $f = -0.2498353188$ ($f_{\text{up2x}} = -0.227085$), $\Delta f = +3.792\times 10^{-4}$, $L = 3607.909$.
- **`rand_3D_1D_z`** (5 random 3D starts): best $f = -0.2501402521$ ($f_{\text{up2x}} = -0.211375$), $\Delta f = +7.422\times 10^{-5}$.

**1D Grid Convergence Table (odd $N_z$, including sharp-wall $N_{SB}$ at $e_3 = 0.8$ where $f_{N_{PT}} = -0.3051517$):**

| $N_z$ | $e_3=0.05$: $|f_{N_{PT}} - f_{\text{ex}}|$ | $e_3=0.8$: $|f_{N_{PT}} - f_{\text{ex}}|$ | $e_3=0.8$: $f_{N_{SB}}$ | $e_3=0.8$: $f_{N_{SB},\text{up2x}}$ |
|---:|---:|---:|---:|---:|
| 17 | $5.55\times 10^{-17}$ | $0.00\times 10^{0}$ | $-0.249840$ | $-0.216839$ |
| 33 | $5.55\times 10^{-17}$ | $0.00\times 10^{0}$ | $-0.249352$ | $-0.233045$ |
| 65 | $5.55\times 10^{-17}$ | $0.00\times 10^{0}$ | $-0.247877$ | $-0.242475$ |
| 129 | $5.55\times 10^{-17}$ | $0.00\times 10^{0}$ | $-0.246576$ | $-0.246326$ |
| 257 | $5.55\times 10^{-17}$ | $5.55\times 10^{-17}$ | $-0.2465021$ | $-0.2465020$ |

**Wall-free $N_{PT}$ vs. wall-bearing $N_{SB}$ crossover ($K_2 = K_3 = \kappa_1 = \kappa_2 = \epsilon_\perp = 1, \mu_\perp = -1, \Lambda_D = \infty$):** Across all 20 runs with $K_1 \in \{1.0, 3.0\}$ and $e_3 \in [0.05, 2.00]$, $N_{PT}$ strictly beats $N_{SB}$ in every single case: $N_{SB}$ cannot even drop below uniform $N_{bF}$ ($-0.25$) until $e_3 > 1.0$, and at $e_3 = 2.0$ still loses by $\Delta f = +0.1028$ ($K_1 = 1$) and $+0.1539$ ($K_1 = 3$).

### 5.3 Strictly Dealiased 2D Periodic Competitors (`dealiased_2d_and_hydro.py`)
All **36 runs** across $e_3 \in \{0.05, 0.2\}$, planes $(x,z)$ and $(x,y)$, cutoffs $K_{\text{cut}} = 6, 8, 12$ ($N_{\text{grid}} = 25^2, 33^2, 49^2$), and seeds (`checkerboard`, `polar_blue_cand`, `perturbed_NPT`, `random_2D`) satisfy `f ≈ f_up2x` (agreeing to $10^{-6}\text{–}10^{-9}$) and **never** beat $N_{PT}$:
- $e_3 = 0.05, K_{\text{cut}} = 8, N = 33^2$: `xz perturbed_NPT` relaxes straight to $N_{PT}$ ($dF = +2.61\times 10^{-10}, L_z = 360.5$); next-best 2D seed `xz polar_blue_cand` loses by $+1.356\times 10^{-3}$; `xy` best loses by $+2.665\times 10^{-3}$.
- $e_3 = 0.2, K_{\text{cut}} = 6, 8, 12$ ($N = 25^2, 33^2, 49^2$): `xz perturbed_NPT` relaxes to $N_{PT}$ ($dF = +1.58\times 10^{-14}$ at $K=6$, $+8.94\times 10^{-15}$ at $K=8$); `xz polar_blue_cand` loses by $+3.976\times 10^{-3}$ ($K=6$), $+3.062\times 10^{-3}$ ($K=8$), $+1.863\times 10^{-3}$ ($K=12$, box pushed to upper bound $L = 4p^* = 360.9$); `xy` best loses by $+3.655\times 10^{-3}$ at $K=12$.
- Refined non-truncated odd-grid check at $N = 49^2$ (`xz perturbed_NPT`, $e_3 = 0.05$): $f = f_{\text{up2x}} = -0.2502144665$, $dF = +3.555\times 10^{-9}$. *(Note: all 34 non-$N_{PT}$ dealiased 2D runs terminated at `maxiter=400`, with `e3=0.2 xz polar_blue_cand` reaching the box upper bound $4p^*$ as $K_{\text{cut}}$ increased while still $+1.863\times 10^{-3}$ above $N_{PT}$. Raw non-dealiased `e3=0.2, N=25^2` produced sawtooth aliasing with $f_{\text{up2x}} = +0.092, +0.116 \gg f_{N_{PT}}$, completely eliminated by dealiasing.)*

### 5.4 System-Size Independence Test (`nonlinear_competitors.py`, fixed $L_z$, unrestricted 1D fields)

| $L_z/p^*$ | $N_z$ | Winding $m$ | Fitted $p/p^*$ | $f - f_{N_{PT}}$ | $\|g\|_\infty$ |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 65 | 1 | 1.0000 | $2.31\times 10^{-13}$ | $2.51\times 10^{-7}$ |
| 2.0 | 65 | 2 | 1.0000 | $1.09\times 10^{-10}$ | $1.55\times 10^{-6}$ |
| 3.0 | 97 | 3 | 1.0000 | $5.71\times 10^{-10}$ | $5.08\times 10^{-6}$ |
| 4.0 | 129 | 4 | 1.0000 | $8.67\times 10^{-10}$ | $7.79\times 10^{-6}$ |
| 2.5 | 97 | 2 | 1.2500 | $8.38\times 10^{-6}$ | $4.98\times 10^{-6}$ |
| 5.5 | 193 | 6 | 0.9167 | $1.72\times 10^{-6}$ | $5.15\times 10^{-6}$ |
| 10.3 | 353 | 10 | 1.0300 | $1.78\times 10^{-7}$ | $3.24\times 10^{-6}$ |

The integer winding selects $m = \operatorname{round}(L_z/p^*)$ and the fitted pitch converges directly to the bulk material pitch $p^* = 360.791\,\xi_P$ as $L_z \to \infty$ (strain $|p/p^* - 1| = O(p^*/L_z) \to 0$, excess energy $O((p^*/L_z)^2) \to 0$).

---

## 6. Full 5-Component Landau–de Gennes $(Q_{ij}, \mathbf{P}, \phi)$ Verification (`qtensor_check.py`)

Relaxing the hard $|\mathbf{n}| = 1$ constraint completely and permitting arbitrary biaxiality $B_Q$ and uniaxial order $S(\mathbf{r})$ variation, we test the **unconditionally globally coercive, one-constant gradient** Landau–de Gennes–Polar energy ($L_2 = L_{31} = 0$, $A = -1, B = -1, C = 1, L_1 = 1, \mu = -0.6, g_1 = +1.0, \nu = 1, \kappa = 1, \gamma = -0.08, \epsilon = 1, \Lambda_D = \infty$):
$$f_{QP} = \frac{A}{2}\operatorname{Tr}(Q^2) + \frac{B}{3}\operatorname{Tr}(Q^3) + \frac{C}{4}(\operatorname{Tr}Q^2)^2 + \frac{L_1}{2}|\nabla Q|^2 + \frac{\mu}{2}|\mathbf{P}|^2 + \frac{g_1}{2}\mathbf{P}\cdot Q\mathbf{P} + \frac{\nu}{4}|\mathbf{P}|^4 + \frac{\kappa}{2}|\nabla\mathbf{P}|^2 - \gamma\mathbf{P}\cdot(\nabla\cdot Q) + \frac{1}{2\epsilon}\rho_b\psi.$$
Here $g_1 > 0$ drives transverse polar ordering ($\mathbf{P}\perp\mathbf{n}$) with induced local biaxiality $B_Q < 0$ (principal axis $\hat{\mathbf{c}}$ slightly favored over $\hat{\mathbf{b}}\parallel\mathbf{P}$). Note $P_i\partial_j Q_{ij} = -q\sin\theta\cos\theta(S + B_Q)\hat{b}_i P_i$ on the helicoidal biaxial ansatz.

- **Uniform vs. helicoidal $N_{PT}$:** $f_N = f_{N_F} = -0.4375000000$; $f_{N_{bF}} = -0.8021398117$ ($S=1.56830, B_Q=-0.18653, P_0=1.14424$); **helicoidal $N_{PT}$:** $f = -0.8026420031$ ($\Delta f = -5.022\times 10^{-4}$), $S = 1.56876$, $B_Q = -0.18607$, $\theta^* = 34.172^\circ$, $P_0^* = 1.14432$, $q^* = 0.017089$, **$p^* = 367.67$**.
- **Full 8-component (5 $Q$ + 3 $\mathbf{P}$ + $\phi$) lab-frame FD vs. Bloch check:** $|d_1| = 0.00$, $d^2 F_{\text{FD}} = 59.1218785031$, $d^2 F_{\text{Bloch}} = 59.1218784738$, **rel. err. $= 4.94\times 10^{-10}$**.
- **Full 8-component 3D Bloch–Floquet stability:** $\lambda_0(0,0) = 1.34\times 10^{-9}$ (optimizer polish tolerance), next three at $(0,0)$ are $1.266\times 10^{-4}, 1.266\times 10^{-4}, 3.078\times 10^{-4}$; $\lambda(0, 0.01q^*) = 1.394\times 10^{-8}$; BZ-folded $\lambda(50q^*, 0) = 0.3607$ ($M=12$); **all** modes across the $(k_\perp, k_z)$ sweep $\ge 0$, converging to 10+ digits by $M = 8$ ($\lambda_0(q, 0.5q)$: $M=4$: $1.571588\times 10^{-4}$; $M=8$: $1.569649\times 10^{-4}$; $M=12, 16, 20$: $1.569649\times 10^{-4}$).
- **Unrestricted 8-component 1D periodic minimization (grid convergence):** $N_z = 16, 32, 64, 128$ all return $f = -0.8026420031$ ($|f - f_{\text{ans}}| \le 2.22\times 10^{-16}$, $L = 367.671$, $\max|P_z| \le 6.94\times 10^{-18}$). On odd $N_z = 65$ (`dealiased_2d_and_hydro.py`): $N_{SB}$ along $z$ gives $f = -0.802087$ ($f_{\text{up2x}} = -0.787306$, $\Delta f = +5.554\times 10^{-4}$, $L = 2941.37 = 8p^*$); $N_S$ along $x$ gives $f = -0.802037$ ($f_{\text{up2x}} = -0.773492$, $\Delta f = +6.050\times 10^{-4}$, $L = 2941.37$).
- **Macroscopic pitch scaling $p^*(\gamma)$:** $\gamma = -0.16 \to 183.27$ ($\theta = 34.16^\circ$); $-0.08 \to 367.67$ ($34.17^\circ$); $-0.04 \to 735.91$ ($34.18^\circ$); $-0.02 \to 1472.09$ ($34.18^\circ$)—exact $p^* \propto 1/|\gamma|$ at constant $O(1)$ $S, B_Q, P_0, \theta^*$.

---

## 7. Literature Triage (Only Opened Sources Cited)

- **Pleiner & Brand**, *Liquids* **6**, 38 (27 Nov 2026), `liquids-06-00038.pdf`: distinguishes macroscopic vs. nanoscale PTN/TBN and leaves macroscopic bulk $N_{PT}$ open. (Note: Sec. 3 remarks that $(\mathbf{P}\cdot\mathbf{n})^2$ precludes linear bend/twist in ferroelectric nematics; in the orthogonal $\mathbf{P}\perp\mathbf{n}$ polar biaxial branch $N_{bF}$, linear bend $-e_3\mathbf{P}\cdot\mathbf{B}$ remains symmetry-allowed and satisfies $\mathbf{P}\cdot\mathbf{n}=0$.)
- **Kats**, *Liquids* **6**, 34 (26 Oct 2026), `liquids-06-00034.pdf`: finite-$q_0$ condensation of a short-range polar mode for *nanoscale* $N_{PT}$ ($\sim 10$ nm), not macroscopic continuum pitch.
- **Kumari et al.**, *Science* **383**, 1364 (2024), arXiv:2401.09675; **Lavrentovich et al.**, *Nat. Commun.* **16**, 6516 (2025), arXiv:2502.03747; **Paik & Selinger**, *Phys. Rev. E* **112**, 045403 (2025), arXiv:2507.03235: finite-sample Khachaturyan transverse twists in $N_F$ slabs/cylinders whose pitch depends on sample radius $R$ or thickness $L$.
- **Karcz et al.**, *Science* **384**, 1096 (2024), arXiv:2311.18552: experimental bulk heliconical $N_{TBF}$ with visible-wavelength pitch and **oblique** polarization ($P_z \neq 0$).
- **Paik & Selinger**, *Phys. Rev. E* **111**, L053402 (2025), arXiv:2408.10347; **Paik & Selinger**, arXiv:2611.16035 (Nov 2026); **Medle Rupnik et al.**, *Adv. Sci.* **12** (2025), arXiv:2411.06915; **Rosseto & Selinger**, *Phys. Rev. E* **101**, 052707 (2020), arXiv:2003.12893: splay/antiferroelectric $N_{AF}$/$N_S$ modulations (not transverse polar twist).
- **Shamid, Dhakal & Selinger**, *Phys. Rev. E* **87**, 052503 (2013), arXiv:1302.5948; **Shamid, Allender & Selinger**, arXiv:1405.5584 (2014); **Čopič & Mertelj**, *Phys. Rev. E* **101**, 022704 (2020), arXiv:1910.01424; **Kats & Lebedev**, *JETP Lett.* **100**, 110 (2014), arXiv:1406.4588: $N_{TB}$, polar blue phase, and $Q$-tensor models for $\mu_\perp > 0$ near $T_c$ (no electrostatics, no deep-$N_{bF}$ weak-$e_3$ macroscopic-pitch regime, no 3D Bloch analysis).

---

## 8. Scope, Limitations, and What Remains Open

- **Global 3D non-perturbative competitors:** We prove local 3D Bloch–Floquet stability across all $(k_\perp, k_z)$ and exclude 1D competitors and smooth dealiased 2D periodic textures up to $K_{\text{cut}} = 12$ ($49^2$ grid), plus establish the asymptotic Cauchy–Schwarz bound as $r_3 \to 0$. We do **not** have a rigorous global proof excluding defect-bearing 3D polar blue phases or exotic 3D textures at finite $r_3 = \kappa_2 P_s^2/K_{33} \gtrsim 1$ (nor did we run 3D nonlinear optimization of the $(Q_{ij}, \mathbf{P}, \phi)$ model or the $\nu_a = 20$ point).
- **Thermal fluctuations:** Our analysis is mean-field continuum theory; soft Goldstone modes (and coupling to $q$-ring/director fluctuations à la Kats & Lebedev 2014) can turn the $N$–$N_{PT}$ transition weakly first order.
- **Physical realization:** Achieving the construction in a real achiral fluid requires synthesizing a thermotropic transverse-polar biaxial nematic ($N_{bF}$, $\mu_\perp < 0$, $\mu_\parallel > \mu_\perp$) with weak bend flexoelectric coupling ($e_3/|\mu_\perp| \sim 0.1\text{–}1\text{ pC/m}$), $|e_1| < \sqrt{K_{11}(\mu_\parallel-\mu_\perp)}$, and suppressed smectic layering. Conversely, for longitudinal-$N_F$ fluids ($\mathbf{P}\parallel\mathbf{n}$, $\mu_\parallel < \mu_\perp$), realizing a bulk material-set transverse twist remains open and requires a mechanism outside standard second-order positive-elasticity theory (e.g., driving $K_{22}^{\text{eff}} < 0$ or spontaneous molecular chiral symmetry breaking).

---

## 9. Reproduction Commands

All scripts run single-threaded in `submission/PC-007936/` (~6 min total):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 submission/PC-007936/verify_theory.py           # -> verify_theory_summary.json (~65s)
python3 submission/PC-007936/stability_bloch.py         # -> stability_bloch_results.json (~165s)
python3 submission/PC-007936/qtensor_check.py           # -> qtensor_check_results.json (~65s)
python3 submission/PC-007936/nonlinear_competitors.py   # -> nonlinear_competitors_results.json (~145s)
python3 submission/PC-007936/dealiased_2d_and_hydro.py  # -> dealiased_2d_and_hydro_results.json (~95s)
```

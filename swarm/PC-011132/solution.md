# Thermopower of a Landau-Quantized Spin-Charge-Separated 2D Insulator (Hole-Doped Monolayer $\mathrm{WTe_2}$)

## Executive Summary & Main Verdict

We formulate and solve the controlled Gaussian/RPA linear-response thermoelectric theory of a two-dimensional, charge-gapped, spin-charge-separated insulator in which localized/activated charged bosonic holons ($h$) are coupled via a dynamical emergent $U(1)$ gauge field $a_\mu$ to a Landau-quantized neutral fermionic spinon band ($\tilde f$), and apply it quantitatively to hole-doped monolayer $1T'\text{-WTe}_2$ using parameters from Tang et al. (*Commun. Phys.* **8**, 205 (2025), arXiv:2405.09665v3) and Wang et al. (*Nature* **589**, 225 (2021), arXiv:2010.05383), addressing the open problem posed in Wu et al. (*Nature* **635**, 301–310 (2024), arXiv:2411.09496).

**Main results:**
1. **Exact $2\times 2$ tensor Ioffe–Larkin thermoelectric composition rule (Sec. 1).** Under the gauge constraint $\mathbf{j}_{\tilde f}=\mathbf{j}_h=\mathbf{j}$ (equivalently $\mathbf{j}_f=-\mathbf{j}_h$ in the electron-spinon slave-boson convention), local magnetostatic equilibrium $M_h(B-b)=M_f(b)=M_{\mathrm{phys}}$ for magnetization-current subtraction, and equilibrated metallic contacts ($\mu_{\mathrm{lead}} = \mu_h^{\mathrm{ec}} + \mu_f^{\mathrm{ec}}$), the physical response tensors satisfy
   $$\hat\rho = \hat\rho_h(B-b) + \hat\rho_f(b), \qquad \hat\alpha = \hat\sigma\!\left(\hat\rho_h\hat\alpha_h + \hat\rho_f\hat\alpha_f\right), \qquad \hat\alpha' = \left(\hat\alpha_h'\hat\rho_h + \hat\alpha_f'\hat\rho_f\right)\hat\sigma,$$
   $$\hat S = \hat\rho\hat\alpha = \hat S_h(B-b) + \hat S_f(b), \qquad \hat\kappa = \hat\kappa_h(B-b) + \hat\kappa_f(b), \qquad \hat\Pi(B) = T\hat S^T(-B),$$
   verified to machine precision ($\le 7.1\times 10^{-15}$) for general non-symmetric anisotropic $2\times 2$ tensors (crucial for orthorhombic $1T'\text{-WTe}_2$). In particular, **there is no $\rho_h/\rho_f$ amplification of $\hat S_f$** in open circuit: even when $R_h > 100\,\mathrm{M}\Omega \gg \rho_f \sim \mathrm{k}\Omega$, $\hat S_f$ enters with unit weight, while the short-circuit thermoelectric current receives $\hat\alpha \approx \hat\alpha_h + \hat\sigma_h\hat S_f$.
2. **Exact Kelvin–Maxwell gauge-stiffness correction (Sec. 2).** When the emergent field $b(n,T,B)$ adjusts self-consistently to minimize $f(n,T,B,b) = f_f(n,T,B,b) + f_h(n,T,B-b)$, the thermodynamic Kelvin thermopower acquires an extra gauge-stiffness term:
   $$S_{xx}^K = S_{h,xx}^K|_{B-b} + S_{f,xx}^K|_{b} + \frac{1}{e}\frac{\partial^2 f}{\partial b^2}\left(\frac{\partial b}{\partial T}\right)_{n,B}\left(\frac{\partial b}{\partial n}\right)_{T,B},$$
   which is $O(1)$ in the crossover regime $T\sim \omega_c^f$ (accounting for $-55.5\%$ to $+138.8\%$ of $S_{xx}^K$ in benchmark tests, reversing the sign of $S_{xx}^K$ at $T=3\,\mathrm{K}, B=5\,\mathrm{T}, \alpha_{\mathrm{GC}}=0.4$).
3. **Exact Landau-quantized spinon thermopower, phase, and sign-reversal diagram (Sec. 3–4).** Using the exact constant-$\Gamma$ Kubo–Bastin–Středa kernel (with analytical UV tail subtraction) cross-checked against Ando–Uemura–Matsumoto SCBA, we find that for a single-band 2D parabolic hole-spinon gas:
   - Contrary to naive $\alpha_{xx}$-only cartoons, the **positive Hall–entropy term** $\sigma_{xy}^f\alpha_{xy}^f / [(\sigma_{xx}^f)^2+(\sigma_{xy}^f)^2] \to s_f/(en_f) > 0$ plus the positive Drude slope keep $S_{xx}^f > 0$ across almost the entire $(\omega_c^f\tau_f, k_B T/\hbar\omega_c^f)$ plane.
   - Pure spinon $S_{xx}^f$ reverses sign only in a narrow intermediate-$\omega_c\tau$, low-$T/\hbar\omega_c$ window ($\omega_c\tau \gtrsim 2.5\text{--}5$, $k_B T/\hbar\omega_c \lesssim 0.05$), with tiny negative excursions ($\ge -0.0034\,k_B/e \approx -0.29\,\mu\mathrm{V/K}$ at $\nu_s=5.5$ in Lorentzian; $\ge -0.0317\,k_B/e \approx -2.7\,\mu\mathrm{V/K}$ in SCBA).
   - By contrast, the **spinon Nernst signal** $S_{xy}^f$ reverses sign symmetrically twice per period (at Landau-level and gap centers, aligned with $\alpha_{xx}^f$ zero crossings) across nearly the entire phase diagram and is $3\text{--}5\times$ larger than $S_{xx}^f$ peak-to-peak ($\pm 12\text{--}22\,\mu\mathrm{V/K}$ in D1).
   - Because spinons couple to *physical* $B$ via Zeeman splitting and *emergent* $b\approx \alpha_{\mathrm{GC}} B$ orbitally, the Zeeman-to-cyclotron ratio $E_Z/\hbar\omega_c^f = g^* m^*/(2 m_e \alpha_{\mathrm{GC}})$ is enhanced by $1/\alpha_{\mathrm{GC}}$.
   - In the 2D low-$T$ pinning regime ($T\ll \omega_c^f$), $b^*$ locks to integer fillings $b_p = F/p$ with period $\Delta(1/B) = 2\pi/S_F$ ($F_{\mathrm{meas}} = F_{\mathrm{true}} = 55.8\,\mathrm{T}$), crossing over at $T\gg\omega_c^f$ to the shorter period $\Delta(1/B) = 2\pi\alpha_{\mathrm{GC}}/S_F$ ($F_{\mathrm{meas}} = F_{\mathrm{true}}/\alpha_{\mathrm{GC}} = 139.5\,\mathrm{T}$ for $\alpha_{\mathrm{GC}}=0.4$); the chemical potential sweeps linearly across the gap at slope $\partial\mu_f/\partial B = -\chi_h \Phi_0/(g_s p)$, and pinning suppresses sign reversals in both $S_{xx}^f$ and $S_{xy}^f$.
4. **Sharp quantitative tension / no-go for minimal U(1) spin-charge separation in monolayer $\mathrm{WTe_2}$ (Sec. 5).**
   - For Tang et al. (2025) Device D1 ($F=55.8\,\mathrm{T}$, $m^*=0.22\,m_e$, $\mu_q=3300\,\mathrm{cm^2/(V\cdot s)}$, $T=2\,\mathrm{K}$, $R_h=600\,\mathrm{k}\Omega$), the minimal model yields $S_{xx}^f \in [-0.41, +6.09]\,\mu\mathrm{V/K}$ ($g^*=0$, $\alpha_{\mathrm{GC}}=1$) or $[-0.19, +3.69]\,\mu\mathrm{V/K}$ ($g^*=2$), peak-to-peak $\sim 4\text{--}6.5\,\mu\mathrm{V/K}$ — **roughly $10^3\times$ smaller** than the measured $\pm 4000\,\mu\mathrm{V/K}$ ($\pm 46.4\,k_B/e$). Its $\Delta R_{\mathrm{tot}} = 594\,\Omega$ ($\Delta R/R = 9.9\times 10^{-4}$) is $\sim 200\times$ below the observed $15\text{--}25\%$.
   - For Wang et al. (2021) Device #1 ($F=48.6\,\mathrm{T}$, $\mu_q=1100\,\mathrm{cm^2/(V\cdot s)}$, $R_h=100\,\mathrm{M}\Omega$, $T=1.8\,\mathrm{K}$), $S_{xx}^f \in [+1.14, +1.89]\,\mu\mathrm{V/K}$ (no sign reversal) and $\Delta R_{\mathrm{tot}} = 237\,\Omega$ ($\Delta R/R = 2.4\times 10^{-6}$, $\sim 2.5\times 10^5\times$ below the reported $R_{\mathrm{osc}}\sim 60\,\mathrm{M}\Omega$).
   - Even for Wang et al. Device #2 in the quantized regime ($F=23\,\mathrm{T}$, $m^*=0.17\,m_e$, $\mu_q=20000\,\mathrm{cm^2/(V\cdot s)}$, $T=0.5\,\mathrm{K}$), $S_{xx}^f \in [-1.84, +9.15]\,\mu\mathrm{V/K}$ ($\alpha_{\mathrm{GC}}=1$) or $[+0.35, +4.18]\,\mu\mathrm{V/K}$ (self-consistent pinned $\alpha_{\mathrm{GC}}=0.3$).
   - Adding an activated holon ($\Delta_h = 6.4\,\mathrm{meV}$ from Wang et al. 2021) reproduces the large thermopower scale ($S_h = 3286\,\mu\mathrm{V/K}$ at $2\,\mathrm{K}$, $3642\,\mu\mathrm{V/K}$ at $1.8\,\mathrm{K}$), **but its fixed positive sign completely eliminates sign reversals** under $\hat S = \hat S_h + \hat S_f$.
   - Even removing the Drude slope ($[-0.59, +5.78]\,\mu\mathrm{V/K}$), lowering filling to $\nu_s=1.5$ at $\omega_c\tau=12$ ($\le +40.5\,\mu\mathrm{V/K} = +0.470\,k_B/e$ at $T/\hbar\omega_c = 0.10$; $+0.3733\,k_B/e$ at $0.02$ and $+0.4469\,k_B/e$ at $0.05$), or assuming a hypothetical zero-Hall compensated neutral band at $\Gamma=0.1\,\mathrm{meV}$ ($|S_{xx}^{\mathrm{comp}}| \le 199\,\mu\mathrm{V/K} = 2.3\,k_B/e$) falls $20\text{--}100\times$ short of $\pm 4000\,\mu\mathrm{V/K}$. Direct coupling of $\Delta_h$ to $\delta\mu_f$ (beyond minimal fixed-$n_h$ IL) gives $114\times$ resistance modulation for $\delta\mu_{f,\mathrm{pp}}=0.816\,\mathrm{meV}$, while matching $20\%$ $R_{xx}$ oscillations gives only $\delta S_{h,\mathrm{pp}}=17.1\,\mu\mathrm{V/K}$ on a $+3286\,\mu\mathrm{V/K}$ offset.
   - Meanwhile, a parallel QSH helical edge shunt ($G_{\mathrm{edge}}(0) = 50\,\mu\mathrm{S}\,\exp(-(B/1.2\,\mathrm{T})^2)$) suppresses $V_S$ by $36\times$ at $B=0$ ($0.11\,\mu\mathrm{V}$ vs $4.0\,\mu\mathrm{V}$ at $6\,\mathrm{T}$) while keeping $I_S \approx 5.7\text{--}6.7\,\mathrm{pA}$, naturally accounting for the low-$B$ vanishing of $V_S$ reported in Tang et al. (2025).

**Scope statement:** All proofs and bounds hold strictly within the controlled Gaussian/RPA $U(1)$ spin-charge-separated effective field theory with elastic impurity broadening, uniform local temperature $T_h=T_f=T$, equilibrated contacts, and (for explicit numerics) an isotropic parabolic 2D spinon band (with zero-Drude-slope and SCBA lineshape cross-checks). They do not exclude non-Ioffe–Larkin mechanisms (e.g., mutual Chern–Simons, 2D anisotropic Luttinger liquids, strong non-perturbative gauge fluctuations at $N_f=2$, hot-carrier/two-temperature effects, or excitonic/bipolar gap oscillations).

---

## 1. Exact 2×2 Tensor Ioffe–Larkin Thermoelectric Composition Rule

### 1.1 Parton representation and gauge constraint (both conventions)
For a hole-doped 2D insulator with physical hole operator $d_\sigma^\dagger = c_\sigma$ (physical charge $+e$, $e>0$, density $n_p > 0$), decompose
$$d_\sigma^\dagger = h^\dagger \tilde f_\sigma^\dagger \qquad (\text{hole-spinon convention}),$$
where $h$ is a spinless bosonic holon (physical charge $+e$, emergent $U(1)$ gauge charge $+e$) and $\tilde f_\sigma$ is a charge-neutral spin-$\frac{1}{2}$ fermionic hole-spinon (physical charge $0$, gauge charge $-e$). Absorbing the gauge coupling into $a_\mu = (a_0, -\mathbf{a})$ so that $\mathbf{e} = -\nabla a_0 - \partial_t\mathbf{a}$ and $b = (\nabla\times\mathbf{a})_z$ carry the same units as $(\mathbf{E}, B)$:
$$\mathcal{L} = \mathcal{L}_h[A_\mu - a_\mu] + \mathcal{L}_{\tilde f}[a_\mu] + \mathcal{L}_a[a_\mu] + \mathcal{L}_{\mathrm{Zeeman}}[B],$$
where $\mathcal{L}_{\mathrm{Zeeman}}$ couples the physical spin of $\tilde f_\sigma$ directly to the *physical* field $B$ (not $b$), and $\mathcal{L}_a$ is the emergent Maxwell term (quadratic in $\mathbf{e}$ and $\delta b$, contributing no linear DC current).

Varying the action with respect to $a_\mu$ gives the exact local neutrality and current-equality constraints:
$$n_h(\mathbf{r},t) = n_{\tilde f}(\mathbf{r},t), \qquad \mathbf{j}_h(\mathbf{r},t) = \mathbf{j}_{\tilde f}(\mathbf{r},t) = \mathbf{j}(\mathbf{r},t),$$
where $\mathbf{j} = e\mathbf{j}_h^{\mathrm{num}} = e\mathbf{j}_{\tilde f}^{\mathrm{num}}$ is the physical electric current density.

*Equivalence to the slave-boson convention.* Writing $c_\sigma = h^\dagger f_\sigma$ with electron-spinon $f_\sigma = \tilde f_{-\sigma}^\dagger$ and single-occupancy constraint $h^\dagger h + \sum_\sigma f_\sigma^\dagger f_\sigma = 1$ gives $D_\mu h = (\partial_\mu - i(eA_\mu + a_\mu^{\mathrm{SB}}))h$ and $D_\mu f = (\partial_\mu - i a_\mu^{\mathrm{SB}})f$. Varying $a_\mu^{\mathrm{SB}}$ yields the backflow constraint $\mathbf{j}_f^{\mathrm{SB}} = -\mathbf{j}_h$ (with $\mathbf{e}^{\mathrm{SB}} = -\mathbf{e}$, $b^{\mathrm{SB}} = -b$, $\hat\sigma_f^{\mathrm{SB}} = \hat\sigma_{\tilde f}$, $\hat\alpha_f^{\mathrm{SB}} = -\hat\alpha_{\tilde f}$, $\hat S_f^{\mathrm{SB}} = -\hat S_{\tilde f}$). Every physical tensor below is identical in both conventions (verified to `0.0` in `il_algebra.json`).

### 1.2 Magnetization-current subtraction and contact boundary conditions
Following Cooper, Halperin, and Ruzin (*Phys. Rev. B* **55**, 2344 (1997)) and Potter, Serbyn, and Vishwanath (*Phys. Rev. X* **6**, 031026 (2016), arXiv:1512.06852), introduce a static Luttinger gravitational potential $\psi(\mathbf{r})$ coupled to $\mathcal{H} = \mathcal{H}_h + \mathcal{H}_{\tilde f} + \mathcal{H}_a$. At uniform $(\tilde\mu_s, T)$ for $s \in \{h, \tilde f\}$, the total (Kubo) currents are
$$\mathbf{J}_h^{\mathrm{tot}} = \hat\sigma_h(\mathbf{E}-\mathbf{e}) + \hat{\tilde\alpha}_h(-T\nabla\psi) + \mathbf{J}_h^M, \qquad \mathbf{J}_{\tilde f}^{\mathrm{tot}} = \hat\sigma_{\tilde f}\mathbf{e} + \hat{\tilde\alpha}_{\tilde f}(-T\nabla\psi) + \mathbf{J}_{\tilde f}^M,$$
where $(\mathbf{J}_s^M)_i = \epsilon_{ij}\partial_j M_s = \epsilon_{ij} M_s^0 \partial_j\psi = -\frac{M_s^0}{T}\epsilon_{ij}(-T\partial_j\psi)$ ($\epsilon_{xy}=+1, \epsilon_{yx}=-1$), so the transport currents $\mathbf{j}_s^{\mathrm{tr}} = \mathbf{J}_s^{\mathrm{tot}} - \mathbf{J}_s^M$ have transport thermoelectric tensors $\hat\alpha_s = \hat{\tilde\alpha}_s + \frac{M_s^0}{T}\hat\epsilon$. (The sign is fixed directly by requiring $\alpha_{xy} = +s/B > 0$ for charge-$+e$ carriers in $B>0$ and $\alpha_{xy}\to 0$ for a fully filled Landau level; see Sec. 3.1.)

**Exact equilibrium magnetization cancellation.** Minimizing the total grand potential $\Omega(\mu_e, T, B, b) = \Omega_h(\mu_h, T, B-b) + \Omega_{\tilde f}(\mu_f, T, b) + \frac{\chi}{2}B^2$ with respect to the dynamical emergent field $b$ yields
$$\frac{\partial\Omega}{\partial b} = -\frac{\partial\Omega_h}{\partial(B-b)} + \frac{\partial\Omega_{\tilde f}}{\partial b} = M_h(B-b) - M_{\tilde f}(b) = 0 \implies M_h = M_{\tilde f} = M_{\mathrm{phys}},$$
where $M_{\mathrm{phys}} = -\partial\Omega/\partial B|_{\chi=0}$ by the envelope theorem (the trivial background $\chi$ decouples from $a_\mu$). Thus $\mathbf{J}_h^M = \mathbf{J}_{\tilde f}^M = \mathbf{J}_{\mathrm{phys}}^M$ pointwise (enforced in a static $\nabla T$ by emergent Ampère's law $\nabla\times(\partial\mathcal{L}_a/\partial b) = \mathbf{J}_h^{\mathrm{tot}} - \mathbf{J}_{\tilde f}^{\mathrm{tot}}$ on scales $L\gg \ell_{\mathrm{screen}}$). Because $\hat\sigma(\hat\rho_h + \hat\rho_f) = \mathbb{I}$, subtracting $\mathbf{J}_{\mathrm{phys}}^M$ from $\mathbf{J}^{\mathrm{tot}}$ yields identically the parton-by-parton subtracted transport formula!

*Note on arXiv:1512.06852 Appendix B.2:* In Potter, Serbyn, and Vishwanath's Eq. (B5), the final formula matches ours (for $q_b=+1, q_f=+1$), while the displayed derivation contains three typographical errors: missing `^{-1}` on $K = (K_b^{-1}+K_f^{-1})^{-1}$, repeated $K_b^{-1}$ before $(\tilde\alpha_f - \frac{M_f}{T}\hat\epsilon)$, and the opposite sign on $J_f^M$ in Eq. (B4). Our derivation above fixes all three and explicitly verifies exact matrix order for anisotropic tensors.

**Electrochemical potentials and metallic contacts.** Restoring $\nabla\tilde\mu_s$ and $\nabla T$ via the Einstein relations ($\nabla\psi \to \nabla\psi - \frac{1}{T}\nabla T$):
$$\mu_h^{\mathrm{ec}} = \tilde\mu_h + e\phi - a_0, \qquad \mu_f^{\mathrm{ec}} = \tilde\mu_f + a_0, \qquad \mu_h^{\mathrm{ec}} + \mu_f^{\mathrm{ec}} = \tilde\mu_h + \tilde\mu_f + e\phi = \mu_e^{\mathrm{ec}}.$$
The emergent potential $a_0$ cancels identically in the physical hole electrochemical potential $\mu_e^{\mathrm{ec}}$. With equilibrated metallic contacts ($\mu_{\mathrm{lead}} = \mu_h^{\mathrm{ec}} + \mu_f^{\mathrm{ec}}$, $T_{\mathrm{lead}} = T(\mathbf{r}_c)$, neglecting small lead thermopower $S_{\mathrm{lead}}\lesssim 1\,\mu\mathrm{V/K}$), the transport driving fields are $\mathbf{E}_h^{\mathrm{tr}} = -\frac{1}{e}\nabla\mu_h^{\mathrm{ec}}$ and $\mathbf{E}_f^{\mathrm{tr}} = -\frac{1}{e}\nabla\mu_f^{\mathrm{ec}}$, satisfying $\mathbf{E}_h^{\mathrm{tr}} + \mathbf{E}_f^{\mathrm{tr}} = -\frac{1}{e}\nabla\mu_e^{\mathrm{ec}} = \mathbf{E}^{\mathrm{meas}}$.

*(Sign convention: $\mathbf{j} = \hat\sigma\mathbf{E} + \hat\alpha(-\nabla T)$, so open circuit $\mathbf{j}=0$ gives $\mathbf{E} = \hat S\nabla T$ with $\hat S = \hat\sigma^{-1}\hat\alpha = \hat\rho\hat\alpha$. For holes ($q=+e$) diffusing hot$\to$cold, cold end charges positive, $\mathbf{E}$ points cold$\to$hot, same direction as $-\nabla T$? Wait: check! At $x=0$ hot, $x=L$ cold, $\nabla T < 0$, cold end positive $\implies V_C > V_H \implies E = -\nabla V < 0$, hence $S = E/\nabla T > 0$! And $\mathbf{j} = \sigma\mathbf{E} + \alpha(-\nabla T) = 0$ with $\alpha > 0$ gives $E = (\alpha/\sigma)\nabla T < 0$, consistent.)*

### 1.3 Exact $2\times 2$ composition rules and Onsager reciprocity
Eliminating $\mathbf{E}_f^{\mathrm{tr}}$ from $\mathbf{j}_h = \mathbf{j}_f = \mathbf{j}$ where
$$\begin{pmatrix}\mathbf{j}_h \\ \mathbf{j}_h^Q\end{pmatrix} = \begin{pmatrix}\hat\sigma_h & \hat\alpha_h \\ T\hat\alpha_h' & \hat{\bar\kappa}_h\end{pmatrix}\begin{pmatrix}\mathbf{E}_h^{\mathrm{tr}} \\ -\nabla T\end{pmatrix}, \qquad \begin{pmatrix}\mathbf{j}_f \\ \mathbf{j}_f^Q\end{pmatrix} = \begin{pmatrix}\hat\sigma_f & \hat\alpha_f \\ T\hat\alpha_f' & \hat{\bar\kappa}_f\end{pmatrix}\begin{pmatrix}\mathbf{E}_f^{\mathrm{tr}} \\ -\nabla T\end{pmatrix},$$
and using $\mathbf{j}^Q = \mathbf{j}_h^Q + \mathbf{j}_f^Q$ gives $\mathbf{E}_f^{\mathrm{tr}} = (\hat\sigma_h+\hat\sigma_f)^{-1}[\hat\sigma_h\mathbf{E} + (\hat\alpha_h-\hat\alpha_f)(-\nabla T)]$. Using the non-commuting matrix identities $\hat\sigma_f(\hat\sigma_h+\hat\sigma_f)^{-1} = \hat\sigma\hat\rho_h$ and $(\hat\sigma_h+\hat\sigma_f)^{-1}\hat\sigma_f = \hat\rho_h\hat\sigma$ yields the **exact non-commutative tensor Ioffe–Larkin rules**:
$$\hat\rho = \hat\rho_h + \hat\rho_f, \qquad \hat\sigma = (\hat\rho_h + \hat\rho_f)^{-1} = \hat\sigma_f(\hat\sigma_h+\hat\sigma_f)^{-1}\hat\sigma_h,$$
$$\hat\alpha = \hat\sigma(\hat\rho_h\hat\alpha_h + \hat\rho_f\hat\alpha_f), \qquad \hat\alpha' = (\hat\alpha_h'\hat\rho_h + \hat\alpha_f'\hat\rho_f)\hat\sigma,$$
$$\hat S = \hat\rho\hat\alpha = \hat S_h(B-b) + \hat S_f(b), \qquad \hat\Pi = T\hat\alpha'\hat\rho = \hat\Pi_h(B-b) + \hat\Pi_f(b),$$
$$\hat{\bar\kappa} = \hat{\bar\kappa}_h + \hat{\bar\kappa}_f - T(\hat\alpha_h'-\hat\alpha_f')(\hat\sigma_h+\hat\sigma_f)^{-1}(\hat\alpha_h-\hat\alpha_f),$$
$$\hat\kappa = \hat{\bar\kappa} - T\hat\alpha'\hat\rho\hat\alpha = \hat\kappa_h(B-b) + \hat\kappa_f(b),$$
where $\hat\kappa_s = \hat{\bar\kappa}_s - T\hat\alpha_s'\hat\rho_s\hat\alpha_s$ is the open-circuit ($\mathbf{j}_s=0$) thermal conductivity tensor. In particular, the Nernst coefficient $\nu_N = S_{xy}/B = \nu_{N,h} + \nu_{N,f}$ and the Kelvin/Ettingshausen relation $\hat\Pi(B) = T\hat S^T(-B)$ hold identically (so $\mathcal{E} = \Pi_{yx}/(\kappa_{xx}B) = T S_{xy}/(\kappa_{xx}B) = T\nu_N/\kappa_{xx}$, matching the Bridgman relation).

For an isotropic 2D plane ($\hat\sigma = \begin{pmatrix}\sigma_{xx}&\sigma_{xy}\\-\sigma_{xy}&\sigma_{xx}\end{pmatrix}$):
$$S_{xx}^f = \frac{\sigma_{xx}^f\alpha_{xx}^f + \sigma_{xy}^f\alpha_{xy}^f}{(\sigma_{xx}^f)^2 + (\sigma_{xy}^f)^2}, \qquad S_{xy}^f = \frac{\sigma_{xx}^f\alpha_{xy}^f - \sigma_{xy}^f\alpha_{xx}^f}{(\sigma_{xx}^f)^2 + (\sigma_{xy}^f)^2}.$$

**Notice the critical insulating-holon limit** ($\hat\sigma_h = \epsilon\hat\sigma_{h0}$, $\hat\alpha_h = \epsilon\hat\alpha_{h0}$ with $\epsilon\to 0$, $R_h \gtrsim 100\,\mathrm{M}\Omega$, $\hat S_h = O(\Delta_h/eT)$ fixed):
- $\hat\rho \approx \hat\rho_h$ ($\rho_f$ adds only $\delta R/R \sim \rho_f/R_h \sim 10^{-5}$ at $100\,\mathrm{M}\Omega$);
- $\hat\alpha \approx \hat\alpha_h + \hat\sigma_h\hat S_f$ (short-circuit spinon current is $I_S^f \approx G_h S_f \Delta T$);
- $\hat S = \hat S_h + \hat S_f$ **EXACTLY** (unit weight on $\hat S_f$, zero $\rho_h/\rho_f$ amplification);
- $\hat\kappa \approx \hat\kappa_f$ (metallic spinon heat transport survives in the charge insulator).

**Verification (`verify_il_algebra.py` $\to$ `data/il_algebra.json`):** Tested on generic non-symmetric anisotropic $2\times 2$ matrices obeying $\hat\sigma^T(-B)=\hat\sigma(B)$ and $\hat\alpha'(B)=\hat\alpha^T(-B)$:
| Identity | Max abs error |
|---|---|
| $\hat\rho = \hat\rho_h + \hat\rho_f$ | `5.55e-17` |
| $\hat\alpha = \hat\sigma(\hat\rho_h\hat\alpha_h+\hat\rho_f\hat\alpha_f)$ | `4.16e-17` |
| $\hat S = \hat S_h + \hat S_f$ (exact, and $\epsilon=10^{-6}$ insulating limit) | `2.78e-17` / `5.55e-17` |
| $\hat\kappa = \hat\kappa_h + \hat\kappa_f$ | `7.11e-15` |
| Onsager $\hat\sigma^T(-B)=\hat\sigma(B)$, $\hat\alpha'(B)=\hat\alpha^T(-B)$ | `1.67e-16` / `2.22e-16` |
| Onsager $\hat{\bar\kappa}^T(-B)=\hat{\bar\kappa}(B)$, $\hat\kappa^T(-B)=\hat\kappa(B)$ | `1.11e-16` / `2.22e-16` |
| Kelvin $\hat\Pi(B) = T\hat S^T(-B)$ | `1.11e-16` |
| Slave-boson $\mathbf{j}_f^{\mathrm{SB}}=-\mathbf{j}_h$ equivalence | `0.0` |
| Metallic limit ($\hat\sigma_h = 10^{12}\mathbb{I}$): $|\hat\sigma-\hat\sigma_f|$, $|\hat S-\hat S_f|$ | `2.44e-11` / `1.13e-12` |
| Insulating limit ($\epsilon=10^{-6}$): $|\hat\alpha - (\hat\alpha_h+\hat\sigma_h\hat S_f)|$, $|\hat\kappa-\hat\kappa_f|$ | `1.66e-12` / `1.50e-05` |

### 1.4 Mutual drag, edge shunting, and voltmeter impedance
- **Mutual friction / drag resistivity:** Writing $\mathbf{E}_h^{\mathrm{tr}} = \hat\rho_h\mathbf{j}_h + \hat\rho_{hf}\mathbf{j}_f + \hat S_h\nabla T$ and $\mathbf{E}_f^{\mathrm{tr}} = \hat\rho_{fh}\mathbf{j}_h + \hat\rho_f\mathbf{j}_f + \hat S_f\nabla T$, setting $\mathbf{j}_h=\mathbf{j}_f=0$ cancels $\hat\rho_{hf},\hat\rho_{fh}$ identically: $\mathbf{E}=\left(\hat S_h+\hat S_f\right)\nabla T$. SymPy confirms for two-fluid momentum balance $n_h e E_h - m_h n_h\gamma_h v_h - \Lambda(v_h-v_f)=0$, $n_f e E_f - m_f n_f\gamma_f v_f - \Lambda(v_f-v_h) - s_f\nabla T=0$ that open circuit ($v_h=v_f=0$) yields $S_{\mathrm{oc}} = s_f/(en_f)$.
- **Spinon drag onto thermally activated mobile holons** (density $n_{h,\mathrm{m}} \ll n_f$): If drifting spinons with thermal velocity $u_f = s_f\nabla T/(m_f n_f \gamma_f)$ exert momentum transfer $\Lambda_{\mathrm{hm}} = m_{\mathrm{hm}} n_{h,\mathrm{m}}\gamma_{\mathrm{hm},f} = m_f n_f \gamma_{f,\mathrm{hm}}$ on stationary mobile holons ($v_{\mathrm{hm}}=0$), SymPy gives
  $$S_{\mathrm{drag}} = \frac{\gamma_{\mathrm{hm},f} m_{\mathrm{hm}}}{\gamma_f m_f}\frac{s_f}{en_f} = \frac{\gamma_{f,\mathrm{hm}}}{\gamma_f}\frac{s_f}{e n_{h,\mathrm{m}}}.$$
  Because $\gamma_{f,\mathrm{hm}} \propto n_{h,\mathrm{m}}$ at fixed scattering cross section, $n_{h,\mathrm{m}}$ cancels; under the uniform-drift ansatz $u_f = s_f\nabla T/(m_f n_f\gamma_f)$ with impurity-dominated $\gamma_f = 2\Gamma/\hbar \sim 2.4\times 10^{12}\,\mathrm{s}^{-1}$ and $s_f \ge 0$, spinon drag is positive-definite and suppressed when $\gamma_{f,\mathrm{hm}} \ll \gamma_f$. (Energy-dependent spinon–holon scattering $\tau(E)$ at $\mathbf{j}_f=0$ lies beyond this ansatz and could impart a drag force of either sign.)
- **Parallel QSH helical edge shunt & finite voltmeter impedance $Z_{\mathrm{in}}$:** With conductance $G_e$ and thermopower $S_e$ in parallel with the bulk $(G_b, S_b)$,
  $$S_{\mathrm{meas}} = \frac{G_b S_b + G_e S_e}{G_b + G_e + Z_{\mathrm{in}}^{-1}}, \qquad I_S = (G_b S_b + G_e S_e)\Delta T.$$
  For Tang et al. Device D1 ($G_b = 1.667\,\mu\mathrm{S}$, $S_b = 4000\,\mu\mathrm{V/K}$, $S_e = -20\,\mu\mathrm{V/K}$), taking $G_e(B) = 50\,\mu\mathrm{S}\exp(-(B/1.2\,\mathrm{T})^2)$ yields (`quick_verifications.json`): $V_S = 0.110\,\mu\mathrm{V}$ ($B=0$), $0.232\,\mu\mathrm{V}$ ($1\,\mathrm{T}$), $1.383\,\mu\mathrm{V}$ ($2\,\mathrm{T}$), $3.780\,\mu\mathrm{V}$ ($3\,\mathrm{T}$), $4.000\,\mu\mathrm{V}$ ($6\,\mathrm{T}$), while $I_S$ stays $5.67\text{--}6.67\,\mathrm{pA}$ for $\Delta T=1\,\mathrm{mK}$ — matching the low-$B$ suppression of $V_S$ with finite $I_S$ in arXiv:2405.09665 Figs. 2d–e.

---

## 2. Self-Consistent Emergent Magnetic Field $b(n,T,B)$ and Kelvin Gauge-Stiffness Term

Following Sodemann, Chowdhury, and Senthil (*Phys. Rev. B* **97**, 045152 (2018), arXiv:1708.06354), at fixed density $n$ and external field $B$ the emergent field $b^*$ minimizes the Helmholtz free energy per unit area
$$f(n,T,B,b) = f_f(n,T,B,b) + f_h(n,T,B-b) \approx f_f(n,T,B,b) + \frac{\chi_h}{2}(B - b)^2,$$
with $\alpha_{\mathrm{GC}} \equiv \frac{\chi_h}{\chi_f^{\mathrm{GC}} + \chi_h}$, where $\chi_f^{\mathrm{GC}} = \frac{1}{12}\mathcal{N}_0(\hbar e/m^*)^2 = \frac{g_s}{24\pi m^*}$ (in $\hbar=e=1$) is the exact 2D Landau diamagnetic susceptibility.

**Subtlety between grand-canonical and fixed-$n$ canonical susceptibilities (verified numerically):**
- At $T\gg \omega_c^f$, chemical-potential oscillations vanish and the smooth free energy is $f_f = f_0 + \frac{1}{2}\chi_f^{\mathrm{GC}} b^2$, giving $b^* \to \alpha_{\mathrm{GC}} B$ (`quick_verifications.json`: at $T=15\,\mathrm{K}, \alpha_{\mathrm{GC}}=0.4$, `slope_b_over_B = 0.4026`, `mean_b_over_B = 0.4010` over $B\in[10,18]\,\mathrm{T}$). Numerically, $\partial^2\Omega/\partial b^2|_{\mu_0, T=5\,\mathrm{K}} = 2.120643195\times 10^{13}\,\mathrm{meV/(m^2 T^2)}$ vs exact $\chi_f^{\mathrm{GC}} = 2.120643172\times 10^{13}$ (8-digit match).
- At $T=0$ and fixed $n$, $(f_f - f_0)/(\mathcal{N}_0\hbar^2\omega_c^2) = \frac{1}{2}\nu_f(1-\nu_f)$ (verified at $T=0.05\,\mathrm{K}$ to $\le 1.33\times 10^{-9}$ at integer fillings $\nu_s=4,5,6$ in `extra_checks.json`, and the exact Legendre transform $f_f = \mu n + \Omega_{\mathrm{LK}}(\mu, T, B, b)$ using $\frac{1}{2\pi^2}$ matches the clean LL sum to $\le 1.55\times 10^{-9}$ at both integer and half-integer fillings in `summary.json`). Its period average is $\frac{1}{12}\mathcal{N}_0(\hbar\omega_c)^2 = \chi_f^{\mathrm{GC}} b^2$ (numeric period average $4.1996\times 10^{13}$ vs $2\chi_f^{\mathrm{GC}} = 4.2413\times 10^{13}$); the extra $\frac{1}{2}\chi_f^{\mathrm{GC}} b^2$ comes from chemical-potential oscillations $\frac{1}{2}\mathcal{N}_0\langle\delta\mu^2\rangle = \frac{1}{24}\mathcal{N}_0(\hbar\omega_c)^2$, while at integer filling $\nu_s=p$ the cusp hits $f_f=f_0$ exactly so $b^*$ pins to $b_p = F/p \approx B$ (`mean_b_over_B = 0.9914` at $0.2\,\mathrm{K}$, `0.9400` at $2\,\mathrm{K}$ over $B\in[3,25]\,\mathrm{T}$, `0.6572` at $5\,\mathrm{K}$ over $[5,15]\,\mathrm{T}$, `0.3997` at $10\,\mathrm{K}$ and `0.4010` at $15\,\mathrm{K}$ over $[10,18]\,\mathrm{T}$ for $\alpha_{\mathrm{GC}}=0.4$).
- **Period crossover:** Oscillations vary as $\cos(2\pi F_{\mathrm{true}}/b)$, so $\Delta(1/B) = 2\pi/S_F$ ($F_{\mathrm{meas}} = F_{\mathrm{true}} = 55.8\,\mathrm{T}$) for $T\ll \omega_c^f$, crossing over to the shorter period $\Delta(1/B) = 2\pi\alpha_{\mathrm{GC}}/S_F$ (**$F_{\mathrm{meas}} = F_{\mathrm{true}}/\alpha_{\mathrm{GC}} = 139.5\,\mathrm{T}$** at $\alpha_{\mathrm{GC}}=0.4$) for $T\gg\omega_c^f$. Confirmed by FFT of $b^*(1/B)$ in `extra_checks.json` and `quick_verifications.json`: `55.72 T` at $T=0.2\,\mathrm{K}$ ($B\in[3,25]\,\mathrm{T}$) and `56.72 T` at $2\,\mathrm{K}$, shifting to `135.96 T` at $10\,\mathrm{K}$ and **`138.70 T`** at $15\,\mathrm{K}$ ($B\in[10,18]\,\mathrm{T}$).
- **Pinned-plateau chemical potential sweep:** On the $\nu_s = p$ plateau ($b^*=b_p(n) = (n/g_s)\Phi_0/p$), differentiating $u_p(n,B) = u_0(n) + \frac{\chi_h}{2}(b_p(n)-B)^2$ gives $\mu_f(B) = \mu_0 + \chi_h(b_p-B)\Phi_0/(g_s p)$ (equivalently fixing $M_f(\mu_f, b_p) = M_h(B-b_p)$ inside the cyclotron gap). Checked directly at $T=0.1\,\mathrm{K}$ on the $p=9$ plateau ($b_9=6.20\,\mathrm{T}$, $g_s=2$, `extra_checks.json`): across $B=6.40\text{--}7.20\,\mathrm{T}$, $\mu_{\mathrm{num}}$ moves from $29.362233$ to $29.359634\,\mathrm{meV}$ with exact slope $-\chi_h\Phi_0/(g_s p) = -\chi_h\Phi_0/18 = -0.003248\,\mathrm{meV/T}$, matching $\mu_0 + \chi_h(b_9-B)\Phi_0/18$ to **`2.17e-9 meV`** (and the global minimizer pins to $b_9=6.2000\,\mathrm{T}$ on 8/9 points; at $B=7.10\,\mathrm{T}$ the 401-point grid landed on the nearby $p=8$ cusp `6.9757 T`).

**Exact Kelvin–Maxwell gauge-stiffness identity.** Using $S_{xx}^K = -\frac{1}{e}\frac{\partial^2 f(n,T,B,b^*(n,T,B))}{\partial T\partial n}\big|_B$ and the envelope condition $\partial f/\partial b = 0 \implies \partial^2 f/\partial n\partial b = -(\partial^2 f/\partial b^2)(\partial b^*/\partial n)$, SymPy gives identically (`kelvin_gauge_stiffness_identity_diff = "0"`):
$$S_{xx}^K = S_{h,xx}^K\big|_{B-b^*} + S_{f,xx}^K\big|_{b^*} + \frac{1}{e}\frac{\partial^2 f}{\partial b^2}\left(\frac{\partial b^*}{\partial T}\right)_{n,B}\left(\frac{\partial b^*}{\partial n}\right)_{T,B}.$$
Numerical verification (exact clean LL sum, $F=55.8\,\mathrm{T}$, $m^*=0.22\,m_e$, $\alpha_{\mathrm{GC}}=0.4$, `extra_checks.json`):

| $T$ (K) | $B$ (T) | $b^*$ (T) | $S_K^{\mathrm{fixed}}$ ($k_B/e$) | $S_K^{\mathrm{stiff}}$ ($k_B/e$) | Sum ($k_B/e$) | Direct $S_K^{\mathrm{tot}}$ ($k_B/e$) | Residual | Stiff fraction |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3.0 | 5.0 | 4.6500 | `+0.009258` | `-0.033259` | `-0.024002` | `-0.023968` | `+3.3e-5` | `138.8%` |
| 5.0 | 7.0 | 3.2824 | `-0.000991` | `-0.014389` | `-0.015380` | `-0.015398` | `-1.8e-5` | `93.4%` |
| 10.0 | 7.0 | 2.7957 | `-0.000318` | `+0.000113` | `-0.0002044` | `-0.0002042` | `+2.4e-7` | `-55.5%` |

*(At $T=4.0\,\mathrm{K}, B=7.0\,\mathrm{T}$ in `summary.json`, $b^*=6.200004\,\mathrm{T}$ sits directly on the sharp $\nu_s=9$ cusp, giving a larger finite-difference residual `-0.0033` for `dT=0.01 K`.)*

---

## 3. Exact Landau-Quantized Neutral Spinon Response

### 3.1 Kubo–Bastin–Středa kernel (constant $\Sigma^R = -i\Gamma$) and SCBA cross-check
For a 2D parabolic hole-spinon band of effective mass $m^*$ with $E_{n,\sigma} = \hbar\omega_c^f(n+\frac12) + \sigma\frac{1}{2}g^*\mu_B B$ ($\omega_c^f = e|b|/m^*$, $\Gamma = \hbar/(2\tau_q) = \hbar e/(2m^*\mu_q)$), the zero-$T$ conductivities (per spin, in units of $e^2/h$, for $b>0$) are:
$$\sigma_{xx}^{(0)}(E) = \frac{(\hbar\omega_c^f)^2}{\pi}\sum_{n=0}^{\infty}\frac{(n+1)\Gamma^2}{[(E-E_n)^2+\Gamma^2][(E-E_{n+1})^2+\Gamma^2]},$$
$$\sigma_{xy}^{(0)}(E) = \frac{\hbar\omega_c^f}{2\Gamma}\sigma_{xx}^{(0)}(E) + \sum_{n=0}^{\infty}\left[\frac{1}{2} + \frac{1}{\pi}\arctan\frac{E-E_n}{\Gamma} - \frac{\hbar\omega_c^f}{\pi}\left(n+\frac12\right)\frac{\Gamma}{(E-E_n)^2+\Gamma^2}\right] - \frac{\Gamma}{\pi\hbar\omega_c^f},$$
with exact analytical UV tail corrections for $n\ge N_{\max}$: $\Delta\sigma_{xy}^{\mathrm{II,tail}} = -E\Gamma / [\pi\hbar\omega_c^f(E_{\mathrm{cut}}-E)]$, and $-\frac{\Gamma}{\pi\hbar\omega_c^f}$ removes the unphysical constant-$\Gamma$ UV boundary term so $\sigma_{xy}^{(0)}(-\infty)=0$. The finite-$T$ linear-response tensors follow from exact Chester–Thellung–Smrčka–Středa–Qin–Niu–Shi integration over $(-\partial_E f(E-\mu_f))$ with $\mu_f(n,T,B,b)$ solved self-consistently at fixed $n$:
$$\sigma_{ij}^f = \int dE\left(-\partial_E f\right)\sigma_{ij}^{(0)}(E), \qquad \alpha_{ij}^f = \frac{1}{eT}\int dE\left(-\partial_E f\right)(E-\mu_f)\sigma_{ij}^{(0)}(E), \qquad \bar\kappa_{ij}^f = \frac{1}{e^2 T}\int dE\left(-\partial_E f\right)(E-\mu_f)^2\sigma_{ij}^{(0)}(E).$$

**Exact limiting-case checks (`il_algebra.json`, `extra_checks.json`, `quick_verifications.json`):**
- **QHE plateaus ($\Gamma = 0.01\hbar\omega_c^f$):** $\sigma_{xy}^{(0)} = 0.999994, 1.999988, 2.999982$ at $\nu = 1, 2, 3$ (and $0.4936, 3.4555$ at $\nu = 0.5, 3.5$).
- **Drude limit ($\Gamma\gg\hbar\omega_c^f$, $E=20, \hbar\omega_c=0.05, \Gamma=1.0$):** $\sigma_{xx}/\sigma_{xx}^{\mathrm{Drude}} = 1.000013$, $\sigma_{xy}^I/\sigma_{xy}^{\mathrm{Drude}} = 1.000013$, and $\sigma_{xy}^{\mathrm{II}} + \text{tail} = 0.05134 - 0.05134 \approx 0$.
- **Clean Obraztsov limit $\alpha_{xy}^f \to s_f/b$** (adaptive quadrature at $B=7\,\mathrm{T}, T=2\,\mathrm{K}$, `quick_verifications.json`): `rel_diff` drops monotonically from `-3.09` ($\Gamma=0.8\,\mathrm{meV}$) $\to$ `-1.27` ($0.2$) $\to$ `-0.898` ($0.05$) $\to$ `-0.0424` ($0.01$) $\to$ **`-0.0072`** ($0.002\,\mathrm{meV}$). At $\Gamma=10^{-3}\hbar\omega_c, T=0.25\hbar\omega_c$, `|alpha_xy - s_clean| <= 2.3e-6` (`il_algebra.json`).
- **Zero-$B$ Mott limit** ($S_{xx}^f \to \frac{\pi^2}{3}\frac{k_B T}{\mu_0}\frac{k_B}{e} = 1.664009\,\mu\mathrm{V/K}$ at $T=2\,\mathrm{K}$): `rel_err` drops from `2.29%` ($\Gamma=0.8\,\mathrm{meV}$) $\to$ `0.510%` ($0.1\,\mathrm{meV}$) $\to$ **`0.0757%`** ($0.01\,\mathrm{meV}$).
- **Exact particle–hole center of $n=0$ spinless LL** ($g_s=1, \nu=0.5, \Gamma=0.005\,\mathrm{meV}, B=10\,\mathrm{T}, T=0.5\,\mathrm{K}$): $\mu/\hbar\omega_c = 0.50006$, $\sigma_{xy}=0.50184$, $\alpha_{xx}=-9.8\times 10^{-5}$, $\alpha_{xy}=0.69151$ (exact $\ln 2 = 0.69315$), $S_{xx}^f = 1.3737\,k_B/e$ (exact $2\ln 2 = 1.3863$).

As an **independent disorder-lineshape cross-check**, we also solve the isolated-LL Ando–Uemura–Matsumoto SCBA semicircular DOS model ($\Gamma_{\mathrm{scba}}/\hbar\omega_c = \sqrt{2/(\pi\omega_c\tau)}$, sharp gap edges, zero UV tail) from `summary.json`.

### 3.2 Convergence tables (+ one step beyond relied-upon cutoff)
Benchmark: Device D1 ($F=55.8\,\mathrm{T}$, $m^*=0.22\,m_e$, $\Gamma=0.7973\,\mathrm{meV}$, $T=2.0\,\mathrm{K}$, $B=6.5\,\mathrm{T}$, $g^*=2$), plus low-$T$ D2 ($T=0.5\,\mathrm{K}$, $\Gamma=0.1702\,\mathrm{meV}$, $B=2.0\,\mathrm{T}$) and pinning-grid $n_b$ for D2 ($B=2.5\,\mathrm{T}$, $\alpha_{\mathrm{GC}}=0.3$).

| $N_{\max}$ (`n_E=801, W=20`) | $S_{xx}^f$ ($\mu$V/K) | $S_{xy}^f$ ($\mu$V/K) | $\rho_{xx}^f$ ($h/e^2$) | $\mu_f$ (meV) |
|---:|---:|---:|---:|---:|
| 30 | 1.320520 | 5.326804 | 0.01917202 | 30.449386 |
| 60 | 1.320450 | 5.326251 | 0.01917175 | 30.449418 |
| 120 | 1.320438 | 5.326162 | 0.01917171 | 30.449423 |
| **240** (relied upon) | **1.320436** | **5.326144** | **0.01917170** | **30.449424** |
| 480 | 1.320435 | 5.326139 | 0.01917170 | 30.449424 |
| **960** (beyond) | **1.320435** | **5.326138** | **0.01917170** | **30.449424** |

| $N_E$ (`n_max=240, W=20`) | $S_{xx}^f$ ($\mu$V/K) | $S_{xy}^f$ ($\mu$V/K) | $W/k_B T$ (`n_max=240, n_E=801`) | $S_{xx}^f$ ($\mu$V/K) | $S_{xy}^f$ ($\mu$V/K) |
|---:|---:|---:|---:|---:|---:|
| 101 | 1.3204356223 | 5.3261436065 | 10 | 1.315424 | 5.330794 |
| 201 | 1.3204356223 | 5.3261436066 | 14 | 1.320257 | 5.326361 |
| **401** (relied upon) | **1.3204356223** | **5.3261436066** | 18 | 1.320431 | 5.326145 |
| 801 | 1.3204356223 | 5.3261436066 | **20** (relied upon) | ~1.320436 | ~5.326144 |
| **1601** (beyond) | **1.3204356223** | **5.3261436066** | **24 / 32** (beyond) | **1.320436** | **5.326144** |

Low-$T$ D2 ($T=0.5\,\mathrm{K}$, $B=2.0\,\mathrm{T}$): $N_E = 401, 801, 1601, 3201$ all give $S_{xx}^f = 0.0214833447\,\mu\mathrm{V/K}$ and $S_{xy}^f = 11.4956914680\,\mu\mathrm{V/K}$ (10-digit invariance).
Pinning grid $n_b$ for D2 ($B=2.5\,\mathrm{T}$, $\alpha_{\mathrm{GC}}=0.3$, `quick_verifications.json`): $n_b=201$ was too coarse ($b^*=1.7692\,\mathrm{T}$, $S_{xx}^f=3.3306\,\mu\mathrm{V/K}$), whereas **$n_b=401$ (relied upon), $801$, and $1601$ all agree to 6–7 digits**: $b^*=2.0909091\,\mathrm{T}$, $S_{xx}^f=2.269955\,\mu\mathrm{V/K}$, $S_{xy}^f=-17.136999\,\mu\mathrm{V/K}$.

---

## 4. Sign-Reversal Phase Diagram and Oscillation Phase

### 4.1 Why $S_{xx}^f$ rarely reverses sign while $S_{xy}^f$ almost always does
From `summary.json` (`sign_reversal_phase_map_lorentzian` and `scba_cross_check`) and `extra_checks.json` (`low_nu_low_T_map`):
- **Low $\omega_c^f\tau_f \lesssim 2$:** The smooth positive Drude Mott term $S_{xx}^{\mathrm{Drude}} = \frac{\pi^2 k_B T}{3\mu_f}\frac{k_B}{e} > 0$ exceeds the Dingle-damped oscillatory term $\propto e^{-2\pi\Gamma/\hbar\omega_c^f}$, keeping $S_{xx}^f > 0$ strictly (e.g., $\nu_s=5.5, T/\hbar\omega_c=0.05$: $S_{xx}^f \in [+0.0248, +0.0262]\,k_B/e$ at $\omega_c\tau=0.5$; $[+0.0012, +0.0774]\,k_B/e$ at $\omega_c\tau=2.0$).
- **Intermediate $\omega_c^f\tau_f \approx 2.5\text{--}12$, low $T/\hbar\omega_c^f \lesssim 0.05$:** $S_{xx}^f$ briefly dips **slightly negative** inside the cyclotron gap where $s_f$ is suppressed while $\sigma_{xx}^f\alpha_{xx}^f < 0$ survives on the upper flank of the filled LL:
  - Lorentzian ($\nu_s=5.5, T/\hbar\omega_c=0.05$): $S_{xx}^f \in [-0.00337, +0.1031]\,k_B/e$ ($\omega_c\tau=3$), $[-0.00270, +0.1251]\,k_B/e$ ($\omega_c\tau=5$). At $\nu_s=3.5, \omega_c\tau=5, T/\hbar\omega_c=0.05$: $[-0.00082, +0.1751]\,k_B/e$. At $\nu_s=1.5, \omega_c\tau=12, T/\hbar\omega_c=0.02$: $[-0.0003, +0.3733]\,k_B/e$.
  - SCBA ($\nu_s=5.5, T/\hbar\omega_c=0.05$): $S_{xx}^f \in [-0.0317, +0.1637]\,k_B/e$ ($\Gamma/\hbar\omega_c=0.2$), $[-0.0264, +0.1293]$ ($0.3$), $[-0.0058, +0.0893]$ ($0.4$), $[-0.0028, +0.0612]$ ($0.48$). At $T/\hbar\omega_c \ge 0.1$, **zero sign reversals occur** across all $\Gamma/\hbar\omega_c \in [0.1, 0.48]$.
- **Ultra-clean limit ($\Gamma \ll k_B T \ll \hbar\omega_c^f$):** $\sigma_{xy}^f\alpha_{xy}^f$ decays as a *single* exponential $e^{-\Delta/k_B T}$ inside the gap while $\sigma_{xx}^f\alpha_{xx}^f$ decays as $e^{-2\Delta/k_B T}$, so $S_{xx}^f \approx s_f/(en_f) > 0$ strictly (SCBA $\nu_s=3.5$ and $5.5$, $\Gamma/\hbar\omega_c=0.1$: $S_{xx,\min}^f = +0.00036$ and $+0.00024\,k_B/e$, no reversal).
- **Exact sign-reversal condition for total $S_{xx} = S_{xx}^h + S_{xx}^f$:** Sign reversals require **both** (i) $S_{xx,\min}^f < 0$ (restricting $\omega_c^f\tau_f$ and $T/\hbar\omega_c^f$ as above) **and** (ii) a holon background satisfying $-S_{xx,\max}^f < S_{xx}^h < |S_{xx,\min}^f|$ — i.e., for WTe$_2$ parameters, **$S_{xx}^h \lesssim 0.3\text{--}2.7\,\mu\mathrm{V/K}$** (practically vanishing, particle–hole-symmetric VRH)!
- **Nernst effect $S_{xy}^f$:** Reverses sign symmetrically twice per period across nearly the entire map (all $\omega_c\tau \in [0.5, 12]$ and $T/\hbar\omega_c \in [0.02, 0.35]$), reaching $\pm 0.25\text{--}0.36\,k_B/e$ ($\pm 21\text{--}31\,\mu\mathrm{V/K}$), because both $\sigma_{xx}^f\alpha_{xy}^f$ and $-\sigma_{xy}^f\alpha_{xx}^f$ vanish at LL/gap centers and switch sign via $\alpha_{xx}^f$.

### 4.2 Oscillation phase relative to $\delta\sigma_{xx}^f$ and $\delta\rho_{xx}^f$ peaks
From `detrended_phase` (`extra_checks.json`, $\nu_s = F/B \in [8.0, 9.0]$, $T=2\,\mathrm{K}$) and `ll_peak_diagnostic_wct5` (`quick_verifications.json`):
- At $\omega_c\tau = 5.0$ ($\Gamma = 0.342\,\mathrm{meV}$, Lorentzian UV shift places $\mu_f/\hbar\omega_c = 8.50$ at $\nu_s \approx 8.33$, $B\approx 6.70\,\mathrm{T}$): $\delta\sigma_{xx}^f$ peaks at $\nu_s=8.316$, $\delta\rho_{xx}^f$ peaks at $\nu_s=8.291$ ($\Delta\rho_{xx}^f/\rho_{xx}^f = 1.31$), $\alpha_{xx}^f$ and $S_{xy}^f$ both cross zero at $\nu_s = 8.334/8.315$ ($B=6.70/6.71\,\mathrm{T}$, at the $\rho_{xx}^f$ peak!) and again in the gap at $\nu_s=8.819$ ($B=6.33\,\mathrm{T}$). $S_{xx}^f$ peaks on the lower-$\nu_s$ (higher-$B$) flank of the LL (`+8.20 uV/K` at $\nu_s=8.182$) and dips negative (`-0.406 uV/K`) strictly on the gap flank ($\nu_s=8.885$, zero crossings at $\nu_s=8.826, 8.926$).
- At $\omega_c\tau = 1.5$: $\Delta\rho_{xx}^f/\rho_{xx}^f = 0.48$, $\alpha_{xx}^f$ and $S_{xy}^f$ cross zero together at $\nu_s = 8.53$ and $8.07$, while $S_{xx}^f \in [+0.216, +3.460]\,\mu\mathrm{V/K}$ never reverses sign.
- For **$\alpha_{xx}^f$ (and $S_{xy}^f$)** as $B$ increases through a Landau-level $\rho_{xx}^f$ peak ($\mu_f$ moving from above $E_n$ to below $E_n$): $\alpha_{xx}^f$ switches from **negative (electron-like)** to **positive (hole-like)** for hole-spinons (opposite sign for electron-spinons), while $S_{xy}^f$ switches **positive to negative**!

---

## 5. Quantitative Application to Hole-Doped Monolayer $\mathrm{WTe_2}$

Experimental inputs from Tang et al. (2025, arXiv:2405.09665v3) and Wang et al. (2021, arXiv:2010.05383):
- **Tang 2025 D1:** $F = 55.8\,\mathrm{T}$ ($n = 2.698\times 10^{12}\,\mathrm{cm}^{-2}$ for $g_s=2$), $B_{\mathrm{onset}}\approx 3\,\mathrm{T}$ ($\mu_q = 3300\,\mathrm{cm^2/(V\cdot s)}$, $\Gamma=0.797\,\mathrm{meV}$), $T=2\,\mathrm{K}$, $R_{xx}\approx 420\text{--}750\,\mathrm{k}\Omega$, $\Delta R_{xx}\approx 80\text{--}120\,\mathrm{k}\Omega$ ($\Delta R/R \approx 15\text{--}25\%$), $S_{xx}\approx \pm 4000\,\mu\mathrm{V/K}$ ($\pm 46.4\,k_B/e$, $V_S\approx \pm 4\,\mu\mathrm{V}$, $I_S\approx \pm 5\,\mathrm{pA}$ for $\Delta T\approx 0.8\text{--}1.0\,\mathrm{mK}$), vanishing above $\sim 5\,\mathrm{K}$.
- **Wang 2021 D#1:** $F = 48.6\,\mathrm{T}$ ($n = 2.350\times 10^{12}\,\mathrm{cm}^{-2}$), $m^*=0.22\,m_e$, $\mu_q=1100\,\mathrm{cm^2/(V\cdot s)}$ ($\Gamma=2.392\,\mathrm{meV}$), low-$T$ activated gap $\Delta = 12.8\,\mathrm{meV}$ ($\Delta_a = \Delta/2 = 6.4\,\mathrm{meV}$), $T=1.8\,\mathrm{K}$, $R_{xx}\sim 100\,\mathrm{M}\Omega$, $R_{\mathrm{osc}}\sim 60\,\mathrm{M}\Omega$.
- **Wang 2021 D#2 (quantized regime):** $F = 23.0\,\mathrm{T}$ ($n = 1.112\times 10^{12}\,\mathrm{cm}^{-2}$), $m^*=0.17\,m_e$, $B_{\mathrm{onset}}\approx 0.5\,\mathrm{T}$ ($\mu_q\approx 20000\,\mathrm{cm^2/(V\cdot s)}$, $\Gamma=0.170\,\mathrm{meV}$), $T=0.5\,\mathrm{K}$, $R_{\mathrm{peak}}\sim 100\,\mathrm{M}\Omega$.

### 5.1 Main Ioffe–Larkin benchmark table (`data/summary.json`)

| Sweep | $\alpha_{\mathrm{GC}}, g^*$ | $S_h$ ($\mu$V/K) | $S_{xx}^f$ ($\mu$V/K) | $S_{xy}^f$ ($\mu$V/K) | $S_{xx}^{\mathrm{tot}}$ ($\mu$V/K) | Rev? | $\Delta R_{\mathrm{tot}}$ ($\Omega$) | $\Delta R/R$ |
|---|---|---:|---:|---:|---:|---|---:|---:|
| `D1_act_a1.0_g2` | 1.0, 2 | 3286.2 | $[-0.19, +3.69]$ | $[-12.47, +12.16]$ | $[3285.5, 3289.4]$ | No | 593.5 | $9.9\times 10^{-4}$ |
| `D1_act_a0.5_g2` | 0.5, 2 | 3286.2 | $[+1.58, +1.87]$ | $[-0.27, +1.91]$ | $[3287.4, 3287.7]$ | No | 47.9 | $8.0\times 10^{-5}$ |
| `D1_act_a0.3_g2` | 0.3, 2 | 3286.2 | $[+1.56, +1.60]$ | $[-0.63, +2.86]$ | $[3287.2, 3287.7]$ | No | 6.8 | $1.1\times 10^{-5}$ |
| `D1_sym_a1.0_g0` | 1.0, 0 | 0 | $[-0.41, +6.09]$ | $[-17.45, +17.38]$ | $[-0.41, +6.09]$ | Yes (barely) | 807.4 | $1.3\times 10^{-3}$ |
| `D1_sym_a1.0_g2` | 1.0, 2 | 0 | $[-0.19, +3.69]$ | $[-12.47, +12.16]$ | $[-0.19, +3.69]$ | Yes (barely) | 593.5 | $9.9\times 10^{-4}$ |
| `D1_sym_mu1100_a1.0_g2` | 1.0, 2 | 0 | $[+1.14, +1.83]$ | $[-3.43, +3.63]$ | $[+1.14, +1.83]$ | No | 188.5 | $3.1\times 10^{-4}$ |
| `D1_sym_gs1_a1.0` | 1.0, 0 ($g_s$=1) | 0 | $[-0.41, +6.09]$ | $[-17.45, +17.38]$ | $[-0.41, +6.09]$ | Yes (barely) | 1614.8 | $2.7\times 10^{-3}$ |
| `D1_T1.0K_a1.0_g2` | 1.0, 2 | 0 | $[-0.17, +2.09]$ | $[-7.78, +7.59]$ | $[-0.17, +2.09]$ | Yes (barely) | 619.3 | $1.0\times 10^{-3}$ |
| `D1_T3.0K_a1.0_g2` | 1.0, 2 | 0 | $[+0.16, +4.80]$ | $[-14.79, +14.25]$ | $[+0.16, +4.80]$ | No | 544.5 | $9.1\times 10^{-4}$ |
| `D1_T5.0K_a1.0_g2` | 1.0, 2 | 0 | $[+1.75, +6.46]$ | $[-14.51, +14.57]$ | $[+1.75, +6.46]$ | No | 403.2 | $6.7\times 10^{-4}$ |
| `W21_D1_act_a1.0_g2` | 1.0, 2 | 3641.7 | $[+1.14, +1.89]$ | $[-3.27, +2.83]$ | $[3642.3, 3643.2]$ | No | 237.0 | $2.4\times 10^{-6}$ |
| `W21_D2_sym_a1.0_g0` | 1.0, 0 | 0 | $[-1.84, +9.15]$ | $[-18.74, +18.81]$ | $[-1.84, +9.15]$ | Yes | 898.8 | $9.0\times 10^{-6}$ |
| `W21_D2_sym_a0.3_g0_sc` | 0.3, 0 (pin) | 0 | $[+0.35, +4.18]$ | $[-18.86, -5.60]$ | $[+0.35, +4.18]$ | No | 115.5 | $1.2\times 10^{-6}$ |
| `W21_D2_sym_a0.3_g0_lin` | 0.3, 0 (lin) | 0 | $[-0.92, +3.56]$ | $[-18.01, +18.26]$ | $[-0.92, +3.56]$ | Yes | 226.7 | $2.3\times 10^{-6}$ |
| **Expt: Tang 2025 D1** | — | — | — | — | **$\approx \pm 4000$** | **Yes (sym.)** | **$8\text{--}12\times 10^4$** | **$0.15\text{--}0.25$** |
| **Expt: Wang 2021 D#1** | — | — | — | — | — | — | **$6\times 10^7$** | **$\sim 0.6$** |

### 5.2 Diagnostics: why simple tweaks fail to close the gap
1. **Zero-Drude-slope / flat-band-edge test (`quick_verifications.json`):** Subtracting the smooth Drude slope $\alpha_{xx}^{\mathrm{Drude}} = g_s\frac{\pi^2}{3}\frac{k_B T}{2\Gamma(1+\omega_c^2\tau^2)}$ shifts D1 ($g^*=0$) only from $[-0.422, +6.091]\,\mu\mathrm{V/K}$ to $[-0.590, +5.780]\,\mu\mathrm{V/K}$ (even keeping $\alpha_{xx}^{\mathrm{osc}}$ alone without Hall entropy gives $[-7.27, +8.03]\,\mu\mathrm{V/K}$, still $500\times$ too small!).
2. **Hypothetical zero-Hall compensated neutral band (`summary.json`):** Setting $\sigma_{xy}^f = \alpha_{xy}^f = 0$ ($S_{xx} = \alpha_{xx}^f/\sigma_{xx}^f$) at D1 ($T=2\,\mathrm{K}$) yields $[-40.2, +42.0]\,\mu\mathrm{V/K}$ ($\Gamma=0.8\,\mathrm{meV}$), $[-83.0, +85.3]$ ($0.4$), $[-135.6, +139.4]$ ($0.2$), and $[-193.8, +199.3]\,\mu\mathrm{V/K}$ ($0.1\,\mathrm{meV}$) — still $20\times$ below $\pm 4000\,\mu\mathrm{V/K}$!
3. **Zeeman enhancement $E_Z/\hbar\omega_c^f = g^* m^*/(2 m_e \alpha_{\mathrm{GC}})$ (`extra_checks.json`):** Reducing $\alpha_{\mathrm{GC}} = 1.0 \to 0.5 \to 0.3$ raises $E_Z/\hbar\omega_c^f$ from $0.22\to 0.44\to 0.73$ ($g^*=2$) and $0.66\to 1.32\to 2.20$ ($g^*=6$), eliminating $S_{xx}^f$ zero crossings while producing a spin-zero dip in $S_{xy}^f$ near $E_Z/\hbar\omega_c^f \approx 0.5$ (`[-3.1, +2.6]` at $\alpha_{\mathrm{GC}}=0.5, g^*=2$, rebounding to `[-7.0, +7.0]` at $g^*=6$).
4. **Activated-gap modulation $\Delta_h \to \Delta_h - \delta\mu_f(B)$ (beyond minimal fixed-$n_h$ IL):** For fixed gate-determined density $n_h = n_f = n$ (capacitor shifts are $\delta n/n \sim 10^{-3}$ for $10\,\mathrm{nm}$ hBN and $\delta\mu_f = 2\,\mathrm{meV}$), $\tilde\mu_h$ is fixed by $n_h$ independently of $\tilde\mu_f$ ($a_0$ absorbs $\delta\mu_f$). Even if an external reservoir/contact barrier directly coupled $\Delta_h$ to $\delta\mu_f$ ($\delta\mu_{f,\mathrm{pp}}=0.816\,\mathrm{meV}$ in D1), $R_h\propto e^{\Delta_h/k_B T}$ would oscillate by $114\times$ (vs $1.2\times$ observed), while matching $20\%$ $R_{xx}$ oscillations ($\delta\mu_h = 0.017\,\mathrm{meV}$) yields $\delta S_{h,\mathrm{pp}} = 17.1\,\mu\mathrm{V/K}$ on a $+3286\,\mu\mathrm{V/K}$ offset — never reversing sign!
5. **Temperature-dependence mismatch:** At $\alpha_{\mathrm{GC}}=1$, the spinon $S_{xx}^f$ peak-to-peak amplitude *grows* slightly from $2.25\,\mu\mathrm{V/K}$ ($1\,\mathrm{K}$) to $4.88\,\mu\mathrm{V/K}$ ($4\,\mathrm{K}$) and $4.72\,\mu\mathrm{V/K}$ ($5\,\mathrm{K}$), and $S_{xy}^f$ remains $\pm 14.5\,\mu\mathrm{V/K}$ at $5\,\mathrm{K}$ (consistent with $\hbar\omega_c(8\,\mathrm{T})/k_B = 48.8\,\mathrm{K}$), whereas Tang et al. observe $V_S$ vanishing by $5\,\mathrm{K}$ (requiring either larger $m^*$, smaller $\alpha_{\mathrm{GC}}$, or a separate $T$-dependent origin such as thermally activated/gap-scale physics).

---

## 6. Falsifiable Experimental Tests & Reproducibility

**Experimental discriminants of the minimal $U(1)$ spin-charge-separated theory:**
1. **$B$-antisymmetrized Nernst $S_{xy}(B)$:** Must be $3\text{--}5\times$ larger than the spinon $S_{xx}^f$ oscillation, reverse sign symmetrically twice per period even where $S_{xx}^f$ does not, and exhibit spin-zero nodes tuned by $E_Z/\hbar\omega_c^f = g^* m^*/(2m_e\alpha_{\mathrm{GC}})$ under tilted magnetic field!
2. **Independent $S_{xx}(T)$ offset vs oscillation:** With activated holons, $S_{xx}(B,T) = S_h(T) + S_{xx}^f(B,T)$ must sit on a positive $S_h(T)\propto \Delta_h/eT$ offset of $\sim 3\text{--}4\,\mathrm{mV/K}$ with tiny ($\sim 1\text{--}10\,\mu\mathrm{V/K}$) oscillations, *not* oscillate symmetrically across zero at $\pm 4\,\mathrm{mV/K}$.
3. **Thermal conductivity $\kappa_{xx}$ & Wiedemann–Franz violation:** Open-circuit $\kappa_{xx} = \kappa_{h,xx} + \kappa_{f,xx} \approx \kappa_{f,xx}$ remains metallic ($\sim \frac{\pi^2 k_B^2 T}{3e^2}\sigma_{xx}^f$) with large QOs despite $R_{xx} > 100\,\mathrm{M}\Omega$.
4. **Low-$T$ period shift:** Clean 2D samples should show $F_{\mathrm{meas}}(T\ll \omega_c^f) = F_{\mathrm{true}} = \alpha_{\mathrm{GC}}\,F_{\mathrm{meas}}(T\gg\omega_c^f)$ (i.e., the measured frequency *decreases* by $\alpha_{\mathrm{GC}}$ as $T$ drops into the pinning regime), together with the $O(1)$ gauge-stiffness contribution to $S_{xx}^K$.

**Files & exact reproduction command (1 CPU core, ~4 min 01 s, <200 MB RAM):**
- `submission/PC-011132/verify_il_algebra.py` $\to$ `data/il_algebra.json`
- `submission/PC-011132/solve_wte2_thermopower.py` $\to$ `data/summary.json`, `data/sweep_*.json`, `data/pinning_staircase.json`
- `submission/PC-011132/extra_checks.py` $\to$ `data/extra_checks.json`
- `submission/PC-011132/quick_verifications.py` $\to$ `data/quick_verifications.json`
- Command: `bash submission/PC-011132/reproduce_all.sh`

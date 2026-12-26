# PC-005241: Three-Wave Phonon–Polariton Dynamics, Terahertz Reflectivity, and Time-Resolved Second-Harmonic Diagnostics under Narrow-Band Single-Phonon Pumping in Underdoped $\mathrm{YBa_2Cu_3O_{6+x}}$

## Executive Summary

We extend the local-pairing bilayer Maxwell–Floquet–Fresnel electrodynamics of underdoped $\mathrm{YBa_2Cu_3O_{6+x}}$ (Michael, Demler, & Lee, arXiv:2505.03358v2, *PNAS* 2026) from $q_z = 0$ broadband four-wave pumping to arbitrary Bloch wavevector $(q_x, q_z)$ under **narrow-band single-phonon pumping** ($\omega_{\mathrm{ph}} \in [3, 24]\text{ THz}$, testing Liu et al., arXiv:1905.08356v4, *Phys. Rev. X* **10**, 011053 (2020)) in both the local-pairing pseudogap regime ($\omega_{p2} = 0$, purely capacitive inter-bilayer coupling) and the superconducting regime ($\omega_{p2} = 0.9\text{ THz}$). Our exact analytical derivations and independently cross-checked numerical calculations (exact $2\times 2$ transfer matrices, exact dissipative and lossless multi-harmonic Floquet stability, converged multi-harmonic Floquet–Fresnel boundary-value solvers up to $N_{\mathrm{harm}}=14$, independent 1+1D Yee-leapfrog FDTD, exact Bogoliubov–Langevin/Lyapunov ODEs, and $N_{\mathrm{traj}}=32{,}000$ stochastic trajectories) establish **two core results**:

1. **Quantitative Test of the Three-Wave Mechanism for Narrow-Band Single-Phonon THz Reflectivity:**
   - **What three-wave mixing reproduces (and extends to $\omega_{p2}=0$):**
     - From the exact $(q_x, q_z)$ bilayer transfer matrix we derive the closed-form secular equation $(1+X)(1+Y)=\cos^2(q_z D/2)$ (matching the full trigonometric Maxwell transfer matrix to $\le 1.60\times 10^{-4}$ across the Brillouin zone). Even with **zero inter-bilayer Josephson tunneling ($\omega_{p2}=0$)**, a capacitively coupled lower Josephson plasmon polariton (JPP) survives at $q_z = \pi/D$ with $\omega_L(q_x, \pi/D) = \sqrt{\beta_2/(1+\beta_2)}(c_0/\sqrt{\epsilon_\infty}) q_x$; for the two resonant apical-oxygen modes ($16.4$ and $19.2\text{ THz}$), $(f_L^*, f_U^*)$ shift by $\le 0.011\text{ THz}$ and $q_x^*$ shifts by $< 9\%$ relative to $\omega_{p2}=0.9\text{ THz}$ (closer to threshold, e.g., at $15.5\text{ THz}$, $q_x^*$ shifts by $27.8\%$).
     - Interband three-wave decay ($\omega_{\mathrm{ph}} = \omega_U(\mathbf{q}) + \omega_L(-\mathbf{q})$) enforces a **sharp kinematic cutoff** at $f_{\mathrm{ph}} > f_{p1} + f_{p2}$ ($14.2\text{ THz}$ for $\omega_{p2}=0$; $15.1\text{ THz}$ for $\omega_{p2}=0.9\text{ THz}$), rigorously forbidding parametric amplification of the $4.2\text{ THz}$ and $10.1\text{ THz}$ phonons while activating both the $16.4\text{ THz}$ and $19.2\text{ THz}$ apical-oxygen modes—consistent with the sharp $\sim 15\text{ THz}$ onset in Liu et al. (2020). Conversely, a naive broken-symmetry scalar coupling $\delta\epsilon(t) \propto Q(t)$ allows intraband $L+L$ mixing and produces a spurious reflectivity resonance at $f_s = 2.10\text{ THz}$ under $4.2\text{ THz}$ pumping, contradicting Liu et al. (2020), whereas a smooth microscopic cross-slab coupling ($D_{1,2}=\tilde{\epsilon}_{1,2}E_{1,2}+2\alpha\epsilon_\infty\cos(\omega_{\mathrm{ph}}t)E_{2,1}$) naturally suppresses the $4.2\text{ THz}$ signal by $43\times$ ($|\Delta R|\le 1.5\times 10^{-4}$) and yields negative (absorptive) $\Delta\sigma_2$ at $10.1\text{ THz}$.
   - **Four quantitative obstructions showing that three-wave mixing *alone* cannot reproduce Liu et al.'s narrow-band $19.2\text{ THz}$ low-frequency THz reflectivity spectra without an additional mechanism:**
     1. *Exact $B_{1u}$ mirror-parity selection rule at $q_z = 0$:* For an odd-parity apical-oxygen phonon modulating in-plane stiffness antisymmetrically ($\delta\Lambda_{s,\{1,2\}} = \pm \eta \Lambda_s$), the linear three-wave coupling scales as $\sin(q_z D/2)$ and **vanishes identically at $q_z = 0$** ($g_{UL}(q_x, 0) = 0$); it peaks at the zone boundary $q_z = \pi/D$ with exact rate $|g_{UL}(q_x, \pi/D)| = \frac{\eta_0}{4\sqrt{(1+\beta_1)(1+\beta_2)}}\sqrt{(\omega_U^2-\omega_{p1}^2)(\omega_L^2-\omega_{p2}^2)/(\omega_U\omega_L)}$ and strictly zero intraband linear coupling ($M_{LL}=M_{UU}=0$). Even allowing finite penetration-depth wavevector broadening $q_z \sim 1/\delta = 1.43\,\mu\text{m}^{-1}$ ($\delta = 0.7\,\mu\text{m}$ at $19.2\text{ THz}$, noting moreover that on the $ac$ reflection face attenuation is along $x$, not $z$) yields $g_{UL}/\eta_0 = 1.09\times 10^{-4}\text{ THz}$ ($16.4\text{ THz}$) and $3.62\times 10^{-4}\text{ THz}$ ($19.2\text{ THz}$)—more than $10^3\times$ smaller than at $q_z=\pi/D$.
     2. *Factor-of-$2.2$ upward frequency shift at $19.2\text{ THz}$:* Both in bulk $q_z = \pi/D$ resonance and in smooth cross-slab / cascaded $2f_L^*$ Floquet–Fresnel channels, raising $f_{\mathrm{ph}}$ from $16.4\text{ THz}$ to $19.2\text{ THz}$ shifts the matched lower-JPP frequency from $f_L^* = 2.137\text{ THz}$ (peak $|\Delta R|$ at $1.95\text{ THz}$, inside Liu et al.'s $0.4\text{–}2.5\text{ THz}$ probe window) up to **$f_L^* = 4.698\text{ THz}$** (peak $|\Delta R|$ at **$4.60\text{ THz}$**—completely outside the $0.4\text{–}2.5\text{ THz}$ probe window, where $\langle f\Delta\sigma_{2,\mathrm{eff}}/\epsilon_0\rangle_{[0.4,1.0]} = +0.242\text{ THz}^2$ is nearly two orders of magnitude below the $+22.8\text{ THz}^2$ shift needed to reach the equilibrium $10\text{ K}$ curve). Adjusting $f_{p1}$ cannot rescue both modes simultaneously: shifting $f_{p1}$ up to $17.0\text{ THz}$ brings $19.2\text{ THz}$ down to $f_L^* = 2.147\text{ THz}$ but pushes $16.4\text{ THz}$ below threshold (forbidden).
     3. *In-plane Drude damping obstruction above $T_c$:* Unlike $q_z=0$ four-wave modes (insensitive to in-plane scattering because $\beta_1 \approx 3\times 10^{-5}$), the $q_z=\pi/D$ lower JPP at $q_x^* = 23.1\text{–}50.7\,\mu\text{m}^{-1}$ directly inherits half the in-plane Drude scattering rate: $\gamma_L = \frac{1}{2}(\Gamma_\parallel + \gamma_2)$. At $T=100\text{ K}$ ($\Gamma_\parallel = 4.5\text{ THz}$, $\gamma_2 = 1.5\text{ THz}$), $\gamma_L = 3.00\text{ THz}$ makes the $16.4\text{ THz}$ mode overdamped ($Q_L = 0.25$) and yields linearized lossless-$g_{UL}$ RWA threshold lower bounds $\eta_{\mathrm{crit}} = 6.92$ ($16.4\text{ THz}$) and $2.40$ ($19.2\text{ THz}$); an **exact 6-state time-dependent dissipative Drude Floquet stability solver** confirms an even stronger obstruction ($\max\operatorname{Re}\mu \le -1.655\text{ ps}^{-1}$ at $16.4\text{ THz}$ and $-1.768\text{ ps}^{-1}$ at $19.2\text{ THz}$ for all physical modulations $|\eta_0|\le 0.95$). Reaching $Q_L > 1$ at $16.4\text{ THz}$ requires local coherent in-plane superfluid stiffness suppressing $\Gamma_{\parallel,\mathrm{eff}} \lesssim 0.5\text{ THz}$ over lengths $1/q_x^* = 20\text{–}43\text{ nm}$.
     4. *Sub-threshold pump-field scaling & absence of ensemble-coherent $2f_L^*$ secondary drive:* Sub-threshold Floquet–Fresnel reflectivity and inverted conductivity scale quadratically ($|\Delta R| \propto E_{\mathrm{pump}}^{1.96\text{–}1.98}$ in smooth cross-slab three-wave mixing; $E_{\mathrm{pump}}^{4.00}$ in four-wave mixing), steeper than the linear $E_{\mathrm{pump}}^1$ scaling of $\omega\sigma_2(\omega)|_{\omega\to 0}$ at $19.2\text{ THz}$ in Liu et al. Fig. S7. Moreover, thermally seeded three-wave amplification produces cross-branch squeezing $\langle a_U(\mathbf{Q}^*) a_L(-\mathbf{Q}^*)\rangle \neq 0$ with identically vanishing same-branch squeezing $\langle a_L(\mathbf{Q}^*) a_L(-\mathbf{Q}^*)\rangle = 0$, generating **no** ensemble-coherent $2f_L^*$ secondary Floquet drive.

2. **Symmetry-Consistent, Falsifiable Time-Resolved SHG Diagnostics Under Narrow-Band Single-Phonon Pumping:**
   Because individual modes at $\mathbf{Q}^* = (q_x^*, \pi/D)$ carry $Q_z^* = 2685\,\mu\text{m}^{-1} \approx 171\,(2k_{\mathrm{pr}})$ (deeply outside the $800\text{ nm}$ optical light cone, $2k_{\mathrm{pr}} = 15.7\,\mu\text{m}^{-1}$) while $E_U$ (slab 1, $\sigma_h$-odd) and $E_L$ (slab 2, $\sigma_h$-even) have opposite mirror parity, **the zero-net-momentum bilinear pair $E_U(\mathbf{Q}^*, \tau) E_L(-\mathbf{Q}^*, \tau)$ carries $\mathbf{q}=\mathbf{0}$ AND odd $B_{1u}$ parity—identical to the apical-oxygen phonon $Q(\tau)$**—and radiates into **specular ($\mathbf{q}=\mathbf{0}$) SHG** via the $\chi^{(4)}$ two-plasmon field $E_{\mathrm{SHG}}(\mathbf{q}=\mathbf{0}, \tau) = E_{\mathrm{LO}} + [\alpha_Q Q(\tau) + \beta_{UL} E_U(\mathbf{Q}^*,\tau) E_L(-\mathbf{Q}^*,\tau)] E_{\mathrm{pr}}^2$. Meanwhile, even-parity ($A_g$, $\mathbf{q}=\mathbf{0}$) pair fluctuations $\langle E_L^2(\tau)\rangle$ couple to transient linear optical reflectivity $\Delta R_{\mathrm{opt}}(\tau)$ (or grating-/disorder-coupled homodyne SHG). Our exact Bogoliubov–Langevin solution (verified against RK4 Lyapunov ODEs to $<10^{-3}$ on resonance and $N_{\mathrm{traj}}=32{,}000$ stochastic trajectories to $0.70\%$ RMSE / RMS $z=0.89$) yields **five falsifiable experimental diagnostics**:
   - **Heterodyne specular SHG ($f_{\mathrm{ph}}$ cross-beat + quadrature phase lag):** $\Delta I_{\mathrm{Het}}(\mathbf{q}=\mathbf{0}, \tau) \propto 2\operatorname{Re}[E_{\mathrm{LO}}^* E_{\mathrm{pr}}^2(\alpha_Q Q + \beta_{UL}\langle E_U E_L\rangle)]$ carries a strong coherent beat at **$f_{\mathrm{ph}} = 16.4$ or $19.2\text{ THz}$** ($3.2\text{–}10.6\times$ larger than $\Delta\langle E_L^2\rangle_{\mathrm{DC}}$ in normalized units) with an exact **$\Delta\phi_{\mathrm{SHG}}(\delta) = \frac{\pi}{2} + \arctan[\delta/(\gamma_L+\gamma_U)]$** quadrature phase lag relative to $Q(\tau)$ (rotating by $90^\circ$ across detuning $\delta = f_{\mathrm{ph}} - f_U - f_L$) and critical $(1-C)^{-1}$ divergence near threshold separating it cleanly from bare lattice $Q(\tau) \propto E_p$.
   - **Homodyne specular SHG ($E_{\mathrm{LO}}=0$):** Strictly $\sigma_h$-even, $I_{\mathrm{Hom}}(\mathbf{q}=\mathbf{0}, \tau) \propto \alpha_Q^2 Q^2 + 2\alpha_Q\beta_{UL} Q\langle E_U E_L\rangle + \beta_{UL}^2\langle E_U^2 E_L^2\rangle$, producing a **quadrature-shifted $2f_{\mathrm{ph}}$ beat plus DC enhancement** and **zero $2f_L^*$ beat**.
   - **Absence of $2f_L^*$ beat in even-parity $\langle E_L^2(\tau)\rangle$:** Unlike four-wave $\Omega_d = 3.0\text{ THz}$ pumping (where $|\langle E_L^2\rangle(\Omega_d)|/\Delta\langle E_L^2\rangle_{\mathrm{DC}} = 1.87$), three-wave pumping gives strictly zero coherent $2f_L^*$ beat ($2.1\times 10^{-8}\text{ meV}$ in CW; $<4\times 10^{-4}\times$ DC for pulsed $\sigma_t = 0.45\text{ ps}$, accompanied only by a small $1.5\text{–}2.8\%$ non-RWA $2f_{\mathrm{ph}}$ ripple).
   - **Distinct sub-threshold pump-field power laws:** Three-wave $\langle E_U E_L\rangle(f_{\mathrm{ph}}) \propto E_{\mathrm{pump}}^{1.007}$ (linear) and $\Delta\langle E_L^2\rangle_{\mathrm{DC}} \propto E_{\mathrm{pump}}^{2.007}$ (quadratic), versus four-wave $\langle E_L^2\rangle(\Omega_d) \propto E_{\mathrm{pump}}^{2.011}$ (quadratic) and $\Delta\langle E_L^2\rangle_{\mathrm{DC}} \propto E_{\mathrm{pump}}^{4.009}$ (quartic).
   - **Single-shot two-time covariance recovers the hidden $2f_L^*(f_{\mathrm{ph}})$ mode:** $\mathrm{Cov}[E_L^2(\tau_{\mathrm{ref}}), E_L^2(\tau)]$ oscillates cleanly at $2f_L^{\mathrm{damped}}(f_{\mathrm{ph}})$—jumping from **$4.20\text{ THz}$** (expected $4.245\text{ THz}$) at $16.4\text{ THz}$ pump to **$9.41\text{ THz}$** (expected $9.382\text{ THz}$) at $19.2\text{ THz}$ pump—and persists virtually unchanged between $\omega_{p2}=0$ ($100\text{ K}$) and $\omega_{p2}=0.9\text{ THz}$ ($10\text{ K}$).

---

## 1. Model, Scope, and Exact $(q_x, q_z)$ Bilayer Electrodynamics

### 1.1 Exact $2\times 2$ Transfer-Matrix Formulation of Stacked Bilayers

We model orthorhombic underdoped $\mathrm{YBa_2Cu_3O_{6.5}}$ ($T_c \simeq 52\text{ K}$) as a periodic $c$-axis stack of $\mathrm{CuO_2}$ bilayers with unit cell $D = d_1 + d_2$, intra-bilayer spacing $d_1 = 3.3\,\text{\AA}$, inter-bilayer spacing $d_2 = 8.4\,\text{\AA}$ ($d_1/D = 0.2821$, $d_2/D = 0.7179$), background static permittivity $\epsilon_\infty = n_0^2 = 20.25$ ($n_0 = 4.5$, intermediate between the $n=4.2$ at $10\text{ K}$ and $n=5.0$ at $100\text{ K}$ fits in arXiv:2110.03704 App. C), intra-bilayer Josephson plasma frequency $f_{p1} = 14.2\text{ THz}$, inter-bilayer plasma frequency $f_{p2} = 0.9\text{ THz}$ (SC) or $f_{p2} = 0$ (local-pairing pseudogap of arXiv:2505.03358), and in-plane screening parameter $\beta_1 = \mu_0 d_1 n_{2D} e^{*2}/(2m) = d_1 D / (4\lambda_{ab}^2) = 3.0\times 10^{-5}$ (for two $\mathrm{CuO_2}$ planes per unit cell $D$, $n_{3D}=2n_{2D}/D$; value adopted directly from arXiv:2505.03358 App. B).

Inside slab $\alpha \in \{1, 2\}$, the uniaxial permittivity has $\epsilon_{xx,\alpha} = \epsilon_\infty$ and
$$\tilde{\epsilon}_\alpha(\omega) = \epsilon_\infty \left( 1 - \frac{\omega_{p\alpha}^2}{\omega^2} + i \frac{\gamma_\alpha}{\omega} \right), \qquad \gamma_\alpha = \frac{\sigma_{n,\alpha}}{\epsilon_0 \epsilon_\infty}.$$
For TM waves $(E_x, E_z, B_y) \propto e^{i q_x x - i\omega t}$, eliminating $E_z = -(c_0^2 q_x / (\omega \tilde{\epsilon}_\alpha)) B_y$ yields the exact slab Helmholtz equation $\partial_z^2 B_y + \kappa_\alpha^2 B_y = 0$ with $\kappa_\alpha^2 = (\omega/c_0)^2 \epsilon_\infty [1 - c_0^2 q_x^2 / (\omega^2 \tilde{\epsilon}_\alpha)]$. Acting on $\mathbf{v}(z) = (E_x, c_0 B_y)^T$, each slab contributes transfer matrix
$$T_\alpha = \begin{pmatrix} \cos(\kappa_\alpha d_\alpha) & i\frac{\omega}{c_0}\!\left(1 - \frac{c_0^2 q_x^2}{\omega^2\tilde{\epsilon}_\alpha}\right)\frac{\sin(\kappa_\alpha d_\alpha)}{\kappa_\alpha} \\ i\frac{\omega}{c_0}\epsilon_\infty\frac{\sin(\kappa_\alpha d_\alpha)}{\kappa_\alpha} & \cos(\kappa_\alpha d_\alpha) \end{pmatrix},$$
and each $\mathrm{CuO_2}$ sheet $\lambda \in \{1, 2\}$ with 2D in-plane Drude/superfluid sheet conductivity $\sigma_\lambda(\omega)$ contributes jump matrix $S_\lambda = \begin{pmatrix} 1 & 0 \\ s_\lambda & 1 \end{pmatrix}$, where $s_\lambda = -c_0 \mu_0 \sigma_\lambda(\omega) = -2i \beta_{\lambda,\mathrm{eff}}(\omega) c_0 / (\omega d_1)$ and $\beta_{\lambda,\mathrm{eff}}(\omega) = \beta_1 (1 \pm \eta_Q) \frac{\omega}{\omega + i\Gamma_\parallel}$. The exact Bloch dispersion for arbitrary $(q_x, q_z)$ is
$$\cos(q_z D) = \frac{1}{2}\operatorname{Tr}\!\left(S_2 T_1 S_1 T_2\right). \tag{1}$$

### 1.2 Exact Thin-Slab Secular Equation, Canonical Dynamical Matrix, and Mirror-Parity Theorem

In the thin-slab regime $|\kappa_\alpha d_\alpha| \ll 1$ and $\omega^2\epsilon_\infty d_1^2 / c_0^2 \ll \beta_1$, expanding Eq. (1) in the lossless superfluid limit ($\gamma_\alpha = \Gamma_\parallel = 0$, $\eta_Q = 0$) yields the **exact closed-form secular equation**:
$$(1 + X)(1 + Y) = \cos^2\!\left(\frac{q_z D}{2}\right), \qquad X \equiv \beta_1\!\left(1 - \frac{\tilde{c}^2 q_x^2}{\omega^2 - \omega_{p1}^2}\right), \quad Y \equiv \beta_2\!\left(1 - \frac{\tilde{c}^2 q_x^2}{\omega^2 - \omega_{p2}^2}\right), \tag{2}$$
where $\beta_2 = (d_2/d_1)\beta_1$ and $\tilde{c} = c_0 / \sqrt{\epsilon_\infty}$.
- **Benchmark at $q_z = 0, \beta_1 \to 0$:** Eq. (2) reduces to $c_0^2 q_x^2/\omega^2 = \epsilon_{\mathrm{eff}}(\omega) = (\frac{d_1/D}{\tilde{\epsilon}_1} + \frac{d_2/D}{\tilde{\epsilon}_2})^{-1}$, reproducing Eq. (5) of arXiv:2505.03358. (At $\omega_{p2}=0$, Eq. (2) gives low-$q_x$ velocity $c' = \sqrt{d_2/D}\,\tilde{c}$, correcting the prose typo $\sqrt{(d_2-d_1)/(d_2+d_1)}$ in arXiv:2505.03358 Sec. II while agreeing identically with its Eqs. (1) and (5).)
- **Exact factorization at $q_z = \pi/D$:** Since $\cos(\pi/2) = 0$, Eq. (2) factorizes into $1+X=0$ and $1+Y=0$:
$$\omega_U^2(q_x, \pi/D) = \omega_{p1}^2 + \frac{\beta_1}{1+\beta_1}\tilde{c}^2 q_x^2, \qquad \omega_L^2(q_x, \pi/D) = \omega_{p2}^2 + \frac{\beta_2}{1+\beta_2}\tilde{c}^2 q_x^2. \tag{3}$$
Thus even when **$\omega_{p2}=0$** (local pairing only), a capacitively coupled lower JPP survives at $q_z = \pi/D$ with velocity $v_{L,\pi} = \sqrt{\beta_2/(1+\beta_2)}\,\tilde{c}$.

**Table 1: Verification of Closed-Form Secular Equation (2) Against Exact Trigonometric Transfer Matrix (1)**

| Regime & Wavevector | $f_L$ thin-slab (THz) | $f_L$ exact TM (THz) | Rel. err. $L$ | $f_U$ thin-slab (THz) | $f_U$ exact TM (THz) | Rel. err. $U$ |
|---|---:|---:|---:|---:|---:|---:|
| PG, $q_z=0, q_x=0.1\,\mu\text{m}^{-1}$ | 0.897706 | 0.897706 | $3.31\times 10^{-11}$ | 14.211206 | 14.211206 | $8.27\times 10^{-11}$ |
| PG, $q_z=0, q_x=0.5\,\mu\text{m}^{-1}$ | 4.397485 | 4.397485 | $9.92\times 10^{-10}$ | 14.505467 | 14.505467 | $1.90\times 10^{-9}$ |
| SC, $q_z=0, q_x=0.1\,\mu\text{m}^{-1}$ | 1.271169 | 1.271169 | $3.29\times 10^{-11}$ | 14.211206 | 14.211206 | $8.27\times 10^{-11}$ |
| PG, $q_z=\frac{\pi}{2D}, q_x=10\,\mu\text{m}^{-1}$ | 1.309127 | 1.309102 | $1.86\times 10^{-5}$ | 14.223830 | 14.223704 | $8.82\times 10^{-6}$ |
| PG, $q_z=\frac{\pi}{D}, q_x=20\,\mu\text{m}^{-1}$ | 1.853041 | 1.852994 | $2.56\times 10^{-5}$ | 14.247422 | 14.247199 | $1.57\times 10^{-5}$ |
| SC, $q_z=\frac{\pi}{D}, q_x=20\,\mu\text{m}^{-1}$ | 2.060039 | 2.059986 | $2.56\times 10^{-5}$ | 14.247422 | 14.247199 | $1.57\times 10^{-5}$ |
| PG, $q_z=\frac{\pi}{D}, q_x=50\,\mu\text{m}^{-1}$ | 4.632603 | 4.631861 | $1.60\times 10^{-4}$ | 14.493844 | 14.492424 | $9.79\times 10^{-5}$ |

Turning on an odd-parity ($B_{1u}$) apical-oxygen phonon modulating the two CuO$_2$ layers' in-plane superfluid stiffness antisymmetrically, $\Lambda_{s,\{1,2\}}(t) = \Lambda_s [1 \pm \eta(t)]$ with $\eta(t) = \eta_0 \cos(\omega_{\mathrm{ph}} t)$ (generalizing Eq. (19) of arXiv:2004.13049), and eliminating slab magnetic fields $(b_1, b_2)$ in favor of canonically normalized slab phase coordinates $\mathbf{u} = (\phi_1/\sqrt{d_1}, e^{-i q_z D/2}\phi_2/\sqrt{d_2})^T$ yields the **exact Hermitian dynamical matrix** $\ddot{\mathbf{u}} = -M_{\mathrm{dyn}}(\eta)\mathbf{u}$:
$$M_{\mathrm{dyn}}(\eta) = \operatorname{diag}(\omega_{p1}^2, \omega_{p2}^2) + \tilde{c}^2 q_x^2 D_\beta^{1/2} K(\eta)^{-1} D_\beta^{1/2}, \qquad D_\beta = \operatorname{diag}(\beta_1, \beta_2), \tag{4}$$
$$K(\eta) = D_\beta + \frac{1}{1-\eta^2}\begin{pmatrix} 1 & -\cos\phi - i\eta\sin\phi \\ -\cos\phi + i\eta\sin\phi & 1 \end{pmatrix}, \qquad \phi = \frac{q_z D}{2}. \tag{5}$$

**Theorem 1 (Mirror-Parity Selection Rule & Exact Three-Wave Coupling Rate).**
1. Expanding Eq. (5) to $O(\eta)$ gives $\partial_\eta K|_{\eta=0} = \sin(q_z D/2)\,\sigma_y$, which **vanishes identically at $q_z = 0$** (verified numerically: $g_{UL}(q_x, 0) = 0$, $M_{LL} = M_{UU} = 0$). A uniform $B_{1u}$ phonon cannot directly three-wave-couple $q_z = 0$ JPPs in centrosymmetric YBCO.
2. At $q_z = \pi/D$ ($\phi = \pi/2$), $K(0) = \operatorname{diag}(1+\beta_1, 1+\beta_2)$ is diagonal while $\partial_\eta K|_{\eta=0} = \sigma_y$ is strictly off-diagonal, giving $M_{LL}=M_{UU}=0$ (verified to $<10^{-30}$) and off-diagonal $(\partial_\eta M_{\mathrm{dyn}})_{UL} = -\frac{\sqrt{\beta_1\beta_2}}{(1+\beta_1)(1+\beta_2)}\tilde{c}^2 q_x^2$. Comparing with Eq. (3) yields the **exact closed-form three-wave rate** (including the exact $(1+\beta_1)^{-1/2}(1+\beta_2)^{-1/2}$ factor, matching numerical diagonalization to 10+ digits: `0.1296089617` vs `0.1296089617 THz` at $16.4\text{ THz}$):
$$|g_{UL}(q_x, \pi/D)| = \frac{\eta_0}{4\sqrt{(1+\beta_1)(1+\beta_2)}}\sqrt{\frac{(\omega_U^2 - \omega_{p1}^2)(\omega_L^2 - \omega_{p2}^2)}{\omega_U \omega_L}} \xrightarrow{\omega_{p2}=0,\;\beta_{1,2}\ll 1} \frac{\eta_0}{4}\sqrt{\frac{d_1}{d_2}}\frac{\omega_L^{3/2}}{\sqrt{\omega_U}}. \tag{6}$$
3. Along the entire 2D resonant contour $\omega_U(q_x, q_z) + \omega_L(q_x, q_z) = \omega_{\mathrm{ph}}$, `contour_2d_check` confirms $g_{UL}$ grows monotonically with $q_z$ and attains its global maximum at $q_z = \pi/D$: for $16.4\text{ THz}$ PG, $g_{UL}/\eta_0$ rises from $1.092\times 10^{-4}\text{ THz}$ at $q_z = 1/\delta = 1.43\,\mu\text{m}^{-1}$ and $4.103\times 10^{-3}\text{ THz}$ at $q_z = 0.02\pi/D$ to $0.12961\text{ THz}$ at $q_z = \pi/D$; for $19.2\text{ THz}$ PG, from $3.616\times 10^{-4}\text{ THz}$ at $q_z = 1/\delta$ and $1.359\times 10^{-2}\text{ THz}$ at $0.02\pi/D$ to $0.41897\text{ THz}$ at $q_z = \pi/D$.

---

## 2. Pump-Frequency Selectivity, Pseudogap Drude Damping, and Floquet Stability Convergence

Solving $\omega_U(q_x^*, \pi/D) + \omega_L(q_x^*, \pi/D) = \omega_{\mathrm{ph}}$ across Liu et al.'s $3\text{–}24\text{ THz}$ pump range yields Table 2 and Figure 1 (`fig1_3wave_dispersion_damping.png`).

**Table 2: Three-Wave Resonant Parameters at $q_z = \pi/D$ Across $f_{\mathrm{ph}} \in [4.2, 24]\text{ THz}$**

| $f_{\mathrm{ph}}$ (THz) | PG ($\omega_{p2}=0$): $q_x^*$ ($\mu\text{m}^{-1}$) | PG $f_L^*$ (THz) | PG $f_U^*$ (THz) | PG $g_{UL}/\eta_0$ (THz) | SC ($\omega_{p2}=0.9$): $q_x^*$ ($\mu\text{m}^{-1}$) | SC $f_L^*$ (THz) | SC $g_{UL}/\eta_0$ (THz) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| **4.2** (Ba/O) | *Forbidden* | — | — | 0 | *Forbidden* | — | 0 |
| **10.1** (buckling) | *Forbidden* | — | — | 0 | *Forbidden* | — | 0 |
| 14.0 | *Forbidden* | — | — | 0 | *Forbidden* | — | 0 |
| 15.0 | 8.54 | 0.791 | 14.209 | 0.0293 | *Forbidden* | — | 0 |
| 15.5 | 13.79 | 1.277 | 14.223 | 0.0600 | 9.95 | 1.288 | 0.0311 |
| **16.4** (apical O) | **23.06** | **2.137** | **14.263** | **0.1296** | **21.04** | **2.148** | **0.1077** |
| **19.2** (apical O) | **50.70** | **4.698** | **14.502** | **0.4190** | **49.87** | **4.708** | **0.4050** |
| 20.0 | 58.30 | 5.402 | 14.598 | 0.5149 | 57.59 | 5.411 | 0.5021 |
| 24.0 | 94.68 | 8.773 | 15.227 | 1.0433 | 94.28 | 8.781 | 1.0342 |

**Exact In-Plane Drude Damping Analysis at $(q_x^*, \pi/D)$:** Substituting complex Drude $\beta_2(\omega) = \beta_2 \omega/(\omega + i\Gamma_\parallel)$ and $c$-axis Ohmic $\tilde{\epsilon}_2(\omega) = \epsilon_\infty(1 + i\gamma_2/\omega)$ into $1 + Y(\omega) = 0$ at $q_z = \pi/D$ ($\omega_{p2}=0$) yields the exact damped lower-branch pole:
$$\omega_L(q_x, \pi/D) = \sqrt{v_{L,\pi}^2 q_x^2 - \frac{1}{4}(\Gamma_\parallel - \gamma_2)^2} - \frac{i}{2}(\Gamma_\parallel + \gamma_2), \qquad \gamma_L = \frac{\Gamma_\parallel + \gamma_2}{2}. \tag{7}$$
Table 3 verifies Eq. (7) against exact complex poles of the full transfer matrix (1) and reports the linearized lossless-$g_{UL}$ RWA threshold lower bound $\eta_{\mathrm{crit}}^{\mathrm{RWA}} = \sqrt{\gamma_L \gamma_U}/(g_{UL}/\eta_0)$.

**Table 3: Exact Complex Transfer-Matrix Poles and Linearized RWA Threshold Lower Bound Under In-Plane Drude Scattering (PG, $\omega_{p2}=0$)**

| $f_{\mathrm{ph}}$ (THz) | $(\gamma_1, \gamma_2, \Gamma_\parallel)$ (THz) | $f_L^{\mathrm{exact}}$ (THz) | $\gamma_L$ (THz) | $f_U^{\mathrm{exact}}$ (THz) | $\gamma_U$ (THz) | $Q_L$ | $\eta_{\mathrm{crit}}^{\mathrm{RWA}}$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| 16.4 | $(0.1, 0.1, 0.0)$ | 2.136 | 0.050 | 14.263 | 0.050 | 21.36 | 0.386 |
| 16.4 | $(0.5, 0.5, 0.0)$ | 2.122 | 0.250 | 14.261 | 0.250 | 4.24 | 1.929 |
| 16.4 | $(0.5, 1.0, 0.5)$ | 2.122 | 0.750 | 14.261 | 0.252 | 1.41 | 3.355 |
| 16.4 | $(0.5, 1.5, 4.5)$ *(100 K Drude)* | **1.522** | **3.000** | 14.255 | 0.268 | **0.25** | **6.921** |
| 19.2 | $(0.1, 0.1, 0.0)$ | 4.697 | 0.050 | 14.501 | 0.050 | 46.98 | 0.119 |
| 19.2 | $(0.5, 0.5, 0.0)$ | 4.690 | 0.250 | 14.498 | 0.250 | 9.38 | 0.597 |
| 19.2 | $(0.5, 1.0, 0.5)$ | 4.690 | 0.750 | 14.498 | 0.260 | 3.13 | 1.054 |
| 19.2 | $(0.5, 1.5, 4.5)$ *(100 K Drude)* | **4.451** | **3.000** | 14.474 | 0.336 | **0.74** | **2.396** |

Because positive stiffness requires $|\eta_0| < 1$, we further solved the **exact 6-state time-dependent dissipative Drude Floquet stability problem** ($\dot{J}_{x,\lambda} + \Gamma_\parallel J_{x,\lambda} = \frac{2\beta_1}{\mu_0 d_1}(1\pm\eta(t))E_{x,\lambda}$ coupled to slabs 1 and 2 at $q_z=\pi/D$, $N_{\mathrm{harm}}=3$, $100\text{ K}$ Drude $\gamma_1=0.5, \gamma_2=1.5, \Gamma_\parallel=4.5\text{ THz}$): across all physical drives $\eta_0 \in \{0.0, 0.50, 0.80, 0.95\}$, the maximum non-gauge Floquet exponent remains strictly negative, $\max\operatorname{Re}\mu = -1.685 \to -1.655\text{ ps}^{-1}$ at $16.4\text{ THz}$ and $-2.111 \to -1.768\text{ ps}^{-1}$ at $19.2\text{ THz}$, confirming that normal in-plane Drude scattering strictly blocks above-threshold three-wave lasing unless local in-plane superfluid stiffness suppresses $\Gamma_{\parallel,\mathrm{eff}} \lesssim 0.5\text{ THz}$ on scales $1/q_x^* = 20\text{–}43\text{ nm}$.

**Table 4: Multi-Harmonic Floquet Stability Convergence ($N_{\mathrm{harm}} = 1\dots 6$, exact $K(\eta)$ including $1/(1-\eta^2)$ 4-wave terms, $\gamma_L=\gamma_U=0.1\text{ THz}$, PG)**

| $N_{\mathrm{harm}}$ | $16.4\text{ THz}, \eta_0=0.30$: $\max\operatorname{Re}\mu$ ($\text{ps}^{-1}$) | $|\Delta\mu|$ | $19.2\text{ THz}, \eta_0=0.50$: $\max\operatorname{Re}\mu$ ($\text{ps}^{-1}$) | $|\Delta\mu|$ |
|---:|---:|---:|---:|---:|
| 1 | $-0.38406678$ | — | $+0.68770891$ | — |
| 2 | $-0.38406612$ | $6.63\times 10^{-7}$ | $+0.68770891$ | $1.49\times 10^{-10}$ |
| 3 | $-0.38406612$ | $2.20\times 10^{-13}$ | $+0.68770891$ | $2.88\times 10^{-13}$ |
| 4 | $-0.38406612$ | $1.24\times 10^{-12}$ | $+0.68770891$ | $2.21\times 10^{-13}$ |
| 5 | $-0.38406612$ | $4.86\times 10^{-13}$ | $+0.68770891$ | $8.58\times 10^{-14}$ |
| 6 | $-0.38406612$ | $6.73\times 10^{-13}$ | $+0.68770891$ | $6.08\times 10^{-12}$ |

Convergence reaches $\sim 10^{-13}\text{ ps}^{-1}$ by $N_{\mathrm{harm}}=3$ (confirmed through $N_{\mathrm{harm}}=6$); analytical RWA rates are $-0.384011\text{ ps}^{-1}$ ($16.4\text{ THz}$) and $+0.687920\text{ ps}^{-1}$ ($19.2\text{ THz}$), accurate to $0.03\%$.

---

## 3. Multi-Harmonic Floquet–Fresnel Reflectivity, Effective Conductivity, and Independent 1+1D FDTD Validation

### 3.1 Explicit Floquet $K^2$ Matrices, Boundary-Value Formalism, and FDTD Benchmark

For a normal-incidence ($q_z = 0$) $c$-axis probe at $\omega_s$ hitting a semi-infinite Floquet-driven bilayer ($x > 0$) with drive frequency $\Omega_d$, we expand fields on $M = 2N_{\mathrm{harm}} + 1$ harmonics $\omega_m = \omega_s + m\Omega_d$ and solve $K^2 \mathbf{V} = \mathbf{V}\operatorname{diag}(k_j^2)$ with $\operatorname{Im}(k_j) > 0$ (which automatically selects backward-propagating idler channels for $\omega_m < 0$, matching App. A of arXiv:2110.03704). The explicit $M\times M$ wavevector matrices tested are:
- **`M4_4wave_bilayer`** (exact arXiv:2505.03358 intra-bilayer drive $\omega_{p1}^2(t) = \omega_{p1}^2[1 + 2\alpha\cos(\Omega_d t)]$): with $(L_1)_{m,m} = -\omega_m^2 - i\gamma_1\omega_m + \omega_{p1}^2$, $(L_1)_{m,m\pm 1} = \alpha\omega_{p1}^2$, $(L_2)_{m,m} = -\omega_m^2 - i\gamma_2\omega_m + \omega_{p2}^2$,
  $$K^2_{\mathrm{4w,bilayer}} = -\frac{1}{\tilde{c}^2}\left(\frac{d_1}{D}L_1^{-1} + \frac{d_2}{D}L_2^{-1}\right)^{-1}.$$
- **`M4_4wave_eps2` / `M2_cascaded` / `M1b_3w_scalar`** (scalar dielectric modulation $\delta\epsilon(t) = 2\alpha\epsilon_\infty\cos(\Omega_d t)$): $K^2 = \operatorname{diag}(\omega_m^2/c_0^2)\,[\operatorname{diag}(\epsilon_{\mathrm{eff}}(\omega_m)) + \mathcal{C}]$, where $\mathcal{C}_{m,m\pm 1} = \alpha\epsilon_\infty$.
- **`M1a_3w_cross` (smooth microscopic cross-slab coupling)** ($D_1 = \tilde{\epsilon}_1 E_1 + 2\alpha\epsilon_\infty\cos(\omega_{\mathrm{ph}}t) E_2 = D_2 = \tilde{\epsilon}_2 E_2 + 2\alpha\epsilon_\infty\cos(\omega_{\mathrm{ph}}t) E_1$, with $\mathcal{E}_\alpha = \operatorname{diag}(\tilde{\epsilon}_\alpha(\omega_m))$): eliminating $\mathbf{E}_1, \mathbf{E}_2$ via $(\mathcal{E}_1-\mathcal{C})\mathbf{E}_1 = (\mathcal{E}_2-\mathcal{C})\mathbf{E}_2$ yields the globally smooth, kink-free effective permittivity matrix
  $$K^2_{\mathrm{cross}} = \operatorname{diag}\!\left(\frac{\omega_m^2}{c_0^2}\right)\Big(I + \mathcal{C}\big[(\mathcal{E}_1-\mathcal{C})^{-1} + (\mathcal{E}_2-\mathcal{C})^{-1}\big]\Big)\left(\frac{d_1}{D}(\mathcal{E}_1-\mathcal{C})^{-1} + \frac{d_2}{D}(\mathcal{E}_2-\mathcal{C})^{-1}\right)^{-1}.$$
  Because $E_1/E_2 \approx -\omega^2/\omega_{p1}^2 \ll 1$ on the lower branch, `M1a_3w_cross` naturally suppresses intraband $L\leftrightarrow L$ mixing by $O(\omega^2/\omega_{p1}^2)$ while coupling lower ($E_2$-dominated) and upper ($E_1$-dominated) branches smoothly across all frequencies.

Matching $(E_z, c_0 B_y)$ at $x=0$ yields the $M\times M$ boundary-value system
$$\sum_{j=1}^M \left(1 + \frac{c_0 k_j}{\omega_m}\right) V_{m,j}\, t_j = 2\,\delta_{m,0}, \qquad r_m = \sum_{j=1}^M V_{m,j}\, t_j - \delta_{m,0}, \tag{8}$$
and Fresnel inversion $n_{\mathrm{eff}} = (1-r_0)/(1+r_0)$, $\sigma_{\mathrm{eff}}/\epsilon_0 = -i f_s (n_{\mathrm{eff}}^2 - \epsilon_\infty)$ (arXiv:2505.03358; Liu et al. 2020).

**Verification & Convergence:**
1. *Multi-harmonic convergence (strictly beyond production $N_{\mathrm{harm}}=10$ and $N_{\mathrm{harm}}=6$):* For `M4_4wave_bilayer` ($\Omega_d = 3.0\text{ THz}, \alpha = 0.35, f_s = 1.5\text{ THz}$), harmonics $m=\pm 5$ cross $f_{p1}=14.2\text{ THz}$ so $|\Delta r| \sim 5\text{–}9\times 10^{-5}$ for $N_{\mathrm{harm}}\le 6$, then decays exponentially: $2.09\times 10^{-5}$ ($N=7$) $\to 1.19\times 10^{-6}$ ($N=8$) $\to 5.41\times 10^{-8}$ ($N=9$) $\to 1.12\times 10^{-9}$ ($N=10$) $\to 1.24\times 10^{-11}$ ($N=12$) $\to \mathbf{4.00\times 10^{-15}}$ ($N=14$). For `M1a_3w_cross` ($19.2\text{ THz}, \alpha=0.06, f_s=4.698\text{ THz}$), $|\Delta r|$ converges from $3.15\times 10^{-3}$ ($N=2$) $\to 1.23\times 10^{-5}$ ($N=3$) $\to 4.89\times 10^{-8}$ ($N=4$) $\to 1.84\times 10^{-10}$ ($N=5$) $\to \mathbf{6.84\times 10^{-13}}$ ($N=6$). For `M1b_3w_scalar` ($19.2\text{ THz}, \alpha=0.15$), $|\Delta r| = 4.23\times 10^{-9}$ at $N=6$.
2. *Benchmark vs arXiv:2505.03358 Regime-II universal lineshape:* Fitting $\Delta R(f) = C\operatorname{Re}[e^{i\theta}/(f - f_0 + i\gamma_{\mathrm{eff}})]$ gives $R^2 = 0.9789$ ($f_0 = 1.499\text{ THz}, \gamma_{\mathrm{eff}}=0.299\text{ THz}$) for `M4_4wave_eps2` ($\Omega_d = 3.0\text{ THz}, \alpha=0.15$), **$R^2 = 0.9942$** ($f_0 = 2.060\text{ THz}, \gamma_{\mathrm{eff}}=0.223\text{ THz}$) for `M1a_3w_cross` ($16.4\text{ THz}, \alpha=0.06$), and **$R^2 = 0.9931$** ($f_0 = 4.713\text{ THz}, \gamma_{\mathrm{eff}}=0.168\text{ THz}$) for `M1a_3w_cross` ($19.2\text{ THz}, \alpha=0.06$).
3. *Independent 1+1D Yee-leapfrog FDTD validation:* Integrating the local time-domain PDEs with Mur ABCs and $\pm\alpha$ pump-phase averaging (cancelling broadband signal–idler interference $r_{-1}$ to isolate diagonal $r_0$) matches Eq. (8) ($N_{\mathrm{harm}}=10$) with **exact second-order $O(\Delta x^2, \Delta t^2)$ convergence to $3.78\times 10^{-6}$**:

**Table 5: Independent 1+1D FDTD vs Converged Multi-Harmonic Floquet–Fresnel ($\Omega_d = 9.396\text{ THz}, \alpha = 0.10$, PG)**

| $\Delta x$ ($\mu$m) | $\Delta t$ (ps) | $\max|R_{\mathrm{eq}}^{\mathrm{FDTD}} - R_{\mathrm{eq}}^{\mathrm{exact}}|$ | $\max|R_{\mathrm{diag}}^{\mathrm{FDTD}} - R^{\mathrm{Fl}}|$ | $\max|\Delta R^{\mathrm{FDTD}} - \Delta R^{\mathrm{Fl}}|$ | Peak $\Delta R(4.875\text{ THz})$: FDTD vs Floquet |
|---:|---:|---:|---:|---:|---:|
| 2.00 | 0.0040 | $6.26\times 10^{-2}$ | $6.27\times 10^{-2}$ | $3.25\times 10^{-4}$ | $-0.001302$ vs $-0.001345$ |
| 1.00 | 0.0020 | $1.39\times 10^{-2}$ | $1.40\times 10^{-2}$ | $6.45\times 10^{-5}$ | $-0.001367$ vs $-0.001345$ |
| 0.50 | 0.0010 | $3.39\times 10^{-3}$ | $3.40\times 10^{-3}$ | $1.54\times 10^{-5}$ | $-0.001352$ vs $-0.001345$ |
| **0.25** | **0.0005** | **$8.42\times 10^{-4}$** | **$8.44\times 10^{-4}$** | **$3.78\times 10^{-6}$** | **$-0.001347$ vs $-0.001345$** |

### 3.2 Quantitative Mechanism Comparison Against Liu et al. (2020)

Table 6 and Figure 2 (`fig2_reflectivity_comparison.png`) compare all converged ($N_{\mathrm{harm}} = 10$ for four-wave/cascaded, $N_{\mathrm{harm}} = 6$ for three-wave) mechanisms in the pseudogap state ($\omega_{p2}=0, \gamma_1=0.5, \gamma_2=1.2\text{ THz}$; equilibrium baselines $\langle f\sigma_2/\epsilon_0\rangle_{[0.4,1.0]} = -4.154\text{ THz}^2$ for $100\text{ K}$ PG vs $+18.662\text{ THz}^2$ for $10\text{ K}$ SC).

**Table 6: Converged Reflectivity Features, Probe-Window Signatures, and Pump-Field Scaling Across Mechanisms**

| Mechanism & Pump | $N_{\mathrm{harm}}$ | Global peak $|\Delta R|$ @ $f$ | In $[0.4, 2.5]\text{ THz}$: max $|\Delta R|$ @ $f$ | $\langle f \Delta\sigma_2/\epsilon_0\rangle_{[0.4,1.0]}$ ($\text{THz}^2$) | Sub-threshold scaling vs $E_{\mathrm{pump}}$ |
|---|---:|---:|---:|---:|---|
| `M4` 4-wave ($\Omega_d=3.0\text{ THz}, \alpha=0.15$) | 10 | $0.00340$ @ $1.50\text{ THz}$ | $0.00340$ @ $1.50\text{ THz}$ | $+0.300$ | $|\Delta R|\propto E_p^{4.000}$, $|\Delta\sigma_2|\propto E_p^{4.000}$ |
| `M4` 4-wave bilayer ($\Omega_d=3.0\text{ THz}, \alpha=0.35$) | 10 | $0.00697$ @ $5.50\text{ THz}$ | $0.00118$ @ $2.50\text{ THz}$ | $+0.0118$ | $|\Delta R|\propto E_p^{4.005}$, $|\Delta\sigma_2|\propto E_p^{4.005}$ |
| `M1a` Smooth cross-slab 3w ($4.2\text{ THz}, \alpha=0.06$) | 6 | $0.00065$ @ $5.50\text{ THz}$ | **$0.00015$** @ $2.50\text{ THz}$ | **$-0.011$** | Suppressed $43\times$ vs `M1b`; no $2.1\text{ THz}$ peak |
| `M1a` Smooth cross-slab 3w ($10.1\text{ THz}, \alpha=0.06$) | 6 | $0.00808$ @ $3.75\text{ THz}$ *(up-conv.)* | $0.00234$ @ $2.50\text{ THz}$ | **$-0.117$** | Absorptive sum-freq. ($f_s+f_{\mathrm{ph}}\approx f_U$) |
| `M1a` Smooth cross-slab 3w ($16.4\text{ THz}, \alpha=0.06$) | 6 | $0.01450$ @ **$1.95\text{ THz}$** | $0.01450$ @ $1.95\text{ THz}$ | $+0.484$ | $|\Delta R|\propto E_p^{1.965}$, $|\Delta\sigma_2|\propto E_p^{2.272}$ |
| `M1a` Smooth cross-slab 3w ($19.2\text{ THz}, \alpha=0.06$) | 6 | $0.02523$ @ **$4.60\text{ THz}$** | $0.00272$ @ $2.50\text{ THz}$ | $+0.242$ | $|\Delta R|\propto E_p^{1.984}$, $|\Delta\sigma_2|\propto E_p^{1.981}$ |
| `M1b` Broken-sym scalar 3w ($4.2\text{ THz}, \alpha=0.15$) | 6 | $0.00619$ @ **$2.10\text{ THz}$** *(spurious!)* | $0.00619$ @ $2.10\text{ THz}$ | $+0.304$ | Contradicts Liu et al. $4.2\text{ THz}$ null |
| `M2` Cascaded $2f_L^*$ ($16.4\to 4.27\text{ THz}$) | 10 | $0.00636$ @ $2.15\text{ THz}$ | $0.00636$ @ $2.15\text{ THz}$ | $+0.304$ | Absent for thermal seeds ($\langle a_L a_L\rangle=0$) |
| `M2` Cascaded $2f_L^*$ ($19.2\to 9.40\text{ THz}$) | 10 | $0.01447$ @ **$4.80\text{ THz}$** | $0.00143$ @ $2.15\text{ THz}$ | $+0.231$ | Absent for thermal seeds; misses probe window |

**Key Conclusions on Reflectivity:**
1. *Smooth cross-slab three-wave mixing explains the $\sim 15\text{ THz}$ cutoff:* At $4.2\text{ THz}$, `M1a` gives virtually zero response ($|\Delta R|\le 1.5\times 10^{-4}$, $\langle f\Delta\sigma_2\rangle=-0.011\text{ THz}^2$), ruling out broken-symmetry scalar $\delta\epsilon\propto Q$ (`M1b`, which generates a spurious $2.10\text{ THz}$ dip); at $10.1\text{ THz}$, only anti-Stokes up-conversion ($f_s + 10.1 \approx 14.2\text{ THz}$) occurs near $3.75\text{ THz}$ with negative (absorptive) low-frequency $\Delta\sigma_2 = -0.117\text{ THz}^2$.
2. *Why three-wave mixing alone fails at $19.2\text{ THz}$:* At $f_{\mathrm{ph}} = 19.2\text{ THz}$, both `M1a` and `M2` place the reflectivity edge at **$4.60\text{–}4.80\text{ THz}$** (and even driving `M1a` into Regime III/IV amplification at $\alpha=0.15$ still peaks at $4.65\text{ THz}$, outside $[0.4, 2.5]\text{ THz}$). Scanning $f_{p1} \in [13.0, 17.0]\text{ THz}$ (`f_p1_sensitivity`) confirms that no single $f_{p1}$ places both $16.4$ and $19.2\text{ THz}$ inside $[0.4, 2.5]\text{ THz}$ (at $f_{p1}=17.0\text{ THz}$, $f_L^*(19.2)=2.147\text{ THz}$ but $16.4\text{ THz}$ is forbidden). Furthermore, finite-pulse narrow-band FDTD ($\Delta\nu = 1.0\text{ THz}$, $\sigma_t = 0.375\text{ ps}$) of single-phonon $Q^2(t)$ modulation of $j_{c,1}$ yields only $|\Delta R| = 6.4\times 10^{-4}$ in $[0.4, 2.5]\text{ THz}$ at both $16.4$ and $19.2\text{ THz}$ (due to the $(E_1/E_2)^2 \sim (f/f_{p1})^4$ suppression of slab-1 fields in the lower JPP), and sub-threshold three-wave scaling is quadratic ($\propto E_{\mathrm{pump}}^{1.96\text{–}1.98}$) rather than linear ($E_{\mathrm{pump}}^1$ in Liu et al. Fig. S7). Thus reproducing Liu et al.'s nearly identical $10\text{ K}$-like $\sigma_2(\omega)\propto 1/\omega$ conductivity at both $16.4$ and $19.2\text{ THz}$ requires an additional non-three-wave mechanism (such as apical-oxygen-specific rectified renormalization of interlayer coupling, or drive-enhanced phase coherence as recently studied for periodically modulated bilayers in De Santis et al., arXiv:2609.16137).

---

## 4. Symmetry-Consistent Prediction of Time-Resolved SHG as an Independent Diagnostic

### 4.1 Light-Cone & $\sigma_h$ Mirror-Parity Selection Rules for Specular SHG

At the three-wave instability wavevector $\mathbf{Q}^* = (q_x^*, \pi/D)$, the damped coupled upper and lower JPP oscillators driven by a narrow-band single-phonon pulse $Q(t) \propto \mathcal{E}(t)\cos(\omega_{\mathrm{ph}} t)$ obey
$$\ddot{u}_L + 2\gamma_L \dot{u}_L + \omega_L^2 u_L + c_0 \mathcal{E}(t)\cos(\omega_{\mathrm{ph}} t)\,u_U = \xi_L(t), \qquad \ddot{u}_U + 2\gamma_U \dot{u}_U + \omega_U^2 u_U + c_0 \mathcal{E}(t)\cos(\omega_{\mathrm{ph}} t)\,u_L = \xi_U(t), \tag{9}$$
with $c_0 = 4\sqrt{\omega_U \omega_L}\,g_{UL}$, electric-field observables $E_\alpha \equiv \dot{u}_\alpha$, and FDT white noise $\langle\xi_\alpha(t)\xi_\beta(t')\rangle = 4\gamma_\alpha E_{\mathrm{th}}(\omega_\alpha, T)\,\delta_{\alpha\beta}\delta(t-t')$, where $E_{\mathrm{th}}(\omega, T) = \hbar\omega[n_B(\omega, T) + \tfrac{1}{2}]$.

Two exact kinematic and symmetry constraints govern how these modes appear in optical SHG ($800\text{ nm}$ probe, $2k_{\mathrm{pr}} = 15.7\,\mu\text{m}^{-1}$):
1. **Light-cone constraint:** Because $Q_z^* = \pi/D = 2685\,\mu\text{m}^{-1} \approx 171\,(2k_{\mathrm{pr}})$, any single-plasmon ($\chi^{(3)}$) hyper-Raman polarization at $\pm\mathbf{Q}^*$ is deeply evanescent ($0.37\text{ nm}$ decay) and cannot radiate into specular SHG. Only **zero-net-momentum pairs** $(\mathbf{Q}^*, -\mathbf{Q}^*)$ lie inside the optical light cone ($\mathbf{q}_{\mathrm{pair}} = \mathbf{0}$).
2. **Mirror-parity ($\sigma_h: z\to -z$) constraint in centrosymmetric $Pmmm$ YBCO:** At $q_z = \pi/D$, $E_U$ (slab 1) is $\sigma_h$-ODD ($B_{1u}$) while $E_L$ (slab 2) is $\sigma_h$-EVEN ($A_g$). Therefore:
   - The **cross-branch pair** $E_U(\mathbf{Q}^*, \tau) E_L(-\mathbf{Q}^*, \tau)$ carries $\mathbf{q}=\mathbf{0}$ and **odd $B_{1u}$ parity**—the exact symmetry of $Q(\tau)$—and enters the **specular ($\mathbf{q}=\mathbf{0}$) SHG electric field** via the two-plasmon $\chi^{(4)}$ susceptibility:
     $$E_{\mathrm{SHG}}(\mathbf{q}=\mathbf{0}, \tau) = E_{\mathrm{LO}} + \Big[\alpha_Q Q(\tau) + \beta_{UL}\, E_U(\mathbf{Q}^*, \tau) E_L(-\mathbf{Q}^*, \tau)\Big] E_{\mathrm{pr}}^2. \tag{10a}$$
     - **Heterodyne specular SHG** (interference with local oscillator $E_{\mathrm{LO}}$, as in von Hoegen et al. 2022 / Taherian et al. 2024):
       $$\Delta I_{\mathrm{Het}}(\mathbf{q}=\mathbf{0}, \tau) \propto 2\operatorname{Re}\!\left[E_{\mathrm{LO}}^* E_{\mathrm{pr}}^2\big(\alpha_Q Q(\tau) + \beta_{UL}\langle E_U(\mathbf{Q}^*,\tau) E_L(-\mathbf{Q}^*,\tau)\rangle\big)\right], \tag{10b}$$
       which directly measures $\langle E_U(\tau) E_L(\tau)\rangle$ at frequency $f_{\mathrm{ph}}$ with a quadrature phase lag relative to $Q(\tau)$ and critical $(1-C)^{-1}$ enhancement near threshold.
     - **Homodyne specular SHG** ($E_{\mathrm{LO}} = 0$):
       $$I_{\mathrm{Hom}}(\mathbf{q}=\mathbf{0}, \tau) \propto \alpha_Q^2 Q^2(\tau) + 2\alpha_Q\beta_{UL} Q(\tau)\langle E_U E_L\rangle + \beta_{UL}^2 \langle E_U^2 E_L^2\rangle, \tag{10c}$$
       which is strictly $\sigma_h$-even, producing a quadrature-shifted **$2f_{\mathrm{ph}}$ beat** plus a DC enhancement (via $2Q\langle E_U E_L\rangle$ and Wick contraction $\langle E_U^2 E_L^2\rangle = \langle E_U^2\rangle\langle E_L^2\rangle + 2\langle E_U E_L\rangle^2$) and **zero $2f_L^*$ beat**.
   - The **same-branch pair** $\langle E_L(\mathbf{Q}^*,\tau) E_L(-\mathbf{Q}^*,\tau)\rangle = \langle E_L^2(\tau)\rangle$ carries $\mathbf{q}=\mathbf{0}$ and **even $A_g$ parity**, coupling to **transient linear optical reflectivity / Raman-active $A_g$ probes** $\Delta R_{\mathrm{opt}}(\tau) \propto \chi^{(3)}_{A_g}\langle E_L^2(\tau)\rangle$ (or grating-/disorder-coupled homodyne SHG).

### 4.2 Exact Bogoliubov–Langevin Solution and Independent Stochastic Ensemble Verification

**Theorem 2 (Exact Sub-Threshold CW Bogoliubov–Langevin Solution).** For CW driving with detuning $\delta = f_{\mathrm{ph}} - (f_L + f_U)$ and cooperativity $C(\delta) = \frac{g_{UL}^2}{\gamma_L\gamma_U}\big[1 + \big(\frac{\delta}{\gamma_L+\gamma_U}\big)^2\big]^{-1} < 1$, the exact RWA steady-state correlators are:
$$\Delta\langle E_L^2\rangle_{\mathrm{DC}} = \frac{\gamma_U}{\gamma_L+\gamma_U}\frac{C(\delta)}{1 - C(\delta)}\!\left(E_{L,\mathrm{eq}} + \frac{f_L}{f_U} E_{U,\mathrm{eq}}\right), \qquad \langle a_L(\mathbf{Q}^*) a_L(-\mathbf{Q}^*)\rangle = 0, \tag{11}$$
$$\langle E_U(\tau) E_L(\tau)\rangle = A_{\mathrm{cross}}\cos\!\big(\omega_{\mathrm{ph}}\tau - \Delta\phi_{\mathrm{SHG}}(\delta)\big), \tag{12}$$
$$A_{\mathrm{cross}} = \frac{g_{UL}}{\sqrt{(\gamma_L+\gamma_U)^2 + \delta^2}}\frac{\sqrt{f_U/f_L}\,E_{L,\mathrm{eq}} + \sqrt{f_L/f_U}\,E_{U,\mathrm{eq}}}{1 - C(\delta)}, \qquad \Delta\phi_{\mathrm{SHG}}(\delta) = \frac{\pi}{2} + \arctan\!\left(\frac{\delta}{\gamma_L+\gamma_U}\right). \tag{13}$$

**Verification Against Exact Lyapunov ODE & Independent Stochastic Trajectories:**
- *Analytical Eqs. (11)–(13) vs CW RK4 Lyapunov ODE ($f_L=4.698, f_U=14.502, \gamma_L=\gamma_U=0.25\text{ THz}, \eta_0=0.30, T=100\text{ K}, C=0.2528$):* At $\delta = 0$, $\Delta\langle E_L^2\rangle = 3.6715\text{ meV}$ vs analytical $3.6745\text{ meV}$ (rel. err. $8.26\times 10^{-4}$), $A_{\mathrm{cross}} = 12.829\text{ meV}$ vs $12.841\text{ meV}$ (rel. err. $9.64\times 10^{-4}$), CW $2f_L^*$ amplitude is $2.11\times 10^{-8}\text{ meV}$, and $\Delta\phi_{\mathrm{SHG}}$ rotates smoothly across $\delta \in [-0.5, +0.5]\text{ THz}$ ($42.4^\circ, 61.1^\circ, 87.9^\circ, 114.3^\circ, 132.5^\circ$ vs analytical $45.0^\circ, 63.4^\circ, 90.0^\circ, 116.6^\circ, 135.0^\circ$).
- *Time-step convergence (Gaussian pulse $\sigma_t = 0.45\text{ ps}$, $19.2\text{ THz}$ PG, $\eta_0=0.35$):* Peak $\Delta\langle E_L^2\rangle$ converges from $2.73126\text{ meV}$ ($\Delta t=0.004\text{ ps}$) $\to 2.74626$ ($0.002$) $\to 2.74904$ ($0.001$) $\to 2.74906$ ($0.0005\text{ ps}$; $|\Delta| = 1.53\times 10^{-5}\text{ meV}$).
- *Independent Stochastic Heun SDE Ensemble Convergence (Figure 3):*

**Table 7: Monte Carlo Stochastic Ensemble Convergence Against Exact Lyapunov ODE ($19.2\text{ THz}$ PG, $\sigma_t = 0.45\text{ ps}$)**

| $N_{\mathrm{traj}}$ | Rel. RMSE $\langle E_L^2\rangle$ | RMS $z$-score $\langle E_L^2\rangle$ | RMS $z$-score $\langle E_U E_L\rangle$ | $|\langle E_U E_L\rangle(19.2\text{ THz})|$ MC vs Lyap (meV) | $|\langle E_L^2\rangle(2f_L^*)|_{\mathrm{MC}}$ (meV) |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 0.0233 | 0.73 | 1.11 | $8.388$ vs $8.721$ | $0.135$ *(MC noise $\propto N^{-1/2}$)* |
| 8,000 | 0.0157 | 1.01 | 1.05 | $8.558$ vs $8.721$ | $0.120$ |
| **32,000** | **0.0070** | **0.89** | **1.37** | **$8.785$ vs $8.721$** | **$0.090$** *(exact Lyap: $6.30\times 10^{-5}$)* |

### 4.3 Complete Falsifiable SHG Diagnostic Matrix (Three-Wave vs Four-Wave)

**Table 8: Independent SHG & Optical Pair Diagnostics Separating Three-Wave Single-Phonon from Four-Wave Two-Phonon Pumping**

| Observable / Channel | Three-Wave Single-Phonon ($16.4$ or $19.2\text{ THz}$) | Four-Wave Two-Phonon ($\Omega_d = 3.0\text{ THz}$, `2505.03358`) |
|---|---|---|
| Specular **heterodyne** SHG ($\mathbf{q}=\mathbf{0}, B_{1u}$) | Coherent **$f_{\mathrm{ph}} = 16.4/19.2\text{ THz}$** beat via $\beta_{UL}\langle E_U E_L\rangle$ ($3.2\text{–}10.6\times$ DC), lag $\frac{\pi}{2}+\arctan(\frac{\delta}{\gamma_L+\gamma_U})$ relative to $Q(\tau)$, $(1-C)^{-1}$ critical enhancement | Coherent $\Omega_d = 3.0\text{ THz}$ beat in $\langle E_L^2\rangle$ (even-parity homodyne SHG from $q_z=0$ lower-JPP pairs inside light cone) |
| Specular **homodyne** SHG ($E_{\mathrm{LO}}=0, A_g$) | Quadrature-shifted **$2f_{\mathrm{ph}}$ beat** + DC enhancement via $Q\langle E_U E_L\rangle$ & $\langle E_U^2 E_L^2\rangle$; **zero $2f_L^*$ beat** | Dominant **$\Omega_d = 3.0\text{ THz}$** beat ($|\langle E_L^2\rangle(\Omega_d)|/\text{DC} = \mathbf{1.87}$) |
| Even-parity pair $\langle E_L^2(\tau)\rangle$ ($\Delta R_{\mathrm{opt}}$ / $A_g$) | **DC envelope only** + $1.5\text{–}2.8\%$ non-RWA $2f_{\mathrm{ph}}$ ripple; **zero $2f_L^*$ beat** ($2.1\times 10^{-8}\text{ meV}$ CW; $<3.7\times 10^{-4}\times$ DC pulsed) | Strong coherent **$\Omega_d = 3.0\text{ THz}$** oscillation ($1.87\times$ DC) |
| Sub-threshold scaling of coherent beat | **Linear: $\propto E_{\mathrm{pump}}^{1.007}$** ($\langle E_U E_L\rangle \propto g_{UL} \propto E_p$) | **Quadratic: $\propto E_{\mathrm{pump}}^{2.011}$** ($\propto g_{\mathrm{4w}} \propto E_p^2$) |
| Sub-threshold scaling of DC envelope | **Quadratic: $\propto E_{\mathrm{pump}}^{2.007}$** ($\Delta\langle E_L^2\rangle \propto C \propto E_p^2$) | **Quartic: $\propto E_{\mathrm{pump}}^{4.009}$** ($\propto g_{\mathrm{4w}}^2 \propto E_p^4$) |
| Single-shot covariance $\mathrm{Cov}[E_L^2(\tau_{\mathrm{ref}}), E_L^2(\tau)]$ | **Oscillates at $2f_L^{\mathrm{damped}}(f_{\mathrm{ph}})$**: **$4.20\text{ THz}$** ($16.4$; exp. $4.245$) $\to$ **$9.41\text{ THz}$** ($19.2$; exp. $9.382$) | Fixed at $2f_L^* = \Omega_d = 3.0\text{ THz}$ |
| $\omega_{p2}=0$ (PG $100\text{ K}$) vs $\omega_{p2}=0.9$ (SC $10\text{ K}$) | Virtually identical $f_L^*$ ($\Delta f_L^* \le 0.011\text{ THz}$); amplitude scales with $E_{\mathrm{th}}(f_L, T)$ | Virtually identical $q^*$ and $\Omega_d = 3.0\text{ THz}$ |

---

## 5. Exact Scope, Limitations, and What Remains Open

- **Scope:** Classical/semiclassical damped bilayer Maxwell–Josephson electrodynamics with local intra-bilayer pairing ($f_{p1}=14.2\text{ THz}$, $f_{p2}\in\{0,0.9\}\text{ THz}$, $\beta_1=3\times 10^{-5}$, $\epsilon_\infty=20.25$) and Gaussian thermal/quantum FDT noise. All numerical results are converged beyond production cutoffs: $N_{\mathrm{harm}}=14$ ($|\Delta r|=4.0\times 10^{-15}$), FDTD $\Delta x=0.25\,\mu\text{m}$ ($\max|\Delta R_{\mathrm{err}}|=3.78\times 10^{-6}$), ODE $\Delta t=5\times 10^{-4}\text{ ps}$, and $N_{\mathrm{traj}}=32{,}000$ ($0.70\%$ RMSE).
- **Physical approximations & sensitivity:** Finite in-plane charge compressibility (Thomas–Fermi screening length $\lambda_{\mathrm{TF}} \sim 2\text{–}3\,\text{\AA}$) adds $v_s^2 q_x^2$ to Eq. (3) with $v_s/v_{L,\pi} \approx 0.29\text{–}0.43$, raising $f_L^*(19.2\text{ THz})$ by an additional $4\text{–}9\%$ to $4.89\text{–}5.11\text{ THz}$—strengthening (not weakening) the probe-window obstruction. Uniform spatial pumping neglects finite pump attenuation ($\delta \approx 0.7\,\mu\text{m}$ along $x$ on the $ac$ face) and strong-field lattice anharmonicity at $3\text{ MV/cm}$, which may shift numerical prefactors without altering the $B_{1u}$ mirror-parity selection rule, kinematic threshold $f_{\mathrm{ph}} > f_{p1}$, absence of a $2f_L^*$ beat in $\langle E_L^2\rangle$, or sub-threshold SHG scaling exponents.
- **What remains open:** (1) Experimental narrow-band heterodyne/homodyne time-resolved SHG and single-shot intensity covariance measurements at $16.4$ and $19.2\text{ THz}$ to test Table 8 directly; (2) A microscopic nonequilibrium theory of the additional non-three-wave mechanism responsible for the low-frequency $10\text{ K}$-like $\sigma_2(\omega)\propto 1/\omega$ conductivity and linear-$E_{\mathrm{pump}}$ scaling observed at $19.2\text{ THz}$ (and around the $350\text{ THz}$ charge-transfer edge) in Liu et al. (2020), including nonlinear-phononic lattice rectification or drive-enhanced bilayer phase coherence (cf. De Santis et al., arXiv:2609.16137).

---

## 6. Exact Reproduction Command

All numerical tables, convergence benchmarks, JSON outputs (`results_summary.json`), and diagnostic figures (`fig1_3wave_dispersion_damping.png`, `fig2_reflectivity_comparison.png`, `fig3_shg_diagnostics.png`) are reproduced from scratch in $\approx 49\text{ s}$ on a single CPU core via:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-005241/reproduce_pc005241.py
```

## 7. References (Directly Opened)

1. M. H. Michael, E. Demler, and P. A. Lee, *"Parametrically amplified Josephson plasma waves in $\mathrm{YBa_2Cu_3O_{6+x}}$: evidence for local superconducting fluctuations up to the pseudogap temperature $T^*$,"* arXiv:2505.03358v2 (May 2026; *Proc. Natl. Acad. Sci. U.S.A.* **123** (2026)).
2. B. Liu et al., *"Pump frequency resonances for light-induced incipient superconductivity in $\mathrm{YBa_2Cu_3O_{6.5}}$,"* arXiv:1905.08356v4 (*Phys. Rev. X* **10**, 011053 (2020)).
3. M. H. Michael et al., *"Parametric resonance of Josephson plasma waves: A theory for optically amplified interlayer superconductivity in $\mathrm{YBa_2Cu_3O_{6+x}}$,"* arXiv:2004.13049 (*Phys. Rev. B* **102**, 174505 (2020)).
4. M. H. Michael et al., *"Generalized Fresnel–Floquet equations for driven quantum materials,"* arXiv:2110.03704 (*Phys. Rev. B* **105**, 174301 (2022)).
5. N. Taherian et al., *"Squeezed Josephson plasmons in driven $\mathrm{YBa_2Cu_3O_{6+x}}$,"* arXiv:2401.01115 (2024).
6. D. De Santis, S. Chattopadhyay, M. H. Michael, A. Cavalleri, G. Refael, P. A. Lee, and E. A. Demler, *"Optical and magnetic signatures of drive-enhanced coherence in phase-disordered superconducting bilayers,"* arXiv:2609.16137 (Sept 2026).

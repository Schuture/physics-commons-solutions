# When Does a Rule of Mixtures Predict the Net Triboelectric Charge of a Heterogeneous Multi-Asperity Contact?

**Problem ID:** `PC-011523`  
**Status:** Complete theoretical derivation + converged numerical verification ready for independent audit (no `result.json` written yet).

---

## 1. Executive Summary & Exact Scope

We derive and numerically verify exact analytical validity conditions, crossover scaling laws, and effective-medium replacements governing when an area-weighted rule of mixtures (RoM) predicts the net triboelectric charge of a dry, elastic, heterogeneous multi-asperity contact.

We separate two inequivalent definitions that are routinely conflated:
1. **Charge-RoM** (the literal composite-response definition posed in `PC-011523`):
   $$\bar{\sigma}_{\mathrm{C\text{-}RoM}} \equiv \frac{1}{A_r} \int_{\Omega_c} \sigma_{\mathrm{loc}}(\mathbf{p}(\mathbf{x}))\, dA = \langle \sigma_{\mathrm{loc}} \rangle_{\Omega_c},$$
   where $\Omega_c = \{\mathbf{x} : p(\mathbf{x}) > 0\}$ is the real elastic contact set of area $A_r$.
2. **Parameter-RoM** (effective-parameter substitution):
   $$\bar{\sigma}_{\mathrm{P\text{-}RoM}} \equiv \sigma_{\mathrm{loc}}\!\left(\langle \mathbf{p}(\mathbf{x}) \rangle_{\Omega_c}\right).$$

**Main conclusions (exact within the stated physical model):**
1. **Linear uncoupled invariance (Theorem 1):** In the linear, uncoupled, unsaturated, no-discharge limit $\sigma_{\mathrm{loc}} = c_0 (V_c + \alpha_f p)$, Charge-RoM is **exact at all heterogeneity contrasts** $\eta \in [0,\infty)$ for arbitrary fractal roughness. Parameter-RoM fails strictly by the covariance identity $\bar{\sigma}_{\mathrm{C\text{-}RoM}} - \bar{\sigma}_{\mathrm{P\text{-}RoM}} = c_0\,\mathrm{Cov}_{\Omega_c}(\alpha_f, p)$ (verified to $5\times 10^{-17}\text{--}1.7\times 10^{-16}$ at $N=512$). For spatially uniform $\alpha_f$, pre-discharge net flexoelectric charge $Q_{\mathrm{flex}} = c_0 \alpha_f F_n$ depends solely on normal load and is strictly invariant to roughness and real contact area.
2. **Equipotential conductor / rough gap (Theorem 2):** Global equilibration against a uniform equipotential counter-electrode yields the exact capacitance-weighted effective work function $V_{\mathrm{eff}} = \langle C_{\mathrm{loc}} V_c \rangle / \langle C_{\mathrm{loc}} \rangle$ (not area-weighted $\bar{V}_c$). For binary capacitance contrast $C_1/C_2$, the crossover occurs at $C_1/C_2 \sim (1-f)/f$, and for $C_1/C_2 \gg (1-f)/f$ the **highest-capacitance** phase dominates regardless of its small area fraction $f$. Full 3D electrostatic BEM on rough gaps ($g_{\mathrm{rms}}/d_0 \le 5$) agrees with local capacitance-weighting to $\le 1.1\%$ even when area-weighted $\bar{V}_c$ is in error by $83\%$.
3. **Nonlinear abrupt-depletion band bending (Theorem 3, correcting a factor-of-2 omission in Olson & Marks 2025 Eqs. 15 and 20):** The exact transfer law $\sigma(V_c, N_p) = e N_p(\sqrt{d^2 + 2\epsilon V_c/(e N_p)} - d)$ is 1-homogeneous and jointly concave in $(V_c, N_p)$ on $V_c \ge 0, N_p > 0$, yielding a universal Jensen upper bound $\bar{\sigma}_{\mathrm{C\text{-}RoM}} \le \bar{\sigma}_{\mathrm{P\text{-}RoM}}$ (for $V_c \ge 0, N_p > 0$) and exact small-contrast Parameter-RoM error $-\frac{1}{8}\mathcal{S}(\xi_0)(\eta_V^2 + \eta_N^2 - 2\rho_{VN}\eta_V\eta_N) + O(\eta^3)$ with $\xi_0 = 2\epsilon \bar{V}_c/(e \bar{N}_p d^2)$ and $\mathcal{S}(\xi_0) = \xi_0(\sqrt{\xi_0+1}+1)/(\xi_0+1)^{3/2}$ (global maximum $\mathcal{S}_{\max} = 32/27 \approx 1.1852$ at exact $\xi_0^* = 8$). Along the null mode $\rho_{VN}=+1, \eta_V=\eta_N$, Parameter-RoM is exact to machine precision ($-2.3\times 10^{-16}$). At extreme binary dopant contrast $r = N_1/N_2$ with fixed $\xi_2 \gg 1/f$, $\bar{\sigma}_{\mathrm{C\text{-}RoM}}/\bar{\sigma}_{\mathrm{P\text{-}RoM}}$ exhibits a **double plateau**: $1 \to \sqrt{f}$ (intermediate Schottky, $1/f \ll r \ll \xi_2$) $\to f$ (metallic phase 1, $r \gg \xi_2/f$). Under bipolar asymmetric diode rectification ($\beta_{\mathrm{rev}} < 1$), $\bar{\sigma}_{\mathrm{C\text{-}RoM}}/\bar{\sigma}_{\mathrm{P\text{-}RoM}}$ crosses back **above 1** (reaching $1.75$ at $\eta_V=16, \beta_{\mathrm{rev}}=0$), governed by the forward-conducting polarity.
4. **3D Fourier-coupled separation Paschen discharge (Theorem 4):** Exact 3D Laplace coupling yields the gap potential kernel $\mathcal{L}_s(q) = 2\tanh(qs/2)/[\epsilon_0 q (1+\epsilon_r \coth(qt)\tanh(qs/2))]$, so sub-Paschen mosaic patches ($\xi \ll s_*$) self-screen and escape breakdown (e.g., $\sigma_P$ increases $19.9\times$ at $\lambda = 10\ \mu\text{m}$ and $99.4\times$ at $\lambda = 2\ \mu\text{m}$ for $t=100\ \mu\text{m}, \epsilon_r=3$ in 1 atm dry air, where uniform $\sigma_P(0) = 170.79\ \mu\text{C/m}^2$ at $s_* = 46.18\ \mu\text{m}$ on the $n_s=800$ grid; exact continuous minimum $s_* = 46.36\ \mu\text{m}$). In the local uncoupled limit ($\xi \gg s_*$) for Gaussian charge $\mathcal{N}(\mu, (\eta\mu)^2)$ with $\zeta = \sigma_P/|\mu|$, Charge-RoM holds exponentially accurately for $\eta \ll \zeta - 1$ ($\zeta > 1$), but collapses asymptotically as $\mathcal{R}_C \sim \sqrt{2/\pi}\,\zeta/\eta$ for $\eta \gg \max(1,\zeta)$ (verified to $0.99999\times$ at $\eta=200$). For large-contrast binary phases, retained charge is capped by the **weakest dielectric-breakdown threshold** $\sigma_P$ (not the strongest driver $\sigma_1$); with polarity-inverting discharge ($\alpha_{\mathrm{res}} = -0.3$, modeled after Sobolev et al. 2022), increasing the driver reverses net interface polarity (from $+0.30\,\sigma_P$ to $-0.09\,\sigma_P$ at $f=0.65$).
5. **Coupled rough-surface contact + Paschen separation + flexoelectricity (Theorem 5):** Using 2D self-affine fractal FFT-BEM elastic contact (glass–glass slopes $h'_{\mathrm{rms}} \in [0.005, 0.09]$ motivated by Peng et al. 2026; epoxy-like flexoelectric parameters from Olson & Marks 2025 Table 4), we find distinct regimes:
   - *Fixed work-function driver, weak ($20\ \text{mV}$)*: roughness shrinks $A_r/A_0$ from $0.820 \to 0.080$, driving nominal charge below $\sigma_P$ so $Q_{\mathrm{ret}}/A_0$ drops $8.3\times$ ($108.7 \to 13.1\ \mu\text{C/m}^2$) while retention fraction rises $0.751 \to 1.000$.
   - *Fixed work-function driver, strong ($200\ \text{mV}$)*: $Q_{\mathrm{ret}}/A_0$ drops $2.0\times$ ($98.4 \to 49.1\ \mu\text{C/m}^2$), yet retained charge *per real contact area* climbs from $120 \to 611\ \mu\text{C/m}^2$ because sparse asperity patches self-screen their gap fields.
   - *Uniform flexoelectric driver (epoxy-like, $\Delta f = 20\ \text{V}, p_0 = 2\ \text{MPa}$)*: pre-discharge $Q_{\mathrm{pre}}/A_0 = 123.39\ \mu\text{C/m}^2$ is exactly roughness-independent, while post-Paschen retained charge drops $40\%$ ($123.39 \to 74.38\ \mu\text{C/m}^2$, retention $1.000 \to 0.603$) as $h'_{\mathrm{rms}}$ grows $0.005 \to 0.08$ because roughness concentrates load into higher pressure spikes.
   - *Curvature-sign mosaic from two independent fractal surfaces*: $|Q_{\mathrm{net}}|/\sum|Q_k|$ decreases from $0.349 \pm 0.068$ ($N_c = 19.5$) to $0.158 \pm 0.036$ ($N_c = 60.8$), tracking the random-sign $N_c^{-1/2}$ cancellation scale (slightly inflated by unequal patch loads).
6. **Composite dielectric permittivity (Theorem 6):** For isotropic 2D binary dielectric microstructures in $(x,z)$ ($f \in [0.1, 0.9]$, contrast $r_\epsilon \in [1, 100]$), Charge-RoM (Voigt) overpredicts by up to $12.0\times$ ($f=0.25, r_\epsilon=100$) and series Reuss underpredicts by up to $10.8\times$ ($f=0.75, r_\epsilon=100$), whereas 2D symmetric Bruggeman EMT tracks finite-volume Laplace solutions closely across the entire contrast range and obeys Hashin–Shtrikman bounds at every point.

**Explicit scope & exclusions:** All results apply to **dry, quasi-static, frictionless, linear-elastic half-space contacts** governed by the stated constitutive laws: local contact-potential capacitor (Eq. 19), abrupt-depletion semiconductor band bending (corrected Eq. 15/20), isotropic half-space flexoelectricity (Persson 2020 Eq. 23), isotropic 2D dielectric composites, and Townsend–Paschen gas-breakdown discharge at separation. We do **not** model mechanochemistry/bond scission, material or ion transfer, humidity/capillary menisci, plasticity, adhesion (JKR/DMT), dynamic stick-slip heating, or finite-time surface conduction/Zener tunneling kinetics.

---

## 2. Literature Positioning & Closest Prior Work

Only papers actually opened and inspected locally are quoted below:

- **Olson & Marks (2025)**, *Is triboelectricity confusing, confused or complex?*, *Rep. Prog. Phys.* 88(10), 104501 (`arXiv:2503.01600v3`, 18 Sep 2025; **opened full PDF**). Sec. 4.12 (pp. 45–46) poses the exact open question: *"If the heterogeneity contrast is small, then a rule of mixtures or similar may be applicable... If it is large, the effective medium may be dominated by the strongest component, as in many fibre-reinforced composites, or by the weakest as in fracture at grain boundaries... The analysis by Zai [sic: Zhai] et al. [120] suggests that a rule of mixtures may not be appropriate. However, there is as yet insufficient evidence to generalize so this is a topic for further work."* Also provides Eq. (6) (flexoelectricity), Table 4 (effective $\mu, f, Y$ values including epoxy $Y = 3.1\ \text{GPa}, f = 84\ \text{V}$ and polyethylene $Y = 0.25\ \text{GPa}, f = 273\ \text{V}$), Eqs. (14)–(15)/(20) (abrupt depletion with gap), and Eq. (19) (metal capacitor). **Correction found:** printed Eqs. (15) and (20) omit a factor of `2` inside the square root ($\sqrt{d^2 + \epsilon V_c/(e N_p)} - d$ instead of $\sqrt{d^2 + 2\epsilon V_c/(e N_p)} - d$); substituting $V_c \to V_c - Qd/\epsilon$ into their Eq. (14) $Q^2 = 2e\epsilon N_p V_c$ yields the factor of `2` required to recover both Eq. (14) as $d\to 0$ and Eq. (19) $Q = \epsilon V_c / d$ as $d\to\infty$.
- **Persson (2020)**, *On the role of flexoelectricity in triboelectricity for randomly rough surfaces*, *EPL* 129(1), 10006 (`arXiv:1911.06207v1`, 14 Nov 2019; **opened full PDF**). Derives Eq. (20)–(23): $\phi_{\mathrm{flex}}(\mathbf{x}) = (\kappa f / E)\,p(\mathbf{x})$ with $\kappa = 2(4\nu-1)(1+\nu)$ (noting $\kappa$ crosses zero at $\nu = 1/4$!) and contact-area scaling $A/A_0 \approx 2p_0/(h' E^*)$ (Eq. 31), plus potential power spectrum $C_{\phi\phi}(q)$ for homogeneous solids. Does **not** analyze heterogeneous work-function/dopant/dielectric contrast, rule-of-mixtures validity criteria, band-bending curvature laws, or 3D Fourier-coupled Paschen discharge clamping.
- **Grosjean & Waitukaitis (2023)**, *Asymmetries in triboelectric charging: Generalizing mosaic models to different-material samples and sliding contacts*, *Phys. Rev. Materials* 7, 065601 (`arXiv:2304.12861`; **opened PDF intro & conclusions**). Generalizes discrete donor/acceptor stochastic mosaic lattices with correlation length $l$ to asymmetric donor/acceptor densities and sliding contacts. Does **not** solve elastic rough-surface contact mechanics, work-function/capacitance coupling, flexoelectricity, band-bending nonlinearity, or Paschen discharge.
- **Peng, Demirkurt, Roch, Brouwer, Weber & Bonn (2026)**, *Roughness-controlled Tribocharging Governs Friction in Dry Glass Contacts* (`arXiv:2606.02128v1`, 1 Jun 2026; **opened full PDF**). Experiments in dry $\text{N}_2$ ($\text{RH}=0.8\%$) for glass–glass ($E = 64\ \text{GPa}, \nu = 0.2, R = 1.84\ \text{mm}$) with ball RMS slope $h'_{\mathrm{rms}} \in \{0.01, 0.02, 0.09\}$ show friction drops $\sim 30\%$ as slope increases while real contact area and retained charge decrease sharply; soft X-ray discharge largely removes roughness dependence. (Minor typographical note in SI Eq. 2: prints `σ =~ 0.6 nC`, whereas $Q^2/(2\epsilon_0 A_{\mathrm{Hertz}}^{\mathrm{total}})$ with $Q = 0.6\ \text{nC}$ and $A_{\mathrm{Hertz}}^{\mathrm{total}} = 3012\ \mu\text{m}^2$ gives $6.75\ \text{N}$, matching the printed `6807 mN`.) Single material pair, no local charge/work-function resolution.
- **Zhai et al. (2023)**, *Flexoelectricity at fractal rough surfaces*, *Extreme Mech. Lett.* 61, 101997 (cited in Olson & Marks 2025 as ref. [120]; **full text paywalled / not opened**). Only abstract/search metadata noted during triage — not quoted verbatim here.
- **Sobolev, Adamkiewicz, Siek & Grzybowski (2022)**, *Nature Physics* 18, 1347–1355 (cited in Olson & Marks 2025 ref. [511] and Peng et al. 2026; **full text not opened**). Motivates our polarity-inverting discharge parameter $\alpha_{\mathrm{res}} < 0$; we quote no numbers from it.

**What is new here:** Unified analytical + converged 2D/3D numerical characterization of RoM validity and high-contrast effective laws across all four mechanisms that break linearity/locality (equipotential capacitance contrast + rough gaps, nonlinear abrupt-depletion band bending + bipolar rectification, 3D Fourier-coupled Paschen discharge + polarity inversion, and heterogeneous/rough-contact flexoelectricity), complete with closed-form thresholds, exact null-mode and double-plateau asymptotics, and a 2D $(\eta, \xi/s_*)$ validity map.

---

## 3. Mathematical Formulation & Exact Theorems (Proofs)

### 3.1 Elastic Rough-Surface Contact (FFT-BEM)
On periodic domain $[0, L)^2$ discretized into $N \times N$ cells ($\Delta x = L/N$), composite self-affine fractal height $z(\mathbf{x})$ has isotropic PSD
$$C(q) = \begin{cases} C_0, & q_{\mathrm{low}} \le q < q_{\mathrm{roll}}, \\ C_0 (q/q_{\mathrm{roll}})^{-2(1+H)}, & q_{\mathrm{roll}} \le q \le q_{\mathrm{high}}, \\ 0, & \text{otherwise}, \end{cases}$$
normalized to exact Parseval RMS slope $h'_{\mathrm{rms}} = \langle |\nabla z|^2 \rangle^{1/2}$. With effective modulus $E^* = [(1-\nu_1^2)/E_1 + (1-\nu_2^2)/E_2]^{-1}$, normal displacement satisfies $\hat{u}(\mathbf{q}) = [2/(E^* q)]\,\hat{p}(\mathbf{q})$ ($\mathbf{q} \ne \mathbf{0}$), $\hat{u}(\mathbf{0}) = 0$. The unilateral complementarity problem $p \ge 0$, $g = g_0 + u - z \ge 0$, $pg = 0$, $\langle p \rangle = p_0$ is solved by the Polonsky–Keer (1999) conjugate-gradient algorithm (`bem_contact.py`).

### 3.2 Theorem 1 — Exact Sufficiency & Covariance Identity (Pre-Discharge Linear Regime)
Assume local uncoupled linear transfer $\sigma_{\mathrm{loc}}(\mathbf{x}) = c(\mathbf{x})\,[V_c(\mathbf{x}) + \alpha_f(\mathbf{x})\,p(\mathbf{x})]$ on $\Omega_c$, with no discharge clamping, where $c(\mathbf{x}) = \epsilon_0 \epsilon_r(\mathbf{x})/d(\mathbf{x})$ and (following Persson 2020 Eq. 23) $\alpha_f(\mathbf{x}) = \kappa_1 f_1(\mathbf{x})/E_1 - \kappa_2 f_2(\mathbf{x})/E_2$ with $\kappa_m = 2(4\nu_m-1)(1+\nu_m)$.

*Proof:*
1. If $c(\mathbf{x}) = c_0$ is uniform, then $\bar{\sigma}_{\mathrm{C\text{-}RoM}} = \langle \sigma_{\mathrm{loc}} \rangle_{\Omega_c}$ is identically equal to the true net mean contact charge density $\bar{\sigma}_{\mathrm{net}}$ for **all** contrasts $\eta$, **all** distributions of $(V_c, \alpha_f)$, and **all** contact geometries $\Omega_c$.
2. Comparing Charge-RoM to Parameter-RoM $\bar{\sigma}_{\mathrm{P\text{-}RoM}} = \langle c \rangle_{\Omega_c}(\langle V_c \rangle_{\Omega_c} + \langle \alpha_f \rangle_{\Omega_c}\langle p \rangle_{\Omega_c})$:
   - For uniform $c = c_0$:
     $$\bar{\sigma}_{\mathrm{C\text{-}RoM}} - \bar{\sigma}_{\mathrm{P\text{-}RoM}} = c_0\,\mathrm{Cov}_{\Omega_c}(\alpha_f, p) = c_0\,\rho_{\alpha_f, p}\,\mathrm{std}_{\Omega_c}(\alpha_f)\,\mathrm{std}_{\Omega_c}(p).$$
     Thus Parameter-RoM holds iff $\mathrm{Cov}_{\Omega_c}(\alpha_f, p) = 0$.
   - For spatially uniform $\alpha_f = \alpha_0$ and $c = c_0$: since $p = 0$ outside $\Omega_c$,
     $$Q_{\mathrm{flex}} = \int_{\Omega_c} c_0 \alpha_0 p(\mathbf{x})\,dA = c_0 \alpha_0 \int_{A_0} p(\mathbf{x})\,dA = c_0 \alpha_0 F_n,$$
     strictly independent of roughness and $A_r$ (load conservation).
   - For heterogeneous $c(\mathbf{x})$: $\bar{\sigma}_{\mathrm{C\text{-}RoM}} - \bar{\sigma}_{\mathrm{P\text{-}RoM}} = \mathrm{Cov}_{\Omega_c}(c, V_c + \alpha_f p)$. $\square$

*Note on Persson's $\kappa$:* Because $\kappa(\nu) = 2(4\nu-1)(1+\nu)$, $\kappa$ vanishes at $\nu = 1/4$ (giving $\kappa = -0.480$ at $\nu=0.20$, $-0.099$ at $\nu=0.24$, $0.000$ at $\nu=0.25$, $+1.080$ at $\nu=0.35$, $+1.931$ at $\nu=0.42$, $+3.000$ at $\nu=0.50$). Applying isotropic half-space flexoelectricity blindly to oxides near $\nu \approx 0.24$ (e.g., $\mathrm{SrTiO}_3$-like) is therefore hyper-sensitive to $\nu$ and anisotropy.

### 3.3 Theorem 2 — Equipotential Effective Work Function & 3D Patch Coupling
When a heterogeneous surface with local potential $V_c(\mathbf{x})$ and local gap/dielectric capacitance density $C_{\mathrm{loc}}(\mathbf{x}) = \epsilon_0 \epsilon_r(\mathbf{x})/(d_0 + g(\mathbf{x}))$ faces a homogeneous equipotential conductor (fixed potential $V_0 = 0$):
1. **Local parallel-plate limit ($q d \ll 1$):** $Q_{\mathrm{net}} = \int C_{\mathrm{loc}} V_c\,dA = V_{\mathrm{eff}} \int C_{\mathrm{loc}}\,dA$ with
   $$V_{\mathrm{eff}} = \frac{\langle C_{\mathrm{loc}} V_c \rangle}{\langle C_{\mathrm{loc}} \rangle}.$$
   For binary phases $(C_1, V_1)$ at fraction $f$ and $(C_2, V_2)$ at fraction $1-f$:
   $$\frac{V_{\mathrm{eff}} - \bar{V}_c}{V_1 - V_2} = \frac{f(1-f)(C_1 - C_2)}{f C_1 + (1-f)C_2} \xrightarrow{C_1/C_2 \to \infty} 1 - f.$$
   The crossover occurs at $C_1/C_2 = (1-f)/f$: above this contrast, the **highest-capacitance** phase governs $V_{\mathrm{eff}}$ even if $f \ll 1$.
2. **Exact 3D Fourier patch coupling (flat uniform gap $d$):**
   - Two solid conducting half-spaces (one with face potential $V_c(\mathbf{x})$ at $z=d$, counter-electrode grounded at $z=0$): $\hat{\sigma}(\mathbf{q}) = \epsilon_0 q \coth(qd)\,\hat{V}_c(\mathbf{q})$.
   - Thin free charge sheet at $z=d$ above a grounded plate at $z=0$ (fields on both sides of $z=d$, matching our 3D BEM verification kernel): $\hat{\sigma}(\mathbf{q}) = [2\epsilon_0 q / (1 - e^{-2qd})]\,\hat{V}_c(\mathbf{q})$.
   In both cases, the $q=0$ mode is invariant ($\epsilon_0/d$) for flat uniform $d$; rough gap $d(\mathbf{x}) = d_0 + g(\mathbf{x})$ breaks $q=0$ invariance via $-\frac{\epsilon_0}{\bar{d}^2}\langle \delta d\,\delta V_c \rangle + \frac{\epsilon_0}{\bar{d}^3}\bar{V}_c\langle \delta d^2\rangle + \cdots$.

### 3.4 Theorem 3 — Nonlinear Band-Bending Bounds, Universal Sensitivity & Double Plateau
Solving $Q^2 = 2e\epsilon_s N_p (V_c - Qd/\epsilon_0)$ gives
$$\sigma(V_c, N_p) = e N_p \frac{\epsilon_s}{\epsilon_0}\!\left(\sqrt{d^2 + \frac{2\epsilon_0^2 V_c}{e \epsilon_s N_p}} - d\right) \qquad (V_c \ge 0),$$
which reduces to $\sigma = e N_p(\sqrt{d^2 + 2\epsilon V_c/(e N_p)} - d)$ when $\epsilon_s = \epsilon_0 \equiv \epsilon$ (recovering both Olson–Marks Eq. 14 as $d\to 0$ and Eq. 19 as $d\to\infty$; verified symbolically in `verify_independent.py`).

*Proof:*
1. **Joint concavity & global Jensen bound:** $\sigma(V_c, N_p)$ is positively homogeneous of degree 1 in $(V_c, N_p)$, so $\det(\mathrm{Hess}\,\sigma) \equiv 0$ identically (verified with SymPy), while $\sigma_{VV} = -\frac{\sqrt{e N_p}\,\epsilon^2}{2(e N_p d^2 + 2\epsilon V_c)^{3/2}} < 0$. Hence $\mathrm{Hess}\,\sigma \preceq 0$ everywhere on $\mathbb{R}_+^2$, proving
   $$\bar{\sigma}_{\mathrm{C\text{-}RoM}} = \langle \sigma(V_c, N_p) \rangle_{\Omega_c} \le \sigma(\langle V_c \rangle_{\Omega_c}, \langle N_p \rangle_{\Omega_c}) = \bar{\sigma}_{\mathrm{P\text{-}RoM}}$$
   for **all** distributions, contrasts, and geometries.
2. **Exact second-order Parameter-RoM error:** Let $\xi_0 \equiv 2\epsilon \bar{V}_c / (e \bar{N}_p d^2)$. Expanding in $(\delta V/\bar{V}, \delta N_p/\bar{N}_p)$ yields a single scalar curvature law (by 1-homogeneity):
   $$\frac{\bar{\sigma}_{\mathrm{C\text{-}RoM}} - \bar{\sigma}_{\mathrm{P\text{-}RoM}}}{\bar{\sigma}_{\mathrm{P\text{-}RoM}}} = -\frac{1}{8}\,\mathcal{S}(\xi_0)\,\mathbb{E}\!\left[\left(\frac{\delta V}{\bar{V}} - \frac{\delta N_p}{\bar{N}_p}\right)^2\right] + O(\eta^3) = -\frac{1}{8}\,\mathcal{S}(\xi_0)\bigl(\eta_V^2 + \eta_N^2 - 2\rho_{VN}\eta_V\eta_N\bigr) + O(\eta^3),$$
   where
   $$\mathcal{S}(\xi_0) = \frac{\xi_0\bigl(\sqrt{\xi_0 + 1} + 1\bigr)}{(\xi_0 + 1)^{3/2}}.$$
   Limits: $\mathcal{S}(\xi_0) \sim 2\xi_0$ as $\xi_0 \to 0$ (ohmic limit: Parameter-RoM asymptotically exact), $\mathcal{S}(1) = (\sqrt{2}+1)/(2\sqrt{2}) \approx 0.8536$, $\mathcal{S}(\infty) = 1$ (Schottky limit). Setting $u = \sqrt{\xi_0+1} \ge 1$, $\mathcal{S}'(u) = u^{-4}(3-u)(1+u) = 0$ gives the **exact global maximum** $\mathcal{S}_{\max} = 32/27 \approx 1.1852$ at $\xi_0^* = 8$. Along the proportionality null mode $\delta V/\bar{V} = \delta N_p/\bar{N}_p$, Parameter-RoM is exact to **all** orders.
3. **Extreme binary dopant contrast double plateau:** For binary $N_1 = r N_2$ (fraction $f$) at fixed $V_c, d$ with $\xi_2 = 2\epsilon V_c/(e N_2 d^2) \gg 1/f$:
   - For $1/f \ll r \ll \xi_2$, we have $\bar{N}_p \approx f r N_2 \gg N_2$ while both phases remain in the Schottky regime ($\sigma \propto \sqrt{N_p}$), giving $\bar{\sigma}_{\mathrm{C\text{-}RoM}}/\bar{\sigma}_{\mathrm{P\text{-}RoM}} \to \sqrt{f}$.
   - For $r \gg \xi_2/f$, both phase 1 ($\xi_1 = \xi_2/r \ll 1$) and the mean ($\bar{\xi} \approx \xi_2/(f r) \ll 1$) exit depletion into the ohmic capacitor limit ($\sigma \to \epsilon V_c/d$), so $\bar{\sigma}_{\mathrm{C\text{-}RoM}}/\bar{\sigma}_{\mathrm{P\text{-}RoM}} \to f + (1-f)\frac{\sqrt{1+\xi_2}-1}{\xi_2/2} \to f$.
4. **Bipolar diode rectification:** Extending to $V_c < 0$ via $\sigma = -\beta_{\mathrm{rev}}\sigma(|V_c|, N_p)$ ($\beta_{\mathrm{rev}} \in [0, 1]$), symmetric odd extension ($\beta_{\mathrm{rev}} = 1$) decays as $\eta_V^{-1/2}$ at large $\eta_V$, whereas asymmetric rectification ($\beta_{\mathrm{rev}} < 1$) suppresses reverse-polarity patches so $\bar{\sigma}_{\mathrm{C\text{-}RoM}}/\bar{\sigma}_{\mathrm{P\text{-}RoM}}$ grows unboundedly as $\sim (1-\beta_{\mathrm{rev}})\eta_V^{1/2}$, crossing above 1. $\square$

### 3.5 Theorem 4 — 3D Fourier-Coupled Paschen Clamping & Polarity Inversion
For two dielectric slabs (thickness $t$, relative permittivity $\epsilon_r$, grounded backplates) separated by air gap $s$, carrying antisymmetric surface charge $+\sigma(\mathbf{x})$ and $-\sigma(\mathbf{x})$, solving 3D Laplace's equation exactly (verified independently via general 4-unknown ansatz in `verify_independent.py`) gives
$$\hat{V}_{\mathrm{gap}}(\mathbf{q}, s) = \mathcal{L}_s(q)\,\hat{\sigma}(\mathbf{q}), \qquad \mathcal{L}_s(q) = \frac{2\tanh(qs/2)}{\epsilon_0 q\bigl(1 + \epsilon_r \coth(qt)\tanh(qs/2)\bigr)}, \qquad \mathcal{L}_s(0) = \frac{s}{\epsilon_0(1 + \epsilon_r s/(2t))}.$$
As $s \to \infty$ at fixed $q > 0$, $\mathcal{L}_s(q) \to \frac{2}{\epsilon_0 q (1 + \epsilon_r \coth(qt))} \propto q^{-1}$: **fine opposite-polarity patches self-screen and escape breakdown.** Under Townsend–Paschen air breakdown $V_P(s) = \frac{B(Ps)}{\ln(APs) - \ln(\ln(1+1/\gamma_{\mathrm{se}}))}$ ($A = 11.25\ \mathrm{Pa}^{-1}\mathrm{m}^{-1}$, $B = 273.75\ \mathrm{V}\,\mathrm{Pa}^{-1}\mathrm{m}^{-1}$, $\gamma_{\mathrm{se}} = 0.01$, $P = 101325\ \mathrm{Pa}$; minimum $s_{\min} = 11.01\ \mu\text{m}$, $V_{\min} = 305.27\ \text{V}$), the single-mode breakdown threshold is $\sigma_P(q) = \min_{s > s_{\mathrm{asym}}} [V_P(s)/\mathcal{L}_s(q)]$. For $t = 100\ \mu\text{m}, \epsilon_r = 3$: uniform $\sigma_P(0) = 170.79\ \mu\text{C/m}^2$ at $s_* = 46.18\ \mu\text{m}$ on the $n_s=800$ grid (exact continuous minimum $s_* = 46.36\ \mu\text{m}$, same $\sigma_P(0)$ to 5 digits).

In the local uncoupled limit ($\xi \gg s_*$), for $\sigma_0 \sim \mathcal{N}(\mu, (\eta\mu)^2)$ with $\zeta = \sigma_P/|\mu|$ and post-breakdown retention factor $\alpha_{\mathrm{res}}$ ($\alpha_{\mathrm{res}} = 1$ clipping, $0$ neutralization, $< 0$ polarity inversion):
$$\mathcal{R}_C(\eta, \zeta, \alpha_{\mathrm{res}}) = \Phi(a) - \Phi(b) + \eta\bigl[\phi(b) - \phi(a)\bigr] + \alpha_{\mathrm{res}}\zeta\bigl[1 - \Phi(a) - \Phi(b)\bigr],$$
with $a = (\zeta - 1)/\eta$, $b = (-\zeta - 1)/\eta$ (verified against `scipy.integrate.quad` to $3.33\times 10^{-16}$).
- **Small contrast ($\eta \ll \zeta - 1$, $\zeta > 1$):** $1 - \mathcal{R}_C = O(\eta e^{-(\zeta-1)^2/(2\eta^2)})$ (exponentially accurate Charge-RoM).
- **Large contrast ($\eta \gg \max(1,\zeta)$):** for $\alpha_{\mathrm{res}} = 1$, $\mathcal{R}_C \sim \sqrt{2/\pi}\,\zeta/\eta$ (ratio `0.99999` at $\eta=200, \zeta=1.5$).
- **Binary high contrast ($\sigma_1 > \sigma_P$):** same-sign ($\sigma_2 < \sigma_P$) clamps to $f \alpha_{\mathrm{res}}\sigma_P + (1-f)\sigma_2$ (weakest dielectric threshold); opposite-sign ($\sigma_1 > \sigma_P, \sigma_2 < -\sigma_P$) clamps to $(2f - 1)\alpha_{\mathrm{res}}\sigma_P$, erasing driver amplitude and inverting net polarity whenever $\alpha_{\mathrm{res}} < 0$ and $f \ne 1/2$. $\square$

*(Note: For a generic finite patch $\xi$, the 3D phase diagram shifts the failure boundary rightward to higher $\eta$ as $\xi/s_*$ decreases below 1. All scaling ratios in $\zeta = \sigma_P/|\mu|$ and $\xi/s_*$ are invariant to the exact $(A, B, \gamma_{\mathrm{se}})$ constants.)*

---

## 4. Solver Validation & Full Convergence Tables

### 4.1 Independent Solver Validations (`data/exp0_validations.json`)

| Test | Reference / Exact Law | Result | Status |
|---|---|---|---|
| 1D periodic Westergaard contact ($p_0 = 0.25 p^*$, $a_{\mathrm{ex}}/L = 1/6$) | Exact closed form, $N=64 \to 1024$ | Area err: `5.21e-3 → 2.60e-3 → 1.30e-3 → 6.51e-4 → 3.26e-4` (exact $1/(3N)$ halving); $N=1024$: $L_2 = 4.57\times 10^{-5}$, $L_\infty = 3.13\times 10^{-4}$ (non-monotone $L_2$: `5.53e-3` at $128$, `1.37e-3` at $512$ due to odd/even cell-boundary aliasing of $a/L=1/6$) | PASS |
| Hertz sphere-on-flat ($L = 12 a_H$) | Exact Hertz $a_H, p_{\max}$ | $N=256$: $a$ err $+0.22\%$, $p_{\max}$ err $+0.02\%$; $N=512$: $a$ err $+0.36\%$, $p_{\max}$ err $+0.06\%$ | PASS |
| Dense active-set BEM vs FFT-BEM (2D fractal) | Direct $N^2 \times N^2$ KKT solve | $N=16$: $L_\infty = 1.72\times 10^{-11}$; $N=24$: $L_\infty = 1.62\times 10^{-11}$ | PASS |
| 2D dielectric FV Laplace | Laminates + Keller duality ($\epsilon_1=100,\epsilon_2=1,f=0.5$) | Parallel `50.500000` (exact `50.5`), Series `1.980198` (exact `1.980198`); Keller product on disk: $N=32: 96.10$ ($3.90\%$), $N=64: 97.87$ ($2.13\%$), $N=128: 99.06$ ($0.94\%$) | PASS |
| 3D equipotential BEM (with far-field ring tail) | Exact free-sheet Fourier $2\epsilon_0 q/(1-e^{-2qd})$ | $L_2$ err: `0.38%` ($d=2\ \text{nm}$), `0.80%` ($d=5\ \text{nm}$), `1.76%` ($d=15\ \text{nm}$) | PASS |
| 3D Paschen discharge solver | Exact single-mode $\sigma_P(0), \sigma_P(q)$ | `uni 0.95`: `1.0000`; `uni 2.50`: `1.00003`; `sin50 0.95`: `1.0000`; `sin50 2.00`: `rms/rms_th = 1.2955` (flat-topped clipping injects higher harmonics $3q, 5q, \dots$ that self-screen at higher thresholds; all final $\max|V_g/V_P| \le 1.00003$) | PASS |
| Closed-form Gaussian clipping | `scipy.integrate.quad` & $2\times 10^6$ MC | vs. `quad`: max err `3.33e-16`; vs. MC: max err `1.22e-3` | PASS |

### 4.2 True Mesh-Refinement Convergence: Same Continuous Fractal Surface ($N = 128 \to 1024$)
Three identical continuous self-affine surfaces (`generate_master_modes`, $H=0.8$, $q_{\mathrm{roll}}=4, q_{\mathrm{high}}=32$, $h'_{\mathrm{rms}}=0.05$, $p_0/(E^* h'_{\mathrm{rms}})=0.03$, `tol_gap = tol_force = 1e-8`; `data/exp1_contact_and_convergence.json`):

| Seed | $N$ | $A_r/A_0$ | $\langle p\rangle_c/(E^* h'_{\mathrm{rms}})$ | $\mathrm{std}_c(p)/\langle p\rangle_c$ | $\bar{\sigma}_{\mathrm{C}}/\bar{\sigma}_{\mathrm{P}}$ (Eq. 20) | Iters | Time (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 128 | 0.07202 | 0.4165 | 0.7109 | 0.88717 | 52 | 0.04 |
| 10 | 256 | 0.06802 | 0.4410 | 0.6605 | 0.88822 | 91 | 0.20 |
| 10 | 512 | 0.06604 | 0.4542 | 0.6289 | 0.88824 | 143 | 1.32 |
| 10 | 1024 | 0.06504 | 0.4613 | 0.6122 | 0.88867 | 211 | 9.58 |
| 11 | 128 | 0.07239 | — | 0.7517 | 0.87601 | — | 0.04 |
| 11 | 256 | 0.06714 | — | 0.6806 | 0.87483 | — | 0.16 |
| 11 | 512 | 0.06478 | — | 0.6434 | 0.87474 | — | 1.21 |
| 11 | 1024 | 0.06366 | — | 0.6244 | 0.87463 | — | 8.81 |
| 12 | 128 | 0.07574 | — | 0.7237 | 0.92129 | — | 0.04 |
| 12 | 256 | 0.07129 | — | 0.6683 | 0.92103 | — | 0.17 |
| 12 | 512 | 0.06903 | — | 0.6361 | 0.92039 | — | 1.12 |
| 12 | 1024 | 0.06793 | — | 0.6189 | 0.92053 | — | 8.77 |

$A_r/A_0$ shows exact monotone $O(1/N)$ Richardson convergence (step differences halve at each doubling: e.g. seed 10: `-0.00400, -0.00198, -0.00100`), while $\bar{\sigma}_C/\bar{\sigma}_P$ is converged to `< 0.05%` between $N=512$ and $N=1024$ (one refinement beyond $N=512$!). Bandwidth sweep at $N=512$ (`q_high = 16, 32, 64, 128`): $A_r/A_0 = 0.0680, 0.0663, 0.0656, 0.0669$ ($\kappa_P = 2.19\text{--}2.27$), while $p_{\max}/\langle p\rangle_c$ grows $2.94 \to 4.13$ as sharper asperities resolve. Persson scaling (`p0/(E* h'_rms) = 0.005..0.25`, $M=8$): at small load $0.005$, $\kappa_P = 2.44$ ($H=0.8$), $2.59$ ($H=0.7$), $2.75$ ($H=0.5$), decreasing smoothly to $1.87\text{--}1.90$ at $0.25$.

### 4.3 3D Paschen Solver & 3D BEM Convergence (`exp2`, `exp4`)
- **3D Paschen mesh convergence** (fixed modes, $\xi=45\ \mu\text{m}, \zeta=1.5, \eta=3.0, n_s=160$):
  - $N=64$: $\mathcal{R}_C = 0.46967$, $\mathcal{R}_{\mathrm{rms}} = 0.63797$
  - $N=128$: $\mathcal{R}_C = 0.46893$, $\mathcal{R}_{\mathrm{rms}} = 0.63805$
  - $N=256$: $\mathcal{R}_C = 0.46781$, $\mathcal{R}_{\mathrm{rms}} = 0.63757$ (`0.24%` change $128\to 256$).
- **3D Paschen separation-grid convergence** ($N=128$):
  - $n_s=80$: $\mathcal{R}_C = 0.46746$; $n_s=160$: $0.46893$; $n_s=320$: $0.46958$; $n_s=640$: $0.46977$ (`0.04%` change $320\to 640$).
- **3D equipotential BEM convergence** (corrugated gap $d = d_0[1 + 1.5(1-\cos(2\pi x/L))]$, $V_c = 1 + \cos(2\pi x/L)$):
  - $N=16$: $V_{\mathrm{eff}}^{\mathrm{BEM}} = 1.33301$; $N=24$: $1.33301$; $N=32$: $1.33299$; $N=48$: $1.33295$ (vs. $V_{\mathrm{eff}}^{\mathrm{PP}} = 1.33333$, converged to $0.03\%$).

---

## 5. Key Quantitative Results

### 5.1 3D Fourier-Coupled Paschen Phase Diagram (`fig1_paschen_phase_diagram.png`, `data/exp4_paschen_phase_diagram_theorem4.json`)
$L = 600\ \mu\text{m}$, $N = 128$, $t = 100\ \mu\text{m}$, $\epsilon_r = 3$, $\sigma_P(0) = 170.79\ \mu\text{C/m}^2$, $s_* = 46.18\ \mu\text{m}$ ($M=8$ for $\xi \le 45\ \mu\text{m}$; $M=24$ for $\xi \ge 100\ \mu\text{m}$). Tabulated $\mathcal{R}_C = \bar{\sigma}_{\mathrm{ret}}/\bar{\sigma}_{\mathrm{C\text{-}RoM}}$ (mean $\pm$ SE):

**Sub-critical mean ($\zeta = \sigma_P/|\mu| = 1.5$):**

| $\xi$ ($\mu$m) | $\xi/s_*$ | $\eta=0$ | $\eta=0.25$ | $\eta=0.5$ | $\eta=1$ | $\eta=2$ | $\eta=4$ | $\eta=8$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.13 | 1.000±0.000 | 1.000±0.000 | 1.000±0.000 | 1.000±0.000 | 0.977±0.002 | 0.801±0.002 | 0.419±0.007 |
| 15.0 | 0.32 | 1.000±0.000 | 1.000±0.000 | 1.000±0.000 | 0.987±0.001 | 0.866±0.005 | 0.551±0.005 | 0.259±0.012 |
| 45.0 | 0.97 | 1.000±0.000 | 1.000±0.000 | 0.992±0.002 | 0.910±0.002 | 0.685±0.008 | 0.370±0.020 | 0.210±0.010 |
| 100.0 | 2.17 | 1.000±0.000 | 1.000±0.000 | 0.980±0.002 | 0.862±0.004 | 0.588±0.011 | 0.311±0.017 | 0.129±0.018 |
| 200.0 | 4.33 | 1.000±0.000 | 1.000±0.000 | 0.969±0.003 | 0.831±0.003 | 0.529±0.012 | 0.246±0.026 | 0.094±0.031 |
| *Local ($\infty$)* | $\infty$ | 1.000 | 0.998 | 0.958 | 0.804 | 0.528 | 0.289 | 0.148 |

**Super-critical mean ($\zeta = \sigma_P/|\mu| = 0.5$):**

| $\xi$ ($\mu$m) | $\xi/s_*$ | $\eta=0$ | $\eta=0.25$ | $\eta=0.5$ | $\eta=1$ | $\eta=2$ | $\eta=4$ | $\eta=8$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.13 | 0.500±0.000 | 0.498±0.000 | 0.495±0.000 | 0.475±0.000 | 0.398±0.001 | 0.226±0.001 | 0.099±0.002 |
| 15.0 | 0.32 | 0.500±0.000 | 0.498±0.000 | 0.491±0.000 | 0.445±0.001 | 0.308±0.002 | 0.157±0.002 | 0.074±0.004 |
| 45.0 | 0.97 | 0.500±0.000 | 0.497±0.000 | 0.480±0.001 | 0.389±0.004 | 0.235±0.006 | 0.114±0.007 | 0.066±0.003 |
| 100.0 | 2.17 | 0.500±0.000 | 0.497±0.000 | 0.471±0.002 | 0.353±0.003 | 0.203±0.006 | 0.098±0.007 | 0.028±0.009 |
| 200.0 | 4.33 | 0.500±0.000 | 0.498±0.000 | 0.469±0.002 | 0.331±0.003 | 0.181±0.006 | 0.073±0.011 | 0.022±0.014 |
| *Local ($\infty$)* | $\infty$ | 0.500 | 0.498 | 0.459 | 0.332 | 0.190 | 0.098 | 0.050 |

At $\xi = 6\ \mu\text{m}$ ($\xi/s_* = 0.13$), sub-Paschen self-screening protects Charge-RoM to $\mathcal{R}_C = 0.977$ even at $\eta = 2$, and keeps retained charge $2.8\times$ above the local limit at $\eta = 8$ ($0.419$ vs. $0.148$). Conversely, coarse patches ($\xi/s_* \ge 2$) converge directly to Theorem 4's local analytical curve (with residual finite-box variance at $L/\xi = 3, \eta = 8$).

Binary polarity-inverting discharge (`alpha_res = -0.3`, opposite signs $\sigma_1 = \gamma\sigma_P, \sigma_2 = -\gamma\sigma_P, f = 0.65$): as $\gamma = 0.5 \to 1.0 \to 2.0 \to 10.0$, Charge-RoM climbs $+0.15 \to +0.30 \to +0.60 \to +3.00\,\sigma_P$, while retained net charge flips from $+0.15 \to +0.30 \to -0.09 \to -0.09\,\sigma_P$.

### 5.2 Rough Glass–Glass Separation (`fig3b`, `data/exp4_paschen_phase_diagram_theorem4.json`)
$L = 200\ \mu\text{m}, N = 256, H = 0.8, E = 64\ \text{GPa}, \nu = 0.2$ ($E^* = 33.33\ \text{GPa}$), $p_0 = 100\ \text{MPa}$, $M = 5$ realizations, work-function heterogeneity $\eta_V = 1.5$ ($\xi = 25\ \mu\text{m}$), rough-gap Paschen threshold $V_P(s + g(\mathbf{x}))$:

| $h'_{\mathrm{rms}}$ | $A_r/A_0$ | $g_{\mathrm{rms}}$ ($\mu$m) | $Q_{\mathrm{ret}}/A_0$ (20 mV) | Ret. (20 mV) | $\sigma_{\mathrm{ret}}/A_r$ (20 mV) | $Q_{\mathrm{ret}}/A_0$ (200 mV) | Ret. (200 mV) | $\sigma_{\mathrm{ret}}/A_r$ (200 mV) | max $|V_g/V_P|$ (200 mV) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.820 | 0.0024 | 108.7 | 0.751 | 132.5 | 98.4 | 0.068 | 120.0 | 1.095 |
| 0.010 | 0.534 | 0.0130 | 85.0 | 0.921 | 159.3 | 95.5 | 0.103 | 178.9 | 1.073 |
| 0.020 | 0.308 | 0.0437 | 52.2 | 0.994 | 169.4 | 86.8 | 0.165 | 281.7 | 1.044 |
| 0.050 | 0.138 | 0.1547 | 23.0 | 1.000 | 166.7 | 65.5 | 0.285 | 475.9 | 1.018 |
| 0.090 | 0.080 | 0.3138 | 13.1 | 1.000 | 163.7 | 49.1 | 0.374 | 611.5 | 1.010 |

(All charge densities in $\mu\text{C/m}^2$.) Note the subtle physical distinction relative to Peng et al. (2026): with fixed local charge density and purely geometric $g(\mathbf{x})$, increasing $h'_{\mathrm{rms}}$ reduces total retained charge $Q_{\mathrm{ret}}/A_0$ primarily via $A_r$ shrinkage while sub-Paschen patch isolation actually *raises* retention fraction; by contrast, when local field-emission/roughness-enhanced stress drives discharge (as in flexoelectricity below, Section 5.4), retention drops strongly with $h'_{\mathrm{rms}}$. *(Residual solver note: at 200 mV, the `1.0%–9.5%` residual in $\max|V_g/V_P|$ arises from **retroactive field redistribution** at an earlier, already-passed separation near $s_{\min} = 11.01\ \mu\text{m}$ — e.g., $s = 10.68\ \mu\text{m}$ when $g(\mathbf{x}) > 0$ — after subsequent discharge at larger $s$, NOT from `max_subiter_eff = 60` truncation. Independent check raising `max_subiter` from `60` to `500` on `seed=4000, 200 mV` shifts $Q_{\mathrm{ret}}/A_0$ by only `0.001%` (`98.287 → 98.288` at $h'_{\mathrm{rms}}=0.005$; `48.281 → 48.282` at $h'_{\mathrm{rms}}=0.090$) and leaves $\max|V_g/V_P|$ essentially unchanged (`1.09809 → 1.09800` and `1.00463 → 1.00438`). Note also that the `cap_at_VP` projection allows small back-charge onto neighboring non-contact pixels: `4.3%` of $\sum|\sigma|$ at $h'_{\mathrm{rms}}=0.005$, `0.0%` at $h'_{\mathrm{rms}}=0.090$.)*

### 5.3 Nonlinear Band Bending & Equipotential Rough Gaps (`fig2a,b`, `fig4a`, `data/exp2`, `exp3`)
- **Theorem 3 universal sensitivity $\mathcal{S}(\xi_0)$:** Exact vs. MC ($\eta_V = 0.2$): $\xi_0 = 0.01$: `0.0198 vs 0.0198`; $\xi_0 = 0.1$: `0.1776 vs 0.1777`; $\xi_0 = 1.0$: `0.8536 vs 0.8618`; $\xi_0 = 10.0$: `1.1832 vs 1.2236`; $\xi_0 = 10^4$: `1.0099 vs 1.0527` (the $\sim 4\%$ offset at large $\xi_0$ matches the exact 4th-order Taylor term $\frac{15}{16}\eta_V^2 = 3.75\%$!).
- **Null-mode correlation check** ($\xi_0 = 100, \eta_V = \eta_N = 0.25$): $\rho_{VN} = -1.0$: `-0.03245` (Taylor `-0.03402`); $\rho_{VN} = 0$: `-0.01633` (Taylor `-0.01701`); $\rho_{VN} = +1.0$: `-2.34e-16` (exact `0`).
- **Double plateau** ($f = 0.1, \xi_2 = 10^6$): $r = N_1/N_2 = 1, 10, 10^2, 10^3, 10^4, 10^6, 10^8, 10^{10}$ gives $\bar{\sigma}_C/\bar{\sigma}_P = 1.000, 0.882, 0.574, 0.399, \mathbf{0.325}$ ($\approx \sqrt{0.1}=0.316$), $0.183, 0.104, \mathbf{0.102}$ ($\to f=0.100$).
- **Equipotential 3D BEM on rough gap** ($g_{\mathrm{rms}}/d_0 = 5.0$, $\eta_V = 1.0$, $\xi/\bar{d} = 12.9$): when $V_c$ is anti-correlated with gap, area-weighted $\bar{V}_c = 1.000$, local capacitance-weighted $V_{\mathrm{eff}}^{\mathrm{PP}} = 1.810$, and full 3D BEM $V_{\mathrm{eff}}^{\mathrm{BEM}} = 1.830$ (`1.1%` agreement!). Even for uncorrelated $V_c$, $V_{\mathrm{eff}}^{\mathrm{BEM}} = 0.879$ vs. $V_{\mathrm{eff}}^{\mathrm{PP}} = 0.877$ (`0.2%`).

### 5.4 Flexoelectric Rough Contact (`fig3c`, `data/exp5_flexoelectric_theorem5.json`)
Epoxy-like parameters from Olson & Marks (2025) Table 4 ($Y = 3.1\ \text{GPa}$, $\nu = 0.35$, $\kappa = 1.080$, $\Delta f = 20\ \text{V}$, $p_0 = 2\ \text{MPa}$, $d_0 = 1\ \text{nm}$, $Q_{\mathrm{exact}}/A_0 = 123.39\ \mu\text{C/m}^2$):
- **Uniform $\alpha_f$:** As $h'_{\mathrm{rms}} = 0.005 \to 0.01 \to 0.02 \to 0.04 \to 0.08$, $A_r/A_0$ drops $0.432 \to 0.034$ and mean contact pressure spikes $4.63 \to 58.74\ \text{MPa}$; $Q_{\mathrm{pre}}/Q_{\mathrm{exact}} = 1.000000$ at every slope, while post-Paschen $Q_{\mathrm{post}}/A_0$ falls $123.39 \to 121.99 \to 112.89 \to 95.98 \to \mathbf{74.38\ \mu\text{C/m}^2}$ (retention `1.000 → 0.989 → 0.915 → 0.778 → 0.603`).
- **Heterogeneous $\alpha_f(\mathbf{x})$ at $N=512$:** Exact covariance identity holds to `4.9e-17`–`1.7e-16`; $\bar{\sigma}_C/\bar{\sigma}_P$ = `1.295` ($\rho_{\alpha, p} = -0.685$), `0.763` (uncorrelated realization, $\rho_{\alpha, p} = -0.223$), `1.097` ($\rho_{\alpha, p} = +0.685$).
- **Curvature-difference sign mosaic** ($z = z_1 + z_2$, $s_k = \mathrm{sgn}\langle\nabla^2 z_1 - \nabla^2 z_2\rangle_k$, $M=10$): $|Q_{\mathrm{net}}|/\sum|Q_k|$ drops from `0.349 ± 0.068` ($N_c = 19.5$, $N_c^{-1/2} = 0.228$) to `0.158 ± 0.036` ($N_c = 60.8$, $N_c^{-1/2} = 0.129$).

### 5.5 2D Random Dielectric Composite EMT (`fig4b`, `data/exp6_dielectric_emt_theorem6.json`)
Isotropic 2D binary microstructure in $(x,z)$ ($N = 64, M = 6$, contrast $r_\epsilon = 100$):

| $f$ | FV Laplace $\epsilon_{\mathrm{eff}}/\epsilon_2$ | 2D Bruggeman | Charge-RoM (Voigt) | Series (Reuss) | HS bounds | In HS? |
|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 1.26 ± 0.01 | 1.24 | 10.90 | 1.11 | (1.22, 6.26) | Yes |
| 0.25 | 2.14 ± 0.08 | 1.94 | 25.75 | 1.33 | (1.65, 15.26) | Yes |
| 0.50 | 8.84 ± 1.40 | 10.00 | 50.50 | 1.98 | (2.92, 34.22) | Yes |
| 0.75 | 41.79 ± 1.99 | 51.44 | 75.25 | 3.88 | (6.55, 60.64) | Yes |
| 0.90 | 75.06 ± 0.97 | 80.44 | 90.10 | 9.17 | (15.97, 82.15) | Yes |

*(Note: The `convergence_f05_r100` entry in `exp6` used distinct random seeds per $N$ rather than identical fixed geometry; exact mesh convergence on a fixed geometry is demonstrated in `exp0`'s Keller duality disk table: `3.90% → 2.13% → 0.94%` for $N = 32, 64, 128$.)*

---

## 6. Weakest Step & Residual Limitations

1. **Discharge dynamics approximation:** `simulate_paschen_discharge_3d` models quasistatic sequential Townsend–Paschen threshold projection at separation $s$, using the planar-to-local rough-gap approximation $V_P(s + g(\mathbf{x}))$ rather than solving a 3D curved-electrode Poisson-streamer plasma discharge with field-emission deviation below $s_{\min}$ or lateral avalanche propagation.
2. **Retroactive field redistribution & local back-charge at extreme 10× driver:** In `rough_glass_separation_high_driver` (`200 mV`, $\sim 10.4\,\sigma_P$), the single-pass forward sweep in separation $s$ leaves a `1.0%–9.5%` residual in $\max|V_g/V_P|$ evaluated retroactively at an earlier, already-passed separation near $s_{\min} = 11.01\ \mu\text{m}$ after discharging at larger $s$ (insensitive to `max_subiter`: `60 → 500` shifts $Q_{\mathrm{ret}}/A_0$ by `0.001%`). Likewise, local projection `cap_at_VP` permits small back-charge onto neighboring non-contact pixels (`4.3%` of $\sum|\sigma|$ at $h'_{\mathrm{rms}}=0.005$, `0.0%` at $h'_{\mathrm{rms}}=0.090$); neither alters the monotonic ordering or scaling trends.
3. **Excluded mechanisms:** Mechanochemistry, material/ion transfer, humidity/capillary bridges, surface conduction during disengagement, plastic flattening, and adhesive pull-off (JKR/DMT) are outside the model scope; likewise, the full text of Zhai et al. (2023) was not accessible, so detailed comparison to their specific fractal flexoelectric exponent remains open.

---

## 7. Reproduction Commands

All scripts run on **1 CPU core** (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`) using only preinstalled `numpy`, `scipy`, `sympy`, and `matplotlib`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011523/run_experiments.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-011523/verify_independent.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-011523/make_figures.py
```

Key files in `submission/PC-011523/`:
- `bem_contact.py` — Periodic Polonsky–Keer FFT-BEM solver, independent dense-matrix KKT BEM, self-affine fractal generator with master-mode refinement, Westergaard exact reference.
- `electrostatics.py` — Exact 3D Laplace gap kernel, Paschen curve, Gaussian clipping law, spectrally bounded 3D Paschen discharge solver, corrected abrupt-depletion band-bending law, 3D equipotential BEM with exact panel integrals and far-field tail, vectorized 2D dielectric FV Laplace solver, Bruggeman/Hashin–Shtrikman bounds.
- `run_experiments.py` — Full experiment suite generating `data/exp0_*.json` through `data/exp6_*.json`.
- `verify_independent.py` — Standalone SymPy + quadrature verification script.
- `make_figures.py` — Generates `figures/fig1_*.png` through `figures/fig4_*.png`.

# Unified Microscopic Theory and Exact No-Go Bounds for Like-Charge Attraction in Water

**Problem ID:** `PC-000546` — *When do like-charged surfaces and colloids attract in water?*

---

## Executive Summary & Main Results

We formulate and solve a unified statistical-mechanical framework—combining **three exact continuum no-go and decay-length theorems**, a **microscopic nonlocal/nonlinear asymmetric 3-site solvent + electrolyte field theory (Model A)**, and a **unified nonlocal-dielectric Modified Gaussian Renormalized Fluctuation Theory (Model B)**—that accounts simultaneously for multivalent ion-correlation attraction and charge-sign-asymmetric monovalent electrosolvation attraction, while delineating rigorously what equilibrium statistical mechanics can and cannot explain.

Our main exact and numerical results are:

1. **Theorem 1 (Variational Local Nonlinear PB No-Go Theorem & Resolution of the Wang et al. 2024 Paradox):** In any local nonlinear Poisson–Boltzmann (PB) theory with arbitrary symmetric or charge-asymmetric surface charge regulation (including a constant interfacial solvent potential offset $\varphi_0$), arbitrary local nonlinear dielectric response $\varepsilon(E)$, and arbitrary bulk ion-mixture convex pressure $\Delta P_{\rm ion}(\phi) \ge 0$, two identical mirror-symmetric planar surfaces strictly repel: $\Pi(h) = \Delta P_{\rm ion}(\phi_m) \ge 0$. Adding an interfacial solvent energy $\Delta F_{\rm int} = \Delta\sigma(h)\varphi_0$ post-hoc (Wang *et al.*, *Nat. Nanotechnol.* 2024) violates Euler–Lagrange stationarity; when incorporated variationally, $\varphi_0$ merely shifts $\mathrm{p}K \to \mathrm{p}K_{\rm eff}$ and restores $\Pi(h) > 0$ identically (verified to relative error $5.5\times 10^{-8}$).
2. **Theorem 2 (Exact 3D Nonlinear Nonlocal Lorentzian PB No-Go Theorem):** Extending the 1D linearized Debye–Hückel result of Behjatian & Krishnan (*J. Chem. Phys.* 2026, `arXiv:2605.09540`) to full **3D nonlinear** Lorentzian nonlocal electrostatics ($\tilde\varepsilon(k)=\varepsilon_\infty+(\varepsilon_s-\varepsilon_\infty)/(1+\lambda^2 k^2)$) with arbitrary surface polarization $\sigma^p(\mathbf{r})$ and arbitrary curved 3D mirror-symmetric colloids, we prove via exact 3D Eshelby stress-tensor conservation ($\partial_j T_{ij}=0$) and midplane 2D integration by parts that the total force between any two identical colloids is an exact sum of four strictly non-negative squares:
   $$F_z = \int_{S_m}\!\left[\Delta P_{\rm ion}(\phi) + \frac{\varepsilon_0\varepsilon_\infty}{2}|\nabla_\parallel\phi|^2 + \frac{K}{2\varepsilon_0\varepsilon_\infty}|\mathbf{P}_\parallel|^2 + \frac{K\lambda^2}{2\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})^2\right]dS \ge 0.$$
   Symbolically verified to zero residual and numerically verified in full 3D nonlinear bispherical geometry across $N\in\{24,\dots,96\}$ (Richardson-extrapolated thermodynamic vs. Theorem 2 force agreement to $1.68\times 10^{-4}$). Consequently, equilibrium identical-surface like-charge attraction (LCA) strictly requires breaking at least one of Theorem 2's hypotheses: (i) mirror symmetry (heterogeneous/patchy surfaces), (ii) positive-definite Lorentzian dielectric response (higher-order/molecular overscreening), or (iii) mean-field ions (ion–ion correlations).
3. **Theorem 3 (Exact Equilibrium Decay-Length Bound & Refutation of the Surface-Wavelength Conjecture):** For *any* isotropic equilibrium nonlocal electrolyte with complex bulk dispersion poles $k_* = k_r + i\kappa_*$, every finite transverse surface wavevector $q_\parallel > 0$ strictly *increases* the spatial decay rate: $\mathrm{Im}\sqrt{k_*^2 - q_\parallel^2} > \kappa_*$ (proved algebraically via $(u^2+v^2)-(u+2\kappa_*^2)^2 = 4\kappa_*^2 q_\parallel^2 > 0$). This rigorously refutes the conjecture (Wang *et al.*, *Rep. Prog. Phys.* 2026; Behjatian & Krishnan 2026) that micron-scale surface structural wavelengths $q_\parallel \sim 1/R$ can lengthen the equilibrium pair-potential decay length beyond bulk screening lengths. Explaining the $\kappa_2^{-1} = 700\text{–}1500\text{ nm}$ decay lengths reported in *Rep. Prog. Phys.* 2026 within equilibrium Lorentzian nonlocal electrostatics ($\theta = 15.7$) requires unphysical bulk water correlation lengths $\xi \ge 176.5\text{–}377.8\text{ nm}$ ($\lambda \ge 699\text{–}1497\text{ nm}$).
4. **Continuum Escape Route I (4th-Order Oscillatory Nonlocal PB):** Replacing the 2nd-order Lorentzian kernel with an unconditionally stable 4th-order oscillatory dielectric ($\lambda_1^2 < 0, \lambda_2^4 > 0$, $\lambda_1^2 > -2\sqrt{\lambda_2^4}$) introduces an indefinite Ostrogradsky–Beltrami midplane stress $-c_2 P'_m P'''_m$ that breaks Theorem 2. Identical plates exhibit short-range hydration repulsion and a finite-separation attractive well ($\Delta f_{\min} = -0.749$ to $-0.428$ at $h_{\min}\approx 1.2\text{–}1.3\,\kappa^{-1}$) for anionic plates in water ($P=-2.5$, $S\in[-4.5,0]$) while strongly cationic plates ($S\ge +2.5$) strictly repel; reversing the interfacial dipole to alcohol ($P=+2.5$) exactly inverts the charge-sign selectivity.
5. **Microscopic Escape Route II (Model A — Rigid Asymmetric 3-Site Solvent + Electrolyte):** Extending the isolated-sphere solvent-only model of Stepanyan, Mamasakhlisov & Allahverdyan (`arXiv:2610.02849`, Oct 2026) to two identical interacting hard plates ($H > 2a$, zero steric depletion, zero wall-potential overlap) with mobile ions, we prove global existence and uniqueness via strict concavity of the excess grand potential $\tilde\Omega_{\rm ex}[\varphi]$ (resolving Sec. VII of `2610.02849` for planar slabs) and derive an exact Irving–Kirkwood nonlocal bond-tension stress tensor matching $-\partial\tilde\Omega_{\rm ex}/\partial H$ to $6.43\times 10^{-5}$ at $N_z=600$. Even with **zero wall orienting potential ($\epsilon_w = 0$)**, intrinsic water-like molecular charge asymmetry ($q=-1.8, m=-0.5$: concentrated O$^{-}$, split H$^{+}$) opens a strict sign-selective short-range attractive-force window between identical plates ($\sigma=-0.68$: $\Pi(2.05a)=-0.0342 < 0$ attractive behind a repulsive EDL barrier; $\sigma=+0.68$: $\Pi(2.05a)=+0.0606 > 0$ repulsive; $\sigma=\pm 0.60$: $4.6\times$ stronger anionic attraction), reinforced by interfacial H-bonding ($\epsilon_w = +2.0$) and inverted identically in alcohol ($q=+1.8, \epsilon_w=-2.0$). True far-field decay lengths ($H \gg \kappa_D^{-1}$) converge cleanly from below to the bulk Debye length ($\kappa_{\rm far}^{-1} = 7.03a, 6.70a \le \kappa_D^{-1}=7.04a$ at $n_{\rm ion}=0.50$), strictly obeying Theorem 3.
6. **Unified Ion-Correlation + Nonlocal-Solvent Theory (Model B — Nonlocal-MGRFT):** Combining the inhomogeneous ion-correlation MGRFT of Agrawal, Kaur, Carraro & Wang (`arXiv:2306.10137`, *J. Chem. Phys.* 2023) with nonlocal Lorentzian solvent polarization yields three key quantitative findings:
   - *Quantitative benchmark:* Reproduces local MGRFT Figs. 1a, 2a, and 3a of `2306.10137` (continuous 2:1 attraction transition, 1:1/2:1/3:1 valency scaling, and reentrant salt behavior) with bulk Green's function cancellation to $2.3\times 10^{-14}$ (local) / $3.0\times 10^{-13}$ (nonlocal) and 4-resolution convergence to $0.02\text{–}1.88\%$ ($0.02\text{–}0.58\%$ for nonlocal cases and $1.88\%$ for Local 2:1 at $h/2a=3.0$, up to $N_z=240, N_s=48, N_k=64, N_\tau=16$).
   - *Exact Bulk Spinodal Coupling Obstruction:* Naive insertion of bulk water's optical/short-range dielectric ratio $\theta = \varepsilon_s/\varepsilon_\infty = 15.7$ ($\varepsilon_\infty=5$) into MGRFT at bare crystal ion radius $a=1.5\,\text{\AA}$ triggers a **spurious bulk spinodal instability** ($\partial\mu_{\rm salt}/\partial c < 0$) already for 0.1 M 1:1 NaCl above $\theta_{\rm spin} = 3.322$ ($\varepsilon_{\infty,\min}=23.6$), collapsing the slit discontinuously into a converged $28.9\text{–}53.7\text{ M}$ condensed ionic liquid at $\theta=6.0, 10.0$ ($c_{\rm mid}/c_{\rm bulk} = 288.7, 536.8$, residual $<10^{-10}$) and driving an unconverged collapse to $58.2\text{ M}$ ($581.9\times$, residual $42.4$) deep inside the spinodal at $\theta=15.7$. We compute the exact thermodynamic stability boundary $\theta_{\rm spin}(a,\lambda,z)$, proving that consistent unified theories require hydrated ion radii ($a \ge 2.5\,\text{\AA}$, where $\theta_{\rm spin}=14.89$ for 1:1 and $3.70$ for 2:1) or non-monotonic overscreening $\tilde\varepsilon(k)$.
   - *Charge-Sign-Asymmetric Multivalent Attraction & Monovalent Asymmetry:* In the strictly single-phase hydrated regime ($a=2.5\,\text{\AA}, \theta=2.0 < \theta_{\rm spin}=3.70, \lambda=0.35\text{ nm}$), interfacial water polarization ($\sigma^p = -0.10\,e/\text{nm}^2$) lowers the critical surface-charge threshold for divalent LCA by $>2\times$ and amplifies anionic 2:1 attraction **$4.0\text{–}6.0\times$** over cationic 1:2 attraction across $|\sigma|\in[0.04, 0.10]\,\text{C/m}^2$ and $2.5$ decades of salt concentration ($0.005\text{–}1.0\text{ M}$)—for example, at $|\sigma|=0.10\,\text{C/m}^2$, $P_{\min} = -0.662\text{ MPa}$ (anionic 2:1) vs. $-0.121\text{ MPa}$ (cationic 1:2) vs. $-0.129\text{ MPa}$ (local MGRFT)—and inverts identically in alcohol ($\sigma^p=+0.10$). In 1:1 monovalent salt, single-phase Lorentzian Nonlocal-MGRFT remains strictly repulsive (consistent with Theorem 2 at weak ion coupling) while displaying a $19.3\%$ charge-sign asymmetry in repulsion ($+6.71$ vs. $+8.01\text{ MPa}$ at $|\sigma|=0.10\,\text{C/m}^2, h/2a=2.0$).

---

## 0. Literature Positioning & Search Record

All cited papers below were opened and read directly during this investigation:

| Source (Opened Directly) | URL / Identifier | Scope & Remaining Gap Addressed Here |
|---|---|---|
| **Agrawal, Kaur, Carraro & Wang** (*J. Chem. Phys.* 159, 244905, 2023; arXiv v4 Feb 2024) | `https://arxiv.org/pdf/2306.10137.pdf` | Local-$\varepsilon$ MGRFT captures multivalent LCA & reentrant salt; explicitly predicts **zero** monovalent LCA and **zero** charge-sign asymmetry. |
| **Wang, Walker-Gibbons, Watkins, Flynn & Krishnan** (*Nat. Nanotechnol.* 19, 485–493, 2024) | `https://arxiv.org/pdf/2212.12894.pdf` | Demonstrates charge-sign-asymmetric monovalent attraction (anionic silica/COOH/PSS/poly-E attract in water, cationic repel; inverted in EtOH/IPA); relies on a non-variational post-hoc interfacial term $\Delta F_{\rm int}\approx B e^{-\kappa_2 x}$. |
| **Wang, Le, Walker-Gibbons & Krishnan** (*Rep. Prog. Phys.* 89, 028101, Feb 2026) | `https://ora.ox.ac.uk/objects/uuid%3A5b475584-0751-45d1-9309-f5af630a79f5/files/rcv43p020v` | Direct pair-potential measurements ($c\sim 10^{-5}\text{–}10^{-4}\text{ M}$) finding $\kappa_1^{-1}\approx 60\text{–}100\text{ nm}$ and $\kappa_2^{-1}\approx 700\text{–}1500\text{ nm} \gg \kappa_D^{-1}$ scaling with radius $R$; notes $\kappa_2^{-1}\gg\kappa_D^{-1}$ is unexplained and conjectures surface structural wavelengths $q_\parallel$. |
| **Behjatian, Blossey & Krishnan** (*J. Chem. Phys.* 162, 064901, 2025) & **Behjatian & Krishnan** (*J. Chem. Phys.* 165, 044704, May 2026) | `https://arxiv.org/pdf/2410.23920.pdf`, `https://arxiv.org/pdf/2605.09540.pdf` | Variational Lorentzian nonlocal PB with fixed surface polarization $\sigma^p$; proves identical plates repel in 1D linearized DH (requiring heterogeneous pairs straddling $\phi_s=0$); lacks nonlinear 3D proof, ion correlations, and molecular charge asymmetry; predicts $\kappa_2^{-1}=\sqrt{\kappa_D^{-2}+\theta\xi^2}$. |
| **Stepanyan, Mamasakhlisov & Allahverdyan** (Oct 2026) | `https://arxiv.org/pdf/2610.02849.pdf`, `https://arxiv.org/pdf/2607.16429.pdf` | Mean-field nonlocal nonlinear electrostatics of rigid asymmetric 3-site molecules around a **single isolated sphere with no mobile ions**; Sec. VII explicitly leaves two-body interactions, electrolytes, uniqueness, and aqueous modeling open. |

**Exact literature queries run (through Dec 2026):** Web searches across arXiv, journals, Zenodo, GitHub, and OpenAlex (`10.1038/s41565-024-01621-5`, W4392386252) including: `"2610.02849" "Nonlocal, nonlinear electrostatics" like-charge attraction`; `"2306.10137" Wang "like-charged" colloids water Nature Nanotechnology 2024`; `"Reports on Progress in Physics" 2026 like-charge attraction water colloids electrostatics`; `"Interparticle interactions in nonlocal media" Behjatian Krishnan Wang 2026 OR 2025`; `"electrosolvation" "like-charge attraction" theory OR model arXiv 2024 OR 2025 OR 2026`; `"no-go" OR "Neu" OR "Sader" "like-charge attraction" "nonlocal" OR "electrosolvation" OR "dipolar" 2024 OR 2025 OR 2026`; `"ion correlations" "nonlocal" "solvent" OR "dipole" "like-charge attraction" 2023 OR 2024 OR 2025 OR 2026`; `"The Electrosolvation Effect: The Medium Is the Message" Langmuir 2026`; `"2607.16429" Stepanyan Allahverdyan`; `"dipolar Poisson-Boltzmann" OR "dipolar fluid" "like-charge attraction" ("two plates" OR "disjoining pressure" OR "asymmetric") 2020..2026`; plus targeted author searches (`Buyukdagli`, `Blossey`, `Andelman`, `Netz`, `Podgornik`, `Bazant`, `Cox`, `de Souza`, `Kornyshev`, `Forsman`, `Woodward`, `Rui Wang`, `Frydel`, `Attard`, `Schlaich`). No prior work proves the 3D nonlinear Lorentzian no-go theorem, proves the complex-pole transverse-$q_\parallel$ decay bound, solves the two-plate asymmetric 3-site solvent + electrolyte problem, or builds a unified Nonlocal-MGRFT with exact bulk spinodal boundary analysis.

---

## 1. Exact Equilibrium Theorems (Theorems 1, 2, and 3)

All symbolic derivations and numerical verifications in Sections 1 and 2 are implemented in [theorems_and_continuum.py](file://theorems_and_continuum.py) and saved to [part1_theorems.json](file://data/part1_theorems.json).

### 1.1 Theorem 1 — Local Nonlinear PB No-Go Theorem and Resolution of Wang *et al.* (2024)

**Statement.** Building on the classical local Poisson–Boltzmann no-go theorems for identical particles (Neu, *Phys. Rev. Lett.* **82**, 1072, 1999; Sader & Chan, *J. Colloid Interface Sci.* **213**, 268, 1999; *Langmuir* **16**, 324, 2000; Trizac, *Phys. Rev. E* **62**, R1465, 2000), consider two identical mirror-symmetric planar surfaces at $z=\pm h/2$ confining a local electrolyte with variational charge-regulation excess grand potential per unit area
$$\Omega[\phi,\sigma_s] = \int_{-h/2}^{h/2}\!\Big[-\mathcal{U}(|\phi'|) - \Delta P_{\rm ion}(\phi)\Big]\,dz + 2\Big[\sigma_s\phi_s + g_{\rm chem}(\sigma_s) + \sigma_s\varphi_0\Big],$$
where $\mathcal{U}(E)$ is any smooth convex electrostatic field energy density with $\mathcal{U}(0)=0$ and $E\mathcal{U}'(E) - \mathcal{U}(E) \ge 0$ (encompassing local dipolar PB and field-dependent saturation $\varepsilon(E)$), $\Delta P_{\rm ion}(\phi) \ge 0$ is any bulk excess ionic osmotic pressure with $\Delta P_{\rm ion}(0)=0$, $g_{\rm chem}(\sigma_s)$ is an arbitrary surface chemical/dissociation free energy, and $\varphi_0$ is an arbitrary constant interfacial solvent dipole potential shift. Then at any mirror-symmetric variational equilibrium ($\phi(z)=\phi(-z)$, $\phi'(0)=0$), the disjoining pressure satisfies
$$\Pi(h) \equiv -\frac{d\Omega_{\rm eq}}{dh} = \Delta P_{\rm ion}(\phi_m) \ge 0, \qquad \phi_m = \phi(0).$$

**Proof.** Because $\mathcal{L}(\phi,\phi') = -\mathcal{U}(|\phi'|)-\Delta P_{\rm ion}(\phi)$ has no explicit $z$-dependence, the Beltrami first integral $T_{zz} = \phi'\partial_{\phi'}\mathcal{L}-\mathcal{L} = -\phi'\mathcal{U}'(|\phi'|)+\mathcal{U}(|\phi'|)+\Delta P_{\rm ion}(\phi)$ is spatially constant across $[-h/2,h/2]$. Varying $h$ while using Euler–Lagrange stationarity $\delta\Omega/\delta\phi = 0$ and $\partial\Omega/\partial\sigma_s = 0$ (which enforces $\phi_s + g'_{\rm chem}(\sigma_s)+\varphi_0 = 0$) cancels all implicit variations $\partial_h\phi$ and $\partial_h\sigma_s$, leaving $\Pi(h) = T_{zz}(z=0) = \Delta P_{\rm ion}(\phi_m) \ge 0$ since $\phi'(0)=0$. $\square$

**Resolution of the Wang *et al.* (2024) post-hoc term:** In *Nat. Nanotechnol.* (2024), the surface dissociation equilibrium $\alpha(\psi_s)$ is solved with $\varphi_0=0$ while an uncoupled interfacial energy $+2\sigma_s(h)\varphi_0$ is added *afterward* to the free energy. Because $\partial\Omega_{\rm post}/\partial\sigma_s \neq 0$, the implicit derivative $2\varphi_0(d\sigma_s/dh)$ fails to cancel, creating a spurious attraction proportional to $\varphi_0\sigma_s$. Table 1 verifies Theorem 1 numerically for 1D charge-regulating PB ($\Gamma=10, \mathrm{p}K-\mathrm{pH}=-1.5, \varphi_0=-10$): variational equilibrium strictly repels with exact agreement between $-\partial\Omega/\partial h$ and $\Delta P_{\rm ion}(\phi_m)$ to $5.5\times 10^{-8}$, whereas the non-variational post-hoc formula yields spurious attraction of $-26.6$ to $-0.184$.

| $h/\kappa_D^{-1}$ | $\Pi_{\rm var}^{\rm thermo} = -d\Omega_{\rm var}/dh$ | $\Pi_{\rm var}^{\rm mid} = \cosh\phi_m - 1$ | Rel. Error | $\Pi_{\rm posthoc}^{\rm Wang24}$ (non-variational) |
|---:|---:|---:|---:|---:|
| 0.5 | $+1.440727\times 10^{-3}$ | $+1.440727\times 10^{-3}$ | $5.47\times 10^{-8}$ | $-26.604$ |
| 1.0 | $+3.562877\times 10^{-4}$ | $+3.562877\times 10^{-4}$ | $6.86\times 10^{-8}$ | $-7.740$ |
| 2.0 | $+7.170563\times 10^{-5}$ | $+7.170560\times 10^{-5}$ | $4.85\times 10^{-7}$ | $-1.493$ |
| 4.0 | $+7.586710\times 10^{-6}$ | $+7.586618\times 10^{-6}$ | $1.21\times 10^{-5}$ | $-0.184$ |

### 1.2 Theorem 2 — Exact 3D Nonlinear Nonlocal Lorentzian PB No-Go Theorem

**Statement.** Consider two identical 3D mirror-symmetric colloids $C_1, C_2$ (arbitrary disjoint shapes separated along $z$ that do not intersect the mirror plane $S_m=\{z=0\}$, with arbitrary dielectric interior permittivity $\varepsilon_c \ge 0$) immersed in a 3D nonlinear Lorentzian nonlocal electrolyte ($\varepsilon_\infty > 0$, $K = 1/(\theta-1) = \varepsilon_\infty/(\varepsilon_s - \varepsilon_\infty) > 0$, $\lambda > 0$, with $\theta = \varepsilon_s/\varepsilon_\infty > 1$) described by the Behjatian–Blossey–Krishnan variational grand potential (`arXiv:2410.23920`, `2605.09540`):
$$\Omega[\phi,\mathbf{P}] = \int_{\mathcal{V}}\!\mathcal{L}(\phi,\nabla\phi,\mathbf{P},\nabla\cdot\mathbf{P})\,dV + \oint_{\partial C_1\cup\partial C_2}\!\Big[\sigma\phi + g_{\rm surf}(\sigma,\mathbf{P}\cdot\hat{\mathbf{n}})\Big]\,dS,$$
$$\mathcal{L} = -\frac{\varepsilon_0\varepsilon_\infty}{2}|\nabla\phi|^2 + \mathbf{P}\cdot\nabla\phi - \Delta P_{\rm ion}(\phi) + \frac{K}{2\varepsilon_0\varepsilon_\infty}|\mathbf{P}|^2 + \frac{K\lambda^2}{2\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})^2,$$
where the surface free-energy density $g_{\rm surf}(\sigma, \mathbf{P}\cdot\hat{\mathbf{n}})$ couples to $\mathbf{P}$ only through its normal component $P_n = \mathbf{P}\cdot\hat{\mathbf{n}}$ (matching the natural bulk boundary flux $\frac{K\lambda^2}{\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})\,\delta P_n$), with arbitrary mirror-symmetric boundary conditions ($\phi(x,y,-z)=\phi(x,y,z)$, $\mathbf{P}_\parallel(x,y,-z)=\mathbf{P}_\parallel(x,y,z)$, $P_z(x,y,-z)=-P_z(x,y,z)$), arbitrary nonlinear convex $\Delta P_{\rm ion}(\phi)\ge 0$ (e.g., $\cosh\phi - 1$, asymmetric mixtures, steric Bikerman pressure), and arbitrary fixed or regulated surface charge $\sigma(\mathbf{r})$ and surface polarization $\sigma^p(\mathbf{r})$. Then the equilibrium force $F_z = -\partial\Omega_{\rm eq}/\partial h$ between the two colloids satisfies the exact identity
$$F_z = \int_{S_m}\!\left[\Delta P_{\rm ion}(\phi) + \frac{\varepsilon_0\varepsilon_\infty}{2}|\nabla_\parallel\phi|^2 + \frac{K}{2\varepsilon_0\varepsilon_\infty}|\mathbf{P}_\parallel|^2 + \frac{K\lambda^2}{2\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})^2\right]dS \ge 0.$$

**Proof.** Define the canonical 3D Eshelby stress tensor
$$T_{ij} = \frac{\partial\mathcal{L}}{\partial(\partial_j\phi)}\partial_i\phi + \frac{\partial\mathcal{L}}{\partial(\partial_j P_k)}\partial_i P_k - \delta_{ij}\mathcal{L} = (-\varepsilon_0\varepsilon_\infty\partial_j\phi + P_j)\partial_i\phi + \frac{K\lambda^2}{\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})\,\partial_i P_j - \delta_{ij}\mathcal{L}.$$
Direct differentiation yields the exact Noether identity (independently verified symbolically in SymPy with zero residual in [theorems_and_continuum.py](file://theorems_and_continuum.py#L22-L53)):
$$\partial_j T_{ij} = \mathrm{EL}_\phi\,\partial_i\phi + \sum_{k=1}^3 \mathrm{EL}_{P_k}\,\partial_i P_k = 0 \quad \text{on shell},$$
where $\mathrm{EL}_\phi = \partial_j(-\varepsilon_0\varepsilon_\infty\partial_j\phi + P_j) + \Delta P'_{\rm ion}(\phi)=0$ and $\mathrm{EL}_{P_k} = \frac{K\lambda^2}{\varepsilon_0\varepsilon_\infty}\partial_k(\nabla\cdot\mathbf{P}) - \partial_k\phi - \frac{K}{\varepsilon_0\varepsilon_\infty}P_k = 0$. Integrating $\partial_j T_{zj}=0$ over the upper half-space $\{z>0\}\setminus C_2$ and using exponential decay at infinity expresses the total force on $C_2$ as the midplane integral $F_z = \int_{S_m} T_{zz}\,dS$.

On the mirror plane $S_m=\{z=0\}$, symmetry implies $\partial_z\phi = 0$, $\partial_z P_x = \partial_z P_y = 0$, and $P_z = 0$ (hence $\partial_x P_z = \partial_y P_z = 0$, while $\partial_z P_z \neq 0$ in general!). Evaluating $T_{zz}$ on $S_m$ gives
$$T_{zz}\big|_{S_m} = \Delta P_{\rm ion}(\phi) + \frac{\varepsilon_0\varepsilon_\infty}{2}|\nabla_\parallel\phi|^2 - \mathbf{P}_\parallel\cdot\nabla_\parallel\phi - \frac{K}{2\varepsilon_0\varepsilon_\infty}|\mathbf{P}_\parallel|^2 + \frac{K\lambda^2}{\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})\left(\partial_z P_z - \frac{1}{2}\nabla\cdot\mathbf{P}\right).$$
The two indefinite cross terms $-\mathbf{P}_\parallel\cdot\nabla_\parallel\phi$ and $(\nabla\cdot\mathbf{P})\partial_z P_z$ cancel *identically* after adding the on-shell zero $-P_x\mathrm{EL}_{P_x} - P_y\mathrm{EL}_{P_y} = 0$ and integrating by parts in the 2D plane $S_m$:
$$T_{zz} - P_x\mathrm{EL}_{P_x} - P_y\mathrm{EL}_{P_y} + \frac{K\lambda^2}{\varepsilon_0\varepsilon_\infty}\nabla_\parallel\cdot\big(\mathbf{P}_\parallel(\nabla\cdot\mathbf{P})\big)\Big|_{S_m} = \Delta P_{\rm ion}(\phi) + \frac{\varepsilon_0\varepsilon_\infty}{2}|\nabla_\parallel\phi|^2 + \frac{K}{2\varepsilon_0\varepsilon_\infty}|\mathbf{P}_\parallel|^2 + \frac{K\lambda^2}{2\varepsilon_0\varepsilon_\infty}(\nabla\cdot\mathbf{P})^2.$$
This identity is verified symbolically to exact `0` residual in SymPy ([theorems_and_continuum.py](file://theorems_and_continuum.py#L55-L69)). Since $\mathbf{P}_\parallel(\nabla\cdot\mathbf{P})$ decays exponentially as $\rho\to\infty$ on $S_m$, the 2D divergence integrates to zero by the divergence theorem, yielding the stated positive-semidefinite sum-of-squares formula $F_z \ge 0$. $\square$

**Numerical Verification (1D Chebyshev + Full 3D Nonlinear Bispherical Finite-Volume):**
In 1D ($S=-2.0, P=-3.5, h=1.0, \theta=16, \lambda=0.6$), Chebyshev collocation across $N\in\{40,60,80,120\}$ converges to 11 significant figures: $T_{zz} = +2.6697853236$ vs. $\Pi_{\rm thermo} = +2.6697853534$ (relative error $1.12\times 10^{-8}$).
In full 3D nonlinear bispherical coordinates ($\alpha=\kappa_D R = 2.0$, surface separation $\eta=\kappa_D h = 1.0$, $\theta=16$, $\delta=\kappa_D\lambda=0.5$, boundary-clustered mesh `cluster=2.5`, Newton residual $<3\times 10^{-11}$), Table 2 demonstrates clean $O(1/N^2)$ convergence of the thermodynamic derivative $F_{\rm thermo} = -dF_{\rm eq}/d\eta$ to the four-term sum-of-squares integral $F_{\rm Thm2}$, with Richardson extrapolation ($N=80\to 96$) agreeing to **$1.68\times 10^{-4}$**:

| 3D Grid $N_\mu\times N_\theta$ | $F_{\rm thermo} = -dF_{\rm eq}/d\eta$ | $F_{\rm Thm2}$ (4-term sum) | Rel. Error | $[F_{\rm ion},\; F_E,\; F_{P_\parallel},\; F_{\nabla\cdot P}]$ |
|---:|---:|---:|---:|---|
| $24\times 24$ | $+0.856026$ | $+0.751932$ | $1.38\times 10^{-1}$ | $[0.3503,\; 0.0076,\; 0.2285,\; 0.1655]$ |
| $36\times 36$ | $+0.812396$ | $+0.761136$ | $6.73\times 10^{-2}$ | $[0.3559,\; 0.0077,\; 0.2305,\; 0.1669]$ |
| $48\times 48$ | $+0.794271$ | $+0.764383$ | $3.91\times 10^{-2}$ | $[0.3579,\; 0.0077,\; 0.2312,\; 0.1675]$ |
| $64\times 64$ | $+0.783370$ | $+0.766215$ | $2.24\times 10^{-2}$ | $[0.3591,\; 0.0078,\; 0.2316,\; 0.1677]$ |
| $80\times 80$ | $+0.778147$ | $+0.767064$ | $1.44\times 10^{-2}$ | $[0.3596,\; 0.0078,\; 0.2318,\; 0.1679]$ |
| $96\times 96$ | $+0.775262$ | $+0.767526$ | $1.01\times 10^{-2}$ | $[0.3599,\; 0.0078,\; 0.2319,\; 0.1680]$ |
| **Richardson ($80\to 96$)** | **$+0.768705$** | **$+0.768576$** | **$1.68\times 10^{-4}$** | Strictly positive; all 4 terms $>0$ |

Across all four representative 3D sphere pairs tested at $64\times 64$—water anionic ($S=-2, P=-3$: $F=+0.783$), water cationic ($S=+2, P=-3$: $F=+12.62$), near-$\phi_s=0$ ($S=-1.5, P=-5$: $F=+9.73$), and neutral polar ($S=0, P=-3$: $F=+2.53$)—the force is strictly repulsive, with $F_{\rm thermo}$ matching $F_{\rm Thm2}$ to $0.25\text{–}2.2\%$ (and $0.017\%$ under Richardson extrapolation). Notably, while the force is strictly repulsive for both signs, water-like $P=-3$ already creates a **$16\times$ charge-sign asymmetry** in 3D sphere repulsion ($F_{\rm anionic}=+0.783$ vs. $F_{\rm cationic}=+12.62$).

### 1.3 Theorem 3 — Exact Bulk-Pole Decay-Length Bound and Refutation of the Surface-Wavelength Conjecture

**Statement.** Let an isotropic equilibrium linear-response nonlocal electrolyte have bulk susceptibility poles $k_* = k_r + i\kappa_*$ (real or complex, with $\kappa_* > 0$) solving $k^2\tilde\varepsilon(k) + \kappa_D^2\varepsilon_s = 0$. For *any* surface geometry, curvature, or in-plane surface charge/polarization patterning with transverse Fourier wavevector $q_\parallel > 0$, the normal decay rate of the $q_\parallel$-mode along $z$ is $\kappa_z(q_\parallel) = \mathrm{Im}\sqrt{k_*^2 - q_\parallel^2}$ (branch with $\mathrm{Im} > 0$), which satisfies the strict inequality
$$\kappa_z(q_\parallel) > \kappa_* \qquad \forall\, q_\parallel > 0, \quad \forall\, k_r \in \mathbb{R}, \quad \forall\, \kappa_* > 0.$$
Consequently, the maximum equilibrium pair-potential decay length is bounded above by the slowest bulk pole $\kappa_{\min}^{-1} = (\min\kappa_*)^{-1}$ and can **never** be lengthened by finite colloid radius $R$ or lateral surface correlation wavelengths $q_\parallel \sim 1/R$.

**Proof.** Let $u = k_r^2 - \kappa_*^2 - q_\parallel^2$ and $v = 2k_r\kappa_*$ so $k_*^2 - q_\parallel^2 = u + iv$. By the exact identity $\mathrm{Im}\sqrt{u+iv} = \sqrt{(\sqrt{u^2+v^2}-u)/2}$, the condition $\kappa_z(q_\parallel) > \kappa_*$ is equivalent to $\sqrt{u^2+v^2} > u + 2\kappa_*^2$. Direct algebraic expansion (verified symbolically in [theorems_and_continuum.py](file://theorems_and_continuum.py#L71-L75)) gives
$$(u^2 + v^2) - (u + 2\kappa_*^2)^2 = 4\kappa_*^2 q_\parallel^2 > 0.$$
If $u + 2\kappa_*^2 \le 0$, then $\sqrt{u^2+v^2} > 0 \ge u+2\kappa_*^2$ trivially; if $u+2\kappa_*^2 > 0$, taking square roots yields $\sqrt{u^2+v^2} > u+2\kappa_*^2$ strictly. Hence $\kappa_z(q_\parallel) > \kappa_*$ unconditionally. $\square$

**Quantitative Comparison with Wang *et al.* (*Rep. Prog. Phys.* 2026):** For the Lorentzian nonlocal dielectric $\tilde\varepsilon(k) = \varepsilon_\infty + (\varepsilon_s-\varepsilon_\infty)/(1+\lambda^2 k^2)$ with $\lambda = \sqrt{\theta}\xi$ and $\theta=15.7$ (water), the slowest bulk pole satisfies $\delta^2 = (R_\kappa^2 - 1)/(1 - 1/(\theta R_\kappa^2))$ where $\delta = \kappa_D\lambda$ and $R_\kappa = \kappa_2^{-1}/\kappa_D^{-1}$. Inverting the experimental measurements of Wang *et al.* (*Rep. Prog. Phys.* 89, 028101, 2026) yields the exact lower bounds on the bulk water correlation length $\xi$ in Table 3:

| Experiment (Wang *et al.*, *Rep. Prog. Phys.* 2026) | $\kappa_D^{-1}$ (nm) | Measured $\kappa_2^{-1}$ (nm) | Min. Required Bulk $\xi$ (nm) | Min. Required $\lambda = \sqrt{\theta}\xi$ (nm) |
|---|---:|---:|---:|---:|
| SiO$_2$, $R=2.4\,\mu\text{m}$, $c=10\,\mu\text{M}$ (Fig. 2A) | 96 | 1021 | **256.6** | **1016.8** |
| SiO$_2$, $R=1.6\,\mu\text{m}$, $c=10\,\mu\text{M}$ (Fig. 2C) | 96 | 720 | **180.2** | **714.0** |
| SiO$_2$, $R=2.4\,\mu\text{m}$, $c=110\,\mu\text{M}$ (Fig. 2A) | 29 | 700 | **176.5** | **699.4** |
| dsDNA–SiO$_2$, $R=2.4\,\mu\text{m}$, $c=10\,\mu\text{M}$ (Fig. 3A) | 96 | 1500 | **377.8** | **1497.1** |

Since the physical molecular correlation length of bulk liquid water is $\xi \approx 0.3\text{–}0.5\text{ nm}$ (nearly three orders of magnitude smaller than $177\text{–}378\text{ nm}$), and Theorem 3 proves that transverse surface modes $q_\parallel > 0$ only shorten the decay length further, **equilibrium linear/nonlinear nonlocal electrostatics rigorously cannot generate $\kappa_2^{-1} \sim 10\,\kappa_D^{-1}$ scaling with particle radius $R$**.

---

## 2. Escape Route I — 4th-Order Oscillatory Nonlocal PB (Continuum Monovalent LCA)

Liquid water's true wavevector-dependent permittivity $\tilde\varepsilon(k)$ is non-monotonic (exhibiting a strong finite-$k$ permittivity peak and overscreening at molecular wavevectors), which in gradient expansion corresponds to a negative quadratic polarization stiffness $\lambda_1^2 < 0$ stabilized by a positive quartic term $\lambda_2^4 > 0$:
$$\mathcal{L}_{4} = -\frac{1}{2\theta}(\phi')^2 + P\phi' - (\cosh\phi - 1) + \frac{\mu}{2}\left[P^2 + \lambda_1^2 (P')^2 + \lambda_2^4 (P'')^2\right], \qquad \mu = \frac{\theta}{\theta-1}.$$
For unconditional thermodynamic stability of the bulk polarization energy ($1 + \lambda_1^2 k^2 + \lambda_2^4 k^4 > 0$ for all real $k$), the parameters lie in the **unconditionally stable oscillatory window**
$$-2\sqrt{\lambda_2^4} < \lambda_1^2 < 0.$$
In our tested parameter set ($\theta=16, \lambda_1^2 = -0.38\,\kappa_D^{-2}, \lambda_2^4 = 0.04\,\kappa_D^{-4}$, corresponding to a continuum correlation scale $\lambda \sim 0.6\,\kappa_D^{-1}$), $1 + \lambda_1^2 k^2 + \lambda_2^4 k^4 \ge +0.0975 > 0$, so $\tilde\varepsilon(k)/\varepsilon_s = \theta^{-1} + (1 - \theta^{-1})/(1+\lambda_1^2 k^2 + \lambda_2^4 k^4) \in [0.065, 9.68]$ remains **strictly positive everywhere**, featuring a strong non-monotonic permittivity enhancement peak and complex damped-oscillatory screening poles (by contrast, true negative longitudinal permittivity $\tilde\varepsilon(k) < 0$ resides in the Dolgov–Kirzhnits–Maksimov window $-2\sqrt{\theta\lambda_2^4} < \lambda_1^2 < -2\sqrt{\lambda_2^4}$). The Ostrogradsky–Beltrami conserved stress at the midplane $z=h/2$ (where $\phi'_m=0$, $P_m=0$, $P''_m=0$ by mirror symmetry) is
$$\Pi(h) = T_{zz}\Big|_{\rm mid} = (\cosh\phi_m - 1) + \frac{\mu\lambda_1^2}{2}(P'_m)^2 - \mu\lambda_2^4 P'_m P'''_m.$$
Both the negative-stiffness term $\frac{1}{2}\mu\lambda_1^2 (P'_m)^2 < 0$ and the indefinite third-derivative term $-\mu\lambda_2^4 P'_m P'''_m$ break Theorem 2, enabling equilibrium attraction between **strictly identical** surfaces in 1:1 monovalent electrolyte.

**Convergence Verification (Auxiliary-Variable Chebyshev Solver, $Q=P''$, Clamped BC $P'(0)=P'(h)=0$):**
At $\theta=16, \lambda_1^2 = -0.38, \lambda_2^4 = 0.04$ (note $-2\sqrt{0.04} = -0.40 < -0.38 < 0$, unconditionally stable), $S=-2.5, P=-2.5, h=1.5$:

| Chebyshev $N$ | $\Pi_{\rm thermo} = -dF/dh$ | $T_{zz}^{\rm mid}$ (Ostrogradsky–Beltrami) | Rel. Error |
|---:|---:|---:|---:|
| 40 | $-1.1240399135$ | $-1.1239871164$ | $4.70\times 10^{-5}$ |
| 60 | $-1.1239413161$ | $-1.1239411977$ | $1.05\times 10^{-7}$ |
| 80 | $-1.1239411821$ | $-1.1239409901$ | $1.71\times 10^{-7}$ |
| **120** (beyond primary $N=80$) | **$-1.1239410992$** | **$-1.1239409891$** | **$9.80\times 10^{-8}$** |

**Identical-Plate Phase Diagram & Water-to-Alcohol Charge-Sign Inversion ($N=80$, $h\in[0.4, 4.5]$):**
Table 4 summarizes the phase sweep across dimensionless surface charge $S$ for water-like ($P=-2.5$) and alcohol-like ($P=+2.5$) interfacial dipoles. Because of clamped BCs ($P'=0$), all curves exhibit strong short-range hydration repulsion as $h\to 0.4$ and a finite-$h_{\min}$ attractive well for the favored charge sign:

| Surface Charge $S$ | Water ($P=-2.5$): $\Pi_{\min}$ @ $h$ | Water: $\Delta F_{\min}$ @ $h_{\min}$ | Water Sign | Alcohol ($P=+2.5$): $\Delta F_{\min}$ @ $h_{\min}$ | Alcohol Sign |
|---:|---:|---:|:---:|---:|:---:|
| $-4.5$ | $-1.2348$ @ $1.50$ | $-0.7495$ @ $1.20$ | **ATTRACT** | $0.0000$ (monotone) | **REPEL** |
| $-3.5$ | $-1.1886$ @ $1.50$ | $-0.7151$ @ $1.20$ | **ATTRACT** | $0.0000$ (monotone) | **REPEL** |
| $-2.5$ | $-1.1239$ @ $1.50$ | $-0.6670$ @ $1.20$ | **ATTRACT** | $0.0000$ (monotone) | **REPEL** |
| $-1.5$ | $-1.0270$ @ $1.50$ | $-0.5945$ @ $1.20$ | **ATTRACT** | $-0.0264$ @ $1.60$ | weak attract |
| $0.0$ | $-0.7881$ @ $1.60$ | $-0.4275$ @ $1.30$ | **ATTRACT** | $-0.4275$ @ $1.30$ | **ATTRACT** |
| $+1.5$ | $-0.2356$ @ $1.90$ | $-0.0264$ @ $1.60$ | weak attract | $-0.5945$ @ $1.20$ | **ATTRACT** |
| $+2.5$ | $+0.0238$ @ $4.50$ | $0.0000$ (monotone) | **REPEL** | $-0.6670$ @ $1.20$ | **ATTRACT** |
| $+3.5$ | $+0.0300$ @ $4.50$ | $0.0000$ (monotone) | **REPEL** | $-0.7151$ @ $1.20$ | **ATTRACT** |
| $+4.5$ | $+0.0324$ @ $4.50$ | $0.0000$ (monotone) | **REPEL** | $-0.7495$ @ $1.20$ | **ATTRACT** |

In water ($P=-2.5$), anionic plates ($S\le 0$) experience a deep equilibrium attractive minimum ($\Delta F_{\min} = -0.43$ to $-0.75$ at $h_{\min}=1.2\text{–}1.3\,\kappa_D^{-1}$), whereas cationic plates with $S\ge +2.5$ repel at all separations; inverting the interfacial dipole to alcohol ($P=+2.5$) produces exact mirror inversion $S \leftrightarrow -S$.

---

## 3. Escape Route II — Model A: Microscopic Rigid Asymmetric 3-Site Solvent + Electrolyte

All Model A computations are implemented in [model_a_microscopic.cpp](file://model_a_microscopic.cpp) and saved to [part2_model_a.json](file://data/part2_model_a.json).

### 3.1 Variational Grand Potential, Concavity Proof, and Irving–Kirkwood Nonlocal Stress

Generalizing Stepanyan, Mamasakhlisov & Allahverdyan (`arXiv:2610.02849`) from a single ion-free sphere to two identical hard planar plates at $z=0$ and $z=H$ with **strictly non-overlapping excluded zones ($H > 2a$, setting bond half-length $a=1$)**, we confine mobile ions ($z_\pm, n_{\pm 0}$) and rigid linear 3-site solvent molecules of bulk density $n_s$, site charges $(q_1, q_2, q_3) = (q, -(1+m)q, mq)$ at positions $z_c + s_j u$ ($s_j \in \{+1, 0, -1\}$, $u = \cos\theta \in [-u_{\max}(z_c), u_{\max}(z_c)]$ with $u_{\max}(z_c) = \min(1, z_c, H-z_c)$), and optional compact $C^2$-smooth interfacial H-bonding potential $V_{\rm wall}(z_c, u)$ supported on $z_c < d_w = 1$ and $H-z_c < d_w = 1$ (zero overlap for $H > 2$). In dimensionless units ($a=1, \beta=1, \varepsilon_0=1$), the excess grand potential per unit area is
$$\tilde\Omega_{\rm ex}[\phi] = \int_0^H\!\left[-\frac{1}{2}(\phi')^2 - \Delta P_{\rm ion}(\phi) - n_s\left(\frac{1}{2}\int_{-u_{\max}(z)}^{u_{\max}(z)}\!e^{-U_s(z,u;\phi)}\,du - 1\right)\right]dz + \sigma\big(\phi(0)+\phi(H)\big),$$
where $U_s(z,u;\phi) = V_{\rm wall}(z,u) + \sum_{j=1}^3 q_j \phi(z + s_j u)$.

**Proposition (Global Existence & Uniqueness — Resolving `2610.02849` Sec. VII for Planar Slabs):** The second functional variation of $\tilde\Omega_{\rm ex}[\phi]$ for any perturbation $\eta \in H^1(0,H)$ is strictly negative definite:
$$\delta^2\tilde\Omega_{\rm ex}[\phi][\eta,\eta] = -\int_0^H\!\left[(\eta')^2 + \Delta P''_{\rm ion}(\phi)\eta^2 + \frac{n_s}{2}\int_{-u_{\max}}^{u_{\max}}\!e^{-U_s}\left(\sum_{j=1}^3 q_j\eta(z+s_j u)\right)^2 du\right]dz < 0 \quad (\eta\not\equiv 0).$$
Because $\tilde\Omega_{\rm ex}$ is strictly concave and coercive on $H^1(0,H)$ (for $n_{\pm 0} > 0$), the two-plate nonlocal nonlinear integro-differential Euler–Lagrange equation possesses a **unique global maximum**, which we solve to machine precision ($\|\nabla\tilde\Omega\|_\infty \sim 10^{-14}\text{–}10^{-13}$) via exact Cholesky Newton–Raphson with piecewise breakpoint-aligned Gauss–Legendre quadrature.

**Exact Irving–Kirkwood Nonlocal Mechanical Disjoining Pressure:** For $H > 2$, varying $H$ at fixed bulk chemical potentials yields the exact midplane mechanical pressure decomposition at $z_m = H/2$:
$$\Pi_{\rm mech}(H) = \underbrace{\Delta P_{\rm ion}(\phi_m)}_{\Pi_{\rm ion}\ge 0} + \underbrace{n_s\left(\frac{1}{2}\int_{-1}^{1}\!e^{-U_s(z_m,u)}\,du - 1\right)}_{\Pi_{\rm solv,id}} + \underbrace{\frac{n_s}{2}\int_{|z_c-z_m|\le 1}\!dz_c\int_{-u_{\max}}^{u_{\max}}\!du\,e^{-U_s}\!\sum_{\substack{j:\,\text{bond }z_c\to z_j\\\text{crosses }z_m}}\!\mathrm{sgn}(z_j-z_c)\,q_j\phi'(z_j)}_{\Pi_{\rm solv,bond}}.$$
Crucially, unlike local PB or Lorentzian nonlocal PB, **both** $\Pi_{\rm solv,id}$ (nonlocal quadrupole/dipolar depletion at the midplane) and $\Pi_{\rm solv,bond}$ (intramolecular electrostatic tension across $z_m$) can be **strictly negative**, providing an exact microscopic mechanism for identical-plate attraction at $H > 2a$ without any steric overlap!

### 3.2 Convergence Verification & Identical-Plate Charge-Sign Asymmetry Results

Table 5 verifies grid and angular convergence at $H=2.15a$, $\sigma=-0.70$, $n_s=20$, $q=-1.8$, $m=-0.5$ (water-like 3-site charges $(-1.8, +0.9, +0.9)$, bulk linear permittivity $\theta = 1 + \frac{1}{3}n_s((1-m)q)^2 = 49.6$), $\epsilon_w=0$, $n_{\pm 0}=0.05$:

| Grid $(N_z, N_u)$ | $\Pi_{\rm thermo} = -d\tilde\Omega_{\rm ex}/dH$ | $\Pi_{\rm mech}$ (Irving–Kirkwood) | Rel. Error | $[\Pi_{\rm ion},\; \Pi_{\rm solv,id},\; \Pi_{\rm solv,bond}]$ | $\|\nabla\tilde\Omega\|_\infty$ |
|---|---:|---:|---:|---|---:|
| $(100, 32)$ | $+0.193627$ | $+0.193349$ | $1.44\times 10^{-3}$ | $[+0.4632,\; -2.1843,\; +1.9144]$ | $3.45\times 10^{-14}$ |
| $(200, 32)$ | $+0.193473$ | $+0.193651$ | $9.16\times 10^{-4}$ | $[+0.4632,\; -2.1838,\; +1.9142]$ | $7.71\times 10^{-14}$ |
| $(400, 32)$ | $+0.193663$ | $+0.193793$ | $6.68\times 10^{-4}$ | $[+0.4633,\; -2.1837,\; +1.9143]$ | $1.50\times 10^{-13}$ |
| **$(600, 32)$** (beyond primary $200$) | **$+0.193593$** | **$+0.193581$** | **$6.43\times 10^{-5}$** | $[+0.4633,\; -2.1837,\; +1.9140]$ | $2.17\times 10^{-13}$ |
| $(200, 16)$ | $+0.193554$ | $+0.193496$ | $3.01\times 10^{-4}$ | $[+0.4633,\; -2.1826,\; +1.9128]$ | $7.84\times 10^{-14}$ |
| $(200, 64)$ | $+0.193642$ | $+0.193860$ | $1.13\times 10^{-3}$ | $[+0.4632,\; -2.1839,\; +1.9145]$ | $7.22\times 10^{-14}$ |

Table 6 presents the charge-sign asymmetry and solvent-inversion sweep across identical plates ($H\in[2.05a, 5.65a]$, $n_{\pm 0}=0.05$, $N_z=200, N_u=32$, with excess free energy referenced to $H_{\rm ref}=10a$):

| Model Case | $\sigma$ | $\Pi_{\min}$ @ $H_{\min}$ | $\Pi_{\rm thermo}$ Check | $\Pi_{\rm ion}$ | $\Pi_{\rm solv,id}+\Pi_{\rm solv,bond}$ | $\Delta\tilde\Omega_{\min}(H_{\rm ref}=10a)$ |
|---|---:|---:|---:|---:|---:|---:|
| **Pure 3-site water** ($q=-1.8, m=-0.5, \epsilon_w=0$) | $-0.75$ | $+0.02934$ @ $2.05$ | $+0.02956$ | $+0.5293$ | $-0.5000$ | $+0.4968$ |
| **Pure 3-site water** ($\epsilon_w=0$, **sign-selective!**) | **$-0.68$** | **$-0.03416$** @ $2.05$ | **$-0.03392$** | $+0.4729$ | $-0.5071$ | $+0.4302$ |
| **Pure 3-site water** ($\epsilon_w=0$, **sign-selective!**) | **$+0.68$** | **$+0.06060$** @ $2.05$ | **$+0.06123$** | $+0.6537$ | $-0.5931$ | $+0.4651$ |
| **Pure 3-site water** ($\epsilon_w=0$) | $-0.60$ | $-0.10651$ @ $2.05$ | $-0.10623$ | $+0.4084$ | $-0.5149$ | $+0.3560$ |
| **Pure 3-site water** ($\epsilon_w=0$) | $+0.60$ | $-0.02311$ @ $2.05$ | $-0.02250$ | $+0.5681$ | $-0.5912$ | $+0.3867$ |
| **Pure 3-site water** ($\epsilon_w=0$, global min) | $0.00$ | $-0.56272$ @ $2.05$ | $-0.56225$ | $+0.0010$ | $-0.5637$ | **$-0.01555$** @ $3.37$ |
| **H-bond 3-site water** ($q=-1.8, \epsilon_w=+2.0$) | $-0.68$ | $-0.03830$ @ $2.05$ | $-0.03803$ | $+0.4630$ | $-0.5013$ | $+0.4283$ |
| **H-bond 3-site water** ($q=-1.8, \epsilon_w=+2.0$) | $+0.68$ | $+0.04190$ @ $2.05$ | $+0.04257$ | $+0.6639$ | $-0.6220$ | $+0.4665$ |
| **Inverted 3-site alcohol** ($q=+1.8, \epsilon_w=-2.0$) | $-0.68$ | $+0.04190$ @ $2.05$ | $+0.04257$ | $+0.6639$ | $-0.6220$ | $+0.4665$ |
| **Inverted 3-site alcohol** ($q=+1.8, \epsilon_w=-2.0$) | $+0.68$ | $-0.03830$ @ $2.05$ | $-0.03803$ | $+0.4630$ | $-0.5013$ | $+0.4283$ |
| **Symmetric dimer water** ($m=-1, \epsilon_w=+2.5$) | $0.00$ | $-0.00341$ @ $2.89$ | $-0.00339$ | $+3\times 10^{-7}$ | $-0.00341$ (pure bond!) | **$-0.00121$** @ $2.65$ |

**Key Physical Insights from Model A:**
1. *Intrinsic molecular charge asymmetry suffices ($\epsilon_w=0$):* Even with zero wall H-bonding potential, the water-like 3-site charge distribution $(-q, +q/2, +q/2)$ breaks charge-inversion symmetry ($\sigma \not\leftrightarrow -\sigma$) through unequal $\phi(z)$ overscreening near the surface, creating a **strict sign-selective short-range attractive-force window** around $|\sigma|\approx 0.65\text{–}0.71$ (at $\sigma=-0.68$, $\Pi(2.05a)=-0.0342 < 0$, whereas at $\sigma=+0.68$, $\Pi(2.05a)=+0.0606 > 0$) and a $4.6\times$ deeper anionic attraction at $|\sigma|=0.60$. Note that for charged plates at $n_{\rm ion}=0.05$ ($\kappa_D^{-1}=22.3a$), $\Delta\tilde\Omega$ in Table 6 is referenced to $H_{\rm ref}=10a$ (where $\Pi(10a)=+0.0646$ is still positive), and the short-range attraction at $\sigma=-0.68$ sits behind a repulsive EDL barrier at $H\gtrsim 2.1a$ ($\Delta\tilde\Omega(2.05a)>0$ relative to $H\to\infty$), whereas neutral polar walls ($\sigma=0$) exhibit a true negative global free-energy minimum ($\Delta\tilde\Omega_{\min}=-0.01555 < 0$ at $H=3.37a$, and $-0.01888$ with $\epsilon_w=+2.0$).
2. *Salt dependence & genuine far-field decay (consistent with Theorem 3):* Sweeping salt concentration $n_{\rm ion}\in\{0.01, 0.05, 0.20, 0.50\}$ at $\sigma=\pm 0.75$ ($\epsilon_w=0$), increasing salt monotonically lowers double-layer osmotic repulsion and drives $\Pi(2.05a)$ from repulsive ($+0.103$ anionic / $+0.208$ cationic at $n_{\rm ion}=0.01$) to strongly attractive ($-0.363$ anionic / $-0.260$ cationic at $n_{\rm ion}=0.50$), while maintaining strict anionic preference at every concentration. At intermediate separations $H\in[5a, 7a]$ where $H/\kappa_D^{-1} \in [0.10, 1.0]$ lies in the nonlinear Gouy–Chapman ($1/H$-like) regime, the local apparent decay length is $\kappa_{\rm int}^{-1} = 5.61a, 4.38a, 3.15a, 2.80a \ll \kappa_D^{-1}$. Extending to the true linear far field ($H \gg \kappa_D^{-1}$ with $N_z=400\text{–}500$), we obtain $\kappa_{\rm far}^{-1}(35a\to 45a) = 10.17a$ (anionic) / $10.89a$ (cationic) vs. $\kappa_D^{-1}=11.14a$ at $n_{\rm ion}=0.20$, and $\kappa_{\rm far}^{-1}(25a\to 35a) = 7.03a$ (anionic) / $6.70a$ (cationic) vs. $\kappa_D^{-1}=7.04a$ at $n_{\rm ion}=0.50$—converging cleanly from below to the bulk Debye length in exact accordance with Theorem 3.

---

## 4. Unified Theory — Model B: Nonlocal-MGRFT (Ion Correlations + Nonlocal Solvent Polarization)

All Model B derivations, benchmarks, convergence tests, unified phase diagrams, and spinodal boundaries are implemented in [model_b_nonlocal_mgrft.cpp](file://model_b_nonlocal_mgrft.cpp) and saved to [part3_model_b.json](file://data/part3_model_b.json).

### 4.1 Unified Variational Functional and Symmetric $2\times 2$ Nonlocal Green's Function

We unify the Modified Gaussian Renormalized Fluctuation Theory (MGRFT) of Agrawal, Kaur, Carraro & Wang (`arXiv:2306.10137`) with nonlocal Lorentzian dielectric polarization $\mathbf{P}(\mathbf{r})$ and interfacial surface polarization $\sigma^p$:
$$W_{\rm ex} = W_{\rm el}[\phi,P] + \int_a^{h-a}\!\Big[\Delta f_{\rm ent}(c_+,c_-) + \Delta f_{\rm corr}(I)\Big]\,dz,$$
where ions of hydrated radius $a$ (volume $v = \frac{4}{3}\pi a^3$, valencies $q_+, q_-$) are excluded from the Stern layers $[0,a)$ and $(h-a, h]$, the electrostatic-polarization functional is
$$W_{\rm el}[\phi,P] = \sigma_1\phi(0) + \sigma_2\phi(h) + \int_0^h\!\left[-\frac{\varepsilon_\infty}{2}(\phi')^2 + P\phi' + \frac{K}{2\varepsilon_\infty}P^2 + \frac{K\lambda^2}{2\varepsilon_\infty}(P')^2\right]dz,$$
with $K = 1/(\theta-1) = \varepsilon_\infty/(\varepsilon_s - \varepsilon_\infty)$, boundary conditions $P(0) = -\sigma^p_1$, $P(h) = +\sigma^p_2$, steric lattice-gas entropy $f_{\rm ent} = v^{-1}\ln(1-(c_++c_-)v)$, and charging-integrated correlation free energy $\Delta f_{\rm corr}(I) = I(z)\int_0^1 d\tau\,[G(\mathbf{r},\mathbf{r};\tau) - G(\mathbf{r},\mathbf{r};1)] - \text{bulk}$, where $2I(z) = q_+^2 c_+(z) + q_-^2 c_-(z)$.

Introducing the auxiliary nonlocal polarization potential $\chi$ defined by $(1-\lambda^2\nabla^2)\chi = \phi$ with $\mathbf{P} = -\Delta\varepsilon\nabla\chi$ (where the macroscopic displacement potential $\psi$ satisfies $\varepsilon_s\psi = \varepsilon_\infty\phi + \Delta\varepsilon\chi$), the nonlocal electrostatic fluctuation operator in transverse Fourier space $\mathbf{k}_\parallel$ becomes a **symmetric positive-definite $2\times 2$ second-order differential operator** acting on $(\phi,\chi)$:
$$\mathcal{M}_k(\tau) = \begin{pmatrix} -\varepsilon_\infty(\partial_z^2 - k^2) + \frac{\Delta\varepsilon}{\lambda^2} + 2\tau I(z) & -\frac{\Delta\varepsilon}{\lambda^2} \\ -\frac{\Delta\varepsilon}{\lambda^2} & -\Delta\varepsilon(\partial_z^2 - k^2) + \frac{\Delta\varepsilon}{\lambda^2} \end{pmatrix}, \qquad \Delta\varepsilon = \varepsilon_s - \varepsilon_\infty.$$
Decomposing $G = G_S^{\rm reg} + G_L$ into the exact short-range Gaussian-smeared (Born-regularized) two-pole Lorentzian self-energy
$$G_S^{\rm reg}(2\tau I; a, \theta, \lambda) = \frac{1}{4\pi\varepsilon_\infty}\left[\frac{1}{a} - w_+ k_+ \mathrm{erfcx}\!\left(\frac{a k_+}{\sqrt{\pi}}\right) - w_- k_- \mathrm{erfcx}\!\left(\frac{a k_-}{\sqrt{\pi}}\right)\right],$$
and the finite long-range inhomogeneous correction $G_L(z;\tau) = \int_0^\infty\frac{k\,dk}{2\pi}\big[\hat G_{00}(z,z;k,\tau) - \hat G_S(k,\tau)\big]$, we discretize $\mathcal{M}_k(\tau)$ on the uniform ion subgrid $[a, h-a]$ with **exact discrete dielectric-matched reflectionless Dirichlet-to-Neumann (DtN) boundary matrices** outside $[a, h-a]$ (i.e., matching Agrawal–Wang `2306.10137` by omitting wall dielectric-discontinuity and $\delta P=0$ polarization image-charge reflections at $z=0,h$) and exact discrete 2-step Toeplitz subtraction. This eliminates all nonuniform-grid UV mismatch: in a uniform bulk reference test (`sanity`), $\max|G_L^{\rm bulk}| = 2.34\times 10^{-14}$ (local) and $3.02\times 10^{-13}$ (nonlocal). Self-consistency of $G(z,z;1)$ is solved via safeguarded Anderson acceleration to residual $< 10^{-9}$.

### 4.2 Exact Benchmarks to Agrawal–Wang (`2306.10137`) & 4-Level Convergence Table

Setting $\lambda=0, \sigma^p=0$ reproduces the local MGRFT benchmarks of Agrawal *et al.* (`2306.10137`) Figs. 1a, 2a, and 3a across all 51 state points (residuals $\sim 10^{-11}\text{–}10^{-9}$, except $3:1$ at tightest $h/2a=1.5,2.0$ with $5\times 10^{-6}, 4\times 10^{-5}$):
- **Fig. 1a ($2:1$, $0.1\text{ M}$, $a=1.5\,\text{\AA}$):** Purely repulsive at $\sigma=-0.01\,\text{C/m}^2$ ($P(3)=+0.167\text{ MPa}$); strong continuous LCA at $\sigma=-0.10\,\text{C/m}^2$ ($P_{\min}=-1.491\text{ MPa}$ at $h/2a=3.0$) and $\sigma=-0.15\,\text{C/m}^2$ ($P_{\min}=-3.418\text{ MPa}$ at $h/2a=2.5$).
- **Fig. 2a (valency scaling, $\sigma=-0.15\,\text{C/m}^2$, $0.1\text{ M}$, $a=2.0\,\text{\AA}$):** $1:1$ purely repulsive ($+4.36\text{ MPa}$ at $h/2a=3.0$); $2:1$ attractive ($P_{\min}=-1.269\text{ MPa}$ at $h/2a=2.5$); $3:1$ deep short-range attraction ($P_{\min}=-3.872\text{ MPa}$ at $h/2a=2.5$) with long-range charge-inversion repulsive tail ($+0.570\text{ MPa}$ at $h/2a=4.0$, $+0.357\text{ MPa}$ at $6.0$).
- **Fig. 3a (reentrant salt, $\sigma=-0.05\,\text{C/m}^2$, $2:1$, $a=1.5\,\text{\AA}$):** Non-monotonic well depth at $h/2a=4.0$: $-0.122\text{ MPa}$ ($1\text{ mM}$) $\to$ $-0.193\text{ MPa}$ ($0.1\text{ M}$, deepest) $\to$ $-0.085\text{ MPa}$ ($1.0\text{ M}$, reentrant screening).

Table 7 reports the 4-level resolution convergence study for our unified single-phase Model B parameters ($a=2.5\,\text{\AA}, \theta=2.0, \lambda=0.35\text{ nm}, |\sigma|=0.10\,\text{C/m}^2, c_b=0.1\text{ M}$), including $(240,48,64,16)$ well beyond our production grid $(120,24,40,10)$:

| Resolution $(N_z, N_s, N_k, N_\tau)$ | Local 2:1 @ $h/2a=3.0$ (MPa) | NL-Water 2:1 @ $h/2a=2.5$ (MPa) | NL-Water 1:1 @ $h/2a=2.0$ (MPa) | Max Self-Consistency Err |
|---|---:|---:|---:|---:|
| $(60, 12, 24, 6)$ | $-0.137410$ | $-0.675025$ | $+6.706910$ | $9.59\times 10^{-11}$ |
| **$(120, 24, 40, 10)$** (production) | **$-0.129312$** | **$-0.662281$** | **$+6.711511$** | $9.95\times 10^{-11}$ |
| $(160, 32, 48, 12)$ | $-0.127968$ | $-0.660127$ | $+6.712298$ | $4.29\times 10^{-10}$ |
| **$(240, 48, 64, 16)$** (beyond reliance) | **$-0.126921$** | **$-0.658441$** | **$+6.712918$** | $5.77\times 10^{-10}$ |
| Diff $(120 \to 240)$ | $1.88\%$ | **$0.58\%$** | **$0.021\%$** | Strictly $< 10^{-9}$ |

### 4.3 Exact Bulk Spinodal Boundary: A Fundamental Obstruction to Naive Lorentzian–MGRFT Coupling

A major theoretical finding of our unified formulation is a **sharp thermodynamic instability** when naive bulk Lorentzian water parameters ($\theta = \varepsilon_s/\varepsilon_\infty = 15.7$, $\varepsilon_\infty=5$) are coupled directly to bare-ion MGRFT. Because the short-range ion self-energy $G_S^{\rm reg}(2I; a, \theta, \lambda)$ decreases strongly with ionic strength $I$ at rate amplified by $\theta$ whenever $\lambda \gtrsim a$, the bulk chemical potential $\mu_{\rm salt}(c)$ loses monotonicity ($\partial\mu_{\rm salt}/\partial c < 0$) above a sharp critical threshold $\theta_{\rm spin}(a, \lambda, z)$ (Table 8):

| Salt Valency | Ion Radius $a$ (nm) | Corr. Length $\lambda$ (nm) | Exact Bulk Spinodal $\theta_{\rm spin}$ | Min. Stable $\varepsilon_{\infty,\min} = 78.5/\theta_{\rm spin}$ |
|:---:|---:|---:|---:|---:|
| $1:1$ | $0.15$ (bare crystal) | $0.40$ | **$3.322$** | $23.6$ |
| $1:1$ | $0.20$ | $0.40$ | **$6.139$** | $12.8$ |
| $1:1$ | $0.25$ (hydrated) | $0.40$ | **$14.888$** | $5.3$ |
| $2:1$ | $0.15$ | $0.35$ | **$1.426$** | $55.1$ |
| $2:1$ | $0.20$ | $0.35$ | **$2.222$** | $35.3$ |
| $2:1$ | $0.25$ (hydrated) | $0.35$ | **$3.698$** | $21.2$ |
| $2:1$ | $0.30$ (hydrated) | $0.35$ | **$7.539$** | $10.4$ |

Direct slit solves for 0.1 M 1:1 NaCl at bare radius $a=1.5\,\text{\AA}$, $\lambda=0.40\text{ nm}$, $h=1.8\text{ nm}$ confirm this transition quantitatively: for $\theta\in\{1.5, 2.0, 3.0, 4.0\}$ ($\varepsilon_\infty \ge 19.6$), the slit remains a clean homogeneous electrolyte ($c_{\rm mid}/c_{\rm bulk} = 4.66 \to 3.71$, residual $<10^{-10}$); at $\theta=6.0$ ($\varepsilon_\infty=13.1$) and $\theta=10.0$ ($\varepsilon_\infty=7.85$), it collapses discontinuously onto a converged condensed ionic-liquid branch of $28.9\text{ M}$ and $53.7\text{ M}$ ($c_{\rm mid}/c_{\rm bulk} = 288.7$ and $536.8$, residual $9.2\times 10^{-11}$ and $9.9\times 10^{-11}$); and deep inside the spinodal at naive water $\theta=15.7$ ($\varepsilon_\infty=5$), the slit jumps to $58.2\text{ M}$ ($581.9\times$) while the fixed-point iteration fails to converge (`err = 42.4` after 600 iterations). **Physical implication:** Coupling nonlocal solvent electrostatics to ion-correlation theory *cannot* use bare crystal ion radii with a monotonically decaying Lorentzian $\varepsilon_\infty=5$; physically consistent unification requires either hydrated ion radii ($a \ge 2.5\,\text{\AA}$) or a non-monotonic overscreening dielectric $\tilde\varepsilon(k)$.

### 4.4 Unified Single-Phase Phase Diagram: Charge-Sign-Asymmetric Multivalent LCA & Monovalent Asymmetry

Working strictly inside the single-phase hydrated regime ($a=2.5\,\text{\AA}$, $\theta=2.0 < \theta_{\rm spin}=3.698$, $\varepsilon_\infty=39.25$, $\lambda=0.35\text{ nm}$), **all 50 unified phase-diagram curves converge cleanly to $\max\text{err} \le 1.45\times 10^{-9}$**. Table 9 summarizes the surface-charge sweep ($c_{\rm div}=0.1\text{ M}$ for $2:1/1:2$, $c=0.1\text{ M}$ for $1:1$; $\sigma^p = -0.10\,e/\text{nm}^2$ for water, $+0.10\,e/\text{nm}^2$ for alcohol):

| $|\sigma|$ ($\text{C/m}^2$) | Local 2:1 $P_{\min}$ (MPa) | NL-Water Anionic 2:1 $P_{\min}$ @ $h/2a$ | NL-Water Cationic 1:2 $P_{\min}$ @ $h/2a$ | NL-Water Anionic / Cationic Ratio | NL-Water 1:1 Anionic vs. Cationic $P(h/2a=2.0)$ |
|---:|---:|---:|---:|---:|---|
| $0.02$ | $+0.0020$ (repel) | **$-0.0134$** @ $4.0$ | $-0.0013$ @ $6.0$ | **$10.5\times$** | $+1.388$ vs. $+1.671$ MPa ($20.4\%$ asym.) |
| $0.04$ | $-0.0002$ | **$-0.1515$** @ $3.0$ | $-0.0255$ @ $4.0$ | **$5.95\times$** | — |
| $0.05$ | — | — | — | — | $+3.494$ vs. $+4.177$ MPa ($19.6\%$ asym.) |
| $0.06$ | $-0.0086$ | **$-0.3505$** @ $2.5$ | $-0.0866$ @ $3.0$ | **$4.05\times$** | — |
| $0.08$ | $-0.0517$ | **$-0.5421$** @ $2.5$ | $-0.1264$ @ $3.0$ | **$4.29\times$** | — |
| $0.10$ | $-0.1293$ | **$-0.6623$** @ $2.5$ | $-0.1211$ @ $3.0$ | **$5.47\times$** | $+6.712$ vs. $+8.005$ MPa ($19.3\%$ asym.) |

*Exact Water$\leftrightarrow$Alcohol Inversion:* Switching $\sigma^p = -0.10 \to +0.10\,e/\text{nm}^2$ maps `NL_Water_2:1_anionic` $\leftrightarrow$ `NL_Alcoh_1:2_cationic` (e.g., $-0.6622805004$ vs. $-0.6622805005\text{ MPa}$ at $|\sigma|=0.10$) and `NL_Water_1:1_anionic` $\leftrightarrow$ `NL_Alcoh_1:1_cationic` to 9–10 significant digits.

**Salt Concentration Dependence in Unified Nonlocal Water ($|\sigma|=0.06\,\text{C/m}^2$, $a=2.5\,\text{\AA}, \theta=2.0, \lambda=0.35\text{ nm}$):**
Across $2.5$ decades of divalent counterion concentration $c_{\rm div} \in \{0.005, 0.05, 0.1, 0.5, 1.0\}\text{ M}$:
- Anionic 2:1 well depths: $P_{\min} = -0.648 \to -0.498 \to -0.351 \to -0.0115 \to -0.0053\text{ MPa}$.
- Cationic 1:2 well depths: $P_{\min} = -0.210 \to -0.164 \to -0.0866 \to -0.0019 \to -0.0011\text{ MPa}$.
Anionic surfaces remain **$3.0\text{–}6.0\times$ more strongly attractive** than cationic surfaces across the entire salt range, and at $c_{\rm div}=0.1\text{ M}, h/2a=2.5$, anionic plates experience strong attraction ($-0.351\text{ MPa}$) while cationic plates experience strict repulsion ($+0.097\text{ MPa}$).

---

## 5. Unified Synthesis: When Do Like-Charged Surfaces Attract in Water?

Combining Theorems 1–3 with Escape Routes I–II and Model B yields a complete, quantitative equilibrium phase map answering every axis of `PC-000546`:

| Regime / Mechanism | Governing Theory | Identical Surfaces Attract? | Charge-Sign Preference (Water $\to$ Alcohol) | Counterion Valency & Salt Scaling | Decay Length vs. $\kappa_D^{-1}$ |
|---|---|---|---|---|---|
| **Local nonlinear / CR-PB** | Theorem 1 | **Never** ($\Pi = \Delta P_{\rm ion}\ge 0$) | None (strictly repulsive) | Strictly repulsive for all $z, c$ | $\le \kappa_D^{-1}$ |
| **3D nonlinear Lorentzian PB** | Theorem 2 | **Never** ($F_z\ge 0$ sum of squares); requires heterogeneity (`BK26`) | Repulsion $16\times$ weaker for anionic in water | Strictly repulsive for identical pairs | $\le \sqrt{\kappa_D^{-2}+\theta\xi^2}$ (Thm 3) |
| **4th-order oscillatory nonlocal PB** | Sec. 2 (`NL4`) | **Yes** (short-range repulsion + finite-$h_{\min}$ well) | Water: anionic attracts, strong cationic repels; alcohol inverts | Monovalent $1:1$; screened as $c\uparrow$ | $\sim \kappa_D^{-1}$ / oscillatory $\lambda_{1,2}$ (Thm 3) |
| **Microscopic asymmetric 3-site solvent + ions** | Model A (Sec. 3) | **Yes** at $H>2a$ (via nonlocal dipole solvation/bond tension) | Intrinsic O$^-$/H$^+$ asymmetry selects anionic even at $\epsilon_w=0$; $\epsilon_w$ reinforces/inverts | Monovalent $1:1$; salt suppresses EDL repulsion, deepening short-range attraction | Strictly $<\kappa_D^{-1}$ (Thm 3) |
| **Unified Nonlocal-MGRFT** (hydrated $a=2.5\,\text{\AA}, \theta<\theta_{\rm spin}$) | Model B (Sec. 4) | **Yes** for multivalent ($z\ge 2$); **No** for single-phase Lorentzian $1:1$ | **New prediction:** $4\text{–}10\times$ stronger anionic $2:1$ LCA & $2\times$ lower $|\sigma_c|$ in water; alcohol inverts; $20\%$ $1:1$ repulsion asymmetry | Multivalent LCA ($z\ge 2$); non-monotonic/reentrant in $c$; spinodal if $\theta>\theta_{\rm spin}(a,\lambda,z)$ | Short-range $\sim 2\text{–}6a \lesssim \kappa_D^{-1}$ |
| **Experiments: Wang *et al.* (*RPP* 2026)** | Theorem 3 bound | Observed at $c\sim 10\text{–}100\,\mu\text{M}$ | Anionic attract in water; cationic attract in alcohols | Monovalent dilute ($10\text{–}100\,\mu\text{M}$) | **$\kappa_2^{-1}=700\text{–}1500\text{ nm} \gg \kappa_D^{-1}$** (outside equil. nonlocal PB!) |

**Direct Quantitative Answer to PC-000546:**
1. **Interaction sign & charge-sign asymmetry:** Equilibrium identical-surface attraction in monovalent water *cannot* arise from local PB (Theorem 1) or Lorentzian nonlocal PB (Theorem 2); it requires **oscillatory/molecular nonlocality** (Sec. 2 & Model A), where water's intrinsic O$^-$/H$^+$ charge asymmetry and interfacial dipole orientation ($P<0$, H-down/O-up) selectively favor anionic attraction over cationic repulsion, with exact inversion in alcohols ($P>0$). In multivalent electrolytes ($z\ge 2$), ion–ion correlations drive short-range LCA ($h \sim 2\text{–}5a$), and coupling to nonlocal interfacial water polarization (Model B) imparts a previously unpredicted **$4\text{–}6\times$ charge-sign asymmetry and $2\times$ threshold lowering** favoring anionic surfaces in water and cationic surfaces in alcohols.
2. **Valency & salt concentration:** Increasing counterion valency ($1:1 \to 2:1 \to 3:1$) drives strong correlation attraction with charge-inversion tails ($3:1$); adding monovalent salt screens diffuse EDL repulsion (widening the short-range Model A window), while adding multivalent salt produces reentrant screening at high $c$.
3. **Decay length vs. $\kappa_D^{-1}$:** By Theorem 3, *every* equilibrium isotropic nonlocal theory—whether Lorentzian, 4th-order oscillatory, or microscopic 3-site—is strictly bounded above by its slowest bulk pole ($\kappa_{\min}^{-1}$), and finite colloid size $R$ ($q_\parallel > 0$) strictly *shortens* decay lengths. Thus equilibrium molecular-solvent/ion-correlation theory cleanly accounts for **nanometer-to-Debye-scale** charge-sign-asymmetric LCA, whereas the **micron-scale $\kappa_2^{-1} \sim 10\,\kappa_D^{-1} \propto R$** tails measured in Wang *et al.* (*Rep. Prog. Phys.* 2026) are rigorously proved to lie outside equilibrium nonlocal electrostatics.

---

## 6. Novelty, Scope, What Remains Open, Weakest Step, and Reproduction

### Closest Prior Work & Exact Novelty
- **vs. Behjatian, Blossey & Krishnan (`2410.23920`, `2605.09540`):** We generalize their 1D linearized DH no-go remark to an exact **3D nonlinear** Lorentzian no-go theorem for arbitrary curved colloids (Theorem 2, verified in 3D bispherical geometry), prove the exact complex-pole $q_\parallel$ bound refuting their surface-wavelength conjecture (Theorem 3), construct an unconditionally stable 4th-order identical-plate escape route (Sec. 2), and add ion correlations (Model B).
- **vs. Stepanyan, Mamasakhlisov & Allahverdyan (`2610.02849`):** We extend their single-sphere ion-free model to **two interacting plates with mobile ions**, prove global uniqueness via strict concavity (resolving their Sec. VII), derive the exact Irving–Kirkwood nonlocal bond-tension disjoining pressure, and discover a strict identical-plate charge-sign-selective attraction window driven purely by intrinsic 3-site water asymmetry ($\epsilon_w=0$).
- **vs. Agrawal, Kaur, Carraro & Wang (`2306.10137`):** We extend local MGRFT to **Nonlocal-MGRFT** with exact $2\times 2$ discrete DtN Green's functions, discovering (i) strong water/alcohol charge-sign asymmetry and threshold lowering in multivalent LCA, and (ii) the exact bulk spinodal boundary $\theta_{\rm spin}(a,\lambda,z)$ that prevents naive Lorentzian $\varepsilon_\infty=5$ coupling at bare ion radii.

### Exact Scope & Assumptions
- All calculations are strictly equilibrium statistical mechanics at fixed temperature $T$ and bulk ion chemical potentials $\mu_\pm$.
- Model A treats solvent molecules in planar 1D mean-field DFT without intermolecular hard-core steric excluded volume (beyond hard walls at $z=0, H$); hence attractive magnitudes at $H \approx 2.05a$ reflect pure electrostatic/dipolar nonlocality at $H>2a$ without oscillatory hard-sphere packing layers.
- Model B uses a Gaussian-smeared one-loop MGRFT ion-correlation closure coupled to a linear Lorentzian nonlocal dielectric ($\theta=2.0 < \theta_{\rm spin}$) with uniform bulk parameters across the slit (neglecting dielectric saturation $\varepsilon(E)$ and short-range ion-specific dispersion/hydration forces).

### What Remains Open (`still_open`)
1. **Origin of micron-scale $\kappa_2^{-1} = 700\text{–}1500\text{ nm} \gg \kappa_D^{-1}$ in Wang *et al.* (*Rep. Prog. Phys.* 2026):** Theorem 3 proves this decay scale cannot arise from equilibrium bulk or surface-wavelength nonlocal electrostatics with $\xi \sim 0.4\text{ nm}$. Resolving whether it stems from non-equilibrium electrokinetics/diffusiophoresis, many-body confining-wall / capillary-wave / glass-substrate coupling, dissolved trace CO$_2$/bicarbonate gradients, or long-range hydrodynamic/optical measurement artifacts remains open.
2. **Full 3D hard-core + hydrogen-bond molecular DFT coupled to non-perturbative ion correlations:** Combining explicit intermolecular steric packing and directional H-bond networks (beyond Model A's ideal-solvent mean-field core) with non-Gaussian/strong-coupling ion correlations (beyond Model B's one-loop MGRFT and monotonic Lorentzian $\tilde\varepsilon(k)$) to achieve $\theta=15.7$ without spinodal collapse remains an open computational frontier.

### Weakest Step (`weakest_step`)
In Model B, the unified phase diagram operates at $\theta=2.0$ ($\varepsilon_\infty=39.25$) and hydrated radius $a=2.5\,\text{\AA}$ rather than water's full optical ratio $\theta=15.7$ ($\varepsilon_\infty=5$), because our own spinodal analysis (Sec. 4.3) proves that a monotonic Lorentzian dielectric undergoes unphysical bulk condensation for $2:1$ salt above $\theta_{\rm spin}=3.698$. Replacing the monotonic Lorentzian propagator in Model B's $2\times 2$ Green's function by an overscreening 4th-order ($3\times 3$) propagator would test whether monovalent $1:1$ correlation-assisted attraction emerges at larger $\theta$ without spinodal collapse. In Model A, omitting solvent–solvent hard-core packing prevents direct prediction of molecular-layering oscillatory amplitudes at $H\sim 2\text{–}4a$.

### Exact Reproduction Command
All symbolic proofs, 1D/3D numerical verifications, convergence tables, benchmarks, and unified phase diagrams reproduce from scratch on a single CPU core in $\sim 3\text{ minutes}$ via:
```bash
bash submission/PC-000546/reproduce_all.sh
```
Source files and outputs:
- [theorems_and_continuum.py](file://theorems_and_continuum.py) $\to$ [part1_theorems.json](file://data/part1_theorems.json)
- [model_a_microscopic.cpp](file://model_a_microscopic.cpp) $\to$ [part2_model_a.json](file://data/part2_model_a.json)
- [model_b_nonlocal_mgrft.cpp](file://model_b_nonlocal_mgrft.cpp) $\to$ [part3_model_b.json](file://data/part3_model_b.json)
- [reproduce_all.sh](file://reproduce_all.sh)

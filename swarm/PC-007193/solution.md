# PC-007193: How Do Hadronic and CFL Vortices Join in Rotating Hybrid Stars?

## 1. Executive Summary and Verdict

**Verdict: Conditional topological and energetic classification (partial resolution within classical/mean-field Ginzburg–Landau field theory; full non-perturbative QCD dynamics and quantum worldsheet phases remain open).**

Within an explicit $SU(3)_C \times U(1)_{\rm em} \times U(1)_B$ Ginzburg–Landau (GL) effective theory of a flavor-symmetric hadronic–CFL interface (extended to include $SU(3)_F$ breaking and hadronic $U(1)_{\rm em}$ proton superconductivity), hadronic and CFL vortices join according to **three exact topological rules** and **three distinct hadronic color-magnetic boundary regimes**:

1. **What IS and IS NOT possible topologically:**
   - **Baryon circulation alone** permits $1 \to 1$ (one hadronic superfluid vortex to one non-Abelian CFL vortex, each carrying $\frac{1}{3}$ of an Abelian CFL vortex's circulation), $3 \to 3$, and $3 \to 1_{\rm Ab}$, and strictly **forbids** $1 \to 1_{\rm Ab}$ (a factor-of-3 jump in asymptotic baryon superfluid velocity).
   - **Exact $SU(3)_C$ GNO monopole quantization ($e=0$, $m_s=0$):** A single non-Abelian CFL vortex carries color-magnetic flux $\Phi_C^{(1)} = (0, -\frac{4\pi}{\sqrt{3}g_s})$ whose color holonomy is the nontrivial $\mathbb{Z}_3$ center element $\Omega_C = \exp(i g_s \Phi_C^{(1)} t^8) = e^{2\pi i/3}\mathbf{1}_3 \neq \mathbf{1}_3$. It **cannot** terminate on any smooth $SU(3)_C$ 't Hooft–Polyakov/GNO monopole. Trivial center holonomy holds **if and only if** $n_1 + n_2 + n_3 \equiv 0 \pmod 3$: three identical non-Abelian vortices can end on a single GNO monopole, and a color-singlet triplet $(1,0,0)+(0,1,0)+(0,0,1)$ (`BDM + CP1+ + CP1-`) has $\vec{\Phi}_C = \vec{0}$ identically.
   - **Generalized Aharonov–Bohm (AB) matching:** The $\mathbb{Z}_6/\mathbb{Z}_2$ phase of Chatterjee–Nitta–Yasui (CNY, [arXiv:1806.09291](https://arxiv.org/abs/1806.09291)) and the $\mathbb{Z}_3$ linking phase $O_\Omega$ of Cherman–Sen–Yaffe (CSY, [arXiv:1808.04827](https://arxiv.org/abs/1808.04827), [arXiv:2007.08539](https://arxiv.org/abs/2007.08539)) satisfy the exact algebraic identity $e^{i Q_{\rm gen}^{\rm CNY}} = e^{i\pi/3} O_\Omega^{\rm CSY}$. By Stokes' theorem, across any **classical** interface where $O_\Omega$ jumps from $1$ (hadronic) to $e^{2\pi i/3}$ (CFL), a cylinder around an isolated $1\to 1$ vortex **must** be pierced by radial color-magnetic flux $\Phi_C^{(1)}$ — unless a hadronic monopole/center-vortex condensate absorbs it at zero string tension ($\sigma_C = 0$) or strong-coupling screening invalidates the classical field relation (as in the lattice crossover model of Hayashi, [arXiv:2303.02129](https://arxiv.org/abs/2303.02129)).

2. **How $1\to 1$ vs. compact $3\to 3$ boojum vs. $3\to 1_{\rm Ab}$ actually compete energetically (major finding):**
   - **Regime `BC-N` (dual superconductor / color-dielectric hadronic bulk, $\kappa_H \to 0$, $\sigma_C = 0$):** Color-magnetic flux escapes smoothly through the interface into the hadronic bulk with zero surface sheet and no compact boojum. **$1\to 1$ wins unconditionally.**
   - **Regime `BC-D` (strict color-flux exclusion $B^c = 0$ for $z \le 0$):** Contrary to the intuitive picture that strict color exclusion forces three vortices to pinch together into a **compact point-like $3\to 3$ boojum** ([arXiv:1208.5704](https://arxiv.org/abs/1208.5704)), three **straight parallel** $1\to 1$ vortices whose color fluxes spread laterally inside a **planar CFL-side Meissner color-flux sheet** of thickness $\lambda_C$ at $0 < z \lesssim \lambda_C$ (cancelling globally at $r \gtrsim d_v$) cost only
     $$E_{\rm sheet}(d_v) = 3 C_{\rm sheet}^{\rm GL}(w, \kappa_{\rm GL})\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1) \propto \ln d_v, \qquad C_{\rm sheet}^{\rm GL} \xrightarrow{\kappa_{\rm GL}\gg 1,\, w\to 0} C_{\rm sheet}^{\rm London} = \frac{\Phi_8^2}{4\pi \lambda_C},$$
     where $\frac{3\Phi_8^2}{4\pi \lambda_C}$ is the **sharp-interface London (strongly type-II, $\kappa_{\rm GL} = \lambda_C/\xi \gg 1$) approximation**. In the finite-$\kappa_{\rm GL}$ Ginzburg–Landau functional, condensate suppression near the interface reduces the prefactor by an $\mathcal{O}(1)$ factor without changing the $\ln(d_v/\xi)$ scaling: at $e=0, g_s=1.5$ ($\kappa_{\rm GL}\approx 1.86$), the exact large-radius planar limit gives per-vortex $C_{\rm sheet}^{\rm GL} = 1.2066$ ($85.1\%$ of sharp London $1.4186$) even as $w\to 0$, and $1.0772$ ($75.9\%$) at $w=1.0$ (Sec. 3.5.1). By contrast, a compact $3\to 3$ boojum bending over height $H \sim d_v$ costs $E_{\rm booj}^{\rm compact}(d_v) = \alpha_{\rm booj}(\eta)\,\mathcal{T}_{\rm core}\,d_v \propto d_v$ (exact Beltrami Nambu–Goto integral, $\alpha_{\rm booj} \approx 0.66\text{–}0.99$ for $\eta \in [0.1,1.0]$). At realistic neutron-star vortex spacings ($d_v \approx 4\times 10^9\text{–}1.3\times 10^{11}$ fm for $P = 1\text{–}1000$ ms), the sharp-interface London approximation gives **$E_{\rm sheet}^{\rm London} \approx 4.7\text{–}8.9$ GeV** (depending on Meissner mass convention; finite-$\kappa_{\rm GL}$ condensate suppression lowers $E_{\rm sheet}$ further by an $\mathcal{O}(1)$ factor) vs. **$E_{\rm booj}^{\rm compact} \approx 1.7\times 10^8\text{–}5.4\times 10^9$ GeV** (ratio $\sim 3.6\times 10^7\text{–}1.0\times 10^9$ for GL $m_A$, or $\sim 2.2\times 10^7\text{–}6.1\times 10^8$ for weak-coupling $m_M$). Numerically, the axisymmetric 2D code (`gl_cyl`) models an isolated $1\to 1$ vortex (verifying the logarithmic planar sheet and comparing $3\times(1\to 1)$ against coincident $3\to 1_{\rm Ab}$) and cannot represent a 3-vortex pinched $3\to 3$ boojum, while the pinned 3D runs (`pin_waist=1,2,3`) measure a lattice-scale bypass or single-site pinning cost rather than a continuum pinched $3\to 3$ boojum (Secs. 4.4 and 5.2). In all **released** (`pin_waist=0`) 3D simulations actually performed — non-compact Cartan (`gl_3d`, across $w=1.0$ and $0.35$, $R_v=2\text{–}5$, $L_{\rm bend}=6.0$ and $2.0$, $g_s=1.5$ and $0.4$, $a=0.9, 0.7, 0.55$, under `bc_had=2, 1, 0`, flavor-broken $\epsilon_s=0.25$, plus released `abelian`), compact-Wilson (`gl_3d`, `compact=1`), and full non-Abelian $SU(3)_C$ (`gl_3d_su3`, across $g_s=1.5$ and $0.6$, `bc_had=2` and `bc_had=1`, $21^2\times 17$ and $25^2\times 21$, $L_{\rm bend}=6$ and $2$, with $5\%\text{–}15\%$ off-diagonal noise) — bent initial states relaxed to the **same unpinched, separated $1\to 1$ vortex state** (with a planar CFL-side color-flux sheet under `bc_had=2`) as the corresponding runs started from unbent (`ic=straight`) initial conditions; in the finite Dirichlet box, mutual $1/r$ superfluid repulsion bows those separated vortices outward in the bulk (e.g., mid-height radius $r_1 = 5.96$, $r_{\phi_0} = 6.07$ for boundary $R_v = 3.0$ in the main $29\times 29\times 25$ Cartan run, and gauge-invariant $r_1 = 4.42$, $r_{\phi_0} = 4.95$ for $R_v = 2.5$ in the $21\times 21\times 17$ $SU(3)_C$ runs; Secs. 4.4–4.5).
   - **Regime `BC-S` (hadronic $\mathbb{Z}_3$ magnetic strings with linear tension $\sigma_C > 0$):** If hadronic confinement forbids lateral spreading in a planar sheet at $z=0^+$, three hadronic color-flux strings join at a Steiner tree of cost $\sqrt{3}\,\sigma_C d_v$, competing directly against a compact boojum at $\sigma_C / \mathcal{T}_{\rm core} \sim \alpha_{\rm booj}/\sqrt{3}$. If lateral spreading on the CFL side *is* allowed, the logarithmic planar sheet still beats the linear Steiner tree as $d_v \to \infty$.
   - **`3\to 1_{\rm Ab}`** is always energetically disfavored in Type-II/moderate Type-I CFL ($\kappa_{\rm GL} \gtrsim 0.47$ tested): $E(3\to 1_{\rm Ab}) / [3E(1\to 1)] = 1.38\text{–}1.72$ at $R=16$ (`gl_cyl`, $g_s=0.5\text{–}4.0$), $1.71\text{–}2.26$ at $R=30$ (1D radial `solve_bvp` ODE, $g_s=0.5\text{–}6.0$), approaching $3$ as $R\to\infty$; in 3D (`gl_3d`, `bc_had=2`, $R_v=2\text{–}5$), `abelian` sits $+9.29\text{ to }+9.51$ above the unbent-IC (`ic=straight`) relaxed state.

3. **Electromagnetism, proton flux tubes, and rotated photon $\tilde{\gamma}$ (clarifying [arXiv:1208.5704](https://arxiv.org/abs/1208.5704)):**
   - A single proton flux tube ($\nu_p = -1$, $\Phi_{\rm em}^{(p)} = -\pi/e$, $\Phi_8 = 0$) decomposes exactly into $\Phi_M^{(p)} = -\pi/g_M$ (equal in magnitude to $|\Phi_M^{\mathbb{C}P^1_\pm}|$ and **exactly half** of $|\Phi_M^{\rm BDM}|$) and a massless rotated-photon flux $\Phi_{\tilde{A}}^{(p)} = -\frac{\pi}{e}\cos\theta_Q = -\frac{\pi\cos^2\theta_Q}{\tilde{e}}$. Because $\cos^2\theta_Q$ is not a rational multiple of $2$, the endpoint is **not** a bulk Dirac monopole of $\tilde{A}_\mu$; both $\nabla\cdot\vec{B}^{\rm em} = 0$ and $\nabla\cdot\vec{B}^8 = 0$ hold identically via the incoming flux tube plus the $z\approx 0$ radial $B_M$ sheet. We derive the exact closed-form half-space London/Maxwell monopole-spreader solution and verify it numerically against `gl_cyl` (`proton_P1_fields.csv`: $\lambda_M$ within 2.0%, $B_r^M$ median error 5.0%, flux balance 1.0%).
   - **Exact massive-flux cancellation:** Matching **aligned `1n + 2p` $\to$ `1 BDM + B_tilde`** (`np=-2, n1=1`) or **`1n + 1p` $\to$ `1 CP1+ + B_tilde`** (`np=+1, n2=1`) cancels $\Phi_M^{\rm sheet} = 0$ identically (numerically $|\Phi_M^{\rm sheet}| \le 0.008$ at $R=16\text{–}32$), eliminating the logarithmic Pearl surface-sheet energy (leaving only the massless $\tilde{B}$ field in CFL). Anti-aligned `1n - 2p` doubles the massive sheet flux and costs $+6.82$ ($R=24$) / $+7.87$ ($R=32$) at $e=0.6, g_s=1.5$.
   - **Confined `BDM -> CP1+` monopole with $e\neq 0$:** Enforcing $\nabla\cdot\vec{B}^{\rm em}=0$ forces emission of rotated-photon flux $\Phi_{\tilde{A}}^{\rm rad} = -3\pi\sin^2\theta_Q/\tilde{e}$, leaving a pure $SU(3)_C$ GNO monopole $\frac{2\pi}{g_s}\mathrm{diag}(1,-1,0)$ (while `CP1- -> CP1+` emits $\Phi_{\tilde{A}}^{\rm rad}=0$ and equals $\frac{2\pi}{g_s}\mathrm{diag}(0,-1,1)$).

4. **Flavor-symmetry breaking bonus result:** When $m_s > 0$ breaks $v_1 = v_2 = v < v_3$, even a color-neutral triplet $(1,0,0)+(0,1,0)+(0,0,1)$ (or a coincident $(1,1,1)$ vortex) spontaneously carries net color-magnetic flux
   $$\Phi_8^{\rm tot} = \frac{2\pi}{g_s}\frac{\sqrt{3}(v_3^2 - v^2)}{v^2 + 2v_3^2}, \qquad \Phi_3^{\rm tot} = \sqrt{3}\,\Phi_8^{\rm tot},$$
   verified to 0.09% in `gl_cyl` (`eps_s=0.25, gs=1.5`: $\Phi_8^{\rm tot} = 1.9474$ vs. $1.9457$, $\Phi_3^{\rm tot} = 3.3730$ vs. $3.3701$, ratio $1.732052$ vs. $\sqrt{3} = 1.732051$).

---

## 2. Literature Context and Open Gap

We read the full LaTeX sources of the six core references listed for PC-007193, plus fetched abstracts of nine related papers (cited strictly for abstract content below):

- **Core full-text sources opened:**
  1. **Cipriani, Vinci, Nitta (CVN),** *Colorful boojums at the interface of a color superconductor*, Phys. Rev. D **86**, 121704(R) (2012) [[arXiv:1208.5704](https://arxiv.org/abs/1208.5704)]. Analyzes proton flux tubes decomposing into $A_M$ (screened by surface currents) and $A_0$ (described qualitatively as a "Dirac monopole") and neutron vortices joining at a 3-to-3 colorful boojum with two confined monopole junctions (`BDM -> CP1+` and `CP1- -> CP1+`) using a Nambu–Goto model with global-vortex interaction. **Did not** solve the dynamical-gauge GL interface PDE, did not analyze the planar Meissner sheet vs. compact boojum competition, and did not track exact $\nabla\cdot\vec{B}^{\rm em}=0$ flux cancellation with aligned `1n+2p`.
  2. **Alford, Baym, Fukushima, Hatsuda, Tachibana (ABFHT),** *Continuity of vortices from the hadronic to the color-flavor locked phase in dense matter*, [[arXiv:1803.05115](https://arxiv.org/abs/1803.05115)]. Shows baryon-velocity continuity allows a single hadronic vortex to connect to a single non-Abelian CFL vortex without a boojum (their Fig. 1(c)). Does not solve the coupled color-magnetic flux boundary-value problem.
  3. **Chatterjee, Nitta, Yasui (CNY),** *Quark-hadron continuity under rotation: Vortex continuity or boojum?*, Phys. Rev. D **99**, 034001 (2019) [[arXiv:1806.09291](https://arxiv.org/abs/1806.09291)]. Argues ABFHT matches only asymptotically and proposes a 3-to-3 colorful boojum in hyperon ($\Lambda\Lambda$) matter based on core symmetry and a $\mathbb{Z}_6$ vs. $\mathbb{Z}_2$ generalized AB phase.
  4. **Cherman, Jacobson, Sen, Yaffe (CJSY),** *Higgs-confinement phase transitions with fundamental representation matter*, [[arXiv:2007.08539](https://arxiv.org/abs/2007.08539)]. Studies Higgs–confinement transitions via gauge-invariant particle-vortex linking phase $\Omega$ in a continuum/Abelian model, distinguishing phases where $\Omega$ jumps.
  5. **Hayashi,** *Higgs-confinement continuity and matching of Aharonov-Bohm phases*, [[arXiv:2303.02129](https://arxiv.org/abs/2303.02129)]. Demonstrates in lattice models with fundamental matter that the AB phase around a vortex interpolates smoothly between confining and Higgs regimes, supporting continuity.
  6. **Link, Sedrakian,** *Superfluidity and Vortex Dynamics in Neutron Stars*, [[arXiv:2609.01022](https://arxiv.org/abs/2609.01022)]. Explicitly lists vortex continuity at the hadron–quark interface as an open problem (stating that it *"is not known whether hadronic neutron vortices connect individually to quark vortices, or whether several defects must merge and reorganize through boojum-like junctions"*, and noting a consistent treatment must conserve circulation, gauge-flux matching, and color neutrality). *(Minor note: line 3233 cites both Chatterjee2019 and Alford2019 for direct 1-to-1 continuity, though CNY 1806.09291 actually argues for 3-to-3 boojums.)*

- **Abstract-only papers checked (cited strictly for abstract statements):**
  - Cherman, Sen, Yaffe, [arXiv:1808.04827](https://arxiv.org/abs/1808.04827) ($\mathbb{Z}_3$ particle-vortex braiding phases and $\hbar/3$ angular momentum in dense quark matter);
  - Hirono, Tanizaki, [arXiv:1811.10608](https://arxiv.org/abs/1811.10608) (quark-hadron continuity beyond the Landau paradigm);
  - Chatterjee, Nitta, Yasui, [arXiv:1902.00156](https://arxiv.org/abs/1902.00156) (quark-hadron crossover with vortices connecting hyperon matter and CFL);
  - Fujimoto, Nitta, [arXiv:2102.12928](https://arxiv.org/abs/2102.12928) (2-flavor quark-hadron continuity with Alice strings and boojums);
  - Cherman, Jacobson, Sen, Yaffe, [arXiv:2401.17489](https://arxiv.org/abs/2401.17489) (2+1D lattice gauge theory line operators and vortex-Wilson-line linking phase $\Omega$);
  - Hayata, Hidaka, Kondo, [arXiv:2411.03676](https://arxiv.org/abs/2411.03676) (second-order 2D Ising transition of $\mathbb{Z}_2$ flavor symmetry on superfluid vortices in a $U(1)_{\rm gauge}\times U(1)_{\rm global}$ Higgs–confinement crossover);
  - Shimada, Yamamoto, [arXiv:2501.10662](https://arxiv.org/abs/2501.10662) (lattice non-local operators—Polyakov, 't Hooft, and AB loops—in charge-2 Abelian Higgs);
  - Gudnason, Nitta, [arXiv:2501.18464](https://arxiv.org/abs/2501.18464) (chiral non-Abelian vortex molecules splitting left/right windings with domain walls in CFL without axial ansatz);
  - Schmitt, [arXiv:2511.07319](https://arxiv.org/abs/2511.07319) (review of weak-coupling color superconductivity phases and properties).

- **Novelty verification (INSPIRE-HEP API):** Searches (`refersto:recid:1662487` = 1803.05115, 19 hits 2023+; `refersto:recid:1679429` = 1806.09291, 11 hits 2023+; `refersto:recid:1182233` = 1208.5704, 6 hits 2022+; `boojum and "color-flavor"`, 4 hits: `1208.5704`, `1803.05115`, `1806.09291`, `1902.00156`) confirmed no prior paper solves the dynamical-gauge GL hadronic–CFL interface with explicit color-flux boundary conditions, proton flux-tube/$\tilde{A}_{\rm em}$ matching, and quantitative $1\to 1$ planar-sheet vs. compact $3\to 3$ boojum vs. $3\to 1_{\rm Ab}$ free-energy comparisons. *(Note: `export.arxiv.org` and `api.openalex.org` returned HTTP 429; `zenodo.org` returned HTTP 403 and was not bypassed.)*

---

## 3. Exact Group Theory, Flux Matching, and Topological Theorems

All algebraic identities in this section are verified numerically in [`analytic_checks.py`](file://analytic_checks.py) (`exit 0`).

### 3.1 Symmetry Group, Conventions, and $SU(3)_C$–$U(1)_{\rm em}$ Mixing

The faithful global-times-gauge symmetry acting on quarks $q_i^\alpha$ ($\alpha = r,g,b$; $i = u,d,s$) is
$$G = \frac{SU(3)_C \times SU(3)_F \times U(1)_q}{\mathbb{Z}_3^C \times \mathbb{Z}_3^F},$$
yielding the gauge-invariant global symmetry $(SU(3)_F/\mathbb{Z}_3) \times U(1)_B$ on hadrons, broken in both the flavor-symmetric hadronic dibaryon phase ($\langle \phi_0 \rangle \neq 0$, baryon number $B=2$) and the CFL phase ($\langle \Phi^i{}_\alpha \rangle \propto \delta^i_\alpha$, $\Phi^i{}_\alpha \sim \epsilon^{ijk}\epsilon_{\alpha\beta\gamma}q_j^\beta q_k^\gamma$, with induced $\phi_0 \propto \det\Phi$ via $-2\epsilon\phi_0^*\det\Phi + \text{h.c.}$) to $(SU(3)_F/\mathbb{Z}_3) \times \mathbb{Z}_2^B$ (suppressing chiral symmetry breaking, which leaves vector $SU(3)_{C+F}$ intact).

In standard QCD normalization $\mathrm{Tr}(t^a t^b) = \frac{1}{2}\delta^{ab}$ and Weyl-ordered basis $(1,2,3) \leftrightarrow (ds, su, ud)$ for diagonal $\Phi = \mathrm{diag}(f_1 e^{i n_1\theta}, f_2 e^{i n_2\theta}, f_3 e^{i n_3\theta})$:
$$t^3 = \frac{1}{2}\mathrm{diag}(0, 1, -1), \qquad t^8 = \frac{1}{2\sqrt{3}}\mathrm{diag}(2, -1, -1), \qquad Q_F = \mathrm{diag}\!\left(\tfrac{2}{3}, -\tfrac{1}{3}, -\tfrac{1}{3}\right) = \frac{2}{\sqrt{3}}\,t^8.$$
The diquark $\Phi$ carries electric charge $-Q_F$ and covariant derivative $D_\mu \Phi = \partial_\mu \Phi + i g_s \Phi A_\mu + i e Q_F \Phi A_\mu^{\rm em}$ (for diagonal fields). Defining the rotated massive/massless gauge basis:
$$g_M = \sqrt{e^2 + \frac{3}{4}g_s^2}, \qquad \sin\theta_Q = \frac{e}{g_M}, \qquad \cos\theta_Q = \frac{\frac{\sqrt{3}}{2}g_s}{g_M}, \qquad \tilde{e} = e\cos\theta_Q,$$
$$\begin{pmatrix} A_M \\ \tilde{A} \end{pmatrix} = \begin{pmatrix} \cos\theta_Q & \sin\theta_Q \\ -\sin\theta_Q & \cos\theta_Q \end{pmatrix} \begin{pmatrix} A^8 \\ A^{\rm em} \end{pmatrix},$$
gives $g_s t^8 A^8 + e Q_F A^{\rm em} = g_M Q_F A_M$, decoupling the massless rotated photon $\tilde{A}_\mu$ from diagonal $\Phi$ completely.

**Reconciliation with CVN ([arXiv:1208.5704](https://arxiv.org/abs/1208.5704)):** CVN normalize $\mathrm{Tr}(T^a T^b) = \delta^{ab}$ so $g_s^{\rm CVN} = g_s/\sqrt{2}$, yielding $\delta^2 = \frac{2}{3}(e/g_s^{\rm CVN})^2 = \frac{4}{3}e^2/g_s^2 = \tan^2\theta_Q$ and $g_M^{\rm CVN} = \sqrt{e^2 + \frac{3}{2}(g_s^{\rm CVN})^2} = g_M$ identically. Note also that CVN line 639 uses the opposite overall vortex-winding sign convention ($\Phi_{\rm em}^{\rm BDM} = +\frac{\delta^2}{1+\delta^2}\frac{2\pi}{e}$); up to that sign, our $\Phi_{\rm em}^{\rm BDM} = -\frac{2\pi}{e}\sin^2\theta_Q = -\frac{2\pi}{e}\frac{\delta^2}{1+\delta^2}$ reproduces CVN exactly (`analytic_checks.py`).

### 3.2 Exact Vortex Flux Table (Color, EM, and Rotated Basis)

Writing the traceless part of $\mathrm{diag}(n_1,n_2,n_3)$ as $e_c = \mathrm{diag}(n_c) - \frac{n_1+n_2+n_3}{3}\mathbf{1}_3$:
$$e_1 = Q_F, \qquad e_2 = -\frac{1}{2}Q_F + t^3, \qquad e_3 = -\frac{1}{2}Q_F - t^3, \qquad e_1 + e_2 + e_3 = 0.$$
Requiring $D_\theta \Phi \to 0$ as $r\to\infty$ determines the exact asymptotic fluxes $(\Phi_3, \Phi_8, \Phi_{\rm em})$ and $(\Phi_3, \Phi_M, \Phi_{\tilde{A}})$ (with $\Phi_a = \oint \vec{A}_a \cdot d\vec{\ell}$):

| Defect | $(n_1,n_2,n_3; n_0, n_p)$ | $\Phi_3$ | $\Phi_M$ | $\Phi_{\tilde{A}}$ | $\Phi_8$ | $\Phi_{\rm em}$ |
| --- | --- | --- | --- | --- | --- | --- |
| `BDM` ($\bar{r}$) | $(1,0,0;\,1,0)$ | $0$ | $-\frac{2\pi}{g_M}$ | $0$ | $-\frac{2\pi\cos\theta_Q}{g_M}$ | $-\frac{2\pi\sin^2\theta_Q}{e}$ |
| `CP1+` ($\bar{g}$) | $(0,1,0;\,1,0)$ | $-\frac{2\pi}{g_s}$ | $+\frac{\pi}{g_M}$ | $0$ | $+\frac{\pi\cos\theta_Q}{g_M}$ | $+\frac{\pi\sin^2\theta_Q}{e}$ |
| `CP1-` ($\bar{b}$) | $(0,0,1;\,1,0)$ | $+\frac{2\pi}{g_s}$ | $+\frac{\pi}{g_M}$ | $0$ | $+\frac{\pi\cos\theta_Q}{g_M}$ | $+\frac{\pi\sin^2\theta_Q}{e}$ |
| `1_Ab` | $(1,1,1;\,3,0)$ | $0$ | $0$ | $0$ | $0$ | $0$ |
| Proton tube (`1p`, $\nu_p=-1$) | $(0,0,0;\,0,-1)$ | $0$ | $-\frac{\pi}{g_M}$ | $-\frac{\pi\cos^2\theta_Q}{\tilde{e}}$ | $0$ | $-\frac{\pi}{e}$ |
| Aligned `2p` ($\nu_p=-2$) | $(0,0,0;\,0,-2)$ | $0$ | $-\frac{2\pi}{g_M}$ | $-\frac{2\pi\cos^2\theta_Q}{\tilde{e}}$ | $0$ | $-\frac{2\pi}{e}$ |
| `BDM + CP1+ + CP1-` | $(1,1,1;\,3,0)$ | $0$ | $0$ | $0$ | $0$ | $0$ |
| `BDM + tilde_B(2p)` | net $(n_0=1, n_p=-2)$ | $0$ | $-\frac{2\pi}{g_M}$ | $-\frac{2\pi\cos^2\theta_Q}{\tilde{e}}$ | $0$ | $-\frac{2\pi}{e}$ |

At $g_s = 2.0$, $e = \sqrt{4\pi/137.036} = 0.302822$: $\sin^2\theta_Q = 0.029660$, $\Phi_{\rm em}^{\rm BDM} = -0.059321\,(\pi/e)$, $\Phi_{\tilde{A}}^{(1p)} = -0.485170\,(2\pi/\tilde{e})$.

*(Remark on $m_s$ ordering in CVN [arXiv:1208.5704](https://arxiv.org/abs/1208.5704):* CVN write $V_s = \epsilon\,\mathrm{Tr}[\Phi^\dagger(\frac{2}{3}\mathbb{I}_3 + T^3)\Phi]$ and conclude $V_{\mathbb{C}P^2}^{\rm eff} = D(|\phi_3|^2 - |\phi_2|^2)$ selects `CP1+` uniquely. In the standard $(ds, su, ud)$ basis, a strange-quark mass term suppresses $ds$ ($f_1$) and $su$ ($f_2$) equally via $\mathrm{diag}(1,1,0) = \frac{2}{3}\mathbb{I}_3 + \frac{2}{\sqrt{3}}t^8$, which leaves `BDM` and `CP1+` degenerate below `CP1-`; lifting `BDM` vs. `CP1+` requires either isospin breaking $\epsilon_I(f_1^2 - f_2^2)$ or the EM term, both included explicitly in Sec. 4.3.)

### 3.3 Exact GNO Monopole Quantization and Confined Monopoles

At $e=0$, $m_s=0$, a smooth $SU(3)_C$ Goddard–Nuyts–Olive (GNO) monopole enclosed by $S^2$ satisfies the single-valuedness condition on fundamental quarks:
$$\exp\!\left[i g_s (\Delta\Phi_3 t^3 + \Delta\Phi_8 t^8)\right] = \mathbf{1}_3.$$
- **Single non-Abelian vortex ($n_1=1$):** $\Phi_3 = 0$, $\Phi_8 = -\frac{4\pi}{\sqrt{3}g_s}$, so
  $$\exp(i g_s \Phi_8 t^8) = \exp\!\left[-i\frac{4\pi}{\sqrt{3}}\frac{\mathrm{diag}(2,-1,-1)}{2\sqrt{3}}\right] = \mathrm{diag}(e^{-4\pi i/3}, e^{2\pi i/3}, e^{2\pi i/3}) = e^{2\pi i/3}\mathbf{1}_3 \neq \mathbf{1}_3.$$
  Hence **one non-Abelian vortex cannot end on any smooth $SU(3)_C$ GNO monopole** (it belongs to the nontrivial $\mathbb{Z}_3$ center class).
- **General triplet rule:** For total winding $(n_1, n_2, n_3)$, $\Omega_C = e^{2\pi i (n_1+n_2+n_3)/3}\mathbf{1}_3$, so GNO termination is possible **iff** $n_1 + n_2 + n_3 \equiv 0 \pmod 3$ (e.g., 3 identical `BDM` vortices give $\Omega_C = \mathbf{1}_3$, and `BDM + CP1+ + CP1-` gives $\vec{\Phi}_C = \vec{0}$ identically).
- **Confined monopole junctions with $e\neq 0$:**
  - `CP1- -> CP1+`: $\Delta(\Phi_3, \Phi_8, \Phi_{\rm em}) = (-\frac{4\pi}{g_s}, 0, 0)$, so $g_s\Delta\Phi_3 t^3 = 2\pi\,\mathrm{diag}(0,-1,1)$, an exact pure-$SU(3)_C$ GNO monopole with $\Phi_{\tilde{A}}^{\rm rad} = 0$.
  - `BDM -> CP1+`: $\Delta(\Phi_3, \Phi_M) = (-\frac{2\pi}{g_s}, +\frac{3\pi}{g_M})$. Enforcing $\nabla\cdot\vec{B}^{\rm em} = 0$ ($\Delta\Phi_{\rm em}^{\rm tot} = \sin\theta_Q \Delta\Phi_M + \cos\theta_Q \Phi_{\tilde{A}}^{\rm rad} = 0$) requires radiating rotated-photon flux
    $$\Phi_{\tilde{A}}^{\rm rad} = -\frac{3\pi\sin^2\theta_Q}{\tilde{e}}$$
    ($-0.044491\,(2\pi/\tilde{e})$ at $g_s=2.0$), converting the net color jump into $(\Delta\Phi_3, \Delta\Phi_8) = (-\frac{2\pi}{g_s}, +\frac{2\sqrt{3}\pi}{g_s})$, i.e. $g_s(\Delta\Phi_3 t^3 + \Delta\Phi_8 t^8) = 2\pi\,\mathrm{diag}(1,-1,0)$ — an **exact pure $SU(3)_C$ GNO monopole**! (Thus the apparent $U(1)_{\rm em}$ monopole charge noted qualitatively in CVN [arXiv:1208.5704](https://arxiv.org/abs/1208.5704) is actually carried away by a smooth massless $\tilde{B}$ flux without violating $\nabla\cdot\vec{B}^{\rm em} = 0$.)

### 3.4 Generalized AB Phase Identity and Stokes' Theorem Obstruction

Around a single `BDM` vortex at $e=0$, a color-triplet test quark with flavor $i$ acquires a $U(1)_B$ phase $e^{i\pi/3}$ (from $\Delta\theta_B = 2\pi/3$, quark $B=1/3$, $\phi_0$ has $B=2$) times the color holonomy $\Omega_C = e^{2\pi i/3}$ (denoting CNY's [arXiv:1806.09291](https://arxiv.org/abs/1806.09291) generalized quark AB phases $Q_{\rm NA} = \{Q_{ur}, Q_{dg}, Q_{sb}\}$ and $Q_{\Lambda\Lambda}$ collectively by shorthand $Q_{\rm gen}^{\rm CNY}$, we obtain $e^{iQ_{\rm gen}^{\rm CNY}} = e^{i\pi/3} O_\Omega^{\rm CSY}$). Checking both phases:
- **CFL (`BDM`):** $O_\Omega^{\rm CSY} = e^{2\pi i/3} \implies e^{iQ_{\rm gen}^{\rm CNY}} = e^{i\pi} = -1$ ($\mathbb{Z}_2$, matching the single quark inside a paired CFL vortex with $\Phi_{11}\propto ds$ winding by $2\pi$).
- **Hadronic ($n_0=1$, $\Phi_C=0$):** $O_\Omega^{\rm CSY} = 1 \implies e^{iQ_{\rm gen}^{\rm CNY}} = e^{i\pi/3}$ ($\mathbb{Z}_6$).
- **With aligned `2p` proton flux tubes (`1 BDM + tilde_B(2p)`):** $\Phi_3 = \Phi_8 = 0$ and $\Phi_{\rm em} = -2\pi/e$, so ALL $u,d,s$ quarks acquire $e^{i\pi/3} \cdot e^{i(-2\pi)Q_{F,i}} = e^{i\pi/3} e^{-4\pi i/3}$ (for $u$) $= -1$, and $e^{i\pi/3} e^{+2\pi i/3} = -1$ (for $d,s$)! All three quark flavors acquire the identical phase $-1$ (`analytic_checks.py`).

**Stokes' theorem consequence:** For a classical gauge field $A_\mu^8$ on a closed cylinder $C = (S^1_R \times [-L_z, L_z]) \cup D_{\rm top} \cup D_{\rm bot}$ encircling a single $1\to 1$ vortex:
$$\Phi_8(z=+L_z) - \Phi_8(z=-L_z) + \int_{-L_z}^{L_z} dz \oint_{S^1_R} d\ell\, B_r^8 = 0 \qquad (\text{since } \nabla\cdot\vec{B}^8 = 0).$$
Therefore, whenever $\Phi_8(-L_z) = 0$ (classical color exclusion / trivial hadronic $O_\Omega = 1$) and $\Phi_8(+L_z) = -\frac{4\pi}{\sqrt{3}g_s}$ (CFL `BDM`), **nonzero radial color-magnetic flux $\Phi_{\rm sheet}^8 = -\Phi_8(+L_z) = +\frac{4\pi}{\sqrt{3}g_s}$ MUST pierce the cylinder wall $S^1_R$**. This forces the planar color-flux sheet of Sec. 3.6 — it does *not* require a compact boojum, provided the flux spreads radially inside $0 < z \lesssim \lambda_C$. Conversely, in a strongly coupled confining vacuum where $O_\Omega$ interpolates smoothly via quantum monopole/center-vortex fluctuations ([arXiv:2303.02129](https://arxiv.org/abs/2303.02129)), the classical field $\vec{B}^8$ need not satisfy $\Phi_8(-L_z)=0$ in the dual-superconductor (`BC-N`) limit.

### 3.5 Exact Closed-Form Half-Space London/Maxwell Monopole-Spreader Solution

For a sharp interface at $z=0$ separating a color-excluded hadronic half-space ($z<0$, supplying a line flux $\Phi_M$ along the axis into the origin and $\Phi_{\tilde{A}}$ if coupled to a proton flux tube) from a CFL half-space ($z>0$) with penetration depth $\lambda_M$ for $A_M$ and $\lambda_{\tilde{A}} = \infty$ for $\tilde{A}$, the exact axisymmetric solution to $(\nabla^2 - \lambda_M^{-2})\vec{A}^M = 0$ (with $\vec{A}^M \to \frac{\Phi_M}{2\pi r}\hat{\theta}$ at $z=0^+$ and $r\to\infty$, $B_z^M(r,0^+) = \Phi_M \delta^{(2)}(\vec{r})$) is obtained in closed form via Hankel transforms ($R = \sqrt{r^2 + z^2}$):
$$A_\theta^M(r,z) = \frac{\Phi_M}{2\pi r}\!\left[e^{-z/\lambda_M} - \frac{z}{R}e^{-R/\lambda_M}\right],$$
$$B_z^M(r,z) = \frac{\Phi_M}{2\pi}\frac{z}{R^3}\!\left(1 + \frac{R}{\lambda_M}\right)e^{-R/\lambda_M},$$
$$B_r^M(r,z) = \frac{\Phi_M}{2\pi r}\!\left[\frac{1}{\lambda_M}e^{-z/\lambda_M} + \left(1 - \frac{z^2}{R^2}\left(1 + \frac{R}{\lambda_M}\right)\right)\frac{e^{-R/\lambda_M}}{R}\right],$$
$$K_\theta^M(r) = \int_0^\infty J_\theta^M(r,z)\,dz = \frac{\Phi_M}{2\pi r\lambda_M}\!\left(1 - e^{-r/\lambda_M}\right),$$
and in the $\lambda \to \infty$ limit for the massless rotated photon $\tilde{A}$:
$$\vec{B}_{\tilde{A}}(r,z) = \frac{\Phi_{\tilde{A}}}{2\pi}\frac{\vec{r}}{R^3}, \qquad A_\theta^{\tilde{A}}(r,z) = \frac{\Phi_{\tilde{A}}}{2\pi r}\!\left(1 - \frac{z}{R}\right).$$
Direct integration confirms:
- $2\pi r \int_0^\infty B_r^M(r,z)\,dz = \Phi_M$ identically for all $r > 0$.
- The exact **sharp-interface London (strongly type-II, $\xi \ll \lambda_M$)** surface-sheet energy (assuming a step-function condensate $f_\Phi(z) = v_\Phi^Q \Theta(z)$ with constant $\lambda_M$ up to $z=0^+$) diverges **logarithmically** with lateral cutoff $L$ (equal to the vortex spacing $d_v$ for a color-neutral triplet):
  $$E_{\rm sheet}^{(1),\,\rm London}(L) = \int_\xi^L 2\pi r\,dr \int_0^\infty dz\left(\frac{|\vec{B}_M|^2}{2} + \frac{|\vec{A}_M|^2}{2\lambda_M^2}\right) = \frac{\Phi_M^2}{4\pi\lambda_M}\ln\!\left(\frac{L}{\xi}\right) + \mathcal{O}(1),$$
  with radial derivative $\frac{dE_{\rm sheet}^{(1),\,\rm London}}{dr} \to \frac{\Phi_M^2}{4\pi\lambda_M r}$ verified in `analytic_checks.py` to ratio `1.000019` at $r=10$, `1.000000` at $r=20, 40$ ($\lambda_M = 2.0$).
- For a color-neutral triplet of three vortices (`BDM, CP1+, CP1-`) at equilateral spacing $d_v$, $\sum_{c=1}^3 \vec{\Phi}^{(c)} = \vec{0}$ cancels the $r \gg d_v$ sheet, yielding in this sharp-interface London (strongly type-II) approximation
  $$E_{\rm sheet}^{(3),\,\rm London}(d_v) = \sum_{c=1}^3 \frac{|\vec{\Phi}^{(c)}|^2}{4\pi\lambda_C}\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1) = \frac{3\Phi_8^2}{4\pi\lambda_C}\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1).$$
- **Two-sided sharp London modification (for proton flux tube with `bc_had=2`):** When color fields $A_3, A_8$ are excluded from $z\le 0$ while $A_{\rm em}$ penetrates $z<0$ with uniform proton London depth $\lambda_p = (\sqrt{8}e v_p)^{-1}$ (in our `gl_cyl` normalization $|D_p\phi_p|^2$ with coefficient $1$), minimizing the coupled half-space London energy over $A_{\rm em}(r,0^-)$ replaces $\lambda_M \to \lambda_M + \sin^2\theta_Q\,\lambda_p$, reducing the sharp-interface London slope slightly (at $e=0.6, g_s=1.5$: from `0.32197` to `0.29621`).
- **Why a proton flux tube is NOT a bulk Dirac monopole:** Its total $\Phi_{\tilde{A}}^{(p)} = -\frac{\pi\cos^2\theta_Q}{\tilde{e}}$ is an irrational fraction of the Dirac quantum $2\pi/\tilde{e}$, so it cannot detach from the interface into the bulk; the apparent monopole flux in $z>0$ is sourced strictly by the incoming $\nu_p=-1$ flux tube in $z<0$ minus the radial $B_M$ sheet at $z\approx 0$, keeping $\nabla\cdot\vec{B}^{\rm em} = 0$ and $\nabla\cdot\vec{B}^8 = 0$ everywhere.

*(Important caveat for `1n + 2p` $\to$ `1 BDM + tilde_B(2p)`:* In pure CFL without charged-meson ($\pi^+/K^+$) condensation, the unbroken $U(1)_B$ phase ties proton and neutron superfluid velocities together ($v_p = v_n = v_B$), so `1n + 2p` with $n_p = -2$ matches $v_B$ cleanly; bare `2p` with $n_n = 0$ carries an extra relative isospin supercurrent.)

#### 3.5.1 Exact Large-Radius Planar Ginzburg–Landau Sheet Coefficient (`planar_gl_sheet.py`, `data/planar_gl_sheet.csv`)

In the full Ginzburg–Landau functional (Sec. 4), the sharp London prefactor $\Phi_8^2/(4\pi\lambda_C)$ is replaced by an exact finite-$\kappa_{\rm GL}$ 1D planar coefficient $C_{\rm sheet}^{\rm GL}(w, g_s)$. At large radius $r \gg \xi, \lambda_C$ around a `BDM` vortex ($n_1=1, n_2=n_3=0, n_0=1, e=0$), the scalars approach the 1D vortex-free domain-wall profile $f_1=f_2=f_3=f_\Phi^{\rm bg}(z)$, $f_0=f_0^{\rm bg}(z)$ (with $O(r^{-2})$ shifts $\delta f(z)/r^2$ that transfer energy individually between $E_k$ and $E_p$ while cancelling identically in $E_k+E_p$ by stationarity of the background domain wall), and the exact $\mathcal{O}(r^{-2})$ energy density splits cleanly into a bulk baryon superfluid piece $C_{\rm bar} = 2\pi \int_{-L_z}^{L_z} [K_0 (f_0^{\rm bg})^2 + \frac{1}{3}K_\Phi (f_\Phi^{\rm bg})^2]\,dz$ plus the color-flux sheet coefficient
$$C_{\rm sheet}^{\rm GL}(w, g_s) = \min_{a_8(z)} 2\pi \int_{-L_z}^{L_z} dz \left[\frac{\kappa_C(z)}{2g_s^2}\big(a_8'(z)\big)^2 + \frac{1}{2}K_\Phi \big(f_\Phi^{\rm bg}(z)\big)^2 \big(a_8(z) - a_8^\infty\big)^2\right],$$
where $a_8^\infty = -2/\sqrt{3}$. Under `bc_had=1` (free $a_8(-L_z)$), the global minimum is constant $a_8(z) \equiv a_8^\infty$, giving $C_{\rm sheet}^{\rm GL} = 0$. Under strict color exclusion `bc_had=2` ($a_8(z) = 0$ for $z \le 0$), $C_{\rm sheet}^{\rm GL} = C_{\rm gauge} + C_{{\rm kin},+} + C_{{\rm kin},-}$, where $C_{\rm gauge}$ and $C_{{\rm kin},+}$ integrate over $z>0$ (with $u(z) = 1 - a_8(z)/a_8^\infty$ solving $u'' = g_s^2 K_\Phi (f_\Phi^{\rm bg})^2 u$, $u(0)=1, u(L_z)=0$, verified by exact integration by parts $C_{\rm gauge} + C_{{\rm kin},+} = \frac{\pi (a_8^\infty)^2}{g_s^2}(-u'(0))$ to $<3\times 10^{-6}$) and $C_{{\rm kin},-} = \frac{4\pi}{3}K_\Phi \int_{-L_z}^0 (f_\Phi^{\rm bg})^2\,dz$ is the $g_s$-independent contribution of the evanescent CFL condensate tail in $z \le 0$.

Solving this coupled BVP (`planar_gl_sheet.py`, `solve_bvp` `tol=1e-10`) at our default parameters ($e=0, g_s=1.5, L_z=16$, where sharp London $C_{\rm sheet}^{\rm London} = 1.41861$, magnetic half $0.70930$, $\lambda_C = 1.3123$, reference coherence length $\xi_\Phi \equiv (2|m_{\Phi,Q}^2|)^{-1/2} = 1/\sqrt{2} \approx 0.7071$, $\kappa_{\rm GL} = \lambda_C/\xi_\Phi = 1.856$):

| $w$ | $C_{\rm sheet}^{\rm GL}$ | $C_{\rm gauge}$ | $C_{{\rm kin},+}$ | $C_{{\rm kin},-}$ | $f_\Phi^{\rm bg}(0)/v_\Phi^Q$ | $C_{\rm sheet}^{\rm GL}/C_{\rm sheet}^{\rm London}$ | $C_{\rm bar}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4.00 | 0.8008 | 0.4430 | 0.2685 | 0.0892 | 0.3139 | 0.5645 | 14.4985 |
| 2.00 | 0.9523 | 0.5180 | 0.3281 | 0.1062 | 0.3774 | 0.6713 | 16.9815 |
| 1.00 | **1.0772** | **0.5732** | 0.3844 | 0.1197 | 0.4335 | 0.7594 | 18.0998 |
| 0.50 | 1.1545 | 0.6023 | 0.4244 | 0.1278 | 0.4721 | 0.8138 | 18.5476 |
| 0.25 | 1.1894 | 0.6134 | 0.4445 | 0.1316 | 0.4921 | 0.8384 | 18.7026 |
| 0.10 | 1.2033 | 0.6173 | 0.4530 | 0.1331 | 0.5011 | 0.8482 | 18.7556 |
| 0.01 | 1.2065 | 0.6181 | 0.4550 | 0.1334 | 0.5034 | 0.8505 | 18.7670 |
| $0^+$ (exact step) | **1.2066** | **0.6181** | 0.4550 | 0.1334 | 0.5034 | 0.8505 | 18.7671 |

Even in the **exact step-interface limit $w \to 0$**, the GL gradient energy $K_\Phi (f_\Phi')^2$ suppresses the condensate at $z=0$ to $f_\Phi^{\rm bg}(0) = 0.5034\,v_\Phi^Q$ (healing over $\xi_\Phi \sim 0.71$, comparable to $\lambda_C = 1.312$), so $C_{\rm sheet}^{\rm GL}(w\to 0) = 1.2066$ remains $14.95\%$ below the sharp London value $1.4186$ (and $C_{\rm gauge} = 0.6181$ exceeds $C_{{\rm kin},+} = 0.4550$ instead of the London 50/50 split). Varying $g_s$ at $w \to 0$ confirms that $C_{z>0}/C_{\rm sheet}^{\rm London}$ increases monotonically toward $1$ across all $g_s$ (`0.6511 -> 0.9829`), while $C_{\rm sheet}^{\rm GL}/C_{\rm sheet}^{\rm London}$ increases monotonically for $\kappa_{\rm GL} \ge 1.86$ (`0.8505 -> 0.9861`) as both the $z>0$ suppression and the $g_s$-independent evanescent $z\le 0$ ratio $C_{{\rm kin},-}/C_{\rm sheet}^{\rm London} \propto g_s$ vanish in the **strongly type-II (London) limit** $\kappa_{\rm GL} = \lambda_C/\xi_\Phi \to \infty$ (`planar_gl_sheet.py`):

| $g_s$ | $\lambda_C$ | $\kappa_{\rm GL} = \lambda_C/\xi_\Phi$ | $C_{\rm sheet}^{\rm London}$ | $C_{\rm sheet}^{\rm GL}(w\to 0)$ | $C_{z>0}(w\to 0)$ | $C_{\rm GL}/C_{\rm London}$ | $C_{z>0}/C_{\rm London}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4.00 | 0.492 | 0.70 | 0.5320 | 0.4798 | 0.3464 | 0.9019 | 0.6511 |
| 2.00 | 0.984 | 1.39 | 1.0640 | 0.9034 | 0.7699 | 0.8491 | 0.7236 |
| 1.50 | 1.312 | 1.86 | 1.4186 | 1.2066 | 1.0731 | 0.8505 | 0.7565 |
| 1.00 | 1.969 | 2.78 | 2.1279 | 1.8414 | 1.7080 | 0.8654 | 0.8027 |
| 0.50 | 3.937 | 5.57 | 4.2558 | 3.8512 | 3.7178 | 0.9049 | 0.8736 |
| 0.25 | 7.874 | 11.14 | 8.5116 | 8.0169 | 7.8835 | 0.9419 | 0.9262 |
| 0.10 | 19.685 | 27.84 | 21.2791 | 20.7132 | 20.5798 | 0.9734 | 0.9671 |
| 0.05 | 39.370 | 55.68 | 42.5582 | 41.9653 | 41.8318 | 0.9861 | 0.9829 |

Indeed, evaluating the exact $z>0$ variational functional on the unperturbed London profile $u_0(z) = e^{-z/\lambda_C}$ (exact to first order in $\lambda_C^{-1}$ by stationarity) and using the exact identity $C_{{\rm kin},-}/C_{\rm sheet}^{\rm London} = \ell_{\rm tail}(w)/\lambda_C$ gives the asymptotic large-$\kappa_{\rm GL}$ depletion-length law
$$\frac{C_{\rm sheet}^{\rm GL}(w, \kappa_{\rm GL})}{C_{\rm sheet}^{\rm London}} = 1 - \frac{\ell_{\rm eff}(w)}{\lambda_C} + \mathcal{O}(\kappa_{\rm GL}^{-2}), \qquad \ell_{\rm eff}(w) \equiv \ell_{\rm dep}(w) - \ell_{\rm tail}(w),$$
where $\ell_{\rm dep}(w) \equiv \int_0^\infty [1 - (f_\Phi^{\rm bg}/v_\Phi^Q)^2]\,dz$ and $\ell_{\rm tail}(w) \equiv \int_{-\infty}^0 (f_\Phi^{\rm bg}/v_\Phi^Q)^2\,dz$. Even at $w\to 0$, the CFL-side depletion length $\ell_{\rm dep}(0) = 0.7006 \approx 0.99\,\xi_\Phi$ always exceeds the rapidly damped hadronic evanescent tail $\ell_{\rm tail}(0) = 0.1234$, leaving a positive net depletion $\ell_{\rm eff}(0) = 0.5771 \approx 0.82\,\xi_\Phi$ (growing to $\ell_{\rm dep}(1) = 1.0648$, $\ell_{\rm tail}(1) = 0.1107$, $\ell_{\rm eff}(1) = 0.9541$ at $w=1.0$); directly verified in `planar_gl_sheet.py`, where $(1 - C_{\rm GL}/C_{\rm London})\,\lambda_C$ increases monotonically from `0.196` ($g_s=1.5$) to `0.374` ($g_s=0.5$), `0.523` ($g_s=0.1$), and `0.548` ($g_s=0.05$) toward $\ell_{\rm eff}(0) = 0.5771$.

### 3.6 Exact Beltrami Nambu–Goto Compact $3\to 3$ Boojum vs. Planar Sheet

Following CVN's Nambu–Goto setup ([arXiv:1208.5704](https://arxiv.org/abs/1208.5704)), let three non-Abelian vortices bend symmetrically from $y(0)=y_{\rm core}$ to $y(H)=y_{\max} = d_v/\sqrt{3}$ with local core tension $\mathcal{T}_{\rm core}$ and mutual global repulsion $\Delta E_{\rm int}(y) = 4\pi v_{\Phi,\rm eff}^2 \ln(y_{\max}/y)$ (checked via $6\pi v_{\Phi,\rm eff}^2 \ln(L/y) + 2\pi v_{\Phi,\rm eff}^2 \ln(y/\xi)$ minus $y=y_{\max}$). Because the Lagrangian has no explicit $z$-dependence, the Beltrami first integral holds identically with $s(u) \equiv \eta\ln(1/u)$, $u = y/y_{\max}$, $\eta \equiv 4\pi v_{\Phi,\rm eff}^2 / (3\mathcal{T}_{\rm core})$:
$$1 - \frac{1}{\sqrt{1 + y'^2}} = s(u) \implies \Delta E_{\rm booj}^{\rm compact}(d_v) = \alpha_{\rm booj}(\eta)\,\mathcal{T}_{\rm core}\,d_v, \qquad \alpha_{\rm booj}(\eta) = \sqrt{3}\int_{u_{\min}}^{1}\sqrt{s(u)\,[2 - s(u)]}\,du,$$
with $u_{\min} = \max(10^{-8}, e^{-1/\eta})$. Computed in [`boojum_theory.py`](file://boojum_theory.py):

| $\eta$ | $u_{\min}$ | $H / d_v$ | $\alpha_{\rm booj} = E_{\rm booj}^{\rm compact}/(\mathcal{T}_{\rm core} d_v)$ |
| :---: | :---: | :---: | :---: |
| 0.10 | $4.540\times 10^{-5}$ | 2.1995 | 0.6598 |
| 0.20 | $6.738\times 10^{-3}$ | 1.4880 | 0.8811 |
| 0.30 | $3.567\times 10^{-2}$ | 1.1587 | 0.9810 |
| 0.50 | $1.353\times 10^{-1}$ | 0.8174 | 0.9917 |
| 0.80 | $2.865\times 10^{-1}$ | 0.5715 | 0.8754 |
| 1.00 | $3.679\times 10^{-1}$ | 0.4766 | 0.7926 |
| 1.50 | $5.134\times 10^{-1}$ | 0.3371 | 0.6277 |

**Neutron-star scale comparison** ($\mu_q = 450$ MeV, $\Delta = 50$ MeV, $\alpha_s = 0.7$, $g_s = 2.966$, $\xi_{\rm BCS} = 197.3/(\pi\Delta) = 1.26$ fm, $k_{\rm NA} = \mu_q^2/(12\pi) = 5371$ MeV$^2$, $v_{\Phi,\rm eff} = \mu_q/(2\sqrt{2}\pi)$, $\mathcal{T}_{\rm core} \approx 2 k_{\rm NA} = 10743$ MeV$^2$, numerator $4\pi v_{\Phi,\rm eff}^2 = \mu_q^2/(2\pi) = 6 k_{\rm NA} = 32229$ MeV$^2$, giving $\eta_{\rm ns} = \frac{6 k_{\rm NA}}{3(2 k_{\rm NA})} = 1.000$, $\alpha_{\rm booj} = 0.7926$, $H/d_v = 0.4766$):
- Using the **sharp-interface London approximation** $E_{\rm sheet}^{\rm London} = \frac{3\Phi_8^2}{4\pi\lambda_C}\ln(d_v/\xi)$ with the GL self-consistent mass $m_A = g_s v_{\Phi,\rm eff} = 150.2$ MeV ($\lambda_C = 1.31$ fm): $c_{\rm sheet}^{\rm London} = 4\pi v_{\Phi,\rm eff}/g_s = 214.6$ MeV. (Using the weak-coupling QCD CFL Meissner mass $m_M = \sqrt{g_s^2\mu_q^2/(3\pi^2)} = 245.3$ MeV, $\lambda_C = 0.80$ fm gives $c_{\rm sheet}^{\rm London} = (4\pi/g_s^2)m_M = 350.4$ MeV, scaling $E_{\rm sheet}^{\rm London}$ up by $1.63\times$. Because $\lambda_C/\xi_{\rm BCS} \sim 0.6\text{–}1.0$ here is $\mathcal{O}(1)$ rather than $\gg 1$, GL condensate suppression near the interface lowers the true GL sheet prefactor by an $\mathcal{O}(1)$ factor relative to $c_{\rm sheet}^{\rm London}$, preserving the $\ln(d_v/\xi)$ scaling and slightly strengthening the hierarchy over $E_{\rm booj}^{\rm compact}$.)
- For pulsar spin periods $P = 1\text{–}1000$ ms (Feynman–Onsager spacing $d_v = \sqrt{\kappa_{\rm had}/(2\Omega)}$, $\kappa_{\rm had} = \pi\hbar/m_n$):

| $P$ [ms] | $d_v$ [cm] | $d_v$ [fm] | $\ln(d_v/\xi)$ | $E_{\rm sheet}^{\rm London}$ [MeV] ($m_A$) | $E_{\rm booj}^{\rm compact}$ [MeV] | Ratio $E_{\rm booj}^{\rm compact}/E_{\rm sheet}^{\rm London}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1.0 | $3.97\times 10^{-4}$ | $3.97\times 10^9$ | 21.9 | 4693.4 | $1.71\times 10^{11}$ | $3.65\times 10^7$ |
| 10.0 | $1.25\times 10^{-3}$ | $1.25\times 10^{10}$ | 23.0 | 4940.5 | $5.41\times 10^{11}$ | $1.10\times 10^8$ |
| 100.0 | $3.97\times 10^{-3}$ | $3.97\times 10^{10}$ | 24.2 | 5187.5 | $1.71\times 10^{12}$ | $3.30\times 10^8$ |
| 1000.0 | $1.25\times 10^{-2}$ | $1.25\times 10^{11}$ | 25.3 | 5434.5 | $5.41\times 10^{12}$ | $9.96\times 10^8$ |

*(Note: including the local superfluid self-energy log inside $\mathcal{T}_{\rm local}(y) \sim k_{\rm NA}\ln(y/\xi)$ makes $E_{\rm booj}^{\rm compact}$ even larger than this conservative $\mathcal{T}_{\rm core} = 2 k_{\rm NA}$ estimate. Conversely, under `BC-S` with hadronic $\mathbb{Z}_3$ string tension $\sigma_C$, a Steiner tree costs $\sqrt{3}\sigma_C d_v$, which also scales linearly in $d_v$ and loses to $E_{\rm sheet}$ unless lateral flux spreading on the CFL side is dynamically forbidden.)*

---

## 4. Explicit Ginzburg–Landau Models and Numerical Verification

We built and cross-verified three independent C++17 solvers (`g++ -O3 -std=c++17`), all using `OMP_NUM_THREADS=1`:

1. **[`gl_cyl.cpp`](file://gl_cyl.cpp):** 2D cylindrical $(r,z)$ axisymmetric Cartan $SU(3)_C$ ($a_3 = g_s r A_\theta^3$, $a_8 = g_s r A_\theta^8$) + $U(1)_{\rm em}$ ($a_{\rm em} = e r A_\theta^{\rm em}$) + dibaryon $\phi_0$ + optional proton Cooper pair $\phi_p$, minimized via Jacobi-preconditioned L-BFGS with exact analytic gradient of the discrete functional:
   $$F = 2\pi\int_0^R r\,dr \int_{-L_z}^{L_z} dz \left[\frac{\kappa_C(z)}{2g_s^2}\sum_{a=3,8}\frac{(\partial_r a_a)^2+(\partial_z a_a)^2}{r^2} + \frac{1}{2e^2}\frac{(\partial_r a_{\rm em})^2+(\partial_z a_{\rm em})^2}{r^2} + K_\Phi\sum_{c=1}^3\left(|\nabla f_c|^2 + \frac{q_c^2}{r^2}f_c^2\right) + K_0\left(|\nabla f_0|^2 + \frac{n_0^2}{r^2}f_0^2\right) + K_p\left(|\nabla f_p|^2 + \frac{(n_p-2a_{\rm em})^2}{r^2}f_p^2\right) + V\right],$$
   where $q_c = n_c + t^3_c a_3 + t^8_c a_8 + Q_{F,c} a_{\rm em}$, $V = m_\Phi^2(z)S_2 + \lambda_1 S_2^2 + \lambda_2 S_4 + m_0^2(z)f_0^2 + \lambda_0 f_0^4 - 2\epsilon f_0 f_1 f_2 f_3 + m_p^2(z)f_p^2 + \lambda_p f_p^4 + \epsilon_s s(z)(f_1^2+f_2^2) + \epsilon_I s(z)(f_1^2-f_2^2)$, $s(z) = \frac{1}{2}[1+\tanh(z/w)]$, $\kappa_C(z) = \kappa_H + (1-\kappa_H)s(z)$. Default parameters: $K_\Phi=K_0=K_p=1$, $\lambda_1=\lambda_2=\lambda_0=\lambda_p=0.5$, $\epsilon=0.5$, $m_\Phi^2: 1\to -1$, $m_0^2: m_{0,H}^2\to 0.5$ with `--match_rhos 1` setting $\rho_s^H = \rho_s^Q = 0.1021505422$ ($v_\Phi^Q = 0.5080005094$, $v_0^Q = 0.1270001432$, $v_0^H = 0.3196099846$, $m_{0,H}^2 = -0.1021505422$). Note the exact massive-field penetration depths in this normalization ($|D\Phi|^2$ coeff $1$, $\frac{1}{2}B^2$ coeff $1$):
   $$\lambda_C = \frac{1}{g_s v_\Phi^Q} = 1.312335 \quad (e=0, g_s=1.5), \qquad \lambda_M = \frac{1}{g_M\sqrt{4/3}\,v_\Phi^Q} = 1.191392 \quad (e=0.6, g_s=1.5), \qquad \lambda_p = \frac{1}{\sqrt{8}\,e v_p^H} = 0.589256.$$
   Boundary modes: `bc_had=0` (Dirichlet $a_3=a_8=0$ at $z=-L_z$), `bc_had=1` (Neumann $\partial_z a = 0$ at $z=-L_z$ with dielectric $\kappa_H$), `bc_had=2` (strict color exclusion $a_3=a_8=0$ for all $z\le 0$); `bc_cfl=0` (Dirichlet 1D vortex profile at $z=+L_z$), `bc_cfl=2` (exact massless rotated-photon half-space spreader added to $a_{\rm em}, a_8$ at $z=+L_z$).

2. **[`gl_3d.cpp`](file://gl_3d.cpp):** 3D lattice gauge-Higgs GL solver with Cartan $U(1)_3\times U(1)_8$ links (supporting both non-compact $F^2/2$ and compact Wilson $1-\cos F$ plaquettes, `--compact 0/1`), $\Phi_1,\Phi_2,\Phi_3,\phi_0 \in \mathbb{C}$, `bc_had=0/1/2`, and vortex-position pinning (`pin_waist=0/1/2/3`). **Gradient check:** `GRAD_CHECK checked=252 max_rel_err=9.58006e-09`. Discrete Gauss's law $\max|\nabla\cdot\vec{B}| \sim 5.6\times 10^{-17}\text{–}1.3\times 10^{-15}$ on every run. Top/bottom Dirichlet walls fix the 3 vortex centers at equilateral radius $R_v$ ($d_v = \sqrt{3}R_v$) in all unbent-IC (`ic=straight`) and bent-IC (`ic=boojum`) runs so energies share identical boundary conditions.

3. **[`gl_3d_su3.cpp`](file://gl_3d_su3.cpp):** Full non-Abelian 3D $SU(3)_C$ lattice gauge theory ($U_\mu(x) \in SU(3)$ links updated via exact Hermitian matrix exponential `exp_iH`, full $3\times 3$ complex matrix $\Phi(x) \in \mathbb{C}^{3\times 3}$, and $\phi_0(x) \in \mathbb{C}$), optimized by Barzilai–Borwein + Armijo backtracking. **Gradient check:** `SU3_GRAD_CHECK max_rel_err=2.79492e-09`.

### 4.1 2D Cylindrical Results: Color-Flux Sheet, Width, $\kappa_H$, and $1\to 1$ vs. $3\to 1_{\rm Ab}$

#### (a) Logarithmic Pearl Sheet Scaling (`cyl_R_scaling.csv`; $w=1.0, g_s=1.5, L_z=16, N_r=4R, N_z=65$)

Comparing strict exclusion `bc_had=2` against dual-superconductor `bc_had=1, kappa_H=0.001` cancels the bulk superfluid $\int \rho_s(z)\,dz$ term identically:

| $R$ | $\Delta E$ (`bc2`) | $\Delta E$ (`bc1`) | Diff $\Delta E_{2-1}$ | $\Delta E_{g,2-1}$ | $\Delta E_{k,2-1}$ | $\Delta E_{p,2-1}$ | $\Phi_8^{\rm bot}$ (`bc1`) | Slope $d\Delta E_{2-1}/d\ln R$ | Slope $d\Delta E_{g,2-1}/d\ln R$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 8 | 50.4973 | 49.8007 | 0.6967 | 0.1438 | 0.3441 | 0.2087 | $-0.2122$ | — | — |
| 12 | 57.2051 | 56.0759 | 1.1292 | 0.3619 | 0.5536 | 0.2138 | $-0.9686$ | 1.0668 | 0.5379 |
| 16 | 62.4177 | 60.9754 | 1.4422 | 0.5250 | 0.7155 | 0.2017 | $-1.8185$ | 1.0881 | 0.5668 |
| 24 | 70.0244 | 68.1421 | 1.8823 | 0.7544 | 0.9431 | 0.1847 | $-2.8115$ | 1.0852 | 0.5660 |
| 32 | 75.5339 | 73.3391 | 2.1948 | 0.9196 | 1.1044 | 0.1708 | $-3.0984$ | 1.0863 | 0.5739 |
| 48 | 83.2893 | 80.6537 | 2.6356 | 1.1532 | 1.3318 | 0.1507 | $-3.1502$ | 1.0873 | 0.5761 |

All runs converged to `gnorm` $\le 1.1\times 10^{-6}$ (`bc2`) and $\le 3.4\times 10^{-5}$ (`bc1`). The sharp-interface London (strongly type-II) coefficient at $e=0, g_s=1.5$ is $\Phi_8^2/(4\pi\lambda_C) = 1.4186$ (magnetic half $0.7093$), whereas the **exact large-radius planar limit of our GL functional** (Sec. 3.5.1, `planar_gl_sheet.py`) gives **$1.2066$** (magnetic $0.6181$, CFL kinetic $0.4550$, hadronic evanescent tail $0.1334$) even as $w \to 0$, and **$1.0772$** (magnetic $0.5732$, discrete $N_z=65$ value $1.0783$ with magnetic $0.5724$) at $w=1.0$. Thus, of the $24.1\%$ drop from the sharp London value $1.4186$ to the planar GL value $1.0772$ at $w=1.0$, **$14.95\%$ is intrinsic GL condensate suppression near the interface** — gradient energy $K_\Phi(f_\Phi')^2$ holds $f_\Phi^{\rm bg}(0) = 0.5034\,v_\Phi^Q$ even for a discontinuous step $w\to 0$, healing over $\xi_\Phi \approx 0.71$ comparable to $\lambda_C = 1.312$ ($\kappa_{\rm GL} \approx 1.86$) — while broadening the mass profile from $w\to 0$ to $w=1.0$ ($f_\Phi^{\rm bg}(0) = 0.4335\,v_\Phi^Q$) accounts for only the remaining **$10.72\%$** reduction ($1.2066 \to 1.0772$). The measured 2D `gl_cyl` `bc2 - bc1` differential slopes at $w=1.0$ (`1.0852, 1.0863, 1.0873`; magnetic `0.5660, 0.5739, 0.5761`) agree with the exact planar GL prediction `1.0772` (`0.5732`) to within $0.9\%$ (magnetic $0.5\%$), while the small negative potential slope (`-0.0497` at $32\to 48$) cancels against the excess kinetic slope (`0.5608`) by domain-wall stationarity (`0.5608 - 0.0497 = 0.5111` vs. $C_{{\rm kin},+} + C_{{\rm kin},-} = 0.5041$). Direct inspection of the 2D `gl_cyl` interface condensate at mid-radius ($r = 10.125$, $R=16, N_z=129$) confirms $f_\Phi(r, z=0)/v_\Phi^Q = 0.4306$ at $w=1.0$ and $0.4976$ at $w=0.1$, matching the 1D domain-wall values $0.4335$ and $0.5011$ within $0.7\%$.

In the sharp-interface control ($w=0.1$, `cyl_w01_sharp.csv`, $N_z=65$), the total `bc2` slopes (`18.6868` for $12\to 16$, `19.4056` for $16\to 24$, `19.8340` for $24\to 32$) approach the discrete planar GL sum $C_{\rm bar} + C_{\rm sheet}^{\rm GL} = 18.7223 + 1.1947 = 19.9170$ (continuum $19.9589$), NOT $C_{\rm bar} + 1.4186 = 20.141$. Evaluating the local sheet-ring density $r\,dE_{\rm sheet}/dr$ directly on the 2D `gl_cyl` $w=0.1, N_z=65, R=32$ field profile at $r=25.12$ gives `1.1916` (magnetic `0.6129`, kinetic `0.5788`), matching the discrete-$N_z=65$ planar GL value `1.1947` (`0.6137`, `0.5810`) to $0.25\%$. (The unsubtracted raw `dE_gauge` slopes of `cyl_w01_sharp.csv`, `0.7783, 0.6783, 0.8664`, reflect slight $R$-dependent iteration jitter in the 1D top-boundary solver `solve_1d_vortex` affecting the bulk $B_z^2$ core term, which cancels identically in `bc2 - bc1` differences.) Computing the clean `bc2 - bc1` differential at $w=0.1$ on a finer axial grid $N_z=129$ ($\Delta z=0.25$, `cyl_w01_Nz129_diff.csv`, `gnorm` $\le 5.9\times 10^{-7}$ for `bc2`, $\le 3.2\times 10^{-4}$ for `bc1`) directly confirms the exact $w=0.1$ planar GL prediction `1.2031` (continuum `1.2033`; magnetic `0.6168`, continuum `0.6173`) rather than sharp London `1.4186` (`0.7093`):

| $R$ ($w=0.1, N_z=129$) | $\Delta E$ (`bc2`) | $\Delta E$ (`bc1`) | Diff $\Delta E_{2-1}$ | $\Delta E_{g,2-1}$ | Slope $d\Delta E_{2-1}/d\ln R$ | Slope $d\Delta E_{g,2-1}/d\ln R$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 12 | 59.4389 | 58.0920 | 1.3469 | 0.4113 | — | — |
| 16 | 64.8088 | 63.1183 | 1.6905 | 0.5858 | 1.1942 | 0.6066 |
| 24 | 72.6789 | 70.5025 | 2.1764 | 0.8338 | 1.1984 | 0.6116 |
| 32 | 78.3898 | 75.8685 | 2.5212 | 1.0103 | 1.1988 | 0.6137 |

As a further full-2D cross-check across $\kappa_{\rm GL}$ (`cyl_kappa_gl_check.csv`, $w=1.0$, `gnorm` $\le 7.0\times 10^{-6}$), we ran `gl_cyl` `bc2` vs. `bc1` ($\kappa_H=0.001$) at $g_s = 3.0$ ($\kappa_{\rm GL}=0.93$, $L_z=16, N_z=65, R=12\text{–}32$) and $g_s = 0.5$ ($\kappa_{\rm GL}=5.57$, $L_z=24, N_z=97, R=16\text{–}48$). Across all three couplings, the 2D `gl_cyl` differential slopes track the exact 1D planar GL prediction (`planar_gl_sheet.py`) rather than the sharp London approximation $\Phi_8^2/(4\pi\lambda_C)$:

| $g_s$ | $\kappa_{\rm GL}$ | Sharp London (mag half) | Planar GL $w=1$ (mag $C_{\rm gauge}$) | 2D `gl_cyl` `bc2 - bc1` (mag) | Largest-$R$ pair |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 3.0 | 0.93 | 0.7093 (0.3547) | **0.5383** (**0.2478**; disc `0.5414/0.2456`) | **0.5490** (**0.2448**) | $24\to 32$ |
| 1.5 | 1.86 | 1.4186 (0.7093) | **1.0772** (**0.5732**; disc `1.0783/0.5724`) | **1.0873** (**0.5761**) | $32\to 48$ |
| 0.5 | 5.57 | 4.2558 (2.1279) | **3.6111** (**2.0011**; disc `3.6118/2.0012`) | **3.6129** (**1.9994**) | $32\to 48$ |

Field-CSV flux balance for `BDM` at $r=12.125$ (`analytic_summary.json`): `bc2` has `top=-4.8219`, `bot=0.0`, `rad_cfl+rad_had=+4.8351` (balance $+0.0132$, $0.27\%$; the small `rad_had=+0.2907` stems purely from central-FD smearing of the step at $z=0$); `bc1` has `top=-4.8219`, `bot=-1.5821`, `rad_had=+3.2284`, `rad_cfl=+0.0239` (flux passes straight through the interface and spreads softly inside $z<0$).

#### (b) Interface Half-Width $w$ and Hadronic Dielectric $\kappa_H$ Scans (`cyl_suites.csv`; $R=16, L_z=16, g_s=1.5, 64\times 65$)

| $w$ | $\Delta E$ (`bc2`) | $\Delta E$ (`bc1`, $\kappa_H=10^{-3}$) | $\Delta E_{2-1}$ | $\Phi_8^{\rm bot}$ (`bc1`) | $\Phi_M^{\rm sheet}$ (`bc1`) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.25 | 64.5811 | 62.9241 | 1.6569 | $-1.4221$ | 3.4146 |
| 0.50 | 64.0303 | 62.4369 | 1.5934 | $-1.5857$ | 3.2510 |
| 1.00 | 62.4177 | 60.9754 | 1.4422 | $-1.8185$ | 3.0181 |
| 2.00 | 58.6336 | 57.4265 | 1.2070 | $-2.5501$ | 2.2865 |
| 4.00 | 50.6599 | 49.7074 | 0.9525 | $-3.0280$ | 1.8087 |

Varying $\kappa_H$ from $10^{-4}$ to $50$ (`bc_had=1, w=1.0, R=16`) smoothly interpolates from `BC-N` toward `BC-D`: $\Delta E$ rises monotonically $60.9747 \to 60.9754 \to 60.9809 \to 61.0282 \to 61.1852 \to 61.3354 \to 62.0156 \to 63.7358$ (for $\kappa_H = 10^{-4}, 10^{-3}, 10^{-2}, 0.1, 0.5, 1, 5, 50$), while $|\Phi_8^{\rm bot}|$ drops monotonically $2.1318 \to 1.8185 \to 1.5192 \to 1.2206 \to 0.9666 \to 0.8311 \to 0.4862 \to 0.1454$ and $\Phi_M^{\rm sheet}$ grows $2.7049 \to 4.6912$ (`gnorm` $\le 2.1\times 10^{-4}$).

#### (c) Coupling $g_s$ Scan: $1\to 1$ vs. $3\to 1_{\rm Ab}$ (`cyl_suites.csv`, `boojum_theory.py`)

| $g_s$ | $\Delta E(1\to 1)$ | $3\Delta E(1\to 1)$ | $\Delta E(3\to 1_{\rm Ab})$ | Ratio (2D $R=16$) | Ratio (1D `solve_bvp` $R=30$) | $\Phi_8^{\rm top}$ | Exact $-4\pi/(\sqrt{3}g_s)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.5 | 72.4730 | 217.4189 | 299.3419 | 1.3768 | 1.7100 | $-13.64269$ | $-14.51039$ |
| 1.0 | 65.5288 | 196.5864 | 299.3419 | 1.5227 | 1.9315 | $-7.24534$ | $-7.25520$ |
| 1.5 | 62.4177 | 187.2530 | 299.3419 | 1.5986 | 2.0422 | $-4.83667$ | $-4.83680$ |
| 2.0 | 60.6824 | 182.0472 | 299.3419 | 1.6443 | 2.1079 | $-3.62758$ | $-3.62760$ |
| 3.0 | 58.8576 | 176.5728 | 299.3419 | 1.6953 | 2.1806 | $-2.41839$ | $-2.41840$ |
| 4.0 | 57.9431 | 173.8294 | 299.3419 | 1.7220 | 2.2187 | $-1.81380$ | $-1.81380$ |

*(At $g_s=0.5$, $\lambda_C = 2.62$ in `gl_cyl` so $R=16$ retains a $6\%$ finite-radius screening tail in $\Phi_8^{\rm top}$; in the 1D `solve_bvp` ODE at $R=30$, `T_NA` converges to $3.47456$ across `Nr=300, 600, 1200`, `T_NA(R) - (2\pi/3)K_\Phi v_\Phi^2\ln R` is constant at `1.1285` across $R=15\text{–}60$, $\Phi_8$ matches exact to 5 digits for $g_s \ge 1.0$, and ratio reaches $2.2559$ at $g_s=6.0$, $\kappa_{\rm GL}=0.47$. All `3->1_Ab` runs had `gnorm = 1.58e-3` at 6000 iters; `1->1` had `gnorm` $\le 6.6\times 10^{-7}$.)*

### 4.2 Electromagnetism and Proton Flux-Tube Matching (`cyl_proton_em.csv`, `proton_P1_flux_balance.csv`)

With dynamical protons (`use_p=1, mp2_H=-1.0, mp2_Q=2.0, bc_had=2, bc_cfl=2, w=0.5, gs=1.5, e=0.6`):

| $R$ | `P1` ($n_p=-1$) $\Delta E$ | `P1` $\Phi_M^{\rm sheet}$ | `P2a` aligned (`BDM+2p`, $n_p=-2$) | `P2a` $\Phi_M^{\rm sheet}$ | `P2b` anti (`BDM-2p`, $n_p=+2$) | `P2b` $\Phi_M^{\rm sheet}$ | `P2b - P2a` | `BDM` only ($n_p=0$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 12 | 89.2308 | $-2.19553$ | 231.1043 | $-0.01556$ | 235.4030 | $+8.76709$ | $+4.2988$ | 58.0087 |
| 16 | 89.3217 | $-2.19553$ | 236.2360 | $-0.00773$ | 241.5744 | $+8.77394$ | $+5.3384$ | 63.2744 |
| 24 | 89.4310 | $-2.19552$ | 243.7393 | $-0.00162$ | 250.5560 | $+8.78112$ | $+6.8168$ | 71.0093 |
| 32 | 89.4988 | $-2.19549$ | 249.1101 | $+0.00376$ | 256.9803 | $+8.78072$ | $+7.8701$ | 76.5660 |

*(Convergence caveat: `P1` and `BDM` converged to `gnorm` $\le 9.2\times 10^{-5}$; `P2a`/`P2b` stopped at 6000 iters with `gnorm = 8.4e-4` to `4.9e-3`.)*

Key quantitative checks:
- **Exact cancellation in `P2a`, `P3`, and realistic couplings:** `P2a` cancels $\Phi_M^{\rm sheet} \to 0$ (`-0.016 -> -0.0077 -> -0.0016 -> +0.0038`), while `P2b - P2a` grows logarithmically with slope `3.614` ($12\to 16$), `3.646` ($16\to 24$), `3.662` ($24\to 32$) at 6000 iterations. Tightening convergence to 20,000 iterations (`cyl_proton_20k.csv`, `gnorm` $\le 3.9\times 10^{-4}$ across $R=12\text{–}32$; `P2a` $=231.0908, 236.1868, 243.5957, 248.8784$ and `P2b` $=235.3987, 241.5555, 250.4867, 256.8584$, shifting energies by $\le 0.09\%$) brings the `P2b - P2a` slopes up monotonically to **`3.6875`** ($12\to 16$), **`3.7545`** ($16\to 24$), and **`3.7850`** ($24\to 32$). As in Sec. 4.1(a), the exact coupled EM+proton 1D planar GL calculation (`planar_gl_sheet.py`, `e=0.6, gs=1.5`) shows that suppressing both $f_\Phi(z)$ and $f_p(z)$ near $z=0$ reduces the two-sided sharp-interface London approximation (`P1 = 0.2962`, `P2b - P2a = 16 * 0.2962 = 4.7393`) to `P1 = 0.2527`, `P2b - P2a = 4.0439` ($85.3\%$) even as $w \to 0$, and to `P1 = 0.2402`, `P2a = 0` identically, `P2b - P2a = 3.8427` ($81.1\%$, discrete $N_z=65$ value `3.8446`) at $w=0.5$ — matching both the `gl_cyl` `P1` slope (`0.2355` at $24\to 32$, within $2\%$) and the tightly converged `P2b - P2a` slope (`3.7850` at $24\to 32$, within $1.5\%$). Likewise, for `P3` (`CP1+ + 1p`, $R=16, e=0.6, g_s=1.5$): aligned $n_p=+1$ gives $\Phi_M^{\rm sheet}=+0.0031, \Delta E=152.4692$ vs. anti-aligned $n_p=-1$ $\Phi_M^{\rm sheet}=-4.3874, \Delta E=153.8494$ ($+1.3802$, `gnorm` $\le 4.0\times 10^{-5}$). At realistic $e=0.302822, g_s=2.0, R=16$: aligned `BDM+2p` gives $\Phi_M^{\rm sheet}=-0.0059, \Delta E=318.1582$ vs. anti-aligned $\Phi_M^{\rm sheet}=+7.1395, \Delta E=321.8312$ ($+3.6730$; `gnorm` $=4.4\times 10^{-3}, 3.6\times 10^{-3}$), and pure proton `P1` gives $\Delta E=119.5122$, $\Phi_M^{\rm sheet}=-1.7866$, inducing $\Phi_8^{\rm top}=+0.5106$ (`gnorm` $=5.7\times 10^{-5}$).
- **Direct check of `P1` field dump (`w=0.25`, `proton_P1_flux_balance.csv`, `analytic_summary.json`):** Exact $A_M$ penetration depth $\lambda_M = 1.1914$ vs. fitted $1.2155$ ($2.0\%$); median relative error on $r\in[6,14], z\in[2,12]$ against the exact closed-form half-space London/Maxwell formula (Sec. 3.5, zero shift $z_0=0$) is **$5.04\%$** for $B_r^M$ (`1.009, 1.027, 1.025` ratio at $z=2.0, r=9.12\text{–}13.88$), **$6.60\%$** for vector $\vec{B}_M$, and **$20.45\%$** for vector $\vec{B}_{\tilde{A}}$ (affected by both two-sided proton-SC penetration $\lambda_p=0.589$ into $z<0$ — e.g. at $(10.125, 10.0)$, $B_r^{\tilde{A}} = -0.00195$ vs. 1-sided $-0.00266$ — and outer-wall Neumann $B_z(R,z)=0$ suppression — e.g. at $(12.125, 8.0)$, $B_z^{\tilde{A}} = -0.00124$ vs. 1-sided $-0.00197$). As a BC-consistency check (not an independent test, since `bc_cfl=2` pins the top Dirichlet wall to that exact formula), top-wall $\Phi_{\tilde{A}}(r=12.125, z=16) = -0.964943249256$ agrees with $-0.964943249297$ to $4\times 10^{-11}$. At $r=13.875$: $f_M(z>0)+f_M(z<0) = -1.7899 - 0.4056 = -2.1955$ vs. $f_M^{\rm bot} = -2.1739$ (balance $-0.0216$, $1.0\%$); $f_{\tilde{A}}(z>0)+f_{\tilde{A}}(z<0)+f_{\tilde{A}}^{\rm top} = -2.9627 - 0.6286 - 1.1621 = -4.7534$ vs. $f_{\tilde{A}}^{\rm bot} = -4.7067$ (balance $-0.0466$, $1.0\%$). `P1` slopes $d\Delta E/d\ln R = 0.3161$ ($12\to 16$), `0.2697` ($16\to 24$), `0.2355` ($24\to 32$) approach the exact planar GL value `0.2402` at $w=0.5$ from above because of the decaying $\sim \Phi_{\tilde{A}}^2/(4\pi R)$ massless tail (below the two-sided sharp London value `0.2962`).

### 4.3 $SU(3)_F$ Breaking and EM Vortex Splitting (`cyl_suites.csv`; $R=16, L_z=16, w=1.0, g_s=1.5$)

| $(e, \epsilon_s, \epsilon_I)$ | $\Delta E(\text{BDM})$ | $\Delta E(\mathbb{C}P^1_+)$ | $\Delta E(\mathbb{C}P^1_-)$ | Ordering |
| :---: | :---: | :---: | :---: | :---: |
| $(0, 0, 0)$ | 62.4177 | 62.4177 | 62.4173 | exact 3-fold degenerate |
| $(0.302822, 0, 0)$ | 62.2453 | 62.4656 | 62.4669 | `BDM < CP1+ ≈ CP1-` |
| $(0.6, 0, 0)$ | 61.4588 | 62.1793 | 62.1791 | `BDM < CP1+ ≈ CP1-` |
| $(0, 0.25, 0)$ | 33.6378 | 33.6378 | 66.0624 | `BDM = CP1+ < CP1-` |
| $(0.302822, 0.25, 0)$ | 33.8736 | 33.9326 | 65.9586 | `BDM < CP1+ < CP1-` |
| $(0.302822, 0.25, 0.08)$ | 22.6466 | 41.4392 | 63.3931 | `BDM < CP1+ < CP1-` |

**Exact flavor-broken net color-flux theorem:** When $v_1 = v_2 = v < v_3$ ($\epsilon_s = 0.25, e = 0, g_s = 1.5$: $v = 0.367508$, $v_3 = 0.607815$), minimizing the asymptotic kinetic energy $\sum_c v_c^2 (n_c + t_c^3 a_3 + t_c^8 a_8)^2$ summed over all 3 vortices ($\sum n_c = 1$) yields
$$\Phi_8^{\rm tot} = \frac{2\pi}{g_s}\frac{\sqrt{3}(v_3^2 - v^2)}{v^2 + 2v_3^2} = 1.945732, \qquad \Phi_3^{\rm tot} = \sqrt{3}\,\Phi_8^{\rm tot} = 3.370107.$$
Our `gl_cyl` sum matches to **$0.087\%$**: $\Phi_8^{\rm tot} = 1.947417$, $\Phi_3^{\rm tot} = 3.373028$, ratio `1.732052` vs. $\sqrt{3} = 1.732051$. Even a coincident $(1,1,1)$ Abelian vortex lowers its superfluid kinetic energy from $2v^2 + v_3^2$ to $9v^2v_3^2/(v^2+2v_3^2)$ ($-19.6\%$ at $\epsilon_s=0.25$) by spontaneously generating this color flux.

### 4.4 3D Cartan Lattice Gauge-Higgs Results (`gl3d_summary.csv`, `dbg_*_profile.csv`, `rel_boojum_29_profile.csv`, `pin3_*_profile.csv`)

1. **Direct observation of the planar sheet (`bc_had=2`) vs. bulk escape (`bc_had=1, kappa_H=0.01`) vs. Maxwell half-space (`bc_had=0`):**
   - On $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$:
     - `bc_had=2` (`ic=straight`, $E=-990.3815$): $E_g^{\rm had}=0$, huge interfacial radial spike at $z=0$ ($|B_r^8|_{\rm abs}=25.91$, $E_{g,z}=0.857$ in converged `dbg_str_profile.csv`, matching `rel_boojum_29_profile.csv` to $0.01\%$) and $z=+0.7$ ($|B_r^8|_{\rm abs}=17.40$, $|B_z^8|_{\rm abs}=4.68$), total $|B_r^8|_{\rm iface}=43.315$ vs. $|B_z^8|_{\rm iface}=4.683$.
     - `bc_had=1, kappa_H=0.01` (`ic=straight`, $E=-993.1512$): NO interface spike ($|B_r^8|_{\rm abs}=3.12$, $E_{g,z}=0.096$ at $z=0$ in `dbg_bcn_profile.csv`); $|B_z^8|_{\rm iface}=18.103$ crosses $z=0$ smoothly and flares softly at $z=-3.5$ ($|B_r^8|_{\rm abs}=12.76$, $E_{g,z}=0.00288$; $E_g^{\rm had}=0.0554$).
     - `bc_had=0` (`ic=straight`, $E=-992.43912$, released `boojum` `pin_waist=0`, $E=-992.43912$, `boojum pin_waist=2`, $E=-990.4296$): intermediate Maxwell half-space ($E_g^{\rm had}=0.4619$, $|B_z^8|_{\rm iface}=15.032$, $|B_r^8|_{\rm iface}=13.992$).
   - *(Outward bowing in the finite Dirichlet box:* Because the top and bottom Dirichlet walls pin the three same-sign vortices at equilateral radius $R_v = 3.0$, mutual $1/r$ global $U(1)_B$ superfluid repulsion bows the unconstrained interior outward rather than keeping the vortex lines straight. In the main $29\times 29\times 25$, `bc_had=2`, $R_v = 3.0$ run (`dbg_str_profile.csv` and `rel_boojum_29_profile.csv`), the dibaryon vortex mean radius $r_{\phi_0}(z)$ bows symmetrically from `3.06` at $z = \pm 8.4$ out to `6.07` across $z \in [-1.4, +3.5]$ (matching the CFL diquark vortex radii $r_1 = 5.96$, $r_2 = r_3 = 6.12$ at $z = 0$ before returning to $r_1 = 3.17$ at $z = +7.7$). This bowing is a converged bulk equilibrium between mutual $1/r$ repulsion over height $2L_z$ and line tension anchored at $R_v$ — not a side-wall artifact: `r1_mid` saturates at `5.96` across lateral box sizes $L_{xy} = 19.6, 23.8, 28.0$ ($N_{xy}=29, 35, 41$) and stays `5.63–5.96` across lattice spacings $a = 0.45\text{–}0.90$; moreover, a single-vortex control (`ic=single_c1`, zero mutual repulsion) stays completely straight (`r1 = 0.495` on every slice), and halving the box height to $N_z = 13$ ($L_z = 4.2$) cuts the bowing down to $r_1 = 3.87$, $r_{\phi_0} = 4.56$ (matching both `ic=straight` and released `boojum`, $E = -368.06058$ vs. $-368.06060$, consistent with the 1D Euler–Lagrange bowing ODE $3\mathcal{T} r''(1+r'^2)^{-3/2} = -12\pi\rho_s/r$). Consistent with superfluid repulsion versus weak inward pull from the color-flux sheet, removing the sheet (`bc_had=1, kappa_H=0.01`, `dbg_bcn_profile.csv`) bows the vortices slightly *further* outward ($r_1 = 6.66$ at $z=0$, $r_{\phi_0} = 6.48$ at $z=+0.7$), while strengthening the sheet (`gs=0.4`, `bc_had=2`) pulls them slightly inward to $r_1 = 4.56$ — still bowed well outside $R_v = 3.0$.)

2. **Released bent initial-state relaxation tests (`pin_waist=0`, archived in `gl3d_summary.csv`, `dbg_str_profile.csv`, and `rel_boojum_29_profile.csv`):**
   Starting from a bent `boojum` (three vortices pinched to $(0,0)$ at $z=0$ over height $L_{\rm bend}$) or `abelian` initial state with all interior sites free (`pin_waist=0`, `gnorm` $\le 1.0\times 10^{-4}$ for all symmetric runs and $1.16\times 10^{-4}$ for $\epsilon_s = 0.25$, $\max|\nabla\cdot\vec{B}| \le 2.9\times 10^{-16}$), every tested configuration relaxed completely to the **same unpinched, outwardly bowed $1\to 1$ vortex state** reached from the corresponding unbent (`ic=straight`) initial condition, with identical vortex positions `(r1_mid, r1_z15, r1_z35, r1_ztop)` (and in the flagship $29\times 29\times 25$ profile dump, identical `r1, r2, r3, r_phi0` on all 24 $z$-slices) and matching energy:

| Grid & parameters | Released IC (`pin_waist=0`) | $E_{\rm released}$ | $E_{\rm unbent\text{-}IC}$ | $E_{\rm rel} - E_{\rm unbent}$ | Final bowed `r1` (`mid, 1.5, 3.5, top`) |
| --- | --- | :---: | :---: | :---: | :---: |
| $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc2`, `compact=0` | `boojum` ($L_{\rm bend}=6$) | $-990.38140$ | $-990.38145$ | $+5.3\times 10^{-5}$ | `5.96, 5.96, 5.26, 3.87` (identical) |
| $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc2`, `compact=0` | `boojum` ($L_{\rm bend}=2$) | $-990.38141$ | $-990.38145$ | $+4.1\times 10^{-5}$ | `5.96, 5.96, 5.26, 3.87` (identical) |
| $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc2`, `compact=1` | `boojum` ($L_{\rm bend}=6$) | $-990.38534$ | $-990.38539$ | $+5.5\times 10^{-5}$ | `5.96, 5.96, 5.26, 3.87` (identical) |
| $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc1` ($\kappa_H=0.01$) | `boojum` ($L_{\rm bend}=6$) | $-993.15015$ | $-993.15118$ | $+1.0\times 10^{-3}$ | `6.66, 5.96, 5.96, 3.87` (identical) |
| $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc0` (Maxwell) | `boojum` ($L_{\rm bend}=6$) | $-992.43912$ | $-992.43912$ | $-5.3\times 10^{-6}$ | `5.96, 5.96, 5.96, 3.87` (identical) |
| $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc2`, $\epsilon_s=0.25$ | `boojum` ($L_{\rm bend}=6$) | $-722.40684$ | $-722.40686$ | $+2.2\times 10^{-5}$ | `5.26, 5.96, 5.26, 3.87` (identical) |
| $35\times 35\times 25$, $a=0.7$, $w=0.35$, $g_s=1.5$, $R_v=3.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-1549.92800$ | $-1549.92805$ | $+5.7\times 10^{-5}$ | `5.96, 5.96, 5.96, 3.87` (identical) |
| $35\times 35\times 25$, $a=0.7$, $w=0.35$, $g_s=1.5$, $R_v=3.0$, `bc2` | `abelian` ($L_{\rm bend}=6$) | $-1549.92799$ | $-1549.92805$ | $+6.0\times 10^{-5}$ | `5.96, 5.96, 5.96, 3.87` (identical) |
| $35\times 35\times 25$, $a=0.7$, $w=0.35$, $g_s=1.5$, $R_v=2.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-1542.63592$ | $-1542.63595$ | $+3.3\times 10^{-5}$ | `5.96, 5.96, 5.26, 3.17` (identical) |
| $35\times 35\times 25$, $a=0.7$, $w=0.35$, $g_s=1.5$, $R_v=4.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-1556.71425$ | $-1556.71433$ | $+8.1\times 10^{-5}$ | `6.66, 6.66, 6.66, 4.56` (identical) |
| $35\times 35\times 25$, $a=0.7$, $w=0.35$, $g_s=1.5$, $R_v=5.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-1562.96376$ | $-1562.96378$ | $+2.4\times 10^{-5}$ | `7.36, 7.36, 7.36, 5.96` (identical) |
| $29\times 29\times 25$, $a=0.7$, $w=0.35$, $g_s=0.4$, $R_v=3.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-986.32270$ | $-986.32273$ | $+2.6\times 10^{-5}$ | `4.56, 4.56, 4.56, 3.87` (identical) |
| $23\times 23\times 19$, $a=0.9$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-1004.09542$ | $-1004.09542$ | $<10^{-6}$ | `5.87, 5.87, 5.87, 4.07` (identical) |
| $37\times 37\times 31$, $a=0.55$, $w=1.0$, $g_s=1.5$, $R_v=3.0$, `bc2` | `boojum` ($L_{\rm bend}=6$) | $-966.13829$ | $-966.13817$ | $-1.1\times 10^{-4}$ | `5.78, 5.78, 5.78, 3.59` (identical) |

   *(Tightening `gtol` to $10^{-5}$ on the flagship $29\times 29\times 25$, `bc_had=2` pair lowers the unbent-IC vs. released `boojum` difference from $+5.3\times 10^{-5}$ to $+1.0\times 10^{-7}$ — $E = -990.3817049$ vs. $-990.3817048$ — with identical bowed radii `5.96, 5.96, 5.26, 3.87`. Under `bc1, kappa_H=0.01`, tightening `gtol` to $10^{-5}$ lowers the released `boojum` energy further to $-993.15483$, confirming the $+1.0\times 10^{-3}$ offset at `gtol=1e-4` reflects only the flat hadronic $\kappa_H$ stopping tolerance. At $37\times 37\times 31$, the slight $-1.1\times 10^{-4}$ shift reflects the unbent-IC `ic=straight` run stopping at `max_iter=1500, gnorm=1.14e-4` vs. released `boojum` converging to `gnorm=9.98e-5` at `iters=1792`.)*

   Tracing the deterministic L-BFGS relaxation trajectory of the flagship released `boojum` run (`29x29x25, a=0.7, w=1.0, gs=1.5, bc_had=2, Rv=3.0`, archived in `gl3d_unzip_trajectory.csv`) confirms that the initial state genuinely begins pinched at the origin (`r1_mid = 0.495 = a/sqrt(2)`, central plaquette around $(0,0)$, with $\phi_0(0,0,0) = \Phi_1(0,0,0) = 0$ and no bypass antivortex) and unzips continuously outward with zero energy barrier as the planar color-flux sheet builds up:

| `iter` | $E$ | $E_g^{\rm iface}$ | $|B_r^8|_{\rm iface}$ | `r1_mid` | `r1_z15` | `r1_z35` | `gnorm` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | $-708.0004$ | 0.3521 | 4.855 | 0.495 | 0.495 | 1.107 | — |
| 15 | $-958.8701$ | 0.4082 | 11.491 | 0.495 | 0.495 | 1.785 | $8.80\times 10^{-2}$ |
| 30 | $-970.5582$ | 0.5889 | 15.708 | 1.107 | 1.107 | 1.785 | $6.49\times 10^{-2}$ |
| 60 | $-978.3414$ | 1.0166 | 21.734 | 1.785 | 1.785 | 2.475 | $4.95\times 10^{-2}$ |
| 120 | $-984.1796$ | 1.5398 | 27.721 | 2.475 | 3.169 | 3.169 | $2.94\times 10^{-2}$ |
| 250 | $-988.3352$ | 1.6896 | 31.554 | 3.866 | 4.563 | 4.563 | $1.28\times 10^{-2}$ |
| 500 | $-990.0910$ | 1.6837 | 38.466 | 5.262 | 5.262 | 5.262 | $3.90\times 10^{-3}$ |
| 1388 | $-990.3814$ | 1.7722 | 43.309 | 5.960 | 5.960 | 5.262 | $9.99\times 10^{-5}$ |

   Even after local core/amplitude relaxation at `iter=15` ($E = -958.87$, still pinched at `r1_mid = 0.495` with weak sheet $E_g^{\rm iface}=0.41$), separating the vortices outward raises the interfacial magnetic sheet energy $E_g^{\rm iface}: 0.41 \to 1.77$ ($|B_r^8|_{\rm iface}: 11.5 \to 43.3$) while lowering total energy monotonically by $-31.51$ down to the same unpinched, outwardly bowed planar-sheet minimum (`r1_mid = 5.960`) reached from the unbent (`ic=straight`) initial state.

3. **Forced $3\times 3$ patch waist scans and $R_v$ scaling (`pin_waist=3` on $z=+a$, $w=0.35, g_s=1.5$, `gnorm` $\le 1.4\times 10^{-4}$):**

   *Important diagnostic finding:* Inspecting the $y=0$ slice output of `gl_3d --pin_waist 3 --pin_r 0` reveals that `pin_waist=3, pin_r=0` does **not** pinch the three vortices together into a continuum compact $3\to 3$ boojum. On the locked slice $z=+0.7$ (`Phi1(x=0)=0.0000`, `Phi1(x=±0.7)=0.3248`), $|\Phi_1|$ immediately drops back to **`0.0805` at $x=+1.4$** (a canceling antivortex just outside the $3\times 3$ patch), recovers to `0.2311` at $x=+2.8$, while the actual unpinched (outwardly bowed) vortex sits unmoved at **`x=+5.6`** (`Phi1 = 0.0095, 0.0171, 0.0223, 0.0210, 0.0209` across $z = -0.7, 0.0, +0.7, +1.4, +2.1$; and `r_phi0 = 6.07` across $z = 0, +0.7$ in `pin3_r0_profile.csv`). Consequently, the `pin_waist=3` table below measures the energy of a **forced $3\times 3$ vortex–antivortex bypass patch of width $2a$** at $z=+a$ (NOT a compact $3\to 3$ boojum pinch energy); what the 3D simulations actually establish against compact boojums is that released bent `boojum` (and `abelian`) initial states relaxed to the same unpinched, outwardly bowed $1\to 1$ state as the unbent-IC (`ic=straight`) runs in all runs performed (item 2 above and Sec. 4.5), alongside the $3\to 1_{\rm Ab}$ gap below and the Nambu–Goto scaling comparison (Sec. 3.6).

| $R_v$ | $d_v$ | $E_{\rm st}$ (`ic=straight`) | $E(r_{\rm pin}=0) - E_{\rm st}$ | $E(r_{\rm pin}=R_v) - E_{\rm st}$ | $E(r_{\rm pin}=0) - E(r_{\rm pin}=R_v)$ | $E_{\rm abelian} - E_{\rm st}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.0 | 3.464 | $-1542.6359$ | $+9.7580$ | $+5.8896$ | $+3.8684$ | $+9.2949$ |
| 3.0 | 5.196 | $-1549.9281$ | $+10.0004$ | $+6.0387$ | $+3.9616$ | $+9.3860$ |
| 4.0 | 6.928 | $-1556.7143$ | $+10.2213$ | $+5.5427$ | $+4.6785$ | $+9.4558$ |
| 5.0 | 8.660 | $-1562.9638$ | $+10.4075$ | $+4.6176$ | $+5.7898$ | $+9.5058$ |

   (`Nx=Ny=35, Nz=25, a=0.7, bc_had=2`.) Every forced $3\times 3$ patch at $r_{\rm pin}=0$ sits strictly higher than both the unbent-IC relaxed state (`+9.76` to `+10.41`) and the patch placed at $r_{\rm pin}=R_v$ (`+3.87` to `+5.79`), and `abelian` sits $+9.29$ to $+9.51$ above the unbent-IC relaxed state. Under `bc_had=1, kappa_H=0.01` (`29x29x25, a=0.7, w=0.35, Rv=3.0`, tightly converged to `gnorm` $\le 9.99\times 10^{-5}$): $E(r_{\rm pin}=0)=-1024.3545$, $E(1.5)=-1028.8656$, $E(3.0)=-1029.0909$ (minimum at $r_{\rm pin}=R_v$), $E(4.5)=-1028.8732$, giving $E(0)-E(3.0)=+4.7364$ (symmetric around $R_v=3.0$). Under `bc_had=2` (`29x29x25, w=0.35, Rv=3.0`, archived in `gl3d_summary.csv`), `gs=1.5` gives $E(0)-E(3.0)=+4.1293$ ($E(0)-E(4.5)=+6.2179$) and `gs=0.4` gives $+4.9910$ ($+5.8134$); the earlier `pin_waist=2` $g_s$-scan (`gs=0.4, 0.75, 1.5, 3.0`) also decreases monotonically: $E(0)-E(R_v) = 1.5233, 1.3650, 1.0511, 0.7839$.

4. **Compact Wilson gauge action check (`compact=1` vs. `compact=0`, $29\times 29\times 25, a=0.7, w=1.0, g_s=1.5, R_v=3.0$):**
   `compact=1` gives $E_{\rm st}=-990.3854$ (`ic=straight`), released `boojum` (`pin_waist=0`) $-990.3853$ ($+5.5\times 10^{-5}$, relaxing to the same bowed $1\to 1$ state with identical `r1_mid = 5.96`), and pinned bypass patch (`pin_waist=3`) $-983.3613$ ($\Delta E = +7.0241$), versus `compact=0` $E_{\rm st}=-990.3815$, released `boojum` $-990.3814$, and `pin_waist=3` $-983.3566$ ($\Delta E = +7.0248$) — matching to **$0.0004\%$** with $\max|\nabla\cdot\vec{B}| \le 2.5\times 10^{-16}$ (no spurious lattice monopoles).

### 4.5 Full Non-Abelian 3D $SU(3)_C$ Stability Check (`su3_check.json`, `su3_*_profile.csv`)

On $21\times 21\times 17$, $a=0.8$, $g_s=1.5$ (`bc_had=2` and dual-superconductor `bc_had=1, kappa_H=0.01`) and $g_s=0.6$ (stronger color-magnetic coupling, $3.2\times$ higher $E_g$), and on a larger/finer $25\times 25\times 21$, $a=0.7$, $g_s=1.5$ grid ($R_v=2.5$; converged to `gnorm` $\le 1.0\times 10^{-4}$ under `bc_had=2` and $\le 2.1\times 10^{-4}$ at `iters=1000` under `bc_had=1`), we also measure gauge-invariant mid-height vortex radii via covariant flavor-column plaquette winding (`r1_mid`) and gauge-singlet dibaryon vorticity (`r0_mid`):

| Grid, $a$, $g_s$, BC | Initial condition | `pin_waist` | `noise` | $E_0$ | $E_{\rm final}$ | $E_g$ | $E_k$ | $E_p$ | $\|\Phi_{\rm off}\|_F^2$ | Final bowed `r1_mid / r0_mid` | `gnorm` | iters |
| --- | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $21\times 21\times 17, 0.8, 1.5$, `bc2` | `straight` | 0 | 0.00 | $-313.8312$ | $-453.65229$ | 4.82958 | 153.61743 | $-612.09931$ | 0.0000 | `4.42 / 4.95` | $9.98\times 10^{-5}$ | 323 |
| $21\times 21\times 17, 0.8, 1.5$, `bc2` | `straight` | 0 | 0.05 | $-149.9730$ | $-453.65228$ | 4.82952 | 153.61752 | $-612.09932$ | 0.6351 | `4.42 / 4.95` | $9.99\times 10^{-5}$ | 328 |
| $21\times 21\times 17, 0.8, 1.5$, `bc2` | `boojum` | 1 | 0.05 | $-124.0802$ | $-453.17966$ | 4.80777 | 154.08432 | $-612.07176$ | 0.6329 | `4.42 / 3.85` | $9.98\times 10^{-5}$ | 397 |
| $21\times 21\times 17, 0.8, 1.5$, `bc2` | `boojum` | 0 | 0.05 | $-123.9802$ | $-453.65227$ | 4.83011 | 153.61688 | $-612.09926$ | 0.6415 | `4.42 / 4.95` | $9.87\times 10^{-5}$ | 390 |
| $21\times 21\times 17, 0.8, 1.5$, `bc2` | `boojum` ($L_{\rm bend}=2$) | 0 | 0.05 | $-134.7683$ | $-453.65228$ | 4.82989 | 153.61712 | $-612.09929$ | 0.6371 | `4.42 / 4.95` | $1.00\times 10^{-4}$ | 370 |
| $21\times 21\times 17, 0.8, 1.5$, `bc2` | `boojum` (15% noise) | 0 | 0.15 | $+1181.0953$ | $-453.65207$ | 4.83023 | 153.61697 | $-612.09927$ | 5.8126 | `4.42 / 4.95` | $9.75\times 10^{-5}$ | 392 |
| $21\times 21\times 17, 0.8, 1.5$, `bc1` | `straight` ($\kappa_H=0.01$) | 0 | 0.05 | $-144.4727$ | $-455.79612$ | 4.40537 | 152.12967 | $-612.33116$ | 0.7242 | `5.22 / 4.95` | $2.01\times 10^{-4}$ | 1000 |
| $21\times 21\times 17, 0.8, 1.5$, `bc1` | `boojum` ($\kappa_H=0.01$) | 0 | 0.05 | $-117.2857$ | $-455.79563$ | 4.40559 | 152.13018 | $-612.33141$ | 0.7278 | `5.22 / 4.95` | $2.12\times 10^{-4}$ | 1000 |
| $21\times 21\times 17, 0.8, 0.6$, `bc2` | `straight` | 0 | 0.05 | $+236.1143$ | $-437.68938$ | 15.54584 | 157.49924 | $-610.73447$ | 0.6991 | `3.62 / 4.51` | $9.97\times 10^{-5}$ | 298 |
| $21\times 21\times 17, 0.8, 0.6$, `bc2` | `boojum` | 0 | 0.05 | $+232.3635$ | $-437.68938$ | 15.54558 | 157.49950 | $-610.73446$ | 0.7007 | `3.62 / 4.51` | $9.98\times 10^{-5}$ | 351 |
| $25\times 25\times 21, 0.7, 1.5$, `bc2` | `straight` | 0 | 0.05 | $-81.3441$ | $-557.86843$ | 5.20718 | 165.08213 | $-728.15773$ | 1.3137 | `4.56 / 4.97` | $9.81\times 10^{-5}$ | 405 |
| $25\times 25\times 21, 0.7, 1.5$, `bc2` | `boojum` | 0 | 0.05 | $-53.9349$ | $-557.86841$ | 5.20788 | 165.08145 | $-728.15774$ | 1.3287 | `4.56 / 4.97` | $9.82\times 10^{-5}$ | 481 |

*(Note: `gl_3d_su3.cpp` accumulates `std::norm(z) = |z|^2`, so JSON keys `offdiag_Phi` and `offdiag_U` are squared Frobenius norms $\|\cdot\|_F^2$.)*

1. The Cartan embedding is a **stable stationary point** of the full non-Abelian $SU(3)_C$ functional under $5\%$ off-diagonal perturbations (total $E$ matches `noise=0` to $1.2\times 10^{-5}$; residual off-diagonal norms $\|\Phi_{\rm off}\|_F^2: 18.22 \to 0.6351$, i.e. $\|\Phi_{\rm off}\|_F: 4.269 \to 0.797$, and $\|U_{\rm off}\|_F^2: 56.63 \to 13.46$, i.e. $\|U_{\rm off}\|_F: 7.526 \to 3.669$, are pure $SU(3)$ gauge-orbit motion, since $E_g, E_k, E_p$ all agree to $10^{-4}$). Independently cross-checking the compact Cartan solver `gl_3d --compact 1` on the exact same $21\times 21\times 17, a=0.8, g_s=1.5, R_v=2.5$, `bc_had=2` box yields $E = -453.65232$ (both `ic=straight` and released `boojum`, matching `gl_3d_su3` to $4\times 10^{-5}$) and identical bowed vortex radii (`r1, r2, r3, r_phi0`, max diff `0.0`) across all 16 $z$-slices.
2. Single-site pinned `boojum` (`pin_waist=1`, fixing $\Phi=\phi_0=0$ at $(0,0,0)$ only — a single-site core pin, not a continuum pinch) sits $+0.4726$ higher than the unbent-IC relaxed state while leaving the CFL vortex unmoved at `r1_mid = 4.42`.
3. Just as in Cartan `gl_3d`, mutual superfluid repulsion in the finite Dirichlet box bows the separated vortices outward from $R_v = 2.5$ at $z = \pm L_z$ (`r_phi0`: `2.50 -> 4.95 -> 2.50` on $21^2\times 17$ and `2.60 -> 4.97 -> 2.60` on $25^2\times 21$, with CFL `r1_mid = 4.42` and `4.56`, respectively; `5.22` without the sheet under `bc_had=1`, and `3.62` at stronger sheet coupling $g_s = 0.6$). Every released `boojum` run (`pin_waist=0`) relaxed to the **exact same unpinched, outwardly bowed $1\to 1$ state** as its corresponding unbent-IC (`ic=straight`) run — matching both all gauge-invariant vortex positions (`r1, r2, r3, r_phi0` identical on every $z$-slice in `su3_str_21_profile.csv` vs. `su3_rel_21_profile.csv` and `su3_str_25_profile.csv` vs. `su3_rel_25_profile.csv`) and energy to **$2.2\times 10^{-5}$** ($g_s=1.5, 5\%$ noise), **$1.5\times 10^{-5}$** ($L_{\rm bend}=2.0, 5\%$ noise), **$2.2\times 10^{-4}$** (large $15\%$ off-diagonal noise starting at $E_0 = +1181.1$), **$4.9\times 10^{-4}$** (dual-superconductor `bc_had=1, kappa_H=0.01`, which sits $-2.14$ below `bc_had=2` as color flux escapes into $z<0$), **$1.8\times 10^{-6}$** ($g_s=0.6, 21^2\times 17$, even though $E_0(\text{boojum}) < E_0(\text{straight})$ initially), and **$1.8\times 10^{-5}$** ($g_s=1.5, 25^2\times 21, a=0.7$) — showing no off-diagonal non-Abelian instability of the separated $1\to 1$ planar-sheet configuration across all tested boundary conditions, perturbations, couplings, and grids.

---

## 5. Mesh and Box Convergence Tables

### 5.1 2D Cylindrical Mesh Convergence (`cyl_suites.csv`; $R=16, L_z=16, w=1.0, g_s=1.5$, `bc_had=2`)

| $N_r \times N_z$ | $\Delta E$ | $\Delta E_g$ | $\Delta E_k$ | $\Delta E_p$ | $\Phi_8^{\rm top}$ | `gnorm` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $48 \times 49$ | 62.4187 | 3.3584 | 45.3860 | 13.6743 | $-4.83624$ | $9.57\times 10^{-6}$ |
| $64 \times 65$ (prod) | 62.4177 | 3.4268 | 45.4146 | 13.5763 | $-4.83667$ | $4.10\times 10^{-7}$ |
| $96 \times 97$ | 62.4241 | 3.5000 | 45.4416 | 13.4825 | $-4.83678$ | $4.68\times 10^{-5}$ |
| $128 \times 129$ (finer) | 62.5121 | 3.6008 | 45.7589 | 13.1525 | $-4.83680$ | $3.51\times 10^{-4}$ |

Exact $\Phi_8 = -4\pi/(\sqrt{3}\times 1.5) = -4.8367983$; $\Delta E$ varies by $0.15\%$ from $48\times 49$ to $128\times 129$ (the small $+0.09$ drift at $128\times 129$ accompanies the $3.5\times 10^{-4}$ gradient residual at 6000 iters on a $4\times$ stiffer grid). Lateral box convergence is shown in Sec. 4.1(a) up to $R=48$ ($192\times 65$), where the differential sheet slope stabilizes at `1.0852, 1.0863, 1.0873` ($0.1\%$ variation).

### 5.2 3D Cartan Mesh and Box Convergence (`gl3d_summary.csv`; `bc_had=2, w=1.0, g_s=1.5, R_v=3.0`)

**Mesh refinement (fixed physical box $\approx 20\times 20\times 17$):**

| $N_x\times N_y\times N_z$ | $a$ | $E_{\rm st} - E_{\rm ref}$ | $E_g^{\rm iface}$ (`st`) | $E_{\rm bj} - E_{\rm st}$ (`pin_waist=3`) | `gnorm` (`st`, `bj`) | $\max|\nabla\cdot\vec{B}|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $23\times 23\times 19$ | 0.90 | 105.8407 | 1.6700 | 11.0204 | $(9.96\times 10^{-5},\,9.96\times 10^{-5})$ | $2.08\times 10^{-16}$ |
| $29\times 29\times 25$ (prod) | 0.70 | 105.9159 | 1.7724 | 7.0248 | $(9.99\times 10^{-5},\,9.98\times 10^{-5})$ | $2.36\times 10^{-16}$ |
| $37\times 37\times 31$ | 0.55 | 102.9627 | 1.7548 | 4.2266 | $(1.14\times 10^{-4},\,2.59\times 10^{-4})$ | $2.20\times 10^{-16}$ |
| $45\times 45\times 39$ (finer) | 0.45 | 105.0724 | 1.7693 | 2.9059 | $(2.68\times 10^{-4},\,5.11\times 10^{-4})$ | $1.70\times 10^{-16}$ |

`E_st - E_ref` and `Eg_iface` (`1.670 -> 1.772 -> 1.755 -> 1.769`) are converged under refinement. **`E_bj - E_st` shrinks systematically with $a$** (`11.02 -> 7.02 -> 4.23 -> 2.91`) because `pin_waist=3` locks a fixed $3\times 3$ winding patch on the single layer $z = +a$ whose physical width is $2a$, allowing a canceling antivortex immediately outside the patch (`x=+1.4` on `z=+0.7` in the $y=0$ slice of `gl_3d --pin_waist 3 --pin_r 0`) while the real unpinched (outwardly bowed) vortex continues past the interface at `x=+5.6` (`r_phi0 = 6.07`). Thus `E_bj - E_st` in this table measures the shrinking energy of a local vortex–antivortex bypass dipole of size $2a$, NOT a continuum point-boojum pinch energy.

**Lateral box convergence (fixed $a=0.7, N_z=25$):**

| $N_x\times N_y\times N_z$ | $L_{xy}$ | $E_{\rm st} - E_{\rm ref}$ | $E_g^{\rm iface}$ (`st`) | $E_{\rm bj} - E_{\rm st}$ (`pin_waist=3`) | `gnorm` (`st`, `bj`) | $\max|\nabla\cdot\vec{B}|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $23\times 23\times 25$ | 15.4 | 93.0872 | 1.7480 | 6.7660 | $(9.98\times 10^{-5},\,9.99\times 10^{-5})$ | $1.79\times 10^{-16}$ |
| $29\times 29\times 25$ (prod) | 19.6 | 105.9159 | 1.7724 | 7.0248 | $(9.99\times 10^{-5},\,9.98\times 10^{-5})$ | $2.36\times 10^{-16}$ |
| $35\times 35\times 25$ | 23.8 | 117.8796 | 1.7505 | 7.1265 | $(1.25\times 10^{-4},\,2.83\times 10^{-4})$ | $2.45\times 10^{-16}$ |
| $41\times 41\times 25$ (larger) | 28.0 | 128.6938 | 1.7276 | 7.1798 | $(1.94\times 10^{-4},\,3.85\times 10^{-4})$ | $2.12\times 10^{-16}$ |

`E_bj - E_st` converges monotonically (`6.766 -> 7.025 -> 7.126 -> 7.180`, $+0.75\%$ from $N_x=35$ to $41$); `E_st - E_ref` grows as $\ln L_{xy}$ as expected for the 3-vortex bulk superfluid tail, while `Eg_iface` stays flat (`1.73–1.77`).

---

## 6. Scope, Assumptions, and Explicit Caveats

These conclusions apply **strictly** within static mean-field Ginzburg–Landau theory on the stated parameter ranges and boundary conditions:

1. **No quantum worldsheet or non-perturbative QCD dynamics:** We omit the quantum $\mathbb{C}P^2$ orientational-moduli mass gap on CFL vortex worldsheets, quantum monopole/center-vortex proliferation in strongly coupled hadronic QCD, and any 2D Ising-type worldsheet phase transition across a Higgs–confinement crossover ([arXiv:2411.03676](https://arxiv.org/abs/2411.03676)). Determining whether the real QCD hadron–quark transition realizes `BC-N` ($\sigma_C=0$), `BC-D`, or `BC-S` ($\sigma_C > 0$) requires non-perturbative lattice QCD at finite $\mu_B$ (currently blocked by the sign problem).
2. **No fermions, Majorana modes, or chiral vortex-molecule splitting:** Bogoliubov–de Gennes fermion zero modes (and chiral left/right vortex-molecule splitting reported in [arXiv:2501.18464](https://arxiv.org/abs/2501.18464)) are outside this single-condensate bosonic GL functional.
3. **No neutron–proton entrainment or hyperon/meson-condensed intermediate phases:** Hadronic matter is modeled as a single $B=2$ dibaryon superfluid $\phi_0$ plus optional decoupled $U(1)_{\rm em}$ proton condensate $\phi_p$ (omitting Andreev–Bashkin entrainment, $\Lambda\Lambda$ hyperon pairing as in [arXiv:1806.09291](https://arxiv.org/abs/1806.09291), and CFL-$K^0$ / $\pi^+$ condensation needed to decouple $v_p$ from $v_n$ for arbitrary bare proton flux-tube matching).
4. **Static configurations and Dirichlet walls:** No vortex-lattice rotation, pinning, Magnus forces, or reconnection dynamics are evolved. In `gl_3d` and `gl_3d_su3`, top/bottom Dirichlet walls fix vortices at $R_v$ while bulk mutual $1/r$ superfluid repulsion bows them outward (e.g., to mid-height radius $r_1 = 5.96$, $r_{\phi_0} = 6.07$ for $R_v = 3.0$ in $29^2\times 25$ Cartan, and $r_1 = 4.42$, $r_{\phi_0} = 4.95$ for $R_v = 2.5$ in $21^2\times 17$ $SU(3)_C$).
5. **Specific numerical caveats recorded explicitly:**
   - `gl_3d` `pin_waist=3` locks a $3\times 3$ winding patch on $z=+a$ (physical width $2a$): inspecting the $y=0$ slice output of `gl_3d --pin_waist 3 --pin_r 0` shows a canceling antivortex just outside the patch (`Phi1=0.0805` at `x=+1.4, z=+0.7`) while leaving the unpinched (outwardly bowed) vortex unmoved at `x=+5.6` (`r_phi0 = 6.07`), so `E_bj - E_st` measures a bypass dipole of width $2a$ and shrinks under refinement (`11.02 -> 2.91`, Sec. 5.2), rather than a continuum compact $3\to 3$ boojum pinch. An earlier `pin_waist=2` patch at $z=0$ suffered core slipping because $v_\Phi(0)=0$ (flagged where cited for the $g_s$-trend).
   - Archived `gl_cyl` `P2a`/`P2b` runs in `cyl_proton_em.csv` ($R=12\text{–}32$, $e=0.6$ and realistic $e=0.302822$) terminated at `iters=6000` with `gnorm = 8.4e-4` to `4.9e-3`, and `3->1_Ab` runs at `gnorm = 1.58e-3`; extending $e=0.6$ `P2a`/`P2b` to `iters=20000` (`cyl_proton_20k.csv`, `gnorm` $\le 3.9\times 10^{-4}$) shifts $\Delta E$ by $\le 0.09\%$ while tightening the `P2b - P2a` slope to `3.7850` ($24\to 32$, within $1.5\%$ of planar GL `3.8427`), and extending `3->1_Ab` to `iters=20000` (`gnorm = 6.4e-6`) shifts $\Delta E$ from `299.3419` to `299.3372` (`0.0015%`).
   - `gl_cyl` `P1` profile comparison (`proton_P1_fields.csv`) used enhanced coupling $e=0.6$ (and `w=0.25`) to cleanly separate length scales inside $R=16, L_z=16$; realistic $e=0.302822, g_s=2.0$ was checked separately at $R=16$.
   - The unsubtracted `gl_cyl` `w=0.1` magnetic slopes (`0.778, 0.678, 0.866`) include slight $R$-dependent iteration jitter from the 1D top-boundary solver `solve_1d_vortex` in the bulk $B_z^2$ term; both local sheet-ring evaluation (`1.1916`, magnetic `0.6129` at $r=25.12$) and clean `bc2 - bc1` differentials at $N_z=129$ (`1.1942, 1.1984, 1.1988`, magnetic `0.6066, 0.6116, 0.6137`, `cyl_w01_Nz129_diff.csv`) match the exact planar GL limit (`1.2031`, magnetic `0.6168`; Sec. 4.1(a)).
   - The CVN $m_s$ potential (`T^3` vs. `diag(1,1,0)`) ordering depends on the exact flavor-breaking operator (Sec. 3.2 & 4.3).
   - Neutron-star estimates are order-of-magnitude and use the sharp-interface London approximation for $E_{\rm sheet}^{\rm London}$ (weak-coupling $m_M = 245.3$ MeV vs. GL-consistent $m_A = 150.2$ MeV shifts $E_{\rm sheet}^{\rm London}$ by $1.63\times$, while finite-$\kappa_{\rm GL}$ condensate suppression near the interface lowers the true GL sheet energy by an $\mathcal{O}(1)$ factor, leaving the $\sim 10^7\text{–}10^9$ hierarchy over $E_{\rm booj}^{\rm compact}$ intact).

---

## 7. Files and Reproduction Command

All submission files reside in the submission directory:
- Documentation & metadata: [`README.md`](file://README.md), [`solution.md`](file://solution.md), [`result.json`](file://result.json).
- Code: [`analytic_checks.py`](file://analytic_checks.py), [`boojum_theory.py`](file://boojum_theory.py), [`planar_gl_sheet.py`](file://planar_gl_sheet.py), [`gl_cyl.cpp`](file://gl_cyl.cpp), [`gl_3d.cpp`](file://gl_3d.cpp), [`gl_3d_su3.cpp`](file://gl_3d_su3.cpp), [`build_tables.py`](file://build_tables.py), [`reproduce.sh`](file://reproduce.sh).
- Compact summary data (`data/`): [`analytic_summary.json`](file://data/analytic_summary.json), [`planar_gl_sheet.csv`](file://data/planar_gl_sheet.csv), [`cyl_R_scaling.csv`](file://data/cyl_R_scaling.csv), [`cyl_suites.csv`](file://data/cyl_suites.csv), [`cyl_w01_sharp.csv`](file://data/cyl_w01_sharp.csv), [`cyl_w01_Nz129_diff.csv`](file://data/cyl_w01_Nz129_diff.csv), [`cyl_kappa_gl_check.csv`](file://data/cyl_kappa_gl_check.csv), [`cyl_proton_em.csv`](file://data/cyl_proton_em.csv), [`cyl_proton_20k.csv`](file://data/cyl_proton_20k.csv), [`proton_P1_flux_balance.csv`](file://data/proton_P1_flux_balance.csv), [`gl3d_summary.csv`](file://data/gl3d_summary.csv), [`gl3d_unzip_trajectory.csv`](file://data/gl3d_unzip_trajectory.csv), [`su3_check.json`](file://data/su3_check.json), [`dbg_str_profile.csv`](file://data/dbg_str_profile.csv), [`dbg_bcn_profile.csv`](file://data/dbg_bcn_profile.csv), [`rel_boojum_29_profile.csv`](file://data/rel_boojum_29_profile.csv), [`pin3_r0_profile.csv`](file://data/pin3_r0_profile.csv), [`pin3_r3_profile.csv`](file://data/pin3_r3_profile.csv), [`su3_str_21_profile.csv`](file://data/su3_str_21_profile.csv), [`su3_rel_21_profile.csv`](file://data/su3_rel_21_profile.csv), [`su3_str_25_profile.csv`](file://data/su3_str_25_profile.csv), [`su3_rel_25_profile.csv`](file://data/su3_rel_25_profile.csv).

**Reproduction commands (single-threaded):**
```bash
# Fast analytic & planar-GL checks + compile all 3 C++ solvers + FD gradient checks + smoke runs (~2 min):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh

# Full suite reproducing all 1D, 2D cylindrical, 3D Cartan (including released boojum runs), and 3D SU(3)_C runs:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FULL=1 bash reproduce.sh
```

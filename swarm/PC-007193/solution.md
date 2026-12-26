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
   - **Regime `BC-D` (strict color-flux exclusion $B^c = 0$ for $z \le 0$):** Contrary to the intuitive picture that strict color exclusion forces three vortices to pinch together into a **compact point-like $3\to 3$ boojum** ([arXiv:1208.5704](https://arxiv.org/abs/1208.5704)), three **straight** $1\to 1$ vortices whose color fluxes spread laterally inside a **planar CFL-side Meissner color-flux sheet** of thickness $\lambda_C$ at $0 < z \lesssim \lambda_C$ (cancelling globally at $r \gtrsim d_v$) cost only
     $$E_{\rm sheet}(d_v) = \frac{3\Phi_8^2}{4\pi \lambda_C}\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1) \propto \ln d_v,$$
     whereas a compact $3\to 3$ boojum bending over height $H \sim d_v$ costs $E_{\rm booj}^{\rm compact}(d_v) = \alpha_{\rm booj}(\eta)\,\mathcal{T}_{\rm core}\,d_v \propto d_v$ (exact Beltrami Nambu–Goto integral, $\alpha_{\rm booj} \approx 0.66\text{–}0.99$ for $\eta \in [0.1,1.0]$). At realistic neutron-star vortex spacings ($d_v \approx 4\times 10^9\text{–}1.3\times 10^{11}$ fm for $P = 1\text{–}1000$ ms), **$E_{\rm sheet} \approx 4.7\text{–}8.9$ GeV** (depending on Meissner mass convention) vs. **$E_{\rm booj}^{\rm compact} \approx 1.7\times 10^8\text{–}5.4\times 10^9$ GeV** (ratio $\sim 3.6\times 10^7\text{–}1.0\times 10^9$ for GL $m_A$, or $\sim 2.2\times 10^7\text{–}6.1\times 10^8$ for weak-coupling $m_M$). Every 2D cylindrical (`gl_cyl`), 3D Cartan lattice (`gl_3d`), compact-Wilson (`compact=1`), and full non-Abelian 3D $SU(3)_C$ (`gl_3d_su3`) simulation confirms that the **planar-sheet $1\to 1$ configuration is strictly lower in energy than any pinched $3\to 3$ boojum** and that released boojum initial conditions dynamically unzip back to straight $1\to 1$ vortices with a lateral color-flux sheet.
   - **Regime `BC-S` (hadronic $\mathbb{Z}_3$ magnetic strings with linear tension $\sigma_C > 0$):** If hadronic confinement forbids lateral spreading in a planar sheet at $z=0^+$, three hadronic color-flux strings join at a Steiner tree of cost $\sqrt{3}\,\sigma_C d_v$, competing directly against a compact boojum at $\sigma_C / \mathcal{T}_{\rm core} \sim \alpha_{\rm booj}/\sqrt{3}$. If lateral spreading on the CFL side *is* allowed, the logarithmic planar sheet still beats the linear Steiner tree as $d_v \to \infty$.
   - **`3\to 1_{\rm Ab}`** is always energetically disfavored in Type-II/moderate Type-I CFL ($\kappa_{\rm GL} \gtrsim 0.47$ tested): $E(3\to 1_{\rm Ab}) / [3E(1\to 1)] = 1.38\text{–}1.72$ at $R=16$ (`gl_cyl`, $g_s=0.5\text{–}4.0$), $1.71\text{–}2.26$ at $R=30$ (1D radial `solve_bvp` ODE, $g_s=0.5\text{–}6.0$), approaching $3$ as $R\to\infty$; in 3D (`gl_3d`, `bc_had=2`, $R_v=2\text{–}5$), `abelian` sits $+9.29\text{ to }+9.51$ above `straight`.

3. **Electromagnetism, proton flux tubes, and rotated photon $\tilde{\gamma}$ (clarifying [arXiv:1208.5704](https://arxiv.org/abs/1208.5704)):**
   - A single proton flux tube ($\nu_p = -1$, $\Phi_{\rm em}^{(p)} = -\pi/e$, $\Phi_8 = 0$) decomposes exactly into $\Phi_M^{(p)} = -\pi/g_M$ (equal in magnitude to $|\Phi_M^{\mathbb{C}P^1_\pm}|$ and **exactly half** of $|\Phi_M^{\rm BDM}|$) and a massless rotated-photon flux $\Phi_{\tilde{A}}^{(p)} = -\frac{\pi}{e}\cos\theta_Q = -\frac{\pi\cos^2\theta_Q}{\tilde{e}}$. Because $\cos^2\theta_Q$ is not a rational multiple of $2$, the endpoint is **not** a bulk Dirac monopole of $\tilde{A}_\mu$; both $\nabla\cdot\vec{B}^{\rm em} = 0$ and $\nabla\cdot\vec{B}^8 = 0$ hold identically via the incoming flux tube plus the $z\approx 0$ radial $B_M$ sheet. We derive the exact closed-form half-space London/Maxwell monopole-spreader solution and verify it numerically against `gl_cyl` (`proton_P1_fields.csv`: $\lambda_M$ within 2.0%, $B_r^M$ median error 5.0%, flux balance 1.0%).
   - **Exact massive-flux cancellation:** Matching **aligned `1n + 2p` $\to$ `1 BDM + B_tilde`** (`np=-2, n1=1`) or **`1n + 1p` $\to$ `1 CP1+ + B_tilde`** (`np=+1, n2=1`) cancels $\Phi_M^{\rm sheet} = 0$ identically (numerically $|\Phi_M^{\rm sheet}| \le 0.008$ at $R=16\text{–}32$), eliminating the logarithmic Pearl surface-sheet energy (leaving only the massless $\tilde{B}$ field in CFL). Anti-aligned `1n - 2p` doubles the massive sheet flux and costs $+6.82$ ($R=24$) / $+7.87$ ($R=32$) at $e=0.6, g_s=1.5$.
   - **Confined `BDM -> CP1+` monopole with $e\neq 0$:** Enforcing $\nabla\cdot\vec{B}^{\rm em}=0$ forces emission of rotated-photon flux $\Phi_{\tilde{A}}^{\rm rad} = -3\pi\sin^2\theta_Q/\tilde{e}$, leaving a pure $SU(3)_C$ GNO monopole $\frac{2\pi}{g_s}\mathrm{diag}(1,-1,0)$ (while `CP1- -> CP1+` emits $\Phi_{\tilde{A}}^{\rm rad}=0$ and equals $\frac{2\pi}{g_s}\mathrm{diag}(0,-1,1)$).

4. **Flavor-symmetry breaking bonus result:** When $m_s > 0$ breaks $v_1 = v_2 = v < v_3$, even a color-neutral triplet $(1,0,0)+(0,1,0)+(0,0,1)$ (or a coincident $(1,1,1)$ vortex) spontaneously carries net color-magnetic flux
   $$\Phi_8^{\rm tot} = \frac{2\pi}{g_s}\frac{\sqrt{3}(v_3^2 - v^2)}{v^2 + 2v_3^2}, \qquad \Phi_3^{\rm tot} = \sqrt{3}\,\Phi_8^{\rm tot},$$
   verified to 0.09% in `gl_cyl` (`eps_s=0.25, gs=1.5`: $\Phi_8^{\rm tot} = 1.9474$ vs. $1.9457$, $\Phi_3^{\rm tot} = 3.3730$ vs. $3.3701$, ratio $1.732052$ vs. $\sqrt{3} = 1.732051$).

---

## 2. Literature Context and Open Gap

We read the full LaTeX sources of the six core references listed for PC-007193 (stored locally in `.tmp/PC-007193/papers/`), plus fetched abstracts of nine related papers (cited strictly for abstract content below):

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
- The exact surface-sheet energy (magnetic + supercurrent kinetic) diverges **logarithmically** with lateral cutoff $L$ (equal to the vortex spacing $d_v$ for a color-neutral triplet):
  $$E_{\rm sheet}^{(1)}(L) = \int_\xi^L 2\pi r\,dr \int_0^\infty dz\left(\frac{|\vec{B}_M|^2}{2} + \frac{|\vec{A}_M|^2}{2\lambda_M^2}\right) = \frac{\Phi_M^2}{4\pi\lambda_M}\ln\!\left(\frac{L}{\xi}\right) + \mathcal{O}(1),$$
  with radial derivative $\frac{dE_{\rm sheet}^{(1)}}{dr} \to \frac{\Phi_M^2}{4\pi\lambda_M r}$ verified in `analytic_checks.py` to ratio `1.000019` at $r=10$, `1.000000` at $r=20, 40$ ($\lambda_M = 2.0$).
- For a color-neutral triplet of three vortices (`BDM, CP1+, CP1-`) at equilateral spacing $d_v$, $\sum_{c=1}^3 \vec{\Phi}^{(c)} = \vec{0}$ cancels the $r \gg d_v$ sheet, yielding exactly
  $$E_{\rm sheet}^{(3)}(d_v) = \sum_{c=1}^3 \frac{|\vec{\Phi}^{(c)}|^2}{4\pi\lambda_C}\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1) = \frac{3\Phi_8^2}{4\pi\lambda_C}\ln\!\left(\frac{d_v}{\xi}\right) + \mathcal{O}(1).$$
- **Two-sided interface modification (for proton flux tube with `bc_had=2`):** When color fields $A_3, A_8$ are excluded from $z\le 0$ while $A_{\rm em}$ penetrates $z<0$ with proton London depth $\lambda_p = (\sqrt{8}e v_p)^{-1}$ (in our `gl_cyl` normalization $|D_p\phi_p|^2$ with coefficient $1$), minimizing the coupled half-space energy over $A_{\rm em}(r,0^-)$ replaces $\lambda_M \to \lambda_M + \sin^2\theta_Q\,\lambda_p$, reducing the sharp Pearl slope slightly (at $e=0.6, g_s=1.5$: from `0.32197` to `0.29621`).
- **Why a proton flux tube is NOT a bulk Dirac monopole:** Its total $\Phi_{\tilde{A}}^{(p)} = -\frac{\pi\cos^2\theta_Q}{\tilde{e}}$ is an irrational fraction of the Dirac quantum $2\pi/\tilde{e}$, so it cannot detach from the interface into the bulk; the apparent monopole flux in $z>0$ is sourced strictly by the incoming $\nu_p=-1$ flux tube in $z<0$ minus the radial $B_M$ sheet at $z\approx 0$, keeping $\nabla\cdot\vec{B}^{\rm em} = 0$ and $\nabla\cdot\vec{B}^8 = 0$ everywhere.

*(Important caveat for `1n + 2p` $\to$ `1 BDM + tilde_B(2p)`:* In pure CFL without charged-meson ($\pi^+/K^+$) condensation, the unbroken $U(1)_B$ phase ties proton and neutron superfluid velocities together ($v_p = v_n = v_B$), so `1n + 2p` with $n_p = -2$ matches $v_B$ cleanly; bare `2p` with $n_n = 0$ carries an extra relative isospin supercurrent.)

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
- Using the GL self-consistent mass $m_A = g_s v_{\Phi,\rm eff} = 150.2$ MeV ($\lambda_C = 1.31$ fm): $c_{\rm sheet} = 4\pi v_{\Phi,\rm eff}/g_s = 214.6$ MeV. (Using the weak-coupling QCD CFL Meissner mass $m_M = \sqrt{g_s^2\mu_q^2/(3\pi^2)} = 245.3$ MeV, $\lambda_C = 0.80$ fm gives $c_{\rm sheet} = (4\pi/g_s^2)m_M = 350.4$ MeV, scaling $E_{\rm sheet}$ up by $1.63\times$ without changing the order of magnitude.)
- For pulsar spin periods $P = 1\text{–}1000$ ms (Feynman–Onsager spacing $d_v = \sqrt{\kappa_{\rm had}/(2\Omega)}$, $\kappa_{\rm had} = \pi\hbar/m_n$):

| $P$ [ms] | $d_v$ [cm] | $d_v$ [fm] | $\ln(d_v/\xi)$ | $E_{\rm sheet}$ [MeV] ($m_A$) | $E_{\rm booj}^{\rm compact}$ [MeV] | Ratio $E_{\rm booj}^{\rm compact}/E_{\rm sheet}$ |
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

2. **[`gl_3d.cpp`](file://gl_3d.cpp):** 3D lattice gauge-Higgs GL solver with Cartan $U(1)_3\times U(1)_8$ links (supporting both non-compact $F^2/2$ and compact Wilson $1-\cos F$ plaquettes, `--compact 0/1`), $\Phi_1,\Phi_2,\Phi_3,\phi_0 \in \mathbb{C}$, `bc_had=0/1/2`, and vortex-position pinning (`pin_waist=0/1/2/3`). **Gradient check:** `GRAD_CHECK checked=252 max_rel_err=9.58006e-09`. Discrete Gauss's law $\max|\nabla\cdot\vec{B}| \sim 5.6\times 10^{-17}\text{–}1.3\times 10^{-15}$ on every run. Top/bottom Dirichlet walls fix the 3 vortex centers at equilateral radius $R_v$ ($d_v = \sqrt{3}R_v$) in all `straight` and `boojum` runs so energies share identical boundary conditions.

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

All runs converged to `gnorm` $\le 1.1\times 10^{-6}$ (`bc2`) and $\le 3.4\times 10^{-5}$ (`bc1`). The sharp-interface analytic Pearl slope at $e=0, g_s=1.5$ is $\Phi_8^2/(4\pi\lambda_C) = 1.4186$ (magnetic half $0.7093$). The measured $w=1.0$ slope `1.0873` (magnetic `0.5761`) is constant to $0.2\%$ across $R=12\text{–}48$ and softened by $23.4\%$ relative to the step-interface value because $v_\Phi(z)$ turns on smoothly over width $w=1.0$ around $z=0$. In the sharp-interface control `cyl_w01_sharp.csv` ($w=0.1, \text{bc2}$), the total slope increases to `18.6868` ($12\to 16$), `19.4056` ($16\to 24$), `19.8340` ($24\to 32$), with magnetic slope `0.7783`, `0.6783`, `0.8664` bracketing `0.7093` (residual variation reflects the finite $L_z=16$ bulk shift). Field-CSV flux balance for `BDM` at $r=12.125$ (`analytic_summary.json`): `bc2` has `top=-4.8219`, `bot=0.0`, `rad_cfl+rad_had=+4.8351` (balance $+0.0132$, $0.27\%$; the small `rad_had=+0.2907` stems purely from central-FD smearing of the step at $z=0$); `bc1` has `top=-4.8219`, `bot=-1.5821`, `rad_had=+3.2284`, `rad_cfl=+0.0239` (flux passes straight through the interface and spreads softly inside $z<0$).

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
- **Exact cancellation in `P2a`, `P3`, and realistic couplings:** `P2a` cancels $\Phi_M^{\rm sheet} \to 0$ (`-0.016 -> -0.0077 -> -0.0016 -> +0.0038`), while `P2b - P2a` grows logarithmically with slope `3.614` ($12\to 16$), `3.646` ($16\to 24$), `3.662` ($24\to 32$), matching the exact two-sided sharp-interface value $16\times 0.29621 = 4.7393$ softened by the same $\sim 23\%$ finite-$w$ factor (`0.773 * 4.739 = 3.66`) seen in Sec. 4.1(a). Likewise, for `P3` (`CP1+ + 1p`, $R=16, e=0.6, g_s=1.5$): aligned $n_p=+1$ gives $\Phi_M^{\rm sheet}=+0.0031, \Delta E=152.4692$ vs. anti-aligned $n_p=-1$ $\Phi_M^{\rm sheet}=-4.3874, \Delta E=153.8494$ ($+1.3802$, `gnorm` $\le 4.0\times 10^{-5}$). At realistic $e=0.302822, g_s=2.0, R=16$: aligned `BDM+2p` gives $\Phi_M^{\rm sheet}=-0.0059, \Delta E=318.1582$ vs. anti-aligned $\Phi_M^{\rm sheet}=+7.1395, \Delta E=321.8312$ ($+3.6730$; `gnorm` $=4.4\times 10^{-3}, 3.6\times 10^{-3}$), and pure proton `P1` gives $\Delta E=119.5122$, $\Phi_M^{\rm sheet}=-1.7866$, inducing $\Phi_8^{\rm top}=+0.5106$ (`gnorm` $=5.7\times 10^{-5}$).
- **Direct check of `P1` field dump (`w=0.25`, `proton_P1_flux_balance.csv`, `analytic_summary.json`):** Exact $A_M$ penetration depth $\lambda_M = 1.1914$ vs. fitted $1.2155$ ($2.0\%$); median relative error on $r\in[6,14], z\in[2,12]$ against the exact closed-form half-space London/Maxwell formula (Sec. 3.5, zero shift $z_0=0$) is **$5.04\%$** for $B_r^M$ (`1.009, 1.027, 1.025` ratio at $z=2.0, r=9.12\text{–}13.88$), **$6.60\%$** for vector $\vec{B}_M$, and **$20.45\%$** for vector $\vec{B}_{\tilde{A}}$ (affected by both two-sided proton-SC penetration $\lambda_p=0.589$ into $z<0$ — e.g. at $(10.125, 10.0)$, $B_r^{\tilde{A}} = -0.00195$ vs. 1-sided $-0.00266$ — and outer-wall Neumann $B_z(R,z)=0$ suppression — e.g. at $(12.125, 8.0)$, $B_z^{\tilde{A}} = -0.00124$ vs. 1-sided $-0.00197$). As a BC-consistency check (not an independent test, since `bc_cfl=2` pins the top Dirichlet wall to that exact formula), top-wall $\Phi_{\tilde{A}}(r=12.125, z=16) = -0.964943249256$ agrees with $-0.964943249297$ to $4\times 10^{-11}$. At $r=13.875$: $f_M(z>0)+f_M(z<0) = -1.7899 - 0.4056 = -2.1955$ vs. $f_M^{\rm bot} = -2.1739$ (balance $-0.0216$, $1.0\%$); $f_{\tilde{A}}(z>0)+f_{\tilde{A}}(z<0)+f_{\tilde{A}}^{\rm top} = -2.9627 - 0.6286 - 1.1621 = -4.7534$ vs. $f_{\tilde{A}}^{\rm bot} = -4.7067$ (balance $-0.0466$, $1.0\%$). `P1` slopes $d\Delta E/d\ln R = 0.3161$ ($12\to 16$), `0.2697` ($16\to 24$), `0.2355` ($24\to 32$) sit just below the exact two-sided sharp value `0.2962` (with $w=0.5$ softening plus the decaying $\sim \Phi_{\tilde{A}}^2/(4\pi R)$ massless tail).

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

### 4.4 3D Cartan Lattice Gauge-Higgs Results (`gl3d_summary.csv`, `dbg_*_profile.csv`, `pin3_*_profile.csv`)

1. **Direct observation of the planar sheet (`bc_had=2`) vs. bulk escape (`bc_had=1, kappa_H=0.01`) vs. Maxwell half-space (`bc_had=0`):**
   - On $29\times 29\times 25$, $a=0.7$, $w=1.0$, $g_s=1.5$, $R_v=3.0$:
     - `bc_had=2` (`straight`, $E=-990.3815$): $E_g^{\rm had}=0$, huge interfacial radial spike at $z=0$ ($|B_r^8|_{\rm abs}=25.03$, $E_{g,z}=0.829$) and $z=+0.7$ ($|B_r^8|_{\rm abs}=16.76$, $|B_z^8|_{\rm abs}=4.67$), total $|B_r^8|_{\rm iface}=43.315$ vs. $|B_z^8|_{\rm iface}=4.683$.
     - `bc_had=1, kappa_H=0.01` (`straight`, $E=-993.1512$): NO interface spike ($|B_r^8|_{\rm abs}=3.19$, $E_{g,z}=0.095$ at $z=0$); $|B_z^8|_{\rm iface}=18.103$ passes straight through $z=0$ and flares softly at $z=-3.5$ ($|B_r^8|_{\rm abs}=14.89$, $E_{g,z}=0.00395$; $E_g^{\rm had}=0.0554$).
     - `bc_had=0` (`straight`, $E=-992.4391$, `boojum pin_waist=2`, $E=-990.4296$): intermediate Maxwell half-space ($E_g^{\rm had}=0.4618$, $|B_z^8|_{\rm iface}=15.032$, $|B_r^8|_{\rm iface}=13.993$).
   - *(Boundary-effect note:* Because the top Dirichlet wall fixes vortices at $R_v=3.0$, mutual $1/r$ repulsion bows them outward to $r_1\approx 5.26\text{–}6.66$ in mid-CFL before bending back near $z=+7.7$.)

2. **Forced $3\times 3$ patch waist scans and $R_v$ scaling (`pin_waist=3` on $z=+a$, $w=0.35, g_s=1.5$, `gnorm` $\le 1.4\times 10^{-4}$):**

   *Important diagnostic finding (`.tmp/PC-007193/pin3_r0_slice_xz.csv`):* Inspecting the $y=0$ slice reveals that `pin_waist=3, pin_r=0` does **not** pinch the three vortices together into a continuum compact $3\to 3$ boojum. On the locked slice $z=+0.7$ (`Phi1(x=0)=0.0000`, `Phi1(x=±0.7)=0.3248`), $|\Phi_1|$ immediately drops back to **`0.0805` at $x=+1.4$** (a canceling antivortex just outside the $3\times 3$ patch), recovers to `0.2311` at $x=+2.8$, while the actual straight vortex sits unmoved at **`x=+5.6`** (`Phi1 = 0.0095, 0.0171, 0.0223, 0.0210, 0.0209` across $z = -0.7, 0.0, +0.7, +1.4, +2.1$). Consequently, the `pin_waist=3` table below measures the energy of a **forced $3\times 3$ vortex–antivortex bypass patch of width $2a$** at $z=+a$ (NOT a compact $3\to 3$ boojum pinch energy); the valid evidence against compact boojums in 3D is the dynamic unzipping of released `boojum` initial conditions back to `straight` in both `gl_3d` and `gl_3d_su3`, the $3\to 1_{\rm Ab}$ gap below, and the exact Beltrami Nambu–Goto scaling theorem (Sec. 3.6).

| $R_v$ | $d_v$ | $E_{\rm straight}$ | $E(r_{\rm pin}=0) - E_{\rm straight}$ | $E(r_{\rm pin}=R_v) - E_{\rm straight}$ | $E(r_{\rm pin}=0) - E(r_{\rm pin}=R_v)$ | $E_{\rm abelian} - E_{\rm straight}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.0 | 3.464 | $-1542.6359$ | $+9.7580$ | $+5.8896$ | $+3.8684$ | $+9.2949$ |
| 3.0 | 5.196 | $-1549.9281$ | $+10.0004$ | $+6.0387$ | $+3.9616$ | $+9.3860$ |
| 4.0 | 6.928 | $-1556.7143$ | $+10.2213$ | $+5.5427$ | $+4.6785$ | $+9.4558$ |
| 5.0 | 8.660 | $-1562.9638$ | $+10.4075$ | $+4.6176$ | $+5.7898$ | $+9.5058$ |

   (`Nx=Ny=35, Nz=25, a=0.7, bc_had=2`.) Every forced $3\times 3$ patch at $r_{\rm pin}=0$ sits strictly higher than both `straight` (`+9.76` to `+10.41`) and the patch placed at $r_{\rm pin}=R_v$ (`+3.87` to `+5.79`), and `abelian` sits $+9.29$ to $+9.51$ above `straight`. Under `bc_had=1, kappa_H=0.01` (`29x29x25, a=0.7, w=0.35, Rv=3.0`, tightly converged to `gnorm` $\le 9.99\times 10^{-5}$): $E(r_{\rm pin}=0)=-1024.3545$, $E(1.5)=-1028.8656$, $E(3.0)=-1029.0909$ (minimum at $r_{\rm pin}=R_v$), $E(4.5)=-1028.8732$, giving $E(0)-E(3.0)=+4.7364$ (symmetric around $R_v=3.0$). Under `bc_had=2` (`29x29x25, w=0.35, Rv=3.0`, archived in `gl3d_summary.csv`), `gs=1.5` gives $E(0)-E(3.0)=+4.1293$ ($E(0)-E(4.5)=+6.2179$) and `gs=0.4` gives $+4.9910$ ($+5.8134$); the earlier `pin_waist=2` $g_s$-scan (`gs=0.4, 0.75, 1.5, 3.0`) also decreases monotonically: $E(0)-E(R_v) = 1.5233, 1.3650, 1.0511, 0.7839$.

3. **Compact Wilson gauge action check (`compact=1` vs. `compact=0`, $29\times 29\times 25, a=0.7, w=1.0, g_s=1.5, R_v=3.0$):**
   `compact=1` gives $E_{\rm straight}=-990.3854$, $E_{\rm boojum}=-983.3613$ ($\Delta E = +7.0241$), versus `compact=0` $E_{\rm straight}=-990.3815$, $E_{\rm boojum}=-983.3566$ ($\Delta E = +7.0248$) — matching to **$0.0004\%$** with $\max|\nabla\cdot\vec{B}| \le 2.2\times 10^{-16}$ (no spurious lattice monopoles).

### 4.5 Full Non-Abelian 3D $SU(3)_C$ Stability Check (`su3_check.json`)

On $21\times 21\times 17$, $a=0.8$, $g_s=1.5$, `bc_had=2`, $R_v=2.5$ (all converged to `gnorm` $\le 9.99\times 10^{-5}$):

| Initial condition | `pin_waist` | `noise` | $E_0$ | $E_{\rm final}$ | $E_g$ | $E_k$ | $E_p$ | $\|\Phi_{\rm off}\|_F^2$ | `gnorm` | iters |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `straight` | 0 | 0.00 | $-313.8312$ | $-453.65229$ | 4.82958 | 153.61743 | $-612.09931$ | 0.0000 | $9.98\times 10^{-5}$ | 323 |
| `straight` | 0 | 0.05 | $-149.9730$ | $-453.65228$ | 4.82952 | 153.61752 | $-612.09932$ | 0.6351 | $9.99\times 10^{-5}$ | 328 |
| `boojum` | 1 | 0.05 | $-124.0802$ | $-453.17966$ | 4.80777 | 154.08432 | $-612.07176$ | 0.6329 | $9.98\times 10^{-5}$ | 397 |
| `boojum` | 0 | 0.05 | $-123.9802$ | $-453.65227$ | 4.83011 | 153.61688 | $-612.09926$ | 0.6415 | $9.87\times 10^{-5}$ | 390 |

*(Note: `gl_3d_su3.cpp` accumulates `std::norm(z) = |z|^2`, so JSON keys `offdiag_Phi` and `offdiag_U` are squared Frobenius norms $\|\cdot\|_F^2$.)*

1. The Cartan embedding is a **stable stationary point** of the full non-Abelian $SU(3)_C$ functional under $5\%$ off-diagonal perturbations (total $E$ matches `noise=0` to $1.2\times 10^{-5}$; residual off-diagonal norms $\|\Phi_{\rm off}\|_F^2: 18.22 \to 0.6351$, i.e. $\|\Phi_{\rm off}\|_F: 4.269 \to 0.797$, and $\|U_{\rm off}\|_F^2: 56.63 \to 13.46$, i.e. $\|U_{\rm off}\|_F: 7.526 \to 3.669$, are pure $SU(3)$ gauge-orbit motion, since $E_g, E_k, E_p$ all agree to $10^{-4}$).
2. Pinned `boojum` sits $+0.4726$ higher than `straight`.
3. Released `boojum` (`pin_waist=0, noise=0.05`) dynamically unzips completely to `straight`, agreeing in energy to **$2.2\times 10^{-5}$** — ruling out any non-Abelian off-diagonal instability that could collapse straight $1\to 1$ vortices into a compact boojum.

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

`E_st - E_ref` and `Eg_iface` (`1.670 -> 1.772 -> 1.755 -> 1.769`) are converged under refinement. **`E_bj - E_st` shrinks systematically with $a$** (`11.02 -> 7.02 -> 4.23 -> 2.91`) because `pin_waist=3` locks a fixed $3\times 3$ winding patch on the single layer $z = +a$ whose physical width is $2a$, allowing a canceling antivortex immediately outside the patch (`x=+1.4` on `z=+0.7` in `.tmp/PC-007193/pin3_r0_slice_xz.csv`) while the real vortex passes straight through at `x=+5.6`. Thus `E_bj - E_st` in this table measures the shrinking energy of a local vortex–antivortex bypass dipole of size $2a$, NOT a continuum point-boojum pinch energy.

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
4. **Static configurations and Dirichlet walls:** No vortex-lattice rotation, pinning, Magnus forces, or reconnection dynamics are evolved. In `gl_3d`, top/bottom Dirichlet walls fix vortices at $R_v$ while bulk repulsion bows them outward.
5. **Specific numerical caveats recorded explicitly:**
   - `gl_3d` `pin_waist=3` locks a $3\times 3$ winding patch on $z=+a$ (physical width $2a$): as seen in `.tmp/PC-007193/pin3_r0_slice_xz.csv`, it forms a canceling antivortex just outside the patch (`Phi1=0.0805` at `x=+1.4, z=+0.7`) while leaving the straight vortex unmoved at `x=+5.6`, so `E_bj - E_st` measures a bypass dipole of width $2a$ and shrinks under refinement (`11.02 -> 2.91`, Sec. 5.2), rather than a continuum compact $3\to 3$ boojum pinch. An earlier `pin_waist=2` patch at $z=0$ suffered core slipping because $v_\Phi(0)=0$ (flagged where cited for the $g_s$-trend).
   - `gl_cyl` `P2a`/`P2b` runs ($R=12\text{–}32$, $e=0.6$ and realistic $e=0.302822$) terminated at `iters=6000` with `gnorm = 8.4e-4` to `4.9e-3` (flux cancellation $|\Phi_M^{\rm sheet}| \le 0.008$ is already converged). `3->1_Ab` runs terminated at `gnorm = 1.58e-3`.
   - `gl_cyl` `P1` profile comparison (`proton_P1_fields.csv`) used enhanced coupling $e=0.6$ (and `w=0.25`) to cleanly separate length scales inside $R=16, L_z=16$; realistic $e=0.302822, g_s=2.0$ was checked separately at $R=16$.
   - The `gl_cyl` `w=0.1` magnetic slope jumped between $R=16\to 24$ (`0.678`) and $24\to 32$ (`0.866`) due to finite $L_z=16$ bulk shifts; the differential `bc2 - bc1` slope (`w=1.0`, $R=12\text{–}48$) is the clean control (`0.566–0.576`).
   - The CVN $m_s$ potential (`T^3` vs. `diag(1,1,0)`) ordering depends on the exact flavor-breaking operator (Sec. 3.2 & 4.3).
   - Neutron-star estimates are order-of-magnitude (weak-coupling $m_M = 245.3$ MeV vs. GL-consistent $m_A = 150.2$ MeV shifts $E_{\rm sheet}$ by $1.63\times$, leaving the $\sim 10^7\text{–}10^9$ hierarchy over $E_{\rm booj}^{\rm compact}$ intact).

---

## 7. Files and Reproduction Command

All submission files reside in `submission/PC-007193/`:
- Code: [`analytic_checks.py`](file://analytic_checks.py), [`boojum_theory.py`](file://boojum_theory.py), [`gl_cyl.cpp`](file://gl_cyl.cpp), [`gl_3d.cpp`](file://gl_3d.cpp), [`gl_3d_su3.cpp`](file://gl_3d_su3.cpp), [`build_tables.py`](file://build_tables.py), [`reproduce.sh`](file://reproduce.sh).
- Compact summary data (`data/`, ~64 KB total): [`analytic_summary.json`](file://data/analytic_summary.json), [`cyl_R_scaling.csv`](file://data/cyl_R_scaling.csv), [`cyl_suites.csv`](file://data/cyl_suites.csv), [`cyl_w01_sharp.csv`](file://data/cyl_w01_sharp.csv), [`cyl_proton_em.csv`](file://data/cyl_proton_em.csv), [`proton_P1_flux_balance.csv`](file://data/proton_P1_flux_balance.csv), [`gl3d_summary.csv`](file://data/gl3d_summary.csv), [`su3_check.json`](file://data/su3_check.json), [`dbg_str_profile.csv`](file://data/dbg_str_profile.csv), [`dbg_bcn_profile.csv`](file://data/dbg_bcn_profile.csv), [`pin3_r0_profile.csv`](file://data/pin3_r0_profile.csv), [`pin3_r3_profile.csv`](file://data/pin3_r3_profile.csv).

**Reproduction commands (single-threaded):**
```bash
# Fast analytic checks + compile all 3 C++ solvers + FD gradient checks + smoke runs (~1 min):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash submission/PC-007193/reproduce.sh

# Full suite reproducing all 2D cylindrical, 3D Cartan, and 3D SU(3)_C runs (~40 min):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FULL=1 bash submission/PC-007193/reproduce.sh
```

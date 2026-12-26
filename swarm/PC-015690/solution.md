# PC-015690: Is the Polymer Diffusive Instability a Physical Instability of Dilute Polymer Shear Flows?

## Executive Summary & Verdict

- **Verdict:** **`partial`** (definitively resolves the continuum two-fluid Hookean-dumbbell and FENE-P linear stability problem in inertialess 2D plane Couette flow [PCF] and coupled $\varepsilon>0$-base plane Poiseuille flow [PPF; omitting $w_{b,x}'$, see Sec. 8.1] across all physical couplings, asymptotics, and 9 wall boundary conditions — **without** overclaiming to resolve all real polymer solutions, because molecular/Brownian-dynamics/Fokker–Planck simulations, thermal fluctuations, nonlinear/3D dynamics, finite-$Re$ effects, the inertialess PPF centre mode at $\varepsilon \le 10^{-6}$, and laboratory experiments remain open).
- **Headline Answer (within continuum two-fluid theory):** At the physically derived coupling $\gamma_{\mathrm{tf}} = 1$, **no dilute-solution ($\beta \gtrsim 0.01$) bulk or wall-flux-consistent PDI survives** in either Hookean-dumbbell or FENE-P two-fluid PCF or coupled $\varepsilon>0$-base PPF under physically consistent wall boundary conditions (no-flux polymer mass $\hat{\mathbf{n}}\cdot\mathbf{u}_p = 0$ paired with Neumann/zero-flux stress conditions `BC3`, `BC3_tau`, or Dong & Wan's `BC_DW`). However, the question is **sharper and more nuanced** than the preliminary remark in Beneitez, Page & Kerswell (2023, SM; hereafter BPK23):
  1. **Scaling error in BPK23 SM:** BPK23's Supplementary Material writes $\mathbf{u}_p = \mathbf{u} + \gamma \varepsilon Wi(-\nabla n + Wi\nabla\cdot\boldsymbol{\tau})$, inserting a spurious extra factor of $Wi$ relative to the first-principles Hookean-dumbbell derivation ($\gamma_{\mathrm{tf}} = \gamma_{\mathrm{BPK}} Wi$, over-coupling by $4\times$–$1400\times$ over $Wi \in [4, 1400]$, and $8\times$ at the $Wi=8$ melt hit), and omits $1/n$ (irrelevant around $n_b=1$, relevant for variable $n_b(y)$). They also omit $\nabla\cdot(\mathbf{w}\mathbf{C})$ (Model C1 vs Model B) and the conformation-ratio diffusion form $\varepsilon\nabla\cdot[n\nabla(\mathbf{C}/n)]$ (Model C2).
  2. **Exact mechanism & refutation of naive "concentration diffusion stabilizes PDI":** Pure Fickian concentration diffusion ($\nabla^2 n$) leaves single-fluid PDI unchanged to 10 digits. Adding stress-gradient flux to the concentration equation *without* feeding $\mathbf{u}_p$ back into $\mathbf{C}$ ($\gamma_{\mathrm{tf}} = 0$) **amplifies** BPK23 Fig. 1's growth rate by **$493\times$** ($\mathrm{Im}(c): 4.51\times 10^{-5} \to 2.23\times 10^{-2}$). Suppression of PDI comes from the cross-diffusive coupling $\mathbf{C}_b\cdot\nabla\mathbf{w}'$ (which creates a strongly parabolic bulk damping rate $\sim 2\gamma_{\mathrm{tf}} Wi^2 k_x^2$) together with wall boundary conditions, **not** from Fickian smoothing of $n$.
  3. **Exact symbolic bulk parabolicity theorem:** Using SymPy, the $4\times 4$ bulk diffusion symbol $\mathbf{M}(\mathbf{k})$ factors identically into strictly positive real eigenvalues for **Model B**, **Model C1**, and **Model C1 with excluded-volume coupling** $\alpha_{\mathrm{ev}} \ge 0$, proving unconditional linear parabolicity in the bulk. By contrast, **Model C2** (using $\varepsilon\nabla\cdot[n\nabla(\mathbf{C}/n)]$ at fixed $\mathbf{w}$) suffers a **catastrophic bulk Hadamard-type instability** for $q = \gamma_{\mathrm{tf}}\mathbf{k}^\top\mathbf{C}_b\mathbf{k} > 2k^2$ (for oblique modes $k_y \approx 1.50\,Wi\,k_x$, giving max bulk growth rate $4.278$ vs channel $\mathrm{Im}(c) = 4.215$–$4.224$ at $Wi=100, \beta=0.9, \varepsilon=10^{-3}, k_x=1$, and $11.596$ for `Dir_conf`).
  4. **Exact $\varepsilon \to 0$ matched asymptotics (two-fluid generalization of Dong & Wan 2025):** Both Regime I ($Wi = O(1), \bar{k} = \varepsilon^{1/2}k = O(1)$) and Regime II ($Wi \gg 1, \tilde{k} = Wi^{3/2}\varepsilon^{1/2}k = O(1)$) retain $\gamma_{\mathrm{tf}} = O(1)$ **independently of both $\varepsilon$ and $Wi$**. In the dilute Regime III ($\sigma = (1-\beta)/\beta \ll 1, \tilde{k} \sim \sigma^{-3/2}$), relative coupling scales as $\gamma_{\mathrm{tf}}\tilde{k}^{4/3} \sim \gamma_{\mathrm{tf}}\sigma^{-2} \gg 1$, collapsing the PDI feedback and matching our bisected $\gamma_{\mathrm{tf},c} \approx 8.3\times 10^{-5}$ at $\beta=0.95$ ($Wi=200$ and $300$).
  5. **Complete 3-class wall-BC classification at $\gamma_{\mathrm{tf}} = 1$:**
     - **Class 1 (`BC3`, `BC3_tau`, `BC_DW`):** Strictly stable across all tested dilute and concentrated regimes in Model B and Model C1 (224-point exact $\varepsilon\to 0$ Regime I grids, Regime II wavenumbers, coupled $\varepsilon>0$-base PPF, FENE-P, excluded volume $\alpha_{\mathrm{ev}} \in [0, 1000]$, diffusivity ratio $D_n/D_C \in [0.001, 10]$, Navier slip $b \in [0, 0.05]$, and equilibrium wall depletion $n_w \in [0.05, 1]$).
     - **Class 2 (`BC3_conf`: $\partial_y(\mathbf{C}/n)' = 0$):** Stable for all dilute $\beta \ge 0.01$ in Model B and everywhere in Model C1 (and Model A), **but retains a genuine converged concentrated-melt instability in Model B** ($\beta \le 0.005$ at $Wi=8, \bar{k}=0.05$, $\omega_i = 5.205\times 10^{-3}$ at $\varepsilon=10^{-3}$ and $5.208\times 10^{-3}$ at $\varepsilon\to 0$; also a second window at $\beta=0.001, Wi=20, \bar{k}=0.01$), continuously connected to $\gamma_{\mathrm{tf}}=0$ ($\omega_i = 0.0678$) and missed by BPK23 SM's extra $Wi$ factor ($\gamma_{\mathrm{tf},c} = 1.1134$, $\gamma_{\mathrm{BPK},c} = 0.1392$). Killed by $\mathbf{u}_p$-convection (Model C1) or $\alpha_{\mathrm{ev}} \ge 2$.
     - **Class 3 (`BC1`, `BC2`, `BC1_now`, `Dir`, `Dir_conf`):** **Unstable at $\gamma_{\mathrm{tf}} = 1$ via purely $\beta$-independent ($\beta = 1.0$, zero velocity feedback!) boundary-condition instabilities!** For `BC1`/`BC2`, the instability is band-limited with $O(1)$ growth rate as $\varepsilon\to 0$ ($Wi_c(\bar{k}=0.1) = 2.878$ [Model B], $2.963$ [Model C1]; stabilized by FENE-P at $Wi=100, k=1.5$ and by Model A's extra $Wi$). For `BC1_now`/`Dir` ($\omega_i \approx 0.0295\,\gamma_{\mathrm{tf}} Wi^2 \varepsilon k^2$) and `Dir_conf` ($c = \pm 0.35785 + 7.92427i$ at $\beta=0.9$, $\pm 0.35764 + 7.92406i$ at $\beta=1.0$), the growth is violent and worsened by excluded volume.
  6. **Note on BCs:** Because physical polymer solutions experience a non-singular, wall-bounded microstructure, `BC3` ($\partial_y\mathbf{C}' = 0$, which is also the exact zero total conformation flux condition $\hat{\mathbf{n}}\cdot\mathbf{J}_C = 0$ in Model C1) and `BC_DW` suppress PDI completely, whereas artificially imposing vanishing-diffusion (`BC1`/`BC2`) or Dirichlet (`Dir`/`Dir_conf`) conformation BCs creates *new* $\beta=1$ two-fluid instabilities even without any fluid-velocity perturbation.

---

## 1. Literature Triage Through 25 December 2026

We confirmed that PC-015690 has **not** been definitively solved in the published literature up to 25 December 2026. Below, we distinguish papers **read in full** (LaTeX source or extracted PDF text) from those where **only the abstract/metadata was read**.

### Primary sources read in full (LaTeX source or PDF text)
1. **Beneitez, Page & Kerswell (2023)**, *Phys. Rev. Fluids* **8**, L101901 (`arXiv:2210.09961`, DOI `10.1103/physrevfluids.8.l101901`). Full LaTeX source (`prl_sub.tex`, `prl_SM.tex`) read. Poses PDI, reports Fig. 1 benchmark $c = \pm 1.0052607137 + 4.513293285\times 10^{-5}i$, and presents the preliminary two-fluid SM check with $\gamma_{\mathrm{BPK}} < 2\times 10^{-3}$.
2. **Couchman, Beneitez, Page & Kerswell (2024)**, *J. Fluid Mech.* **981**, A2 (`arXiv:2308.14879v2`). PDF text read (intro/summary). Shows inertia enhances PDI and collapses neutral curves via $Sc = 1/(\varepsilon Re)$; explicitly leaves open whether PDI is physical or an artifact of Oldroyd-B/FENE-P.
3. **Lewy & Kerswell (2024)**, *J. Non-Newton. Fluid Mech.* **326**, 105212 (`arXiv:2311.05251`). Full LaTeX source (`formulation.tex`, `discussion.tex`) read. Studies the concentrated limit $\beta/Wi(1-\beta)\to 0$, finds Neumann BCs suppress PDI there, notes PDI lengthscale overlaps $(0.1R, 100R)$ for LDPE melts, and leaves open whether more sophisticated continuum models suppress PDI.
4. **Beneitez, Mrini & Kerswell (2025)**, *J. Non-Newton. Fluid Mech.* (`arXiv:2505.08454v2`). PDF text read (intro/formulation). Shows planar viscoelastic Taylor–Couette flow has no linear instability without diffusion, while implicit numerical diffusion triggers PDI.
5. **Dong & Wan (2025)**, *J. Fluid Mech.* **1020**, A8 (`arXiv:2508.09635`). Full LaTeX source (`PDI-v11.tex`) read. Derives Regimes I–IV asymptotics of single-fluid PDI, lists critical values in Table 1 (`PCF, BC1`: $\beta=0.90 \Rightarrow Wi_c=47.8, \bar{k}_c=0.123$; $\beta=0.95 \Rightarrow Wi_c=95.6, \bar{k}_c=0.116$), and introduces $\partial_y c_{11} = 0,\, c_{12} = c_{22} = 0$ (`BC_DW`) to eliminate single-fluid PDI. Explicitly cannot decide which BCs are physical.

### Recent 2024–2026 papers (abstract/metadata read only — clearly flagged)
6. **Beneitez, Page, Dubief & Kerswell (2024)**, *Phys. Rev. Fluids* **9**, 123302 (`arXiv:2408.11508`, DOI `10.1103/physrevfluids.9.123302`) — title/metadata verified via Crossref and arXiv.
7. **Pandey & Shankar (May 2025)**, *Phys. Rev. Fluids* **10**, 053301 (DOI `10.1103/physrevfluids.10.053301`) — search summary/abstract read. Reports Giesekus anisotropic mobility rapidly suppresses PDI; linear single-fluid study only.
8. **Surya Phani Tej, Mohanty & Shankar (Sep 2025)**, *Proc. R. Soc. A* **481**, 20250455 (DOI `10.1098/rspa.2025.0455`) — Crossref metadata/abstract read. Hoop-stress and PDI competition in viscoelastic Taylor–Couette flow.
9. **Zhang, Li, Zhang, Wang, Liu, Wang & Ding (Aug 2026)**, *Phys. Rev. Fluids* **11**, 083905 (DOI `10.1103/l1vn-44b3`) — search summary read. PDI in viscoelastic Poiseuille flow between slippery walls.
10. **Pandey & Shankar (9 Dec 2026)**, *Ind. Eng. Chem. Res.* **65**(50), 26052–26070 (DOI `10.1021/acs.iecr.6c03777`) — full Crossref abstract read. Three-layer diffusive Oldroyd-B model with near-wall depletion layer ($\sim R_g$) stabilizes short-wavelength PDI but leaves lower-wavenumber instability.
11. **Lewis, Beneitez & Constante-Amores (submitted 10 Dec 2026)**, `arXiv:2612.16063` — full arXiv abstract read. Reports a Navier-slip-induced wall mode ("slip-PDI") in FENE-P PPF leading to ET/EIT; single-fluid only.

No paper found up to 25 Dec 2026 performs a corrected two-fluid linear stability analysis with full boundary-condition classification, exact symbolic parabolicity proofs, matched asymptotics, FENE-P/PPF/depletion extensions, or definitively settles PDI via Brownian/Fokker–Planck simulations or experiments.

---

## 2. First-Principles Two-Fluid Equations & BPK23 SM Scaling Discrepancy

### 2.1 First-principles derivation (Hookean dumbbells)
For a dilute solution of non-interacting Hookean dumbbells with dimensionless number density $n(\mathbf{x}, t)$, average conformation tensor $\mathbf{c}(\mathbf{x}, t)$, and number-density-weighted conformation tensor $\mathbf{C} = n\mathbf{c}$, the dimensionless Helmholtz free-energy density is
$$f(n, \mathbf{c}) = n\left[\ln n - 1 + \frac{1}{2}\bigl(\operatorname{tr}\mathbf{c} - \ln\det\mathbf{c} - 3\bigr)\right] + \frac{\alpha_{\mathrm{ev}}}{2} n^2,$$
where $\alpha_{\mathrm{ev}} \ge 0$ is an optional dimensionless second-virial (excluded-volume) osmotic compressibility coefficient ($\alpha_{\mathrm{ev}} = 0$ for ideal dilute Hookean dumbbells). Writing the polymer stress $\boldsymbol{\tau} = (\mathbf{C} - n\mathbf{I})/Wi$ (with Weissenberg number $Wi = \lambda U_0 / h$, dumbbell diffusivity $\varepsilon = D/(U_0 h)$ where $D = k_B T/\zeta_p$ and $\zeta_p = 2\zeta$ is the dumbbell drag), the thermodynamic osmotic-plus-elastic force per unit volume on the polymer species balances Stokes drag against the solvent:
$$n(\mathbf{u}_p - \mathbf{u}) = \varepsilon\left[-(1 + \alpha_{\mathrm{ev}})\nabla n + Wi\nabla\cdot\boldsymbol{\tau}\right] = \varepsilon\left[\nabla\cdot\mathbf{C} - (2 + \alpha_{\mathrm{ev}})\nabla n\right].$$
(At $\alpha_{\mathrm{ev}} = 0$, note that $-(1)\nabla n + Wi\nabla\cdot[(\mathbf{C}-n\mathbf{I})/Wi] = \nabla\cdot\mathbf{C} - 2\nabla n$, where the factor of 2 combines the ideal translational osmotic pressure $-n\nabla\ln n = -\nabla n$ and the isotropic $-n\mathbf{I}$ part of the dumbbell elastic stress $\boldsymbol{\tau}$.) Defining the general driving force $\mathbf{F} = n^{-1}[-(1+\alpha_{\mathrm{ev}})\nabla n + Wi\nabla\cdot\boldsymbol{\tau}]$ and introducing a diagnostic coupling multiplier $\gamma_{\mathrm{tf}}$ (physical value $\gamma_{\mathrm{tf}} = 1$), the polymer velocity is
$$\mathbf{u}_p = \mathbf{u} + \gamma_{\mathrm{tf}}\varepsilon\mathbf{F} = \mathbf{u} + \frac{\gamma_{\mathrm{tf}}\varepsilon}{n}\bigl[-(1+\alpha_{\mathrm{ev}})\nabla n + Wi\nabla\cdot\boldsymbol{\tau}\bigr].$$
Notice there is **no** extra factor of $Wi$ multiplying $\varepsilon\mathbf{F}$! In addition, polymer mass conservation reads
$$\partial_t n + \nabla\cdot(n\mathbf{u}_p) = 0 \implies \partial_t n + \mathbf{u}\cdot\nabla n = \varepsilon\nabla\cdot\bigl[(1+\alpha_{\mathrm{ev}})\nabla n - Wi\nabla\cdot\boldsymbol{\tau}\bigr],$$
because $n \cdot n^{-1} = 1$ cancels identically in $n(\mathbf{u}_p - \mathbf{u})$ at $\gamma_{\mathrm{tf}} = 1$ (and we retain the parameter $D_n/D_C$ in sensitivity tests). For the conformation tensor, the coupled incompressible inertialess momentum equations are
$$\nabla p = \beta\nabla^2\mathbf{u} + (1-\beta)\nabla\cdot\boldsymbol{\tau} - (1-\beta)\frac{1+\alpha_{\mathrm{ev}}}{Wi}\nabla n, \qquad \nabla\cdot\mathbf{u} = 0,$$
where the isotropic osmotic pressure gradient drops out identically upon taking the curl to eliminate $p$.

### 2.2 Verbatim comparison to BPK23 SM (`prl_SM.tex`, lines 187–215)
BPK23 SM writes:
```latex
\partial_t \C + \mathbf{u}\cdot \nabla \C +\btau = \C \cdot \nabla \mathbf{u}_p + (\nabla \mathbf{u}_p)^{T}\cdot \C + \varepsilon\nabla^{2}\C,
\partial_t n + \mathbf{u}\cdot\nabla n = \varepsilon\nabla \cdot(\nabla n - Wi \nabla \cdot \btau),
\mathbf{u}_p := \mathbf{u} + \gamma \varepsilon Wi (-\nabla n + Wi \nabla \cdot \btau).
```
Three distinct differences appear relative to the first-principles dumbbell equations:
1. **Spurious extra $Wi$ factor (and missing $1/n$):** $\mathbf{u}_p - \mathbf{u}$ carries $\gamma_{\mathrm{BPK}}\varepsilon Wi$ instead of $\gamma_{\mathrm{tf}}\varepsilon/n$. In the linearized system around $n_b = 1$, BPK23's $\gamma_{\mathrm{BPK}}$ corresponds to $\gamma_{\mathrm{tf}} = \gamma_{\mathrm{BPK}} Wi$ — over-coupling the drift by **$4\times$ to $1400\times$** over their stated sweep $Wi \in [4, 1400]$ ($8\times$ at the $Wi = 8$ melt hit); omitting $1/n$ leaves uniform-$n_b$ linearization unchanged but matters for spatially varying $n_b(y)$.
2. **Advection velocity in $\mathbf{C}$:** BPK23 SM advects $\mathbf{C}$ by $\mathbf{u}\cdot\nabla\mathbf{C}$ rather than $\nabla\cdot(\mathbf{u}_p\mathbf{C})$.
3. **Diffusion operator in $\mathbf{C}$:** BPK23 SM uses $\varepsilon\nabla^2\mathbf{C}$ (which is the standard constant-mobility Hookean-dumbbell Fokker–Planck result, i.e. Model C1) rather than the alternative conformation-ratio diffusion operator $\varepsilon\nabla\cdot[n\nabla(\mathbf{C}/n)]$ (tested in Model C2 below).

(Note: older two-fluid references cited inside BPK23's bibliography—Mavrantzas & Beris 1992, Beris & Mavrantzas 1994, Black & Graham 2001—were not opened in full here, so the equations above are derived directly from first principles and compared verbatim against BPK23's opened `prl_SM.tex`.)

### 2.3 Model Hierarchy Compared in This Study
Writing $\mathbf{w} = \mathbf{u}_p - \mathbf{u} = \gamma_{\mathrm{tf}}\varepsilon\mathbf{F}$:
- **SF:** Decoupled single-fluid Oldroyd-B (no $n$ equation, $\mathbf{u}_p = \mathbf{u}$).
- **Model A:** BPK23 SM verbatim ($\gamma_{\mathrm{tf}} = \gamma_{\mathrm{BPK}} Wi$, $\mathbf{u}\cdot\nabla\mathbf{C}$, $\varepsilon\nabla^2\mathbf{C}$).
- **Model B:** Dimensionally corrected ($\gamma_{\mathrm{tf}} = 1$, $\mathbf{u}\cdot\nabla\mathbf{C}$, $\varepsilon\nabla^2\mathbf{C}$).
- **Model C1:** Corrected + full polymer-velocity convection $\nabla\cdot(\mathbf{u}_p\mathbf{C})$ and $\varepsilon\nabla^2\mathbf{C}$ (under which $\partial_y\mathbf{C}' = 0$ is exact zero total flux of $\mathbf{C}$).
- **Model C2:** Corrected + $\nabla\cdot(\mathbf{u}_p\mathbf{C})$ + $\varepsilon\nabla\cdot[n\nabla(\mathbf{C}/n)]$. Specifically at $\gamma_{\mathrm{tf}} = 1, \alpha_{\mathrm{ev}} = 0$, this equals $\nabla\cdot(\mathbf{w}_\sigma\mathbf{C}) + \varepsilon\nabla^2\mathbf{C}$ (where $\mathbf{w}_\sigma = \varepsilon n^{-1}(-\nabla n + \nabla\cdot\mathbf{C})$ is the stress-only drift without the extra $-\nabla n/n$ from $-\mathbf{I}$); for general $\gamma_{\mathrm{tf}}$, the literal $\varepsilon\nabla\cdot[n\nabla(\mathbf{C}/n)]$ operator differs by $(\gamma_{\mathrm{tf}} - 1)$ terms because $\gamma_{\mathrm{tf}}$ does not multiply the diffusion term. (Note that constant-mobility Hookean-dumbbell Fokker–Planck theory yields $\varepsilon\nabla^2\mathbf{C}$, i.e. Model C1.)

---

## 3. Exact Symbolic Bulk Diffusion Symbol Theorem

Consider high-wavenumber bulk plane-wave perturbations $(\mathbf{c}', n') \propto \exp[i(k_x x + k_y y) - \varepsilon\lambda t]$ about uniform shear ($\mathbf{C}_b$ constant, $n_b = 1$, dropping $O(1)$ shear/relaxation terms). Define $k^2 = k_x^2 + k_y^2$, $Q(\mathbf{k}) = \mathbf{k}^\top\mathbf{C}_b\mathbf{k} = C_{xx}k_x^2 + 2C_{xy}k_x k_y + C_{yy}k_y^2$, and $q = \gamma_{\mathrm{tf}} Q \ge 0$. For PCF ($C_{xx}=1+2Wi^2, C_{xy}=Wi, C_{yy}=1$),
$$Q(\mathbf{k}) = (Wi\,k_x + k_y)^2 + (1 + Wi^2)k_x^2 > 0 \qquad (\forall\,\mathbf{k}\neq\mathbf{0}).$$

Using SymPy (`verify_bulk_symbols()` in `run_pc015690.py`), the $4\times 4$ characteristic polynomial $\det(\lambda\mathbf{I} - \mathbf{M}(\mathbf{k}))$ factors **identically** as:

| Model | Exact Characteristic Polynomial $\det(\lambda\mathbf{I} - \mathbf{M}(\mathbf{k}))$ | Determinant $\det\mathbf{M}(\mathbf{k})$ | Bulk Parabolicity |
|---|---|---|---|
| **Model B** | $(\lambda - k^2)(\lambda - k^2 - q)\bigl[\lambda^2 - (2q + 3k^2)\lambda + 2k^4\bigr]$ | $2k^6(k^2 + q)$ | **Strictly parabolic** ($\forall\,\mathbf{k}\neq 0, q \ge 0$) |
| **Model C1** | $(\lambda - k^2)(\lambda - k^2 - q)\bigl[\lambda^2 - (q + 3k^2)\lambda + 2k^4\bigr]$ | $2k^6(k^2 + q)$ | **Strictly parabolic** ($\forall\,\mathbf{k}\neq 0, q \ge 0$) |
| **Model C1 + $\alpha_{\mathrm{ev}}$** | $(\lambda - k^2)(\lambda - k^2 - q)\bigl[\lambda^2 - (q + (3+\alpha_{\mathrm{ev}})k^2)\lambda + (2+\alpha_{\mathrm{ev}})k^4\bigr]$ | $(2+\alpha_{\mathrm{ev}})k^6(k^2 + q)$ | **Strictly parabolic** ($\forall\,\alpha_{\mathrm{ev}} \ge 0$) |
| **Model C2** | $(\lambda - k^2)(\lambda - k^2 - q)\bigl[\lambda^2 - (q + 3k^2)\lambda + (2k^2 - q)k^2\bigr]$ | $-k^4(q - 2k^2)(q + k^2)$ | **ILL-POSED** for $q > 2k^2$! |

*Symbolic verification:* Running `sp.cancel(sp.sympify(diff))` on each of the four stored polynomial difference strings in `data/results.json["sympy_bulk_symbols"]` yields literal **`0`** identically (note `run_pc015690.py` applies `sp.expand(...)`, leaving uncancelled rational terms in `q/Q` that vanish identically upon `sp.cancel`).

**Proof of strict real positivity for Models B, C1, and C1+$\alpha_{\mathrm{ev}}$:** In the quadratic factor $\lambda^2 - B\lambda + C$, we have $B = mq + (3+\alpha_{\mathrm{ev}})k^2 > 0$ ($m=2$ for B, $m=1$ for C1), $C = (2+\alpha_{\mathrm{ev}})k^4 > 0$, and discriminant
$$\Delta = \bigl[mq + (3+\alpha_{\mathrm{ev}})k^2\bigr]^2 - 4(2+\alpha_{\mathrm{ev}})k^4 \ge (1 + \alpha_{\mathrm{ev}})^2 k^4 > 0.$$
Thus all four eigenvalues are strictly **real and positive** for every $\mathbf{k}\neq 0$, $Wi \ge 0$, $\gamma_{\mathrm{tf}} \ge 0$, and $\alpha_{\mathrm{ev}} \ge 0$. For $q \gg k^2$, the roots split into a **fast cross-diffusive branch** $\lambda_{\mathrm{fast}} \sim mq \sim 2m\gamma_{\mathrm{tf}} Wi^2 k_x^2$ (producing a thin skin layer of thickness $\delta_{\mathrm{fast}} \sim \sqrt{\varepsilon/(k\cdot 2\gamma_{\mathrm{tf}} Wi^2)}$) and a **slow concentration-diffusion branch** $\lambda_{\mathrm{slow}} \sim \frac{(2+\alpha_{\mathrm{ev}})k^4}{mq}$, which explains both the strong bulk damping of PDI and the high Chebyshev resolution needed at large $Wi$ and $k$.

**Exact mechanism of Model C2's bulk Hadamard instability:** In Model C2, the constant term of the quadratic is $(2k^2 - q)k^2 < 0$ whenever $q > 2k^2$. For purely streamwise modes ($k_y = 0$), $Q(k_x, 0) = (1 + 2Wi^2)k_x^2$, so at $\gamma_{\mathrm{tf}} = 1$ we have $q > 2k^2 \iff Wi > 1/\sqrt{2}$; for $q \gg k^2$, the negative root approaches $\lambda_- \approx -k^2$ (growth rate $\approx +\varepsilon k^2 - Wi^{-1}$). More severely, **oblique modes** satisfy $k_y^2 - 2Wi\,k_x k_y + (1 - 2Wi^2)k_x^2 < 0$ as soon as $Wi > 1/\sqrt{3}$, remaining inside the unstable cone up to $k_y^{\max} = (Wi + \sqrt{3Wi^2 - 1})k_x \approx 2.732\,Wi\,k_x$ and producing a huge growth rate $\approx 0.43\,\varepsilon Wi^2 k_x^2$ at sub-molecular total wavenumber $(|\mathbf{k}| R_g)^2 = \varepsilon Wi\,k^2 \gtrsim O(1)$ even when $k_x = O(1)$. At $Wi = 100, \varepsilon = 10^{-3}, k_x = 1$, exact maximization of $-\varepsilon\lambda_- - Wi^{-1}$ over $k_y$ yields a peak bulk growth rate of **$4.2782$** at $k_y = 149.94$ ($k^2 = 22{,}483$, $q = 72{,}471$; the $k_y = 0$ mode is stable at $-0.0090$), matching the numerical channel eigenvalues across all 8 non-`Dir_conf` BCs ($\mathrm{Im}(c) = 4.215$–$4.224$) to within **1.5%**! (With `Dir_conf`, $\mathrm{Im}(c) = 11.596$.) Thus naive inclusion of $\varepsilon\nabla\cdot[n\nabla(\mathbf{C}/n)]$ without a corresponding elastic stress-diffusion counterterm is mathematically ill-posed in shear above $Wi = 1/\sqrt{3}$ (and above $Wi = 1/\sqrt{2}$ for $k_y = 0$).

---

## 4. Exact $\varepsilon \to 0$ Matched Asymptotic Scaling

Extending Dong & Wan (2025) to the coupled two-fluid system around the lower wall $y = -1$ (base shear rate $\lambda = U'(-1) = 1$ in PCF, $2$ in PPF; viscosity ratio parameter $\sigma = (1-\beta)/\beta$):

1. **Regime I** ($Wi = O(1)$, $\sigma = O(1)$, $\bar{k} = \varepsilon^{1/2} k = O(1)$, $Y = \varepsilon^{-1/2}(y+1)$, $c = U(-1) + \varepsilon^{1/2} c_1$):
   Writing $\psi' = \varepsilon\hat{\psi}$ ($\hat{u} = -\partial_Y\hat{\psi}$, $\hat{v} = i\bar{k}\hat{\psi}$), the Stokes operator gives $\hat{\mathbf{u}} \sim (\sigma/Wi)\mathbf{c}'$. Meanwhile, in the concentration equation,
   $$i\bar{k}(\lambda Y - c_1)n' + \nabla_Y\cdot(\nabla_Y\cdot\mathbf{c}' - 2\nabla_Y n') = 0,$$
   so $n' = O(\mathbf{c}')$ and the drift velocity $\mathbf{w}' = \varepsilon^{1/2}\gamma_{\mathrm{tf}}\mathbf{F}_Y$ enters the conformation equations through $\mathbf{C}_b\cdot\nabla\mathbf{w}'$ at **$O(\gamma_{\mathrm{tf}} Wi^2)$, completely independent of $\varepsilon$**. This gives the exact $\varepsilon\to 0$ linear wall-layer problem implemented in `build_regime1()`.

2. **Regime II** ($Wi \gg 1$, $\sigma = O(1)$, $\tilde{k} = Wi^{3/2}\varepsilon^{1/2}k = O(1)$, $\tilde{Y} = Wi^{-1/2}Y$, $\tilde{c}_1 = Wi^{-1/2}c_1$):
   The conformation balance gives $c_{yy} = O(1), c_{xy} = O(Wi), c_{xx} = O(Wi^2)$, while $i\bar{k}(\lambda Y - c_1)$, $\partial_Y^2$, and $1/Wi$ all balance at $O(Wi^{-1})$. In the $n$ equation, all three stress-divergence terms balance identically at $O(Wi^{-1})$:
   $$\partial_Y^2 c_{yy} \sim Wi^{-1}, \quad i\bar{k}\partial_Y c_{xy} \sim Wi^{-3/2}Wi^{-1/2}Wi = Wi^{-1}, \quad (i\bar{k})^2 c_{xx} \sim Wi^{-3}Wi^2 = Wi^{-1},$$
   forcing $n' = O(1)$. The drift components satisfy $\hat{w}_x = O(\gamma_{\mathrm{tf}} Wi^{1/2})$ and $\hat{w}_y = O(\gamma_{\mathrm{tf}} Wi^{-1/2})$, which match the Stokes velocity scales $\hat{u} = O(\sigma Wi^{1/2})$ and $\hat{v} = O(\sigma Wi^{-1/2})$. Hence the ratio
   $$\frac{|\mathbf{w}'|}{|\mathbf{u}'|} = O\!\left(\frac{\gamma_{\mathrm{tf}}}{\sigma}\right)$$
   is **strictly independent of both $\varepsilon$ and $Wi$**! This directly refutes BPK23 SM's $\gamma_{\mathrm{BPK}} Wi$ scaling and is confirmed numerically by our bisected $\gamma_{\mathrm{tf},c}$ at $\beta = 0.95$: $8.307\times 10^{-5}$ at $Wi = 200$ versus $8.740\times 10^{-5}$ at $Wi = 300$ (nearly invariant, while $\gamma_{\mathrm{BPK},c}$ shifts by $200/300$).

3. **Dilute Regime III** ($\sigma \ll 1$, $\tilde{k} \sim \sigma^{-3/2} \gg 1$, $\tilde{Y} \sim \tilde{k}^{-1/3}$):
   In the single-fluid Regime III balance ($\breve{\sigma} = \sigma\tilde{k}^{2/3} = O(1)$), normalizing $c_{xx} = O(1)$ yields $\tilde{u} \sim \tilde{k}^{-1/3} c_{xx}$ (balancing $\tilde{k}^{2/3} c_{xx} \sim \tilde{k}\tilde{u}$ and Stokes $\tilde{k}^{2/3}\tilde{u} \sim \sigma\tilde{k}\,c_{xx}$, giving $\tilde{u} \sim \sigma\tilde{k}^{1/3}c_{xx}$ which matches $\tilde{k}^{-1/3}c_{xx}$ at $\sigma\tilde{k}^{2/3} = 1$). By contrast, $\tilde{w}_x = \gamma_{\mathrm{tf}}(i\tilde{k} c_{xx} + \partial_{\tilde{Y}} c_{xy} - 2i\tilde{k} n)$ enters at $O(\gamma_{\mathrm{tf}}\tilde{k} c_{xx})$, so the relative two-fluid coupling scales as
   $$\frac{|\tilde{w}_x|}{|\tilde{u}|} \sim \gamma_{\mathrm{tf}}\tilde{k}^{4/3} \sim \gamma_{\mathrm{tf}}\sigma^{-2} \gg 1.$$
   Thus, in dilute solutions ($\sigma \ll 1$), physical coupling $\gamma_{\mathrm{tf}} = 1$ enforces $i\tilde{k} c_{xx} + \partial_{\tilde{Y}} c_{xy} - 2i\tilde{k} n \to 0$ to leading order and overwhelmingly suppresses the single-fluid PDI feedback mechanism.

---

## 5. Numerical Methods, Benchmarks, 3-Solver Cross-Check & Convergence

All computations are implemented in [`submission/PC-015690/run_pc015690.py`](file://run_pc015690.py) using **three independent discretizations**:
1. **4×4 Stokes-eliminated Chebyshev collocation:** Eliminates $(u, v, p)$ via a coupled 2nd-order $(\psi, \phi)$ biharmonic solve ($O(N^4)$ conditioning instead of $D^4$'s $O(N^8)$), enabling clean residuals down to $10^{-21}$ up to $N = 240$.
2. **7×7 primitive-variable $(u, v, p, c_{xx}, c_{xy}, c_{yy}, n)$ Chebyshev collocation:** Independent uneliminated formulation retaining pressure explicitly.
3. **4th-order finite-difference (`FD4`) solver:** 5-point interior / 6-point one-sided boundary stencils (Fornberg weights) on a $\tanh$-stretched grid ($s = 2.0$, $M = 161, 241$).

In addition, `build_regime1()` solves the exact $\varepsilon \to 0$ semi-infinite wall-layer problem using a **linear** Chebyshev–Gauss–Lobatto grid on $[0, L_{\max}]$ (avoiding rational-map artifacts caught during prototyping; see Sec. 5.4).

### 5.1 Literature Benchmarks (Single-Fluid Limit, $\gamma_{\mathrm{tf}} = 0$)
- **BPK23 Fig. 1** (PCF, `SF`, $Wi = 100, \beta = 0.95, \varepsilon = 10^{-3}, k = 3, \mathrm{BC1}$):
  Target from `prl_sub.tex` line 167: $c = \pm 1.0052607137 + 4.513293285\times 10^{-5}i$.
  - $N = 60$: $1.005260713677 + 4.51329409\times 10^{-5}i$ (res $1.37\times 10^{-16}$)
  - $N = 80$: $1.005260713675 + 4.51329335\times 10^{-5}i$ (res $2.35\times 10^{-16}$)
  - $N = 120$: $1.005260713676 + 4.51329268\times 10^{-5}i$ (res $8.33\times 10^{-17}$)
  - $N = 160$: $1.005260713677 + 4.51329136\times 10^{-5}i$ (res $1.31\times 10^{-16}$)
  (10-digit agreement on $c_r$ and 6–7 digits on $c_i$!)
- **Dong & Wan (2025) Table 1** (PCF, `SF`, `BC1`, $\varepsilon = 10^{-3}$):
  - $\beta = 0.90, \bar{k}_c = 0.123$: $Wi_c = 47.838$ (DW25 $\varepsilon\to 0$: $47.8$).
  - $\beta = 0.95, \bar{k}_c = 0.116$: $Wi_c = 95.603$ (DW25 $\varepsilon\to 0$: $95.6$).
- **Zero-diffusion limit ($\varepsilon = 0$, `SF`, $Wi = 100, \beta = 0.95, k = 3$):** Apparent $\mathrm{Im}(c)$ shrinks monotonically with resolution: $0.014694$ ($N = 80$) $\to$ $0.010562$ ($N = 120$), reproducing the poorly resolved continuous-spectrum artifact noted in BPK23 Fig. 1's caption.

### 5.2 Three-Solver Cross-Check & Full $N$-Convergence Table ($\gamma_{\mathrm{tf}} = 1, \varepsilon = 10^{-3}$)

| Case ($Wi, \beta, k$ or $\bar{k}$) | 4×4 $N=60$ $\mathrm{Im}(c)$ | 4×4 $N=120$ $\mathrm{Im}(c)$ | 4×4 $N=200$ $\mathrm{Im}(c)$ (res) | 7×7 $N=80$ $\mathrm{Im}(c)$ | FD4 $M=241$ $\mathrm{Im}(c)$ |
|---|---|---|---|---|---|
| `B BC3` ($100, 0.9, k=1$) | $-5.413391\times 10^{-3}$ | $-5.413369\times 10^{-3}$ | $-5.41336893\times 10^{-3}$ ($2.1\times 10^{-18}$) | $-5.41336893\times 10^{-3}$ | $-5.41333976\times 10^{-3}$ |
| `B BC_DW` ($100, 0.9, k=1$) | $-7.784329\times 10^{-3}$ | $-7.784326\times 10^{-3}$ | $-7.78432587\times 10^{-3}$ ($2.9\times 10^{-19}$) | $-7.78432587\times 10^{-3}$ | — |
| `B BC1` ($100, 0.9, \bar{k}=0.03$) | $+2.754567\times 10^{-3}$ | $+2.754789\times 10^{-3}$ | $+2.75478892\times 10^{-3}$ ($1.3\times 10^{-18}$) | $+2.75478915\times 10^{-3}$ | — |
| `B BC1` ($100, 1.0, \bar{k}=0.03$) | $+2.754519\times 10^{-3}$ | $+2.754741\times 10^{-3}$ | $+2.75474078\times 10^{-3}$ ($2.8\times 10^{-18}$) | — | $+2.75636821\times 10^{-3}$ |
| `B Dir` ($100, 0.9, k=1$) | $+3.007061\times 10^{-1}$ | $+3.007061\times 10^{-1}$ | $+3.00706114\times 10^{-1}$ ($1.7\times 10^{-19}$) | $+3.00706114\times 10^{-1}$ | — |
| `B Dir_conf` ($100, 0.9, k=1$) | $+7.924346$ | $+7.924272$ | $+7.92427180$ ($2.3\times 10^{-19}$) | — | — |
| `B BC3_conf` ($8, 0.001, \bar{k}=0.05$) | $+3.290234\times 10^{-3}$ | $+3.291853\times 10^{-3}$ | $+3.29185399\times 10^{-3}$ ($1.2\times 10^{-17}$) | $+3.29184759\times 10^{-3}$ | $+3.29098664\times 10^{-3}$ |
| `C1 BC3_conf` ($8, 0.001, \bar{k}=0.05$) | $-2.662201\times 10^{-2}$ | $-2.662465\times 10^{-2}$ | $-2.66246460\times 10^{-2}$ ($1.4\times 10^{-18}$) | — | — |

(Full $N = 60, 80, 120, 160, 200$ rows and $M = 161, 241$ FD4 rows are stored in `data/results.json`; the 4×4 and 7×7 solvers agree to 8–10 digits, and FD4 agrees to 4–5 digits.)

### 5.3 High-$Wi$ / High-$k$ Under-Resolution Trap Caught & Resolved
At $Wi = 1000, \beta = 0.90, \varepsilon = 10^{-3}, k = 8.0$, the fast skin depth $\delta_{\mathrm{fast}} \sim \sqrt{\varepsilon/(k\cdot 2\gamma_{\mathrm{tf}} Wi^2)} \approx 2.5\times 10^{-4}$ is severely under-resolved at $N = 60$, producing spurious positive $\mathrm{Im}(c)$ that vanishes cleanly for $N \ge 100$:

| Model / BC ($Wi=1000, k=8$) | $N = 60$ | $N = 100$ | $N = 150$ | $N = 200$ | $N = 240$ (res) |
|---|---|---|---|---|---|
| `B BC3` | $+9.306\times 10^{-4}$ (spurious) | $-2.661\times 10^{-5}$ | $-1.302\times 10^{-4}$ | $-3.686\times 10^{-4}$ | $-7.276\times 10^{-4}$ ($3.9\times 10^{-19}$) |
| `C1 BC3` | $+1.422\times 10^{-3}$ (spurious) | $-5.462\times 10^{-5}$ | $-2.490\times 10^{-4}$ | $-7.176\times 10^{-4}$ | $-9.663\times 10^{-4}$ ($1.5\times 10^{-20}$) |

Similarly, during initial `Regime II` wavenumber checks, setting a floor `Lmax = max(15.0, 2.5/kbar)` forced $L_{\max} = 15.0$ at $\bar{k} = 5.0$ ($\beta = 0.9998, Wi = 100, \tilde{k} = 5000$), generating a spurious `+5.999e-3` at $N = 70$ that turned strictly negative (`-2.428e-2` at $N=100, L_{\max}=15$; `-8.3985e-2` at $N=80, L_{\max}=1.0$ and $N=120, L_{\max}=1.5$; full $\varepsilon=10^{-3}, N=120$: $\omega_i = -2.485\times 10^{-3}$). Removing the floor to `Lmax = max(0.5, min(60.0, 2.5/kbar))` in `run_pc015690.py` eliminates this trap.

### 5.4 Other Numerical Artifacts Caught During Development
- **Mapping artifact:** `tanh`-stretched global Chebyshev ($s = 2.0, N = 80$) produced a fake centre mode $c = \pm 0.0406 + 0.0111i$ at $Wi=20, \varepsilon=10^{-4}, k=10$ (true unstretched eigenvalue: $\pm 0.9846367 - 3.05\times 10^{-4}i$); global Chebyshev runs therefore use unstretched nodes.
- **Rational semi-infinite map:** Replaced by a linear CGL grid on $[0, L_{\max}]$ with $L_{\max} \sim 2.5/\bar{k}$ and $N=100, 1.3 L_{\max}$ cross-checks on all hits.
- **Inconsistent $\varepsilon = 0$ PPF base state:** Replaced by the coupled $\varepsilon > 0$ steady PPF base state (omitting $w_{b,x}'$; Sec. 8.1).

---

## 6. Three-Class Wall-BC Classification, Surgical Ablation & $\gamma_c$ Audit

All two-fluid BCs impose no-slip/no-penetration on $\mathbf{u}$ and no-flux polymer mass $\hat{\mathbf{n}}\cdot\mathbf{u}_p = 0$ (i.e., $F_y' = 0$ at $y = \pm 1$). The nine conformation BCs tested at $Wi = 100, \varepsilon = 10^{-3}, k = 1.0$ (Fig. 1a) are:
- **Class 1 (zero gradient / DW):** `BC3` ($\partial_y\mathbf{C}' = 0$; exact zero total flux of $\mathbf{C}$ in Model C1), `BC3_tau` ($\partial_y\boldsymbol{\tau}' = 0$), `BC_DW` ($\partial_y C'_{xx} = 0,\, C'_{xy} = C'_{yy} = 0$).
- **Class 2 (conformation-per-chain zero gradient):** `BC3_conf` ($\partial_y(\mathbf{C}/n)' = 0$).
- **Class 3 (vanishing diffusion / Dirichlet):** `BC1` (full PDE with $\varepsilon\nabla^2\mathbf{C} = 0$ at wall), `BC2` ($\varepsilon\partial_{yy}\mathbf{C} = 0$), `BC1_now` ($\varepsilon\nabla^2\mathbf{C} = 0$ and $\mathbf{w}' = 0$ in wall PDE), `Dir` ($\mathbf{C}' = 0$), `Dir_conf` ($(\mathbf{C}/n)' = 0$).

### 6.1 Leading $\mathrm{Im}(c)$ Across All 9 BCs ($Wi = 100, \varepsilon = 10^{-3}, k = 1.0$)

| BC | Class | SF ($\beta=0.9$) | Model A ($\gamma_{\mathrm{BPK}}=1, \beta=0.9$) | Model B ($\gamma_{\mathrm{tf}}=1, \beta=0.9$) | Model C1 ($\gamma_{\mathrm{tf}}=1, \beta=0.9$) | Model B ($\gamma_{\mathrm{tf}}=1, \beta=1.0$) | Model C1 ($\gamma_{\mathrm{tf}}=1, \beta=1.0$) | Model C2 ($\gamma_{\mathrm{tf}}=1, \beta=0.9$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `BC3` | 1 | $+1.494\times 10^{-3}$ | $-2.691\times 10^{-3}$ | $-5.413\times 10^{-3}$ | $-8.186\times 10^{-3}$ | $-5.414\times 10^{-3}$ | $-8.186\times 10^{-3}$ | $+4.215$ |
| `BC3_tau` | 1 | — | $-2.735\times 10^{-3}$ | $-6.286\times 10^{-3}$ | $-1.008\times 10^{-2}$ | $-6.286\times 10^{-3}$ | $-1.008\times 10^{-2}$ | $+4.215$ |
| `BC_DW` | 1 | $-5.276\times 10^{-2}$ | $-2.876\times 10^{-3}$ | $-7.784\times 10^{-3}$ | $-1.139\times 10^{-2}$ | $-7.784\times 10^{-3}$ | $-1.139\times 10^{-2}$ | $+4.224$ |
| `BC3_conf` | 2 | — | $-3.110\times 10^{-3}$ | $-1.355\times 10^{-2}$ | $-1.493\times 10^{-2}$ | $-1.355\times 10^{-2}$ | $-1.493\times 10^{-2}$ | $+4.216$ |
| `BC1` | 3 | $+1.604\times 10^{-3}$ | $-3.685\times 10^{-4}$ | **$+2.655\times 10^{-3}$** | **$+7.891\times 10^{-4}$** | **$+2.655\times 10^{-3}$** | **$+7.892\times 10^{-4}$** | $+4.216$ |
| `BC2` | 3 | $+6.482\times 10^{-4}$ | $-3.958\times 10^{-4}$ | **$+2.409\times 10^{-3}$** | **$+2.735\times 10^{-4}$** | **$+2.409\times 10^{-3}$** | **$+2.735\times 10^{-4}$** | $+4.216$ |
| `BC1_now` | 3 | — | **$+3.363\times 10^{-2}$** | **$+2.980\times 10^{-1}$** | **$+3.171\times 10^{-1}$** | **$+2.978\times 10^{-1}$** | **$+3.165\times 10^{-1}$** | $+4.224$ |
| `Dir` | 3 | $-6.126\times 10^{-3}$ | **$+3.504\times 10^{-2}$** | **$+3.007\times 10^{-1}$** | **$+3.199\times 10^{-1}$** | **$+3.007\times 10^{-1}$** | **$+3.199\times 10^{-1}$** | $+4.224$ |
| `Dir_conf` | 3 | — | **$+2.545\times 10^{-1}$** | **$+7.924$** | **$+8.831$** | **$+7.924$** | **$+8.830$** | $+11.596$ |

**Notice the remarkable $\beta = 0.9$ vs $\beta = 1.0$ identity:** for every single one of the 9 BCs in both Model B and Model C1, the leading eigenvalue at $\beta = 0.9$ agrees with $\beta = 1.0$ (zero velocity perturbation!) to 3–5 significant digits. At physical $\gamma_{\mathrm{tf}} = 1$, the fluid-velocity feedback is negligible compared to the polymer-drift feedback in the wall layer.

![Wall-BC classification and surgical ablation](fig_bc_and_ablation.png)

### 6.2 Surgical Ablation (Fig. 1b)
Switching individual physical couplings on/off cleanly isolates the stabilizing mechanism:

| Case | BPK Fig. 1 (`BC1`, $Wi=100, \beta=0.95, k=3$) $\mathrm{Im}(c)$ | Dilute `BC3` ($Wi=100, \beta=0.90, k=0.8$) $\mathrm{Im}(c)$ | Melt `BC3_conf` ($Wi=8, \beta=0.001, \bar{k}=0.05$) $\mathrm{Im}(c)$ |
|---|---:|---:|---:|
| `SF` (decoupled) | $+4.513\times 10^{-5}$ | $+1.908\times 10^{-3}$ | — |
| Fickian $n$ only (`stress_in_n=0, g=0`) | $+4.513\times 10^{-5}$ | $+1.908\times 10^{-3}$ | $-4.531\times 10^{-2}$ |
| Stress in $n$ (`stress_in_n=1, g=0`) | **$+2.226\times 10^{-2}$ (493×)** | $-4.059\times 10^{-3}$ | $+4.291\times 10^{-2}$ |
| Model B, $\gamma_{\mathrm{tf}} = 10^{-4}$ | $+1.910\times 10^{-2}$ | $-4.806\times 10^{-3}$ | $+4.290\times 10^{-2}$ |
| Model B, $\gamma_{\mathrm{tf}} = 10^{-2}$ | $+3.886\times 10^{-3}$ | $-2.031\times 10^{-2}$ | $+4.230\times 10^{-2}$ |
| Model B, $\gamma_{\mathrm{tf}} = 1$ | $+1.173\times 10^{-3}$ | $-6.172\times 10^{-3}$ | **$+3.292\times 10^{-3}$** |
| Model B, no stress in $n$, $\gamma_{\mathrm{tf}} = 1$ | $+4.513\times 10^{-5}$ | $+1.908\times 10^{-3}$ | $-4.531\times 10^{-2}$ |
| Model B, no conc. in $n$, $\gamma_{\mathrm{tf}} = 1$ | $+1.271\times 10^{-3}$ | $-5.415\times 10^{-3}$ | $-4.560\times 10^{-2}$ |
| Model C1, $\gamma_{\mathrm{tf}} = 1$ | $+3.500\times 10^{-4}$ | $-9.298\times 10^{-3}$ | $-2.662\times 10^{-2}$ |

The ablation is decisive: Fickian $n$-diffusion alone has **zero** effect; turning on $\nabla\cdot\boldsymbol{\tau}$ inside $n$ without $\mathbf{u}_p$ feedback actually **amplifies** `BC1` PDI by $493\times$ (while stabilizing `BC3`); and turning off $\nabla\cdot\boldsymbol{\tau}$ inside $n$ at $\gamma_{\mathrm{tf}} = 1$ restores the exact single-fluid eigenvalue.

### 6.3 Exact Bisected $\gamma_c$ vs BPK23 SM's $\gamma_{\mathrm{BPK}} < 2\times 10^{-3}$
- `BC3` ($\beta = 0.95, Wi = 200, k = 0.6, \varepsilon = 10^{-3}$): $\gamma_{\mathrm{tf},c} = 8.307\times 10^{-5}$ ($\gamma_{\mathrm{BPK},c} = 4.153\times 10^{-7}$).
- `BC3` ($\beta = 0.95, Wi = 300, k = 0.45, \varepsilon = 10^{-3}$): $\gamma_{\mathrm{tf},c} = 8.740\times 10^{-5}$ ($\gamma_{\mathrm{BPK},c} = 2.913\times 10^{-7}$).
- `BC3_conf` melt ($\beta = 0.001, Wi = 8, \bar{k} = 0.05, \varepsilon = 10^{-3}$): **$\gamma_{\mathrm{tf},c} = 1.1134$** ($\gamma_{\mathrm{BPK},c} = 0.1392$).

### 6.4 Global Exact $\varepsilon \to 0$ Regime I Sweep ($\gamma_{\mathrm{tf}} = 1.0$)
Across 224 grid points per model/BC ($\beta \in \{0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.9998\}$, $Wi \in \{4, 8, 20, 50, 100, 300, 1000, 1400\}$, $\bar{k} \in \{0.01, 0.05, 0.15, 0.5\}$), with every candidate $\omega_i > 10^{-6}$ cross-checked at $(N=100, 1.3 L_{\max})$:

| Model / BC | Points | $\max \omega_i$ | Best $(\beta, Wi, \bar{k})$ | Verified hits ($\omega_i > 10^{-6}$) |
|---|---:|---:|---|---:|
| `B BC3` | 224 | $-9.860\times 10^{-4}$ | $(0.001, 1400, 0.05)$ | **0** |
| `B BC3_tau` | 224 | $-9.846\times 10^{-4}$ | $(0.001, 1400, 0.05)$ | **0** |
| `B BC_DW` | 224 | $-1.011\times 10^{-3}$ | $(0.001, 1400, 0.05)$ | **0** |
| `B BC3_conf` | 224 | **$+5.172\times 10^{-3}$** | $(0.001, 8, 0.05)$ | **2** (both $\beta = 0.001$) |
| `C1 BC3` | 224 | $-1.829\times 10^{-3}$ | $(0.01, 1400, 0.01)$ | **0** |
| `C1 BC3_tau` | 224 | $-1.929\times 10^{-3}$ | $(0.001, 1400, 0.05)$ | **0** |
| `C1 BC_DW` | 224 | $-1.949\times 10^{-3}$ | $(0.001, 1400, 0.05)$ | **0** |
| `C1 BC3_conf` | 224 | $-1.939\times 10^{-3}$ | $(0.9998, 1400, 0.05)$ | **0** |

### 6.5 Regime II Wavenumber Check ($\bar{k} = \tilde{k}\,Wi^{-3/2}$, $\gamma_{\mathrm{tf}} = 1.0$)
Across dilute $\beta \in \{0.9, 0.99, 0.9998\}$, $Wi \in \{100, 500, 1400\}$, and $\tilde{k} \in [5, 5000]$ (27 points per model/BC, with `Lmax = max(0.5, min(60.0, 2.5/kbar))`, $N = 70$):

| Model / BC | $\max \omega_i$ | Best $(\beta, Wi, \tilde{k}, \bar{k})$ |
|---|---:|---|
| `B BC3` | $-2.280\times 10^{-4}$ | $(0.9, 1400, 5.0, 9.545\times 10^{-5})$ |
| `B BC_DW` | $-2.837\times 10^{-4}$ | $(0.9, 1400, 5.0, 9.545\times 10^{-5})$ |
| `C1 BC3` | $-2.894\times 10^{-4}$ | $(0.9, 1400, 5.0, 9.545\times 10^{-5})$ |
| `C1 BC_DW` | $-3.770\times 10^{-4}$ | $(0.9, 1400, 5.0, 9.545\times 10^{-5})$ |

All Class 1 models remain strictly stable across every tested Regime II wavenumber.

---

## 7. Characterization of Class 2 (`B BC3_conf` Melt) and Class 3 ($\beta = 1$ `BC1`/`Dir`) Instabilities

![Class 2 melt remnant and Class 3 beta=1 BC1 instability](fig_melt_and_bc1.png)

### 7.1 Class 2: Model B `BC3_conf` Concentrated-Melt Remnant (Fig. 2a–b)
Under `BC3_conf` ($\partial_y(\mathbf{C}/n)' = 0$) in Model B at $\gamma_{\mathrm{tf}} = 1$, a genuine, spectrally converged instability survives for **concentrated melts only** ($\beta \le 0.005$ at $Wi = 8, \bar{k} = 0.05$):
- **$\varepsilon \to 0$ collapse ($Wi=8, \beta=0.001, \bar{k}=0.05$):** $\omega_i = 3.189\times 10^{-3}$ ($\varepsilon=10^{-2}$), $5.205\times 10^{-3}$ ($\varepsilon=10^{-3}$, res $6.3\times 10^{-18}$), $5.229\times 10^{-3}$ ($\varepsilon=10^{-4}$, res $2.2\times 10^{-18}$), $5.208\times 10^{-3}$ ($\varepsilon\to 0$).
- **$\beta$-window ($Wi=8, \bar{k}=0.05$):** $\omega_i = +6.686\times 10^{-3}$ ($\beta=5\times 10^{-4}$), $+5.205\times 10^{-3}$ ($10^{-3}$), $+2.261\times 10^{-4}$ ($5\times 10^{-3}$), $-4.660\times 10^{-4}$ ($6\times 10^{-3}$), $-2.502\times 10^{-3}$ ($0.01$), $-1.634\times 10^{-2}$ ($1.0$).
- **$Wi$-window ($\beta=0.001, \bar{k}=0.05$):** unstable for $6.6 \lesssim Wi \lesssim 9.8$, peaking near $Wi = 8$ ($\omega_i = +5.205\times 10^{-3}$).
- **Continuation to $\gamma_{\mathrm{tf}} = 0$:** smoothly connects to the uncoupled stress-in-$n$ mode ($\omega_i = 0.06785$ at $\gamma_{\mathrm{tf}} = 0$), crossing zero at $\gamma_{\mathrm{tf},c} = 1.1134$ (so Model A's $\gamma_{\mathrm{BPK}} = 1 \Rightarrow \gamma_{\mathrm{tf}} = 8$ completely masks it, giving $\omega_i = -0.03018$).
- **Fragility to missing physics:** Stabilized by **FENE-P**? No — persists across $L_{\max} = 40\text{–}600$ ($\omega_i = +6.441\times 10^{-3}$ at $L_{\max}=40$ to $+5.217\times 10^{-3}$ at $L_{\max}=600$). **Killed** by excluded-volume coupling $\alpha_{\mathrm{ev}} \ge 2$ ($\omega_i = +8.92\times 10^{-4}$ at $\alpha_{\mathrm{ev}}=1$, $-1.017\times 10^{-2}$ at $\alpha_{\mathrm{ev}}=2$) and by $\mathbf{u}_p$-convection in **Model C1** ($\omega_i = -0.04210$).

- **Second Regime I hit ($\beta = 0.001, Wi = 20, \bar{k} = 0.01$):** Independently verified in the full finite-$\varepsilon$ solver — **strictly converged and real** (still strictly inside the concentrated-melt regime $\beta \ll 1$):
  - $\varepsilon = 10^{-3}, k = 0.3162$: $c = 0.86734593 + 5.388795\times 10^{-3}i$, $\omega_i = +1.704087\times 10^{-3}$ ($N = 80, 120$ agree to 6–7 digits).
  - $\varepsilon = 10^{-4}, k = 1.0$: $c = 0.95861416 + 2.052489\times 10^{-3}i$, $\omega_i = +2.052489\times 10^{-3}$ ($N = 80 \to 120$: $+2.05074\times 10^{-3} \to +2.05249\times 10^{-3}$).

### 7.2 Class 3: $\beta = 1$ Boundary-Condition Instabilities (`BC1`, `BC2`, `BC1_now`, `Dir`, `Dir_conf`; Fig. 2c–d)
- **`BC1` at $\beta = 1.0, \gamma_{\mathrm{tf}} = 1.0$ ($\varepsilon \to 0$):**
  - Critical Weissenberg number at $\bar{k} = 0.1$: $Wi_c = 2.878$ (Model B), $2.963$ (Model C1).
  - Peak vs $Wi$ at $\bar{k} = 0.1$: $Wi = 5$ gives $\omega_i = 0.01825$ (Model B), $0.01706$ (Model C1), remaining positive up to $Wi = 1000$ ($3.995\times 10^{-4}$ [B], $7.502\times 10^{-5}$ [C1]).
  - Wavenumber dependence at $Wi = 100$ (Model B): grows like $\sim 8.5\times 10^{-3}\bar{k}^{1/3}$ for $\bar{k} \in [0.001, 0.1]$, peaks at $\omega_i = 5.815\times 10^{-3}$ ($\bar{k} = 3$), remains positive at $\bar{k} = 10$ ($4.339\times 10^{-3}$), and stabilizes by $\bar{k} = 30$ ($-4.051\times 10^{-3}$).
  - Exact $\varepsilon$-collapse ($\beta = 0.9, \bar{k} = 0.03, Wi = 100$): $\omega_i = 2.613418\times 10^{-3}$ ($\varepsilon=10^{-2}$), $2.613422\times 10^{-3}$ ($\varepsilon=10^{-3}$), $2.613426\times 10^{-3}$ ($\varepsilon=10^{-4}$).
- **`Dir` at $\beta = 1.0, \gamma_{\mathrm{tf}} = 1.0, Wi = 100$:** $\omega_i/\bar{k}^2 = 360.3$ ($\bar{k}=0.01$), $301.4$ ($0.03$), $295.3$ ($0.1$), i.e., $\omega_i \approx 0.0295\,\gamma_{\mathrm{tf}} Wi^2\varepsilon k^2$, cutting off between $\bar{k} = 0.1$ and $0.3$ ($\omega_i = -0.0413$ at $\bar{k}=0.3$, $-0.0674$ at $\bar{k}=1.0$). Note this is an *elastic-wall-boundary* instability triggered because setting $\mathbf{C}'=0$ or $\varepsilon\nabla^2\mathbf{C}=0$ directly conflicts with the polymer mass no-flux constraint $F_y' = 0$ across the fast cross-diffusive skin layer.

---

## 8. Extended Physics: PPF, FENE-P, Excluded Volume, $D_n/D_C$, Slip & Wall Depletion

### 8.1 Plane Poiseuille Flow (PPF) with Coupled $\varepsilon > 0$ Base State
In PPF, $\nabla\cdot\boldsymbol{\tau}_b \neq \mathbf{0}$, so the base polymer drift is $w_{b,x} = \gamma_{\mathrm{tf}}\varepsilon Wi\,T_{xy}'(y) \approx -2\gamma_{\mathrm{tf}}\varepsilon Wi$. Consistent linearization of $\mathbf{F} = n^{-1}(-\nabla n + Wi\nabla\cdot\boldsymbol{\tau})$ introduces $-n' w_{b,x}$ inside $\mathbf{w}'$, which cancels $+n' w_{b,x}$ inside $\nabla\cdot(n\mathbf{u}_p)$ while surviving inside $\mathbf{C}\cdot\nabla\mathbf{u}_p'$. Solving the coupled $\varepsilon > 0$ steady base flow ($\beta U'' + (1-\beta)T_{xy}' = -2$, $T_{xy} - \varepsilon Wi\,T_{xy}'' = U'$, $T_{xx} - \varepsilon Wi\,T_{xx}'' = 2Wi\,T_{xy}U'$) with consistent wall BCs is essential: using the inconsistent $\varepsilon = 0$ base state produces huge spurious growth ($\mathrm{Im}(c) = +0.0134$ to $+0.3000$ across all five tested points; Table below, $\beta = 0.90, \gamma_{\mathrm{tf}} = 1.0, N = 100$). *(Caveat: `run_pc015690.py` omits the base-drift shear $w_{b,x}' = \gamma_{\mathrm{tf}}\varepsilon Wi\,T_{xy}''$ from the steady PPF base equations—which doubles the $T_{xy}$ base diffusion coefficient to $2\varepsilon Wi$ for `BC3`, with $\max|w_{b,x}'| = 0.332$ at $Wi=50$ and $0.463$ at $Wi=100, 1000$. An independent 7×7 check by the verifier confirms that restoring $w_{b,x}'$ shifts $c_r$ by $+0.014$ to $+0.037$ and leaves every stability sign unchanged: `B BC3` shifts $-2.83\times 10^{-3} \to -2.94\times 10^{-3}$ [$Wi=50$], $-1.73\times 10^{-3} \to -1.95\times 10^{-3}$ [$100$], $-1.88\times 10^{-4} \to -1.85\times 10^{-4}$ [$1000$]; `C1 BC3` shifts $-6.38\times 10^{-3} \to -6.59\times 10^{-3}$, $-3.58\times 10^{-3} \to -3.91\times 10^{-3}$, $-3.43\times 10^{-4} \to -3.81\times 10^{-4}$; `BC1` is unchanged to 5 digits.)*

| $Wi$ | $\varepsilon$ | $k$ | `SF BC3` $c$ | `SF BC1` $c$ | `B BC3` (exact) $c$ | `C1 BC3` (exact) $c$ | `B BC1` (exact) $c$ | `B BC3` ($\varepsilon=0$ base) $c$ |
|---:|---:|---:|---|---|---|---|---|---|
| 50 | $10^{-3}$ | 1.0 | $+0.0649 + 5.968\times 10^{-3}i$ | $-0.0273 + 2.060\times 10^{-3}i$ | $+0.9082 - 2.831\times 10^{-3}i$ | $+0.9056 - 6.384\times 10^{-3}i$ | $-0.0649 + 1.607\times 10^{-2}i$ | $+0.9297 + 1.338\times 10^{-2}i$ |
| 50 | $10^{-3}$ | 2.0 | $+0.0440 + 3.825\times 10^{-3}i$ | $-0.0191 + 3.634\times 10^{-3}i$ | $+0.9097 - 1.633\times 10^{-3}i$ | $+0.9082 - 3.345\times 10^{-3}i$ | $-0.0732 + 1.166\times 10^{-2}i$ | $+0.9276 + 1.382\times 10^{-2}i$ |
| 100 | $10^{-3}$ | 1.0 | $+0.0533 + 1.053\times 10^{-2}i$ | $-0.0226 + 7.121\times 10^{-3}i$ | $+0.8307 - 1.726\times 10^{-3}i$ | $+0.8291 - 3.578\times 10^{-3}i$ | $-0.1569 + 9.024\times 10^{-3}i$ | $+0.8514 + 3.251\times 10^{-2}i$ |
| 200 | $10^{-4}$ | 2.0 | $+0.0130 + 3.588\times 10^{-3}i$ | $+0.0490 + 3.793\times 10^{-3}i$ | $+0.9635 - 3.898\times 10^{-4}i$ | $+0.9632 - 7.955\times 10^{-4}i$ | $-0.0322 + 3.755\times 10^{-3}i$ | $+1.0376 + 9.960\times 10^{-2}i$ |
| 1000 | $10^{-4}$ | 1.0 | $+0.0113 + 4.706\times 10^{-3}i$ | $+0.0480 + 2.570\times 10^{-2}i$ | $+0.8326 - 1.581\times 10^{-4}i$ | $+0.8324 - 3.552\times 10^{-4}i$ | $-0.1753 + 1.456\times 10^{-2}i$ | $+1.1529 + 3.000\times 10^{-1}i$ |

*(Note on `PPF` $N$-resolution: spot-checking the stiffest point $Wi=1000, \varepsilon=10^{-4}, k=1.0$ at $N=140$ confirms `B BC3` $= +0.832600 - 1.886\times 10^{-4}i$, `C1 BC3` $= +0.832416 - 3.576\times 10^{-4}i$, and `B BC1` $= -0.166666 + 1.004\times 10^{-2}i$ — the exact-base `BC3` stability and `BC1` instability signs are robust, while `B BC1` magnitude shifts ~30% between $N=100$ and $140$ at $Wi=1000$. Note also that using the inconsistent $\varepsilon=0$ PPF base state produces spurious instability at **all five** $(Wi,\varepsilon,k)$ points, from $+0.0134$ up to $+0.3000$, and negative $c_r$ in `B BC1` reflects the backward base polymer drift $w_{b,x} \approx -2\varepsilon Wi < 0$ near the walls.)*

### 8.2 FENE-P Two-Fluid Model ($\beta = 0.90, Wi = 100, \varepsilon = 10^{-3}, k = 1.5, \gamma_{\mathrm{tf}} = 1.0$)
Implemented via the exact $5\times 5$ Stokes-eliminated system (retaining $c_{zz}$ and exact analytic base stretch $f_b = \frac{1}{2}[1 + \sqrt{1 + 8Wi^2/(L_{\max}^2 + 3)}]$):

| $L_{\max}$ | `BC3` $\mathrm{Im}(c)$ | `BC_DW` $\mathrm{Im}(c)$ | `BC1` $\mathrm{Im}(c)$ |
|---:|---:|---:|---:|
| 60 | $-5.546\times 10^{-2}$ | $-3.655\times 10^{-2}$ | $-8.876\times 10^{-3}$ |
| 100 | $-4.998\times 10^{-2}$ | $-3.915\times 10^{-2}$ | $-7.527\times 10^{-3}$ |
| 200 | $-4.464\times 10^{-2}$ | $-3.250\times 10^{-2}$ | $-9.026\times 10^{-3}$ |
| 600 | $-1.633\times 10^{-2}$ | $-1.170\times 10^{-2}$ | $-3.135\times 10^{-4}$ |

Finite extensibility leaves `BC3`/`BC_DW` strongly stabilized and **additionally stabilizes** the `BC1` ($\beta=1$) instability at $Wi = 100, k = 1.5$ for all $L_{\max} \le 600$ (note: it does *not* eliminate the `B BC3_conf` melt remnant at $Wi=8$, Sec. 7.1).

### 8.3 Excluded-Volume Compressibility $\alpha_{\mathrm{ev}}$, Diffusivity Ratio $D_n/D_C$, Navier Slip & Wall Depletion

- **Excluded volume $\alpha_{\mathrm{ev}}$** ($Wi = 100, \beta = 0.90, \varepsilon = 10^{-3}$, Model B, $\gamma_{\mathrm{tf}} = 1$):
  - `BC3` ($k = 0.8$): strictly stable for all $\alpha_{\mathrm{ev}} \in [0, 1000]$ ($\mathrm{Im}(c)$: $-6.17\times 10^{-3} \to -1.16\times 10^{-2} \to -8.94\times 10^{-3}$).
  - `BC1` ($k = 0.9487$): strongly damped from $+2.755\times 10^{-3}$ ($\alpha_{\mathrm{ev}}=0$) to $-4.657\times 10^{-6}$ ($\alpha_{\mathrm{ev}}=100$), with a tiny residual $+1.679\times 10^{-5}$ at $\alpha_{\mathrm{ev}}=1000$ (independently confirmed at $N = 80, 100, 140$: $+1.681\times 10^{-5}, +1.679\times 10^{-5}, +1.664\times 10^{-5}$).
  - `Dir` ($k = 1.0$): **violently destabilized** by osmotic stiffness, growing from $+0.3007$ ($\alpha_{\mathrm{ev}}=0$) to $+3.8061$ ($\alpha_{\mathrm{ev}}=1000$).
- **Diffusivity ratio $D_n/D_C \in [0.001, 10]$** ($Wi = 100, \beta = 0.90, \varepsilon = 10^{-3}$, Model B, $\gamma_{\mathrm{tf}} = 1$):
  - `BC3` ($k = 0.8$) and `BC_DW` ($k = 0.8$): strictly stable across all five decades ($-1.63\times 10^{-3}$ to $-1.04\times 10^{-2}$ and $-1.63\times 10^{-3}$ to $-1.62\times 10^{-2}$).
  - `BC3_conf` ($k = 0.8$): stable up to $D_n/D_C = 1$ ($-1.48\times 10^{-2}$), but **destabilized at $D_n/D_C = 10$** ($c = 1.7963 + 0.2454i$).
  - `BC1` ($k = 1.5$): stabilized at $D_n/D_C = 0.001$ ($-1.669\times 10^{-4}$), unstable for $D_n/D_C \ge 0.01$ ($+3.208\times 10^{-4}$ to $+3.542\times 10^{-3}$).
- **Navier wall slip** ($u \pm b\,\partial_y u = 0$, $Wi = 100, \beta = 0.90, \varepsilon = 10^{-3}, k = 1.0$, $b \in \{0, 0.001, 0.01, 0.05\}$):
  Single-fluid `BC1` is strongly destabilized by slip ($\mathrm{Im}(c): +1.604\times 10^{-3} \to +1.526\times 10^{-2}$ at $b=0.05$, qualitatively consistent with `arXiv:2612.16063`), while single-fluid `BC3` weakens ($+1.494\times 10^{-3} \to +3.163\times 10^{-4}$). In stark contrast, **two-fluid Class 1 (`B BC3`, `B BC_DW`, `C1 BC3`) remain completely locked and stable** (changing by $< 10^{-7}$ across $b \in [0, 0.05]$), and `B BC1` stays frozen at $+2.655\times 10^{-3}$ — direct confirmation of the $\beta = 1$ decoupling.
- **Equilibrium wall depletion layer** ($n_b(y) = 1 - (1-n_w)(e^{-(1-y)/\delta_d} + e^{-(1+y)/\delta_d})$ maintained by a wall potential $V'(y) = -n_b'/n_b$, exact variable-viscosity base $U(y)$ omitting $\varepsilon\mathbf{C}_b''$ and $n_b'$ diffusion in the base state, $Wi = 100, \beta = 0.90, \varepsilon = 10^{-3}$):

| $n_w$ | $\delta_d$ | `BC3` ($\gamma=0, k=0.8$) | `BC3` ($\gamma=1, k=1$) | `BC_DW` ($\gamma=1, k=1$) | `BC1` ($\gamma=1, k=1$) |
|---:|---:|---:|---:|---:|---:|
| 1.00 | 0.05 | $-4.059\times 10^{-3}$ | $-5.413\times 10^{-3}$ | $-7.784\times 10^{-3}$ | $+2.655\times 10^{-3}$ |
| 0.50 | 0.05 | $-1.107\times 10^{-3}$ | $-6.271\times 10^{-3}$ | $-8.879\times 10^{-3}$ | $+2.520\times 10^{-3}$ |
| 0.10 | 0.05 | **$+1.344\times 10^{-3}$** | $-7.101\times 10^{-3}$ | $-9.554\times 10^{-3}$ | $+1.254\times 10^{-3}$ |
| 0.10 | 0.10 | **$+5.372\times 10^{-3}$** | $-7.262\times 10^{-3}$ | $-1.010\times 10^{-2}$ | $+2.061\times 10^{-3}$ |
| 0.05 | 0.05 | $+1.656\times 10^{-3}$ | $-7.143\times 10^{-3}$ | $-9.533\times 10^{-3}$ | **$-9.101\times 10^{-3}$** |

Notice that depletion *destabilizes* uncoupled `BC3` ($\gamma = 0$), yet at physical coupling $\gamma_{\mathrm{tf}} = 1$ it makes Class 1 **even more stable** and even suppresses the `BC1` instability for strong depletion ($n_w = 0.05, \delta_d = 0.05$).

---

## 9. Scope, Weakest Steps & What Remains Open

1. **Exact scope proven:** Our conclusions apply strictly to the linear stability of inertialess ($Re = 0$) 2D PCF and coupled $\varepsilon>0$-base PPF (omitting $w_{b,x}'$; Sec. 8.1) in the continuum two-fluid Hookean-dumbbell (Models A, B, C1, C2) and FENE-P models with isotropic stress diffusion and constant scalar dumbbell friction. We explicitly **do not** claim to disprove PDI in all real polymer solutions.
2. **Weakest step:** The **first-principles physical validity of the continuum two-fluid closure itself at the PDI scale** ($k^{-1} \sim R_g$ at $Wi \gtrsim 100$) — and which wall boundary condition represents a real polymer chain encountering a solid wall (steric depletion, hydrodynamic interactions with the wall, anisotropic mobility, and finite chain-bead resolution). Changing the wall BC moves the system between Class 1 (all stable), Class 2 (melt remnant in Model B only), and Class 3 ($\beta=1$ BC instabilities). Note also that our coupled $\varepsilon > 0$ PPF base state omits $w_{b,x}'$ (verified not to alter stability signs; Sec. 8.1), and our equilibrium wall-depletion solver omits $\nabla\cdot(\mathbf{w}\mathbf{C})$, base-state $\varepsilon\mathbf{C}_b''$ and $n_b'$ diffusion, and conformation-dependent (anisotropic/Giesekus) friction.
3. **Open items left for future work (`still_open`):**
   - Multi-bead kinetic-theory / Fokker–Planck / Brownian-dynamics simulations resolving chains down to $R_g$ near a solid wall (with wall exclusion and hydrodynamic interactions) to test whether real dilute solutions behave like Class 1 or exhibit any near-wall travelling instability;
   - Two-fluid effect on the **physical inertialess PPF centre mode** (Khalid et al. 2021) at $\varepsilon \le 10^{-6}$ (not resolved cleanly in our preliminary $N=160$ check and therefore omitted from claims);
   - Anisotropic/configuration-dependent mobility combined with full two-fluid coupling, thermal fluctuations, 3D perturbations, finite-$Re$ inertial enhancement, and nonlinear saturation;
   - Dedicated laboratory searches for (or exclusion of) the predicted near-wall travelling mode in dilute PCF/PPF.

---

## 10. Reproduction Commands

From the workspace root `` (single-threaded, 1 CPU core, ~13 min total):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015690/run_pc015690.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-015690/make_figures.py
```
Outputs: `submission/PC-015690/data/results.json`, `submission/PC-015690/fig_bc_and_ablation.png`, and `submission/PC-015690/fig_melt_and_bc1.png`.

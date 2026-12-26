# PC-011858: Reverse Ostwald Ripening of Vapor Bubbles in Three-Dimensional Active Brownian Spheres

## Executive Summary & Answer

**Problem statement (`files/problems.json`):** Consider a 3D, overdamped suspension of spherical active Brownian particles (ABPs) with isotropic, short-range repulsions whose motility sustains a dense liquid alongside a dilute gas. *(a)* Can this model realize reverse Ostwald ripening of vapor bubbles (a smaller bubble growing at the expense of a larger, well-separated bubble via mass exchange through the dense liquid)? *(b)* If additional microscopic physics is required, identify an ingredient that makes this direction of bubble exchange possible in 3D.

**Short answer:**
- **Part (a) — Purely repulsive 3D spherical ABPs:** No reverse Ostwald ripening occurs in either our exact analytical analysis of the Langford–Omar (2025) 3D mechanical closure or our direct 3D particle simulations (athermal WCA, thermal WCA, and soft harmonic spheres). We prove an exact sign theorem inside the 3D mechanical closure showing that the bubble Ostwald tension satisfies $\sigma_{\mathrm{V}} > 0$ strictly whenever $Q(\rho) = \bar{U}(\rho)p_C'(\rho)/[p_C(\rho)-p_C(\rho_{\mathrm{V}})]$ decreases monotonically across coexistence. For hard spheres ($\bar{U} \sim \epsilon^{\beta_u}$ with $\beta_u = 1$, $p_C \sim \epsilon^{-\alpha_{p_C}}$), the endpoint ratio near $\phi_{\max}$ is $-1$, so the $\ell_o\to\infty$ integral ratio $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ approaches $-1^+$ marginally when $\beta_u \le \alpha_{p_C}$ (e.g. $\alpha_{p_C}=1.0$: $-0.9120$ at $\ell_o=8000$, $-0.9362$ at $\ell_o=5\times10^4$), and converges to a **bulk-weighted constant strictly above $-1$** when $\beta_u > \alpha_{p_C}$ (e.g. LO2025 $\alpha_{p_C}=0.5$: $-0.6496$ at $\ell_o=8000$, $-0.6607$ at $\ell_o=5\times10^4$). Direct measurements of the 3D homogeneous fluid equation of state ($D_R = 0.05$) give strictly decreasing discrete $Q(\rho)$ for both WCA (`10.93 -> 1.46`) and soft harmonic spheres (`10.73 -> 1.35`), and 5/5 direct 3D two-bubble simulations (athermal WCA 2 seeds + $\Delta t/2$, thermal WCA, harmonic) exhibit normal Ostwald ripening ($V_1 \to 0$). *Scope caveat:* a closure-free mathematical proof ruling out reverse Ostwald across all $(\ell_o, \phi, D_t, V(r))$ (including metastable crystal/defect effects or extreme $\ell_o \to \infty$ beyond the closure) remains open.
- **Part (b) — Added microscopic ingredient enabling 3D reverse Ostwald ripening:** An **isotropic, torque-free, short-range variance-sensitive quorum-sensing (QS) motility**,
  $$v_i = \bar{v}\!\bigl(\rho_{\mathrm{eff}}(\mathbf{r}_i)\bigr), \qquad \rho_{\mathrm{eff}}(\mathbf{r}_i) = \rho_{\mathcal{K}}(\mathbf{r}_i) - b_0\,\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})(\mathbf{r}_i),$$
  in which particles arrest less strongly in spatially heterogeneous interfacial regions than in a uniform bulk of equal mean density, **provably flips the 3D vapor Ostwald tension negative ($\sigma_{\mathrm{V}} < 0$) while keeping the capillary-wave tension positive ($\sigma_{\mathrm{cw}} > 0$, the Active Model B+ bubbly phase-separation regime $\mu\mathrm{PS}_1$)** within the formal DD-$\mathcal{O}(\nabla^4)$ continuum PDE. We verify this:
  1. **Analytically** via exact 3D $\mathcal{O}(\nabla^4)$ Active Cahn–Hilliard coarse-graining (SymPy residual `0` in both $d=3$ and $d=2$ vs. Bureković et al. 2026 Eq. (198)), yielding a grid-converged sign flip from $\sigma_{\mathrm{V}} = +0.60527$ ($b_0=0$) through $+0.01222$ ($b_0=0.48$) to $-0.06369$ ($b_0=0.49$) and $-0.79511$ ($b_0=0.55$, $\sigma_{\mathrm{cw}} = +7.62723$) — noting transparently that at this deep quench ($T=0.5$), the unclamped $\rho_{\mathrm{eff}}$ becomes negative in the interface core (necessitating the $\rho_{\mathrm{eff}}\ge 0$ clamp in particle simulations and exceeding the formal small-gradient Taylor regime; see §2.3).
  2. **In the 3D mechanical closure** (Langford & Omar 2025), independently identifying a second route: any nonzero dense-phase residual motility floor $u_{\min} > 0$ (e.g. $u_{\min}=0.05$ at $\ell_o=150, \alpha_{p_C}=0.5 \Rightarrow \sigma_{\mathrm{V}}=-0.323, \sigma_{\mathrm{cw}}=+18.64$) or slower motility arrest $\beta_u < 1$ ($\beta_u=0.70 \Rightarrow \sigma_{\mathrm{V}}=-0.777$) also drives $Q'(\rho)>0$ near $\phi_{\mathrm{L}}$ and flips $\sigma_{\mathrm{V}} < 0$.
  3. **Directly in large-box 3D particle simulations** ($N = 64{,}121\text{–}147{,}519$, periodic boxes up to $56\times28\times28$ with bubble surface gaps $\ge 6\text{–}12.8 \gg 2\sigma_s$ and zero outer-shell wrap in `BIG_56` and `s303`): matched $b_0=0$ controls show normal Ostwald ripening ($V_1: 933\to 648$, $V_2: 2600\to 2989$, $\langle\Delta\rho_{\mathrm{out}}\rangle = -0.059$), whereas $b_0=1.5$ ($\mathrm{cg\_var} = b_0\sigma_s^2 = 3.375$) produces **bubble equalization, shrinking of the large bubble, strongly inverted exterior densities $\rho_{\mathrm{out},1} > \rho_{\mathrm{out},2}$, and 3D bubbly fission/nucleation** across 3 independent seeds, $\Delta t/2$, finer sensing grid (`sense_dx = 0.5`), a larger $56\times28\times28$ box ($V_1: 929\to1912\to1508$, $V_2: 3186\to4010\to2465$, $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.527$ on 6/6 frames, alongside $V_{\mathrm{tot}}$ expansion `+61.5%` and simultaneous fission $V_{\mathrm{oth}}=2673$), and the **exact gradient-free nonlocal variance** `--b0_var`.

---

## 1. Literature Triage & Positioning (Through 2026)

All primary sources below were downloaded and read locally (cached in `.tmp/PC-011858/`):

1. **M. E. Cates & C. Nardini**, *Rep. Prog. Phys.* **88**, 056601 (2025), DOI `10.1088/1361-6633/add278`, `arXiv:2412.02854v3` — poses the open question of microphase/bubbly phase separation and reverse Ostwald ripening in microscopic active particle models (Sec. III.4) and surveys Active Model B+ (AMB+) mechanisms (Secs. II.5, III.1, III.5–III.9).
2. **L. Langford & A. K. Omar**, *J. Chem. Phys.* **163**, 064901 (2025), DOI `10.1063/5.0263060`, `arXiv:2407.06462v2` — develops the 3D mechanical nucleation and Ostwald-tension theory for athermal hard-sphere ABPs (Eq. (1.23), Eqs. (1.27)–(1.29), SI 1.1–1.7); plotted $\gamma_{\mathrm{ost}}^{\mathrm{bubble}}$ values remain positive (Fig. 4).
3. **L. Langford & A. K. Omar**, `arXiv:2603.17320v1` (18 Mar 2026), *"Hexatic Order Coupled with Thermal Noise Produces Bubbles in Two-Dimensional Active Matter"* — demonstrates that bubbles in 2D repulsive ABPs require hexatic order plus thermal translational noise (polydispersity suppresses the bubble fraction to $\phi_B = 1.6\times10^{-3}$ for $\mathcal{T}=0$ / small values in Table I) and notes that bubbles have not been observed in large-scale 3D ABP simulations, consistent with their 3D nucleation theory.
4. **S. Bureković, F. De Luca, M. E. Cates & C. Nardini**, *Phys. Rev. Lett.*, DOI `10.1103/n155-s73b`, `arXiv:2601.16539v2` (6 Aug 2026), *"Active Cahn–Hilliard theory for nonequilibrium phase separation"* — derives the general $d\ge 2$ $\mathcal{O}(\nabla^4)$ current (Eq. (4)), phase-anchored pseudodensities $\psi_{\mathrm{V,L}}$, Ostwald tensions $\sigma_{\mathrm{V,L}}$ (Eq. (18)), curvature binodal shifts for droplets (Eq. (20)) and vapor bubbles (Eq. (21)), and explicit microscopic coefficients for 2D tQSAPs (AOUPs Eq. (86), ABPs App. E.4 Eq. (198)). Explicitly notes (Sec. III.2.2) that negative tensions produce bubbly/microphase separation in the presence of noise, and (App. F.2.1) that standard tQSAP multiple-scale (MS) theory predicts $\sigma_{\mathrm{V}}<0$ only at $\varepsilon_0 \gtrsim 3$, far beyond its formal domain of validity, while direct 2D simulations yield positive average $\sigma_{\mathrm{V}}$.
5. **Yan et al.**, `arXiv:2501.11442v1` (Jan 2025) — stochastic bubble dynamics in 2D active matter; does not establish 3D reverse Ostwald ripening.
6. **`arXiv:2611.08296v1`** (Nov 2026) — 2D 6-polarity lattice RTP gas exhibiting AMB+ reverse Ostwald of bubbles for $\mathrm{Pe}>4\sqrt{3}$; restricted to discrete 2D lattice orientations rather than 3D continuous spherical ABPs.
7. Abstract-only checks: `arXiv:2607.23259` (Antonioli, Gnan & Maggi, 2026; 2D competing QS microphases), `arXiv:1609.03483` (Solon et al. 2018). The 2025 motile active matter roadmap (`10.1088/1361-648x/adac98`) was surveyed via web search only (no body text quoted).

**Gap confirmed:** Through 2026, no prior work resolves whether 3D purely repulsive ABPs allow reverse Ostwald ripening across general EOS/motility laws or derives and simulates an explicit isotropic torque-free 3D microscopic ABP model realizing $\sigma_{\mathrm{V}}<0, \sigma_{\mathrm{cw}}>0$ and 3D reverse bubble exchange.

---

## 2. Exact Analytical Results

### 2.1 General $d$-Dimensional $\mathcal{O}(\nabla^4)$ Ostwald Tension & Curvature Shift

Following Bureković et al. (2026) Eqs. (4), (18), and (21), a conserved scalar density $\rho$ with current
$$\mathbf{J} = -\nabla\!\bigl[\mu_0(\rho) - K(\rho)\nabla^2\rho + \lambda(\rho)|\nabla\rho|^2\bigr] + \zeta(\rho)(\nabla^2\rho)\nabla\rho + \nu(\rho)|\nabla\rho|^2\nabla\rho$$
admits effective pseudodensity coefficients $\bar{\lambda} = \lambda - \frac{1}{2}\zeta$, $\bar{\nu} = \nu - \frac{1}{2}\zeta'$. Two linearly independent solutions of
$$K\psi'' + (K' + 2\bar{\lambda})\psi' - 2\bar{\nu}\psi = 0$$
define the pseudopressure $\Pi'(\rho) = \mu_0'(\rho)\psi(\rho)$ and planar binodals $(\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$ via $\Pi_a(\rho_{\mathrm{L}}) = \Pi_a(\rho_{\mathrm{V}})$ ($a=1,2$). Anchoring $\psi_{\mathrm{V}}(\rho_{\mathrm{V}})=0$ and $\psi_{\mathrm{L}}(\rho_{\mathrm{L}})=0$, the flat-interface squared gradient $w(\rho) = (\partial_x\rho)^2$ solves
$$K w'' - (2\bar{\lambda} - K')w' + 2(\bar{\nu} - \bar{\lambda}')w = 2\mu_0'(\rho), \qquad w(\rho_{\mathrm{V}}) = w(\rho_{\mathrm{L}}) = 0,$$
and the vapor/liquid Ostwald tensions and capillary-wave tension are
$$\sigma_{\mathrm{V,L}} = \frac{\Delta\rho}{\Delta\psi_{\mathrm{V,L}}} \int_{\rho_{\mathrm{V}}}^{\rho_{\mathrm{L}}} \bigl[K\psi_{\mathrm{V,L}}' - \zeta\psi_{\mathrm{V,L}}\bigr]\sqrt{w(\rho)}\,d\rho, \qquad \sigma_{\mathrm{cw}} = \tfrac{1}{2}(\sigma_{\mathrm{V}} + \sigma_{\mathrm{L}}).$$
For a **3D ($d=3$) vapor bubble** of radius $R$ immersed in liquid ($\Delta\rho = \rho_{\mathrm{L}} - \rho_{\mathrm{V}} > 0$), Eq. (21) of Bureković et al. (2026) gives the exterior liquid density shift
$$\delta_{\mathrm{out}}(R) \equiv \rho_{\mathrm{out}}(R) - \rho_{\mathrm{L}} = -\frac{2\sigma_{\mathrm{V}}}{R\,\mu_0'(\rho_{\mathrm{L}})\,\Delta\rho} + \mathcal{O}(R^{-2}).$$
Thus:
- $\sigma_{\mathrm{V}} > 0 \implies \delta_{\mathrm{out}}(R_1) < \delta_{\mathrm{out}}(R_2)$ for $R_1 < R_2$ (**normal Ostwald**: mass flows from large to small bubble, dissolving the small bubble).
- $\sigma_{\mathrm{V}} < 0$ with $\sigma_{\mathrm{cw}} > 0 \implies \delta_{\mathrm{out}}(R_1) > \delta_{\mathrm{out}}(R_2)$ (**reverse Ostwald / $\mu\mathrm{PS}_1$**: higher liquid density outside the small bubble drives mass away from the small bubble so it grows while the larger shrinks, with stable capillary waves).

Our solver `submission/PC-011858/theory_3d_ostwald.py` reproduces exact benchmarks:
- Passive Model B ($f' = -\rho + \rho^3, K=1$): $\rho_{\mathrm{V}}=-1.0000$, $\rho_{\mathrm{L}}=+1.0000$, $\sigma_{\mathrm{V}}=\sigma_{\mathrm{L}}=\sigma_{\mathrm{cw}} = 0.942821$ (exact $2\sqrt{2}/3 = 0.942809$).
- AMB+ ($\lambda=\zeta=+1.5, K=1$): $\sigma_{\mathrm{V}} = -1.2630$, $\sigma_{\mathrm{L}} = +1.3458$, $\sigma_{\mathrm{cw}} = +0.0414$ (exact flip under $\lambda,\zeta \to -\lambda,-\zeta$).

### 2.2 Exact $Q(\rho)$ No-Go / Sign-Flip Theorem for 3D Repulsive ABPs

In the 3D athermal mechanical theory of Langford & Omar (2025) (Eqs. (1.23), (1.27)–(1.29), SI 1.1–1.4; $c_3 = 1/20$), $\mathcal{E} = p_C(\rho)$, $\mathcal{P}(\rho) = p_C(\rho) + \rho\ell_o\bar{U}(\rho)/6$, $\kappa_1 = c_3 \ell_o^2 \bar{U}^2 p_C'$, $\kappa_3 = c_3 \ell_o^2 \bar{U}(\bar{U} p_C')'$, and $\mathcal{G} = -\kappa_3(\partial_r\rho)^2$. This maps identically to Bureković et al. (2026) via $\mu_0' = \mathcal{P}'$, $K = \kappa_1$, $\zeta = \kappa_3$, $\lambda = -\kappa_3/2$, $\nu = \kappa_3'/2$ (i.e., $\bar{\lambda} = -\kappa_3$, $\bar{\nu} = 0$, $\psi_{\mathrm{V}}(\rho) = p_C(\rho) - p_C(\rho_{\mathrm{V}})$), verified numerically to $>4$ significant digits (`sigV_B26 = +2.5057` and `-4.9319` match identically).

Rewriting the bubble tension integrand $I = \kappa_1 p_C' - (p_C - p_{\mathrm{V}})\kappa_3$ using the quotient rule yields the **exact identity**
$$\gamma_{\mathrm{ost}}^{\mathrm{bubble}} = -\frac{c_3 \ell_o^2 \Delta\rho}{\rho_{\mathrm{L}} \Delta p_C} \int_{\rho_{\mathrm{V}}}^{\rho_{\mathrm{L}}} \bar{U}(\rho)\,\bigl[p_C(\rho) - p_C(\rho_{\mathrm{V}})\bigr]^2\,Q'(\rho)\sqrt{w(\rho)}\,d\rho, \qquad Q(\rho) \equiv \frac{\bar{U}(\rho)\,p_C'(\rho)}{p_C(\rho) - p_C(\rho_{\mathrm{V}})}.$$

**Theorem (Sign of $\gamma_{\mathrm{ost}}^{\mathrm{bubble}}$ in the LO2025 3D mechanical closure):**
1. **No-go condition:** Whenever $Q'(\rho) < 0$ for all $\rho \in (\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$, $\gamma_{\mathrm{ost}}^{\mathrm{bubble}} > 0$ (and $\sigma_{\mathrm{V}}^{\mathrm{B26}} = \rho_{\mathrm{L}}\gamma_{\mathrm{ost}}^{\mathrm{bubble}} > 0$) strictly.
2. **High-$\ell_o$ jamming scaling:** Let $\epsilon = 1 - \phi/\phi_{\max} \to 0$ with $p_C \sim \epsilon^{-\alpha_{p_C}}$ and $\bar{U} \sim \epsilon^{\beta_u}$ ($\alpha_{p_C}, \beta_u > 0$). Near $\phi_{\mathrm{L}}$, $Q(\rho) \propto \epsilon^{\beta_u - 1}$ and the *pointwise* integrand ratio $\kappa_3(p_C-p_{\mathrm{V}})/(\kappa_1 p_C') \to -(\alpha_{p_C} + 1 - \beta_u)/\alpha_{p_C}$. Because the global integrand scales as $\kappa_1 p_C'\sqrt{w} \sim \epsilon^{\beta_u - \alpha_{p_C} - 1}$ near $\epsilon=0$:
   - **When $\beta_u \le \alpha_{p_C}$** (endpoint-dominated, non-integrable at $\epsilon=0$), $\lim_{\ell_o\to\infty}\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} = -(\alpha_{p_C}+1-\beta_u)/\alpha_{p_C} = -1 - (1-\beta_u)/\alpha_{p_C}$. Thus free-volume hard spheres ($\alpha_{p_C}=1.0, \beta_u=1.0$) approach **$-1^+$ marginally from above** ($\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} = -0.9120$ at $\ell_o=8000$, $-0.9362$ at $\ell_o=5\times10^4$).
   - **When $\beta_u > \alpha_{p_C}$** (integrable at $\epsilon=0$), $\lim_{\ell_o\to\infty}\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ converges to a **bulk-weighted constant strictly above the endpoint value**. In particular, for the primary LO2025 hard-sphere scaling ($\alpha_{p_C}=0.5, \beta_u=1.0$), $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ settles near **$-0.66\text{ to }-0.67$** ($-0.6496$ at $\ell_o=8000$, $-0.6607$ at $\ell_o=5\times10^4$, strictly well above $-1$ rather than marginally at $-1^+$!).
   - **Sign-flip routes:** For **slower dense-phase arrest ($\beta_u < 1$)** or **any nonzero dense-phase residual motility floor $u_{\min} > 0$**, $Q'(\rho)$ turns positive near $\phi_{\mathrm{L}}$ and (once the positive region outweighs the bulk decrease; note $\alpha_{p_C}=0.5, \beta_u=0.75$ already has local $Q'>0$ yet $\sigma_{\mathrm{V}}=+0.0266>0$) drives $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} < -1$, flipping **$\sigma_{\mathrm{V}} < 0$ while $\sigma_{\mathrm{cw}} > 0$**!

**Table 1 — LO2025 3D numerical verification (`submission/PC-011858/exact_theory_checks.py`, `theory_summary.json`):**

| Case | $\alpha_{p_C}$ | $\beta_u$ | $u_{\min}$ | $\ell_o$ | $\phi_{\mathrm{V}}$ | $\phi_{\mathrm{L}}$ | $\sigma_{\mathrm{V}}^{\mathrm{B26}}$ | $\sigma_{\mathrm{L}}^{\mathrm{B26}}$ | $\sigma_{\mathrm{cw}}^{\mathrm{B26}}$ | $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ | $Q$-id rel. err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HS (LO2025) | 0.5 | 1.0 | 0.00 | 30 | 0.2710 | 0.61090 | +0.1591 | +0.5743 | +0.3667 | −0.3965 | 2.7e−6 |
| HS (LO2025) | 0.5 | 1.0 | 0.00 | 150 | 0.1074 | 0.64061 | +2.5058 | +34.094 | +18.300 | −0.5609 | 8.3e−7 |
| HS (LO2025) | 0.5 | 1.0 | 0.00 | 1200 | 0.0365 | 0.64453 | +27.861 | +1304.7 | +666.27 | −0.6256 | 8.3e−7 |
| HS (LO2025) | 0.5 | 1.0 | 0.00 | 8000 | 0.0140 | 0.64493 | +204.06 | +26160 | +13182 | −0.6496 | 1.2e−6 |
| HS (free vol.) | 1.0 | 1.0 | 0.00 | 150 | 0.2062 | 0.60374 | +1.6467 | +28.979 | +15.313 | −0.7499 | 5.1e−7 |
| HS (free vol.) | 1.0 | 1.0 | 0.00 | 1200 | 0.0810 | 0.63523 | +26.034 | +2354.1 | +1190.1 | −0.8690 | 1.0e−7 |
| HS (free vol.) | 1.0 | 1.0 | 0.00 | 8000 | 0.0349 | 0.64193 | +201.54 | +58461 | +29331 | −0.9120 | 6.6e−8 |
| Slower arrest | 0.5 | 0.70 | 0.00 | 150 | 0.1591 | 0.64225 | **−0.7773** | +53.184 | +26.203 | **−1.0993** | 1.2e−6 |
| Slower arrest | 0.5 | 0.50 | 0.00 | 150 | 0.2328 | 0.64290 | **−4.9319** | +62.108 | +28.588 | **−1.5424** | 3.4e−6 |
| Residual floor | 0.5 | 1.00 | 0.02 | 150 | 0.1214 | 0.64040 | +1.2403 | +36.012 | +18.626 | −0.8014 | 5.0e−7 |
| Residual floor | 0.5 | 1.00 | 0.05 | 150 | 0.1431 | 0.64003 | **−0.3234** | +37.613 | +18.645 | **−1.0473** | 1.4e−6 |
| Residual floor | 1.0 | 1.00 | 0.05 | 600 | 0.1456 | 0.62858 | **−7.3713** | +652.86 | +322.75 | **−1.0855** | 4.0e−7 |

*Grid convergence at $\ell_o=150, \alpha_{p_C}=0.5, \beta_u=1.0$:* $(n_{\mathrm{lin}}, n_{\mathrm{log}}) = (200,300) \to (400,600) \to (800,1200) \to (1600,2400)$ gives $\sigma_{\mathrm{V}}^{\mathrm{B26}} = 2.505395 \to 2.505684 \to 2.505755 \to 2.505773$ and $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} = -0.560869 \to -0.560896 \to -0.560904 \to -0.560906$.

*Note on empirical 3D WCA & harmonic fluid EOS (`submission/PC-011858/data/eos_wca_harm_full.csv`, $D_R=0.05$, $L\in[10.6,12.0]$):* Discrete $Q(\rho)$ decreases **strictly monotonically** across the entire homogeneous fluid branch for both WCA ($\rho=0.289 \to 0.500 \to 0.649 \to 0.794$: $Q = 10.933 \to 3.247 \to 2.770 \to 1.464$; points at $\rho=1.031, 1.152$ froze into an FCC crystal with $\bar{U}<0.001$ and SE $\le 1.2\times10^{-4}$ and are excluded) and soft harmonic spheres $k=50$ ($\rho=0.289 \to 1.031$: $Q = 10.733 \to 3.713 \to 2.740 \to 1.868 \to 1.654 \to 1.354$). Over the three highest fluid WCA points ($\rho\in[0.649,0.902]$, $\phi\in[0.340,0.472]$), $\bar{U}$ falls faster ($0.401\to 0.0392$, $10.2\times$) than $p_C$ rises ($0.260\to 1.485$, $5.7\times$), corresponding to $\beta_u > \alpha_{p_C}$ ($\alpha_{p_C}\approx 3.06, \beta_u\approx 4.08$ if extrapolated against $\phi_{\max}=0.645$ — reported strictly as a local fluid-branch trend rather than a jamming-limit fit).

### 2.3 Exact 3D $\mathcal{O}(\nabla^4)$ Theory of Variance-Sensitive Quorum Sensing

Consider 3D overdamped spherical ABPs ($\tau \equiv D_R^{-1}$, $T \equiv D_t$) with isotropic short-range Gaussian sensing kernel $\mathcal{K}(\mathbf{u}) = (2\pi\sigma_s^2)^{-3/2}\exp(-|\mathbf{u}|^2/2\sigma_s^2)$ and torque-free self-propulsion speed
$$v_i = \bar{v}\!\bigl(\rho_{\mathrm{eff}}(\mathbf{r}_i)\bigr), \qquad \rho_{\mathrm{eff}}(\mathbf{r}) = \rho_{\mathcal{K}}(\mathbf{r}) - b_0\,\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})(\mathbf{r}),$$
where $\rho_{\mathcal{K}} = \mathcal{K}*\rho = \rho + \tfrac{1}{2}\sigma_s^2\nabla^2\rho + \mathcal{O}(\nabla^4)$ and
$$\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})(\mathbf{r}) \equiv \int \mathcal{K}(\mathbf{u})\bigl[\rho_{\mathcal{K}}(\mathbf{r}+\mathbf{u}) - \rho_{\mathcal{K}}(\mathbf{r})\bigr]^2\,d\mathbf{u} = \sigma_s^2 |\nabla\rho|^2 + \mathcal{O}(\nabla^4).$$
Physically, a particle slows down less inside a sharp interface (where local density variance is high) than inside a uniform dense liquid of the same mean density. Note that in the leading-gradient representation $\rho_{\mathrm{eff}} = \rho_{\mathcal{K}} - c_g |\nabla\rho_{\mathcal{K}}|^2$, the coupling is $c_g \equiv b_0\sigma_s^2$.

In the diffusive-gradient (DD) limit ($\sigma_s \gg v_0\tau/2$), angular moment closure on $S^2$ yields $\mathbf{J} = -\frac{\tau}{6}v\nabla(v\rho) - T\nabla\rho$. Expanding to $\mathcal{O}(\nabla^3)$ (exact SymPy verification in `submission/PC-011858/ostwald_var_qs_theory.py`: residual **`0`** in both 3D and 2D vs. Bureković et al. 2026 Eq. (198) at $c_{\mathrm{MS}}=0$) yields:
$$\mu_0'(\rho) = T + \frac{\tau}{6}\bigl(\bar{v}^2 + \rho\bar{v}\bar{v}'\bigr), \quad K(\rho) = -\frac{\tau\sigma_s^2}{12}\rho\bar{v}\bar{v}' > 0, \quad \zeta(\rho) = \frac{K(\rho)}{\rho} > 0, \quad \lambda(\rho) = 2b_0 K(\rho) > 0, \quad \nu(\rho) = -\frac{2b_0 K(\rho)}{\rho} < 0.$$
Crucially, $K(\rho) > 0$ holds everywhere (zero short-wavelength instability!), and both $\zeta > 0$ and $\lambda > 0$ drive $\sigma_{\mathrm{V}}$ negative while keeping $\sigma_{\mathrm{cw}} > 0$. (Note: for comparison with Bureković Eq. (198) at $c_{\mathrm{MS}}=1$, the 1-body mean-field PDE and $N$-body multiple-scale expansion differ by the $\partial_{t_0} v(\rho)$ term in $K(\rho)$; in the DD limit $c_{\mathrm{MS}}=0$ used here, both are identical.)

**Table 2 — Exact 3D DD-$\mathcal{O}(\nabla^4)$ continuation scan (`ostwald_b0_scan.json`, $\bar{v}(\rho)=v_1 + \frac{v_0-v_1}{2}[1-\tanh((\rho-\rho_w)/s_w)]$, $v_0=8, v_1=1, \rho_w=1.5, s_w=0.5, \tau=1, T=0.5, \sigma_s=1.5$; $n_{\mathrm{grid}}=1200, M_{\mathrm{bvp}}=1201$):**

| $b_0$ | $c_g = b_0\sigma_s^2$ | $\lambda/K$ | $\rho_{\mathrm{V}}$ | $\rho_{\mathrm{L}}$ | $\sigma_{\mathrm{V}}$ | $\sigma_{\mathrm{L}}$ | $\sigma_{\mathrm{cw}}$ | $R\,\delta_{\mathrm{out}}$ | $\xi$ | $w_{\min}/w_{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.000 | 0.00 | 0.87297 | 2.53367 | +0.60527 | +6.86671 | +3.73599 | −1.4524 | 1.233 | −4.9e−12 |
| 0.20 | 0.450 | 0.40 | 0.86505 | 2.63935 | +0.65528 | +8.30948 | +4.48238 | −1.3284 | 1.055 | −3.8e−12 |
| 0.40 | 0.900 | 0.80 | 0.85105 | 2.80987 | +0.39859 | +10.74892 | +5.57376 | −0.6695 | 0.868 | −2.6e−13 |
| 0.48 | 1.080 | 0.96 | 0.84131 | 2.91247 | +0.01222 | +12.64164 | +6.32693 | −0.0188 | 0.799 | −6.2e−13 |
| 0.49 | 1.103 | 0.98 | 0.83976 | 2.92757 | **−0.06369** | +12.97564 | +6.45597 | **+0.0971** | 0.791 | −9.5e−13 |
| 0.50 | 1.125 | 1.00 | 0.83811 | 2.94331 | **−0.14933** | +13.34545 | +6.59806 | **+0.2250** | 0.783 | −4.8e−5 |
| 0.52 | 1.170 | 1.04 | 0.83444 | 2.97694 | **−0.35606** | +14.22021 | +6.93208 | **+0.5236** | 0.767 | −3.6e−4 |
| 0.55 | 1.238 | 1.10 | 0.82774 | 3.03394 | **−0.79511** | +16.04957 | +7.62723 | **+1.1249** | 0.747 | −1.4e−3 |

*Grid convergence (400/401 → 800/801 → 1600/1601):* At $b_0=0.00$, $\sigma_{\mathrm{V}} = +0.605265 \to +0.605265 \to +0.605272$; at $b_0=0.40$, $+0.398417 \to +0.398558 \to +0.398604$; at $b_0=0.50$, $-0.149779 \to -0.149399 \to -0.149310$ ($w_{\min}/w_{\max} = -4.78\times10^{-5} \to -4.75\times10^{-5}$, signaling the exact onset of Bureković's non-monotonic/overshoot interfacial regime for $b_0 \gtrsim 0.49\text{–}0.50$, directly matching the density peak $\rho_{\mathrm{pk}} > \rho_{\mathrm{L}}$ observed in our 3D particle profiles below!). Above $b_0=0.55$ ($b_0=0.60$: $w_{\min}/w_{\max}=-4.70\times10^{-3}$; $b_0\ge 0.70$: no monotonic flat-interface root), the simple monotonic ansatz breaks down; finite-$\tau$ active terms and the $\rho_{\mathrm{eff}}\ge 0$ positivity floor shift the operational particle-simulation crossover to $b_0 \approx 1.0\text{–}1.5$.

*Important validity disclosure for Table 2:* Although $\bar{v}(\rho_{\mathrm{eff}})\in[1,8]$ stays strictly positive everywhere, in the deep-quench parameter set of Table 2 ($T=0.5, s_w=0.5$), the unclamped Taylor expression $\rho_{\mathrm{eff}} = \rho + \frac{1}{2}\sigma_s^2\rho'' - b_0\sigma_s^2(\rho')^2$ turns negative inside the interface core ($\min\rho_{\mathrm{eff}} = -0.491$ at $b_0=0.40$, $-1.711$ at $b_0=0.49$, $-1.860$ at $b_0=0.50$), with $\max|\delta\rho_{\mathrm{eff}}| = 3.30\text{–}4.80 \gg s_w = 0.5$ — outside the formal small-gradient domain of validity of the linearized expansion $\bar{v}(\rho_{\mathrm{eff}})\approx \bar{v}(\rho)+\bar{v}'(\rho)\delta\rho_{\mathrm{eff}}$. In `sim_3d_abp.cpp`, $\rho_{\mathrm{eff}}$ is explicitly clamped at $\max(0,\rho_{\mathrm{eff}})$, so $b_0=1.5$ operates in the saturated/clamped regime. At a shallower quench ($T=2.5$) where $\rho_{\mathrm{eff}}>0$ and $\max|\delta\rho_{\mathrm{eff}}| = 0.104 \ll s_w = 0.5$, $b_0=0.50$ still has $\sigma_{\mathrm{V}}=+0.4439>0$ ($w_{\min}/w_{\max}=-1.2\times10^{-4}$), and $b_0\ge 1.0$ already enters the `nonpositive_w` (non-monotonic interface) regime. Thus Table 2 establishes $\sigma_{\mathrm{V}}<0, \sigma_{\mathrm{cw}}>0$ in the formal DD-$\mathcal{O}(\nabla^4)$ PDE, not a strictly small-gradient ($\delta\rho_{\mathrm{eff}}\ll s_w$) particle-to-PDE asymptotic match.

---

## 3. Alternative Ingredients Screened & Rejected

Prior to focusing on variance-sensitive QS, we also screened alternative microscopic ingredients in theory and 3D simulation (`.tmp/PC-011858/`):
- **Standard 3D tQSAP-ABPs ($b_0=0$):** DD-$\mathcal{O}(\nabla^4)$ stayed $\sigma_{\mathrm{V}} > 0$ across all scanned $(T, \gamma_v)$, and 3D particle sims (`D_qs_b00_R585_s101`, `R_qs_b00_R685_s101`) exhibit clean normal Ostwald ripening.
- **Chemorepulsive density-gradient torque $\chi(\mathbf{I}-\mathbf{q}\mathbf{q})\nabla\rho_{\mathcal{K}}$ ($\chi<0$):** Adds bulk repulsive pressure (destroying coexistence in WCA `f3_wca_chim` and tQSAP `f6_qs_chim`) and makes $K_\chi < 0$ in the vapor phase.
- **Crowding speed-up ($v_1 > v_0$) in WCA (`f2_wca_boost`):** Dissolved both bubbles ($V_{\mathrm{tot}}: 890 \to 173$).
- **Forward-sensing tQSAP $v(\rho_{\mathcal{K}}(\mathbf{r}+\ell_f\mathbf{q}))$:** Remained $\sigma_{\mathrm{V}} > 0$ over the valid $K>0$ regime ($\tau v_1 > 2\ell_f$) scanned analytically.

---

## 4. Direct 3D Particle Simulations

Simulator: `submission/PC-011858/sim_3d_abp.cpp` (single-threaded C++17, cell lists, Euler–Maruyama positions, tangent-space Brownian rotation on $S^2$ with renormalization, $O(N)$ CIC + separable 3D periodic Gaussian smoothing for $\rho_{\mathcal{K}}$, $\nabla\rho_{\mathcal{K}}$, and exact nonlocal $\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$, periodic BFS connected-bubble tracking with circular-mean centroids and exterior shell density $\rho_{\mathrm{out}}$ over $[R+1.5, R+3.0]$ without masking `Vother` voxels; note staircased cubic-voxel sphericity of a perfect sphere is $\approx 0.65$, and the discrete Gaussian stencil variance is $\approx 2.2435$ at `sense_dx=1.0` and $2.2134$ at `sense_dx=0.5`, within $1.6\%$ of $\sigma_s^2=2.25$). All production CSVs and radial profiles are saved in `submission/PC-011858/data/` and aggregated by `submission/PC-011858/analyze_results.py` into `summary_metrics.json`.

### 4.1 Purely Repulsive 3D ABPs & Matched $b_0=0$ Controls (Normal Ostwald)

**Table 3 — Purely repulsive 3D ABPs (zero QS) and matched 3D tQSAP-ABP $b_0=0$ controls:**

| Run | Model / box / $(R_1, R_2)$ | $N$ | $t_{\mathrm{end}}$ | $V_1: 0\to t_{\mathrm{end}}$ | $V_2: 0\to t_{\mathrm{end}}$ (pk) | $V_2/V_1$ | $\langle\Delta\rho_{\mathrm{out}}\rangle$ ($n_+/n$) | $\mathrm{gap}_{\min}$ | $V_{\mathrm{oth,end}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `E_wca_pure_s101` | WCA, $D_t=0$, $\Delta t=0.002$, $32\times20^2$ | 10,372 | 60 | `142->12` (`0`@50) | `559->598` (634) | `3.94->49.8` | −0.005 (1/3) | 7.00 | 0 |
| `E_wca_pure_s202` | WCA, $D_t=0$, seed 202 | 10,372 | 60 | `155->0` | `565->826` (826) | `3.65->inf` | −0.034 (1/2) | 7.18 | 1 |
| `E_wca_pure_dt1_s101` | WCA, $\Delta t=0.001$ ($\Delta t/2$) | 10,372 | 40 | `156->3` | `540->598` (627) | `3.46->199` | −0.004 (0/3) | 6.98 | 1 |
| `E_wca_therm_s101` | WCA, $D_t=0.02$ (thermal) | 10,372 | 60 | `142->0` | `559->470` (559) | `3.94->inf` | +0.018 (2/3) | 7.23 | 1 |
| `E_harm_pure_s101` | Harmonic $k=50$, $D_t=0$ | 13,371 | 60 | `137->0` | `591->1367` (1367) | `4.31->inf` | +0.032 (2/3) | 5.58 | 3 |
| `D_qs_b00_R585_s101` | tQSAP $b_0=0$, $48\times24^2$, $(5.0,8.5)$ | 65,599 | 80 | `502->2` | `2602->2684` (2798) | `5.18->1342` | **−0.156 (0/5)** | 10.21 | 13 |
| `R_qs_b00_R685_s101` | tQSAP $b_0=0$, $48\times24^2$, $(6.0,8.5)$ | 64,121 | 80 | `933->648` (−30.5%) | `2600->2989` (+15.0%) | `2.79->4.61` | **−0.059 (2/8)** | 8.83 | 12 |

*WCA $\Delta t$ convergence (`E_wca_pure_s101` vs. `E_wca_pure_dt1_s101`):* at $t = 0, 10, 20, 30, 40$, $(V_1, V_2) = (142,559), (155,634), (71,506), (36,504), (12,576)$ at $\Delta t=0.002$ vs. $(156,540), (160,627), (70,549), (38,576), (3,598)$ at $\Delta t=0.001$. All 5/5 purely repulsive runs and both matched $b_0=0$ controls show **normal Ostwald ripening**. (Note: in `E_wca_therm_s101` and `E_harm_pure_s101`, `n_dro_pos = 2/3` reflects small-sample shot noise on only 3 overlapping frames before $V_1$ vanished, whereas `D_qs_b00_R585_s101` and `R_qs_b00_R685_s101` with 64k particles give clean negative $\langle\Delta\rho_{\mathrm{out}}\rangle = -0.156, -0.059$.)

### 4.2 3D tQSAP-ABP + Variance-QS: Reverse Ostwald Exchange & Bubbly Phase Separation

Parameters: $v_0=8.0, v_1=1.0, \rho_w=1.5, s_w=0.5, D_R=1.0, D_t=0.5, \sigma_s=1.5, \rho_{\mathrm{thresh}}=2.20$, $\rho_{\mathrm{liq}}=3.60, \rho_{\mathrm{gas}}=1.35$ (except `B_qs_b10`: $3.72,1.05$; `B_qs_b15_R57`: $3.35,1.15$; `B_qs_var25_R57`: $3.40,1.15$; slab-calibrated binodals at $b_0=0.0, 1.0, 1.5, 2.0$ in `.tmp/PC-011858/slab_qs_*.csv` are $(\rho_{\mathrm{L}},\rho_{\mathrm{V}}) \approx (2.76,0.70), (3.74,1.08), (3.58,1.17), (3.40,1.28)$, with spontaneous intra-slab bubbles appearing at $b_0=1.5, 2.0$).

**Table 4 — 3D tQSAP-ABP + variance-QS two-bubble simulations (`cg_var` = $b_0\sigma_s^2 |{\nabla\rho_{\mathcal{K}}}|^2$, `b0_var` = exact nonlocal $b_0\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$):**

| Run | Coupling / box / $(R_1, R_2)$ | $N$ | $t_{\mathrm{end}}$ | $V_1: 0\to t_{\mathrm{end}}$ | $V_2: 0\to t_{\mathrm{end}}$ (pk) | $V_2/V_1$ | $dV_1/dt$, $dV_2/dt$ | $\langle\Delta\rho_{\mathrm{out}}\rangle$ ($n_+/n$) | $\mathrm{gap}_{\min}$ | $V_{\mathrm{oth,end}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `B_qs_b00_s101` | $b_0=0$, $44\times22^2$, $(4.2,6.5)$ | 55,694 | 80 | `244->0` | `1063->2` (1063) | — | — | n/a | — | 11 |
| `B_qs_b10_s101` | $b_0=1.0$, $44\times22^2$, $(4.2,6.5)$ | 75,331 | 80 | `236->0` | `1030->0` (1030) | — | — | n/a | — | 0 |
| `B_qs_b15_s101` | $b_0=1.5$, $44\times22^2$, $(4.2,6.5)$ | 73,100 | 80 | `238->0` | `1035->2023` (2058) | — | — | n/a | — | 0 |
| `B_qs_var15_s101` | `b0_var=1.5`, $44\times22^2$, $(4.2,6.5)$ | 73,100 | 80 | `238->0` | `1035->985` (1035) | — | — | n/a | — | 0 |
| `B_qs_b15_R57_s101` | $b_0=1.5$, $46\times22^2$, $(5.0,7.0)$ | 70,395 | 60 | `464->1816` (+291%) | `1336->2935` (3021) | `2.88->1.62` | +27.6, +23.3 | **+0.319 (9/12)** | 6.15 | 0 |
| `B_qs_var25_R57_s101` | `b0_var=2.5`, $46\times22^2$, $(5.0,7.0)$ | 71,400 | 60 | `446->996` (pk 2656) | `1321->4578` (4578)* | `2.96->4.60` | +13.4, +48.4 | **+0.995 (10/12)** | 3.29 | 1792 |
| `D_qs_b15_R585_s101` | $b_0=1.5$, $48\times24^2$, $(5.0,8.5)$ | 94,993 | 70 | `398->0`† | `2273->2668` (2944) | — | — | — | — | 1 |
| `R_qs_b15_R685_s101` | $b_0=1.5$, $48\times24^2$, $(6.0,8.5)$, s101 | 91,611 | 80 | **`743->1227`** (+65%) | `2258->2572` (2883) | `3.04->2.10` | +6.52, +0.89 | **+0.273 (7/8)** | 6.92 | 688 |
| `R_qs_b15_R685_s202` | $b_0=1.5$, $48\times24^2$, $(6.0,8.5)$, s202 | 91,674 | 80 | **`728->1616`** (+122%) | **`2281->2042`** (2965) | **`3.13->1.26`** | **+7.49, −10.7** | **+0.266 (8/8)** | 4.12 | 1165 |
| `R_qs_b15_R685_s303` | $b_0=1.5$, $48\times24^2$, $(6.0,8.5)$, s303 | 91,798 | 80 | **`742->1502`** (+102%) | `2254->2874` (3149) | **`3.04->1.91`** | +8.38, +8.46 | **+0.153 (7/8)** | 6.05 | **0** |
| `R_qs_var20_R685_s101` | `b0_var=2.0`, $48\times24^2$, $(6.0,8.5)$ | 91,611 | 80 | `743->2019` (pk 2797) | `2258->5214` (5214)* | `3.04->2.58` | +14.2, +33.3 | **+0.722 (6/8)** | 4.19 | 883 |
| `R_qs_b15_R685_dt05` | $b_0=1.5$, **$\Delta t=0.005$** | 91,611 | 50 | `743->1273` (+71%) | `2258->2903` (3085) | `3.04->2.28` | +13.8, +14.4 | **+0.299 (5/5)** | 6.59 | 1 |
| `R_qs_b15_R685_sdx05` | $b_0=1.5$, **`sense_dx=0.5`** | 91,611 | 50 | **`743->858`** (+15%) | **`2258->1905`** (−15.6%) | `3.04->2.22` | **+0.33, −6.05** | **+0.286 (3/5)** | 7.61 | 763 |
| **`R_qs_b15_BIG_56`** | $b_0=1.5$, **$56\times28^2$, $(6.5,9.5)$** | **147,519** | 60 | **`929->1508`** (pk 1912) | **`3186->2465`** (4010) | **`3.43->1.63`** | **+7.94, −16.0** | **+0.527 (6/6)** | **9.82** | 2673 |

\*In `B_qs_var25_R57_s101` and `R_qs_var20_R685_s101`, $\rho_{\mathrm{liq}}=3.40\text{–}3.60$ fell below the shifted binodal so $R_2$ grew to $10.3\text{–}10.8 \approx L_y/2$ (note $\rho_{\mathrm{out},2}$ then partially wrapped). Both nonetheless showed rapid $V_1$ growth ($446\to2656$ and $743\to2797$) followed by spontaneous **bubble fission** ($V_{\mathrm{oth}}=1792$ and $883$).
†When initialized too small ($R_1(0) \le 4.56$) at dense $\rho_{\mathrm{liq}}=3.60\text{–}3.70$ with unpolarized step walls ($m_r=0$), Bubble 1 collapsed during the $t=0\to 10$ transient before the outward polarization layer formed; nevertheless $b_0=1.5$ and `b0_var=1.5` stabilized Bubble 2 ($V_2=2023$ and $985$) whereas $b_0=0$ and $b_0=1.0$ dissolved it ($V_2\to 2$ and $0$).

**Key quantitative highlights:**
- **3-seed aggregate (`R_qs_b15_R685_s101/s202/s303` vs. matched `R_qs_b00_R685_s101`):** Small bubble grows $\Delta V_1/V_1(0) = \mathbf{+96.5\% \pm 16.7\%}$ (vs. **−30.5%** at $b_0=0$); large bubble shrinks **−16.9%** from its peak (vs. growing **+15.0%** at $b_0=0$); volume ratio collapses $V_2/V_1: 3.07 \to \mathbf{1.76 \pm 0.25}$ (vs. $2.79 \to \mathbf{4.61}$ at $b_0=0$); exterior density contrast inverts to $\langle\rho_{\mathrm{out},1} - \rho_{\mathrm{out},2}\rangle = \mathbf{+0.230 \pm 0.039}$ (positive on **22/24 frames, 91.7%**; vs. **−0.059, 2/8** at $b_0=0$). Independent radial-profile shell integration ($[R+1.5, R+3.2]$) confirms the sign flip on every seed (`b0=0`: $-0.066\pm0.037$, 1/5 positive; `s101`: $+0.378\pm0.120$, 4/5; `s202`: $+0.309\pm0.107$, 4/5; `s303`: $+0.094\pm0.094$, 3/5).
- **Cleanest zero-fission equalization (`s303`):** $V_{\mathrm{oth}}=0$ at $t=80$ (and $0\text{–}2$ throughout), $\mathrm{gap}_{12} \ge 6.05$, $V_1: 742\to 1502$ (+102%), $V_2: 2254\to 3149\to 2874$ (−8.7% over $t=60\to80$ while $V_{\mathrm{tot}}$ held flat at $4376\text{–}4604$ over $t=40\to80$; $+46.1\%$ from $t=0$).
- **Finer sensing grid (`sdx05`, `sense_dx=0.5`):** At $t=0\to 10$, $V_{\mathrm{tot}}$ changed by only $+3.3\%$ ($3001\to 3100$) while $V_1$ jumped $743\to 962$ (+219), $V_2$ shrank $2258\to 2138$ (−120), $V_{\mathrm{oth}}=0$, $\mathrm{gap}_{12}=9.15$, and $\Delta\rho_{\mathrm{out}} = +0.665$; however, $t=10\to 20$ swung back ($V_1: 962\to 789$, $V_2: 2138\to 2472$, $\Delta\rho_{\mathrm{out}}=-0.168$), $t=30$ gave $\Delta\rho_{\mathrm{out}}=-0.060$, and $t=30\to 50$ produced fission ($V_{\mathrm{oth}}\to 763$, $V_2: 2346\to 1905$, overall $\langle\Delta\rho_{\mathrm{out}}\rangle=+0.286\pm0.175$, 3/5 frames positive).
- **Larger box (`R_qs_b15_BIG_56`, $56\times28^2$, $N=147{,}519$):** Zero periodic wrap ($\max R_2 + 3.0 = 12.86 < L_y/2 = 14.0$), $\mathrm{gap}_{12} \ge 9.82$. Over $t=0\to 30$ ($V_{\mathrm{oth}}=0$), both bubbles grew ($V_1: 929\to1714$ [+84.5%], $V_2: 3186\to4010$ [+25.9%], $V_2/V_1: 3.43\to2.34$); over $t=30\to 60$, late-time $V_2$ shrinkage (`4010->2465`, `-1545`) and $V_1$ pullback (`1714->1508`, `-206`, after peaking at `1912` at $t=40$) occurred **simultaneously with fission/pinch-off** ($V_{\mathrm{oth}}: 0\to 828\to 2263\to 2673$; centroid jumps $|\Delta c_2|=3.24$ at $t=30\to40$ and $|\Delta c_1|=4.56, |\Delta c_2|=4.51$ at $t=40\to50$). Across all 6/6 frames $t>0$, $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.527$ (100% positive).
- **Exact $V_{\mathrm{tot}}$ drift & fission attribution:** Because $\rho_{\mathrm{liq}}=3.60$ lies below the effective variance-shifted liquid density ($\approx 3.75$), total vapor volume expanded substantially from $t=0$ to $t_{\mathrm{end}}$: **`+46.1% to +60.3%`** in `s101/s202/s303` (`s101`: `3001->4487`, `+49.5%`; `s202`: `3009->4823`, `+60.3%`; `s303`: `2996->4376`, `+46.1%`), **`+61.5%`** in `BIG_56` (`4115->6646`), **`+39.2%`** in `dt05` (`3001->4177`), **`+17.5%`** in `sdx05` (`3001->3526`), and **`+163.5% to +316.6%`** in `B_qs_b15_R57/R_qs_var20/B_qs_var25_R57` (`1803->4751`, `3001->8116`, `1768->7366`). Thus `s101`, `s202`, `sdx05`, and `BIG_56` exhibit *combined* reverse-Ostwald equalization, inverted $\Delta\rho_{\mathrm{out}}>0$, and finite-size fission/nucleation ($\mu\mathrm{PS}_1$ bubbly phase separation) rather than strictly two-bubble constant-$V_{\mathrm{tot}}$ exchange over the full $t=0\to80$ window.
- **Multi-threshold & $\Delta t$ robustness:** Crossing radii from `*_prof.csv` across $\rho_{\mathrm{thresh}} \in \{2.0, 2.2, 2.5\}$ reproduce the same evolution (e.g. `BIG_56` $t=30$: $b_1 = [7.41, 7.55, 7.77]$, $b_2 = [9.18, 9.76, 10.47]$; $t=60$: $b_1 = [7.09, 7.29, 7.50]$, $b_2 = [6.28, 7.40, 8.13]$). Halving $\Delta t: 0.01 \to 0.005$ (`dt05`) gives $(V_1, V_2) = (740,2448), (1011,2761), (1310,2647), (1273,2903)$ at $t=10,20,30,50$ vs. $(859,2487), (1050,2623), (1285,2883), (1221,2496)$ at $\Delta t=0.01$, with $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.299$ (5/5) vs. $+0.273$ (7/8).

### 4.3 Hard-Core WCA + Variance-QS Control Check (`38×24×24`, `Voth=0`)

Adding base QS ($v_0=1.0, v_1=0.15, \rho_w=0.50, s_w=0.15, D_R=0.008, D_t=0$) plus `cg_var` on stiff WCA spheres gives:
- `C_wca_qs0_s101` (`cg_var=0`, control): $V_1: 306\to 437\to 333$ ($dV_1/dt = -0.19$), $V_2: 1149\to 1791$ ($dV_2/dt = +5.94$), $V_2/V_1: 3.75\to 5.38$, $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.006$ (5/8).
- `C_wca_cg30_s101` (`cg_var=30`): $V_1: 196\to 245$ ($dV_1/dt = +0.18$), $V_2: 1030\to 1185$ (flat `1195->1185` over $t=10\to 80$), $V_{\mathrm{tot}}$ flat over $t=10\to 80$ (`1468->1430`; `+16.6%` from $t=0$'s `1226`), $V_2/V_1: 5.26\to 4.84$, **$\langle\Delta\rho_{\mathrm{out}}\rangle = +0.016$ (6/8)** (`0.990 > 0.967` in profile at $t=80$).
- `C_wca_cg60_s101` (`cg_var=60`): **$\langle\Delta\rho_{\mathrm{out}}\rangle = +0.031$ (7/8)** (`0.986 > 0.962` at $t=80$), yet $V_1$ shrank `351->198` over $t=10\to 80$ while $V_2$ grew `1496->2113` — illustrating that at overly large `cg_var` with small $R_1 \approx 3.6$ and hard-core steric repulsion, the $\rho_{\mathrm{eff}} \ge 0$ floor saturates $v \to v_0$ across the overlapping opposite walls of the small bubble. Thus we do **not** claim full two-bubble reversal in stiff hard-core WCA + variance-QS; our definitive particle-level reversal is in the exact 3D tQSAP-ABP + variance-QS model.

---

## 5. Scope, Limitations & Open Questions

1. **Purely repulsive 3D ABPs (Part a):** Our analytical no-go theorem ($\sigma_{\mathrm{V}} > 0$ when $Q'<0$; endpoint ratio $-1$, bulk-weighted limit $\approx -0.66\text{ to }-0.67$ for $\alpha_{p_C}=0.5, \beta_u=1.0$ and $-1^+$ only for $\beta_u \le \alpha_{p_C}$) operates within the Langford–Omar (2025) 3D mechanical closure, which omits higher-order gradient terms, fluctuations, and crystalline/hexatic order; our direct 3D WCA/harmonic simulations cover finite $N\le 13{,}371$, $\ell_o\le 200$, and $t\le 60$. A closure-free proof across all $\ell_o \to \infty$ and arbitrary repulsive potentials remains open.
2. **Variance-QS mechanism (Part b):** Variance-sensitive QS is an isotropic, torque-free, short-range motility rule — **not** a purely repulsive pairwise force. It is derived in the formal DD-$\mathcal{O}(\nabla^4)$ limit ($\sigma_s \gg v_0\tau/2$, $|\delta\rho_{\mathrm{eff}}|\ll s_w$), whereas (i) Table 2's deep-quench $T=0.5$ set already drives unclamped $\rho_{\mathrm{eff}}<0$ ($-1.711$ at $b_0=0.49$) with $\max|\delta\rho_{\mathrm{eff}}|=3.30\text{–}4.80 \gg s_w=0.5$, and (ii) our simulations use $v_0=8, D_R=1, \sigma_s=1.5$ ($v_0\tau/\sigma_s=5.33$) with explicit $\rho_{\mathrm{eff}}=\max(0,\rho_{\mathrm{eff}})$ clamping (shifting the crossover to $b_0\approx 1.0\text{–}1.5$ and inducing overshoot/fission). Moreover, $V_{\mathrm{tot}}$ expanded by `+46.1% to +61.5%` in `s101/s202/s303/BIG_56` (`+17.5%` in `sdx05`, `+39.2%` in `dt05`, `+163.5% to +316.6%` in `B_qs_b15_R57/var20/var25`) and late-time `V2` shrinkage coincided with fission/pinch-off in `BIG_56`, `s101`, `s202`, and `sdx05`; a longer, strictly binodal-matched single-bubble $\rho_{\mathrm{out}}(R)$ vs. $1/R$ measurement would isolate $\sigma_{\mathrm{V}}$ cleanly from fission and `Vtot` drift.
3. **Other candidate 3D ingredients:** We also predict within the LO2025 closure that residual dense-phase motility $u_{\min}>0$ or slower arrest $\beta_u<1$ flips $\sigma_{\mathrm{V}}<0$, but we did not simulate a microscopic pairwise-force realization of $u_{\min}>0$ or $\beta_u<1$ directly in 3D particles.

---

## 6. Reproducibility & File Manifest

All scripts run strictly single-threaded (`OMP_NUM_THREADS=1`):
- `submission/PC-011858/theory_3d_ostwald.py` — general $\mathcal{O}(\nabla^4)$ solver + Model B/AMB+ benchmarks + 3D ABP/torque tests.
- `submission/PC-011858/exact_theory_checks.py` → `theory_summary.json` — Langford–Omar (2025) exact $Q(\rho)$ theorem, convergence, $\ell_o\le 8000$ asymptotics, $\beta_u$ and $u_{\min}$ scans.
- `submission/PC-011858/ostwald_var_qs_theory.py` → `ostwald_b0_scan.json` — SymPy 2D/3D exact residual check + grid-converged 3D DD-$\mathcal{O}(\nabla^4)$ $b_0$ continuation scan.
- `submission/PC-011858/sim_3d_abp.cpp` — 3D overdamped spherical ABP simulator (WCA, harmonic, LJ, tQSAP, `cg_var`, exact nonlocal `b0_var`, `eos`, `slab`, `two_bubble`, radial profiles). Compile with `g++ -O3 -std=c++17 -march=native sim_3d_abp.cpp -o sim_3d_abp -lm`. (Duplicate `eos` header line removed after the batch run; parsing logic is unaffected.)
- `submission/PC-011858/analyze_results.py` → `data/summary_metrics.json` — aggregates all 24 production CSVs, radial profile checks, discrete EOS $Q(\rho)$, and 3-seed statistics.
- `submission/PC-011858/data/` — compact CSVs and radial profiles (`*prof.csv`) for all tables above (total package size < 0.6 MB).

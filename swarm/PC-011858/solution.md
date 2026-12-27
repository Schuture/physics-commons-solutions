# PC-011858: Reverse Ostwald Ripening of Vapor Bubbles in Three-Dimensional Active Brownian Spheres

## Executive Summary & Answer

**Problem statement:** Consider a 3D, overdamped suspension of spherical active Brownian particles (ABPs) with isotropic, short-range repulsions whose motility sustains a dense liquid alongside a dilute gas. *(a)* Can this model realize reverse Ostwald ripening of vapor bubbles (a smaller bubble growing at the expense of a larger, well-separated bubble via mass exchange through the dense liquid)? *(b)* If additional microscopic physics is required, identify an ingredient that makes this direction of bubble exchange possible in 3D.

**Short answer (partial result; continuum-level negative tension only, no particle-level reverse ripening demonstrated):**
- **Part (a) — Purely repulsive 3D spherical ABPs:** No reverse Ostwald ripening occurs in either our exact analytical analysis of the Langford–Omar (2025) 3D mechanical closure or our direct 3D particle simulations (athermal WCA, thermal WCA, and soft harmonic spheres). We prove an exact sign theorem inside the 3D mechanical closure showing that the bubble Ostwald tension satisfies $\sigma_{\mathrm{V}} > 0$ strictly whenever $Q(\rho) = \bar{U}(\rho)p_C'(\rho)/[p_C(\rho)-p_C(\rho_{\mathrm{V}})]$ decreases monotonically across coexistence. For hard spheres ($\bar{U} \sim \epsilon^{\beta_u}$ with $\beta_u = 1$, $p_C \sim \epsilon^{-\alpha_{p_C}}$), the pointwise endpoint ratio near $\phi_{\max}$ is $-1$, so the $\ell_o\to\infty$ integral ratio $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ approaches $-1^+$ marginally when $\beta_u \le \alpha_{p_C}$ (e.g. $\alpha_{p_C}=1.0$: $-0.9120$ at $\ell_o=8000$, $-0.9362$ at $\ell_o=5\times10^4$), and converges to a **bulk-weighted constant strictly above $-1$** when $\beta_u > \alpha_{p_C}$ (e.g. LO2025 $\alpha_{p_C}=0.5$: $-0.6496$ at $\ell_o=8000$, $-0.6607$ at $\ell_o=5\times10^4$). Direct measurements of the 3D homogeneous fluid equation of state ($D_R = 0.05$) give strictly decreasing discrete $Q(\rho)$ for both WCA (`10.93 -> 1.46`) and soft harmonic spheres (`10.73 -> 1.35`), and 5/5 direct 3D two-bubble simulations (athermal WCA 2 seeds + $\Delta t/2$, thermal WCA, harmonic) exhibit normal Ostwald ripening ($V_1 \to 0$). *Scope caveat:* a closure-free mathematical proof ruling out reverse Ostwald across all $(\ell_o, \phi, D_t, V(r))$ (including metastable crystal/defect effects or extreme $\ell_o \to \infty$ beyond the closure) remains open.
- **Part (b) — Candidate 3D continuum routes to $\sigma_{\mathrm{V}} < 0$ (no particle-level reverse Ostwald claimed):**
  1. **Variance-sensitive quorum sensing (QS) in exact 3D $\mathcal{O}(\nabla^4)$ continuum theory:** Consider isotropic, torque-free, short-range motility
     $$v_i = \bar{v}\!\bigl(\rho_{\mathrm{eff}}(\mathbf{r}_i)\bigr), \qquad \rho_{\mathrm{eff}}(\mathbf{r}_i) = \rho_{\mathcal{K}}(\mathbf{r}_i) - b_0\,\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})(\mathbf{r}_i).$$
     *Correction to earlier DD-$\mathcal{O}(\nabla^4)$ claim:* Correcting a sign error in the pseudodensity adjoint ODE ($K\psi'' + (K'+2\bar{\lambda})\psi' + 2\bar{\nu}\psi = 0$, rather than $-2\bar{\nu}\psi$) **withdraws** the earlier DD-$\mathcal{O}(\nabla^4)$ negative tensions ($\sigma_{\mathrm{V}} = -0.064$ at $b_0=0.49$ and $-0.795$ at $b_0=0.55$). In fact, we **prove analytically** (§2.3) that in the diffusive-gradient (DD) limit, $\sigma_{\mathrm{V}} > 0$ and $\sigma_{\mathrm{L}} > 0$ strictly for **all** $b_0 \in \mathbb{R}$ (with strictly positive $w(\rho) > 0$, no clamping).
     *Exact finite-$\tau$ 3D 1-body multiple-scale (MS) $\mathcal{O}(\nabla^4)$ theory:* Retaining the exact finite-persistence ($\tau = D_R^{-1}$) nematic/advective terms breaks the DD pressure-gradient identity and genuinely flips $\sigma_{\mathrm{V}} < 0$ with $\sigma_{\mathrm{cw}} > 0$ and strictly monotonic profiles ($w > 0$, zero clamping):
     - At the **deep quench ($T=0.5$)** used in our particle runs, $\sigma_{\mathrm{V}}$ remains positive through $b_0 = 2.0$ ($+0.24408$) and only turns negative for $b_0 \ge 2.5$ ($\sigma_{\mathrm{V}} = -0.04758$ at $b_0=2.5$, $-0.24159$ at $b_0=3.0$), where **every negative-$\sigma_{\mathrm{V}}$ value has negative $\rho_{\mathrm{eff}}$ inside the interface** ($\min\rho_{\mathrm{eff}} = -17.46$ to $-23.00$, $\max|\delta\rho_{\mathrm{eff}}|/s_w > 41$). Thus **the gradient theory does not support the clamped $T=0.5$ particle model**.
     - At **moderate/shallow quenches ($T=2.0, 3.0$)**, the same finite-$\tau$ 3D 1-body MS $\mathcal{O}(\nabla^4)$ closure yields $\sigma_{\mathrm{V}} < 0, \sigma_{\mathrm{cw}} > 0$ with **strictly positive $\rho_{\mathrm{eff}} \ge \rho_{\mathrm{V}} > 0$ everywhere** and strictly monotonic $w > 0$ (e.g., $T=2.0, b_0=6.0$: $\sigma_{\mathrm{V}} = -0.09032, \sigma_{\mathrm{cw}} = +0.24986, \min\rho_{\mathrm{eff}} = +1.2199$; $T=3.0, b_0=10.0$: $\sigma_{\mathrm{V}} = -0.03596, \sigma_{\mathrm{cw}} = +0.07429, \min\rho_{\mathrm{eff}} = +1.3038$, with small-gradient ratios $\max|\delta\rho_{\mathrm{eff}}|/s_w = 0.151$, $\sigma_s/\xi = 0.23$, $\ell_p(\rho_{\mathrm{mid}})/\xi = 0.26$). Independent real-space 3D spherical bubble $J_r = 0$ solutions ($R=100, 200, 400$; residual $<5\times10^{-10}$, without assuming monotonicity) confirm the positive curvature shift $R\,\delta_{\mathrm{out}}(R) \to +0.0851$ ($T=2, b_0=6$) and $+0.0479$ ($T=3, b_0=10$). This shallow-quench regime has not been demonstrated in 3D particles because $|\delta_{\mathrm{out}}| \lesssim 10^{-2}$ at accessible $R$ lies below finite-$N$ shot noise.
  2. **Mechanical-closure route (Langford & Omar 2025):** Within the 3D mechanical closure, any nonzero dense-phase residual motility floor $u_{\min} > 0$ (e.g., $u_{\min}=0.05$ at $\ell_o=150, \alpha_{p_C}=0.5 \Rightarrow \sigma_{\mathrm{V}}=-0.323, \sigma_{\mathrm{cw}}=+18.64$) or slower motility arrest $\beta_u < 1$ ($\beta_u=0.70 \Rightarrow \sigma_{\mathrm{V}}=-0.777$) also drives $Q'(\rho)>0$ near $\phi_{\mathrm{L}}$ and flips $\sigma_{\mathrm{V}} < 0$ (not simulated in particles).
  3. **3D particle diagnostics (particle-level reverse-Ostwald claim withdrawn):** We **withdraw** the earlier claim of particle-level two-bubble reverse Ostwald ripening. In the original underdense $T=0.5, b_0=1.5$ runs ($\rho_{\mathrm{liq}}=3.60$), total vapor grew by $+46.1\%$ to $+60.3\%$ and $V_2$ ended larger than $V_2(0)$ in two seeds while fissioning in the third. New binodal-matched $T=0.5$ simulations ($48\times24^2$, $(R_1,R_2)=(5.8,8.0)$) show textbook normal Ostwald ripening at $b_0=0$ (2 seeds: $V_1: 846\to 7$ and $786\to 102$, $\Delta\rho_{\mathrm{out}}<0$ on 17/17 frames) and at $b_0=1.25$ ($V_1: 742\to 27, V_2: 2031\to 2423, V_{\mathrm{oth}}\le 5$, $\Delta\rho_{\mathrm{out}}<0$ on 6/6 frames). At the clamping-dominated threshold $b_0=1.42$ ($\rho_{\mathrm{liq}}=3.89$, 3 seeds) and matched $b_0=1.50$ ($\rho_{\mathrm{liq}}=3.83\text{–}3.85$), clamping arrests small-bubble collapse and inverts $\langle\rho_{\mathrm{out},1}-\rho_{\mathrm{out},2}\rangle > 0$, but does **not** give reproducible fission-free constant-volume reverse exchange: across three $b_0=1.42$ seeds, one equalizes cleanly (`s202`: $\Delta V_{\mathrm{tot}}=+2.1\%$, $V_{\mathrm{oth}}\le 5$, $V_1: 687\to 1003$, $V_2: 2000\to 1740$), one ends with $V_2(100)=2147 > V_2(0)=2006$ (`s303`, $V_{\mathrm{oth}}=0$, $\Delta V_{\mathrm{tot}}=+12.0\%$), and one fissions (`s404`, $V_{\mathrm{oth}}=924$); matched $b_0=1.50$ runs suppress $V_{\mathrm{tot}}$ drift ($-2.6\%, -6.5\%$) but still exhibit transient pinch-off ($V_{\mathrm{oth,max}}=421, 221$).

---

## 1. Literature Triage & Positioning (Through 2026)

1. **M. E. Cates & C. Nardini**, *Rep. Prog. Phys.* **88**, 056601 (2025), DOI `10.1088/1361-6633/add278`, `arXiv:2412.02854v3` — poses the open question of microphase/bubbly phase separation and reverse Ostwald ripening in microscopic active particle models (Sec. III.4) and surveys Active Model B+ (AMB+) mechanisms (Secs. II.5, III.1, III.5–III.9).
2. **L. Langford & A. K. Omar**, *J. Chem. Phys.* **163**, 064901 (2025), DOI `10.1063/5.0263060`, `arXiv:2407.06462v2` — develops the 3D mechanical nucleation and Ostwald-tension theory for athermal hard-sphere ABPs (Eq. (1.23), Eqs. (1.27)–(1.29), SI 1.1–1.7); plotted $\gamma_{\mathrm{ost}}^{\mathrm{bubble}}$ values remain positive (Fig. 4).
3. **L. Langford & A. K. Omar**, `arXiv:2603.17320v1` (18 Mar 2026), *"Hexatic Order Coupled with Thermal Noise Produces Bubbles in Two-Dimensional Active Matter"* — demonstrates that bubbles in 2D repulsive ABPs require hexatic order plus thermal translational noise and notes that bubbles have not been observed in large-scale 3D ABP simulations, consistent with their 3D nucleation theory.
4. **S. Bureković, F. De Luca, M. E. Cates & C. Nardini**, *Phys. Rev. Lett.*, DOI `10.1103/n155-s73b`, `arXiv:2601.16539v2` (6 Aug 2026), *"Active Cahn–Hilliard theory for nonequilibrium phase separation"* — derives the general $d\ge 2$ $\mathcal{O}(\nabla^4)$ current (Eq. (4)), phase-anchored pseudodensities $\psi_{\mathrm{V,L}}$, Ostwald tensions $\sigma_{\mathrm{V,L}}$ (Eq. (18)), curvature binodal shifts for droplets (Eq. (20)) and vapor bubbles (Eq. (21)), and explicit microscopic coefficients for 2D tQSAPs (AOUPs Eq. (86), ABPs App. E.4 Eq. (198)). Notes (App. F.2.1) that standard 2D tQSAP multiple-scale theory predicts $\sigma_{\mathrm{V}}<0$ only far outside its formal validity domain ($\varepsilon_0 \gtrsim 3$), while direct 2D simulations yield positive average $\sigma_{\mathrm{V}}$.
5. **Yan et al.**, `arXiv:2501.11442v1` (Jan 2025) — stochastic bubble dynamics in 2D active matter; does not establish 3D reverse Ostwald ripening.
6. **`arXiv:2611.08296v1`** (Nov 2026) — 2D 6-polarity lattice RTP gas exhibiting AMB+ reverse Ostwald of bubbles for $\mathrm{Pe}>4\sqrt{3}$; restricted to discrete 2D lattice orientations rather than 3D continuous spherical ABPs.
7. Abstract-only checks: `arXiv:2607.23259` (Antonioli, Gnan & Maggi, 2026; 2D competing QS microphases), `arXiv:1609.03483` (Solon et al. 2018). The 2025 motile active matter roadmap (`10.1088/1361-648x/adac98`) was surveyed via web search only.

---

## 2. Exact Analytical Results

### 2.1 General $d$-Dimensional $\mathcal{O}(\nabla^4)$ Ostwald Tension & Corrected Adjoint ODE

Following Bureković et al. (2026) Eqs. (4), (18), and (21), a conserved scalar density $\rho$ with current
$$\mathbf{J} = -\nabla\!\bigl[\mu_0(\rho) - K(\rho)\nabla^2\rho + \lambda(\rho)|\nabla\rho|^2\bigr] + \zeta(\rho)(\nabla^2\rho)\nabla\rho + \nu(\rho)|\nabla\rho|^2\nabla\rho$$
admits effective pseudodensity coefficients $\bar{\lambda} = \lambda - \frac{1}{2}\zeta$, $\bar{\nu} = \nu - \frac{1}{2}\zeta'$. For a flat stationary interface ($J_x = 0$), writing $w(\rho) = (\partial_x\rho)^2$ (so $\rho'' = \frac{1}{2}w'(\rho)$ and $\rho''' = \frac{1}{2}w''(\rho)\rho'$) converts $J_x/\rho' = 0$ into the linear second-order ODE
$$\mathcal{L}[w] \equiv K w'' - (2\bar{\lambda} - K')w' + 2(\bar{\nu} - \bar{\lambda}')w = 2\mu_0'(\rho), \qquad w(\rho_{\mathrm{V}}) = w(\rho_{\mathrm{L}}) = 0.$$
Integrating $\int_{\rho_{\mathrm{V}}}^{\rho_{\mathrm{L}}} \psi(\rho)\,\mathcal{L}[w]\,d\rho$ twice by parts with $w(\rho_{\mathrm{V}})=w(\rho_{\mathrm{L}})=0$ gives the **exact formal adjoint** (verified in SymPy with residual `0` in `ostwald_var_qs_theory.py`):
$$\mathcal{L}^*[\psi] \equiv K\psi'' + (K' + 2\bar{\lambda})\psi' + 2\bar{\nu}\psi = 0.$$
*(Correction note: The initial submission had a sign error $-2\bar{\nu}\psi$ instead of $+2\bar{\nu}\psi$ in $\mathcal{L}^*[\psi]$. Models with $\bar{\nu} \equiv 0$ — passive Model B, AMB+, and the entire Langford–Omar 2025 mechanical closure of §2.2 — are completely unaffected, whereas models with $\bar{\nu} \ne 0$, notably variance-QS in §2.3, require the corrected $+2\bar{\nu}\psi$ term.)*

Two linearly independent solutions $\psi_{1,2}$ of $\mathcal{L}^*[\psi]=0$ define pseudopressures $\Pi_a'(\rho) = \mu_0'(\rho)\psi_a(\rho)$ and planar binodals $(\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$ via $\Pi_a(\rho_{\mathrm{L}}) = \Pi_a(\rho_{\mathrm{V}})$ ($a=1,2$). Anchoring $\psi_{\mathrm{V}}(\rho_{\mathrm{V}})=0$ and $\psi_{\mathrm{L}}(\rho_{\mathrm{L}})=0$, the vapor/liquid Ostwald tensions and capillary-wave tension are
$$\sigma_{\mathrm{V,L}} = \frac{\Delta\rho}{\Delta\psi_{\mathrm{V,L}}} \int_{\rho_{\mathrm{V}}}^{\rho_{\mathrm{L}}} \bigl[K\psi_{\mathrm{V,L}}' - \zeta\psi_{\mathrm{V,L}}\bigr]\sqrt{w(\rho)}\,d\rho, \qquad \sigma_{\mathrm{cw}} = \tfrac{1}{2}(\sigma_{\mathrm{V}} + \sigma_{\mathrm{L}}).$$
For a **3D ($d=3$) vapor bubble** of radius $R$ immersed in liquid ($\Delta\rho = \rho_{\mathrm{L}} - \rho_{\mathrm{V}} > 0$), Eq. (21) of Bureković et al. (2026) gives the exterior liquid density shift
$$\delta_{\mathrm{out}}(R) \equiv \rho_{\mathrm{out}}(R) - \rho_{\mathrm{L}} = -\frac{2\sigma_{\mathrm{V}}}{R\,\mu_0'(\rho_{\mathrm{L}})\,\Delta\rho} + \mathcal{O}(R^{-2}).$$
Thus $\sigma_{\mathrm{V}} > 0$ gives normal Ostwald ($\delta_{\mathrm{out}}(R_1) < \delta_{\mathrm{out}}(R_2)$ for $R_1 < R_2$), whereas $\sigma_{\mathrm{V}} < 0$ with $\sigma_{\mathrm{cw}} > 0$ gives reverse Ostwald ($\delta_{\mathrm{out}}(R_1) > \delta_{\mathrm{out}}(R_2)$ with stable capillary waves).

Our solver `theory_3d_ostwald.py` (with corrected `+2*nb*psi`) reproduces exact benchmarks:
- Passive Model B ($f' = -\rho + \rho^3, K=1$): $\rho_{\mathrm{V}}=-1.0000$, $\rho_{\mathrm{L}}=+1.0000$, $\sigma_{\mathrm{V}}=\sigma_{\mathrm{L}}=\sigma_{\mathrm{cw}} = 0.942821$ (exact $2\sqrt{2}/3 = 0.942809$).
- AMB+ ($\lambda=\zeta=+1.5, K=1$): $\sigma_{\mathrm{V}} = -1.2630$, $\sigma_{\mathrm{L}} = +1.3458$, $\sigma_{\mathrm{cw}} = +0.0414$ (exact flip under $\lambda,\zeta \to -\lambda,-\zeta$).

### 2.2 Exact $Q(\rho)$ No-Go / Sign-Flip Theorem for 3D Repulsive ABPs

In the 3D athermal mechanical theory of Langford & Omar (2025) (Eqs. (1.23), (1.27)–(1.29), SI 1.1–1.4; $c_3 = 1/20$), $\mathcal{E} = p_C(\rho)$, $\mathcal{P}(\rho) = p_C(\rho) + \rho\ell_o\bar{U}(\rho)/6$, $\kappa_1 = c_3 \ell_o^2 \bar{U}^2 p_C'$, $\kappa_3 = c_3 \ell_o^2 \bar{U}(\bar{U} p_C')'$, and $\mathcal{G} = -\kappa_3(\partial_r\rho)^2$. This maps identically to Bureković et al. (2026) via $\mu_0' = \mathcal{P}'$, $K = \kappa_1$, $\zeta = \kappa_3$, $\lambda = -\kappa_3/2$, $\nu = \kappa_3'/2$ (i.e., $\bar{\lambda} = -\kappa_3$, **$\bar{\nu} \equiv 0$**, $\psi_{\mathrm{V}}(\rho) = p_C(\rho) - p_C(\rho_{\mathrm{V}})$), verified symbolically (SymPy residual `0`) and numerically to $>4$ significant digits (`sigV_B26 = +2.5057` and `-4.9319` match identically).

Rewriting the bubble tension integrand $I = \kappa_1 p_C' - (p_C - p_{\mathrm{V}})\kappa_3$ using the quotient rule yields the **exact identity**
$$\gamma_{\mathrm{ost}}^{\mathrm{bubble}} = -\frac{c_3 \ell_o^2 \Delta\rho}{\rho_{\mathrm{L}} \Delta p_C} \int_{\rho_{\mathrm{V}}}^{\rho_{\mathrm{L}}} \bar{U}(\rho)\,\bigl[p_C(\rho) - p_C(\rho_{\mathrm{V}})\bigr]^2\,Q'(\rho)\sqrt{w(\rho)}\,d\rho, \qquad Q(\rho) \equiv \frac{\bar{U}(\rho)\,p_C'(\rho)}{p_C(\rho) - p_C(\rho_{\mathrm{V}})}.$$

**Theorem (Sign of $\gamma_{\mathrm{ost}}^{\mathrm{bubble}}$ in the LO2025 3D mechanical closure):**
1. **No-go condition:** Whenever $Q'(\rho) < 0$ for all $\rho \in (\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$, $\gamma_{\mathrm{ost}}^{\mathrm{bubble}} > 0$ (and $\sigma_{\mathrm{V}}^{\mathrm{B26}} = \rho_{\mathrm{L}}\gamma_{\mathrm{ost}}^{\mathrm{bubble}} > 0$) strictly.
2. **High-$\ell_o$ jamming scaling:** Let $\epsilon = 1 - \phi/\phi_{\max} \to 0$ with $p_C \sim \epsilon^{-\alpha_{p_C}}$ and $\bar{U} \sim \epsilon^{\beta_u}$ ($\alpha_{p_C}, \beta_u > 0$). Near $\phi_{\mathrm{L}}$, $Q(\rho) \propto \epsilon^{\beta_u - 1}$ and the *pointwise* integrand ratio $\kappa_3(p_C-p_{\mathrm{V}})/(\kappa_1 p_C') \to -(\alpha_{p_C} + 1 - \beta_u)/\alpha_{p_C}$. Because the global integrand scales as $\kappa_1 p_C'\sqrt{w} \sim \epsilon^{\beta_u - \alpha_{p_C} - 1}$ near $\epsilon=0$:
   - **When $\beta_u \le \alpha_{p_C}$** (endpoint-dominated), $\lim_{\ell_o\to\infty}\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} = -(\alpha_{p_C}+1-\beta_u)/\alpha_{p_C} = -1 - (1-\beta_u)/\alpha_{p_C}$. Thus free-volume hard spheres ($\alpha_{p_C}=1.0, \beta_u=1.0$) approach **$-1^+$ marginally from above** ($\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} = -0.9120$ at $\ell_o=8000$, $-0.9362$ at $\ell_o=5\times10^4$).
   - **When $\beta_u > \alpha_{p_C}$** (integrable at $\epsilon=0$), $\lim_{\ell_o\to\infty}\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ converges to a **bulk-weighted constant strictly above the endpoint value**. For the primary LO2025 hard-sphere scaling ($\alpha_{p_C}=0.5, \beta_u=1.0$), $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1}$ settles near **$-0.66\text{ to }-0.67$** ($-0.6496$ at $\ell_o=8000$, $-0.6607$ at $\ell_o=5\times10^4$).
   - **Sign-flip routes:** For **slower dense-phase arrest ($\beta_u < 1$)** or **any nonzero dense-phase residual motility floor $u_{\min} > 0$**, $Q'(\rho)$ turns positive near $\phi_{\mathrm{L}}$ and (once the positive region outweighs the bulk decrease; note $\alpha_{p_C}=0.5, \beta_u=0.75$ has local $Q'>0$ yet $\sigma_{\mathrm{V}}=+0.0266>0$) drives $\mathcal{I}_{\kappa_3}/\mathcal{I}_{\kappa_1} < -1$, flipping **$\sigma_{\mathrm{V}} < 0$ while $\sigma_{\mathrm{cw}} > 0$**.

**Table 1 — LO2025 3D numerical verification (`exact_theory_checks.py`, `theory_summary.json`):**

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

*Empirical 3D WCA & harmonic fluid EOS (`data/eos_wca_harm_full.csv`, $D_R=0.05$, $L\in[10.6,12.0]$):* Discrete $Q(\rho)$ decreases **strictly monotonically** across the homogeneous fluid branch for both WCA ($\rho=0.289 \to 0.500 \to 0.649 \to 0.794$: $Q = 10.933 \to 3.247 \to 2.770 \to 1.464$; frozen FCC crystal points at $\rho=1.031, 1.152$ with $\bar{U}<0.001$ are excluded) and soft harmonic spheres $k=50$ ($\rho=0.289 \to 1.031$: $Q = 10.733 \to 3.713 \to 2.740 \to 1.868 \to 1.654 \to 1.354$). Over the three highest fluid WCA points ($\rho\in[0.649,0.902]$, $\phi\in[0.340,0.472]$), $\bar{U}$ falls faster ($0.401\to 0.0392$, $10.2\times$) than $p_C$ rises ($0.260\to 1.485$, $5.7\times$), corresponding to $\beta_u > \alpha_{p_C}$ locally.

### 2.3 Exact 3D $\mathcal{O}(\nabla^4)$ Theory of Variance-Sensitive Quorum Sensing

Consider 3D overdamped spherical ABPs ($\tau \equiv D_R^{-1}$, $T \equiv D_t$) with isotropic short-range Gaussian sensing kernel $\mathcal{K}(\mathbf{u}) = (2\pi\sigma_s^2)^{-3/2}\exp(-|\mathbf{u}|^2/2\sigma_s^2)$ and torque-free self-propulsion speed
$$v_i = \bar{v}\!\bigl(\rho_{\mathrm{eff}}(\mathbf{r}_i)\bigr), \qquad \rho_{\mathrm{eff}}(\mathbf{r}) = \rho_{\mathcal{K}}(\mathbf{r}) - b_0\,\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})(\mathbf{r}),$$
where $\rho_{\mathcal{K}} = \mathcal{K}*\rho = \rho + \tfrac{1}{2}\sigma_s^2\nabla^2\rho + \mathcal{O}(\nabla^4)$ and $\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})(\mathbf{r}) = \sigma_s^2 |\nabla\rho|^2 + \mathcal{O}(\nabla^4)$ (leading-gradient coupling $c_g \equiv b_0\sigma_s^2$).

#### (a) Exact DD-$\mathcal{O}(\nabla^4)$ Positivity Theorem (Withdrawal of Earlier DD Negative Tensions)

In the diffusive-gradient (DD) limit ($\sigma_s \gg v_0\tau/2$), angular moment closure on $S^2$ yields $\mathbf{J}_{\mathrm{DD}} = -T\nabla\rho - \frac{\tau}{6}v(\rho_{\mathrm{eff}})\nabla(v(\rho_{\mathrm{eff}})\rho)$. Expanding to $\mathcal{O}(\nabla^3)$ (exact SymPy verification in `ostwald_var_qs_theory.py`, residual `0`) gives
$$\mu_0'(\rho) = T + \frac{\tau}{6}\bigl(\bar{v}^2 + \rho\bar{v}\bar{v}'\bigr), \quad K(\rho) = -\frac{\tau\sigma_s^2}{12}\rho\bar{v}\bar{v}' > 0, \quad \zeta(\rho) = \frac{K(\rho)}{\rho}, \quad \lambda(\rho) = 2b_0 K(\rho), \quad \nu(\rho) = -\frac{2b_0 K(\rho)}{\rho}.$$
Notice the exact identity
$$\rho\,\mathbf{J}_{\mathrm{DD}} = -\nabla\!\left[\frac{T}{2}\rho^2 + \frac{\tau}{12}\bigl(v(\rho_{\mathrm{eff}})\rho\bigr)^2\right].$$
Consequently, with the **corrected** formal adjoint $\mathcal{L}^*[\psi] = K\psi'' + (K'+2\bar{\lambda})\psi' + 2\bar{\nu}\psi = 0$ (where $\bar{\lambda} = (2b_0 - \frac{1}{2\rho})K$ and $\bar{\nu} = (-2b_0 + \frac{1}{2\rho})\frac{K}{\rho} - \frac{K'}{2\rho}$):
1. $\psi_1(\rho) = \rho$ is an **exact** solution for all $b_0 \in \mathbb{R}$ (SymPy residual `0`).
2. Reduction of order $\psi_2(\rho) = \rho\,u(\rho)$ gives $u'(\rho) = C\,e^{-4b_0\rho}/(\rho K(\rho)) > 0$ (SymPy residual `0`), so the vapor-anchored solution $\psi_{\mathrm{V}}(\rho) = \rho\,[u(\rho)-u(\rho_{\mathrm{V}})]$ satisfies
   $$K(\rho)\psi_{\mathrm{V}}'(\rho) - \zeta(\rho)\psi_{\mathrm{V}}(\rho) = \rho K(\rho)u'(\rho) = C\,e^{-4b_0\rho} > 0 \qquad \forall\,\rho \in (\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$$
   (and similarly $K\psi_{\mathrm{L}}' - \zeta\psi_{\mathrm{L}} = C\,e^{-4b_0\rho} > 0$ with $\Delta\psi_{\mathrm{L}} > 0$).

**Theorem (DD-$\mathcal{O}(\nabla^4)$ positivity):** For any strictly positive monotonic profile $w(\rho)>0$ in the DD-$\mathcal{O}(\nabla^4)$ limit of variance-sensitive QS, **$\sigma_{\mathrm{V}} > 0$ and $\sigma_{\mathrm{L}} > 0$ strictly for all $b_0 \in \mathbb{R}$**.

Accordingly, the earlier DD-$\mathcal{O}(\nabla^4)$ negative tensions ($\sigma_{\mathrm{V}}=-0.064$ at $b_0=0.49$ and $-0.795$ at $b_0=0.55$, along with their spurious $w<0$ clamping) were artifacts of the $-2\bar{\nu}\psi$ sign error and are **withdrawn**. With the corrected adjoint (Table 2a, strict tolerance `w_tol = 1e-7`, zero clamping), DD-$\mathcal{O}(\nabla^4)$ at $T=0.5$ yields strictly positive $\sigma_{\mathrm{V}}$ and $w>0$ across all $b_0 \in [0, 1.5]$, and its binodals (`b0=0`: $0.7053, 2.7582$; `b0=1.0`: $0.9941, 3.6713$) agree closely with 3D particle slabs ($0.70, 2.76$ and $1.08, 3.74$).

**Table 2a — Corrected 3D DD-$\mathcal{O}(\nabla^4)$ scan at $T=0.5$ (`ostwald_b0_scan.json`, $v_0=8, v_1=1, \rho_w=1.5, s_w=0.5, \tau=1, \sigma_s=1.5$, $n_{\mathrm{grid}}=1200, M_{\mathrm{bvp}}=1201$, zero $w$ clamping):**

| $b_0$ | $c_g = b_0\sigma_s^2$ | $\rho_{\mathrm{V}}$ | $\rho_{\mathrm{L}}$ | $\sigma_{\mathrm{V}}$ | $\sigma_{\mathrm{L}}$ | $\sigma_{\mathrm{cw}}$ | $\xi$ | $w_{\min}/w_{\max}$ | $\min\rho_{\mathrm{eff}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.000 | 0.70525 | 2.75822 | +0.68455 | +2.67726 | +1.68090 | 1.332 | 0.0 | +0.7135 |
| 0.49 | 1.103 | 0.83049 | 3.21054 | +1.03930 | +4.01776 | +2.52853 | 0.812 | −2.1e−13 | −1.2248 |
| 0.55 | 1.238 | 0.85023 | 3.27399 | +1.07838 | +4.15253 | +2.61545 | 0.754 | 0.0 | −2.2992 |
| 1.00 | 2.250 | 0.99406 | 3.67135 | +1.07480 | +3.96955 | +2.52218 | 0.474 | 0.0 | −20.098 |
| 1.50 | 3.375 | 1.08492 | 3.84909 | +0.69559 | +2.46783 | +1.58171 | 0.408 | 0.0 | −41.993 |

#### (b) Exact Finite-$\tau$ 3D 1-Body Multiple-Scale (MS) $\mathcal{O}(\nabla^4)$ Theory

Retaining the exact finite-persistence ($\tau = D_R^{-1}$) nematic ($\mathbf{Q}$) and advective ($\partial_{t_0}\mathbf{m}_1$) contributions from the 1-body mean-field 3D Fokker–Planck hierarchy $\partial_t\psi + \nabla\cdot(v(\rho_{\mathrm{eff}})\mathbf{q}\psi) = T\nabla^2\psi + D_R\nabla_{\mathbf{q}}^2\psi$ breaks the DD identity $\rho\mathbf{J}=-\nabla P_{\mathrm{eff}}$. Exact 3D vector SymPy coarse-graining (`ostwald_var_qs_theory.py`, residual `0`) gives the finite-$\tau$ coefficients:
$$\begin{aligned}
K(\rho) &= -\frac{\tau v}{1080}\bigl[90\sigma_s^2\rho v' - 15\tau^2\rho^2 v v'^2 - 26\tau^2\rho v^2 v' - 11\tau^2 v^3\bigr], \\
\zeta(\rho) &= -\frac{\tau v v'}{216}\bigl[18\sigma_s^2 + 3\tau^2\rho^2 v'^2 + 4\tau^2\rho v v' + \tau^2 v^2\bigr], \\
\lambda(\rho) &= -\frac{\tau v}{1080}\bigl[-90T\tau\rho v'' - 180T\tau v' + 180 b_0\sigma_s^2\rho v' + 15\tau^2\rho^2 v v' v'' + 15\tau^2\rho^2 v'^3 + 11\tau^2\rho v^2 v'' + 53\tau^2\rho v v'^2 + 30\tau^2 v^2 v'\bigr], \\
\nu(\rho) &= \frac{\tau}{1080}\bigl[90T\tau\rho v' v'' + 180T\tau v'^2 + 180 b_0\sigma_s^2 v v' - 15\tau^2\rho^2 v v'^2 v'' - 15\tau^2\rho^2 v'^4 - 5\tau^2\rho v^2 v' v'' - 50\tau^2\rho v v'^3 + 3\tau^2 v^3 v'' - 21\tau^2 v^2 v'^2\bigr].
\end{aligned}$$
*(Note: Dropping the $\partial_{t_0}v(\rho)$ term in $\partial_{t_0}\mathbf{m}_1$, analogous to the alternative convention in Bureković et al. 2026 App. E.4, shifts $K \to K - \frac{\tau^2}{12}\rho v v'\mu_0'$ and preserves the negative-$\sigma_{\mathrm{V}}$, positive-$\sigma_{\mathrm{cw}}$, positive-$\rho_{\mathrm{eff}}$ regime at even lower $b_0$: e.g., $T=2.0, b_0=4.0 \Rightarrow \sigma_{\mathrm{V}}=-0.1308, \sigma_{\mathrm{cw}}=+0.3698, \min\rho_{\mathrm{eff}}=+1.191$.)*

Evaluating these exact 1-body MS coefficients with strict monotonicity (`w_tol = 1e-7`, zero clamping of $w$) reveals two sharply distinct regimes (Table 2b; critical temperature $T_c \approx 4.566$):
1. **Deep quench $T=0.5$ (particle-simulation temperature):** $\sigma_{\mathrm{V}}$ remains positive through $b_0=2.0$ ($+0.24408$) and only flips negative at $b_0 \ge 2.5$ ($\sigma_{\mathrm{V}} = -0.04758$ at $b_0=2.5$, $-0.24159$ at $b_0=3.0$), where **every negative-$\sigma_{\mathrm{V}}$ point has strongly negative $\rho_{\mathrm{eff}}$ inside the interface** ($\min\rho_{\mathrm{eff}} = -17.46$ to $-32.01$) and $\max|\delta\rho_{\mathrm{eff}}|/s_w > 41$. Therefore, **the gradient theory does not support the clamped $T=0.5$ particle model**.
2. **Moderate/shallow quenches $T=2.0$ and $T=3.0$:** $\sigma_{\mathrm{V}}$ flips cleanly negative while keeping $\sigma_{\mathrm{cw}} > 0$, strictly monotonic $w(\rho) > 0$ (zero clamping), and **strictly positive $\rho_{\mathrm{eff}} \ge \rho_{\mathrm{V}} > 0$ everywhere** in the interface. At $T=3.0, b_0=10.0$, all formal gradient-expansion validity ratios are simultaneously well below unity: $\max|\delta\rho_{\mathrm{eff}}|/s_w = 0.151$, $\sigma_s/\xi = 0.232$, and $\ell_p(\rho_{\mathrm{mid}})/\xi = 0.256$ (with $\ell_p(\rho_{\mathrm{V}})/\xi = 0.449$).

**Table 2b — Exact finite-$\tau$ 3D 1-body MS $\mathcal{O}(\nabla^4)$ scans (`ostwald_b0_scan.json`, $n_{\mathrm{grid}}=1200, M_{\mathrm{bvp}}=1201$, strict `w_tol = 1e-7`):**

| $T$ | $b_0$ | $\rho_{\mathrm{V}}$ | $\rho_{\mathrm{L}}$ | $\sigma_{\mathrm{V}}$ | $\sigma_{\mathrm{L}}$ | $\sigma_{\mathrm{cw}}$ | $R\,\delta_{\mathrm{out}}$ | $\xi$ | $w_{\min}/w_{\max}$ | $\min\rho_{\mathrm{eff}}$ | $\max|\delta\rho_{\mathrm{eff}}|/s_w$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.0 | 0.78855 | 2.70079 | +0.72447 | +8.19235 | +4.45841 | −1.3094 | 2.058 | −1.7e−13 | +0.7889 | 0.790 |
| 0.5 | 1.5 | 0.98434 | 3.45931 | +0.64488 | +6.88613 | +3.76550 | −0.7881 | 0.854 | 0.0 | −5.2553 | 16.77 |
| 0.5 | 2.0 | 1.03164 | 3.61386 | +0.24408 | +5.17111 | +2.70759 | −0.2849 | 0.754 | 0.0 | −11.350 | 29.19 |
| 0.5 | 2.5 | 1.06614 | 3.71046 | **−0.04758** | +3.88904 | +1.92073 | +0.0542 | 0.712 | −2.5e−14 | **−17.457** | 41.54 |
| 0.5 | 3.0 | 1.09208 | 3.77358 | **−0.24159** | +2.98105 | +1.36973 | +0.2710 | 0.695 | 0.0 | **−23.001** | 52.73 |
| 2.0 | 0.0 | 1.04016 | 2.14419 | +0.64054 | +2.71059 | +1.67556 | −0.8345 | 4.487 | −5.4e−12 | +1.0405 | 0.121 |
| 2.0 | 4.0 | 1.18306 | 2.33645 | +0.07550 | +1.09538 | +0.58544 | −0.0723 | 3.597 | 0.0 | +1.1833 | 0.492 |
| 2.0 | 5.0 | 1.20394 | 2.35425 | **−0.02657** | +0.79106 | +0.38224 | **+0.0252** | 3.680 | 0.0 | **+1.2041** | 0.571 |
| 2.0 | 6.0 | 1.21977 | 2.36615 | **−0.09032** | +0.59003 | +0.24986 | **+0.0851** | 3.794 | −4.7e−14 | **+1.2199** | 0.632 |
| 2.0 | 8.0 | 1.24161 | 2.38033 | **−0.15578** | +0.35701 | +0.10062 | **+0.1464** | 4.061 | 0.0 | **+1.2417** | 0.717 |
| 3.0 | 0.0 | 1.17846 | 1.93992 | +0.36002 | +1.02530 | +0.69266 | −0.6824 | 5.939 | 0.0 | +1.1787 | 0.031 |
| 3.0 | 6.0 | 1.27320 | 2.03413 | +0.05506 | +0.40326 | +0.22916 | −0.0744 | 5.821 | −1.2e−12 | +1.2733 | 0.119 |
| 3.0 | 8.0 | 1.29119 | 2.04335 | **−0.00434** | +0.26523 | +0.13044 | **+0.0058** | 6.124 | 0.0 | **+1.2912** | 0.138 |
| 3.0 | 10.0 | 1.30372 | 2.04856 | **−0.03596** | +0.18454 | +0.07429 | **+0.0479** | 6.463 | 0.0 | **+1.3038** | **0.151** |

*Grid convergence ($n_{\mathrm{grid}}/M_{\mathrm{bvp}} = 400/401 \to 800/801 \to 1600/1601$):*
- $T=2.0, b_0=0.0$: $\sigma_{\mathrm{V}} = +0.640552 \to +0.640538 \to +0.640535$.
- $T=2.0, b_0=6.0$: $\sigma_{\mathrm{V}} = -0.090318 \to -0.090316 \to -0.090315$ ($\sigma_{\mathrm{cw}} = +0.249858$).
- $T=3.0, b_0=0.0$: $\sigma_{\mathrm{V}} = +0.360018 \to +0.360016 \to +0.360016$.
- $T=3.0, b_0=10.0$: $\sigma_{\mathrm{V}} = -0.035959 \to -0.035958 \to -0.035966$ ($\sigma_{\mathrm{cw}} = +0.074291 \to +0.074280$).

#### (c) Independent Real-Space 3D Spherical Bubble $J_r = 0$ Verification

To verify the $\sigma_{\mathrm{V}}$ sign flip independently of the flat-interface $w(\rho)$ ansatz (and without assuming monotonicity), `ostwald_var_qs_theory.py` solves the stationary 3D spherical radial current equation $J_r[\rho(r)] = 0$ directly in real space on $r \in [R-W, R+W]$ ($W=40\text{–}55$, $N=321\text{–}361$, Newton residual $< 5\times10^{-10}$) for planar ($R=\infty$) and spherical vapor bubbles ($R=100, 200, 400$). Every profile is strictly monotonic with $\min\rho_{\mathrm{eff}} \ge \rho_{\mathrm{V}} > 0$, and $R\,\delta_{\mathrm{out}}(R) = R[\rho_{\mathrm{out}}(R) - \rho_{\mathrm{L}}]$ converges monotonically to $-2\sigma_{\mathrm{V}}/(\mu_0'(\rho_{\mathrm{L}})\Delta\rho)$:

**Table 2c — Direct real-space 3D spherical $J_r=0$ bubble curvature shift (`ostwald_b0_scan.json`):**

| Case | Planar $(\rho_{\mathrm{V}}, \rho_{\mathrm{L}})$ | Monotonic? | $\min\rho_{\mathrm{eff}}$ | $R\delta_{\mathrm{out}}(100)$ | $R\delta_{\mathrm{out}}(200)$ | $R\delta_{\mathrm{out}}(400)$ | Theory $-2\sigma_{\mathrm{V}}/(\mu_0'\Delta\rho)$ |
|---|---|---|---:|---:|---:|---:|---:|
| $T=2.0, b_0=0.0$ | `(1.0401, 2.1440)` | Yes | +1.0401 | −0.8394 | −0.8365 | −0.8351 | −0.8345 |
| $T=2.0, b_0=6.0$ | `(1.2198, 2.3661)` | Yes | +1.2198 | **+0.0771** | **+0.0812** | **+0.0831** | **+0.0851** |
| $T=3.0, b_0=0.0$ | `(1.1785, 1.9399)` | Yes | +1.1785 | −0.6912 | −0.6867 | −0.6844 | −0.6824 |
| $T=3.0, b_0=10.0$ | `(1.3037, 2.0485)` | Yes | +1.3037 | **+0.0357** | **+0.0421** | **+0.0450** | **+0.0479** |

#### (d) Untruncated Nonlocal 3D 1-Body Spherical Fokker–Planck Verification

To verify that the positive-$\rho_{\mathrm{eff}}$ negative-$\sigma_{\mathrm{V}}$ window is not an artifact of either the $\mathcal{O}(\nabla^4)$ gradient truncation or Taylor expansion of $\bar{v}(\rho_{\mathrm{eff}})$, `full_nonlocal_fp_3d.py` solves the full stationary 1-body 3D spherical Fokker–Planck Legendre hierarchy ($f_0, \dots, f_{L_{\max}}$ with $L_{\max}=4$, checked against $L_{\max}=6$) using the **exact nonlocal 3D Gaussian** $\rho_{\mathcal{K}}$, $\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$, and unclamped $\bar{v}(\rho_{\mathrm{eff}})$ for planar ($R=\infty$), 3D vapor bubble ($R=+400$), and 3D liquid droplet ($R=-400$) geometries (`nonlocal_fp_check.json`). The reverse-Ostwald window ($\sigma_{\mathrm{V}}<0, \sigma_{\mathrm{cw}}>0$) persists cleanly with strictly monotonic profiles and $\min\rho_{\mathrm{eff}} \ge \rho_{\mathrm{V}} > 1.22$, shifting to slightly smaller $b_0$ ($b_0=5.0\text{–}6.0$ at $T=3.0$, $b_0=3.0$ at $T=2.0$; at $T=3.0, b_0=5.0$, $L_{\max}=4$ and $L_{\max}=6$ agree to 5 digits: $\sigma_{\mathrm{V}}=-0.05211$, $\sigma_{\mathrm{cw}}=+0.09415$ vs. $+0.09416$):

**Table 2d — Untruncated nonlocal 3D 1-body spherical Fokker–Planck tensions ($R=400$, $L_{\max}=4$, `nonlocal_fp_check.json`):**

| $T$ | $b_0$ | $\rho_{\mathrm{V}}$ | $\rho_{\mathrm{L}}$ | $\sigma_{\mathrm{V}}^{\mathrm{FP}}$ | $\sigma_{\mathrm{L}}^{\mathrm{FP}}$ | $\sigma_{\mathrm{cw}}^{\mathrm{FP}}$ | $\min\rho_{\mathrm{eff}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3.0 | 0.0 | 1.17607 | 1.94130 | +0.34587 | +0.90944 | +0.62766 | +1.17607 |
| 3.0 | 4.0 | 1.26678 | 2.03659 | +0.05346 | +0.43181 | +0.24264 | +1.26678 |
| 3.0 | 5.0 | 1.28845 | 2.04744 | **−0.05211** | +0.24040 | **+0.09415** | **+1.28845** |
| 3.0 | 5.5 | 1.29691 | 2.05076 | **−0.08467** | +0.17684 | **+0.04609** | **+1.29691** |
| 3.0 | 6.0 | 1.30358 | 2.05304 | **−0.10425** | +0.13405 | **+0.01490** | **+1.30358** |
| 2.0 | 0.0 | 1.02975 | 2.15383 | +0.63459 | +2.17024 | +1.40242 | +1.02975 |
| 2.0 | 2.0 | 1.14142 | 2.32502 | +0.39162 | +1.79491 | +1.09327 | +1.14142 |
| 2.0 | 3.0 | 1.22702 | 2.39056 | **−0.25747** | +0.43011 | **+0.08632** | **+1.22702** |

---

## 3. Alternative Ingredients Screened & Rejected

Prior to focusing on variance-sensitive QS, we screened alternative microscopic ingredients in theory (`theory_3d_ostwald.py`) and exploratory 3D simulations:
- **Standard 3D tQSAP-ABPs ($b_0=0$):** Both DD and finite-$\tau$ 3D MS theory stay $\sigma_{\mathrm{V}} > 0$ across all scanned $(T, \gamma_v)$, and 3D particle runs (`D_qs_b00_R585_s101`, `R_qs_b00_R685_s101`, `M_qs_b00_s101/s202`) show normal Ostwald ripening.
- **Chemorepulsive density-gradient torque $\chi(\mathbf{I}-\mathbf{q}\mathbf{q})\nabla\rho_{\mathcal{K}}$ ($\chi<0$):** Makes $K_\chi < 0$ in the vapor phase and destroys coexistence.
- **Crowding speed-up ($v_1 > v_0$) in WCA:** Dissolved both bubbles.
- **Forward-sensing tQSAP $v(\rho_{\mathcal{K}}(\mathbf{r}+\ell_f\mathbf{q}))$:** Remained $\sigma_{\mathrm{V}} > 0$ over the valid $K>0$ regime ($\tau v_1 > 2\ell_f$) scanned analytically.

---

## 4. Direct 3D Particle Simulations

Simulator: `sim_3d_abp.cpp` (single-threaded C++17, cell lists, Euler–Maruyama positions, tangent-space Brownian rotation on $S^2$ with renormalization, $O(N)$ CIC + separable 3D periodic Gaussian smoothing for $\rho_{\mathcal{K}}$, $\nabla\rho_{\mathcal{K}}$, and exact nonlocal $\operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$, explicit clamping $\rho_{\mathrm{eff}}=\max(0,\rho_{\mathrm{eff}})$, periodic BFS connected-bubble tracking with exterior shell density $\rho_{\mathrm{out}}$ over $[R+1.5, R+3.0]$). All CSVs and radial profiles are saved in `data/` and aggregated by `analyze_results.py` into `data/summary_metrics.json`.

### 4.1 Purely Repulsive 3D ABPs (Normal Ostwald)

**Table 3 — Purely repulsive 3D ABPs (zero QS) and earlier $b_0=0$ controls:**

| Run | Model / box / $(R_1, R_2)$ | $N$ | $t_{\mathrm{end}}$ | $V_1: 0\to t_{\mathrm{end}}$ | $V_2: 0\to t_{\mathrm{end}}$ (pk) | $\Delta V_{\mathrm{tot}}$ | $V_2/V_1$ | $\langle\Delta\rho_{\mathrm{out}}\rangle$ ($n_+/n$) | $\mathrm{gap}_{\min}$ | $V_{\mathrm{oth,m/e}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `E_wca_pure_s101` | WCA, $D_t=0$, $\Delta t=0.002$, $32\times20^2$ | 10,372 | 60 | `142->12` (`0`@50) | `559->598` (634) | −13.0% | `3.94->49.8` | −0.005 (1/3) | 7.00 | 1/0 |
| `E_wca_pure_s202` | WCA, $D_t=0$, seed 202 | 10,372 | 60 | `155->0` | `565->826` (826) | +14.9% | `3.65->inf` | −0.034 (1/2) | 7.18 | 1/1 |
| `E_wca_pure_dt1_s101` | WCA, $\Delta t=0.001$ ($\Delta t/2$) | 10,372 | 40 | `156->3` | `540->598` (627) | −13.5% | `3.46->199` | −0.004 (0/3) | 6.98 | 1/1 |
| `E_wca_therm_s101` | WCA, $D_t=0.02$ (thermal) | 10,372 | 60 | `142->0` | `559->470` (559) | −32.8% | `3.94->inf` | +0.018 (2/3) | 7.23 | 4/1 |
| `E_harm_pure_s101` | Harmonic $k=50$, $D_t=0$ | 13,371 | 60 | `137->0` | `591->1367` (1367) | +88.2% | `4.31->inf` | +0.032 (2/3) | 5.58 | 15/3 |
| `D_qs_b00_R585_s101` | tQSAP $b_0=0$, $48\times24^2$, $(5.0,8.5)$ | 65,599 | 80 | `502->2` | `2602->2684` (2798) | −13.3% | `5.18->1342` | −0.156 (0/5) | 10.21 | 21/13 |
| `R_qs_b00_R685_s101` | tQSAP $b_0=0$, $48\times24^2$, $(6.0,8.5)$ | 64,121 | 80 | `933->648` (−30.5%) | `2600->2989` (+15.0%) | +3.2% | `2.79->4.61` | −0.059 (2/8) | 8.83 | 20/12 |

*WCA $\Delta t$ convergence (`E_wca_pure_s101` vs. `E_wca_pure_dt1_s101`):* at $t = 0, 10, 20, 30, 40$, $(V_1, V_2) = (142,559), (155,634), (71,506), (36,504), (12,576)$ at $\Delta t=0.002$ vs. $(156,540), (160,627), (70,549), (38,576), (3,598)$ at $\Delta t=0.001$. All 5/5 purely repulsive runs show normal Ostwald ripening.

### 4.2 3D Clamped Variance-QS Particle Diagnostics at $T=0.5$ (No Reverse-Ostwald Claim)

Parameters: $v_0=8.0, v_1=1.0, \rho_w=1.5, s_w=0.5, D_R=1.0, D_t=0.5, \sigma_s=1.5$ with explicit clamping $\rho_{\mathrm{eff}}=\max(0, \rho_{\mathcal{K}} - b_0\sigma_s^2|\nabla\rho_{\mathcal{K}}|^2)$ (`cg_var = b0*sigma_s^2`). Because the exact finite-$\tau$ continuum theory (§2.3b) gives $\sigma_{\mathrm{V}} > 0$ through $b_0=2.0$ at $T=0.5$ and $\min\rho_{\mathrm{eff}}<0$ wherever $\sigma_{\mathrm{V}}<0$, any departure from normal Ostwald at $T=0.5, b_0 \sim 1.4\text{–}1.5$ arises from nonlinear clamping rather than the small-gradient continuum mechanism.

To test cleanly whether the clamped $T=0.5$ particle model supports constant-volume, fission-free two-bubble reverse Ostwald exchange, we calibrated slab coexistence at $b_0=1.5$ (`data/M_slab_b15.csv`: $\rho_{\mathrm{L}} \approx 3.85, \rho_{\mathrm{V}} \approx 1.16$, single slab) and ran binodal-matched two-bubble trajectories in $48\times24\times24$ boxes (Table 4a):
- **Matched $b_0=0$ controls** (`M_qs_b00_s101/s202`, $(5.8,8.0)$, $\rho_{\mathrm{liq}}=2.57, \rho_{\mathrm{gas}}=0.72, \rho_{\mathrm{thresh}}=1.7, t=100$): textbook normal Ostwald ripening ($V_1: 846\to 7$ and $786\to 102$; $V_2: 2143\to 2461$ and $2217\to 2697$; $\Delta\rho_{\mathrm{out}} < 0$ on **17/17** $t>0$ frames, mean $-0.122$; radial-profile shell check $-0.143 \pm 0.015$ [0/4 pos] and $-0.176 \pm 0.038$ [0/7 pos]).
- **Matched $b_0=1.25$** (`M_qs_b125_s101`, $(5.8,8.0)$, $\rho_{\mathrm{liq}}=3.80, \rho_{\mathrm{gas}}=1.12, \rho_{\mathrm{thresh}}=2.4, t=60$): still textbook normal Ostwald ($V_1: 742\to 27$ [−96.4%], $V_2: 2031\to 2423$ [+19.3%], $V_{\mathrm{oth}}\le 5$, $\Delta\rho_{\mathrm{out}} < 0$ on **6/6** frames, mean $-0.319$).
- **Matched $b_0=1.42$ boundary** (`M_qs_b142_s202/s303/s404`, $(5.8,8.0)$, $\rho_{\mathrm{liq}}=3.89, \rho_{\mathrm{gas}}=1.20, \rho_{\mathrm{thresh}}=2.4, t=100$, plus slightly underdense `s101` at $\rho_{\mathrm{liq}}=3.88$): normal ripening is arrested ($V_1$ survives and grows on 3/3 seeds; $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.139 \pm 0.025$, positive on 22/30 frames; profile check positive on 18/21 frames), **but outcomes are not reproducibly constant-volume fission-free reverse exchange**:
  * `s202`: equalizes cleanly with near-constant $V_{\mathrm{tot}}$ ($\Delta V_{\mathrm{tot}} = +2.1\%$, $V_{\mathrm{oth,max}}=5$, $V_1: 687\to 1003$ [+46.0%], $V_2: 2000\to 1740$ [−13.0%], $V_2/V_1: 2.91\to 1.73$).
  * `s303`: zero fission ($V_{\mathrm{oth}}=0$ on all 11 frames) and mean $V_{\mathrm{tot}}(t>0)$ within $-1.2\%$ of $V_{\mathrm{tot}}(0)$, **but $V_2$ rebounds at $t=100$ to $2147 > V_2(0)=2006$** (+7.0%, $\Delta V_{\mathrm{tot}}=+12.0\%$).
  * `s404`: stays $V_{\mathrm{oth}}=0$ through $t=80$ (with both bubbles expanding, $V_1:692\to 1051$, $V_2:1949\to 2085$), **then Bubble 2 fissions at $t=90\text{–}100$** ($V_{\mathrm{oth}}=875\to 924$).
- **Matched $b_0=1.50$** (`M_qs_b15_R685_s101` at $\rho_{\mathrm{liq}}=3.85$, $(6.0,8.5)$ and `M_qs_b15_R55_75_s101` at $\rho_{\mathrm{liq}}=3.83$, $(5.5,7.5)$, $t=80$): binodal matching removes the $+46\text{–}60\%$ $V_{\mathrm{tot}}$ expansion ($\Delta V_{\mathrm{tot}} = -2.6\%$ and $-6.5\%$), $V_1$ grows ($+30.6\%, +27.7\%$), $V_2$ shrinks ($-13.9\%, -19.9\%$), and $\Delta\rho_{\mathrm{out}} > 0$ (7/8 and 8/8 frames), **but both runs still exhibit transient fission/pinch-off** ($V_{\mathrm{oth,max}} = 421$ at $t=40\text{–}60$ and $221$ at $t=70$).

**Table 4a — New binodal-matched 3D $T=0.5$ particle diagnostics (`48×24×24`, `data/M_qs_*.csv`):**

| Run | $b_0$ / $(\rho_{\mathrm{liq}},\rho_{\mathrm{gas}})$ / $(R_1,R_2)$ | $N$ | $t_{\mathrm{end}}$ | $V_1: 0\to t_{\mathrm{end}}$ | $V_2: 0\to t_{\mathrm{end}}$ (pk) | $\Delta V_{\mathrm{tot}}$ | $V_2/V_1$ | $\langle\Delta\rho_{\mathrm{out}}\rangle$ ($n_+/n$) | $\mathrm{gap}_{\min}$ | $V_{\mathrm{oth,m/e}}$ | Outcome |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `M_qs_b00_s101` | $0.00$, $(2.57,0.72)$, $(5.8,8.0)$ | 65,688 | 100 | `846->7` (−99.2%) | `2143->2461` (2461) | −17.2% | `2.53->352` | −0.095 (0/7) | 10.26 | 40/12 | Normal Ostwald |
| `M_qs_b00_s202` | $0.00$, $(2.57,0.72)$, $(5.8,8.0)$ | 65,521 | 100 | `786->102` (−87.0%) | `2217->2697` (2725) | −6.7% | `2.82->26.4` | −0.149 (0/10) | 9.29 | 20/9 | Normal Ostwald |
| `M_qs_b125_s101` | $1.25$, $(3.80,1.12)$, $(5.8,8.0)$ | 97,264 | 60 | `742->27` (−96.4%) | `2031->2423` (2521) | −11.5% | `2.74->89.7` | −0.319 (0/6) | 10.32 | 5/5 | Normal Ostwald |
| `M_qs_b142_s101` | $1.42$, $(3.88,1.20)$, $(5.8,8.0)$ | 99,458 | 100 | `713->799` (+12.1%) | `1975->2453` (2453) | +21.0% | `2.77->3.07` | +0.105 (7/10) | 6.19 | 2/0 | Joint growth |
| `M_qs_b142_s202` | $1.42$, $(3.89,1.20)$, $(5.8,8.0)$ | 99,640 | 100 | `687->1003` (+46.0%) | `2000->1740` (2232) | +2.1% | `2.91->1.73` | +0.148 (8/10) | 7.45 | 5/0 | Equalized (1/3 seeds) |
| `M_qs_b142_s303` | $1.42$, $(3.89,1.20)$, $(5.8,8.0)$ | 99,511 | 100 | `726->914` (+25.9%) | `2006->2147` (2147) | +12.0% | `2.76->2.35` | +0.091 (8/10) | 6.61 | 0/0 | Arrest + $V_2$ rebound |
| `M_qs_b142_s404` | $1.42$, $(3.89,1.20)$, $(5.8,8.0)$ | 99,765 | 100 | `692->790` (+14.2%) | `1949->1307` (2174) | +14.4% | `2.82->1.65` | +0.177 (6/10) | 7.12 | **924/924** | Late fission ($t\ge 90$) |
| `M_qs_b15_R685_s101` | $1.50$, $(3.85,1.16)$, $(6.0,8.5)$ | 96,922 | 80 | `829->1083` (+30.6%) | `2432->2094` (2432) | −2.6% | `2.93->1.93` | +0.292 (7/8) | 8.47 | **421/0** | Transient pinch-off |
| `M_qs_b15_R55_75_s101` | $1.50$, $(3.83,1.15)$, $(5.5,7.5)$ | 99,365 | 80 | `639->816` (+27.7%) | `1660->1329` (1876) | −6.5% | `2.60->1.63` | +0.159 (8/8) | 9.45 | **221/5** | Transient pinch-off |

For completeness and transparency, Table 4b retains the earlier underdense-initialized ($\rho_{\mathrm{liq}}=3.35\text{–}3.60$) runs from the initial submission; as noted by reviewers, their falling $V_2/V_1$ is confounded by $+46.1\%$ to $+61.5\%$ total vapor expansion (and $+163.5\%$ to $+316.6\%$ in `B_qs_b15_R57/R_qs_var20/B_qs_var25_R57`), net $V_2$ growth in `s101` (+13.9%) and `s303` (+27.5%), and simultaneous fission/pinch-off in `s101`, `s202`, `sdx05`, and `BIG_56`. We therefore do **not** claim particle-level reverse Ostwald ripening from either Table 4a or Table 4b.

**Table 4b — Earlier underdense-initialized 3D tQSAP-ABP + variance-QS runs (archived for auditability; not claimed as reverse Ostwald):**

| Run | Coupling / box / $(R_1, R_2)$ | $N$ | $t_{\mathrm{end}}$ | $V_1: 0\to t_{\mathrm{end}}$ | $V_2: 0\to t_{\mathrm{end}}$ (pk) | $\Delta V_{\mathrm{tot}}$ | $V_2/V_1$ | $\langle\Delta\rho_{\mathrm{out}}\rangle$ ($n_+/n$) | $V_{\mathrm{oth,m/e}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `B_qs_b00_s101` | $b_0=0$, $44\times22^2$, $(4.2,6.5)$ | 55,694 | 80 | `244->0` | `1063->2` (1063) | −99.0% | `4.36->inf` | n/a | 16/11 |
| `B_qs_b10_s101` | $b_0=1.0$, $44\times22^2$, $(4.2,6.5)$ | 75,331 | 80 | `236->0` | `1030->0` (1030) | −100.0% | `4.36->inf` | n/a | 2/0 |
| `B_qs_b15_s101` | $b_0=1.5$, $44\times22^2$, $(4.2,6.5)$ | 73,100 | 80 | `238->0` | `1035->2023` (2058) | +58.9% | `4.35->inf` | n/a | 1/0 |
| `B_qs_var15_s101` | `b0_var=1.5`, $44\times22^2$, $(4.2,6.5)$ | 73,100 | 80 | `238->0` | `1035->985` (1035) | −22.6% | `4.35->inf` | n/a | 0/0 |
| `B_qs_b15_R57_s101` | $b_0=1.5$, $46\times22^2$, $(5.0,7.0)$ | 70,395 | 60 | `464->1816` | `1336->2935` (3021) | +163.5% | `2.88->1.62` | +0.319 (9/12) | 3/0 |
| `B_qs_var25_R57_s101` | `b0_var=2.5`, $46\times22^2$, $(5.0,7.0)$ | 71,400 | 60 | `446->996` | `1321->4578` (4578) | +316.6% | `2.96->4.60` | +0.995 (10/12) | 1848/1792 |
| `D_qs_b15_R585_s101` | $b_0=1.5$, $48\times24^2$, $(5.0,8.5)$ | 94,993 | 70 | `398->0` | `2273->2668` (2944) | −0.1% | `5.71->inf` | −0.652 (0/1) | 2/1 |
| `R_qs_b15_R685_s101` | $b_0=1.5$, $48\times24^2$, $(6.0,8.5)$, s101 | 91,611 | 80 | `743->1227` | `2258->2572` (2883) | +49.5% | `3.04->2.10` | +0.273 (7/8) | 704/688 |
| `R_qs_b15_R685_s202` | $b_0=1.5$, $48\times24^2$, $(6.0,8.5)$, s202 | 91,674 | 80 | `728->1616` | `2281->2042` (2965) | +60.3% | `3.13->1.26` | +0.266 (8/8) | 1385/1165 |
| `R_qs_b15_R685_s303` | $b_0=1.5$, $48\times24^2$, $(6.0,8.5)$, s303 | 91,798 | 80 | `742->1502` | `2254->2874` (3149) | +46.1% | `3.04->1.91` | +0.153 (7/8) | 2/0 |
| `R_qs_var20_R685_s101` | `b0_var=2.0`, $48\times24^2$, $(6.0,8.5)$ | 91,611 | 80 | `743->2019` | `2258->5214` (5214) | +170.4% | `3.04->2.58` | +0.722 (6/8) | 883/883 |
| `R_qs_b15_R685_dt05` | $b_0=1.5$, $\Delta t=0.005$ | 91,611 | 50 | `743->1273` | `2258->2903` (3085) | +39.2% | `3.04->2.28` | +0.299 (5/5) | 1/1 |
| `R_qs_b15_R685_sdx05` | $b_0=1.5$, `sense_dx=0.5` | 91,611 | 50 | `743->858` | `2258->1905` (2472) | +17.5% | `3.04->2.22` | +0.286 (3/5) | 763/763 |
| `R_qs_b15_BIG_56` | $b_0=1.5$, $56\times28^2$, $(6.5,9.5)$ | 147,519 | 60 | `929->1508` | `3186->2465` (4010) | +61.5% | `3.43->1.63` | +0.527 (6/6) | 2673/2673 |

### 4.3 Hard-Core WCA + Variance-QS Control Check (`38×24×24`, `Voth=0`)

Adding base QS ($v_0=1.0, v_1=0.15, \rho_w=0.50, s_w=0.15, D_R=0.008, D_t=0$) plus `cg_var` on stiff WCA spheres gives:
- `C_wca_qs0_s101` (`cg_var=0`): $V_1: 306\to 333$, $V_2: 1149\to 1791$, $\Delta V_{\mathrm{tot}}=+46.0\%$, $V_2/V_1: 3.75\to 5.38$, $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.006$ (5/8).
- `C_wca_cg30_s101` (`cg_var=30`): $V_1: 196\to 245$, $V_2: 1030\to 1185$, $\Delta V_{\mathrm{tot}}=+16.6\%$, $V_2/V_1: 5.26\to 4.84$, $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.016$ (6/8).
- `C_wca_cg60_s101` (`cg_var=60`): $V_1: 198\to 198$, $V_2: 1066\to 2113$, $\Delta V_{\mathrm{tot}}=+82.8\%$, $V_2/V_1: 5.38\to 10.67$, $\langle\Delta\rho_{\mathrm{out}}\rangle = +0.031$ (7/8).
No two-bubble reverse Ostwald exchange is claimed in stiff hard-core WCA + variance-QS.

---

## 5. Scope, Limitations & Open Questions

1. **Purely repulsive 3D ABPs (Part a):** Our analytical no-go theorem ($\sigma_{\mathrm{V}} > 0$ when $Q'<0$; bulk-weighted $\ell_o\to\infty$ limit $\approx -0.66\text{ to }-0.67$ for $\alpha_{p_C}=0.5, \beta_u=1.0$ and $-1^+$ only for $\beta_u \le \alpha_{p_C}$) holds within the Langford–Omar (2025) 3D mechanical closure, which omits higher-order gradients, fluctuations, and crystalline/hexatic order; our 3D WCA/harmonic runs cover finite $N\le 13{,}371$, $\ell_o\le 200$, $t\le 60$. A closure-free proof across all $\ell_o \to \infty$ and arbitrary repulsive potentials remains open.
2. **Variance-QS continuum theory vs. particles (Part b):**
   - In the DD-$\mathcal{O}(\nabla^4)$ limit, $\sigma_{\mathrm{V}} > 0$ strictly for all $b_0$ (§2.3a).
   - In the exact finite-$\tau$ 3D 1-body MS $\mathcal{O}(\nabla^4)$ closure (§2.3b), every negative-$\sigma_{\mathrm{V}}$ point at the particle-simulation quench ($T=0.5, b_0\ge 2.5$) has $\min\rho_{\mathrm{eff}} \le -17.5 < 0$, so **the gradient theory does not support the clamped $T=0.5$ particle model**.
   - At shallow quenches ($T=2.0, 3.0$), the same 1-body MS closure achieves $\sigma_{\mathrm{V}}<0, \sigma_{\mathrm{cw}}>0$ with strictly positive $\rho_{\mathrm{eff}} \ge \rho_{\mathrm{V}} > 0$, strictly monotonic $w>0$, small-gradient ratios $<1$ ($\max|\delta\rho_{\mathrm{eff}}|/s_w=0.151$ at $T=3.0, b_0=10$), and direct 3D spherical $J_r=0$ plus untruncated nonlocal Fokker–Planck confirmation — but this is a noiseless 1-body mean-field continuum closure (neglecting fluctuating hydrodynamics, $N$-body correlations, and the positive finite-$N$ shot-noise bias in empirical estimators of $|\nabla\hat{\rho}_{\mathcal{K}}|^2$ and $\operatorname{Var}_{\mathcal{K}}(\hat{\rho}_{\mathcal{K}})$) and has not been realized in direct 3D particle simulations, where $|\delta_{\mathrm{out}}| \lesssim 0.005\text{–}0.01$ at $R\sim 8$ is buried under finite-$N$ noise.
3. **Particle-level demonstration remains open:** Reproducible, fission-free, constant-volume two-bubble reverse Ostwald exchange in 3D microscopic ABP simulations (whether via variance-QS in an unclamped shallow-quench regime at very large $N$, or via microscopic realizations of $u_{\min}>0$ or $\beta_u<1$) remains open.

---

## 6. Reproducibility & File Manifest

All scripts run single-threaded (`OMP_NUM_THREADS=1`):
- `theory_3d_ostwald.py` — general $\mathcal{O}(\nabla^4)$ solver (corrected `+2*nb*psi` adjoint) + Model B/AMB+ benchmarks + 3D ABP/torque screening.
- `exact_theory_checks.py` → `theory_summary.json` — Langford–Omar (2025) exact $Q(\rho)$ theorem, convergence, $\ell_o\le 8000$ asymptotics, $\beta_u$ and $u_{\min}$ scans.
- `ostwald_var_qs_theory.py` → `ostwald_b0_scan.json` — SymPy verifications (exact adjoint identity, exact DD positivity theorem, exact finite-$\tau$ 3D 1-body MS coefficients, all residual `0`), corrected DD-$\mathcal{O}(\nabla^4)$ scan at $T=0.5$, finite-$\tau$ 3D MS scans at $T=0.5, 2.0, 3.0$ (strict `w_tol=1e-7`), grid convergence ($n=400, 800, 1600$), and direct real-space 3D spherical bubble $J_r=0$ verification ($R=100, 200, 400$).
- `full_nonlocal_fp_3d.py` → `nonlocal_fp_check.json` — independent untruncated nonlocal 3D spherical 1-body Fokker–Planck verification ($L_{\max}=4, 6$; exact 3D Gaussian $\rho_{\mathcal{K}}, \operatorname{Var}_{\mathcal{K}}(\rho_{\mathcal{K}})$; unclamped $\bar{v}(\rho_{\mathrm{eff}})$).
- `sim_3d_abp.cpp` — 3D overdamped spherical ABP simulator (WCA, harmonic, LJ, tQSAP, `cg_var`, exact nonlocal `b0_var`, `eos`, `slab`, `two_bubble`, radial profiles). Compile with `g++ -O3 -std=c++17 -march=native sim_3d_abp.cpp -o sim_3d_abp -lm`.
- `analyze_results.py` → `data/summary_metrics.json` — aggregates all 33 production CSVs (24 original + 9 new binodal-matched `M_qs_*` runs), radial profile checks, and discrete EOS $Q(\rho)$.
- `data/` — compact CSVs and radial profiles (`*_prof.csv`) for all tables above, including the new binodal-matched `M_qs_b00_s101/s202`, `M_qs_b125_s101`, `M_qs_b142_s101/s202/s303/s404`, `M_qs_b15_R685_s101`, `M_qs_b15_R55_75_s101`, and `M_slab_b15.csv`. Example CLI for the binodal-matched $48\times24^2$ runs: `./sim_3d_abp --mode wca --init two_bubble --Lx 48 --Ly 24 --Lz 24 --R1 5.8 --R2 8.0 --rho_liq 3.89 --rho_gas 1.20 --v0 8.0 --v1 1.0 --Dr 1.0 --Dt 0.5 --qs_on 1 --qs_pure 1 --grid_sense 1 --sense_sig 1.5 --sense_dx 1.0 --rho_w 1.5 --qs_w 0.5 --cg_var 3.195 --dt 0.01 --t_total 100 --t_sample 10 --rho_thresh 2.4 --seed 202 --out data/M_qs_b142_s202.csv --prof_out data/M_qs_b142_s202_prof.csv` (and `--rho_liq 2.57 --rho_gas 0.72 --cg_var 0.0 --rho_thresh 1.7` for `M_qs_b00_s101/s202`, `--rho_liq 3.80 --rho_gas 1.12 --cg_var 2.8125 --t_total 60` for `M_qs_b125_s101`).

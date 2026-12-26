# Can discharge of a deep mantle pond supply a large igneous province? (PC-010553)

**Verdict (conditional):** **Yes, under a restricted window of buoyancy, geometry, viscosity, excess temperature, and lithospheric thickness — NOT by purging the entire pond and NOT for a laterally uniform flat-topped pond or strongly compositionally dense pond.**

## 1. Executive Summary

Using an analytically verified 2D axisymmetric Extended-Boussinesq variable-viscosity Stokes + thermochemical marker-in-cell + 410/660 km phase-transition solver (`code/axisym_pond.c`, compiled in C with exact LAPACK banded LU, coupled to Katz et al. 2003 anhydrous lherzolite and Pertermann & Hirschmann 2003 G2 eclogite decompression melting), we evaluate whether a broad lower-mantle ponding zone (LMPZ; 660–1000 km depth, volume $V_0 \approx 0.90\text{–}1.07 \times 10^9\text{ km}^3$, motivated by Montagner et al. 2025) can release a buoyant, melt-producing pulse meeting both the **Ghosh, Sen & Mandal (2024)** benchmark ($V_{\text{pulse}} \ge 1.5 \times 10^7\text{ km}^3$, $V_{\text{melt}} \ge 6.5 \times 10^5\text{ km}^3$ within $\sim 1\text{ Myr}$) and **Deccan Traps** geochronological constraints ($\sim 1.0\text{–}1.5 \times 10^6\text{ km}^3$ erupted in $<1\text{ Myr}$, Schoene et al. 2019; Sprain et al. 2019).

Four quantitative findings emerge across 70+ dynamic runs plus analytical limits and spatial/temporal/marker/domain convergence:

1. **Finite-amplitude phase-barrier stabilization (triggering requirement):** A *laterally uniform* 300 km-thick hot pond ($\Delta T_0 = 400\text{ K}$, $B = 0$, $P_{660} = 0.606 < 1$) seated beneath 660 km is **self-stabilized** against small-amplitude Rayleigh–Taylor crests because hot rock crossing 660 km remains in the denser bridgmanite + ferropericlase field ($\Delta\rho_{660} = +260\text{ kg m}^{-3}$ over $|\Delta z_{660}| \approx 24\text{ km}$). Crests with $\delta h = 15\text{–}60\text{ km}$ ($5\text{–}20\%$ of $h_p$) slump flat ($u_{\max} \to 4\times 10^{-4}\text{ m yr}^{-1}$, $0\text{ km}^3$ melt), whereas turning off the 660 km phase transition causes the *same* $15\text{ km}$ bump to erupt $2.59\times 10^6\text{ km}^3$ of melt ($2.35\times 10^6\text{ km}^3\text{ Myr}^{-1}$). The nucleation threshold on a uniform pond lies at $\delta h_{\text{crit}} \approx 60\text{–}90\text{ km}$, and even $\delta h = 135\text{–}180\text{ km}$ releases only $2.4\text{–}6.9\times 10^6\text{ km}^3$ above 250 km ($73\text{–}8.7\times 10^4\text{ km}^3$ melt). By contrast, a *domed/Gaussian-bottom lensing pond* ($h(r) = h_p e^{-(r/R_p)^2}$, $R_p = 1030\text{ km}$, $h_p = 300\text{ km}$, $\delta h = 0$) or a smooth-walled finite pond **breaks out spontaneously** at the center purely from its lateral thickness/buoyancy gradient.
2. **Partial discharge, not full purging, approximately organized by $P_{660,\text{eff}}$:** Across independent sweeps of Clapeyron slope $\gamma_{660}$, density jump $\Delta\rho_{660}$, thermal expansivity $\alpha$, pond thickness $h_p$, and compositional buoyancy number $B = \Delta\rho_c / (\rho\alpha\Delta T_0)_{660}$, the maximum discharged fraction $V_{>660,\max}/V_0$ is approximately organized (with $\sim \pm 0.15$ dispersion in threshold) by the effective phase-buoyancy parameter
   $$P_{660,\text{eff}} = \frac{\Delta\rho_{660}\,|\gamma_{660}|}{\rho_{660}^2 g \alpha_{660} h_p (1 - B)}.$$
   Breakout into the upper mantle transitions across **$P_{660,\text{eff}} \approx 0.76\text{–}0.91$** — *not* a strict single-parameter collapse, because `hp_200` ($P_{660,\text{eff}} = 0.909$, `72×48` only, not re-checked at finer resolution) breaks out ($V_{>660}/V_0 = 0.189$, $V_{>250} = 51.8\times 10^6\text{ km}^3$, $V_{\text{melt}} = 0.238\times 10^6\text{ km}^3$) while `ph_dr389_g25` ($0.907$), `tc_B030_dT400` ($0.866$, confirmed trapped at `96×64`), and `ph_alpha1e5` ($0.775$, lower mean $\rho\alpha$ halves upper-mantle buoyancy) remain trapped ($V_{>250}=0$). Scoped to our reference setup ($\Delta\rho_{660}=260\text{ kg m}^{-3}$, $\gamma_{660}=-2.5\text{ MPa K}^{-1}$, $h_p=300\text{ km}$, $\Delta T_0=400\text{ K}$, depth-varying $\alpha(d)$), the compositional threshold is $B_{\text{crit}} \in (0.25, 0.30)$ ($P_{660,\text{eff}} \in (0.81, 0.87)$). Even in supercritical pure-thermal cases ($P_{660} = 0.606$), **only $\sim 29\text{–}32\%$ of the pond drains** in the primary event ($V_{>660} \approx 2.5\text{–}2.85\times 10^8\text{ km}^3$; $V_{>250} \approx 1.1\text{–}1.76\times 10^8\text{ km}^3$); the thinned outer flanks ($h(r) < h_{\text{crit}} \approx 182\text{ km}$) stay stranded below 660 km as $Q_{660}$ decays from $52.5$ to $1.6\text{ km}^3\text{ yr}^{-1}$ by $10\text{ Myr}$. Including $20\%$ recycled MORB/eclogite (Dannberg & Sobolev 2015 depth-dependent density profile) traps the pond in the transition zone ($d_{\text{top}} = 609\text{ km}$, $0$ melt).
3. **Ascent timescale, excess temperature, buoyancy, and 410 km slingshot:** Supercritical Gaussian-bottom pulses easily exceed Ghosh's $1.5\times 10^7\text{ km}^3$ solid-volume benchmark by $5\text{–}15\times$ and arrive buoyant ($\Delta\rho \approx -14$ to $-32\text{ kg m}^{-3}$ above 250 km) and hot ($\Delta T_p \approx 200\text{–}345\text{ K}$). Incubation across 660 km takes $\sim 2\text{–}14\text{ Myr}$ depending on $(\eta_{\text{UM}}, \eta_{\text{LM}}, \Delta T_0)$, followed by rapid $410 \to 250\text{ km}$ acceleration ($\sim 0.09\text{–}0.77\text{ Myr}$, sped up $1.73\times$ by the exothermic-downward / buoyant-upward 410 km phase deflection). Peak dynamic topography reaches $1.5\text{–}2.6\text{ km}$ for Deccan-scale runs, comparable to Ghosh et al. (2024)'s $1.6\text{–}2.0\text{ km}$.
4. **Meeting the Deccan melt-supply-rate benchmark ($0.65\text{–}1.5\times 10^6\text{ km}^3\text{ Myr}^{-1}$):** Whether a breakout pulse supplies LIP-scale magma fast enough depends steeply on $(\Delta T_0, \eta_{\text{UM}}, \eta_{\text{LM}}, d_{\text{LAB}}, B)$ and viscosity-jump depth:
   - **Succeeds** for low-$B$ ($B \lesssim 0.1\text{–}0.2$), thick ($h_p \gtrsim 250\text{–}300\text{ km}$), hot ponds with:
     - $\eta_{\text{UM}} = 10^{20}\text{ Pa s}$, $\eta_{\text{LM}} = 3\times 10^{21}\text{ Pa s}$, $\Delta T_0 = 400\text{ K}$, $d_{\text{LAB}} = 120\text{ km}$ (converged dynamically to $<0.5\%$ between `120×80` and extra-fine `144×96`, with `120×80` $V_{\text{melt,1Myr}} = 1.44\times 10^6\text{ km}^3$ and `144×96` $V_{\text{melt}}(3.45\text{ Myr}) = 9.82\times 10^5\text{ km}^3$, $+18\%$ over `120×80`'s $8.32\times 10^5\text{ km}^3$);
     - $\eta_{\text{UM}} = 3\times 10^{20}\text{ Pa s}$, $\eta_{\text{LM}} = 9\times 10^{21}\text{ Pa s}$, $\Delta T_0 = 500\text{ K}$, $d_{\text{LAB}} = 120\text{ km}$ ($2.22\times 10^6\text{ km}^3\text{ Myr}^{-1}$ at `72×48`, conservative lower bound);
     - Thinned/rifted lithosphere $d_{\text{LAB}} = 80\text{ km}$ even at $\Delta T_0 = 350\text{ K}$ ($0.96\times 10^6\text{ km}^3\text{ Myr}^{-1}$);
     - Cratonic lithosphere $d_{\text{LAB}} = 160\text{ km}$ (Deccan pre-breakup shield) **only for $\Delta T_0 \approx 500\text{ K}$** ($2.01\times 10^6\text{ km}^3\text{ Myr}^{-1}$ pure thermal; $0.93\times 10^6\text{ km}^3\text{ Myr}^{-1}$ with $10\%$ eclogite and $h_{\text{dyn,max}} = 1478\text{ m}$).
   - **Fails** (too slow, too cold, or trapped) when: (i) $B \ge 0.25\text{–}0.30$ or eclogite fraction $\ge 20\%$; (ii) $\Delta T_0 \le 300\text{ K}$ at $d_{\text{LAB}} \ge 120\text{ km}$ (and $\Delta T_0 = 350\text{ K}, d_{\text{LAB}} = 120\text{ km}$ gives only $0.24\times 10^6\text{ km}^3\text{ Myr}^{-1}$ even at `96×64`); (iii) $\eta_{\text{UM}} = 10^{21}\text{ Pa s}$ (takes $>20\text{ Myr}$ just to reach 250 km even at $500\text{ K}$); (iv) $\eta_{\text{LM}} \ge 10^{22}\text{ Pa s}$ at $\Delta T_0 = 400\text{ K}$ ($0.24\text{–}0.21\times 10^6\text{ km}^3\text{ Myr}^{-1}$ despite $0.63\text{–}0.78\times 10^6\text{ km}^3$ total); (v) $h_p \le 150\text{ km}$ ($P_{660} = 1.21$, trapped) or constant lower-mantle $\alpha = 10^{-5}\text{ K}^{-1}$ ($P_{660} = 0.775$, trapped); or (vi) the viscosity jump sits at $1000\text{ km}$ rather than $660\text{ km}$ (rapid broad overturn entrains more ambient rock, cooling the head by $\sim 33\text{ K}$ and suppressing anhydrous melt by $6\text{–}7\times$ at `84×56`—$1.66\times 10^5$ total / $1.48\times 10^5$ 1-Myr vs $1.19\times 10^6$ / $0.89\times 10^6\text{ km}^3$—and $>100\times$ at `72×48`).

---

## 2. Literature Context & Open Question

- **Montagner, Romanowicz, Wamba & Burgos (2025, *Geosciences* 15(11), 413; full text read):** Reviews regional full-waveform tomography beneath La Réunion (`SEMINDO-WM3`, Wamba et al. 2023) and the southern/central Atlantic (`SEMATL_23`, Munch et al. 2024), concluding that broad low-velocity LMPZs between $660$ and $\sim 1000\text{ km}$ depth may hold $\sim 10^9\text{ km}^3$ ($\sim 2000\times 2000\times 300\text{ km}^3$) and remarking qualitatively that *"if purged, upgoing material might feed the UMPZ and finally give rise to large igneous provinces."* No fluid-dynamic or melting calculation of pond discharge is presented.
- **Ghosh, Sen & Mandal (2024, *JGR Solid Earth* 129, e2024JB029020; EarthArXiv preprint 4950 full text read):** Models a 2D Cartesian thermochemical plume rising from the eastern edge of the African LLSVP beneath a moving Indian plate. Perturbation at $660\text{ km}$ produces a primary pulse of $14\text{–}15.5\times 10^6\text{ km}^3$ ($\Delta T > 500\text{ K}$ at $660\text{ km}$, cooling to $\sim 300\text{ K}$ near the $160\text{ km}$ cratonic LAB, $\sim 10\%$ eclogite, $20\times$ HPE enrichment), generating three melt pulses totaling $0.32 + 0.18 + 0.15 = 0.65\times 10^6\text{ km}^3$ within $\sim 1\text{ Myr}$ ($4\text{–}9\text{ km}^3\text{ yr}^{-1}$ peak bursts). This does **not** test spontaneous discharge of a broad $10^9\text{ km}^3$ LMPZ trapped between $660$ and $1000\text{ km}$.
- **Other relevant works checked:**
  - *Full text/abstract status:* Wamba et al. (2023, *Sci. Adv.* 9, eade3723) and Munch et al. (2024, *PNAS* 121, e2407543121) — OpenAlex abstracts read (PMC XML endpoint returned timeout/500).
  - Zhu, Balázs, Gerya & Sun (2025, *GRL* 52, e2025GL117079) — OpenAlex abstract read (Wiley returned HTTP 403, skipped); shows MTZ controls direct ascent vs stagnation and "baby plumes" from rising parent plumes.
  - Famin, Quidelleur, Michon & Arnould (2026, *Nat. Commun.*, `10.1038/s41467-026-72855-1`) — OpenAlex abstract read (Nature returned HTTP 503, skipped); reports $370 \pm 202\text{ kyr}$ synchronized Mascarene volcanic cycles.
  - Schoene et al. (2019, *Science* 363, 862) and Sprain et al. (2019, *Science* 363, 866) — OpenAlex abstracts read; $>90\%$ of Deccan Traps ($>1\text{–}1.5\times 10^6\text{ km}^3$) erupted within $<1\text{ Myr}$ (4 pulses in Schoene 2019; quasi-continuous with $\sim 75\%$ post-KPB in Sprain 2019).
  - Aldred (2026, Zenodo `10.5281/zenodo.24274203`) — metadata/abstract retrieved via OpenAlex API (`https://api.openalex.org/works/https://doi.org/10.5281/zenodo.24274203`; Zenodo returned HTTP 403, skipped); static 1D Clapeyron deflection / buoyancy-reduction note only, no convection simulation of pond discharge.
  - Wang (2025, `egusphere-egu25-1969`) — EGU abstract page read (notes withdrawal after no-show).
  - Classical foundations cited for standard equations/parameters: Christensen & Yuen (1985, *JGR* 90, 10291), Katz, Spiegelman & Langmuir (2003, *G-Cubed* 4, 1073; constants verified via open `pyMelt`), Pertermann & Hirschmann (2003, *JGR* 108(B2), 2125; constants verified via open `pyMelt`), Katsura (2022, *JGR*, revised adiabat: 1839 K at 410 km, 1994/1960 K across 660 km), Dziewonski & Anderson (1981, PREM: 3543/3723 kg m$^{-3}$ at 410 km, 3992/4381 kg m$^{-3}$ at 660 km), Rudolph et al. (2015, *Science* 350, 1349, mid-mantle viscosity jump), Dannberg & Sobolev (2015, *G-Cubed*) and Hirose et al. (1999, *Nature*, recycled basalt density crossover near 660–720 km).

**Gap addressed:** None of the reviewed studies quantitatively simulates the convective release of a broad $660\text{–}1000\text{ km}$ LMPZ across the $660\text{ km}$ phase boundary (including the $410\text{ km}$ phase transition, depth- and temperature-dependent viscosity, compositional density, and parameterized decompression melting) to determine whether, when, and how fast it can supply a Deccan-scale LIP.

---

## 3. Physical & Numerical Model (`code/axisym_pond.c`)

### 3.1 Governing Equations
We solve incompressible 2D axisymmetric Extended-Boussinesq variable-viscosity Stokes flow in cylindrical coordinates $(r, z)$ ($z$ upward, depth $d = Z_{\max} - z$, default $R_{\max} = 2400\text{ km}$, $Z_{\max} = 1320\text{ km}$):
$$\nabla \cdot \mathbf{u} = \frac{1}{r}\frac{\partial (r u_r)}{\partial r} + \frac{\partial u_z}{\partial z} = 0, \qquad -\nabla p + \nabla\cdot\!\left[\eta\left(\nabla\mathbf{u} + (\nabla\mathbf{u})^T\right)\right] - \delta\rho\,\mathbf{g}_{\downarrow} = \mathbf{0},$$
with $g = 9.81\text{ m s}^{-2}$, free-slip impermeable boundaries on all four walls (plus a no-slip-top control run), and density perturbation
$$\delta\rho(r,z) = -\rho_{\text{ref}}(d)\,\alpha(d)\,(T - T_a(d)) + \Delta\rho_c(d)\,C + \sum_{k\in\{410,660\}} \Delta\rho_k \left[\Gamma_k(d,T) - \Gamma_k(d,T_a(d))\right].$$
Here:
- $\rho_{\text{ref}}(d)$ is a smooth PREM-like profile ($3350 \to 3543/3723 \to 3992/4381 \to 4750\text{ kg m}^{-3}$).
- $\alpha(d) = \alpha_0 \exp(-d / d_\alpha)$ with $\alpha_0 = 3.0\times 10^{-5}\text{ K}^{-1}$, $d_\alpha = 1800\text{ km}$ ($\alpha_{660} = 2.08\times 10^{-5}\text{ K}^{-1}$, $\alpha_{120} = 2.81\times 10^{-5}\text{ K}^{-1}$); constant $\alpha = 10^{-5}\text{ K}^{-1}$ is tested separately.
- Phase indicator $\Gamma_k(d,T) = \tfrac{1}{2}[1 + \tanh(\pi_k / w_k)]$, where excess pressure $\pi_k = \rho_k g (d - d_k) - \gamma_k (T - T_k)$ and $w_k = \rho_k g\,\delta d_k$ (default fixed physical half-width $\delta d_k = 15\text{ km}$; tested at $8, 15, 25\text{ km}$). **Clausius–Clapeyron signs:**
  - At $660\text{ km}$ ($\gamma_{660} < 0$, default $-2.5\text{ MPa K}^{-1}$, $\Delta\rho_{660} = 260\text{ kg m}^{-3}$, $\rho_{660} = 4186.5\text{ kg m}^{-3}$): hot rock elevates the phase boundary ($\pi_{660} > 0$ above $660\text{ km}$), placing dense bridgmanite+ferropericlase in the ringwoodite field (negative buoyancy opposing ascent), while upwelling release of latent heat is **exothermic** ($\Delta T_{L,660} \approx +55.0\text{ K}$ at ambient $T_{660}=1855.1\text{ K}$; $+57.9\text{ K}$ at $1950\text{ K}$; $+64.9\text{ K}$ in the $+300\text{ K}$ hot-plume benchmark of Section 4).
  - At $410\text{ km}$ ($\gamma_{410} = +3.0\text{ MPa K}^{-1}$, $\Delta\rho_{410} = 180\text{ kg m}^{-3}$, $\rho_{410} = 3633.0\text{ kg m}^{-3}$): hot rock depresses the phase boundary (light olivine in the wadsleyite field, positive buoyancy boost), while upwelling latent heat is **endothermic** ($\Delta T_{L,410} \approx -58.0\text{ K}$ at ambient $T_{410}=1773.1\text{ K}$; $-58.9\text{ K}$ at $1800\text{ K}$).
  - Ambient adiabat $T_a(d)$ ($T_{p,0} = 1600\text{ K}$) integrates both adiabatic compression and equilibrium latent-heat jumps ($T_{410} = 1773.1\text{ K}$, $T_{660} = 1855.1\text{ K}$), ensuring zero ambient buoyancy anomaly at $t=0$.
- Energy equation (Christensen & Yuen 1985 effective-heat-capacity formulation, $C_p = 1250\text{ J kg}^{-1}\text{ K}^{-1}$, $\kappa = 10^{-6}\text{ m}^2\text{ s}^{-1}$):
  $$\left(C_p + \sum_k \frac{\gamma_k^2 \Delta\rho_k T}{\rho_k^2}\Gamma_k'\right)\frac{DT}{Dt} = C_p \kappa \nabla^2 T - \left(\alpha g T + \sum_k \frac{\gamma_k \Delta\rho_k T \rho_k g}{\rho_k^2}\Gamma_k'\right) u_z + \frac{\Phi_{\text{visc}}}{\rho_0},$$
  with $\Phi_{\text{visc}} = 2\eta(\dot\varepsilon_{rr}^2 + \dot\varepsilon_{zz}^2 + \dot\varepsilon_{\phi\phi}^2 + 2\dot\varepsilon_{rz}^2)$, Dirichlet $T(d=0) = 300\text{ K}$ with an initial error-function conductive lithosphere of thickness $d_{\text{LAB}}$ ($\text{erf}[d/(d_{\text{LAB}}/1.65)]$), and insulating excess-heat flux $\partial_z(T - T_a) = 0$ at $z=0$.
- Arrhenius rheology:
  $$\eta(d,T,C) = \operatorname{clip}\!\left[\eta_{\text{bg}}(d)\,\exp\!\left(\frac{E_a}{R}\left[\frac{1}{T}-\frac{1}{T_a(d)}\right]\right)\zeta_c^{C},\; \eta_{\min},\; \eta_{\max}\right],$$
  with default $E_a = 300\text{ kJ mol}^{-1}$, $\zeta_c = 1$, $\eta_{\min} = 0.01\,\eta_{\text{UM}}$ (verified identical to $0.003\,\eta_{\text{UM}}$!), $\eta_{\max} = 1000\,\eta_{\text{UM}}$, and a smooth $25\text{ km}$ transition from $\eta_{\text{UM}}$ to $\eta_{\text{LM}}$ at $d_{\text{visc}} = 660\text{ km}$ (or $1000\text{ km}$).

### 3.2 Discretization & Melting Tracker
- **Stokes:** Staggered MAC grid $(u_r, u_z, p)$ assembled directly from the discrete axisymmetric viscous dissipation functional $\Psi = \frac{1}{2}\int 2\pi r \cdot 2\eta\,\operatorname{tr}(\dot{\boldsymbol{\varepsilon}}^2)\,dr\,dz$ with geometric-mean vertex viscosity and exact $G = D^T$ coupling, solved directly by LAPACK `dgbtrf_`/`dgbtrs_`. Relative divergence satisfies $\|\nabla\cdot\mathbf{u}\|_{\max} L / u_{\max} < 2.4\times 10^{-10}$ across all 53 Suite 2 runs (typically $10^{-14}\text{–}10^{-12}$).
- **Advection & diffusion:** Strang-split implicit backward-Euler diffusion + sources, coupled to 2nd-order SSP-RK2 conservative finite-volume advection with van Leer flux limiter. Composition $C$ and pond origin are tracked by $m_p^2 = 16$ Lagrangian markers per cell (tested at $4, 16, 36$/cell) carrying fixed exact initial cylindrical volume $V_m = 2\pi r_{m,0}\Delta r_m\Delta z_m$ ($0.0000\%$ total pond-volume drift across all runs!), advected by RK2 midpoint interpolation.
- **Decompression melting:** Each pond marker entering $[d_{\text{LAB}}, 350\text{ km}]$ evaluates equilibrium latent-heat-balanced melt fraction $F(P, T)$ using Katz, Spiegelman & Langmuir (2003) anhydrous lherzolite ($A_1=1085.7, A_2=132.9, A_3=-5.1, B_1=1475, B_2=80, B_3=-3.2, C_1=1780, C_2=45, C_3=-2.0, M_{\text{cpx}}=0.17, r_1=0.5, r_2=0.08, \beta_{1,2}=1.5, \Delta S_f=407\text{ J kg}^{-1}\text{ K}^{-1}$), recording peak $F_{\text{peak},m}$ (no double-counting during lateral spreading). This matches a full 1D isentropic decompression ODE within $\Delta F \le 0.01$ across $\Delta T_p = 100\text{–}500\text{ K}$ and $d_{\text{LAB}} = 80\text{–}160\text{ km}$, and gives $F = 4.8\%$ at $\Delta T_p = 300\text{ K}, d_{\text{LAB}} = 160\text{ km}$ — consistent with Ghosh et al. (2024)'s reported partial melting of $<5\%$ (ratio of their reported melt and pulse volumes: $0.65\times 10^6 / 15\times 10^6 \approx 4.3\%$). Optional eclogite runs (`ecl_mode=1`, Dannberg & Sobolev 2015 / Hirose et al. 1999 density curve: $+120, +200, +150, -100, +80\text{ kg m}^{-3}$ scaled by $f_{\text{ecl}}$) add Pertermann & Hirschmann (2003) G2 pyroxenite melting ($T_{\text{sol}} = 920+130P$, $T_{\text{liq}} = 1175+114P\ ^\circ\text{C}$, $F = 0.7368 T'^2 + 0.2632 T'$, $\Delta S_f = 300\text{ J kg}^{-1}\text{ K}^{-1}$; note extrapolation beyond its 2–3 GPa calibration).
- **Flux diagnostic:** Eulerian integral $Q_{660}(t) = \int_0^{R_{\max}} 2\pi r\,C(r, d_{660}, t)\,u_z(r, d_{660}, t)\,dr$ (noise-free). Dynamic topography $h_{\text{dyn}} = (p - 2\eta\partial_z u_z)/(3300\,g)$ at $z=Z_{\max}$.

---

## 4. Analytical Verification Benchmarks

| Benchmark | Parameters | Analytical | Numerical | Relative Error |
|---|---|---:|---:|---:|
| Axisymmetric Bessel-$J_0$ RT growth rate ($\eta_1=\eta_2=10^{20}$) | $h_1=h_2=500\text{ km}$, $k_1=j_{1,1}/R_{\max}$ | $1.533173\times 10^{-13}\text{ s}^{-1}$ | $N=32$: $1.529282\times 10^{-13}$ | $2.54\times 10^{-3}$ |
| | | | $N=64$: $1.532198\times 10^{-13}$ | $6.36\times 10^{-4}$ ($O(\Delta x^{2.00})$) |
| | | | $N=96$: $1.532739\times 10^{-13}$ | $2.83\times 10^{-4}$ ($O(\Delta x^{2.00})$) |
| | | | $N=128$: $1.532929\times 10^{-13}$ | **$1.59\times 10^{-4}$ (0.016%)** |
| RT growth rate, 10× jump ($\eta_1/\eta_2=0.1$) | Same geometry | $2.840080\times 10^{-13}\text{ s}^{-1}$ | $N=128$: $2.839047\times 10^{-13}$ | **$3.64\times 10^{-4}$ (0.036%)** |
| RT growth rate, 100× jump ($\eta_1/\eta_2=0.01$) | Same geometry | $3.118719\times 10^{-13}\text{ s}^{-1}$ | $N=96$: $3.117787\times 10^{-13}$ | **$2.99\times 10^{-4}$ (0.030%)** |
| Hadamard–Rybczynski sphere ($\lambda=1$, $\lambda=100$, $\lambda=0.01$) | $R=200\text{ km}$, $R_{\max}=Z_{\max}=4000\text{ km}$ ($a/R_{\max}=0.05$) | Center $u_z(0)/v_{\text{HR}}=1.250, 1.495, 1.005$ | $N=128$: $1.156, 1.506, 0.856$ (mean/HR: $0.916, 0.954, 0.851$) | Matches wall-retarded Stokes |
| 660 km phase buoyancy column ($\Delta T=+300\text{ K}$) | $\gamma=-2.5\text{ MPa K}^{-1}$, $\Delta\rho=260$ | $4.7480\times 10^6\text{ kg m}^{-2}$ | $4.7480\times 10^6$ | **$8.4\times 10^{-15}$** |
| 410 km phase buoyancy column ($\Delta T=+300\text{ K}$) | $\gamma=+3.0\text{ MPa K}^{-1}$, $\Delta\rho=180$ | $-4.5455\times 10^6\text{ kg m}^{-2}$ | $-4.5455\times 10^6$ | **$2.5\times 10^{-15}$** |
| 660 km latent heat jump | $\rho_{660}=4186.5$, $T_{660}+300$ | $64.904\text{ K}$ | $64.895\text{ K}$ | **$1.4\times 10^{-4}$** |
| Null test ($\Delta T_0=0, \Delta\rho_c=0$) | `72×48`, $t=2\text{ Myr}$ | $u = 0$ | $u_{\max} = 0.0000\text{ m yr}^{-1}$ | Exact hydrostatic |
| Pond marker volume conservation | All 53 Suite 2 runs | $0\%$ drift | $0.00000\%$ drift | Machine-exact |

---

## 5. Key Results

### 5.1 Suite 1 — Triggering Mechanism & Nucleation Threshold (`data/suite1_summary.csv`)
On a laterally uniform $300\text{ km}$-thick hot pond ($R_{\max}=600\text{ km}$, $R_p=1200\text{ km}$, $\Delta T_0=400\text{ K}$, $\eta_{\text{UM}}=10^{20}$, $\eta_{\text{LM}}=3\times 10^{21}\text{ Pa s}$, $\gamma_{660}=-2.5\text{ MPa K}^{-1}$, $\Delta\rho_{660}=260\text{ kg m}^{-3}$, $P_{660}=0.606$):
- **$\delta h = 15, 30, 45, 60\text{ km}$ (5–20% of $h_p$):** All **slump back** toward $660\text{ km}$ ($u_{\max} \to 0.0004\text{–}0.0012\text{ m yr}^{-1}$, $V_{>250} = 0$, $V_{\text{melt}} = 0$).
- **No-phase control ($\delta h = 15\text{ km}$, `no_phase=1`):** Immediately accelerates to $6.26\text{ m yr}^{-1}$, reaching $137\text{ km}$ in $3.0\text{ Myr}$, discharging $1.68\times 10^8\text{ km}^3$ ($Q_{660,\text{pk}} = 113.8\text{ km}^3\text{ yr}^{-1}$), yielding $2.59\times 10^6\text{ km}^3$ melt ($2.35\times 10^6\text{ km}^3\text{ Myr}^{-1}$).
- **$\delta h = 90\text{ km}$ (30%):** Slowly initiates upward creep ($d_{\text{top}}=556\text{ km}$ at $5\text{ Myr}$, $u_{\max}=0.026\text{ m yr}^{-1}$).
- **$\delta h = 135\text{–}180\text{ km}$ (45–60%):** Breaks through to $110\text{–}116\text{ km}$ but releases only $2.39\text{–}6.87\times 10^6\text{ km}^3$ above $250\text{ km}$ ($\Delta T_{>250}=135\text{–}194\text{ K}$, $V_{\text{melt}} = 73\text{–}8.68\times 10^4\text{ km}^3$).
- **Why finite ponds differ:** A sharp-edged finite cylinder (`pond_shape=0`) produces an axisymmetric **rim-torus** artifact at $r \approx R_p$ (confirmed via 2D snapshots). Therefore, all production sweeps use a rim-free **Gaussian-bottom lensing pond** (`pond_shape=1`, $R_p=1030\text{ km}$, $h_p=300\text{ km}$, $V_0 = 8.95\times 10^8\text{ km}^3$, zero crest bump $\delta h = 0$), which discharges as a clean single central plume (`g1e9_seed000`, `84×56`: $V_{>660}=2.74\times 10^8\text{ km}^3$, $V_{>250}=1.56\times 10^8\text{ km}^3$, $V_{\text{melt}}=2.09\times 10^6\text{ km}^3$, $V_{\text{melt,1Myr}}=8.91\times 10^5\text{ km}^3$, $h_{\text{dyn,max}}=1871\text{ m}$), matching $\delta h = 15\text{ km}$ (`g1e9_seed005`: $V_{\text{melt,1Myr}}=9.33\times 10^5\text{ km}^3$) to $<5\%$. A smooth-walled flat-top cylinder (`f1e9_ew200_a005`, `edge_w=200 km`) similarly yields $V_{\text{melt,1Myr}} = 8.83\times 10^5\text{ km}^3$.

### 5.2 Suite 2 — 53-Run Parameter Sweep + 6 Extensions (`data/suite2_summary.csv`)
All Suite 2 runs are at `72×48` ($\Delta r = 33.3\text{ km}, \Delta z = 27.5\text{ km}$). As Suite 3 proves below, `72×48` matches `120×80` to $<5\%$ for dynamical quantities ($t_{410}, t_{250}, V_{>660}, V_{>250}, h_{\text{dyn}}, P_{660,\text{eff,crit}}$), while **underpredicting $V_{\text{melt,1Myr}}$ by $\sim 2\times$ near the $d_{\text{LAB}}=120\text{ km}$ solidus threshold** (so Suite 2 melt values are conservative lower bounds).

**Selected decisive runs:**

| Run | Key parameter | $P_{660,\text{eff}}$ | $t_{250}$ (Myr) | $V_{>660}$ ($10^6\text{ km}^3$) | $V_{>250}$ ($10^6\text{ km}^3$) | $Q_{660,\text{pk}}$ ($\text{km}^3\text{ yr}^{-1}$) | $\Delta T_{>250}$ (K) | $V_{\text{melt}}$ ($10^6\text{ km}^3$) | Peak 1-Myr melt ($10^6\text{ km}^3$) | $h_{\text{dyn,pk}}$ (m) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `g_dT200_e1e20` | $\Delta T=200$, $\eta=10^{20}$ | 0.606 | 6.29 | 259 | 86 | 24.6 | 139 | 0.00 | 0.00 | 845 |
| `g_dT300_e1e20` | $\Delta T=300$, $\eta=10^{20}$ | 0.606 | 3.82 | 260 | 126 | 38.1 | 178 | 0.045 | 0.018 | 1249 |
| `g_dT350_e1e20` | $\Delta T=350$, $\eta=10^{20}$ | 0.606 | 3.13 | 258 | 131 | 45.2 | 213 | 0.254 | 0.108 | 1502 |
| `ext_dT400_long` | $\Delta T=400$, $\eta=10^{20}$ ($10\text{ Myr}$) | 0.606 | 2.63 | 285 | 176 | 52.5 | 198 | 1.78 | 0.594* | 1810 |
| `g_dT500_e1e20` | $\Delta T=500$, $\eta=10^{20}$ | 0.606 | 1.98 | 266 | 145 | 68.0 | 329 | 6.52 | 5.24 | 2604 |
| `g_dT400_e3e19` | $\Delta T=400$, $\eta=3\times 10^{19}$ | 0.606 | 0.79 | 277 | 172 | 174.6 | 219 | 2.27 | 1.83 | 1857 |
| `g_dT400_e3e20` | $\Delta T=400$, $\eta=3\times 10^{20}$ | 0.606 | 7.95 | 256 | 113 | 17.4 | 256 | 0.418 | 0.092 | 1767 |
| `g_dT500_e3e20` | $\Delta T=500$, $\eta=3\times 10^{20}$ | 0.606 | 5.91 | 263 | 129 | 22.6 | 330 | 4.80 | 2.22 | 2532 |
| `g_dT500_e1e21` | $\Delta T=500$, $\eta=10^{21}$ | 0.606 | $>20$ | 201 | 0 | 6.7 | — | 0.00 | 0.00 | 1248 |
| `tc_B010_dT400` | $B=0.10$ | 0.673 | 3.37 | 227 | 123 | 42.2 | 217 | 1.01 | 0.392 | 1414 |
| `tc_B020_dT400` | $B=0.20$ | 0.758 | 5.17 | 161 | 64 | 32.8 | 194 | 0.332 | 0.156 | 917 |
| `ext_B025_dT400` | $B=0.25$ (marginal) | 0.808 | 11.44 | 116 | 1.6 | 28.4 | 170 | 0.00 | 0.00 | 133 |
| `tc_B030_dT400` | $B=0.30$ (trapped) | 0.866 | — | 101 | 0 | 24.1 | — | 0.00 | 0.00 | 121 |
| `ecl_f10_dT400` | $10\%$ eclogite (depth-dep.) | 0.606 | 5.15 | 218 | 52 | 48.1 | 262 | 0.226 | 0.174 | 887 |
| `ecl_f20_dT400` | $20\%$ eclogite (trapped) | 0.606 | — | 173 | 0 | 44.5 | — | 0.00 | 0.00 | 162 |
| `ecl_f10_craton` | $\Delta T=500$, $10\%$ ecl, $d_{\text{LAB}}=160$ | 0.606 | 3.57 | 240 | 59 | 61.6 | 343 | 1.05 | 0.932 | 1478 |
| `lab80_dT350` | $\Delta T=350$, $d_{\text{LAB}}=80\text{ km}$ | 0.606 | 3.00 | 262 | 139 | 46.6 | 208 | 2.42 | 0.962 | 1574 |
| `lab160_dT400` | $\Delta T=400$, $d_{\text{LAB}}=160\text{ km}$ | 0.606 | 2.77 | 259 | 114 | 50.6 | 260 | 0.082 | 0.052 | 1785 |
| `lab160_dT500` | $\Delta T=500$, $d_{\text{LAB}}=160\text{ km}$ | 0.606 | 2.09 | 261 | 104 | 65.7 | 345 | 2.31 | 2.01 | 2577 |
| `ph_dr200_g20` | Ghosh $\gamma=-2$, $\Delta\rho_{660}=200$ | 0.373 | 1.99 | 418 | 206 | 91.9 | 262 | 1.47 | 0.828 | 2283 |
| `ph_dr389_g25` | PREM $\Delta\rho_{660}=389$ (trapped) | 0.907 | — | 88 | 0 | 30.1 | — | 0.00 | 0.00 | 166 |
| `ph_alpha1e5` | Constant $\alpha=10^{-5}$ (trapped) | 0.775 | — | 136 | 0 | 21.9 | — | 0.00 | 0.00 | 86 |
| `ext_lm1e22_t9` | $\eta_{\text{LM}}=10^{22}$ ($100\times$ jump) | 0.606 | 5.77 | 209 | 68 | 18.3 | 218 | 0.634 | 0.238 | 1156 |
| `ext_lm3e22_t30` | $\eta_{\text{LM}}=3\times 10^{22}$ ($300\times$ jump) | 0.606 | 13.52 | 235 | 75 | 6.5 | 154 | 0.782 | 0.210 | 1173 |
| `ext_dvisc1000_t7` | Jump at $1000\text{ km}$ (not $660$) | 0.606 | 1.80 | 295 | 240 | 146.5 | 204 | 0.003 | 0.003 | 2537 |
| `hp_150` | $h_p=150\text{ km}$, $R_p=1457$ (trapped) | 1.212 | — | 93 | 0 | 17.5 | — | 0.00 | 0.00 | 101 |
| `hp_200` | $h_p=200\text{ km}$, $R_p=1262$ | 0.909 | 5.05 | 159 | 52 | 29.6 | 190 | 0.238 | 0.112 | 1039 |
| `hp_450` | $h_p=450\text{ km}$, $R_p=841$ | 0.404 | 1.74 | 393 | 261 | 99.8 | 273 | 2.83 | 1.45 | 2438 |
| `ph_no_g410` | Ablation: $\gamma_{410}=0$ | 0.606 | 2.75 | 273 | 163 | 52.8 | 235 | 1.83 | 0.723 | 1739 |
| `ph_no_latent` | Ablation: no latent heat | 0.606 | 2.64 | 277 | 149 | 56.9 | 243 | 1.19 | 0.560 | 1846 |
| `ext_emin0003` | Viscosity clip $0.003\,\eta_{\text{UM}}$ | 0.606 | 2.63 | 264 | 145 | 52.5 | 243 | 1.26 | 0.594 | 1810 |
| `vh_noslip` | No-slip top wall | 0.606 | 2.64 | 262 | 142 | 52.3 | 244 | 1.07 | 0.513 | 1667 |

*\*At `120×80`, `g_dT400_e1e20` reaches $V_{\text{melt,1Myr}} = 1.444\times 10^6\text{ km}^3$ (`Vmelt = 1.868e6 km³` at $4.2\text{ Myr}$); see Section 6.*

**Notable physical sensitivities:**
- **410 km slingshot vs. latent heat:** Disabling $\gamma_{410}$ slows $410 \to 250\text{ km}$ transit from $0.147$ to $0.255\text{ Myr}$ ($1.73\times$) and cuts peak velocity from $7.42$ to $4.39\text{ m yr}^{-1}$, whereas disabling latent heat changes $t_{250}$ by only $+0.012\text{ Myr}$ ($+0.5\%$) because $+58\text{ K}$ warming at $660\text{ km}$ and $-59\text{ K}$ cooling at $410\text{ km}$ nearly cancel.
- **Nozzle effect of the viscosity jump depth:** Moving the $30\times$ viscosity jump from $660\text{ km}$ to $1000\text{ km}$ (`ext_dvisc1000_t7` at `72×48`; confirmed at `84×56` in `F_dvisc1000`) nearly triples peak flux ($146.5$ vs $52.5\text{ km}^3\text{ yr}^{-1}$) and delivers $1.7\times$ more volume above $250\text{ km}$ ($240$ vs $145\times 10^6\text{ km}^3$), yet **suppresses melt sharply** at $\Delta T_0=400\text{ K}$ ($3.0\times 10^3\text{ km}^3$ at `72×48`; $1.66\times 10^5\text{ km}^3$ total / $1.48\times 10^5\text{ km}^3$ 1-Myr at `84×56` vs $1.19\times 10^6$ / $0.89\times 10^6\text{ km}^3$ for `A_grid_84x56`, a **$6\text{–}7\times$ reduction**) because the broader, more vigorously overturning diapir entrains more ambient mantle ($C_{>410}=0.740$ at $t=4.5\text{ Myr}$ in `vh_dvisc1000`, falling to $0.704$ at $t=7.0\text{ Myr}$ in `ext_dvisc1000_t7`, vs $0.768$ in `g_dT400_e1e20` at $5.5\text{ Myr}$) and cools the head below the core of the $113\text{–}138\text{ km}$ dry solidus.
- **Eclogite trade-off:** Adding $10\%$ recycled basaltic crust with the Dannberg & Sobolev (2015) density curve reduces melt at $\Delta T_0=400\text{ K}$ ($1.26 \to 0.23\times 10^6\text{ km}^3$) and at $500\text{ K}$ cratonic ($2.31 \to 1.05\times 10^6\text{ km}^3$): the negative compositional buoyancy slows ascent and stops the head deeper ($139\text{–}165\text{ km}$ vs $114\text{–}156\text{ km}$), outweighing the lower G2 pyroxenite solidus; at $20\%$ eclogite, the pond stalls permanently at $609\text{ km}$.
- **Minimum viscosity clip & rheology:** `eta_min_fac = 0.003` and `0.01` produce bit-for-bit identical output (confirming the $0.01$ clip is never triggered). Setting `Ea = 0` removes the stiff lithosphere entirely ($d_{\text{top}} \to 0\text{ km}$, unphysical $60\times 10^6\text{ km}^3$ melt), confirming the necessity of temperature-dependent viscosity. Compositionally stiffer pond material (`zeta_c = 10`) slows ascent ($t_{250}=3.46\text{ Myr}$) while reducing entrainment/flattening so the plume punches shallower ($94\text{ km}$), boosting melt ($5.23\times 10^6\text{ km}^3$).

---

## 6. Numerical Convergence & Sensitivity (`data/suite3_summary.csv`)

### 6.1 Spatial Grid Convergence (Case A: $\Delta T_0=400\text{ K}$, $\eta_{\text{UM}}=10^{20}$, $\eta_{\text{LM}}=3\times 10^{21}$, $B=0$, fixed $\delta d_{660,410}=15\text{ km}$)
Evaluated at common time $t = 3.45\text{ Myr}$ (with extra-fine `144×96` run to $3.50\text{ Myr}$, one resolution beyond the relied-on `120×80` grid; `cfl=0.35` on `72–120`, `0.45` on `144`):

| Grid | $\Delta r \times \Delta z$ (km) | $t_{410}$ (Myr) | $t_{250}$ (Myr) | $V_{>660}$ ($10^6\text{ km}^3$) | $V_{>250}$ ($10^6\text{ km}^3$) | $\Delta T_{>250}$ (K) | $V_{\text{melt}}(3.45)$ ($10^6\text{ km}^3$) | $V_{\text{melt,1Myr}}$ ($10^6\text{ km}^3$) | $h_{\text{dyn,pk}}$ (m) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `72×48` | $33.3\times 27.5$ | 2.4587 | 2.6089 | 222.0 | 69.9 | 296.6 | 0.350 | 0.600 | 1794 |
| `84×56` | $28.6\times 23.6$ | 2.4293 | 2.5737 | 228.2 | 74.0 | 306.3 | 0.565 | 0.891 | 1869 |
| `96×64` | $25.0\times 20.6$ | 2.4465 | 2.5892 | 233.3 | 73.8 | 314.0 | 0.736 | 1.178 | 1886 |
| `120×80` | $20.0\times 16.5$ | 2.4860 | 2.6301 | 234.6 | 69.2 | 324.0 | 0.832 | 1.444 | 1843 |
| **`144×96`** | **$16.7\times 13.8$** | **2.4839** | **2.6267** | **234.3** | **69.5** | **330.8** | **0.982** | **1.068\*** | **1840** |

*\*`144×96` stopped at $t=3.50\text{ Myr}$, capturing only $\sim 0.8\text{ Myr}$ after melting onset ($\sim 2.7\text{ Myr}$), so its partial 1-Myr window is a lower bound; apples-to-apples comparison at $t=3.45\text{ Myr}$ gives $0.982$ vs $0.832\times 10^6\text{ km}^3$ ($+18.0\%$, slope $0.0544\times 10^6\text{ km}^3\text{ km}^{-1}$ of $\Delta z$, matching `72→84` at $0.0547\times 10^6\text{ km}^{-1}$ and `84→96` at $0.0581\times 10^6\text{ km}^{-1}$, and exceeding `96→120` at $0.0233\times 10^6\text{ km}^{-1}$).*

Between `120×80` and extra-fine `144×96`, **all dynamical quantities agree to $<0.5\%$** ($t_{410}: 0.08\%$, $t_{250}: 0.13\%$, $V_{>660}: 0.13\%$, $V_{>250}: 0.40\%$, $h_{\text{dyn,pk}}: 0.13\%$), whereas **$V_{\text{melt}}(3.45\text{ Myr})$ is still climbing roughly linearly with $\Delta z$** ($\Delta T_{>250}$ rises nearly linearly at $+2.45\text{ K km}^{-1}$ from `120→144`, vs $+2.43\text{ K km}^{-1}$ from `96→120`) and has **not** yet reached asymptotic deceleration at `144×96` (so finite-grid melt estimates are conservative lower bounds; linear $\Delta z\to 0$ extrapolation gives $\sim 1.59\times 10^6\text{ km}^3$ at $3.45\text{ Myr}$, and `cfl=0.45` on `144×96` vs `0.35` on `120×80` is $\sim 1\text{–}2\%$ conservative based on Table 6.2).

### 6.2 CFL, Marker Count, Domain Size, Phase Width & Case B Checks
| Test | Comparison | $t_{250}$ (Myr) | $V_{>660}(t)$ ($10^6\text{ km}^3$) | $V_{\text{melt,1Myr}}$ ($10^6\text{ km}^3$) | Takeaway |
|---|---|---:|---:|---:|---|
| CFL (`72×48`) | `0.50` / `0.35` / `0.20` | 2.645 / 2.609 / 2.583 | 223.4 / 222.0 / 220.8 | 0.591 / 0.600 / 0.610 | $<1.6\%$ drift across $2.5\times$ $\Delta t$ |
| Markers/cell (`72×48`) | $4$ / $16$ / $36$ | 2.609 / 2.609 / 2.609 | 220.4 / 222.0 / 222.2 | 0.602 / 0.600 / 0.599 | $<0.1\%$ from 16 to 36/cell |
| Domain (`~33×28 km`) | `2400×1320` vs `3200×1600` | 2.609 vs 2.236 | 222.0 vs 260.7 | 0.600 vs 0.608 | Wider box speeds ascent $14\%$, $+17\%$ $V_{>660}$; melt $+1.3\%$ |
| Phase width (`84×56`) | `25` / `15` / `8 km` | 2.586 / 2.574 / 2.775 | 249.0 / 228.2 / 164.9 | 0.917 / 0.891 / 0.228 | $15\approx 25\text{ km}$ ($<3\%$ melt); $8\text{ km}$ ($0.34\Delta z$, sub-grid) strengthens barrier |
| Case B ($\eta=3\times 10^{20}, 350\text{ K}$) | `72×48` vs `96×64` ($12\text{ Myr}$) | 9.484 vs 9.098 | 223.3 vs 233.3 | 0.009 vs 0.020 | $4\%$ dynamical diff; both far below Deccan |

### 6.3 Fine-Grid Re-Checks of Near-Threshold Suite 2 Boundaries
| Case | Grid | $t_{250}$ (Myr) | $V_{>660,\max}$ ($10^6\text{ km}^3$) | $V_{>250,\max}$ ($10^6\text{ km}^3$) | $V_{\text{melt,end}}$ ($10^6\text{ km}^3$) | $V_{\text{melt,1Myr}}$ ($10^6\text{ km}^3$) | Confirms Suite 2 boundary? |
|---|---|---:|---:|---:|---:|---:|---|
| `F_dT350_e1e20` | `96×64` | 2.984 | 251.4 | 114.8 | 0.354 | 0.242 (vs 0.108) | **Yes** — still $2.7\times$ below $0.65\times 10^6$ |
| `F_dT400_e3e20` | `84×56` | 7.828 | 238.8 | 80.2 | 0.342 | 0.156 (vs 0.092) | **Yes** — still $4.2\times$ below $0.65\times 10^6$ |
| `F_lab160_dT400` | `84×56` | 2.719 | 250.9 | 93.8 | 0.094 | 0.069 (vs 0.052) | **Yes** — still $\sim 9\times$ below $0.65\times 10^6$ |
| `F_B025_dT400` | `96×64` | 8.789 | 129.5 | 19.9 | 0.143 | 0.073 (vs 0.000) | **Yes** — marginal breakout at $B=0.25$ |
| `F_B030_dT400` | `96×64` | — | 110.9 | 0.0 | **0.000** | **0.000** ($d_{\text{top}}=614\text{ km}$) | **Yes** — trapped at $B=0.30$ |
| `F_dvisc1000` | `84×56` | 1.702 | 307.9 | 251.7 | 0.166 | 0.148 (vs 0.003) | **Yes** — $7.2\times$ lower total / $6.0\times$ lower 1-Myr melt than `84×56` $d_{\text{visc}}=660$ ($1.19\text{e}6$ / $0.89\text{e}6$) |

---

## 7. Figures

- `figures/fig1_triggering.png` — Uniform-pond finite-amplitude nucleation threshold ($\delta h_{\text{crit}} \approx 60\text{–}90\text{ km}$) vs no-phase control and zero-seed Gaussian-bottom pond.
- `figures/fig2_plume_evolution.png` — 2D axisymmetric snapshots of `g1e9_seed000` at $t = 0, 2, 4, 6\text{ Myr}$.
- `figures/fig3_regime_diagram.png` — $(\Delta T_0, \eta_{\text{UM}})$ regime map and approximate organization of $V_{>660,\max}/V_0$ by $P_{660,\text{eff}}$ (showing $\sim \pm 0.15$ threshold dispersion between `ph_alpha1e5`, `tc_B030`, `ph_dr389_g25`, and `hp_200`).
- `figures/fig4_time_histories_and_sensitivity.png` — $Q_{660}(t)$, cumulative melt vs Deccan/Ghosh benchmarks, and $d_{\text{LAB}}$ sensitivity.
- `figures/fig5_verification_convergence.png` — Exact $O(\Delta x^2)$ Bessel-$J_0$ RT benchmark and `72×48`–`144×96` Case A convergence.

## 8. Limitations & Weakest Step

1. **No dynamic 2-phase melt extraction, volatile-assisted melting, or lithospheric rifting/erosion:** Melt is tracked passively via peak equilibrium anhydrous Katz (2003) (and extrapolated Pertermann & Hirschmann 2003 G2) decompression without melt segregation, dike/sill crustal storage, melt-induced viscosity weakening, or thermal erosion of the Indian cratonic root (which Ghosh et al. 2024 found adds $\sim 25\%$ melt via LAB erosion). Also, **latent heat of fusion is balanced locally inside each marker's equilibrium $F(P,T)$** rather than subtracted from the Eulerian temperature field.
2. **Axisymmetric geometry, finite box, & initial pond state:** Axisymmetry suppresses 3D azimuthal breakup (avoided for rim rings via the Gaussian-bottom pond), lateral mantle wind, plate-motion shear (Neuharth & Mittelstaedt 2023; Ghosh et al. 2024), and continuous recharge from lower-mantle feeder plumes. Relative to our default `2400×1320 km` box, a wider/deeper `3200×1600 km` box shifts $t_{250}$ by $-14.3\%$ ($2.609 \to 2.236\text{ Myr}$), $V_{>660,\max}$ by $+13.6\%$ ($241.2 \to 274.1\times 10^6\text{ km}^3$; $+17.4\%$ at $t=3.45\text{ Myr}$), and $V_{>250,\max}$ by $+26.9\%$ ($105.8 \to 134.3\times 10^6\text{ km}^3$; $+51.3\%$ at $t=3.45\text{ Myr}$ due to earlier $t_{250}$), while `Vmelt_1Myr` changes by only $+1.3\%$ ($0.600 \to 0.608\times 10^6\text{ km}^3$).
3. **Rheology, compressibility, & phase sharpness:** Extended Boussinesq approximation omits full depth compressibility and non-Newtonian dislocation creep (stress-weakening). Our `8 km` phase half-width sensitivity (`0.34 Δz` on `84×56`) suggests a truly sharp $4\text{–}10\text{ km}$ 660 km discontinuity could resist breakout slightly more strongly than our $15\text{ km}$ smoothed transition.
4. **Weakest step:** The predicted **Deccan-threshold melt volume $V_{\text{melt,1Myr}}$ near $d_{\text{LAB}}=120\text{–}160\text{ km}$** sits on the steep shoulder of the anhydrous peridotite solidus, making it sensitive to $\sim 10\text{–}30\text{ K}$ differences in plume-core cooling (still $+18\%$ between `120×80` and `144×96` at $t=3.45\text{ Myr}$, plus omission of volatile/eclogite melting uncertainty and lithospheric erosion). By contrast, the dynamical conclusions (uniform-pond stabilization, $P_{660,\text{eff,crit}} \approx 0.76\text{–}0.91$, $B_{\text{crit}} \in (0.25, 0.30)$, partial $\sim 30\%$ drainage, and $<0.5\%$ convergence of $t_{250}, V_{>660}, V_{>250}, h_{\text{dyn,pk}}$) are quantitatively tight.

## 9. Reproduction

```bash
bash submission/PC-010553/reproduce.sh
```
Compiles `code/axisym_pond.c` with 1 CPU core (`OMP/OPENBLAS=1`), runs all analytical benchmarks (RT, HR, 660/410 phase & latent heat), executes `code/analytical_theory.py`, and spot-checks null, canonical breakout (`72×48`), and trapped (`B=0.30`) runs (~2 min total). Full suite scripts are in `code/run_suite1.py`, `code/run_suite2.py`, `code/run_suite3b.py`, and `code/make_figures.py`.


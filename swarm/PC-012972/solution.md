# PC-012972: Buoyancy Decay Times of Mantle-Plume Swells

## 1. Executive Summary

Hoggard, Parnell-Turner & White (2020, *EPSL* 542, 116317) infer plume buoyancy flux $Q_B = (\rho_a - \rho_i) V / \tau$ across 53 swells using a single calibrated decay timescale $\tau = 45$ Myr (from Iceland: 45 Myr; Hawaii: 43 Myr). Combining exact residence-time theory, 38 variable-viscosity 2D thermochemical Stokes plume-patch decay simulations plus a new 16-run basal-boundary-condition test suite, 22 zero-exit 3D thin-layer viscous gravity-current simulations (11 under each of two vertical SSC closures, plus 4-level convergence tests for both solvers), and re-analysis of Hoggard et al. (2020) Table 2 paired with King & Adam (2014) Table 3 — using a **single consistent ambient-viscosity Rayleigh-number definition** $Ra_d = \rho_a g \alpha \Delta T d^3 / (\kappa \eta_a)$ across all solvers and models, and explicitly testing five structural assumptions for mapping small-scale convection (SSC) onto the 1D Robin model — we find:

1. **A single value $\tau \approx 45$ Myr is NOT appropriate across all mantle-plume swells.** Conditional on quasi-steady state, upper-mantle asthenospheric viscosity $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, and a basal convective mixing horizon $Bi_{\mathrm{bg}} \in [1, 5]$, predicted class medians span a **~4–5× range** under every SSC-mapping assumption tested: **51.0–206.8 Myr** under multiplicative basal-Biot enhancement ($Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$, `mult_Bi`), **34.6–177.3 Myr** under direct cooling-rate scaling ($\tau_T = \tau_{\mathrm{Robin}} / E_{\mathrm{ssc}}$, `div_tau`), **44.0–209.3 Myr** under parallel top-SSC plus basal-Robin loss ($1/\tau_T = 1/\tau_{\mathrm{Robin}}(Bi_{\mathrm{bg}}) + (E_{\mathrm{ssc}} - 1)/\tau_{\mathrm{Neu}}$, `parallel_top`), **54.4–215.3 Myr** under additive convective Biot ($Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} + (E_{\mathrm{ssc}} - 1)$, `add_Bi`), and **59.9–228.2 Myr** with no plume-driven SSC enhancement ($E_{\mathrm{ssc}} = 1$, `no_ssc`). Purely conductive cooling without a basal convective sink gives $>400$–$1200$ Myr beneath thick old oceanic or cratonic lids.
2. **Exact separation of three conflated timescales explains the literature spread, and direct 2D Stokes tests show that mapping $E_{\mathrm{ssc}}$ onto $Bi_{\mathrm{bg}}$ is an assumption rather than a Stokes calibration.**
   - *Transient insulating-base tail-slope time* $\tau_{\mathrm{tail}}$ (pre-asymptotic exponential fit to the final 30% of 100–160 Myr 2D Stokes runs with zero basal heat flux at $H = 400$ km; **not** the asymptotic mode-1 time $4H^2/(\pi^2\kappa) = 2055$ Myr): **552 Myr** over `[112, 160]` Myr purely conductive at $h_L = 95$ km, $d = 70$ km, dropping **3.82×** to **144.5 Myr** over `[70, 100]` Myr under vigorous SSC ($Ra_d(\eta_a) = 1.72\times 10^4$, $\eta_a = 3\times 10^{18}$ Pa$\cdot$s), fitted by $E_{\mathrm{ssc}}(Ra_d) = 1 + 1.29\,(Ra_d/1688 - 1)_+^{1/3}$ ($R^2 = 0.993$). Because basal heat flux is identically zero in these runs (`f_surf = 1, f_bot = 0`), this 3.82× speedup arises from SSC cold lithospheric drips thinning the lower thermal lid and boosting **top-surface** heat flux ~4×. Direct analytical ($Bi_{\mathrm{bg}} = 0$ and 2-layer lid/plume) and 16-run 2D Stokes basal-BC tests ($H = 165$ km at $Bi_{\mathrm{bg}} = 0, 2, \infty$ and $H = 400$ km Dirichlet; §4.1) confirm that multiplying $Bi_{\mathrm{bg}}$ by $E_{\mathrm{ssc}}$ **cannot be justified as a Stokes calibration** (it leaves $\tau = 405.5$ Myr unchanged at $Bi_{\mathrm{bg}} = 0$ and has the opposite sign to confined $H = 165$ km basal-sink runs where buoyant plume ponding reduces `f_bot`). Accordingly, all SSC mappings onto the 1D Robin model are treated explicitly as **structural assumptions** and bracketed side by side.
   - *Swell-layer residence time* $\tau_{\mathrm{sw}}$ (heat leaving either the top or an assumed basal mixing horizon $z_b = h_L + d$ with $Bi_{\mathrm{bg}} \in [1, 5]$): spans **34.6–59.9 Myr** (medians across mappings) for on-ridge thermal plumes, **96.2–109.4 Myr** for fast old-oceanic plumes, **115.3–162.5 Myr** for slow old-oceanic plumes, and **177.3–228.2 Myr** for cratonic/amagmatic African domes.
   - *Apparent calibration time* $\tau_{\mathrm{app}}$ (finite plume age $t_{\mathrm{age}}$, growing flux $\gamma$, filtered topography): a 2–3× flux growth over 70 Myr (as proposed for Hawaii) reduces apparent $\tau$ from **91–104 Myr** to **39.6 [35.9, 43.0] Myr** (`mult_Bi`) or **38.5 [34.1, 42.3] Myr** (`div_tau`) (and in 3D lubrication from **56.9 / 56.4 Myr** to **33.2 / 33.1 Myr**), reconciling steady-state old-plate physics with Hawaii's 43 Myr calibration. Under `div_tau`, steady-state low-viscosity SSC ($\eta_a \in [2, 6]\times 10^{18}$ Pa$\cdot$s) also lowers Hawaii to **33.6 [24.8, 46.8] Myr** (versus **61.7 [52.4, 71.7] Myr** under `mult_Bi`).
3. **Where $\tau \approx 45$ Myr holds vs fails across all five SSC mappings (consistent $Ra_d(\eta_a)$, $Bi_{\mathrm{bg}} \in [1, 5]$):**
   - **Holds across all mappings** (45 Myr inside 68% CI in `mult_Bi`, `div_tau`, `parallel_top`, `add_Bi`, and `no_ssc`): on-ridge thermal plumes (**51.0 [35.2, 69.6]** `mult_Bi` / **34.6 [23.2, 50.3]** `div_tau` / **44.0 [31.3, 60.4]** `parallel_top` Myr), near-ridge thermal plumes (**57.0 [40.6, 78.1]** / **46.1 [31.2, 67.9]** / **53.6 [38.5, 74.0] Myr**), and weak/fast Louisville-like swells (**48.3 [43.2, 53.0]** / **48.2 [43.1, 52.9] Myr**).
   - **Mapping-sensitive intermediate classes:**
     - On-ridge plumes with 20–45% compositional depletion: **fails** under `mult_Bi` (**74.3 [58.7, 91.4] Myr**, 95% CI `[46.9, 107.2]`), `add_Bi` (**76.3 Myr**), and `no_ssc` (**79.6 Myr**), shifting to **marginal** under `div_tau` (**64.9 [51.0, 81.6] Myr**, 95% CI `[40.1, 96.8]`) and `parallel_top` (**70.3 [56.0, 86.9] Myr**, 95% CI `[44.9, 102.2]`).
     - Young oceanic plates <20 Myr: **marginal** under `mult_Bi` (**67.2 [51.6, 85.8] Myr**, 95% CI `[39.8, 107.0]`), `parallel_top` (**63.9 Myr**), `add_Bi` (**69.4 Myr**), and `no_ssc` (**72.6 Myr**), shifting to **holds** under `div_tau` (**56.9 [42.1, 76.7] Myr**).
   - **Fails across all mappings** (45 Myr outside the 95% CI in every mapping): old oceanic plates >50 Myr fast (**104.2 [82.9, 131.4]** `mult_Bi` / **96.2 [73.0, 127.1]** `div_tau` Myr) and slow (**143.9 [117.4, 177.7]** / **115.3 [81.6, 158.0] Myr**), old-ocean thermal-only (**103.6** / **95.0 Myr**), compositionally dominated old-oceanic swells ($f_c = 0.50$: **128.0** / **123.8 Myr**; pure depletion: **148.3** / **147.9 Myr**), continental mobile-belt magmatic swells (**136.8 [108.2, 174.6]** / **117.5 [83.7, 161.2] Myr**), and thick-lid cratonic/amagmatic African domes (**206.8 [158.3, 272.1]** / **177.3 [118.8, 253.8] Myr**).
4. **Global implication (conditional on steady state, $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, and $Bi_{\mathrm{bg}} \in [1, 5]$):** Replacing fixed $\tau = 45$ Myr with class-dependent $\tau$ lowers the inferred cumulative buoyancy flux of the 43 detected magmatic swells in Hoggard Table 2 from **46.18 Mg/s (1.92 TW)** to **24.91 [21.14, 28.51] Mg/s (1.04 [0.88, 1.19] TW)** under `mult_Bi` (−46%), **29.11 [24.24, 34.46] Mg/s (1.21 [1.01, 1.44] TW)** under `div_tau` (−37%), **25.77 [22.02, 29.52] Mg/s (1.07 TW)** under `parallel_top` (−44%), **24.16 [20.86, 27.55] Mg/s** under `add_Bi` (−48%), and **23.24 [19.54, 26.98] Mg/s** under `no_ssc` (−50%). The 5 African amagmatic domes drop from **6.16 Mg/s** to **1.50–1.91 Mg/s** across all five mappings (−69% to −76%). This downward shift *reverses* if swells are much younger than $\tau$ (transient growth), if sub-cratonic $\eta_a \ll 10^{19}$ Pa$\cdot$s drives intense SSC, or if degree 0–3 filtering removes substantial swell volume.
5. **Catalog speed-scaling test & regression-dilution caveat:** Restricting to swells with $Q_{B,\mathrm{H20}}>0.1$ and $Q_{B,\mathrm{KA,geom}}>0.05$ Mg/s (excluding Easter, $0.06$ Mg/s), across 31 oceanic swells the ratio $\tau_{\mathrm{imp,KA}} \equiv 45\,(Q_{B,\mathrm{H20}}/Q_{B,\mathrm{KA,geom}}) = L_{\mathrm{eff}}/U$ drops sharply with implied HS3 plate speed $U$ (log-log slope **−0.796**, Spearman $\rho = -0.624$, $p = 1.8\times 10^{-4}$; median **34.0 Myr** for $U \ge 40$ mm/yr vs **133.4 Myr** for $U < 20$ mm/yr; equivalent $L_{\mathrm{eff}}(U)$ slope **$+0.204$**, $\rho=+0.182$, $p=0.326$). This rejects a noiseless constant-$\tau$, constant-Couette-$\beta$ hypothesis (slope 0.0), **however** measurement noise between $Q_{B,\mathrm{H20}}$ and $Q_{B,\mathrm{KA,geom}}$ (oceanic $\rho=+0.225$, $p=0.224$; $\rho(V_{\mathrm{H20}}, U)=-0.091$, $p=0.627$) induces regression dilution pulling the $\tau_{\mathrm{imp,KA}}$ slope toward $-1$ and $L_{\mathrm{eff}}$ toward $0$. On the cleaner subsets — continental ($n=6$: $\tau_{\mathrm{imp,KA}}$ slope $-0.179$, $L_{\mathrm{eff}}$ slope $+0.821$, $p=0.397$) and KA2014 Table 4 exact $U_{\mathrm{HS3}}$ ($n=9$: $\tau_{\mathrm{imp,KA}}$ slope $-0.343$, $p=0.381$; $L_{\mathrm{eff}} = \tau_{\mathrm{imp,KA}} U_{T4}$ slope $+0.657$, $\rho(Q_{B,\mathrm{H20}}, Q_{B,\mathrm{KA,geom}})=+0.736$, $p=0.024$) — the negative slope weakens and is statistically insignificant.

---

## 2. Literature Check & Source Access

Opened **full text**:
- Hoggard, M. J., Parnell-Turner, R., & White, N. (2020), *Hotspots and mantle plumes revisited: Towards reconciling the mantle heat transfer discrepancy*, *Earth Planet. Sci. Lett.* 542, 116317 (EarthArXiv preprint `https://eartharxiv.org/repository/object/202/download/402/`, incl. Table 2 and Supporting Information Figs. S1–S2).
- King, S. D., & Adam, C. (2014), *Hotspot swells revisited*, *Phys. Earth Planet. Inter.* 235, 66–83 (Virginia Tech repository PDF, incl. Tables 1–4).
- Liu, L., Morgan, J. P., Xu, Y.-G., Long, S.-M., De Montserrat Navarro, A., & Morgan, W. J. (2025), *Revisiting the scale of mantle plume–induced hot spot swells*, *Sci. Adv.* 11(46), eady1276 (PMC12617514). Notes young-plate (<20 Myr) BLL redistribution makes swells broader/lower and swell-supported material represents ~1/2–2/3 of upper-mantle plume volume in 2D models.
- Huppert, K. L., Perron, J. T., & Royden, L. H. (2020), *Hotspot swells and the lifespan of volcanic ocean islands*, *Sci. Adv.* 6, eaaw6906 (PMC6938699; does not derive $\tau$).
- Pang, F., & Liao, J. (2023), *Plume–ridge interactions: ridgeward versus plate-drag plume flow*, *Solid Earth* 14, 353–368 (full PDF; regime boundary for ridgeward vs plate-drag flow).

Read **abstract / metadata only** (publisher HTTP 403/no open PDF; not bypassed):
- Ma, Z., Ballmer, M., & Manjón-Cabeza Córdoba, A. (2026), *Scaling the Swell: Plume–Lithosphere Interaction and Its Signal in Dynamic Seafloor Topography*, *JGR: Solid Earth* 131, `10.1029/2026JB034683` (3D composite diffusion-dislocation creep; reports Hawaii surface buoyancy flux $5.1\text{–}5.6$ Mg/s, $>4.2$ Mg/s; omits compositional buoyancy and does not establish $\tau$; pairing Hoggard's $V = 1.79\times 10^6$ km$^3$ with 5.1–5.6 Mg/s gives $\tau \approx 22\text{–}25$ Myr).
- Zhang, R.-M., Li, Z.-H., Fu, H.-Y., Leng, W., Shi, Y.-N., & Morgan, J. P. (2025), *2D Versus 3D Numerical Simulations of Mantle Plume and Lithosphere Interaction*, *JGR: Solid Earth* 130, `10.1029/2025JB031510`.
- Crosby, A. G., & McKenzie, D. (2009), *An analysis of young ocean depth, gravity and global residual topography*, *GJI* 178, 1198–1219 (abstract/Crossref; volumetric formulation also quoted via Hoggard et al. 2020).
- Louisville swell study (2022), *G-Cubed* `10.1029/2022GC010568`; `10.1029/2022GL098003` (continental plume track heat flux lag 40–140 Myr); `10.1029/2025GL118279` (Bermuda 20 km underplating).

OpenAlex scan of all 81 citers of Hoggard et al. (2020) plus targeted queries (`"buoyancy decay" plume swell` → 1 hit, Hoggard 2020; `"swell volume" "buoyancy flux" plume` 2020–2026 → 4 hits) found **no prior published predictive model for $\tau$ across swell classes**.

---

## 3. Exact Analytical Theory (`code/analytical_theory.py`)

In quasi-steady state with buoyancy supply $Q_B(t)$ and parcel survival function $f(t) = B(t)/B(0)$,
$$B(t_0) = \int_0^{t_{\mathrm{age}}} Q_B(t_0 - s)\, f(s)\,ds, \qquad \tau \equiv \frac{(\rho_a - \rho_i) V}{Q_B} = \int_0^\infty f(s)\,ds \;\text{(steady state)}.$$

**Finite-reservoir theorem (semi-infinite divergence):** For a thermal anomaly $\theta_0$ uniform on $z \in [h_L, h_L+d]$ in a semi-infinite conductive mantle with $T(0)=0$, the method of images yields
$$f_{\mathrm{cond},\infty}(t) = \frac{1}{d}\int_{h_L}^{h_L+d} \operatorname{erf}\!\left(\frac{z'}{\sqrt{4\kappa t}}\right) dz' \sim \frac{h_L + d/2}{\sqrt{\pi\kappa t}} \implies \int_0^\infty f_{\mathrm{cond},\infty}(t)\,dt = \infty.$$
A finite steady-state $\tau$ therefore *requires* at least one cutoff: a basal convective/mixing sink at $z_m = h_L + d$, lateral filter/threshold truncation, volcanic melt heat loss, or finite plume age $t_{\mathrm{age}}$.

**Exact Robin-base layered cooling residence time** (verified symbolically in SymPy and against 400-term Fourier quadrature to $3\times 10^{-12}$–$3\times 10^{-4}$ relative error): integrating $\kappa \partial_{zz} u = -\theta_0(z)$ with $u(0)=0$ and basal Robin BC $u'(h_L+d) + (Bi/d) u(h_L+d) = 0$ (where $Bi = h_{\mathrm{bot}} d/k$ quantifies downward convective/mixing heat loss; $Bi \to \infty$ is an isothermal plate base and $Bi \to 0$ is insulating) gives
$$\tau_{\mathrm{full}}(h_L, d, Bi) = \frac{d\left[Bi(d^2 + 4 d h_L + 3 h_L^2) + 4 d^2 + 12 d h_L + 6 h_L^2\right]}{12\kappa\left[Bi(d + h_L) + d\right]},$$
with top-surface heat-loss fraction
$$f_{\mathrm{top}}(h_L, d, Bi) = \frac{d(Bi + 2)}{2\left[Bi(d + h_L) + d\right]}.$$
Notable limits (with $\kappa = 10^{-6}$ m$^2$/s):
- Isothermal base ($Bi \to \infty$): $\tau_{\mathrm{Dir}} = \frac{d(3h_L+d)}{12\kappa}$. For $h_L=0, d=120$ km, $\tau_{\mathrm{Dir}} = 38.0$ Myr (ratio $\pi^2/12 = 0.822$ to Hoggard Eq. 6's fundamental Fourier mode $\tau_1 = 46.2$ Myr). For $h_L=95, d=60$ km, $\tau_{\mathrm{Dir}} = 54.7$ Myr; for $h_L=95, d=70$ km, $\tau_{\mathrm{Dir}} = 65.6$ Myr; for cratonic $h_L=200, d=80$ km, $\tau_{\mathrm{Dir}} = 143.7$ Myr.
- Insulating base ($Bi \to 0$): $\tau_{\mathrm{Neu}} = (d^2/3 + d h_L + h_L^2/2)/\kappa$ (**405.5 Myr** for $h_L=95, d=70$ km; **1208.4 Myr** for cratonic $h_L=200, d=80$ km).
- For $Bi=2$, **68%** of heat from an old-oceanic swell ($h_L=95, d=60$) and **75%** from a cratonic swell ($h_L=200, d=80$) escapes *downward* into the ambient mantle rather than through the overlying lid ($f_{\mathrm{top}} = 0.324$ and $0.250$, respectively).

**Exact two-layer lid/plume ceiling at $Bi = 0$ (SymPy-verified):** If SSC enhances vertical diffusivity to $E\kappa$ inside the plume layer $[h_L, h_L+d]$ while the overlying lid $[0, h_L]$ stays rigid and purely conductive ($\kappa$), solving the matched two-layer ODE at $Bi = 0$ yields
$$\tau_{2\mathrm{L}}(Bi=0) = \frac{h_L^2/2 + h_L d}{\kappa} + \frac{d^2}{3 E \kappa}.$$
For $h_L = 95, d = 70$ km, even $E = 3.8$ reduces $\tau_{2\mathrm{L}}(0)$ only from **405.5 Myr** to **367.3 Myr** (1.10×), because conductive resistance sits predominantly in the overlying lid. Consequently, neither basal-Biot multiplication ($1.00\times$ at $Bi_{\mathrm{bg}}=0$) nor purely internal plume mixing ($1.10\times$) can account for the 3.82× insulating-base 2D Stokes speedup (§4.1); that speedup requires SSC thermal erosion of the lower lithosphere.

**Compositional buoyancy & transient flux bias:** Thermal and compositional (melt-depleted, $\kappa_C \approx 0$) reservoirs add linearly: $\tau_{\mathrm{eff}} = (1 - f_c)\tau_T + f_c \tau_C$, where $\tau_C = \min(t_{\mathrm{age}}, t_{\mathrm{sub}}, \tau_{\mathrm{mix}})$. Under exponential growth $Q_B(t) = Q_0 e^{\gamma(t - t_0)}$ over duration $t_{\mathrm{age}}$ with $f(t) \approx e^{-t/\tau_0}$,
$$\tau_{\mathrm{app}}(\gamma, t_{\mathrm{age}}) = \frac{1 - e^{-(\gamma + 1/\tau_0)t_{\mathrm{age}}}}{\gamma + 1/\tau_0} \xrightarrow{t_{\mathrm{age}}\to\infty} \frac{\tau_0}{1 + \gamma\tau_0}.$$
For Hawaii's proposed 2–3× growth over 70 Myr ($\gamma = \ln(2\text{--}3)/70$ Myr$^{-1}$), $\tau_{\mathrm{true}} = 80$ Myr yields $\tau_{\mathrm{app}} = 30.5\text{–}35.3$ Myr.

---

## 4. Direct 2D Variable-Viscosity Thermochemical Stokes Simulations (`code/stokes2d.py`, `code/stokes_patch2d.py`)

**Solver & Benchmarks:** Staggered MAC finite-volume 2D Boussinesq Stokes solver using direct sparse LU (`splu`), conservative 2nd-order van Leer TVD advection, and implicit backward-Euler diffusion (supporting insulating Neumann, basal Robin, and isothermal Dirichlet bottom BCs); temperature- and depth-dependent Frank-Kamenetskii rheology $\eta = \eta_a \exp[-b_T (T - T_m)/T_m + b_z z/(400\,\mathrm{km})]$ ($b_T=20$, $b_z=1.5$, clamped $[0.05, 10^4]\eta_a$), plus optional composite dislocation creep ($n=3.5$, $\dot\varepsilon_{\mathrm{ref}}=10^{-14}$ s$^{-1}$). Matched no-plume reference runs are subtracted from every plume run. Periodic-$x$ intraplate patch runs have $w_{\mathrm{bot}}=0$, eliminating pipe-pressure artifacts (`f_dyn_t0 = 0.98`, conservation error $2.8\times 10^{-16}$ to $5.7\times 10^{-11}$ across all 36 closed non-ridge runs).
- Uniform plug flow (`open_both`, $u_{\mathrm{top}}=1$): max error $1.24\times 10^{-12}$ ($16^2$), $9.66\times 10^{-12}$ ($32^2$), $1.97\times 10^{-10}$ ($64^2$).
- Blankenbach et al. (1989) Case 1a ($Ra=10^4$, ref $Nu=4.8844$, $v_{\mathrm{rms}}=42.865$): $24^2$: $Nu=4.8985$ (+0.29%), $v_{\mathrm{rms}}=42.771$ (−0.22%); $32^2$: $4.8907$ (+0.13%), $42.804$ (−0.14%); $48^2$: $4.8858$ (+0.03%), $42.831$ (−0.08%).
- Exact analytical Dirichlet layered cooling (`p_exact_dir_check`, $h_L=95, d=70$ km, $H=165$ km, static): $\tau_{\mathrm{int}} = 65.1$ Myr vs exact $65.62$ Myr (−0.8%), $f_{\mathrm{surf}} = 0.21$ vs exact $0.212$, `cons = 2.3e-14`.

**Single consistent Rayleigh-number definition:** Across `code/stokes_patch2d.py`, `code/lubrication3d.py`, and `code/synthesis_model.py`, the plume-layer Rayleigh number is defined uniformly using the ambient asthenospheric reference viscosity $\eta_a$:
$$Ra_d(\eta_a) \equiv \frac{\rho_a g \alpha \Delta T d^3}{\kappa \eta_a}.$$
Because viscosity varies continuously with $T$ and $z$ in the 2D Stokes runs, $\eta_a$ is the exact unambiguous control parameter. Refitting the SSC power law with $0.2\eta_a$ instead scales both $Ra_d$ and $Ra_c$ by exactly $5\times$ ($Ra_{c,p} = 8440.5 = 5\times 1688.1$, $a = 1.2898$, $R^2 = 0.9933$), leaving the ratio $Ra_d / Ra_c$ and every downstream prediction mathematically identical.

**Selected key results from the 38-run suite (`data/stokes_patch2d_suite.csv`, Fig. 1):**

| Run | $h_L$ (km) | $d_0$ (km) | $\eta_a$ (Pa$\cdot$s) | $Ra_d(\eta_a)$ | $f_{\mathrm{end}}$ | $\tau_{\mathrm{int}}$ (Myr) | $\tau_{\mathrm{tail}}$ (Myr) | $\tau_K$ ($\lambda$=1500 km) | $\tau_{\mathrm{hp}}$ | $w_{\mathrm{ssc}}$ (cm/yr) | `cons_err` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p_H165_dir_1e21` ($Bi=\infty$) | 95 | 70 | $10^{21}$ | 52 | 0.062 | 62.9 | 87.7 | 65.4 | 43.5 | 0.00 | 2.2e-13 |
| `p_H400_dir_1e21` ($H=400$ Dir) | 95 | 70 | $10^{21}$ | 52 | 0.698 | 190.5 | 510.0 | 184.2 | 133.7 | 0.00 | 6.7e-13 |
| `p_eta_1e21` (insul. base) | 95 | 70 | $10^{21}$ | 52 | 0.793 | 146.3 | 552.0 | 142.8 | 102.2 | 0.00 | 1.3e-12 |
| `p_eta_1e20` | 95 | 70 | $10^{20}$ | 517 | 0.783 | 145.6 | 514.9 | 143.9 | 109.6 | 0.02 | 9.2e-13 |
| `p_eta_3e19` | 95 | 70 | $3\times10^{19}$ | 1,723 | 0.750 | 144.0 | 405.9 | 157.0 | 119.4 | 0.12 | 8.9e-14 |
| `p_eta_1e19` | 95 | 70 | $10^{19}$ | 5,168 | 0.648 | 139.3 | 225.2 | 186.3 | 102.8 | 0.32 | 2.1e-12 |
| `p_eta_5e18` | 95 | 70 | $5\times10^{18}$ | 10,337 | 0.689 | 107.9 | 171.4 | 153.8 | 68.4 | 0.62 | 9.1e-13 |
| `p_eta_3e18` | 95 | 70 | $3\times10^{18}$ | 17,228 | 0.707 | 91.2 | 144.5 | 135.4 | 51.9 | 0.93 | 1.8e-13 |
| `p_hL_0_eta1e19` (on-ridge) | 0 | 70 | $10^{19}$ | 5,168 | 0.239 | 59.1 | 157.0 | 71.7 | 55.4 | 0.29 | 3.3e-12 |
| `p_hL_35_eta1e19` (young) | 35 | 70 | $10^{19}$ | 5,168 | 0.423 | 99.4 | 188.4 | 118.5 | 77.5 | 0.31 | 1.2e-12 |
| `p_hL_220_eta1e19` (craton) | 220 | 70 | $10^{19}$ | 5,168 | 0.947 | 158.5 | 1085.9 | 306.3 | 146.2 | 0.30 | 1.7e-13 |
| `p_hL_220_eta1e21` (craton cond) | 220 | 70 | $10^{21}$ | 52 | 0.987 | 159.6 | 4708.6 | 159.8 | 113.4 | 0.00 | 2.8e-16 |
| `p_U_0_eta1e19` ($U=0$) | 95 | 70 | $10^{19}$ | 5,168 | 0.639 | 131.5 | 185.0 | 185.5 | 102.2 | 0.36 | 3.4e-14 |
| `p_U_8.6_eta1e19` ($U=8.6$) | 95 | 70 | $10^{19}$ | 5,168 | 0.678 | 132.4 | 237.0 | 173.4 | 99.8 | 0.32 | 2.7e-12 |
| `p_fc025_eta1e19` ($f_c=0.25$) | 95 | 70 | $10^{19}$ | 5,168 | 0.740 | 136.2 | 301.7 | 176.1 | 97.5 | 0.31 | 1.4e-12 |
| `p_fc050_eta1e19` ($f_c=0.50$) | 95 | 70 | $10^{19}$ | 5,168 | 0.799 | 139.8 | 387.8 | 179.4 | 100.6 | 0.30 | 2.5e-13 |
| `p_fc100_eta1e19` ($f_c=1.00$)* | 95 | 70 | $10^{19}$ | 5,168 | 0.915 | 146.9 | 740.7 | 188.2 | 110.3 | 0.30 | 1.7e-12 |
| `p_rheo_comp_1e19` (disl. creep) | 95 | 70 | $10^{19}$ | 5,168 | 0.725 | 117.3 | 244.2 | 152.2 | 68.4 | 0.44 | 6.8e-13 |

**Insulating-base SSC speedup fit (Fig. 1c):** Fitting $E_{\mathrm{ssc}}(Ra_d) = \tau_{\mathrm{cond}}/\tau_{\mathrm{tail}} = 1 + a \max(Ra_d / Ra_c - 1, 0)^{1/3}$ across the 7-point viscosity sweep ($Ra_d = 52\text{–}17,228$, transient final-30% tail windows; `p_eta_5e18` uses $t_{\mathrm{end}}=120$ Myr and `p_eta_3e18` uses $100$ Myr while the other 5 use $160$ Myr) yields **$Ra_c = 1688.1$, $a = 1.290$, $R^2 = 0.993$, RMSE $= 0.089$**. Restricting to the 5 identical $t_{\mathrm{end}}=160$ Myr runs yields $Ra_c=1668.7$, $a=1.134$. Note that for insulating $H=400$ km, $\tau_{\mathrm{tail}}=552$ Myr is a *pre-asymptotic* `[112, 160]` Myr slope (the asymptotic fundamental mode is $4H^2/(\pi^2\kappa)=2055$ Myr; likewise `p_hL_220_eta1e21` at $H=500$ km gives transient `4709` Myr vs mode-1 `3211` Myr).

### 4.1 Direct Test of the SSC-to-Biot Mapping Against 2D Stokes Runs (`data/stokes_patch2d_robin_test.csv`, Fig. 4d)

Why does $\tau_{\mathrm{tail}}$ drop 3.82× (552 → 144.5 Myr) in the insulating-base $H = 400$ km calibration runs even though basal heat loss is identically zero (`f_surf = 1.0, f_bot = 0.0`)? Inspecting the archived temperature fields (`fields/p_eta_*.npz`, Fig. 1a) shows that SSC drips cold lower-lithospheric fluid to the deep box ($\langle\theta\rangle \approx -53$ K at $z = 361$ km for $\eta_a = 10^{19}$–$3\times 10^{18}$ Pa$\cdot$s) and advects hot plume rock upward into the lower lid, raising $\langle\theta\rangle$ at $z = 6$ km from **0.8 K** (`p_eta_1e21`) to **1.9 K** (`p_eta_1e19`) and **3.4 K** (`p_eta_3e18`), thereby boosting **top-surface** conductive heat flux by ~4×.

To test directly whether $E_{\mathrm{ssc}} = \tau_{\mathrm{cond}} / \tau_{\mathrm{tail}}$ can be mapped onto the basal Biot number via $Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} \cdot E_{\mathrm{ssc}}$, we ran a dedicated 16-run 2D variable-viscosity Stokes suite (`code/stokes_patch2d.py --mode robin_test`, $h_L = 95$ km, $d_0 = 70$ km, $\Delta T_0 = 160$ K, `cons_err` $\le 1.7\times 10^{-12}$) spanning $Bi_{\mathrm{bg}} \in \{0, 2, \infty\}$ at $H = h_L + d_0 = 165$ km (the exact domain of $\tau_{\mathrm{Robin}}(h_L, d, Bi)$) and isothermal $H = 400$ km across $\eta_a \in \{10^{21}, 3\times 10^{19}, 10^{19}, 3\times 10^{18}\}$ Pa$\cdot$s:

| Run group ($h_L=95, d_0=70$ km) | $\eta_a$ (Pa$\cdot$s) | $Ra_d(\eta_a)$ | $f_{\mathrm{end}}$ | $\tau_{\mathrm{int}}$ (Myr) | $\tau_{\mathrm{extrap}}$ (Myr) | $\tau_{\mathrm{tail}}$ (Myr) | $f_{\mathrm{surf}} / f_{\mathrm{bot}}$ | $w_{\mathrm{ssc}}$ (cm/yr) | `mult_Bi` $\tau$ (Myr) | `div_tau` $\tau$ (Myr) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `H165_Bi0` ($H=165, Bi=0$) | $10^{21}$ | 52 | 0.626 | 184.7 | **407.7** | 356.5 | 1.00 / 0.00 | 0.000 | 405.5 | 405.5 |
| `H165_Bi0` | $3\times10^{19}$ | 1,723 | 0.618 | 183.6 | **402.0** | 353.5 | 1.00 / 0.00 | 0.003 | 405.5 | 299.6 |
| `H165_Bi0` | $10^{19}$ | 5,168 | 0.587 | 179.1 | **378.9** | 340.5 | 1.00 / 0.00 | 0.015 | 405.5 | 153.5 |
| `H165_Bi0` | $3\times10^{18}$ | 17,228 | 0.514 | 168.4 | **325.9** | 306.3 | 1.00 / 0.00 | 0.041 | 405.5 | 109.5 |
| `H165_Bi2` ($H=165, Bi=2$) | $10^{21}$ | 52 | 0.177 | 104.9 | **127.1** | 125.1 | 0.32 / 0.68 | 0.000 | 125.1 | 125.1 |
| `H165_Bi2` | $3\times10^{19}$ | 1,723 | 0.182 | 107.0 | **129.7** | 125.0 | 0.33 / 0.67 | 0.002 | 111.7 | 92.4 |
| `H165_Bi2` | $10^{19}$ | 5,168 | 0.196 | 113.0 | **137.5** | 125.1 | 0.38 / 0.62 | 0.009 | 90.9 | 47.4 |
| `H165_Bi2` | $3\times10^{18}$ | 17,228 | 0.257 | 134.8 | **167.3** | 126.6 | 0.60 / 0.40 | 0.041 | 84.0 | 33.8 |
| `H165_BiInf` ($H=165, Bi=\infty$) | $10^{21}$ | 52 | 0.062 | 62.9 | **68.3** | 87.7 | 0.20 / 0.80 | 0.000 | 65.6 | 65.6 |
| `H165_BiInf` | $3\times10^{19}$ | 1,723 | 0.064 | 64.6 | **70.2** | 87.7 | 0.21 / 0.79 | 0.001 | 65.6 | 48.5 |
| `H165_BiInf` | $10^{19}$ | 5,168 | 0.070 | 69.0 | **75.2** | 87.8 | 0.23 / 0.77 | 0.005 | 65.6 | 24.8 |
| `H165_BiInf` | $3\times10^{18}$ | 17,228 | 0.181 | 118.1 | **135.1** | 94.2 | 0.51 / 0.49 | 0.039 | 65.6 | 17.7 |
| `H400_Dir` ($H=400$, Dir.) | $10^{21}$ | 52 | 0.785 | 146.0 | 542.3 | 504.6 | 0.96 / 0.04 (+0.207/+0.008)$^*$ | 0.001 | — | — |
| `H400_Dir` | $3\times10^{19}$ | 1,723 | **1.131** | 158.1 | — | — | net gain (+0.250/−0.380)$^*$ | 0.127 | — | — |
| `H400_Dir` | $10^{19}$ | 5,168 | **1.910** | 196.6 | — | — | net gain (+0.353/−1.263)$^*$ | 0.374 | — | — |
| `H400_Dir` | $3\times10^{18}$ | 17,228 | **2.334** | 176.0 | — | — | net gain (+0.422/−1.756)$^*$ | 1.073 | — | — |

*\*Values in parentheses for `H400_Dir` give cumulative boundary buoyancy losses normalized by $B_0$ (`loss_surf_B0 / loss_bot_B0`). Surface cooling accelerates with SSC (`+0.207` → `+0.422` despite shorter 120 Myr duration at $3\times10^{18}$), while basal heat loss turns strongly negative (`+0.008` → `−1.756`) as the isothermal $z = 400$ km floor reheats sunken cold drips, causing box-integrated buoyancy $f_{\mathrm{end}} = 1 - \text{loss}_{\mathrm{surf}}/B_0 - \text{loss}_{\mathrm{bot}}/B_0$ to grow above 1.*

**Three conclusions from this direct test:**
1. At $Bi_{\mathrm{bg}} = 0$, `mult_Bi` ($Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$) yields **405.5 Myr** at every viscosity ($1.00\times$), contradicting both the open-asthenosphere $H = 400$ km insulating suite ($552 \to 144.5$ Myr, $3.82\times$) and even the confined $H = 165$ km insulating runs ($407.7 \to 325.9$ Myr, $1.25\times$).
2. In the confined $H = 165$ km runs with a basal sink ($Bi = 2$ and $Bi = \infty$), lowering viscosity produces the **opposite sign** to `mult_Bi`: because the plume base is stably stratified (hot plume over cooler base), buoyant plume fluid rises away from the basal sink and ponds beneath the lid, reducing `f_bot` from **0.68 → 0.40** (`Bi=2`) and **0.80 → 0.49** (`Bi=inf`) and lengthening $\tau_{\mathrm{extrap}}$ ($127.1 \to 167.3$ and $68.3 \to 135.1$ Myr), while the impermeable floor at $z = 165$ km suppresses deep SSC drips ($w_{\mathrm{ssc}} \le 0.041$ vs $0.933$ cm/yr at $H = 400$ km).
3. In the open-asthenosphere $H = 400$ km box with an isothermal (`H400_Dir`) or finite-Robin (`H400_Bi2_1e19`, $Bi = 2$: $f_{\mathrm{end}} = 1.194$, `loss_surf/B0 = +0.352`, `loss_bot/B0 = -0.547`) floor, sunken cold drips are reheated at the bottom boundary ($f_{\mathrm{end}} = 1.13\text{–}2.33$), showing that a closed 2D Stokes box cannot simultaneously host free deep drips and a passive one-way basal heat sink. Finer-grid `112×48` checks (`data/stokes_patch2d_robin_conv.csv`, `cons_err` $\le 3.8\times 10^{-14}$) confirm that both confined effects strengthen with resolution: `H165_Bi0_3e18_112x48` drops further to $\tau_{\mathrm{extrap}} = 307.2$ Myr (1.33× below conductive 407.7 Myr), while `H165_Bi2_3e18_112x48` shifts `f_surf/f_bot` further to `0.70/0.30` and raises $\tau_{\mathrm{extrap}}$ to `182.0` Myr.
4. **Open-asthenosphere Robin-equivalent deep-mantle sponge & matched-SSC reference check (`code/stokes_sponge_test.py`, `data/stokes_patch2d_sponge_test.csv`, `cons_err` $\le 8.9\times 10^{-13}$):** Adding an exact Robin-equivalent damping sponge $\gamma_{\mathrm{mix}} = \kappa Bi_{\mathrm{bg}}^2 / d_0^2$ for $z \ge 165$ km ($Bi_{\mathrm{bg}}=2$) inside $H=400$ km while seeding identical background SSC in both $T_p$ and $T_{\mathrm{ref}}$ reproduces $\tau_{\mathrm{above}} = 130.3$ Myr (exact 125.1) and $\tau_{\mathrm{tot}} = 154.6$ Myr (exact 150.3) at $\eta_a = 10^{21}$, rises transiently at onset ($3\times 10^{19}$: 199.7 Myr from differential dripping), and then drops under full matched SSC to **$\tau_{\mathrm{above}} = 70.6$ Myr** ($\tau_{\mathrm{tot}} = 99.9$ Myr, $1.55\text{–}1.85\times$ speedup with downward sponge loss rising $+0.47 \to +0.72$) at $\eta_a = 10^{19}$ — cleanly bracketed between `mult_Bi` (90.9 Myr) and `div_tau` (47.4 Myr) — and to **$\tau_{\mathrm{tot}} = 43.7$ Myr** ($3.54\times$, close to `div_tau`'s 33.8 Myr) at $\eta_a = 3\times 10^{18}$. Likewise, matching background SSC in insulating $H=400$ km (`RefSSC_Bi0`) suppresses total-box tail acceleration ($552 \to 729$ Myr) while accelerating swell-layer ($z \le 165$ km) convective entrainment $2.57\times$ ($209.3 \to 81.3$ Myr). This further confirms that no single 1D analytical mapping is a universal Stokes calibration and supports bracketing across the five structural mappings in §6.

**Therefore, using $E_{\mathrm{ssc}} = \tau_{\mathrm{cond}} / \tau_{\mathrm{tail}}$ to multiply $Bi_{\mathrm{bg}}$ cannot be justified as a Stokes calibration.** In §6, we treat all mappings of $E_{\mathrm{ssc}}(Ra_d)$ onto the 1D Robin residence time (`mult_Bi`, `div_tau`, `parallel_top`, `add_Bi`, and `no_ssc`) explicitly as **structural modeling assumptions** and report full class values, 45 Myr verdicts, benchmarks, and global fluxes under all five.

**Physical findings & transparently flagged edge cases from the 38-run suite:**
- **Lid-stiffness requirement:** Isoviscous (`p_rheo_iso_1e19`, `f_end = -66.3`) and soft-lid (`p_rheo_bT12_1e19`, `f_end = -0.47`) runs founder the cold oceanic lid into the box, confirming a high-viscosity mechanical lid ($b_T \ge 20$, $\eta_{\max}/\eta_a \ge 10^4$) is needed to preserve a swell.
- **Plate-speed invariance in 2D vertical cooling:** At fixed $d_0=70$ km, $\eta_a=10^{19}$, changing $U$ from $1.5$ to $12.0$ cm/yr shifts $\tau_{\mathrm{int}}$ by $<0.1\%$ ($132.3\text{–}132.4$ Myr) and $\tau_{\mathrm{tail}}$ by $<7\%$ ($222.5\text{–}237.0$ Myr). Plate speed controls $\tau$ predominantly in 3D via horizontal spreading thickness $d$ and Poiseuille/Couette transport $\beta$.
- **Compositional buoyancy:** `f_end` grows linearly with $f_c$ from `0.648` ($f_c=0$) to `0.915` ($f_c=1.0$), and $\tau_{\mathrm{tail}}(f_c=0.25) = 301.7$ Myr matches $\tau_{\mathrm{tail}}(0)/(1-0.25) = 300.2$ Myr to 0.5%. *Flag:* `p_fc100_eta1e19` loses 8.5% over 150 Myr solely from numerical TVD diffusion of $C$ against the $C_{\mathrm{top}}=0$ boundary, so $\tau_C \ge 741$ Myr is a numerical lower bound.
- **Flagged excluded runs:** `p_ridge_vs1p6_eta1e19` (`cons = 4.4`) and `p_ridge_vs10_eta1e19` (`cons = 1.6`) are open-boundary (`open_both`) runs whose lateral outflow was not added to `cum_surf + cum_bot`; they are excluded from all fits.
- **Dynamic rejuvenation in $\tau_K$:** For `p_hL_220_eta1e19`, $\tau_K = 306.3$ Myr exceeds $t_{\mathrm{end}} = 160$ Myr because SSC lifts hot plume rock to shallower depths where the Parsons–Daly kernel $K(z)=(1+kz)e^{-kz}$ ($\lambda=1500$ km) gives greater topographic support ($f_K > 1$ temporarily).

**2D Stokes resolution, timestep, subcycling & box-size convergence (`data/stokes_patch2d_conv.csv`, $\eta_a=10^{19}$, $t_{\mathrm{end}}=140$ Myr):**

| Run | Grid / Setting | $\tau_{\mathrm{int}}$ (Myr) | $\tau_{\mathrm{tail}}$ (Myr) | $\tau_{\mathrm{sw}}$ (Myr) | $w_{\mathrm{ssc}}$ (cm/yr) | `cons_err` |
|---|---|---:|---:|---:|---:|---:|
| `pconv_56x24` | 56×24 | 126.32 | 286.1 | 207.1 | 0.269 | 6.6e-14 |
| `pconv_84x36_prod` | 84×36 (`n_sub=4`) | 125.63 | 255.4 | 233.5 | 0.328 | 1.8e-12 |
| `pconv_84x36_nsub1` | 84×36 (`n_sub=1`) | 125.63 | 255.4 | 233.5 | 0.328 | 1.8e-12 |
| `pconv_112x48_fine` | 112×48 | 125.23 | 231.8 | 248.7 | 0.358 | 4.7e-15 |
| `pconv_dt_half` | 84×36 (`dt_max=0.4`, CFL 0.2) | 125.78 | 259.9 | 227.7 | 0.316 | 6.7e-13 |
| `pconv_Lx4000` | 120×36 ($L_x=4000$ km) | 125.58 | 246.7 | 270.0 | 0.325 | 7.6e-13 |
| `pconv_H600` | 84×54 ($H=600$ km) | 125.92 | 274.9 | 247.3 | 0.569 | 2.6e-12 |

$\tau_{\mathrm{int}}$ converges to **0.3%** between production (`84×36`) and finer (`112×48`), agrees identically with `n_sub=1` to 4+ digits, and shifts by $\le 0.2\%$ under halved timestep/CFL (`pconv_dt_half`), wider box $L_x = 4000$ km (`pconv_Lx4000`), and deeper box $H = 600$ km (`pconv_H600`). Note $\tau_{\mathrm{tail}}$ drifts +1.8% under halved `dt`, −3.4% at $L_x = 4000$ km, +7.6% at $H = 600$ km, and −9.2% from `84×36` to `112×48` as finer grids resolve thinner SSC boundary-layer drips; therefore $\tau_{\mathrm{tail}}$ carries an estimated ~10–15% discretization/box uncertainty (incorporated via wide $c_{\mathrm{ssc}} \in [0.22, 1.42]$ and $Ra_c \in [1182, 2363]$ priors in Monte Carlo propagation).

---

## 5. 3D Thin-Layer Viscous Gravity-Current Simulations (`code/lubrication3d.py`)

To test the **3D-to-1D geometric and advective reduction** (radial/ribbon horizontal spreading, sloping LAB upslope flow, Couette–Poiseuille velocity ratios $\beta = \bar{u}_p / U$, and transient flux growth), we solve the exact 2-layer lubrication equation ($c_U = (b + \tfrac{1}{2}mh)/(b+mh)$, $c_P = (mh + 4b)/[12(mh+b)]$, $m = \eta_a/\eta_p = 5$ using hot plume channel viscosity $\eta_p = 0.2\eta_a$, $b = H_c - h$) coupled to a resolved 1D vertical column thermal solver. For full consistency with §4 and §6, the column SSC parameterization uses the **same ambient-viscosity Rayleigh number** $Ra_h(\eta_a) = \rho_a g \alpha \Delta T_{\mathrm{loc}} h^3 / (\kappa \eta_a)$ with $Bi_{\mathrm{bg}} = 1.5$, $Ra_c = 1688.1$, and $c_{\mathrm{ssc}} = 1.290$, and is run under **both** assumed vertical closures: `mult_Bi` ($Bi_{\mathrm{loc}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$, `data/lubrication3d_long.csv`) and `div_tau` ($\kappa_{\mathrm{eff}} = \kappa E_{\mathrm{ssc}}$ at fixed $Bi_{\mathrm{bg}}$, `data/lubrication3d_long_divtau.csv`). Note that these 3D runs test how well the 1D analytical reduction captures 3D horizontal spreading and advection under a prescribed vertical SSC closure; they do not independently validate the vertical SSC closure itself.

**Benchmarks:**
- Huppert (1982) axisymmetric constant-flux viscous gravity current: similarity ODE gives $\xi_0 = 0.71502$ ($I = \mathrm{flux}(0) = 0.38932$), 2D FV quarter-domain ($80^2$) gives $R(20\,\mathrm{Myr}) = 902.0$ km vs exact $898.7$ km (**+0.4%**).
- Exact 1D Robin decay time: $h_L=10, d=80$: −0.17%; $h_L=95, d=60$: +0.68%; $h_L=200, d=80$: +0.55%.

**Zero-exit 3D suites (`data/lubrication3d_long.csv` [`mult_Bi`] and `data/lubrication3d_long_divtau.csv` [`div_tau`], $f_{\mathrm{exit}} \le 0.105$, Fig. 2a,c):**

| Case | $\tau_{3D}$ (`mult_Bi`) | $\tau_{\mathrm{ana}}(d_{\mathrm{obs}})$ | Err (`mult_Bi`) | $\tau_{3D}$ (`div_tau`) | $\tau_{\mathrm{ana}}$ (`div_tau`) | $V$ ($10^6$ km$^3$) | $W$ (km) | $\tau_{\mathrm{track}}$ (Myr) | $\beta = \bar{u}_p/U$ | $d_{\mathrm{eff}}$ (km) | $f_{\mathrm{exit}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `hawaii_3d_noSSC_1e20` | 61.7 | 83.8 | +35.8% | 61.7 | 83.8 | 2.57 | 900 | 46.0 | 0.66 | 66.7 | 0.095 |
| `hawaii_3d_SSC_3e19` | 56.9 | 76.8 | +35.0% | 56.4 | 77.1 | 2.45 | 1100 | 50.9 | 0.69 | 54.2 | 0.105 |
| `hawaii_3d_SSC_1e19` | 52.9 | 64.4 | +21.8% | 51.2 | 54.0 | 3.03 | 1700 | 55.7 | 0.70 | 49.6 | 0.090 |
| `hawaii_3d_fc25` | 59.0 | 84.8 | +43.7% | 58.8 | 84.8 | 2.54 | 1300 | 44.8 | 0.71 | 48.6 | 0.101 |
| `hawaii_3d_grow2p5x` | 33.2 | 35.0 | +5.5% | 33.1 | 35.0 | 1.43 | 1100 | 30.3 | 0.74 | 45.9 | 0.008 |
| `iceland_3d_dT120_3e19` | 82.3 | 72.0 | −12.5% | 67.2 | 52.2 | 4.72 | 4625 | 172.4 | 1.02 | 95.1 | 0.000 |
| `louisville_3d_3e19` | 57.5 | 59.1 | +2.7% | 57.5 | 59.1 | 0.66 | 700 | 47.6 | 0.75 | 34.8 | 0.070 |
| `capeverde_3d_3e19` | 85.2 | 93.9 | +10.2% | 79.7 | 77.7 | 2.44 | 1900 | 127.3 | 0.90 | 75.3 | 0.000 |
| `young_ocean_3d` | 51.0 | 53.7 | +5.2% | 50.0 | 54.0 | 1.46 | 1100 | 33.3 | 0.70 | 48.2 | 0.049 |
| `cont_150km_3d` | 89.2 | 108.7 | +21.9% | 86.7 | 109.2 | 1.32 | 1500 | 114.6 | 0.78 | 65.0 | 0.001 |
| `craton_220km_3d` | 94.0 | 121.2 | +29.0% | 92.3 | 121.6 | 1.39 | 1500 | 114.6 | 0.78 | 64.8 | 0.001 |

With **zero free parameters** adjusted to the 3D runs, the 1D analytical reduction matches all 11 3D cases to **MAPE$(d_{\mathrm{obs}}) = 20.3\%$** (bias **+18.0%**, MAPE$(d_{\mathrm{pred}}) = 30.7\%$) under `mult_Bi`, and **MAPE$(d_{\mathrm{obs}}) = 20.1\%$** (bias **+15.6%**, MAPE$(d_{\mathrm{pred}}) = 26.9\%$) under `div_tau` (the positive bias reflects faster cooling in the thinner spreading tail relative to thickness-weighted core $d_{\mathrm{eff}}$). Note that `hawaii_3d_noSSC_1e20` reproduces Ribe & Christensen (1999)'s Couette ratio ($\beta = 0.66$ vs 0.65) and Hoggard et al. (2020)'s quoted thermal Hawaiian timescales (46.0 / 61.7 Myr), while `hawaii_3d_grow2p5x` reduces $\tau_{3D}$ from **56.9 / 56.4 Myr** to **33.2 / 33.1 Myr**.

**3D convergence (`data/lubrication3d_conv.csv`, Hawaii `3e19`, `mult_Bi`, consistent $Ra_h(\eta_a)$, $L_x=7500$ km):**
- `54×16×16`: $\tau_{3D}=57.11$ Myr, $d=53.6$ km, $\beta=0.689$, $E_{\mathrm{ssc}}=2.39$, $f_{\mathrm{exit}}=0.101$
- `72×22×20` (prod): $\tau_{3D}=56.94$ Myr, $d=54.2$ km, $\beta=0.687$, $E_{\mathrm{ssc}}=2.35$, $f_{\mathrm{exit}}=0.105$
- `96×28×26` (fine): $\tau_{3D}=53.85$ Myr, $d=54.1$ km, $\beta=0.686$, $E_{\mathrm{ssc}}=2.41$, $f_{\mathrm{exit}}=0.092$
- `120×36×32` (xfine): $\tau_{3D}=53.03$ Myr (−1.5% from fine), $d=54.6$ km, $\beta=0.684$, $E_{\mathrm{ssc}}=2.41$, $f_{\mathrm{exit}}=0.093$.

---

## 6. Predictive Synthesis, SSC-Mapping Sensitivity, Benchmarks & Global 53-Swell Re-evaluation (`code/synthesis_model.py`)

Monte Carlo propagation ($N=20{,}000$; checked at $N=5{,}000/20{,}000/40{,}000$ → global magmatic median **24.83 / 24.91 / 24.90 Mg/s** for `mult_Bi` and **29.09 / 29.11 / 29.16 Mg/s** for `div_tau`, $\le 0.2\%$ convergence) combines $Bi_{\mathrm{bg}} \in [1, 5]$ (log-uniform), $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s (log-uniform; narrower for Iceland/low-$\eta$ Hawaii), $Ra_c \in [1182, 2363]$, and $c_{\mathrm{ssc}} \in [0.22, 1.42]$, all evaluated with the **single ambient-viscosity Rayleigh number** $Ra_d(\eta_a)$.

### 6.1 Swell-Class Predictions & 45 Myr Verdicts Across All Five SSC-Mapping Assumptions (Fig. 3a)

Because §4.1 showed that mapping $E_{\mathrm{ssc}}(Ra_d)$ onto $Bi_{\mathrm{bg}}$ is an uncalibrated structural assumption, we compare all five reasonable mappings side by side:
- **`mult_Bi`** (assumed basal-Biot multiplier): $Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$, $\tau_T = \tau_{\mathrm{Robin}}(h_L, d, Bi_{\mathrm{eff}})$
- **`div_tau`** (direct cooling-rate / effective-diffusivity scaling, matching $E_{\mathrm{ssc}}$ at $Bi_{\mathrm{bg}}=0$): $\tau_T = \tau_{\mathrm{Robin}}(h_L, d, Bi_{\mathrm{bg}}) / E_{\mathrm{ssc}}$
- **`parallel_top`** (parallel top-lid SSC + basal Robin loss, matching $E_{\mathrm{ssc}}$ at $Bi_{\mathrm{bg}}=0$ without double-counting at $Bi_{\mathrm{bg}}\to\infty$): $1/\tau_T = 1/\tau_{\mathrm{Robin}}(h_L, d, Bi_{\mathrm{bg}}) + (E_{\mathrm{ssc}} - 1)/\tau_{\mathrm{Neu}}(h_L, d)$
- **`add_Bi`** (additive convective Biot number, active at $Bi_{\mathrm{bg}}=0$): $Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} + (E_{\mathrm{ssc}} - 1)$
- **`no_ssc`** (purely conductive Robin base, upper-bound baseline): $E_{\mathrm{ssc}} = 1$

Verdict criterion: **H (holds)** = 45 Myr inside 68% CI (`[p16, p84]`); **M (marginal)** = 45 Myr inside 95% CI (`[p2.5, p97.5]`) but outside 68% CI; **F (fails)** = 45 Myr outside 95% CI.

| Swell class | `mult_Bi` p50 [68% CI] | `div_tau` p50 [68% CI] | `parallel_top` p50 [68% CI] | `add_Bi` p50 [68% CI] | `no_ssc` p50 [68% CI] |
|---|---:|---:|---:|---:|---:|
| On-ridge (thermal) | **51.0** [35.2, 69.6] (**H**) | **34.6** [23.2, 50.3] (**H**) | **44.0** [31.3, 60.4] (**H**) | **54.4** [37.1, 74.4] (**H**) | **59.9** [39.1, 85.9] (**H**) |
| On-ridge (+20–45% comp.) | **74.3** [58.7, 91.4] (**F**) | **64.9** [51.0, 81.6] (**M**) | **70.3** [56.0, 86.9] (**M**) | **76.3** [60.2, 93.5] (**F**) | **79.6** [61.7, 99.3] (**F**) |
| Near-ridge (thermal) | **57.0** [40.6, 78.1] (**H**) | **46.1** [31.2, 67.9] (**H**) | **53.6** [38.5, 74.0] (**H**) | **59.5** [41.9, 81.2] (**H**) | **62.9** [42.8, 88.6] (**H**) |
| Young ocean (<20 Myr) | **67.2** [51.6, 85.8] (**M**) | **56.9** [42.1, 76.7] (**H**) | **63.9** [49.6, 82.2] (**M**) | **69.4** [52.9, 88.5] (**M**) | **72.6** [53.7, 95.7] (**M**) |
| Old ocean (>50 Myr, fast) | **104.2** [82.9, 131.4] (**F**) | **96.2** [73.0, 127.1] (**F**) | **103.6** [82.6, 131.1] (**F**) | **106.6** [84.4, 133.0] (**F**) | **109.4** [84.8, 140.7] (**F**) |
| Old ocean (>50 Myr, slow) | **143.9** [117.4, 177.7] (**F**) | **115.3** [81.6, 158.0] (**F**) | **139.4** [113.3, 174.3] (**F**) | **151.0** [123.5, 183.0] (**F**) | **162.5** [128.9, 205.3] (**F**) |
| Old ocean (thermal only) | **103.6** [80.2, 134.5] (**F**) | **95.0** [68.8, 129.6] (**F**) | **103.2** [79.7, 134.3] (**F**) | **106.5** [81.6, 136.3] (**F**) | **109.4** [82.2, 144.2] (**F**) |
| Old ocean ($f_c = 0.50$) | **128.0** [107.3, 148.9] (**F**) | **123.8** [102.2, 145.7] (**F**) | **127.8** [107.1, 148.7] (**F**) | **129.1** [108.4, 149.8] (**F**) | **131.0** [109.4, 153.1] (**F**) |
| Old ocean (pure comp.) | **148.3** [116.0, 179.7] (**F**) | **147.9** [115.5, 179.2] (**F**) | **148.3** [116.0, 179.6] (**F**) | **148.5** [116.1, 179.8] (**F**) | **148.6** [116.3, 180.0] (**F**) |
| Cont. mobile (magmatic) | **136.8** [108.2, 174.6] (**F**) | **117.5** [83.7, 161.2] (**F**) | **134.9** [106.1, 173.3] (**F**) | **141.8** [112.0, 178.6] (**F**) | **149.2** [115.1, 193.9] (**F**) |
| Craton / amagmatic dome | **206.8** [158.3, 272.1] (**F**) | **177.3** [118.8, 253.8] (**F**) | **209.3** [159.0, 276.6] (**F**) | **215.3** [164.8, 278.6] (**F**) | **228.2** [169.4, 306.4] (**F**) |

Nine of eleven classes keep the **exact same 45 Myr verdict across all five mappings** (`on_ridge_thermal` and `near_ridge_thermal` always hold; all seven old-oceanic and continental/cratonic classes always fail, with even their 2.5th percentiles $\ge 49$–$131$ Myr). Only the two intermediate classes shift: `on_ridge_comp` moves from **fails** (`mult_Bi` 74.3, 95% `[46.9, 107.2]`; `add_Bi` 76.3; `no_ssc` 79.6 Myr) to **marginal** under `div_tau` (64.9, 95% `[40.1, 96.8]` Myr) and `parallel_top` (70.3, 95% `[44.9, 102.2]` Myr), and `young_ocean_lt20Myr` moves from **marginal** (`mult_Bi` 67.2, `parallel_top` 63.9, `add_Bi` 69.4, `no_ssc` 72.6 Myr) to **holds** under `div_tau` (56.9 `[42.1, 76.7]` Myr).

### 6.2 Structural Sensitivity to $Bi_{\mathrm{bg}}$ (Consistent $Ra_d(\eta_a)$, Stokes $Ra_c=1688.1, a=1.290$)

At supercritical $\eta_a = 10^{19}$ Pa$\cdot$s ($\Delta T = 160$ K; $E_{\mathrm{ssc}} = 3.12, 2.26, 2.64$ for on-ridge $h_L=15, d=85$; old ocean $h_L=95, d=60$; craton $h_L=180, d=70$ km):

| `Bi_bg` | On-ridge (`no_ssc`/`mult_Bi`/`div_tau`/`par_top`/`add_Bi`) | Old ocean (`no_ssc`/`mult_Bi`/`div_tau`/`par_top`/`add_Bi`) | Craton (`no_ssc`/`mult_Bi`/`div_tau`/`par_top`/`add_Bi`) |
|---:|---:|---:|---:|
| `0` | 120.3 / 120.3 / 38.5 / 38.5 / 55.2 | 361.6 / 361.6 / 160.2 / 160.2 / 126.9 | 964.4 / 964.4 / 365.1 / 365.1 / 236.8 |
| `0.5` | 86.5 / 61.3 / 27.7 / 34.2 / 51.5 | 188.6 / 133.0 / 83.5 / 113.9 / 110.1 | 418.5 / 261.7 / 158.4 / 244.4 / 211.2 |
| `1.0` | 71.0 / 48.7 / 22.7 / 31.5 / 48.7 | 140.3 / 99.6 / 62.1 / 94.3 / 99.6 | 299.0 / 194.4 / 113.2 / 198.2 / 194.4 |
| `2.0` | 56.4 / 40.1 / 18.0 / 28.2 / 44.7 | 104.4 / 78.9 / 46.3 / 76.6 / 87.3 | 217.3 / 155.6 / 82.3 / 158.6 / 173.6 |
| `5.0` | 42.4 / 33.9 / 13.6 / 24.2 / 38.9 | 76.7 / 64.8 / 34.0 / 60.6 / 72.5 | 157.9 / 130.4 / 59.8 / 124.5 / 147.2 |
| `inf` | 29.2 / 29.2 / 9.3 / 19.2 / 29.2 | 54.7 / 54.7 / 24.2 / 45.9 / 54.7 | 112.8 / 112.8 / 42.7 / 94.6 / 112.8 |

At $\eta_a = 3\times 10^{19}$ Pa$\cdot$s, the old-ocean reference ($d = 60$ km) has $Ra_d(\eta_a) = 1085 < Ra_c = 1688.1$ ($E_{\mathrm{ssc}} = 1.00$), so all four mappings coincide with the conductive Robin curve (361.6 → 188.6 → 140.3 → 104.4 → 76.7 → 54.7 Myr for $Bi_{\mathrm{bg}} = 0 \to \infty$), while on-ridge ($d=85$ km, $E_{\mathrm{ssc}} = 2.21$) and craton ($d=70$ km, $E_{\mathrm{ssc}} = 1.35$) still separate.

### 6.3 Benchmark Swells (Fig. 3b)

| Benchmark swell | `mult_Bi` (Myr) | `div_tau` (Myr) | `add_Bi` (Myr) | `no_ssc` (Myr) |
|---|---:|---:|---:|---:|
| Iceland (thermal, $t_{\mathrm{age}}=60$ Myr) | **36.6** [30.8, 41.2] | **28.0** [21.2, 34.8] | 37.9 | 39.8 |
| Iceland (+15–35% comp., $t_{\mathrm{age}}=60$ Myr) | **42.5** [38.0, 46.2] | **36.1** [30.6, 41.3] | 43.4 | 44.9 |
| Hawaii (steady thermal) | **102.2** [81.4, 129.8] | **91.1** [64.6, 123.3] | 105.6 | 110.3 |
| Hawaii (steady +25% comp.) | **104.2** [88.1, 124.9] | **95.7** [75.3, 120.4] | 106.8 | 110.2 |
| Hawaii (2–3× growth over 70 Myr) | **39.6** [35.9, 43.0] | **38.5** [34.1, 42.3] | 39.8 | 40.1 |
| Hawaii (low-$\eta$ SSC, $\eta_a = 2\text{–}6\times 10^{18}$) | **61.7** [52.4, 71.7] | **33.6** [24.8, 46.8] | 68.5 | 74.0 |
| Louisville (weak, $t_{\mathrm{age}}=75$ Myr) | **48.3** [43.2, 53.0] | **48.2** [43.1, 52.9] | 48.3 | 48.3 |
| Cape Verde (slow old ocean) | **144.1** [118.5, 178.7] | **116.6** [81.4, 161.6] | 151.1 | 162.6 |

Notice a key structural distinction for Hawaii: transient 2–3× flux growth over 70 Myr yields **38.5–40.1 Myr** across every SSC mapping (matching Hoggard's 43 Myr calibration), whereas steady-state low-viscosity SSC ($\eta_a = 2\text{–}6\times 10^{18}$ Pa$\cdot$s) gives **61.7 Myr** under `mult_Bi` (still above 43 Myr) but drops to **33.6 [24.8, 46.8] Myr** under `div_tau`, spanning Hoggard's 43 Myr and reaching the upper edge of Ma et al. (2026)'s implied 22–25 Myr!

### 6.4 Global 53-Swell Re-evaluation (`data/swells_catalog.csv`, `data/swells_revised.csv`)

Verified exact against Hoggard Table 2 totals (Sleep 54.9, KA2014 vol 22.09, Hoggard 46.18 Mg/s; KA2014 Eq. 4 implied HS3 speeds match Table 4 to ~1% except Kerguelen 3.10 vs 1.65 mm/yr). Conditional on steady state, $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, and $Bi_{\mathrm{bg}} \in [1, 5]$:

| SSC mapping assumption | 43 detected magmatic $Q_B$ (Mg/s) | Magmatic $Q_H$ (TW) | 5 African amagmatic (Mg/s) | Combined 48 swells (Mg/s) |
|---|---:|---:|---:|---:|
| Hoggard et al. (2020) fixed 45 Myr | **46.18** | **1.92** | **6.16** | **52.34** |
| `mult_Bi` ($Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$) | **24.91** [21.14, 28.51] (95%: 19.12–30.92) | **1.04** [0.88, 1.19] | **1.62** [1.30, 1.97] | **26.54** [22.47, 30.45] |
| `div_tau` ($\tau_{\mathrm{Robin}} / E_{\mathrm{ssc}}$) | **29.11** [24.24, 34.46] (95%: 21.04–39.94) | **1.21** [1.01, 1.44] | **1.91** [1.46, 2.46] | **31.06** [25.81, 36.85] |
| `parallel_top` ($1/\tau_{\mathrm{Robin}} + (E_{\mathrm{ssc}}-1)/\tau_{\mathrm{Neu}}$) | **25.77** [22.02, 29.52] (95%: 19.73–32.37) | **1.07** [0.92, 1.23] | **1.61** [1.29, 1.97] | **27.39** [23.36, 31.44] |
| `add_Bi` ($Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} + E_{\mathrm{ssc}} - 1$) | **24.16** [20.86, 27.55] (95%: 19.01–29.84) | **1.01** [0.87, 1.15] | **1.56** [1.28, 1.89] | **25.75** [22.16, 29.42] |
| `no_ssc` ($E_{\mathrm{ssc}} = 1$) | **23.24** [19.54, 26.98] (95%: 17.69–29.36) | **0.97** [0.81, 1.12] | **1.50** [1.18, 1.85] | **24.77** [20.74, 28.81] |

- **Parameter sensitivity:** Under `mult_Bi`, fixing $c_{\mathrm{ssc}} = 0.22$ vs $1.29$ shifts global magmatic flux from **23.82** to **25.55 Mg/s** ($Bi_{\mathrm{bg}} = 1$ vs $5$: **19.48–29.90 Mg/s**; $f_c = 0$: **27.84 Mg/s**). Under `div_tau`, $c_{\mathrm{ssc}} = 0.22$ vs $1.29$ spans **25.07–32.32 Mg/s** ($Bi_{\mathrm{bg}} = 1$ vs $5$: **22.66–35.39 Mg/s**; $f_c = 0$: **34.09 Mg/s**).
- **Catalog speed-scaling & regression-dilution note (Fig. 3c):** Applying $Q_{B,\mathrm{H20}}>0.1$ and $Q_{B,\mathrm{KA,geom}}>0.05$ Mg/s (excluding Easter at $0.06$ Mg/s, oceanic $n=31$), plotting $L_{\mathrm{eff}}/U$ vs $U$ mechanically yields slope $-1$ if $L_{\mathrm{eff}}$ is constant, and noisy $Q_{B,\mathrm{H20}}$ vs $Q_{B,\mathrm{KA,geom}}$ (oceanic $\rho=+0.225, p=0.224$; $\rho(V_{\mathrm{H20}},U)=-0.091, p=0.627$) induces regression dilution pulling the $\tau_{\mathrm{imp,KA}}$ slope toward $-1$ ($L_{\mathrm{eff}}$ slope $+0.204, p=0.326$). For continental swells ($n=6$), $\tau_{\mathrm{imp,KA}}$ slope is $-0.179$ ($L_{\mathrm{eff}}$ slope $+0.821, p=0.397$); for the 9 hotspots with published KA2014 Table 4 $U_{\mathrm{HS3}}$, $\tau_{\mathrm{imp,KA}}$ slope is $-0.343$ ($p=0.381$; $L_{\mathrm{eff}}=\tau_{\mathrm{imp,KA}}U_{T4}$ slope $+0.657$, $\rho(Q_{B,\mathrm{H20}}, Q_{B,\mathrm{KA,geom}})=+0.736, p=0.024$).

---

## 7. Weakest Step & Key Limitations

The **two co-primary structural uncertainties** are (i) the unmeasured **basal convective mixing horizon $Bi_{\mathrm{bg}}$** (modeled as log-uniform $[1,5]$ in class and global predictions, shifting absolute old-ocean and cratonic $\tau$ by ~3× across $Bi_{\mathrm{bg}} \in [0.5, \infty]$) and (ii) the **uncalibrated structural mapping** from 2D insulating-base SSC speedup $E_{\mathrm{ssc}}(Ra_d)$ onto the 1D Robin residence time (directly tested in §4.1 and bracketed across `mult_Bi`, `div_tau`, `parallel_top`, `add_Bi`, and `no_ssc` in §6). Additional limitations:
1. No 3D variable-viscosity composite diffusion-dislocation Stokes convection with decompression melting, crustal thickening, or Saffman–Taylor fingering (so steady-state low-viscosity SSC vs transient flux growth at Hawaii remain degenerate, especially since `div_tau` at $\eta_a = 2\text{–}6\times 10^{18}$ Pa$\cdot$s reaches 25–47 Myr).
2. In the 2D insulating-base Stokes suite, $t_{\mathrm{end}}=100\text{–}160$ Myr is shorter than $\tau_{\mathrm{tail}}$ (145–4709 Myr), making tail fits sensitive to late-stage SSC resolution (−9% from `84×36` to `112×48`), and the two `open_both` ridge runs lack lateral-flux bookkeeping (`cons=1.6–4.4`, excluded).
3. Individual swell parameters ($\eta_a, f_c, d, t_{\mathrm{age}}, \gamma$) and class-representative $h_L$ ranges are not individually inverted from local tomography/geochemistry, and Liu et al. (2025)'s swell-to-total-plume-volume ratio ($\sim 1/2\text{–}2/3$) is noted as an additional downward bias on apparent $\tau$ rather than applied to the catalog totals.

---

## 8. Reproduction

```bash
bash reproduce.sh          # ~30 s, 1 core, offline (uses archived 2D/3D CSVs)
bash reproduce.sh --full   # full rerun incl. 2D Stokes (suite, conv, basal-BC test) & 3D lubrication
```
Key files: `code/{analytical_theory,stokes2d,stokes_patch2d,stokes_sponge_test,lubrication3d,build_catalog,synthesis_model,make_figures}.py`, `data/{stokes_patch2d_suite,stokes_patch2d_conv,stokes_patch2d_robin_test,stokes_patch2d_robin_conv,stokes_patch2d_sponge_test,lubrication3d_long,lubrication3d_long_divtau,lubrication3d_conv,swells_catalog,swells_revised}.csv`, `data/synthesis_summary.json`, `figures/fig1..fig4.png`.

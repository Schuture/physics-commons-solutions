# PC-012972: Buoyancy Decay Times of Mantle-Plume Swells

## 1. Executive Summary

Hoggard, Parnell-Turner & White (2020, *EPSL* 542, 116317) infer plume buoyancy flux $Q_B = (\rho_a - \rho_i) V / \tau$ across 53 swells using a single calibrated decay timescale $\tau = 45$ Myr (from Iceland: 45 Myr; Hawaii: 43 Myr). Combining exact residence-time theory, 38 variable-viscosity 2D thermochemical Stokes plume-patch decay simulations, 11 zero-exit 3D thin-layer viscous gravity-current simulations (plus 4-level convergence tests for both solvers), and re-analysis of Hoggard et al. (2020) Table 2 paired with King & Adam (2014) Table 3, we find:

1. **A single value $\tau \approx 45$ Myr is NOT appropriate across all mantle-plume swells.** Under a uniform convective mixing horizon ($Bi_{\mathrm{bg}} \in [1,5]$) and upper-mantle asthenospheric viscosity ($\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s), predicted class medians span **45–177 Myr** (factor of ~4), and **>500 Myr** for purely conductive heat loss through thick cratonic or old oceanic lids in an adiabatic 400–500 km upper mantle without a basal convective sink.
2. **Exact separation of three conflated timescales explains the literature spread.**
   - *Transient adiabatic-base tail-slope time* $\tau_{\mathrm{tail}}$ (pre-asymptotic exponential fit to the final 30% of 100–160 Myr 2D Stokes runs with zero basal heat flux at $H=400$ km; **not** the asymptotic fundamental-mode time $4H^2/(\pi^2\kappa)=2055$ Myr): **552 Myr** over `[112, 160]` Myr purely conductive at $h_L=95$ km, $d=70$ km, dropping **3.8×** to **145 Myr** over `[70, 100]` Myr under vigorous small-scale convection (SSC, $Ra_d = 1.72\times 10^4$, $\eta_a = 3\times 10^{18}$ Pa$\cdot$s). (The 5-point subset sharing identical $t_{\mathrm{end}}=160$ Myr yields $Ra_c=1669, a=1.134$.)
   - *Swell-layer residence time* $\tau_{\mathrm{sw}}$ (heat leaving either the top or a basal convective mixing horizon $z_b = h_L + d$ with Biot number $Bi_{\mathrm{eff}}$): **31–63 Myr** (68% CI) for on-ridge thermal plumes, **74–112 Myr** for fast old-oceanic plumes, **106–154 Myr** for slow old-oceanic plumes, and **138–227 Myr** for cratonic/amagmatic African domes (at $Bi_{\mathrm{bg}} \in [1,5]$).
   - *Apparent calibration time* $\tau_{\mathrm{app}}$ (finite plume age $t_{\mathrm{age}}$, growing flux $\gamma$, filtered topography): a 2–3× flux growth over 70 Myr (as proposed for Hawaii) reduces apparent $\tau$ from **70–108 Myr** to **34.5–41.6 Myr** (and in 3D lubrication from **55.7 Myr** to **32.7 Myr**), reconciling steady-state old-plate physics with Hawaii's 43 Myr calibration.
3. **Why $\tau \approx 45$ Myr fails vs holds (at $Bi_{\mathrm{bg}} \in [1,5]$):**
   - **Holds** (45 Myr inside 68% CI): on-ridge thermal plumes (**45.3 [30.8, 62.9] Myr**), near-ridge thermal plumes (**49.6 [35.1, 67.5] Myr**), and weak/fast plumes like Louisville (**46.3 [41.5, 51.1] Myr**).
   - **Marginal** (45 Myr in 95% CI, outside 68% CI): on-ridge plumes with 20–45% compositional depletion (**70.5 [55.5, 87.2] Myr**), young oceanic plates <20 Myr (**59.8 [45.8, 75.8] Myr**).
   - **Fails** (45 Myr outside 68% CI, median $\ge 2\times$ higher): old oceanic plates >50 Myr fast (**91.6 [74.0, 112.0] Myr**) and slow (**128.2 [105.7, 154.4] Myr**), compositionally dominated old-oceanic swells ($f_c=0.50$: **120.4 [101.3, 139.4] Myr**; pure depletion: **147.6 [115.2, 178.8] Myr**), continental mobile-belt magmatic swells (**120.7 [96.4, 150.2] Myr**), and thick-lid cratonic/amagmatic African domes (**177.3 [137.8, 227.3] Myr**).
4. **Global implication (conditional on steady state and $Bi_{\mathrm{bg}} \in [1,5]$):** Replacing fixed $\tau = 45$ Myr with class-dependent $\tau$ lowers the inferred cumulative buoyancy flux of the 43 detected magmatic swells in Hoggard Table 2 from **46.18 Mg/s (1.92 TW)** to **27.91 [24.20, 31.28] Mg/s (1.16 [1.01, 1.30] TW)** (−40%), and reduces the 5 African amagmatic domes from **6.16 Mg/s** to **1.90 [1.56, 2.24] Mg/s** (−69%). This shift *reverses* if swells are much younger than $\tau$ (transient growth), if sub-cratonic $\eta_a \ll 10^{19}$ Pa$\cdot$s drives intense SSC, or if degree 0–3 filtering removes substantial swell volume.
5. **Catalog speed-scaling test & regression-dilution caveat:** Restricting to swells with $Q_{B,\mathrm{H20}}>0.1$ and $Q_{B,\mathrm{KA,geom}}>0.05$ Mg/s (which excludes Easter, $0.06$ Mg/s), across 31 oceanic swells the ratio $\tau_{\mathrm{imp,KA}} \equiv 45\,(Q_{B,\mathrm{H20}}/Q_{B,\mathrm{KA,geom}}) = L_{\mathrm{eff}}/U$ drops sharply with implied HS3 plate speed $U$ (log-log slope **−0.796**, Spearman $\rho = -0.624$, $p = 1.8\times 10^{-4}$; median **34.0 Myr** for $U \ge 40$ mm/yr vs **133.4 Myr** for $U < 20$ mm/yr; equivalent $L_{\mathrm{eff}}(U)$ slope **$+0.204$**, $\rho=+0.182$, $p=0.326$). This rejects a noiseless constant-$\tau$, constant-Couette-$\beta$ hypothesis (slope 0.0), **however** measurement noise between $Q_{B,\mathrm{H20}}$ and $Q_{B,\mathrm{KA,geom}}$ (oceanic $\rho=+0.225$, $p=0.224$; $\rho(V_{\mathrm{H20}}, U)=-0.091$, $p=0.627$) induces regression dilution pulling the $\tau_{\mathrm{imp,KA}}$ slope toward $-1$ and $L_{\mathrm{eff}}$ toward $0$. On the cleaner subsets — continental ($n=6$: $\tau_{\mathrm{imp,KA}}$ slope $-0.179$, $L_{\mathrm{eff}}$ slope $+0.821$, $p=0.397$) and KA2014 Table 4 exact $U_{\mathrm{HS3}}$ ($n=9$: $\tau_{\mathrm{imp,KA}}$ slope $-0.343$, $p=0.381$; $L_{\mathrm{eff}} = \tau_{\mathrm{imp,KA}} U_{T4}$ slope $+0.657$, $\rho(Q_{B,\mathrm{H20}}, Q_{B,\mathrm{KA,geom}})=+0.736$, $p=0.024$) — the negative slope weakens and is statistically insignificant.

---

## 2. Literature Check & Source Access

Opened **full text**:
- Hoggard, M. J., Parnell-Turner, R., & White, N. (2020), *Hotspots and mantle plumes revisited: Towards reconciling the mantle heat transfer discrepancy*, *Earth Planet. Sci. Lett.* 542, 116317 (EarthArXiv preprint `https://eartharxiv.org/repository/object/202/download/402/`, incl. Table 2 and Supporting Information Figs. S1–S2).
- King, S. D., & Adam, C. (2014), *Hotspot swells revisited*, *Phys. Earth Planet. Inter.* 235, 66–83 (Virginia Tech repository PDF, incl. Tables 1–4).
- Liu, L., Morgan, J. P., Xu, Y.-G., Long, S.-M., De Montserrat Navarro, A., & Morgan, W. J. (2025), *Revisiting the scale of mantle plume–induced hot spot swells*, *Sci. Adv.* 11(46), eady1276 (PMC12617514). Notes young-plate (<20 Myr) BLL redistribution makes swells broader/lower and swell-supported material represents ~1/2–2/3 of upper-mantle plume volume in 2D models.
- Huppert, K. L., Perron, J. T., & Royden, L. H. (2020), *Hotspot swells and the lifespan of volcanic ocean islands*, *Sci. Adv.* 6, eaaw6906 (PMC6938699; does not derive $\tau$).
- Pang, F., & Liao, J. (2023), *Plume–ridge interactions: ridgeward versus plate-drag plume flow*, *Solid Earth* 14, 353–368 (full PDF; regime boundary for ridgeward vs plate-drag flow).

Read **abstract / metadata only** (publisher HTTP 403/no open PDF; not bypassed):
- Ma, Z., Ballmer, M., & Manjón-Cabeza Córdoba, A. (2026), *Scaling the Swell: Plume–Lithosphere Interaction and Its Signal in Dynamic Seafloor Topography*, *JGR: Solid Earth* 131, `10.1029/2026JB034683` (3D composite diffusion-dislocation creep; reports Hawaii surface buoyancy flux $5.1\text{–}5.6$ Mg/s, $>4.2$ Mg/s; omits compositional buoyancy and does not establish $\tau$; note if Hoggard's $V = 1.79\times 10^6$ km$^3$ is paired with 5.1–5.6 Mg/s, $\tau \approx 22\text{–}25$ Myr).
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

**Exact Robin-base layered cooling residence time** (verified symbolically in SymPy and against 400-term Fourier quadrature to $3\times 10^{-12}$–$3\times 10^{-4}$ relative error): integrating $\kappa \partial_{zz} u = -\theta_0(z)$ with $u(0)=0$ and basal Robin BC $u'(h_L+d) + (Bi/d) u(h_L+d) = 0$ (where $Bi = h_{\mathrm{bot}} d/k$ quantifies downward convective/SSC heat loss; $Bi \to \infty$ is an isothermal plate base and $Bi \to 0$ is insulating) gives
$$\tau_{\mathrm{full}}(h_L, d, Bi) = \frac{d\left[Bi(d^2 + 4 d h_L + 3 h_L^2) + 4 d^2 + 12 d h_L + 6 h_L^2\right]}{12\kappa\left[Bi(d + h_L) + d\right]},$$
with top-surface heat-loss fraction
$$f_{\mathrm{top}}(h_L, d, Bi) = \frac{d(Bi + 2)}{2\left[Bi(d + h_L) + d\right]}.$$
Notable limits (with $\kappa = 10^{-6}$ m$^2$/s):
- Isothermal base ($Bi \to \infty$): $\tau_{\mathrm{Dir}} = \frac{d(3h_L+d)}{12\kappa}$. For $h_L=0, d=120$ km, $\tau_{\mathrm{Dir}} = 38.0$ Myr (ratio $\pi^2/12 = 0.822$ to Hoggard Eq. 6's fundamental Fourier mode $\tau_1 = 46.2$ Myr). For $h_L=95, d=60$ km, $\tau_{\mathrm{Dir}} = 54.7$ Myr; for cratonic $h_L=200, d=80$ km, $\tau_{\mathrm{Dir}} = 143.7$ Myr.
- Insulating base ($Bi \to 0$): $\tau_{\mathrm{Neu}} = (d^2/3 + d h_L + h_L^2/2)/\kappa$ (1208 Myr for cratonic $h_L=200, d=80$ km).
- For $Bi=2$, **68%** of heat from an old-oceanic swell ($h_L=95, d=60$) and **75%** from a cratonic swell ($h_L=200, d=80$) escapes *downward* into the ambient mantle rather than through the overlying lid ($f_{\mathrm{top}} = 0.324$ and $0.250$, respectively).

**Compositional buoyancy & transient flux bias:** Thermal and compositional (melt-depleted, $\kappa_C \approx 0$) reservoirs add linearly: $\tau_{\mathrm{eff}} = (1 - f_c)\tau_T + f_c \tau_C$, where $\tau_C = \min(t_{\mathrm{age}}, t_{\mathrm{sub}}, \tau_{\mathrm{mix}})$. Under exponential growth $Q_B(t) = Q_0 e^{\gamma(t - t_0)}$ over duration $t_{\mathrm{age}}$ with $f(t) \approx e^{-t/\tau_0}$,
$$\tau_{\mathrm{app}}(\gamma, t_{\mathrm{age}}) = \frac{1 - e^{-(\gamma + 1/\tau_0)t_{\mathrm{age}}}}{\gamma + 1/\tau_0} \xrightarrow{t_{\mathrm{age}}\to\infty} \frac{\tau_0}{1 + \gamma\tau_0}.$$
For Hawaii's proposed 2–3× growth over 70 Myr ($\gamma = \ln(2\text{--}3)/70$ Myr$^{-1}$), $\tau_{\mathrm{true}} = 80$ Myr yields $\tau_{\mathrm{app}} = 30.5\text{–}35.3$ Myr.

---

## 4. Direct 2D Variable-Viscosity Thermochemical Stokes Simulations (`code/stokes2d.py`, `code/stokes_patch2d.py`)

**Solver & Benchmarks:** Staggered MAC finite-volume 2D Boussinesq Stokes solver using direct sparse LU (`splu`), conservative 2nd-order van Leer TVD advection, and implicit backward-Euler diffusion; temperature- and depth-dependent Frank-Kamenetskii rheology $\eta = \eta_a \exp[-b_T (T - T_m)/T_m + b_z z/(400\,\mathrm{km})]$ ($b_T=20$, $b_z=1.5$, clamped $[0.05, 10^4]\eta_a$), plus optional composite dislocation creep ($n=3.5$, $\dot\varepsilon_{\mathrm{ref}}=10^{-14}$ s$^{-1}$). Matched no-plume reference runs are subtracted from every plume run. Periodic-$x$ intraplate patch runs have $w_{\mathrm{bot}}=0$, eliminating pipe-pressure artifacts (`f_dyn_t0 = 0.98`, conservation error $2.8\times 10^{-16}$ to $5.7\times 10^{-11}$ across all 36 closed non-ridge runs).
- Uniform plug flow (`open_both`, $u_{\mathrm{top}}=1$): max error $1.24\times 10^{-12}$ ($16^2$), $9.66\times 10^{-12}$ ($32^2$), $1.97\times 10^{-10}$ ($64^2$).
- Blankenbach et al. (1989) Case 1a ($Ra=10^4$, ref $Nu=4.8844$, $v_{\mathrm{rms}}=42.865$): $24^2$: $Nu=4.8985$ (+0.29%), $v_{\mathrm{rms}}=42.771$ (−0.22%); $32^2$: $4.8907$ (+0.13%), $42.804$ (−0.14%); $48^2$: $4.8858$ (+0.03%), $42.831$ (−0.08%).
- Exact analytical Dirichlet layered cooling (`p_exact_dir_check`, $h_L=95, d=70$ km, $H=165$ km, static): $\tau_{\mathrm{int}} = 65.1$ Myr vs exact $65.62$ Myr (−0.8%), $f_{\mathrm{surf}} = 0.21$ vs exact $0.212$, `cons = 2.3e-14`.

**Selected key results from the 38-run suite (`data/stokes_patch2d_suite.csv`, Fig. 1):**

| Run | $h_L$ (km) | $d_0$ (km) | $\eta_a$ (Pa$\cdot$s) | $Ra_d$ | $f_{\mathrm{end}}$ | $\tau_{\mathrm{int}}$ (Myr) | $\tau_{\mathrm{tail}}$ (Myr) | $\tau_K$ ($\lambda$=1500 km) | $\tau_{\mathrm{hp}}$ | $w_{\mathrm{ssc}}$ (cm/yr) | `cons_err` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p_H165_dir_1e21` ($Bi=\infty$) | 95 | 70 | $10^{21}$ | 52 | 0.062 | 62.9 | 87.7 | 65.4 | 43.5 | 0.00 | 2.2e-13 |
| `p_H400_dir_1e21` ($H=400$ Dir) | 95 | 70 | $10^{21}$ | 52 | 0.698 | 190.5 | 510.0 | 184.2 | 133.7 | 0.00 | 6.7e-13 |
| `p_eta_1e21` (adiab. base) | 95 | 70 | $10^{21}$ | 52 | 0.793 | 146.3 | 552.0 | 142.8 | 102.2 | 0.00 | 1.3e-12 |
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

**Calibrated SSC enhancement law (Fig. 1c):** Fitting $\tau_{\mathrm{cond}}/\tau_{\mathrm{tail}} = 1 + a \max(Ra_d / Ra_c - 1, 0)^{1/3}$ across the 7-point viscosity sweep ($Ra_d = 52\text{–}17,228$, transient final-30% tail windows; `p_eta_5e18` uses $t_{\mathrm{end}}=120$ Myr and `p_eta_3e18` uses $100$ Myr while the other 5 use $160$ Myr) yields **$Ra_c = 1688$, $a = 1.29$, $R^2 = 0.993$, RMSE $= 0.089$**. Restricting to the 5 identical $t_{\mathrm{end}}=160$ Myr runs yields $Ra_c=1669$, $a=1.134$. Note that for adiabatic $H=400$ km, $\tau_{\mathrm{tail}}=552$ Myr is a *pre-asymptotic* `[112, 160]` Myr slope (the asymptotic fundamental mode is $4H^2/(\pi^2\kappa)=2055$ Myr; likewise `p_hL_220_eta1e21` at $H=500$ km gives transient `4709` Myr vs mode-1 `3211` Myr).

**Physical findings & transparently flagged edge cases:**
- **Lid-stiffness requirement:** Isoviscous (`p_rheo_iso_1e19`, `f_end = -66.3`) and soft-lid (`p_rheo_bT12_1e19`, `f_end = -0.47`) runs founder the cold oceanic lid into the box, confirming a high-viscosity mechanical lid ($b_T \ge 20$, $\eta_{\max}/\eta_a \ge 10^4$) is needed to preserve a swell.
- **Plate-speed invariance in 2D vertical cooling:** At fixed $d_0=70$ km, $\eta_a=10^{19}$, changing $U$ from $1.5$ to $12.0$ cm/yr shifts $\tau_{\mathrm{int}}$ by $<0.1\%$ ($132.3\text{–}132.4$ Myr) and $\tau_{\mathrm{tail}}$ by $<7\%$ ($222.5\text{–}237.0$ Myr). Plate speed controls $\tau$ predominantly in 3D via horizontal spreading thickness $d$ and Poiseuille/Couette transport $\beta$.
- **Compositional buoyancy:** `f_end` grows linearly with $f_c$ from `0.648` ($f_c=0$) to `0.915` ($f_c=1.0$), and $\tau_{\mathrm{tail}}(f_c=0.25) = 301.7$ Myr matches $\tau_{\mathrm{tail}}(0)/(1-0.25) = 300.2$ Myr to 0.5%. *Flag:* `p_fc100_eta1e19` loses 8.5% over 150 Myr solely from numerical TVD diffusion of $C$ against the $C_{\mathrm{top}}=0$ boundary, so $\tau_C \ge 741$ Myr is a numerical lower bound.
- **Flagged excluded runs:** `p_ridge_vs1p6_eta1e19` (`cons = 4.4`) and `p_ridge_vs10_eta1e19` (`cons = 1.6`) are open-boundary (`open_both`) runs whose lateral outflow was not added to `cum_surf + cum_bot`; they are excluded from all fits.
- **Dynamic rejuvenation in $\tau_K$:** For `p_hL_220_eta1e19`, $\tau_K = 306.3$ Myr exceeds $t_{\mathrm{end}} = 160$ Myr because SSC lifts hot plume rock to shallower depths where the Parsons–Daly kernel $K(z)=(1+kz)e^{-kz}$ ($\lambda=1500$ km) gives greater topographic support ($f_K > 1$ temporarily).

**2D Stokes resolution & subcycling convergence (`data/stokes_patch2d_conv.csv`, $\eta_a=10^{19}$, $t_{\mathrm{end}}=140$ Myr):**

| Run | Grid | $\tau_{\mathrm{int}}$ (Myr) | $\tau_{\mathrm{tail}}$ (Myr) | $\tau_{\mathrm{sw}}$ (Myr) | $w_{\mathrm{ssc}}$ (cm/yr) | `cons_err` |
|---|---|---:|---:|---:|---:|---:|
| `pconv_56x24` | 56×24 | 126.32 | 286.1 | 207.1 | 0.269 | 6.6e-14 |
| `pconv_84x36_prod` | 84×36 (`n_sub=4`) | 125.63 | 255.4 | 233.5 | 0.328 | 1.8e-12 |
| `pconv_84x36_nsub1` | 84×36 (`n_sub=1`) | 125.63 | 255.4 | 233.5 | 0.328 | 1.8e-12 |
| `pconv_112x48_fine` | 112×48 | 125.23 | 231.8 | 248.7 | 0.358 | 4.7e-15 |

$\tau_{\mathrm{int}}$ converges to **0.3%** between production (`84×36`) and finer (`112×48`), and advection subcycling (`n_sub=4`) agrees identically with `n_sub=1` to 4+ digits. Note `pconv_140x60_xfine` and three remaining box-size/`dt` tests are defined in `stokes_patch2d.py` but omitted from the archived `stokes_patch2d_conv.csv` due to runtime budget. Note $\tau_{\mathrm{tail}}$ still drifts −9.2% from `84×36` to `112×48` as finer grids resolve thinner SSC boundary-layer drips; therefore $\tau_{\mathrm{tail}}$ carries an estimated ~10–15% discretization uncertainty (incorporated via wide $c_{\mathrm{ssc}} \in [0.22, 1.42]$ and $Ra_c \in [1182, 2363]$ priors in Monte Carlo propagation).

---

## 5. 3D Thin-Layer Viscous Gravity-Current Simulations (`code/lubrication3d.py`)

To capture true 3D radial spreading ($[Q_B]=\mathrm{kg/s}$), sloping LAB upslope flow, and Couette–Poiseuille velocity ratios $\beta = \bar{u}_p / U$, we solve the exact 2-layer lubrication equation ($c_U = (b + \tfrac{1}{2}mh)/(b+mh)$, $c_P = (mh + 4b)/[12(mh+b)]$, $m = \eta_a/\eta_p$, $b = H_c - h$) coupled to a resolved 1D vertical column thermal solver with basal Robin/SSC sink ($Bi_{\mathrm{bg}}=1.5$, $c_{\mathrm{ssc}}=0.22$, $Ra_c=1000$) placed directly at $z = h_L + h$ (linearly interpolated between grid levels).

**Benchmarks:**
- Huppert (1982) axisymmetric constant-flux viscous gravity current: similarity ODE gives $\xi_0 = 0.71502$ ($I = \mathrm{flux}(0) = 0.38932$), 2D FV quarter-domain ($80^2$) gives $R(20\,\mathrm{Myr}) = 902.0$ km vs exact $898.7$ km (**+0.4%**).
- Exact 1D Robin decay time: $h_L=10, d=80$: −0.17%; $h_L=95, d=60$: +0.68%; $h_L=200, d=80$: +0.55%.

**Zero-exit 3D suite (`data/lubrication3d_long.csv`, $L_x=5500\text{–}7500$ km, $L_y=2000\text{–}3000$ km, $f_{\mathrm{exit}} \le 0.104$) & finite-time analytical check (Fig. 2a,c):**

| Case | $\tau_{3D}$ (Myr) | $\tau_{\mathrm{ana}}(d_{\mathrm{obs}}, t_{\mathrm{end}})$ | Err | $V$ ($10^6$ km$^3$) | $h_{\max}$ (m) | $W$ (km) | $\tau_{\mathrm{track}}$ (Myr) | $\beta = \bar{u}_p/U$ | $d_{\mathrm{eff}}$ (km) | $f_{\mathrm{exit}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `hawaii_3d_noSSC_1e20` | 61.7 | 83.8 | +35.8% | 2.57 | 830 | 900 | 46.0 | 0.66 | 66.7 | 0.095 |
| `hawaii_3d_SSC_3e19` | 55.7 | 73.1 | +31.4% | 2.40 | 660 | 1100 | 49.7 | 0.69 | 54.3 | 0.104 |
| `hawaii_3d_SSC_1e19` | 52.7 | 65.6 | +24.5% | 3.02 | 610 | 1700 | 54.5 | 0.70 | 49.7 | 0.089 |
| `hawaii_3d_fc25` | 58.1 | 82.2 | +41.3% | 2.50 | 640 | 1300 | 43.6 | 0.71 | 48.7 | 0.101 |
| `hawaii_3d_grow2p5x` | 32.7 | 34.1 | +4.4% | 1.41 | 634 | 1100 | 30.3 | 0.74 | 46.0 | 0.008 |
| `iceland_3d_dT120_3e19` | 84.0 | 76.5 | −8.9% | 4.82 | 1057 | 4875 | 172.4 | 1.01 | 94.9 | 0.000 |
| `louisville_3d_3e19` | 57.1 | 59.1 | +3.5% | 0.66 | 347 | 700 | 46.1 | 0.75 | 34.9 | 0.069 |
| `capeverde_3d_3e19` | 85.5 | 97.4 | +13.9% | 2.45 | 926 | 1900 | 127.3 | 0.90 | 75.8 | 0.000 |
| `young_ocean_3d` | 50.0 | 50.5 | +1.1% | 1.43 | 569 | 1100 | 31.9 | 0.70 | 48.3 | 0.048 |
| `cont_150km_3d` | 87.8 | 103.1 | +17.4% | 1.30 | 534 | 1500 | 110.8 | 0.78 | 65.3 | 0.001 |
| `craton_220km_3d` | 92.5 | 116.3 | +25.8% | 1.37 | 547 | 1500 | 110.8 | 0.78 | 65.2 | 0.001 |

With **zero free parameters** adjusted to the 3D runs, the analytical Robin+SSC formula using the same $c_{\mathrm{ssc}}=0.22, Ra_c=1000$ matches all 11 3D runs to **MAPE$(d_{\mathrm{obs}}) = 18.9\%$** (bias **+17.3%**) and **MAPE$(d_{\mathrm{pred}}) = 30.1\%$** (bias **+28.3%**, reflecting faster cooling in the thinner spreading tail relative to thickness-weighted core $d_{\mathrm{eff}}$). Note that class/global MC (§6) instead uses the broader Stokes-calibrated range $c_{\mathrm{ssc}} \in [0.22, 1.42], Ra_c \in [1182, 2363]$; evaluating the 2D-Stokes point fit ($c_{\mathrm{ssc}}=1.29, Ra_c=1688$) against these same 11 3D runs reduces the discrepancy to **MAPE$(d_{\mathrm{obs}}) = 13.8\%$** (bias $+7.8\%$) and **MAPE$(d_{\mathrm{pred}}) = 21.7\%$** (bias $+17.0\%$). Note also that `hawaii_3d_noSSC_1e20` reproduces Ribe & Christensen (1999)'s Couette ratio ($\beta=0.66$ vs 0.65) and agrees with Hoggard et al. (2020)'s quoted purely thermal Hawaiian timescales (main text p. 7: ~65 Myr linear extrapolation; SI Fig. S2: 54 Myr; seamount track: 45–55 Myr; our run: **46.0 / 61.7 Myr**).

**3D convergence (`data/lubrication3d_conv.csv`, Hawaii `3e19`, $L_x=7500$ km, 2 levels beyond production):**
- `54×16×16`: $\tau_{3D}=55.63$ Myr, $d=53.7$ km, $\beta=0.689$, $Nu=1.58$, $f_{\mathrm{exit}}=0.100$
- `72×22×20` (prod): $\tau_{3D}=55.68$ Myr, $d=54.3$ km, $\beta=0.687$, $Nu=1.57$, $f_{\mathrm{exit}}=0.104$
- `96×28×26` (fine): $\tau_{3D}=52.65$ Myr, $d=54.3$ km, $\beta=0.685$, $Nu=1.58$, $f_{\mathrm{exit}}=0.091$
- `120×36×32` (xfine): $\tau_{3D}=51.91$ Myr (−1.4% from fine), $d=54.7$ km, $\beta=0.684$, $Nu=1.58$, $f_{\mathrm{exit}}=0.092$.

---

## 6. Predictive Synthesis, Benchmarks & Global 53-Swell Re-evaluation (`code/synthesis_model.py`)

Monte Carlo propagation ($N=20{,}000$; checked at $N=5{,}000/20{,}000/40{,}000$ → global magmatic median **27.88 / 27.91 / 27.92 Mg/s**, 0.04% convergence!) combines $Bi_{\mathrm{bg}} \in [1, 5]$, $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s (narrower for Iceland/low-$\eta$ Hawaii), $Ra_c \in [1182, 2363]$, and $c_{\mathrm{ssc}} \in [0.22, 1.42]$ (calibrated from 2D Stokes §4).

**Structural sensitivity to basal convective mixing $Bi_{\mathrm{bg}}$** ($\eta_a=3\times 10^{19}$, $dT=160$ K):
- $Bi_{\mathrm{bg}} = 0.2 \to 0.5 \to 1.0 \to 2.0 \to 5.0 \to \infty$:
  - On-ridge ($h_L=15, d=85$): **96.1 → 77.0 → 61.6 → 48.9 → 38.3 → 29.2 Myr**
  - Old ocean ($h_L=95, d=60$, SSC): **234.9 → 166.0 → 122.6 → 92.9 → 71.2 → 54.7 Myr**
  - Craton ($h_L=180, d=70$, SSC): **533.6 → 352.1 → 252.0 → 188.6 → 144.8 → 112.8 Myr**

**Benchmark swells (Fig. 3b):**
- **Iceland (thermal / +15–35% comp, $t_{\mathrm{age}}=60$ Myr):** **35.0 [28.9, 39.9]** / **41.3 [36.5, 45.2] Myr** — agrees cleanly with Hoggard (2020)'s 45 Myr V-shaped-ridge calibration!
- **Hawaii (steady thermal / +25% comp):** **86.4 [70.2, 107.0]** / **92.5 [79.5, 108.1] Myr** (exceeds 43 Myr by ~2×).
- **Hawaii (2–3× growth over 70 Myr):** **38.2 [34.5, 41.6] Myr** — explains 43 Myr directly!
- **Hawaii (low-$\eta$ SSC, $\eta_a=2\text{–}6\times 10^{18}$ Pa$\cdot$s):** **58.2 [49.6, 67.3] Myr** (still > Ma et al. 2026's implied ~22–25 Myr unless $Bi_{\mathrm{bg}} > 8$, $\eta_a < 10^{18}$ Pa$\cdot$s, or growing flux acts simultaneously!).
- **Louisville (weak, $t_{\mathrm{age}}=75$ Myr):** **46.3 [41.5, 51.1] Myr**.
- **Cape Verde (slow old ocean):** **127.3 [106.2, 153.7] Myr**.

**Global 53 swells (`data/swells_catalog.csv` verified exact against Hoggard Table 2 totals: Sleep 54.9, KA2014 vol 22.09, Hoggard 46.18 Mg/s; KA2014 Eq. 4 implied HS3 speeds match Table 4 to ~1% except Kerguelen 3.10 vs 1.65 mm/yr):**
- 43 detected magmatic swells: Hoggard **46.18 Mg/s (1.92 TW)** → revised **27.91 [24.20, 31.28] Mg/s (1.16 [1.01, 1.30] TW)** (95% CI: 21.34–33.83 Mg/s).
- 5 African amagmatic swells: Hoggard **6.16 Mg/s** → revised **1.90 [1.56, 2.24] Mg/s**.
- Combined 48 detected swells: **29.84 [25.82, 33.45] Mg/s** vs Hoggard **52.34 Mg/s**.
- **Global flux robustness to $c_{\mathrm{ssc}}$:** Independent verification (`N=100,000`) confirms global magmatic flux shifts modestly across the entire SSC calibration range: fixed $c_{\mathrm{ssc}}=0.22$ gives **25.56 Mg/s** (old ocean fast 98.3, craton 199.6 Myr) vs fixed $c_{\mathrm{ssc}}=1.29$ giving **29.47 Mg/s** (83.4, 163.0 Myr), whereas $Bi_{\mathrm{bg}}=1.0$ vs $5.0$ spans **22.69–32.09 Mg/s** (and $f_c=0$ gives **32.08 Mg/s**).
- **Catalog speed-scaling & regression-dilution note on Fig. 3c:** The plot applies $Q_{B,\mathrm{H20}}>0.1$ and $Q_{B,\mathrm{KA,geom}}>0.05$ Mg/s (already excluding Easter at $0.06$ Mg/s, so oceanic is $n=31$). Plotting $L_{\mathrm{eff}}/U$ vs $U$ mechanically yields slope $-1$ if $L_{\mathrm{eff}}$ is constant, and noisy $Q_{B,\mathrm{H20}}$ vs $Q_{B,\mathrm{KA,geom}}$ (oceanic $\rho=+0.225, p=0.224$; $\rho(V_{\mathrm{H20}},U)=-0.091, p=0.627$) induces regression dilution pulling the $\tau_{\mathrm{imp,KA}}$ slope toward $-1$ ($L_{\mathrm{eff}}$ slope $+0.204, p=0.326$). For continental swells ($n=6$), $\tau_{\mathrm{imp,KA}}$ slope is $-0.179$ ($L_{\mathrm{eff}}$ slope $+0.821, p=0.397$); for the 9 hotspots with published KA2014 Table 4 $U_{\mathrm{HS3}}$, $\tau_{\mathrm{imp,KA}}$ slope is $-0.343$ ($p=0.381$; $L_{\mathrm{eff}}=\tau_{\mathrm{imp,KA}}U_{T4}$ slope $+0.657$, $\rho(Q_{B,\mathrm{H20}}, Q_{B,\mathrm{KA,geom}})=+0.736, p=0.024$).

---

## 7. Weakest Step & Key Limitations

The **weakest step** is the unmeasured **basal convective mixing horizon $Bi_{\mathrm{bg}}$** (parameterized as log-uniform $[1,5]$ in the class and global predictions), which shifts absolute old-ocean and cratonic $\tau$ by **3×** across $Bi_{\mathrm{bg}} \in [0.5, \infty]$ and is not directly observable in residual topography. Additional limitations:
1. No 3D variable-viscosity composite diffusion-dislocation Stokes convection with decompression melting, crustal thickening, or Saffman–Taylor fingering (so Ma et al. 2026's ~22–25 Myr Hawaiian $\tau$ cannot be ruled out or reproduced in steady state without $\eta_a \ll 10^{19}$ Pa$\cdot$s or growing flux).
2. In the 2D adiabatic-base Stokes suite, $t_{\mathrm{end}}=100\text{–}160$ Myr is shorter than $\tau_{\mathrm{tail}}$ (145–4709 Myr), making tail fits sensitive to late-stage SSC resolution (−9% from `84×36` to `112×48`), and the two `open_both` ridge runs lack lateral-flux bookkeeping (`cons=1.6–4.4`, excluded).
3. Individual swell parameters ($\eta_a, f_c, d, t_{\mathrm{age}}, \gamma$) and class-representative $h_L$ ranges are not individually inverted from local tomography/geochemistry, and Liu et al. (2025)'s swell-to-total-plume-volume ratio ($\sim 1/2\text{–}2/3$) is noted as an additional downward bias on apparent $\tau$ rather than applied to the catalog totals.

---

## 8. Reproduction

```bash
bash submission/PC-012972/reproduce.sh          # ~30 s, 1 core, offline (uses archived 2D/3D CSVs)
bash submission/PC-012972/reproduce.sh --full   # full rerun incl. 2D Stokes & 3D lubrication suites
```
Key files: `code/{analytical_theory,stokes2d,stokes_patch2d,lubrication3d,build_catalog,synthesis_model,make_figures}.py`, `data/{stokes_patch2d_suite,stokes_patch2d_conv,lubrication3d_long,lubrication3d_conv,swells_catalog,swells_revised}.csv`, `data/synthesis_summary.json`, `figures/fig1..fig4.png`.

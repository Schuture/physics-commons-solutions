# PC-012972: Buoyancy Decay Times of Mantle-Plume Swells

## 1. Executive Summary

Hoggard, Parnell-Turner & White (2020, *EPSL* 542, 116317) infer plume buoyancy flux $Q_B = (\rho_a - \rho_i) V / \tau$ across 53 swells using a single calibrated decay timescale $\tau = 45$ Myr (from Iceland: 45 Myr; Hawaii: 43 Myr). Combining exact residence-time theory (including exact 1D Robin finite-age PDE verification), 38 variable-viscosity 2D thermochemical Stokes plume-patch decay simulations plus a 16-run basal-boundary-condition test suite, 24 zero-exit 3D thin-layer viscous gravity-current simulations (12 under each of two vertical SSC closures, plus 4-level convergence tests for both solvers), and per-swell comparison against independent flux estimates — using a **single consistent ambient-viscosity Rayleigh-number definition** $Ra_d = \rho_a g \alpha \Delta T d^3 / (\kappa \eta_a)$, **consistent plume-age treatment** across every classified swell, and explicit evaluation across five structural small-scale convection (SSC) mappings — we find:

1. **A single value $\tau \approx 45$ Myr is NOT appropriate across all mantle-plume swells, but the class-by-class pass/fail map depends strongly on plume age $t_{\mathrm{age}}$ as well as lid thickness, basal mixing, and viscosity.**
   - **In consistent quasi-steady state ($t_{\mathrm{age}} = \infty$, applied uniformly to all 12 swell classes)**, conditional on $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s and basal convective mixing $Bi_{\mathrm{bg}} \in [1, 5]$, predicted class medians span a **~4–5× range** under every SSC-mapping assumption tested: **51.0–206.8 Myr** (`mult_Bi`: $Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$), **34.6–177.3 Myr** (`div_tau`: $\tau_{\mathrm{Robin}} / E_{\mathrm{ssc}}$), **44.0–209.3 Myr** (`parallel_top`: $1/\tau_{\mathrm{Robin}} + (E_{\mathrm{ssc}} - 1)/\tau_{\mathrm{Neu}}$), **54.4–215.3 Myr** (`add_Bi`: $Bi_{\mathrm{bg}} + E_{\mathrm{ssc}} - 1$), and **59.9–228.2 Myr** (`no_ssc`: $E_{\mathrm{ssc}} = 1$). Purely conductive cooling without a basal sink gives $>400$–$1200$ Myr beneath thick old oceanic or cratonic lids.
   - **Consistent steady-state 45 Myr verdicts (12 classes, $t_{\mathrm{age}} = \infty$):**
     - **Holds across all five mappings** (45 Myr inside 68% CI): **only** on-ridge thermal (**51.0 [35.2, 69.6]** `mult_Bi` / **34.6 [23.2, 50.3]** `div_tau` / **44.0 [31.3, 60.4]** `parallel_top` Myr) and near-ridge thermal (**57.0 [40.6, 78.1]** / **46.1 [31.2, 67.9]** / **53.6 [38.5, 74.0] Myr**).
     - **Mapping-sensitive intermediate classes:** on-ridge compositional (+20–45% depletion) **fails above 45 Myr** under `mult_Bi` (**74.3 [58.7, 91.4]**, 95% `[46.9, 107.2]` Myr), `add_Bi` (**76.3**), and `no_ssc` (**79.6**) but is **marginal** under `div_tau` (**64.9 [51.0, 81.6]**, 95% `[40.1, 96.8]` Myr) and `parallel_top` (**70.3**, 95% `[44.9, 102.2]` Myr); young oceanic plates <20 Myr are **marginal** under `mult_Bi` (**67.2 [51.6, 85.8]**), `parallel_top` (**63.9**), `add_Bi` (**69.4**), and `no_ssc` (**72.6**) but **hold** under `div_tau` (**56.9 [42.1, 76.7] Myr**).
     - **Fails above 45 Myr across all five mappings** (45 Myr below 2.5th percentile in every mapping): **all eight** old-oceanic and continental/cratonic classes, **including weak/fast Louisville-like swells** (**72.4 [58.0, 91.5]** `mult_Bi` / **72.1 [57.7, 91.3]** `div_tau`, 95% `[48.0, 110.3]` Myr — consistent with the steady-state catalog value of **84.6–88.8 Myr** for Louisville; weak Louisville-like swells only drop to ~48 Myr when truncated at a 75 Myr finite age), old oceanic >50 Myr fast (**104.2 / 96.2 Myr**) and slow (**143.9 / 115.3 Myr**), old-ocean thermal-only (**103.6 / 95.0 Myr**), old-ocean compositional ($f_c = 0.50$: **128.0 / 123.8 Myr**; pure: **148.3 / 147.9 Myr**), continental mobile-belt magmatic (**136.8 / 117.5 Myr**), and cratonic/amagmatic African domes (**206.8 / 177.3 Myr**).
   - **Strong dependence of 45 Myr verdicts on uniform finite plume age $t_{\mathrm{age}}$ (constant flux $\gamma = 0$; §6.2, Fig. 5a–b):** Because $\tau_{\mathrm{app}}(t_{\mathrm{age}}) \le t_{\mathrm{age}}$ under constant flux, finite age compresses long-$\tau_\infty$ classes toward $t_{\mathrm{age}}$ while shortening thin-lid classes below 45 Myr (confirmed directly without single-exponential approximations by 16 3D lubrication runs and open-asthenosphere 2D Stokes Robin-sponge runs, where all 7 intraplate 3D classes compress to **33.8–39.0 Myr** at 50 Myr and **41.5–50.5 Myr** at 70 Myr before diverging to **51.6–58.5 Myr** for fast ocean vs **92.5–107.8 Myr** for slow/continental/cratonic swells at 150–200 Myr):
     - At **$t_{\mathrm{age}} = 150$ Myr**, all eight old-oceanic/continental/cratonic classes (including weak/fast at 64.6–64.8 Myr) still fail above 45 Myr across all five mappings.
     - At **$t_{\mathrm{age}} = 100$ Myr**, six of the eight thick-lid classes (fast/slow old ocean, comp50, pure comp, cont. mobile, craton: **65.9–98.3 Myr**) still fail above 45 Myr in all five mappings, while weak/fast shifts to **marginal** (**56.1–56.3 Myr**).
     - At **$t_{\mathrm{age}} = 70$ Myr**, weak/fast (**46.1–46.2 Myr**), young ocean, and on-ridge compositional **hold** in all five mappings; fast/slow old ocean (**52.2–58.6 Myr**) and continental mobile (**53.6–57.0 Myr**) fail above 45 Myr in 4/5 mappings (marginal under `div_tau`), cratonic (**57.8–60.3 Myr**) and compositional old-ocean classes remain `F+` in all five, while on-ridge thermal drops to **30.0–41.3 Myr** (failing *below* 45 Myr under `div_tau`). For **Hawaii with constant flux and $t_{\mathrm{age}} = 70$ Myr**, thermal $\tau_{\mathrm{app}}$ drops from **90.9–109.8 Myr** (steady) to **48.9–51.8 Myr** (`mult_Bi` **50.7 [47.0, 54.1]**, `div_tau` **48.9 [42.8, 53.4]** Myr; 3D lubrication: **56.9 / 56.4 → 47.2 / 46.9 Myr**) **without any flux growth** — accounting for ~80–85% of the gap to Hoggard's 43 Myr calibration.
     - At **$t_{\mathrm{age}} = 50$ Myr**, the verdict map **inverts**: slow old-ocean (**41.4–44.0 Myr**), continental mobile (**41.1–43.1 Myr**), cratonic (**43.6–44.9 Myr**), and 50%-compositional (**44.4–45.1 Myr**) swells compress into ~41–45 Myr (marginal or holding; fast old-ocean drops to **40.3–41.5 Myr**, failing slightly below 45 Myr), whereas on-ridge, near-ridge, young ocean, and weak/fast swells all **fail below 45 Myr** (**26.5–38.3 Myr** across all five mappings). At **$t_{\mathrm{age}} = 30$ Myr**, all 12 classes fail below 45 Myr (**20.1–29.8 Myr**).
2. **Exact separation of three conflated timescales explains the literature spread, and direct 2D Stokes tests show that mapping $E_{\mathrm{ssc}}$ onto $Bi_{\mathrm{bg}}$ is an assumption rather than a Stokes calibration (§3, §4.1).**
   - *Transient insulating-base tail-slope time* $\tau_{\mathrm{tail}}$ (pre-asymptotic exponential fit to the final 30% of 100–160 Myr 2D Stokes runs with zero basal heat flux at $H = 400$ km; **not** the asymptotic mode-1 time $4H^2/(\pi^2\kappa) = 2055$ Myr): **552 Myr** purely conductive ($h_L = 95$, $d = 70$ km), dropping **3.82×** to **144.5 Myr** under vigorous SSC ($Ra_d(\eta_a) = 1.72\times 10^4$, $\eta_a = 3\times 10^{18}$ Pa$\cdot$s), fitted by $E_{\mathrm{ssc}}(Ra_d) = 1 + 1.29\,(Ra_d/1688.1 - 1)_+^{1/3}$ ($R^2 = 0.993$). Because basal heat flux is identically zero (`f_surf = 1, f_bot = 0`), this speedup comes from SSC lid erosion boosting top heat flux ~4×. Direct analytical ($Bi_{\mathrm{bg}} = 0$ and 2-layer lid/plume) and 16-run 2D Stokes basal-BC tests (§4.1) confirm that multiplying $Bi_{\mathrm{bg}}$ by $E_{\mathrm{ssc}}$ cannot be justified as a Stokes calibration; all five SSC mappings are therefore treated explicitly as structural assumptions.
   - *Swell-layer steady-state residence time* $\tau_{\mathrm{sw}}$ ($Bi_{\mathrm{bg}} \in [1, 5]$) vs *apparent finite-age / growing-flux / filtered calibration time* $\tau_{\mathrm{app}}$: at Hawaii, constant-flux finite age ($t_{\mathrm{age}} = 70$ Myr) gives **48.9–51.8 Myr** (and 85 Myr gives **55.2–59.2 Myr**), 2–3× flux growth over 70 Myr gives **38.5–40.1 Myr** (3D lubrication: **33.2 / 33.1 Myr**), and low-viscosity SSC ($\eta_a \in [2, 6]\times 10^{18}$ Pa$\cdot$s) gives **61.6 Myr** (`mult_Bi`) or **33.7 Myr** (`div_tau`) in steady state and **41.9 / 29.4 Myr** at $t_{\mathrm{age}} = 70$ Myr.
3. **Per-swell validation against independent flux estimates & withdrawal of the revised global flux total (§6.5, Fig. 5c–d):**
   - Comparing our steady-state catalog ($\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, $Bi_{\mathrm{bg}} \in [1, 5]$, $f_{\mathrm{vis}} = 1$) swell by swell against independent estimates reveals a systematic plate-speed-dependent underprediction (**Spearman $\rho = -0.582, p = 0.037$** under `mult_Bi`, $-0.549, p = 0.052$ under `div_tau` for $Q_{B,\mathrm{steady}}/Q_{B,\mathrm{ref}}$ vs $U$ across all 13 benchmark hotspots; fast oceanic plates $U \ge 40$ mm/yr median ratio **0.26–0.31** vs slow/ridge oceanic **0.62–0.74**): **Hawaii** gives **0.88–1.18 Mg/s** across the five mappings (`mult_Bi` **0.98 [0.79, 1.22]**, `div_tau` **1.18 [0.87, 1.64]**, `parallel_top` **1.01**, `add_Bi` **0.94**, `no_ssc` **0.88 Mg/s**), which is **2.5–3.3× below** Ribe & Christensen (1999)'s 3D thermal flux (**2.9 [2.2–3.5] Mg/s**, used by Hoggard et al. 2020), **3.4–4.5× below** Ballmer et al. (2011) (**~4.0 Mg/s**), and **3.6–6.4× below** Ma et al. (2026)'s 3D composite-rheology estimate (**>4.2 Mg/s; 5.1–5.6 Mg/s**), as well as King & Adam (2014) (**4.66–4.90 Mg/s**) and Sleep (1990) (**8.7 Mg/s**). Samoa (**0.73–0.94** vs 1.6–2.56), Tahiti (**0.65–0.78** vs 1.79–3.3), Louisville (**0.10** vs 0.60–0.9), and Bermuda (**0.15–0.16** vs 0.66–1.1) are likewise 2–9× below cross-sectional estimates, and Iceland under `mult_Bi`/`add_Bi`/`no_ssc` (**2.19–2.52** vs 4.0 ± 0.5 Mg/s from V-shaped ridges; `div_tau` **3.42 [2.57, 4.78]**). By contrast, Galápagos (**1.19–1.64** vs Ito et al. 1997 ~2.0), Azores (**0.65–0.80** vs 0.85–1.1), Afar (**1.07–1.74** vs 1.11–2.14), and Yellowstone (**0.43–0.54** vs Smith et al. 2009 0.25 and KA2014 0.49) align much more closely. In an apples-to-apples Hawaii mechanism matrix (§6.5), constant-flux finite age ($t_{\mathrm{age}} = 70$ Myr) alone reproduces Ribe & Christensen (1999) (**2.47–2.56 Mg/s**, $P_{\mathrm{RC}} = 0.96\text{–}0.98$, $P_{\mathrm{Ma}} = 0.00$), whereas reaching Ma et al. (2026) (>4.2; 5.1–5.6 Mg/s) requires combining mechanisms such as low-$\eta$ SSC + observable-volume filtering $f_{\mathrm{vis}} = 0.60$ (**5.50 [3.84, 7.48] Mg/s** under `div_tau`, $P_{\mathrm{Ma}} = 0.77$).
   - **Accordingly, we withdraw the previously reported downward revision of the global plume flux (46.18 → 23.2–29.1 Mg/s for 43 magmatic swells; 6.16 → 1.50–1.91 Mg/s for 5 African domes).** Diagnostic sensitivity runs (§6.5, Fig. 5d) show that changing unconstrained catalog assumptions swings the 43-swell magmatic sum across **23.2–58.2 Mg/s** (and 5 African domes across **1.50–6.56 Mg/s**), bracketing Hoggard et al. (2020)'s 46.18 / 6.16 Mg/s on both sides: steady state (**23.24–29.11 Mg/s**), uniform $t_{\mathrm{age}} = 100$ Myr (**34.89–38.21**), $t_{\mathrm{age}} = 70$ Myr (**43.43–46.70**, Hawaii 2.24–2.36, Iceland 4.00–4.80), $t_{\mathrm{age}} = 50$ Myr (**55.01–58.21**, Hawaii 2.95–3.06), steady low-$\eta$ (`[2, 6]e18` `div_tau`: **46.75 [35.74, 58.37]**), and steady observable-volume fraction $f_{\mathrm{vis}} = 0.60$ (**41.51–48.51 Mg/s**). Revising the global plume flux total requires swell-by-swell observational constraints on $(t_{\mathrm{age}}, \gamma, \eta_a, Bi_{\mathrm{bg}}, f_{\mathrm{vis}})$ that are not yet available.
4. **Catalog speed-scaling test & regression-dilution caveat:** Restricting to swells with $Q_{B,\mathrm{H20}}>0.1$ and $Q_{B,\mathrm{KA,geom}}>0.05$ Mg/s (excluding Easter, $0.06$ Mg/s), across 31 oceanic swells the ratio $\tau_{\mathrm{imp,KA}} \equiv 45\,(Q_{B,\mathrm{H20}}/Q_{B,\mathrm{KA,geom}}) = L_{\mathrm{eff}}/U$ drops sharply with implied HS3 plate speed $U$ (log-log slope **−0.796**, Spearman $\rho = -0.624$, $p = 1.8\times 10^{-4}$; median **34.0 Myr** for $U \ge 40$ mm/yr vs **133.4 Myr** for $U < 20$ mm/yr; equivalent $L_{\mathrm{eff}}(U)$ slope **$+0.204$**, $\rho=+0.182$, $p=0.326$). This rejects a noiseless constant-$\tau$, constant-Couette-$\beta$ hypothesis (slope 0.0), **however** measurement noise between $Q_{B,\mathrm{H20}}$ and $Q_{B,\mathrm{KA,geom}}$ (oceanic $\rho=+0.225$, $p=0.224$; $\rho(V_{\mathrm{H20}}, U)=-0.091$, $p=0.627$) induces regression dilution pulling the $\tau_{\mathrm{imp,KA}}$ slope toward $-1$ and $L_{\mathrm{eff}}$ toward $0$. On the cleaner subsets — continental ($n=6$: $\tau_{\mathrm{imp,KA}}$ slope $-0.179$, $L_{\mathrm{eff}}$ slope $+0.821$, $p=0.397$) and KA2014 Table 4 exact $U_{\mathrm{HS3}}$ ($n=9$: $\tau_{\mathrm{imp,KA}}$ slope $-0.343$, $p=0.381$; $L_{\mathrm{eff}} = \tau_{\mathrm{imp,KA}} U_{T4}$ slope $+0.657$, $\rho(Q_{B,\mathrm{H20}}, Q_{B,\mathrm{KA,geom}})=+0.736$, $p=0.024$) — the negative slope weakens and is statistically insignificant.

---

## 2. Literature Check & Source Access

Opened **full text**:
- Hoggard, M. J., Parnell-Turner, R., & White, N. (2020), *Hotspots and mantle plumes revisited: Towards reconciling the mantle heat transfer discrepancy*, *Earth Planet. Sci. Lett.* 542, 116317 (EarthArXiv preprint `https://eartharxiv.org/repository/object/202/download/402/`, incl. Table 2 and Supporting Information Figs. S1–S2; quotes Iceland VSR flux $4.0 \pm 0.5$ Mg/s and Hawaii numerical thermal flux $2.9 \pm 0.6$ Mg/s).
- King, S. D., & Adam, C. (2014), *Hotspot swells revisited*, *Phys. Earth Planet. Inter.* 235, 66–83 (Virginia Tech repository PDF, incl. Tables 1–4).
- Liu, L., Morgan, J. P., Xu, Y.-G., Long, S.-M., De Montserrat Navarro, A., & Morgan, W. J. (2025), *Revisiting the scale of mantle plume–induced hot spot swells*, *Sci. Adv.* 11(46), eady1276 (PMC12617514). Notes young-plate (<20 Myr) BLL redistribution makes swells broader/lower and swell-supported material represents ~1/2–2/3 of upper-mantle plume volume in 2D models.
- Huppert, K. L., Perron, J. T., & Royden, L. H. (2020), *Hotspot swells and the lifespan of volcanic ocean islands*, *Sci. Adv.* 6, eaaw6906 (PMC6938699; does not derive $\tau$).
- Pang, F., & Liao, J. (2023), *Plume–ridge interactions: ridgeward versus plate-drag plume flow*, *Solid Earth* 14, 353–368 (full PDF; regime boundary for ridgeward vs plate-drag flow).

Additional independent flux constraints verified from published abstracts/summaries/compilations:
- Ribe, N. M., & Christensen, U. R. (1999), *The dynamical origin of Hawaiian volcanism*, *EPSL* 171, 517–531 (3D variable-viscosity convection with melting: Hawaii thermal buoyancy flux **2.2–3.5 Mg/s**, centered at **~2.9 Mg/s** as cited in Hoggard et al. 2020).
- Ballmer, M. D., Ito, G., van Hunen, J., & Tackley, P. J. (2011), *Spatial and temporal variability in Hawaiian hotspot volcanism induced by small-scale convection*, *Nature Geoscience* 4, 471–474 (3D melting/SSC models of Hawaii with buoyancy flux **~4.0 Mg/s**).
- Ma, Z., Ballmer, M., & Manjón-Cabeza Córdoba, A. (2026), *Scaling the Swell: Plume–Lithosphere Interaction and Its Signal in Dynamic Seafloor Topography*, *JGR: Solid Earth* 131, `10.1029/2026JB034683` (abstract/metadata only; 3D composite diffusion-dislocation creep; reports Hawaii surface buoyancy flux **>4.2 Mg/s**, specifically **5.1–5.6 Mg/s**; omits compositional buoyancy and does not establish $\tau$; pairing Hoggard's $V = 1.79\times 10^6$ km$^3$ with 5.1–5.6 Mg/s gives $\tau \approx 22\text{–}25$ Myr).
- Ito, G., Lin, J., & Gable, C. (1997), *Interaction of mantle plumes and migrating mid-ocean ridges: Implications for the Galapagos plume-ridge system*, *JGR* 102, 15403–15417 (3D variable-viscosity plume-ridge model: Galápagos buoyancy flux **~2.0 Mg/s**).
- Smith, R. B., et al. (2009), *Geodynamics of the Yellowstone hotspot and mantle plume: Seismic and GPS imaging, kinematics, and mantle flow*, *J. Volcanol. Geotherm. Res.* 188, 26–56 (seismic/GPS/geodynamic model: Yellowstone buoyancy flux **0.25 Mg/s**).
- Poore, H. R., White, N. J., & Jones, S. M. (2009), *A Neogene chronology of Iceland plume activity from V-shaped ridges*, *EPSL* 283, 1–13; Parnell-Turner, R., et al. (2014), *Nat. Geosci.* 7, 914–919; Sleep, N. H. (1990), *JGR* 95, 6715–6736 (also tabulated in Hoggard et al. 2020 Table 2).
- Zhang, R.-M., et al. (2025), *JGR: Solid Earth* 130, `10.1029/2025JB031510`; Crosby, A. G., & McKenzie, D. (2009), *GJI* 178, 1198–1219; Louisville (`10.1029/2022GC010568`), continental heat-flux lag (`10.1029/2022GL098003`), Bermuda underplating (`10.1029/2025GL118279`).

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

**Compositional buoyancy, finite age & transient flux bias:** Thermal and compositional (melt-depleted, $\kappa_C \approx 0$) reservoirs add linearly: $\tau_{\mathrm{eff}} = (1 - f_c)\tau_T + f_c \tau_C$, where $\tau_C = \min(t_{\mathrm{age}}, t_{\mathrm{sub}}, \tau_{\mathrm{mix}})$. Under exponential growth $Q_B(t) = Q_0 e^{\gamma(t - t_0)}$ over duration $t_{\mathrm{age}}$ with single-exponential survival $f(t) \approx e^{-t/\tau_0}$,
$$\tau_{\mathrm{app}}(\gamma, t_{\mathrm{age}}) = \frac{1 - e^{-(\gamma + 1/\tau_0)t_{\mathrm{age}}}}{\gamma + 1/\tau_0} \xrightarrow{\gamma = 0} \tau_0\!\left(1 - e^{-t_{\mathrm{age}}/\tau_0}\right) \le \min(\tau_0, t_{\mathrm{age}}).$$
Notice two direct consequences:
1. Even at **constant flux** ($\gamma = 0$), finite plume age $t_{\mathrm{age}}$ imposes an absolute upper bound $\tau_{\mathrm{app}} \le t_{\mathrm{age}}$. For $\tau_0 = 100$ Myr, $t_{\mathrm{age}} = 70$ Myr already yields $\tau_{\mathrm{app}} = 50.3$ Myr without any flux growth; at $t_{\mathrm{age}} = 50$ Myr, every class with $\tau_0 \in [90, 230]$ Myr compresses into $38.4\text{–}44.9$ Myr.
2. **Exact 1D Robin PDE finite-age check (`exact_robin_tau_finite` in `code/analytical_theory.py`):** Comparing the exact Crank-Nicolson 1D Robin PDE integral $\int_0^{t_{\mathrm{age}}} f_{\mathrm{Robin}}(s)\,ds$ ($n_z = 200$, $\Delta t = 0.05$ Myr) against the single-exponential formula $\tau_0(1 - e^{-t_{\mathrm{age}}/\tau_0})$ shows agreement within **0.2–3.1%** for on-ridge ($h_L=15, d=85, Bi=2$) and old-oceanic ($h_L=95, d=60, Bi=1\text{–}2$) swells across $t_{\mathrm{age}} = 50\text{–}150$ Myr, and within **+5.4% to +9.6%** for old ocean at $Bi = 5$ (exact **42.1 Myr** vs exp **45.9 Myr** at $t_{\mathrm{age}}=70$ Myr). For thick cratons ($h_L=180, d=70$), early-time basal diffusion out of $z = h_L + d$ is faster than the long-time fundamental mode, so the exact PDE gives **6.5–11.1% lower** finite-age $\tau$ at $Bi = 2$ (exact **41.0 Myr** vs exp **44.7 Myr** at $t_{\mathrm{age}}=50$ Myr) and **13.5–20.8% lower** at $Bi = 5$ (exact **36.5** vs exp **42.9 Myr** at $t_{\mathrm{age}}=50$ Myr). Thus the single-exponential approximation used in §6 is slightly conservative: exact 1D Robin conduction compresses finite-age thick-lid swells even slightly further downward.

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

**Insulating-base SSC speedup fit (Fig. 1c):** Fitting $E_{\mathrm{ssc}}(Ra_d) = \tau_{\mathrm{cond}}/\tau_{\mathrm{tail}} = 1 + a \max(Ra_d / Ra_c - 1, 0)^{1/3}$ across the 7-point viscosity sweep ($Ra_d = 52\text{–}17,228$, transient final-30% tail windows; `p_eta_5e18` uses $t_{\mathrm{end}}=120$ Myr and `p_eta_3e18` uses $100$ Myr while the other 5 use $160$ Myr) yields **$Ra_c = 1688.1$, $a = 1.290$, $R^2 = 0.993$, RMSE $= 0.089$**. Restricting to the 5 identical $t_{\mathrm{end}}=160$ Myr runs yields $Ra_c=1669.4$, $a=1.135$. Note that for insulating $H=400$ km, $\tau_{\mathrm{tail}}=552$ Myr is a *pre-asymptotic* `[112, 160]` Myr slope (the asymptotic fundamental mode is $4H^2/(\pi^2\kappa)=2055$ Myr; likewise `p_hL_220_eta1e21` at $H=500$ km gives transient `4709` Myr vs mode-1 `3211` Myr).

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

*\*Values in parentheses for `H400_Dir` give cumulative boundary buoyancy losses normalized by $B_0$ (`loss_surf_B0 / loss_bot_B0`). Surface cooling accelerates with SSC (`+0.207` → `+0.422`), while basal heat loss turns strongly negative (`+0.008` → `−1.756`) as the isothermal $z = 400$ km floor reheats sunken cold drips, causing box-integrated buoyancy $f_{\mathrm{end}}$ to grow above 1.*

**Conclusions from this direct test:**
1. At $Bi_{\mathrm{bg}} = 0$, `mult_Bi` yields **405.5 Myr** at every viscosity ($1.00\times$), contradicting both the $H = 400$ km insulating suite ($552 \to 144.5$ Myr, $3.82\times$) and the confined $H = 165$ km insulating runs ($407.7 \to 325.9$ Myr, $1.25\times$; finer `112×48` grid: $307.2$ Myr, $1.33\times$).
2. In the confined $H = 165$ km runs with a basal sink ($Bi = 2, \infty$), lowering viscosity produces the **opposite sign** to `mult_Bi`: buoyant plume fluid rises away from the stably stratified basal sink and ponds beneath the lid, reducing `f_bot` from **0.68 → 0.40** (`Bi=2`; `112×48`: `0.30`) and **0.80 → 0.49** (`Bi=inf`) and lengthening $\tau_{\mathrm{extrap}}$ ($127.1 \to 167.3$ and $68.3 \to 135.1$ Myr).
3. In open-asthenosphere $H = 400$ km boxes with an isothermal or finite-Robin floor, sunken cold drips are reheated ($f_{\mathrm{end}} = 1.13\text{–}2.33$). An open-asthenosphere Robin-equivalent deep-mantle damping sponge (`code/stokes_sponge_test.py`, `data/stokes_patch2d_sponge_test.csv`, `cons_err` $\le 8.9\times 10^{-13}$) with matched background SSC in both $T_p$ and $T_{\mathrm{ref}}$ reproduces $\tau_{\mathrm{above}} = 130.3$ Myr (exact 125.1) at $\eta_a = 10^{21}$, drops under full matched SSC to **$\tau_{\mathrm{above}} = 70.6$ Myr** ($\tau_{\mathrm{tot}} = 99.9$ Myr, bracketed between `mult_Bi` 90.9 and `div_tau` 47.4 Myr) at $\eta_a = 10^{19}$, and drops to **$\tau_{\mathrm{tot}} = 43.7$ Myr** (close to `div_tau`'s 33.8 Myr) at $\eta_a = 3\times 10^{18}$.

**Therefore, using $E_{\mathrm{ssc}} = \tau_{\mathrm{cond}} / \tau_{\mathrm{tail}}$ to multiply $Bi_{\mathrm{bg}}$ cannot be justified as a Stokes calibration.** In §6, all five mappings of $E_{\mathrm{ssc}}(Ra_d)$ onto the 1D Robin residence time are treated explicitly as **structural modeling assumptions**.

**Physical findings & transparently flagged edge cases from the 38-run suite:**
- **Lid-stiffness requirement:** Isoviscous (`p_rheo_iso_1e19`, `f_end = -66.3`) and soft-lid (`p_rheo_bT12_1e19`, `f_end = -0.47`) runs founder the cold oceanic lid, confirming a high-viscosity mechanical lid ($b_T \ge 20$, $\eta_{\max}/\eta_a \ge 10^4$) is needed to preserve a swell.
- **Plate-speed invariance in 2D vertical cooling:** At fixed $d_0=70$ km, $\eta_a=10^{19}$, changing $U$ from $1.5$ to $12.0$ cm/yr shifts $\tau_{\mathrm{int}}$ by $<0.1\%$ ($132.3\text{–}132.4$ Myr) and $\tau_{\mathrm{tail}}$ by $<7\%$ ($222.5\text{–}237.0$ Myr). Plate speed controls $\tau$ predominantly in 3D via horizontal spreading thickness $d$ and Poiseuille/Couette transport $\beta$.
- **Compositional buoyancy:** `f_end` grows linearly with $f_c$ from `0.648` ($f_c=0$) to `0.915` ($f_c=1.0$), and $\tau_{\mathrm{tail}}(f_c=0.25) = 301.7$ Myr matches $\tau_{\mathrm{tail}}(0)/(1-0.25) = 300.2$ Myr to 0.5%. *Flag:* `p_fc100_eta1e19` loses 8.5% over 150 Myr solely from numerical TVD diffusion of $C$ against $C_{\mathrm{top}}=0$, so $\tau_C \ge 741$ Myr is a numerical lower bound.
- **Flagged excluded runs:** `p_ridge_vs1p6_eta1e19` (`cons = 4.4`) and `p_ridge_vs10_eta1e19` (`cons = 1.6`) are open-boundary (`open_both`) runs whose lateral outflow was not added to `cum_surf + cum_bot`; they are excluded from all fits.
- **Dynamic rejuvenation in $\tau_K$:** For `p_hL_220_eta1e19`, $\tau_K = 306.3$ Myr exceeds $t_{\mathrm{end}} = 160$ Myr because SSC lifts hot plume rock to shallower depths where the Parsons–Daly kernel $K(z)=(1+kz)e^{-kz}$ ($\lambda=1500$ km) gives greater topographic support.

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

$\tau_{\mathrm{int}}$ converges to **0.3%** between `84×36` and `112×48`, agrees identically with `n_sub=1`, and shifts by $\le 0.2\%$ under halved `dt`, $L_x = 4000$ km, and $H = 600$ km. $\tau_{\mathrm{tail}}$ shifts −9.2% from `84×36` to `112×48` as finer grids resolve thinner SSC drips (~10–15% discretization uncertainty, propagated via wide $c_{\mathrm{ssc}} \in [0.22, 1.42]$ and $Ra_c \in [1182, 2363]$ priors).

---

## 5. 3D Thin-Layer Viscous Gravity-Current Simulations (`code/lubrication3d.py`)

To test the **3D-to-1D geometric and advective reduction** (radial/ribbon horizontal spreading, sloping LAB upslope flow, Couette–Poiseuille velocity ratios $\beta = \bar{u}_p / U$, finite age, and transient flux growth), we solve the exact 2-layer lubrication equation ($c_U = (b + \tfrac{1}{2}mh)/(b+mh)$, $c_P = (mh + 4b)/[12(mh+b)]$, $m = \eta_a/\eta_p = 5$ using hot plume channel viscosity $\eta_p = 0.2\eta_a$, $b = H_c - h$) coupled to a resolved 1D vertical column thermal solver. The column SSC parameterization uses the **same ambient-viscosity Rayleigh number** $Ra_h(\eta_a) = \rho_a g \alpha \Delta T_{\mathrm{loc}} h^3 / (\kappa \eta_a)$ with $Bi_{\mathrm{bg}} = 1.5$, $Ra_c = 1688.1$, and $c_{\mathrm{ssc}} = 1.290$, and is run under **both** assumed vertical closures: `mult_Bi` (`data/lubrication3d_long.csv`) and `div_tau` (`data/lubrication3d_long_divtau.csv`). These 3D runs test how well the 1D analytical reduction captures 3D horizontal spreading and advection under a prescribed vertical SSC closure; they do not independently validate the vertical SSC closure itself.

**Benchmarks:**
- Huppert (1982) axisymmetric constant-flux viscous gravity current: similarity ODE gives $\xi_0 = 0.71502$ ($I = \mathrm{flux}(0) = 0.38932$), 2D FV quarter-domain ($80^2$) gives $R(20\,\mathrm{Myr}) = 902.0$ km vs exact $898.7$ km (**+0.4%**).
- Exact 1D Robin decay time: $h_L=10, d=80$: −0.17%; $h_L=95, d=60$: +0.68%; $h_L=200, d=80$: +0.55%.

**Zero-exit 3D suites (12 cases each in `data/lubrication3d_long.csv` [`mult_Bi`] and `data/lubrication3d_long_divtau.csv` [`div_tau`], $f_{\mathrm{exit}} \le 0.105$, Fig. 2a,c):**

| Case | $t_{\mathrm{end}}$ (Myr) | $\tau_{3D}$ (`mult_Bi`) | $\tau_{\mathrm{ana}}(d_{\mathrm{obs}})$ | Err (`mult_Bi`) | $\tau_{3D}$ (`div_tau`) | $\tau_{\mathrm{ana}}$ (`div_tau`) | $V$ ($10^6$ km$^3$) | $W$ (km) | $\tau_{\mathrm{track}}$ (Myr) | $\beta = \bar{u}_p/U$ | $d_{\mathrm{eff}}$ (km) | $f_{\mathrm{exit}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `hawaii_3d_noSSC_1e20` | 120 | 61.7 | 83.8 | +35.8% | 61.7 | 83.8 | 2.57 | 900 | 46.0 | 0.66 | 66.7 | 0.095 |
| `hawaii_3d_SSC_3e19` | 120 | 56.9 | 76.8 | +35.0% | 56.4 | 77.1 | 2.45 | 1100 | 50.9 | 0.69 | 54.2 | 0.105 |
| `hawaii_3d_SSC_1e19` | 110 | 52.9 | 64.4 | +21.8% | 51.2 | 54.0 | 3.03 | 1700 | 55.7 | 0.70 | 49.6 | 0.090 |
| `hawaii_3d_fc25` | 120 | 59.0 | 84.8 | +43.7% | 58.8 | 84.8 | 2.54 | 1300 | 44.8 | 0.71 | 48.6 | 0.101 |
| `hawaii_3d_const_t70` | 70 | **47.2** | 52.7 | +11.6% | **46.9** | 52.8 | 2.03 | 1100 | 38.8 | 0.71 | 51.5 | 0.010 |
| `hawaii_3d_grow2p5x` | 70 | **33.2** | 35.0 | +5.5% | **33.1** | 35.0 | 1.43 | 1100 | 30.3 | 0.74 | 45.9 | 0.008 |
| `iceland_3d_dT120_3e19` | 130 | 82.3 | 72.0 | −12.5% | 67.2 | 52.2 | 4.72 | 4625 | 172.4 | 1.02 | 95.1 | 0.000 |
| `louisville_3d_3e19` | 120 | 57.5 | 59.1 | +2.7% | 57.5 | 59.1 | 0.66 | 700 | 47.6 | 0.75 | 34.8 | 0.070 |
| `capeverde_3d_3e19` | 150 | 85.2 | 93.9 | +10.2% | 79.7 | 77.7 | 2.44 | 1900 | 127.3 | 0.90 | 75.3 | 0.000 |
| `young_ocean_3d` | 120 | 51.0 | 53.7 | +5.2% | 50.0 | 54.0 | 1.46 | 1100 | 33.3 | 0.70 | 48.2 | 0.049 |
| `cont_150km_3d` | 160 | 89.2 | 108.7 | +21.9% | 86.7 | 109.2 | 1.32 | 1500 | 114.6 | 0.78 | 65.0 | 0.001 |
| `craton_220km_3d` | 160 | 94.0 | 121.2 | +29.0% | 92.3 | 121.6 | 1.39 | 1500 | 114.6 | 0.78 | 64.8 | 0.001 |

With **zero free parameters** adjusted to the 3D runs, the 1D analytical reduction matches all 12 3D cases to **MAPE$(d_{\mathrm{obs}}) = 19.6\%$** (bias **+17.5%**, MAPE$(d_{\mathrm{pred}}) = 29.6\%$) under `mult_Bi`, and **MAPE$(d_{\mathrm{obs}}) = 19.5\%$** (bias **+15.3%**, MAPE$(d_{\mathrm{pred}}) = 25.2\%$) under `div_tau`. Notice how the paired 3D Hawaii runs cleanly separate finite age from flux growth: shortening the constant-flux run from 120 Myr (`hawaii_3d_SSC_3e19`: **56.9 / 56.4 Myr**) to 70 Myr (`hawaii_3d_const_t70`: **47.2 / 46.9 Myr**) already brings $\tau_{3D}$ within ~4 Myr of Hoggard's 43 Myr calibration **without any flux growth**, while 2.5× flux growth over the same 70 Myr (`hawaii_3d_grow2p5x`) lowers $\tau_{3D}$ further to **33.2 / 33.1 Myr**.

**Direct 3D finite-age evolution curves (`code/lubrication3d.py --age-curves`, `data/lubrication3d_age_curves.csv`, 16 runs, Fig. 5b):** To verify the age-dependence curves directly in 3D without any single-exponential approximation, we evolved 8 representative constant-flux 3D swells up to $t_{\mathrm{end}} = 120\text{–}200$ Myr under both `mult_Bi` and `div_tau` (`Bi_bg = 1.5`, $\eta_a = 3\times 10^{19}$ Pa$\cdot$s unless noted):

| 3D constant-flux class (`mult_Bi` / `div_tau`, Myr) | $t=30$ | $t=50$ | $t=70$ | $t=75$ | $t=100$ | $t=150$ | $t=200$ | $f_{\mathrm{exit}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `young_ocean_3d` ($h_L=30$) | 24.0 / 23.8 | 34.2 / 33.8 | 42.1 / 41.5 | 43.6 / 43.0 | 48.8 / 47.9 | 52.7 / 51.6 | — | 0.079 |
| `hawaii_3d_SSC_1e19` ($\eta_a=10^{19}$) | 24.3 / 24.0 | 36.1 / 35.4 | 45.2 / 44.1 | 46.9 / 45.7 | 51.8 / 50.2 | — (53.7/52.0@120) | — | 0.108 |
| `hawaii_3d_SSC_3e19` ($\eta_a=3\times 10^{19}$) | 25.3 / 25.2 | 37.6 / 37.5 | 47.2 / 46.9 | 49.0 / 48.7 | 54.6 / 54.2 | 58.5 / 58.0 | — | 0.154 |
| `louisville_3d_3e19` (weak/fast) | 25.5 / 25.5 | 37.8 / 37.8 | 47.6 / 47.6 | 49.6 / 49.6 | 55.9 / 55.9 | 58.2 / 58.2 | — | 0.116 |
| `iceland_3d_dT120_3e19` (thick slow ridge) | 26.2 / 24.5 | 40.4 / 36.3 | 52.7 / 46.0 | 55.6 / 48.1 | 68.7 / 57.7 | 90.5 / 72.7 | — | 0.000 |
| `capeverde_3d_3e19` (slow old ocean) | 25.1 / 25.0 | 38.0 / 37.5 | 49.4 / 48.4 | 52.1 / 51.0 | 64.8 / 62.2 | 85.2 / 79.7 | **102.1 / 92.5** | 0.001 |
| `cont_150km_3d` (continental, $h_L=150$) | 25.3 / 25.3 | 38.2 / 38.1 | 49.6 / 49.3 | 52.3 / 51.9 | 64.9 / 64.1 | 85.8 / 83.5 | **100.2 / 97.1** | 0.008 |
| `craton_220km_3d` (cratonic, $h_L=220$) | 25.7 / 25.6 | 39.0 / 38.9 | 50.5 / 50.4 | 53.3 / 53.1 | 66.3 / 65.9 | 89.7 / 88.5 | **107.8 / 104.6** | 0.011 |

Even directly in 3D, all 7 intraplate classes compress into **23.8–25.7 Myr** at $t = 30$ Myr, **33.8–39.0 Myr** at $t = 50$ Myr, and **41.5–50.5 Myr** at $t = 70$ Myr (with constant-flux Hawaii at **44.1–47.2 Myr** and Louisville at **47.6 Myr** [49.6 at 75 Myr]), before fast oceanic swells saturate at **51.6–58.5 Myr** by 150 Myr while slow oceanic, continental, and cratonic swells keep climbing past **92.5–107.8 Myr** at 200 Myr with near-zero boundary exit ($f_{\mathrm{exit}} \le 0.011$). (In Fig. 5b, `iceland_3d_dT120_3e19` climbs higher than the fast oceanic cases because its slow half-spreading rate $U = 0.825$ cm/yr and large flux $Q_B = 4.0$ Mg/s build a very thick channel $d_{\mathrm{eff}} = 95\text{–}102$ km at fixed $Bi_{\mathrm{bg}} = 1.5$, whereas the 1D MC `on_ridge_thermal` class spans thinner channels and $Bi_{\mathrm{bg}} \in [1, 5]$.)

**3D convergence (`data/lubrication3d_conv.csv`, Hawaii `3e19`, `mult_Bi`, consistent $Ra_h(\eta_a)$, $L_x=7500$ km):**
- `54×16×16`: $\tau_{3D}=57.11$ Myr, $d=53.6$ km, $\beta=0.689$, $E_{\mathrm{ssc}}=2.39$, $f_{\mathrm{exit}}=0.101$
- `72×22×20` (prod): $\tau_{3D}=56.94$ Myr, $d=54.2$ km, $\beta=0.687$, $E_{\mathrm{ssc}}=2.35$, $f_{\mathrm{exit}}=0.105$
- `96×28×26` (fine): $\tau_{3D}=53.85$ Myr, $d=54.1$ km, $\beta=0.686$, $E_{\mathrm{ssc}}=2.41$, $f_{\mathrm{exit}}=0.092$
- `120×36×32` (xfine): $\tau_{3D}=53.03$ Myr (−1.5% from fine), $d=54.6$ km, $\beta=0.684$, $E_{\mathrm{ssc}}=2.41$, $f_{\mathrm{exit}}=0.093$.

---

## 6. Predictive Synthesis, Age Dependence, Per-Swell Flux Audit & Diagnostic Catalog Sensitivity (`code/synthesis_model.py`)

Monte Carlo propagation ($N=20{,}000$; checked at $N=5{,}000/20{,}000/40{,}000$ → $\le 0.2\%$ convergence) combines $Bi_{\mathrm{bg}} \in [1, 5]$ (log-uniform), $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s (log-uniform; narrower for Iceland/low-$\eta$ Hawaii), $Ra_c \in [1182, 2363]$, and $c_{\mathrm{ssc}} \in [0.22, 1.42]$, all evaluated with the **single ambient-viscosity Rayleigh number** $Ra_d(\eta_a)$ across the five structural SSC mappings:
- **`mult_Bi`**: $Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} E_{\mathrm{ssc}}$, $\tau_T = \tau_{\mathrm{Robin}}(h_L, d, Bi_{\mathrm{eff}})$
- **`div_tau`**: $\tau_T = \tau_{\mathrm{Robin}}(h_L, d, Bi_{\mathrm{bg}}) / E_{\mathrm{ssc}}$
- **`parallel_top`**: $1/\tau_T = 1/\tau_{\mathrm{Robin}}(h_L, d, Bi_{\mathrm{bg}}) + (E_{\mathrm{ssc}} - 1)/\tau_{\mathrm{Neu}}(h_L, d)$
- **`add_Bi`**: $Bi_{\mathrm{eff}} = Bi_{\mathrm{bg}} + (E_{\mathrm{ssc}} - 1)$
- **`no_ssc`**: $E_{\mathrm{ssc}} = 1$

Verdict criterion: **H (holds)** = 45 Myr inside 68% CI (`[p16, p84]`); **M (marginal)** = 45 Myr inside 95% CI (`[p2.5, p97.5]`) but outside 68% CI; **F+ (fails high)** = 45 Myr $< p_{2.5}$; **F− (fails low)** = 45 Myr $> p_{97.5}$.

### 6.1 Consistent Steady-State Class Predictions Across All 12 Swell Classes ($t_{\mathrm{age}} = \infty$, Fig. 3a)

Every class below — **including weak/fast old-oceanic (Louisville-like) swells** (`old_ocean_weak_fast`: $h_L \in [80, 105]$ km, $d \in [35, 55]$ km, $f_c \in [0, 0.15]$, $\tau_C \in [70, 130]$ Myr) — is evaluated with the **exact same quasi-steady assumption ($t_{\mathrm{age}} = \infty$)**:

| Swell class (consistent $t_{\mathrm{age}}=\infty$) | `mult_Bi` p50 [68% CI] | `div_tau` p50 [68% CI] | `parallel_top` p50 [68% CI] | `add_Bi` p50 [68% CI] | `no_ssc` p50 [68% CI] |
|---|---:|---:|---:|---:|---:|
| On-ridge (thermal) | **51.0** [35.2, 69.6] (**H**) | **34.6** [23.2, 50.3] (**H**) | **44.0** [31.3, 60.4] (**H**) | **54.4** [37.1, 74.4] (**H**) | **59.9** [39.1, 85.9] (**H**) |
| On-ridge (+20–45% comp.) | **74.3** [58.7, 91.4] (**F+**) | **64.9** [51.0, 81.6] (**M**) | **70.3** [56.0, 86.9] (**M**) | **76.3** [60.2, 93.5] (**F+**) | **79.6** [61.7, 99.3] (**F+**) |
| Near-ridge (thermal) | **57.0** [40.6, 78.1] (**H**) | **46.1** [31.2, 67.9] (**H**) | **53.6** [38.5, 74.0] (**H**) | **59.5** [41.9, 81.2] (**H**) | **62.9** [42.8, 88.6] (**H**) |
| Young ocean (<20 Myr) | **67.2** [51.6, 85.8] (**M**) | **56.9** [42.1, 76.7] (**H**) | **63.9** [49.6, 82.2] (**M**) | **69.4** [52.9, 88.5] (**M**) | **72.6** [53.7, 95.7] (**M**) |
| Old ocean (weak/fast, Louisville-like) | **72.4** [58.0, 91.5] (**F+**) | **72.1** [57.7, 91.3] (**F+**) | **72.4** [58.0, 91.5] (**F+**) | **72.5** [58.0, 91.6] (**F+**) | **72.5** [58.0, 91.7] (**F+**) |
| Old ocean (>50 Myr, fast) | **104.2** [82.9, 131.4] (**F+**) | **96.2** [73.0, 127.1] (**F+**) | **103.6** [82.6, 131.1] (**F+**) | **106.6** [84.4, 133.0] (**F+**) | **109.4** [84.8, 140.7] (**F+**) |
| Old ocean (>50 Myr, slow) | **143.9** [117.4, 177.7] (**F+**) | **115.3** [81.6, 158.0] (**F+**) | **139.4** [113.3, 174.3] (**F+**) | **151.0** [123.5, 183.0] (**F+**) | **162.5** [128.9, 205.3] (**F+**) |
| Old ocean (thermal only) | **103.6** [80.2, 134.5] (**F+**) | **95.0** [68.8, 129.6] (**F+**) | **103.2** [79.7, 134.3] (**F+**) | **106.5** [81.6, 136.3] (**F+**) | **109.4** [82.2, 144.2] (**F+**) |
| Old ocean ($f_c = 0.50$) | **128.0** [107.3, 148.9] (**F+**) | **123.8** [102.2, 145.7] (**F+**) | **127.8** [107.1, 148.7] (**F+**) | **129.1** [108.4, 149.8] (**F+**) | **131.0** [109.4, 153.1] (**F+**) |
| Old ocean (pure comp.) | **148.3** [116.0, 179.7] (**F+**) | **147.9** [115.5, 179.2] (**F+**) | **148.3** [116.0, 179.6] (**F+**) | **148.5** [116.1, 179.8] (**F+**) | **148.6** [116.3, 180.0] (**F+**) |
| Cont. mobile (magmatic) | **136.8** [108.2, 174.6] (**F+**) | **117.5** [83.7, 161.2] (**F+**) | **134.9** [106.1, 173.3] (**F+**) | **141.8** [112.0, 178.6] (**F+**) | **149.2** [115.1, 193.9] (**F+**) |
| Craton / amagmatic dome | **206.8** [158.3, 272.1] (**F+**) | **177.3** [118.8, 253.8] (**F+**) | **209.3** [159.0, 276.6] (**F+**) | **215.3** [164.8, 278.6] (**F+**) | **228.2** [169.4, 306.4] (**F+**) |

With consistent steady-state age treatment, **ten of twelve classes keep the exact same verdict across all five mappings**: only `on_ridge_thermal` and `near_ridge_thermal` always hold, while **all eight** old-oceanic (including weak/fast Louisville-like: 95% CI `[48.3, 110.3]` `mult_Bi` / `[48.0, 110.3]` `div_tau` Myr, agreeing qualitatively with the steady-state catalog value for Louisville of 84.6–88.8 Myr — the ~12–15 Myr difference reflects the narrower pancake thickness $d \in [35, 55]$ km and $f_c \in [0, 0.15]$ in `old_ocean_weak_fast` versus the generic `ocean_old` catalog rule $d \in [37.5, 67.5]$ km and $f_c \in [0, 0.25]$; both fail 45 Myr in every mapping) and continental/cratonic classes fail above 45 Myr in every mapping. Only `on_ridge_comp` and `young_ocean_lt20Myr` are mapping-sensitive.

### 6.2 How 45 Myr Verdicts Depend on Uniform Finite Plume Age $t_{\mathrm{age}}$ (Constant Flux $\gamma = 0$, Fig. 5a–b)

Applying a **uniform** finite plume age $t_{\mathrm{age}} \in \{30, 50, 70, 100, 150, \infty\}$ Myr (constant flux $\gamma = 0$) identically to all 12 classes using paired Monte Carlo draws reveals how strongly the 45 Myr verdict map depends on age (`mult_Bi` / `div_tau` medians and directional verdicts across all 5 mappings listed in order `mult_Bi/div_tau/par_top/add_Bi/no_ssc`):

| Swell class | $t_{\mathrm{age}}=30$ Myr | $t_{\mathrm{age}}=50$ Myr | $t_{\mathrm{age}}=70$ Myr | $t_{\mathrm{age}}=100$ Myr | $t_{\mathrm{age}}=150$ Myr | Steady ($\infty$) |
|---|---:|---:|---:|---:|---:|---:|
| On-ridge (thermal) | 22.7/20.1 (`all F−`) | 31.9/26.5 (`all F−`) | 38.1/30.0 (`M/F−/M/H/H`) | 43.8/32.7 (`H/M/H/H/H`) | 48.3/34.2 (`all H`) | 51.0/34.6 (`all H`) |
| On-ridge (+comp) | 24.7/23.1 (`all F−`) | 37.1/33.9 (`all F−`) | 47.4/42.8 (`all H`) | 60.0/53.8 (`all M`) | 71.2/63.4 (`F+/M/M/F+/F+`) | 74.3/64.9 (`F+/M/M/F+/F+`) |
| Near-ridge (thermal) | 23.3/22.1 (`all F−`) | 33.3/30.5 (`all F−`) | 40.3/36.0 (`H/M/H/H/H`) | 47.2/40.8 (`all H`) | 52.9/44.3 (`all H`) | 57.0/46.1 (`all H`) |
| Young ocean (<20 Myr) | 24.3/23.2 (`all F−`) | 35.7/33.3 (`all F−`) | 44.5/40.8 (`all H`) | 54.1/48.5 (`M/H/H/M/M`) | 62.2/54.5 (`M/H/M/M/M`) | 67.2/56.9 (`M/H/M/M/M`) |
| Old ocean (weak/fast) | 24.8/24.8 (`all F−`) | 36.8/36.8 (`all F−`) | 46.2/46.1 (`all H`) | 56.2/56.1 (`all M`) | 64.7/64.6 (`all F+`) | 72.4/72.1 (`all F+`) |
| Old ocean (>50, fast) | 26.6/26.3 (`all F−`) | 41.0/40.3 (`all F−`) | 53.4/52.2 (`F+/M/F+/F+/F+`) | 68.0/65.9 (`all F+`) | 82.6/79.2 (`all F+`) | 104.2/96.2 (`all F+`) |
| Old ocean (>50, slow) | 27.4/26.7 (`all F−`) | 43.2/41.4 (`M/M/M/M/H`) | 57.2/54.1 (`F+/M/F+/F+/F+`) | 75.5/70.0 (`all F+`) | 98.6/88.9 (`all F+`) | 143.9/115.3 (`all F+`) |
| Old ocean (thermal) | 26.1/25.7 (`all F−`) | 39.7/38.9 (`all F−`) | 50.9/49.5 (`M/H/M/M/M`) | 64.2/61.9 (`F+/M/F+/F+/F+`) | 79.3/75.4 (`all F+`) | 103.6/95.0 (`all F+`) |
| Old ocean ($f_c=0.50$) | 28.0/27.9 (`all F−`) | 44.8/44.4 (`all H`) | 60.5/59.8 (`all F+`) | 82.1/80.9 (`all F+`) | 109.9/107.4 (`all F+`) | 128.0/123.8 (`all F+`) |
| Old ocean (pure comp.) | 29.8/29.8 (`all F−`) | 49.5/49.5 (`all F+`) | 69.1/69.0 (`all F+`) | 98.2/98.1 (`all F+`) | 143.2/142.8 (`all F+`) | 148.3/147.9 (`all F+`) |
| Cont. mobile (magm.) | 27.1/26.6 (`all F−`) | 42.4/41.1 (`all M`) | 55.9/53.6 (`F+/M/F+/F+/F+`) | 73.0/69.1 (`all F+`) | 95.2/88.3 (`all F+`) | 136.8/117.5 (`all F+`) |
| Craton / amagmatic | 27.9/27.6 (`all F−`) | 44.4/43.6 (`all H`) | 59.4/57.8 (`all F+`) | 79.3/76.4 (`all F+`) | 106.7/101.2 (`all F+`) | 206.8/177.3 (`all F+`) |

**Key physical takeaway:** At **no** uniform plume age does $\tau \approx 45$ Myr fit all swell classes simultaneously, **but the failure regime flips sharply with age**:
- For **$t_{\mathrm{age}} \ge 100$ Myr** (including $t_{\mathrm{age}} = 150$ Myr and quasi-steady state), thick-lid old-oceanic, continental, and cratonic swells fail **above** 45 Myr (`F+`), while thin-lid ridge/near-ridge swells hold.
- Around **$t_{\mathrm{age}} = 70$ Myr**, intermediate and weak/fast old-oceanic swells (`old_ocean_weak_fast`, `old_ocean_thermal_only`) converge near 45–51 Myr while cratonic/compositional swells stay `F+` (58–69 Myr) and on-ridge thermal begins slipping below 45 Myr (`div_tau`: 30.0 Myr, `F−`).
- At **$t_{\mathrm{age}} = 50$ Myr**, the verdict map **inverts**: fast and slow old-ocean, continental mobile, and cratonic medians drop to **40.3–44.9 Myr** (where slow old-ocean, continental mobile, cratonic, and 50%-compositional swells hold or are marginal), while all ridge, near-ridge, young-ocean, and weak/fast swells **fail below 45 Myr** (**26.5–38.3 Myr**, `F−`).
- At **$t_{\mathrm{age}} = 30$ Myr**, all 12 classes fail **below** 45 Myr (**20.1–29.8 Myr**).
- **Continuous age-window disjointness (`age_window_disjointness_45myr` in `data/synthesis_summary.json`):** Scanning uniform constant-flux plume age continuously over $t_{\mathrm{age}} \in [20, 300] \cup \{\infty\}$ Myr shows that in **every one of the five SSC mappings**, the 95% credible intervals of `on_ridge_thermal` and `cont_craton_amagmatic` are strictly disjoint — `mult_Bi`: on-ridge $\ge 63.0$ Myr (68%: $\ge 73.0$) vs craton $[48.5, 55.5]$ Myr (gap **7.5 Myr**); `div_tau`: $\ge 73.5$ vs $[48.5, 65.0]$ Myr (gap **8.5 Myr**); `parallel_top`: $\ge 66.5$ vs $\le 55.5$ Myr (gap **11.0 Myr**); `add_Bi`: $\ge 61.5$ vs $\le 55.0$ Myr (gap **6.5 Myr**); `no_ssc`: $\ge 58.0$ vs $\le 54.5$ Myr (gap **3.5 Myr**). Under the model's priors, there is **zero** uniform constant-flux age at which $\tau = 45$ Myr lies even inside the 95% CI across all swell classes simultaneously.
- **Exact 1D Robin PDE finite-age MC check (`exact_robin_pde_age_check_myr` in `data/synthesis_summary.json`):** Replacing the single-exponential factor with exact Crank-Nicolson 1D Robin PDE integration inside MC (`no_ssc` / `mult_Bi`) leaves **every** $t_{\mathrm{age}} = 100$ Myr verdict unchanged (craton: **72.8 / 69.5 Myr**, still `F+`), lowers cratonic/continental/fast-old-ocean medians by 1–7 Myr at $t_{\mathrm{age}} = 70$ Myr (shifting craton from `F+` 59.5 to `M` 52.6 Myr under `mult_Bi` and 60.3 to 54.6 Myr under `no_ssc`), and lowers cratonic medians at $t_{\mathrm{age}} = 50$ Myr from **44.5–44.9 Myr** (`H`) to **39.8 (`F−`, `mult_Bi`) / 41.2 (`M`, `no_ssc`) Myr**, confirming that exact 1D conduction makes finite-age compression even slightly stronger than the single-exponential approximation.
- **Direct 3D lubrication & 2D Stokes finite-age confirmation (Fig. 5b):** Both full-PDE solvers reproduce the same age compression without any exponential-decay assumption. In the 16 direct 3D lubrication curves (`data/lubrication3d_age_curves.csv`, §5), all 7 intraplate swells sit inside **33.8–39.0 Myr** at $t = 50$ Myr and **41.5–50.5 Myr** at $t = 70$ Myr before fast plates plateau at **51.6–58.5 Myr** while slow/continental/cratonic swells climb to **92.5–107.8 Myr** by 200 Myr. In the open-asthenosphere 2D Stokes Robin-sponge ($Bi = 2$) suite (`data/stokes_patch2d_sponge_test.csv`, $h_L=95, d_0=70$ km), conductive `Spg_Bi2_1e21` integrates directly to $\tau_{\mathrm{ab}} =$ **25.1 / 39.1 / 51.3 / 66.8 / 86.2 Myr** at $t = 30 / 50 / 70 / 100 / 150$ Myr (closely tracking the 1D Robin PDE and 3D Hawaii curves), active SSC (`Spg_Bi2_1e19`) rises as **29.6 / 49.3 / 63.2 / 70.9 / 70.9 Myr** (saturating by 100 Myr), and vigorous SSC (`Spg_Bi2_3e18`) saturates at $\tau_{\mathrm{tot}} =$ **28.5 / 40.4 / 45.2 / 45.0 Myr** by 70 Myr. Archived insulating-base 2D Stokes fields (`data/fields/p_*_eta1e19.npz`) show the same lid-thickness ordering: `p_hL_0_eta1e19` (`20.5/29.9/37.9/48.0` Myr at 30/50/70/100 Myr) vs `p_eta_1e19` (`29.9/49.5/68.3/94.6/132.6` Myr) vs `p_hL_220_eta1e19` (`30.0/50.0/70.0/99.9/148.9` Myr).

### 6.3 Structural Sensitivity to $Bi_{\mathrm{bg}}$ (Consistent $Ra_d(\eta_a)$, Stokes $Ra_c=1688.1, a=1.290$)

At supercritical $\eta_a = 10^{19}$ Pa$\cdot$s ($\Delta T = 160$ K; $E_{\mathrm{ssc}} = 3.12, 2.26, 2.64$ for on-ridge $h_L=15, d=85$; old ocean $h_L=95, d=60$; craton $h_L=180, d=70$ km, steady state):

| `Bi_bg` | On-ridge (`no_ssc`/`mult_Bi`/`div_tau`/`par_top`/`add_Bi`) | Old ocean (`no_ssc`/`mult_Bi`/`div_tau`/`par_top`/`add_Bi`) | Craton (`no_ssc`/`mult_Bi`/`div_tau`/`par_top`/`add_Bi`) |
|---:|---:|---:|---:|
| `0` | 120.3 / 120.3 / 38.5 / 38.5 / 55.2 | 361.6 / 361.6 / 160.2 / 160.2 / 126.9 | 964.4 / 964.4 / 365.1 / 365.1 / 236.8 |
| `0.5` | 86.5 / 61.3 / 27.7 / 34.2 / 51.5 | 188.6 / 133.0 / 83.5 / 113.9 / 110.1 | 418.5 / 261.7 / 158.4 / 244.4 / 211.2 |
| `1.0` | 71.0 / 48.7 / 22.7 / 31.5 / 48.7 | 140.3 / 99.6 / 62.1 / 94.3 / 99.6 | 299.0 / 194.4 / 113.2 / 198.2 / 194.4 |
| `2.0` | 56.4 / 40.1 / 18.0 / 28.2 / 44.7 | 104.4 / 78.9 / 46.3 / 76.6 / 87.3 | 217.3 / 155.6 / 82.3 / 158.6 / 173.6 |
| `5.0` | 42.4 / 33.9 / 13.6 / 24.2 / 38.9 | 76.7 / 64.8 / 34.0 / 60.6 / 72.5 | 157.9 / 130.4 / 59.8 / 124.5 / 147.2 |
| `inf` | 29.2 / 29.2 / 9.3 / 19.2 / 29.2 | 54.7 / 54.7 / 24.2 / 45.9 / 54.7 | 112.8 / 112.8 / 42.7 / 94.6 / 112.8 |

At $\eta_a = 3\times 10^{19}$ Pa$\cdot$s, the old-ocean reference ($d = 60$ km) has $Ra_d(\eta_a) = 1085 < Ra_c = 1688.1$ ($E_{\mathrm{ssc}} = 1.00$), so all mappings coincide with the conductive Robin curve (361.6 → 54.7 Myr for $Bi_{\mathrm{bg}} = 0 \to \infty$).

### 6.4 Paired Steady-State vs Finite-Age Benchmark Swells (Fig. 3b)

To prevent mixing steady-state and finite-age assumptions across benchmarks, every benchmark swell is reported as an explicit steady-state / finite-age pair:

| Benchmark swell | $t_{\mathrm{age}}$ (Myr) | `mult_Bi` p50 [68% CI] | `div_tau` p50 [68% CI] | `parallel_top` | `add_Bi` | `no_ssc` |
|---|---:|---:|---:|---:|---:|---:|
| Iceland (thermal, steady) | $\infty$ | **55.4** [39.5, 75.2] | **33.4** [22.6, 49.2] | 45.3 | 60.0 | 68.1 |
| Iceland (thermal, 60 Myr) | 60 | **36.6** [30.8, 41.3] | **27.9** [21.1, 34.8] | 33.2 | 37.9 | 39.8 |
| Iceland (+15–35% comp., steady) | $\infty$ | **70.4** [56.7, 85.8] | **54.6** [43.0, 67.8] | 63.2 | 73.8 | 79.8 |
| Iceland (+15–35% comp., 60 Myr) | 60 | **42.5** [37.9, 46.2] | **36.0** [30.5, 41.3] | 40.0 | 43.4 | 44.9 |
| Hawaii (steady thermal) | $\infty$ | **102.0** [81.4, 129.2] | **90.9** [64.5, 123.0] | 101.4 | 105.5 | 109.8 |
| Hawaii (steady +25% comp.) | $\infty$ | **104.3** [88.1, 125.2] | **95.8** [75.6, 120.5] | 103.8 | 106.9 | 110.3 |
| Hawaii (**const. flux, 70 Myr**, th.) | 70 | **50.7** [47.0, 54.1] | **48.9** [42.8, 53.4] | 50.6 | 51.2 | 51.8 |
| Hawaii (**const. flux, 70 Myr**, +comp) | 70 | **53.2** [49.6, 56.4] | **51.5** [45.9, 55.7] | 53.1 | 53.6 | 54.2 |
| Hawaii (**const. flux, 85 Myr**, th.) | 85 | **57.7** [52.8, 62.3] | **55.2** [47.3, 61.3] | 57.6 | 58.5 | 59.2 |
| Hawaii (2–3× growth over 70 Myr) | 70 | **39.6** [36.0, 42.9] | **38.5** [34.1, 42.3] | 39.6 | 39.8 | 40.1 |
| Hawaii (low-$\eta$ SSC, steady, $2\text{–}6\times 10^{18}$) | $\infty$ | **61.6** [52.6, 71.8] | **33.7** [24.9, 46.6] | 57.9 | 68.4 | 74.1 |
| Hawaii (low-$\eta$ SSC, 70 Myr) | 70 | **41.9** [38.7, 44.8] | **29.4** [23.4, 36.2] | 40.6 | 43.9 | 45.3 |
| Louisville (weak, **steady**) | $\infty$ | **72.6** [57.8, 91.6] (**F+**) | **72.3** [57.5, 91.4] (**F+**) | 72.6 | 72.7 | 72.8 |
| Louisville (weak, 75 Myr) | 75 | **48.4** [43.3, 53.0] (**H**) | **48.3** [43.1, 53.0] (**H**) | 48.4 | 48.4 | 48.4 |
| Cape Verde (slow old, steady) | $\infty$ | **144.4** [118.5, 178.4] | **116.2** [81.0, 162.2] | 140.9 | 151.6 | 163.4 |
| Cape Verde (slow old, 50 Myr) | 50 | **43.0** [41.4, 44.4] | **41.3** [37.6, 43.8] | 42.9 | 43.3 | 43.8 |

Two critical clarifications emerge from pairing steady-state and finite-age rows:
1. **Hawaii does NOT require strong flux growth to approach Hoggard's 43 Myr calibration:** imposing $t_{\mathrm{age}} = 70$ Myr with **constant flux** ($\gamma = 0$) lowers thermal Hawaii from **90.9–109.8 Myr** down to **48.9–51.8 Myr** across all five mappings (`div_tau` holds at 48.9 [42.8, 53.4]; `mult_Bi` marginal at 50.7 [47.0, 54.1], 95% 43.8–56.8 Myr; consistent with 3D lubrication `hawaii_3d_const_t70` = **47.2 / 46.9 Myr**). Reaching Ma et al. (2026)'s implied $\tau \approx 22\text{–}25$ Myr ($Q_B = 5.1\text{–}5.6$ Mg/s) still requires additional mechanisms such as low-$\eta$ SSC (`div_tau` at $t_{\mathrm{age}} = 70$ Myr gives **29.4 [23.4, 36.2] Myr**), flux growth, or observable-volume filtering ($f_{\mathrm{vis}} \approx 0.5\text{–}0.67$).
2. **Louisville only holds at 45 Myr because of its 75 Myr finite-age cutoff:** in steady state it fails across all five mappings (**72.3–72.8 Myr**, 95% CI **48.0–111.1 Myr**). Likewise, Cape Verde drops from **116–163 Myr** (steady) to **41.3–43.8 Myr** if truncated at $t_{\mathrm{age}} = 50$ Myr.

### 6.5 Per-Swell Comparison Against Independent Estimates & Withdrawal of the Revised Global Flux (`data/per_swell_independent_comparison.csv`, Fig. 5c–d)

Verified exact against Hoggard Table 2 totals (Sleep 54.9, KA2014 vol 22.09, Hoggard 46.18 Mg/s; KA2014 Eq. 4 implied HS3 speeds match Table 4 to ~1% except Kerguelen 3.10 vs 1.65 mm/yr). Comparing our steady-state catalog fluxes (`data/swells_revised.csv`, $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, $Bi_{\mathrm{bg}} \in [1, 5]$, $f_{\mathrm{vis}} = 1$) swell by swell against both **independent non-volumetric constraints** (3D numerical models, V-shaped ridges, seismic/GPS models) and **cross-sectional swell-flux catalogs** (Sleep 1990; King & Adam 2014 `B_geom`, `B_mfil_vol`) exposes a major systematic deficit on fast old-oceanic swells:

| Swell | Class | Hoggard 2020 ($\tau=45$) | Independent / catalog reference $Q_B$ (Mg/s) | Implied $\tau_{\mathrm{obs}}$ (Myr) | Steady model (5 maps, Mg/s) | Steady $\tau$ (5 maps, Myr) | Model $t_{\mathrm{age}}=70$ Myr (Mg/s) | Model $t_{\mathrm{age}}=50$ Myr (Mg/s) |
|---|---|---:|---|---:|---:|---:|---:|---:|
| **Hawaii** | `ocean_old` | 2.78 | **2.9 (2.2–3.5)** RC99 (3D); **~4.0** Ballmer11 (3D); **>4.2 (5.1–5.6)** Ma26 (3D); 4.66–4.90 KA14; 8.7 Sl90 | **22.3–43.1** (14.4 Sl90) | **0.88–1.18** (`mB` 0.98, `dT` 1.18) | 105.9–141.4 | **2.24–2.36** | **2.95–3.06** |
| **Iceland** | `on_ridge` | 4.07 | **4.0 ± 0.5** VSR geometry (H20/Poore09); 1.40–1.52 KA14; 1.4 Sl90 | **40.7–52.3** | **2.19–3.42** (`mB` 2.52, `dT` 3.42) | 53.5–83.5 | **4.00–4.80** | **5.02–5.80** |
| **Galápagos** | `on_ridge` | 1.88 | **~2.0** Ito et al. 1997 (3D plume-ridge); 0.54 KA14; 1.0 Sl90 | **~42.3** | **1.19–1.64** (`mB` 1.32, `dT` 1.64) | 51.5–71.2 | **1.97–2.28** | **2.44–2.75** |
| **Yellowstone** | `cont_mag` | 1.21 | **0.25** Smith et al. 2009 (seis./GPS); 0.49 KA14 geom; 1.5 Sl90 | **217.8** (111 KA14) | **0.43–0.54** (`mB` 0.47, `dT` 0.54) | 100.8–126.3 | **1.01–1.06** | **1.32–1.36** |
| Cape Verde | `ocean_old` | 2.36 | 1.05 KA14 geom; 1.6 Sl90 | 66.4–101.1 | **0.74–0.96** | 111.0–143.5 | 1.89–1.97 | 2.49–2.57 |
| Azores | `on_ridge` | 0.85 | 0.85 KA14 geom; 1.1 Sl90 | 34.8–45.0 | **0.65–0.80** | 47.8–58.9 | 0.98–1.09 | 1.19–1.30 |
| Louisville | `ocean_old` | 0.19 | 0.60–0.63 KA14; 0.9 Sl90 | 9.5–14.3 | **0.10–0.10** | 84.6–88.8 | 0.17–0.17 | 0.22–0.22 |
| Réunion | `ocean_old` | 2.02 | 1.9 Sl90 (0.06 KA14 geom) | 47.8 | **0.74–0.94** | 96.6–122.4 | 1.68–1.77 | 2.20–2.28 |
| Samoa | `ocean_old` | 2.23 | 1.6 Sl90; 2.56 KA14 geom (1.20 vol) | 39.2–62.7 | **0.73–0.94** | 106.8–137.3 | 1.81–1.89 | 2.37–2.45 |
| Tahiti | `ocean_int` | 1.49 | 1.79–1.86 KA14; 3.3 Sl90 | 20.3–37.5 | **0.65–0.78** | 85.9–103.9 | 1.30–1.36 | 1.68–1.73 |
| Afar | `cont_rift` | 3.29 | 1.11–2.14 KA14; 1.2 Sl90 | 69.2–133.4 | **1.07–1.74** | 85.2–138.4 | 2.74–3.05 | 3.58–3.87 |
| Bermuda | `ocean_old` | 0.34 | 0.66 KA14 geom; 1.1 Sl90 | 13.9–23.2 | **0.15–0.16** | 94.5–99.2 | 0.30–0.30 | 0.38–0.39 |
| Canary | `ocean_old` | 0.93 | 0.57 KA14 geom; 1.0 Sl90 | 41.9–73.4 | **0.34–0.39** | 107.8–123.0 | 0.77–0.78 | 1.00–1.02 |

**Why the revised global flux total is withdrawn:**
1. **Severe, plate-speed-dependent underprediction on fast oceanic swells (`per_swell_bias_vs_plate_speed`):** On **Hawaii**, our steady-state catalog gives **0.88–1.18 Mg/s** across the five mappings (`mult_Bi` 0.98, `div_tau` 1.18, `parallel_top` 1.01, `add_Bi` 0.94, `no_ssc` 0.88) — **2.5–3.3× below** Ribe & Christensen (1999)'s 2.9 Mg/s thermal flux and **3.6–6.4× below** Ma et al. (2026)'s >4.2 (5.1–5.6) Mg/s. Fast Pacific/Atlantic swells (Samoa, Tahiti, Louisville, Bermuda) show similar 2–9× deficits relative to Sleep (1990) and King & Adam (2014). Across all 13 benchmark hotspots, the steady-state model-to-reference flux ratio $Q_{B,\mathrm{steady}} / Q_{B,\mathrm{ref}}$ anti-correlates significantly with plate speed $U$ (**Spearman $\rho = -0.582, p = 0.037$** under `mult_Bi`; **$\rho = -0.549, p = 0.052$** under `div_tau`; oceanic $n = 11$: $\rho = -0.582, p = 0.060$ / $-0.545, p = 0.083$). Fast oceanic plates ($U \ge 40$ mm/yr: Hawaii, Louisville, Samoa, Tahiti; $n = 4$) have a median model/reference ratio of **0.26 (`mult_Bi`) / 0.31 (`div_tau`)** (3.2–3.8× underprediction), compared to **0.62 / 0.74** (1.4–1.6×) for slow and ridge oceanic swells ($U < 40$ mm/yr, $n = 7$) and close alignment for Afar, Yellowstone, and Cape Verde (vs KA14). Physically, fast plates combine shorter transit/age windows with higher asthenospheric Couette strain rates ($\dot\varepsilon \propto U/H_a$) driving non-Newtonian dislocation-creep viscosity reduction — effects absent from the steady-state Newtonian catalog prior. We test the shear-thinning mechanism directly via **2.5D cross-track $(y, z)$ Richter-roll Stokes simulations** (`code/stokes_2p5d_richter.py`, `data/stokes_2p5d_richter.csv`), coupling the in-plane $(v, w, p)$ Stokes equations ($Bi = 2$ deep-mantle sponge, $\eta_a = 3\times 10^{19}$ Pa$\cdot$s, $h_L = 95, d_0 = 70$ km, matched-SSC reference) to the out-of-plane Couette elliptic PDE $\nabla \cdot (\eta \nabla u) = 0$ ($u(0)=U, u(H)=0$; 2nd-order benchmarked to $3.8\times 10^{-4}$ at $n_z=72$) through composite diffusion-dislocation creep ($\dot\varepsilon_{\mathrm{ref}}=3\times 10^{-15}$ s$^{-1}$, $n=3.5$, `cons` $= 3.2\times 10^{-16}\text{–}1.8\times 10^{-14}$). Because cross-track Richter rolls are un-sheared by out-of-plane plate motion, increasing $U$ from $0$ to Pacific speeds ($8.6\text{–}11.0$ cm/yr) cuts effective viscosity ~2×, boosts Richter-roll SSC (`wp` $0.12 \to 0.27$ cm/yr), and halves extrapolated swell decay time (`tau_ab_ext`: **217.2** at $U=0$ and **185.4** Newtonian $\to$ **114.8 Myr** at $U=8.6$ and **107.9 Myr** at $U=11.0$ cm/yr; $f_{\mathrm{ab}}$ at 160 Myr drops from `0.516` to `0.200` and `0.175`):

| 2.5D cross-track Richter-roll run ($\eta_a=3\times 10^{19}, Bi=2$) | $U$ (cm/yr) | Rheology | $f_{\mathrm{end}} / f_{\mathrm{ab}}$ (160 Myr) | $\tau_{\mathrm{tot,ext}}$ (Myr) | $\tau_{\mathrm{ab,ext}}$ (Myr) | $w_p / w_r$ (cm/yr) | $\eta_{\mathrm{eff}}/\eta_a$ | `cons` |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| `R2p5D_3e19_Newt_U8p6` | 8.6 | Newtonian | 0.476 / 0.431 | 206.0 | **185.4** | 0.07 / 0.03 | 7.96 | 9.2e-15 |
| `R2p5D_3e19_comp_U0` | 0.0 | Composite | 0.564 / 0.516 | 244.0 | **217.2** | 0.12 / 0.09 | 5.65 | 7.2e-15 |
| `R2p5D_3e19_comp_U8p6` | 8.6 | Composite | 0.306 / **0.200** | 140.1 | **114.8** | 0.26 / 0.29 | 2.98 | 1.8e-14 |
| `R2p5D_3e19_comp_U11` | 11.0 | Composite | 0.277 / **0.175** | 134.2 | **107.9** | 0.27 / 0.30 | 2.74 | 3.2e-16 |
2. **Individual surface volcanic/track ages cannot uniformly fix the catalog (`geological_age_diagnostic_13_hotspots`):** Because steady state with $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, $Bi_{\mathrm{bg}} \in [1, 5]$, and $f_{\mathrm{vis}} = 1$ fails to reproduce Hawaii's independent flux, applying it uniformly to all 48 detected swells **cannot support the previously claimed reduction of the 43-swell magmatic total from 46.18 to 23.2–29.1 Mg/s** (or the 5 African domes from 6.16 to 1.50–1.91 Mg/s). Testing published volcanic/LIP onset ages directly across all 13 hotspots moves older oceanic tracks closer to references — **Iceland** (60 Ma → **4.41 / 5.20** vs 3.5–4.5 Mg/s), **Galápagos** (90 Ma → **1.71 / 2.01** vs ~2.0), **Réunion** (66 Ma → **1.76 / 1.84** vs 1.9), **Canary** (65 Ma → **0.81 / 0.83** vs 0.57–1.0), and **Hawaii** (81 Ma Meiji/HEST → **2.00 / 2.12** vs RC99 2.2–3.5) — **but** severely overpredicts young surface volcanic tracks sitting atop older or broader dynamic swells: **Yellowstone** (17 Ma → **3.43 / 3.46** vs Smith et al. 2009 0.25 Mg/s), **Tahiti** (10 Ma → **7.03 / 7.08** vs 1.79–3.3), **Cape Verde** (25 Ma → **4.61 / 4.69** vs 1.05–1.6), **Samoa** (25 Ma → **4.37 / 4.45** vs 1.6–2.56), **Azores** (20 Ma → **2.32 / 2.42** vs 0.85–1.1), and **Afar** (35 Ma → **4.84 / 5.12** vs 1.11–2.14), while leaving **Louisville** (77 Ma → **0.16** vs 0.60–0.9) 4× low and **Hawaii** >2× below Ma et al. (2026).
3. **Diagnostic global-sum sensitivity (Fig. 5d; illustrative only, NOT a claimed global flux revision):** Varying unconstrained assumptions that bring Hawaii into closer agreement with independent estimates swings the 43-swell magmatic sum across **23.2–58.2 Mg/s** (and the 5 African domes across **1.50–6.56 Mg/s**), bracketing Hoggard et al. (2020) on both sides:

| Diagnostic catalog scenario (NOT a claimed flux revision) | 43 magmatic $Q_B$ (Mg/s) | 5 African amagmatic (Mg/s) | Hawaii $Q_B$ (Mg/s) | Iceland $Q_B$ (Mg/s) |
|---|---:|---:|---:|---:|
| Hoggard et al. (2020) fixed $\tau = 45$ Myr | **46.18** (1.92 TW) | **6.16** | 2.78 | 4.07 |
| Steady ($\infty$), $\eta_a \in [10^{19}, 10^{20}]$, 5 mappings (`no_ssc`..`div_tau`) | **23.24–29.11** (`mB` 24.91, `dT` 29.11) | **1.50–1.91** | 0.88–1.18 | 2.19–3.42 |
| Uniform $t_{\mathrm{age}} = 150$ Myr (`mult_Bi` / `div_tau`) | **29.10** [26.26, 32.02] / **32.54** [28.60, 37.14] | **2.78 / 2.97** | 1.34 / 1.47 | 2.75 / 3.54 |
| Uniform $t_{\mathrm{age}} = 100$ Myr (`mult_Bi` / `div_tau`) | **34.89** [32.21, 37.66] / **38.21** [34.44, 42.72] | **3.66 / 3.84** | 1.71 / 1.84 | 3.24 / 4.03 |
| Uniform $t_{\mathrm{age}} = 70$ Myr (`mult_Bi` / `div_tau`) | **43.43** [40.83, 46.15] / **46.70** [43.00, 51.19] | **4.83 / 5.00** | 2.24 / 2.36 | 4.00 / 4.80 |
| Uniform $t_{\mathrm{age}} = 50$ Myr (`mult_Bi` / `div_tau`) | **55.01** [52.47, 57.64] / **58.21** [54.60, 62.61] | **6.39 / 6.56** | 2.95 / 3.06 | 5.02 / 5.80 |
| Steady, low $\eta_a \in [2, 6]\times 10^{18}$ (`mult_Bi` / `div_tau`) | **28.95** [25.24, 32.20] / **46.75** [35.74, 58.37] | **1.99 / 3.66** | 1.14 / 1.98 | 2.79 / 4.85 |
| Steady, swell-volume visibility $f_{\mathrm{vis}} = 0.60$ (`mult_Bi` / `div_tau`) | **41.51** [35.23, 47.52] / **48.51** [40.39, 57.43] | **2.70 / 3.18** | 1.63 / 1.97 | 4.20 / 5.71 |
| Combined $t_{\mathrm{age}} = 70$ Myr + $f_{\mathrm{vis}} = 0.60$ (`div_tau`) | **77.84** [71.67, 85.32] | **8.33** | 3.93 | 7.99 |

4. **Hawaii mechanism feasibility matrix (`hawaii_mechanism_feasibility_matrix` in `data/synthesis_summary.json`):** Holding thermal plume geometry strictly fixed across all 10 scenarios ($h_L \in [85, 110]$ km, $d \in [50, 78]$ km, $\Delta T \in [130, 190]$ K, $f_c = 0$, $Q_B = 2.78 \times 45 / \tau$; note that §6.4's `Hawaii_lowEta_SSC_steady` separately uses a thinner/hotter channel $d \in [45, 65]$ km, $\Delta T \in [150, 220]$ K) isolates which individual or combined mechanisms reproduce Ribe & Christensen (1999) (**2.2–3.5 Mg/s**) versus Ma et al. (2026) (**>4.2; 5.1–5.6 Mg/s**):

| Hawaii scenario (fixed $h_L, d, \Delta T, f_c=0$) | `mult_Bi` $\tau$ (Myr) | `mult_Bi` $Q_B$ (Mg/s) | $P_{\mathrm{RC}}$ / $P_{\mathrm{Ma}}$ (`mB`) | `div_tau` $\tau$ (Myr) | `div_tau` $Q_B$ (Mg/s) | $P_{\mathrm{RC}}$ / $P_{\mathrm{Ma}}$ (`dT`) |
|---|---:|---:|---:|---:|---:|---:|
| `baseline_steady` ($\eta_a \in [1, 6.3]\times 10^{19}$) | 102.5 [81.7, 129.9] | **1.22** [0.96, 1.53] | 0.00 / 0.00 | 90.9 [64.5, 123.5] | **1.38** [1.01, 1.94] | 0.09 / 0.00 |
| `const_flux_t81` (81 Ma, $\gamma=0$) | 56.0 [51.4, 60.3] | **2.23** [2.08, 2.43] | 0.58 / 0.00 | 53.6 [46.1, 59.4] | **2.33** [2.11, 2.71] | 0.69 / 0.00 |
| `const_flux_t70` (70 Ma, $\gamma=0$) | 50.7 [47.0, 54.1] | **2.47** [2.31, 2.66] | **0.98** / 0.00 | 48.8 [42.7, 53.4] | **2.56** [2.34, 2.93] | **0.96** / 0.00 |
| `grow_2to3x_t70` (2–3× growth / 70 Ma) | 35.1 [32.6, 37.8] | **3.56** [3.31, 3.84] | 0.41 / 0.01 | 34.0 [30.2, 37.1] | **3.68** [3.37, 4.15] | 0.29 / 0.14 |
| `lowEta_SSC_steady` ($\eta_a \in [2, 6.3]\times 10^{18}, Bi \in [2,8]$) | 74.7 [61.6, 88.5] | **1.68** [1.41, 2.03] | 0.07 / 0.00 | 37.9 [27.9, 54.3] | **3.30** [2.30, 4.49] | 0.44 / 0.22 |
| `lowEta_SSC_t70` (low-$\eta$ + 70 Ma) | 45.4 [41.8, 48.4] | **2.75** [2.59, 2.99] | **1.00** / 0.00 | 31.9 [25.6, 39.3] | **3.92** [3.18, 4.88] | 0.31 / 0.38 |
| `fvis_0p60_steady` ($f_{\mathrm{vis}}=0.60$, steady) | 61.5 [49.0, 78.0] | **2.03** [1.60, 2.55] | 0.37 / 0.00 | 54.5 [38.7, 74.1] | **2.29** [1.69, 3.23] | 0.43 / 0.05 |
| `const_t70_and_fvis_0p60` (70 Ma + $f_{\mathrm{vis}}=0.60$) | 30.4 [28.2, 32.5] | **4.11** [3.85, 4.43] | 0.00 / 0.39 | 29.3 [25.6, 32.1] | **4.27** [3.90, 4.88] | 0.00 / **0.56** |
| `lowEta_and_fvis_0p60_steady` (low-$\eta$ + $f_{\mathrm{vis}}=0.60$) | 44.8 [37.0, 53.1] | **2.79** [2.36, 3.38] | **0.81** / 0.01 | 22.7 [16.7, 32.6] | **5.50** [3.84, 7.48] | 0.10 / **0.77** |
| `lowEta_t70_and_fvis_0p60` (all three) | 27.3 [25.1, 29.0] | **4.59** [4.31, 4.98] | 0.00 / **0.93** | 19.2 [15.4, 23.6] | **6.53** [5.30, 8.14] | 0.00 / **1.00** |

This isolates two clean conclusions: (i) constant-flux finite age ($t_{\mathrm{age}} = 70$ Myr) alone places **96–98%** of posterior draws inside Ribe & Christensen (1999)'s 2.2–3.5 Mg/s range without any flux growth, yet places **0%** above Ma et al. (2026)'s 4.2 Mg/s threshold; and (ii) reaching Ma et al. (2026)'s 5.1–5.6 Mg/s requires combining mechanisms (e.g., low-$\eta$ SSC under `div_tau` plus observable-volume filtering $f_{\mathrm{vis}} = 0.60$, giving **5.50 [3.84, 7.48] Mg/s**, $\tau = 22.7$ Myr, $P_{\mathrm{Ma}} = 0.77$; or adding finite age $t_{\mathrm{age}} = 70$ Myr, giving **4.59 / 6.53 Mg/s**, $P_{\mathrm{Ma}} = 0.93\text{–}1.00$).

- **Catalog speed-scaling & regression-dilution note (Fig. 3c):** Applying $Q_{B,\mathrm{H20}}>0.1$ and $Q_{B,\mathrm{KA,geom}}>0.05$ Mg/s (excluding Easter at $0.06$ Mg/s, oceanic $n=31$), plotting $L_{\mathrm{eff}}/U$ vs $U$ mechanically yields slope $-1$ if $L_{\mathrm{eff}}$ is constant, and noisy $Q_{B,\mathrm{H20}}$ vs $Q_{B,\mathrm{KA,geom}}$ (oceanic $\rho=+0.225, p=0.224$; $\rho(V_{\mathrm{H20}},U)=-0.091, p=0.627$) induces regression dilution pulling the $\tau_{\mathrm{imp,KA}}$ slope toward $-1$ ($L_{\mathrm{eff}}$ slope $+0.204, p=0.326$). For continental swells ($n=6$), $\tau_{\mathrm{imp,KA}}$ slope is $-0.179$ ($L_{\mathrm{eff}}$ slope $+0.821, p=0.397$); for the 9 hotspots with published KA2014 Table 4 $U_{\mathrm{HS3}}$, $\tau_{\mathrm{imp,KA}}$ slope is $-0.343$ ($p=0.381$; $L_{\mathrm{eff}}=\tau_{\mathrm{imp,KA}}U_{T4}$ slope $+0.657$, $\rho(Q_{B,\mathrm{H20}}, Q_{B,\mathrm{KA,geom}})=+0.736, p=0.024$).

---

## 7. Weakest Step & Key Limitations

The **three co-primary uncertainties** are (i) **plume/plate-transit age $t_{\mathrm{age}}$ and flux history $\gamma$**, which control whether thick-lid swells reach steady-state $\tau \gg 45$ Myr ($t_{\mathrm{age}} \ge 100$ Myr) or compress into 40–55 Myr ($t_{\mathrm{age}} = 50\text{–}70$ Myr) — causing the global-flux sum to swing by $>2.5\times$ — (ii) the unmeasured **basal convective mixing horizon $Bi_{\mathrm{bg}}$** (modeled as log-uniform $[1,5]$, shifting steady old-ocean and cratonic $\tau$ by ~3× across $Bi_{\mathrm{bg}} \in [0.5, \infty]$), and (iii) the **uncalibrated structural mapping** from 2D insulating-base SSC speedup $E_{\mathrm{ssc}}(Ra_d)$ onto the 1D Robin residence time (tested in §4.1 and bracketed across five mappings in §6). Additional limitations:
1. **Per-swell underprediction of Hawaii & fast oceanic swells in steady state:** Under baseline steady-state priors ($\eta_a \in [10^{19}, 10^{20}]$, $Bi_{\mathrm{bg}} \in [1, 5]$, $f_{\mathrm{vis}} = 1$), Hawaii gives 0.88–1.18 Mg/s vs 2.9–5.6 Mg/s in 3D numerical models, forcing withdrawal of any revised global plume flux total until local $(t_{\mathrm{age}}, \gamma, \eta_a, Bi_{\mathrm{bg}}, f_{\mathrm{vis}})$ are independently constrained.
2. No 3D variable-viscosity composite diffusion-dislocation Stokes convection with decompression melting, crustal thickening, or Saffman–Taylor fingering (so finite age, low-viscosity SSC, transient flux growth, and degree 0–3 volume filtering at Hawaii remain degenerate).
3. In the 2D insulating-base Stokes suite, $t_{\mathrm{end}}=100\text{–}160$ Myr is shorter than $\tau_{\mathrm{tail}}$ (145–4709 Myr), making tail fits sensitive to late-stage SSC resolution (−9% from `84×36` to `112×48`), and the two `open_both` ridge runs lack lateral-flux bookkeeping (`cons=1.6–4.4`, excluded).
4. Individual swell parameters ($\eta_a, f_c, d, t_{\mathrm{age}}, \gamma, f_{\mathrm{vis}}$) and class-representative $h_L$ ranges are not individually inverted from local tomography/geochemistry/geochronology.

---

## 8. Reproduction

```bash
bash reproduce.sh          # ~45 s, 1 core, offline (uses archived 2D/3D CSVs)
bash reproduce.sh --full   # full rerun incl. 2D Stokes (suite, conv, basal-BC & sponge tests) & 3D lubrication (long + age curves)
```
Key files: `code/{analytical_theory,stokes2d,stokes_patch2d,stokes_sponge_test,stokes_2p5d_richter,lubrication3d,build_catalog,synthesis_model,make_figures}.py`, `data/{stokes_patch2d_suite,stokes_patch2d_conv,stokes_patch2d_robin_test,stokes_patch2d_robin_conv,stokes_patch2d_sponge_test,stokes_2p5d_richter,lubrication3d_long,lubrication3d_long_divtau,lubrication3d_age_curves,lubrication3d_conv,swells_catalog,swells_revised,per_swell_independent_comparison}.csv`, `data/synthesis_summary.json`, `figures/fig1..fig5.png`, `README.md`.

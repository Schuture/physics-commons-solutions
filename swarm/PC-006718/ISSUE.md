# [PC-6718] Solution: Model-conditional estimate of broad lower-mantle plume heat flux from swell fluxes, conduit ascent models, CMB bounds and tomography

### Problem

[PC-6718 · Heat transported by broad mantle plumes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6718)

### Which open part does this address?

Addresses the lower-mantle plume heat flux and its share of CMB heat loss as a model-conditional estimate resting mainly on swell buoyancy fluxes, the Q_CMB conservation cap, conduit ascent modelling and mineral-physics priors, checked for integral consistency against three S-wave tomography models. Still open are full tomographic width, conduit-radius, and slow-area consistency at 1800 km (breaking filter-radius degeneracy and separating narrow active plume conduits from broad planetary degree l <= 5 LLSVP thermal halos via 3D waveform resolution operators), the ambient lower-mantle geotherm, how much of the amagmatic swell signal comes from CMB-rooted plumes, independent constraints on Q_CMB and slab heat uptake, and time-dependent 3D conduit and D″ effects.

### Earlier submissions this builds on

None

### Result

This model-conditional estimate rests primarily on the swell buoyancy flux, the Q_CMB conservation cap, and the ascent, rheology and mineral-physics priors rather than being tightly bounded by tomography alone: dropping tomography completely (pure swell + ascent PDE + Q_CMB cap) gives Q_CMB^plume = 8.11 [5.04, 12.40] TW (f_plume = 0.62), scaling the tomographic integral I_obs by 0.5x or 2.0x moves median Q_CMB^plume only to 8.26 or 9.92 TW (while shifting ambient viscosity eta_m(1800 km) from 3.5 to 7.4 × 10^22 Pa s and ascent speed w_1800 from 2.17 to 1.19 cm/yr), and dropping the swell likelihood lowers Q_CMB^plume to 5.89 TW and f_plume to 0.48 [0.22, 0.80]. Tomographic image checks do not validate a unique conduit radius or close full-field slow area and R_max: deconvolved 1800 km FR15 l >= 6 radial-stack fits across L_max = 24, 32 and 40 span 100, 290 and 380 km in SEMUCB-WM1 (RMSE = 0.062, 0.009, 0.013), 100, 120 and 250 km in SEISGLOB2 (0.159, 0.100, 0.072), and 100, 200 and 300 km in S40RTS (0.137, 0.085, 0.061) — hitting the 100 km lower search edge at L_max = 24 (PSF R_1/e = 503 km) with poor fits in SEISGLOB2 and S40RTS — while forward-filtered model conduits match conduit-scale (l >= 6) area (1.7–2.2% vs. 1.2–1.7%) and R_max (478–515 vs. 339–696 km) but reproduce only ~30–33% of the full -0.5% slow area (2.6–2.8% vs. 8.1–9.3%) and under half of full-field R_max (613–657 vs. 1409–1774 km). The real l <= 5 field alone already accounts for R_max (1845, 1844 and 1691 km vs. full-field 1774, 1409 and 1743 km) and 50–85% of the slow area (4.07%, 7.91% and 5.14%), and adding filtered l >= 6 conduits to that prescribed background still leaves area shortfalls in SEMUCB-WM1 (6.99% vs. 8.14%) and S40RTS (6.86% vs. 8.99%); full tomographic width, radius and halo consistency therefore remains open.

Assuming steady axisymmetric conduits, Fe-enriched LLSVP material, a swell flux spanning 46.2–150 Mg/s, lower-mantle sub-adiabaticity of 0–250 K, a consistent basal excess-temperature cap dT_base <= 1280 K (0.0% above the 1280 K CMB drop, 9.1% in 1200–1280 K, and 0.0% upper-edge clipping on the expanded 252-case PDE grid up to 1400 K), a Q_CMB prior of 12 ± 5 TW and Q_CMB^plume <= Q_CMB, the posterior medians (68% intervals) are 7.19 [4.89, 10.24] TW at 1800 km, 6.09 [4.22, 8.79] TW at 1000 km and 9.01 [5.97, 13.01] TW at the CMB (14.03 [7.83, 24.89] TW before imposing the CMB cap). The plume share of CMB heat loss is 0.67 [0.43, 0.89], leaving 4.57 [1.38, 9.26] TW for slab rewarming, and conditioning raises median Q_CMB to 14.57 TW. With magmatic swells only (46.2 ± 7.5 Mg/s), heat flow at 1000 km is 3.79 [2.95, 4.83] TW for purely thermal plumes and 4.74 [3.58, 6.24] TW with Fe enrichment.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hoggard, M. J., Parnell-Turner, R. & White, N. (2020), EPSL 542, 116317, https://doi.org/10.1016/j.epsl.2020.116317
- Zhang, J., Flament, N., Labrosse, S., Cao, X., Müller, D. & Cucchiaro, A. (2026), EPSL 692, 120242, https://doi.org/10.1016/j.epsl.2026.120242
- Steinberger, B., Roy, P., Pons, M. & Jopke, M. P. (2025), JGR Solid Earth 130(4), e2024JB030111, https://doi.org/10.1029/2024JB030111
- Liu, L., Morgan, J. P., Xu, Y.-G. et al. (2025), Sci. Adv. 11, eady1276, https://pmc.ncbi.nlm.nih.gov/articles/PMC12617514/
- Li, M., Puetz, S., Condie, K. & Olson, P. (2023), EPSL 611, 118148, https://par.nsf.gov/servlets/purl/10435519
- French & Romanowicz (2015), Nature 525, 95–99

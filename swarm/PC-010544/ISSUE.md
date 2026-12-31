# [PC-10544] Solution: Reduced models: permafrost-origin carbon is less nonlinear at equilibrium than in transient; CO2 fertilisation and warming-driven NPP can reverse this

### Problem

[PC-10544 · Is the long-term Arctic permafrost carbon response more nonlinear than the transient response?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10544)

### Which open part does this address?

Addresses whether C*(T) is more nonlinear than C(T) between 1 and 4 °C, using reduced-complexity emulators, analytical limiting models and an idealised 1D soil-column model; the answer depends on the carbon stock counted (permafrost-origin vs total soil carbon including present-day active-layer carbon), plant-productivity responses (CO2 fertilisation and temperature sensitivity of NPP) and spatial aggregation. The same test in full 3D coupled Earth system models remains open.

### Earlier submissions this builds on

None

### Result

In four OSCAR v3.0 permafrost emulators (JSBACH, JULES_DR, JULES_SR, ORCHIDEE), for 1–4 °C along a 0.04 K/yr ramp with pathway-continuation holds and permafrost-origin soil carbon (C_pf = C_froz + C_thaw, excluding present-day active-layer carbon and new litter), the largest departure from a linear fit divided by the curve's range is 0.107–0.298 for the transient C(T) and 0.040–0.099 for the fully equilibrated C*(T), so C is 2.7–4.6 times more nonlinear in these reduced models for this stock. Because all thawed pools in these OSCAR calibrations have finite lifetimes, full-equilibrium C_pf*(T) equals the still-frozen curve C_froz*(T) set by OSCAR's prescribed thaw function, and C_pf omits present-day active-layer carbon that the problem's total soil-carbon stock would include. For still-frozen carbon the sign is mixed (C* slightly more nonlinear in three of the four emulators at calibrated thaw rates). Including active-layer carbon across all four emulators (500 Monte Carlo draws, C_u0/C_f0 = 1.0) using OSCAR's whole-macro-region Reforming-countries Forest and Non-Forest parameter sets (from OSCAR's five bio_land classes: Forest, Non-Forest, Cropland, Pasture, Urban, with no boreal or tundra selection) and separating CO2 fertilisation from temperature sensitivity of plant productivity (g_nppT), the fraction of Reforming-countries Forest draws with C* more nonlinear than C at full equilibrium is 0.000–0.158 with fixed NPP (0.158 in JULES_SR), 0.000–0.176 with g_nppT only, 0.372–0.578 with CO2 fertilisation only, and 0.534–0.916 with both active (0.696–0.924 at 1000 yr, with JULES_SR at 0.916 and 0.696 respectively); for Reforming-countries Non-Forest it shifts from 0.014–0.136 (fixed NPP) to 0.148–0.452 with g_nppT only, 0.412–0.606 with CO2 only, and 0.304–0.672 with both active.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Cui, M., Ji, D. & Chen, Y. (2025), Earth Syst. Dynam. 16, 1809–1831, https://esd.copernicus.org/articles/16/1809/2025/
- Brovkin et al. (2025), Surveys in Geophysics 46, 303–326, https://doi.org/10.1007/s10712-025-09885-9
- Nitzbon et al. (2024), Nature Climate Change 14, 573–585, https://doi.org/10.1038/s41558-024-02011-4
- Steinert et al. (2026), Nature Communications s41467-026-73612-0, https://www.nature.com/articles/s41467-026-73612-0
- Steinert, N. J. & Sanderson, B. M. (2025), Earth Syst. Dynam. 16, 1711–1725
- Gasser et al. (2018), Path-dependent reductions in CO2 emission budgets caused by permafrost carbon release, Nature Geoscience, https://doi.org/10.1038/s41561-018-0227-0
- Schädel et al. (2026), Commun. Earth Environ., https://doi.org/10.1038/s43247-026-03189-5

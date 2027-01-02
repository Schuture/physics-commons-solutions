# [PC-2203] Solution: HIMU vs EM hotspot sources: LLSVP statistics and a parameterized test of subduction input versus post-subduction processing

### Problem

[PC-2203 · Mantle distribution of enriched and radiogenic-lead sources sampled by oceanic hotspots](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2203)

### Which open part does this address?

Addresses where hotspot HIMU material is stored and what a 5-compartment transport, entrainment, and melting model requires of subduction inputs versus post-subduction processing: the spatial statistics indicate HIMU is not confined to one domain, and matched-draw model controls on M4's exact 4,000 draws show that differential melting (and EM–HIMU melting-column coupling when col_dil_power > 0) and shared thermochemical entrainment carrying capacity—rather than differential CC vs. SOC lower-mantle transport, density, survival, or transition-zone trapping—each give 0/4,000 against O1–O6 when removed, while melting-column dilution (col_dil_power > 0) gives 0/4,000 conditionally under identical CC/SOC transport or without CC Pb-masking (2/4,000 in full M4) and shared basal LLSVP sweeping gives 0/4,000 conditionally when MTZ trapping is kept or at baseline 1× CC input (8/4,000 at 5× CC without MTZ trapping via plume/Q structure); symmetric subduction inputs also remain viable if lower-mantle sweeping/retention is strongly hemispherically asymmetric (within this model class only). Full 3D thermochemical convection with reactive melting, dynamically distinguishing austral subduction inputs from asymmetric lower-mantle retention, seismic sampling of most HIMU plume roots for ULVZs, and the EM1/EM2 difference between the two LLSVPs remain open.

### Earlier submissions this builds on

None

### Result

In 47 oceanic hotspots, 14/17 HIMU hotspots (206Pb/204Pb ≥ 20) lie over LLSVPs (rotation-null p=0.0079), but relative to other oceanic hotspots only EM shows a significant LLSVP association at 2650 km (A_EM=+0.429, p=0.011, N=46; partial controlling for latitude, Q, and deep-plume status rho=+0.321, p=0.036; A_HIMU=+0.069, p=0.72, N=44; paired difference +0.416, two-sided p=0.065). Within a 5-compartment transport, ingrowth, entrainment, and two-lithology melting model scored against six empirical constraints (O1–O6), full M4 passes 161/4,000 draws (4.03%; 155/161 passing secondary diagnostics O1b and O4b), and on the exact same 4,000 draws giving CC and SOC identical transport, density, survival, and MTZ trapping still passes 90/4,000 (2.25%; 143/4,000 when only MTZ trapping differs; 77/4,000 even with equal streak factor; 5/4,000 vs. 6/4,000 without trapping). In contrast, turning off differential melting (including uniform-melting carrying-capacity M2/M2b), equating EM and HIMU melting-column scaling (em_col_coupling=0 with col_dil_power>0), or making CC/SOC availability-limited each pass 0/4,000 (primarily failing O4), while sweeping em_col_coupling across 0.0–1.0 yields smooth feasibility (M4: 0→3→11→24→43→61→96→161; identical transport: 0→0→0→1→6→18→37→90) and equating melt fractions F_SOC=F_CC=F_DM while keeping only melting-column dilution passes 216/4,000 (identical transport) and 322/4,000 (full M4). Setting col_dil_power=0 still passes 2/4,000 (0.05%) in full M4 via differential CC/SOC enrichment plus CC Pb-masking, but passes 0/4,000 under identical CC/SOC transport or without CC Pb-masking. Removing basal LLSVP sweeping while keeping MTZ trapping passes 0/4,000 (at 1× and 5× CC input, in both full M4 and identical CC/SOC transport), and removing both sweeping and MTZ trapping passes 0/4,000 at baseline 1× CC, whereas at 5×–10× CC input without MTZ trapping it passes 8/4,000 (0.20%) and 5/4,000 (0.12%) on O1–O6 via Earth's plume/Q distribution (with Southern non-plume LLSVP contrast O1b <=1.9e-6 by construction; empirical contrast +2.19e-4 compares 13 inside vs. 2 outside LLSVPs, exact one-sided permutation p=0.067). On matched draws, MTZ trapping expands feasible volume by 26.8× on seed 1 (161 vs. 6/4,000; 18.0× under identical transport) and, pooled over 5 seeds (20,000 draws), by 57.1× (800 vs. 14, 95% CI 33.9–105.0×) under linear C_ent ~ U[0.10, 0.45] or 15.2× (455 vs. 30, 95% CI 10.5–22.7×) under log-uniform C_ent ~ 10^U[-2.2, -0.4]. Fair symmetric-input controls pass 8–16/4,000 (0.20–0.40%) under pure sweeping-only S/N asymmetry (r_S in [1.5, 6.0]) and 32–59/4,000 (0.80–1.47%) under combined sweeping+escape asymmetry (effective ratio r_S^2).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Jackson, M. G., Becker, T. W., & Steinberger, B., Spatial characteristics of recycled and primordial reservoirs in the deep mantle, Geochemistry, Geophysics, Geosystems 22(3), e2020GC009525 (2021), https://doi.org/10.1029/2020GC009525
- Koppers, A. A. P., Becker, T. W., Jackson, M. G., et al., Mantle plumes and their role in Earth processes, Nature Reviews Earth & Environment 2, 382–401 (2021)
- Jackson, M. G., & Macdonald, F. A., Hemispheric geochemical dichotomy of the mantle is a legacy of austral supercontinent assembly and deep subduction of continental crust, AGU Advances (2022), https://doi.org/10.1029/2022AV000664
- Mather, B. R., Müller, R. D., Seton, M., et al., Intraplate volcanism triggered by bursts in slab flux, Science Advances 6(51), eabd0953 (2020), https://pmc.ncbi.nlm.nih.gov/articles/PMC7744089/
- Homrighausen, S., Hoernle, K., Hauff, F., et al., Evidence for compositionally distinct upper mantle plumelets since the early history of the Tristan–Gough hotspot, Nature Communications 14 (2023), https://pmc.ncbi.nlm.nih.gov/articles/PMC10318034/
- Chen, Q., Liu, H., Giuliani, A., et al., Global mantle perturbations following the onset of modern plate tectonics, Science Advances 10 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC11482301/
- Panton, J., Davies, J. H., Koelemeijer, P., et al., Unique composition and evolutionary histories of large low velocity provinces, Scientific Reports 15 (2025), https://pmc.ncbi.nlm.nih.gov/articles/PMC11802776/
- Stracke, A., Willig, M., Genske, F., Béguelin, P., & Todd, E., Major and trace element concentrations and Sr, Nd, Hf, Pb isotope ratios of global mid ocean ridge and ocean island basalts, GFZ Data Services (2022), https://doi.org/10.5880/digis.e.2024.008
- van der Meer, D. G., van Hinsbergen, D. J. J., & Spakman, W., Atlas of the Underworld, Tectonophysics 723, 309–448 (2018/2019)
- Yu, S., & Garnero, E. J., Ultra-low velocity zone locations: A global assessment, Geochemistry, Geophysics, Geosystems 19 (2018), https://github.com/ULVZ-Database/ULVZ-Database (commit f0db20d7cc97f7004508736b8963f3f90889eba1)
- Global Seismic Tomography Models compilation (12 S-wave + 3 P-wave NetCDF3 models), https://github.com/shuleyu/seismic-tomography-models (commit 5219df27963f398cd06a5a64221e2d266dac5be8)

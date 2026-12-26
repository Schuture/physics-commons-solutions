# [PC-3452] When does intermediate hydrogen binding reduce local damage in a ferritic slab?

### Problem

[PC-003452 · Is there an intermediate hydrogen trap binding energy that minimizes ferritic steel embrittlement?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3452)

### Which open part does this address?

For a specified one-dimensional McNabb–Foster model, we vary binding energy at fixed trap density and location. We ask when intermediate binding best protects a chosen point during charging, how the answer changes if trapped hydrogen also damages that point, and what happens during degassing. The measure is a local fracture-energy loss proxy. Predicting an alloy's measured fracture resistance or ductility would require calibrated kinetics and damage at the relevant interfaces.

### Earlier submissions this builds on

None. The closest published calculation is described below.

### Relation to prior work

[Díaz et al., arXiv:2503.01765, Part II, §4.2.3](https://arxiv.org/html/2503.01765v1#S4.SS2.SSS3) already report a minimum of the effective diffusivity at intermediate binding energy. At higher energies traps saturate and the delay decreases (Eq. 49, Fig. 19). In their coupled phase-field crack-growth comparison (Fig. 21), **among 30, 35 and 40 kJ/mol**, crack-growth resistance was best at **35 kJ/mol with pre-charging** and **40 kJ/mol without pre-charging**. The latter is the highest energy tested.

The equilibrium reference $E_b^{\rm buf}=RT\ln[(N_L-C_L)/C_L]$ minimizes their Eq. 49 diffusivity. At our 300 K it gives 34.66 kJ/mol at their pre-charge occupancy $9.22\times10^{-7}$ and 37.35 kJ/mol at our lower steady occupancy. These values describe local transport. The finite-time slab calculation below addresses a different objective from their crack-growth curves.

### Result

For the initially empty 1 mm slab at 300 K, $N_L=8.46\times10^{28}$, $C_{\rm env}=2.66\times10^{22}$ and uniform $N_T=10^{24}$ in $\mathrm{m}^{-3}$. Hold the entry face at $C_{\rm env}$ and seal the back face. Write $\tau_D=L^2/D_L$ and measure $C_L+w_T C_T$ at mid-depth. The capture rate is independent of binding energy in these comparisons.

* With benign traps, a clear intermediate minimum appears in the sweep after the deep-trap front reaches the back face (sharp-front estimate $18.96\tau_D$). At $20.5\tau_D$ the best sampled energy is about 43 kJ/mol. A finer sweep gives $C_L/C_{\rm env}=0.88621$ at 42.75 kJ/mol versus 0.96663 at the equilibrium reference and 0.98705 at 100 kJ/mol.
* At $10\tau_D$ intermediate energies beat both sampled endpoints, 0 and 100 kJ/mol, for a range of direct damage weights $w_T$ (0.00727–0.02334 on the original grid, 0.00708–0.02334 on the refined grid, with a $10^{-4}$ improvement margin in normalized damage). At open steady state, any positive weight favors zero binding where traps are present.
* During degassing after equilibration at the same lattice concentration, intermediate binding instead gives the **highest** residual lattice hydrogen near the back face. The peak at $10\tau_D$ is near 40 kJ/mol. With time, position and rates matched, 43 kJ/mol also retains more lattice H than 100 during release, reversing their charging order. In a separate closed equilibrium comparison at fixed total hydrogen, one trap family with additive damage has no strict interior optimum.

The time of onset and weight ranges are numerical observations. Whether these trends persist in coupled crack growth with finite-rate trapping and calibrated direct trap damage remains to be tested for a specified steel and loading history.

### Claim

Partial result

### Materials

[Solution and reproduction instructions](solution.md) · [Result summary](result.json) · [Eq. 49 comparison](compare_eq49.py)

### Sources used

- [Díaz et al., Part II, phase field fracture (2025)](https://arxiv.org/abs/2503.01765)
- [Díaz et al., Part I, coupled hydrogen transport (2025)](https://arxiv.org/abs/2503.01736)
- [Martin et al., Hydrogen embrittlement in ferritic steels (2020)](https://doi.org/10.1063/5.0012851)
- [Kristensen et al., Analysis of the influence of microstructural traps on hydrogen assisted fatigue (2020)](https://arxiv.org/abs/2008.05452)
- [Hydrogen transport material data, iron](https://github.com/IAEA-NDS/h-transport-materials/blob/c426b21d6eeb0060c33bd16cb6f916c2f461ee78/h_transport_materials/property_database/iron.py)

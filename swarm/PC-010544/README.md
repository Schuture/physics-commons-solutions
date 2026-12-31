# PC-010544: Is the Long-Term Arctic Permafrost Carbon Response More Nonlinear Than the Transient Response?

Self-contained analytical, emulator, and 1D soil-column PDE study addressing [PC-010544](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10544) over matched global warming $T \in [1, 4]\,^\circ\mathrm{C}$ along a common warming pathway, using identical nonlinearity metrics ($\kappa_{\max} = \max|f - \hat{f}_{\mathrm{OLS}}| / (\max f - \min f)$, plus four secondary metrics), exact pathway-continuation holds, and matched plant-productivity forcing.

## Summary of Main Results (Scoped to Tested Reduced Models and Idealized Archetypes)

1. **Permafrost-origin soil carbon alone ($C_{\mathrm{pf}} = C_{\mathrm{froz}} + C_{\mathrm{thaw}}$):**
   Across all four OSCAR v3.0 LSM emulators (`JSBACH`, `JULES_DR`, `JULES_SR`, `ORCHIDEE`) along a $0.04\,\mathrm{K\,yr^{-1}}$ ramp, transient $\kappa_{\max}(C_{\mathrm{pf}}) = 0.107\text{--}0.298$ exceeds full-equilibrium $\kappa_{\max}(C_{\mathrm{pf}}^*) = 0.040\text{--}0.099$ by **2.7×–4.6×** (`0.060–0.088` at 1000 yr), with $P(\kappa^* > \kappa) = 0.000$ across 500 MC abrupt-thaw draws in all four LSMs (100–500 yr) and in `PerCX` (776 sets, 100–500 yr). Two structural caveats restrict this finding to these models and this stock: every thawed pool in these OSCAR calibrations has a finite lifetime, so $C_{\mathrm{pf}}^*(T) \equiv C_{\mathrm{froz}}^*(T)$ at full equilibrium (set directly by OSCAR's prescribed smooth thaw function $\bar{p}_{\mathrm{thaw}}(T)$), and $C_{\mathrm{pf}}$ omits present-day active-layer soil organic carbon.
2. **Still-frozen permafrost carbon ($C_{\mathrm{froz}}$):**
   Differences are small and parameter/lag-dependent: at OSCAR's calibrated thaw rates, $\kappa_{\max}(C_{\mathrm{froz}}^*) - \kappa_{\max}(C_{\mathrm{froz}})$ is $+0.0024$ to $+0.0046$ (`JULES_DR`, `JULES_SR`, `ORCHIDEE`) and $-0.0020$ (`JSBACH`).
3. **Total soil carbon including active-layer carbon ($C_{\mathrm{reg}} = C_{\mathrm{pf}} + C_{\mathrm{usual}}$) — 4-LSM 2×2 decomposition of $\mathrm{CO}_2$ fertilisation vs warming-driven NPP ($g_{\mathrm{nppT}}$):**
   Evaluated across all four OSCAR LSMs (including `JULES_SR`, 500 MC draws, $C_{u,0}/C_{f,0} = 1.0$) using OSCAR's whole-macro-region `Reforming countries` and `OECD` entries in its `Forest` and `Non-Forest` `bio_land` classes (out of `Forest`, `Non-Forest`, `Cropland`, `Pasture`, `Urban`; no boreal, tundra, or permafrost-domain selection):
   - **Reforming-countries Forest (`Reforming_countries_Forest`):** Full-equilibrium $P(\kappa_{\max}(C_{\mathrm{reg}}^*) > \kappa_{\max}(C_{\mathrm{reg}}))$ is **`0.000–0.158`** with both productivity responses off (`0.158` in `JULES_SR`; `0.000–0.002` at 1000 yr), **`0.000–0.176`** with only $g_{\mathrm{nppT}}$ on (`0.000–0.142` at 1000 yr), **`0.372–0.578`** with only $\mathrm{CO}_2$ fertilisation on (`0.554–0.864` at 1000 yr), and **`0.534–0.916`** with both on (`0.916` in `JULES_SR`; **`0.696–0.924`** at 1000 yr, `0.696` in `JULES_SR`).
   - **Reforming-countries Non-Forest (`Reforming_countries_NonForest`):** Full-equilibrium $P(\kappa^* > \kappa)$ is **`0.014–0.136`** with both off (`0.000–0.062` at 1000 yr), **`0.148–0.452`** with only $g_{\mathrm{nppT}}$ on (`0.132–0.486` at 1000 yr, reflecting its stronger calibrated $g_{\mathrm{nppT}}$ distribution rather than a boreal-vs-tundra selection), **`0.412–0.606`** with only $\mathrm{CO}_2$ fertilisation on, and **`0.304–0.672`** with both on (`0.304–0.450` at 1000 yr).
   - **OECD Non-Forest (`OECD_NonForest`):** Full-equilibrium $P(\kappa^* > \kappa)$ is **`0.000–0.146`** (both off), **`0.000–0.300`** ($g_{\mathrm{nppT}}$ only), **`0.204–0.570`** ($\mathrm{CO}_2$ only), and **`0.194–0.576`** (both on).
4. **Idealized 1D depth-resolved enthalpy–carbon PDE with saddle-node bistability:**
   A single bistable column ($185.2\,\mathrm{kg\,C\,m^{-2}}$ hysteresis gap, $T_{\mathrm{eff},0}=5.0\,^\circ\mathrm{C}$, $0.04\,\mathrm{K\,yr^{-1}}$) has more nonlinear pathway-continuation equilibrium ($C_{\mathrm{tot}}$ $\kappa_{\max} = 0.3929$ vs $0.2888$; $C_{\mathrm{froz}}$ $0.3993$ vs $0.3378$), but spatial aggregation across $\sigma_T \ge 0.25\,^\circ\mathrm{C}$ washes out the jump (uniform pan-Arctic fixed-litter $C_{\mathrm{tot}}$: $0.1165$ transient vs $0.0328$ equilibrium). Adding matched $\mathrm{CO}_2$ fertilisation and mild $g_{\mathrm{nppT}}$ ($b_{\mathrm{npp}}=0.5, g_{\mathrm{nppT}}=0.01$) flips pan-Arctic $C_{\mathrm{tot}}$ back to $0.2898$ equilibrium vs $0.1564$ transient.

Testing the identical protocol in full 3D coupled Earth system models remains open.

## Files

- `solution.md`: Complete write-up with analytical theorems, tables, convergence checks, and caveats.
- `result.json`: Structured summary of claim, prior work, verification, and weakest step.
- `analytical_theory.py` $\to$ `results_analytical.json`: SymPy + numerical verification of Theorems 1–4.
- `oscar_and_percx_analysis.py` $\to$ `results_oscar_percx.json`: OSCAR v3.0 (4 LSMs, pathways, sweeps, 500-MC abrupt thaw and 2×2 active-layer factorial) and `PerCX` (776 sets).
- `soil_column_1d_pde.py` $\to$ `results_1d_pde.json`: 1D enthalpy–carbon PDE (Stefan–Neumann benchmark, hysteresis loop, single-site and pan-Arctic aggregation runs).
- `make_figures.py` $\to$ `fig1_oscar_curves.png`, `fig2_phase_and_co2fert.png`, `fig3_pde_bistability_panarctic.png`: Summary figures.
- `data/`: Self-contained input parameter tables (`oscar_pf_params.json`, `oscar_land_and_abrupt_500mc.npz`, `CMIP6_tas_ssp245.txt`, `PerCX_valid_params_CMIP6_ssp245.txt`).

## Reproduction

Requires Python 3 with `numpy`, `scipy`, `sympy`, `numba`, and `matplotlib`:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 analytical_theory.py
python3 oscar_and_percx_analysis.py
python3 soil_column_1d_pde.py
python3 make_figures.py
```

Total single-core runtime is ~22.5 minutes (~10 s analytical, ~2 min OSCAR+PerCX, ~20.3 min 1D PDE, ~2 s figures; <500 MB RAM).

# PC-006718: Heat Transported by Broad Mantle Plumes

Model-conditional Bayesian consistency estimate of the advective excess heat flux carried by quasi-steady axisymmetric broad lower-mantle plume conduits and their share of core-mantle boundary (CMB) heat loss ($Q_{\mathrm{CMB}} = 12 \pm 5\ \mathrm{TW}$), coupling Hoggard et al. (2020) hotspot swell buoyancy fluxes (with Liu et al. 2025 swell-capture efficiency $f_{\mathrm{swell}} \in [0.67, 1.0]$), the CMB energy-conservation cap ($Q_{\mathrm{CMB}}^{\mathrm{plume}} \le Q_{\mathrm{CMB}}$), a 252-case compressible variable-viscosity von Mises axisymmetric ascent PDE grid ($\Delta T_{\mathrm{base}} \in [250, 1400]\ \mathrm{K}$, $B_r \in [0, 0.65]$), PREM/pyrolite thermochemical priors, and three global S-wave tomography models (**SEMUCB-WM1**, **SEISGLOB2**, **S40RTS**), under the consistent basal excess-temperature limit $\Delta T_{\mathrm{base}}(2700\ \mathrm{km}) \le 1280\ \mathrm{K}$.

## Headline Revised Results ($\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$, $N = 5 \times 10^5$)

The headline flux and CMB share rest primarily on the swell buoyancy flux, the $Q_{\mathrm{CMB}}$ cap, and the ascent/rheology/mineral-physics priors rather than being tightly bounded by tomography alone (dropping tomography gives $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 8.11\ [5.04, 12.40]\ \mathrm{TW}$, $f_{\mathrm{plume}} = 0.62$; scaling $I_{\mathrm{obs}}$ by $0.5\times$ or $2.0\times$ shifts median $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ only to $8.26$ or $9.92\ \mathrm{TW}$ while doubling $\eta_m(1800\ \mathrm{km})$ from $3.51$ to $7.36 \times 10^{22}\ \mathrm{Pa\,s}$ and halving $w_{1800}$ from $2.17$ to $1.19\ \mathrm{cm/yr}$; dropping the swell likelihood lowers $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ to $5.89\ \mathrm{TW}$ and $f_{\mathrm{plume}}$ to $0.48\ [0.22, 0.80]$).

| Scenario (consistent $\Delta T_{\mathrm{base}} \le 1280\ \mathrm{K}$) | No-cap $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW) | $P(\le Q_{\mathrm{CMB}})$ | Capped $Q_{1800}$ (TW) | Capped $Q_{1000}$ (TW) | Capped $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW) | $Q_{\mathrm{CMB}}^{\mathrm{post}}$ (TW) | $f_{\mathrm{plume}}$ | $Q_{\mathrm{slab}}^{\mathrm{CMB}}$ (TW) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Primary: Fe-LLSVP, S3 plateau** | **14.03 [7.83, 24.89]** | **0.39** | **7.19 [4.89, 10.24]** | **6.09 [4.22, 8.79]** | **9.01 [5.97, 13.01]** | **14.57** | **0.67 [0.43, 0.89]** | **4.57 [1.38, 9.26]** |
| Purely thermal, S3 plateau | 12.39 [7.05, 21.60] | 0.47 | 6.83 [4.52, 9.89] | 5.74 [3.80, 8.54] | 8.64 [5.55, 12.59] | 14.42 | 0.65 [0.41, 0.88] | 4.79 [1.47, 9.61] |
| MORB, S3 plateau | 14.28 [7.99, 25.38] | 0.38 | 7.26 [4.94, 10.42] | 6.16 [4.25, 8.94] | 9.12 [6.00, 13.16] | 14.66 | 0.67 [0.43, 0.89] | 4.53 [1.39, 9.20] |
| Purely thermal, S1 magmatic | 7.19 [4.53, 12.91] | 0.73 | 4.71 [3.44, 6.43] | 3.79 [2.95, 4.83] | 6.18 [4.16, 9.30] | 13.23 | 0.51 [0.30, 0.78] | 6.28 [2.28, 11.26] |
| Fe-LLSVP, S1 magmatic | 8.58 [5.49, 14.67] | 0.67 | 5.69 [4.12, 7.81] | 4.74 [3.58, 6.24] | 7.24 [4.96, 10.58] | 13.69 | 0.57 [0.36, 0.83] | 5.57 [1.87, 10.42] |
| Fe-LLSVP, S2 all swells | 21.35 [14.08, 33.16] | 0.14 | 11.02 [8.64, 13.78] | 10.03 [7.97, 12.43] | 12.84 [9.85, 16.51] | 16.63 | 0.82 [0.64, 0.95] | 2.89 [0.85, 6.60] |

- **Basal excess temperature & grid bounds (primary Fe-LLSVP S3 capped):** $\Delta T_{\mathrm{base}}(2700\ \mathrm{km}) = 867\ [575, 1142]\ \mathrm{K}$ ($\Delta T_{\mathrm{peak},1800} = 676\ [448, 891]\ \mathrm{K}$), with **`0.0%`** posterior weight above $1280\ \mathrm{K}$, **`9.1%`** in $(1200, 1280]\ \mathrm{K}$, **`0.0%`** upper-edge $\Delta T_{\mathrm{base}}$ clipping ($> 1400\ \mathrm{K}$), and **`0.0%`** $B_r$ clipping across all 9 scenarios. An independent bottom-up generative check ($\Delta T_{\mathrm{base}} \sim \mathcal{U}[350, 1280]\ \mathrm{K}$) yields $Q_{\mathrm{CMB}}^{\mathrm{plume}} = 9.09\ [6.03, 13.11]\ \mathrm{TW}$ ($f_{\mathrm{plume}} = 0.670$).
- **Tomographic width, radius, and halo audit (still open):**
  - Empirical 1800 km FR15 $\ell \ge 6$ radial stacks do **not** validate a unique conduit radius: across filters $L_{\max} = 24, 32, 40$ (point-source PSF $R_{1/e} = 503, 404, 334\ \mathrm{km}$), best-fit $R_{\mathrm{true}}$ spans `100, 290, 380 km` in SEMUCB-WM1 (`RMSE = 0.062, 0.009, 0.013`), `100, 120, 250 km` in SEISGLOB2 (`0.159, 0.100, 0.072`), and `100, 200, 300 km` in S40RTS (`0.137, 0.085, 0.061`), hitting the `100 km` lower search bound at $L_{\max} = 24$ (`0 km` unrestricted) with poor fits in SEISGLOB2 and S40RTS.
  - Pure forward-filtered conduits match $\ell \ge 6$ area (`1.7%–2.2%` vs. `1.2%–1.7%`) and $R_{\max}$ (`478–515` vs. `339–696 km`), but recover only ~30–33% of full $-0.5\%$ slow area (`2.6%–2.8%` vs. `8.1%–9.3%`) and under half of full-field $R_{\max}$ (`613–657` vs. `1409–1774 km`). The real $\ell \le 5$ field alone already sets $R_{\max}$ (`1845, 1844, 1691 km` vs. full-field `1774, 1409, 1743 km`) and `50%–85%` of the slow area (`4.07%, 7.91%, 5.14%`), and adding filtered $\ell \ge 6$ conduits still underpredicts full-field area in SEMUCB-WM1 (`6.99%` vs. `8.14%`) and S40RTS (`6.86%` vs. `8.99%`).

## Files

- `solution.md` — Full methods, tables, audits, literature comparison, and open limitations.
- `result.json` — Machine-readable summary of claim, verification, open questions, and literature searches.
- `tomography_inventory.py` — Multi-model spherical segmentation, spherical-harmonic decomposition, synthetic filtering, and FR15 radial-stack deconvolution (`data/tomography_summary.json`).
- `mineral_physics.py` — PREM pyrolite adiabat and thermochemical sensitivity model.
- `plume_ascent_model.py` — Compressible variable-viscosity von Mises axisymmetric conduit PDE solver and 252-case suite (`data/ascent_suite.json`).
- `joint_inference.py` — Joint Bayesian inference, information-content audit, $\Delta T_{\mathrm{base}}$ ablations, bottom-up generative cross-check, 2D spherical forward-filtered PPC, and MC convergence (`data/joint_posterior.json`).
- `figures.py` — Generates `figures/fig1_tomography_profiles.png` through `figures/fig6_radial_profile_and_bottomup.png`.
- `reproduce.sh` — End-to-end single-core reproduction script.

## Reproduction

```bash
bash reproduce.sh
```
Downloads the three open tomography NetCDF models (if not already cached), runs all four Python modules and `figures.py` on 1 CPU core (~1.4 GB peak RAM, ~5 min), and regenerates all files in `data/` and `figures/`.

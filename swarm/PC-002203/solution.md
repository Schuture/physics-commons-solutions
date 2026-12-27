# PC-002203: Mantle Distribution of Enriched (EM) and Radiogenic-Lead (HIMU) Sources Sampled by Oceanic Hotspots

## 1. Executive Summary & Main Claim

We address the open question posed by Jackson et al. (2018b, 2021) and restated in Koppers et al. (2021): *Where is the high-$^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$ (HIMU) material sampled by oceanic hotspots stored, what accounts for its spatial decoupling from low-$^{143}\mathrm{Nd}/^{144}\mathrm{Nd}$ enriched mantle (EM) hotspots, and can this separation be explained by differential subduction inputs of oceanic vs. continental crust alone, or does it require post-subduction mantle transport, segregation, or retention?*

By combining (i) global spherical spatial statistics across the 47 oceanic hotspots of Jackson et al. (2021; `doi:10.26022/IEDA/111810`), 4,549 ocean-island basalt (OIB) samples from Stracke et al. (2022; `doi:10.5880/digis.e.2024.008`), 12 global S-wave and 3 P-wave 3D seismic tomography models (`shuleyu/seismic-tomography-models`), 100 mapped subducted slabs from the Atlas of the Underworld (van der Meer et al., 2018/2019), and 96 Fresnel-zone grids from the global ULVZ database (Yu & Garnero, 2018) with (ii) a coupled 5-compartment age-resolved transport, radiogenic-ingrowth, thermochemical plume entrainment, and two-lithology melting model, we establish three quantitative findings:

1. **Two-Level Empirical Resolution of Where HIMU Is Stored (Resolving Unconditional vs. Conditional LLSVP Geography):**
   - **Unconditionally on the core–mantle boundary (CMB) sphere** (tested against $N_{\mathrm{rot}} = 10^5$ Haar-uniform $\mathrm{SO}(3)$ rotations), HIMU oceanic hotspots ($^{206}\mathrm{Pb}/^{204}\mathrm{Pb} \ge 20.0$, $N=17$) are **strongly concentrated over the African and Pacific LLSVPs**: $14/17$ ($82.4\%$, $p_{\mathrm{SO(3)}} = 0.0079$) lie inside the 12-model Cottaar & Lekić–style $k$-means LLSVP consensus footprint (vote $\ge 6/12$, covering $31.2\%$ of CMB area), with mean lower-mantle shear-velocity anomaly $\overline{\delta v}_{S,2650} = -1.44\,\sigma$ ($p_{\mathrm{SO(3)}} = 2\times 10^{-5}$). Deep-plume HIMU hotspots are $100\%$ ($11/11$, $p_{\mathrm{SO(3)}} = 0.0034$) rooted in LLSVPs across all four independent seismic plume classifications (`J21`, `FR15`, `B1`, `B2`), with $\overline{\delta v}_{S,2650} = -1.74\,\sigma$, indistinguishable from EM-only hotspots ($-1.71\,\sigma$).
   - **Conditioned on the oceanic hotspot population** (which itself clusters $80.9\%$ over LLSVPs, $p_{\mathrm{SO(3)}} = 0.0009$), EM exhibits a statistically significant excess correlation with lower-mantle LLSVP shear velocity across all 12 S-wave models ($A_{\mathrm{EM}} = +\rho(^{143}\mathrm{Nd}/^{144}\mathrm{Nd}, \delta v_{S,2650}) = +0.429$ on $N=46$ [$A_{\mathrm{EM}}^{(44)} = +0.485$ on the $N=44$ Nd–Pb common subset], $p_{\mathrm{SO(3)},2\mathrm{s}} = 0.0106$, exact 180-step latitude-preserving zonal shift $p_{\mathrm{Zonal},2\mathrm{s}} = 0.0167$ [$3/180$]; lower-mantle 2000–2800 km composite $A_{\mathrm{EM}} = +0.444$, $p_{\mathrm{SO(3)},2\mathrm{s}} = 0.0083$, $p_{\mathrm{Zonal},2\mathrm{s}} = 0.0056$ [$1/180$]), which survives controlling for latitude and buoyancy flux ($\rho_{\mathrm{partial}} = +0.426$, $p = 0.0039$). In sharp contrast, HIMU shows **zero conditional LLSVP gradient** ($A_{\mathrm{HIMU}} = -\rho(^{206}\mathrm{Pb}/^{204}\mathrm{Pb}, \delta v_{S,2650}) = +0.069$, $p_{\mathrm{SO(3)},2\mathrm{s}} = 0.715$; paired difference $\Delta A = A_{\mathrm{EM}}^{(44)} - A_{\mathrm{HIMU}}^{(44)} = 0.485 - 0.069 = +0.416$ at 2650 km [$p_{\mathrm{SO(3)},1\mathrm{s}} = 0.0339$, $2\mathrm{s} = 0.0654$], $+0.473$ at 2000 km [$p_{\mathrm{SO(3)},2\mathrm{s}} = 0.0484$], $+0.443$ on the 12-model LLSVP vote map [$p_{\mathrm{SO(3)},2\mathrm{s}} = 0.0492$]), occurring at statistically indistinguishable rates inside LLSVPs ($15/38 = 39.5\%$ under `J21 dist <= 500 km`, $14/36 = 38.9\%$ under `VoteKM >= 6/12`) and outside LLSVPs ($2/6 = 33.3\%$ and $3/8 = 37.5\%$, Fisher $p = 1.00$), and in both hemispheres (at consistent advected CMB-root latitude: $5/10 = 50.0\%$ north of $16^\circ\mathrm{N}$ vs. $12/34 = 35.3\%$ south; at surface latitude: $41.7\%$ vs. $37.5\%$; $\rho(^{206}\mathrm{Pb}/^{204}\mathrm{Pb}, \mathrm{lat}_{\mathrm{CMB}}) = +0.080$, $p=0.61$). Crucially, both far-from-LLSVP HIMU hotspots (`Bermuda`, $^{206}\mathrm{Pb}/^{204}\mathrm{Pb} = 21.73$; `Baja/Guadalupe`, $20.30$) are classified as `no plume` in every seismic plume catalog that evaluates them (`Baja` in all four catalogs `J21`/`FR15`/`B1`/`B2`; `Bermuda` in `J21`/`FR15`, not evaluated in `B1`/`B2`), whereas EM vanishes outside `J21` LLSVPs ($0/6 = 0.0\%$; $1/9 = 11.1\%$ outside `VoteKM >= 6/12`, solely `Tasmandit/Tasman Central` at `dist = +205 km`) and north of $16^\circ\mathrm{N}$ ($0/10 = 0.0\%$).
   - **Empirical Inconsistency with Single-Locus HIMU Storage Hypotheses:** Within LLSVPs ($N=38\text{–}40$), neither EM nor HIMU correlates with signed or unsigned distance to LLSVP margins ($|\rho| \le 0.056$, $p \ge 0.73$), inconsistent with global extrapolation of South Atlantic EM-margin vs. HIMU-interior zonation. Globally, HIMU shows zero positive correlation with present-day (0–300 Ma) Atlas of the Underworld slabs at any depth tier ($\rho = +0.04\text{ to }+0.13$, $p > 0.38$; all positive $\rho$ with minimum slab distance indicate *farther*, not closer) and no excess ULVZ detection within seismically sampled CMB regions of Yu & Garnero (2018) ($r = 3^\circ\text{–}10^\circ$, Fisher $p = 1.00$, Mann–Whitney $p = 0.66\text{–}1.00$), though $82.4\%$ of HIMU CMB roots remain unsampled at $r = 5^\circ$. Thus, the global data point to a **dual-depth/ubiquitous recycled oceanic-crust distribution** for HIMU (deep LLSVP plume roots for $82\text{–}88\%$ of HIMU hotspots and $100\%$ of deep-plume HIMU, plus non-LLSVP ambient/transition-zone basaltic domains tapped by low-flux non-plume hotspots such as Bermuda and Baja).

2. **Three-Way Buoyancy-Flux Scaling Signature Discriminating Physical Mechanisms:**
   Across global oceanic hotspots (and independently confirmed across 4,549 OIB samples in Stracke et al., 2022 using median, 90th/95th percentiles, and exact analytical hypergeometric rarefaction at fixed $k=10, 20$), the three deep tracers scale oppositely with hotspot buoyancy flux $Q$:
   - **Primordial $^3\mathrm{He}/^4\mathrm{He}$**: strong positive correlation ($\rho = +0.550$, $p = 0.0004$; controlling for $\delta v_{S,2650}$: $\rho = +0.564$, $p = 0.0003$).
   - **EM (low $^{143}\mathrm{Nd}/^{144}\mathrm{Nd}$)**: significant strengthening with $Q$ ($\rho(^{143}\mathrm{Nd}/^{144}\mathrm{Nd}, Q) = -0.316$, $p = 0.033$; controlling for $\delta v_{S,2650}$: $\rho = -0.375$, $p = 0.011$; `EM-only` median $Q = 1.88\,\mathrm{Mg/s}$ vs. `Depleted` $0.62\,\mathrm{Mg/s}$, Mann–Whitney $p = 0.030$).
   - **HIMU (high $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$)**: flat to negative scaling with $Q$ (Jackson 2021 global $\rho = -0.127$, $p = 0.41$; deep-plume `J21` $\rho = -0.27$, $p = 0.17$; `HIMU-only` median $Q = 0.78\,\mathrm{Mg/s}$; Stracke 2022 matched $N=23$ LLSVP hotspots: median $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$ vs. $Q$, $\rho = -0.402$, $p = 0.057$; 90th percentile $\rho = -0.387$; rarefied $k=10$ $\rho = -0.358$).

3. **Quantitative Physical Model Discrimination (Input Asymmetry vs. Post-Subduction Separation/Entrainment):**
   Within our 5-compartment age-resolved transport + radiogenic ingrowth + thermochemical entrainment + two-lithology melting framework evaluated against six empirical constraints ($O_1\text{–}O_6$) over 4,000 deterministic wide-prior Monte Carlo realizations per model:
   - **Subduction-input asymmetry alone (`M1`, 0/4,000 pass)** fails EM's latitude-controlled LLSVP enrichment ($O_1$: $0.0\%$) and three-way buoyancy-flux scaling ($O_4$: $0.0\%$).
   - **Jackson et al. (2021, Sec. 4.2) pure carrying-capacity-limited SOC vs. availability-limited CC entrainment (`M2` and austral-input `M2b`, 0/4,000 pass)** is falsified within our modeled hypothesis class by $O_4$ ($0.0\%$): under uniform melting and monotonic $\Delta T(Q)$, thermochemical carrying capacity $f_{\max}(B_{\mathrm{SOC}}, Q) \propto Q^{\beta\gamma}$ enforces strictly $\partial(^{206}\mathrm{Pb}/^{204}\mathrm{Pb})/\partial Q > 0$ ($\rho_{\mathrm{plume}} \approx +0.99$), directly contradicting observed flat/negative HIMU–$Q$ scaling, and fails to supply non-plume far-from-LLSVP HIMU (`O3`: $0.0\%$).
   - **Post-subduction segregation, sweeping, and melt dilution alone (`M3`, symmetric inputs, 0/4,000 pass)** reproduces $O_1, O_3, O_4, O_5, O_6$ but fails EM's Northern–Southern Hemisphere DUPAL dichotomy ($O_2$: $0.0\%$).
   - **No-MTZ hybrid (`M2c` = `M2b` + Ito–Mahoney differential melting-column dilution, without MTZ basalt trapping)** becomes marginally feasible only in an extreme fine-tuned corner (`1/4,000 = 0.025%`; $O_3 = 1.6\%$).
   - **Joint two-clock subduction-input + post-subduction transport/MTZ-trapping/melting-dilution model (`M4`, 161/4,000 = 4.03% pass; MC-converged 3.90%→4.15%→4.03% across 1k→2k→4k draws)** expands the feasible prior volume by **~160×** over no-MTZ `M2c` and remains robustly feasible without CC Pb-masking (`3.38%`), under $\Delta\rho_{\mathrm{CC}} \le \Delta\rho_{\mathrm{SOC}}$ (`2.30%`), and under free `em_col_coupling` $\in [0, 1]$ (`0.53%`). Within this modeled hypothesis class, **neither subduction inputs alone nor post-subduction mantle separation alone explains the EM–HIMU decoupling**: both (a) differential subduction inputs and radiogenic clocks (pre-aged austral 650–300 Ma continental crust vs. ubiquitous multi-Gyr high-$\mu$ oceanic crust whose $>1.2\text{–}2.0\,\mathrm{Ga}$ ingrowth time exceeds hemispheric stirring and 0–300 Ma slab memory) AND (b) post-subduction mantle processing (basal slab sweeping into LLSVPs, Ito–Mahoney melting-column dilution of discrete low-solidus eclogite veins relative to hybridized LLSVP EM and refractory primordial peridotite, and strongly favored 520–720 km transition-zone garnetite trapping of $\sim 24\%$ of subducted basaltic crust) are jointly required.

---

## 2. Data Sources, Provenance, and Reproducibility

All datasets are public, verified, and archived in compact reproducible form inside `submission/PC-002203/`:

| File in `submission/PC-002203/` | Source & Provenance | Contents |
|---|---|---|
| `hotspots_master.csv` (35 KB) | Jackson, Becker & Steinberger (2021, *G3*, `doi:10.26022/IEDA/111810`, SHA1 verified `121862b838e8002784acab7227cc6fcf6569a475`) merged with Stracke et al. (2022) per-hotspot metrics | 58 global hotspots (47 oceanic, 11 continental; 46 oceanic with $^{143}\mathrm{Nd}/^{144}\mathrm{Nd}$, 44 with $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$, 37 with $^3\mathrm{He}/^4\mathrm{He}$), surface & 4-model advected CMB coordinates (`SMEAN2`, `S40RTS`, `SEMUCB`, `TX2016`), buoyancy fluxes (Table S3), 4 seismic plume classifications (`J21`, `FR15`, `B1`, `B2`), and matched Stracke sample quantiles & analytical rarefactions |
| `stracke_oib_compact.csv.gz` (254 KB) | Stracke et al. (2022, GFZ Data Services `doi:10.5880/digis.e.2024.008`, CC-BY 4.0) | 4,549 global OIB samples (4,433 mapped across 23 oceanic hotspots) with Sr–Nd–Hf–Pb isotopes and $\mathrm{TiO}_2, \mathrm{Nb}, \mathrm{U}, \mathrm{Ce}, \mathrm{Pb}, \mathrm{Th}$ |
| `tomo_ulvz_compact.npz` (16.25 MB) | 12 global S-wave + 3 P-wave tomography models (`github.com/shuleyu/seismic-tomography-models`) + Yu & Garnero (2018) ULVZ Database (`github.com/ULVZ-Database/ULVZ-Database`, 96 Fresnel-zone grids) | Standardized area-weighted zero-mean $\%dv$ and RMS-normalized $z$-scores at 9 depths (400–2800 km) on a $2^\circ \times 2^\circ$ grid (verified vs. $1^\circ$ on S40RTS at 2800 km: median $|\Delta| = 0.0089\%$, 99th percentile $0.0402\%$), 12-model Cottaar & Lekić $k$-means LLSVP vote map, $-0.75\,\mathrm{RMS}$ LLSVP & $+0.75\,\mathrm{RMS}$ slab vote maps, plus $1^\circ \times 1^\circ$ ULVZ `yes`/`no`/`maybe` Fresnel counts |
| `atlas_slabs.csv` (11 KB) | van der Meer, van Hinsbergen & Spakman (2018 / 2019 update, `atlas-of-the-underworld.org`, CC-BY 4.0) | 100 mapped subducted slab remnants with midpoint/surface coordinates, top & base depths (47 MTZ/upper, 34 mid-mantle, 19 deep lower; 20 reaching $\ge 2400\,\mathrm{km}$), subduction ages (0–300 Ma), sinking rates, and orogen links |

### Single Reproduction Command
From the workspace root (runs completely offline on 1 CPU thread in ~133 s with zero warnings, and verified bit-for-bit identical across independent `PYTHONHASHSEED` values, reproducing `results/spatial_stats.json`, `results/oceanic_hotspots_enriched.csv`, and `results/physical_model.json`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002203/run_all.py
```

---

## 3. Part 1: Rigorous Global Spherical Spatial Statistics

### 3.1 Methodology and Null Models
For each oceanic hotspot $i \in \{1,\dots,47\}$, we evaluate geophysical fields at both surface coordinates $(\phi_i^{\mathrm{surf}}, \lambda_i^{\mathrm{surf}})$ and each of the four mantle-flow-advected CMB plume root locations (`SMEAN2`, `S40RTS`, `SEMUCB`, `TX2016`) plus their spherical vector mean $(\phi_i^{\mathrm{cmb}}, \lambda_i^{\mathrm{cmb}})$.

To unify signs across fields, define the **LLSVP association strength** $A$:
- For shear-velocity anomalies $\delta v_S$ (negative inside LLSVPs) and signed LLSVP distance $d_{\mathrm{LLSVP}}$ (negative inside, positive outside):
  $$A_{\mathrm{EM}} = +\rho\!\left(^{143}\mathrm{Nd}/^{144}\mathrm{Nd},\, \delta v_S\right), \qquad A_{\mathrm{HIMU}} = -\rho\!\left(^{206}\mathrm{Pb}/^{204}\mathrm{Pb},\, \delta v_S\right)$$
  so that $A > 0$ always indicates enrichment inside slow LLSVPs (low $^{143}\mathrm{Nd}/^{144}\mathrm{Nd}$ for EM; high $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$ for HIMU). For the LLSVP vote map (positive inside LLSVPs), signs reverse so $A > 0$ still denotes LLSVP enrichment.
- The **paired EM–HIMU decoupling statistic** on the $N=44$ common oceanic hotspots with both Nd and Pb measurements (excluding `Lord Howe` and `Tasmandit`, which lack Pb in Jackson et al. 2021) is:
  $$\Delta A = A_{\mathrm{EM}}^{(44)} - A_{\mathrm{HIMU}}^{(44)}.$$

Because LLSVPs are large degree-2 structures ($31.16\%$ of CMB area at $k$-means vote $\ge 6/12$; $22.8\%$ at $-0.75\,\mathrm{RMS}$ vote $\ge 6/12$) and oceanic hotspots are spatially clustered, naive Spearman $p$-values ignore spatial autocorrelation. We therefore evaluate significance under **two exact geometric null ensembles**:
1. **Haar-uniform $\mathrm{SO}(3)$ spherical rotation null** (Shoemake, 1992 unit quaternions): rigidly rotates the hotspot constellation $\mathbf{u}_i \mapsto R\mathbf{u}_i$ ($R \in \mathrm{SO}(3)$) while preserving all inter-hotspot distances, clustering, and isotopic distributions exactly. We run a convergence ladder across $N_{\mathrm{rot}} \in \{10^3, 5\times 10^3, 2\times 10^4, 5\times 10^4, 10^5\}$.
2. **Exact 180-step latitude-preserving zonal rotation null** ($\lambda_i \mapsto \lambda_i + 2^\circ s$, $s = 0,\dots,179$, using exact tie-safe `rankdata` and identity-shift comparison tolerance $10^{-12}$): holds every hotspot's exact latitude $\phi_i$ fixed—strictly preserving the Southern-Hemisphere DUPAL gradient—to test whether LLSVP association exceeds pure hemispheric latitude confounding.

### 3.2 Two-Level LLSVP Geography: Unconditional Placement vs. Conditional Decoupling

#### Test A: Unconditional CMB Placement Relative to LLSVPs ($N_{\mathrm{rot}} = 10^5$)

| Oceanic Hotspot Group | $N$ | Inside LLSVP (vote $\ge 6/12$) | $\mathrm{SO}(3)$ null mean | $p_{\mathrm{SO(3)}}$ (frac) | Mean $\delta v_{S,2650}$ ($\sigma$) | $p_{\mathrm{SO(3)}}$ ($\delta v_S$) |
|---|---:|---:|---:|---:|---:|---:|
| All oceanic hotspots | 47 | 38/47 (80.9%) | 31.16% | 0.0009 | $-1.26$ | 0.00001 |
| EM ($^{143}\mathrm{Nd}/^{144}\mathrm{Nd} \le 0.512630$) | 14 | 13/14 (92.9%) | 31.16% | 0.0032 | $-1.62$ | 0.00020 |
| EM-only (EM & $^{206}\mathrm{Pb}/^{204}\mathrm{Pb} < 20$) | 9 | 9/9 (100.0%) | 31.12% | 0.0049 | $-1.71$ | 0.00057 |
| HIMU ($^{206}\mathrm{Pb}/^{204}\mathrm{Pb} \ge 20.0$) | 17 | 14/17 (82.4%) | 31.17% | 0.0079 | $-1.44$ | 0.00002 |
| HIMU-only (HIMU & non-EM) | 13 | 10/13 (76.9%) | 31.14% | 0.0255 | $-1.31$ | 0.00027 |
| Extreme HIMU ($^{206}\mathrm{Pb}/^{204}\mathrm{Pb} \ge 20.5$) | 6 | 5/6 (83.3%) | 31.23% | 0.0272 | $-1.70$ | 0.00001 |
| Depleted (non-EM & non-HIMU) | 18 | 13/18 (72.2%) | 31.17% | 0.0014 | $-0.90$ | 0.00020 |
| Deep-plume HIMU (`J21` plume) | 11 | 11/11 (100.0%) | 31.17% | 0.0034 | $-1.74$ | 0.00024 |
| Non-plume HIMU (`J21` no plume) | 6 | 3/6 (50.0%) | 31.16% | 0.2747 | $-0.90$ | 0.01267 |

#### Test B: Conditional Correlations & Paired EM–HIMU Decoupling ($N_{\mathrm{rot}} = 10^5$ & Exact 180-Step Zonal Null)

| Lower-Mantle / Slab Field | $A_{\mathrm{EM}}$ ($N=46$) | $A_{\mathrm{EM}}^{(44)}$ | $p_{\mathrm{SO(3)},1\mathrm{s}}$ | $p_{\mathrm{SO(3)},2\mathrm{s}}$ | $p_{\mathrm{Zonal},2\mathrm{s}}$ | $A_{\mathrm{HIMU}}$ ($N=44$) | $p_{\mathrm{SO(3)},2\mathrm{s}}$ | $\Delta A$ ($N=44$) | $p_{\mathrm{SO(3)},1\mathrm{s}}$ | $p_{\mathrm{SO(3)},2\mathrm{s}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\delta v_{S,2000}$ (12-model mean) | $+0.461$ | $+0.539$ | 0.0032 | 0.0071 | 0.0167 | $+0.065$ | 0.7281 | $+0.473$ | 0.0243 | **0.0484** |
| $\delta v_{S,2650}$ (12-model mean) | $+0.429$ | $+0.485$ | 0.0041 | 0.0106 | 0.0167 | $+0.069$ | 0.7151 | $+0.416$ | **0.0339** | 0.0654 |
| $\delta v_{S,2800}$ (12-model mean) | $+0.355$ | $+0.401$ | 0.0180 | 0.0405 | 0.1389 | $+0.063$ | 0.7383 | $+0.338$ | 0.0740 | 0.1460 |
| $\delta v_{S,\mathrm{LM}}$ (2000–2800 km avg) | $+0.444$ | $+0.499$ | 0.0033 | 0.0083 | **0.0056** | $+0.066$ | 0.7302 | $+0.433$ | **0.0325** | 0.0649 |
| Cottaar–Lekić $k$-means LLSVP vote | $+0.405$ | $+0.471$ | 0.0071 | 0.0171 | 0.0333 | $+0.028$ | 0.8789 | $+0.443$ | 0.0256 | **0.0492** |
| Signed LLSVP distance ($v \ge 6/12$) | $+0.307$ | $+0.338$ | 0.0407 | 0.0839 | 0.1389 | $-0.027$ | 0.8914 | $+0.366$ | 0.0588 | 0.1237 |
| Atlas slabs (all 100, min deg) | $-0.337$ | $-0.419$ | 0.9670 | 0.0762 | 0.1667 | $-0.122$ | 0.5473 | $-0.297$ | 0.8732 | 0.2485 |
| Atlas MTZ slabs ($<800\,\mathrm{km}$, $n=47$) | $-0.247$ | $-0.295$ | 0.8959 | 0.2152 | 0.5167 | $-0.095$ | 0.6513 | $-0.200$ | 0.7831 | 0.4377 |
| Atlas deep slabs (base $\ge 2400\,\mathrm{km}$, $n=20$) | $-0.279$ | $-0.281$ | 0.9327 | 0.1525 | 0.5056 | $-0.060$ | 0.7804 | $-0.222$ | 0.7952 | 0.4122 |

*(Note: For Atlas slabs, $A < 0$ means low Nd or high Pb occurs **farther** from slabs, not closer. Notice $\Delta A = A_{\mathrm{EM}}^{(44)} - A_{\mathrm{HIMU}}^{(44)}$ is computed on the common $N=44$ sample with both Nd and Pb.)*

#### $\mathrm{SO}(3)$ Monte Carlo Convergence Table ($\delta v_{S,2650}$, running one step beyond relied-on $5\times 10^4$)

| $N_{\mathrm{rot}}$ | $p_{\mathrm{EM},1\mathrm{s}}$ | $p_{\mathrm{EM},2\mathrm{s}}$ | $p_{\mathrm{HIMU},2\mathrm{s}}$ | $p_{\Delta A,1\mathrm{s}}$ | $\mathrm{SD}_{\mathrm{null}}(A_{\mathrm{EM}})$ |
|---:|---:|---:|---:|---:|---:|
| 1,000 | 0.00400 | 0.01099 | 0.71429 | 0.02498 | 0.16747 |
| 5,000 | 0.00380 | 0.00960 | 0.71606 | 0.03339 | 0.17294 |
| 20,000 | 0.00450 | 0.01035 | 0.71111 | 0.03270 | 0.17346 |
| 50,000 | 0.00426 | 0.01060 | 0.71411 | 0.03354 | 0.17426 |
| **100,000** | **0.00411** | **0.01056** | **0.71514** | **0.03395** | **0.17451** |

All $p$-values stabilize to $< 4\times 10^{-4}$ between $5\times 10^4$ and $10^5$ rotations.

### 3.3 Comprehensive Robustness & Sensitivity Audit

1. **Depth Profile (400–2800 km) and Unanimity Across All 12 S-Wave Models:**
   - EM correlation with $\delta v_S$ is absent in the upper mantle and transition zone ($400\,\mathrm{km}: -0.050$, $600\,\mathrm{km}: -0.177$, $800\,\mathrm{km}: -0.154$) and rises sharply across the lower-mantle LLSVP depth interval ($1500\,\mathrm{km}: +0.279$, $2000\,\mathrm{km}: +0.461$, $2400\,\mathrm{km}: +0.407$, $2650\,\mathrm{km}: +0.429$, $2800\,\mathrm{km}: +0.355$). HIMU remains null at every depth ($|A_{\mathrm{HIMU}}| \le 0.07$, $p \ge 0.66$).
   - Individually across all **12 S-wave models** at 2650 km (`S40RTS`, `SEMUCB_WM1`, `SGLOBE_rani`, `SEISGLOB2`, `SP12RTS`, `SPani`, `TX2011`, `HMSL_S06`, `GyPSuM_S`, `S362ANI`, `S362WMANI`, `SAW642ANb`), **12/12** show positive $A_{\mathrm{EM}} \in [+0.277, +0.498]$ (11/12 with naive $p < 0.03$; strongest in `SEMUCB_WM1`, $+0.498$), whereas **12/12** show null $A_{\mathrm{HIMU}} \in [-0.074, +0.179]$ (0/12 with $p < 0.24$).
2. **Coordinate Sensitivity (Surface vs. All 4 Advected CMB Roots):**
   Plume-conduit advection nearly doubles $A_{\mathrm{EM}}$ at 2650 km from $+0.206$ ($p=0.169$, surface) to $+0.367\text{–}+0.458$ ($p=0.0014\text{–}0.0121$) across every individual advected model (`SMEAN2`: $+0.405$, `S40RTS`: $+0.431$, `SEMUCB`: $+0.458$, `TX2016`: $+0.367$), whereas $A_{\mathrm{HIMU}}$ stays null across all six coordinate sets ($-0.035\text{ to }+0.089$, $p \ge 0.57$).
3. **Threshold Sensitivity & Plume Stratification (4 Independent Plume Catalogs):**
   - Across all HIMU cutoffs ($^{206}\mathrm{Pb}/^{204}\mathrm{Pb} \ge 19.5, 20.0, 20.5$), incidence inside vs. outside `J21` LLSVPs (`dist <= 500 km`) is statistically identical: $60.5\%$ vs. $66.7\%$, $39.5\%$ vs. $33.3\%$, and $13.2\%$ vs. $16.7\%$ (all Fisher $p = 1.00$; same under `VoteKM >= 6/12`: $61.1\%$ vs. $62.5\%$, $38.9\%$ vs. $37.5\%$, $13.9\%$ vs. $12.5\%$, all $p = 1.00$). Across all EM cutoffs ($^{143}\mathrm{Nd}/^{144}\mathrm{Nd} \le 0.51255, 0.51260, 0.512630, 0.51265$), incidence outside `J21` LLSVPs (`dist > 500 km`) is strictly $0/6$ ($0.0\%$) vs. $20.0\%\text{–}35.0\%$ inside (and $1/9 = 11.1\%$ outside `VoteKM >= 6/12`, solely `Tasmandit/Tasman Central` at `dist = +205 km`).
   - Across **all 4 tomographic plume definitions** (`J21`, `FR15`, `B1`, `B2`), $100\%$ ($11/11$) of deep-plume HIMU hotspots sit over LLSVPs. Both far-from-LLSVP HIMU hotspots are `no plume` in every catalog that evaluates them (`Baja` = `no plume` in `J21`, `FR15`, `B1`, `B2`; `Bermuda` = `no plume` in `J21` and `FR15`, not evaluated/`NaN` in `B1` and `B2`).
4. **Leave-One-Hotspot-Out Jackknife & Dropping Both Far-from-LLSVP HIMU Hotspots:**
   - Across all 47 single-hotspot exclusions, $A_{\mathrm{EM}} \in [+0.394, +0.482]$, $A_{\mathrm{HIMU}} \in [+0.011, +0.145]$, and $\Delta A \in [+0.328, +0.530]$.
   - Dropping `Bermuda` (recovering the Jackson 2018b oceanic subset) gives $A_{\mathrm{HIMU}} = +0.145$ ($p = 0.352$); even dropping **both** `Bermuda` and `Baja` simultaneously leaves $A_{\mathrm{HIMU}} = +0.179$ ($p = 0.257$, still statistically indistinguishable from zero).
5. **Partial Correlations Controlling for Hemisphere/Latitude, LLSVP, Slabs, and Buoyancy Flux:**
   - **EM ($^{143}\mathrm{Nd}/^{144}\mathrm{Nd}$):** $\delta v_{S,2650}$ survives controlling for latitude ($\rho = +0.382, p=0.0095$) and latitude + $Q$ ($\rho = +0.426, p=0.0039$). Latitude independently survives controlling for $\delta v_{S,2650}$ ($\rho = +0.296, p=0.0482$). Buoyancy flux $Q$ independently survives controlling for $\delta v_{S,2650}$ ($\rho = -0.375, p=0.0111$, stronger EM in higher-flux plumes). Conversely, EM's apparent anti-correlation with Atlas slabs ($\rho = -0.330, p=0.025$) weakens to insignificance once $\delta v_{S,2650}$ is controlled ($\rho = -0.186, p=0.222$), consistent with slabs ringing the exterior of LLSVPs.
   - **HIMU ($^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$):** zero partial correlation with $\delta v_{S,2650}$ ($-0.093, p=0.56$), latitude ($+0.105, p=0.50$), slabs ($+0.103, p=0.51$), or $Q$ ($-0.124, p=0.43$).
   - **Primordial ($^3\mathrm{He}/^4\mathrm{He}$):** zero partial correlation with $\delta v_{S,2650}$ ($-0.139, p=0.42$) or latitude ($-0.013, p=0.94$), and strong positive correlation with $Q$ ($\rho = +0.564, p=0.0003$).
6. **LLSVP Margin vs. Interior Zonation Within LLSVPs:**
   Strictly within LLSVP hotspots (`dist <= 500 km`, $N=38\text{–}40$, and `vote_km >= 6`, $N=36\text{–}37$), neither EM nor HIMU correlates with signed distance or absolute margin distance $|d_{\mathrm{LLSVP}}|$ ($|\rho| \le 0.056$, $p \ge 0.73$). In fact, `EM-only` hotspots sit slightly *deeper* inside LLSVPs (median $-585\,\mathrm{km}$) than `HIMU-only` ($-487\,\mathrm{km}$).
7. **Sampling-Controlled ULVZ Analysis (Yu & Garnero, 2018):**
   Only $19.5\%$ of CMB area ($15.4\%$ of unweighted $1^\circ \times 1^\circ$ cells) is seismically sampled in the 96 Fresnel-zone grids. Restricting strictly to seismically sampled CMB areas around advected roots: at $r = 5^\circ$ ($N=19$ sampled; only $3/17 = 17.6\%$ of HIMU hotspots sampled), ULVZ detection is $2/3$ ($67\%$) for HIMU vs. $9/14$ ($64\%$) for non-HIMU (Fisher $p=1.00$, Mann–Whitney on continuous $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$: $p=0.660$); at $r = 8^\circ$ ($N=28$), $7/9$ ($78\%$) vs. $13/16$ ($81\%$, Fisher $p=1.00$, MW $p=1.00$); at $r = 10^\circ$ ($N=31$), $10/11$ vs. $15/17$ ($p=1.00$). Thus, global ULVZ data show no preferential HIMU–ULVZ enrichment above the high baseline detection rate beneath sampled plumes, while highlighting that $82.4\%$ of HIMU roots remain unsampled at $5^\circ$ resolution.
8. **Stracke et al. (2022) Sample-Level, Rarefied, and Trace-Element Robustness ($N=4{,}549$ OIB):**
   - Prevalence: unweighted $5.85\%$ EM, $5.98\%$ HIMU ($\ge 20.0$), $3.47\%$ extreme HIMU ($\ge 20.5$); buoyancy-flux-weighted across 23 matched hotspots: $7.90\%$ EM, $10.52\%$ HIMU ($\ge 20.0$), $8.37\%$ extreme HIMU ($\ge 20.5$).
   - Trace-element protolith verification: EM samples ($n=262$) show continental-crust signatures (median $\mathrm{Ce}/\mathrm{Pb} = 23.1$, $\mathrm{Nb}/\mathrm{U} = 42.0$, $^{208}\mathrm{Pb}^*/^{206}\mathrm{Pb}^* = 1.037$), whereas HIMU samples ($n=272$) show dehydrated, Pb-depleted mafic oceanic-crust signatures (median $\mathrm{Ce}/\mathrm{Pb} = 33.5$, $\mathrm{Nb}/\mathrm{U} = 48.8$, $^{208}\mathrm{Pb}^*/^{206}\mathrm{Pb}^* = 0.923$, elevated $\mathrm{TiO}_2 = 3.00\%$ vs. $2.59\%$ depleted OIB).
   - Across the 23 matched hotspots (all LLSVP-domain), **exact analytical hypergeometric rarefaction** ($k=10, 20$) and quantiles confirm: (i) strong EM latitudinal gradient (median $^{143}\mathrm{Nd}/^{144}\mathrm{Nd}$ vs. latitude $\rho = +0.699$, $p=0.0002$; rarefied $k=10$ $\rho = +0.489, p=0.018$) vs. zero HIMU latitudinal trend ($\rho = +0.02\text{ to }+0.20, p \ge 0.35$), and (ii) consistent **negative** HIMU–buoyancy-flux correlation across every estimator (median $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}$ vs. $Q$: $\rho = -0.402, p=0.057$; Q90: $-0.387$; Q95: $-0.371$; rarefied $k=10$: $-0.358$; HIMU fraction $\ge 19.5$: $-0.399$), opposite to EM ($\rho_{\mathrm{EM\text{-}frac}, Q} = +0.303$, $\rho_{\mathrm{Nd\text{-}q05}, Q} = -0.333$).

---

## 4. Part 2: Quantitative Physical Discrimination of Mechanisms

### 4.1 Coupled Transport, Radiogenic-Ingrowth, Entrainment, and Melting Model

To test whether differential subduction inputs alone, Jackson et al. (2021) carrying-capacity saturation alone, post-subduction mantle separation alone, or their combination explains the six empirical constraints ($O_1\text{–}O_6$), we couple two physical modules:

**Module I — 5-Compartment Age-Resolved Mantle Transport & Radiogenic Clocks ($t \in [0, 3.5]\,\mathrm{Ga}$):**
We partition Earth's silicate mantle ($M_m = 4.04\times 10^{24}\,\mathrm{kg}$) into five PREM-consistent mass compartments: Southern LLSVP (`LLSVP_S`, $3.75\%$), Northern LLSVP (`LLSVP_N`, $3.75\%$), Southern ambient mantle (`AMB_S`, $42.25\%$), Northern ambient mantle (`AMB_N`, $42.25\%$), and the 520–720 km transition-zone garnetite basalt-barrier shell (`MTZ_BARRIER`, $8.00\%$). For each recycled lithology $k \in \{\mathrm{SOC}, \mathrm{CC}\}$, the age-structured mass density $\mathbf{m}_k(a, t) \in \mathbb{R}^5$ obeys:
$$\frac{\partial \mathbf{m}_k}{\partial t} + \frac{\partial \mathbf{m}_k}{\partial a} = \mathbf{K}_k \mathbf{m}_k, \qquad \mathbf{m}_k(0, t) = \mathbf{I}_k(t),$$
where $\mathbf{K}_k$ encodes basal slab sweeping ($\mathrm{AMB} \to \mathrm{LLSVP}$, rate $k_{\mathrm{sweep}}$), pile escape ($k_{\mathrm{esc}}$), inter-hemispheric convective stirring ($k_{\mathrm{NS}}$), MTZ basalt flushing ($k_{\mathrm{um}}$), ambient upwelling ($k_{\mathrm{lm}}$), and convective homogenization ($\lambda_{\mathrm{dest}}$). At present day, exact semi-Lagrangian cohorts satisfy $\mathbf{m}_k(a) = e^{\mathbf{K}_k a} \mathbf{I}_k(a)$.

The two recycled lithologies operate on **two distinct isotopic clocks**:
- **HIMU (SOC):** Dehydrated high-$\mu$ altered oceanic crust ($\Delta\mu = \mu_{\mathrm{SOC}} - \mu_{\mathrm{DM}} \in [16, 26]$) evolves in the mantle as $^{206}\mathrm{Pb}/^{204}\mathrm{Pb}(a) = 18.20 + \Delta\mu\,(e^{\lambda_{238} a} - 1)$ ($\lambda_{238} = 0.155125\,\mathrm{Gyr}^{-1}$). Reaching extreme HIMU endmember compositions requires $a \gtrsim 1.2\text{–}2.0\,\mathrm{Ga}$ (for $a \le 0.30\,\mathrm{Ga}$, even $\Delta\mu=22$ reaches at most $19.25$, mathematically yielding $O_6$, zero correlation with 0–300 Ma Atlas slabs). Over $a \gtrsim 1.5\,\mathrm{Ga}$, any initial hemispheric asymmetry decays as $e^{-2 k_{\mathrm{NS}} a}$.
- **EM (CC):** Archean/Proterozoic upper continental crust enters the mantle *already* pre-aged at $^{143}\mathrm{Nd}/^{144}\mathrm{Nd} \approx 0.5114$, requiring only transit time $a \ge 0.15\,\mathrm{Ga}$ since the late Neoproterozoic–Paleozoic (650–300 Ma) austral Gondwana/Pangea UHP collision pulse (Jackson & Macdonald, 2022), thereby preserving $e^{-2 k_{\mathrm{NS}} \cdot 0.45\,\mathrm{Ga}} \sim 60\text{–}70\%$ of its Southern-Hemisphere bias.

**Module II — Thermochemical Entrainment & Two-Lithology Melting-Column Mixing:**
Evaluated at the exact empirical compartment, plume flag, and buoyancy flux $Q_i$ of all 47 Earth oceanic hotspots:
- Plume excess temperature scales as $\Delta T(Q) = \Delta T_0 (Q / 0.5\,\mathrm{Mg/s})^{\beta}$, setting chemical buoyancy numbers $B_k(Q) = \Delta\rho_k / (\rho_0 \alpha \Delta T(Q))$ and carrying capacity $f_{\max}(B_k) = \min(0.35,\, C_{\mathrm{ent}} B_k^{-\gamma})$ (Davaille, 1999; Jellinek & Manga, 2004). Smooth entrainment $X_k = \phi_k f_{\max}/(\phi_k + f_{\max})$ recovers exact availability ($X_k \to \phi_k$) and carrying-capacity ($X_k \to f_{\max}$) limits. Non-plume far-from-LLSVP hotspots sample the 520–720 km garnetite basalt barrier (`MTZ_BARRIER`, where MORB is near-neutrally buoyant; Hirose et al., 1999) when MTZ trapping is active.
- Following Ito & Mahoney (2005) and Stracke & Bourdon (2009), batch melt weights $w_k^E = Z_k X_k F_k C_k^E / [D_0^E + F_k(1 - D_0^E)]$ include the differential melting-column volume ratio $Z_{\mathrm{per}}(\Delta T)/Z_{\mathrm{ecl}} = (\Delta T / 150\,\mathrm{K})^{p_{\mathrm{col}}}$: as plume $\Delta T(Q)$ rises, ambient peridotite begins melting deeper, expanding its melt column faster than discrete low-solidus eclogite veins ($Z_{\mathrm{ecl}} = 1$). Refractory primordial peridotite (`3He/4He`) and hybridized fertile LLSVP matrix (`EM`, tested via `em_col_coupling` ablation) co-scale with $Z_{\mathrm{per}}$.
- **Analytical Monotonicity Result for Pure Carrying-Capacity Saturation (`M2`/`M2b`) and Compositional Buoyancy Caveat:** Under uniform melting ($F_{\mathrm{SOC}}/F_{\mathrm{DM}} = \mathrm{const}$, $p_{\mathrm{col}} = 0$) and monotonic $\Delta T(Q)$, for any $\beta, \gamma, \Delta\rho_{\mathrm{SOC}} > 0$, $\partial X_{\mathrm{HIMU}}/\partial Q > 0$ strictly everywhere, forcing $\partial(^{206}\mathrm{Pb}/^{204}\mathrm{Pb})/\partial Q > 0$ ($\rho_{\mathrm{plume}} \to +1$). Note the complementary thermochemical caveat: heavy entrained eclogite reduces *net* swell buoyancy flux $Q_{\mathrm{net}} \propto (\rho_0\alpha\Delta T - X_{\mathrm{SOC}}\Delta\rho_{\mathrm{SOC}})$; however, under strict $\gamma = 1$ buoyancy-limited carrying capacity ($X_{\mathrm{SOC}} = C_{\mathrm{ent}}/B_{\mathrm{SOC}}$ with $C_{\mathrm{ent}} < 1$), $Q_{\mathrm{net}} \propto (1 - C_{\mathrm{ent}})\rho_0\alpha\Delta T$ remains strictly monotonic in $\Delta T$. With differential melting-column dilution, the eclogite-to-peridotite Pb ratio scales as $Q^{\beta(\gamma_{\mathrm{eff}} - p_{\mathrm{col}})}$, which turns flat or negative whenever $p_{\mathrm{col}} \ge \gamma_{\mathrm{eff}} = \gamma \phi/(\phi + f_{\max})$, while refractory primordial $^3\mathrm{He}/^4\mathrm{He}$ ($p_{\mathrm{col}} = 0$) and LLSVP-hosted EM still increase with $Q$.

### 4.2 Analytical Verification & Discretization Convergence

All five analytical limiting cases pass to machine/quadrature precision:
- Limit 1 (total mass conservation, $M(T) = (\dot{M}/\lambda)(1 - e^{-\lambda T})$): relative error $6.67\times 10^{-9}$.
- Limit 2 (pure basal sweeping, $m_{\mathrm{LLSVP}}(a)/m_{\mathrm{AMB}}(a) = e^{k_{\mathrm{sw}} a} - 1$): max relative error $4.54\times 10^{-16}$.
- Limit 3 (hemispheric stirring clock, $A_{\mathrm{NS}}(a) = e^{-2 k_{\mathrm{NS}} a}$): max error $6.66\times 10^{-16}$.
- Limit 4 (M1 detailed balance, $\phi_{\mathrm{LS}} = \phi_{\mathrm{AS}}$): relative error $1.51\times 10^{-15}$ (CC) and $7.76\times 10^{-16}$ (HIMU).
- Limit 5 (radiogenic ingrowth clock & M2 strict $\partial X_{\mathrm{HIMU}}/\partial Q > 0$): ingrowth error $3.55\times 10^{-15}$; monotonicity verified across $Q \in [0.5, 6.5]\,\mathrm{Mg/s}$.

#### Time/Age-Grid Convergence Table (Reference: $\Delta t = 0.5\,\mathrm{Myr}$, $N=7{,}000$; Exact $O(\Delta t^2)$ Scaling)

| $\Delta t$ (Myr) | $N_{\mathrm{bins}}$ | $\phi_{\mathrm{CC,LS}}$ | Rel. Err. (Spectral) | Rel. Err. (Crank–Nicolson) | $\phi_{\mathrm{HIMU,LS}}$ | Rel. Err. (Spectral) | Rel. Err. (Crank–Nicolson) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50.0 | 70 | 0.002857 | $3.18\times 10^{-4}$ | $2.36\times 10^{-3}$ | 0.011854 | $3.27\times 10^{-5}$ | $2.30\times 10^{-4}$ |
| 25.0 | 140 | 0.002856 | $2.70\times 10^{-5}$ | $5.32\times 10^{-4}$ | 0.011854 | $8.17\times 10^{-6}$ | $5.79\times 10^{-5}$ |
| 10.0 | 350 | 0.002856 | $4.31\times 10^{-6}$ | $8.58\times 10^{-5}$ | 0.011854 | $1.31\times 10^{-6}$ | $9.28\times 10^{-6}$ |
| 5.0 | 700 | 0.002856 | $1.07\times 10^{-6}$ | $2.15\times 10^{-5}$ | 0.011854 | $3.24\times 10^{-7}$ | $2.32\times 10^{-6}$ |
| **2.5** | **1400** | **0.002856** | **$2.59\times 10^{-7}$** | **$5.39\times 10^{-6}$** | **0.011854** | **$7.85\times 10^{-8}$** | **$5.78\times 10^{-7}$** |

### 4.3 Nested 6-Model Quantitative Discrimination (4,000-Draw Deterministic Monte Carlo Prior Sensitivity)

Every model is scored across 4,000 wide-prior parameter realizations (using process-independent `zlib.crc32` seeding, verified bit-for-bit identical across `PYTHONHASHSEED=101` and `202`) against the six empirical constraints anchored in Part 1:
- **$O_1$ (EM LLSVP confinement, controlling for latitude):** $\Delta\overline{\mathrm{Nd}}_{\mathrm{out}-\mathrm{in}} \ge 10^{-4}$, $\Delta\overline{\mathrm{Nd}}_{\mathrm{out}-\mathrm{in}|\mathrm{South}} \ge 8\times 10^{-5}$, EM rate $= 0\%$ outside LLSVPs and $\ge 25\%$ in Southern LLSVPs.
- **$O_2$ (EM hemispheric DUPAL contrast):** $\Delta\overline{\mathrm{Nd}}_{\mathrm{N}-\mathrm{S}|\mathrm{LLSVP}} \ge 10^{-4}$, EM rate $\le 17\%$ in Northern LLSVPs and $\ge 25\%$ in Southern LLSVPs.
- **$O_3$ (HIMU LLSVP-invariance & hemispheric symmetry):** $|\Delta\overline{\mathrm{Pb}}_{\mathrm{in}-\mathrm{out}}| \le 0.50$, $|\Delta\overline{\mathrm{Pb}}_{\mathrm{N}-\mathrm{S}}| \le 0.45$, HIMU rate $\ge 20\%$ both inside and outside LLSVPs.
- **$O_4$ (Three-way buoyancy-flux scaling):** $\rho(^3\mathrm{He}, Q) \ge +0.25$, $\rho(^{143}\mathrm{Nd}/^{144}\mathrm{Nd}, Q) \le -0.10$, and deep-plume $\rho(^{206}\mathrm{Pb}/^{204}\mathrm{Pb}, Q) \le +0.10$.
- **$O_5$ (Amplitude & bulk-melt rarity):** $\max(^{206}\mathrm{Pb}/^{204}\mathrm{Pb}) \ge 20.2$, bulk-melt mean $^{206}\mathrm{Pb}/^{204}\mathrm{Pb} \le 19.6$, $\min(^{143}\mathrm{Nd}/^{144}\mathrm{Nd}) \le 0.51255$.
- **$O_6$ (0–300 Ma slab age decoupling):** $\max(^{206}\mathrm{Pb}/^{204}\mathrm{Pb}_{\mathrm{SOC}}(a \le 0.30\,\mathrm{Ga})) < 19.4$.

| Nested Physical Model | $O_1$ (EM LLSVP) | $O_2$ (EM N–S) | $O_3$ (HIMU Ubiq.) | $O_4$ (3-Way $Q$) | $O_5$ (Amp/Rarity) | $O_6$ (<300 Ma Slab) | **ALL 6 PASS** |
|---|---:|---:|---:|---:|---:|---:|---:|
| **M1** (Subduction Input Only) | 0.0% | 0.8% | 71.5% | 0.0% | 0.1% | 100.0% | **0.00% (0/4000)** |
| **M2** (Jackson 2021 Pure) | 50.8% | 0.0% | 0.0% | 0.0% | 55.4% | 100.0% | **0.00% (0/4000)** |
| **M2b** (Jackson 2021 + Austral CC) | 34.1% | 15.8% | 0.0% | 0.0% | 34.7% | 100.0% | **0.00% (0/4000)** |
| **M2c** (`M2b` + Diff. Melting, **no MTZ**) | 43.4% | 18.7% | 1.6% | 65.7% | 36.0% | 100.0% | **0.025% (1/4000)** |
| **M3** (Post-Subduction Only) | 94.2% | 0.0% | 23.5% | 71.5% | 90.4% | 100.0% | **0.00% (0/4000)** |
| **M4 (Joint Two-Clock + Post-Subd.)** | **75.9%** | **35.2%** | **28.2%** | **52.6%** | **68.0%** | **100.0%** | **4.03% (161/4000)** |

- **Monte Carlo convergence for M4 (`ALL_6`):** $3.90\%$ ($1{,}000$ draws) $\to 4.15\%$ ($2{,}000$) $\to 4.03\%$ ($4{,}000$).
- **M2b Carrying-Capacity Regime Map:** Even pushing $C_{\mathrm{ent}}$ down to $0.005$ so outside-LLSVP SOC reaches saturation ($\phi_{\mathrm{HIMU}}^{\mathrm{out}}/f_{\max} = 1.41\text{–}2.34$ at $Q=1\,\mathrm{Mg/s}$, reducing $\Delta\overline{\mathrm{Pb}}_{\mathrm{in}-\mathrm{out}}$ to $+0.33\text{–}+0.52$), deep-plume $\rho(^{206}\mathrm{Pb}/^{204}\mathrm{Pb}, Q)$ remains locked at **$+0.990$** (failing $O_4$ identically across the entire $(C_{\mathrm{ent}}, \Delta\rho_{\mathrm{SOC}})$ plane). Adding differential melting-column dilution without MTZ basalt trapping (`M2c`) unlocks $O_4$ ($65.7\%$) but leaves $O_3$ strongly restricted ($1.6\%$) and `ALL_6` at just `0.025%` (`1/4,000`), showing that 520–720 km MTZ basalt trapping (`M4`: `4.03%`) expands the feasible parameter volume by **~160×** rather than being strictly impossible without it.
- **M4 Structural Sensitivity Checks (4,000 draws each):**
  - Turning off continental-crust Pb-masking (`use_cc_pb_mask = False`): **`3.38%` (`135/4,000`)** — CC Pb-masking is helpful but not required.
  - Enforcing $\Delta\rho_{\mathrm{CC}} \le \Delta\rho_{\mathrm{SOC}}$ (continent-derived crust no denser than basaltic SOC): **`2.30%` (`92/4,000`)** — M4 does not rely on $\Delta\rho_{\mathrm{CC}} > \Delta\rho_{\mathrm{SOC}}$.
  - Sampling `em_col_coupling` freely across $[0, 1]$: **`0.53%` (`21/4,000`)** — baseline ablation confirms `em_col_coupling = 0.0` or `0.5` fails $O_4$ ($\rho(\mathrm{Nd}, Q) = +0.20, +0.17$), whereas `em_col_coupling = 1.0` (EM hybridized into the fertile LLSVP matrix co-melting with the plume thermal halo while HIMU remains in discrete low-solidus eclogite veins) passes all six criteria cleanly (`[YYYYYY]`, $\rho(^3\mathrm{He}, Q) = +0.61$, $\rho(\mathrm{Nd}, Q) = -0.48$, $\rho(\mathrm{Pb}_{\mathrm{plume}}, Q) = -0.93$).
- **Feasible M4 Posterior Parameter Medians [10th–90th percentile]:** MTZ basalt trapping fraction $p_{\mathrm{MTZ,SOC}} = 0.242\ [0.133, 0.366]$; basal slab-sweeping rates $k_{\mathrm{sweep,SOC}} = 2.03\ [1.05, 2.82]\,\mathrm{Gyr}^{-1}$ and $k_{\mathrm{sweep,CC}} = 1.99\ [1.02, 2.75]\,\mathrm{Gyr}^{-1}$; inter-hemispheric stirring rate $k_{\mathrm{NS}} = 0.392\ [0.226, 0.660]\,\mathrm{Gyr}^{-1}$ (hemispheric asymmetry e-folding $\tau_{\mathrm{hem}} = 1/(2k_{\mathrm{NS}}) \approx 1.28\,\mathrm{Gyr}$); lower-mantle density excesses $\Delta\rho_{\mathrm{SOC}} = 73.1\ [49.4, 100.6]\,\mathrm{kg/m}^3$ and $\Delta\rho_{\mathrm{CC}} = 95.9\ [63.0, 119.6]\,\mathrm{kg/m}^3$; peridotite melting-column dilution exponent $p_{\mathrm{col}} = 1.31\ [0.93, 1.66]$; dehydrated AOC $\Delta\mu = 21.1\ [17.0, 24.5]$; entrainment prefactor $C_{\mathrm{ent}} = 0.270\ [0.127, 0.418]$.

---

## 5. Scope, Limitations, and What Remains Open

- **Exact scope:** Empirical findings apply to the 47 modern oceanic hotspots of Jackson et al. (2021), 4,549 OIB samples of Stracke et al. (2022), 12 global S-wave and 3 P-wave tomography models, 100 mapped slabs of the Atlas of the Underworld (0–300 Ma), and Yu & Garnero (2018) ULVZ grids. Physical conclusions apply within our 5-compartment age-structured transport + parameterized thermochemical entrainment and two-lithology melting hypothesis class.
- **Weakest step:** In Part 2, simultaneously reproducing EM strengthening with buoyancy flux $Q$ ($\rho(\mathrm{Nd}, Q) = -0.32$) and HIMU flat/negative scaling with $Q$ ($\rho(\mathrm{Pb}, Q) = -0.13\text{ to }-0.40$) relies on (i) a parameterized melting-column coupling contrast (`em_col_coupling = 1.0` for hybridized fertile LLSVP EM vs. discrete low-solidus eclogite veins for HIMU; ablation with `em_col_coupling = 0.0` fails $O_4$) rather than full 3D reactive porous-flow multi-lithology melting simulations, and (ii) monotonic thermal $\Delta T(Q)$ scaling (neglecting feedback where heavy entrained eclogite reduces net swell buoyancy flux $Q_{\mathrm{net}} \propto \rho_0\alpha\Delta T - X_{\mathrm{SOC}}\Delta\rho_{\mathrm{SOC}}$, although $Q_{\mathrm{net}}$ stays monotonic under $\gamma = 1$ carrying-capacity scaling). In Part 1, statistical power outside LLSVPs is limited by the small number of far-from-LLSVP oceanic hotspots ($N=6$, only 2 HIMU) and $82.4\%$ unsampled ULVZ CMB coverage around HIMU roots at $r = 5^\circ$.
- **What remains open:** (1) Full 3D spherical thermochemical mantle convection simulations with coupled multi-Gyr tracer ages, 660 km garnetite phase transitions, and reactive pyroxenite/peridotite melting to verify our 5-compartment posterior parameters dynamically; (2) targeted core-diffracted seismic imaging of the $82.4\%$ of HIMU CMB roots currently unsampled by Yu & Garnero (2018) (extending Davison et al., 2024 beyond St. Helena) to test whether deep-plume HIMU specifically taps basal ULVZs; and (3) distinguishing Pacific EM2 vs. Indo-Atlantic EM1 flavor asymmetry within the two LLSVPs.

---

## 6. References

### 6.1 Primary Sources & Datasets Opened and Inspected in Full
- **Jackson, M. G., Becker, T. W., & Steinberger, B. (2021).** Spatial characteristics of recycled and primordial reservoirs in the deep mantle. *Geochemistry, Geophysics, Geosystems*, 22(3), e2020GC009525; data archived at IEDA (`doi:10.26022/IEDA/111810`). *(Full 27-page PDF and EarthChem Tables S1 & S3 opened.)*
- **Koppers, A. A. P., Becker, T. W., Jackson, M. G., et al. (2021).** Mantle plumes and their role in Earth processes. *Nature Reviews Earth & Environment*, 2, 382–401. *(Full 20-page PDF opened via NSF PAR 10319063.)*
- **Jackson, M. G., & Macdonald, F. A. (2022).** Hemispheric geochemical dichotomy of the mantle is a legacy of austral supercontinent assembly and deep subduction of continental crust. *AGU Advances* / EarthArXiv (`doi:10.1029/2022AV000664`). *(Full 77-page preprint PDF opened.)*
- **Mather, B. R., Müller, R. D., Seton, M., et al. (2020).** Intraplate volcanism triggered by bursts in slab flux. *Science Advances*, 6(51), eabd0953 (`PMC7744089`). *(Full HTML text opened.)*
- **Homrighausen, S., Hoernle, K., Hauff, F., et al. (2023).** Evidence for compositionally distinct upper mantle plumelets since the early history of the Tristan–Gough hotspot. *Nature Communications*, 14 (`PMC10318034`). *(Full HTML text opened.)*
- **Chen, Q., Liu, H., Giuliani, A., et al. (2024).** Global mantle perturbations following the onset of modern plate tectonics. *Science Advances*, 10 (`PMC11482301`). *(Full HTML text opened.)*
- **Panton, J., Davies, J. H., Koelemeijer, P., et al. (2025).** Unique composition and evolutionary histories of large low velocity provinces. *Scientific Reports*, 15 (`PMC11802776`). *(Full HTML text opened.)*
- **Stracke, A., Willig, M., Genske, F., Béguelin, P., & Todd, E. (2022).** Major and trace element concentrations and Sr, Nd, Hf, Pb isotope ratios of global mid ocean ridge and ocean island basalts. *GFZ Data Services* (`doi:10.5880/digis.e.2024.008`). *(Full Excel database opened.)*
- **van der Meer, D. G., van Hinsbergen, D. J. J., & Spakman, W. (2018/2019).** Atlas of the Underworld. *Tectonophysics*, 723, 309–448 (`atlas-of-the-underworld.org`). *(Full 100-slab catalog opened.)*
- **Yu, S., & Garnero, E. J. (2018).** Ultra-low velocity zone locations: A global assessment. *Geochemistry, Geophysics, Geosystems*, 19 (`github.com/ULVZ-Database/ULVZ-Database`). *(All 96 Fresnel-zone grids opened.)*
- **Global Seismic Tomography Repository (`github.com/shuleyu/seismic-tomography-models`).** 12 S-wave (`S40RTS`, `SEMUCB-WM1`, `SGLOBE-rani`, `SEISGLOB2`, `SP12RTS`, `SPani`, `TX2011`, `HMSL-S06`, `GyPSuM`, `S362ANI`, `S362WMANI`, `SAW642ANb`) and 3 P-wave (`LLNL-G3Dv3`, `MITP08`, `GAP_P4`) global 3D NetCDF3 models. *(All 15 NetCDF3 grids opened and standardized.)*

### 6.2 Methodological & Background Literature Cited In-Text (Not Opened as Primary Data Sources)
- **Shoemake, K. (1992)** (uniform random $\mathrm{SO}(3)$ unit-quaternion sampling); **Cottaar, S., & Lekić, V. (2016)** (*GJI*, lower-mantle $k$-means cluster vote-map methodology); **Jackson, M. G., Becker, T. W., & Konter, J. G. (2018b)** (*G3*, `10.1029/2018GC007552`, summarized in Jackson et al. 2021); **Davaille, A. (1999)** & **Jellinek, A. M., & Manga, M. (2004)** (thermochemical plume entrainment scaling); **Hirose, K., Fei, Y., Ma, Y., & Mao, H.-K. (1999)** (660–720 km MORB garnetite buoyancy crossover); **Ito, G., & Mahoney, J. J. (2005)** & **Stracke, A., & Bourdon, B. (2009)** (two-lithology melting-column dilution); **Workman, R. K., & Hart, S. R. (2005)**, **Rudnick, R. L., & Gao, S. (2003)**, **Stracke, A., et al. (2003)**, & **Kelley, K. A., et al. (2005)** (mantle/crust trace-element concentrations); **Davison, S., et al. (2024)** (*G3*, `10.1029/2024GC011559`, St. Helena ULVZ).

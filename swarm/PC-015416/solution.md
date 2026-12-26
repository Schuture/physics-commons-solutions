# PC-015416: Separating Equation-of-State and Progenitor Effects in the Neutrino Signal of a Failed Supernova

## 1. Exact Scope and Core Finding

**Scope.** We test detector-level EOS–progenitor separability using **only observable neutrino quantities** (no internal proto-neutron-star mass $M_{\mathrm{grav}}^{\mathrm{PNS}}$, entropy $\tilde{s}$, or compactness $\xi$) across **8 open simulation suites** from `SNEWS2/snewpy-models-ccsn` (156 models total; 5 nuclear EOSs: `LS220`, `HShen`/`Shen`, `SFHo`, `Togashi`, and hybrid hadron-quark `STOS_HybridQuark`; 5 detectors: SK 32 kt, HK 187 kt, JUNO 20 kt, DUNE 40 kt, IceCube 5160 DOMs; 3 flavor-conversion regimes: `Unosc`, adiabatic MSW `NMO`, and `IMO`; energy integration grid $E_{\max}=200$ MeV, $N_E=400$, $\Delta E=0.5$ MeV).

**Headline result (`verdict: "partial"` — clean in-suite positive bound + sharp cross-code negative finding):**
1. **Within a single fixed transport code (`OConnor_2013`, 32 solar-$Z$ WH07 progenitors $\times$ `{LS220, HShen}`, $t\in[0.01,0.45]$ s), the EOS–progenitor degeneracy IS broken completely without knowing the distance $d$ or mass ordering.** Multiple purely distance-free observable pairs achieve **100% Leave-One-Progenitor-Out (LOPO) accuracy (AUC = 1.000)**; full binned time–energy Poisson profile-likelihood template matching (marginalized over all 32 progenitors, free unknown distance $d$, unknown NMO vs IMO, energy bins covering up to 99–101 MeV, and exact per-distance IceCube deadtime) separates `LS220` from `HShen` at $\ge 3\sigma$ ($\Delta C = 9.0$) out to **$d_{\max} = 22.5$ kpc (SK 32 kt; 18.9 kpc at 22.5 kt), $54.3$ kpc (HK), $20.6$ kpc (JUNO), $27.8$ kpc (IceCube, rate-only), $11.8$ kpc (DUNE), and $62.0$ kpc (4-detector Network)** in NMO, and **$12.6, 30.4, 11.5, 19.3, 14.3$, and $38.4$ kpc** in IMO (worst-case progenitor: $34.1$ kpc NMO / $25.3$ kpc IMO for the Network; reverse `HShen`-true Network NMO $47.8$ kpc). Ablation in HK (10 kpc, NMO, free $d$) shows **joint time–energy evolution carries most of the power**: $\Delta C = 265.5$ (joint) vs $54.2$ (time-only, 20%) vs $19.9$ (energy-only, 7.5%).
2. **Critical negative finding (transport/code systematic floor eliminates *all* single-feature EOS diagnostics in both physical mass orderings):** Holding both the progenitor (`s40WH07`) and EOS (`LS220`) fixed, updating `GR1D` M1 neutrino microphysics from `OConnor_2013` (which lacked inelastic $\nu$–$e^-$ scattering, weak magnetism, and bremsstrahlung; `arXiv:1207.1100`) to `OConnor_2015` (`arXiv:1411.7058`) shifts $\langle E_{e^+}\rangle_{[0.35,0.45\,\mathrm{s}]}$ by **$6.21$ / $6.31$ / $7.16$ MeV** (`Unosc`/`NMO`/`IMO`) — **$1.95\times$ / $2.12\times$ / $2.71\times$ larger than the `LS220`–`HShen` shift ($3.18$ / $2.97$ / $2.64$ MeV)**. Consequently, at $|\Delta_{\mathrm{EOS}}|/\max(|\Delta_{\mathrm{GR1D}}|,|\Delta_{\mathrm{1Dv3D}}|) \ge 2$, **`0/21` features survive in `NMO` and `0/21` survive in `IMO`** (in `Unosc`, only `dlnE_dlnR_IBD` passes at $27.1\times/3.1\times$, and it fails OOD by labeling `OC15`, all 3 `Walk_2019` sightlines, `NK_Shen`, and `NK_Togashi` as `HShen`). In particular, the O'Connor & Ott (2013) §V.3 / Fig. 8 plane `(N_IBD_400, E_IBD_400)` yields **0/4 (0%) accuracy on failed-SN out-of-distribution `LS220` models** (`OC15` + 3 `Walk_2019` 3D sightlines; exploding reference `SK15 s27 LS220` also falls on the `HShen` side). Previously borderline spectral width `E_std_over_mean` (properly defined as single-window pooled $\sigma_{E_{e^+}}/\langle E_{e^+}\rangle$ on $[0.10,0.45]$ s at $E_{\max}=200$ MeV) has poor in-suite discrimination (`D_M=0.643`, `LOPO acc=0.625`, `AUC=0.655`, `overlap=0.828`) and **fails the 3D floor** (`SNR_3D = 0.32×` true pooled; `0.39×` resolution-folded HK pooled). By contrast, **3D viewing-angle SASI anisotropy is small**: across `Walk_2019 s40.0c`'s 3 sightlines, peak-to-peak spread / $|\Delta_{\mathrm{EOS}}|$ is $0.01$–$0.29$ unsmoothed and $0.02$–$0.05$ for energy/slope features with $\tau=10$ ms boxcar smoothing.

---

## 2. Literature Context and Closest Prior Result

- **Closest prior result:** **O'Connor & Ott (2013, ApJ 762, 126, [`arXiv:1207.1100v2`](https://arxiv.org/abs/1207.1100)) §V.3 & Fig. 8** (opened HTML) showed qualitatively that plotting $\langle E_{\bar\nu_e}\rangle$ vs cumulative emitted $\bar\nu_e$ energy at 100/200/300 ms separates `LS220` from `HShen` across 32 WH07 progenitors *assuming known distance, no flavor oscillations, and infinite statistics*, without testing detector-level profile-likelihood reach, unknown $d$, NMO/IMO, third/fourth EOSs, code/opacity systematic floors, or 3D sightline effects.
- **Other opened sources:**
  - **da Silva Schneider et al. (2020, ApJ 894, 4, [`arXiv:2001.10434v1`](https://arxiv.org/abs/2001.10434))** (opened HTML): 45 progenitors (baseline EOS) + 6 compact progenitors $\times$ 49 SRO EOSs ($s_M, s_P$) in 1D. Shows interior PNS $(M_{\mathrm{grav}}^{\mathrm{PNS}}, \tilde{s})$ tracks are nearly EOS-independent until collapse at $M_{\mathrm{grav}}^{\max}(\tilde s)$, with **zero** detector-level tests.
  - **O'Connor (2015, ApJS 219, 24, [`arXiv:1411.7058`](https://arxiv.org/abs/1411.7058))** (opened HTML): updated GR1D M1 transport with weak magnetism/recoil and inelastic scattering.
  - **Nakazato et al. (2013)** (`Shen` BH model), **Nakazato et al. (2015, ApJ 804, 75, [`arXiv:1503.01236`](https://arxiv.org/abs/1503.01236))** (`LS220` BH model), and **Nakazato, Sumiyoshi & Togashi (2021, PASJ 73, 639, [`arXiv:2103.14386`](https://arxiv.org/abs/2103.14386))** (`Togashi` BH model; `SNEWS2/snewpy-models-ccsn/models/Nakazato_2013/README.md`).
  - **Zha, O'Connor & Schneider (2021, ApJ, [`arXiv:2103.02268`](https://arxiv.org/abs/2103.02268))** (opened HTML): 21 failing GR1D M1 models with a hybrid hadron-quark phase-transition EOS (15 hosted in `SNEWS2/snewpy-models-ccsn`).
  - **Walk et al. (2020, PRD 101, 123013, [`arXiv:1910.12971v2`](https://arxiv.org/abs/1910.12971))** (opened HTML): 3D `Prometheus-Vertex` BH-forming collapses ($40, 75\,M_\odot$, `LS220`).
  - **Choi, Burrows & Vartanyan (2025, PRD, [`arXiv:2503.07531v2`](https://arxiv.org/abs/2503.07531))** (opened HTML): 24 3D `Fornax` models, single EOS (`SFHo`).
  - **Nakanishi et al. / Super-K (2026, ApJL 997:L9, [`arXiv:2511.03470v2`](https://arxiv.org/abs/2511.03470))** (opened HTML): M31-2014-DS1 neutrino upper limit ($E_{\bar\nu_e}<1.76\times10^{53}$ erg, 90% CL).
  - **Abbasi et al. / IceCube (2011, A&A 535, A109, [`arXiv:1108.0171`](https://arxiv.org/abs/1108.0171))** (opened HTML): exact $V_\gamma^{\mathrm{eff}} = 0.163\,\mathrm{m}^3$, $N_\gamma = 178\,E_e$, $\epsilon_{\mathrm{dead}} = 0.87/(1 + r_{\mathrm{SN}}\tau)$ ($\tau=250\,\mu$s), $R_{\mathrm{bkg}} = 286\,\mathrm{Hz}\times 5160$.
  - **Seadrow et al. (2018, [`arXiv:1804.00689`](https://arxiv.org/abs/1804.00689))**, **Kresse et al. (2021, [`arXiv:2010.04728`](https://arxiv.org/abs/2010.04728))**, **Warren et al. (2020, [`arXiv:1912.03328`](https://arxiv.org/abs/1912.03328))**, **Gallo Rosso et al. (2018, [`arXiv:1809.09074`](https://arxiv.org/abs/1809.09074))**, **Ivanov & Fernández (2021, [`arXiv:2101.02712`](https://arxiv.org/abs/2101.02712))**, **Janka (2025, [`arXiv:2502.14836`](https://arxiv.org/abs/2502.14836))** (§5.0.2), **Mitra (2026, [`arXiv:2607.06736`](https://arxiv.org/abs/2607.06736))**.
- **What is new here:** First systematic observable-only + full detector-level profile-likelihood test of EOS–progenitor degeneracy breaking across SK/HK/JUNO/DUNE/IceCube+Network with free distance, unknown NMO/IMO, Leave-One-Progenitor-Out, finite-MC validation, **explicit same-progenitor/same-EOS transport-code systematic floor controls**, and 3D spiral-SASI sightline + smoothing robustness across 8 public suites (5 EOSs).

---

## 3. Data Audit, Unit Fixes, Forward Model, and Validation

### 3.1 Datasets & Critical Upstream Convention Fixes Caught
All data loaded from `SNEWS2/snewpy-models-ccsn` (`loaders.py`). Three non-obvious format pitfalls caught and fixed:
1. **`OConnor_2015` (`M1_neutrinos.dat`)**: Column 4 (`L_NU_X`) stores the **4-flavor sum**; fixed `L_nux *= 0.25`.
2. **`Zha_2021` (`s16..s33.dat`)**: Requires **both** subtracting `#tbounce` ($0.225$–$0.309$ s) from column 1 **and** dividing column 4 (`L_nux`) by 4.
3. **`Fornax_2024` (`nustat.{0,1,2}.dat` vs `lum_spec_*.h5`)**: `nustat` col 2 is $L/10^{75}\,\mathrm{erg\,s^{-1}}$ (`nu2 *= 0.25`); SNEWPY's `Fornax_2024` loader multiplies `g_i * degroup`, overestimating $L$ by $\sim 7\times$.

Suites (156 models): `OConnor_2013` (32 WH07 $\times$ `{LS220, HShen}`, GR1D M1, $t\in[-0.02,0.50]$ s), `OConnor_2015` (`s40` `LS220`, $t_{\rm BH}=0.537$ s), `Nakazato` BH (`s30, Z=0.004`: `LS220` $0.342$ s [2015], `Togashi` $0.533$ s [2021], `Shen` $0.842$ s [2013]), `Zha_2021` (15 failing `STOS_HybridQuark`, $t_{\rm BH}=0.349$–$2.648$ s), `Warren_2020` (`stir_a1.23`, 64 failing `SFHo`), `Sukhbold_2015` (`s27.0` `{LS220, SFHo}`, **exploding** 1D Vertex reference models, $t_{\rm end}=15.44/11.17$ s — excluded from failed-SN OOD denominators), `Walk_2019` (3D Vertex `LS220`: `s40.0c` 3 sightlines $t_{\rm BH}=0.572$ s, `s75.0c` 2 sightlines $0.249$ s), `Fornax_2024` (3D Fornax `SFHo`: `12.25` $2.061$ s, `14` $2.707$ s).

### 3.2 Detector Forward Model (`detectors.py`)
- Pinched Fermi–Dirac (Keil+2003) on uniform grid $E\in[0.5, 200.0]$ MeV ($N_E=400$, $\Delta E=0.5$ MeV).
- Adiabatic MSW ($\sin^2\theta_{12}=0.307$, $\sin^2\theta_{13}=0.022$): `Unosc` $(1,1)$, `NMO` $(0.022,0.678)$, `IMO` $(0.300,0.022)$.
- SNOwGLoBES cross-section tables `xs_ibd.dat` (SV03 analytic continuation above 100 MeV) and `xs_nue_Ar40.dat` (clamped at 100 MeV; 1.7% of `OC13 s40 IMO` DUNE lies $>100$ MeV).
- **SK**: 32 kt H$_2$O ($E_{e^+}\ge 3.5$ MeV, $\sigma=0.397\sqrt{E}+0.0349E$ MeV; 22.5 kt scales $d_{\max}$ by $\sqrt{22.5/32}=0.8385$). **HK**: 187 kt H$_2$O. **JUNO**: 20 kt LAB ($E_{e^+}\ge 0.5$ MeV, $\sigma=0.030\sqrt{E}$ MeV). **DUNE**: 40 kt LAr (86% eff, $E_\nu\ge 5.0$ MeV, $\sigma=0.11\sqrt{E}+0.02E$ MeV). **IceCube**: 5160 DOMs, $V_e^{\rm eff}=29.014\,E_e\,\mathrm{m^3}$ (`1108.0171`), $R_{\rm bkg}=286\times 5160\,\mathrm{s}^{-1}$; **exact deadtime $\epsilon_{\rm dead}(d)=0.87/(1 + r_{\rm SN}(d)\cdot 250\,\mu\mathrm{s})$ applied per distance $d$** from pre-deadtime raw counts `R_raw`.

### 3.3 Validation & Convergence Summary (`validate_pipeline.py`)
- **`OConnor_2013` Table 1 (all 64 models, SK 32 kt, `Unosc`, 10 kpc):**
  - $N_{400\mathrm{ms}}$: median **`+0.73%`**, max $|\mathrm{diff}|$ = **`1.40%`** (`s40 LS220`: $7.225$ vs $7.23$; `s40 HShen`: $5.745$ vs $5.75$).
  - $N_{200\mathrm{ms}}$: median **`-2.14%`**, max **`4.21%`**; **exact 5 ms bin-edge check:** `s40 LS220` $[0,0.205]$ s gives **`2.487` vs `2.49` (`-0.12%`)**.
  - $E_{400\mathrm{ms}}(\bar\nu_e,\mathrm{LS220})$: median **`-0.11%`**, max **`0.17%`**.
- **Raw 24-group simulated spectra vs pinched-FD (`OConnor_2013`, $[0.05,0.45]$ s, SK, sign `(pinched-raw)/raw`, exact recursive group widths & 10 kpc flux):** `s12 LS220`: $N=2292.9$ vs $2293.4$ (**`-0.02%`**), $\langle E_{e^+}\rangle=22.802$ vs $22.760$ MeV (**`+0.18%`**); `s40 LS220`: $N=8425.1$ vs $8428.7$ (**`-0.04%`**), $\langle E_{e^+}\rangle=28.945$ vs $28.880$ MeV (**`+0.23%`**).
- **Cross-suite 10 kpc sanity:** `Walk_2019 s40 dir1` SK 22.5 kt peak $=19.94\,\mathrm{ms}^{-1}$ (`1910.12971` Fig. 14 $\sim 15$–$20\,\mathrm{ms}^{-1}$); `Fornax_2024 12.25` peak SK $=6.60\,\mathrm{ms}^{-1}$, DUNE $=7.66\,\mathrm{ms}^{-1}$, IceCube $=534\,\mathrm{ms}^{-1}$.
- **Numerical convergence (`IMO`, worst-case high-energy tail):**
  - **$E_{\max}$ sweep ($\Delta E=0.5$ MeV, vs $E_{\max}=300$ MeV):** `OC13 s40 LS220` (`[0.01,0.45]` s): $E_{\max}=100$ gives `-0.702%` (SK) / `-1.325%` (DUNE), **`E_max=200` gives `-0.000%` / `-0.000%`**. `NK_s30z004_Togashi` (`[0.01,0.533]` s): $E_{\max}=100$ gives **`-5.780%` (SK) / `-8.379%` (DUNE)**, $E_{\max}=120$ gives `-2.581% / -2.972%`, **`E_max=200` gives `-0.089%` / `-0.062%`**.
  - **$N_E$ sweep (`s40 LS220`, `IMO`, $E_{\max}=200$ MeV):** `N_E=400` vs `1200` differs by `0.0000%` (SK), `0.0000%` (IC), `+0.0030%` (DUNE).
  - **Time grid ($dt=1..20$ ms, exact $[0,0.400]$ s):** `1 ms` vs `20 ms` differs by **`+0.0606%`**.
  - **Template binning (`HK NMO free-d @ 20 kpc`, 4-prog med/min $\Delta C$):** `9×16`: $90.46/15.32$; `18×32`: $94.23/15.30$; `36×64`: $91.55/14.74$ ($\le 2.8\%$).
- **Null Poisson deviance (`N_MC=4000`, `df=20`):** mean $=19.96$, var $=40.24$, KS $=0.0073$, **`p = 0.982`**.

---

## 4. Quantitative Results

### 4.1 Analysis A — Observable-Only Feature & Pair Separability (`OConnor_2013` $32\times 2$)
21 observable features (6 distance-dependent, 15 distance-free) and all 210 pairs via Leave-One-Progenitor-Out (LOPO) LDA (`fig1_degeneracy_planes.png`).

| Ordering | Best single feature (free $d$) | $D_M$ | LOPO acc / AUC | Best distance-free pair | $D_M$ / LOPO acc | O'Connor & Ott (2013) Fig. 8 (`N_IBD_400`, `E_IBD_400`) |
|---|---|---:|---:|---|---:|---:|
| `Unosc` | `E_std_over_mean` ($0.427/0.420$) | 3.64 | 0.953 / 0.994 | `(E_std_over_mean, N_DUNE_over_IBD)` | 5.34 / 0.969 | 10.29 / 1.000 |
| `NMO` | `E_IBD_100` ($22.4/21.7$ MeV) | **5.19** | **1.000 / 1.000** | `(N_IC_over_IBD, w_burst_DUNE)` | 8.19 / **1.000** | 11.06 / 1.000 |
| `IMO` | `E_IBD_100` ($31.9/31.0$ MeV) | **4.94** | **1.000 / 1.000** | `(E_IBD_100, E_IBD_200)` | 9.73 / **1.000** | 3.16 / 1.000 |

- In a 40 ms window at 10 kpc (`NMO`, `s20 LS220`), the Poisson+resolution error on `E_IBD_100` is $\sigma=0.621$ MeV (SK), $0.675$ MeV (JUNO), and $0.257$ MeV (HK, $2.6\sigma$ for $0.68$ MeV shift) — and `E_IBD_100` fails the code systematic floor below (`0.16×` GR1D / `0.39×` 3D).

### 4.2 Analysis B — Full Time–Energy Template-Bank Galactic Reach $d_{\max}$ ($3\sigma$, $\Delta C = 9.0$)
Energy bins extended to cover the `IMO` tail: SK/HK `[3, 99]` MeV (32 bins), JUNO `[1.5, 99.5]` MeV (49 bins), DUNE `[5, 101]` MeV (32 bins); 18 time bins on `[0.01, 0.45]` s; exact IceCube deadtime per $d$. Entries show **median $d_{\max}$ (worst-case progenitor)** in kpc (`fig2_detector_reach.png`).

| Detector | `known d`, `Unosc` | `free d`, `Unosc` | `free d`, `NMO` | `free d`, `IMO` | `free d`, unk. ord. (`NMO`/`IMO`) | $\Delta C$ @ 10 kpc (`free d`, `NMO`) |
|---|---:|---:|---:|---:|---:|---:|
| **SK (32 kt)** | 30.3 (20.7) | 25.6 (7.7) | **22.5 (10.8)** | **12.6 (8.5)** | 22.5 / 12.6 | 45.4 |
| **HK (187 kt)** | 73.1 (50.1) | 61.8 (18.5) | **54.3 (26.1)** | **30.4 (20.6)** | 54.3 / 30.4 | 265.5 |
| **JUNO (20 kt)** | 27.9 (19.1) | 23.4 (6.9) | **20.6 (9.8)** | **11.5 (7.8)** | 20.6 / 11.5 | 38.1 |
| **DUNE (40 kt)** | 26.1 (14.6) | 20.1 (6.2) | **11.8 (8.0)** | **14.3 (8.5)** | 11.8 / 14.3 | 12.5 |
| **IceCube (rate-only)** | 35.8 (18.7) | 29.8 (13.7) | **27.8 (11.8)** | **19.3 (7.0)** | 27.8 / 19.3 | 355.9 |
| **Network (HK+JU+DU+IC)** | 83.8 (56.5) | 71.4 (23.6) | **62.0 (34.1)** | **38.4 (25.3)** | **62.0 / 38.4** | **751.8** |

- **SK 22.5 kt fiducial scaling:** $22.5\sqrt{22.5/32} = \mathbf{18.9}$ kpc (`NMO`, `free d`).
- **Reverse direction (`HShen` true vs `LS220`, Network, `NMO`, free $d$, unk. ord.):** $d_{\max} = \mathbf{47.8}$ kpc median ($38.1$ kpc worst).
- **Network synergy & scaling (`NMO`, `free d`):** At 10 kpc, sum of individual $\Delta C = 265.5 + 38.1 + 12.5 + 355.9 = 672.0 < \mathbf{751.8}$ ($+11.9\%$ from shared $d$). At 30/50 kpc, IceCube falls as $\sim d^{-4}$ ($6.7/0.9$) while HK falls as $d^{-2}$ ($29.5/10.6$).
- **Ablation (`free d`, `NMO`, 10 kpc, med/min $\Delta C$):** HK joint **$265.5$** vs time-only $54.2/1.7$ vs energy-only $19.9/4.9$; JUNO $38.1$ vs $7.5/0.2$ vs $3.0/0.7$; DUNE $12.5$ vs $2.1/0.1$ vs $0.2/0.0$.
- **Finite-MC verification (HK `NMO` `free d`, 240 draws over `{s12,s20,s30,s40}`):** 10 kpc: $P_{\rm corr}=1.000, P(\Delta C\ge9)=1.000$, MC med $366.9$ vs Asimov $376.9$; 20 kpc: $0.988/0.921$, $88.4$ vs $94.2$; 30 kpc: $0.958/0.808$, $39.8$ vs $41.9$; 50 kpc: $0.921/0.621$, $13.8$ vs $15.1$.

### 4.3 Analysis C — Critical Transport / Code Systematic Floor Control
Same-progenitor (`s40WH07`), same-EOS (`LS220`) shifts on $[0.01,0.45]$ s (`fig3_systematic_floor.png`). **Rejection criterion:** $\mathrm{SNR}_{\rm sys} = |\Delta_{\rm EOS}|/\max(|\Delta_{\rm GR1D}|,|\Delta_{\rm 3D}|) < 2$.

| Ordering | Surviving ($\mathrm{SNR}_{\rm sys}\ge 2$) | GR1D-only pass ($\ge 2\times$) | Top features (`SNR vs GR1D / vs 3D`) |
|---|---|---:|---|
| `Unosc` | **1/21** (`dlnE_dlnR_IBD`, $27.1\times/3.1\times$, **fails OOD**) | 4/21 | `w_burst_DUNE` ($1.7/0.7$), `E_std_over_mean` ($11.1/0.7$), `E_IBD_400` ($0.5/0.5$), `N_IBD_400` ($0.3/0.5$) |
| `NMO` | **0/21** | 7/21 | `w_burst_DUNE` ($2.2/1.7$), `dlnE_dlnR_IBD` ($3.1/1.3$), `t50_IBD` ($23.0/1.0$), `f_late_IBD` ($44.8/0.6$), `E_std_over_mean` ($20.6/0.3$), `E_IBD_400` ($0.5/0.4$) |
| `IMO` | **0/21** | 0/21 | `w_burst_DUNE` ($1.96/8.0$), `dE_dt_IBD` ($0.7/0.4$), `E_IBD_400` ($0.4/0.2$), `E_IBD_100` ($0.11/0.11$) |

**OOD misclassification of `OC13`-trained NMO classifiers** on **4 failed-SN `LS220` OOD runs** (`OC15 s40` + `Walk19 s40` $\times 3$; exploding 1D reference `SK15 s27 LS220` reported separately):
- **`(E_IBD_400, N_IBD_400)` (O'Connor & Ott 2013 Fig. 8):** **0/4 (0%) failed-SN `LS220` OOD accuracy** (`OC15`: score $-90.6$; `Walk19`: $-224.7$ to $-237.1$, ALL misclassified as `HShen`; exploding ref `SK15 s27 LS220`: $-145.5$).
- **`(E_IBD_all, N_IC_over_IBD)`:** **0/4 (0%)**.
- **`(E_IBD_all, dE_dt_IBD)`:** **2/4 (50%)**, splits `Walk19` across sightlines ($+4.91, -1.29, +4.13$).
- **`(E_IBD_400, E_DUNE_over_IBD)`:** **4/4 false positive** — labels *every* modern run `LS220` (64/64 `W20 SFHo`, 13/13 `Zha21`, 2/2 `Fornax24`, `NK_Togashi`, AND stiff `NK_Shen` $+7.24$).
- **`E_std_over_mean` (`NMO`, corrected single-window `[0.10,0.45]` s pooled definition):** poor in-suite separability (**`D_M=0.643`, `LOPO acc=0.625`, `AUC=0.655`, `overlap=0.828`**) and **fails 3D floor** (`SNR_3D = 0.32×`, `SNR_GR1D = 20.6×`). Independent check using the **resolution-folded pooled HK histogram** on `[0.10,0.45]` s gives `|dEOS|=0.00784`, `dGR1D=0.00207` (`3.80×`), **`d3D=0.02005` (`0.39×` — fails!)**, MC `s20 LS220` `10 kpc`: `std=0.00331` ($2.37\sigma$), `5 kpc`: `std=0.00156` ($5.03\sigma$). Thus **no single summary feature survives both the in-suite degeneracy and the cross-code/3D floor**.

### 4.4 Analysis D — Full-to-BH Multi-EOS, Hybrid Quark PT, and 3D Sightline Robustness
1. **`Nakazato` `s30` ($Z=0.004$, 3 EOSs, `NMO`, 10 kpc, $E_{\max}=200$ MeV; `fig4a`):**
   - `LS220` (2015): $t_{\rm BH}=0.342$ s, $E_{\rm tot}=150.6$ B, $N_{\rm SK}=4962$, $E_{\rm JU,end}=34.47$ MeV, $dE/dt=31.75$ MeV/s, `IC/SK=105.2`.
   - `Togashi` (2021): $t_{\rm BH}=0.533$ s, $E_{\rm tot}=233.9$ B, $N_{\rm SK}=10149$, $E_{\rm JU,end}=49.67$ MeV, **`dE/dt=66.07` MeV/s**, `IC/SK=120.3`.
   - `Shen` (2013): $t_{\rm BH}=0.842$ s, $E_{\rm tot}=333.2$ B, $N_{\rm SK}=15752$, $E_{\rm JU,end}=50.59$ MeV, **`dE/dt=28.96` MeV/s**, `IC/SK=126.4`.
   - `Togashi` and `Shen` end at nearly identical mean energy ($49.7$ vs $50.6$ MeV) yet differ **`2.28×`** in $dE/dt$ and $1.58\times$ in $t_{\rm BH}$.
   - **Direct `alpha_x` audit on `[0.01, 0.34]` s:** `NK_LS220` has median **`0.812`**, $L$-weighted mean **`0.843`** (`0.405` is only the single snapshot at $t=0.10$ s) — slightly *more* pinched than `NK_Shen` (`0.798 / 0.756`; `NK_Togashi`: `1.040 / 0.998`). Thus the `NK_LS220 - NK_Shen` sign reversals reflect differences in the underlying Boltzmann–leakage transport/evolution, not a globally unpinched `alpha_x = 0.41`.
2. **Same-code `GR1D M1` (`OC15 s40 LS220` vs `Zha_2021` `STOS_HybridQuark`):** `E_IBD_100` shifts only $0.23$–$0.30$ MeV (`18.59` vs `18.29–18.36`), while `E_IBD_400` (`30.04` vs `25.61–26.28`) and `IC/IBD` (`90.9` vs `80.9–82.8`) separate cleanly. **10/15 `Zha_2021` models show post-0.1 s quark-PT bursts** (`PT_ratio` $1.66$–$32.51$), verified physically in `s25` ($t_{\rm peak}=0.5823$ s, $L_{\bar\nu_e}$ $49.1\to 205.8$ B/s over $\sim 4$ ms with ringdown; `fig4a` inset).
3. **3D viewing-angle spread & SASI smoothing (`Walk_2019 s40.0c`, 3 sightlines, `NMO`; `fig4b`):** `tau=0` ms `ptp/|dEOS|`: `IC/IBD=0.01`, `E_DU/IBD=0.03`, `E_all=0.05`, `dE/dt=0.12`, `N_IBD=0.25`, `f_late=0.29`; at `tau=10` ms `E_all=0.02`, `dE/dt=0.05`.

---

## 5. Weakest Steps and Limitations
1. **Cross-code systematic floor relies on a single matched progenitor/EOS (`s40WH07`, `LS220`: `OC13` vs `OC15` vs `Walk19`)** where `OC13` lacked inelastic scattering, weak magnetism, and bremsstrahlung. A uniform multi-EOS, multi-progenitor, full-to-BH 3D suite using identical modern neutrino microphysics would sharply narrow the true floor and test whether joint time–energy likelihood or $t_{\rm BH}+dE/dt$ generalize across codes.
2. **No collective/fast-flavor oscillations** (only adiabatic MSW `NMO`/`IMO` and `Unosc`), no rotation (shifts $\langle E\rangle$ down 1–2+ MeV per `1207.1100` §V.3), no full-duration ($>0.45$ s) multi-EOS progenitor grid in `OConnor_2013`, `DUNE` uses incoming $E_\nu$ (with resolution smearing) and `xs_nue_Ar40` clamped flat above 100 MeV (`1.7%` of `OC13 s40 IMO` lies $>100$ MeV), and `IceCube` `free_scale` profiles linearly on `mu_ic(d)` evaluated with exact deadtime at `d_kpc`.
3. **Single-feature `Unosc` survivor `dlnE_dlnR_IBD` fails OOD**, and `0/21` features survive in `NMO`/`IMO` — meaning EOS inference from a Galactic failed SN *today* would be dominated by transport/microphysics mismatch unless matched to modern multi-EOS waveforms.

---

## 6. Files and Exact Reproduction Command

- Code: `work/PC-015416/loaders.py`, `work/PC-015416/detectors.py`, `work/PC-015416/validate_pipeline.py`, `work/PC-015416/analyze_degeneracy.py`, `work/PC-015416/followup_checks.py`, `work/PC-015416/make_figures.py`.
- Data/results: `work/PC-015416/validation_results.json`, `work/PC-015416/results.json`, `work/PC-015416/oc13_features.json`, `work/PC-015416/followup_results.json`, `work/PC-015416/fig1_degeneracy_planes.png` .. `fig4_fullbh_and_3d.png`.
- Reproduce (~4.6 min on 2 CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 work/PC-015416/validate_pipeline.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 work/PC-015416/analyze_degeneracy.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 work/PC-015416/followup_checks.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 work/PC-015416/make_figures.py
```

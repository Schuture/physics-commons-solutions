# PC-015416: Separating Equation-of-State and Progenitor Effects in the Neutrino Signal of a Failed Supernova

## 1. Exact Scope and Core Finding

**Scope.** We test detector-level EOS–progenitor separability using **only observable neutrino quantities** (no internal proto-neutron-star mass $M_{\mathrm{grav}}^{\mathrm{PNS}}$, entropy $\tilde{s}$, or compactness $\xi$) across **8 open simulation suites** from `SNEWS2/snewpy-models-ccsn` (156 models total; 5 nuclear EOSs: `LS220`, `HShen`/`Shen`, `SFHo`, `Togashi`, and hybrid hadron-quark `STOS_HybridQuark`; 5 detectors: SK 32 kt, HK 187 kt, JUNO 20 kt, DUNE 40 kt, IceCube 5160 DOMs; 3 flavor-conversion regimes: `Unosc`, adiabatic MSW `NMO`, and `IMO`; energy integration grid $E_{\max}=200$ MeV, $N_E=400$, $\Delta E=0.5$ MeV).

**Headline result (`verdict: "partial"` — in-suite GR1D-2013 positive reach + separated 2013-to-2015 vs 2015-to-3D systematic audit):**
1. **Within a single fixed 1D transport suite (`OConnor_2013`, 32 solar-$Z$ WH07 progenitors $\times$ `{LS220, HShen}`, $t\in[0.01,0.45]$ s), `LS220` and `HShen` are separable without knowing the distance $d$ or mass ordering, with performance governed by counting statistics at Galactic distances.** On **noiseless model curves**, multiple distance-free single features (e.g., `E_IBD_100`) and observable pairs achieve **100% Leave-One-Progenitor-Out (LOPO) LDA accuracy (AUC = 1.000)** in both `NMO` and `IMO`. Once **10 kpc Poisson counting and energy-resolution noise** is included across all 32 progenitors, a single threshold on the 40 ms `E_IBD_100` window drops to **69.2% (SK 32 kt; 66.6% at 22.5 kt), 67.9% (JUNO), and 86.5% mean / 87.3% median (HK)** in `NMO` (**69.1%, 66.6%, 67.9%, and 86.2% / 87.8%** in `IMO`), and the top noiseless distance-free pairs drop to **83.6%–91.1%** (`(N_IC_over_IBD, w_burst_DUNE)`, NMO, noiseless-trained; **87.0%–95.5%** noise-aware). By contrast, **full binned time–energy Poisson profile-likelihood template matching** (marginalized over all 32 progenitors, free unknown distance $d$, unknown NMO vs IMO, energy bins up to 99–101 MeV, and exact per-distance IceCube deadtime) recovers **99.4% / 99.0% / 100.0%** in-bank (**97.4% / 96.7% / 99.3%** LOPO-bank) accuracy at 10 kpc in `NMO` for SK 32 kt / JUNO / HK (**95.1% / 93.6% / 100.0%** in-bank and **93.8% / 92.6% / 99.5%** LOPO-bank in `IMO`), and reaches $\ge 3\sigma$ ($\Delta C = 9.0$) out to median distances **$d_{\max} = 22.5$ kpc (SK 32 kt; 18.9 kpc at 22.5 kt), $54.3$ kpc (HK), $20.6$ kpc (JUNO), $27.8$ kpc (IceCube, rate-only), $11.8$ kpc (DUNE), and $62.0$ kpc (4-detector Network)** in `NMO`, and **$12.6, 30.4, 11.5, 19.3, 14.3$, and $38.4$ kpc** in `IMO` (worst-case progenitor: $34.1$ kpc NMO / $25.3$ kpc IMO for the Network; reverse `HShen`-true Network NMO $47.8$ kpc). Ablation in HK (10 kpc, NMO, free $d$) shows **joint time–energy evolution carries most of the power**: $\Delta C = 265.5$ (joint) vs $54.2$ (time-only, 20%) vs $19.9$ (energy-only, 7.5%).
2. **Separated code-update vs 1D-to-3D systematic control (narrowed negative finding tied to the 2013 GR1D baseline):** Holding both the progenitor (`s40WH07`) and EOS (`LS220`) fixed, we separate (a) the **2013-to-2015 GR1D 1D microphysics update** (`OConnor_2013` vs `OConnor_2015`, adding inelastic $\nu$–$e^-$ scattering, weak magnetism, and bremsstrahlung) from (b) the **2015 1D GR1D vs 3D Prometheus-Vertex shift** (`OConnor_2015` vs `Walk_2019 s40.0c`, max across 3 sightlines). For late-time mean positron energy $\langle E_{e^+}\rangle_{[0.35,0.45\,\mathrm{s}]}$ (`E_IBD_400`):
   - In **`NMO`**, `E_IBD_400` is **36.35 MeV** in 2013 GR1D, **30.04 MeV** in 2015 GR1D, and **29.39–29.54 MeV** in 3D `Walk_2019`. Thus the **2013-to-2015 microphysics shift is $6.31$ MeV** ($2.12\times$ the 2013 median `LS220`–`HShen` shift of $2.97$ MeV; ratio $0.47\times$), whereas the **2015-1D vs 3D shift is only $0.64$ MeV** ($0.22\times$ the 2013 EOS shift; **ratio $4.63\times$**).
   - In **`IMO`**, `E_IBD_400` is **44.45 MeV** (2013), **37.29 MeV** (2015), and **33.29–33.43 MeV** (3D): the 2013-to-2015 shift is **$7.16$ MeV** ($2.71\times$ the 2013 EOS shift of $2.64$ MeV; ratio $0.37\times$), and the 2015-vs-3D shift is **$4.00$ MeV** ($1.52\times$; ratio $0.66\times$).
   - In **`Unosc`**, `E_IBD_400` is **34.58 MeV** (2013), **28.36 MeV** (2015), and **27.87–28.05 MeV** (3D): **$6.21$ MeV** for 2013-to-2015 ($1.95\times$ the $3.18$ MeV EOS shift) vs **$0.49$ MeV** for 2015-vs-3D (**ratio $6.46\times$**).
   Evaluating the factor-2 rule $|\Delta_{\mathrm{EOS,2013}}| / |\Delta_{\mathrm{sys}}| \ge 2$ **separately** against each shift:
   - Against the **2015-1D vs 3D shift alone**, **3/21 features pass in `NMO`** (`N_IC_over_IBD` $6.14\times$, `E_IBD_400` $4.63\times$, `E_IBD_all` $2.85\times$), **3/21 pass in `IMO`** (`E_IBD_100` $5.06\times$, `E_IBD_200` $3.53\times$, `w_burst_DUNE` $2.48\times$), and **6/21 pass in `Unosc`** (`E_IBD_400`, `E_DUNE_all`, `dlnE_dlnR_IBD`, `N_IC_over_IBD`, `E_IBD_all`, `R_eff_400`). The NMO and IMO surviving sets are disjoint.
   - Against the **2013-to-2015 GR1D update alone**, **7/21 pass in `NMO`**, **0/21 in `IMO`**, and **4/21 in `Unosc`**.
   - **Combined (`0/21` in `NMO` and `IMO`):** None of the 21 features in `NMO` or `IMO` passes $\ge 2\times$ when **both** the 2013-to-2015 update and the 2015-vs-3D shift are enforced simultaneously (in `NMO` the 7 passing 13-vs-15 and 3 passing 15-vs-3D are disjoint; in `Unosc` only `dlnE_dlnR_IBD` passes both, and it fails OOD). Consequently, classifiers calibrated on the 2013 GR1D baseline fail on modern `LS220` runs (O'Connor & Ott 2013 §V.3 / Fig. 8 plane `(N_IBD_400, E_IBD_400)` yields **0/4 failed-SN `LS220` OOD accuracy**; exploding reference `SK15 s27 LS220` also falls on the `HShen` side). **However, because the `0/21` count relies on the 2013-to-2015 code update and our EOS shift $|\Delta_{\mathrm{EOS,2013}}|$ comes solely from the 2013 GR1D suite, this does not establish that all single-feature diagnostics fail among modern codes.**
   - Previously borderline pooled spectral width `E_std_over_mean` (single-window $[0.10,0.45]$ s at $E_{\max}=200$ MeV) still has weak in-suite discrimination (`D_M=0.643`, noiseless `LOPO acc=0.625`, `AUC=0.655`, `overlap=0.828`) and **fails the 2015-vs-3D check** (`0.32×` true pooled; `0.35×` resolution-folded HK pooled). By contrast, **3D viewing-angle SASI anisotropy is small**: across `Walk_2019 s40.0c`'s 3 sightlines, peak-to-peak spread / $|\Delta_{\mathrm{EOS,2013}}|$ is $0.01$–$0.29$ unsmoothed and $0.02$–$0.05$ for energy/slope features with $\tau=10$ ms boxcar smoothing.

---

## 2. Literature Context and Closest Prior Result

- **Closest prior result:** **O'Connor & Ott (2013, ApJ 762, 126, [`arXiv:1207.1100v2`](https://arxiv.org/abs/1207.1100)) §V.3 & Fig. 8** (opened HTML) showed qualitatively that plotting $\langle E_{\bar\nu_e}\rangle$ vs cumulative emitted $\bar\nu_e$ energy at 100/200/300 ms separates `LS220` from `HShen` across 32 WH07 progenitors *assuming known distance, no flavor oscillations, and infinite statistics*, without testing detector-level profile-likelihood reach, finite counting noise, unknown $d$, NMO/IMO, third/fourth EOSs, code-update vs 3D systematic shifts, or 3D sightline effects.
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
- **What is new here:** Systematic observable-only + full detector-level profile-likelihood test of EOS–progenitor separability across SK/HK/JUNO/DUNE/IceCube+Network with free distance, unknown NMO/IMO, noiseless vs 10 kpc Poisson+resolution LOPO evaluation, finite-MC validation, **separated same-progenitor/same-EOS 2013-to-2015 code-update vs 2015-1D-to-3D controls**, and 3D spiral-SASI sightline + smoothing robustness across 8 public suites (5 EOSs).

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
- **Raw 24-group simulated spectra vs pinched-FD (`OConnor_2013`, exact recursive group widths & 10 kpc flux; `followup_results.json` `raw_24group_osc_check`):** In `Unosc` (`[0.05,0.45]` s, SK), `s12 LS220`: $N=2292.9$ vs $2293.4$ (**`-0.02%`**), $\langle E_{e^+}\rangle=22.802$ vs $22.760$ MeV (**`+0.18%`**); `s40 LS220`: $N=8425.1$ vs $8428.7$ (**`-0.04%`**), $\langle E_{e^+}\rangle=28.945$ vs $28.880$ MeV (**`+0.23%`**). Extended across `Unosc`, `NMO`, and `IMO` for both `LS220` and `HShen` (`s12, s20, s40`, JUNO, dividing col 4 4-flavor $\nu_x$ sum by 4): pinched-FD matches exact 24-group `E_IBD_400` within **`+0.08%`–`+0.33%`** (`NMO`) and **`-0.31%`–`+0.74%`** (`IMO`), and preserves `LS220 - HShen` EOS shifts within $\le 1.5\%$ (`s40` `NMO` `E_IBD_400`: $5.838$ vs $5.795$ MeV; `IMO` `E_IBD_100`: $0.963$ vs $0.961$ MeV).
- **Cross-suite 10 kpc sanity:** `Walk_2019 s40 dir1` SK 22.5 kt peak $=19.94\,\mathrm{ms}^{-1}$ (`1910.12971` Fig. 14 $\sim 15$–$20\,\mathrm{ms}^{-1}$); `Fornax_2024 12.25` peak SK $=6.60\,\mathrm{ms}^{-1}$, DUNE $=7.66\,\mathrm{ms}^{-1}$, IceCube $=534\,\mathrm{ms}^{-1}$.
- **Numerical convergence (`IMO`, worst-case high-energy tail):**
  - **$E_{\max}$ sweep ($\Delta E=0.5$ MeV, vs $E_{\max}=300$ MeV):** `OC13 s40 LS220` (`[0.01,0.45]` s): $E_{\max}=100$ gives `-0.702%` (SK) / `-1.325%` (DUNE), **`E_max=200` gives `-0.000%` / `-0.000%`**. `NK_s30z004_Togashi` (`[0.01,0.533]` s): $E_{\max}=100$ gives **`-5.780%` (SK) / `-8.379%` (DUNE)**, $E_{\max}=120$ gives `-2.581% / -2.972%`, **`E_max=200` gives `-0.089%` / `-0.062%`**.
  - **$N_E$ sweep (`s40 LS220`, `IMO`, $E_{\max}=200$ MeV):** `N_E=400` vs `1200` differs by `0.0000%` (SK), `0.0000%` (IC), `+0.0030%` (DUNE).
  - **Time grid ($dt=1..20$ ms, exact $[0,0.400]$ s):** `1 ms` vs `20 ms` differs by **`+0.0606%`**.
  - **Template binning (`HK NMO free-d @ 20 kpc`, 4-prog med/min $\Delta C$):** `9×16`: $90.46/15.32$; `18×32`: $94.23/15.30$; `36×64`: $91.55/14.74$ ($\le 2.8\%$).
- **Null Poisson deviance (`N_MC=4000`, `df=20`):** mean $=19.96$, var $=40.24$, KS $=0.0073$, **`p = 0.982`**.

---

## 4. Quantitative Results

### 4.1 Analysis A — Observable-Only Feature & Pair Separability (`OConnor_2013` $32\times 2$): Noiseless vs 10 kpc Counting Noise
21 observable features (6 distance-dependent, 15 distance-free) and all 210 pairs via Leave-One-Progenitor-Out (LOPO) LDA (`fig1_degeneracy_planes.png`).

#### Noiseless model curves (infinite statistics)

| Ordering | Best single feature (free $d$) | $D_M$ | Noiseless LOPO acc / AUC | Best distance-free pair | $D_M$ / Noiseless LOPO acc | O'Connor & Ott (2013) Fig. 8 (`N_IBD_400`, `E_IBD_400`) |
|---|---|---:|---:|---|---:|---:|
| `Unosc` | `E_std_over_mean` ($0.427/0.420$) | 3.64 | 0.953 / 0.994 | `(E_std_over_mean, N_DUNE_over_IBD)` | 5.34 / 0.969 | 10.29 / 1.000 |
| `NMO` | `E_IBD_100` ($22.4/21.7$ MeV) | **5.19** | **1.000 / 1.000** | `(N_IC_over_IBD, w_burst_DUNE)` | 8.19 / **1.000** | 11.06 / 1.000 |
| `IMO` | `E_IBD_100` ($31.9/31.0$ MeV) | **4.94** | **1.000 / 1.000** | `(E_IBD_100, E_IBD_200)` | 9.73 / **1.000** | 3.16 / 1.000 |

#### Finite-counting-noise LOPO accuracy at 10 kpc (Poisson + exact CDF-integrated energy resolution, all 32 progenitors $\times$ 2 EOSs)
To quantify realistic Galactic performance, we fold every `OConnor_2013` model through exact CDF-integrated Gaussian detector energy resolution (`erf`, conserving counts to machine precision) and thresholds, draw Poisson event spectra at $d=10$ kpc (`n_mc=2000` per model for `E_IBD_100`, `n_mc=1000` for other features, pairs, and full template matching), and evaluate LOPO classification accuracy (mean across all 32 progenitors $\times$ 2 EOSs; `results.json` key `analysis_a_noisy_10kpc`, `fig5_noisy_lopo_10kpc.png`). For 2D pairs we report both noiseless-trained LOPO LDA and noise-aware LOPO LDA (trained on noisy draws of the 31 training progenitors, which avoids amplifying noise along steep noiseless decision boundaries).

| Classifier (10 kpc, `OConnor_2013` $32\times 2$) | Noiseless LOPO (NMO / IMO) | **SK 32 kt** (NMO / IMO) | **JUNO 20 kt** (NMO / IMO) | **HK 187 kt** (NMO / IMO) |
|---|---:|---:|---:|---:|
| **`E_IBD_100`** (40 ms single threshold) | 1.000 / 1.000 | **0.692 / 0.691** *(22.5 kt: 0.666 / 0.666)* | **0.679 / 0.679** | **0.865 / 0.862** *(med: 0.873 / 0.878)* |
| `E_IBD_200` (40 ms) | 0.875 / 0.906 | 0.807 / 0.761 | 0.796 / 0.745 | 0.868 / 0.859 |
| `E_IBD_400` (100 ms) | 0.859 / 0.812 | 0.831 / 0.784 | 0.830 / 0.779 | 0.845 / 0.811 |
| `E_IBD_all` (400 ms) | 0.844 / 0.875 | 0.827 / 0.842 | 0.827 / 0.838 | 0.838 / 0.859 |
| `N_IC_over_IBD` (350 ms, IC+IBD) | 0.891 / 0.891 | 0.858 / 0.794 | 0.847 / 0.778 | 0.899 / 0.881 |
| `(N_IC_over_IBD, w_burst_DUNE)` [noiseless / noise-aware] | 1.000 / 1.000 | 0.836 (0.870) / 0.727 (0.791) | 0.816 (0.854) / 0.714 (0.777) | 0.911 (0.955) / 0.835 (0.894) |
| `(N_IC_over_IBD, E_IBD_all)` [noiseless / noise-aware] | 0.984 / 0.984 | 0.740 (0.856) / 0.600 (0.849) | 0.719 (0.852) / 0.591 (0.845) | 0.904 (0.929) / 0.717 (0.868) |
| `(E_IBD_100, E_IBD_200)` [noiseless / noise-aware] | 0.984 / 1.000 | 0.631 (0.830) / 0.611 (0.792) | 0.615 (0.817) / 0.603 (0.780) | 0.775 (0.912) / 0.752 (0.901) |
| `(N_IBD_400, E_IBD_400)` [known $d$, Fig. 8] | 1.000 / 1.000 | 0.968 / 0.787 | 0.957 / 0.774 | 1.000 / 0.928 |
| **Full time–energy template matching** [free $d$, in-bank / LOPO-bank] | 1.000 / 1.000 | **0.994 (0.974) / 0.951 (0.938)** *(22.5 kt: 0.985 / 0.926)* | **0.990 (0.967) / 0.936 (0.926)** | **1.000 (0.993) / 1.000 (0.995)** |

- **Physical takeaway & distance scaling of counting noise:** On `E_IBD_100` (`[0.08, 0.12]` s, median $N=344$ in SK 32 kt, $277$ in JUNO, $2012$ in HK at 10 kpc in `NMO`), the median 10 kpc Poisson+resolution uncertainty across the 32 progenitors is $\sigma=0.664$ MeV (SK 32 kt; $0.798$ MeV at 22.5 kt), $0.718$ MeV (JUNO), and $0.276$ MeV (HK) vs the $0.680$ MeV observed shift (for `s20 LS220` alone: $0.621, 0.675, 0.257$ MeV). Consequently, a single threshold on `E_IBD_100` drops from 100% (noiseless) to **69.2% (SK 32 kt; 66.6% at 22.5 kt), 67.9% (JUNO), and 86.5% mean / 87.3% median (HK)** in `NMO` (and similarly in `IMO`); analytic Gaussian propagation across $d = 2, 5, 10, 20$ kpc (`e_ibd_100_distance_curve`, matching the 10 kpc MC within $0.01$–$0.27\%$) gives **96.9% / 82.7% / 69.3% / 60.1%** (SK 32 kt), **96.2% / 81.1% / 68.0% / 59.4%** (JUNO), and **99.8% / 96.6% / 86.6% / 72.6%** (HK) in `NMO`. Longer-window single features (`N_IC_over_IBD`, `E_IBD_all`, `E_IBD_400`) outperform `E_IBD_100` at 10 kpc in SK and JUNO, and full binned time–energy profile-likelihood template matching (which uses the entire 0.44 s evolution) achieves **99.4% / 99.0% / 100.0%** in-bank (**97.4% / 96.7% / 99.3%** LOPO-bank) in `NMO` (DUNE 40 kt: **94.3% / 92.8%** NMO, **95.9% / 94.5%** IMO; DUNE `w_burst_DUNE` alone: **66.1%** NMO, **69.3%** IMO). Marginalizing simultaneously over **unknown mass ordering** (`NMO` vs `IMO`, `followup_results.json` `unk_ord_template_mc`) incurs zero accuracy loss (`0.0000`) in SK, JUNO, and HK at both 10 kpc and 20 kpc (at 20 kpc with free $d$ and unknown ordering, HK retains **99.8% in-bank / 98.2% LOPO-bank** in `NMO` and **97.4% / 96.1%** in `IMO`, SK 32 kt retains **92.0% / 89.7%** in `NMO` and **82.4% / 81.5%** in `IMO`).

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
- **Finite-MC verification (`free d`, `{s12,s20,s30,s40}`):** HK `NMO` (240 draws): 10 kpc $P_{\rm corr}=1.000, P(\Delta C\ge9)=1.000$, MC med $366.9$ vs Asimov $376.9$; 20 kpc $0.988/0.921$, $88.4$ vs $94.2$; 30 kpc $0.958/0.808$, $39.8$ vs $41.9$; 50 kpc $0.921/0.621$, $13.8$ vs $15.1$. Network (`HK+JUNO+DUNE+IceCube`, exact per-distance deadtime & dark noise, `followup_results.json` `network_icecube_mc`): `NMO` 10 kpc $P_{\rm corr}=1.000, P(\ge3\sigma)=1.000$, MC $1138.3$ vs Asimov $1138.8$; 20 kpc $1.000/0.990$, $189.1$ vs $192.2$; 30 kpc $1.000/0.910$, $69.1$ vs $69.4$; 50 kpc $0.920/0.690$, $18.7$ vs $21.0$; `IMO` 10/20/30 kpc $P_{\rm corr}=1.000/0.990/0.960$, MC $309.3/58.7/23.0$ vs Asimov $318.4/57.3/22.1$ (IceCube alone `NMO` 10/20/30 kpc $P_{\rm corr}=1.000/0.958/0.842$).

### 4.3 Analysis C — Separated 2013-to-2015 Code-Update vs 2015-1D-to-3D Systematic Control
Same-progenitor (`s40WH07`), same-EOS (`LS220`) shifts on $[0.01,0.45]$ s (`fig3_systematic_floor.png`), explicitly **separating**:
- **2013-to-2015 GR1D microphysics update:** $|\Delta_{\rm GR1D\,13\to 15}| = |f(\mathrm{OC13\ s40\ LS220}) - f(\mathrm{OC15\ s40\ LS220})|$.
- **2015 1D GR1D vs 3D Prometheus-Vertex shift:** $|\Delta_{\rm 15v3D}| = \max_{i=1,2,3}|f(\mathrm{OC15\ s40\ LS220}) - f(\mathrm{Walk19\ s40\ dir}_i\ \mathrm{LS220})|$.

Both shifts are compared against the 32-progenitor median EOS shift $|\Delta_{\rm EOS,2013}|$ from the **2013 GR1D suite** (`LS220` vs `HShen`).

#### Summary counts ($\ge 2\times$ pass threshold against $|\Delta_{\rm EOS,2013}|$)

| Ordering | Pass $\ge 2\times$ vs **2015-1D vs 3D alone** | Pass $\ge 2\times$ vs **2013$\to$2015 GR1D alone** | Pass $\ge 2\times$ vs **both** | Features passing $\ge 2\times$ vs 2015-1D vs 3D alone (`SNR_15v3D` / `SNR_13v15`) |
|---|---:|---:|---:|---|
| `Unosc` | **6/21** | 4/21 | 1/21 (`dlnE_dlnR_IBD`, fails OOD) | `E_IBD_400` ($6.46\times / 0.51\times$), `E_DUNE_all` ($3.90\times / 0.43\times$), `dlnE_dlnR_IBD` ($3.45\times / 27.1\times$), `N_IC_over_IBD` ($3.45\times / 0.68\times$), `E_IBD_all` ($2.79\times / 0.49\times$), `R_eff_400` ($2.17\times / 0.34\times$) |
| `NMO` | **3/21** | 7/21 | **0/21** | **`N_IC_over_IBD` ($6.14\times / 0.50\times$), `E_IBD_400` ($4.63\times / 0.47\times$), `E_IBD_all` ($2.85\times / 0.38\times$)** |
| `IMO` | **3/21** | 0/21 | **0/21** | **`E_IBD_100` ($5.06\times / 0.11\times$), `E_IBD_200` ($3.53\times / 0.23\times$), `w_burst_DUNE` ($2.48\times / 1.96\times$)** |

#### Key feature values and separated shifts (`s40WH07`, `LS220`, `[0.01, 0.45]` s)

| Ordering & Feature | `OC13` (`LS220`) | `OC15` (`LS220`) | `Walk19 3D` (3 dirs) | $|\Delta_{\rm EOS,2013}|$ (med) | $|\Delta_{\rm 13\to 15}|$ (SNR) | $|\Delta_{\rm 15v3D}|$ (SNR) |
|---|---:|---:|---:|---:|---:|---:|
| **NMO `N_IC_over_IBD`** | 104.5 | 90.87 | 91.89–91.99 | 6.84 | 13.65 ($0.50\times$) | **1.11 ($6.14\times$)** |
| **NMO `E_IBD_400`** [MeV] | **36.35** | **30.04** | **29.39–29.54** | 2.97 | 6.31 ($0.47\times$) | **0.64 ($4.63\times$)** |
| **NMO `E_IBD_all`** [MeV] | 30.94 | 25.67 | 26.27–26.37 | 2.00 | 5.26 ($0.38\times$) | **0.70 ($2.85\times$)** |
| NMO `E_IBD_100` [MeV] | 22.77 | 18.59 | 21.00–21.00 | 0.68 | 4.18 ($0.16\times$) | 2.41 ($0.28\times$) |
| NMO `E_std_over_mean` | 0.4672 | 0.4668 | 0.4437–0.4445 | 0.00746 | 0.00036 ($20.6\times$) | 0.0231 ($0.32\times$) |
| **IMO `E_IBD_100`** [MeV] | 32.36 | 23.81 | 23.99–23.99 | 0.92 | 8.54 ($0.11\times$) | **0.18 ($5.06\times$)** |
| **IMO `E_IBD_200`** [MeV] | 36.49 | 27.83 | 28.20–28.38 | 1.95 | 8.66 ($0.23\times$) | **0.55 ($3.53\times$)** |
| **IMO `w_burst_DUNE`** | 0.0181 | 0.0248 | 0.0195–0.0197 | 0.0131 | 0.0067 ($1.96\times$) | **0.0053 ($2.48\times$)** |
| IMO `E_IBD_400` [MeV] | **44.45** | **37.29** | **33.29–33.43** | 2.64 | 7.16 ($0.37\times$) | 4.00 ($0.66\times$) |
| Unosc `E_IBD_400` [MeV] | **34.58** | **28.36** | **27.87–28.05** | 3.18 | 6.21 ($0.51\times$) | **0.49 ($6.46\times$)** |

**Interpretation and narrowing of the negative finding:**
- **Why the 2013-to-2015 update dominates `OC13`-trained classifiers:** Updating GR1D from 2013 to 2015 lowers `E_IBD_400` by $6.31$ MeV (`NMO`) / $7.16$ MeV (`IMO`), far exceeding the 2013 `LS220`–`HShen` shift ($2.97$ / $2.64$ MeV). As a result, classifiers trained on `OC13` (`NMO`) fail on the **4 failed-SN `LS220` OOD runs** (`OC15 s40` + `Walk19 s40` $\times 3$; exploding 1D reference `SK15 s27 LS220` reported separately):
  - **`(E_IBD_400, N_IBD_400)` (O'Connor & Ott 2013 Fig. 8):** **0/4 (0%) failed-SN `LS220` OOD accuracy** (`OC15`: score $-90.6$; `Walk19`: $-224.7$ to $-237.1$, all misclassified as `HShen`; exploding ref `SK15 s27 LS220`: $-145.5$).
  - **`(E_IBD_all, N_IC_over_IBD)`:** **0/4 (0%)**.
  - **`(E_IBD_all, dE_dt_IBD)`:** **2/4 (50%)**, splits `Walk19` across sightlines ($+4.91, -1.29, +4.13$).
  - **`(E_IBD_400, E_DUNE_over_IBD)`:** **4/4 false positive** — labels *every* modern run `LS220` (64/64 `W20 SFHo`, 13/13 `Zha21`, 2/2 `Fornax24`, `NK_Togashi`, AND stiff `NK_Shen` $+7.24$).
- **What changes once 2015 1D GR1D is compared directly to 3D `Walk_2019`:** In `NMO`, the 2015 1D and 3D `LS220` runs agree much more closely on late/integrated spectral hardness (`N_IC_over_IBD`: $90.87$ vs $91.89$–$91.99$; `E_IBD_400`: $30.04$ vs $29.39$–$29.54$ MeV; `E_IBD_all`: $25.67$ vs $26.27$–$26.37$ MeV), so those **3/21 features pass $\ge 2\times$** against $|\Delta_{\rm EOS,2013}|$ — **invariantly** across `min`-progenitor (3/21), `median`-progenitor (3/21), and `s40`-matched (3/21) definitions of $|\Delta_{\rm EOS,2013}|$, across `min` and `max` sightlines, at $t_{\rm end} = 0.50$ s (3/21; 2/21 at $0.40$ s), and across bounce-time alignment offsets $\Delta t_0 \in [-10, +10]$ ms (`followup_results.json` `cutoff_and_t0_robustness`). In `IMO`, the 3/21 median count (`E_IBD_100`, `E_IBD_200`, `w_burst_DUNE`) is invariant across sightlines and across $t_{\rm end} \in \{0.40, 0.45, 0.50\}$ s (`min`-progenitor: 2/21; `s40`-matched: 8/21 due to `s40`'s high compactness; under $\pm 5$–$10$ ms $\Delta t_0$ shifts, narrow-burst `w_burst_DUNE` drops below $2\times$, leaving 1–2/21), while late-time $\nu_x$-dominated `E_IBD_400` still differs by $4.00$ MeV. Projected onto 2D LDA axes (`analysis_c_summary["pair_2d_stability"]`), pairs built from these survivors — e.g., `(N_IC_over_IBD, E_IBD_all)` in `NMO` ($9.10\times$ vs 15–3D; $0.91\times$ vs 13–15) and `(E_IBD_100, E_IBD_200)` / `(E_IBD_100, w_burst_DUNE)` in `IMO` ($5.06\times$ / $6.34\times$ vs 15–3D; $0.08\times$ / $0.09\times$ vs 13–15) — preserve high 2015-vs-3D ratios. Thus the `0/21` count holds **only when the 2013-to-2015 microphysics update is included** alongside the 2015-vs-3D shift, depends on the 2013 baseline (which also supplies $|\Delta_{\rm EOS,2013}|$), and is **not shown to hold among modern codes**.
- **Flavor-level physical origin of the NMO vs IMO asymmetry (`followup_results.json` `flavor_diagnosis_s40`):** Updating GR1D from 2013 to 2015 cools both $\langle E_{\bar\nu_e}\rangle$ ($25.58 \to 20.63$ MeV on $[0.35,0.45]$ s; $14.63 \to 13.21$ MeV on $[0.08,0.12]$ s) and $\langle E_{\nu_x}\rangle$ ($28.89 \to 22.56$ MeV late; $21.18 \to 15.84$ MeV early). Between 2015 1D GR1D and 3D `Walk_2019` (`dir1`), late-time $\bar\nu_e$ spectra agree closely ($\langle E_{\bar\nu_e}\rangle = 20.63$ vs $20.05$ MeV, $\alpha_{\bar\nu_e} = 3.32$ vs $3.10$), yielding the small $0.64$ MeV NMO `E_IBD_400` shift, whereas late-time $\nu_x$ pinching differs sharply ($\alpha_{\nu_x} = 1.47$ in `OC15` vs $2.10$ in `Walk_2019`, with $\langle E_{\nu_x}\rangle = 22.56$ vs $21.84$ MeV), driving the $4.00$ MeV IMO `E_IBD_400` shift through the $\propto E^2$ IBD cross section. Conversely, at $[0.08,0.12]$ s, the small $0.18$ MeV IMO `E_IBD_100` shift reflects partial cancellation between higher `Walk_2019` $\langle E_{\nu_x}\rangle$ ($16.70$ vs $15.84$ MeV) and stronger pinching ($\alpha_{\nu_x} = 2.73$ vs $2.24$).
- **Full binned time–energy template-level systematic audit (10 kpc, free $d$, `analysis_c_summary["template_level_10kpc"]`):** Evaluating the Analysis B binned time–energy Poisson deviance directly on the `s40WH07`/`LS220` controls confirms the same hierarchy at the full template level:
  - In **HK `NMO`**, the 2013$\to$2015 deviance $C(\mathrm{OC15}\mid \mathrm{OC13\ s40\ LS220}) = \mathbf{5026.7}$ (SK $860.2$, JUNO $729.3$) exceeds even the matched-`s40` EOS deviance ($3956.8$; median marginalized $265.5$), causing the `OC13` template bank to score **0/4 (0%) OOD accuracy** on `OC15` + 3 `Walk_2019` sightlines in SK, JUNO, and HK. Meanwhile, the 2015-1D vs 3D deviance $C(\mathrm{Walk19}\mid \mathrm{OC15}) = \mathbf{1797.0\text{–}1885.9}$ (SK $307.5$–$322.7$, JUNO $262.0$–$273.9$) is $2.7\times$ smaller than the 2013$\to$2015 shift and $2.1\times$ smaller than the `s40` EOS deviance, though still $7.1\times$ larger than the median-progenitor marginalized EOS deviance ($265.5$).
  - In **HK `IMO`**, $C(\mathrm{OC15}\mid \mathrm{OC13\ s40\ LS220}) = \mathbf{4550.8}$ (vs `s40` EOS $3284.8$, median $83.4$; **0/4 OOD accuracy** in SK/JUNO/HK), whereas $C(\mathrm{Walk19}\mid \mathrm{OC15}) = \mathbf{1108.2\text{–}1134.7}$ ($4.0\times$ smaller than 2013$\to$2015 and $9.3\times$ smaller than the confounded $C(\mathrm{Walk19}\mid \mathrm{OC13}) = 10498$–$10571$).
- **`E_std_over_mean` (`NMO`, single-window `[0.10,0.45]` s pooled definition):** weak in-suite separability (**`D_M=0.643`, noiseless `LOPO acc=0.625`, `AUC=0.655`, `overlap=0.828`**) and fails the 2015-vs-3D comparison (`SNR_15v3D = 0.32×` true pooled; `0.35×` for the resolution-folded pooled HK histogram where `|dEOS_13|=0.00784`, `d_13v15=0.00207` [$3.80\times$], `d_15v3D=0.02211` [$0.35\times$]; MC `s20 LS220` `10 kpc` std $=0.00331$ [$2.37\sigma$], `5 kpc` std $=0.00156$ [$5.03\sigma$]).

### 4.4 Analysis D — Full-to-BH Multi-EOS, Hybrid Quark PT, and 3D Sightline Robustness
1. **`Nakazato` `s30` ($Z=0.004$, 3 EOSs, `NMO`, 10 kpc, $E_{\max}=200$ MeV; `fig4a`):**
   - `LS220` (2015): $t_{\rm BH}=0.342$ s, $E_{\rm tot}=150.6$ B, $N_{\rm SK}=4962$, $E_{\rm JU,end}=34.47$ MeV, $dE/dt=31.75$ MeV/s, `IC/SK=105.2`.
   - `Togashi` (2021): $t_{\rm BH}=0.533$ s, $E_{\rm tot}=233.9$ B, $N_{\rm SK}=10149$, $E_{\rm JU,end}=49.67$ MeV, **`dE/dt=66.07` MeV/s**, `IC/SK=120.3`.
   - `Shen` (2013): $t_{\rm BH}=0.842$ s, $E_{\rm tot}=333.2$ B, $N_{\rm SK}=15752$, $E_{\rm JU,end}=50.59$ MeV, **`dE/dt=28.96` MeV/s**, `IC/SK=126.4`.
   - `Togashi` and `Shen` end at nearly identical mean energy ($49.7$ vs $50.6$ MeV) yet differ **`2.28×`** in $dE/dt$ and $1.58\times$ in $t_{\rm BH}$.
   - **Direct `alpha_x` audit on `[0.01, 0.34]` s:** `NK_LS220` has median **`0.812`**, $L$-weighted mean **`0.843`** (`0.405` is only the single snapshot at $t=0.10$ s) — slightly *more* pinched than `NK_Shen` (`0.798 / 0.756`; `NK_Togashi`: `1.040 / 0.998`). Thus the `NK_LS220 - NK_Shen` sign reversals reflect differences in the underlying Boltzmann–leakage transport/evolution, not a globally unpinched `alpha_x = 0.41`.
2. **Same-code `GR1D M1` (`OC15 s40 LS220` vs `Zha_2021` `STOS_HybridQuark`):** `E_IBD_100` shifts only $0.23$–$0.30$ MeV (`18.59` vs `18.29–18.36`), while `E_IBD_400` (`30.04` vs `25.61–26.28`) and `IC/IBD` (`90.9` vs `80.9–82.8`) separate cleanly. **10/15 `Zha_2021` models show post-0.1 s quark-PT bursts** (`PT_ratio` $1.66$–$32.51$), verified physically in `s25` ($t_{\rm peak}=0.5823$ s, $L_{\bar\nu_e}$ $49.1\to 205.8$ B/s over $\sim 4$ ms with ringdown; `fig4a` inset).
3. **3D viewing-angle spread & SASI smoothing (`Walk_2019 s40.0c`, 3 sightlines, `NMO`; `fig4b`):** `tau=0` ms `ptp/|dEOS_13|`: `IC/IBD=0.01`, `E_DU/IBD=0.03`, `E_all=0.05`, `dE/dt=0.12`, `N_IBD=0.25`, `f_late=0.29`; at `tau=10` ms `E_all=0.02`, `dE/dt=0.05`.

---

## 5. Weakest Steps and Limitations
1. **Single matched progenitor/EOS and 2013-only EOS baseline:** The code-update and 1D-vs-3D controls rely on one matched progenitor/EOS (`s40WH07`, `LS220`: `OC13` vs `OC15` vs `Walk19`), and the `LS220`–`HShen` EOS shift $|\Delta_{\rm EOS,2013}|$ comes only from the 2013 GR1D suite (which lacked inelastic scattering, weak magnetism, and bremsstrahlung). Consequently, while 2013-trained classifiers fail OOD on modern runs, our test does **not** prove that single features fail among modern codes; in fact, 3/21 features in each ordering (`N_IC_over_IBD`, `E_IBD_400`, `E_IBD_all` in `NMO`; `E_IBD_100`, `E_IBD_200`, `w_burst_DUNE` in `IMO`) pass $\ge 2\times$ against the 2015-vs-3D shift alone (relative to $|\Delta_{\rm EOS,2013}|$). Testing whether these candidates hold with modern EOS shifts requires a uniform multi-EOS, multi-progenitor, full-to-BH 3D grid using common modern microphysics.
2. **Physics and detector approximations:** No collective/fast-flavor oscillations (only adiabatic MSW `NMO`/`IMO` and `Unosc`), no rotation (shifts $\langle E\rangle$ down 1–2+ MeV per `1207.1100` §V.3), no full-duration ($>0.45$ s) multi-EOS progenitor grid in `OConnor_2013`, `DUNE` uses incoming $E_\nu$ (with resolution smearing) and `xs_nue_Ar40` clamped flat above 100 MeV (`1.7%` of `OC13 s40 IMO` lies $>100$ MeV), and `IceCube` `free_scale` profiles linearly on `mu_ic(d)` evaluated with exact deadtime at `d_kpc`.
3. **Finite-statistics vs systematic trade-off:** At 10 kpc, single-window features like `E_IBD_100` suffer strong counting noise (~68–69% SK/JUNO, ~87% HK), whereas full binned time–energy template matching recovers 93–100% accuracy in-suite — but template matching remains tied to the microphysics calibration of the underlying template bank.

---

## 6. Files and Exact Reproduction Command

- Code: `loaders.py`, `detectors.py`, `validate_pipeline.py`, `analyze_degeneracy.py`, `followup_checks.py`, `make_figures.py`.
- Data/results: `validation_results.json`, `results.json`, `oc13_features.json`, `followup_results.json`, `fig1_degeneracy_planes.png` .. `fig5_noisy_lopo_10kpc.png`.
- External inputs (auto-discovered in `.tmp/` or via `PC015416_DATA_ROOT`): `SNEWS2/snewpy-models-ccsn` (with `OConnor_2013` timeseries tarballs extracted to `oconnor2013/`) and SNOwGLoBES `xs_ibd.dat`, `xs_nue_Ar40.dat`.
- Reproduce (~12.2 min on 2 CPU cores):
```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 validate_pipeline.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 analyze_degeneracy.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 followup_checks.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 make_figures.py
```

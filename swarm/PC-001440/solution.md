# PC-001440 — Quantum-Anchored MLIP Benchmarks for Hydrogen-Assisted Separation of General BCC Fe Grain Boundaries

**Verdict / scope:** **`partial`** — Spin-polarized plane-wave DFT benchmarks on thousand-atom general/asymmetric Fe grain boundaries (GBs) cannot be executed on the available CPU-only hardware (no VASP/QE/GPAW/CP2K DFT runs performed). Instead, this submission delivers a fully converged, DFT-anchored **4-potential atomistic benchmark** across **7 zero-lateral-mismatch BCC $\alpha$-Fe GBs** (symmetric tilt, coherent twin, pure twist, asymmetric tilt, and high-$\Sigma$ boundaries, scaled to **1,320–1,920 Fe atoms**) comparing two quantum-accurate ACE MLIPs (**`Fe-H_PACE`**, **`Fe-H_NQC-PACE`**) against two classical Finnis–Sinclair EAMs (**`Wen 2021`**, **`Kumar 2023`**), and quantitatively resolves two **unreported** questions left open across the published literature (`arXiv:2403.04741`, `arXiv:2512.22934`, `arXiv:2608.16652`):

1. **Free-surface nuclear quantum effect (NQE) trapping shift $\Delta E_Q^{\text{FS}}$** across 8 BCC Fe facets, revealing a clean crystallographic hierarchy ($\{100\} > \{111\},\{112\} > \{110\},\{hk0\}$), and an **exact algebraic decomposition** of $W_{\text{sep}}^{\text{NQC}} - W_{\text{sep}}^{\text{PACE}}$ across 27 $(\text{GB}, \Gamma_H)$ states (max residual $8.2 \times 10^{-5}\ \text{J/m}^2$).
2. **Hydrogen-enhanced decohesion (HEDE)** $W_{\text{sep}}(\Gamma_H)$ across twist, asymmetric tilt, and high-$\Sigma$ general-like GBs (plus fixed-$\Gamma_H$ vs fixed-$\mu_H$ NQE shifts), exposing severe baseline offsets, non-monotonic rebound artifacts, and near-complete decohesion failures in both classical EAMs — as well as **two undocumented short-range collapse holes in `Fe-H_PACE`**.

> **Note on unopened paywalled papers:** DOI `10.1016/j.commatsci.2025.114042` returned no verifiable page and `10.1038/s43246-025-01042-4` returned HTTP 503; neither was opened and no numbers from them are quoted.

---

## 1. Potentials, Licensing, and Reproducibility

No `.yace` or `.eam.fs` weight files are redistributed inside `submission/PC-001440/` (both GitHub ACE repositories list `license: None`). Run `python3 submission/PC-001440/download_potentials.py` to fetch all four potentials into `./.tmp/` and verify their SHA256 checksums:

| Key | Potential & Source | LAMMPS Style | Reference | SHA256 |
| --- | --- | --- | --- | --- |
| `pace` | `output_potential.yace` (`KazumaIto0810/Fe-H_PACE`, commit `d6efe913...`) | `pace` | Ito (2026), *IJHE* 242, 155600; [`arXiv:2512.22934`](https://arxiv.org/abs/2512.22934) | `7369cb30...7fc83d` (full hash in `download_potentials.py`) |
| `nqc` | `FeH_NQC_PACE.yace` (`KazumaIto0810/Fe-H_NQC-PACE`, commit `a0e58f9a...`) | `pace` | Ito (2026), [`arXiv:2608.16652`](https://arxiv.org/abs/2608.16652) | `22e89043...dfb00b1` |
| `wen` | `FeH_Wen.eam.fs` (NIST IPR `2021--Wen-M--Fe-H`) | `eam/fs` | Wen (2021), *CMS* 197, 110640 | `bafd5981...9d921379b1a3` |
| `kumar` | `Fe_H_Kumar2023.eam.fs` (NIST IPR `2023--Kumar-P-Ludhwani-M-M-Das-S-et-al--Fe-H`) | `eam/fs` | Kumar et al. (2023), *IJP* 165, 103613 | `2df107d5...cd8c038` |

Neither ACE repository ships a `.asi` active-set file, so `pair_style pace/extrapolation` cannot be evaluated; instead, strict interatomic distance diagnostics (`min_d_FeFe`, `min_d_FeH`, `min_d_HH`, and cleaved-slab `cleaved_min_d_HH`) are recorded across all 108 H-loaded states and all large cells.

**Execution environment:** Single CPU core (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`), LAMMPS `2025.07.22 nompi_0` with `ML-PACE`. Reproducible pipeline scripts in `submission/PC-001440/`:
- `download_potentials.py` — fetches & SHA256-verifies the 4 potentials into `./.tmp/`.
- `build_bicrystals.py` — pure-NumPy generator for the 7 zero-lateral-mismatch BCC Fe bicrystals (`structures/*.data`, `data/bicrystal_manifest.json`).
- `validate_stgb.py` — bulk, free-surface, and STGB DFT-validation helpers.
- `general_gb_study.py` — master checkpointed Stage 2 runner (bulk, 8 surfaces, 7 GBs small + large, site-resolved $\Delta E_Q^{\text{GB}}$, multi-H sweeps, timing).
- `refine_splits_and_large.py` — equilibrium balanced H-cleavage refinement and exact absolute-shift large-cell rerun for GBs 1–6 (fixes already backported into `general_gb_study.py`).
- `run_sigma29.py` — standalone clean run for the fixed `15 + 15 Å` `Sigma29_Asym_100_21_20_0` slab (`626 / 1,878 Fe`) and final CSV/JSON consolidation.
- `generate_figures.py` — reproduces all 4 figures in `figures/` from saved CSV/JSON outputs.

---

## 2. Bulk Properties & Free-Surface NQE Hierarchy (Unreported $\Delta E_Q^{\text{FS}}$)

### 2.1 Bulk BCC $\alpha$-Fe and H Interstitials

| Potential | $a_0$ (Å) | $E_{\text{coh}}$ (eV/Fe) | $E_{\text{H}_2}(0.75\ \text{Å})$ (eV) | $r_{\text{H}_2}$ (Å) | $E_{\text{ins}}^{\text{T}}$ (eV) | $E_{\text{ins}}^{\text{O}}$ (eV) | $\Delta E_{\text{O}-\text{T}}$ (eV) | $E_{\text{sol}}^{\text{T}}$ rel. $\frac{1}{2}\text{H}_2$ (eV) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `pace` | 2.8313 | −8.2429 | −4.5251 | 0.7498 | −2.0269 | −1.8945 | 0.1323 | +0.2357 |
| `nqc` | 2.8313 | −8.2429 | −4.3347 | 0.7382 | −1.9289 | −1.8344 | 0.0945 | +0.2392 |
| `wen` | 2.8549 | −4.0154 | −4.7380 | 0.7394 | −2.0406 | −1.9967 | 0.0438 | +0.3294 |
| `kumar` | 2.8150 | −4.1223 | −4.7382 | 0.7400 | −2.0502 | −2.0208 | 0.0295 | +0.3198 |

Key checks:
- `pace` and `nqc` share an **identical pure-Fe backbone** ($a_0 = 2.8313\ \text{Å}$ vs DFT `arXiv:2403.04741` $2.837\ \text{Å}$, $E_{\text{coh}} = -8.2429\ \text{eV}$), isolating pure H quantum effects cleanly.
- The bulk tetrahedral H NQE shift $E_{\text{ins}}^{\text{T}}(\text{NQC}) - E_{\text{ins}}^{\text{T}}(\text{PACE}) = \mathbf{+0.0980\ \text{eV}}$ matches the 300 K harmonic bulk TET quantum correction reported in `arXiv:2608.16652` ($0.097\ \text{eV}$) to **$0.001\ \text{eV}$**.
- Both EAMs severely underestimate $\Delta E_{\text{O}-\text{T}}$ (`0.0438`, `0.0295` vs `0.1323 eV` classical PACE) and overestimate $E_{\text{sol}}^{\text{T}}$ (`+0.329`, `+0.320` vs `+0.236 eV`). Note: for `kumar`, the exact high-symmetry T-site yields `-2.0502 eV`, whereas a small perturbation relaxes to a slightly off-center minimum at `-2.0601 eV` (`−9.8 meV`, shifting `kumar` $E_{\text{trap}}$ by ~10 meV with zero effect on $W_{\text{sep}}$; `pace`/`nqc`/`wen` are perturbation-stable).

### 2.2 Free-Surface Energies and Unreported $\Delta E_Q^{\text{FS}}$

After catching and fixing an IEEE-754 `np.mod(-1e-17, Lz) == Lz` split-plane wrap bug on `(112)` (which initially split the bottom 8-atom plane into `5 + 3`, inflating `pace` $\gamma_{(112)}$ from `2.5620` to `2.8093 J/m²` and depressing $\Delta E_Q^{\text{FS}}$ from `+53.35` to `+42.3 meV`), all 8 slabs pass strict uniform-layer integrity checks across all 3 lattice constants. Cross-checking `(110)` with the half-plane shift reproduced both $\gamma_{\text{FS}}$ and $E_{\text{trap}}^{\text{FS}}$ to 6 decimal places (`2.413099`, `0.869732`).

| Facet | $N_{\text{Fe}}$ | $\gamma_{\text{FS}}$ P/N (J/m²) | `wen` (J/m², % err) | `kumar` (J/m², % err) | $E_{\text{trap}}^{\text{FS}}$ P (eV) | N (eV) | W (eV) | K (eV) | $\Delta E_Q^{\text{FS}}$ (meV) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(100)` | 108 | 2.5198 | 1.7518 (−30.5%) | 1.6005 (−36.5%) | 0.6485 | 0.7139 | 0.7390 | 0.8070 | **+65.39** |
| `(111)` | 96 | 2.7138 | 1.9644 (−27.6%) | 1.8705 (−31.1%) | 0.7088 | 0.7626 | 0.7601 | 0.8336 | **+53.86** |
| `(112)` | 144 | 2.5620 | 1.8525 (−27.7%) | 1.6652 (−35.0%) | 0.7313 | 0.7847 | 0.8068 | 0.8859 | **+53.35** |
| `(210)` | 90 | 2.5782 | 1.7908 (−30.5%) | 1.5189 (−41.1%) | 0.8336 | 0.8776 | 0.8700 | 0.9545 | +44.05 |
| `(410)` | 204 | 2.5910 | 1.8164 (−29.9%) | 1.5723 (−39.3%) | 0.8376 | 0.8796 | 0.8676 | 0.9458 | +42.09 |
| `(310)` | 120 | 2.5820 | 1.8183 (−29.6%) | 1.5765 (−38.9%) | 0.8322 | 0.8741 | 0.8680 | 0.9472 | +41.91 |
| `(430)` | 150 | 2.5139 | 1.7128 (−31.9%) | 1.3740 (−45.3%) | 0.8685 | 0.9093 | 0.8244 | 0.9000 | +40.78 |
| `(110)` | 96 | 2.4131 | 1.6170 (−33.0%) | 1.2308 (−49.0%) | 0.8697 | 0.9104 | 0.8226 | 0.9010 | +40.71 |

* **Crystallographic ordering:** `pace`/`nqc` recovers textbook BCC Fe ordering $\gamma_{(110)} (2.413) < \gamma_{(100)} (2.520) < \gamma_{(112)} (2.562) < \gamma_{(111)} (2.714)\ \text{J/m}^2$ and implied DFT values from `arXiv:2403.04741` ($\gamma_{(310)} \approx 2.49$, $\gamma_{(112)} \approx 2.61\ \text{J/m}^2$). Both EAMs systematically underpredict $\gamma_{\text{FS}}$ by **27.6–49.0%**, directly depressing their clean $W_{\text{sep}}$ baseline across every GB.
* **Facet-dependent $\Delta E_Q^{\text{FS}}$ (Fig. 2a):** Open `(100)` exhibits the largest quantum stabilization of surface H adsorption (**+65.39 meV**), close-packed/stepped `(111)` and `(112)` cluster tightly at **+53.35–+53.86 meV**, and `(110)` plus all four `[001]`-tilt `(hk0)` facets cluster tightly at **+40.71–+44.05 meV** — inversely mirroring classical $E_{\text{trap}}^{\text{FS}}$ (`0.649 < 0.709–0.731 < 0.832–0.870 eV`).

---

## 3. Clean GB Validation & Thermodynamic Consistency (7 GBs, 4 Potentials)

| GB (`kind`, $\theta$) | Pot | $N_{\text{Fe}}$ | $A$ (Å²) | $\gamma_{\text{GB}}$ (J/m²) | $\Delta L_{\text{GB}}$ (Å) | $W_{\text{sep}}^{\text{rel}}$ (J/m²) | $W_{\text{sep}}^{\text{th}}$ (J/m²) | $W_{\text{sep}}^{\text{rig}}$ (J/m²) | $\sigma_{\text{coh}}^{\text{rel}}$ / $\sigma_{\text{coh}}^{\text{rig}}$ (GPa) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Sigma5_310_STGB` (`STGB`, 36.87°) | `pace`/`nqc` | 80 | 50.70 | 1.452 | +0.351 | 3.709 | 3.712 | 3.975 | 14.9 / 23.8 |
| | `wen` | 80 | 51.55 | 1.009 | +0.310 | 2.624 | 2.628 | 2.819 | 15.7 / 26.2 |
| | `kumar` | 80 | 50.12 | 0.914 | **−0.065** | 2.340 | 2.239 | 2.467 | 17.3 / 33.8 |
| `Sigma3_112_STGB` (`STGB`, 70.53°) | `pace`/`nqc` | 96 | 39.27 | 0.488 | +0.105 | **4.636** | **4.636** | 4.875 | 15.8 / 30.4 |
| | `wen` | 96 | 39.93 | 0.260 | +0.014 | 3.444 | 3.445 | 3.589 | 16.0 / 31.3 |
| | `kumar` | 96 | 38.82 | 0.330 | **−0.035** | 2.996 | 3.000 | 3.242 | 15.3 / 33.5 |
| `Sigma5_210_STGB` (`STGB`, 53.13°) | `pace`/`nqc` | 80 | 35.85 | 1.516 | +0.311 | 3.641 | 3.640 | 4.054 | 13.1 / 24.9 |
| | `wen` | 80 | 36.45 | 1.113 | +0.345 | 2.469 | 2.468 | 2.702 | 13.2 / 27.5 |
| | `kumar` | 80 | 35.44 | 0.976 | +0.259 | 2.068 | 2.062 | 2.603 | 13.9 / 34.4 |
| `Sigma5_001_Twist` (`Twist`, 36.87°) | `pace`/`nqc` | 100 | 40.08 | 2.065 | +0.359 | 2.974 | 2.974 | 3.466 | 10.4 / 20.1 |
| | `wen` | 100 | 40.75 | 1.583 | +0.412 | 1.921 | 1.921 | 2.245 | 9.8 / 21.0 |
| | `kumar` | 100 | 39.62 | 1.261 | +0.326 | 1.926 | 1.940 | 2.642 | 13.6 / 32.1 |
| `Sigma5_Asym_100_430` (`AsymTilt`, 36.87°) | `pace`/`nqc` | 200 | 80.16 | 1.699 | +0.321 | 3.333 | 3.335 | 3.683 | 11.9 / 23.0 |
| | `wen` | 200 | 81.50 | 1.243 | +0.339 | 2.216 | 2.221 | 2.606 | 11.6 / 24.9 |
| | `kumar` | 200 | 79.24 | 1.247 | +0.268 | 1.752 | 1.727 | 2.358 | 11.5 / 33.3 |
| `Sigma17_410_STGB` (`HighSigma`, 28.07°) | `pace`/`nqc` | 136 | 66.11 | 1.471 | +0.282 | 3.714 | 3.711 | 4.094 | 13.2 / 24.5 |
| | `wen` | 136 | 67.21 | 1.129 | +0.243 | 2.509 | 2.503 | 2.944 | 12.4 / 25.8 |
| | `kumar` | 136 | 65.34 | 1.143 | +0.190 | 2.011 | 2.001 | 2.493 | 10.5 / 29.8 |
| `Sigma29_Asym_100_21_20_0` (`HighSigma_ATGB`, 43.60°) | `pace`/`nqc` | 626 | 232.48 | 1.698* | — | 3.276 | 3.235* | 3.483 | — |
| | `wen` | 624 | 236.36 | 1.222* | — | 2.184 | 2.147* | 2.453 | — |
| | `kumar` | 628 | 229.80 | 1.261* | — | 1.622 | 1.570* | 2.151 | — |

*\*`Sigma29_Asym_100_21_20_0` uses two `15 Å` trimmed slabs (`p p f` boundary, exact Pythagorean match $21^2 + 20^2 = 29^2$); its `(21,20,0)` outer surface is proxied by `(110)` ($43.60^\circ$ vs $45.0^\circ$), accounting for the $0.04\ \text{J/m}^2$ offset between $W_{\text{sep}}^{\text{rel}}$ and $W_{\text{sep}}^{\text{th}}$. Across all 6 periodic GBs, `pace`/`nqc` and `wen` satisfy $W_{\text{sep}}^{\text{rel}} = \gamma_{\text{top}} + \gamma_{\text{bot}} - \gamma_{\text{GB}}$ to **$\le 0.006\ \text{J/m}^2$** (`Sigma3_112` `pace`: exact `4.636 = 4.636`).*

**STGB validation vs VASP-PBE DFT (`arXiv:2403.04741`, Fig. 1):**
- $\Sigma5(310)[001]$: DFT $\gamma_{\text{GB}} = 1.58\ \text{J/m}^2$, $\Delta L_{\text{GB}} = 0.31\ \text{\AA}$, $W_{\text{sep}}(0) = 3.4 \to 1.2\ \text{J/m}^2$ ($\Gamma_H = 0.31\ \text{at/\AA}^2$), $\sigma_{\text{coh}}^{\text{rel}} = 20.6 \to 8.2\ \text{GPa}$. `pace`/`nqc` gives $\gamma_{\text{GB}} = 1.452\ \text{J/m}^2$, $\Delta L_{\text{GB}} = 0.351\ \text{\AA}$, $W_{\text{sep}} = 3.709 \to 1.795\ (\text{PACE}) / 1.650\ (\text{NQC})\ \text{J/m}^2$ at $\Gamma_H = 0.296\ \text{at/\AA}^2$. Notice our UBER-fitted $\sigma_{\text{coh}}^{\text{rel}}$ (`14.9 GPa`) is softer than DFT (`20.6 GPa`) because our relaxed curve uses `11` points with `2.2 Å` grips (allowing elastic compliance in the half-slabs); our rigid peak (`23.8 GPa`) matches DFT rigid (`~23.5 GPa`, Fig. 5 of `arXiv:2403.04741`) tightly.
- $\Sigma3(112)[1\bar10]$: DFT $\gamma_{\text{GB}} = 0.43\ \text{J/m}^2$, $\Delta L_{\text{GB}} = 0.16\ \text{\AA}$, $W_{\text{sep}} \approx 4.8 \to 4.1\ (0.10) \to 3.5\ (0.15) \to 2.8\ (0.20\ \text{at/\AA}^2)$. `pace`/`nqc` gives $\gamma_{\text{GB}} = 0.488\ \text{J/m}^2$, $\Delta L_{\text{GB}} = 0.105\ \text{\AA}$, and $W_{\text{sep}} = 4.636 \to 4.110\ (0.076) \to 3.252\ (0.153) \to 2.294\ (0.229\ \text{at/\AA}^2)$ — closely tracking the DFT curve throughout (interpolated at $0.20\ \text{at/\AA}^2$: $\approx 2.66\ \text{J/m}^2$).
- **Solution energy vs DFT Fig. 6 (`arXiv:2403.04741`, Fig. 1d):** Referenced to $\frac{1}{2}\text{H}_2$, `NQC-PACE` tracks DFT **even more closely than classical `PACE`** on both $\Sigma5(310)$ (`-0.27 eV` at `0.08 /Å²`, matching DFT `-0.27 eV`, rising smoothly toward `0`) and $\Sigma3(112)$ (`-0.12 eV` vs DFT `-0.10 eV` at `0.08–0.10 /Å²`, crossing zero near `0.13–0.15 /Å²`).
- **General-GB anchor (`arXiv:2608.16652`):** Both asymmetric general-like GBs (`Sigma5_Asym_100_430` at $36.87^\circ$ and `Sigma29_Asym_100_21_20_0` at $43.60^\circ$) land directly inside `arXiv:2608.16652`'s general-GB energy window (`1.61–1.83 J/m²`, $25.4^\circ\text{--}47.9^\circ$) at **1.699** and **1.698 J/m²**, respectively, with `Sigma29_Asym` H trapping energies `0.401–0.492 eV` matching the TDS estimate (`~0.45 eV`).
- **EAM structural failures:** `kumar` predicts **negative excess volume** $\Delta L_{\text{GB}}$ on both $\Sigma5(310)$ (`−0.065 Å`) and $\Sigma3(112)$ (`−0.035 Å`) and violates thermodynamic consistency by `+0.101 J/m²` on the `1×2` `Sigma5(310)` cell (which subsequently drops by **`−0.574 J/m²`** when relaxed in the `3×8` cell).

![STGB Validation vs DFT](figures/fig1_stgb_dft_validation.png)

---

## 4. HEDE Across General GBs & Exact NQE Rice–Wang Decomposition

### 4.1 Site-Resolved $\Delta E_Q^{\text{GB}}$ vs Cleaved-Facet $\overline{\Delta E_Q^{\text{FS}}}$ (Fig. 2b–c)

| GB | Sites | $E_{\text{trap}}^{\text{PACE}}$ range (eV) | $\overline{\Delta E_Q^{\text{GB}}}$ [min, max] (meV) | $\overline{\Delta E_Q^{\text{FS}}}$ (meV) | Single-H RW slope $\overline{\Delta E_Q^{\text{GB}}} - \overline{\Delta E_Q^{\text{FS}}}$ (meV/H) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `Sigma5_310_STGB` | 12 | [0.182, 0.475] | +50.7 [+19.3, +74.3] | +41.9 | +8.8 |
| `Sigma3_112_STGB` | 12 | [0.094, 0.289] | +28.2 [+8.6, +38.0] | +53.3 | −25.1 |
| `Sigma5_210_STGB` | 12 | [0.314, 0.446] | +54.2 [+27.7, +76.8] | +44.1 | +10.1 |
| `Sigma5_001_Twist` | 12 | [0.383, 0.614] | +58.5 [+48.6, +74.1] | +65.4 | −6.9 |
| `Sigma5_Asym_100_430` | 12 | [0.289, 0.564] | +73.9 [+45.6, +114.5] | +53.1 | +20.8 |
| `Sigma17_410_STGB` | 12 | [0.317, 0.436] | +59.6 [+48.5, +67.7] | +42.1 | +17.5 |
| `Sigma29_Asym_100_21_20_0` | 8 | [0.401, 0.492] | +65.5 [+54.2, +92.0] | +53.1* | +12.5 |

Across open tilt/asymmetric/twist GBs, the largest open GB voids reach $\Delta E_Q^{\text{GB}} = +67\text{--}+115\ \text{meV/H}$ (consistent with `arXiv:2608.16652`'s `+71 meV/H` harmonic large-void estimate), while the tighter `Sigma3(112)` twin averages only `+28.2 meV/H`.

### 4.2 Equilibrium Balanced H Cleavage & Exact Decomposition

Initial kinematic cleavage along $z = z_c$ dumped unequal H counts (e.g., `(6,0)`, `(8,0)`, `(10,5)`) onto one newly created surface, inflating $W_{\text{sep}}$ by up to `+1.63 J/m²` (`Sigma5_210` `nH=11` `nqc`: `3.107 → 1.479 J/m²`). Replacing it with **balanced equilibrium cleavage** ($\lfloor n_H/2 \rfloor, \lceil n_H/2 \rceil$, selecting the lower of balanced and kinematic $E_{\text{lo}} + E_{\text{up}}$, faithful to Van der Ven–Ceder Eq. 2) produced smooth HEDE curves with **zero close contacts or spurious $\text{H}_2$ dimers** across all 108 H-loaded states (`min d_FeFe = 2.250 Å`, `min d_FeH = 1.623 Å`, `min d_HH = 1.517 Å`, `min cleaved d_HH = 1.646 Å`).

By bulk-referencing every state (with $\Delta E_Q \equiv E_{\text{trap}}^{\text{NQC}} - E_{\text{trap}}^{\text{PACE}} > 0$), the NQE shift obeys the **exact identity**
$$W_{\text{sep}}^{\text{NQC}} - W_{\text{sep}}^{\text{PACE}} = +\Gamma_H \left(\Delta E_Q^{\text{GB}}(\Gamma_H) - \Delta E_Q^{\text{FS,cl}}(\Gamma_H)\right),$$
verified to **max residual $8.2 \times 10^{-5}\ \text{J/m}^2$** across all 27 $(\text{GB}, \Gamma_H)$ pairs. Two sharp physical findings emerge:

1. **Coverage decay of $\Delta E_Q^{\text{GB}}(\Gamma_H)$:** As secondary smaller voids fill with increasing $\Gamma_H$ (`0.05–0.08 → 0.24–0.30 at/Å²`), $\Delta E_Q^{\text{GB}}$ drops markedly on every open GB (6/7) — e.g., `Sigma5(310)`: `+72.2 → +39.1 → +31.5 → +35.9 meV/H`; `Sigma5_Asym`: `+70.9 → +49.0 → +40.7 → +40.0 meV/H`; `Sigma17(410)`: `+62.8 → +39.7 → +38.8 → +33.1 meV/H`; `Sigma5 Twist`: `+54.2 → +43.7 → +36.5 → +31.8 meV/H`; `Sigma29_Asym`: `+62.2 → +61.5 → +52.9 meV/H` — whereas the tighter `Sigma3(112)` twin is non-monotonic (`+41.0 → +17.7 → +30.9 → +31.8 meV/H`).
2. **Why single-H Rice–Wang fails at high coverage (Fig. 2c):** At dilute coverage ($\Gamma_H \le 0.084\ \text{at/\AA}^2$), observed $W_{\text{sep}}^{\text{NQC}} - W_{\text{sep}}^{\text{PACE}}$ lies within `0.0765 J/m²` of the single-H prediction (tracking the $+1{:}1$ line in Q1/Q3), but diverges at high coverage (`0.16–0.31 at/Å²`: e.g., `Sigma5_210` `nH=6`, `0.167 at/Å²`: `−0.314` vs `+0.027 J/m²`; `Sigma5_Asym` `nH=24`: `−0.022` vs `+0.100 J/m²`; `Sigma3_112` `nH=12`: `+0.039` vs `−0.123 J/m²`) because $\Delta E_Q^{\text{GB}}$ decays with coverage while cleaved-surface H–H/site-selection relaxation shifts $\Delta E_Q^{\text{FS,cl}}$ by `±0.03–0.12 eV/H`. Note local-minimum sampling scatter in cleaved-surface relaxation produces occasional single-point jumps at high $\Gamma_H$ (notably `Sigma5_001_Twist` `nH=12` `nqc`: `2.087` vs `nH=10` `1.825 J/m²`, `dE_fs_cl = -16 meV/H`, and `Sigma5_310` `nH=12` `nqc`: `+0.147 J/m²`).

![Free-Surface and Site-Resolved NQE Shifts and Rice-Wang Identity](figures/fig2_nqe_rice_wang.png)

### 4.3 Multi-Potential HEDE Comparison & Fixed-$\mu_H$ Slow-Fracture Amplification (Fig. 3)

Selected high-coverage endpoint results (balanced equilibrium $W_{\text{sep}}^{\text{rel}}$ in J/m²; full 108-row dataset in `data/gb_h_decohesion.csv`):

| GB ($\Gamma_H^{\max}$, at/Å²) | `pace` $0 \to \Gamma_{\max}$ | `nqc` $0 \to \Gamma_{\max}$ | `wen` $0 \to \Gamma_{\max}$ | `kumar` $0 \to \Gamma_{\max}$ | Notable Failure / Behavior |
| --- | ---: | ---: | ---: | ---: | --- |
| `Sigma5_310_STGB` (0.296) | 3.709 → 1.795 | 3.709 → 1.650 | 2.624 → 1.008 | 2.340 → 1.267 | `kumar` rebounds `1.150 (nH=8) → 1.268 (nH=12)` |
| `Sigma3_112_STGB` (0.306) | 4.636 → 1.587 | 4.636 → 1.626 | 3.444 → 0.660 | 2.996 → 0.828 | `kumar` rebounds `0.603 (nH=9) → 0.828 (nH=12)` |
| `Sigma5_210_STGB` (0.307) | 3.641 → 1.742 | 3.641 → 1.479 | 2.469 → 0.843 | 2.068 → **0.011** | `kumar` predicts **99.5% decohesion** |
| `Sigma5_001_Twist` (0.299) | 2.974 → 1.857 | 2.974 → 2.087 | 1.921 → 0.421 | 1.926 → 0.291 | Both EAMs lose `78–85%` vs `38%` (`pace`) |
| `Sigma5_Asym_100_430` (0.299) | 3.333 → 1.679 | 3.333 → 1.656 | 2.216 → 0.989 | 1.752 → 0.250 | `kumar` loses `86%` vs `50%` (`pace`/`nqc`) |
| `Sigma17_410_STGB` (0.302) | 3.714 → 2.440 | 3.714 → 2.242 | 2.509 → 1.442 | 2.011 → 0.928 | `kumar` rebounds `0.909 (nH=11) → 1.025 (nH=16)` |
| `Sigma29_Asym_100_21_20_0` (0.151) | 3.276 → 2.382 | 3.276 → 2.412 | 2.184 → 1.540 | 1.622 → 0.953 | `kumar` rebounds `0.940 (nH=23) → 0.953 (nH=35)` |

**Constant-$\mu_H$ (slow-fracture) NQE scenario benchmark (Fig. 3f):** `arXiv:2608.16652` reports a `~2.5×` equilibrium H-segregation enhancement at 300 K across 6 general GBs: **`0.96 → 2.40 atom nm⁻²`**, which converts (using $1\ \text{nm}^2 = 100\ \text{\AA}^2$) to **`0.0096 → 0.0240 atom Å⁻²`**. Using this as a **scenario sensitivity** (not a site-specific GCMC simulation), dilute linear interpolation of our `pace` and `nqc` $W_{\text{sep}}(\Gamma_H)$ curves confirms that the **segregation boost dominates the fixed-$\Gamma_H$ shift** (`2.32×–2.92×` larger $\Delta W_{\text{sep}}$):

| GB | $\Delta W_{\text{PACE}}$ at $0.96\ \text{nm}^{-2}$ ($0.0096\ \text{\AA}^{-2}$) | $\Delta W_{\text{NQC}}$ at $2.40\ \text{nm}^{-2}$ ($0.0240\ \text{\AA}^{-2}$) | Ratio | Hypothetical 10× high-charging ($9.6 \to 24.0\ \text{nm}^{-2}$): $\Delta W_P \to \Delta W_N$ (Ratio) |
| --- | ---: | ---: | ---: | ---: |
| `Sigma5_310_STGB` | −0.0457 J/m² | −0.1063 J/m² | **2.32×** | −0.511 → −1.556 J/m² (3.05×) |
| `Sigma3_112_STGB` | −0.0661 J/m² | −0.1677 J/m² | **2.54×** | −0.746 → −2.462 J/m² (3.30×) |
| `Sigma5_210_STGB` | −0.0597 J/m² | −0.1513 J/m² | **2.54×** | −0.522 → −1.403 J/m² (2.69×) |
| `Sigma5_001_Twist` | −0.0333 J/m² | −0.0858 J/m² | **2.58×** | −0.399 → −1.114 J/m² (2.79×) |
| `Sigma5_Asym_100_430` | −0.0543 J/m² | −0.1275 J/m² | **2.35×** | −0.544 → −1.398 J/m² (2.57×) |
| `Sigma17_410_STGB` | −0.0417 J/m² | −0.1217 J/m² | **2.92×** | −0.383 → −1.045 J/m² (2.73×) |
| `Sigma29_Asym_100_21_20_0` | −0.0539 J/m² | −0.1288 J/m² | **2.39×** | — (max $\Gamma_H = 0.151\ \text{\AA}^{-2}$) |

*(The rightmost column explicitly represents a hypothetical `10×` higher H-charging regime, $0.096 \to 0.240\ \text{at/\AA}^2 = 9.6 \to 24.0\ \text{at/nm}^2$, applying the same `2.5×` multiplier — not `arXiv:2608.16652`'s equilibrium density.)*

![General GB HEDE and Fixed-mu_H Amplification](figures/fig3_general_gb_hede.png)

---

## 5. Large-Cell Convergence (1,320–1,920 Fe Atoms), Scaling, and MLIP Failure Modes

### 5.1 Finite-Size Convergence (Small → Large, Exact Absolute Rigid Shifts)

| GB ($N_{\text{Fe}}^{\text{large}}$) | `pace`/`nqc` $\Delta W_0$ (J/m²) | `wen` $\Delta W_0$ (J/m²) | `kumar` $\Delta W_0$ (J/m²) | Large-Cell HEDE ($\Gamma_H \approx 0.15\ \text{at/\AA}^2$, `pace`/`nqc`) |
| --- | ---: | ---: | ---: | --- |
| `Sigma5_310_STGB` (1,920) | +0.003 | +0.005 | **−0.574** | — |
| `Sigma3_112_STGB` (1,728) | +0.000 | +0.001 | +0.004 | — |
| `Sigma5_210_STGB` (1,440) | −0.000 | +0.000 | −0.002 | — |
| `Sigma5_001_Twist` (1,920) | −0.000 | +0.000 | +0.005 | — |
| `Sigma5_Asym_100_430` (1,320) | +0.000 | −0.006 | +0.002 | `nH=72`: `2.467 / 2.441` (vs small `nH=13`: `2.409 / 2.408`) |
| `Sigma17_410_STGB` (1,632) | −0.003 | −0.003 | −0.006 | `nH=59`: `2.986 / 2.955` (vs small `nH=11`: `3.142 / 3.135`) |
| `Sigma29_Asym_100_21_20_0` (1,878*) | −0.009 | +0.000 | −0.010 | — |

*\*`wen` 1,872, `kumar` 1,884 Fe.* `pace`/`nqc` and `wen` converge to **$\le 0.009\ \text{J/m}^2$** across all 7 GBs (6/7 for `kumar`). Note an intermediate fractional-shift scaling bug (multiplying unit-cell `(dx, dy)` by `nx_large/nx_small`) was caught on `Sigma17`/`Sigma5_210` and corrected to exact absolute Å shifts before generating these final results.

### 5.2 Steady-State Single-Core Cost Scaling (Fig. 4b)

Measured with `run 0 post no` inside an initialized LAMMPS instance across the 7 large cells (`1,320–1,920 Fe`, excluding ~250 ms YAML parsing overhead):
- `pace`: median **0.0587** [0.0553, 0.1016] ms/atom/eval
- `nqc`: median **0.0583** [0.0565, 0.0986] ms/atom/eval (**identical cost** to classical `pace`)
- `wen`: median **0.0045** [0.0038, 0.0065] ms/atom/eval (**13× faster** than ML-PACE)
- `kumar`: median **0.0120** [0.0081, 0.0201] ms/atom/eval (**4.9× faster** than ML-PACE)

### 5.3 Undocumented `Fe-H_PACE` Short-Range Collapse Defects Found

Without `.asi` active-set files or strict `d_init`/`d_fin` guards, two unphysical short-range holes in `Fe-H_PACE` (also affecting `nqc` on Fe–Fe) triggered catastrophic failures during early runs:
1. **Fe–Fe collapse:** Initializing unshifted `Sigma3(112)` with `d_FeFe = 1.16 Å` collapsed to $\gamma_{\text{GB}} = -3.830\ \text{J/m}^2$, $\Delta L_{\text{GB}} = -0.883\ \text{\AA}$. Requiring `d_init >= 1.60 Å`, `d_fin >= 1.95 Å`, and $\gamma_{\text{GB}} \ge -0.02\ \text{J/m}^2$ recovers the physical twin (`+0.488 J/m²`, `+0.105 Å`).
2. **H–H collapse:** An under-thick `2`-layer `(100)` slab test for `Sigma29_Asym` allowed two H atoms to collapse to `d_HH = 0.315 Å` with spurious $E_{\text{trap}} = +93.26\ \text{eV/H}$, followed by `ERROR: Encountered very small distance. Stopping. (src/ML-PACE/pair_pace.cpp:197)`. Fixing `(100)` thickness to `15 Å` and enforcing `merge_d >= 1.40 Å` eliminated all close contacts (`min d_HH >= 1.782 Å` on `Sigma29_Asym`).

![Large-Cell Convergence and Single-Core Scaling](figures/fig4_large_cell_and_scaling.png)

---

## 6. Key Data Files & Honest Limitations

Saved in `submission/PC-001440/data/`:
- `bulk_cache.json`, `surfaces_cache.json` — full-precision bulk and 8-facet surface tables across 4 potentials.
- `bicrystal_manifest.json` — metadata for all 14 periodic `.data` structures in `structures/`.
- `gb_clean_summary.csv`, `gb_site_dEQ.csv` (80 single-H GB sites), `gb_h_decohesion.csv` (108 H-loaded states incl. kinematic & balanced $W_{\text{sep}}$ + exact decomposition energies + distance diagnostics), `gb_large_cells.csv` (28 large-cell entries), `timing_scaling.csv`, `general_gb_results.json`.

**Limitations:**
1. **No new DFT** (hence `partial` verdict): all quantum accuracy derives from `arXiv:2403.04741` (validation anchors), `arXiv:2512.22934` (`Fe-H_PACE`), and `arXiv:2608.16652` (`Fe-H_NQC-PACE`).
2. **Zero-Kelvin static minimizations** (plus `300 K` PIMD-trained mean-force surface in `nqc`); no finite-$T$ GCMC was run here, so the fixed-$\mu_H$ `2.5×` factor is borrowed from `arXiv:2608.16652`'s 6-GB average as a scenario benchmark.
3. **No `.asi` extrapolation flags** available from upstream repositories; mitigated via `min_d_FeFe`/`min_d_FeH`/`min_d_HH` diagnostics.
4. **High-coverage local-minimum sensitivity** on cleaved H-covered surfaces (`±0.05–0.15 J/m²` scatter at $\Gamma_H \approx 0.30\ \text{at/\AA}^2$) and `(110)` surface proxy for `(21,20,0)` on `Sigma29_Asym`.
5. **Cohesive-stress grip compliance:** `sigma_coh_relax` uses `2.2 Å` fixed grips on finite half-slabs, giving softer relaxed peaks than `arXiv:2403.04741` (e.g., `14.9` vs `20.6 GPa` on `Sigma5(310)`), while rigid peaks (`23.8` vs `~23.5 GPa`) match closely.

## 7. References (All Opened & Directly Verified)
1. A. Azócar Guzmán & R. Janisch, *Phys. Rev. Materials* **8**, 073601 (2024), [`arXiv:2403.04741`](https://arxiv.org/abs/2403.04741).
2. K. Ito, *Int. J. Hydrogen Energy* **242**, 155600 (2026), [`arXiv:2512.22934`](https://arxiv.org/abs/2512.22934); NIST IPR `2026--Ito-K--Fe-H`.
3. K. Ito, [`arXiv:2608.16652`](https://arxiv.org/abs/2608.16652) (2026), `Fe-H_NQC-PACE`.
4. M. Wen, *Comput. Mater. Sci.* **197**, 110640 (2021); NIST IPR `2021--Wen-M--Fe-H`.
5. P. Kumar, M. M. Ludhwani, S. Das et al., *Int. J. Plasticity* **165**, 103613 (2023); NIST IPR `2023--Kumar-P-Ludhwani-M-M-Das-S-et-al--Fe-H`.

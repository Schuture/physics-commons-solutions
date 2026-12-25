# PC-010855: Physics-Based Decision Rule for Crystal-Form Equivalence

**Verdict:** `partial` (validated relaxation + geometry + lattice-energy decision rule with explicit false-merge and false-split rates on 869 real organic molecular crystal pairs across 61 compound groups; systematic disorder-averaging, finite-temperature vibrational free energies, and full `float64` re-relaxation/NEB barriers on all 869 pairs remain open).

## 1. Problem & Novelty Context

Given two periodic molecular crystal structures $(A, B)$ of identical composition (e.g., a CSP-generated packing and a diffraction refinement at another temperature), standard geometric comparators—molecular cluster overlay (`COMPACK`-style) and powder X-ray pattern similarity (`PXS`, `VC-PWDF`)—can disagree and do not test whether both structures occupy the same potential-energy basin.

**Opened prior literature through Dec 2026:**
- **Sacchi, Lusi, Cruz-Cabeza, Nauha & Bernstein (2020)**, *CrystEngComm* 22, 7170–7185 (DOI: `10.1039/D0CE00724B`, accepted manuscript opened): across 47,422 CSD pairwise comparisons, `CSS` (`COMPACK`) and `PXS` disagree on ~16%, and borderline cases still require expert practitioners combining multiple techniques.
- **Mayo, Otero-de-la-Roza & Johnson (2024)**, *Acta Cryst. B* (`PMC11789164`, opened): `VC-PWDF` agrees with `COMPACK` on >97% of ~45,000 CSD comparisons but remains purely geometric and can misclassify polytypes and conformational phases.
- **CSP Blind Test 7 Stage 1 (2024)**, *Acta Cryst. B* (`PMC11789161`, opened): highlights unanticipated failures of `COMPACK` and PXRD matching.
- **van de Streek & Neumann (2026)**, *Acta Cryst. C* (`PMC13439669`, opened): recommends 0 K DFT minimization + Neumann–Perrin `RMSCD` (<0.25 Å single-crystal, <0.35 Å powder) and mentions a shared averaged cell for difficult pairs, citing Sacchi (2020), without providing a calibrated geometry+energetics decision rule with measured false-merge and false-split rates on disagreeing and near-identical polymorph pairs.
- **Widdowson & Kurlin (2026)** (`10.1007/s40314-026-03905-z`) and **Galanakis, Hughes & Tuckerman (2026)** (`10.21203/rs.3.rs-10148467/v1`): geometric/topological invariants for ideal structures without relaxation/energetics.

## 2. Decision Rule

Given input structures $(A, B)$ of verified identical per-atom stoichiometry:

1. **Unconstrained $P1$ variable-cell relaxation under a common independent potential:** Minimize both $A \to A^*$ and $B \to B^*$ using `MACE-OFF23(small)` (trained on $\omega$B97M-D3(BJ)/def2-TZVPPD SPICE data—independent of both the experimental diffraction datasets and the QE `B86bPBE-XDM` reference labels) via `ASE` `FrechetCellFilter` + `LBFGS` (`float32`, $f_{\max}=0.05\text{ eV/\AA}$, cap 60 steps; verified against `float64`, $f_{\max}=0.01\text{ eV/\AA}$, 200 steps on 12 stratified pairs in Sec. 5).
2. **Post-minimization basin-collapse descriptors:**
   - `COMPACK`-style 20-molecule heavy-atom cluster overlay (`n_match` out of 20, `rmsd_20` in Å), allowing reflections (enantiomorph invariance) and using the heaviest molecular species as the central reference for multi-component crystals (hydrates, cocrystals, salts).
   - Variable-cell powder difference with optional $2\times$ supercell matching (`VC-PWDF-super`, de Gelder 2001 triangle-weighted CCF, Cu $K\alpha$ $\lambda = 1.54056\text{ \AA}$, $2\theta \in [5^\circ, 45^\circ]$, $\sigma = 0.08^\circ$, triangle half-width $l = 1.0^\circ$, ADP-free, H omitted).
   - Relaxed lattice-energy gap $|\Delta E_{\text{lat}}| = |E(A^*)/N_A - E(B^*)/N_B| \cdot \bar{n}_{\text{mol}}$ (kJ/mol per molecule).
3. **Classification rule (`same` vs `distinct polymorph`):**
   - **Basin-collapse rule (R1):** Classify as `same` iff $N_{\text{match}}(A^*, B^*) = 20 \;\land\; \text{RMSD}_{20}(A^*, B^*) < 0.50\text{ \AA} \;\land\; \text{VC-PWDF-super}(A^*, B^*) < 0.05$. (Tighter variant R1t: $<0.40\text{ \AA}$ and $<0.04$.)
   - **Energy-gated basin-collapse rule (R2, zero-FMR operating point):** Classify as `same` iff R1 holds **and** $|\Delta E_{\text{lat}}| \le E_{\text{tol}}$, where $E_{\text{tol}} = 3.5\text{ kJ/mol}$ (or $2.5\text{ kJ/mol}$) accounts for `float32` energy quantization and $f_{\max}=0.05$ stopping residuals (Sec. 5); when tightly polished in `float64` ($f_{\max} \le 0.01\text{ eV/\AA}$), same-basin residuals drop to $0.001\text{–}0.203\text{ kJ/mol}$ (except `BT_xii_neumann1`, $1.629\text{ kJ/mol}$).

## 3. Multi-Source Benchmark (n = 869 real pairs, 61 compound groups)

All files are open-access (COD HTTP CIFs and `aoterodelaroza/refdata` GitHub repo):

| Tier | Description | Label | n | Label Provenance |
|---|---|---:|---:|---|
| `cod_vt_same` | COD variable-T & redetermination series: aspirin I (20–300 K, 7 structs), aspirin II (120–123 K), urea (60–293 K, 4 structs incl. HAR), $\alpha$-glycine (288–323 K, 6 structs), paracetamol I (150–298 K incl. PXRD), $\delta$-PABA (100–296 K, 5 structs), $\beta$-DL-methionine, benzene I | 1 | 58 | Independent diffraction metadata |
| `cod_poly_diff` | COD named polymorphs: aspirin I vs II (14 pairs, near-identical layer polytype), glycine $\alpha/\beta/\gamma$ (13), paracetamol I/II/III-m (7), PABA $\delta/\beta$ (5), benzene I/II (2) | 0 | 41 | Independent literature polymorphs |
| `pv18_poly_diff` | `refdata/25_pv18` distinct polymorph pairs | 0 | 17 | Weatherby et al. JCP 2022 / `refdata` |
| `pv18_dupe_audit` | `PYRAZI/PYRAZI01` & `BNZQUI/BNZQUI03` (swapped axes, $\Delta E_{\text{DFT}} < 0.002\text{ kJ/mol}$, `rmsd` $\le 0.023\text{ \AA}$, `VC` $= 0.000$) | 1 | 2 | Crystallographic audit (metrics also reported excluding these 2) |
| `x23_expt_vs_dft` | `refdata/25_x23` expt vs 0 K `B86bPBE-XDM` DFT (`hexamine` excl.: missing H) | 1 | 22 | `refdata/25_x23` |
| `csp_vs_expt` | CCDC Blind Test 1–5 (`refdata/25_polymorph`, 13 non-B molecules): initial submitted packing vs `expt` | 1 / 0 | 24 / 323 | Independent QE `B86bPBE-XDM` relaxed identity |
| `csp_cand_close` | Blind Test 1–5 candidate pairs with $|\Delta E_{\text{DFT}}| \le 0.20\text{ kJ/mol}$ | 1 / 0 | 121 / 212 | Independent QE `B86bPBE-XDM` relaxed identity |
| `csp_init_vs_dft` | Blind Test 1–5 initial submitted vs own `B86bPBE-XDM` relaxation | 1 | 49 | Same submission relaxed |

**Transparent exclusions (logged, never silently dropped):** 49 stoichiometry mismatches (`D_x23_hexamine` missing H; 5 corrupted `ix-liang-*` CIFs missing O/I; 43 `xv-expt.cif` pairs with 12 extra disordered methyl H atoms), 24 `25_polymorph` gray-zone DFT-label pairs, and 2 exploded raw submissions (`fmax > 10^4 eV/Å`: `vii-verwer-3.cif`, plus `xv-expt.cif`). During auditing, 5 multi-component (`xv`, `xix`) pairs initially labeled `0` due to matching the smaller fragment were corrected to `1` after fixing `compack_overlay` to center on the heaviest molecule and verifying against `B86bPBE-XDM` relaxed structures (`nm=20, rmsd=0.019–0.078 Å, vc=0.0001–0.0010, dE_DFT=0.011–0.099 kJ/mol`).

## 4. Main Results (False-Merge & False-Split Rates)

Definitions: **FSR** $= \text{FN}/N_{\text{same}}$ (same form wrongly split), **FMR** $= \text{FP}/N_{\text{diff}}$ (distinct polymorphs wrongly merged). 95% CIs are 2,000-resample **compound-cluster bootstrap** intervals over the 61 compound groups.

### 4.1 All 869 pairs (276 same, 593 distinct)

| Method | FSR [95% CI] | FMR [95% CI] | BAcc | MCC | AUC |
|---|---:|---:|---:|---:|---:|
| `PXS >= 0.965` (Mercury default) | 81.88% [71.3–90.0] (226/276) | 0.00% [0.0–0.0] (0/593) | 59.06% | +0.362 | 0.8318 |
| `COMPACK-20 < 0.30 Å` | 25.72% [13.9–36.8] (71/276) | 0.17% [0.0–0.6] (1/593) | 87.05% | +0.811 | 0.9820 |
| `COMPACK-20 < 0.50 Å` | 10.14% [4.7–16.2] (28/276) | 0.17% [0.0–0.6] (1/593) | 94.84% | +0.923 | 0.9820 |
| `VC-PWDF < 0.03` | 20.29% [12.5–27.7] (56/276) | 1.18% [0.2–2.5] (7/593) | 89.26% | +0.832 | 0.9574 |
| `VC-PWDF-super < 0.03` | 10.14% [4.5–16.6] (28/276) | 3.54% [1.0–6.2] (21/593) | 93.16% | +0.869 | 0.9819 |
| `COMPACK(0.50) AND VC-PWDF(<0.03)` | 24.28% [14.9–32.5] (67/276) | 0.00% [0.0–0.0] (0/593) | 87.86% | +0.825 | — |
| `COMPACK(0.50) OR VC-PWDF(<0.03)` | 6.16% [2.4–10.7] (17/276) | 1.35% [0.3–2.7] (8/593) | 96.25% | +0.933 | — |
| Post-min `|ΔE_lat| <= 1.0 kJ/mol` only | 48.19% [36.8–57.3] (133/276) | 12.48% [7.0–18.7] (74/593) | 69.67% | +0.423 | 0.7942 |
| Post-min `|ΔE_lat| <= 3.0 kJ/mol` only | 22.83% [11.9–33.0] (63/276) | 36.09% [25.5–48.5] (214/593) | 70.54% | +0.383 | 0.7942 |
| **R1t: Post-min MACE (nm=20, r<0.40, VCs<0.04)** | 14.49% [6.3–22.2] (40/276) | 0.17% [0.0–0.6] (1/593) | 92.67% | +0.892 | 0.9829/0.9852 |
| **R1: Post-min MACE (nm=20, r<0.50, VCs<0.05)** | **9.78% [4.3–15.9] (27/276)** | **0.17% [0.0–0.6] (1/593)** | **95.02%** | **+0.926** | 0.9829/0.9852 |
| **R2 (2.5): R1 + `|ΔE_lat| <= 2.5 kJ/mol`** | 30.80% [18.3–42.2] (85/276) | **0.00% [0.0–0.0] (0/593)** | 84.60% | +0.778 | — |
| **R2 (3.5): R1 + `|ΔE_lat| <= 3.5 kJ/mol`** | 19.93% [10.8–28.6] (55/276) | **0.00% [0.0–0.0] (0/593)** | 90.04% | +0.856 | — |

Excluding the 2 audited PV18 duplicate pairs (`n = 867`): R1 gives FSR=9.85% (27/274), FMR=0.17% (1/593); R2(3.5) gives FSR=20.07% (55/274), FMR=0.00% (0/593).

### 4.2 Pure Experiment / PV18 / X23 Subset (`n = 140`: 82 same, 58 distinct; zero Blind-Test DFT labels)

- `PXS >= 0.965`: FSR = 63.41% (52/82), FMR = 0.00% (0/58), MCC = +0.439
- `COMPACK-20 < 0.50 Å`: FSR = 1.22% (1/82), FMR = 0.00% (0/58), MCC = +0.985
- `VC-PWDF < 0.03`: FSR = 1.22% (1/82), FMR = 0.00% (0/58), MCC = +0.985
- **R1 (`Post-min MACE`):** **FSR = 0.00% (0/82), FMR = 0.00% (0/58), BAcc = 100.00%, MCC = +1.000** (unchanged excluding the 2 PV18 duplicates: 0/80, 0/58).
- **R2 (3.5):** FSR = 7.32% (6/82), FMR = 0.00% (0/58), MCC = +0.916 (the 6 splits are 5 pairs involving high-P glycine `4504969.cif` with H-atom refinement difference `dE = 6.6 kJ/mol`, and 1 paracetamol PXRD pair `2300455.cif` `dE = 5.1 kJ/mol`, all collapsing to `nm=20, r=0.22–0.32 Å, VCs=0.011–0.014`).

### 4.3 Hard Subsets Requested by PC-010855

1. **`PXS >= 0.965` vs `COMPACK-20 < 0.50 Å` disagree (`n = 199`, 22.9% — comparable to Sacchi 2020's 16%):** 198 same, 1 distinct (`E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt`; note `D = 1` limits FMR precision on this subset). R1 resolves 197/198 same (FSR = 0.51%); **R2(3.5) achieves FMR = 0.00% (0/1) and FSR = 13.13% (26/198), BAcc = 93.43%**, beating `VC-PWDF` (BAcc = 90.15%).
2. **`VC-PWDF < 0.03` vs `COMPACK-20 < 0.50 Å` disagree (`n = 58`, 6.7%):** 50 same, 8 distinct. `VC-PWDF` fails badly (FSR = 78.00%, FMR = 87.50%, MCC = −0.488); **R1 gives FSR = 24.00%, FMR = 12.50% (MCC = +0.467); R2(3.5) gives FSR = 38.00%, FMR = 0.00% (0/8), BAcc = 81.00%**.
3. **Near-identical distinct polymorphs (`n = 90`, `PXS > 0.90` or `VCs < 0.08` or `nm >= 14 & r < 0.80`):** Includes all 14 Aspirin I vs II layer-polytype pairs (`nm = 14, r = 0.065–0.146 Å, PXS <= 0.957`). `VC-PWDF < 0.03` has FMR = 7.78% (7/90); **R2(2.5) and R2(3.5) both achieve FMR = 0.00% (0/90)**.
4. **The single false merge of R1 across all 869 pairs:** `E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt` (gallic acid monohydrate), which actually has identical 20-molecule heavy-atom packing even after `B86bPBE-XDM` DFT (`nm=20, rmsd=0.098 Å, vc=0.0021`), differing only in H-bond/water orientation (`ΔE_DFT = 2.353 kJ/mol`, `ΔE_MACE = 3.581 kJ/mol`). Thus **adding the energy gate $|\Delta E_{\text{lat}}| \le 3.5\text{ kJ/mol}$ specifically resolves this hidden packing-degenerate H-bond polymorph** that every purely geometric overlay rule merges.

Figures: [roc_ablation.png](roc_ablation.png) and [phase_space_geom_energy.png](phase_space_geom_energy.png).

## 5. Convergence & Independent Validation Checks

1. **Force-field validation (periodic MMFF94 baseline vs MACE-OFF23):** A custom C++ periodic MMFF94 buffered-14-7 + 3D Ewald kernel (verified against RDKit dimer energies to $2.5 \times 10^{-14}$ and central finite-difference atomic/lattice derivatives to $1.8 \times 10^{-9}$ / $1.7 \times 10^{-8}$) gave poor crystal polymorph ranking on `PV18` (Pearson $r = -0.138$, MAE $= 3.65\text{ kJ/mol}$; `X23` MAE $= 19.8\text{ kJ/mol}$, mean $\Delta V = +5.7\%$). Switching to `MACE-OFF23(small)` eliminated atom-typing failures and reduced `PYRAZI` duplicate error from $-1.123$ to $+0.047\text{ kJ/mol}$ (`float32`) and $+0.006\text{ kJ/mol}$ (`float64`).
2. **`float32, fmax=0.05, 60 steps` vs `float64, fmax=0.01, 200 steps` convergence (`conv_check_f64.json`, 12 stratified pairs):**
   - `Urea 60K/293K` (y=1): `dE` 0.236 → **0.001 kJ/mol**, `rmsd` 0.024 → **0.003 Å** (`nm=20`).
   - `Aspirin I 20K/300K` (y=1): `dE` 0.942 → **0.203 kJ/mol**, `rmsd` 0.100 → **0.039 Å** (`nm=20`).
   - `Aspirin I vs II` (y=0): `dE` 0.188 → 0.102 kJ/mol, `nm=14` → **14** (invariant layer polytype).
   - `Glycine α vs β` (y=0): `dE` 11.307 → 11.726 kJ/mol, `nm=12` → 12.
   - `PV18 PYRAZI` dupe (y=1): `dE` 0.047 → **0.006 kJ/mol**, `rmsd` 0.023 → **0.020 Å** (`nm=20`).
   - `PV18 TRITAN` / `OXALAC` / `SUCACB` (y=0): `dE` 1.386 / 6.401 / 0.771 kJ/mol, `rmsd` 1.227 / 1.322 / 1.232 Å (all cleanly separated).
   - `BT_i_verwer1` (y=1): `dE` 1.413 → **0.078 kJ/mol**, `rmsd` 0.229 → **0.069 Å** (`nm=20`).
   - `BT_i_expt2` (y=0): `dE` 7.538 → 6.906 kJ/mol, `nm=3` → 2.
   - `BT_xiii_day1` (y=1): `dE` 0.000 → 0.148 kJ/mol, `rmsd` 0.090 → **0.075 Å** (`nm=20`).
   - `BT_xii_neumann1` (y=1): `dE` 1.790 → 1.629 kJ/mol, `rmsd` 0.216 → 0.414 Å (`nm=20`) — genuine model-potential difference between `MACE-OFF23(small)` and `B86bPBE-XDM`.
3. **Float32 energy-quantization artifact identified:** `float32` total energies in `MACE-OFF23` quantize `ΔE_lat` to exact multiples of $1/512\text{ eV} = 0.188\text{ kJ/mol}$ (aspirin) and $1/64\text{ eV} = 1.508\text{ kJ/mol}$ (halogenated `xiii`/`xvii`), which directly explains why naive `|ΔE_lat| <= 1.0 kJ/mol` inflated FSR to 50% on `float32` caches.
4. **Targeted SLERP barrier sanity check (not used in R1/R2):** On `Urea 60K/293K` and `Aspirin I 20K/300K`, raw quaternion-SLERP midpoint energy lies *below* $\max(E_A, E_B)$ (`-0.08`, `-0.55 kJ/mol`), whereas unrelaxed SLERP clashed on axis-swapped/inverted settings (`PYRAZI`, `Aspirin I vs II`), confirming that unrelaxed interpolation requires robust cell+enantiomorph canonicalization + NEB/midpoint relaxation before production use.

## 6. Limitations & What Remains Open

- `float32, fmax=0.05, 60-step` relaxations were used for the full 577-structure corpus (`254/869` pairs, `29.2%`, hit the 60-step cap with `max(fmax_a, fmax_b) > 0.1 eV/Å`, `q90 = 0.229`, `max = 4.479 eV/Å`, including `10/27` R1 false splits; tight `float64, fmax=0.01` convergence tested on 12 pairs only). Re-relaxing all 577 structures in `float64` (or `MACE-OFF23(medium)` / dispersion-corrected DFT) would tighten the energy threshold from `2.5–3.5 kJ/mol` toward `< 0.5 kJ/mol` and sharply lower R2's FSR.
- `R2(3.5)` sits only `0.08 kJ/mol` below the sole R1 false merge (`3.581 kJ/mol`), narrower than the `float32` ULP quantization (`0.19–1.51 kJ/mol`); wider-margin cuts `R2(2.5)` and `R2(3.0)` also achieve `FMR = 0/593` at `FSR = 30.80%` (`85/276`) and `26.09%` (`72/276`), while `R2(4.0)` yields `FMR = 1/593` (`0.17%`), `FSR = 18.12%` (`50/276`). In addition, `PXS != COMPACK` (`n = 199`) contains only `D = 1` distinct pair (the same gallic acid monohydrate pair).
- `xv-expt.cif` (methyl-H disorder) was excluded due to stoichiometry mismatch; systematic validation on split-occupancy disordered crystals and thermal averaging within one phase remains open.
- Explicit finite-$T$ vibrational/entropic free energies $\Delta F_{\text{vib}}(T)$ and relaxed NEB/shared-cell transition barriers across all 869 pairs were not computed.
- `csp_init_vs_dft` accounts for 15/27 false splits of R1 (some unrelaxed CSP force-field packings undergo large rearrangement or basin hopping between `B86bPBE-XDM` and `MACE-OFF23`).

## 7. Reproduction Command

```bash
# Requires gemmi, spglib, rdkit, ase, mace-torch (in ./.local) and sparse clone of aoterodelaroza/refdata + COD CIFs in work/PC-010855/
OMP_NUM_THREADS=1 PYTHONUSERBASE=$PWD/.local python3 submission/PC-010855/make_final_tables.py
# Full pipeline from raw CIFs/SCF files:
#   python3 work/PC-010855/curate_benchmark.py
#   python3 work/PC-010855/energy_pipeline.py --mode relax_shard --engine mace --shard 0 --nshards 4 --fmax 0.05 --steps 60 --dtype float32
#   python3 work/PC-010855/run_2stage.py --stage postgeom --out work/PC-010855/benchmark_postgeom.json
#   python3 work/PC-010855/make_final_tables.py
```

Data and scripts in `submission/PC-010855/`: `geom_metrics.py`, `curate_benchmark.py`, `energy_pipeline.py`, `run_2stage.py`, `make_final_tables.py`, `benchmark_postgeom_fixed.json`, `eval_final.json`, `conv_check_f64.json`, `roc_ablation.png`, `phase_space_geom_energy.png`.

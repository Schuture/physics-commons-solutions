# PC-010855 · When do two molecular packings represent the same crystal form?

**Partial result.** On the 869 posted pairs, the matched input geometry baseline **R0** ($n=20$, $\text{RMSD}_{20}<0.50\ \mathrm{Å}$, supercell $\text{VC-PWDF}<0.05$) gives **32/276 (11.59%)** false splits and **0/593 (0%)** false merges. After re-relaxing endpoints past the original 60-step cap under MACE-OFF23(small) (float32, variable cell in $P1$, requiring both atomic and `FrechetCellFilter` maximum forces $\le 0.05\ \mathrm{eV/Å}$ on 169 freshly converged endpoints covering **697/869 pairs** strictly $\le 0.05\ \mathrm{eV/Å}$, including **100% of all 116 external form assignments, 100% of all 140 COD/PV18/X23 pairs, and 100% of all 267 non-iodine same-labelled pairs**), the same geometric cuts (**R1**) give **30/276 (10.87%)** false splits and **1/593 (0.17%)** false merges. Adding the $\Delta E\le 3.5\ \mathrm{kJ/mol}$ gate (**R2**) gives **53/276 (19.20%)** false splits and **0/593 (0%)** false merges.

**Effect of removing the 60-step cap and tightening convergence.** Removing the 60-step cap eliminates all five alpha-glycine false splits involving COD 4504969 (gaps drop from 6.60–6.69 to **0.141–0.377 kJ/mol** at $f_{\max}\le 0.05\ \mathrm{eV/Å}$ and **0.0471 kJ/mol** at $f_{\max}\le 0.01\ \mathrm{eV/Å}$). On the 116 external form assignments, R2 false splits fall from **6/58** (at 60 steps) to **1/58** at $f_{\max}\le 0.05\ \mathrm{eV/Å}$ (paracetamol 2102013/2300455 remains at **3.7690 kJ/mol** in float32 because 2102013 stops at step 19 with $f_{\max}=0.0430\ \mathrm{eV/Å}$), and to **0/58** when both paracetamol endpoints are relaxed to $f_{\max}\le 0.01\ \mathrm{eV/Å}$ (**0.3769 kJ/mol**; 0.1821 kJ/mol in float64). Across the full benchmark, however, continuing MACE relaxation to $f_{\max}\le 0.05\ \mathrm{eV/Å}$ also *introduces three new R1 false splits* among DFT-proxy pairs (moving R1's pooled split reduction over R0 from 5 down to 2, with a 95% paired bootstrap CI spanning zero) and leaves **23** R2-only false splits, driven by (i) asymmetric early stopping on flat valleys at $0.05\ \mathrm{eV/Å}$ and (ii) float32 total-energy quantization on heavy-atom (Br/Cl) cells (e.g., three bromine `bt_xiii` pairs with 6.0303 kJ/mol float32 gaps that collapse to 0.096–0.458 kJ/mol upon float64 single-point evaluation at the exact same converged geometry).

**Label provenance.** Overlay, supercell VC-PWDF and energy cuts on DFT-relaxed structures assigned **680 of the 869 labels, including 535 of the 593 distinct pairs**. Those rates measure agreement with a proxy. On the **116 external form assignments** (99 COD and 17 PV18), R0 and R1 both give **0/58** splits and **0/58** merges; R2 gives **1/58** splits at $f_{\max}\le 0.05\ \mathrm{eV/Å}$ and **0/58** when paracetamol is tightened to $f_{\max}\le 0.01\ \mathrm{eV/Å}$, with **0/58** merges throughout.

## 1. What this tests

The question is whether a predicted packing and a diffraction structure of the same composition represent one form across conditions. A common potential might reduce thermal expansion or refinement differences, and a remaining energy gap might suggest distinct local arrangements. Yet static relaxation under an imperfect ML potential can also push same-form pairs into distinct local minima, while incomplete optimization or single-precision rounding can create spurious energy gaps within one form. The test here compares **decisions against recorded labels**; neither a match nor a failure establishes a thermodynamic phase by itself.

[Sacchi et al. (2020)](https://doi.org/10.1039/D0CE00724B) examined disagreements between overlays and powder patterns. [Mayo et al. (2024), section 2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11789164/) describe combining overlays and variable-cell powder matching and failures on polytypes. [Van de Streek & Neumann (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13439669/) discuss comparing structures before and after energy minimization. Even complete invariants for [ideal periodic point sets up to isometry](https://link.springer.com/article/10.1007/s40314-026-03905-z) leave the physical polymorph identity decision under changing conditions open.

Here the comparison holds the geometric cuts fixed to isolate the incremental effects of converged MACE relaxation and an energy gate. All thresholds (including 3.5 kJ/mol) are evaluated on the posted pairs with no held-out calibration set.

## 2. Decision rules and converged relaxation protocol

For structures of the same compound and stoichiometry, write $n$ for the number of matched molecules in a 20-molecule overlay, $r$ for the heavy-atom RMSD over the matched molecules in Å, and $v_s$ for the variable-cell powder difference with optional twofold supercell matching. Define

$$
G(n,r,v_s) = [n=20]\ \land\ [r<0.50\ \mathrm{Å}]\ \land\ [v_s<0.05].
$$

Each rule returns **same** when its condition holds and **distinct** otherwise.

| Rule | Condition | Fields in `benchmark_postgeom_fixed.json` |
|---|---|---|
| **R0** matched input baseline | $G$ on both inputs as supplied | `geom.n_match`, `geom.rmsd_20`, `geom.vc_pwdf_super` |
| **R1** converged relaxation | $G$ after MACE relaxation without 60-step cap | The same three fields in `post_geom` |
| **R2** relaxation plus energy | R1 and $\Delta E\le 3.5$ kJ/mol | R1 and `energy.dE_lat_kj` |

Relaxations use [MACE-OFF23(small)](https://arxiv.org/abs/2312.15211), variable cell in $P1$, ASE `FrechetCellFilter` with `LBFGS`, float32, requiring **both** the maximum atomic force and the maximum `FrechetCellFilter` generalized force to satisfy $f_{\max}\le 0.05\ \mathrm{eV/Å}$ (and $f_{\max}\le 0.01\ \mathrm{eV/Å}$ on tightened checks) with no binding 60-step cap (`relax_converged.py`). Exact unimodular Niggli reduction is applied before relaxation when input cell angles are outside $55^\circ$–$125^\circ$, and exact primitive-cell reduction (`spglib`) with back-expansion to the original conventional cell is used for centered cells with $N\ge 80$ (verified to preserve energy and geometry). At every freshly converged endpoint we record both the float32 cell energy (`e_min_kj`) and a float64 single-point cell energy (`e_min_f64_kj`) on the exact same geometry. The stored energy gap is

$$
\Delta E=\left|\frac{E_A}{N_A}-\frac{E_B}{N_B}\right|
\frac{N_A/Z_A+N_B/Z_B}{2}.
$$

This is a static potential-energy difference scaled by the mean atoms per detected molecule (in hydrates water is counted separately). It is neither a free-energy difference nor an interconversion barrier.

**Convergence coverage.** Re-relaxing 169 unique structures (169/169 converged cleanly to $f_{\max}\le 0.05\ \mathrm{eV/Å}$) and recomputing 260 affected pairs brings **697/869 pairs** (up from 475/869) strictly to $\max(f_{\max,A}, f_{\max,B})\le 0.05\ \mathrm{eV/Å}$:
- **100%** of `external_116` (116/116), `cod_99` (99/99), and `exp_pv18_x23_140` (140/140).
- **100%** of all non-iodine (`non_bt_ix`) same-labelled pairs (267/267) and near-identical distinct pairs (90/90).
- An independent audit of 73 freshly re-relaxed structures that already had archived $f_{\max}\le 0.05\ \mathrm{eV/Å}$ confirmed 71/73 terminated strictly below 60 steps (`xi-expt` converged at step 60 and `xiii-schmidt-3` at step 61).
- The remaining **172/869 pairs** still above $0.05\ \mathrm{eV/Å}$ comprise **163 distinct-only DFT-proxy pairs** and **9 iodine-containing `bt_ix` same-labelled pairs** (32 pairs in `bt_ix` total; 140 pairs in non-`bt_ix` distinct-only proxies not reached within the 2-CPU wall budget). As diagnosed in section 5, unconstrained LBFGS on iodine-containing `bt_ix` candidates (e.g. `ix-vaneijck-1.cif`) exhibits unphysical cell collapse under MACE-OFF23(small), whereas `ix-expt.cif` converges at 78 steps. All main tables report both the full 869-pair set and the strictly converged **697-pair (`both_fmax_le_005`)** subset separately.
- Separately, 19 key structures (covering **31 matched pairs** with both endpoints strictly $\le 0.01\ \mathrm{eV/Å}$, including all six alpha-glycine entries, all three paracetamol Form I entries, aspirin 7050899/7050902, and gallic acid monohydrate) were tightened to $f_{\max}\le 0.01\ \mathrm{eV/Å}$ (`tight_001_checks.json`).

## 3. Evidence behind the 869 labels

All 869 retained pairs and labels (1 = same, 0 = distinct) are unchanged from the posted benchmark.

| Tier | Data and label source | Same | Distinct |
|---|---|---:|---:|
| A · `cod_vt_same` | Same named COD form across temperature or redeterminations | 58 | 0 |
| B · `cod_poly_diff` | Different named COD forms | 0 | 41 |
| C · `pv18_poly_diff` | PV18 polymorph assignments retained from reference set (DFT inputs) | 0 | 17 |
| C · `pv18_dupe_audit` | PYRAZI and BNZQUI pairs audited as alternate settings | 2 | 0 |
| D · `x23_expt_vs_dft` | X23 experimental structure paired with its DFT relaxation | 22 | 0 |
| E · `csp_vs_expt` | Blind-test input versus experimental reference, labelled by DFT cuts | 24 | 323 |
| F · `csp_cand_close` | Blind-test inputs selected for close DFT energies, labelled by DFT cuts | 121 | 212 |
| G · `csp_init_vs_dft` | Blind-test input paired with its own DFT relaxation | 49 | 0 |
| **Total** | | **276** | **593** |

The **116 external form assignments** are A+B (99 COD pairs recorded in [cod_sources.csv](cod_sources.csv)) plus 17 retained [PV18 pairs](https://github.com/aoterodelaroza/refdata/blob/f9a37926e37271ed764af6e65082b5970968edd1/10_din/pv18.din). The **73 controls** are the 2 PV18 audits plus D+G. Tiers E and F (**680 pairs**: 145 same, 535 distinct) are assigned by B86bPBE-XDM DFT geometry and energy cuts ($n_D=20$, $r_D<0.35\ \mathrm{Å}$, $v_D<0.04$, and $d<0.25$ or $0.15\ \mathrm{kJ/mol}$ for same; $n_D<20$, $r_D>0.55\ \mathrm{Å}$, $v_D>0.07$, or E gap $d>0.40\ \mathrm{kJ/mol}$ for distinct), replayed 680/680 identically.

## 4. Error rates after converged relaxation

False-split rate (FSR) is the fraction of same-labelled pairs called distinct; false-merge rate (FMR) is the fraction of distinct-labelled pairs called same. All rates below use the updated `fmax <= 0.05 eV/Å` benchmark (`benchmark_postgeom_fixed.json`), with the 60-step baseline (`benchmark_postgeom_cap60.json`) and `fmax <= 0.01 eV/Å` checks explicitly compared.

### 4.1 Matched comparison by label source and convergence status

| Label source / subset | Rule | FSR | FMR |
|---|---|---:|---:|
| **All 869** | R0 | 32/276 (11.59%) | 0/593 (0%) |
| | R1 ($f_{\max}\le 0.05$) | 30/276 (10.87%) | 1/593 (0.17%) |
| | R2 ($f_{\max}\le 0.05$) | 53/276 (19.20%) | 0/593 (0%) |
| **Strictly converged (`both_fmax_le_005`, 697)** | R0 | 28/267 (10.49%) | 0/430 (0%) |
| | R1 | 26/267 (9.74%) | 1/430 (0.23%) |
| | R2 | 47/267 (17.60%) | 0/430 (0%) |
| **DFT cuts, 680** (512 strictly $\le 0.05$) | R0 | 14/145 (9.66%) | 0/535 (0%) |
| | R1 | 15/145 (10.34%) | 1/535 (0.19%) |
| | R2 | 33/145 (22.76%) | 0/535 (0%) |
| ↳ DFT cuts strictly $\le 0.05$ (512) | R0 / R1 / R2 | 13/140, 14/140, 30/140 | 0/372, 1/372, 0/372 |
| **Other 189** (185 strictly $\le 0.05$) | R0 | 18/131 (13.74%) | 0/58 (0%) |
| | R1 | 15/131 (11.45%) | 0/58 (0%) |
| | R2 | 20/131 (15.27%) | 0/58 (0%) |
| ↳ **External form assignments, 116** (100% $\le 0.05$) | R0 | 0/58 (0%) | 0/58 (0%) |
| | R1 | 0/58 (0%) | 0/58 (0%) |
| | R2 ($f_{\max}\le 0.05$) | **1/58 (1.72%)** | 0/58 (0%) |
| | R2 (paracetamol $\le 0.01$) | **0/58 (0%)** | 0/58 (0%) |
| ↳ Same-labelled controls, 73 (69 strictly $\le 0.05$) | R0 / R1 / R2 | 18/73, 15/73, 19/73 | — |

Resampling the 61 `compound` groups 2,000 times (seed 42) gives central 95% bootstrap CIs for pooled FSR of **5.4–18.5%** (R0), **4.9–17.1%** (R1), and **9.0–28.6%** (R2), and **0.0–0.6%** for R1's FMR. Relative to R0, the pooled FSR change is **−0.72 percentage points** for R1 (**95% CI −2.76 to +0.94 pp**, spanning zero) and **+7.61 pp** for R2 (**95% CI +0.94 to +14.60 pp**). On the 697 strictly converged pairs, the paired FSR change is **−0.75 pp** for R1 (**95% CI −2.90 to +1.00 pp**) and **+7.12 pp** for R2 (**95% CI +0.48 to +14.85 pp**).

### 4.2 Decision changes: 60-step cap vs converged relaxation, and R0/R1/R2

| Subset | R0 FSR, FMR | R1 (60-step) | R1 (conv. 0.05) | R2 (60-step) | R2 (conv. 0.05) |
|---|---:|---:|---:|---:|---:|
| COD only (99, 100% $\le 0.05$) | 0/58, 0/41 | 0/58, 0/41 | 0/58, 0/41 | 6/58, 0/41 | **1/58**, 0/41 |
| COD/PV18/X23 (140, 100% $\le 0.05$) | 1/82, 0/58 | 0/82, 0/58 | 0/82, 0/58 | 6/82, 0/58 | **1/82**, 0/58 |
| E · versus reference (347) | 3/24, 0/323 | 3/24, 1/323 | 3/24, 1/323 | 3/24, 0/323 | 3/24, 0/323 |
| F · close candidates (333) | 11/121, 0/212 | 9/121, 0/212 | **12/121**, 0/212 | 27/121, 0/212 | **30/121**, 0/212 |
| G · initial vs own DFT (49) | 17/49, — | 15/49, — | 15/49, — | 19/49, — | 19/49, — |

* **60-step cap to converged $f_{\max}\le 0.05\ \mathrm{eV/Å}$ (R1).** Three Tier F same-labelled pairs flip from match to split because continued MACE relaxation drives their geometries apart past the R1 thresholds: `F_bt_xiii_xiii-scheraga-2_vs_xiii-schmidt-3` ($v_s: 0.0386\to 0.0680$), `F_bt_xvi_xvi-price-2_vs_xvi-scheraga-3` ($r: 0.364\to 0.519\ \mathrm{Å}$, $v_s: 0.0440\to 0.0551$), and `F_bt_xvii_xvii-maleev-1_vs_xvii-maleev-2` ($r: 0.172\to 0.554\ \mathrm{Å}$, $v_s: 0.0099\to 0.0804$, $\Delta E: 2.26\to 13.95\ \mathrm{kJ/mol}$). Thus R1's pooled advantage over R0 shrinks from 5 splits to **2 net splits** (5 recovered: X23 cyanamide, 2 F, 2 G; 3 added in F; plus 1 merge added in E).
* **60-step cap to converged $f_{\max}\le 0.05\ \mathrm{eV/Å}$ (R2).** Eight false splits are removed (all **5 alpha-glycine** COD pairs, `F_bt_xiii_xiii-neumann-3_vs_xiii-price-3`, `G_bt_xv_xv-ammon-2_init_vs_dft`, `F_bt_xvii_xvii-day-3_vs_xvii-vaneijck-2`), while six new false splits appear (the 3 new R1 geometric splits above plus 3 new energy-gate splits in `bt_xvi`: `xvi-ammon-3/facelli-2` at 4.05 kJ/mol, `xvi-boerrigter-2/price-2` at 4.81 kJ/mol, and `G_bt_xvi_xvi-expt_init_vs_dft` at 4.15 kJ/mol), giving **53/276** total (down from 55/276) and **23** R2-only splits relative to R1 (down from 28).
* **Matched $f_{\max}\le 0.01\ \mathrm{eV/Å}$ checks (`tight_001_checks.json`, 31 pairs).**

| Pair | $\Delta E$ (60-step) | $\Delta E$ ($\le 0.05$, f32 / f64) | $\Delta E$ ($\le 0.01$, f32 / f64) |
|---|---:|---:|---:|
| Glycine $\alpha$ vs COD 4504969 (5 pairs) | 6.596–6.690 | 0.141–0.377 / 0.090–0.337 | **0.0471** / 0.0108–0.0146 |
| Paracetamol I 2102013 vs 2300455 | 5.0881 | **3.7690** / 3.1893 | **0.3769** / 0.1821 |
| Paracetamol I 2007205 vs 2300455 | 3.1094 | 1.7903 / 1.2966 | 0.5653 / 0.0204 |
| Aspirin I 7050899 vs 7050902 | 1.8845 | 0.5653 / 0.6947 | 0.0000 / 0.0487 |
| Gallic acid monohydrate (`xxi-vaneijck-1/expt`) | 3.5805 | **3.6747** / 3.8768 | **3.5805** / 3.7340 |

These checks confirm the reviewer's finding on external forms: stopping at 60 steps caused all five glycine false splits, and stopping at $0.05\ \mathrm{eV/Å}$ still left paracetamol 2102013/2300455 above 3.5 kJ/mol (3.7690 kJ/mol in float32) until tightened to $f_{\max}\le 0.01\ \mathrm{eV/Å}$ (0.3769 kJ/mol). With both endpoints tightened to $0.01\ \mathrm{eV/Å}$, R2 achieves **0/58 false splits and 0/58 false merges** on the 116 external assignments—matching R0 and R1, which already achieve 0/58 and 0/58 without relaxation or an energy gate.

### 4.3 Disagreements, near-identical pairs and gallic acid monohydrate

| Powder decision differing from overlay | Pairs | R0 FSR, FMR | R1 (conv. 0.05) | R2 (conv. 0.05) |
|---|---:|---:|---:|---:|
| PXS $\ge 0.965$, all (external: 34 same) | 199 | 4/198, 0/1 | 2/198, 1/1 | 22/198, 0/1 |
| ↳ DFT cuts / Other | 115 / 84 | 2/114, 0/1; 2/84, — | 1/114, 1/1; 1/84, — | 16/114, 0/1; 6/84, — |
| Ordinary VC-PWDF $<0.03$, all | 58 | 15/50, 0/8 | 12/50, 1/8 | 19/50, 0/8 |
| Supercell VC-PWDF $<0.05$, all | 58 | 19/19, 0/39 | 15/19, 1/39 | 16/19, 0/39 |

On the **90 near-identical distinct-labelled pairs** (71 DFT proxies, 19 external: 16 COD, 3 PV18; 100% $\le 0.05\ \mathrm{eV/Å}$), FMRs remain **0/71 (R0), 1/71 (R1), 0/71 (R2)** on DFT proxies and **0/19** for all three rules on external forms.

**The sole R1 false merge**, `E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt` (gallic acid monohydrate), persists after full convergence:
- Input (R0): $n=20$, $r=0.263720\ \mathrm{Å}$, $v_s=0.058762\ge 0.05$ (**distinct**).
- Converged $f_{\max}\le 0.05\ \mathrm{eV/Å}$: $n=20$, $r=0.1516\ \mathrm{Å}$, $v_s=0.0219$ (R1 **same**), $\Delta E=3.6747\ \mathrm{kJ/mol}$ (`float64`: 3.8768 kJ/mol; R2 **distinct**).
- Converged $f_{\max}\le 0.01\ \mathrm{eV/Å}$: $n=20$, $r=0.1129\ \mathrm{Å}$, $v_s=0.0188$ (R1 **same**), $\Delta E=3.5805\ \mathrm{kJ/mol}$ (`float64`: 3.7340 kJ/mol; R2 **distinct**).
- DFT label: $n_D=20$, $r_D=0.0985\ \mathrm{Å}$, $v_D=0.0021$, triggered solely by its DFT gap $d=2.3526>0.40\ \mathrm{kJ/mol}$. Thus R2 still only restores R0's input decision on this DFT-labelled pair.

## 5. Numerical diagnostics: why R2 false splits persist and float32 vs float64

1. **Loose $0.05\ \mathrm{eV/Å}$ tolerance leaves multi-kJ/mol asymmetric stopping errors.** Even with no step cap, stopping when $f_{\max}\le 0.05\ \mathrm{eV/Å}$ leaves 3.7690 kJ/mol on paracetamol 2102013/2300455 (vanishing to 0.3769 kJ/mol at $0.01\ \mathrm{eV/Å}$), 8.6686 kJ/mol on `F_bt_xv_xv-day-1_vs_xv-price-2` (7.7657 in float64), 13.5682 kJ/mol on `F_bt_xvii_xvii-scheraga-2_vs_xvii-vaneijck-2` (12.9701 in float64), and 4.05–4.81 kJ/mol on three `bt_xvi` pairs. Conversely, mixing a $0.01\ \mathrm{eV/Å}$ endpoint with a $0.05\ \mathrm{eV/Å}$ partner introduces artificial 3.6–4.7 kJ/mol gaps (seen in aspirin I when comparing $0.01$ against $0.05$, dropping to $0.000\ \mathrm{kJ/mol}$ when both are at $0.01$): consistent tight convergence on *both* endpoints is essential whenever an energy gate is applied.
2. **Float32 total-energy quantization on heavy-atom cells.** In bromine-containing `bt_xiii` (total cell energy $\sim -2.59\times 10^6\ \mathrm{eV}$), one float32 ULP corresponds to **1.5076 kJ/mol** per molecule. All three freshly converged `bt_xiii` R2 false splits (`facelli-2/valle-1`, `scheraga-1/valle-1`, `schweizer-1/valle-2`) give **6.0303 kJ/mol** (exactly 4 ULPs) in float32, yet **0.2177, 0.4583, and 0.0962 kJ/mol** when the exact same converged coordinates are evaluated in **float64**. Thus a float32 energy gate is numerically unreliable for heavy-atom organic crystals even after geometric convergence.
3. **MACE-OFF23(small) iodine (`bt_ix`) instability.** Unconstrained LBFGS on iodine-containing `ix-vaneijck-1.cif` undergoes unphysical volume collapse and force blowup ($f_{\max}>10^{15}\ \mathrm{eV/Å}$), whereas `ix-expt.cif` converges at 78 steps. Because `bt_ix` accounts for 9 of the 172 remaining pairs with $f_{\max}>0.05\ \mathrm{eV/Å}$ (and 163 are distinct-only proxies), `non_bt_ix_837` and `both_fmax_le_005` (697 pairs) are reported separately.
4. **Gate sensitivity.** At 2.5, 3.0, 3.5, and 4.0 kJ/mol on the updated benchmark, R2 gives 76, 67, 53, and 48 splits out of 276 and 0, 0, 0, and 1 merges out of 593. [Component ROC curves and fixed-rule errors](roc_ablation.png) and [the gate diagnostic](phase_space_geom_energy.png) reflect the converged dataset.

## 6. Revised conclusions and what remains open

Relaxing past the 60-step cap substantially revises the earlier interpretation of both R1 and R2:
- **External forms (116 pairs):** The earlier 6/58 R2 false splits on COD were entirely convergence artifacts—5 from the 60-step cap (glycine) and 1 from the loose $0.05\ \mathrm{eV/Å}$ stopping threshold (paracetamol, resolved at $0.01\ \mathrm{eV/Å}$). At tight convergence, R0, R1, and R2 all give **0/58 splits and 0/58 merges** on external forms, so neither relaxation nor the energy gate demonstrates an error-rate gain over R0 on externally assigned forms.
- **Full benchmark and DFT proxies:** Continuing MACE relaxation past 60 steps *reduces* R1's net split advantage over R0 from 5 to 2 pairs (95% CI spanning zero) by introducing 3 new false splits in Tier F, while R2 still incurs **21 more splits than R0** (53 vs 32 on 869 pairs; 47 vs 28 on 697 strictly converged pairs) at the same 0/593 merge count, driven by loose $0.05\ \mathrm{eV/Å}$ stopping, float32 heavy-atom quantization, and MACE/DFT PES mismatch.
- **What remains open:** Complete $f_{\max}\le 0.01\ \mathrm{eV/Å}$ float64 relaxation across all 551 structures (including stable treatment of iodine-containing crystals), independent non-proxy validation on difficult predicted-versus-measured disagreements with pre-registered thresholds, and finite-temperature effects (disorder, thermal averaging, free energies, and interconversion barriers).

## 7. Reproduction

```bash
python3 verify_revision.py
python3 make_final_tables.py --check
python3 make_final_tables.py --figures
```

`benchmark_postgeom_fixed.json` holds the converged $f_{\max}\le 0.05\ \mathrm{eV/Å}$ dataset (with `benchmark_postgeom_cap60.json` archived for direct comparison and `tight_001_checks.json` holding all 31 matched $f_{\max}\le 0.01\ \mathrm{eV/Å}$ pairs and float64 energy checks). `relax_converged.py` and `recompute_benchmark.py` reproduce the MACE-OFF23(small) relaxations and pair updates from public COD and `refdata` files.

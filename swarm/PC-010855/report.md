# PC-010855 Revision Report

## Main Result

Relaxing crystal structures past the original 60-step cap under MACE-OFF23(small) (float32, variable cell in $P1$, ASE `FrechetCellFilter` + `LBFGS`, enforcing both atomic and `FrechetCellFilter` maximum forces $\le 0.05\ \mathrm{eV/Å}$) substantially changes the diagnosis of both relaxation (R1) and the 3.5 kJ/mol energy gate (R2):

1. **Convergence coverage:** 169 unique structures were freshly relaxed and converged (169/169 strictly $\le 0.05\ \mathrm{eV/Å}$), and 260 affected pairs had their post-relaxation COMPACK-20 overlay, supercell VC-PWDF, and energy gaps recomputed. Together with audited already-converged pairs, **697/869 pairs** are strictly $\le 0.05\ \mathrm{eV/Å}$, including **100%** of external form assignments (116/116), **100%** of COD/PV18/X23 (140/140), and **100%** of non-iodine same-labelled (267/267) and near-identical distinct (90/90) pairs. An additional 19 key structures (**31 matched pairs**) were tightened to $f_{\max}\le 0.01\ \mathrm{eV/Å}$ with float64 single-point energy evaluations (`submission/tight_001_checks.json`).
2. **External form assignments (116 pairs: 99 COD, 17 PV18):** Removing the 60-step cap lowered all five alpha-glycine/COD 4504969 energy gaps from 6.60–6.69 kJ/mol to **0.141–0.377 kJ/mol** at $0.05\ \mathrm{eV/Å}$ and **0.0471 kJ/mol** at $0.01\ \mathrm{eV/Å}$. Paracetamol 2102013/2300455 dropped from 5.0881 kJ/mol (60-step) to **3.7690 kJ/mol** (float32; 3.1893 kJ/mol in float64) at $0.05\ \mathrm{eV/Å}$ because 2102013 stops at step 19 ($f_{\max}=0.0430\ \mathrm{eV/Å}$), and to **0.3769 kJ/mol** (0.1821 kJ/mol in float64) at $0.01\ \mathrm{eV/Å}$, reproducing the reviewer's check. External R2 false splits drop from **6/58** (60-step) to **1/58** at $0.05\ \mathrm{eV/Å}$ and **0/58** at $0.01\ \mathrm{eV/Å}$ (0/58 merges throughout), matching R0 and R1 (0/58 splits, 0/58 merges).
3. **Full 869-pair and strictly converged 697-pair rates (R0, R1, R2 at $f_{\max}\le 0.05\ \mathrm{eV/Å}$):**
   - All 869: FSR **32/276 (11.59%), 30/276 (10.87%), 53/276 (19.20%)**; FMR **0/593, 1/593, 0/593**.
   - Strictly converged 697: FSR **28/267 (10.49%), 26/267 (9.74%), 47/267 (17.60%)**; FMR **0/430, 1/430, 0/430**.
   - DFT proxies (680): FSR **14/145, 15/145, 33/145**; FMR **0/535, 1/535, 0/535**.
   - Other 189 (116 external + 73 controls): FSR **18/131, 15/131, 20/131**; FMR **0/58** throughout.
4. **Revised conclusions on relaxation and energy gate:** Continuing relaxation past 60 steps introduced **3 new Tier-F R1 false splits**, shrinking R1's pooled split advantage over R0 from 5 to 2 (−0.72 pp, 95% paired bootstrap CI −2.76 to +0.94 pp, spanning zero). Gallic acid monohydrate remains the sole R1 false merge ($\Delta E=3.6747\ \mathrm{kJ/mol}$ at $0.05\ \mathrm{eV/Å}$, $3.5805\ \mathrm{kJ/mol}$ at $0.01\ \mathrm{eV/Å}$; 3.88 / 3.73 kJ/mol in float64). Remaining R2 splits stem from loose $0.05\ \mathrm{eV/Å}$ asymmetric stopping and float32 total-energy quantization on heavy-atom (Br/Cl) cells (three bromine `bt_xiii` pairs with 6.0303 kJ/mol float32 gaps collapse to 0.096–0.458 kJ/mol in float64 at identical converged coordinates).

## How to Reproduce

Offline verification and table/figure regeneration from `submission/`:
```bash
cd submission
python3 verify_revision.py
python3 make_final_tables.py --check
python3 make_final_tables.py --figures
```
Format check from the workspace root:
```bash
python3 check.py submission
```
Full MACE-OFF23(small) relaxation and pair recomputation from public COD CIFs and `refdata` (`f9a37926e37271ed764af6e65082b5970968edd1`) are implemented in `submission/relax_converged.py` and `submission/recompute_benchmark.py` (using `mace-torch 0.3.16`, `ase 3.29.0`, `gemmi 0.7.5`, `spglib 2.7.0`, `torch 2.8.0`).

## Sources Consulted

- Problem, posted issue, review thread, and original submission files (`files/problem.md`, `files/issue.md`, `files/review.md`, `files/original/`).
- Crystallography Open Database (37 CIF accessions listed in `submission/cod_sources.csv`), https://www.crystallography.net/cod/
- `aoterodelaroza/refdata` pinned at commit `f9a37926e37271ed764af6e65082b5970968edd1` (`10_din`, `25_polymorph`, `25_pv18`, `25_x23`), https://github.com/aoterodelaroza/refdata
- MACE-OFF23(small) pretrained weights (`MACE-OFF23_small.model`), https://github.com/ACEsuit/mace-off and Kovács et al., https://arxiv.org/abs/2312.15211
- Prior literature cited in the problem/submission: Sacchi et al. (2020) https://doi.org/10.1039/D0CE00724B, Mayo et al. (2024) https://pmc.ncbi.nlm.nih.gov/articles/PMC11789164/, van de Streek & Neumann (2026) https://pmc.ncbi.nlm.nih.gov/articles/PMC13439669/, Widdowson & Kurlin (2026) https://link.springer.com/article/10.1007/s40314-026-03905-z, Chan et al. (2010) https://pmc.ncbi.nlm.nih.gov/articles/PMC2992034/.

## What Remains Open

- Completing $f_{\max}\le 0.01\ \mathrm{eV/Å}$ float64 relaxation across all 551 structures (172/869 pairs—163 distinct-only DFT proxies and 9 iodine-containing `bt_ix` same-labelled pairs—remain at their archived 60-step endpoints due to the 2-CPU wall budget and MACE-OFF23(small) cell-collapse instability on iodine-containing `bt_ix` candidates such as `ix-vaneijck-1.cif`).
- Independent non-proxy prediction-versus-measurement validation with pre-registered thresholds on difficult geometric disagreements.
- Disordered crystals, thermal averaging within one phase, finite-temperature free energies, and polymorphic transition barriers.

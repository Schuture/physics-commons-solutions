# PC-13536: Self vs foreign HLA-I eluted peptides: overlap in TCR-facing P4-P8 space, with localized Vaccinia HLA-B*35:01 separation

For unmodified canonical human HLA-I 9-mer LC-MS ligands from IEDB, self and foreign peptides overlap substantially in TCR-facing P4-P8 space (95.4% of heavy-atom TCR contacts across 47 PDB structures). In 7 within-study viral cohorts, pooled P4-P8 BLOSUM62 MMD^2 (z=+4.20, p=0.002) vanishes when the Vaccinia study is dropped (z=-0.21, p=0.548), and all 7 balanced leave-one-study-out classifiers stay at chance (AUC 0.453-0.553, all p>=0.089). Separation is localized: Vaccinia HLA-B*35:01 (P4-P8 MMD^2=+0.01194, z=+4.689, p=0.002) and cross-study bacterial HLA-A*02:01 (z=+5.77) and HLA-C*03:04 (z=+4.69), while eluted codon-GC123 shift tracks source-proteome GC123 shift across the 7 cohorts (r=+0.883, p=0.0085).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-13536

Limits: Non-Vaccinia within-study viral cohorts are small (total n_f=66), so weak effects below AUC~0.58-0.59 cannot be excluded. Recognition space uses sequence, physicochemical, substitution-matrix and VDJdb-calibrated proxies, not explicit 3D electrostatics; bacterial data are cross-study with imperfect HLA-C*03:04 anchor matching (anchor-check AUC=0.325).

# PC-010855 revision report

## Result

This is a partial comparison of three rules on the originally posted data. The matched input rule R0 (20 matches, RMSD below 0.50 Å and supercell VC-PWDF below 0.05) gives 32/276 false splits and 0/593 false merges. With the same cuts after MACE relaxation R1 gives 27/276 and 1/593. Adding the 3.5 kJ/mol gate R2 gives 55/276 and 0/593.

Of the 869 labels, 680 came from applying overlay, variable-cell powder and energy criteria to DFT-relaxed structures. These include 535 of 593 distinct labels and 71 of 90 near-identical distinct labels. On the 116 external form assignments R0 and R1 both yield 0/58 splits and 0/58 merges. R2 introduces six splits. The other 73 pairs are controls. The sole R1 merge is a DFT proxy for gallic acid monohydrate. The raw powder criterion already separates it. Its DFT geometry passes and its DFT energy gap alone assigns the distinct label. Section 4 of [the solution](solution.md) gives the full breakdown.

## Reproduction

Run these commands from the revised folder. The first works without third-party packages. The second checks both distributed numerical outputs. The third reproduces them and the plots.

```bash
python3 verify_revision.py
python3 make_final_tables.py --check
python3 make_final_tables.py --figures
```

* The inputs are `benchmark_postgeom_fixed.json` and `conv_check_f64.json`, unchanged from the submission. [cod_sources.csv](cod_sources.csv) records the original assignments by COD accession, with metadata from the CIFs. An empty DOI field means the CIF did not supply that field.
* [decision_rules.py](decision_rules.py) separates predictions from proxy construction. [make_final_tables.py](make_final_tables.py) generates [eval_final.json](eval_final.json) and [pair_decisions.csv](pair_decisions.csv). [verify_revision.py](verify_revision.py) independently uses decimal comparisons, sets of pair identifiers and the form index. It checks the integrity of the posted input, the label partitions, the primary confusion matrices, the near and disagreement screens and the one-step floating-point calculation.
* The numerical and plotting commands were tested with Python 3.10.19, NumPy 2.2.6 and Matplotlib 3.10.8. They do not fetch data or evaluate the potential.
* The optional [source check](verify_sources.py) uses NumPy, SciPy 1.15.3, Gemmi 0.7.5 and spglib 2.7.0. Use `python3 verify_sources.py data --download --case-only` for gallic acid monohydrate. Omit `--case-only` to check the original COD/PV18/X23 block and all DFT proxy gaps. Use `--all` for all input and DFT geometry comparisons. Downloads go under `data`. To use local files, omit `--download` and supply `data/cod` and `data/refdata`. For the full check a local checkout of the four reference directories `10_din`, `25_polymorph`, `25_pv18` and `25_x23` is preferable.

## Checks performed

[Source verification output](source_verification.txt) records the run of `python3 verify_sources.py data --all` with local source files.

The independent decimal calculation reproduced the confusion matrices of R0, R1 and R2 on all 45 subsets. A clean regeneration reproduced both tables and both figures byte for byte. Comparing each pair with the source files confirmed matching element proportions and reproduced the scaling of all 869 archived per-atom energy differences. All 680 proxy gaps agreed with 13 public DFT energy tables. All 869 sets of input geometry descriptors, 679 of 680 sets of DFT geometry descriptors and all 680 DFT labels were reproduced. The one discrepancy, the DFT overlay for `xi-day-3`, comes from a test for differing component formulas. The current code rejects it with zero matches. Omitting that test in a separate diagnostic reproduces the recorded 15 matches. Either result rejects the pair at the 20-molecule cut.

Reversing the two structures in the gallic acid monohydrate example changed the input powder difference from 0.058762 to 0.058234. Both values reject the match.

## Sources consulted

The problem, issue, review, posted curation, geometry and relaxation scripts, and posted records determine the question, labels and reported endpoints. The independent source checks use the [Crystallography Open Database](https://www.crystallography.net/cod/) and [refdata at the checked revision](https://github.com/aoterodelaroza/refdata/tree/f9a37926e37271ed764af6e65082b5970968edd1), in particular the [PV18 pairs](https://github.com/aoterodelaroza/refdata/blob/f9a37926e37271ed764af6e65082b5970968edd1/10_din/pv18.din) and [blind-test XXI energies](https://github.com/aoterodelaroza/refdata/blob/f9a37926e37271ed764af6e65082b5970968edd1/10_din/polymorph_xxi.din).

The comparison is placed against [Sacchi et al.](https://doi.org/10.1039/D0CE00724B), [Mayo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11789164/), [van de Streek & Johnson](https://pmc.ncbi.nlm.nih.gov/articles/PMC13439669/) and [Widdowson & Kurlin](https://link.springer.com/article/10.1007/s40314-026-03905-z). [Chan et al.](https://doi.org/10.1107/S0108768110037055) discuss independent diffraction evidence for the aspirin I/II distinction. The original potential is [MACE-OFF23](https://github.com/ACEsuit/mace-off).

## Limits

This reanalysis uses the archived MACE endpoints. The one-step check is a numerical sensitivity calculation. No new minimizations, barriers or free energies enter the rates. The thresholds were evaluated on these pairs, and multiple pairs share structures. Independent prediction/measurement validation on additional compounds and difficult disagreements, especially under disorder and changes of temperature, remains open.

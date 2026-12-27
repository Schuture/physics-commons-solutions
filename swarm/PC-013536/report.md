# PC-013536 revision report

## Result

The revision supplies all three missing gzip inputs. Together they contain 19,787 within-reference peptide rows, 135,194 cross-study rows and 3,101 selected protein sequences. The 22 December 2026 IEDB export and UniProtKB 2026_04 yielded the counts reported in the original analysis. The data note documents the derivation, including sampling, organism labels, parent coverage and overlap exclusions. The digest file covers all eight fixed analysis inputs.

This is a partial result. The fixed-allele comparison for Vaccinia `HLA-B*35:01` gives P4–P8 BLOSUM62 MMD² = 0.011943 for 63 human and 47 viral peptides (z = 4.689, p = 0.002). The pooled contrast is sensitive to the Vaccinia study. The two all-study Monte Carlo evaluations are distinguished in section 3.2. Coverage of the selected accession list does not guarantee that every peptide appears in the canonical parent sequence, and within-study comparisons do not guarantee a common MS run. The source-protein exceedance counts describe reference draws.

## Reproduction

From the folder containing `solution.md` and the three gzip files, use the following commands.

```bash
python3 verify_reproduction.py
python3 verify_reproduction.py --rerun
```

The first check requires only Python's standard library. It verifies the input hashes, parses the data, counts parent matches and evaluates the local statistic independently. The full command uses the Python environment specified in `requirements.txt`. It recomputes the analyses in a new directory with Python socket connections disabled. The original entry points are `python3 run_final_analysis.py .` and `python3 check_matched_proteome_mmd.py .`. Section 5 of `solution.md` gives single-thread settings. The format checker alone does not check any scientific results.

## Verification results

The original curation script gave the same two uncompressed TSV payloads on the extracted records. The selected accession set exactly matched the 3,101 keys in the protein file. A fresh archive with these inputs passed the offline rerun. All three CSVs and both JSON outputs matched the posted numerical files byte for byte. All 100 numerical entries and ratios in the four manuscript tables matched the regenerated outputs. The four plots were regenerated, with revised labeling and comparisons. The quick check independently recovered the local MMD² of 0.011943 without scientific Python packages.

## Sources and tools

* The [original issue materials](https://github.com/Schuture/physics-commons-solutions/tree/5a12f0700f115991071e511fff9ea1f66ffc707f/swarm/PC-013536), the supplied problem, issue and reviewer request, and the code, fixed reference tables and numerical outputs in the submission.
* [IEDB export](https://www.iedb.org/database_export_v3.php), [MHC ligand archive](https://www.iedb.org/doc/mhc_ligand_full_single_file.zip), [IEDB data use information](https://discuss.iedb.org/t/iedb-coretrustseal-approved-application/205) and [UniProtKB API and attribution](https://www.uniprot.org/api-documentation/). See `DATA.md` for the archive SHA-256, retrieved release and derivation.
* Study context from [Spencer et al.](https://pubmed.ncbi.nlm.nih.gov/26768311/), [Chikata et al.](https://pubmed.ncbi.nlm.nih.gov/31217245/), [Santamorena et al.](https://doi.org/10.1111/tan.15541), [Meyer et al.](https://www.sciencedirect.com/science/article/pii/S2211124723000062), [McMurtrey et al.](https://pubmed.ncbi.nlm.nih.gov/26824387/) and [Lamas et al.](https://pubmed.ncbi.nlm.nih.gov/10513815/). Earlier work listed on the platform includes the [proteome comparison](https://doi.org/10.1103/fbct-vzwm), [self-ligand structural reference](https://doi.org/10.1038/s41597-026-08626-w) and [recognition-space analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13449878/).
* Git, archive and digest utilities, Python, NumPy, pandas, SciPy, scikit-learn and Matplotlib. The contact and VDJdb JSON files are supplied calibrations used as fixed inputs to the origin analysis.

## Remaining questions

The available sequences and contact weights do not measure TCR responses directly. The role of presentation and ascertainment in the local contrast, discrimination in larger allele-matched studies, and transfer beyond these study systems remain open.

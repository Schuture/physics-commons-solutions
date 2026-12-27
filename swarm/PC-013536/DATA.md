# Data and provenance

The three gzip files beside the analysis scripts are the inputs to use. They contain the peptide records and protein sequences themselves. [SHA256SUMS](SHA256SUMS) covers the bytes of those files and the five other fixed input files. The scripts read gzip directly. Preserve row order when reproducing the sampling.

## What is included

| File | Contents | Consumer |
| --- | --- | --- |
| `matched_ms_peptides_curated.tsv.gz` | 19,787 within-reference HLA-I MS records of lengths 8–11 across 9 reference/allele groups | Both analysis scripts |
| `cross_study_9mer_curated.tsv.gz` | 135,194 human MS, foreign MS and foreign non-MS 9-mer records, distinguished by `source_set` | `run_final_analysis.py` |
| `source_proteins.json.gz` | JSON object mapping 3,101 UniProtKB accessions to uppercase amino-acid strings | Both analysis scripts |
| `BLOSUM62.txt`, `aa_scales/aaindex1.txt`, `aa_scales/aaindex3.txt` | Substitution matrix, physicochemical scales and contact energies | `scales.py`, used by both scripts |
| `tcr_contact_weights.json`, `vdjdb_recognition_metric.json` | Previously computed contact and substitution weights, structure identifiers and epitope list | `run_final_analysis.py` |

The calibration JSONs are fixed inputs inherited from the posted materials. Recomputing their upstream PDB or VDJdb fits is outside the offline rerun. The primary comparison on the P4–P8 core uses uniform weights on those five positions. Neither the raw structure files nor a VDJdb download is needed to repeat the peptide-origin tests.

| Cross-study arm | Data rows | Distinct (allele, sequence) pairs within arm |
| --- | ---: | ---: |
| `human_ms_benign` | 113,741 | 113,741 |
| `foreign_ms` | 1,976 | 1,796 |
| `foreign_nonms` | 19,477 | 16,639 |

The 1,796 foreign MS pairs comprise 701 viral, 193 bacterial and 902 parasite pairs before analysis-specific overlap exclusions. File sizes in bytes are 530,595 (matched TSV), 1,515,212 (cross-study TSV) and 1,309,412 (protein JSON), all compressed.

## Peptide tables

The source was the [Immune Epitope Database export](https://www.iedb.org/database_export_v3.php), [MHC ligand full, single-file ZIP](https://www.iedb.org/doc/mhc_ligand_full_single_file.zip). The server reported `Last-Modified: Tue, 22 Dec 2026 22:35:01 GMT`. The retrieved archive contained `mhc_ligand_full.csv` and had 331,374,903 bytes. Its SHA-256 was

```text
2ec48ac78dbe9883e35bdea415180658c2383d92a9edadc7b2eb7d032c3c4c06
```

These tables are filtered and reformatted records. Credit goes to the [IEDB](https://discuss.iedb.org/t/iedb-coretrustseal-approved-application/205) and the original studies identified by `ref_id` and `pmid`. The following distinctions matter for interpreting the counts.

* `extract_iedb.py` selects positive class I linear peptides with neither modification field set, canonical amino acids, length 8–11 and two-field HLA-A, HLA-B or HLA-C labels. Its **initial** screen includes method strings containing “mass spectrometry”, “ligand presentation”, “elution” or “cellular MHC” (case-insensitive). It screens references and alleles for at least 20 human and 5 candidate nonhuman records across those lengths. For cross-study data it selects the top 12 alleles by candidate foreign counts in these groups plus the explicit list in the script.
* `curate_data.py` restricts the MS arms to methods containing “mass spectrometry” and applies keyword-based source filters to species and source organism. `org_cls` denotes the coarse extraction class and `tax_grp` the curated group. Neither independently verifies origin. The matched table retains all lengths for reference/allele groups with at least 15 human and 5 foreign 9-mers after deduplication within taxonomic group.
* `in_human_ms_self` marks foreign sequences also present in the cross-study human pool or the human 9-mers from the initial matched set after curation. Its reference is restricted to length 9. It flags potential ambiguity and does not establish the organism that supplied a particular molecule. The precise exclusions differ by analysis (see [§2 of the solution](solution.md#2-design-and-methods)).
* The cross-study name `human_ms_benign` is a historical field value. It includes matched references and otherwise requires an empty disease field or one of `none`, `healthy`, `normal`. This includes, for example, 4,851 rows labeled melanoma. `foreign_nonms` is an assay comparator only. Within each arm the analysis keeps the first instance of each allele/peptide pair, so row counts and unique pair counts can differ.
* Both TSVs have a single header row. `allele` and `mhc_evidence` describe the restriction and evidence, `seq` the peptide, `mol_parent_iri` the parent protein identifier, and `assay_method` the assay. Study/allele matching cannot establish that two peptides came from the same specimen or run.

## Parent proteins

The [UniProt Consortium](https://www.uniprot.org/) supplies the [UniProtKB data](https://www.uniprot.org/api-documentation/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The snapshot is a subset converted from FASTA to JSON, with headers reduced to accessions. The sequences were obtained through the UniProtKB stream endpoint on 26 December 2026. All batches returned release `2026_04`.

`fetch_source_proteins.py` takes the 9-mer records before the study exclusion and strips isoform suffixes from parseable parent accessions. It uses the original coarse `org_cls` field. The foreign accessions selected in this snapshot are viral. The parasite and bacterial rows are classified as `other_nonhuman` at that step. Human parents are sampled without replacement from accessions in order of first appearance (NumPy `default_rng(42)`).

The download returned all 101 selected viral and 3,000 sampled human accessions (from 5,142 human candidates). Some ligands lack a usable accession. Even when a parent is available, it can differ from the experimental strain or isoform. The quick check counts both linkage and verbatim inclusion in the linked sequence. For Vaccinia `B*35:01` these counts are 47 and 44 out of 47. The original analysis uses the parent assignments as supplied. These windows serve as composition references, with no guarantee of exact peptide provenance.

## Optional upstream rebuild

The offline instructions in [§5](solution.md#5-offline-reproduction) start from the included files. The commands below instead document how to derive them from the exact ZIP and an online UniProtKB release. Use a new directory with the ZIP already downloaded, named as below. In the following commands, `rebuild` is relative to the folder containing the analysis scripts.

```bash
python3 extract_iedb.py rebuild/mhc_ligand_full_single_file.zip rebuild
python3 curate_data.py rebuild
python3 fetch_source_proteins.py rebuild
```

The ZIP URL is mutable. Compare its digest first. A different database release, row order or library version can change the result. To compare the uncompressed payloads of corresponding files even if gzip headers differ, use

```bash
for name in matched_ms_peptides_curated.tsv.gz cross_study_9mer_curated.tsv.gz source_proteins.json.gz
do
    cmp <(gzip -dc "$name") <(gzip -dc "rebuild/$name") || exit 1
done
```

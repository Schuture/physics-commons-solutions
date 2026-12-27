# PC-013536 | Presented self and foreign peptides in T-cell recognition space

**Partial result.** In the Vaccinia study, the 63 human and 47 viral 9-mers assigned to `HLA-B*35:01` differ in sequence at positions likely to face the T-cell receptor (P4–P8 BLOSUM62 MMD² = 0.011943, permutation p = 0.002). Pooling seven study–allele groups also reveals a difference, but removing the Vaccinia study leaves little evidence of one. None of seven balanced P4–P8 classifiers detects above-chance discrimination at the 5% level when predicting held-out studies. This is evidence for local structure in a sequence proxy. The degree of separation under actual T-cell recognition remains open.

## 1. What the comparison tests

The problem asks about host and foreign peptides **displayed by the same allele**. The primary comparisons use mass-spectrometry (MS) ligand records from the same publication and HLA allele. We then ask how sensitive the pooled result is to any one study and whether classifiers transfer across studies.

Earlier work on the platform addresses shared sequence statistics of [host and pathogen proteomes](https://doi.org/10.1103/fbct-vzwm), a structural reference for [predicted self ligands](https://doi.org/10.1038/s41597-026-08626-w), and evidence for [local recognition patterns and cross-recognition of dissimilar sequences](https://pmc.ncbi.nlm.nih.gov/articles/PMC13449878/). Here both origins are represented by MS observations. We approximate recognition similarity using residues likely to face the T-cell receptor (TCR). We do not observe receptor responses to the two populations.

## 2. Design and methods

### 2.1 Records and sampling

[DATA.md](DATA.md) identifies the IEDB export, the three curated files, the filters and the UniProtKB sample. The primary analysis uses positive, linear, unmodified canonical 9-mers with a two-field human HLA-I restriction and “mass spectrometry” in the assay method. The initial extraction screen is broader. The final group is defined by `ref_id` and `allele`. Shared reference and allele do **not** guarantee identical specimens, MS runs, expression levels or ascertainment.

Four studies supply the seven viral groups. They are [Spencer et al.](https://pubmed.ncbi.nlm.nih.gov/26768311/) (Vaccinia), [Chikata et al.](https://pubmed.ncbi.nlm.nih.gov/31217245/) (HIV-1), [Santamorena et al.](https://doi.org/10.1111/tan.15541) (HCMV) and [Meyer et al.](https://www.sciencedirect.com/science/article/pii/S2211124723000062) (SARS-CoV-2). These include experimental presentation systems. In particular, Meyer et al. used antigen-expressing cell lines. We retain the original exclusion of the [Lamas et al. binding study](https://pubmed.ncbi.nlm.nih.gov/10513815/) from the within-study analysis.

Within each group we count each sequence once, prioritizing the human label in a tie. For the distribution tests we use all viral sequences and sample up to `max(100, 5 × viral count)` human sequences without replacement (pandas seed 42). Each group contributes equal numbers per class to the separate balanced classifier analysis.

In the separate [McMurtrey et al.](https://pubmed.ncbi.nlm.nih.gov/26824387/) parasite comparison, 19 of 59 foreign-labeled 9-mers match human sequences in that cohort, and 18 more match the wider human MS reference. Removing both sets leaves 22. This explains why the post-deduplication field `n_foreign_shared_human_excl` is 18. Cross-study virus and bacterium comparisons remove same-allele human overlaps.

### 2.2 Recognition proxy and test

The bundled contact table assigns 95.4% of the 4.5 Å heavy-atom pair weight to P4–P8 in a panel of 47 TCR–peptide–HLA structures (`tcr_contact_weights.json`, `cutoffs → 4.5 → weight_by_count`). This motivates the five-position core. It does not show that sequence similarity uniquely determines TCR recognition. We weight P4–P8 equally and omit other positions in the primary analysis. P2/P9 provide an anchor comparison. We also use the supplied contact and VDJdb weights, which include positions outside the core, in sensitivity analyses.

For peptides \(x,y\) and BLOSUM62 matrix \(B\), define

$$
D^2(x,y)=\frac{1}{5}\sum_{i=4}^{8}
[B(x_i,x_i)+B(y_i,y_i)-2B(x_i,y_i)],\qquad
K(x,y)=\exp[-D^2(x,y)/(2\sigma^2)].
$$

The bandwidth is the median positive off-diagonal distance \(D\). The usual unbiased estimator of squared maximum mean discrepancy (MMD²) adds the two within-class mean similarities, excluding diagonal pairs, and subtracts twice the cross-class mean. The estimate can be negative.

For a statistic \(T\) and \(N\) permutations, the code reports \(z=(T-\bar T_{\rm perm})/s_{\rm perm}\) and the upper-tail fraction \((1+\#\{T_b\ge T\})/(1+N)\). The main within-study and pooled 9-mer tests use 1,000 permutations, preserving each study–allele group's label counts. The sensitivity and cross-study MMD tests use 500. These p-values are nominal. Related peptides or differential reporting can compromise exchangeability under the null.

For classification, features include per-position Atchley factors, principal components of AAindex scales, averaged physicochemical properties or amino-acid indicators. The code standardizes descriptor scales across amino acids before positional weighting. It centers the balanced pooled features within cohort using unlabeled observations, including the held-out cohort's own feature means. Leave-one-study-out (LOSO) evaluation fits on three studies and pools predictions from the four test folds for one ROC AUC. This tests transfer with access to the target cohort's feature distribution. The alternative five-fold split keeps connected components of sequences linked by at most three substitutions together, and can place the same study in training and testing.

## 3. Results

### 3.1 Within-study, fixed-allele tests

The primary results come from [tier1_cohorts.csv](results/tier1_cohorts.csv) and `tier1_per_cohort` in [final_summary.json](results/final_summary.json). Human counts give the number used in the distribution test. The last row is excluded from the viral pool.

| Source | HLA | Human | Foreign | Core BLOSUM62 z | p | Anchor z |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Vaccinia | `A*01:01` | 100 | 19 | 0.302 | 0.34965 | −0.913 |
| Vaccinia | `B*35:01` | 63 | 47 | **4.689** | **0.00200** | 0.811 |
| Vaccinia | `B*45:01` | 70 | 31 | 2.703 | 0.01199 | 19.554 |
| HIV-1 | `C*12:02` | 100 | 10 | 0.670 | 0.21778 | −0.507 |
| HCMV | `A*11:01` | 170 | 34 | −0.800 | 0.79321 | 8.814 |
| SARS-CoV-2 | `A*02:01` | 100 | 16 | −0.702 | 0.75225 | 0.199 |
| SARS-CoV-2 | `A*03:01` | 100 | 6 | 0.636 | 0.23876 | −0.839 |
| *T. gondii* | `A*02:01` | 19 | 22 | 0.205 | 0.38661 | 2.530 |

The strongest local core result is Vaccinia `B*35:01`. It has a much weaker anchor contrast (p = 0.14086). In the same cohort the Atchley core statistic changes from z = 3.246 (p = 0.00599) to 1.483 (p = 0.08891) after removing a linear association with the core composition proxy in §3.3. For `B*45:01`, the strong anchor signal and multiple comparisons warrant caution.

### 3.2 Pooling, omissions and held-out prediction

The `tier1_viral_loso_mmd` block compares all seven groups with subsets omitting entire studies. These are distribution tests on the remaining peptides, separate from the held-out predictions below.

| Study omitted | Human | Viral | Core BLOSUM62 z | p | Anchor z |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 703 | 163 | 4.203 | 0.00100 | 3.941 |
| Vaccinia | 470 | 66 | −0.208 | 0.54845 | 4.960 |
| HCMV | 533 | 129 | 5.136 | 0.00100 | 3.058 |
| SARS-CoV-2 | 503 | 141 | 4.450 | 0.00100 | 5.382 |
| HIV-1 | 603 | 153 | 4.013 | 0.00100 | 4.399 |

The posted issue paired values from two Monte Carlo evaluations. For all seven groups, both give MMD² = 0.003350. The omission analysis gives **z = 4.203, p = 0.00100**. The region analysis (`tier1_pooled_regions → tcr_core_p48`) gives **z = 4.252, p = 0.00200** from a different segment of the seeded permutation stream. They use the same data. After removing Vaccinia, the core estimate is −0.000209, whereas the anchor difference persists (p = 0.00200).

![Region-specific discrepancies and the change when omitting each study](results/fig1_tier1_loso_regions.png)

The balanced comparison uses 163 human and 163 viral observations. The following are the paired AUCs and within-cohort permutation tests from `tier1_p48_balanced_models` (30 permutations for each tree model and 100 otherwise).

| P4–P8 representation and model | LOSO AUC | LOSO p | Cluster split AUC |
| --- | ---: | ---: | ---: |
| Atchley, logistic regression | 0.5535 | 0.0891 | 0.5556 |
| Atchley, radial kernel SVM | 0.5497 | 0.1089 | 0.5912 |
| Atchley, random forest | 0.5293 | 0.3226 | 0.5694 |
| Atchley, histogram gradient boosting | 0.5502 | 0.1613 | 0.5777 |
| AAindex PCA, logistic regression | 0.5049 | 0.4752 | 0.5350 |
| Physicochemical means, logistic regression | 0.4527 | 0.8614 | 0.5349 |
| One-hot, logistic regression | 0.4752 | 0.6931 | 0.5709 |

The region analysis repeats the Atchley logistic test on the same core features. It gives the same LOSO AUC of 0.5535 with p = 0.0990 from another 100 permutations. Its anchor-only model reaches LOSO AUC 0.6416 (p = 0.0099). A pooled core discrepancy and weak across-study prediction are compatible if the difference depends on the cohort. A non-significant classifier test cannot establish equivalence.

The unbalanced boosting audit (`tier1_unbalanced_hgbt_leakage_audit`, including the parasite group) gives AUC 0.6059 against a stratified permutation mean of 0.5969 (p = 0.4194). This illustrates why we balance within cohort.

The `tier1_sensitivity` block also reports a pooled P4–P8 z of 2.974 (p = 0.00798) after retaining one peptide per cohort, class and protein identifier, and 3.831 (p = 0.00399) after excluding epitopes listed in the supplied VDJdb file. The 10-mer analysis uses **P4–P9**, with 65 viral and 227 human observations (z = 2.970, p = 0.00599). Only 11 viral observations remain after omitting Vaccinia (z = 0.440, p = 0.29741).

### 3.3 Parent-protein comparison and composition

[matched_proteome_mmd.json](results/matched_proteome_mmd.json) is the size-matched comparison. For each viral cohort, the companion script fixes the eluted bandwidth and draws the observed numbers of human and viral 9-mers from the available parent proteins. It omits that arm's observed sequences, uses at most the first 500 sorted human accessions and samples at most 60 eligible windows per human protein. Raw draws sample window indices without replacement. Anchor matching avoids reusing a sequence within an arm and tries the observed P2/P9 pair, then P9, then the full remaining pool. Matching can therefore be approximate.

| Vaccinia allele | Eluted MMD² | Raw mean ± SD | ≥ eluted | Anchor-matched mean ± SD | ≥ eluted |
| --- | ---: | ---: | ---: | ---: | ---: |
| `B*35:01` | 0.011943 | 0.003943 ± 0.003559 | 7/200 | 0.003626 ± 0.002270 | 0/200 |
| `B*45:01` | 0.009093 | 0.004224 ± 0.004249 | 24/200 | 0.004802 ± 0.003949 | 26/200 |

The JSON fields `p_raw_ge_eluted` and `p_anc_ge_eluted` are empirical fractions. Zero exceedances in 200 draws do not establish a zero tail probability. Both rows use all available human peptides. In the five cohorts requiring human subsampling, filtering out nonviral foreign rows before sorting changes the order of tied rows and the selected human subset. For example, Vaccinia `A*01:01` gives 0.001499 in the main script and 0.000829 in the companion. Each source comparison uses the companion's own `eluted_mmd2`. The legacy `source_proteome_null.mmd_bl_p48_anc_matched` in `final_summary.json` used replacement and is superseded.

All 47 viral `B*35:01` peptides have a retrieved parent accession, but only 44 occur verbatim in the corresponding canonical sequences. The human parents are also a sample. The observed contrast with these reference windows does not identify an effect of presentation alone.

The GC123 **proxy** assigns each amino acid the mean fraction of G or C over its synonymous standard-code codons, with equal weights. It measures amino-acid composition without observing nucleotide sequences. For this calculation the main script takes at most 100 windows per human protein, removes observed sequences and averages over the first 5,000 remaining windows in each arm, or all if fewer. Across seven cohorts the viral-minus-human changes in the full eluted 9-mer proxy and in the parent proxy correlate at r = 0.8826 (`tier1_codon_gc_corr`). The nominal Pearson p = 0.0085 treats cohorts as independent, although they come from only four studies. This is a descriptive association. Among 17 cohort-centered P4–P8 features the proxy has Cliff's δ = −0.1727 and Benjamini–Hochberg q = 0.00996 (`tier1_p48_univariate`).

![Composition proxy in eluted peptides and parent windows, with each point labeled by allele](results/fig2_codon_gc_mechanism.png)

### 3.4 Cross-study and assay checks

The [cross-study table](results/tier2_multiallele.csv) uses an additional human sample weighted toward the foreign sets' marginal P2 and P9 frequencies. In each allele the distribution test uses at most 400 of those human peptides. The bacterial P4–P8 contrasts include `A*02:01` (43 bacterial, z = 5.770, p = 0.002) and `C*03:04` (46 bacterial, z = 4.692, p = 0.002). Human and foreign observations can come from different studies. The latter allele's anchor-only AUC of 0.3249 also warns of imperfect matching. These are exploratory comparisons.

The right panel below uses `tier2_lopo_A0201_p48`. For each held-out species the classifier trains on other viral and bacterial peptides and 2,100 human peptides, then compares that species with the same 900 held-out human peptides. The intervals use 500 class-stratified bootstrap samples of the test predictions. They condition on the fitted model and do not measure study-to-study uncertainty.

![Transfer across pathogens and the anchor comparison](results/fig3_tier2_lopo_anchor.png)

The [assay audit](results/tier4_cross_assay.csv) keeps the `A*02:01` human MS reference fixed. Within the specified motif subset (P2 in LMIVQT and P9 in VLIA), each comparison uses 1,000 human peptides and 200 viral peptides. Cluster-split P4–P8 logistic AUC is 0.5564 for MS viral records and 0.7713 for non-MS viral records. The latter comparison mixes assay types and can also change the pathogen composition. It cannot answer the natural presentation question. These data do not isolate a causal assay effect.

![Classifier and physicochemical comparisons by assay](results/fig4_cross_assay_bias_audit.png)

In this figure, *n* counts the foreign peptides for each human comparison and the peptides per arm for the viral assay comparison. “Canon” denotes the P2/P9 motif. The 14% for *T. gondii* is the motif fraction in the full eligible set from PMID 42402043 before sampling (`motif_audit_A0201`).

## 4. What remains open

The clearest fixed-allele contrast is from one study. Study, virus and allele covary, and the records need not cover every peptide displayed. Effects of processing, source composition, model system, allele assignment, MS detection and reporting remain entangled. Only 66 viral observations remain outside the Vaccinia study. With four study folds, the analysis supplies no general upper bound on discrimination. Direct recognition assays or validated three-dimensional peptide–MHC features on larger, comparably sampled panels, particularly with the same allele repeated across studies, are still needed.

## 5. Offline reproduction

Use the folder containing this file as the working directory. The three required inputs are included directly as `source_proteins.json.gz`, `matched_ms_peptides_curated.tsv.gz` and `cross_study_9mer_curated.tsv.gz`. No data downloads or upstream preparation are part of the following steps.

**Quick check.** With standard Python 3, verify all input SHA-256 hashes, inspect row and accession counts and independently recompute the `B*35:01` core MMD² from the peptide table and BLOSUM62.

```bash
python3 verify_reproduction.py
```

**Full check.** Use an environment with the packages in [requirements.txt](requirements.txt) already installed. The tested interpreter was CPython 3.10.19 on Linux x86-64. The wrapper limits numerical libraries to one thread, uses a fresh temporary directory with only the input files and analysis code, blocks Python socket connections, runs both scripts, compares all five numerical files with [results/](results/) and checks that four figures were generated.

```bash
python3 verify_reproduction.py --rerun
```

In the tested environment this procedure reproduced all three posted CSVs and both JSON outputs byte for byte. The revised composition plot omits the unequal-size parent z-scores. The table in §3.3 gives the size-matched comparison. To retain the regenerated files while preserving the reference results, append `--save-to reproduced` to the full check. Choose a directory name that does not yet exist.

**Direct rerun.** The original two entry points below overwrite the outputs in `results/`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0
python3 run_final_analysis.py .
python3 check_matched_proteome_mmd.py .
```

The main simulation uses NumPy seed 20261227 and the companion uses 42. The order of random draws matters. The CSV files store rounded values. The verifier compares their fields exactly and allows floating-point roundoff in JSON values (relative tolerance 1e−10, absolute tolerance 1e−12). PNG rendering can vary with font and library versions. [DATA.md](DATA.md) documents the separate, optional upstream steps and the boundary between fixed reference inputs and recomputed statistics.

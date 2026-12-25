# PC-013536: Do Presented Self and Foreign HLA-I Peptides Separate in T-Cell Recognition Space?

## Verdict Summary (`result`, scoped to human HLA-I 9-mer/10-mer LC-MS ligands)

Naturally presented (mass-spectrometry-eluted) human self and foreign HLA-I ligands exhibit **substantial overlap** in T-cell receptor (TCR)-facing recognition space (`P4–P8`), with **no detectable universal cross-pathogen or cross-study separation** among modern infected-cell viral LC-MS cohorts once study, assay, anchor-position, prevalence-fingerprint, and codon-GC biases are controlled. However, **localized, allele- and pathogen-specific separation does occur**—most prominently in AT-rich Vaccinia virus presented by `HLA-B*35:01` (`P4–P8` BLOSUM62 MMD² `z = +4.689`, `p = 0.0020`, exceeding sample-size-matched raw and anchor-matched Vaccinia source-proteome draws at `p = 0.035` and `p < 0.005`, respectively)—and across the 7 viral within-study cohorts the eluted **full 9-mer (`P1–P9`)** codon-GC123 shift tightly tracks the exact UniProt source-proteome GC123 shift (`Pearson r = +0.883`, `p = 0.0085`; independent full-human-pool check gives `P1–P9 r = 0.9114, p = 0.0043` and pure `P4–P8 r = 0.9500, p = 0.00105`). We additionally quantify **four major methodological confounders** (cross-assay hydrophobicity/aromaticity bias, non-canonical motif deconvolution artifacts, prevalence-fingerprint leakage in unbalanced tree models, and spliced/unidentified non-human mislabeling) that inflate naive apparent separation to `AUC = 0.71–0.85`.

---

## 1. Relation to Prior Literature (all opened and verified)

- **Mandl, Melichar, Au-Yeung, Textor & Klein (2026), *Nature Reviews Immunology*, `PMC13373757` (`10.1038/s41577-026-01305-2`)** — poses the open question ("far non-self" vs "near non-self"): whether *actually eluted* self and pathogen-derived MHC ligands differ systematically in TCR-relevant features beyond raw proteome comparisons.
- **Mayer, Levine, Russo, Marcou, Bialek & Greenbaum (`arXiv:2212.12049v2`, Apr 2025; published in *PRX Life* 2026 as `10.1103/fbct-vzwm`, "How different are self and nonself?")** — built translationally invariant MaxEnt models on *in silico* proteome 9-mers (and NetMHCpan-predicted binders) and found $D_{\mathrm{KL}} \approx 0.2$ bits for human viruses vs human proteome, bacteria $\lesssim 1.0$ bit, and larger divergence for AT-rich *P. falciparum*. Did **not** analyze naturally MS-eluted HLA-I ligands, matched infected-cell cohorts, or TCR-facing vs anchor-position decomposition.
- **Buytenhuijs, Schröder & Textor (2026), *Immunological Reviews*, `PMC13449878` (`10.1111/imr.70152`)** — argues TCR recognition shape space is multispecific and non-convex; did not test separation by peptide origin.
- **Balogh, Tóth, Koncz & Manczinger (2026), *Scientific Data*, `10.1038/s41597-026-08626-w`** — structural predictions of self peptides only (no foreign arm).
- **Bichmann et al. (2025), *J Immunother Cancer* / `PMC12406853`** — HLA Ligand Atlas DIA benign self-peptide reference only.
- **Silveira et al. (2025), bioRxiv `10.1101/2025.09.08.674516` ("Chasing the Bigfoot")** — *(abstract/metadata consulted; full HTML returned HTTP 429)* compared 106 HLA Ligand Atlas benign self `HLA-A*02:01` peptides against 247 IEDB viral epitopes using modeled pMHC electrostatic features and reported XGBoost `AUC = 0.84`, `F1 = 0.87`. That cross-source comparison motivates our Tier-4 cross-assay bias audit below.
- **Calis et al. (2013), *PLoS Comput Biol*** — showed P4–P6 bulky/aromatic residues predict T-cell *immunogenicity* among epitopes (different question from eluted self vs foreign origin, but informs our univariate descriptors).

---

## 2. Data Extraction, Curation, and Recognition-Space Construction

### 2.1 Source data (`extract_iedb.py`, `curate_data.py`, `fetch_source_proteins.py`)
We streamed the complete IEDB `mhc_ligand_full_single_file.zip` (snapshot dated 2026-12-22; **6,466,532** rows; **1,207,238** unmodified canonical 8–11-mer HLA-I MS+ rows). Filtering strictly to `mass spectrometry` in `Assay | Method`, unmodified linear canonical 20-AA peptides, exact 4-digit `HLA-[ABC]*XX:XX` restriction, and bona fide pathogen taxonomy (removing `unidentified`, vertebrates, synthetic/contaminant entries) yielded:

- **Tier 1 (Primary — strict within-study, same-MS-experiment matched 9-mers)**: Excluding Lamas et al. 1999 (`PMID 10513815`, a binding-stabilization study, verified by PubMed abstract), **7 modern infected-cell viral LC-MS cohorts** across **4 independent studies (2015–2024)** and **7 HLA-I alleles** (`163` unique viral vs `703` cohort-subsampled human 9-mers; full human pools up to `6,762` per cohort):
  - Spencer et al. (2016), *Proteomics Clin Appl*, `PMID 26768311` (Vaccinia): `HLA-A*01:01` (`n_f=19, n_h=124`), `HLA-B*35:01` (`n_f=47, n_h=63`), `HLA-B*45:01` (`n_f=31, n_h=70`)
  - Chikata et al. (2019), *J Virol*, `PMID 31217245` (HIV-1): `HLA-C*12:02` (`n_f=10, n_h=6,762`)
  - Meyer et al. (2023), *Cell Rep*, `PMID 36656713` (SARS-CoV-2): `HLA-A*02:01` (`n_f=16, n_h=2,342`), `HLA-A*03:01` (`n_f=6, n_h=2,343`)
  - Santamorena et al. (2024), *HLA*, `PMID 38923358` (HCMV): `HLA-A*11:01` (`n_f=34, n_h=454`)
  - Plus **1 intracellular parasite cohort**: McMurtrey et al. (2016), *eLife*, `PMID 26824387` (*Toxoplasma gondii*, `HLA-A*02:01`, `59` foreign vs `19` human 9-mers, of which **37/59 = 62.7%** match human MS-eluted housekeeping peptides verbatim—e.g. Histone H2A/H2B, GAPDH, HSP70—leaving `n_f=22` after exclusion).
- **Tier 2 (Cross-study strict MS-only, multi-allele & multi-kingdom)**: **1,796** unique `(allele, seq)` pathogen MS-eluted 9-mers (**701 viral** across 11 alleles, **193 bacterial** across 10 alleles predominantly from Kalaora et al. 2021 *Nature* `PMID 33731925`, **902 *T. gondii*** on `HLA-A*02:01` of which 843 are from Liang et al. 2026 `PMID 42402043`) vs **113,741** benign human MS-eluted 9-mers.
- **Tier 3 (Exact source-proteome null)**: 100% UniProt sequence retrieval for all **101/101** foreign source proteins and **3,000/3,000** sampled human source proteins (`source_proteins.json.gz`).
- **Tier 4 (Non-MS viral comparator)**: **16,639** unique `(allele, seq)` non-MS foreign 9-mers (`purified MHC` binding assays on `HLA-A*02:01`: competitive/direct radioactivity and fluorescence).

### 2.2 Recognition-space definitions (`compute_tcr_contacts.py`, `build_vdjdb_metric.py`, `scales.py`)
1. **Empirical TCR-contact weights from 3D crystal structures**: Across **47 non-redundant human HLA-I 9-mer TCR–pMHC crystal structures** (TCR3d, resolution ≤ 3.2 Å, 1 structure per unique epitope, downloaded from RCSB PDB), heavy-atom TCR contact fractions are **invariant** to cutoff (4.0, 4.5, 5.0 Å) and allele (`HLA-A*02` n=23 vs non-`A*02` n=24):
   - At 4.5 Å: `P1=0.0212, P2=0.0063, P3=0.0176, P4=0.2797, P5=0.2358, P6=0.1718, P7=0.0973, P8=0.1694, P9=0.0010` (**95.4% at `P4–P8`**, **0.7% at anchors `P2, P9`**).
2. **Authoritative physicochemical & contact-potential scales**: NCBI `BLOSUM62`, Miyazawa–Jernigan (1996) contact energy (`MIYS960101`, `aaindex3.txt`), Atchley et al. (2005) 5 orthogonal factors (PNAS Table 2), **AAindex1-PCA10** (SVD over 553 complete 20-AA scales in `aaindex1.txt`, explaining **89.1%** variance), and 16 biophysical descriptors (Kyte–Doolittle, Eisenberg, charge pH 7.4, |charge|, Grantham volume/polarity, Zimmerman bulkiness/pI, Hopp–Woods, Bhaskaran flexibility, Radzicka fractional area loss, aromaticity, H-bond capacity, basic, acidic, `FWYMLI` bulky fraction, and exact standard-code expected codon GC123 fraction).
3. **VDJdb-calibrated cross-reactivity metric**: Using VDJdb `2026-11-06` (`202,137` human MHCI 9-mer rows, `2,168` unique epitopes, `4,523` cross-reactive TRB clones, `1,884` unique same-TRB same-allele pairs capped at 20 pairs/clone), strict epitope-disjoint OOF AUC predicting same-TCR cross-recognition is `0.8594` (Hamming) / `0.8509` (position-weighted BLOSUM62; `P2=0.0482, P9=0.1691`). Against Hamming-matched hard negatives (`1,523` pos, `4,569` neg), BLOSUM62 gives `0.5224` and Atchley `0.5110`—consistent with the non-smooth shape space described in `PMC13449878`—with Atchley factor weights `[Polarity=0.284, SecStr=0.056, Size=0.244, Codon=0.080, Charge=0.336]`.

### 2.3 Key methodological safeguards in `run_final_analysis.py`
Two subtle pitfalls encountered during exploration were fixed before generating final numbers:
1. **No post-weighting `StandardScaler`**: Scaling columns *after* multiplying by $\sqrt{w_p}$ cancels low anchor weights (e.g., blowing `P2` from 0.6% back up to unit variance caused `1029834|HLA-B*45:01` AUC to jump erroneously from `0.544` to `0.917`). Final classifiers scale each AA factor once across the 20 amino acids *before* weighting, and we isolate **pure `P4–P8`** (zero anchor/flank columns) everywhere.
2. **Prevalence-fingerprint leakage prevention**: In unbalanced pooled cohorts, nonlinear trees can infer cohort identity from residual variance and predict cohort class ratio (`unbalanced HGBT` got `AUC = 0.606`, **but stratified-permutation null = `0.597`, `p = 0.419`**!). All pooled Tier-1 classifiers therefore use **strict 1:1 per-cohort balancing** with **cohort-stratified permutation nulls**.
3. **Equal-pool NN distances & unpaired anchor matching**: Nearest-neighbor distances `d_f2s`, `d_s2s`, `d_f2f` and balanced `k`-NN purity are averaged over 100 equal-size `(m vs m)` draws to eliminate finite-sample minimization bias. Tier-2 anchor matching uses unpaired marginal `(P2, P9)` importance weighting (verified via `AncChk AUC`).

---

## 3. Main Quantitative Results

### 3.1 Tier 1 — Per-cohort within-study matched LC-MS (`tier1_cohorts.csv`, `fig2`)

| Cohort (`ref\|allele`) | PMID | Virus / Species | $n_h$ / $n_f$ | `P4–P8` MMD-BL $z$ ($p$) | `P4–P8` MMD-At $z \to$ GCr $z$ ($p_{\text{GCr}}$) | `Anc` MMD-BL $z$ ($p$) | `P4–P8` LR AUC | `Anc` LR AUC | $\Delta\text{GC}$ elut / prot |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1029834\|HLA-A*01:01` | 26768311 | Vaccinia | 100 / 19 | +0.302 (0.350) | -1.523 → -1.116 (0.888) | -0.913 (0.880) | 0.364 | 0.464 | -0.052 / -0.086 |
| `1029834\|HLA-B*35:01` | 26768311 | Vaccinia | 63 / 47 | **+4.689 (0.002)** | +3.246 → +1.483 (0.089) | +0.811 (0.141) | 0.695 | 0.507 | -0.054 / -0.073 |
| `1029834\|HLA-B*45:01` | 26768311 | Vaccinia | 70 / 31 | **+2.703 (0.012)** | +0.749 → **+3.104 (0.009)** | **+19.55 (0.001)** | 0.544 | 0.836 | -0.087 / -0.060 |
| `1035634\|HLA-C*12:02` | 31217245 | HIV-1 | 100 / 10 | +0.670 (0.218) | +1.176 → +1.330 (0.102) | -0.507 (0.626) | 0.516 | 0.425 | +0.002 / -0.009 |
| `1048240\|HLA-A*11:01` | 38923358 | HCMV | 170 / 34 | -0.800 (0.793) | -0.485 → -0.563 (0.683) | **+8.81 (0.001)** | 0.497 | 0.655 | +0.052 / +0.017 |
| `1048660\|HLA-A*02:01` | 36656713 | SARS-CoV-2 | 100 / 16 | -0.702 (0.752) | -0.089 → +0.039 (0.434) | +0.199 (0.309) | 0.541 | 0.550 | -0.006 / -0.019 |
| `1048660\|HLA-A*03:01` | 36656713 | SARS-CoV-2 | 100 / 6 | +0.636 (0.239) | +0.440 → +0.822 (0.186) | -0.839 (0.816) | 0.597 | 0.064* | -0.020 / -0.020 |
| `1030030\|HLA-A*02:01` | 26824387 | *T. gondii* (excl. 37 shared) | 19 / 22 | +0.205 (0.387) | -0.570 → -0.137 (0.513) | +2.53 (0.030) | 0.521 | 0.677 | +0.017 / NA |

*\*Note: `nf=6` in 5-fold CV for anchors produces high variance.*

- **Exact sample-size-matched `(n_h, n_f)` source-proteome null (`matched_proteome_mmd.json`, 200 draws without replacement, fixed kernel bandwidth)**: *(Note: `check_matched_proteome_mmd.py` / `matched_proteome_mmd.json` supersedes the unused `source_proteome_null.mmd_bl_p48_anc_matched` field in `final_summary.json`, which sampled with replacement in `run_final_analysis.py:557` and inflated `B*35:01` to `z=49.353`.)*
  - `1029834|HLA-B*35:01` (Vaccinia): eluted `MMD² = +0.01194` vs raw proteome `+0.00394 ± 0.00356` (`p_raw>=elut = 0.035`) and anchor-matched proteome `+0.00363 ± 0.00227` (`p_anc>=elut = 0.000`, `< 0.005`). Thus `B*35:01` Vaccinia presentation **amplifies** `P4–P8` divergence ~3× beyond its source proteins, though GC123 residualization reduces Atchley MMD² from `z = +3.246 (p = 0.006)` to `z = +1.483 (p = 0.089)`.
  - `1029834|HLA-B*45:01` (Vaccinia): eluted `+0.00909` vs raw `+0.00422 ± 0.00425` (`p = 0.120`), anc `+0.00480 ± 0.00395` (`p = 0.130`).
  - All other 5 viral cohorts are indistinguishable from their raw and anchor-matched source proteomes (`p ∈ [0.215, 0.900]`).
- **Fisher combined (7 viral cohorts)**: `P4–P8` BLOSUM62 `p = 6.89e-3`, `PDB-4.5Å` `p = 5.90e-3`, `P4–P8` Atchley `p = 0.072`, `anchors P2/P9` `p = 1.24e-3`.
- **Codon-GC mechanism**: Across the 7 viral cohorts, eluted **full 9-mer (`P1–P9`)** codon `GC123` shift tracks UniProt source-proteome `GC123` shift with **`Pearson r = +0.883, p = 0.0085`** (AT-rich Vaccinia negative; GC-rich HCMV positive; SARS-CoV-2/HIV-1 near zero; independent full-human-pool verification by `ver-1` strengthens this to `P1–P9 r = 0.9114, p = 0.0043` and pure `P4–P8 r = 0.9500, p = 0.00105`). In pooled `P4–P8` univariate testing (17 features, BH-FDR), **`codon_gc123` is the ONLY FDR-significant feature** (`Cliff's δ = −0.1727`, `q = 9.96e-3`), whereas Kyte–Doolittle hydrophobicity (`δ = +0.1158`, `q = 0.180`), bulkiness (`q = 0.531`), charge (`q = 0.531`), `FWYMLI` (`q = 0.531`), and aromaticity (`δ = −0.0514`, `q = 0.531`) are non-significant.

### 3.2 Tier 1 — Pooled Region Decomposition, Leave-One-Study-Out & Balanced CV (`fig1`)

- **Region decomposition (7 viral cohorts, stratified permutations, 1:1 balanced CV)**:
  - `tcr_core_p48`: MMD-BL `z=+4.25 (p=0.002)`, MMD-At `z=+2.80 (p=0.008)`, MJ96 `z=+2.16 (p=0.044)`, Clust AUC `0.556 (p=0.158)`, LOSO AUC `0.553 (p=0.099)`, balanced 1-NN `0.551 (p=0.090)`, `d_f2s/d_s2s = 1.011`.
  - `tcr_pdb45`: MMD-BL `z=+5.65 (p=0.001)`, MMD-At `z=+2.25 (p=0.029)`, MJ96 `z=+3.18 (p=0.012)`, Clust AUC `0.570 (p=0.050)`, LOSO AUC `0.545 (p=0.208)`, balanced 1-NN `0.537 (p=0.114)`, `d_f2s/d_s2s = 1.008`.
  - `anchors_p29`: MMD-BL `z=+3.98 (p=0.001)`, MMD-At `z=+4.02 (p=0.001)`, Clust AUC `0.672 (p=0.010)`, **LOSO AUC `0.642 (p=0.010)`**, balanced 1-NN `0.564 (p=0.035)`, **`d_f2s/d_s2s = 1.790`**.
  - `flanks_p13`: MMD-BL `z=+4.89 (p=0.002)`, MMD-At `z=+1.67 (p=0.061)`, Clust AUC `0.496`, LOSO AUC `0.412`.
  - `vdjdb_blosum` (note 21.7% weight on P2+P9): MMD-BL `z=+8.00 (p=0.001)`, LOSO AUC `0.557 (p=0.069)`, 1-NN `0.591 (p=0.010)`.
  - `full_uniform` (22.2% weight on P2+P9): MMD-BL `z=+7.26 (p=0.001)`, LOSO AUC `0.558 (p=0.069)`, 1-NN `0.580 (p=0.010)`.
- **Leave-One-Study-Out (LOSO) pooled MMD² on pure `P4–P8`**:
  - All 7 cohorts (`n_h=703, n_f=163`): BL `z=+4.20 (p=0.001)`, At `z=+2.51 (p=0.017)`, At-GCr `z=+3.11 (p=0.013)`, Anc `z=+3.94 (p=0.001)`.
  - **Drop Vaccinia `26768311` (`n_h=470, n_f=66`)**: **BL `z=−0.21 (p=0.548)`, At `z=−0.29 (p=0.561)`, At-GCr `z=−0.07 (p=0.481)`**, while **Anc `z=+4.96 (p=0.002)`**.
  - Drop HCMV `38923358`: BL `z=+5.14`, At `z=+2.45`, Anc `z=+3.06`. Drop SARS-CoV-2 `36656713`: BL `z=+4.45`, At `z=+3.02`, Anc `z=+5.38`. Drop HIV-1 `31217245`: BL `z=+4.01`, At `z=+1.76`, Anc `z=+4.40`.
- **1:1 balanced multi-model/multi-space CV on pure `P4–P8` (7 combinations: Atchley × 4 model families + 3 other spaces × LogReg only; LOSO / Cluster-CV)**:
  *(Note: `Atchley/SVM-RBF` (`0.591, p=0.030`) and `Atchley/RF` (`0.569, p=0.032`) reach nominal `p ≈ 0.03` under cluster-disjoint CV where the same studies appear in both train and test, whereas **none** of the 7 combinations exceed chance under LOSO CV: `0.453–0.553`, all `p ≥ 0.089`.)*
  - `Atchley/LogReg`: Clust `0.556 [0.48,0.62] (p=0.089)` | LOSO `0.553 [0.49,0.61] (p=0.089)`.
  - `Atchley/SVM-RBF`: Clust `0.591 [0.53,0.65] (p=0.030)` | LOSO `0.550 [0.49,0.60] (p=0.109)`.
  - `Atchley/RF`: Clust `0.569 (p=0.032)` | LOSO `0.529 (p=0.323)`.
  - `Atchley/HGBT`: Clust `0.578 (p=0.065)` | LOSO `0.550 (p=0.161)`.
  - `AAindex1-PCA10/LogReg`: Clust `0.535 (p=0.267)` | LOSO `0.505 (p=0.475)`.
  - `PhysMean/LogReg`: Clust `0.535 (p=0.158)` | LOSO `0.453 (p=0.861)`.
  - `OneHot/LogReg`: Clust `0.571 (p=0.089)` | LOSO `0.475 (p=0.693)`.
- **Sensitivity & 10-mer replication**: PDB cutoffs `4.0 / 4.5 / 5.0 Å` give `z = +5.737 / +5.727 / +5.448` (`p = 0.002` each). Protein deduplication (1 peptide/protein): `n_h=683, n_f=126`, `z = +2.974 (p = 0.008)`. Excluding VDJdb epitopes: `n_h=703, n_f=148`, `z = +3.831 (p = 0.004)`. Viral 10-mers (4 cohorts, `n_h=227, n_f=65`): `z = +2.970 (p = 0.006)`, dropping to **`z = +0.440 (p = 0.297)`** without Vaccinia `26768311` (`n_f=11`).

### 3.3 Tier 2 — Cross-Study Strict MS-Only Multi-Allele & LOPO (`tier2_multiallele.csv`, `fig3`)

With unpaired `(P2, P9)` anchor-matched human sampling (`AncChk AUC ∈ [0.433, 0.555]` for all 8 viral alleles):
- **Viruses**: Significant `P4–P8` BLOSUM62 MMD² in `HLA-B*35:01` (`n=57`, `z=+4.378, p=0.002`, `dGC=−0.376`, 86% Vaccinia), `HLA-A*02:01` (`n=248`, `z=+3.674, p=0.002`, `LR=0.550→0.527`, `1-NN=0.494`, 39% Vaccinia), `HLA-B*27:05` (`n=46`, `z=+2.518, p=0.020`, `LR=0.576`, 67% Vaccinia), `HLA-B*07:02` (`n=97`, `z=+2.266, p=0.018`, `LR=0.581→0.530`), and marginal `HLA-A*24:02` (`n=65`, `z=+1.782, p=0.044`, Flu A/B); null in `A*01:01` (`z=+0.163`), `A*03:01` (`z=−1.231`), and `B*08:01` (`z=+0.651`).
- **Bacteria** (cross-study, Kalaora 2021 `PMID 33731925`, multi-allele melanoma, `statistically inferred` HLA assignment): Larger `P4–P8` separation in `HLA-A*02:01` (`n=43`, `z=+5.770, p=0.002`, `LR=0.656→0.685`, `1-NN=0.616`, well-matched anchors `AncChk=0.528`) and `HLA-C*03:04` (`n=46`, all `PMID 33731925`, `z=+4.692, p=0.002`, `LR=0.642→0.721`, **imperfect anchor matching `AncChk=0.325`**), consistent with larger prokaryote–eukaryote proteome divergence (`PRX Life` 2026), though not within-study controlled.
- **Leave-One-Pathogen-Out (LOPO) CV on `HLA-A*02:01` strict MS (pure `P4–P8` Atchley LR)**: Mean AUC = `0.525` (trained on vir+bact) / `0.536` (vir-only): *T. gondii* `0.532 [0.50,0.56]`, Vaccinia `0.458 [0.39,0.52]`, HCMV `0.498 [0.44,0.56]`, SARS-CoV-2 `0.592 [0.48,0.69]`, Flu B `0.415 [0.29,0.52]`, *F. nucleatum* `0.475 [0.35,0.61]`, Flu A `0.643 [0.52,0.75]`, HBV `0.585 [0.43,0.73]`.

### 3.4 Tier 4 — Cross-Assay & Data-Quality Bias Audit (`tier4_cross_assay.csv`, `fig4`)

Fixing the same `HLA-A*02:01` benign human MS pool (`n=1,000`):
- **MS viral vs MS human (`n=247`)**: `P4–P8 LR = 0.574 [0.53, 0.61]`, `HGBT = 0.591`, `δ_hydro = +0.017`, `δ_arom = +0.115`.
- **non-MS viral vs MS human (`n=247`)**: `P4–P8 LR = 0.724 [0.69, 0.76]`, `HGBT = 0.704`, `δ_hydro = +0.272`, `δ_arom = +0.240`.
- **Canonical-anchor viral (`n=200`)**: MS viral vs MS human gives `LR = 0.556 [0.52, 0.60]` (`δ_hydro = +0.072`, `δ_arom = +0.041`), whereas non-MS viral vs MS human jumps **+0.215 AUC** to **`LR = 0.771 [0.73, 0.81]`** (`δ_hydro = +0.344`, **4.8×**; `δ_arom = +0.284`, **6.9×**).
- **Direct viral-vs-viral control (`MS viral` vs `non-MS viral`, `n=247` each)**: **`LR = 0.659 [0.61, 0.71]`**, **`HGBT = 0.695`**, `δ_hydro = +0.273`—larger than MS viral vs MS human! *(Note: pathogen composition contributes roughly half of this unmatched `δ_KD=+0.273`—e.g. HCV/Ebola/HSV-1/HTLV-1 in non-MS vs HCMV/Flu in MS—yet independent pathogen-matched comparison by `ver-1` across `n=167` pairs spanning 9 shared viruses confirms cross-assay bias persists: `MMD z=+5.52, p=0.0020; δ_KD=+0.139, p=0.0285; δ_arom=+0.093, p=0.0938`, and within Vaccinia alone `MS=97` vs `non-MS=1312`: `δ_KD=+0.216, p=3.74e-4`.)*
- **Canonical motif audit**: `HLA-A*02:01` (`P2∈LMIVQT & P9∈VLIA`) holds for `76.4%` human MS, `89.5%` viral MS, `69.8%` viral non-MS, `83.1%` *T. gondii* `PMID 26824387`, but **only `14.0%`** of Liang 2026 *T. gondii* `PMID 42402043` (`n=843`), which yields `P4–P8 LR = 0.708`, `HGBT = 0.767`, and `Anch-LR = 0.853` against human MS. *(Note: `26824387` excl. shared leaves `n_1=23` in Tier-4, which filters against `A*02:01` benign human only, vs `n_f=22` in Tier-1, which filters against all alleles.)*
- **Spliced/unidentified audit**: `10,625` non-human-flagged IEDB 9-mer rows carry `species = "unidentified"` (e.g., cis/trans-spliced human peptides) and must be excluded.

---

## 4. What Remains Open & Weakest Step

- **Weakest step**: Small sample sizes in the non-Vaccinia within-study viral cohorts (`n_f = 6–34`, total `n_f = 66` when dropping `PMID 26768311`), which limits statistical power to detect weak universal effects (Hanley–McNeil 80% power, 1-sided `α = 0.05`: minimum detectable `AUC = 0.594` for `drop_26768311` `n=(66, 470)`, and `0.580` for 1:1 balanced `n=(163, 163)`), and the use of **sequence/physicochemical/substitution-matrix/VDJdb-calibrated recognition proxies** rather than explicit 3D pMHC electrostatic surface potentials or experimental TCR cross-reactivity assays across thousands of eluted ligands. Additionally, the bacterial MS cohorts (Kalaora 2021) are cross-study rather than within-study matched, and `fig2B` plots the reference `200 vs 200` raw-proteome MMD² `z`-score alongside variable-`n` eluted `z`-scores (the exact sample-size-matched comparison is in `matched_proteome_mmd.json` and Section 3.1).
- **Still open**: (1) Larger within-study infected-cell LC-MS cohorts across diverse viruses, intracellular bacteria, and parasites (especially matched on thymic self-presentation); (2) testing whether full 3D pMHC electrostatic/conformational-dynamics features (beyond P4–P8 physicochemical/BLOSUM62/Atchley/MJ96/AAindex1-PCA10 embeddings) yield generalizable cross-pathogen separation on strictly matched within-study LC-MS sets; (3) disentangling whether the Vaccinia `HLA-B*35:01` amplification (`+0.01194` vs `+0.00363` anchor-matched proteome) arises from differential viral-vs-host expression kinetics, immunoproteasome/ERAP processing, or MS detection bias.

---

## 5. Reproduction

From inside `submission/PC-013536/` (self-contained curated data, ~4.5 MB, no network needed, ~6–7 min single-threaded for `run_final_analysis.py`, ~5 s for `check_matched_proteome_mmd.py`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_final_analysis.py . && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 check_matched_proteome_mmd.py .
```

To regenerate the curated datasets from upstream raw sources (requires internet):
`extract_iedb.py` (from IEDB `mhc_ligand_full_single_file.zip`) → `curate_data.py` → `compute_tcr_contacts.py` (RCSB PDB + `tcr_complexes_data.tsv`) → `build_vdjdb_metric.py` (VDJdb `2026-11-06`) → `fetch_source_proteins.py` (UniProt REST API).

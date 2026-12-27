# PC-010855 · When do two molecular packings represent the same crystal form?

**Partial result.** On the 869 posted pairs, the input geometry rule R0 gives 32/276 false splits and 0/593 false merges. Applying identical cuts after a short energy minimization (R1) gives 27/276 and 1/593. Adding a 3.5 kJ/mol energy gate (R2) gives 55/276 and 0/593. Thus R2 gives **23 more false splits than R0 at the same observed false-merge count**.

**Label provenance.** Overlay, supercell VC-PWDF and energy cuts on DFT-relaxed structures assigned **680 of the 869 labels, including 535 of the 593 distinct pairs**. This criterion has the same form as R1/R2, with a different energy model and different thresholds. Those rates measure agreement with a proxy. On the 116 pairs with external form assignments (99 COD and 17 PV18), R0 and R1 both give 0/58 splits and 0/58 merges. R2 adds six splits. The other 73 pairs are controls labelled same by construction or audit.

## 1. What this tests

The question is whether a predicted packing and a diffraction structure of the same composition represent one form across conditions. A common potential might reduce the effect of thermal expansion or refinement differences. A remaining energy gap might suggest different local arrangements. But two finite-temperature forms can relax to similar structures, and incomplete relaxation can leave a gap within one form. The test here compares **decisions against recorded labels**. Neither a match nor a failure identifies a thermodynamic phase on its own.

[Sacchi et al. (2020)](https://doi.org/10.1039/D0CE00724B) examined disagreements between overlays and powder patterns. [Mayo et al. (2024), section 2.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11789164/) describe the joint use of overlays and variable-cell powder matching and the difficulty of polytypes. [Van de Streek & Johnson (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13439669/) discuss comparing structures before and after energy minimization. Even identifying [ideal periodic point sets up to isometry](https://link.springer.com/article/10.1007/s40314-026-03905-z) leaves the physical question under changing conditions open.

Here the comparison holds the geometry cuts fixed to isolate the incremental effects of relaxation and an energy gate. All thresholds are evaluated on the posted pairs, including the choice of 3.5 kJ/mol. There is no held-out calibration test.

## 2. Decision rules

For structures of the same compound and stoichiometry, write $n$ for the number of matched molecules in a 20-molecule overlay, $r$ for the heavy-atom RMSD over the matched molecules in Å, and $v_s$ for the variable-cell powder difference with optional twofold supercell matching. Define

$$
G(n,r,v_s) = [n=20]\ \land\ [r<0.50\ \mathrm{Å}]\ \land\ [v_s<0.05].
$$

Each rule returns **same** exactly when its condition holds and **distinct** otherwise.

| Rule | Condition | Fields in `benchmark_postgeom_fixed.json` |
|---|---|---|
| **R0** matched input baseline | $G$ on both inputs as supplied | `geom.n_match`, `geom.rmsd_20`, `geom.vc_pwdf_super` |
| **R1** relaxation | $G$ after relaxing both inputs with MACE | The same three fields in `post_geom` |
| **R2** relaxation plus energy | R1 and $\Delta E\le 3.5$ kJ/mol | R1 and `energy.dE_lat_kj` |

**Input** means before the MACE step. Some inputs are already DFT structures. The earlier baseline using ordinary VC-PWDF below 0.03 changes both the powder method and the cutoff, so it cannot isolate the effect of relaxation.

The posted calculation used [MACE-OFF23(small)](https://arxiv.org/abs/2312.15211), variable cell in $P1$, ASE `FrechetCellFilter` with LBFGS, float32, a target force of 0.05 eV/Å and at most 60 steps. For cell energies $E_i$ in kJ/mol of cells, atom counts $N_i$ and initial molecule counts $Z_i$ from the connectivity analysis, the stored gap is

$$
\Delta E=\left|\frac{E_A}{N_A}-\frac{E_B}{N_B}\right|
\frac{N_A/Z_A+N_B/Z_B}{2}.
$$

This is a crystal potential-energy difference scaled by the mean number of atoms per detected molecule. In a hydrate the count can include water separately. The gap is neither a free-energy difference nor a barrier.

`geom_metrics.py` implements a COMPACK-style overlay allowing reflections, with a size-based central molecule for multicomponent structures. The powder scores use simulated Cu Kα profiles (1.54056 Å, $2\theta=5$–$45^\circ$, Gaussian $\sigma=0.08^\circ$), omitting H and displacement factors. PXS is a triangle-weighted cross-correlation with 1° half-width. The variable-cell score minimizes one minus the similarity over the cell matches searched, including the original comparison. Use `vc_pwdf` for the ordinary search and `vc_pwdf_super` for the search allowing twofold cells. The comparison uses the stored order of the inputs.

## 3. Evidence behind the 869 labels

The analysis keeps every retained pair and label. A 1 denotes same and a 0 distinct. The [Crystallography Open Database](https://www.crystallography.net/cod/) (COD) identifiers, source descriptions and [refdata](https://github.com/aoterodelaroza/refdata#manifest-crystals) entries are recorded per pair. The tiers below are disjoint.

| Tier | Data and label source | Same | Distinct |
|---|---|---:|---:|
| A · `cod_vt_same` | Same named COD form across temperature or redeterminations | 58 | 0 |
| B · `cod_poly_diff` | Different named COD forms | 0 | 41 |
| C · `pv18_poly_diff` | PV18 polymorph assignments retained from the reference set, with DFT structures as inputs | 0 | 17 |
| C · `pv18_dupe_audit` | PYRAZI and BNZQUI pairs classified as alternate settings in the original audit | 2 | 0 |
| D · `x23_expt_vs_dft` | X23 experimental structure paired with its DFT relaxation | 22 | 0 |
| E · `csp_vs_expt` | Blind-test input versus experimental reference, labelled by DFT cuts | 24 | 323 |
| F · `csp_cand_close` | Blind-test inputs selected for close DFT energies, labelled by DFT cuts | 121 | 212 |
| G · `csp_init_vs_dft` | Blind-test input paired with its own DFT relaxation | 49 | 0 |
| **Total** | | **276** | **593** |

**External form assignments.** The closest direct diffraction test is A+B (99). [The COD source index](cod_sources.csv) records the 37 accessions, form groupings used in curation, temperatures and publication links. Comparing the assigned names within each compound recovers the 99 labels independently of the tested scores. The index preserves the original curator's grouping. Checking CIF metadata does not independently adjudicate the grouping. For example, the [variable-temperature aspirin series](https://doi.org/10.1039/b203775k) contributes same-form comparisons between 20 and 300 K. Other entries include pressure studies and redeterminations. These are not all continuous temperature tracks.

Adding the 17 retained [PV18 polymorph pairs](https://github.com/aoterodelaroza/refdata/blob/f9a37926e37271ed764af6e65082b5970968edd1/10_din/pv18.din) gives 116 external labels. For these 17 we inherit the reference assignments. Whether the supplied DFT coordinates preserve the original forms is an assumption. The COD-only results cover seven compounds and include all 58 external same-form pairs.

**Controls.** The two PV18 audit decisions used structural and energy evidence, and D and G assume the relaxation preserves form. The 73 controls therefore appear separately from the 116 external assignments. The **189 remaining after excluding E and F** comprise all 116 plus those 73. The earlier 140-pair COD/PV18/X23 subset includes 24 of the controls and omits G.

**DFT-derived proxy.** For E and F the labelling calculation used B86bPBE-XDM structures. Let $n_D,r_D,v_D$ be `dft_check.nm`, `rmsd` and `vc` (supercell search) and $d$ the recorded absolute DFT gap `dE_dft_kj` in kJ/mol. The same-geometry test is $n_D=20$, $r_D<0.35$ Å **and** $v_D<0.04$. The distinct-geometry test is $n_D<20$, $r_D>0.55$ Å **or** $v_D>0.07$.

| Tier | Selection | Label same | Label distinct |
|---|---|---|---|
| E | Versus reference | Same geometry and $d<0.25$ | Distinct geometry or $d>0.40$ |
| F | $d\le0.20$ | Same geometry and $d<0.15$ | Distinct geometry |

Intermediate cases were excluded in curation. Replaying these conditions on the retained records reproduces **680/680** labels (145 same and 535 distinct). In 534 of the 535 distinct cases at least one DFT geometry rejection applies. The exception is in section 4.3. Using a different potential does not remove dependence on shared criteria and selection of clear cases. The benchmark records 49 pair exclusions for stoichiometry and two for failed structures. Reported rates are conditional on inclusion.

## 4. Error rates

The false-split rate (FSR) is the fraction of same-labelled pairs called distinct. The false-merge rate (FMR) is the fraction of distinct-labelled pairs called same. Each table gives counts over the relevant class denominator. A dash means that class is absent. Pairs share structures, so counts are pair-weighted and correlated.

### 4.1 Matched comparison by label source

| Label source | Rule | FSR | FMR |
|---|---|---:|---:|
| All 869 | R0 | 32/276 (11.59%) | 0/593 (0%) |
| | R1 | 27/276 (9.78%) | 1/593 (0.17%) |
| | R2 | 55/276 (19.93%) | 0/593 (0%) |
| DFT cuts, 680 | R0 | 14/145 (9.66%) | 0/535 (0%) |
| | R1 | 12/145 (8.28%) | 1/535 (0.19%) |
| | R2 | 30/145 (20.69%) | 0/535 (0%) |
| Other 189, including controls | R0 | 18/131 (13.74%) | 0/58 (0%) |
| | R1 | 15/131 (11.45%) | 0/58 (0%) |
| | R2 | 25/131 (19.08%) | 0/58 (0%) |
| ↳ External form assignments, 116 | R0 | 0/58 (0%) | 0/58 (0%) |
| | R1 | 0/58 (0%) | 0/58 (0%) |
| | R2 | 6/58 (10.34%) | 0/58 (0%) |
| ↳ Same-labelled controls, 73 | R0 | 18/73 (24.66%) | — |
| | R1 | 15/73 (20.55%) | — |
| | R2 | 19/73 (26.03%) | — |

For comparison, the input overlay alone ($n=20$, $r<0.50$ Å) gives 28/276 splits and 1/593 merges. Input $v_s<0.05$ alone gives 17/276 and 38/593. Combining the overlay with ordinary VC-PWDF below 0.03 gives 67/276 and 0/593. **R0** is the direct comparison for R1.

Resampling the 61 stored `compound` groups 2,000 times gives central 95% bootstrap ranges of 5.4–18.5%, 4.3–15.9% and 10.8–28.6% for the pooled FSRs of R0, R1 and R2, respectively. For R1 the pooled FMR range is 0.0–0.6%. With zero observed merges, every resample has zero merges. This gives no useful upper bound on future risk. Group keys are source-specific, and the resampling does not account for uncertain labels or threshold selection.

### 4.2 Which decisions changed?

| Subset | R0 FSR, FMR | R1 FSR, FMR | R2 FSR, FMR |
|---|---:|---:|---:|
| COD only (99) | 0/58, 0/41 | 0/58, 0/41 | 6/58, 0/41 |
| COD/PV18/X23 (140) | 1/82, 0/58 | 0/82, 0/58 | 6/82, 0/58 |
| Same subset omitting two PV18 audits (138) | 1/80, 0/58 | 0/80, 0/58 | 6/80, 0/58 |
| E · versus experimental reference (347) | 3/24, 0/323 | 3/24, 1/323 | 3/24, 0/323 |
| F · close candidates (333) | 11/121, 0/212 | 9/121, 0/212 | 27/121, 0/212 |
| G · initial versus own DFT relaxation (49) | 17/49, — | 15/49, — | 19/49, — |

* **R0 to R1.** Exactly six predictions change to same. Five remove splits (two F, two G and X23 cyanamide). The sixth introduces one merge in E. The one apparent improvement on the 140 pairs is the cyanamide control. None of the external form assignments changes decision.
* **R1 to R2.** The gate reverses that one E merge and adds 28 splits (18 F, four G and six COD). Five COD splits share glycine entry 4504969. The sixth is paracetamol 2102013 versus 2300455. The counts alone do not diagnose a cause.
* **R0 to R2.** Four input splits are removed and 27 splits are introduced. Both rules make identical decisions on all 347 E pairs. The pooled reduction in merges relative to R1 supplies no evidence of an advantage over R0.

Relative to R0, the pooled FSR changes by −1.81 percentage points for R1 and +8.33 points for R2. Using the same bootstrap draws for both rules in each comparison gives central 95% ranges of −3.86 to −0.33 and +1.60 to +15.89 points, respectively. These differences describe the recorded mixture of labels.

### 4.3 Disagreements, near-identical pairs and gallic acid monohydrate

**Disagreement sets.** Use the input overlay $n=20$, $r<0.50$ Å. Compare its binary decision with PXS $\ge0.965$ or ordinary VC-PWDF $<0.03$, as in the submission. The third comparison uses R0's own supercell powder threshold. These selections overlap.

| Powder decision differing from overlay | Pairs | R0 FSR, FMR | R1 FSR, FMR | R2 FSR, FMR |
|---|---:|---:|---:|---:|
| PXS, all | 199 | 4/198, 0/1 | 1/198, 1/1 | 26/198, 0/1 |
| ↳ DFT cuts | 115 | 2/114, 0/1 | 0/114, 1/1 | 15/114, 0/1 |
| ↳ Other | 84 | 2/84, — | 1/84, — | 11/84, — |
| Ordinary VC-PWDF, all | 58 | 15/50, 0/8 | 12/50, 1/8 | 19/50, 0/8 |
| ↳ DFT cuts | 46 | 7/38, 0/8 | 5/38, 1/8 | 11/38, 0/8 |
| ↳ Other | 12 | 8/12, — | 7/12, — | 8/12, — |
| Supercell VC-PWDF $<0.05$, all | 58 | 19/19, 0/39 | 15/19, 1/39 | 16/19, 0/39 |
| ↳ DFT cuts | 41 | 8/8, 0/33 | 6/8, 1/33 | 7/8, 0/33 |
| ↳ Other | 17 | 11/11, 0/6 | 9/11, 0/6 | 9/11, 0/6 |

The single distinct PXS case and all eight distinct ordinary VC cases have DFT-derived labels. Among the 116 external form assignments the PXS disagreement set contains only 34 same pairs (splits 0/34, 0/34, 6/34). None enters the ordinary VC set. The two 58-pair sets differ. Six externally assigned distinct pairs enter the supercell set and all three rules separate them. The small or absent independent denominators limit the interpretation of pooled rates.

**Near-identical screen.** Keep the original label-0 selection using input PXS $>0.90$ **or** $v_s<0.08$ **or** ($n\ge14$ and $r<0.80$ Å). This selects geometrically close examples by at least one measure. Only FMR is defined.

| Label source | Input overlay alone | Input $v_s<0.05$ alone | R0 FMR | R1 FMR | R2 FMR |
|---|---:|---:|---:|---:|---:|
| DFT cuts (25 E, 46 F) | 1/71 | 32/71 | 0/71 (0%) | 1/71 (1.41%) | 0/71 (0%) |
| External assignments (16 COD, 3 PV18) | 0/19 | 6/19 | 0/19 (0%) | 0/19 (0%) | 0/19 (0%) |
| All | 1/90 | 38/90 | 0/90 (0%) | 1/90 (1.11%) | 0/90 (0%) |

The earlier ordinary VC-PWDF cut of 0.03 merges 7/71 DFT proxies and 0/19 external pairs. Of the 19, 14 compare aspirin I and II (seven entries crossed with two), two compare benzene I and II, and three are PV18 pairs (QQQCIV, EFUMAU and MALEHY). Thus the 19 pairs span only five group keys. All 14 aspirin overlays match only 14 molecules despite RMSDs of 0.065–0.146 Å on that matched subset. Requiring all 20 already rejects them. Independent diffraction evidence for the aspirin distinction is discussed by [Chan et al. (2010)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2992034/).

**The only R1 false merge**, `E_bt_xxi_xxi-vaneijck-1_vs_xxi-expt` (gallic acid monohydrate), belongs to both original disagreement sets and the DFT-derived near subset.

| Comparison | $n$ | $r$ (Å) | $v_s$ | Decision |
|---|---:|---:|---:|---|
| Input | 20 | 0.263720 | 0.058762 | R0 distinct because $v_s\ge0.05$ |
| After MACE | 20 | 0.154658 | 0.022745 | R1 same. R2 distinct because $\Delta E=3.580510>3.5$ |
| DFT label | 20 | 0.098462 | 0.002113 | E distinct only because $d=2.352592>0.40$ |

The input ordinary VC-PWDF is also 0.058762 (about 0.059). The DFT geometry passes all three same-geometry cuts. **Only the [DFT energy gap](https://github.com/aoterodelaroza/refdata/blob/f9a37926e37271ed764af6e65082b5970968edd1/10_din/polymorph_xxi.din#L114-L119) triggers the distinct label.** The table weights each cell by 1/4 in magnitude and gives 0.5622830071 kcal/mol of hydrate formula units. Multiplication by 4.184 gives the DFT gap above. The stored MACE gap counts acid and water separately. Each gap is compared only with its own threshold.

Recomputing with the experimental entry first gives the displayed input and DFT scores. Reversing the order gives 0.058234 and 0.002038 respectively, leaving both geometry decisions unchanged. R2 restores the raw decision after R1 changes it. This example does not establish a separate polymorph or identify a hydrogen-bond or water-orientation mechanism.

## 5. Numerical checks and limits

**Gate sensitivity.** At gates of 2.5, 3.0, 3.5 and 4.0 kJ/mol, R2 gives respectively 85, 72, 55 and 50 splits out of 276 and 0, 0, 0 and 1 merges out of 593. The 3.5 cutoff is empirical.

For the monohydrate the margin is just 0.080510 kJ/mol and one endpoint has an atomic force of 0.05975 eV/Å, above target. Both input cells contain 84 atoms in four hydrate formula units, counted as eight molecules. The stored per-atom energies correspond to cell totals of −78752.4296875 and −78752.1328125 eV. The float32 spacing there is $2^{-7}$ eV per cell, or $2^{-7} \times 96.48533212/8=0.094224$ kJ/mol on the MACE scale. Moving one total a single representable step towards the other would reduce the gap to 3.486286 kJ/mol and flip R2 at fixed geometry. This calculation describes sensitivity. It does not measure the actual error.

In 394/869 pairs at least one recorded final maximum atomic force exceeds 0.05 eV/Å. In 254 it exceeds 0.10 eV/Å, including 10 of R1's 27 splits. The stored forces do not give a step count or certify cell convergence. The archived `conv_check_f64.json` changes both precision and optimization settings (float64, target 0.01 eV/Å, cap 200). Ten of twelve gaps decrease, and two pairs still exceed that force target. These checks cannot separate precision from optimization error or predict what re-relaxation would do to the rates.

[Component ROC curves and fixed-rule errors](roc_ablation.png) use the scalar similarity scores $-[r+0.5(20-n)]$, $-v_s$ and $-\Delta E$ for the curves. They are separate from the binary rules. [The gate diagnostic](phase_space_geom_energy.png) shows just the 250 R1 matches, of which the gate rejects 28 labelled same and one labelled distinct.

## 6. What remains open

The direct experimental and external-form comparisons supply little evidence for improved classification from either addition. The main predicted-versus-reference tier uses a proxy. Establishing performance for new compounds needs independently adjudicated prediction/measurement pairs, especially distinct forms near a decision boundary, with thresholds fixed in advance. Disorder, thermal averaging, transitions along a temperature series, free energies and interconversion barriers remain unresolved by these static calculations.

## 7. Reproduction

From the directory containing this file, run

```bash
python3 verify_revision.py
python3 make_final_tables.py --check
python3 make_final_tables.py --figures
```

The first command uses only the Python standard library. It checks consistency with the COD form index, replays the 680 DFT labels, and recomputes all three rules and their pairwise changes using decimal arithmetic. The second uses Python 3.10+ and NumPy to regenerate and compare the numerical outputs, including the bootstrap (seed 42). The third also uses Matplotlib and rewrites the tables and figures.

Without flags, `make_final_tables.py` writes [eval_final.json](eval_final.json) (counts, rates, paired changes, resampling ranges and checks) and [pair_decisions.csv](pair_decisions.csv) (one row per pair with provenance, selection flags, unrounded measurements and predictions). Missing rates are JSON `null`. The classification functions in [decision_rules.py](decision_rules.py) do not read any labels.

The fixed benchmark and 12-pair check are the original numerical inputs. This is a recalculation from those records. No new DFT or MACE relaxation is needed for these rates. The upstream `curate_benchmark.py`, `geom_metrics.py`, `energy_pipeline.py` and `run_2stage.py` document structure processing. A calculation from scratch would also require external CIFs, reference DFT files, MACE weights and the original curation audit.

### Optional source checks

[verify_sources.py](verify_sources.py) uses NumPy, SciPy, Gemmi and spglib. Running `python3 verify_sources.py data --download --case-only` fetches the two gallic acid monohydrate inputs, their DFT structures and the reference energy table. It checks both comparison orders. Omit `--case-only` to check all 680 DFT gaps and the input geometry of the 140 COD/PV18/X23 pairs. Use `--all` to extend the check to every input and all 680 DFT comparisons. For this larger check, use local `cod/` and [refdata/](https://github.com/aoterodelaroza/refdata/tree/f9a37926e37271ed764af6e65082b5970968edd1) trees under the chosen data directory and omit `--download`. The primary analysis works offline.

Using the posted input order, all five input descriptors used in the analysis agreed within $10^{-7}$ on 869/869 pairs. The source files also confirmed the scaling of the 869 stored energy differences from the reported per-atom values. This checks the normalization without rerunning MACE.

For the DFT check we used candidate first in E except for XIX and XXI, which used reference first. F used input order. This reproduced 679/680 sets of DFT geometry descriptors within $10^{-7}$ and **680/680 proxy labels**. For `E_bt_xi_xi-day-3_vs_xi-expt`, the parsed component formulas differ, so the current overlay returns zero matches. Omitting just that preliminary check for diagnosis reproduces the archived 15 matches and 0.953301 Å RMSD. Both versions give the same distinct proxy label. The DFT powder score (0.500210) and gap (35.784213 kJ/mol) each also exceed their rejection thresholds. All rates use the unchanged records.

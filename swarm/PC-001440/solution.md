# PC-001440 — Hydrogen and the work of separation of seven Fe coincidence boundaries

**Partial result.** We compare static, fixed-inventory calculations in bcc Fe using Fe-H_PACE (P), Fe-H_NQC-PACE (N), Wen and Kumar. The three energies in each work of separation come from separate searches. The results describe sampled structures with a specified split of H between the two products. Further searches could lower the energy of either end state.

The three highest-load PACE examples highlighted in review now give **1.391 J/m² for Σ5(310), 1.221 for Σ5(210) and 1.373 for Σ17(410)**. Reducing the energy of the intact boundary offsets part of the surface correction. The model shift in single-H trapping spans **+38.89 to +65.39 meV** on the eight tested facets.

The twist and asymmetric tilts broaden the range of model calculations. All seven cells still have specific coincidence geometry. Only two symmetric tilts have a published electronic-structure comparison here. No new DFT was run. Establishing the accuracy of H-assisted fracture energies at general large-angle boundaries in thousand-atom cells remains open.

## 1. Which energy difference is being calculated?

A slab with one interface is periodic in the two in-plane directions and has free outer faces. Its projected area is $A=L_xL_y$ in Å². The inventory $n$ gives the nominal coverage $\Gamma=n/A$ in H/Å² of **one** boundary. The lower (L) and upper (U) products are separate slabs. We keep their Fe counts fixed by the cut in the relaxed **clean** slab. H starts at the interface in G, on the newly exposed top face of L, or on the newly exposed bottom face of U. The remote free faces remain present. All Fe and H atoms may relax, with no grips and a fixed lateral box. These are end-state energies, without an assumed crack path.

For the primary comparison we prescribe $k=\lfloor n/2\rfloor$ on L and $n-k$ on U. For odd $n$ the extra H is always on U. For G4 the faces are L = (430) and U = (100). For G6 they are L = (21,20,0) and U = (100). Exchanging the counts on these inequivalent surfaces is a different constraint. The primary split makes the model comparison reproducible. We do not infer an equilibrium partition or a fixed-chemical-potential result.

Let $G_n,L_k,U_{n-k}$ denote the lowest accepted energies found for each system in eV and $S_n=L_k+U_{n-k}$. With $C=16.02176634$ J m⁻² per eV Å⁻²,

$$
 W_n=\frac{C}{A}(S_n-G_n),\qquad
 \Delta W_n = W_n-W_0 =
 \frac{C}{A}\{(S_n-S_0)-(G_n-G_0)\}.
$$

A negative change means a smaller cost of separation. There is no factor of two in $W$, because the energy includes **both** fracture faces for one opened interface. Any common H reference cancels. Lowering $S_n$ lowers $W_n$, while lowering $G_n$ raises it. Minimizing individual differences across starts would favor a high-energy intact boundary. If the sampled intact and product energies lie $\epsilon_G$ and $\epsilon_S$ above their respective constrained minima, the work error is $C(\epsilon_S-\epsilon_G)/A$. The two nonnegative terms enter with opposite signs.

### Cells and potential files

The method keeps the posted Fe unit cells, grain translations and H counts. A starting translation selected on a finite grid is a structural choice. The first six clean cells are relaxed as periodic pairs with normal box relaxation and then as single-interface slabs. Σ29 uses two 15 Å cuts with vacuum from the outset. Large cells use the small-cell translation in Å. The actual (21,20,0) termination is used in Σ29 cleavage. The standalone facet tests below do not cover that orientation.

| ID | Interface | Angle | Small Fe for P | H counts | P area (Å²) |
|---|---|---:|---:|---|---:|
| G0 | Σ5(310) tilt | 36.87° | 80 | 4, 8, 12, 15 | 50.700 |
| G1 | Σ3(112) twin | 70.53° | 96 | 3, 6, 9, 12 | 39.272 |
| G2 | Σ5(210) tilt | 53.13° | 80 | 3, 6, 9, 11 | 35.850 |
| G3 | Σ5(001) twist | 36.87° | 100 | 3, 6, 10, 12 | 40.082 |
| G4 | Σ5(100)/(430) asymmetric tilt | 36.87° | 200 | 6, 13, 19, 24 | 80.164 |
| G5 | Σ17(410) tilt | 28.07° | 136 | 5, 11, 16, 20 | 66.105 |
| G6 | Σ29(100)/(21,20,0) asymmetric tilt | 43.60° | 626 | 12, 23, 35 | 232.476 |

The large H-loaded versions of G4 and G5 are B4 and B5. Their inventories and areas are given in Section 5. The lattice parameters are 2.83133 Å for P and N, 2.85488 Å for Wen and 2.81497 Å for Kumar. Hence the EAM calculations at equal H count differ slightly in density. Even the trimmed G6 Fe counts change (624 Wen and 628 Kumar). [Cell inputs](data/search_inputs.json), [cell dimensions](data/bicrystal_manifest.json) and [bulk references](data/bulk_cache.json) specify these choices.

We use [Ito's parent PACE](https://arxiv.org/abs/2512.22934) and the [NQC-PACE fit](https://arxiv.org/abs/2608.16652) through LAMMPS ML-PACE. N is an effective potential fitted to centroid mean forces at 300 K. Its static differences from P are model differences. We did no path-integral sampling here. The other two models use LAMMPS `eam/fs` with the [Wen](https://www.ctcms.nist.gov/potentials/entry/2021--Wen-M--Fe-H/) and [Kumar et al.](https://www.ctcms.nist.gov/potentials/entry/2023--Kumar-P-Ludhwani-M-M-Das-S-et-al--Fe-H/) files. [The downloader](download_potentials.py) pins the potential hashes.

## 2. Independent searches at fixed coverage

For each inventory and model the random streams for G, L and U are separate. A trial resets the Fe atoms to their clean relaxed positions. The G generator draws a new cloud of interstitial candidates about the cut, filters near-Fe contacts, and varies the preference for larger voids and proximity to the cut. The surface generator draws new lateral coordinates over the whole cell, lowers H toward local Fe neighbors from the vacuum, and varies the preference for coordinated sites. A sequential distance penalty and exclusion rule discourage H overlap. The initial H coordinates on a product are independent of the intact configuration. P and N use matched streams across the two models. Details, including the seed tuple, are in [search.py](search.py).

There are 16 random starts **per system** at each small-cell inventory and potential, with two adjustments. P and N use 32 for the three highest-load cases challenged in the review and 12 for the larger G6 cells. The four H-loaded rows with over a thousand Fe atoms use eight starts per system. Additional product counts for partition tests use 12 starts each, or eight for G6. The counts for the individual systems, including all rejected trials, are in [the search plan](data/run_plan.csv). Independent random searches cover each nonzero product count used below. Reusing an identical clean product and count in two split tests does not add another independent sample.

The search relaxes Cartesian coordinates by preconditioned limited-memory BFGS with LAMMPS energies and forces. The spring network used for preconditioning contributes zero energy to the objective. Random starts target a maximum Cartesian force component of 0.004 eV/Å (0.0002 on the separate single-H slabs). A start above the target after up to 140 iterations is continued with a reset search history and up to 350 more iterations. In G6 we also refresh the history at 40-iteration intervals during continuation, except for the first high-load G run (35 H). We retain a random relaxation for the work distribution if the maximum component is at most 0.00401 eV/Å and it passes the following distance tests, including periodic in-plane images. The atomic-H screen requires Fe–Fe ≥ 1.95 Å, Fe–H ≥ 1.15 Å, H–H ≥ 1.10 Å, and at least one Fe within 2.50 Å of each H. The screen excludes close pairs or detached H from this comparison. It does not test potential extrapolation or the stability of molecular products.

The refinement pass tightens the best random structures to a target of 0.00005 eV/Å and tests additional initial configurations. These include the original void-ranking prescription in G, the other ACE model's best random structure for P and N, and reflected equal-load structures on equivalent opposite faces. If these candidates miss a posted small-cell boundary energy by more than 0.0001 eV, we also try tightening the original conjugate-gradient result. For the best random seed, a stalled refinement can use additional restarts and a final Cartesian L-BFGS-B pass (see the README). We retain candidates with maximum component ≤ 0.0001 eV/Å under the same distance screen, and select the lowest energy for each system. [Refinement code](refine_splits_and_large.py) and [trial records](data/multistart_trials.csv) distinguish these candidates from independent starts.

**Spread.** The listed work uses independently selected low energies. Separately, we describe the distribution obtained by drawing one accepted random relaxation independently from each of G, L and U. With equal weight per accepted start, its standard deviation is
$$
 s_W=\frac{C}{A}\sqrt{s_G^2+s_L^2+s_U^2}.
$$
Each variance uses the number of accepted starts as divisor. The empirical product gives the range and quantiles without pairing unrelated trial indices. Repeated basins retain their sampling weight. These spreads measure sensitivity to the starting configuration. They are neither standard errors on the best energies nor error bars relative to DFT. Two checks address the minima themselves. First, we recompute work from the best accepted configurations of the first and last halves of each stream. Second, we select a uniform subset of $k=\lfloor m/2\rfloor$ out of $m$ accepted starts per system without replacement and use its lowest energy. In increasing energy order, the probability that rank $i$ (starting at 1) wins is $\binom{m-i}{k-1}/\binom{m}{k}$, since the other $k-1$ ranks must all be larger. We combine these variances across G, L and U as above to obtain $s_{1/2}$. Both checks exclude the extra seeds and the tight pass. Neither can detect an entirely missed basin.

### Reproducing the three PACE discrepancies

The H counts and splits here match the posted PACE cases. A positive decrease in the table denotes old minus new energy. The column “old G” combines the new products with the posted intact energy. The next column uses the refined intact energy too. All work quantities, including spreads, are in J/m².

| Boundary | L+U | Posted W | Decrease in S (eV) | Decrease in G (eV) | W with old G | Revised W | $s_W$ | $s_{1/2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Σ5(310) | 7+8 | 1.795 | 1.895 | 0.617 | 1.196 | **1.391** | 0.141 | 0.018 |
| Σ5(210) | 5+6 | 1.742 | 1.371 | 0.207 | 1.129 | **1.221** | 0.213 | 0.045 |
| Σ17(410) | 10+10 | 2.440 | 4.402 | ≈0 | 1.373 | **1.373** | 0.160 | 0.027 |

The three surface-only checks reproduce the reductions identified in review. For Σ5(310) the 0.617 eV boundary decrease adds back 0.195 J/m². For Σ5(210) the first 16 starts reduced the intact energy by only 0.034 eV. The best of 32 reduced it by 0.154 eV, and starting a PACE relaxation from the NQC-PACE structure increased it to 0.207 eV. For Σ17(410) the best random intact structure was 0.0086 eV **above** the posted one. The extra conjugate-gradient seed recovered the latter within the rounding of the posted energies.

| Boundary | First 16 | Last 16 | Best energies from 32 | Same seeds tightened | With extra seeds |
|---|---:|---:|---:|---:|---:|
| Σ5(310) | 1.3910 | 1.3702 | 1.3910 | 1.3911 | 1.3911 |
| Σ5(210) | 1.1442 | 1.2464 | 1.1978 | 1.1978 | 1.2215 |
| Σ17(410) | 1.3710 | 1.2781 | 1.3710 | 1.3710 | 1.3731 |

The two half-search estimates for Σ5(210) differ by 0.102 J/m² even though tightening the 32-start choices changes the work by less than 0.0001 J/m². More digits in [the comparison file](data/review_check.csv) allow energy accounting. They do not indicate the precision of the configurational search.

![Surface-only and joint revisions compared with the distributions of random end states](figures/fig5_review_checks.png)

### Work over coverage

[All 112 loaded rows and the additional H splits](WORKS.md) give the works, changes, populations and spreads. [Small-cell data](data/gb_h_decohesion.csv) and [large-cell data](data/gb_h_large.csv) include the separate energies, accepted start counts, component spreads and energy changes from tightening or adding seeds. [Progressive minima](data/start_dependence.csv) show the effect of enlarging the random sample.

The highest tested inventory on each small boundary is shown here. The numbers in parentheses are $s_W$. All work columns are in J/m². The coverage column uses P and N areas. The EAM values use the same H counts at their respective Fe lattice parameters.

| ID | L+U | H/Å² | P clean | P loaded (spread) | ΔW, P | N loaded (spread) | Wen (spread) | Kumar (spread) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G0 | 7+8 | 0.2959 | 3.709 | 1.391 (0.141) | −2.318 | 1.416 (0.148) | 0.953 (0.111) | 0.268 (0.131) |
| G1 | 6+6 | 0.3056 | 4.636 | 2.154 (0.219) | −2.482 | 2.216 (0.204) | 1.390 (0.184) | 0.410 (0.122) |
| G2 | 5+6 | 0.3068 | 3.641 | 1.221 (0.213) | −2.420 | 1.222 (0.224) | 0.622 (0.256) | −0.263 (0.194) |
| G3 | 6+6 | 0.2994 | 2.974 | 1.773 (0.098) | −1.202 | 1.719 (0.103) | 0.734 (0.176) | 0.324 (0.183) |
| G4 | 12+12 | 0.2994 | 3.333 | 1.242 (0.124) | −2.091 | 1.270 (0.133) | 0.645 (0.121) | −0.289 (0.107) |
| G5 | 10+10 | 0.3025 | 3.714 | 1.373 (0.160) | −2.341 | 1.363 (0.176) | 0.934 (0.171) | 0.093 (0.144) |
| G6 | 17+18 | 0.1506 | 3.276 | 2.344 (0.057) | −0.932 | 2.356 (0.057) | 1.465 (0.045) | 0.593 (0.042) |

The P clean works span 2.974–4.636 J/m². At 0.296–0.307 H/Å² the first six sampled P works span **1.221–2.154 J/m²**. The G6 series stops at 0.1506 H/Å², so its endpoint belongs to a different coverage range.

Across the 112 primary rows the median absolute difference between independent half searches is 0.033 J/m². The largest difference is 0.150 J/m² for G0 (Kumar, 12 H). Tightening the best random choices changes the work by up to 0.0853 J/m². In that case (G2, Wen, 9 H), the intact energy drops by another 0.194 eV. Even a small residual force can precede further rearrangement. Adding the other seeds changes the work by up to 0.107 J/m² (B5, P, 59 H).

**Partition sensitivity.** [The alternative allocations](data/split_sensitivity.csv) include every posted small-cell split, the union of the two ACE allocations and one H transferred from U to L for every G4 and G6 inventory. This gives 64 additional comparisons at fixed intact energy. For P the largest absolute change on transferring one H is 0.062 J/m² (G4, 13 H, new split 7+6). These differences include residual sampling error on both faces. We retain the prescribed split for the primary table.

[Energy changes from the posting](data/change_from_posted.csv) distinguish the effect of changing the partition from the effect of repeating the search at the old partition. At the posted split, two of 108 earlier product sums are lower by more than 0.001 eV. Both occur at G6 with 23 H and **12+11**, the reverse of our primary split. The earlier sums are lower by 0.100 eV for P and 0.098 eV for N. Combining them with the revised intact energies would give 2.709 and 2.727 J/m², compared with 2.716 and 2.734 from our 12+11 searches. We report that sensitivity separately because the old energy sums alone do not verify the Fe assignment. All 108 new intact energies match or improve the posted values within 0.001 eV.

**Negative estimates.** The separated products lie below the sampled intact structure for G2 (Kumar, 11 H, −0.263 J/m²) and G4 (Kumar, 24 H, −0.289 J/m²). A negative value here compares two local structures under the model and specified H split. This calculation does not establish an equilibrium fracture threshold, a barrierless path or spontaneous failure of Fe.

We [replayed eight posted cleavages](data/posted_cut_check.csv) where product sums required closer checks. They include G1 with 9 H under P, N and Kumar, G1 with 12 H and G2 with 3 H under Wen, G5 with 5 H under Kumar, and G6 with 12 H under both ACE models. These tests follow the original void and conjugate-gradient procedure. In all eight cases the Fe counts agreed with the clean cut and the energies agreed with the posted values within 0.000005 eV. We included the recovered products as extra seeds.

![Calculated fixed-split work over the sampled coverages](figures/fig3_general_gb_hede.png)

## 3. Single H on free surfaces and prior work

[Ito, Supplementary Note 1 and Supplementary Fig. 2c, p. 3](https://assets-eu.researchsquare.com/files/rs-10729705/v1/3016ec04b7ea62b59e18a376.pdf#page=3), accompanying the [NQC-PACE study](https://doi.org/10.21203/rs.3.rs-10729705/v1), already compare PACE and NQC-PACE binding at stable sites on (100), (110) and (111). Those three rows are recalculations here. The extension relative to that panel comprises (112), (210), (310), (410) and (430). We make no broader priority claim.

These single-H slabs use the original facet-specific lateral repeats and thicknesses. They differ from the finite cleaved halves in Section 2. Each trial puts one H on the top side, with continuous lateral sampling. Define $T_{\rm FS}=E_{\rm ins}^{\rm bulk,T}-(E_{\rm slab+H}-E_{\rm slab})$. Positive $T$ favors trapping. The reference is one H at the tetrahedral site in unstrained bulk Fe, separately for each potential. The P and N reference insertions are −2.026866 and −1.928932 eV. We take the best accepted binding separately for each model, then subtract P from N. This need not compare the same local site.

| Facet | P (eV) | N (eV) | N − P (meV) | Hits P / N |
|---|---:|---:|---:|---:|
| (100) | 0.64855 | 0.71394 | +65.39 | 7 / 7 |
| (111) | 0.71463 | 0.76966 | +55.03 | 7 / 8 |
| (112) | 0.75180 | 0.79462 | +42.83 | 9 / 9 |
| (410) | 0.83756 | 0.87965 | +42.09 | 6 / 6 |
| (310) | 0.83219 | 0.87410 | +41.91 | 16 / 16 |
| (430) | 0.86852 | 0.90930 | +40.78 | 6 / 5 |
| (110) | 0.86973 | 0.91045 | +40.71 | 24 / 24 |
| (210) | 0.85530 | 0.89419 | +38.89 | 3 / 3 |

Each model has 24 random starts on each facet. A hit is an accepted random result within 1 meV of that model’s final selected energy. All positions, including the final H coordinates of the selected sites, can be recovered from the [surface table](data/surface_search.csv) and the archived structures. [Shift data](data/facet_shifts.csv) also give results from the two halves of the sample.

The sampled shifts run from **+38.89 meV on (210) to +65.39 meV on (100)**. The (111) value is second highest. The (112) shift is 12.20 meV below (111) and within 1 meV of (410) and (310). The two smallest steps in the displayed ordering, (430) versus (110) and (410) versus (310), are below 0.2 meV. The table is a numerical ordering for these cells. It does not establish fine distinctions between facets or a general crystallographic rule.

Both 12-start halves found the selected P and N trapping energies to within 0.001 meV on all eight facets. Yet on (210) only three starts per model came within 1 meV. This is a direct indication of how a restricted search can miss the preferred sampled site.

For comparison, the clean surface energy is $\gamma_{\rm FS}=C(E_{\rm slab}-N_{\rm Fe} E_{\rm coh})/(2A)$ for a slab with two equivalent faces. Relative to P, the Wen values are 27.6–33.0% lower and Kumar 31.1–49.0% lower. These are differences between models, without an assumed exact reference. The [separate probe comparison](data/site_comparison.csv) updates the facet averages used alongside the posted single-H boundary probes. It leaves the missing (21,20,0) value blank.

## 4. What a model difference measures

At finite inventory set $T_G=E_{\rm ins}^{\rm bulk,T}-(G_n-G_0)/n$ and $T_S=E_{\rm ins}^{\rm bulk,T}-(S_n-S_0)/n$. Since P and N share the pure Fe reference and area here,

$$
 W_n^N-W_n^P=C\Gamma\big[(T_G^N-T_G^P)-(T_S^N-T_S^P)\big].
$$

This is an energy-accounting check. The surface term involves both loaded products at their stated split. Substituting single-H facet shifts or the mean over selected single-H GB probes is an additional approximation. It ignores changes of site, coverage and relaxation.

For the three cases above, the differences in the two finite-inventory trapping energies and in work are

| Boundary | H | Shift in $T_G$ (meV/H) | Shift in $T_S$ (meV/H) | N − P work (J/m²) |
|---|---:|---:|---:|---:|
| Σ5(310) | 15 | 49.57 | 44.32 | +0.02488 |
| Σ5(210) | 11 | 40.13 | 40.09 | +0.00022 |
| Σ17(410) | 20 | 46.27 | 48.29 | −0.00978 |

For example, the near cancellation for Σ5(210) gives a difference smaller than the changes with search size. The two half-search estimates of the model difference are +0.0288 and +0.0113 J/m² there. Small residual model differences require particular caution.

Across 29 matched P–N pairs (27 small and two large), the largest numerical discrepancy between the two sides in [the decomposition](data/decomposition.csv) is below $10^{-10}$ J/m². This checks the sign, normalization and reference cancellation only.

![Single-H shifts and the two terms of the finite-inventory energy balance](figures/fig2_nqe_rice_wang.png)

## 5. Electronic-structure comparison and scale

[Azócar Guzmán and Janisch, Phys. Rev. Materials 8, 073601 (2024), Table I, Sec. III A and Figs. 4 and 12](https://arxiv.org/pdf/2403.04741) give DFT cohesion calculations for the two symmetric tilts. Their excess-energy construction and structural-unit filling differ from these free-slab end states. We compare nearby coverages and identify the mismatch explicitly.

| Boundary | DFT H/Å² | DFT clean → loaded | Model H/Å² | P clean → loaded | P ΔW | N loaded | N ΔW |
|---|---:|---:|---:|---:|---:|---:|---:|
| G0 | 0.31 | 3.4 → 1.2 | 0.2959 | 3.709 → 1.391 | −2.318 | 1.416 | −2.293 |
| G1 | 0.15 | 4.8 → 3.6 | 0.1528 | 4.636 → 3.374 | −1.262 | 3.400 | −1.236 |

Energies are in J/m². The Σ5 values are quoted to the precision of the text accompanying Fig. 4. The Σ3 plateaus are visual estimates from Fig. 12a, with additional points around 4.1 at 0.10 and 2.8 at 0.20 H/Å². [Reference values](data/dft_context.csv) use Table I to convert from the paper’s coverage convention. The compared works decrease on loading in both studies. A comparison of nearby values with different boundary conditions cannot isolate potential error.

![Model end-state energies against approximate published electronic-structure results](figures/fig1_stgb_dft_validation.png)

### Larger cells

These four large-cell calculations repeat the original loaded size tests. All work columns are in J/m². The last column is the absolute difference between the two four-start estimates.

| ID | Model | Fe | Area (Å²) | L+U | H/Å² | Clean W | W | ΔW | Spread | Half gap |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| B4 | PACE | 1320 | 480.984 | 36+36 | 0.1497 | 3.333 | 2.424 | −0.909 | 0.051 | 0.062 |
| B4 | NQC-PACE | 1320 | 480.984 | 36+36 | 0.1497 | 3.333 | 2.425 | −0.908 | 0.056 | 0.056 |
| B5 | PACE | 1632 | 396.630 | 29+30 | 0.1488 | 3.712 | 2.809 | −0.903 | 0.045 | 0.029 |
| B5 | NQC-PACE | 1632 | 396.630 | 29+30 | 0.1488 | 3.712 | 2.797 | −0.914 | 0.042 | 0.028 |

Compare P at G4 with 13 H (0.1622 H/Å², W = 2.346 J/m²) and G5 with 11 H (0.1664 H/Å², W = 2.513 J/m²). Other clean large-cell values in [the size table](data/gb_large_cells.csv) are retained from the original submission and identified as such.

![Size changes for clean cells and random-start sensitivity of the loaded large cells](figures/fig4_large_cell_and_scaling.png)

The other five boundaries have no matched electronic-structure separation benchmark in this comparison. The PACE studies test trapping, segregation or transfer during deformation. Those observables alone cannot determine the error in a difference of two fracture end states. Large-cell changes here combine size, Fe relaxation, sampling and sometimes a different coverage. They do not establish a model accuracy or a finite-size limit.

## 6. Reproduction and remaining limitations

The archive contains 7,512 random relaxations across 480 systems including the facet and partition tests. Of these, 7,492 passed the screen. Eighteen failed the H–H separation test and two remained above the force cutoff. Each of the 74 continued trajectories counts once. The maximum absolute force component over selected H-bearing configurations is 0.000061 eV/Å. The final-position diagnostic in the README found no selected H beyond the midpoint toward a remote face.

[Direct LAMMPS checks](data/single_points.csv) re-evaluated 608 clean and selected structures. The largest absolute energy difference from the optimizer was $7.0\times10^{-11}$ eV. Rebuilding the 7,512 random starting arrays reproduced the H coordinates exactly. A [direct check of all random end states](data/all_random_single_points.csv) found maximum differences of $7.3\times10^{-11}$ eV in energy and $7.1\times10^{-9}$ eV/Å in the maximum force component. A separate [check of 672 random end states](data/review_single_points.csv) covers each of the three PACE review examples and all P and N single-H facet trials. Its maximum energy difference was $4.1\times10^{-12}$ eV.

**Clean reference sensitivity.** We retained the posted clean preparation to reproduce the H starting structures and energy comparisons. Of 128 clean reference evaluations, 127 have maximum force component below 0.000008 eV/Å. G6 with Kumar has 0.111 eV/Å in the clean intact slab. [Further relaxation](data/clean_kumar_G6_check.csv) lowers this to 0.0000503 eV/Å and lowers the energy by 0.007394 eV with the same Fe counts. This would raise the clean work from 1.622260 to 1.622775 J/m² and decrease each corresponding ΔW by 0.000516 J/m². The loaded W values do not depend on that reference.

See [README.md](README.md) for the rerun, stored coordinates, definitions and independent arithmetic checks. Static H counts specify an inventory. H can move during relaxation. The work does not determine segregation at a given chemical potential, fracture kinetics, a stress–opening relation, or a finite-temperature fracture free energy. Accordingly we withdraw the earlier fixed-chemical-potential amplification, high-coverage rebound and near-total-decohesion interpretations. Potential comparisons at the selected states and their sensitivity to sampling are the supported outputs. Direct electronic-structure checks on general interfaces, wider searches over Fe structures and H partition, extrapolation diagnostics and size-controlled loaded calculations remain open.

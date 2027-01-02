# PC-002220 · Ice-0 labels in mW and ML-mW snapshots — the counts do not exclude small ice-0 nuclei

**Partial result.** At a target pressure of 1 bar, the largest connected group of molecules satisfying both the ring and orientational tests contained four labels in the mW archive (200 K) and three in ML-mW (206 K). This is a measurement of a detector on selected configurations. **The counts do not exclude small ice-0 nuclei.** We withdraw the inference that extended ice 0 fails to form, the assumption of equal sensitivity of the sampling coordinate to different polymorphs, and the inference about promotion or inhibition of freezing.

The open quantity is the fraction of *reactive trajectories to ice I* that visit an extended ice-0 cluster or develop an ordered layer. A path that visits either structure repeatedly should contribute only once to that fraction. A configuration can miss an event earlier or later on a path. A structural test can miss a cluster even in the configuration containing it. Both limitations apply here. We also correct the interface calculation by using the same definition on both sides of the comparison.

## 1. Systems and observables

We study two periodic, monatomic water models with $N=1000$. The supercoolings are approximately 73 K for mW and 83 K for ML-mW, using the 273 K and 289 K melting points in [Chan et al., Table 5](https://www.nature.com/articles/s41467-018-08222-6/tables/5). The potentials are the Stillinger–Weber model of [Molinero and Moore](https://arxiv.org/abs/0809.2811) and its [ML-mW reparameterization](https://www.nature.com/articles/s41467-018-08222-6/tables/3). They differ in several parameters and in supercooling. A contrast between their label counts does not isolate a bond-angle effect.

All regions, components and distance cutoffs below use minimum-image distances. The definitions in [water_ice0.cpp](water_ice0.cpp), function `analyze_ice_structures`, are operational.

* **Rings.** Take up to four nearest neighbors within 3.5 Å per site. Join a pair in the ring graph if either selected the other. At a center with four selected neighbors and tetrahedrality at least zero (default), remove the center and find the shortest paths between the six pairs of selected neighbors. Add two edges to each distance for the ring length through the center, with a search limit of eight. `I0_ring` requires the multiset $5,5,5,5,6,6$ or $5,5,5,6,6,7$. `iso5` denotes a *mixed five-ring site* with at least one five and neither exact signature. It may neighbor an exact-ring site. A hit counts a site once, regardless of the number of fives.
* **Orientational test.** Average the rank-12 spherical harmonics of the directions to the nearest 16 sites (search radius 6.2 Å). Average that vector with the corresponding vectors of those neighbors, then normalize. A site with 16 neighbors is flagged if more than 12 of their normalized dot products exceed 0.75, following the threshold in [Leoni et al.](https://arxiv.org/pdf/1907.05465). The size $Q$ of the largest connected component of flags is the forward-flux coordinate. A component uses all pairs closer than 3.5 Å, without an additional dot-product test on its edges.
* **Joint test.** `I0_Q12` is the intersection of the two site flags `I0_ring` and $Q_{12}$. Denote the largest connected component of that intersection **anywhere in the box** by $c_0$. Denote the **number** of joint flags in the largest $Q_{12}$ component by $X$ (previously `inQ12`). Those $X$ sites need not be connected to each other.
* **Ice-I reference.** The engine's CHILL-like test uses normalized rank-3 bond correlations with the four selected neighbors. Four staggered correlations ($\leq-0.80$) give an Ic label, three staggered and one eclipsed ($[-0.35,0.25]$) give Ih. The largest connected component of their union is the core, of size $C$. This core and the largest $Q_{12}$ component are chosen separately. The shell consists of sites outside the core within 3.5 Å of any core site.

The tests probe different features. A ring signature can be common in a disordered environment. The orientational test compares extended neighborhoods that include solvent for a small insert. The conjunction can discard genuine ordered sites at precisely the interfaces of interest.

## 2. Finite-seed sensitivity

We chose the narrower claim offered in the review. We test the original detector here. We have not substituted an uncalibrated new criterion or inferred a corrected path frequency.

### Positive controls and ground truth

A periodic ideal cell verifies implementation on a repeated lattice. In the [self-test](data/controls/selftest.txt), the joint test recovers 216/216 sites in ideal ice 0 and gives zero joint hits on ideal Ic (216 sites) and Ih (144 sites). The orientational test alone accepts all three periodic crystals. An insert surrounded by liquid presents a different test.

For each model we prepare three separate periodic baths of 1,000 sites. Each starts from a perturbed grid, runs for 7.5 ps at 360 K, then 20 ps at the target temperature, with a 1 bar pressure target. We use a 5 fs velocity-Verlet step, stochastic velocity rescaling (0.15 ps coupling time) and isotropic Berendsen pressure coupling (2 ps). This is a controlled preparation, with no assumption of equilibrated NPT fluctuations. Different tests reuse each bath. The cuts have fixed lattice orientations and the position of the cut within the cell varies across preparations.

We insert connected cuts of 12, 20, 30, 40 and 80 sites of ice 0, Ic or Ih. The ice-0 lattice parameters and site positions come from [GenIce2](https://raw.githubusercontent.com/genice-dev/genice2/main/genice2/lattices/ice0.py) and are stored in [ice0.cell](controls/ice0.cell). For an attachment test we place an ice-0 half-ball against a 64-site Ic half-ball with facing (001) planes 2.75 Å apart and at least three cross contacts. This is one constructed contact geometry. It does not model a specific coherent grain boundary. The cap alone forms the target in that test.

The nearest solvent sites to the insert are replaced one for one. We relax the solvent by 50 capped force steps and 1 ps of fixed-box dynamics with the insert immobile. We then resample velocities for all sites and release the seed for 0.5 ps with pressure coupling. For known seed sites we count individual hits and the largest connected group of hits restricted to those sites. The release test tracks identities and original internal pairs closer than 3.5 Å. Bond retention checks persistence of contacts, without guaranteeing crystalline order after release.

### Site recall while held

Each cell gives **orientational hits · phase-specific hits** out of the same number of tracked sites. The phase test is the joint flag for ice 0, or the corresponding Ic or Ih label for ice I. Three inserts contribute at each size. Counts concern the target sites even if another component is larger.

| Model | Size | Sites | Ice 0 | Ic | Ih | Ice 0 on Ic |
|---|---:|---:|---:|---:|---:|---:|
| mW | 12 | 36 | 0 · 0 | 3 · 0 | 0 · 0 | 3 · 0 |
| mW | 20 | 60 | 0 · 0 | 14 · 4 | 22 · 3 | 3 · 0 |
| mW | 30 | 90 | 2 · 2 | 37 · 8 | 33 · 11 | 12 · 0 |
| mW | 40 | 120 | 20 · 6 | 62 · 15 | 65 · 18 | 18 · 1 |
| mW | 80 | 240 | 81 · 35 | 184 · 54 | 167 · 62 | 102 · 20 |
| ML-mW | 12 | 36 | 0 · 0 | 3 · 0 | 1 · 0 | 7 · 0 |
| ML-mW | 20 | 60 | 0 · 0 | 17 · 1 | 20 · 2 | 9 · 0 |
| ML-mW | 30 | 90 | 3 · 2 | 34 · 5 | 34 · 10 | 12 · 0 |
| ML-mW | 40 | 120 | 17 · 7 | 71 · 13 | 55 · 16 | 28 · 4 |
| ML-mW | 80 | 240 | 82 · 23 | 166 · 47 | 186 · 82 | 97 · 23 |

### Visibility of the 20-, 30- and 40-site inserts

Pooling the three sizes gives 9 inserts and 270 target sites per row. The component column is the largest connected group of joint flags on target sites over these 9 inserts. The last two columns track the originally inserted sites after 0.5 ps.

| Model | Target | Joint hits held | Max component held → free | Internal bonds retained | Joint hits free |
|---|---|---:|---:|---:|---:|
| mW | Ice 0 | 8/270 | 2 → 0 | 351/366 | 0/270 |
| mW | Ice 0 on Ic | 1/270 | 1 → 0 | 318/334 | 0/270 |
| ML-mW | Ice 0 | 9/270 | 3 → 0 | 350/366 | 0/270 |
| ML-mW | Ice 0 on Ic | 4/270 | 2 → 0 | 322/334 | 0/270 |

For isolated held ice 0, only 22/270 sites in mW and 20/270 in ML-mW pass the orientational test alone. For held cubic ice the corresponding counts are 113/270 and 122/270. The coordinate can therefore select structures differently even before the ring test. In the cap experiments the held support has at least 7 contacts with the cap. The orientational test flags 339/576 sites on the cubic support in mW and 342/576 in ML-mW, but just 33/270 and 49/270 in the attached ice 0.

The global sampling coordinate meets its first milestone in 2/9 of the held isolated ice-0 cases in mW and 3/9 in ML-mW. For held Ic it does so in 8/9 and 9/9, and for held Ih in 9/9 in both. The milestones are four and three sites respectively. These are static tests, without a requirement of prior passage through the liquid basin.

The joint label is also imperfectly specific in liquid. It marks 7/270 sites on the held Ih inserts in mW and 5/270 in ML-mW. Both Ic sets give 0/270. Thus even an individual positive label on a surface need not identify a site of the inserted phase.

Decomposing the held ice-0 sites by graph depth from the non-target boundary explains why recall collapses at small sizes and in thin caps ([depth table](data/tables/seed_depth.csv)). At interior sites at least two 3.5 Å bonds inside the target (where ~15.8–16.0 of the 16 nearest neighbors belong to the insert), the joint test recovers 9/11 sites in 80-site mW inserts, 7/10 in 80-site ML-mW inserts, and 4/5 (mW) and 2/3 (ML-mW) across the 20–40-site inserts. However, only 5/270 (mW) and 3/270 (ML-mW) sites in the 20–40-site balls — and 0/270 and 1/270 in the 20–40-site caps — lie at that interior depth; over 80% sit directly on the boundary, where liquid neighbors disrupt both the 4-NN ring multiset and the 16-NN orientational average. Simply loosening the orientational thresholds does not fix this ([threshold sweep](data/tables/seed_threshold_sweep.csv)): lowering the dot-product and connection cutoffs to $S_{ij}>0.65$ and 10 neighbors raises held 20–40-site ice-0 recall only to 50/270 in mW (4/9 inserts with $c_0\ge4$) and 33/270 in ML-mW (2/9), while pushing plain-bath $Q_{\max}$ to 22.7 and 14.7 (47 and 33 false joint hits in three baths) and held Ih false positives to 18/270 and 10/270.

Some released inserts lost more than 4% of their original bonds. Restricting the isolated ice-0 check to inserts retaining at least 96% leaves 7/9 mW inserts (0/200 joint hits) and 5/9 ML-mW inserts (0/150 hits). The held inserts give the cleanest evidence of missed sites. The released values measure label persistence on tracked molecules, with no independent assignment of their final phase.

![Original site tests versus inserted size and phase](figures/fig1_validation_and_liquid_bg.png)

The [size-resolved table](data/tables/seed_recall.csv) gives the held and released results for each phase, including overlap with the largest orientational component, within-target connectivity and hits on the support. [Pooled counts](data/tables/seed_20_40.csv) and [per-insert records](data/controls/seed_frames.csv) include the contact checks. These correlated controls test sensitivity for the specified geometries only. They do not provide a conversion factor from observed counts to a population of actual nuclei.

## 3. What was counted in the original runs

The supplied runs used forward-flux sampling (FFS) with discrete checks and velocity refreshment at branching. The low boundary was $Q\le1$. The recorded milestones were 4, 7, 11, 16, 22, 30 for mW (seed 501) and 3, 5, 7, 10, 13, 16, 20, 25 for ML-mW (seed 1001). A sampled crossing can overshoot a milestone. No barrier location is inferred from a turn in a stage success rate.

The archive has up to the first 40 successful configurations per retained stage. These were selected by the coordinate, reuse ancestors and have different sampling weights from paths. The pooled denominators count saved configurations once each. Stages within a model are combined only as an inventory.

| Archive | Stages | Snapshots | $X\ge1$ | $c_0\ge1$ | $c_0\ge2$ | $c_0\ge4$ | $c_0\ge6$ |
|---|---|---:|---:|---:|---:|---:|---:|
| mW, 200 K | S3–S6 | 160 | 25 | 29 | 2 | 1 | 0 |
| ML-mW, 206 K | S4–S8 | 182 | 70 | 74 | 1 | 0 | 0 |

The single $c_0=4$ row is mW `s6_17.xyz`, with $X=5$, $Q=30$ and $C=16$. In that case all five joint labels in the box are in the largest orientational component, so the connected group also lies inside it (all five lie outside both the detected ice-I core and its first shell). Across all 952 replayed ML-mW segments, one failed S8 trial (`trial 108`, observation 15, $Q=24$) transiently reached $c_0=4$ even though $0/182$ archived snapshots did, illustrating how terminal snapshots can miss transient in-segment events. The [stage table](data/tables/snapshots.csv) separates counts and ancestry coverage. Eight final mW and two final ML-mW snapshots lack a matching successful-trial row in the truncated stage logs. They are counted as snapshots and have unknown roots.

The [precision check](data/tables/crossing_match.csv) reproduces the last observation from the saved full-precision coordinates of all 323 successful mW and 293 successful ML-mW segments. Of these endpoints, 152 and 180 have corresponding archived snapshots (every archived snapshot with a retained stage record). All 18 recorded numerical fields match for each of these 332 snapshots after writing coordinates to the original six significant figures. Rounding changes at least one field in three snapshots per model: in mW, `s3_36.xyz` (`n_Q12_max`: 11 → 12), `s6_8.xyz` (`n_I0_qt08`, `n_I0_4a`), and `s6_14.xyz` (`n_Q12_max`: 31 → 30); in ML-mW, `s4_37.xyz` (`n_I0_ring`, `n_I0_qt08`, `n_I0_4a`), `s6_9.xyz` (`n_I0_qt08`: 127 → 128), and `s8_18.xyz` (`n_Q12_max`: 26 → 22). We use the archived values in the snapshot inventory and full precision in the replay.

Two further checks illustrate the dependence on the label.

* In the [archived low-coordinate background intervals](data/tables/archive_background.csv), the mean of the segment fractions with exact rings is 15.62% in mW (7 intervals) and 14.56% in ML-mW (20). The largest ring-only components reach 31 and 26. The corresponding mean fractions with joint labels are about $4.3\times10^{-5}$ and $2.2\times10^{-5}$. These intervals are themselves selected by the sampling coordinate. They demonstrate background counts without establishing false-positive or false-negative rates for a phase.
* On the same 40 mW S5 snapshots, reducing the required number of connections from 13 to 12 to 11 changes the count with $X\ge1$ from 3 to 11 to 15. At 13 connections, varying the bond cutoff over 3.3, 3.5 and 3.7 Å gives 3, 3, 3 in mW S5 and 17, 18, 18 out of 32 in ML-mW S7. These [threshold checks](data/tables/archive_sensitivity.csv) reuse the original sampling selection.

## 4. Corrected shell comparison

For any label $M$, write $H,H_C,H_S$ for the total, core and shell hits on the **same site mask**. With $S$ shell sites and $B=N-C-S$ outside sites, the per-frame ratio is

$$
 E(M)=\frac{H_S/S}{(H-H_C-H_S)/B}.
$$

The reference is the rest of the box, which can include other ordered sites. We exclude frames with empty shells, $B\le20$ or no outside hits of the tested motif. Zero shell hits with a positive reference give a measured zero. The old mixed count removed sites next to an exact-ring site from the whole-box total alone. It also left core hits in a reference whose size excluded the core. Both issues are corrected. We retract the original finding of enhanced mixed five-ring order.

### Checks in baths and around known ice-I seeds

In the three plain baths per model, the broad mixed-site count averages 812.7 per 1,000 sites for mW and 803.0 for ML-mW. Applying the old neighbor veto to the same sites leaves only 409.7 and 383.3, respectively. This [independent mask check](data/tables/bath_mask_comparison.csv) illustrates the size of the denominator error. We never use the vetoed subset in the revised ratio.

An independent implementation in [reference.py](reference.py) reconstructs the masks from coordinates. Its counts agree with the engine on [all 246 control and bath frames](data/tables/control_mask_check.csv) and on [one replay frame from each of the 14 stages](data/tables/mask_check.csv).

To check the shell contrast on a known target, consider the 20-, 30- and 40-site Ic and Ih inserts. We require at least five core sites and more than half of the detected core to lie in the insert. This guards against using a distant solvent fluctuation as the core. Only 5/18 held frames in mW and 4/18 in ML-mW qualify. Their mean mixed-site ratios are 0.921 (range 0.654–1.132) and 0.907 (0.726–1.023), respectively. No released frame passes these cuts. These [small control sets](data/tables/seed_surface.csv) check the arithmetic in a different setting.

### Matched replay of archived trials

The posted segment averages lack the simultaneous shell and outside counts needed to repair the ratios algebraically. We replayed a complete census of all retained segments from both primary runs with the original parent indices, RNG streams, integration settings and 0.5 ps observation spacing. We checked every retained trial field, including duration, outcome and structural maxima. [AUDIT.md](AUDIT.md) gives the information-loss example, replay design and verification procedure. Historical ratios were removed from all runs, including supplementary runs without a replay.

We use observations with $5\le C<85$ and the geometric conditions above. We average frame ratios within each segment, then weight the included segments equally within a stage. The original pool of successes determines parent selection in both runs. We include success and failure segments. A root is a first crossing from which later segments descend.

**mW.** We replayed all 546 retained segments across all 40 retained first crossings (root IDs 1 through 54), covering all 525/525 eligible archived segments (4,464 eligible frames).

**ML-mW.** We replayed all 952 retained segments across all 22 retained first crossings (root IDs 0 through 21), covering all 535/535 eligible archived segments (3,880 eligible frames).

Fractions show the number used over all eligible segments retained at that stage. Because every retained eligible trial is included, finite-list subsampling error is zero; this still excludes variation from run to run, shared ancestry and uncertainty about the detector. Both final stages have truncated archives.

| Model | Stage | Used / eligible | Roots used | Frames | Mixed five-ring $E$ | Exact-ring $E$ |
|---|---:|---:|---:|---:|---:|---:|
| mW | 1 | 39/39 | 39 | 116 | 1.027 | 0.241 |
| mW | 2 | 108/108 | 39 | 182 | 1.027 | 0.228 |
| mW | 3 | 113/113 | 27 | 314 | 1.023 | 0.266 |
| mW | 4 | 119/119 | 22 | 897 | 1.022 | 0.249 |
| mW | 5 | 100/100 | 15 | 1390 | 1.029 | 0.233 |
| mW | 6 | 46/46 | 9 | 1565 | 1.037 | 0.212 |
| ML-mW | 1 | 5/5 | 5 | 6 | 0.944 | 1.416 |
| ML-mW | 2 | 16/16 | 9 | 17 | 1.044 | 0.566 |
| ML-mW | 3 | 26/26 | 7 | 36 | 1.046 | 0.763 |
| ML-mW | 4 | 45/45 | 7 | 61 | 1.063 | 0.771 |
| ML-mW | 5 | 68/68 | 5 | 188 | 1.080 | 0.575 |
| ML-mW | 6 | 110/110 | 5 | 453 | 1.099 | 0.493 |
| ML-mW | 7 | 148/148 | 5 | 1056 | 1.094 | 0.476 |
| ML-mW | 8 | 117/117 | 4 | 2063 | 1.065 | 0.432 |

For example, in ML-mW S1, trial 15, observation 1 (indices start at zero), 778 mixed sites split into 3 in the core, 9 in the shell and 766 outside. The ratio is $(9/11)/(766/984)=1.051$ for that observation. A high prevalence in the shell alone is unsurprising because the mixed mask already covers much of the outside.

The original figure compared mW S5 and ML-mW S7. The full-census segment means there are 1.029 (100/100 trials) and 1.094 (148/148 trials). Weighting all eligible frames equally instead gives 1.031 and 1.107. Of the included segments, 49/100 and 30/148 reached the next milestone, respectively; separating successes from failures gives mixed five-ring trial means of 1.025 vs. 1.032 at mW S5 and 1.070 vs. 1.100 at ML-mW S7. Pooling all shell and outside counts gives 1.031 and 1.102, respectively. [A standalone calculation](AUDIT.md#direct-check-of-the-two-corrected-comparisons) shows the integer counts for both comparisons. Tracing complete ancestor-to-endpoint lineages to the final retained stage gives [32 mW S1–S6 lineages](data/tables/replay_lineages.csv) (8 roots; mean mixed five-ring $E=1.026$, range 0.948–1.099; exact-ring $E=0.226$; $c_0\ge4$ in 1/32) and 38 ML-mW S1–S8 lineages (4 roots; mean mixed five-ring $E=1.049$, range 0.971–1.163; exact-ring $E=0.358$; $c_0\ge4$ in 0/38). Even these traced lineages end before a verified ice-I product basin and remain subject to the detector limitations in Section 2.

For comparison with smaller replays, at ML-mW S7 the [nested random subsamples](data/tables/sampling_sensitivity.csv) of 2, 4, 6, 8 and 10 trials give means of 1.148, 1.112, 1.099, 1.088 and 1.082, compared with the exact census mean of 1.094. This comparison provides no basis for the previous claim of strong enrichment. It cannot resolve modest differences from unity across trajectories. The [full table](data/tables/corrected_surface.csv) also includes equal-root means and pooled site counts. The [coverage table](data/tables/replay_coverage.csv) includes every retained stage. The [replay records](data/replay) give the underlying integer partitions.

![Corrected mixed and exact ring shell ratios across all retained eligible archived trials](figures/fig2_ffs_and_pathway_contrast.png)

### Ring-only check on the archived configurations

The saved snapshot descriptors give $H,H_S$ for exact rings but omit $H_C$. Bounding $H_C$ by 0 and $C$, subject to region capacities, bounds each ratio and hence its mean. With $5\le C<85$, the lower and upper bounds on the snapshot mean round to 0.242 and 0.277 in mW (158 eligible) and to 0.472 and 0.497 in ML-mW (87 eligible). The [derivation](AUDIT.md) and [individual bounds](data/tables/snapshot_index.csv) are included. The endpoints reflect missing counts only. The lower concentration of this topology near the selected core cannot exclude an ordered ice-0 layer. The core and ring tests share neighbor information, and a shell average loses spatial continuity and lifetime. The [cutoff comparison](data/tables/snapshot_core_limit.csv) shows how the bounds change with the upper limit on the core.

## 5. What the shooting records measure

Shots start at selected configurations with new velocities. The recorded outcomes are first sampled upper versus lower $Q$ hits, with undecided shots at the horizon. We use starts strictly between the reported boundaries and show upper hits divided by decided shots. The two columns within a row refer to distinct starts grouped by the original joint-label count $X$. Parentheses give the number of starts and undecided shots, in that order.

| Set | Lower, upper | $X=0$ | $X\ge1$ |
|---|---|---|---|
| mW 200 K, 16 shots/start | 12, 40 | 12/114 (8, 14) | 4/119 (8, 9) |
| ML-mW 206 K, 16 shots/start | 10, 34 | 3/127 (8, 1) | 0/128 (8, 0) |
| ML-mW 206 K, S8, 32 shots/start | 16, 33 | 22/288 (9, 0) | 11/320 (10, 0) |

ML-mW `s8_31.xyz` starts at $Q=39$, above 33. The original engine checks the boundary after propagation, so this start had 9/32 upper hits. Including it gives the earlier 31/320 for $X=0$. It is excluded from the interior comparison. In mW, assigning all undecided shots to one or the other endpoint would give 12–26 upper hits out of 128 for $X=0$ and 4–13 out of 128 for $X\ge1$.

The [start table](data/tables/shooting_starts.csv) shows that 18 of the original 20 ML-mW S8 starts map to a single root, and the two ML-mW sets share eight configurations. Velocities from one start do not supply independent samples of structures. The [group table](data/tables/shooting.csv) includes equal-start means, counts and censoring bounds. We drop pooled significance and causal interpretations. These short-window results concern an observed proxy and local milestones. They do not establish whether physical ice 0 changes the probability of reaching ice I.

![Upper Q boundary hits, per start and pooled across decided shots](figures/fig3_committor_and_sensitivity.png)

## 6. Relation to the open question

[Leoni et al.](https://arxiv.org/abs/1907.05465) studied cluster stability and cross-nucleation at a grain boundary in mW. [Piaggi et al.](https://arxiv.org/abs/2203.01376) studied seeded nucleation and stacking disorder in an ab initio machine-learning model. Neither observation supplies a pathway fraction for these runs. Here the finite-seed tests constrain interpretation of a proposed detector, and the corrected shell comparison distinguishes mixed motifs from the more specific topology.

To measure the requested fraction would require a detector calibrated for extended order at the relevant sizes and interfaces, temporal and spatial criteria for a layer, and appropriately weighted paths reaching a verified ice-I basin. The choice of sampling coordinate itself requires a check for missed channels. A test of commitment would also need adequately many independent starts near a transition region and endpoints validated as liquid and ice I. The pathway fraction, layer frequency and effect on freezing remain open even for these two models. We draw no path conclusion for ML-BOP, TIP4P/Ice or first-principles models.

[README.md](README.md) gives the reproduction commands. [AUDIT.md](AUDIT.md) explains which historical quantities were recoverable.

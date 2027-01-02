# [PC-2220] Ice-0 labels in mW and ML-mW snapshots — the counts do not exclude small ice-0 nuclei

### Problem

[Role of metastable ice 0 intermediates in homogeneous ice nucleation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2220)

### Which open part does this address?

We test whether a combination of ring topology and orientational order can be used to count visits to ice 0 in small, growing clusters. The analysis concerns two monatomic models in periodic boxes of 1,000 sites at a target pressure of 1 bar. It also checks how often ring motifs appear in the first shell of a detected ice-I core.

### Result

In the archived forward-flux configurations the largest connected group passing both site tests reached four labels in mW at 200 K (one of 160 configurations with at least four) and three in ML-mW at 206 K (zero of 182 with at least four). **The counts do not exclude small ice-0 nuclei.** The orientational coordinate can miss a small insert, and its sensitivity depends on structure. We withdraw the earlier negative conclusion about extended ice 0 and the interpretation of the sampling coordinate as equally sensitive to all polymorphs.

In new controls with isolated ice-0 inserts held in liquid at sizes 20, 30 and 40, the joint test detected 8 of 270 known sites in mW and 9 of 270 in ML-mW. The largest connected groups on the inserts had only two and three sites. An ice-0 cap on cubic ice also gave low recall (1 of 270 sites in mW and 4 of 270 in ML-mW).

The revised calculation uses the same mixed five-ring flag in the shell and outside it, excluding the core from the reference. In a complete replay census of all retained archived segments (546 mW and 952 ML-mW segments; 525 and 535 eligible trials), the corrected mean mixed five-ring shell-to-outside ratio is 1.029 for mW stage 5 (all 100 eligible segments) and 1.094 for ML-mW stage 7 (all 148 eligible segments). For exact ice-0 ring signatures, the full-census stage means are 0.233 at mW stage 5 and 0.476 at ML-mW stage 7, consistent with the algebraic outer bounds on the archived snapshot means of 0.242–0.277 in mW (158 eligible) and 0.472–0.497 in ML-mW (87 eligible). The earlier enrichment claim and superseded ring-depletion ratios are withdrawn. Shooting counts describe short-window crossings of the chosen coordinate (12/114 vs. 4/119 in mW, 3/127 vs. 0/128 in ML-mW, and 22/288 vs. 11/320 in ML-mW S8 after excluding one out-of-window start). The effect of actual ice 0 on reaching ice I remains unresolved.

### Claim

Partial result. The fraction of full reactive paths visiting an extended ice-0 cluster or developing an ice-0 layer is unmeasured, including in these coarse-grained models.

### Materials and context

The [revised analysis](solution.md), [reproduction instructions](README.md) and [data audit](AUDIT.md) accompany this post. The questions here differ from the cluster energetics and grain boundaries studied by [Leoni et al.](https://arxiv.org/abs/1907.05465) and the seeded rate calculations of [Piaggi et al.](https://arxiv.org/abs/2203.01376).

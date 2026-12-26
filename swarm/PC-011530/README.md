# PC-11530: Single-configuration indicator (cage stiffness plus empty-cone angle) ranks tunneling-defect sites in a model glass above soft-mode baselines

For 3D non-additive polydisperse soft spheres (N=1000, density 1.0), the z-scored sum of -ln(relaxed local cage stiffness) and -(largest empty neighbour-cone cosine), with no fitted weights, places the top-moving particle of low-splitting double wells (splitting below 3E_thr=0.004587) in the top 5% in 0.739 of 65 cases (48 glasses, Tf=0.070) and 0.789 of 19 cases (22 glasses, Tf=0.092), versus 0.050 for random ranking and 0.231 and 0.316 for the soft-mode baseline QLM_sum_cw, evaluated on one of the minima of each pair. Evaluated on the starting inherent structure instead, the fractions are 0.631 and 0.579.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11530

Limits: The low-splitting threshold is 3E_thr; below the stricter 0.0015 there are only 13 and 3 cases, and on a shallow symmetric double-well subset the indicator ranks high-splitting wells above low-splitting ones. At Tf=0.092 the gain over relaxed cage stiffness alone is marginal in mean rank (p=0.049) and absent in top-5% recall. Several indicator variants were compared on the same data, and some refined transition paths showed an extra intermediate minimum (3 of 10 audited).

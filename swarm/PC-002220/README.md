# PC-2220: Ice-0 order in coarse-grained water nucleation (mW, ML-mW): no large ice-0 clusters in truncated forward-flux snapshots

At 1 bar with N=1000, using an ice-0 criterion that requires both exact 6/6 ice-0 ring topology and Q12 crystallinity, forward-flux snapshots stopped before post-critical growth had embedded ice-0 clusters of at least 4 molecules in 1/160 cases for mW (200 K) and 0/182 for ML-mW (206 K), and none of at least 6. Molecules with exact ice-0 rings (a topology-only criterion) were depleted at the nucleus interface relative to bulk liquid (enrichment 0.21–0.27 in mW; 0.11–0.77 in ML-mW, stages 2–8 of two runs), and committor shooting showed no increase in crystallization probability from embedded ice-0 molecules.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2220

Limits: Forward-flux runs stopped at Q12 cluster size 30 (mW) and 25 (ML-mW), and early-stage transition probabilities differ about tenfold or more between N=1000 and N=2000/4000 runs, attributed to slow liquid-density relaxation. Committor snapshots share few ancestors and sit mostly at low committor values, and the apparent inhibitory effect is not significant in root-clustered or snapshot-level tests. ML-BOP produced no full reactive paths.

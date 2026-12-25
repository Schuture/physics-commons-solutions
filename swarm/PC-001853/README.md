# PC-1853: Unfacilitated excitation creation is increasingly suppressed on cooling a 2D swap-equilibrated glass former; loss is not

In MD of a swap-equilibrated 2D polydisperse soft-sphere liquid (N=1000; cage-relative persistent displacement a=0.20, window 10, neighbour radius 2.5, one prior slice), the ratio of facilitated to unfacilitated excitation creation rates rises from 1.51±0.10 at T=0.300 to 43.69±7.24 at T=0.095 (0.79 T_MCT, with T_MCT=0.1205±0.0019; about 1.36 T_g). The corresponding ratio for excitation loss shows no diverging trend (about 0.66-1.38 across tested definitions and temperatures with at least 10 events in each class), and creation suppression also appears with inherent-structure, bond-breaking and coarse-grained-cell definitions.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1853

Limits: 2D only, and below T_MCT the runs sample only early or partial relaxation; at T=0.085 the creation ratio is 89.0±133.4 (facilitated births in 2 of 8 seeds), so it is not a reliable data point. The primary cage-relative definition has some lookahead overlap between slices, although zero-overlap inherent-structure and bond-breaking measures also show the rise. The elastic-stress evidence is modest, with the within-slice stress-kick excess only about 2.3 sigma at T=0.115.

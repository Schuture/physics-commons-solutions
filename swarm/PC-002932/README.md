# PC-2932: BP tensor-network benchmarks for coherent TFIM annealing: effects of coupling scale, girth and bicliques, plus a finite-girth bound

For H(s)=J(s)ΣJ_ij Z_iZ_j−Γ(s)ΣX_i with J=s, Γ=1−s, BP simple-update evolution benchmarked against exact Z2-sector results (N≤20) shows, for ±1 couplings at N=16, degree 3, t_a=2, that the mean nearest-neighbour correlator error falls from 0.0535 to 0.0006 as girth rises from 3 to 6. On K_{5,5} (±1, t_a=5) adding loop corrections up to order 4 raises the error from 0.358 to 0.906, and on K_{6,6} (bond dimension 3) multiple BP fixed points occur. A proposition with proof gives exactness of untruncated BP simple-update on finite trees and a Lieb-Robinson bound between exact dynamics on a finite-girth graph and on the local tree around a site or edge.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2932

Limits: Small sample sizes (mostly n=2–10, some n=1) on small graphs; results up to N=64 are BP self-consistency measures, not errors against exact values, and K_{6,6} is limited to bond dimension 3. The bound compares exact evolutions and does not control loopy BP-SU error, and breakdown times depend on the schedule and its normalization.

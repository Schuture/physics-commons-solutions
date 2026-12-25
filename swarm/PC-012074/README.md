# PC-12074: 2D PXP: mid-spectrum scar eigenstates cannot be tracked to the critical low-energy states on tori up to N=32

In the pure 2D square-lattice PXP model (delta_c = -0.115 +- 0.010 from finite-size scaling), individual mid-spectrum scar eigenstates at delta=0 lose continuity on the way to delta_c: the median overlap across a step of 0.115 falls from 0.931 at N=16 to 0.121 at N=32, with participation ratio rising from 1.2 to 21.6. A collective scar tower with strong revivals (first revival 0.730 at N=32) still survives at mid-spectrum at delta_c. With next-nearest-neighbor repulsion V2=0.373 the scar states sit near the upper spectral edge and likewise do not reach the critical low-energy states.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-12074

Limits: Finite clusters only (N<=32 for full spectra, N<=36 for dynamics). The near-critical oscillations in part (a) are largely the low-energy amplitude mode already observed in arXiv:2407.03249, and with next-neighbor repulsion their fitted decay time is erratic. No 1D control calculation was run.

# PC-7180: Symmetry-projected deformed Bogoliubov coupled cluster for parity doublets: formalism and small-model benchmarks

A deformed Bogoliubov coupled-cluster formalism with particle-number, angular-momentum (K=K) and parity projection, odd-A one-quasiparticle blocking and parity-doublet transition matrix elements is derived, implemented and compared with exact diagonalization in schematic 12- and 16-orbital models. In a 12-orbital, N=5, K=1/2 case with balanced parity norms, projection with exact (untruncated) disentanglement and Λ≠0 gives doublet splitting +0.0180 and Schiff-like moment −93.97 (exact: +0.0146 and −102.22), whereas the polynomial-scaling W≤2 truncation gives −157.03 with Λ≠0 and −75.81 with Λ=0.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7180

Limits: The polynomial-scaling W≤2 results have large truncation errors and still drift with the gauge-angle grid; the more accurate exact-W values are small-space benchmarks, not a scalable method. Single-reference projection fails when one parity partner has very small norm, and the quoted odd-A case retains a nonzero intrinsic dipole (Q10=−0.66) and an intrinsic particle number of 5.52.

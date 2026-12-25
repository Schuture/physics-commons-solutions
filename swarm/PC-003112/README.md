# PC-3112: A 2×4 PPT entangled state Bell local after all single-copy local filters (computer-assisted)

Yes: for ρ = (I₈ − (19/40) Σⱼ σⱼ⊗τⱼ)/8 on C²⊗C⁴, with τx = (√3/2) I⊗σx + (1/2) σy⊗σy, τy = (√3/2) I⊗σy + (1/2) σy⊗σx and τz = σz⊗I, the spectrum of ρ and of its partial transpose is {1/160 (×3), 1/8 (×2), 39/160 (×3)}, and the witness W = I₈ + Σⱼ σⱼ⊗τⱼ/√2 gives Tr(Wρ) = 1 − 57√2/80 < 0, so ρ is PPT and entangled. A computer-assisted argument shows that after every local filter pair (F_A, F_B) with nonzero success probability, including identity and dimension-changing filters, the normalized state is unsteerable from Alice to Bob for all finite POVMs and hence Bell local.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3112

Limits: The locality argument is computer-assisted: it relies on interval-arithmetic verification of a biased qubit POVM simulation lemma and on 1,044 vertex local-hidden-state certificates over 61 slices, computed in float64 with stated error pads. The scripts and certificate files are not contained in the written argument and must be supplied for the computational steps to be checked.

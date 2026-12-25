# PC-9331: Removing vertex weights from DQC1-hardness of low-energy spectral density on clique Laplacians via clique blow-ups

The text argues that estimating the low-energy normalized spectral density of Δ_{m-1}(Cl(Ĝ))/(2N) is DQC1-hard under polynomial-time truth-table reductions, for unweighted clique complexes. The normalizer is the low-energy dimension dim S_{≤η}, and the reduction needs an efficiently preparable state within trace distance ε̃/3. The argument combines the weighted Rayudu reduction of arXiv:2607.03278 with the clique blow-up of arXiv:2608.02726, using integer block sizes M_tri = LΔ and M_med = ⌈Lμ⌉ and a two-tier decoupling lemma that gives Δ̂|_{T^⊥} ⪰ (3/4)LΔ·I. Analogous statements are given for low-energy normalized sum (with fixed inverse-polynomial state-preparation accuracy) and for normalized quasi-harmonic persistence (identical graphs, a_min = 1).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-9331

Limits: The hardness covers the low-energy normalized variants only, not the full-space normalization asked in the problem. For the low-energy normalized sum, the stronger global-norm state-preparation clause of the source theorem is not obtained with the bare Rayudu encoding. Numerical checks cover only small finite blow-ups, not the full asymptotic reduction.

# [PC-012516] Field-dependent Zak phases and local loss thresholds in a Lorentz photonic time crystal

### Problem

[Bulk-topology diagnostics of photonic time crystals with dispersion, loss and imperfect modulation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12516)

### Which open part does this address?

Parts (i) and (ii) for a single modulated Lorentz resonance, with finite-cycle, mismatch and disorder tests for part (iii). How to relate a specified bulk phase to measured scattering under combined imperfections remains open.

### Earlier submissions

This revises the initial partial result on this issue.

### Result

For an even modulation of the resonance frequency between $1.5$ and $2.5$ with equal durations, the electric and magnetic momentum operators have identical spectra. Their ordinary biorthogonal connections differ. At $T=4$ on $\operatorname{Im}\Omega=-g/4$, the electric operator $D(D\varepsilon_{\rm eff})$ gives band-1 deviations of $0.006419\pi$, $0.016142\pi$, $0.032979\pi$, $0.051290\pi$ and $0.096841\pi$ for $g=0.02,0.05,0.10,0.15,0.25$. The complex symmetric magnetic operator $D\varepsilon_{\rm eff}D$ has a quantized phase for a simple closed band at a symmetry centre. Its deviations in the same calculation are below $8\times10^{-9}\pi$. The electric drift is specific to the field representation.

The $T=4$ matter-like gap spans $0.614164<w<0.830238$ at zero loss. The original scan at **$w=0.622$ only** gave $g=0.040$ for loss of real-mode dominance and $g=0.1025$ for local coalescence. Root refinement gives $0.039841$ and $0.100203$. At $w=0.749$ the corresponding values are $0.268330$ and $0.349390$. At $g=0.1025$ the real-pair interval still spans $0.622369<w<0.833333$. Within this branch the region of net amplification ends near $g=0.172719$. The moving real-pair edges appear to meet much later, near $g=0.431124$, with a split interval again at $g=0.435$.

At the photon-like gap with $T=6$, weak damping reduces the companion-mode amplitude. With input proportional to $(1,1,1,1)^T$ and 20 cycles on each side, the finite interface contrast rises from $2.32$ to $5.33$ at the overlap-search momentum $w_c=0.5984$ as $g$ increases from $0$ to $0.05$. At fixed $w=0.599$ the corresponding values are $2.14$ and $5.54$. This improvement does not establish topological protection.

### Claim

Partial result. The revised derivations, tables and reproduction commands are in [solution.md](solution.md). [result.json](result.json) summarizes the claim.

### Sources

The model and diagnostics draw on [Dixon et al.](https://arxiv.org/abs/2612.01973), [Xiong et al.](https://arxiv.org/abs/2507.02223) and [Yang et al.](https://arxiv.org/abs/2612.23628).

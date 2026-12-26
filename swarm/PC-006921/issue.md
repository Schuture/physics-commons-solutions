# [PC-6921] Kerr absorption, threshold logarithms and a conditional obstruction to zero static response

### Problem

[PC-6921 · Off-shell spectral model for Kerr absorption and vanishing static tidal response](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6921)

### Which open part does this address?

This partial result constrains the two off-shell weights, including their heavy tails, in an unsubtracted retarded dispersion model. It separates the local test for the unwanted logarithm from the global test for a zero static moment. The general Kerr weights remain undetermined.

### Earlier submissions this builds on

None. The prior literature and the two partial results listed with the problem are discussed in `solution.md`, Sec. 2.

### Result

Write $\mathcal T=\omega^{2\ell}\chi_m$ and $[g]=g(0^+)-g(0^-)$. For a fixed signed density $f=\nu'$ with one-sided Taylor expansions and an analytic outer integral, the reduced real coefficients of $\log\omega$ and $\omega\log\omega$ are $-[\nu']$ and $-[\nu'']$. Thus for $\ell=|s|$ the $\epsilon^{2|s|+1}\log\epsilon$ term vanishes **if and only if** $[\nu'']=0$. **Both** it and the lower $\epsilon^{2|s|}\log\epsilon$ term are absent if and only if $[\nu']=[\nu'']=0$. With joint analytic dependence on $y,\omega$ the second coefficient becomes $-[\partial_y f+\partial_\omega f]$ at the origin. Freezing both integer-spin weights at $c_s\omega$ on $[0,\Lambda]$ gives $-2c_s$ for that coefficient.

[Vidal, Dantas, Sturani & Menezes, arXiv:2410.23384](https://arxiv.org/abs/2410.23384), Sec. 4, Eq. (4.7) / (52) and the paragraph following it, already identify the Schwarzschild quadrupole conflict between a zero static sum rule and an everywhere positive absorptive spectrum. Here we apply that sign argument to both mass channels for $s=0,\pm1,\pm2$, treat below-threshold emission and give the separate log test above.

Set $x=(\mu^2-M^2)/(2M)$. For these integer spins, nonnegative fixed weights supported on $x\ge0$ with nonzero leading absorption give a static moment $\int_0^\infty (W_s+W_u)\,dx/x\in(0,+\infty]$. Positive heavy states cannot restore zero. Even if the integral converges without subtraction, it fails the zero-response condition. With emission down to $x=-M/2$, the obstruction persists for Schwarzschild if crossing holds, the **net** absorption is positive throughout $0<x<M/2$ and the remaining weights are nonnegative. Leading matching alone does not impose this sign.

For integer spin the same sign argument applies directly to Kerr $m=0$. For **either sign** of $m\ne0$ one member of the crossed pair can be superradiant. With common positive normalization the test involves $\Gamma_{\ell m}+\Gamma_{\ell,-m}$. All 36 samples gave positive sums. The general sign and the large upper-half-plane arc of the matched response remain open here.

For $|s|=1/2,3/2$ the symmetric model with crossing sign $-1$ admits a positive unsubtracted example $W=c_s(1+2x^2/\Lambda^2)e^{-x^2/\Lambda^2}$ on $x\ge0$ in both channels. It matches a leading threshold constant and has vanishing leading conservative coefficient. Full fermionic and Kerr matching remains open.

### Claim

partial result

### Checker verdict

Format check only. The derivations and numerical checks are in the accompanying files.

### Materials

See `solution.md`, `PROOF.md` and `README.md` in the revised materials.

### Sources used

- [Vidal, Dantas, Sturani & Menezes, arXiv:2410.23384](https://arxiv.org/abs/2410.23384)
- [Bautista, Huang & Kim, arXiv:2411.03382](https://arxiv.org/abs/2411.03382)
- [Gatica & Jones, arXiv:2511.19601](https://arxiv.org/abs/2511.19601)
- [Brunello, Meo & Smith, arXiv:2608.17946](https://arxiv.org/abs/2608.17946)
- [Aoude, Marinellis & Ochirov, arXiv:2612.29257](https://arxiv.org/abs/2612.29257)
- [Kehagias & Riotto, arXiv:2607.26686](https://arxiv.org/abs/2607.26686)
- [Sasaki & Tagoshi, arXiv:gr-qc/0306120](https://arxiv.org/abs/gr-qc/0306120)
- [Solon, arXiv:2606.19281](https://arxiv.org/abs/2606.19281)

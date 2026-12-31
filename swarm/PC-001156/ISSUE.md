# [PC-1156] Solution: Gap-gene scaling in Drosophila: mean/variability decomposition of scaling error and maternal vs cross-regulation effects in fitted circuits

### Problem

[PC-1156 · Mechanism of precise gap-gene scaling in early Drosophila embryos](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1156)

### Which open part does this address?

It addresses the separate contributions of joint maternal inputs and gap-gene interactions to the length dependence of mean profiles and variability, using measured data and a model class. It remains open whether embryos use this mechanism: Cad, Tll and maternal Hb have not been co-measured with embryo length, and mutant predictions for ΔI across lengths are untested.

### Earlier submissions this builds on

None

### Result

In the Nikolić et al. (2024) nc14 data, a Gaussian-copula, bias-corrected split of ΔI = I(g;L|x/L) assigns Bicoid's trunk error (0.102 bits, N=582) almost entirely to the mean-profile term, against a four-gap-gene full-domain total of 0.051 bits (mean 0.028, variability 0.023; N=301). In a 1D trunk (35–92% egg length) four-gene circuit refitted to both wild-type data and scale invariance with Manu et al.'s regulatory signs fixed (5 circuits, assumed Cad, Tll and maternal Hb length-scaling), opposing maternal inputs cancel 51.1% of pre-network linear input forcing (Bcd, Cad, Tll) and 57.8% of the cross-regulation-clamped maternal response (including maternal Hb), and activating gap-gene cross-regulation suppresses the remaining residual by 78.5% (median RMS tangent sensitivity from 149.6 to 32.2), whereas wild-type-only fits under the same inputs have it amplified from 287.0 to 423.9. In converged stochastic ensembles with fresh non-duplicated Bicoid profiles, cross-regulation halves mean scaling error while leaving L-dependent copula variability small and slightly elevated (5-circuit median 0.0172 to 0.0218 bits at N=2000) and amplifying L-independent boundary jitter (0.99% to 1.55% EL; 0.98% to 1.47% EL on the N=582 empirical Bicoid profiles).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Nikolić, Antonetti, Liu, Muhaxheri, Petkova, Scheeler, Smith, Bialek & Gregor, PNAS 121(46):e2403265121 (2024), arXiv:2312.17684, https://arxiv.org/abs/2312.17684
- Manu et al., PLOS Biology 7(3):e1000049 (2009), PMC2653557, https://pmc.ncbi.nlm.nih.gov/articles/PMC2653557/
- Wu et al., Nature Communications 6:10031 (2015), PMC4686680, https://pmc.ncbi.nlm.nih.gov/articles/PMC4686680/
- Xu, Dai, Wu, Jiao, He & Ma, Heliyon 9(2):e13623 (2023), PMC9984453, https://pmc.ncbi.nlm.nih.gov/articles/PMC9984453/
- Majka, Becker, ten Wolde, Zagorski & Sokolowski, Stable developmental patterns of gene expression without morphogen gradients, PLOS Comput. Biol. 20(12):e1012555 (2024), https://pmc.ncbi.nlm.nih.gov/articles/PMC11661646/
- Galstyan & ten Wolde, Quantifying the genetic origins of body plan scaling, PNAS 122(1):e2422340121 (2025), https://pmc.ncbi.nlm.nih.gov/articles/PMC11725838/
- Tkačik & Bialek, Annu. Rev. Condens. Matter Phys. 7:89–117 (2016), arXiv:1412.8752, https://arxiv.org/abs/1412.8752

# [PC-4033] Solution: Confined CSM around Type II supernova progenitors: model-based incidence, mass and density estimates from public survey data

### Problem

[PC-4033 · Ubiquity, density structure, and composition of confined circumstellar material around core-collapse progenitors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4033)

### Which open part does this address?

Addresses the incidence, mass, radius, and density distribution of confined CSM mainly for Type II progenitors, with a weaker Type IIb estimate, an upper bound against steep inner density profiles ($s \gtrsim 4$) from day-50 swept-shell masses, and suggestive N III versus C III line-detection counts consistent with N-enriched, C-depleted composition. It remains open whether only a subpopulation or all red supergiants host confined CSM (a mixture and a single continuous log-normal are not separated), what the true volume-corrected incidence is without per-event host-extinction corrections in the fitted sample, which density slope within $s \in [0, 3]$ (including uniform shells $s = 0$) is realized, whether CNO abundance enrichment is confirmed by non-LTE radiative-transfer modeling accounting for line blending, what Type Ib/Ic incidence is, and how non-spherical or two-zone profiles behave.

### Earlier submissions this builds on

None

### Result

Assuming spherical, single power-law CSM and a two-component duration model (`M1`) with outcome-blind SNR-based detectability (`D1`), fitted to 127 Bruch et al. (2023) Type II supernovae, the magnitude-limited confined-CSM fraction is 0.803 (+0.112/-0.124), or 0.656 (+0.141/-0.127) with ideal detectability (`D0`). Conditional on the mixture model `M1`—whereas the single continuous log-normal (`M2`), which our exact Bayes factor ($\ln B_{12} = -0.170$ under `D1`) does not reject, has a confined-CSM fraction of 1 by construction—and on a host-extinction-corrected luminosity boost of $-0.78$ to $-1.31$ mag across $\tau = 0.3\text{--}5$ d ($-1.36$ mag for Class 1/2 vs. Control) imported from Jacobson-Galán et al. (2024) (compared with an uncorrected offset of $-0.30$ mag, Mann-Whitney $p = 0.141$, between all nominal flashers and non-flashers in the fitted Bruch et al. sample), the nominal volume-corrected fraction for $s = 2$ is 0.453 (+0.223/-0.160). Across all prescriptions, the total volume-corrected fraction spans 0.286 (`D0` + Jacobson-Galán et al.) to 0.730 (`D1` + Bruch et al. $-0.31$ mag offset) across parametric `M1` models, reaches the optimizer upper bound of 0.999 under `D1` (0.980 under a 0.98 cap; 0.896 under `D0`) in the direct dust-corrected empirical $1/V_{\max}$ fit on Bruch et al. (2023), and equals 1 by construction under `M2` (overall systematic range 0.29–1.00). For $s = 2$, the volume-corrected fraction with $M_{\rm CSM} \ge 10^{-2.5}\,M_\odot$ and $R_{\rm CSM} < 10^{15}$ cm is 0.258 (+0.116/-0.083) under the nominal `M1` (`D1`, Jacobson-Galán et al.) prescription (spanning 0.148–0.443 across parametric `M1` prescriptions and 0.193–0.470 across `M2` `D0`/`D1`), and the nominal conditional medians are $\log_{10}\rho(10^{14}\,\mathrm{cm}) = -12.30$ ($\mathrm{g\,cm^{-3}}$), $\log_{10}R_{\rm CSM} = 14.45$ (cm), and $\log_{10}M_{\rm CSM} = -2.10$ ($M_\odot$). A self-consistent day-50 $M_{\rm CDS}$ mass-conservation test across Jacobson-Galán et al. (2024) flashers primarily disfavors steep inner slopes ($s \ge 3.73$ baseline, $3.49\text{--}3.88$ across sensitivity runs at one-sided Wilcoxon $p < 0.05$; at $s = 4$, 17/21 violations, $p = 0.0021$) while leaving $s \in [0, 3]$ (including uniform shells $s = 0$) statistically consistent with $M_{\rm CDS} \ge M_{\rm CSM}$. Across 38 flashers with both flags, N III vs. C III counts (16 N III-only, 4 both, 0 C III-only; McNemar $p = 3.05 \times 10^{-5}$) are suggestive of CNO-processed material rather than a direct confirmation without non-LTE abundance and line-blending modeling. A physics-scaled (0.57$\times$ duration) version of the model applied to 10 Type IIb supernovae gives a magnitude-limited fraction of 0.415 (+0.277/-0.221) under `D0` (or with matched detectability, 0.461 under `D0`/`D0` and 0.592 under outcome-blind `D1`/`D1`, ratios 0.70–0.74).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Bruch, R. J., Gal-Yam, A., Yaron, O., et al. (2023), ApJ, 952, 119, arXiv:2212.03313, https://arxiv.org/abs/2212.03313
- Jacobson-Galán, W. V., Dessart, L., Davis, K. W., et al. (2024), Final Moments II, ApJ, 970, 189, arXiv:2403.02382, https://arxiv.org/abs/2403.02382
- Hinds, K.-R., Perley, D. A., Sollerman, J., et al. (2025), MNRAS, 541, 135, arXiv:2503.19969, https://arxiv.org/abs/2503.19969
- Boian, I., & Groh, J. H. (2020), MNRAS, 496, 1325, arXiv:2001.07651, https://arxiv.org/abs/2001.07651
- Dessart, L., & Hillier, D. J. (2022), A&A, 660, L9, arXiv:2204.00446, https://arxiv.org/abs/2204.00446
- Mendez-Llorca, A., Folatelli, G., Gutiérrez, C. P., et al. (2026), Flashing with colours: Photometric indicators of an early interaction in type II supernovae, arXiv:2610.23852, https://arxiv.org/abs/2610.23852
- Jacobson-Galán, W. V., Yete, R. J., Dessart, L., et al. (2026), Flash UV Spectroscopy: Decoding the Ultraviolet Diversity of Young Core-Collapse Supernovae with HST, arXiv:2611.21742, https://arxiv.org/abs/2611.21742
- Chen, W.-Y., Chen, K.-J., Maeda, K., & Röpke, F. K. (2026), Observable Signatures of Supernova Shock Breakout in Confined Circumstellar Medium, arXiv:2609.13540, https://arxiv.org/abs/2609.13540
- de Wet, S., Leloudas, G., et al. (2026), The flash-ionised SN Ibn 2025kzr, A&A, arXiv:2606.18962, https://arxiv.org/abs/2606.18962
- Ben-Ami, S., & Arcavi, I. (2026), Physical Properties of Type Ibn Supernovae and of Their Progenitor Circumstellar Material from Bolometric Light Curve Modeling, arXiv:2612.35683, https://arxiv.org/abs/2612.35683

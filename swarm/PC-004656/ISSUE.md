# [PC-4656] Solution: Excitations, 11A structures and rearranging regions tracked on the same trajectories in three 3D Kob-Andersen liquids

### Problem

[PC-4656 · Spatiotemporal link between short-time excitations, locally favored structures, and long-time cooperatively rearranging regions in supercooled liquids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4656)

### Which open part does this address?

Tests on the same trajectories whether excitations taken strictly before the CRR displacement window predict or cluster into later CRRs relative to random, species-blind mobility-matched, and species-stratified/boundary-safe mobility-matched nulls (keeping discrete excitations separate from avalanches and gapped windows separate from adjacent ones), measures non-look-ahead (pre-window) 11A motif persistence and non-LFS active/quiescent zone controls, and quantifies matched-$\tau_\alpha$ cross-model differences with independent-run uncertainties across three 3D KA liquids. It stays open whether strictly prior excitations exceed species-stratified, boundary-safe prior-mobility-matched nulls in the much deeper regime ($\tau_\alpha \ge 10^6$, such as KA 2:1 at $T=0.48$), what accounts for the remaining prospective gap between pre-window persistent LFS and short-window excitation depletion, and how these results generalize to glass formers with other locally favored structures.

### Earlier submissions this builds on

None

### Result

In multi-seed MD ensembles of LJ Kob-Andersen 2:1 ($T=0.62$, $M=5$; $T=0.55$) and 80:20 ($T=1.50$, $M=3$; $T=0.52$, $M=5$; $T=0.455$, $M=3$) and WCA 80:20 ($T=0.36$, $M=5$; $T=0.31$, $M=4$; $T=0.285$) ($N\approx 1000\text{--}4000$, partially quenched coordinates, TCC 11A motifs, $a=0.5\sigma$), strong same-window avalanche–CRR Jaccard overlap ($J=0.30\text{--}0.37$ vs. random $0.013\text{--}0.017$; extending Ortlieb et al., arXiv:2103.08060, Fig. 4(d)) is largely accounted for by single-particle mobility matching (mobility-matched null $J_{\mathrm{mob}}=0.24\text{--}0.31$, clustered mobility null $0.33\text{--}0.40$). Taking excitations strictly before the CRR displacement window enriches later top-5% CRRs by $1.8\text{--}3.2\times$ above random (vanishing at $T=1.50$ under the commitment-gapped window `gapp`: $1.002\pm 0.033$ vs. $0.993\pm 0.006$). With identical equal-window weighting on both sides across the 22 saved multi-seed supercooled runs, discrete `gapp` excitations exceed the species-blind 22-stratum prior-mobility null in 19/22 runs ($+5.7\text{--}5.8\%$ at milder state points, $+17.3\%$ for WCA $T=0.31$ and $+12.7\%$ for LJ 80:20 $T=0.455$ at $\tau_W=100$; similarly for `ex_jacc` [19/22] and fixed-displacement CRRs [19/22]), whereas prior avalanches (`av_jacc`: 9/22) and self-excluded neighbors (`R_nb13`: 9/22) do not systematically exceed the null, and adjacent (`adj`, 17/22 below null) and short (20/22 below null; $-4.6\%$/$-30.7\%$ even at $T=1.50$) windows fall below the null due to detector plateau overlap into $[t_s, t_s+\tau_W]$. An independent 25-run verification ensemble confirms that this species-blind `gapp` excess persists under identically weighted pooled estimators (21/22 supercooled runs, $+8.4\text{--}16.8\%$, vs. 18/22 equal-window, $+7.8\text{--}14.7\%$), and shows it is driven primarily by small-B-particle over-representation in discrete $a=0.5\sigma$ excitations relative to species-blind prior-displacement strata ($f_B=0.54\text{--}0.67$ vs. $0.47\text{--}0.57$; $0.86\text{--}0.92$ in isolated excitations): stratifying the exact same prior displacement by species (A and B separately) eliminates the excess across four of five supercooled ensembles ($-1.3\%$ to $+1.6\%$) and halves LJ 80:20 $T=0.455$ ($+7.3\pm 2.5\%$ equal-window, $+9.4\pm 0.9\%$ pooled), which drops to $+2.6\pm 3.1\%$ (11/22 runs overall) under a boundary-safe box-averaged species-stratified null. Measuring 11A persistence strictly before the CRR window reduces CRR participation prospectively ($R_{\mathrm{tot}}=0.56\text{--}0.67 \to R_{P,\mathrm{pre}}=0.20\text{--}0.45$) without closing the gap to short-window excitation depletion ($R_{\mathrm{EX}|\mathrm{LL}}=0.04\text{--}0.15$), and applying the active/quiescent split to non-LFS particles gives the same strong contrast ($R_{\mathrm{nLFS,act}}=1.39\text{--}1.82$, $R_{\mathrm{nLFS,qui}}=0.18\text{--}0.31$) with dissolved LFS remaining depleted relative to non-LFS inside active zones ($R_{D,\mathrm{act}}/R_{\mathrm{nLFS,act}}=0.63\text{--}0.91 < 1$). Earlier claims of circular-free quantitative gap explanation, crowding-amplified over-representation in CRRs, and bit-for-bit MD reproduction are withdrawn; independent-run matched-$\tau_\alpha$ comparisons confirm strong $f_{\mathrm{LFS}}$ and $\tau_{\mathrm{LFS}}^{\mathrm{cont}}$ contrasts while finding no significant cross-model difference in instantaneous $R_{\mathrm{CRR}|\mathrm{LFS}_0}$ or $\Lambda_{\mathrm{rate}}$.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Lang, Scalliet, & Royall, Phys. Rev. E 111, 055415 (2025), arXiv:2408.12738, https://arxiv.org/abs/2408.12738
- Ortlieb, Ingebrigtsen, Hallett, Turci, & Royall, Nat. Commun. 14, 2621 (2023), arXiv:2103.08060 (incl. Fig. 4(d)), https://pmc.ncbi.nlm.nih.gov/articles/PMC10163050/
- Ji, Pica Ciamarra, & Wyart, PNAS (2025), https://pmc.ncbi.nlm.nih.gov/articles/PMC11929468/
- Pica Ciamarra, Dyre, Lerner, & Wyart, arXiv:2603.05209, https://arxiv.org/abs/2603.05209
- Malins et al., J. Chem. Phys. 139, 234506 (2013)

# [PC-6475] Solution: Calibrated static control and evolved-CDM refit of GD-1 radial-velocity dispersion: progenitor- and cocoon-dependent residual compactness

### Problem

[PC-6475 · Origin of excess compactness of low-mass dark matter subhalos inferred from GD-1 stream kinematics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6475)

### Which open part does this address?

It addresses whether GD-1's spatially varying thin-stream velocity dispersion still requires unusually compact low-mass perturbers once cosmological CDM subhalo tidal evolution, host growth, stream-history and progenitor-location uncertainty, cocoon contamination, and rare strong encounters are included. Still open are pinning down GD-1's progenitor location and dissolution epoch, tighter binary-scatter constraints, full N-body assembly history with the Galactic bar and molecular clouds, joint thin-stream/cocoon/spur modeling, and nonlinear inference for 10–12 Gyr streams.

### Earlier submissions this builds on

None

### Result

Replacing the previous split-normal approximation (`D0_nib26`) with the exact digitized marginal posteriors of Nibauer et al. (2026, Fig. 10; `D0_fig10`, whose central bin has zero support below 1.60 km/s) recovers the published static compactness preference in our controlled static baseline (`A0_baseline`, progenitor at $\phi_1 = +20^\circ$): mass-dependent Model II 68% (95%) lower limits on Hernquist $c_{-2}$ reach `[589.5, 235.6, 89.6]` (`[107.7, 47.1, 19.1]`) at $M_{200} = [10^5, 10^6, 10^7]\,M_\odot$ (prior-only `[360.9, 108.8, 36.2]`; published `[422, 190, 90]`), and `[589.5, 366.9, 168.0]` (`[238.3, 107.6, 56.2]`) when placing the progenitor inside the stream at $\phi_1 = -21^\circ$ (`M0_m21_baseline`, $t_{\rm diss} = -200\,\mathrm{Myr}$).

Rerunning the evolved-CDM cells (Chandra+26 tidally stripped Baltz+09 truncated-NFW subhalos with $\sigma_{\ln r}=0.4$ and 30% disk depletion, growing MW+LMC or triaxial growing MW+LMC, and Carlberg+26 evolving encounter rates) with this calibrated setup shows a progenitor- and dataset-dependent outcome on binary-marginalized velocity dispersion (all native TNFW Model II limits below are compared against the evolved TNFW CDM reference `[32.8, 28.2, 24.3]` and the Model II prior-only floor `[216.0, 82.8, 35.9]` at $M_{200} = [10^5, 10^6, 10^7]\,M_\odot$):

- **Progenitor at $\phi_1 = +20^\circ$ (`p20`):** Joint evolved CDM eliminates the static preference even on uncleaned `D0_fig10` and further on velocity-blind cocoon-cleaned DESI DR2 (`D2_pm1`). For `J1b` (3.5–8 Gyr), `J2` (conservative $\gamma=0.15$, 3.5–10 Gyr), and `J3` (triaxial H2, 5–10 Gyr), Model II 68% lower limits on native TNFW $c_{-2}$ are `[209.3, 80.5, 34.3]`, `[214.6, 82.0, 35.2]`, and `[188.0, 69.6, 28.8]` on `D0_fig10` (`[193.0, 71.6, 29.8]`, `[193.4, 72.4, 30.0]`, and `[181.1, 67.3, 27.6]` on `D2_pm1`), with compact-vs-CDM Bayes factors `BF = 0.59–0.97` (`0.53–0.72` on `D2_pm1`). All of these Model II limits fall at or below what the monotonic Model II prior alone gives (`[216.0, 82.8, 35.9]`). Under the single mass-independent size-factor model (Model I, CDM normalization), 68% (95%) upper bounds are $r_{50}/r_{50,\mathrm{Ch26\text{-}CDM}} < 0.76\text{--}1.04$ (`< 1.74–1.83`) on `D0_fig10` and `< 0.93–1.11` (`< 1.78–1.85`) on `D2_pm1`.
- **Progenitor at $\phi_1 = -21^\circ$ (`m21`, $t_{\rm diss} = -200\,\mathrm{Myr}$):** Because central-bin stars are stripped later and shielded from early bombardment, evolved CDM cuts `BF` on uncleaned `D0_fig10` by nearly $3\times$ (from `11.26` to `3.93–4.21`) and brings Model I 95% upper bounds to `0.95–1.04`, but retains a 68%-level residual compactness preference above the prior floor: native TNFW Model II 68% (95%) lower limits are `[351.2, 215.2, 115.4]` (`[88.3, 53.0, 28.6]`) in `M2_m21_J1b`, `[351.2, 227.6, 119.5]` (`[92.7, 53.6, 30.2]`) in `M3_m21_J2`, and `[351.2, 217.3, 116.3]` (`[86.7, 49.4, 26.0]`) in `M4_m21_J3` (Model I 68% upper bounds $r_{50}/r_{50,\mathrm{Ch26\text{-}CDM}} < 0.35\text{--}0.37$), driven by $M \ge 10^7\,M_\odot$ (`Model II-Free` $10^5\text{--}10^6\,M_\odot$ remains near the prior). Applying velocity-blind proper-motion cocoon cleaning on DESI DR2 (`D2_pm1`, peak dispersion $3.14^{+1.00}_{-1.64}\,\mathrm{km\,s^{-1}}$) removes this `m21` residual (`BF = 0.96–0.99`, Model I $A_{r,68} = 0.75\text{--}0.78$, Model II 68% lower limits `[218.1–219.1, 83.4–85.1, 36.0–36.9]`, sitting at the prior floor).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Nibauer, J., Bonaca, A., & Price-Whelan, A. M., Evidence for Compact Dark Matter Subhalos from the GD-1 Stellar Stream, ApJ 1004, 62, arXiv:2510.02247, https://arxiv.org/abs/2510.02247
- Nibauer, J., Bonaca, A., & Price-Whelan, A. M., StreamSculptor: Differentiable Stream Modeling, arXiv:2410.21174, https://arxiv.org/abs/2410.21174
- Chandra, V., et al., Which Milky Way Streams Make the Best Dark Matter Detectors?, arXiv:2610.00456, https://arxiv.org/abs/2610.00456
- Carlberg, R. G., et al., Joint Modeling of GD-1 and C-19 as Old Streams, arXiv:2606.15863, https://arxiv.org/abs/2606.15863
- Jarvis, M., et al., DESI DR2 Observations of the GD-1 Stellar Stream, arXiv:2604.20958, https://arxiv.org/abs/2604.20958

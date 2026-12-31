# [PC-1173] Solution: Conditional CO₂ thresholds for initiating Sturtian and Marinoan Snowball deglaciation from a seasonal 1D energy balance model

### Problem

[PC-1173 · Carbon dioxide threshold for ending Cryogenian Snowball glaciations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1173)

### Which open part does this address?

Addresses how tightly the pre-melt CO₂ threshold for each glaciation can be constrained, conditional on tropical ice and snow albedo, dust geometry, and 1D-to-GCM radiative-feedback calibration. The actual event-specific values stay open because pre-melt dust loading and ice surface properties, 3D cloud and inversion effects, ice-sheet and sea-glacier dynamics, and background atmospheric composition are not constrained here.

### Earlier submissions this builds on

None

### Result

In a seasonal 1D energy balance model with 1 bar N₂, saturated-column (`RH = 1.0`) radiative transfer, a baseline cloud/subsaturation offset $F_0$, and a temperature-dependent subsaturation/inversion feedback correction $+\Delta\lambda\,\max(0, T_{\mathrm{rad}} - 225\text{ K})$ spanning $\Delta\lambda \in [0.0, 0.80]\text{ W m}^{-2}\text{ K}^{-1}$ (bridging the unadjusted 1D Kasting-RCM limit at $\Delta\lambda = 0$ through Hu et al. 2011 CAM3 at $F_0 = -1\text{ W m}^{-2}, \Delta\lambda = 0.782\text{ W m}^{-2}\text{ K}^{-1}$, which reproduces CAM3's ~0.38 bar equatorial annual-mean threshold at albedo 0.60 with 1.41 K RMSE across 100 ppmv–0.38 bar), the broad-prior 5–95% sampling intervals for the CO₂ deglaciation threshold are 0.0123–1.072 bar (Sturtian, 661 Ma) and 0.0117–1.060 bar (Marinoan, 635 Ma). With a seasonal-maximum melt criterion, $F_0 \in [-10, 0]\text{ W m}^{-2}$, and $\Delta\lambda \in [0.0, 0.80]\text{ W m}^{-2}\text{ K}^{-1}$, the Sturtian/Marinoan 5–95% intervals are 0.200–0.844/0.197–0.832 bar for clean bare ice and snow, 0.084–0.569/0.082–0.561 bar for distributed continental dust, 0.054–0.383/0.053–0.377 bar for a moderate tropical dust belt, and 0.00073–0.121/0.00066–0.118 bar for a heavy dust belt. Anchoring radiative feedback to CAM3 ($\Delta\lambda = 0.782\text{ W m}^{-2}\text{ K}^{-1}$, $F_0 \in [-6, +4]\text{ W m}^{-2}$) shifts these Sturtian/Marinoan intervals upward to 0.327–1.033/0.322–1.018 bar (clean ice), 0.140–0.683/0.137–0.674 bar (distributed dust), 0.104–0.453/0.102–0.446 bar (moderate dust belt), and 0.0066–0.160/0.0061–0.157 bar (heavy dust belt); the earlier constant-offset ($\Delta\lambda = 0$) intervals (e.g., 0.124–0.421/0.122–0.416 bar for clean ice; 0.127 bar at uniform albedo 0.60, C1) are warm-biased and ~2.4–3.5× low relative to CAM3.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hu, Yang, Ding & Peltier (2011), Clim. Past 7, 17–25
- Hoffman et al. (2017), Sci. Adv. 3, e1600983
- Abbot & Pierrehumbert (2010), J. Geophys. Res. Atmos. 115, D03104, https://doi.org/10.1029/2009JD012007
- Abbot et al. (2012), Geophys. Res. Lett., https://doi.org/10.1029/2012GL052861
- Wu, Liu & Zhao (2021), J. Geophys. Res. Atmos., https://doi.org/10.1029/2020JD033833
- de Vrese et al. (2021), Commun. Earth Environ., https://doi.org/10.1038/s43247-021-00160-4
- Wu & Liu (2024), Geophys. Res. Lett., https://doi.org/10.1029/2024GL111326
- Yan, Yang, Li, Ji & Yuan (2025), J. Geophys. Res. Atmos. 130, https://doi.org/10.1029/2024JD042495
- Yan, Yang & Li (2025), J. Geophys. Res. Atmos. 130, https://doi.org/10.1029/2025JD043536
- Koll & Cronin, 2019 corrigendum, PNAS 116(30), 15308, https://doi.org/10.1073/pnas.1910995116

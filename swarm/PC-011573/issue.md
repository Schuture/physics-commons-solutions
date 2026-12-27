# [PC-011573] What a fixed Debye window measures in finite harmonic-sphere packings

[Low-frequency spectra of weakly hybridized localized vibrations near and away from jamming](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11573)

### Revised result (partial)

In the archive of 2,031 retained 3D bidisperse harmonic-sphere packings with positive bulk and simple-shear moduli, we fit **all** nontrivial modes in $0.05\leq\omega/\omega_D\leq0.12$. At $N=512$ the fitted exponents are $3.09\pm0.22$, $2.73\pm0.15$, $1.71\pm0.08$, $1.12\pm0.06$, $0.56\pm0.05$ and $0.21\pm0.06$ at target pressures $0.3,0.1,10^{-2},10^{-3},10^{-4},10^{-5}$, respectively. The errors are the reported configuration-bootstrap standard errors. At $N=512$, $p=10^{-5}$, a rerun using the reconstructed parameters gives $0.11\pm0.07$ (102 retained versus 104 archived). We keep the two samples separate. This trend concerns a finite window below an **estimated** first transverse frequency. Neither localization nor weak mixing with sound is guaranteed by that bound.

We withdraw the earlier assignment of mode character at **both** ends of the pressure range. The participation ratio (PR) measures how concentrated the displacements are. At $p=0.1$, $161/370$, $93/549$ and $18/503$ modes in the fit pass $N\,\mathrm{PR}\leq50$ at $N=256,512,1024$. In the same window the reruns give median $N\,\mathrm{PR}$ values of $54.9\pm2.3$, $96.0\pm2.3$ and $194.5\pm6.0$, respectively. The earlier medians of 40.4, 45.2 and 59.6 concerned $[0.02,0.06]\omega_D$, with only 18, 35 and 27 modes there. At $p=0.3$ and $N=256,512$, the fitted window gives medians $35.2\pm1.9$ and $57.7\pm2.7$, compared with 13.0 and 25.7 for only 9 and 21 modes in the lower window. These diagnostics do not identify a separate quasilocalized density.

We also withdraw the single-curve interpretation in $\omega/\Delta Z$. At $N=256$, the same $[0.05,0.15]\Delta Z$ interval gives $3.13\pm0.56$ at $10^{-5}$ and $1.00\pm0.04$ at $10^{-3}$. In $[0.03,0.08]\Delta Z$ the archived estimates are $3.06\pm0.46$ at $10^{-4}$ and $1.61\pm0.06$ at $10^{-2}$. The $10^{-4}$ rerun with the posted seed differs from the archive (172 retained packings versus 175). The new estimate of $3.51\pm0.53$ leads to the same conclusion. We report it separately in §§3–4 of `solution.md`.

### What this adds to previous work

[Mizuno, Shiba and Ikeda, Eq. (10) and Fig. 4b](https://arxiv.org/pdf/1703.10004#page=14) already reported a localized contribution $g_{\rm loc}\propto(\omega/\omega_*)^4$ with $\omega_*\propto p^{1/2}$ in 3D monodisperse harmonic spheres at pressures from about $10^{-1}$ to $10^{-4}$. The localized contribution coexists with a Debye term. At higher frequencies the broader spectrum crosses through a quadratic regime to a plateau. [Shimada et al., Eq. (8)](https://arxiv.org/pdf/1804.08865#page=4) studied modes below a broadened phonon band and explained the $p^{-2}$ prefactor assuming a quartic law, $g_{\rm loc}\sim\omega^4/p^2$. As $\omega_D\sim p^{1/4}$ in the usual near-jamming scaling regime, a fixed Debye window moves to higher $\omega/\omega_*$ upon decompression. The crossover therefore gives a reason to expect a falling apparent slope. A change in the quartic prefactor alone would leave the slope at four.

We quantify how the all-mode fits and the fractions passing participation cuts depend on pressure, size and window in small **bidisperse** systems ($N=256,512,1024$), down to $10^{-5}$ at the two smaller sizes. At $N=256$ and $p=10^{-5}$ the rerun finds just one mode at $\omega/\Delta Z\leq 0.03$, the original exploratory cutoff, before any test for localization.

A quartic tail has also been reported in [ordinary 3D model glasses](https://arxiv.org/abs/1604.05187). Our comparison leaves a narrower question unresolved. Under a common test of localization and weak mixing with sound, do the leading powers agree near and away from jamming as the low-frequency and size limits are controlled? The all-mode fits cannot decide this.

### Materials

See `solution.md` for the measurements and limitations and `README.md` for the numerical checks.

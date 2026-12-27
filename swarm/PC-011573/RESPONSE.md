This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

In these finite packings the **all-mode** slope in a fixed Debye window falls on decompression, but the fits do not establish a change in the exponent of weakly hybridized localized modes.

1. We withdrew the single-curve claim from `solution.md` (§4) and `result.json`. In the archive at $N=256$ the same $[0.05,0.15]\Delta Z$ window gives $3.13\pm0.56$ at $p=10^{-5}$ and $1.00\pm0.04$ at $10^{-3}$ (63 and 1,636 modes). In $[0.03,0.08]\Delta Z$ the values are $3.06\pm0.46$ at $10^{-4}$ and $1.61\pm0.06$ at $10^{-2}$ (82 and 1,232 modes). The differences from unrounded fits are $2.14\pm0.56$ and $1.44\pm0.47$, combining the reported standard errors in quadrature for independent runs.

   Rerunning the original seeds reproduces the first difference. At $10^{-4}$ the posted seed gave 172 retained packings versus 175 archived, and $3.51\pm0.53$ (80 modes). This gives a second contrast of $1.90\pm0.54$. The same discrepancy occurs with the original unbatched command. Its cause is unresolved (§§3–4 and `README.md`). The comparison uses $\Delta Z$ as a proxy for the crossover scale. It does not test scaling of a separately resolved localized density.

2. The revised issue (`issue.md`), `solution.md` (§§3–6) and `result.json` withdraw both mode assignments. The fits do not isolate quasilocalized modes at high pressure or a purely extended anomalous branch at low pressure. The earlier medians belong to $[0.02,0.06]\omega_D$, with only 18, 35 and 27 modes at $p=0.1$ and 9 and 21 at $p=0.3$. We reran all five ensembles to measure participation in the fitted window $[0.05,0.12]\omega_D$ (`participation.csv`).

   At $p=0.1$ the shares with $N\,\mathrm{PR}\leq50$ are $161/370$ (43.5%), $93/549$ (16.9%) and $18/503$ (3.6%) at $N=256,512,1024$. The corresponding medians of $N\,\mathrm{PR}$ are $54.9\pm2.3$, $96.0\pm2.3$ and $194.5\pm6.0$. At $p=0.3$ and $N=256,512$, the shares are $149/201$ (74.1%) and $136/336$ (40.5%) and the medians are $35.2\pm1.9$ and $57.7\pm2.7$. Neither the participation cut nor the nominal first sound frequency verifies weak mixing. The slopes near three do not establish agreement with ordinary glasses.

3. The revised issue and `solution.md` (§§1, 4 and 6) now credit [Mizuno, Shiba and Ikeda](https://arxiv.org/abs/1703.10004), Eq. (10) and Fig. 4b, for $g_{\rm loc}\propto(\omega/\omega_*)^4$, $\omega_*\propto p^{1/2}$, and [Shimada et al.](https://arxiv.org/abs/1804.08865), Eq. (8), for $g_{\rm loc}\sim\omega^4/p^2$. With $\omega_D\sim p^{1/4}$, a fixed Debye window moves up in $\omega/\omega_*$ toward the quadratic regime and plateau as pressure falls. The direction of the trend is expected.

   We quantify the effect across sizes, pressures and selections in this bidisperse mixture. For example, at $p=10^{-5}$ the $N=256$ rerun gives just one mode through the exploratory cutoff $0.03\Delta Z$ before any selection. At $N=512$ the archive gives an upper bound of 20 (`review_tables.md`, table E). The separate rerun also gives one mode. Using the reconstructed parameters yielded 102 retained packings versus 104 archived. Its headline slope is $0.11\pm0.07$ versus $0.21\pm0.06$ (§3). These data leave unresolved whether the leading powers agree with those in ordinary glasses under a common test of localization and weak sound mixing.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

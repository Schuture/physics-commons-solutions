# [PC-6999] Solution: Zero-free-parameter constrained-Gaussian spherical and ellipsoidal multi-shell predictions of void matter-density profiles, tested against dark-matter PM simulations

### Problem

[PC-6999 · Predicting the real-space matter-density profile of cosmic voids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6999)

### Which open part does this address?

It addresses zero-free-parameter prediction of the evolved real-space matter-density profile from cosmology and selection for dark-matter spherical-underdensity voids in simulations, comparing deterministic single-stream spherical EST (`T2`), spherical Eulerian multi-shell (`T6`), and Bond–Myers ellipsoidal multi-shell (`T7`, `T8`) variants across $128^3\text{--}256^3$ PM meshes. Watershed void finders, realistic galaxy/halo selection, observational comparison (including RSD and lensing), a first-principles nonlinear derivation of the moving-center $\delta_2$ coupling, a model that beats simple spherical predictors reliably at converged high force resolution, and validation on high-resolution TreePM or hydrodynamical spherical-underdensity void catalogues remain open.

### Earlier submissions this builds on

None

### Result

Zero-free-parameter constrained-Gaussian multi-shell predictors—deterministic single-stream spherical EST (`T2`), spherical Eulerian multi-shell (`T6`), and Bond–Myers ellipsoidal multi-shell (`T7` Lagrangian, `T8` Eulerian)—were tested on $L=500\,h^{-1}\mathrm{Mpc}$ flat-$\Lambda$CDM dark-matter PM runs (Planck 2018; four seeds at $128^3$ and $192^3$ plus seed 42 at $256^3$ at fixed physical $R_g = 1.953\,h^{-1}\mathrm{Mpc}$; RMSE over $r/R_v \in [0,3]$).

For Eulerian spherical-underdensity (BD16) voids, omitting $\delta_2$ wins in every case (both multiplicative and additive $\delta_2$ degrade `T2`, `T7`, and `T8`). **Two conclusions narrow the Eulerian claim:**
- **No net gain from ellipsoidal shear (`T6` vs `T8`):** At $128^3$ (4 seeds), the spherical Eulerian variant `T6` achieves a lower RMSE than ellipsoidal `T8` in 5 of the 9 $z=0$ bins (e.g. `0.0184` vs `0.0248` at $\delta_v=-0.7$, `0.0205` vs `0.0339` at $\delta_v=-0.8$, `0.0358` vs `0.0424` at $\delta_v=-0.6$) and a slightly lower 9-bin mean (`0.0446` vs `0.0454`). At higher mesh resolution this gap widens: `T6` beats `T8` in 7 of 9 bins at both $192^3$ (4 seeds: 9-bin mean `0.0428`, or `0.0424` at $N_{\rm MC}=48\text{k}$, vs `T8` `0.0476`; `0.0429` vs `0.0454` when freshly evaluated at $192^3$ $\langle R_v\rangle$) and $256^3$ (seed 42: `0.0464`, `0.0457` at $48\text{k}$, vs `0.0531`). Thus our data do not show a net gain from Bond–Myers ellipsoidal shear for Eulerian voids.
- **No gain of `T8` over `T2` is established beyond the $128^3$ mesh:** At $128^3$ (4 seeds), `T8` achieves `0.0248–0.0555` across $\delta_v=-0.4\text{ to }-0.8$ (vs `T2`: `0.0295–0.0643`), `0.0363–0.0635` across $R=12\text{--}32\,h^{-1}\mathrm{Mpc}$ (vs `T2`: `0.0349–0.0823`), and `0.0270–0.0484` across $z=0\text{--}2$ (vs `T2`: `0.0262–0.0579`), beating `T2` in 6 of 9 $z=0$ bins (1 tie; 7 of 9 on seed 42; 9-bin mean `0.0454` vs `0.0501`). However, refining the mesh at fixed $R_g = 1.953\,h^{-1}\mathrm{Mpc}$ sharpens the PM compensation wall (seed-42 9-bin mean profile shift `0.0337` for $128^3\to 192^3$, halving to `0.0167` for $192^3\to 256^3$) and reverses the comparison: at $192^3$ (4 seeds, stored predictions), `T2` beats `T8` in 6 of 9 $z=0$ bins (9-bin mean `0.0443` vs `0.0476`; e.g. `0.0477` vs `0.0542` at $\delta_v=-0.5$ and `0.0278` vs `0.0312` at $\delta_v=-0.7$; seed 42 alone `0.0507` vs `0.0560` and `0.0256` vs `0.0294`, 6/9) and at all four redshifts ($z=0\text{--}2$: `0.0477–0.0218` vs `0.0512–0.0241`), while at $256^3$ (seed 42) `T2` beats `T8` in 8 of 9 bins (9-bin mean `0.0479` vs `0.0531`, including `R=12–15`: `0.0695` vs `0.0778`). Spherical `T6` remains slightly below `T2` on average (`0.0446` vs `0.0501` at $128^3$ [8/9], `0.0428` vs `0.0443` at $192^3$ [7/9], `0.0464` vs `0.0479` at $256^3$ [6/9; 7/9 at 48k]), with `T2` ahead at $\delta_v=-0.4$, $\delta_v=-0.8$ ($\ge 192^3$), and $z=1,2$ ($192^3$).

For advected Lagrangian-selected voids (`PM_adv`), the choice of void-motion $\delta_2$ coupling materially affects the result: at $z=0$ ($128^3$, 4 seeds), `T7+δ₂` gives RMSE `0.0123` ($\delta_v=-0.7$) and `0.0382` ($\delta_v=-0.5$) with multiplicative coupling $(1+\delta)(1+\delta_2)-1$, versus `0.0410` (worse than `0.0373` without $\delta_2$) and `0.0470` with the additive Massara & Sheth (Eq. 13) coupling $\delta+\delta_2$; both additive profiles stay above $-1$ (min `-0.8347` and `-0.6782`), so positivity alone does not decide between them. The spherical baseline `T2+δ₂` gives `0.0152/0.0383` ($\delta_v=-0.7$) and `0.0393/0.0430` ($\delta_v=-0.5$) (mult/add), beats `T7+δ₂` across $z=0.5, 1.0, 2.0$ (`0.0256, 0.0196, 0.0176` vs `0.0282, 0.0218, 0.0195` mult; `0.0276, 0.0209, 0.0181` vs `0.0318, 0.0238, 0.0201` add), and at $192^3$ (4 seeds) also beats `T7+δ₂` at $z=0, \delta_v=-0.5$ (`0.0261/0.0349` vs `0.0296/0.0425`; at $\delta_v=-0.7$: `0.0250/0.0473` vs `0.0236/0.0496`).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Massara & Sheth (2018), arXiv:1811.03132, https://arxiv.org/abs/1811.03132
- Verza, Carbone, Renzi, Barausse & Pisani (2024), JCAP 10 (2024) 079, arXiv:2401.14451, https://arxiv.org/abs/2401.14451
- Contarini, Verza & Pisani (2026), A&A Review, arXiv:2601.14362, https://arxiv.org/abs/2601.14362
- Lapi, Corioni, Haridasu, Ronconi & Danese (2026), Universe, arXiv:2612.18086, https://arxiv.org/abs/2612.18086
- Moretti, Frusciante, Verza & Pace (2026), arXiv:2602.17644, https://arxiv.org/abs/2602.17644
- Schuster, Hamaus, Pisani, Dolag & Weller (2025), arXiv:2509.07092, https://arxiv.org/abs/2509.07092

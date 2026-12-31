# [PC-4845] Solution: Flux transport vs nongyrotropy for finding EDRs at strong guide field: a fixed-mask, same-Bg 2D PIC ROC benchmark with a 4-event MMS check

### Problem

[PC-4845 · Identifying electron diffusion regions in low-shear reconnection](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4845)

### Which open part does this address?

Addresses whether flux-transport and other alternatives to nongyrotropy do better for guide fields exceeding the reconnecting field, giving simulated detection and false-alarm measures against strictly same-$B_g$ controls using a fixed non-$E'$ ground-truth EDR mask across active-reconnection snapshot times and pre-/post-smoothing noise regimes, plus a 4-event MMS cross-check. It stays open for 3D, asymmetric and turbulent configurations, open-boundary domains without finite-box flux depletion, physical mass ratios, 1D spacecraft temporal filtering, and detection and false-alarm rates on a large sample of strong-guide-field spacecraft events with independent ground truth.

### Earlier submissions this builds on

None

### Result

In 22 symmetric 2D3V PIC runs ($m_i/m_e=25$, $\omega_{pe}/\omega_{ce}=1.5$, $\sigma=0.5\,d_e$) evaluated with a fixed, unperturbed, non-$E'$ magnetic-flux-saddle EDR mask ($8\times 3\,d_e$, invariant across sensitivities) and strictly same-$B_g$ controls (`exhaust + eq + wave + shear + thin` at each $B_g/B_0 = 0.5, 1, 2, 4$), force-free $\sqrt{Q}$ AUROC declines monotonically with guide field on the time-pooled active ensemble ($t\Omega_{ci}\ge 8$: **0.972 $\to$ 0.835 $\to$ 0.753 $\to$ 0.562**; $A\emptyset_e$: **0.876 $\to$ 0.362**), at peak-$E_R$ snapshots (**1.000 $\to$ 0.809 $\to$ 0.655 $\to$ 0.592**), and at matched upstream flux depletion ($B_{x,\rm up}/B_0 \approx 0.77, 0.72, 0.65$), with an end-to-end weak-to-strong drop at every active snapshot (`ff_bg05` `0.883–1.000` vs. `ff_bg4` `0.412–0.725`). However, finite-box flux depletion causes strong snapshot-time variation within intermediate runs (`ff_bg1` `0.509–0.971`, `ff_bg2` `0.473–0.953`), so single-snapshot ordering between $B_g/B_0=1$ and $2$ is not strictly monotonic across all snapshot choices, $\sqrt{Q}$ shows no steady fall against exhaust alone (time-pooled `0.965, 0.837, 0.858, 0.808`), and in higher-$E_R$ Harris sheets (`ha_bg2`, `ha_bg4`) $\sqrt{Q}$ stays `0.994` and `0.965`. On clean low-noise force-free runs, $D_e$ (`0.920–1.000`) and regularized 4-sc MFT divergence ($\epsilon_B=0.05\,B_0$: `ff_bg2` `0.921–0.999`, `ff_bg4` `0.906–0.991`) outperform $\sqrt{Q}$ at every active snapshot for $B_g/B_0 = 2$ (`8/8`) and $4$ (`9/9`), and unregularized MFT ($\epsilon_B=0$) beats $\sqrt{Q}$ at all `9/9` snapshots of `ff_bg4` (peak `0.870–0.908`; time-pooled `0.807–0.853`), whereas at `ff_bg2` unregularized MFT loses to $\sqrt{Q}$ at early fast-reconnection snapshots $t=10, 12$ (`0.844–0.901` vs. `0.953, 0.927`) before winning at $t=16\text{–}22$ (`0.874–0.936` vs. `0.473–0.785`). Fixed-mask smoothing ($\sigma=0\to 1\,d_e$) still collapses $\sqrt{Q}$ (`0.878 -> 0.322`). The collapse of $D_e$ and MFT at synthetic `noise >= 0.5` (`AUROC <= 0.65`) applies specifically to unfiltered per-cell noise added after smoothing; adding `noise=0.5` before 2D Gaussian smoothing leaves substantial matched-pool loss at $\sigma=0.5\,d_e$ (`De=0.804`, raw MFT `0.558–0.606`) but restores strong AUROC at $\sigma=1.0\,d_e$ (matched raw: `De=0.953`, `bi=0.836`, `divI=0.783`, `quad=0.812`, `Joint=0.956`; $\epsilon_B=0.05$: `0.943–0.978`; exhaust-only raw: `De=0.964`, `bi=0.979`, `divI=0.991`; at 5% FPR, raw MFT still sits at `TPR@5%=0.107–0.167` vs. `0.767–0.807` with $\epsilon_B=0.05$) until post-filter noise approaches $E_R$ at `noise=2.0`. Unregularized MFT divergence still triggers high false-alarm rates at published Qi et al. (2022) thresholds (`0.31–0.77`, and 98% of non-selected 2 s windows on MMS `2016-12-09`), regularized $B_g/B_0=4$ positives fall below those fixed cutoffs, and wide separation attenuates 4-sc MFT divergence (`pubTPR` 0.03 at $d_{\rm sc}=16\,d_e$; $0.0028\,f_{ce}$ on MMS `2015-09-08` at $120.8\,d_e$).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Notes

All 22 PIC simulations are symmetric 2D3V runs at $m_i/m_e = 25$, $\omega_{pe}/\omega_{ce} = 1.5$, `ppc = 64` (4 force-free reconnection runs, 2 Harris reconnection runs, and 16 strictly same-$B_g$ non-reconnecting control sheets across $B_g/B_0 \in \{0.5, 1, 2, 4\}$); no $m_i/m_e = 100$ or $\omega_{pe}/\omega_{ce} = 2.5$ convergence runs are included. Every table and figure (`fig1`–`fig6`) reproduces from `run_all_pic.sh`, `run_benchmark.py`, `analytic_bounds.py`, and `make_figures.py` (`README.md` updated to match).

### Sources used

- Beedle et al. (2023), JGR Space Physics 128, e2023JA031661, arXiv:2306.09370, https://arxiv.org/abs/2306.09370
- Qi et al. (2022), ApJL 926, L34, arXiv:2203.06565, https://arxiv.org/abs/2203.06565
- Swisdak (2016), GRL 43, 43, arXiv:1509.00787, https://arxiv.org/abs/1509.00787
- Li et al. (2025), arXiv:2507.10842, https://arxiv.org/abs/2507.10842
- Li, Liu & Qi (2025), ApJ, https://doi.org/10.3847/1538-4357/add882
- Genestreti et al. (2025), SSR, https://doi.org/10.1007/s11214-025-01188-0
- Fargette et al. (2024), JGR, https://doi.org/10.1029/2024ja032897
- Genestreti et al. (2017), JGR, https://doi.org/10.1002/2017ja024247

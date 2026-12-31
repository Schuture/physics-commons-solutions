# [PC-6002] Solution: Rapid compression of 3D binary hard spheres: drift-filtered collective susceptibility growth over N=128-512 in ballistic MD and athermal FIRE; N >= 1024, cross-protocol uniformity, and hierarchy not established

### Problem

[PC-6002 · Does rapid compression of a dilute hard-sphere fluid produce Gardner marginality?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6002)

### Which open part does this address?

Addresses whether pre-jamming sensitivity is collective and persists with system size across crunching schemes, providing replicate-controlled, drift-filtered finite-size evidence for a Gardner-like crossover over $N = 128\text{–}512$ in ballistic event-driven MD (`LS`, $Z \approx 305\text{–}807$) and athermal inflation with FIRE (`CM`, matched $Z \approx 1535$). Continued `LS` growth beyond $N = 512$ at fixed $c_w = 512$ ($N = 1024$ expanded to $N_s = 20$ across 10 replicates is inconclusive beyond $N = 512$, and both $N = 1024$ and the 2-sample $N = 2048$ check bend below the $N = 128\text{–}512$ power-law extrapolation), uniform monotonic growth across all three schemes at a single matched pressure (stochastic `MC` is unresolved at $Z \approx 610$ and flat from $N = 128$ to $256$ at $Z \approx 1530$), a multi-level hierarchy of marginally stable cages (no excess ultrametricity over a star-topology null at $N = 128$ in `LS` for $Z \ge 360$, intermittent in `MC`), and the large-$N$, long-waiting-time limit remain open.

### Earlier submissions this builds on

None

### Result

Numerically, for a 3D 50:50 binary hard-sphere mixture (diameter ratio 1.4) equilibrated at volume fraction 0.30 and rapidly compressed, independent-seed replicates under event-driven MD (`LS`, $c_w = 512$ collisions/particle, $N_s = 48, 15, 9$ in 3 replicates each for $N = 128, 256, 512$ and $N_s = 20$ in 10 replicates for $N = 1024$) show flat within-sample overlap susceptibility at $Z \approx 40\text{–}43$ (lab-frame $\chi_q = 13.7, 11.5, 12.4, 16.6$; drift-filtered cage-relative bounded overlap $\chi_{q_{\mathrm{CR}}} = 11.7, 10.4, 9.8, 12.3$; all $p_{\mathrm{MWU}} \ge 0.17$), but statistically significant monotonic growth exceeding run-to-run spread over $N = 128 \to 256 \to 512$ at matched $Z \approx 744\text{–}807$: $\chi_q = 35.7 \pm 3.4$ (rep SD $2.1$) $\to 50.4 \pm 3.9$ ($6.3$) $\to 97.5 \pm 8.9$ ($17.5$) and $\chi_{q_{\mathrm{CR}}} = 32.3 \pm 3.3$ ($1.8$) $\to 44.0 \pm 4.0$ ($4.7$) $\to 81.5 \pm 7.1$ ($13.8$), significant at every consecutive step ($256>128$: $p_{\mathrm{rep}} = 0.024/0.018$, $p_{\mathrm{MWU}} = 0.0028/0.0050$; $512>256$: $p_{\mathrm{rep}} = 0.015/0.016$, $p_{\mathrm{MWU}} = 0.00052/0.00034$; $512>128$: $p_{\mathrm{rep}} = 0.012/0.012$, $p_{\mathrm{MWU}} < 10^{-5}$), and likewise at $Z \approx 305\text{–}344$ ($\chi_q: 32.0 \to 44.9 \to 60.7$; $\chi_{q_{\mathrm{CR}}}: 29.0 \to 37.7 \to 49.6$; $512>128$ $p_{\mathrm{rep}} = 0.00038/0.00080$). Expanding `LS` $N = 1024$ to $N_s = 20$ across 10 independent replicates removes single-sample dominance (max sample share $16.9\%$ at `z=3`, $15.7\%$ at `z=2`) and shows that growth beyond $N = 512$ is inconclusive at fixed $c_w = 512$: at $Z \approx 701$, $\chi_q = 96.5 \pm 16.5$ (rep SD $45.9$, LOO $85.8$, median $55.2$) and $\chi_{q_{\mathrm{CR}}} = 75.1 \pm 12.6$ (rep SD $35.8$, LOO $68.0$, median $47.4$) remain above $N = 128$ ($p_{\mathrm{MWU}} = 1.0\times 10^{-5}/0.00025$, $p_{\mathrm{rep}} = 0.0013/0.0023$) but do not exceed $N = 512$ ($1024>512$: $p_{\mathrm{MWU}} = 0.89/0.93$, $p_{\mathrm{rep}} = 0.56/0.69$); at $Z \approx 300$, $\chi_q = 81.4 \pm 9.9$ and $\chi_{q_{\mathrm{CR}}} = 67.1 \pm 8.0$ exceed $N = 512$ in replicate means (Welch $p_{\mathrm{rep}} = 0.035/0.022$) but not in per-sample rank tests ($p_{\mathrm{MWU}} = 0.115/0.115$). The $N = 128\text{–}512$ power-law fit at `z=3` ($\chi_q \propto N^{0.73}$) predicts $153$ at $N = 1024$ and $253$ at $N = 2048$ (and the $N = 128\text{–}1024$ fit $\sim N^{0.53}$ predicts $160$ at $N = 2048$), overpredicting both $N = 1024$ ($96.5 \pm 16.5$) and the 2-sample $N = 2048$ check ($129.7 \pm 11.3$). Under athermal inflation + FIRE (`CM`, $N_s = 8, 6, 6$ for $N = 128, 256, 512$), growth is unresolved at matched $Z \approx 620$ ($\chi_{q_{\mathrm{CR}}} = 36.7, 36.5, 46.1$, $p_{\mathrm{MWU}} = 0.17$) where irreversible aging dominates, but emerges monotonically over $N = 128\text{–}512$ at matched $Z \approx 1535$ where `CM` becomes decompression-reversible ($\chi_q = 16.3 \pm 2.7, 36.0 \pm 4.3, 74.8 \pm 10.3$; $\chi_{q_{\mathrm{CR}}} = 15.9 \pm 2.8, 30.8 \pm 3.7, 66.6 \pm 9.3$; $p_{\mathrm{MWU}} = 0.00033$, consecutive $512>256$ $p_{\mathrm{MWU}} = 0.0076/0.013$). Stochastic Monte Carlo (`MC`, $N_s = 6, 5, 3$) is unresolved at matched $Z \approx 610$ ($\chi_{q_{\mathrm{CR}}} = 47.5, 40.3, 73.0$, $p_{\mathrm{MWU}} = 0.13$) and jumps at $N = 512$ at matched $Z \approx 1530$ ($\chi_{q_{\mathrm{CR}}} = 30.7, 29.7, 97.8$, $p_{\mathrm{MWU}} = 0.024$, flat from $N = 128$ to $256$).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Charbonneau & Morse, Phys. Rev. Lett. 126, 088001 (2021), arXiv:2009.00492, https://arxiv.org/abs/2009.00492
- Liao, Berthier, Zhou & Xu, PNAS 120, e2218218120 (2023), arXiv:2209.10917, https://arxiv.org/abs/2209.10917
- Royall et al., Rev. Mod. Phys. 96, 045003 (2024), arXiv:2305.02452, https://arxiv.org/abs/2305.02452
- Folena, Charbonneau, Morse, Díaz Hernández Rojas & Ricci-Tersenghi, PNAS 122, e2422096122 (2025), arXiv:2410.05784, https://arxiv.org/abs/2410.05784
- Wang, Pan & Jin, arXiv:2410.23797, https://arxiv.org/abs/2410.23797
- Suryadevara, Casiulis & Martiniani, PNAS (2026), arXiv:2409.12113, https://arxiv.org/abs/2409.12113

### Notes

- **Matched-pressure comparisons only:** All cross-protocol size comparisons (`LS`, `MC`, `CM`) are evaluated strictly at matched pressure bins (`summary_matched_pressure.csv`), not using peak susceptibilities across differing pressures. Uniform monotonic growth across all three schemes at a single fixed pressure is not established (`LS` grows over $N = 128\text{–}512$ at $Z \approx 305\text{–}807$, `CM` grows over $N = 128\text{–}512$ at $Z \approx 1535$ while unresolved at $Z \approx 620$, and `MC` is unresolved at $Z \approx 610$ and flat $128 \to 256$ before jumping at $N = 512$ at $Z \approx 1530$).
- **Drift-filtered bounded vs. unbounded cage-relative overlap:** Unbounded cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$ stays flat ($11.9, 5.5, 12.6, 12.0$ at `LS` `z=3`) because rare high-displacement tail particles inflate $\mathrm{Var}_i(\Delta_{ab,i}^{\mathrm{CR}})$. Using drift-filtered bounded overlap $q_{ab,i}^{\mathrm{CR}} = \exp(-|\mathbf{u}_i^{ab,\mathrm{CR}}|^2/2a_{\mathrm{CR}}^2)$ suppresses single-particle tails while filtering affine drift, retaining $78\text{–}90\%$ of $\chi_q$ and its full $N = 128\text{–}512$ growth in `LS` and `CM`. Both $\chi_q$ and $\chi_{q_{\mathrm{CR}}}$ grow $11\times\text{–}51\times$ from $c_w = 16$ to $512$, ruling out stationary harmonic phonons.
- **Full decompression reversibility ranges ($Z \ge 600$, `summary_decomp.csv`):** Decompressing aged clones ($c_w = 512$) to $Z_{\mathrm{ref}} \approx 54\text{–}82$ gives $\langle\Delta_{ab}^{\mathrm{dec}}\rangle/\langle\Delta_{ab}^{\mathrm{ref}}\rangle \in [0.95, 1.32]$ ($q_{\mathrm{dec}}/q_{\mathrm{ref}} \in [0.94, 1.03]$) for `LS` ($N = 128\dots 2048$), $[0.77, 1.16]$ ($[0.95, 1.06]$) for `MC` ($N = 128\dots 512$, including `MC N=256`, $N_s = 5$), and $[0.88, 1.26]$ ($[0.81, 1.05]$) for `CM` ($N = 128\dots 512$, crossing from irreversible aging $1.23\text{–}1.55$ at $Z \approx 260\text{–}625$ to near-complete reversibility $0.88\text{–}1.20$ at $Z \ge 1520$).
- **Excluded confounds & reproducibility:** Momentum-conserving NVE $S_{AB}(k_{\min})$ (both $q$ and $q_{\mathrm{CR}}$) already grows with $N$ at $Z \approx 40\text{–}43$ and is excluded as a Gardner correlation-length estimator; against an exact finite-$N_c$ Euclidean star-topology null at $N = 128, N_c = 24$, multi-level ultrametric tree hierarchy is not established (`LS` $\Delta K_{\mathrm{star}} \le 0$ for $Z \ge 360$, intermittent in `MC`). All per-sample pair and decompression files (`data/`) and summary tables are reproduced by `bash reproduce.sh analyze` (reference build: `g++ 11.4.0 -O3 -march=native -std=c++17`, AMD EPYC 7302; aligned `README.md` included in the folder).

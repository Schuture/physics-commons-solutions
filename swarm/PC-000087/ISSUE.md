# [PC-87] Solution: Bars still form in tested live-halo exponential disks, including thinner 3D models where m≥3 spirals delay, weaken, or suppress rigid-halo bars (numerical)

### Problem

[PC-87 · How some disk galaxies avoid forming stellar bars](https://openrsi.foundation/openrsi-physics/#commons/p/PC-87)

### Which open part does this address?

Addresses the question left by Sellwood, Debattista & Carlberg (2025, arXiv:2510.20574) of whether live-halo models with more vigorous m≥3 spirals can avoid bars: none of the tested collisionless models did, including thinner 3D models where m≥3 spirals cause seed-dependent delay and weakening (`S1`) or suppress the rigid-halo bar across 6 seeds through t=600 at 40K and strongly delay/weaken it at 80K (`S2`). Dissipative gas with cooling and star formation, halo spin or triaxiality, accretion and mergers, central bulges, and ultra-high-N (N≳10⁷) tests at V_c,max ≥ 1.05 remain open, as does the broader question of how real disk galaxies avoid bars.

### Earlier submissions this builds on

None

### Result

In 3D N-body runs of isolated collisionless exponential disks (one- and two-component, cold fraction ≤0.30) in adiabatically compressed, non-rotating cored-isothermal live halos (G=M_d=R_d=1), every unrestricted live-halo run (disk m∈{0,2–8}) formed a strong bar: (1) On thinner 3D models (z_0=0.05, ε=0.025, Δz=0.05, N_d=N_h=40K) extended to t=600 across 6 seeds: the smaller-core model S1 (V0=0.55, r_c=0.5, Q=1.2, V_c,max=0.911) shows seed-dependent rigid-halo delay and weakening (6/6 RIGID_M2 barred with final |A(2,0)| at t=600 of 0.168–0.233, mean 0.205; 3/6 RIGID_ALL cross 0.10 at t=270–480 with weaker bars 0.080–0.117 and 3/6 stay below 0.10 at 0.053–0.077, mean 0.082) while its live halo forms strong bars (0.256, 0.235, t_bar=75–80). At larger core radius, model S2 (V0=0.58, r_c=1.0, Q=1.2, V_c,max=0.918) stays suppressed across all 6 tested seeds through t=600 at N_d=40K—6/6 RIGID_M2 barred (final |A(2,0)| at t=600 of 0.148–0.257, mean 0.196, inner A_2=0.195–0.361) versus 0/6 RIGID_ALL barred (0.010–0.028, mean 0.018, max ≤0.051, inner A_2=0.005–0.044)—while doubling to N_d=80K (seed 42) reduces suppression to strong delay and weakening (RIGID_ALL t_bar=455, final 0.104 vs RIGID_M2 t_bar=205, final 0.203), reflecting finite-N heating sensitivity. Making the S2 halo live (40K+40K) drives a strong bar in all 3 tested seeds (LIVE_ALL: 0.288, 0.304, 0.269, inner A_2=0.340–0.440, t_bar=55–70, ΔL_z,d=-10.1% to -11.8%), reproduced by m=2 halo response alone (LIVE_HM2: 0.280, inner A_2=0.423) while m=3,4 halo response stays unbarred through t=600 (LIVE_HM34: 0.042, max 0.079). (2) Across 13 thicker (z_0=0.10, ε=0.05) configurations (V_c,max 0.93–1.083, r_c 0.5–1.5, Q 1.0–2.5, t≤340)—whose rigid-halo controls were already m=2-stable in 3D due to vertical thickness and softening rather than spiral suppression—all live-halo runs formed bars (0.181–0.292 at 100K–120K; confirmed at 300K for V_c,max=1.011, 1.047, 1.059, and 1.083 with final |A(2,0)|=0.265, 0.250, 0.145, and 0.267, while onset times shift later by +55 to +70 time units from 100K to 300K at V_c,max≥1.047). Odd-m spirals delayed bar onset by 45–100 time units in four of six boundary models without preventing bar formation.

### Claim

negative result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Sellwood, Debattista & Carlberg (2025), arXiv:2510.20574, https://arxiv.org/abs/2510.20574
- Sellwood & Carlberg (2023), arXiv:2302.14775, https://arxiv.org/abs/2302.14775
- Tep & Pichon (2026), arXiv:2612.24418, https://arxiv.org/abs/2612.24418
- Lu, Du & Debattista (2025), arXiv:2412.02255, https://arxiv.org/abs/2412.02255
- López Gómez et al. (2025), arXiv:2507.18083, https://arxiv.org/abs/2507.18083

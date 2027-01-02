# [PC-3160] Solution: Asymmetric critical balance in expanding solar-wind turbulence: causality heuristic, 3D expanding-box simulations and spacecraft tests

### Problem

[PC-3160 · Theoretical justification and applicability of critical balance in inhomogeneous solar-wind turbulence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3160)

### Which open part does this address?

Addresses the dynamical justification, expected domain and separate inward/outward testing of critical balance in the MHD inertial range, including directional stability and coexisting quasi-parallel waves and nonpropagating structures. A rigorous derivation, ion-kinetic scales, a wider 3D inertial range and multi-spacecraft measurements of 3D gradients remain open.

### Earlier submissions this builds on

None

### Result

Framing the causality upper bound ($\chi \lesssim O(1)$) as an existing heuristic correlation-length argument (Gruzinov 2000; Schekochihin et al. 2009; Cowley 2004 / Nazarenko & Schekochihin 2011) and addressing Oughton & Matthaeus (2020) via symbolic Wiener–Khinchin verification and a supercritical expanding-box RMHD test (2D $k_z=0$ modes persist and grow to 44.9% of energy while 3D $k_z\neq 0$ aligned $\chi_{\rm al}^-$ relaxes $0.65 \to 0.51$), we test critical balance in a resolved $256^2 \times 64$ hyper-$k^8$ expanding-box RMHD simulation ($a=4$, $\sigma_c=+0.926$, $E^+ \propto k_\perp^{-1.54\text{--}-1.72}$ on $k=5\text{--}36$, withdrawing the Round-1 $128^2 \times 64$ hyper-$k^6$ cumulative low-pass plateau `1.14–1.58`). Across $k_{\rm eff}=5.14\text{--}31.13$ ($k_z=0$ excluded, 6 scales), exact Mallet, Schekochihin & Chandran (2015) two-point local-field-line distributions yield $\mathrm{med}(\chi_{\rm al}^-) = 0.274\text{--}0.335$ with a mild mid-range arch peaking at $k_{\rm eff}=15.15$: accounting for all intermediate scales gives **all-pair maximum $\mathrm{KS}=0.0583$** ($k_{\rm eff}=5.139$ vs $15.146$; median pairwise `0.0295`) over `5.14–31.13` and **`0.0295`** ($7.368$ vs $15.146$; median pairwise `0.0158`) over the core `7.37–21.72` (vs endpoint $\mathrm{KS}=0.0112$ and `0.0161`), **`3.9–5.6×` tighter** than monotone $P(\tau_A^-)$ (`0.136–0.230`) and $P(\tau_{\rm nl,al}^-)$ (`0.165–0.274`) shifts and **`1.4–1.6×` tighter** than bare $P(\chi_{\rm bare}^-)$ (`0.0458–0.0810`, calibrated against homogeneous balanced RMHD at `0.22–0.23`), while outward $z^+$ is `6.7–7.6×` sub-critical ($\chi_{\rm al}^+ = 0.037\text{--}0.046$, all-pair max $\mathrm{KS}=0.0231\text{--}0.0601$, `7.1–12.0×` tighter than its individual times); band-passed scale-local shells give a plateau `0.31–0.36` over $k=8.5\text{--}28.8$. In a synthetic Monte Carlo, a fixed $10^\circ$ scale-local directional-stability cut flattens $k_\parallel^{-2.00}$ to an apparent $k_\parallel^{-1.49}$, whereas scale-independent outer-scale conditioning (`outer_10deg`) preserves flat retention and recovers $k_\parallel^{-1.93}$ (exact $-2.00$ true slope), verified in populated-lag-bounded 3D compressible expanding-box MHD (`128^3`, `6/6` in-range on Table B cuts; and 3-component mixture `cmhd_mix_96`, `4/6–6/6` in-range at $a=1.5, 2.0$ and `4/5–5/5` at $a=2.5$ after excluding small-lag lower-bound extrapolations below `0.128741`, giving `outer20_clean1` $\chi_{\rm al}^-=0.85\text{--}0.89$ vs $\chi_{\rm al}^+=0.22\text{--}0.24$). Determining spacecraft segment polarity independently from the nominal Parker-spiral magnetic sector $\langle\mathbf{B}\cdot\hat{\mathbf{e}}_{\rm spiral}\rangle$ (verified unanimously across all `23/23` live intervals against $\langle B_R\rangle$, covariance sign, and Wind 3DP ELPD / PSP SPAN-e electron strahl; restricting archived Round-1 SPDF Wind summaries to minority/dominant labels), bounding every inversion strictly by its populated parallel fit lags (`n_par >= 30`), and evaluating empirical $(\tau_A^\pm, \tau_{\rm nl}^\pm)$ distributions across extended lag windows gives stable non-extrapolated super-Alfvénic ranges (`cut45`/`cut180`/`outer25` Alfvénic-filtered): Solar Orbiter ($M_A=6.28$) $\chi_{\rm al}^- = 0.70\text{--}1.32$ (`0.93` under `outer25_clean1`, `7/7` in-range) vs $\chi_{\rm al}^+ = 0.24\text{--}0.30$ (`0.29`), and Wind ($M_A=6.91$) $\chi_{\rm al}^- = 1.24\text{--}1.84$ (`1.42` under `outer25_clean1`, `5/7` in-range; `cut20_clean1` `0.88`, `3/6` within `48–1536 s`) vs $\chi_{\rm al}^+ = 0.22\text{--}0.33$ (`0.27`), with `3.3–5.1×` longer sample $\tau_{\rm nl,al}^+$ than $\tau_{\rm nl,al}^-$; near-Alfvénic Parker Solar Probe ($M_A=0.93$) is excluded from quantitative $\chi$ headline values due to Taylor-hypothesis breakdown along $\mathbf{B}_0$.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Maron & Goldreich (2001), ApJ 554, 1175
- Schekochihin et al. (2009), ApJS 182, 310
- Nazarenko & Schekochihin (2011), JFM 677, 134, arXiv:0904.3488, https://arxiv.org/abs/0904.3488
- Verscharen, Klein & Maruca (2019), Living Rev. Sol. Phys. 16:5, arXiv:1902.03448, https://arxiv.org/abs/1902.03448
- Oughton & Matthaeus (2020), ApJ 897, 37, arXiv:2006.04677, https://arxiv.org/abs/2006.04677
- Mallet, Schekochihin & Chandran (2015), MNRAS 449, L77, arXiv:1406.5658, https://arxiv.org/abs/1406.5658
- Raouafi et al. (2023), SSR, arXiv:2301.02727, https://arxiv.org/abs/2301.02727
- Meyrand, Squire, Mallet & Chandran (2023/2025), arXiv:2308.10389, https://arxiv.org/abs/2308.10389
- Shi et al. (2023/2025), arXiv:2308.12376, https://arxiv.org/abs/2308.12376
- Chandran et al. (2025), JPP, arXiv:2502.04585, https://arxiv.org/abs/2502.04585

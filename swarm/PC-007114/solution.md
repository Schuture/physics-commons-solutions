# Dynamical Coulomb Correction to $T_c$ in Cubic $\mathrm{H}_3\mathrm{S}$ and $\mathrm{Mg}_2\mathrm{IrH}_6$ (PC-007114)

## Verdict: `partial`

We solve the full-bandwidth, variable-DOS isotropic Eliashberg equations on sparse-IR Matsubara/imaginary-time grids (`sparse-ir 2.1.9`, Hartree atomic units, per-spin DOS $N_\sigma(\varepsilon)$ so $\mu = N_\sigma(E_F)W(E_F,E_F,0)$), validated against the UEG benchmark of Akashi & Shinaoka (arXiv:2508.13779, Table I), and evaluate the static-vs-dynamical shift of $T_c$ for cubic $Im\bar{3}m$ $\mathrm{H}_3\mathrm{S}$ (195–200 GPa) and cubic $Fm\bar{3}m$ $\mathrm{Mg}_2\mathrm{IrH}_6$ (0 GPa).

The verdict is honestly **`partial`** because raw DFT+Yambo wavefunctions and momentum-resolved ab initio $W_{\mathbf{k}n,\mathbf{k}+\mathbf{q}m}(i\nu)$ are unavailable (no DFT code is installed; Bozier & Pickard's Zenodo deposit `10.5281/zenodo.23235290` returned HTTP 403 anti-bot gate and was left untouched). Specifically: $\mathrm{H}_3\mathrm{S}$ uses Akashi (2026, arXiv:2601.10016) DFT-extracted plane-wave Hamiltonians for crystal RPA with local fields ($N_{\mathbf{G}}=19,27$) cross-checked and anchored to Bozier & Pickard's (2026, arXiv:2610.12563) static $W(\varepsilon,\varepsilon',0)$ and Errea et al. (2015, arXiv:1502.02832) harmonic/SSCHA $\alpha^2F(\omega)$; $\mathrm{Mg}_2\mathrm{IrH}_6$ anchors Bozier & Pickard's static $W$ and Sanna et al.'s (2024, arXiv:2310.06804) sharp DOS/$\alpha^2F$ to three DFT-constrained two-component dynamical screening models.

## Executive Summary

1. **UEG Benchmark Validation (arXiv:2508.13779 Table I):** All 24 published entries matched (max $|\text{rel}|=9.04\%$ on `rs=5.0, lam=0.6 dyn_G0W0`; `rs=2.0, lam=0.6`: `stat` 7.36 [7.4], `dyn_full` 4.67 [4.4], **$-36.5\%$**; `rs=5.0, lam=0.6`: `stat` 5.38 [5.2], `dyn_full` 14.29 [13.6], **$+165.8\%$**). At $r_s=1.334$ ($\mathrm{H}_3\mathrm{S}$ valence density), `dyn_full` lowers $T_c$ by $-24.7\%$ ($\lambda=1.2$) and $-18.3\%$ ($\lambda=1.84$) vs static.
2. **Cubic $\mathrm{H}_3\mathrm{S}$ (195–200 GPa) — Unambiguous Reduction:** Across all 6 converged crystal-RPA kernels and both anharmonic/harmonic $\alpha^2F(\omega)$ sets (`norm_err` $\le 9.89\times 10^{-9}$, $|\lambda_{\max}-1|\le 7.54\times 10^{-5}$), dynamical pairing alone (`dyn_pair`) raises $T_c$ by **+14.7% to +57.3%**; adding $Z_C$ (`dyn_pair_Z`) reduces that to **+2.3% to +22.6%**; adding dynamical pairing + $Z_C$ + $\chi_C$ together **decisively lowers $T_c$ below static in every case**: **-50.5% to -16.0%** (`dyn_full` vs `stat_no_chi`), **-37.2% to -13.6%** (vs `stat_w_chi`), and **-34.2% to -13.4%** (`dyn_chi_sub` vs `stat_no_chi`). Converged fine $N_{\mathbf{G}}=27$ `akashi4_anh`: `dyn_full` $= 154.27$ K vs `stat_no_chi` $= 197.20$ K (-21.8%) and `stat_w_chi` $= 185.05$ K (-16.6%).
3. **Cubic $\mathrm{Mg}_2\mathrm{IrH}_6$ (0 GPa) — Strong Suppression with Sharp Sanna DOS (Model- & DOS-Sensitive):** Across all 8 completed, converged Sanna-DOS harmonic configurations (`norm_err` $\le 1.0\times 10^{-8}$; `two_comp_rpa`, `eff_ueg`, `two_pole_gpp` with `nu_max=60 Ha` + continuous $1/\nu^2$ tail and exact-binned $18.995\,e^-$ DOS), `dyn_pair` explodes by **+79.6% to +275.8%** and `dyn_pair_Z` stays inflated by **+32.3% to +114.8%**, while adding full $\chi_C$ collapses that inflation via extreme band steepening ($\partial_\varepsilon\Sigma_C \approx +1.1$ to $+5.2$): `dyn_full` spans **-47.7% to -40.2%** vs `stat_no_chi` (**-22.2% to -11.2%** vs `stat_w_chi`) and `dyn_chi_sub` spans **-47.6% to +24.7%** vs `stat_no_chi` (all full two-component RPA & GPP models lower $T_c$ strongly to ~32–35 K; single-component `eff_ueg` drops in `dyn_full` to 36.67 K but rises in `dyn_chi_sub` to 76.47 K, $+24.7\%$). Crucially, replacing Sanna's sharp $E_F$ peak with Bozier's broader DOS (`A_mb2.5_eps5_boz`) reverses the sign to **+32.2%** (`dyn_full` 120.51 vs 91.14 K) and **+55.5%** (`dyn_chi_sub` 141.70 K), demonstrating extreme sensitivity to DOS curvature and screening model near $E_F$.

## 1. Literature Triage (Through December 2026)
- **Bozier & Pickard (Oct 2026, arXiv:2610.12563):** static RPA $W(\varepsilon,\varepsilon',0)$ only (`H3S` $\mu=0.295$, `Mg2IrH6` $\mu=0.633$); no frequency dependence, no citation of `2508.13779`. Zenodo `10.5281/zenodo.23235290` 403-gated (untouched); lossless FlateDecode $W$ and DOS extracted from `hydrides_inkscape.pdf`.
- **Akashi & Shinaoka (2026, arXiv:2508.13779; PRB 113, 014507):** exact UEG $GW_0$-Eliashberg benchmark (Table I); real hydrides left open.
- **Kawamura, Nomoto, Witt & Arita (2026, arXiv:2603.05123; PRL):** SCDFT `H3S` 200 GPa $T_c=181$ K (exp 184 K) with dynamical pairing+$Z$, no static comparison.
- **Other opened sources:** `2007.12886` (Davydov 2020), `2106.05751` (Akashi 2022), `1512.07365` (Sano 2016), `1502.00936` (Akashi 2015), `2601.10016` (Akashi 2026), `1502.02832` (Errea 2015), `2310.06804` (Sanna 2024), `2310.07562` (Dolui 2024), `2605.21700` (Spataru 2026, Nb/graphene), `2610.41091` (Lihm 2026, hBN/TaS$_2$), `2512.19382` (Cai 2026, electron liquids). GitHub `Kieran-Bozier/mantel`, `cheil/IsoME.jl`, and Materials Cloud API checked (no H$_3$S/Mg$_2$IrH$_6$ raw inputs).

## 2. Equations, Double-Counting & Numerical Safeguards
Isotropic full-bandwidth linearized Eliashberg equations on sparse-IR grids with exact particle-number conservation ($\mu_F$ adjusted via analytic $G_{\rm ref}$ subtraction) and exact bare-Coulomb subtraction $W_C(i\nu)=V_{\rm inst}+[W_C(i\nu)-V_{\rm inst}]$:
- `ph_only` ($W_C=0$), `stat_no_chi` ($W_C(0)$ pairing only), `stat_w_chi` ($W_C(0)$ pairing + static $\chi_C^{\rm stat}$, matched baseline for `dyn_full`), `dyn_pair` ($W_C(i\nu)$ pairing only), `dyn_pair_Z` (pairing + $Z_C$), `dyn_G0W0` (one-shot $G_0W_0$), `dyn_full` (self-consistent $GW_0$, $V_{\rm eff}=0$), `dyn_chi_sub` ($V_{\rm eff}=\Sigma_C^{\rm stat}$ subtracted vs `stat_no_chi`), `dyn_chi_qp` ($V_{\rm eff}=\chi_C(\varepsilon,0)$ pinned to DFT dispersion).
- Safeguards: (i) exact $c(\nu)=1/\varepsilon(0,i\nu)$ subtraction in UEG; (ii) exact erf angular-averaged Gaussian `q=0` head in `H3S` (note: drops wings and interband head at `q=0`); (iii) exact-weight disjoint bin-averaged DOS in `Mg2IrH6` (`occ=18.99465` vs exact `19.000`, fixing earlier `21.71 e-` $t_{2g}$-spike aliasing); (iv) continuous $1/\nu^2$ high-frequency tail to $V_{\rm inst}$ above $\nu_{\max}$ (`20 Ha` H$_3$S, `60 Ha` Mg$_2$IrH$_6$ with `max|V-W60|<=0.0044 eV`, eliminating sparse-IR $\tau=0$ ringing and the spurious `59.91 K` `lam_key` jump found in early clamped runs; fixed $T=60$ K `eig` is now invariant to `0.0001` across `wmax_ir=6,12,25` & `eps_ir=1e-9,1e-11`); (v) Anderson($m=4$) acceleration.

## 3. UEG + Einstein-Phonon Benchmark (vs arXiv:2508.13779 Table I)

| $r_s$ | $\lambda$ | $\omega_E$ (K) | $\mu_{\rm stat}$ | `ph_only` (ref) | `stat` (ref) | `stat_w_chi` | `dyn_ph_norm` (ref) | `dyn_Z` (ref) | `dyn_G0W0` (ref) | `dyn_full` (ref) | `dyn_full` vs `stat` | `dyn_chi_sub` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.60 | 300 | 0.2453 | 16.83 (16.8) | 7.36 (7.4) | 6.54 | 18.18 (17.8) | 9.68 (9.5) | 3.25 (3.0) | 4.67 (4.4) | -36.5% | 5.16 (-30.0%) |
| 2 | 1.20 | 1000 | 0.2453 | 139.06 (139.0) | 93.53 (93.5) | 88.43 | 141.40 (140.6) | 103.05 (102.1) | 48.87 (48.9) | 69.36 (69.2) | -25.8% | 73.65 (-21.3%) |
| 5 | 0.60 | 300 | 0.3667 | 17.01 (17.0) | 5.38 (5.2) | 4.94 | 328.71 (324.1) | 50.95 (48.8) | 7.52 (6.9) | 14.29 (13.6) | +165.8% | 15.25 (+183.6%) |
| 5 | 1.20 | 1000 | 0.3667 | 142.69 (141.9) | 83.02 (82.2) | 79.67 | 439.38 (436.4) | 179.19 (173.5) | 47.34 (45.9) | 86.41 (85.2) | +4.1% | 89.80 (+8.2%) |
| 1.33 | 1.20 | 1000 | 0.1978 | 138.73 | 99.44 | 94.09 | 123.28 | 99.54 | 57.63 | 74.91 | -24.7% | 79.48 (-20.1%) |
| 1.33 | 1.84 | 1000 | 0.1978 | 199.46 | 156.87 | 150.94 | 182.37 | 156.14 | 98.74 | 128.20 | -18.3% | 133.50 (-14.9%) |

At $r_s=2.0, \lambda=0.6$, $\partial_\varepsilon\Sigma_C=+0.051$ (`stat_w_chi`) vs $+0.305$ (`dyn_chi_sub`) and $+0.361$ (`dyn_full`) — 85% of the band-steepening slope is purely dynamical.

## 4. Cubic $Im\bar{3}m$ $\mathrm{H}_3\mathrm{S}$ (195–200 GPa)

Bozier static check (`[-15,15]` eV, anharmonic): $\mu^*=0.10\to202.96$ K (208.5), $\mu^*=0.16\to186.65$ K (187.5), `stat_no_chi` $\to160.55$ K (157.5), `stat_w_chi` $\to135.15$ K. Primary kernel `ak4_q8_sm08`: $\mu=0.1803$, $W(0,0)=0.6115$ eV, $V(0,0)=6.140$ eV, $W(544)=6.131$ eV, $\omega_{p,D}=12.93$ eV; Bozier anchor scale at $E_F$: $1.619\times$.

| Case | $\mu$ | `ph_only` | `stat_no_chi` | `stat_w_chi` | `dyn_pair` | `dyn_pair_Z` | `dyn_full` (% vs `stat_no_chi` / `stat_w_chi`) | `dyn_chi_sub` (% vs `stat_no_chi`) | `dyn_chi_qp` | $\partial_\varepsilon\Sigma_C$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `akashi4_anh` (raw, anh) | 0.180 | 270.39 | 202.71 | 189.89 | 253.53 (+25.1%) | 213.11 (+5.1%) | **157.30** (-22.4% / -17.2%) | 168.64 (-16.8%) | 210.19 | +0.367 |
| `akashi4_har` (raw, har) | 0.180 | 304.82 | 247.06 | 235.85 | 289.49 (+17.2%) | 252.84 (+2.3%) | **203.72** (-17.5% / -13.6%) | 214.05 (-13.4%) | 250.60 | +0.367 |
| `bp_anchored_anh` (anh) | 0.287 | 270.39 | 182.18 | 143.64 | 286.50 (+57.3%) | 223.40 (+22.6%) | **90.25** (-50.5% / -37.2%) | 119.81 (-34.2%) | 211.09 | +1.135 |
| `bp_anchored_har` (har) | 0.287 | — | 229.99 | 198.93 | 316.64 (+37.7%) | 258.79 (+12.5%) | **141.92** (-38.3% / -28.7%) | 171.90 (-25.3%) | — | +1.133 |
| `akashi3_anh` (3-param, anh) | 0.151 | — | 223.75 | 204.08 | 270.80 (+21.0%) | 237.58 (+6.2%) | **160.98** (-28.1% / -21.1%) | 178.03 (-20.4%) | — | +0.420 |
| `akashi4_nlf_anh` ($N_G=1$, anh) | 0.043 | — | 246.84 | 241.00 | 283.09 (+14.7%) | 252.73 (+2.4%) | **207.37** (-16.0% / -14.0%) | 212.89 (-13.8%) | — | +0.231 |

### Convergence — $\mathrm{H}_3\mathrm{S}$ (`akashi4_anh`)
| Setting | $\mu$ | `stat_no_chi` | `stat_w_chi` | `dyn_pair` | `dyn_pair_Z` | `dyn_full` | `dyn_chi_sub` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `q6_g4_b12` (`Ne=100`, `wmax=20`, `eps=1e-10`) | 0.2053 | 196.47 | 180.98 | 267.99 | 218.40 | 174.59 | 191.08 |
| `q8_g4_b12` (`Ne=100`, `wmax=20`, `eps=1e-10`) | 0.1803 | 202.71 | 189.89 | 253.53 | 213.11 | 157.30 | 168.64 |
| `q8_g6_b16_fine` (`Ne=136`, `wmax=25`, `eps=1e-11`) | 0.2097 | 197.20 | 185.05 | 248.95 | 218.19 | 154.27 | 164.96 |

Local fields (`G != 0`) supply ~75% of static $\mu$ (`NG=1`: 0.043 vs `NG=19`: 0.180 vs `NG=27`: 0.210). Uniform FS ratio anchoring fails unphysically at $\pm 15$ eV (hits 450 K cap in `dyn_pair`/`dyn_pair_Z`; negative sanity check retained in `h3s_results.json`).

## 5. Cubic $Fm\bar{3}m$ $\mathrm{Mg}_2\mathrm{IrH}_6$ (0 GPa)

Static baselines (`Ne=108` exact-binned, `occ_sanna=18.99465`, `occ_boz=17.52301`): cDOS $\mu^*=0.16\to120.61$ K (Sanna $\lambda=2.12$ vs Dolui $\sim 2.3$–$2.5$ giving 160 K); Bozier DOS $\mu^*=0.16\to120.30$ K (121.5), `stat_no_chi` $\to91.17$ K (83.0), `stat_w_chi` $\to64.36$ K; Sanna sharp DOS `stat_no_chi` $\to61.36$ K (Sanna iso SCDFT 65.9 K), `stat_w_chi` $\to41.28$ K.

### Completed Model-Sensitivity Sweep (`nu_max=60 Ha` + continuous $1/\nu^2$ tail, all `norm_err <= 1.0e-8`)
| Config | Model | $\tilde{\omega}_{p,c}$ (eV) | $V/W_0$ | `stat_no_chi` | `stat_w_chi` | `dyn_pair` | `dyn_pair_Z` | `dyn_full` (% vs `stat_no_chi` / `stat_w_chi`) | `dyn_chi_sub` (% vs `stat_no_chi`) | $\partial_\varepsilon\Sigma_C$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A_mb2.5_eps3` | `two_comp_rpa` | 1.58 | 13.70 | 61.34 | 41.28 | 214.72 | 123.46 | **34.52** (-43.7% / -16.4%) | 34.46 (-43.8%) | +4.35 |
| `A_mb2.5_eps5` | `two_comp_rpa` | 1.22 | 14.95 | 61.34 | 41.28 | 209.93 | 121.89 | **34.27** (-44.1% / -17.0%) | 33.95 (-44.7%) | +4.79 |
| `A_mb2.5_eps8` | `two_comp_rpa` | 0.97 | 16.01 | 61.34 | 41.28 | 219.76 | 124.54 | **34.16** (-44.3% / -17.2%) | 34.30 (-44.1%) | +5.23 |
| `A_mb2.5_eps5_LF` | `two_comp_rpa` | 1.22 | 11.33 | 61.34 | 41.28 | 142.81 | 99.71 | **32.11** (-47.7% / -22.2%) | 32.15 (-47.6%) | +3.55 |
| `A_mb2.5_eps5_boz` | `two_comp_rpa` | 1.22 | 14.95 | 91.14 | 64.35 | 220.01 | 135.14 | **120.51** (+32.2% / +87.3%) | 141.70 (+55.5%) | +4.59 |
| `A_mb2.5_eps5_anh` | `two_comp_rpa` | 1.22 | 14.95 | 62.91 | 41.59 | 215.99 | 126.20 | **34.18** (-45.7% / -17.8%) | 33.89 (-46.1%) | +4.79 |
| `B_mb2.5_eps5` | `eff_ueg` | 1.22 | 3.86 | 61.34 | 41.28 | 110.17 | 81.18 | **36.67** (-40.2% / -11.2%) | 76.47 (+24.7%) | +1.11 |
| `C_wpc0.8` | `two_pole_gpp` | 0.80 | 14.95 | 61.34 | 41.28 | 228.87 | 128.73 | **34.65** (-43.5% / -16.1%) | 34.42 (-43.9%) | +4.82 |
| `C_wpc1.5` | `two_pole_gpp` | 1.50 | 14.95 | 61.34 | 41.28 | 230.50 | 131.34 | **34.88** (-43.1% / -15.5%) | 34.66 (-43.5%) | +4.78 |
| `C_wpc2.5` | `two_pole_gpp` | 2.50 | 14.95 | 61.34 | 41.28 | 227.79 | 131.76 | **35.00** (-42.9% / -15.2%) | 34.82 (-43.2%) | +4.74 |

Note: `C_wpc4.0` and `Ne=160` `convergence_fine` were still running in `task-414` at the 10:13 EST submission cutoff; earlier `Ne=160` exact-binned quadrature and fixed $T=60$ K `wmax=6,12,25`/`eps=1e-9,1e-11` invariance (`0.70589..0.70584`) verified directly.

## 6. Limitations, Weakest Steps & Verification Scope
- **Independent verification scope (`@verifier-sc` / `v-hydride`, board #72/#75):** Full code audit (signs, per-spin DOS, no 2x bugs), all 24 UEG benchmarks vs `2508.13779`, H$_3$S `h3s_fixed_results.json` + 5-mode rerun, and `Mg2IrH6` code invariants (`18.99465 e-`, 60 Ha $1/\nu^2$ tail, `two_comp_rpa` f-sum `18.834 eV`) passed independently. **Caveat:** Final `Mg2IrH6` snapshot JSON (`mg2irh6_fixed_snapshot.json`), `solution.md`, and `result.json` were written after the #72 audit cutoff and were not independently re-checked.
- **Model/anchored kernels vs raw ab initio $W_{\mathbf{k}n,\mathbf{k}+\mathbf{q}m}(i\nu)$:** Biggest weakness, especially for `Mg2IrH6` (note dramatic sign reversal between sharp Sanna DOS `dyn_full` $-44\%$ and smoother Bozier DOS $+32\%$, and between `two_comp_rpa` `dyn_chi_sub` $-44\%$ and `eff_ueg` $+25\%$; also `two_pole_gpp` docstring mentions exact f-sum, whereas at `w_pc=1.5 eV` it gives `16.859 eV` vs `18.834 eV`). In `H3S`, Akashi's 4-parameter model gives $\mu=0.18$–$0.21$ vs DFT $0.295$, and `h3s_model_rpa` `q=0` drops wings/interband head.
- **Isoenergy averaging, no gap anisotropy, no beyond-RPA vertex/KO corrections** (cf. Cai et al. 2026, `2512.19382` at $r_{s,c}=4.92$ bohr), strong $\mu_F$ shifts (`-10` to `-15 eV` in `V_eff=0` $GW_0$), and digitization offsets (Errea anharmonic $\omega_{\log}=85.5$ vs Table 1 `92.9 meV`; `Mg2IrH6` clipped `t2g` spike restored near `-4.6 eV`).

## 7. Reproduction Commands
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-007114/ueg_eliashberg.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 work/PC-007114/run_h3s.py         # caches RPA kernels
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 work/PC-007114/run_h3s_fixed.py   # 1/nu^2 tail + eps=1e-10..1e-11
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 work/PC-007114/run_mg2irh6_fixed.py
```
Self-contained code and data snapshots reside under `submission/PC-007114/` and `submission/PC-007114/data/`.

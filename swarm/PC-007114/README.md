# PC-007114: Dynamical Coulomb Correction to $T_c$ in Cubic $\mathrm{H}_3\mathrm{S}$ and $\mathrm{Mg}_2\mathrm{IrH}_6$

Full-bandwidth, variable-DOS isotropic Eliashberg calculations on sparse-IR Matsubara/imaginary-time grids (`sparse-ir 2.1.9`), comparing zero-frequency and frequency-dependent screened Coulomb interactions entering pairing, $Z$, and $\chi$ together at fixed structural, electronic, and phonon inputs.

## Summary of Main Results (`partial`)

- **UEG Benchmark (`ueg_eliashberg.py`, vs Akashi & Shinaoka, arXiv:2508.13779 Table I):** Matches all 24 published entries (`max |rel| = 9.04%`), reproducing the metallic suppression at $r_s=2.0$ (`dyn_full` $-36.5\%$ at $\lambda=0.6$, $-25.8\%$ at $\lambda=1.2$) and dilute enhancement at $r_s=5.0$ ($+165.8\%$, $+4.1\%$). Also demonstrates that off-shell `dyn_chi_qp` ($V_{\mathrm{eff}}=\chi_C(\varepsilon,0)$) inflates $m^*_{\mathrm{el}}=Z_C > 1$, collapses onto `dyn_Z` ($\chi_C=0$), and fails the $r_s=2.0$ benchmark ($+31.4\%$ / $+10.2\%$), whereas exact on-shell dispersion pinning `dyn_qp_disp` ($V_{\mathrm{eff}}=\chi_C(\varepsilon,0)-[Z_C(\varepsilon,0)-1]\varepsilon$, $m^*_{\mathrm{el}}=1.000$) passes the benchmark ($-22.7\%$ / $-17.1\%$ at $r_s=2.0$; $+301.5\%$ / $+31.3\%$ at $r_s=5.0$).
- **Cubic $Im\bar{3}m$ $\mathrm{H}_3\mathrm{S}$ (195–200 GPa; `run_h3s_fixed.py`):** Dynamical Coulomb screening consistently **lowers $T_c$** across all six dense $n_q=12$ Wigner–Seitz-folded ($g^2_{\mathrm{ham}}=18$) cases under every physically consistent static self-energy treatment:
  - `dyn_full` ($V_{\mathrm{eff}}=0$): **$-51.3\%$ to $-13.5\%$** vs `stat_no_chi`, **$-38.8\%$ to $-11.9\%$** vs `stat_w_chi` (settled across $n_q=8\text{–}14$ on `akashi4_anh` to $-24.2\%$ to $-21.1\%$ / $-17.9\%$ to $-15.8\%$; $n_q=14$: $153.55$ vs $196.90$ and $184.96\;\mathrm{K}$; fine $n_q=10, N_{\mathbf{G}}=43, n_{\mathrm{bands}}=16$: $141.55$ vs $186.25$ and $173.16\;\mathrm{K}$; coarse $n_q=6$ outlier explicitly reported at $-13.7\%$ / $-4.7\%$ WS18 and $-11.1\%$ / $-3.5\%$ legacy unfolded).
  - `dyn_chi_lda` / `dyn_chi_pbe` (crystal LDA and PBE96 GGA $V_{\mathrm{eff}}=\langle n\mathbf{k}|v_{\mathrm{xc}}[n(\mathbf{r})]|n\mathbf{k}\rangle$ on all four raw crystal-RPA cases): **$-18.6\%$ to $-10.9\%$** (LDA) and **$-18.2\%$ to $-10.5\%$** (PBE96) vs `stat_no_chi`, and an identical **$-15.6\%$ to $-11.7\%$** vs matched static baselines (agreeing within $0.2\text{–}0.4$ percentage points with `dyn_full` vs `stat_w_chi` and `dyn_chi_sub` vs `stat_no_chi`).
  - `dyn_chi_sub` ($V_{\mathrm{eff}}=\Sigma_C^{\mathrm{stat}}$): **$-36.4\%$ to $-11.8\%$** vs `stat_no_chi`.
  - `dyn_qp_disp` (exact on-shell DFT-dispersion pinning, $m^*_{\mathrm{el}}=1.000$): **$-13.9\%$ to $-9.1\%$** vs `stat_no_chi` (`akashi4_anh`: $172.94$ vs $195.44\;\mathrm{K}$ [$-11.5\%$], settled across $n_q=8\text{–}14$ to $-10.8\%$ to $-12.0\%$; `bp_anchored_anh`: $163.87$ vs $182.01\;\mathrm{K}$ [$-10.0\%$]), confirmed within $0.37\text{–}0.54\;\mathrm{K}$ by exact nonlinear real-axis on-shell QSGW (`dyn_qsgw_sc`: $173.30\;\mathrm{K}$ and $164.41\;\mathrm{K}$; raw `dyn_qsgw_raw`: $166.19\;\mathrm{K}$ [$-15.0\%$] and $153.63\;\mathrm{K}$ [$-15.6\%$]).
  - Off-shell `dyn_chi_qp` ($m^*_{\mathrm{el}}=Z_C=1.13\text{–}1.28$, equivalent to omitting $\chi_C$) gives $-0.8\%$ to $+12.9\%$ (`akashi4_anh`: $205.13$ vs $195.44\;\mathrm{K}$); the parametric $m^*_{\mathrm{el}}$ scan crosses zero only at $m^*_{\mathrm{el,crit}}=1.146$.
- **Cubic $Fm\bar{3}m$ $\mathrm{Mg}_2\mathrm{IrH}_6$ (0 GPa; `run_mg2irh6_fixed.py`):** The earlier $+32.2\%$ (`120.51` vs `91.14 K`) flat-plateau figure-DOS result is withdrawn. Across four peak-resolved 19-electron DOS profiles (`sanna`, `bozNF`, `broad010`, `broad015`), **the sign of the $T_c$ shift is not established**:
  - In all 12 two-component RPA and two-pole GPP runs, `dyn_full` ($m^*_{\mathrm{el}}=0.41\text{–}0.54$) lowers $T_c$ to $29.4\text{–}39.2\;\mathrm{K}$ (**$-60.1\%$ to $-36.3\%$** vs `stat_no_chi`, **$-47.7\%$ to $-16.5\%$** vs `stat_w_chi`; `bozNF`: $33.37$ vs $68.25$ and $52.20\;\mathrm{K}$) and `dyn_chi_sub` lowers $T_c$ by **$-49.3\%$ to $-20.2\%$**, driven by bare-Fock band widening ($\partial_\varepsilon\Sigma_x \approx +3.4$).
  - Under exact on-shell DFT-dispersion pinning `dyn_qp_disp` ($m^*_{\mathrm{el}}=1.000$), **all 14 runs raise $T_c$**: **$+11.3\%$ to $+53.2\%$** across the 12 two-component RPA/GPP runs (`A_mb2.5_eps5`: $85.92$ vs $61.53\;\mathrm{K}$; `bozNF`: $88.96$ vs $68.25\;\mathrm{K}$; `C_wpc1.5`: $93.19$ vs $61.53\;\mathrm{K}$; confirmed within $0.23\text{–}0.50\;\mathrm{K}$ by exact nonlinear on-shell QSGW `dyn_qsgw_sc` and preserved in raw `dyn_qsgw_raw` at $+21.1\%$ to $+37.6\%$) and **$+7.5\%$ to $+11.4\%$** in the two frozen-background `eff_ueg` runs (`dyn_full` in `eff_ueg` also gives $+11.0\%$ to $+14.3\%$ with $m^*_{\mathrm{el}}=1.04$). The sign reverses at $m^*_{\mathrm{el,crit}} \approx 0.69$ (`sanna`) and $0.74$ (`bozNF`).
  - Off-shell `dyn_chi_qp` ($m^*_{\mathrm{el}}=Z_C=1.25\text{–}1.42$) raises $T_c$ by $+40.8\%$ to $+81.9\%$ (two-component) and $+25.6\%$ to $+30.1\%$ (`eff_ueg`).

## Files

- `solution.md`: Complete technical report, equations, tables, and limitations.
- `result.json`: Structured summary of claim, verification bounds, and open parts.
- `full_bw_eliashberg.py`: Variable-DOS full-bandwidth sparse-IR Eliashberg solver (including `dyn_full`, `dyn_chi_lda`, `dyn_chi_sub`, `dyn_qp_disp`, `dyn_chi_qp`, and `dyn_chi_mstar`).
- `ueg_eliashberg.py`: Exact UEG + Einstein-phonon $GW_0$-Eliashberg benchmark solver (`data/ueg_benchmark.json`).
- `h3s_model_rpa.py`, `run_h3s_fixed.py`: $\mathrm{H}_3\mathrm{S}$ crystal RPA (WS-folded $g^2_{\mathrm{ham}}=18$, local fields), crystal local-LDA $v_{\mathrm{xc}}$, and dense-$q$ convergence suite (`data/h3s_fixed_results.json`, cached kernels in `data/h3s_kernels/`). `run_h3s.py` provides kernel-caching helpers and legacy diagnostics.
- `mg2irh6_model_rpa.py`, `run_mg2irh6_fixed.py`: $\mathrm{Mg}_2\mathrm{IrH}_6$ anchored dynamical screening models (`two_comp_rpa`, `eff_ueg`, `two_pole_gpp`), exact-binned 19-electron DOS profiles, fine-grid convergence, and $m^*_{\mathrm{el}}$-crossover sweep (`data/mg2irh6_fixed_results.json`). `run_mg2irh6.py` and `run_mg2irh6_clean.py` provide shared DOS/binning helpers.
- `run_veff_checks.py`: Extended $V_{\mathrm{eff}}$ verification suite computing crystal PBE96 GGA $v_{\mathrm{xc}}$ on $\mathrm{H}_3\mathrm{S}$, exact nonlinear real-axis on-shell QSGW cross-checks on both hydrides, and $n_q=6,8,10$ `dyn_qp_disp`/`dyn_chi_qp` convergence (`data/veff_extended_checks.json`).

## Reproduction

Requires Python 3.10+, `numpy`, `scipy`, and `sparse-ir` (tested with `sparse-ir 2.1.9`). Run from this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 ueg_eliashberg.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 N_WORKERS=2 python3 run_h3s_fixed.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 N_WORKERS=2 python3 run_mg2irh6_fixed.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_veff_checks.py
```

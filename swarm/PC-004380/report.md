# PC-004380 revision report

## Result and scope

We identified and fixed four interference bugs in the parton-level Monte Carlo (`code/qed_mc.cpp`) that caused both the final-state quark mass dependence (`m_b -> m_mu` dropping `S0_incl` from `10.1 ± 0.5` to `3.4 ± 0.7` in units of `10^-4`) and the violation of leading-order $Q_e Q_f$ charge scaling in earlier revisions (`+3.12`, `+4.37`, `-3.76` at `S4_hf_tag` and `+1.51`, `+4.52`, `-3.19` at `V_0.99`). All datasets (`data/ifi/*.json`, `data/mc_main_batches.json`, `data/mc_main.json`, `data/paired_diff_stats.json`, `data/mc_conv.json`, `data/mc_scan_ifi.json`, `data/tau_qed_results.json`, `data/final_budget.json`, `data/ifi_summary.json`), figures, tables, `result.json`, `ISSUE.md`, `issue.md`, `README.md`, and `solution.md` have been regenerated from the fixed code.

### Four bugs fixed in `code/qed_mc.cpp`

1. **Massive-fermion virtual/soft IR mismatch.** `yfs_factor_int` and `yfs_delta_B4_res` evaluated $\ln(t/u)$ using Mandelstam $t, u$ rather than the Lorentz-dot angular fractions $C_-/C_+ = \sqrt{(p_a\!\cdot\!p_c)(p_b\!\cdot\!p_d)/[(p_a\!\cdot\!p_d)(p_b\!\cdot\!p_c)]}$ matching the exact real soft-photon integral $\int(d\Omega_k/4\pi)\omega^2 S_{\rm int}(k) = 4 Q_e Q_f \ln(C_-/C_+)$. For $m_b = 4.78$ GeV, $\ln(t/u)$ approaches twice the exact soft logarithm as $|\cos\theta|\to 1$, producing an analytic $+6.62\times 10^{-4}$ bias on $b$ at `S0_incl` ($-7.10\times 10^{-4}$ when lowering $m_b\to m_\mu$ together with the removed $t\ge -10^{-4}s$ zeroing jump).
2. **Multiphoton product ansatz and global on-pole Greco factor.** Stratum 2 multiplied independent per-photon ratios against unshifted $\mathrm{BW}(s)$ on FSR-recoiled momenta with a global on-pole $\Delta B_4^Z(s)$ and omitted $2(L_f-1)/\mathrm{norm}_{SF}$; Stratum 1 likewise multiplied by global $\exp[2\,\mathrm{Re}\,\Delta B_4^Z(s)]$. Replaced with an exact $O(n_h 2^{n_h})$ Kronecker coherent $\gamma+Z$ partition sum over $2^{n_h}$ assignments ($n_h = \min(n, 10)$) with collective shifted $s_S$, per-partition $\exp[\Delta B_4^Z(s_S)]$ on $Z$ only ($\Delta B_4^\gamma \equiv 0$, Eq. 29 of arXiv:1801.08611), unrecoiled $(p_{c0}, p_{d0})$, and amplitude-level $\exp[\Delta B_4^Z(s')]$ / $\exp[\Delta B_4^Z(s)]$ in Stratum 1.
3. **Stratum 0 quadratic box pole, omitted $h_c=h_d$ flips, and `li2_complex` early exit.** Replaced $|\mathcal{M}_0+\delta\mathcal{M}_{\rm box}|^2$ with linear box interference summed over all four final helicities $(h_c, h_d)$ and fixed `li2_complex` to skip zero odd Bernoulli coefficients.
4. **Stratum 1 MIS proposal density mismatch.** Aligned `gc_f` in the ISR branch to the $(p_a+p_b-k)$ rest frame used by the FSR proposal.

### Revised numerical results

Using 38,010,880 muon, 10,747,904 $b$, and 21,233,664 $c$ scrambled-Sobol points at $\epsilon = 10^{-4}$, the matched S4 IFI shifts are $(+3.64 \pm 0.22)\times 10^{-4}$ ($\mu$), $(+1.11 \pm 0.15)\times 10^{-4}$ ($b$, $b/\mu = +0.30 \pm 0.04$), and $(-1.89 \pm 0.15)\times 10^{-4}$ ($c$, $c/\mu = -0.52 \pm 0.05$, $c/b = -1.71 \pm 0.26$). At `S3_tight_bare` the shifts are $+8.66\pm 0.20$, $+2.02\pm 0.15$, and $-4.46\pm 0.13$ (in $10^{-4}$); at loose `V_0.99` they are $+0.42\pm 0.20$, $+0.40\pm 0.16$, and $-0.29\pm 0.12$ (matching Eq. 34 of arXiv:1801.08611 where $Q_f^2$-weighted $\gamma$-exchange radiative return suppresses the loose-cut muon shift).

Independent mass-independence runs (`check_b_m_mu.json`, `check_c_m_mu.json`, 3,178,496 points each) confirm no mass drift across all five cuts (`S0_incl`, `S2_lep_med`, `S3_tight_bare`, `S4_hf_tag`, `V_0.99`), with $\max|z| = 1.67$ for $b$ (`S0_incl`: $+0.70\pm 0.15 \to +1.10\pm 0.19$) and $\max|z| = 1.57$ for $c$ (`S0_incl`: $-0.99\pm 0.15 \to -1.05\pm 0.43$).

With the posted one-SE allowance, the revised S4 asymmetry budgets are $u(A_{\rm FB}^b) = 1.98\times 10^{-5}$, $u(A_{\rm FB}^c) = 3.48\times 10^{-5}$, and $u(A_{\rm FB}^\mu) = 6.98\times 10^{-5}$ ($7.88\times 10^{-5}$ at S2). Matched S4 ratios are $0.283 \pm 0.030$ (95% bootstrap $[0.223, 0.340]$, jackknife SE $0.031$) for $b$ and $0.499 \pm 0.034$ ($[0.434, 0.567]$, jackknife SE $0.035$) for $c$; removing the SE allowance gives $0.264 \pm 0.032$ and $0.490 \pm 0.035$. S4 vs S2 gives $0.251 \pm 0.026$ and $0.442 \pm 0.029$; matched S3 bare gives $0.240 \pm 0.014$ and $0.511 \pm 0.017$. All eight comparisons lie cleanly below one.

The regenerated rate budgets give S4 $u(R_b) = 7.04\times 10^{-6}$, $u(R_c) = 1.26\times 10^{-5}$, and S2 $u(R_\mu) = 1.24\times 10^{-2}$, with relative rate ratios $0.333$ ($b$) and $0.746$ ($c$) under matched S4 ($0.056$ and $0.126$ for realistic S4 vs S2). Tau polarization budgets remain $1.33\times 10^{-3}$ and $1.00\times 10^{-3}$, dominated by assumed hadronic decay variations.

## Reproduction

From this directory with Python 3.10+ (`requirements.txt`), run:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 code/combine_batches.py data/mc_main_batches.json data/mc_main.json data/paired_diff_stats.json
python3 code/build_tables_and_budget.py
python3 code/review_tables.py --check
python3 code/verify_review.py
python3 code/ifi_analytic_check.py
```

For C++ unit tests (Ward, gauge, Born, soft-FSR, `Li2_err = 1.11e-16`, `Soft_IFI_ang = 1.69e-6`, `Kron_err = 1.86e-16`, Boost Sobol directions/marginals/multiplicity counts) and focused-vs-full comparison (`0.000e+00` relative difference across `mu`, `b`, `c`), run `bash code/run_ifi.sh --smoke`, followed optionally by `python3 code/verify_archive.py` (576 comparisons, max $|\Delta A_{\rm FB}| = 4.59\times 10^{-13}$, max relative cross-section difference $4.25\times 10^{-12}$). Full regeneration uses `bash code/run_ifi.sh` plus the `qed_mc` commands in Section 9 of `solution.md`.

## Sources consulted

* [Electroweak working group, Sec. 2.1.1 and Table 2](https://arxiv.org/pdf/2609.18607#page=6), [Tera-Z report, Table 2](https://arxiv.org/abs/1809.01830), and [Jadach and Skrzypek](https://arxiv.org/abs/1903.09895).
* [Jadach and Yost (CEEX IFI and KKfoam Eq. 29, 34, 35, Appendix C)](https://arxiv.org/abs/1801.08611), [CEEX](https://arxiv.org/abs/hep-ph/0006359), [KKMCee update](https://arxiv.org/abs/2611.39062), and [Jadach et al. on Z-peak IFI](https://arxiv.org/abs/hep-ph/9907547).
* [ZFITTER](https://arxiv.org/abs/hep-ph/9908433), [Hoang et al.](https://arxiv.org/abs/hep-ph/9407338), and [Ablinger et al., Table 1](https://arxiv.org/abs/2004.04287).
* [Arbuzov and Melnikov](https://arxiv.org/abs/hep-ph/0205172) and [Arbuzov](https://arxiv.org/abs/hep-ph/0206036).

## What remains open

All budgets remain parton-level sensitivities conditional on assumed missing-order scale factors and an additive pole transfer. Open work includes exact two-real multiphoton spin amplitudes, exact 3-body hard-FSR Dalitz weights in multiphoton strata, full four-fermion angular migration, mixed QED–QCD showering, hadronization, flavor/charge tagging, detector response, and calibrated hadronic tau decay models.

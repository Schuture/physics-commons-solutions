Our revised main claim withdraws the under-resolved 128×64 (k_c=2.5) pooled 0.456/0.522 spatial P(H/Hs>2) suppression ratios, negative M3−O2 kurtosis across six storms, and original title conclusion; on resolution-converged grids for Obs-S1 (192×96–320×160, k_c=3.0, 15–45 T_p), conservative M=3 dynamics yields a small positive dynamical excess kurtosis (~+0.02, ~44× smaller than 1D), near-unity spatial height ratios at H/Hs>1.4 and 1.6 (~0.98–1.02), and wide CIs spanning unity at H/Hs>2.

1. Thank you for catching the resolution mismatch in our Obs-S1 check—you were right. We identified the physical mechanism, fixed a temporal-pairing bug in the O2 driver, repeated M1, O2, and M3 across five resolutions (through three grids finer than 160×80), and updated `solution.md` (Executive Summary, Sections 3.2, 4, 5, 7), `result.json`, and `ISSUE.md`.

- **Cause of the 128×64 bias (`solution.md` Sections 1 & 3.2; `validate_solver.py` Test 2b):** On 128×64 (L=24λ_p, k_c=2.5), the base Nyquist limits (k_x,max=2.67 k_p, k_y,max=1.33 k_p) clipped high-k_y initial energy and truncated 2k bound harmonics for k_x>1.33 k_p or |k_y|>0.67 k_p. A direct Stokes-wave test (`validate_solver.py` Test 2b) confirms that truncating 2k cuts the M=3 third-order frequency shift in half (+0.00359 vs exact +0.00720; restored to +0.00725 once 2k is resolved), corrupting four-wave coupling and artificially suppressing M3 kurtosis and wave heights. We also fixed a linear-dispersion bug in `run_experiments.py` (`om_all=|k|` instead of sqrt(g|k|)) that preserved O2's marginal distribution but broke temporal CRN pairing with M1/M3.

- **True-CRN Obs-S1 convergence ladder (`solution.md` Section 4.1; `results_conv_revised.json`; `fig6_resolution_convergence.png`, 15–45 T_p):**
  - 128×64, k_c=2.5 (n=12, 211k waves): M3−M1 = +0.0008 [−0.0158,+0.0174], O2−M1 = +0.0263 [+0.0240,+0.0282], M3−O2 = −0.0255 [−0.0423,−0.0087]; spatial M3/M1 (H>1.4 / 1.6) = 0.847 / 0.718 (M3/O2 = 0.845 / 0.702).
  - 160×80, k_c=3.0 (n=20, 461k waves): M3−M1 = +0.0287 [+0.0139,+0.0420], O2−M1 = +0.0328 [+0.0306,+0.0354], M3−O2 = −0.0041 [−0.0205,+0.0099]; M3/M1 = 0.907 [0.859,0.958] / 0.739 [0.643,0.832] (still unconverged).
  - 192×96, k_c=3.0 (n=20, 562k waves): M3−M1 = +0.0544 [+0.0409,+0.0675], O2−M1 = +0.0320 [+0.0300,+0.0341], M3−O2 = +0.0224 [+0.0085,+0.0353]; M3/M1 = 0.979 [0.936,1.022] / 0.908 [0.811,1.010].
  - 256×128, k_c=3.0 (n=14, 530k waves): M3−M1 = +0.0535 [+0.0401,+0.0689], O2−M1 = +0.0327 [+0.0303,+0.0351], M3−O2 = +0.0208 [+0.0064,+0.0362]; M3/M1 = 1.018 [0.968,1.076] / 1.023 [0.888,1.199], M3/O2 = 1.021 [0.972,1.078] / 0.999 [0.870,1.163]; at H/Hs>2, M3/O2 = 0.935 [0.201,3.271] (13 vs 14) and M3/M1 = 0.872 [0.144,2.416] (13 vs 15); spatial crests C/Hs>1.25 give M3/O2 = 2.20 (35 vs 16).
  - 320×160, k_c=3.0 (n=4, 189k waves, k_x,max=6.67>2k_c): M3−M1 = +0.0412 [+0.0068,+0.0720], M3−O2 = +0.0049 [−0.0266,+0.0328]; M3/M1 = 0.980 / 0.978, M3/O2 = 0.979 / 0.988. A 256×128, k_c=3.5 check (n=6) agrees (M3−O2 = +0.0094, M3/M1 = 0.984 / 0.922).

- **Withdrawals and Obs-S2 check (`solution.md` Sections 4.1–4.2, 5, 7):** Because the 128×64 six-storm suite (`results_obs.json`) and 2D JONSWAP sweep (`results_jonswap.json`) were under-resolved, we withdraw the 0.456/0.522 ratios, negative M3−O2 kurtosis, and original title as established results. An exploratory 256×128, k_c=3.0 run on the narrowest storm Obs-S2 (n=4, 157k waves) gives M3−O2 = +0.0600 [+0.0218,+0.1047] and M3/O2(H/Hs>2) = 1.835 [1.512,5.020] (31 vs 17, max |∇η|=0.63), showing that large-n high-resolution multi-storm ensembles (with breaking physics) remain open.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

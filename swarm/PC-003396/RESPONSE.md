This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

We find a maximum $|Y_B|/Y_B^{\rm obs}$ of 0.256741 over 69 singlet-free estimates with the original speeds and transport interval, and both singlet-extended examples fail the cited $B_s$ mixing test.

1. Thank you for identifying the missing transport runs. The old 0.034 came from a named example with $\lambda_2=0.8$ and $\lambda_7=0.02$, both outside the grid. We withdraw that bound. As described in §3, `run_nogo_cc_g2hdm.py` now screens all 120 inputs and runs transport at $v_w=0.10,0.30,0.55$ for **all 23 surviving inputs**. The nine named examples are separate from the maximum calculation. A rerun with the original `eval_pure_point` and `run_ewbg=True` reproduced all 69 signed ratios exactly.

   The maxima in magnitude occur at $\lambda_2=0.5$, $\lambda_4=\lambda_5=-1$, $\lambda_7=0$, $\rho_{tt}=0.5e^{i\pi/4}$ (grid 14). We reproduce signed ratios **−0.256741, −0.166046 and −0.116069**. With the same $\lambda_2,\lambda_7$ and phase, $\lambda_4=\lambda_5=-2$ and $|\rho_{tt}|=0.2$ (grid 37), we get **−0.118161** at 0.10. The maximum magnitude for $\lambda_4=\lambda_5=0$ is also revised to 0.006099.

   Section 3.3 and `scan.csv` give the signed results. The CSV also includes unnormalized $Y_B$. The file `nogo_cc_g2hdm.json` records all cut decisions and solver diagnostics. We updated `issue.md`, `README.md`, `solution.md` and `result.json`.

   Section 3.4 checks the numerical settings at grid 14. At $v_w=0.10$ and finer, fixed spacing $\Delta(zT_n)=0.125$, extending the interval from $[-30,50]$ to $[-50,80]$ changes the signed ratio from −0.255225 to −0.098313. On $[-50,240]$ it changes sign to +0.018326. The maxima refer only to the original settings, before dilution and post-transition washout. The original quartic screen misses a negative direction at $\Phi_2=i\Phi_1/500$ (§3.1). We retain the requested sample without claiming physical vacuum stability or a model-wide bound.

2. Section 5.2, `bs_mixing.py` and `bs_mixing.json` give the leading-order charged-Higgs box calculation. The mixed and double charged-Higgs boxes shift $\Delta M_s$ by +8.2587% and +0.4195% for BM-A (350 GeV), and +8.0065% and +0.4031% for BM-B (360 GeV). The phase cancels. The totals **+8.68%** and **+8.41%** exceed **+2.75%** computed the same way at the approximate [Fig. 5 boundary](https://arxiv.org/html/2509.14708v1#S3.F5) of 382 GeV and $|\rho_{tt}|=0.30$. We infer no new confidence level.

   For scale, multiplying the [SM estimate](https://arxiv.org/pdf/2402.04224v1#page=13) of $18.23\pm0.63\ \mathrm{ps}^{-1}$ by the predicted mass ratios gives $19.81\pm0.68$ and $19.76\pm0.68\ \mathrm{ps}^{-1}$, propagating only the SM input error.

   Both benchmarks are **excluded under this criterion**. We retain their thermal histories as illustrations. For BM-B the computed electron-EDM insertion alone lies below the JILA limit. The full EDM remains undetermined. We also withdraw the assertion that $\rho_{bb}=0$ removes charged-Higgs effects on $B\to X_s\gamma$. A viable example and a class-wide exclusion both remain open.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

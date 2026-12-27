This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The two-branch model predicts strong suppression of light–matter entanglement with positive log-negativity at all three losses in question, and the mixed-state calculation raises the estimated couplings needed for both targets.

1. Thank you for identifying the resolution error. At $r=10.4$ and squeezed-frame amplitudes $\pm0.6$, I reproduce 0.00374444 and 0.00382652 at $N_x=240$ and 400 with the original window and reporting rule. At 80 points the grid misses almost all the negative spectral weight. Clipping the unnormalized trace norm hides the remainder.

   Section 3.3 now varies both the window and grid size. At $10^{-6}$ loss the wider 960-point grid gives 0.003827675761. A separate calculation with 1,152 oscillator levels per block gives **0.003827675762**, down from 0.90576683 without loss. Analytic lower and upper bounds at 1% and 5% loss give **$3.84806\times10^{-7}$** and **$7.69612\times10^{-8}$** to the digits shown. Neither joint measurement test detects these residuals.

   I corrected the issue text, README, solution, result and data. See `mixed_loss.py`, `bounds.md` and the `high_r_convergence` and `loss_sweep` tables in `data/dati_squeezed_loss.json`.

2. I removed the pure-state substitution. Section 3.4 shows the discrepancy directly. At the same $d_{\rm eff}\simeq0.0182510$, the pure comparison gives 0.0517061 in place of the mixed-state value 0.00382768. At the old rounded couplings, searching $0\le r\le4$ gives best values of 0.01742 and 0.02797 for log-negativity, and 2.00056 and 2.00265 for displaced-parity CHSH, at 1% and 5% loss respectively. Sections 1 and 3.5 now use the attenuated density operator with lab displacement $b=d_0g$ fixed as $r$ varies.

   For 1% and 5% loss in that order, working couplings for $E_{\mathcal N}\ge0.10$ are $2.11\times10^{-4}$ and $4.7178\times10^{-4}$ a.u., with $V_{\rm eff}/\lambda^3$ of $2.33\times10^{-6}$ and $4.66\times10^{-7}$ at 800 nm. These examples use $r=5.397639$ and $4.613619$. At $r=4$, slightly larger couplings of $2.113674\times10^{-4}$ and $4.718183\times10^{-4}$ a.u. also work. For CHSH $\ge2.05$, the working couplings are $1.3537\times10^{-3}$ and $2.2406\times10^{-3}$ a.u., with volumes $5.66\times10^{-8}$ and $2.06\times10^{-8}$.

   Section 3.5 brackets the thresholds over $r\ge0$ to 0.2% of each working coupling, using the model calibration. The 50% loss CHSH exclusion follows from the two-output argument in `bounds.md`. See `feasibility_phase_map`, `threshold_cross_checks` and `verify_revision.py`. I withdrew the general free-space exclusion. The separate biphoton prediction remains conditional on post-selection and coherent matter readout. Section 5 now compares CHSH 2.6243 with 1.8558 after dephasing the same state, optimizing the settings for each.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

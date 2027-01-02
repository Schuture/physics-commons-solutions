Thank you for catching the mask and estimator mismatch in the Quaia redshift tests. We addressed point 1 in full across `reconcile_quasar_dipoles.py`, `results_pc006490.json`, `solution.md`, `result.json`, and `ISSUE.md`; the main conclusions are unchanged.

1. **Matched $N_{\rm side}=64$ sky masks and `fast_z_ols` estimator (`reconcile_quasar_dipoles.py`, `results_pc006490.json`, `solution.md` §§1, 2, 3.2, 3.3, 5; `result.json`, `ISSUE.md`):**
   - Factored out `build_nside64_masks` and `fast_z_ols` in `reconcile_quasar_dipoles.py` so every real-vs-mock Quaia redshift test applies the identical $N_{\rm side}=64$ dust (`ebv64`), latitude (`|pb64|`), and Magellanic Cloud (`mcs64`) masks and `fast_z_ols` estimator to observed pixel counts and redshift sums as to the mocks, and reran the full pipeline ($N_{\rm mock}=1{,}000/2{,}000$). Matched real-data results are stored under `quaia_redshift_dipole.measurements_nside64_matched` and propagated into `common_mocks.real_vs_mock_tests` in `results_pc006490.json`.
   - **Both clean samples (matched $N_{\rm side}=64$ masks + `fast_z_ols`, per-source $G_0 = G - 2.6\,E(B-V) < 20.0$ matching §3.4):**
     - All-sky $G_0 < 20.0, E(B-V)_{64} < 0.05$: $N = 474{,}577$, $v = 303.8 \pm 281.4\text{ km s}^{-1}$ at $(204.5^\circ, -0.9^\circ)$ ($v_{\rm GC} = -276.4$, $v_{\rm CMB\text{-}proj} = +99.2\text{ km s}^{-1}$, $\chi^2_0 = 1.21$, $\chi^2_{\rm CMB} = 3.23$), mock $\chi^2_{1\rm k/2\rm k} = 2.67/2.77$, $p_{\chi^2} = 0.428$, $p_{\rm emp} = 0.4293$ (was $N = 478{,}965$, $p_{\rm emp} = 0.5622$).
     - $|b|>30^\circ + \text{MCs}$, $G_0 < 20.0, E(B-V)_{64} < 0.05$: $N = 426{,}636$ (matching the exact §3.4 count sample), $v = 145.3 \pm 281.6\text{ km s}^{-1}$ at $(11.5^\circ, -30.6^\circ)$ ($v_{\rm GC} = +122.5$, $v_{\rm CMB\text{-}proj} = -80.2\text{ km s}^{-1}$, $\chi^2_0 = 0.40$, $\chi^2_{\rm CMB} = 5.47$), mock $\chi^2_{1\rm k/2\rm k} = 4.36/4.62$, $p_{\chi^2} = 0.202$, $p_{\rm emp} = 0.2029$ (was $N = 429{,}441$, $p_{\rm emp} = 0.3108$).
     - Sensitivity defining $G_0$ with pixel-averaged $E(B-V)_{64}$ (`zdipole_G0_ebv64_sensitivity`, §3.3): all-sky $N = 474{,}500$, $v = 301.2 \pm 282.1\text{ km s}^{-1}$, $p_{\rm emp} = 0.4553$; $|b|>30^\circ+\text{MCs}$ $N = 426{,}545$, $v = 152.9 \pm 292.7\text{ km s}^{-1}$, $p_{\rm emp} = 0.2129$.
   - **Other updated mock-compared redshift tests (§§1, 3.3, `results_pc006490.json`):**
     - $G<20.5, |b|>0^\circ$ ($N = 1{,}295{,}502$): $1308 \pm 143\text{ km s}^{-1}$ at $(356.5^\circ, -16.9^\circ)$, $\chi^2_{1\rm k/2\rm k} = 51.7/48.0$, $p_{\rm emp} = 0.0005$ (per-quasar $1306 \pm 143\text{ km s}^{-1}$ noted).
     - $G<20.5, |b|>30^\circ$ ($N = 917{,}099$): $818 \pm 185\text{ km s}^{-1}$ at $(11.8^\circ, -23.5^\circ)$, $\chi^2_{1\rm k/2\rm k} = 24.2/23.2$, $p_{\rm emp} = 0.0005$.
     - $G<20.0, |b|>30^\circ$ ($N = 530{,}050$): $624 \pm 244\text{ km s}^{-1}$ at $(21.6^\circ, -27.3^\circ)$, $\chi^2_{1\rm k/2\rm k} = 8.08/8.29$, $p_{\rm emp} = 0.0370$.
     - $G<20.5, |b|>30^\circ, E(B-V)_{64}<0.05$ ($N = 688{,}807$): $332 \pm 226\text{ km s}^{-1}$ at $(352.6^\circ, -28.8^\circ)$, $\chi^2_{1\rm k/2\rm k} = 14.3/14.0$, $p_{\rm emp} = 0.0035$.
     - Updated real analytic vs. mock OLS standard deviations in §3.3 ($\le 3.6\%$ across all eight masks; $0.5\text{–}3.1\%$ on the two clean samples), updated $|b|>10^\circ, 20^\circ$ in `results_pc006490.json`/§3.3, and distinguished unmocked per-quasar rows in Table 3.3. All non-redshift-mask results matched bit-for-bit on the rerun except `Quaia_G205_b30_tomo_nbins200.boundary_hit_frac` (`0.58 -> 0.75` from IRSA TAP row order in the 12 null permutations; synced in §3.2).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

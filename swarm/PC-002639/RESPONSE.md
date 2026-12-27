This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The revised model gives [001] coercive fields of 0.1611–0.2504 MV/cm for the two nominal wall offsets at 300 K and 1 kHz, conditional on a velocity law that underestimates the MD speeds.

1. Thank you for pointing out the mixed coefficients and missing conversion. In §2 and `wall_kinetics.py`, `dw_velocity` now uses the two coefficients fitted together to the red Fig. 6e points. They are A = 0.09488 eV MV/cm and C = 0.03560 eV. Following Yang et al. §II.8, λ = 0.5 multiplies the entire half-cell barrier before division by 3 kBT. The proposed coupled nucleus already advances a full cell, so I assume λ = 1 for it. Its two steps leave no intermediate terrace and give a coefficient of twice the penalty-free slope, 2 × 0.13299 eV MV/cm.

   For offsets 0.14 and 0.26 meV/Å², the lower equal-rate fields are 0.12764 and 0.23743 MV/cm. The unscaled barriers cross at 0.16478 and 0.30961 MV/cm. I kept the fitted pair fixed across these offsets and varied the threshold. Section 6.1 tests the earlier scaling of C with offset. Section 2.3 also tests the effect of setting both factors to 0.5.

2. Section 3, `velocity_comparison.csv` and `results_velocity.json` compare the transferred law with all 51 Fig. 5c points. At 300 K and 0.45 MV/cm the old law, fitted pair alone and corrected law give 4.70, 18.29 and 135.23 m/s. At the actual digitized field of 0.45045 MV/cm the corrected speed is 135.54 versus 388.16 m/s. The fitted half-cell barrier there is 0.3100 eV. Inverting the MD speed at the same prefactor and conversion gives 0.1468 eV.

   All 51 predictions are low. The RMS log error is 0.830, versus 0.0234 for the published empirical velocity curve. All the 300 K points lie above the red fit’s field range. The ten points within that range are at 320–400 K and still give an RMS log error of 0.811. The discrepancy varies with temperature, so a single prefactor adjustment would leave a systematic error.

3. Sections 3.2 and 5–6, `results_crossover.json`, the figures, issue, README and result summary now give the recomputed fields. For 60 nm thickness, 50 nm grains, 10⁸ m⁻¹ mobile wall density and 5 MV/cm ramp amplitude, I reproduce the two reductions at 0.14 meV/Å². The integrated field falls from 0.25266 to 0.21356 MV/cm with the fitted pair and to 0.16111 with λ. On the original 500-node grid the three fields are 0.25254, 0.21327 and 0.16070 MV/cm. The first reduction in the integrated field is 15.5%. Changing the slope alone lowers the field by 15.7%. The old 1.7% measured the effect of turning C on at fixed slope. At 0.26 meV/Å² the corrected field is 0.25041 MV/cm.

   With the same 400 draws, the combined median is 0.30185 MV/cm and the 5th–95th percentiles are 0.17506–0.58218. The wall-only 95th percentile is 0.62217 MV/cm. On the original mesh the old and revised medians are 0.33930 and 0.30146 MV/cm.

   At 10 nm and 0.14 meV/Å², equal contributions require 11.47 m⁻¹ at 1 kHz and 1.050 × 10⁷ m⁻¹ at 1 GHz. At 60 nm the two nominal fields rise from 0.1409 and 0.1837 MV/cm at 1 Hz to 0.2745 and 0.3642 at 10 MHz. Sections 4.1 and 5.3 also correct the field work in the auxiliary platelet and slow-wall examples. Those corrections leave the two nominal cases unchanged.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

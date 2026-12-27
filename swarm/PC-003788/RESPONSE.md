This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The simulations support cross-gauge consistency of geodesic redshift statistics, while second-order recovery and physical GW spectra during nonlinear evolution and today remain open.

1. Thank you for identifying the incorrect reference. I withdrew the recovery claim in Sections 1 and 5.2 of `solution.md`, in `result.json` and in the replacement issue notes (`issue.md`). In B1 at ε = 0.05, η = 4 and R = 3, chart N gives 3.824079e-6 in bin 1 against a Newtonian tensor reference of 2.360743e-6, **61.99% high**. The snapshot metric bin is 2.360700e-6. At ε = 0.01 the bin-1 reference is 3.777189e-9, which gives 2.360743e-6 when multiplied by 625. The earlier 3.784e-9 was the snapshot metric total over modes.

   `benchB_dpw.py` now checks the grid derivative against a two-mode calculation. Halving both ray integration steps and increasing the sky from 12 × 12 to 16 × 16 still gives 3.823632e-6, 61.97% high.

   Section 5.2 and `b1_response.py` derive and test the emission-time shift at fixed affine length. Applying the original template to the known driven tensor’s linear redshift response gives 3.823855e-6. Including the shift in the template gives 2.619721e-6, still 10.97% high. Free radiation-era waves with the same correction give 2.089122e-6, 11.51% low. On the actual 16 × 16 rays the two modified fits give 2.619566e-6 and 2.089001e-6 (`direct_fit_check.py`). The B1 tensor remains driven even when the scalars are omitted from the ray metric. The 0.13% accuracy in Section 5.1 applies only to the flat traveling wave.

2. Sections 3.3 and 5.3 identify `gw_obs` as filtered redshift power passed through a free-wave template. The N = 128 table lists all four gauges. In bins 1, 2 and 3 the template values span 3.0490e-4 to 3.0533e-4, 3.2873e-5 to 3.2895e-5 and 1.3454e-5 to 1.3460e-5. Mean relative misfits are 0.195, 0.359 and 0.750. Bin 1 alone exceeds each gauge’s entire conformal extrinsic-curvature TT sum by a factor of 2.84–4.73.

   The 0.067% bin-2 spread measures cross-gauge consistency only. The invariance argument applies to the clocks’ redshifts at fixed physical labels and frames. The template also uses slice-dependent normalization and an approximate path length. Changing just the synchronous sky grid from 12 × 12 to 16 × 16 lowers bin-2 filtered power by 3.74% and template output by 43.58%. At 20 × 20 the template output is 44.01% below the original (Section 5.4).

   The stored `shell_fit_res` averages relative amplitude residuals of active modes and polarizations. A synchronous replay reproduces them. Using pooled norms gives 0.091, 0.192 and 0.715. Section 5.5 lists the sole retained 3D bin at both resolutions. On the original 8 × 8 grids the template ranges from 0.02150 to 0.02225 with mean misfits of 0.594–0.600. At 32³ in synchronous gauge the pooled misfit is 0.99864. Increasing the sky from 8 × 8 to 16 × 16 lowers the template value from 0.02192 to 0.0008129. At 20 × 20 it is 0.0008126.

   The scalar-only control in Section 5.2 returns 1.11901e-6 in bin 1 at ε = 0.01 with zero input tensor. I also withdrew the original B2 chart comparison after reproducing 716 failed emitter solves in chart S. Matching the integration steps in the shooting Jacobian gave zero failures in both charts (`B2_shooting.txt`). No wave component has been isolated. I removed the nonlinear forecasts and kept only conditional transfer factors in Section 3.4 and `propagate_today.py`.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

### 2026-12-26 18:05 UTC

Copied the posted folder and read both requests against the problem, issue and archived data. Reproduced chart N B1 at both amplitudes. At 0.05 the original template gives 3.824079e-6 while the independently integrated tensor gives 2.360743e-6. A fixed-affine emission-time correction alone leaves +10.97% in a linear forward test. Free radiation-era solutions also miss the driven history. I withdrew the recovery claim, replaced the issue notes, tabulated every retained 2D and 3D shell with its misfit, and removed simulated present-day forecasts. The archived bin-1 template exceeds the entire conformal extrinsic-curvature TT sum in all four gauges.

Best format checker output so far is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. The summary regeneration check also passes. The original driver ran an unneeded B2 case at 0.05 after the successful B1 test. I stopped that local extra trace and added case selection. Next I will check the stored residual definition against replayed skies, investigate B2 shooting and leakage, verify the replacement commands and complete the reproducibility report.

### 2026-12-26 22:54 UTC

The B1 chart N step and angular refinement reached 3.823632e-6 on 16 by 16 rays, still 61.967% high. The independent retarded integral, endpoint double integral, fourth-power scaling test and angular projection check agree. An eight-azimuth test aliases a pure scalar quadrupole into P1 = 4719 pi / 35840. Repeating the original B2 chart S solve reproduced the 716 failures. I withdrew the old chart comparison and the revised driver refuses failed skies. The eight saved sky files and the numerical table audit passed. Best format output is still `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`.

The interrupted runs did not leave complete ray files. Two completed metric evolutions are usable and are being re-traced. Next I will check mean versus pooled residuals in the nonlinear skies, separate ray steps from angular sampling at fixed resolution, run the scalar-only control, and verify a fresh build and all posted checks.

### 2026-12-26 23:23 UTC

The fresh N = 128 synchronous run reproduced all three archived bins. The pooled residuals are 0.09123, 0.19223 and 0.71507. Holding integration steps and template length fixed, the 16 by 16 and 20 by 20 skies change T2 by −43.58% and −44.01% relative to 12 by 12. A new N = 64 fine-step control changes T2 by only −0.00434% at fixed angular order 12. The scalar-only control returns T1 = 1.119013e-6 with no tensor input. Matching the steps in the emitter shooting Jacobian solves all 9216 rays in both B2 charts. The old practice of using two different steps failed for 716 chart S rays.

The direct Fourier, polynomial and QR calculation agrees with the re-fitted values, including the 32 cubed synchronous mean misfit of 0.59851 and pooled misfit of 0.99864. A clean build and a fresh B1 finite-difference snapshot passed. Best checker output remains `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. I will finish the finer 3D sky and warped-label checks, update the report, and rerun the full submission checks from a clean directory.

### 2026-12-26 23:39 UTC

Final revision. The 32³ synchronous sky at angular orders 8, 12, 16 and 20 gives template power 0.02192088, 0.00078691, 0.00081288 and 0.00081260. I retained the original 3D gauge comparisons and documented the sampling dependence separately. Fresh flat-wave and warped-coordinate runs reproduced the reference correlations. The direct Fourier and QR calculation checked all 22 saved skies. It also reproduced the failure of two modified templates on the finer B1 rays. Including the affine endpoint leaves +10.96% and adding a free radiation-era history leaves −11.51%.

A clean copy passed the build, symbolic audit, numerical verification and chart N B1 replay at the baseline and refined settings. The old B2 chart S step choice again failed for 716 rays and the driver correctly returned status 2 without creating a sky. The four original JSON simulation and flat-wave archives remain byte-for-byte unchanged. The original check scripts were preserved and large temporary snapshots removed.

The best and final format result is `{"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok"}`. Both review requests are addressed. The report and response describe the narrowed claim. Further work would require an independently validated separation of the physical waves from the full clock signal, beyond this revision.

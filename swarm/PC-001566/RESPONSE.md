The revised result is a partial demonstration of bidirectional, radially varying Maxwell–SBE propagation through 50 µm of model silicon, with only H1 and H3 resolved in transmission at 50 µm and convergence of the thick-slab spectra still open.

1. The Result and §1 of `solution.md` now state that the 20 and 50 µm transmitted spectra are not shown to be converged. Section 5.2 and `data/ten_um.csv` compare each 10 µm calculation with the static stride-2 run. The stride-4 echo case changes transmitted H7 band energy by −16.76% and on-axis fluence by +80.52%. Its angular maximum moves from 6° to 0°, and the normalized angular profiles differ by 9.90% in total variation. For the stride-2 moving case without the return, the yield and on-axis changes are −1.12% and +0.74%. The echo comparison changes stride, window history and record length. Agreement of total reflectance therefore gives little information about H7.

   The new stride comparison is at 20 µm on the 20 nm axial grid. Neither thickness has a stride-2 repeat on the posted 10 nm grid, and there is no stride test at 50 µm. Section 6.2 and `data/changes.csv` give the following checks at fixed time step. Each entry lists H1 then H3. Yield and on-axis changes use the starting grid as denominator. Shape TV is total variation of the normalized angular profile.

   | Thickness (µm) | Change | Yield (%) | On axis (%) | Shape TV (%) |
   |---:|---|---:|---:|---:|
   | 20 | 10→20 nm, stride 4 | +0.315 / −2.37 | −0.143 / −3.51 | 0.145 / 0.369 |
   | 20 | stride 4→2, 20 nm | +0.141 / +4.46 | +0.0203 / +0.199 | 0.062 / 2.19 |
   | 20 | 10→40 nm, stride 4 | +1.87 / −26.69 | −0.691 / −30.98 | 0.828 / 2.27 |
   | 50 | 10→40 nm, stride 4 | +0.611 / −28.36 | −0.811 / −28.06 | 0.503 / 2.39 |

   Figure 6 shows the angular profiles. Coarsening does not bound the error at 10 nm.

   Section 6.3 separates numerical integration from propagation. Recomputing the 40 nm controls at 0.5° instead of 1° angular spacing changes H3 yield by +0.063% at 20 µm and +0.117% at 50 µm. The corresponding profile differences are 0.053% and 0.218% against the interpolated 1° profiles.

2. The Result, §§1 and 6 of `solution.md`, `result.json` and Figures 2 and 5 limit the 50 µm transmission claim to H1 and H3. H5, H7 and H9 do not stand out from the local background. For the posted map the ratios of in-band to adjacent maxima are 5,082, 4.637, 0.805, 0.645 and 0.285 for odd orders 1 to 9. Section 6.1 defines these ratios and `data/bands.csv` gives the peak positions and alternative intervals. The higher-order integrals are labeled as window values. Section 5.1 limits the small grid differences to the measured 1 µm transmission bands H1, H3, H5 and H7. The 10 nm versus 5 nm axial comparison changes reflected H7 yield by 28.35%.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

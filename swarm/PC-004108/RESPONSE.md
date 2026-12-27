This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

I withdraw the claim that plastic FCC has lower free energy than three distinct search-derived phases at 50 K and report a partial search test with finite-cell free-energy estimates for rigid methane.

1. Thank you for flagging the missing header. I added `ch4_pimc.hpp`, reconstructed from the submitted interfaces, equations, tests and Python model. The original Monte Carlo trajectories are not assumed reproducible.

   I tested the commands in section 5 of `solution.md` from fresh copies, running the production cases by label. `bash verify.sh` compiled all three C++17 programs and exercised all nine configurations with short trajectories. All seven test groups passed. The largest discrepancy between cached and directly summed energies in moving cells was 4.55 × 10⁻¹² K. An independent NumPy image sum for a charged skew cell agreed to 1.14 × 10⁻¹² K per molecule. Both seeded searches reproduced the saved 64-candidate JSON files byte for byte.

2. I confirmed that enabling strain alone left the input shape in thermodynamic integration (TI). In `free_energy.cpp`, every TI replica now uses the mean sampled cell matrix, uniformly adjusted to the mean volume, and site positions from drift-corrected unwrapped fractional centroids. `summarize_all.py` checks both against 20 NPT block means. Tests reject substituting either the volume-scaled input cell or the affinely mapped starting sites. Section 3 gives the protocol.

   I reran the original ranks and molecule counts with all charges, 50 K, zero external pressure, eight beads and a 10.5 Å cutoff. The table gives differences from cubic FCC in K per molecule using the original finite-size convention. I recalculated the cubic reference as −1316.82 ± 0.95 K per molecule.

   | Start | Withdrawn | New fixed shape | New flexible shape |
   |---|---:|---:|---:|
   | `q_r5` | +21.56 | +18.73 ± 6.96 | +5.80 ± 1.88 |
   | `q_r0` | +32.11 | +33.06 ± 1.32 | +4.40 ± 3.26 |
   | `st_r0` | +26.16 | +25.67 ± 2.14 | +0.85 ± 1.65 |

   The `q_r5` mean is plastic FCC-like, with 36/36 FCC neighborhoods and mean orientational order 0.047. Only three sites pass that criterion in the second half. A second seed gives 36/36 overall with the opposite drift between halves and **−0.32 ± 1.57 K** relative to cubic FCC.

   The `q_r0` mean has 24 FCC and 24 HCP environments in a mixed stack, with mean order 0.042. A four-layer model fits all 48 centers with 0.168 Å RMS residual. The `st_r0` mean is plastic HCP-like with 72/72 HCP sites, mean order 0.053 and 0.178 Å RMS residual.

   Sections 4.1–4.3 and `diagnostics.md` give the checks. Errors cover grouped TI sampling only. The shorter fixed-shape controls support the concern about strain, though the site and orientation distributions also change. The revised issue, solution and result record count none of these inputs as a distinct localized competitor.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

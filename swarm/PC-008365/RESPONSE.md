This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

Our revised partial result finds no resolved bulk $T_{\rm BKT}$ maximum at 18 GPa and a Hund pairing scale that rises with compression on the original $n_k=64$ grid.

1. Thank you for finding the reversed interpolation axis. All four calls in `run_trajectories.py` now use `yi_strain_exchange` in `datasets.py`, which sorts the strain–exchange pairs together. At 0, −1.2, −2.0 and −4.1% strain this gives 0.1370, 0.2189, 0.2841 and 0.5925 eV. The pure one-orbital Hund calculation gives 0.124, 0.663, 1.329 and 40.977 K. We withdraw the claim of a reversed strain response. Doubling the Hund grid (`run_hund_check.py`) gives 0 (no bracket), 0.752, 0.394 and 40.088 K, so the order of the small temperatures is mesh sensitive. The near-41 K value occurs at −4.1%, while the −2% result remains far below the film onset.

   We reran the strain calculations and all affected −2% film doping curves (36 two-component and 18 Hund points across three orbital partitions). With tight-binding occupations, $V=t_{xz}$ and Yi exchange, the two-component pairing scales at the four strains are 41.0, 133.4, 135.4 and 54.9 K. The stiffness estimates are 38.9, 104.8, 99.8 and 45.8 K. For the no-γ U4 film at oxygen excess −0.16, −0.08, 0, +0.04, +0.16 and +0.21, the corresponding values are 147.7, 141.6, 135.4, 124.7, 0 and 0 K. Zero indicates no detected crossing. The $n_k=64$ Hund series is 6.392, 1.633, 1.329, 1.522, 1.576 and 0.410 K, so we also withdraw the monotonic doping claim for this exchange. See `solution.md` Sections 4 and 5.3–5.5, Fig. 2, `trajectories_results.json` C, E and F, and `supplement_checks.json`. The new `run_supplement.py` uses the main film search settings and corrects the Yi anchor for the substitution check. This standardization also changes a few supplementary RIXS values slightly, as detailed in Section 3.2.

2. We agree that the 5% pairing bracket was too wide to rank the two leading values for `V_2txz|J_zh8|dz_dmft_static`. We reproduced $T_{\rm BKT}=114.72$ and 117.03 K at 0 and 18 GPa. Tightening the relative pairing bracket to $10^{-4}$ and removing the absolute stopping floor gives 114.50 and 113.85 K at $n_k=24$, and 112.63 and 109.14 K at $n_k=40$ at fixed $\mu/t$. Both ten-point sweeps peak at **0 GPa**. Tightening the tolerances again changes each of these four values by less than 0.01 K. The large ambient-pressure prediction disagrees with experiment.

   Refining the 24 main curves gives ranges of 0–379.3 K for pairing and 0–169.2 K for stiffness. The 15 auxiliary curves use the same refinement and are excluded from these counts. At $n_k=24$ the stiffness maxima occur at 0, 15, 30, 50, 60 and 70 GPa for 5, 4, 3, 2, 4 and 6 curves, respectively. A second close comparison changes the 70 GPa count. For `V_2txz|J_se_ve|dz_ch` the refined values at 0 and 70 GPa are 114.50 and 114.23 K. That ordering reverses at $n_k=40$, so the counts are specific to $n_k=24$.

   We also recomputed the pressure decomposition at this precision. Filling leads two of three pairing increases from 15 to 30 GPa (+81.4 and +75.6 K), and hybridization leads the third (+52.0 K). See `solution.md` Sections 3.2 and 5.1–5.2, Fig. 1, `run_peak_checks.py` and `bulk_peak_checks.json`. Both corrections are reflected in `issue.md`, `README.md` and `result.json`. `verify_revision.py` checks the interpolation, strain and undoped-film agreement, and the sampled maxima against the saved data.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

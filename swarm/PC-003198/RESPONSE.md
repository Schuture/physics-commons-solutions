Revised claim: SPARC-matched hierarchical nuisance inference absorbs 71.8–98.8% of SPARC-grid noiseless gravitational RAR variance across the tested ΛCDM suites (leaving population-level agreement with SPARC's 0.0344 ± 0.0010 dex open), while observable pressure-corrected FIRE-2 cold-HI curves still have 2.0–3.9× SPARC scatter (with calm-dwarf agreement also left open), and Core-to-cosmic-ray feedback shifts four matched sub-L* dwarfs perpendicularly in both directions.

Thank you for the careful review. Each open point has been addressed:

1. **Gravitational scatter conclusion narrowed to measured variance reduction:** We removed the claims that gravitational RAR scatter is "reconciled", "reproduces SPARC's ~0.035 dex", or is "compatible with SPARC", and limited the conclusion to the measured reduction in apparent gravitational scatter under identical nuisance marginalization (71.8–98.8% variance absorption relative to SPARC-grid noiseless RMS; 86.9–96.4% in the N=149 ladder). We now state explicitly that the hydrodynamical mock intervals reflect observational realizations of small fixed halo sets (e.g., FIRE-2 Core midplane median 0.0113 dex [0.0079–0.0135] across eight fixed halos, well below SPARC's 0.0344 ± 0.0010 dex) rather than cosmological halo sampling or SPARC galaxy selection, leaving population-level gravitational scatter agreement with SPARC open. Updated in `solution.md` (§§1, 4.2, Table 4.2a note, §6), `README.md`, `result.json`, and the issue title and summary.

2. **Mixed-mass identification of the 0.0478 dex calm Core fit and calm-dwarf agreement left open:** We explicitly relabeled the `Calm Core` (κ_gas ≥ 0.75, N=5: 0.0478 dex, range 0.0477–0.0481 dex) and `Calm All Suites` (N=11: 0.0572–0.0597 dex) results as mixed-mass fits dominated by massive spirals, dropped the comparison claiming agreement with SPARC sub-L* dwarfs (0.0461 ± 0.0023 dex), and left agreement for calm dwarfs open. In `analyze_hi_mechanisms.py` and `results/hi_mechanisms.json` (`kinematic_regularity_mass_composition`), we recorded the exact fitted-point fractions: three of the five calm Core galaxies (`m12f_core`, `m12i_core`, `m12r_core`) exceed the M_bar < 10^10 Msun dwarf cut and supply 85.4% (1,560/1,827) of fitted observable-HI points (83.9% in `mid`), while in `Calm All` five spiral runs supply 76.5% (2,880/3,766) and the six calm dwarf runs come from only two unique halos (`m11b`, `m11h`). Updated in `solution.md` (§§1, 4.2, Table 4.2b, §6), `analyze_hi_mechanisms.py`, `results/hi_mechanisms.json`, `README.md`, `result.json`, and the issue summary.

3. **Recomputed Core → CR baryon and dark matter contributions using all gas consistently in total acceleration:** In `analyze_hi_mechanisms.py` (`compute_triplet_decomposition`), we fixed both counterfactual swaps to use total baryons `g_bar_mid` (stars + all gas) in `g_tot = g_bar_mid + g_dm_mid` (matching `g_tot_mid` identically with no omitted gas) while evaluating the RAR prediction at observable `g_bar_hi_mid`, and regenerated `results/hi_mechanisms.json`. The recomputed (Δ_tot, Δ_bar, Δ_DM, Δ_cross) values (in dex) are:
   - `m11b`: (−0.13660, −0.11115, −0.02656, +0.00111)
   - `m11d`: (+0.16944, +0.07518, +0.09797, −0.00371)
   - `m11h`: (+0.03369, +0.03164, +0.00635, −0.00430)
   - `m11i`: (+0.27874, +0.23896, +0.02910, +0.01069)
   - `m12i`: (+0.01806, +0.07025, −0.03119, −0.02100)
   Updated in `solution.md` (§4.3, including a full summary table), `analyze_hi_mechanisms.py`, `results/hi_mechanisms.json`, `README.md`, `result.json`, and the issue summary.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

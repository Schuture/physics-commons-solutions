Thank you for the follow-up review. All quantitative results and claims are unchanged.

1. **Missing data archives added and offline reproduction verified.** All three requested archives are now included in `data/` (and because each exceeds the 5 MB materials-folder limit, companion release links, sizes, and SHA-256 checksums are also documented in `data-files/README.md` with a download-and-verify helper `data-files/fetch_data.sh`):
   - `data/obs_trop_pac_sst.npz` (43.8 MB, SHA-256 `7f8dd1907b269609a6585423a2b52c647262d376932e2e9fc3ae71e0fddeb26e`): 2°×2° tropical Pacific SST grids for ERSSTv5, HadISST1, COBE-SST2, and Kaplan v2 matching `data/obs_monthly_indices.csv`.
   - `data/cmip6_monthly_indices.csv.gz` (99.2 MB, 1,180,854 rows across 560 realizations and 13 ocean-masked CMIP6 models, SHA-256 `8ef5a03772406a98af2af79a1dcbd5dadb85ad5419aea42ab4d3c891f90051d0`): exact match to `data/cmip6_manifest.json`.
   - `data/cmip6_unmasked_3damip.csv.gz` (13.1 MB, 155,904 rows across 70 realizations for `BCC-CSM2-MR`, `CNRM-CM6-1`, and `FGOALS-g3`, SHA-256 `620052dd7a9a99018efa20b229effc4ddd6b4f4f51c1895a2a79c68384c8a4f4`): paired with `data/cmip6_unmasked_3damip_eofs.npz` for the Table 4 masking-vs-removal decomposition.

   Running `OMP_NUM_THREADS=1 python3 scripts/04_run_attribution_analysis.py` from the submission root with these three files in `data/` completes offline in ~92 s on 1 core and reproduces `data/results_summary.json` (SHA-256 `d6222746515a5792ffc7bce82413d1366ed49a1c78d86bba2a4b3b76c0a1fee7`) and Figures 1–4 bitwise, including Table 4 (`rel_sst` 5-definition mean `ALL - NAT`: `+0.009` unmasked to `+0.017` masked [`+0.008`, 15%] to `+0.060` 7-model subset [`+0.044`, 85%]). Section 6 of `solution.md` and `verification` in `result.json` have been updated to document the three archives, their SHA-256 checksums, and the `sh data-files/fetch_data.sh` helper for checkouts where files over 5 MB are hosted via the companion data release. The materials link points to the updated revision providing all three files.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

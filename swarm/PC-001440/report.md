# PC-001440 revision report

## Main result

The original surface search missed lower-energy states. For the PACE examples Σ5(310), Σ5(210) and Σ17(410), updating the products alone changes the work to 1.196, 1.129 and 1.373 J/m², respectively. Updating the intact boundaries too gives 1.391, 1.221 and 1.373 J/m² at 7+8, 5+6 and 10+10 H. The independent random-start standard deviations are 0.141, 0.213 and 0.160 J/m². The measurements are differences of sampled end-state energies under an imposed partition. The selected configurations do not establish equilibrium or global convergence.

Across the six cells at 0.296–0.307 H/Å² the revised PACE range is 1.221–2.154 J/m². The Σ29 series reaches 2.344 J/m² at 0.151 H/Å² with 17+18 H. For Kumar, the products at the highest inventory in Σ5(210) and the Σ5(100)/(430) asymmetric tilt lie below the sampled intact states. These energy differences alone do not imply barrierless fracture.

The revised single-H NQC-PACE minus PACE shifts run from +38.89 meV on (210) to +65.39 meV on (100). The (112) shift is +42.83 meV, separated from (111) at +55.03 meV. Ito already compares (100), (110) and (111) in Supplementary Fig. 2c. The additional facets compared here are (112), (210), (310), (410) and (430).

## Reproduction

From the folder containing `solution.md`, run `python3 verify.py` to check the archived data and `python3 tabulate.py`, `python3 render_tables.py`, `python3 generate_figures.py` to reproduce the tables and plots. The force-field replay and exact environment are in `README.md` and `environment.yml`. The full pipeline builds the clean slab cells with `prepare_cells.py`, replays eight of the earlier cleavages with `posted_cut.py`, generates the independent trials with `run_plan.py`, continues high residual forces with `continue_relaxations.py` and tightens candidate structures with `refine_splits_and_large.py`. Runs use LAMMPS 22 July 2025 Update 4 with ML-PACE and EAM/fs, Python 3.11, NumPy and SciPy. Matplotlib renders the plots.

The pinned weights are downloaded and checked with `download_potentials.py`. Use `validate_stgb.py` for the bulk reference, `recheck_energies.py` for the selected and clean coordinates and `audit_starts.py` for an independent single-point evaluation of the 672 trials behind the reviewer examples and the PACE and NQC-PACE facet table. The last check gave a maximum energy difference of 4.1 × 10⁻¹² eV.

The 480 searches contain 7,512 starts with 7,492 accepted. Recreating the starting H coordinates gave an exact match. The raw trials include 18 close H pairs and two high-force rejections. There are 112 primary work estimates and 64 additional split comparisons. The 1,320- and 1,632-Fe cells give PACE works of 2.424 and 2.809 J/m² near 0.15 H/Å², respectively. With `python audit_starts.py --all` the largest energy discrepancy over all random end states was 7.3 × 10⁻¹¹ eV. The maximum for the 480 selected and 128 clean structures was 7.0 × 10⁻¹¹ eV.

The eight replayed cleavages matched their reported energies within 0.000005 eV and preserved the Fe counts. The earlier 12+11 split sums for Σ29 with 23 H were lower than the new samples by about 0.10 eV for both ACE models. Section 2 quantifies this source of uncertainty. For the clean Σ29 Kumar reference `python check_clean.py` lowers the maximum force component from 0.111 to 0.0000503 eV/Å. The associated change in ΔW is −0.000516 J/m². The primary tables retain the clean reference used to initialize the searches.

## Sources

* The Physics Commons problem PC-001440, posted solution, original data and code, and the three review requests define the scope and comparisons.
* [Azócar Guzmán and Janisch, Phys. Rev. Materials 8, 073601 (2024)](https://arxiv.org/pdf/2403.04741), Table I and Figs. 4 and 12, give DFT context for two symmetric tilts.
* [Ito, Fe-H_PACE](https://arxiv.org/abs/2512.22934) and [Ito, Fe-H_NQC-PACE](https://arxiv.org/abs/2608.16652) give the model context. [Supplementary Note 1 and Fig. 2c](https://assets-eu.researchsquare.com/files/rs-10729705/v1/3016ec04b7ea62b59e18a376.pdf#page=3) of the [NQC-PACE study](https://doi.org/10.21203/rs.3.rs-10729705/v1) establish the prior surface comparison. The source PDFs were inspected with Poppler.
* Model files come from [Fe-H_PACE](https://github.com/KazumaIto0810/Fe-H_PACE), [Fe-H_NQC-PACE](https://github.com/KazumaIto0810/Fe-H_NQC-PACE), and the NIST repositories for [Wen](https://www.ctcms.nist.gov/potentials/entry/2021--Wen-M--Fe-H/) and [Kumar et al.](https://www.ctcms.nist.gov/potentials/entry/2023--Kumar-P-Ludhwani-M-M-Das-S-et-al--Fe-H/). Full file identifiers and hashes are in the downloader.

## Open work

No new DFT calculation was performed. The published symmetric-tilt comparisons differ in geometry, end-state definition and in some cases coverage. Model agreement on the seven coincidence examples cannot establish accuracy at genuinely general boundaries or at thousand-atom scale. Additional Fe structures, H partitions, extrapolation checks and matched electronic-structure calculations are needed. A fixed inventory does not determine chemical-potential-dependent segregation or a fracture free energy.

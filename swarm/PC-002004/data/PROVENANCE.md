# Data Provenance for `submission/PC-002004/data/`

Every file in this directory is either a verbatim small snapshot or a deterministically parsed extract from an open, reachable primary source (all downloaded 2026-12-25):

- `ec_she_ddpc1.txt` (37,614 B): verbatim copy of `data_DDPC1/results_EC.txt` from `https://github.com/aravlic/EC_SHE` (commit recorded in `source_commits.txt`). Companion data to Ravlić & Nazarewicz, *Phys. Rev. C* **111**, L051305 (2025) [`arXiv:2409.04620`]. **Audit note:** row `Nh287` prints `EC(1-)=1.000000e+10` alongside finite `Bp(1-)=1.859e+05 s`.
- `ec_she_ddpcx.txt` (37,614 B): verbatim copy of `data_DDPCX/results_EC.txt` from `https://github.com/aravlic/EC_SHE` (same commit). Distinct MD5 from `ec_she_ddpc1.txt`; contains DD-PCX functional results. **Audit notes:** (1) row `Db266` reports `Total(s) = 1.380576e+01`, which disagrees by `85x` with `1/sum(1/partial_i) = 1175.55 s`; `run_weak_analysis.py` reconstructs `T_tot` from the 8 partial channels for all rows; (2) rows `Rg282` (`EC(1-)=1e10` vs. `Bp(1-)=2.36e6 s`), `Mt276` (`EC(1+,1-,2-)=1e10` vs. `Bp(2-)=4.74e8 s`), and `Lr258` (`EC(0-)=1e10` vs. `Bp(0-)=1.34e6 s`) print `1e10` EC sentinels alongside finite `Bp` in the same multipole (recorded in `results/summary_metrics.json`).
- `ravlic_no_stat_unc.txt` (1,587 B): verbatim copy of `supplemental_material/results_No_stat_unc_0218.txt` from `https://github.com/aravlic/EC_SHE`.
- `og294_dft_density_radial.dat` (30,075 B): verbatim copy of `density_radial.dat` from `https://github.com/aravlic/electron_capture_exact` (`master` branch, commit recorded in `source_commits.txt`). Companion data to Ravlić, Schwerdtfeger & Nazarewicz, `arXiv:2503.14613`.
- `ravlic_exact_benchmarks.csv`: extracted from `electron_capture_exact/calculations_R/` (and `calculations_DFT/` for audit) by `prepare_data.py`. Note `K0 + K1` convention matches `figures.ipynb` Cell 7 (verified on spherical `Pd96`: `K1/K0 = 1.9987`).
- `ravlic_og294_orbitals.csv`, `ravlic_og294_wf_samples.csv`, `ravlic_dft_vs_r_audit.csv`: extracted from `electron_capture_exact/calculations_R/Og294/FF_1m/K0/` (and `calculations_DFT/Og294/FF_1m/K0/` for the `+20.8%` `MCDF/DIRAC` audit row) by `prepare_data.py`.
- `ravlic_table_s2.csv`: parsed from `SM-final.tex` Table S2 inside `https://arxiv.org/src/2409.04620` (44 candidate nuclei in `101 <= Z <= 118`).
- `ame_nubase_z101_118.csv`: parsed by `prepare_data.py` from:
  - AME2020: `https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt`
  - NUBASE2020: `https://www-nds.iaea.org/amdc/ame2020/nubase_4.mas20.txt`
  - AME2026: `https://www-nds.iaea.org/amdc/ame2026/mass.mas26.txt`
  - NUBASE2026: `https://www-nds.iaea.org/amdc/ame2026/nubase.mas26.txt` (**Audit note:** line `286 1150 286Mc` verbatim prints `80 s 60`, ~1000x longer than the experimental discovery half-life `20 +98/-9 ms` in Oganessian et al., *Phys. Rev. C* **106**, 064306, 2022; `ame_nubase_z101_118.csv` preserves the verbatim NUBASE2026 table entry and `run_weak_analysis.py` records the 20 ms / 80 ms sensitivity check in `results/summary_metrics.json`.)
- `qec_multimodel_z101_118.csv`: extracted for the 293 `EC_SHE` nuclei from:
  - BMEX HDF5 (`https://bmex.dev/`, file `2-26-25.h5`): `FRDM12`, `UNEDF1`, `UNEDF2`, `SLY4`, `SKMS`, `SKP`, `SV`, `D1M`, `HFB24`, `BCPM` (`ElectronCaptureQValue`, verified against AME2020 to mean `-0.0009 MeV`).
  - `WS4.txt` and `WS4_RBF.txt` (Wang, Liu, Wu & Meng, *Phys. Lett. B* **734**, 215, 2014).
  - `DRHBc` PC-PK1 Part III (`drhbc_pcpk1_part3.txt`, `arXiv:2610.04886`; `Q_EC = M_atom(Z,A) - M_atom(Z-1,A) = Eb(Z-1,A) - Eb(Z,A) - 0.782347 MeV`, storing both `Eb_cal` as `Q_DRHBc_PCPK1` and `Ebrot_cal` as `Q_DRHBc_PCPK1_rot`).
  - (`DZ28_RBF.txt` has 0 overlapping entries in `101 <= Z <= 118` and is excluded from `qec_multimodel.py`.)

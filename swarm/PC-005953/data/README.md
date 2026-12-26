# Data guide

The gap errors are signed, in eV. Positive errors overestimate the equilibrium gap. All settings specify the nominal fundamental field `F0` in atomic units. The field and score comparisons assume exactly known $T_2=2.0$ fs. The separate mismatch test keeps the data fixed and varies the template dephasing time.

## Revised tables

**`fields.csv`** covers 215 settings at each of four numerical resolutions. Use `(level, phi_deg, lam_nm, F0, eg0_ev, vsp_ev)` as a unique key. The level names are defined in §2.4 of `solution.md`. Filter on `tag` for the two nominal MgO lines or for gap and hopping variations. The first-failure comparison excludes the 600 nm row group and all variations. `added=True` identifies the 25 regular additions at 45°. The extra 800 nm checks are kept separately.

* `n_full`, `n_undr` and `n_ad` count retained harmonic orders. `state` is the full fit's decision conditional on the full and undressed masks both retaining at least two orders. A full fit with too few orders in the control may still have numerical diagnostics. A blank cell indicates an unavailable or inapplicable quantity.
* `dP_eV`, `sigma_eV` and `z` give the full fit, phase-only error scale at the reference gap, and their absolute ratio. `dP_grid_eV` and `loss_grid` describe the best sampled trial before quadratic interpolation. A new grid endpoint has state `edge` and is excluded from the decisions. The historical fit retains its original labels with a separate `old_edge` flag. `slip` flags separated global and local fits as defined in §2.4.
* The suffixes `_undr`, `_ad` and `_inter` refer to the undressed, adiabatically shifted, and full interband-only currents. `ad_state` uses the adiabatic spectrum's own mask and precision. For the comparison in §5 both error magnitudes are tested against `sigma_eV` from the **full** spectrum. A blank interband result in the historical rows means that this column was not recomputed for that search.
* `selected` gives membership in the full classifier subset. `dE_AS_eV` and `chi_AS` are the trajectory estimate and its ratio to the reference gap. `Xi_AS`, `Xi_Gamma` and `Xi_Kane` divide the corresponding shifts by `sigma_eV`. `inv_sigma`, `inv_gamma`, `Bloch` and `Up_Eg` are comparison scores, with $U_p/E_g=(1/\gamma_K)^2/2$.

**`t2_mismatch.csv`** has three rows per setting. For this test `state` refers to the undressed fit. `paired` requires the two harmonic-count cuts at the data dephasing time. It is independent of the full fit's gap minimum. This includes rows where the full minimum is at an endpoint. Filter on `paired=True` and `added=False` for the 186 original controls. `t2_mesh_check.json` repeats the specified example with finer propagation.

**`collapse_metrics.json`** contains counts, first failing samples, later passes and scores. `posted` uses the original 190 inputs. `posted_method_extended` uses the original fitter on all 215 inputs. `review`, `fine` and `fine_20meV` re-fit the same 215 inputs. `n_paired` counts the two-mask criterion and `n_classified` counts pass/fail decisions. `full` and `adiabatic` use the selected subset. `all_full` uses all classified full rows. `comparison` compares only settings classified on both grids. `t2_counts` gives the three matched and mismatched control counts.

## Spectra and checks

* `phases_review.npz` and `phases_fine.npz` contain the metadata and arrays used for the uniform scans. `run_revision.records(level)` yields a setting, final population, observations and template phases. The four observation matrices are full, adiabatic, full interband-only and undressed, with columns $(q,A_q,B_q,\Phi_q)$ in harmonic order. The template array uses axes (template $T_2$, gap offset, harmonic). Times are listed in `metadata`. Gap offsets run from −0.40 to +0.80 eV in 0.010 eV steps. Index 40 is zero. No object arrays or pickles are required.
* `orbital_examples.json` stores output from the original C solver at five test settings. `solver_comparison.json` gives the numerical comparison with the batched propagation on the same short gap grids.
* `convergence.csv` varies momentum, time and trial-gap steps for a local fit on ±0.10 eV. `weak_800.json` gives additional broad searches, including the harmonic masks at 0.00786 and 0.00787 a.u. `weak_800_posted.json` gives the separate 0.0085 a.u. check using the posted fit.

## Original protocols

`suite1a_phi0`, `suite1b_phi45` and `suite2_ablation` are the original inputs and coarse results. `suite1b_phi45_low` extends the 45° inputs. The suffix `_fine.json` on these files refers to the older **local gap refinement**, with 64 momenta and 128 time steps per cycle. `deep_collapse_analysis.json` is retained for the original inputs only. The additional dimensional, multiband, phase noise, Kronig–Penney and trajectory calculations are described in §6.2. They are excluded from the revised map and classifier. Missing numerical diagnostics are represented by JSON `null`.

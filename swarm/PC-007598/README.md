# PC-007598: CMB Limits on Stellar-Mass Primordial Black Holes with Radiative Accretion Feedback

Self-contained 1D steady-state H+He photoionization–thermal equilibrium, Park–Ricotti (PR) jump, DM mini-halo, PR-internal Compton drag, Eddington-capped ADAF, and Poulin et al. (2017) coupled disk-vs-spherical transition solver for dark-age CMB bounds on monochromatic PBHs ($M \in [10, 10^4]\,M_\odot$).

See [`solution.md`](solution.md) for full equations, validation diagnostics, convergence tables, and limitations.

## Headline Results (Matched Converged Grid: $z \in [15, 1200]$, $N_z = 48$, $N_v = 128$, $N_r = 40$, Threshold-Aligned GL $N_w = 80$, $n_{\rm sub} = 8$)

- **Ionized-gas temperature & sound speed (relation to Ricotti, Ostriker & Mack 2008, `arXiv:0709.0524` Sec. IV.2.1):**
  - Fiducial SED ($E_{\min} = 13.6\text{ eV}$, $\alpha = 0.9$): **$T_{\rm eff} = 2{,}579\text{–}3{,}609\text{ K}$** (**$c_{s,\mathrm{in}} = 5.98\text{–}7.10\text{ km/s}$**) over $z = 300\text{–}1100$, $M = 10\text{–}10^4\,M_\odot$ (**$2{,}582\text{–}2{,}796\text{ K}$** at $z = 500$, recovering ROM08's pure-H $\sim 2{,}100\text{ K}$ plateau within $\sim 9\%$ before adding He I/II photoionization, BH X-ray Compton heating, and PR jump density).
  - Hard-floor SED ($E_{\min} = 100\text{ eV}$, $\alpha = 0.9$): **$T_{\rm eff} = 5{,}878\text{–}7{,}125\text{ K}$** (**$c_{s,\mathrm{in}} = 8.91\text{–}9.93\text{ km/s}$**) at $z = 300\text{–}600$.
  - Steady-state equilibrium ($t_{\rm th}/t_{\rm flow} \le 1$) holds at $z = 300\text{–}1100$ for $M \ge 100\,M_\odot$ (`0.31` at $100\,M_\odot$, `0.015` at $10^3\,M_\odot$ at $z=300$), is marginal at $30\,M_\odot$ (`0.59–1.23`), and breaks down at $10\,M_\odot$ (`4.06` at $z=300$) and $z \lesssim 100$.

- **Calibrated 95% CL upper limits on $f_{\rm PBH}$ (`AK17` + single-parameter `S_PCA` threshold anchored to Agius et al. 2024 `PR(10^3 Msun)`):**

| $M\,[M_\odot]$ | Agius+24 `PR+halo` | SC Disk + Drag (with halo) | SC Disk + Drag (no halo) | Coupled Disk↔Sph (`d=0.05 pc`, halo) | Coupled (`d=0.0914 pc`, halo) | Coupled (no halo, `d=0.05 pc`) | Converged Sph. Brem. (`AK17_coll`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | `8.78e-2` | `5.67e-4` | `7.77e-4` | `4.38e-3` | `9.76e-3` | `6.81e-3` | `1.00` |
| 30 | `1.42e-2` | `1.11e-4` | `1.88e-4` | `5.73e-4` | `1.17e-3` | `1.15e-3` | `1.00` |
| 100 | `2.33e-3` | `8.19e-6` | `3.13e-5` | `4.91e-5` | `9.47e-5` | `1.80e-4` | `1.00` |
| 300 | `4.66e-4` | `9.18e-7` | `5.08e-6` | `2.45e-6` | `4.33e-6` | `2.76e-5` | `4.09e-1` |
| 1000 | `7.83e-5` | `1.25e-7` | `1.07e-6` | `1.78e-7` | `2.36e-7` | `3.15e-6` | `3.32e-2` |
| 3000 | `7.37e-6` | `2.66e-8` | `3.63e-7` | `2.93e-8` | `3.24e-8` | `6.87e-7` | `3.51e-3` |
| 10000 | `6.46e-7` | `9.85e-9` | `1.51e-7` | `1.01e-8` | `1.04e-8` | `2.01e-7` | `3.43e-4` |

- **Validation & mini-halo caveats (`solution.md` Sec. 2 & Sec. 2.1, `results/bhl_halo_diagnostic.json`):**
  - Single-parameter blind validation matches `14/14` `PR`/`PR+halo` points to `0.74×–1.11×` and `4/4` `AK17_coll` (`conservative_sph`) points to `1.06×–1.25×`, while low-$z$-weighted `BHL` (`2.15×–2.33×`) and `BHL+halo` (`1.80×–7.18×`) are systematically weaker because `AK17 Eq. (44)` is injection-history-dependent ($f_{\rm eff}^{\rm eq}$ drops $35\times$ by $z=50$ while delayed high-$z$ photons boost `PR`), `w_pca` suppresses $z<200$, and static `BHL+halo` omits live IGM thermal back-reaction.
  - Recalibrating with flat-$f_{\rm eff}$ `ots_ck04` brings `BHL` to `0.92×–1.13×` (`PR`/`PR+halo` to `0.85×–1.07×`) and live-IGM `BHL+halo` to `0.86×–2.91×` at 6/7 masses (`6.10×` PCA / `0.69×` $\Delta\tau$ at $100\,M_\odot$).
  - For our self-consistent mini-halo bounds, global IGM back-reaction is `<0.6%`, $r_S/r_{B,\rm eff} = 12.9\text{–}211$, freezing halo growth below $z=100$ changes `SC_fid_drag` by `<0.12%`, and the `AK17+S_PCA` low-$z$ calibration systematic acts **conservatively** (`ots_ck04`, directly supported by multi-group ADAF soft-X-ray photoionization transport giving $f_{\rm eff}^{\rm Xray}(z) = 0.84 \to 0.42$ over $z = 1000 \to 30$, tightens disk+drag by `1.5×–3.7×` and coupled by `1.9×–3.7×`). Conversely, because CMB cooling expands $r_{B,\rm eff}$ into the $\alpha = 9/4$ mini-halo, inner-profile/mass variations ($\alpha = 2.0/1.5$, $0.5 M_h$) relax disk+drag bounds by `1.06×–3.24×`, and omitting mini-halos (`use_halo=False`) relaxes them by `1.37×–15.3×` (`1.56×–23.5×` coupled).

## Reproduction

Requires Python 3 with `numpy`, `scipy`, `matplotlib` (optional `numba` for ~10× speedup; exact pure-NumPy fallback built in). Runtime is ~40 min on 2 CPU cores (`<3 s` for figures).

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u solve_pr_feedback.py --workers 2
python3 make_figures.py
```

## Contents

- `solution.md`: Complete derivation, validation, mini-halo/calibration diagnostics, results, and convergence tables.
- `result.json`: Structured summary of the partial claim and verification.
- `solve_pr_feedback.py`: Standalone physics solver, calibration, self-consistent runs, convergence tests, and `BHL+halo` diagnostic suite.
- `make_figures.py`: Generates `figures/fig_calibration_and_bounds.png` and `figures/fig_thermal_feedback_and_disk.png`.
- `results/`: Machine-readable JSON/CSV tables (`summary_bounds.csv`, `calibration_and_blind_val.json`, `bhl_halo_diagnostic.json`, `self_consistent_results.json`, `self_consistent_profiles.json`, `self_consistent_profiles_drag.json`, `self_consistent_profiles_nohalo_drag.json`, `coupled_disk_transition.json`, `eddington_check.json`, `convergence_tables.json`, `limiting_cases.json`, `recombination_check.json`).
- `figures/`: Publication-quality diagnostic and bound figures.

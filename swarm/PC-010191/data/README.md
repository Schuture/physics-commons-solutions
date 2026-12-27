# Numerical records for PC-010191

All NPZ files are readable with `numpy.load` using its default `allow_pickle=False`. The coordinates in the GHD runs are $y=x/\ell$ and $\tau=2\lambda_Bt/\ell$. Except for the harmonic control, the spatial domain is one period.

## Tables and regeneration

* `review/liouville.csv` contains one row per potential and observation time. The cold trapped fraction, Gaussian trapped fraction and fraction turned **by time 1** are repeated across the times for each potential. `zero_mode` and `orbit_trapped` are the raw quadrature checks. `alpha9` and `R2` are descriptive log-bin fits on $[20,200]$ at positive times. They are especially sensitive to binning and near-zero samples at weak forcing. `rms80_160` refers to the total spectrum. The squared value equals `rms_trapped` squared plus `rms_rotating` squared plus `cross_term`. All three use the total zero mode for normalization.
* `review/ghd.csv` contains the period counts, spectral crossings, band statistics, solver settings and diagnostics at every time in the original and added GHD runs. `k3`, `k4` and `k5` are log-interpolated last crossings. A `nan` indicates that the crossing was not bracketed. A bracket does not guarantee resolution. The spatial and rapidity Nyquist diagnostics are included so that marginal tails can be identified. `mass_y` is $\int dy\,d\lambda\,\rho$ at the initial time. Multiply by `ell` to get `N_period`, or `N_box` for the nonperiodic potential. For the classical hard-rod rows, `c_or_d` denotes the rod length and `A_or_rod_density` is the density.
* `compute_summary.py --write` regenerates both tables, including the input-state and Fourier-transform consistency checks. The tables are derived outputs. The summary script never reads them to obtain a result.

## GHD profiles

`ll_main_AB.npz` stores several runs keyed by case name. Each file in `final_suite/` contains one original case. The file names and their numerical parameters are enumerated in `run_ghd.original_cases()`. Added cases are defined by `run_ghd.review_cases()` and stored individually in `review/`. Use `python3 run_ghd.py --list` or `python3 run_ghd.py --original --list` in the solution directory to inspect all inputs. Replaying an original case writes a new single-case NPZ. It does not modify the archives.

For a given time, e.g. 2, the common keys are

| Key | Meaning |
|---|---|
| `t2.0_rhat` | $\int dy\,\rho$, one sample per rapidity |
| `t2.0_k` | Nonnegative angular frequencies $2\pi j/(N_\lambda\Delta\lambda)$ |
| `t2.0_F` | $\Delta\lambda$ times the modulus of the unnormalized real FFT of `rhat` divided by $2\pi$ |
| `t2.0_meta` | Scalar diagnostics in the order given by `run_ghd.META` |
| `t2.0_rho` | Optional 2D archive snapshot, stored at single precision for display |

In `ll_main_AB.npz` prepend the case name and an underscore. The rapidity profiles and FFTs have double precision. The nominal $k_{-p}$ indices in `meta` are the last samples before interpolation. `nyq_l` tests the largest amplitude over the last $\max(4,N_\lambda/32)$ integrated rapidity modes normalized by $F(0)$. `nyq_y` tests the largest spatial FFT component over the last $\max(2,N_y/16)$ modes and all rapidities, relative to the largest spatial zero mode. Integer divisions are rounded down. `E_err` and `N_err` are relative drifts in total energy and integrated mass. `rho_min` is the minimum of the signed numerical density. `gn_y` and `gn_l` are root mean squares over the entire phase-space grid of the spectral derivatives of the signed density with respect to $y$ and $\lambda$, respectively.

## Collisionless and auxiliary calculations

* `review/collisionless.npz` comes from `collisionless.py`. `F` has axes (potential, resolution, orbit class, time, wavenumber). Orbit classes are oscillations then rotations. They are signed cosine transforms in unit-mass normalization. Add them **before** taking the modulus. `mixed` uses the same axes with time omitted and an orbit average in place of the advected distribution. `turn` has axes (potential, resolution). `V`, `tau`, `k`, `B`, `sigma`, `L` and `levels` give coordinates and integration parameters.
* `review/tg_control.npz` comes from `tg_control.py --run`. The keys start with the length and potential. `p` gives momentum nodes, `q` the normalized free-fermion probabilities, `N` the expected total occupation, and `h` the continuum Euler projection sampled at these nodes for $V_0=1$. The suffix `_low` indicates the smaller Fourier basis (zero-padded) or lower angular quadrature order.
* `review/paired_nls.npz` comes from `nls_control.py --run`. `nk` gives the normalized ensemble mean bare momentum profiles, with axes (width, coupling, time, momentum). `E` is the corresponding mean energy. The seed and grid parameters are included.
* `nls_paired_liouv.npz` supplies only the original mesh fits compared in §3.3. The original mixed benchmark file `nls_tgq.npz` and phase-average file `rho_inf_tg.npz` are retained as archival material. The revised comparisons use the newly generated records in `review/`.

The optional `--checkpoint-dir DIR` for `run_ghd.py` saves temporary restart data every 20 steps for the default settings (every 40 for the half-step run with an eight-step refresh interval). It resumes at a kernel-refresh boundary and removes a restart file once the new NPZ has been written. `nls_control.py --run --checkpoint-dir DIR` caches completed classical-field ensembles.

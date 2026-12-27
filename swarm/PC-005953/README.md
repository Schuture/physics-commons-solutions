# PC-005953 · When laser dressing biases a field-free MgO gap fit

**Status:** partial result

## Summary

In a four-band tight-binding semiconductor Bloch equation model of rocksalt MgO (direct gap $P_0 = 7.800$ eV at $\Gamma$, two one-dimensional momentum lines at $0^\circ$ and $45^\circ$), the sampled failure map and classification scores hold **only when the dephasing time is known exactly ($T_2 = 2.0$ fs)** with assumed harmonic-phase noise 0.10 rad ($\sigma_\Phi$). A failure means that the absolute error of a noiseless field-free two-color gap fit exceeds its local phase-only Fisher standard error $\sigma_{\rm ret}$ (which excludes dephasing, calibration, discretization, and model uncertainty).

### Sampled first failures (800–2000 nm, $0^\circ$ and $45^\circ$)

Extending the $45^\circ$ scan down to 0.004 a.u. yields mesh-dependent first failing samples:

- **0.257–0.771 V/Å** (`0.005–0.015 a.u.`) at **64 momenta and 128 steps per cycle** (both the extended posted fit and the uniform 0.010 eV trial grid `review`).
- **0.360–0.771 V/Å** (`0.007–0.015 a.u.`) at **256 momenta and 256 steps per cycle** (`fine`, uniform 0.010 eV trial grid), where the 0.257 V/Å failure at $45^\circ$, 1600 nm, 0.005 a.u. becomes a pass.
- **The first failing sample is not a sharp boundary:** passes can recur at higher fields (for example, at $0^\circ$ and 1030 nm, 0.009 and 0.012 a.u. fail while 0.015–0.021 a.u. pass in the posted fit and 0.018–0.021 a.u. pass on the uniform grids; at $45^\circ$ and 1300 nm on `review`, 0.008 a.u. fails, 0.009 passes, and 0.012 fails).
- At $45^\circ$ on the 64-momentum uniform grid, 1600 nm at 0.007 a.u. gives $+0.0293$ vs $0.0156$ eV (passing at 0.006 a.u.: $+0.0021$ vs $0.0068$ eV) and 1300 nm at 0.008 a.u. gives $+0.0293$ vs $0.0127$ eV (passing at 0.007 a.u.: $+0.0215$ vs $0.0261$ eV). Both failures and their next-lower passes persist across all six local momentum and time mesh checks (`data/convergence.csv`).

### Revised classification scores (selected off-resonant subset, $T_2 = 2.0$ fs exact)

On paired fits with $P_0/\hbar\omega \ge 5.5$, final conduction population $f_c < 0.25$, and no full-fit slip, the trajectory-averaged AC-Stark/Bloch–Siegert gap shift divided by the phase-only retrieval uncertainty ($\Xi_{\rm AS} = \Delta_{\rm AS}/\sigma_{\rm ret}$) gives:

| Scan | Selected $N$ | Full ROC-AUC (threshold) | Adiabatic-Stark ROC-AUC (threshold) |
|:---|---:|---:|---:|
| Original posted (reference) | 129 | 0.863 (0.800) | 0.977 (1.023) |
| Extended posted fit | 147 | **0.870** (0.800) | **0.978** (0.920) |
| Uniform 0.010 eV, 64 momenta / 128 steps (`review`) | 148 | **0.896** (0.739) | **0.989** (0.922) |
| Uniform 0.010 eV, 256 momenta / 256 steps (`fine`) | 148 | **0.906** (0.737) | **0.985** (0.952) |
| Uniform 0.020 eV, 256 momenta / 256 steps (`fine_20meV`) | 148 | **0.891** (0.738) | **0.994** (0.950) |

Because $\Xi_{\rm AS}$ and the failure rule share the factor $1/\sigma_{\rm ret}$ (and $1/\sigma_{\rm ret}$ alone yields full ROC-AUC 0.802 on `review` and 0.833 on `fine`), the ranking does not establish a unique physical threshold.

### Dressing-removed control and $T_2$ mismatch

At matched $T_2 = 2.0$ fs, the undressed control recovers the reference gap **by construction**: all 186 original paired settings have exact zero grid loss and zero phase residual (prior offsets up to 0.005545 eV came from quadratic interpolation of asymmetric neighbor losses). Holding undressed data at 2.0 fs and shifting only the template $T_2$ to 1.8 fs or 2.2 fs produces **49/186** and **41/186** undressed failures on the original paired set (**59/204** and **46/204** on the extended scan); at $0^\circ$, 1030 nm, 0.009 a.u., the undressed bias is $+0.0711 \pm 0.0252$ eV at 1.8 fs and $-0.0400 \pm 0.0202$ eV at 2.2 fs.

## Reproduction

Run from this folder:

```sh
bash reproduce.sh analysis
```

Both `data/phases_review.npz` and `data/phases_fine.npz` are archived in `data/`. If either archive is missing, `bash reproduce.sh analysis` compiles the C solvers and runs `run_revision.py` to generate the missing library before executing `analysis_revision.py`, `make_figures.py`, and `verify_revision.py`.

Additional targets:

- `bash reproduce.sh examples` — compiles both C solvers and runs the five orbital vs reduced-line cross-checks (`validate_solver.py --simulate`).
- `bash reproduce.sh revision` — regenerates the extended 45° scan, both phase libraries, solver comparisons, convergence tests, analysis tables, figures, and verification checks.
- `bash reproduce.sh original` / `bash reproduce.sh supplements` — regenerates the earlier suites and auxiliary studies described in §6.2 of `solution.md`.

## Key files

- `solution.md` — full writeup, derivations, tables, figures, and scope.
- `result.json` — structured summary of the revised conditional claim and sampled first failures.
- `reproduce.sh` — reproduction and verification entry point.
- `data/README.md` — schema and file inventory for all datasets in `data/`, including `data/phases_review.npz` and `data/phases_fine.npz`.
- `fig1_phase_diagram.png` – `fig4_multiband_kp_conv.png` — generated figures.

## What remains open

A quantitative boundary from experiments or first-principles 3D bulk calculations, calibrated inference with uncertain dephasing and macroscopic propagation, separation of laser dressing from depletion and population feedback, and retrieval of band dispersion or Berry curvature.

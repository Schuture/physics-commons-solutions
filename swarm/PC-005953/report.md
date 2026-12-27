# PC-005953 revision report

## Result and scope

The four-band MgO calculation tests recovery of an equilibrium direct gap of 7.8 eV from two-color harmonic phases. The retrieval fails at some fields below the old 45° scan limit. With $T_2$ known exactly at 2.0 fs and phase noise set to 0.10 rad, the first failing samples at 0° and 45° span 0.257–0.771 V/Å after the extension at the original propagation resolution. They span 0.360–0.771 V/Å at 256 momenta and 256 steps per cycle. Higher fields can pass again. These ranges describe discrete numerical samples.

The two reviewed 45° failures at 1600 nm, 0.007 a.u., and 1300 nm, 0.008 a.u., persist in all six local propagation checks. Each has a pass 0.001 a.u. lower. The earlier 1600 nm failure at 0.005 a.u. disappears on refining the momentum grid. At 800 nm the relative harmonic cuts can change the decision. Section 3 of `solution.md` shows the actual samples and flags unresolved fits.

Adding the lower fields to the posted fit changes the selected sample size from 129 to 147 and the full ROC area for the dimensionless Stark shift divided by phase uncertainty from 0.863 to 0.870. The adiabatic ROC area goes from 0.977 to 0.978. On the two uniform 0.010 eV gap grids, the full ROC areas are 0.896 and 0.906 at 64 and 256 momenta, respectively. Section 5 separates the effects of changing the sample, the gap search and the propagation resolution. The decision and the predictor share a precision factor.

In the matched undressed control, the observation is the zero-shift template. All 186 original paired cases have zero grid residual. With data kept at 2.0 fs, 49 of 186 fits fail using 1.8 fs templates and 41 of 186 using 2.2 fs templates. The uncertainty remains conditional on exact dephasing. The mismatch tests provide no distribution from which to infer a marginal uncertainty.

## Reproduction and verification

Run these commands in the revised solution folder.

```sh
bash reproduce.sh analysis
bash reproduce.sh examples
```

The first recomputes the tables, figures and checks from stored spectra (both `data/phases_review.npz` and `data/phases_fine.npz` are archived in `data/`, and `bash reproduce.sh analysis` also builds the C solvers and runs `run_revision.py` automatically if either archive is missing). The second builds both C solvers and regenerates the five orbital comparisons. `bash reproduce.sh revision` recalculates the new sweeps from the archived input settings. `bash reproduce.sh original` and `bash reproduce.sh supplements` regenerate the earlier suites separately. See `data/README.md` for array layouts and filtering rules. No external data download is needed.

The revised computation uses one CPU core. Tested tools were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, Bash, and GCC 11.4.0 with libm. A separate build reproduced both five-example JSON files byte for byte. A fresh run of the 64-momentum scan also reproduced all 646 arrays in the archived phase library exactly, including the metadata. The largest checked phase difference between the original and reduced solver is $7.24\times10^{-9}$ rad. `verify_revision.py` recomputes fits using complex phase differences, checks paired samples and dephasing counts, and uses rank sums to verify classification areas. In a clean copy with the generated tables and figures removed, the analysis regenerated identical files. Independent refits checked 1,226 fits on the original mesh and 1,232 across the two gap spacings on the finer mesh. The supplied format checker separately returned “format ok”.

## Sources consulted

* The supplied problem, posted issue, numbered review, original solution, solver sources, retrieval scripts and archived results.
* [Zhao et al., Floquet-engineering unveiled by high-harmonic generation](https://arxiv.org/html/2507.03791v2) for MgO, the reference gap and the experimental context.
* [Pillai, Manchon and Attaccalite](https://arxiv.org/abs/2611.00354) for prior Floquet–Bloch and tight-binding calculations.
* [Uzan-Narovlansky et al.](https://arxiv.org/abs/2309.13003) for the distinction between a driven conduction-band separation and the equilibrium gap targeted here.
* [Vampa et al., Physical Review Letters 115, 193603](https://doi.org/10.1103/PhysRevLett.115.193603) for two-color harmonic phase spectroscopy.

## What remains open

A quantitative boundary from measurements or first-principles bulk calculations remains open. The model uses one-dimensional momentum lines. The control changes population dynamics and feedback together. Attribution to dressing alone in experimental spectra would require independent constraints on dephasing and other model errors, a calibrated noise model and checks of bulk propagation and electronic structure.

# PC-002639 revision report

## Main result

The revised submission makes a conditional prediction for a rising triangular [001] field in polar orthorhombic HfO₂. The Fig. 6e penalty-included fit gives a half-step slope of 0.094879 eV MV/cm and a constant of 0.035596 eV. Half of that barrier enters the velocity exponent. The hypothesized two-step event already moves the wall by one cell, so its multiplier is one. The two rates are compared after this conversion. The main sweeps retain the same fitted constant at both offsets. I also tested the submitted proportional scaling of that constant as a separate sensitivity check.

At 300 K the lower rate crossings are 0.12764 and 0.23743 MV/cm for 0.14 and 0.26 meV/Å² offsets. With 60 nm thickness, 50 nm grains, 10⁸ m⁻¹ mobile wall density, 5 MV/cm amplitude and 1 kHz, the combined half-reversal fields are **0.16111 and 0.25041 MV/cm**. The median of the same 400 input draws is **0.30185 MV/cm**, with 5th and 95th percentiles **0.17506 and 0.58218 MV/cm**. This is a sensitivity range. The wall-only 95th percentile is 0.62217 MV/cm.

The corrected speed is below the MD speed at all 51 digitized Fig. 5c points. At the closest 300 K point to 0.45 MV/cm the pair is 135.54 versus 388.16 m/s. Matching that speed with the same prefactor and conversion would require a 0.1468 eV half-step barrier in place of the fitted 0.3100 eV. The empirical velocity fit and the transferred barrier are evaluated separately.

## Reproduction and checks

From inside the replacement folder, with Python 3.10 and the versions in `requirements.txt`, run the following commands.

```sh
python3 reproduce.py
python3 verify.py
```

The first command rebuilds all rate calculations, simulations of film switching, tables, figures and numerical checks. The second runs only the independent checks against the saved data. Add `--with-sos` to the first command to regenerate the three optional, dimensionless lattice controls as well. The numerical jobs run serially. The supplied platform command `python3 check.py submission` runs from the parent folder and checks file format only.

- `results_velocity.json` and `velocity_comparison.csv` separate coefficient, mapping and mesh changes. The historical 1.7% was the constant-only effect. The paired fit reduces the field by 15.5% before applying the half-cell conversion.
- `results_crossover.json` and `uncertainty_samples.csv` give the thickness, density and frequency tables and the individual seeded draws. On the original 300-node mesh the old and revised laws yield medians of 0.33930 and 0.30146 MV/cm. Retaining the proportional scaling of the constant with the corrected fit and factors gives 0.30229 MV/cm on that mesh.
- `verification.json` records an independent fit, the quadratic coefficients and discriminants, direct speed checks, positive-weight SI quadrature of 104 ramp cases, three fields per draw, and three 300-node calculations per draw including the scaling control. The largest absolute half-reversal residual across these ramp cases and draws is below 2.61 × 10⁻¹⁰ in extended area. This tests numerical consistency. The inputs include only the supplied figure dots and model assumptions. The independent verifier also checks the rounded nominal fields and speeds in the result summary.
- `solution.md` explains the two activation paths, the derivation of the equal-contribution density, the revised field sweep, and limits of the model. `issue.md` and `RESPONSE.md` are the revised issue text and the numbered review reply.

A clean rebuild from the supplied digitization and scripts reproduced the main outputs byte for byte. The three optional lattice controls were run separately with the supplied wrapper and likewise matched. The format checker returned `format ok` on both the replacement folder and the independently rebuilt copy.

## Sources and tools

The starting material was the supplied problem, issue, reviewer requests and original files, including the unchanged figure digitization. I compared the scope with [Physics Commons #7397](https://github.com/OpenRSI-Foundation/physics-commons/issues/7397), which uses a dimensionless kinetic Ising model.

- [Yang et al., Phys. Rev. X 15, 021042 (2025)](https://doi.org/10.1103/PhysRevX.15.021042) and [arXiv v3](https://arxiv.org/html/2403.09426v3) for coordination changes, the MD and barrier data in Figs. 5–6, and the velocity conversion in §II.8.
- [Fan, Zhu and Liu, Table 2](https://arxiv.org/html/2503.03433v1#S4.T2) for alternative wall energies. [Zhou and Rappe](https://arxiv.org/html/2404.15251v1) and [Zhu et al.](https://arxiv.org/html/2405.03558v2) for charged interfaces and candidate crossing paths.
- [Koduru and Gupta](https://arxiv.org/html/2506.06222v1) for the half-cylinder energy and screening model. The use of the compensated endpoint as a rate barrier is an additional assumption.
- [Microscopy of freestanding films](https://www.nature.com/articles/s41467-026-70593-y) and [bulk and electrode-stack pathway calculations](https://www.nature.com/articles/s41524-025-01633-2) for the scope of the prior results in the problem statement.

Source inspection used web and GitHub access, Poppler and Python. Numerical tools were NumPy, SciPy and Numba. Matplotlib generated both figures. Ruff checked the revised Python files. No new atomistic trajectories or experimental data enter the model.

## What remains open

Wall and birth rates still need to be measured or independently computed for the same material, microstructure and protocol. The proposed full-cell path, the offset and temperature transfers, and the effective mobile wall population have no independent calibration here. All seven 300 K speed measurements are at fields above the largest field among the red barrier dots. The fresh-rate assumption bypasses a higher internal saddle for the tabulated cases. A continuum wall density also leaves the distribution of wall-free grains unresolved. These limitations prevent assigning a measured capacitor's coercive field to a unique rearrangement from this calculation.

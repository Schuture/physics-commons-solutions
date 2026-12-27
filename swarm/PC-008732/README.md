# PC-008732 · Revised partial result

[Theorem 1 and Eq. (2.3)](solution.md) concern the **full right exterior** $r>r_s$ of a static eternal black hole in a perturbative clock model. The clock is at $r_c>r_s$. Its position is internal to the wedge. The linearized first law keeps the energy between the horizon and $\Gamma$ and the matter entropy is that of the entire wedge, including correlations. The horizon area belongs to that wedge calculation. The earlier area and entropy claim for radiation restricted to $r>r_c$ is withdrawn.

The separate stationary-point calculations assume island functionals. They do not derive a radiation entropy or a sufficient collection radius for an evaporating black hole. See [issue.md](issue.md) for the revised issue text, [result.json](result.json) for the claim and [RESPONSE.md](RESPONSE.md) for the reply.

The [analytic checks](CERTIFICATE.md) give short, independent counterexamples to the two substitutions in the earlier argument. They apply in the models specified there.

## Reproduce

Run from this folder with Python 3. The tested versions were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, SymPy 1.14.0 and mpmath 1.3.0.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 wedge_checks.py
python3 dilaton_reduction_check.py
python3 algebra_and_weyl_check.py
python3 finite_radius_qes.py
python3 verify_revision.py
```

All computations run locally and sequentially. The reduction script prints its symbolic checks to standard output. Three programs write JSON beside the source files. The last command reads the saved data and works on its own with just mpmath and the Python standard library. Run without Python's optimization flag so that the assertions in the generators remain enabled.

| File | Scope |
|---|---|
| [wedge_checks.py](wedge_checks.py) → [wedge_results.json](wedge_results.json) | §§2.1–2.2. Thermal interval and half-line weights, fixed-mass shell perturbations, and a finite example with equal marginals. Requires only mpmath beyond the standard library. |
| [dilaton_reduction_check.py](dilaton_reduction_check.py) | §§1–3. Spherical reduction, constraints, vacuum thermodynamics, radial smearing and clock estimate. |
| [algebra_and_weyl_check.py](algebra_and_weyl_check.py) → [algebra_weyl_results.json](algebra_weyl_results.json) | §§2–3. Matrix analogues of trace and entropy identities, flat-space Weyl variance and finite-register estimates. The matrices have no gravitational dynamics or spatial cut. |
| [finite_radius_qes.py](finite_radius_qes.py) → [qes_results.json](qes_results.json) | §4. Conditional extrema in JT, Schwarzschild interval and short-distance models, and an evaporating approximation. Root precision is separate from the physical errors of the models. |
| [verify_revision.py](verify_revision.py) | Independent checks of §§2 and 4. Integrates the finite interval by a primitive, solves the shell junctions outwards at fixed outer mass, checks the register entropy and solves two merger problems directly from entropy derivatives. |

Use natural logarithms. Small changes in floating-point residuals are possible across platforms.

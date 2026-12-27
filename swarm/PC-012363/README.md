# PC-012363 · Symmetric dual-gated electron gas

## Result

**Partial result.** Consider sharp walls with positive tension $\sigma$ separating two distinct fixed densities in a uniform neutralizing background, with $v(q)=2\pi\tanh(qd)/q$ in Hartree atomic units. The comparison tension is
$$\sigma_c=\frac{7\zeta(3)}{\pi^2}d^2(\Delta n)^2\simeq0.852557\,d^2(\Delta n)^2.$$
For $\sigma\ge\sigma_c$, macroscopic phase separation has strictly lower energy per area than every nontrivial periodic partition of finite perimeter with the same densities and fractions. For $0<\sigma<\sigma_c$, finite-period stripes improve on phase separation at any area fraction in $(0,1)$.

Separately, extrapolating the sign change of the relaxed **classical** vacancy minus interstitial energy in the triangular crystal gives a crossing near **$d/a=0.227$**, where $a$ is the bulk lattice spacing. The vacancy is cheaper immediately below this ratio and the interstitial immediately above. For $M=16,24,32,48$ the straight-line fits in $1/M^2$ give intercepts of 0.226899 at fixed spacing and 0.226893 at matched density. The $M=64$ results check the fits independently. Removing the uniform-background term from a finite cell still leaves a finite-size error. The small-$d/a$ ratios are numerical comparisons with no assumed asymptotic law.

Whether any liquid crystal minimizes the ground-state energy of the spin-½ system remains open, as does its translational and bond-orientational order. This includes the low-density reentrant edge. The wall tension of the microscopic system and the quantum defect energies have not been computed here.

## Reading the revision

- [Solution](solution.md) gives the wall argument in Section 2 and the approximate physical inputs in Sections 3 and 4.1. Section 4.2 defines both formation energies and gives the convergence study and small-$d/a$ check in Table 4.
- [Reviewer response](RESPONSE.md) addresses the two requests. [Result metadata](result.json) records the scope and principal numerical estimate.
- [Finite-cell data](data/defect_scaling.json) contain the raw sign brackets and relaxation diagnostics. The original small-cell data in [defect_crossover_and_c_rpa.json](data/defect_crossover_and_c_rpa.json) are retained for comparison.

## Reproduction

Run from the directory containing this README. The **quick check** needs only the Python 3 standard library. It reads the saved energies, tests the sign brackets and relaxation diagnostics, recomputes the fits and ratios, and compares the results with Table 4 and the metadata. It does not rerun minimization.

```sh
python3 verify_defects.py
```

For **fresh calculations**, the tested versions are Python 3.10, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0. Use one thread per numerical library. The scripts write to the `data/` directory beside them. To recompute Table 4 including the small-cell baseline, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 defect_scaling.py
python3 check_defect_crossover.py
python3 defect_modes.py
python3 verify_defects.py
```

For a shorter run, `python3 defect_scaling.py --part scaling` computes only the sign brackets, fits and $M=64$ check. Use `--part ratios` or `--part checks` for the other parts. The default runs all three.

| Output | Contents |
|---|---|
| [defect_scaling.json](data/defect_scaling.json) | Table 4B. F and D are `fixed` and `matched`. Each sample records both energies, residual forces and their energy difference. |
| [defect_ratios.json](data/defect_ratios.json) | Table 4C. Three interstitial starts per cell, selected energy, relaxed distances and comparison with the discarded pocket estimate. |
| [defect_checks.json](data/defect_checks.json) | Independent dense sum, finite differences, extended cutoffs, alternative starts and baseline comparison. |
| [defect_modes.json](data/defect_modes.json) | `defect_modes.py` uses the saved interstitial starts from `defect_ratios.json` to check representative Hessian eigenvalues and residuals. |
| [defect_crossover_and_c_rpa.json](data/defect_crossover_and_c_rpa.json) | Table 4A. `check_defect_crossover.py` also checks the large-$\lambda$ constant and compares the Yang et al. functional with harmonic crystal energies. |

To draw [Figure 1](data/defect_comparison.png) from the saved data, run `python3 plot_defects.py` with Matplotlib (tested with 3.10.8).

To regenerate the supporting data for Sections 2, 3 and 4.1, run

```sh
python3 microemulsion_exact.py
python3 phase_boundary_defects.py
python3 refine_boundary_and_defects.py
python3 verify_support.py
```

Each of the first three scripts writes a JSON file named after the script. The fourth checks the saved results against Tables 1–3 and recomputes the contrasts and tension scales. It can also run on its own using the Python standard library. The radial quadrature uses `radial_kernel.py`. The small neutral-cell energies in `refine_boundary_and_defects.py` are **before** the common background correction in Table 4A. The extrapolation uses only `defect_scaling.py`. In the auxiliary data, null denotes a missing or inapplicable value, including infinite gate distance or the macroscopic period limit where indicated.

### Conventions in the auxiliary files

- In `refine_boundary_and_defects.json`, `E_relaxed` uses a neutral background at each particle count and the neutral bulk chemical potential at fixed box size. For finite $d$, adding $\pi d n/M^2$ in units with $a=1$ gives the convention F of Section 4.2. The `cutoff_example_M8` entry deliberately compares two truncations. The `upper_inf` row omits the uniform Coulomb mode, with no finite-$d$ density jump or tension assigned.
- The `classical_defects` field in `phase_boundary_defects.json` is a separate unscreened diagnostic. Its `E_fixedA` subtracts $N$ times the bulk per-particle energy, without a chemical-potential correction. Its `E_fixedn` uses Coulomb scaling to restore the density. Neither field enters Table 4. At finite $d$ the matched cells in `defect_scaling.py` are rescaled and relaxed at the specified gate distance.

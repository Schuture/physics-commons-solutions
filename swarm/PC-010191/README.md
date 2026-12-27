# PC-010191: Rapidity structure in a trapped Lieb–Liniger gas

**Verdict:** Partial result.

This directory contains the numerical and analytical study for Physics Commons problem **PC-010191** (*Intermediate phase-space turbulence in a weakly trapped Lieb–Liniger gas*). See [solution.md](solution.md) for the complete derivation, tables, figures, and diagnostics, and [result.json](result.json) for the structured claim summary.

## Summary of findings

1. **Collisionless ($c=\infty$) trapping criterion is an orbit condition, not a spectral threshold.**
   For spatially uniform two-Gaussian initial fillings centred at $\pm \lambda_B$ in the cosine potential $U(x) = V_0\cos(2\pi x/\ell)$ ($\hbar = 2m = 1$, bare energy $\lambda^2$, rescaled time $\tau = 2\lambda_B t/\ell$), peak-centre trajectories launched at the trap minimum $y = \pm 1/2$ are trapped when $V_0 > \lambda_B^2/2$, so a positive fraction of uniform peak-centre launches is trapped above that threshold, with equality marginal (`solution.md` §3, `DERIVATIONS.md`). Finite width $\sigma_\lambda$ smooths this onset: for $\lambda_B = 1$ and $\sigma_\lambda = 0.1$, the trapped fractions at $V_0 = 0.4, 0.5, 0.6$ are $2.86\%$, $11.81\%$, and $24.16\%$, and the fractions turned by $\tau = 1$ are $1.61\%$, $9.53\%$, and $22.21\%$. Even at $c=\infty$, this orbit criterion does not produce a sharp spectral threshold: at $\tau = 2$, the high-wavenumber band RMS $B_{80:160}$ is larger at $V_0 = 0.45$ ($4.00\times 10^{-3}$) than at $V_0 = 0.55$ ($2.58\times 10^{-3}$) due to partial cancellation between trapped and rotating contributions.

2. **No separatrix threshold for broadband structure in diffusion-corrected GHD.**
   All finite-$c$ rapidity spectra describe numerical solutions of the diffusion-corrected GHD equation only, not an established regime of the interacting quantum gas (`solution.md` §§1, 4). No restriction of broadband rapidity structure to traps above the separatrix is supported: at $c = 0.2$, $\sigma_\lambda = 0.1$, and $\tau = 2$, the last normalized $10^{-4}$ amplitude crossing $k_{-4}$ is larger in the tested weaker traps:
   - $\ell = 20$ ($128\times 256$): $k_{-4} = 71.89, 70.79, 61.04, 53.11, 47.39, 40.55, 36.85, 37.69$ for $V_0 = 0.1, 0.3, 0.4, 0.5, 0.6, 0.9, 1.0, 2.0$ (with $23/36, 22/36$ modes $\ge 10^{-4}$ in $40\le k\le 80$ at $V_0 = 0.1, 0.3$ versus $0/36, 0/40$ at $V_0 = 1.0, 2.0$).
   - $\ell = 80$ ($192\times 384$): $k_{-4} = 119.14$ at $V_0 = 0.3$ ($35/36$ modes $\ge 10^{-4}$ in $40\le k\le 80$, $B_{40:80} = 5.33\times 10^{-3}$) versus $k_{-4} = 64.87$ at $V_0 = 1.0$ ($21/36$ modes, $B_{40:80} = 6.46\times 10^{-4}$).
   Ordering depends on observation time, trap period, and diagnostic choice (for example, at $\ell = 1600$ and $\tau = 1$, $k_{-4} = 77.25$ at $V_0 = 0.3$ on $192\times 384$ versus $149.76$ on $192\times 384$ and $149.63$ on $256\times 512$ at $V_0 = 0.6$).

3. **No fixed $k_\lambda^{-2}$ cusp law.**
   For the smooth Gaussian collisionless preparation, finite-time spatially projected profiles remain smooth (`DERIVATIONS.md`). At $c = \infty$, $V_0 = 1$, $\sigma_\lambda = 0.1$, nine-bin envelope slopes on $20 \le k \le 200$ flatten from $1.474$ ($\tau = 1$, $R^2 = 0.920$) to $0.423$ ($\tau = 10$, $R^2 = 0.356$, sensitive to binning). At finite $c$ ($c = 0.5$, $\ell = 80$, $\tau = 1$), eight-bin slopes depend strongly on the chosen window ($1.14, 2.26, 3.31$ on $[10,60], [15,80], [30,100]$).

4. **Finite-$c$ length scaling, particle counts per period, and width dependence (GHD equation only).**
   At $c = 0.5$, $V_0 = 1$, $\sigma_\lambda = 0.1$, the descriptive power-law fit $k_{-4} \propto \ell^{0.448\pm 0.018}$ ($R^2 = 0.9936$) at $\tau = 1$ over $\ell = 2, 5, 10, 20, 40, 80$ characterizes solutions of the GHD PDE only. The six trap periods hold only $N_{\rm period} = \ell\bar\rho = 0.126, 0.314, 0.628, 1.257, 2.513, 5.026$ particles on average (about $0.13$ to $5$ particles), far below the long-wavelength regime of many particles per trap period. Separate short GHD runs at $c = 0.2$, $\ell = 1600$ contain $113.87$ particles per period ($\ell/(2\pi) \approx 18.12$ mean spacings) and are excluded from the length fit (`solution.md` §5.3). These runs do not calibrate a heuristic shear-diffusion prefactor, derive a $V_0^{-1/4}$ scaling law, or establish a universal sink scale (`solution.md` §6.3). At $c = 0.5$, $V_0 = 1$, $\ell = 10$ and nearly fixed density ($\bar\rho = 0.0617$–$0.0629$, $0.617$–$0.629$ particles per period), widening the initial filling from $\sigma_\lambda = 0.1$ to $0.4$ lowers $k_{-4}(\tau = 0.5)$ from $65.32$ to $21.00$ and removes the early overshoot relative to $\tau = 1, 2, 3$ (`solution.md` §5.2).

5. **Controls and open questions.**
   Periodic free-fermion diagonalization (`tg_control.py`, $c = \infty$) quantifies finite-$\ell$ differences from collisionless Euler evolution (`solution.md` §7.1). Classical hard-rod GHD runs and paired weak-coupling classical-field NLS ensembles (`nls_control.py`, bare momentum rather than Bethe rapidity) provide auxiliary comparisons only (`solution.md` §7.2). Direct microscopic quantum dynamics at finite repulsion with large particle number per period, deviations from diffusion-corrected GHD, late diffusive times, and discontinuous zero-temperature initial edges remain open (`solution.md` §8).

## Directory contents

- `solution.md`: full analysis, equations, tables, and figures.
- `result.json`: structured summary of the claim, open questions, and verification.
- `DERIVATIONS.md`: analytic checks for the collisionless orbit criterion, Jacobi-elliptic quadrature, and finite-time smoothness.
- `report.md`: concise summary of findings, reproduction commands, and sources.
- `collisionless.py`, `verify_orbits.py`: exact pendulum-orbit quadrature and independent backward-RK4 / ODE verification at $c = \infty$.
- `ll_ghd_fast.py`, `ll_ghd_spectral.py`, `run_ghd.py`: TBA dressing, DDM diffusion operator, split-step spectral GHD solver, and case definitions.
- `tg_control.py`, `tg_quantum_exact.py`: periodic free-fermion tridiagonal diagonalization and split-step check.
- `nls_benchmark.py`, `nls_control.py`: paired classical-field NLS ensembles.
- `compute_summary.py`, `reproduce_checks.py`, `make_figures.py`: summary table generation, automated checks, and figure plotting.
- `data/`: saved simulation arrays, CSV tables (`data/review/liouville.csv`, `data/review/ghd.csv`), and format guide (`data/README.md`).
- `figures/`: `orbits.png`, `trap_spectra.png`, and `phase_space.png`.

## Verification and reproduction

Run from this directory with Python 3.10+, NumPy, SciPy (and Matplotlib to redraw figures):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reproduce_checks.py --rerun-sample
python3 compute_summary.py --write
python3 make_figures.py
```

Add `--rerun-orbits` to `reproduce_checks.py` to also recompute both resolutions of the collisionless orbit sweep and compare them against the saved arrays. See `solution.md` §9 and `data/README.md` for full replay commands.

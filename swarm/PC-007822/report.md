# PC-007822 revision report

## Result

The first review point required narrowing the finite-pulse claim. The bound on each model's deviation from its own linear response survives. The second point required applying the same qualification to the summary, conclusions, README, issue and machine-readable result. The new numerical examples check the condition on both sides of a chosen tolerance.

The exact counterexample uses independent-electron magnetic Bloch bands in a uniform prescribed drive. For ideal measurements outside the incident frequency support, a filled Landau block changes $C$ but gives zero extra complex signal. The proof is in Sections 1–2 of [the solution](solution.md).

For raw finite-pulse measurements the relevant quantity is $L_{12}$, the maximum over all recorded bins and pulses of the norm of the difference in the two windowed Landau current vectors. In general, different fillings approach different linear responses. For a fixed finite collection satisfying $L_{12}<\epsilon$, the worst-case errors relative to those responses can be made smaller in sum than $\epsilon-L_{12}$. Equations (3) and (8) then exhibit two distinct integers consistent with the same observation. Here $\epsilon$ is an absolute tolerance on complex current vectors, prior to computing derived observables.

For the four-cycle case at half the cyclotron frequency the continuous normalized Hann difference at $n=2$ is $217/(4290\pi\sqrt{10})$. The original symmetric Hann with 600 samples gives $0.00508842$ by RK4, or $0.00253997$ if the denominator is the sample count. At $q=1024$ the raw lattice distance is $0.00519217$ and its complex-vector error relative to the exact sampled linear difference is $0.00063992$. With ten cycles at $0.4$ times the cyclotron frequency and a continuous Hann the linear term is exactly zero for all orders $n\ge2$ by Fourier orthogonality. At $\lambda=10^{-8}$ the sum of periodic-potential errors is below $3.79\times10^{-6}$, so this scan gives ambiguity at $\epsilon=10^{-5}$.

The exact result and the two conditional results use the proofs in Sections 1–3. Section 4 compares the projected linear responses directly. The stack in Section 4.4 uses compatible cells with $a_0=2a_{32}$. The scalar shift in Section 5.3 was reduced from $1.5$ to $0.15$ to preserve a common insulating gap. The gap is at least $0.335$ by the bound on the perturbation. The two-band fit in Section 5.1 has relative error $1.26\times10^{-14}$ on its fitting grid and $1.53\times10^{-3}$ on the refined $36\times36$ grid with 480 samples.

## Reproduction

Use the files in the revised folder. Section 7 of [solution.md](solution.md) gives the one-thread commands for all simulations. The numerical environment used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Numba 0.61.2. The main checks are

* `python3 verify_pulse_windows.py` for the four-cycle example, window comparison and six-drive scans.
* `python3 verify_certificates.py` for exact frequency-index and rational-arithmetic checks, including a bound along the saved two-band path.
* `python3 verify_lattice_windows.py` for a direct two-filling comparison, dense-solver cross-check and discretization refinements.
* `python3 verify_periodic_windows.py` for the perturbed Landau pair, with oscillator-level, guiding-center and integration checks.
* `python3 verify_tables.py` for a read-only comparison of the tables and the numerical claims in `result.json` with the saved data.

A fresh copy reproduced `pulse_windows.json`, `certificates.json`, `lattice_windows.json`, `periodic_windows.json` and `window_convergence.svg` byte for byte. The separate table audit checked 365 numerical entries in ten tables, complex-vector norms, mesh changes and the example values in `result.json`. The platform task's format check only tests minimum document lengths and whether the JSON parses as an object. The mathematical proofs in [solution.md](solution.md) and the separate simulation and arithmetic checks are the evidence for the claims.

## Sources and tools

The starting materials were the supplied Physics Commons problem, posted issue, numbered review and original solution, code and data. The web sources consulted for context, methods and comparison were

* [Kohn, Phys. Rev. 123, 1242](https://journals.aps.org/pr/abstract/10.1103/PhysRev.123.1242) on cyclotron response and [Kaplan, Holder and Yan](https://arxiv.org/abs/2209.09531) on the nonlinear Hall current.
* [Fukui, Hatsugai and Suzuki](https://arxiv.org/abs/cond-mat/0503172) on discretized Chern numbers and [González et al.](https://arxiv.org/html/2612.36038v1) for the two-dimensional slices.
* [Neufeld et al.](https://arxiv.org/abs/2303.17300), [Parks and Moloney](https://journals.aps.org/prb/abstract/10.1103/1cw4-pzsd), [Sufyan and Neufeld](https://arxiv.org/html/2604.21121v2) and [Granados et al.](https://arxiv.org/abs/2610.28046) for related spectral methods and the scope of prior examples.
* [Titov, PC-005271](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/065f2a5978a3e4f91de2bf95cf13e93d7cbde537/pc-5271/proof.md) for the excluded time-domain protocol.

The calculations use the local Python scripts, linear algebra, FFTs, ODE integration and exact rational arithmetic. The math syntax was checked with [KaTeX 0.16.22](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js) in Node.js. No external spectra were used.

## Open questions

There is no general conclusion here for raw finite-pulse measurements with a resolvable linear contribution, for separately specified relative or phase noise, or for arbitrary lattice classes with bounded band count and bandwidth at fixed lattice spacing. The two-band fit loses precision on grid refinement. It does not settle the continuous-drive question for bounded lattices.

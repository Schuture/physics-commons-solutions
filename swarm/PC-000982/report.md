# PC-000982 revision report

## Main result

This partial result gives a conditional azimuthal phase response for slightly eccentric equatorial Kerr inspirals. It also calculates the incoming-phase-averaged action jump in a separate local model with constant background drift, linear detuning and affine resonant amplitudes.

1. The coefficient at order $\epsilon\eta^2$ in §4.1 contains the action-gradient and both phase-feedback terms. For one action the latter sum to minus twice the former. In the scalar example the corrected coefficient is −2.638938. The extrapolated errors against the Abel limit are $4.40\times10^{-7}$ for the scalar case and $3.64\times10^{-7}$ for the two-action case. A second fit holds the gradient fixed and varies the positive mass ratio. A two-harmonic integration tests the sum over harmonics. The quoted Kerr phase estimates are withdrawn. Section 4.4 and `range_certificate.py` exhibit two local models with identical flux profiles at the crossing but opposite drifts.
2. With $M=10^6 M_\odot$ and $\epsilon=10^{-5}$ the reference circular inspiral ends at $p_{\rm ISCO}+0.50$ after one year. Perturbed inspirals start at the same radius and run for that year, allowing their final radii to change. The 0.1 rad $(2,2)$ phase budget allows a **constant error in the second-order circular flux coefficient**, normalized to the **leading circular flux**, of about 10.2% and 0.74% for signed spins −0.9 and +0.9. The earlier 10.1% and 0.74% used slightly longer durations. The 19-site, $\ell_{\max}=10$ check gives 10.1942% and 0.73982%. These are linearized sensitivities. The separate WaSABI circular Kerr data give 10.1942% and 0.73981%. The magnitude of the second-order flux is not inferred.

## Supporting corrections

The phase check now integrates first variations at a fixed final radius and then converts them to a fixed elapsed time. This avoids dividing a neglected eccentricity remainder by the mass ratio. The geodesic routine rationalizes the positive-spin orbital root and checks the separatrix residual. The horizon-driven phase estimate is a partial calculation at fixed final frequency. The single-harmonic mismatch is only a diagnostic. Neither enters the one-year coefficient target.

## Reproduction

Run from the folder containing `solution.md` using Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. The numerical dependencies are listed in `requirements.txt`. The packaged data allow the main checks to run without regenerating radial modes or accessing the internet.

~~~bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_revision.py --ode
python3 verify_tables.py
python3 circular_targets.py
python3 circular_convergence.py
python3 wasabi_circular_check.py
python3 resonance_1pa.py
python3 range_certificate.py
~~~

The first command checks the saved data, recomputes the circular response and runs new phase-coupled integrations. The second checks the rounding of 165 numbers across the nine tables. The last checks the range ambiguity using rational arithmetic. The full rebuild sequence is at the end of `solution.md`. In particular `generate_sn_grid.py` computes the leading fluxes, `circular_convergence.py --rebuild` computes the nested mode sums, `two_timescale_1pa.py` compares fixed-time quadratures with a fixed-radius variational ODE, and `run_1pa_science.py` produces the main science tables and the resonance diagnostics.

After the numerical checks, `python3 verify_controls.py` runs four negative controls in memory. It checks that the tests reject a gradient-only drift, a grid-rounded duration, a physical flux perturbation used in place of a coefficient error, and a fixed-radius response used in place of a fixed-time response.

The leading grid can also reuse the circular terms from the cutoff study on matching sites. This option was used for the $a=+0.9$ grid. A direct calculation at the first site gave an identical row. The default rebuild solves the same circular equations again. The regression code checks both boundary sums and the energy and angular momentum balances at all 50 sites. It also isolates the feedback term proportional to $h c^*$ with both the action term and the other feedback term set to zero.

The computations use SciPy DOP853, bracketed root finding, cubic splines and numerical quadrature. The code also uses NumPy linear algebra and Fourier transforms. Ruff checked Python names and imports. KaTeX via pykatex 0.1.1 checked the TeX expressions in the Markdown files. Neither tool is needed for the science scripts. The supplied format checker inspects only the presence and basic format of the required files. The numerical checks are separate.

## Sources consulted

- The platform problem, prior issue, two review points and original submission establish scope, input data and numerical conventions.
- The stated prior results are [Isoyama et al. on adiabatic Kerr waveforms](https://arxiv.org/abs/2111.05288v3), the [LISA waveform review](https://arxiv.org/abs/2311.01300v3) and [Nishimura et al. on first-order Kerr perturbations](https://arxiv.org/abs/2611.05259v2).
- [Levati, Keeble and Cárdenas-Avendaño, Eq. (69) and Table 2](https://arxiv.org/html/2609.25392v2) supply the peak-to-trough convention and the three rows of flux ranges. The local derivation and numerical examples are in §4.
- The Schwarzschild comparison uses the supplied [WaSABI](https://doi.org/10.5281/zenodo.16358046) subset. Its [MIT license](https://github.com/BlackHolePerturbationToolkit/WaSABI/blob/main/LICENSE) is included. See [Burke et al.](https://arxiv.org/abs/2310.08927v2) for inspiral parameters and [Mathews et al.](https://arxiv.org/abs/2510.16113v2) for post-adiabatic spin conventions.
- The separate leading-flux test uses the [WaSABI Kerr data](https://github.com/BlackHolePerturbationToolkit/WaSABI/blob/44ac36f3c592f666c6d410851d33b7c1a05d0f08/InspiralModels/sf_data/1SF_Flux/Kerr_Circ/SMRfluxdata2025_36x36.data) and the coordinate and flux scalings of [0PAKerr.m](https://github.com/BlackHolePerturbationToolkit/WaSABI/blob/44ac36f3c592f666c6d410851d33b7c1a05d0f08/InspiralModels/0PAKerr.m). The parser in `wasabi_circular_check.py` accepts `--extract` with the original data file and checks its Git blob ID. The packaged `ref_data/wasabi_kerr_circular.json` contains the four central values per site converted to double precision. No network access is required to rerun the comparison.
- [Fujita and Hikida](https://arxiv.org/abs/0906.1420) give geodesic conventions. [Albertini et al.](https://arxiv.org/abs/2412.16077) discuss circular spinning test bodies. [Robson, Cornish and Liu](https://arxiv.org/abs/1803.01944) supply the illustrative LISA sensitivity model.
- The ancillary weak-field comparison uses the nonspinning post-Newtonian flux coefficients of Arun et al. for [energy](https://arxiv.org/abs/0711.0302) and [angular momentum](https://arxiv.org/abs/0908.3854). Its mixed-order eccentricity conversion is only a diagnostic.

## What remains open

The 1PA rates and frequency shifts must be supplied in a consistent choice of variables. This submission does not compute the necessary generic strong-field Kerr self-force inputs, evolve a spinning secondary on inclined eccentric orbits, match physical resonances and the transition to plunge, or test a multi-harmonic waveform against long-duration LISA data-analysis requirements. The circular grid and cutoff checks are sensitivity studies, with no bound on all numerical or modeling errors.

# PC-003710 revision report

## Main result

This is a partial construction and finite-time test. The scalar and adjoint factors have the source-site adjoint transformation law, and the holomorphic generator is gauge covariant on its nonsingular domain. Equilibration and correct stationary averages at real quark chemical potential $\mu a=0.30$ remain unestablished.

The historical condensate residuals in units of the combined quoted scales are +4.24 for the unkernelled run, +2.63 for `sc_codd`, and +6.03 for the smaller-step unkernelled control. These are descriptive ratios. The archived main chains cover 2.0 or 2.4 units of production time. In all eight, the last sixth has 9.47–24.47 times the mean unitarity norm of the first sixth. The `sc_poly` plaquettes of 0.38770 and 0.41596 caution against interpreting an average of two runs as evidence for equilibration.

An additional audit found missing imaginary components in the old HMC CSV. A rerun with the components saved reproduces all 90 shared records within $1.1\times10^{-10}$ in each field. On the same first 84 records and with the same 12 blocks, the full-complex condensate reference changes from $1.20320\pm0.00827$ to $1.21918\pm0.01091$. The corresponding three descriptive ratios become +1.99, +1.76 and +3.86. The revision keeps this estimator correction separate from the original arithmetic error.

The revised scalar RK2 draws a sign per link and noise component and reuses that sign for the final diagonal correction. The fixed-sign implementation remains available only through the explicit legacy mode. The matrix and scalar updates can be compared for the same diagonal factor and noise. A second check compares the optional even-odd force reduction to the full inverse. The C++ self-tests and HMC initialization now execute the required matrix evaluations even in builds with assertions disabled.

In the corrected `sc_poly` test, A starts from the last field of the replay. Its two successive 2.4-unit condensate estimates are 1.22069 and 1.16440. The unitarity norm rises from a first-sixth mean of 0.00100 to a last-sixth mean of 0.06820. A six-block scale of 0.01936 and a windowed autocorrelation scale of 0.02298 both exceed the independent-record scale of 0.00740. All are conditional on the finite time window. B uses a distinct hot initialization with 80 HMC trajectories for preparation only. Over the first 2.4 units after the cut the plaquettes are 0.40725 and 0.39218 for A and B, with condensates of 1.22069 and 1.30069. In B the next 2.4 units give a condensate of 1.23022. The full 4.8-unit condensates are 1.19255 and 1.26546, with six-block scales 0.01936 and 0.02247. B’s autocorrelation estimate reaches the lag cap. Neither run supports a stationary claim.

## Reproduction

Run the following commands in the submission folder.

```bash
python3 -B review_mu030.py --check
python3 -B review_extended.py --check
python3 -B archive_controls.py --check
bash build_and_reproduce.sh
```

The three Python checks use the standard library. The shortcut `bash build_and_reproduce.sh --data-only` runs these and the original-data summary. The shell script also checks the symbolic identities, compiles the solver and runs its regression tests using C++17, OpenBLAS with LAPACK, and SymPy. To regenerate the additional HMC and CL measurements, run `bash build_and_reproduce.sh --full` with a fresh output directory set by `KCL_OUTPUT_DIR` (default `replay`). The archived inputs remain unchanged. [The starting fields and simulation notes](data/revision/README.md) give the commands to repeat only the new CL runs. The optional figures can be regenerated with Matplotlib by running `python3 -B plot_mu030.py`.

All three numerical audits, the six symbolic test groups and the 42 C++ self-tests passed. Independent checks also reproduced the initial plaquettes from the two saved gauge fields and the signed comparisons from the original CSVs. The explicit legacy replay with seed 503 reproduces the first two archived `sc_poly` measurements in all columns at CSV precision.

The platform command `python3 check.py submission` checks format only. Its L0 output carries no scientific verdict.

## Inputs and tools

The problem statement, earlier issue, numbered review, submitted solution, code, logs and CSVs were the primary sources. The comparisons to [Mandl, Seiler and Sexty](https://arxiv.org/abs/2512.14153) and [Boguslavski, Hotzy and Müller](https://arxiv.org/abs/2610.37800) use the supplied problem record. No new literature search or priority conclusion is needed for the two review requests. Computations used Python, SymPy, Matplotlib, g++ and OpenBLAS/LAPACK on CPU.

## Remaining questions

The low-temperature interpretation needs a controlled crossover determination. More extensive simulations would be needed to separate initialization and discretization errors from autocorrelation, control phase reweighting, assess boundary contributions near determinant zeros and test for unwanted Schwinger–Dyson solutions. The studies do not demonstrate asymptotic improvement over unkernelled evolution.

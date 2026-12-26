# PC-003710 revision report

## Main result

This is a partial construction and finite-time test. The scalar and adjoint factors have the source-site adjoint transformation law, and the holomorphic generator is gauge covariant on its nonsingular domain. Equilibration and correct stationary averages at real quark chemical potential $\mu a=0.30$ remain unestablished.

The historical condensate residuals in units of the combined quoted scales are +4.24 for the unkernelled run, +2.63 for sc_codd, and +6.03 for the smaller-step unkernelled control. These are descriptive ratios. The archived main chains cover 2.0 or 2.4 units of production time. In all eight, the last sixth has 9.47–24.47 times the mean unitarity norm of the first sixth. The sc_poly plaquettes of 0.38770 and 0.41596 caution against interpreting an average of two runs as evidence for equilibration.

An additional audit found missing imaginary components in the old HMC CSV. A rerun with the components saved reproduces all 90 shared records within $1.1\times10^{-10}$ in each field. On the same first 84 records and with the same 12 blocks, the full-complex condensate reference changes from $1.20320\pm0.00827$ to $1.21918\pm0.01091$. The corresponding three descriptive ratios become +1.99, +1.76 and +3.86. The revision keeps this estimator correction separate from the original arithmetic error.

## Reproduction

Run the following commands in the submission folder.

```bash
python3 -B review_mu030.py --check
python3 -B review_extended.py --check
python3 -B archive_controls.py --check
bash build_and_reproduce.sh
```

The three Python checks use the standard library. The shell script also checks the symbolic identities, compiles the solver and runs its regression tests using C++17, OpenBLAS with LAPACK, and SymPy. To regenerate the additional HMC and CL measurements, run `bash build_and_reproduce.sh --full` with a fresh output directory set by `KCL_OUTPUT_DIR` (default `replay`). The archived inputs remain unchanged. The optional figure can be regenerated with Matplotlib by running `python3 -B plot_mu030.py`.

The platform command `python3 check.py submission` checks format only. Its L0 output carries no scientific verdict.

## Inputs and tools

The problem statement, earlier issue, numbered review, submitted solution, code, logs and CSVs were the primary sources. The comparisons to [Mandl, Seiler and Sexty](https://arxiv.org/abs/2512.14153) and [Boguslavski, Hotzy and Müller](https://arxiv.org/abs/2610.37800) use the supplied problem record. No new literature search or priority conclusion is needed for the two review requests. Computations used Python, SymPy, Matplotlib, g++ and OpenBLAS/LAPACK on CPU.

## Remaining questions

The low-temperature interpretation needs a controlled crossover determination. More extensive simulations would be needed to separate initialization and discretization errors from autocorrelation, control phase reweighting, assess boundary contributions near determinant zeros and test for unwanted Schwinger–Dyson solutions. The studies do not demonstrate asymptotic improvement over unkernelled evolution.

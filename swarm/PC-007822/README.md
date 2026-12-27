# PC-007822 · Chern number and higher harmonics

The proofs and assumptions are in [solution.md](solution.md). The revised platform text is in [issue.md](issue.md), the review reply in [RESPONSE.md](RESPONSE.md) and a machine-readable summary in [result.json](result.json).

## What the negative result covers

* **Ideal spectra.** Filled Landau levels carry Chern number and add only a linear current for a uniform field. For the magnetic Bloch class of Theorem 1, all complex amplitudes outside the input support coincide across different integers. For monochromatic nonresonant forced response this includes every order $n\ge2$.
* **Raw finite-pulse data.** Fix the pulses, observation windows, normalization and recorded bins. For a pair of fillings let $L_{12}$ be the maximum Euclidean norm of the difference between their two-component complex Landau currents in these bins. Corollary 1 and Theorem 2 exclude a decoder uniformly tolerant to absolute current errors $\epsilon$ **when $L_{12}<\epsilon$**. The extra perturbation or lattice error must fit inside $\epsilon-L_{12}$. Each model approaches its own linear response. Across the pair, the limiting raw distance is $L_{12}$, which can be nonzero.
* **Bounded lattice models.** The Harper–Hofstadter construction permits shrinking lattice spacing and unbounded band number and bandwidth. The examples in Section 5 leave full recovery for the bounded class open.

## Which difference goes to zero?

For the four-cycle pulse, the raw distance is the norm of the complex lattice difference between the two fillings. The error is the norm **after subtracting the predicted Landau difference from that vector**. Only the error in the prediction tends to zero in this example. Section 4.2 gives the values in current units.

![The distance between fillings follows a nonzero Landau limit, while the prediction error falls with the band count.](window_convergence.svg)

## Reproduce the finite-pulse check

Use Python 3.10 or newer with NumPy. In this folder run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 verify_pulse_windows.py
```

The script writes [pulse_windows.json](pulse_windows.json). It checks the four-cycle case against the analytic solution and scans two drive parameters for ten-cycle examples. The original symmetric Hann FFT uses the sum of weights. For $N_t=600$, the four-cycle difference at $n=2$ is $0.005088419$ with that convention and $0.002539969$ with denominator $N_t$. Both are linear signals. See Section 4.1 for the continuous limit, the separate integration error and a family with exactly zero projected linear signal.

For a direct lattice comparison, run `python3 verify_lattice_windows.py` with SciPy installed. It generates [lattice_windows.json](lattice_windows.json) for Section 4.2, including the raw complex vectors, their deviations from the corresponding linear vectors, and the mesh and time-step checks. Run `python3 plot_windows.py` to redraw the figure from the JSON.

For the continuum comparison of the two fillings with a periodic potential, run `python3 verify_periodic_windows.py` with SciPy. It produces [periodic_windows.json](periodic_windows.json) and checks the basis cutoff, guiding-center quadrature and integration tolerance in Section 4.5.

The standard-library command `python3 verify_certificates.py` checks the exact Fourier indices, the finite perturbation bound and the insulating path for the saved two-band fit. It produces [certificates.json](certificates.json).

## Other computations

Section 7 lists the full commands. Run `python3 verify_tables.py` to check the numerical tables against the JSON files and recompute the vector norms from the saved complex components. This read-only check uses the Python standard library. The simulation scripts write their corresponding JSON files in this folder. The original names containing `theorem3` refer to the examples in Section 5. The fit in `theorem3a_exact.json` concerns one discretization. The residual increases on refinement. Numerical checks are separate from the analytic proofs.

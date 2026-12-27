# PC-010191 revision report

## Main result

The revision gives a partial result on the proposed spectral diagnostic. For a spatially uniform preparation in a cosine trap, collisionless peak-centre trajectories with trapped initial conditions occupy a positive spatial measure when $2 V_0 > \lambda_B^2$. Equality puts only the launch at the minimum on the separatrix. A finite Gaussian width rounds this criterion. With $\lambda_B=1$ and $\sigma_\lambda=0.1$, the trapped fractions at $V_0=0.4,0.5,0.6$ are 2.86%, 11.81% and 24.16%. The orbit calculation distinguishes trapping from turning by a finite time and from a spectral threshold.

For the diffusion-corrected GHD equation at $c=0.2,\tau=2$, the last normalized $10^{-4}$ crossings for $V_0=0.3,1$ are 70.79 and 36.85 at $\ell=20$, and 119.35 and 66.43 at $\ell=80$ on the $128\times256$ grid. The finer $192\times384$ runs at $\ell=80$ give 119.14 and 64.87. Counting modes and measuring the RMS amplitude over a fixed band provide checks on the last crossing. The spectrum also depends on time and the initial widths. At $c=0.5,\ell=10,V_0=1$, increasing the filling width from 0.1 to 0.4 at nearly fixed density changes the crossing at $\tau=0.5$ from 65.32 to 21.00 and removes the early overshoot relative to later samples.

The length exponent $0.448\pm0.018$ describes six numerical GHD solutions at $\tau=1$. The periods have mean populations of only 0.126 to 5.026. Two additional short GHD runs at $c=0.2,\ell=1600$ have 113.87 particles per period. They are separate from the fit. At $V_0=0.6$ and $\tau=1$ the coarse-grid high-frequency tail is unresolved. The crossing moves from 141.84 to 149.76 and then 149.63 under two successive refinements. At the intermediate resolution, halving the time step while fixing the kernel update interval gives 149.75.

## Reproduction and checks

Run in the directory containing `solution.md`. The versions used here were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Matplotlib 3.10.8.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reproduce_checks.py --rerun-sample --rerun-orbits
python3 compute_summary.py --write
python3 make_figures.py
```

The first command after the thread settings checks the saved arrays, tables and model identities, replays a small GHD run and the collisionless sweep, and compares two numerical methods for each of the collisionless and free-fermion controls. Omitting both flags performs the shorter checks. Section 9 of `solution.md` gives commands for the full integrations. `data/README.md` describes the records. `DERIVATIONS.md` supplies the analytic checks for the orbit calculation and the smoothness statement.

The supplied `check.py` returned `format ok`. The separate numerical checks passed. They reproduced all 55 collisionless rows and 189 GHD rows, the two-resolution orbit sweep, and the saved profiles and spectra of the small GHD replay. The maximum absolute signed-amplitude difference from the independent backward calculation at $\tau=1$ was $1.23\times10^{-7}$ for $V_0=0.4,0.5,0.6$. The 64 by 128 GHD replay matched the archived profiles at all four positive sample times to machine precision.

## Sources and tools

* The supplied Physics Commons problem, issue, three review requests, original solution, programs and numerical archives provided the setup, the claims under review and the earlier time series.
* [Biagetti, Cecile and De Nardis, Three-stage thermalisation of a quasi-integrable system](https://arxiv.org/pdf/2307.05379) gives the classical hard-rod context.
* [Bastianello et al., Thermalisation of a trapped one-dimensional Bose gas via diffusion](https://arxiv.org/pdf/2007.04861) gives the forced diffusion equation used in the model.
* [Watson, Simmons and Kheruntsyan, Benchmarks of generalized hydrodynamics for 1D Bose gases](https://arxiv.org/abs/2208.06614) provides context on comparisons with microscopic and field descriptions.
* The NIST Digital Library of Mathematical Functions gives the [Jacobi addition formulas](https://dlmf.nist.gov/22.8), [derivatives](https://dlmf.nist.gov/22.13) and [pendulum applications](https://dlmf.nist.gov/22.19). SciPy supplies the elliptic functions, quadrature nodes and tridiagonal eigensolver. NumPy supplies the array algebra and Fourier transforms. Matplotlib draws the figures.

## Open questions

The presence of an intermediate range in the quantum Lieb–Liniger gas at finite repulsion, its dependence on peak widths and trap strength, and the deviation from diffusion-corrected GHD all remain open. The high-frequency measurements in this revision are finite-window diagnostics. The free-fermion comparison addresses the infinite-repulsion limit. The finite-time smoothness argument is confined to the collisionless equation with smooth Gaussian data. The runs do not establish the late diffusive regime or treat discontinuous zero-temperature edges.

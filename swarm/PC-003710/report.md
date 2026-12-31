# PC-003710 revision report

## Main result

This is a partial construction and finite-time test. The scalar and adjoint factors have the source-site adjoint transformation law, and the holomorphic generator is gauge covariant on its nonsingular domain. Equilibration, long-time stability, and correct stationary averages at real quark chemical potential $\mu a=0.30$ remain unestablished for all tested evolutions.

The historical condensate residuals in units of the combined quoted scales are +4.24 for the unkernelled run, +2.63 for `sc_codd, legacy` (old fixed-sign scalar RK2), and +6.03 for the smaller-step unkernelled control. These are descriptive ratios. The archived main chains cover 2.0 or 2.4 units of production time. In all eight, the last sixth has 9.47–24.47 times the mean unitarity norm of the first sixth. The archived `sc_poly, legacy` plaquettes of 0.38770 and 0.41596 caution against interpreting an average of two runs as evidence for equilibration.

An additional audit found missing imaginary components in the old HMC CSV. A rerun with the components saved reproduces all 90 shared records within $1.1\times10^{-10}$ in each field. On the same first 84 records and with the same 12 blocks, the full-complex condensate reference changes from $1.20320\pm0.00827$ to $1.21918\pm0.01091$. The corresponding three descriptive ratios become +1.99, +1.76 and +3.86. The revision keeps this estimator correction separate from the original arithmetic error.

The revised scalar RK2 draws an independent sign per link and noise component and reuses that sign for the final diagonal correction. The fixed-sign implementation remains available only through the explicit `rk2-legacy` mode. The matrix and scalar updates agree within $3.68\times10^{-16}$ for the same diagonal factor and noise stream. A second check compares the optional even-odd force reduction to the full inverse. The C++ self-tests and HMC initialization execute the required matrix evaluations even in builds with assertions disabled.

With the corrected scalar RK2 stepper, both `sc_poly` and `sc_codd` were evolved for 4.8 production units (after a 200-step cut) from two distinct SU(3) starting configurations, `data/revision/start_A.bin` ($P_0=0.41084$) and `data/revision/start_B.bin` ($P_0=0.38005$):

* For corrected `sc_poly`, A gives post-cut means $P=0.40963\pm0.00255$, $\bar\psi\psi=1.19255\pm0.01936$, $n_q=0.01784\pm0.00319$ (condensate falling $1.22069\to1.16440$ across 2.4-unit halves; mean $\mathcal N_U$ rising $0.00100\to0.06820$ across six windows); B gives $P=0.39837\pm0.00335$, $\bar\psi\psi=1.26546\pm0.02247$, $n_q=0.01360\pm0.00450$ (condensate falling $1.30069\to1.23022$; mean $\mathcal N_U$ rising $0.00126\to0.06633$; autocorrelation estimate reaches the lag cap of 30).
* For corrected `sc_codd`, A gives $P=0.40934\pm0.00198$, $\bar\psi\psi=1.22058\pm0.00565$, $n_q=0.01735\pm0.00575$ (mean $\mathcal N_U$ rising $0.00177\to0.07088$, max $0.09843$; $\tilde L_K\bar\psi\psi=+2.201\pm1.223$, rising from $+0.684$ to $+3.718$ between halves); B gives $P=0.39767\pm0.00280$, $\bar\psi\psi=1.23043\pm0.01956$, $n_q=0.01972\pm0.01117$ (mean $\mathcal N_U$ rising $0.00168\to0.17836$, max $0.26954$, max $N_{\rm kern}=46.47$; condensate falling $1.24824\to1.21261$; $\tilde L_K\bar\psi\psi=+5.108\pm2.383$, $\tilde L_K n_q=-2.209\pm1.001$).

Neither corrected scalar kernel establishes a stationary regime. Two matching corrected-sign zero-density controls on $4^4$ ($\mu=0$, $\varepsilon=0.002$, no cooling, 80 records over $T=1.6$ from `start_A.bin`, $\max\mathcal N_U < 10^{-28}$) give $P=0.4045\pm0.0014$, $\bar\psi\psi=1.2587\pm0.0038$, $\tilde L_K P=+0.0063\pm0.0119$ (`sc_poly`) and $P=0.4154\pm0.0012$, $\bar\psi\psi=1.1991\pm0.0065$, $\tilde L_K P=-0.0167\pm0.0104$ (`sc_codd`), illustrating slow autocorrelation modes even on compact $\mathrm{SU}(3)$.

## Reproduction

Run the following commands in the submission folder.

```bash
python3 -B review_mu030.py --check
python3 -B review_extended.py --check
python3 -B archive_controls.py --check
bash build_and_reproduce.sh
```

The three Python checks use the standard library and verify `data/revision/start_A.bin` and `data/revision/start_B.bin` directly against step zero of the corrected CL trajectories. The shortcut `bash build_and_reproduce.sh --data-only` runs these and the original-data summary. The shell script also checks the symbolic identities, compiles the solver and runs its 42 regression tests using C++17, OpenBLAS with LAPACK, and SymPy. To regenerate the additional HMC and corrected CL measurements (`sc_poly` and `sc_codd`), run `bash build_and_reproduce.sh --full` with a fresh output directory set by `KCL_OUTPUT_DIR` (default `replay`). The archived inputs remain unchanged. [The starting fields and simulation notes](data/revision/README.md) give the commands to repeat only the new CL runs. The optional figures (`history_mu030.png`, `history_corrected.png`, `history_corrected_sc_codd.png`) can be regenerated with Matplotlib by running `python3 -B plot_mu030.py`.

All three numerical audits, the six symbolic test groups and the 42 C++ self-tests passed. Independent checks also reproduced the initial plaquettes from the two saved gauge fields and the signed comparisons from the original CSVs. The explicit legacy replay with seed 503 reproduces the first two archived `sc_poly` measurements in all columns at CSV precision.

The platform command `python3 check.py submission` checks format only. Its L0 output carries no scientific verdict.

## Inputs and tools

The problem statement, earlier issue, numbered reviews, submitted solution, code, logs and CSVs were the primary sources. The comparisons to [Mandl, Seiler and Sexty](https://arxiv.org/abs/2512.14153) and [Boguslavski, Hotzy and Müller](https://arxiv.org/abs/2610.37800) use the supplied problem record. Computations used Python, SymPy, Matplotlib, g++ and OpenBLAS/LAPACK on CPU.

## Remaining questions

The low-temperature interpretation needs a controlled crossover determination. More extensive simulations would be needed to separate initialization and discretization errors from autocorrelation, control phase reweighting, assess boundary contributions near determinant zeros and test for unwanted Schwinger–Dyson solutions. The studies do not demonstrate asymptotic improvement over unkernelled evolution.

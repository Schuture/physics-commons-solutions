# PC-003683 revision report

## Main result

The result is partial. In the strict large-$N$ limit with only the $s$ cut, the regular boson singlet maximizes $g_B^2$ for one fixed singlet pole and $|\lambda|<1$. At $\lambda=\pm1/2$ the maximum is $16(4-s_B)(2+\sqrt{4-s_B})$. For a pole-free regular singlet and $0<\lambda<1$, the critical boson (dual massive fermion) and threshold limit give the sharp subthreshold endpoints. When crossed cuts are allowed, the proof applies to a parity-even regular singlet at $\lambda=\pm1/2$, with the Aharonov–Bohm term retained. The pole tests at $s_B=2$ and $\lambda=0.35,0.75$ give ratios $0.99407$ and $0.99771$ in basis $(12,6)$, with test-grid singlet excesses $1.34\times10^{-5}$ and $6.46\times10^{-5}$. This is finite-basis evidence only. The tests at $\lambda=0.20,0.25$ and at $0,0.05,0.10,0.12,0.15$ are inconclusive.

At $\lambda=0.20$, increasing the basis from $(8,4)$ to $(10,5)$ on the same sample changes the returned objective from $125.5460$ to $194.9963$. At $\lambda=0.25$, the corresponding change from $(10,5)$ to $(12,6)$ gives $124.9134$ and $160.0572$. The two larger runs returned `optimal_inaccurate` after 200 iterations, at $1.50856$ and $1.26054$ times the exact single-channel references. Refitting the larger bases with $m_{\max}=20$ gave $176.8856$ and $137.8478$, again with `optimal_inaccurate` status. The four larger fits violate singlet unitarity even after bounding the angular integration error at the offending waves. No counterexample or transition follows. See §5.3 of `solution.md` and Tables 8a–8c.

Section 2.2 distinguishes the zero-mode fixed term $\cos(\pi\nu)$ from the phases at nonzero angular momentum, consistent with the code. A separate correction to the Euclidean angle in the finite-$N$ adjoint diagnostic is explained in §4. The corrected zero-momentum limit is checked against the regular singlet continuation. This diagnostic does not enter the objectives. Rerunning Suites A–C and S1–S6 reproduced all originally saved numerical values and solver statuses. Only the measured runtime changed.

## Reproduction

Run the following checks on the stored data from the directory containing `solution.md`. The first uses only Python's standard library. The next two also use NumPy and mpmath.

```bash
python3 verify_waves.py
python3 review_checks.py --verify
python3 make_summary_table.py --check
```

The command `python3 review_checks.py --review-only` solves just the two requested cases without overwriting any data. To regenerate the data, use the versions in `requirements.txt` with Python 3.10.19. The optimizations use CVXPY and Clarabel, with NumPy and SciPy for numerical operations. The analytic identities are checked with mpmath.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 review_checks.py
python3 verify_exact_and_theorems.py
python3 bootstrap_cs.py
python3 supplemental_checks.py
python3 make_summary_table.py --check
```

Solver termination and last digits may vary with numerical libraries. The table comparison checks the displayed precision. The stored coefficients allow the four reported violations to be checked independently of solver reproducibility. A clean copy passed the coefficient replay for all nine fits, the interval checks for the four larger fits and the comparison of all 14 tables. The format checker does not assess the physics.

## Sources and scope

The problem statement, posted issue, submitted code and data, and both review requests set the scope. [Mehta et al., arXiv:2210.07272](https://arxiv.org/abs/2210.07272) give the identity and crossing conjectures. [Jain et al., arXiv:1404.6373](https://arxiv.org/abs/1404.6373) give the comparison amplitudes. [Paulos et al., arXiv:1708.06765](https://arxiv.org/abs/1708.06765) describe the higher-dimensional bootstrap. [Copetti, Córdova and Komatsu, arXiv:2408.13132](https://arxiv.org/abs/2408.13132) discuss related modified crossing in lower dimensions.

The general large-$N$ problem with crossed cuts and parity-odd regular terms, continuum optima outside the analytic sectors, and physical finite-level bounds remain open.

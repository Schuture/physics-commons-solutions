# PC-006921 · Off-shell spectral weights for black-hole absorption

**Partial result.** [Solution](solution.md) · [Static sign proof](PROOF.md) · [Issue text](issue.md) · [Review reply](RESPONSE.md) · [Claim and limitations](result.json) · [Revision report](report.md)

## What is established

For $\mathcal T=\omega^{2\ell}\chi$, let $f=\nu'$ be a fixed signed density with one-sided Taylor expansions and an analytic outer contribution. Write $[g]=g(0^+)-g(0^-)$. In $\operatorname{Re}\chi$ the coefficients of $\log\omega$ and $\omega\log\omega$ are $-[\nu']$ and $-[\nu'']$, respectively, with a fixed reference scale in the log. Thus for $\ell=|s|$ the $\epsilon^{2|s|+1}\log\epsilon$ term vanishes iff $[\nu'']=0$. Both this term and $\epsilon^{2|s|}\log\epsilon$ vanish iff $[\nu']=[\nu'']=0$. For joint analytic dependence on $y,\omega$ the second coefficient becomes $-[\partial_y f+\partial_\omega f]$ at zero. Freezing both integer-spin weights at $c_s\omega$ on $[0,\Lambda]$ gives $-2c_s$ for that coefficient.

[Vidal, Dantas, Sturani & Menezes, arXiv:2410.23384](https://arxiv.org/abs/2410.23384) already give the Schwarzschild quadrupole sum rule and positivity tension in Sec. 4, Eq. (4.7) / (52). The extension here treats both channels for $s=0,\pm1,\pm2$, heavy states and the sign of the net absorption when there is emission below threshold. For these integer spins, nonnegative fixed weights supported on $\mu^2\ge M^2$ with nonzero leading absorption give a positive or positively divergent unsubtracted static moment. If lower masses are allowed, positive net absorption on $0<x<M/2$ with a nonnegative heavy tail suffices in Schwarzschild and Kerr $m=0$. Leading matching alone is weaker.

For either sign of Kerr $m\ne0$ this argument is conditional on the paired spectrum. The sampled Kerr sums and Schwarzschild greybody moments do not settle that sign globally or establish the upper-half-plane behavior of the matched response. The positive half-integer example in Sec. 3.4 assumes crossing sign $-1$ and only matches the leading Schwarzschild threshold constant.

## Checks

The numerical runs used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, mpmath 1.3.0 and SymPy 1.14.0. These package versions are listed in [requirements.txt](requirements.txt). Run from this folder. Numerical output is written next to the scripts.

For a quick check of the saved data, run `python3 verify_results.py`. It needs only the standard library. It recomputes the mode sums, the Schwarzschild Simpson integrals and the comparison with an analytically integrated unit-transmission term. The very small flux residuals in the data were computed before rounding the individual factors. Reproducing these residuals requires the wave solvers.

To check the analytic work and regenerate all three data files, run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_integrals_sympy.py
python3 verify_modes_sympy.py
python3 verify_pc006921.py
python3 verify_ode.py
python3 verify_results.py
```

The first script checks the local expansion, the four principal values by direct quadrature and the static identities. The second checks mode pairing, low-frequency coefficients and radial recurrences. See Secs. 4 and 6 of `solution.md` for normalizations, sampling and limitations.

| Data file | Contents | Command to regenerate just this file |
|---|---|---|
| [results.json](results.json) | MST flux benchmarks, low-frequency samples, Schwarzschild RW transmissions and quadratures | `python3 verify_pc006921.py --parts123` |
| [results_part4_5.json](results_part4_5.json) | Both members of every Kerr pair, cutoff and precision comparisons, spectral examples | `python3 run_part4_5.py` |
| [results_ode.json](results_ode.json) | Direct Teukolsky comparisons for 72 Kerr factors and independent Schwarzschild quadratures at $E=2$ | `python3 verify_ode.py` after creating the preceding file |

The claim is recorded in [result.json](result.json). The original `check_kerr_page.py` is retained as an exploratory calculation. It prints trial expressions with different normalizations. For the frequency convention here the identity is $(\omega-m\Omega_H)/\kappa_H=((1+\kappa)\epsilon-m\chi)/\kappa$, with $\kappa_H=\kappa/[R_S(1+\kappa)]$. The checks used in the solution are in `verify_modes_sympy.py`.

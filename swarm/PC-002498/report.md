# PC-002498 revision report

## Result

The revised claim is a partial numerical test of the right-angle relation at the symplectic transition. It uses the same 118,595 accepted open SU(2) squares at $E=1$, $W=5.952$ and $L=24$ through 256. On the 13 nonzero grid points between $q=-0.50$ and $0.60$, fits of the log ratio with a free $b/L$ term do not resolve a persistent deviation at the two-standard-error level.

At $q=0.50$ the fitted $\Delta_q^c-2\Delta_q^e$ is $-0.00263\pm0.01674$ for $Z_q=L^{2q}\langle\rho^q\rangle$ and $-0.02267\pm0.01565$ for $Y_q=Z_q/Z_1^q$. The $Z$ standard error is 8.1% of the fitted wedge scale. Both errors are conditional on the chosen correction. The original percent-level exclusion has been withdrawn.

The linear estimate after normalization is already $-0.01265\pm0.00437$ through $L=64$. Extending the fit to 256 changes that estimate by $-0.00102\pm0.00248$, allowing for the overlap. The scaled corner mean has an effective linear exponent of $+0.03586\pm0.00921$ on all sizes. Section 4 of `solution.md` shows how the first moments enter, and why a fit of the paired difference differs slightly from subtraction of separately weighted fits. The evidence is consistent with finite-size drift. Its physical and sampling contributions are uncertain.

## Reproduction and checks

From the directory containing `solution.md` run

```sh
sh reproduce.sh
python3 plot_comparison.py
```

The first command rebuilds the tables and runs `verify_fits.py`. The second regenerates the plot. `data/estimator_comparison.csv` compares both estimators and both fit models for 28 archived moments at five upper cutoffs. The independent check reads the block sums directly, projects the constant and any $1/L$ term out of the regression and checks all 140 rows and the paired errors. A fresh rebuild with only archived inputs, scripts and documentation reproduced the numerical output and plot byte for byte. The 10,000-draw bootstrap with refitted weights gives full-range corrected standard deviations 0.01731 and 0.01597 for $Z$ and $Y$. The solver's dense tests agree within $10^{-12}$ on energy and site density. We replayed the first block of each critical square shard and all five blocks with exclusions. The accepted counts and all 14,784 moment entries in those 22 blocks matched at the recorded precision. The results are in `data/solver_validation.txt` and the commands in `README.md`. These are spot checks using archived seeds. They add no independent samples.

The analysis used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. The plot used Matplotlib 3.10.8. The optional simulation checks used GCC 11.4.0, OpenBLAS and LAPACK on one CPU thread. The mathematical expressions were checked with [KaTeX 0.16.22](https://www.npmjs.com/package/katex/v/0.16.22). The platform checker tests file format only.

## Sources

The inputs were the Physics Commons problem, posted issue, three review requests, original codes and archived block sums. The critical parameters follow [Asada, Slevin and Ohtsuki](https://arxiv.org/pdf/cond-mat/0204544). The moment definitions and wedge comparison follow [Obuse et al.](https://arxiv.org/pdf/cond-mat/0609161). [Karcher et al.](https://arxiv.org/pdf/2107.06414#page=74) discuss the uncertainty away from $q=0$. The related [surface-to-strip analysis](https://arxiv.org/abs/2306.09455) and [bulk bootstrap analysis](https://arxiv.org/abs/2306.07340) address distinct questions.

## Open issues

The data leave the correction law, smaller deviations and the rest of the pre-cutoff range unresolved. Resampling measures variability within the recorded ensemble and does not control unobserved rare events. The test covers one model, a right angle and the specified grid of moments.

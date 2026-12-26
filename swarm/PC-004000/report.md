# PC-004000 revision report

## Main result

The answer remains partial. In the equal-weight two-branch loss test with $r=10.4$ and amplitudes $\pm0.6$ in the squeezed frame, $E_{\mathcal N}$ falls from 0.90576683 to 0.003827675762 at intensity loss $10^{-6}$. Analytic bounds resolve the residuals at 1% and 5% as approximately $3.84806\times10^{-7}$ and $7.69612\times10^{-8}$. The old grid missed negative spectral weight. Matching the quadrature contrast at $10^{-6}$ loss to a pure state would give $E_{\mathcal N}=0.0517061$, a substantial overestimate. The two joint measurement tests fail to detect the small residuals.

A separate calculation varies squeezing at fixed lab amplitude $b=47.32157648g$. Using the mixed state gives approximate thresholds at 1% and 5% loss of $2.11\times10^{-4}$ and $4.7178\times10^{-4}$ a.u. for log-negativity 0.10, and $1.3537\times10^{-3}$ and $2.2406\times10^{-3}$ a.u. for displaced-parity CHSH 2.05. The associated 800 nm working volumes in units of $\lambda^3$ are $2.33\times10^{-6}$ and $4.66\times10^{-7}$, and $5.66\times10^{-8}$ and $2.06\times10^{-8}$, respectively. The numerical brackets and working parameters are in Section 3.5 of [solution.md](solution.md). [bounds.md](bounds.md) includes the analytic 50% loss argument.

The retained-idler proposal gives conditional CHSH 2.6243 with the stated transfer and readout assumptions. Dephasing that same output gives 1.3123 with fixed analyzers and 1.8558 with separately optimized analyzers. The previous 1.9685 control used different settings. All previous numerical rows for the two-mode and 1D models were reproduced.

## Reproduction and checks

From the submission folder, use Python with NumPy and SciPy. A run requires no external data. The numerical scripts are sequential.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 dati_squeezed_loss.py
python3 plot_loss.py
python3 tdse_single_mode.py
python3 tmsv_biphoton_protocol.py
python3 verify_revision.py
```

The first script recalculates the high-squeezing convergence study and the threshold subdivisions. The second renders the SVG from that data. The last script independently evaluates the Gaussian intervals at 60-digit precision, constructs the oscillator matrix by a triangular factorization, checks matrix reconstruction residuals, replays the coupling exclusions and substitutes the reported working settings. It checks all 40 fixed-separation rows, 863 regions for the four original coupling comparisons and 3,867 regions for the revised thresholds. It also checks matter probabilities, the chosen biphoton analyzer settings, the correlation matrices and the numerical summary. Starting with an empty data directory, a one-thread rerun regenerated the four data JSON files and the SVG byte for byte. The independent verifier passed. The supplied format checker returned "format ok" and tests only file structure. The replacement post and comment are [issue.md](issue.md) and [RESPONSE.md](RESPONSE.md).

## Sources and tools

* The supplied problem statement, issue, reviews, original text, programs and data define the models and numerical targets.
* The [Roadmap on Attosecond Science](https://arxiv.org/pdf/2604.15085#page=164), Section 35, Challenge 3, states the distinction between tomography and light–matter state preparation.
* [Rivera-Dean et al., Microscopic analysis of above-threshold ionization driven by squeezed light](https://arxiv.org/html/2508.01621v2), Fig. 6, gives the lossless entropy comparison.
* [Li et al., Quantum tomography of bright squeezed vacuum via strong-field ionization](https://arxiv.org/html/2610.16077v1) gives the Xe reference experiment, mean BSV intensity and macroscopic-field interpretation.
* [Rivera-Dean et al., Erasing photons from bright squeezed vacuum light via above-threshold ionization](https://arxiv.org/html/2605.31160v1), Sec. III.4, describes the optical-output Bell test after ATI heralding.
* Computations used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and the standard-library Decimal module. The analytic bounds and the verification procedure are detailed in the accompanying files.
* Text and equation checks used MarkdownIt, [KaTeX 0.16.22](https://registry.npmjs.org/katex/-/katex-0.16.22.tgz) and a local browser preview with Playwright and Chromium. These are optional for reading and play no role in the numerical results.

## Open issues

The displacement calibration is an idealization. The threshold bracket widths quantify numerical resolution at that calibration. The 1D calculations have finite box and photon cutoffs, and the filters depend on the matter wave packets. Realistic multimode, Coulomb and spin dynamics, species-specific transfer, the implementation of a setting-independent coincidence filter and a loophole-free test remain open. No demonstration of loss-robust free-space strong-field entanglement is claimed.

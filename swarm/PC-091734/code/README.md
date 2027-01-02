# Reproducing the checks

All physics and tree checks here are **numerical**, including the multiple-precision checks. The inequalities in the proofs are analytic. The three Lean files are described in [the Lean README](../lean/README.md). Run these commands from the run root with the supplied Python 3.12 environment. The numerical scripts use NumPy, SciPy and mpmath. No installation is needed.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
./files/python files/review/diagnostics.py
./files/python submission/code/audit.py
./files/python submission/code/gauss.py
./files/python submission/code/blocks.py
./files/python submission/code/chain.py
./files/python submission/code/sweep.py
./files/python submission/code/cells.py
./files/python submission/code/noise.py
./files/python submission/code/recycle.py
./files/python submission/code/heat.py
./files/python submission/code/confidence.py
./files/python submission/code/adiabatic.py
./files/python submission/code/fermi.py
```

The first command after the export is a rerun of the supplied diagnostic. The remaining programs are independent implementations. Last digits vary with BLAS. Representative results follow.

|Program|What was checked|Observed|
|---|---|---|
|original diagnostics|Dyadic tree, Gaussian ODE, reflections|largest of four tree residuals 1.02e-15 or smaller, signal-only mass 0.02802063, reflection error below 1.17e-13|
|audit|Explicit matrices on refined trees, zero-null history, further frequencies and a second tree, Fourier normalization and stopped likelihood|worst absolute residual below 2.1e-15, zero-null masses 0.028020630 and 0.0032866474, integral 6.283185307179585, S3 residual below 7e-16|
|gauss|35-digit Taylor integration on the real line truncated to [-9,9] and exact plane reflections|scaled phase ratios 1.0092902992, 1.0022632122, 1.0008104471 and 0.9943599030, 0.9985684466, 0.9994830926. At detuning +20, leakages about 5.77e-20 and 3.14e-19, below the double-precision integration floor. Reflection residual below 3e-34.|
|blocks|Stopped suffix inequality, decomposition and final displacement for eight different trees|72 displacement exits, 443 budget exits, 512 terminal exits. Worst residual 6.70e-16.|
|chain|Static paired levels, including a short direct integration in the control frame and longer Floquet evolution|105 long trials through 37 labels. Smallest full transfer probability above 0.0077 and worst norm residual below 1.24e-8.|
|sweep|Full swept Hamiltonian, averaged chain and projected evolution. Then a sampled S2 implementation using FFT integrals and exact cell rotations for the averaged signs.|At M=18, N=3 the full probabilities were 0.010751, 0.218583, 0.008990, 0.087444. Cell probabilities for P=128,512,2048 with K=2πP were 0.0013897, 0.0018425, 0.0026970. A second offset for P=512 gave 0.0016334.|
|cells|Appendix B single-label reduction with real coordinates vs. direct complex rotations. First and second elimination of time-dependent harmonics, using a separated rational offset in the latter check.|Largest trajectory difference below 2.6e-13 in four tests through 8,638 cells. For g=0.040, 0.020, 0.010, 0.005, reducing g by half reduced the first-order error by a factor near four and the second-order error by a factor near eight.|
|noise|Spin partial trace vs. mixture of two opposite rotations, resolvent identity, forward and backward integrations at five rates and excitation truncation.|Largest spin-channel residual 2.73e-15 or less, largest resolvent residual below 6.6e-15, integrated identity residuals below 2.1e-13, compression difference 8.14e-5 vs. integrated 1.53e-4.|
|recycle|Retained and auxiliary levels of the detuned pulse, reality after the frame change, relative size of the transfer and order of noise leakage.|Scaled slow transfer between 1.0005 and 1.011 in four examples. Single-jump s-to-t amplitude below 2e-18. Halving the null jump intensity reduced the final t probability by factors 3.9663, 3.9831 and 3.9915.|
|heat|Conditional Gaussian score by finite differences, and integrated entropy increase vs. log differential and symmetric logarithmic derivative metrics on a noncommuting example with a classical record.|At 104 Hermite nodes twice the entropy change and the integrated log metric agreed to 2.4e-16, both 0.0130831857456. The smaller metric was 0.0125320541009. Finite-difference residuals below 2.1e-11.|
|confidence|Exact prefix and suffix expansion from Appendix G, consecutive segments with sampled complex amplitudes on the radius-eight circle, and the full-reset classical divergence chain rule.|15,336 small-cost cases at three frequencies. Expansion residual below 1.8e-15, largest ratio of remainder norm to charge sum below 0.333, KL chain residual below 5.6e-16.|
|adiabatic|High-confidence spin chirp. Two exact frames, six frequencies/amplitudes/phases, three speeds and three Fourier truncations for a spectral check.|Smallest sampled gap divided by the detuning scale above 0.56. Maximum failure probabilities 0.04618, 0.001129, 1.9243e-6 at speeds 0.05, 0.025 and 0.0125. Failure amplitude moduli in the two frames agreed within 1.2e-10.|
|fermi|Exterior algebra on six modes. Commutation, degree cutoff under two jumps, retained-state derivative after auxiliary trace, and pulse transfer coefficient.|Largest commutator norm below 1.9e-16. Difference between full and truncated states below 1e-12. Sign-averaged derivative by finite differences below 3.3e-11. Halving the second angle reduced errors by factors 3.9950, 3.9983, 3.9994. Scaled transfer between 1.0012 and 1.0055.|

The finite examples use illustrative speeds and strengths. They do not certify a uniform success probability. The Gaussian comparison uses the exact diagonal phase, since its asymptotic formula in the supplied proof is only a scale estimate.

## Bibliographic cross-checks

The following commands issue read-only GET requests for public catalogue metadata. They use fixed short queries and send no local file contents. The listing parser uses the standard HTML parser and populates a local cache. A subsequent rerun of the original script can use that cache.

```bash
mkdir -p .tmp/lit
./files/python submission/code/listings.py
./files/python files/review/screen.py --from-dir .tmp/lit
./files/python submission/code/catalogues.py
./files/python submission/code/hexagon.py
```

The live listing and cached reruns agreed, including 239 broad title matches. The expanded screen added seven. The two monthly quant-ph fingerprints from the independent parser were

```text
11 2227 e10d580d2bf580df5033c8cc3e166e2dbc91d3b29baa76499b88c3bb5430bc89
12 2776 acc23749f91fa9eec553d0ffe06017fb2831e52845f2546ed1fb19ed6ab85bf9
```

Live listings and service availability can change. See the report for manual paper checks, GitHub code queries and search limitations.

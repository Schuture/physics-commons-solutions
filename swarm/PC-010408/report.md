# PC-010408 revision report

## Main result

Review item 1 is addressed by a finite-parameter argument. Theorem 1 in `solution.md` retains uniqueness of the special Gelfand–Tsetlin Hamiltonian among Hermitian 2-local partners for qubits with $n\ge81543253623723888189046716461210896107110400$. The order of choices is fixed $\beta_0,\beta_3>0$, followed by successively sufficiently large $\beta_4,\ldots,\beta_{n-1},\alpha,M$. The thresholds for the parameters are existential.

Equation (1) bounds the moment errors by $14(tr)^{p-3}\|V\|_F^2\|R\|$ for $p=1,2$, with $r$ one third of the unscaled spectral gap and $\|R\|\le tr/2$. Each remainder contains two factors of the off-block perturbation $V$. Steps 2 and 5b divide by the actual squared sizes of the unwanted terms, so they also exclude arbitrarily small nonzero terms. Step 4 uses a second moment at three weights followed by two first moments. Its inequality (14) forces the anisotropic terms to vanish. Step 5c then identifies the finite Hamiltonian by induction.

Independently, Theorem 2 and Corollary 2.1 give generic rank $9\binom n2$ and finitely many Hermitian orbits for each $n\ge8$. The unrestricted star classification in the auxiliary Proposition 4(a) has been withdrawn. The four-cycle in 4(b) contradicts it. The revised bound on qubit support is proved separately.

## Reproduction

In the revised folder, use Python 3.10 with NumPy, SciPy, SymPy and mpmath as listed in `requirements.txt`. The following commands run serially and regenerate the three JSON files beside their scripts.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 cert_finite_scales.py
python3 cert_n8_regularity.py
python3 cert_cpr_and_dualities.py
```

The first script checks the trace identities symbolically and on exact small sectors. For $n=8,9,11$ the compressed tensor map ranks are $27,35,54$, all full. The Step 5b differences at $k=4,5,6,7$ are $1/24,1/45,1/80,4/525$. These are checks of formulas, with no inference from small-size uniqueness. The second script uses signed integer modular arithmetic to give ranks $252,24,25$ and square-free characteristic polynomial for the eight-site example over both primes. The third script checks the threshold inequalities, the cubic identity for all 58 free coefficients at four sites in Step 1e, the auxiliary constructions and the branch coefficients. Its numerical diagnostics and the extra interval and floating-point calculations in the second script are supplementary.

The supplied `python3 check.py submission` command is run from the parent of the revised folder. It returned `valid: true` and `format ok`. It tests format only. All three certificate scripts passed in a clean copy and reproduced the saved JSON outputs.

## Sources and tools

The primary sources were the provided problem statement, posted issue, reviewer request and original files. The following papers were consulted for the context of the issue.

- [J. S. Cotler, G. R. Penington and D. H. Ranard, Locality from the Spectrum](https://arxiv.org/pdf/1702.06142v2), particularly §§4.2 and 5.
- [A. Soulas, G. Franzmann and A. Di Biagio, On the emergence of preferred structures in quantum theory](https://arxiv.org/abs/2512.07468v2).
- [N. Loizeau and D. Sels, Quantum mereology and subsystems from the spectrum](https://arxiv.org/abs/2409.01391v2).
- [C. Cao, O. Friedrich, M. Girard, N. Loizeau and A. Singh, Wave packets from the spectrum](https://arxiv.org/abs/2606.10004v1).

The finite-scale argument uses the spectral theorem, resolvent expansion and angular momentum decomposition. The generic finiteness argument uses Sard's and Chevalley's theorems and polar decomposition.

## Remaining question

The example has a continuous stabilizer and repeated eigenvalues. Uniqueness against complex partners is not shown. The generic bound counts components before quotienting by site permutations and transposition. The number of full Hermitian classes for almost all inputs remains undetermined here, even for qubit 2-local operators. Higher local dimension and interaction order are outside the main results.

# PC-007987 revision report

## Result and scope

The revised claim is partial. With the chiral DSSYK density fixed, R1 loses the leading area dependence and R2 has the wrong slope on $\pi<\alpha<2\pi$ at $J=0$. The R1 chord kernel with the stated normalization has a power-law probe limit, inconsistent with the antipodal scalar spectrum on the spin-zero gravitational saddle. The comparison takes $\hbar\to0^+$ at fixed frequency before testing the tail. The analytic arguments are in `solution.md`, Sections 2–4 and 6.

The corrected moment example is central to the scope of the result. The R1 and cosh-weighted Gaussian measures have identical normalized polynomial moments. The two-image continuation of the latter gives the basic anti-chiral gravitational density exactly. At $Q=2.5$ the corrected second moment in $2\sinh\xi$ is $1.5$. The former examples give $1.1622776602$ and serve only as negative controls. Section 2 separates circular Gaussian coefficients of unitary matrices from complex-fermion hopping. The latter yields a fourth-moment ratio of $4$ on the two-mode Fock space.

## Reproduction

Run the following from the directory containing the scripts. The numerical generator uses Python 3 and `mpmath` 1.3.0. The independent checks use only the Python standard library.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_kl21.py --review
python3 verify_kl21.py
python3 verify_results.py
```

* `--review` prints the moment, normalization, continuation, kernel parity and finite-dimensional checks without writing data.
* The full generator replaces `results.json`. It uses exact rational path weights and 50-decimal-digit quadrature for the review example. The mesh and cutoff are varied separately. A 70-digit tanh–sinh cross-check uses analytic normalizing constants for both weights. All moment comparisons use $T=(2\sinh\xi)/\sqrt{Q-1}$ or the explicitly marked unscaled $X=2\sinh\xi$.
* `verify_results.py` counts crossings of the pairings through degree eight, compares the integer polynomial coefficients, and independently evaluates the reflected-angle products, the hopping example and a probe benchmark. It reads the archived numbers without importing the generator.
* `result.json` describes the claim and limitations. `RESPONSE.md` answers the three review requests. The platform's format check does not test the physics.

Numerical discrepancies at the working precision are consistency checks. The all-orders moment argument uses an exact shift and the finite binomial identity. The density obstruction also has a short check in Section 4.2. The two prescriptions have equal paired densities at $\pi/2$ and $3\pi/2$, while the ratio of the basic gravitational densities is $(3+4\sinh^2(\pi^2/\hbar))^2$. The mismatch in Section 6.3 follows from Stirling asymptotics. None of these arguments relies on a finite grid to exclude a proposed equality.

## Sources consulted

The starting materials were the supplied problem statement, issue, numbered review and submitted solution, generator and JSON files. These primary references and formula tables were used to check conventions and scope.

* [Blommaert, Tietto and Verlinde, *An observer's quantization of 3d de Sitter*, v2](https://arxiv.org/pdf/2606.26241v2), especially Eqs. (2.25), (2.27), (4.2), (4.36), (5.29), (6.2)–(6.8), (6.15) and footnotes 36–37.
* [Blommaert, Tietto and Verlinde, *SYK collective field theory as complex Liouville gravity*](https://arxiv.org/pdf/2509.18462), Section 2.1, for the conditional saddle check.
* [Dimofte, Gaiotto and Gukov](https://arxiv.org/pdf/1112.5179), Eq. (2.25), for the formal Fock-space reorganization.
* [Berkooz, Isachenkov, Narovlansky and Torrents](https://arxiv.org/pdf/1811.02584), Section 3 and Eq. (C.5), for the matter chord conventions.
* [Kim, Marini, Tietto, Verlinde and Xu](https://arxiv.org/pdf/2612.04480), Eqs. (2.21) and (4.18)–(4.22), for antipodal and same-sided correlators.
* [Collier, Eberhardt and Zhang](https://arxiv.org/pdf/2304.13650), Eqs. (2.17)–(2.19), for the normalized $C_0$ comparison.
* [Marini, Qi and Verlinde](https://arxiv.org/pdf/2604.21014), Section 5, for the distinct near-de Sitter setup in the platform record.
* [Berg and Ismail](https://arxiv.org/pdf/math/9405213), Eqs. (5.8)–(5.9), and [Cohl and Volkmer](https://arxiv.org/pdf/2410.00246), Eqs. (35)–(38), for the Hermite kernel and Gaussian weight.
* NIST Digital Library of Mathematical Functions on [continuous inverse-base Hermite polynomials](https://dlmf.nist.gov/18.28.vii), the [finite binomial formula](https://dlmf.nist.gov/17.2.E35), the [gamma limit](https://dlmf.nist.gov/5.18.E10) and [Stirling asymptotics](https://dlmf.nist.gov/5.11.E9).

The computational checks used Python, `fractions`, `cmath`, `math` and `mpmath` on a single CPU thread. Ruff checked the scripts. Markdown-it-py and PyKaTeX checked the Markdown structure and equation syntax. PDF text and page inspection were used to reconcile references with the v2 numbering.

## What remains open

The two-image identity supplies neither a periodization of the divergent anti-chiral sum nor a worldline matter operator with prescribed matrix elements between images. The two-point comparison for this continuation remains open. The free scalar calculation and supplementary direct Virasoro vertex do not evaluate the full finite-$G$ probe amplitude. The result does not decide the consistency of the general opposite-action pair or exclude microscopic models outside the stated hypotheses.


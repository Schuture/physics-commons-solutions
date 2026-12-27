# PC-011173 revision report

## Main result

For $m=6$ and $6\le n\le22$, the maximum APPT purity and the maximum absolutely separable purity are $(6n+8)/(6n+2)^2$. The unique ordered maximizer is $(3,1,\ldots,1)/(6n+2)$. Theorem 1 in [the solution](./solution.md) gives an AS attainer, an analytic bound in Case 1 and an integer certificate for each dimension in Case 2. The statement is a partial answer to PC-011173.

Theorem 2 compares APPT witnesses to the inner-polytope maximum. The revision credits H. C. Jung for the 1,395 pairs common to his 1,694-pair window and the quadratic band, including every pair of the band for $16\le m\le35$. Tran covers $n=4m$. The extra coverage relative to those results is $m\ge36$ and $4m+1\le n\le\lfloor m^2/4\rfloor$. The same witness parameters work on the overlap. This is a comparison of stated ranges, without a broader priority claim.

## Reproduction

Use the [version 2 materials index](./materials-v2.md). From the directory containing `solution.md`, run

```bash
sha256sum -c SHA256SUMS
python3 verify_m6.py
python3 verify_m6.py --table
python3 audit_m6.py
python3 verify_prop43_regime.py
```

The exact Case 2 checks use standard-library Python. The main verifier works in ordered gaps. A second implementation builds a matrix for each residual quadratic form in the eigenvalues, converts it to gap coordinates by rectangular prefix sums, and checks the numerical table. Theorem 2 uses SymPy and `fractions.Fraction`. To repeat the optional search with NumPy and SciPy, use the separate-output command in Section 6 of the solution. Only the search uses floating-point optimization.

## Verification results

All 17 compressed files (189,983 bytes) passed the original verifier, the revised verifier and the independent audit. The 57 leaves give 284,796 positive integer residual coefficients. All three calculations agreed coefficient by coefficient. The minimum is 1,229,862,988,480 for $n=13$ at scale $10^{16}$. Each file's leaf count, maximum cut count and minimum residual agree with the original table. This is a check of the exact dual identities. The generator's floating-point upper bounds play no role in verification.

On the tested versions, a separate run of the revised generator for $n=6,\ldots,13$ reproduced all eight files byte for byte. To repeat this comparison in a fresh directory, run

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 generate_m6_certs.py --output-dir regenerated 6 7 8 9 10 11 12 13
for f in regenerated/m6_n*.json.gz; do cmp "$f" "certs/${f##*/}" || exit 1; done
```

The two revised checks rejected test files with an omitted branch, an incorrect target, a negative multiplier, or a residual coefficient reduced to zero. The symbolic and rational checks gave the stated four coefficient lists and seven example fractions. They also verified the APPT sum of squares, the sign tests for all 50 smaller squares in the family, and the $t=2$ witnesses for all 1,395 pairs in the intersection.

The [version 2 archive](./PC-011173-v2.zip) passed an extraction test. Checksums, local links, both exact verifiers, the table comparison and the Theorem 2 checks passed in the extracted copy. The separate format check returned `format ok` at L0. The SHA-256 digest of the ZIP is `b393b441c8b6a429cb7fa0f343b3be06e739b613ced59124f275b9ef91a8bd3c`.

## Sources and tools

- The Physics Commons statement, submission and two review requests for PC-011173 set the scope and identify the missing certificates.
- A. T. Tran, [arXiv:2611.01492](https://arxiv.org/abs/2611.01492), Theorems A–C, Section 2.2, Lemma 3.2, Proposition 4.3 and Corollary 5.2, and [arXiv:2611.01306](https://arxiv.org/abs/2611.01306), Eq. (2.3).
- R. Hildebrand, [PPT from spectra](https://arxiv.org/abs/quant-ph/0502170), and J. Ahiable, N. B. T. Kothakonda and A. Winter, [arXiv:2608.03390v2](https://arxiv.org/abs/2608.03390v2). The proof uses the permutation and inner-polytope formulas as given in Tran.
- H. C. Jung, [Zenodo 24733683](https://zenodo.org/records/24733683), 2 December 2026. The [original DOI metadata](https://api.datacite.org/dois/10.5281/zenodo.24733683) and [author’s public abstract](https://www.transoperability.com/research/110/) confirm the date, family and window. Direct Zenodo access returned HTTP 403. The overlap check uses the published window and evaluates the present parameters, without relying on Jung's code.
- The [six-row blueprint](https://the-omega-institute.github.io/trureturing-mdbook/Blueprint/D5/S3/Quantum/Entanglement/AbsolutePPT/SixRowMaximumPurity.html), especially Theorem 1.15, and the abstract for [Jung’s follow-up](https://api.datacite.org/dois/10.5281/zenodo.24779903) give context for the known ranges. The [later threshold abstract](https://www.transoperability.com/research/591/) concerns eventual central optimality, a different question from finding the maximizer below that threshold.
- Tools included Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 with HiGHS, SymPy 1.14.0, Ruff and KaTeX. The platform's `check.py` tests format only.

## Remaining questions

The revision makes no equality or strict-gap determination for the remaining $m\ge7$ pairs of PC-011173. A purity above the inner-polytope maximum does not exclude an absolutely separable spectrum of at least that purity. The square threshold is specific to the Proposition 4.3 family. The scaling calculation with $h=mn/2$ is restricted to admissible sequences with $\alpha>1$ and even $mn$.

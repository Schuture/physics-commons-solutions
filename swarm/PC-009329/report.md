# PC-009329 revision report

## Main result

This is a partial result. The unweighted fixed-eight instances of Xin’s reduction satisfy the three spectral promises. The persistent rank is either 6 or 1, and at least $(8F^2)^n$ early simplices contribute to the denominator. The simplex-normalized answer is at most $6(8F^2)^{-n}$.

Theorem 2(c) now requires the hypotheses and parameters of Xin’s Theorem 3.3. They imply that no degree-$d$ classes lie outside the register quotient. For the common-copy blow-up with $F=\lambda^{-2}\ge t\ge1$ the resulting bound is $R/\widehat m_i\le F^{-(d+1)}$. Within this class, $F>1$ and a ratio at least $N^{-C}$ imply $(d+1)\log F\le C\log N$. The proof is in Section 3 of `solution.md`.

The unrestricted statement fails on a bowtie with 16 new private vertices. The copied graph has 3400 edges, and integer boundary elimination gives $3400-127-3255=18$ independent classes. Thus $18/3400>1/256$. The proof and `verify_scope.py` are independent ways to check this example.

## Reproduction

Run from the directory containing the submitted scripts, with Python 3 and NumPy and SciPy installed. The first script needs only the standard library.

```bash
python3 -B verify_scope.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -B verify_pc009329.py
```

The checks use integer elimination for the counterexample, local certificate and padding examples, rational polynomial bounds, and floating-point spectral calculations on the illustrative filtrations. The numerical tables are in Section 4. The versions used were Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. From the parent directory, `python3 check.py submission` returns `format ok`. This checker only tests the package format.

## Sources and tools

- The problem statement, issue, review and original solution and code supplied for PC-009329.
- [Xin, arXiv:2610.00075v1](https://arxiv.org/pdf/2610.00075v1), Theorems 3.3, 4.2 and 5.3, Corollary 6.1, Appendices A and B. These give the transfer assumptions, endpoint ranks, gap bounds and blow-up.
- [McArdle, Gilyén and Berta, arXiv:2209.12887v3](https://arxiv.org/pdf/2209.12887v3), Sections 5.3–5.4 and 7, for the spectral parameters.
- [Lowe, Kim, Bondesan and Hayakawa, arXiv:2607.03278v3](https://arxiv.org/pdf/2607.03278v3), Definition 3, Theorem 6, Problem 7, Lemma 7 and Appendix E, for the distinct low-energy and Betti normalizations and the access conditions.
- [Gilyén, Su, Low and Wiebe, arXiv:1806.01838](https://arxiv.org/pdf/1806.01838), Corollaries 10 and 18 and Lemmas 22 and 25, for QSVT.
- `pdftotext` for reading the papers, SymPy and mpmath for cross-checking the small matrices, and markdown-it-py and [KaTeX](https://katex.org/) for syntax checks.

## What remains open

The revision neither establishes nor rules out a bounded-error one-clean-qubit reduction for the general promised unweighted $R/m_i$ problem. Preparation of the initial harmonic mixture uses the circuit and encoding from the reduction. The padding comparison requires common positive denominators. None of these arguments establishes hardness for the equal-endpoint special case.

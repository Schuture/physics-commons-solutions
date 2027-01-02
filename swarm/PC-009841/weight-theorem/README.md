# Local weights below the curve

The [article](weight_theorem.pdf) is also available in [LaTeX](weight_theorem.tex) and [Markdown](weight_theorem.md). It follows the sampled, fixed-power W11 calculation with eight markers. The five-marker identity is included for reference. The bit bounds are for an internal high-precision query. The degree in $m$ can be taken $O_{\alpha,\nu}(1+B)$ at a fixed strict point.

For $\rho=\alpha\nu$ and $\alpha(3+\rho)<2$, (N5) bounds the Haar mean of the summed absolute joint error by $m^{-B}$ for every fixed $B>0$, eventually. The supremum over common readings precedes the sum over masks and even totals. Summing the returned vector gives Criterion E (N4). The proof treats the projected windows, the separately rounded pin, and the determinant before selection. It ends with uniformity on strict compact ranges, the local redraw and the fresh number draw.

The index counts 50 internal entries, including calculations and grouped lemmas, plus two outside results. Eleven numbered choices and a dependency table give the order of constants.

## Reproduction

Place this directory at `materials/weight-theorem/` alongside `materials/repaired-theorem/`. From `materials/weight-theorem/` run

```sh
python3 verify.py
python3 verify.py --mpfr --lean
```

The first command checks article navigation and numbering, symbolic identities, both stored W8 tilings and the strict bound comparisons. The second repeats these checks and adds the full MPFR replay and the finite Lean proofs. Either flag works separately. Use Python 3.10 or later with SymPy and assertions enabled. MPFR replay requires C++17, OpenMP and the MPFR and GMP development libraries. Lean requires matching prebuilt Mathlib. Set `LEAN_PATH` or `MATHLIB_PACKAGES` if needed.

The default materials path is relative to `verify.py`. Use `--materials DIR` for another `repaired-theorem/` directory or its parent. The verifier stages an unchanged copy of `check_signs.py` and the article's entry 03 matrix in a temporary tree. The published `repaired-theorem/paper/` contains PDFs. When manuscript TeX is absent, the verifier announces that it skips only the manuscript comparison. Add `--paper DIR` to compare against a separate manuscript source directory. Missing required verification files stop the run.

## Verification results

The article checks passed for 52 proof entries and 124 tags. With the manuscript sources, 121 numbered displays matched after normalization, as did the F1 matrix and Tables S4–S6. The state (1) and conclusions (N4) and (N5) are restated. The C5 and F1 checks, the w3 rational and symbolic checks and both identity scripts matched their logs.

Both stored W8 tilings passed. MPFR 4.2.2 recomputed the bounds on all 33,803 boxes using 5,686,959 panels. The 33,671 ordinary boxes contribute one comparison each, and the 132 corner boxes contribute two each, for 33,935 strict improvements over the stored Arb bounds. The group 2 check used each box's left ratio endpoint. Lean 4.35.0 checked the seven hardening files and `Finite.lean`.

Tectonic rebuilt the 130-page PDF. The PDF link audit confirmed that entry 16 points to entry 11 and both N.4 references lead to entry 50.

## Sources and status

The article uses the Chen–Qian manuscript and Supplemental Material of January 1, 2027, the `2027-01-01-hardening/` studies and verification package, and `2026-12-31-repair/repair/lean/Finite.lean` under `../repaired-theorem/`. Its two outside results are [Meckes and Meckes, Corollary 17, v3](https://arxiv.org/abs/1210.2681v3) and [Schultz, Theorem A, v1](https://arxiv.org/abs/math/0308192v1).

Section 14 points to the w5 and w1 identity checks for field fit and divergence, and to Appendix J and Section S10 for W8. The limiting arguments remain analytic.

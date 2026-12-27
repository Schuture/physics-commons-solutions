# PC-011434 revision report

## Main result

The revised result is partial and applies to $t=1$. For the unweighted collision operator, Theorem 6.1 gives Lasota–Yorke estimates and an essential spectral radius strictly below one under (G1), (A) and (G3+) of §4. Ordinary mixing gives the simple leading eigenvalue. Under (Seq), the cone in §7 contracts at block times for sequences in a sufficiently small neighborhood of a mixing reference table. The order norm comparison is at a fixed scale.

The first review request led to withdrawal of the weighted claims. Section 2 displays the missing invariant-bundle factor and computes the difference between the two Jacobians on a tilted linear graph. For the second request, §5.3 derives a Jacobian-weighted perimeter estimate for extra cuts and a volume estimate for disagreements between two pullbacks. Section 6 uses them separately for the weak and transverse norms. The cell assumptions concern full graphs before any test domain is chosen.

## Reproduction

Run from the folder containing `solution.md`. The model and table checks need Python 3. The full one-core orbit and disk probe also needs NumPy.

```bash
python3 verify_estimates.py
python3 probe_tables.py --verify
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 probe_3d_billiard.py probe_rerun.json
python3 probe_tables.py probe_rerun.json --verify
cmp probe_results.json probe_rerun.json
```

The sample comparison and domain exponents are $1/15$ and $1/25$. For 1, 8, 32 and 128 shrinking squares, the exact ratios in §5.3 are $7/8$ for weighted perimeter and $1/2$ for weighted mismatch area normalized by translation and target perimeter. The probe rerun with Python 3.10.19 and NumPy 2.2.6 matched the reference JSON byte for byte. The four tables are generated from that JSON. The format checker reports `format ok`. These checks cover arithmetic, reproducibility and file structure. The mathematical arguments are in `solution.md` and `ANOSOV.md`.

## Sources and tools

* The supplied Physics Commons problem, issue, numbered reviews, manuscript, code and data.
* [Demers and Liverani, Problem 8.12](https://arxiv.org/pdf/2606.10155#page=42), [Baladi and Demers on thermodynamic formalism](https://arxiv.org/abs/2009.10936) and [Demers and Liverani on sequential cones](https://arxiv.org/abs/2104.06947) for the question and planar comparison.
* [Bálint, Chernov, Szász and Tóth](https://www.numdam.org/article/AST_2003__286__119_0.pdf) for geometry, [Bálint and Tóth](https://www.renyi.hu/~bp/pub/hdedc070207.pdf) for the complexity convention and conditional mixing, and [Nándori and Tóth](https://arxiv.org/pdf/2612.15017#page=11) for the numerical tables' configurations.
* [Hennion's two-norm criterion as stated by Lee and Sun](https://ems.press/content/serial-article-files/51142#page=42) and [Birkhoff's theorem as stated by Lemmens and Nussbaum](https://arxiv.org/pdf/1304.7921#page=9) for the operator and cone criteria. The finite-perimeter background is referenced in §5 and the bibliography.
* Python, the standard library's rational arithmetic, NumPy and file comparison for numerical checks. [KaTeX](https://cdn.jsdelivr.net/npm/katex@0.16.22/dist/katex.min.js) for checking mathematical markup.

## Open work

No specific multidimensional billiard table is certified here to have the required graph extensions, overlap bounds, matching estimates and geometric sums. Uniform versions for changing tables require additional verification. The true stable weight on arbitrary test graphs, weighted spectral perturbation and the corresponding thermodynamic formalism remain open in this submission. The product torus example tests a different norm and does not settle those questions.

# PC-007747 revision report

## Main result

The revised submission gives intersection projectors for canonical master classes on selected dimensionally regulated maximal cuts. It uses the known one-variable reduction of the five-point pentabox and constructs explicit closed paths on that reduced curve. Their coefficients are fixed by the inverse of the master period matrix at the specified kinematics and regulator.

- Sections 5.1 and 8 of `solution.md` and the sources in `issue.md` credit the three-master reduction to Frellesvig et al. The relabelling, three-variable polynomial, stationary point, GHLP logarithmic forms and insertion identities are checked symbolically. The determinant insertion and the dimension-shifted scalar require factors of $\epsilon^4$ and $\epsilon^5$, respectively, with the GHLP master normalization restored.
- Section 5.2 gives the twisted boundary calculation and the period weights. The determinant of the leading period matrix is $-2048$. For the common-base root loops with the stated upper detour, the imaginary part of the unwanted period on the stripped master 59 starts at $\pi\epsilon/8$ for real $\epsilon$.
- Section 5.3 verifies all nine logarithmic connection entries of the homogeneous pentabox block symbolically. A second calculation at three rational points has 135 zero differences. Direct complex integration at 80 nodes per piece and radius fraction $1/4$ gives maximum absolute duality errors of $1.04\times10^{-29}$ and $1.03\times10^{-29}$ for $\epsilon=1/7$ and $1/7+i/20$.

## Reproduction

From the directory containing `solution.md`, run

```bash
bash run_all.sh
```

This runs the intersection self-tests and regenerates `out_01` through `out_09` serially. For a short check of the review points, run

```bash
python3 08_pentabox_match.py
python3 09_closed_paths.py
```

Use Python 3 with assertions enabled. The tested versions are Python 3.10.19, SymPy 1.14.0 and mpmath 1.3.0. The main checks use only local data. A clean run without any previous output files passed, and all nine resulting JSON files matched the final package byte for byte. The optional verification in `ref_data/README.md` compares the retained terms with the unabridged GHLP master definitions. All 16 coefficients matched. The supplied `python3 check.py submission` command, run from the problem directory, checks only the submission format.

## Sources and tools

- The platform problem, posted issue, review and original files establish the scope and the two revision requests.
- [Frellesvig et al., §15.1](https://arxiv.org/pdf/1901.11510v2#page=66) and [Appendix B.2](https://arxiv.org/pdf/1901.11510v2#page=106) give the maximal cut, the monomial basis and the reduction from three variables.
- [Gehrmann, Henn and Lo Presti](https://arxiv.org/abs/1807.09812) supply the conventions, [canonical basis](https://arxiv.org/src/1807.09812v1/anc/pentabox_basis2.txt) and [differential equations](https://arxiv.org/src/1807.09812v1/anc/Atilde_W.txt).
- [Mizera, §4.1](https://arxiv.org/pdf/1706.08527#page=24) gives the endpoint regularization. [Duhr et al., Eq. (3.15)](https://arxiv.org/pdf/2408.04904#page=11) provides the context for the twisted period check.
- [Bourjaily](https://arxiv.org/abs/2610.10672), the [four-dimensional master data](https://arxiv.org/src/2610.10672v1/anc/two_loop_masters.m) and [Zhu, He and Han](https://arxiv.org/abs/2606.28052) provide the comparison with the two partial results in the platform record. Further background is listed in Section 8 and the issue sources.
- Tools included web and PDF review, `pdftotext`, Bash, Python, SymPy for polynomial and intersection calculations, mpmath for numerical integration, and the supplied format checker.

## Remaining open

The contour weights depend on the master periods. The calculation does not lift them through the quadratic fiber to regulated unitarity contours or identify a four-dimensional prescriptive basis. The obstruction in Section 7 concerns individual tori with nontrivial holonomy and ordinary simple poles after removing the twist. The remaining sectors, separation of lower-propagator terms, full MHV projection, Laurent boundary data and higher multiplicities are outside the established result.

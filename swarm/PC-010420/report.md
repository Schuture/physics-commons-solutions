# PC-010420 revision report

## Result and limits

The revised claim is partial. For a pair of Klein–Gordon fields with constant mass mixing on Minkowski space, the event records the response to a local variation of their mutual coupling. The background coupling remains present. A smooth profile sets the spacetime resolution and a Gaussian window sets the outcome resolution. Equations (3)–(7) in `solution.md` define the instrument and conditional law for normal input states. Spacelike events can be ordered either way. Theorem 1(5) tracks the joint effect of subsequent records spacelike to an intervention, averaging over the other subsequent outcomes.

Both reviews called for corrections to attribution. The single-intermediate-region cancellation is due to Simmons et al. The contribution here is the mutual-coupling prescription, its probabilities and the extension of the support argument to finite causally orderable families of those readings. Buchholz and Fredenhagen already obtain single-field quadratic implementers and their localisation. Theorem 2 treats a compact matrix perturbation of the constantly coupled pair and establishes strong continuity in the modulation parameter. A positive vacuum overlap fixes the phase used in selective probabilities. The Weyl adjoint action suffices for the causal argument.

For more general non-derivative interactions the required representation and continuity remain hypotheses. Calibration requires additional moment control, verified here for coherent states of the bilinear model. Nonlinear continuum realisations, incompatible or overlapping event families, changes to the causal cones, gauge systems and a rule selecting which events occur remain open. Proposition 3.2 concerns a formal coefficient for a particular example.

## Reproduction

From the folder containing `verify_relational_qft.py`, run

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 verify_relational_qft.py
```

The script needs no external data. It runs four suites and regenerates `verification_data.json`. A clean rerun with Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3 passed all assertions and reproduced the JSON byte for byte. Roundoff can differ across libraries. The supplied command `python3 check.py submission` from the project root returned `format ok`. It checks packaging only.

| Check in Section 6 | Result |
|---|---|
| Two-mode Fock truncation | Single-operator coherent kernel error 2.11e-12 at 14 states per mode |
| Symplectic lattice | Coherent-vector distance fell from 0.015293 to 0.001911 as the modulation step fell from 1/8 to 1/64 at k = 0.8 |
| Smeared fields | Minimum spacelike margin 0.12 for the corrected cross-smearing example, relative signal 0.116547 |
| Finite circuit | Two discarded and two retained readings gave a conditional probability of 0.492215. The largest sender-induced change of a joint bin was 5.55e-17, compared with 1.75e-4 for reversed conjugations |

Sections 2–3 supply the general arguments. The circuit has finite local dimension and its on-site polynomial reduces to constant, linear and bilinear terms. Section 6 separates same-grid calibration residuals from grid changes, momentum spacing from cutoff changes, and circuit quadrature errors from the spectral sum. Section 4.2 and the function `certify_eq17_point` give the analytic remainder bound and rational interval check for Eq. (17).

## Sources and tools

The supplied problem, posted issue, review and submitted files set the scope. The following sources inform the revised text.

- [Simmons et al., arXiv:2511.21644v3, III.2](https://arxiv.org/html/2511.21644v3#S3.SS2) and [Appendix A](https://arxiv.org/html/2511.21644v3#A1) give the Hammerstein argument. The [PDF](https://arxiv.org/pdf/2511.21644v3#page=18) calls (81)–(85) equations (A1)–(A5).
- [Buchholz and Fredenhagen, arXiv:2008.02034v4, Sections 5–6](https://arxiv.org/pdf/2008.02034v4#page=10) give the Wald–Shale argument, localisation and the phase problem. Their [dynamical algebra](https://arxiv.org/abs/1902.06062) and [Graham and Rejzner, Sections 2–4](https://arxiv.org/pdf/2612.11197v1) supply the local scattering framework.
- [Dall’Olio and Zapata, Sections 3–5](https://doi.org/10.3390/universe11080250), [Anastopoulos and Savvidou](https://arxiv.org/abs/1509.01837), [Bostelmann, Fewster and Ruep, Sections V–VII](https://arxiv.org/pdf/2003.04660#page=7) and [Oeckl](https://arxiv.org/abs/2511.06566v2) give the relational, detection, multiple-probe and Gaussian measurement context.
- [Dereziński, Theorems 23–24 and 54](https://arxiv.org/pdf/math-ph/0511030) and [Garbarz and Palau, Section 5.2](https://arxiv.org/pdf/2108.01257v2#page=24) concern implementability and duality. [NIST DLMF 10.2](https://dlmf.nist.gov/10.2.E2) and [10.21](https://dlmf.nist.gov/10.21) cover the Bessel series and zeros. [Weedbrook et al., Section II.C](https://arxiv.org/pdf/1110.3234#page=9) covers Gaussian normal forms.

Source checks used the web, curl and pdftotext. Verification used Python, NumPy, SciPy and rational arithmetic with fractions.Fraction. KaTeX 0.16.22 via QuickJS checked the mathematical markup.

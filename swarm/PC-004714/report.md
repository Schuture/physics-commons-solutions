# PC-004714 revision report

## Main result

The revised title, statement and metadata limit Theorem 1 to pure spaceplates ($F=\infty$). The result is a necessary condition for a lossless scalar 2D slab periodic in the transverse direction. It assumes every propagating direction at each frequency, with one complex amplitude for all Bloch wavevectors. Eq. (16) includes the finite-thickness terms. At $n_{\max}=2$, $n_{\min}=1$, $R=100$, unit transmission and zero error, the thick-limit cutoff is $0.01538553$. There is no assertion that a design attains it. `phase_count.md` gives the spectral count, its treatment of threshold resonances and the use of a grazing order to constrain the common phase.

For the former finite-lens example, `lens_test.md` gives an independent proof that $s_{\min}/s_{\max}<0.42$ on the specified full-mode set. This is below the required $0.5431$ even with $\eta=0.60$ and $\varepsilon=0.15$. The tested interval of fractional width $0.1097$ contains 12 distinct Wood anomalies for $W=D=200L/\sqrt3$, $L=\lambda_c$. I withdrew the combined bandwidth columns. The spacing condition only checks the hypotheses of Theorem 2.

The Shastri comparison has been recalculated without the extra cosine. At $R=100$ and maximum relative permittivity contrast 3, $v_{gx}=c\sin\alpha_m$ gives $0.00874773$ at both NA values. For $v_{gx}=c$, the results are $0.01767399$ at NA 0.5 and $0.01096235$ at NA 0.8. The plotted points and both analytical tables use the same functions as the saved comparison data.

## Reproduction

Run the following from the directory containing `solution.md`. The first line checks the saved output with the Python standard library. The remaining commands regenerate it on one thread and check it again.

```bash
python3 verify_revision.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 review_examples.py
python3 theorem1_2_verify.py
python3 run_sdp_benchmarks.py
python3 sdp_certify_check.py
python3 verify_revision.py
```

The first two generation scripts suffice for the new lens and threshold numbers, the scattering examples, Section 6.2 and the figure. The last two drivers do the slower discrete optimizations in Section 6.3. The check of the saved results uses integer square roots and rational bounds for the lens example, exact squared order comparisons for the thresholds and independent formulas for the table. The external command `python3 check.py submission` checks file format only. It reports `format ok`.

Versions used were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Matplotlib 3.10.8, CVXPY 1.7.5, SCS 3.3.2 and Clarabel 0.11.1. Last digits, convergence and termination statuses can depend on numerical libraries.

## Sources consulted

- The supplied Physics Commons problem record, issue, three reviews and original solution, data and scripts.
- Shastri, Reshef, Boyd, Lundeen and Monticone, *To what extent can space be compressed?* The relevant expression is [Eq. (3) in the preprint](https://arxiv.org/pdf/2201.11340#page=7) and [Eq. (7) on p. 742 of Optica 9 (2022)](https://reshef.ca/wp-content/uploads/2023/02/2022-Shastri-To-What-Extent-Can-Space-Be-Compressed-Bandwidth-Limits-of-Spaceplates.pdf#page=5).
- [Miller on one-dimensional optical components](https://arxiv.org/abs/0710.3575) and [Presutti and Monticone on achromatic metalenses](https://arxiv.org/abs/2001.10899) for the scope of the separate component comparisons.
- [Li and Hsu on channel-averaged efficiency](https://d-nb.info/1293024279/34) and [Li et al. on computational imaging](https://arxiv.org/abs/2302.01712) for the relation to the platform record.
- [Wojcik et al. on scattering near thresholds](https://arxiv.org/abs/2107.02321) for background. The threshold argument in `phase_count.md` derives the needed limits directly, including a possible resonance.

## Remaining open

The general finite-aperture, finite-$F$ continuum bandwidth bound remains open. For a proper subset of modes the estimate of the positive delay trace can diverge at an opening. A lower bound on the common delay and control of the tolerance terms are also needed. The proof does not cover loss in the band or 3D vector Maxwell fields. The 3D bulk number is an estimate. The finite-grid SDP uses a sampled field norm and has no certified continuum error bound. Its solver statuses cannot settle the combined-device question.

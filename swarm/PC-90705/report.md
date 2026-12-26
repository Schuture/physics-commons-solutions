# PC-90705. Report on the Heisenberg entropy problem

## Result and scope

The main proof in `submission/NOTES.md` gives both iterated limits in the question. In fact, for the specified periodic spin-$1/2$ antiferromagnet, it gives uniform convergence of $S_N(n)/\ln n$ to $1/3$ over even $N\ge2n$. Sections 1–9 prove this using the pre-cutoff six-vertex torus limit of Yan Ru Pei. Sections 10.1–10.9 give the stronger entropy differences at comparable sizes, the discrete slope, and a uniform additive formula relative to the thermodynamic entropy. In particular
\[
 S_N(n)=S(n)+\tfrac13\ln\!\left(\frac{\sin(\pi n/N)}{\pi n/N}\right)+o(1)
 \qquad (1\le n\le N/2).
\]
The normalization here is $H_N=\sum\mathbf S_j\cdot\mathbf S_{j+1}$ with $\mathbf S=\boldsymbol\sigma/2$, and the logarithm is natural. The additional argument in Appendices G–L proves milestone 2(a). It gives a finite constant $s_*$ for which
\[
     S(n)=\tfrac13\ln n+s_*+
       O\!\left(\frac{(1+\ln\ln(2+n))^2}{\ln(2+n)}\right).
\]
Combining these results gives the finite-ring chord formula with additive constant $s_*$ and uniform $o(1)$ error as the block grows. Appendix P sharpens that error to the same bound as displayed for the infinite chain, uniformly in even $N\ge2n$. Appendices Q and R sharpen it further and give the following estimate, with the same $s_*$, in natural units.
\[
 S_N(n)=\tfrac13\ln\!\left(\tfrac{N}{\pi}\sin(\pi n/N)\right)+s_*+o(1/\ln(2+n)).
\]
The last refinement also gives an error of order $o((n/N)^\nu/\ln^2(2+n))$, for some $\nu>0$, in the formula relative to $S(n)$, and proves a one-step formula for $S_{N+2}(n)-S_N(n)$. I do not evaluate $s_*$.

Section 11 identifies a sign issue in the printed higher-spin polynomial and gives a counterexample to its literal interpretation. For the spin-one chain in (18) and arbitrary fixed higher spins with the sign corrected in (20), I prove matching logarithmic orders for the block entropy and the classical information of the two strings of spin measurements in one axis. The ground energy calculation in Appendix T gives the coefficient $c_m=3m/(m+2)$ in the Casimir term and the first correction $3m^2/(8\log^3 N)$ to it, where $m=2s$. For spin one I obtain the sharp lower coefficient $1/2$ in (AB1), using a small integer certificate in AA.5. A matching upper coefficient and equality at larger antiferromagnetic spins remain open here.

Appendices V and W also give the variance and a central limit theorem for the negative logarithms of the Schmidt weights under sampling by those weights. The variance is $(1/3+o(1))\ln n$. With $m=(\ln n)/3$, the least rank for retaining a fraction $1-\varepsilon$ of the weight has natural log $m+\sqrt m\,\Phi^{-1}(1-\varepsilon)+o(\sqrt m)$ for each fixed $0<\varepsilon<1$, where $\Phi$ is the standard normal distribution function.

## How to check

Read `NOTES.md` in `submission/` starting with the proof guide in §1. The key estimates are the spectral count (11), the summable expansion for separated intervals (15), comparison (17) and uniform integrability (20), identification of the two currents, and the passage from finite-dimensional probes back to the entropies in §8. The circumference argument in §9 handles the specified order of limits. The calculation uses no replica continuation. This first route requires preprint theorems. I have not independently verified every upstream result in the six-vertex scaling literature.

For an alternative route, `BETHE.md` gives a proof of the sector energy and pressure estimates, and `CURRENTS.md` constructs the full low-energy representation from the plane height theorem. The latter proof requires particular scrutiny in the argument excluding additional spectral subspaces. The main torus route is independent of that construction. Appendix C gives a logarithmic upper estimate using published inputs alone, and Appendix D gives a sharp lower estimate using the plane theorem. A third route in `WAVES.md` uses the published random-cluster theorem and estimates proved in the submission to obtain the wave identities on the circle. It replaces both preprint inputs. This route relies on the transfer of a linear identity from two-point measures to local operator algebras in N.4–N.6, and uses the heat-trace constraint (F5) to rule out extra oscillator towers. None of the numerical tests proves an asymptotic statement.

In `SEAM.md`, Appendix U, I also give a version with no external critical-model theorem. The explicit phase calculation (U5) on a capped cylinder and two successive cluster explorations give (U11), a gap bound strictly above the threshold for both the trace estimate and the local comparison (U12). The square torus provides rotation symmetry for a measure that dominates the vacuum spectral measure. This replaces the use of the random-cluster crossing theorem in the wave argument. The proof of (U10) for the whole row and the two orders of limits in U.7–U.8 are important checks.

For direct proofs of the current duality and the comparison to fermions use `DUALITY.md` together with Appendix B. There is also a matrix proof of the entropy formula (19) in §4.1. The reading guide gives a route to the requested coefficient using the published random-cluster theorem and the estimates proved here.

The proof of the absolute constant starts with a finite circuit inequality in Appendix G. Read `STRESS.md` and `FIELDS.md` for the local flux cancellation (I1) on energy windows. Sections I.4–I.6 on the classification of local forms and the use of two circumferences deserve particular scrutiny. Then `RESPONSES.md` gives entropy derivative estimates, `DILATION.md` proves a summable estimate for the action of the energy current, and `TRANSLATION.md` compares that action with a rigid translation. The statement (L1) and the final sum in L.7 are in this last file. For an independent evaluation of the coefficient in (L17) by an energy sum rule see `SUM_RULE.md`.

For the strongest estimates read `WIDTH.md`, `SCALES.md` and `MODULAR.md` with `SUM_RULE.md` and the arguments through Appendix K. This route avoids both the chiral entropy computation and the translation argument. It uses opposite imaginary shifts on two neighboring columns, rotation of a finite torus and the logarithmic moment estimate (P7) to get a first difference in the circumference. In (P5) the sign and constant in the column expansion are essential. In P.5 the sum of the exterior responses uses the zero-frequency versions of the kernels in K.3. The improvement in Q comes from (Q3) for localized operators, and the cancellation in (Q9) with its dependence on both length scales. Finally R proves a cancellation of the leading error using the graphs of the adjoint maps for localized observables on the vacuum. For this step see the beginning of `DUALITY.md` as well.

For the higher-spin partial result read `FUSION.md`, Appendix S. It provides a separate proof of the logarithmic upper bound including spin $1/2$, with no external critical-model input. The inversion estimate (S4), edge inequality (S6), count (S9) and simultaneous multi-interval recursion (S14) are central to that argument.

For the further calculation in `HIERARCHY.md`, see the mixed-spin row dominance (T4), the derivation of the exact fusion equation (T6), the kernel estimate (T12) and the calculation (T16)–(T19) of the interaction between the two ends of the profile. I consulted the comparisons in T.1, including [Suzuki](https://arxiv.org/pdf/cond-mat/9807076v2), [Kirillov](https://arxiv.org/pdf/hep-th/9408113v2) and [Itoi](https://arxiv.org/pdf/cond-mat/9804075).

In the units of Appendix S, the spin stiffness tends to $m/2$ by (X1) of `STIFFNESS.md`. The large auxiliary spin boundary value (X4) follows at fixed width from the singlet matrix element. The flux calculation in (X8) uses both the differentiated hierarchy and a derivative in its real argument. In `SPIN_WINDOWS.md` the bounds (Y2) and (Y3), the local spin commutator in (Y10), and conditioning in (Y17) give (Y1). This lower bound has an explicit small positive coefficient (Y16) and applies without assumptions about convergence or purity of an infinite-volume state.

For the sharper spin-one lower bound see `BOOST.md` for the alternating displacements and the transport argument (Z7)–(Z12), `LINE.md` for the passage to two localized spin fields, normalization by positive moments and the integer certificate in AA.5, and `TRIPLETS.md` for the extraction of finite pairs and their coherent information. The certificate uses only Python integers in `python3 submission/tests/link_bound.py`. This is the only computation used as a proof step and concerns only the spin-one lower bound. The parts I would check most carefully are the local domain and propagation arguments of AA.1–AA.3, and why the finite tests of the three real species in AB.2 can be made within a single current representation.

At spin $1/2$ the method also gives (AB8) using only one axis in the limiting comparison, without the certificate. This is an alternative sharp lower bound which uses neither a spectral gap estimate nor a scaling theorem.

For the fluctuation results, see `VARIANCE.md`, in particular the loss estimate (V2), the interval change of coordinates (V9), the sign and projection argument (V12) and the cancellation at the two ends in V.7. In `GAUSSIAN.md` the phase inequality (W3) permits a vector approximation. The bounded operators constructed in W.2–W.3 then give a cumulant argument at separated scales. I used [de Boer, Järvelä and Keski-Vakkuri](https://arxiv.org/pdf/1807.07357v2) and [Calabrese and Lefevre](https://arxiv.org/pdf/0806.3059v2) for comparison.

From the task root run

```sh
bash submission/run_tests.sh
python3 check.py submission
```

The test runner uses Python, NumPy, SciPy and mpmath, limits the number of numerical worker threads, and writes the outputs to `submission/output/`. The short scripts in `submission/tests/` share the matrix routines in `spin.py`. Floating point residuals can vary between systems. The checker only validates the submission format. An optional online check, `python3 submission/tests/sources.py`, verifies source PDF hashes against the GitHub snapshot. Its saved output is `submission/output/sources.txt`.

## Sources

The theorem and equation references, URLs and version information for the inputs appear with their uses and in §12.3 of `NOTES.md`. I used web and arXiv searches, journal pages, the author's PDFs, GitHub, the Physics Commons issue and page, Hexagon and Zenodo searches. Direct Zenodo endpoints were inaccessible from the node. I used text extraction from the PDFs and checked the three author-hosted Pei files against the [2026-12-25 GitHub snapshot](https://github.com/peabrane/peabrane.github.io/commit/91b59cb98ce9331b3e130fe4eb4ae861d0a716c9). The closest inputs I found concern spectral and spin correlations, including [Pei's XXX paper](https://peabrane.github.io/files/papers/25610928.pdf), [Pei's imaginary-time paper](https://peabrane.github.io/files/papers/25620613.pdf), and the [plane six-vertex limit of Duminil-Copin et al.](https://arxiv.org/pdf/2603.06268v1). For entropy the comparison is to the [free XX calculation](https://arxiv.org/pdf/quant-ph/0304108v4) and the [conformal prediction](https://arxiv.org/pdf/hep-th/0405152v3). I also checked Pei’s two comparison papers linked in U.1 in that same snapshot. I found no earlier Commons solution to build on in the material I accessed. No priority claim is intended.


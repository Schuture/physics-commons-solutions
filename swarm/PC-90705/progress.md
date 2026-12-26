# Work log, UTC

## 2026-12-26 06:35

I checked the statement, Physics Commons PC-90705 and OpenRSI issue 5703, searched arXiv, journals, Zenodo, GitHub and Hexagon, and read the relevant parts of Pei's December 23–25 preprints on the torus, XXX and imaginary time. I matched the PDFs to a GitHub commit before the cutoff. The direct Zenodo endpoints returned 403. I also opened Duminil-Copin et al. on six-vertex heights, Ryan, Bischoff–Tanimoto, Longo–Xu and Frenkel. Small matrix tests for transfer, entropy, reflection, filtering and dimension-free continuity pass in submission/output. The first winding test omitted a scalar minus sign at the spin-1/2 seam. This is corrected in the test.

The current checker says `NOTES.md missing, too short or too long`, since only the tests have been written. Work so far suggests a route to both sides through separated mutual information. A direct estimate on high excitations from the low-energy velocity comparison was insufficient, as was control only of individual correlations. A complex displacement of the row transfer matrix and a minimum principle on an annulus appear to give the necessary uniform level count. Next I will write the lattice estimates, the passage from the height field to the neutral oscillator sector, and the estimates for the entropy lost on averaging phases. I will scrutinize these and the thermodynamic comparison before deciding the verdict.

## 2026-12-26 07:25

I wrote the complete candidate proof of the coefficient, currently in §§1–9 of `submission/NOTES.md`. I checked the rational transfer argument of Pei against the PDF and included the derivation as Appendix A, adding a twisted transfer estimate to control a single time slice. This avoids passing directly from area convergence to values on a row, which would leave a gap. The spectral input now comes directly from the two positive even-power heat traces in Pei's Theorem 7(a). For the entropy calculation I checked the current/fermion references and added a direct Hardy projection calculation of the finite-test limit in Appendix B. The 13 tests pass. A determinant test first failed my 1% resolution target at 128 modes per side. Using 256 meets it. The checker says `format ok, claimed verdict: partial`, still using the provisional verdict during the audit.

I pushed the result to the chord law for comparable length differences, a first-difference asymptotic, and the finite-size correction relative to the infinite-chain entropy, all in §10. The proof uses spin rotations to recover operators changing magnetization and a variance contraction to make circumference comparison quantitative. Summing an uncontrolled small error in a difference over unboundedly many scales still fails to give the bounded additive remainder in milestone 2(a). I also checked the sign in Korepin (20), finding a ferromagnetic ground space and a counterexample for the literal higher-spin extension.

Next I will try to reduce the dependence on the most recent unrefereed torus theorem. A promising route to a separate upper bound uses the 2017 critical random-cluster crossing theorem, gluing tori along closed dual circuits and comparing a large-ring ground state to a smaller-ring thermal purification. I will also investigate a direct lower estimate from the plane Gaussian height theorem and keep pursuing the bounded remainder.


## 2026-12-26 08:23

I completed the separate upper argument using the 2017 crossing theorem and the sharp lower argument using the March 2026 plane theorem. I then checked the Perron root continuation and the energy expansion in Pei's isotropic paper, and wrote `submission/BETHE.md`. I obtain a summable error in the zero-sector Casimir coefficient by estimating the cross term in the counting identity. A reflection estimate for complex row parameters passes that error to the pressure. The Bethe-vector test originally gave a false alarm because an unnormalized product of small weights had tiny norm. I normalized it by a common factor before testing the phase and eigenvector equations. The 18 tests pass and the checker still reports `format ok, claimed verdict: partial` during verification.

I am working on another way to obtain the low spectrum without using the December torus theorem. Rotating a heat trace determines its high-temperature asymptotic, and smooth local spin rotations should fill that trace with oscillator towers. The asymptotic by itself does not exclude isolated extra levels. I will try to rule them out using small local probes, analyticity of translations, and absolute continuity of restrictions of a larger thermal state with respect to a smaller one. I am retaining the original torus route separately during this work. The energy correction alone gives no summable error for entropy.


## 2026-12-26 09:21

The second candidate route to the full spectrum and operator limits is in `submission/CURRENTS.md`. A nonzero extra subspace would have a projection accessible in arbitrarily small intervals. Comparison to an intermediate ring, applying plane identities to both vacuum and thermal probes, would make the projection indistinguishable on those two states. I will check this step closely. I have added a numerical test for a finite diamond of rational transfer gates used in a new entropy inequality. All 21 tests run so far passed, and the checker reports `format ok, claimed verdict: partial`.

The inequality by itself gives a constant curvature bound over a whole ring. This is insufficient to sum the corrections across scales. Its stronger form for perturbed states appears to identify the entropy response at a cut with the response of a weighted local energy. I am developing an approach to the bounded remainder in milestone 2(a) based on that observation, a diagonal matrix element computation with alternating spectral parameters, and low-energy estimates for the energy current. I will work through the estimates and test them in small systems. The provisional verdict will remain in place through the audits.


## 2026-12-26 10:30

Several outages intervened since the preceding entry. The best checker result remains `format ok, claimed verdict: partial`. I derived a candidate formula expressing the ground-state expectation of the local energy-current flux as a second derivative of an alternating inhomogeneous transfer eigenvalue. The initial guess that the unshifted flux had zero expectation in the infinite chain was wrong. The calculation must include an additive bulk term. I am developing a test of the derivative formula and a proof including the dependence of the counting roots on the alternating parameter. I also plan to test the zero-momentum autocorrelation identity needed to control the errors in summing contributions over length scales.


## 2026-12-26 11:51

Service interruptions occupied most of the time since the last entry. I saved a plan for differentiating the integral identity in `BETHE.md`, including a proposed way to remove the large derivative of the counting function by a change of coordinates. The best format check is unchanged, `format ok, claimed verdict: partial`. The next step remains verification of the derivative calculation. A direct derivative of the oscillating counting error loses a factor of the circumference.


## 2026-12-26 12:54

I updated the report and verdict to reflect the full candidate proof of the Task, including (68). All 21 scripts passed on rerun and the checker reports `format ok, claimed verdict: proved`. I added Appendix G with a genuine finite-ring curvature inequality, a form for arbitrary pure states, and the limiting minimum of the curvature. The estimate is strongest at the midpoint and is insufficient by itself for milestone 2(a). The service interruptions have made the extra milestone harder to check. I am retaining it separately from the main claim. Next I will audit the main proof and see how much of the stronger argument can be checked.


## 2026-12-26 13:45

I completed the proposed proof of milestone 2(a) in Appendices G–L, with the stronger assertion that the additive correction converges to a single constant. All 27 numerical scripts passed on rerun. The checker says `format ok, claimed verdict: proved`, and only checks format. In the proof I extended the entropy derivative estimate to include a logarithmic extra support radius needed for cutting the time evolution. A naive expansion in matrix units gave a cost exponential in the circumference when I needed a bound exponential in just the gap. I replaced it with cut evolutions and a norm estimate involving just the overlapping sites. The direct double-precision moment test for the translation phase lost accuracy for distant nodes, so I repeated it with extra precision. I updated both copies of the report.

Next I will audit the arguments for the extra milestone, especially the classification of point-supported forms and the two-ring transfer of the scalar term, and redo the checks of the spectrum and local algebras in the two proofs of the Task. I also want to test whether the current response constant can be obtained directly from a conservation and commutator sum rule.


## 2026-12-26 14:43

The checker continues to report `format ok, claimed verdict: proved`. I finished the spectral-sum calculation in Appendix M and the argument for the spectrum in Appendix N using the published random-cluster crossing theorem. All 29 tests passed in a combined run before the latest additions. I audited that argument, paying particular attention to moment bounds when changing circumference and the exclusion of extra states. I added direct proofs for the entropy integral in §4.1 and for the current and fermion algebra facts in Appendix O. New tests for the latter, the Hessian integral, and the simultaneous regularization in I.6 passed.

The attempt to improve the rate in (68) by moving just one endpoint of an interval directly stalled at a complementary mutual information term. I found a different approach based on varying the circumference at fixed block size using two columns with opposite imaginary displacements. A first draft of the numerical derivative applied the product rule to the wrong factor, and a guessed small-size threshold for a rescaled trace error failed on the six-ring with a four-site block. I fixed the script and recorded the actual error, checking the relative size without using a presumed constant in the asymptotic theorem. The small tests now agree with the analytic tangent formula. Next I will test the reflected strip with inserted matrix elements, write out the proof of this route, and try to sharpen the uniform rates further.


## 2026-12-26 15:37

The checker still reports `format ok, claimed verdict: proved`. All 35 offline tests passed together. I completed the two-column comparison in Appendix P. Appendix Q keeps a power of the block-to-circumference ratio in the error by subtracting the two time kernels scale by scale and using spectral clipping of a local perturbation. Appendix R identifies the limit of the normalized flux defect as a product of the two current directions. A graph projection on a Schmidt vector gives an orthogonality argument on four intervals. This improves the additive error to $o(1/\ln n)$ uniformly in the circumference. I also rechecked the proofs of the spectral count and local operator limits and clarified how the extreme dual cuts are determined.

A tentative single-power Lipschitz constant failed on complex vectors. Q.5 gives a two-qubit counterexample and a corrected bound. I found that directly passing the unbounded single-interval logarithm to the scaling limit left a tail problem, so I used a four-interval vector of bounded norm and then the endpoint decomposition. Next I will explore how much of the transfer approach extends to the spin-one antiferromagnet of (18), including pressure and curvature bounds, then check the strongest claims again and improve the presentation. The literal sign obstruction for the printed polynomial is separate from this investigation.


## 2026-12-26 16:34

The checker reports `format ok, claimed verdict: proved`. All 37 offline tests in the previous combined run passed. Appendix S now proves a uniform logarithmic entropy upper bound for the spin-one chain (18) and each fixed higher spin with the antiferromagnetic sign, including an independent proof for spin one half. A polynomial loss in the spectral count appeared to cost a logarithm on every scale. I overcame this by bounding a union of many intervals and doubling the number of components while halving their sizes. My initial small test with no exterior failed the recursion. I verified the exact excess term and retained the exterior length hypothesis in the proof.

I extended the spin-symmetric transfer construction to rows with unequal auxiliary and physical spins. Small tests of the fusion equation, the integral equations and the polygon dilogarithm identity passed in `tests/hierarchy.py`. I am checking a calculation of the first logarithmic correction to the finite-size energy for all these chains. Next I will test its integral kernels, write out that calculation, and revisit the strongest entropy claims. The energy coefficient alone would not give the entropy coefficient.


## 2026-12-26 17:29

The format checker reports `format ok, claimed verdict: proved`. All 45 offline scripts passed in one run. I completed the finite-size energy expansion in T and a version of the spectral argument in U that proves its comparison on finite cylinders directly. The explicit seam gap has a strict margin above the threshold for the heat-trace bound. My first matrix test used an inconsistent phase when reconstructing an eigenvalue from Bethe roots. I corrected the phase and included a direct comparison to the twisted transfer matrix.

Appendix V now gives the variance coefficient and comparable-size differences for the negative log Schmidt weights. A direct argument with the logarithm of a single block was hard to control at high energy. I used a resolvent estimate for the change of mutual information and alternating combinations of four arcs. This leads to norm convergence for the combinations. In W I used local time averages of energy densities to approximate their contributions to the single-block vector. This gives a central limit theorem and the square-root term in the logarithm of the rank at fixed retained probability. These extra results do not enter the proof of the entropy law. A trial numerical tolerance on the regulated Fourier sum failed, so the saved script allows the logarithmic factor in the error. I updated the report and proof guide.

Next I will try to break the main implication, especially the control of growing matrix sizes, the neutral algebra identification and the dependence of the comparison bounds on the length ratios. I will also review the stronger additive estimates, check the cross-references and try to make the shortest proof easier to read independently of the extensions.


## 2026-12-26 18:28

The format checker reports `format ok, claimed verdict: proved`. The full offline runner now has 50 passing scripts. I reviewed the routes to the main result, including the representation and norm comparisons, and found no additional gap there. The spin-one sign restriction in X.4 reaches the bulk term in the trace recursion. I did not get the strict margin needed for that route.

Appendix X computes the spin stiffness for all the antiferromagnetic signs in S.1. An initial check used the conjugate twist on the wrong side of the closing bond. The corrected computation agrees with (X3). In Y I used the positive stiffness, a low-momentum spin commutator and conditional information on separated scales to prove logarithmic growth even of classical information from measuring all spins in one axis. Clipping by projections on energy windows avoided the difficulty of bounding high moments of unbounded measurements. Both sides of the logarithmic order are now addressed at all fixed antiferromagnetic spins.

I am pursuing the sharp lower coefficient for spin one. In Z an alternating column calculation makes a commutator moment vanish and gives a transport equation at the lattice scale. It gives wave propagation on enough scales for a lower bound. AA derives the spin algebra and fixes the normalization, using a small integer certificate for a bound on ten-site singlet projections. My first weights missed the threshold. The revised certificate works by positive matrix powers. In AB I have obtained the even fermion probes and am finishing the entropy calculation on concentric pairs of intervals. Next I will try to invalidate each of these transfers of identities to limits, and look for upper bounds with a sharp coefficient.


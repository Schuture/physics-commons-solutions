### 2026-12-26 05:10 UTC, initial result

* Read and rederived attempt B's scalar transfer, separation, and counting steps. Opened the separation source and Pankrashkin's lecture notes. Wrote a multiscale construction in submission/NOTES.md with a hand proof of the lower bound 10^(-254) delta^12 / ceil(100+log(2/delta))^35, all 0<delta<=1/2. This yields every exponent greater than 12. All six test scripts passed.
* Current best checker output is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}. The checker tests only format.
* Large norm alone does not guarantee a simultaneous small cut. The free shear breaks that shortcut. Splitting by singular vectors and gluing on four strips fixes it. Replaced the attempted 40q stopped-probability majorant by 42q after testing.
* Next I will audit the proof, pursue simultaneous gap prescription in one direction and look for a way to reduce the quadratic anisotropy loss. The planned work continues through the deadline.

### 2026-12-26 05:56 UTC, selective phase mirrors

* Current verified submission and checker output unchanged, format ok, claimed verdict proved. The p=12.01 proof is saved separately before more extensive experiments.
* Developed an approach to improving the exponent further by putting independent carrier phases in separate mirrors, reducing the count with sparse dependencies. A uniform frequency grid encounters a square-root density singularity for nearly axial propagation. A variable width grid and independent layer offsets may control this. These possibilities are heuristic pending proof.
* Next I will test the off-resonance estimate and the phase sensitivity of a level between two resonant stacks. Work resumed after the service interruptions.

### 2026-12-26 06:49 UTC, exponent improved to 10 up to logarithms

* The selective phase proof is now written in submission/NOTES.md. It gives every exponent >10, e.g. p=10.01 with c=10^(-11220) for 0<delta<=exp(-500000). The shorter proof with exponent >12 remains in BASE.md. The phase proof uses two sweeps so a phase variable occurs only once on each relevant Dirichlet interval, a normal form to isolate nearby dependences, random offsets to bound low-level counts, and the elementary local lemma.
* The ten small-test scripts passed, including the real phase derivative experiment and 12,000 label tests. The checker still reports {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* Corrected sign conventions in the transfer and energy tests and two limiting couplings in a test. A fixed-width active grid would lose a power near axial propagation. Variable spacing and the offset estimate are needed in this approach.
* Next, test the proof adversarially, investigate finer frequency controls and whether the anisotropy cost can be avoided. The explicit smallness threshold is deliberately very conservative.
 
### 2026-12-26 07:43 UTC, work on a finer frequency scale

* Best formatted submission unchanged. The checker still returns {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}. The best written claim is still every exponent greater than 10, not formally verified.
* Working on a new two-stage choice of controls. A coarse random grating would first bound the number of simultaneous near hits. Much weaker, narrow frequency controls could then eliminate those hits. I derived a candidate partial resampling estimate and a way to distinguish two incident frequencies with weak probes on opposite sides of long spacers. These steps remain heuristic.
* A single uniform fine spacing with constant spacers leaves too many almost coincident levels near a zero of the local wave number. The plan now uses shallow linear ramps and separate treatment of nearly two-dimensional hits. Artificial magnetic permeability via oscillatory electric media also looks difficult because response moments enter several terms simultaneously.
* Next I will check the necessary local counts and transfer inequalities and look for simpler variants. I will retain the existing arguments unless the new one can be fully justified.

### 2026-12-26 09:46 UTC, service interruptions

* Several more outages. Saved the candidate fine-control design in the local workspace. This remains exploratory. Best submission is unchanged, checker format ok with verdict proved.
* Constant spacers have excessive ground-state density. Thin linear ramps might improve this, but the intermediate response must also survive other shifts. A full proof for the new idea is still outstanding.
* I will prioritize the audit of the written result and reproduction material in view of the interruptions, then continue the search for a stronger bound.

### 2026-12-26 10:41 UTC, audit and third harmonic

* Audited the two proofs through the transfer, counting and local event estimates. Found and repaired an unstated truncation needed for inactive gratings in §3.3. The full second correction could involve a resonant third harmonic. Its cubic term is explicitly retained in the error and never divided by a small denominator. Added test_tertiary.py. All eleven scripts passed after the change.
* Checker output remains {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}. Prepared report.md with the present result and its reproduction steps.
* Further outages changed the available time. I will continue testing for errors, look for ways to reduce the quantitative losses and investigate whether a substantially simpler route can improve on the power 10 up to logs.

### 2026-12-26 11:41 UTC, new main bound

* The new hand proof in submission/NOTES.md gives every exponent >9. One example is p=9.01 with the explicit threshold and constant in §1. I retain the p>10 and p>12 alternatives in SELECTIVE.md and BASE.md. All 16 scripts passed. Checker output is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* I used an auxiliary curl operator with three separated spectra, a full-contrast vertical profile with a special treatment of the Brewster point, weak horizontal profiles, and selective phase controls. A gradient change of field and finite-order elimination of electric tensor oscillations give the desired constitutive law. A simpler scheme omitting the gradient change leaves differential terms too large. The numerical comparison of the horizontal momentum derivative caught a sign error in the test.
* The proof still deserves a hostile audit, especially the moment matching, the coefficient truncation and the level counts. Next I will try to tune the separated spectra onto a common energy grid and review the synthesis. The report will be updated for the strongest result.

### 2026-12-26 12:43 UTC, prescribed arithmetic gaps

* I derived a candidate fourth power up to logarithms using one-dimensional finite-gap ODEs, exact periodicity by moving endpoints, and concentration of their trace potential over the resulting polynomial period. This would reach the scalar power two up to logarithms as a byproduct. This is still a plan while I check it. The earlier p>9 result remains the best written proof. Checker output is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* A simpler full-contrast scalar construction would need corrections for the electric polarization terms. Dropping the skew first derivatives after a change by gradients leaves an uncontrolled error. I found a candidate way to produce them with just eight pairs of fast modes.
* Next I will test these identities in small Fourier matrices, test the finite-gap and concentration arguments and develop a complete proof with explicit constants.


### 2026-12-26 13:36 UTC, fourth power with one logarithm

* The new hand proof in submission/NOTES.md gives W_M(delta) >= 10^(-1805) delta^4 / h and W_3(delta) >= 10^(-503) delta^2 / h with h=10000+log(1/delta), all 0<delta<=1/2. The cell estimate for Maxwell is 10^1851 delta^(-4) h in midpoint wavelengths. The earlier proof with a strong vertical direction is preserved in MIXED.md. The new proof is independent. All 21 scripts passed. The checker returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* Exact period adjustment by moving both endpoints improves the initial large-power period estimate. First I obtained a twelfth logarithmic power using eight pairs of fast modes. A cyclic permutation in the determinant proof, and a stronger scalar part in a seven-pair design whose second-order term is rotationally invariant, now reduce this to one logarithm. Corrected an intermediate rescaling in the height estimate and tested the direct global and local maxima argument.
* Simple scalar reflection has two unequal strengths at an oblique angle. Attempts so far to make many directions work with full scalar contrast have not resolved their interaction. I also explored discrepancy bounds for choosing a flatter orbit. Nonlinear dependence on phases obstructs direct use of linear balancing.
* Next I will check a quantitative obstruction to replacing the leading tensor by a scalar, seek further improvements, and continue testing the proof and constants. Updated report.md and the result file.


### 2026-12-26 14:34 UTC, variance under tilts and sharper Maxwell constants

* The new main proof gives W_M(delta) >= 10^(-146) delta^4 / h, h=400+log(1/delta), over 0<delta<=1/2, with cubic side <=10^154 delta^(-4) h. It also gives W_3(delta) >= 10^(-33) delta^2 / h. All 27 scripts passed, including a combined finite Fourier check with all the fast modes and checks of the new variance argument. Checker output is {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* Narrower axial gaps allow us to bound the interaction matrix of the roots in both norms by .95 and to prove a variance estimate by differentiating the roots with respect to exponential tilts. I also used the independence of each skew coefficient of its own differentiation variable, which simplifies the zero-order correction and the treatment of the shifted modes. POLARIZATION.md now proves an obstruction to matching the linear oblique reflection amplitudes in the specified frequency window even for approximate matches. This is a restriction on this strategy only.
* I explored nonlinear discrepancy for choosing a flatter orbit. Freezing large peaks by projection has an uncontrolled second derivative term. Variational arguments based solely on the number of sign changes of a trigonometric polynomial can lose much of its power outside the cutoff. I will pursue other methods of controlling peaks, look at the polarization cost and continue the audit.


### 2026-12-26 15:34 UTC, comparison obstruction and Fourier phases

* Added a separate hand proof in OBSTRUCTION.md of the power-four obstruction under the operator comparison used here, even allowing independent unitary rotations of the polarizations at each momentum. The obstruction uses no grid assumption. It also gives a quadratic upper bound for the separated scalar strategy. This gives no upper bound for unrestricted designs. The complete lower-bound proof in NOTES.md is still the previous fourth power with a logarithm. The checker returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}. The 32 scripts then present passed the full run. A new scale test passed separately.
* I am developing a possible reduction of the logarithm to a single iterated logarithm, using a change of Fourier phases in the first-order factor. I found an exact bounded primitive representation of the centered squared potential and a way to choose phases with enough smoothness for spectral comparison. A direct unweighted norm bound on the change is too large. Small tests of the local power identity, complex momentum estimates, sign selection and weighted inverse comparison passed, after correcting a missing adjoint in the finite matrix test.
* Next I will finish the spectral and signing arguments, audit the result and look for further improvements. The small-contrast refinement in FLATTEN.md remains in development.


### 2026-12-26 16:34 UTC, iterated logarithm and scalar Fourier realization

* Finished the hand proof in FLATTEN.md. For h = 400 + log(1/delta) and delta <= exp(-10^12), it gives W_M(delta) >= 10^(-36) delta^4 / log h and W_3(delta) >= 10^(-17) delta^2 / log h. The main new ingredients are bounds on the local power and modulated primitives, a sign-selection argument with additional constraints on frequency intervals, and a weighted comparison of first-order operators.
* TRIAD.md gives a direct real scalar trigonometric polynomial for the same Maxwell result, with explicit Fourier cutoff. It uses a third-order contribution to synthesize the skew derivative. In the full-range construction I improved the constant to W_M(delta) >= 10^(-86) delta^4 / h and the side bound to 10^94 delta^(-4) h using an exact parity cancellation at third order and sharper dyadic estimates. The new positive window in POLARIZATION.md permits the shorter period. All 37 scripts passed. The checker returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* Independent interval signs on the gap scale have an uncontrolled weighted norm in the spectral comparison. Balancing directly on the angle torus would have to handle nonlinear interactions across many intervals. I will continue to examine these problems and the Fourier realization and will audit the constants and the final proofs.

### 2026-12-26 17:34 UTC, prescribed index and higher moments

* Added MOMENTS.md, which keeps the iterated-logarithm bound with scalar Fourier cutoff 12 B^900 using even midpoint expansions and auxiliary moment correction. A coarse numerical angular mesh was ill conditioned between samples. A larger one passed, and the proof uses a uniform polynomial estimate instead. An earlier attempt to control the quadrature error solely by a matrix norm was insufficient. Estimating its quadratic form on the polynomial solving the system fixed the problem.
* INDEX.md gives a complete Maxwell gap after every integer n >= exp(10^14) at contrast allowance >= 10^26 n^(-1/12) (log log n)^(1/4), with width >= 10^(-840) n^(-1/3) and primitive cubic side <= 10^3 n^(1/3) in midpoint wavelengths. Opposite axial changes produce fine count adjustments. An isolated top level on each axis allows a parity change from splitting the two polarizations. I corrected the estimate for the last momentum block in the count comparison. The full run of 40 scripts passed. The checker returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* I am extending this result to any prescribed lattice, with a weaker index rate. Plain folding only produces multiples of the folding degree. The localization of the special levels instead permits perturbations in individual cubes. A first finite model had an accidental real array when transforming complex phases. After fixing that and removing a floating-point cancellation from a logarithmic scale test, the extra test_lattice.py passed on supercells of orders 4, 5 and 9. Next I will finish the lattice transport, audit the arguments, update the report and rerun all the tests.

### 2026-12-26 17:56 UTC, binary media, exact lattices and final checks

* Finished LATTICE.md. A different choice in each cube of the large cell gives all remainders of the count. For fixed lattice, with free index the bound transfers with factor 1/8. The simultaneous prescribed-index bound is (L1).
* Improved the full-range Maxwell width to 10^(-69) delta^4 / h and the normalized side to 10^79 delta^(-4) h for h = 400 + log(1/delta). The estimates on the filtered oscillations, the mixed cubic terms, the positive four-pole kernel and the allowable inverse error were tightened. The refinement by changing phases now gives 10^(-23) delta^4 / log h with side at most 10^33 delta^(-4) log h for delta <= exp(-10^12). The scalar two-axis version follows with the same bounds as the three-axis scalar result.
* Added BINARY.md. Approximation of both gap endpoints on regular binary subdivisions preserves the count and suffices for the two stated width bounds. Using only the volume fraction in Maxwell would give the wrong limiting coefficient. Cubic symmetry and varying the inclusion size give the required scalar flux. The new small spectral checks include a single-gap ODE background with a supported perturbation, and a binary periodic cell projection for both polarizations. The first version of the new phase test missed a conjugate transpose for complex eigenvectors. Correcting it gave consistent real- and complex-fiber results.
* All 44 scripts passed in the final full run, with corresponding text outputs. Checker output was {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}. It checks only the file format. I rechecked the numbers in Pankrashkin's spectral lectures, added the proof map to NOTES.md and updated the report.
* The remaining work before submission is to check the final copies and claims against each other. The difficult open issues are removal of the iterated logarithm and how to avoid the polarization restriction of matching the separated operator. No universal fourth-power upper bound is claimed.


### 2026-12-26 17:57 UTC, final audit

* Cross-checked the statements and constants in the main notes, report and JSON, the numbered background results at source, all local Markdown links and the script-to-output correspondence. Spelled out the low norm estimate from (37) and the conversion of q and L in §9.2. The final full test run passed all 44 scripts. The checker returned {"valid": true, "level": null, "milestone": "L0", "score": 0, "message": "format ok, claimed verdict: proved"}.
* The strongest hand proof still has an iterated logarithm in the small-contrast estimate. The conditional obstructions leave other Maxwell constructions open. A further approach would require control of both polarizations without matching the separated operator, or an orbit or Fourier phase estimate with no logarithmic loss.

# Live research log

**Current best, 23:31 EST**. Proved target and sharper logarithmic separation. At constant error the adaptive lower bound is c max(√M, M/(√D log(2+M/D))) and the upper has just one additional term M/D. This is a constant-factor law for D ≥ log²(2+M/D), in particular D=√M gives Θ(M^(3/4)/log M). The upper is optimal for full-reset trees for every D. Literal square-root time requires and suffices D=Ω(M). S1 log-free, S2 sharp exponent one even for strict cells, S3 proved. Sharp upper time even with strict S2 cells for D ≤ M^(1−δ) at each fixed δ>0. Confidence lower bound has Mh/(D log²(2+M/D)), with one log saved under complete resets. A deterministic coherent spin needs Θ(Mh) when log(2+h)=O(M²). Parallel Markovian dephasing now has a matching time exponent with sufficient memory. In the range M^(-1/2) ≤ r ≤ M it is M^(2/3) r^(1/3) up to logs, with a log-free lower bound. For r=M^(α+o(1)) in this range with α<1 the qubit exponent at that time up to logs is max(0,(1+5α)/3). Literal square-root time requires and suffices D=Ω(M) and r=O(M^(-1/2)). At fixed positive noise the all-D law is max(M^(2/3),M/log(2D)) up to bandwidth logs. M^(1/3) qubits up to logs are necessary and sufficient for the optimal exponent. For r=M^(-β) at fixed 1/5<β≤1/2, Θ_β(log M) qubits are enough and necessary for optimal time up to logs. No claim of publication priority.

|Referee step|Status after independent rederivation|
|---|---|
|History dilation, clock, stopped paths|correct. A finite grid of continuation effects also handles measurable records|
|(2)–(5) Duhamel, Fourier estimate, leaf approximation|correct|
|(6) exact split|correct, also formalized locally|
|(7)–(9) descent and dimension|correct, including outcomes with zero null mass|
|(10)–(12) recurrence, energy and test|correct. Two logs suffice. A separate stopped-tree argument saves one|
|5 bins, modulation, fast term|correct for the stated promise|
|6 Gaussian and diagonal phase|correct. The exact diagonal, including its algebraic correction, defines the target pulse|
|7 reflections, repetition and batching|correct for arbitrary starting times and at N=1|
|III conditional S3|correct, including continuous records. Also follows from Allen et al. S4|
|diagnostics.py, screen.py|rerun and independently implemented. Same counts and no numerical discrepancy material to the proof|

## Timeline

### 31 December 2026, 21:31 EST

Read both proof formats and the review, ideas, scripts and format checker. Reran both scripts with files/python. Recorded residuals at most 1.02e-15 for the four tree quantities and 1.17e-13 for reflections. The screen returned both expected digests (5,003 records). First goal is a proof with uniform upper and lower envelopes including fully adaptive measurements. Stronger goals are sharp log powers, confidence and Markovian dephasing laws. S1–S3 and the claimed polylog law are intermediate milestones.

## 21:33 EST

**Referee audit**. Equations (2)–(12) correct under finite-instrument closure. For continuous outcomes I can alternatively partition each instrument's outcomes by a finite net of the yes-effects of the remaining experiment on a finite parameter grid, then iterate down the retained finite tree. This bypasses measurable choices in time rounding. Duhamel and the Fourier norm use absolute physical times. The two sums over depths yield the two logs. Part II correct including counter-rotating term, both signs of detuning, and distinction between exact diagonal phase and its asymptotic estimate. S3's stopping argument checks. Independent code reproduced both list fingerprints, Parseval, five tree frequencies plus two more, moment identities, a second tree, S3 and Gaussian phases/reflections. Leakage at large detuning lies below double-precision ODE accuracy. Fixed a Taylor-code index error caught by the initial tests.

**Next goal**. Seek a log-free matching law. Candidate new upper mirrors each rotating transition at negative reference energy. After removing the fast term, a three-state chain per label has a zero eigenvalue for every detuning, giving resonant coupling to the common initial state. Test the lower bound for endpoint logarithms. Also investigate confidence and longitudinal Markovian dephasing.

## 21:42 EST

**Improvement under proof writing**. A paired positive/negative reference with one additional zero level per label gives a log-free upper bound by an exact resonant chain in the rotating frame. The fast term can be discarded by integrating its primitive before changing to the detuning frame. No phase-controlled repetition is needed. To sharpen the converse I tried an energy estimate for the frequency-dependent backward vector. A better method is to stop an analysis block at a large displacement relative to null mass or a large sum over right-half Fourier norms at dyadic midpoints. For the stopped block, expand the error against the additive approximation using an exact prefix and the additive suffix. Suffix costs are square summable by conditioning on midpoint histories. Truncated left halves at a random starting cut only see null inputs. Carleson–Hunt at final leaf coordinates handles arbitrary cut intervals. Expected result is a single log on integrated separation. Checking details, including noisy and confidence extensions.

## 21:43 EST

**Sharper threshold**. On a band of length M choose time slabs of length L = max(1,M/d), force an analysis stop at each boundary, and take exact leaves of length at most 1/L within each slab. The extra exit charge is at most M τ/L ≤ d τ before multiplying by the deviation threshold. This leaves log(2+M/d) instead of log(2+τ) in the active converse. Combined with the new upper bound it pins down literal O(√M) iff D = Ω(M), including arbitrarily slowly shrinking D/M. The global integrated bound is obtained separately with L=τ.

## 21:50 EST

Core noiseless proof now in proofs.tex. The stopped-tree matrix checks passed with residual < 7e-16 (72 displacement exits, 443 charge exits). Long-trial Floquet evaluation of the full, explicitly time-dependent Hamiltonian for 105 cases up to N=37 confirmed nonzero transfer. This is numerical, separate from the residual and primitive estimates. The intermediate draft compiled. A second, independent coherent bound from lifting the phase to an integer Fourier index and filling its negative modes by exterior powers looks log-free with cost d times time. Will give S1 with no logarithms.

## 21:57 EST

Coherent phase-averaged sum rule proved via finite exterior powers, an elementary half-plane overlap inequality and truncation in phase Fourier index. S1 is log-free. For a pure deterministic coherent spin only, a compression/invertibility obstruction for two consecutive filled subspaces gives the M log(1/error) lower bound. The usual matching-cost one-spin protocol uses resets, so no purely coherent upper at high confidence is asserted. General confidence uses complex amplitude continuation and Jensen on null-weighted individual outcomes. A dyadic restart estimate gives M log(1/error)/(D log^3(2+M/D)) in addition to the original bounds and log(1/error). Need further check and noisy model analysis.

## 22:07 EST

**New strongest upper candidate**. Sweep each of N paired references through a subband L=M/N at speed v=c min(1,log(2+L)/sqrt(N)). Use bus strength proportional to v sqrt(N)/log(2+L). The moving zero-energy vector changes sign through resonance while its coupling to the common initial state stays positive. Integration builds a logarithm, matching the improved lower for N at least order log^2(2+L). A correction in the B_j modes cancels the derivative of the moving dark states and another cancels the off-resonant common coupling. The shifted subbands are disjoint, bounding the integrated derivatives independently of N. Need write and double-check. Coherent exterior bound matches also for smaller N. Investigate extension of M/D to adaptive strategies. Two finite Lean files were implemented.

## 22:10 EST

The swept upper proof is now written. It gives a factor-log improvement and matches adaptive necessity for D at least log^2(2+M/D) and the coherent-block lower bound for all D. Next target is S2's sharp log even with a different sign on each basis state in a fixed cell. A chirped modulation with a smooth window has a stationary-phase coefficient ~1/sqrt(K) on its own width-K band and negligible leakage to the other labels. Sweep a small constant width in alias frequency at speed λ/K over order K cells, using alternating reflections to couple just the uniform reference state. N=(ceil log K)^2 labels should suffice. Both Lean files passed strict compilation.

## 22:20 EST

S2 sharp example proved, with all control-frame approximations spelled out. Confidence and dephasing bounds written. Independent code reruns for all original checks, trees, static and swept dynamics completed. The direct and reduced swept evolutions agree in scale at both edges and in the interior. Tectonic and two strict Lean files passed. Completed first literature pass with arXiv metadata agreement and documented rate limits. The first full packet passed the format checker (valid, L0, score 1). Next address remaining low-memory and noise gaps and scrutinize arguments for failure cases.

## 22:34 EST

Replaced the complex-growth estimate for aligned dyadic roots by a single estimate for a run from any leaf boundary, saving a factor of the depth. Optimized the noisy swept width, retaining the one-log gain for sufficiently weak dephasing. Extended the strict S2 family to a worst-case detector at every D ≤ M^(1−δ) by eliminating finitely many harmonics with a real orthogonal transformation. Its three-dimensional skew block retains an exact zero mode. The new cells.py confirms the signs directly and the first two orders numerically. Tectonic builds cleanly. The remaining general gap concerns persistent partial measurements, where conditioning on rare branches can amplify small components. Also investigating the intermediate-noise lower bound.

## 22:45 EST

**Noise breakthrough, proved.** For large registers a weak independent four-level receiver per label with common noise jumps attains T0=M^(2/3) r^(1/3) up to logs in the intermediate regime. The bounded transduction map is a Fourier-smoothed sawtooth. Real states give zero local means. A high-probability bound on total excitation permits restricting the physical implementation to at most O(r T0 log M+log³ M) noninitial labels. The matching exponent uses the backwards yes-effect A, applying a resolvent to obtain a positive carré du champ. Expanding to first order about the null on pieces of length sqrt(rτ) and paying for the extra source dyadically gives M ≤ C(τ^(3/2)/sqrt r + τ log²(2+r)). Ordinary A² initially gave an uncontrolled commutator next to a noncommuting density matrix. The resolvent removes this obstruction. The two noise appendices compile. New numerical tests checked the spin transducer, resolvent, response identity and excitation truncation. Looking for improvements to register costs and confidence.

## 22:51 EST

New sufficient register size with noise. Empty the two auxiliary levels after each detuned pulse and preserve the two-level slow rotation. The conditional expected retained excitation is controlled by a pulse effect with ss and st noise errors second order in r/L, because the first jump out of the initial level cannot reach the retained target. The maximum during all pulses uses backwards telescoping on independent jump signs and a bound for the sum of squared magnitudes. Appendix E gives a tunable tradeoff, with O(log³(2+M)(1+M^(1/3) r^(5/3))) qubits sufficient for the intermediate exponent. Next check this proof and see whether the smaller estimator can be achieved with polynomial-dimensional registers or ruled out.

## 23:00 EST

**New noise-memory converse.** Auxiliary observations of undisplaced Gaussian increments at a common random variance make the integrated symmetric logarithmic derivative cost of the conditional state at any cut O(log(2D)/r). A heat-flow identity gives this even with an unbounded classical record. I first tried conditioning on the ordinary transcript alone, which can leave highly variable conditional Gaussian directions. The extra observations do not affect the actual strategy. On intervals of length r the backward resolvent controls the operator difference on the tangent state. A scalar convex function captures classical innovations. Together they yield M ≤ C τ(log²(2+r)+log(2D)/r²). With the pulsed construction this determines the all-D law at fixed positive r and the time exponent over most varying rates. The new heat and pulse checks reproduce gradient, entropy and leakage scaling numerically. Preparing a third Lean file and reviewing all arguments.


## 23:17 EST

All three Lean files passed strict compilation. Re-ran the original and independent checks, including the 5,003 arXiv records. Added Appendix G with the sharper relative entropy estimate for full resets. An exact prefix/suffix decomposition replaces the product of approximate suffixes in this setting. Appendix H matches the coherent single-spin Mh lower bound for log(2+h)=O(M²) with a swept spin axis. Keeping the fast component in a phase variable gives a gapped family, with iterated projection corrections bounded to finite order. Both new appendices compile. The frame agreement and sampled spectral gaps are numerical only. A further attempt to transport filled phase modes through partial measurements by projecting onto separate outcome sectors left a term in which a particle in a sibling sector pairs with a hole on the retained branch. Neither a sum of the squared projection losses nor the direct Kraus exterior map controls that term by the arguments tried so far.

## 23:25 EST

Added the polynomial-dimension receiver to Appendix I. With a fixed number cutoff in the exterior algebra, the large part of a jump changes excitation count by at most one. The degree-preserving part can be averaged to second order after the auxiliary trace. A second primitive estimate uses a bounded Gram matrix and the fact that the exterior algebra controls a quadratic generator by a Hilbert–Schmidt norm and a trace on each low degree. This avoids accumulating the small tails of the product construction after every jump. The degree bound gives logarithmically many qubits at any fixed vanishing-rate exponent between 1/5 (excluded) and 1/2 (included). A tunable subband version extends the law up to logs to log(2D) at least order log² M/log log M, and up to subpower factors whenever log(2D)/log M tends to infinity. Checked the operator algebra, the pulse coefficient and the sign average on six modes numerically. A final pass will check all numerical commands, formal files, theorem references, and the grading format.

## 23:31 EST

**Final checks.** The noise converse now gives the log-free lower bound c M^(2/3) r^(1/3) at all r>0. On a recent dyadic piece of length at most r/(C log(2+M)), the first variation admits an independent Gaussian score of variance at most 1/(C log(2+M)). Its tail can be paid from a fraction of the binary separation. The remaining log log losses on longer pieces are dominated by the high-rate Gaussian mixture bound where they would matter. Added Corollary 20 on the qubit threshold. The other extension is the confidence calculation, with an extra numerical check of 15,336 small-cost segments, the exact prefix/suffix identity and the full-reset KL chain rule.

Rechecked the original scripts, the independent implementations, the literature fingerprints, the new physical tests and the three Lean files in a clean template with strict warnings. Tectonic built the complete PDF without warnings. Cross-checked all 119 internal labels, 11 bibliography keys, 20 numbered results, local links, 23 claim records and both reports. The checker gives a valid L0 result, format only. The adaptive small-dimension gap, full confidence tradeoff and residual low-memory varying-rate gaps are explicitly left open. No step in the proof rests on numerical extrapolation. No external posting or upload was made.

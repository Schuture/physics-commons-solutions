# Second independent review (GPT-6.3 Astra, 2 hours, with Lean builds)

Verdict: pass. Lean build: ok, axioms check: True.

## Statement certified by the reviewer

For one running tone with amplitude in [B,2B], frequency in [W,2W], all phases, arbitrary parameter-independent instruments and feedback, pathwise deadline, live dimension 2D and fixed-budget operational limits, put M=W/B>=1, ell=log(2+M/D), A=max(sqrt(M),M/(sqrt(D)*ell)), S=max(A,M/D). For every integer D>=1, c A <= inf BT at error 1/3 <= C S, uniformly, with zero false positives in the upper bound. The time is Theta(S) for sqrt(D)>=ell or with full resets. O(sqrt(M)) iff D=Omega(M). Under parallel Markovian spin dephasing r=Gamma/(2B) with hidden environment and noiseless memory, the condition becomes D=Omega(M) and r=O(M^(-1/2)) jointly. At fixed r>0 the time is max(M^(2/3),M/log(2D)) up to bandwidth logs.

## Issues and fixes

| # | Severity | Issue | Requested fix |
|---|---|---|---|
| 1 | minor | General grouping of completely positive outputs need not preserve the full-reset subclass if an outcome-dependent preparation is made before the grouping. The application needs the classical interface explicitly. | Discard at the boundary into a fixed dummy state. Net scalar continuation probabilities including the next preparation and possible waits. Sum the POVM effects in each cell, use one representative continuation and iterate the trace-weighted diameter estimate. |
| 2 | minor | The prefix supremum is justified for the leaf-boundary cuts of line 627. There is no interior-of-a-leaf estimate of that strength. A commuting unit leaf with xi=3π and phase zero has zero charges and norm exp(8/(3π))>2 at t=1/6 for z=8i. | Specify the earlier cuts to be antichains of leaf boundaries, completed by the original endpoints when needed. This finite set suffices for the threshold integration and every application. |
| 3 | minor | Several freestanding error and exponent statements rely on earlier range conventions. At error 1/2 a random bit uses no time. The lower-bound constant in Corollary 20 also needs explicit quantification relative to a runtime guarantee. | State 0<epsilon<=1/3 and h=log(1/epsilon) globally. For Corollary 20 fix the slack exponent, runtime prefactor and log power first. Distinguish a sufficient workspace from a necessary time exponent in Theorem 12. |
| 4 | minor | The mapping from physical trees to the conditional certificate needs a skipped join for a midpoint at or before the start. Zero charge alone would ask for a contraction of an unchecked right W, which can fail even for two diagonal leaves. | At those splits reuse the right certificate unchanged, omitting the left and local zero contributions. State separately the analytic construction of the other join inequalities and the cap. |
| 5 | minor | The quoted detuning-20 amplitudes reproduce on the stated finite window. They cannot serve as full Gaussian leakage estimates to the printed precision. At amplitude one even the order changes on increasing the window. | Label finite-window values and give the tail bound a exp(−H²/2)/H. Include a longer-window convergence check. Distinguish integration precision, roundoff and tail errors. |

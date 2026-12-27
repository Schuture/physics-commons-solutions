# [PC-7284] Solution: Finite-level Markovian plants: DFS, QND and BAE realizability under measurement-based and coherent feedback

### Problem

[PC-7284 · Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7284)

### Which open part does this address?

The results cover finite-level plants under specified input-displacement, direct homodyne and coherent feedback models. **It remains open whether Type-1 input modulation can create BAE for one output when the controller also reads a record that responds to the tested input.** Other open cases include proportional or less regular modulation, constrained homodyne feedback, general Type-1 coherent scattering and unbounded controllers, a full Type-2 coherent BAE test and general nonlinear bosonic plants.

### Earlier submissions this builds on

None

### Result

For finite-level plants with strictly causal input-field modulation ($D_K=0$) and fixed plant-independent controller initialization, the Type-1 BAE no-creation result requires the whole feedback record to be unchanged by $W_g$ whenever $Y_h$ is unchanged. With feedback from $Y_h$ alone, or with additional records independently unaffected by $W_g$ in the closed loop, the open-loop test $h^\top g=0$, $C_h\mathcal R_g=0$ is necessary and sufficient for evasion at the specified directions in a well-posed loop. With $Y_h$ alone, the output carries a plant signal iff $C_h\ne0$. Creation with a responsive auxiliary record remains open.

The separate Type-2 no-creation result tests both $W_1$ and $P_2$ under the smooth-controller assumptions of Theorem 2(4). Theorem 2 also rules out creating plant IO-DFS or strict QND by input modulation under the stated full-output assumptions.

Ideal instantaneous single-port Wiseman-Milburn homodyne feedback with freely tunable $F,H_c$ realizes a QND variable visible in the measured output and nontrivial BAE iff $L$ is non-scalar. A strict logical IO-DFS of dimension at least two is attainable iff some $M_H(\theta)$ has a repeated eigenvalue. A non-normal qubit coupling, including one with nonzero trace, permits measured QND and BAE for every $H$ even with $H_c=0$.

Type-1 coherent feedback can realize a joint logical-qubit IO-DFS or a joint linearly visible QND variable. For one port, finite controller dimension, a well-posed loop and scalar closed-loop scattering, plant-visible BAE against the conjugate input requires an existing nontrivial open-loop BAE quadrature. Type-2 coherent feedback admits positive examples.

### Claim

Partial result

### Materials

The revised argument is in `solution.md`. The checks in `review_checks.py` and `verify_pc007284.py` reproduce `results_summary.json`. References appear in the solution.

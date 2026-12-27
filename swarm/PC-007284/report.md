# Revision report for PC-007284

## Main result

This is a partial result for finite-level Markovian plants. Theorem 2(3) now gives a Type-1 input-modulation test for a record of the tested output, or for additional records that are themselves invariant under the specified input displacement in the closed loop. With strictly causal displacement, fixed plant-independent initialization and well-posed dynamics, the open-loop tests of zero feedthrough and $C_h\mathcal R_g=0$ apply in this class. Whether a responsive auxiliary record can help create BAE for a single target is left open.

For a non-normal single-qubit coupling $L$ and any $H$, Theorem 3(5) constructs ideal homodyne Hamiltonian feedback with $H_c=0$. The measured quadrature is backaction evading and contains a static linearly visible QND signal. The choice of angle includes $a=\mathrm{Re}(e^{-i\theta}\mathrm{Tr}(L)/2)$. With the notation of §4, the scalar condition $\mathbf N\cdot[\mathbf m\times(\mathbf h+a\mathbf n)]=0$ has a solution because its continuous left side changes sign under a half-turn. The offset $2a\,dt$ in the homodyne record also contributes to the feedback when one uses the equivalent traceless coupling. Section 4 checks both descriptions algebraically. The strict IO-DFS obstruction for this qubit remains. Sections 2–5 of `solution.md` give the analytic arguments for the existence and no-creation statements, with their hypotheses. `issue.md` contains the revised platform claim and `RESPONSE.md` the numbered reply.

## Reproduction

From the directory containing the revised scripts, run

```bash
python3 -B review_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B verify_pc007284.py
```

The fast check uses only SymPy. The second command includes those checks and regenerates `results_summary.json`. The tested versions were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0. The fixed seeds are in the script. With only the two scripts present in a clean directory, the full run regenerated the submitted summary byte for byte. The numerical tables and the quoted residuals in §6 agree with that file at the displayed precision. See §6 for the diagnostics and precision limits. The format command from the parent directory is `python3 check.py submission`. A format pass carries no mathematical verdict.

The two-port check gives changes of 1 in the auxiliary record and $1/2$ in the control at unit time. The target changes by 0 with phase actuation or $1/6$ with amplitude actuation. A second example has zero direct feedthrough and an auxiliary response word of norm 2. A separate projection check finds a closed span of rank 3 for two uncoupled damped qubits. Adding $\sigma_z\otimes\sigma_z$ to the Hamiltonian gives a response word of norm 4. In the shifted qubit check the Hamiltonian commutator norm changes from $2\sqrt2$ to 0 with corrected angle $\pi/2$, and the visibility is $4\sqrt2$. These checks use exact matrices. The general derivations and the examples are independently readable in §§3–4.

## Scope and supporting checks

- The Type-2 modulation result uses the conjugate input on the separate probe port. Its proof tracks the controller's output drift and diffusion. For a fixed controller, invariance of modulation in the tested directions is required for preservation.
- Strict invisibility uses the full HP output algebra, arbitrary input states and a controlled displacement dilation. Homodyne visibility is evaluated on the measured quadrature. The multi-port center condition is retained as a sufficient full-output QND test only.
- The higher-dimensional examples with $H_c=0$ now have exact commutant and block checks alongside the floating-point ranks. In §6.2 the commutator equation ranks 8 and 15 for $d=3$ and $4$ leave a one-dimensional kernel in each open loop.
- The coherent DFS and QND constructions use joint observables. The main Type-1 BAE obstruction concerns a finite controller and scalar closed-loop scattering. The Kerr calculation specifies its core and evolution assumptions. The second Type-2 qubit example uses $S=+1$ with the series order written in §5. Both signs are checked in the code.
- The remaining questions also include general proportional and less regular modulation, imperfect or restricted direct feedback, higher-dimensional synthesis without compensation, general coherent scattering and unbounded controllers, full Type-2 coherent BAE criteria and general nonlinear bosonic plants.

## Sources and tools

The supplied problem, issue, review and original solution, verifier and data were compared directly. The following sources were consulted for conventions and scope.

- [Yamamoto, 2014](https://arxiv.org/pdf/1406.6466), especially §§IV–V and Figs. 7 and 9, for the testing and connection choices.
- [Ticozzi and Viola, 2008](https://arxiv.org/pdf/0705.1372), Eq. (22), Eq. (37) and Theorem 5, for the Schrödinger condition and direct feedback generator.
- [Gu, Zhang and Petersen](https://arxiv.org/pdf/2610.30616), especially Theorem 6 and Eqs. (102)–(107), for the finite-level BAE subspace.
- [Zhang and Petersen](https://arxiv.org/abs/1909.03594) and [Dong, Liang and Zhang](https://arxiv.org/abs/2604.24243) for two-level and linear-system context.
- [Gough and James on the series product](https://arxiv.org/pdf/0707.0048), Definition 5.3, and [feedback reduction](https://arxiv.org/pdf/0804.3442), Eq. (13), for the order and signs of the SLH formulas.
- [Gough on controlled flows](https://arxiv.org/pdf/1701.06355), Proposition 6, for the measured output history in the controlled dilation.

The checks use Python, SymPy for exact identities, NumPy for linear algebra and seeded draws, SciPy for matrix exponentials and optimization, and the supplied format checker. Markdown-it-py with the dollar-math plugin and PyKaTeX were used to check the Markdown and equation syntax. They are unnecessary for reproducing the computations.

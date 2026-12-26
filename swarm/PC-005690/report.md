# PC-005690 revision report

## Result

This is a partial answer for the zero-bath-temperature equations with a paramagnetic Gibbs start. Under the weak-side hypotheses in Section 2.2, $T_{cu}\ge2\lambda\chi_W$ for $p=2$. A full one-step response with zero mass between the initial overlap $q_0$ and $C_1$ forces the fixed-time response and memory term to vanish under the assumptions in Section 2.3. The resulting small-$q_0$ limits of $T$ are zero for $p\ge3$ and $2\lambda\chi_W$ for $p=2$. See `STEP_PROOF.md` and the independent scalar enclosures in `step_certificate.py`.

Section 2.4 uses the full response, including early times. With a one-step weak reference, marginal radial reaction and unchanged short-time susceptibility, a bounded deviation at $c=O(q_0)$ with the weighted tail control (17) gives $E_W-E=O(q_0^s)$. A positive deficit with $\beta_{cu}>X_{\rm mg}$ or a positive separation of moments gives a two-sided order bound. If both observables have leading power laws, $\nu=s\eta$ follows under these assumptions. The required memory is given by (19). There is no prediction for the coefficient. Two manufactured $2+3$ densities give scaled gaps tending to $0.2000$ and $0.3375$ at the same limiting inverse temperature. A signed deviation yields a higher-order gap. These tests check the algebra only.

The numerical comparison at $(2+5,1/2)$ and $T=0.96$ gives $E(10^4)=-1.70171421$ and $E_W=-1.70138544$. It concerns the continued equations outside the paramagnetic Gibbs regime. For $(2+3,1/2)$ at $T=1.06>T_d$, there is a finite-time deficit in the paramagnetic regime. The numerical comparisons have no certified discretization bound. Section 3.3 separates response below the proposed step, total susceptibility and memory, and retains the finite-time radial-reaction correction.

## Reproduction

Run these commands from the folder containing `solution.md`. Output defaults to `repro_out`. Use a fresh `OUT_DIR` for each integration study.

```bash
bash run_all.sh --audit
python3 step_certificate.py --fractions
OUT_DIR=repro_short bash run_all.sh --short
OUT_DIR=repro_case bash run_all.sh --case p25_096_N256_du04
OUT_DIR=repro_full bash run_all.sh --full
```

The audit re-evaluates the one-step reference, exact interval bounds, manufactured moments and the saved finite-time data. The direct fraction check repeats the bounds with a second arithmetic implementation. The short check compiles both solvers and tests uniform time-step refinement. The three uniform energies at $t=20$ give a difference ratio of $3.923$ and an extrapolated value within $2.90\times10^{-5}$ of the mapped integrator. The pure two-spin comparison at $t=10^4$ has energy error $5.00\times10^{-6}$. Full integrations can take substantially longer. `cases.tsv` and `data/README.md` specify the parameters, data columns and limits on interpretation.

The numerical tools were Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and GNU C++ 11.4.0 in C++17 mode. Python's integer and `fractions.Fraction` arithmetic implement the exact tests. The provided format checker evaluates file presence, length and JSON syntax. It does not check the physics.

## Sources consulted

- The supplied problem, issue, two review requests, submitted analysis, programs, data and earlier platform record.
- [Folena, Franz and Ricci-Tersenghi, arXiv:1903.01421v3](https://arxiv.org/html/1903.01421v3#A5) and [PDF](https://arxiv.org/pdf/1903.01421v3). Eq. (10) and Appendix E Eq. (22) give the first overlap balance. Only Eq. (24) is the additional empirical overlap rule. The PDF numbers are (E1) and (E3). Appendices A, C and D give equilibrium, initial response and one-step equations.
- [Lang, Sachdev and Diehl, arXiv:2504.06849v2](https://arxiv.org/pdf/2504.06849v2). Finite-temperature equations, Table I and Supplemental Fig. S2. Their quoted $0.9230(2)$ is a published comparison value.
- [Lang, Citro, Leuzzi and Ricci-Tersenghi, arXiv:2608.20623](https://arxiv.org/pdf/2608.20623). Random-start weak-glass inputs.
- [Citro and Ricci-Tersenghi, arXiv:2504.12367](https://arxiv.org/abs/2504.12367) and [DYNAMITE, arXiv:2604.06309](https://arxiv.org/abs/2604.06309). Numerical context.
- [Crisanti and Leuzzi, cond-mat/0505748](https://arxiv.org/pdf/cond-mat/0505748#page=4). Paramagnetic stability condition in Eq. (21).

The arXiv records, HTML and PDFs were checked using web search and document viewing. No external solver output was used for the recomputations.

## What remains open

The finite-temperature dynamics have yet to determine $T_{cu}$, validate the response hypotheses, or establish the existence and leading forms of the two singularities. The individual exponents, their dependence on the mixture and continuity in $\lambda$ remain open here. Symmetry-broken equilibrium initial conditions are outside this calculation. A finite-time overlap, a fitted step, or a small residual of the initial identity does not resolve these issues.

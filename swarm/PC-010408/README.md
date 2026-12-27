# PC-010408 · Qubit 2-local Hamiltonians

**Partial result.** For every $n\ge8$ the spectral map is generically regular and the Hermitian isospectral fiber has finitely many local-unitary orbits for almost every input. The bound $C_n$ is not computed. For $n\ge n_0=81543253623723888189046716461210896107110400$, Theorem 1 also gives a special instance with one Hermitian equivalence class at finite hierarchical parameters. Generic uniqueness is still open.

With Pauli spin sums $S_k=\sum_{i=1}^k\sigma_i$, $S_z=\sum_{i=1}^n Z_i$, take
$$
H_{\rm GT}=M(S_z^2-nI)+\alpha(S_n^2-3nI)+\beta_0 S_z+
\sum_{k=3}^{n-1}\beta_k(S_k^2-3kI).
$$
Fix $\beta_0,\beta_3>0$. Choose $\beta_4,\ldots,\beta_{n-1},\alpha,M$ successively, each sufficiently large given the preceding choices. The proof supplies existence of finite thresholds, without a numerical recipe for them. Equivalence allows local unitaries, site permutations and product-basis transposition. This instance has a continuous stabilizer and repeated eigenvalues. It does not establish uniqueness against complex partners or on a set of positive measure.

## Guide

- [solution.md](solution.md) contains the proofs. For the finite-parameter argument, see the cluster trace estimate (1), Step 2, Step 4 including (11)–(14), and Steps 5b–5c including (15)–(16).
- [result.json](result.json) records the claim and limitations. [issue.md](issue.md) gives the revised issue text, and [RESPONSE.md](RESPONSE.md) addresses review item 1.
- [cert_finite_scales.py](cert_finite_scales.py) checks the rational identities symbolically and tests their coefficients using exact matrices at small sizes. The small-size checks do not establish the uniqueness theorem on their own.
- [cert_n8_regularity.py](cert_n8_regularity.py) verifies the two finite-field certificates used by Theorem 2. Its extra interval and floating-point diagnostics are supplementary.
- [cert_cpr_and_dualities.py](cert_cpr_and_dualities.py) verifies the size inequalities and algebraic examples and includes separate numerical checks.

## Reproduction

From this folder use Python 3 with NumPy, SciPy, SymPy and mpmath. The tested versions are in [requirements.txt](requirements.txt). With these dependencies installed, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 cert_finite_scales.py
python3 cert_n8_regularity.py
python3 cert_cpr_and_dualities.py
```

Run without optimization so that assertions execute. Each script writes the corresponding JSON beside the script. Exact rational outputs are strings where needed. The final digits of floating-point diagnostics may depend on the numerical libraries.

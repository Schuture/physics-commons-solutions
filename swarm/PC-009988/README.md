# PC-009988 — Limits on some bounded-degree gadgets for constant-temperature quantum Gibbs sampling hardness

This folder contains a partial-result submission for **PC-009988** (*Approximate classical sampling hardness of constant-temperature bounded-degree quantum Gibbs states*).

## Scope and open question

Theorem 1 and Corollary 1 of **Hayakawa** ([arXiv:2612.31234v1](https://arxiv.org/abs/2612.31234v1)) already establish classical sampling hardness at total-variation (TV) error `0.1` (hence also at inverse-polynomial error such as `1/(10n)`, in that a uniform polynomial-time classical sampler would imply `Promise-BPP = Promise-PostBPP`, `NP ⊆ BPP`, and a polynomial-hierarchy collapse) for bounded-degree zero-field Ising models at fixed temperature `β = 1` with two-local signed unit couplings when the Hamiltonian instance is supplied as input. That reduction provides neither efficient quantum preparation of the Gibbs states nor hardness for a single prescribed `H_n` generated from `1^n` alone.

The version treated as open in this submission adds the requirement of **efficient quantum preparation** of the Gibbs states alongside classical sampling hardness at `1/poly(n)` TV error at fixed locality, degree, and temperature (an additional condition beyond the posted statement; we also make no claim to settle the single-prescribed-`H_n` reading). Within this setting, we analyze specific bounded-degree gadgets and transversal-CCZ CSS codes; no efficiently quantum-preparable hard family is constructed, and bounded-degree classical collective encodings are not ruled out in general.

## Summary of results

- **Theorem N1** (`solution.md`, Section 2): For diagonal `H_0` (`‖h_a‖ ≤ 1`, locality `≤ k_0`, site `i` in `d_i ≤ Δ_0` terms) and `U = U_L ⊗ I_F`, any estimator of a specified **individual physical data input bit** `x_i` (before `U_L`) from the flags and even all other data inputs has error `≥ (1 + e^{2β d_i})^{-1} ≥ (1 + e^{2β Δ_0})^{-1}`. For conjugated one-site terms of an invertible binary linear encoder with inverse column weight `c_i`, the bound is `(1 + e^{β c_i})^{-1}`, and for IQP readout there is a coupling with independent flips at rate `p = (1 + e^{2β Δ_0})^{-1}` on an independent set of size `≥ ⌈|L|/(Δ_0(k_0 − 1) + 1)⌉`. N1 does **not** bound decoding error for a collective logical bit or rule out bounded-degree classical encodings in general, as illustrated by an exact `4 × 4` degree-4 ferromagnetic Ising torus check at `β = ln 2` (flag-majority error `5267571451109378/39645684046108565506 ≈ 0.0001328662 < 1/257 ≈ 0.0038910506 ≤` optimal physical-spin error `≈ 0.0052827830`).
- **Theorem N2** (`solution.md`, Section 3): Structural constraints on IQP circuits whose ideal outputs are supported in a binary linear code `C_X`, where `s = max_i |N(i)|` is the maximum phase neighborhood size, with Corollaries 2a–2c covering classical distance `d(C_X) > s + 1` (or `> s` for `θ_S ∈ πZ`, `S ≠ ∅`), CSS logical distance `d_Z^{log} > s` (for `θ_S ∈ πZ`, `S ≠ ∅`), and quadratic sign phases (factoring the quadratic phase matrix `Q = H_Z^T M H_Z` with stabilizer output supported within a single coset `c_0 + C_Z^⊥`).
- **Theorem 3** (`solution.md`, Section 4): For CSS codes encoding one logical qubit per block with transversal CCZ on a 3-uniform hypergraph, pre-gate Pauli errors whose propagated diagonal support is corrected by the block decoder produce zero decoded TV change (verified on all 64 one-coordinate Pauli patterns for the `[[15,1,3]]` Reed–Muller code, versus TV `7/32` for a two-coordinate control); maximally mixed logical inputs yield uniform output; and for any `k`-local Hamiltonian `H_i` on one block, `|+_L⟩` and `|−_L⟩` have equal low-order local moments `⟨+_L|H_i^j|+_L⟩ = ⟨−_L|H_i^j|−_L⟩` for integers `j ≥ 0` with `jk < d_X^{log}`.
- **Theorem N4** (`solution.md`, Section 5): For any `H` with `‖h_a‖ ≤ 1` and degree `≤ Δ` (including noncommuting terms), every rank-1 projector on `t` qubits has Gibbs probability `≥ 2^{-t} e^{-2β t Δ}` (minimum eigenvalue-to-bound ratio `≈ 1.641176` across 195 reduced-state checks for `t = 1, 2, 3`). This is an **explicit-constant version** of the known qualitative local-marginal lower bound in **Bakshi, Liu, Moitra, and Tang** ([arXiv:2310.02243v2](https://arxiv.org/abs/2310.02243v2), Corollary 2.14, *"No small local marginals"*).

## Files and reproducibility

- `solution.md` — full proofs, scope notes, finite-check descriptions, and references.
- `result.json` — structured summary of the partial-result claim, open version, closest prior results, and verification summary.
- `verify_pc009988.py` — reproducible finite checks (Python 3.10+ with NumPy).

Run the finite verification checks (without `-O`, so assertions execute) with:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 verify_pc009988.py
```

## Sources used

- Ryu Hayakawa, *Postselection in Thermal Correlations: The Sign of Spin Influence in the Ising Model at Fixed Temperature*, [arXiv:2612.31234v1](https://arxiv.org/abs/2612.31234v1) (Theorem 1 and Corollary 1).
- Ainesh Bakshi, Allen Liu, Ankur Moitra, and Ewin Tang, *Learning quantum Hamiltonians at any temperature in polynomial time*, STOC 2024, [arXiv:2310.02243v2](https://arxiv.org/abs/2310.02243v2) (Corollary 2.14, *"No small local marginals"*).
- Joel Rajakumar and James D. Watson, *Gibbs Sampling gives Quantum Advantage at Constant Temperatures with O(1)-Local Hamiltonians*, Quantum 10, 1981 (2026), [arXiv:2408.01516v4](https://arxiv.org/abs/2408.01516v4).
- Jon Nelson, Joel Rajakumar, Chao Yin, Yifan F. Zhang, and Michael J. Gullans, *A polynomial-time classical sampler for noisy quantum circuits from statistical mechanics*, [arXiv:2610.00548v2](https://arxiv.org/abs/2610.00548v2).
- Allan Sly and Nike Sun, *The computational hardness of counting in two-spin models on d-regular graphs*, FOCS 2012, [arXiv:1203.2602v1](https://arxiv.org/abs/1203.2602v1).
- Richard M. Karp and Richard J. Lipton, *Some connections between nonuniform and uniform complexity classes*, STOC 1980, pp. 302–309; and Jin-Yi Cai, [*The Karp–Lipton theorem*](https://pages.cs.wisc.edu/~jyc/02-810notes/lecture10.pdf), CS 810, Lecture 10, Theorem 1.

## Closing note

For Theorems N1, N2, and 3, our literature search did not locate prior statements in these exact forms, and we make no priority claim. **Theorem N4 is explicitly excluded from that statement**: N4 is an explicit-constant version of the known qualitative local-marginal lower bound in Bakshi, Liu, Moitra, and Tang ([arXiv:2310.02243v2](https://arxiv.org/abs/2310.02243v2), Corollary 2.14, *"No small local marginals"*), and Section 5 of `solution.md` shows how Corollary 2.14 specializes to local rank-1 projectors. On the sampling-hardness question itself, Theorem 1 and Corollary 1 of Hayakawa ([arXiv:2612.31234v1](https://arxiv.org/abs/2612.31234v1)) already establish classical sampling hardness when the bounded-degree Ising instance is supplied as input; the open version pursued here additionally requires efficient quantum preparation of the Gibbs states.

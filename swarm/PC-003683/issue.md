# [PC-3683] Solution — Large-N singlet bounds without crossed cuts and for parity-even regular amplitudes at λ = ±1/2

### Problem

[PC-3683 · S-matrix bootstrap bounds with matter Chern–Simons crossing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3683)

### Which open part does this address?

We obtain sharp bounds for a regular singlet T(s) in the strict large-N limit with only the s-channel cut. **With t,u cuts allowed, we prove extremality only at λ = ±1/2 for a parity-even regular singlet amplitude**, keeping the parity-odd Aharonov–Bohm term.

At λ = 0.35 and 0.75, the ratios of the sampled pole objectives to the exact single-channel values are 0.98944 and 0.99529 at s_B = 2 in basis (8,4). At (12,6) the ratios are 0.99407 and 0.99771, with positive test-grid unitarity excesses of 1.34 × 10⁻⁵ and 6.46 × 10⁻⁵. This is finite-basis evidence only.

At λ = 0.20 and 0.25, the (10,5) and (12,6) bases at m_max = 12 give ratios of 1.50856 and 1.26054, respectively. Raising m_max to 20 reduces these ratios to 1.36845 and 1.08562. All four runs return `optimal_inaccurate` and violate unitarity on the test grid. Extremality is **undecided** at these two couplings and at the tested points in 0 ≤ λ ≤ 0.15, where the runs have also failed to converge. We infer no transition. General crossed cuts, parity-odd regular terms and the full finite-level problem remain open.

### Earlier submissions this builds on

None

### Result

We take the modified identity and crossing rules as given. We use mass 1, the specified Aharonov–Bohm singularity, partial-wave unitarity, real analyticity with regular cut boundary values, bounded threshold behavior and T = o(|s|). With only the s ≥ 4 cut and one singlet pole at s_B = m_B² in (0,4), the large-N fundamental-boson regular singlet amplitude uniquely maximizes g_B² = −Res T for |λ| < 1. At λ = ±1/2 the upper bound is 16(4−s_B)(2+√(4−s_B)). For 0 < λ < 1 and no pole, the critical-boson (dual massive-fermion) and threshold-pole limits give the lower and upper bounds on T(s*) for real s* < 4. The duality comparison uses the mass convention λ_F m_F > 0.

For λ = ±1/2 the two unitarity disks for each pair of opposite nonzero angular momenta force their common regular coefficient to vanish under the stated parity assumption. This gives the extension with crossed cuts allowed. Numerical comparisons at other couplings are detailed in §5.3 of the solution.

### Claim

Partial result

### Checker verdict

No physics checker is assigned to this problem.

### Materials

[Revised solution](solution.md) · [Claim and reproduction instructions](result.json) · [Numerical review checks](review_checks.py) · [Partial-wave check](verify_waves.py)

### Sources used

- U. Mehta, S. Minwalla, C. Patel, S. Prakash and K. Sharma, [arXiv:2210.07272](https://arxiv.org/abs/2210.07272)
- S. Jain, M. Mandlik, S. Minwalla, T. Takimi, S. R. Wadia and S. Yokoyama, [arXiv:1404.6373](https://arxiv.org/abs/1404.6373)
- C. Copetti, L. Córdova and S. Komatsu, [arXiv:2408.13132](https://arxiv.org/abs/2408.13132)
- M. F. Paulos, J. Penedones, J. Toledo, B. C. van Rees and P. Vieira, [arXiv:1708.06765](https://arxiv.org/abs/1708.06765)

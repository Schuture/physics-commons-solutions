# PC-14495: Axion strings from D-brane inflation: orientifold charge channels, an explicit CY3 orientifold, and slow-roll and tadpole limits

For D(3+2k)–anti-D(3+2k) annihilation, orientifold parity implies that in smooth O3/O7 models unwrapped D3–anti-D3 strings (F1, D1, (p,q)) couple to no massless 4D two-form, while wrapped D5 and D7 pairs, and fractional D3 pairs in Z_2-image orbifolded throats — where axionic fractional strings were already described by Copeland, Myers, and Polchinski (arXiv:hep-th/0312067, Sec. 3.2.3) — give candidate axion-charged strings under stated homology and un-Higgsing conditions (with our analysis adding the unified O3/O7 vs. O5/O9 classification, the condition that Standard Model and residual fractional branes sit outside the inflationary throat, and the global tadpole obstruction below). In an explicit smooth Gao–Shukla O3/O7 orientifold (GS 4.3b, χ = −224, χ(O7) = 48, N_O3 = 0) an odd C2 axion stays un-Higgsed after D7–anti-D7 annihilation if spectator D7 stacks are σ-invariant. The slow-roll failure of unwarped brane–antibrane inflation already follows in substance from the known compact-space ("jellium") estimate η ≃ −2/d_⊥ (arXiv:hep-th/0311207, Eq. (1), and arXiv:hep-th/0308055 App. A / arXiv:hep-th/0207178; d_⊥ = 2 gives the symmetric two-brane antipodal value −1); embedding this in GS 4.3b with the exact round-P^1 sphere Green function V = V0[1 + (g_s/2π) ln sin(θ/2)] adds the explicit odd-axion scales, the global proof that N = −2 ln cos(θ/2) + const is unbounded near the antipode while η = −1/(2 sin²(θ/2)) ≤ −1/2 everywhere (η_rel ≤ −1 for symmetric two-brane motion; metric-independent Tr(η) = −1 / −2), and exact beyond-slow-roll antipodal hilltop tilts n_s = 4 − √15 ≈ 0.127 (4 − √21 ≈ −0.583 symmetric; slow-roll n_s ≤ 0), far below observation. For channel (iii)'s Z_2-image pair of warped throats under the benchmark filters of arXiv:2611.08491 (g_s M² ≥ 46 and ρ > 7.6530, forcing MK ≥ 168.09 per throat), the two throats carry covering-space flux 2MK ≥ 336.17 (2MK ≥ 384 at the first discrete g_s = 0.2 survivor MK = 192). In the covering-space normalisation the general smooth SO(8) O3/O7 budget is N_D3 + N_flux ≤ (χ(O7) + N_O3)/2, requiring χ(O7) + N_O3 ≥ 4MK ≈ 672.34 (≥ 673 continuously, ≥ 676 for integer MK ≥ 169; covering-space budget ≥ 384 and χ(O7) + N_O3 ≥ 768 for MK = 192), which reduces to χ(O7) ≥ 4MK when N_O3 = 0 (no O3-planes).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-14495

Limits: No global flux vacuum is constructed, and the explicit orientifold has an unstabilized fiber modulus, never achieves slow roll in its unwarped form (forcing n_s far below observation despite unbounded classical e-folds near the antipode), and gives string tensions (about 2–4×10⁻⁷ at V0 ~ 10⁻¹⁷ M_P⁴) above stable-string PTA bounds. The warped channel is conditional on an unconstructed large-tadpole orientifold hosting a Z_2-image pair of deformed orbifolded throats, and the tadpole bound is specific to the benchmark and filters of arXiv:2611.08491.

## Reproduction

Run on 1 CPU core (< 1 GB RAM, ~10–15 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_pc014495.py
```

Files:
- `solution.md`: complete analytic derivation, orientifold audit, stability-wall theorem, and references.
- `verify_pc014495.py`: reproducible symbolic and numerical verification script generating `results.json`, `classification_table.csv`, and `stability_wall_benchmarks.csv`.
- `result.json`: structured summary of the partial result, prior work, verification, and open questions.

# PC-008094: Partial result on F-theory axion cooling from a closed-string estimate and a local four-stack model

**Claim:** Partial result. A weakly curved compact F-theory example with stabilized moduli, fluxes, tadpoles, a controlled axion potential and an acceptable total cooling rate remains open. **No benchmark is shown to evade SN1987A cooling.**

## Summary of results

For a pure closed-string $C_4$ direction with the tree-level metric and no heavy-mode projection, the assumed leading curve metrics give $\lvert C_{auu}^0+C_{add}^0\rvert\leq 1/\pi$ **in the large-volume limit** for the $\mathbb P^2$ and $\mathbb F_n$ cases of §2.2. In 400 small toric examples ($h^{1,1}=5$–$28$; 883 negative NHC candidates and 2,350 feasible $t_C=1$ slices), the largest sampled large-volume curve ratio on the selected negative divisors is 1. These checks leave general divisors and large $h^{1,1}$ open.

Adapting the four-stack $U(3)\times U(2)\times U(1)^2$ charge assignment, four Higgs doublets and generation-dependent Peccei–Quinn symmetry of [Ibáñez, Marchesano and Rabadán](https://arxiv.org/abs/hep-th/0105155) (Tables 1 and 3 and footnote 6, in the equivalent $b\leftrightarrow b'$ orientation) in a local $\mathcal N=1$ D7-stack ansatz—by flipping one lepton doublet ($L_3$: $b\to d$ to $b'\to d$) and adding the $U(2)_b$ conjugate antisymmetric singlet $\bar\Phi$ ($b'\to b$, $n_A=-1$)—yields the M1 pattern, shifting $E_{\rm PQ}/N_{\rm PQ}$ from $-4/3$ to $2/3$ and modifying the $U(1)_b$ anomalies and Green–Schwarz shifts (§3.1). With assumed diagonal kinetic terms, the direct sum is 0.95756 for B3 (72.8 meV) and 0.97568 for B2 (96.2 meV). The QCD axion’s vacuum $(c_p,c_n)$ is $(-0.02071,-0.01139)$ for B3. The residual field $A=\mathrm{ALP}_1$ shares the top-Yukawa running but has no gluon subtraction, giving $(0.44335,-0.02571)$ per unit open phase in vacuum and $(0.33611,0.08153)$ at the temperature peak.

| Derivative diagnostic | B3 (72.8 meV) | B2 (96.2 meV) |
|---|---:|---:|
| Vacuum, relative to $3.6\times10^{-19}$ | 1.063 | 1.094 |
| Peak with $A$ fixed at evolved vacuum values | 1.079 | 1.109 |
| Peak with both species in medium (default) | 0.749 | 0.780 |
| Conservative proxy | 1.256 | 1.397 |
| Shell sum / vacuum KSVZ(15 meV), without $np$ | 0.588 | 0.626 |
| Same shell comparison with schematic $np$ | 0.276 | 0.290 |

The first four rows compare the sum of squared nucleon couplings for both species with $3.6\times10^{-19}$. The conservative proxy scales only the QCD vacuum contribution by its medium-to-vacuum shell ratio without $np$. With in-medium couplings for both species, only B2, B3 and B6 have a peak ratio below one; none of B1–B6 has a vacuum, fixed-ALP peak or conservative ratio below one.

The last two rows are schematic derivative shell sums using both particles in medium. Without $np$, B2, B3, B4 and B6 are below the vacuum KSVZ(15 meV) reference; with schematic $np$, all six are below it. Freezing $A$ at its evolved vacuum values changes only the latter set, removing B5.

The tree-level shift-symmetry-breaking interaction survives derivative cancellation. [Springmann, Stadlbauer, Stelzl and Weiler](https://arxiv.org/pdf/2410.19902v2#page=4) obtain $f_a>1.1^{+0.4}_{-0.6}\times10^8$ GeV or $m_a<53^{+73}_{-13}$ meV at 68% C.L. B3 ($7.83\times10^7$ GeV) and B2 ($5.93\times10^7$ GeV) are beyond the central limit but within its quoted uncertainty. Rescaling their published LO+NLO normalization gives $L/L_\nu\simeq1.97$ for B3 and $3.44$ for B2 at one second. Because its stellar profile and reference luminosity differ from those of the schematic shell estimate, these ratios cannot be added. **No benchmark is shown to evade SN1987A cooling.**

## Files

- [solution.md](solution.md) — full technical write-up, derivations, IMR comparison, tables and scope.
- [result.json](result.json) — structured summary of the partial claim and diagnostics.
- [issue.md](issue.md) — synchronized issue summary.
- [report.md](report.md) — revision summary, reproduction steps and sources.
- [analyze_ftheory_axion.py](analyze_ftheory_axion.py) — full calculation regenerating [results_data.json](results_data.json) from [toric_paths.json](toric_paths.json).
- [verify_results.py](verify_results.py) — independent standard-library verification of the IMR comparison, 64-entry cubic anomalies, RG running, photon/electron couplings, matching, shell sums, shift-breaking rescaling, claim fields and trial 232 LP certificate.
- [tables.py](tables.py) — verifies all 17 solution tables, `issue.md`, `README.md`, `result.json` and `report.md` against `results_data.json`.

## Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_ftheory_axion.py
python3 verify_results.py
python3 tables.py
```

Add `--verify-paths` to `analyze_ftheory_axion.py` to regenerate and check all 400 toric blow-up histories from seed 2026, or `--matching-only` to check Parts 2 and 3 quickly without rewriting `results_data.json`.

## Primary sources

- [Fallon et al., A Supernova Constraint on F-theory](https://arxiv.org/abs/2606.14575)
- [Chen, Lou and Wang, F-theory QCD axions](https://arxiv.org/abs/2605.03963v4)
- [Benabou et al., axion–matter couplings](https://arxiv.org/abs/2609.20911v3)
- [Ibáñez, Marchesano and Rabadán, Standard Model at intersecting branes](https://arxiv.org/abs/hep-th/0105155)
- [Di Luzio et al., Astrophobic Axions](https://arxiv.org/abs/1712.04940)
- [Di Luzio et al., finite-density effects](https://arxiv.org/abs/2410.04613v2)
- [Springmann et al., shift-symmetry breaking](https://arxiv.org/abs/2410.19902v2)

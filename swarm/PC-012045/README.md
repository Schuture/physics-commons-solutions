# PC-012045: Normal-state γ hole pocket in pressurized bulk La₃Ni₂O₇

**Verdict: Partial result.** This directory contains the writeup, solvers, numerical outputs, verification scripts, and figures studying the zone-corner ($M = (\pi,\pi)$) crossing of the $d_{3z^2-r^2}$ bonding band in paramagnetic two-orbital ($e_g$) bilayer Hubbard models of pressurized La₃Ni₂O₇ at $n = 3$ electrons per Ni dimer. Whether the actual pressurized bulk crystal hosts a normal-state γ pocket remains open.

## Summary of results

At the reference interaction $U = 3.7$ eV, $J = 0.6$ eV ($U' = U - 2J = 2.5$ eV) and inverse temperature/smearing $\beta = 145\text{ eV}^{-1}$ (about 80 K), the sign diagnostic at the zone corner is $D_M = T_z^+(M) + \operatorname{Re}\Sigma^{\mathrm{lat}}_{z_+}(0) - \mu$ (with RISB quasiparticle maximum $E_M^{\mathrm{QP}} = Z_{z_+} D_M$).

### Two-site and single-site RISB (96×96 mesh)

On the 96×96 mesh, two-site RISB for Luo et al. hoppings (L) gives $D_M = -0.035$ eV (-0.03547 eV; γ absent) without subtraction and +0.095 eV (+0.09515 eV; γ present) with self-consistent Hartree–Fock (`hf_sc`) subtraction, while Table-1-truncated Sakakibara et al. hoppings (S) give $D_M = -0.078$ eV (-0.07814 eV; γ absent) even with `hf_sc` subtraction:

| Model and solver | Subtraction | $D_M$ (eV) | $E_M^{\mathrm{QP}}$ (eV) | γ in QP model |
|---|---|---:|---:|---|
| Luo et al. (L), single-site | `none` | +0.15545 | +0.10623 | yes |
| Luo et al. (L), dimer | `none` | -0.03547 | -0.02561 | no |
| Luo et al. (L), dimer | `hf_bare` | +0.08120 | +0.05585 | yes |
| Luo et al. (L), dimer | `hf_sc` | +0.09515 | +0.06529 | yes |
| Sakakibara Table 1 only (S), dimer | `none` | -0.22795 | -0.17338 | no |
| Sakakibara Table 1 only (S), dimer | `hf_sc` | -0.07814 | -0.05942 | no |

- Across the ten sampled single-site L points from $U = 0$ to $5.0$ eV at $J = (0.6/3.7)U$ without subtraction, $D_M$ stays positive throughout.
- Refining the mesh from 96×96 to 128×128 shifts $D_M$ in L (`none`, `hf_sc`) and S (`hf_sc`) by at most 0.54 meV (see `solution.md`, section 2).

### Exact-diagonalization cluster DMFT ($n_k = 32$, $\beta = 145\text{ eV}^{-1}$)

**The +0.070 eV cluster-DMFT estimate with self-consistent Hartree–Fock (`hf_sc`) subtraction is indicative only and does not independently confirm that γ is present.**

In $(x_+, z_+, x_-, z_-)$ spatial bath order, the `(1,2,1,2)` six-bath run gives $D_M = -0.0605$ eV without subtraction ($n_{\mathrm{imp}} \approx 2.72$) and +0.070 eV (+0.06985 eV, $n_{\mathrm{imp}} = 2.59$ against a lattice target of 3) with `hf_sc` subtraction. However, the sign depends on the bath layout at the same stopping tolerance ($r < 10^{-3}$ eV): the four-bath `(1,1,1,1)` run gives -0.121 eV (-0.12105 eV) and another six-bath layout `(2,1,2,1)` gives -0.096 eV (-0.09649 eV, a shift of 0.16634 eV). A balanced eight-bath `(2,2,2,2)` `hf_sc` test gives +0.068 eV (+0.06778 eV seeded from `(2,1,2,1)`; +0.06774 eV seeded from `(1,2,1,2)`), but only in a single-state ground-state approximation that omits thermally relevant states (the closest competing sector lies 8.65 / 8.66 meV higher, leaving the tracked state with 48.3% of the restricted 21-sector thermal weight) and does not establish the thermal sign.

| Subtraction | Bath | Regime | $D_M$ (eV) | Residual (eV) | $n_{\mathrm{imp}}$ (target 3) | Qualification |
|---|---|---|---:|---:|---:|---|
| `none` | `(1,2,1,2)` | thermal | -0.0605 | 0.00094 | ≈2.72 | passes iteration test only |
| `hf_sc` | `(1,1,1,1)` | thermal | -0.12105 | 0.000957 | 2.48116 | negative sign |
| `hf_sc` | `(1,2,1,2)` | thermal | +0.06985 | 0.000848 | 2.58656 | indicative only; large $x$ fit loss and $n_{\mathrm{imp}}$ deficit |
| `hf_sc` | `(2,1,2,1)` | thermal | -0.09649 | 0.000915 | 2.87466 | opposite sign at same six-bath size and tolerance |
| `hf_sc` | `(2,2,2,2)` | single-state | +0.06778 / +0.06774 | 0.000439 / $1.10\times 10^{-6}$ | 2.82212 / 2.82226 | seeded from `(2,1,2,1)` / `(1,2,1,2)`; single-state only |

### Literature comparisons

Section 3 of `solution.md` and `risb_comparison.json` compare these results with:
- Lechermann, Bötzel, and Eremin ([arXiv:2503.12412v2](https://arxiv.org/abs/2503.12412v2), two-site RISB at $J=0$ and $J=U/4$, capped at $J=1$ eV above $U=4$ eV),
- LaBollita, Millis, and Gingras ([arXiv:2606.07199v1](https://arxiv.org/abs/2606.07199v1), DFT+CDMFT at 30 GPa, $U=4$ eV, $J=0.8$ eV, $\beta=40\text{ eV}^{-1}$),
- Zong, Yu, and Li ([arXiv:2605.10101v2](https://arxiv.org/abs/2605.10101v2), $2\times 2\times 2$ TDVP-CPT on Luo hoppings at $U=3.7$ eV, $J=0.6$ eV and $U=2.5$ eV, $J=0.5$ eV),
- Ryee, Witt, and Wehling ([arXiv:2310.17465](https://arxiv.org/abs/2310.17465)), Inoue et al. ([doi:10.1038/s42005-026-02511-z](https://doi.org/10.1038/s42005-026-02511-z)), and Zhou, Song, and Lu ([arXiv:2608.02261](https://arxiv.org/abs/2608.02261)).

## Key files

- `solution.md`: full analysis, model definitions, tables, comparisons, and caveats.
- `result.json`: machine-readable summary of the partial result and verification checks.
- `models.py`, `fock.py`, `solvers.py`: bilayer tight-binding models, Fock-space Kanamori constructors, HF, RISB, and ED-CDMFT solvers.
- `run_comparison.py`, `verify_seeds.py`, `run_ablation.py`, `run_paths.py`, `run_interbilayer.py`, `lowdin_dp.py`: RISB comparisons, initial-condition checks, hopping ablations, and illustrative trajectories.
- `run_bath_check.py`, `ground_check.py`, `verify_thermal.py`, `verify_ground.py`, `verify_eight.py`: matched thermal bath-layout runs, fixed-sector ground-state checks, and truncation/Lanczos validations.
- `verify_embedding.py`, `verify_review.py`, `verify_limits.py`: independent site-basis RISB embedding checks, full numerical consistency audit, and exact-limit baselines.
- `make_plots.py`, `fig1_phase_diagram.png`, `fig2_self_energy.png`, `fig3_pressure_doping.png`: figure generation script and figures.
- `reproduce_all.sh`: single-threaded reproduction and verification entry point.

## Reproduction

Run from this directory (Python 3.10+, NumPy, SciPy, Matplotlib):

```bash
bash reproduce_all.sh --check
```

This runs the Fock/Kanamori tests, independently verifies all saved RISB and ED results (`verify_review.py` and `verify_embedding.py`), and regenerates the three figures. Use `bash reproduce_all.sh --review` to re-run the targeted comparison, seed, ablation, trajectory, bath-layout, and eight-bath calculations, or `--all` to also rebuild the historical sweeps.

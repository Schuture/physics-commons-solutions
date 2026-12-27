# PC-008094 revision report

## Result

The local four-stack charge assignment—adapted from [Ibáñez, Marchesano and Rabadán, arXiv:hep-th/0105155](https://arxiv.org/abs/hep-th/0105155) (Tables 1 and 3, footnote 6, and the generation-dependent Peccei–Quinn symmetry $Q_b$) in the equivalent $b\leftrightarrow b'$ orientation by reversing one lepton doublet ($L_3$: $b\to d$ to $b'\to d$) and adding the $U(2)_b$ conjugate antisymmetric singlet $\bar\Phi$ ($b'\to b$, $n_A=-1$)—gives a conditional cancellation in the derivative couplings of the QCD axion. It does not establish a compact F-theory example that passes SN1987A cooling.

Relative to Ibáñez, Marchesano and Rabadán, flipping $L_3$ turns their flavor-universal charged-lepton couplings $(-s_\beta^2,-s_\beta^2,-s_\beta^2)$ into the $2+1$ M1 pattern $(-s_\beta^2,-s_\beta^2,+c_\beta^2)$, shifts the SM fermion anomaly ratio $E_{\rm PQ}/N_{\rm PQ}$ from $-4/3$ to $+2/3$, and leaves a net fundamental $U(2)_b$ chiral deficit of $-2$. Adding $\bar\Phi$ ($Q_b=-2$, $n_A=-1$) restores local $U(2)_b$ chiral-index cancellation ($-2+(2-4)(-1)=0$), permits the Higgs-mixing term $\bar\Phi H_u^{(1)}H_d^{(2)}$ ($\bar\Phi h_1 H_2$) and supplies the open-string phase $\alpha_{\bar\Phi}$. Together these two changes shift $(A_{SU(2)^2 U(1)_b}, A_{\rm grav}(Q_b), \mathrm{Tr}\,Q_b^3)$ from $(0,0,0)$ to $(-1,-6,-12)$ and alter the $Q_b$ closed shift row from $(2,0,0,-6)$ to $(2,2,0,-2)$ plus the open shift $-2$.

The residual ALP₁ carries the same top charge per unit open phase. Evolving that current at the same Higgs angle as the QCD current and applying the residual mixing projection once (with no gluonic subtraction) gives vacuum $(C_p,C_n)=(0.44335,-0.02571)$ at 72.8 meV (B3). The combined ratio to the squared-coupling reference of $3.6\times10^{-19}$ is 1.063 in vacuum, 1.079 at the temperature peak with the evolved ALP₁ coefficients held at their vacuum values, 0.749 with both particles in medium and 1.256 in the original conservative proxy (for B2 at 96.2 meV: 1.094, 1.109, 0.780 and 1.397). Only B2, B3 and B6 fall below one in the in-medium peak comparison; none of B1–B6 falls below one in the other three.

The separate shift-breaking estimate rescales the published LO+NLO calculation including tree-level emission from nucleons ([Springmann, Stadlbauer, Stelzl and Weiler, arXiv:2410.19902v2](https://arxiv.org/abs/2410.19902v2)). It gives $L/L_\nu\simeq 1.97$ for B3 and $3.44$ for B2 at one second. Both exceed the central 53 meV ($1.1\times10^8$ GeV) 68% C.L. bound but lie within its quoted uncertainty. These estimates cannot be added to the derivative shell ratios, which use a schematic profile and a vacuum KSVZ reference at 15 meV. **No benchmark is shown to evade SN1987A cooling.**

The geometric analysis retains its conditional large-volume scope: for the pure $C_4$ assumptions and specified $\mathbb P^2$ and nef-antinormal $\mathbb F_n$ cases of §2.2, $\lvert C_{auu}^0+C_{add}^0\rvert\le 1/\pi$ in the large-volume limit. On the 400 blow-up histories ($h^{1,1}=5$–$28$), the scan has 883 negative candidates and 2,350 feasible $t_C=1$ slices, with largest sampled large-volume ratio 1. Both `issue.md` and `README.md` (along with the updated issue fields) are synchronized with the revised files, contain none of the previously withdrawn values, retain the large-volume condition on the $1/\pi$ bound, and cite Ibáñez, Marchesano and Rabadán (`arXiv:hep-th/0105155`).

## Reproduction

Run in the directory containing the submission files. The checked environment used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3 with one CPU core.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 analyze_ftheory_axion.py
python3 verify_results.py
python3 tables.py
```

- `analyze_ftheory_axion.py` rebuilds `results_data.json` using `toric_paths.json` for the geometry and runs the IMR (`hep-th/0105155`) spectrum/anomaly comparison, mixing, matching, shell sums and shift-breaking rescaling. Add `--verify-paths` to regenerate and compare all 400 histories from seed 2026, or `--matching-only` to check Parts 2 and 3 without overwriting `results_data.json`.
- `verify_results.py` independently verifies (using only the Python standard library) the IMR vs modified-spectrum comparison and 64-entry cubic anomaly factorization, Witten $SU(2)$ parity, 1-loop RG table, Gram–Schmidt photon/electron couplings, finite-density sweep, analytic mixing projection, continuous angle zero, direct nucleon spin contractions, both shell kernels, sensitivity variations, shift-breaking rescaling, `result.json` claim fields and the integer LP certificate for trial 232, divisor 9.
- `tables.py` checks all 17 solution tables, `issue.md`, `README.md`, `result.json` and `report.md` against `results_data.json` and verifies that none of the previously withdrawn values appear. Add `--print` to render the Markdown tables.
- The platform format check assesses file structure only.

## Sources and tools

- [Ibáñez, Marchesano and Rabadán, arXiv:hep-th/0105155](https://arxiv.org/abs/hep-th/0105155) (Tables 1 and 3, footnote 2, footnote 6, Eqs. (2.3), (2.6), (4.4), (7.3), (8.1) and (8.9), and §§1, 2, 4 and 9), for the four-stack charge assignment, four electroweak Higgs fields, generation-dependent Peccei–Quinn symmetry and tree-level hypercharge gauge-coupling relation.
- [Di Luzio et al., arXiv:2410.04613v2](https://arxiv.org/abs/2410.04613v2), Eqs. (2)–(6), (11), (18)–(24) and (27), for the M1 current, top running, finite-density matching and shell comparison.
- [Springmann, Stadlbauer, Stelzl and Weiler, arXiv:2410.19902v2](https://arxiv.org/abs/2410.19902v2), Eq. (5), Figs. 2 and 4, Eqs. (9)–(16) and Appendices A–B, for the shift-breaking vertex, luminosity criterion and quoted uncertainties.
- [Di Luzio et al., arXiv:1712.04940](https://arxiv.org/abs/1712.04940), for the M1 pattern, coupling reference and flavor estimates. [Grilli di Cortona et al., arXiv:1511.02867](https://arxiv.org/abs/1511.02867), Eq. (50), for a separate vacuum comparison.
- [Fallon et al., arXiv:2606.14575](https://arxiv.org/abs/2606.14575), Fig. 1, Eqs. (4)–(5) and Fig. 3, for the volume fit, instanton scale and gluon-only comparison.
- [Chen, Lou and Wang, arXiv:2605.03963v4](https://arxiv.org/abs/2605.03963v4) and [Benabou et al., arXiv:2609.20911v3](https://arxiv.org/abs/2609.20911v3), for the earlier compactification results and matter connection.
- [Conlon, Cremades and Quevedo, hep-th/0609180](https://arxiv.org/abs/hep-th/0609180), for the matter-metric motivation. [Grimm et al., arXiv:1107.3842](https://arxiv.org/abs/1107.3842), for Stückelberg terms in orientifolds.

Numerical verification uses Python 3, NumPy and SciPy (HiGHS).

## What remains open

A compact, weakly curved F-theory fourfold must realize the modified four-stack spectrum (including the $b'\to b$ antisymmetric singlet $\bar\Phi$), fluxes, tadpole constraints, modified Green–Schwarz shifts, kinetic matrix, vacuum expectation values, flavor rotations and axion potential. The local model assumes these inputs and tests only one illustrative non-QCD scale. A common stellar calculation of the relevant amplitudes, residual species, medium response and transport is needed for a total energy-loss claim. No new mass ceiling or bound at general Hodge number follows.

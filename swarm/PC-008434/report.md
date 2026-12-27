# Revision report for PC-008434

## Result

This is a partial answer. For any finite list of analytic pulses with pairwise distinct durations and a finite harmonic cutoff, the direct-sum construction supplies a matching pair of bulk models for each pair of the four broad classes. There is no prescribed upper bound on the number of added trivial bands. The proof is in Sections 3.1–3.2 of `solution.md`. Section 5 gives the separate fixed-polarization identities.

Both reviewer objections are valid.

1. A broad transition-energy range can include an entirely dark transition surface. Section 7.2 constructs a smooth Weyl crystal with splitting up to 2 and two nodes separated by $\pi$. Its absorption vanishes at 0.25. The revised Theorem 4 requires an occupied-to-empty regular surface patch with nonzero interband optical strength at a common frequency. The proof uses positivity and the coarea formula. The unbroadened check for a different, optically active lattice model gives $\operatorname{Re}\sigma_{xx}=0.0067047893$ in lattice units.
2. Section 7.1 restricts Hall rounding to charge-conserving 2D insulators. Section 7.3 checks a gapped chiral superconductor obtained by adding pairing 0.05 to a Chern insulator. At frequency 0.02 the two charge Hall responses, in the sign convention there, are $-1.000094$ and $-0.997753$ in $e^2/h$. The analytic error bound places both within the same rounding interval. The unrounded responses differ.

## Reproduction

From the submission folder run the following single-threaded commands with Python and NumPy.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 positive_theorems_check.py
python3 verify_results.py
```

The first Python command regenerates `positive_theorems_data.json`. The second reads the supplied files without modifying them. The numerical checks supplement the proofs in `solution.md`. The platform checker tests format only.

## Verification

See Section 9 of `solution.md` for the commands for each table.

- **Sections 3–5.** I reran the dimer fits and the folding calculations. Replaying all seven fits with Bloch-vector rotations gave a maximum relative residual of $1.73\times10^{-7}$ against the saved seed records. The two-band optimization reproduced the posted fit file byte for byte. With the same coefficients and 5,120 time steps the mismatch is about $0.65\%$. The refinement script stores the separate refit in `twoband_refinement_data.json`. The corrected lower time-reversed block in `cinfty_folding_exact.py` accounts for the even folded map. The checks include both the matrix and its derivatives.
- **Section 6.** The wire calculation compares superconductors using interval-averaged powers. Running `python3 wire_sampling_check.py` reproduced the 17 tabulated 40-site contrasts using a banded solver. Sampling every propagation step changed the log contrast by at most 0.00118. The auxiliary 60-site traces have a Nyquist limit near 1.57, below the requested upper cutoff of 2.25. They serve only as coarse data.
- **Section 7.** Regenerating the optical data in a fresh directory gave an identical file. The independent check changed the polar axis in the surface integral and diagonalized the two-band matrices. For the paired example it used a shifted mesh, plaquette determinants for the occupied subspace and charge vertices from differences in vector potential. It also checked the analytic margins with rational bounds.

The numerical environment used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and Numba 0.61.2. The runs use one computational thread. No external numerical data are needed. I used the shell, Python, a web search and the linked papers for the checks. The delivery check is `python3 check.py submission` from the parent folder.

## Sources consulted

- The problem statement, issue, two review requests, posted solution, scripts and data supplied with PC-008434.
- [Qi, Hughes and Zhang, *Chiral Topological Superconductor From the Quantum Hall State*](https://arxiv.org/pdf/1003.5448), particularly Eq. (4) and Figs. 2–3 for the paired phase. The finite-frequency numbers and bounds above are calculations for the lattice example.
- [Barati and Abedinpour, *Optical conductivity of three and two dimensional topological nodal line semimetals*](https://arxiv.org/pdf/1705.02243), Eq. (6) for the spectral Kubo convention. [Timusk et al.](https://www.bnl.gov/cmpmsd/esg/docs/pdf/publications/2013/physrevb.87.235121.pdf) discuss the linearized Weyl optical response.
- [Fu and Kane](https://arxiv.org/abs/cond-mat/0611341) on inversion parities and [Kitaev](https://arxiv.org/abs/cond-mat/0010440) on Majorana end modes.
- [Baldelli et al.](https://arxiv.org/pdf/2202.03547) on subgap contrast, focusing, gates and the ABS question. [Pattanayak, Pujari and Dixit](https://arxiv.org/abs/2101.09882) on the effect of boundaries.
- For the scope of prior model studies, [Riaz et al.](https://iopscience.iop.org/article/10.1088/1361-648X/aea1b4), [Neufeld et al.](https://arxiv.org/abs/2303.17300), [Lorenzo et al.](https://arxiv.org/abs/2508.15631), [Sufyan and Neufeld](https://arxiv.org/abs/2604.21121) and [González et al.](https://arxiv.org/abs/2612.36038).

## What remains open

The finite-pulse proof does not address general protocols containing distinct drives of equal duration. The bounded-band, bounded-range, bounded-velocity strong-field question for $n\ge2$ remains open beyond the special cases described. The CW results assume clean zero-temperature bulk response. They provide neither a general TI–TSC separator nor a noise margin for arbitrary semimetals. The single-drive two-band numerical fits do not establish continuum equality.

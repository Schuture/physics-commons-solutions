# PC-005025 revision report

## Result

This is a partial answer for the submitted lossy 2D TM square grids ($N=2,3,4,5,6,8,12$) with normalized dipole power. All review points across both rounds have been addressed, and the entire single-core benchmark suite was re-run in one contiguous uncontended session on a single pinned AMD EPYC 7302 logical core so all solvers are compared on equal footing.

1. **Issue text aligned with the revised write-up.** `ISSUE.md` now withdraws the outdated fixed-penalty ($\rho=500$) claims—including the 32.7–71.9× time ratios, 5.4–30.9× peak RSS ratios, the claim that fixed-penalty runs met the $10^{-4}$ tolerance, and the $N=16,24,32$ near-tolerance claims—and reports the verified exact-elimination results and the dense Newton baseline comparison. The obsolete `result.draft.json` file was removed, and `Makefile` was added to match `README.md`.
2. **Dense Newton baseline included (`--engine newton`).** Running the unmodified dense dual-barrier Newton method in `reference.py` (`last_mu=1e-10`) followed by only the identical field-coordinate upper-bound check (`FieldData(N).bound`) yields the following medians of three fresh single-core runs (imports excluded from time, included in peak RSS):

| $N$ | Newton CPU (s) | Sparse fixed CPU (s) | Sparse/Newton CPU | Newton RSS (MiB) | Sparse RSS (MiB) | Newton excess cap | Sparse excess cap |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0.038 | 0.047 | 1.24× | 78.3 | 76.6 | 2.221e-16 | 1.324e-7 |
| 3 | 0.048 | 0.108 | 2.24× | 77.9 | 76.5 | 2.955e-10 | 3.652e-6 |
| 4 | 0.068 | 0.195 | 2.86× | 78.1 | 76.2 | 6.216e-10 | 2.438e-6 |
| 5 | 0.100 | 0.336 | 3.34× | 78.5 | 77.2 | 9.440e-10 | 3.031e-6 |
| 6 | 0.165 | 0.719 | 4.35× | 78.5 | 76.8 | 1.044e-9 | 1.617e-6 |
| 8 | 0.498 | 3.201 | 6.42× | 79.9 | 77.2 | 1.149e-9 | 8.471e-7 |
| 12 | 4.403 | 13.766 | 3.13× | 94.7 | 78.5 | 2.653e-9 | 2.112e-6 |

Dense Newton is strictly faster than fixed-schedule sparse at every tested size (1.24–6.42×), faster than calibrated sparse at $N=2$–$8$, faster than reduced Clarabel at $N=3$–$8$, strictly tighter at every size ($<2.7\times10^{-9}$ vs. $1.3\times10^{-7}$–$3.7\times10^{-6}$), and within 1.3–2.7 MiB of sparse peak RSS at $N=2$–$8$ (16.2 MiB higher at $N=12$). Although one sparse factorization + selected inversion at $N=12$ already takes only ~2.0 ms (7.3× cheaper than one ~14.5 ms dense Newton step), sparse L-BFGS requires 5,866 accepted steps (6,579 factorizations, hitting five stage caps) vs. 271 second-order Newton steps. Stopping dense Newton at the same barrier floor as fixed-schedule sparse (`--engine newton_floor`, `last_mu = 1e-4 / m`, three fresh runs per size) closely matches sparse's central-path excess at $N=3$–$8$ and remains 5.4× tighter at $N=12$, while running 1.75–7.50× faster than fixed sparse (0.027–3.960 s). At these tested sizes, the gains over reduced Clarabel (three-run post-pilot medians for polarization Clarabel: 0.016–133.243 s and 75.6–3,579.7 MiB at $N=2$–$8$, vs. 0.054–3.189 s and 76.1–77.6 MiB for calibrated sparse; active-chordal field Clarabel: 0.019–23.926 s and 77.7–683.8 MiB at $N=2$–$6$) therefore do **not** show that exploiting sparsity saves time or memory. Any expected advantage of exploiting sparsity at larger sizes ($N>12$) is **untested**.

## Reproduction

From this folder, check the saved witnesses with only the Python standard library:

```sh
python3 -I -S -B portable.py --N 5
python3 -I -S -B portable.py
```

With the pinned packages in `requirements.txt` installed (CPython 3.10.19, NumPy 2.2.6, SciPy 1.15.3, Clarabel 0.11.1, python-flint 0.9.0, Matplotlib 3.10.8):

```sh
make
make verify
make tables
make test
```

Full instructions for regenerating all worker logs are in `README.md`.

## Sources consulted

* S. Gertler, Z. Kuang, C. Christie, H. Li, O. D. Miller, *Many Physical Design Problems are Sparse QCQPs*, arXiv:2303.17691 (https://arxiv.org/abs/2303.17691)
* A. Dalklint, R. E. Christiansen, O. Sigmund, *On performance bounds for topology optimization*, arXiv:2410.20375 (https://arxiv.org/abs/2410.20375)
* P. Chao, A. Amaolo, S. Molesky, A. W. Rodriguez, *Bounds as blueprints: towards optimal and accelerated photonic inverse design*, arXiv:2504.10469 (https://arxiv.org/abs/2504.10469)
* S. Molesky, P. Chao, A. Amaolo, A. W. Rodriguez, *Inferring Structure via Duality for Photonic Inverse Design*, arXiv:2504.14083 (https://arxiv.org/abs/2504.14083)
* O. D. Miller, F. Monticone, *Fundamental limits in photonics and electromagnetics: a tutorial*, arXiv:2605.24738v2 (https://arxiv.org/abs/2605.24738v2)
* Clarabel chordal decomposition documentation (https://clarabel.org/stable/user_guide_chordal/)
* python-flint `acb_mat` documentation (https://python-flint.readthedocs.io/en/latest/acb_mat.html)

## Scope left open

Demonstrating any runtime or memory advantage from exploiting sparsity over dense Newton on larger grids ($N>12$), finding a low-memory stopping rule that certifies prescribed objective accuracy without a separate dense reference, scaling to lossless or high-contrast materials and full-vector 3D Maxwell, and finding a convergent factorization-free solver remain open.

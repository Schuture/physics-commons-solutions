# PC-012045 revision report

## Main result

At three electrons per dimer, $U = 3.7$ eV and $J = 0.6$ eV, paramagnetic two-site RISB in the 2D Luo model on a $96 \times 96$ mesh ($\beta = 145\text{ eV}^{-1}$, about 80 K) gives an M-point zero-frequency crossing diagnostic of $D_M = -0.03547$ eV ($-0.035$ eV; γ absent) without subtraction and $+0.09515$ eV ($+0.095$ eV; γ present) with self-consistent HF subtraction. The corresponding quasiparticle maxima are $-0.02561$ and $+0.06529$ eV. On the same $96 \times 96$ mesh, keeping only Sakakibara et al.'s Table 1 parameters gives $D_M = -0.22795$ eV without subtraction and $-0.07814$ eV ($-0.078$ eV, quasiparticle maximum $-0.05942$ eV; γ absent) even with self-consistent HF subtraction. Single-site RISB keeps γ across all ten sampled $U$ values up to $5.0$ eV at $J = (0.6/3.7)U$ without subtraction.

The $+0.070$ eV HF-subtracted ED-CDMFT estimate is indicative only and does not independently confirm that γ is present. In $(x_+, z_+, x_-, z_-)$ spatial bath order, the `(1,2,1,2)` six-bath rerun gives $+0.06985$ eV at residual $0.000848$ eV with an impurity filling of $2.58656$ against a lattice target of 3 (and $-0.0605$ eV without subtraction, $n_{\mathrm{imp}} \approx 2.72$). Allocating the same six poles as `(2,1,2,1)` gives $-0.09649$ eV ($-0.096$ eV) with residual $0.000915$ eV and impurity filling $2.87466$, and the extended four-bath `(1,1,1,1)` run gives $-0.12105$ eV ($-0.121$ eV) at residual $0.000957$ eV and impurity filling $2.48116$. Taking one update with larger state limits and a weight cutoff of $10^{-6}$ preserves both six-bath signs but raises the positive layout's residual to $0.001496$ eV, above tolerance.

A separate HF-subtracted eight-bath `(2,2,2,2)` test reaches $+0.06778$ eV (seeded from `(2,1,2,1)`, residual $0.000439$ eV, impurity filling $2.82212$) and $+0.06774$ eV (seeded from `(1,2,1,2)`, residual $1.10 \times 10^{-6}$ eV, impurity filling $2.82226$) in a single-state ground-state approximation. The lowest other sector found in a 21-sector scan lies $8.65$ / $8.66$ meV higher, leaving the tracked state with only $48.3\%$ of the sampled thermal weight when spin-reflected partners are included; this calculation does not establish the thermal sign.

In this final revision, the cluster-DMFT qualification (`+0.070` eV indicative only; `(2,1,2,1)` gives `-0.096` eV) and the $96 \times 96$-mesh RISB diagnostics (`-0.035`, `+0.095`, and `-0.078` eV, replacing the earlier $40 \times 40$-mesh `+0.093` and `-0.071` eV values) were carried into the issue's Result field (`ISSUE.md`) and into `README.md`, and the three related studies compared in section 3 of `solution.md` (`arXiv:2503.12412`, `arXiv:2606.07199`, `arXiv:2605.10101`) were added to the issue's Sources used section so that `ISSUE.md`, `README.md`, `solution.md`, and `result.json` are fully synchronized.

## Reproduction and evidence

Run from the directory containing `solution.md` with Python 3.10+, NumPy, SciPy, and Matplotlib:

```bash
bash reproduce_all.sh --check
```

This runs the Fock/Kanamori tests (`fock.py`), independently checks all 53 two-site RISB embeddings in the site basis (`verify_embedding.py`), verifies all 63 RISB band integrations/extrema and all ED self-energy/density/truncation checks (`verify_review.py`), and regenerates the three figures (`make_plots.py`).

To re-run the full set of targeted comparison, seed, ablation, trajectory, 3D interbilayer, Löwdin, thermal bath-layout, ground-state eight-bath, and truncation/Lanczos validation scripts from scratch:

```bash
bash reproduce_all.sh --review
```

We executed all scripts in `--review` from scratch in an isolated scratch copy (single-threaded NumPy/SciPy) and confirmed zero numerical difference (`0.000e+00`) across all 18 regenerated JSON files and identical SHA-256 hashes for all three regenerated PNG figures relative to the saved artifacts. We also verified exact-limit baselines (`verify_limits.py`) and checked 2D and 3D $I4/mmm$ Hamiltonians and irreducible-wedge vs full-BZ equivalence independently from the site basis (max error $\sim 10^{-14}$).

## Sources consulted

- Luo et al., PRL 131, 126001 (2023), https://arxiv.org/abs/2305.15564
- Sakakibara et al., PRL 132, 106002 (2024), https://arxiv.org/abs/2306.06039
- Ryee, Witt, and Wehling, PRL 133, 096002 (2024), https://arxiv.org/abs/2310.17465
- Christiansson, Petocchi, and Werner, PRL 131, 206501 (2023), https://arxiv.org/abs/2306.07931
- Inoue, Yamakawa, Onari, and Kontani, Commun. Phys. 9, 115 (2026), https://doi.org/10.1038/s42005-026-02511-z / https://arxiv.org/abs/2503.12925
- Zhou, Song, and Lu, https://arxiv.org/abs/2608.02261
- Lechermann, Bötzel, and Eremin, https://arxiv.org/abs/2503.12412 (v2)
- LaBollita, Millis, and Gingras, https://arxiv.org/abs/2606.07199 (v1)
- Zong, Yu, and Li, https://arxiv.org/abs/2605.10101 (v2)

## Still open

These fixed-filling two-orbital model calculations do not select a physical double-counting subtraction, pressure-specific crystal field, or three-dimensional interbilayer dispersion, nor do they resolve in-plane nonlocal correlations or frequency-dependent screening. The existence and $k_z$ extent of a normal-state γ hole pocket in actual pressurized bulk La₃Ni₂O₇ remain open.

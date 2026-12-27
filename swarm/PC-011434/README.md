# PC-011434 · Partial result at t = 1

[solution.md](solution.md) gives a conditional construction for the unweighted collision map. Start with §4 for the geometric assumptions, §5.3 for the estimates with an arbitrary finite-perimeter domain and §6 for the norm estimates. The spectral gap requires ordinary mixing. Sections 7–8 treat nearby sequences under (Seq) and compare the cone norm at the chosen scale.

The full-ball partition, extension and matching assumptions (G3+) are additional to the graph and singularity assumptions (A) and the geometry (G1). They have not been verified on an explicit billiard table. No weighted spectral interval or associated family of measures is claimed. [ANOSOV.md](ANOSOV.md) treats a different norm on a product torus.

The revised platform text is in [issue.md](issue.md), the reply in [RESPONSE.md](RESPONSE.md), and the machine-readable scope in [result.json](result.json). The [revision report](report.md) lists sources, checks and remaining questions.

## Reproduce the checks

From this folder, with Python 3, run

```bash
python3 verify_estimates.py
python3 probe_tables.py --verify
```

The first script uses rational arithmetic for the model folds, the shrinking squares and the sample exponents. The second checks the four tables in §9 against [probe_results.json](probe_results.json). Omitting `--verify` prints the tables.

The full numerical probe needs NumPy. For a one-core rerun with a separate output file, run

```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 probe_3d_billiard.py probe_rerun.json
python3 probe_tables.py probe_rerun.json --verify
cmp probe_results.json probe_rerun.json
```

The reference rerun used Python 3.10.19 and NumPy 2.2.6. Long trajectories are sensitive to floating-point differences across platforms. The raw JSON retains the original field names. Section 9 describes their interpretation and why sampled labels, grid edges and orbit statistics cannot certify the geometric hypotheses.

# Reproducing the W6 checks

Run from the workspace root. The scripts use the supplied Python 3.12 environment with NumPy 2.4.6, SciPy 1.17.1 and mpmath 1.3.0. There are no downloads. Use normal Python with assertions enabled. A C++17 compiler is needed only for the fast click transform used by the search and sweep. Every numerical example uses the full finite click law or an exact number sector. There is no truncation of the photon distribution for the gap calculations.

For a quick consistency check, `python3 submission/code/summary.py` reads the saved outputs, checks counts and brackets, compares independent calculations and prints the main statistics. This takes less than a second. Saved stdout is in `data/summary.txt`. It does not repeat a certificate computation.

## Replay in a new scratch directory

`bash submission/code/replay.sh` compiles the transform in a fresh `.tmp` subdirectory and runs the short checks plus QR regeneration and the rank-one search. Add `--search` to regenerate the review scan, the full Haar batches, both optimizations and the weak-example inputs from the saved seeds before testing. Both variants compare regenerated files byte for byte on this machine, use up to three worker processes and print the scratch path. A floating-point byte mismatch on another platform warrants comparing the relevant arrays and rerunning the integer certificates. The optional large integer tests below, Lean and TeX are separate. The default run in a new job directory took 1 min 55 s and matched all eight outputs. The final `--search` run took 24 min 30 s on three worker processes. All 14 comparisons passed, as recorded in `data/search_replay.txt`.

## Short replay

```bash
mkdir -p .tmp
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -shared -fPIC -O3 -Wall -Wextra -std=c++17 submission/code/clicks.cpp -o .tmp/clicks.so
./files/python submission/code/sector_exact.py
./files/python submission/code/polynomial.py
./files/python submission/code/certify.py --optimized
./files/python submission/code/sweep.py
python3 submission/code/levels.py
./files/python submission/code/forms.py
```

The first three Python commands and the independent level test also work without compiling C++. The level test reads the saved `sweep.csv` for comparison. Local wall times are approximate and contention dependent. The scripts limit BLAS to one thread per process. Running the commands sequentially uses at most five workers. The supplied data are under `submission/code/data/`. Commands that save summaries overwrite only their own generated results.

| Script | Observed wall time | Output and scope |
|---|---|---|
| `sector_exact.py` | 7 s | Stdout, saved as `sectors.txt`. Two independent Gaussian-integer amplitude recurrences at $1\le k\le m\le5$, $n=0,2,\ldots,10$, and three rational hyperbolic tangents. All 90 normalized sectors agree across strengths. An extra two-mode splitter attains the exact conditioning inequality at all three strengths. Checks 3,240 optical and 25,740 four-atom rational TV examples. The final log-gamma ratios are high-precision diagnostics. |
| `polynomial.py` | 2 s | `polynomial.json`. Rational aggregation and primitive characteristic polynomials for simple 8-mode circuits at $k=2,4,8$. No eigensolver is called. The brackets certify the full spectral gap, including eigenvalue ordering, by positive definiteness on a coordinate hyperplane at the upper endpoint. |
| `certify.py --optimized` | 25 s | `certified.json` and stdout. Integer enclosures for all nine reconstructed QR cases, three batch witnesses, three optimized witnesses, plus three structured pair circuits. Each dense case uses 256 positive probabilities. The brackets have width $2\times10^{-11}$. |
| `sweep.py` | 6 s, three workers | `sweep.csv`, 1,086 cases with measurement dimensions through 12. The lowest computed gap was 0.00828061, a single equally spread squeezer in 12 modes at mean 1000. Every gap exceeds both bounds. Cases include 149 with unreachable intermediate masks and 66 with unread modes. The `draft` column uses the polynomial option for $C_r$. |
| `levels.py` | 31 s | `levels.csv`, 77 rigorous brackets of width $10^{-12}$ for one evenly split input at 2 through 12 modes. Separate tests compare with the exact gap at 11 sizes for equal unmixed inputs of mean 3. The code uses rational Schur complements on all subset levels and compares with 39 rows in `sweep.csv`. |
| `forms.py` | 64 s | `forms.json`. Independent overlap and number-derivative checks on 27 small circuits, with the unchanged-mask norm checked through four observed modes. The largest energy divided by the new bound is about 0.547. The largest squared unchanged-mask norm divided by $m\pi(t)$ is about 1.130. These values use 56 decimal digits. |

### What is certified

In `certify.py`, the arrays in `qr_inputs.json` and `optimized_qr.json` specify integer real and imaginary matrices. Use their mathematical complex QR factorizations with positive diagonal. They are the original Gaussian binary inputs or the final binary optimization frames, with a common positive rescaling. Orthogonalization is by integer column operations, with each squared norm retained exactly in the pair matrix. Scaling by $\sqrt{2/3}$ uses integer square roots with outward error. Principal determinant bounds control all containment probabilities. Inclusion and exclusion enclose the click probabilities.

A positive-definiteness test at the lower candidate gap and a negative quadratic form at the upper candidate give the bracket. Both are checked using integers after Loewner bounds and directed rounding. Floating-point eigensolvers propose the endpoints and a vector only. See §5.3 of `writeup.tex` for the proof. The intervals certify the specified circuits. The algebraic examples in `polynomial.py` use the split pair at two or four active inputs. At eight inputs the last pair example in `certified.json` has four ordinary pairs, while `polynomial.json` uses a balanced mixer between two of those pairs. Section 5.4 gives the alternative reduction in `levels.py` using only the Python standard library. The last column of `levels.csv` contains the starting levels of the blocks with a strictly negative pivot at the upper test. Positivity at the lower endpoint is tested in every block. They do not certify that no other circuit has a smaller gap. The exact rational Rayleigh bounds in `certified.json` alone exclude the three quoted values as global minima.

`optics.py` contains the common proposal, symmetric transfer matrix and eigensolver. `clicks.cpp` performs paired-coordinate Schur updates in long double, then Boolean inclusion and exclusion. For a small or cancellation-sensitive mass the sweep recomputes by 85-digit decimal arithmetic. For selected circuits the independent `mass_mp` routine uses complex principal determinants. The support test uses the polynomial criterion in §5.2. The eigensolver either diagonalizes the symmetric matrix or removes the stationary direction and uses a deterministic start for the largest remaining eigenvalue. For up to eight measured modes, the sweep also constructs the literal two-step transition, tests stationarity through detailed balance and stationarity of the support, checks PSD and the Dirichlet identity, and compares the gap. Residuals in the CSV are diagnostics.

## Reconstructing the reported minima and searching the group

```bash
./files/python submission/code/review_scan.py --workers 4
./files/python submission/code/review_scan.py --extra --workers 4
./files/python submission/code/haar_batch.py --workers 3
./files/python submission/code/optimize.py --workers 5 --starts 64
./files/python submission/code/optimize.py --extended --workers 5 --starts 24
./files/python submission/code/rankone.py
```

- The two scans took 88 s and 86 s. Their combined output is `scan.txt`. The first varies 10,047 seeds, modern or legacy generators, square or thin QR, and split or interlaced coordinates. The extra scan tests a fixed array of preliminary normal counts for common seeds. For each setting the script tries equal batch lengths 1 through 10, continuing the stream or restarting it for each $k$. Prefixes already falling below the first target bin can be discarded. The simultaneous hit `((491,0,0,0,0),3,True)` uses one NumPy `default_rng(491)`, full square QR, separate real then imaginary arrays, zero skipped variates, three trials per $k$ and one continuing stream. The match is a reconstruction. No original seed or protocol appears in the supplied digest.
- `haar_batch.py` took 106 s. It uses fresh seeds $20261231+k$, 32,768 frames per $k$, then checks group examples and the best sampled frame with high precision. See `haar.json` for statistics and zero-based indices. The `matches` field is deliberately selected by rounding to the target bin and is separate from the unconditional quantiles. To regenerate the exact integer QR arrays for the reviewer protocol and the three sample witnesses, after producing `haar.json` run `./files/python submission/code/certify.py --generate`. Regeneration is unnecessary for checking the saved arrays.
- The first optimization took 11 s. The 64 starts per $k$ use skew-Hermitian exponentials and limited-memory BFGS. The code checks the gradient against directional differences. It searches a smoothed law, then recomputes the selected circuit without any floor. Results in `optim.json` and `optimized_qr.json` give true numerical gaps about 0.06147843, 0.06706413 and 0.11677378. Run `certify.py --optimized` after a new search to certify whichever binary frames were obtained. The structured examples provide independent checks near these values.
- The extended optimization took 14 min 4 s. It explores 60 settings, five choices of $k$ at each of 6, 8, 10, 12 modes, and means 0.2, 2, 12. See `optim_extended.json`. The field `gap` is the recomputed value for the selected frame. Fields `smoothed` record search objectives only. Near support changes a small uniform floor can alter an extremal eigenvalue substantially. The start list includes termination flags, including line searches that did not converge. No optimization result is used as a lower bound or as proof of a global optimum.
- `rankone.py` took 19 s. It independently optimizes the true law at $k=1$, mean 0.2, for the three sizes where the smoothing discrepancy was large. It uses the exact one-column containment formula, 105-digit differences and 12 starts per size. `rankone.json` gives 0.13183358637, 0.10582456416 and 0.08851457758 at 8, 10 and 12 modes. These agree with uniform splitting. Seeded floating-point searches may vary with BLAS and platform.

## Larger optional integer checks

The following are slower than the main eight-mode certificates. Each command uses one process. Replaying a saved integer matrix needs neither compilation nor a new optimization. To regenerate the adversarial inputs in a fresh copy without the saved files, first run the extended optimizer and compile `clicks.cpp`.

```bash
./files/python submission/code/large_cert.py 10 2
./files/python submission/code/large_cert.py 11 4
./files/python submission/code/large_cert.py 12 6
./files/python submission/code/large_cert.py 12 12
./files/python submission/code/hard_cert.py 2
./files/python submission/code/hard_cert.py 12
```

The `large_M_K.json` files use a fresh square Gaussian QR with seed $49100+100m+k$. The `hard_12_K.json` files use frames proposed by the extended search. All use $\nu=2$. Each file stores the exact input as well as the bracket. The programs write progress by matrix row. The matrix certificate has cubic work in the support size and is only a finite check.

For a shorter check of the three most delicate input laws use `./files/python submission/code/summary.py --masses` (106 s, saved stdout in `data/mass_intervals.txt`). This recomputes the containment and click intervals for both 12-mode search witnesses and the weak rank-one witness, takes the minimum at both interval endpoints and rounds the result outward. It uses the exact stored columns without constructing a spectral matrix.

To check the effect of the artificial floor independently, run both commands on the same `weak_input.json`.

```bash
./files/python submission/code/weak_cert.py true
./files/python submission/code/weak_cert.py floor
```

Use `./files/python submission/code/weak_cert.py generate` only to regenerate the intensities, with the compiled transform and `optim_extended.json` present. The saved positive integers $d_i$ specify squared moduli $d_i/D$ of a single normalized column, $D=\sum_i d_i$. At $\nu=1/5$ the squared containment at $A$ is $5D^2/(6D^2-(\sum_{i\in A}d_i)^2)$. Integer square roots enclose each containment, followed by directed subtraction. The second chain uses $(1-10^{-8})\pi+10^{-8}/4096$ at every mask, rounded outward for the certificate. Only the first law describes the optical example.

| Output | Modes | Active | Lower gap | Upper gap | Check time, s |
|---|---:|---:|---:|---:|---:|
| `large_10_2.json` | 10 | 2 | 0.07308427746 | 0.07308427748 | 46.95 |
| `large_11_4.json` | 11 | 4 | 0.07628955099 | 0.07628955101 | 317.58 |
| `large_12_6.json` | 12 | 6 | 0.07448098025 | 0.07448098027 | 1878.38 |
| `large_12_12.json` | 12 | 12 | 0.11131160901 | 0.11131160903 | 1831.85 |
| `hard_12_2.json` | 12 | 2 | 0.03778613981 | 0.03778613983 | 3379.53 |
| `hard_12_12.json` | 12 | 12 | 0.07935355477 | 0.07935355479 | 2964.10 |
| `weak_true.json` | 12 | 1 | 0.10894838267 | 0.10894838269 | 3357.13 |
| `weak_floor.json` | 12 | 1 | 0.06538716934 | 0.06538716936 | 2125.14 |

Times in this table measure probability and integer tests after obtaining the defining input. The final two rows use $\nu=1/5$. The first six use $\nu=2$.

## Lean and TeX

The supplied Mathlib environment uses Lean 4.35.0. From a new scratch copy run

```bash
source $LEAN_ENV/scripts/env.sh
export LEAN_NUM_THREADS=1
mkdir -p .tmp
lean_dir="$(mktemp -d .tmp/lean-w6-XXXXXX)"
cp -r $LEAN_ENV/template/. "$lean_dir/"
cp submission/code/W6.lean "$lean_dir/"
(cd "$lean_dir" && lake env lean W6.lean)
```

This took about 40 s here. All eight declarations in `data/lean.txt` depend only on `propext`, `Classical.choice`, `Quot.sound`. The final two proofs evaluate the scalar integrals in §2. No formal result about the full optical operator argument or executable checks is claimed.

To rebuild offline in the supplied environment, copy the available Tectonic cache to scratch once. These are local-only operations.

```bash
mkdir -p .tmp/cache .tmp/config .tmp/tex
if [ ! -d .tmp/cache/Tectonic ]; then cp -r "$HOME/.cache/Tectonic" .tmp/cache/; fi
export XDG_CACHE_HOME="$PWD/.tmp/cache" XDG_CONFIG_HOME="$PWD/.tmp/config"
python3 submission/code/make_note.py
tectonic --only-cached --outdir .tmp/tex submission/writeup.tex
tectonic --only-cached --outdir .tmp/tex submission/local_gap.tex
paper_dir="$(python3 submission/code/integrate.py)"
tectonic --only-cached "$paper_dir/main.tex"
python3 check.py submission
```

The two standalone files took seconds and the integrated paper roughly 10 s. `make_note.py` copies the gap block verbatim apart from its subsection heading. `integrate.py` reads the four marked blocks and applies 21 edits to a new temporary paper copy. It uses the local archive identified by the task. The existing RevTeX bibliography style can emit a journal-list control warning. The completed integrated build has no unresolved W6 labels or overfull boxes. The external checker tests format only.

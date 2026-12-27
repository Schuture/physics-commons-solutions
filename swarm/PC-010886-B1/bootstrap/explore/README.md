# Numerical search, discarded rows and diagnostics

**Numerical.** Nothing in this directory is needed to check the exclusion. All rows used are in [rows](../rows). The finite cover must be read from the exact proof output, including its last line. The [method](../README.md) and [audit](../audit.py) explain the independent checks. Inputs to the search are the two scaled endpoints, derivative order, radial height and a separate output path. The [index](index.tsv), from [index.py](index.py), lists those parameters for every archived candidate, the large-spin cutoff and the saved test outcome. The last column only reads text logs. It does not check positivity.

## Running the search

I used x86-64 Linux, Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and GNU g++ 11.4.0 with quadmath. Use one thread for BLAS, OpenMP and HiGHS. The unknown-option warnings in some logs mean SciPy passed a solver option through to HiGHS. From the experiment root one can run

~~~sh
python3 -B submission/bootstrap/regenerate.py
~~~

This compiles both helper libraries inside the scratch directory and launches the programs in the table. Use a space-separated list of orders at the end to select some rows, optionally including 39. The flag --keep saves detailed search output in .tmp/b1-lp. The script compares **all** row fields against the original witnesses. Search timings and floating-point optimizer behaviour may depend on the machine and solver versions. I reran the orders through 41 including the extra 39, then order 43 separately. [My comparison](../regenerate.txt) obtained identical rational weights throughout.

| Orders in the check | Program | Additional argument |
|---|---|---|
| 11, 15, 19 | [solve.py](../solve.py) | defaults |
| 17 | [first_solve.py](first_solve.py) | defaults |
| 23, 25 | [whiten3.py](../whiten3.py) | defaults |
| 27 | [whiten5.py](../whiten5.py) | defaults |
| 29, 33 | [whiten7.py](../whiten7.py) | defaults |
| 35 | [whiten8.py](../whiten8.py) | defaults |
| 37, 41 | [whiten9.py](../whiten9.py) | 3e-7 for 41 only |
| 43 | [whiten13.py](../whiten13.py) | 3e-7 |

Rows 11–19 came from a sampled crossing LP. The first pass sampled large spins sparsely. Only the order-17 row of the four passed the exact test. Increasing the density helped. The subsequent programs varied the basis scaling, family subdivision and continuum large-spin chart. At higher orders, the changes of basis use singular value decompositions first on normalized data and then on rows weighted by the observed slack. The solver finds local minima using Chebyshev coefficients and Newton corrections and includes additional constraints. Higher precision re-evaluation after the final change of basis and an exact rational pullback help to reduce the risk of loss of significance. All those steps are outside the proof.

Here are example commands run from the bootstrap directory. Use a CPU supporting AVX2 and FMA for the numerical C++ code.

~~~sh
mkdir -p ../../.tmp
export TMPDIR="$(cd ../../.tmp && pwd)"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=.:explore
g++ -std=gnu++17 -fPIC -O3 -mavx2 -mfma -ffp-contract=off -shared tables.cpp -lquadmath -o "$TMPDIR/tables.so"
g++ -std=gnu++17 -fPIC -O3 -mavx2 -mfma -ffp-contract=off -shared refine.cpp -lquadmath -o "$TMPDIR/refine.so"
python3 -B whiten13.py 1028972 1029000 43 25 "$TMPDIR/last.json" 3e-7
python3 -B check_positive.py --test "$TMPDIR/last.json"
python3 -B explore/firstlp.py
python3 -B explore/blocklp.py
for s in high highwide fastchart wideblocks precision refine
do
    python3 -B "$s.py"
done
python3 -B diagnose.py explore/advanced/w10_k43.json explore/advanced/w11_k43.json explore/advanced/w11_k43b.json explore/advanced/w12_k43.json explore/advanced/w12_k43b.json
python3 -B explore/index.py
python3 -B explore/failed_boxes.py
~~~

The first two LP programs have outputs [firstlp.out](firstlp.out) and [blocklp.out](blocklp.out). The six helper checks have outputs next to this file with the corresponding names and suffix .txt. The helpers use the lower-order Python programs as numerical references. The [local-sign diagnostic](diagnose.txt) explains a specific failure in the order-43 search. In the chart for spin 16 and dimensions from 17 to 22 the 1,601-point grid for the order-43 w11 candidate has minimum about $7.41\cdot10^{-63}$, whereas the interpolant at dimension $17.0271125$ is about $-4.78\cdot10^{-62}$. A fixed floor on the Newton denominator dominated the derivative. The order-43 solver in the table normalizes each polynomial for that step. Its witness passed the exact checker, as did a redundant height-24 candidate with threshold 1.5e-7. The latter is in advanced/w13_k43b.json.

## Archive and failures

* The files named solve followed by an order give the search logs. The files test followed by an order give saved checks for individual further rows. The files k11 through k19 belong to the sparse-grid stage, with matching testk logs. [early](early) retains the other small-order logs, including exploratory narrower intervals. The w2 through w6 prefixes indicate the version number of the corresponding whiten program, and white indicates the first version. The w22111b test used the same witness as w22111 with the cutoff increased to 500. The w6 run used crossover off and w6b used it on as in the saved sixth program.
* [advanced](advanced) contains the high-order trials. The w prefix likewise identifies the program. Corresponding .out files are numerical logs, .json files are attempted witnesses and .test files give individual exact-check logs. In particular a full verification can be attempted on any of these with the --test command above. Some runs stopped without candidates because of nonpositive or insufficient margins, iteration or time limits or a solver error. Some early paths and experimental switches for unsuccessful runs with no witness were not logged. No estimate relies on their margins or on interpreting a failure to find a certificate as infeasibility.
* **Refuted as candidate certificates.** A failed strict positivity check was always grounds to discard a candidate. A failure to certify need not imply the unrounded functional is negative. The sign search is numerical. For [one rejected row](advanced/w8_k37.json), [failed_boxes.py](failed_boxes.py) records the [separate failures](failed_boxes.txt), continuing after the first failed inequality. This diagnostic has no accepting branch. In particular it must never be used to report a pass on a row just because it completed.
* The redundant order-39 witness belongs to the interval already covered at order 41, and is [archived here](solve39.json). The high-spin chart, LP margin and sampled spectral grid are all absent from the trusted check, except that the exact implementation does verify the **entire** high-spin rectangle as a polynomial.

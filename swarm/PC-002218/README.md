# PC-002218 · Localized crystal ordering in a quenched Lennard-Jones liquid

The size series supports localized crystal ordering at T* = **0.58 and 0.65** and P* = 5.68 for the 3D truncated-and-shifted potential with cutoff 2.5σ. Mean times to reach 15, 25 and 40 particles are shorter at the large-size endpoints. This tests a size-independent mean crossing time. Both activated and barrierless local processes can give the observed direction of change.

At T* = 0.58, N = 1000, the four reported numbers are projected free-energy rises over the sampled range, relative to each profile's own minimum. They are 3.11 kBT for the largest cluster at 60, 4.40 for the averaged-bond-order cluster at 64, 3.92 for global Q6 near 0.106 and 4.82 for energy per particle near −6.049. No critical maximum is resolved. The fourth number is a nominal archived profile value affected by an additional volume-bias error (see below). These values do not measure the work of forming a critical nucleus. The barrier and local metastability remain open, especially for the original single-size runs at T* = 0.40, 0.46 and 0.52.

See [the paper](solution.md), [replacement issue title and text](issue.md), [machine-readable claim](result.json) and [reply to review](RESPONSE.md).

## Reproduce the analysis

Run from the folder containing this README with Python 3, NumPy, SciPy and Matplotlib. The inputs are 110 original CSV files, five original TXT files and two new compressed CSV files. No download is needed.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$PWD/.tmp/matplotlib"
mkdir -p "$MPLCONFIGDIR"
python3 reanalysis.py
python3 verify_matched.py
python3 verify_tables.py
python3 make_figures.py
```

- `reanalysis.py` writes the [numerical tables](tables/) and checks the first-passage records, histogram normalization, per-particle count transforms and FFS products. Use `--src data --out tables` to set paths.
- `verify_tables.py` checks the rounded numerical tables against the raw summaries using separate standard-library calculations.
- `make_figures.py` regenerates the four figures for the original data and the separate control plot. The original PNG filenames are retained for link compatibility.
- `data/mfpt_*.csv` contains per-run first passages. A negative time denotes a missing crossing. Auxiliary `.ens.csv`, `.hist.csv`, `.qhist.csv` and `.wr.csv` files contain time series or aggregate counts. The main tables use the seed records for passage times.
- `data/wham_*_fes_cv.csv` contains the directly biased profiles. An infinite value denotes an empty bin. A blank error field is unavailable. `*_all_clusters.csv` contains reweighted counts for the same bond-coherence cluster definition across biases. The umbrella code recorded sizes starting at two.
- `data/ffs_T*.txt`, `data/liq_eq_p568.txt` and `data/cx_p568_nph2.csv` supply the interface, relaxation and coexistence checks.

## New size control

The additional trajectories use the same preparation, sampling interval and stopping rule across sizes. They cover $T^{\ast}=0.46,0.58,0.65$ and $N=512,1000,2197$. These short quenches have their own analysis in §2.4. They are not pooled with the original first passages.

- [Histories](data/matched/matched_history.csv.gz) give the temperature, box population, seed, step, side length, largest cluster, solid count, number of clusters of at least ten, largest averaged-order cluster and global bond order. Step zero follows the velocity rescaling. The sampling interval is 20 steps of length 0.005. The last sample either crosses 40 or reaches step 8000. A seed that crosses on the last sample counts as a hit.
- [Crossing frames](data/matched/matched_hits.csv.gz) give all particle coordinates and bond-coherence labels, keyed by seed. A trajectory without a crossing of 40 has no crossing frame.
- `verify_matched.py` checks the sampling times, balanced seed sets and stopping rule. It uses a periodic k-d tree, SciPy's spherical harmonics and graph traversal to check the saved labels, the two largest-cluster sizes, global order and the number of clusters of size at least ten. It tests the geometry code on a chain across a boundary, a winding ring and a perfect FCC lattice. A second check in `verify_tables.py` constructs all edges between solid-like particles directly, checks integer image shifts around closed paths and computes the squared radius by summing squared pair distances and dividing by the squared cluster size. It prints a witness loop for each winding case, with particle rows numbered from one within each seed. The [per-run](tables/matched_seeds.csv) and [summary](tables/matched_summary.csv) files include hit counts and means of times restricted to 40 LJ units. The [endpoint differences](tables/matched_contrasts.csv) combine standard errors in quadrature. Blank geometric fields indicate unavailable measurements. A winding cluster contributes to the hit count and the solid fraction. Its radius is omitted.
- In `matched.cpp`, the seed is $523400000+10^6 h+1000 s+r$ for temperature in hundredths $h$, side in grid points $s$ and replicate index $r$. Each seed starts a new system. All tables use the deposited trajectories. Different floating-point rounding can lead to different trajectories on other platforms.

For an optional replay from initial conditions, use g++ with C++17 and gzip. The commands below run one serial process. Calling `bash run_matched.sh .tmp/short 1 1` instead generates one replicate for each of the nine combinations. The two optional indices are inclusive. To render just the new control plot in the same pass as its checks, give `verify_matched.py` the additional option `--figdir figures`. The full replay takes much longer than recalculating the tables. With matching floating-point behavior, the decompressed CSV files should agree line for line. GCC 11.4 with `-O3 -ffp-contract=off` was used here.

```bash
bash run_matched.sh
python3 verify_matched.py --src .tmp/replay --out .tmp/replay/tables
diff -u tables/matched_summary.csv .tmp/replay/tables/matched_summary.csv
```

For a smaller test, the following replays just the last combination of replicate 1 ($T^{\ast}=0.46$, $N=2197$, seed 569413001). The last argument skips eight earlier combinations. The two comparisons check all 82 recorded frames and the 2197 particle coordinates and labels at the crossing, including their order. They are silent on an exact match.

```bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp"
g++ -O3 -ffp-contract=off -std=c++17 matched.cpp -o .tmp/matched
.tmp/matched .tmp/one 1 1 8
gzip -dc data/matched/matched_history.csv.gz | awk -F, 'NR==1 || $3==569413001' | cmp - .tmp/one_history.csv
gzip -dc data/matched/matched_hits.csv.gz | awk -F, 'NR==1 || $1==569413001' | cmp - .tmp/one_hits.csv
```

## Original archive

The numerical comparisons in the paper start from the compact files. The original preparation temperatures and stopping protocols follow the archived methods and code. The compact records do not list all run options. The original archive omitted the individual umbrella windows, full trajectory histories and saved shooting configurations. The WHAM uncertainties are read from the deposited profiles. The raw fits and their bootstrap covariances cannot be independently regenerated from those summaries alone.

`lj_spinodal.cpp` retains the molecular dynamics paths of the original engine and corrects two issues in the umbrella path. `analyze.py` contains WHAM and a one-dimensional inversion example and additionally requires pandas. The original batch scripts `run_remaining.sh` and `run_batch5.sh` document proposed simulation settings. They require separate inputs and include settings and sample sizes that differ from the deposited runs. They are unnecessary for the analysis above. Extra pressure, potential and sensitivity files are retained for provenance. No conclusion about other isobars or potentials is drawn.

## Umbrella implementation checks

The original HMC velocity refresh fixed the total kinetic energy. Also, volume proposals biased on energy used the previous energy in the bias. The default umbrella path now removes the center-of-mass velocity from Gaussian draws without rescaling their norm and uses the proposed energy in the volume bias. It refreshes the energy and forces after any optional preparation at the target temperature before HMC begins. `--archived_us 1` selects both original defects for regression testing. The compact profiles in `data/` all predate these fixes. The corrected driver has not been used to claim a new equilibrium profile.

Build with a C++17 compiler. The two optional checks using `analyze.py` require pandas. The optional trajectory comparison uses the full set of deposited control files.

```bash
mkdir -p .tmp
export TMPDIR="$PWD/.tmp"
g++ -O3 -std=c++17 -Wall -Wextra -ffp-contract=off lj_spinodal.cpp -o .tmp/lj_spinodal
.tmp/lj_spinodal --mode test
python3 verify_sampler.py
python3 verify_matched.py --mfpt-binary .tmp/lj_spinodal
python3 analyze.py test_wham
python3 analyze.py test_wr
```

The optional `--mfpt-binary` check replays three full-grid trajectories using the ordinary `mfpt` mode, including the two winding cases. It compares every sampled largest-cluster size, solid fraction, density and global bond order after the quench, all three crossing times and every particle position at first detection of a 40-particle cluster or larger. Both drivers share the integration code. Rounding differences across platforms can change a replay, so the default verification uses the deposited coordinates.

The [sampler checks](tables/sampler_checks.json) compare 40 volume-only updates of a 500-particle FCC lattice, with no integration steps, and 4096 momentum refreshes for 64 particles. The kinetic energy diagnostic is the mean of $(2K/T-d)^2/(2d)$ with $d=3(N-1)$. Its expected value is one for the intended Gaussian refresh and zero for fixed kinetic energy. A separate one-proposal test compares the Metropolis decision for the same trial compression with and without a strong energy restraint. The restrained run used a spring constant of 1,000,000 LJ units about $u=-7.32103$. The two-window WHAM test uses exact integer counts with known weights 4, 2, 0, 1. It checks that the gap is preserved and that a deliberately unconverged solve is flagged. The other test checks a one-dimensional inversion in a model double well. These implementation checks do not validate a liquid barrier.

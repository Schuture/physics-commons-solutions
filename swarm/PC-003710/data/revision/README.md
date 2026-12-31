# Additional measurements at quark chemical potential μa = 0.30

These files belong to the two supplementary tests in Sections 4.1 and 4.2. The unmodified archive one directory above holds the measurements used for the original comparison.

## Phase-quenched HMC

* A starts from the last field of a zero-density hot-start run (seed 101, 60 initial and 120 further trajectories). Seed 102 is used at finite density, with 30 initial trajectories.
* B begins with an independent hot field at finite density. The script `prepare_B.sh` advances it through four batches of 20 HMC trajectories, using seeds 1102 to 1105. Each starts from the preceding final field. Only the final field is used. The `hot_B` records show the preparation history. The short per-batch ratios printed automatically by the solver are excluded from all reweighting comparisons.

A follows its initial trajectories with 180 more, recording every second trajectory after its Metropolis decision. Each trajectory uses six molecular dynamics steps of size 0.045. The file `hmc_mu030_A.csv` includes the real and imaginary components of the phase, oriented plaquette, Polyakov loop, condensate and density. The last two columns were missing in the original export. The `.log` summaries include a 20-block ratio using 80 records. Section 4.1 instead specifies 84 records for comparison with the historical analysis and all 90 for the block sensitivity checks.

## Complex Langevin

The files `start_A.bin` and `start_B.bin` are the final HMC fields after all trajectories. The last HMC measurement precedes the last trajectory. The binary format of `save_lattice` here is two little-endian 32-bit integers (spatial extent, temporal extent) followed by pairs of little-endian 64-bit floats (real and imaginary). The indices from outermost to innermost are time, x, y, z, link direction, row and column. The temporal link has direction zero. The independent plaquette calculation in `review_extended.py` reads this format.

The `cl_sc_poly_*.csv` and `cl_sc_codd_*.csv` measurements are taken before the update at the indicated step, using the corrected scalar RK2 stepper (`--stepper rk2`, independent auxiliary signs per link and color). The first record is the starting field. Langevin time equals 0.002 times the step index. Only the first 200 steps are excluded from the post-cut summaries. The logs have local step numbers and one summary per segment. The merged CSVs have consecutive global step numbers. A new noise seed is used at each segment boundary (`1503..1509` and `2503..2509` for `sc_poly` A/B; `3503..3509` and `4503..4509` for `sc_codd` A/B), with no change of the gauge field. The segments of one trajectory are correlated.

The `cl_mu0_sc_poly.*` and `cl_mu0_sc_codd.*` files provide corrected-sign zero-density controls on $4^4$ ($\mu=0$, $\varepsilon=0.002$, no cooling, 100 initial steps and 80 measurements every 10 steps from `start_A.bin`, seeds 8503 and 8603) matching the cadence of the archived `w2_mu000_*` runs.

The `legacy_prefix` files check only the first two archived measurements of `w1_mu030_sc_poly.csv` against a new run with the original scalar error enabled. The per-segment error printed for a two-record series defaults to zero in the solver and has no statistical interpretation.

## Repeating the runs

From the submission folder, `bash build_and_reproduce.sh --full` regenerates the measurements in a fresh directory. To repeat only the CL portion with the supplied starting fields, use the following example with a new directory named `repeat_cl`. The single-threaded build requires g++ and OpenBLAS with LAPACK.

```bash
set -e
mkdir repeat_cl
cp data/revision/start_?.bin data/revision/hmc_mu030_A.{csv,log} repeat_cl/
cp -R data/revision/hot_B data/revision/legacy_prefix.* repeat_cl/
g++ -O3 -march=native -std=c++17 -fopenmp -DKCL_LARGE_WORK su3_kcl.cpp -o repeat_cl/solver -lopenblas
for kernel in sc_poly sc_codd; do
    for tag in A B; do
        bash run_corrected.sh repeat_cl/solver repeat_cl "$tag" repeat_cl "$kernel"
    done
done
repeat_cl/solver --mode cl --kernel scalar --c1 0,0.20 --c2 0,-0.20 --c3 0.15,0 --c4 0.15,0 \
    --stepper rk2 --force-schur --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0 \
    --load-cfg repeat_cl/start_A.bin --therm 100 --steps 800 --eps 0.002 --meas 10 \
    --cool 0 --seed 8503 --out repeat_cl/cl_mu0_sc_poly.csv > repeat_cl/cl_mu0_sc_poly.log
repeat_cl/solver --mode cl --kernel scalar --c1 0,0.25 --c2 0,-0.25 --c3 0,0 --c4 0,0 \
    --stepper rk2 --force-schur --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0 \
    --load-cfg repeat_cl/start_A.bin --therm 100 --steps 800 --eps 0.002 --meas 10 \
    --cool 0 --seed 8603 --out repeat_cl/cl_mu0_sc_codd.csv > repeat_cl/cl_mu0_sc_codd.log
KCL_REPLAY_DIR=repeat_cl python3 -B review_extended.py > repeat_cl/audit_extended.md
```

The primary numerical checks use the supplied records and can be run without a compiler via `bash build_and_reproduce.sh --data-only`.

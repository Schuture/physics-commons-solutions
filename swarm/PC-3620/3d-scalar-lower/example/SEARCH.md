# Reproducing the search [numerical]

The input to the proof of each finite result is the stored list of integers. To verify those lists use [CERTIFICATE.md](CERTIFICATE.md) and the Python verifier. The commands here are only for reproducing the floating-point designs and pilots. Local optimizers and multithreaded linear algebra can produce slightly different iterates. Small changes to a candidate require another integer check.

Run the following commands from `submission`. The outputs in `scripts` and `example` came from the indicated algorithms, with `-u` used to flush output in long runs. The commands write new data under `../.tmp/search` to preserve the originals. Bash, Python, NumPy and SciPy suffice for the first block.

```sh
mkdir -p ../.tmp/search
export TMPDIR="$PWD/../.tmp" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir="$PWD/../.tmp/search"
unset ORBIT_KERNEL
python3 scripts/flat_search.py
python3 scripts/flat_search.py 32 24 .77 476 25 .55 > "$dir/flat_32.out"
python3 scripts/flat_search.py 64 24 .77 476 35 .55 > "$dir/flat_64.out"
python3 scripts/flat_search.py 96 24 .77 476 35 .55 > "$dir/flat_96.out"
python3 scripts/adaptive.py 80 24 .795 751 18 > "$dir/adaptive_80.out"
python3 scripts/adaptive.py 96 32 .8 714 18 > "$dir/adaptive_96.out"
python3 scripts/adaptive.py 112 24 .82 517 18 > "$dir/adaptive_112.out"
python3 scripts/adaptive.py 140 28 .84 442 18 > "$dir/adaptive_140.out"
for design in 80 96 112 140
do
    python3 example/generate.py "$dir/adaptive_$design.out" "$dir/layers$design.json"
done
```

The file `adaptive_400.out` is the incomplete output of an earlier 400-interval attempt. For speed I used C++ for the products and the inverse angle map in the larger searches. The 128-gap design initially needed contrast above 1/2. I included a linear penalty for its offset and reran the optimizer from the first solution. For the second 400-interval example I also used a continuation of a weighted search.

```sh
g++ -O3 -ffast-math -march=native -fPIC -shared scripts/orbit_kernel.cpp -o "$dir/orbit_kernel.so"
g++ -O3 -ffast-math -march=native -fPIC -shared scripts/neighbor.cpp -o "$dir/neighbor.so"
export ORBIT_KERNEL="$dir/orbit_kernel.so"
python3 scripts/fast_orbit.py
python3 scripts/neighbor_orbit.py
python3 scripts/adaptive.py 400 24 .8 823 20 > "$dir/fast_400.out"
python3 scripts/adaptive.py 128 40 .88 914 26 > "$dir/fast_128.out"
python3 scripts/adaptive.py 128 40 .88 914 24 .5 "$dir/fast_128.out" > "$dir/weighted_128.out"
python3 scripts/adaptive.py 400 32 .851 917 24 .25 > "$dir/weighted_400.out"
python3 scripts/adaptive.py 400 32 .851 917 12 .25 "$dir/weighted_400.out" > "$dir/weighted_400b.out"
python3 example/generate.py "$dir/fast_400.out" "$dir/layers400.json"
python3 example/generate.py "$dir/weighted_128.out" "$dir/layers128.json"
python3 example/generate.py "$dir/weighted_400b.out" "$dir/layers400b.json"
```

The wider trials use multiple CPU threads for evaluating independent phases. The 1920-gap trial also uses a second-order expansion for the interaction with roots far from a given gap in the Newton correction. The residual still uses the full Fourier interpolation of the angle integral.

```sh
export ORBIT_WORKERS=6
python3 example/generate_wide.py
python3 -u scripts/wide_search.py 230 32 .86 30 4136 .34 > "$dir/wide_230.out"
python3 -u scripts/wide_search.py 704 26 .835 18 27419 .18 > "$dir/wide_704.out"
python3 -u scripts/wide_search.py 1152 22.5 .82 20 2241 .14 > "$dir/wide_1152.out"
for design in 230 704 1152
do
    python3 example/generate_wide.py "$dir/wide_$design.out" "$dir/layers$design.json" .0007 4
done
python3 -u scripts/neighbor_search.py 1920 24 .818 15 264183 .11 > "$dir/wide_1920.out"
python3 -u scripts/neighbor_search.py generate "$dir/wide_1920.out" "$dir/layers1920.json" .0007 4
```

To bypass the initial optimizations and just convert the stored phases, use the corresponding `scripts/*.out` paths as the input to each generator. To test a candidate produced by any of these methods run `python3 example/verify.py "$dir/layers140.json" 6` with the appropriate file name. The full 1920-gap search and the subsequent verification can take several hours. There is no need to repeat the search to verify the certified bound.

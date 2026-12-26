#!/usr/bin/env bash
# Continue from the preceding gauge field across short segments. Each
# segment has its own deterministic noise seed. No intermediate burn-ins.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exe="${1:?supply the executable}"
dest="${2:?supply the new data directory}"
tag="${3:?supply A or B}"
scratch="${4:-$dest}"
case "$tag" in
  A) first=1503; last=6 ;;
  B) first=2503; last=6 ;;
  *) echo "expected A or B" >&2; exit 2 ;;
esac
start="$scratch/start_${tag}.bin"
prefix="$dest/cl_sc_poly_${tag}"
work="$scratch/segments_${tag}"
mkdir -p "$work"
# Write each fully generated segment separately, then join the rows in time order.
offset=0
for ((j=0; j<=last; ++j)); do
    if [[ $j == 0 ]]; then n=200; else n=400; fi
    prev="$start"
    start="$work/$j.bin"
    if [[ ! -f "$work/$j.done" ]]; then
        echo "Running sc_poly series $tag from step $offset for $n steps"
        "$exe" --mode cl --kernel scalar --c1 0,0.20 --c2 0,-0.20 --c3 0.15,0 --c4 0.15,0 \
            --stepper rk2 --force-schur --Ns 4 --Nt 4 --beta 4.8 --mq 0.1 --mu 0.30 \
            --load-cfg "$prev" --save-cfg "$start" --therm 0 --steps "$n" --eps 0.002 --meas 20 \
            --cool 10 --cool-alpha 0.05 --max-U 50 --seed "$((first+j))" \
            --out "$work/$j.csv" > "$work/$j.log"
        head -1 "$work/$j.log"
        if ! grep -q " fail=0 " "$work/$j.log"; then
            echo "Segment $j stopped early. See $work/$j.log" >&2
            exit 1
        fi
        [[ -s "$start" && $(wc -l < "$work/$j.csv") -eq $((1+n/20)) ]]
        touch "$work/$j.done"
    fi
    offset=$((offset+n))
done
: > "$prefix.log"
: > "$prefix.csv"
offset=0
for ((j=0; j<=last; ++j)); do
    if [[ $j == 0 ]]; then n=200; else n=400; fi
    cat "$work/$j.log" >> "$prefix.log"
    awk -F, -v OFS=, -v offset="$offset" 'NR==1 { if(!offset) print; next } {$1+=offset; print}' "$work/$j.csv" >> "$prefix.csv"
    offset=$((offset+n))
done

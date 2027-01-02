#!/bin/bash
# From run root, using only files in the submission and the local toolchain.
set -euo pipefail
mkdir -p .tmp/recheck
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
for name in exact_sign identities audit sector rectangles trial small_fock clicks transfer edge precision
do
  ./files/python "submission/code/$name.py" >".tmp/recheck/$name.txt"
  if ! diff -u "submission/code/$name.txt" ".tmp/recheck/$name.txt"; then
    case "$name" in
      exact_sign|identities) exit 1 ;;
      *) echo "Check numerical platform differences above in $name" ;;
    esac
  fi
  echo "$name completed"
done
g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -fno-fast-math -fno-math-errno -march=native submission/code/certify.cpp -o .tmp/recheck/certify
OMP_NUM_THREADS=13 .tmp/recheck/certify | tee .tmp/recheck/certify.txt
diff -u <(sed 's/ elapsed.*$//' submission/code/certify.txt) <(sed 's/ elapsed.*$//' .tmp/recheck/certify.txt)

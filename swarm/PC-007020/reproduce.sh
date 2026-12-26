#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")/../.."

# 1. Regenerate and compile Yennie-gauge (hep-ph/0012372) and Feynman-gauge (lambda > 0, Z1=Z2)
#    one-loop electron factors from SymPy Dirac algebra.
python3 -u submission/PC-007020/check_benchmarks.py >/dev/null
python3 -u submission/PC-007020/build_feynman.py >/dev/null

# 2. Double-precision Set 6 convergence tables, f6(kE) profile, 2203.07515 Eq. (24),
#    and full-domain [1e-3, 1e2] Feynman-vs-Yennie cancellation test (~12 min, 1 core).
python3 -u submission/PC-007020/run_set6.py

# 3. Covariant contraction benchmarks (reproduces 2203.07515 Eq. 23 individual diagrams,
#    hybrid angular convergence, and hard-domain [0.1, 10] linear O(lambda) gauge check; ~1.5 min).
python3 -u submission/PC-007020/final_cov_tables.py

# 4. Converged Ward identities (with z-split) and 1506.00175 HFS benchmarks (Eqs. 12, 24, 38)
#    using corrected hep-ph/9801384 Eq. (15) & Table I (~1 min).
python3 -u submission/PC-007020/fix_hfs_ward.py

# 5. Quad-precision (__float128 / libquadmath) IR/UV profile and production Set 6 integral
#    eliminating small-kE and large-kE double cancellation (~17 min, 1 core).
python3 -u submission/PC-007020/run_quad_check.py

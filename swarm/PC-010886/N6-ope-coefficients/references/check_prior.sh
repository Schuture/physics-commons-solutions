#!/usr/bin/env bash
# Optional reproduction of checks of related work. No step here is needed
# to read the certificate files or to replay the new proof.
set -euo pipefail
: "${1:?Specify a new working directory for the two downloads}"
mkdir -- "$1"
cd -- "$1"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PC10886_WORKERS=6
n2='https://raw.githubusercontent.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/05927cfa4ac309f3e62061de8c3c47c4a863c18a'
n6='https://raw.githubusercontent.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/5da13683f99632b9cb051e06a761bdc562a4d6ac'
curl -fsSL "$n2/PROOF.md" -o n2-PROOF.md
curl -fsSL "$n2/verify_pc10886.py" -o n2-verify_pc10886.py
curl -fsSL "$n6/proof.md" -o n6-proof.md
curl -fsSL "$n6/verify.py" -o n6-verify.py
curl -fsSL "$n6/mc_audit_data.json" -o mc_audit_data.json
sha256sum --check <<'DIGESTS'
fce441f0e56a03c0ea7a8f8cd0803a0c07e5dd0f2fbb399c2f7e3ecc3f26a861  n2-PROOF.md
0dc4aaf4a4a314ddbca9655769ab298eb9b576df6115120fe18e2f5b50e41b7e  n2-verify_pc10886.py
f1b381d9b5c07a63b01a2e0d7948bb9b3e951ad79c60ff68dbd3fc2e3276ba17  n6-proof.md
91201ac3bcdc1fd803f98cb1854cde0306d42866a695e91c2204892d8ae2781d  n6-verify.py
698598244d7a65adfe4c6f5cc34c7c18b42261706e756a7f6dc1542e5911962f  mc_audit_data.json
DIGESTS
python3 -B -S n2-verify_pc10886.py | tee 6652.log
python3 -B n6-verify.py | tee 4312.log

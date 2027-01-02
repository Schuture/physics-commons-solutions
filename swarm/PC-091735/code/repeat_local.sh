#!/usr/bin/env bash
# Run from the experiment root. No network operations are required with the supplied bundle.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
mkdir -p .tmp
run_dir=$(mktemp -d .tmp/repeat-i38.XXXXXX)
printf 'Repeat output directory is %s\n' "$run_dir"
./files/python files/review/sanity.py >"$run_dir/referee-rerun.txt"
cmp files/review/sanity.txt "$run_dir/referee-rerun.txt"
cmp submission/code/referee-rerun.txt "$run_dir/referee-rerun.txt"
printf 'PASS referee script\n'
for test_name in diagonalize identities scales extension_checks structure_checks network_checks circuit_checks
do
    ./files/python "submission/code/$test_name.py" >"$run_dir/$test_name.txt"
    diff -u "submission/code/$test_name.txt" "$run_dir/$test_name.txt"
    printf 'PASS %s\n' "$test_name"
done
for doc in core proofs
do
    tectonic --only-cached --keep-logs --outdir "$run_dir" "submission/$doc.tex"
    if grep -E 'LaTeX Warning|Overfull|Undefined control sequence|Missing character' "$run_dir/$doc.log"
    then
        printf 'Review TeX log for %s\n' "$doc"
        exit 1
    fi
    pdftotext -layout "$run_dir/$doc.pdf" "$run_dir/$doc.txt"
    pdftotext -layout "submission/$doc.pdf" "$run_dir/$doc-saved.txt"
    diff -q "$run_dir/$doc.txt" "$run_dir/$doc-saved.txt"
    printf 'PASS %s.pdf\n' "$doc"
done
(
    set +u
    source <lean-env>/scripts/env.sh
    cp -r <lean-env>/template "$run_dir/leancheck"
    file_path="$PWD/submission/lean/CutLemmas.lean"
    cd "$run_dir/leancheck"
    lake env lean -j 2 "$file_path" >../axioms.txt
)
diff -u submission/lean/check.txt "$run_dir/axioms.txt"
printf 'PASS Lean\n'
python3 check.py submission

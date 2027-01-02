# Reproducing the checks

The mathematical inequalities in the manuscript have analytic proofs. The scripts test the derivations and constants. They do not certify a thermodynamic limit or a probability asymptotic.

## One local command

From the project root, run `bash submission/code/repeat_local.sh`. This uses the provided Python environment, the local Tectonic cache, Poppler, and a fresh copy of the Lean template. It compares the text of both rebuilt PDFs with the submitted versions, checks the saved numerical outputs byte for byte, checks the Lean dependencies, and runs the format checker. It stores the new output under .tmp and skips all remote searches. If another platform changes printed rounding or PDF text extraction, use the separate commands below to inspect the differences.

## Local calculations

Use the project root as the working directory. The run used Python 3.12.16, NumPy 2.4.6, SciPy 1.17.1 and mpmath 1.3.0. The numerical scripts force single-threaded linear algebra through the import of `diagonalize.py`. Each script has a saved text output of the same name. Small floating-point differences can occur on different platforms.

```bash
export PYTHONDONTWRITEBYTECODE=1
mkdir -p .tmp
./files/python files/review/sanity.py > .tmp/referee-rerun.txt
diff -u files/review/sanity.txt .tmp/referee-rerun.txt
for name in diagonalize identities scales extension_checks structure_checks network_checks circuit_checks
do
    ./files/python "submission/code/$name.py" > ".tmp/$name.txt" || exit 1
    cat ".tmp/$name.txt"
done
```

* **Numerical.** The supplied rerun is recorded in `referee-rerun.txt`. It agreed byte for byte. The remaining scripts are independent implementations.
* **Numerical.** `diagonalize.py` builds the Hamiltonian by bit flips with the complex Pauli phases on the incoming basis string. It finds a lowest vector and diagonalizes each reduced density matrix. At sizes 6, 8, 10, 12 it checks 25, 91, 336, 1749 cuts up to complements. The four medians of the minimum von Neumann entropy per spin at seed 380125 are 0.20170111, 0.19830648, 0.17812824 and 0.16321733. The printed minima and maxima also match the referee to six decimals. The second batch uses seed 5439876. The largest residual in either batch is below 3e-12. The additional order-two and infinity minima are taken separately. The original idea's earlier small table had no seeds, so its particular random draws cannot be identified from the inputs.
* **Numerical.** `identities.py` changes basis to compute the commutator directly, compares to a finite energy derivative and tests the signed quadratic remainder. The paired singlets of the input's controlled case give zero signal. Crossing the internal pairing gives a nonzero signal of norm up to 1.01179. The largest commutator discrepancy is below 1.2e-14. Full finite measurement records give cross-energy error below 7e-16 and also test the energy cost of deleting measured sites.
* **Computer-assisted checks of arithmetic.** `scales.py` uses mpmath interval arithmetic at 65 decimal digits for the stated strict inequalities in the constant budgets. All checks print `pass`. The displayed values of the final parameters use ordinary 80-digit arithmetic and are numerical, with exact formulas in the manuscript.
* **Numerical.** `extension_checks.py` tests the two-end finite-difference expansion in three local dimensions, signed spectator commutators at orders 2–4 including the extra cosine array, the positive Gaussian product integral by separate Gauss–Hermite quadrature, the selector information identity, and the sum-of-squares localization identity. Maximum discrepancies are below 8e-14. This is a check of finite identities, with no extrapolation from a quadrature or Monte Carlo estimate.
* **Numerical.** `structure_checks.py` enumerates all 7776 Pauli records on a five-spin pure state. It checks conditional innovations and the tree telescoping formula. Other tests reconstruct centered block terms with weights depending on just one block, check five steps of the spectral recurrence at every interaction order through four, and compare the weak measurement channel to the double commutator. See `structure_checks.txt` for errors and the sampled entropy ratios.
* **Numerical.** `network_checks.py` tests the logarithmic-mean comparison to relative entropy, telescope of posterior information and centered energies, nuclear norm of the normalized outcome law, one-site measurement with product replacement, and the conditional flip model across a cut. The energy, information, replacement and flip identities have discrepancies at most 9e-16. The inequality ratios are on the predicted side of one.
* **Numerical.** `circuit_checks.py` tests the work-qubit product formulas at 70 digits, including the ninth-order error of the order-eight formula. A separate test explicitly computes the controlled-NOT copies and their removal. The seven-spin derivative includes the higher-degree sine correction. The final integer calculation adds the live copy trees by age in a padded schedule. Its constants are large. The asymptotic resource proof is in the text.

## Read-only literature screen

These checks use the system Python 3 with BeautifulSoup and Requests. They fetch public records by identifiers or by the short fixed search terms visible in the source. No private files or passages are sent. They are optional for the mathematical checks. Live responses, availability and indexing change. The cached output text records the run.

```bash
python3 files/review/scan.py --abstracts > .tmp/rerun-scan.txt
cat files/review/title_scan.txt files/review/abstract_scan.txt > .tmp/original-scan.txt
diff -u .tmp/original-scan.txt .tmp/rerun-scan.txt
python3 submission/code/lists.py --abstracts > .tmp/expanded-scan.txt
python3 submission/code/catalogs.py > .tmp/catalogs.txt
python3 submission/code/extras.py > .tmp/extras.txt
```

The supplied scan matched its saved output in the run. `lists.py` uses a new parser, an expanded filter, eleven categories and a separate cache under `.tmp/new-lists`. It checks the number of IDs on each page and records digests. The November and December 2026 lists yielded 16,189 distinct IDs and 84 candidate abstracts. Run without `--abstracts` for the title stage only. The web and GitHub code queries and the relevant primary references are described in the report. A finite screen cannot establish absence of other results.

The separate finite Lean checks are documented in `../lean/README.md`. From the run root the main PDF builds with `tectonic --only-cached submission/proofs.tex` on the supplied installation, or with ordinary Tectonic if the bundle is already available. The short proof builds identically with `submission/core.tex`.

**Reproducibility note.** A second independent fetch from an empty cache reproduced the full page-by-page ID digests, titles and abstract match lists. The first and second aggregate abstract digests started with b49ad21e and d258cb9c. Comparing all 84 local text pairs found two punctuation changes in 2612.34829, each from three hyphens to one. The saved expanded output is from the second fetch. The earlier six-category referee rerun was compared separately against its own saved output.

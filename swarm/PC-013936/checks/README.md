# Reproducing the checks

No calculation is needed to use the analytic formula or the proof of nonzero sign. The scripts here give checkable examples of the size of the effect. Paths in the following commands start at the run directory containing submission.

## Quick numerical calculator

To evaluate the paired slope at a chosen field, the first discrepancy and the first several cumulant slopes with NumPy and SciPy, see [predict.md](predict.md). For example

    python3 submission/checks/predict.py 3 1.0986122886681098 8 --cut 64

The script reports cutoff and mesh changes. For certified values use the enclosures below.

## Quick checks

These two scripts use only Python's standard library.

    python3 submission/checks/readback.py
    python3 submission/checks/polynomials.py

The first uses exact rational arithmetic on printed outward enclosures to check the rounded claims in the notes, including the conversion to absolute sixth slopes. It trusts the saved enclosures. The second checks the polynomial identities and root intervals of (X1)–(X3) exactly by finite interpolation and rational substitution. Its output is [polynomials.txt](polynomials.txt).

## Recompute the enclosures

Tested with NumPy 2.2.6, SciPy 1.15.3 and python-flint 0.9.0. On this machine NumPy and SciPy were already present. If needed, install the packages in a temporary directory and add it to the import path. For example

    mkdir -p .tmp
    export TMPDIR="$PWD/.tmp"
    python3 -m pip install --cache-dir "$TMPDIR/pip-cache" --target "$TMPDIR/deps" python-flint==0.9.0 numpy==2.2.6 scipy==1.15.3
    export PYTHONPATH="$TMPDIR/deps"
    bash submission/checks/reproduce.sh

The shell script runs sequentially and places all four results in a new directory under TMPDIR, then checks the rounded claims against those fresh files. The example solves use dense matrices. The script sets BLAS to one thread. The largest calculation uses 8200 nodes. Reproducing everything can take tens of minutes. Floating solutions are proposals only. The linear or nonlinear equation defects are independently evaluated in Arb, with contraction estimates, analytic Gauss quadrature bounds and continuum tail controls. Changes to the last digits of the proposals on other BLAS implementations are harmless if the verification passes.

| Calculation | Proof and commands | Saved output |
|--|--|--|
| First discrepancy at eight couplings | [certification.md](certification.md) | [certified.txt](certified.txt) |
| Paired slopes and a BFT gap bound at four finite biases/couplings | [finite.md](finite.md) | [finite.txt](finite.txt) |
| Absolute cumulant slopes at \(c/d=3\) | [absolute.md](absolute.md) | [absolute.txt](absolute.txt) |
| Variances in two junctions | [variance.md](variance.md) | [variance.txt](variance.txt) |

## Independent floating-point checks

These use NumPy and SciPy. Run in the checks directory. Use a fresh output path to preserve the supplied files. The direct flow is a separate solution of the stationary equations with the moving discontinuity tracked in the integration variable. See [flow.md](flow.md) for how to read [flow.txt](flow.txt) and [centered.txt](centered.txt). See [scaling.md](scaling.md) for the tests of the two coupling limits in [scaling.txt](scaling.txt). Here discretization and arithmetic errors are monitored by mesh refinement and residual checks. They are not certified enclosures.

    cd submission/checks
    python3 flow.py
    python3 centered.py
    python3 scaling.py

[Instructions for rebuilding the figures and PDF](../brief/README.md) use the saved interval data.

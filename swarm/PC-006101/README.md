# PC-006101 · Nonlinear susceptibility above six dimensions

**Partial result.** Consider the nearest-neighbour Ising spin glass with
symmetric bonds in $d>6$ at fixed $0 < T < T_c$. Assume full replica
symmetry breaking (RSB) in the selected Gibbs sector with $q\ge0$.
The tree-level prediction depends on what is summed.

* **Side-$L$ window in an infinite system.** Take the system size to infinity
  before $h\to0^+$, then grow the window. Apply the probe and measure
  magnetization within that window. The kernel
  $\widetilde G(p)\sim (\sqrt u/w)/p$ gives $G(r)\sim r^{-(d-1)}$ and
  $|\chi_3^{\rm win}|\sim L$ with a negative singular contribution.
* **Whole periodic box.** The sum over all separations selects $p=0$ exactly.
  For $L^{-d/4}\ll h\ll L^{-3/2}$, assuming the field dominates
  finite-size rounding, the prediction is
  $|\chi_3^{\rm per}|\sim h^{-2/3}$, so
  $L\ll |\chi_3^{\rm per}|\ll L^{d/6}$.
  It is of order $L$ only at the upper edge $h\sim L^{-3/2}$.
  Thus $h\propto L^{-a}$ with $3/2 < a < d/4$ gives a path-dependent
  power $2a/3$. The lower field scale comes from an extrapolation of a finite-size
  Sherrington–Kirkpatrick estimate. The zero-field power for a
  symmetry-selected periodic box remains open.

The $L^4$ inference uses the exponent of a different correlation function
and extrapolates a coarsening ansatz to equilibrium. See
[the solution](solution.md) §§1–2 for the derivation and §§3–4 for the
comparison and limitations.

## Reproduction

Run the verifier in this directory with Python 3, NumPy, SciPy and SymPy.
The recorded run used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0.

```sh
python3 verify_pc006101.py
```

The script uses one CPU core and writes
[verification_data.json](verification_data.json) beside itself. For just
the periodic Fourier projection, field derivatives and field paths, run
`python3 verify_pc006101.py --projection-only`. This prints the
`periodic_projection` section without rewriting the data.

The checks evaluate the replica theory and test kernels. They do not
simulate the finite-dimensional spin glass. The
[claim](result.json), [revised issue](issue.md) and
[reply](RESPONSE.md) accompany the solution.

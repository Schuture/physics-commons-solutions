# Revision report for PC-010110

## Result

The revision takes the narrowing option in review item 1. Repeated vacuum observations on specified static slices may leave the lapse or generator undetermined. The leading large-mass scalar rates give $d_h$ for each fixed pair. Exact equality of the full equal-time vacuum holds in the Möbius example. The latter supports a specific motion test with fixed subsystem labels, zero shift, unit lapse and a spatial cycle obtained by choosing the two largest-MI neighbors at each site.

The limiting ring rays start at the same event and have the same initial velocity. They differ by $\pi/3$ at time $\pi/3$. With 6,144 sites the deformed packet ends 1.03221 rad from the product prediction and 0.01498 rad from its own ray. Matching the straight line to the measured packet velocity at that size gives a gap of 1.03294 rad. An independent spectral calculation in the unoccupied momentum block checks the launch speeds and the site evolution. The proof and error separation are in `solution.md` §3, `certificate.md` and `numerics.md` Table 2C.

For the original Gaussian lapse well the central synchronous metric coefficient at $\tau/L_c=0.5$ is 0.770151153. The finest direct integration of nearby geodesics gives 0.770152364. Keeping the static $h$ while replacing $N$ by one leaves that coefficient at 1. This example explains why the original bound and lensing comparisons do not test Cao and Carroll's synchronous construction. Table 1C now matches initial velocity, and Table 3B distinguishes packet readouts and prescribed reference rays. The ratio 0.4930 is a comparison of two null rays.

## Reproduction

The scripts use Python 3.10 or later with NumPy and SciPy. The recorded runs used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3 on one CPU thread. Run `python3 -B audit_tables.py` on the included data to check the printed tables against the archived JSON. This gave 81 rows, 661 cells and zero discrepancies. Some printed roundoff residuals depend on the numerical libraries, so use the separate tolerance checks in `verify.py` for new runs.

To regenerate the data and check them, run the following commands in the directory containing `solution.md`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B run_slicing.py
python3 -B run_matched.py
python3 -B run_experiments.py
python3 -B run_refinements.py
python3 -B run_diagnostics.py
python3 -B verify.py
```

The first five commands regenerate the five data files listed in `result.json`. The final command also works directly on the included data. It uses a variational equation for the normal congruence, independent momentum-space evolution, an analytic angular moment sum, and controls on the covariance and ray calculations.

A clean rerun from the scripts regenerated all five JSON data files byte for byte in the stated environment. The maximum difference between the site and momentum calculations of the packet center was $5.773\times10^{-15}$ rad. The two evaluations of the transported continuum center agreed within $4.441\times10^{-16}$ rad. These comparisons test the numerical implementation. The physical errors relative to a point ray are larger, as shown in Table 2C.

The external `python3 check.py submission` format check reports `valid: true` and `format ok`. Its L0 result is not a physics validation.

## Sources consulted

The supplied problem statement, issue, review, original manuscript, code and data define the question and scope. The following primary sources and mathematical references were consulted online.

* [Carroll, pp. 10–11](https://arxiv.org/pdf/2103.09780#page=10) distinguishes spatial reconstruction from joining slices and asks whether probes follow the resulting geodesics.
* [Cao, Carroll and Michalakis, §§III B–C](https://arxiv.org/pdf/1606.08444#page=11) give the MI distance graph. [Cao and Carroll, assumptions A2–A7](https://arxiv.org/pdf/1712.02803#page=5) and [§IV](https://arxiv.org/pdf/1712.02803#page=18) describe the area and dynamical assumptions, including the synchronous slicing.
* [Hsu, Eq. (1.1)](https://sites.math.northwestern.edu/~ehsu/Heat%20Kernel%20on%20Noncompact%20Manifolds.pdf#page=1) states the short-time heat-kernel formula with generator $\Delta/2$.
* [Katsura](https://arxiv.org/abs/1104.1721) and [Okunishi](https://arxiv.org/abs/1603.09543) give context for common vacua and Möbius quantization. [Dubail et al.](https://arxiv.org/abs/1606.04401), [Tonni et al.](https://arxiv.org/abs/1712.03557) and [Bonsignori and Eisler](https://arxiv.org/abs/2403.14766) discuss inhomogeneous systems and modular Hamiltonians.
* The earlier results listed with the problem are [Rhyno et al.](https://arxiv.org/pdf/2602.15524#page=3), [Burman, Krishnan and Parajuli](https://arxiv.org/abs/2604.05901) and [Cao et al.](https://arxiv.org/abs/2606.10004). Their comparisons involve engineered couplings, dynamics in a given metric and the Hamiltonian spectrum respectively.

## Open issues

The synchronous geometry calculation assumes the physical metric. No entanglement inversion on those new slices has been performed. Free fall in P2 and in a general dynamical bulk-entanglement reconstruction is unresolved. The scalar argument does not settle inference from full finite-mass data. No curved spinor decay theorem or general gapped modular or entropy limit is claimed. The ring test uses a prescribed clock and has no dynamical gravity. Finite lattice and beam errors restrict interpretation of the other numerical diagnostics.

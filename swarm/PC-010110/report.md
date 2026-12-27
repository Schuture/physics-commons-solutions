# Summary and reproducibility report for PC-010110

## Result

This submission establishes a **partial result** aligned across [solution.md](solution.md), [result.json](result.json), [README.md](README.md), [certificate.md](certificate.md), and [numerics.md](numerics.md). Repeated equal-time vacuum observations on specified static slices can leave the lapse or time generator undetermined. For a minimally coupled constant-mass real scalar, the leading large-mass decay rates of $\langle\phi\phi\rangle$ and $\langle\pi\pi\rangle$ yield $d_h$ for each fixed distinct pair $x \ne y$ independently of $N$ (whereas finite-mass correlators can depend on $N$). For Dirac fields, only the Hamiltonian factorization, resolvent identity, and numerical comparisons are retained; no curved spinor decay theorem, entropy limit, or modular-operator limit is claimed.

In the Möbius family, exact equality of the full equal-time vacuum (and, in a common factorizing regulator preserving the identity, all equal-time reduced density matrices and modular Hamiltonians on their support at fixed subsystem labels) holds across $H_\beta$. This supports a specific motion test on the free-fermion ring using fixed subsystem labels, zero shift, unit lapse in the same Hamiltonian clock, and a spatial cycle obtained from each site's two largest mutual-information partners via shortest paths. The limiting uniform ($\beta=0$) and deformed ($\beta=\tfrac{1}{2}\log 3$) rays start at $\theta_0=\pi/3$ with the same limiting initial velocity $1$ and differ by $\pi/3$ rad at $t=\pi/3$ ($2\pi/3$ vs. $\pi$). At $L=6144$ sites, the deformed packet ends $0.01498$ rad from its own null ray and $1.03221$ rad from the unit-speed product endpoint ($1.03294$ rad from the straight line at its measured initial velocity). An independent spectral calculation in the unoccupied momentum block checks the launch speeds and site evolution. The proof and error separation are in [solution.md](solution.md) §3, [certificate.md](certificate.md), and [numerics.md](numerics.md) Table 2C.

Free fall in the Cao–Carroll synchronous construction (P2) remains open. For the 1D Gaussian lapse well, the central synchronous metric coefficient at $\tau/L_c=0.5$ is $\cos^2(0.5) \approx 0.770151153$, and the finest direct integration of nearby geodesics gives $0.770152364$ ([run_slicing.py](run_slicing.py)), whereas keeping the static spatial metric $h$ with $N=1$ leaves that coefficient at $1$. Table 1C includes a matched initial-velocity product reference, and Table 3B distinguishes packet readouts from prescribed reference rays at fixed input spatial geometry; the weak-field lensing ratio $0.4930$ compares two prescribed null rays.

## Reproduction

The scripts require Python 3.10 or later with NumPy and SciPy. Verification runs used Python 3.10.19, NumPy 2.2.6, and SciPy 1.15.3 on one CPU thread. Run `python3 -B audit_tables.py` on the included data to check all printed tables against the archived JSON files (81 rows, 661 cells, 0 discrepancies). Because machine-level roundoff residuals and clipped matrix logarithms can vary across linear algebra libraries, use the tolerance checks in `verify.py` after regenerating data on another environment.

To regenerate all five JSON data files listed in [result.json](result.json) and verify them:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B run_slicing.py
python3 -B run_matched.py
python3 -B run_experiments.py
python3 -B run_refinements.py
python3 -B run_diagnostics.py
python3 -B verify.py
```

A clean single-thread rerun reproduced all five JSON data files byte for byte in the stated environment. In [verify.py](verify.py), the maximum difference between the site-space and momentum-space packet centers was $5.773\times 10^{-15}$ rad, and the two evaluations of the transported continuum packet center agreed within $4.441\times 10^{-16}$ rad.

## Sources consulted

* [Carroll, pp. 10–11](https://arxiv.org/pdf/2103.09780#page=10) distinguishes spatial reconstruction from joining slices and asks whether probes follow the resulting geodesics.
* [Cao, Carroll and Michalakis, §§III B–C](https://arxiv.org/pdf/1606.08444#page=11) give the MI distance graph. [Cao and Carroll, assumptions A2–A7](https://arxiv.org/pdf/1712.02803#page=5) and [§IV](https://arxiv.org/pdf/1712.02803#page=18) describe the area and dynamical assumptions, including the synchronous slicing.
* [Hsu, Eq. (1.1)](https://sites.math.northwestern.edu/~ehsu/Heat%20Kernel%20on%20Noncompact%20Manifolds.pdf#page=1) states the short-time heat-kernel formula with generator $\Delta/2$.
* [Katsura](https://arxiv.org/abs/1104.1721) and [Okunishi](https://arxiv.org/abs/1603.09543) give context for common vacua and Möbius quantization. [Dubail et al.](https://arxiv.org/abs/1606.04401), [Tonni et al.](https://arxiv.org/abs/1712.03557) and [Bonsignori and Eisler](https://arxiv.org/abs/2403.14766) discuss inhomogeneous systems and modular Hamiltonians.
* The earlier results listed with the problem are [Rhyno et al.](https://arxiv.org/pdf/2602.15524#page=3), [Burman, Krishnan and Parajuli](https://arxiv.org/abs/2604.05901) and [Cao et al.](https://arxiv.org/abs/2606.10004). Their comparisons involve engineered couplings, dynamics in a given metric, and the Hamiltonian spectrum respectively.

## Open issues

The synchronous geometry calculation assumes the physical metric; no entanglement inversion on those synchronous slices has been performed. Free fall in P2 and in a general dynamical bulk-entanglement reconstruction remains open. The scalar argument does not settle inference from full finite-mass data. No curved spinor decay theorem or general gapped entropy or modular-operator limit is claimed. The ring test uses a prescribed clock and has no dynamical gravity. Finite lattice and beam errors restrict interpretation of the other numerical diagnostics.

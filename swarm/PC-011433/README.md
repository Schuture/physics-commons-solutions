# PC-011433 · Drive-belt billiard flows and related circular arcs

**Partial result.** The contribution is a direct physical-time obstruction to exponential and stretched-exponential mixing for drive-belt stadia and related circular-arc tables. The proof also rules out the rapid-mixing estimate of Bálint and Melbourne on the ordinary collision suspension. The required focusing arc is longer than a semicircle. Its closed disk lies in the table, with the open disk in the interior. Drive-belts satisfy these conditions because they are convex hulls of two disks with unequal radii joined by common outer tangents.

For an arc of radius $R$ and angle $2\phi>\pi$, a smooth angular-momentum cutoff at time $t_m=2mR$ gives $C_{f_m,f_m}(t_m)\ge c_2/(2t_m)$. Here $c_2=(\phi-\pi/2)^2R^3/(48\pi|Q|)$ and $|Q|$ is the table area. The observable varies with $m$. A separate Baire category argument produces fixed smooth pairs for which every stretched-exponential estimate fails. It leaves the optimal fixed-pair decay rate undetermined.

## Prior work and scope

- [Mohr and Zhang, arXiv:1709.00528, §6.2.2, Theorem 21](https://arxiv.org/pdf/1709.00528#page=30) already give a nonstandard $\sqrt{n\log n}$ limit theorem for the skewed (drive-belt) **collision map** under their hypotheses. The proof here follows the **flow** for a prescribed physical time.
- For **straight Bunimovich stadia** the obstruction is known. [Bálint, Butterley and Melbourne, arXiv:1710.02671, §§9.3–9.4](https://arxiv.org/pdf/1710.02671#page=55) use the [Bálint–Gouëzel limit theorem, arXiv:math/0502453](https://arxiv.org/pdf/math/0502453#page=5) to exclude $o(1/t)$ autocorrelation decay for typical fixed Hölder observables. The unfolding argument in §3 is an alternative elementary proof of the fast-mixing obstruction.
- This submission leaves exponential mixing for dispersing flows with positive-angle corners or zero-angle cusps, and for Bunimovich flowers, open.

## Reading guide

[The solution](solution.md) describes the prior results in §1, gives the physical-time proof in §2 and the straight-stadium comparison in §3, and explains the limits of the result in §4. Section 5 describes the numerical checks. [The issue text](issue.md), [review reply](RESPONSE.md) and [structured claim](result.json) accompany it.

## Reproduce the checks

Run from this folder with Python 3 and NumPy. The reference run used Python 3.10.19 and NumPy 2.2.6.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_billiards.py
```

The script uses fixed seeds and rewrites [verification_data.json](verification_data.json). To keep that file untouched, pass `--output rerun.json`. The data include summaries of the support-box samples, the order-16, 32 and 64 quadrature results, and checks of individual trajectories. The last digits of floating-point results can vary by platform. The proof in §2 is independent of the numerical tests.

For a shorter check run `python3 -B test_geometry.py -v`. The eight tests include direct integration of reflected trajectories at $m=1,3$ as a check on the quadrature formula. They also cover support and core box vertices near both angle limits and for almost equal radii, all four boundary pieces, polygon families, cutoff symmetry, rescaling of length and time, straight-stadium unfolding and the cusp midpoint convention.

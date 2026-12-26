# PC-003818 revision report

## Result

The revised submission gives a local stability criterion for a specified alternating update near a regular, radially nondegenerate index-one bounce. Eliminating the tangent variable gives the positive Schur complement in Theorem 1. The one-step linearization on a symmetric grid contracts for $0<\alpha<2/\lambda_{\max}(S_\perp)$. The conditions on the starting path, inner solve and discretization are in Part A.

The original 70-point spline step was 12.149 times the reference curvature estimate. Reducing the step to 0.75 of the estimate gave 800 consecutive error decreases on each grid. The weighted profile error fell from 0.277976 to 0.210233 on 70 points and from 0.277492 to 0.037515 on 25. The clipped tangential solve hit its cap. These are finite-run observations.

Part B evaluates and validates the previously established three-dimensional coupled scalar determinant. It uses a differentiated regular column for translations and subtracts a further trace term in the angular sum. The normalized cofactor calculation agrees with the differentiated column at radius 22 to relative differences $2.03\times10^{-10}$ for two fields and $2.89\times10^{-10}$ for three fields. Both calculations share the homogeneous solutions. There are also Fredholm and finite-difference checks on selected waves.

For `M1_curved` the log absolute primed ratio is 15.231900 at cutoff 140 and about 15.231859 with the modeled tail. The scalar factor is about $4.92543\times10^{-4}$ in the benchmark units. The translational collective-coordinate factor is separate.

## Reproduction

Use the directory containing `solution.md`. The two review checks are independent of the long angular sums.

```bash
python3 spline_check.py
python3 zero_mode_check.py
bash reproduce.sh
```

The shell driver sets the number of numerical threads to one. It writes the Part A and Part B tables, the extended partial-wave data and both review checks. The ODE driver can integrate groups of partial waves with shared radial steps. Selected waves are integrated separately to check the numerical impact. The tests use Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0. The supplied `python3 check.py submission` command is run from the parent folder and tests format only.

## Sources

The starting material comprised the platform problem, original issue, numbered review, submitted analysis, numerical source and tables. The primary papers consulted in the revision were

* [Ekstedt, arXiv:2104.11804](https://arxiv.org/pdf/2104.11804), Appendix B.1, Secs. 5.2 and 6.4 and Appendix D, for matrix GY, translation removal and the numerical example.
* [Blinov and Morrissey, arXiv:1310.4174](https://arxiv.org/pdf/1310.4174), Appendix A, for the scaling and single-negative-mode argument.
* [Wainwright, arXiv:1109.4189](https://arxiv.org/pdf/1109.4189), Sec. 2.2 and Fig. 5, and [Athron et al., arXiv:2305.02357](https://arxiv.org/pdf/2305.02357), Sec. 3.4.1, for path updates and step sizes.
* [Hua and Zhu, arXiv:2501.15236](https://arxiv.org/pdf/2501.15236), the earlier platform reference on field-dependent wave-function factors.
* [Ekstedt, Gould and Hirvonen, arXiv:2308.15652](https://arxiv.org/pdf/2308.15652), Eq. (42), for higher-order WKB acceleration, and [Ivanov et al., arXiv:2202.04498](https://arxiv.org/pdf/2202.04498), Eq. (2.2), for the thin-wall benchmark.

## Remaining limitations

The analysis does not select a global decay saddle from an arbitrary initial path. Convergence of a moving spline implementation, a realization of the inner-loop block counterexample by a smooth index-one bounce and numerical control at extreme mass splittings or in coupled thin walls remain open. The determinant estimates are conditional on the numerical profile, cutoffs and extrapolation. Gauge, fermion and noncanonical kinetic sectors are outside this calculation.


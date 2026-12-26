# PC-003818 revision report

## Result

This partial result gives a local stability criterion for a specified alternating update near a regular, radially nondegenerate index-one bounce. The solution credits Blinov and Morrissey, Appendix A, for the scaling and path minimality argument. Eliminating the tangent variable gives the positive Schur complement in Theorem 1. The one-step linearization on a symmetric grid contracts for $0<\alpha<2/\lambda_{\max}(S_\perp)$. The conditions on the starting path, inner solve and discretization are in Part A.

The original 70-point spline step was 12.149 times the reference curvature estimate. Reducing the step to 0.75 of the estimate gave 800 consecutive error decreases on each grid. The weighted profile error fell from 0.277976 to 0.210233 on 70 points and from 0.277492 to 0.037515 on 25. The clipped tangential solve hit its cap. These are finite-run observations.

Part B identifies Ekstedt as the closest prior work and validates an implementation of the three-dimensional coupled scalar determinant. It uses a differentiated regular column for translations and subtracts a further trace term in the angular sum. The normalized cofactor calculation agrees with the differentiated column at radius 22 to relative differences $2.03\times10^{-10}$ for two fields and $2.89\times10^{-10}$ for three fields. Both calculations share the homogeneous solutions. Independent finite differences give primed radial ratios of 0.07410427 and 0.08198460, compared with 0.07409726 and 0.08198006 from the column calculation. The Fredholm estimate for the first is 0.07409712. These checks share the numerical background.

For `M1_curved` the log absolute primed ratio is 15.231900 at cutoff 140 and about 15.231859 with the modeled tail. The scalar factor is about $4.92543\times10^{-4}$ in the benchmark units. The translational collective-coordinate factor is separate. The leading and higher-order subtractions give changes of 0.04041 and $6.94\times10^{-5}$ respectively from cutoffs 100 to 140. At 140 two summations of the fitted inverse-fourth-power tail differ by $4.33\times10^{-7}$ in the log. This measures sensitivity to that model's summation rule.

## Reproduction

Run the following commands in the directory containing `solution.md`. The first checks the data as supplied. The next two rerun the review checks without the angular sums. The last redraws the figure.

```bash
python3 verify_tables.py
python3 spline_check.py
python3 zero_mode_check.py
python3 plot_spline.py
```

To regenerate all numerical outputs, run `bash reproduce.sh`. The shell driver uses one numerical thread. It writes the Part A and Part B tables, the extended partial-wave data, both review checks and the spline plot, then checks the tables. The ODE driver can integrate groups of partial waves with shared radial steps. Selected waves are integrated separately to check the numerical impact. The tests use Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and mpmath 1.3.0. The supplied `python3 check.py submission` command is run from the parent folder and tests format only.

The reply for the platform is in `RESPONSE.md`. The proposed replacement for the original issue title and body is in `issue.md`.

## Checks performed

I ran the numerical stages separately to regenerate the five JSON tables. In a clean copy I repeated the finite-difference checks, the cofactor comparison and the two main coupled calculations. For `M1_curved` a direct `compute_full_det_3d` calculation through 140 agreed with the extended cutoff-100 run to within $10^{-12}$ in the log. The `M4_three_field` log at 80 matched. These comparisons check repeatability and the grouping of the ODEs. They do not measure the full physical or numerical uncertainty.

I also ran the archived `run_arclength_cosmo_test` with its update code unchanged, using the same profile, perturbation and step inputs as in `spline_check.py`. The original function normally returns a sample of the errors. A Python return trace (`sys.settrace`) read the full error list at function exit. It matched `error_by_updates` for all 80 profile evaluations at the old step and all 801 evaluations at the reduced step on each grid.

The standard-library verification reconstructs the radial thresholds, spline curvature rates and error counts, the cofactor ratios, the finite-difference and Fredholm extrapolations and the angular sums. I also checked the rounding of the numerical tables against the JSON outputs. The supplied format checker returned `format ok`.

## Sources

The starting material comprised the platform problem, original issue, numbered review, submitted analysis, numerical source and tables. The primary papers consulted in the revision were

* [Ekstedt, arXiv:2104.11804](https://arxiv.org/pdf/2104.11804), Appendix B.1, Secs. 5.2 and 6.4 and Appendix D, for matrix GY, translation removal and the numerical example.
* [Blinov and Morrissey, arXiv:1310.4174](https://arxiv.org/pdf/1310.4174), Appendix A, for the scaling and single-negative-mode argument.
* [Wainwright, arXiv:1109.4189](https://arxiv.org/pdf/1109.4189), Sec. 2.2 and Fig. 5, and [Athron et al., arXiv:2305.02357](https://arxiv.org/pdf/2305.02357), Sec. 3.4.1, for path updates and step sizes.
* [Hua and Zhu, arXiv:2501.15236](https://arxiv.org/pdf/2501.15236), the earlier platform reference on field-dependent wave-function factors.
* [Ekstedt, Gould and Hirvonen, arXiv:2308.15652](https://arxiv.org/pdf/2308.15652), Eq. (42), for higher-order WKB acceleration, and [Ivanov et al., arXiv:2202.04498](https://arxiv.org/pdf/2202.04498), Eq. (2.2), for the thin-wall benchmark.

For presentation checks I used markdown-it-py for tables and [KaTeX 0.16.11](https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js) for equation rendering. I inspected the SVG rendered with librsvg and Cairo. These presentation tools are independent of the numerical scripts and the standard-library SVG writer.

## Remaining limitations

The analysis does not select a global decay saddle from an arbitrary initial path. Convergence of a moving spline implementation, a realization of the inner-loop block counterexample by a smooth index-one bounce and numerical control at extreme mass splittings or in coupled thin walls remain open. The determinant estimates are conditional on the numerical profile, cutoffs and extrapolation. Gauge, fermion and noncanonical kinetic sectors are outside this calculation.


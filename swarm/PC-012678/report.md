# PC-012678 revision report

## Result and scope

This is a partial result for homogeneous, isotropic, tree-level Einstein–scalar saddles. The endpoint equations alone do not choose an intermediate finite EAdS surface. Two different cuts with a common real final pair and identical total action are given exactly in `CERTIFICATE.md`. A regular scalar perturbation shows how the field at the cut changes as well. A dual regulator that specifies a surface supplies additional input.

For the quadratic $m^2/H^2=20/9$ model the two rays of **one** saddle have different scalar phases and equal limiting regulated actions. The constant in $a(a^2V-3)$ cancels and the finite counterterm agrees on both rays. Theorem 2 of `solution.md` gives the first nonzero difference. With $H=1$, $|\phi_0|=0.8$ and $y_f=6$, the magnitude of the action difference falls from 8.61643 at height 6 to 0.0213224 at 24 and $7.153\times10^{-6}$ at 48. Its exponential decay rate over heights 21–24 is 0.33333337. Both rays give $-2.34050387-38.09314263i$ at the compactified endpoint, while the separation of the rescaled sources tends to 7.11837.

For $m^2/H^2=5/4$ the horizontal constant in the integrand is $\alpha_r^2c_r/8$. After subtracting the complex power divergences the real horizontal remainder at height 20 is 4.04683245, close to the prediction 4.04683247. Eliminating the powers by finite differences gives 4.04683177. This qualifies a remark on lower masses in Hertog and Hartle. Their analysis uses the open interval $(2,9/4)$. The double-root example at $9/4$ is outside that interval.

## Reproduction and checks

In the directory containing `solution.md`, use Python 3 with mpmath, SymPy, NumPy and SciPy. Version information and the data index are in `README.md`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 fg_symbolic_proof.py
python3 two_leg_check.py
python3 certificate.py
python3 exact_models.py
python3 abjm_extra.py
python3 complex_ode_study.py
python3 patch_checks.py
python3 verify_results.py
python3 two_leg_check.py --refine-shot
```

For a quick check, `verify_results.py` reads the supplied data and reconstructs the action differences and the resonant subtraction without a new ODE run. The symbolic calculation checks the coefficients in the action, constraint and scalar equations. `two_leg_check.py` integrates the regulated sum to the UV endpoint separately on each ray. Direct Taylor integration in complex time through height 24 differs by less than $2\times10^{-11}$. The radius-matched real-metric check appears in §3.1. `certificate.py` verifies the pure dS counterexample and rational inequalities for a common outer region. The comparison of the shot to the sufficient initial bounds is numerical. The SP shooting and continuation through the interior are not interval certified. The optional final command reconstructs the stored shooting parameters by applying one more Newton step to the rounded Model 3a output. The platform format checker tests file presence, minimum sizes and JSON structure only.

A fresh run of the seven calculation scripts reproduced the numerical data. The additional stored digits in two $5/4$ coefficients allow the verifier to reconstruct the horizontal remainders from the raw integrals to an absolute tolerance of $10^{-15}$. This checks arithmetic on the saved data, separate from the convergence of the bulk solution. The numerical tables were compared with the JSON at the displayed precision. Document and code checks used Mistune, latex2mathml and Ruff.

## Sources consulted

The problem statement, posted issue, original submission and two review requests were compared with the following sources.

- [Lehners, Review of the No-Boundary Wave Function, §5.2](https://arxiv.org/html/2303.08802v3#S5.SS2) poses the finite contour-splitting question.
- [Hertog and Hartle, Holographic No-Boundary Measure, §§IV–VI and Appendix A](https://arxiv.org/pdf/1111.6090) gives the pure gravity cancellation, [mass restriction](https://arxiv.org/pdf/1111.6090#page=18) and [§V.3 (PDF §V.C), Eq. (5.14)](https://arxiv.org/pdf/1111.6090#page=21) for the limiting phase and its independence from the interior.
- [Hertog, Pauwels and Venken, §§2–3](https://arxiv.org/pdf/2411.18396) treats the restricted ABJM family and the different solutions with reciprocal parameters.
- [Hertog and van der Woerd, §3](https://arxiv.org/pdf/1509.03291#page=11) discusses the curved contour in slow roll.
- [NIST DLMF 15.8.2](https://dlmf.nist.gov/15.8.E2) supplies the hypergeometric connection formula used in Theorem 3.

## Still open

The calculation does not match a specified finite field theory regulator to a bulk surface or settle which saddle, orientation or integration cycle contributes. General inhomogeneous or anisotropic data and loop corrections also remain open. The opposite actions of the two restricted ABJM solutions do not imply different limiting actions on two rays of one analytic continuation.

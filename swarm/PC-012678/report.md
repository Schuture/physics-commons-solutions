# PC-012678 revision report

## Result and scope

This is a partial result for homogeneous, isotropic, tree-level Einstein–scalar saddles. The endpoint equations alone do not choose an intermediate finite EAdS surface. Two different cuts with a common real final pair and identical total action are given exactly in `CERTIFICATE.md`. A regular scalar perturbation shows how the field at the cut changes as well. A dual regulator that specifies a surface supplies additional input.

For the quadratic $m^2/H^2=20/9$ saddle ($H=1$, $|\phi_0|=0.8$, $y_f=6$), the minus ray $x_a^-=x_r-\pi/2$ connects smoothly via $\Gamma_-$ to the regular South Pole $\tau=0$ (forming a regular EAdS filling), whereas the plus ray $x_a^+=x_r+\pi/2$ is **not** shown to be a regular Euclidean AdS filling. Following $x_a^+$ downward from $y=6$ reaches $y=0$ with $|a|\simeq1.24930$ ($a\simeq-0.48201-1.15257i$) and grows again for $y<0$; tracing $\Gamma_+=\{\operatorname{Re}a=0,\ \operatorname{Im}a<0\}$ downward terminates at the kinetic-dominated crunch branch point $\tau_2\simeq2.85109205+0.30898670\,i$. Between $x_r$ and $x_a^+$ on the upper continuation sheet there are two crunch branch points, $\tau_1\simeq2.28590520+1.23451335\,i$ and $\tau_2\simeq2.85109205+0.30898670\,i$, with $a\sim c_j(\tau-\tau_j)^{1/3}$ and $\phi\sim\mp\sqrt{2/3}\log(\tau-\tau_j)$. Reaching the plus asymptotic ray of Theorem 2 from the South Pole therefore requires a connector in the **upper homotopy class** passing above $Hy\approx1.24$ (going along the real axis $0\to x_a^+$ and then up gives a different continuation with $a\simeq-69.5700+59.1912i$ at $y=6$, and passing between $\tau_1$ and $\tau_2$ gives a third continuation). Treating $x_a^+$ as an asymptotic ray of this upper continuation rather than a second EAdS leg, the two rays share the same limiting regulated action ($-2.34050387-38.09314263i$, with difference decaying as $e^{-Hy_h/3}$ from 8.61643 at height 6 to 0.0213224 at 24 and $7.153\times10^{-6}$ at 48, rate 0.33333337 over heights 21–24) and the same leading metric, while the rescaled scalar sources remain distinct (separation tending to 7.11837).

For $m^2/H^2=5/4$ the horizontal constant in the integrand is $\alpha_r^2c_r/8$. After subtracting the complex power divergences the real horizontal remainder at height 20 is 4.04683245, close to the prediction 4.04683247. Eliminating the powers by finite differences gives 4.04683177. This qualifies a remark on lower masses in Hertog and Hartle. Their analysis uses the open interval $(2,9/4)$. The double-root example at $9/4$ is outside that interval.

## Reproduction and checks

In the directory containing `solution.md`, use Python 3 with mpmath, SymPy, NumPy and SciPy. Version information and the data index are in `README.md`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 fg_symbolic_proof.py
python3 two_leg_check.py
python3 plus_ray_homotopy.py
python3 certificate.py
python3 exact_models.py
python3 abjm_extra.py
python3 complex_ode_study.py
python3 patch_checks.py
python3 verify_results.py
python3 two_leg_check.py --refine-shot
```

For a quick check, `verify_results.py` reads the supplied JSON data and verifies the two-ray action differences, the plus-ray homotopy and branch-point checks, and the $5/4$ resonant subtraction without a new ODE run. `fg_symbolic_proof.py` checks the action, constraint and scalar coefficients as well as the antipodal double pole of the $m^2=2$ linear scalar. `two_leg_check.py` integrates the regulated sum to the UV endpoint separately on each ray in the upper continuation. `plus_ray_homotopy.py` verifies the interior crunch branch points $\tau_1,\tau_2,\tau_3$, downward continuations of $x_a^+$ and $\Gamma_\pm$, loop monodromy, singularity-free interior grid scans, and the upper, middle, and lower homotopy classes. `certificate.py` verifies the pure dS counterexample and rational inequalities for a common outer region. The obsolete `result_draft.json` has been removed.

## Sources consulted

The problem statement, posted issue, original submission and review requests were compared with the following sources.

- [Lehners, Review of the No-Boundary Wave Function, §5.2](https://arxiv.org/html/2303.08802v3#S5.SS2) poses the finite contour-splitting question.
- [Hertog and Hartle, Holographic No-Boundary Measure, §§IV–VI and Appendix A](https://arxiv.org/pdf/1111.6090) gives the pure gravity cancellation, [mass restriction](https://arxiv.org/pdf/1111.6090#page=18) and [§V.3 (PDF §V.C), Eq. (5.14)](https://arxiv.org/pdf/1111.6090#page=21) for the limiting phase and its independence from the interior.
- [Hertog, Pauwels and Venken, §§2–3](https://arxiv.org/pdf/2411.18396) treats the restricted ABJM family and the different solutions with reciprocal parameters.
- [Hertog and van der Woerd, §3](https://arxiv.org/pdf/1509.03291#page=11) discusses the curved contour in slow roll.
- [NIST DLMF 15.8.2](https://dlmf.nist.gov/15.8.E2) and [NIST DLMF 15.4.23](https://dlmf.nist.gov/15.4.E23) supply the hypergeometric connection and antipodal-pole formulas used in Theorems 2 and 3.

## Still open

The calculation does not match a specified finite field theory regulator to a bulk surface or settle which saddle, orientation or integration cycle contributes. For the $m^2/H^2=20/9$ shot, the plus ray is only an asymptotic ray of the upper continuation rather than an established regular EAdS filling. General inhomogeneous or anisotropic data and loop corrections also remain open. The opposite actions of the two restricted ABJM solutions do not imply different limiting actions on two rays of one analytic continuation.

# PC-012678 · Finite EAdS cuts in the holographic no-boundary proposal

[Solution](solution.md) · [Revised issue notes](issue.md) · [Response to review](RESPONSE.md) · [Result record](result.json)

In the homogeneous model, fixing the saddle and final cosmological fields leaves a choice of where to read the intermediate fields, unless a cutoff matching rule has been supplied. Moving a split within the same regular continuation leaves the total on-shell action unchanged.

For the **same** quadratic $m^2/H^2=20/9$ saddle ($|\phi_0|=0.8$, $Hy_f=6$), the minus ray $x_r-\pi/(2H)$ connects smoothly via $\Gamma_-$ to the regular South Pole (forming a regular EAdS leg), whereas the plus ray $x_r+\pi/(2H)$ is **not** shown to be a second regular Euclidean AdS filling: following it down to $y=0$ reaches $|a|\approx1.25$, tracing $\Gamma_+$ downward ends at a crunch branch point near $H\tau\approx2.85+0.31i$, and reaching the plus asymptotics from the South Pole requires the **upper homotopy class** passing above interior branch points near $H\tau\approx2.29+1.23i$ and $2.85+0.31i$ (a connector above $Hy\approx1.24$; going along the real axis and then up gives a different continuation). Calling the plus ray an asymptotic ray of the continuation rather than a second EAdS leg, the regulated ray actions at $Hy_h=6$ are $-8.996-32.705i$ (minus leg) and $-10.412-41.204i$ (plus ray). Their difference decays as $e^{-Hy_h/3}$. The common limit in the stated $H=1$ scheme is $-2.34050-38.09314i$. The leading boundary metrics coincide. Only the limiting rescaled scalar sources differ, by their phases $e^{\pm 2\pi i/3}$ relative to the same dS amplitude. See Theorem 2 and §3.2 of [the solution](solution.md).

[Hertog and Hartle, §V.3 (PDF §V.C), Eq. (5.14)](https://arxiv.org/pdf/1111.6090#page=21) give the minus-leg limiting phase $e^{-i\pi\lambda_-/2}$ and its independence of the interior. [Their analysis](https://arxiv.org/pdf/1111.6090#page=18) assumes $2<m^2/H^2<9/4$. The $5/4$ calculation qualifies their remark about smaller positive masses. The $9/4$ endpoint is outside that interval.

## Quick checks with the supplied data

Run `python3 verify_results.py` with mpmath. It recomputes the action gaps, phase factors and raw-action extrapolations, checks the plus-ray homotopy and branch-point data against `result.json`, and reconstructs the $5/4$ subtraction from the saved raw integrals and coefficients. That last check requires more precision than the rounded values in the text. The script reads the JSON files without changing them.

## Reproduction

Use Python 3 with mpmath, SymPy, NumPy and SciPy. The calculations below were run with Python 3.10.19, mpmath 1.3.0, SymPy 1.14.0, NumPy 2.2.6 and SciPy 1.15.3. Run from the folder containing this file. Scripts write JSON beside the source files.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 fg_symbolic_proof.py
python3 two_leg_check.py
python3 plus_ray_homotopy.py
python3 certificate.py
```

The first command checks the pure dS and scalar examples, the crunch Puiseux/log leading balance, the $\Gamma_-$ South-Pole cubic shift and antipodal pole factors, the action expansion through the first decaying term, and the logarithmic cases. The second generates [data_two_legs.json](data_two_legs.json) on the upper continuation via $x_r+6i$. Its fixed shooting parameters are verified by integration from the South Pole. It keeps $Hy_f=6$ throughout, including for $Hy_h>6$ where the contour returns to the final point. Complex numbers in this file are pairs `[real, imaginary]`. The action gap is defined as $R_+-R_-$. Read `rows` for finite heights and `UV` for the independent integrations to the compactified endpoint.

The third command generates [data_plus_ray_homotopy.json](data_plus_ray_homotopy.json), verifying the downward continuation of $x_a^+$ to $y=0$, the crunch branch points $\tau_1,\tau_2$, the termination of $\Gamma_+$ at $\tau_2$ versus $\Gamma_-$ at the South Pole, and the upper, middle and real-axis lower homotopy classes.

The fourth command verifies [the exact finite-cut example and outer continuation bounds](CERTIFICATE.md) with rational arithmetic. It also tests the recorded height-six data against the hypotheses of those bounds.

Run the other calculations in this order to reproduce the supporting tables. The high-precision ODE study is the longest step.

```sh
python3 exact_models.py
python3 abjm_extra.py
python3 complex_ode_study.py
python3 patch_checks.py
python3 verify_results.py
```

| File | Output and scope |
|---|---|
| `plus_ray_homotopy.py` | `data_plus_ray_homotopy.json` contains the interior branch points $\tau_1,\tau_2,\tau_3$, downward continuation of $x_a^+$ and $\Gamma_\pm$, and upper/middle/lower homotopy class comparisons. |
| `exact_models.py` | `data_exact_models.json` contains the pure dS split and the separate ABJM branch comparison. |
| `abjm_extra.py` | `data_abjm_extra.json` contains proper-distance coefficients and finite-radius checks. |
| `complex_ode_study.py` | `data_ode_models.json` contains the shooting, Taylor convergence, path and real-metric checks, resonant subtraction and other examples. It uses `complex_ode_models.py`. |
| `patch_checks.py` | `data_patch_checks.json` checks the resonant constant using raw actions, varies the final height in separate shots, and checks the linear map. |

The obsolete `result_draft.json` from an earlier draft has been removed.

To regenerate the stored shooting inputs after the ODE study, run `python3 two_leg_check.py --refine-shot`. This takes the rounded phase and endpoint coordinate from Model 3a, applies a Newton correction at 58-digit precision and checks the two 34-digit constants. The default run verifies the endpoint directly and does not require the ODE data file.

See the [report](report.md) for the sources consulted and open issues. Numerical agreement along selected paths is a consistency test. Analytic statements in the solution require a regular common sector and a fixed continuation. The calculations do not select the contributing contours of a gravitational path integral.

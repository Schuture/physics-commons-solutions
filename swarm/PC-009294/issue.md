# [PC-9294] Planar restrictions and packing fragility with swaps through log₁₀ τ* = 5.7

### Problem

[PC-9294 · Does restricting particle translations reduce the fragility of a model glass former?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9294)

### Which open part does this address?

This is a finite-time comparison of the slopes at equal relaxation time. The data do not establish that both dynamics have reached the activated regime. The sign of the change there remains open.

### Earlier submissions this builds on

None.

### Result

After excluding all seven unrestricted trajectories at φ = 0.638, the five-point quadratic fits give higher packing-fraction slopes for both restricted rules at log₁₀ τ* = 5.5 (time in sweeps). The comparisons use 512 polydisperse hard spheres, p(σ) ∝ σ⁻³, relative width 0.23, swap attempt probability 0.20 and a translation acceptance target of 75%. Every particle is eligible to swap.

| Fraction confined to random planes | φg (PCHIP) | mφ | Change | mZ | Change |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.6206 | 19.02 ± 0.41 | — | 3.51 ± 0.10 | — |
| 0.5 | 0.5859 | 21.01 ± 0.81 | +10.5% | 4.44 ± 0.21 | +26.5% |
| 0.8 | 0.5668 | 21.63 ± 0.40 | +13.7% | 5.08 ± 0.12 | +44.6% |

The requested slope is mφ = d log₁₀ τα / d(φ/φg). The quadratic slopes use their own fitted crossings (φg = 0.6207, 0.5868, 0.5659). The secondary slope mZ uses Z/Zg with Z = P/(ρkBT). Substituting the BMCSL approximation gives 3.78, 4.69 (+24.1%) and 5.38 (+42.5%). Changes use unrounded values relative to unrestricted motion. The errors are one bootstrap standard error with the horizontal coordinates fixed. They omit uncertainty in pressure, equilibration and the choice of fit.

For 50% confinement the two-point packing slope is slightly lower (18.91 versus 19.24), so a rise is sensitive to the estimator. At log₁₀ τ* = 5.7 the quadratic mφ values are 20.22 ± 0.49, 22.39 ± 0.92 and 23.06 ± 0.45. The corresponding mZ values are 3.71 ± 0.13, 4.72 ± 0.26 (+27.1%) and 5.40 ± 0.14 (+45.6%). The unrestricted decay times now end at log₁₀ τα = 5.734, barely above this target.

The pressure comparison is sensitive to the unrestricted endpoint. In a separate check, replacing both bracketing points with longer-prepared runs gives mφ = 19.41 and mZ = 4.11 at 5.5. The two new runs at φ = 0.628, each substituted alone, give mZ = 4.58 and 3.68, on opposite sides of the 50% value. Their half-run time ratios are 1.496 and 0.967. The pressure percentages describe the archived fit.

### Claim

Partial result.

### Materials

[Revised solution](solution.md) · [Data, code and reproduction](README.md) · [Machine-readable result](result.json)

### Sources used

[Gavazzoni, Brito & Wyart, Fig. 2 and Appendices A–B](https://arxiv.org/pdf/2308.00196) give the kinetic rules and operational transition. [Bouchaud, §§3.2 and 5](https://arxiv.org/html/2402.01883v1) discusses the proposed asymptotic change in fragility.

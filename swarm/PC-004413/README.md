# PC-004413 · A conditional quartic spectrum in the KHGPS glass

## Result

**Partial result.** We assume the limiting double-well share of marginality is strictly positive, $\Lambda>0$. In the notation of [the solution](solution.md),
$$
\Lambda=1-J^2\int_0^\infty p_a(a)\,a^{-2}\,da
       =\lim_{y\to\infty}\Delta_{\rm DW}(y).
$$
The equality to the double-well limit assumes that the regular part tends to the displayed bulk integral (including its factor $J^2$) and that no other term carries limiting weight. Neither the definition nor the presence of negative shifted stiffnesses establishes strict positivity. A [conditional estimate](marginality_bound.md) shows how additional regularity of the field diffusion and nonzero weight at leading order in one scaled region would suffice for this step.

Consider $m=\kappa-J^2\chi$ with support $m_m<0<m_M$ and density $P_m$. Assume a single power $D_P(y)\sim C y^{-\beta_{\rm exp}}$ with $C>0$,
$5/2<\beta_{\rm exp}<3$ and the unproved slope bound and matching conditions of §4. The scaled double-well contribution varies as $y^{(5\beta_{\rm exp}-13)/2}$ on fixed scaled regions. For a finite, nonzero limiting share exhausted by these regions the only candidate is $\beta_{\rm exp}=13/5$. Under the stated field-density limit and the Pastur description of the Hessian, the resulting prediction is
$$
D(\omega)\sim \frac{4\sqrt{3}\,P_m(0)P_0}{\Lambda^{5/2}}\,\omega^4.
$$
Here $P_0=P(\infty,0;0)$ must be finite and positive and the same limiting density must be sampled along the curvature integral. The exponent is independent of $\alpha$ under these hypotheses. The amplitude can depend on $\alpha$. The borderline $\beta_{\rm exp}=5/2$ is outside the argument. The [supporting estimates](field_bounds.md) explain which additional hypotheses suffice for the field limit.

## Numerical status

The archived finite-temperature calculations **do not confirm $13/5$**. The target for the fitted log-rate exponent is $p=\beta_{\rm exp}-1=1.600$. With $B=1/T$ and $P_B=P(B,0;0)$, the two $\alpha=0$ series reaching $B=1000$ show the following changes.

| $J$ | $P_B$, $300\to1000$ | $p_{\rm fit}$ at $1000$ (target $1.600$) | $C_{\rm num}/C_{\rm pred}$, $300\to1000$ |
|---:|---:|---:|---:|
| 0.40 | 0.3141 → 0.2139 | 1.454 | 0.96 → 1.37 |
| 0.55 | 0.1108 → 0.0786 | 1.527 | 1.32 → 1.68 |

$P_B$ has not saturated. Both amplitude ratios rise and end farther from one. The table uses the finite-$B$ Pastur estimate in §5. The archived field `C_pred` uses a different quadrature estimate. These diagnostics do not establish $P_0>0$ or $\Lambda>0$.

## Reproduction

Run the following from this directory. The two Python commands use only the standard library. They reconstruct the posted table from the original summaries and refit the separate finite-temperature profiles, respectively. The historical summaries contain fitted values but omit the node profiles used to obtain them.

```bash
python3 review_checks.py
python3 finite_checks.py --table
```

The PDE solvers use NumPy and SciPy. The driver sets thread counts to one and saves new files in `checks/` unless `OUT_DIR` is set.

| Command | Scope |
|---|---|
| `bash run_all.sh` | Refit saved data, test the spectral solver and rerun the reduced equations |
| `bash run_all.sh --smoke` | Use smaller theory grids and add one small coupled solve |
| `bash run_all.sh --replay` | Re-evaluate the saved final profiles using the reference solver |
| `bash run_all.sh --profiles` | Regenerate the four additional profiles serially (slow) |
| `bash run_all.sh --profiles --jit` | Same regeneration with optional Numba matrix assembly |

See [§7 of the solution](solution.md) for the scope of each check and the distinction between the original summaries and new runs. [The revised issue](issue.md) and [the reply to the reviewers](RESPONSE.md) summarize the changes.

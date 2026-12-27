# PC-004000 · Light–matter entanglement in photoionization models

[Solution](solution.md) · [Replacement issue text](ISSUE.md) · [Reviewer response](RESPONSE.md) · [Result](result.json)

**Partial result.** In the two-branch loss test ($r=10.4$, amplitudes $\pm0.6$ before squeezing), $E_{\mathcal N}$ is 0.90577 without loss, 0.00382768 at $10^{-6}$ loss, about $3.84806\times10^{-7}$ at 1% and $7.69612\times10^{-8}$ at 5%. At those three nonzero losses the quadrature witness and displaced-parity CHSH do not detect the remaining entanglement.

Section 3.5.1 presents the unconstrained-$r$ ($r\ge0$) mixed-state thresholds purely in terms of the dimensionless lab half-displacement $b$ of the abstract two-branch Gaussian state (removing the inconsistent ATI coupling and mode-volume interpretation): at 1% and 5% loss, working thresholds are $b=9.9844\times10^{-3}$ and $2.2326\times10^{-2}$ for $E_{\mathcal N}\ge0.10$, and $6.4059\times10^{-2}$ and $1.0603\times10^{-1}$ for displaced-parity CHSH $\ge2.05$. Section 3.5.2 then imposes strong-field calibration consistency ($E=2g\sinh r$ tied to $E_0=0.053$ a.u. and $d_0=47.3216$): fixed $E=E_0$ (and field-scaled $b=d_0(E/E_0)g$ with $E\le E_0$) keeps $E_{\mathcal N}\ge0.10$ in the bright-squeezed regime ($\bar n\ge310$, $g\simeq2.1099\times10^{-4}$ and $4.7178\times10^{-4}$ a.u. at 1% and 5% loss, rising to $6.6725\times10^{-4}$–$1.5054\times10^{-3}$ a.u. at 10%–50%), whereas displaced-parity CHSH $\ge2.05$ requires much larger couplings ($g\simeq5.7040\times10^{-3}$ and $1.3753\times10^{-2}$ a.u. at fixed $E=E_0$, with $\mathcal B<2$ for all $g>0$ at $\ell\ge10\%$; or $3.6996\times10^{-3}$ and $7.8864\times10^{-3}$ a.u. under linear field scaling, exiting the semiclassical strong-field trajectory regime). A separate weak-pair model predicts a conditional CHSH value of 2.6243 (1.8558 after matched dephasing) with coherent polarization transfer and rotated matter readout.

## Reproduce

Run in this folder with Python, NumPy and SciPy. The simulations write JSON to `data/`. The plot script renders [the summary figure](data/loss_summary.svg) from that data. No network or GPU is needed. Tested with Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 dati_squeezed_loss.py
python3 plot_loss.py
python3 tdse_single_mode.py
python3 tmsv_biphoton_protocol.py
python3 verify_revision.py
```

The first script regenerates both [the main data](data/dati_squeezed_loss.json) and [the threshold subdivisions](data/threshold_covers.json). The last script independently replays all 9,021 subdivision boxes, checks every working point and cross-check, verifies [result.json](result.json), and (when `mpmath` is installed) certifies all 30 Section 3.5 working points, the $r=10.4$ ($10^{-6}$ loss) thermal result, all 7 high-$r$ Gaussian intervals, and all 8,158 Section 3.5 exclusion boxes (6,980 CHSH + 1,178 $E_{\mathcal N}$) with directed-rounding interval arithmetic and IEEE-754 matrix-roundoff bounds.

| Question | Where to look |
|---|---|
| Why did the coarse grid fail? | Section 3.3 and `high_r_convergence.grid`. Only `legacy_clipped` implements the old reporting rule. |
| What replaces the grid? | [bounds.md](bounds.md) and [mixed_loss.py](mixed_loss.py). See `thermal_levels` and `loss_sweep`, including both endpoints for narrow analytic intervals. |
| How are abstract $b$ thresholds checked? | Section 3.5.1, [feasibility.py](feasibility.py), `feasibility_phase_map`, `abstract` trees in `threshold_covers.json`, and `old_couplings_diagnostic`. |
| How is strong-field consistency checked? | Section 3.5.2, [bounds.md](bounds.md) Secs. 4–5, `unconstrained_field_diagnostic`, `strong_field_fixed_E0`, `strong_field_scaled_CHSH`, and `fixed_E0`/`scaled_CHSH` trees in `threshold_covers.json`. |
| What do the other models predict? | Sections 4 and 5, [single-mode data](data/tdse_single_mode.json) and [two-mode data](data/tmsv_biphoton_protocol.json). |

### Repeating the grid comparison

From this folder, the following short example uses the original function name. `E_N` on an explicit grid uses its computed trace. Use `legacy_clipped` only to compare with the former output.

```python
from math import exp
from dati_squeezed_loss import bipartite_log_neg
from mixed_loss import Branch, log_negativity

r = 10.4
b = 0.6 * exp(-r)
for n, m in [(80, 5.5), (240, 5.5), (400, 5.5), (960, 8.5)]:
    grid = bipartite_log_neg([1, 1], [b, -b], r, 1-1e-6, N_x=n, n_sig=m)
    print(n, grid["legacy_clipped"], grid["E_N"])
for loss in (0, 1e-6, 0.01, 0.05):
    ans = bipartite_log_neg([1, 1], [b, -b], r, 1-loss)
    print(loss, ans["method"], ans["E_N"])

def at_loss(loss):
    return log_negativity(Branch(b, r, loss), levels=1152)["E_N"]

loss = 1e-6
recovered = 1-(1-loss)
print(recovered-loss, at_loss(recovered)-at_loss(loss))
```

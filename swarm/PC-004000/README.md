# PC-004000 · Light–matter entanglement in photoionization models

[Solution](solution.md) · [Replacement issue text](issue.md) · [Reviewer response](RESPONSE.md) · [Result](result.json)

**Partial result.** In the two-branch loss test ($r=10.4$, amplitudes $\pm0.6$ before squeezing), $E_{\mathcal N}$ is 0.90577 without loss, 0.00382768 at $10^{-6}$ loss, about $3.84806\times10^{-7}$ at 1% and $7.69612\times10^{-8}$ at 5%. At those three nonzero losses the quadrature witness and displaced-parity CHSH do not detect the remaining entanglement.

Section 3.5 varies squeezing at fixed lab displacement $b=d_0g$. The tested **mixed-state** couplings near threshold for $E_{\mathcal N}\ge0.10$ are $2.11\times10^{-4}$ and $4.7178\times10^{-4}$ a.u. at 1% and 5% loss. For CHSH $\ge2.05$ they are $1.3537\times10^{-3}$ and $2.2406\times10^{-3}$ a.u. Limits on quadrature contrast alone do not determine either quantity. A separate weak-pair model predicts a conditional CHSH value of 2.6243 with coherent polarization transfer and rotated matter readout. The open question about a free-space strong-field demonstration remains.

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

For the two review requests, the first script regenerates both [the main data](data/dati_squeezed_loss.json) and [the threshold subdivisions](data/threshold_covers.json). The last script can also be run directly on the supplied data.

| Question | Where to look |
|---|---|
| Why did the coarse grid fail? | Section 3.3 and `high_r_convergence.grid`. Only `legacy_clipped` implements the old reporting rule. |
| What replaces the grid? | [bounds.md](bounds.md) and [mixed_loss.py](mixed_loss.py). See `thermal_levels` and `loss_sweep`, including both endpoints for narrow analytic intervals. |
| How were minima checked? | Section 3.5, [feasibility.py](feasibility.py), `feasibility_phase_map` and `old_couplings_diagnostic`. Each upper coupling endpoint and its tabulated settings were tested directly. |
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

# Isolate the numerical effect of converting loss to transmission and back.
def at_loss(loss):
    return log_negativity(Branch(b, r, loss), levels=1152)["E_N"]

loss = 1e-6
recovered = 1-(1-loss)
print(recovered-loss, at_loss(recovered)-at_loss(loss))
```

Omitting `N_x` selects the oscillator calculation or Gaussian bounds for these symmetric inputs. An excessively wide analytic interval returns `E_N=None` and both endpoints. The main sweep passes the intensity loss directly to `Branch.fixed_delta` and uses 1,152 levels at the reviewed $10^{-6}$ point. The original function signature takes transmittance, so conversion back to loss may affect the last decimal places.

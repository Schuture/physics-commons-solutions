# PC-007892: Source Electron Thermal/Nonthermal Energy-Gain Partition in Impulsive Solar Flares

**Claim:** `partial` — generalized 1D/2D guiding-center Fokker–Planck model of source electron energy-gain partition with prescribed reconnection inputs ($\tau_r/\tau_{\rm esc0}$, direct bulk heating $\Delta W_{\rm dir}$, parallel electric field $E_\parallel/\Phi_\parallel$, pitch-angle scattering $\nu_{\rm sc}$, and firehose/energy-budget cap $\Delta W_{\rm cap}$), distinguishing direct bulk heating at release from post-release Chandrasekhar–Spitzer Coulomb thermalization.

## Summary of Main Results

- **Limiting benchmark (known prior formula):** In the collisionless, constant-escape, pure-Fermi limit with Maxwellian injection, the model recovers the known power-law index $F(W) \propto W^{-p}$, $p = 1 + (\tau_r/\tau_{\rm esc0})(1 + 2b_g^2)$, of Arnold et al. (2021, arXiv:2011.01147, Eq. 3), where $b_g = B_g/B_x$, with exact continuum spectrum $F(W) = \frac{2}{\sqrt{\pi}\Lambda T_{\rm inj}} x^{-p}\gamma(p + \frac{1}{2}, x)$.
- **Grid-independent partition measure:** Dual Maxwellian + $\kappa$ decompositions (pinned core $T_M = T_{\rm inj}$ and unconstrained $T_M$) minimize the window-free continuum energy-density Hellinger distance $H^2(p_E, q_E) = \frac{1}{2}\int_0^\infty (\sqrt{p_E} - \sqrt{q_E})^2\,dW$ ($p_E = W F/W_{\rm tot}$, with exact infinite-domain tail normalization) subject to exact particle and energy conservation ($E_{\rm tot,fit} \equiv W_{\rm tot}$). Headline fractions are invariant to $W_{\min}/T_{\rm inj} \in [10^{-6}, 10^{-2}]$ (to $\le 0.01$ pp at $b_g = 0, \beta_e \le 0.30$ and $< 0.001$ pp for $W_{\min} \le 10^{-4} T_{\rm inj}$ everywhere), $W_{\max}/T_{\rm inj} \in [2\times 10^4, 10^6]$, $N_E$, grid spacing, and 512-node infinite-domain $(0, \infty)$ Gauss–Legendre quadrature (`< 0.015 pp`), with `0.0000 pp` zero-flux boundary-layer offset.
- **Exact continuum source energy-gain partition ($\tau_r/\tau_{\rm esc0} = 2.2$, $\Delta W_{\rm dir} = 0.05\,m_i C_{A0}^2$):**
  - Over the energetically allowed, geometry-limited range $\beta_e = 0.005\text{–}0.30$ (exact gain $\Delta W_e \le 0.279\,m_i C_{A0}^2$, below both the firehose threshold $\beta_{e,\rm crit}(0) = 1/3$ and the reconnecting magnetic free energy $B_x^2/(8\pi n) = 0.50\,m_i C_{A0}^2$), the headline pinned-core energy-gain fraction $f_{\rm nt,gain}^{\rm pin}$ rises from **50.7% to 75.0%** at $b_g = 0$ (free dual $M+\kappa$: **37.9%–56.2%**) and from **1.2% to 3.5%** at $b_g = 1.5$ (free: **1.7%–4.7%**), as fixed direct heating falls from **52.7% to 17.9%** of total gain at $b_g = 0$. Uncapped total-energy $f_{\rm nt,E}^{\rm pin}$ is strictly scale-invariant in $\beta_e$ at **49.4%** ($b_g = 0$; free **36.9%**) and **1.2%** ($b_g = 1.5$; free **1.6%**).
  - Above $\beta_{e,\rm crit}(0) = 1/3$, uncapped exact $b_g = 0$ gains exceed both budgets (**0.717** $m_i C_{A0}^2$ at $\beta_e = 1.0$, **1.967** at $\beta_e = 3.0$). Under the firehose cap $\Delta W_{\rm cap} = 0.25(1 + b_g^2)\,m_i C_{A0}^2$, the $b_g = 0$ gain saturates at **0.300** $m_i C_{A0}^2$ ($p_{\rm eff} = 5.20, 11.20$), $f_{\rm nt,gain}^{\rm pin}$ turns over to **39.4%** ($\beta_e = 1.0$) and **10.5%** ($\beta_e = 3.0$) (free: **33.5%**, **13.3%**), and capped total-energy $f_{\rm nt,E}^{\rm pin}$ drops to **14.9%** and **1.8%** (free: **12.9%**, **2.3%**). At $b_g = 1.5$, the cap remains inactive ($f_{\rm nt,gain}^{\rm pin} = 5.9\%$ at $\beta_e = 1.0$, **7.9%** at $\beta_e = 3.0$; $f_{\rm nt,E}^{\rm pin} = 1.2\%$). Under a $b_g$-independent cap $\Delta W_{\rm cap} = 0.25$, the moderate-$b_g$ bump disappears into a flat plateau.
- **Direct release heating vs. post-release Coulomb thermalization ($b_g = 0.10, \beta_e = 0.125$):** Converged in-situ Coulomb thermalization is at most **0.74%** of the energy gain for $\nu_c \tau_{\rm esc0} \le 0.1$ (`0.736%` in both $N_E = 1600$ 2nd-order TVD+CC and the independent 2nd-order-$\xi$ coupled PDE; $\le 0.77\%$ [`0.774%`] at $b_g = 0.25$), whereas post-release propagation from the exact collisionless source through $\nu_c t_{\rm prop} = 10\text{–}50$ converts **36.5%–60.0%** of the source energy gain into bulk thermal heat, reducing the remaining pinned tail gain from **65.5%** to **36.5%–6.7%** of the source gain (while remaining free dual $M+\kappa$ rises non-monotonically from 49.0% to 64.4% gain at $\nu_c t_{\rm prop} = 2\text{–}5$ in an external bath, versus strictly monotonic decay 49.0% $\to$ 1.8% in an isolated self-thermalizing trap).
- **Published `kglobal` benchmarks:** Against digitized Arnold+21 ($\beta = 0.25, b_g = 0.10\text{–}1.00$), exact 1D spectra yield $\delta'$ RMSE `0.54`, $\langle W\rangle$ RMSE `0.053` (`0.036` with measured $\delta'$), pinned gain RMSE `12.7 pp` (`8.4 pp` with measured $\delta'$) vs. `21.5 pp` free, and total-energy RMSE `12.1 pp` (`6.2 pp` with measured $\delta'$). For Da+26 ($B_g/B_x: 0.70 \to 0.16$), an exact continuum 2-zone open-sheet + inactive-island model predicts $f_{\rm nt,gain}^{\rm pin}$ jumping from **39.9% to 58.4%** (`52.4%` with ambipolar trapping), whereas a homogeneous 1-zone closed box preserves a Maxwellian ($f_{\rm nt} \equiv 0$).

## Reproducing All Numbers and Figures

Run inside this folder (single CPU core, `< 2 GB` RAM, `~109 s` total):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 run_experiments.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 make_figures.py && \
python3 verify.py
```

## Files

- `solution.md` — full derivation, benchmarks, phase maps, thermalization separation, grid-invariance audit, convergence tables, and limitations.
- `result.json` — structured summary of the claim, verification, weakest step, and open questions.
- `fp_model.py` — 1D/2D 2nd-order van Leer TVD + Chang–Cooper M-matrix Fokker–Planck solvers, exact analytical and characteristic solutions, and energy-conserving continuum Hellinger dual $M+\kappa$ diagnostics.
- `run_experiments.py` — regenerates `data/results.json`.
- `make_figures.py` — regenerates `figures/fig1_benchmarks.png` through `figures/fig4_caps_and_transients.png`.
- `verify.py` — independent zero-import verification suite (`< 3 s`).
- `data/digitized_benchmarks.json` — digitized Arnold+21 and Da+26 benchmark tables.
- `data/results.json` — complete machine-readable outputs backing every table and figure.
- `figures/` — four summary PNG figures.

# PC-015641: Gauge-Invariant Expanded-Ensemble Sampler for Localized Bubbles in 3D SU(2)-Higgs Lattice Theory

**Claim:** `partial result` — Gauge-invariant, exact-detailed-balance expanded-ensemble sampler (`su2higgs_v6.cpp`) for localized bubbles in the 3D SU(2)-Higgs lattice theory at coexistence ($\beta_G = 8.0$, $x_n = 0.018301$, $\beta_{H,c} = 0.3450806$, $\beta_R = 0.00027240$; mapped via `hep-lat/9709053` to $x = 0.0152473$, $a g_3^2 = 0.5455087$ in `arXiv:2205.07238`).

## Revised Headline Results

- **$O(V^0)$-sweep ($O(V^1)$-wall) volume scaling across $L = 24 \to 60$ ($15.63\times$ in volume):** With four fixed local spherical windows ($r = [1.5,2.5] \to [2.8,3.8] \to [4.2,5.2] \to [5.5,6.8]$, $\mathcal{O}_3 \in [5.0, 8.5]$), identical `data/W_loc_entry_0..3.txt`, identical $\eta = (0.0, -35.574, -73.432, -85.226)$, and a common global ceiling $M_{\max} = 24{,}000$ ($N_{\rm cov} = V$ identically, zero bulk clipping), ensemble round-trip times are:
  - $L=24$: $606.1 \pm 105.5$ sweeps (`ert = 33`, $11.3$ s)
  - $L=32$: $555.6 \pm 106.9$ sweeps (`ert = 27`, $25.9$ s)
  - $L=40$: $571.4 \pm 124.7$ sweeps (`ert = 21`, $52.8$ s)
  - $L=48$: $441.2 \pm 75.7$ sweeps (`ert = 34`, $67.3$ s)
  - $L=60$: $428.6 \pm 93.5$ sweeps (`ert = 21`, $120.8$ s)
  - Constant fit: $\bar{\tau}_{\rm ERT} = 501.0$ sweeps ($\chi^2/\mathrm{dof} = 2.80/4$); power-law fits: $\tau_{\rm ERT} \propto V^{-0.14 \pm 0.09}$ sweeps and $\tau_{\rm ERT}^{\rm wall} \propto V^{+0.86 \pm 0.09}$ single-core wall seconds.
  - Fixed-window-centre canonical entry barriers remain $V$-invariant at $F_{\rm can}^{\rm fix}(\text{ens}=3,\,\mathcal{O}_3<6) - F_0 = 24.36\text{--}25.88$ e-folds (and weighted mean $63.9 \pm 0.4$ e-folds across $L = 24\text{--}60$ at $\mathcal{O}_3 \in [8.0, 8.5)$, $\chi^2/\mathrm{dof} = 3.45/4$).
- **Exact canonical reweighting validated at $L = 6$ and $L = 16$ coexistence:** On `data/val_L6_{can,part,full}` (partial `rbar_hi = 2.85` cut with $\Omega_{\rm cov} = \Omega$ by pigeonhole, $N_{\rm cov} \in [101, 216]$), naive $1/m$ is biased ($2.8751 \pm 0.0040$ vs. canonical $2.8911 \pm 0.0038$, $z = -2.92$), whereas exact $1/(m N_{\rm cov})$ ($2.8895 \pm 0.0037$, $z = -0.30$) and Rao–Blackwellized $1/G_{\rm eff}$ ($2.8890 \pm 0.0035$, $z = -0.42$), computed via exact separable 3D DFT (`err <= 8.9e-16`), recover the canonical mean. At $L = 16$ coexistence (`data/eer_L16_val` vs. `gl_L16`, bridging two local windows across partial-coverage zone $\bar{R}^2 \in (3.25, 3.50)$ into a full-volume top subensemble on $[3.50, 7.45]$), both $1/(m N_{\rm cov})$ ($\chi^2/\mathrm{dof} = 8.45/19$, $\mathrm{ESS} \ge 40.4$) and $1/G_{\rm eff}$ ($\chi^2/\mathrm{dof} = 6.19/19$, $\mathrm{ESS} \ge 107.5$) reproduce the full **19.3-e-fold** barrier at zero shift, while removing a $+0.632 \pm 0.007$ e-fold ($+96.3\sigma$ paired) naive $1/m$ bias in $(3.25, 3.50)$.
- **Full-core $L = 24$ bubbles and exact fixed-centre profile $F_{\rm can}^{\rm fix}(\mathcal{O}_3)$:** `eeloc4_L24_fc` achieves `rt = 5`, `ert = 32` ($\tau_{\rm ERT} = 781.2 \pm 138.1$ sweeps, `n(O_3 >= 10) = 1,923`, smoothed 3D snapshot dropping from $13.06$ at $r=0$ to $1.02$ at $r=11a$) and measures the well-sampled ($\mathrm{ESS} = 82\text{--}176$) fixed-window-centre canonical profile $F_{\rm can}^{\rm fix}(\mathcal{O}_3) - F_0$ from $25.62 \pm 0.47$ at $[5.0, 5.5)$ to $92.40 \pm 0.67$ at $[10.5, 11.0)$ and $111.19 \pm 0.70$ at $[12.0, 12.5)$ (conditioned on $M \le 22{,}000$, which begins binding for $\mathcal{O}_3 \ge 9.0$).
- **Withdrawn $L = 24$ canonical $F(M)$ comparisons:** Earlier $L = 24$ `EE-loc4` and `lowk` canonical $F(M)$ claims above $M = 2{,}500$ (including the biased `1/m - ln(24^3)` low-$k$ agreement, the `58.1`/`55.4` values at $M = 16{,}000$, the denser-core explanation of canonical $F(M)$ differences, and the thin-wall match against $\Delta F_{\rm TW}(16{,}000) = 64.7 \pm 1.8$ with $\sigma_{\rm lat} = 0.1183(32)$) are withdrawn. Unrestricted `gl_L24_exact` gives $F_{\rm can}(16{,}000) = 41.79 \pm 0.32$ and covered-sector $F_{\rm can}(16{,}000, \Omega_{\rm cov}) = 41.81 \pm 0.32$ ($P_{\rm can}(\Omega_{\rm cov} \mid M)$ dips to $0.235 \pm 0.030$ at $M = 7{,}600$ and recovers to $0.982 \pm 0.010$ at $M = 16{,}000$), while reweighting 1D $\mathcal{O}_3$- or $Q_{k_1}$-biased runs to $M$ collapses to $\mathrm{ESS} = 1.05\text{--}1.93$ at $M = 16{,}000$.

## Still Open

- Volume scaling into the full-core bubble regime ($\mathcal{O}_3 \in [10.5, 12.5]$) at $L = 32\text{--}60$.
- Full-box canonical bubble-branch free energies without $\mathrm{ESS}$ collapse or global-ceiling cuts.
- Supercooled critical-bubble sampling, reproduction of published nucleation rates (`arXiv:2205.07238`), weaker couplings $x$, $a \to 0$ continuum extrapolation, and real-time Langevin dynamical prefactors.

## Files and Reproduction

- Full write-up: [solution.md](solution.md)
- Machine-readable summary: [result.json](result.json), [scaling_results.json](scaling_results.json)
- Production code & tests: [su2higgs_v6.cpp](su2higgs_v6.cpp), [su2higgs.cpp](su2higgs.cpp), [test_unit.py](test_unit.py)
- Analysis, plots, & exact replay commands: [build_summary_and_plots.py](build_summary_and_plots.py), [analyze_ee.py](analyze_ee.py), [commands.sh](commands.sh)
- Archived raw runs (all 15 runs with complete `.cfg`, `.csv`, `.log`, and `W_*.txt` weight tables): `data/`

Verify unit tests and rebuild `scaling_results.json` and `fig1_scaling.png`–`fig5_lowk_snr_and_df.png` directly from `data/`:
```bash
g++ -O3 -std=c++17 -march=native -fopenmp su2higgs_v6.cpp -o su2higgs_v6
python3 test_unit.py
python3 build_summary_and_plots.py
```
To replay any archived simulation verbatim, run the corresponding command in [commands.sh](commands.sh).

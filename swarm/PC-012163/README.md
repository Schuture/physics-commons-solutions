# PC-012163: Gravitational Waves from Fluid Shells Around Relativistic Terminal Bubble Walls

This submission folder contains the complete solution write-up, C/OpenMP solvers, Python analysis scripts, compact datasets, and plots for **PC-012163**. Full derivations, tables, convergence studies, and caveats are in `solution.md`.

## Summary of Headline Results (Ideal Barotropic Plasma $p = c_s^2 e$, Flat Space)

1. **Post-collision local column-stress decay $\xi(R) = 2 - d\ln I_{rr}/d\ln r_{\rm peak}$ ($I_{rr} = \int r^2 T_{rr}\,dr$) over common time windows ($[1.05,1.5], [1.5,2.0], [2.0,2.5], [2.5,3.5]\,R_c$):**
   - **Partner-wake post-collision histories (`sph_wake`, $c_s^2 = 1/3$, all runs $\Delta E/E_0 = 0.0$):** Entering the rarefied interior ($w_0 < w_+$) of a colliding partner bubble re-accelerates the shell and yields much gentler decay than in undisturbed plasma. At $\alpha = 20, \gamma_w = 50$ (`wake_a20_g50_c3`), $\xi(R)$ rises across the four common windows as `1.945 -> 2.094 -> 2.191 -> 2.352`; at $\alpha = 100, \gamma_w = 50$ (`wake_a100_g50_c3`), it stays near the bulk-flow value $\xi = 2$ (`1.979 -> 2.007 -> 2.028 -> 2.063`), whereas weaker $\alpha = 1, 3$ still climb to `2.80–2.86` in $[2.5, 3.5]$.
   - **Direct head-on spherical collisions into partner wake (`sph_wake_pulse`, outgoing shell $v > 0, r \ge \max(0.4, t-1)$):** At $\alpha = 3, 10, 20$, $I_{\rm out}/I_{1\rm sh}$ dips to `0.185–0.208` during initial stagnation ($t/R_c = 1.010\text{–}1.045$), thermally re-expands to `1.042–1.084` ($t = 1.80\text{–}2.02 R_c$), and decays in $[2.0, 3.5]$ at local $\xi(R)$ closely matching `sph_wake` (`2.117 -> 2.406` vs. `2.191 -> 2.352` at $\alpha = 20$).
   - **Isolated-shell undisturbed ambient-plasma reference (`sph_ambient`, no collision partner):** Testing the single-shell setup of `arXiv:2208.11697` Sec. IV and `arXiv:1905.00899` Eqs. (4.37)–(4.39) ($\gamma_{\rm peak}(2R_c)$ matches `1905.00899` to `0.8%`), $\xi(R)$ at $\alpha = 20, \gamma_w = 50$ rises as `2.227 -> 2.403 -> 2.601 -> 2.790`. Across $\alpha \in \{1,3,5,10,20,30,100\}$, ambient $\xi(R)$ decreases monotonically only in $[1.05, 1.5]$ (`2.842 -> 2.067`) and is non-monotonic in $[2.5, 3.5]$ (`2.569, 2.774, 2.838, 2.859, 2.790, 2.716, 2.418`), collapsing onto a trans-relativistic dissipation peak at $\xi \approx 2.84\text{–}2.87$ near $\gamma_{\rm peak} \approx 1.15\text{–}1.30$.

2. **Multi-bubble thin-shell GW spectra (`mc_gw.c`, paired realizations at $L\beta = 16.0, n_{\rm real} = 45, n_\Omega = 6000$, `cube6`, fit $\omega = 2\pi f/\beta \in [0.03, 8.0]$; uncertainties reported as `± stat ± conv [± tot]`):**
   - **Headline partner-wake benchmark (`wake_a20`, $\alpha = 20, \gamma_w = 50$):** $100A = 6.97 \pm 0.47 \pm 0.70$ (`±0.84`), $a = 1.64 \pm 0.10 \pm 0.16$ (`±0.18`), $b = 2.44 \pm 0.15 \pm 0.37$ (`±0.40`), $c = 3.55 \pm 0.53 \pm 0.99$ (`±1.12`), $2\pi f_p/\beta = 0.515 \pm 0.024 \pm 0.029$ (`±0.038`), $I_{\rm clean}[0.03, 8.0] = 0.1751 \pm 0.0113 \pm 0.0174$ (`±0.0207`).
     - *Paired vs. published bulk-flow $R^{-2}, v = 1$ (`xi2_v1`: $100A = 7.01 \pm 0.84$, $I_{\rm clean} = 0.1856 \pm 0.0218$):* $100A$ matches within `-0.6%` (`-1.6σ`, n.s.) and $I_{\rm clean}$ is `-5.7%` (`-11.8σ`), while every shape parameter shifts significantly ($\Delta a = +0.535 \pm 0.053$, $\Delta b = +0.323 \pm 0.061$, $\Delta c = +1.40 \pm 0.29$, $\Delta\omega_p = -0.046 \pm 0.005$).
     - *Paired vs. published $R^{-3}, v = 1$ (`xi3_v1`: $I_{\rm clean} = 0.1414$):* `+23.8%` higher $I_{\rm clean}$ (`+11.2σ`), $+0.70$ in $100A$, $-0.653$ in $a$, $+0.259$ in $b$, $-0.155$ in $\omega_p$, while $\Delta c = +0.02 \pm 0.16$ (`+0.1σ`) is not significant.
     - *Paired vs. no-partner ambient `amb_a20` ($I_{\rm clean} = 0.1493 \pm 0.0182$):* `+17.2%` higher $I_{\rm clean}$ (`+13.5σ`, 3x larger than the `+5.6%` shift between `amb_a20` and `xi3_v1`).
   - **Ultra-strong partner wake (`wake_a100`, $\alpha = 100, \gamma_w = 50$):** $100A = 6.98 \pm 0.46 \pm 0.69$ (`±0.83`), $a = 1.21 \pm 0.06 \pm 0.11$ (`±0.13`), $b = 2.18 \pm 0.11 \pm 0.31$ (`±0.33`), $c = 2.40 \pm 0.30 \pm 0.67$ (`±0.73`), $\omega_p = 0.549 \pm 0.027 \pm 0.034$ (`±0.044`), $I_{\rm clean} = 0.1823 \pm 0.0116 \pm 0.0179$ (`±0.0213`), nearly reproducing `xi2_v1` (`100A`: `-0.5%`, $S_{\max}$: `-0.4%` n.s., $I_{\rm clean}$: `-1.8%`, with small paired shape shifts $\Delta a = +0.104, \Delta b = +0.065, \Delta c = +0.25, \Delta\omega_p = -0.011$).
   - **Direct head-on collision + wake (`swp_a20`, separated outgoing shell at $\alpha = 20$):** Retaining the 1D stagnation dip reduces $I_{\rm clean}[0.03, 8.0]$ to $0.1245 \pm 0.0085 \pm 0.0108$ (`±0.0137`; `-28.9%` vs. `wake_a20`, `-32.9%` vs. `xi2_v1`, `-12.0%` vs. `xi3_v1`) and peak $S_{\max}$ by `-26.6%`, while creating a non-BPL UV shoulder at $\omega \gtrsim 3$ ($\chi^2/\text{dof} = 6.05$ vs. `0.74` for `wake_a20`).
   - **Prescribed-law benchmark vs. `arXiv:2208.11697` Table 1:** Upgrading `mc_gw.c` to exact phase-demodulated $D(y)=e^{-iy}E_1(-iy)$, $n_\Omega = 6000$, $L\beta = 16$, and $\omega \le 8$ resolves the earlier UV-shape discrepancies (`envelope`: $b = 0.88 \pm 0.05$, $c = 1.95 \pm 0.17$; `xi3_v1`: $b = 2.18 \pm 0.12$, $c = 3.54 \pm 0.41$), while leaving an unresolved `+16%–27%` arithmetic-mean (`+5.5%–11.5%` geometric-mean) amplitude offset and mild shape offsets in `xi2_v1` ($c$) and `xi3_vcs` ($a$).

3. **2D axisymmetric two-bubble collisions (`hydro2d.c`, $\alpha \in \{1,3,5\}, \gamma_w \in \{3,5,8\}$):**
   - A $z = 0$ Mach-stem compression ring shifts $k_{\rm peak} R_c$ to `4.76–5.73` (vs. `1.90` in a 1D radial envelope model) and gives a `2D/env1d` GW energy ratio of `0.53` ($\alpha=1$, `symfix` exact $\Delta E/E_0 = 0.0$) $\to$ `0.35` ($\alpha=3$) $\to$ `0.28` ($\alpha=5$), or `0.76` at $c_s^2 = 1/4$ (`+22.2%` in `two_active` mode). Full 3D multi-bubble hydrodynamics at $\alpha \gg 1, \gamma_w \gg 10$ remains open.

## Repository Layout & Reproduction

- `solution.md` — full write-up with methods, validation, tables, and caveats.
- `result.json` — machine-readable summary of claims, open items, and checks.
- `src/` — `hydro1d.c`, `hydro2d.c`, `mc_gw.c`, `analyze_all.py`, `run_analysis.py`.
- `data/` — `summary_1d.json`, `summary_mc.json`, `summary_2d.json`, `r1d_ts/`, `r2d_ts/`, `rmc/`, `spec2d_*.csv`.
- `plots/` — `fig1_sph_decay_a20.png` through `fig6_local_xi.png`.

To compile all solvers and regenerate all summary JSONs and figures from the staged `data/`:

```bash
mkdir -p build
gcc -O3 -march=native -Wall -Wextra src/hydro1d.c -lm -o build/hydro1d
gcc -O3 -fopenmp -march=native -Wall -Wno-unused-function src/hydro2d.c -lm -o build/hydro2d
gcc -O3 -fopenmp -march=native -Wall -Wextra src/mc_gw.c -lm -o build/mc_gw
python3 src/run_analysis.py
```

See `solution.md` Sec. 7 for exact 1D, 2D, and paired `hires_L16` Monte Carlo run commands.

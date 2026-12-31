# PC-003787: Connecting Ekpyrotic Smoothing to a Nonsingular Bounce with Inhomogeneities

**Status:** Partial result (scoped to **1+1D planar full general relativity** with a **classical massless ghost-field NEC-violating proxy**).  
See `solution.md` for the full derivation, tables, and numerical audit, and `result.json` for the structured summary.

## Summary of Revised Results

Using a 4th-order generalized-harmonic full-GR solver (`gh1d_bounce.cpp`, shift-safe `dt_dyn`, RK4–KO6 stability cap `max_ko_cfl <= 1.000` across all 744 non-worldline CSV rows, and read-only turnaround diagnostics) cross-checked against an independent strictly-hyperbolic synchronous-gauge ($\alpha=1, \beta^1=0$) solver (`sync1d_bounce.cpp`) and proper-time `DOP853` Bianchi-I integration, we evolve strongly inhomogeneous periodic data continuously from ekpyrotic contraction (`ekpx`: $w_{\rm ekp}=13/3 \to w_{\rm post}=0$, $N_{\rm ekp}\approx 1.2\text{--}2.5$) through a ghost-field bounce:

1. **Exact homogeneous Bianchi-I shear bound & momentum-constraint coupling:** Because both $\sigma^2$ and $|E_\chi|$ scale as $a^{-6}$, ekpyrosis suppresses $\rho_{\rm grad}/|E_\chi|$ and $|{}^{(3)}R|/(2|E_\chi|)$ but not $\sigma^2/|E_\chi|$. Homogeneous Bianchi-I bounces iff $\sigma^2/|E_\chi|<1$ (`0.98` bounces at $t_b=813.65, N_{\min}=-3.157860$; `1.02` collapses; proper-time `DOP853` match $\le 3.2\times 10^{-7}$). For pure ghost-gradient data ($k_1=0.0316$), $\max_x \sigma^2/|E_\chi|=\Lambda_\lambda f_3^2$ ($\Lambda_\lambda=1.58$, match $\le 2.2\times 10^{-16}$); all worldlines cleanly pass first bounce at least up to $f_3=0.54$ ($N=512, 1024$, `rel_expand_stop=1.9`, $\mathcal{H}_{\rm norm}=2.87\text{--}3.07\times 10^{-4}$), and tested $f_3\in[0.55, 4.00]$ produce mixed outcomes without global collapse.
2. **Matched `ekpx` ($N_{\rm ekp}\approx 1.54$) vs $w_\phi=0$ `xue` control (`arXiv:1308.3044`, $f_1=0.03$, `eps_ko=0.025`; `probe_F_exact_thresholds.csv`, `probe_H_post_fix.csv`, `f2_smoothing_audit.csv`):**
   - **Supported ekpyrotic gradient-smoothing advantage bands (direct `pk` ratio `b_pk_gphi_max(xue)/b_pk_gphi_max(ekpx)`):**
     - $k_1/|H_0|\in[1.0, 3.2]$: `xue` gradient fraction at `pk` is **`3.1–5.2×` larger** (`ekpx` own initial-to-`pk` suppression `7.7–12.6×` vs `xue` `2.4–2.7×`; `xue` `pk` curvature `3.0–5.0×` larger).
     - $k_1/|H_0|\in[11.1, 44.0]$: `xue` gradient fraction at `pk` is **`2.8–23×` larger** (`ekpx` own suppression `15.4–99.3×` vs `xue` `4.3–26.1×`; `xue` `pk` curvature `1.9–38×` larger).
     - $k_1/|H_0|\in\{4.8, 8.5, 9.5\}$: modest `1.3–1.8×` gradient gain (`1.54×, 1.32×, 1.81×`; at `4.8`, `xue` has `1.39×` smaller absolute `pk` curvature despite `ekpx`'s larger `52.8×` vs `25.3×` own curvature suppression).
   - **Wavenumbers where the $w_\phi=0$ control suppresses scalar gradients MORE than `ekpx`:**
     - $k_1/|H_0|=6.3$: `xue` is **`4.32×` lower** at $N=256$ and $512$ (`4.33×` at $N=1024$; `xue` `22.2×` vs `ekpx` `5.14×` own; control-favored across `[5.5, 7.5]` due to a `xue` standing-wave gradient node near `pk`).
     - $k_1/|H_0|=50.6$: `xue` is **`3.54×` lower** at $N=256$ (`probe_F_exact_thresholds.csv`: `12392×` vs `3502.5×` own), **`3.35×` (`~3.4×`)** using `probe_H_post_fix.csv` $N=512$ rows (`k1=1.60` vs `xue 50.6`), and **`3.47×`/`3.50×` lower** at exact matched $N=512/1024$ (`f2_smoothing_audit.csv`; driven by `xue`'s near-collapse deep contraction $N_{\min}=-2.14$, $\sigma^2/|E_\chi|=0.807$ and standing-wave node, while `ekpx` retains `2.44×` smaller `pk` curvature and `2.56×` smaller pre-bounce shear). Both reversals are invariant across `eps_ko in {0.025, 0.05, 0.10}` and `c_dyn in {0.02, 0.01}` at $N=512$ (`4.32×`; `3.48–3.50×`); averaging across 6 initial standing-wave quadratures (`A4_F2_quadrature_ko`) preserves ekpyrosis's advantage in `[1.0, 3.2]` and `[11.1, 44.0]` (`2.87–10.92×`) while yielding `0.96×` at `6.3` and `0.56×` (`ekpx` `6/6` vs `xue` `3/6` `global_bounce`) at `50.6`.
   - **Upper bounce wavenumber cutoff (`C8`, `R6`, `S6`, `A3`):** shifts up $\sim 15\text{--}25\%$ from `xue`'s `[50.6, 53.8]` (`52.5` already collapses in harmonic slicing; `(53.2, 53.5]` in synchronous proper time at $N=256, 512$) to $k_1\in[1.940234, 1.940430]$ ($k_1/|H_0|\approx 61.34$, $N=1024$, stop-invariant across `rel_expand_stop` and `H_crunch_stop`) in harmonic slicing, and to $k_1\in(2.00, 2.05]$ ($k_1/|H_0|\in(63.2, 64.8]$, `+18–22%` synchronous-to-synchronous) in synchronous proper time.
3. **Inhomogeneous shear on ekpyrotically smoothed data (`F1`: $k_1=0.80, f_1=0.03$; `revision_checks.csv`, `sync_crosscheck.csv`):**
   - Post-bounce sub-Hubble curvature waves cause eventual re-contraction at all tested $\sigma_r^{\rm bg}\ge 0$ (including `0.00`).
   - Separating first bounce from turnaround: for $s_{\rm shear}>0$, all worldlines pass first bounce independently of `rel_expand_stop` up through at least $\sigma_r^{\rm bg}=1.25$ (`H_crunch_stop=500`, $\mathcal{H}_{\rm norm}=7.13\times 10^{-8}$) and `1.50` (`H_crunch_stop=50000`, $2.81\times 10^{-6}$), while asymptotic thresholds remain **inconclusive** in harmonic slicing.
   - For $s_{\rm shear}<0$, ultralocal freeze-out ($\le 1.4\times 10^{-4}$ by $t=250$) yields a sharp proper-time first-bounce threshold $\sigma_r^{\rm bg}\in[0.654, 0.658]$ ($N=256\text{--}1024$, `H_crunch_stop`-independent across `500` and `50000`, via pre-bounce reflection into kination) and two-gauge-certified asymptotic global collapse for $\sigma_r^{\rm bg}\ge 0.99$ (frozen $\min_x \sigma^2/|E_\chi|=1.00730>1$, `ne=0` through `H_crunch_stop=50000`).

## Withdrawn Claims (No Longer Reported as Results)

Following review, the following earlier claims were **withdrawn** and removed from the active results:
- The ghost-gradient all-worldlines-ever-bounce bracket $f_3 \in [0.520056, 0.520117]$ (`C7_bisect_f3`) and the quantitative large-$f_3$ bouncing-fraction comparison against $F_{\rm loc}(f_3) = \frac{2}{\pi}\arcsin(1/(f_3\sqrt{1.58}))$, both of which depend on `rel_expand_stop` and `H_crunch_stop` in harmonic slicing (asymptotic $f_3$ thresholds and mixed fractions are inconclusive).
- The `F1` positive background-shear threshold $\sigma_r^{\rm bg} \in [0.515918, 0.516235]$ (`C6_bisect_shear`), which was set by `rel_expand_stop=0.8` (post-bounce turnaround occurs at all tested $\sigma_r^{\rm bg}\ge 0$, including `0.30` by `rel_expand_stop=1.5` and `0.00` by `rel_expand_stop=4.0`; asymptotic $s_{\rm shear}>0$ first-bounce thresholds are inconclusive).
- Any claim that ekpyrotic contraction's own initial-to-`pk` gradient suppression factors (`7.7–12.6×`, `15.4–3502×`) represent uniform gains over the matched $w_\phi=0$ control across $[1.0, 61.3]$ (corrected above to the direct `pk` ratios and restricted to the supported bands, explicitly reporting the control-favored reversals at $k_1/|H_0|=6.3$ and $50.6$).

## Files in This Folder

- **Documentation & structured result:** `README.md`, `solution.md`, `result.json`, `analysis_summary.json`
- **C++17 solvers:** `gh1d_bounce.cpp` (generalized harmonic), `sync1d_bounce.cpp` (synchronous gauge)
- **Driver & audit scripts:** `run_study.py`, `run_followup_checks.py`, `run_final_suite.py`, `run_probe_H.py`, `run_revision_checks.py`, `run_sync_crosscheck.py`, `run_f2_audit.py`, `analyze_results.py`
- **Data tables (13 summary CSVs, 744 non-worldline rows + 3 flagship worldline CSVs):** `benchmarks.csv`, `probe_A_shear.csv`, `probe_B_grad_phi.csv`, `probe_C_ghost.csv`, `probe_D_nekp.csv`, `probe_E_alt.csv`, `probe_F_exact_thresholds.csv`, `probe_G_followup.csv`, `probe_H_post_fix.csv`, `convergence.csv`, `revision_checks.csv`, `sync_crosscheck.csv`, `f2_smoothing_audit.csv`, `flagship_ekpx_grad_wl.csv`, `flagship_ekpx_phoenix_wl.csv`, `flagship_ekpx_shear_wl.csv`

## Reproduction

```bash
mkdir -p .tmp/pc003787
g++ -O3 -std=c++17 -Wall -Wextra -o .tmp/pc003787/gh1d_bounce gh1d_bounce.cpp -lm
g++ -O3 -std=c++17 -Wall -Wextra -o .tmp/pc003787/sync1d_bounce sync1d_bounce.cpp -lm
python3 run_study.py --stage bench
python3 run_study.py --stage probes
OMP_NUM_THREADS=1 python3 run_followup_checks.py
python3 run_final_suite.py
OMP_NUM_THREADS=1 python3 run_probe_H.py
OMP_NUM_THREADS=1 python3 run_revision_checks.py
OMP_NUM_THREADS=1 python3 run_sync_crosscheck.py
OMP_NUM_THREADS=1 python3 run_f2_audit.py
OMP_NUM_THREADS=1 python3 analyze_results.py
```

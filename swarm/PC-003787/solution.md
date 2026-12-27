# PC-003787: Connecting Ekpyrotic Smoothing to a Nonsingular Bounce with Inhomogeneities

## Verdict Summary

**Status:** Revised partial result (scoped to **1+1D planar full general relativity** with a **classical massless ghost-field NEC-violating proxy**).

Using a standalone, 4th-order generalized-harmonic full-GR solver (`gh1d_bounce.cpp`), we evolve strongly inhomogeneous, non-perturbative, constraint-satisfying periodic initial data **continuously** from an ekpyrotic contracting phase ($w_{\rm ekp}=13/3 \approx 4.33$, $V<0$) through a smooth turnover to $w_{\rm post}=0$, across a nonsingular ghost-field bounce ($\theta = 3H_{\rm loc}$ crossing zero from below), and out into expansion. We benchmark head-to-head against matched matter-like ($w_\phi=0$, $N_{\rm ekp}=0$) Xue et al. (`arXiv:1308.3044`) runs and against an independent proper-time `DOP853` Bianchi-I integration.

> **Revision after review (stop-criterion and turnaround audit):** In response to review, we withdrew three stop-criterion-dependent claims from the prior version: (i) the ghost-gradient all-worldlines-ever-bounce bracket $f_3 \in [0.520056, 0.520117]$ (`C7_bisect_f3`, set by `rel_expand_stop=1.5`), (ii) the quantitative claim that mixed bouncing fractions at larger $f_3$ track the local initial-slice estimate $F_{\rm loc}(f_3) = \frac{2}{\pi}\arcsin(1/(f_3\sqrt{\Lambda_\lambda}))$, and (iii) the `F1` background-shear threshold $\sigma_r^{\rm bg} \in [0.515918, 0.516235]$ (`C6_bisect_shear`, set by `rel_expand_stop=0.8`). We added read-only turnaround and final-slice diagnostics to `gh1d_bounce.cpp` (bit-for-bit identical on all original evolution fields), ran a 192-run harmonic verification suite (`run_revision_checks.py` $\to$ `revision_checks.csv`) separating first bounce (`n_ever_bounced`) from later post-bounce re-contraction (`n_ever_turnaround`, `first_turn_t`, `first_turn_dN`) across `rel_expand_stop` and `H_crunch_stop`, and built an independent strictly-hyperbolic synchronous-gauge ($\alpha=1, \beta^1=0$) full-GR solver (`sync1d_bounce.cpp`, `run_sync_crosscheck.py` $\to$ `sync_crosscheck.csv`, 59 runs) to cross-check physical turnaround, quantify large-$f_3$ coordinate-fraction growth, resolve the negative-shear `F1` first-bounce transition in proper time ($N=256\text{--}1024$), and cross-check the `C8` upper wavenumber cutoff. We also audited the remaining probes for `H_crunch_stop` sensitivity and narrowed secondary descriptions in `probe_A` and `probe_B` accordingly.

> **Earlier solver fixes (retained):** `gh1d_bounce.cpp` uses shift-safe dynamical timestepping `r0 = |P00 / (alpha^2 + g01^2/g11)|` plus explicit lapse rate `ral = |d_t(alpha^2)|/(2 alpha^2)`, an explicit RK4–KO6 stability cap `dt_ko = dx / eps_ko` (`max_ko_cfl <= 1.000 < 2.785294` across all 560 non-worldline CSV rows), and explicit `aborted_<stop_reason>` labeling (`0` mislabeled aborts).

### Key Quantitative Answers (Revised)

1. **Exact homogeneous Bianchi-I shear bound & ghost-gradient momentum-constraint coupling:**
   - For a massless ghost $\chi$, both shear $\sigma^2$ and ghost density $|E_\chi|$ scale as $a^{-6}$, so ekpyrotic contraction ($w_\phi \gg 1$) suppresses $\sigma^2/E_\phi$, $\rho_{\rm grad}/|E_\chi|$, and $|{}^{(3)}R|/(2|E_\chi|)$, **not** $\sigma^2/|E_\chi|$.
   - Homogeneous Bianchi-I benchmark (`ekpx`, `benchmarks.csv`): exact bounce threshold $\sigma^2/|E_\chi| < 1$ (`0.98` bounces at $t_b = 813.65$, $N_{\min} = -3.157860$; `1.02` collapses at $N_{\min}=-4.366781$, matching independent proper-time `DOP853` to $|\Delta N_{\min}| = 3.2\times 10^{-7}$ at `0.98` and $1.1\times 10^{-7}$ at `1.02`).
   - **Pure ghost-gradient initial data** ($f_3\neq 0, f_0=f_1=f_2=0, k_1=0.0316$): the exact nonlinear momentum constraint gives the initial peak shear ratio $\max_x \sigma^2/|E_\chi| = \Lambda_\lambda f_3^2$ with $\Lambda_\lambda = 1 + \lambda^2 + (1+\lambda)^2 = 1.58$ ($\lambda=-0.3$), reproduced to $\le 2.2\times 10^{-16}$ relative error.
     - **Withdrawn $f_3$ threshold & verified lower bound (`R1_f3_stop_sens`, `revision_checks.csv`):** The prior bracket $[0.520056, 0.520117]$ was an artifact of `rel_expand_stop=1.5` stopping via `mixed_expand_done` at $t \approx 240.8$ while late-bouncing high-shear worldlines were still contracting. Extending `rel_expand_stop` to `1.7` lets every worldline bounce at $f_3 = 0.522$ ($N=512, 1024$: `ne=N`, $t_b \in [113.2, 242.6]$, $\mathcal{H}_{\rm norm}=2.83\times 10^{-4}$) and $f_3 = 0.530$ ($N=512, 1024$: `ne=N`, $t_b \in [113.3, 250.2]$, $\mathcal{H}_{\rm norm}=2.78\text{--}2.85\times 10^{-4}$), and at `rel_expand_stop=1.9`, $f_3 = 0.540$ also achieves `ne=N` ($N=512, 1024$: $t_b \in [112.9, 260.1]$, $\mathcal{H}_{\rm norm}=2.87\text{--}3.07\times 10^{-4}$). Further extension hits a sharp post-bounce turnaround caustic at the *early-bouncing* patches ($t \approx 265\text{--}267$, $\mathcal{H}_{\rm norm} \approx 0.62\text{--}1.00$, independent of $\epsilon_{\rm ko}=0.1$ vs $0.025$), which terminates constant-harmonic-time slices before late-bouncing patches finish contracting for $f_3 \ge 0.55$ ($f_3=0.545$ reaches `ne=512/512` at $t_{b,\max}=265.2$; $f_3=0.550$ reaches `ne=497/512` at $t_{\rm end}=266.8$). Thus the asymptotic all-worldlines-ever-bounce threshold in $f_3$ is **inconclusive** in harmonic slicing; we retain only the lower bound that all worldlines cleanly pass first bounce up to at least $f_3 = 0.54$ ($s_i = 0.461$).
     - **Large-$f_3$ mixed outcomes & withdrawn $F_{\rm loc}(f_3)$ comparison (`R2_f3_large_sens`, `revision_checks.csv`):** Because $\sigma^2/|E_\chi| = \Lambda_\lambda f_3^2 \cos^2(k_1 x)$ vanishes at the extrema of $\chi$, every tested $f_3 \in [0.55, 4.00]$ ($s_i \le 25.28$) yields mixed bouncing/non-bouncing patches rather than global collapse (with shear-free patches bouncing early at $t_b = 51.9\text{--}113.1$). However, the coordinate bouncing fraction does **not** stabilize with run length or crunch cutoff, and does **not** converge to $F_{\rm loc}(f_3)$: at $f_3=1.00$ ($N=256$), `ne` rises $154 \to 166 \to 180$ (`0.602 -> 0.648 -> 0.703`, vs $F_{\rm loc}=0.586$; $N=512$: `0.594 -> 0.648 -> 0.707`) across `rel_expand_stop=0.8, 1.5, 3.0..10.0` until the turnaround caustic at $t \approx 245\text{--}249$; for $f_3 \in [1.25, 2.50]$ at `rel_expand_stop=10.0`, raising `H_crunch_stop` from `500` to `2000` to `10000` extends harmonic time (via harmonic singularity avoidance) and pushes `ne/N` well above $F_{\rm loc}(f_3)$ (e.g., $f_3=1.50$: `0.414 -> 0.477 -> 0.484` vs `0.356`; $f_3=2.00$: `0.312 -> 0.398 -> 0.430` vs `0.260`; $f_3=2.50$: `0.227 -> 0.336 -> 0.406` vs `0.206`), because shift advection ($\beta^1\neq 0$) and nonlinear evolution alter $\sigma^2/|E_\chi|$ along constant-$x$ grid lines (in `S5_f3_shift_audit`, `sync_crosscheck.csv`, even *before* any point bounces at $f_3=2.50, t=40$, `ne=0`, $\mathcal{H}_{\rm norm}=4.18\times 10^{-7}$, the coordinate fraction with $\sigma^2/|E_\chi|<1$ has already grown from $F_{\rm loc}=0.206$ to `0.258`, reaching `0.406` by $t=130$; at $f_3=1.50$, from $0.356$ to `0.406` by $t=60$ and `0.477` by $t=180$). At $f_3=4.00$, `ne/N` rises from `0.094` (`H_crunch_stop=500`, $t=59.0$) to `0.133` ($N=256$) / `0.137` ($N=512$) at `H_crunch_stop=2000..10000` ($t=73.0$, $\mathcal{H}_{\rm norm}=5.06\times 10^{-2}$ at $N=512$). We therefore withdraw the quantitative $F_{\rm loc}(f_3)$ comparison and report the asymptotic mixed fractions as stopping-dependent / inconclusive in harmonic slicing.
   - **Momentum-constraint shear coupling for $\phi$ gradients (`probe_B_grad_phi.csv`, `R6_secondary_audits`):** $\partial_x A_{11} = -Q_\phi \partial_x \phi + Q_\chi \partial_x \chi$ generates $\sigma^2_{\rm mom} \approx \frac{1}{2}\Lambda_\lambda(\dot\phi_0 f_1)^2$ **independent of $k_1$**. At $r_0=30, k_1=0.01, f_1=0.15$ ($\Omega_{\rm grad,\phi}=3.6\times 10^{-4}$), $\sigma^2_{\rm mom}/|E_\chi|=2.24>1$ already disrupts global bounce (`mixed_phoenix`, `ne=36/256` at `H_crunch_stop=500`, `62/256` at `5000`, $\mathcal{H}_{\rm norm} \le 5.4\times 10^{-6}$). At $f_1=0.25$, `H_crunch_stop=500` stops before any patch bounces (`ne=0/256`, $t=92.3$), while raising `H_crunch_stop=5000` lets `12/256` shear-free points near $\cos(k_1 x)=0$ bounce ($t=119.7$, $\mathcal{H}_{\rm norm}=5.7\times 10^{-6}$).

2. **Continuous ekpyrotic smoothing vs matched `xue` ($N_{\rm ekp}=0$) across $k_1/|H_0| \in [1.0, 63.3]$ (`F2`, uniform `eps_ko=0.025`, $f_1=0.03$, initial $\sigma^2/|E_\chi|=0.0896$):**
   Every tested wavenumber in `ekpx` up to $k_1/|H_0|=53.8$ ($k_1=1.70$) has **100% of worldlines pass first bounce** (`ne = N`). Throughout `F2`, `global_bounce` denotes all worldlines bouncing and remaining expanding through the finite post-bounce window `rel_expand_stop=0.8` (at larger $\Delta N \sim 1.5\text{--}3.0$, even $s_{\rm shear}=0$ runs can later turn around once $\phi$ re-enters $V<0$ or sub-Hubble curvature waves oscillate $H_{\rm loc}$ across zero; Section 3.4). Three wavenumber regimes occur:
   - **Long-wavelength ($k_1/|H_0| \in [1.0, 3.2]$):** clean `global_bounce` through `rel_expand_stop=0.8` (`Hn=8.8e-7..1.7e-5`; `gap_3.2` converges $1.65\times 10^{-5}\to 1.18\times 10^{-6}\to 1.58\times 10^{-7}$ at $N=256..1024$); `ekpx` suppresses $\rho_{\rm grad,\phi}/|E_\chi|$ by **7.7–12.6$\times$** and $|{}^{(3)}R|/(2|E_\chi|)$ by **75.9–118.7$\times$** (vs `xue` 2.4–2.7$\times$ and 8.2–36.0$\times$).
   - **Intermediate post-bounce steepening band ($k_1/|H_0| \in [4.8, 9.5]$):** 100% of worldlines pass first bounce (`ne=N`), `g_phi` suppression dips to a local minimum of **5.1–7.6$\times$** (`R3`: **32.3–52.8$\times$**), and post-bounce harmonic/nonlinear spikes develop at $x=0$ (`k/H0=4.8`: `global_bounce`, `H0n` converges $2.90\times 10^{-1}\to 1.94\times 10^{-2}\to 4.71\times 10^{-3}$; `k/H0=6.3`: `aborted_dt_min` *post-bounce* at $x=0$ at $N=256,512,1024$ with `Hn=0.65..0.72` despite 4th-order convergence up through bounce at $t=150$; `k/H0=8.5`: converges from `mixed_phoenix` `bf=0.984, Hn=0.61` at $N=256$ to `global_bounce` `bf=1.000, Hn=0.403 -> 0.133`, `H0n: 822 -> 2.48 -> 0.675` at $N=512,1024$).
   - **Deep sub-Hubble ekpyrotic-smoothing window & upper cutoff ($k_1/|H_0| \in [11.1, 61.3]$):** clean `global_bounce` through `rel_expand_stop=0.8` (`Hn=1.34e-8..8.07e-5`) suppressing gradients **15.4–3502$\times$** and curvature **44.2–745.2$\times$** (`k/H0=15.8`: `99.3x`/`439.9x` vs `xue` `4.3x`/`3.9x`; `k1=1.20 N=1024`: `Hn=1.34e-8`; `k1=1.50 N=1024`: `Hn=1.78e-8`; `k1=1.90 N=1024`: `Hn=2.93e-8`, `H0n=2.73e-4`), interrupted only by a narrow post-bounce focusing spike at `k1=1.70` (`aborted_dt_min` at $x=L/2$, `ne=N`; `k1=1.75` clears to `global_bounce Hn=0.114` at $N=512$).
   - **Upper collapse cutoff (`C8_bisect_k1hi`, `eps_ko=0.025`, stop-verified in `R6_secondary_audits` and cross-checked in synchronous gauge `S6_C8_sync`):** in harmonic slicing, `C8` monotonically converges across 4 resolutions to **`k1_crit in [1.940234, 1.940430]` at $N=1024$** ($k_1/|H_0| \approx 61.34$, from `[1.9285, 1.9287]` at $128$, `[1.9336, 1.9338]` at $256$, `[1.9373, 1.9375]` at $512$), and its harmonic bracketing regimes are invariant across `rel_expand_stop in {0.4, 0.8, 1.5}` and `H_crunch_stop in {500, 5000, 50000}` at $N=256, 512$ (`k1=1.90` `global_bounce`, `1.95` `mixed_phoenix`, `2.00` `global_collapse`). Cross-checking in synchronous proper-time gauge (`S6_C8_sync`, `H_crunch_stop=50000`, $N=256, 512$) confirms `k1=1.90` `global_bounce` ($H_{\min}=-37.93, \mathcal{H}_{\rm norm}=6.05\times 10^{-6}\to 3.92\times 10^{-7}$) and shows that harmonic slicing's `1.94` cutoff is actually a conservative lower bound set by steep harmonic-constraint growth ($H^0_{\rm norm}\sim 53\text{--}285$ at `1.95`): in synchronous proper time, `k1=1.95` and `2.00` still bounce smoothly everywhere ($H_{\min}=-171.96, -5167.7$; $N=512$ $\mathcal{H}_{\rm norm}=5.30\times 10^{-7}, 1.45\times 10^{-5}$), shifting the proper-time collapse transition even higher to **`k1 in (2.00, 2.05]`** ($k_1/|H_0|\in(63.2, 64.8]$; `2.05` `mixed_phoenix` `ne=83/256, 165/512`, $\mathcal{H}_{\rm norm}=7.68\times 10^{-9}$; `2.10` `global_collapse` `ne=0/N`, $\mathcal{H}_{\rm norm}=1.08\times 10^{-6}$). By comparison, matched `xue` (`eps_ko=0.025`) collapses between **`k/H0 = 50.6`** and **`53.8`**, so $N_{\rm ekp}\approx 1.54$ raises the upper bounce wavenumber cutoff by **$\sim 15$–$25\%$** despite starting with $4.2\times$ larger initial shear (`0.0896` vs `0.0213`).

3. **Shear on ekpyrotically smoothed data (`F1`: $k_1=0.80, f_1=0.03$) — withdrawn `0.516` threshold, first-bounce vs turnaround separation, and Kasner sign asymmetry (`R3`–`R5`, `revision_checks.csv`):**
   - **Withdrawal of `0.516` threshold (`R3_F1_stop_turnaround`):** The prior bracket $\sigma_r^{\rm bg} \in [0.515918, 0.516235]$ (`s_shear > 0`, `rel_expand_stop=0.8`) is **withdrawn**. For the same data, stopping at `rel_expand_stop=0.4` yields `global_bounce` at $\sigma_r^{\rm bg}=0.53$ ($N=256, 512$: `nb=ne=N`, $\mathcal{H}_{\rm norm}=1.87\times 10^{-7} \to 1.14\times 10^{-8}$), whereas extending to `rel_expand_stop=1.5` already yields `mixed_phoenix` at $\sigma_r^{\rm bg}=0.30$ where every worldline bounces first (`ne=N`) and then turns around ($N=256$: `nb=188/256, Hn=1.56e-5`; $N=512$: `nb=378/512, Hn=9.71e-7`; $N=1024$: `nb=756/1024, Hn=6.12e-8`, exact 4th-order). Even at $\sigma_r^{\rm bg}=0.30$ with `rel_expand_stop=0.8`, our new turnaround diagnostic reveals `n_ever_turnaround = 41/256` (`81/512`) already crossed $H_{\rm loc} \le 0$ at `first_turn_t = 251.42` (`first_turn_dN = 0.630 < 0.8`) before oscillating back above zero prior to $t_{\rm end}=259.51$ (`n_bounced_now = N`). Indeed, **every tested `F1` run down to $\sigma_r^{\rm bg}=0.00$ eventually re-contracts** (`sr=0.00`: `first_turn_dN = 2.042`, `nb=0/256` by `rel=4.0`; `sr=0.10`: `1.669`; `sr=0.20`: `1.280`; `sr=0.30`: `0.630`; `sr=0.40`: `0.094`; `sr=0.50`: `0.009`; `sr=0.53`: `0.001`) due to the post-bounce sub-Hubble ($k_1/|H_0|=25.3$) standing curvature/shear wave oscillating $H_{\rm loc}$ across zero. Hence no positive $\sigma_r^{\rm bg}$ threshold exists for permanent monotonic expansion in `F1`.
   - **Separating first bounce from turnaround for `F1 sgn = +1` (`R4_F1_first_bounce_pos`) — asymptotic upper threshold inconclusive:** Under the first-bounce criterion (`n_ever_bounced == N`), all worldlines cleanly pass first bounce independently of `rel_expand_stop in {0.4, 0.8, 10.0}` up through at least $\sigma_r^{\rm bg} = 1.25$ at `H_crunch_stop=500` ($N=256$: `ne=256/256, t_b in [206.2, 396.9], Hn=1.16e-6`; $N=512$: `ne=512/512, Hn=7.13e-8`). Raising `H_crunch_stop` to `5000` and `50000` extends `ne=N` further to $\sigma_r^{\rm bg} = 1.40$ ($N=512$: `ne=512/512, Hn=3.15e-5`) and $1.50$ ($N=512$: `ne=512/512, Hn=2.81e-6`), and at $1.60\text{--}1.75$ `ne` still grows with `H_crunch_stop` (`sr=1.60`: `0 -> 69 -> 220/256`; `sr=1.75`: `0 -> 0 -> 27/256`). Physically, $s_{\rm shear}>0$ contracts $g_{11}$ fastest ($K_{11} > K/3$), blue-shifting the sub-Hubble wave so gradients and curvature never freeze out (`g_phi/|E_chi| ~ 0.1`, `|R_3|/(2|E_chi|) ~ 0.3–0.8`), repeatedly driving $\sigma^2/|E_\chi|$ locally below `1` while harmonic singularity avoidance lengthens the run with `H_crunch_stop`. We therefore report the asymptotic first-bounce and global-collapse shear thresholds for `F1 sgn = +1` as **inconclusive** in harmonic slicing.
   - **Kasner ultralocal freeze-out, proper-time first-bounce threshold, and collapse certification for `F1 sgn = -1` (`R5_F1_neg_ultralocal`, `sync_crosscheck.csv` `S2`–`S3`):** Conversely, $s_{\rm shear}<0$ contracts $g_{11}$ slowest, causing spatial gradients and 3-curvature to freeze out exponentially during contraction (`g_phi/|E_chi|, |R_3|/(2|E_chi|) <= 1.4e-4` by $t=250$ and $\le 10^{-8}$ by $t=390$) and preventing synchronous geodesic caustics ($K^1{}_1 < K/3$). Every worldline locks onto a time-frozen, resolution-converged pre-bounce $\sigma^2/|E_\chi|(x)$ profile matching to 5 digits between harmonic gauge (`R5`, $t=250, N=256\text{--}1024, \mathcal{H}_{\rm norm}\sim 10^{-9}$) and independent synchronous proper-time gauge (`sync1d_bounce.cpp`, `S3`, $\mathcal{H}_{\rm norm}\sim 10^{-9}$): its peak crosses `1` between $\sigma_r^{\rm bg}=0.65$ (`0.98532` vs `0.98538`) and $0.68$ (`1.01440` vs `1.01443`), and its trough crosses `1` between $\sigma_r^{\rm bg}=0.98$ (`0.99459`) and $0.99$ (`1.00730`). In synchronous proper time (`S3`), where early-patch harmonic time dilation is eliminated, `F1 sgn = -1` exhibits a sharp, `H_crunch_stop`-independent (`500` and `50000`), 3-resolution-converged ($N=256, 512, 1024$) **first-bounce threshold $\sigma_r^{\rm bg} \in [0.654, 0.658]$**: at `0.654`, every worldline bounces cleanly (`ne=N, nt=0` through `rel=2.0`, $\tau_b\in[7.146, 7.285]$, 4th-order $\mathcal{H}_{\rm norm}=5.97\times 10^{-7}\to 3.08\times 10^{-8}\to 5.08\times 10^{-9}$, $\mathcal{M}_{1,L^2}=2.03\times 10^{-1}\to 1.38\times 10^{-2}\to 8.35\times 10^{-4}$), whereas at `0.658` the patch at $x=L/2$ reflects off the positive exponential wall back into $\phi>0$ kination ($w_\phi\to 1$) prior to $H=0$ and collapses (`ne=241/256, 481/512, 963/1024` [`0.9404`], identical at `H_crunch_stop=500` and `50000`, $\mathcal{H}_{L^2}=2.70\times 10^{-4}\to 2.00\times 10^{-5}\to 2.07\times 10^{-6}$ at `H_lim=500`, $\mathcal{H}_{\rm norm}=1.27\text{--}5.30\times 10^{-9}$) even though $\max_x \sigma^2/|E_\chi|=0.993<1$. For **$\sigma_r^{\rm bg} \ge 0.99$**, both harmonic and synchronous gauges certify asymptotic global collapse ($\min_x \sigma^2/|E_\chi| = 1.00730 > 1$ at `0.99` and `1.02004 > 1` at `1.00`, `ne=0` through `H_crunch_stop=50000` at $N=256, 512$, $\mathcal{H}_{\rm norm} = 1.14\text{--}1.22\times 10^{-9}$ in synchronous gauge). Synchronous runs at `rel_expand_stop=4.0` (`S2`) also confirm that late post-bounce turnaround in `ekpx` is a gauge-independent physical effect of $\phi$ re-entering $V<0$.
   - **Shear-sign asymmetry in `probe_A` ($k_1=0.0316, f_0=-0.002, f_1=0.08, f_2=0.001, f_3=0.02$, `R6_secondary_audits`):** At $\sigma_r^{\rm bg}=1.20$, `sgn=+1` bounces earlier and over a larger fraction than `sgn=-1`, though raising `H_crunch_stop` from `500` to `5000` turns `sgn=-1` from `ne=0/256` (`t=207.1`) into `mixed_phoenix` (`ne=48/256, t=243.3`, vs `sgn=+1` `ne=75 -> 107/256`); at $\sigma_r^{\rm bg}=1.50$, `sgn=+1` still yields bouncing patches at `H_crunch_stop=5000` (`ne=85/256`, vs `0` at `500`) while `sgn=-1` remains `ne=0/256` through `H_crunch_stop=5000`.

4. **Mixed-phoenix slice sensitivity & post-bounce interface caustics (`F3_flagship_phoenix`: $k_1=0.0316, \sigma_r^{\rm bg}=0.25, f_2=0.008$, `R6_secondary_audits`):**
   - At `rel_expand_stop=0.8` ($t_{\rm end}=163.64$, `Hn=7.22e-6`), 147/256 worldlines expand, 0 turn around, and 109/256 have not bounced yet, giving clean separation on `s1` (`<=0.3242` vs `>=0.3342`), `s2` (`<=0.3219` vs `>=0.3315`), and `pk` (`<=0.3210` vs `>=0.3305`). Extending `rel_expand_stop` to `1.5, 2.5, 4.0` and raising `H_crunch_stop` from `500` to `5000` freezes the first-bounce count at `ne = 159/256` (`t_end = 187.44..187.45`, `Hn=1.55e-4`): `106` expanding, `53` bounced-then-turned-around (`Hmin=-501.0`, sharp interface caustic at `i=26,230`), and `97` never bounced (with `s1_ever_max=0.3907` vs `s1_nev_min=0.4034`).

5. **Ekpyrotic duration ($N_{\rm ekp}$) & ghost fraction ($r_0$) scaling (`F4`, $k_1/|H_0|=15.8, f_1=0.03$):**
   - Raising $\phi_0 = 0.6 \to 0.8 \to 1.0$ ($N_{\rm ekp}=1.184 \to 1.538 \to 1.902$, $r_0=30$) monotonically boosts gradient crushing **73.5$\times$ $\to$ 99.3$\times$ $\to$ 186.3$\times$** (`Hn = 2.67e-8..2.83e-8`). At $\phi_0=1.2, r_0=20$ ($N_{\rm ekp}=2.484$), all 256/256 worldlines bounce, then 83 turn around post-bounce (`Hn=1.54e-3`).
   - Raising $r_0 = 10 \to 100$ (initial $\rho_{\rm grad,\phi}/|E_\chi|: 0.34 \to 3.71$, $|{}^{(3)}R|/(2|E_\chi|): 1.27 \to 12.94$) still gives clean `global_bounce` through `rel_expand_stop=0.8` (`Hn = 2.79e-8..3.90e-7`), crushing gradients **99–1711$\times$** and curvature **29.8–728.4$\times$**.

---

## 1. Model, Equations, and Numerical Method

### 1.1 Action and Smooth Ekpyrotic-to-Matter Turnover Potential

In reduced Planck units ($8\pi G = 1$) with signature $(-,+,+,+)$, we adopt the classical two-scalar action of Xue et al. (`arXiv:1308.3044`, Eq. 1):
$$\mathcal{L} = -\tfrac{1}{2}(\partial\phi)^2 - V(\phi) + \tfrac{1}{2}(\partial\chi)^2,$$
where $\phi$ is a canonical scalar field and $\chi$ is a massless ghost field ($\nabla_\alpha\nabla^\alpha\chi=0$, $w_\chi=1$, $\rho_\chi \propto -a^{-6}$ in FLRW) serving as a classically well-posed NEC-violating bounce proxy.

To connect ekpyrotic smoothing ($w_\phi \gg 1$) continuously to the ghost bounce (impossible for a pure negative exponential $V=-V_0 e^{-c\phi}$ with $c>\sqrt{6}$), we use the $C^\infty$ turnover potential (`--model ekpx`):
$$V(\phi) = -V_0 e^{-c\phi}\, s(\phi) + V_1 e^{-c_m\phi}\big(1-s(\phi)\big), \qquad s(\phi) = \tfrac{1}{2}\!\left(1 + \tanh\frac{\phi - \phi_b}{\Delta}\right), \qquad V_1 = f_m V_0 e^{(c_m-c)\phi_b}.$$
- **Baseline `ekpx`:** $c=4.0$ ($w_{\rm ekp}=13/3\approx 4.33$), $c_m=\sqrt{3}$ ($w_{\rm post}=0$), $V_0=0.1$, $\phi_b=0.0$, $\Delta=0.5$, $f_m=0.51$, $\phi_0=0.8$, $r_0=30$, $\lambda=-0.3$ ($\Lambda_\lambda=1.58$), giving $H_0 = -0.03163103719$, $\dot\phi_0 = -0.1142099176$, $\dot\chi_0 = 0.01438765645$, $K_0 = 0.09489311157$.
- **Post-bounce background behavior of `ekpx`:** In homogeneous `ekpx`, $\phi$ rolls down past $\phi_b = 0$ into $V > 0$ before bouncing, then rolls back across $\phi_b = 0$ into the negative potential $V(\phi) < 0$ during expansion ($\Delta N \approx 1.6\text{--}2.0$ past $N_{\min}$, where $|V|/(\tfrac{1}{2}\dot\phi^2) \approx 0.43\text{--}0.47$ and the background enters a kination-like regime $\rho_\phi \propto a^{-6}$). Homogeneous `ekpx` expands monotonically forever ($\tau \le 2000$ in `DOP853`), but in inhomogeneous solutions, spatial curvature ${}^{(3)}R > 0$ ($\propto a^{-2}$) or sub-Hubble curvature/shear standing waves readily drive local $H_{\rm loc}$ back below zero during expansion.
- **Matched control (`--model xue`):** $V(\phi)=V_0 e^{-c\phi}$, $c=\sqrt{3}$, $V_0=0.1$, $\phi_0=0.0$ ($w_\phi=0$, $N_{\rm ekp}=0$).
- **Alternative exit (`probe_E_alt.csv`, $c_m=1.0, f_m=1.0, r_0=100$):** `sig=0.00` gives `mixed_phoenix` (`bf=0.141, Hn=1.0e-5`); all tested nonzero shear (`0.50..1.20`) and gradient (`f1=0.15..0.50`) runs stop at `crunch_H_limit` (`H_crunch_stop=500`) with `ne=0` (`Hn=3.4e-6..8.7e-6` for shear, `4.8e-3..2.5e-1` for `f1`).

### 1.2 Exact 1+1D Planar Harmonic Evolution Equations & Initial Data

All fields depend only on $(t,x)$ with periodic $x \in [0, L]$ and translational + reflection symmetry in $(y,z)$, evolving $(g_{00}, g_{01}, g_{11}, g_{22}, g_{33}, \phi, \chi)$, their time derivatives $P$, and normal integrated expansion $\mathcal{N}$ ($\partial_0\mathcal{N}=\beta^1\partial_x\mathcal{N}+\alpha\theta/3$, $\theta=-K$) in harmonic gauge ($H^\mu \equiv g^{\alpha\beta}\Gamma^\mu{}_{\alpha\beta}=0$):
$$-g^{00}\partial_0 P_{\alpha\beta} = 2g^{01}\partial_x P_{\alpha\beta} + g^{11}\partial_x^2 g_{\alpha\beta} - 2g^{\lambda\mu}g^{\rho\nu}\partial_\mu g_{\nu(\alpha}\partial_{\beta)} g_{\lambda\rho} + 2\Gamma^\gamma{}_{\sigma\alpha}\Gamma^\sigma{}_{\gamma\beta} + 2\big(\partial_\alpha\phi\partial_\beta\phi - \partial_\alpha\chi\partial_\beta\chi + V g_{\alpha\beta}\big),$$
$$-g^{00}\partial_0 P_\phi = 2g^{01}\partial_x P_\phi + g^{11}\partial_x^2\phi - V'(\phi), \qquad -g^{00}\partial_0 P_\chi = 2g^{01}\partial_x P_\chi + g^{11}\partial_x^2\chi.$$
Initial data satisfy the York–Lichnerowicz periodic constraints on a CMC slice ($H_\mu(0,x)=0$ identically) with exact trigonometric Fourier integration of the momentum constraint $\partial_x A_{11} = -Q_\phi\partial_x\phi + Q_\chi\partial_x\chi$ and 4th-order cyclic-tridiagonal bordered Newton solution of the Hamiltonian constraint (residual $<10^{-12}$). Optional Gundlach damping `--kappa` defaults to `0.0` throughout.

### 1.3 Discretization, Timestep Controls, and Read-Only Turnaround Diagnostics

- **Spatial:** 4th-order centered periodic FD + 6th-order Kreiss–Oliger dissipation (`ko6` Nyquist eigenvalue $-\epsilon_{\rm ko}/\Delta x$).
- **Temporal:** Classic RK4 with $\Delta t = \min(\Delta t_{\max},\, \mathrm{CFL}\,\Delta x/c_{\max},\, c_{\rm dyn}/r_{\max},\, \Delta x/\epsilon_{\rm ko})$, shift-safe `r0 = |P00 / (alpha^2 + g01^2/g11)|`, explicit lapse rate `ral = |d_t(alpha^2)|/(2 alpha^2)`, and RK4–KO6 stability cap `dt_ko = dx / eps_ko` (`max_ko_cfl <= 1.000 < 2.785294` across all 560 runs).
- **Outcome guard & turnaround separation (`gh1d_bounce.cpp`):** `dt_min`, `non_lorentzian`, `nan_inf`, `max_steps`, `alpha_min`, and `t_max` with `n_ever_bounced==0` are always labeled `aborted_<stop_reason>`. To separate **first bounce** from **later post-bounce re-contraction**, `gh1d_bounce.cpp` records read-only per-grid-point diagnostics without modifying evolution:
  - `n_ever_bounced` (grid points ever crossing $\theta > 0$ from below),
  - `n_bounced_now` (grid points with $\theta > 0$ at $t_{\rm end}$),
  - `n_ever_turnaround` and `n_turnaround_now` (bounced grid points that later cross $\theta \le 0$, ever or at $t_{\rm end}$),
  - `first_turn_t` and `first_turn_dN` (harmonic time and mean post-bounce expansion $N_{\rm mean} - \min N_{\rm mean}$ of the first turnaround),
  - `end_sig_Echi_min`, `end_sig_Echi_max`, `end_gphi_Echi_max`, `end_R3_Echi_max` (final-slice spatial bounds).
- **Normalized constraint residuals:** $\mathcal{H}_{\rm norm}=\max|\mathcal{H}_{\rm ADM}|/\max(\theta^2+2\sigma^2+2|E_\phi|+2|E_\chi|+|{}^{(3)}R|,10^{-30})$, $H^0_{\rm norm}=\max \alpha|H^0|/\max(|H_{\rm loc}|,10^{-3})$, $H^1_{\rm norm}=\max\sqrt{g_{11}}|H^1|/\max(|H_{\rm loc}|,10^{-3})$. Worldline slices: `s1` ($|E_\chi|/E_\phi\ge 0.01$), `s2` ($\ge 0.10$), `pk` (pre-bounce max $|H_{\rm loc}|$).

---

## 2. Benchmarks (`benchmarks.csv` & Independent Proper-Time `DOP853` Check)

### 2.1 Benchmark 1: Homogeneous FLRW `ekpx` vs `DOP853` ODE

| $\Delta t_{\max}$ | $\max|\Delta\mathcal{N}|$ | Order $p$ | $\max|\Delta H|$ | Order $p$ | $\max|\Delta\phi|$ | Order $p$ | $\max\mathcal{H}_{\rm norm}$ | $\max H^0_{\rm norm}$ | $t_b$ |
|---|---|---|---|---|---|---|---|---|---|
| `0.1000` | $3.12\times 10^{-4}$ | — | $5.42\times 10^{-5}$ | — | $1.04\times 10^{-3}$ | — | $3.39\times 10^{-3}$ | $4.48\times 10^{-2}$ | `121.3000` |
| `0.0500` | $1.94\times 10^{-5}$ | **4.009** | $3.37\times 10^{-6}$ | **4.008** | $6.43\times 10^{-5}$ | **4.009** | $2.13\times 10^{-4}$ | $2.79\times 10^{-3}$ | `121.3000` |
| `0.0250` | $1.21\times 10^{-6}$ | **3.999** | $2.11\times 10^{-7}$ | **4.001** | $4.02\times 10^{-6}$ | **3.998** | $1.33\times 10^{-5}$ | $1.75\times 10^{-4}$ | `121.2750` |
| `0.0125` | $7.57\times 10^{-8}$ | **4.001** | $1.32\times 10^{-8}$ | **4.001** | $2.51\times 10^{-7}$ | **4.001** | $8.33\times 10^{-7}$ | $1.09\times 10^{-5}$ | `121.2750` |

### 2.2 Benchmark 2: Homogeneous Bianchi-I Shear-vs-Ghost Bound (`ekpx`, `max_steps=600000`)

| $\sigma^2/|E_\chi|$ | PDE Outcome ($s>0 / <0$) | PDE $t_b$ | ODE $t_b$ | PDE $N_{\min}$ ($s>0 / <0$) | ODE $N_{\min}$ | PDE $\max\mathcal{H}_{\rm norm}$ ($s>0 / <0$) |
|---|---|---|---|---|---|---|
| `0.00` | `global_bounce` | `121.30` | `121.269` | `-1.931589` | `-1.931589` | $2.27\times 10^{-8}$ |
| `0.50` | `global_bounce` / `global_bounce` | `171.65` | `171.637` | `-2.169322` | `-2.169322` | $3.28\times 10^{-8}$ / $3.28\times 10^{-8}$ |
| `0.90` | `global_bounce` / `global_bounce` | `378.55` | `378.518` | `-2.690333` | `-2.690333` | $5.46\times 10^{-8}$ / $5.46\times 10^{-8}$ |
| `0.98` | `aborted_max_steps`* / `global_bounce` | `813.65` | `813.646` | `-3.157860` / `-3.157860` | `-3.157861` | $4.46\times 10^{-6}$ / $4.72\times 10^{-8}$ |
| `1.02` | `global_collapse` / `global_collapse` | — | — | `-4.366781` / `-4.366813` | `-4.366781` | $2.86\times 10^{-7}$ / $1.33\times 10^{-8}$ |
| `1.20` | `global_collapse` / `global_collapse` | — | — | `-3.941240` | `-3.941106` | $1.30\times 10^{-8}$ / $1.30\times 10^{-8}$ |

(*`0.98 sgn=+1` bounced cleanly at $t_b=813.65$, $N_{\min}=-3.157860$, then hit `max_steps=600000` at $t>1300$ because Kasner-axis expansion drives $c_{\max}=\sqrt{g_{22}g_{33}}>7500$; explicitly tagged `aborted_max_steps`.)

### 2.3 Benchmark 3: Xue et al. (`arXiv:1308.3044`) $w_\phi = 0$ Ghost Bounce

Proper-time `DOP853` background (`r0=1000`): $t_b = 88.7643$, $N_{\min} = -2.083040$ (`max_rel_fried = 2.20e-6`).

| Case (Ref. Eq.) | $N$ | Outcome | $f_{\rm bounced}$ (`ne/N`) | Initial $\sigma^2/|E_\chi|$ | $t_b$ range | `max_H_adm_l2_tb` | `max_H0_l2_tb` | `max_H_adm_norm` | `max_H0_norm` | `max_H1_norm` |
|---|---|---|---|---|---|---|---|---|---|---|
| `Eq67_smooth` (Eq. 67) | 128 | `global_bounce` | `1.000` (`128/128`) | $5.938\times 10^{-4}$ | `[82.13, 96.93]` | $2.89\times 10^{-6}$ | $5.60\times 10^{-5}$ | $3.73\times 10^{-7}$ | $1.82\times 10^{-4}$ | $8.45\times 10^{-6}$ |
| `Eq69_marginal` ($t_{\max}=134.8$) | 256 | `global_bounce` | `1.000` (`256/256`) | $1.051\times 10^{-2}$ | `[69.21, 128.07]` | — (`H_l2=3.12e-5`) | — (`M_l2=8.41e-6`) | $2.29\times 10^{-3}$ | $1.54\times 10^{-2}$ | $3.82\times 10^{-3}$ |
| `Eq69_marginal` ($t=135.05$) | 128 | `mixed_phoenix` | `0.984` (`128/128`) | $1.051\times 10^{-2}$ | `[69.21, 128.07]` | $2.72\times 10^{-6}$ | $2.12\times 10^{-5}$ | $8.68\times 10^{-1}$* | $8.81\times 10^{1}$* | $3.68\times 10^{1}$* |
| `Eq68_mixed` (Eq. 68) | 128 | `mixed_phoenix` | `0.523` (`67/128`) | `5.182` | `[53.85, 92.09]` | $1.42\times 10^{-6}$ | $1.87\times 10^{-5}$ | $3.58\times 10^{-6}$ | $5.95\times 10^{-3}$ | $7.05\times 10^{-3}$ |

(*`Eq69_marginal` advances through $t=135.05$ (`N=128, ko=0.1`) and $135.2$ (`N=256, ko=0.025`, `bf=0.992, ne=256/256, Hn=0.774`), where 2 cells turn around at the marginal post-bounce caustic just past `t=134.8`.)

---

## 3. Main Results: Probes A–H and Revision Audit (`revision_checks.csv`)

### 3.1 Probes A, B, C & E: Momentum-Constraint Shear, Sign Asymmetry, and Velocity/Exit Checks

- **Constant momentum-constraint shear (`probe_A_shear.csv`, $k_1=0.095, f_0=-0.003, s_{\rm shear}=0$):** $f_1=0.15$ stops at `crunch_H_limit` (`H_crunch_stop=500`) with `ne=0/256` (`Hn=3.50e-3`); $f_1=0.30, 0.50$ yield `mixed_phoenix` with high constraint spikes (`bf=0.004, 0.094`, `Hn=0.70, 0.99` — flagged, not precision).
- **Long-wavelength $\phi$-gradient momentum shear (`probe_B_grad_phi.csv`, `R6_secondary_audits`):** at $k_1=0.01, f_1=0.15$ ($\Omega_{\rm grad,\phi}=3.6\times 10^{-4}$, $\sigma^2_{\rm mom}/|E_\chi|=2.24$), the run is `mixed_phoenix` (`ne=36/256` at `H_crunch_stop=500`, `62/256` at `5000`, `Hn <= 5.43e-6`). At $k_1=0.01, f_1=0.25$, `H_crunch_stop=500` stops at $t=92.34$ before any patch bounces (`ne=0/256`, `Hn=6.64e-7`), whereas raising `H_crunch_stop=5000` lets `12/256` shear-free points near $\cos(k_1 x)=0$ bounce ($t=119.73$, `Hn=5.73e-6`). Larger $f_1$ values at $k_1=0.01, 0.0316, 0.095, 0.316$ similarly hit `crunch_H_limit` (`H_crunch_stop=500`) with `ne=0` (`Hn=6.6e-7..9.8e-5` at $k_1=0.01, 0.0316$; `0.45, 0.60` at $k_1=0.095$ and `0.40` at $k_1=0.316$ have `Hn=0.99`, flagged).
- **Velocity perturbations (`probe_B_grad_phi.csv`, $k_1=0.0316, f_1=0.05$):** $f_0 \in [0.002, 0.030]$ achieve `global_bounce` through `rel_expand_stop=0.8` (`Hn=1.45e-5..1.34e-3`); $f_0=0.050$ gives `mixed_phoenix` (`bf=0.477, ne=179/256, Hn=1.28e-5`).
- **Shear-sign asymmetry (`probe_A_shear.csv`, `probe_H_post_fix.csv`, `R6_secondary_audits`; $k_1=0.0316, f_0=-0.002, f_1=0.08, f_2=0.001, f_3=0.02$):** $s_{\rm shear}=0$ is `mixed_phoenix` (`bf=0.562, ne=144/256, Hn=2.23e-5`). For $\sigma_r^{\rm bg}\in[0.25, 1.05]$, both signs yield `mixed_phoenix` (`Hn=2.4e-7..1.7e-5`) with growing sign asymmetry (`0.95`: `0.387` vs `0.297`; `1.05`: `0.348` vs `0.164`). At $\sigma_r^{\rm bg} = 1.20$, `sgn=+1` bounces earlier and over a larger fraction (`H_crunch_stop=500`: `ne=75/256, Hn=1.75e-7`; $N=512$: `151/512, Hn=2.61e-8`; `H_crunch_stop=5000`: `107/256, Hn=1.78e-6`), while `sgn=-1` hits `H_crunch_stop=500` with `ne=0` (`t=207.1, Hn=6.71e-6`) but yields `mixed_phoenix` (`ne=48/256, t=243.3, Hn=2.65e-5`) when `H_crunch_stop` is raised to `5000`. At $\sigma_r^{\rm bg}=1.50$, `sgn=+1` still yields bouncing patches at `H_crunch_stop=5000` (`ne=85/256`, vs `0` at `500`), whereas `sgn=-1` remains `ne=0/256` at both `H_crunch_stop=500` and `5000` (`Hn <= 2.46e-5`).
- **Ghost velocity & gradient (`probe_C_ghost.csv`):** all 20/20 rows clean (`Hn <= 2.25e-5`, 0 aborts). Paired with `s_shear=0.25`, `f2=0.002..0.025` gives `mixed_phoenix` (`bf=0.930 -> 0.441`). `pC_flagship_phoenix` (`f1=0.12, s=0.45, f2=0.008, f3=0.03`) hits `crunch_H_limit` (`H_crunch_stop=500`) with `ne=0` (`Hn=1.21e-6`).
- **Alternative post-ekpyrotic exit (`probe_E_alt.csv`, $c_m=1.0, f_m=1.0, r_0=100$):** `sig=0.00` gives `mixed_phoenix` (`bf=0.141, Hn=1.0e-5`); `sig=0.50..1.20` (`Hn=3.4e-6..8.7e-6`) and `f1=0.15..0.50` (`Hn=4.8e-3..2.5e-1`) stop at `crunch_H_limit` (`H_crunch_stop=500`) with `ne=0`.

### 3.2 Probe F2: Matched $k_1/|H_0|$ Scan — `ekpx` ($N_{\rm ekp}\approx 1.54$) vs `xue` ($N_{\rm ekp}=0$), Uniform `eps_ko=0.025`

Fixed $f_1=0.03, r_0=30, N=256, \text{rel\_expand\_stop}=0.8$ (`probe_F_exact_thresholds.csv`; initial $\sigma^2/|E_\chi|=0.0896$ for `ekpx`, $0.0213$ for `xue`; `max_ko_cfl<=1.000`):

| $k_1/|H_0|$ | `ekpx` Outcome (`rel=0.8`) | `ekpx` $g_\phi$ init $\to$ pk (supp.) | `ekpx` $R_3$ supp. | `ekpx` $\mathcal{H}_{\rm norm}$ | `xue` Outcome | `xue` $g_\phi$ supp. | `xue` $R_3$ supp. | `xue` $\mathcal{H}_{\rm norm}$ |
|---|---|---|---|---|---|---|---|---|
| `1.0` | `global_bounce` | `0.0044 -> 0.00034` (**12.6$\times$**) | **118.7$\times$** | $8.8\times 10^{-7}$ | `global_bounce` | 2.4$\times$ | 36.0$\times$ | $5.0\times 10^{-8}$ |
| `1.6` | `global_bounce` | `0.0111 -> 0.00099` (**11.2$\times$**) | **108.0$\times$** | $2.9\times 10^{-6}$ | `global_bounce` | 2.7$\times$ | 17.5$\times$ | $4.1\times 10^{-8}$ |
| `2.4` | `global_bounce` | `0.0251 -> 0.00269` (**9.3$\times$**) | **92.1$\times$** | $8.1\times 10^{-6}$ | `global_bounce` | 2.6$\times$ | 10.1$\times$ | $4.5\times 10^{-8}$ |
| `3.2` | `global_bounce` | `0.0445 -> 0.00578` (**7.7$\times$**) | **75.9$\times$** | $1.7\times 10^{-5}$ | `global_bounce` | 2.5$\times$ | 8.2$\times$ | $1.8\times 10^{-8}$ |
| `4.8` | `global_bounce`* | `0.100 -> 0.0173` (5.8$\times$) | 52.8$\times$ | $2.9\times 10^{-2}$* | `global_bounce` | 3.8$\times$ | 25.3$\times$ | $5.1\times 10^{-9}$ |
| `6.3` | `aborted_dt_min`† | `0.173 -> 0.0336` (5.1$\times$) | 39.8$\times$ | $6.5\times 10^{-1}$† | `global_bounce` | 22.2$\times$ | 9.9$\times$ | $4.8\times 10^{-9}$ |
| `8.5` | `mixed_phoenix`† | `0.314 -> 0.0525` (6.0$\times$) | 32.3$\times$ | $6.1\times 10^{-1}$† | `global_bounce` | 4.5$\times$ | 8.3$\times$ | $5.7\times 10^{-9}$ |
| `9.5` | `global_bounce`* | `0.393 -> 0.0517` (7.6$\times$) | 33.3$\times$ | $6.1\times 10^{-3}$* | `global_bounce` | 4.2$\times$ | 8.9$\times$ | $7.2\times 10^{-9}$ |
| `11.1` | `global_bounce` | `0.536 -> 0.0348` (**15.4$\times$**) | **44.2$\times$** | $2.4\times 10^{-6}$ | `global_bounce` | 5.5$\times$ | 6.9$\times$ | $9.2\times 10^{-9}$ |
| `15.8` | `global_bounce` | `1.086 -> 0.0109` (**99.3$\times$**) | **439.9$\times$** | $2.8\times 10^{-8}$ | `global_bounce` | 4.3$\times$ | 3.9$\times$ | $2.4\times 10^{-8}$ |
| `25.3` | `global_bounce` | `2.785 -> 0.0685` (**40.6$\times$**) | **191.3$\times$** | $5.2\times 10^{-8}$ | `global_bounce` | 6.7$\times$ | 6.6$\times$ | $6.2\times 10^{-8}$ |
| `38.0` | `global_bounce` | `6.282 -> 0.0652` (**96.3$\times$**) | **286.7$\times$** | $3.7\times 10^{-8}$ | `global_bounce` | 10.8$\times$ | 15.4$\times$ | $9.4\times 10^{-8}$ |
| `44.0` | `global_bounce` | `8.423 -> 0.0853` (**98.7$\times$**) | **228.6$\times$** | $1.8\times 10^{-7}$ | `global_bounce` | 26.1$\times$ | 66.0$\times$ | $1.8\times 10^{-7}$ |
| `50.6` | `global_bounce` | `11.14 -> 0.0032` (**3502.5$\times$**) | **745.2$\times$** | $8.1\times 10^{-5}$ | `global_bounce`* | 12392$\times$ | 211.5$\times$ | $1.3\times 10^{-1}$* |
| `53.8` | `aborted_dt_min`† | `12.59 -> 0.0438` (287.6$\times$) | 606.9$\times$ | $7.3\times 10^{-1}$† | `global_collapse` | — | — | $2.1\times 10^{-2}$ |
| `63.3` | `global_collapse` | `17.43 ->` collapse | — | $1.5\times 10^{-2}$ | `global_collapse` | — | — | $3.1\times 10^{-7}$ |

(*Elevated post-bounce constraint residual; improves with resolution in `probe_H_post_fix.csv`: `xue 50.6` drops `0.125 -> 7.37e-3` at $N=512$; `gap 8.5` flips to `global_bounce` with `Hn 0.610 -> 0.403 -> 0.133` at $N=512, 1024$. †Post-bounce `alpha -> 1e-8..1e-9` focusing spike at `x=0` [`6.3`] or `x=L/2` [`53.8`/`k1=1.70`] after **100% of worldlines already bounced** [`ne = N`].)

### 3.3 High-Resolution Convergence & Stop-Stability of Intermediate and High-$k_1$ Bands (`probe_H_post_fix.csv`, `R6_secondary_audits`)

| Case | $N=256$ (`outcome, bf, ne/N, Hn, H0n`) | $N=512$ (`outcome, bf, ne/N, Hn, H0n`) | $N=1024$ (`outcome, bf, ne/N, Hn, H0n`) |
|---|---|---|---|
| `k/H0=3.2` | `global_bounce, 1.000, 1.65e-5, 5.63e-4` | `global_bounce, 1.000, 1.18e-6, 4.58e-4` (`cd=0.01: 1.03e-6, 3.78e-5`) | `global_bounce, 1.000, 1.58e-7, 1.58e-4` |
| `k/H0=4.8` | `global_bounce, 1.000, 2.93e-2, 2.90e-1` | `global_bounce, 1.000, 5.45e-3, 1.94e-2` | `global_bounce, 1.000, 5.22e-2, 4.71e-3` |
| `k/H0=6.3` | `aborted_dt_min, 1.000, 256/256, 6.50e-1, 2.07e8` | `aborted_dt_min, 0.996, 512/512, 6.89e-1, 1.47e8` | `aborted_dt_min, 0.998, 1024/1024, 7.22e-1, 1.63e8` |
| `k/H0=8.5` | `mixed_phoenix, 0.984, 256/256, 6.10e-1, 8.22e2` | `global_bounce, 1.000, 512/512, 4.03e-1, 2.48` | `global_bounce, 1.000, 1024/1024, 1.33e-1, 6.75e-1` |
| `k1=1.20` | `global_bounce, 1.000, 3.65e-8, 8.19e-5` | `global_bounce, 1.000, 8.99e-9, 5.08e-6` (`ko=0.1,0.2: 3.03e-9`) | `global_bounce, 1.000, 1.34e-8, 2.24e-6` |
| `k1=1.50` | `global_bounce, 1.000, 3.82e-8, 3.56e-4` | `global_bounce, 1.000, 2.18e-8, 2.65e-5` | `global_bounce, 1.000, 1.78e-8, 2.12e-5` |
| `k1=1.60` | `global_bounce, 1.000, 7.48e-5, 5.90e-2` | `global_bounce, 1.000, 3.07e-6, 7.66e-3` | — |
| `k1=1.65` | `global_bounce, 1.000, 4.25e-2, 2.77` | `global_bounce, 1.000, 9.22e-3, 1.86` | — |
| `k1=1.70` | `aborted_dt_min, 1.000, 256/256, 7.32e-1, 4.50e8` | `aborted_dt_min, 1.000, 512/512, 6.51e-1, 1.52e8` | — |
| `k1=1.75` | `aborted_dt_min, 1.000, 256/256, 6.92e-1, 1.76e8` | `global_bounce, 1.000, 512/512, 1.14e-1, 5.46` | — |
| `k1=1.80` | `global_bounce, 1.000, 1.09e-4, 3.22e-1` | `global_bounce, 1.000, 3.54e-6, 1.17e-2` | — |
| `k1=1.85` | `global_bounce, 1.000, 4.41e-7, 8.17e-3` | `global_bounce, 1.000, 2.56e-8, 1.42e-3` | — |
| `k1=1.90` | `global_bounce, 1.000, 2.07e-7, 6.61e-3` | `global_bounce, 1.000, 2.35e-8, 5.61e-4` | `global_bounce, 1.000, 2.93e-8, 2.73e-4` |
| `k1=1.95` | `mixed_phoenix, 0.676, 173/256, 1.46e-1, 5.34e1` | `mixed_phoenix, 0.908, 465/512, 2.42e-1, 2.85e2` | — |
| `k1=2.00` | `global_collapse, 0.000, 0/256, 1.52e-2, 5.90` | `global_collapse, 0.000, 0/512, 8.99e-3, 3.35` | `global_collapse, 0.000, 0/1024, 2.85e-3, 1.09` |
| `k1=2.05` | `global_collapse, 0.000, 0/256, 7.46e-3, 7.55` | `global_collapse, 0.000, 0/512, 4.93e-3, 4.80` | — |
| `xue 50.6` | `global_bounce, 1.000, 1.25e-1, 3.34` | `global_bounce, 1.000, 7.37e-3, 1.38e-1` | — |
| `xue 53.8` | `global_collapse, 0.000, 2.14e-2, 1.52e2` | `global_collapse, 0.000, 2.61e-2, 1.69e2` | — |
| `xue 63.3` | `global_collapse, 0.000, 3.10e-7, 5.41e-5` | `global_collapse, 0.000, 1.66e-8, 1.72e-6` | — |

In `R6_secondary_audits` ($N=256, 512$, `eps_ko=0.025`), the `C8` upper cutoff bracket is verified stable across `rel_expand_stop in {0.4, 0.8, 1.5}` and `H_crunch_stop in {500, 5000, 50000}`: `k1=1.90` remains `global_bounce` (`ne=N, nt=0`; $N=512$: `Hn=6.86e-9` at `rel=0.4`, `3.69e-7` at `rel=1.5`), `k1=1.95` remains `mixed_phoenix` (`ne=173..177/256, 465..467/512`), and `k1=2.00` remains `global_collapse` (`ne=0/N`; $N=512$: $t=242.2\text{--}247.8$).

### 3.4 Revision Audit of `F1` Shear (`k1=0.80, f1=0.03`) and `F3` Ghost Gradient (`k1=0.0316`) (`revision_checks.csv`)

#### 3.4.1 `F3` Ghost-Gradient Stop-Length & `H_crunch_stop` Sensitivity (`R1_f3_stop_sens`, `R2_f3_large_sens`)

The exact initial-data momentum-constraint identity $\max_x \sigma^2/|E_\chi| = \Lambda_\lambda f_3^2$ ($\Lambda_\lambda = 1.58$) holds to $\le 2.2\times 10^{-16}$. However, both the previously claimed all-ever-bounced bracket $[0.520056, 0.520117]$ and the quantitative $F_{\rm loc}(f_3)$ fraction comparison are **withdrawn** because they depend on `rel_expand_stop` and `H_crunch_stop`:

| $f_3$ ($s_i$) | $N$ | `rel_stop` | `H_lim` | `stop_reason` | $t_{\rm end}$ | `nb/N` | `ne/N` | `nt` | $t_b$ range | $\mathcal{H}_{\rm norm}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `0.522` (`0.431`) | 512 | `1.5` | `500` | `mixed_expand_done` | `240.77` | `0.975` | `0.975` (`499/512`) | `0` | `[113.6, 240.6]` | $6.76\times 10^{-6}$ |
| `0.522` (`0.431`) | 512 / 1024 | `1.7` | `500` | `mixed_expand_done` | `262.72 / 262.70` | `0.996` | **`1.000`** (`N/N`) | `2 / 4` | `[113.2, 242.6]` | $2.83\times 10^{-4}$ |
| `0.530` (`0.444`) | 512 / 1024 | `1.7` | `500` | `mixed_expand_done` | `262.31 / 262.30` | `0.996` | **`1.000`** (`N/N`) | `2 / 4` | `[113.3, 250.2]` | $2.85 / 2.78\times 10^{-4}$ |
| `0.540` (`0.461`) | 512 / 1024 | `1.9` | `500` | `mixed_expand_done` | `262.82 / 262.81` | `0.977` | **`1.000`** (`N/N`) | `12 / 24` | `[112.9, 260.1]` | $3.07 / 2.87\times 10^{-4}$ |
| `0.545` (`0.469`) | 512 | `10.0` | `500` | `crunch_H_limit`* | `267.16` (`ko=0.025: 267.01`) | `0.953` | **`1.000`** (`512/512`) | `36` | `[112.8, 265.2]` | $9.98\times 10^{-1}$* |
| `0.550` (`0.478`) | 512 | `10.0` | `500` | `crunch_H_limit`* | `266.92` (`ko=0.025: 266.81`) | `0.928` | `0.971` (`497/512`) | `34` | `[113.1, 266.8]` | $9.98\times 10^{-1}$* |
| `1.00` (`1.580`) | 256 | `0.8` | `500` | `mixed_expand_done` | `204.08` | `0.602` | `0.602` (`154/256`) | `0` | `[103.2, 204.1]` | $5.98\times 10^{-5}$ |
| `1.00` (`1.580`) | 256 | `1.5` | `500` | `mixed_expand_done` | `224.82` | `0.648` | `0.648` (`166/256`) | `0` | `[103.2, 224.6]` | $1.08\times 10^{-3}$ |
| `1.00` (`1.580`) | 256 / 512 | `10.0` | `500` | `crunch_H_limit`* | `245.26 / 248.60` | `0.555 / 0.547` | `0.703 / 0.707` | `44 / 96` | `[103.2, 248.3]` | $0.533 / 0.942$* |
| `1.25` (`2.469`) | 256 | `0.8 / 10 / 10` | `500 / 500 / 2000` | `mix / cr / cr` | `192.1 / 216.4 / 235.8` | `0.469 / 0.508 / 0.375` | `0.469 / 0.508 / 0.539` | `0 / 0 / 52` | `[97.1, 231.1]` | $1.6\text{e-}4 / 5.5\text{e-}3 / 0.48$ |
| `1.50` (`3.555`) | 256 / 512 | `10.0` | `500` | `crunch_H_limit` | `181.98 / 181.98` | `0.414 / 0.410` | `0.414 / 0.410` | `0 / 0` | `[90.6, 180.1]` | $3.68\text{e-}4 / 2.16\text{e-}5$ |
| `1.50` (`3.555`) | 256 / 512 | `10.0` | `2000` | `crunch_H_limit` | `217.23 / 217.22` | `0.375 / 0.367` | `0.477 / 0.477` | `26 / 56` | `[90.6, 215.5]` | $4.53\text{e-}2 / 4.22\text{e-}3$ |
| `1.50` (`3.555`) | 256 | `10.0` | `10000` | `mixed_expand_done` | `218.32` | `0.383` | `0.484` (`124/256`) | `26` | `[90.6, 218.2]` | $4.87\times 10^{-2}$ |
| `2.00` (`6.320`) | 256 | `0.8 / 10 / 10` | `500 / 2000 / 10000` | `cr / cr / mix` | `143.2 / 170.0 / 183.8` | `0.312 / 0.398 / 0.336` | `0.312 / 0.398 / 0.430` | `0 / 0 / 24` | `[78.5, 182.8]` | $2.2\text{e-}4 / 2.4\text{e-}3 / 1.2\text{e-}2$ |
| `2.50` (`9.875`) | 256 | `0.8 / 10 / 10` | `500 / 2000 / 10000` | `cr / cr / mix` | `113.9 / 135.6 / 152.7` | `0.227 / 0.297 / 0.305` | `0.227 / 0.336 / 0.406` | `0 / 10 / 26` | `[68.1, 152.6]` | $1.0\text{e-}4 / 8.6\text{e-}4 / 6.3\text{e-}3$ |
| `4.00` (`25.28`) | 256 / 512 | `0.8` | `500` | `crunch_H_limit` | `59.02 / 58.96` | `0.094 / 0.094` | `0.094 / 0.094` | `0 / 0` | `[51.9, 58.9]` | $3.04\text{e-}5 / 1.82\text{e-}6$ |
| `4.00` (`25.28`) | 256 / 512 | `10.0` | `2000` | `crunch_H_limit` | `72.96 / 72.96` | `0.133 / 0.137` | `0.133 / 0.137` | `0 / 0` | `[51.9, 70.3]` | $1.23\text{e-}3 / 5.06\text{e-}2$ |

(*Post-bounce turnaround caustic formed by the early-bouncing patches near $\cos(k_1 x) \approx 0$ after expanding into the post-bounce $V<0$ regime; terminates constant-harmonic-time slicing at $t \approx 245\text{--}267$ before delayed high-shear patches finish contracting. For reference, the naive initial-slice values $F_{\rm loc}(f_3)$ are `0.586, 0.439, 0.356, 0.260, 0.206, 0.127` at $f_3 = 1.00, 1.25, 1.50, 2.00, 2.50, 4.00$, all exceeded as the run is extended.)

#### 3.4.2 `F1` Shear Stop-Sensitivity, Turnaround Separation, and Kasner Sign Asymmetry (`R3`–`R5`)

- **Post-bounce turnaround across all $\sigma_r^{\rm bg} \ge 0$ (`R3_F1_stop_turnaround`, $k_1=0.80, f_1=0.03, s_{\rm shear} \ge 0$):**

| $\sigma_r^{\rm bg}$ | $N$ | `rel_stop` | Outcome (`t_end`) | `nb/N` | `ne/N` | `nt` | `first_turn_t` | `first_turn_dN` | $\mathcal{H}_{\rm norm}$ |
|---|---|---|---|---|---|---|---|---|---|
| `0.00` | 256 | `0.8 / 1.5 / 4.0` | `glob / glob / recal` (`233.8 / 250.3 / 347.7`) | `1.00 / 1.00 / 0.00` | `1.000` | `0 / 0 / 256` | `258.98` | `2.042` | $4.8\text{e-}8 / 2.7\text{e-}7 / 0.51$ |
| `0.10` | 256 | `0.8 / 4.0` | `glob / recal` (`238.1 / 400.3`) | `1.00 / 0.00` | `1.000` | `0 / 256` | `256.78` | `1.669` | $2.9\text{e-}8 / 0.84$ |
| `0.20` | 256 | `0.8 / 1.5 / 4.0` | `glob / glob / mix` (`247.2 / 264.6 / 273.0`) | `1.00 / 1.00 / 0.56` | `1.000` | `0 / 117 / 256` | `260.49` | `1.280` | $4.7\text{e-}8 / 8.5\text{e-}7 / 1.00$ |
| `0.30` | 256 | `0.4 / 0.8 / 1.5` | `glob / glob / mix` (`235.7 / 259.5 / 277.1`) | `1.00 / 1.00 / 0.734` | `1.000` | `0 / 41 / 256` | `251.42` | `0.630` | $3.7\text{e-}8 / 1.5\text{e-}7 / 1.56\text{e-}5$ |
| `0.30` | 512 | `0.8 / 1.5` | `glob / mix` (`259.5 / 277.1`) | `1.000 / 0.738` | `1.000` | `81 / 512` | `251.42` | `0.630` | $9.27\text{e-}9 / 9.71\text{e-}7$ |
| `0.30` | 1024 | `1.5` | `mixed_phoenix` (`277.06`) | `0.738` (`756/1024`) | `1.000` | `1024` | `251.40` | `0.629` | $6.12\times 10^{-8}$ |
| `0.40` | 256 | `0.4 / 0.8 / 1.5` | `glob / glob / mix` (`248.5 / 279.3 / 290.2`) | `1.00 / 1.00 / 0.387` | `1.000` | `33 / 194 / 256` | `207.50` | `0.094` | $1.0\text{e-}7 / 1.0\text{e-}6 / 1.8\text{e-}5$ |
| `0.50` | 256 | `0.4 / 0.8 / 1.5` | `glob / glob / mix` (`268.1 / 288.6 / 303.2`) | `1.00 / 1.00 / 0.625` | `1.000` | `152 / 214 / 256` | `187.46` | `0.009` | $1.7\text{e-}7 / 1.2\text{e-}6 / 1.4\text{e-}4$ |
| `0.53` | 256 / 512 | `0.4` | `global_bounce` (`270.68 / 270.65`) | `1.000 / 1.000` | `1.000` | `166 / 332` | `181.14 / 181.19` | `0.001` | $1.87\text{e-}7 / 1.14\text{e-}8$ |
| `0.53` | 256 / 512 | `0.8` | `mixed_phoenix` (`300.77 / 300.76`) | `0.609 / 0.605` | `1.000` | `256 / 512` | `181.14 / 181.19` | `0.001` | $3.91\text{e-}6 / 2.42\text{e-}7$ |

- **First-bounce scaling for `F1 sgn = +1` (`R4_F1_first_bounce_pos`, `eps_ko=0.025` except `sr=1.25` `ko=0.1` check):**
  - `sr = 1.25` (`ko=0.1, H_lim=500`): identical across `rel_expand_stop = 0.4, 0.8, 10.0` (`N=256`: `ne=256/256, nb=138/256, t_end=403.59, t_b in [206.2, 396.9], Hn=1.16e-6`; $N=512$: `ne=512/512, nb=278/512, t_end=403.58, Hn=7.13e-8`).
  - `sr = 1.30..1.75` (`rel=10.0, ko=0.025`): raising `H_crunch_stop` from `500` $\to$ `5000` $\to$ `50000` shifts `ne/256` monotonically: `sr=1.30`: `228 -> 256`; `sr=1.40`: `91 -> 256 -> 256` (`N=512` at `50000`: `512/512, Hn=3.15e-5`); `sr=1.50`: `0 -> 192 -> 256` (`N=512` at `50000`: `512/512, Hn=2.81e-6`); `sr=1.60`: `0 -> 69 -> 220`; `sr=1.75`: `0 -> 0 -> 27`. At `sr=1.80, 2.00`, `ne=0/256` through `H_crunch_stop=50000`, yet `g_phi/|E_chi|` and `|R_3|/(2|E_chi|)` do not freeze out and $\min_x \sigma^2/|E_\chi|$ continues oscillating below `1`, leaving any asymptotic upper threshold for `F1 sgn = +1` **inconclusive**.
- **Ultralocal freeze-out and certified collapse for `F1 sgn = -1` (`R5_F1_neg_ultralocal`, `eps_ko=0.025`):**

| $\sigma_r^{\rm bg}$ (`sgn=-1`) | Check ($t$ or `H_lim`) | $N$ | Outcome (`ne/N`) | $\sigma^2/|E_\chi|$ `[min, max]` | $\max g_\phi/|E_\chi|$ | $\max |R_3|/(2|E_\chi|)$ | $\mathcal{H}_{\rm norm}$ |
|---|---|---|---|---|---|---|---|
| `0.50` | `t=150` | 256 / 512 | pre-bounce | `[0.43069, 0.83352]` | $2.26\times 10^{-3}$ | $1.12\times 10^{-3}$ | $6.17 / 1.53\times 10^{-9}$ |
| `0.65` | `t=250` | 256 / 512 / 1024 | pre-bounce | `[0.59617, 0.98532]` | $1.30\times 10^{-4}$ | $1.38\times 10^{-4}$ | $6.32\text{e-}7 / 1.98\text{e-}8 / 6.24\text{e-}9$ |
| `0.68` | `t=250` | 256 / 512 / 1024 | pre-bounce | `[0.63034, 1.01440]` | $9.88\times 10^{-5}$ | $8.47\times 10^{-5}$ | $4.49\text{e-}7 / 1.42\text{e-}8 / 6.04\text{e-}9$ |
| `0.86` | `H_lim=500` | 256 / 512 | `global_collapse` (`0/N`) | `[0.84463, 1.18132]` | $1.01\text{e-}9 / 3.38\text{e-}10$ | $1.95\text{e-}8 / 5.64\text{e-}9$ | $4.90\text{e-}2 / 9.72\text{e-}3$ |
| `0.90` | `H_lim=500 / 50000` | 512 | `global_collapse` (`0/512`) | `[0.89408, 1.21693]` | $8.74\text{e-}10 / 3.69\text{e-}11$ | $2.02\text{e-}9 / 2.37\text{e-}10$ | $2.32\text{e-}4 / 1.34\text{e-}2$ |
| `0.98` | `t=250` | 256 / 512 / 1024 | pre-bounce | `[0.99459, 1.28682]` | $7.70\times 10^{-6}$ | $5.08\times 10^{-6}$ | $1.08\text{e-}8 / 1.17\text{e-}9 / 5.89\text{e-}9$ |
| **`0.99`** | `t=250 / H_lim=50000` | 256 / 512 | **`global_collapse`** (`0/N`) | **`[1.00730, 1.29543]`** | $7.11\text{e-}6 / 1.97\text{e-}12$ | $5.16\text{e-}6 / 8.51\text{e-}13$ | $1.48\text{e-}9 / 9.82\text{e-}4$ |
| **`1.00`** | `t=250` | 256 / 512 / 1024 | pre-bounce | **`[1.02004, 1.30403]`** | $6.57\times 10^{-6}$ | $5.20\times 10^{-6}$ | $9.21\text{e-}9 / 1.40\text{e-}9 / 6.43\text{e-}9$ |
| **`1.00`** | `H_lim=500 / 50000` | 512 | **`global_collapse`** (`0/512`) | **`[1.02004, 1.30402]`** | $3.81\text{e-}8 / 1.37\text{e-}12$ | $4.58\text{e-}9 / 4.53\text{e-}13$ | $1.88\text{e-}8 / 7.20\text{e-}4$ |
| **`1.05`** | `H_lim=500` | 256 / 512 | **`global_collapse`** (`0/N`) | **`[1.08415, 1.34664]`** | $7.91 / 7.93\times 10^{-8}$ | $3.69 / 3.70\times 10^{-8}$ | $5.46\text{e-}8 / 1.60\text{e-}9$ |

- **`F4` ($k/H_0=15.8, f_1=0.03$):** $\phi_0 = 0.6, 0.8, 1.0$ ($N_{\rm ekp}=1.184, 1.538, 1.902$): `global_bounce` (`rel=0.8`), `gp` supp **73.5$\times$, 99.3$\times$, 186.3$\times$** (`Hn=2.67e-8..2.83e-8`); $\phi_0=1.2, r_0=20$ ($N_{\rm ekp}=2.484$): `mixed_phoenix` (`bf=0.676, ne=256/256, Hn=1.54e-3`). $r_0=10, 20, 30, 60, 100$: all `global_bounce` (`rel=0.8`, `Hn=2.79e-8..3.90e-7`), `gp` supp **1711.1, 128.2, 99.3, 100.7, 120.1$\times$**, `R3` supp **29.8, 141.4, 439.9, 728.4, 717.5$\times$**.
- **`F5` two-mode:** `F5_twomode_pass` yields `mixed_phoenix` (`bf=0.793, ne=256/256, Hn=2.33e-5`); `F5_twomode_shear_mix` yields `global_bounce` (`rel=0.8`, `bf=1.000, s_i=0.6633, gp: 2.08 -> 0.0598, R3: 9.66 -> 0.0961, Hn=4.38e-6`).
- **Expected IC failure (`probe_D_nekp.csv`):** `pD_phi1.2_om0.50` fails at initialization with `ERROR: initial K^2 estimate = -0.000571392 <= 0`. (In `probe_D`, `ekpx` runs at `om>=0.15` have high `Hn=0.28..1.00` and are flagged as unresolved rather than precision.)

### 3.5 Worldline Slice-Definition Sensitivity (`flagship_ekpx_*_wl.csv`, `R6_secondary_audits`)

| Flagship Run | Expand / Turnaround / Never | Slice `s1` (`sig` b_max / n_min) | Slice `s2` (`sig` b_max / n_min) | Slice `pk` (`sig` b_max / n_min) | `pk` $g_\phi$ / $R_3$ (b_max) |
|---|---|---|---|---|---|
| `flagship_ekpx_grad_wl.csv` (`k/H0=25.3, f1=0.03`) | `256 / 0 / 0` | `0.0896` / — | `0.1595` / — | `0.0913` / — | `0.0685` / `0.0255` |
| `flagship_ekpx_phoenix_wl.csv` (`rel=0.8`) | `147 / 0 / 109` | `0.3242` / `0.3342` | `0.3219` / `0.3315` | `0.3210` / `0.3305` | `2.47e-4` / `3.07e-3` |
| `flagship_ekpx_phoenix` (`rel=4.0`, `H_lim=500, 5000`, $t_{\rm end}=187.4$) | `106 / 53 / 97` | `0.3907` / `0.4034` | — | `0.3834` / `0.3952` | (caustic `i=26,230`, `H=-501.0`) |
| `flagship_ekpx_shear_wl.csv` (`k1=0.80, sr=0.85, rel=0.8`) | `101 / 155 / 0` | `1.4916` / — (`t:[0.388,1.032]`) | `1.0410` / — | `1.8158` / — | `0.0590` / `0.6129` |

### 3.6 Independent Synchronous-Gauge ($\alpha=1, \beta^1=0$) Cross-Check & Large-$f_3$ Shift Audit (`sync1d_bounce.cpp`, `sync_crosscheck.csv`)

To cross-check our harmonic-gauge solver with an independent formulation and foliation, we built `sync1d_bounce.cpp` in log-metric variables $(a=\ln g_{11}, b=\ln g_{22}, c=\ln g_{33})$ and mixed extrinsic curvature $(k_1, k_2, k_3)$, substituting the Hamiltonian constraint into the exact 1+1D identity ${}^{(3)}R_{11} = \frac{A}{2}{}^{(3)}R + \frac{b'c'}{4}$ so both evolution and constraint propagation are strictly hyperbolic (characteristic speeds $\pm e^{-a/2}, 0$) from identical York–Lichnerowicz initial data:
- **Bianchi-I (`S1`):** matches `DOP853` and `gh1d_bounce.cpp` to 7 digits (`sr=0.00`: $\tau_b=7.2901, N_{\min}=-1.931589, \mathcal{H}_{\rm norm}=1.77\times 10^{-9}$; `sr=0.50`: $\tau_b=7.2657, N_{\min}=-2.169322, \mathcal{H}_{\rm norm}=7.19\times 10^{-9}$).
- **Physical late turnaround (`S2`):** `F1 sgn=-1` at $\sigma_r^{\rm bg}=0.30, 0.53, 0.65$ gives zero-turnaround `global_bounce` through `rel=1.0, 2.0` ($\mathcal{H}_{\rm norm}=1.55\times 10^{-9}\text{--}2.13\times 10^{-7}$), then turns around at `rel=4.0` (`nt=167, 117, 39` at $\tau=36.9, 135.5, 200.0$), confirming physical negative-potential re-contraction in both gauges.
- **`F1 sgn=-1` sharp first-bounce threshold (`S3`):** `sr=0.650, 0.652, 0.654` give `global_bounce` (`ne=N`, identical at `H_lim=500, 50000`, 3-resolution 4th-order $\mathcal{H}_{\rm norm}=5.97\times 10^{-7}\to 3.08\times 10^{-8}\to 5.08\times 10^{-9}$ and $\mathcal{M}_{1,L^2}=2.03\times 10^{-1}\to 1.38\times 10^{-2}\to 8.35\times 10^{-4}$ at `0.654` for $N=256,512,1024$), while `sr=0.658, 0.660, 0.680` give `mixed_phoenix` (`ne=241/256, 481/512, 963/1024` at `0.658`, identical at `H_lim=500, 50000`, $\mathcal{H}_{L^2}=2.70\times 10^{-4}\to 2.00\times 10^{-5}\to 2.07\times 10^{-6}$ at `H_lim=500`, $\mathcal{H}_{\rm norm}=1.27\text{--}5.30\times 10^{-9}$) via pre-bounce reflection into $\phi>0$ kination; `sr=0.99, 1.00` confirm `global_collapse` (`ne=0/N`, $\mathcal{H}_{\rm norm}=1.14\text{--}1.22\times 10^{-9}$).
- **Synchronous geodesic shell-crossing caustics (`S4`):** whenever $K^1{}_1 > K/3$ (`F1 sgn=+1 sr=0.30` and `f3=0.522, 0.600, 0.750` at $x=0$), synchronous $x$-geodesics focus into a coordinate caustic ($g_{11}\to 0$, $k_1\to+\infty$ at $\tau=7.24\text{--}7.56$, 4th-order $\mathcal{H}_{\rm norm}$ convergence), confirming why neither harmonic nor synchronous slicing alone yields stopping-independent asymptotic thresholds for `f3` or `F1 sgn=+1`.
- **Large-$f_3$ coordinate-fraction growth (`S5`):** in harmonic gauge, even *before* any bounce occurs (`ne=0`), `frac(sig^2/|E_chi| < 1)` grows from $F_{\rm loc}=0.356$ to `0.406` ($t=60$) and `0.477` ($t=180$) at $f_3=1.50$, and from $F_{\rm loc}=0.206$ to `0.258` ($t=40$) and `0.406` ($t=130$) at $f_3=2.50$, directly explaining why Eulerian bouncing fractions exceed $F_{\rm loc}(f_3)$.
- **Upper-$k_1$ cutoff cross-check (`S6_C8_sync`, `H_lim=50000`, $N=256, 512$):** 4D Killing scalar invariants $(\phi,\chi)$ along the symmetry axis $x=0$ agree between harmonic and synchronous solvers to $3.8\times 10^{-7}$ (`k1=0.80`) and $6.9\times 10^{-7}$ (`k1=2.00`). In synchronous proper time, `k1=1.90` ($H_{\min}=-37.93$, $\mathcal{H}_{\rm norm}=6.05\times 10^{-6}\to 3.92\times 10^{-7}$), `1.95` ($H_{\min}=-171.96$, $7.93\times 10^{-6}\to 5.30\times 10^{-7}$), and `2.00` ($H_{\min}=-5167.7$, $1.26\times 10^{-4}\to 1.45\times 10^{-5}$) all achieve clean `global_bounce`, while `2.05` is `mixed_phoenix` (`ne=83/256, 165/512`, $\mathcal{H}_{\rm norm}=5.84\times 10^{-8}\to 7.68\times 10^{-9}$) and `2.10` is `global_collapse` (`ne=0/N`, $1.13\times 10^{-5}\to 1.08\times 10^{-6}$), confirming that harmonic slicing's `k1_crit ~ 1.94` is a conservative lower bound on the true proper-time cutoff `k1 in (2.00, 2.05]`.

---

## 4. Convergence & Bisection Stability (`convergence.csv`)

### 4.1 4-Resolution Convergence (`C1_res_global` & `C2_res_mixed`)

| Suite | $N$ | Outcome (`rel=0.8`) | $f_{\rm bounced}$ | $t_b$ range | $N_{\min}$ | $\max\mathcal{H}_{L^2}$ | $\max\mathcal{M}_{1,L^2}$ | $\max\mathcal{H}_{\rm norm}$ | $\max H^0_{\rm norm}$ | $\max H^1_{\rm norm}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `C1_glob` | `128` | `global_bounce`* | `1.0000` | `[128.458, 168.458]` | `-2.198594` | $6.198\times 10^{-5}$ | $1.507\times 10^{-6}$ | $2.728\times 10^{-6}$ | $6.573\times 10^{-3}$ | $7.542\times 10^{-3}$ |
| `C1_glob` | `256` | `global_bounce`* | `1.0000` | `[128.470, 168.410]` | `-2.198596` | $2.856\times 10^{-6}$ | $6.948\times 10^{-8}$ | $1.531\times 10^{-7}$ | $5.719\times 10^{-4}$ | $4.694\times 10^{-4}$ |
| `C1_glob` | `512` | `global_bounce`* | `1.0000` | `[128.420, 168.227]` | `-2.198596` | $1.683\times 10^{-7}$ | $3.704\times 10^{-9}$ | $9.274\times 10^{-9}$ | $3.726\times 10^{-5}$ | $2.934\times 10^{-5}$ |
| `C1_glob` | `1024` | `global_bounce`* | `1.0000` | `[128.318, 168.200]` | `-2.198596` | $1.393\times 10^{-8}$ | $3.254\times 10^{-10}$ | $5.545\times 10^{-9}$ | $5.767\times 10^{-6}$ | $1.795\times 10^{-6}$ |
| `C2_mix` | `128` | `mixed_phoenix` | `0.5703` | `[84.822, 160.517]` | `-2.401020` | $2.966\times 10^{-4}$ | $3.494\times 10^{-6}$ | $1.192\times 10^{-4}$ | $5.282\times 10^{-2}$ | $7.485\times 10^{-2}$ |
| `C2_mix` | `256` | `mixed_phoenix` | `0.5742` | `[84.822, 163.645]` | `-2.400097` | $1.898\times 10^{-5}$ | $1.876\times 10^{-7}$ | $7.219\times 10^{-6}$ | $1.836\times 10^{-3}$ | $4.720\times 10^{-3}$ |
| `C2_mix` | `512` | `mixed_phoenix` | `0.5723` | `[84.822, 163.645]` | `-2.400097` | $9.934\times 10^{-6}$ | $1.309\times 10^{-8}$ | $5.226\times 10^{-7}$ | $2.949\times 10^{-4}$ | $3.211\times 10^{-4}$ |
| `C2_mix` | `1024` | `mixed_phoenix` | `0.5693` | `[84.512, 162.811]` | `-2.399772` | $9.688\times 10^{-6}$ | $6.543\times 10^{-9}$ | $1.054\times 10^{-7}$ | $4.130\times 10^{-4}$ | $4.735\times 10^{-5}$ |

(*`C1_glob` is `F1` at $\sigma_r^{\rm bg}=0.30, \text{rel\_expand\_stop}=0.8$: as shown in `R3_F1_stop_turnaround`, extending to `rel_expand_stop=1.5` produces 4th-order-convergent post-bounce turnaround with `Hn = 1.56e-5 -> 9.71e-7 -> 6.12e-8` at $N=256, 512, 1024$.)

Convergence orders $p=\log_2(e_N/e_{2N})$ for $(\mathcal{H}_{L^2}, \mathcal{M}_{1,L^2}, H^0_{L^2}, H^1_{L^2}, \mathcal{H}_{\rm norm}, H^0_{\rm norm})$:
- **`C1_glob`:** `128->256`: `4.44, 4.44, 4.13, 4.02, 4.16, 3.52` | `256->512`: `4.08, 4.23, 4.09, 4.01, 4.04, 3.94` | `512->1024`: `3.60, 3.51, 2.47, 3.99, 0.74, 2.69` (hits `c_dyn=0.02` temporal floor).
- **`C2_mix`:** `128->256`: `3.97, 4.22, 4.50, 4.02, 4.05, 4.85` | `256->512`: `0.93, 3.84, 1.11, 3.94, 3.79, 2.64` | `512->1024`: `0.04, 1.00, -0.01, 3.27, 2.31, -0.49` (steep phoenix interface).

### 4.2 Timestep Halving, KO Sensitivity, Domain Doubling & 4-Resolution Upper-$k_1$ Bisection

- **`C3_dt_halving` (`C1`, `c_dyn=0.04..0.005`):** $N_{\min}=-2.198595 \to -2.198596$, $\mathcal{H}_{\rm norm}=1.494\times 10^{-7}..1.577\times 10^{-7}$.
- **`C4_ko` (`eps_ko=0.025, 0.05, 0.1, 0.2`):** `C1` gives identical $N_{\min}=-2.198595$–$-2.198596$ and $\mathcal{H}_{\rm norm}=1.441..1.660\times 10^{-7}$; `C2` gives identical `bf=0.5742`, $N_{\min}=-2.400097$, and $\mathcal{H}_{\rm norm}=7.020..7.486\times 10^{-6}$.
- **`C5_domain_size` (`n_periods=1, N=256` vs `n_periods=2, N=512`):** identical $N_{\min}=-2.198596$, `Hn=1.531e-7` vs `1.530e-7`, `H0n=5.719e-4` vs `5.711e-4`.
- **4-resolution upper-$k_1$ critical bisection (`convergence.csv`; prior `C6_bisect_shear` and `C7_bisect_f3` withdrawn as stop-criterion-dependent):**

| Threshold | $N=128$ | $N=256$ | $N=512$ | $N=1024$ |
|---|---|---|---|---|
| `C8`: $k_1^{\rm crit}$ (`f1=0.03, ko=0.025`; bracket `1.90/1.95/2.00` verified across `rel=0.4..1.5`, `H_lim=500..50000`) | `[1.928516, 1.928711]` | `[1.933594, 1.933789]` | `[1.937305, 1.937500]` | `[1.940234, 1.940430]` |

---

## 5. Scope, Limitations & CSV Audit

1. **Full CSV hygiene (`560` total non-worldline rows across 12 CSV files):** `max_ko_cfl <= 1.000000` on every row; `0` mislabeled aborts; `42` explicitly labeled `aborted_*` rows (`30` intentional pre-bounce `t_max` snapshots in `R5`/`S5`, `9` `aborted_dt_min` in the post-bounce focusing bands `k/H0=6.3` [`5`], `k1=1.70/53.8` [`3`], `k1=1.75 N=256` [`1`], `1` `aborted_max_steps` in `B2 0.98 sgn=+1`, and `2` `aborted_nan_inf` in `F1_0.55_s-1 ko=0.1`, resolved at `ko=0.025`); `1` expected IC failure (`pD_phi1.2_om0.50`).
2. **Harmonic-slicing limitations for asymptotic inhomogeneous thresholds:** In harmonic coordinates, (i) post-bounce turnaround caustics at early-bouncing patches (when $\phi$ re-enters $V<0$ or sub-Hubble waves oscillate $H_{\rm loc}$) can terminate the constant-$t$ foliation before delayed high-shear patches bounce ($f_3 \gtrsim 0.55$, `F1 sgn=-1` for $0.60\text{--}0.85$), and (ii) harmonic singularity avoidance ($t \sim \ln|H|$ in crunching patches) makes `n_ever_bounced` depend on `H_crunch_stop` whenever subcritical pockets coexist with crunching patches ($f_3 \ge 1.25$, `F1 sgn=+1` at $\sigma_r^{\rm bg} \in [1.30, 1.75]$, `probe_A` at $1.20$, `probe_B` at $0.25$). Consequently, asymptotic inhomogeneous shear and ghost-gradient thresholds are reported as inconclusive in harmonic slicing except where ultralocal freeze-out locks $\min_x \sigma^2/|E_\chi| > 1$ (`F1 sgn=-1` at $\sigma_r^{\rm bg} \ge 0.99$) or where `rel_expand_stop`/`H_crunch_stop` invariance is explicitly demonstrated (`C8` upper $k_1$ cutoff, `flagship_ekpx_phoenix` freeze at $t=187.4$).
3. **1+1D planar symmetry:** omits transverse (2D/3D) BKL oscillations, gravitational waves, and spherical BH/apparent-horizon formation.
4. **Classical ghost NEC-violating proxy & finite $N_{\rm ekp}$:** $\chi$ is classically well-posed but quantum-mechanically unstable, $|E_\chi|\propto a^{-6}$ cannot outgrow $a^{-6}$ shear, and baseline runs achieve $N_{\rm ekp}\approx 1.2$–$2.5$ e-folds (short of cosmological $N_{\rm ekp}\gtrsim 60$).

---

## 6. Literature Context

- **`arXiv:1308.3044`** (Xue, Garfinkle, Pretorius, Steinhardt, *PRD* 88, 083509, 2013): 1+1D planar harmonic ghost bounce from $w_\phi=0$ matter contraction; Eqs. (67)–(69) benchmarks. No ekpyrotic phase.
- **`arXiv:2206.08466`** (Corman, East, Ripley, *JCAP* 2022): axisymmetric 2+1D BHs through the $w=0$ ghost bounce; no ekpyrotic phase.
- **`arXiv:2404.00867`** (Ijjas, Steinhardt, Garfinkle, Cook, *JCAP* 2024): tetrad GR slow contraction without a bounce.
- **`arXiv:2409.01939`** (Aurrekoetxea, Clough, Lim, *LRR* 2025, `doi:10.1007/s41114-025-00058-z`): poses continuous ekpyrotic+bounce inhomogeneous GR as open.
- **`arXiv:2512.11885`** (Stingley, *GRG* 2026, `doi:10.1007/s10714-026-03547-w`): homogeneous Einstein–Cartan ekpyrotic bounce; no inhomogeneities.
- **`arXiv:2412.12274`** (Brown, McNamara, Saini, Singh, 2024/2025): homogeneous Bianchi-I/IX LQC ekpyrotic bounce.

---

## 7. Exact Reproduction Commands

From the submission folder:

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
OMP_NUM_THREADS=1 python3 analyze_results.py
```

Data files in the submission folder: `benchmarks.csv`, `probe_A_shear.csv`, `probe_B_grad_phi.csv`, `probe_C_ghost.csv`, `probe_D_nekp.csv`, `probe_E_alt.csv`, `probe_F_exact_thresholds.csv`, `probe_G_followup.csv`, `probe_H_post_fix.csv`, `convergence.csv`, `revision_checks.csv`, `sync_crosscheck.csv`, `flagship_ekpx_grad_wl.csv`, `flagship_ekpx_phoenix_wl.csv`, `flagship_ekpx_shear_wl.csv`, `analysis_summary.json` (plus `gh1d_bounce.cpp`, `sync1d_bounce.cpp`, and the 7 Python scripts above).

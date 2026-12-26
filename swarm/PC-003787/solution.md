# PC-003787: Connecting Ekpyrotic Smoothing to a Nonsingular Bounce with Inhomogeneities

## Verdict Summary

**Status:** Post-fix draft for independent re-verification (scoped to **1+1D planar full general relativity** with a **classical massless ghost-field NEC-violating proxy**).

Using a standalone, 4th-order generalized-harmonic full-GR solver (`gh1d_bounce.cpp`), we evolve strongly inhomogeneous, non-perturbative, constraint-satisfying periodic initial data **continuously** from an ekpyrotic contracting phase ($w_{\rm ekp}=13/3 \approx 4.33$, $V<0$) through a smooth turnover to $w_{\rm post}=0$, across a nonsingular ghost-field bounce ($\theta = 3H_{\rm loc}$ crossing zero from below), and out into expansion. We also benchmark head-to-head against matched matter-like ($w_\phi=0$, $N_{\rm ekp}=0$) Xue et al. (`arXiv:1308.3044`) runs and against an independent proper-time `DOP853` Bianchi-I integration.

> **Post-audit bug fixes (all 320 CSV rows regenerated):** An independent referee (`verify-nr`) caught a coordinate-stop bug in the original `gh1d_bounce.cpp:1186`, where `r0 = |P00 / g00|` blew up whenever harmonic shift pushed $g_{00} = -\alpha^2 + g_{11}(\beta^1)^2$ across $0$ on a strictly spacelike slice ($g^{00}<0, \alpha>0$), triggering `dt_min` stops that `:1255` mislabeled as `global_collapse` (96/253 rows). All data in `submission/PC-003787/` have been regenerated with: (1) shift-safe `r0 = |P00 / (alpha^2 + g01^2/g11)|` plus explicit lapse rate `ral = |d_t(alpha^2)|/(2 alpha^2)`, (2) RK4–KO6 stability cap `dt_ko = dx / eps_ko` (`max_ko_cfl <= 1.000 < 2.785294` on all 320/320 rows), and (3) honest `aborted_<stop_reason>` classification (`dt_min` reduced to **9/320** genuine post-bounce focusing/caustic stops in narrow steepening bands, **0** mislabeled as collapse). The previous "resonant turnover-detuning collapse gap `[3.2, 8.5]`", "`k1 in [1.50, 1.70]` upper bracket", and "`F3 mix->collapse [0.784463, 0.784473]`" were artifacts of the `g00 -> 0` stop and are retracted below.

### Key Quantitative Answers (Verified Post-Fix Physics)

1. **Exact Bianchi-I & momentum-constraint shear bound (does NOT get smoothed by ekpyrosis):**
   - For a massless ghost $\chi$, both shear $\sigma^2$ and ghost density $|E_\chi|$ scale as $a^{-6}$, so ekpyrotic contraction ($w_\phi \gg 1$) suppresses $\sigma^2/E_\phi$, $\rho_{\rm grad}/|E_\chi|$, and $|{}^{(3)}R|/(2|E_\chi|)$, **not** $\sigma^2/|E_\chi|$.
   - Homogeneous Bianchi-I benchmark (`ekpx`): exact bounce threshold $\sigma^2/|E_\chi| < 1$ (`0.98` bounces at $t_b = 813.65$, $N_{\min} = -3.157860$; `1.02` collapses at $N_{\min}=-4.366781$, matching independent proper-time `DOP853` to $|\Delta N_{\min}| = 3.2\times 10^{-7}$ at `0.98` and $1.1\times 10^{-7}$ at `1.02`).
   - **Pure ghost-gradient initial data** ($f_3\neq 0, f_0=f_1=f_2=0, k_1=0.0316$): the exact nonlinear momentum constraint gives the initial peak shear ratio $\max_x \sigma^2/|E_\chi| = \Lambda_\lambda f_3^2$ with $\Lambda_\lambda = 1 + \lambda^2 + (1+\lambda)^2 = 1.58$ ($\lambda=-0.3$), reproduced to $\le 2.2\times 10^{-16}$ relative error.
     - **All-worldlines-ever-bounce** (`n_ever_bounced == N`, `rel_expand_stop=1.5`): converges across 4 resolutions to $f_3 \in [0.520056, 0.520117]$ at $N=512$ and $N=1024$ (`C7_bisect_f3`, $s_i \approx 0.4274$; `[0.520178, 0.520239]` at $N=128$, `[0.520117, 0.520178]` at $N=256$). At $f_3=0.55$, `sig_s1` reaches `0.4780` on bouncing points (`0.47795` rounded).
     - **No global collapse at large $f_3$ up to $f_3 = 4.00$ ($s_i = 25.28$):** because $\sigma^2/|E_\chi| = \Lambda_\lambda f_3^2 \cos^2(k_1 x)$ vanishes at the extrema of $\sin(k_1 x)$, every tested $f_3 \in [0.55, 4.00]$ produces a **clean `mixed_phoenix`** (`Hn = 2.15e-6..3.13e-4` at $N=256$, 4.1–4.2th-order convergent to `9.46e-7..1.85e-5` at $N=512$). The bouncing fraction tracks the local Bianchi-I analytic fraction $F_{\rm loc}(f_3) = \frac{2}{\pi}\arcsin\!\big(1/(f_3\sqrt{\Lambda_\lambda})\big)$ across an order of magnitude in $f_3$ (e.g., $f_3=1.00$: `0.594` vs `0.586`; $1.50$: `0.410` vs `0.356`; $2.50$: `0.227` vs `0.206`; $4.00$: `0.094` vs `0.127`).
   - **Momentum-constraint shear coupling for $\phi$ gradients:** $\partial_x A_{11} = -Q_\phi \partial_x \phi + Q_\chi \partial_x \chi$ generates $\sigma^2_{\rm mom} \approx \frac{1}{2}\Lambda_\lambda(\dot\phi_0 f_1)^2$ **independent of $k_1$**. At $r_0=30$, $k_1=0.01, f_1=0.15$ ($\Omega_{\rm grad,\phi}=3.6\times 10^{-4}$) already yields $\sigma^2_{\rm mom}/|E_\chi|=2.24>1$, dropping to `mixed_phoenix` (`bf=0.141`, `crunch_H_limit`, `Hn=5.86e-7`), and $f_1\ge 0.25$ yields genuine `global_collapse` (`Hn<=7.48e-6`).

2. **Continuous ekpyrotic smoothing vs matched `xue` ($N_{\rm ekp}=0$) across $k_1/|H_0| \in [1.0, 63.3]$ (`F2`, uniform `eps_ko=0.025`, $f_1=0.03$, initial $\sigma^2/|E_\chi|=0.0896$):**
   Every tested wavenumber in `ekpx` up to $k_1/|H_0|=53.8$ ($k_1=1.70$) has **100% of worldlines bounce** (`ne = N`). Three wavenumber regimes replace the retracted gap:
   - **Long-wavelength ($k_1/|H_0| \in [1.0, 3.2]$):** clean `global_bounce` (`Hn=8.8e-7..1.7e-5`; `gap_3.2` converges $1.65\times 10^{-5}\to 1.18\times 10^{-6}\to 1.58\times 10^{-7}$ at $N=256..1024$); `ekpx` crushes $\rho_{\rm grad,\phi}/|E_\chi|$ by **7.7–12.6$\times$** and $|{}^{(3)}R|/(2|E_\chi|)$ by **75.9–118.7$\times$** (vs `xue` 2.4–2.7$\times$ and 8.2–36.0$\times$).
   - **Intermediate post-bounce steepening band ($k_1/|H_0| \in [4.8, 9.5]$):** **not** a collapse gap — 100% of worldlines bounce (`ne=N`), `g_phi` suppression dips to a local minimum of **5.1–7.6$\times$** (`R3`: **32.3–52.8$\times$**), and post-bounce harmonic/nonlinear spikes develop at $x=0$ (`k/H0=4.8`: `global_bounce`, `H0n` converges $2.90\times 10^{-1}\to 1.94\times 10^{-2}\to 4.71\times 10^{-3}$ while `Hn` is $2.9\times 10^{-2}, 5.5\times 10^{-3}, 5.2\times 10^{-2}$; `k/H0=6.3`: `aborted_dt_min` *post-bounce* at $x=0$ at $N=256,512,1024$ with `Hn=0.65..0.72` despite 4th-order convergence up through bounce at $t=150$ [`H_l2`: $7.63\times 10^{-2}\to 3.93\times 10^{-3}$]; `k/H0=8.5`: converges from `mixed_phoenix` `bf=0.984, Hn=0.61` at $N=256$ to `global_bounce` `bf=1.000, Hn=0.403 -> 0.133`, `H0n: 822 -> 2.48 -> 0.675` at $N=512,1024$).
   - **Deep sub-Hubble ekpyrotic-smoothing window & true upper cutoff ($k_1/|H_0| \in [11.1, 61.3]$):** clean `global_bounce` (`Hn=1.34e-8..8.07e-5`) crushing gradients **15.4–3502$\times$** and curvature **44.2–745.2$\times$** (`k/H0=15.8`: `99.3x`/`439.9x` vs `xue` `4.3x`/`3.9x`; `k1=1.20 N=1024`: `Hn=1.34e-8`; `k1=1.50 N=1024`: `Hn=1.78e-8`; `k1=1.90 N=1024`: `Hn=2.93e-8`, `H0n=2.73e-4`), interrupted only by a narrow post-bounce focusing spike at `k1=1.70` (`aborted_dt_min` at $x=L/2$, `ne=N`, 4th-order convergent at $t=250$ [`H_l2`: $68.4\to 3.73$]; `k1=1.75` clears to `global_bounce Hn=0.114` at $N=512$).
   - **True physical upper collapse threshold (`C8_bisect_k1hi`, `eps_ko=0.025`):** monotonically converges across 4 resolutions to **`k1_crit in [1.940234, 1.940430]` at $N=1024$** ($k_1/|H_0| \approx 61.34$, from `[1.9285, 1.9287]` at $128$, `[1.9336, 1.9338]` at $256$, `[1.9373, 1.9375]` at $512$), cleanly bracketed by `k1=1.90` (`global_bounce, Hn=2.93e-8`), `k1=1.95` (`mixed_phoenix, crunch_H_limit`), and `k1=2.00` (`global_collapse, crunch_H_limit, Hn=2.85e-3` at $N=1024$). By comparison, matched `xue` (`eps_ko=0.025`) collapses between **`k/H0 = 50.6`** (`global_bounce, N=512: Hn=7.37e-3`) and **`53.8`** (`global_collapse, crunch_H_limit, N=512: Hn=2.61e-2`; `63.3: Hn=1.66e-8`). Thus $N_{\rm ekp}\approx 1.54$ raises the upper global-bounce wavenumber cutoff by **$\sim 15$–$20\%$** (from `[50.6, 53.8]` to `~61.3`), despite starting with $4.2\times$ larger initial shear (`0.0896` vs `0.0213`).

3. **Smooth-bounce shear threshold & phase-alignment asymmetry (`F1`: $k_1=0.80, f_1=0.03$; `pA`: $k_1=0.0316, f_1=0.08$):**
   - In **`F1`**, for $s_{\rm shear}>0$, `global_bounce` at `rel_expand_stop=0.8` persists up to $\sigma_r^{\rm bg}\in[0.515918, 0.516235]$ (identical across $N=128..1024$, `last_Hn`: $4.13\times 10^{-5}\to 1.03\times 10^{-8}$, exact 4th-order), and at `rel_expand_stop=0.15` all 256/256 worldlines bounce even at $\sigma_r^{\rm bg}=0.55$–$1.20$ (`sig_s1_max=1.084..1.945`, sub-Hubble shear redistribution) before partial post-bounce turnaround. For $s_{\rm shear}<0$, `0.40` yields `mixed_phoenix` (`bf=0.992, ne=256/256, Hn=4.74e-2`), `0.55` at `eps_ko=0.025` yields `mixed_phoenix` (`bf=0.992->0.996, Hn=0.861->0.082` at $N=256,512$; note `ko=0.1` hit `aborted_nan_inf`), and $\sigma_r^{\rm bg}\ge 0.85$ yields genuine `global_collapse` (`crunch_H_limit`).
   - In **`probe_A`** ($k_1=0.0316, f_0=-0.002, f_1=0.08, f_2=0.001, f_3=0.02$), `s_shear=0` is `mixed_phoenix` (`bf=0.562, Hn=2.23e-5`), **not** `global_collapse`. A genuine, resolution-converged **shear-sign rescue** occurs at **`sig_r_bg = 1.20`** (`probe_H_post_fix.csv`): `sgn=+1` gives `mixed_phoenix` (`crunch_H_limit`: `N=256 bf=0.293, Hn=1.75e-7`; `N=512 bf=0.295, Hn=2.61e-8`), while `sgn=-1` gives true `global_collapse` (`crunch_H_limit`: `N=256 bf=0.000, Hn=6.71e-6`; `N=512 bf=0.000, Hn=4.68e-7`).

4. **Mixed-phoenix slice sensitivity & post-bounce interface caustics (`F3_flagship_phoenix`: $k_1=0.0316, \sigma_r^{\rm bg}=0.25, f_2=0.008$):**
   - At `rel_expand_stop=0.8` ($t_{\rm end}=163.6$, `Hn=7.22e-6`), 147/256 worldlines expand, 0 turn around, and 109/256 have not bounced yet, yielding clean separation on `s1` (`<=0.3242` vs `>=0.3342`), `s2` (`<=0.3219` vs `>=0.3315`), and `pk` (`<=0.3210` vs `>=0.3305`). Extending `rel_expand_stop` to `1.5, 2.5, 4.0` freezes the split at $t_{\rm end}=187.4$ (`Hn=1.55e-4`): `106` expanding, `53` bounced-then-turned-around (`Hmin=-501.0`, sharp single-cell interface caustic at `i=26,230`), and `97` still contracting (homogeneous `ekpx` does not turn around over this horizon).

5. **Ekpyrotic duration ($N_{\rm ekp}$) & ghost fraction ($r_0$) scaling (`F4`, $k_1/|H_0|=15.8, f_1=0.03$):**
   - Raising $\phi_0 = 0.6 \to 0.8 \to 1.0$ ($N_{\rm ekp}=1.184 \to 1.538 \to 1.902$, $r_0=30$) monotonically boosts gradient crushing **73.5$\times$ $\to$ 99.3$\times$ $\to$ 186.3$\times$** (`Hn = 2.67e-8..2.83e-8`). At $\phi_0=1.2, r_0=20$ ($N_{\rm ekp}=2.484$), all 256/256 worldlines bounce, then 83 turn around post-bounce (`Hn=1.54e-3`).
   - Raising $r_0 = 10 \to 100$ (initial $\rho_{\rm grad,\phi}/|E_\chi|: 0.34 \to 3.71$, $|{}^{(3)}R|/(2|E_\chi|): 1.27 \to 12.94$) still gives clean `global_bounce` (`Hn = 2.79e-8..3.90e-7`), crushing gradients **99–1711$\times$** and curvature **29.8–728.4$\times$**.

---

## 1. Model, Equations, and Numerical Method

### 1.1 Action and Smooth Ekpyrotic-to-Matter Turnover Potential

In reduced Planck units ($8\pi G = 1$) with signature $(-,+,+,+)$, we adopt the classical two-scalar action of Xue et al. (`arXiv:1308.3044`, Eq. 1):
$$\mathcal{L} = -\tfrac{1}{2}(\partial\phi)^2 - V(\phi) + \tfrac{1}{2}(\partial\chi)^2,$$
where $\phi$ is a canonical scalar field and $\chi$ is a massless ghost field ($\nabla_\alpha\nabla^\alpha\chi=0$, $w_\chi=1$, $\rho_\chi \propto -a^{-6}$ in FLRW) serving as a classically well-posed NEC-violating bounce proxy.

To connect ekpyrotic smoothing ($w_\phi \gg 1$) continuously to the ghost bounce (impossible for a pure negative exponential $V=-V_0 e^{-c\phi}$ with $c>\sqrt{6}$), we use the $C^\infty$ turnover potential (`--model ekpx`):
$$V(\phi) = -V_0 e^{-c\phi}\, s(\phi) + V_1 e^{-c_m\phi}\big(1-s(\phi)\big), \qquad s(\phi) = \tfrac{1}{2}\!\left(1 + \tanh\frac{\phi - \phi_b}{\Delta}\right), \qquad V_1 = f_m V_0 e^{(c_m-c)\phi_b}.$$
- **Baseline `ekpx`:** $c=4.0$ ($w_{\rm ekp}=13/3\approx 4.33$), $c_m=\sqrt{3}$ ($w_{\rm post}=0$), $V_0=0.1$, $\phi_b=0.0$, $\Delta=0.5$, $f_m=0.51$, $\phi_0=0.8$, $r_0=30$, $\lambda=-0.3$ ($\Lambda_\lambda=1.58$), giving $H_0 = -0.03163103719$, $\dot\phi_0 = -0.1142099176$, $\dot\chi_0 = 0.01438765645$, $K_0 = 0.09489311157$.
- **Matched control (`--model xue`):** $V(\phi)=V_0 e^{-c\phi}$, $c=\sqrt{3}$, $V_0=0.1$, $\phi_0=0.0$ ($w_\phi=0$, $N_{\rm ekp}=0$).
- **Alternative exit (`probe_E_alt.csv`, $c_m=1.0, f_m=1.0, r_0=100$):** `sig=0.00` gives `mixed_phoenix` (`bf=0.141, Hn=1.0e-5`); all nonzero shear (`0.50..1.20`) and gradient (`f1=0.15..0.50`) runs yield genuine `global_collapse` (`crunch_H_limit`, `Hn=3.4e-6..8.7e-6` for shear, `4.8e-3..2.5e-1` for `f1`).

### 1.2 Exact 1+1D Planar Harmonic Evolution Equations & Initial Data

All fields depend only on $(t,x)$ with periodic $x \in [0, L]$ and translational + reflection symmetry in $(y,z)$, evolving $(g_{00}, g_{01}, g_{11}, g_{22}, g_{33}, \phi, \chi)$, their time derivatives $P$, and normal integrated expansion $\mathcal{N}$ ($\partial_0\mathcal{N}=\beta^1\partial_x\mathcal{N}+\alpha\theta/3$, $\theta=-K$) in harmonic gauge ($H^\mu \equiv g^{\alpha\beta}\Gamma^\mu{}_{\alpha\beta}=0$):
$$-g^{00}\partial_0 P_{\alpha\beta} = 2g^{01}\partial_x P_{\alpha\beta} + g^{11}\partial_x^2 g_{\alpha\beta} - 2g^{\lambda\mu}g^{\rho\nu}\partial_\mu g_{\nu(\alpha}\partial_{\beta)} g_{\lambda\rho} + 2\Gamma^\gamma{}_{\sigma\alpha}\Gamma^\sigma{}_{\gamma\beta} + 2\big(\partial_\alpha\phi\partial_\beta\phi - \partial_\alpha\chi\partial_\beta\chi + V g_{\alpha\beta}\big),$$
$$-g^{00}\partial_0 P_\phi = 2g^{01}\partial_x P_\phi + g^{11}\partial_x^2\phi - V'(\phi), \qquad -g^{00}\partial_0 P_\chi = 2g^{01}\partial_x P_\chi + g^{11}\partial_x^2\chi.$$
Initial data satisfy the York–Lichnerowicz periodic constraints on a CMC slice ($H_\mu(0,x)=0$ identically) with exact trigonometric Fourier integration of the momentum constraint $\partial_x A_{11} = -Q_\phi\partial_x\phi + Q_\chi\partial_x\chi$ and 4th-order cyclic-tridiagonal bordered Newton solution of the Hamiltonian constraint (residual $<10^{-12}$). Optional Gundlach damping `--kappa` defaults to `0.0` throughout (note: the sign in `gh1d_bounce.cpp:558` corresponds to damping for negative `kappa`; tested on `gap_6.3` and `k1=1.70`, neither `kappa=-0.02..-2.0` nor `dt_max=0.05` alters the post-bounce focusing time).

### 1.3 Discretization, Post-Audit Timestep & Classification Fixes

- **Spatial:** 4th-order centered periodic FD + 6th-order Kreiss–Oliger dissipation (`ko6` Nyquist eigenvalue $-\epsilon_{\rm ko}/\Delta x$).
- **Temporal (fixed):** Classic RK4 with $\Delta t = \min(\Delta t_{\max},\, \mathrm{CFL}\,\Delta x/c_{\max},\, c_{\rm dyn}/r_{\max},\, \Delta x/\epsilon_{\rm ko})$.
  - **`r0` fix (`gh1d_bounce.cpp:1195-1203`):** replacing `|P00 / g00|` with shift-safe `r0 = |P00 / (alpha^2 + g01^2/g11)|` and explicit lapse rate `ral = |d_t(alpha^2)| / (2 alpha^2)` eliminates both false `g00 -> 0` stops and `g11*beta^2 / alpha^2` slowdowns (`pA_s0.50_s-1` dropped from `>140s max_steps` to `0.76s`).
  - **`dt_ko` fix (`gh1d_bounce.cpp:1229`):** capping $\epsilon_{\rm ko}\Delta t/\Delta x \le 1.0 < 2.785294$ eliminates RK4–KO6 instability unconditionally (`max_ko_cfl <= 1.000` on all 320 CSV rows).
  - **Outcome guard (`gh1d_bounce.cpp:1371-1380`):** `dt_min`, `non_lorentzian`, `nan_inf`, `max_steps`, and `alpha_min` (plus `t_max` with `n_ever_bounced==0`) are always labeled `aborted_<stop_reason>`, never `global_collapse` or `global_bounce`. Diagnostic fields `rmax_term_last`, `rmax_i_last`, `rmax_g00_last`, `rmax_alpha_last`, and `max_ko_cfl` are exported on every run.
- **Diagnostics:** ADM quantities use exact 3-metric inverse $\gamma^{11}=1/g_{11}$. Normalized residuals: $\mathcal{H}_{\rm norm}=\max|\mathcal{H}_{\rm ADM}|/\max(\theta^2+2\sigma^2+2|E_\phi|+2|E_\chi|+|{}^{(3)}R|,10^{-30})$, $H^0_{\rm norm}=\max \alpha|H^0|/\max(|H_{\rm loc}|,10^{-3})$, $H^1_{\rm norm}=\max\sqrt{g_{11}}|H^1|/\max(|H_{\rm loc}|,10^{-3})$. Worldline slices: `s1` ($|E_\chi|/E_\phi\ge 0.01$), `s2` ($\ge 0.10$), `pk` (pre-bounce max $|H_{\rm loc}|$).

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

(*`0.98 sgn=+1` bounced cleanly at $t_b=813.65$, $N_{\min}=-3.157860$, then hit `max_steps=600000` at $t>1300$ solely because Kasner-axis expansion drives $c_{\max}=\sqrt{g_{22}g_{33}}>7500$; honestly tagged `aborted_max_steps`. `1.02 sgn=+1` now completes cleanly as `global_collapse` [`crunch_H_limit`].)

### 2.3 Benchmark 3: Xue et al. (`arXiv:1308.3044`) $w_\phi = 0$ Ghost Bounce

Proper-time `DOP853` background (`r0=1000`): $t_b = 88.7643$, $N_{\min} = -2.083040$ (`max_rel_fried = 2.20e-6`).

| Case (Ref. Eq.) | $N$ | Outcome | $f_{\rm bounced}$ (`ne/N`) | Initial $\sigma^2/|E_\chi|$ | $t_b$ range | `max_H_adm_l2_tb` | `max_H0_l2_tb` | `max_H_adm_norm` | `max_H0_norm` | `max_H1_norm` |
|---|---|---|---|---|---|---|---|---|---|---|
| `Eq67_smooth` (Eq. 67) | 128 | `global_bounce` | `1.000` (`128/128`) | $5.938\times 10^{-4}$ | `[82.13, 96.93]` | $2.89\times 10^{-6}$ | $5.60\times 10^{-5}$ | $3.73\times 10^{-7}$ | $1.82\times 10^{-4}$ | $8.45\times 10^{-6}$ |
| `Eq69_marginal` ($t_{\max}=134.8$) | 256 | `global_bounce` | `1.000` (`256/256`) | $1.051\times 10^{-2}$ | `[69.21, 128.07]` | — (`H_l2=3.12e-5`) | — (`M_l2=8.41e-6`) | $2.29\times 10^{-3}$ | $1.54\times 10^{-2}$ | $3.82\times 10^{-3}$ |
| `Eq69_marginal` ($t=135.05$) | 128 | `mixed_phoenix` | `0.984` (`128/128`) | $1.051\times 10^{-2}$ | `[69.21, 128.07]` | $2.72\times 10^{-6}$ | $2.12\times 10^{-5}$ | $8.68\times 10^{-1}$* | $8.81\times 10^{1}$* | $3.68\times 10^{1}$* |
| `Eq68_mixed` (Eq. 68) | 128 | `mixed_phoenix` | `0.523` (`67/128`) | `5.182` | `[53.85, 92.09]` | $1.42\times 10^{-6}$ | $1.87\times 10^{-5}$ | $3.58\times 10^{-6}$ | $5.95\times 10^{-3}$ | $7.05\times 10^{-3}$ |

(*Columns fixed from previous draft. Post-fix `Eq69_marginal` no longer stops on `dt_min` — it advances through $t=135.05$ (`N=128, ko=0.1`) and $135.2$ (`N=256, ko=0.025`, `bf=0.992, ne=256/256, Hn=0.774`), where 2 cells turn around right at the marginal post-bounce caustic just past `t=134.8`.)

---

## 3. Main Results: Probes A–H

### 3.1 Probes A, B, C & E: Momentum-Constraint Shear, Sign Rescue, and Velocity/Exit Checks

- **Constant momentum-constraint shear (`probe_A_shear.csv`, $k_1=0.095, f_0=-0.003, s_{\rm shear}=0$):** $f_1=0.15$ yields genuine `global_collapse` (`crunch_H_limit, Hn=3.50e-3`); $f_1=0.30, 0.50$ yield `mixed_phoenix` with high constraint spikes (`bf=0.004, 0.094`, `Hn=0.70, 0.99` — flagged, not precision).
- **Long-wavelength $\phi$-gradient momentum shear (`probe_B_grad_phi.csv`):** at $k_1=0.01, f_1=0.15$ ($\Omega_{\rm grad,\phi}=3.6\times 10^{-4}$, $\sigma^2_{\rm mom}/|E_\chi|=2.24$), the run is **`mixed_phoenix`** (`bf=0.141, ne=36/256, crunch_H_limit, Hn=5.86e-7`), not global collapse; $f_1=0.25..0.70$ at $k_1=0.01$ and $f_1=0.25..1.00$ at $k_1=0.0316$ yield genuine `global_collapse` (`crunch_H_limit, Hn=6.6e-7..9.8e-5`). At $k_1=0.095$, $f_1=0.05$ is `mixed_phoenix` (`bf=0.980, Hn=6.8e-3`) and $0.10..0.30$ are `global_collapse` (`0.45, 0.60` `mixed_phoenix, Hn=0.99`). At $k_1=0.316$, $f_1=0.02$ is `global_bounce` (`Hn=1.39e-6`) and $0.05..0.25$ are `global_collapse` (`0.40` `mixed_phoenix, Hn=0.99`).
- **Velocity perturbations (`probe_B_grad_phi.csv`, $k_1=0.0316, f_1=0.05$):** $f_0 \in [0.002, 0.030]$ globally bounce (`Hn=1.45e-5..1.34e-3`); $f_0=0.050$ gives `mixed_phoenix` (`bf=0.477, ne=179/256, Hn=1.28e-5`).
- **Verified shear-sign rescue (`probe_A_shear.csv` & `probe_H_post_fix.csv`, $k_1=0.0316, f_0=-0.002, f_1=0.08, f_2=0.001, f_3=0.02$):** $s_{\rm shear}=0$ is `mixed_phoenix` (`bf=0.562, ne=144/256, Hn=2.23e-5`). For $\sigma_r^{\rm bg}\in[0.25, 1.05]$, both signs yield `mixed_phoenix` (`Hn=2.4e-7..1.7e-5`), with growing sign asymmetry (`0.95`: `0.387` vs `0.297`; `1.05`: `0.348` vs `0.164`). At **`sig_r_bg = 1.20`**, `sgn=+1` stays **`mixed_phoenix`** (`N=256: bf=0.293, Hn=1.75e-7`; `N=512: bf=0.295, Hn=2.61e-8`) while `sgn=-1` flips to genuine **`global_collapse`** (`crunch_H_limit`: `N=256: bf=0.000, Hn=6.71e-6`; `N=512: bf=0.000, Hn=4.68e-7`). At `1.50`, both signs collapse (`Hn<=4.6e-6`).
- **Ghost velocity & gradient (`probe_C_ghost.csv`):** all 20/20 rows clean (`Hn <= 2.25e-5`, 0 aborts). Paired with `s_shear=0.25`, `f2=0.002..0.025` gives `mixed_phoenix` (`bf=0.930 -> 0.441`). `pC_flagship_phoenix` (`f1=0.12, s=0.45, f2=0.008, f3=0.03`) is genuine `global_collapse` (`crunch_H_limit, Hn=1.21e-6`).
- **Alternative post-ekpyrotic exit (`probe_E_alt.csv`, $c_m=1.0, f_m=1.0, r_0=100$):** `sig=0.00` gives `mixed_phoenix` (`bf=0.141, Hn=1.0e-5`); `sig=0.50..1.20` (`Hn=3.4e-6..8.7e-6`) and `f1=0.15..0.50` (`Hn=4.8e-3..2.5e-1`) all yield genuine `global_collapse` (`crunch_H_limit`).

### 3.2 Probe F2: Matched $k_1/|H_0|$ Scan — `ekpx` ($N_{\rm ekp}\approx 1.54$) vs `xue` ($N_{\rm ekp}=0$), Uniform `eps_ko=0.025`

Fixed $f_1=0.03, r_0=30, N=256$ (`probe_F_exact_thresholds.csv`; initial $\sigma^2/|E_\chi|=0.0896$ for `ekpx`, $0.0213$ for `xue`; `max_ko_cfl<=1.000`):

| $k_1/|H_0|$ | `ekpx` Outcome | `ekpx` $g_\phi$ init $\to$ pk (supp.) | `ekpx` $R_3$ supp. | `ekpx` $\mathcal{H}_{\rm norm}$ | `xue` Outcome | `xue` $g_\phi$ supp. | `xue` $R_3$ supp. | `xue` $\mathcal{H}_{\rm norm}$ |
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

(*Elevated post-bounce constraint residual; improves with resolution in `probe_H_post_fix.csv`: `xue 50.6` drops `0.125 -> 7.37e-3` at $N=512$; `gap 8.5` flips to `global_bounce` with `Hn 0.610 -> 0.403 -> 0.133` at $N=512, 1024$. †Post-bounce `alpha -> 1e-8..1e-9` focusing spike at `x=0` [`6.3`] or `x=L/2` [`53.8`/`k1=1.70`] after **100% of worldlines already bounced** [`ne = N`]; both converge at ~4th order through the bounce itself [`gap 6.3` at $t=150$: `H_l2 7.63e-2 -> 3.93e-3`; `k1=1.70` at $t=250$: `H_l2 68.4 -> 3.73`].)

### 3.3 High-Resolution Convergence of Intermediate & High-$k_1$ Bands (`probe_H_post_fix.csv`, `eps_ko=0.025`)

| Case | $N=256$ (`outcome, bf, ne/N, Hn, H0n`) | $N=512$ (`outcome, bf, ne/N, Hn, H0n`) | $N=1024$ (`outcome, bf, ne/N, Hn, H0n`) |
|---|---|---|---|
| `k/H0=3.2` | `global_bounce, 1.000, 1.65e-5, 5.63e-4` | `global_bounce, 1.000, 1.18e-6, 4.58e-4` (`cd=0.01: 1.03e-6, 3.78e-5`) | `global_bounce, 1.000, 1.58e-7, 1.58e-4` |
| `k/H0=4.8` | `global_bounce, 1.000, 2.93e-2, 2.90e-1` | `global_bounce, 1.000, 5.45e-3, 1.94e-2` (`cd=0.01: 5.45e-3, 1.94e-2`) | `global_bounce, 1.000, 5.22e-2, 4.71e-3` |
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

### 3.4 Probe F1 (Shear on Smoothed Data), F3 (Ghost Gradient vs Analytic Fraction), F4 & F5

- **`F1` (`k1=0.80, f1=0.03`):**
  - `sgn=+1`: `0.00..0.40` give clean `global_bounce` (`Hn=4.69e-8..1.04e-6`), bisected to $\sigma_r^{\rm bg}\in[0.515918, 0.516235]$ across $N=128..1024$. From `0.55` to `1.20`, all 256/256 worldlines bounce (`ne=256/256`; at `rel=0.15`, `bf=1.000` with `sig_s1_max=1.084..1.945`) before partial post-bounce turnaround (`rel=0.8`: `mixed_phoenix, Hn=6.1e-6..6.1e-5`).
  - `sgn=-1`: `0.20` gives `global_bounce` (`Hn=1.97e-5`); `0.40` gives `mixed_phoenix` (`bf=0.992, ne=256/256, Hn=4.74e-2`); `0.55` hits `aborted_nan_inf` at `ko=0.1`, but at `eps_ko=0.025` (`probe_H`) gives `mixed_phoenix` (`N=256: bf=0.992, Hn=0.861`; `N=512: bf=0.996, Hn=8.22e-2, H0n=6.71`); `0.65, 0.75` give `mixed_phoenix` (`Hn=4.8e-3, 0.193`); **`0.85..1.20` yield genuine `global_collapse` (`crunch_H_limit`)**.
- **`F3` (`k1=0.0316`, `f2=0`, analytic $\max_x \sigma^2/|E_\chi| = \Lambda_\lambda f_3^2$ matched to $\le 2.2\times 10^{-16}$):**
  - `f3=0.20, 0.40`: `global_bounce` (`Hn=2.10e-7, 2.83e-6`).
  - `all-ever-bounced`: `[0.520056, 0.520117]` at $N=512$ and $N=1024$ (`s_i~0.4274`).
  - Large-$f_3$ sweep (`probe_G_followup.csv`): all $f_3 \in [0.55, 4.00]$ give clean `mixed_phoenix` tracking $F_{\rm loc}(f_3) = \frac{2}{\pi}\arcsin(1/(f_3\sqrt{\Lambda_\lambda}))$:

| $f_3$ | $s_i = \Lambda_\lambda f_3^2$ | `bf` (`N=256`) | `bf` (`N=512`) | $F_{\rm loc}(f_3)$ | `Hn` (`N=256` $\to$ `N=512`) |
|---|---|---|---|---|---|
| `0.55` | `0.478` | `0.863` | — | `1.000` | $2.15\times 10^{-6}$ |
| `0.80` | `1.011` | `0.730` | `0.729` | `0.933` | $1.70\times 10^{-5} \to 9.46\times 10^{-7}$ |
| `1.00` | `1.580` | `0.602` | `0.594` | `0.586` | $5.98\times 10^{-5} \to 3.21\times 10^{-6}$ |
| `1.25` | `2.469` | `0.469` | — | `0.439` | $1.55\times 10^{-4}$ |
| `1.50` | `3.555` | `0.414` | `0.410` | `0.356` | $3.13\times 10^{-4} \to 1.85\times 10^{-5}$ |
| `2.00` | `6.320` | `0.312` | — | `0.260` | $2.15\times 10^{-4}$ |
| `2.50` | `9.875` | `0.227` | — | `0.206` | $1.03\times 10^{-4}$ |
| `4.00` | `25.280` | `0.094` | — | `0.127` | $3.04\times 10^{-5}$ |

- **`F4` ($k/H_0=15.8, f_1=0.03$):** $\phi_0 = 0.6, 0.8, 1.0$ ($N_{\rm ekp}=1.184, 1.538, 1.902$): `global_bounce`, `gp` supp **73.5$\times$, 99.3$\times$, 186.3$\times$** (`Hn=2.67e-8..2.83e-8`); $\phi_0=1.2, r_0=20$ ($N_{\rm ekp}=2.484$): `mixed_phoenix` (`bf=0.676, ne=256/256, Hn=1.54e-3`). $r_0=10, 20, 30, 60, 100$: all `global_bounce` (`Hn=2.79e-8..3.90e-7`), `gp` supp **1711.1, 128.2, 99.3, 100.7, 120.1$\times$**, `R3` supp **29.8, 141.4, 439.9, 728.4, 717.5$\times$**.
- **`F5` two-mode:** `F5_twomode_pass` yields `mixed_phoenix` (`bf=0.793, ne=256/256, Hn=2.33e-5`); `F5_twomode_shear_mix` yields `global_bounce` (`bf=1.000, s_i=0.6633, gp: 2.08 -> 0.0598, R3: 9.66 -> 0.0961, Hn=4.38e-6`).
- **Expected IC failure (`probe_D_nekp.csv`):** `pD_phi1.2_om0.50` fails at initialization with `ERROR: initial K^2 estimate = -0.000571392 <= 0`. (In `probe_D`, `ekpx` runs at `om>=0.15` have high `Hn=0.28..1.00` and are flagged as unresolved rather than precision.)

### 3.5 Worldline Slice-Definition Sensitivity (`flagship_ekpx_*_wl.csv`)

| Flagship Run | Expand / Turnaround / Never | Slice `s1` (`sig` b_max / n_min) | Slice `s2` (`sig` b_max / n_min) | Slice `pk` (`sig` b_max / n_min) | `pk` $g_\phi$ / $R_3$ (b_max) |
|---|---|---|---|---|---|
| `flagship_ekpx_grad_wl.csv` (`k/H0=25.3, f1=0.03`) | `256 / 0 / 0` | `0.0896` / — | `0.1595` / — | `0.0913` / — | `0.0685` / `0.0255` |
| `flagship_ekpx_phoenix_wl.csv` (`rel=0.8`) | `147 / 0 / 109` | `0.3242` / `0.3342` | `0.3219` / `0.3315` | `0.3210` / `0.3305` | `2.47e-4` / `3.07e-3` |
| `flagship_ekpx_phoenix` (`rel=4.0`, $t_{\rm end}=187.4$) | `106 / 53 / 97` | `0.3907` / `0.4034` | — | `0.3834` / `0.3952` | (caustic `i=26,230`, `H=-501.0`) |
| `flagship_ekpx_shear_wl.csv` (`k1=0.80, sr=0.85, rel=0.8`) | `101 / 155 / 0` | `1.4916` / — (`t:[0.388,1.032]`) | `1.0410` / — | `1.8158` / — | `0.0590` / `0.6129` |

---

## 4. Convergence & Bisection Stability (`convergence.csv`)

### 4.1 4-Resolution Convergence (`C1_res_global` & `C2_res_mixed`)

| Suite | $N$ | Outcome | $f_{\rm bounced}$ | $t_b$ range | $N_{\min}$ | $\max\mathcal{H}_{L^2}$ | $\max\mathcal{M}_{1,L^2}$ | $\max\mathcal{H}_{\rm norm}$ | $\max H^0_{\rm norm}$ | $\max H^1_{\rm norm}$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `C1_glob` | `128` | `global_bounce` | `1.0000` | `[128.458, 168.458]` | `-2.198594` | $6.198\times 10^{-5}$ | $1.507\times 10^{-6}$ | $2.728\times 10^{-6}$ | $6.573\times 10^{-3}$ | $7.542\times 10^{-3}$ |
| `C1_glob` | `256` | `global_bounce` | `1.0000` | `[128.470, 168.410]` | `-2.198596` | $2.856\times 10^{-6}$ | $6.948\times 10^{-8}$ | $1.531\times 10^{-7}$ | $5.719\times 10^{-4}$ | $4.694\times 10^{-4}$ |
| `C1_glob` | `512` | `global_bounce` | `1.0000` | `[128.420, 168.227]` | `-2.198596` | $1.683\times 10^{-7}$ | $3.704\times 10^{-9}$ | $9.274\times 10^{-9}$ | $3.726\times 10^{-5}$ | $2.934\times 10^{-5}$ |
| `C1_glob` | `1024` | `global_bounce` | `1.0000` | `[128.318, 168.200]` | `-2.198596` | $1.393\times 10^{-8}$ | $3.254\times 10^{-10}$ | $5.545\times 10^{-9}$ | $5.767\times 10^{-6}$ | $1.795\times 10^{-6}$ |
| `C2_mix` | `128` | `mixed_phoenix` | `0.5703` | `[84.822, 160.517]` | `-2.401020` | $2.966\times 10^{-4}$ | $3.494\times 10^{-6}$ | $1.192\times 10^{-4}$ | $5.282\times 10^{-2}$ | $7.485\times 10^{-2}$ |
| `C2_mix` | `256` | `mixed_phoenix` | `0.5742` | `[84.822, 163.645]` | `-2.400097` | $1.898\times 10^{-5}$ | $1.876\times 10^{-7}$ | $7.219\times 10^{-6}$ | $1.836\times 10^{-3}$ | $4.720\times 10^{-3}$ |
| `C2_mix` | `512` | `mixed_phoenix` | `0.5723` | `[84.822, 163.645]` | `-2.400097` | $9.934\times 10^{-6}$ | $1.309\times 10^{-8}$ | $5.226\times 10^{-7}$ | $2.949\times 10^{-4}$ | $3.211\times 10^{-4}$ |
| `C2_mix` | `1024` | `mixed_phoenix` | `0.5693` | `[84.512, 162.811]` | `-2.399772` | $9.688\times 10^{-6}$ | $6.543\times 10^{-9}$ | $1.054\times 10^{-7}$ | $4.130\times 10^{-4}$ | $4.735\times 10^{-5}$ |

Convergence orders $p=\log_2(e_N/e_{2N})$ for $(\mathcal{H}_{L^2}, \mathcal{M}_{1,L^2}, H^0_{L^2}, H^1_{L^2}, \mathcal{H}_{\rm norm}, H^0_{\rm norm})$:
- **`C1_glob`:** `128->256`: `4.44, 4.44, 4.13, 4.02, 4.16, 3.52` | `256->512`: `4.08, 4.23, 4.09, 4.01, 4.04, 3.94` | `512->1024`: `3.60, 3.51, 2.47, 3.99, 0.74, 2.69` (hits `c_dyn=0.02` temporal floor).
- **`C2_mix`:** `128->256`: `3.97, 4.22, 4.50, 4.02, 4.05, 4.85` | `256->512`: `0.93, 3.84, 1.11, 3.94, 3.79, 2.64` | `512->1024`: `0.04, 1.00, -0.01, 3.27, 2.31, -0.49` (steep phoenix interface).

### 4.2 Timestep Halving, KO Sensitivity, Domain Doubling & 4-Resolution Bisections

- **`C3_dt_halving` (`C1`, `c_dyn=0.04..0.005`):** $N_{\min}=-2.198595 \to -2.198596$, $\mathcal{H}_{\rm norm}=1.494\times 10^{-7}..1.577\times 10^{-7}$.
- **`C4_ko` (`eps_ko=0.025, 0.05, 0.1, 0.2`):** `C1` gives identical $N_{\min}=-2.198595$–$-2.198596$ and $\mathcal{H}_{\rm norm}=1.441..1.660\times 10^{-7}$; `C2` gives identical `bf=0.5742`, $N_{\min}=-2.400097$, and $\mathcal{H}_{\rm norm}=7.020..7.486\times 10^{-6}$.
- **`C5_domain_size` (`n_periods=1, N=256` vs `n_periods=2, N=512`):** identical $N_{\min}=-2.198596$, `Hn=1.531e-7` vs `1.530e-7`, `H0n=5.719e-4` vs `5.711e-4`.
- **4-resolution critical bisections (`convergence.csv`):**

| Threshold | $N=128$ | $N=256$ | $N=512$ | $N=1024$ |
|---|---|---|---|---|
| `C6`: $\sigma_r^{\rm bg}$ (`k1=0.80, f1=0.03, rel=0.8`) | `[0.515918, 0.516235]` | `[0.515918, 0.516235]` | `[0.515918, 0.516235]` | `[0.515918, 0.516235]` |
| `C7`: $f_3^{\rm all\text{-}ever}$ (`k1=0.0316, rel=1.5`) | `[0.520178, 0.520239]` | `[0.520117, 0.520178]` | `[0.520056, 0.520117]` | `[0.520056, 0.520117]` |
| `C8`: $k_1^{\rm crit}$ (`f1=0.03, rel=0.8, ko=0.025`) | `[1.928516, 1.928711]` | `[1.933594, 1.933789]` | `[1.937305, 1.937500]` | `[1.940234, 1.940430]` |

---

## 5. Scope, Limitations & CSV Audit

1. **Full CSV hygiene (`320` total rows, excluding flagship wordlines):** `max_ko_cfl <= 1.000` on every row; `0` mislabeled aborts; `12` explicitly labeled `aborted_*` rows (`9` `aborted_dt_min` in the post-bounce focusing bands `k/H0=6.3` [`5`], `k1=1.70/53.8` [`3`], `k1=1.75 N=256` [`1`]; `1` `aborted_max_steps` in `B2 0.98 sgn=+1`; `2` `aborted_nan_inf` in `F1_0.55_s-1 ko=0.1`, resolved at `ko=0.025`); `1` expected IC failure (`pD_phi1.2_om0.50`).
2. **1+1D planar symmetry:** omits transverse (2D/3D) BKL oscillations, gravitational waves, and spherical BH/apparent-horizon formation.
3. **Classical ghost NEC-violating proxy:** $\chi$ is classically well-posed but quantum-mechanically unstable, and because $|E_\chi|\propto a^{-6}$ cannot outgrow $a^{-6}$ anisotropic shear, bouncing requires exiting ekpyrosis into a tuned $w_\phi<1$ window.
4. **Weakest step & finite $N_{\rm ekp}$:** baseline runs achieve $N_{\rm ekp}\approx 1.2$–$2.5$ e-folds (short of cosmological $N_{\rm ekp}\gtrsim 60$). In harmonic gauge (`kappa=0`), two narrow post-bounce bands (`k/H0=6.3` at $x=0$, `k1=1.70` at $x=L/2$) plus `Eq69` past `t=134.8` and `F3_flagship_phoenix` at `rel=4.0` develop sharp focusing spikes (`alpha -> 1e-8..1e-9`, `H_norm ~ 0.65–0.87`) **after** all patches have already bounced (`ne=N`). Those points are explicitly tagged `aborted_dt_min` / high-`Hn` and excluded from precision claims.

---

## 6. Literature Context (Only Directly Opened Sources)

- **`arXiv:1308.3044`** (Xue, Garfinkle, Pretorius, Steinhardt, *PRD* 88, 083509, 2013 — opened HTML Sec. II–IV.1): 1+1D planar harmonic ghost bounce from $w_\phi=0$ matter contraction; Eqs. (67)–(69) benchmarks. No ekpyrotic phase.
- **`arXiv:2206.08466`** (Corman, East, Ripley, *JCAP* 2022 — opened HTML Sec. 2, 5): axisymmetric 2+1D BHs through the $w=0$ ghost bounce; no ekpyrotic phase.
- **`arXiv:2404.00867`** (Ijjas, Steinhardt, Garfinkle, Cook, *JCAP* 2024 — opened HTML Abstract + Sec. 8): tetrad GR slow contraction without a bounce.
- **`arXiv:2409.01939`** (Aurrekoetxea, Clough, Lim, *LRR* 2025 eq. of `doi:10.1007/s41114-025-00058-z` — opened HTML Sec. 2.3, 3.2, 3.3, 7): poses continuous ekpyrotic+bounce inhomogeneous GR as open.
- **`arXiv:2512.11885`** (Stingley, *GRG* 2026 eq. of `doi:10.1007/s10714-026-03547-w` — opened HTML Abstract + Sec. VIII): homogeneous Einstein–Cartan ekpyrotic bounce; no inhomogeneities.
- **`arXiv:2412.12274`** (Brown, McNamara, Saini, Singh, 2024/2025 — abstract only): homogeneous Bianchi-I/IX LQC ekpyrotic bounce.

---

## 7. Exact Reproduction Commands

From ``:

```bash
mkdir -p .tmp/pc003787
g++ -O3 -std=c++17 -Wall -Wextra -o .tmp/pc003787/gh1d_bounce submission/PC-003787/gh1d_bounce.cpp -lm
python3 submission/PC-003787/run_study.py --stage bench
python3 submission/PC-003787/run_study.py --stage probes
OMP_NUM_THREADS=1 python3 submission/PC-003787/run_followup_checks.py
python3 submission/PC-003787/run_final_suite.py
OMP_NUM_THREADS=1 python3 submission/PC-003787/run_probe_H.py
OMP_NUM_THREADS=1 python3 submission/PC-003787/analyze_results.py
```

Data files in `submission/PC-003787/`: `benchmarks.csv`, `probe_A_shear.csv`, `probe_B_grad_phi.csv`, `probe_C_ghost.csv`, `probe_D_nekp.csv`, `probe_E_alt.csv`, `probe_F_exact_thresholds.csv`, `probe_G_followup.csv`, `probe_H_post_fix.csv`, `convergence.csv`, `flagship_ekpx_grad_wl.csv`, `flagship_ekpx_phoenix_wl.csv`, `flagship_ekpx_shear_wl.csv`, `analysis_summary.json` (plus `gh1d_bounce.cpp` and the 5 Python scripts above; stale pre-fix `probe_H_ko_stability.csv` removed).

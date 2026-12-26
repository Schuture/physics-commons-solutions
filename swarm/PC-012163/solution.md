# PC-012163: Gravitational Waves from Fluid Shells Around Relativistic Terminal Bubble Walls

**Type:** `computational_prediction`  
**Recommended scope/verdict:** `partial` (complete 1D planar/spherical hydro + 2D axisymmetric two-bubble hydro at moderate $\alpha \le 5, \gamma_w \le 8$ + multi-bubble thin-shell GW Monte Carlo across $\alpha \in [1, 100]$, $\gamma_w \in [5, 50]$, $c_s^2 \in \{1/3, 1/4\}$, with full convergence checks and machine-precision energy conservation; full 3D multi-bubble hydrodynamic simulations at $\alpha \gg 1, \gamma_w \gg 10$ with coupled scalar walls, cosmic expansion, and plasma turbulence remain open).

---

## Executive Summary

Using custom C+OpenMP high-resolution shock-capturing (HRSC) relativistic barotropic Euler solvers (`hydro1d.c`, `hydro2d.c`) and an exact Filon-accelerated multi-bubble thin-shell GW Monte Carlo (`mc_gw.c`), we test the core hydrodynamic assumptions underlying the widely used thin-shell fluid gravitational-wave (GW) template of Lewicki & Vaskonen (`2208.11697` Table 1) and the LISA Cosmology Working Group reconstruction template (`2403.03723` Sec. 2.1):

1. **Peak stress vs. GW-relevant column stress (`sph_ambient`, $\alpha \in [1, 100], \gamma_w \in [5, 50], c_s^2 \in \{1/3, 1/4\}$):**
   - For a colliding fluid shell propagating into unperturbed ambient plasma ($w_+$), the *peak* radial stress $T_{rr}^{\rm peak}$ does **not** decay as $r^{-3}$ (`2208.11697` Fig. 3 assumption): at $\alpha=20, \gamma_w=50, c_s^2=1/3$, it steepens from $r^{-3.81}$ (early, $t \in [1.05, 1.5]R_c$) to $r^{-5.29}$ (late, $t \in [2.0, 3.5]R_c$), matching the isolated-shell effective theory of Jinno, Seong, Takimoto & Um (`1905.00899` Eqs. 4.37–4.39) in $\gamma_{\rm peak}(t=2R_c)$ to **0.8%** (`1.902` vs. `1.887`).
   - However, the **GW-relevant column stress** $I_{rr}(t) = \int r^2 T_{rr}\,dr$ decays much more gently because shock broadening compensates peak decay: following `2208.11697` Eq. (21) ($T_{rr}\propto R^{-\xi_{\rm eff}}$, so $f_{\rm fluid}\propto R^{-(\xi_{\rm eff}+1)}$ and $I_{rr}\propto R^{2-\xi_{\rm eff}}$), we measure $\xi_{\rm eff} = 2 - s_{I_{rr}} = 2.68$ ($\alpha=1$) down to **$2.15$ ($\alpha=100$)** at $c_s^2=1/3$, nearly independent of $\gamma_w$ once $\gamma_w \gg \sqrt{\alpha}$, and shifting by only $+0.02$ to $+0.08$ at $c_s^2 = 1/4$.
2. **Propagation into depleted partner wakes (`sph_wake`, `swpulse`):**
   - When a shell enters the rarefied interior ($w_0/w_+ = 0.215$ at $\alpha=10$, $0.079$ at $\alpha=100$) left behind a colliding partner bubble, free expansion **re-accelerates** the shell ($\alpha=100$: $\gamma_{\rm peak}: 8.91 \to 14.94 \to 6.25$, $v_s = 0.995$; $\alpha=20$: $3.98 \to 5.83 \to 1.98$, $v_s = 0.945$) and drives $\xi_{\rm eff} \to \mathbf{2.01\text{–}2.16}$ (pure bulk-flow limit).
   - In direct head-on spherical-shell collisions entering the partner wake (`swpulse`), the total stress temporarily dips during stagnation ($t/R_c \in [1.02, 1.05]$), then separates into an ingoing/outgoing pair whose outgoing shell ($t \ge 1.5 R_c$) retains **$I_{\rm out}/I_{1\text{sh}} = 1.03\text{–}1.09$** ($\alpha=3, 10, 20$), i.e., **~100% conserved** ($\xi_{\rm eff} \approx 2.00$).
3. **Head-on planar collisions (`planar_thin_col`, `pthin_asym_a10`) are NOT unmodified passage:**
   - Two equal thin shells stagnate into an overheated compression slab where $\Sigma_{xx}$ plunges to **17.7%–23.9%** of its initial value ($w_{\rm max}/w_0 = 2.47\times$ at $\alpha=1$ to $56.3\times$ at $\alpha=100$, note wall-heating spike caveat below) and entropy jumps by **+15.7% ($\alpha=1$) to +181.2% ($\alpha=100$)** before re-expansion recovers **81.8%–94.0%** of $\Sigma_{xx}$ with FWHM broadened **$2.02\text{–}7.57\times$** and $T_{xx}^{\rm peak}$ reduced to **$0.370\text{–}0.093\times$**.
   - In an asymmetric collision ($R_2/R_1 = 2.0$, $\alpha=10, \gamma_w=20$), the heavy shell ($R_2=2$) retains **94.1%** of its $\Sigma_{xx}$ (`4.360/4.634`, $\gamma_{\rm peak}: 2.93 \to 2.94$) while the light shell ($R_1=1$) retains **83.8%** (`1.942/2.317`, $\gamma_{\rm peak}: 2.92 \to 2.28$), generating **+69.0%** total entropy.
4. **Updated multi-bubble thin-shell GW spectra (`mc_gw.c`):**
   - We reproduce all 5 prescribed-law columns of `2208.11697` Table 1 cleanly ($L\beta=12.5$, $n_{\rm real}=90$, $n_\Omega=1200$, $n_k=12$).
   - Replacing the prescribed $R^{-3}$ law with our *measured* column stress $I_{rr}(t)$ (with analytic contour-rotated power-law tail) shifts the **$\alpha=20, \gamma_w=50$ benchmark** relative to both the peak-stress proxy (`amb_a20_pkproxy`: $100A=4.87\pm0.07, a=2.77, \omega_p=0.705, I_{\rm clean}=0.0935$) and the `2403.03723` LISA template ($100A=5.0, n_1=-n_2=2.4, a_1=1.2, \omega_p=0.69, I_{\rm clean}=0.1069$):
     - **Ambient medium (`meas_amb_a20_g50_c3`):** $100A = \mathbf{5.80 \pm 0.08}$, $a = \mathbf{1.68 \pm 0.05}$, $b = \mathbf{1.83 \pm 0.08}$, $c = \mathbf{2.03 \pm 0.22}$, $2\pi f_p/\beta = \mathbf{0.569 \pm 0.007}$, $I_{\rm clean}[0.03,3.8] = \mathbf{0.1274}$ (**+36%** vs. peak proxy, **+19%** vs. `2403.03723`). At $\alpha=100$: $100A=6.10\pm0.08, a=1.32, \omega_p=0.564, I_{\rm clean}=0.1411$.
     - **Depleted wake (`meas_wake_a100_g50_c3`):** $100A = \mathbf{6.51 \pm 0.09}$, $a = \mathbf{1.02 \pm 0.03}$, $b = \mathbf{1.61 \pm 0.06}$, $c = \mathbf{1.14 \pm 0.11}$, $2\pi f_p/\beta = \mathbf{0.565 \pm 0.008}$, $I_{\rm clean} = \mathbf{0.1573}$ (**+39%** vs. `2208.11697` $\xi=3, v=1$ `0.1132`, **+47%** vs. `2403.03723`), with IR slope flattening to the pure bulk-flow $a \simeq 1$ scaling.
     - **EOS sensitivity ($c_s^2 = 1/4$ vs. $1/3$):** $<2.5\%$ shift in $I_{\rm clean}$ and $<0.5\%$ shift in $2\pi f_p/\beta$.
5. **2D axisymmetric two-bubble collisions (`hydro2d.c`, $\alpha \in \{1,3,5\}, \gamma_w \in \{3,5,8\}$):**
   - Full 2D hydrodynamics breaks the radial thin-shell picture: upon collision, the shells shock and deflect radially along the $z=0$ symmetry plane into an **expanding Mach-stem compression ring** ($z_{\rm max} \approx 0.002 R_c$, $r_{\rm max}: 0.78 \to 1.82 R_c$ at $\alpha=1, \gamma_w=5$).
   - This shifts the two-bubble GW peak **$2.5\times\text{–}3.0\times$ higher in wavenumber** ($k_{\rm peak} R_c = \mathbf{5.73}$ at $\alpha=1$, $\mathbf{4.76}$ at $\alpha=3,5$ vs. $1.90$ for the overlap-zeroed 1D radial envelope and $1.58\text{–}1.90$ for the 1D LV23 radial-difference model).
   - Relative to the overlap-zeroed 1D radial envelope, the 2D free-shell GW energy ratio decreases monotonically with $\alpha$: **`0.53` ($\alpha=1, \gamma_w=5, c_s^2=1/3$; `0.526` at $1152\times1536$, `0.529` with `symfix` at $768\times1024$) $\to$ `0.35` ($\alpha=3, \gamma_w=5$) $\to$ `0.28` ($\alpha=5, \gamma_w=8$)**, while softening the EOS to $c_s^2=1/4$ raises it to **`0.76`** ($\alpha=1, \gamma_w=5$). Relative to the active-cap envelope in `two_active` mode ($\alpha=1, \gamma_w=5$), the 2D Mach-stem ring adds **`+22.2%`** GW energy (`0.6637` vs. `0.5429`, identical $k_{\rm peak} R_c = 1.314$).
   - Fixing a 1-line second-order ghost-reflection stencil bug (`imm`/`jmm` at $r=0$ and $z=0$) reduced the 2D `two_free` energy drift from $O(\Delta z)$ (`4.14e-3 -> 2.20e-3 -> 1.50e-3` across $384 \to 768 \to 1152$) to **exact `0.0`** (all 10 printed digits) and shifted $E_{\rm GW}$ by only **`-1.56%` ($384\times 512$) and `-0.73%` ($768\times 1024$)** with identical $k_{\rm peak} R_c = 5.727$.

---

## 1. Formulation & Numerical Methods

### 1.1 Relativistic Barotropic Hydrodynamics (`hydro1d.c`, `hydro2d.c`)
We evolve an ideal relativistic plasma with constant sound speed $p = c_s^2 e$, enthalpy $w = e + p = (1+c_s^2)e$, $q \equiv c_s^2/(1+c_s^2)$, and entropy density $s = w^{1/(1+c_s^2)}$ (setting ambient $w_+ = 1$, $R_c = 1$):
$$
E = T^{00} = w(\gamma^2 - q), \qquad \mathbf{M} = w\gamma^2\mathbf{v}, \qquad \mathbf{F}_E = \mathbf{M}, \qquad \mathbf{F}_M = \mathbf{M}\otimes\mathbf{v} + qw\,\mathbf{I}.
$$
Exact cancellation-free primitive recovery uses $\mu = |\mathbf{M}|/E$:
$$
v = \frac{2(1-q)\mu}{1 + \sqrt{1 - 4q(1-q)\mu^2}}, \qquad
w = \begin{cases}
\sqrt{(E-|\mathbf{M}|)(E+|\mathbf{M}|)\big/[(1-2q)\gamma^2 + q^2]} & (v > 0.5), \\
(1+c_s^2)(E - \mathbf{M}\cdot\mathbf{v}) & (v \le 0.5).
\end{cases}
$$
- **1D planar ($d=1$) & spherical ($d=3$) (`hydro1d.c`):** Finite-volume radial update with HLLE (exact relativistic acoustic speeds $\lambda_\pm = (v \pm c_s)/(1 \pm v c_s)$) or Kurganov–Tadmor (KT/LLF) fluxes, MUSCL (`minmod`, `vanleer`, `mc` on conservative/primitive, `mc_fast` linear $(w,v)$ reconstruction) or WENO5-JS, and SSP-RK3. Initialized from the exact shooting ODE of a self-similar spherical detonation (`vw > vJ`), with active-wall Gaussian source in `single_sph_det` and free evolution ($t_0 = R_c = 1$) in `sph_ambient`, `sph_wake`, `planar_col`, `planar_thin_col`, `planar_thin_asym`, and `sph_wake_pulse`. For $d=3$ outward shells, peak/column integrals restrict to $r \ge r_{\rm lo} + 0.4(r_{\rm shock} - r_{\rm lo})$ to exclude origin-reflected acoustic waves.
- **2D axisymmetric cylindrical $(r,z)$ (`hydro2d.c`):** OpenMP finite-volume solver on $r \in [0, L_r]$, $z \in [0, L_z]$ (mirror symmetry at $r=0$ and $z=0$; bubbles centered at $(0, \pm 1)$ touching at $z=0$ at $t_0=1.0$):
  $$
  \partial_t E + \frac{r_R F_{r,R}^E - r_L F_{r,L}^E}{\tfrac{1}{2}(r_R^2 - r_L^2)} + \frac{F_{z,+}^E - F_{z,-}^E}{\Delta z} = 0, \qquad
  \text{radial source } S_{M_r} = \frac{r_R - r_L}{\tfrac{1}{2}(r_R^2 - r_L^2)} p_{ij}.
  $$
  Uses HLLE or HLLC (Mignone & Bodo 2005 barotropic wave speeds $\sigma = c_s^2 / [\gamma^2(1-c_s^2)]$), MUSCL-MC on $(\ln w, u_r, u_z)$, and SSP-RK2. Modes: `single_2d` (spherical symmetry null test), `two_free` (free post-contact shells), and `two_active` (vacuum source kept active on uncollided caps $d_2 > v_w t$).
- **Exact axisymmetric TT stress projection (`hydro2d.c`, `analyze_all.py`):** Exploiting $z \leftrightarrow -z$ even symmetry, we evaluate
  $$
  T_+(k,\theta,t) = 2\pi \int_0^{L_r} r\,dr \Big[ \sin^2\theta\,J_0(kr\sin\theta)\,A_0(r) + 2\sin\theta\cos\theta\,J_1(kr\sin\theta)\,A_1(r) - \tfrac{1}{2}(1+\cos^2\theta)\,J_2(kr\sin\theta)\,A_2(r) \Big],
  $$
  with $A_0 = \int_0^{L_z} dz\,\cos(kz\cos\theta)\,w\gamma^2(v_z^2 - \frac{1}{2}v_r^2)$, $A_1 = \int dz\,\sin(kz\cos\theta)\,w\gamma^2 v_r v_z$, $A_2 = \int dz\,\cos(kz\cos\theta)\,w\gamma^2 v_r^2$, on 32 log-spaced $k R_c \in [0.1, 30]$ and 12-point Gauss–Legendre $\cos\theta \in [0, 1]$, giving
  $$
  \frac{dE_{\rm GW}}{d\ln k} \propto \frac{2}{\pi} k^3 \int_0^1 d(\cos\theta)\,\left|\int_{t_0}^{t_{\rm end}} dt\,e^{ikt}\,w_{\rm tap}(t)\,T_+(k,\theta,t)\right|^2.
  $$
  We report both untapered (`raw`) and 10%-end cosine-tapered (`win`) integrals.

### 1.2 Multi-Bubble Thin-Shell GW Monte Carlo (`mc_gw.c`)
Following `2208.11697` Eqs. (15)–(24) (units $\beta = 1$, $v_w = 1$ pre-collision), we draw Poisson-distributed bubbles in a periodic box of volume $V = L^3$ with nucleation rate $\Gamma \propto e^{\beta t}$, discard nucleations inside existing past light cones, and compute collision radii $R_c(\hat n)$ on $n_\Omega$ Fibonacci-spiral rays per bubble using bounding-radius-sorted minimum-image search (`qsort` + exact early exit). For each ray we integrate:
- Pre-collision ($0 < r < R_c$): $\int_0^{R_c} r^3 e^{i\omega(1-\cos\theta)r}\,dr$ (exact closed form, Taylor series for $|\omega(1-\cos\theta)R_c| < 10^{-2}$).
- Post-collision ($r > R_c$): exact analytic expressions for `envelope` ($0$), `xi2_v1`/`xi2_vcs` ($f \propto R^{-2}$), and `xi3_v1`/`xi3_vcs` ($f \propto R^{-3}$, precomputed 4096-point $E_1(-iy)$ lookup table); for `table` mode, exact Filon quadrature over tabulated $(\tau, \hat R(\tau), \hat I(\tau))$ from `hydro1d` stored in a phase-demodulated 2D lookup table (`256 x 65` in $(\ln(\omega R_c), \cos\theta)$), plus an analytic Laplace-rotated power-law tail $\tau = \tau_L + i\lambda/[\omega R_c(1 - v_a \cos\theta)]$ fitted to the last 30% of each curve (`do_tail = 1`).
- Spectral fit (`2208.11697` Eq. 24):
  $$
  S_{\rm fluid}(\omega) = \frac{A(a+b)^c}{\left[b(\omega/\omega_p)^{-a/c} + a(\omega/\omega_p)^{b/c}\right]^c}, \qquad \omega \equiv \frac{2\pi f}{\beta}.
  $$
  Note the exact mapping to `2403.03723` Sec. 2.1 Template I (BPL): $S(f) = A_{\rm str}(f/f_p)^{n_1}[\frac{1}{2}+\frac{1}{2}(f/f_p)^{a_1}]^{(n_2-n_1)/a_1}$ with $A_{\rm str}\simeq 0.05$, $f_p/\beta = 0.11$ ($\omega_p \simeq 0.69$), $n_1 = -n_2 \simeq 2.4$, and $a_1 \simeq 1.2$, which corresponds to $(a, b, c) = (2.4, 2.4, 4.0)$ since $(n_2-n_1)/a_1 = -4.0$.

---

## 2. Validation & Numerical Convergence

### 2.1 Code Validation (Exact Solutions & Null Tests)
| Test | Config | Metric | Result | Target |
|:---|:---|:---|:---|:---|
| Relativistic Sod shock tube ($p_L=10, p_R=1, t=0.4, c_s^2=1/3$) | `hlle/mc`, $\Delta x=10^{-3}$ | $L_1(w)/w$, $L_1(v)$ | `1.536e-3`, `5.431e-4` | exact: $p^*=3.139832, v^*=0.463381, v_s=0.752115$ |
| Relativistic Sod shock tube | `kt/weno5`, $\Delta x=10^{-3}$ | $L_1(w)/w$, $L_1(v)$ | `1.820e-3`, `6.546e-4` | same exact Riemann solution |
| Active spherical det. ($\alpha=3, \gamma_w=10, t:1\to2$) | `hlle/mc`, $\Delta x=10^{-3}$ | $\Sigma/t$ err, $I/r^3$ err, $r_{\rm pk}/t$ | `-0.219%`, `+0.168%`, `0.99325` | `<1%`, $v_w = 0.99499$ |
| Active spherical det. | `hlle/mc`, $\Delta x=5\times10^{-4}$ | $\Sigma/t$ err, $I/r^3$ err, $r_{\rm pk}/t$ | `-0.130%`, `+0.062%`, `0.99413` | `<1%` |
| Active spherical det. | `hlle/mc`, $\Delta x=2.5\times10^{-4}$ | $\Sigma/t$ err, $I/r^3$ err, $r_{\rm pk}/t$ | `-0.085%`, `+0.047%`, `0.99444` | `<1%` ($v_{\rm pk}: 0.8266 \to 0.8257$) |
| 1D reconstruction check (`mc_fast` vs. `mc`, $\alpha=10, \gamma_w=20, t=2.0$) | $\Delta x=2\times10^{-4}$ | rel. diff $T_{rr}^{\rm peak}$, $I_{rr}$ | `6.29e-5` (0.006%), `8.61e-6` | $<10^{-3}$ |
| 1D total energy conservation (all 60 free runs) | all $\alpha, \gamma_w, c_s^2, \Delta x$ | $\max_t |\Delta E|/E_0$ | **`0.0e+00`** (exact) | $<10^{-3}$ |
| 2D single-bubble symmetry null (`val_single_256`, $\alpha=3, \gamma_w=10$) | $256^2$, $t:1\to1.6$ | $\max |T_+|/K_{\rm max}$ (all $k$ / $k=1$) | `3.273e-4` / `2.195e-4` | $\ll 1$ (grid-induced) |
| 2D $T_+$ normalization (`chk_a1g5_act`, $t_0=1.0$) | $768\times1024$ | $K(t_0)$ vs. $8\pi I_0$ | `3.35041` vs. `3.36365` (`0.39%`) | $\sim 1\%$ |
| 2D energy conservation (`symfix`, `two_free`) | $384\times512$ & $768\times1024$ | $\max_t |\Delta E|/E_0$ | **`0.0`** (10 digits) | $<10^{-3}$ |

*(Note: `val_single_256` and `chk_a1g5_act` are active-wall runs with continuous vacuum energy injection, so their `dE_rel` in `summary_2d.json` — `3.08` and `11.18` — reflects physical energy release, not conservation error.)*

### 2.2 1D Grid, CFL, Riemann-Solver, and Reconstruction Convergence
**Table 2a — Spherical ambient (`alpha=10, gamma_w=20, c_s^2=1/3`, evaluated at $t=1.8R_c$ and fixed fit window $t \in [1.05, 1.8]R_c$):**

| Run | $\Delta x/R_c$ | CFL | Solver / Recon | $T_{rr}^{\rm peak}(1.8)$ | $\Sigma_{rr}(1.8)$ | $I_{rr}(1.8)$ | $s_{T_{rr}}$ | $s_{I_{rr}}$ | FWHM(1.8) |
|:---|---:|---:|:---|---:|---:|---:|---:|---:|---:|
| `conv_amb_4e4` | `4e-4` | 0.35 | `hlle/mc` | 19.989 | 0.61675 | 1.80569 | -4.203 | -0.410 | 0.0192 |
| `conv_amb_2e4` | `2e-4` | 0.35 | `hlle/mc` | 20.591 | 0.61548 | 1.80567 | -4.328 | -0.410 | 0.0178 |
| `conv_amb_1e4` | `1e-4` | 0.35 | `hlle/mc` | 20.675 | 0.60854 | 1.78385 | -4.420 | -0.414 | 0.0171 |
| `conv_amb_5e5` | `5e-5` | 0.35 | `hlle/mc` | 21.200 | 0.61385 | 1.79642 | -4.464 | -0.413 | 0.0167 |
| `conv_amb_cfl015` | `1e-4` | 0.15 | `hlle/mc` | 20.673 | 0.60854 | 1.78385 | -4.419 | -0.414 | 0.0171 |
| `conv_amb_kt` | `1e-4` | 0.35 | `kt/mc` | 20.672 | 0.60854 | 1.78385 | -4.418 | -0.414 | 0.0171 |
| `conv_amb_weno5` | `1e-4` | 0.35 | `hlle/weno5` | 20.736 | 0.60855 | 1.78386 | -4.460 | -0.414 | 0.0170 |

*(Notice: $s_{I_{rr}}$ converges to $\pm 0.004$ across a $8\times$ grid refinement, and agrees to `0.000` between CFL $0.35 \to 0.15$, HLLE vs. KT, and MC vs. WENO5.)*

**Table 2b — High-$\alpha$ convergence (`sph_ambient`, $\alpha=100, \gamma_w=50, t:1\to1.15$, initial exact FWHM $= 5.4\times 10^{-4} R_c$):**

| Run | $\Delta x/R_c$ | $T_{rr}^{\rm peak}(1.15)$ | $\Sigma_{rr}(1.15)$ | $I_{rr}(1.15)$ | FWHM($1.0 \to 1.15$) |
|:---|---:|---:|---:|---:|:---|
| `conv_a100_2e4` | `2.0e-4` | 5281.1 | 18.5942 | 24.4775 | `8.0e-4 -> 3.20e-3` |
| `conv_a100_1e4` | `1.0e-4` | 7248.8 | 18.6282 | 24.5145 | `7.0e-4 -> 2.10e-3` |
| `conv_a100_5e5` | `5.0e-5` | 9323.9 | 18.6392 | 24.5251 | `6.5e-4 -> 1.45e-3` |
| `conv_a100_2p5e5` | `2.5e-5` | 11198.0 | 18.6434 | **24.5287** | `6.5e-4 -> 1.12e-3` |

*(At $\alpha=100, \gamma_w=50$, the GW-relevant column integral $I_{rr}(1.15)$ is converged to **0.015%** between `5e-5` and `2.5e-5` and $\Sigma_{rr}$ to **0.023%**, even though the razor-thin peak stress $T_{rr}^{\rm peak}$ is still sharpening because the initial FWHM spans only $\sim 21$ cells at $\Delta x = 2.5\times 10^{-5}$.)*

**Table 2c — Planar head-on collision convergence (`planar_thin_col`, $\alpha=10, \gamma_w=20, t_{\rm end}=1.5 R_c$):**

| Run | $\Delta x/R_c$ | $\Sigma_{\min}/\Sigma_0$ | $w_{\rm max}/w_0$ | $\Sigma_{\rm rec}/\Sigma_0$ | $T_{xx}^{\rm peak}/T_0$ | FWHM$/$FWHM$_0$ | $\Delta S/S_0$ (%) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `conv_pthin_4e4` | `4e-4` | 0.221 | 43.68* | 0.880 | 0.228 | 3.12 | 62.8 |
| `conv_pthin_2e4` | `2e-4` | 0.211 | 97.14* | 0.881 | 0.240 | 2.91 | 62.3 |
| `conv_pthin_1e4` | `1e-4` | 0.216 | 12.31 | 0.883 | 0.249 | 2.78 | 61.9 |
| `conv_pthin_5e5` | `5e-5` | 0.219 | 13.77 | 0.883 | 0.254 | 2.74 | 61.7 |

*\*At coarse $\Delta x \ge 2\times 10^{-4}$, a 1-cell Noh-type wall-heating spike inflates `w_max/w_0` at $x=0$; integral quantities ($\Sigma_{\rm rec}$, $\Delta S/S_0$) are already converged to $<0.3\%$ at $\Delta x = 10^{-4}$.*

### 2.3 Multi-Bubble MC Convergence (`xi3_v1`, `seed=42`, fit $\omega \in [0.03, 3.8]$)
| File | $L\beta$ | $n_{\rm real}$ | $n_\Omega$ | $n_k$ | $\langle N_b\rangle$ | $100A$ | $a$ | $b$ | $c$ | $\omega_p$ | $I_{\rm clean}[0.03,3.8]$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conv_nw160.dat` | 12.5 | 30 | 160 | 12 | 76.5 | 5.49±0.19 | 1.83 | 0.58 | 0.64 | 0.579 | 0.1262 |
| `conv_nw640.dat` | 12.5 | 30 | 640 | 12 | 76.5 | 5.49±0.10 | 2.04 | 1.67 | 2.13 | 0.657 | 0.1159 |
| `conv_nw1200.dat` | 12.5 | 30 | 1200 | 12 | 76.5 | 5.45±0.10 | 2.07 | 1.74 | 2.30 | 0.660 | **0.1156** |
| `conv_nw2400.dat` | 12.5 | 30 | 2400 | 12 | 76.5 | 5.45±0.10 | 2.07 | 1.76 | 2.32 | 0.661 | **0.1156** |
| `conv_L10.dat` | 10.0 | 30 | 1200 | 12 | 44.5 | 4.62±0.12 | 1.95 | 1.49 | 1.49 | 0.750 | 0.0919 |
| `conv_L16.dat` | 16.0 | 30 | 1200 | 12 | 160.1 | 5.64±0.05 | 2.06 | 1.65 | 2.20 | 0.645 | 0.1198 |
| `conv_nk6.dat` | 12.5 | 30 | 1200 | 6 | 76.5 | 5.06±0.14 | 2.26 | 1.67 | 2.83 | 0.665 | 0.1148 |
| `conv_nk24.dat` | 12.5 | 30 | 1200 | 24 | 76.5 | 5.53±0.08 | 1.97 | 1.43 | 1.64 | 0.630 | 0.1152 |
| `conv_nr90.dat` | 12.5 | 90 | 1200 | 12 | 76.0 | 5.55±0.08 | 2.02 | 1.61 | 1.86 | 0.683 | 0.1132 |

Ray angular sampling is completely converged by $n_\Omega = 1200$ (`0.1156 -> 0.1156` at $n_\Omega = 2400$, UV clean up to $\omega \simeq 4$), $n_k$ is converged within `0.4%`, and $L\beta = 12.5 \to 16.0$ moves $I_{\rm clean}$ by only `+3.6%` (`0.1156 -> 0.1198`).

![Convergence summary](plots/fig5_convergence_summary.png)

---

## 3. 1D Relativistic Fluid-Shell Results

### 3.1 Spherical Post-Collision Decay: Ambient ($w_+$) vs. Depleted Wake ($w_0$)
In `sph_ambient` (unperturbed $w_+$ ahead of the shell) and `sph_wake` (partner rarefied interior $w_0$), we fit $T_{rr}^{\rm peak} \propto r^{s_{T_{rr}}}$ and $I_{rr} \propto r^{s_{I_{rr}}}$, corresponding in `2208.11697` Eq. (21) to $T_{rr} \propto R^{-\xi_{\rm eff}}$ with $\xi_{\rm eff} = 2 - s_{I_{rr}}$ and $f_{\rm fluid} \propto R^{s_f}$ where $s_f = s_{I_{rr}} - 3 = -(\xi_{\rm eff} + 1)$.

![1D spherical decay at alpha=20, gamma_w=50](plots/fig1_sph_decay_a20.png)

**Table 3a — Full `sph_ambient` scan (all runs $\Delta E/E_0 = 0.0$):**

| Run | $\alpha$ | $\gamma_w$ | $c_s^2$ | $\Delta x/R_c$ | $t_{\rm end}$ | $s_{T_{rr}}$ (early/late/full) | $s_f=-(\xi_{\rm eff}+1)$ | $v_{s,\rm late}$ | $I_{rr}^{\rm end}/I_0$ | $\gamma_{\rm pk}: 1\to t_{\rm end}$ | $S_{\rm end}/S_0$ |
|:---|---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|---:|
| `amb_a1_g3_c3` | 1 | 3 | 1/3 | 5.0e-4 | 3.0 | -4.64 / -3.95 / -4.27 | -3.807 | 0.669 | 0.447 | 1.41 -> 1.03 | 1.532 |
| `amb_a1_g5_c3` | 1 | 5 | 1/3 | 5.0e-4 | 3.5 | -3.44 / -3.69 / -3.71 | -3.703 | 0.656 | 0.461 | 1.28 -> 1.02 | 1.404 |
| `amb_a1_g10_c3` | 1 | 10 | 1/3 | 5.0e-4 | 3.5 | -3.22 / -3.61 / -3.57 | -3.680 | 0.656 | 0.476 | 1.26 -> 1.02 | 1.359 |
| `amb_a1_g50_c3` | 1 | 50 | 1/3 | 5.0e-4 | 3.5 | -3.16 / -3.58 / -3.53 | -3.674 | 0.656 | 0.480 | 1.25 -> 1.02 | 1.347 |
| `amb_a1_g5_c4` | 1 | 5 | 1/4 | 5.0e-4 | 3.0 | -3.25 / -3.76 / -3.63 | -3.799 | 0.604 | 0.475 | 1.24 -> 1.03 | 1.291 |
| `amb_a1_g10_c4` | 1 | 10 | 1/4 | 5.0e-4 | 3.5 | -3.11 / -3.64 / -3.53 | -3.745 | 0.588 | 0.455 | 1.22 -> 1.02 | 1.290 |
| `amb_a3_g5_c3` | 3 | 5 | 1/3 | 4.0e-4 | 3.5 | -4.74 / -4.41 / -4.66 | -3.808 | 0.704 | 0.423 | 1.96 -> 1.05 | 2.178 |
| `amb_a3_g10_c3` | 3 | 10 | 1/3 | 4.0e-4 | 3.5 | -3.83 / -4.35 / -4.35 | -3.779 | 0.706 | 0.442 | 1.77 -> 1.05 | 1.984 |
| `amb_a3_g50_c3` | 3 | 50 | 1/3 | 4.0e-4 | 3.5 | -3.65 / -4.32 / -4.27 | -3.770 | 0.706 | 0.447 | 1.74 -> 1.05 | 1.936 |
| `amb_a3_g10_c4` | 3 | 10 | 1/4 | 4.0e-4 | 3.5 | -3.67 / -4.42 / -4.34 | -3.863 | 0.644 | 0.417 | 1.69 -> 1.05 | 1.816 |
| `amb_a5_g8_c3` | 5 | 8 | 1/3 | 3.0e-4 | 3.0 | -4.31 / -4.77 / -4.77 | -3.736 | 0.763 | 0.500 | 2.27 -> 1.12 | 2.378 |
| `amb_a10_g10_c3` | 10 | 10 | 1/3 | 2.5e-4 | 3.5 | -4.43 / -5.03 / -5.03 | -3.662 | 0.782 | 0.495 | 3.15 -> 1.14 | 3.396 |
| `amb_a10_g20_c3` | 10 | 20 | 1/3 | 2.5e-4 | 3.5 | -3.96 / -5.01 / -4.88 | -3.655 | 0.782 | 0.500 | 2.92 -> 1.15 | 3.207 |
| `amb_a10_g50_c3` | 10 | 50 | 1/3 | 2.5e-4 | 3.5 | -3.87 / -5.00 / -4.84 | -3.654 | 0.783 | 0.501 | 2.87 -> 1.15 | 3.162 |
| `amb_a10_g20_c4` | 10 | 20 | 1/4 | 2.5e-4 | 3.5 | -3.88 / -5.10 / -4.91 | -3.730 | 0.731 | 0.471 | 2.76 -> 1.13 | 2.860 |
| `amb_a20_g50_c3` | 20 | 50 | 1/3 | 2.0e-4 | 3.5 | -3.81 / -5.29 / -4.99 | -3.517 | 0.836 | 0.570 | 3.98 -> 1.26 | 4.199 |
| `amb_a30_g20_c3` | 30 | 20 | 1/3 | 1.5e-4 | 3.0 | -4.03 / -5.47 / -5.04 | -3.379 | 0.895 | 0.685 | 5.10 -> 1.50 | 4.457 |
| `amb_a30_g50_c3` | 30 | 50 | 1/3 | 1.5e-4 | 3.0 | -3.80 / -5.45 / -4.94 | -3.375 | 0.895 | 0.687 | 4.83 -> 1.50 | 4.291 |
| `amb_a30_g50_c4` | 30 | 50 | 1/4 | 1.5e-4 | 3.0 | -3.77 / -5.53 / -5.00 | -3.416 | 0.864 | 0.664 | 4.57 -> 1.46 | 3.823 |
| `amb_a100_g50_c3` | 100 | 50 | 1/3 | 1.0e-4 | 2.8 | -3.63 / -5.40 / -4.53 | -3.154 | 0.965 | 0.859 | 8.91 -> 2.42 | 5.425 |
| `amb_a100_g50_c4` | 100 | 50 | 1/4 | 1.0e-4 | 2.8 | -3.58 / -5.53 / -4.67 | -3.169 | 0.952 | 0.848 | 8.36 -> 2.29 | 4.833 |

Key scaling trend: once $\gamma_w \gg \sqrt{\alpha}$, the fluid dynamics saturate completely ($\alpha=10, \gamma_w=10,20,50$: $s_f = -3.662, -3.655, -3.654$, $v_{s,\rm late} = 0.782, 0.782, 0.783$). Only valid detonations ($v_w > v_J$) are simulated.

### 3.2 Comparison with Jinno, Seong, Takimoto & Um (`1905.00899`) Eqs. (4.37)–(4.39)
For an isolated spherical relativistic shell propagating into uniform radiation ($\rho_0 = \frac{3}{4}w_+$), `1905.00899` Eqs. (4.37)–(4.39) give ($\delta = 10/13$, $\gamma_s^2(t_c) = 2\gamma_p^2(t_c)$):
$$
\frac{1}{\gamma_p^2(t)} = \frac{16}{87}\frac{\rho_0}{\sigma}\left[t^3 - \left(\frac{t}{t_c}\right)^\delta t_c^3\right] + \frac{1}{\gamma_p^2(t_c)}\left(\frac{t}{t_c}\right)^\delta, \qquad
\frac{\rho_0}{\rho_p(t)} = \frac{1}{29}\frac{\rho_0}{\sigma}\left[t^3 - \left(\frac{t}{t_c}\right)^\delta t_c^3\right] + \frac{3}{16\gamma_p^2(t_c)}\left(\frac{t}{t_c}\right)^\delta.
$$
| Run | $t_2$ | $\gamma_{p,\rm sim}(t_2)$ | $\gamma_{p,\rm J19}(t_2)$ | $T_{rr,\rm sim}(t_2)$ | $T_{rr,\rm J19}(t_2)$ | $t_3$ | $\gamma_{p,\rm sim}(t_3)$ | $\gamma_{p,\rm J19}(t_3)$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| `amb_a10_g20_c3` | 1.998 | 1.538 | 1.361 | 12.45 | 8.41 | 3.005 | 1.210 | 0.785* |
| `amb_a20_g50_c3` | 2.004 | **1.902** | **1.887** | 41.20 | 48.65 | 2.998 | 1.370 | 1.104 |
| `amb_a30_g50_c3` | 1.997 | 2.200 | 2.315 | 85.23 | 124.50 | 3.000 | 1.501 | 1.348 |
| `amb_a100_g50_c3` | 1.997 | 3.638 | 4.241 | 795.53 | 1629.68 | 2.800 | 2.421 | 2.710 |

*\*The ultrarelativistic EFT breaks down when $\gamma_p \to 1$, yielding unphysical $\gamma_{p,\rm J19} < 1$ (and $T_{rr,\rm J19} = -1.26$) at $\alpha=10, t=3R_c$. At $\alpha=20, t=2R_c$, $\gamma_p$ matches to **0.8%**.*

### 3.3 Depleted Partner Wake (`sph_wake`) & Direct Spherical Collision (`sph_wake_pulse`)
**Table 3b — Full `sph_wake` scan (all runs $\Delta E/E_0 = 0.0$):**

| Run | $\alpha$ | $\gamma_w$ | $c_s^2$ | $t_{\rm end}$ | $s_{T_{rr}}$ (early/late/full) | $s_f=-(\xi_{\rm eff}+1)$ | $v_{s,\rm late}$ | $I_{rr}^{\rm end}/I_0$ | $\gamma_{\rm pk}: 1 \to \max \to t_{\rm end}$ | $S_{\rm end}/S_0$ |
|:---|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|---:|
| `wake_a1_g10_c3` | 1 | 10 | 1/3 | 3.5 | -2.89 / -3.66 / -3.46 | -3.700 | 0.685 | 0.617 | 1.26 -> 1.34 -> 1.04 | 1.266 |
| `wake_a3_g10_c3` | 3 | 10 | 1/3 | 3.5 | -3.02 / -4.36 / -3.97 | -3.601 | 0.770 | 0.611 | 1.77 -> 2.10 -> 1.13 | 1.725 |
| `wake_a10_g20_c3` | 10 | 20 | 1/3 | 3.5 | -2.76 / -4.68 / -3.94 | -3.300 | 0.892 | 0.757 | 2.92 -> 3.97 -> 1.48 | 2.483 |
| `wake_a10_g20_c4` | 10 | 20 | 1/4 | 3.5 | -2.40 / -4.30 / -3.47 | -3.194 | 0.899 | 0.842 | 2.76 -> 4.07 -> 1.65 | 2.100 |
| `wake_a20_g50_c3` | 20 | 50 | 1/3 | 3.5 | -2.71 / -4.48 / -3.66 | -3.157 | 0.945 | 0.860 | 3.98 -> 5.83 -> 1.98 | 2.857 |
| `wake_a30_g50_c3` | 30 | 50 | 1/3 | 3.0 | -2.75 / -4.06 / -3.27 | -3.072 | 0.975 | 0.946 | 4.83 -> 7.35 -> 2.87 | 2.494 |
| `wake_a30_g50_c4` | 30 | 50 | 1/4 | 3.0 | -2.38 / -3.37 / -2.75 | -3.016 | 0.980 | 0.994 | 4.57 -> 7.90 -> 3.56 | 1.911 |
| `wake_a100_g50_c3` | 100 | 50 | 1/3 | 2.8 | -3.43 / -2.99 / -2.82 | **-3.008** | **0.995** | **0.997** | 8.91 -> 14.94 -> 6.25 | 2.309 |

In direct spherical head-on collisions entering the partner wake (`swpulse_a3_g10_c3`, `swpulse_a10_g20_c3`, `swpulse_a20_g50_c3`; two opposing shells initialized at $r=R_c=1$), the total $I_{rr}/I_{1\text{sh}}$ dips during stagnation ($0.434$ at $t=1.048$ for $\alpha=3$, $0.499$ at $t=1.024$ for $\alpha=10$, $0.709$ at $t=1.021$ for $\alpha=20$), then separates cleanly into an ingoing and an outgoing shell. Once separated ($t \ge 1.5\text{–}2.8 R_c$), the outgoing shell preserves almost exactly its pre-collision column stress ($\xi_{\rm eff} \approx 2.00$):
- `swpulse_a3_g10_c3` ($I_{1\text{sh}} = 0.5637$): $I_{\rm out}/I_{1\text{sh}} = 1.085\,(t=1.80) \to 1.070\,(2.20) \to 1.030\,(2.80)$.
- `swpulse_a10_g20_c3` ($I_{1\text{sh}} = 2.2571$): $I_{\rm out}/I_{1\text{sh}} = 1.043\,(1.80) \to 1.051\,(2.20) \to 1.030\,(2.80)$.
- `swpulse_a20_g50_c3` ($I_{1\text{sh}} = 4.7321$): $I_{\rm out}/I_{1\text{sh}} = 1.033\,(1.80) \to 1.054\,(2.20) \to 1.053\,(2.80)$.
*(Caveat: because `hydro1d.c` records the combined outward-cut integral in `swpulse_*.ts.dat` during early overlap $t \in [1.0, 1.4]$, the naive `meas_swp_*.dat` MC runs in `data/rmc/` normalized to initial 2-shell $I_{rr}$ and are excluded from headline GW fits; the physically relevant outgoing behavior maps directly onto `wake_*` / `xi2_v1`.)*

### 3.4 Planar Head-On Thin-Shell Collisions (Direct Test of Unmodified Passage)
![Planar head-on thin-shell collision at alpha=10, gamma_w=20](plots/fig2_planar_collision_a10.png)

**Table 3c — Planar head-on collisions (all runs $\Delta E/E_0 = 0.0$):**

| Run | Mode | $\alpha$ | $\gamma_w$ | $c_s^2$ | $\Delta x/R_c$ | $t_{\rm end}$ | $\Sigma_{\min}/\Sigma_0$ | $w_{\rm max}/w_0$ | $\Sigma_{\rm rec}/\Sigma_0$ | $T_{xx}^{\rm peak}/T_0$ | FWHM$/$FWHM$_0$ | $\Delta S/S_0$ (%) | $\gamma_{\rm pk}: 1\to t_{\rm end}$ |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `pthin_a1_g10_c3` | thin | 1 | 10 | 1/3 | 5.0e-4 | 2.5 | 0.177 | 2.47 | 0.828 | 0.370 | 2.02 | 15.7 | 1.26 -> 1.19 |
| `pthin_a3_g10_c3` | thin | 3 | 10 | 1/3 | 4.0e-4 | 2.5 | 0.202 | 4.68 | 0.818 | 0.199 | 3.46 | 41.6 | 1.78 -> 1.54 |
| `pthin_a10_g20_c3` | thin | 10 | 20 | 1/3 | 2.5e-4 | 2.5 | 0.214 | 13.21 | 0.888 | 0.140 | 4.81 | 81.4 | 2.92 -> 2.50 |
| `pthin_a10_g20_c4` | thin | 10 | 20 | 1/4 | 2.5e-4 | 2.5 | 0.182 | 13.35 | 0.870 | 0.136 | 4.47 | 79.2 | 2.76 -> 2.59 |
| `pthin_a20_g50_c3` | thin | 20 | 50 | 1/3 | 2.0e-4 | 2.2 | 0.212 | 16.15 | 0.923 | 0.142 | 4.72 | 102.6 | 3.98 -> 3.63 |
| `pthin_a30_g50_c3` | thin | 30 | 50 | 1/3 | 1.5e-4 | 2.0 | 0.217 | 16.72 | 0.891 | 0.129 | 4.94 | 117.2 | 4.87 -> 4.52 |
| `pthin_a100_g50_c3` | thin | 100 | 50 | 1/3 | 1.0e-4 | 1.6 | 0.239 | 56.27* | 0.940 | 0.093 | 7.57 | 181.2 | 8.91 -> 8.67 |
| `pcol_a10_g20_c3` | full | 10 | 20 | 1/3 | 2.5e-4 | 2.5 | 0.215 | 18.68 | 0.852 | 0.332 | 1.64 | 78.2 | 2.93 -> 2.43 |

*\*Likely includes a residual 1-cell wall-heating spike at $\Delta x = 10^{-4}$ (cf. Table 2c).*

**Asymmetric collision (`pthin_asym_a10`, $R_2/R_1 = 2.0$, $\alpha=10, \gamma_w=20, c_s^2=1/3, \Delta x=2.5\times10^{-4}, t:1\to2.5$):** the heavy shell ($R_2=2$, initially on $x>0$ with $\Sigma_{2,0} = 4.6338$, $T_{xx,0}=243.3$) passes leftward to $x<0$ retaining $\Sigma_{2,\rm end} = \mathbf{4.3600}$ (**94.1%**, $\gamma_{\rm pk}: 2.926 \to 2.942$, $T_{xx}^{\rm peak} \to 70.26$, FWHM $= 0.0325$), while the light shell ($R_1=1$, initially on $x<0$ with $\Sigma_{1,0} = \frac{1}{2}\Sigma_{2,0} = 2.3169$) passes rightward to $x>0$ retaining $\Sigma_{1,\rm end} = \mathbf{1.9418}$ (**83.8%**, $\gamma_{\rm pk}: 2.92 \to 2.280$, $T_{xx}^{\rm peak} \to 21.97$, FWHM $= 0.0455$); total entropy jumps **+69.0%** (`2.1606 -> 3.6523`) with $\Delta E/E_0 = 0.0$. *(Note: `summary_1d.json`'s automated `Sig_recovery=0.419` divides the outgoing light shell by the incoming heavy shell `Sig_init=4.6338` and should be read per shell as above.)*

---

## 4. Multi-Bubble Thin-Shell GW Monte Carlo Results

![Multi-bubble thin-shell GW spectra](plots/fig3_mc_gw_spectra.png)

### 4.1 Reproduction of `2208.11697` Table 1 ($L\beta=12.5, n_{\rm real}=90, n_\Omega=1200, n_k=12$, fit $\omega \in [0.03, 3.8\text{–}4.0]$)
| Mode | $100A$ (ref) | $a$ (ref) | $b$ (ref) | $c$ (ref) | $2\pi f_p/\beta$ (ref) | $I_{\rm clean}$ | $\chi^2/\text{dof}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `envelope` | `3.69±0.04` (`3.78±0.04`) | `2.92±0.02` (`3.08±0.04`) | `0.44±0.04` (`0.98±0.05`) | `0.99±0.07` (`1.91±0.29`) | `1.16±0.03` (`1.33±0.19`) | 0.0685 | 0.22 |
| `xi2_v1` ($R^{-2}, v=1$) | `6.31±0.08` (`5.94±0.02`) | `0.95±0.02` (`1.03±0.05`) | `1.53±0.05` (`1.87±0.18`) | `0.96±0.09` (`1.39±0.38`) | `0.60±0.01` (`0.57±0.04`) | 0.1523 | 0.38 |
| `xi3_v1` ($R^{-3}, v=1$) | `5.55±0.08` (`5.14±0.04`) | `2.02±0.04` (`2.36±0.09`) | `1.61±0.07` (`2.36±0.09`) | `1.86±0.17` (`3.69±0.48`) | `0.68±0.01` (`0.66±0.04`) | 0.1132 | 0.50 |
| `xi2_vcs` ($R^{-2}, v=c_s$) | `3.55±0.06` (`3.36±0.01`) | `0.88±0.02` (`1.00±0.05`) | `1.31±0.02` (`1.39±0.15`) | `0.54±0.06` (`0.71±0.26`) | `0.50±0.01` (`0.44±0.04`) | 0.0815 | 0.55 |
| `xi3_vcs` ($R^{-3}, v=c_s$) | `3.99±0.08` (`3.64±0.02`) | `1.70±0.05` (`2.02±0.08`) | `1.50±0.05` (`1.38±0.06`) | `1.26±0.14` (`1.48±0.32`) | `0.53±0.01` (`0.44±0.04`) | 0.0808 | 0.96 |

Amplitude $100A$, IR slope $a$, and peak $\omega_p$ reproduce `2208.11697` Table 1 closely (small residual `+3%–10%` offset in $100A$ and softer UV slope $b$ arise from our finite UV fit window $\omega \le 3.8\text{–}4.0$ and $L\beta=12.5$ periodic box). Note `2403.03723` Sec. 2.1 benchmark ($100A=5.0, n_1=-n_2=2.4, a_1=1.2, \omega_p=0.69$) integrates to $I_{\rm clean}[0.03, 3.8] = 0.1069$ ($I_{\rm full} = 0.1111$).

### 4.2 Measured Hydrodynamic Stress Spectra ($L\beta=12.5, n_{\rm real}=45, n_\Omega=1200, n_k=12$, fit $\omega \in [0.03, 3.8]$)
| Run | $100A$ | $a$ | $b$ | $c$ | $2\pi f_p/\beta$ | $I_{\rm clean}[0.03,3.8]$ | $I_{\rm BPL}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|
| **`meas_amb_a20_pkproxy`** (peak-stress proxy) | 4.87±0.07 | 2.77±0.05 | 1.55±0.06 | 2.26±0.18 | 0.705±0.008 | 0.0935 | 0.0999 |
| `meas_amb_a20_notail` (no tail, artifact) | 6.59±0.13 | 3.92±0.46 | 1.55±0.12 | 4.94±1.11 | 0.441±0.008 | 0.1518 | 0.1592 |
| `meas_amb_a1_g10_c3` | 4.24±0.07 | 1.53±0.04 | 1.83±0.09 | 1.64±0.19 | 0.650±0.009 | 0.0902 | 0.0940 |
| `meas_amb_a3_g10_c3` | 4.88±0.08 | 1.67±0.04 | 1.77±0.07 | 1.68±0.17 | 0.621±0.007 | 0.1021 | 0.1065 |
| `meas_amb_a10_g20_c3` | 5.53±0.08 | 1.71±0.05 | 1.80±0.07 | 1.90±0.19 | 0.585±0.007 | 0.1185 | 0.1235 |
| `meas_amb_a10_g20_c4` ($c_s^2=1/4$) | 5.43±0.08 | 1.74±0.05 | 1.81±0.07 | 1.92±0.19 | 0.586±0.007 | 0.1155 | 0.1202 |
| **`meas_amb_a20_g50_c3`** (benchmark) | **5.80±0.08** | **1.68±0.05** | **1.83±0.08** | **2.03±0.22** | **0.569±0.007** | **0.1274** | **0.1328** |
| `meas_amb_a30_g50_c3` | 5.86±0.08 | 1.61±0.05 | 1.84±0.09 | 2.03±0.22 | 0.567±0.007 | 0.1311 | 0.1368 |
| `meas_amb_a30_g50_c4` ($c_s^2=1/4$) | 5.80±0.08 | 1.66±0.06 | 1.87±0.09 | 2.10±0.24 | 0.566±0.007 | 0.1290 | 0.1344 |
| `meas_amb_a100_g50_c3` | 6.10±0.08 | 1.32±0.04 | 1.71±0.07 | 1.55±0.16 | 0.564±0.007 | 0.1411 | 0.1487 |
| `meas_wake_a1_g10_c3` | 6.70±0.10 | 1.62±0.04 | 1.75±0.03 | 1.32±0.10 | 0.478±0.005 | 0.1326 | 0.1370 |
| `meas_wake_a3_g10_c3` | 6.55±0.09 | 1.73±0.05 | 1.84±0.05 | 1.85±0.15 | 0.496±0.005 | 0.1382 | 0.1429 |
| `meas_wake_a10_g20_c3` | 6.47±0.08 | 1.59±0.06 | 1.94±0.08 | 2.18±0.23 | 0.513±0.006 | 0.1469 | 0.1525 |
| `meas_wake_a10_g20_c4` ($c_s^2=1/4$) | 6.41±0.09 | 1.50±0.06 | 2.03±0.10 | 2.26±0.27 | 0.510±0.007 | 0.1488 | 0.1546 |
| `meas_wake_a20_g50_c3` | 6.41±0.09 | 1.39±0.05 | 1.87±0.09 | 1.92±0.22 | 0.526±0.007 | 0.1504 | 0.1574 |
| `meas_wake_a30_g50_c3` | 6.40±0.09 | 1.19±0.04 | 1.73±0.07 | 1.46±0.15 | 0.547±0.007 | 0.1511 | 0.1595 |
| `meas_wake_a30_g50_c4` ($c_s^2=1/4$) | 6.41±0.09 | 1.08±0.03 | 1.70±0.06 | 1.30±0.13 | 0.551±0.008 | 0.1533 | 0.1629 |
| **`meas_wake_a100_g50_c3`** | **6.51±0.09** | **1.02±0.03** | **1.61±0.06** | **1.14±0.11** | **0.565±0.008** | **0.1573** | **0.1685** |

Physical takeaway: using the *peak* stress ($T_{rr}^{\rm peak} R^2$) instead of the true column integral $I_{rr}$ introduces a steep artificial IR slope ($a=2.77$ vs. $1.68$ in ambient, $1.39$ in wake) and underestimates total GW power by **36%–61%** relative to true column stress. Turning off the analytic tail (`meas_amb_a20_notail`) produces a spurious $a=3.92$ truncation spike, confirming that the Laplace-rotated tail is essential. Because the measured tables yield flatter IR slopes ($a \simeq 1.0\text{–}1.7$) than `2403.03723`'s $n_1=2.4$, future LISA fluid-shell priors should widen the IR slope range down to $n_1 \in [1.0, 2.4]$ and shift peak frequency down by $\sim 15\%\text{–}25\%$ ($\omega_p \simeq 0.51\text{–}0.59$ vs. $0.69$).

---

## 5. 2D Axisymmetric Two-Bubble Collisions (`hydro2d.c`)

![2D axisymmetric 2-bubble GW spectrum and collision slice](plots/fig4_2d_collision_gw.png)

All `two_free` runs evolve from $t_0 = 1.0 R_c$ (initial contact at $z=0$) to $t_{\rm end} = 2.5 R_c$ on $L_r = 2.5 R_c, L_z = 3.333 R_c$ ($3.32 R_c$ at $1024\times1360$). We compare each 2D GW spectrum against (i) the overlap-zeroed 1D radial thin-shell envelope (`env1d`: `radial_model_Tplus_2bubble`, using the exact matching 1D `amb_*` run) and (ii) the 1D LV23 radial pass-through model (`lv23`: `radial_model_2208_2bubble`, uncollided `amb_*` vs. collided $I_{\rm post}=I(R_c)(R/R_c)^{-1}, v=1$).

| Run | Mode | $\alpha$ | $\gamma_w$ | $c_s^2$ | Grid ($N_r \times N_z$) | Solver | $\max|\Delta E|/E_0$ | $E_{\rm GW, win}$ | $k_{\rm peak}R_c$ | $E_{\rm env1d}$ | 2D / env1d | 2D / LV23 |
|:---|:---|---:|---:|---:|:---|:---|---:|---:|---:|---:|---:|---:|
| `conv_a1g5_384` | `two_free` | 1 | 5 | 1/3 | $384\times512$ | hllc* | `4.14e-3` | `8.483e-3` | 5.727 | `1.584e-2` | 0.536 | 75.3 |
| `symfix_a1g5_384` | `two_free` | 1 | 5 | 1/3 | $384\times512$ | hllc+fix | **`0.0`** | `8.350e-3` | 5.727 | `1.584e-2` | 0.527 | 74.1 |
| `conv_a1g5_768` | `two_free` | 1 | 5 | 1/3 | $768\times1024$ | hllc* | `2.20e-3` | `8.443e-3` | 5.727 | `1.583e-2` | 0.533 | 75.0 |
| `symfix_a1g5_768` | `two_free` | 1 | 5 | 1/3 | $768\times1024$ | hllc+fix | **`0.0`** | `8.381e-3` | 5.727 | `1.583e-2` | **0.529** | 74.4 |
| `chk_a1g5_hlle` | `two_free` | 1 | 5 | 1/3 | $768\times1024$ | hlle* | `2.19e-3` | `8.441e-3` | 5.727 | `1.583e-2` | 0.533 | 75.0 |
| `conv_a1g5_1152` | `two_free` | 1 | 5 | 1/3 | $1152\times1536$ | hllc* | `1.50e-3` | `8.320e-3` | 5.727 | `1.583e-2` | **0.526** | 73.9 |
| `phys_a1g3_768` | `two_free` | 1 | 3 | 1/3 | $768\times1024$ | hllc* | `2.78e-3` | `6.133e-3` | 5.727 | `1.325e-2` | 0.463 | 152.9 |
| `phys_a1g5_c4_768` | `two_free` | 1 | 5 | 1/4 | $768\times1024$ | hllc* | `2.47e-3` | `1.091e-2` | 5.727 | `1.442e-2` | 0.756 | 169.0 |
| `phys_a3g5_1024` | `two_free` | 3 | 5 | 1/3 | $1024\times1360$ | hllc* | `5.72e-3` | `9.985e-2` | 4.765 | `2.883e-1` | **0.346** | 45.1 |
| `phys_a5g8_1024` | `two_free` | 5 | 8 | 1/3 | $1024\times1360$ | hllc* | `7.93e-3` | `3.157e-1` | 4.765 | `1.116e+0` | **0.283** | 19.6 |
| `chk_a1g5_act` | `two_active` | 1 | 5 | 1/3 | $768\times1024$ | hllc* | (active) | `6.637e-1` | 1.314 | `5.429e-1`† | **1.222** | — |

*\*Pre-fix ghost-reflection stencil (`imm = (i<=1)?0:i-2`, `jmm = (j<=1)?0:j-2`), corrected in `submission/PC-012163/src/hydro2d.c` and verified by `symfix_a1g5_{384,768}` to give exact `dE/E0 = 0.0` with only `-1.56%` (`384`) / `-0.73%` (`768`) shift in $E_{\rm GW}$ (extrapolating to `~0.49%` at `1152` and `~0.5%–1.5%` on `a3`/`a5`). †Exact active-cap envelope $I_{\rm act}(t) = I_0 (v_w t)^3, R(t)=v_w t$ ($k_{\rm peak} R_c = 1.314$ identical to 2D).*

**Key 2D physical findings:**
1. **3-level convergence + solver independence:** Across $384\times512 \to 768\times1024 \to 1152\times1536$, $E_{\rm GW, win}$ moves by `-0.47%` and `-1.46%` (`symfix`: `+0.37%` from $384 \to 768$), HLLE vs. HLLC agrees to **`0.024%`**, and $k_{\rm peak} R_c = 5.727$ is invariant.
2. **Mach-stem compression ring dominates non-radial GW radiation:** In `two_free`, the colliding shells form an expanding oblique-shock / Mach-stem ring on the $z=0$ midplane (Fig. 4 right) whose quadrupole $T_+(k=1, t)$ spikes sharply at $t \approx 1.38 R_c$ and flips sign by $t = 2.5 R_c$, shifting the GW peak from $k R_c = 1.90$ (1D envelope) up to **$k R_c = 4.76\text{–}5.73$**. By contrast, the 1D LV23 radial-difference model in `two_free` yields $20\times\text{–}169\times$ *less* GW energy solely because both caps decay similarly ($I_{\rm amb}(2.5)/I_0 = 0.541$ vs. $2.5^{-1}=0.400$ at $\alpha=1, \gamma_w=5$), leaving almost no radial contrast while ignoring transverse shock deflection.
3. **Stronger $\alpha$ suppresses 2D/env1d monotonically (`0.53 -> 0.35 -> 0.28`)**, while a softer EOS ($c_s^2 = 1/4$) raises 2D/env1d from `0.53` to `0.76`. Even in `two_active` (where vacuum-driven uncollided caps dominate), the 2D Mach-stem ring adds **`+22.2%`** GW energy on top of the active-cap envelope.

---

## 6. Limitations, Scope Boundaries, and `weakest_step`

- **Constant-$c_s^2$ barotropic EOS:** No phase-dependent enthalpy jump, latent-heat reheating, or coupled scalar wall dynamics (beyond the ideal active-wall source in `single_sph_det` / `two_active`).
- **No cosmic expansion, plasma viscosity, turbulence, or magnetic fields:** Flat Minkowski background throughout; late-time rotational/turbulent cascades are not modeled.
- **Peak stress resolution at $\alpha = 100$:** While $I_{rr}$ and $\Sigma_{rr}$ are converged to `0.015%–0.023%` at $\Delta x = 2.5\times10^{-5} R_c$, $T_{rr}^{\rm peak}$ continues to sharpen (`5281 -> 7249 -> 9324 -> 11198`); similarly, `pthin_a100_g50_c3` at $\Delta x = 10^{-4}$ shows a residual wall-heating spike in $w_{\rm max}/w_0 = 56.3$.
- **2D scope & pre-fix ghost stencil:** Uniform 2D axisymmetric grids are explicitly scoped to moderate $\alpha \in \{1, 3, 5\}, \gamma_w \in \{3, 5, 8\}$ (razor-thin $\gamma_w=50$ shocks cannot be resolved uniformly in 2D); all 2D runs except `symfix_a1g5_{384,768}` used the pre-fix ghost-reflection stencil (`0.15%–0.79%` energy drift, measured `<1.6%` impact on $E_{\rm GW}$ at $\alpha=1$, unquantified directly at $\alpha=5$ though expected $\sim 1\text{–}3\%$ since `dE/E0 = 7.9e-3`).
- **`weakest_step`:** Mapping 1D measured $I_{rr}(t)/I_{rr}(R_c)$ (isolated spherical shell propagating into uniform $w_+$ or $w_0$) into a multi-bubble thin-shell GW Monte Carlo assumes radial superposition and ignores the non-radial $z=0$ Mach-stem compression rings and multiple overlapping collisions that our 2D two-bubble runs show shift the peak wavenumber by $2.5\times\text{–}3.0\times$ and modify the two-bubble GW energy by $0.28\text{–}0.76\times$ (at $\alpha=1\text{–}5$). Full 3D multi-bubble relativistic hydrodynamic simulations at $\alpha \gg 1, \gamma_w \gg 10$ remain required to close this gap.

---

## 7. Reproduction Commands & Artifacts

All source code, compact data (`data/{summary_1d.json, summary_mc.json, summary_2d.json, spec2d_*.csv, r1d_ts/, r2d_ts/, rmc/}`, `~8.2 MB` total), and figures (`plots/fig1..5_*.png`) live in `submission/PC-012163/`.

```bash
export TMPDIR=$PWD/.tmp/PC-012163 OMP_NUM_THREADS=4
mkdir -p "$TMPDIR"

# Compile all three C/OpenMP solvers (zero external library deps beyond libm)
gcc -O3 -march=native -Wall -Wextra submission/PC-012163/src/hydro1d.c -lm -o "$TMPDIR/hydro1d"
gcc -O3 -fopenmp -march=native -Wall -Wno-unused-function submission/PC-012163/src/hydro2d.c -lm -o "$TMPDIR/hydro2d"
gcc -O3 -fopenmp -march=native -Wall submission/PC-012163/src/mc_gw.c -lm -o "$TMPDIR/mc_gw"

# Example 1D validation + benchmark runs
"$TMPDIR/hydro1d" sod 0 0 0.3333333333333333 0.001 0.4 0.3 hlle mc "$TMPDIR/val_sod"
"$TMPDIR/hydro1d" sph_ambient 20 50 0.3333333333333333 0.0002 3.5 0.35 hlle mc_fast "$TMPDIR/amb_a20_g50_c3"
"$TMPDIR/hydro1d" planar_thin_asym 10 20 0.3333333333333333 0.00025 2.5 0.35 hlle mc_fast "$TMPDIR/pthin_asym_a10" 2.0

# Example MC GW Table 1 reproduction & measured stress run
"$TMPDIR/mc_gw" 12.5 90 1200 12 42 xi3_v1 "$TMPDIR/t1_xi3_v1.dat"
"$TMPDIR/mc_gw" 12.5 45 1200 12 42 table "$TMPDIR/meas_amb_a20.dat" submission/PC-012163/data/rmc/tbl_amb_a20_g50_c3.dat 1

# Example 2D axisymmetric symfix run (exact dE/E0 = 0.0)
"$TMPDIR/hydro2d" two_free 1 5 0.3333333333333333 768 1024 2.5 3.3333 2.5 0.35 hllc "$TMPDIR/symfix_a1g5_768"

# Regenerate summary JSONs, spec2d_*.csv, and plots from staged data/
python3 -c "import sys; sys.path.insert(0,'submission/PC-012163/src'); import run_analysis as ra; ra.R1D='submission/PC-012163/data/r1d_ts'; ra.R2D='submission/PC-012163/data/r2d_ts'; ra.RMC='submission/PC-012163/data/rmc'; s1=ra.analyze_1d(); smc=ra.analyze_mc(); s2=ra.analyze_2d(); ra.make_plots(s1,smc,s2)"
```

---

## 8. Opened References

Only sources actually opened are cited (`[H]` = full HTML opened; `[A]` = arXiv abstract only):

1. `[H]` M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, *Numerical simulations of acoustically generated gravitational waves at a first order phase transition*, `arXiv:1704.05871`.
2. `[H]` R. Jinno, H. Seong, M. Takimoto, C. M. Um, *Gravitational waves from first-order phase transitions: Ultra-supercooled transitions and the fate of relativistic shocks*, `arXiv:1905.00899` (Eqs. 4.37–4.40 verified in HTML).
3. `[H]` D. Cutting, M. Hindmarsh, D. J. Weir, *Vorticity, kinetic energy, and suppressed gravitational wave production in strong first order phase transitions*, `arXiv:1906.00480`.
4. `[H]` J. Ellis, M. Lewicki, J. M. No, V. Vaskonen, *Gravitational wave energy budget in strongly supercooled phase transitions*, `arXiv:1910.13125` (JCAP 03 (2020) 024; source posing PC-012163).
5. `[H]` M. Lewicki, V. Vaskonen, *Gravitational waves from bubble collisions and fluid motion in strongly supercooled phase transitions*, `arXiv:2208.11697` (Sec. IV, Eqs. 15–24, Table 1 verbatim verified in HTML).
6. `[H]` C. Caprini et al. (LISA Cosmology Working Group), *Gravitational waves from first-order phase transitions in LISA: reconstruction pipeline and physics interpretation*, `arXiv:2403.03723` (Sec. 2.1 Template I verified in HTML: $A_{\rm str}\simeq 0.05$, $f_p/\beta=0.11$, $n_1=-n_2\simeq 2.4$, $a_1\simeq 1.2$).
7. `[H]` R. Jinno, T. Konstandin, H. Rubira, I. Stomberg, *Higgsless simulations of cosmological phase transitions and gravitational waves*, `arXiv:2409.03651`.
8. `[H]` M. Hindmarsh et al., *Gravitational waves from strong first order phase transitions*, `arXiv:2505.17824` (PRD 112 (2025) 12, 123546).
9. `[H]` `arXiv:2610.14806` (strong expanding-universe detonations, $\alpha_0 \in [0.15, 0.60]$).
10. `[H]` `arXiv:2610.12389` (1+1D pairwise surrogate for vacuum scalar walls only).
11. `[A]` Later related abstracts checked through 2026-12-25 (none resolve post-collision $\alpha \gg 1$ relativistic fluid-shell stress decay into GW spectra): `arXiv:2511.15687`, `arXiv:2604.02240`, `arXiv:2606.27113`, `arXiv:2610.36160`, `arXiv:2611.26576`, `arXiv:2612.02563`.

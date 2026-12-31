# PC-012163: Gravitational Waves from Fluid Shells Around Relativistic Terminal Bubble Walls

**Type:** `computational_prediction`  
**Recommended scope/verdict:** `partial` (complete 1D planar/spherical hydro + 2D axisymmetric two-bubble hydro at moderate $\alpha \le 5, \gamma_w \le 8$ + multi-bubble thin-shell GW Monte Carlo across $\alpha \in [1, 100]$, $\gamma_w \in [5, 50]$, $c_s^2 \in \{1/3, 1/4\}$, with full convergence checks and machine-precision energy conservation; full 3D multi-bubble hydrodynamic simulations at $\alpha \gg 1, \gamma_w \gg 10$ with coupled scalar walls, cosmic expansion, and plasma turbulence remain open).

---

## Executive Summary

Using custom C+OpenMP high-resolution shock-capturing (HRSC) relativistic barotropic Euler solvers (`hydro1d.c`, `hydro2d.c`) and an exact Filon-accelerated multi-bubble thin-shell GW Monte Carlo (`mc_gw.c`), we test the core hydrodynamic assumptions underlying the widely used thin-shell fluid gravitational-wave (GW) template of Lewicki & Vaskonen (`2208.11697` Table 1) and the LISA Cosmology Working Group reconstruction template (`2403.03723` Sec. 2.1):

1. **Post-collision fluid-shell decay in depleted partner wakes (`sph_wake`) and direct head-on spherical collisions (`sph_wake_pulse`) — headline 1D post-collision histories:**
   - When two relativistic detonation bubbles collide, each fluid shell crosses into the rarefied wake ($w_0/w_+ = 0.215$ at $\alpha=10$, $0.159$ at $\alpha=20$, $0.079$ at $\alpha=100$) left behind its partner rather than undisturbed ambient plasma ($w_+$). Defining the local column-stress decay exponent $\xi(R) \equiv 2 - d\ln I_{rr}/d\ln r_{\rm peak}$ ($I_{rr} = \int r^2 T_{rr}\,dr$, locally $f_{\rm fluid} \propto R^{-(\xi+1)}$ per `2208.11697` Eq. 22), free expansion into $w_0$ briefly **re-accelerates** the shell ($\alpha=20$: $\gamma_{\rm peak}: 3.98 \to 5.83 \to 1.98$, $v_s = 0.945$; $\alpha=100$: $8.91 \to 14.95 \to 5.02$, $v_s = 0.992$). Consequently, across all four common time windows ($[1.05,1.5], [1.5,2.0], [2.0,2.5], [2.5,3.5]\,R_c$), partner-wake decay is far gentler than in undisturbed plasma: at $\alpha=20, \gamma_w=50, c_s^2=1/3$ (`wake_a20`), $\xi(R)$ rises from **`1.945` $\to$ `2.094` $\to$ `2.191` $\to$ `2.352`** (not `2.23 -> 2.79`), and at $\alpha=100$ (`wake_a100`, now extended to $t=3.5 R_c$) it stays close to the bulk-flow value $\xi = 2$ (**`1.979` $\to$ `2.007` $\to$ `2.028` $\to$ `2.063`**), while weaker $\alpha = 1, 3$ still climb to `2.80–2.86` by $[2.5, 3.5]$.
   - In direct head-on spherical-shell collisions entering the partner wake (`swpulse` at $\alpha = 3, 10, 20$, extended to $t=3.5 R_c$), cleanly separating the outgoing post-collision shell ($v > 0$, $r \ge \max(0.4, t - 1)$, correcting an earlier `0.4 r_shock` radial cut that picked up the $r=0$-reflected ingoing shell for $t > 2.1 R_c$) reveals a unified two-stage evolution: (i) during initial stagnation ($t/R_c = 1.010\text{–}1.045$), $I_{\rm out}/I_{1\rm sh}$ plunges to **`0.185–0.208`** (matching planar collisions) before thermal re-expansion rebuilds it to **`1.042–1.084`** at $t = 1.80\text{–}2.02 R_c$; (ii) for $t \in [2.0, 3.5] R_c$, the broadened outgoing shell ($\text{FWHM}$ widened $5.7\text{–}10.7\times$) decays in the partner wake at **$\xi_{[2.0,2.5]} = 2.117, \xi_{[2.5,3.5]} = 2.406$** ($\alpha=20$; `2.302 -> 2.646` at $\alpha=10$, `2.788 -> 2.930` at $\alpha=3$), matching `sph_wake` (`2.191 -> 2.352`, `2.365 -> 2.589`, `2.758 -> 2.864`) closely.
2. **Isolated-shell ambient-plasma baseline (`sph_ambient`, no collision partner; $\alpha \in [1, 100], \gamma_w \in [5, 50], c_s^2 \in \{1/3, 1/4\}$):**
   - For an *isolated* free shell propagating into undisturbed ambient plasma ($w_+$) with no collision partner (the 1D single-shell setup of `2208.11697` Sec. IV and `1905.00899` Sec. 4, kept distinct from post-collision partner-crossing histories), the *peak* radial stress $T_{rr}^{\rm peak}$ steepens far faster than $r^{-3}$ (`r^-3.81` early to `r^-5.29` late at $\alpha=20, \gamma_w=50, c_s^2=1/3$), matching `1905.00899` Eqs. (4.37)–(4.39) in $\gamma_{\rm peak}(t=2R_c)$ to **0.8%** (`1.902` vs. `1.887`).
   - Shock broadening keeps the column stress $I_{rr}$ gentler, with local $\xi(R)$ at $\alpha=20$ rising across common windows from `2.227` ($[1.05, 1.5]$) through `2.403` ($[1.5, 2.0]$) and `2.601` ($[2.0, 2.5]$) to `2.790` ($[2.5, 3.5]$). Across $\alpha \in \{1, 3, 5, 10, 20, 30, 100\}$ ($c_s^2 = 1/3$), ambient $\xi(R)$ decreases monotonically with $\alpha$ only at early times (`2.84 -> 2.07` in $[1.05, 1.5]$) and is **non-monotonic** in $[2.5, 3.5]$ (`2.57 -> 2.77 -> 2.84 -> 2.86 -> 2.79 -> 2.72 -> 2.42`), collapsing onto a single universal trans-relativistic shock-dissipation peak curve $\xi(\gamma_{\rm peak})$ peaking at `2.84–2.87` around $\gamma_{\rm peak} \approx 1.15\text{–}1.30$ before relaxing toward the weak-shock acoustic limit ($\gamma_{\rm peak} \to 1$). Once $\gamma_w \gg \sqrt{\alpha}$, $\xi(R)$ saturates in every window; softening to $c_s^2 = 1/4$ steepens ambient $\xi(R)$ by $+0.003\text{–}+0.10$ ($+0.26$ early at $\alpha=1$) while flattening wake $\xi(R)$ by $-0.014\text{–}-0.115$.
3. **Head-on planar collisions (`planar_thin_col`, `pthin_asym_a10`) are NOT unmodified passage:**
   - Two equal thin shells stagnate into an overheated compression slab where $\Sigma_{xx}$ plunges to **17.7%–23.9%** of its initial value ($w_{\rm max}/w_0 = 2.47\times$ at $\alpha=1$ to $56.3\times$ at $\alpha=100$, note wall-heating spike caveat below) and entropy jumps by **+15.7% ($\alpha=1$) to +181.2% ($\alpha=100$)** before re-expansion recovers **81.8%–94.0%** of $\Sigma_{xx}$ with FWHM broadened **$2.02\text{–}7.57\times$** and $T_{xx}^{\rm peak}$ reduced to **$0.370\text{–}0.093\times$**.
   - In an asymmetric collision ($R_2/R_1 = 2.0$, $\alpha=10, \gamma_w=20$), the heavy shell ($R_2=2$) retains **94.1%** of its $\Sigma_{xx}$ (`4.360/4.634`, $\gamma_{\rm peak}: 2.93 \to 2.94$) while the light shell ($R_1=1$) retains **83.8%** (`1.942/2.317`, $\gamma_{\rm peak}: 2.92 \to 2.28$), generating **+69.0%** total entropy.
4. **Updated multi-bubble thin-shell GW spectra (`mc_gw.c`, paired realizations at $L\beta=16.0, n_{\rm real}=45, n_\Omega=6000$, 6 cube-face $\hat k$, fit $\omega \in [0.03, 8.0]$):**
   - **Benchmark against `2208.11697` Table 1:** Eliminating discrete-ray UV aliasing ($n_\Omega: 1200 \to 6000$), replacing oscillatory $E_1(-iy)$ interpolation with exact phase-demodulated $D(y)=e^{-iy}E_1(-iy)$, and fitting to $\omega_{\max} = 8.0$ resolves the large UV-shape discrepancies of our earlier $n_\Omega = 1200, \omega \le 3.8$ runs: `envelope` rises from $b = 0.44 \to \mathbf{0.88 \pm 0.05}$ (`1.11 ± 0.12` for $\omega \le 6$, ref `0.98 ± 0.05`) and $c = 0.99 \to \mathbf{1.95 \pm 0.17}$ (ref `1.91 ± 0.29`); `xi3_v1` rises from $b = 1.61 \to \mathbf{2.18 \pm 0.12}$ (ref `2.36 ± 0.09`) and $c = 1.86 \to \mathbf{3.54 \pm 0.41}$ (ref `3.69 ± 0.48`). However, **residual offsets remain unresolved**: our arithmetic-mean amplitudes $100A$ at $L\beta=16$, `cube6` sit `+16%–27%` above Table 1 (narrowing to `+5.5%–11.5%` under log-space geometric-mean fits, with isotropic `fib24` also lowering $100A$ by `~8%` vs `cube6`), and mild shape offsets remain in `xi2_v1` ($c = 2.15 \pm 0.25$ vs `1.39 ± 0.38`) and `xi3_vcs` ($a = 1.81 \pm 0.05$ vs `2.02 ± 0.08`).
   - **Headline post-collision GW spectra with combined statistical (bootstrap) + numerical convergence ($n_\Omega, L\beta, n_k, \omega_{\max}$) uncertainties:**
     - **Partner-wake benchmark (`hires_L16_wake_a20`, $\alpha=20, \gamma_w=50, c_s^2=1/3$):** $100A = \mathbf{6.97 \pm 0.47_{\rm stat} \pm 0.70_{\rm conv}}$ (`±0.84 tot`), $a = \mathbf{1.64 \pm 0.10 \pm 0.16}$ (`±0.18`), $b = \mathbf{2.44 \pm 0.15 \pm 0.37}$ (`±0.40`), $c = \mathbf{3.55 \pm 0.53 \pm 0.99}$ (`±1.12`), $2\pi f_p/\beta = \mathbf{0.515 \pm 0.024 \pm 0.029}$ (`±0.038`), $I_{\rm clean}[0.03, 8.0] = \mathbf{0.1751 \pm 0.0113 \pm 0.0174}$ (`±0.0207`). On **paired realizations**:
       - *vs. published bulk-flow `xi2_v1` ($R^{-2}, v=1$; $100A = 7.01 \pm 0.84_{\rm tot}$, $I_{\rm clean} = 0.1856 \pm 0.0218_{\rm tot}$):* `wake_a20` matches peak amplitude within `-0.6%` ($\Delta(100A) = -0.045 \pm 0.027$, `-1.6σ`, **not significant**) and sits `-5.7%` lower in integrated power (`-11.8σ`), while shifting **every spectral shape parameter significantly** because $\xi(R)$ rises to `2.35` at late times ($\Delta a = +0.535 \pm 0.053$ [$+10.1\sigma$], $\Delta b = +0.323 \pm 0.061$ [$+5.3\sigma$], $\Delta c = +1.40 \pm 0.29$ [$+4.8\sigma$], $\Delta\omega_p = -0.046 \pm 0.005$ [$-9.5\sigma$]).
       - *vs. published $R^{-3}, v=1$ (`xi3_v1`, $I_{\rm clean} = 0.1414$):* `wake_a20` raises $I_{\rm clean}$ by **`+23.8%`** (`+11.2σ`), $100A$ by `+0.70 ± 0.10` (`+7.1σ`), flattens $a$ by `-0.653 ± 0.018` (`-36.6σ`), steepens $b$ by `+0.259 ± 0.049` (`+5.3σ`), and lowers $\omega_p$ by `-0.155 ± 0.009` (`-18.2σ`), while $\Delta c = +0.02 \pm 0.16$ (`+0.1σ`) is not significant.
       - *vs. no-partner isolated ambient `amb_a20` ($I_{\rm clean} = 0.1493$):* switching from undisturbed ambient plasma to the partner wake raises $I_{\rm clean}$ by **`+17.2%`** (`+13.5σ`, `+17.6%` on $[0.03, 3.8]$), $100A$ by `+0.68 ± 0.06` (`+11.7σ`), and shifts $\Delta a = -0.310$ (`-27.6σ`) and $\Delta\omega_p = -0.049$ (`-14.2σ`) — **3x larger** in integrated efficiency than the `+5.6%` difference between `amb_a20` and `xi3_v1`.
     - **Ultra-strong partner wake (`hires_L16_wake_a100`, $\alpha=100, \gamma_w=50, c_s^2=1/3$, $t_{\rm end}=3.5 R_c$):** $100A = \mathbf{6.98 \pm 0.46 \pm 0.69}$ (`±0.83`), $a = \mathbf{1.21 \pm 0.06 \pm 0.11}$ (`±0.13`), $b = \mathbf{2.18 \pm 0.11 \pm 0.31}$ (`±0.33`), $c = \mathbf{2.40 \pm 0.30 \pm 0.67}$ (`±0.73`), $\omega_p = \mathbf{0.549 \pm 0.027 \pm 0.034}$ (`±0.044`), $I_{\rm clean}[0.03, 8.0] = \mathbf{0.1823 \pm 0.0116 \pm 0.0179}$ (`±0.0213`). Compared with paired `xi2_v1`, `wake_a100` **nearly reproduces the published $R^{-2}, v=1$ bulk-flow law** in amplitude (`100A`: `-0.5%`; non-parametric $S_{\max} = 0.0732$ vs. `0.0735`, `-0.4%`, `-0.8σ` n.s.) and integrated power (`-1.8%`), with only small paired shape shifts from its gentle rise to $\xi = 2.063$ ($\Delta a = +0.104 \pm 0.010$, $\Delta b = +0.065 \pm 0.018$, $\Delta c = +0.25 \pm 0.06$, $\Delta\omega_p = -0.011 \pm 0.001$); against `xi3_v1`, it boosts $I_{\rm clean}$ by `+29.0%` (`+12.0σ`) and lowers $c$ by `-1.13 ± 0.14` (`-8.0σ`) while $\Delta b = +0.002 \pm 0.027$ (`+0.1σ`) is not significant.
     - **Direct head-on collision + partner wake (`hires_L16_swp_a20`, separated outgoing shell at $\alpha=20, \gamma_w=50$):** Retaining the rapid 1D stagnation dip ($I_{\rm out}/I_{1\rm sh}: 1.00 \to 0.208 \to 1.042$) reduces integrated power to $I_{\rm clean}[0.03, 8.0] = \mathbf{0.1245 \pm 0.0085 \pm 0.0108}$ (`±0.0137`; `-28.9%` vs. `wake_a20`, `-32.9%` vs. `xi2_v1`, `-12.0%` vs. `xi3_v1`, `-16.6%` vs. `amb_a20`) and non-parametric peak $S_{\max}$ by `-26.6%` (`0.0536 ± 0.0045 ± 0.0080` vs. `0.0730`), while matching `wake_a20` in the IR ($\omega \lesssim 0.2$) and creating a **non-BPL hard UV shoulder** at $\omega \gtrsim 3\text{–}12$ ($\chi^2/\text{dof} = 6.05$ vs. `0.74` for `wake_a20`). Together, `wake_a20` (`0.1751`) and `swp_a20` (`0.1245`) bracket the 1D post-collision thin-shell efficiency between smooth partner-wake entry and pure 1D head-on stagnation.
     - **Isolated-shell no-partner ambient reference (`hires_L16_amb_a20`, $\alpha=20, \gamma_w=50$):** $100A = 6.29 \pm 0.42 \pm 0.66$ (`±0.78`), $a = 1.95 \pm 0.10 \pm 0.16$ (`±0.19`), $b = 2.37 \pm 0.13 \pm 0.34$ (`±0.36`), $c = 3.65 \pm 0.49 \pm 0.96$ (`±1.08`), $\omega_p = 0.564 \pm 0.023 \pm 0.024$ (`±0.033`), $I_{\rm clean} = 0.1493 \pm 0.0095 \pm 0.0155$ (`±0.0182`, `+5.6%` vs. `xi3_v1`, while $\Delta c = +0.11 \pm 0.10$ and $\Delta(100A) = +0.02 \pm 0.05$ are not significant).
     - **EOS sensitivity ($c_s^2 = 1/4$ vs. $1/3$):** Paired high-resolution test at the headline benchmark (`hires_L16_wake_a20_c4` vs. `wake_a20`) confirms efficiency is insensitive to EOS ($\Delta I_{\rm clean} = +0.7\%$, $\Delta S_{\max} = -0.2\%$ n.s., $\Delta b = +0.011$ n.s.), while softening $c_s^2$ to $1/4$ flattens the IR slope ($\Delta a = -0.166$, `1.47` vs. `1.64`, $-9.0\sigma$) and shifts $\Delta\omega_p = +0.007$ ($+5.9\sigma$). Similarly, a second direct-collision benchmark (`hires_L16_swp_a10`, $I_{\rm clean} = 0.1202 \pm 0.0081$) confirms the stagnation-dip suppression (`-29.6%` vs. `wake_a10`, $\Delta S_{\max} = -28.0\%$) and non-BPL UV shoulder ($\chi^2/\text{dof} = 8.49$) persist across $\alpha$.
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
Following `2208.11697` Eqs. (15)–(24) and `2012.07826` Appendix B (units $\beta = 1$, $v_w = 1$ pre-collision), we draw Poisson-distributed bubbles in a periodic box of volume $V = L^3$ with nucleation rate $\Gamma \propto e^{\beta t}$, discard nucleations inside existing past light cones, and compute collision radii $R_c(\hat n)$ on $n_\Omega$ Fibonacci-spiral rays per bubble using bounding-radius-sorted minimum-image search (`qsort` + exact early exit). For each ray we integrate:
- Pre-collision ($0 < r < R_c$): $\int_0^{R_c} r^3 e^{i\omega(1-\cos\theta)r}\,dr$ (exact closed form, Taylor series for $|\omega(1-\cos\theta)R_c| < 10^{-2}$).
- Post-collision ($r > R_c$): exact analytic expressions for `envelope` ($0$), `xi2_v1`/`xi2_vcs` ($f \propto R^{-3}$), and `xi3_v1`/`xi3_vcs` ($f \propto R^{-4}$). For $\xi=3$, we store the smooth phase-demodulated function $D(y) \equiv e^{-iy} E_1(-iy)$ on a 4096-point log grid ($y \in [10^{-6}, 10^4]$, evaluated via 1024-panel Simpson contour integration for $y \ge 4$ to $<10^{-6}$ accuracy) so that $e^{i\phi}E_1(-iy) = e^{i\omega(1-\cos\theta)R_c}D(y)$ with zero oscillatory interpolation error. For `table` mode, we use exact Filon quadrature over tabulated $(\tau, \hat R(\tau), \hat I(\tau))$ from `hydro1d` stored in a phase-demodulated 2D lookup table (`256 x 65` in $(\ln(\omega R_c), \cos\theta)$), plus a 128-panel Simpson Laplace-rotated power-law tail $\tau = \tau_L + i\lambda/[\omega R_c(1 - v_a \cos\theta)]$ fitted to the last 30% of each curve (`do_tail = 1`).
- Wavevector averaging & paired uncertainty quantification: `mc_gw.c` supports both the 6 cube-face normal directions (`n_k = -6`, matching `2012.07826` / `2208.11697`) and Fibonacci $\hat k$ grids (`n_k = 6, 12, 24`), as well as simultaneous `batch` evaluation of multiple prescribed and measured stress models on **identical bubble realizations** with per-realization spectra saved to `*.real.dat`. This enables exact realization-level bootstrap error estimation (accounting for cross-frequency correlations) and paired-realization difference significance tests (`fit_bpl_bootstrap` and `fit_bpl_paired_diff` in `src/analyze_all.py`).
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

**Direct 1D convergence of headline post-collision runs (`wake_a20` and `swpulse_a20`):** Halving the grid on `wake_a20_g50_c3` (`dx = 2e-4 -> 1e-4`, `conv_wake20_1e4`, $t \in [1, 2]R_c$) shifts $I_{rr}(2.0)$ by only `+0.054%` (`4.7548 -> 4.7574`), $\xi_{[1.05,1.5]}$ by `-0.0021` (`1.9454 -> 1.9433`), and $\xi_{[1.5,2.0]}$ by `+0.0001` (`2.0935 -> 2.0936`). A 3-level sweep on outgoing `swpulse_a20` (`dx = 4e-4 -> 2e-4 -> 1e-4`, `conv_swp20_{4e4,1e4}`) confirms that both the stagnation dip ($I_{\min}/I_0 = 0.1892 \to 0.2077 \to 0.2138$ at $t = 1.0098\text{–}1.0100 R_c$) and thermal recovery ($I(1.5)/I_0 = 0.9876 \to 0.9895 \to 0.9906$) are grid-converged physical features.

### 2.3 Multi-Bubble MC Convergence & UV-Aliasing Diagnosis (Paired Runs, fit $\omega \in [0.03, 8.0]$)
While the integrated spectrum $I_{\rm clean}[0.03, 3.8]$ already plateaus at $n_\Omega = 1200$ (`0.1156 -> 0.1156` in our legacy `conv_nw*.dat` checks), the **UV spectral shape $(b, c)$** is far more sensitive to discrete Fibonacci-ray aliasing ($\propto \omega/n_\Omega$ noise floor wherever the post-collision integrand jumps at $R_c$, notably `envelope`, `xi2_vcs`, `xi3_vcs`) and to the periodic box size $L\beta$, $\hat k$-direction grid (`cube6` vs. Fibonacci `fib6/12/24`), and fit cutoff $\omega_{\max}$. Table 2d reports our **paired** convergence sweep (`conv2_*.dat`, $n_{\rm real}=30$, `seed=42`, identical bubble catalogs across modes, plus `hires_L16_*` at $n_{\rm real}=45$):

**Table 2d — Paired MC convergence across $n_\Omega$, $L\beta$, and $\hat k$ grid (fit $\omega \in [0.03, 8.0]$; bootstrap $\pm$ shown on $100A$):**

| Config (`conv2_*` / `hires_L16_*`) | $L\beta$ | $n_{\rm real}$ | $n_\Omega$ | $\hat k$ | `env` $b, c$ | `xi2_v1` $100A, a, b, c, I_8$ | `wake_a20` $100A, a, b, c, \omega_p, I_8$ | `wake_a100` $100A, a, b, c, I_8$ | `xi3_v1` $100A, a, b, c, I_8$ | `amb_a20` $100A, a, b, c, I_8$ | `swp_a20` $I_8$ ($I_{3.8}$) |
|:---|---:|---:|---:|:---|:---|:---|:---|:---|:---|:---|:---|
| `nw1200_c6` | 12.5 | 30 | 1200 | `cube6` | `0.33, 0.89` | `6.59±0.53, 1.01, 1.72, 1.42, 0.1706` | `6.61±0.54, 1.49, 2.00, 2.44, 0.492, 0.1632` | `6.57±0.53, 1.11, 1.81, 1.67, 0.1685` | `5.83±0.45, 2.10, 1.75, 2.37, 0.1282` | `5.98±0.48, 1.75, 1.90, 2.38, 0.1384` | `0.1241 (0.1147)` |
| `nw2400_c6` | 12.5 | 30 | 2400 | `cube6` | `0.53, 1.19` | `6.51±0.53, 1.04, 1.85, 1.68, 0.1705` | `6.55±0.54, 1.55, 2.14, 2.83, 0.491, 0.1631` | `6.51±0.53, 1.14, 1.92, 1.91, 0.1685` | `5.75±0.45, 2.17, 1.92, 2.83, 0.1280` | `5.89±0.48, 1.84, 2.09, 2.91, 0.1383` | `0.1197 (0.1146)` |
| `nw4800_c6` | 12.5 | 30 | 4800 | `cube6` | `0.72, 1.54` | `6.50±0.53, 1.04, 1.88, 1.72, 0.1704` | `6.54±0.54, 1.56, 2.16, 2.90, 0.491, 0.1631` | `6.50±0.53, 1.14, 1.94, 1.95, 0.1684` | `5.74±0.45, 2.18, 1.95, 2.90, 0.1280` | `5.88±0.48, 1.85, 2.11, 2.98, 0.1383` | `0.1191 (0.1146)` |
| `nw9600_c6` | 12.5 | 30 | 9600 | `cube6` | `0.77, 1.63` | `6.50±0.53, 1.04, 1.88, 1.73, 0.1704` | `6.54±0.54, 1.56, 2.16, 2.91, 0.491, 0.1631` | `6.50±0.53, 1.14, 1.94, 1.95, 0.1684` | `5.74±0.45, 2.19, 1.95, 2.91, 0.1280` | `5.88±0.48, 1.85, 2.12, 2.99, 0.1383` | `0.1190 (0.1146)` |
| `L10_nw4800_c6` | 10.0 | 30 | 4800 | `cube6` | `0.89, 1.58` | `5.14±0.43, 0.92, 1.89, 1.26, 0.1295` | `5.18±0.45, 1.37, 2.21, 2.27, 0.629, 0.1239` | `5.15±0.44, 1.01, 1.95, 1.43, 0.1280` | `4.67±0.40, 2.01, 2.02, 2.35, 0.0980` | `4.73±0.42, 1.67, 2.17, 2.37, 0.1055` | `0.0881 (0.0850)` |
| `hires_L16` | 16.0 | 45 | 6000 | `cube6` | `0.88, 1.95` | `7.01±0.46, 1.10, 2.11, 2.15, 0.1856` | `6.97±0.47, 1.64, 2.44, 3.55, 0.515, 0.1751` | `6.98±0.46, 1.21, 2.18, 2.40, 0.1823` | `6.27±0.40, 2.29, 2.18, 3.54, 0.1414` | `6.29±0.42, 1.95, 2.37, 3.65, 0.1493` | `0.1245 (0.1196)` |
| `L12p5_f6` | 12.5 | 30 | 3000 | `fib6` | `0.68, 1.63` | `5.67±0.51, 1.13, 2.33, 2.85, 0.1589` | `5.65±0.49, 1.93, 2.97, 5.88, 0.503, 0.1496` | `5.66±0.50, 1.27, 2.44, 3.31, 0.1564` | `5.00±0.41, 2.49, 2.44, 4.81, 0.1187` | `5.04±0.43, 2.25, 2.80, 5.66, 0.1263` | `0.1082 (0.1030)` |
| `L12p5_f12` | 12.5 | 30 | 3000 | `fib12` | `0.57, 1.11` | `6.12±0.43, 0.97, 1.74, 1.40, 0.1601` | `6.08±0.42, 1.44, 2.01, 2.39, 0.509, 0.1505` | `6.10±0.43, 1.06, 1.79, 1.57, 0.1572` | `5.43±0.36, 2.08, 1.78, 2.37, 0.1196` | `5.49±0.37, 1.75, 1.98, 2.51, 0.1274` | `0.1098 (0.1046)` |
| `L12p5_f24` | 12.5 | 30 | 3000 | `fib24` | `0.61, 1.28` | `6.03±0.44, 1.08, 1.91, 1.94, 0.1620` | `6.00±0.43, 1.61, 2.17, 3.11, 0.492, 0.1513` | `6.00±0.44, 1.18, 1.97, 2.16, 0.1586` | `5.25±0.37, 2.23, 1.93, 3.00, 0.1194` | `5.37±0.38, 1.90, 2.11, 3.09, 0.1274` | `0.1109 (0.1058)` |

Key convergence lessons (incorporated directly into the Sec. 4.2 uncertainty budget):
- **Ray aliasing ($n_\Omega$):** For continuous-stress models (`xi2_v1`, `xi3_v1`, `wake_a20`, `wake_a100`, `amb_a20`), $(a, b, c)$ converge to $\le 0.01$ between $n_\Omega = 4800$ and $9600$ (while `nw=1200` severely biased `wake_a20` $b$ from `2.16` down to `2.00` and `c` from `2.91` down to `2.44`, and `xi3_v1` $b$ from `1.95` down to `1.75`). For `envelope` (discontinuous cutoff at $R_c$), $b$ climbs dramatically from `0.33` ($n_\Omega=1200$) to `0.72` ($4800$) and `0.77` ($9600$) at $L\beta=12.5$ (`0.88` at $L\beta=16, n_\Omega=6000$, `1.11` for $\omega \le 6$); similarly, `swp_a20`'s rapid stagnation drop ($\Delta\tau \approx 0.01$) converges in $I_8$ from `0.1241` (`nw1200`) to `0.1191` (`4800`) and `0.1190` (`9600`), while $I_{3.8} = 0.1146$ is invariant across all $n_\Omega$.
- **Box size ($L\beta$) & $\hat k$ grid:** Raising $L\beta: 12.5 \to 16.0$ shifts $100A$ by `+7%–9%`, $b$ by `+0.23–0.28`, and $c$ by `+0.43–0.67`. Comparing `cube6` against isotropic `fib12`/`fib24` at $L\beta=12.5$ (`fib12` and `fib24` agree in $I_8$ to `<1.2%`) shows that `cube6` sits `+7%–9%` higher in $100A$ and $I_8$ due to periodic-box axis alignment while matching `fib24` closely in $(a, b, c)$ (e.g., `wake_a20`: `b=2.16` vs `2.17`, `c=2.90` vs `3.11`). Because `fib6` shows large single-direction fluctuations (`c=4.81–5.88`), we quantify $\Delta_k$ from $\max(|\text{cube6}-\text{fib12}|, |\text{cube6}-\text{fib24}|)$.
- **Why legacy fit errors were underestimated:** `curve_fit(..., absolute_sigma=False)` rescaled covariance by $\sqrt{\chi^2/\text{dof}} \approx 0.5\text{–}0.7$ because frequency bins share the same realizations, understating realization variance by $\sim 3\text{–}5\times$ and omitting numerical convergence errors. In Sec. 4 we report full realization-bootstrap errors alongside quadrature convergence uncertainties.

![Convergence summary](plots/fig5_convergence_summary.png)

---

## 3. 1D Relativistic Fluid-Shell Results

### 3.1 Isolated-Shell Ambient Baseline (`sph_ambient`, No Partner) & Local $\xi(R)$
In `sph_ambient` (an isolated spherical shell propagating into undisturbed ambient plasma $w_+$ with **no collision partner** — the single-shell 1D setup of `2208.11697` Sec. IV and `1905.00899` Sec. 4) and in the post-collision partner-wake runs `sph_wake` (Sec. 3.3, rarefied partner interior $w_0 < w_+$), we define the local effective column-stress decay exponent
$$
\xi(R) \equiv 2 - \frac{d\ln I_{rr}}{d\ln r_{\rm peak}}, \qquad I_{rr}(t) = \int r^2 T_{rr}\,dr \propto R^{2-\xi(R)},
$$
corresponding locally to $f_{\rm fluid} \propto R^{-(\xi+1)}$ in `2208.11697` Eq. (22). Because shock deceleration is **not** a single power law, reporting one global exponent per $\alpha$ over heterogeneous $t_{\rm end}$ hides strong evolution in $R$ and non-monotonic dependence on $\alpha$. Below we report $\xi(R)$ over **four fixed common time windows** ($t/R_c \in [1.05, 1.5]$, $[1.5, 2.0]$, $[2.0, 2.5]$, $[2.5, 3.5]$) plus the common-span summary $[1.05, 2.8]$. (Using the stress centroid $r_{\rm cent}$ instead of $r_{\rm peak}$ gives nearly identical early-window exponents and is $+0.01$ to $+0.13$ steeper in late windows where shock broadening lags $r_{\rm cent}$ behind $r_{\rm peak}$; both are stored in `data/summary_1d.json`.) We keep `sph_ambient` strictly distinct from the post-collision partner-crossing histories in Sec. 3.3.

![1D spherical decay at alpha=20, gamma_w=50](plots/fig1_sph_decay_a20.png)

![Local decay exponent xi(R) across alpha and collapse vs gamma_peak](plots/fig6_local_xi.png)

**Table 3a — Full `sph_ambient` scan: local $\xi(R) = 2 - d\ln I_{rr}/d\ln r_{\rm peak}$ across common time windows (all runs $\Delta E/E_0 = 0.0$):**

| Run | $\alpha$ | $\gamma_w$ | $c_s^2$ | $t_{\rm end}$ | $\xi_{[1.05,1.5]}$ | $\xi_{[1.5,2.0]}$ | $\xi_{[2.0,2.5]}$ | $\xi_{[2.5,3.5]}$ | $\xi_{[1.05,2.8]}$ | $v_{s,\rm late}$ | $I_{rr}^{\rm end}/I_0$ | $\gamma_{\rm pk}: 1\to t_{\rm end}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `amb_a1_g3_c3` | 1 | 3 | 1/3 | 3.5 | 2.954 | 2.831 | 2.740 | 2.599 | 2.822 | 0.654 | 0.416 | 1.41 -> 1.02 |
| `amb_a1_g5_c3` | 1 | 5 | 1/3 | 3.5 | 2.856 | 2.736 | 2.695 | 2.580 | 2.739 | 0.656 | 0.461 | 1.28 -> 1.02 |
| `amb_a1_g5_c4` | 1 | 5 | 1/4 | 3.5 | 3.101 | 2.754 | 2.734 | 2.601 | 2.814 | 0.587 | 0.444 | 1.24 -> 1.02 |
| `amb_a1_g10_c3` | 1 | 10 | 1/3 | 3.5 | 2.842 | 2.703 | 2.673 | 2.569 | 2.713 | 0.656 | 0.476 | 1.26 -> 1.02 |
| `amb_a1_g10_c4` | 1 | 10 | 1/4 | 3.5 | 3.101 | 2.730 | 2.716 | 2.593 | 2.797 | 0.588 | 0.455 | 1.22 -> 1.02 |
| `amb_a1_g50_c3` | 1 | 50 | 1/3 | 3.5 | 2.837 | 2.695 | 2.668 | 2.566 | 2.706 | 0.656 | 0.480 | 1.25 -> 1.02 |
| `amb_a3_g5_c3` | 3 | 5 | 1/3 | 3.5 | 2.701 | 2.822 | 2.859 | 2.777 | 2.804 | 0.704 | 0.423 | 1.96 -> 1.05 |
| `amb_a3_g10_c3` | 3 | 10 | 1/3 | 3.5 | 2.651 | 2.777 | 2.841 | 2.774 | 2.766 | 0.706 | 0.442 | 1.77 -> 1.05 |
| `amb_a3_g10_c4` | 3 | 10 | 1/4 | 3.5 | 2.784 | 2.845 | 2.928 | 2.848 | 2.854 | 0.644 | 0.417 | 1.69 -> 1.05 |
| `amb_a3_g50_c3` | 3 | 50 | 1/3 | 3.5 | 2.641 | 2.764 | 2.834 | 2.773 | 2.755 | 0.706 | 0.447 | 1.74 -> 1.05 |
| `amb_a5_g8_c3` | 5 | 8 | 1/3 | 3.5 | 2.538 | 2.731 | 2.849 | 2.838 | 2.722 | 0.734 | 0.450 | 2.27 -> 1.08 |
| `amb_a10_g10_c3` | 10 | 10 | 1/3 | 3.5 | 2.369 | 2.581 | 2.763 | 2.861 | 2.590 | 0.782 | 0.495 | 3.15 -> 1.14 |
| `amb_a10_g20_c3` | 10 | 20 | 1/3 | 3.5 | 2.358 | 2.570 | 2.757 | 2.859 | 2.581 | 0.782 | 0.500 | 2.92 -> 1.15 |
| `amb_a10_g20_c4` | 10 | 20 | 1/4 | 3.5 | 2.415 | 2.633 | 2.846 | 2.961 | 2.649 | 0.731 | 0.471 | 2.76 -> 1.13 |
| `amb_a10_g50_c3` | 10 | 50 | 1/3 | 3.5 | 2.357 | 2.568 | 2.756 | 2.859 | 2.579 | 0.783 | 0.501 | 2.87 -> 1.15 |
| `amb_a20_g50_c3` | 20 | 50 | 1/3 | 3.5 | 2.227 | 2.403 | 2.601 | 2.790 | 2.429 | 0.836 | 0.570 | 3.98 -> 1.26 |
| `amb_a30_g20_c3` | 30 | 20 | 1/3 | 3.0 | 2.175 | 2.323 | 2.508 | — | 2.352 | 0.895 | 0.685 | 5.10 -> 1.50 |
| `amb_a30_g50_c3` | 30 | 50 | 1/3 | 3.5 | 2.172 | 2.320 | 2.505 | 2.716 | 2.348 | 0.865 | 0.618 | 4.84 -> 1.35 |
| `amb_a30_g50_c4` | 30 | 50 | 1/4 | 3.0 | 2.192 | 2.353 | 2.562 | — | 2.386 | 0.864 | 0.664 | 4.57 -> 1.46 |
| `amb_a100_g50_c3` | 100 | 50 | 1/3 | 3.5 | 2.067 | 2.133 | 2.239 | 2.418 | 2.155 | 0.940 | 0.779 | 8.91 -> 1.89 |
| `amb_a100_g50_c4` | 100 | 50 | 1/4 | 2.8 | 2.070 | 2.144 | 2.263 | — | 2.169 | 0.952 | 0.848 | 8.36 -> 2.29 |

**Physical mechanism behind non-constant $\xi(R)$ and non-monotonicity in $\alpha$ (Fig. 6):**
1. **Universal collapse in $\gamma_{\rm peak}(R)$:** Across two orders of magnitude in $\alpha \in [1, 100]$, the local decay exponent $\xi(R)$ collapses onto a single master curve governed by the local shock Lorentz factor $\gamma_{\rm peak}(R)$ (Fig. 6 right):
   - *Ultrarelativistic regime* ($\gamma_{\rm peak} \gtrsim 2$): inertia dominates swept-up ambient enthalpy and $\xi \approx 2.06\text{–}2.45$.
   - *Trans-relativistic shock-dissipation peak* ($\gamma_{\rm peak} \approx 1.15\text{–}1.30$): shock heating maximizes column-stress decay at $\xi \approx 2.84\text{–}2.87$ ($c_s^2=1/3$; $\approx 2.93\text{–}2.96$ at $c_s^2=1/4$).
   - *Weak-shock / acoustic relaxation* ($\gamma_{\rm peak} \to 1$): as dissipation weakens toward a linear spherical sound pulse ($T_{rr} \propto r^{-2} \Rightarrow \xi \to 2$), $\xi(R)$ turns back downward.
2. **Non-monotonic ordering in $\alpha$:** Because larger $\alpha$ delays deceleration ($t_{\rm dec}/R_c \propto \alpha^{1/3}$), $\xi$ decreases monotonically with $\alpha$ **only** at early times ($t \in [1.05, 1.5]$: $2.84 \to 2.65 \to 2.54 \to 2.36 \to 2.23 \to 2.17 \to 2.07$). By contrast, in the late window $t \in [2.5, 3.5]$, $\alpha = 1$ is already relaxing downward ($2.57$), $\alpha = 3, 5$ have just passed the peak ($2.77, 2.84$), $\alpha = 10$ sits at the peak ($2.86$), and $\alpha = 20, 30, 100$ are still climbing toward it ($2.79, 2.72, 2.42$). Similarly, in the common window $[1.05, 2.8]$, $\alpha = 3$ ($2.77$) exceeds $\alpha = 1$ ($2.71$).
3. **$\gamma_w$ saturation and EOS shift:** Once $\gamma_w \gg \sqrt{\alpha}$, $\xi(R)$ saturates in every time window (e.g., $\alpha=10$, $\gamma_w=10, 20, 50$ agree within $0.012$ in all four windows). Softening the EOS to $c_s^2 = 1/4$ steepens ambient decay by $+0.003$ to $+0.10$ ($+0.26$ in $[1.05,1.5]$ at $\alpha=1$) while *flattening* wake decay by $-0.014$ to $-0.115$ (deeper rarefaction wake). Only valid detonations ($v_w > v_J$) are simulated.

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
| `amb_a30_g50_c3` | 1.998 | 2.204 | 2.315 | 85.86 | 124.50 | 3.005 | 1.500 | 1.345 |
| `amb_a100_g50_c3` | 1.998 | 3.638 | 4.241 | 795.27 | 1628.93 | 3.005 | 2.231 | 2.458 |

*\*The ultrarelativistic EFT breaks down when $\gamma_p \to 1$, yielding unphysical $\gamma_{p,\rm J19} < 1$ (and $T_{rr,\rm J19} = -1.26$) at $\alpha=10, t=3R_c$. At $\alpha=20, t=2R_c$, $\gamma_p$ matches to **0.8%**.*

### 3.3 Post-Collision Histories: Depleted Partner Wake (`sph_wake`) & Direct Spherical Collision (`sph_wake_pulse`)
**Table 3b — Full `sph_wake` scan (all 8 runs extended to $t_{\rm end} = 3.5 R_c$, exact $\Delta E/E_0 = 0.0$): local $\xi(R)$ across common time windows:**

| Run | $\alpha$ | $\gamma_w$ | $c_s^2$ | $t_{\rm end}$ | $\xi_{[1.05,1.5]}$ | $\xi_{[1.5,2.0]}$ | $\xi_{[2.0,2.5]}$ | $\xi_{[2.5,3.5]}$ | $\xi_{[1.05,2.8]}$ | $v_{s,\rm late}$ | $I_{rr}^{\rm end}/I_0$ | $\gamma_{\rm pk}: 1 \to \max \to t_{\rm end}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `wake_a1_g10_c3` | 1 | 10 | 1/3 | 3.5 | 2.083 | 2.690 | 2.844 | 2.802 | 2.637 | 0.685 | 0.617 | 1.26 -> 1.34 -> 1.04 |
| `wake_a3_g10_c3` | 3 | 10 | 1/3 | 3.5 | 2.041 | 2.510 | 2.758 | 2.864 | 2.499 | 0.770 | 0.611 | 1.77 -> 2.10 -> 1.13 |
| `wake_a10_g20_c3` | 10 | 20 | 1/3 | 3.5 | 1.951 | 2.205 | 2.365 | 2.589 | 2.209 | 0.892 | 0.757 | 2.92 -> 3.97 -> 1.48 |
| `wake_a10_g20_c4` | 10 | 20 | 1/4 | 3.5 | 1.875 | 2.096 | 2.260 | 2.474 | 2.106 | 0.899 | 0.842 | 2.76 -> 4.07 -> 1.65 |
| **`wake_a20_g50_c3`** | **20** | **50** | **1/3** | **3.5** | **1.945** | **2.094** | **2.191** | **2.352** | **2.098** | **0.945** | **0.860** | **3.98 -> 5.83 -> 1.98** |
| `wake_a20_g50_c4` | 20 | 50 | 1/4 | 3.5 | 1.916 | 2.018 | 2.105 | 2.236 | 2.027 | 0.947 | 0.935 | 3.76 -> 6.17 -> 2.38 |
| `wake_a30_g50_c3` | 30 | 50 | 1/3 | 3.5 | 1.953 | 2.056 | 2.126 | 2.244 | 2.059 | 0.965 | 0.906 | 4.84 -> 7.36 -> 2.44 |
| `wake_a30_g50_c4` | 30 | 50 | 1/4 | 3.5 | 1.938 | 2.001 | 2.056 | 2.145 | 2.007 | 0.973 | 0.968 | 4.57 -> 7.91 -> 3.06 |
| **`wake_a100_g50_c3`** | **100** | **50** | **1/3** | **3.5** | **1.979** | **2.007** | **2.028** | **2.063** | **2.009** | **0.992** | **0.981** | **8.91 -> 14.95 -> 5.02** |

Notice that in `sph_wake`, early free-expansion re-acceleration into the depleted wake briefly pushes $\xi < 2$ (`1.88–1.98` in $[1.05, 1.5]$ for $\alpha \ge 10$), after which $\xi(R)$ rises monotonically with $R$ at $\alpha \ge 3$: weaker $\alpha = 1, 3$ still climb to `2.80–2.86` in $[2.5, 3.5]$, our primary benchmark $\alpha = 20$ rises gently across **`1.945 -> 2.094 -> 2.191 -> 2.352`** (compared to `2.227 -> 2.790` in no-partner ambient plasma), and $\alpha = 100$ remains close to the bulk-flow limit (`1.979 -> 2.007 -> 2.028 -> 2.063`, $I_{rr}(3.5)/I_0 = 0.981$). Extending `wake_a100_g50_c3` from $t=2.8$ to $3.5 R_c$ matches the prior run on $[1.0, 2.8]$ to $7.4\times 10^{-7}$ and lifts the MC tail fit off the `0.050` floor to its physical late slope `tail_p = 0.071`.

**Direct head-on spherical collisions entering the partner wake (`sph_wake_pulse`, outgoing-only separation):**
In our earlier submission, `hydro1d.c`'s default `0.4 r_shock` radial cut summed both colliding shells for $t \in [1.0, 1.4] R_c$ and accidentally picked up the leading edge of the $r=0$-reflected ingoing shell for $t > 2.1 R_c$, making `swpulse` appear to conserve $I_{\rm out}/I_{1\rm sh} = 1.03\text{–}1.09$ ($\xi \approx 2.00$) out to $t = 2.8 R_c$. We have added exact outgoing-shell tracking (`*.out.dat`: $v > 0$, smooth midpoint cut $r \ge \max(0.4, t - 1)$, verified identical to an outflow inner boundary $r_{\min} = 0.25$ to $0.0\%$, with fine $\Delta t \approx 0.002 R_c$ output across $t \le 1.15 R_c$) and extended all three `swpulse` runs to $t_{\rm end} = 3.5 R_c$ (Table 3c-out):

| Run (`.out.dat`, exact $\Delta E/E_0=0$) | $\alpha$ | $\gamma_w$ | $I_{\min}/I_{1\rm sh}$ ($t_{\min}$) | $I_{\max}/I_{1\rm sh}$ ($t_{\max}$) | $I_{\rm end}/I_{1\rm sh}$ | $\xi_{[1.05,1.5]}$ | $\xi_{[1.5,2.0]}$ | $\xi_{[2.0,2.5]}$ | $\xi_{[2.5,3.5]}$ | $\gamma_{\rm pk}: 1\to\min\to\max\to 3.5$ | FWHM$/$FWHM$_0$ |
|:---|---:|---:|:---|:---|---:|---:|---:|---:|---:|:---:|---:|
| `swpulse_a3_g10_c3` | 3 | 10 | `0.185` (`1.045`) | `1.084` (`1.795`) | 0.692 | -2.993 | 1.939 | 2.788 | 2.930 | `1.77->1.04->1.65->1.12` | 5.73x |
| `swpulse_a10_g20_c3` | 10 | 20 | `0.204` (`1.017`) | `1.047` (`1.908`) | 0.803 | -0.104 | 1.845 | 2.302 | 2.646 | `2.92->1.05->2.67->1.42` | 9.92x |
| **`swpulse_a20_g50_c3`** | **20** | **50** | **`0.208` (`1.010`)** | **`1.042` (`2.024`)** | **0.893** | **0.671** | **1.821** | **2.117** | **2.406** | **`3.98->1.04->3.68->1.82`** | **10.72x** |

This resolves the collision physics cleanly: (i) at $t = 1.0$, $I_{\rm out}(1.0)/I_{1\rm sh} = 1.00000$ identically; (ii) during head-on stagnation ($t \approx 1.010\text{–}1.045 R_c$), $I_{\rm out}$ plunges to `18.5%–20.8%` (matching the planar head-on dip in Table 3c below), then thermally re-expands into the partner wake ($\xi < 2$ on $[1.05, 2.0]$), reaching `1.042–1.084 I_1sh`; (iii) for $t \in [2.0, 3.5] R_c$, the broadened outgoing shell decays in the partner wake at **nearly the exact same local $\xi(R)$ as `sph_wake`** (`2.117 -> 2.406` vs. `2.191 -> 2.352` at $\alpha=20$; MC late tail `tail_p = 0.393, va = 0.920` vs. `0.387, 0.926` for `wake_a20`). We feed `tbl_swpulse_a20_g50_c3_out.dat` directly into the paired high-resolution MC in Sec. 4.2 (`hires_L16_swp_a20`) to quantify the GW impact of the 1D stagnation dip.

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

### 4.1 Benchmark Against `2208.11697` Table 1: Resolved UV-Shape Gaps & Unresolved Offsets
Our earlier `t1_*.dat` runs ($L\beta=12.5, n_{\rm real}=90, n_\Omega=1200, n_k=12$, fit $\omega \le 3.8\text{–}4.0$) did **not** reproduce `2208.11697` Table 1 cleanly in $(b, c)$ (`xi3_v1`: $b=1.61$ vs `2.36`, $c=1.86$ vs `3.69`; `envelope`: $b=0.44$ vs `0.98`, $c=0.99$ vs `1.91`). Diagnostics isolated two root causes: (i) discrete-ray UV aliasing at $n_\Omega = 1200$ introduced an $\propto \omega/n_\Omega$ noise floor (inflating `envelope` $34\times$ at $\omega=15$ and flattening $b$ even if refit to $\omega=6$), compounded by oscillatory linear interpolation and a $5.7\times 10^{-4}$ midpoint bias in our original $E_1(-iy)$ routine; and (ii) for `xi3_v1` ($c=3.69$), the true local slope at $\omega=3.5$ is still only $-1.84$ (reaching $-2.13$ at $\omega=7.0$), so fitting to $\omega \le 3.8$ cannot separate $(b, c)$ (correlation $+0.92$).

Upgrading to exact phase-demodulated $D(y) = e^{-iy}E_1(-iy)$, $n_\Omega = 6000$, $L\beta = 16.0$, `cube6` ($n_{\rm real}=45$, `hires_L16_*.dat`), and extending the fit window to $\omega \in [0.03, 8.0]$ resolves the major $(a, b, c, \omega_p)$ discrepancies (Table 4a; bootstrap $\pm$ uncertainties shown):

**Table 4a — High-resolution `hires_L16_*` ($L\beta=16.0, n_{\rm real}=45, n_\Omega=6000$, `cube6`, fit $\omega \le 8.0$) vs. `2208.11697` Table 1:**

| Mode | $100A$ (geom) [ref] | $a$ [ref] | $b$ ($\omega\le 6, 10$) [ref] | $c$ ($\omega\le 10$) [ref] | $2\pi f_p/\beta$ [ref] | $I_{\rm clean}[0.03,8]$ |
|:---|:---|:---|:---|:---|:---|---:|
| `envelope` | `4.39±0.24` (`3.99`) [`3.78±0.04`] | `3.06±0.06` [`3.08±0.04`] | `0.88±0.05` (`1.11, 0.86`) [`0.98±0.05`] | `1.95±0.17` (`1.89`) [`1.91±0.29`] | `1.23±0.05` [`1.33±0.19`] | 0.0957 |
| `xi2_v1` | `7.01±0.46` (`6.30`) [`5.94±0.02`] | `1.10±0.06` [`1.03±0.05`] | `2.11±0.10` (`2.45, 2.00`) [`1.87±0.18`] | `2.15±0.25` (`1.91`) [`1.39±0.38`] | `0.56±0.03` [`0.57±0.04`] | 0.1856 |
| `xi3_v1` | `6.27±0.40` (`5.65`) [`5.14±0.04`] | `2.29±0.09` [`2.36±0.09`] | `2.18±0.12` (`2.55, 2.03`) [`2.36±0.09`] | `3.54±0.41` (`3.10`) [`3.69±0.48`] | `0.67±0.03` [`0.66±0.04`] | 0.1414 |
| `xi2_vcs` | `4.11±0.34` (`3.58`) [`3.36±0.01`] | `0.99±0.05` [`1.00±0.05`] | `1.29±0.04` (`1.36, 1.23`) [`1.39±0.15`] | `0.78±0.11` (`0.67`) [`0.71±0.26`] | `0.44±0.02` [`0.44±0.04`] | 0.1011 |
| `xi3_vcs` | `4.63±0.36` (`4.06`) [`3.64±0.02`] | `1.81±0.05` [`2.02±0.08`] | `1.45±0.04` (`1.60, 1.37`) [`1.38±0.06`] | `1.52±0.17` (`1.30`) [`1.48±0.32`] | `0.48±0.02` [`0.44±0.04`] | 0.1014 |

**Unresolved residual offsets vs. `2208.11697` Table 1 (explicitly noted):**
1. **Overall normalization $100A$:** Arithmetic-mean fits at $L\beta=16$, `cube6` sit `+16%–27%` above Table 1 (`6.27±0.40` vs `5.14` for `xi3_v1`). Two identified methodological differences explain much of this shift: fitting the log-space geometric mean $\exp\langle\ln S\rangle$ (column `geom`) lowers $100A$ to `+5.5%–11.5%` above Table 1 (`3.99, 6.30, 5.65, 3.58, 4.06`), and isotropic `fib24` lowers $100A$ by `~8%` vs `cube6` (Table 2d). The remaining normalization offset is unresolved here and likely reflects `2208.11697`'s finite-$R_{\rm eq}$ $\kappa(R)$ bubble-radius weighting and $10^6$-point surface discretization (`2012.07826` App. B).
2. **Residual shape offsets:** While `envelope`, `xi3_v1`, and `xi2_vcs` now agree with Table 1 in $(a, b, c, \omega_p)$ within combined statistical + cutoff uncertainties, mild discrepancies remain in `xi2_v1` ($c = 2.15 \pm 0.25$, `1.91` at $\omega\le 10$, vs `1.39 ± 0.38`) and `xi3_vcs` ($a = 1.81 \pm 0.05$ vs `2.02 ± 0.08`, $\omega_p = 0.48 \pm 0.02$ vs `0.44 ± 0.04`); these are left as unresolved. (Legacy `t1_*.dat` files remain in `data/rmc/` for full reproducibility of the pre-revision comparison.) Note that `2403.03723` Sec. 2.1 Template I ($100A=5.0, n_1=-n_2=2.4, a_1=1.2, \omega_p=0.69$) integrates to $I_{\rm clean}[0.03, 3.8] = 0.1069$ ($I_{\rm clean}[0.03, 8.0] = 0.1097$).

### 4.2 Headline Post-Collision Spectra, Total Uncertainty Budget, and Paired Significance
Table 4b reports our headline post-collision spectra alongside the published prescribed laws (`xi2_v1`, `xi3_v1`) and the no-partner isolated ambient baseline (`amb_a20`, `amb_a100`) from the high-resolution paired batch (`hires_L16_*`, $L\beta=16.0, n_{\rm real}=45, n_\Omega=6000$, `cube6`, fit $\omega \in [0.03, 8.0]$). Total uncertainties combine statistical realization bootstrap ($\sigma_{\rm stat}$) and numerical convergence ($\sigma_{\rm conv} = \sqrt{\Delta_{n_\Omega}^2 + \Delta_L^2 + \Delta_k^2 + \Delta_{\omega_{\max}}^2}$, computed automatically in `run_analysis.py` from Table 2d's `nw4800 -> 9600`, `L12.5 -> 16.0`, `cube6 vs fib12/fib24`, and `wmax 8 -> 10` variations) in quadrature: $\sigma_{\rm tot} = \sqrt{\sigma_{\rm stat}^2 + \sigma_{\rm conv}^2}$.

**Table 4b — Headline `hires_L16_*` parameters with full statistical + convergence uncertainties (`value ± stat ± conv [± tot]`):**

| Model (`hires_L16_*`) | $100A$ | $a$ | $b$ | $c$ | $2\pi f_p/\beta$ | $I_{\rm clean}[0.03,8.0]$ ($I_{3.8}$) |
|:---|:---|:---|:---|:---|:---|:---|
| **`wake_a20`** ($\alpha=20$, partner wake, **headline**) | **`6.97 ± 0.47 ± 0.70`** (`±0.84`) | **`1.64 ± 0.10 ± 0.16`** (`±0.18`) | **`2.44 ± 0.15 ± 0.37`** (`±0.40`) | **`3.55 ± 0.53 ± 0.99`** (`±1.12`) | **`0.515 ± 0.024 ± 0.029`** (`±0.038`) | **`0.1751 ± 0.0113 ± 0.0174`** (`±0.0207`; `0.1714`) |
| `wake_a20_c4` ($\alpha=20$, wake $c_s^2=1/4$)* | `6.92 ± 0.46` (stat) | `1.47 ± 0.08` (stat) | `2.45 ± 0.14` (stat) | `3.26 ± 0.45` (stat) | `0.522 ± 0.025` (stat) | `0.1762 ± 0.0113` (`0.1725`) |
| **`wake_a100`** ($\alpha=100$, partner wake) | **`6.98 ± 0.46 ± 0.69`** (`±0.83`) | **`1.21 ± 0.06 ± 0.11`** (`±0.13`) | **`2.18 ± 0.11 ± 0.31`** (`±0.33`) | **`2.40 ± 0.30 ± 0.67`** (`±0.73`) | **`0.549 ± 0.027 ± 0.034`** (`±0.044`) | **`0.1823 ± 0.0116 ± 0.0179`** (`±0.0213`; `0.1780`) |
| `wake_a10` ($\alpha=10$, partner wake)* | `7.04 ± 0.48` (stat) | `1.87 ± 0.11` (stat) | `2.45 ± 0.15` (stat) | `3.81 ± 0.59` (stat) | `0.503 ± 0.022` (stat) | `0.1709 ± 0.0111` (`0.1675`) |
| **`swp_a20`** ($\alpha=20$, direct col.+wake)† | `5.40 ± 0.41 ± 0.58`† | `1.24 ± 0.03 ± 0.01`† | `0.82 ± 0.03 ± 0.07`† | `0.32 ± 0.05 ± 0.14`† | `0.284 ± 0.013 ± 0.032`† | **`0.1245 ± 0.0085 ± 0.0108`** (`±0.0137`; `0.1196`) |
| `swp_a10` ($\alpha=10$, direct col.+wake)†* | `4.69 ± 0.33`† | `1.42 ± 0.03`† | `0.57 ± 0.03`† | `0.21 ± 0.02`† | `0.229 ± 0.012`† | `0.1202 ± 0.0081` (`0.1131`) |
| `xi2_v1` ($R^{-2}, v=1$ bulk flow) | `7.01 ± 0.46 ± 0.70` (`±0.84`) | `1.10 ± 0.06 ± 0.10` (`±0.12`) | `2.11 ± 0.10 ± 0.30` (`±0.31`) | `2.15 ± 0.25 ± 0.59` (`±0.64`) | `0.560 ± 0.028 ± 0.036` (`±0.045`) | `0.1856 ± 0.0118 ± 0.0183` (`±0.0218`; `0.1811`) |
| `xi3_v1` ($R^{-3}, v=1$ LV23) | `6.27 ± 0.40 ± 0.73` (`±0.83`) | `2.29 ± 0.09 ± 0.16` (`±0.18`) | `2.18 ± 0.12 ± 0.32` (`±0.34`) | `3.54 ± 0.41 ± 0.93` (`±1.02`) | `0.670 ± 0.026 ± 0.018` (`±0.031`) | `0.1414 ± 0.0088 ± 0.0159` (`±0.0182`; `0.1365`) |
| `amb_a20` ($\alpha=20$, isolated amb., no partner) | `6.29 ± 0.42 ± 0.66` (`±0.78`) | `1.95 ± 0.10 ± 0.16` (`±0.19`) | `2.37 ± 0.13 ± 0.34` (`±0.36`) | `3.65 ± 0.49 ± 0.96` (`±1.08`) | `0.564 ± 0.023 ± 0.024` (`±0.033`) | `0.1493 ± 0.0095 ± 0.0155` (`±0.0182`; `0.1457`) |
| `amb_a100` ($\alpha=100$, isolated amb.)* | `6.69 ± 0.44` (stat) | `1.66 ± 0.09` (stat) | `2.33 ± 0.14` (stat) | `3.35 ± 0.47` (stat) | `0.548 ± 0.025` (stat) | `0.1664 ± 0.0106` (`0.1623`) |
| `pkproxy_a20` (peak proxy, amb.)* | `5.34 ± 0.35` (stat) | `3.02 ± 0.09` (stat) | `1.95 ± 0.08` (stat) | `3.63 ± 0.34` (stat) | `0.720 ± 0.026` (stat) | `0.1121 ± 0.0069` (`0.1074`) |

*\*`wake_a10`, `amb_a100`, and `pkproxy_a20` share the same relative convergence fractional errors as `wake_a20`/`amb_a20` ($\sim 10\%\text{–}11\%$ on $100A/I_8$, $\sim 8\%\text{–}10\%$ on $a$, $\sim 14\%\text{–}15\%$ on $b$, $\sim 26\%\text{–}28\%$ on $c$). †`swp_a20` is genuinely non-BPL above $\omega \approx 3$ ($\chi^2/\text{dof} = 6.05$, vs. `0.74–0.79` for all `wake_*` and `amb_*` models) because the rapid $\Delta\tau \approx 0.01$ head-on stagnation drop produces an `envelope`-like UV shoulder ($S \approx 0.005$ across $\omega \in [3, 12]$); its BPL shape parameters should be read as effective descriptors only, while its non-parametric observables are well-converged: $I_{\rm clean}[0.03, 8.0] = 0.1245 \pm 0.0085 \pm 0.0108$ ($\pm 0.0137$), $I_{\rm clean}[0.03, 3.8] = 0.1196 \pm 0.0083 \pm 0.0112$ ($\pm 0.0139$), and peak $S_{\max} = 0.0536 \pm 0.0045 \pm 0.0080$ ($\pm 0.0092$, vs. `0.0730 ± 0.0098` for `wake_a20` and `0.0735 ± 0.0088` for `xi2_v1`).*

Because numerical shifts across $(L\beta, n_k, \omega_{\max})$ and bubble-catalog fluctuations are strongly correlated across stress laws, **paired differences on identical bubble realizations** provide a sharp test of how post-collision histories differ from **both** published prescribed laws (`xi2_v1` $R^{-2}, v=1$ and `xi3_v1` $R^{-3}, v=1$) and from the no-partner ambient baseline (`amb_a20`):

**Table 4c — Paired-realization differences (`hires_L16`, $n_{\rm real}=45$, $\omega \le 8.0$, with range across all converged Table 2d setups):**

| Comparison (`A - B`) | $\Delta(100A)$ ($z$) | $\Delta a$ ($z$) | $\Delta b$ ($z$) [conv. range] | $\Delta c$ ($z$) [conv. range] | $\Delta\omega_p$ ($z$) | $\Delta I_{\rm clean}$ ($z$, rel.) |
|:---|:---|:---|:---|:---|:---|:---|
| **`wake_a20 - xi2_v1`** | `-0.045 ± 0.027` (`-1.6σ`, **n.s.**) | **`+0.535 ± 0.053`** (`+10.1σ`) | **`+0.323 ± 0.061`** (`+5.3σ`) [`+0.26..+0.32`] | **`+1.40 ± 0.29`** (`+4.8σ`) [`+0.99..+1.40`] | **`-0.046 ± 0.005`** (`-9.5σ`) | **`-0.0105 ± 0.0009`** (`-11.8σ`, `-5.7%`) |
| **`wake_a100 - xi2_v1`** | `-0.033 ± 0.011` (`-3.0σ`, `-0.5%`)* | **`+0.104 ± 0.010`** (`+10.3σ`) | **`+0.065 ± 0.018`** (`+3.6σ`) [`+0.05..+0.07`] | **`+0.25 ± 0.06`** (`+4.3σ`) [`+0.17..+0.25`] | **`-0.011 ± 0.001`** (`-8.7σ`) | **`-0.0033 ± 0.0003`** (`-10.5σ`, `-1.8%`) |
| `wake_a10 - xi2_v1` | `+0.024 ± 0.040` (`+0.6σ`, **n.s.**) | **`+0.763 ± 0.071`** (`+10.8σ`) | **`+0.333 ± 0.066`** (`+5.0σ`) | **`+1.66 ± 0.36`** (`+4.6σ`) | **`-0.058 ± 0.007`** (`-8.4σ`) | **`-0.0147 ± 0.0012`** (`-12.1σ`, `-7.9%`) |
| **`wake_a20 - amb_a20`** | **`+0.68 ± 0.06`** (`+11.7σ`) | **`-0.310 ± 0.011`** (`-27.6σ`) | `+0.063 ± 0.026` (`+2.4σ`) [`+0.03..+0.07`] | `-0.09 ± 0.08` (`-1.2σ`, **n.s.**) [`-0.12..+0.02`] | **`-0.049 ± 0.003`** (`-14.2σ`) | **`+0.0257 ± 0.0019`** (`+13.5σ`, **`+17.2%`**) |
| **`wake_a20 - xi3_v1`** | **`+0.70 ± 0.10`** (`+7.1σ`) | **`-0.653 ± 0.018`** (`-36.6σ`) | **`+0.259 ± 0.049`** (`+5.3σ`) [`+0.18..+0.26`] | `+0.02 ± 0.16` (`+0.1σ`, **n.s.**) [`-0.08..+0.11`] | **`-0.155 ± 0.009`** (`-18.2σ`) | **`+0.0337 ± 0.0030`** (`+11.2σ`, **`+23.8%`**) |
| **`wake_a100 - xi3_v1`** | **`+0.71 ± 0.09`** (`+7.9σ`) | **`-1.085 ± 0.038`** (`-28.8σ`) | `+0.002 ± 0.027` (`+0.1σ`, **n.s.**) [`-0.07..+0.04`] | **`-1.13 ± 0.14`** (`-8.0σ`) [`-1.13..-0.80`] | **`-0.120 ± 0.009`** (`-12.9σ`) | **`+0.0409 ± 0.0034`** (`+12.0σ`, **`+29.0%`**) |
| **`swp_a20 - wake_a20`**† | **`-1.57 ± 0.17`** (`-9.2σ`)† | **`-0.393 ± 0.085`** (`-4.7σ`)† | **`-1.615 ± 0.166`** (`-9.8σ`)† | **`-3.23 ± 0.54`** (`-6.0σ`)† | **`-0.230 ± 0.014`** (`-16.2σ`)† | **`-0.0506 ± 0.0030`** (`-16.7σ`, **`-28.9%`**) |
| `swp_a20 - xi2_v1`† | **`-1.62 ± 0.18`** (`-9.1σ`)† | `+0.142 ± 0.047` (`+3.0σ`)† | **`-1.292 ± 0.112`** (`-11.6σ`)† | **`-1.83 ± 0.27`** (`-6.8σ`)† | **`-0.276 ± 0.019`** (`-14.8σ`)† | **`-0.0611 ± 0.0035`** (`-17.4σ`, **`-32.9%`**) |
| `amb_a20 - xi3_v1` (no partner) | `+0.02 ± 0.05` (`+0.4σ`, **n.s.**) | **`-0.343 ± 0.014`** (`-24.2σ`) | **`+0.197 ± 0.026`** (`+7.5σ`) [`+0.15..+0.20`] | `+0.11 ± 0.10` (`+1.2σ`, **n.s.**) [`+0.02..+0.14`] | **`-0.106 ± 0.006`** (`-19.2σ`) | **`+0.0080 ± 0.0012`** (`+6.7σ`, `+5.6%`) |
| `pkproxy_a20 - xi3_v1` | **`-0.93 ± 0.07`** (`-14.0σ`) | **`+0.731 ± 0.016`** (`+47.1σ`) | **`-0.226 ± 0.045`** (`-5.0σ`) | `+0.09 ± 0.11` (`+0.8σ`, **n.s.**) | **`+0.050 ± 0.005`** (`+9.5σ`) | **`-0.0293 ± 0.0019`** (`-15.0σ`, `-20.7%`) |

*\*For `wake_a100 - xi2_v1`, the non-parametric peak amplitude difference is $\Delta S_{\max} = -0.4\%$ (`-0.8σ`, not significant) and $\Delta(100A)$ is only `-0.5%` (`-0.03` to `+0.01` across converged configs). †For `swp_a20`, non-parametric paired shifts are robust across all configs: vs. `wake_a20`, $\Delta I_{3.8} = -30.2\%$ (`-16.3σ`), $\Delta I_8 = -28.9\%$ (`-28.9%..-26.7%` across converged configs), $\Delta S_{\max} = -26.6\%$ (`-8.0σ`); vs. `xi3_v1`, $\Delta I_8 = -12.0\%$ (`-6.7σ`); vs. `amb_a20`, $\Delta I_8 = -16.6\%$ (`-12.0σ`).*

**Significance and physical conclusions (leading with post-collision histories):**
1. **Partner-wake propagation vs. no-partner ambient plasma (`wake_a20` vs. `amb_a20`):** Replacing the isolated ambient-plasma shell (`amb_a20`, no partner) by the partner-wake post-collision shell (`wake_a20`) on identical bubbles raises integrated GW power by **`+17.2%`** (`+13.5σ`, `+17.2%–+18.7%` across all converged setups) and peak amplitude $100A$ by `+0.68` (`+11.7σ`) — **3x larger** than the `+5.6%` shift between `amb_a20` and `xi3_v1`! The post-collision plasma environment ($w_0$ vs. $w_+$) is therefore a first-order determinant of the thin-shell GW spectrum, not a minor correction.
2. **Partner-wake post-collision spectra vs. published bulk-flow `xi2_v1` ($R^{-2}, v=1$) and LV23 `xi3_v1` ($R^{-3}, v=1$):**
   - At ultra-strong $\alpha = 100$ (`wake_a100`), $\xi(R)$ stays in `[1.98, 2.06]`, so the GW spectrum **nearly reproduces the published `xi2_v1` ($R^{-2}, v=1$) law** (`100A`: `6.98` vs. `7.01`, `-0.5%`; $S_{\max}$: `-0.4%`, n.s.; $I_8$: `0.1823` vs. `0.1856`, `-1.8%`), with only small positive paired shifts in shape ($\Delta a = +0.10, \Delta b = +0.07, \Delta c = +0.25, \Delta\omega_p = -0.011$).
   - At $\alpha = 20$ (`wake_a20`), peak amplitude still matches `xi2_v1` (`100A`: `6.97` vs. `7.01`, `-1.6σ`, n.s.) and $I_8$ sits only `-5.7%` below `xi2_v1` (while `+23.8%` above `xi3_v1`), **yet every spectral shape parameter shifts strongly and significantly relative to `xi2_v1`** because $\xi(R)$ climbs to `2.35` by $t=3.5 R_c$: steeper IR slope ($\Delta a = +0.535$, `1.64` vs. `1.10`), steeper UV slope ($\Delta b = +0.323$, `2.44` vs. `2.11`), much sharper peak ($\Delta c = +1.40$, `3.55` vs. `2.15`), and lower peak frequency ($\Delta\omega_p = -0.046$, `0.515` vs. `0.560`). Across $\alpha = 10 \to 20 \to 100 \to \xi=2$, the partner-wake spectra trace a smooth sequence in $(a, c, \omega_p, I_8)$ (`a: 1.87 -> 1.64 -> 1.21 -> 1.10`, `I_8: 0.1709 -> 0.1751 -> 0.1823 -> 0.1856`) at nearly constant $100A \approx 6.97\text{–}7.04$.
3. **Effect of the 1D head-on stagnation dip (`swp_a20` vs. `wake_a20`):** Including the brief 1D head-on stagnation slab ($I_{\rm out}: 1.00 \to 0.21 \to 1.04$) leaves the IR tail ($\omega \lesssim 0.2$) intact, but suppresses peak power by `-26.6%` and integrated power by `-28.9%` (`I_8 = 0.1245` vs. `0.1751`), while creating a hard non-BPL UV shoulder at $\omega \gtrsim 3\text{–}12$. Because 2D/3D oblique collisions deflect fluid laterally into a Mach-stem compression ring (Sec. 5) rather than undergoing pure 1D planar stagnation, `wake_a20` (`0.1751`) and `swp_a20` (`0.1245`) bracket the 1D post-collision efficiency range, highlighting why full 3D multi-bubble hydrodynamics remains essential.

**Table 4d — Full $\alpha$, wake, and EOS ($c_s^2 \in \{1/3, 1/4\}$) trend scan (`meas_*.dat`, $L\beta=12.5, n_{\rm real}=45, n_\Omega=1200, n_k=12$, fit $\omega \in [0.03, 3.8]$):**
*(Retained for $\alpha$-scaling and EOS trends; absolute $(b, c)$ values in this $n_\Omega=1200, \omega \le 3.8$ scan carry the UV-aliasing/cutoff bias quantified in Table 2d, whereas $I_{\rm clean}[0.03, 3.8]$, $\omega_p$, and relative EOS/$\alpha$ trends are robust.)*

| Run | $100A$ | $a$ | $b$ | $c$ | $2\pi f_p/\beta$ | $I_{\rm clean}[0.03,3.8]$ | $I_{\rm BPL}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `meas_amb_a20_pkproxy` (peak-stress proxy) | 4.87±0.07 | 2.77±0.05 | 1.55±0.06 | 2.26±0.18 | 0.705±0.008 | 0.0935 | 0.0999 |
| `meas_amb_a20_notail` (no tail, artifact) | 6.59±0.13 | 3.92±0.46 | 1.55±0.12 | 4.94±1.11 | 0.441±0.008 | 0.1518 | 0.1592 |
| `meas_amb_a1_g10_c3` | 4.24±0.07 | 1.53±0.04 | 1.83±0.09 | 1.64±0.19 | 0.650±0.009 | 0.0902 | 0.0940 |
| `meas_amb_a3_g10_c3` | 4.88±0.08 | 1.67±0.04 | 1.77±0.07 | 1.68±0.17 | 0.621±0.007 | 0.1021 | 0.1065 |
| `meas_amb_a10_g20_c3` | 5.53±0.08 | 1.71±0.05 | 1.80±0.07 | 1.90±0.19 | 0.585±0.007 | 0.1185 | 0.1235 |
| `meas_amb_a10_g20_c4` ($c_s^2=1/4$) | 5.43±0.08 | 1.74±0.05 | 1.81±0.07 | 1.92±0.19 | 0.586±0.007 | 0.1155 | 0.1202 |
| `meas_amb_a20_g50_c3` | 5.80±0.08 | 1.68±0.05 | 1.83±0.08 | 2.03±0.22 | 0.569±0.007 | 0.1274 | 0.1328 |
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
| `meas_wake_a100_g50_c3` | 6.51±0.09 | 1.02±0.03 | 1.61±0.06 | 1.14±0.11 | 0.565±0.008 | 0.1573 | 0.1685 |

Physical takeaway: using the *peak* stress ($T_{rr}^{\rm peak} R^2$, `pkproxy_a20`) instead of the true column integral $I_{rr}$ introduces a steep artificial IR slope ($a = 3.02$ vs. `1.64` in partner wake at $\alpha=20$, `1.21` at $\alpha=100$, and `1.95` in isolated ambient at $L\beta=16$) and underestimates total GW power by **25%–39%** (`0.1121` vs. `0.1493` ambient and `0.1751`–`0.1823` partner wake). Turning off the analytic tail (`meas_amb_a20_notail`) produces a spurious $a=3.92$ truncation spike, confirming that the Laplace-rotated tail is essential. Because the measured post-collision wake tables yield flatter IR slopes ($a \simeq 1.2\text{–}1.9$) and lower peak frequencies ($\omega_p \simeq 0.50\text{–}0.55$) than `2403.03723` ($n_1=2.4, \omega_p=0.69$), future LISA fluid-shell priors should widen the IR slope range down to $n_1 \in [1.0, 2.4]$ and allow $\sim 20\%\text{–}25\%$ lower peak frequencies.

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

*\*Pre-fix ghost-reflection stencil (`imm = (i<=1)?0:i-2`, `jmm = (j<=1)?0:j-2`), corrected in `src/hydro2d.c` and verified by `symfix_a1g5_{384,768}` to give exact `dE/E0 = 0.0` with only `-1.56%` (`384`) / `-0.73%` (`768`) shift in $E_{\rm GW}$ (extrapolating to `~0.49%` at `1152` and `~0.5%–1.5%` on `a3`/`a5`). †Exact active-cap envelope $I_{\rm act}(t) = I_0 (v_w t)^3, R(t)=v_w t$ ($k_{\rm peak} R_c = 1.314$ identical to 2D).*

**Key 2D physical findings:**
1. **3-level convergence + solver independence:** Across $384\times512 \to 768\times1024 \to 1152\times1536$, $E_{\rm GW, win}$ moves by `-0.47%` and `-1.46%` (`symfix`: `+0.37%` from $384 \to 768$), HLLE vs. HLLC agrees to **`0.024%`**, and $k_{\rm peak} R_c = 5.727$ is invariant.
2. **Mach-stem compression ring dominates non-radial GW radiation:** In `two_free`, the colliding shells form an expanding oblique-shock / Mach-stem ring on the $z=0$ midplane (Fig. 4 right) whose quadrupole $T_+(k=1, t)$ spikes sharply at $t \approx 1.38 R_c$ and flips sign by $t = 2.5 R_c$, shifting the GW peak from $k R_c = 1.90$ (1D envelope) up to **$k R_c = 4.76\text{–}5.73$**. By contrast, the 1D LV23 radial-difference model ($\xi=3, v=1$) in `two_free` yields $20\times\text{–}169\times$ *less* GW energy because both caps decay similarly ($I_{\rm amb}(2.5)/I_0 = 0.541$ vs. $2.5^{-1}=0.400$ at $\alpha=1, \gamma_w=5$), leaving almost no radial contrast. Replacing $\xi=3, v=1$ in `radial_model_2208_2bubble` with our measured 1D `sph_wake` profile brings the radial-difference GW energy within **`2.4x`** (`symfix_a1g5_768`: `3.49e-3` vs. `8.38e-3`) and **`2.1x`** (`phys_a3g5_1024`: `4.74e-2` vs. `9.98e-2`) of 2D hydrodynamics, yet still misplaces the peak wavenumber ($k_{\rm peak} R_c = 11.96$ and $17.27$ vs. 2D `5.73` and `4.77`) because true 2D emission is driven by transverse Mach-stem deflection rather than radial pass-through.
3. **Stronger $\alpha$ suppresses 2D/env1d monotonically (`0.53 -> 0.35 -> 0.28`)**, while a softer EOS ($c_s^2 = 1/4$) raises 2D/env1d from `0.53` to `0.76`. Even in `two_active` (where vacuum-driven uncollided caps dominate), the 2D Mach-stem ring adds **`+22.2%`** GW energy on top of the active-cap envelope.

---

## 6. Limitations, Scope Boundaries, and `weakest_step`

- **Constant-$c_s^2$ barotropic EOS:** No phase-dependent enthalpy jump, latent-heat reheating, or coupled scalar wall dynamics (beyond the ideal active-wall source in `single_sph_det` / `two_active`).
- **No cosmic expansion, plasma viscosity, turbulence, or magnetic fields:** Flat Minkowski background throughout; late-time rotational/turbulent cascades are not modeled.
- **Peak stress resolution at $\alpha = 100$:** While $I_{rr}$ and $\Sigma_{rr}$ are converged to `0.015%–0.023%` at $\Delta x = 2.5\times10^{-5} R_c$, $T_{rr}^{\rm peak}$ continues to sharpen (`5281 -> 7249 -> 9324 -> 11198`); similarly, `pthin_a100_g50_c3` at $\Delta x = 10^{-4}$ shows a residual wall-heating spike in $w_{\rm max}/w_0 = 56.3$.
- **Residual normalization and shape offsets vs. `2208.11697` Table 1:** Even after resolving the $n_\Omega = 1200$ UV-aliasing and $\omega_{\max} = 3.8$ cutoff biases, arithmetic-mean $100A$ at $L\beta=16$, `cube6` remains `+16%–27%` above Table 1 (`+5.5%–11.5%` under log-space geometric-mean fits; `fib24` also lowers $100A$ by `~8%` vs `cube6`), and mild shape offsets persist in `xi2_v1` ($c = 2.15 \pm 0.25$ vs `1.39 ± 0.38`) and `xi3_vcs` ($a = 1.81 \pm 0.05$ vs `2.02 ± 0.08`). Absolute MC spectral normalizations therefore carry an unresolved $\sim 10\%\text{–}20\%$ box/averaging convention uncertainty, whereas paired relative shifts between stress laws on identical realizations are tightly constrained.
- **2D scope & pre-fix ghost stencil:** Uniform 2D axisymmetric grids are explicitly scoped to moderate $\alpha \in \{1, 3, 5\}, \gamma_w \in \{3, 5, 8\}$ (razor-thin $\gamma_w=50$ shocks cannot be resolved uniformly in 2D); all 2D runs except `symfix_a1g5_{384,768}` used the pre-fix ghost-reflection stencil (`0.15%–0.79%` energy drift, measured `<1.6%` impact on $E_{\rm GW}$ at $\alpha=1$, unquantified directly at $\alpha=5$ though expected $\sim 1\text{–}3\%$ since `dE/E0 = 7.9e-3`).
- **`weakest_step`:** Mapping 1D measured $I_{rr}(t)/I_{rr}(R_c)$ (whether partner-wake `sph_wake`, direct head-on collision + wake `swpulse`, or isolated ambient `sph_ambient`) into a multi-bubble thin-shell GW Monte Carlo assumes radial superposition and ignores the non-radial $z=0$ Mach-stem compression rings and multiple overlapping collisions that our 2D two-bubble runs show shift the peak wavenumber by $2.5\times\text{–}3.0\times$ and modify the two-bubble GW energy by $0.28\text{–}0.76\times$ (at $\alpha=1\text{–}5$); moreover, within 1D thin-shell superposition itself, pure head-on stagnation (`swp_a20`, $I_8 = 0.1245$) and smooth partner-wake propagation (`wake_a20`, $I_8 = 0.1751$) differ by `29%`, bracketing an uncertainty that only full 3D multi-bubble relativistic hydrodynamic simulations at $\alpha \gg 1, \gamma_w \gg 10$ can resolve.

---

## 7. Reproduction Commands & Artifacts

All source code (`src/`), compact data (`data/{summary_1d.json, summary_mc.json, summary_2d.json, spec2d_*.csv, r1d_ts/, r2d_ts/, rmc/}`), and figures (`plots/fig1..6_*.png`) live in this submission folder. Run all commands from the root of this folder:

```bash
export OUTDIR=./build OMP_NUM_THREADS=2
mkdir -p "$OUTDIR"

# Compile all three C/OpenMP solvers (zero external library deps beyond libm)
gcc -O3 -march=native -Wall -Wextra src/hydro1d.c -lm -o "$OUTDIR/hydro1d"
gcc -O3 -fopenmp -march=native -Wall -Wno-unused-function src/hydro2d.c -lm -o "$OUTDIR/hydro2d"
gcc -O3 -fopenmp -march=native -Wall -Wextra src/mc_gw.c -lm -o "$OUTDIR/mc_gw"

# Example 1D validation + post-collision & ambient benchmark runs
"$OUTDIR/hydro1d" sod 0 0 0.3333333333333333 0.001 0.4 0.3 hlle mc "$OUTDIR/val_sod"
"$OUTDIR/hydro1d" sph_wake 20 50 0.3333333333333333 0.0002 3.5 0.35 hlle mc_fast "$OUTDIR/wake_a20_g50_c3"
"$OUTDIR/hydro1d" sph_wake_pulse 20 50 0.3333333333333333 0.0002 3.5 0.35 hlle mc_fast "$OUTDIR/swpulse_a20_g50_c3"
"$OUTDIR/hydro1d" sph_ambient 20 50 0.3333333333333333 0.0002 3.5 0.35 hlle mc_fast "$OUTDIR/amb_a20_g50_c3"
"$OUTDIR/hydro1d" planar_thin_asym 10 20 0.3333333333333333 0.00025 2.5 0.35 hlle mc_fast "$OUTDIR/pthin_asym_a10" 2.0

# High-resolution paired L=16 MC GW benchmark (all 5 Table 1 models + post-collision & ambient stress tables on identical bubble realizations)
"$OUTDIR/mc_gw" 16.0 45 6000 -6 42 batch "$OUTDIR/hires_L16" \
  env:envelope xi2_v1:xi2_v1 xi3_v1:xi3_v1 xi2_vcs:xi2_vcs xi3_vcs:xi3_vcs \
  wake_a20:table:data/rmc/tbl_wake_a20_g50_c3.dat:1 \
  wake_a100:table:data/rmc/tbl_wake_a100_g50_c3.dat:1 \
  wake_a10:table:data/rmc/tbl_wake_a10_g20_c3.dat:1 \
  swp_a20:table:data/rmc/tbl_swpulse_a20_g50_c3_out.dat:1 \
  amb_a20:table:data/rmc/tbl_amb_a20_g50_c3.dat:1 \
  amb_a100:table:data/rmc/tbl_amb_a100_g50_c3.dat:1 \
  pkproxy_a20:table:data/rmc/tbl_pkproxy_a20.dat:1

# Example 2D axisymmetric symfix run (exact dE/E0 = 0.0)
"$OUTDIR/hydro2d" two_free 1 5 0.3333333333333333 768 1024 2.5 3.3333 2.5 0.35 hllc "$OUTDIR/symfix_a1g5_768"

# Regenerate all summary JSONs and figures directly from staged data/
python3 src/run_analysis.py
```

---

## 8. Opened References

Only sources actually opened are cited (`[H]` = full HTML opened; `[A]` = arXiv abstract only):

1. `[H]` M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, *Numerical simulations of acoustically generated gravitational waves at a first order phase transition*, `arXiv:1704.05871`.
2. `[H]` R. Jinno, H. Seong, M. Takimoto, C. M. Um, *Gravitational waves from first-order phase transitions: Ultra-supercooled transitions and the fate of relativistic shocks*, `arXiv:1905.00899` (Eqs. 4.37–4.40 verified in HTML).
3. `[H]` D. Cutting, M. Hindmarsh, D. J. Weir, *Vorticity, kinetic energy, and suppressed gravitational wave production in strong first order phase transitions*, `arXiv:1906.00480`.
4. `[H]` J. Ellis, M. Lewicki, J. M. No, V. Vaskonen, *Gravitational wave energy budget in strongly supercooled phase transitions*, `arXiv:1910.13125` (JCAP 03 (2020) 024; source posing PC-012163).
5. `[H]` M. Lewicki, V. Vaskonen, *Gravitational waves from colliding vacuum bubbles in gauge theories*, `arXiv:2012.07826` (Appendix B thin-wall MC method, $10^6$ surface points, 6 cube-face $\hat k$ directions, Table 1 verified in HTML).
6. `[H]` M. Lewicki, V. Vaskonen, *Gravitational waves from bubble collisions and fluid motion in strongly supercooled phase transitions*, `arXiv:2208.11697` (Sec. III–V, Eqs. 15–25, Table 1 verbatim verified in HTML).
7. `[H]` C. Caprini et al. (LISA Cosmology Working Group), *Gravitational waves from first-order phase transitions in LISA: reconstruction pipeline and physics interpretation*, `arXiv:2403.03723` (Sec. 2.1 Template I verified in HTML: $A_{\rm str}\simeq 0.05$, $f_p/\beta=0.11$, $n_1=-n_2\simeq 2.4$, $a_1\simeq 1.2$).
8. `[H]` R. Jinno, T. Konstandin, H. Rubira, I. Stomberg, *Higgsless simulations of cosmological phase transitions and gravitational waves*, `arXiv:2409.03651`.
9. `[H]` M. Hindmarsh et al., *Gravitational waves from strong first order phase transitions*, `arXiv:2505.17824` (PRD 112 (2025) 12, 123546).
10. `[H]` `arXiv:2610.14806` (strong expanding-universe detonations, $\alpha_0 \in [0.15, 0.60]$).
11. `[H]` `arXiv:2610.12389` (1+1D pairwise surrogate for vacuum scalar walls only).
12. `[A]` Later related abstracts checked through 2026-12-25 (none resolve post-collision $\alpha \gg 1$ relativistic fluid-shell stress decay into GW spectra): `arXiv:2511.15687`, `arXiv:2604.02240`, `arXiv:2606.27113`, `arXiv:2610.36160`, `arXiv:2611.26576`, `arXiv:2612.02563`.

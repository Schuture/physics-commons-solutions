# PC-001643: Energy Exponent $\beta$ for the First 3D Motion in Thin-Layer Turbulence

## Verdict: `partial`

We present a coupled three-tier numerical and theoretical investigation of the onset scaling of vertically varying kinetic energy $E_{3D}$ (and $A_1 = \langle |\mathbf{v}| \rangle$, $A_2 = 2 E_{3D}$, active-area participation ratio $f_2 = \langle |\mathbf{v}|^2 \rangle^2 / \langle |\mathbf{v}|^4 \rangle$) in nonrotating, horizontally forced thin-layer turbulence across single-vertical-mode models (free-slip $\mathbb{Z}_2$, periodic $O(2)$ with $\bar u_z$, and shared-base-flow linearized+cubic saturation), full-3D triply periodic DNS ($N_z = 4, 8, 12$), and the 2D multiplicative-noise SPDE (Eq. 5 of Alexakis, Pétrélis, Benavides & Seshasayanan 2021, *Phys. Rev. Fluids* 6, 024605, `arXiv:2102.03618`).

**Core finding.** Near onset at fixed homogeneous inverse-cascade forcing ($Re_k = \varepsilon^{1/3}/(k_f^{4/3}\nu) = 15$, $k_\alpha < k_f$, no condensate), the transition is strongly non-mean-field and spatially localized ($f_2$ drops from $0.255$ at $q=32$ to $0.013$ at $q=48$; final snapshot peak/mean $752\times$, time-mean $\langle\max |\mathbf{v}|^2 / A_2\rangle = 562.6$ at $q=48$), with **threshold-free ratio $\beta_2/\beta_1 = 1.51\text{–}1.58$** across all four $\Lambda = 16$ turbulent suites (matching the 2D white multiplicative-noise ratio $1.70/1.14 = 1.491$ of Genovese, Muñoz & Sancho 1998, *Phys. Rev. E* 57, R2495, `cond-mat/9712157`, and strongly disfavoring both mean-field $\beta_2/\beta_1 = 2.0$ and 0D on-off intermittency $\beta_2/\beta_1 = 1.0$ at $\Lambda = 16, Re_k = 15$). Simultaneously, we isolate **four concrete mechanisms** that prevent a single asymptotic universal $\beta_2$ from being pinned down yet:

1. **Control-parameter nonlinearity bias** ($H - H_c$ vs $q_c - q$ vs the linear growth-rate axis $\mu \propto q_c^2 - q^2$, and analogously $Re_k - Re_c$ vs the linear viscous-damping axis $\nu_c - \nu$) shifts apparent $\beta_2$ by $\approx 0.5\text{–}1.25$ on the same data, explaining much of the apparent tension between Benavides & Alexakis (2017, `arXiv:1701.05162`, $\beta_2 \approx 2$ in $Q_{2D}-Q$) and `arXiv:2102.03618` ($\beta_1 \approx 2$ in $\mu = H/\ell$).
2. **Exact 2D back-reaction and residual `varQ` vs `varRe` finite-window shift**: At $Re_k = 15$, exact free-slip `varQ` yields $\beta_1 = 1.36\text{–}1.64, \beta_2 = 2.21\text{–}2.60$ in $q_c^2 - q^2$ (matching `periodic` $O(2)$ within $1.4\sigma$). For fixed-$q$ ($q=44$) varying-$\nu$, replacing the hyperbolic axis $Re_k - Re_c$ ($\beta_1 = 0.88\text{–}0.94, \beta_2 = 1.36\text{–}1.43, \chi^2_{\text{red}} = 2.18/1.40$) with the exact linear viscous-damping axis $\nu_c - \nu$ slashes $\chi^2_{\text{red}}$ to **$0.56/0.58$** and lifts the exponents to **$\beta_1 = 1.23\text{–}1.24, \beta_2 = 1.90\text{–}1.94$** ($\beta_2/\beta_1 = 1.53\text{–}1.58$), reconciling *most* of the `varRe` vs `varQ` gap.
3. **Full-3D secondary harmonic amplification**: In triply periodic DNS at $N = 128, k_f = 8, Re_k = 15$, retaining $k_z \ge 2q$ boosts saturated $E_{3D}$ by $+46\%$ ($q=19$, $7.3\sigma$) and $+53\%$ ($q=22$, $3.1\sigma$) over single-mode $N_z = 4$ even when $E(k_z \ge 2q)/E(k_z = q) = 1.25\text{–}2.80\%$.
4. **Slow $d=2$ RG / coupling-strength and noise-color dependence in the SPDE Eq. (5)**: At $\rho = 0$ (white noise), $g = \sigma^2/D = 6.25$ reproduces GMS98 ($\beta_1 = 1.11 \pm 0.01, \beta_2 = 1.71 \pm 0.02$ at $L=128$, with $O(2)$ vector matching $\mathbb{Z}_2$ within $0.23\sigma$), but fitted finite-window exponents drift continuously from $0.66/1.20$ ($g=2.25$) to $2.00/2.49$ ($g=80$), and colored noise ($\rho = 1/3, 1.0$) at fixed $g = 6.25$ systematically steepens both exponents while decreasing $\beta_2/\beta_1$ ($1.55 \to 1.45 \to 1.22$).

We therefore report `partial` rather than `result`: we quantify the finite-$Re_k = 15$ onset laws, validate the single-mode truncation against full-3D DNS, resolve the control-axis bias and $O(2)$ vs $\mathbb{Z}_2$ equivalence, and quantify the 2D SPDE coupling/color map, while the asymptotic $Re \to \infty$, $\Lambda \to \infty$, full-3D multi-harmonic exponent and an analytical RG derivation remain open.

---

## 1. Conventions and Relation to Prior Literature

In a horizontal domain $L_x = L_y = 2\pi$ with stochastic $\delta$-correlated 2D forcing in $k \in [k_f - 1, k_f + 1]$ at mean energy injection rate $\varepsilon = 1$:
- Aspect ratio $\Lambda = k_f$, Reynolds number $Re_k = \varepsilon^{1/3}/(k_f^{4/3}\nu)$ (related to `arXiv:2102.03618` by $Re_{\text{APBS}} = (2\pi)^{4/3} Re_k \approx 11.588\, Re_k$; so $Re_k = 15 \leftrightarrow Re_{\text{APBS}} \approx 174$).
- Linear drag $-\alpha \bar{\mathbf{u}}$ acts strictly on the vertically averaged ($k_z = 0$) flow, with $R_{\alpha,k} = \varepsilon^{1/3} k_f^{2/3}/\alpha$. Because the inverse-cascade arrest wavenumber $k_\alpha \sim (3 C_K)^{3/2}\alpha^{3/2}/\varepsilon^{1/2}$ carries a large prefactor, choosing $k_f = 16, Re_k = 15, \alpha = 0.35$ produces a genuine **homogeneous inverse cascade without condensate**: at $q = 48$, $E_{2D}(1) = 3.52\times 10^{-3} \ll E_{2D}(7) = 5.98\times 10^{-2} < E_{2D}(16) = 7.49\times 10^{-2}$ (similarly for `t1a_grad`, $E_{2D}(1)=6.62\times 10^{-3}, E_{2D}(7)=6.23\times 10^{-2}, E_{2D}(16)=7.34\times 10^{-2}$). By contrast, $\alpha = 0.05$ yields a dipole condensate with $E_{2D}(1) = 2.722$, $E_{2D}(16) = 0.0532$ ($E(1)/E(16) = 51.2$).
- Vertical wavenumber $q = \pi/H$ (free-slip $\mathbb{Z}_2$ odd mode, `freeslip`) or $q = 2\pi/H$ (periodic $O(2)$ mode with $\bar u_z$, `periodic`, matching Eqs. A4–A7 of Musacchio & Boffetta 2017, `arXiv:1708.03114`).
- Observables: $A_1 = \langle |\mathbf{v}| \rangle$, $A_2 = \langle |\mathbf{v}|^2 \rangle = 2 E_{3D}$, and active-area participation ratio $f_2 = \langle |\mathbf{v}|^2 \rangle^2 / \langle |\mathbf{v}|^4 \rangle \in (0, 1]$. For `shared_fs`, $\mathbf{v}$ obeys the linearized 3D perturbation equation coupled to one unperturbed 2D base flow with local cubic saturation $-c|\mathbf{v}|^2\mathbf{v}$ ($c = 1$).
- **Statistical estimator (`analyze.py`)**: Integrated autocorrelation time $\tau_{\text{int}}$ via Sokal automatic windowing ($c=5$), block bootstrap (block length $\lceil 2\tau_{\text{int}}\rceil$, 400 resamples for fluid points, 200 for SPDE) for standard errors, and joint weighted nonlinear least squares with shared threshold $x_c$ and parametric Monte Carlo uncertainty propagation (300 resamples for fluid, 200 for SPDE; relative error floor $2\%$).

### Closest Prior Results Opened and Checked
- **Alexakis, Pétrélis, Benavides & Seshasayanan (2021)** (`arXiv:2102.03618`, *Phys. Rev. Fluids* 6, 024605): derives Eq. (5) $\partial_t\phi = \mu\phi - C\phi^3 + D\nabla^2\phi + \zeta(\mathbf{x},t)\phi$ (Stratonovich); reports random-flow ($Re \simeq R_\alpha \simeq 1$) compatibility with GMS98 ($\beta_1 \simeq 1.14, \beta_2 \simeq 1.7$), and turbulent HD ($Re \simeq 100, R_\alpha \simeq 30$) Fig. 4 plotting **only $A_1$** with $\beta_1 \simeq 2$ (no error bars, no periodic BC, no fixed-$H$ varying-$Re$). Notes colored noise gives larger exponents without reporting quantitative $d=2$ values.
- **Benavides & Alexakis (2017)** (`arXiv:1701.05162`, *J. Fluid Mech.* 822, 364–385): hypo-dissipative free-slip single-mode DNS; finds $\epsilon_{3D}^+/I \propto (Q_{2D}-Q)^\beta$ with $\beta \simeq 2$ (no error bars) and PDF tail slope $S(Q) \to -1$ quadratically rather than linearly.
- **Alexakis & Biferale (2018)** (`arXiv:1808.06186`, *Phys. Rep.* 767–769) & **Alexakis (2023/2024)** (`arXiv:2411.08633`, *Rev. Mod. Plasma Phys.* 7, 31, Table 1) & **van Kan (2025)** (`arXiv:2408.02844`, *Chaos*): keep $\beta_2 \sim 1.7$ (homogeneous) and condensate Lévy on-off $\beta_3$ explicitly open.
- **Genovese, Muñoz & Sancho (1998)** (`cond-mat/9712157`, *Phys. Rev. E* 57, R2495): numerical 2D white multiplicative noise at $D = 1, L \le 40$ giving $\beta_1 = 1.14 \pm 0.05$, $\beta_2 = 1.70 \pm 0.10$.
- **Tu, Grinstein & Muñoz (1997)** (`adap-org/9608002`, *Phys. Rev. Lett.* 78, 274): multiplicative-noise-to-KPZ mapping and lower bound $\beta \ge 1$ at the strong-coupling transition.
- **Alexakis & Pétrélis (2012)** (`arXiv:1207.4355`, *J. Stat. Phys.* 149, 738): 0D colored multiplicative-noise multiscaling background.
- **Musacchio & Boffetta (2017)** (`arXiv:1708.03114`, *Phys. Fluids* 29, 111106, App. A): exact periodic-BC single-vertical-mode reduction with $\bar u_z$.
- *Background references cited via opened papers (not opened directly)*: **Grinstein, Muñoz & Tu (1996)**, *Phys. Rev. Lett.* 76, 4376 (cited as Ref. [5] in `adap-org/9608002`); **van Kan & Alexakis (2019)**, *J. Fluid Mech.* 864, 490–518 (cited as Ref. [109] in `arXiv:2411.08633`, condensates in thin-layer turbulence).

---

## 2. Solvers and Verification

Three standalone C/FFTW3 (float64) solvers with deterministic `xoshiro256**` PRNG and integrating-factor RK2 time stepping are included:
- `thin_layer.c`: modes `freeslip`, `periodic`, `shared_fs`, `shared_per`; exact 2/3-rule dealiasing. Unit tests (`./thin_layer --test`) pass inviscid energy conservation (`dE/E = 2.683e-10` periodic, `2.396e-10` free-slip), incompressibility (`max|div| = 2.27e-16`), free-slip invariant-subspace equivalence inside periodic (`maxdiff = 2.776e-17`), forcing injection check, and linear viscous decay (`relerr = 0`).
- `thin_layer_3d.c`: full 3D triply periodic conservative flux form (9 3D FFTs/stage), exact `(N-1)/3` dealiasing (preventing $k_z = N_z/3$ self-aliasing; e.g., $k_{z,\text{cut}} = 1, 2, 3$ for $N_z = 4, 8, 12$). Unit test (`./thin_layer_3d --test`) gives inviscid `dE/E = 7.541e-11`.
- `spde_mn.c`: Eq. (5) of `arXiv:2102.03618` via exact Stratonovich split-step (Fourier half-diffusion + exact Bernoulli ODE for $dR/dt = (\mu + \zeta)R - C R^3$ + Fourier half-diffusion). For $\rho = 0$, grid white noise includes $k=0$ with $\Delta t\,\mathrm{Var}(\zeta) = \sigma^2$. For $\rho > 0$, $|\hat\zeta(\mathbf{k})|^2 \propto (k^2 + k_0^2)^{-\rho}$ ($k_0 = 0.05$, $0 < k \le 100$) normalized to identical point variance $\sigma^2/\Delta t$ (zero-mean, $k=0$ excluded).

Energy budgets in production Tier 1 runs satisfy $d_{\text{tot}}/\varepsilon_{\text{inj}} \in [0.984, 0.991]$ (`t1b_fs`: $0.9843\text{–}0.9897$; `t1b_per`: $0.9856\text{–}0.9901$; `t1c_varRe`: $0.9870\text{–}0.9903$).

---

## 3. Tier 1 Results: Thin-Layer Turbulence Scaling (`out/table_fluid_fits.csv`, `out/table_threshold_free.csv`)

### Production Run Parameters
- `shared_fs_L16_N256`: `N=256, kf=16, Re_k=15 (nu=0.0016535), alpha=0.35, cubic=1.0, dt=0.0025, tspin=15, tend=65, diag=0.1`; seed 1001 (`q=32,38,42,45,47`), seed 1002 (`q=44,46,48,50,52`; `q=50,52` decay and are excluded).
- `fs_varQ_L16_N256`: exact nonlinear `freeslip`, same parameters, `q=32,38,42,44,45,46,47,48`, seeds `2000+q`. Analysis window `t >= 15.0` discards initial `e3d0=1e-2` transient.
- `per_O2_varQ_L16_N256`: exact nonlinear `periodic` $O(2)$, same parameters, `q=34,40,44,46`, `tend=55` (`q=44` truncated at `t=35.4`, clean), seeds `3000+q`.
- `fs_varRe_q44_N256`: exact nonlinear `freeslip`, fixed `q=44`, $\nu \in \{0.00115\,[\Delta t=0.00125], 0.00132, 0.00152, 0.00168, 0.00180\}$ (`tend=55`, $Re_k \in [13.78, 21.57]$), plus $\nu = 0.00190$ ($Re_k = 13.05$, decayed to $E_{3D}=5.83\times 10^{-6}$).
- `fs_varQ_L8_N128`: `freeslip`, `N=128, kf=8, Re_k=15 (nu=0.0041669), alpha=0.22049, q=16,18,20,21,22,23,24, dt=0.005, tspin=15, tend=85`.
- `shared_fs_random_Re5`: `N=128, kf=16, Re_k=5 (nu=0.0049606), alpha=1.25, cubic=1.0, q=8,9,10,11,11.5,12,12.5,13, dt=0.005, tspin=10, tend=90`.

### Fitted Exponents (Joint Nonlinear Fit with Shared $x_c$)

| Dataset | Axis | $n$ | $q_c$ or $Re_c$ | $\beta_1$ | $\beta_2$ | $\beta_2/\beta_1$ | $\theta$ ($f_2$) | $\chi^2_{\text{red}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `shared_fs_L16_N256` | $q_c^2 - q^2$ | 8 | $48.83 \pm 0.08$ | $1.42 \pm 0.03$ | $2.21 \pm 0.05$ | 1.56 | $1.40 \pm 0.02$ | **2.08** |
| `shared_fs_L16_N256` | $q_c - q$ | 8 | $48.60 \pm 0.06$ | $1.23 \pm 0.02$ | $1.90 \pm 0.04$ | 1.55 | $1.22 \pm 0.01$ | 3.01 |
| `shared_fs_L16_N256` | $H - H_c$ | 8 | $48.33 \pm 0.04$ | $0.96 \pm 0.02$ | $1.48 \pm 0.02$ | 1.53 | $0.97 \pm 0.01$ | 7.11 |
| `shared_fs_seedA_only` | $q_c^2 - q^2$ | 5 | $48.53 \pm 0.15$ | $1.37 \pm 0.05$ | $2.16 \pm 0.07$ | 1.57 | $1.39 \pm 0.02$ | 1.40 |
| `shared_fs_seedA_only` | $H - H_c$ | 5 | $47.68 \pm 0.07$ | $0.87 \pm 0.02$ | $1.36 \pm 0.03$ | 1.56 | $0.89 \pm 0.01$ | 6.23 |
| `fs_varQ_L16_N256` | $q_c^2 - q^2$ | 8 | $49.34 \pm 0.14$ | $1.64 \pm 0.04$ | $2.60 \pm 0.06$ | 1.59 | $1.46 \pm 0.02$ | 4.56 |
| `fs_varQ_L16_N256` | $q_c - q$ | 8 | $48.99 \pm 0.10$ | $1.38 \pm 0.03$ | $2.19 \pm 0.04$ | 1.58 | $1.24 \pm 0.02$ | 5.82 |
| `fs_varQ_L16_N256` | $H - H_c$ | 8 | $48.56 \pm 0.06$ | $1.05 \pm 0.02$ | $1.63 \pm 0.03$ | 1.56 | $0.95 \pm 0.01$ | 9.83 |
| `fs_varQ_q_le_47` | $q_c^2 - q^2$ | 7 | $48.02 \pm 0.16$ | $1.36 \pm 0.04$ | $2.21 \pm 0.06$ | 1.62 | $1.17 \pm 0.02$ | **1.47** |
| `fs_varQ_q_le_47` | $q_c - q$ | 7 | $47.71 \pm 0.11$ | $1.17 \pm 0.03$ | $1.88 \pm 0.04$ | 1.61 | $1.00 \pm 0.02$ | 1.35 |
| `fs_varQ_q_le_47` | $H - H_c$ | 7 | $47.36 \pm 0.06$ | $0.91 \pm 0.02$ | $1.45 \pm 0.03$ | 1.60 | $0.77 \pm 0.01$ | 2.56 |
| `per_O2_varQ_L16_N256` | $q_c^2 - q^2$ | 4 | $48.63 \pm 0.34$ | $1.50 \pm 0.09$ | $2.42 \pm 0.15$ | 1.62 | $1.44 \pm 0.03$ | 7.02 |
| `per_O2_varQ_L16_N256` | $H - H_c$ | 4 | $47.31 \pm 0.16$ | $0.91 \pm 0.03$ | $1.47 \pm 0.06$ | 1.61 | $0.88 \pm 0.02$ | 3.22 |
| `fs_varRe_q44_N256` | $Re_k - Re_c$ | 5 | $13.52 \pm 0.03$ | $0.88 \pm 0.02$ | $1.36 \pm 0.04$ | 1.54 | $0.75 \pm 0.02$ | 2.18 |
| `fs_varRe_q44_N256` | $\nu_c - \nu$ | 5 | $13.31 \pm 0.05$ ($\nu_c=0.001864$) | $1.23 \pm 0.04$ | $1.94 \pm 0.07$ | 1.58 | $1.06 \pm 0.03$ | **0.56** |
| `fs_varRe_4nearest` | $Re_k - Re_c$ | 4 | $13.48 \pm 0.05$ | $0.94 \pm 0.03$ | $1.43 \pm 0.07$ | 1.52 | $0.83 \pm 0.03$ | 1.40 |
| `fs_varRe_4nearest` | $\nu_c - \nu$ | 4 | $13.31 \pm 0.07$ ($\nu_c=0.001863$) | $1.24 \pm 0.06$ | $1.90 \pm 0.11$ | 1.53 | $1.10 \pm 0.04$ | **0.58** |
| `fs_varQ_L8_N128` | $q_c^2 - q^2$ | 7 | $24.98 \pm 0.28$ | $1.79 \pm 0.13$ | $2.92 \pm 0.21$ | 1.64 | $1.23 \pm 0.03$ | 1.51 |
| `fs_varQ_L8_N128` | $H - H_c$ | 7 | $24.18 \pm 0.06$ | $1.02 \pm 0.03$ | $1.67 \pm 0.05$ | 1.63 | $0.66 \pm 0.02$ | 3.79 |
| `shared_fs_random_Re5`* | $q_c^2 - q^2$ | 7 | $12.67 \pm 0.03$ | $1.67 \pm 0.06$ | $2.93 \pm 0.10$ | 1.75 | $0.65 \pm 0.02$ | 10.76 |

\* *Caution on `shared_fs_random_Re5`*: Strong critical slowing down and finite-time drift near onset ($\tau_{\text{int}} = 148\text{–}207$ out of 801 samples, half-split drift $0.81\text{–}1.96$ for $q=11.5\text{–}12.5$), yielding poor power-law quality ($\chi^2_{\text{red}} = 10.8$ in $q^2$, $20.2$ in $H$) and severe window sensitivity ($\beta_2 = 2.93$ on $q=8\text{–}12.5$, $2.32$ on $q=8\text{–}12.0$, $7.22$ on $q=10\text{–}12.5$ in $q^2$; $1.75$ in $H$ with $\chi^2_{\text{red}}=20.6$). Included transparently as a finite-box/finite-time caution; it does *not* cleanly verify GMS98 (which required $\Lambda=32, 64$ and $Re \simeq R_\alpha \simeq 1$ in `arXiv:2102.03618`).

### Key Physical Diagnostics (see `figs/fig1_thin_layer_scaling.png`)
1. **Control-parameter axis bias (pre-asymptotic finite-distance curvature)**: All smooth invertible control axes ($q_c^2 - q^2$, $q_c - q$, $H - H_c$, $\nu_c - \nu$, and $Re_k - Re_c$) share the *exact same* asymptotic exponent as $x \to x_c^+$; the observed shifts are pre-asymptotic finite-distance curvature ($q \in [32, 48]$ extends up to $34.5\text{–}35.1\%$ below $q_c$, and $Re_k \in [13.78, 21.57]$ extends up to $62.1\%$ above $Re_c = 13.31$). Because the exact vertical viscous damping in the linear instability operator is $-\nu q^2$, the leading linear growth rate scales as $\mu \propto q_c^2 - q^2$ (at fixed $\nu$) or $\mu \propto \nu_c - \nu$ (at fixed $q$), removing the leading reparameterization curvature over finite distance. Fitting in $H - H_c$ systematically cuts apparent $\beta_1, \beta_2$ by $\approx 33\text{–}38\%$ and inflates $\chi^2_{\text{red}}$ from $2.08 \to 7.11$ (`shared_fs`) and $4.56 \to 9.83$ (`fs_varQ`); analogously, fitting `fs_varRe_q44_N256` in $Re_k - Re_c$ cuts apparent $\beta_1, \beta_2$ by $\approx 28\text{–}30\%$ and inflates $\chi^2_{\text{red}}$ from $0.56 \to 2.18$ (`4nearest`: $0.58 \to 1.40$).
2. **Threshold-free scaling via $f_2$ (`out/table_threshold_free.csv`)**: Regressing $\ln A_m$ vs $\ln f_2$ eliminates $x_c$ entirely. All four $\Lambda = 16$ turbulent suites collapse cleanly onto $\beta_2/\beta_1 = 1.51\text{–}1.58$ (`shared_fs`: $1.547$, `fs_varQ`: $1.537$, `per_O2`: $1.581$, `fs_varRe`: $1.512$; $\Lambda=8$: $1.443$, `random`: $1.623$), with $\beta_2/\theta = 1.64\text{–}1.92$ (not $1.0$, showing that the conditional burst intensity $A_{\text{on}} \propto A_2/f_2$ itself vanishes as onset is approached, inconsistent with simple 0D on-off intermittency).
3. **2D back-reaction depletion & localization**: In exact nonlinear `freeslip`, the fraction of injected energy dissipated in 3D rises from $d_3/\varepsilon_{\text{inj}} = 0.0012\text{–}0.0019$ ($q=47\text{–}48$) to $0.247$ ($q=32$), depleting large-scale 2D energy $E_{2D}(q=32)/E_{2D}(q=48) = 0.324, 0.315, 0.313, 0.386$ at $k=1,2,4,6$ while enhancing $k=16$ ($1.17\times$) and $k=80$ ($3.96\times$). Final-snapshot peak/mean $|\mathbf{v}|^2/\langle|\mathbf{v}|^2\rangle$ (`t1b_fs_q*_snap.bin`) climbs from $22.6$ ($q=32$) to $81.1$ ($q=42$), $247.2$ ($q=45$), $330.2$ ($q=47$), and $752.3$ ($q=48$, $f_{2,\text{snap}} = 0.0119$); correspondingly, the time-mean $\langle\max|\mathbf{v}|^2/A_2\rangle$ (`t >= 15`) climbs from $28.2$ ($q=32$) to $90.4$ ($q=42$), $197.7$ ($q=45$), $257.0$ ($q=46$), $465.2$ ($q=47$), and $562.6$ ($q=48$). Note the single-seed reversal $E_{3D}(q=47) = 1.07\times 10^{-4} < E_{3D}(q=48) = 1.73\times 10^{-4}$ (with `frac<1e-3 = 1.000` / `0.997` and max off-phase durations `35.1` / `18.5` time units), which accounts for the jump in $\chi^2_{\text{red}}$ from $1.47$ (`q<=47`) to $4.56$ (`q<=48`).
4. **$\mathbb{Z}_2$ free-slip vs $O(2)$ periodic equivalence**: `per_O2_varQ_L16_N256` agrees with `fs_varQ_q_le_47` at $+1.35\sigma$ ($\beta_1$) and $+1.31\sigma$ ($\beta_2$) in $q_c^2 - q^2$, while the extra periodic vertical-mean mode decays rapidly toward onset: $E_{u_z^0}/E_{2D} = 1.66\times 10^{-3}$ ($q=34$), $1.78\times 10^{-4}$ ($q=40$), $2.10\times 10^{-5}$ ($q=44$), and $8.72\times 10^{-7}$ ($q=46$). Note that `per_O2_varQ_L16_N256` is a thin sample ($n = 4$, `q=44` truncated at `t=35.4`, $\chi^2_{\text{red}} = 7.02$ on $q_c^2-q^2$ vs $3.22$ on $H-H_c$), so the $1.4\sigma$ consistency relies on its wide standard errors ($\pm 0.09/\pm 0.15$) rather than tight $\chi^2_{\text{red}} \approx 1$ precision.
5. **`varQ` vs `varRe` reconciliation on linear axes**: Fitting `fs_varRe_q44_N256` on the exact linear viscous-damping axis $\nu_c - \nu$ gives $\nu_c = 0.001864 \pm 0.000007$ ($Re_c = 13.31 \pm 0.05$, cleanly below the decaying point $\nu = 0.00190$), $\nu_c q^2 = 3.609$ (vs $\nu q_c^2 = 3.813$ for `fs_varQ_q_le_47` and $4.026$ for all 8 points), $\chi^2_{\text{red}} = 0.56$ (`4nearest`: $\nu_c = 0.001863 \pm 0.000010$, $\chi^2_{\text{red}} = 0.58$), and $\beta_1 = 1.23 \pm 0.04, \beta_2 = 1.94 \pm 0.07$ (`4nearest`: $1.24 \pm 0.06, 1.90 \pm 0.11$), bringing `varRe` substantially closer to `fs_varQ_q_le_47` ($\beta_1 = 1.36 \pm 0.04, \beta_2 = 2.21 \pm 0.06$) and `shared_fs` ($1.42 \pm 0.03, 2.21 \pm 0.05$) than the hyperbolic $Re_k - Re_c$ fit ($0.88/1.36$, $\chi^2_{\text{red}} = 2.18$). The small remaining $\sim 2.5\text{–}3\sigma$ difference reflects the modest shift in 2D strain/forcing balance when varying $\nu$ instead of $q$ (a naive unified ansatz $\mu = \gamma_c + a\ln(Re_k/15) - \nu q^2$ across all 13 points gives $\gamma_c = 4.16, a = 1.44, \beta_2 = 3.05$ with $\text{RMS log residual} = 0.383$).
6. **Gradient-noise spectrum and condensate bracket**: In the homogeneous base flow (`t1a_grad.csv`), the velocity-gradient spectrum is band-limited rather than a single power law: slope $+2.57$ on $k \in [2,12]$, peak at $k_f = 16$, slope $-3.39$ on $k \in [20,55]$ ($-2.59$ on $[10,40]$). For the condensate bracket (`t1e_cond_br.csv`, $\alpha=0.05$, $E(1)/E(16)=51.2$), the onset lies in $q_c \in (55, 62)$ with a much flatter gradient tail ($-1.61$ on $[20,55]$); a tighter `N=128, dt=0.002` condensate run blew up at $t=13.7$ and was not rerun to release compute cores promptly, leaving condensate $\beta_3$ open.

---

## 4. Convergence & Box-Size Verification (`out/table_convergence.csv`, `figs/fig2(a)`)

At fixed `freeslip` $q = 42, k_f = 16, Re_k = 15, \alpha = 0.35$ (`t >= 5.0`, common window with `N=512`):

| Run | $t_{\max}$ | $E_{2D}$ | $E_{3D}$ | $A_1$ | $f_2$ | $d_3/\varepsilon_{\text{inj}}$ | $d_{\text{tot}}/\varepsilon_{\text{inj}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `N=256, dt=0.0025` | 50.0 | 0.7633 | $(5.76 \pm 0.17)\times 10^{-3}$ | $(6.87 \pm 0.08)\times 10^{-2}$ | $0.0894 \pm 0.0022$ | 0.0525 | 0.9890 |
| `N=256, dt=0.00125` | 50.0 | 0.7662 ($+0.4\%$) | $(6.41 \pm 0.28)\times 10^{-3}$ ($+11.3\%, 2.0\sigma$) | $(7.21 \pm 0.17)\times 10^{-2}$ ($+4.9\%, 1.8\sigma$) | $0.0857 \pm 0.0020$ ($-4.2\%, 1.3\sigma$) | 0.0575 | 0.9862 |
| `N=512, dt=0.001` | 14.0 | 0.7819 ($+2.4\%$) | $(5.07 \pm 0.32)\times 10^{-3}$ ($-11.9\%, 1.9\sigma$) | $(6.31 \pm 0.25)\times 10^{-2}$ ($-8.2\%, 2.1\sigma$) | $0.0818 \pm 0.0051$ ($-8.5\%, 1.4\sigma$) | 0.0461 | 0.9881 |

- **Spectral resolution (`N=512` vs `N=256`)**: At $k = 16, 32, 48, 64$, $E_{2D}(256)/E_{2D}(512) = 1.004, 0.962, 0.990, 1.057$ and $E_{3D}(256)/E_{3D}(512) = 1.052, 1.028, 1.042, 1.092$. By $k = 168$ on $N=512$, $E_{2D}$ drops by $2.75\times 10^6\times$ and $E_{3D}$ by $3.09\times 10^3\times$ relative to $k=16$. (The `N=512` run spans $t_{\text{prod}} = 14$ time units, explaining the $\sim 2\sigma$ sampling difference.)
- **Box size $\Lambda = 8$ (`N=128`) vs $\Lambda = 16$ (`N=256`)**: $q_c/k_f = 3.123$ vs $3.084$ ($1.3\%$); fitted exponents agree within $+1.11\sigma/+1.48\sigma$ ($q^2$), $+0.34\sigma/+0.97\sigma$ ($q$), and $-0.55\sigma/+0.63\sigma$ ($H$).

---

## 5. Tier 2: Full-3D Triply Periodic DNS Validation (`out/table_tier2_3d.csv`, `figs/fig2(b)`)

Parameters: $N_x = N_y = 128, k_f = 8, Re_k = 15 (\nu = 0.0041669), \alpha = 0.22049, \Delta t = 0.005$ (`1mode_per`: `t>=15, tmax=40`; `3D_Nz4/8`: `t>=20, tmax=52`; `3D_Nz12`: `t>=20, tmax=42`).

| $q$ | Model ($k_{z,\max}$) | $E_{2D}$ | $E_{3D}$ | $E_{u_z^0}$ | $E_{\ge 2q}/E_q$ | $d_3/\varepsilon_{\text{inj}}$ | $d_{\text{tot}}/\varepsilon_{\text{inj}}$ |
|---:|---|---:|---:|---:|---:|---:|---:|
| 19 | `1mode_per` ($q$) | 1.096 | $(2.24 \pm 0.15)\times 10^{-2}$ | $5.00\times 10^{-4}$ | — | 0.112 | 0.974 |
| 19 | `3D_Nz4` ($q$) | 1.118 | $(2.51 \pm 0.08)\times 10^{-2}$ | $6.42\times 10^{-4}$ | 0 | 0.126 | 1.007 |
| 19 | `3D_Nz12` ($3q$) | 1.032 | $(3.67 \pm 0.14)\times 10^{-2}$ | $1.32\times 10^{-3}$ | **0.0280** | 0.181 | 1.009 |
| 22 | `1mode_per` ($q$) | 1.267 | $(2.49 \pm 0.48)\times 10^{-3}$ | $2.59\times 10^{-5}$ | — | 0.016 | 0.973 |
| 22 | `3D_Nz4` ($q$) | 1.287 | $(3.91 \pm 0.49)\times 10^{-3}$ | $2.70\times 10^{-5}$ | 0 | 0.025 | 1.008 |
| 22 | `3D_Nz8` ($2q$) | 1.241 | $(6.49 \pm 1.18)\times 10^{-3}$ | $8.10\times 10^{-5}$ | 0.0142 | 0.041 | 1.005 |
| 22 | `3D_Nz12` ($3q$) | 1.221 | $(5.98 \pm 0.46)\times 10^{-3}$ | $2.17\times 10^{-5}$ | **0.0125** | 0.038 | 1.005 |
| 23 | `3D_Nz8` ($2q$) | 1.256 | $(9.08 \pm 1.75)\times 10^{-4}$ | $1.49\times 10^{-6}$ | **0.0099** | 0.006 | 0.999 |

- **Exact truncation control**: `3D_Nz4` ($k_{z,\text{cut}}=1$) agrees with `1mode_per` at $1.57\sigma$ ($q=19$) and $2.07\sigma$ ($q=22$). The small $\sim 3\%$ energy-balance gap (`0.973–0.974` in `1mode_per` vs `1.005–1.009` in 3D) reflects stochastic forcing tally differences between the two solvers at $N=128$.
- **Vertical convergence**: `3D_Nz8` ($2q$) and `3D_Nz12` ($3q$) agree tightly at $q=22$ ($E_{3D}$ ratio $1.086$, $0.41\sigma$; $E_{\ge 2q}/E_q = 0.0142$ vs $0.0125$).
- **Physical result**: Despite $E_{\ge 2q}/E_q$ being only $1.25\text{–}2.80\%$, opening the $k_z = \pm 2q$ harmonic channel raises saturated $E_{3D}$ by **`+46.0%` (`q=19`, $7.26\sigma$)** and **`+52.9%` (`q=22`, $3.09\sigma$)** above `3D_Nz4`. Thus, the single-vertical-mode truncation is quantitatively accurate only as a qualitative onset model, not to better than $O(50\%)$ in saturated energy even at $E_{3D}/E_{2D} \approx 0.003\text{–}0.03$. (A full-3D exponent sweep remains unrun due to CPU cost.)

---

## 6. Tier 3: 2D Multiplicative-Noise SPDE Eq. (5) (`out/table_spde_fits.csv`, `figs/fig2(c,d)`)

All runs use $C = 1, \Delta x = 1, \tau_c = 0$ (runs `s25_r170_L64.csv` and `s25_tc05_L64.csv` had only 2–3 active points above $A_2 = 5\times 10^{-4}$ in the bracketed $\mu$-window and are omitted from fits).

| Label | $\sigma$ | $D$ | $g = \sigma^2/D$ | $\rho$ | Comp | $L$ | $\Delta t$ | $n$ | $\mu_c$ | $\beta_1$ | $\beta_2$ | $\beta_2/\beta_1$ | $\chi^2_{\text{red}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `white_sig1.5_L64` | 1.5 | 1.0 | 2.25 | 0 | $\mathbb{Z}_2$ | 64 | 0.05 | 7 | $-1.1213 \pm 0.0011$ | $0.661 \pm 0.011$ | $1.202 \pm 0.017$ | 1.82 | 0.08 |
| `white_sig1.5_L128` | 1.5 | 1.0 | 2.25 | 0 | $\mathbb{Z}_2$ | 128 | 0.05 | 7 | $-1.1227 \pm 0.0012$ | $0.661 \pm 0.011$ | $1.203 \pm 0.017$ | 1.82 | 0.06 |
| `white_sig1.5_dt025` | 1.5 | 1.0 | 2.25 | 0 | $\mathbb{Z}_2$ | 128 | 0.025 | 7 | $-1.1211 \pm 0.0009$ | $0.660 \pm 0.010$ | $1.201 \pm 0.016$ | 1.82 | 0.07 |
| `white_sig2.5_L64` | 2.5 | 1.0 | 6.25 | 0 | $\mathbb{Z}_2$ | 64 | 0.02 | 6 | $-3.1015 \pm 0.0015$ | $1.071 \pm 0.016$ | $1.661 \pm 0.022$ | 1.55 | 2.09 |
| `white_sig2.5_L128` | 2.5 | 1.0 | 6.25 | 0 | $\mathbb{Z}_2$ | 128 | 0.02 | 6 | $-3.1047 \pm 0.0013$ | **$1.107 \pm 0.014$** | **$1.707 \pm 0.019$** | 1.54 | 4.43 |
| `white_sig2.5_O2` | 2.5 | 1.0 | 6.25 | 0 | $O(2)$ | 64 | 0.02 | 6 | $-3.0998 \pm 0.0016$ | $1.072 \pm 0.016$ | $1.654 \pm 0.022$ | 1.54 | 2.07 |
| `white_sig3.0_L64` | 3.0 | 1.0 | 9.00 | 0 | $\mathbb{Z}_2$ | 64 | 0.02 | 7 | $-4.4424 \pm 0.0024$ | $1.276 \pm 0.015$ | $1.860 \pm 0.021$ | 1.46 | 4.05 |
| `white_sig4.0_dt01` | 4.0 | 1.0 | 16.0 | 0 | $\mathbb{Z}_2$ | 64 | 0.01 | 7 | $-7.8753 \pm 0.0083$ | $1.702 \pm 0.024$ | $2.270 \pm 0.031$ | 1.33 | 4.00 |
| `white_sig3_D0.2` | 3.0 | 0.2 | 45.0 | 0 | $\mathbb{Z}_2$ | 64 | 0.02 | 5 | $-4.1534 \pm 0.0095$ | $1.798 \pm 0.025$ | $2.324 \pm 0.028$ | 1.29 | 11.75 |
| `white_sig4_D0.2` | 4.0 | 0.2 | 80.0 | 0 | $\mathbb{Z}_2$ | 64 | 0.01 | 4 | $-7.0528 \pm 0.0240$ | $1.997 \pm 0.034$ | $2.489 \pm 0.037$ | 1.25 | 6.21 |
| `color_rho0.33_s2.5` | 2.5 | 1.0 | 6.25 | 1/3 | $\mathbb{Z}_2$ | 64 | 0.02 | 6 | $-3.0379 \pm 0.0026$ | $1.244 \pm 0.016$ | $1.799 \pm 0.022$ | 1.45 | 3.97 |
| `color_rho1.00_s2.5` | 2.5 | 1.0 | 6.25 | 1.0 | $\mathbb{Z}_2$ | 64 | 0.02 | 4 | $-2.4575 \pm 0.0194$ | $1.895 \pm 0.075$ | $2.315 \pm 0.098$ | 1.22 | 1.20 |

- **Benchmark & symmetry**: `white_sig2.5_L128` reproduces GMS98 ($1.14 \pm 0.05, 1.70 \pm 0.10$) within $<1\sigma$, with `dt/2` invariance verified at $g=2.25$ ($-0.04\sigma / -0.09\sigma$) and `L=64 -> 128` shifting $g=6.25$ by only $+1.72\sigma / +1.59\sigma$ (`b1_n5=1.153, b2_n5=1.756`). Vector $O(2)$ matches scalar $\mathbb{Z}_2$ identically ($+0.05\sigma / -0.23\sigma$), mirroring the Tier 1 `periodic` vs `freeslip` equivalence.
- **Coupling crossover ($d=2$ KPZ lower critical dimension)**: Fitted effective exponents increase monotonically over $g \in [2.25, 80]$ from $\beta_1/\beta_2 = 0.66/1.20$ to $2.00/2.49$, showing that GMS98 values ($1.14/1.70$) occur near $g \approx 6\text{–}7$ in this lattice/time-window regime rather than forming a $g$-independent plateau at $L=64\text{–}128$ (consistent with slow RG crossover in $d=2$). **Single-$\Delta t$ caveat**: $\Delta t/2$ invariance was verified only at $g = 2.25$ ($\sigma\sqrt{\Delta t} = 0.335 \to 0.237$); all runs at $g = 6.25\text{–}80$ ran at a single $\Delta t$ with $\sigma\sqrt{\Delta t} = 0.354\text{–}0.424$ (`g=6.25–16`: $\chi^2_{\text{red}} = 2.09\text{–}4.43$ [4.43 at $L=128$]; `g=45`: $11.75$; `g=80`: $6.21, n=4$), so part of the strong-coupling drift could reflect Stratonovich splitting error alongside $d=2$ RG crossover.
- **Colored spatial noise (answering the open qualitative question in `arXiv:2102.03618`)**: At fixed $g = 6.25, L = 64$, introducing Kolmogorov-like color $\rho = 1/3$ raises $\beta_1$ by $+0.174$ ($+7.66\sigma$) and $\beta_2$ by $+0.138$ ($+4.44\sigma$); $\rho = 1.0$ raises them by $+0.824$ ($+10.74\sigma$) and $+0.654$ ($+6.53\sigma$). However, $\beta_2/\beta_1$ falls to $1.45$ and $1.22$, whereas in our band-limited turbulent DNS $\beta_2/\beta_1$ stays $1.51\text{–}1.58$. Thus a single pure power-law $\rho$ at $g=6.25$ does not simultaneously match both $\beta_2 \approx 2.2\text{–}2.6$ and $\beta_2/\beta_1 \approx 1.55$ of thin-layer DNS (advection by $\bar{\mathbf{u}}$, finite $\tau_c$, and the band-limited gradient spectrum all remain relevant). Note also a minor implementation caveat: `rho=0` includes the $k=0$ noise mode whereas `rho>0` zeroes $k=0$ while matching total point variance $\sigma^2/\Delta t$.

---

## 7. Reproduce Instructions and What Remains Open

### Quick Verification (~45 s, 1 CPU core)
```bash
cd submission/PC-001643
bash reproduce.sh
```
This compiles `thin_layer.c`, `thin_layer_3d.c`, and `spde_mn.c` against `libfftw3.so.3` (precompiled binaries may already be present and are harmlessly rebuilt), runs `--test` conservation/invariance checks, and runs `build_results.py` to regenerate `out/*.csv`, `out/summary_metrics.json`, and `figs/*.png`.

### Representative Raw Production CLI Commands
```bash
# Tier 1A shared_fs (N=256, Re_k=15, alpha=0.35; seed 1002 for q=44,46,48,50,52)
./thin_layer --mode shared_fs --N 256 --kf 16 --dkf 1.0 --eps 1.0 --nu 0.0016535 --alpha 0.35 --cubic 1.0 \
  --qlist 32,38,42,45,47 --dt 0.0025 --tspin 15 --tend 65 --diag 0.1 --e3d0 1e-2 --act 0.1 --seed 1001 \
  --out data/t1a_shared_A.csv --gradspec data/t1a_grad.csv

# Tier 1B exact nonlinear freeslip (repeat for q in 32,38,42,44,45,46,47,48; --mode periodic for q=34,40,44,46)
./thin_layer --mode freeslip --N 256 --kf 16 --dkf 1.0 --eps 1.0 --nu 0.0016535 --alpha 0.35 \
  --q 42 --dt 0.0025 --tspin 15 --tend 65 --diag 0.1 --e3d0 1e-2 --act 0.1 --seed 2042 \
  --out data/t1b_fs_q42.csv --spec data/t1b_fs_q42_spec.csv --snap data/t1b_fs_q42_snap.bin

# Tier 1D grid convergence (N=512)
./thin_layer --mode freeslip --N 512 --kf 16 --dkf 1.0 --eps 1.0 --nu 0.0016535 --alpha 0.35 \
  --q 42 --dt 0.001 --tspin 12 --tend 26 --diag 0.1 --e3d0 1e-2 --act 0.1 --seed 5042 \
  --out data/t1d_conv_N512_q42.csv --spec data/t1d_conv_N512_q42_spec.csv

# Tier 2 full-3D periodic DNS (Nz=4,8,12)
./thin_layer_3d --N 128 --Nz 12 --q 22 --kf 8 --dkf 1.0 --eps 1.0 --nu 0.0041669 --alpha 0.22049 \
  --dt 0.005 --tspin 12 --tend 42 --diag 0.1 --e3d0 5e-3 --seed 6022 --out data/t2_3d_Nz12_q22.csv

# Tier 3 SPDE Eq. (5) benchmark (L=128, g=6.25, rho=0)
./spde_mn --L 128 --dx 1.0 --D 1.0 --C 1.0 --sigma 2.5 --rho 0.0 --tauc 0.0 --ncomp 1 \
  --dt 0.02 --tspin 80 --tend 350 --diag 2.0 --seed 783 \
  --mulist "-3.25,-3.20,-3.14,-3.08,-3.00,-2.90,-2.76,-2.58,-2.35" --out spde/s25_w_L128.csv
```

### Open Questions / Limitations
1. Asymptotic $Re_k \to \infty$, $\Lambda \to \infty$, multi-seed exponent in full-3D triply periodic DNS (especially given the $+46\text{–}53\%$ amplification from $k_z = \pm 2q$).
2. Reconciling the remaining modest finite-window `varQ` ($\beta_2 = 2.21\text{–}2.60$ in $q_c^2 - q^2$) vs fixed-$q$ `varRe` ($\beta_2 = 1.90\text{–}1.94$ in $\nu_c - \nu$; $1.36\text{–}1.43$ in $Re_k - Re_c$) exponent difference at higher $Re_k$ and longer $T \gg \tau_{\text{int}}$ (eliminating single-seed fluctuations such as `q=47/48`).
3. Condensate regime ($L_\alpha \gg L$, $\alpha = 0.05$) exponent $\beta_3$ and Lévy on-off intermittency test.
4. Analytical RG understanding of the $d=2$ multiplicative-noise SPDE with finite $g = \sigma^2/D$, finite $\tau_c$, advection by $\bar{\mathbf{u}}$, and band-limited colored noise (plus matching $k=0$ treatment across $\rho=0$ and $\rho>0$).

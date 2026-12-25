# PC-003788: Extracting Physical Stochastic Gravitational-Wave Spectra from Nonlinear Cosmological Simulations

**Verdict:** `partial` (rigorous coordinate-invariant observer-based construction, symbolic/analytic 2nd-order checks, 5-resolution × 4-gauge full-GR convergence study up to $N=128$, warped-$\Sigma_{\rm i}$ coordinate-free test, and full-3D check — with explicit scope boundaries on active-sourcing $O(\Phi^2)$ contamination, caustics, and finite-box wave-zone evolution).

---

## 1. Exact Scope and Claim

Given a globally hyperbolic spacetime region $(\mathcal{M}, g_{\mu\nu}, T_{\mu\nu})$ produced by a full nonlinear $3+1$ general-relativistic cosmological simulation on a periodic domain in any admissible coordinate chart $x^\mu = (t, x^i)$ ($\alpha > 0$, $\gamma_{ij}$ positive definite, smooth invertible diffeomorphism, prior to observer caustics), we construct a **diffeomorphism-invariant observer-based extraction procedure** anchored to a physically specified initial spacelike Cauchy slice $\Sigma_{\rm i}$ and initial observer 4-velocity prescription $u_p^\mu(0)$ (here, the constraint-satisfying CMC/time-symmetric slice $\Sigma_{\rm i}$ with $K = \mathrm{const}$, $\Pi = 0$, and $u_p^\mu(0) = n_{\Sigma_{\rm i}}^\mu$).

We establish:
1. **Explicit construction:** Freely falling timelike geodesic observers $\{\gamma_p(\tau_p)\}$ carrying parallel-transported orthonormal tetrads $\{e_{\hat 0}^\mu = u_p^\mu, e_{\hat i}^\mu(\tau_p)\}$ exchange past-directed null rays $x_\gamma^\mu(\lambda)$ of invariant affine length $\lambda = R$ (normalized by $-(u_r\cdot k_\gamma)|_r = 1$) to record the exact redshift sky map $z(\tau_r, p_r; \hat n, R) = (u_e \cdot k_\gamma)|_e / (u_r \cdot k_\gamma)|_r - 1$ and emitter proper time $\tau_e$, with emitter 4-velocity $u_e^\mu$ located by exact shooting to the same physical congruence on $\Sigma_{\rm i}$.
2. **Spin-2 filtering & coordinate-free correlator:**
   - For a fixed geometric initial slice $\Sigma_{\rm i}$ (varying arbitrary evolution gauges $\alpha(t,x), \beta^i(t,x)$ for $t > t_{\rm i}$), the wavevector-aligned $(\ell \ge 3, m = \pm 2)$ spherical-harmonic filter applied to $\delta z \equiv (z - z_{\rm mono})/(1+z_{\rm mono})$ annihilates identically all linear scalar modes (monopole, Sachs–Wolfe, ISW including acoustic $c_s = 1/\sqrt{3}$, Doppler, scalar shear $E'_{,ij}$), all linear vector modes (shift/vorticity), and all local quadratic receptor-motion / synchronous-gauge shear terms ($n^i n^j V_{r,i}\Delta X_j$, $n^i n^j \Delta X_i \Delta X_j$, $n^i n^j E_{,i}^{S'} E_{,j}^{S'}$), to machine precision ($< 3\times 10^{-16}$ in numerical quadrature). Inverting the finite-baseline retarded-null-cone transfer matrix $T_{\ell,\pm 2}(k_{\rm com} L_{\rm com})$ over $\ell = 3,4,5,6$ reconstructs $\Omega_{\rm GW}^{\rm obs}(k_{\rm phys}; \tau_r)$.
   - When even the spatial coordinates on $\Sigma_{\rm i}$ are nonlinearly warped (Chart S2), coordinate-label FFTs break (4.7% shift and $2.4\times 10^{-6}$ mode leakage in our test), whereas the proper-volume-weighted, $SO(3)$-invariant Legendre sky auto-correlator $C_\ell(D=0; \tau_r)$ built from $P_\ell(\hat n_1\cdot\hat n_2)$ remains invariant to $3.4\times 10^{-6}$–$1.7\times 10^{-4}$ (while metric-TT, $\tilde A_{ij}$-TT, and York-TT disagree by $153\times$–$161\times$).
3. **Second-order weak-field check (`arXiv:2512.15704` & `arXiv:2111.09163`):**
   - Exact SymPy verification confirms both the exponential-metric relation $h_{ij}^{N(2)} = h_{ij}^{(2)} + \mathcal{P}_{ij}{}^{lk}(\sigma_l^{(1)}\sigma_k^{(1)} + E^{(1)}_{,lm}E^{(1)}_{,mk})$ (`2512.15704` Eq. (10)) and the linear-metric relation $h_{ij}^{S,tt} = h_{ij}^{N,tt} + X_{ij}^{tt} - Y_{ij}^{tt}$ (`2111.09163` Eq. (41), with $Y_{ij}$ in Eq. (42)), as well as the exact flat-Minkowski synchronous-gauge pathology: pulling flat space into Gaussian normal coordinates around $t = \epsilon(\cos X + \cos(X+Y))$ gives a **nonzero** flat-TT extrinsic curvature $K^{(2),\mathrm{TT}}_+(2,1) = \tau/10$ growing linearly in proper time ($\Omega_{\rm GW} \propto \tau^2$ in exact Minkowski space).
   - **Wave-zone / free-GW limit (Benchmark A & B1):** Recovers the exact analytic traveling GW power $\langle\dot h_{ij}^2\rangle = 1.1125\times 10^{-4}$ to $0.13\%$ ($1.11107\times 10^{-4}$ in both Chart N and Chart S, agreeing to $3.4\times 10^{-6}$ relative while metric-TT blows up $2.94\times$ and $\tilde A_{ij}$-TT blows up $4.39\times$, with non-$(2,1)$ leakage $\le 1.3\times 10^{-12}$), and in FLRW radiation-era Benchmark B1 ($\Phi = 0$, exact $h^{N(2)}$) recovers $\Omega_{\rm GW}^{N(2)}(k=1) = 3.824\times 10^{-6}$ vs exact $3.840\times 10^{-6}$ ($0.40\%$ error) at $\epsilon=0.05$ (`Chart N`), while at $\epsilon=0.01$ `m2` agrees to $1.2\%$ between Chart N and S (vs $10.8\times$ metric-TT, $2.03\times$ $\tilde A_{ij}$-TT, and $1.45\times$ York-TT).
   - **Important negative/honesty check — Active-sourcing scalar contamination (Benchmark B2):** With $\Phi^{(1)} \sim 7.3\times 10^{-3}$ active at both emission and reception alongside $h^{N(2)} \sim 1.15\times 10^{-4}$ (~100:1 scalar:tensor ratio), the $(\ell \ge 3, m=\pm 2)$ redshift multipole remains **strictly coordinate-invariant** across Chart N and Chart S (`1.6156e-10` vs `1.6147e-10` = $0.06\%$ at $k=1$; vs $33.2\times$ metric-TT and $1.94\times$ York-TT), **but** is $8000\times$ larger than the pure-GW B1 value (`2.02e-14`) due to $O(\Phi^2)$ emitter-side Doppler$^2$ and second-order lensing/Shapiro terms that acquire $\ell \ge 3, m = \pm 2$ structure through $e^{-i\mathbf{k}\cdot L\hat n}$. Thus, recovering *pure* $h_{ij}^{N(2)}$ from raw $(\ell\ge 3, m=\pm 2)$ sky maps requires either evaluating in the wave zone (where $\Phi$ has decayed relative to $h_{\rm GW}$) or subtracting the known second-order scalar lensing/emitter terms (matching `2512.15704`).
4. **Full-GR nonlinear demonstration & convergence:** Across **4 independent full $3+1$ BSSN Einstein–scalar evolutions** of the monodromy oscillon potential $V(\phi) = \frac{m^2 M^2}{2\alpha}[(1+\phi^2/M^2)^\alpha - 1]$ (`2112.07626`, $\alpha=0.18$, $M=0.1\,M_{\rm pl}$, $\kappa=8\pi G=1$, $m=1$, $L=16\,m^{-1}$, exact spectral-Newton initial data $H_{\rm res} \le 1.0\times 10^{-13}$ [$9.917\times 10^{-14}$ at $N=128$], $M_i \equiv 0$) at $N = 32, 48, 64, 96, 128$ (relied-on $N=96$, one beyond $N=128$, $2+1$D full 10-component metric):
   - Constraint and inter-gauge geodesic-clock residuals converge monotonically at **3.77–3.95 order** (matching our 4th-order BSSN scheme).
   - At $N = 128$ ($\tau_r = 7.0, R = 4.0$, $8\times 8$ observers, $12\times 12$ rays), pointwise redshift agrees to $\mathrm{rms}(\Delta z) = 9.92\times 10^{-7}$ (`sync`), $1.07\times 10^{-6}$ (`radiation`), and $3.14\times 10^{-7}$ (`1+log+Gamma`) relative to `1+log` ($z_{\rm mono} = 0.19781275 \pm 6\times 10^{-8}$), `m2(k=2)` agrees to **$0.0064\%$** (`1.67763e-6` to `1.67774e-6`), and `gw_obs(k=2)` agrees to **$0.067\%$** (`3.2873e-5` to `3.2895e-5`).
   - By contrast, on the exact same $N=128$ evolutions, standard `At-TT` (`2611.24581`/`2612.13345`) disagrees **persistently across all resolutions** by **$4.86\times$** at $k=2k_0$ (`3.566e-5` sync vs `7.341e-6` rad), **$13.7\times$** at $k=4k_0$, **$15.2\times$** at $k=5k_0$, and **$14.7\times$** at $k=6k_0$ (total $\Omega_{\rm GW}^{\tilde A}$: $1.67\times$); `met-TT` disagrees by **$2.08\times$** at $k=2k_0$ and **$3.22\times$** at $k=5k_0$ (total $\Omega_{\rm GW}^{\rm met}$: $1.36\times$); and slice-covariant York `Om_York` (`2111.09163`) is shift-invariant between `1+log` and `1+log+Gamma` ($0.003\%$) but slicing-dependent across `sync`/`radiation`/`1+log` ($0.9\%$, plus a $k=0$ Bianchi shear mode of $1.35\times 10^{-3}$ in 2D).
5. **Present-day propagation:** Expressing $f_0$ and $h^2 \Omega_{\rm GW,0}(f_0)$ strictly in terms of observer-measured invariants $(k_{\rm phys}, H_{\rm eff}, \rho_{\rm eff}, w_{\rm eff})$ reproduces `2612.13329` ($h^2\Omega_{\rm GW,0}/\Omega_{\rm GW} = 1.615\times 10^{-5}$ vs $1.62\times 10^{-5}$ for $g_*=106.75$) and `2611.24581v2` Eq. (49) ($3.175\times 10^{10}\,\mathrm{Hz}$ vs $3.2\times 10^{10}\,\mathrm{Hz}$ for $g_{S,*}=g_*=100\,g_0=336.3$).

**What is explicitly NOT claimed:**
- This is **coordinate (diffeomorphism) invariance for a fixed physical observer congruence**, NOT independence of the physical observer family (changing $\Sigma_{\rm i}$ or boosting $u_p^\mu(0)$ yields a different physical observable, as emphasized in `2111.09163` and `2409.01939`).
- We do **not** claim invariance across caustics ($\det(\partial \mathbf{x}/\partial\mathbf{X}) \le 0$), where geodesic congruences focus and intersect.
- We do **not** claim to solve the nonperturbative gravitational-wave backreaction (effective stress-energy tensor) problem, which `2512.15704` explicitly separates from observable strain.

---

## 2. Literature Triage (Opened Primary Sources)

All source papers listed in `files/problems.json` were downloaded as arXiv e-print LaTeX sources and read locally; no CAPTCHAs were bypassed:
- **Aurrekoetxea, Clough & Lim (2025)**, *Living Rev. Relativ.* 28, 5, `doi:10.1007/s41114-025-00058-z` (`arXiv:2409.01939`): distinguishes gauge vs slicing dependence and reviews NR GW extraction (still open problem).
- **Kou, Mertens, Tian & Zhou (2022)**, *Phys. Rev. D* 105, 123505 (`arXiv:2112.07626`): monodromy oscillon preheating potential $V(\phi)$ used in our runs; finds 1–2 orders of magnitude spurious enhancement in synchronous gauge vs `1+log` and radiation gauge.
- **Ota, Macpherson & Coulton (2022)**, *Phys. Rev. D* 106, 063521 (`arXiv:2111.09163`): York covariant TT extrinsic-curvature energy density $\rho_K$; proves spatial-diff invariance on a fixed slice ($\hat\rho_K = \rho_K$) but explicit slicing dependence ($\tilde\rho_K \neq \hat\rho_K$).
- **Domènech, Pi & Wang (2026)**, *Phys. Rev. Lett.* 136, 221402 (`arXiv:2512.15704`): second-order perturbative observable GW strain measured by geodesic clocks equals $h_{ij}^{N(2)}$; leaves nonlinear dynamics and GW energy density open.
- **Ugail (2026)**, `arXiv:2608.06383`: constraint-calibrated reliability gates for slice-normal electric/magnetic Weyl invariants $E_{ab}, B_{ab}$; does not construct a gauge-invariant GW spectrum.
- **Benedix, Currens, Giblin & Richards (2026)**, `arXiv:2611.24581v2`: full-GR FOPT simulation extracting $\Omega_{\rm GW}$ from flat-TT projection of $\tilde A_{ij}$ assuming $\alpha \approx 1$, small shift (Eq. (47)); gives present-day propagation formula (Eqs. (48)–(49)).
- **Ning, Zeng, Cai & Wang (2026)**, `arXiv:2612.13345` and companion PRL `arXiv:2612.13329`: full-GR SIGW simulations using coordinate TT projections of $q_{ij}$ (Eqs. (29)–(31), with $a_V/\mathcal{H}_V$ in Eqs. (32)–(34)) and $\tilde A_{ij}$ (Eq. (42)); explicitly notes no unique GW definition in inhomogeneous spacetimes and reports large geodesic-slicing and Gamma-driver artifacts.
- Additional 2025–2026 work checked: **Yuan et al. (2025)** `arXiv:2501.13691` (Sommerfeld filtering in perturbation theory), **Fontbuté et al. (2026)** `arXiv:2508.03799` (spherical-background Zerilli–Moncrief / Regge–Wheeler), **Ijjas (2023)** `arXiv:2304.07616` (gauge/frame-invariant diagnostics for contracting cosmologies). None resolves PC-003788.

---

## 3. Extraction Procedure

1. **Physical observer congruence:** Anchor on the geometrically defined initial slice $\Sigma_{\rm i}$ (here $K = \mathrm{const}$, $\Pi = 0$, $\tilde\gamma_{ij} = \delta_{ij}$, $\tilde A_{ij} = 0$). Launch timelike geodesics $\{\gamma_p(\tau_p)\}$ with $u_p^\mu(0) = n_{\Sigma_{\rm i}}^\mu$, carrying parallel-transported orthonormal tetrads $e_{\hat 0}^\mu = u_p^\mu$, $u_p^\nu \nabla_\nu e_{\hat i}^\mu = 0$ parameterized by exact proper time $\tau_p$.
2. **Multi-baseline geodesic-clock sky map:** At target proper time $\tau_r$, from each receptor $\gamma_r(\tau_r)$ integrate past-directed null geodesics with initial tangent $k_{\rm b}^\mu(0) = -u_r^\mu + n^{\hat i} e_{\hat i}^\mu$ on a Gauss–Legendre $\times$ uniform-azimuth quadrature grid $(\mu_m, \phi_p) \in S^2$ to invariant affine length $\lambda = R$ (normalized by $-(u_r\cdot k_\gamma)|_r = 1$). Locate the emitter worldline $\gamma_e$ through $x_e = x_\gamma(R)$ via Newton shooting on the smooth initial-slice map $\mathbf{X} \in \Sigma_{\rm i} \mapsto \mathbf{x}(\mathbf{X}; t_e)$ (simultaneously returning $\tau_e$, $u_e^\mu$, shooting residual, and Jacobian $\det(\partial\mathbf{x}/\partial\mathbf{X})$ to flag caustics). Record the exact cosmological redshift:
   $$1 + z(\tau_r, p_r; \hat n, R) = \frac{(u_e \cdot k_{\rm b})|_e}{(u_r \cdot k_{\rm b})|_r}.$$
3. **Background subtraction & spin-2 GW filter:** Compute the sky/observer monopole $z_{\rm mono}$ and $\delta z = (z - z_{\rm mono})/(1+z_{\rm mono})$ (matching `2512.15704` Eqs. (8) and (13)).
   - *(Fixed-$\Sigma_{\rm i}$ evolution-gauge mode):* Fourier transform over initial observer tags $\mathbf{X}_p \in \Sigma_{\rm i}$ (strictly invariant under all subsequent slicing $\alpha$ and shift $\beta^i$ choices!). Rotate $(\mu, \phi)$ into the wavevector-aligned frame $\hat z' = \hat k$ and project onto $Y_{\ell, \pm 2}(\theta_k, \phi_k)$ for $\ell = 3,4,5,6$, forming $b_{+,\ell} = \frac{1}{2}(a_{\ell,+2} + a_{\ell,-2})$ and $b_{\times,\ell} = \frac{1}{2i}(a_{\ell,+2} - a_{\ell,-2})$. Solve the $4\times 2$ least-squares retarded-null-cone system
     $$T_{\ell, +2}^{\pm}(k_{\rm com} L_{\rm com}) = \int_{S^2} d\Omega\, Y_{\ell,+2}^*(\theta_k,\phi_k)\, \frac{\sin^2\theta_k \cos 2\phi_k}{2}\, \frac{e^{i(\pm 1 + \cos\theta_k) k_{\rm com} L_{\rm com}} - 1}{i(\pm 1 + \cos\theta_k)}$$
     to extract $\dot h_{+,\times}^{\rm obs}(\tau_r, \mathbf{k}) = (A_+ + A_-) k_{\rm com}/a_{\rm eff}$ and $\Omega_{\rm GW}^{\rm obs}(k_{\rm phys}; \tau_r) = \sum_{\mathbf{k}\in\text{shell}} 2(|\dot h_+|^2 + |\dot h_\times|^2) / (12 H_{\rm eff}^2)$.
   - *(Fully coordinate-free spatial-diff mode, including warped $\Sigma_{\rm i}$):* Replace the $\mathbf{X}_p$ FFT with proper-volume-weighted pairwise correlations binned by invariant radar/optical distance $D_{pq}$ and Legendre polynomials $P_\ell(\hat n_1\cdot\hat n_2)$ (demonstrated here at $D=0$ across Charts N, S, and S2).
4. **Propagation to today:** From observer-measured $(k_{\rm phys}, H_{\rm eff}, \rho_{\rm eff}, w_{\rm eff})$ at $\tau_{\rm f}$ and $N_{\rm reh} = \ln(a_{\rm rh}/a_{\rm f})$ e-folds of constant-$w_{\rm eff}$ expansion prior to radiation domination:
   $$\Omega_{\rm GW,0} h^2 = \Omega_{\rm GW}^{\rm obs}\, \Omega_{r,0} h^2 \frac{g_*}{g_0}\left(\frac{g_{s,0}}{g_{s,*}}\right)^{4/3} e^{-(1-3w_{\rm eff})N_{\rm reh}}, \qquad f_0 = \frac{k_{\rm phys} e^{-N_{\rm reh}}}{2\pi\hbar}\left(\frac{g_{s,0}}{g_{s,*}}\right)^{1/3}\left(\frac{g_*}{g_0}\right)^{1/4}\left(\frac{\rho_{r,0}}{\rho_{\rm rh}}\right)^{1/4}.$$
   With PDG/Planck constants ($M_{\rm Pl}=2.43536\times 10^{18}\,\mathrm{GeV}$, $\Omega_{r,0}h^2=4.184\times 10^{-5}$, $g_0=3.363$, $g_{s,0}=3.909$, $g_*=g_{s,*}=106.75$):
   - $m = 10^{-5}\,M_{\rm Pl}$, immediate RD ($N_{\rm reh}=0$), using $N=64, n_\mu=n_\phi=20$ value $\Omega_{\rm GW}^{\rm obs}(2k_0) = 1.882\times 10^{-5}$ ($a_f=1.377, H_f=0.03744, k_{\rm phys}=0.5704$): $f_0 = 3.256\times 10^8\,\mathrm{Hz}$, $h^2\Omega_{\rm GW,0} = 3.040\times 10^{-10}$, $T_{\rm rh} = 8.06\times 10^{14}\,\mathrm{GeV}$ (at $N=128, n_\mu=n_\phi=12$: $h^2\Omega_{\rm GW,0} = 5.312\times 10^{-10}$).
   - $m = 10^{-5}\,M_{\rm Pl}$, $5$ e-folds oscillon MD ($w_{\rm eff}=0, N_{\rm reh}=5$): $f_0 = 9.328\times 10^7\,\mathrm{Hz}$, $h^2\Omega_{\rm GW,0} = 2.048\times 10^{-12}$, $T_{\rm rh} = 1.89\times 10^{13}\,\mathrm{GeV}$.
   - $m = 10^{-18}\,M_{\rm Pl}$, immediate RD: $f_0 = 103.0\,\mathrm{Hz}$, $h^2\Omega_{\rm GW,0} = 3.040\times 10^{-10}$.
   - $m = 10^{-27}\,M_{\rm Pl}$, immediate RD: $f_0 = 3.256\,\mathrm{mHz}$, $h^2\Omega_{\rm GW,0} = 3.040\times 10^{-10}$.

---

## 4. Analytical & Symbolic Verification

- `code/check_2nd_order_sympy2.py`: Exact SymPy evaluation of $g_{\mu\nu} + \epsilon\mathcal{L}_{\xi}g_{\mu\nu} + \frac{1}{2}\epsilon^2\mathcal{L}_{\xi}^2 g_{\mu\nu}$ for non-collinear modes $\mathbf{k}_1=(1,0,0), \mathbf{k}_2=(1,1,0) \to \mathbf{k}=(2,1,0)$ yields identically `h_exp + h_sig + h_EE = 0` (`2512.15704` Eq. (10)) and `h_lin + h_sig - h_pE - h_EE = 0` (`2111.09163` Eq. (41), with $Y_{ij}$ in Eq. (42)) for arbitrary `T, L, Phi, Psi, a(eta)`.
- `code/check_tidal_and_clock.py`: Exact Gaussian normal (synchronous) coordinates around $t = \epsilon(\cos X + \cos(X+Y))$ in **exact flat Minkowski space** give $K^{(2)}_{ij} = -\tau T_{,ik}T_{,kj}$ with TT mode $K^{(2),\mathrm{TT}}_+(2,1) = \tau/10$ (growing linearly in $\tau$), while York's covariant TT vanishes identically in flat Minkowski (becoming nonzero once $\Phi \neq 0$, as confirmed in Benchmark B1/B2).
- `code/test_m2_filter.py`: With scalar SW/ISW ($c_s=1/\sqrt{3}$), Doppler, scalar shear, vector, and local quadratic $V_i V_j$ terms $100\times$ larger than a GW, non-GW leakage into $(\ell=3..6, m=2)$ is $\le 2.86\times 10^{-16}$ (vs $1.294$ at $\ell=2$), and the $4\times 2$ standing-wave inversion recovers both $A_+$ and $A_-$ to $3.55\times 10^{-14}$.

---

## 5. Numerical Results & Convergence Tables

### 5.1 Benchmark A (Free GW + Finite 4D Gauge Mode) and Chart S2 (Warped $\Sigma_{\rm i}$)
Plane GW $\mathbf{k}=(2,1,0)$, $A_+=4\times 10^{-3}$, $A_\times=2.5\times 10^{-3}$ ($\langle\dot h_{ij}^2\rangle_{\rm true} = 1.11250000\times 10^{-4}$), $L=2\pi$, $N=32$, $\tau_r=4.5, R=2.5$. Chart S applies a finite slicing+shift diffeomorphism ($A_g=0.08$, $20\times$ larger than GW, $\min\det J = 0.7134$). Chart S2 additionally warps $\Sigma_{\rm i}$ itself ($x_N = x_S + 0.14\sin x_S$, $y_N = y_S + 0.14\sin y_S$, $\min\det J = 0.6990$).

| Estimator | Chart N | Chart S (ratio S/N) | Chart S2 (ratio S2/N) |
|---|---:|---:|---:|
| Metric-TT $\langle\dot h^2\rangle$ | `1.11251e-4` | `3.27054e-4` (`2.94×`) | `1.70533e-2` (`153.3×`) |
| $\tilde A_{ij}$-TT $\langle\dot h^2\rangle$ | `1.11251e-4` | `4.87899e-4` (`4.39×`) | `1.79474e-2` (`161.3×`) |
| York-TT $\langle\dot h^2\rangle$ | `1.11251e-4` | `1.10472e-4` (`0.993×`) | `1.77781e-2` (`159.8×`) |
| Ours: FFT-label $\langle\dot h^2\rangle$ ($k=2$) | `1.11106e-4` | `1.11106e-4` (`1.000003×`) | `1.05850e-4` (`0.9527×`, leaks `2.4e-6` to $m=1,3$) |
| Ours: coord-free $C_3(0)$ | `9.61853e-8` | `9.61861e-8` (`7.8e-6` rel) | `9.61850e-8` (`3.4e-6` rel) |
| Ours: coord-free $C_4(0)$ | `7.92348e-8` | `7.92298e-8` (`6.3e-5` rel) | `7.92319e-8` (`3.6e-5` rel) |
| Ours: coord-free $C_5(0)$ | `4.72657e-8` | `4.72617e-8` (`8.3e-5` rel) | `4.72636e-8` (`4.4e-5` rel) |
| Ours: coord-free $C_6(0)$ | `1.39194e-8` | `1.39170e-8` (`1.7e-4` rel) | `1.39181e-8` (`9.4e-5` rel) |

Pointwise clock difference Chart N vs S: $\max|\Delta z| = 1.23\times 10^{-5}$, $\mathrm{rms}(\Delta z) = 1.40\times 10^{-6}$; non-$(2,1)$ leakage: $8.0\times 10^{-21}$ (N), $1.3\times 10^{-12}$ (S).

### 5.2 Benchmark B (2nd-Order Radiation-Era FLRW $a(\eta)=\eta$, $\varepsilon=0.01$, $A_g=0.025$)
- **B1 ($\Phi=0$, pure $h^{N(2)}$):** At $\eta=4.0$ ($H=0.06250$, measured $H_V=0.06250$ N / $0.06249$ S, `nfail=0`), `Om_met` jumps $10.80\times$ (`3.784e-9` → `4.087e-8`), `Om_At` jumps $2.03\times$ (`3.784e-9` → `7.693e-9`), and `Om_York` jumps $1.45\times$ (`3.784e-9` → `5.502e-9`). Pointwise $\mathrm{rms}(\Delta z) = 1.70\times 10^{-6}$; `m2(k=2)` agrees to $1.2\%$ (`5.941e-12` vs `6.012e-12`). Via `code/benchB_dpw.py 0.05` (Chart N, `nfail=0`, `shoot=1.7e-15`; not stored in `data/`), `gw_obs(k=1) = 3.824e-6` vs exact `3.840e-6` ($0.40\%$ error). (At $\varepsilon=0.01$, `m2(k=1) = 2.0e-14` sits below the $\sim 3\times 10^{-12}$ interpolation-noise floor, explaining the $k=1$ sensitivity.)
- **B2 (full $\Phi + h^{N(2)}$, $\sim 100{:}1$ scalar:tensor):** `Om_met` jumps $33.21\times$, `Om_At` $0.79\times$, `Om_York` $1.94\times$. Pointwise $\mathrm{rms}(\Delta z) = 1.37\times 10^{-6}$ (with `nfail=716/9216` in Chart S near caustic edge `min_detJ=0.638`); `m2` agrees across Chart N/S to **$0.06\%$** at $k=1$ (`1.6156e-10` vs `1.6147e-10`) and **$0.21\%$** at $k=2$ (`1.8710e-10` vs `1.8750e-10`). However, `m2` is dominated by $O(\Phi^2)$ emitter-Doppler$^2$ / second-order lensing terms (`~8000×` above B1's pure-GW value).

### 5.3 Full-GR Nonlinear Einstein–Scalar Convergence ($N = 32, 48, 64, 96, 128$; 4 Independent Gauges)
Monodromy potential $\alpha=0.18, M=0.1\,M_{\rm pl}$, $L=16\,m^{-1}$, $t_{\rm end}=8.0$, $\tau_r=7.0, R=4.0$, $\sigma_{\rm KO}=0.05$, $8\times 8$ observers, $n_\mu=n_\phi=12$ rays (`data/conv2d_results.json`, `data/summary_metrics.json`). Relied-on resolution $N=96$; one beyond $N=128$.

| $N$ | $H_{\ell_2}$ (sync) | $H_{\ell_2}$ (1+log) | $H_{\ell_2}$ (rad) | $\mathrm{rms}(\Delta z)$ sync | $\mathrm{rms}(\Delta z)$ rad | $\mathrm{rms}(\Delta z)$ Gamma | `At(k=2)` s/r | `m2(k=2)` spread | `gw_obs(k=2)` s/1+log |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | `9.23e-4` | `1.04e-4` | `8.97e-5` | `1.45e-4` | `1.20e-4` | `4.93e-5` | `4.88×` | `4.1%` | `0.7366` |
| 48 | `2.28e-4` | `3.42e-5` | `2.72e-5` | `3.96e-5` | `3.90e-5` | `1.42e-5` | `4.86×` | `0.95%` | `0.9387` |
| 64 | `7.92e-5` | `1.36e-5` | `1.02e-5` | `1.43e-5` | `1.51e-5` | `4.99e-6` | `4.86×` | `0.22%` | `0.9935` |
| 96 | `1.68e-5` | `3.26e-6` | `2.27e-6` | `3.05e-6` | `3.30e-6` | `9.79e-7` | `4.86×` | `0.024%` | `1.00036` |
| **128** | **`5.44e-6`** | **`1.10e-6`** | **`7.47e-7`** | **`9.92e-7`** | **`1.07e-6`** | **`3.14e-7`** | **`4.86×`** | **`0.0064%`** | **`0.99980`** |

Measured convergence orders (`32→48` / `48→64` / `64→96` / `96→128`):
- $H_{\ell_2}$ (sync): `3.45 / 3.68 / 3.82 / 3.92`
- $H_{\ell_2}$ (1+log): `2.75 / 3.20 / 3.53 / 3.77`
- $H_{\ell_2}$ (rad): `2.94 / 3.41 / 3.70 / 3.87`
- $\mathrm{rms}(\Delta z)$ (sync): `3.21 / 3.55 / 3.81 / 3.90`
- $\mathrm{rms}(\Delta z)$ (rad): `2.77 / 3.30 / 3.75 / 3.93`
- $\mathrm{rms}(\Delta z)$ (Gamma): `3.07 / 3.64 / 4.01 / 3.95`

**Per-bin comparison at $N=128$ ($t=7.0$, $a_V = 1.3773$, $H_V = 0.037445$):**
- `Om_met` total: `6.049e-5` (sync), `8.157e-5` (1+log), `7.744e-5` (rad), `8.219e-5` (Gamma) — `1.36×` spread (`2.08×` at $k=2k_0$, `3.22×` at $k=5k_0$).
- `Om_At` total: `1.074e-4` (sync), `7.334e-5` (1+log), `6.448e-5` (rad), `7.524e-5` (Gamma) — `1.67×` spread (`4.86×` at $k=2k_0$, `13.7×` at $k=4k_0$, `15.2×` at $k=5k_0$, `14.7×` at $k=6k_0$).
- `Om_York` total (includes 2D $k=0$ Bianchi shear $\sim 1.35\times 10^{-3}$): `1.419e-3` (sync), `1.432e-3` (1+log), `1.425e-3` (rad), `1.432e-3` (Gamma) — shift-invariant to $0.003\%$ (`1+log` vs `1+log+Gamma`), slicing-dependent by $0.9\%$ (`york_info=0`, `york_div_rel = 3.05e-5–5.69e-5` at $N=128$; at $N=32$, `radiation` hit `maxiter` `york_info=200` with `york_div_rel = 5.47e-5`). (Unit-tested on pure covariant $(LV)^{ij}$: returns $\Omega_K^{\rm York} = 2.56\times 10^{-24}$.)
- **Ours `m2` ($k=1,2,3k_0$):** `k=2`: `1.67767e-6` / `1.67774e-6` / `1.67763e-6` / `1.67771e-6` (**`0.0064%`** spread); `k=1`: `3.5747e-7`–`3.5750e-7` (**`0.007%`**); `k=3`: `3.7049e-7`–`3.7056e-7` (**`0.018%`**).
- **Ours `gw_obs` ($k=2k_0$):** `3.2888e-5` / `3.2895e-5` / `3.2873e-5` / `3.2885e-5` (**`0.067%`** spread).

### 5.4 Dissipation ($\sigma_{\rm KO}$) and Sky-Quadrature Convergence ($N=64$, `1+log`)
- **Kreiss–Oliger $\sigma_{\rm KO}=0$ vs $0.05$:** `m2(k=2)` shifts `1.6776e-6 → 1.6777e-6` (`sync`) and `1.6810e-6 → 1.6809e-6` (`1+log`), i.e., $0.006\%$; $\mathrm{rms}(\Delta z)$ stays `1.44e-5` vs `1.43e-5`.
- **Sky quadrature `(nmu, nphi)`:** `(8,8)` aliases strongly (`m2_2=3.48e-5`, `gw_2=2.81e-3`); `(12,12)` gives `m2_2=1.6810e-6, gw_2=3.300e-5`; `(16,16)` gives `m2_2=1.6189e-6, gw_2=1.895e-5`; `(20,20)` gives `m2_2=1.6193e-6, gw_2=1.882e-5` (**$0.026\%$** change in `m2_2` and **$0.67\%$** in `gw_2` from 16 to 20; `m2_2` at fixed quadrature 12 already tests exact gauge invariance, while 16→20 gives the continuum quadrature value).

### 5.5 Full-3D (No Killing Symmetry) Verification
Full-3D Einstein–scalar evolutions (`NZ = NY = NX`, no Killing symmetry, both $+$ and $\times$ polarizations) with monodromy potential ($\alpha=0.18, M=0.1\,M_{\rm pl}$, $L=16\,m^{-1}$, $t_{\rm end}=6.0$, $\tau_r=5.2$, $R=3.0$, $4^3=64$ observers, coarse $n_\mu=n_\phi=8$ rays — fixed quadrature tests gauge invariance of `m2(k=1)`, while continuum amplitudes require higher quadrature; `data/full3d_results.json`, initial spectral-Newton $H_{\rm res} \le 3.3\times 10^{-14}$). Note: because $n_{\rm obs}=4$ places $k=2k_0$ at Nyquist, `extract_spectrum.py` skips Nyquist and reports `m2(k=1k0)` alongside pointwise $\mathrm{rms}(\Delta z)$.

| $N^3$ | Gauge | $H_{\ell_2}$ | $\Omega_{\rm GW}^{\rm met}$ | $\Omega_{\rm GW}^{\tilde A}$ | `At(k=2)` | `At(k=3)` | $\Omega_K^{\rm York}$ | `m2(k=1)` | $z_{\rm mono}$ | $\mathrm{rms}(\Delta z)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $24^3$ | sync | `1.28e-4` | `2.552e-5` | `2.922e-5` | `1.678e-5` | `7.439e-7` | `2.7734e-4` | `1.08322e-4` | `0.1411869` | `2.52e-5` |
| $24^3$ | 1+log | `6.62e-5` | `2.663e-5` | `2.645e-5` | `1.414e-5` | `4.866e-7` | `2.7919e-4` | `1.08314e-4` | `0.1411892` | `0` (ref) |
| $24^3$ | radiation | `5.73e-5` | `2.615e-5` | `2.782e-5` | `1.586e-5` | `4.868e-7` | `2.7779e-4` | `1.08337e-4` | `0.1411878` | `1.56e-5` |
| $24^3$ | 1+log+Gamma | `6.57e-5` | `2.459e-5` | `2.499e-5` | `1.177e-5` | `4.674e-7` | `2.7910e-4` | `1.08321e-4` | `0.1411897` | `1.68e-5` |
| $32^3$ | sync | `4.76e-5` | `2.553e-5` | `2.904e-5` | `1.641e-5` | `7.224e-7` | `2.8241e-4` | `1.08380e-4` | `0.1411876` | `9.04e-6` |
| $32^3$ | 1+log | `2.70e-5` | `2.678e-5` | `2.624e-5` | `1.366e-5` | `5.103e-7` | `2.8433e-4` | `1.08369e-4` | `0.1411883` | `0` (ref) |
| $32^3$ | radiation | `2.11e-5` | `2.630e-5` | `2.758e-5` | `1.540e-5` | `4.793e-7` | `2.8289e-4` | `1.08390e-4` | `0.1411879` | `5.86e-6` |
| $32^3$ | 1+log+Gamma | `2.70e-5` | `2.486e-5` | `2.497e-5` | `1.136e-5` | `5.093e-7` | `2.8429e-4` | `1.08380e-4` | `0.1411883` | `5.94e-6` |

From $24^3 \to 32^3$, $H_{\ell_2}$ converges at order `3.09–3.47` and $\mathrm{rms}(\Delta z)$ at order `3.40–3.61`. At $32^3$, `At-TT` disagrees by **`1.44×`** at $k=2k_0$ (`sync` vs `1+log+Gamma`) and **`1.51×`** at $k=3k_0$ (`sync` vs `radiation`), `Om_York` (`div = 3.2e-6–4.9e-6`; `york_info=200` `maxiter` on $24^3$ `sync`/`1+log`/`1+log+Gamma` and $32^3$ `1+log+Gamma`) agrees to `0.012%` between `1+log` and `1+log+Gamma` but shifts `0.68%` across slicings (`sync` vs `1+log`), while our geodesic-clock `m2(k=1)` agrees across all four 3D gauges to **`0.019%`** and $z_{\rm mono}$ to **`5e-6`**.

---

## 6. Reproducibility

Code in `submission/PC-003788/code/` and compact output JSONs in `submission/PC-003788/data/`.
To reproduce (max 2 CPU threads):
```bash
gcc -O3 -march=native -Wall -o bssn_solver submission/PC-003788/code/bssn_solver.c -lm
gcc -O3 -march=native -fopenmp -Wall -o geodesic_clock submission/PC-003788/code/geodesic_clock.c -lm
python3 submission/PC-003788/code/check_2nd_order_sympy2.py
python3 submission/PC-003788/code/check_tidal_and_clock.py
python3 submission/PC-003788/code/test_m2_filter.py
OMP_NUM_THREADS=1 python3 submission/PC-003788/code/test_exact_benchmarks.py
OMP_NUM_THREADS=1 python3 submission/PC-003788/code/benchB_dpw.py 0.01   # or 0.05 for B1 N-check
OMP_NUM_THREADS=1 python3 submission/PC-003788/code/test_opt_dist_S2.py
OMP_NUM_THREADS=1 python3 submission/PC-003788/code/run_convergence_suite.py all
OMP_NUM_THREADS=1 python3 submission/PC-003788/code/run_3d_check.py
python3 submission/PC-003788/code/propagate_today.py
```
(Copy/link compiled binaries into `.tmp/PC-003788/` or set `TMP` inside the driver scripts when re-running.)

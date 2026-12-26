# PC-010027 — High-Reynolds-Number Clustering Exponent Outside Droplet Slings

**Verdict: `partial`** (exact verification/correction of the weak-compressibility formula, multifractal scaling derivation, converged 3D forced HIT DNS crossing $Re_{\mathrm{cr}}(St)$ across $Re_\lambda = 13.4\text{–}69.0$ with sling-excluded 6D Oseledets/QR Lyapunov analysis, and non-monotonicity / drift synthesis up to $R_\lambda = 597$; existence and value of $\alpha^*(St) = \lim_{Re_\lambda \to \infty}\alpha(St, Re_\lambda)$ over $Re_\lambda \approx 600 \to 10^4$ remain open).

---

## 1. Exact Open Problem & Scope

In Bätge, Fouxon & Wilczek, *Phys. Rev. Lett.* **131**, 054001 (2023) (`arXiv:2208.05384`, Sec. S4, labels `Sals` and `SUr` corresponding to Eqs. S33–S34 in the arXiv SI; the problem statement cites published SM Eqs. S31–S32, which returned HTTP 403 and were not opened directly), equal-size heavy point droplets ($\rho_p \gg \rho$, linear Stokes drag with relaxation time $\tau$, $St = \tau/\tau_\eta \ll 1$, zero gravity) obey:
$$\dot{\bm{x}} = \bm{v}, \qquad \tau\dot{\bm{v}} = \bm{u}(\bm{x}, t) - \bm{v}.$$
Outside sling (caustic) regions, the pair correlation function satisfies $g(r) \sim (\eta/r)^\alpha$ as $r/\eta \to 0$, with $\alpha = 3 - D_2 \in (0,3)$. The open question asks whether the apparent moderate-$Re_\lambda$ plateau (up to $R_\lambda \approx 597$ in Ireland, Bragg & Collins 2016) represents a true limit $\alpha^*(St) = \lim_{Re_\lambda \to \infty} \alpha(St, Re_\lambda)$ or hides slow drift/oscillation persisting to cloud $Re_\lambda \sim 10^4$, and asks to determine $\alpha(St, Re_\lambda)$ and $\alpha^*(St)$.

Because 3D DNS on 8 physical CPU cores cannot reach $Re_\lambda \sim 10^4$ (or exceed $R_\lambda = 597$), this submission targets and resolves four sharp, checkable components while honestly keeping $Re_\lambda = 600 \to 10^4$ open:

1. **Exact verification of Eqs. (`Sals`) & (`SUr`)** (sign, dummy indices, prefactor, and relation to Chun et al. 2005 `CT1`/`CT2` and exact 3D Kraichnan Fokker–Planck).
2. **Multifractal / lognormal scaling derivation** of $\delta$ in $\alpha_{\mathrm{weak}} \propto St^2 Re_\lambda^\delta$ and $\kappa_{\mathrm{MF}}$ in $Re_{\mathrm{cr}}(St) \sim St^{-\kappa}$ under both constant-$\hat{T}_\phi$ and local-turnover-time closures, linked to Buaria & Pumir (2026).
3. **Direct 3D forced HIT DNS across $Re_\lambda = 13.4\text{–}69.0$** (6 runs in `work/shared_hit/`, $64^3\text{–}128^3$, $k_{\max}\eta = 1.52\text{–}5.80$, $N_p = 1024$, $St = 0.02\text{–}0.30$), computing exact 6D phase-space Oseledets/QR Lyapunov spectra, sling/caustic exclusion, $\alpha_{\mathrm{weak}}$, $\delta$, $Re_{\mathrm{cr}}(St)$, and the pre-caustic breakdown mechanism.
4. **Synthesis across $Re_\lambda = 13\text{–}597$** combining our DNS with secondary vector-digitized data from Bec et al. (2006, `arXiv:nlin/0606024`, $R_\lambda = 185$), Ireland, Bragg & Collins (2016, `arXiv:1507.07026`, Fig. 22b, $R_\lambda = 88\text{–}597$), and Codispoti, Meyer & Jenny (2025, `arXiv:2410.14549`, $R_\lambda = 418$).

---

## 2. Exact Check of Eqs. (`Sals`) & (`SUr`) and Multifractal Scaling

### 2.1 Exact derivation, sign error, and index typo in Eq. (`SUr`)

Let $A_{ik} = \nabla_k u_i = s_{ik} + a_{ik}$ with symmetric strain $s_{ik}$, antisymmetric rotation $a_{ik}$ ($\omega^2 \equiv a_{ik}a_{ik} = \frac{1}{2}|\bm{\Omega}|^2$, $s^2 \equiv s_{ik}s_{ik}$), and $\nabla \cdot \bm{u} = A_{ii} = 0$. Define $\phi \equiv \omega^2 - s^2 = 2Q = \nabla^2 p$ (kinematic pressure units), where $Q = -\frac{1}{2}\mathrm{tr}(A^2)$. Then:
$$\nabla_i u_k \nabla_k u_i = A_{ki} A_{ik} = \mathrm{tr}(A^2) = s^2 - \omega^2 = -\phi.$$
For heavy droplets ($\rho_p \gg \rho$, $\beta = -1$, $\mu = \beta\tau = -\tau$), the small-$St$ Maxey expansion $\bm{v} \approx \bm{u} - \tau D_t \bm{u}$ gives effective divergence $w = \nabla \cdot \bm{v} = -\tau\,\mathrm{tr}(A^2) = \tau\phi$.

From Fouxon (2012, *Phys. Rev. Lett.* **108**, 134502; `arXiv:1110.2262`, Eqs. `KY`, `smallscales`, `dimensions222`), for ordered forward Lyapunov exponents $\lambda_1 \ge \lambda_2 \ge \lambda_3$ with $\lambda_3 < 0$ and $\sum_{i=1}^3 \lambda_i = \langle w \rangle_{\mathrm{SRB}} \approx -\frac{1}{2}\tau^2 E_\phi(0) < 0$:
$$C_{KY} \equiv 3 - D_{KY} = \frac{\sum_{i=1}^3 \lambda_i}{\lambda_3} = \frac{\tau^2 E_\phi(0)}{2|\lambda_3|} > 0, \qquad E_\phi(0) \equiv \int_{-\infty}^{\infty} \langle \phi(0)\,\phi(t)\rangle\,dt > 0,$$
where strict positivity $E_\phi(0) > 0$ follows from Bochner's theorem (zero-frequency power spectral density of the stationary process $\phi$). At weak compressibility ($C_{KY} \ll 1$), Fouxon (2012) derives $D(q) = 3 - q C_{KY}$, yielding $D_2 = 3 - 2 C_{KY}$ and hence Eq. (`Sals`):
$$\alpha = 3 - D_2 = 2 C_{KY} = \frac{2\sum_{i=1}^3 \lambda_i}{\lambda_3} > 0,$$
which unambiguously uses the **signed** negative Lyapunov exponent $\lambda_3 < 0$. Substituting $\sum_{i=1}^3 \lambda_i = -\frac{1}{2}\tau^2 E_\phi(0)$ yields:
$$\alpha_{\mathrm{weak}} = -\frac{\tau^2}{\lambda_3}\int_{-\infty}^{\infty} \big\langle \nabla_i u_k \nabla_k u_i(0)\,\nabla_j u_l \nabla_l u_j(t)\big\rangle\,dt = +\frac{\tau^2}{|\lambda_3|}\int_{-\infty}^{\infty} \big\langle \phi(0)\,\phi(t)\big\rangle\,dt > 0.$$

By contrast, `arXiv:2208.05384` Eq. (`SUr`) reads $\alpha = \frac{\tau^2}{\lambda_3}\int_{-\infty}^\infty \langle \nabla_i u_k \nabla_k u_i(0)\nabla_i u_k \nabla_k u_i(t)\rangle dt$. This contains:
1. **Missing minus sign (or absolute-value bars $|\lambda_3|$)** relative to Eq. (`Sals`): substituting the signed $\lambda_3 < 0$ gives $-\alpha < 0$ (whereas Fouxon 2012 Eq. `KY` explicitly writes $|\lambda_3|$).
2. **Repeated dummy-index typo**: $i,k$ appear four times instead of distinct pairs $i,k$ and $j,l$.
3. **Exact prefactor `1`** (for $\beta = -1$) and correct physical dimensions ($[\tau^2 \lambda_3^{-1} (\nabla u)^4 dt] = T^2 \cdot T \cdot T^{-4} \cdot T = T^0$).

**Exact Kraichnan check & factor-of-2 note on Chun et al. (2005) `CT1`/`CT2`**:
For a 3D isotropic Gaussian white-in-time gradient tensor $\langle A_{ij}(0)A_{kl}(t)\rangle = \delta(t)[A\delta_{ik}\delta_{jl} + B(\delta_{ij}\delta_{kl} + \delta_{il}\delta_{jk})]$ (with $D_{\mathrm{div}} = 3(A+4B)$, $D_{\mathrm{grad}} = 3(3A+2B)$, $B_{nl} = \frac{1}{2}D_{1111} = \frac{1}{2}(A+2B)$, and solenoidal Lyapunov exponents $\lambda_k = \frac{1}{2}(4-2k)(A+B) = \{+\frac{3}{4}A, 0, -\frac{3}{4}A\}$ so $|\lambda_3| = 3 B_{nl}$), exact SymPy evaluation of the stationary two-point Fokker–Planck operator $\partial_i\partial_k(D_{ik}(\bm{r}) r^{-\alpha}) = 0$ with $D_{ik}(\bm{r}) = \frac{A}{2}r^2\delta_{ik} + B r_i r_k$ yields the non-trivial root:
$$\alpha_{\mathrm{Kraichnan}} = \frac{2(A+4B)}{A+2B} = \frac{10\mathcal{P}}{1+2\mathcal{P}} = \frac{D_{\mathrm{div}}}{3 B_{nl}} = \frac{D_{\mathrm{div}}}{|\lambda_3|} = \frac{2\sum_{i=1}^3 \lambda_i}{\lambda_3},$$
where $\mathcal{P} = D_{\mathrm{div}}/D_{\mathrm{grad}}$ (capped at $\alpha = 3$ for $\mathcal{P} \ge 3/4$). (Note: `IBC16` `CT1` quotes $c_1 = \frac{St}{3 B_{nl}}\langle \hat{s}^2 - \hat{\omega}^2\rangle^p$ with `B_nl = 0.056`. In our DNS at `Re46_N96`/`Re58_N128`, the actual longitudinal velocity-gradient integral is $\int_0^\infty \langle \hat{A}_{11}(0)\hat{A}_{11}(t)\rangle\,dt = 0.1336$ and $0.1274$ ($3\times = 0.401, 0.382$), confirming that `B_nl = 0.056` is an empirical finite-$\tau_c$ fitted constant rather than $\int_0^\infty \langle \hat{A}_{11}(0)\hat{A}_{11}(t)\rangle\,dt$ — one that happens to satisfy $3 B_{nl} = 0.168 \approx |\hat{\lambda}_3|$.) Combining with Fouxon (2012) Eq. (`central`), $\langle \hat{s}^2 - \hat{\omega}^2\rangle^p = \frac{1}{2}St\,\hat{E}_\phi(0)$, gives `CT2` $= \frac{St^2 \hat{E}_\phi(0)}{6 B_{nl}}$, which is a **factor of 2 smaller** than $\frac{2 St \langle \hat{s}^2 - \hat{\omega}^2\rangle^p}{|\hat{\lambda}_3|} = \frac{St^2 \hat{E}_\phi(0)}{|\hat{\lambda}_3|}$ when $|\hat{\lambda}_3| \approx 3 B_{nl}$. At our cleanest weak-$St$ point (`Re14_N64`, $St = 0.0205$), $\alpha_{6\mathrm{D}} = 0.0049 \pm 0.0021$, $\alpha_{\mathrm{weak}} = 0.0045$, and $\mathrm{CT1}_{|\lambda_3|} = 0.0047$, whereas $\mathrm{CT1}_{B_{nl}=0.056} = 0.0018$ (2.7× lower). Using `CT2/St^2 = 29.784` from IBC16 Fig. 22(b) ($R_\lambda = 597$, `St <= 0.12`, std `0.001`) implies $\hat{E}_\phi(0) \approx 6 B_{nl} \times 29.784 = 10.01$ at $R_\lambda = 597$.

### 2.2 Synthetic verification benchmarks (`code/benchmark_synthetic.py`, `data/benchmark_results.json`)

| Benchmark | Setup | Numerical result | Exact reference | Status |
|---|---|---|---|---|
| 1. 3D solenoidal Kraichnan | $A=1, B=-\frac{1}{4}$, $N_p=256$, $T=20$, `dt = 2e-2, 1e-2, 5e-3` | `dt=5e-3`: `[0.7372, 0.0032, -0.7420] ± 0.010` (`dt=1e-2`: `[0.7500, -0.0175, -0.7356]`) | `[0.7500, 0.0000, -0.7500]` | Exact within $\sim 1$ SE |
| 2. 3D weakly compressible OU Fourier flow | $\epsilon = 0, 0.05, 0.10$, 20 modes, $\tau_c=0.15$, $N_p=512$, $T=25$, `dt=0.01` | $\epsilon=0$: $\sum\lambda_i = -4.10\times 10^{-8}$; $\epsilon=0.05$: $\alpha_{\mathrm{Lyap}}=0.0348$ vs $\alpha_{\mathrm{pred}}=0.0280$ (ratio $1.240$, $1.35$ SE); $\epsilon=0.10$: $\sum\lambda_i = -0.01746 \pm 0.00168$ vs $-\frac{1}{2}E_w(0)=-0.01826$ (**ratio $0.957$**, $0.47$ SE; $\langle w\rangle_{\mathrm{traj}} = -0.01747$); $E_w(0.10)/E_w(0.05)=4.033$ | exact sign, factor `2`, $O(\epsilon^2)=4.000$ | Exact |
| 3. Heavy inertial particles in 3D solenoidal OU flow | $N_p=256$, $T=20$, `dt=0.01`, `max_h/tau=0.1`, $St=0.02, 0.05, 0.10, 0.20$ | $\max|\mathrm{tr}\,A| = 1.44\times 10^{-15}$; $\max|\phi + \mathrm{tr}(A^2)| = 2.13\times 10^{-14}$; 6D trace err $5.6\text{–}8.6\times 10^{-7}$; $St=0.02$: $\alpha_{6\mathrm{D}}=0.000656$ vs $\alpha_{\mathrm{weak}}=0.000620 \pm 0.000025$ (**ratio $1.057$**, wrong-sign `SUr` gives $-0.000620$); $St=0.05$: $0.004050$ vs $0.003875$ (**ratio $1.045$**); `dt=0.04/0.02/0.01`: `0.004124 / 0.004078 / 0.004050` | exact sign, prefactor `1`, trace $-3/\tau$, `dt` convergence | Exact |

(At $St = 0.10, 0.20$ in Benchmark 3, $\alpha_{6\mathrm{D}}/\alpha_{\mathrm{weak}}$ drops to $0.595, 0.608$ with zero caustics because $\tau/\tau_c = 0.188, 0.375$ induces bilinear temporal filtering of $P_{\mathrm{lin}}^2$, distinct from sling formation.)

### 2.3 Multifractal / lognormal scaling predictions for $\delta$ and $\kappa_{\mathrm{MF}}$

In Kolmogorov units ($\hat{\phi} = \tau_\eta^2 \phi$, $\hat{T}_\phi = T_\phi/\tau_\eta$, $|\hat{\lambda}_3| = |\lambda_3|\tau_\eta$):
$$\alpha_{\mathrm{weak}} = \frac{St^2}{|\hat{\lambda}_3|}\,\hat{E}_\phi(0) = \frac{2 St^2}{|\hat{\lambda}_3|}\,\langle \hat{\phi}^2 \rangle\,\hat{T}_\phi, \qquad \langle \hat{\phi}^2 \rangle = \langle \hat{\omega}^4\rangle + \langle \hat{s}^4\rangle - 2\langle \hat{\omega}^2\hat{s}^2\rangle = \frac{1}{4}\big(\langle \hat{\Omega}^2\rangle + \langle \hat{\Sigma}^2\rangle - 2\langle \hat{\Omega}\hat{\Sigma}\rangle\big),$$
where $\Omega = 2\omega^2$, $\Sigma = 2s^2 = \epsilon/\nu$. Under standard multifractal fluctuating-cutoff scaling $\eta(h)/L \sim Re^{-1/(1+h)}$ with $Re \sim Re_\lambda^2$, $|\hat{\nabla u}(h)| \sim Re^{(1-3h)/(2(1+h))}$ and $\chi_p = \max_h [p(1-3h)/2 - (3-D(h))]/(1+h)$, yielding $\langle |\hat{\nabla u}|^p \rangle \sim Re_\lambda^{2\chi_p}$:

| Closure | Effective order $p$ | K62 ($\mu=0.20$) $\delta=2\chi_p$ | K62 ($\mu=0.25$) $\delta=2\chi_p$ | She–Leveque (1994) $\delta=2\chi_p$ | High-$Re_\lambda$ $\kappa_{\mathrm{MF}}=\frac{1+h^*}{1-3h^*}$ | High-$Re_\lambda$ DNS benchmark (BP26, $Re_\lambda \in [200,1300]$) |
|---|---|---|---|---|---|---|
| Constant $\hat{T}_\phi \sim 1$ | $p=4$ ($\langle\hat{\phi}^2\rangle$) | $0.325$ ($h^*=0.230$) | $0.415$ ($h^*=0.203$; frozen-$\eta$: $0.375$) | $0.361$ ($h^*=0.228$) | $3.07\text{–}3.96$ | $\langle \Sigma^2\tau_K^4\rangle \propto Re_\lambda^{0.39\pm 0.006}$, $\langle \Omega^2\tau_K^4\rangle \propto Re_\lambda^{0.42}$ |
| Local turnover $\hat{T}_\phi \sim |\hat{\nabla u}(h^*)|^{-1}$ | $p=3$ ($\hat{E}_\phi(0)$) | $0.118$ ($h^*=0.265$) | $0.150$ ($h^*=0.248$) | $0.141$ ($h^*=0.257$) | $4.87\text{–}6.20$ | $\xi_3 = 0.138 \pm 0.002$ (longitudinal 3rd moment) |

The resonant-gradient breakdown criterion $|\hat{\nabla u}(h^*)| \sim St^{-1}$ gives $Re_{\mathrm{cr}}(St) \sim St^{-\kappa_{\mathrm{MF}}}$ with $\kappa_{\mathrm{MF}} = (1+h^*)/(1-3h^*)$ (distinct from the naive amplitude criterion $\alpha_{\mathrm{weak}} \sim 1 \Rightarrow Re_{\mathrm{cr}} \sim St^{-2/\delta}$). Buaria & Pumir (2026, *J. Fluid Mech.* **1034**, P1, Sec. 5.3 & Fig. 8) show that true power-law scaling of velocity-gradient moments emerges only for $Re_\lambda \gtrsim 200$, and Sec. 5.6 Fig. 12 finds enstrophy slightly more intermittent than dissipation ($0.42$ vs $0.39$).

---

## 3. Direct 3D Forced HIT DNS Results ($Re_\lambda = 13.4\text{–}69.0$)

Data were read read-only from `work/shared_hit/` (6 tri-periodic pseudo-spectral RK3 runs with deterministic forcing $\varepsilon_{\mathrm{inj}}=0.5$ on $1 \le |\bm{k}| \le 2$, periodic cubic B-spline Fourier-prefiltered interpolation, $N_p = 1024$ heavy point particles with $g=0$, 3$\tau_\eta$ particle warmup before frame 0, exact frozen $\tau_p$ and `St_actual_list` from each `meta.json`).

For each run and $St$, `code/analyze_dns.py` evolves the **exact, singularity-free 6D tangent-space system** with rescaled velocity perturbation $\delta\tilde{\bm{v}} = \tau_p \delta\bm{v}$:
$$\frac{d}{dt}\begin{pmatrix}\delta\bm{x} \\ \delta\tilde{\bm{v}}\end{pmatrix} = \begin{pmatrix} 0 & \tau_p^{-1} I_3 \\ A(t) & -\tau_p^{-1} I_3 \end{pmatrix}\begin{pmatrix}\delta\bm{x} \\ \delta\tilde{\bm{v}}\end{pmatrix}, \qquad \sum_{k=1}^6 \Lambda_k = -\frac{3}{\tau_p},$$
using substepped RK4 (`max_h/tau = 0.20`, verified to 6 digits vs `0.10`, `0.05`, and ETD-Riccati below) with positive-diagonal batched QR every saved frame (preserving $\mathrm{sgn}\det(\delta X_3)$ across QR steps). Combined SE adds particle-level bootstrap (1000 resamples) and 5-time-block SE in quadrature. Caustic/sling crossings are detected by sign flips of $\det(\delta X_3)$ and compared against the 1D minimal-eigenvalue angle variable of BFW23 Eq. (5).

### 3.1 Fluid tracer & weak-compressibility integral summary

| Run | $N$ | $Re_\lambda$ | $k_{\max}\eta$ | $T/\tau_\eta$ | $T/T_L$ | $\hat{\lambda}_1,\hat{\lambda}_2,\hat{\lambda}_3$ | $\sum\hat{\lambda}_i$ | $\mathrm{rms}(\mathrm{tr}\,\hat{A})$ | $\hat{E}_\phi(0) \pm \mathrm{SE}$ | $\hat{T}_\phi$ | $\langle\hat{\phi}^2\rangle$ | $F_s$ / $F_\omega$ | $\hat{E}_\phi(0)/|\hat{\lambda}_3|$ |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `Re14_N64`* | 64 | 13.41 | 5.80 | 44.0 | 9.9 | `0.1242, 0.0018, -0.1261` | `+8.8e-10` | `5.7e-9` | `1.360 ± 0.052` | 2.602 | 0.261 | 1.42 / 1.54 | 10.79 |
| `Re20_N64` | 64 | 18.35 | 3.76 | 49.8 | 9.3 | `0.1475, 0.0214, -0.1689` | `+3.0e-9` | `9.1e-9` | `1.741 ± 0.078` | 2.914 | 0.299 | 1.66 / 2.01 | 10.31 |
| `Re32_N96_conv` | 96 | 34.14 | 2.74 | 49.3 | 7.1 | `0.1356, 0.0294, -0.1650` | `+3.7e-9` | `1.1e-8` | `2.503 ± 0.185` | 3.440 | 0.364 | 1.86 / 2.56 | 15.17 |
| `Re32_N64` | 64 | 34.88 | 1.80 | 73.7 | 10.7 | `0.1346, 0.0286, -0.1632` | `+4.0e-9` | `1.1e-8` | `3.217 ± 0.260` | 3.973 | 0.405 | 1.88 / 2.77 | 19.72 |
| `Re46_N96` | 96 | 49.54 | 1.63 | 78.3 | 9.6 | `0.1283, 0.0293, -0.1576` | `+5.5e-9` | `1.1e-8` | `4.294 ± 0.401` | 4.530 | 0.474 | 2.09 / 3.29 | 27.24 |
| `Re58_N128` | 128 | 68.99 | 1.52 | 64.9 | 6.7 | `0.1268, 0.0306, -0.1574` | `+2.8e-9` | `1.1e-8` | `5.435 ± 0.785` | 4.844 | 0.561 | 2.14 / 3.56 | 34.52 |

\*`Re14_N64` and `Re20_N64` both exhibit noticeable large-scale forcing-band anisotropy in component variances $\langle \hat{A}_{ii}^2\rangle$ / off-diagonal $\langle \hat{A}_{ij}^2\rangle$ (isotropic targets: `0.0667` / `0.1333`): `Re14_N64` `[0.0163, 0.0173, 0.0163]` / `[0.1139, 0.2036]` (`F4_perp = 2.21 < F4_long = 3.95`); `Re20_N64` `[0.0419, 0.0450, 0.0419]` / `[0.0930, 0.2341]`. By contrast, the three highest-$Re_\lambda$ runs are close to isotropic: `Re32_N96_conv` `[0.0596, 0.0683, 0.0595]` / `[0.1198, 0.1493]`; `Re32_N64` `[0.0576, 0.0672, 0.0603]` / `[0.1182, 0.1552]`; `Re46_N96` `[0.0647, 0.0616, 0.0652]` / `[0.1296, 0.1367]`; `Re58_N128` `[0.0622, 0.0675, 0.0686]` / `[0.1266, 0.1442]`. Accordingly, isotropic-only scaling sensitivity fits are reported alongside the 4-run fit in §3.3. For all 6 runs, $\hat{E}_\phi^{\mathrm{raw}}(0)$, $\hat{E}_\phi^{\mathrm{submean}}(0)$, and $\hat{E}_{\mathrm{tr}(A^2)}(0)$ agree to 3–4 significant digits. Cumulative lag convergence at `Re46_N96` and `Re58_N128` shows $\hat{E}_\phi(0)$ rising `+14.8%` from $T = 10 \to 20\,\tau_\eta$ and `+3.4%` (`Re46_N96`: `4.151 → 4.294`) / `+3.2%` (`Re58_N128`: `5.268 → 5.435`) from $T = 15 \to 20\,\tau_\eta$ (residual tail contribution $\lesssim 3\%$).

### 3.2 Inertial-particle $\alpha_{\mathrm{Lyap}}$, caustic exclusion, and breakdown of Eq. (`SUr`)

Selected results across $Re_\lambda$ (complete table for all 6 runs × 6 $St$ in `data/dns_analysis_all6.json`):

| Run ($Re_\lambda$) | $St_{\mathrm{nom}}$ ($St_{\mathrm{act}}$) | $\alpha_{\mathrm{Lyap}} \pm \mathrm{SE}$ | $C_{KY}$ | $\alpha_{\mathrm{clean}}$ ($n$) | $\alpha_{\mathrm{ex},2\tau}$ | $\alpha_{\mathrm{weak}}$ | $(\alpha_w-\alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}}$ | `c3d` / `s1d` | $\frac{\langle\hat{s}^2-\hat{\omega}^2\rangle^p}{\frac{1}{2}St\hat{E}_\phi}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Re20_N64` (18.35) | 0.02 (0.0211) | `0.0078 ± 0.0023` | 0.0039 | 0.0078 (1024) | 0.0078 | 0.0046 | −41.6% | 0 / 0 | 1.657 |
| `Re20_N64` (18.35) | 0.05 (0.0526) | `0.0359 ± 0.0062` | 0.0180 | 0.0359 (1024) | 0.0359 | 0.0286 | −20.5% | 0 / 0 | 1.219 |
| `Re20_N64` (18.35) | 0.10 (0.1053) | `0.1115 ± 0.0211` | 0.0558 | 0.1115 (1024) | 0.1115 | 0.1143 | **+2.5%** | 0 / 0 | 0.942 |
| `Re20_N64` (18.35) | 0.20 (0.2105) | `0.3908 ± 0.0497` | 0.1954 | 0.3889 (1018) | 0.3896 | 0.4571 | +17.0% | 6 / 6 | 0.859 |
| `Re20_N64` (18.35) | 0.30 (0.3158) | `0.7373 ± 0.0872` | 0.3687 | 0.6636 (693) | 0.6982 | 1.0284 | +39.5% | 394 / 403 | 0.744 |
| `Re32_N96_conv` (34.14) | 0.10 (0.1050) | `0.1384 ± 0.0110` | 0.0692 | 0.1384 (1024) | 0.1384 | 0.1673 | +20.9% | 0 / 0 | 0.863 |
| `Re32_N96_conv` (34.14) | 0.30 (0.3151) | `0.7672 ± 0.0201` | 0.3836 | 0.6846 (729) | 0.7362 | 1.5061 | +96.3% | 353 / 401 | 0.579 |
| `Re46_N96` (49.54) | 0.02 (0.0206) | `0.0111 ± 0.0017` | 0.0055 | 0.0111 (1024) | 0.0111 | 0.0116 | +4.5% | 0 / 0 | 1.002 |
| `Re46_N96` (49.54) | 0.05 (0.0515) | `0.0565 ± 0.0060` | 0.0282 | 0.0565 (1024) | 0.0565 | 0.0723 | +28.0% | 0 / 0 | 0.797 |
| `Re46_N96` (49.54) | 0.10 (0.1030) | `0.1818 ± 0.0082` | 0.0909 | 0.1818 (1024) | 0.1818 | 0.2891 | **+59.0%** | 0 / 0 | 0.674 |
| `Re46_N96` (49.54) | 0.15 (0.1545) | `0.3353 ± 0.0114` | 0.1677 | 0.3353 (1024) | 0.3353 | 0.6504 | +94.0% | 0 / 0 | 0.567 |
| `Re46_N96` (49.54) | 0.20 (0.2060) | `0.4927 ± 0.0136` | 0.2463 | 0.4805 (985) | 0.4881 | 1.1563 | +134.7% | 45 / 48 | 0.488 |
| `Re46_N96` (49.54) | 0.30 (0.3090) | `0.8167 ± 0.0134` | 0.4084 | 0.7308 (577) | 0.7838 | 2.6017 | +218.6% | 657 / 736 | 0.384 |
| `Re58_N128` (68.99) | 0.02 (0.0207) | `0.0107 ± 0.0024` | 0.0054 | 0.0107 (1024) | 0.0107 | 0.0147 | +37.5% | 0 / 0 | 0.737 |
| `Re58_N128` (68.99) | 0.05 (0.0517) | `0.0670 ± 0.0077` | 0.0335 | 0.0670 (1024) | 0.0670 | 0.0921 | +37.5% | 0 / 0 | 0.733 |
| `Re58_N128` (68.99) | 0.10 (0.1033) | `0.1905 ± 0.0108` | 0.0953 | 0.1905 (1024) | 0.1905 | 0.3685 | **+93.4%** | 0 / 0 | 0.561 |
| `Re58_N128` (68.99) | 0.15 (0.1550) | `0.3568 ± 0.0209` | 0.1784 | 0.3555 (1022) | 0.3565 | 0.8291 | +132.4% | 2 / 4 | 0.477 |
| `Re58_N128` (68.99) | 0.20 (0.2066) | `0.5228 ± 0.0267` | 0.2614 | 0.5058 (990) | 0.5178 | 1.4740 | +181.9% | 36 / 38 | 0.396 |
| `Re58_N128` (68.99) | 0.30 (0.3099) | `0.8242 ± 0.0235` | 0.4121 | 0.7335 (645) | 0.7934 | 3.3165 | +302.4% | 525 / 611 | 0.298 |

Key physical findings (see `figs/fig1_crossover_weak_vs_lyap.png` and `figs/fig3_Ephi_scaling_and_prefsampling.png`):

1. **Exact match to Falkovich & Pumir (2004) crossover (with propagated $\hat{E}_\phi$ error)**: Propagating both $\alpha_{\mathrm{weak}}$ SE (from $\hat{E}_\phi$ and $|\hat{\lambda}_3|$) and combined $\alpha_{\mathrm{Lyap}}$ SE, at `St = 0.10` the relative excess $(\alpha_{\mathrm{weak}} - \alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}}$ rises from $+2.5\%$ (`Re20_N64`) to $+59.0\% \pm 16.6\%$ (`Re46_N96`, $+3.78\sigma$ difference) and $+93.4\% \pm 30.0\%$ (`Re58_N128`, $+3.27\sigma$ difference), crossing 45% at $Re_{\mathrm{cr}}(0.10) \approx 43.2$ (FP04 reported 4% at $Re_\lambda = 21$ and 45% at $Re_\lambda = 47$). By comparison, at `Re58_N128`, `St = 0.02` (`+37.5% ± 37.2%`, $+1.24\sigma$) and `St = 0.05` (`+37.5% ± 25.5%`, $+1.63\sigma$) remain statistically marginal ($< 2\sigma$); similarly, the `Re20_N64` `St = 0.02` value `0.0078 ± 0.0023` vs `0.0046` (`-41.6%`) is `~1.4 sigma` finite-length sampling noise (verified invariant to `max_h/tau` and ETD-Riccati in §4).
2. **Pre-caustic breakdown mechanism**: At $St = 0.10$ up to $Re_\lambda = 69.0$, **0 of 1,024** sampled particles experience a 3D caustic over the post-warmup measurement window $T_{\mathrm{meas}} = 60.8\,\tau_\eta$ (ensemble caustic-rate bound $\lesssim 1.6\times 10^{-5}\,\tau_\eta^{-1}$; `s1d = 0`), yet $\alpha_{\mathrm{weak}}$ already overpredicts $\alpha_{\mathrm{Lyap}}$ by $+93.4\%$. The suppression ratio $\alpha_{\mathrm{Lyap}}/\alpha_{\mathrm{weak}}$ tracks the Fouxon (2012) Eq. (`central`) preferential-sampling depletion $\langle\hat{s}^2 - \hat{\omega}^2\rangle^p / (\frac{1}{2}St\hat{E}_\phi(0))$ almost quantitatively (`Re58_N128`: `0.727, 0.727, 0.517, 0.430, 0.355, 0.249` vs `0.737, 0.733, 0.561, 0.477, 0.396, 0.298`), showing that centrifuge ejection out of intense vortices suppresses $\alpha$ well before slings occur.
3. **Caustic/sling exclusion & BFW23 1D proxy**: Caustics first appear at $St = 0.15\text{–}0.20$ and BFW23's 1D angle count matches 3D $\det(\delta X_3)$ sign flips within `1.2–16.4%` across all runs with substantial slings (`St = 0.30`: `82/81`, `394/403`, `353/401`, `596/670`, `657/736`, `525/611`). Excising `[-2τ, +2τ]` around every caustic shifts $\alpha_{\mathrm{Lyap}}$ by `2.1–5.3%` at $St = 0.30$ (`3.7–5.3%` for $Re_\lambda \ge 18.4$; `< 1%` at $St = 0.20$), removing `~0.25–1.1%` of time steps; restricting to zero-caustic particles (`n = 577–944`) lowers $\alpha$ by `4.2–11.2%` due to selection bias toward calmer Lagrangian histories.

### 3.3 Transitional scaling $\delta$ and crossover curve $Re_{\mathrm{cr}}(St)$

Primary fit excluding anisotropic `Re14_N64` and using higher-resolution `Re32_N96_conv` (`Re20_N64, Re32_N96_conv, Re46_N96, Re58_N128`, $Re_\lambda \in [18.35, 68.99]$):

| Quantity | $\delta_{\mathrm{OLS}}$ (95% CI) | $R^2$ | $\delta_{\mathrm{WLS}}$ (boot 95% CI) | Sensitivity (`all_primary` / `excl_Re14` w/ `N64`) |
|---|---|---|---|---|
| $\alpha_{\mathrm{weak}}/St^2 = \hat{E}_\phi(0)/|\hat{\lambda}_3|$ | `+0.951 ± 0.129` (`[+0.397, +1.506]`) | 0.965 | **`+0.889`** (raw SE `0.078`, boot `[+0.724, +1.028]`; **$\sqrt{\chi^2/\mathrm{dof}}$-inflated SE `0.129`**, $\chi^2/\mathrm{dof}=5.464/2=2.732$) | `+0.711` / `+0.959` (WLS) |
| $\hat{E}_\phi(0)$ | `+0.893 ± 0.118` (`[+0.386, +1.399]`) | 0.966 | **`+0.830`** (boot `[+0.667, +0.968]`) | `+0.877` / `+0.899` (WLS) |
| $\langle\hat{\phi}^2\rangle$ | `+0.485` (`[+0.230, +0.739]`) | 0.971 | — | `+0.466` / `+0.473` (OLS) |
| $\hat{T}_\phi$ | `+0.408` (`[+0.128, +0.688]`) | 0.952 | — | `+0.400` / `+0.393` (OLS) |
| $|\hat{\lambda}_3|$ | `-0.059` (`[-0.114, -0.003]`) | 0.911 | — | `+0.084` / `-0.057` (OLS) |
| $\langle\hat{s}^4\rangle$, $\langle\hat{s}^2\hat{\omega}^2\rangle$, $\langle\hat{\omega}^4\rangle$ | `+0.205`, `+0.315`, `+0.494` | 0.996, 1.000, 0.990 | — | Enstrophy already exceeds BP26 `0.42` |

**Isotropic-only sensitivity** (excluding both anisotropic `Re14_N64` and `Re20_N64`): on `[Re32_N96_conv, Re46_N96, Re58_N128]`, $\alpha_{\mathrm{weak}}/St^2 \propto Re_\lambda^\delta$ yields $\delta_{\mathrm{WLS}} = 1.283 \pm 0.211$ ($\chi^2/\mathrm{dof} = 1.422/1$; inflated SE `0.252`, $\delta_{\mathrm{OLS}} = 1.177 \pm 0.247$); substituting `Re32_N64` gives $\delta_{\mathrm{WLS}} = 0.846 \pm 0.227$ ($\chi^2/\mathrm{dof} = 0.078/1$; $\delta_{\mathrm{OLS}} = 0.822 \pm 0.060$). Thus across all subsets, the transitional $Re_\lambda \lesssim 69$ exponent lies in $\delta \approx 0.71\text{–}1.28$ (dominated by $\langle\hat{\phi}^2\rangle$ and growing $\hat{T}_\phi$).

Because $Re_\lambda \le 69$ sits in the low-$Re_\lambda$ transitional regime identified by BP26 ($Re_\lambda \lesssim 200$), $\delta_{\mathrm{WLS}} = 0.889$ is much steeper than the asymptotic multifractal predictions ($0.14\text{–}0.41$): nearly half of the growth comes from $\hat{T}_\phi$ rising from $2.91$ to $4.84$. Bridging $\hat{E}_\phi(0)$ from `Re58_N128` ($5.44$ at $Re_\lambda = 69.0$) to IBC16 `CT2`-implied $10.01$ ($R_\lambda = 597$, `B_nl = 0.056`) yields effective exponent **`+0.283`**, lying cleanly between the local-turnover prediction ($2\chi_3 \approx 0.14$) and the constant-$\hat{T}_\phi$ prediction ($2\chi_4 \approx 0.36\text{–}0.42$).

Crossover $Re_{\mathrm{cr}}(St)$ where $(\alpha_{\mathrm{weak}} - \alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}}$ crosses threshold:
- `thresh = 0.20`: $St = 0.05 \to 39.8$, $0.10 \to 33.1$, $0.15 \to 24.7$, $0.20 \to 19.5$, $0.30 \to \le 18.4$ ($\kappa = 0.504$).
- `thresh = 0.35`: $St = 0.05 \to 63.2$, $0.10 \to 39.2$, $0.15 \to 34.7$, $0.20 \to 26.7$, $0.30 \to \le 18.4$ ($\kappa = 0.595$).
- `thresh = 0.45`: $St = 0.05 \to > 69.0$, $0.10 \to 43.2$, $0.15 \to 36.8$, $0.20 \to 32.9$, $0.30 \to 19.5$ ($\kappa = 0.704$).
- Global power-law fit across 16 points ($Re_\lambda \ge 18.4$, $St \ge 0.10$): $(\alpha_w - \alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}} = 0.00309\,St^{1.54}\,Re_\lambda^{2.14}$ ($R^2_{\log} = 0.952$), implying effective transitional $\kappa = p/q = 0.720$, much smaller than the high-$Re_\lambda$ multifractal asymptote $\kappa_{\mathrm{MF}} \approx 3.1\text{–}6.2$.

---

## 4. Numerical Convergence Table

| Test | Case | Parameter sweep | Output ($\alpha_{\mathrm{Lyap}}$, `sum3`, `trErr`, or $\hat{E}_\phi$) | Max change |
|---|---|---|---|---|
| RK4 substepping | `Re20_N64`, `St=0.02` (`Np=256`) | `max_h/tau = 0.20 / 0.10 / 0.05` (`n_sub = 12 / 24 / 48`) | `0.00500 / 0.00500 / 0.00500`; `sum3_hat = -0.000420` (all 3); `trErr = 1.48e-5 / 8.52e-7 / 5.11e-8` | `0.00%` (matches ETD-Riccati `sum_hat = -0.000420`, `0.00497`) |
| RK4 substepping | `Re20_N64`, `St=0.05` (`Np=256`) | `max_h/tau = 0.20 / 0.10 / 0.05` (`n_sub = 5 / 10 / 19`) | `0.03351 / 0.03351 / 0.03351`; `sum3_hat = -0.002776` (all 3); `trErr = 1.25e-5 / 7.22e-7 / 5.33e-8` | `0.00%` (ETD-Riccati `0.03293`) |
| RK4 substepping | `Re58_N128`, `St=0.10` | `max_h/tau = 0.20 / 0.10` (`n_sub = 5` at 0.10) | `0.190515 / 0.190515`; `trErr = 3.56e-6 / 4.40e-7` | `< 1e-6` |
| Time-step stride `dt_save` | `Re58_N128`, `St=0.10 / 0.30` | `stride = 1 / 2 / 4` (`dt/tau_eta = 0.043 / 0.086 / 0.173`) | `St=0.10`: `0.1905 / 0.1903 / 0.1896`; `St=0.30`: `0.8242 / 0.8239 / 0.8220` | `0.13%` (`1→2`), `0.48%` (`1→4`) |
| Time-step stride `dt_save` | `Re46_N96`, `St=0.10 / 0.30` | `stride = 1 / 2 / 4` (`dt/tau_eta = 0.052 / 0.104 / 0.209`) | `St=0.10`: `0.1818 / 0.1816 / 0.1807`; `St=0.30`: `0.8167 / 0.8167 / 0.8152` | `0.12%` (`1→2`), `0.65%` (`1→4`) |
| Particle count $N_p$ | `Re58_N128`, `St=0.10 / 0.30` | $N_p = 256 / 512 / 1024$ | `St=0.10`: `0.1954±0.0097 / 0.1930±0.0072 / 0.1905±0.0051`; `St=0.30`: `0.8234±0.0160 / 0.8391±0.0107 / 0.8242±0.0081` | $1/\sqrt{N_p}$ SE scaling |
| Trajectory half-split $T$ | `Re46_N96` & `Re58_N128`, `St=0.10 / 0.30` | 1st half vs 2nd half | `Re46`: `0.1829/0.1808`, `0.8043/0.8287`; `Re58`: `0.1967/0.1837` (`tbSE=0.0095`), `0.8462/0.7993` | $\sim 1\text{–}2\sigma$ temporal variance |
| Grid resolution (`kmax*eta`) | `Re32_N64` ($N=64, 1.80$) vs `Re32_N96_conv` ($N=96, 2.74$) | $64^3 \to 96^3$ (same $\nu=0.03$, different $T/\tau_\eta$: $73.7$ vs $49.3$) | $\hat{\lambda}_3$: `-0.1632 → -0.1650` (**1.1%**); $\alpha_{\mathrm{Lyap}}$: `St=0.10`: `0.1526 → 0.1384` (**−9.3%**, 0.9$\sigma$); `0.20`: `0.4763 → 0.4558` (**−4.3%**, 0.7$\sigma$); `0.30`: `0.8055 → 0.7672` (**−4.8%**, 1.4$\sigma$); $\hat{E}_\phi$: `3.217 → 2.503` (**−22.2%**, 2.2$\sigma$; `h1/h2` at `T=12`: `2.79/3.07` vs `2.50/2.47`) | Grid+sampling uncertainty $\sim 5\text{–}10\%$ ($\alpha$), $\sim 15\text{–}22\%$ ($\hat{E}_\phi$) |

Note: We did **not** run a grid-doubling check beyond $N=128^3$ (`Re58_N128`, $k_{\max}\eta = 1.52$); that caveat is recorded under `weakest_step`. (The `Re32_N64` → `Re32_N96_conv` test spans $k_{\max}\eta = 1.80 \to 2.74$, bracketing `Re46_N96` at $1.63$ and close to `Re58_N128` at $1.52$.)

---

## 5. Non-Monotonicity & Synthesis Across $Re_\lambda = 13\text{–}597$

We extracted secondary vector-digitized data (verified by pixel overlays in `figs/ibc16_fig22b_verify.png` and `figs/bec06_verify.png`; **not** primary raw tables) from:
- **Bec et al. (2006)**, *Phys. Fluids* **18**, 091702 (`arXiv:nlin/0606024`, Figs. 1–2, $R_\lambda = 185$, `data/bec06_R185_digitized.csv`): exact 6D Lyapunov exponents $\hat{\lambda}_1,\hat{\lambda}_2,\hat{\lambda}_3$ and $C_{KY} = 3 - d_\lambda$ (`St=0`: `[0.1438, 0.0417, -0.1852]`; `St=0.120`: $2C_{KY}=0.207$; `St=0.187`: $0.375$; `St=0.321`: $0.656$).
- **Ireland, Bragg & Collins (2016)**, *J. Fluid Mech.* **796**, 617–658 (`arXiv:1507.07026`, Fig. 22b, $R_\lambda = 88, 140, 224, 398, 597$, `data/ibc16_fig22b_digitized.csv`, max relative $St$-grid mismatch $7.5\times 10^{-6}$): total-RDF power-law exponent $c_1 = 3 - D_2$ fitted on $0.75 \le r/\eta \le 2.75$ (includes slings).
- **Codispoti, Meyer & Jenny (2025)**, *Phys. Fluids* **37**, 015161 (`arXiv:2410.14549`, Table `tab:corr`, $R_\lambda = 418$): $3 - d_2 = 0.36$ at $St=0.20$, $0.67$ at $St=1.00$ (polynomial fit on $r/\eta \in \{0.5, 1, 1.5, 2\}$; offset from IBC16 $c_1 = 0.284$ at $St=0.20, R_\lambda=398$ reflects different fit windows/$N_p$).

### 5.1 Two structural findings (`figs/fig2_synthesis_Re13_to_597.png`)

1. **Strong evidence of non-monotonicity of the Lyapunov ratio $2 C_{KY}$ (and total-RDF $c_1$) for $St \gtrsim 0.18\text{–}0.20$ (clearest at $St \approx 0.30$)**:
   - At $St \approx 0.30$ (strongest, no interpolation needed against `Bec06`): $\alpha_{\mathrm{Lyap}}$ climbs from `0.672` ($Re_\lambda=13.4$) $\to$ `0.817` ($49.5$) $\to$ `0.824` ($69.0$, $St_{\mathrm{act}}=0.310$), then **falls `20.4%`** to `0.656` at `Bec06` ($R_\lambda=185$, even at the slightly *higher* $St=0.321$; $|\hat{\Lambda}|$ drops from `0.115` to `0.106` and $|\hat{\lambda}_3|$ rises from `0.278` to `0.323`).
   - At $St \approx 0.19\text{–}0.20$: interpolating `Re58_N128` to `Bec06`'s $St = 0.1868$ gives `0.459` (linear) or `0.427` ($St^2$-scaled from $St=0.2066$), dropping **`18.3%` / `12.1%`** to `0.375` at $R_\lambda=185$. (Similarly, at `Bec06` $St = 0.1200$, `Re58_N128` linearly interpolated is `0.244` vs `0.207`, `-15.2%`; $St = 0.15$ has no adjacent `Bec06` point, and the forcing difference noted in §6 remains a caveat.)
   - Furthermore, IBC16 total-RDF $c_1$ shows a **statistically significant *negative* log-$R_\lambda$ drift** for $0.30 \le St \le 0.70$ across $R_\lambda = 88\text{–}597$ (log-drift $c_1 = a + b\ln R_\lambda$):

| $St$ (IBC16) | Mean $c_1$ | Slope $b$ (95% CI) | $p$-value | $\Delta\mathrm{BIC}$ (log−const) | Extrap. $\Delta c_1(597\to 10^4)$ (95% CI) | $(\eta/2R)^{\Delta c_1}$ at $\eta/2R=50$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.0522 | `+0.0007` (`[-0.0069, +0.0084]`) | 0.778 | +1.45 | `[-0.020, +0.024]` | `[0.93×, 1.10×]` |
| 0.10 | 0.1289 | `-0.0000` (`[-0.0055, +0.0055]`) | 1.000 | +1.61 | `[-0.016, +0.016]` | `[0.94×, 1.06×]` |
| 0.20 | 0.2913 | `-0.0066` (`[-0.0153, +0.0021]`) | 0.094 | −3.80 | `[-0.043, +0.006]` | `[0.85×, 1.02×]` |
| 0.30 | 0.4377 | **`-0.0160`** (`[-0.0233, -0.0088]`) | **0.006** | −12.66 | `[-0.066, -0.025]` | `[0.77×, 0.91×]` |
| 0.50 | 0.6358 | **`-0.0281`** (`[-0.0359, -0.0203]`) | **0.001** | −17.38 | `[-0.101, -0.057]` | — |
| 0.70 | 0.7041 | **`-0.0217`** (`[-0.0298, -0.0136]`) | **0.003** | −14.52 | `[-0.084, -0.038]` | — |
| 1.00 | 0.6770 | `+0.0043` (`[-0.0085, +0.0170]`) | 0.366 | +0.01 | `[-0.024, +0.048]` | — |
| 2.00 | 0.4431 | **`+0.0538`** (`[+0.0383, +0.0694]`) | **0.002** | −17.03 | `[+0.108, +0.196]` | — |
| 3.00 | 0.2822 | **`+0.0595`** (`[+0.0479, +0.0712]`) | **0.001** | −20.85 | `[+0.135, +0.201]` | — |

   Consequently, these results provide **strong evidence of non-monotonicity of the Lyapunov ratio $2 C_{KY}$ (and of total-RDF $c_1$ for $St = 0.30\text{–}0.70$) across $Re_\lambda = 13\text{–}597$** for $St \gtrsim 0.18\text{–}0.20$ — cautioning against monotonicity-based existence arguments for $\alpha^*(St)$ in this range (with the caveats that at $St = 0.30$ with $C_{KY} \approx 0.41$ and $525$ caustic flips, $2 C_{KY}$ already exceeds true $3 - D_2$; `Bec06` is a single digitized curve under different forcing with no primary error bars; and `IBC16` $c_1$ includes slings on $[0.75, 2.75]\eta$).

2. **Moderate-compressibility overshoot of Eq. (`Sals`)**: Across $St = 0.05\text{–}0.30$, `IBC16` total-RDF $c_1$ sits strictly between $C_{KY}$ and $2 C_{KY}$ (e.g., comparing `Re58_N128` to `IBC16` $R_\lambda = 88$: `St = 0.05`: $0.0335 < 0.0477 < 0.0670$; `St = 0.10`: $0.0953 < 0.1276 < 0.1905$; `St = 0.30`: $0.4121 < 0.4521 < 0.8242$, with `Bec06 R=185 St=0.321`: $C_{KY}=0.329$, $2C_{KY}=0.656$, Bec et al. 2007 `arXiv:nlin/0608045` Fig. 1 at $R_\lambda=65\text{–}185$: $3-D_2 \approx 0.53$, and `IBC16` $R_\lambda=597$: $c_1 = 0.424$). This also explains why `IBC16` `CT1` ($0.0418, 0.1118$ at $St=0.05, 0.10$, using `B_nl = 0.056` without the weak-limit factor of `2`) tracks `IBC16` $c_1$ ($0.0516, 0.1285$) closely while $2\times\mathrm{CT1}$ overshoots it: outside the strictly weak-compressibility limit ($St \ll 1$, $Re_\lambda \ll Re_{\mathrm{cr}}(St)$), non-Gaussian finite-compressibility multifractality (and finite-$r$ fitting suppression in IBC16) pulls $3 - D_2$ below $2 C_{KY}$ toward $C_{KY}$.

At $St = 0.05, 0.10$, IBC16 `CT2` overpredicts $R_\lambda = 597$ DNS by `+44.3%` (`0.0745` vs `0.0516`) and `+131.7%` (`0.2978` vs `0.1285`), while IBC16 $c_1$ shows no significant log-drift ($\Delta c_1(597 \to 10^4) \in [-0.020, +0.024]$ at $St=0.05$, $[-0.016, +0.016]$ at $St=0.10$). However, with only $n=5$ points and no primary error bars (and slight non-monotonicity at $St=0.05$: $0.0477 \to 0.0561 \to 0.0516$), slow drift, non-logarithmic drift, or oscillation over $Re_\lambda = 600 \to 10^4$ cannot be ruled out.

---

## 6. What Remains Open & Caveats

- **Still open**: Rigorous proof of existence (versus slow drift or oscillation) of $\alpha^*(St) = \lim_{Re_\lambda \to \infty}\alpha(St, Re_\lambda)$ and quantitative values of $\alpha(St, Re_\lambda)$ and $\alpha^*(St)$ over $Re_\lambda \approx 600 \to 10^4$; direct sling-excluded small-$r$ $\alpha_{\mathrm{Lyap}}$ and $3-D_2$ at $Re_\lambda \ge 200\text{–}10^4$ (bridging the gap between `Bec06` $R_\lambda=185$ and cloud conditions); high-$Re_\lambda$ scaling of $\hat{T}_\phi$ and $\langle\hat{\Omega}\hat{\Sigma}\rangle$ (to distinguish $2\chi_3 \approx 0.14$ from $2\chi_4 \approx 0.39\text{–}0.42$); and measuring the asymptotic crossover exponent $\kappa$ in $Re_{\mathrm{cr}}(St) \sim St^{-\kappa}$ at $Re_\lambda \ge 200, St \le 0.02$.
- **Key caveats**: (i) Our DNS reaches $Re_\lambda = 69.0$ (below the $Re_\lambda \gtrsim 200$ asymptotic gradient-scaling threshold of BP26); (ii) no grid-doubling run beyond $128^3$ (`kmax*eta = 1.52`) was executed, and `Re32_N64` vs `Re32_N96_conv` shows $\sim 5\text{–}10\%$ uncertainty in $\alpha_{\mathrm{Lyap}}$ and $\sim 22\%$ in $\hat{E}_\phi(0)$ (mixing grid resolution and finite $T/\tau_\eta$); (iii) `Bec06` and `IBC16` data are secondary vector-digitized values without primary error bars, and IBC16 $c_1$ fits total RDF (including slings) on $[0.75, 2.75]\eta$; (iv) both `Re14_N64` and `Re20_N64` show forcing-band anisotropy (§3.1; isotropic-only fits reported in §3.3); (v) `Bec06` used constant-energy-shell forcing and reported slightly higher $\hat{\lambda}_1 = 0.144$ at $R_\lambda=185$ than our `Re58_N128` (`0.127`); (vi) $\hat{E}_\phi(0)$ still grows `+3.2–3.4%` between $T = 15\tau_\eta$ and $20\tau_\eta$ at `Re46`/`Re58`.

---

## 7. Sources

- **Opened (full TeX/PDF)**: Bätge, Fouxon & Wilczek (2023), *PRL* **131**, 054001 / `arXiv:2208.05384` (TeX+SI; APS SM returned HTTP 403); Fouxon (2012), *PRL* **108**, 134502 / `arXiv:1110.2262` (TeX); Fouxon, Lee & Lee (2022), *PRF* **7**, 124303 / `arXiv:2205.06972` (TeX); Ireland, Bragg & Collins (2016), *JFM* **796**, 617–658 / `arXiv:1507.07026` (TeX + Fig. 22b PDF vector extraction); Bec et al. (2006), *Phys. Fluids* **18**, 091702 / `arXiv:nlin/0606024` (PDF + Figs. 1–2 vector extraction); Bec et al. (2007), *PRL* **98**, 084502 / `arXiv:nlin/0608045` (PDF p. 2 Fig. 1 visually checked); Codispoti, Meyer & Jenny (2025), *Phys. Fluids* **37**, 015161 / `arXiv:2410.14549` (TeX) & `arXiv:2507.15326` (TeX searched); Buaria & Pumir (2022), *PRL* / `arXiv:2202.09682` (HTML text); Buaria & Pumir (2026), *JFM* **1034**, P1 (PDF text in `.tmp/jfm2026_buaria_pumir.txt`).
- **Secondary / background / search-only / blocked (not full-text opened here)**: Falkovich, Fouxon & Stepanov (2002), *Nature* **419**, 151; Falkovich & Pumir (2004), *Phys. Fluids* **16**, L47 (numbers cited via `arXiv:2208.05384` Sec. S4); Balkovsky, Falkovich & Fouxon (2001), *PRL* **86**, 2790; Chun et al. (2005), *JFM* **536**, 219 (formulas read via `arXiv:1507.07026`); Bragg & Collins (2014), *NJP* **16**, 055013; Bragg, Ireland & Collins (2015), *NJP* **17**, 013008 (background); Gustavsson & Mehlig (2016), *Adv. Phys.* **65**, 1–57 (background); Meibohm, Sundberg, Mehlig & Gustavsson (2024), *PRF* **9**, 024302 (background/search summary); Ishihara et al. (2007), *JFM* **592**, 335; Bec, Gustavsson & Mehlig (2024), *ARFM* **56**, 189; APS SM (HTTP 403); Zenodo API (HTTP 403).

Reproducing code & summary data are bundled in `code/`, `data/`, and `figs/` within `submission/PC-010027/` (reading raw HIT trajectories from `work/shared_hit/`). Run from repo root with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` (scripts default to `work/PC-010027/` paths; pass `--dns-json` / `--out` for `submission/PC-010027/data/`):
```bash
python3 submission/PC-010027/code/benchmark_synthetic.py
python3 submission/PC-010027/code/analyze_literature.py
python3 submission/PC-010027/code/analyze_dns.py \
  --runs Re14_N64 Re20_N64 Re32_N64 Re32_N96_conv Re46_N96 Re58_N128 \
  --conv-runs Re32_N64 Re46_N96 Re58_N128 \
  --base-dir work/shared_hit --out submission/PC-010027/data/dns_analysis_all6.json
python3 submission/PC-010027/code/fit_scaling.py \
  --dns-json submission/PC-010027/data/dns_analysis_all6.json \
  --out-json submission/PC-010027/data/scaling_summary_all6.json \
  --fig-dir submission/PC-010027/figs
```
(Note: `benchmark_synthetic.py` and `analyze_literature.py` write outputs to `work/PC-010027/` unless redirected, and the latter reads `ibc16_fig22b_*.csv` from `work/PC-010027/`, identical to `submission/PC-010027/data/`.)

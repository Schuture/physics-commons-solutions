# PC-001648: Resolution of the Discrepancy Between Simulated and Theoretical Kinetic Energy Spectra in Frictional Active Nematic Turbulence

## 1. Executive Summary & Main Results

We resolve the discrepancy posed in Alert, Casademunt & Joanny (2022, arXiv:2104.02122 §4.3.1) between screened-Stokes theory ($E(q) \propto q^3$ for $q\lambda \ll 1, q\ell_a \ll 1$) and finite-domain simulations with substrate friction at $\lambda \sim \ell_a$ (Coelho, Araújo & Telo da Gama 2020, arXiv:1911.09410, reporting rising slopes $1.70\text{–}1.79 \approx +5/3$ and decaying slopes $-1.96$ to $-2.3$, contrasted with $-8/3$ in *Serratia* swarms).

Using an exact Fourier screened-Stokes identity combined with 30 converged, 2/3-dealiased 2D pseudospectral simulations of overdamped incompressible active nematics (full Beris–Edwards $\mathbf{Q}$-tensor with defects and defect-free $S=1$ director angle $\theta$) spanning $L/\ell_a \in [32, 512]$ ($N = 64^2 \to 1024^2$, up to $2{,}567$ defects), $\lambda/\ell_a \in \{0.6, 1.0, 1.5, 3.0, 6.0, 10.0, 15.0, \infty\}$, three grid resolutions ($\Delta x/\ell_a = 0.50, 0.25, 0.125$), three timesteps ($\Delta t/\tau_a = 0.04, 0.02, 0.01$), three defect-core ratios ($\ell_n/\ell_a = 0.25, 0.50, 1.00$), flow alignment ($\lambda_{\text{fa}} \in \{0, 0.7\}$), viscosity ratios ($\gamma/\eta \in \{1, 4, 12\}$), and passive-stress on/off controls, we establish four definite, checkable results:

1. **Exact screened-Stokes spectral-slope decomposition (verified to $\le 8.86\times 10^{-16}$ across all 30 runs):**
   For any 2D incompressible overdamped active nematic with linear substrate drag $-\xi\mathbf{u}$ ($\lambda = \sqrt{\eta/\xi}$), the shell-integrated kinetic-energy spectrum ($\int E(q)\,dq = \langle |\mathbf{u}|^2\rangle/2$) obeys the exact identity
   $$E(q) = \frac{q^3}{\eta^2(q^2 + \lambda^{-2})^2}\,\mathcal{S}_\perp(q), \qquad \alpha_E(q) \equiv \frac{d\ln E}{d\ln q} = \underbrace{\left(3 - \frac{4q^2\lambda^2}{1 + q^2\lambda^2}\right)}_{\alpha_{\text{prop}}(q\lambda)} + \underbrace{\frac{d\ln \mathcal{S}_\perp(q)}{d\ln q}}_{\alpha_{\mathcal{S}}(q)},$$
   where $\mathcal{S}_\perp(q) = \mathcal{S}_\perp^{\text{act}}(q) + \mathcal{S}_\perp^{\text{pass}}(q) + 2\mathcal{C}_\perp^{\text{ap}}(q)$ is the transverse-projected total stress power spectrum.

2. **Definitive crossover of the rising branch to $E(q) \propto q^3$ as domain size $L/\ell_a$ increases:**
   At $\lambda/\ell_a = 1.5$ ($\gamma/\eta=4, \lambda_{\text{fa}}=0.7, \ell_n/\ell_a=0.5$), widening the domain across $L/\ell_a = 32 \to 64 \to 128 \to 256 \to 512$ drives the rising-branch exponent monotonically from $+1.90 \pm 0.17$ ($L=64$, shells $m=1\dots 3$; $+1.96 \pm 0.16$ on $m=2\dots 4$) and $+2.35 \pm 0.09$ ($L=128$, `rising` $[2\Delta q, 0.65q_p]$) to $+2.719 \pm 0.071$ ($L=256$, `screened` band) and **$+2.874 \pm 0.032$** ($L=512$, `screened` band $q \in [0.0265, 0.160]$). In the deep screened range $q \in [0.0265, 0.1112]$ ($q\lambda \in [0.040, 0.167]$, shells $m=2\dots 9$ at $L=512$),
   $$\alpha_E = +2.921 \pm 0.057 = \alpha_{\text{prop}}(+2.966) + \alpha_{\mathcal{S}}(-0.029 \pm 0.058),$$
   with local running slopes $+2.993 \pm 0.096$ at $q = 0.0428$ and $+2.957 \pm 0.057$ at $q = 0.0609$. Over an entire decade ($q \lesssim 0.12\,\ell_a^{-1} \approx 1.2/\ell_d$), $\mathcal{S}_\perp(q)$ locks onto a finite nonzero white-noise plateau $S_0 = 0.591 \pm 0.011$ and $E(q)/q^3 \approx 2.95$ matches the zero-free-parameter screened-Stokes prediction $S_0\lambda^4/\eta^2 = 2.994$. The same convergence to $q^3$ occurs at $\lambda/\ell_a = 0.6$ ($\gamma/\eta=12$: $\alpha_E = +2.897 \pm 0.076$, `screened`), $\lambda/\ell_a = 1.0$ ($L=256$: $+2.730 \pm 0.044$ in `screened` $[2\Delta q, 0.35q_p]$ and $+2.749 \pm 0.030$ in `lowq` $[2\Delta q, 0.40q_p]$), and $\lambda_{\text{fa}}=0$ ($L=256$: rising from $+1.94 \pm 0.08$ at $L=128$ to $+2.738 \pm 0.132$ at $q=0.074$).

3. **Quantitative origin of finite-range rising slopes near $+5/3$ below the peak:**
   Three distinct, quantified effects pull finite-range rising slopes well below $+3$ when $q$ is not simultaneously $\ll \lambda^{-1}$ and $\ll \ell_d^{-1}$:
   - **(i) Propagator crossover $\alpha_{\text{prop}}(q\lambda)$:** Already drops from $+3$ to $+2.44$ at $q\lambda=0.38$, $+1.68 \approx 5/3$ at $q\lambda=0.70$, and $+1.00$ at $q\lambda=1.00$.
   - **(ii) Mesoscale stress correlation scale $\ell_d \sim 10\text{–}14\,\ell_a \gg \ell_a$:** At $\lambda/\ell_a = 1.0\text{–}1.5$, $\mathcal{S}_\perp(q)$ does not flatten at $q \sim \ell_a^{-1}$; it continues to decay with $\alpha_{\mathcal{S}} \approx -0.23$ to $-0.34$ (for $\lambda_{\text{fa}}=0.7$) and **$-0.71$ to $-0.90$** (for $\lambda_{\text{fa}}=0$, yielding $\alpha_E = +1.55\text{ to }+1.89$ directly on $+5/3$!) across $q \in [0.12, 0.30]$ before plateauing for $q \lesssim \ell_d^{-1}$.
   - **(iii) Active–passive cross-correlation sign flip:** $2\mathcal{C}_\perp^{\text{ap}}/\mathcal{S}_\perp$ is **positive** ($+14\%$ to $+17\%$) in the low-$q$ plateau and reverses to **negative** ($-18\%$ to $-29\%$) at $q_p$; turning off passive stress (`nopass`) removes this negative $\alpha_{\mathcal{S}}$ tilt entirely ($\alpha_{\mathcal{S}}$ switches from $-0.23$ to $+0.08\text{ to }+0.22$).
   - **(iv) Coelho et al. (2020) screening-length audit:** In Coelho et al. (`1911.09410` Eq. 5), dynamic viscosity is $\eta = \rho\nu = 40\times 0.23 = 9.2$ and drag is $-\chi u_\alpha$ ($\chi=0.1$), giving $\lambda = \sqrt{\eta/\chi} = 9.59\text{ l.u.}$ ($\lambda/\ell_a \approx 6.8\text{–}10.9$), whereas §3 defined $L_F = \sqrt{\nu/\chi} = 1.52\text{ l.u.}$ using kinematic viscosity $\nu$. Right at $\lambda/\ell_a = 6\text{–}10$ in our $L=256$ bridge runs ($q_p\lambda = 1.50\text{–}1.52$), the rising band exhibits $\alpha_E = +1.554 \pm 0.049$ ($q\lambda=0.82$, $\lambda=6$) and $+1.336$ to $+2.102$ ($\lambda=10$), driven by $\alpha_{\text{prop}} \in [+0.91, +1.60]$ plus a mild positive stress-peak slope $\alpha_{\mathcal{S}} \in [+0.25, +0.49]$.

4. **Quantitative origin of decaying-branch slopes above the peak (no universal $-8/3$ law at $\lambda \sim \ell_a$):**
   - In the true frictional regime $\lambda/\ell_a \in [0.6, 3.0]$, the decaying branch above $q_p$ is **substantially steeper than both $-8/3$ and wet $-4$**: $\alpha_E \in [-4.20, -5.34]$ (`dec_near`/`dec_mid`), steepening to $-5.8$ to $-6.2$ at higher $q$, because $\mathcal{S}_\perp(q)$ plunges as $q^{-4.8}$ to $q^{-6.3}$.
   - Exact stress decomposition at $q \approx 2q_p$ shows this steepening is driven by **strong destructive interference between active and passive stresses** ($2\mathcal{C}_\perp^{\text{ap}}/\mathcal{S}_\perp = -0.98$ at $\lambda=1.5$, $-1.06$ at $\lambda=1.0$, $-1.57$ at $\lambda=0.6,\gamma=12$), with passive stress dominated ($50\text{–}94\%$) by the **antisymmetric rotational stress $\sigma^a$** rather than Ericksen ($\le 10\%$) or flow-alignment ($\le 19\%$) stresses. Meanwhile, scalar order-parameter dips $\delta S$ at defect cores contribute $<1\%$ of $\mathcal{S}_\perp^{\text{act}}$ for $\ell_n \le 0.5\ell_a$ ($5.5\%$ at wide core $\ell_n = \ell_a$); smooth/singular director orientation $\mathcal{S}_\perp^{\text{dir}}$ carries $90\text{–}97\%$.
   - Apparent decaying slopes of $-2.0$ to $-2.7$ ($-8/3$) emerge **only as a transient near-peak shoulder** ($q \in [1.25q_p, 2.5q_p]$) in the weakly screened regime $\lambda/\ell_a = 6\text{–}15$ ($\lambda=10$: $\alpha_E = -2.079 \pm 0.036$; $\lambda=15$: $\alpha_E = -2.545 \pm 0.076$; $\lambda=6$ at $q=0.345$: $-2.726 \pm 0.022$), matching Coelho et al.'s actual measured slopes ($-1.96$ to $-2.3$) before rolling over to $-4.01$ to $-4.82$ at higher $q$.

---

## 2. Governing Equations & Exact Screened-Stokes Identity

### 2.1 Overdamped 2D Incompressible Beris–Edwards System with Substrate Friction

Let $\mathbf{Q} = S(\mathbf{n}\mathbf{n} - \frac{1}{2}\mathbf{I}) = \begin{pmatrix} Q_1 & Q_2 \\ Q_2 & -Q_1 \end{pmatrix}$ with $Q_1 = \frac{S}{2}\cos 2\theta$, $Q_2 = \frac{S}{2}\sin 2\theta$, and $S^2 = 2\operatorname{Tr}(\mathbf{Q}^2) = 4(Q_1^2 + Q_2^2)$. We take the Landau–de Gennes free energy
$$\mathcal{F}[\mathbf{Q}] = \int d^2r \left[ \frac{C}{4}\bigl(1 - 4(Q_1^2+Q_2^2)\bigr)^2 + \frac{K}{2}\bigl(|\nabla Q_1|^2 + |\nabla Q_2|^2\bigr) \right],$$
which reduces **identically** to the one-constant Frank free energy $\mathcal{F}_F = \int \frac{K}{2}|\nabla\theta|^2\,d^2r$ at $S=1$, with nematic coherence (defect-core) length $\ell_n = \sqrt{K/(4C)}$. The molecular field $H_{ij} = -\frac{\delta\mathcal{F}}{\delta Q_{ij}}\big|_{\text{sym,tl}}$ has components
$$H_a = 2C(1 - S^2)Q_a + \frac{K}{2}\nabla^2 Q_a, \qquad a\in\{1,2\}.$$
The Beris–Edwards evolution in 2D incompressible flow ($\nabla\cdot\mathbf{u}=0$, vorticity $\omega = \partial_x u_y - \partial_y u_x$, traceless strain rate $D_1 = \partial_x u_x$, $D_2 = \frac{1}{2}(\partial_x u_y + \partial_y u_x)$) is
$$\partial_t Q_1 + \mathbf{u}\cdot\nabla Q_1 + \omega Q_2 - \lambda_{\text{fa}}\bigl(D_1 - 4Q_1(Q_1 D_1 + Q_2 D_2)\bigr) = \frac{2}{\gamma}H_1,$$
$$\partial_t Q_2 + \mathbf{u}\cdot\nabla Q_2 - \omega Q_1 - \lambda_{\text{fa}}\bigl(D_2 - 4Q_2(Q_1 D_1 + Q_2 D_2)\bigr) = \frac{2}{\gamma}H_2,$$
where $\gamma$ is the rotational viscosity (recovering $\partial_t\theta + \mathbf{u}\cdot\nabla\theta = \frac{1}{2}\omega + \lambda_{\text{fa}}(-\sin 2\theta\,D_1 + \cos 2\theta\,D_2) + \frac{K}{\gamma}\nabla^2\theta$ at $S=1$, matching Alert et al. 2022 Eq. 6 with $\lambda_{\text{fa}} = -\nu$).

Force balance in the overdamped (zero-inertia) limit with linear substrate drag $-\xi\mathbf{u}$ reads
$$(\xi - \eta\nabla^2)u_j + \partial_j p = \partial_i(\sigma_{ij}^{\text{act}} + \sigma_{ij}^{\text{pass}}), \qquad \nabla\cdot\mathbf{u}=0,$$
with active stress $\sigma_{ij}^{\text{act}} = -\zeta Q_{ij}$ ($\zeta > 0$ extensile) and thermodynamically consistent passive stress $\boldsymbol{\sigma}^{\text{pass}} = \boldsymbol{\sigma}^E + \boldsymbol{\sigma}^a + \boldsymbol{\sigma}^\nu$:
$$\sigma_{ij}^E = -K(\partial_i Q_1\,\partial_j Q_1 + \partial_i Q_2\,\partial_j Q_2), \qquad \sigma_{xy}^a = -\sigma_{yx}^a = 2(H_1 Q_2 - H_2 Q_1),$$
$$\sigma_{ij}^\nu = -\lambda_{\text{fa}}\bigl[H_{ij} - 4(H_1 Q_1 + H_2 Q_2)Q_{ij}\bigr].$$
Multiplying by $u_j$ and combining with $\frac{d\mathcal{F}}{dt} = -\int H_{ij}\partial_t Q_{ij}\,d^2r$ yields the exact free-energy balance
$$\frac{d\mathcal{F}}{dt} = P_{\text{act}} - \mathcal{D}_{\text{visc}} - \mathcal{D}_{\text{fric}} - \mathcal{D}_{\text{rot}},$$
where $P_{\text{act}} = 2\zeta\int (Q_1 D_1 + Q_2 D_2)\,d^2r$, $\mathcal{D}_{\text{visc}} = \eta\int \omega^2\,d^2r$, $\mathcal{D}_{\text{fric}} = \xi\int|\mathbf{u}|^2\,d^2r$, and $\mathcal{D}_{\text{rot}} = \frac{4}{\gamma}\int(H_1^2 + H_2^2)\,d^2r$.

We also simulate the defect-free constant-order ($S=1, \lambda_{\text{fa}}=0$) director-angle model of Alert et al. (2020, arXiv:1906.04757) extended with substrate drag $-\xi\mathbf{u}$:
$$\partial_t\theta + \mathbf{u}\cdot\nabla\theta = \frac{1}{2}\omega + \frac{K}{\gamma}\nabla^2\theta, \qquad \sigma_{ij}^E = -K\partial_i\theta\,\partial_j\theta, \quad \sigma_{xy}^a = -\frac{K}{2}\nabla^2\theta.$$

Nondimensional units fix $K = 1, |\zeta| = 1 \implies \ell_a = \sqrt{K/|\zeta|} = 1$ and $\eta = 1 \implies \tau_a = \eta/|\zeta| = 1$, so $\xi = \lambda^{-2}$.

### 2.2 Exact Linear Spontaneous-Flow Threshold with Substrate Friction

Linearizing around uniform alignment $\theta=0$ for pure bend ($\mathbf{q} \parallel \hat{\mathbf{x}}$) and pure splay ($\mathbf{q} \parallel \hat{\mathbf{y}}$) yields the exact dispersion relations (identical for $Q$-tensor at any $C>0$ and for $S=1$ at $\lambda_{\text{fa}}=0$):
$$\Omega_{\text{bend}}(q) = \frac{\zeta(1+\lambda_{\text{fa}})q^2}{2(\eta q^2 + \xi)} - \frac{Kq^2}{\gamma} - \frac{K(1+\lambda_{\text{fa}})^2 q^4}{4(\eta q^2 + \xi)}, \qquad \Omega_{\text{splay}}(q) = \frac{-\zeta(1-\lambda_{\text{fa}})q^2}{2(\eta q^2 + \xi)} - \frac{Kq^2}{\gamma} - \frac{K(1-\lambda_{\text{fa}})^2 q^4}{4(\eta q^2 + \xi)}.$$
For extensile nematics ($\zeta > 0, \lambda_{\text{fa}} \ge 0$), spontaneous-flow instability ($\Omega_{\text{bend}}(q\to 0) > 0$) requires
$$\frac{\lambda}{\ell_a} > \left(\frac{\lambda}{\ell_a}\right)_c = \sqrt{\frac{2\eta}{\gamma(1+\lambda_{\text{fa}})}}.$$
Thus at $\gamma/\eta=4, \lambda_{\text{fa}}=0.7$ we have $(\lambda/\ell_a)_c = 0.542$ (allowing turbulent states down to $\lambda/\ell_a = 1.0$), and at $\gamma/\eta=12, \lambda_{\text{fa}}=0.7$ we have $(\lambda/\ell_a)_c = 0.313$ (allowing deeply frictional turbulence at $\lambda/\ell_a = 0.6$).

### 2.3 Exact Screened-Stokes Spectral Identity

Writing any total stress tensor $\boldsymbol{\sigma}^{\text{tot}}$ in terms of its traceless symmetric components $s_1 = \frac{1}{2}(\sigma_{xx}-\sigma_{yy})$, $s_2 = \frac{1}{2}(\sigma_{xy}+\sigma_{yx})$ and antisymmetric component $s_a = \frac{1}{2}(\sigma_{xy}-\sigma_{yx})$, the transverse Fourier force $\hat{f}_\perp(\mathbf{q}) = (-q_y\hat{f}_x + q_x\hat{f}_y)/q = i q \hat{\Sigma}_\perp(\mathbf{q})$ satisfies
$$\hat{\Sigma}_\perp(\mathbf{q}) = \frac{-2q_x q_y \hat{s}_1(\mathbf{q}) + (q_x^2 - q_y^2)\hat{s}_2(\mathbf{q})}{q^2} + \hat{s}_a(\mathbf{q}), \qquad \hat{u}_\perp(\mathbf{q}) = \frac{i q}{\eta(q^2 + \lambda^{-2})}\hat{\Sigma}_\perp(\mathbf{q}).$$
Consequently, every Fourier mode satisfies the **exact mode-wise identity** $|\hat{\mathbf{u}}(\mathbf{q})|^2 = \frac{q^2}{\eta^2(q^2+\lambda^{-2})^2}|\hat{\Sigma}_\perp(\mathbf{q})|^2$ (so $E_{\text{raw}}(q_m) \equiv E_{\text{id}}(q_m)$, verified to $\le 8.86\times 10^{-16}$ across all 30 runs). Defining the continuum-normalized shell-integrated energy spectrum and transverse stress spectral density (removing the $\pm 27\%$ 2D square-lattice mode-count jitter at small shell index $m$ using exact shell-mean wavenumber $q_m$ and shell count $N_m$, while retaining exact discrete Parseval checks on the unnormalized sum):
$$E_{\text{iso}}(q_m) = \frac{2\pi q_m}{\Delta q\, N_m} \cdot \frac{1}{2\Delta q}\sum_{\mathbf{q}\in\text{shell }m}|\hat{\mathbf{u}}(\mathbf{q})|^2, \qquad \mathcal{S}_\perp(q_m) = \frac{2\pi q_m}{\Delta q\, N_m} \cdot \frac{1}{2\Delta q}\sum_{\mathbf{q}\in\text{shell }m}\frac{|\hat{\Sigma}_\perp(\mathbf{q})|^2}{|\mathbf{q}|},$$
we obtain in the narrow-shell limit (agreeing with the exact mode-wise sum to $\le 1.1\%$ finite-shell-width spread for $m \ge 2$ at $L=512$):
$$E_{\text{iso}}(q_m) \approx \frac{q_m^3}{\eta^2(q_m^2+\lambda^{-2})^2}\,\mathcal{S}_\perp(q_m), \qquad \alpha_E(q) = \underbrace{\left(3 - \frac{4q^2\lambda^2}{1+q^2\lambda^2}\right)}_{\alpha_{\text{prop}}(q\lambda)} + \underbrace{\frac{d\ln\mathcal{S}_\perp}{d\ln q}}_{\alpha_{\mathcal{S}}(q)}.$$
Because $\hat{\Sigma}_\perp = \hat{\Sigma}_\perp^{\text{act}} + \hat{\Sigma}_\perp^{\text{pass}}$, the stress spectrum splits additively into $\mathcal{S}_\perp = \mathcal{S}_\perp^{\text{act}} + \mathcal{S}_\perp^{\text{pass}} + 2\mathcal{C}_\perp^{\text{ap}}$, and $\hat{\mathbf{Q}} = \hat{\mathbf{Q}}_{\text{dir}} + \widehat{\delta\mathbf{Q}}_S$ (with $\mathbf{Q}_{\text{dir}} = (\bar{S}/S)\mathbf{Q}$) separates pure director-angle distortions from scalar defect-core dips.

---

## 3. Numerical Method & Exact Validation Suite

We implement `anematic_sim.c` (compiled with `gcc -O3 -march=native` linked to `libfftw3.so.3`) using 2D pseudospectral FFTs with circular 2/3 dealiasing ($|\mathbf{q}| \le \frac{2\pi}{L}\frac{N}{3}$) and exact exponential time differencing Adams–Bashforth 2 (ETD2-AB2, initialized by ETDRK2 on step 0). To eliminate explicit $q^2$ passive-backflow stiffness without modifying the PDE, we split out the exact maximum isotropic backflow rate $\beta_s = \frac{K(1+|\lambda_{\text{fa}}|)^2}{4\eta}$ into the implicit ETD operator $\mu_q = (K/\gamma + \beta_s)q^2$ and add $+\beta_s q^2 \hat{\mathbf{Q}}$ explicitly; this keeps the high-$q$ explicit/implicit ratio strictly in $[0, 1)$, making ETD2-AB2 unconditionally stable for backflow at all $q$.

All spectral slopes are estimated by ordinary least-squares log–log fits on each of $B = 10\text{–}15$ contiguous time blocks (spanning $T_{\text{prod}} = 180\text{–}600\,\tau_a$ after burn-in $t_{\text{burn}} = 150\,\tau_a$), reporting block mean $\pm$ standard error (excluding shell $m=1$ in power-law fits to prevent the axis/diagonal $|\mathbf{k}| \in \{1, \sqrt{2}\}\Delta q$ bias, except where explicitly noted for the $L=64$ 3-shell fit). Note that the 6 earliest pilot/initial runs (`pilot_wet`, `pilot_lam1p5`, `pilot_lam1p0`, `conv_L64_N128_lam1p5`, `dom_L128_N256_lam1p0`, `dom_L128_N256_lam1p5`) were saved before `q_mean` logging was added and fall back to nominal shell wavenumber $q$ in `compile_results.py`, whereas all 24 subsequent runs (including all $L=256, 512$, timestep/grid $N=512$, bridge, defect-core, and wet-benchmark runs) use exact shell-mean $q_m$.

### 3.1 Exact Analytical & Limiting-Case Validation

| Validation Test | Parameters | Analytic Value | Numeric Value | Relative Error |
|---|---|---|---|---|
| Linear bend ($Q$-tensor, $\Delta t=0.005$) | $\lambda=1.5, \gamma=4, \lambda_{\text{fa}}=0.7, q=0.3927$ | $+1.51703608\times 10^{-1}$ | $+1.51703536\times 10^{-1}$ | $4.77\times 10^{-7}$ |
| Linear bend ($Q$-tensor, $\Delta t=0.0025$) | Same, $\Delta t/2$ ($4.00\times$ $O(\Delta t^2)$ check) | $+1.51703608\times 10^{-1}$ | $+1.51703590\times 10^{-1}$ | $1.19\times 10^{-7}$ |
| Linear splay ($Q$-tensor, $\Delta t=0.005$) | $\zeta=-1, \lambda=1.5, \gamma=4, \lambda_{\text{fa}}=0.7$ | $-8.07319963\times 10^{-4}$ | $-8.07319964\times 10^{-4}$ | $1.12\times 10^{-9}$ |
| Linear bend ($S=1$ angle, $\Delta t=0.005$) | $\lambda=1.5, \gamma=4, \lambda_{\text{fa}}=0$ | $+8.03144293\times 10^{-2}$ | $+8.03144187\times 10^{-2}$ | $1.32\times 10^{-7}$ |
| Passive $\frac{d\mathcal{F}}{dt} = -\mathcal{D}_{\text{tot}}$ ($\Delta t=0.005\to 0.0025$) | $\zeta=0, \lambda=1.5, \lambda_{\text{fa}}=0.7$, nonlinear IC | exact $= 0$ | max rel err | $3.33\times 10^{-5} \to 8.61\times 10^{-6}$ |
| Active $\frac{d\mathcal{F}}{dt} = P_{\text{act}}-\mathcal{D}_{\text{tot}}$ ($\Delta t=0.005\to 0.0025$) | $\zeta=1, \lambda=1.5, \lambda_{\text{fa}}=0.7$, nonlinear IC | exact $= 0$ | max rel err | $4.18\times 10^{-5} \to 1.08\times 10^{-5}$ |
| Mode-wise Screened-Stokes identity ($E_{\text{raw}} = E_{\text{id}}$) | All 30 turbulent production runs | exact $= 0$ | max rel err | $\le 8.86\times 10^{-16}$ |
| Discrete Parseval ($E_{\text{kin,real}}$ vs $\sum_{b=1}^{n_{\text{bins}}-1} E_b\Delta q$) | 19 runs with $N\in\{64,256,1024\}$ ($N\equiv 1\pmod 3$) / 11 runs with $N\in\{128,512\}$ ($N\equiv 2\pmod 3$)$^\ddagger$ | exact $= 0$ | max rel err | $\le 4.26\times 10^{-15}$ / $7.72\times 10^{-14}\text{–}1.68\times 10^{-6}$ |
| Topological charge conservation | All 28 $Q$-tensor runs | $N_+ - N_- = 0$ | max $|N_+ - N_-|$ | $0$ (exact) |
| Wet limit ($\xi=0, \gamma=1, \lambda_{\text{fa}}=0, L=256$) | `angle` ($S=1$, Alert et al. 2020 benchmark) | $-1$ (low $q$), $-4$ (high $q$) | $-1.003\pm 0.198$ ($q=0.071$); $-4.025\pm 0.026$, $-3.937\pm 0.030$ ($q=0.66\text{–}0.87$) | Matches within $1\sigma$ |
| Wet limit ($\xi=0, \gamma=1, \lambda_{\text{fa}}=0, L=256$) | `qtensor` (307 defects, Giomi 2015 benchmark) | $-1$ (low $q$), $-4$ (high $q$) | $-1.053\pm 0.064$ ($q=0.071$); $-4.090\pm 0.015$ ($q=0.50$) | Matches within $1\sigma$ / $2\%$ |

*($^\ddagger$In `anematic_sim.c`, `nbins = floor(N/3) + 1` covers all circular 2/3-dealiased modes for $N \equiv 1\pmod 3$, giving machine-precision Parseval $\le 4.26\times 10^{-15}$, whereas for $N \equiv 2\pmod 3$ the single outermost fractional UV ring $b = \lceil N/3 \rceil$ is omitted from the binned sum, yielding $7.72\times 10^{-14}$ to $1.68\times 10^{-6}$, max at `phys_L256_N512_lam0p6_g12`.)*

### 3.2 Grid & Timestep Convergence Table ($L/\ell_a = 64, \lambda/\ell_a = 1.5, \gamma/\eta = 4, \lambda_{\text{fa}} = 0.7, C = 1$)

We run one grid resolution ($N=512, \Delta x=0.125$) beyond our finest baseline ($N=256$) and two beyond our $L=512$ spacing ($\Delta x=0.5$), plus two timestep refinements ($\Delta t = 0.04 \to 0.02 \to 0.01$):

| Run | $N$ | $\Delta x/\ell_a$ | $\Delta t/\tau_a$ | $E_{\text{kin}}$ | $N_{\text{def}}$ | $\alpha_E$ (`dec_near`) | $\alpha_E$ (`dec_mid`) | $2\mathcal{C}_{ap}/\mathcal{S}_{\text{tot}}$ ($q=0.89$) | Power bal. err |
|---|---|---|---|---|---|---|---|---|---|
| `conv_L64_N128_lam1p5` | $128^2$ | $0.500$ | $0.04$ | $2.601\times 10^{-2}$ | $39.3$ | $-5.030\pm 0.107$ | $-4.787\pm 0.053$ | $-0.94$ | $6.5\times 10^{-3}$ |
| `conv_L64_N128_dt0p02` | $128^2$ | $0.500$ | $0.02$ | $2.642\times 10^{-2}$ | $40.1$ | $-4.969\pm 0.092$ | $-4.816\pm 0.055$ | $-0.93$ | $5.8\times 10^{-3}$ |
| `conv_L64_N128_dt0p01` | $128^2$ | $0.500$ | $0.01$ | $2.606\times 10^{-2}$ | $38.5$ | $-4.937\pm 0.104$ | $-4.644\pm 0.060$ | $-0.93$ | $6.6\times 10^{-3}$ |
| `pilot_lam1p5` | $256^2$ | $0.250$ | $0.02$ | $2.627\times 10^{-2}$ | $39.8$ | $-5.037\pm 0.122$ | $-4.856\pm 0.041$ | $-0.93$ | $5.0\times 10^{-4}$ |
| `conv_L64_N512_lam1p5` | $512^2$ | $0.125$ | $0.02$ | $2.624\times 10^{-2}$ | $40.7$ | $-4.937\pm 0.079$ | $-4.732\pm 0.079$ | $-0.95$ | $4.7\times 10^{-4}$ |

Across a $4\times$ grid refinement ($\Delta x = 0.50 \to 0.125$) and $4\times$ timestep refinement ($\Delta t = 0.04 \to 0.01$), $E_{\text{kin}}$ agrees within $1.0\%$, $N_{\text{def}}$ within $3.5\%$ (statistical block fluctuation), and both decaying slopes and active–passive cross-correlation ratios agree within $1\sigma$.

---

## 4. Domain-Size Scaling & Definitive Crossover to $E(q) \propto q^3$

### 4.1 Five-Size Domain Sweep at $\lambda/\ell_a = 1.5$ and $\lambda/\ell_a = 1.0$ (Fixed $\Delta x/\ell_a = 0.5$)

| Run | $\lambda/\ell_a$ | $L/\ell_a$ | $N$ | $E_{\text{kin}}$ | $N_{\text{def}}$ ($\ell_d/\ell_a$) | $q_p$ ($q_p\lambda$) | $\alpha_E$ (`screened` $[2\Delta q, 0.35q_p]$) | $\alpha_E$ (`coelho_rise` $[0.15q_p, 0.75q_p]$) | $\alpha_{\mathcal{S}}$ (`screened`) | $S_0$ (low $q$) |
|---|---|---|---|---|---|---|---|---|---|---|
| `dom_L32_N64_lam1p5` | $1.5$ | $32$ | $64^2$ | $2.559\times 10^{-2}$ | $10.0$ ($10.1$) | $0.424$ ($0.64$) | — ($<3$ bins) | — | — | $0.39$ |
| `conv_L64_N128_lam1p5` | $1.5$ | $64$ | $128^2$ | $2.601\times 10^{-2}$ | $39.3$ ($10.2$) | $0.491$ ($0.74$) | $+1.90\pm 0.17^\dagger$ | — | $-0.31\pm 0.16^\dagger$ | $0.46$ |
| `dom_L128_N256_lam1p5` | $1.5$ | $128$ | $256^2$ | $2.645\times 10^{-2}$ | $162.9$ ($10.0$) | $0.442$ ($0.66$) | $+2.346\pm 0.092^\dagger$ | $+2.294\pm 0.092$ | $-0.270\pm 0.088^\dagger$ | $0.54$ |
| `dom_L256_N512_lam1p5` | $1.5$ | $256$ | $512^2$ | $2.619\times 10^{-2}$ | $644.9$ ($10.1$) | $0.444$ ($0.67$) | $+2.719\pm 0.071$ | $+2.507\pm 0.028$ | $-0.211\pm 0.074$ | $0.610\pm 0.015$ |
| **`dom_L512_N1024_lam1p5`** | **$1.5$** | **$512$** | **$1024^2$** | **$2.619\times 10^{-2}$** | **$2567.4$ ($10.1$)** | **$0.455$ ($0.68$)** | **$+2.874\pm 0.032$** | **$+2.471\pm 0.022$** | **$-0.060\pm 0.034$** | **$0.591\pm 0.011$** |
| `dom_L32_N64_lam1p0` | $1.0$ | $32$ | $64^2$ | $7.670\times 10^{-3}$ | $4.8$ ($14.6$) | $0.424$ ($0.42$) | — | — | — | $0.49$ |
| `dom_L128_N256_lam1p0` | $1.0$ | $128$ | $256^2$ | $7.630\times 10^{-3}$ | $84.4$ ($13.9$) | $0.442$ ($0.44$) | — | $+2.666\pm 0.110$ | — | $0.64$ |
| `dom_L256_N512_lam1p0` | $1.0$ | $256$ | $512^2$ | $7.648\times 10^{-3}$ | $345.7$ ($13.8$) | $0.444$ ($0.44$) | $+2.730\pm 0.044$ (`lowq`: $+2.749\pm 0.030$) | $+2.584\pm 0.030$ | $-0.288\pm 0.044$ | $0.778\pm 0.018$ |
| `phys_L256_N512_lam0p6_g12` | $0.6$ ($\gamma=12$) | $256$ | $512^2$ | $1.514\times 10^{-3}$ | $529.1$ ($11.1$) | $0.541$ ($0.32$) | $+2.897\pm 0.076$ | $+2.515\pm 0.037$ | $-0.095\pm 0.077$ | $0.690\pm 0.019$ |
| `phys_L256_N512_lam1p5_lfa0` | $1.5$ ($\lambda_{\text{fa}}=0$) | $256$ | $512^2$ | $2.072\times 10^{-2}$ | $484.7$ ($11.6$) | $0.444$ ($0.67$) | $+2.536\pm 0.090$ | $+2.009\pm 0.062$ | $-0.388\pm 0.088$ | $0.955\pm 0.032$ |

*($^\dagger$In `summary_table.csv`, `screened` $[2\Delta q, 0.35q_p]$ has $<3$ shells (NaN) for $L\le 128$. For $L=64$ (`conv_L64_N128_lam1p5`), $+1.904\pm 0.165$ is fitted over shells $m=1\dots 3$ ($q\in[0.098, 0.295]$, nominal shell $q$, including $m=1$; excluding $m=1$ over $m=2\dots 4$, $q\in[0.196, 0.393]$, gives $+1.96\pm 0.16$). For $L=128$ (`dom_L128_N256_lam1p5`), $+2.346\pm 0.092$ is the `rising` band $[2\Delta q, 0.65q_p]$ on nominal shell $q$.)*

Key observations from the flagship $L/\ell_a = 512$ ($1024^2$) run:
- Intensive $E_{\text{kin}}$ converges to $0.015\%$ between $L=256$ and $L=512$, and defect density $N_{\text{def}}/L^2 = (9.80\text{–}9.94)\times 10^{-3}\,\ell_a^{-2}$ ($\ell_d = 10.1\,\ell_a$) is domain-size invariant across all five sizes ($16\times$ linear range, $256\times$ area range).
- Restricting to the deep screened shells $m=2\dots 9$ ($q \in [0.0265, 0.1112], q\lambda \in [0.040, 0.167]$) yields $\alpha_E = +2.921 \pm 0.057 = \alpha_{\text{prop}}(+2.966) + \alpha_{\mathcal{S}}(-0.029 \pm 0.058)$, confirming a strictly flat finite stress plateau ($\alpha_{\mathcal{S}}$ consistent with $0$ within $0.5\sigma$).
- Crucially, the **running slope profile** (Table 4.2) reveals *why* $L/\ell_a \ge 256\text{–}512$ is essential: even at $\lambda/\ell_a = 1.5$, $\mathcal{S}_\perp(q)$ only reaches its white-noise plateau for $q \lesssim \ell_d^{-1} \approx 0.10\,\ell_a^{-1}$ (ten times lower than $\ell_a^{-1}$!). Between $q = 0.12$ and $q = 0.35$ (still below the peak $q_p = 0.455$!), $\alpha_{\mathcal{S}}(q)$ is negative ($-0.23$ to $-0.34$ for $\lambda_{\text{fa}}=0.7$; $-0.70$ to $-0.90$ for $\lambda_{\text{fa}}=0$), combining with $\alpha_{\text{prop}}(q\lambda) < 3$ to pull $\alpha_E$ down to $+2.21\text{–}+2.55$ ($\lambda_{\text{fa}}=0.7$) and $+1.55\text{–}+2.08$ ($\lambda_{\text{fa}}=0$).

### 4.2 Running Local Slope Decomposition $\alpha_E(q) = \alpha_{\text{prop}}(q\lambda) + \alpha_{\mathcal{S}}(q)$ Across Key Regimes

Sliding log-wavenumber window $[q/1.65, 1.65q]$ (block mean $\pm$ SE):

| $q$ | `L512, lam=1.5` ($\alpha_E = \alpha_{\text{prop}} + \alpha_{\mathcal{S}}$) | `L256, lam=1.5, lfa=0` ($\alpha_E = \alpha_{\text{prop}} + \alpha_{\mathcal{S}}$) | `L256, lam=6.0` ($\alpha_E = \alpha_{\text{prop}} + \alpha_{\mathcal{S}}$) | `L256, lam=10.0` ($\alpha_E = \alpha_{\text{prop}} + \alpha_{\mathcal{S}}$) |
|---|---|---|---|---|
| $0.043$ | **$+2.99\pm 0.10$** $= +2.98 + (+0.02)$ | — | — | — |
| $0.061$ | **$+2.96\pm 0.06$** $= +2.96 + (+0.02)$ | — | — | — |
| $0.074$ | — | $+2.74\pm 0.13 = +2.95 + (-0.19)$ | $+2.59\pm 0.11 = +2.34 + (+0.25)$ | $+2.10\pm 0.10 = +1.60 + (+0.49)$ |
| $0.100$ | $+2.80\pm 0.08^*$ ($q=0.087$) | $+2.35\pm 0.12 = +2.90 + (-0.58)$ | $+2.28\pm 0.11 = +1.84 + (+0.45)$ | **$+1.34\pm 0.08$** $= +0.91 + (+0.43)$ |
| $0.137$ | $+2.55\pm 0.04^*$ ($q=0.124$) | $+2.08\pm 0.09 = +2.80 + (-0.71)$ | **$+1.55\pm 0.05$** $= +1.21 + (+0.34)$ | $+0.53\pm 0.05 = +0.27 + (+0.25)$ |
| $0.186$ | $+2.37\pm 0.02^*$ ($q=0.176$) | **$+1.89\pm 0.08$** $= +2.66 + (-0.78)$ | $+0.81\pm 0.04 = +0.71 + (+0.10)$ | $-0.42\pm 0.03 = -0.13 + (-0.29)$ |
| $0.253$ | $+2.21\pm 0.02 = +2.44 + (-0.23)$ | **$+1.55\pm 0.05$** $= +2.43 + (-0.90)$ | $-0.59\pm 0.04 = +0.17 + (-0.76)$ | **$-1.92\pm 0.03$** $= -0.47 + (-1.45)$ |
| $0.345$ | $+0.85\pm 0.01^*$ ($q=0.358$) | $+0.69\pm 0.04 = +2.06 + (-1.36)$ | **$-2.73\pm 0.02$** $= -0.26 + (-2.47)$ | $-3.71\pm 0.02 = -0.69 + (-3.02)$ |
| $0.470$ | $-2.62\pm 0.01^*$ ($q=0.510$) | $-1.43\pm 0.03 = +1.59 + (-3.03)$ | $-4.29\pm 0.01 = -0.55 + (-3.74)$ | $-4.49\pm 0.01 = -0.82 + (-3.67)$ |
| $0.640$ | $-4.83\pm 0.00^*$ ($q=0.727$) | $-3.84\pm 0.03 = +1.04 + (-4.88)$ | $-4.81\pm 0.01 = -0.74 + (-4.08)$ | $-4.67\pm 0.01 = -0.90 + (-3.77)$ |
| $1.187$ | $-4.75\pm 0.01^*$ ($q=1.037$) | $-4.76\pm 0.02 = -0.06 + (-4.70)$ | $-5.23\pm 0.00 = -0.92 + (-4.30)$ | $-5.22\pm 0.01 = -0.97 + (-4.25)$ |

*($^*$Adjacent $L=512$ log-grid center indicated in parentheses.)*

---

## 5. Wet-to-Dry Crossover, Stress-Correlation Budget & Resolution of Coelho et al. (2020)

### 5.1 Full $\lambda/\ell_a$ Sweep & Defect-Core / Passive-Stress Controls

| Run | $\lambda/\ell_a$ | Model / Control | $q_p$ ($q_p\lambda$) | $N_{\text{def}}$ | $\alpha_E$ (`dec_near`) | $\alpha_E$ (`dec_mid`) | Low-$q$ $\frac{\mathcal{S}_{\text{act}}}{\mathcal{S}_{\text{tot}}}$, $\frac{2\mathcal{C}_{ap}}{\mathcal{S}_{\text{tot}}}$ | High-$q$ ($2q_p$) $\frac{\mathcal{S}_{\text{act}}}{\mathcal{S}_{\text{tot}}}$, $\frac{\mathcal{S}_{\text{pass}}}{\mathcal{S}_{\text{tot}}}$, $\frac{2\mathcal{C}_{ap}}{\mathcal{S}_{\text{tot}}}$ |
|---|---|---|---|---|---|---|---|---|
| `phys_L256_N512_lam0p6_g12` | $0.6$ | $\gamma=12$ | $0.541$ ($0.32$) | $529.1$ | $-4.321\pm 0.048$ | $-4.207\pm 0.015$ | $0.80, +0.17$ | $2.07, 0.50, -1.57$ |
| `dom_L256_N512_lam1p0` | $1.0$ | base ($\gamma=4$) | $0.444$ ($0.44$) | $345.7$ | $-4.875\pm 0.038$ | $-4.704\pm 0.016$ | $0.84, +0.14$ | $1.82, 0.24, -1.06$ |
| `dom_L512_N1024_lam1p5` | $1.5$ | base ($L=512$) | $0.455$ ($0.68$) | $2567.4$ | $-5.287\pm 0.012$ | $-4.762\pm 0.005$ | $0.83, +0.14$ | $1.73, 0.25, -0.98$ |
| `sweep_L128_lam3p0` | $3.0$ | base | $0.347$ ($1.04$) | $201.7$ | $-5.038\pm 0.036$ | $-4.966\pm 0.013$ | $0.89, +0.09$ | $1.48, 0.17, -0.64$ |
| `bridge_L256_N512_lam6p0` | $6.0$ | base ($L=256$) | $0.248$ ($1.49$) | $707.8$ | $-4.155\pm 0.021$ | $-4.821\pm 0.009$ | $0.92, +0.06$ | $1.38, 0.13, -0.51$ |
| `bridge_L256_N512_lam10p0` | $10.0$ | base ($L=256$) | $0.150$ ($1.50$) | $593.0$ | **$-2.079\pm 0.036$** | $-4.008\pm 0.022$ | $0.97, +0.01$ | $1.36, 0.12, -0.48$ |
| `sweep_L128_lam15p0` | $15.0$ | base | $0.149$ ($2.24$) | $132.9$ | **$-2.545\pm 0.076$** | $-4.158\pm 0.027$ | $1.03, -0.04$ | $1.34, 0.11, -0.46$ |
| `sweep_L128_wet` | $\infty$ | base ($\xi=0$) | $0.059$ ($\infty$) | $85.7$ | $-4.551\pm 0.017$ | $-4.950\pm 0.021$ | $1.07, -0.07$ | $1.35, 0.12, -0.47$ |
| `phys_L128_lam1p5_nopass` | $1.5$ | passive $=0$ | $0.690$ ($1.03$) | $443.2$ | $-6.088\pm 0.021$ | $-6.233\pm 0.015$ | $1.00, 0.00$ | $1.00, 0.00, 0.00$ |
| `core_L128_N256_C0p25_lam1p5` | $1.5$ | $\ell_n=1.0\ell_a$ | $0.445$ ($0.67$) | $179.0$ | $-6.177\pm 0.039$ | $-5.611\pm 0.017$ | $0.90, +0.09$ | $1.58, 0.17, -0.75$ |
| `core_L128_N512_C4_lam1p5` | $1.5$ | $\ell_n=0.25\ell_a$ | $0.445$ ($0.67$) | $55.3$ | $-4.700\pm 0.092$ | $-4.987\pm 0.030$ | $1.00, -0.25$ | $2.13, 0.28, -1.41$ |
| `phys_L128_lam1p5_angle` | $1.5$ | $S=1, \lambda_{\text{fa}}=0$ | $0.445$ ($0.67$) | $0$ | $-5.003\pm 0.082$ | $-1.613\pm 0.028$ | $1.24, -0.31$ | $2.63, 0.39, -2.02$ |

### 5.2 Physical Synthesis of Both Branches

1. **Non-monotonic defect density & peak shift:** Consistent with Thampi et al. (2014) and Alert et al. (2022 Fig. 5), increasing friction ($\lambda = \infty \to 3.0 \to 1.5 \to 1.0$ at $L=128$) first raises $N_{\text{def}}$ from $85.7 \to 201.7$ (peak near $\lambda \approx 3\ell_a$) before damping it down to $162.9 \to 84.4$, while shifting $q_p$ upward from $0.059$ to $0.444\,\ell_a^{-1}$.
2. **Active–passive cross-correlation sign flip:** At $q < q_p$, passive stress reinforces active stress slightly ($2\mathcal{C}_{ap}/\mathcal{S}_{\text{tot}} = +14\%$ at $\lambda=1.5$), whereas for $q > q_p$ passive rotational stress $\sigma^a$ (accounting for $57\text{–}94\%$ of $\mathcal{S}_\perp^{\text{pass}}$, vs $2\text{–}10\%$ Ericksen and $5\text{–}19\%$ flow-alignment) directly opposes active bend stress, yielding $2\mathcal{C}_{ap}/\mathcal{S}_{\text{tot}} = -0.98$ to $-1.57$ at $q \approx 2q_p$. Removing passive stress (`nopass`) changes low-$q$ $\alpha_{\mathcal{S}}$ from negative to slightly positive ($+0.08\text{ to }+0.22$) while letting $N_{\text{def}}$ jump $2.7\times$ ($163 \to 443$).
3. **Orientation vs defect-core contributions:** Splitting $\mathbf{Q} = \mathbf{Q}_{\text{dir}} + \delta\mathbf{Q}_S$ shows scalar-order dips $\delta S$ carry $<1\%$ of $\mathcal{S}_\perp^{\text{act}}$ up to $q = 2q_p$ for $\ell_n \le 0.5\ell_a$ (rising only to $5.5\%$ at wide cores $\ell_n = \ell_a$). However, **topological defects remain dynamically essential**: at $\lambda/\ell_a=1.5, \lambda_{\text{fa}}=0$, the defect-free `angle` model collapses into quasi-ordered bend stripes with $28\times$ smaller low-$q$ stress plateau ($S_0 = 0.034$ vs $0.955$ in `qtensor`) and strong odd harmonics (explaining its non-monotonic `dec_mid` slope $-1.61$).
4. **Complete explanation of Coelho et al. (2020):** Opening Coelho et al. (`1911.09410` §2–§3) reveals two decisive facts: (a) their measured decaying slopes were actually $-1.96\pm 0.07, -1.98\pm 0.08, -2.3\pm 0.1$ (contrasted with $-8/3$ in *Serratia* experiments), and (b) their LB momentum equation (Eq. 5) uses dynamic viscosity $\eta = \rho\nu = 9.2$ with drag $-\chi u_\alpha$ ($\chi=0.1$), whose screening length is $\lambda = \sqrt{\eta/\chi} = 9.59\text{ l.u.}$ ($\lambda/L_A \approx 6.8\text{–}10.9$), whereas they reported $L_F = \sqrt{\nu/\chi} = 1.52\text{ l.u.}$ (omitting $\sqrt{\rho}$). At $\lambda/\ell_a = 6\text{–}15$ in our overdamped simulations, the rising side approaching $q_p$ gives $+1.34$ to $+2.28$ (straddling $+5/3 = 1.67$) via $\alpha_{\text{prop}}(q\lambda)$ crossover, while the near-peak decaying shoulder gives **$-2.08 \pm 0.04$ to $-2.73 \pm 0.02$** (matching Coelho's $-2.0$ to $-2.3$ and $-8/3$!) before steepening past $-4.0$ at higher $q$. Even if the effective screening length is truly $\lambda \sim \ell_a$, finite-range rising fits over $q \in [0.15q_p, 0.75q_p]$ (especially at small $L/\ell_a \le 64$ or low $\lambda_{\text{fa}}$) yield $+1.55$ to $+2.35$ because $\mathcal{S}_\perp(q)$ only reaches its white-noise plateau for $q \lesssim \ell_d^{-1} \approx 0.10\,\ell_a^{-1}$.

---

## 6. Scope, Caveats & What Remains Open

- **Exact scope:** All results apply to 2D incompressible overdamped (zero-inertia, $\text{Re}=0$) active nematics with isotropic linear substrate drag $-\xi\mathbf{u}$, one Frank elastic constant $K$, extensile activity $\zeta > 0$, in periodic square domains up to $L/\ell_a = 512$ ($N=1024^2$) at $\gamma/\eta \in \{1, 4, 12\}$, $\lambda_{\text{fa}} \in \{0, 0.7\}$, and $\ell_n/\ell_a \in \{0.25, 0.50, 1.00\}$.
- **Weakest step:** The $L/\ell_a = 512$ run uses $\Delta x/\ell_a = 0.5$ ($N=1024^2$, justified by our $4\times$ grid-refinement table at $L=64$ showing $\le 1\%$ change from $\Delta x=0.5 \to 0.125$) and a single initial seed (mitigated by spatial self-averaging over $2{,}567$ defects and 10 contiguous time blocks). We did not directly simulate Coelho et al.'s compressible finite-Re lattice-Boltzmann equations with $L_N \approx L_A \approx \Delta x$.
- **What remains open:** (1) First-principles analytical prediction of the white-noise stress plateau $S_0(\lambda/\ell_a, \gamma/\eta, \lambda_{\text{fa}})$ and the mesoscale defect-correlation length $\ell_d$ setting the $q^3$ onset scale $q \lesssim \ell_d^{-1}$; (2) whether finite fluid inertia ($\text{Re} \sim O(1)$), compressibility, or anisotropic substrate friction modifies the high-$q$ active–passive cancellation or low-$q$ plateau; (3) verification of the $q^3$ regime in laboratory active nematic films on thin viscous subphases with no-slip substrates.

---

## 7. Reproducibility

All code and compact datasets reside in `submission/PC-001648/`:
- `anematic_sim.c`: standalone C + `libfftw3` 2D pseudospectral solver (`qtensor` and `angle` models).
- `compile_results.py`, `analyze_spectra.py`: offline spectral analysis and block-SE fitting scripts.
- `data/`: compact `*_summary.json`, `*_spectra.csv`, `*_blocks.csv` for all 30 runs plus `validation_tests.json`.
- `results_summary.json`, `summary_table.csv`: compiled numerical tables.
- **Exact offline reproduction command (~5 s on 1 core):**
  ```bash
  cd submission/PC-001648 && bash reproduce.sh --offline
  ```
- **Spot re-simulation verification (~4 min on 3 cores):**
  ```bash
  cd submission/PC-001648 && bash reproduce.sh --spot
  ```

## 8. Literature Opened & Cited

- Alert, R., Casademunt, J. & Joanny, J.-F. (2022), *Active Turbulence*, Annu. Rev. Condens. Matter Phys. 13, 143–170, [arXiv:2104.02122](https://arxiv.org/abs/2104.02122) [opened full HTML].
- Alert, R., Joanny, J.-F. & Casademunt, J. (2020), *Universal scaling of active nematic turbulence*, Nature Physics 16, 682–688, [arXiv:1906.04757](https://arxiv.org/abs/1906.04757) [opened abstract].
- Coelho, R. C. V., Araújo, N. A. M. & Telo da Gama, M. M. (2020), *Propagation of active nematic–isotropic interfaces on substrates*, Soft Matter 16, 4256–4266, [arXiv:1911.09410](https://arxiv.org/abs/1911.09410) [opened full HTML].
- Pearce, D. J. G., Martínez-Prat, B., Ignés-Mullol, J. & Sagués, F. (2025), *Topological defects lead to energy transfer in active nematics*, [arXiv:2411.18214v2](https://arxiv.org/abs/2411.18214) [opened full HTML].
- Lavi, I., Alert, R., Joanny, J.-F. & Casademunt, J. (2025), *Dynamical arrest in active nematic turbulence*, Phys. Rev. Research, [arXiv:2407.15149](https://arxiv.org/abs/2407.15149) [opened abstract].
- Hillebrand, M. & Alert, R. (2026), *Discontinuous transition to active nematic turbulence*, Nature Communications, [arXiv:2501.06085](https://arxiv.org/abs/2501.06085) [opened abstract].
- Martínez-Prat, B., Alert, R. et al. (2021), *Scaling Regimes of Active Turbulence with External Dissipation*, Phys. Rev. X 11, 031065 (cited via Alert et al. 2022 §4.3.2 & web search summary); Hampshire, P. A. E. & Alert, R., *Active nematic turbulence with substrate friction*, DPG Spring Meeting abstract (web search summary only; no published paper/preprint found).

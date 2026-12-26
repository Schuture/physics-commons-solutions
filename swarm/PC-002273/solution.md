# PC-002273: Primordial Black Hole Production in Strongly Supercooled First-Order Phase Transitions

## Executive Summary & Strictly Scoped Claim

We construct and independently validate a three-stage numerical pipeline for primordial black hole (PBH) formation from delayed false-vacuum domains (FVDs) in strongly supercooled first-order phase transitions (FOPTs):
1. **Stage 1 (`fvd_mc.cpp`)**: 3D Poisson–Boolean multi-bubble FVD Monte Carlo in an expanding FLRW (vacuum + radiation) background with exact bubble overlap, a bounded-variance stratified Palm importance sampler using a **1-Lipschitz adaptive octree** for exact continuous core volume $V_{\rm core}(C, R_0)$ and inscribed radius $R_{\rm in}$, gyration-tensor semi-axes $(a \ge b \ge c)$, neighbor-bubble counts $N_{\rm nbr}$, and exact shrinking-4-volume internal-nucleation survival probabilities $P_{\rm surv}$.
2. **Stage 2 (`gr_fvd.cpp`)**: 1D spherically symmetric GR + quartic scalar field (`arXiv:2601.21878v2` Eq. 9) + ideal radiation fluid ($w=1/3$) solver (4th-order finite differences, RK4, 6th-order Kreiss–Oliger dissipation, factor-2 Berger–Oliger AMR), extended with (i) explicit **covariant scalar-to-radiation energy–momentum transfer** $Q_\nu = -\Gamma_\phi (u^\alpha\partial_\alpha\phi)\partial_\nu\phi$, (ii) **$1+\log$ Bona–Massó slicing** gauge cross-checks against geodesic slicing, and (iii) Hamiltonian+momentum constraint-solved supercooled initial data (`init_mode=1`).
3. **Stage 3 (`compute_fpbh.py`)**: Convolution of the 3D multi-bubble ensemble with the filtered 1D spherical-GR collapse map and exact $P_{\rm surv}$ curves to bracket the post-formation PBH mass function $d\beta_{\rm ref}/d\ln M$ (evaluated at a common radiation-dominated reference epoch $t_{\rm ref}=10\,t_s$ prior to appreciable accretion) and redshifted present-day $f_{\rm PBH}(M)$ across $(\beta/H_V, \alpha_p, \alpha_{\rm sc}, \phi_T, \lambda, \Gamma_\phi/H_i, v_w, I_s)$.

**Headline results (strictly scoped to the voxel-resolved regime $\beta/H_V \ge 2.5$, where `frac_lt10vox = 0.0%`, `frac_ca0 = 0.0%`, and `sum_nV/F_exact <= 0.94`; $\beta/H_V \in \{1.5, 2.0\}$ are segregated as voxel-limited diagnostics in Section 3.5):**
- **GR reproduction, convergence & gauge invariance:** At `2601.21878v2` baseline ($\lambda=20, \phi_T=0.1$), Type B collapse occurs at $t_H/t_V \in [1.121, 1.294]$ ($\delta_{\rm pt}\in[0.926,1.265]$) and Type A at $[0.409, 0.501]$ ($\delta_{\rm pt}\in[0.303,0.427]$), matching `2601.21878v2` ($\sim 1.1\text{–}1.6$ Type B, $\sim 0.35\text{–}0.7$ Type A) and `2501.11040` ($1.25$). The Hamiltonian constraint converges at order **4.35–4.48** over $N=2500\text{–}10000$ ($2M_{\rm MS}/R_{\rm AH}=1.0000001$). Switching from geodesic ($A=1$) to $1+\log$ slicing ($n_{\rm BM}=1.0$, $A_{\max}=3.07\text{–}4.05$ at $t_{\rm AH}$) shifts $t_{\rm AH}$ by $-25.8\%$ to $-32.7\%$ while preserving $M_{\rm AH}$ to **$\sim 0.6\text{–}1.5\%$** (allowing for discrete diagnostic-interval sampling of $t_{\rm AH}$; Section 2.3).
- **Covariant $\Gamma_\phi$ friction induces a Type A $\to$ Type B flip:** At `2601.21878v2` near-threshold $V_F=10^{-5}$ ($t_H/t_V=0.915$), increasing $\Gamma_\phi/H_i$ from $0$ to $0.50$ converts a **Type A** collapse ($M_{\rm AH}/M_H=0.491$) into a **Type B** collapse ($1.002$ at $\Gamma_\phi=0.10$, **$1.670$** at $0.50$ — a **3.4× mass boost**). In the supercooled $\alpha_{\rm sc}=10, \phi_T=0.05, \lambda=4$ scan, $M_{\rm AH}/M_H$ peaks weakly near $\Gamma_\phi/H_i\approx 5\text{–}10$ before falling in the overdamped limit ($\Gamma_\phi/H_i=30$).
- **Two-sided bracket on PBH abundance from multi-bubble non-sphericity ($\beta/H_V \in [2.5, 5.0]$, $\alpha_p=100, I_s=4.6$):** 3D Poisson–Boolean voids remain percolated until $I_s \gtrsim 3.5$ ($F\le 0.03$; main slicing $I_s=4.6, F=0.0101$). In the resolved $\beta/H_V\ge 2.5$ runs, **93–100% of $\beta_s$ originates in Stratum 0** (`mw_stratum = 0.000–0.065`) from strongly elongated cavities with **mass-weighted $\langle R_{\rm eq}/R_{\rm in}\rangle = 2.30\text{–}3.25$** (volumes $12\text{–}34\times$ the inscribed sphere) and **mass-weighted $\langle c/a\rangle = 0.298\text{–}0.375$** (cf. unweighted stratum means $\langle c/a\rangle\approx 0.28\text{–}0.59$ rising with $R_{\rm in}$). Applying 1D spherical GR thresholds to these multi-bubble cavities therefore yields a **wide physical bracket** spanning orders of magnitude — not a single point prediction:
  1. **Conservative lower bound (`R_in` collapse criterion — requiring the inscribed sphere to exceed threshold):** $\log_{10}\beta_s = -36.87$ ($\beta/H_V=2.5$), $-47.25$ ($3.0$), $-91.61$ ($4.0$), $<-900$ ($5.0$) — sitting only **`+1.1` to `+5.9` dex above** exact FLRW spherical exclusion at the same epoch (`Hashino I_s`: $-37.92, -53.14, -93.62, -150.40$).
  2. **Optimistic upper bound (`R_eq` collapse criterion + $P_{\rm surv}$ — assigning spherical GR to the volume-equivalent radius of elongated cavities):** $\log_{10}\beta_s = -4.52$ ($2.5$), $-5.19$ ($3.0$), $-6.42$ ($4.0$), $-8.93$ ($5.0$; `R_pad=8, M_loc=51, n=2400`). While formally **33–141 dex above `Hashino(I_s)`**, this strictly **upper-bounds** true 3D collapse because narrow walls in elongated cavities collide well before the spherical-GR horizon time ($\delta\chi(\Delta t_{\rm AH}\sim 0.8)\approx 0.25 > R_{\rm in,com}\approx 0.10$ at $\beta/H_V=3.0$) and Stratum 0 cuts off cavities with $R_{\rm in} < R_{\rm in,lo}$.
  3. **Intermediate non-sphericity filter ($c/a \ge 0.5$, well-populated):** cuts the `R_eq` upper bound by **$-0.76$ to $-1.92$ dex** (`-5.40, -6.05, -8.34, -9.69`). (The stricter $c/a \ge 0.7$ filter cuts by $-3.95$ to $-11.66$ dex, `-16.17, -13.10, -16.50, -12.88`, but shows non-monotonic rare-tail sampling scatter and is reported strictly as a diagnostic.)
  4. **Additional physical suppressions:** Internal-nucleation survival $P_{\rm surv}$ reduces the `R_eq` upper bound by **$-2.43$ to $-6.17$ dex**. Sub-luminal wall velocity $v_w: 1.0 \to 0.9 \to 0.7$ at $\beta/H_V=3.0$ reduces $\log_{10}\beta_s$ from $-5.19$ to $-5.92$ to $-9.71$ (**$-4.52$ dex**, `n_samp=2400, ESS_b=12.95`). Across $I_s\in\{3.5, 4.6, 5.5\}$ at $\beta/H_V=3.0, \alpha_p=100$ (all `0.0%` `<10`-voxel), `Hashino(I_s)` falls by **22.8 dex** (`-40.6` to `-63.4`), whereas `R_eq` moves by **$-1.16$ dex** (`-4.54` to `-5.70`) and `R_in` stays **`+5.6` to `+17.1` dex** above `Hashino(I_s)`.

**Verdict scope (`partial`):** This work isolates and quantifies the exact 3D multi-bubble geometry, survival integral, $\Gamma_\phi$ energy transfer, and gauge invariance, demonstrating that the dominant uncertainty reconciling `2501.11040` / `2601.21878v2` and `2503.01962v2` is **3D non-spherical cavity collapse (`R_eq` vs `R_in`, a 32–85+ dex gap)**. Full 3D numerical-relativity collapse of elongated multi-bubble FVDs, finite-temperature $V(\phi, T)$, delayed-reheating early matter domination (cf. `2605.11332v3`, `2606.09482v1`), PBH spin from non-spherical FVDs (cf. `2606.01580v2`), non-ideal plasma friction, and non-exponential $\Gamma(t)$ remain open (Section 5).

---

## 1. Mathematical Formulation & Pipeline Architecture

### 1.1 Stage 1: 3D Poisson–Boolean Multi-Bubble FVD Monte Carlo (`fvd_mc.cpp`)

In units $H_V \equiv \sqrt{8\pi G \rho_V/3} = 1$, percolation time $t_p = 0$, $a(t_p) = 1$, the FLRW vacuum + radiation background obeys (RK4 over $t\in[t_{\min}, t_{\max}]$, $n_t=2400$; $t_{\min}=-18$ for $\beta/H_V\le 3.5$, $-10$ otherwise):
$$\frac{da}{dt} = a H(a), \qquad H(a) = \sqrt{1 + \frac{1}{\alpha_p a^4}}, \qquad \frac{d\chi}{dt} = \frac{v_w}{a},$$
where $\alpha_p \equiv \rho_V/\rho_r(t_p)$ ($\alpha_p=10^6$ recovers pure de Sitter). With exponential nucleation rate $\Gamma(t)=\Gamma_0 e^{\beta t}$ normalized so $I(t_p)=I_p=0.34$,
$$I(t) = \frac{4\pi}{3}\int_{t_{\min}}^{t} \Gamma(t_n) a(t_n)^3 \big[\chi(t)-\chi(t_n)\big]^3\,dt_n, \qquad F_{\rm exact}(t) = e^{-I(t)}.$$
For pure de Sitter and $v_w=1$, $I(t) = 8\pi\Gamma(t)/[\beta(\beta+1)(\beta+2)(\beta+3)]$, checked in every `box` validation header.

Islands are extracted at post-percolation slicing time $t_s$ defined by $I(t_s) = I_s$ (baseline $I_s = 4.6 \Rightarrow F \approx 0.0101 < F_c \approx 0.03$; sensitivity checked at $I_s = 3.5, 5.5$). The exact exclusion exponent for a comoving ball of radius $R$ staying in the false vacuum at $t_s$ is
$$I_{\rm excl}(R, t_s) = \frac{4\pi}{3}\int_{t_{\min}}^{t_s} \Gamma(t_n) a(t_n)^3 \big[R + \chi(t_s)-\chi(t_n)\big]^3\,dt_n.$$

**Bounded-variance stratified Palm estimator (`mode=is`):** For each inscribed-radius stratum $[R_{\min}, R_{\max})$, bisection sets $R_0\in[0,R_{\min})$ such that $I_{\rm excl}(R_{\min},t_s)-I_{\rm excl}(R_0,t_s)=1.5$ (or $R_0=0$ if $I_{\rm excl}(R_{\min})\le 1.5$). Conditioning on $B(0,R_0)\subset \mathrm{FV}(t_s)$ leaves bubbles outside $B(0,R_0)$ strictly unconditioned in $R_0+r_b(t_n) < s \le \sqrt{3}R_{\rm box}+r_b(t_n)$. For each isolated connected FV component $C$ containing the origin (odd `M_loc` puts $(0,0,0)$ at the exact center of voxel `(M_loc/2)^3`; AABB-extended `near_b` captures diagonal grazers), the unbiased Palm estimator for comoving island density is
$$\hat{n}([R_{\min}, R_{\max})) = e^{-I_{\rm excl}(R_0, t_s)} \frac{1}{n_{\rm samp}} \sum_{i=1}^{n_{\rm samp}} \frac{\mathbf{1}_{\text{isol}}(C_i)\,\mathbf{1}_{R_{\min}\le R_{\rm in}(C_i)<R_{\max}}}{V_{\rm core}(C_i, R_0)},$$
where $V_{\rm core}(C,R_0)=\mathrm{vol}(\{x\in C: d(x)\ge R_0\})$ and $d(x)=\min_k(\|x-b_k\|-r_k)$.

**1-Lipschitz adaptive octree:** Because $|d(x)-d(y)|\le \|x-y\|$, a cube of center $c$, side $h$, and half-diagonal $h_d=\frac{\sqrt{3}}{2}h$ lies wholly inside $C_{\rm core}(R_0)$ if $d(c)-h_d\ge R_0$, wholly outside if $d(c)+h_d<R_0$, and is subdivided otherwise down to $h_{\min}=\max(\Delta x/256,\min(\Delta x/4,(R_{\min}-R_0)/3.5))$. An exact triangle-inequality per-voxel shortlist ($d_{b_k}(c)\le d_c+2h_{d,0}$) accelerates evaluations $\sim 30\times$ with zero approximation. The same branch-and-bound octree finds the continuous maximum $R_{\rm in}(C)=\max_{x\in C} d(x)$. (An earlier uniform `NSUB=3` sub-voxel quadrature pinned small cores to one sub-voxel, biasing `beta_H=3` Strata 1–2 low by $3.1\times\text{–}8.2\times$; the adaptive octree removed that quantization floor and reduced `f_oob` from $0.49$ to $0.08$.)

**Geometry & shrinking-4-volume survival:** For each isolated cavity we measure $R_{\rm eq}=(3V/4\pi)^{1/3}$, horizon-normalized $H_s a_s R_{\rm eq}$ and $H_s a_s R_{\rm in}$, gyration-tensor semi-axes $(a,b,c)=\sqrt{5(\lambda_1,\lambda_2,\lambda_3)}$ ($b/a, c/a$), distinct boundary bubble count $N_{\rm nbr}$, and exact internal-nucleation survival integral from the voxel wall-distance histogram $\{d_i\}$:
$$I_{\rm int}(C;\Delta t) = (\Delta x)^3 \sum_{i\in C}\int_{t_s}^{\min(t_s+\Delta t,\,t_{\rm hit}(d_i))} \Gamma(t)\,a(t)^3\,dt, \qquad P_{\rm surv}(\Delta t) = e^{-I_{\rm int}(C;\Delta t)},$$
dumped at $\Delta t \in \{0.2, 0.4, 0.6, 1.0, 1.5\}\,H_V^{-1}$ (up to `max_dump` per stratum: `500` default, `2400` for `b5.0`, `b3.0_vw0.7`, `b3.0_a1`, and `800` for `b3.0_Is{3.5,5.5}`) plus exact $\Delta t_H=\max(0,\frac{1}{2}[(H_s R_{\rm eq,p})^2-1]/H_s)$ and $\Delta t_{2H}=\max(0.1,\frac{1}{2}(H_s R_{\rm eq,p})^2/H_s)$.

### 1.2 Stage 2: 1D Spherical GR + Quartic Scalar + Radiation + $\Gamma_\phi$ (`gr_fvd.cpp`)

We evolve the 10-variable Misner–Sharp / 3+1 spherical system $(R,U,\rho,v,B,\Gamma,K,\phi,\Pi,A)$ for metric $ds^2=-A(t,r)^2dt^2+B(t,r)^2dr^2+R(t,r)^2d\Omega^2$ in signature $(-,+,+,+)$, units $G=c=H_i=1$, $t_i=\frac{1}{2}$, $a_i=1$, $\rho_b(t_i)=3/(8\pi)$, with quartic scalar potential (`arXiv:2601.21878v2` Eq. 9, $V_T=0$):
$$V(\phi) = V_F\left[1 + \lambda x^2 - (2\lambda+4)x^3 + (\lambda+3)x^4\right], \qquad x \equiv \frac{\phi}{\phi_T}.$$
With orthonormal fluid+scalar stress components ($w=1/3$, $\phi_r\equiv\partial_r\phi/B$, $a_r\equiv\partial_r A/(AB)$),
$$E_{\rm fl} = \frac{1+wv^2}{1-v^2}\rho, \quad P_{r,\rm fl} = \frac{w+v^2}{1-v^2}\rho, \quad P_{t,\rm fl} = w\rho, \quad S_{r,\rm fl} = \frac{1+w}{1-v^2}\rho v,$$
$$E_{\rm sc} = \tfrac{1}{2}\Pi^2 + \tfrac{1}{2}\phi_r^2 + V, \quad P_{r,\rm sc} = \tfrac{1}{2}\Pi^2 + \tfrac{1}{2}\phi_r^2 - V, \quad P_{t,\rm sc} = \tfrac{1}{2}\Pi^2 - \tfrac{1}{2}\phi_r^2 - V, \quad S_{r,\rm sc} = -\Pi\phi_r,$$
and covariant scalar-to-radiation energy–momentum transfer $Q_\nu \equiv -\Gamma_\phi(u^\alpha\partial_\alpha\phi)\partial_\nu\phi$. In signature $(-,+,+,+)$ where $\Box\phi - V'(\phi) = -\ddot\phi + K\dot\phi + \nabla_B^2\phi - V'(\phi) = +\Gamma_\phi(u\cdot\partial\phi)$, the exact balance equations are
$$\nabla^\mu T^{\rm (sc)}_{\mu\nu} = +\Gamma_\phi(u^\alpha\partial_\alpha\phi)\partial_\nu\phi = -Q_\nu, \qquad \nabla^\mu T^{\rm (fl)}_{\mu\nu} = -\Gamma_\phi(u^\alpha\partial_\alpha\phi)\partial_\nu\phi = +Q_\nu,$$
so for $\Gamma_\phi>0$, energy flows **from scalar to radiation** ($+q_E = -Q_0 = +\Gamma_\phi(u\cdot\partial\phi)\Pi > 0$ in the fluid rest frame):
$$u^\alpha\partial_\alpha\phi = \gamma_v(\Pi + v\phi_r), \qquad q_E = \Gamma_\phi(u\cdot\partial\phi)\Pi, \qquad q_r = -\Gamma_\phi(u\cdot\partial\phi)\phi_r.$$
The evolved metric, scalar, and slicing equations match `2601.21878v2` Eqs. (18a–18i) identically at $A=1, \Gamma_\phi=0$:
$$\dot R = AU, \qquad \dot U = -A\!\left(\frac{1+U^2-\Gamma^2}{2R} + 4\pi R P_{r,\rm tot}\right) + \Gamma\frac{A'}{B}, \qquad \dot B = -AB\!\left(K+\frac{2U}{R}\right),$$
$$\dot\Gamma = 4\pi A R S_{r,\rm tot} + U\frac{A'}{B}, \qquad \dot K = -\nabla_B^2 A + A\!\left[\left(K+\frac{2U}{R}\right)^2 + \frac{2U^2}{R^2} + 4\pi(E_{\rm tot}+P_{r,\rm tot}+2P_{t,\rm tot})\right],$$
$$\dot\phi = A\Pi, \qquad \dot\Pi = A\!\left[K\Pi + \nabla_B^2\phi + a_r\phi_r - V'(\phi) - \Gamma_\phi(u\cdot\partial\phi)\right], \qquad \dot A = \begin{cases}0 & \text{geodesic (`slicing=0`)},\\ -n_{\rm BM}A(K-K_b) & \text{$1+\log$ (`slicing=1`)},\end{cases}$$
with $\nabla_B^2 f = B^{-2}[f''+(2R'/R-B'/B)f']$. Fluid $(\dot\rho,\dot v)$ uses the exact $2\times 2$ Jacobian solve of $(q_E-2S_{r,\rm fl}a_r,\; q_r-(E_{\rm fl}+P_{r,\rm fl})a_r)$ in $(E_{\rm fl}, S_{r,\rm fl})$, independently verified symbolically to zero residual (`div_sc = div_fl = 0`).

- **Initial data:** `init_mode=0` reproduces `2601.21878v2` Eq. (23) ($\rho=\rho_b-\frac{1}{2}\phi'^2-V$, floored at $10^{-18}$, $\Gamma=1, K=-3$). For arbitrary $\alpha_{\rm sc}\equiv V_F/(\rho_b-V_F)$, `init_mode=1` keeps $\rho>0$ everywhere via $\rho=\rho_{\rm pre}+(\rho_b-\rho_{\rm pre})\frac{1}{2}[1+\tanh((r-r_i)/l_w)]$ ($\rho_{\rm pre}=\rho_b/(1+\alpha_{\rm sc})$), solves the Hamiltonian constraint $d(\Gamma^2)/dr=(1+3r^2-\Gamma^2)/r - 8\pi r\Gamma E_{\rm tot}(r)$ by RK4 from $\Gamma(0)=1$, and sets $K=-2-1/\Gamma$.
- **Numerics & diagnostics:** Cell-centered parity grid at $r=0$, FLRW RD outer BC at $r_{\max}$, 4th-order FD, RK4, 6th-order KO dissipation ($\epsilon_{\rm KO}=0.01$), factor-2 subcycled Berger–Oliger AMR refining on $|\partial_r\phi|>0.05\max|\partial_r\phi|$ (16-cell buffer, cubic prolongation). Misner–Sharp mass $M=\frac{1}{2}R(1+U^2-\Gamma^2)$, null expansions $\Theta^\pm=(\sqrt{2}/R)(U\pm\Gamma)$, Hamiltonian residual $\mathcal{H}\equiv M'-4\pi R^2 B(\Gamma E_{\rm tot}+US_{r,\rm tot})$, `2601.21878v2` Eq. (51b) norm $\|\mathcal{H}\|_2\equiv N^{-1}\sqrt{\sum_i |\mathcal{H}_i|^2}$ and relative norm $\|\mathcal{H}\|_2/\|M'\|_2$. Apparent horizon (AH) is detected at the outermost first crossing $\Theta^+\le 0$ and classified strictly at first $t_{\rm AH}$ as **Type B** if $\Gamma_{\rm AH}\le 0.05$ or a throat ($\Gamma\le 0$) exists at $r_{\rm throat}\le r_{\rm AH}+2\Delta r$ or $|\Theta^-_{\rm AH}|<0.05\,\text{scale}$, **Type A** otherwise, or **Dispersal**.

### 1.3 Stage 3: PBH Mass Function, Redshifting & Literature Proxies (`compute_fpbh.py`)

Using unbiased stratum densities $n_{\rm st}$, conditional island ensembles (`mc_islands_*.csv`), and the filtered GR collapse map ($R_p \mapsto \{\text{outcome}, M_{\rm PBH}/M_{H,s}=2M_{\rm AH}, \Delta t_{\rm AH}\}$; rejecting rows with $2M_{\rm AH}/R_{\rm AH}\notin[0.95,1.05]$ or $\|\mathcal{H}\|_2/\|M'\|_2>0.6$):
$$\beta_s = \frac{4\pi}{3(a_s H_s)^3}\sum_{\rm st} n_{\rm st} \sum_{i\in{\rm st}} \frac{w_i}{\sum_j w_j}\, P_{\rm surv}(C_i;\Delta t_{{\rm AH},i})\,\frac{M_{{\rm PBH},i}}{M_{H,s}}\,\mathbf{1}_{\rm filter}(C_i).$$
We also track the effective sample size of the $\beta_s$ sum itself ($\mathrm{ESS}_\beta \equiv (\sum_i W_i)^2 / \sum_i W_i^2$), the top-1 island share `top1_frac`, mass-weighted $\langle\mathrm{stratum}\rangle$, $\langle R_{\rm eq}/R_{\rm in}\rangle$, $\langle c/a\rangle$, the `<10`-voxel share `frac_lt10vox`, the zero-thickness share `frac_ca0`, and the global volume-budget check $\sum_{\rm st} n_{\rm st}\langle V_{\rm com}\rangle / F_{\rm exact}$. Common post-formation reference epoch $t_{\rm ref}=10\,t_s$ in radiation domination yields $\beta_{\rm ref}=\sqrt{10}\,\beta_s$ ($\log_{10}\beta_{\rm ref}=\log_{10}\beta_s+0.500$).

Assuming entropy conservation ($g_{*,\rho}=g_{*,s}=106.75$, $\Omega_{\rm DM}h^2=0.1200$, $s_0=2891.2\text{ cm}^{-3}$, $\rho_{c,0}/h^2=1.05375\times 10^{-5}\text{ GeV cm}^{-3}$, consistent with `arXiv:2601.06024v2` conventions):
$$f_{\rm PBH} = \beta_s\,\frac{T_{\rm reh}}{\beta_{\rm eq}}, \qquad \beta_{\rm eq} = \frac{4}{3}\frac{\Omega_{\rm DM}h^2(\rho_{c,0}/h^2)}{s_0} = 5.8315\times 10^{-10}\text{ GeV},$$
giving $\log_{10}(f_{\rm PBH}/\beta_s)=+15.2342$ at $T_{\rm reh}=10^6\text{ GeV}$ ($M_H=9.4571\times10^{19}\text{ g}=4.7560\times10^{-14}\,M_\odot$, asteroid-mass window) and $+11.2342$ at $T_{\rm reh}=100\text{ GeV}$ ($M_H=9.4571\times10^{27}\text{ g}=4.7560\times10^{-6}\,M_\odot$; i.e., $1.715\times10^{11}\,\beta_s$ vs Hashino `2501.11040` Eq. 29's $1.49\times10^{11}(0.25/\Omega_{\rm DM})P$, a ~15% normalization difference; `2503.01962v2` Eq. 21 quotes $3\times10^{-10}\text{ GeV}$ and Eq. 23 quotes $M_k=4.8\times10^{-2}M_\odot(106.75/g_*)^{1/2}(\text{GeV}/T_k)^2$).

**Literature comparison formulas (with explicit caveats):**
1. **Hashino et al. (`2501.11040`):** Thin-wall Type B criterion $t_H/t_V=1.25 \Rightarrow R_{c,pH}=\sqrt{1.25}\,[(1+\alpha_p)/\alpha_p]^{1/4}$, evaluated via exact FLRW past-light-cone spherical exclusion $\beta_{\rm Hash}(I)=\frac{4\pi}{3}(1.25)\exp[-I_{\rm excl}(R_c, t(I))]$ at both $I_p=0.34$ and $I_s=4.6$. *Caveat:* `2501.11040` Eq. (28) integrates a fixed comoving ball $R_{\rm com}^3$ up to $t_V$ rather than the past-light-cone factor $(R+\Delta\chi)^3$.
2. **FGJ-inspired heuristic proxy (`2503.01962v2` Eqs. 18, 25):** Translating $\delta_c^{(C)}\in[0.40,0.67] \iff \delta_c^{(F)}\simeq 10\,\delta_c^{(C)}\in[4.0,6.7]$ into a vacuum-patch delay $\Delta t_d=\frac{1}{4H_V}\ln(1+\delta_c^{(F)})$ past percolation ($I_{\rm FGJ}=0.34\,e^{\beta\Delta t_d}$) yields $\beta_{\rm FGJ}^{\rm heur}=\exp[-I_{\rm excl}^{\rm dS}(H_V^{-1}; I_{\rm FGJ})]$. *Caveat:* This is a **heuristic translation**, NOT a verbatim formula in `2503.01962v2`; indeed, at $\beta/H_V=2.0$ it gives $[-4.10, -3.30]$ ($f_{\rm PBH}\gg 1$), whereas `2503.01962v2` concludes that even $\beta/H_V\simeq 2$ produces no observable PBHs from its negative-skewness curvature-perturbation PDF.

---

## 2. Verification & Convergence

![GR convergence, AMR/slicing invariance, and Gamma_phi Type A to B flip](figures/fig1_gr_convergence_and_gphi.png)

### 2.1 Stage 2 Fixed-Grid 4th-Order Convergence (`gr_conv.csv`)

Benchmark `2601.21878v2` Type B case ($V_F=5\times10^{-5}, \phi_T=0.1, \lambda=20, r_i=10, r_{\max}=50, l_w=1$, geodesic slicing, $\Gamma_\phi=0$):

| $N$ | Outcome | $t_{\rm AH}$ | $M_{\rm AH}$ | $2M_{\rm AH}/R_{\rm AH}$ | $\|\mathcal{H}\|_2$ ($t_{\rm end}$) | Conv. Order | $\|\mathcal{H}\|_2/\|M'\|_2$ |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 2500 | TypeB | 82.65 | 60.2775 | 1.0000018 | $9.195\times 10^{-3}$ | — | $2.502\times 10^{-3}$ |
| 3500 | TypeB | 82.60 | 60.2207 | 1.0000004 | $2.129\times 10^{-3}$ | **4.35** | $6.863\times 10^{-4}$ |
| 5000 | TypeB | 82.60 | 60.2564 | 1.0000000 | $4.399\times 10^{-4}$ | **4.42** | $1.695\times 10^{-4}$ |
| 7000 | TypeB | 82.60 | 60.2560 | 1.0000001 | $9.789\times 10^{-5}$ | **4.47** | $4.463\times 10^{-5}$ |
| 10000 | TypeB | 82.60 | 60.2566 | 1.0000001 | $1.977\times 10^{-5}$ | **4.48** | $1.077\times 10^{-5}$ |

*Note on $t_{\rm AH}$ vs `2601.21878v2`:* Our outermost first $\Theta^+=0$ surface appears at $t_{\rm AH}=82.60$ ($U_{\rm AH}=+0.862, \Gamma_{\rm AH}=-0.862$, throat formed at $t_{\rm throat}=41.10$), whereas `2601.21878v2` quotes $t=162.125$ for the later bifurcating surface $\Theta^+=\Theta^-=0$. Type B vs A depends on throat formation prior to/at $\Theta^+=0$, matching `2601.21878v2`'s threshold brackets.

### 2.2 Stage 2 Berger–Oliger AMR Convergence (`N_base=500, alpha_sc=10, r_i=1.2`)

| Case | `max_ref` | Outcome | $t_{\rm AH}$ | $M_{\rm AH}$ | $M_{\rm AH}/M_H$ | $\|\mathcal{H}\|_2/\|M'\|_2$ | Wall (s) |
|:---|---:|:---|---:|---:|---:|---:|---:|
| $\phi_T=0.05,\lambda=4$ | 1 | TypeA | 3.895 | 1.0549 | 1.4652 | $2.458\times 10^{0}$ | 0.10 |
| $\phi_T=0.05,\lambda=4$ | 2 | TypeB | 2.999 | 1.0456 | 1.4523 | $9.021\times 10^{-1}$ | 0.10 |
| $\phi_T=0.05,\lambda=4$ | 4 | TypeB | 2.453 | 1.0430 | 1.4486 | $2.712\times 10^{-1}$ | 0.14 |
| $\phi_T=0.05,\lambda=4$ | 8 | TypeB | 2.124 | 1.0401 | 1.4446 | $1.960\times 10^{-1}$ | 0.24 |
| $\phi_T=0.05,\lambda=4$ | 16 | TypeB | 2.040 | 1.0235 | 1.4215 | $1.505\times 10^{-1}$ | 0.54 |
| $\phi_T=0.05,\lambda=4$ | 32 | TypeB | 2.075 | 1.0187 | 1.4149 | $1.353\times 10^{-1}$ | 1.54 |
| $\phi_T=0.10,\lambda=20$ | 1 | TypeB | 2.341 | 1.2883 | 1.7893 | $6.744\times 10^{-1}$ | 0.05 |
| $\phi_T=0.10,\lambda=20$ | 4 | TypeB | 1.844 | 1.2822 | 1.7809 | $1.607\times 10^{-1}$ | 0.10 |
| $\phi_T=0.10,\lambda=20$ | 8 | TypeB | 1.844 | 1.2824 | 1.7811 | $1.591\times 10^{-1}$ | 0.19 |
| $\phi_T=0.10,\lambda=20$ | 16 | TypeB | 1.844 | 1.2823 | 1.7810 | $1.587\times 10^{-1}$ | 0.47 |
| $\phi_T=0.10,\lambda=20$ | 32 | TypeB | 1.844 | 1.2824 | 1.7811 | $1.586\times 10^{-1}$ | 1.35 |

Production supercooled scans use `N=2000, max_ref=4` (one factor-2 level finer than `N_base=500, max_ref=8`). Between `16x` and `32x`, $M_{\rm AH}$ shifts by $-0.468\%$ ($\phi_T=0.05$) and $+0.006\%$ ($\phi_T=0.10$); `amr_p10_r32` agrees with uniform $N=2500$ (`sl_sc_g0`, $1.2846$) to $-0.173\%$.

### 2.3 Slicing / Gauge Invariance & Initial-Data Cross-Check (`gr_conv.csv`)

| Test | Tag | Slicing | $A_{\max}$ | $t_{\rm AH}$ | $M_{\rm AH}$ | $\Delta M_{\rm AH}$ vs ref | $\|\mathcal{H}\|_2/\|M'\|_2$ |
|:---|:---|:---|---:|---:|---:|---:|---:|
| `2601.21878v2` $V_F=5\times10^{-5}$ ($N=3500$) | `sl_2601_g0` | geodesic | 1.00 | 82.600 | 60.2207 | ref | $6.863\times 10^{-4}$ |
| `2601.21878v2` $V_F=5\times10^{-5}$ ($N=3500$) | `sl_2601_s05` | $1+\log, n=0.5$ | 2.08 | 63.600 | 60.4058 | $+0.31\%$ | $9.505\times 10^{-4}$ |
| `2601.21878v2` $V_F=5\times10^{-5}$ ($N=3500$) | `sl_2601_s10` | $1+\log, n=1.0$ | 3.07 | 55.600 | 60.5774 | $+0.59\%$ | $6.775\times 10^{-4}$ |
| SC $\alpha=10,\phi_T=0.1,\lambda=20$ ($N=2500$) | `sl_sc_g0` | geodesic | 1.00 | 1.844 | 1.2846 | ref | $7.939\times 10^{-3}$ |
| SC $\alpha=10,\phi_T=0.1,\lambda=20$ ($N=2500$) | `sl_sc_s05` | $1+\log, n=0.5$ | 2.33 | 1.529 | 1.2919 | $+0.57\%$ | $1.924\times 10^{-2}$ |
| SC $\alpha=10,\phi_T=0.1,\lambda=20$ ($N=2500$) | `sl_sc_s10` | $1+\log, n=1.0$ | 4.05 | 1.368 | 1.2847 | $+0.01\%$* | $5.489\times 10^{-2}$ |

*Note on slicing precision:* Independent recompilation at default `cfl=0.45` yields `1.2771` (geodesic) vs `1.2966` ($1+\log, n=1.0$), a **$+1.53\%$** difference caused by discrete `diag_every` sampling of $t_{\rm AH}$. We therefore state slicing invariance conservatively as **`~0.6–1.5%`** in $M_{\rm AH}$ despite $-25.8\%$ to $-32.7\%$ shifts in $t_{\rm AH}$. Note also that our $1+\log$ driver $\dot A=-n_{\rm BM}A(K-K_b)$ grows $A_{\max}$ rapidly **post-AH** (reaching $A_{\max}=7.38$, $\|\mathcal{H}\|_2/\|M'\|_2=3.14$ at $t_{\rm AH}+0.5$ when tested at $l_w=0.12$), so it is used strictly as an AH-time gauge cross-check rather than a late-time black-hole-interior slicing.

`init_mode=0` vs `init_mode=1` at $\alpha_{\rm sc}=1, \phi_T=0.02, \lambda=4$ ($N=2500$): $r_i=0.7$: $M_{\rm AH}=0.0977$ vs $0.0973$ ($-0.44\%$), $t_{\rm AH}=1.508$ vs $1.508$ ($0.00\%$); $r_i=1.0$: $0.2710$ vs $0.2781$ ($+2.62\%$), $t_{\rm AH}=2.404$ vs $2.398$ ($-0.23\%$); $r_i=1.3$: $0.7956$ vs $0.7963$ ($+0.10\%$), $t_{\rm AH}=4.137$ vs $4.095$ ($-1.02\%$).

### 2.4 Stage 1 Box Validation, Brute-Force Cross-Checks & Octree Convergence

![Octree Palm MC convergence and multi-bubble cavity geometry](figures/fig2_mc_geometry_and_conv.png)

**Periodic unconditioned box vs octree Palm IS (`mc_box_val.csv`, $\alpha_p=10^6, I_s=4.6$):**

| $\beta/H_V$ | Quantity | Box (`mode=box`) | Analytic / Octree IS (`mode=is`) | Tension ($z$) |
|---:|:---|---:|---:|---:|
| 5.0 | $F(t_s)$ (`L=6, M=120, n=16`) | $0.01005 \pm 0.00081$ | $0.01006$ (exact) | **$-0.01\sigma$** |
| 5.0 | $n([0.05,0.15))$ | $0.1707 \pm 0.0101$ | $0.2900 \pm 0.0199$ | *(box drops $n_v<8$)* |
| 5.0 | $n([0.15,0.25))$ | $2.89\times10^{-4}\pm 2.80\times10^{-4}$ (1 cnt) | $3.13\times10^{-4}\pm 1.64\times10^{-5}$ | **$-0.08\sigma$** |
| 3.0 | $F(t_s)$ (`L=8, M=120, n=12`) | $0.01168 \pm 0.00073$ | $0.01006$ (exact) | $+2.24\sigma$ |
| 3.0 | $n([0.05,0.15))$ | $0.1276 \pm 0.0067$ | $0.4198 \pm 0.0336$ | *(box drops $n_v<8$)* |
| 3.0 | $n([0.15,0.25))$ | $6.51\times10^{-4}\pm 2.66\times10^{-4}$ (4 cnt) | $2.08\times10^{-3}\pm 9.31\times10^{-5}$ | $-5.07\sigma$ *(voxel-center $R_{\rm in}$ shift)* |

*Note:* The `box` mode applies an $n_v\ge 8$ dust cut and measures $R_{\rm in}$ only at coarse voxel centers ($\Delta x=0.0667$ at $\beta/H_V=3$), shifting near-edge islands downward on the steep tail (`box` St 1 `mean_R_eq_com = 0.532`, `N_nbr = 289`). Independent finer brute-force FLRW Poisson–Boolean MC checks by `verifier-2273` confirmed exact agreement on finite-$\alpha_p$ runs: at $\beta/H_V=5.0, \alpha_p=100$ St 1 (`R_pad=8, M_loc=51`), `9.84e-3 ± 7.4e-4` vs brute-force `9.50e-3 ± 1.76e-3` (**$+0.18\sigma$**); at $\beta/H_V=3.0, \alpha_p=100$ St 1, `5.91e-3 ± 3.8e-4` vs brute-force `6.41e-3 ± 9.0e-4` (**$-0.51\sigma$**).

**Octree Palm IS convergence (`mc_is_conv.csv`, $\beta/H_V=3.0, \alpha_p=100, I_s=4.6$, edges `0.10, 0.20, 0.30, 0.40`):**

| `n_samp` | `M_loc` | `R_pad` | St 0 $n$ (`ESS`, $f_{\rm isol}$) | St 0 $n/f_{\rm isol}$ | St 1 $n$ (`ESS`, $f_{\rm isol}$) | St 1 $n/f_{\rm isol}$ | St 2 $n$ (`ESS`, $f_{\rm isol}$) | St 2 $n/f_{\rm isol}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 41 | 5.5 | $4.447\times10^{-2}$ (59, 0.867) | $5.131\times10^{-2}$ | $1.460\times10^{-5}$ (86, 0.817) | $1.788\times10^{-5}$ | $1.120\times10^{-13}$ (110, 0.840) | $1.334\times10^{-13}$ |
| 800 | 41 | 5.5 | $4.721\times10^{-2}$ (156, 0.861) | $5.481\times10^{-2}$ | $1.439\times10^{-5}$ (243, 0.840) | $1.713\times10^{-5}$ | $1.016\times10^{-13}$ (255, 0.829) | $1.225\times10^{-13}$ |
| 2400 | 41 | 5.5 | $4.976\times10^{-2}$ (544, 0.865) | $5.755\times10^{-2}$ | $1.439\times10^{-5}$ (737, 0.839) | $1.714\times10^{-5}$ | $1.016\times10^{-13}$ (715, 0.833) | $1.220\times10^{-13}$ |
| 800 | 31 | 5.5 | $5.455\times10^{-2}$ (171, 0.945) | $5.772\times10^{-2}$ | $1.546\times10^{-5}$ (262, 0.935) | $1.653\times10^{-5}$ | $1.120\times10^{-13}$ (286, 0.931) | $1.203\times10^{-13}$ |
| 800 | 51 | 5.5 | $4.028\times10^{-2}$ (144, 0.762) | $5.282\times10^{-2}$ | $1.257\times10^{-5}$ (214, 0.740) | $1.698\times10^{-5}$ | $9.022\times10^{-14}$ (220, 0.723) | $1.249\times10^{-13}$ |
| 800 | 41 | 7.0 | $5.639\times10^{-2}$ (158, 0.989) | $5.703\times10^{-2}$ | $1.511\times10^{-5}$ (281, 0.976) | $1.548\times10^{-5}$ | $1.074\times10^{-13}$ (285, 0.973) | $1.104\times10^{-13}$ |

`n_samp=800` matches `2400` to **$0.04\%$** in Strata 1–2 (`ESS` scales linearly with `n_samp`), and $n/f_{\rm isol}$ stays within $\pm 5\text{–}10\%$ across `M_loc=31, 41, 51` and `R_pad=7.0`.

---

## 3. Physics Results

### 3.1 Reproduction of `2601.21878v2` Thresholds (`gr_2601_bench.csv`)

| Series | Type B $t_H/t_V$ (max non-B) | Type A $t_H/t_V$ (max Disp.) | $\delta_{\rm pt,B}\ge$ | $\delta_{\rm pt,A}\ge$ |
|:---|:---|:---|---:|---:|
| $\lambda=20, \phi_T=0.1$ | $\ge 1.294$ ($1.121$) | $\ge 0.501$ ($0.409$) | 1.265 | 0.303 |
| $\lambda=10, \phi_T=0.1$ | $\ge 1.447$ ($1.294$) | $\ge 1.003$ (all sampled collapse) | 1.615 | 0.738 |
| $\lambda=30, \phi_T=0.1$ | $\ge 1.121$ ($1.003$) | $\ge 1.003$ (all sampled collapse) | 0.926 | 0.729 |
| $\lambda=20, \phi_T=0.05$ | $\ge 1.712$ ($1.532$) | $\ge 1.044$ (all sampled collapse) | 2.341 | 0.794 |
| $\lambda=20, \phi_T=0.2$ | $\ge 1.044$ (all sampled Type B) | — | 1.052 | — |

### 3.2 Covariant Scalar-to-Radiation Transfer $\Gamma_\phi$ (`gr_2601_bench.csv`, `gr_supercooled.csv`)

| Case | $\Gamma_\phi/H_i$ | Outcome | $t_{\rm AH}$ | $M_{\rm AH}/M_H(t_H)$ | $Q_{\rm trans}$ | $\|\mathcal{H}\|_2/\|M'\|_2$ |
|:---|---:|:---|---:|---:|---:|---:|
| $V_F=10^{-5}$ ($t_H/t_V=0.915$) | 0.00 | TypeA | 111.80 | 0.491 | 0.000 | $1.93\times 10^{-5}$ |
| $V_F=10^{-5}$ ($t_H/t_V=0.915$) | 0.02 | TypeA | 126.50 | 0.603 | 13.779 | $4.20\times 10^{-5}$ |
| $V_F=10^{-5}$ ($t_H/t_V=0.915$) | 0.05 | TypeA | 135.45 | 0.779 | 17.465 | $1.09\times 10^{-3}$ |
| $V_F=10^{-5}$ ($t_H/t_V=0.915$) | **0.10** | **TypeB** | 144.05 | **1.002** | 17.912 | $2.37\times 10^{-4}$ |
| $V_F=10^{-5}$ ($t_H/t_V=0.915$) | 0.20 | **TypeB** | 154.05 | **1.281** | 17.465 | $5.83\times 10^{-5}$ |
| $V_F=10^{-5}$ ($t_H/t_V=0.915$) | 0.50 | **TypeB** | 167.45 | **1.670** | 18.094 | $9.08\times 10^{-5}$ |
| $V_F=5\times10^{-5}$ ($t_H/t_V=2.047$) | 0.00 | TypeB | 82.65 | 1.206 | 0.000 | $2.50\times 10^{-3}$ |
| $V_F=5\times10^{-5}$ ($t_H/t_V=2.047$) | 0.50 | TypeB | 96.45 | 2.088 | 13.911 | $5.64\times 10^{-3}$ |

In supercooled $\alpha_{\rm sc}=10, \phi_T=0.05, \lambda=4$ (`N=2000, max_ref=4`), $M_{\rm AH}/M_H$ peaks near $\Gamma_\phi/H_i=5\text{–}10$ and declines at $\Gamma_\phi/H_i=30$: at $r_i=0.80$, $0.873\,(0)\to 1.000\,(10)\to 0.949\,(30)$; at $r_i=1.20$, $1.441\,(0)\to 1.471\,(5)\to 1.324\,(30)$ ($Q_{\rm trans}: 4.17\to 2.18$).

### 3.3 Supercooled Collapse Thresholds (`gr_thresholds.csv`, `init_mode=1`, filtered)

| Series | $\alpha_{\rm sc}$ | $\phi_T$ | $\lambda$ | $\Gamma_\phi$ | $r_{c,\min}^{\rm Type A}$ | $r_{c,\min}^{\rm Type B}$ | $t_H/t_V|_{\rm Type B}$ | $M/M_{H,s}$ ($r_i=1$) | $\Delta t_{\rm AH}$ ($r_i=1$) | max $\|\mathcal{H}\|_2/\|M'\|_2$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `alpha` | 1 | 0.05 | 4 | 0 | 0.60 | 1.20 | 1.018 | 0.7086 | 1.5225 | $3.89\times10^{-1}$ |
| `alpha` | 3 | 0.05 | 4 | 0 | 0.50 | 1.10 | 1.048 | 1.0077 | 1.3965 | $4.91\times10^{-1}$ |
| `alpha` | 10 | 0.05 | 4 | 0 | 0.45 | 1.00 | 0.953 | 1.1622 | 1.3335 | $5.54\times10^{-1}$ |
| `alpha` | 30 | 0.05 | 4 | 0 | 0.45 | 1.00 | 0.984 | 1.2134 | 1.3073 | $1.00\times10^{0}$ |
| `alpha` | 100 | 0.05 | 4 | 0 | 0.55* | 1.00 | 0.995 | 1.2317 | 1.2968 | $6.79\times10^{-1}$ |
| `phi_T` | 10 | 0.10 | 4 | 0 | 0.70 | 0.95 | 0.860 | 1.3217 | 1.4875 | $5.94\times10^{-2}$ |
| `phi_T` | 10 | 0.15 | 4 | 0 | 0.70 | 1.10 | 1.154 | 1.3734 | 1.6030 | $1.24\times10^{-2}$ |
| `lam` | 10 | 0.10 | 10 | 0 | 0.50 | 0.95 | 0.860 | 1.5234 | 1.2180 | $3.42\times10^{-2}$ |
| `lam` | 10 | 0.10 | 20 | 0 | 0.40 | 0.80 | 0.610 | 1.6659 | 1.1498 | $3.34\times10^{-2}$ |
| `Gamma_phi` | 10 | 0.05 | 4 | 0.5–10 | 0.50 | 1.00 | 0.953 | 1.172–1.239 | 1.339–1.271 | $2.7\text{–}4.9\times10^{-1}$ |
| `Gamma_phi` | 10 | 0.05 | 4 | 30.0 | 0.80* | 1.00 | 0.953 | 1.2563 | 1.1340 | $1.86\times10^{-1}$ |

*\*Lowest attempted radius failed or spiked (`sc_a100_r0.50`, `scg_r0.50_g30.0`, `scg_r0.65_g30.0`; Section 4).*

### 3.4 Headline PBH Abundance Bracket ($\beta/H_V \ge 2.5$, Strictly Voxel-Resolved; `fpbh_summary.csv`)

![PBH mass spectra and upper/lower bounds vs literature for beta/H >= 2.5](figures/fig3_fpbh_mass_function.png)

Every run below satisfies `frac_lt10vox = 0.0000`, `frac_ca0 = 0.0000`, and `sum_nV_over_F <= 0.934` (`b5.0`, `b3.0_vw0.7`, and `b3.0_a1` upgraded to `n_samp=2400, max_dump=2400`; `b5.0` upgraded to `R_pad=8.0, M_loc=51`, raising `f_isol` from `0.40–0.62` to `0.83–0.89`). All abundance columns are $\log_{10}\beta_s$ ($\log_{10}\beta_{\rm ref}=\log_{10}\beta_s+0.500$ at $t_{\rm ref}=10\,t_s$; $\log_{10}f_{\rm PBH}^{10^6\text{ GeV}}=\log_{10}\beta_s+15.2342$; $\log_{10}f_{\rm PBH}^{100\text{ GeV}}=\log_{10}\beta_s+11.2342$):

| Run (`mc_tag`) | $\beta/H_V$ | $\alpha_p$ | $I_s$ | $R_{\rm eq}$ Upper | `noPsurv` | `TypeB` | $c/a\ge0.5$ | $c/a\ge0.7$† | $R_{\rm in}$ Lower | `Hash(I_p)` | `Hash(I_s)` | `FGJ` heur. | `ESS_b` (`top1`) | $\langle\frac{R_{\rm eq}}{R_{\rm in}}\rangle_{\rm mw}$ | $\langle c/a\rangle_{\rm mw}$ | $\frac{\sum nV}{F}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `b2.5_a100_Is4.6` | 2.5 | 100 | 4.6 | $-4.52$ | $-2.08$ | $-11.63$ | $-5.40$ | $-16.17$ | $-36.87$ | $-2.57$ | $-37.92$ | $[-7.64,-5.83]$ | 33.8 (0.08) | 2.30 | 0.375 | 0.934 |
| `b3.0_a100_Is3.5` | 3.0 | 100 | 3.5 | $-4.54$ | $-2.07$ | $-13.17$ | $-5.50$ | $-14.31$ | $-35.03$ | $-3.93$ | $-40.61$ | $[-13.65,-9.87]$ | 15.4 (0.12) | 2.58 | 0.320 | 0.334* |
| `b3.0_a100_Is4.6` | 3.0 | 100 | 4.6 | $-5.19$ | $-2.20$ | $-14.95$ | $-6.05$ | $-13.10$ | $-47.25$ | $-3.93$ | $-53.14$ | $[-13.65,-9.87]$ | 21.4 (0.12) | 2.57 | 0.372 | 0.864 |
| `b3.0_a100_Is5.5` | 3.0 | 100 | 5.5 | $-5.70$ | $-2.80$ | $-16.87$ | $-7.08$ | $-8.59$ | $-46.29$ | $-3.93$ | $-63.37$ | $[-13.65,-9.87]$ | 30.9 (0.10) | 2.66 | 0.332 | 0.732 |
| `b4.0_a100_Is4.6` | 4.0 | 100 | 4.6 | $-6.42$ | $-2.55$ | $-31.85$ | $-8.34$ | $-16.50$ | $-91.61$ | $-6.95$ | $-93.62$ | $[-39.79,-25.84]$ | 11.1 (0.17) | 3.10 | 0.298 | 0.755 |
| `b5.0_a100_Is4.6`‡ | 5.0 | 100 | 4.6 | $-8.93$ | $-2.76$ | $-55.91$ | $-9.69$ | $-12.88$ | $<-900$ | $-11.01$ | $-150.40$ | $[-106.06,-61.82]$ | 25.6 (0.11) | 3.25 | 0.368 | 0.828 |
| `b3.0_a10_Is4.6` | 3.0 | 10 | 4.6 | $-4.37$ | $-2.27$ | $-14.41$ | $-5.26$ | $-7.97$ | $-23.01$ | $-4.14$ | $-61.73$ | $[-13.65,-9.87]$ | 40.6 (0.08) | 2.48 | 0.352 | 0.776 |
| `b3.0_a3_Is4.6` | 3.0 | 3 | 4.6 | $-5.01$ | $-2.35$ | $-21.98$ | $-5.96$ | $-8.04$ | $-46.41$ | $-2.24$ | $-73.03$ | $[-13.65,-9.87]$ | 35.7 (0.08) | 2.44 | 0.355 | 0.772 |
| `b3.0_a1_Is4.6`‡ | 3.0 | 1 | 4.6 | $-6.63$ | $-2.80$ | $-30.70$ | $-7.70$ | $-8.81$ | $-93.96$ | $-0.44$ | $-95.40$ | $[-13.65,-9.87]$ | 17.4 (0.21) | 2.74 | 0.329 | 0.626 |
| `b3.0_a100_Is4.6_vw0.9` | 3.0 | 100 | 4.6 | $-5.92$ | $-2.27$ | $-20.61$ | $-7.40$ | $-12.08$ | $-71.45$ | $-3.93$ | $-53.14$ | $[-13.65,-9.87]$ | 15.6 (0.15) | 2.76 | 0.355 | 0.807 |
| `b3.0_a100_Is4.6_vw0.7`‡ | 3.0 | 100 | 4.6 | $-9.71$ | $-2.60$ | $-40.79$ | $-11.63$ | $-14.17$ | $<-900$ | $-3.93$ | $-53.14$ | $[-13.65,-9.87]$ | 13.0 (0.15) | 3.00 | 0.332 | 0.667 |

*\*At `I_s=3.5` ($F=0.030$), voids sit at the 3D percolation threshold so `f_isol = 0.11–0.13` (explaining $\sum nV/F=0.334$). †`c/a >= 0.7` is governed by rare rounded realizations and shows non-monotonic tail scatter — diagnostic only. ‡Upgraded to `n_samp=2400, max_dump=2400` (`b5.0` also uses `R_pad=8.0, M_loc=51`). Note that `Hash(I_p)` evaluates spherical exclusion at percolation ($I_p=0.34$), ignoring post-$t_p$ survival, elongation, and Type A; its proximity to the `R_eq` upper bound is a cancellation, not agreement.*

**GR-physics sensitivity on fixed resolved ensemble (`b3.0_a10_Is4.6`, $\beta/H_V=3.0, \alpha_p=10, I_s=4.6$):**

| GR variant | `R_eq` Upper | `TypeB` | $c/a\ge0.5$ | `ESS_b` (`top1`) | $\langle\log_{10}(M/M_{H,s})\rangle$ |
|:---|---:|---:|---:|---:|---:|
| `alpha=10` ($\Gamma_\phi=0,\phi_T=0.05,\lambda=4$) | $-4.37$ | $-14.41$ | $-5.26$ | 40.6 (0.08) | $-1.11$ |
| `Gphi=0.5` | $-4.70$ | $-13.28$ | $-5.44$ | 35.5 (0.06) | $-0.86$ |
| `Gphi=2.0` | $-4.67$ | $-13.27$ | $-5.42$ | 35.2 (0.06) | $-0.84$ |
| `Gphi=10.0` | $-4.59$ | $-13.25$ | $-5.34$ | 34.6 (0.06) | $-0.76$ |
| `Gphi=30.0` *(excludes failed $r_i=0.50,0.65$)* | $-10.01$ | $-13.25$ | $-11.38$ | 3.76 (0.44) | $-0.18$ |
| `lam=10_p10` ($\phi_T=0.10$) | $-4.47$ | $-12.72$ | $-5.21$ | 34.1 (0.06) | $-0.64$ |
| `lam=20_p10` ($\phi_T=0.10$) | $-3.37$ | $-9.18$ | $-4.38$ | 52.8 (0.05) | $-0.65$ |

*(Note: `TypeB` rises $+1.16$ dex under $\Gamma_\phi=0\to 10$ and $+5.23$ dex at $\lambda=20, \phi_T=0.10$. The small `b3.0_a100` vs `b3.0_a10` reversal, `-5.19` vs `-4.37`, reflects exclusion of spiked `sc_a100_r0.50`, shifting $r_{c,\min}$ from $0.45$ to $0.55$.)*

### 3.5 Segregated Voxel-Limited Diagnostic Table ($\beta/H_V \in \{1.5, 2.0\}$, Excluded from Headline & `fig3`)

Because $a_s = 3.14\text{–}7.86$ at $\beta/H_V\le 2.0$ shrinks comoving cavities to $\Delta x$-scale at `M_loc=41`, the runs below fail our voxel-resolution gate (`frac_lt10vox > 0.01` or `sum_nV/F_exact > 1.0`) and are retained strictly for transparency:

| Run (`mc_tag`) | `R_eq` raw | `ESS_b` | `frac_lt10vox` | `frac_ca0` | `sum_nV/F` | Diagnostic status |
|:---|---:|---:|---:|---:|---:|:---|
| `b1.5_a100_Is4.6` | $-8.60$ | 17.2 | **1.0000** | 0.1235 | **1.6246** | **INVALID** (exceeds total FV volume; 100% `<10` voxels, 18.9% 1 voxel) |
| `b2.0_a100_Is3.5` | $-3.24$ | 9.9 | **0.1878** | 0.0000 | 0.8910 | Voxel-limited (18.8% `<10` voxels) |
| `b2.0_a100_Is4.6` | $-4.01$ | 13.5 | **0.8578** | 0.0993 | 0.9084 | Voxel-limited (85.8% `<10` voxels; 9.9% `ca=0` sheets/lines) |
| `b2.0_a100_Is5.5` | $-4.65$ | 16.4 | **0.9350** | 0.2006 | 0.7189 | Voxel-limited (93.5% `<10` voxels; 20.1% `ca=0`) |
| `b2.0_a10_Is4.6` | $-4.55$ | 17.8 | **0.9960** | **0.7080** | 0.7703 | Voxel-limited (99.6% `<10` voxels; 70.8% `ca=0`, `mw_ca=0.114`) |

*(Resolving $\beta/H_V\le 2.0$ cleanly requires `M_loc >= 81–121`.)*

---

## 4. Audit of Flagged / Excluded GR Runs

Across all 236 rows (`gr_conv.csv`: 31, `gr_2601_bench.csv`: 52, `gr_supercooled.csv`: 153), `compute_fpbh.py` rejects any row with $2M_{\rm AH}/R_{\rm AH}\notin[0.95,1.05]$ or $\|\mathcal{H}\|_2/\|M'\|_2>0.6$:
- **`gr_conv.csv` (6 flagged diagnostic/coarse rows):** `amr_p05_r1` (`H2r=2.46`), `amr_p10_r1` (`0.674`), `amr_p05_r2` (`0.902`); `im1_a1_r0.7` (clean at AH, post-AH `M_post=3.76e37`); `chk_r035_N4k` (`2M/R=4.03`) and `chk_r038_N4k` (`M_AH=3.1e4`).
- **`gr_2601_bench.csv` (4 flagged):** `bg_v5e-05_g0.02` (`2M/R=1.000, M/MH=1.331, H2r=0.789`); `bg_v2e-06_g{0.10, 0.20, 0.50}` (`Unresolved` at $t_{\max}=220.0$).
- **`gr_supercooled.csv` (14 rejected/failed + 2 borderline kept):**
  - 9 `Failed` sub-threshold central spikes: `sc_a1_r{0.40,0.50}`, `sc_a3_r{0.40,0.45}`, `sc_a10_r0.40`, `sc_a100_r{0.40,0.45}`, `scg_r{0.50,0.65}_g30.0`.
  - 3 AH-time spikes rejected: `sc_a1_r0.55` (`2M/R=1.149`), `sc_a30_r0.40` (`1.937`), `sc_a100_r0.50` (`1.640`).
  - 1 high-$r_i$ excluded by `H2r>0.6`: `sc_a100_r1.70` (`2M/R=1.0000, H2r=0.679`; `col[-1]` uses `r_i=1.50`).
  - 1 post-AH-only spike (clean at AH, kept): `sc_a10_r0.55` (`2M/R=1.0002, H2r=2.54e-4`, post-AH `min_Gam=-1.13e10`).
  - 2 borderline `r_i=1.70` rows kept (`2M/R=1.0000`): `sc_a10_r1.70` (`H2r=0.553`), `sc_a30_r1.70` (`H2r=0.552`).

---

## 5. Limitations & Caveats

1. **Non-spherical 3D collapse (`R_eq` vs `R_in`):** The dominant uncertainty (**32–85+ dex**) is replacing elongated multi-bubble cavities ($\langle R_{\rm eq}/R_{\rm in}\rangle_{\rm mw}=2.30\text{–}3.25$, $\langle c/a\rangle_{\rm mw}=0.30\text{–}0.38$) with a 1D spherical-GR map. Narrow walls collide before spherical-GR $\Delta t_{\rm AH}$ ($\delta\chi(0.8)\approx 0.25>R_{\rm in,com}\approx 0.10$), so `R_eq` is strictly an optimistic upper bound and `R_in` is a conservative lower bound. Non-spherical collapse also imprints nonzero PBH spins (cf. `2606.01580v2`).
2. **Stratum 0 truncation & `c/a>=0.7` rare-tail scatter:** Because 93–100% of the `R_eq` upper bound comes from Stratum 0, cavities with $R_{\rm in}<R_{\rm in,lo}$ are truncated. `c/a >= 0.7` depends on rare rounded realizations and is non-monotonic.
3. **Physics simplifications:** $T$-independent quartic $V(\phi)$, ideal radiation fluid ($w=1/3$), phenomenological covariant $\Gamma_\phi$, and exponential $\Gamma(t)$ continued inside surviving FVDs (likely overestimating late-time $P_{\rm surv}$ suppression compared to a peaked $e^{-S_3/T}$ rate). Delayed reheating creating an early matter-dominated epoch (`2605.11332v3`, `2606.09482v1`) is not modeled.
4. **Comparison proxy caveats:** `beta_FGJ` is a heuristic vacuum-patch translation of `2503.01962v2` Eqs. (18, 25), not a verbatim formula of that paper; `Hashino` Eq. (28) omits the past-light-cone $(R+\Delta\chi)^3$ term and Eq. (29) uses $1.49\times10^{11}$ vs our $1.715\times10^{11}$.
5. **1D `Gphi=30` low `ESS_b`:** `Gphi=30` on `b3.0_a10` has `ESS_b=3.76` (`top1=0.44`) and excludes failed `r_i=0.50, 0.65`.

---

## 6. Files & Reproduction Commands

**Deliverables in `submission/PC-002273/`:**
- Code: [`fvd_mc.cpp`](fvd_mc.cpp), [`gr_fvd.cpp`](gr_fvd.cpp), [`compute_fpbh.py`](compute_fpbh.py), [`make_figures.py`](make_figures.py).
- Data (`data/`): `gr_conv.csv`, `gr_2601_bench.csv`, `gr_supercooled.csv`, `gr_thresholds.csv`, `mc_box_val.csv`, `mc_is_conv.csv`, 16× `mc_scan_*.csv` + `mc_islands_*.csv` (incl. `b3.0_a100_Is{3.5,5.5}`), `fpbh_summary.csv`, `fpbh_spectra.csv`.
- Figures (`figures/`): `fig1_gr_convergence_and_gphi.png`, `fig2_mc_geometry_and_conv.png`, `fig3_fpbh_mass_function.png`.

**Reproduce (`<=2–3` CPU cores, `<500 MB` RAM):**
```bash
export TMPDIR=$PWD/.tmp/PC-002273 OMP_NUM_THREADS=2
mkdir -p $TMPDIR submission/PC-002273/data submission/PC-002273/figures
g++ -O3 -fopenmp -std=c++17 submission/PC-002273/gr_fvd.cpp -o $TMPDIR/gr_fvd
g++ -O3 -fopenmp -std=c++17 submission/PC-002273/fvd_mc.cpp -o $TMPDIR/fvd_mc

# Stage 2 smoke check (exact evolved VF, 2x AMR)
$TMPDIR/gr_fvd tag=vf_chk init_mode=1 alpha_sc=10 phi_T=0.05 lam=4 ri=1.2 rmax=10 l_wall=0.12 N=500 max_refine=2 tmax=2.5

# Stage 1 upgraded b5.0 (R_pad=8, M_loc=51, n_samp=2400) & b3.0 Is=3.5/5.5
$TMPDIR/fvd_mc mode=is beta_H=5.0 alpha_p=100 I_s=4.6 v_w=1.0 n_samp=2400 max_dump=2400 M_loc=51 R_pad_fac=8.0 edges=0.05,0.12,0.20,0.28,0.36,0.46 seed=303 dump=submission/PC-002273/data/mc_islands_b5.0_a100_Is4.6.csv > submission/PC-002273/data/mc_scan_b5.0_a100_Is4.6.csv
$TMPDIR/fvd_mc mode=is beta_H=3.0 alpha_p=100 I_s=3.5 v_w=1.0 n_samp=800 max_dump=800 M_loc=41 R_pad_fac=5.5 edges=0.06,0.14,0.22,0.30,0.38,0.46 seed=303 dump=submission/PC-002273/data/mc_islands_b3.0_a100_Is3.5.csv > submission/PC-002273/data/mc_scan_b3.0_a100_Is3.5.csv

# Stage 3 convolution & plots (~33 s, 1 core)
OMP_NUM_THREADS=1 python3 submission/PC-002273/compute_fpbh.py
OMP_NUM_THREADS=1 python3 submission/PC-002273/make_figures.py
```

---

## 7. References (Opened Primary Sources Only)

1. Z. Ning, X.-X. Zeng, **R.-G. Cai**, and S.-J. Wang, *"Numerical simulations of primordial black hole formation via delayed first-order phase transitions,"* `arXiv:2601.21878v2`, *JCAP* 07 (2026) 073 (`10.1088/1475-7516/2026/07/073`) [HTML opened].
2. G. Franciolini, Y. Gouttenoire, and R. Jinno, *"Curvature Perturbations from First-Order Phase Transitions: Implications to Black Holes and Gravitational Waves,"* `arXiv:2503.01962v2`, *PRL* 136, 171404 (2026) (`10.1103/tfcx-kzqx`) [HTML opened].
3. B. Carr, A. J. Iovino, G. Perna, V. Vaskonen, and H. Veermäe, *"Primordial black holes: constraints, potential evidence and prospects,"* `arXiv:2601.06024v2`, *Riv. Nuovo Cim.* (2026) (`10.1007/s40766-026-00080-z`) [HTML opened].
4. Y.-J. Li, J. Liu, Z. Ning, X.-X. Zeng, and Z.-K. Guo, *"Scalar Perturbations and Induced Gravitational Waves from First-Order Phase Transitions in Lattice Simulations,"* `arXiv:2610.09325v2` (Oct 2026) [HTML opened].
5. W.-Y. Ai and K.-P. Xie, *"Reviving primordial black hole formation in slow first-order phase transitions,"* `arXiv:2605.11332v3` (2026) [HTML opened; delayed-reheating early matter-dominated regime].
6. I. K. Banerjee, *"Primordial Black Holes from Slow Phase Transitions with Delayed Reheating: A Peak-Theory Approach,"* `arXiv:2606.09482v1` (Jun 2026) [HTML opened].
7. K. Hashino, S. Kanemura, T. Takahashi, M. Tanaka, and C.-M. Yoo, `arXiv:2501.11040v1` (Jan 2025) [abstract opened; Eqs. (28)–(29) cross-checked via verifier].
8. Yu-Shi Hao, *"Primordial black holes spin from cosmological first-order phase transitions,"* `arXiv:2606.01580v2` (Jun 2026) [abstract opened only].

# PC-002273: Primordial Black Hole Production in Strongly Supercooled First-Order Phase Transitions

## Executive Summary & Strictly Scoped Claim

We construct and validate a three-stage numerical pipeline for primordial black hole (PBH) formation from delayed false-vacuum domains (FVDs) in strongly supercooled first-order phase transitions (FOPTs):
1. **Stage 1 (`fvd_mc.cpp`)**: 3D Poisson–Boolean multi-bubble FVD Monte Carlo in an expanding FLRW background **with coupled vacuum-to-radiation energy conversion** ($\tilde\rho_v = F(t) = e^{-I(t)}$, $d\tilde\rho_r/dt + 4H\tilde\rho_r = -d\tilde\rho_v/dt$, as in `arXiv:2305.04924` Eq. 12), integrated forward in $N=\ln a$ from early radiation domination ($a_0=10^{-6}$, removing the prior $a=10^{-12}$ floor and early-time $\chi$ divergence). Uses a bounded-variance stratified Palm importance sampler with a **1-Lipschitz adaptive octree** for exact continuous core volume $V_{\rm core}(C, R_0)$ and inscribed radius $R_{\rm in}$, gyration-tensor semi-axes $(a \ge b \ge c)$, neighbor-bubble counts $N_{\rm nbr}$, and exact logarithmic shrinking-4-volume internal-nucleation survival exponents $I_{\rm int}(C;\Delta t)$ (preventing survival-probability underflow).
2. **Stage 2 (`gr_fvd.cpp`)**: 1D spherically symmetric GR + quartic scalar field (`arXiv:2601.21878v2` Eq. 9) + ideal radiation fluid ($w=1/3$) solver (4th-order finite differences, RK4, 6th-order Kreiss–Oliger dissipation, factor-2 Berger–Oliger AMR with exact origin restriction, plus non-singular $(B E_{\rm fl}, B S_{r,\rm fl})$ 5th-order Shu–Osher WENO5-Z + LLF relativistic fluid shock-capturing `fluid_hrsc=1` exact at $r=0$), extended with (i) explicit **covariant scalar-to-radiation energy–momentum transfer** $Q_\nu = -\Gamma_\phi (u^\alpha\partial_\alpha\phi)\partial_\nu\phi$, (ii) **$1+\log$ Bona–Massó slicing** with strongly hyperbolic $\mathcal{C}_2$ momentum-constraint damping for gauge cross-checks and caustic-avoiding near-threshold evolution, and (iii) Hamiltonian+momentum constraint-solved supercooled initial data (`init_mode=1`).
3. **Stage 3 (`compute_fpbh.py`)**: Log-space convolution (`logsumexp`, no `lp < -600` cut or `-999` underflow placeholder) of the 3D multi-bubble ensemble with the filtered 1D spherical-GR collapse map and exact logarithmic $I_{\rm int}(C;\Delta t_{\rm AH}/H_s)$ curves to obtain an **approximate spherical-mapping sensitivity range** for the post-formation PBH mass function $d\beta_{\rm ref}/d\ln M$ (at common reference epoch $t_{\rm ref}=10\,t_s$ prior to appreciable accretion) and redshifted present-day $f_{\rm PBH}(M)$ across $(\beta/H_V, \alpha_p, \alpha_{\rm sc}, \phi_T, \lambda, \Gamma_\phi/H_i, v_w, I_s)$.

**Headline results (strictly scoped to the resolved regime $\beta/H_V \ge 2.5$, where `frac_lt10vox = 0.0%`, `frac_ca0 = 0.0%`, and `sum_nV/F_exact <= 1.033`; $\beta/H_V \in \{1.5, 2.0\}$ with `sum_nV/F_exact > 1.05` are segregated in Section 3.5):**
- **Coupled background with vacuum-to-radiation conversion:** At $\alpha_p = 100, I_s = 4.6, v_w = 1$, vacuum conversion lowers the Hubble rate at slicing time $t_s$ from $H_s \approx 1.00$ to **$H_s = 0.505\text{–}0.613$** and the comoving horizon scale from $a_s H_s \approx 1.7\text{–}2.6$ to **$a_s H_s = 0.908\text{–}0.937$** across $\beta/H_V = 2.5\text{–}5.0$ (with background radiation fraction $\rho_r/\rho_{\rm tot} = 0.960\text{–}0.973$ at $t_s$, and finite Big-Bang time $t_{\rm BB} = -1.519\text{ to }-1.511\,H_V^{-1}$).
- **GR reproduction, convergence, gauge invariance & stopping-time-independent $\alpha_{\rm sc}=1\text{–}100$ thresholds:** At `2601.21878v2` baseline ($\lambda=20, \phi_T=0.1$), Type B collapse occurs at $t_H/t_V \in [1.121, 1.294]$ ($\delta_{\rm pt}\in[0.926,1.265]$) and Type A at $[0.409, 0.501]$ ($\delta_{\rm pt}\in[0.303,0.427]$). Fixed-grid Hamiltonian convergence is order **4.35–4.48** over $N=2500\text{–}10000$ (preserved at **4.33–4.43** with `fluid_hrsc=1`). Switching from geodesic to $1+\log$ slicing preserves $M_{\rm AH}$ to **$\sim 0.6\text{–}1.5\%$**. With the non-singular $(B E_{\rm fl}, B S_{r,\rm fl})$ WENO5-Z + LLF fluid solver, strongly hyperbolic $\mathcal{C}_2$ momentum-constraint damping under $1+\log$ slicing, and exact AMR origin restriction, all five supercooled series ($\alpha_{\rm sc}\in\{1, 3, 10, 30, 100\}$, $\phi_T=0.05, \lambda=4$) exhibit **valid runs showing both stopping-time-independent dispersal and collapse** (193/194 valid rows in `gr_supercooled.csv`, including extended $\Gamma_\phi\in\{0.5,2,10,30\}$ collapse curves down to $r_i=0.34$). At **$\alpha_{\rm sc}=100$**, clean dispersal is established for **$r_i \le 0.30$** ($r_i=0.15, 0.20, 0.25, 0.30$ through $t=15\text{–}20$ [$444\text{–}1333\,t_H$] at $N=3000$ with $\max_{r<2}(2\delta M/R)\to 0.011\text{–}0.025$ and $\|\mathcal{H}\|_2/\|M'\|_2 \le 2.87\times 10^{-4}$; $r_i=0.20, 0.25, 0.30$ through $t=8$ at $N=6000$ with 5-digit match in $\min\Gamma$ and through $t=12$ with `max_refine=2`; and **automatic finite-time dispersal exit** at $t=5.19, 5.13, 4.10$ under weak physical damping $\Gamma_\phi=0.5$, proving that earlier late-time $r_{\rm AH}\approx 1.5\Delta r$ horizons at $r_i\le 0.25$ were numerical origin artifacts; Section 2.1.1), clean Type A collapse occurs for **$r_i \ge 0.31$** (verified at both $N=3000$ and $N=6000$ for $r_i=0.31, 0.32, 0.35, 0.40$ with $2M_{\rm AH}/R_{\rm AH}=1.000002\text{–}1.00066$; prompt first-infall collapse at $r_i\ge 0.38$, multi-bounce collapse at $r_i\in[0.31,0.37]$ confirmed robust at $\Gamma_\phi=0.5$ down to $r_i=0.32$), and Type B collapse occurs for $r_i \ge 1.00$.
- **Covariant $\Gamma_\phi$ friction induces a Type A $\to$ Type B flip:** At `2601.21878v2` near-threshold $V_F=10^{-5}$ ($t_H/t_V=0.915$), increasing $\Gamma_\phi/H_i$ from $0$ to $0.50$ converts a **Type A** collapse ($M_{\rm AH}/M_H=0.491$) into a **Type B** collapse ($1.002$ at $\Gamma_\phi=0.10$, **$1.670$** at $0.50$ — a **3.4× mass boost**). In supercooled $\alpha_{\rm sc}=10, \phi_T=0.05, \lambda=4$, `scg_r{0.50,0.65}_g30.0` are now resolved cleanly as Type A ($2M/R=1.00008, 1.000006$), and $M_{\rm AH}/M_H$ peaks weakly near $\Gamma_\phi/H_i\approx 5\text{–}10$ before falling in the overdamped limit ($\Gamma_\phi/H_i=30$).
- **Approximate spherical-mapping sensitivity range on PBH abundance ($\beta/H_V \in [2.5, 5.0]$, $\alpha_p=100, I_s=4.6, v_w=1$):** Multi-bubble FVDs remain strongly elongated, with mass-weighted $\langle R_{\rm eq}/R_{\rm in}\rangle = 2.60\text{–}3.20$ and $\langle c/a\rangle = 0.347\text{–}0.385$. Mapping these non-spherical cavities onto the resolved 1D spherical-GR threshold ($r_{c,\min}=0.31$ at $\alpha_{\rm sc}=100$, $r_i\le 0.30$ dispersing) confirms a wide **prescription-dependent range** — **neither endpoint is a proven mathematical bound on true 3D collapse**:
  1. **Optimistic volume-equivalent radius estimate (`R_eq` + $P_{\rm surv}$):** $\log_{10}\beta_s = \mathbf{-4.65}$ ($\beta/H_V=2.5$), $\mathbf{-5.03}$ ($3.0$), $\mathbf{-5.88}$ ($4.0$), $\mathbf{-7.14}$ ($5.0$; `ESS_b = 20.5–58.8`, `top1 = 0.04–0.12`). This treats elongated cavities as spheres of equal volume even though narrow walls travel $\delta\chi(\Delta t_{\rm AH}) \approx 0.50 > R_{\rm in,com}$ before spherical-GR horizon formation, and is not a strict upper bound (e.g., it omits the $3\text{–}4\times$ initial overdensity $\Delta V/\rho_{\rm bg}(t_s)$ relative to compensated 1D GR initial data).
  2. **Conservative inscribed-sphere radius estimate (`R_in` + $P_{\rm surv}$):** $\log_{10}\beta_s = \mathbf{-24.10}$ ($2.5$), $\mathbf{-32.28}$ ($3.0$), $\mathbf{-48.21}$ ($4.0$), $\mathbf{-73.44}$ ($5.0$) — all finite, log-space computed from $n_{\rm coll}=2327\text{–}2836$ collapsing realizations (replacing the prior `-999` underflow artifact; note `ESS_b_Rin = 1.00–3.02` due to exponential variation of $I_{\rm int}$ across the threshold stratum). This is **not** a rigorous lower bound: shifting $r_{c,\min}$ by just $+0.02$ (from $\alpha_{\rm sc}=100$'s $0.31$ to $\alpha_{\rm sc}=30$'s $0.33$) lowers `R_in` by $5.5\text{–}23.4$ dex (`-29.64, -42.08, -67.65, -96.88`), and inside-FVD nucleation uses the common FLRW $a(t)$ rather than local de Sitter expansion.
  3. **Intermediate shape filter ($c/a \ge 0.5$) & parameter trends:** Requiring $c/a \ge 0.5$ lowers the `R_eq` estimate by **$-0.74$ to $-0.97$ dex** (`-5.61, -6.00, -6.66, -7.88`). Internal-nucleation survival $P_{\rm surv}$ reduces `R_eq` by **$-2.09$ to $-4.04$ dex**. Sub-luminal wall velocity $v_w: 1.0 \to 0.9 \to 0.7$ at $\beta/H_V=3.0$ reduces `R_eq` from $-5.03$ to $-5.82$ to **$-9.93$** (`-4.90` dex) and `R_in` from $-32.28$ to $-46.82$ to **$-114.95$** (`n_coll_Rin=2770`, finite). Across $\alpha_p = 100 \to 10 \to 3 \to 1$ at $\beta/H_V=3.0$, both estimates decrease **strictly monotonically** (`R_eq`: $-5.03, -5.80, -6.56, -10.11$; `R_in`: $-32.28, -39.18, -53.44, -91.95$). Across $I_s\in\{3.5, 4.6, 5.5\}$ at $\beta/H_V=3.0, \alpha_p=100$, `R_eq` shifts by $-1.87$ dex ($-4.42$ to $-6.29$) and `R_in` by $-22.0$ dex ($-20.11$ to $-42.11$), while exact FLRW spherical Type B exclusion (`Hashino I_s`) falls from $-178.24$ to $-393.85$ (reflecting the factor $\sim 2$ drop in $a_s H_s$ under vacuum conversion).

**Verdict scope (`partial`):** With coupled vacuum-to-radiation conversion, stopping-time-independent $\alpha_{\rm sc}=1\text{–}100$ spherical GR thresholds, and overflow/underflow-free log-space evaluation, the dominant remaining uncertainty separating optimistic FVD estimates from spherical-exclusion and comoving-gauge suppression estimates is **3D non-spherical cavity collapse** (a **19.5–66.3 dex** `R_eq`–`R_in` gap across $\beta/H_V=2.5\text{–}5.0$). Full 3D numerical-relativity collapse of elongated multi-bubble FVDs, initial-overdensity matching ($\Delta V/\rho_{\rm bg}(t_s)\approx 2.7\text{–}3.9$), finite-temperature $V(\phi, T)$, non-exponential $\Gamma(t)$, delayed reheating (cf. `2605.11332v3`, `2606.09482v1`), and PBH spin (cf. `2606.01580v2`) remain open (Section 5).

---

## 1. Mathematical Formulation & Pipeline Architecture

### 1.1 Stage 1: 3D Poisson–Boolean Multi-Bubble FVD Monte Carlo (`fvd_mc.cpp`)

In units $H_V \equiv \sqrt{8\pi G \Delta V/3} = 1$, percolation time $t_p = 0$, $a(t_p) = 1$, we solve the coupled FLRW vacuum + radiation background with **vacuum-to-radiation energy conversion** (`arXiv:2305.04924` Eq. 12; `vac_conv=1` default in both `fvd_mc.cpp` and `compute_fpbh.py`):
$$\tilde\rho_v(t) = F(t) = e^{-I(t)}, \qquad \frac{d\tilde\rho_r}{dt} + 4 H \tilde\rho_r = -\frac{d\tilde\rho_v}{dt} = \dot I\,F(t), \qquad H(t) = \sqrt{\tilde\rho_v(t) + \tilde\rho_r(t)},$$
$$\frac{da}{dt} = a H, \qquad \frac{d\chi}{dt} = \frac{v_w}{a}, \qquad \Gamma(t) = \Gamma_0 e^{\beta t},$$
where densities are normalized to $\Delta V$ ($\tilde\rho \equiv \rho/\Delta V$) and the radiation density is decomposed as $\tilde\rho_r = C a^{-4} + \tilde\rho_{r,\rm conv}$ with pre-existing radiation $C \equiv 1/\alpha_p$ ($\alpha_p \equiv \Delta V/\rho_{r,\rm pre}(t_p)$) and converted radiation obeying $d\tilde\rho_{r,\rm conv}/dN = -4\tilde\rho_{r,\rm conv} + (dI/dN)F(N)$ in $N = \ln a$.

**Exact Big-Bang-to-late-time $N=\ln a$ moment ODEs (fixing the early-time floor/divergence):** Rather than integrating backward in $t$ with an artificial $a \ge 10^{-12}$ floor (which caused $\chi(t)$ to diverge prior to $t_{\rm BB}$), we evolve the exact closed 7-variable RK4 system forward in $N = \ln a$ from $N_0 = \ln a_0$ ($a_0 = 10^{-6}$, deep in early radiation domination) using the exact analytic radiation-domination initial conditions $t_0 = a_0^2/(2\sqrt{C})$, $\chi_0 = v_w a_0/\sqrt{C}$, $M_{0,1,2,3} = 0$, $\tilde\rho_{r,\rm conv}=0$:
$$\frac{dt}{dN}=\frac{1}{H}, \quad \frac{d\chi}{dN}=\frac{v_w}{aH}, \quad \frac{dM_0}{dN}=\frac{\Gamma a^3}{H}, \quad \frac{dM_k}{dN}=\frac{k v_w M_{k-1}}{aH}\;(k=1,2,3), \quad I(N)=\frac{4\pi}{3}M_3(N),$$
where $M_k(t)\equiv\int_{t_{\rm BB}}^{t}\Gamma(t_n)a(t_n)^3[\chi(t)-\chi(t_n)]^k dt_n$. Bisection on $\ln\Gamma_{\rm tr}$ fixes $I(N=0) = I_p = 0.34$ exactly, after which time and comoving distance are shifted so $t(N=0)=0$ ($t_{\rm BB} = -t_p^{\rm raw} < 0$) and $\chi(N=0)=0$, and integration continues forward to $I \ge \max(I_p, I_s)$ (and beyond for post-$t_s$ survival integrals). Both `fvd_mc.cpp` (`Cosmo::init`) and `compute_fpbh.py` (`solve_bg_exact`) solve this identical system and agree to `<1e-6` on $(t_{\rm BB}, H_p, t_s, a_s, H_s, \tilde\rho_{r,s})$.

Islands are extracted at post-percolation slicing time $t_s$ defined by $I(t_s) = I_s$ (baseline $I_s = 4.6 \Rightarrow F \approx 0.01005 < F_c \approx 0.03$; sensitivity checked at $I_s = 3.5, 5.5$). The exact exclusion exponent for a comoving ball of radius $R$ staying in the false vacuum at $t_s$ is
$$I_{\rm excl}(R, t_s) = \frac{4\pi}{3}\int_{t_{\rm BB}}^{t_s} \Gamma(t_n) a(t_n)^3 \big[R + \chi(t_s)-\chi(t_n)\big]^3\,dt_n.$$

**Bounded-variance stratified Palm estimator (`mode=is`):** For each inscribed-radius stratum $[R_{\min}, R_{\max})$, bisection sets $R_0\in[0,R_{\min})$ such that $I_{\rm excl}(R_{\min},t_s)-I_{\rm excl}(R_0,t_s)=1.5$ (or $R_0=0$ if $I_{\rm excl}(R_{\min})\le 1.5$). Conditioning on $B(0,R_0)\subset \mathrm{FV}(t_s)$ leaves bubbles outside $B(0,R_0)$ strictly unconditioned in $R_0+r_b(t_n) < s \le \sqrt{3}R_{\rm box}+r_b(t_n)$. For each isolated connected FV component $C$ containing the origin (odd `M_loc` puts $(0,0,0)$ at the exact center of voxel `(M_loc/2)^3`; AABB-extended `near_b` captures diagonal grazers), the unbiased Palm estimator for comoving island density is computed in log space (`log10_n_density` stored directly alongside `n_density` with no $I_{\rm excl}>200$ cutoff):
$$\ln\hat{n}([R_{\min}, R_{\max})) = -I_{\rm excl}(R_0, t_s) + \ln\!\left(\frac{1}{n_{\rm samp}} \sum_{i=1}^{n_{\rm samp}} \frac{\mathbf{1}_{\text{isol}}(C_i)\,\mathbf{1}_{R_{\min}\le R_{\rm in}(C_i)<R_{\max}}}{V_{\rm core}(C_i, R_0)}\right),$$
where $V_{\rm core}(C,R_0)=\mathrm{vol}(\{x\in C: d(x)\ge R_0\})$ and $d(x)=\min_k(\|x-b_k\|-r_k)$, evaluated with a **1-Lipschitz adaptive octree** down to $h_{\min}=\max(\Delta x/256,\min(\Delta x/4,(R_{\min}-R_0)/3.5))$.

**Geometry & logarithmic shrinking-4-volume survival (eliminating underflow):** For each isolated cavity we measure $R_{\rm eq}=(3V/4\pi)^{1/3}$, horizon-normalized $H_s a_s R_{\rm eq}$ and $H_s a_s R_{\rm in}$, gyration-tensor semi-axes $(a,b,c)=\sqrt{5(\lambda_1,\lambda_2,\lambda_3)}$ ($b/a, c/a$), distinct boundary bubble count $N_{\rm nbr}$, and the exact shrinking-4-volume internal-nucleation survival **exponent** (stored directly in logarithmic form rather than exponentiated `exp(-I_int)`, completely avoiding IEEE-754 underflow):
$$I_{\rm int}(C;\Delta t) = (\Delta x)^3 \sum_{i\in C}\int_{t_s}^{\min(t_s+\Delta t,\,t_{\rm hit}(d_i))} \Gamma(t)\,a(t)^3\,dt, \qquad \ln P_{\rm surv}(\Delta t) = -I_{\rm int}(C;\Delta t),$$
dumped in `mc_islands_*.csv` at $\Delta t \in \{0.2, 0.5, 1.0, 1.5, 2.5, 4.0, 6.0, \infty\}\,H_V^{-1}$ (covering the longer $\Delta t_{\rm AH}/H_s$ collapse times when $H_s \approx 0.5\text{–}0.6$).

### 1.2 Stage 2: 1D Spherical GR + Quartic Scalar + Radiation + $\Gamma_\phi$ (`gr_fvd.cpp`)

We evolve the 10-variable Misner–Sharp / 3+1 spherical system $(R,U,\rho,v,B,\Gamma,K,\phi,\Pi,A)$ for metric $ds^2=-A(t,r)^2dt^2+B(t,r)^2dr^2+R(t,r)^2d\Omega^2$ in signature $(-,+,+,+)$, units $G=c=H_i=1$, $t_i=\frac{1}{2}$, $a_i=1$, $\rho_b(t_i)=3/(8\pi)$, with quartic scalar potential (`arXiv:2601.21878v2` Eq. 9, $V_T=0$):
$$V(\phi) = V_F\left[1 + \lambda x^2 - (2\lambda+4)x^3 + (\lambda+3)x^4\right], \qquad x \equiv \frac{\phi}{\phi_T}.$$
With orthonormal fluid+scalar stress components ($w=1/3$, $\phi_r\equiv\partial_r\phi/B$, $a_r\equiv\partial_r A/(AB)$),
$$E_{\rm fl} = \frac{1+wv^2}{1-v^2}\rho, \quad P_{r,\rm fl} = \frac{w+v^2}{1-v^2}\rho, \quad P_{t,\rm fl} = w\rho, \quad S_{r,\rm fl} = \frac{1+w}{1-v^2}\rho v,$$
$$E_{\rm sc} = \tfrac{1}{2}\Pi^2 + \tfrac{1}{2}\phi_r^2 + V, \quad P_{r,\rm sc} = \tfrac{1}{2}\Pi^2 + \tfrac{1}{2}\phi_r^2 - V, \quad P_{t,\rm sc} = \tfrac{1}{2}\Pi^2 - \tfrac{1}{2}\phi_r^2 - V, \quad S_{r,\rm sc} = -\Pi\phi_r,$$
and covariant scalar-to-radiation energy–momentum transfer $Q_\nu \equiv -\Gamma_\phi(u^\alpha\partial_\alpha\phi)\partial_\nu\phi$ obeying $\nabla^\mu T^{\rm (sc)}_{\mu\nu} = -Q_\nu$, $\nabla^\mu T^{\rm (fl)}_{\mu\nu} = +Q_\nu$:
$$u^\alpha\partial_\alpha\phi = \gamma_v(\Pi + v\phi_r), \qquad q_E = \Gamma_\phi(u\cdot\partial\phi)\Pi, \qquad q_r = -\Gamma_\phi(u\cdot\partial\phi)\phi_r.$$
The metric, scalar, and slicing equations match `2601.21878v2` Eqs. (18a–18i) identically at $A=1, \Gamma_\phi=0$:
$$\dot R = AU, \qquad \dot U = -A\!\left(\frac{1+U^2-\Gamma^2}{2R} + 4\pi R P_{r,\rm tot}\right) + \Gamma\frac{A'}{B}, \qquad \dot B = -AB\!\left(K+\frac{2U}{R}\right),$$
$$\dot\Gamma = 4\pi A R S_{r,\rm tot} + U\frac{A'}{B}, \qquad \dot K = -\nabla_B^2 A + A\!\left[\left(K+\frac{2U}{R}\right)^2 + \frac{2U^2}{R^2} + 4\pi(E_{\rm tot}+P_{r,\rm tot}+2P_{t,\rm tot})\right],$$
$$\dot\phi = A\Pi, \qquad \dot\Pi = A\!\left[K\Pi + \nabla_B^2\phi + a_r\phi_r - V'(\phi) - \Gamma_\phi(u\cdot\partial\phi)\right], \qquad \dot A = \begin{cases}0 & \text{geodesic (`slicing=0`)},\\ -n_{\rm BM}A(K-K_b) & \text{$1+\log$ (`slicing=1`)}.\end{cases}$$

**Non-singular Valencia HRSC fluid upgrade (`fluid_hrsc=1` default), $\mathcal{C}_2$ constraint damping & AMR origin fix:** In strong supercooling ($\alpha_{\rm sc}=10\text{–}100$), imploding 100:1 fluid shells form relativistic shocks near $r=0$ where centered primitive FD on $(\rho,v)$ produced cell-by-cell sawtooth instabilities. Furthermore, evolving $(R^2 B E_{\rm fl}, R^2 B S_{r,\rm fl})$ and dividing cell-0 flux differences by $R_0^2\Delta r = \frac{1}{4}B^2\Delta r^3$ instead of the exact spherical cell volume $\int_0^{\Delta r}R^2 dr = \frac{1}{3}B^2\Delta r^3$ introduced a $\Delta r$-independent $O(1)$ origin geometry error and broke the $O(1/r)$ pressure cancellation whenever $R' \ne B\Gamma$. We therefore discretize the **non-singular** $(B E_{\rm fl}, B S_{r,\rm fl})$ Valencia flux-difference form using 5th-order Shu–Osher finite-difference WENO5-Z flux splitting with Local Lax–Friedrichs (LLF) speeds (exact at $r=0$, since $P_{r,\rm fl} - P_{t,\rm fl} = v S_{r,\rm fl} = O(r^2)$ cancels the $1/R$ pressure singularity analytically; symbolically verified to zero residual against $\nabla^\mu T^{\rm (fl)}_{\mu\nu} = +Q_\nu$):
$$\partial_t(B E_{\rm fl}) + \partial_r(A S_{r,\rm fl}) = A B\!\left[\left(K+\frac{2U}{R}\right)P_{r,\rm fl} - \frac{2U}{R}(E_{\rm fl}+P_{t,\rm fl}) - \frac{2\Gamma}{R} S_{r,\rm fl} - a_r S_{r,\rm fl} + q_E\right],$$
$$\partial_t(B S_{r,\rm fl}) + \partial_r(A P_{r,\rm fl}) = A B\!\left[K S_{r,\rm fl} - \frac{2\Gamma}{R} v S_{r,\rm fl} - a_r E_{\rm fl} + q_r\right],$$
with closed-form quadratic primitive recovery for $(\rho, v)$ at every RK4 substep. In addition, under free-evolution $1+\log$ slicing, defining $\mathcal{C}_1 \equiv R' - B\Gamma$ and the momentum-constraint residual $\mathcal{C}_2 \equiv U' + B\Gamma(K + 2U/R) - 4\pi B R S_{r,\rm tot}$, the origin mode $\epsilon \equiv R_1/B_0 - 1$, $\Delta_0 \equiv K_0 + 3U_1/R_1$ obeys $\dot\epsilon = A_0\Delta_0$ and $\dot\Delta_0 \supset -(3 A''_0/B_0^2)\epsilon$, which grows whenever $A''_0 < 0$ (every oscillon expansion half-cycle). Adding the covariant momentum-constraint damping term $-\kappa_K w_{\rm out} w_{\rm core} A (\Gamma/B)\mathcal{C}_2$ to $\dot K$ (auto default $\kappa_K = 6.0$ for `slicing!=0`, $0.0$ for `slicing=0`; smooth outer taper $w_{\rm out}$ for $r > 0.9 r_{\max}$ and smooth core taper $w_{\rm core} = \min(1,A)^4 / [1 + 0.04(K - K_{\rm bg})^2]$ so damping shuts off inside collapsing cores) preserves the exact gauge wave speeds $\pm\sqrt{n_{\rm BM} A}/B$ (characteristic polynomial $\lambda^2(\lambda + A\Gamma^2\kappa_K)(B^2\lambda^2 + n_{\rm BM} A k^2)/B^2$) and suppresses the late-time origin constraint drift by $2\text{–}3.5$ orders of magnitude (Section 2.1.1). Finally, in Berger–Oliger AMR (`regrid` and `restrict_to_parent`), we fixed an origin bug where restriction started at base index `jb = 2` (leaving the two innermost base cells unrestricted under `max_refine >= 2`) by snapping near-origin patches to `p0 = 0` and restricting from `jb = 0` whenever `fine.i0 == 0`. Near and below threshold ($r_i \le 0.40$–$0.55$), geodesic observers focus into a coordinate caustic at $r=0$ upon first bounce, so we evolve near- and sub-threshold runs using caustic-avoiding $1+\log$ slicing (`slicing=1, n_bm=0.5`, uniform $N=3000$, verified at $N=6000$ and `max_refine=2`).

- **Initial data & AH classification:** `init_mode=0` reproduces `2601.21878v2` Eq. (23); `init_mode=1` keeps $\rho>0$ everywhere at arbitrary $\alpha_{\rm sc}\equiv V_F/(\rho_b-V_F)$ via $\rho=\rho_{\rm pre}+(\rho_b-\rho_{\rm pre})\frac{1}{2}[1+\tanh((r-r_i)/l_w)]$, solves the Hamiltonian constraint for $\Gamma(r)$ by RK4, and sets $K=-2-1/\Gamma$. Misner–Sharp mass $M=\frac{1}{2}R(1+U^2-\Gamma^2)$, null expansions $\Theta^\pm=(\sqrt{2}/R)(U\pm\Gamma)$, Hamiltonian residual $\mathcal{H}\equiv M'-4\pi R^2 B(\Gamma E_{\rm tot}+US_{r,\rm tot})$, and `2601.21878v2` Eq. (51b) norm $\|\mathcal{H}\|_2$. Apparent horizon (AH) is classified at first outermost $\Theta^+\le 0$ as **Type B** if $\Gamma_{\rm AH}\le 0.05$ or a throat ($\Gamma\le 0$) exists at $r_{\rm throat}\le r_{\rm AH}+2\Delta r$ or $|\Theta^-_{\rm AH}|<0.05\,\text{scale}$, **Type A** otherwise, or **Dispersal**.

### 1.3 Stage 3: Log-Space PBH Mass Function, Redshifting & Literature Proxies (`compute_fpbh.py`)

Using log-space stratum densities $\ln n_{\rm st}$ (`log10_n_density`), conditional island ensembles (`mc_islands_*.csv`), and the filtered GR collapse map ($R_p \mapsto \{\text{outcome}, M_{\rm PBH}/M_{H,s}=2M_{\rm AH}, \Delta t_{{\rm AH},H_s}\}$; rejecting rows with $2M_{\rm AH}/R_{\rm AH}\notin[0.95,1.05]$ or $\|\mathcal{H}\|_2/\|M'\|_2>0.6$), we sum strictly in log space using `logsumexp` with **no `lp < -600` discard cut**:
$$\ln\beta_s = \operatorname{logsumexp}_{{\rm st},\,i\in{\rm st}}\!\left[\ln\!\left(\frac{4\pi}{3(a_s H_s)^3}\right) + \ln n_{\rm st} + \ln\frac{w_i}{\sum_j w_j} - I_{\rm int}\!\left(C_i;\,\frac{\Delta t_{{\rm AH},i}}{H_s}\right) + \ln\frac{M_{{\rm PBH},i}}{M_{H,s}}\right].$$
Notice the explicit unit conversion $\Delta t_{H_V} = \Delta t_{{\rm AH},H_s} / H_s$ from Stage 2's $H_i = H_s = 1$ units into Stage 1's $H_V = 1$ units. When 0 cavities satisfy a criterion, `compute_fpbh.py` outputs `nan` (`none sampled`) rather than a `-999` placeholder. We report effective sample sizes for both prescriptions (`ESS_b` for `R_eq`, `ESS_b_Rin` and `n_coll_Rin` for `R_in`), `top1_frac`, mass-weighted $\langle\mathrm{stratum}\rangle$, $\langle R_{\rm eq}/R_{\rm in}\rangle$, $\langle c/a\rangle$, `frac_lt10vox`, `frac_ca0`, and $\sum_{\rm st} n_{\rm st}\langle V_{\rm com}\rangle / F_{\rm exact}$. Common reference epoch $t_{\rm ref}=10\,t_s$ in radiation domination yields $\log_{10}\beta_{\rm ref}=\log_{10}\beta_s+0.500$, and entropy conservation ($g_{*,\rho}=g_{*,s}=106.75$, $\Omega_{\rm DM}h^2=0.1200$, $s_0=2891.2\text{ cm}^{-3}$) gives $f_{\rm PBH}=\beta_s T_{\rm reh}/\beta_{\rm eq}$ with $\beta_{\rm eq}=5.8315\times 10^{-10}\text{ GeV}$ ($\log_{10}(f_{\rm PBH}/\beta_s)=+15.2342$ at $T_{\rm reh}=10^6\text{ GeV}$, $+11.2342$ at $100\text{ GeV}$).

**Literature comparison formulas (recomputed with vacuum conversion and explicit $v_w$):**
1. **Hashino et al. (`2501.11040`):** Thin-wall Type B criterion $t_H/t_V=1.25 \Rightarrow R_{c,pH}=\sqrt{1.25}\,[(1+\alpha_p)/\alpha_p]^{1/4}$, evaluated via exact coupled-background FLRW past-light-cone spherical exclusion $\beta_{\rm Hash}(I)=\frac{4\pi}{3}(1.25)\exp[-I_{\rm excl}(R_c, t(I); v_w)]$ at both $I_p=0.34$ and $I_s=4.6$. *Caveat:* `2501.11040` Eq. (28) integrates a fixed comoving ball $R_{\rm com}^3$ up to $t_V$ rather than the past-light-cone $(R+\Delta\chi)^3$. Because vacuum conversion lowers $a_s H_s$ from $1.7\text{–}2.6$ to $0.91\text{–}0.94$, a horizon-sized sphere at $t_s$ has comoving radius $R_{\rm com} = R_{c,pH}/(a_s H_s) \approx 1.2$, pushing `Hashino(I_s)` down sharply to $-233\text{ to }-578$.
2. **FGJ-inspired heuristic proxy (`2503.01962v2` Eqs. 18, 25):** Translating $\delta_c^{(C)}\in[0.40,0.67] \iff \delta_c^{(F)}\simeq 10\,\delta_c^{(C)}\in[4.0,6.7]$ into a delay $\Delta t_d=\frac{1}{4H_V}\ln(1+\delta_c^{(F)})$ past percolation ($I_{\rm FGJ}=0.34\,e^{\beta\Delta t_d}$) yields $\beta_{\rm FGJ}^{\rm heur}=\exp[-I_{\rm excl}^{\rm dS}(H_V^{-1}; I_{\rm FGJ})]$. *Caveat:* Heuristic translation, NOT a verbatim formula of `2503.01962v2`.

---

## 2. Verification & Convergence

![GR convergence, AMR/slicing invariance, and Gamma_phi Type A to B flip](figures/fig1_gr_convergence_and_gphi.png)

### 2.1 Stage 2 Fixed-Grid 4th-Order Convergence & Near-Threshold Verification (`gr_conv.csv`)

Benchmark `2601.21878v2` Type B case ($V_F=5\times10^{-5}, \phi_T=0.1, \lambda=20, r_i=10, r_{\max}=50, l_w=1$, geodesic slicing, $\Gamma_\phi=0$):

| $N$ | Outcome | $t_{\rm AH}$ | $M_{\rm AH}$ | $2M_{\rm AH}/R_{\rm AH}$ | $\|\mathcal{H}\|_2$ ($t_{\rm end}$) | Conv. Order | $\|\mathcal{H}\|_2/\|M'\|_2$ |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 2500 | TypeB | 82.65 | 60.2775 | 1.0000018 | $9.195\times 10^{-3}$ | — | $2.502\times 10^{-3}$ |
| 3500 | TypeB | 82.60 | 60.2207 | 1.0000004 | $2.129\times 10^{-3}$ | **4.35** | $6.863\times 10^{-4}$ |
| 5000 | TypeB | 82.60 | 60.2564 | 1.0000000 | $4.399\times 10^{-4}$ | **4.42** | $1.695\times 10^{-4}$ |
| 7000 | TypeB | 82.60 | 60.2560 | 1.0000001 | $9.789\times 10^{-5}$ | **4.47** | $4.463\times 10^{-5}$ |
| 10000 | TypeB | 82.60 | 60.2566 | 1.0000001 | $1.977\times 10^{-5}$ | **4.48** | $1.077\times 10^{-5}$ |

With the non-singular $(B E_{\rm fl}, B S_{r,\rm fl})$ Shu–Osher WENO5-Z + LLF fluid solver (`fluid_hrsc=1`), smooth convergence on the same benchmark is preserved identically (`c2601_hrsc_N{2500,3500,5000}` in `gr_conv.csv`): $N=2500 \to 3500 \to 5000$ gives $\|\mathcal{H}\|_2 = 9.185\times10^{-3} \to 2.137\times10^{-3} \to 4.410\times10^{-4}$ (order **4.33–4.43**, $2M_{\rm AH}/R_{\rm AH} = 1.0000013 \to 1.0000005$).

**Near-threshold $\alpha_{\rm sc}=100$ grid convergence ($N=3000$ vs $N=6000$, `fluid_hrsc=1`, $1+\log$ $n_{\rm BM}=0.5$; `gr_supercooled.csv` & `gr_conv.csv`):**

| $r_i$ | $N=3000$ outcome | $t_{\rm AH}$ ($3000\to 6000$) | $r_{\rm AH}$ ($6000$, cells) | $M_{\rm AH}/M_H$ ($3000\to 6000$) | $2M_{\rm AH}/R_{\rm AH}$ ($6000$) | $\|\mathcal{H}\|_2/\|M'\|_2$ ($6000$) |
|---:|:---|---:|---:|---:|---:|---:|
| 0.20 | Dispersal ($t=20\to 8$) | ($\min\Gamma$: $0.93431\to 0.93429$) | — | — | — | $8.30\times 10^{-5}$ |
| 0.25 | Dispersal ($t=20\to 8$) | ($\min\Gamma$: $0.88780\to 0.88779$) | — | — | — | $1.28\times 10^{-4}$ |
| 0.30 | Dispersal ($t=20\to 8$) | ($\min\Gamma$: $0.79475\to 0.79473$) | — | — | — | $1.58\times 10^{-4}$ |
| 0.31 | TypeA | $1.5395 \to 1.5404$ | 0.0103 (10.3)* | $0.0757 \to 0.0767$* ($+1.4\%$) | 1.000137* | $2.66\times 10^{-2}$* |
| 0.32 | TypeA | $1.5305 \to 1.5305$ | 0.0420 (42.0) | $0.2612 \to 0.2598$ ($-0.5\%$) | 1.000011 | $6.78\times 10^{-5}$ |
| 0.35 | TypeA | $1.1471 \to 1.1471$ | 0.0436 (43.6) | $0.2076 \to 0.2058$ ($-0.9\%$) | 1.000002 | $5.94\times 10^{-5}$ |
| 0.40 | TypeA | $1.0635\text{ (geod.)} \to 1.0364$ | 0.0265 (26.5) | $0.1252\text{ (geod.)} \to 0.1398$ | 1.000003 | $6.83\times 10^{-5}$ |

*\*For the borderline $r_i=0.31$ case at $N=6000$, both default $\kappa_K=6$ (`c6k_a100_r0.31`: $t_{\rm AH}=1.5404, 2M/R=1.00385, M_{\rm AH}/M_H=0.0497, H_{2,\rm rel}=7.28\times 10^{-2}$) and $\kappa_K=0$ (`c6k_a100_r0.31k0`, shown in the table: $t_{\rm AH}=1.5404, r_{\rm AH}=0.01027, M_{\rm AH}/M_H=0.0767, 2M/R=1.00014, H_{2,\rm rel}=2.66\times 10^{-2}$), as well as Berger–Oliger AMR `max_refine=2` (`ind_r31_ref2`: $t_{\rm AH}=1.5404, r_{\rm AH}=0.01018$ [$10.2\,\Delta r_{\rm fine}$], $M_{\rm AH}/M_H=0.0763, 2M/R=1.00087, H_{2,\rm rel}=3.44\times 10^{-2}$), confirm resolved Type A horizon formation at $t_{\rm AH}=1.5404$ well away from the origin. With physical scalar damping $\Gamma_\phi=0.5$ (`d_a100g05_r*` in `gr_conv.csv`), $r_i=0.20, 0.25, 0.30$ all trigger automatic finite-time Dispersal exit ($t_{\rm end}=5.19, 5.13, 4.10$), while $r_i=0.32, 0.35, 0.40, 0.45$ cleanly collapse as Type A ($r_i=0.32$: $t_{\rm AH}=1.517, M_{\rm AH}/M_H=0.2864, 2M/R=1.000046, H_{2,\rm rel}=6.82\times 10^{-5}$; $r_i=0.35$: $1.1435, 0.2075, 1.000034, 5.91\times 10^{-5}$).*

#### 2.1.1 Stopping-Time-Independent $\alpha_{\rm sc}=100$ Dispersal & Origin-Constraint Audit (`gr_origin_audit.csv`, `gr_dispersal_trace.csv`)

![Origin constraint audit and stopping-time-independent dispersal for alpha_sc=100](figures/fig4_origin_audit_and_dispersal.png)

In an earlier version of `gr_fvd.cpp` using the $(R^2 B E_{\rm fl}, R^2 B S_{r,\rm fl})$ cell-center discretization without $\mathcal{C}_2$ constraint damping or origin AMR restriction, evolving $r_i=0.15, 0.20, 0.25$ past $t=3.5\text{–}5.0$ produced apparent horizons at $r_{\rm AH} \approx 0.5\text{–}1.5\,\Delta r$ (`orig_*` rows below). Diagnostic radial profiles and time traces (`gr_origin_audit.csv`, `gr_dispersal_trace.csv`, Figure 4a) establish that those late-time near-origin horizons were purely numerical: (i) the cell-0 volume mismatch ($R_0^2\Delta r = \frac{1}{4}B^2\Delta r^3$ vs $\frac{1}{3}B^2\Delta r^3$) seeded an $O(1)$ error that drove $|R'-B\Gamma|/B$ past unity (coordinate shell-crossing near $r=0$) during $1+\log$ oscillon bounces even while global $\|\mathcal{H}\|_2/\|M'\|_2$ remained $\sim 10^{-5}$; (ii) the spurious horizon tracked $1.5\,\Delta r$ as $N$ doubled ($r_{\rm AH}=0.00298 \to 0.00148$, moving earlier from $t=4.32$ to $3.68$ with unphysical $\Gamma_{\rm AH}=8.66, U_{\rm AH}=-8.67$ at $N=6000$); and (iii) leaving `jb=0,1` unrestricted under `max_refine=2` triggered the same $1.49\,\Delta r_{\rm fine}$ artifact at $t=3.64$.

Replacing the fluid discretization with the exact-at-origin $(B E_{\rm fl}, B S_{r,\rm fl})$ WENO5-Z + LLF scheme, adding $\mathcal{C}_2$ damping under $1+\log$ slicing, and fixing AMR origin restriction completely eliminates all late-time origin artifacts and establishes dispersal for **$r_i \le 0.30$** independently of stopping time (Figure 4b):

| Solver | Tag | $r_i$ | Grid / Setup | $\Gamma_\phi$ | Outcome | $t_{\rm end}$ ($t_{\rm end}/t_H$) | $r_{\rm AH}/\Delta r$ | $\min\Gamma$ | $\|\mathcal{H}\|_2/\|M'\|_2$ |
|:---|:---|---:|:---|---:|:---|---:|---:|---:|---:|
| Original FV | `orig_r15_3k` | 0.15 | $N=3000$ | 0.0 | Spurious TypeA | 6.85 | 0.50 ($2M/R=17.7$) | 0.468 | $1.00$ ($H_2=2.8\times 10^{63}$) |
| Original FV | `orig_r20_3k` | 0.20 | $N=3000$ | 0.0 | Spurious TypeA | 5.81 | 1.49 | 0.569 | $5.90\times 10^{-3}$ |
| Original FV | `orig_r25_1500` | 0.25 | $N=1500$ | 0.0 | Spurious TypeA | 2.57 | 0.50 ($2M/R=153$) | 0.888 | $1.00$ ($H_2=6.1\times 10^{50}$) |
| Original FV | `orig_r25_3k` | 0.25 | $N=3000$ | 0.0 | Spurious TypeA | 4.32 | 1.49 | 0.543 | $8.28\times 10^{-3}$ |
| Original FV | `orig_r25_6k` | 0.25 | $N=6000$ | 0.0 | Spurious TypeA | 3.68 | 1.48 ($\Gamma_{\rm AH}=8.66$) | 0.888 | $1.42\times 10^{-1}$ |
| Original FV | `orig_r25_ref2` | 0.25 | $N=3000$, AMR $2\times$ | 0.0 | Spurious TypeA | 3.64 | 1.49 | 0.622 | $1.59\times 10^{-3}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `sc_a100_r0.15` | 0.15 | $N=3000$ | 0.0 | **Dispersal** | **15.00** (1333) | — | 0.9657 | $6.66\times 10^{-5}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `sc_a100_r0.20` | 0.20 | $N=3000$ | 0.0 | **Dispersal** | **20.00** (1000) | — | 0.9343 | $1.38\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `sc_a100_r0.25` | 0.25 | $N=3000$ | 0.0 | **Dispersal** | **20.00** (640) | — | 0.8878 | $2.13\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `sc_a100_r0.30` | 0.30 | $N=3000$ | 0.0 | **Dispersal** | **20.00** (444) | — | 0.7947 | $2.87\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `c6k_a100_r0.25` | 0.25 | $N=6000$ | 0.0 | **Dispersal** | **8.00** (256) | — | 0.8878 | $1.28\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `c6k_a100_r0.30` | 0.30 | $N=6000$ | 0.0 | **Dispersal** | **8.00** (178) | — | 0.7947 | $1.58\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `amr2_a100_r0.25` | 0.25 | $N=3000$, AMR $2\times$ | 0.0 | **Dispersal** | **12.00** (384) | — | 0.8878 | $1.43\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `amr2_a100_r0.30` | 0.30 | $N=3000$, AMR $2\times$ | 0.0 | **Dispersal** | **12.00** (267) | — | 0.7947 | $2.13\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `d_a100g05_r0.20` | 0.20 | $N=3000$ | 0.5 | **Dispersal (auto)** | **5.19** (260) | — | 0.9368 | $6.93\times 10^{-5}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `d_a100g05_r0.25` | 0.25 | $N=3000$ | 0.5 | **Dispersal (auto)** | **5.13** (164) | — | 0.8892 | $1.09\times 10^{-4}$ |
| **Upgraded FD+$\mathcal{C}_2$** | `d_a100g05_r0.30` | 0.30 | $N=3000$ | 0.5 | **Dispersal (auto)** | **4.10** (91) | — | 0.7921 | $1.23\times 10^{-4}$ |
| **Upgraded FD ($\kappa_K=0$)** | `ind_r20_k0_3k` | 0.20 | $N=3000$, no damping | 0.0 | **Dispersal** | **12.00** (600) | — | 0.9343 | $2.26\times 10^{-4}$ |
| **Upgraded FD ($\kappa_K=0$)** | `ind_r25_k0_g05` | 0.25 | $N=3000$, no damping | 0.5 | **Dispersal (auto)** | **5.14** (165) | — | 0.8892 | $1.67\times 10^{-4}$ |
| **Upgraded FD ($\kappa_K=0$)** | `ind_r25_k0_g05_6k` | 0.25 | $N=6000$, no damping | 0.5 | **Dispersal (auto)** | **5.14** (165) | — | 0.8893 | $1.64\times 10^{-4}$ |
| **Upgraded ($n_{\rm BM}=1$)** | `ind_r25_nbm1` | 0.25 | $N=3000$, harmonic | 0.0 | **Dispersal** | **12.00** (384) | — | 0.8889 | $1.63\times 10^{-4}$ |
| **Upgraded ($n_{\rm BM}=1$)** | `ind_r30_nbm1` | 0.30 | $N=3000$, harmonic | 0.0 | **Dispersal** | **12.00** (267) | — | 0.7904 | $2.35\times 10^{-4}$ |
| **Upgraded ($n_{\rm BM}=2$)** | `ind_r25_nbm2` | 0.25 | $N=3000$, $1+\log$ $n=2$ | 0.0 | **Dispersal** | **12.00** (384) | — | 0.8898 | $7.26\times 10^{-4}$ |
| **Upgraded (AMR $4\times$)** | `ind_r25_ref4` | 0.25 | $N=3000$, AMR $4\times$ | 0.0 | **Dispersal** | **8.00** (256) | — | 0.8878 | $1.24\times 10^{-4}$ |
| **Upgraded (bisection)** | `ind_r305_3k` | 0.305 | $N=3000$ | 0.0 | **Dispersal** | **12.00** (258) | — | 0.7812 | $2.32\times 10^{-4}$ |

Across $r_i \in \{0.15, 0.20, 0.25, 0.30\}$, peak local excess compactness $\max_{r<2}(2\delta M/R)$ decays monotonically to $0.011\text{–}0.025$ (two orders of magnitude below the horizon threshold $1$), $\min_r\Gamma(t) \to 0.99$, $\min_r(U+\Gamma)\to 1.00$, and $\rho(0,t)/\rho_b(t)\to 1.07\text{–}1.10$ as the radiation shell disperses and only a weak sub-critical scalar oscillon ($m_{\rm TV}\approx 30.7\,H_i$, total scalar energy $E_\phi\le 0.021$) remains at $\Gamma_\phi=0$. Adding even weak physical damping $\Gamma_\phi=0.5$ ($\Gamma_\phi/m_{\rm TV} \approx 0.016$) dissipates the residual oscillon and triggers automatic finite-time Dispersal exit at $t=4.10\text{–}5.19$ (well before `tmax=10`). The final seven rows further confirm complete independence from the damping term ($\kappa_K=0$ still gives clean dispersal through $t=12$ for $r_i=0.20$ and automatic exit at $t=5.14$ for $r_i=0.25, \Gamma_\phi=0.5$), slicing gauge (harmonic $n_{\rm BM}=1.0$ and standard $1+\log$ $n_{\rm BM}=2.0$ both disperse through $t=12$), high origin resolution (`max_refine=4`, $\Delta r_{\rm fine}=0.0005$, 6-digit match in $\min\Gamma=0.887792$), and critical-window bisection ($r_i=0.305$ disperses through $t=12$, narrowing the critical bracket to $r_c\in(0.305, 0.310]$).

### 2.2 Stage 2 Berger–Oliger AMR Convergence (`N_base=500, alpha_sc=10, r_i=1.2`)

| Case | `max_ref` | Outcome | $t_{\rm AH}$ | $M_{\rm AH}$ | $M_{\rm AH}/M_H$ | $\|\mathcal{H}\|_2/\|M'\|_2$ | Wall (s) |
|:---|---:|:---|---:|---:|---:|---:|---:|
| $\phi_T=0.05,\lambda=4$ | 1 | TypeA | 3.895 | 1.0549 | 1.4652 | $2.458\times 10^{0}$ | 0.10 |
| $\phi_T=0.05,\lambda=4$ | 4 | TypeB | 2.453 | 1.0430 | 1.4486 | $2.712\times 10^{-1}$ | 0.14 |
| $\phi_T=0.05,\lambda=4$ | 8 | TypeB | 2.124 | 1.0401 | 1.4446 | $1.960\times 10^{-1}$ | 0.24 |
| $\phi_T=0.05,\lambda=4$ | 16 | TypeB | 2.040 | 1.0235 | 1.4215 | $1.505\times 10^{-1}$ | 0.54 |
| $\phi_T=0.05,\lambda=4$ | 32 | TypeB | 2.075 | 1.0187 | 1.4149 | $1.353\times 10^{-1}$ | 1.54 |
| $\phi_T=0.10,\lambda=20$ | 4 | TypeB | 1.844 | 1.2822 | 1.7809 | $1.607\times 10^{-1}$ | 0.10 |
| $\phi_T=0.10,\lambda=20$ | 32 | TypeB | 1.844 | 1.2824 | 1.7811 | $1.586\times 10^{-1}$ | 1.35 |

Between `16x` and `32x`, $M_{\rm AH}$ shifts by $-0.468\%$ ($\phi_T=0.05$) and $+0.006\%$ ($\phi_T=0.10$).

### 2.3 Slicing / Gauge Invariance & Initial-Data Cross-Check (`gr_conv.csv`)

| Test | Tag | Slicing | $A_{\max}$ | $t_{\rm AH}$ | $M_{\rm AH}$ | $\Delta M_{\rm AH}$ vs ref | $\|\mathcal{H}\|_2/\|M'\|_2$ |
|:---|:---|:---|---:|---:|---:|---:|---:|
| `2601.21878v2` $V_F=5\times10^{-5}$ ($N=3500$) | `sl_2601_g0` | geodesic | 1.00 | 82.600 | 60.2207 | ref | $6.863\times 10^{-4}$ |
| `2601.21878v2` $V_F=5\times10^{-5}$ ($N=3500$) | `sl_2601_s05` | $1+\log, n=0.5$ | 2.08 | 63.600 | 60.4058 | $+0.31\%$ | $9.505\times 10^{-4}$ |
| `2601.21878v2` $V_F=5\times10^{-5}$ ($N=3500$) | `sl_2601_s10` | $1+\log, n=1.0$ | 3.07 | 55.600 | 60.5774 | $+0.59\%$ | $6.775\times 10^{-4}$ |
| SC $\alpha=10,\phi_T=0.1,\lambda=20$ ($N=2500$) | `sl_sc_g0` | geodesic | 1.00 | 1.844 | 1.2846 | ref | $7.939\times 10^{-3}$ |
| SC $\alpha=10,\phi_T=0.1,\lambda=20$ ($N=2500$) | `sl_sc_s05` | $1+\log, n=0.5$ | 2.33 | 1.529 | 1.2919 | $+0.57\%$ | $1.924\times 10^{-2}$ |
| SC $\alpha=10,\phi_T=0.1,\lambda=20$ ($N=2500$) | `sl_sc_s10` | $1+\log, n=1.0$ | 4.05 | 1.368 | 1.2847 | $+0.01\%$ | $5.489\times 10^{-2}$ |

Allowing for discrete `diag_every` sampling of $t_{\rm AH}$, slicing invariance in $M_{\rm AH}$ holds to **`~0.6–1.5%`** despite $-25.8\%$ to $-32.7\%$ shifts in $t_{\rm AH}$. `init_mode=0` vs `init_mode=1` at $\alpha_{\rm sc}=1, \phi_T=0.02, \lambda=4$ ($N=2500$) agrees within $-0.44\%, +2.62\%, +0.10\%$ in $M_{\rm AH}$ at $r_i=0.7, 1.0, 1.3$.

### 2.4 Stage 1 Box Validation & Octree Convergence with Vacuum Conversion (`mc_box_val.csv`, `mc_is_conv.csv`)

![Octree Palm MC convergence and multi-bubble cavity geometry](figures/fig2_mc_geometry_and_conv.png)

**Periodic unconditioned box vs octree Palm IS (`mc_box_val.csv`, `vac_conv=1`, $\alpha_p=100, I_s=4.6$):**

| $\beta/H_V$ | Quantity | Box (`mode=box`) | Analytic / Octree IS (`mode=is`) | Tension ($z$) |
|---:|:---|---:|---:|---:|
| 5.0 | $F(t_s)$ (`L=6, M=120, n=16`) | $0.00960 \pm 0.00097$ | $0.01005$ (exact; dS $=0.01359$) | **$-0.47\sigma$** |
| 5.0 | $n([0.05,0.15))$ | $0.1539 \pm 0.0120$ | $0.2797 \pm 0.0211$ | *(box drops $n_v<8$)* |
| 5.0 | $n([0.15,0.25))$ | $2.89\times10^{-4}\pm 2.80\times10^{-4}$ (1 cnt) | $8.71\times10^{-4}\pm 5.57\times10^{-5}$ | $-2.0\sigma$ *(1 count)* |
| 3.0 | $F(t_s)$ (`L=8, M=120, n=12`) | $0.01071 \pm 0.00110$ | $0.01005$ (exact; dS $=0.01530$) | **$+0.60\sigma$** |
| 3.0 | $n([0.05,0.15))$ | $0.0994 \pm 0.0052$ | $0.2776 \pm 0.0263$ | *(box drops $n_v<8$)* |
| 3.0 | $n([0.15,0.25))$ | $5.21\times10^{-3}\pm 1.06\times10^{-3}$ (32 cnt) | $8.12\times10^{-3}\pm 4.50\times10^{-4}$ | $-2.5\sigma$ *(voxel-center $R_{\rm in}$ shift)* |

Notice that `F_emp` cleanly matches `F_exact = 0.01005` (`-0.47σ` and `+0.60σ`) and cleanly rejects the uncoupled de Sitter value (`0.01359` and `0.01530`, $>4\sigma$ away).

**Octree Palm IS convergence (`mc_is_conv.csv`, `vac_conv=1`, $\beta/H_V=3.0, \alpha_p=100, I_s=4.6$, edges `0.10, 0.20, 0.30, 0.40`):**

| `n_samp` | `M_loc` | `R_pad` | St 0 $n$ (`ESS`, $f_{\rm isol}$) | St 0 $n/f_{\rm isol}$ | St 1 $n$ (`ESS`, $f_{\rm isol}$) | St 1 $n/f_{\rm isol}$ | St 2 $n$ (`ESS`, $f_{\rm isol}$) | St 2 $n/f_{\rm isol}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 41 | 5.5 | $5.507\times10^{-2}$ (63, 0.837) | $6.582\times10^{-2}$ | $3.150\times10^{-4}$ (74, 0.770) | $4.091\times10^{-4}$ | $3.537\times10^{-9}$ (90, 0.743) | $4.758\times10^{-9}$ |
| 800 | 41 | 5.5 | $5.135\times10^{-2}$ (172, 0.813) | $6.320\times10^{-2}$ | $3.409\times10^{-4}$ (202, 0.763) | $4.471\times10^{-4}$ | $3.449\times10^{-9}$ (208, 0.716) | $4.815\times10^{-9}$ |
| 2400 | 41 | 5.5 | $5.168\times10^{-2}$ (471, 0.806) | $6.410\times10^{-2}$ | $3.158\times10^{-4}$ (627, 0.759) | $4.162\times10^{-4}$ | $3.461\times10^{-9}$ (640, 0.734) | $4.714\times10^{-9}$ |
| 800 | 31 | 5.5 | $5.847\times10^{-2}$ (189, 0.915) | $6.391\times10^{-2}$ | $3.724\times10^{-4}$ (232, 0.870) | $4.281\times10^{-4}$ | $4.063\times10^{-9}$ (259, 0.855) | $4.752\times10^{-9}$ |
| 800 | 51 | 5.5 | $4.558\times10^{-2}$ (165, 0.735) | $6.201\times10^{-2}$ | $2.940\times10^{-4}$ (187, 0.693) | $4.246\times10^{-4}$ | $3.087\times10^{-9}$ (188, 0.636) | $4.852\times10^{-9}$ |
| 800 | 41 | 7.0 | $5.741\times10^{-2}$ (157, 0.955) | $6.011\times10^{-2}$ | $3.651\times10^{-4}$ (280, 0.961) | $3.798\times10^{-4}$ | $4.432\times10^{-9}$ (287, 0.963) | $4.604\times10^{-9}$ |

`n/f_isol` agrees within **1–5%** across `n_samp=300, 800, 2400` and `M_loc=31, 41, 51` (and within 2–9% at `R_pad=7.0`, where `f_isol` reaches `0.955–0.963`; production runs use `R_pad=6.5–8.0` and `M_loc=41–51`).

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

In supercooled $\alpha_{\rm sc}=10, \phi_T=0.05, \lambda=4$, `scg_r0.50_g30.0` ($M_{\rm AH}/M_H=0.5903, 2M/R=1.00008, \|\mathcal{H}\|_2/\|M'\|_2=1.79\times10^{-5}$) and `scg_r0.65_g30.0` ($0.8520, 1.000006, 2.42\times10^{-4}$) now cleanly collapse as Type A under `fluid_hrsc=1`; at $r_i=0.80$ and $1.20$, $M_{\rm AH}/M_H$ peaks near $\Gamma_\phi/H_i=5\text{–}10$ and declines at $\Gamma_\phi/H_i=30$ ($0.873\to 1.000\to 0.949$ at $r_i=0.80$; $1.441\to 1.471\to 1.324$ at $r_i=1.20$).

### 3.3 Supercooled Collapse Thresholds Showing Both Dispersal and Collapse (`gr_thresholds.csv`, `init_mode=1`, filtered)

Every $\alpha_{\rm sc}$ series now has valid runs establishing **both** a maximum dispersing radius $r_{\rm disp,\max}$ and a minimum Type A collapse radius $r_{c,\min}^{\rm Type A}$:

| Series | $\alpha_{\rm sc}$ | $\phi_T$ | $\lambda$ | $\Gamma_\phi$ | $r_{\rm disp,\max}$ | $r_{c,\min}^{\rm Type A}$ | $r_{c,\min}^{\rm Type B}$ | $t_H/t_V|_{\rm Type B}$ | $M/M_{H,s}$ ($r_i=1$) | $\Delta t_{\rm AH}$ ($r_i=1$) | max $\|\mathcal{H}\|_2/\|M'\|_2$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `alpha` | 1 | 0.05 | 4 | 0 | **0.40** | **0.45** | 1.20 | 1.018 | 0.7086 | 1.5225 | $3.89\times10^{-1}$ |
| `alpha` | 3 | 0.05 | 4 | 0 | **0.35** | **0.38** | 1.10 | 1.048 | 1.0077 | 1.3965 | $4.91\times10^{-1}$ |
| `alpha` | 10 | 0.05 | 4 | 0 | **0.30** | **0.34** | 1.00 | 0.953 | 1.1622 | 1.3335 | $5.54\times10^{-1}$ |
| `alpha` | 30 | 0.05 | 4 | 0 | **0.30** | **0.33** | 1.00 | 0.984 | 1.2134 | 1.3073 | $5.52\times10^{-1}$ |
| `alpha` | **100** | 0.05 | 4 | 0 | **0.30** | **0.31** | 1.00 | 0.995 | 1.2318 | 1.2968 | $5.13\times10^{-1}$ |
| `phi_T` | 10 | 0.10 | 4 | 0 | 0.60 | 0.70 | 0.95 | 0.860 | 1.3217 | 1.4875 | $5.94\times10^{-2}$ |
| `phi_T` | 10 | 0.15 | 4 | 0 | 0.60 | 0.70 | 1.10 | 1.154 | 1.3734 | 1.6030 | $1.24\times10^{-2}$ |
| `lam` | 10 | 0.10 | 10 | 0 | 0.40 | 0.50 | 0.95 | 0.860 | 1.5234 | 1.2180 | $3.42\times10^{-2}$ |
| `lam` | 10 | 0.10 | 20 | 0 | *(not probed $<0.4$)* | 0.40 | 0.80 | 0.610 | 1.6659 | 1.1498 | $3.34\times10^{-2}$ |
| `Gamma_phi` | 10 | 0.05 | 4 | 0.5, 2, 10, 30 | *(grid starts $0.34$)* | **0.34** | 1.00 | 0.953 | 1.172–1.256 | 1.339–1.134 | $1.9\text{–}4.9\times10^{-1}$ |

*\*Note: For $\Gamma_\phi \in \{0.5, 2.0, 10.0, 30.0\}$ at $\alpha_{\rm sc}=10$, the extended `fluid_hrsc=1` + $1+\log$ scan confirms clean Type A collapse down to $r_i = 0.34$ ($2M/R=1.00001\text{–}1.00015$, $\|\mathcal{H}\|_2/\|M'\|_2=1.25\times10^{-5}\text{–}8.25\times10^{-4}$), matching the $\Gamma_\phi=0$ threshold (`r_i=0.34`; intermediate $\Gamma_\phi=1.0, 5.0$ were only scanned for $r_i\ge 0.50$). In the $\alpha_{\rm sc}=100$ series, $r_i \ge 0.38$ collapses promptly on first infall (in both geodesic and $1+\log$ slicing), whereas $r_i \in [0.31, 0.37]$ undergoes multi-bounce collapse (verified at $N=6000$ and at $\Gamma_\phi=0.5$ down to $r_i=0.32$); $r_i \le 0.30$ disperses cleanly across $N=3000$ ($t=15\text{–}20$), $N=6000$ ($t=8$), `max_refine=2` ($t=12$), and $\Gamma_\phi=0.5$ (automatic finite-time dispersal exit at $t=4.10\text{–}5.19$), tightening the critical bracket to $r_c \in (0.30, 0.31]$. All dispersal rows for $\alpha_{\rm sc}\in\{1, 3, 10, 30\}$ were likewise refreshed through $t=8.0$ with the upgraded solver, tightening $r_{\rm disp,\max}$ to $0.30$ at $\alpha_{\rm sc}=10, 30$.*

### 3.4 Headline PBH Abundance Sensitivity Range ($\beta/H_V \ge 2.5$, Vacuum-to-Radiation Conversion; `fpbh_summary.csv`)

![PBH mass spectra and spherical-mapping range vs literature for beta/H >= 2.5](figures/fig3_fpbh_mass_function.png)

All runs below use `vac_conv=1` (`arXiv:2305.04924` Eq. 12), exact $N=\ln a$ integration from $a_0=10^{-6}$, log-space survival exponents `I_int_*` (no underflow cut), and satisfy `frac_lt10vox = 0.0000`, `frac_ca0 = 0.0000`, `sum_nV_over_F <= 1.033`. All abundance columns are $\log_{10}\beta_s$ ($\log_{10}\beta_{\rm ref}=\log_{10}\beta_s+0.500$ at $t_{\rm ref}=10\,t_s$; $\log_{10}f_{\rm PBH}^{10^6\text{ GeV}}=\log_{10}\beta_s+15.2342$; $\log_{10}f_{\rm PBH}^{100\text{ GeV}}=\log_{10}\beta_s+11.2342$):

| Run (`mc_tag`) | $\beta/H_V$ | $\alpha_p$ | $I_s$ | $H_s$ | $a_s H_s$ | $R_{\rm eq}$ (opt.) | `noPsurv` | `TypeB` | $c/a\ge0.5$ | $R_{\rm in}$ (cons.) | $n_{\rm coll}^{R_{\rm in}}$ (`ESS`) | `Hash(I_p)` | `Hash(I_s)` | `FGJ` heur. | `ESS_b` (`top1`) | $\langle\frac{R_{\rm eq}}{R_{\rm in}}\rangle_{\rm mw}$ | $\langle c/a\rangle_{\rm mw}$ | $\frac{\sum nV}{F}$ |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `b2.5_a100_Is4.6` | 2.5 | 100 | 4.6 | 0.505 | 0.937 | $-4.65$ | $-2.56$ | $-137.9$ | $-5.61$ | $-24.10$ | 2629 (1.0) | $-4.07$ | $-233.1$ | $[-7.64,-5.83]$ | 48.4 (0.04) | 2.60 | 0.347 | 1.033 |
| `b3.0_a100_Is3.5` | 3.0 | 100 | 3.5 | 0.575 | 0.962 | $-4.42$ | $-2.19$ | $-79.3$ | $-5.30$ | $-20.11$ | 519 (1.0) | $-5.31$ | $-178.2$ | $[-13.65,-9.87]$ | 14.7 (0.18) | 2.64 | 0.336 | 0.484* |
| `b3.0_a100_Is4.6` | 3.0 | 100 | 4.6 | 0.530 | 0.926 | $-5.03$ | $-2.62$ | $-610.9$ | $-6.00$ | $-32.28$ | 2836 (3.0) | $-5.31$ | $-288.7$ | $[-13.65,-9.87]$ | 58.8 (0.05) | 2.65 | 0.375 | 0.964 |
| `b3.0_a100_Is5.5` | 3.0 | 100 | 5.5 | 0.504 | 0.903 | $-6.29$ | $-3.59$ | none | $-7.30$ | $-42.11$ | 2372 (3.2) | $-5.31$ | $-393.8$ | $[-13.65,-9.87]$ | 21.1 (0.10) | 2.87 | 0.349 | 0.912 |
| `b4.0_a100_Is4.6` | 4.0 | 100 | 4.6 | 0.575 | 0.913 | $-5.88$ | $-2.83$ | $-2041.8$ | $-6.66$ | $-48.21$ | 2386 (1.0) | $-8.65$ | $-419.3$ | $[-39.79,-25.84]$ | 49.3 (0.04) | 2.91 | 0.385 | 0.907 |
| `b5.0_a100_Is4.6` | 5.0 | 100 | 4.6 | 0.613 | 0.908 | $-7.14$ | $-3.10$ | $-9550.2$ | $-7.88$ | $-73.44$ | 2327 (1.0) | $-13.34$ | $-577.5$ | $[-106.06,-61.82]$ | 20.5 (0.12) | 3.20 | 0.379 | 0.823 |
| `b3.0_a10_Is4.6` | 3.0 | 10 | 4.6 | 0.575 | 0.921 | $-5.80$ | $-2.91$ | $-835.5$ | $-6.69$ | $-39.18$ | 2569 (1.4) | $-8.99$ | $-305.7$ | $[-13.65,-9.87]$ | 28.9 (0.10) | 2.76 | 0.373 | 0.931 |
| `b3.0_a3_Is4.6` | 3.0 | 3 | 4.6 | 0.645 | 0.970 | $-6.56$ | $-3.37$ | $-1244.6$ | $-8.27$ | $-53.44$ | 2328 (1.0) | $-14.51$ | $-358.5$ | $[-13.65,-9.87]$ | 17.1 (0.14) | 2.96 | 0.339 | 0.898 |
| `b3.0_a1_Is4.6` | 3.0 | 1 | 4.6 | 0.790 | 1.131 | $-10.11$ | $-4.73$ | none | $-12.77$ | $-91.95$ | 2600 (4.3) | $-25.08$ | $-490.7$ | $[-13.65,-9.87]$ | 2.5 (0.61) | 2.84 | 0.309 | 0.763 |
| `b3.0_a100_Is4.6_vw0.9` | 3.0 | 100 | 4.6 | 0.530 | 0.926 | $-5.82$ | $-2.76$ | $-1574.2$ | $-7.16$ | $-46.82$ | 2561 (2.8) | $-7.09$ | $-382.9$ | $[-13.65,-9.87]$ | 29.6 (0.10) | 2.77 | 0.330 | 0.890 |
| `b3.0_a100_Is4.6_vw0.7` | 3.0 | 100 | 4.6 | 0.530 | 0.926 | $-9.93$ | $-3.36$ | none | $-11.23$ | $-114.95$ | 2770 (1.0) | $-14.09$ | $-761.2$ | $[-13.65,-9.87]$ | 7.2 (0.27) | 3.27 | 0.380 | 0.942 |

*\*At `I_s=3.5` ($F=0.030$), voids sit near the 3D percolation threshold so `f_isol` is lower (`sum_nV/F=0.484`). "none" denotes 0 collapsing cavities sampled for Type B ($R_{\rm eq,pH}\ge 1.0$, recorded as `nan` in `fpbh_summary.csv`). For `b2.5–b5.0` at $\alpha_p=100, I_s=4.6$, Stratum 0 contributes 62.5–92.7% of `R_eq` (`mw_stratum = 0.073–0.375`), with zero Stratum-0 lower-edge truncation (minimum collapsing $R_{\rm in,com} \approx 0.11 > R_{\rm in,lo} = 0.06$ at $\beta/H_V=3.0$). Applying the $\alpha_{\rm sc}=30$ map ($r_{c,\min}=0.33$) instead of $\alpha_{\rm sc}=100$ ($0.31$) shifts `R_eq` by $-0.49\text{ to }-1.11$ dex (`-5.14, -5.57, -6.52, -8.25`) and `R_in` by $-5.54\text{ to }-23.44$ dex (`-29.64, -42.08, -67.65, -96.88`). Independent-seed narrow-threshold-stratum (`dR_in=0.015`, `n_samp=1200–1500`) cross-checks confirm stability of `R_in`: `-24.75` vs `-24.10` (`b2.5`), `-32.31` vs `-32.28` (`b3.0`), `-73.99` vs `-73.44` (`b5.0`), and `-118.93` vs `-114.95` (`vw=0.7`), while the exact analytic shrinking-sphere floor $-(I_{\rm excl}+I_{\rm int}^{\rm sphere})/\ln 10$ at $R_{\rm in}=0.31/(a_s H_s)$ sits at `-17.93, -22.12, -33.17, -48.81` (`b2.5–b5.0`) and `-74.58` (`vw=0.7`), explaining why low `ESS_b_Rin` reflects intrinsic cavity-shape dispersion around the inscribed sphere.*

**GR-physics sensitivity on fixed resolved ensemble (`b3.0_a10_Is4.6`, $\beta/H_V=3.0, \alpha_p=10, I_s=4.6$):**

| GR variant | $r_{c,\min}^{\rm grid}$ | `R_eq` (opt.) | `TypeB` | $c/a\ge0.5$ | `R_in` (cons.) | `ESS_b` (`top1`) | $\langle\log_{10}(M/M_{H,s})\rangle$ |
|:---|---:|---:|---:|---:|---:|---:|---:|
| `alpha=10` ($\Gamma_\phi=0,\phi_T=0.05,\lambda=4$) | 0.34 | $-5.80$ | $-835.5$ | $-6.69$ | $-39.18$ | 28.9 (0.10) | $-1.66$ |
| `Gphi=0.5` | 0.34 | $-5.80$ | $-262.4$ | $-6.68$ | $-39.17$ | 28.6 (0.11) | $-1.66$ |
| `Gphi=2.0` | 0.34 | $-5.54$ | $-262.4$ | $-6.45$ | $-39.09$ | 26.0 (0.11) | $-1.41$ |
| `Gphi=10.0` | 0.34 | $-5.72$ | $-262.4$ | $-6.60$ | $-39.26$ | 30.3 (0.10) | $-1.59$ |
| `Gphi=30.0` | 0.34 | $-5.61$ | $-262.4$ | $-6.48$ | $-39.07$ | 31.7 (0.09) | $-1.47$ |
| `lam=10_p10` ($\phi_T=0.10$) | 0.50 | $-10.89$ | $-231.1$ | $-13.15$ | $-187.06$ | 2.44 (0.59) | $-0.76$ |
| `lam=20_p10` ($\phi_T=0.10$) | 0.40 | $-6.52$ | $-45.0$ | $-7.76$ | $-70.44$ | 16.3 (0.15) | $-0.77$ |

*(On the common $r_i \ge 0.34$ threshold grid, $\Gamma_\phi \in [0.5, 30.0]$ shifts `R_eq` modestly by $0.00\text{ to }+0.26$ dex and `R_in` by $-0.08\text{ to }+0.11$ dex with well-sampled `ESS_b = 26.0–31.7`.)*

### 3.5 Segregated $\beta/H_V \in \{1.5, 2.0\}$ Diagnostic Table (Excluded from Headline & `fig3`)

With vacuum conversion, $a_s = 1.72\text{–}2.19$ (much smaller than the prior $3.14\text{–}7.86$), so all five $\beta/H_V\le 2.0$ runs now achieve **`frac_lt10vox = 0.0000`** and **`frac_ca0 = 0.0000`**. However, three of them still exhibit mild volume-budget overcount (`sum_nV/F_exact = 1.104–1.277 > 1.05`) at `M_loc=41–45`, so we retain the same $\beta/H_V \ge 2.5$ headline scope and report $\beta/H_V\le 2.0$ strictly as diagnostics:

| Run (`mc_tag`) | $H_s$ | $a_s H_s$ | `R_eq` (opt.) | `R_in` (cons.) | `ESS_b` | `frac_lt10vox` | `sum_nV/F` | Diagnostic status |
|:---|---:|---:|---:|---:|---:|---:|---:|:---|
| `b1.5_a100_Is4.6` | 0.446 | 0.977 | $-3.82$ | $-14.51$ | 33.7 | 0.0000 | **1.277** | Volume-budget overcount (`M_loc=41`) |
| `b2.0_a100_Is3.5` | 0.526 | 0.997 | $-3.67$ | $-14.56$ | 23.4 | 0.0000 | 0.791 | Near percolation (`I_s=3.5`) |
| `b2.0_a100_Is4.6` | 0.477 | 0.954 | $-4.19$ | $-18.57$ | 54.8 | 0.0000 | **1.104** | Mild overcount (`M_loc=45`) |
| `b2.0_a100_Is5.5` | 0.448 | 0.926 | $-5.08$ | $-24.91$ | 39.6 | 0.0000 | 1.026 | Resolved diagnostic |
| `b2.0_a10_Is4.6` | 0.535 | 0.919 | $-4.73$ | $-24.64$ | 41.8 | 0.0000 | **1.143** | Mild overcount (`M_loc=41`) |

---

## 4. Audit of Flagged / Excluded GR Runs

Across all 308 GR rows (`gr_conv.csv`: 62, `gr_2601_bench.csv`: 52, `gr_supercooled.csv`: 194), `compute_fpbh.py` rejects any collapse row with $2M_{\rm AH}/R_{\rm AH}\notin[0.95,1.05]$ or $\|\mathcal{H}\|_2/\|M'\|_2>0.6$:
- **`gr_supercooled.csv` (193/194 valid; only 1 flagged row):** Every $\alpha_{\rm sc}\in\{1, 3, 10, 30, 100\}$ dispersal and collapse row (including `sc_a{10,30,100}_r0.30` dispersing through $t=8\text{–}20$), `scg_r{0.34,0.35,0.40,0.45,0.50,0.65}_g{0.5,2,10,30}`, and `sc_a100_r1.70` (`H2r=0.513`) is resolved cleanly. The sole excluded row is `sc_a10_r0.33` (`2M/R=0.101, H2r=1.0`, sitting inside the critical window between dispersal at $0.30$ and clean Type A collapse at $0.34$). Three high-$r_i$ rows at $r_i=1.70$ (`sc_a10_r1.70`, `H2r=0.553`; `sc_a30_r1.70`, `0.552`; `sc_a100_r1.70`, `0.513`) have $2M/R=1.00000$ and lie below the `0.6` cutoff.
- **`gr_conv.csv` (7 flagged diagnostic/coarse rows out of 62):** `amr_p05_r1` (`H2r=2.46`), `amr_p10_r1` (`0.674`), `amr_p05_r2` (`0.902`); `im1_a1_r0.7` (clean at AH, post-AH `M_post=3.76e37`); legacy primitive-FD diagnostics `chk_r035_N4k` (`2M/R=4.03`) and `chk_r038_N4k` (`M_AH=3.1e4`); and the borderline damped probe `d_a100g05_r0.31` (`2M/R=2.37` between automatic dispersal at $r_i=0.30$ and clean Type A at $r_i=0.32$). All previously spiked `c6k_a100_r0.30` and `d_a100g05_r0.30` rows, as well as all 9 independent cross-verification rows (`ind_*`: $\kappa_K=0$ at $N=3000, 6000$, $n_{\rm BM}=1, 2$, AMR $4\times$, $r_i=0.305$, and `ind_r31_ref2`), pass cleanly.
- **`gr_2601_bench.csv` (4 flagged):** `bg_v5e-05_g0.02` (`2M/R=1.000, M/MH=1.331, H2r=0.789`); `bg_v2e-06_g{0.10, 0.20, 0.50}` (`Unresolved` at $t_{\max}=220.0$).

---

## 5. Limitations & Caveats

1. **Non-spherical 3D collapse (`R_eq` vs `R_in` is a sensitivity range, not a rigorous bound):** The dominant uncertainty (**19.5–66.3 dex** at $\beta/H_V=2.5\text{–}5.0$) is mapping elongated multi-bubble cavities ($\langle R_{\rm eq}/R_{\rm in}\rangle_{\rm mw}=2.60\text{–}3.20$, $\langle c/a\rangle_{\rm mw}=0.35\text{–}0.39$) onto 1D spherical-GR thresholds. Neither `R_eq` nor `R_in` is a strict bound: narrow walls collide before spherical-GR $\Delta t_{\rm AH}$ ($\delta\chi(\Delta t_{\rm AH}\approx 1.22\,H_V^{-1})\approx 0.50 > R_{\rm in,com}$ at $\beta/H_V=3.0$), pushing true 3D collapse below `R_eq`, while `R_in` is exponentially sensitive to the narrow critical window $r_c\in(0.30, 0.31]$ (and shifts $-5.5\text{ to }-23.4$ dex if $r_c=0.33$) and has low effective sample size (`ESS_b_Rin = 1.0–4.3`) because $I_{\rm int}$ varies exponentially across the narrow threshold stratum. Non-spherical collapse also imprints nonzero PBH spins (cf. `2606.01580v2`).
2. **Initial energy contrast between Stage 1 and Stage 2:** With vacuum conversion, the background at $t_s$ is $\sim 96\text{–}97\%$ radiation-dominated (matching the radiation exterior of `gr_fvd.cpp`), but a surviving FVD already carries vacuum overdensity $\Delta V/\rho_{\rm bg}(t_s) = 1/H_s^2 \approx 2.7\text{–}3.9$, whereas `gr_fvd.cpp` `init_mode=1` starts from initially compensated profiles ($\rho_{\rm in}(t_i)=\rho_b(t_i)$). Accounting for pre-existing overdensity at $t_s$ could further lower the effective collapse threshold relative to compensated initial data.
3. **Internal nucleation background inside FVDs:** `eval_Psurv` evaluates $I_{\rm int}$ using the common FLRW background $a(t)$ (and exponential $\Gamma(t)$ continued past $t_s$). Local de Sitter expansion inside an unpercolated FVD would increase $a(t)^3$ and strengthen $P_{\rm surv}$ suppression, whereas a peaked finite-temperature rate $\Gamma(T)\sim e^{-S_3/T}$ could weaken late-time suppression.
4. **Physics & proxy simplifications:** $T$-independent quartic $V(\phi)$, ideal radiation fluid ($w=1/3$), phenomenological $\Gamma_\phi$, no delayed-reheating early matter-dominated epoch (`2605.11332v3`, `2606.09482v1`), and heuristic `beta_FGJ` / past-light-cone `Hashino` comparison caveats (Section 1.3).

---

## 6. Files & Reproduction Commands

**Deliverables in `submission/`:**
- Documentation: [`README.md`](README.md), [`solution.md`](solution.md), [`result.json`](result.json).
- Code: [`fvd_mc.cpp`](fvd_mc.cpp), [`gr_fvd.cpp`](gr_fvd.cpp), [`compute_fpbh.py`](compute_fpbh.py), [`make_figures.py`](make_figures.py).
- Data (`data/`): `gr_conv.csv`, `gr_2601_bench.csv`, `gr_supercooled.csv`, `gr_thresholds.csv`, `gr_origin_audit.csv`, `gr_dispersal_trace.csv`, `mc_box_val.csv`, `mc_is_conv.csv`, 16× `mc_scan_*.csv` + `mc_islands_*.csv`, `fpbh_summary.csv`, `fpbh_spectra.csv`.
- Figures (`figures/`): `fig1_gr_convergence_and_gphi.png`, `fig2_mc_geometry_and_conv.png`, `fig3_fpbh_mass_function.png`, `fig4_origin_audit_and_dispersal.png`.

**Reproduce (`<=2` CPU cores, `<500 MB` RAM):**
```bash
export TMPDIR=$PWD/.tmp OMP_NUM_THREADS=2
mkdir -p $TMPDIR submission/data submission/figures
g++ -O3 -fopenmp -std=c++17 submission/gr_fvd.cpp -o $TMPDIR/gr_fvd
g++ -O3 -fopenmp -std=c++17 submission/fvd_mc.cpp -o $TMPDIR/fvd_mc

# Stage 2 alpha_sc=100 stopping-time-independent threshold verification (dispersal <= 0.30 vs TypeA >= 0.31)
$TMPDIR/gr_fvd tag=sc_a100_r0.25 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.25 rmax=6 l_wall=0.06 N=3000 max_refine=1 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=20.0 post_ah_time=0.0
$TMPDIR/gr_fvd tag=sc_a100_r0.30 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.30 rmax=6 l_wall=0.06 N=3000 max_refine=1 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=20.0 post_ah_time=0.0
$TMPDIR/gr_fvd tag=sc_a100_r0.31 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.31 rmax=6 l_wall=0.06 N=3000 max_refine=1 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=5.0 post_ah_time=0.0
$TMPDIR/gr_fvd tag=d_a100g05_r0.30 init_mode=1 alpha_sc=100 phi_T=0.05 lam=4 ri=0.30 rmax=6 l_wall=0.06 N=3000 max_refine=1 Gamma_phi=0.5 slicing=1 n_bm=0.5 fluid_hrsc=1 tmax=10.0 post_ah_time=0.0

# Stage 1 coupled-background MC example (beta/H_V=5.0, vac_conv=1, log-space I_int)
$TMPDIR/fvd_mc mode=is beta_H=5.0 alpha_p=100 vac_conv=1 I_s=4.6 v_w=1.0 n_samp=900 max_dump=900 M_loc=51 R_pad_fac=8.0 edges=0.05,0.13,0.22,0.338,0.395,0.52,0.75,1.06 seed=303 dump=submission/data/mc_islands_b5.0_a100_Is4.6.csv > submission/data/mc_scan_b5.0_a100_Is4.6.csv

# Stage 3 log-space convolution & figures (~20 s, 1 core)
OMP_NUM_THREADS=1 python3 submission/compute_fpbh.py
OMP_NUM_THREADS=1 python3 submission/make_figures.py
```

---

## 7. References

1. M. Lewicki, P. Toczek, and V. Vaskonen, *"Primordial black holes from strong first-order phase transitions,"* `arXiv:2305.04924`, *JHEP* 09 (2023) 092 (`10.1007/JHEP09(2023)092`) [Eq. 12 coupled vacuum-to-radiation background].
2. Z. Ning, X.-X. Zeng, **R.-G. Cai**, and S.-J. Wang, *"Numerical simulations of primordial black hole formation via delayed first-order phase transitions,"* `arXiv:2601.21878v2`, *JCAP* 07 (2026) 073 (`10.1088/1475-7516/2026/07/073`).
3. G. Franciolini, Y. Gouttenoire, and R. Jinno, *"Curvature Perturbations from First-Order Phase Transitions: Implications to Black Holes and Gravitational Waves,"* `arXiv:2503.01962v2`, *PRL* 136, 171404 (2026) (`10.1103/tfcx-kzqx`).
4. B. Carr, A. J. Iovino, G. Perna, V. Vaskonen, and H. Veermäe, *"Primordial black holes: constraints, potential evidence and prospects,"* `arXiv:2601.06024v2`, *Riv. Nuovo Cim.* (2026) (`10.1007/s40766-026-00080-z`).
5. Y.-J. Li, J. Liu, Z. Ning, X.-X. Zeng, and Z.-K. Guo, *"Scalar Perturbations and Induced Gravitational Waves from First-Order Phase Transitions in Lattice Simulations,"* `arXiv:2610.09325v2` (Oct 2026).
6. W.-Y. Ai and K.-P. Xie, *"Reviving primordial black hole formation in slow first-order phase transitions,"* `arXiv:2605.11332v3` (2026).
7. I. K. Banerjee, *"Primordial Black Holes from Slow Phase Transitions with Delayed Reheating: A Peak-Theory Approach,"* `arXiv:2606.09482v1` (Jun 2026).
8. K. Hashino, S. Kanemura, T. Takahashi, M. Tanaka, and C.-M. Yoo, `arXiv:2501.11040v1` (Jan 2025).
9. Yu-Shi Hao, *"Primordial black holes spin from cosmological first-order phase transitions,"* `arXiv:2606.01580v2` (Jun 2026).

# Mechanics and Nonlinear Yielding of Frictionless 3D Sphere Packings Across the Jamming Plane (PC-001881)

## 1. Question and Summary Answer

Problem **PC-001881** asks: *For frictionless disordered sphere packings prepared across the jamming plane $(\varphi_j, \gamma_j)$ and compressed slightly above jamming by a matched amount, which properties of their linear elastic response, nonlinear pre-yield shear response, yielding, and post-yield flow are shared across the jamming plane, and which depend on the jamming density $\varphi_j$, jamming strain $\gamma_j$, contact orientations, and loading direction relative to preparation shear (`fwd` $+\gamma_{xz}$, `rev` $-\gamma_{xz}$, transverse `xy`, `yz`, and pure shear $\epsilon_{xx}-\epsilon_{zz}$)?*

We answer this quantitatively for the **3D continuously polydisperse frictionless harmonic sphere model** of Jin & Yoshino (*PNAS* 2021, `arXiv:2003.10814`) using an exact algebraic/linear-algebraic decomposition, exact sparse direct solves (plus dense SVD verification) of the full $6\times 6$ anisotropic stiffness tensor across **137 unique states (113 strict-clean)** spanning $N \in \{512, 1024, 2048, 4096\}$, $P_0 \in \{10^{-6}, 10^{-5}, 10^{-4}, 10^{-3}\}$, and 6 jamming-plane ensembles (`EQ0_ISO`, `EQ62_ISO`, `EQ62_SJ`, `EQ64_ISO`, `EQ64_SJ1`, `EQ64_SJ2`), together with **98 nonlinear athermal quasi-static (AQS) shear trajectories** across five loading directions (`fwd`, `rev`, `xy`, `yz`, `pure`), four pressure decades, and convergence checks ($\delta\gamma = 0.005$ vs $0.01$, $f_{\rm tol} = 10^{-13}$ vs $10^{-11}$, $\gamma_{\max} = 1.6$, reversibility checks, and finite-difference stiffness verification).

### Summary Classification: Shared vs. Protocol-/State-/Direction-Dependent

| Property | Shared or Dependent? | Quantitative Result (3D polydisperse harmonic spheres) |
|---|---|---|
| **Rank-1 stiffness structure as $\Delta Z\to 0^+$** | **Shared** across entire J-plane | Exact identity $\mathcal{C}_{\rm np} = c_0\,\mu\otimes\mu + \mathcal{C}_{\rm virt}$; top Kelvin eigenvector aligns with $\hat\sigma$ at `0.997–0.9998`, $\lambda_2/\lambda_1 \to 0.0010\text{–}0.0034$ at $P_0=10^{-6}$ (Sec. 3, Table 1) |
| **Parallel vs. transverse elastic scaling ($\Delta Z\to 0^+$)** | **Direction-dependent** (via $\mu_{\alpha\beta}$) | $G_\parallel = c_0\mu_{xz}^2 + O(\Delta Z)$ jumps discontinuously on SJ states; transverse $G_{xy}, G_{yz}, G_{{\rm pure},xz} = O(\Delta Z)$ vanish continuously (Table 1–2) |
| **Shear–bulk coupling & linear dilatancy** | **Direction-dependent** (universal formula) | $\partial P/\partial\gamma_{xz}|_{0^\pm} = \pm c_0\mu_{xz} + O(\Delta Z)$ (`Cv/(c0*mu) = 0.91–1.09`); exact $G_{\rm fwd}(0^+)=G_{\rm rev}(0^-)$ and opposite-sign $dP/d\gamma|_{0^\pm}$ verified to 4 digits (Sec. 3, 6) |
| **Force-moment ratio $M_f$ and bulk onset $c_0$** | **Depends on $(\varphi_j, \gamma_j)$** (refutes universal `c0≈0.17`) | At $P_0=10^{-4}$ (pooled $N=512\text{–}4096$): `EQ0_ISO` $M_f = 0.5526\pm0.0060$ ($c_0=0.1893\pm0.0019$) drops to `EQ64_ISO` $0.4752\pm0.0104$ ($c_0=0.1650\pm0.0035$, $t=+6.44\sigma$); shear jamming restores it (`EQ64_SJ1`: $0.5183$, `EQ64_SJ2`: $0.5361$, `EQ62_SJ`: $0.5535$, $t=+5.04\sigma$ vs `EQ64_ISO`; $P_0=10^{-3}$: $+8.29\sigma$, $+6.39\sigma$) (Sec. 4) |
| **Isotropic vs. virtual shear modulus $G_{\rm virt}/(\rho_r\Delta Z)$** | **Shared** for ISO & SJ-trans; **suppressed** for SJ-par | Dense SVD split ($N=512$, $n=23$ each): diagonal part $\approx 1/30$ for all (`ISO` $0.0326\pm0.0001$, `SJ_trans` $0.0328\pm0.0001$, `SJ_par` $0.0314\pm0.0002$); **off-diagonal** virtual SSS correlations double `ISO` ($+0.0337\pm0.0020 \to 0.0663\approx 1/15$) and `SJ_trans` ($+0.0305\pm0.0023$), but drop sharply for `SJ_par` ($+0.0172\pm0.0021$, $5.7\sigma$ below `ISO`) (Sec. 5) |
| **Parallel vs. transverse anisotropy inversion with $P_0$** | **Pressure- & $\gamma_j$-dependent sign flip** | Across $n=43$ clean SJ states ($N=512\text{–}2048$): $c_{\rm AI}^{\rm np}(\Delta Z)\equiv(G_\parallel-G_\perp)_{\rm np}/\mu_{xz}^2 = 0.2177 - (1.0006\pm0.1230)\Delta Z$ ($\Delta Z^*\approx 0.218$; $c_{\rm AI}^{\rm full}: 0.2627-1.1184\Delta Z$, $\Delta Z^*\approx 0.235$). Fraction with $G_\parallel < G_\perp$ flips from `0/10` ($10^{-5}$) $\to$ `1/15` ($10^{-4}$) $\to$ `15/17` (`88%` at $10^{-3}$) (Sec. 5) |
| **Reverse-shear transient unjamming window** | **Depends on $\gamma_j$, $P_0$, and direction** (even above $\varphi_J$!) | `rev` unjams completely ($P=0, Z=0$) in **100%** of SJ runs above $\varphi_J$ (`EQ64_SJ1`, `EQ64_SJ2`, `EQ62_SJ`), vs `0%` in `fwd`, `xy` (and `0%` in matched-$\varphi_j$ `EQ62_ISO`). Start strain scales linearly with $P_0$ over 4 decades: $\gamma_{\rm unj}\approx (1.0\text{–}2.0)\,P_0/(c_0\mu_0)$; re-jamming strain stays locked at $\gamma_{\rm rej}\approx 1.7\text{–}2.2\,\gamma_j$ (e.g., `EQ64_SJ2 s1001`: `0.275, 0.275, 0.275` at $P_0=10^{-6},10^{-5},10^{-4}$) (Sec. 6) |
| **Peak stress $\sigma_Y^{\rm dir}$, peak $\mu_Y^{\rm dir}$** | **Depends mainly on $\varphi_j$ (via hardening); mild direction shift** | Above $\varphi_J$, $\sigma_Y^{\rm dir}$ tracks $P_{\rm ss}(\varphi)$ and is nearly $P_0$-independent (`EQ64_SJ1`: $4.3\text{–}6.3\times10^{-4}$ across $10^{-6}\text{–}10^{-3}$). At $P_0=10^{-4}$, $\mu_{\rm peak}$ increases with annealing (`EQ0_ISO` $0.14\text{–}0.15$ vs `EQ64_ISO` $0.22\text{–}0.23$) and is slightly lower for transverse `yz`/`pure` (`0.182/0.186`) than `fwd`/`rev` (`0.223/0.225`) on `EQ64_SJ1` (Sec. 7) |
| **Steady-state flow ($P_{\rm ss}, \mu_{\rm ss}, Z_{\rm ss}$)** | **Shared** (depends only on $\varphi$) | All 4–5 shear directions and matched-$\varphi$ states collapse: `EQ64_SJ1` ($\varphi\approx 0.666$) gives $P_{\rm ss}=2.9\text{–}3.9\times10^{-3}, \mu_{\rm ss}=0.081\text{–}0.096, Z_{\rm ss}=6.70\text{–}6.80$, matching `EQ62_ISO` ($\varphi\approx 0.665$, $\gamma_j=0$) $3.0\text{–}3.6\times10^{-3}, 0.086\text{–}0.091, 6.70\text{–}6.76$. Transverse memory decays over $\gamma_{\rm mem}\approx 0.10\text{–}0.14$ (`xy` $\approx$ `yz`) (Sec. 7) |

---

## 2. Model, Protocols, and Exact Validation

### 2.1 Model
Following Jin & Yoshino (`arXiv:2003.10814`, Sec. S1) and Pan, Meng & Jin (`arXiv:2208.08793`):
- $N$ frictionless spheres in 3D periodic triclinic box $H$ (fractional coordinates $\mathbf{f}_i\in[0,1)^3$, $\mathbf{r}_i = H\mathbf{f}_i$, lattice-reduced after each shear increment to keep $|\text{tilt}|\le 0.5$).
- Continuous diameter distribution $P(D)\propto D^{-3}$ on $[D_{\min}, D_{\min}/0.45]$ with per-sample rescaling $\overline{D}=1$ ($D_{\min}=0.725$, $D_{\max}=1.6111$, $\overline{D^3}=(1+0.45)^2/(4\times0.45)=1.168056$, mean particle volume $v_p = \frac{\pi}{6}\overline{D^3}=0.611592$).
- Harmonic repulsive pair potential $U(r_{ij}) = \frac{1}{2}(1-r_{ij}/D_{ij})^2\,\Theta(D_{ij}-r_{ij})$, $D_{ij}=(D_i+D_j)/2$, unit energy $\epsilon=1$ and mass $m=1$. Bond stiffness $k_b=1/D_b^2$, dimensionless overlap $s_b=1-r_b/D_b$, repulsive force $f_b=s_b/D_b$, pre-stress factor $g_b=-f_b/r_b$.
- Virial compressive stress $\sigma_{\alpha\beta}^{\rm vir} = \frac{1}{V}\sum_b f_b r_b n_b^\alpha n_b^\beta$, pressure $P=\frac{1}{3}\mathrm{Tr}\,\sigma^{\rm vir}$, opposing shear stress $\tau_{\alpha\beta} = +\frac{1}{V}\frac{\partial E}{\partial \gamma_{\alpha\beta}} = -\sigma_{\alpha\beta}^{\rm vir}$, and macroscopic friction $\mu_{\alpha\beta} = \tau_{\alpha\beta}/P$ (so $\mu_{xz}>0$ after $+\gamma_{xz}$ preparation shear).

### 2.2 Jamming-Plane Preparation & Matched Compression
- Parent hard-sphere configurations prepared by swap MC (25% diameter-swap moves, 75% translations) at $\varphi_{\rm eq}=0$ (rapid quench), $0.62$, and $0.64$ (`N=512`: 1500/2500 final sweeps, `acc_s≈0.030–0.043`, `msd≈0.009–0.017`; `N=1024`: 1500/2500; `N=2048`: 1800; `N=4096`: 1000). **Scope note:** those modest swap-MC sweep counts access $\varphi_j\approx 0.672\text{–}0.675$ at $\varphi_{\rm eq}=0.64$ (smaller than Jin & Yoshino's ultra-equilibrated $\varphi_j\approx 0.695$, while already providing a wide $+0.020$ separation above rapid-quench $\varphi_J\approx 0.651\text{–}0.656$).
- Six ensembles spanning $(\varphi_j,\gamma_j)$: `EQ0_ISO` ($\varphi_{\rm eq}=0,\gamma_j=0$), `EQ62_ISO` ($0.62,0$), `EQ62_SJ` ($0.62,\varphi_j=0.651$), `EQ64_ISO` ($0.64,0$), `EQ64_SJ1` ($0.64,\varphi_j=0.666$), `EQ64_SJ2` ($0.64,\varphi_j=0.658$). Shear-jammed states are produced by shearing unjammed packings in $+xz$ at fixed $\varphi_j$ until jamming ($P>10^{-5}\to$ bisection to $P\approx 5\times10^{-7}$).
- Note on reversibility (`reversibility_check`): reversing all four tested SJ configurations (`N512_EQ64_SJ1/SJ2_s1001`, `N1024_EQ64_SJ1/SJ2_s2001`) by $-\gamma_j$ unjams them completely to `P=0, max_f=0, e=0`.
- Matched compression (`match_p`): isotropic rescaling at fixed shear strain with FIRE 2.0 minimization ($dt_{\max}=0.22$, $\alpha_{\min}=0.02$, half-step rewind, ballistic energy safeguard, flat Cartesian Verlet neighbor list) to $P_0\in\{10^{-6},10^{-5},10^{-4},10^{-3}\}$ ($f_{\rm tol}=10^{-13}$). Additional matched-$\Delta\varphi=2.5\times10^{-4}$ check run at $N=1024$.
- Strict quality filter for static elasticity: `max_f < 1e-10`, $N_{\rm SSS} \ge 1$, and $|P-P_0|/P_0 < 0.05$ (keeps **113 / 137** unique records; 24 dropped right near the finite-size unjamming threshold, mostly at $P_0=10^{-6},10^{-5}$).

### 2.3 Code & Solver Verification
- **Minimum-image brute-force check** (`jam_plane brute_check` vs $O(N^2)$ sum over $\{-1,0,1\}^3$ lattice shifts): exact contact count match (`1503/1503`), `dE=3.05e-20`, `dP=4.47e-19`, `dsxz=2.13e-19` on skewed SJ state (`test_sj62_p4.cfg`); verified independently inside `reproduce_verify.py` on `N512_EQ64_SJ1_s1001_P1e-4.cfg`.
- **Exact stiffness tensor vs. finite-difference AQS** (`elastic_exact.py` SuperLU direct solve with exact pre-stress vs `fd_elastic` centered finite difference at $\epsilon=10^{-7}, f_{\rm tol}=10^{-14}$): `max_res <= 1.9e-12` (typically `1e-14`), all 36 Cauchy entries match to `max_abs = 1.36e-7` (`max_rel = 6.26e-7`) on `test_sj62_p4` and `max_abs = 2.78e-7` (`max_rel = 1.30e-6`) on `N512_EQ64_SJ1_s1001_P1e-4` (at the $f_{\rm tol}/\epsilon \sim 10^{-7}$ floor). Note exact Cauchy-stress conversion: $C^{\rm Cauchy}_{AB} = -C^{\rm full}_{AB} + \tfrac{1}{2}(E_B\sigma^{\rm vir}+\sigma^{\rm vir}E_B)_{A} - (\mathrm{Tr}\,E_B)\sigma^{\rm vir}_A$.
- **Independent dense-SVD verification** (`reproduce_verify.py`): builds scaled equilibrium matrix $\tilde{\mathcal{S}}$ directly, takes full SVD to obtain $\ker(\tilde{\mathcal{S}}^T)$, and verifies $\|\mathcal{C}_{\rm np}^{\rm SVD}-\mathcal{C}_{\rm np}^{\rm LU}\|_\infty < 10^{-12}$ and $\|\mathcal{C}_{(0)}^{\rm SVD}-\mathcal{C}_{(0)}\|_\infty < 10^{-12}$.

---

## 3. Exact Rank-1 Isostatic Decomposition Theorem & Full $6\times 6$ Spectrum

**Proposition (Exact Zero-Prestress State-of-Self-Stress Decomposition).**
For any frictionless harmonic packing with $N_r$ non-rattler particles, $N_b$ active contacts, equilibrium force balance $\mathcal{S}^T\mathbf{f}=0$, periodic boundary conditions, and $N_{\rm SSS}=N_b-d(N_r-1)\ge 1$ states of self-stress (arbitrary dimension $d$, arbitrary polydispersity, arbitrary anisotropy, arbitrary point $(\varphi_j,\gamma_j)$), let $\tilde{\mathcal{S}}=\mathcal{K}^{1/2}\mathcal{S}$ with $\mathcal{K}=\mathrm{diag}(k_b)=\mathrm{diag}(D_b^{-2})$ and define the normalized real force vector
$$(\mathbf{e}_0)_b = \frac{f_b/\sqrt{k_b}}{\sqrt{\sum_{b'} f_{b'}^2/k_{b'}}} = \frac{s_b}{\sqrt{\sum_{b'} s_{b'}^2}} \in \ker(\tilde{\mathcal{S}}^T).$$
Completing $\{\mathbf{e}_0\}$ to an orthonormal basis $\{\mathbf{e}_0,\mathbf{e}_1,\dots,\mathbf{e}_{N_{\rm SSS}-1}\}$ of $\ker(\tilde{\mathcal{S}}^T)$, the exact zero-prestress stiffness tensor in Voigt engineering strain $\mathbf{e}=(\epsilon_{xx},\epsilon_{yy},\epsilon_{zz},2\epsilon_{yz},2\epsilon_{xz},2\epsilon_{xy})$ splits identically into
$$\mathcal{C}_{\rm np}^{AB} = \underbrace{c_0\,\mu_A\,\mu_B}_{\mathcal{C}_{(0)}^{AB}\text{ (exact rank-1)}} + \underbrace{\frac{1}{V}\sum_{p=1}^{N_{\rm SSS}-1} (\mathbf{e}_p^T\mathbf{w}_A)(\mathbf{e}_p^T\mathbf{w}_B)}_{\mathcal{C}_{\rm virt}^{AB}\text{ (PSD, }O(\Delta Z)\text{)}},$$
where $(\mathbf{w}_A)_b = (r_b/D_b) n_b^\alpha n_b^\beta$, $\mu_A = \sigma^{\rm vir}_A/P$, and
$$c_0 \equiv \frac{V P^2}{\sum_b s_b^2} = \frac{N_b}{d^2 V}\,M_f = \frac{Z_{\rm NR}\,\rho_r}{2 d^2}\,M_f, \qquad M_f \equiv \frac{\langle s\,r/D\rangle^2}{\langle s^2\rangle}, \qquad \rho_r \equiv \frac{N_r}{V} = \frac{f_{\rm NR}\,\varphi}{v_p}.$$

*Proof.* Schur-complement elimination of non-affine displacements $\mathbf{u}$ from $\delta^2 E_{\rm np} = \frac{1}{2}(\tilde{\mathcal{S}}\mathbf{u}+\mathbf{W}\mathbf{e})^T(\tilde{\mathcal{S}}\mathbf{u}+\mathbf{W}\mathbf{e})$ gives $\mathcal{C}_{\rm np} = \frac{1}{V}\mathbf{W}^T\mathcal{P}_{\rm SSS}\mathbf{W}$, where $\mathcal{P}_{\rm SSS} = I - \tilde{\mathcal{S}}(\tilde{\mathcal{S}}^T\tilde{\mathcal{S}})^+\tilde{\mathcal{S}}^T = \sum_{p=0}^{N_{\rm SSS}-1}\mathbf{e}_p\mathbf{e}_p^T$ is the orthogonal projector onto $\ker(\tilde{\mathcal{S}}^T)$. Since $\tilde{\mathcal{S}}^T\mathbf{e}_0 = (\mathcal{S}^T\mathbf{f})/\|s\| = 0$, $\mathbf{e}_0$ lies exactly in $\ker(\tilde{\mathcal{S}}^T)$, and $\mathbf{e}_0^T\mathbf{w}_A = \frac{1}{\|s\|}\sum_b f_b r_b n_b^\alpha n_b^\beta = V\sigma^{\rm vir}_A/\|s\|$. Squaring and dividing by $V$ yields $\mathcal{C}_{(0)}^{AB} = c_0\mu_A\mu_B$ identically, with $\mathcal{C}_{\rm virt}$ positive semidefinite and vanishing at $N_{\rm SSS}=1$ ($\Delta Z=0^+$). $\square$

**Immediate Corollaries (all directly verified below):**
1. **Density factor in $c_0$:** Because $c_0$ carries $\rho_r = f_{\rm NR}\varphi/v_p$ explicitly (verified numerically: $c_0 / (Z_{\rm NR}\rho_r M_f / 18) = 0.9987\pm0.0008$, $n=76$), $c_0$ scales linearly with $\varphi_j$ in addition to $M_f$.
2. **Kelvin-basis spectrum:** As $\Delta Z\to 0^+$, $\mathcal{C}_{\rm np}$ has 1 $O(1)$ eigenvalue $\lambda_1 = c_0\|\boldsymbol\mu_K\|^2\approx c_0(3+2\mu_{xz}^2)$ aligned with $\hat\sigma$, and 5 soft $O(\Delta Z)$ eigenvalues.
3. **Parallel vs. transverse:** $G_\parallel = c_0\mu_{xz}^2 + O(\Delta Z)$ jumps discontinuously for $\gamma_j>0$; transverse simple shears $G_{xy}, G_{yz} = O(\Delta Z)$ vanish continuously (since $\mu_{xy},\mu_{yz}=O(N^{-1/2})$); orthogonal pure shear $G_{{\rm pure},xz} = \frac{c_0}{4}(N_1/P)^2 + O(\Delta Z)$.
4. **Linear dilatancy & cancellation in $d\mu/d\gamma$:** Under simple shear $\pm\delta\gamma_{xz}$,
   $$\frac{\partial P}{\partial\gamma_{xz}}\Big|_{0^\pm} = -\frac{1}{3}\sum_{\alpha}\mathcal{C}^{\alpha\alpha,xz} = +c_0\mu_{xz} + O(\Delta Z)$$
   (opposite signs on `fwd` vs `rev`!), while the rank-1 term cancels *identically* in $d\mu_{xz}/d\gamma_{xz}|_0 = (G_\parallel - \mu_{xz}\partial P/\partial\gamma_{xz})/P_0 = O(\Delta Z/P_0)$.

### Table 1: Verification of Rank-1 Spectrum and Shear–Bulk Coupling (113 strict-clean states)

| $P_0$ | Type | $n$ | $\langle\Delta Z\rangle$ | $\langle|\hat v_1\cdot\hat\sigma_K|\rangle$ | $\langle\lambda_2/\lambda_1\rangle$ | $\langle\lambda_1/\mathrm{Tr}\,\mathcal{C}_{\rm np}\rangle$ | $\langle\mathcal{C}_{{\rm vol},xz}^{\rm np}/(c_0\mu_{xz})\rangle$ | `neg_full` frac | max LU res |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e-6` | ISO | 7 | 0.012 | `0.99981 ± 0.00005` | `0.0034` | `0.9953` | `1.0552` | `1.00` | `1.0e-13` |
| `1e-6` | SJ | 4 | 0.005 | `0.99722 ± 0.00042` | `0.0010` | `0.9990` | `0.9703` | `1.00` | `1.9e-12` |
| `1e-5` | ISO | 15 | 0.037 | `0.99977 ± 0.00004` | `0.0141` | `0.9756` | `1.0425` | `0.80` | `3.9e-13` |
| `1e-5` | SJ | 10 | 0.039 | `0.99715 ± 0.00024` | `0.0141` | `0.9759` | `1.0146` | `1.00` | `2.4e-13` |
| `1e-4` | ISO | 20 | 0.126 | `0.99979 ± 0.00004` | `0.0364` | `0.9233` | `0.9050` | `0.55` | `1.0e-13` |
| `1e-4` | SJ | 15 | 0.124 | `0.99747 ± 0.00026` | `0.0330` | `0.9323` | `1.0325` | `0.87` | `9.0e-14` |
| `1e-3` | ISO | 21 | 0.412 | `0.99971 ± 0.00004` | `0.0909` | `0.8118` | `1.0926` | `0.38` | `1.3e-13` |
| `1e-3` | SJ | 18 | 0.418 | `0.99767 ± 0.00022` | `0.0958` | `0.8114` | `1.0764` | `0.22` | `2.1e-14` |

Notice `neg_full` (fraction of configurations with $\lambda_{\min}(\mathcal{C}_{\rm full}) < 0$ despite a positive-definite fixed-strain Hessian) reaches `1.00` at $P_0=10^{-6}$ (marginal strain-coupled soft modes in finite periodic boxes) and drops to `0.22–0.38` at $P_0=10^{-3}$. For isotropic states at $P_0=10^{-4}$, residual shear anisotropy decays with system size: $\mathrm{rms}(\mu_{xz})\sqrt{N} = 0.695$ ($N=512,n=11$), $0.143$ ($1024,n=6$), $0.440$ ($2048,n=2$), $0.158$ ($4096,n=1$), consistent with $O(N^{-1/2})$ decay (Baity-Jesi et al. 2017).

---

## 4. State Dependence of the Force Moment $M_f$, Bulk Onset $c_0$, and Finite-Size Checks

Pan, Meng & Jin (`arXiv:2208.08793`) noted $c_0\approx 0.17$ ($M_f\approx 0.50$) and treated $P(f)$ as invariant under shear starting from a single annealing depth ($\varphi_j=0.69$). Pooling our strict-clean data across $N=512\text{–}4096$ reveals a **statistically decisive dependence of both $M_f$ and $c_0$ (hence bulk modulus $B$) on $(\varphi_j,\gamma_j)$**:

### Table 2: Pooled Force Moment $M_f$, $c_0$, and Bulk Modulus ($P_0=10^{-4}$, plus $P_0=10^{-3}$ check)

| State | $n$ ($10^{-4}$) | $\langle\varphi_j\rangle$ | $\langle\gamma_j\rangle$ | $M_f$ ($P_0=10^{-4}$) | $c_0$ ($P_0=10^{-4}$) | $B_{\rm np}$ ($P_0=10^{-4}$) | $M_f$ ($P_0=10^{-3}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `EQ0_ISO` | 7 | `0.6541 ± 0.0015` | `0.000` | `0.5526 ± 0.0060` | `0.1893 ± 0.0019` | `0.1990 ± 0.0014` | `0.5539 ± 0.0035` ($n=8$) |
| `EQ62_ISO` | 6 | `0.6651 ± 0.0005` | `0.000` | `0.5073 ± 0.0082` | `0.1751 ± 0.0032` | `0.1840 ± 0.0031` | — |
| `EQ64_ISO` | 7 | `0.6729 ± 0.0007` | `0.000` | `0.4752 ± 0.0104` | `0.1650 ± 0.0035` | `0.1732 ± 0.0034` | `0.4912 ± 0.0067` ($n=7$) |
| `EQ64_SJ1` | 6 | `0.6660` | `0.072 ± 0.003` | `0.5183 ± 0.0050` | `0.1793 ± 0.0020` | `0.1878 ± 0.0017` | — |
| `EQ64_SJ2` | 5 | `0.6580` | `0.150 ± 0.006` | `0.5361 ± 0.0062` | `0.1851 ± 0.0025` | `0.1957 ± 0.0017` | `0.5439 ± 0.0048` ($n=7$) |
| `EQ62_SJ` | 4 | `0.6510` | `0.200 ± 0.028` | `0.5535 ± 0.0084` | `0.1905 ± 0.0017` | `0.1998 ± 0.0015` | — |

- **Welch $t$-tests on $M_f$:**
  - $P_0=10^{-4}$: `EQ0_ISO` vs `EQ64_ISO`: **`+6.44σ`**; `EQ64_SJ2` vs `EQ64_ISO`: **`+5.04σ`**; `EQ64_SJ1` vs `EQ64_ISO`: **`+3.73σ`**.
  - $P_0=10^{-3}$: `EQ0_ISO` vs `EQ64_ISO`: **`+8.29σ`**; `EQ64_SJ2` vs `EQ64_ISO`: **`+6.39σ`**; `EQ64_SJ1` (`0.5146 ± 0.0086`, $n=7$) vs `EQ64_ISO`: **`+2.16σ`** ($p=0.053$, borderline).
- **Physical meaning:** Deep annealing ($\varphi_{\rm eq}=0\to 0.64$) *broadens* the contact force distribution, lowering $M_f$ by **14%** and $c_0$ (and $B_{\rm np}$) by **13%**; shear jamming monotonically erases that broadening, restoring $M_f$ and $c_0$ back to the rapid-quench limit (`0.553 / 0.190`).
- **System-size convergence of $M_f$ ($P_0=10^{-4}$, no finite-size drift):**
  - `EQ0_ISO`: `0.568` ($N=512$), `0.541` ($1024$), `0.551` ($2048$), `0.532` ($4096$; at $10^{-3}$: `0.557, 0.543, 0.558, 0.560`).
  - `EQ64_ISO`: `0.467` ($512$), `0.484` ($1024$), `0.490` ($2048$) (at $10^{-3}$: `0.494, 0.479, 0.504`).
  - `EQ64_SJ2`: `0.535` ($512$), `0.523` ($1024$), `0.552` ($2048$) (at $10^{-3}$: `0.540, 0.551, 0.545`).
- **Matched-$\Delta\varphi$ cross-check** ($N=1024$, $\Delta\varphi=2.5\times10^{-4}$): `EQ64_ISO` (`s2001`: $P=6.74\times10^{-4}, M_f=0.4928$; `s2002`: $P=2.75\times10^{-4}, M_f=0.4810$) vs `EQ64_SJ1` (`s2001`: $P=2.44\times10^{-4}, M_f=0.5372, \mu_{xz}=0.210, G_\parallel=0.01653, G_{xy}=0.00920$). Comparing matched $\Delta\varphi$ instead of matched $P_0$ reinforces the same $M_f$ shift while creating pressure mismatches due to $\varphi_j$- and $\gamma_j$-dependent bulk moduli and plastic drops during compression.

---

## 5. Pressure-Driven Shear-Modulus Anisotropy Inversion and Virtual-SSS Mechanism

Combining the exact parallel vs. transverse modulus difference across all **$n=43$** strict-clean shear-jammed states ($|\mu_{xz}|>0.08$, $\Delta Z>0.01$, $N=512\text{–}2048$), define $G_\perp \equiv \frac{1}{2}(G_{xy}+G_{yz})$ and
$$c_{\rm AI}(\Delta Z) \equiv \frac{G_\parallel - G_\perp}{\mu_{xz}^2}.$$

### Table 3: Inversion of Shear-Modulus Anisotropy with $\Delta Z$ ($P_0=10^{-5}\to 10^{-3}$)

| $P_0$ | $\langle\Delta Z\rangle$ | $n_{\rm SJ}$ | $c_{\rm AI}^{\rm np}$ | $c_{\rm AI}^{\rm np}-c_0$ | Fraction with $G_\parallel^{\rm np} < G_\perp^{\rm np}$ |
|---|---:|---:|---:|---:|---:|
| `1e-5` | `0.039` | 10 | **`+0.1542 ± 0.0115`** | `-0.0236 ± 0.0103` | **`0.00` (0/10)** |
| `1e-4` | `0.124` | 15 | **`+0.1121 ± 0.0241`** | `-0.0721 ± 0.0237` | **`0.07` (1/15)** |
| `1e-3` | `0.418` | 17 | **`-0.2061 ± 0.0450`** | `-0.4025 ± 0.0452` | **`0.88` (15/17)** |

- Linear fits across $n=43$ SJ states:
  - Zero-prestress: $c_{\rm AI}^{\rm np}(\Delta Z) = 0.2177 - (1.0006\pm 0.1230)\,\Delta Z$ (**$8.1\sigma$ slope**, crossing zero at **$\Delta Z^* = 0.218$**; zero-intercept fit $c_{\rm AI}^{\rm np}-c_0 = -0.9280\,\Delta Z \Rightarrow \Delta Z^* = 0.202$).
  - Full (with pre-stress): $c_{\rm AI}^{\rm full}(\Delta Z) = 0.2627 - 1.1184\,\Delta Z$ (crossing zero at **$\Delta Z^* = 0.235$**).
- Confirmed individually at **every system size** at $P_0=10^{-3}$: e.g., `EQ64_SJ2` has $G_\parallel - G_\perp = -0.00498$ ($N=512$), $-0.00698$ ($1024$), $-0.00300$ ($2048$); `EQ64_SJ1` has $-0.00296$ ($512$), $-0.00160$ ($1024$), $-0.00207$ ($2048$). At $P_0=10^{-6}$, by contrast, `EQ64_SJ1` has $G_\parallel=4.42\times10^{-3}$ vs. $G_{xy}=1\times10^{-5}, G_{yz}=2.2\times10^{-4}$ (**$20\text{–}400\times$ stiffer parallel to preparation shear**).

### Exact Microscopic Mechanism: Diagonal vs. Off-Diagonal Virtual Self-Stress Correlations
Splitting $\mathcal{C}_{\rm virt}$ using the exact dense-SVD projector $\mathcal{P}_{\rm virt} = \sum_{p=1}^{N_{\rm SSS}-1}\mathbf{e}_p\mathbf{e}_p^T$ into its bond-diagonal ($b_1=b_2$) and off-diagonal ($b_1\ne b_2$) parts across $N=512$ clean states ($P_0\in\{10^{-4},10^{-3}\}$, $N_{\rm SSS}\ge 5$, $n=23$ ISO and $n=23$ SJ):

| Component / $(\rho_r\Delta Z)$ | Diagonal ($b_1=b_2$) | Off-diagonal ($b_1\ne b_2$) | Sum (total $\mathcal{C}_{\rm virt}/(\rho_r\Delta Z)$) |
|---|---:|---:|---:|
| **ISO** (`xz,xy,yz` avg) | **`0.0326 ± 0.0001`** | **`+0.0337 ± 0.0020`** | **`0.0663` ($\approx 1/15$)** |
| **SJ transverse** (`xy,yz` avg) | **`0.0328 ± 0.0001`** | **`+0.0305 ± 0.0023`** | **`0.0633`** |
| **SJ parallel** (`xz`) | **`0.0314 ± 0.0002`** | **`+0.0172 ± 0.0021`** | **`0.0486`** |

Two sharp conclusions follow:
1. Pan, Meng & Jin's effective-medium estimate $c_I = 1/30 = 0.0333$ (`arXiv:2208.08793` Eq. S25) captures **only the diagonal ($b_1=b_2$) virtual-SSS term**. In actual 3D frictionless jammed packings, **off-diagonal ($b_1\ne b_2$) virtual-SSS correlations contribute an equal $+1/30$** ($17\sigma$ above zero), doubling the isotropic virtual shear modulus to $\approx \frac{1}{15}\rho_r\Delta Z$ (and similarly yielding $B_{\rm virt}/(\rho_r\Delta Z) = 0.0662\pm0.0019$, $n=41$, vs. unnormalized `ISO` $G_{\rm virt}/\Delta Z = 0.0670\pm0.0011$, `SJ_trans` $=0.0652\pm0.0017$, `SJ_par` $=0.0485\pm0.0021$).
2. The negative anisotropic crossover $-a\,\Delta Z\,\mu_{xz}^2$—and hence the inversion $G_\parallel < G_\perp$ above $\Delta Z^*\approx 0.21$—arises **predominantly from selective depletion of off-diagonal virtual-SSS correlations along the preparation shear plane `xz`** (`+0.0172` vs `+0.0337`, $5.7\sigma$ drop), while the transverse planes remain essentially indistinguishable from isotropic packings.

---

## 6. Initial Tangent Symmetry and Reverse-Shear Transient Unjamming Above $\varphi_J$

### 6.1 Exact Linear Tangent Symmetry vs. Opposite-Sign Dilatancy
At $\gamma=10^{-7}$ on `N512_EQ64_SJ1_s1001_P1e-4`, finite-step AQS matches the exact Cauchy stiffness tensor to 3–4 digits across all four simple-shear directions:
- `fwd`: $G_{\rm init}=+0.0104409$ (exact $+0.0104442$), $dP/d\gamma|_{0^+} = +0.0356909$ (exact $+0.0356954$).
- `rev`: $G_{\rm init}=+0.0104415$ (exact $+0.0104442$), $dP/d\gamma|_{0^-} = -0.0356873$ (exact $-0.0356954$).
- `xy`: $G_{\rm init}=-0.0023455$ (exact $-0.0023677$, confirming a sample with negative initial transverse modulus!).
- `yz`: $G_{\rm init}=+0.0042990$ (exact $+0.0042997$).

Ensemble averages at $N=512, P_0=10^{-4}$ confirm exact `fwd`/`rev` modulus equality and exact opposite-sign dilatancy: `EQ64_SJ1` ($G_0=0.0086$, $dP_0=\pm0.0348$), `EQ64_SJ2` ($0.0036$, $\pm0.0200$), `EQ62_SJ` ($0.0092$, $\pm0.0318$).

### 6.2 Reverse-Shear Transient Unjamming Window (Controlled by $P_0$ and $\gamma_j$)
Because $\partial P/\partial|\gamma_{\rm rev}| = -c_0\mu_0 + O(\Delta Z) < 0$, reverse shear linearly collapses pressure toward zero on the elastic scale $\gamma_{\rm pred} \equiv P_0/(c_0\mu_0)$, **driving even strongly overjammed shear-jammed solids above $\varphi_J$ into complete temporary unjamming ($P=0, Z=0, E=0$) before re-jamming in the reverse direction**:
- **Direction & state specificity ($N=512, P_0=10^{-4}$):**
  - `EQ64_SJ1` ($\varphi_j=0.666>\varphi_J, \gamma_j=0.070$): `rev` unjams **`3/3` (`100%`)**, whereas `fwd` (`Pmin/P0=1.000`), `xy` (`0.762`), `yz` (`0.773`), and `pure` (`0.756`) are **`0%`**.
  - `EQ64_SJ2` ($\varphi_j=0.658, \gamma_j=0.151$): `rev` unjams **`3/3` (`100%`)**, `fwd` (`1.000`) and `xy` (`0.371`) are **`0%`**, while `yz` and `pure` each unjam in `1/2` runs (near-$\varphi_J$ stochastic unjamming).
  - `EQ62_ISO` ($\varphi_j=0.665, \gamma_j=0$, **matched $\varphi_j$ to `EQ64_SJ1`**): **`0%`** unjamming in `fwd` (`0.798`), `rev` (`0.942`), and `xy` (`1.000`)—proving unambiguously that the reverse-unjamming window is controlled by **$\gamma_j$**, not $\varphi_j$ or $P_0$.
  - `EQ64_ISO` ($\varphi_j=0.672, \gamma_j=0$): **`0%`** in all 4 directions (`Pmin/P0=0.896–0.963`).
  - `EQ62_SJ` ($\varphi_j=0.651\le\varphi_J$, 4-seed mean $\gamma_j=0.199$; `rev` $n=2$ subset mean $\gamma_j=0.167$): unjams in all directions after memory erasure, with `rev` entering the widest window ($\gamma_{\rm unj}=0.0044, \gamma_{\rm rej}=0.338$; $\langle\gamma_{\rm rej}\rangle/\langle\gamma_j\rangle=2.02$, $\langle\gamma_{\rm rej}/\gamma_j\rangle=2.07$).

### Table 4: Four-Decade Pressure Scaling of Reverse-Shear Unjamming (`N=512`, `rev`)

| State / seed ($\gamma_j$) | $P_0$ | $\gamma_{\rm pred}=P_0/(c_0\mu_0)$ | $\gamma_{\rm half}$ ($P<\frac12 P_0$) | $\gamma_{\rm unj}$ ($P<10^{-4}P_0$) | $\gamma_{\rm unj}/\gamma_{\rm pred}$ | $\gamma_{\rm rej}$ ($P>10^{-2}P_0$) | $\gamma_{\rm rej}/\gamma_j$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-3` | `0.03039` | `0.02000` | `0.05000` | `1.65` | `0.100` | `1.57` |
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-4` | `0.00301` | `0.00178` | `0.00562` | `1.87` | `0.130` | `2.04` |
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-5` | `0.00031` | `0.00018` | `0.00056` | `1.84` | `0.140` | `2.20` |
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-6` | `0.00003` | `0.00002` | `0.00003` | `1.03` | `0.140` | `2.20` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-3` | `0.02915` | `0.02000` | `0.05000` | `1.72` | `0.120` | `1.53` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-4` | `0.00283` | `0.00178` | `0.00562` | `1.98` | `0.150` | `1.91` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-5` | `0.00028` | `0.00018` | `0.00032` | `1.13` | `0.160` | `2.04` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-6` | `0.00003` | `0.00002` | `0.00003` | `1.15` | `0.150` | `1.91` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-3` | `0.03185` | `0.02000` | `0.05000` | `1.57` | `0.240` | `1.72` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-5` | `0.00043` | `0.00032` | `0.00056` | `1.31` | `0.275` | `1.97` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-6` | `0.00004` | `0.00003` | `0.00006` | `1.26` | `0.275` | `1.97` |
| `EQ64_SJ2 s1002` (`0.1439`) | `1e-4` | `0.00301` | `0.00056` | `0.00316` | `1.05` | `0.300` | `2.08` |
| `EQ64_SJ2 s1003` (`0.1493`) | `1e-4` | `0.00370` | `0.00316` | `0.00562` | `1.52` | `0.250` | `1.67` |

*(Note: `N512_EQ64_SJ2_s1001_P1e-4` had an unconverged `P[0]~1e-11` restart artifact in `match_p` and is excluded from the $\gamma_{\rm pred}$ ratio; its re-jamming strain was also `0.275`, $\gamma_{\rm rej}/\gamma_j=1.97$.)*

Thus the reverse-shear unjamming window obeys a remarkably clean two-scale law: **entry** scales linearly as $\gamma_{\rm unj}\approx (1.0\text{–}2.0)\,P_0/(c_0\mu_0)$ over four decades in $P_0$, while **exit (re-jamming)** stays $P_0$-independent at $\gamma_{\rm rej}\approx 1.7\text{–}2.2\,\gamma_j$ (narrowing slightly at $P_0=10^{-3}$ where $P_0$ reaches $\sim 25\text{–}35\%$ of $P_{\rm ss}$), providing a direct mechanical readout of the jamming strain $\gamma_j$ as the packing sweeps backward across the unjammed basin around $\gamma=0$ toward $-\gamma_j$.

---

## 7. Yielding, Hardening Exponents, Steady-State Flow, and Memory Erasure

- **Directional peak stress $\sigma_Y^{\rm dir}$ & peak friction $\mu_Y^{\rm dir}$ ($N=512, P_0=10^{-4}$):**
  - `EQ64_ISO` ($\varphi_j\approx 0.672$): $\sigma_Y = 8.45\text{–}9.31\times10^{-4}$, $\mu_Y = 0.215\text{–}0.233$ (`fwd,rev,xy,yz`).
  - `EQ64_SJ1` ($\varphi_j=0.666$): $\sigma_Y = 5.24\text{–}6.26\times10^{-4}$, $\mu_Y = 0.223$ (`fwd`), `0.225` (`rev`), `0.202` (`xy`), `0.182` (`yz`), `0.186` (`pure`). Across $P_0=10^{-6}\text{–}10^{-3}$ on `EQ64_SJ1`, $\sigma_Y$ stays nearly constant ($4.3\text{–}7.6\times10^{-4}$) and $\mu_Y\approx 0.17\text{–}0.24$, governed by the common shear-hardened pressure scale $P_{\rm ss}(\varphi)$.
  - `EQ62_ISO` ($\varphi_j\approx 0.665$, matched $\varphi_j$ to `EQ64_SJ1`): $\sigma_Y = 5.18\text{–}5.67\times10^{-4}$, $\mu_Y = 0.174\text{–}0.207$.
  - `EQ64_SJ2` ($\varphi_j=0.658$): $\sigma_Y = 1.95\text{–}3.10\times10^{-4}$, $\mu_Y = 0.174\text{–}0.199$.
  - `EQ0_ISO` ($\varphi_j\approx 0.651$): $\sigma_Y = 3.96\text{–}7.87\times10^{-5}$, $\mu_Y = 0.142\text{–}0.152$; `EQ62_SJ` ($\varphi_j=0.651$): $\sigma_Y = 3.02\text{–}8.33\times10^{-5}$, $\mu_Y = 0.137\text{–}0.190$.
- **Shear-hardening exponents** ($2\text{–}3\,P_0 < P < 0.7\,P_{\rm ss}$, $\gamma\le 0.45$, $N=512, P_0=10^{-4}$):
  - $\Delta Z \sim \sigma^\nu$ gives $\nu\approx 0.44\text{–}0.52$ across `EQ64_ISO`, `EQ64_SJ1`, and `EQ62_ISO` in `fwd`, `rev`, and `xy` (consistent within $N=512$ error bars with Pan–Meng–Jin's $\nu\approx 0.41$).
  - $\mu\sim\sigma^\beta$ is noisier on this modest annealing depth ($\beta\approx 0.12\text{–}0.16$, larger SEMs $\pm 0.04\text{–}0.23$ on `SJ1` where initial $\mu_0=0.186$ is already close to $\mu_{\rm peak}=0.223$, compressing the scaling window).
- **Steady-state flow ($\gamma\in[0.55,0.85]$) — shared EOS determined by $\varphi$ alone:**
  - `EQ64_ISO` ($\varphi\approx 0.672$): $P_{\rm ss}=4.98\text{–}5.28\times10^{-3}$, $\mu_{\rm ss}=0.085\text{–}0.090$, $Z_{\rm ss}=6.92\text{–}6.94$.
  - `EQ64_SJ1` ($\varphi\approx 0.666$): $P_{\rm ss}=2.88\text{–}3.91\times10^{-3}$, $\mu_{\rm ss}=0.081\text{–}0.096$, $Z_{\rm ss}=6.70\text{–}6.80$ — matching **`EQ62_ISO`** ($\varphi\approx 0.665$, $\gamma_j=0$): $P_{\rm ss}=3.00\text{–}3.56\times10^{-3}$, $\mu_{\rm ss}=0.086\text{–}0.091$, $Z_{\rm ss}=6.70\text{–}6.76$.
  - `EQ64_SJ2` ($\varphi\approx 0.658$): $P_{\rm ss}=1.02\text{–}1.30\times10^{-3}$, $\mu_{\rm ss}=0.087\text{–}0.103$, $Z_{\rm ss}=6.38\text{–}6.45$.
  - `EQ0_ISO` ($\varphi\approx 0.651$): $P_{\rm ss}=1.41\text{–}3.51\times10^{-4}$, $\mu_{\rm ss}=0.099\text{–}0.108$, $Z_{\rm ss}=6.03\text{–}6.16$.
  - Note: on `N512_EQ64_SJ1_s1001_P1e-4`, extending strain to $\gamma=1.60$ (`CONV_g16`) confirms plateau convergence: `fwd` $P=3.14\times10^{-3}\,(0.55\text{–}0.85)$ vs $2.84\times10^{-3}\,(0.90\text{–}1.60)$, $\mu=0.087$ vs $0.092$, $Z=6.726$ vs $6.683$; `rev` $P=3.90\times10^{-3}$ vs $3.43\times10^{-3}$, $\mu=0.104$ vs $0.098$, $Z=6.795$ vs $6.745$.
- **Transverse memory erasure:** Under `xy` and `yz` shear from SJ states, $\mu_{xz}(\gamma)/\mu_{xz}(0)$ decays to $1/e$ at $\gamma_{\rm mem}=0.107/0.100$ (`EQ64_SJ1`), $0.140/0.125$ (`EQ64_SJ2`), and $0.105$ (`EQ62_SJ` `xy`), showing near-isotropy between the two orthogonal shear planes `xy` and `yz`.

---

## 8. Numerical Convergence Checks

| Test | Comparison | Result |
|---|---|---|
| Minimum-image | Cell/Verlet vs brute-force $\{-1,0,1\}^3$ | `nc=1503/1503`, `dE=3.05e-20`, `dP=4.47e-19`, `dsxz=2.13e-19` |
| Stiffness solve | SuperLU exact vs centered FD ($\epsilon=10^{-7}$) | `max_abs=2.78e-7`, `max_rel=1.30e-6` (`N512_EQ64_SJ1_s1001_P1e-4`); `1.36e-7 / 6.26e-7` (`test_sj62_p4`) |
| Step size `fwd` | `dg=0.01/ft=1e-11` vs `dg=0.005/ft=1e-12` | `max_rel_P(g<=1e-3)=0.00`; single-seed chaotic `s_pk=6.53e-4` vs `5.14e-4` |
| Tolerance `fwd` | `ft=1e-11` vs `ft=1e-13` (`dg=0.01`) | `max_rel_P(g<=1e-3)=8.82e-9`; `P_mean(g<=0.25)=1.23e-3` vs `1.32e-3` |
| Step size `rev` | `dg=0.01/ft=1e-11` vs `dg=0.005/ft=1e-12` | `max_rel_P(g<=1e-3)=1.14e-8`; `g_unj=0.0050` vs `0.0056`, `g_rej=0.135` vs `0.133` |
| Steady strain | $\gamma\in[0.55,0.85]$ vs $[0.90,1.60]$ | `fwd` `mu=0.087` vs `0.092`, `Z=6.73` vs `6.68`; `rev` `0.104` vs `0.098`, `6.80` vs `6.75` |
| System size ($M_f$) | $N=512, 1024, 2048, 4096$ (`EQ0_ISO`, $10^{-3}$) | `0.557, 0.543, 0.558, 0.560` (zero drift) |

---

## 9. Scope, Limitations, and Open Questions

- **Model & annealing range:** Results apply to 3D continuously polydisperse ($P(D)\sim D^{-3}$) frictionless harmonic spheres prepared by swap MC up to $\varphi_{\rm eq}=0.64$ ($\varphi_j\approx 0.651\text{–}0.675$, reversible SJ branch). Deeper annealing ($\varphi_j\to 0.695$), Hertzian ($\alpha=5/2$) contacts, 2D/4D, frictional contacts, and irreversible high-strain SJ states ($\gamma_j$ beyond the yielding–jamming separation line) are not tested here.
- **Finite-size coverage for nonlinear curves:** Exact $6\times 6$ stiffness tensors span $N=512, 1024, 2048, 4096$, whereas nonlinear AQS shear curves are reported at $N=512$ (the `N=1024` shear batch was halted at the wrap-up cutoff). Thus the quantitative value of $\gamma_{\rm rej}/\gamma_j\approx 1.7\text{–}2.2$ and single-seed fluctuations in $\sigma_Y$ and $\beta$ carry finite-size uncertainty (and we cannot yet distinguish $\gamma_{\rm rej}\to 2\gamma_j$ cleanly from $\gamma_{\rm rej}\sim \gamma_j + \gamma_Y$ at large $N$).
- **Near-jamming sample attrition:** 24 of 137 elastic records failed strict convergence/matching (`max_f>1e-10`, `N_sss<1`, or `|P-P_0|/P_0>0.05`) right near the finite-size unjamming transition (plus `N512_EQ64_SJ2_s1001_P1e-4` in the shear batch).
- **Hardening & Kawasaki–Miyazaki softening exponents:** On our modest annealing range ($\varphi_j\le 0.675$) and $N=512$, the softening window $\Delta\mu\sim\gamma^{1/2}$ is narrow/noisy and $\mu\sim\sigma^\beta$ carries large uncertainty on SJ states; we therefore do not claim precision exponents for $\beta$ or Kawasaki–Miyazaki's $1/2$ scaling in transverse/reverse shear.
- **Prior literature checked (opened full HTML/API only):** `arXiv:2003.10814` (Jin & Yoshino, *PNAS* 2021), `arXiv:2208.08793` (Pan, Meng & Jin, *PNAS Nexus* 2023), `arXiv:2306.13416` (Pan et al., *Phys. Rep.* 2023), `arXiv:2403.01834` (Deng, Pan & Jin 2024), `arXiv:1609.00280` (Baity-Jesi et al., *J. Stat. Phys.* 2017), `arXiv:2604.03651` (Bessho, Kawasaki & Miyazaki, *Soft Matter* 2026). Note: *PRL* 132, 268201 (Kawasaki & Miyazaki 2024) is paywalled with no arXiv preprint found; only its public abstract/search summary was consulted. Exact queries are in `searches.txt`.

---

## 10. Reproduction Command

All files in `submission/PC-001881/` are self-contained (zero `.tmp/` dependencies):
- `jam_plane.cpp` — standalone C++17 3D polydisperse swap-MC / FIRE 2.0 / triclinic AQS simulator
- `elastic_exact.py` — exact sparse SuperLU $6\times 6$ stiffness tensor & rank-1 decomposition
- `deep_analysis.py` — aggregation, statistical tables, regressions, convergence checks
- `run_campaign.py` — full simulation campaign driver
- `reproduce_verify.py` — standalone build + brute-force + exact-vs-FD + dense-SVD + table replay
- `data/` — `elastic_all.jsonl` (135 records), `elastic_N4096.jsonl` (2 records; 137 unique records combined), `conv_fd_elastic_N512_SJ1.txt`, `shear/*.tsv` (98 curves), `jstate/*.json` (41 states), `matched/N512_EQ64_SJ1_s1001_P1e-4.cfg`, `matched/N512_*_P1e-{4,3}.cs` (for full ensemble SVD replay via `svd_diag_offdiag.py`)
- `svd_diag_offdiag.py` — reproduces the Sec. 5 ensemble dense-SVD diagonal vs off-diagonal virtual-SSS table
- `searches.txt` — exact literature search log

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  python3 submission/PC-001881/reproduce_verify.py
```

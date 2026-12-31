# Mechanics and Nonlinear Yielding of Frictionless 3D Sphere Packings Across the Jamming Plane (PC-001881)

## 1. Question and Summary Answer

Problem **PC-001881** asks: *For frictionless disordered sphere packings prepared across the jamming plane $(\varphi_j, \gamma_j)$ and compressed slightly above jamming by a matched amount, which properties of their linear elastic response, nonlinear pre-yield shear response, yielding, and post-yield flow are shared across the jamming plane, and which depend on the jamming density $\varphi_j$, jamming strain $\gamma_j$, contact orientations, and loading direction relative to preparation shear (`fwd` $+\gamma_{xz}$, `rev` $-\gamma_{xz}$, transverse `xy`, `yz`, and pure shear $\epsilon_{xx}-\epsilon_{zz}$)?*

We answer this quantitatively for the **3D continuously polydisperse frictionless harmonic sphere model** of Jin & Yoshino (*PNAS* 2021, `arXiv:2003.10814`) using an exact algebraic/linear-algebraic decomposition, exact sparse direct solves (plus dense SVD verification across the full $N=512$ ensemble) of the full $6\times 6$ anisotropic stiffness tensor across **137 unique states (114 strict-clean)** spanning $N \in \{512, 1024, 2048, 4096\}$, $P_0 \in \{10^{-6}, 10^{-5}, 10^{-4}, 10^{-3}\}$, and 6 jamming-plane ensembles (`EQ0_ISO`, `EQ62_ISO`, `EQ62_SJ`, `EQ64_ISO`, `EQ64_SJ1`, `EQ64_SJ2`), an additional **36-state shear-then-decompress comparison dataset** (`pmj_compare.jsonl`) directly matching the protocol of Pan, Meng & Jin (*PNAS Nexus* 2023, `arXiv:2208.08793`), and **98 converged nonlinear athermal quasi-static (AQS) shear trajectories** across five loading directions (`fwd`, `rev`, `xy`, `yz`, `pure`), four pressure decades, and convergence checks ($\delta\gamma = 0.005$ vs $0.01$, $f_{\rm tol} = 10^{-13}$ vs $10^{-11}$, $\gamma_{\max} = 1.6$, FIRE `max_steps = 300000`, reversibility checks, and finite-difference stiffness verification).

### Summary Classification: Shared vs. Protocol-/State-/Direction-Dependent

| Property | Shared or Dependent? | Quantitative Result (3D polydisperse harmonic spheres) |
|---|---|---|
| **Rank-1 stiffness structure as $\Delta Z\to 0^+$** | **Shared** across entire J-plane | Exact identity $\mathcal{C}_{\rm np} = c_0\,\mu\otimes\mu + \mathcal{C}_{\rm virt}$; top Kelvin eigenvector aligns with $\hat\sigma$ at `0.997–0.9998`, $\lambda_2/\lambda_1 \to 0.0010\text{–}0.0034$ at $P_0=10^{-6}$ (Sec. 3, Table 1) |
| **Parallel vs. transverse elastic scaling ($\Delta Z\to 0^+$)** | **Direction-dependent** (via $\mu_{\alpha\beta}$) | $G_\parallel = c_0\mu_{xz}^2 + O(\Delta Z)$ jumps discontinuously on SJ states; transverse $G_{xy}, G_{yz}, G_{{\rm pure},xz} = O(\Delta Z)$ vanish continuously (Table 1–2) |
| **Shear–bulk coupling & linear dilatancy** | **Direction-dependent** (universal formula) | $\partial P/\partial\gamma_{xz}|_{0^\pm} = \pm c_0\mu_{xz} + O(\Delta Z)$ (`Cv/(c0*mu) = 0.91–1.09`); exact $G_{\rm fwd}(0^+)=G_{\rm rev}(0^-)$ and opposite-sign $dP/d\gamma|_{0^\pm}$ verified to 4 digits (Sec. 3, 6) |
| **Force-moment ratio $M_f$ and bulk onset $c_0$** | **Depends on $(\varphi_j, \gamma_j)$** (extends single-depth `c0≈0.17`) | At $P_0=10^{-4}$ (pooled $N=512\text{–}4096$): `EQ0_ISO` $M_f = 0.5526\pm0.0060$ ($c_0=0.1893\pm0.0019$) drops to `EQ64_ISO` $0.4752\pm0.0104$ ($c_0=0.1650\pm0.0035$, $t=+6.44\sigma$); shear jamming restores it (`EQ64_SJ1`: $0.5183$, $t=+3.73\sigma$; `EQ64_SJ2`: $0.5335$, $t=+4.93\sigma$; `EQ62_SJ`: $0.5535$; $P_0=10^{-3}$: $+8.29\sigma$, $+6.39\sigma$) (Sec. 4) |
| **Isotropic vs. virtual shear modulus $G_{\rm virt}/(\rho_r\Delta Z)$** | **Shared** for ISO & SJ-trans; **suppressed** for SJ-par | Dense SVD split ($N=512$, $n=23$ ISO, $n=24$ SJ): diagonal part $\approx 1/30$ for all (`ISO` $0.0326\pm0.0001$, `SJ_trans` $0.0328\pm0.0001$, `SJ_par` $0.0313\pm0.0002$); **off-diagonal** virtual SSS correlations double `ISO` ($+0.0337\pm0.0020 \to 0.0663\approx 1/15$) and `SJ_trans` ($+0.0308\pm0.0022$), but drop sharply for `SJ_par` ($+0.0176\pm0.0021$, $5.62\sigma$ below `ISO`); pre-stress cancels $+1/30$ back to $G_{\rm full}/(\rho_r\Delta Z)=0.0350\approx 1/30$ in ISO (Sec. 5.2) |
| **Parallel vs. transverse anisotropy inversion with $P_0$** | **Pressure-, protocol-, & $\gamma_j$-dependent sign flip** | Extending Pan–Meng–Jin's $c_{\rm AI}(\Delta Z)=c_0-\alpha\Delta Z$ (`0.15-0.11 dZ` for $G_\parallel-G_{\rm ISO}$ under shear-then-decompress) to within-sample $G_\parallel-G_\perp$ on $n=44$ compressed SJ states ($N=512\text{–}2048$): $c_{\rm AI}^{\rm np}(\Delta Z)\equiv(G_\parallel-G_\perp)_{\rm np}/\mu_{xz}^2 = 0.2175 - (1.0002\pm0.1209)\Delta Z$ ($\Delta Z^*\approx 0.218$; $c_{\rm AI}^{\rm full}: 0.2636-1.1202\Delta Z$, $\Delta Z^*\approx 0.235$). Fraction with $G_\parallel^{\rm np} < G_\perp^{\rm np}$ flips from `0/10` ($10^{-5}$) $\to$ `1/16` (`6%`, $10^{-4}$) $\to$ `15/17` (`88%`, $10^{-3}$). Directly reconciled with Pan–Meng–Jin via observable, weighting, and protocol checks (Sec. 5.1) |
| **Reverse-shear transient unjamming window** | **Depends on $\gamma_j$, $\varphi_j$, $P_0$, and direction** | Quantifying the reverse-shear unjamming/re-jamming noted by Jin & Yoshino (`arXiv:2003.10814`): at $P_0=10^{-4}$ (all 8 SJ samples starting cleanly jammed), `rev` unjams **8/8 (`100%`)** over a wide basin ($\gamma_{\rm rej}\approx 1.7\text{–}2.3\,\gamma_j$). Well above $\varphi_J$ (`EQ64_SJ1`, $\varphi_j=0.666$), `fwd,xy,yz,pure` unjam **0%** across all $P_0$ (as does matched-$\varphi_j$ `EQ62_ISO`, `0%`); closer to $\varphi_J$ (`EQ64_SJ2`, $\varphi_j=0.658$), `fwd` (`1/3`) and `xy,yz,pure` show brief plastic unjamming `6–30×` narrower ($\gamma_{\rm rej}/\gamma_j=0.07\text{–}0.32$) than `rev`. Entry scales over 4 decades as $\gamma_{\rm unj}\approx(1.0\text{–}2.0)P_0/(c_0\mu_0)$ (Sec. 6) |
| **Peak stress $\sigma_Y^{\rm dir}$, peak $\mu_Y^{\rm dir}$** | **Depends mainly on $\varphi_j$ (via hardening); mild direction shift** | Above $\varphi_J$, $\sigma_Y^{\rm dir}$ tracks $P_{\rm ss}(\varphi)$ and is nearly $P_0$-independent (`EQ64_SJ1`: $5.4\text{–}6.2\times10^{-4}$ at $10^{-4}$, $4.5\text{–}7.3\times10^{-4}$ across $10^{-6}\text{–}10^{-3}$). At $P_0=10^{-4}$, $\mu_{\rm peak}$ increases with annealing (`EQ0_ISO` $0.12\text{–}0.14$ vs `EQ64_ISO` $0.22\text{–}0.23$) and is slightly lower for transverse `xy`/`yz`/`pure` (`0.186–0.191`) than `fwd`/`rev` (`0.224/0.225`) on `EQ64_SJ1` (Sec. 7) |
| **Steady-state flow ($P_{\rm ss}, \mu_{\rm ss}, Z_{\rm ss}$)** | **Shared** (depends only on $\varphi$) | Converged runs (`0/1074` unconverged steady-state rows across all 98 curves, `max_f <= 1.0e-11`) collapse across all 4–5 directions and matched-$\varphi$ preparations: `EQ64_SJ1` ($\varphi\approx 0.666$) gives $P_{\rm ss}=3.10\text{–}3.77\times10^{-3}, \mu_{\rm ss}=0.082\text{–}0.093, Z_{\rm ss}=6.71\text{–}6.78$, matching `EQ62_ISO` ($\varphi\approx 0.665$, $\gamma_j=0$) $2.85\text{–}3.37\times10^{-3}, 0.083\text{–}0.091, 6.68\text{–}6.74$. Transverse memory decays over $\gamma_{\rm mem}\approx 0.09\text{–}0.11$ (`xy` $\approx$ `yz`) (Sec. 7) |

---

## 2. Model, Protocols, and Exact Validation

### 2.1 Model
Following Jin & Yoshino (`arXiv:2003.10814`, Sec. S1) and Pan, Meng & Jin (`arXiv:2208.08793`):
- $N$ frictionless spheres in 3D periodic triclinic box $H$ (fractional coordinates $\mathbf{f}_i\in[0,1)^3$, $\mathbf{r}_i = H\mathbf{f}_i$, lattice-reduced after each shear increment to keep $|\text{tilt}|\le 0.5$).
- Continuous diameter distribution $P(D)\propto D^{-3}$ on $[D_{\min}, D_{\min}/0.45]$ with per-sample rescaling $\overline{D}=1$ ($D_{\min}=0.725$, $D_{\max}=1.6111$, $\overline{D^3}=(1+0.45)^2/(4\times0.45)=1.168056$, mean particle volume $v_p = \frac{\pi}{6}\overline{D^3}=0.611592$).
- Harmonic repulsive pair potential $U(r_{ij}) = \frac{1}{2}(1-r_{ij}/D_{ij})^2\,\Theta(D_{ij}-r_{ij})$, $D_{ij}=(D_i+D_j)/2$, unit energy $\epsilon=1$ and mass $m=1$. Bond stiffness $k_b=1/D_b^2$, dimensionless overlap $s_b=1-r_b/D_b$, repulsive force $f_b=s_b/D_b$, pre-stress factor $g_b=-f_b/r_b$.
- Virial compressive stress $\sigma_{\alpha\beta}^{\rm vir} = \frac{1}{V}\sum_b f_b r_b n_b^\alpha n_b^\beta$, pressure $P=\frac{1}{3}\mathrm{Tr}\,\sigma^{\rm vir}$, opposing shear stress $\tau_{\alpha\beta} = +\frac{1}{V}\frac{\partial E}{\partial \gamma_{\alpha\beta}} = -\sigma_{\alpha\beta}^{\rm vir}$, and macroscopic friction $\mu_{\alpha\beta} = \tau_{\alpha\beta}/P$ (so $\mu_{xz}>0$ after $+\gamma_{xz}$ preparation shear). Note that Pan, Meng & Jin (`arXiv:2208.08793`, Materials and Methods) normalize virial stress and moduli by $N_{\rm NR}$ rather than $V$, so $G^{\rm PMJ} = G/\rho_r$ and $c_0^{\rm PMJ} = c_0/\rho_r$ with $\rho_r = N_r/V = f_{\rm NR}\varphi/v_p \approx 1.00\text{–}1.08$.

### 2.2 Jamming-Plane Preparation & Matched Compression
- Parent hard-sphere configurations prepared by swap MC (25% diameter-swap moves, 75% translations) at $\varphi_{\rm eq}=0$ (rapid quench), $0.62$, and $0.64$ (`N=512`: 1500/2500 final sweeps, `acc_s≈0.030–0.043`, `msd≈0.009–0.017`; `N=1024`: 1500/2500; `N=2048`: 1800; `N=4096`: 1000). **Scope note:** those modest swap-MC sweep counts access $\varphi_j\approx 0.672\text{–}0.675$ at $\varphi_{\rm eq}=0.64$ (smaller than Jin & Yoshino's ultra-equilibrated $\varphi_j\approx 0.695$, while already providing a wide $+0.020$ separation above rapid-quench $\varphi_J\approx 0.651\text{–}0.656$).
- Six ensembles spanning $(\varphi_j,\gamma_j)$: `EQ0_ISO` ($\varphi_{\rm eq}=0,\gamma_j=0$), `EQ62_ISO` ($0.62,0$), `EQ62_SJ` ($0.62,\varphi_j=0.651$), `EQ64_ISO` ($0.64,0$), `EQ64_SJ1` ($0.64,\varphi_j=0.666$), `EQ64_SJ2` ($0.64,\varphi_j=0.658$). Shear-jammed states are produced by shearing unjammed packings in $+xz$ at fixed $\varphi_j$ until jamming ($P>10^{-5}\to$ bisection to $P\approx 5\times10^{-7}$).
- Note on reversibility (`reversibility_check`): reversing all four tested SJ configurations (`N512_EQ64_SJ1/SJ2_s1001`, `N1024_EQ64_SJ1/SJ2_s2001`) by $-\gamma_j$ unjams them completely to `P=0, max_f=0, e=0`.
- Matched compression (`match_p`): isotropic rescaling at fixed shear strain with FIRE 2.0 minimization ($dt_{\max}=0.22$, $\alpha_{\min}=0.02$, half-step rewind, ballistic energy safeguard, flat Cartesian Verlet neighbor list) to $P_0\in\{10^{-6},10^{-5},10^{-4},10^{-3}\}$ ($f_{\rm tol}=10^{-13}$). If the initial $2\times$-growing bracket skips across a small plastic pressure drop (as occurred on `N512_EQ64_SJ2_s1001_P1e-4`), a conservative retry (`step_scale=0.5`, `step_grow=1.35`, never selecting an unjammed lower bracket over a jammed upper state) recovers the smooth elastic branch cleanly (`phi=0.65839`, `P=9.999e-5`, `N_sss=28`, `max_f=6.4e-14`). Additional matched-$\Delta\varphi=2.5\times10^{-4}$ check run at $N=1024$.
- Strict quality filter for static elasticity: `max_f < 1e-10`, $N_{\rm SSS} \ge 1$, and $|P-P_0|/P_0 < 0.05$ (keeps **114 / 137** unique records; 23 dropped right near the finite-size unjamming threshold, mostly at $P_0=10^{-6},10^{-5}$).

### 2.3 Code & Solver Verification
- **Minimum-image brute-force check** (`jam_plane brute_check` vs $O(N^2)$ sum over $\{-1,0,1\}^3$ lattice shifts): exact contact count match (`1472/1472`), `dE=4.57e-20`, `dP=1.76e-19`, `dsxz=2.54e-18` on `N512_EQ64_SJ1_s1001_P1e-4.cfg` inside `reproduce_verify.py`.
- **Exact stiffness tensor vs. finite-difference AQS** (`elastic_exact.py` SuperLU direct solve with exact pre-stress vs `fd_elastic` centered finite difference at $\epsilon=10^{-7}, f_{\rm tol}=10^{-14}$): `max_res <= 1.9e-12` (typically `1e-14`), all 36 Cauchy entries match to `max_abs = 2.78e-7` (`max_rel = 1.30e-6`) on `N512_EQ64_SJ1_s1001_P1e-4` (at the $f_{\rm tol}/\epsilon \sim 10^{-7}$ floor). Exact Cauchy-stress conversion: $C^{\rm Cauchy}_{AB} = -C^{\rm full}_{AB} + \tfrac{1}{2}(E_B\sigma^{\rm vir}+\sigma^{\rm vir}E_B)_{A} - (\mathrm{Tr}\,E_B)\sigma^{\rm vir}_A$.
- **Independent dense-SVD verification** (`reproduce_verify.py` and `svd_diag_offdiag.py`): builds scaled equilibrium matrix $\tilde{\mathcal{S}}$ directly, takes full SVD to obtain $\ker(\tilde{\mathcal{S}}^T)$, and verifies $\|\mathcal{C}_{\rm np}^{\rm SVD}-\mathcal{C}_{\rm np}^{\rm LU}\|_\infty = 1.06\times 10^{-15}$ and $\|\mathcal{C}_{(0)}^{\rm SVD}-\mathcal{C}_{(0)}\|_\infty = 1.94\times 10^{-16}$. All 47 clean $N=512$ matched `.cs` files ($P_0\in\{10^{-4},10^{-3}\}$) are included in `data/matched/` for full ensemble SVD replay.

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

*(Relation to Wyart 2005 and Pan, Meng & Jin `arXiv:2208.08793` SI Sec. S6.3–S6.6: Pan, Meng & Jin wrote the state-of-self-stress expansion in monodisperse spring-network approximation and approximated $\mathcal{C}_{\rm AI}^{\alpha\beta,\gamma\delta}\approx c_{\alpha\beta,\gamma\delta}(\Delta Z)\mu_{\alpha\beta}\mu_{\gamma\delta}$ with $c_0=\frac{1}{3}\langle f\rangle^2/\langle f^2\rangle$ per non-rattler particle; the proposition above retains exact polydispersity $D_b$ and box volume $V$, isolates the exact rank-1 real-force term $c_0\mu_A\mu_B$ without dropping the $b_1=b_2$ diagonal or assuming bond-force factorization, and proves $\mathcal{C}_{\rm virt}\succeq 0$.)*

**Immediate Corollaries (all directly verified below):**
1. **Density factor in $c_0$:** Because $c_0$ carries $\rho_r = f_{\rm NR}\varphi/v_p$ explicitly (verified numerically: $c_0 / (Z_{\rm NR}\rho_r M_f / 18) = 0.9989\pm0.0008$, $n=75$ at $P_0\in\{10^{-4},10^{-3}\}$), volumetric $c_0$ scales linearly with $\rho_r$ in addition to $M_f$.
2. **Kelvin-basis spectrum:** As $\Delta Z\to 0^+$, $\mathcal{C}_{\rm np}$ has 1 $O(1)$ eigenvalue $\lambda_1 = c_0\|\boldsymbol\mu_K\|^2\approx c_0(3+2\mu_{xz}^2)$ aligned with $\hat\sigma$, and 5 soft $O(\Delta Z)$ eigenvalues.
3. **Parallel vs. transverse:** $G_\parallel = c_0\mu_{xz}^2 + O(\Delta Z)$ jumps discontinuously for $\gamma_j>0$; transverse simple shears $G_{xy}, G_{yz} = O(\Delta Z)$ vanish continuously (since $\mu_{xy},\mu_{yz}=O(N^{-1/2})$); orthogonal pure shear $G_{{\rm pure},xz} = \frac{c_0}{4}(N_1/P)^2 + O(\Delta Z)$.
4. **Linear dilatancy & cancellation in $d\mu/d\gamma$:** Under simple shear $\pm\delta\gamma_{xz}$,
   $$\frac{\partial P}{\partial\gamma_{xz}}\Big|_{0^\pm} = -\frac{1}{3}\sum_{\alpha}\mathcal{C}^{\alpha\alpha,xz} = +c_0\mu_{xz} + O(\Delta Z)$$
   (opposite signs on `fwd` vs `rev`!), while the rank-1 term cancels *identically* in $d\mu_{xz}/d\gamma_{xz}|_0 = (G_\parallel - \mu_{xz}\partial P/\partial\gamma_{xz})/P_0 = O(\Delta Z/P_0)$.

### Table 1: Verification of Rank-1 Spectrum and Shear–Bulk Coupling (114 strict-clean states)

| $P_0$ | Type | $n$ | $\langle\Delta Z\rangle$ | $\langle|\hat v_1\cdot\hat\sigma_K|\rangle$ | $\langle\lambda_2/\lambda_1\rangle$ | $\langle\lambda_1/\mathrm{Tr}\,\mathcal{C}_{\rm np}\rangle$ | $\langle\mathcal{C}_{{\rm vol},xz}^{\rm np}/(c_0\mu_{xz})\rangle$ | `neg_full` frac | max LU res |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `1e-6` | ISO | 7 | 0.012 | `0.99981 ± 0.00005` | `0.0034` | `0.9953` | `1.0552` | `1.00` | `1.0e-13` |
| `1e-6` | SJ | 4 | 0.005 | `0.99722 ± 0.00042` | `0.0010` | `0.9990` | `0.9703` | `1.00` | `1.9e-12` |
| `1e-5` | ISO | 15 | 0.037 | `0.99977 ± 0.00004` | `0.0141` | `0.9756` | `1.0425` | `0.80` | `3.9e-13` |
| `1e-5` | SJ | 10 | 0.039 | `0.99715 ± 0.00024` | `0.0141` | `0.9759` | `1.0146` | `1.00` | `2.4e-13` |
| `1e-4` | ISO | 20 | 0.126 | `0.99979 ± 0.00004` | `0.0364` | `0.9233` | `0.9050` | `0.55` | `1.0e-13` |
| `1e-4` | SJ | 16 | 0.124 | `0.99753 ± 0.00025` | `0.0331` | `0.9321` | `1.0389` | `0.81` | `9.0e-14` |
| `1e-3` | ISO | 21 | 0.412 | `0.99971 ± 0.00004` | `0.0909` | `0.8118` | `1.0926` | `0.38` | `1.3e-13` |
| `1e-3` | SJ | 18 | 0.418 | `0.99767 ± 0.00022` | `0.0958` | `0.8114` | `1.0764` | `0.22` | `2.1e-14` |

Notice `neg_full` (fraction of configurations with $\lambda_{\min}(\mathcal{C}_{\rm full}) < 0$ despite a positive-definite fixed-strain Hessian) reaches `1.00` at $P_0=10^{-6}$ (marginal strain-coupled soft modes in finite periodic boxes) and drops to `0.22–0.38` at $P_0=10^{-3}$. For isotropic states at $P_0=10^{-4}$, residual shear anisotropy decays with system size: $\mathrm{rms}(\mu_{xz})\sqrt{N} = 0.695$ ($N=512,n=11$), $0.143$ ($1024,n=6$), $0.440$ ($2048,n=2$), $0.158$ ($4096,n=1$), consistent with $O(N^{-1/2})$ decay (Baity-Jesi et al. 2017).

---

## 4. State Dependence of the Force Moment $M_f$, Bulk Onset $c_0$, and Finite-Size Checks

Pan, Meng & Jin (`arXiv:2208.08793`, Eq. 4, Fig. 6, Fig. S6) reported $\langle f\rangle^2/\langle f^2\rangle\approx 0.50$, giving $c_0^{\rm PMJ} \approx 0.17$ (per non-rattler particle; simulation intercept $0.146\text{–}0.15$ at $\varphi_j=0.69$), and noted that $p(f)$ did not change appreciably with $\mu$ at that single annealing depth. Pooling our strict-clean data across $N=512\text{–}4096$ across the full $(\varphi_j,\gamma_j)$ plane reveals a **statistically decisive dependence of both $M_f$ and $c_0$ (hence bulk modulus $B$) on $(\varphi_j,\gamma_j)$**:

### Table 2: Pooled Force Moment $M_f$, $c_0$, and Bulk Modulus ($P_0=10^{-4}$, plus $P_0=10^{-3}$ check)

| State | $n$ ($10^{-4}$) | $\langle\varphi_j\rangle$ | $\langle\gamma_j\rangle$ | $M_f$ ($P_0=10^{-4}$) | $c_0$ ($P_0=10^{-4}$) | $B_{\rm np}$ ($P_0=10^{-4}$) | $M_f$ ($P_0=10^{-3}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `EQ0_ISO` | 7 | `0.6541 ± 0.0015` | `0.000` | `0.5526 ± 0.0060` | `0.1893 ± 0.0019` | `0.1990 ± 0.0014` | `0.5539 ± 0.0035` ($n=8$) |
| `EQ62_ISO` | 6 | `0.6651 ± 0.0005` | `0.000` | `0.5073 ± 0.0082` | `0.1751 ± 0.0032` | `0.1840 ± 0.0031` | `0.5304 ± 0.0094` ($n=6$) |
| `EQ64_ISO` | 7 | `0.6729 ± 0.0007` | `0.000` | `0.4752 ± 0.0104` | `0.1650 ± 0.0035` | `0.1732 ± 0.0034` | `0.4912 ± 0.0067` ($n=7$) |
| `EQ64_SJ1` | 6 | `0.6660` | `0.072 ± 0.003` | `0.5183 ± 0.0050` | `0.1793 ± 0.0020` | `0.1878 ± 0.0017` | `0.5146 ± 0.0086` ($n=7$) |
| `EQ64_SJ2` | 6 | `0.6580` | `0.148 ± 0.005` | `0.5335 ± 0.0057` | `0.1835 ± 0.0026` | `0.1939 ± 0.0022` | `0.5439 ± 0.0048` ($n=7$) |
| `EQ62_SJ` | 4 | `0.6510` | `0.199 ± 0.027` | `0.5535 ± 0.0084` | `0.1905 ± 0.0017` | `0.1998 ± 0.0015` | `0.5506 ± 0.0072` ($n=4$) |

- **Welch $t$-tests on $M_f$:**
  - $P_0=10^{-4}$: `EQ0_ISO` vs `EQ64_ISO`: **`+6.44σ`** ($p=8.8\times10^{-5}$); `EQ64_SJ2` vs `EQ64_ISO`: **`+4.93σ`** ($p=7.8\times10^{-4}$); `EQ64_SJ1` vs `EQ64_ISO`: **`+3.73σ`** ($p=5.1\times10^{-3}$).
  - $P_0=10^{-3}$: `EQ0_ISO` vs `EQ64_ISO`: **`+8.29σ`** ($p=1.5\times10^{-5}$); `EQ64_SJ2` vs `EQ64_ISO`: **`+6.39σ`** ($p=5.4\times10^{-5}$); `EQ64_SJ1` vs `EQ64_ISO`: **`+2.16σ`** ($p=0.053$, borderline).
- **Physical meaning & bulk-modulus check against Pan–Meng–Jin Fig. 8A:** Deep annealing ($\varphi_{\rm eq}=0\to 0.64$) *broadens* the contact force distribution, lowering $M_f$ by **14%** and $c_0$ (and $B_{\rm np}$) by **13%**; shear jamming monotonically erases that broadening, restoring $M_f$ and $c_0$ back to the rapid-quench limit (`0.553 / 0.190`). Converting our full bulk modulus to Pan–Meng–Jin's per-non-rattler-particle units ($B_{\rm full}/\rho_r$) confirms monotonic continuity straight into their Fig. 8A fit at $\varphi_j=0.690$ (`0.146 + 0.0897 dZ`): `EQ0_ISO` ($\varphi_j\approx 0.654$, $n=25$) gives `0.1851 + 0.0722 dZ`, `EQ62_ISO` ($0.665$, $n=17$) gives `0.1687 + 0.0655 dZ`, and `EQ64_ISO` ($0.673$, $n=23$) gives `0.1537 + 0.0825 dZ`, while shear jamming lifts the intercept back up (`EQ64_SJ1` `0.1708 + 0.0684 dZ`, `EQ64_SJ2` `0.1776 + 0.0773 dZ`).
- **System-size convergence of $M_f$ ($P_0=10^{-4}$, no finite-size drift):**
  - `EQ0_ISO`: `0.568` ($N=512$), `0.541` ($1024$), `0.551` ($2048$), `0.532` ($4096$; at $10^{-3}$: `0.557, 0.543, 0.558, 0.560`).
  - `EQ64_ISO`: `0.467` ($512$), `0.484` ($1024$), `0.490` ($2048$) (at $10^{-3}$: `0.494, 0.479, 0.504`).
  - `EQ64_SJ2`: `0.532` ($512$), `0.523` ($1024$), `0.552` ($2048$) (at $10^{-3}$: `0.540, 0.551, 0.545`).
- **Matched-$\Delta\varphi$ cross-check** ($N=1024$, $\Delta\varphi=2.5\times10^{-4}$): `EQ64_ISO` (`s2001`: $P=6.74\times10^{-4}, M_f=0.4928$; `s2002`: $P=2.75\times10^{-4}, M_f=0.4810$) vs `EQ64_SJ1` (`s2001`: $P=2.44\times10^{-4}, M_f=0.5372, \mu_{xz}=0.210, G_\parallel=0.01653, G_{xy}=0.00920$). Comparing matched $\Delta\varphi$ instead of matched $P_0$ reinforces the same $M_f$ shift while creating pressure mismatches due to $\varphi_j$- and $\gamma_j$-dependent bulk moduli and plastic drops during compression.

---

## 5. Pressure-Driven Shear-Modulus Anisotropy Inversion, Comparison with Pan–Meng–Jin, and Virtual-SSS Mechanism

Pan, Meng & Jin (`arXiv:2208.08793`, Eqs. 3–4, Fig. 6, and SI Eqs. S35–S36) showed that the anisotropic contribution to the parallel shear modulus obeys $G_{\rm AI} = c_{\rm AI}(\Delta Z)\,\mu^2$ with a negative linear correction from virtual states of self-stress, $c_{\rm AI}(\Delta Z) = c_0 - \alpha\,\Delta Z$. In their simulations (deeply annealed isotropic $\varphi_j = 0.69$ packings sheared in $+xz$ and then decompressed at fixed $\gamma$ to constant $\Delta Z_0$, with stress/moduli normalized by $N_{\rm NR}$ and $G_{\rm AI}^{\rm PMJ}\equiv G_\parallel^{\rm full}(\Delta Z_0,\mu) - G_{\rm ISO}^{\rm full}(\Delta Z_0, 0)$), they fitted $c_{\rm AI}^{\rm sim}(\Delta Z) = 0.15 - 0.11\,\Delta Z$, which remains strictly positive throughout their measured range ($\Delta Z_0 \le 0.41$).

Here we compare the **parallel and transverse shear moduli within the same shear-jammed packing** across all **$n=44$** strict-clean compressed SJ states ($|\mu_{xz}|>0.08$, $\Delta Z>0.01$, $N=512\text{–}2048$; 10 at $10^{-5}$, 16 at $10^{-4}$, 17 at $10^{-3}$, plus 1 $N=1024$ matched-$\Delta\varphi$ state). Defining $G_\perp \equiv \frac{1}{2}(G_{xy}+G_{yz})$ and
$$c_{\rm AI}^{\rm np}(\Delta Z) \equiv \frac{(G_\parallel - G_\perp)_{\rm np}}{\mu_{xz}^2}, \qquad c_{\rm AI}^{\rm full}(\Delta Z) \equiv \frac{(G_\parallel - G_\perp)_{\rm full}}{\mu_{xz}^2},$$
we observe a **sign inversion ($G_\parallel < G_\perp$) at moderate compression ($\Delta Z^* \approx 0.22$)**:

### Table 3: Inversion of Shear-Modulus Anisotropy with $\Delta Z$ ($P_0=10^{-5}\to 10^{-3}$)

| $P_0$ | $\langle\Delta Z\rangle$ | $n_{\rm SJ}$ | $c_{\rm AI}^{\rm np}$ | $c_{\rm AI}^{\rm np}-c_0$ | Fraction with $G_\parallel^{\rm np} < G_\perp^{\rm np}$ |
|---|---:|---:|---:|---:|---:|
| `1e-5` | `0.039` | 10 | **`+0.1542 ± 0.0115`** | `-0.0236 ± 0.0103` | **`0.00` (0/10)** |
| `1e-4` | `0.124` | 16 | **`+0.1110 ± 0.0226`** | `-0.0727 ± 0.0221` | **`0.06` (1/16)** |
| `1e-3` | `0.418` | 17 | **`-0.2061 ± 0.0450`** | `-0.4025 ± 0.0452` | **`0.88` (15/17)** |

- Linear fits across $n=44$ compressed SJ states:
  - Zero-prestress: $c_{\rm AI}^{\rm np}(\Delta Z) = 0.2175 - (1.0002\pm 0.1209)\,\Delta Z$ (**$8.3\sigma$ slope**, crossing zero at **$\Delta Z^* = 0.218$**; zero-intercept fit $c_{\rm AI}^{\rm np}-c_0 = -0.9270\,\Delta Z \Rightarrow \Delta Z^* = 0.202$).
  - Full (with pre-stress): $c_{\rm AI}^{\rm full}(\Delta Z) = 0.2636 - (1.1202\pm 0.1576)\,\Delta Z$ (**$7.1\sigma$ slope**, crossing zero at **$\Delta Z^* = 0.235$**).
- Confirmed individually at **every system size** at $P_0=10^{-3}$: e.g., `EQ64_SJ2` has $G_\parallel^{\rm np} - G_\perp^{\rm np} = -0.00498$ ($N=512$), $-0.00698$ ($1024$), $-0.00300$ ($2048$); `EQ64_SJ1` has $-0.00296$ ($512$), $-0.00160$ ($1024$), $-0.00207$ ($2048$). At $P_0=10^{-6}$, by contrast, `EQ64_SJ1` has $G_\parallel^{\rm np}=4.42\times10^{-3}$ vs. $G_{xy}^{\rm np}=1\times10^{-5}, G_{yz}^{\rm np}=2.2\times10^{-4}$ ($20\text{–}400\times$ stiffer parallel to preparation shear).

### 5.1 Quantitative Reconciliation with Pan, Meng & Jin (`0.15 - 0.11 dZ` vs `0.2175 - 1.0002 dZ`)
To explain directly why our compressed-SJ fit ($0.2175 - 1.0002\,\Delta Z$) has a higher intercept and a much steeper negative slope than Pan, Meng & Jin's $c_{\rm AI}^{\rm sim}(\Delta Z) = 0.15 - 0.11\,\Delta Z$, we both re-analyzed our $n=44$ SJ states with their exact observable/estimator and ran a controlled **36-state shear-then-decompress ensemble** (`pmj_compare.py`, `data/pmj_compare.jsonl`: $N=512$ `EQ64_ISO` seeds `1001–1004` sheared to $\gamma\in\{0.03,0.06,0.10\}$ and decompressed at fixed $\gamma$ to $P_0\in\{10^{-5},10^{-4},10^{-3}\}$). Four distinct effects account for the entire difference:

1. **Normalization and annealing depth (intercept `0.15` vs `0.218`):** Pan–Meng–Jin normalize stress and moduli by $N_{\rm NR}$ rather than $V$ ($c_0^{\rm PMJ} = c_0/\rho_r$, with $\rho_r \approx 1.01\text{–}1.06$) and work at deeper annealing ($\varphi_j=0.69$), where $M_f$ and $c_0$ are smaller (Sec. 4; their $c_0^{\rm PMJ}\approx 0.15\text{–}0.17$ vs our volumetric SJ $c_0\approx 0.175\text{–}0.205$).
2. **Observable ($G_\parallel - G_\perp$ vs $G_\parallel - G_{\rm ISO}$, and zero-prestress vs full):** Pan–Meng–Jin measure only $G_\parallel^{\rm full}$ and subtract a separate isotropic baseline $G_{\rm ISO}^{\rm full}(\Delta Z_0)$, whereas we compare $G_\parallel - G_\perp$ within the same anisotropic packing. On the `n=36` shear-then-decompress ensemble (`pmj_compare.jsonl`), at $P_0=10^{-3}$ ($\Delta Z = 0.412$, $n=12$, $\langle\mu\rangle=0.161$), Pan–Meng–Jin's observable stays **positive** (`OLS[(G_par - G_ISO)_full/rho_r vs mu^2] = +0.1506`, consistent with `+0.1289` at $10^{-5}$ and `+0.0948` at $10^{-4}$, matching their positive $+0.10\text{–}0.15$ range), **yet $G_\parallel < G_\perp$ still occurs in `7/12` (`58%`) of the exact same configurations** (`OLS[(G_par - G_perp)_np] = -0.0340`, `full = -0.1145`), because the transverse shear modulus $G_\perp$ rises *above* $G_{\rm ISO}$ while $G_{{\rm virt},\parallel}$ is depleted (`Gvirt_par/dZ = 0.0541` vs `Gvirt_perp/dZ = 0.0695`).
3. **Estimator weighting and $\mu$ range ($\Delta G_{\rm virt}/\Delta Z$ does not scale strictly as $\mu^2$):** Pan–Meng–Jin fit the $\mu^2$-weighted regression slope over $\mu\in[0,0.30]$ ($\mu^2\le 0.09$), whereas our SJ states span smaller $\mu\in[0.10,0.21]$. Across our $n=44$ compressed SJ states, $(G_{{\rm virt},\parallel} - G_{{\rm virt},\perp})/\Delta Z \approx -0.0165$ is essentially uncorrelated with $\mu_{xz}^2$ ($r = -0.003$; weakly correlated with fabric anisotropy $R_A$, $r = -0.229$), rather than vanishing strictly as $-\alpha\Delta Z\,\mu^2$. Dividing by $\mu_{xz}^2$ therefore amplifies smaller-$\mu$ states (`EQ62_SJ`/`EQ64_SJ2`, $\mu\approx 0.10\text{–}0.14$): switching on the *same* $n=44$ SJ dataset from the unweighted per-sample ratio (`0.2175 - 1.0002 dZ`) to through-origin OLS vs $\mu^2$ at each $P_0$ lowers the slope to `0.1998 - 0.7820 dZ` for $(G_\parallel-G_\perp)_{\rm np}$ (`+0.155, +0.122, -0.131`) and `0.1932 - 0.5763 dZ` for $(G_\parallel-G_{\rm ISO})_{\rm full}/\rho_r$ (`+0.177, +0.113, -0.046`).
4. **Protocol path (shear-jam-then-compress vs shear-then-decompress):** Even for the *identical* observable $(G_\parallel-G_\perp)_{\rm np}/\mu_{xz}^2$ and matched $\mu\approx 0.15\text{–}0.16$, isotropically compressing a shear-jammed state from $\Delta Z\to 0$ gives a steeper inversion (`0.2175 - 1.0002 dZ`, `88%` inverted at $10^{-3}$) than shearing an isotropic state and decompressing (`0.1737 - (0.5983\pm 0.1240)\,\Delta Z`, `58%` inverted at $10^{-3}$; OLS slope `-0.481`), and turns $(G_\parallel-G_{\rm ISO})_{\rm full}/\rho_r$ slightly negative at $10^{-3}$ (`-0.046`) whereas shear-then-decompress keeps it positive (`+0.151`). Physically, adding $\Delta Z\approx 0.42$ contacts by isotropic compression dilutes $\mu_{xz}$ (from `0.180` at $10^{-5}$ to `0.152` at $10^{-3}$) and retains near-isotropic negative pre-stress softening at $P_0=10^{-3}$ ($G_{\parallel,\rm pre}=-0.01260$, $G_{\perp,\rm pre}=-0.01198$, vs isotropic $-0.01372$), whereas decompression opens weak buckling-prone contacts and reduces negative pre-stress softening ($G_{\parallel,\rm pre}=-0.00881$, lifting $G_\parallel^{\rm full}=0.01875$ above $G_{\rm ISO}^{\rm full}=0.01482$ even while $G_\parallel^{\rm np}=0.02756 < G_\perp^{\rm np}=0.02881$).

Thus Pan–Meng–Jin's linear-decay form $c_0-\alpha\Delta Z$ is confirmed qualitatively, but the effective slope $\alpha$ is not universal: it depends on whether $G_\perp$ or $G_{\rm ISO}$ is subtracted, on the $\mu$ range (since $\Delta G_{\rm virt}/\Delta Z$ does not scale cleanly as $\mu^2$), and on the compression vs. decompression path in the $(\varphi,\gamma)$ plane.

### 5.2 Exact Microscopic Mechanism: Diagonal vs. Off-Diagonal Virtual Self-Stress Correlations & Pre-Stress Cancellation
Splitting $\mathcal{C}_{\rm virt}$ using the exact dense-SVD projector $\mathcal{P}_{\rm virt} = \sum_{p=1}^{N_{\rm SSS}-1}\mathbf{e}_p\mathbf{e}_p^T$ into its bond-diagonal ($b_1=b_2$) and off-diagonal ($b_1\ne b_2$) parts across all clean $N=512$ states ($P_0\in\{10^{-4},10^{-3}\}$, $N_{\rm SSS}\ge 5$, $n=23$ ISO and $n=24$ SJ; replayed directly by `svd_diag_offdiag.py`):

| Component / $(\rho_r\Delta Z)$ | Diagonal ($b_1=b_2$) | Off-diagonal ($b_1\ne b_2$) | Sum (total $\mathcal{C}_{\rm virt}/(\rho_r\Delta Z)$) |
|---|---:|---:|---:|
| **ISO** (`xz,xy,yz` avg, $n=23$) | **`0.0326 ± 0.0001`** | **`+0.0337 ± 0.0020`** | **`0.0663` ($\approx 1/15$)** |
| **SJ transverse** (`xy,yz` avg, $n=24$) | **`0.0328 ± 0.0001`** | **`+0.0308 ± 0.0022`** | **`0.0636`** |
| **SJ parallel** (`xz`, $n=24$) | **`0.0313 ± 0.0002`** | **`+0.0176 ± 0.0021`** | **`0.0489`** |
| **PMJ-decompress trans** (`xy,yz`, $n=24$) | **`0.0327 ± 0.0001`** | **`+0.0326 ± 0.0018`** | **`0.0653`** |
| **PMJ-decompress par** (`xz`, $n=24$) | **`0.0318 ± 0.0002`** | **`+0.0209 ± 0.0027`** | **`0.0527`** |

Three sharp conclusions follow:
1. Pan, Meng & Jin's effective-medium estimate $c_I = 1/30 = 0.0333$ (`arXiv:2208.08793` Eq. S25, derived for the zero-prestress spring network) captures **only the diagonal ($b_1=b_2$) virtual-SSS term**. In actual 3D frictionless jammed packings, **off-diagonal ($b_1\ne b_2$) virtual-SSS correlations contribute an equal $+1/30$** ($17\sigma$ above zero), doubling the zero-prestress isotropic virtual shear modulus to $G_{\rm np}/(\rho_r\Delta Z) = 0.0666\pm 0.0010 \approx 1/15$ (across all $n=56$ clean ISO states with $\Delta Z>0.03$; similarly $B_{\rm virt}/(\rho_r\Delta Z) = 0.0655\pm0.0022$, and unnormalized `ISO` $G_{\rm virt}/\Delta Z = 0.0670\pm0.0011$, `SJ_trans` $=0.0654\pm0.0017$, `SJ_par` $=0.0487\pm0.0020$).
2. **Pre-stress cancellation in 3D isotropic packings:** Adding the negative repulsive pre-stress term $G_{\rm pre}/(\rho_r\Delta Z) = -0.0316\pm 0.0018$ cuts the full isotropic shear modulus right back down to $G_{\rm full}/(\rho_r\Delta Z) = 0.0350\pm 0.0023 \approx 1/30$ ($n=56$), explaining why Pan–Meng–Jin's pre-stress-included simulation curves (Fig. 6A) closely track $c_I = 1/30$ despite neglecting both off-diagonal virtual-SSS correlations ($+1/30$) and pre-stress ($-1/30$).
3. The negative parallel-vs-transverse crossover—and hence the inversion $G_\parallel < G_\perp$ above $\Delta Z^*\approx 0.22$—arises **predominantly from selective depletion of off-diagonal virtual-SSS correlations along the preparation shear plane `xz`**, which persists across **both** protocols: compressed SJ (`+0.0176 ± 0.0021` vs ISO `+0.0337 ± 0.0020`, Welch $t = 5.62\sigma$, $p = 1.1\times 10^{-6}$) and Pan–Meng–Jin shear-then-decompress (`+0.0209 ± 0.0027` vs transverse `+0.0326 ± 0.0018`, paired $t = 4.52\sigma$, $p = 1.6\times 10^{-4}$), while the transverse planes remain essentially indistinguishable from isotropic packings.

---

## 6. Initial Tangent Symmetry and Reverse-Shear Transient Unjamming

### 6.1 Exact Linear Tangent Symmetry vs. Opposite-Sign Dilatancy
At $\gamma=10^{-7}$ on `N512_EQ64_SJ1_s1001_P1e-4`, finite-step AQS matches the exact Cauchy stiffness tensor to 3–4 digits across all four simple-shear directions:
- `fwd`: $G_{\rm init}=+0.0104409$ (exact $+0.0104442$), $dP/d\gamma|_{0^+} = +0.0356909$ (exact $+0.0356954$).
- `rev`: $G_{\rm init}=+0.0104415$ (exact $+0.0104442$), $dP/d\gamma|_{0^-} = -0.0356873$ (exact $-0.0356954$).
- `xy`: $G_{\rm init}=-0.0023455$ (exact $-0.0023677$, confirming a sample with negative initial transverse modulus).
- `yz`: $G_{\rm init}=+0.0042990$ (exact $+0.0042997$).

Ensemble averages at $N=512, P_0=10^{-4}$ (all samples starting cleanly jammed) confirm exact `fwd`/`rev` modulus equality and exact opposite-sign dilatancy: `EQ64_SJ1` ($G_0=0.0086$, $dP_0=\pm0.0348$), `EQ64_SJ2` ($0.0064$, $\pm0.0294$), `EQ62_SJ` ($0.0092$, $\pm0.0318$).

### 6.2 Quantitative Two-Scale Law for Reverse-Shear Transient Unjamming
Jin & Yoshino (`arXiv:2003.10814`, Introduction) already pointed out qualitatively that frictionless shear-jammed packings denser than $\varphi_J$ unjam first and then jam again in the opposite direction when the applied shear is reversed, analogous to frictional granular packings. Here we quantify this phenomenon across all five loading directions (`fwd, rev, xy, yz, pure`), matched-$\varphi_j$ isotropic controls, and four decades in $P_0$, connecting the unjamming onset directly to the rank-1 dilatancy formula $\partial P/\partial|\gamma_{\rm rev}| = -c_0\mu_0 + O(\Delta Z) < 0$:

- **Direction and state specificity ($N=512, P_0=10^{-4}$; all 8 SJ samples start cleanly jammed at $P_0=1.00\times 10^{-4}$):**
  - `EQ64_SJ1` ($\varphi_j=0.666$ well above $\varphi_J$, $\gamma_j=0.064\text{–}0.078$): `rev` unjams **`3/3` (`100%`)** over a wide reverse basin ($\gamma_{\rm unj}=0.0056$, $\gamma_{\rm rej}=0.12\text{–}0.16$, $\gamma_{\rm rej}/\gamma_j = 1.87\text{–}2.20$), whereas `fwd` (`Pmin/P0=0.841`), `xy` (`0.859`), `yz` (`0.646`), and `pure` (`0.686`) are **`0%`** (and `0%` in `fwd`/`xy` across all four pressures $10^{-6}\text{–}10^{-3}$).
  - `EQ62_ISO` ($\varphi_j\approx 0.665, \gamma_j=0$, **matched $\varphi_j$ to `EQ64_SJ1`**): **`0%`** unjamming in `fwd` (`Pmin/P0=0.353`), `rev` (`0.915`), and `xy` (`1.000`), confirming directly at matched density that the wide reverse-unjamming window is controlled by $\gamma_j$ rather than $\varphi_j$ or $P_0$.
  - `EQ64_ISO` ($\varphi_j\approx 0.672, \gamma_j=0$): **`0%`** in all 4 directions (`Pmin/P0=0.888–0.961`).
  - `EQ64_SJ2` ($\varphi_j=0.658$, only $+0.003$ above $\varphi_J\approx 0.655$, $\gamma_j=0.139\text{–}0.149$): `rev` unjams **`3/3` (`100%`)** across the full reverse basin ($\gamma_{\rm unj}=0.0032\text{–}0.0056$, $\gamma_{\rm rej}=0.250\text{–}0.325$, $\gamma_{\rm rej}/\gamma_j = 1.67\text{–}2.26$). Unlike the denser `EQ64_SJ1`, once properly converged (`max_steps=300000`, with `s1001` repaired to start jammed at $P_0=10^{-4}$), this near-$\varphi_J$ ensemble also exhibits brief transient plastic unjamming in `fwd` (`1/3`, `s1001`: $0.0018\text{–}0.010$, $\gamma_{\rm rej}/\gamma_j = 0.07$), `xy` (`3/3`, mean $\gamma_{\rm unj}=0.023, \gamma_{\rm rej}=0.047$, $\gamma_{\rm rej}/\gamma_j=0.32$), `yz` (`2/2`, $0.010\text{–}0.040$, $0.28$), and `pure` (`2/2`, $0.010\text{–}0.045$, $0.31$)—windows **6–30× narrower** than the basin-crossing `rev` window.
  - `EQ62_SJ` ($\varphi_j=0.651\le\varphi_J$, `rev` $n=2$ subset mean $\gamma_j=0.167$): unjams in all directions, with `rev` entering the widest window ($\gamma_{\rm unj}=0.0044, \gamma_{\rm rej}=0.375$, $\langle\gamma_{\rm rej}/\gamma_j\rangle=2.29$, vs $\gamma_{\rm rej}=0.105$ in `fwd` and $0.130$ in `xy`).

### Table 4: Four-Decade Pressure Scaling of Reverse-Shear Unjamming (`N=512`, `rev`, all starts cleanly jammed)

| State / seed ($\gamma_j$) | $P_0$ | $\gamma_{\rm pred}=P_0/(c_0\mu_0)$ | $\gamma_{\rm half}$ ($P<\frac12 P_0$) | $\gamma_{\rm unj}$ ($P<10^{-4}P_0$) | $\gamma_{\rm unj}/\gamma_{\rm pred}$ | $\gamma_{\rm rej}$ ($P>10^{-2}P_0$) | $\gamma_{\rm rej}/\gamma_j$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-3` | `0.03039` | `0.02000` | `0.05000` | `1.65` | `0.100` | `1.57` |
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-4` | `0.00301` | `0.00178` | `0.00562` | `1.87` | `0.140` | `2.20` |
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-5` | `0.00031` | `0.00018` | `0.00056` | `1.84` | `0.140` | `2.20` |
| `EQ64_SJ1 s1001` (`0.0636`) | `1e-6` | `0.00003` | `0.00002` | `0.00003` | `1.03` | `0.140` | `2.20` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-3` | `0.02915` | `0.02000` | `0.05000` | `1.72` | `0.120` | `1.53` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-4` | `0.00283` | `0.00178` | `0.00562` | `1.98` | `0.160` | `2.04` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-5` | `0.00028` | `0.00018` | `0.00032` | `1.13` | `0.160` | `2.04` |
| `EQ64_SJ1 s1002` (`0.0784`) | `1e-6` | `0.00003` | `0.00002` | `0.00003` | `1.15` | `0.150` | `1.91` |
| `EQ64_SJ1 s1003` (`0.0641`) | `1e-4` | `0.00294` | `0.00178` | `0.00562` | `1.92` | `0.120` | `1.87` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-3` | `0.03185` | `0.02000` | `0.05000` | `1.57` | `0.240` | `1.72` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-4` | `0.00400` | `0.00316` | `0.00562` | `1.41` | `0.300` | `2.15` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-5` | `0.00043` | `0.00032` | `0.00056` | `1.31` | `0.300` | `2.15` |
| `EQ64_SJ2 s1001` (`0.1394`) | `1e-6` | `0.00004` | `0.00003` | `0.00006` | `1.26` | `0.275` | `1.97` |
| `EQ64_SJ2 s1002` (`0.1439`) | `1e-4` | `0.00301` | `0.00056` | `0.00316` | `1.05` | `0.325` | `2.26` |
| `EQ64_SJ2 s1003` (`0.1493`) | `1e-4` | `0.00370` | `0.00316` | `0.00562` | `1.52` | `0.250` | `1.67` |
| `EQ62_SJ s1001` (`0.1870`) | `1e-4` | `0.00383` | `0.00316` | `0.00562` | `1.47` | `0.350` | `1.87` |
| `EQ62_SJ s1002` (`0.1478`) | `1e-4` | `0.00309` | `0.00178` | `0.00316` | `1.02` | `0.400` | `2.71` |

Thus the reverse-shear unjamming window obeys a clean two-scale law across all 17 `rev` runs: **entry** scales linearly as $\gamma_{\rm unj}\approx (1.0\text{–}2.0)\,P_0/(c_0\mu_0)$ over four decades in $P_0$, while **exit (re-jamming)** stays $P_0$-independent at $\gamma_{\rm rej}\approx 1.7\text{–}2.3\,\gamma_j$ above $\varphi_J$ (narrowing slightly at $P_0=10^{-3}$ where $P_0$ reaches $\sim 25\text{–}35\%$ of $P_{\rm ss}$), providing a direct mechanical readout of $\gamma_j$ as the packing sweeps backward across the unjammed basin around $\gamma=0$ toward $-\gamma_j$.

---

## 7. Yielding, Hardening Exponents, Steady-State Flow, and Memory Erasure

All shear curves reported below have **0 unjammed starts** across all 98 files; rerunning all flagged $P_0=10^{-4}$ curves and all steady-state-flagged curves across pressures at `max_steps=300000` (and `600000` on the final 4 near-$\varphi_c$ trajectories) eliminated **every steady-state non-convergence flag across the entire dataset**: **`0/1074`** steady-state rows ($\gamma \ge 0.55$, all $\max f \le 1.0\times 10^{-11}$, including `0/782` at $P_0=10^{-4}$ and `0/86` in `CONV_g16`), while overall $P_0=10^{-4}$ flags (including pre-yield) dropped from `796/4200` ($\max f$ up to $2.2\times 10^{-4}$) to **`22/4202`** (`0.5%`, all pre-yield, $\max f \le 9.3\times 10^{-8}$).

- **Directional peak stress $\sigma_Y^{\rm dir}$ & peak friction $\mu_Y^{\rm dir}$ ($N=512, P_0=10^{-4}$):**
  - `EQ64_ISO` ($\varphi_j\approx 0.672$): $\sigma_Y = 7.65\text{–}9.01\times10^{-4}$, $\mu_Y = 0.216\text{–}0.228$ (`fwd,rev,xy,yz`).
  - `EQ64_SJ1` ($\varphi_j=0.666$): $\sigma_Y = 5.40\text{–}6.18\times10^{-4}$, $\mu_Y = 0.224$ (`fwd`), `0.225` (`rev`), `0.186` (`xy`), `0.191` (`yz`), `0.189` (`pure`). Across $P_0=10^{-6}\text{–}10^{-3}$ on `EQ64_SJ1`, $\sigma_Y$ stays nearly constant ($4.5\text{–}7.3\times10^{-4}$) and $\mu_Y\approx 0.18\text{–}0.24$, governed by the common shear-hardened pressure scale $P_{\rm ss}(\varphi)$.
  - `EQ62_ISO` ($\varphi_j\approx 0.665$, matched $\varphi_j$ to `EQ64_SJ1`): $\sigma_Y = 5.92\text{–}6.00\times10^{-4}$, $\mu_Y = 0.188\text{–}0.198$.
  - `EQ64_SJ2` ($\varphi_j=0.658$): $\sigma_Y = 1.91\text{–}2.65\times10^{-4}$, $\mu_Y = 0.163\text{–}0.196$.
  - `EQ0_ISO` ($\varphi_j\approx 0.651$): $\sigma_Y = 3.23\text{–}9.28\times10^{-5}$, $\mu_Y = 0.116\text{–}0.144$; `EQ62_SJ` ($\varphi_j=0.651$): $\sigma_Y = 5.14\text{–}10.3\times10^{-5}$, $\mu_Y = 0.135\text{–}0.176$.
- **Shear-hardening exponents** ($2\,P_0 < P$, $\gamma\le 0.45$, $\Delta Z > 0.02$, $N=512, P_0=10^{-4}$):
  - $\Delta Z \sim \sigma^\nu$ gives $\nu\approx 0.39\text{–}0.50$ across `EQ64_ISO`, `EQ64_SJ1`, and `EQ62_ISO` in `fwd`, `rev`, `xy`, `yz`, `pure` (consistent within $N=512$ error bars with Pan–Meng–Jin's $\nu\approx 0.41$).
  - $\mu\sim\sigma^\beta$ is noisier on this modest annealing depth ($\beta\approx 0.05\text{–}0.22$, larger SEMs on `SJ1`/`SJ2` where initial $\mu_0$ is already close to $\mu_{\rm peak}$, compressing the scaling window).
- **Converged steady-state flow ($\gamma\in[0.55,0.85]$, `0/782` unconverged at $P_0=10^{-4}$) — shared EOS determined by $\varphi$ alone:**
  - `EQ64_ISO` ($\varphi\approx 0.672$, `0/143` unc): $P_{\rm ss}=5.18\text{–}5.58\times10^{-3}$, $\mu_{\rm ss}=0.083\text{–}0.089$, $Z_{\rm ss}=6.93\text{–}6.96$.
  - `EQ64_SJ1` ($\varphi\approx 0.666$, `0/165` unc): $P_{\rm ss}=3.10\text{–}3.77\times10^{-3}$, $\mu_{\rm ss}=0.082\text{–}0.093$, $Z_{\rm ss}=6.71\text{–}6.78$ — matching **`EQ62_ISO`** ($\varphi\approx 0.665$, $\gamma_j=0$, `0/78` unc): $P_{\rm ss}=2.85\text{–}3.37\times10^{-3}$, $\mu_{\rm ss}=0.083\text{–}0.091$, $Z_{\rm ss}=6.68\text{–}6.74$.
  - `EQ64_SJ2` ($\varphi\approx 0.658$, `0/167` unc): $P_{\rm ss}=0.89\text{–}1.40\times10^{-3}$, $\mu_{\rm ss}=0.087\text{–}0.099$, $Z_{\rm ss}=6.37\text{–}6.46$.
  - `EQ0_ISO` ($\varphi\approx 0.651$, `0/151` unc): $P_{\rm ss}=8.1\text{–}19.4\times10^{-5}$, $\mu_{\rm ss}=0.099\text{–}0.119$, $Z_{\rm ss}=6.12\text{–}6.19$; `EQ62_SJ` ($\varphi=0.651$, `0/78` unc): $P_{\rm ss}=1.68\text{–}1.71\times10^{-4}$, $\mu_{\rm ss}=0.094\text{–}0.109$, $Z_{\rm ss}=6.18\text{–}6.21$. **Convergence note:** for these two ensembles right near/below the steady-state critical density $\varphi_c\approx 0.655$, the earlier `max_steps=25000` runs froze slow unjamming cascades partway (`79/151` and `58/78` unconverged rows), inflating `EQ0_ISO` $P_{\rm ss}$ to $1.4\text{–}3.5\times10^{-4}$; once converged, individual samples below $\varphi_c$ (e.g., `EQ0_ISO s1003`, $\varphi_j=0.648$) relax to intermittent/near-zero flow ($P_{\rm ss}\sim 5\times10^{-11}\text{–}2\times10^{-6}$), while samples at/above $\varphi_c$ (`s1002`, $\varphi_j=0.656$) flow at $1.0\text{–}4.7\times10^{-4}$. Above $\varphi_c$, steady-state and matched-density conclusions are completely unaffected.
  - Extending strain to $\gamma=1.60$ on `N512_EQ64_SJ1_s1001_P1e-4` (`CONV_g16`, `0/86` steady-state unc) confirms plateau convergence: `fwd` $P=2.58\times10^{-3}\,(0.55\text{–}0.85)$ vs $3.02\times10^{-3}\,(0.90\text{–}1.60)$, $\mu=0.096$ vs $0.092$, $Z=6.648$ vs $6.711$; `rev` $P=3.50\times10^{-3}$ vs $3.41\times10^{-3}$, $\mu=0.096$ vs $0.100$, $Z=6.766$ vs $6.750$.
- **Transverse memory erasure:** Under `xy` and `yz` shear from SJ states, $\mu_{xz}(\gamma)/\mu_{xz}(0)$ decays to $1/e$ at $\gamma_{\rm mem}=0.093/0.105$ (`EQ64_SJ1`), $0.113/0.100$ (`EQ64_SJ2`), and $0.140$ (`EQ62_SJ` `xy`), showing near-isotropy between the two orthogonal shear planes `xy` and `yz`.

---

## 8. Numerical Convergence Checks

| Test | Comparison | Result |
|---|---|---|
| Minimum-image | Cell/Verlet vs brute-force $\{-1,0,1\}^3$ | `nc=1472/1472`, `dE=4.57e-20`, `dP=1.76e-19`, `dsxz=2.54e-18` |
| Stiffness solve | SuperLU exact vs centered FD ($\epsilon=10^{-7}$) | `max_abs=2.78e-7`, `max_rel=1.30e-6` (`N512_EQ64_SJ1_s1001_P1e-4`) |
| Dense SVD check | SVD null-space projector vs SuperLU | `|C_np(SVD)-C_np(LU)|=1.06e-15`, `|C0(SVD)-C0|=1.94e-16` |
| FIRE budget | `max_steps=25000` vs `300000–600000` | Steady-state unc drop `212/1074 -> 0/1074` (`max_f <= 1.0e-11`); $P_0=10^{-4}$ all-step unc drop `796/4200 -> 22/4202` (`max_f <= 9.3e-8`) |
| Step size `fwd` | `dg=0.01/ft=1e-11` vs `dg=0.005/ft=1e-12` | `max_rel_P(g<=1e-3)=0.00`; single-seed chaotic `s_pk=4.66e-4` vs `5.14e-4` |
| Tolerance `fwd` | `ft=1e-11` vs `ft=1e-13` (`dg=0.01`) | `max_rel_P(g<=1e-3)=8.82e-9`; `s_pk=4.664e-4` vs `4.664e-4`, `P_mean=1.319e-3` vs `1.319e-3` (4-digit match!) |
| Step size `rev` | `dg=0.01/ft=1e-11` vs `dg=0.005/ft=1e-12` | `max_rel_P(g<=1e-3)=0.00`; `g_unj=0.0050` vs `0.0056`, `g_rej=0.135` vs `0.140` |
| Steady strain | $\gamma\in[0.55,0.85]$ vs $[0.90,1.60]$ (`0/86` unc) | `fwd` `mu=0.096` vs `0.092`, `Z=6.65` vs `6.71`; `rev` `0.096` vs `0.100`, `6.77` vs `6.75` |
| System size ($M_f$) | $N=512, 1024, 2048, 4096$ (`EQ0_ISO`, $10^{-3}$) | `0.557, 0.543, 0.558, 0.560` (zero drift) |

---

## 9. Scope, Limitations, and Open Questions

- **Model & annealing range:** Results apply to 3D continuously polydisperse ($P(D)\sim D^{-3}$) frictionless harmonic spheres prepared by swap MC up to $\varphi_{\rm eq}=0.64$ ($\varphi_j\approx 0.651\text{–}0.675$, reversible SJ branch). Deeper annealing ($\varphi_j\to 0.695$), Hertzian ($\alpha=5/2$) contacts, 2D/4D, frictional contacts, and irreversible high-strain SJ states ($\gamma_j$ beyond the yielding–jamming separation line) are not tested here.
- **Finite-size coverage for nonlinear curves:** Exact $6\times 6$ stiffness tensors span $N=512, 1024, 2048, 4096$, whereas nonlinear AQS shear curves are reported at $N=512$. Thus the quantitative value of $\gamma_{\rm rej}/\gamma_j\approx 1.7\text{–}2.3$ and single-seed fluctuations in $\sigma_Y$ and $\beta$ carry finite-size uncertainty (and we cannot yet distinguish $\gamma_{\rm rej}\to 2\gamma_j$ cleanly from $\gamma_{\rm rej}\sim \gamma_j + \gamma_Y$ at large $N$).
- **Near-jamming sample attrition:** 23 of 137 elastic records failed strict convergence/matching (`max_f>1e-10`, `N_sss<1`, or `|P-P_0|/P_0>0.05`) right near the finite-size unjamming threshold (mostly at $P_0=10^{-6},10^{-5}$). All 98 shear trajectories start cleanly jammed (`0` mismatched starts) and have `0/1074` unconverged steady-state rows (`max_f <= 1.0e-11`); `22/4202` pre-yield steps at $P_0=10^{-4}$ remain flagged at `max_steps=300000` with `max_f <= 9.3e-8`.
- **Hardening & Kawasaki–Miyazaki softening exponents:** On our modest annealing range ($\varphi_j\le 0.675$) and $N=512$, the softening window $\Delta\mu\sim\gamma^{1/2}$ is narrow/noisy and $\mu\sim\sigma^\beta$ carries large uncertainty on SJ states; we therefore do not claim precision exponents for $\beta$ or Kawasaki–Miyazaki's $1/2$ scaling in transverse/reverse shear.
- **Prior literature consulted:** `arXiv:2003.10814` (Jin & Yoshino, *PNAS* 118, e2021794118, 2021), `arXiv:2208.08793` (Pan, Meng & Jin, *PNAS Nexus* 2, pgad047, 2023), `arXiv:2306.13416` (Pan et al., *Phys. Rep.* 2023), `arXiv:2403.01834` (Deng, Pan & Jin 2024), `arXiv:1609.00280` (Baity-Jesi et al., *J. Stat. Phys.* 2017), `arXiv:2604.03651` (Bessho, Kawasaki & Miyazaki, *Soft Matter* 2026). Note: *PRL* 132, 268201 (Kawasaki & Miyazaki 2024) is paywalled with no arXiv preprint found; only its public abstract/search summary was consulted. Exact queries are in `searches.txt`.

---

## 10. Reproduction Commands

All files in this folder are self-contained:
- `jam_plane.cpp` — standalone C++17 3D polydisperse swap-MC / FIRE 2.0 / triclinic AQS simulator (including conservative fallback in `match_p` and `shear_save` for protocol comparison)
- `elastic_exact.py` — exact sparse SuperLU $6\times 6$ stiffness tensor & rank-1 decomposition
- `deep_analysis.py` — aggregation, statistical tables, Welch tests, regressions, PMJ comparison, shear audit, and convergence checks
- `run_campaign.py` — full simulation campaign driver
- `pmj_compare.py` — reproduces the 36-state shear-then-decompress comparison dataset (`data/pmj_compare.jsonl`)
- `reproduce_verify.py` — standalone build + brute-force + exact-vs-FD + dense-SVD + full table replay
- `svd_diag_offdiag.py` — reproduces the Sec. 5.2 ensemble dense-SVD diagonal vs off-diagonal virtual-SSS table across all 47 clean $N=512$ `.cs` files
- `data/` — `elastic_all.jsonl` (135 records), `elastic_N4096.jsonl` (2 records; 137 unique / 114 strict-clean combined), `pmj_compare.jsonl` (36 records), `conv_fd_elastic_N512_SJ1.txt`, `shear/*.tsv` (98 converged curves), `jstate/*.json` (41 states), `matched/N512_EQ64_SJ1_s1001_P1e-4.cfg`, and `matched/N512_*_P1e-{4,3}.cs` (47 clean $N=512$ contact networks for full ensemble SVD replay)
- `searches.txt` — literature search log

```bash
# Main verification & full statistical table replay (~16 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  python3 reproduce_verify.py

# Full N=512 ensemble dense-SVD virtual-SSS split (~90 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  python3 svd_diag_offdiag.py
```

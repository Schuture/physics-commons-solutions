# PC-001258: Effect of Upper-Plate Resistance on Slab Mode Switches in a Dynamic Global Mantle

**Proposed verdict:** `partial` (quantitatively addresses `still_open` in a verified 2D incompressible Boussinesq cylindrical-annulus whole-mantle model with dynamic plate and trench velocities, matched directly against regional box and periodic-Cartesian controls with tightly bisected fine-mesh brackets; 3D spherical toroidal flow around finite-width slab edges, multi-plate networks, compressibility/adiabatic heating, latent heat, and non-Newtonian rheology remain open).

---

## 1. Executive Summary & Revised Headline Findings

Using an analytically verified single-core C/OpenBLAS 2D variable-viscosity streamfunction Stokes + conservative implicit thermal diffusion + RK2 marker-in-cell solver (`code/stokes_slab.c`, `code/subduction_sim.py`), we run **149 reproducible dynamic subduction simulations** comparing:
- **`G`** — 2D cylindrical-annulus whole-mantle model ($R_{\text{CMB}}=3480$ km, $R_s=6371$ km, $D=2891$ km, $L=40{,}030.2$ km, free-slip top & CMB, zero kinematic BCs);
- **`P`** — matched periodic flat Cartesian wrap ($L_x=40{,}030.2$ km, zero curvature, isolating global flow closure from cylindrical curvature);
- **`R`** — matched regional Cartesian box ($W=8000$ km, identical $(s,z)$ nodal grid and identical initial thermal/lithospheric structure inside $[-4000,+4000]$ km) with free (`R_free`, $\eta_{\text{trail}}=4\times 10^{19}$ Pa s), trailing-edge-pinned (`R_pin`, $\eta_{\text{trail}}=4\times 10^{23}$ Pa s), fixed (`R_fix`, $u_{\text{OP}}=0$ for $s\ge 1500$ km), or externally driven (`R_driven`) overriding plates; and
- **`G_2pl`** — a pure 2-plate global annulus (one trench and one antipodal spreading ridge, no trailing weak zone), varying overriding-plate thickness $h_{\text{OP}}$.

**Four main quantitative results on the fine mesh (`161×73`, `mpx=mpz=4`, reference $\Delta\eta_{\text{LM}}=30$, $t_{\text{SP}}=80$ Myr, $\Delta\rho_{660}=280$ kg m$^{-3}$, $d_{660}=30$ km, $\sigma_y=300$ MPa, $\eta_c=10^{20}$ Pa s, $h_c=25$ km, penetration threshold $f_{\text{LM},30}=0.35$):**

1. **Tightly bisected fine-mesh (`161×73`) phase boundaries (`0.050–0.0625 MPa K⁻¹` brackets) show that dynamic upper-plate resistance switches slab mode across a Clapeyron-slope window $\Delta\gamma_{660}^{\text{crit}} = 0.734$ MPa K$^{-1}$ (strict bracket bounds $[0.688, 0.800]$ MPa K$^{-1}$), compared with $1.151$ MPa K$^{-1}$ ($[1.112, 1.225]$) for regional fixed-vs-free kinematic extremes (`R_free → R_fix`, ratio $1.57\times$, bounds $[1.39, 1.78]\times$).**
   - `G_free`: $\gamma_{660}^{\text{crit}} = -2.273$ MPa K$^{-1}$, bracket $[-2.3125, -2.2500]$ ($f_{\text{LM},30} = [0.306, 0.376]$).
   - `G_pin`: $\gamma_{660}^{\text{crit}} = -3.007$ MPa K$^{-1}$, bracket $[-3.0500, -3.0000]$ ($f_{\text{LM},30} = [0.306, 0.357]$).
   - `R_free`: $\gamma_{660}^{\text{crit}} = -2.437$ MPa K$^{-1}$, bracket $[-2.4375, -2.3750]$ ($f_{\text{LM},30} = [0.349, 0.394]$).
   - `R_pin`: $\gamma_{660}^{\text{crit}} = -3.212$ MPa K$^{-1}$, bracket $[-3.2500, -3.2000]$ ($f_{\text{LM},30} = [0.303, 0.364]$).
   - `R_fix`: $\gamma_{660}^{\text{crit}} = -3.587$ MPa K$^{-1}$, bracket $[-3.6000, -3.5500]$ ($f_{\text{LM},30} = [0.337, 0.388]$).

2. **Matched decomposition (`R_pin` vs `G_pin` and `R_fix` vs `R_pin`) separates lithospheric compliance from global plate mobility and box confinement.**
   - **Window width:** The matched regional box shift `R_free → R_pin` is **$0.775$ MPa K$^{-1}$** (bounds $[0.762, 0.875]$), giving ratio `(R_free→R_pin)/(G_free→G_pin) = 1.06×` (bounds $[0.95, 1.27]\times$). By contrast, `(R_free→R_fix)/(R_free→R_pin) = 1.48×` (bounds $[1.27, 1.61]\times$). Thus, **the $1.57\times$ wider kinematic extreme (`R_free → R_fix`) relative to `G_free → G_pin` is driven primarily by kinematic locking ($u_{\text{OP}}=0$) vs finite lithospheric compliance/yielding in `R_pin` (`R_pin` vs `R_fix` = $0.376$ MPa K$^{-1}$, bounds $[0.300, 0.400]$), NOT by a narrowing of the `free → pin` window due to global plate mobility.**
   - **Absolute boundary offset:** Global dynamic closure and far-field plate mobility instead shift **both** phase boundaries strictly warmer (more stagnation-prone) relative to the matched 8000-km regional box: `G_free` is **$+0.163$ MPa K$^{-1}$** warmer than `R_free` (bounds $[+0.062, +0.188]$), and `G_pin` is **$+0.205$ MPa K$^{-1}$** warmer than `R_pin` (bounds $[+0.150, +0.250]$), because removing the box sidewalls allows faster trench retreat (`G_pin` $v_{\text{OP}} = -1.79$ to $-1.86$ cm yr$^{-1}$ vs `R_pin` $-1.27$ to $-1.42$ cm yr$^{-1}$).
   - **Direct rigid-craton confirmation (`161×73`, $\gamma_{660}=-3.5$ MPa K$^{-1}$, `f_op_visc=10`, $\eta_{\max}=4\times 10^{24}$ Pa s, $\sigma_{y,\text{OP}}=10^{12}$ Pa):** Removing OP compliance collapses `R_pin_rig` velocity to $v_{\text{OP}}=-0.14$ cm yr$^{-1}$ ($f_{\text{LM},30}=0.432$, matching `R_fix` $-0.20$ cm yr$^{-1}$), whereas `G_pin_rig` still translates trenchward **$4.1\times$ faster** at $v_{\text{OP}}=-0.57$ cm yr$^{-1}$ ($f_{\text{LM},30}=0.367$), directly isolating global far-field plate mobility.
   - **Cylindrical curvature (`121×57` matched `G` vs `P` + exact 1D 2-layer lubrication theory):** Exact lubrication theory gives $A_u^{\text{cyl}}/A_u^{\text{flat}} = 0.9167$ ($+9.1\%$ faster rollback in `G` than `P`). On `121×57` (bisected to $0.0625$ MPa K$^{-1}$), measured $|v_{\text{OP}}|$ ratios are `G_free/P_free = 1.09–1.12` and `G_pin/P_pin = 1.06–1.07`, shifting both `G` boundaries uniformly warmer by $+0.028$ to $+0.046$ MPa K$^{-1}$ relative to `P` while keeping `G_free→G_pin` ($0.791$ MPa K$^{-1}$) and `P_free→P_pin` ($0.773$ MPa K$^{-1}$) nearly equal.

3. **Fine-mesh (`161×73`) tests of pure 2-plate thickness (`G_2pl`) and externally driven regional OP (`R_driven`):**
   - In an unanchored 2-plate annulus (`G_2pl`, $\gamma_{660}=-2.5$ MPa K$^{-1}$, where `G_pin` penetrates with $f_{\text{LM},30}=0.540$), thickening $h_{\text{OP}}$ from $50$ to $260$ km slows $|v_{\text{OP}}|$ **$2.54\times$** ($2.64 \to 1.04$ cm yr$^{-1}$) yet fails to induce an S$\to$P switch ($f_{\text{LM},30} = 0.033 \to 0.028$, both stagnant **S**).
   - Constant-velocity `R_driven(U_OP)` at $\gamma_{660}=-3.5$ MPa K$^{-1}$ is non-monotonic on `161×73`: $U_{\text{OP}}=-3$ cm yr$^{-1}$ stagnates ($0.000$), $U_{\text{OP}}=0$ (`R_fix` at $-3.55$) reaches $0.388$, moderate advance $U_{\text{OP}}=+1$ cm yr$^{-1}$ peaks at $0.455$, and fast advance $U_{\text{OP}}=+2$ cm yr$^{-1}$ returns to stagnation ($0.083$).
   - **Exact `R_driven(v_OP(t))` equivalence on `161×73` (6 runs at $\gamma_{660}=-2.0, -2.5$, NNR and deep-LM frames):** When fed the exact emergent global $v_{\text{OP}}(t)$ on a matched fine mesh, `R_driven` closely reproduces the global slab fraction within $\Delta f_{\text{LM},30} \in [-0.012, +0.035]$ (mean $+0.006$; NNR mean $+0.014$, deep-LM mean $-0.010$) with zero mode flips. Thus, the global-vs-regional discrepancy arises from kinematic extremes (`R_fix`) and box-confinement velocity reduction rather than a large irreducible regional return-flow bias once exact $v_{\text{OP}}(t)$ is known.

4. **Scope discipline on unconfirmed base-mesh sweeps:** Earlier base-mesh-only sweeps of interplate coupling ($\eta_c$), back-arc yield stress ($\sigma_{y,\text{OP}}$), transient step switches, and parameter ablations were not re-confirmed on `161×73` in this revision and are therefore **removed from the claimed results**.

---

## 2. Literature & Novelty Context

Sources **opened in full text**:
- **Goes, Agrusta, van Hunen & Garel (2017)**, *Geosphere* 13(3), 644–664, `doi:10.1130/GES01476.1` (Sec. 3.2.5 poses the exact question of how regional fixed/free/forced upper-plate extremes translate to a global dynamic system; supplies reference Earth parameters).
- **Mao & Zhong (2018)**, *Nat. Geosci.* 11, 876–881, `doi:10.1038/s41561-018-0225-2` (`par.nsf.gov/servlets/purl/10082792`; 3D spherical global model with prescribed plate-motion history rather than dynamically evolving plates).
- **Li & Billen (2026)**, *Front. Earth Sci.* 14:1820303, `doi:10.3389/feart.2026.1820303` (regional double-subduction symmetry-plane box models).

Sources checked via **abstract/search summary only** (paywalled/HTTP-gated; not bypassed):
- **Agrusta, Goes & van Hunen (2017)**, *EPSL* 464, 10–23, `doi:10.1016/j.epsl.2017.02.005`; **Čížková & Bina (2019)**, *EPSL* 509, 88–99, `doi:10.1016/j.epsl.2018.12.027`; **Gea et al. (2024)**, *G$^3$* (3D regional self-consistent subduction varying upper-plate thickness); **Peng, Liu, Hu, Li & Liu (2021)**, *GRL* 48(18), e2021GL094638, `doi:10.1029/2021GL094638`.

---

## 3. Governing Equations, Numerics & Analytical Verification

### 3.1 Continuum & Discrete Model (`code/stokes_slab.c`, `code/subduction_sim.py`)
We solve the exact variational streamfunction Stokes formulation ($\nabla\cdot\mathbf{u}\equiv 0$ identically) in Cartesian box (`mode=0`), periodic flat Cartesian (`mode=1`), and cylindrical polar annulus (`mode=2`, $r = R_s - z$, $R_s = 6371$ km, $R_{\text{CMB}} = 3480$ km):
$$\mathcal{J}[\psi] = \iint \left[ 2\eta\dot{\varepsilon}_{11}^2 + \tfrac{1}{2}\eta(2\dot{\varepsilon}_{12})^2 - \rho g u_z \right] dA, \qquad 2\dot{\varepsilon}_{r\theta} = -r\partial_r\!\left(\tfrac{1}{r}\partial_r\psi\right) + r^{-2}\partial_{\theta\theta}\psi.$$
The conservative flux discretization of $-r\partial_r(r^{-1}\partial_r\psi)$ annihilates discrete rigid-body rotation $\psi = -\frac{1}{2}\omega r^2$ to machine precision on arbitrary non-uniform radial grids. Free-slip impermeable boundaries ($\psi = 0$, natural $\tau_{nt}=0$) apply on top/CMB (and box sidewalls); for `R_fix`/`R_driven`, Dirichlet $\psi_{i,1} = U_{\text{OP}}\Delta z_0$ is eliminated symmetrically for $s_i \in [1500, 3250]$ km. Periodic/annulus columns are interleaved $(0, N_x-1, 1, N_x-2, \dots)$ to give half-bandwidth $k_d = 4(N_z-2)+1$ and solved via single-thread OpenBLAS LAPACK `dpbtrf`/`dpbtrs`. All geometries share **identical $(s,z)$ nodal coordinates and identical initial thermal/compositional fields inside $[-4000,+4000]$ km**.

- **Buoyancy & phase transition:** $\rho = \rho_0[1-\alpha(T-T_m)] + \Delta\rho_{\text{OP}} f_{\text{OP}} + \Delta\rho_{660}[\Gamma(z,T)-\Gamma(z,T_m)]$, with $\rho_0=3300$ kg m$^{-3}$, $\alpha=3\times 10^{-5}$ K$^{-1}$, $T_s=0^\circ$C, $T_m=1300^\circ$C, $\Delta\rho_{\text{OP}}=-50$ kg m$^{-3}$, $g=9.81$ m s$^{-2}$, $\Delta\rho_{660}=280$ kg m$^{-3}$, $z_{660}=660$ km, $d_{660}=30$ km, $\Gamma=\frac{1}{2}[1+\tanh((z-z_{660}-\gamma_{660}(T-T_m)/(\rho_0 g))/d_{660})]$.
- **Rheology:** Frank-Kamenetskii $\eta_m = \eta_0 f_{\text{LM}}(z)\exp[-\ln(10^4)(T-T_m)/T_m]$, $\eta_0=4\times 10^{20}$ Pa s, $\Delta\eta_{\text{LM}}=30$, capped in $[4\times 10^{19}, 4\times 10^{23}]$ Pa s, geometrically mixed with weak oceanic crust ($h_c=25$ km, $\eta_c=10^{20}$ Pa s for $z\le 250$ km), and harmonically combined via Picard iteration (`picard_tol=0.02`) with plastic yielding $\eta_p = \sigma_y / (2\dot{\varepsilon}_{II})$ ($\sigma_y=300$ MPa). Trailing Eulerian slot $s\in[3000,3250]$ km, $z\le 110$ km sets $\eta_{\text{trail}}=4\times 10^{19}$ (`free`) or $4\times 10^{23}$ Pa s (`pin`).
- **Advection & diffusion:** Deterministic sub-cell markers (`3×3` coarse/base, `4×4` fine/finest) advected by RK2 using streamfunction-derived velocities (including cylindrical metric $ds/dt = (R_s/r)u_\theta$) with conservative banded implicit finite-volume thermal diffusion ($\kappa=10^{-6}$ m$^2$ s$^{-1}$, insulating CMB) and Gerya–Yuen (2003) subgrid-diffusion-free marker temperature updates.
- **Diagnostics:** Referenced to $t_{660}$ (first time $z_{\text{tip}}\ge 660$ km for $T\le 0.85 T_m$, $z\ge \max(220, h_{\text{OP}}+60)$ km), we measure $f_{\text{LM},30}$ (fraction of cold-slab thermal-buoyancy area below $750$ km at $t_{660}+30$ Myr), $\tau_{\text{stag}}=t_{850}-t_{660}$, $L_{\text{flat},30}$, and mean velocities over $[t_{660}, \min(t_{\text{end}}, t_{660}+25\text{ Myr})]$ in NNR and deep-LM ($z>1200$ km) frames. Modes: **P** ($f_{\text{LM},30}\ge 0.50, z_{\text{tip},30}\ge 1000$ km), **S** ($f_{\text{LM},30}\le 0.20$ and $L_{\text{flat,max}}\ge 450$ km or $z_{\text{tip},30}<900$ km), **T** (transitional).

### 3.2 Analytical Verification Benchmarks (`code/verify_benchmarks.py`, all 8 pass)
| Benchmark | Grids / contrast | Relative $L_2$ error | Convergence rate |
|---|---|---|---|
| Cart. constant-$\eta$ box (uniform / stretched) | $n=24,48,96$ | $1.22\text{e-}6\to 4.68\text{e-}9$ / $1.90\text{e-}4\to 1.18\text{e-}5$ | 4.00, 4.03 / 2.00, 2.00 |
| Cart. constant-$\eta$ periodic (uniform / stretched) | $n=24,48,96$ | $2.14\text{e-}3\to 1.34\text{e-}4$ / $2.19\text{e-}3\to 1.37\text{e-}4$ | 2.00, 2.00 / 2.00, 2.00 |
| SolKz variable-$\eta(z)=e^{2Bz}$ | $1000\times$ jump | $4.81\text{e-}3\to 1.21\text{e-}3\to 3.04\text{e-}4$ | **1.99, 2.00** |
| Annulus rigid-body rotation nullspace | stretched $nz=65$ | $\max|2\dot{\varepsilon}_{r\theta}|/\omega = 4.82\text{e-}12$ | exact to roundoff |
| Annulus exact Stokes ($m=2,4$; stretched) | $n=20,40,80$ | $1.96\text{e-}3\to 1.24\text{e-}4$ / $2.44\text{e-}2\to 1.52\text{e-}3$ | **1.98, 2.00** / **2.01, 2.00** |
| Annulus radial power-law $\eta=(r/R_s)^{-8}$ | $126.2\times$ jump | $5.33\text{e-}3\to 1.33\text{e-}3\to 3.34\text{e-}4$ | **2.00, 2.00** |
| 1D half-space cooling `erf` (Cart / Annulus) | $nz=120$, 40 Myr | $6.73\text{e-}4$ / $2.11\text{e-}4$ ($z<500$ km) | — |
| Driven-lid Couette–return-flow ($u_x(0)=U_0$) | $121\times 41$ | $3.86\text{e-}2$ (`top=1.000`, `bot=-0.519` vs `-0.500`) | $O(\Delta z_0/2)$ lid shift |

Single-core annulus solve times: `256×65`: 0.097 s, `384×81`: 0.246 s, `512×81`: 0.330 s.

### 3.3 Exact 1D Two-Layer Lubrication Theory (`code/theory_balance.py`)
For $H_1=570$ km ($\eta_1=4\times 10^{20}$ Pa s), $H_2=2231$ km ($\eta_2=30\eta_1$), free-slip CMB, and zero net horizontal flux:
- $A_u^{\text{flat}} = 8.375\times 10^{14}$ Pa s m$^{-1}$ ($R_{\text{OP,basal}}=2.51\times 10^{21}$ Pa s, $R_{\text{far,basal}}=2.81\times 10^{22}$ Pa s, ratio $11.18$).
- Cylindrical annulus exact radial momentum integration yields $A_u^{\text{cyl}} = 7.677\times 10^{14}$ Pa s m$^{-1}$, i.e. **$A_u^{\text{cyl}}/A_u^{\text{flat}} = 0.9167$**, predicting $+9.1\%$ faster rollback in `G` than `P`.
- Measured on `121×57`: `G_free/P_free` $|v_{\text{OP}}| = 3.24/2.98 = 1.09$ ($\gamma=-2.0$) and $3.33/2.98 = 1.12$ ($\gamma=-2.5$); `G_pin/P_pin` $= 1.64/1.53 = 1.07$ ($-2.0$) and $1.61/1.52 = 1.06$ ($-2.5$), shifting both `G` critical boundaries $+0.028$ to $+0.046$ MPa K$^{-1}$ warmer than `P`.

---

## 4. Main Quantitative Results

### 4.1 Critical Clapeyron Slopes $\gamma_{660}^{\text{crit}}$ ($f_{\text{LM},30}=0.35$)

| Model family | Fine `161×73` bracket ($f_{\text{LM},30}$) | Fine `g_crit` (lin / mid $\pm \tfrac{w}{2}$) | Base `121×57` bracket ($f_{\text{LM},30}$) | Base `g_crit` |
|---|---|---|---|---|
| `G_free` (annulus, free) | $[-2.3125, -2.2500]$ ($0.306, 0.376$) | **$-2.273$** ($-2.281 \pm 0.031$) | $[-2.3750, -2.3125]$ ($0.340, 0.381$) | $-2.360$ |
| `P_free` (periodic, free) | — | — | $[-2.4375, -2.3750]$ ($0.324, 0.375$) | $-2.406$ |
| `R_free` (box, free) | $[-2.4375, -2.3750]$ ($0.349, 0.394$) | **$-2.437$** ($-2.406 \pm 0.031$) | $[-2.6875, -2.6250]$ ($0.343, 0.377$) | $-2.675$ |
| `G_pin` (annulus, pinned) | $[-3.0500, -3.0000]$ ($0.306, 0.357$) | **$-3.007$** ($-3.025 \pm 0.025$) | $[-3.1875, -3.1250]$ ($0.327, 0.367$) | $-3.151$ |
| `P_pin` (periodic, pinned) | — | — | $[-3.1875, -3.1250]$ ($0.347, 0.368$) | $-3.179$ |
| `R_pin` (box, pinned) | $[-3.2500, -3.2000]$ ($0.303, 0.364$) | **$-3.212$** ($-3.225 \pm 0.025$) | $[-3.5000, -3.4375]$ ($0.341, 0.371$) | $-3.481$ |
| `R_fix` (box, $u_{\text{OP}}=0$) | $[-3.6000, -3.5500]$ ($0.337, 0.388$) | **$-3.587$** ($-3.575 \pm 0.025$) | $[-3.8125, -3.7500]$ ($0.342, 0.378$) | $-3.799$ |

### 4.2 Sensitivity Shifts, Ratios & Mechanistic Decomposition (With Strict Bracket Bounds)

| Quantity | Fine `161×73` (linear / midpoint) | Fine `161×73` exact bracket bounds | Base `121×57` (linear; bounds) |
|---|---|---|---|
| `G_free → G_pin` (global resistance shift) | **0.734 / 0.744** MPa K$^{-1}$ | **$[0.688, 0.800]$** MPa K$^{-1}$ | $0.791$ ($[0.750, 0.875]$) |
| `R_free → R_pin` (matched box pinned shift) | **0.775 / 0.819** MPa K$^{-1}$ | **$[0.762, 0.875]$** MPa K$^{-1}$ | $0.806$ ($[0.750, 0.875]$) |
| `R_free → R_fix` (kinematic regional extreme) | **1.151 / 1.169** MPa K$^{-1}$ | **$[1.112, 1.225]$** MPa K$^{-1}$ | $1.124$ ($[1.062, 1.188]$) |
| `G_free − R_free` (global-vs-box free offset) | **+0.163 / +0.125** MPa K$^{-1}$ | **$[+0.062, +0.188]$** MPa K$^{-1}$ | $+0.315$ ($[+0.250, +0.375]$) |
| `G_pin − R_pin` (global-vs-box pinned offset) | **+0.205 / +0.200** MPa K$^{-1}$ | **$[+0.150, +0.250]$** MPa K$^{-1}$ | $+0.330$ ($[+0.250, +0.375]$) |
| `R_pin − R_fix` (compliance vs fixed lock) | **+0.376 / +0.350** MPa K$^{-1}$ | **$[+0.300, +0.400]$** MPa K$^{-1}$ | $+0.318$ ($[+0.250, +0.375]$) |
| Ratio `(R_free→R_fix) / (G_free→G_pin)` | **1.57× / 1.57×** | **$[1.39, 1.78]\times$** | $1.42\times$ ($[1.21, 1.58]\times$) |
| Ratio `(R_free→R_fix) / (R_free→R_pin)` | **1.48× / 1.43×** | **$[1.27, 1.61]\times$** | $1.39\times$ ($[1.21, 1.58]\times$) |
| Ratio `(R_free→R_pin) / (G_free→G_pin)` | **1.06× / 1.10×** | **$[0.95, 1.27]\times$** | $1.02\times$ ($[0.86, 1.17]\times$) |

See **`figures/fig1_morphologies.png`** and **`figures/fig2_phase_diagram.png`**.

### 4.3 Fine-Mesh (`161×73`) Mechanistic Confirmations (`data/p6_fine_confirm/`, `figures/fig3_mechanisms_and_driven.png`)
- **Rigid unyielding craton ($\gamma_{660}=-3.5$ MPa K$^{-1}$, `f_op_visc=10`, $\eta_{\max}=4\times 10^{24}$ Pa s, $\sigma_{y,\text{OP}}=10^{12}$ Pa):** `R_pin_rig` slows to $v_{\text{OP}} = -0.14$ cm yr$^{-1}$ ($f_{\text{LM},30} = 0.432$), closely matching `R_fix` ($-0.20$ cm yr$^{-1}$), whereas `G_pin_rig` still translates **$4.1\times$ faster** at $-0.57$ cm yr$^{-1}$ ($f_{\text{LM},30} = 0.367$).
- **Pure 2-plate global annulus (`G_2pl`, $\gamma_{660}=-2.5$ MPa K$^{-1}$):** Thickening $h_{\text{OP}} = 50 \to 260$ km slows $|v_{\text{OP}}|$ $2.54\times$ ($2.64 \to 1.04$ cm yr$^{-1}$) with no S$\to$P switch ($f_{\text{LM},30} = 0.033 \to 0.028$, both stagnant **S**).
- **Externally driven regional OP (`R_driven(U_OP)` at $\gamma_{660}=-3.5$ MPa K$^{-1}$):** Non-monotonic penetration — $U_{\text{OP}}=-3$ cm yr$^{-1}$ ($f_{\text{LM},30}=0.000$), $U_{\text{OP}}=0$ (`R_fix` at $-3.55$: $0.388$), $U_{\text{OP}}=+1$ cm yr$^{-1}$ ($0.455$, peak), $U_{\text{OP}}=+2$ cm yr$^{-1}$ ($0.083$, advance-induced stagnation).
- **Exact `R_driven(v_OP(t))` equivalence (6 fine runs at $\gamma_{660}=-2.0, -2.5$, NNR & deep-LM):**
  - `G_free(-2.0)`: $0.453 \to 0.487$ ($\Delta = +0.035$ NNR); `G_free(-2.5)`: $0.098 \to 0.104$ ($+0.006$ NNR), $0.086$ ($-0.012$ LM).
  - `G_pin(-2.0)`: $0.585 \to 0.593$ ($+0.008$ NNR); `G_pin(-2.5)`: $0.540 \to 0.546$ ($+0.006$ NNR), $0.532$ ($-0.008$ LM).
  - Mean $\Delta f_{\text{LM},30} = +0.006$ (range $[-0.012, +0.035]$), zero mode flips.

---

## 5. Numerical Convergence (`data/p5_conv/`, `figures/fig4_convergence_and_collapse.png`)

### 5.1 4-Level Spatial Convergence at $\gamma_{660}=-2.5$ MPa K$^{-1}$ (Where `G_free` is S and `G_pin/R_pin/R_fix` are P)
| Grid (`n_corr×nz`, `mpx×mpz`) | `R_free` $f_{\text{LM},30}$ / $v_{\text{OP}}$ | `R_pin` $f_{\text{LM},30}$ / $v_{\text{OP}}$ | `R_fix` $f_{\text{LM},30}$ / $v_{\text{OP}}$ | `G_free` $f_{\text{LM},30}$ / $v_{\text{OP}}$ | `G_pin` $f_{\text{LM},30}$ / $v_{\text{OP}}$ |
|---|---|---|---|---|---|
| `coarse` (`91×45`, `3×3`) | `0.375` / $-1.50$ | `0.405` / $-0.63$ | `0.408` / $-0.07$ | `0.100` / $-2.44$ | `0.385` / $-0.94$ |
| `base` (`121×57`, `3×3`) | `0.412` / $-2.45$ | `0.537` / $-1.14$ | `0.537` / $-0.13$ | `0.232` / $-3.34$ | `0.518` / $-1.79$ |
| `fine` (`161×73`, `4×4`) | **`0.286`** / $-2.78$ | **`0.564`** / $-1.27$ | **`0.596`** / $-0.16$ | **`0.098`** / $-3.42$ | **`0.540`** / $-1.79$ |
| **`finest` (`201×89`, `4×4`)** | **`0.036`** / $-3.30$ | **`0.561`** / $-1.74$ | **`0.609`** / $-0.21$ | **`0.023`** / $-3.81$ | **`0.505`** / $-2.29$ |

At $\gamma_{660}=-2.5$ MPa K$^{-1}$, `R_pin` (`0.564 → 0.561`), `R_fix` (`0.596 → 0.609`), `G_pin` (`0.540 → 0.505`), and `G_free` (`0.098 → 0.023`, both **S**, $\tau_{\text{stag}} = 40.9 \to 42.1$ Myr) preserve their slab mode from `fine` to `finest`. Note candidly that $|v_{\text{OP}}|$ still rises $11\text{–}37\%$ from `fine` to `finest` because the 25-km weak crustal channel continues sharpening as vertical cell spacing drops below $h_c$; because $\gamma_{660}=-2.5$ sits just $0.06$ MPa K$^{-1}$ colder than `R_free`'s fine critical boundary ($-2.437$), that velocity increase pushes `R_free(-2.5)` from transitional (`0.286`) into full stagnation (`0.036`). At $\gamma_{660}=-2.0$ MPa K$^{-1}$, `base → fine` agrees to $0.008\text{–}0.061$ across all four families (`G_free` $0.445 \to 0.453$, `R_free` $0.463 \to 0.477$, `G_pin` $0.546 \to 0.585$, `R_fix` $0.561 \to 0.622$) with zero mode flips.

### 5.2 Temporal Convergence (`base 121×57`, $\gamma_{660}=-2.5$ MPa K$^{-1}$)
| $\Delta t_{\max}$ (Myr) / CFL | `R_free` $f_{\text{LM},30}$ / $\tau$ / $v_{\text{OP}}$ | `G_free` $f_{\text{LM},30}$ / $\tau$ / $v_{\text{OP}}$ |
|---|---|---|
| `0.50` / `0.50` | `0.399` / `15.2` / $-2.43$ | `0.207` / `19.7` / $-3.22$ |
| `0.25` / `0.35` (used) | `0.412` / `15.2` / $-2.45$ | `0.232` / `19.9` / $-3.34$ |
| `0.125` / `0.25` | `0.408` / `15.3` / $-2.51$ | `0.227` / `19.5` / $-3.40$ |
| `0.0625` / `0.15` | `0.418` / `15.2` / $-2.51$ | `0.239` / `20.1` / $-3.31$ |

---

## 6. Weakest Step & Honest Scope Limits

1. **2D cylindrical annulus vs 3D spherical mantle:** Omits toroidal return flow around finite-width slab edges, multi-plate networks, and Earth's 3D area ratio $(R_s/R_{\text{CMB}})^2=3.35$ (vs 2D cylindrical $1.83$).
2. **Sub-cell crustal resolution drift (`161×73 → 201×89`):** $|v_{\text{OP}}|$ still increases $11\text{–}37\%$ from `fine` to `finest` (due to resolving $h_c=25$ km), shifting `R_free(-2.5)` from $0.286$ to $0.036$ near its critical boundary; confirming the full bisected phase boundaries on `201×89` (and `P_free`/`P_pin` on `161×73`) remains open.
3. **Boussinesq, single-subduction, simplified rheology & excluded sweeps:** Omits compressibility/adiabatic heating, latent heat, non-Newtonian creep, grain-size damage, and free-surface topography. Fine-mesh sweeps of interplate coupling ($\eta_c$), back-arc yield stress ($\sigma_{y,\text{OP}}$), transient step switches, and parameter ablations remain open and are excluded from claimed results.

---

## 7. Reproduction

```bash
bash reproduce.sh
```
Compiles `code/libstokes_slab.so` (single-thread OpenBLAS, zero warnings), passes all 8 analytical benchmarks (`code/verify_benchmarks.py`), runs the 1D 2-layer lubrication balance (`code/theory_balance.py`), and recomputes `data/analysis_summary.json` and `figures/fig1–fig4.png` from the 149 archived JSON/NPZ outputs in ~10 s (1 core, <0.5 GB RAM). Full from-scratch simulation reruns are invoked via `python3 code/run_suite.py all_base --workers 2` and `python3 code/run_fine_confirm.py all --workers 2`.

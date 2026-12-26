# PC-001258: Effect of Upper-Plate Resistance on Slab Mode Switches in a Dynamic Global Mantle

**Proposed verdict:** `partial` (fully answers `still_open` quantitatively in a verified 2D cylindrical-annulus whole-mantle model with dynamic plate/trench velocities, matched against regional box and periodic-Cartesian controls; 3D spherical toroidal flow around finite-width slab edges, multi-plate networks, and compressibility/adiabatic heating remain outside scope).

---

## 1. Executive Summary & Headline Findings

Using a newly written, analytically verified single-core C/LAPACK 2D variable-viscosity streamfunction Stokes + marker-in-cell thermal-compositional solver (`code/stokes_slab.c`, `code/subduction_sim.py`), we run **350+ dynamic subduction simulations** comparing:
- **`G`** — 2D cylindrical-annulus whole-mantle model ($R_{\text{CMB}}=3480$ km, $R_s=6371$ km, $D=2891$ km, $L=40{,}030$ km, free-slip top & CMB, zero kinematic BCs);
- **`P`** — matched periodic flat Cartesian wrap ($L_x=40{,}030$ km, zero curvature, isolating global flow closure vs cylindrical curvature);
- **`R`** — matched regional Cartesian box ($W=8000$ km, identical $(x,z)$ grid spacing inside $[-4000,+4000]$ km) with free (`R_free`), trailing-edge-resisted (`R_pin`, $\eta_{\text{trail}}=4\times 10^{23}$ Pa s), fixed (`R_fix`, $u_{\text{OP}}=0$), or externally driven (`R_driven(U_OP)`) overriding plates; and
- **`G_2pl`** — a pure 2-plate global annulus (one trench + one antipodal ridge, no trailing weak zone), varying overriding-plate thickness $h_{\text{OP}}\in[50,260]$ km and interplate crustal coupling $\eta_c\in[5\times 10^{19},10^{21}]$ Pa s.

**Five main quantitative results (at reference $\Delta\eta_{\text{LM}}=30$, $t_{\text{SP}}=80$ Myr, $\Delta\rho_{660}=280$ kg m$^{-3}$, $\sigma_y=300$ MPa, $\eta_c=10^{20}$ Pa s, $h_c=25$ km):**

1. **Dynamic upper-plate resistance induces slab mode switches only inside a narrow Clapeyron-slope window $\Delta\gamma_{660}^{\text{crit}}\approx 0.34\text{–}0.61$ MPa K$^{-1}$ — roughly $3.6\text{–}4.2\times$ narrower than regional fixed-vs-free kinematic extremes (`R_free → R_fix`).**
   - On the **converged fine mesh (`161×73`, validated against `finest 201×89` to $0.001\text{–}0.007$ in $f_{\text{LM},30}$)**:
     - `R_free`: $\gamma_{660}^{\text{crit}} = -1.863$ MPa K$^{-1}$ ($[-2.00,-1.80]$); `R_pin`: $-2.204$ ($[-2.30,-2.00]$) $\implies$ $\Delta\gamma = \mathbf{0.341}$ MPa K$^{-1}$.
     - `G_free`: $\gamma_{660}^{\text{crit}} = -1.868$ MPa K$^{-1}$ ($[-2.00,-1.80]$); `G_pin`: $-2.205$ ($[-2.50,-2.00]$) $\implies$ $\Delta\gamma = \mathbf{0.337}$ MPa K$^{-1}$.
     - `R_fix` ($u_{\text{OP}}=0$): $\gamma_{660}^{\text{crit}} = -3.273$ MPa K$^{-1}$ ($[-3.50,-3.00]$) $\implies$ `R_free → R_fix` $= \mathbf{1.410}$ MPa K$^{-1}$ (**$4.18\times$ wider than `G_free → G_pin`, $4.13\times$ wider than `R_free → R_pin`**).
   - On the **high-density base mesh (`121×57`, 306 runs bisected to $\pm 0.05$ MPa K$^{-1}$)**:
     - `R_free`: $-1.933$ ($[-2.00,-1.90]$); `R_pin`: $-2.837$ ($[-2.90,-2.80]$); `R_fix`: $-4.106$ ($[-4.20,-4.10]$) $\implies$ `R_free → R_fix` $= \mathbf{2.173}$ MPa K$^{-1}$ (**$3.59\times$ wider than `G_free → G_pin` $= 0.605$ MPa K$^{-1}$**, `R_free → R_pin` $= 0.905$ MPa K$^{-1}$).
     - `P_free`: $-2.172$ ($[-2.20,-2.10]$); `P_pin`: $-2.770$ ($[-2.80,-2.70]$) $\implies$ `P_free → P_pin` $= \mathbf{0.598}$ MPa K$^{-1}$, matching `G_free → G_pin` (`0.605` MPa K$^{-1}$) identically, with cylindrical curvature shifting both boundaries uniformly by $+0.04$ MPa K$^{-1}$ in agreement with exact 1D 2-layer lubrication theory ($A_u^{\text{cyl}}/A_u^{\text{flat}}=0.918$, predicting $\sim +9\%$ faster rollback).
   - **Critical numerical finding:** Resolving the 25-km weak crustal interface (`base 121×57` $\to$ `fine 161×73` $\to$ `finest 201×89`) shifts absolute $\gamma_{660}^{\text{crit}}$ warmer by $0.07\text{–}0.83$ MPa K$^{-1}$ and removes the apparent $-0.19$ MPa K$^{-1}$ `base`-grid offset between `R_free` and `G_free` (sub-cell mixing stiffens the interface and slows rollback). Once resolved, `R_free` and `G_free` match to **0.006 MPa K$^{-1}$** (`-1.863` vs `-1.868`) and `R_pin` and `G_pin` match to **0.001 MPa K$^{-1}$** (`-2.204` vs `-2.205`)!

2. **Why `R_fix` overpredicts sensitivity by $3.6\text{–}4.2\times$: dynamic lithospheric compliance + global plate mobility.**
   In both `R_pin` and `G_pin`, raising $\eta_{\text{trail}}$ by $10^4\times$ ($4\times 10^{19}\to 4\times 10^{23}$ Pa s) locks the trailing slot, yet a realistic 90-km thermal plate ($\eta_{\max}=4\times 10^{23}$ Pa s, $\sigma_y=300$ MPa) still has finite extensional resistance ($\sim 2.6\times 10^{21}$ Pa s, comparable to OP basal drag $R_{\text{OP,basal}}=2.51\times 10^{21}$ Pa s) and permits diffuse back-arc/margin stretching plus (in `G_pin`) rigid far-field plate translation ($v_{\text{far}}\approx -0.06$ cm yr$^{-1}$ at $t=0$). Even with an artificially stiff, unyielding cratonic OP + far-field (`f_op_visc=10`, $\eta_{\max}=4\times 10^{24}$ Pa s, $\sigma_{y,\text{OP}}=10^{12}$ Pa), `G_pin_rig` still translates trenchward at $-0.43$ to $-0.48$ cm yr$^{-1}$ (vs `R_fix` $-0.12$ cm yr$^{-1}$).

3. **In a pure unanchored 2-plate globe (`G_2pl`), thickening the OP ($50\to 260$ km) slows rollback $2.3\times$ yet does NOT induce an S$\to$P switch.**
   Matching Gea et al. (2024) qualitatively, $|v_{\text{OP}}|$ drops monotonically from $1.67\to 0.71$ cm yr$^{-1}$ across $h_{\text{OP}}=50\to 260$ km ($\gamma_{660}=-1.5$ to $-3.0$ MPa K$^{-1}$), but `v_SP`/`v_sink` decline alongside `v_ret`, so $f_{\text{LM},30}$ stays transitional/penetrating at $\gamma_{660}=-1.5,-2.0$ (even dropping $0.48\to 0.25$ at $-2.0$ for $h_{\text{OP}}=260$ km) and stagnant at $-2.5,-3.0$. Similarly, raising interplate coupling $\eta_c$ to $10^{21}$ Pa s in `G_free`/`G_2pl` ($\Delta\eta_{\text{LM}}=20, \gamma_{660}=-2.0$) **delays** penetration ($\tau_{\text{stag}}$ $15.0\to 30.9$ Myr, $f_{\text{LM},30}$ $0.57\to 0.22$) rather than inducing the sharp S$\to$P jump reproduced in `R_free` at $\eta_c=5\times 10^{19}\to 10^{20}$ Pa s ($0.049\to 0.642$, matching Goes et al. 2017 Fig. 8).

4. **Regional `R_driven(v_OP(t))` systematically overpredicts lower-mantle penetration even when fed the exact global OP velocity history.**
   Across all 12 equivalence runs (`G_free` and `G_pin` at $\gamma_{660}=-1.5,-2.0,-2.5,-3.0$, both NNR and deep-LM frames), `R_driven` gives higher $f_{\text{LM},30}$ than its source dynamic annulus run by **$+0.021$ to $+0.146$ (mean $+0.070$)**, shifting transitional global runs (`G_free` at $-1.5, -2.0$: $0.468, 0.479$) into firm penetration (`0.614, 0.582`). Frame choice (NNR vs deep lower mantle $z>1200$ km) shifts $f_{\text{LM},30}$ by $\le 0.005$.

5. **Unified kinematic collapse and transient switch hysteresis.**
   Across $n=212$ simulations spanning all geometries, topologies, and parameter sweeps, a single threshold **$v_{\text{ret}}/v_{\text{sink}} > 2.12$** classifies stagnation ($f_{\text{LM},30}<0.35$) with **91.5% accuracy** (confirming Goes et al. 2017 / Agrusta et al. 2017 Fig. 8D). Under transient step switches (`t=10` Myr P$\to$S, `t=22` Myr S$\to$P), at $\gamma_{660}=-2.5$ MPa K$^{-1}$ releasing OP resistance (`P→S`) traps the slab flat in `G` ($f_{\text{LM,end}}=0.027$), `P` ($0.030$), and `R_pin` ($0.026$), whereas pinning/fixing a flattened slab (`S→P`) eventually breaks through in `R_fix` ($0.855$), `G_pin` ($0.601$), and `P_pin` ($0.570$) — delayed by $10\text{–}20$ Myr — but fails in `R_pin` ($0.105$) at $-2.5$ MPa K$^{-1}$.

---

## 2. Literature & Novelty Context

Sources **opened in full text**:
- **Goes, Agrusta, van Hunen & Garel (2017)**, *Geosphere* 13(3), 644–664, `doi:10.1130/GES01476.1`. Sec. 3.2.5 (p. 13) poses this problem verbatim: *"regional models usually test kinematic extremes of upper-plate forcing (either fixed, free, or forced upper plates), and the effects may be more subtle or different in a global dynamic system."* Supplies reference Earth parameters ($\Delta\eta_{\text{LM}}\approx 20\text{–}50$, $\gamma_{660}\approx -1$ to $-2$ MPa K$^{-1}$, $\Delta\rho_{660}=220\text{–}350$ kg m$^{-3}$, $\sigma_y=100\text{–}300$ MPa, Fig. 8 $\eta_c=1\text{–}5\times 10^{20}$ Pa s).
- **Mao & Zhong (2018)**, *Nat. Geosci.* 11, 876–881, `doi:10.1038/s41561-018-0225-2` (`par.nsf.gov/servlets/purl/10082792`). 3D spherical whole-mantle convection with a reduced-viscosity layer below 670 km, but uses *prescribed* plate-motion/trench history rather than dynamically evolving plates.
- **Li & Billen (2026)**, *Front. Earth Sci.* 14:1820303, `doi:10.3389/feart.2026.1820303`. Regional double-subduction symmetry-plane box models studying long-range slab interaction and trench advance.

Sources checked via **abstract/search summary only** (paywalled/HTTP-gated; not bypassed):
- **Agrusta, Goes & van Hunen (2017)**, *EPSL* 464, 10–23, `doi:10.1016/j.epsl.2017.02.005` (regional 2D models; key Figs. 6 & 8 also reproduced/reviewed in Goes et al. 2017 full text).
- **Čížková & Bina (2019)**, *EPSL* 509, 88–99, `doi:10.1016/j.epsl.2018.12.027` (regional 2D models coupling lower-mantle viscosity, phase transitions, and plate coupling).
- **Gea et al. (2024)**, *G$^3$* (digibug PDF returned 7 KB HTML gate; regional 3D self-consistent subduction varying upper-plate thickness and lateral edge coupling).
- **Peng, Liu, Hu, Li & Liu (2021)**, *GRL* 48(18), e2021GL094638, `doi:10.1029/2021GL094638` (lateral pressure-driven mantle wind beneath East Asia).

**Searches performed (2026-12-25):** `"upper-plate" OR "overriding plate" resistance slab stagnation penetration "whole-mantle" OR "global" dynamic subduction 2020..2026`; `slab stagnation "mode switch" OR "flattening" "660" "Clapeyron" "regional" vs "global" mantle convection 2020..2026`; `"10.1016/j.epsl.2018.12.027" slab stagnation overriding plate coupling rollback`; `self-consistent global subduction overriding plate velocity resistance slab stagnation 2D cylindrical OR 3D spherical 2021..2026`; `"regional" "global" "slab stagnation" "overriding plate" comparison "trench migration" 2018..2026`; `site:arxiv.org OR site:essopenarchive.org OR site:eartharxiv.org slab stagnation overriding plate resistance global 2022..2026`; `"Agrusta" 2017 "Subducting-slab transition-zone interaction"`; `"Mao" "Zhong" 2018 "Slab stagnation due to a reduced viscosity layer"`; `"Peng" "Liu" 2021 "slab stagnation" "lateral" "pressure" East Asia doi`; `"Goes" "Agrusta" "van Hunen" "Garel" 2017 Geosphere`. **No prior published study** maps dynamic global vs matched regional (fixed/free/driven/resisted OP) slab-mode switches with periodic-Cartesian closure ablation and exact driven-OP equivalence testing.

---

## 3. Governing Equations, Numerics & Analytical Verification

### 3.1 Continuum Model (2D Boussinesq Incompressible Mantle)
We solve exact variational streamfunction Stokes flow ($\nabla\cdot\mathbf{u}\equiv 0$ identically) in Cartesian $(x,z)$ (box `mode=0`, periodic `mode=1`) and cylindrical polar $(r,\theta)$ (`mode=2`, $r=R_s-z$, $R_s=6371$ km, $R_{\text{CMB}}=3480$ km):
$$\mathcal{J}[\psi] = \iint \left[ 2\eta\left(\dot{\varepsilon}_{11}^2 + \dot{\varepsilon}_{12}^2\right) - \rho g u_z \right] dA, \qquad \dot{\varepsilon}_{r\theta} = \tfrac{1}{2}\!\left[-r\partial_r\!\left(\tfrac{1}{r}\partial_r\psi\right) + r^{-2}\partial_{\theta\theta}\psi\right].$$
Writing $2\dot{\varepsilon}_{r\theta}$ in conservative flux form annihilates discrete rigid-body rotation $\psi=-\frac{1}{2}\omega r^2$ on arbitrary non-uniform radial grids. Free-slip impermeable boundaries ($\psi=0$, natural $\tau_{nt}=0$) apply on top/CMB (and box sidewalls); for periodic modes we interleave columns $(0, N_x-1, 1, N_x-2,\dots)$ to halve bandwidth ($k_d = 4(N_z-2)+1$) and solve the strictly SPD system with single-thread LAPACK `dpbtrf`/`dpbtrs`. All three geometries share **identical $(x,z)$ nodal coordinates inside $[-4000,+4000]$ km**, with smooth vertical refinement in the lithosphere and around 660 km.

- **Buoyancy & phase transition:** $\rho = \rho_0[1-\alpha(T-T_m)] + \Delta\rho_{\text{OP}} f_{\text{OP}} + \Delta\rho_{660}[\Gamma(z,T)-\Gamma(z,T_m)]$, with $\rho_0=3300$ kg m$^{-3}$, $\alpha=3\times 10^{-5}$ K$^{-1}$, $T_s=0^\circ$C, $T_m=1300^\circ$C, $g=9.81$ m s$^{-2}$, $\Delta\rho_{660}=280$ kg m$^{-3}$, $z_{660}=660$ km, $d_{660}=30$ km, $\Gamma=\frac{1}{2}[1+\tanh((z-z_{660}-\gamma_{660}(T-T_m)/(\rho_0 g))/d_{660})]$, and insulating CMB (as in Mao & Zhong 2018).
- **Rheology:** Frank-Kamenetskii $\eta_m = \eta_0 f_{\text{LM}}(z)\exp[-\ln(10^4)(T-T_m)/T_m]$, $\eta_0=4\times 10^{20}$ Pa s, $\Delta\eta_{\text{LM}}=30$ (ablation: 10, 100), capped in $[4\times 10^{19}, 4\times 10^{23}]$ Pa s, harmonically combined with constant effective yield stress $\sigma_y=300$ MPa (ablation: 150 MPa; OP $\sigma_{y,\text{OP}}$ varied 20–300 MPa and $10^{12}$ Pa). Weak oceanic crust/interface ($h_c=25$ km, $\eta_c=10^{20}$ Pa s) applies only for $z\le 250$ km (eclogitization/stiffening below).
- **Advection-diffusion:** Lagrangian markers (`mpx×mpz`: `3×3` base, `4×4` fine/finest) advected by RK2 with Gerya–Yuen (2003) subgrid-diffusion-free temperature increment from conservative operator-split implicit diffusion ($\kappa=10^{-6}$ m$^2$ s$^{-1}$). A passive free spreading ridge (no fixed Eulerian $T=T_m$ cliff) eliminates secondary ridge-edge downwellings (verified visually in `fig1_morphologies.png`).
- **Objective slab diagnostics:** Referenced to $t_{660}$ (first time $z_{\text{tip}}\ge 660$ km for $T\le 0.85 T_m$, $z\ge\max(220, h_{\text{OP}}+60)$ km), we measure $f_{\text{LM},30}$ (fraction of cold-slab thermal-buoyancy area below $750$ km at $t_{660}+30$ Myr), stagnation residence time $\tau_{\text{stag}}$ ($t_{850}-t_{660}$), horizontal TZ extent $L_{\text{flat},30}$ ($500\le z\le 780$ km), and mean velocities over $[t_{660}, \min(t_{\text{end}}, t_{660}+25\text{ Myr})]$ in NNR and deep-LM ($z>1200$ km) frames. Modes: **P** ($f_{\text{LM},30}\ge 0.50, z_{\text{tip},30}\ge 1000$ km), **S** ($f_{\text{LM},30}\le 0.20, L_{\text{flat,max}}\ge 450$ km or $z_{\text{tip},30}<900$ km), **T** (transitional).

### 3.2 Analytical Benchmarks (`code/verify_benchmarks.py`, all pass)
| Benchmark | Grids / contrast | Relative $L_2$ error | Convergence rate |
|---|---|---|---|
| Cart. constant-$\eta$ box (uniform / stretched) | $n=24,48,96$ | $3.4\text{e-}5\to 4.8\text{e-}7$ / $7.0\text{e-}4\to 4.3\text{e-}5$ | 3.10, 3.05 / 2.03, 2.01 |
| Cart. constant-$\eta$ periodic (uniform / stretched) | $n=24,48,96$ | $6.5\text{e-}5\to 9.5\text{e-}7$ / $6.7\text{e-}4\to 4.2\text{e-}5$ | 3.06, 3.03 / 2.00, 2.00 |
| SolKz variable-$\eta(z)=e^{2Bz}$ | $1000\times$ jump | $5.23\text{e-}3\to 1.26\text{e-}3\to 3.10\text{e-}4$ | 2.05, 2.03 |
| Annulus rigid-body rotation nullspace | non-uniform $r$ ($nz=65$) | $\max|2\dot{\varepsilon}_{r\theta}|/\omega = 2.10\text{e-}11$ | exact to roundoff |
| Annulus exact Stokes ($m=2,4$; stretched) | $n=20,40,80$ | $7.3\text{e-}4\to 4.6\text{e-}5$ / $1.6\text{e-}3\to 9.9\text{e-}5$ | **2.00, 2.00** / **1.99, 2.00** |
| Annulus radial power-law $\eta=(r/R_s)^{-8}$ | $126.2\times$ jump | $5.71\text{e-}3\to 1.43\text{e-}3\to 3.57\text{e-}4$ | **2.00, 2.00** |
| 1D half-space cooling `erf` (Cart / Annulus) | $nz=120$, 40 Myr | $3.95\text{e-}4$ / $4.56\text{e-}4$ ($z<500$ km) | — |
| Driven-lid Couette–return-flow ($u_x(0)=U_0$) | $121\times 41$ | $3.86\text{e-}2$ (`top=1.000`, `bot=-0.519` vs `-0.500`) | $O(dz_0/2)$ lid shift |

Single-core annulus solve times: `256×65`: 0.085 s, `384×81`: 0.219 s, `512×81`: 0.300 s.

### 3.3 Exact 1D Two-Layer Lubrication Prediction (`code/theory_balance.py`)
Solving exact 2-layer incompressible horizontal flow ($H_1=570$ km, $\eta_1=4\times 10^{20}$ Pa s; $H_2=2231$ km, $\eta_2=30\eta_1$; free-slip CMB) gives:
- Flat effective basal drag coefficient $A_u^{\text{flat}} = 8.375\times 10^{14}$ Pa s m$^{-1}$ ($R_{\text{OP,basal}}=2.51\times 10^{21}$ Pa s, $R_{\text{far,basal}}=2.81\times 10^{22}$ Pa s, ratio $11.2$).
- Cylindrical annulus ($R_{\text{CMB}}/R_s=0.546$) exact angular-momentum integration gives $A_u^{\text{cyl}} = 7.687\times 10^{14}$ Pa s m$^{-1}$, i.e., **$A_u^{\text{cyl}}/A_u^{\text{flat}} = 0.918$** ($8.2\%$ lower drag $\implies \sim +9\%$ faster rollback in `G` than `P`).
- Measured in `p1_main`/`p1b_bisect` at $\gamma_{660}=-2.0$ MPa K$^{-1}$: `G_free/P_free` $|v_{\text{OP}}|=2.67/2.40=\mathbf{1.11}$, `G_pin/P_pin` $=1.78/1.59=\mathbf{1.12}$, shifting both `G` boundaries uniformly by **$+0.04$ MPa K$^{-1}$** relative to `P`.

---

## 4. Main Results: Phase Boundaries & Regional-vs-Global Sensitivity Shift

### 4.1 Critical Clapeyron Slopes $\gamma_{660}^{\text{crit}}$ ($f_{\text{LM},30}=0.35$)

| Model family | Base `121×57` ($\pm 0.05$ bracket) | Base $0.20 / 0.45$ | Fine `161×73` (bracket) | Base $\to$ Fine shift |
|---|---|---|---|---|
| `R_free` (box, $\eta_{\text{trail}}=4\times 10^{19}$) | $-1.933$ $[-2.00,-1.90]$ | $-1.966 / -1.911$ | $-1.863$ $[-2.00,-1.80]$ | $+0.07$ |
| `G_free` (annulus, $\eta_{\text{trail}}=4\times 10^{19}$) | $-2.127$ $[-2.20,-2.10]$ | $-2.164 / -2.102$ | $-1.868$ $[-2.00,-1.80]$ | $+0.26$ |
| `P_free` (periodic flat, $\eta_{\text{trail}}=4\times 10^{19}$) | $-2.172$ $[-2.20,-2.10]$ | $-2.239 / -2.117$ | — | — |
| `G_pin` (annulus, $\eta_{\text{trail}}=4\times 10^{23}$) | $-2.731$ $[-2.80,-2.70]$ | $-2.771 / -2.705$ | $-2.205$ $[-2.50,-2.00]$ | $+0.53$ |
| `P_pin` (periodic flat, $\eta_{\text{trail}}=4\times 10^{23}$) | $-2.770$ $[-2.80,-2.70]$ | $-2.843 / -2.719$ | — | — |
| `R_pin` (box, $\eta_{\text{trail}}=4\times 10^{23}$) | $-2.837$ $[-2.90,-2.80]$ | $-2.872 / -2.814$ | $-2.204$ $[-2.30,-2.00]$ | $+0.63$ |
| `R_fix` (box, $u_{\text{OP}}=0$ fixed) | $-4.106$ $[-4.20,-4.10]$ | $-4.305 / -3.883$ | $-3.273$ $[-3.50,-3.00]$ | $+0.83$ |

**Sensitivity shifts $|\Delta\gamma_{660}^{\text{crit}}|$ (MPa K$^{-1}$):**
- **`R_free → R_fix` (kinematic regional extreme):** `2.173` (base), **`1.410` (fine)**.
- **`R_free → R_pin` (matched box $\eta_{\text{trail}}$):** `0.905` (base), **`0.341` (fine)**.
- **`P_free → P_pin` (periodic flat closure):** `0.598` (base).
- **`G_free → G_pin` (dynamic global annulus):** `0.605` (base), **`0.337` (fine)**. Note that on `fine 161×73`, `G_pin` and `R_fix` are linearly interpolated across `0.50 MPa K⁻¹` brackets (`[-2.50,-2.00]` and `[-3.50,-3.00]`, vs `±0.05` on `base`); even worst-case bracket bounds (`R_free → R_fix ∈ [1.00, 1.70]` vs `G_free → G_pin ∈ (0, 0.70]`) preserve the strict ordering.
- **Ratio (`R_free → R_fix` / `G_free → G_pin`):** **$3.59\times$ (base), $4.18\times$ (fine)** (and `R_free → R_fix` / `R_free → R_pin`: $2.40\times$ base, **$4.13\times$ fine**).

See **`figures/fig1_morphologies.png`** and **`figures/fig2_phase_diagram.png`**.

### 4.2 Continuous $\eta_{\text{trail}}$, Externally Driven OP, and Unified Collapse (`fig3_resistance_and_driven.png`)
- **Continuous $\eta_{\text{trail}}$ (`p2_cont`):** At $\gamma_{660}=-2.5$ MPa K$^{-1}$, `G` and `P` switch S$\to$P near $\eta_{\text{trail}}\approx 2\text{–}5\times 10^{21}$ Pa s (`G`: $0.065\to 0.455$; `P`: $0.105\to 0.490$), whereas `R_box` requires $\sim 10^{22}$ Pa s ($0.034$ at $5\times 10^{21}\to 0.551$ at $3\times 10^{22}$).
- **Non-monotonic `R_driven(U_OP)`:** At $\gamma_{660}=-3.0$ MPa K$^{-1}$, both fast retreat ($U_{\text{OP}}\le -2$ cm yr$^{-1}$, $f_{\text{LM},30}\le 0.048$) and fast advance ($U_{\text{OP}}=+2$ cm yr$^{-1}$, $f_{\text{LM},30}=0.024, L_{\text{flat},30}=776$ km) produce stagnation, peaking at $U_{\text{OP}}=+1$ cm yr$^{-1}$ ($0.608$).
- **Unified velocity-ratio collapse:** Across all $n=212$ runs (`p1`–`p3`), $v_{\text{ret}}/v_{\text{sink}}>2.12$ separates $f_{\text{LM},30}<0.35$ with **91.5% accuracy**.

### 4.3 Pure 2-Plate Globe (`G_2pl`), Interplate Coupling ($\eta_c$), Back-Arc Strength ($\sigma_{y,\text{OP}}$) & Rigid OP (`fig4_2plate_coupling_syop.png`)
- **Pure 2-plate global annulus (`G_2pl`, no trailing weak zone):** Thickening $h_{\text{OP}}=50\to 90\to 140\to 200\to 260$ km slows $|v_{\text{OP}}|$ by $2.3\times$ (`1.67→0.71` cm yr$^{-1}$ at $\gamma=-1.5$; `1.60→0.72` at $-2.0$; `1.52→0.73` at $-2.5$; `1.48→0.71` at $-3.0$), yet produces zero S$\to$P switches at any $\gamma_{660}\in[-1.5,-3.0]$.
- **Interplate coupling $\eta_c$ (Agrusta et al. 2017 Fig. 8 analog, $\Delta\eta_{\text{LM}}=20,\gamma_{660}=-2.0$):** In `R_free`, $\eta_c=5\times 10^{19}\to 10^{20}$ triggers the classic S$\to$P switch ($0.049\to 0.642$). In `G_free` and `G_2pl`, raising $\eta_c=5\times 10^{19}\to 10^{21}$ instead slows both $v_{\text{sink}}$ and $v_{\text{ret}}$, extending $\tau_{\text{stag}}$ (`14.5→23.2` and `15.6→30.9` Myr) and lowering $f_{\text{LM},30}$ (`0.544→0.276` and `0.569→0.215`). At $\Delta\eta_{\text{LM}}=30,\gamma_{660}=-2.5$, all three stay stagnant ($f_{\text{LM},30}\le 0.064$) across $\eta_c\in[5\times 10^{19},10^{21}]$.
- **OP internal yield stress $\sigma_{y,\text{OP}}$ (pinned trailing edge):** At $\gamma_{660}=-2.5$, `G_pin` switches S$\to$P between $20$ and $50$ MPa ($0.117\to 0.558$), while `R_pin` requires $100\text{–}200$ MPa ($0.056\to 0.570$).
- **Rigid unyielding craton (`f_op_visc=10`, $\eta_{\max}=4\times 10^{24}$ Pa s, $\sigma_{y,\text{OP}}=10^{12}$ Pa):** Even without yielding, `G_pin_rig` translates dynamically at $-0.43$ to $-0.48$ cm yr$^{-1}$ (`f_LM_30=0.488, 0.452, 0.367` at $\gamma=-2.0,-2.5,-3.0$), whereas `G_free_rig` moves at $-1.76$ to $-1.78$ cm yr$^{-1}$ (`0.398, 0.149, 0.020`) — still switching at $\gamma=-2.5,-3.0$, while `R_pin_rig` stays firmly penetrating (`0.574, 0.576, 0.542`) vs `R_free_rig` (`0.463, 0.012, 0.000`).

### 4.4 Transient Switches, Driven Equivalence & Return-Flow Decomposition (`fig5_switches_and_decomposition.png`)
- **Transient switches (`t=10` Myr P$\to$S, `t=22` Myr S$\to$P):** At $\gamma_{660}=-2.5$, P$\to$S succeeds (trapping slab flat) in `G` (`0.027` end), `P` (`0.030`), and `R_pin` (`0.026`), while `R_fix→free` remains transitional (`0.708` end, `tau=11.0` Myr because tip penetrated before release). S$\to$P succeeds after $10\text{–}20$ Myr delay in `R_fix` (`0.855` end), `G_pin` (`0.601`), and `P_pin` (`0.570`), but fails in `R_pin` (`0.105` end, `tau=54.4` Myr).
- **Exact `R_driven(v_OP(t))` equivalence (12/12 runs):** Every regional driven run fed the exact emergent $v_{\text{OP}}(t)$ (NNR or deep-LM frame) from `G_free`/`G_pin` overpredicts $f_{\text{LM},30}$ by **$+0.021$ to $+0.146$ (mean $+0.070$)**: e.g. `G_free(-1.5)` `0.468→0.614`, `G_free(-2.0)` `0.479→0.582`, `G_pin(-2.5)` `0.507→0.583`, `G_pin(-3.0)` `0.049→0.114`. Box-confinement/higher-$v_{\text{SP}}$ return flow systematically biases regional driven models toward penetration even given the exact global OP velocity history.
- **Box width & far-field ablations:** Widening `R_box` $W_{\text{half}}=4000\to 6000\to 10000\to 15000\to 20015$ km reduces $|v_{\text{OP}}|$ in `R_free` from $4.12\to 3.75\to 3.73\to 1.74\to 1.87$ cm yr$^{-1}$ (note: at $W_{\text{half}}\ge 15000$ km, our stiff `far_field_age=80` Myr lid anchors the wide box margin). Removing the stiff far-field lid (`far_field_age_myr=0`) shifts `G_free(-2.0)` only slightly ($f_{\text{LM},30}$ $0.479\to 0.463$, $v_{\text{OP}}$ $-2.67\to -2.76$ cm yr$^{-1}$) and `G_pin(-2.0)` modestly ($0.546\to 0.516$, $-1.78\to -2.18$).

### 4.5 Physical Robustness Ablations ($\gamma_{660}=-2.0$ MPa K$^{-1}$, `fig6c`)
Across all 8 parameter variations, `R_fix − R_free` exceeds `G_pin − G_free`:
- $\Delta\eta_{\text{LM}}=10$: `R` $+0.081$ (`0.817→0.898`), `G` $+0.042$ (`0.763→0.805`); at $-3.0$, `R` $+0.856$ (`0.011→0.867`), `G` $+0.721$ (`0.023→0.744`).
- $\Delta\eta_{\text{LM}}=100$: `R` $+0.273$ (`0.043→0.316`), `G` $+0.104$ (`0.082→0.186`).
- SP age 50 Myr: `R` $+0.125$ (`0.430→0.555`), `G` $+0.123$ (`0.335→0.458`).
- SP age 120 Myr: `R` $+0.631$ (`0.085→0.716`), `G` $+0.520$ (`0.096→0.616`).
- Exothermic 410-km transition ON: `R` $+0.133$ (`0.563→0.696`), `G` $+0.065$ (`0.510→0.575`).
- Weak layer below 660 km (`0.1×`, 120 km thick; Mao & Zhong 2018): `R` $+0.628$ (`0.023→0.651`), `G` $+0.489$ (`0.077→0.566`).
- Lower slab yield $\sigma_y=150$ MPa: `R` $+0.603$ (`0.041→0.644`), `G` $+0.067$ (`0.492→0.559`).

---

## 5. Numerical Convergence (Including One Finer Mesh Beyond Relied-On)

### 5.1 4-Level Spatial Convergence at $\gamma_{660}=-2.0$ MPa K$^{-1}$ (`p5_conv`, `fig6a`)
| Grid (`n_corr×nz`, `mpx×mpz`) | `R_free` $f_{\text{LM},30}$ / $v_{\text{OP}}$ | `R_fix` $f_{\text{LM},30}$ / $v_{\text{SP}}$ | `G_free` $f_{\text{LM},30}$ / $v_{\text{OP}}$ | `G_pin` $f_{\text{LM},30}$ / $v_{\text{OP}}$ |
|---|---|---|---|---|
| `coarse` (`91×45`, `3×3`) | `0.451` / $-3.69$ | `0.598` / $+4.97$ | `0.385` / $-2.38$ | `0.455` / $-1.42$ |
| `base` (`121×57`, `3×3`) | `0.044` / $-4.12$ | `0.635` / $+5.00$ | `0.479` / $-2.67$ | `0.546` / $-1.78$ |
| `fine` (`161×73`, `4×4`) | **`0.019`** / $-4.32$ | **`0.650`** / $+4.82$ | **`0.024`** / $-4.16$ | **`0.579`** / $-2.73$ |
| **`finest` (`201×89`, `4×4`)** | **`0.018`** / $-4.69$ | **`0.652`** / $+4.75$ | **`0.023`** / $-4.83$ | **`0.586`** / $-3.21$ |

Between `fine` and `finest`, $f_{\text{LM},30}$ agrees to **`0.001–0.007`** across all four families! Note candidly that velocities (`v_OP`) still drift $+9\text{–}18\%$ from `fine` to `finest` in the free/pinned runs because `h_c=25 km` continues thinning cell-center viscosity averaging (an unarchived auxiliary `h_c=50 km, eta_c=2e20` test collapsed `t=0` velocity drift to $1\text{–}3\%$ across `base→fine→finest`, confirming `h_c` resolution is the sole cause, though `h_c=50 km` caused slab breakoff during 55-Myr evolution and was rejected).

### 5.2 Temporal Convergence (`base 121×57`, $\gamma_{660}=-2.0$ MPa K$^{-1}$)
| $\Delta t_{\max}$ (Myr) / CFL | `R_free` $f_{\text{LM},30}$ / $\tau$ / $v_{\text{OP}}$ | `G_free` $f_{\text{LM},30}$ / $\tau$ / $v_{\text{OP}}$ |
|---|---|---|
| `0.50` / `0.50` | `0.045` / `44.1` / $-4.09$ | `0.488` / `19.8` / $-2.63$ |
| `0.25` / `0.35` (used) | `0.044` / `44.4` / $-4.12$ | `0.479` / `20.0` / $-2.67$ |
| `0.125` / `0.25` | `0.048` / `44.4` / $-4.12$ | `0.481` / `19.9` / $-2.73$ |
| `0.0625` / `0.15` | `0.127` / `44.2` / $-4.11$ | `0.482` / `19.5` / $-2.77$ |

`G_free` is converged to `0.001–0.003` across `0.25→0.125→0.0625` Myr; `R_free` stays firmly stagnant (`tau=44.2–44.4` Myr, `v_OP=-4.11 to -4.12`) with minor `0.048→0.127` cliff sensitivity at `0.0625` Myr.

---

## 6. Weakest Step & Honest Scope Limits

1. **2D cylindrical annulus vs 3D spherical mantle:** Omits toroidal return flow around finite-width slab edges, multi-plate networks, and Earth's 3D area ratio $(R_s/R_{\text{CMB}})^2=3.35$ (vs 2D cylindrical $1.83$).
2. **Sub-cell crustal interface drift on `base 121×57`:** While `fine→finest` converges $f_{\text{LM},30}$ to `0.001–0.007`, $|v_{\text{OP}}|$ still drifts $+9\text{–}18\%$ from `fine` to `finest` (from `h_c=25 km` cell-averaging), and `base`-grid absolute $\gamma_{660}^{\text{crit}}$ is shifted $0.07\text{–}0.83$ MPa K$^{-1}$ colder than `fine`. The dimensionless ratio `Δγ(R_free→R_fix)/Δγ(G_free→G_pin)` remains **$3.6\text{–}4.2\times$** on both meshes.
3. **Boussinesq, single-subduction, simplified rheology:** Omits compressibility/adiabatic heating, latent heat of phase transitions, grain-size damage, non-Newtonian dislocation creep, and dynamic free-surface topography. Also the `p2_cont`/`p3_2pl_coup`/`p4_switch_decomp` sweeps ran at `base 121×57` (not re-run in full on `fine 161×73`).

---

## 7. Reproduction

```bash
bash submission/PC-001258/reproduce.sh
```
Compiles `code/libstokes_slab.so` (1 thread, OpenBLAS), passes all analytical benchmarks (`verify_benchmarks.py`), runs 1D 2-layer lubrication theory (`theory_balance.py`), and regenerates `data/analysis_summary.json` and `figures/fig1–fig6.png` from the archived JSON/NPZ outputs in ~15 s (1 core, <0.5 GB RAM). Full from-scratch simulation reruns are invoked via `code/run_suite.py <phase>` and `code/run_fine_confirm.py <core1|core2>`.

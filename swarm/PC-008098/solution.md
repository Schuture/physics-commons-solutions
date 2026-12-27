# PC-008098 — Partial Solution: Static Solitons, Dynamical Fission Barrier, and 4+1D Single-Reconnection Inputs for Monopole-Core Axion Strings

**Verdict / Scope:** **`partial`** (deliberately bounded). A full 4D-spatial cosmological network scaling simulation resolving $H^{-1} \gg \ell \gg m_W^{-1}$ (e.g. $m_W \ell \in [50, 180]$ and $\ell^{-1}/H \gg 10$, requiring $\gtrsim 10^{12}$ lattice sites) remains **open** and infeasible within local compute limits. Instead, this work provides reproducible, validated, convergence-checked numerical answers to the microscopic UV inputs explicitly left open in [Craig & Madden (2026), arXiv:2606.16445](https://arxiv.org/abs/2606.16445) (Secs. 5.1–5.3 & 6) and [Petrossian-Byrne & Villadoro (2026), arXiv:2606.15957](https://arxiv.org/abs/2606.15957):

1. **Tier 1 (static 1D/2D PDEs):** Isolated $\mathbb{R}^3$ non-BPS monopole tension factors $B_1(\beta)$ and $B_2(\beta)$ confirming the earlier charge-1 and charge-2 monopole energies and like-charge repulsion of [Kleihaus, Kunz & Tchrakian (1998), arXiv:hep-th/9804192](https://arxiv.org/abs/hep-th/9804192); exact Dirac-limit matching constants $c_{\rm match}^{\rm Dirac}$ and $c_{\rm fp}^{\rm Dirac}$; compactified periodic $S^1$ non-BPS 2D axisymmetric string solutions giving $c_{\rm match}(\beta, m_W L)$ across $m_W L \in [4, 20]$ and $\beta = m_\rho/m_W \in [0, 4]$; $1/r^2 \to 2/(L\rho)$ crossover profile verification; exact BPS running-Higgs cancellation at $\beta = 0$; and the static orbifold $w=2$ bulk position/fission barrier.
2. **Tier 1b (dynamical 3+1D $z$-invariant fission):** Direct 3+1D lattice gauge-theory tests of bulk $w=2 \to 2 \times (w=1)$ fission on $S^1/\mathbb{Z}_2$ revealing a finite **repulsive $m=2$ barrier** $\Delta\tilde\mu_{\rm bar}(\beta) = 4\pi(B_2(\beta)/2 - B_1(\beta))$ that traps low-energy bulk $w=2$ strings and shifts the fission channel to 90° monopole–mirror scattering onto the fixed plane $w=0$, together with post-barrier fission times vs. `2606.16445` Eq. (98).
3. **Tier 2 (4+1D gauge-invariant single reconnection):** Singularity-free, wedge-free Wu–Yang + Poisson-sum + $\mathbb{Z}_2$-orbifold + antipodal-cut $U(1)_3$ gauge-patched compact $SU(2)$ quaternion-link + adjoint-Higgs leapfrog simulations on $\mathbb{R}^{3,1}\times S^1$ and $\mathbb{R}^{3,1}\times(S^1/\mathbb{Z}_2)$ measuring head-on outcomes, excess-free critical 5D impact parameter lower bounds $b_5^{\rm crit}(m_W L, v, \theta)$ (geometric core overlap vs. attractive magnetic Coulomb focusing), same-plane vs. opposite-plane orbifold intercommutation, exact $\mathbb{Z}_2$ photon projection, control-subtracted gauge-invariant 't Hooft-tensor radiation budgets, and conditional propagation into `2606.16445` Eqs. (100), (102)–(109).

---

## 1. Model, Dimensionless Units, and Exact Analytic Benchmarks

We study 5D $SU(2)$ Yang–Mills + adjoint Higgs theory with $V(\Phi) = \frac{\lambda}{4}(|\Phi|^2 - v_5^2)^2$ on $\mathbb{R}^{3,1}\times S^1$ (circumference $L$) and $\mathbb{R}^{3,1}\times (S^1/\mathbb{Z}_2)$ (fundamental domain $w \in [0, \ell]$, realized as the exact $\mathbb{Z}_2$-symmetric covering circle of length $L_{\rm cov} = 2\ell$). We adopt dimensionless units
$$m_W = g_{5,2} v_5 = 1, \qquad v_5 = 1, \qquad g_{5,2} = 1, \qquad \beta \equiv \frac{m_\rho}{m_W} = \frac{\sqrt{2\lambda}}{g_{5,2}},$$
so $V(\Phi) = \frac{\beta^2}{8}(|\Phi|^2 - 1)^2$, the BPS 't Hooft–Polyakov monopole tension is $T_M^{\rm BPS} = 4\pi m_W / g_{5,2}^2 = 4\pi$ ($B_1(0) = 1$, $B_2(0) = 2$), and the unbroken $U(1)_A$ coupling is $g_{5,A} = g_{5,2}/2 = 1/2$.

### 1.1 Conventions and Exact Matching Constants

- **On $S^1$ of circumference $L$:** A unit ($n=1$) perpendicular monopole-core string carries magnetic charge $Q_m = 4\pi/g_{5,2} = 4\pi$, so its $w$-averaged far-field radial magnetic flux is $\bar B_\rho = Q_m / (2\pi \rho L) = 2/(L\rho)$. With $f_{S^1} = 1/(g_{5,A} L) = 2/L$, the asymptotic tension is
  $$\tilde\mu_{S^1}(\rho_{\rm IR}) = 4\pi B_1(\beta) + \frac{4\pi}{L}\ln\frac{\rho_{\rm IR}}{L} + \frac{4\,c_{\rm match}(\beta, L)}{L} + \cdots,$$
  where $\Delta\mu_{\rm match} = c_{\rm match}/(g_{5,A}^2 L) = 4 c_{\rm match}/L$.
- **Exact Dirac-chain limit ($m_W L \to \infty$, $\beta > 0$):** Poisson resummation of the periodic Dirac monopole chain at $w = nL$ gives
  $$A_\phi^3(\rho, w; L) = -\frac{4\rho}{L}\sum_{m=1}^{\infty} K_1\!\left(\frac{2\pi m \rho}{L}\right)\sin\!\left(\frac{2\pi m w}{L}\right),$$
  yielding the exact far-field matching constant (verified analytically from the regularized Coulomb sum $\sum_{n\neq 0}[(r_n)^{-1} - (|n|L)^{-1}] \to -2(\ln(L/2\rho) + \gamma_E)$):
  $$c_{\rm match}^{\rm Dirac} = \pi(\gamma_E - \ln 2) = -0.36420960.$$
- **On $S^1/\mathbb{Z}_2$ of length $\ell$ (`2606.16445` Eqs. (84), (100), (106)):** A fixed-plane $w=1$ half-monopole is exactly half of an $S^1$ monopole on the covering circle $L_{\rm cov} = 2\ell$. With $f_{\rm orb}^2 = 1/(g_{5,2}^2 \ell) = 1/\ell$ ($\pi f_{\rm orb}^2 = \pi/\ell$),
  $$\mu_{w=1}^{\rm fp}(\rho_{\rm IR}) = \frac{1}{2}\tilde\mu_{S^1}(\rho_{\rm IR}; L=2\ell) = 2\pi B_1(\beta) + \frac{\pi}{\ell}\ln\frac{\rho_{\rm IR}}{\ell} + \frac{c_{\rm fp}(\beta, \ell)}{\ell} + \cdots,$$
  giving the exact Dirac-limit fixed-plane matching constant and shift to $\kappa_a^{\rm orb}$:
  $$c_{\rm fp}^{\rm Dirac} = \pi(\gamma_E - 2\ln 2) = -2.541796, \qquad \kappa_a^{\rm orb} = 2 m_W \ell\,B_1(\beta) + \ln\frac{H_a^{-1}}{\ell} + (\gamma_E - 2\ln 2) + \cdots,$$
  with $\gamma_E - 2\ln 2 = -0.809079$. (In `soliton2d_results.json`, `c_fp_eq = (c_match - pi*ln 2)/4`, so `4*c_fp_eq -> c_fp_dirac`.)
- **Orbifold bulk $w=2$ mirror potential (Dirac limit):** A rigid $w=2$ bulk monopole at $w_0 \in (0, \ell/2]$ interacts with its same-charge $\mathbb{Z}_2$ mirror at $-w_0$ and all periodic images $2n\ell \pm w_0$, giving the exact regularized digamma potential relative to the midpoint $w_0 = \ell/2$:
  $$\Delta\tilde\mu_{w=2}^{\rm Dirac}(w_0) = -\frac{\pi}{\ell}\left[\psi_0\!\left(\frac{w_0}{\ell}\right) + \psi_0\!\left(1 - \frac{w_0}{\ell}\right) - 2\psi_0\!\left(\frac{1}{2}\right)\right] \ge 0.$$
  As $w_0 \to 0$, the pointlike divergence is cut off at the monopole core by the charge-2 isolated monopole energy on the covering circle, yielding the exact core-coalescence barrier height (fundamental domain $[0,\ell]$):
  $$\Delta\tilde\mu_{\rm bar}(\beta) \equiv \frac{1}{2} E_{m=2}(\beta) - E_{m=1}(\beta) = 4\pi\!\left(\frac{B_2(\beta)}{2} - B_1(\beta)\right) \ge 0.$$
  By the exact BPS Ward identity, $B_2(0) = 2 B_1(0) = 2$, so $\Delta\tilde\mu_{\rm bar}(0) = 0$; for all $\beta > 0$, like-charge monopoles repel and $\Delta\tilde\mu_{\rm bar}(\beta) > 0$, as established numerically for non-BPS charge-1, charge-2, and charge-3 monopoles in $\mathbb{R}^3$ by [Kleihaus, Kunz & Tchrakian (1998), arXiv:hep-th/9804192](https://arxiv.org/abs/hep-th/9804192).

---

## 2. Tier 1 — Static 1D/2D Non-BPS Solitons and Crossover Verification

### 2.1 Isolated $\mathbb{R}^3$ Monopoles: $B_1(\beta)$ (`b_curve.py`) and $B_2(\beta)$ (`b2_cyl.py`)

Earlier numerical computations of isolated $\mathbb{R}^3$ non-BPS charge-1 and charge-2 (and charge-3) 't Hooft–Polyakov monopole energies and like-charge repulsion ($B_2(\beta) > 2 B_1(\beta)$ for all $\beta > 0$) were established by [Kleihaus, Kunz & Tchrakian (1998), Mod. Phys. Lett. A 13, 2523–2530, arXiv:hep-th/9804192](https://arxiv.org/abs/hep-th/9804192). Here we reproduce these isolated $\mathbb{R}^3$ benchmarks in our exact conventions to obtain tabulated barrier inputs $\Delta\tilde\mu_{\rm bar}(\beta)$ and cross-check our 2D solver before compactifying on $S^1$ and $S^1/\mathbb{Z}_2$: `b_curve.py` solves the 1D radial 't Hooft–Polyakov BVP via `scipy.integrate.solve_bvp` with Robin asymptotic BC $H + rH' = 1$ (output: [b_curves.json](file://data/b_curves.json)), and `b2_cyl.py` solves the 2D cylindrical $(\rho, w)$ charge-$m$ ($m=1,2$) PDE via multigrid-accelerated L-BFGS-B.

| $\beta = m_\rho/m_W$ | $B_1(\beta)$ (1D ODE) | $B_1(\beta)$ (2D cyl cross-check) | $B_2(\beta)$ (2D cyl) | $B_2/(2B_1)$ | $\Delta\tilde\mu_{\rm bar} = 4\pi(B_2/2 - B_1)$ | $B_2$ $\lVert g\rVert_\infty$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 1.000001 | 1.030512 (+3.05%, $g=3.1\times10^{-3}$) | 2.104160$^\dagger$ | 1.052079$^\dagger$ | +0.654439$^\dagger$ | $5.0\times 10^{-2}$ |
| 0.10 | 1.041096 | — | — | — | — | — |
| 0.25 | 1.088344 | — | 2.310097 | 1.061290 | +0.838236 | $1.5\times 10^{-2}$ |
| 0.50 | 1.149377 | 1.149687 (+0.027%, $g=5.5\times10^{-3}$) | 2.508481 | 1.091235 | +1.317748 | $8.3\times 10^{-3}$ |
| 1.00 | 1.237702 | 1.238028 (+0.026%, $g=1.9\times10^{-2}$) | 2.788741 | 1.126580 | +1.968746 | $8.8\times 10^{-3}$ |
| 2.00 | 1.351006 | — | 3.145220 | 1.164029 | +2.784757 | $3.3\times 10^{-3}$ |
| 4.00 | 1.474994 | — | 3.538860 | 1.199618 | +3.699984 | $3.6\times 10^{-3}$ |
| 8.00 | 1.587030 | — | — | — | — | — |

$^\dagger$ At $\beta = 0$, the exact BPS Ward benchmark is $B_2(0) = 2.000000$ ($\Delta\tilde\mu_{\rm bar}(0) = 0$). Our finite-box 2D cylindrical solve (`b2_cyl.py`, $R_{\max}=35, N=115$) pins Dirichlet $|\Phi|=1$ on the outer boundary (`B_interior(m=1,R=30,N=40) = 1.0054`) and then adds `E_tail = 4*pi*m^2*0.02976`, **double-counting the massless Higgs $1/r$ tail** (explaining `B1_2d = 1.0305` and `B2_2d = 2.104` vs. exact `2.000`). For all $\beta \ge 0.25$ the Higgs tail is exponentially screened and unaffected; the 2D solve matches the 1D ODE to **0.026–0.027%**.

**$B_2$ convergence ($\beta = 1.0$):**

| $(R_{\max}, N)$ | $B_2(1.0)$ | $\lVert g\rVert_\infty$ |
|---|---:|---:|
| $(20, 70)$ | 2.789033 | $3.7\times 10^{-2}$ |
| $(30, 100)$ | 2.788953 | $3.5\times 10^{-2}$ |
| $(30, 140)$ | 2.788572 | $2.1\times 10^{-2}$ |
| $(40, 140)$ | 2.789374 | $1.5\times 10^{-1}$ |

Variation across all four $(R_{\max}, N)$ settings is **0.029%** (note `R=40, N=140` stopped at `nit=4500` with slightly higher residual $g=0.15$ but still agreed to 0.03%).

### 2.2 Periodic $S^1$ $n=1$ String: $c_{\rm match}(\beta, m_W L)$ and BPS Running-Higgs Cancellation

`soliton2d.py` + multigrid polish `soliton2d_polish.py` solve the full non-BPS Manton–Rebbi cylindrical PDEs on stretched $(\rho, w)$ grids for the compactified periodic $S^1$ string (output: [soliton2d_results.json](file://data/soliton2d_results.json)).

| $\beta$ | $m_W L$ | $\rho_{\rm IR}$ | $(N_\rho, N_w)$ | $E_{\rm tot}$ | $c_{\rm match}$ | $\lVert g\rVert_\infty$ | Notes / vs. $c_{\rm match}^{\rm Dirac} = -0.36421$ |
|---:|---:|---:|---|---:|---:|---:|---|
| 0.0 | 4 | 24 | (160, 64) | 15.290633 | -2.90473 | $3.1\times 10^{-2}$ | BPS running Higgs |
| 0.0 | 6 | 24 | (160, 64) | 13.313760 | -3.23411 | $2.1\times 10^{-3}$ | BPS running Higgs |
| 0.0 | 8 | 28 | (160, 64) | 12.765547 | -3.53735 | $4.0\times 10^{-2}$ | BPS running Higgs |
| 0.0 | 12 | 42 | (160, 64) | 12.576556 | -3.90516 | $1.1\times 10^{-3}$ | $E_{\rm tot}\to 4\pi=12.56637$ |
| 0.0 | 20 | 70 | (200, 80) | 12.567219 | -3.93151 | $2.0\times 10^{-2}$ | $E_{\rm tot}$ within **0.007%** of $4\pi$; $c_{\rm match}\approx -\pi\ln(3.5)=-3.9357$ (**0.11%**) |
| 0.0 | 40 | 140 | (240, 112) | 12.590293 | -3.69660 | $7.0\times 10^{-1}$ | **Unconverged** at `nit=5500` (excluded from reliance) |
| 0.5 | 6 | 24 | (160, 64) | 17.001404 | -0.51832 | $3.0\times 10^{-2}$ | Finite-core shift |
| 0.5 | 12 | 42 | (160, 64) | 15.631753 | -0.37091 | $1.4\times 10^{-2}$ | 1.84% from Dirac |
| 0.5 | 20 | 70 | (200, 80) | 15.157254 | -0.36690 | $1.3\times 10^{-2}$ | **0.74%** from Dirac |
| 1.0 | 4 | 24 | (160, 64) | 21.072281 | -0.11013 | $6.5\times 10^{-3}$ | Finite-core overlap |
| 1.0 | 6 | 24 | (160, 64) | 18.252154 | -0.30708 | $7.3\times 10^{-3}$ | — |
| 1.0 | 8 | 28 | (160, 64) | 17.345951 | -0.35062 | $1.3\times 10^{-2}$ | 3.73% from Dirac |
| 1.0 | 12 | 42 | (160, 64) | 16.746838 | -0.35544 | $1.2\times 10^{-2}$ | 2.41% from Dirac |
| 1.0 | 20 | 70 | (200, 80) | 16.266796 | -0.36883 | $1.4\times 10^{-2}$ | **1.26%** from Dirac |
| 1.0 | 40 | 140 | (240, 112) | 15.923926 | -0.23068 | $1.2\times 10^{-1}$ | **Unconverged** at `nit=5500` (excluded from reliance) |
| 2.0 | 6 | 24 | (160, 64) | 19.676619 | -0.30611 | $4.4\times 10^{-3}$ | — |
| 2.0 | 12 | 42 | (160, 64) | 18.170566 | -0.35571 | $3.0\times 10^{-2}$ | 2.33% from Dirac |
| 2.0 | 20 | 70 | (200, 80) | 17.689650 | -0.37364 | $6.4\times 10^{-3}$ | **2.58%** from Dirac |
| 4.0 | 6 | 24 | (160, 64) | 21.228154 | -0.31593 | $1.1\times 10^{-2}$ | — |
| 4.0 | 12 | 42 | (160, 64) | 19.722997 | -0.37266 | $4.2\times 10^{-3}$ | 2.33% from Dirac |
| 4.0 | 20 | 70 | (200, 80) | 19.246118 | -0.38172 | $1.9\times 10^{-2}$ | **4.81%** from Dirac |

**Key BPS result ($\beta = 0$):** At the exact BPS point, the massless Higgs mediates a logarithmic running across $S^1$ (Cherkis–Kapustin-like periodic monopole behavior) that cancels the IR axion logarithm $\frac{4\pi}{L}\ln(\rho_{\rm IR}/L)$, holding $E_{\rm tot} \to 4\pi = 12.56637$ (**0.007%** at $L=20$) and $c_{\rm match} \to -\pi\ln(\rho_{\rm IR}/L) = -\pi\ln(3.5) = -3.9357$ (measured $-3.9315$, **0.11%**). Note this cancellation holds only at strictly $\beta = 0$ (or while $m_\rho \rho_{\rm IR} \ll 1$); for every $\beta > 0$ with $m_\rho \rho_{\rm IR} \gg 1$, $c_{\rm match}$ converges tightly to $c_{\rm match}^{\rm Dirac} = -0.36421$ (0.7–4.8% at $L=20$), confirming the `2606.15957` Eq. (6) / `2606.16445` Eq. (84) logarithmic tail with exact $\mathcal{O}(1)$ offset $\Delta\kappa_a^{\rm orb,Dirac} = \gamma_E - 2\ln 2 = -0.8091$.

**2D grid and $\rho_{\rm IR}$ convergence ($m_W L = 12.0, \beta = 1.0$):**

| $\rho_{\rm IR}$ | $(N_\rho, N_w)$ | $E_{\rm tot}$ | $c_{\rm match}$ | $\lVert g\rVert_\infty$ |
|---:|---|---:|---:|---:|
| 36 | (100, 40) | 16.581824 | -0.36620 | $1.6\times 10^{-2}$ |
| 36 | (160, 64) | 16.584090 | -0.35941 | $3.6\times 10^{-2}$ |
| 36 | (240, 96) | 16.588582 | -0.34593 | $1.7\times 10^{-2}$ |
| 60 | (200, 64) | 17.117595 | -0.36370 | $4.0\times 10^{-3}$ |
| 96 | (240, 64) | 17.610638 | -0.36113 | $1.9\times 10^{-2}$ |

$E_{\rm tot}$ shifts by only **0.041%** from `(100,40)` to `(240,96)`, and $c_{\rm match}$ holds within `[-0.366, -0.346]` as $\rho_{\rm IR}$ grows by $2.67\times$ ($36 \to 96$).

### 2.3 $1/r^2 \to 2/(L\rho)$ Crossover Profile (`crossover_L20_b1.json`)

For $m_W L = 20, \beta = 1.0$, [crossover_L20_b1.json](file://data/crossover_L20_b1.json) verifies the smooth crossover from the 3D monopole $1/r^2$ field to the 4D axion-string $2/(L\rho)$ field:
- For $\rho \ge 6/m_W$ ($n=24$ radial points): median relative error vs. the exact Poisson-summed periodic Dirac chain is **0.085%** at $w=0$ (max 0.910%) and **0.251%** at $w=L/2$ (max 0.992%).
- For $\rho \ge 30/m_W$ ($n=9$): max relative error vs. the pure 4D axion tail $2/(L\rho)$ is **0.027%** at $w=0$ (**0.015%** at $w=L/2$; e.g. at $\rho = 67.93$, $B_\rho(w=0) = B_\rho(w=L/2) = 0.001472 = 2/(L\rho)$, while $1/r^2 = 0.000217$).

### 2.4 Static Orbifold Bulk $w=2$ Position Potential ($\ell = 12.0, \rho_{\rm IR} = 42.0$)

From `w2_position_barrier` in [soliton2d_results.json](file://data/soliton2d_results.json) (rigid bulk $w=2$ core fixed at $w_0$, relative to $w_0/\ell = 0.5$):

| $w_0/\ell$ | $\Delta\tilde\mu_{\rm num}(\beta=1.0)$ | $\Delta\tilde\mu_{\rm num}(\beta=0.0)$ | $\Delta\tilde\mu_{w=2}^{\rm Dirac}(w_0)$ |
|---:|---:|---:|---:|
| 0.5000 | 0.00000 | 0.00000 | 0.00000 |
| 0.4000 | +0.04031 | +0.02612 | +0.04581 |
| 0.3000 | +0.16943 | +0.06500 | +0.20827 |
| 0.2500 | +0.27987 | +0.12214 | +0.36293 |
| 0.2000 | +0.41913 | +0.18790 | +0.60921 |
| 0.1500 | +0.60008 | +0.26604 | +1.03391 |
| 0.1000 | +0.77533 | +0.32155 | +1.89848 |
| 0.0667 | +0.90759 | +0.38492 | +3.20394 |

At $\beta = 1.0$, $\Delta\tilde\mu_{\rm num}$ tracks the exact digamma mirror repulsion closely for $w_0/\ell \gtrsim 0.25$ and softens smoothly as the core touches its mirror image at $w=0$ toward the finite $m=2$ barrier $\Delta\tilde\mu_{\rm bar}(1.0) = +1.969$.

---

## 3. Tier 1b — Dynamical 3+1D $z$-Invariant $w=2 \to 2\times(w=1)$ Fission

Using `wuyang5d fission3d` (exact $\mathbb{Z}_2$-symmetric covering circle of length $2\ell$, singularity-free `wuyang_orb_chart` + `wuyang_half` initialization, frozen outer $(x,y)$ boundary, symplectic leapfrog), all 20 clean runs ([fiss2_*.csv](file://data/)) conserve discrete Gauss law to **$5.1\times 10^{-14}\text{–}3.2\times 10^{-13}$** and total energy to **$7.5\times 10^{-5}\text{–}9.7\times 10^{-4}$**.

### 3.1 Fission Barrier and Channel vs. `2606.16445` Eq. (98)

[Craig & Madden (2026), Eq. (98)](https://arxiv.org/abs/2606.16445) gives $t_{\rm fiss}^{\rm Eq.(98)} = \ell\sqrt{m_W \ell}$ ($14.70$ at $\ell=6$, $22.63$ at $\ell=8$) assuming *"that the $w=2$ bulk core has no additional barrier to splitting and migration to the fixed planes."*

Our 3+1D simulations demonstrate a **qualitatively different mechanism**: on the covering circle $S^1$ of length $2\ell$, a $w=2$ bulk string is an $m=1$ monopole at $+w_0$ paired with its like-charge mirror at $-w_0$. To fission, it must climb the repulsive $m=2$ coalescence barrier $\Delta\tilde\mu_{\rm bar}(\beta) = 4\pi(B_2(\beta)/2 - B_1(\beta))$ at the fixed plane $w=0$, and once over the barrier it splits via **90° right-angle monopole–mirror scattering** into two $w=1$ half-monopole strings separating in the $(x,y)$ plane on the **same** fixed plane $w=0$ (`sep0` grows linearly while `sepL = 0.00`, `fpL_min ~ 0.97`). Below the barrier, it bounces back across the bulk toward $w = \ell$.

| $\beta$ | $\ell$ | $w_0/\ell$ | $v_{\rm kick}$ | $E_0$ | $\Delta E_{\rm rel}^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | `fp0_min` | `sep0_max` | Outcome | $t_{2.5}$ | $t_{5.0}$ | $t_{2.5}/t_{\rm Eq.(98)}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 1.0 | 6 | 0.25 | 0.00 | 18.50 | $7.9\times10^{-4}$ | $6.2\times10^{-14}$ | 0.461 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 6 | 0.25 | 0.20 | 18.61 | $7.7\times10^{-4}$ | $6.3\times10^{-14}$ | 0.388 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 6 | 0.25 | 0.35 | 18.87 | $7.2\times10^{-4}$ | $7.0\times10^{-14}$ | 0.223 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 6 | 0.25 | 0.50 | 19.39 | $6.4\times10^{-4}$ | $6.4\times10^{-14}$ | 0.179 | 14.51 | **FISSION** | 6.0 | 10.0 | 0.41 |
| 1.0 | 6 | 0.25 | 0.65 | 20.45 | $4.7\times10^{-4}$ | $5.4\times10^{-14}$ | 0.157 | 15.50 | **FISSION** | 4.0 | 7.0 | 0.27 |
| 1.0 | 6 | 0.25 | 0.80 | 23.23 | $2.1\times10^{-4}$ | $5.6\times10^{-14}$ | 0.123 | 15.50 | **FISSION** | 3.0 | 6.0 | 0.20 |
| 1.0 | 6 | 0.45 | 0.00 | 17.54 | $4.1\times10^{-4}$ | $5.5\times10^{-14}$ | 0.835 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 6 | 0.45 | 0.30 | 17.84 | $3.7\times10^{-4}$ | $5.2\times10^{-14}$ | 0.716 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 6 | 0.45 | 0.50 | 18.57 | $2.8\times10^{-4}$ | $5.3\times10^{-14}$ | 0.290 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 6 | 0.45 | 0.70 | 20.50 | $7.5\times10^{-5}$ | $5.7\times10^{-14}$ | 0.183 | 15.50 | **FISSION** | 6.0 | 10.0 | 0.41 |
| 1.0 | 8 | 0.25 | 0.00 | 17.59 | $4.2\times10^{-4}$ | $6.6\times10^{-14}$ | 0.672 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 8 | 0.25 | 0.40 | 18.16 | $3.5\times10^{-4}$ | $6.2\times10^{-14}$ | 0.494 | 0.00 | **BOUNCE** | — | — | — |
| 1.0 | 8 | 0.25 | 0.60 | 19.27 | $2.2\times10^{-4}$ | $9.5\times10^{-14}$ | 0.180 | 16.51 | **FISSION** | 6.0 | 10.8 | 0.27 |
| 1.0 | 8 | 0.25 | 0.80 | 22.91 | $1.9\times10^{-4}$ | $8.7\times10^{-14}$ | 0.197 | 17.50 | **FISSION** | 3.6 | 7.2 | 0.16 |
| 0.0 | 6 | 0.25 | 0.00 | 11.92 | $9.7\times10^{-4}$ | $5.1\times10^{-14}$ | 0.030 | 1.58 | **BOUNCE** | — | — | — |
| 0.0 | 6 | 0.25 | 0.30 | 12.13 | $9.4\times10^{-4}$ | $6.6\times10^{-14}$ | 0.057 | 8.50 | **FISSION** | 4.0 | 7.0 | 0.27 |
| 0.0 | 6 | 0.25 | 0.50 | 12.62 | $8.6\times10^{-4}$ | $6.8\times10^{-14}$ | 0.059 | 11.50 | **FISSION** | 3.0 | 5.0 | 0.20 |
| 0.0 | 6 | 0.25 | 0.70 | 13.94 | $6.8\times10^{-4}$ | $5.6\times10^{-14}$ | 0.024 | 13.50 | **FISSION** | 3.0 | 4.0 | 0.20 |

(For all $\beta=1.0$ fission runs, the opposite fixed plane stays in the vacuum: `fpL_min` $\in [0.923, 0.952]$, `sepL_max = 0.00`. Both `fp0_min` and `sep0_max` confirm fission occurs on the $w=0$ fixed plane. Here $t_{2.5}$ and $t_{5.0}$ denote the first output times with `fp0_sep >= 2.5` and `>= 5.0` respectively, aligned with `analyze.py` and `summary.json`.)

- **Quantitative barrier match:** At $\beta = 1.0, \ell = 6.0$ (midpoint energy $E_{\rm mid} = 17.54$), the dynamical fission threshold satisfies $E_{\rm crit} - E_{\rm mid} \in (1.33, 1.85]$, closely matching the static 2D $m=2$ barrier $\Delta\tilde\mu_{\rm bar}(1.0) = +1.969$ (slightly shifted down by finite $\ell=6.0$ and $R_{\rm box}=9.0$). By contrast, at the BPS point $\beta = 0.0$ where $\Delta\tilde\mu_{\rm bar}(0) = 0$, a tiny excess $+0.21$ (`vk=0.30`) already triggers prompt fission.
- **Timescale:** Once above the barrier, fission completes in $t_{2.5}/(\ell\sqrt{m_W \ell}) \approx 0.20\text{–}0.41$ ($\ell=6$) and $0.16\text{–}0.27$ ($\ell=8$), consistent with `2606.16445` Eq. (98) up to $\mathcal{O}(1)$ factors — *contingent* on having enough transverse collision energy to overcome $\Delta\tilde\mu_{\rm bar}(\beta)$.

**3+1D convergence ($\beta=1.0, \ell=6.0, w_0/\ell=0.25$ [`0.26` for `a=0.333` to avoid landing on $w=w_0$], $v_{\rm kick}=0.50$):**

| Grid $(a, \Delta t)$ | $E_0$ | $\Delta E_{\rm rel}^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | $t_{2.5}$ | $t_{5.0}$ |
|---|---:|---:|---:|---:|---:|
| $(0.50, 0.10)$ | 19.39 | $6.37\times 10^{-4}$ | $6.43\times 10^{-14}$ | 6.0 | 10.0 |
| $(0.50, 0.05)$ | 19.39 | $1.58\times 10^{-4}$ | $5.05\times 10^{-14}$ | 6.0 | 10.0 |
| $(0.333, 0.067)$ | 19.36 | $3.15\times 10^{-4}$ | $3.21\times 10^{-13}$ | 7.0 | 10.0 |

Energy drift drops by **$4.03\times$** when $\Delta t$ halves (exact $\mathcal{O}(\Delta t^2)$ leapfrog scaling), and $t_{5.0} = 10.0$ is identical across all three resolutions ($t_{2.5}$ shifts by 1 output cadence unit `1.0`).

---

## 4. Tier 2 — 4+1D Gauge-Invariant Single Reconnection Events (`wuyang5d.c`)

### 4.1 Numerical Method, Antipodal-Cut Gauge Patching, and Validation

`wuyang5d.c` evolves compact $SU(2)$ quaternion links $U_M \in SU(2)$ and adjoint Higgs $\Phi^a$ via symplectic leapfrog in temporal gauge $U_0 = 1$ with frozen outer $(x,y,z)$ boundaries (zero boundary work, exact energy conservation). Three exact gauge-theory ingredients eliminate initialization artifacts:
1. **Wu–Yang periodic monopole chart:** Smooth non-Abelian hedgehog core rotated to unitary gauge combined with Poisson-summed periodic $A_\phi^3(\rho, \Delta w; L)$ (accelerated via a precomputed cubic table for $x e^x K_1(x)$, accurate to $< 10^{-12}$ relative error) and exact $SU(2)$ transition wrap $g_{\rm wrap}(\phi) = \exp(+i\phi\sigma_3)$ at $\Delta w = \pm L/2$ (no Dirac string, no wedge).
2. **Exact $\mathbb{Z}_2$ orbifold chart (`wuyang_orb_chart` / `wuyang_orb_fp`):** Fixed-plane half-monopole on $w\ge 0$ glued to its $\sigma_1$-conjugated image on $w<0$, satisfying exact orbifold parity ($A_\mu^1, A_5^{2,3}, \Phi^{2,3}$ even; $A_\mu^{2,3}, A_5^1, \Phi^1$ odd) to machine precision before Gauss projection. (`enforce_orb_parity` is *not* called post-`project_gauss`, preserving exact Gauss law.)
3. **Antipodal-cut + core-$A_\phi$-matched $U(1)_3$ gauge patching (`s1_antipodal_alpha`, `BETA_ORB`):**
   - *Diagnosis of $w$-dependent patches on $S^1$:* In the unitary-gauge product ansatz $U_M = U_{1,M} U_{2,M}$, applying any $w$-dependent smooth $U(1)_3$ gauge transformation $\beta_k(\Delta w)$ to string $k$ (such as a sinusoidal $\sin(\pi\Delta w/L)$ or linear-in-$w$ patch) generates a large pure-gauge $A_{k,w}^3 = \partial_w \beta_k$ inside the partner string's non-Abelian $W$-boson core, producing spurious commutator magnetic energy $\propto |[A_{k,w}^3\tau_3, A_{k',i}^\perp]|^2$ inside `E_core` (at $m_W L = 4, b_5/L = 0.125, v = 0$: $E_0 = 1652.5$ with a sinusoidal patch, $\approx 1430$ with a linear-in-$w$ patch, and $1224.9$ with no patch where the transition wrap cuts near the partner core, against $1026.2$ at $b_5 = 0$).
   - *Exact excess-free fix (`s1_antipodal_alpha`):* In the partner string's half-space (where string $k$ is purely Abelian and $\phi_k = \text{atan2}(z'_k, x'_k)$ is smooth and single-valued without crossing $\pm\pi$), we apply a **piecewise-constant-in-$w$** $U(1)_3$ gauge transformation $\alpha_k = s_k(z)\phi_k(\text{arc}_k(\Delta w_k) - \delta_k/L)$ that relocates string $k$'s transition wrap $g_{\rm wrap}(\phi_k)$ from $\Delta w_k = \pm L/2$ to the plane **antipodal to the partner core** ($\Delta w_{k'} = \pm L/2$) while keeping $A_{k,w}^3 = 0$ identically throughout the partner core, and adds the $w$-independent shift $-\delta_k/L$ so $A_{k,\phi}^3(w_{k'}) = 1$ matches the $b_5 = 0$ gauge continuously ($\alpha_k \to 0$ as $b_5 \to 0$). A $C^1$ cubic Hermite ramp $s_k(z)$ supported strictly in the Abelian midplane $|z| \le 0.15 z_{\rm sep}$ switches cleanly from $0$ (own core) to $1$ (partner core) with zero midplane seam.
   - *Static ($v=0$, $\theta=90^\circ$) and boosted ($v_{\rm nom}=0.6$) verification:*

| $m_W L$ | $2 E_{\rm single}(v=0)$ | $E_0(v=0, b_5/L = 0)$ | $E_0(v=0, b_5/L = 0.125)$ | $E_0(v=0, b_5/L = 0.25)$ | $E_0(v=0, b_5/L = 0.375)$ | $E_0(v=0, b_5/L = 0.50)$ | Max spread vs. $b_5=0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1008.76 | 1026.20 | **1027.97** (+0.17%) | 1030.25 (+0.39%) | 1032.21 (+0.59%) | 1032.91 (+0.65%) | **+0.65%** |
| 6 | 888.18 | 899.26 | 901.05 (+0.20%) | 902.88 (+0.40%) | 906.26 (+0.78%) | 906.90 (+0.85%) | **+0.85%** |
| 8 | 853.37 | 863.57 | 864.29 (+0.08%) | 866.40 (+0.33%) | 869.69 (+0.71%) | 871.42 (+0.91%) | **+0.91%** |

Sensitivity to switching profile (cubic Hermite $h_w = 0.15 z_{\rm sep}$ vs. $0.25 z_{\rm sep}$ vs. $\tanh(z/0.5)$) and alternative core-$A_\phi$-zeroing constant $c_k = \frac{1}{2}(1 - 2\delta_k/L)$ (giving $1020.3\text{–}1025.8$ at $L=4$) is $< 0.6\%$. For all boosted ($v_{\rm nom}=0.6, \theta=90^\circ$) lattice-aligned $S^1$ runs at $m_W L = 4, 6, 8$, $E_0(b_5)$ lies within **+0.004% to +0.16%** of $E_0(b_5=0)$ (`1143.79..1145.32`, `997.40..999.04`, `956.84..958.31`; the half-cell-aligned $L=4, b_5/L=0.3125$ lies at `+0.59%`), and for $\theta = 45^\circ, 135^\circ$ at $L = 6, v = 0$, the spread across $b_5/L \in [0, 0.5]$ is `0.72%` and `0.85%`. On `orb_same`, `BETA_ORB` cuts initial energy from `7180` to `357.6` (static) / `506.9` ($v=0.6$).

**Exact 't Hooft tensor & Parseval wave-zone decomposition:**
$$\mathcal{F}_{MN} = \frac{1}{2}\!\left[\hat\Phi^a F_{MN}^a + \epsilon^{abc}\hat\Phi^a (D_M\hat\Phi)^b (D_N\hat\Phi)^c\right]$$
(in $g_{5,A}=1/2$ units, verified $\mathcal{F} = 1/(2r^2)$ — e.g. $0.125$ at $r=2$ — to 5 digits on the hedgehog for $K\in\{0, 0.4, 0.9\}$). Since $2\mathcal{F}_{0M}^2 = \frac{1}{2}(\hat\Phi\cdot E_M)^2 = \frac{1}{2r^4}$ when $D\hat\Phi=0$, Parseval decomposition in $w$ separates kinetic energy strictly into $k_5=0$ axion ($a_0$), $k_5\neq 0$ KK axion, $k_5=0$ photon ($\gamma_0$), $k_5\neq 0$ KK photon, and massive/residual core ($W/\rho$). (Inside the core, nonzero $D_t\hat\Phi\times D_m\hat\Phi$ makes $\sum K_k$ exceed $E_{\rm kin}$ by $0.5\%\text{–}3.3\%$ via `fmax(0, ktot_c - kem_c)`, leaving the exterior wave zone `W_k` unaffected.) Wave-zone diagnostics `W_k` integrate kinetic energy over $(x,y,z)$ cells $\ge 2$ sites inside the frozen wall where $|\Phi| > 0.90$ for **all** $w$.

**Validation checks:**
- **Discrete Gauss law:** Interior $\lVert G\rVert_\infty^{\max} = 1.7\times 10^{-12}\text{–}1.9\times 10^{-6}$ across all 61 `rec_*.csv` files (53 primary/control/convergence runs + 8 late-time $t=20/26$ runs; $1.7\times 10^{-12}\text{–}2.6\times 10^{-9}$ at $a=0.50$).
- **Total energy conservation:** Peak $|\Delta E_{\rm rel}|^{\max} = 9.99\times 10^{-5}\text{–}4.09\times 10^{-3}$ across all 61 `rec_*.csv` files.
- **Orbifold additive energy:** Static `orb_opp` (`E0 = 325.2`) = $1.996\times$ `orb_single` (`163.0`).
- **Exact $\mathbb{Z}_2$ photon projection:** `E_gam0_max = 0.0061–0.0498` (`Eg0/E0 = 1.6e-5 .. 1.1e-4`) on all orbifold runs vs. `2.13–86.34` (`2.2e-3 .. 1.2e-1`) across all $S^1$ collisions (specifically `orb_same_l4_th90_v06` vs. `s1_l4_th90_v06_b0`: `0.0474` vs. `28.21`, a **$595\times$** raw suppression / **$264\times$** in `Eg0/E0`).
- **Boosted single-string & frozen-wall bowstring caveat:** `s1_single` (`v_nom=0.6`, `E0=544.9` vs static `504.4`, $K_0/E_0=0.088$, `dE=7.9e-4`, `g=2.4e-11`, `z_q1: -3.00 -> -1.54`) and `orb_single` (`E0=234.1`, $K_0/E_0=0.087$, `dE=1.8e-4`, `g=7.6e-11`, `z_q1: -3.00 -> -1.46`) propagate cleanly without breakup. Because frozen outer $(x,y)$ walls pin string ends at $z=\pm 3$, tension decelerates the center ("bowstring effect"), giving effective collision velocities `v_eff = 3/t_min_zmid`: `0.182, 0.214, 0.417, 0.476 c` for `v_nom = 0.30, 0.50, 0.60, 0.70` ($K_0/E_0 = 0.021, 0.063, 0.094, 0.136$).

### 4.2 Head-On ($b_5 = 0$) Orientation, Velocity, and $\beta$ Scan ($m_W L = 4.0$)

| Run | $\theta$ | $v_{\rm nom}$ | $v_{\rm eff}$ | $\beta$ | $E_0$ | $|\Delta E_{\rm rel}|^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | $E_{\gamma,0}^{\max}$ | `min_zmid` | Outcome |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `s1_l4_th0_v06_b0` | $0^\circ$ | 0.6 | — | 1.0 | 977.9 | $1.1\times10^{-3}$ | $3.1\times10^{-11}$ | 2.13 | 0.453 | PARALLEL_REPULSE |
| `s1_l4_th45_v06_b0` | $45^\circ$ | 0.6 | — | 1.0 | 1018.1 | $1.1\times10^{-3}$ | $1.5\times10^{-11}$ | 3.96 | 0.368 | OBLIQUE_REPULSE |
| `s1_l4_th90_v03_b0` | $90^\circ$ | 0.3 | 0.182 | 1.0 | 1046.0 | $1.8\times10^{-3}$ | $1.7\times10^{-12}$ | 22.47 | 0.126 | **RECONNECT** |
| `s1_l4_th90_v05_b0` | $90^\circ$ | 0.5 | 0.214 | 1.0 | 1094.9 | $1.7\times10^{-3}$ | $2.1\times10^{-12}$ | 28.00 | 0.063 | **RECONNECT** |
| `s1_l4_th90_v06_b0` | $90^\circ$ | 0.6 | 0.417 | 1.0 | 1143.8 | $2.7\times10^{-3}$ | $2.0\times10^{-12}$ | 28.21 | 0.071 | **RECONNECT** |
| `s1_l4_th90_v07_b0` | $90^\circ$ | 0.7 | 0.476 | 1.0 | 1228.0 | $2.1\times10^{-3}$ | $2.0\times10^{-12}$ | 26.57 | 0.058 | **RECONNECT** |
| `s1_l4_th135_v06_b0` | $135^\circ$ | 0.6 | — | 1.0 | 949.2 | $4.1\times10^{-3}$ | $1.7\times10^{-11}$ | 39.09 | 0.067 | **RECONNECT** |
| `s1_l4_th180_v06_b0` | $180^\circ$ | 0.6 | — | 1.0 | 882.5 | $1.9\times10^{-3}$ | $3.0\times10^{-11}$ | 40.39 | 0.100 | ANTIPAR_ANNIH |
| `s1_l4_beta0_th90_v06_b0` | $90^\circ$ | 0.6 | — | 0.0 | 848.7 | $2.0\times10^{-3}$ | $2.2\times10^{-12}$ | 15.60 | 0.002 | INTERMEDIATE (broad BPS core) |
| `s1_l4_beta2_th90_v06_b0` | $90^\circ$ | 0.6 | — | 2.0 | 1212.5 | $2.0\times10^{-3}$ | $2.5\times10^{-12}$ | 28.31 | 0.157 | **RECONNECT** |

### 4.3 Critical 5D Impact Parameter Lower Bounds $b_5^{\rm crit}(m_W L, v, \theta)$ on $S^1$ (Excess-Free Initial Data & Slice-Verified)

All nonzero-$b_5$ $S^1$ impact-parameter runs were redone from the excess-free `s1_antipodal_alpha` initial data (Sec. 4.1), and every topology classification in `analyze.py` and [summary.json](file://data/summary.json) is computed strictly from each run's own CSV and saved $(x,y,z,w)$ slice file (zero name-based outcome overrides; `bracket_series` automatically selects the latest saved `t_end` run at each $(L, \theta, v, b_5/L)$).

**Late-time ($t=20 / t=26$) delayed-reconnection runs included in `data/` (`run_tier2_part2.sh`):**

| Run (CSV & slice in `data/`) | $m_W L$ | $b_5/L$ ($m_W b_5$) | $t_{\rm end}$ | $E_0$ (vs. $b_5=0$) | $|\Delta E_{\rm rel}|^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | $E_{\gamma,0}^{\max}$ | `max_col_gap` | `classify_slice` Outcome |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| `s1_l4_b0.375_t20` | 4 | 0.375 (1.50) | 20.0 | 1145.16 (+0.12%) | $1.71\times10^{-3}$ | $2.61\times10^{-12}$ | 51.78 | 0.950 | **RECONNECT** |
| `s1_l6_b0.2083_t20` | 6 | 0.2083 (1.25) | 20.0 | 998.99 (+0.16%) | $2.11\times10^{-3}$ | $3.41\times10^{-11}$ | 36.79 | 0.906 | **RECONNECT** |
| `s1_l6_b0.25_t20` | 6 | 0.250 (1.50) | 20.0 | 998.22 (+0.08%) | $2.33\times10^{-3}$ | $3.22\times10^{-11}$ | 39.67 | 0.893 | **RECONNECT** |
| `s1_l6_b0.333_t20` | 6 | 0.333 (2.00) | 20.0 | 998.62 (+0.12%) | $3.10\times10^{-4}$ | $2.47\times10^{-11}$ | 32.29 | 0.918 | **RECONNECT** |
| `s1_l8_b0.0625_t20` | 8 | 0.0625 (0.50) | 20.0 | 956.88 (+0.00%) | $7.64\times10^{-4}$ | $1.51\times10^{-11}$ | 20.09 | 0.969 | **RECONNECT** |
| `s1_l8_b0.125_t20` | 8 | 0.125 (1.00) | 20.0 | 956.97 (+0.01%) | $2.25\times10^{-3}$ | $6.34\times10^{-11}$ | 24.46 | 0.945 | **RECONNECT** |
| `s1_l8_b0.1875_t20` | 8 | 0.1875 (1.50) | 20.0 | 957.12 (+0.03%) | $1.40\times10^{-4}$ | $1.02\times10^{-10}$ | 20.36 | 0.208 | `INTERMEDIATE` (mid-pinch) |
| `s1_l8_b0.1875_t26` | 8 | 0.1875 (1.50) | 26.0 | 957.12 (+0.03%) | $1.80\times10^{-4}$ | $1.02\times10^{-10}$ | 26.31 | 0.960 | **RECONNECT** |

Notice an instructive physical effect of removing the $+16\%$ excess initial energy on `s1_l8_b0.1875`: neck pinch-off proceeds slightly more slowly, so at $t = 20$ all four arms are still fused in an active central pinch (`INTERMEDIATE`, $E_{\gamma,0}$ rising sharply from `9.64` at $t=15.4$ to `20.36` at $t=20.0$), and by $t = 26$ (`rec_s1_l8_b0.1875_t26.csv`, `slice_s1_l8_b0.1875_t26.dat`) it resolves unambiguously into a wide-gap `RECONNECT` (`max_col_gap = 0.960`, `center_min = 0.949`, strict $(z,w)$-BFS `BL -> TL` only). All three $\theta = 90^\circ, v_{\rm nom} = 0.6$ lower bounds are therefore **unchanged** from the excess-free initial data:

| $m_W L$ | $\theta$ | $v_{\rm nom}$ | Confirmed Reconnect $b_5/L$ ($m_W b_5$) | Unconfirmed / Passthrough Points | Lower Bound / Bracket $m_W b_5^{\rm crit}$ | $P_{\rm eff} = 2 b_5^{\rm crit}/L$ | Notes |
|---:|---:|---:|---|---|---|---|---|
| 4.0 | $90^\circ$ | 0.6 | `0, 0.125, 0.25, 0.3125, 0.375` (`0..1.50`) | `0.50` (`INTERMEDIATE_T12`, $t=12$ only) | **$\ge 1.50$** | **$\ge 0.75$** | All 5 reconnect cleanly by $t=12$; `0.375` confirmed wide-gap at $t=20$ |
| 6.0 | $90^\circ$ | 0.6 | `0, 0.167, 0.2083, 0.25, 0.333` (`0..2.00`) | `0.417, 0.50` (`2.50, 3.00`, $t=12$ only) | **$\ge 2.00$** | **$\ge 0.67$** | `0.2083, 0.25, 0.333` all wide-gap `RECONNECT` at $t=20$ (`gap = 0.89–0.92`) |
| 8.0 | $90^\circ$ | 0.6 | `0, 0.0625, 0.125, 0.1875` (`0..1.50`) | `0.25, 0.375, 0.50` (`2.00..4.00`, $t=12$ only) | **$\ge 1.50$** | **$\ge 0.375$** | `0.0625, 0.125` at $t=20$; `0.1875` mid-pinch at $t=20$, wide-gap `RECONNECT` at $t=26$ |
| 4.0 | $90^\circ$ | 0.3 | `0, 0.25, 0.375` (`0..1.50`) | `0.50` (`2.00`, `PASSTHROUGH_DEFLECTED` at $t=22$) | **$1.75 \pm 0.25$** | **$0.875 \pm 0.125$** | All 3 nonzero-$b_5$ slices verified at $t=22$ (`E0 = 1049.0–1051.0`) |
| 6.0 | $135^\circ$ | 0.3 | `0.25, 0.375, 0.50` (`1.50..3.00`) | none | **$\ge 3.00$** | **1.00** | Attractive magnetic focusing (`E0 = 740.3–742.6`, all slices `RECONNECT` at $t=22$) |
| 6.0 | $45^\circ$ | 0.6 | none | `0.167, 0.25` (`OBLIQUE_REPULSE`), `0.375` (`INTERMEDIATE_T12`) | repulsive | — | Oblique repulsive (`E0 = 866.1–867.6`, $E_{\gamma,0} = 3.0\text{–}3.9$) |

**Physical scaling finding:** Even with zero initial gauge-patch excess, the reconnection radius at $\theta=90^\circ, v_{\rm nom}=0.6$ (`v_eff≈0.42c`) exceeds the naive single-core radius: **$m_W b_5^{\rm crit}(L=6) \ge 2.00$** and **$m_W b_5^{\rm crit}(L=4, 8) \ge 1.50$** (upper brackets require running `l4_b0.50, l6_b0.{417,50}, l8_b0.{25,375,50}` past $t=20\text{–}26$ and remain open). For slow attractive collisions ($\theta=135^\circ, v_{\rm nom}=0.3$), long-range 3D magnetic dipole focusing captures across the entire circle ($m_W b_5^{\rm crit} \ge 3.0$ at $L=6$, $P_{\rm eff} = 1.00$), while at $L=4, \theta=90^\circ, v_{\rm nom}=0.3$ our slice-verified $t=22$ runs bracket $m_W b_5^{\rm crit} = 1.75 \pm 0.25$ ($b_5/L = 0.50$ deflects without reconnecting at $t=22$).

### 4.4 Orbifold $S^1/\mathbb{Z}_2$ Same-Plane vs. Opposite-Plane Bridge Test

| Run | Plane pair | $\ell$ | $\theta$ | $v_{\rm nom}$ | $E_0$ | $|\Delta E_{\rm rel}|^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | $E_{\gamma,0}^{\max}$ | Verified `w`-map outcome |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `orb_same_l4_th90_v06` | same ($b_5=0$) | 4 | $90^\circ$ | 0.6 | 506.9 | $7.7\times10^{-4}$ | $8.2\times10^{-12}$ | 0.047 | **RECONNECT** (wide ~10-cell gap) |
| `orb_same_l4_th90_v03` | same ($b_5=0$) | 4 | $90^\circ$ | 0.3 | 475.1 | $9.5\times10^{-4}$ | $3.1\times10^{-12}$ | 0.022 | **RECONNECT** |
| `orb_opp_l4_th90_v06` | opposite ($b_5=\ell$) | 4 | $90^\circ$ | 0.6 | 470.0 | $1.8\times10^{-4}$ | $6.5\times10^{-12}$ | 0.050 | **PASSTHROUGH** (zero bridge) |
| `orb_opp_l4_th135_v03` | opposite ($b_5=\ell$) | 4 | $135^\circ$ | 0.3 | 371.5 | $2.5\times10^{-4}$ | $1.0\times10^{-11}$ | 0.006 | **PASSTHROUGH** (zero bridge) |
| `orb_opp_l6_th90_v06` | opposite ($b_5=\ell$) | 6 | $90^\circ$ | 0.6 | 460.0 | $1.6\times10^{-4}$ | $7.3\times10^{-11}$ | 0.017 | **PASSTHROUGH** (zero bridge) |

Even for slow, attractive opposite-plane collisions ($\theta=135^\circ, v_{\rm nom}=0.3, \ell=4$), **no interval-crossing bridge forms** ($P_{\rm opp} = 0$ at $m_W \ell \ge 4$), whereas same-plane collisions reliably reconnect ($P_{\rm same} = 1$). This yields a baseline geometric orbifold effective reconnection probability $P_{\rm eff}^{\rm orb} \approx 0.5$ for equal populations of the two fixed planes $w=0$ and $w=\ell$ (ignoring correlations/clustering).

### 4.5 Control-Subtracted Wave-Zone Radiation Budget (`t = 12.0`)

Subtracting twice the identically boosted single-string control ($\Delta W_k = W_k^{\rm pair} - 2 W_k^{\rm single}$) cleanly removes bowstring/boost emission (validated by the opposite-plane passthrough control `orb_opp`, which gives $\sum \Delta W_k = -0.31$ vs. `+39.80` for `orb_same` and `+90.59` for `s1`):

| Pair run | $\Delta E_0$ | $\Delta W_{a_0}$ | $\Delta W_{{\rm KK},a}$ | $\Delta W_{\gamma_0}$ | $\Delta W_{{\rm KK},\gamma}$ | $\Delta W_{\rm core}$ | Pos. frac $(a_0, {\rm KK}_a, \gamma_0, {\rm KK}_\gamma, {\rm core})$ | Abelian $a_0$ share |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| `s1_l4_th90_v06_b0` | +54.08 | 8.948 | 1.045 | 9.539 | 6.135 | 64.921 | (0.099, 0.012, 0.105, 0.068, 0.717) | 34.9% |
| `orb_same_l4_th90_v06` | +38.77 | 8.020 | 3.153 | 0.003 | 3.758 | 24.862 | (0.202, 0.079, 0.000, 0.094, 0.625) | **53.7%** |
| `orb_opp_l4_th90_v06` (control) | +1.93 | 0.059 | -0.001 | 0.001 | 0.066 | -0.432 | (0.473, 0.000, 0.005, 0.521, 0.000) | — (null control) |

Eliminating the massless 4D dark photon by the $\mathbb{Z}_2$ orbifold projection **roughly doubles** the $k_5=0$ axion zero-mode share (from 9.9% to 20.2% of total $\Delta W_+$, and from 34.9% to 53.7% of Abelian radiative modes). **Important caveat:** `W_kc` includes both emitted massive $W/\rho$ radiation *and* nonlinear kinetic motion of the displaced reconnecting-string outer tails ($|\Phi| > 0.90$), and `t=12` measures a single prompt reconnection transient rather than steady-state loop decay. Thus `f_a0 = 0.202` should be interpreted as a **lower bound on the asymptotic zero-mode axion fraction** of the Abelian+radiation emission, while `0.537` is the Abelian-only fraction (still sharing 46.3% with KK modes at $m_W \ell = 4$; KK share is expected to drop at larger $m_W \ell \in [50,180]$).

### 4.6 4+1D Convergence Suite (`s1, beta=1.0, L=4.0, theta=90, v=0.6, b5=0.0`)

| Run | Grid | $a$ | $\Delta t$ | $E_0$ | $E_0/\ell_{\rm diag}$ | $|\Delta E_{\rm rel}|^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | $t_{\min z}$ | $W_{\rm tot}$ | $W_{a_0}/W_{\rm tot}$ | $W_{\gamma_0}/W_{\rm tot}$ | Verified `w`-map |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `s1_l4_th90_v06_b0` | `40x40x36x8` | 0.500 | 0.100 | 1143.79 | 40.4 | $2.68\times10^{-3}$ | $2.04\times10^{-12}$ | 7.2 | 154.02 | 0.113 | 0.062 | **RECONNECT** |
| `conv_s1_l4_dt01` | `40x40x36x8` | 0.500 | 0.050 | 1143.79 | 40.4 | $4.27\times10^{-4}$ | $2.04\times10^{-12}$ | 7.7 | 155.61 | 0.112 | 0.062 | **RECONNECT** |
| `conv_s1_l4_box52` | `52x52x44x8` | 0.500 | 0.100 | 1567.54 | 42.6 | $2.19\times10^{-3}$ | $2.55\times10^{-9}$ | 7.2 | 212.31 | 0.205 | 0.047 | **RECONNECT** |
| `conv_s1_l4_a033` | `54x54x48x12` | 0.333 | 0.067 | 1053.14 | 41.3 | $1.81\times10^{-3}$ | $4.23\times10^{-8}$ | 10.4 | 153.79 | 0.082 | 0.055 | **RECONNECT** |
| `conv_s1_l4_a025` | `64x64x56x16` | 0.250 | 0.050 | 947.61 | 41.9 | $3.54\times10^{-3}$ | $1.91\times10^{-6}$ | 11.1 | 147.26 | 0.070 | 0.046 | **RECONNECT** |

- **Time-step refinement (`dt: 0.10 -> 0.05`):** Final-step $|\Delta E_{\rm rel}|$ drops $1.64\times 10^{-3} \to 4.18\times 10^{-4}$ (**$3.93\times$**, exact $\mathcal{O}(\Delta t^2)$); `W_tot` shifts 1.0%, `W_a0/W_tot` shifts 0.9%, `W_g0/W_tot` shifts 0.0%, and `xp/yp = (0.14, 0.98)` is identical.
- **Box-size refinement (`40 -> 52`, $20\times 20\times 18 \to 26\times 26\times 22$):** Topology (`RECONNECT`), `t_min_zmid = 7.2`, and `xp/yp = (0.14, 0.98)` are unchanged; $W_{a_0}/W_{\rm tot}$ grows (`0.113 -> 0.205`) as the larger box captures more outgoing axion zero-mode tail.
- **Lattice-spacing refinement (`a: 0.500 -> 0.333 -> 0.250`):** `RECONNECT` topology, $E_0/\ell_{\rm diag}$ (`40.4 -> 41.3 -> 41.9`, **+3.7%** using $N_{xy} a\sqrt{2}$; or `41.48 -> 42.15 -> 42.54`, **+2.6%** using $(N_{xy}-1)a\sqrt{2}$), and $W_{\rm tot}$ (`154.0 -> 153.8 -> 147.3`, **-4.4%**) are converged. Two honest trends are disclosed: (i) `t_min_zmid` shifts later (`7.2 -> 10.4 -> 11.1`) as the physical box shrinks (`20 -> 18 -> 16`, stiffer bowstring), so at $t=12.0$ less radiation has entered the wave zone (`W_a0/W_tot: 0.113 -> 0.082 -> 0.070`); (ii) $\lVert G\rVert_\infty^{\max}$ rises modestly (`2.0e-12 -> 4.2e-8 -> 1.9e-6`), remaining $\ll 10^{-5}$.

**Additional `a = 0.333` cross-checks (vs. `a = 0.500`, redone with excess-free `s1_antipodal_alpha`):**

| Run (`a=0.333`) | Grid | $E_0$ | $|\Delta E_{\rm rel}|^{\max}$ | $\lVert G\rVert_\infty^{\max}$ | $E_{\gamma,0}^{\max}$ | Verified `w`-map vs. `a=0.500` |
|---|---|---:|---:|---:|---:|---|
| `conv_orb_same_l4_a033` | `48x48x44x24` | 396.63 | $4.27\times10^{-4}$ | $3.74\times10^{-8}$ | 0.015 | **RECONNECT** (matches `a=0.50`) |
| `conv_orb_opp_l4_a033` | `48x48x44x24` | 367.97 | $9.99\times10^{-5}$ | $4.81\times10^{-8}$ | 0.009 | **PASSTHROUGH** (matches `a=0.50`) |
| `conv_s1_l6_b0167_a033` | `48x48x44x18` | 780.20 | $4.06\times10^{-4}$ | $1.23\times10^{-8}$ | 10.92 | `PASSTHROUGH_DEFLECTED` at $t=12$ (box 16, slower bowstring) |
| `conv_s1_l6_b025_a033` | `48x48x44x18` | 780.95 | $4.18\times10^{-4}$ | $1.50\times10^{-8}$ | 8.34 | `PASSTHROUGH_DEFLECTED` at $t=12$ (box 16, matching `a=0.50` pre-$t=20$) |

---

## 5. Conditional Propagation into `2606.16445` Eqs. (100), (102)–(109)

Substituting our measured Tier 1 ($B_1(\beta)$, exact Dirac fixed-plane shift $\gamma_E - 2\ln 2 = -0.8091$) and Tier 2 ($P_{\rm eff}^{\rm orb} = 0.5$ for equal fixed-plane populations with $P_{\rm opp}=0$, raw wave-zone $f_{a_0}^{\rm orb} = 0.2015$) into `2606.16445` Eqs. (100), (105)–(109) relative to the AMR benchmark ($\mathcal{S}_a = 13$, $\kappa_a = 70$, $\delta_a = 318$, $f_a = 1.4\times 10^{11}\,\mathrm{GeV}$, $m_a = 5.7\,\mu\mathrm{eV}\,(10^{12}\,\mathrm{GeV}/f_a)$, fiducial $\ln(H_a^{-1}/\ell) = 60.0$):
$$\kappa_a^{\rm orb} = 2 m_W \ell\,B_1(\beta) + \ln\!\left(\frac{H_a^{-1}}{\ell}\right) + (\gamma_E - 2\ln 2), \qquad \frac{\mathcal{S}_a^{\rm orb}}{\mathcal{S}_a^{\rm std}} \equiv \left(\frac{1}{P_{\rm eff}^{\rm orb}}\right)^{k_{\rm VOS}},$$
$$m_{a,0}^{\rm orb} \simeq 0.0407\,\mathrm{meV}\left[\sqrt{\frac{\mathcal{S}_a^{\rm orb}}{\mathcal{S}_a^{\rm std}}}\left(\frac{\kappa_a^{\rm orb}}{70}\right) f_{a_0}\right]^{1/1.17}.$$

| $\beta$ | $B_1(\beta)$ | $m_W \ell$ | $\kappa_{\rm naive}$ | $\kappa_{\rm exact}$ | $k_{\rm VOS}$ | $\mathcal{S}/\mathcal{S}_0$ | $m_{a,0}$ ($f_{a_0}=1$) [meV] | $m_{a,0}$ ($f_{a_0}=0.202$) [meV] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.0 | 1.0000 | 100 | 260.0 | 259.2 | 0.5 | 1.41 | 0.145 | 0.037 |
| 1.0 | 1.2377 | 10 | 84.8 | 83.9 | 0.5 | 1.41 | 0.055 | 0.014 |
| 1.0 | 1.2377 | 50 | 183.8 | 183.0 | 0.5 | 1.41 | 0.107 | 0.027 |
| 1.0 | 1.2377 | 50 | 183.8 | 183.0 | 1.0 | 2.00 | 0.124 | 0.032 |
| 1.0 | 1.2377 | 100 | 307.5 | 306.7 | 0.5 | 1.41 | 0.167 | 0.042 |
| 1.0 | 1.2377 | 100 | 307.5 | 306.7 | 1.0 | 2.00 | 0.194 | 0.049 |
| 1.0 | 1.2377 | 180 | 505.6 | 504.8 | 0.5 | 1.41 | 0.256 | 0.065 |
| 1.0 | 1.2377 | 180 | 505.6 | 504.8 | 1.0 | 2.00 | 0.296 | 0.075 |
| 1.0 | 1.2377 | 1000 | 2535.4 | 2534.6 | 0.5 | 1.41 | 1.015 | 0.258 |
| 2.0 | 1.3510 | 100 | 330.2 | 329.4 | 0.5 | 1.41 | 0.177 | 0.045 |
| 4.0 | 1.4750 | 100 | 355.0 | 354.2 | 0.5 | 1.41 | 0.189 | 0.048 |

### Explicit Scope Limits & Weakest Steps
1. **Extrapolation from $m_W \ell = 4\text{–}8$ to QCD window $50\text{–}180$:** Opposite-plane $P_{\rm opp}=0$ is expected to *strengthen* at larger $m_W \ell$ (exponentially suppressed Yukawa/core overlap and $1/\ell$ dipole falloff), whereas the KK share of Abelian radiation (`46.3%` at $m_W\ell=4$) is expected to decrease as KK modes become heavier relative to the horizon scale.
2. **Assumed VOS scaling $\mathcal{S} \propto P_{\rm eff}^{-k_{\rm VOS}}$ ($k_{\rm VOS} \in [0.5, 1.0]$):** This is an *unproven phenomenological ansatz* — full 4D network evolution at $H^{-1} \gg \ell \gg m_W^{-1}$ (including $\delta_a^{\rm orb}$, loop distribution, and any barrier-trapped $w=2$ bulk-string population below $\Delta\tilde\mu_{\rm bar}(\beta)$) remains **open**.
3. **Wave-zone radiation transient (`W_k` at $t=12$):** Measures a single prompt reconnection with finite frozen walls, not steady-state loop decay; `f_ax = 0.202` is a conservative lower bound (vs. Abelian-only `0.537`) because `W_kc` includes nonlinearly displaced tail motion.
4. **Weakest numerical step:** Late-time $t=12$ truncation leaves `s1_l4_b0.50`, `s1_l6_b0.{417,50}`, and `s1_l8_b0.{25,375,50}` unconfirmed past $t=12$ (after $t=20/26$ runs resolved `l4_b0.375`, `l6_b0.{2083,25,333}`, and `l8_b0.{0625,125,1875}` into `RECONNECT`), so $S^1$ $b_5^{\rm crit}$ values at $v_{\rm nom} = 0.6$ are **strict lower bounds only** (orbifold $P_{\rm eff}^{\rm orb}\approx 0.5$ is unaffected because `orb_opp_l4_th135_v03` was evolved to $t=22$ with `min_zmid=0.855`). Additional limitations: frozen-wall bowstring deceleration (`v_eff < v_nom`), `b2_cyl.py` $\beta=0$ `E_tail` double-count (unaffected for $\beta\ge 0.25$), and the two unconverged $L=40$ 2D PDE rows (excluded from reliance).
5. **No overclaim:** `m_{a,0}^{orb} ~ 0.03–0.30 meV` (`f_{a_0}=1`, or `0.014–0.075 meV` with raw prompt `f_{a_0}=0.202`) is strictly **conditional** on the stated AMR/VOS extrapolation and consistent with `2606.16445` Eq. (109)'s $10^{-4}\text{–}10^{-3}\,\mathrm{eV}$ window.

---

## 6. Reproducible Commands and Citations

```bash
export OMP_NUM_THREADS=2

# Tier 1: static 1D/2D PDEs
python3 b_curve.py
python3 b2_cyl.py
python3 soliton2d.py
python3 soliton2d_polish.py

# Compile 3+1D & 4+1D C+OpenMP simulator (-lm MUST come after the source file)
gcc -O3 -fopenmp wuyang5d.c -o wuyang5d -lm

# Tier 1b: 3+1D dynamical fission3d (20 runs, e.g.:)
./wuyang5d fission3d 1.0 36 12 0.5 0.25 0.5 0.1 300 100 > data/fiss2_b1_l6_w025_vk0.5.csv

# Tier 2: 4+1D reconnection campaigns (including t=20 / t=26 runs) + analysis
bash run_tier2_part1.sh
bash run_tier2_part2.sh
python3 analyze.py
```

### References
1. **Rudin Petrossian-Byrne and Giovanni Villadoro**, *Axiverse Strings Resolved*, [arXiv:2606.15957v1](https://arxiv.org/abs/2606.15957) (14 Jun 2026; published as JHEP 12 (2026) 164) — Eq. (6) tension matching benchmark.
2. **Nathaniel Craig and Amalia Madden**, *High-quality Axion Strings from Monopole Strings*, [arXiv:2606.16445v1](https://arxiv.org/abs/2606.16445) (15 Jun 2026) — Secs. 5.1–5.3, Eqs. (84), (85), (98), (100), (102)–(109).
3. **Joshua N. Benabou, Quentin Bonnefoy, Malte Buschmann, Soubhik Kumar, and Benjamin R. Safdi**, *The Cosmological Dynamics of String Theory Axion Strings*, [arXiv:2312.08425v1](https://arxiv.org/abs/2312.08425) (13 Dec 2023) — reference global-string network scaling context.
4. **Burkhard Kleihaus, Jutta Kunz, and D. H. Tchrakian**, *Interaction Energy of 't Hooft–Polyakov Monopoles*, *Mod. Phys. Lett. A* **13** (1998) 2523–2530, [arXiv:hep-th/9804192](https://arxiv.org/abs/hep-th/9804192) — earlier numerical charge-1, charge-2, and charge-3 non-BPS monopole energies on $\mathbb{R}^3$ and like-charge repulsion for $\beta > 0$.

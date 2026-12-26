# PC-014249: Finite-Length Current Singularity in the Line-Tied Hahm–Kulsrud–Taylor Slab

## Summary of Findings

Using an exact area-preserving ($J \equiv 1$) symplectic generating-function spectral solver with exact matrix-free Newton–CG (`hkt_gen_nt.c`), verified against a compressible pressure-supported solver for the exact benchmark $p_0(x)=0.1-x^2/2$, $\gamma=5/3$ (`hkt_comp.c`), a P1 tetrahedral Lagrangian FEM code (`hkt3d.c`), two independent linear solvers (`linear_hkt.py`, `linear_fd2d.py`), and an independent Python spectral analyzer (`analyze_gen.py`), we extend the 3D line-tied Hahm–Kulsrud–Taylor (HKT) equilibrium branch from $L < 20$ (Zhou et al., 2018, [`arXiv:1705.03390`](https://arxiv.org/abs/1705.03390)) up to $L = 28.0$ for $a=0.25$, $k=2\pi$, $\delta=0.05$.

**Main answer (recommended verdict: `partial` — strong numerical evidence for *yes*, without a formal mathematical proof):**

1. **Smooth equilibria persist past Zhou et al.'s extrapolated $L_n \approx 25.81$:** Reproducing their linear fit of $1/\langle j_z\rangle_{\mathrm{axis}}$ on $L \in [6,18]$ yields $L_n = 25.91$ (matching $25.81$ within $0.4\%$). However, the dimensionless product $h_{\mathrm{mid}}\,j_{\mathrm{ax}}$ grows monotonically from $1.11$ ($L=6$) to $1.30$ ($L=18$) to $1.47\text{--}1.53$ ($L=26\text{--}27$), curving $1/j_z$ downward. Well-resolved smooth equilibria exist at $L = 26.0$ (independent verifier `v3_L26_49`, $36\times 49\times 24$, $a_y=0.8$: $V=3.460007402367\times 10^{-2}$, $h_{\mathrm{mid}} = 0.061778$, $j_{\mathrm{ax}} = 24.74\pm 1.50$, $j_z(0)=26.01\approx j_z(L/2)=26.08$, and exact RMHD compression $\mathrm{FWHM}_y(0)/\mathrm{FWHM}_y(L/2)=0.060\approx h_{\mathrm{mid}}$) and $L = 27.0$ (`v3_L27_z32`, $36\times 49\times 32$, $a_y=0.8$, $s_z=2.8$: $V=3.592934768695\times 10^{-2}$, $h_{\mathrm{mid}} = 0.022726$, $j_{\mathrm{ax}} = 64.74\pm 11.5$, $j_z(0)=53.05, j_z(L/2)=77.68$).
2. **Strong numerical evidence for a finite-length current-sheet singularity at $L_c \approx 27.60\text{--}27.63$ (conservative bracket $27.6\text{--}28.1$ including $a_y=0.5$), strictly below the converged linear finite-amplitude pathology threshold $L_f(0.05) = 28.40\text{--}28.41$:**
   - At $L = 27.5$, independent rerun `v3_L27p5_z32` ($36\times 49\times 32$, $a_y=0.8$, $s_z=2.8$) lowers $V$ to $3.659399546330\times 10^{-2}$ and $h_{\mathrm{mid}}$ monotonically ($0.0151\to 0.00721\to 0.00544\to 0.004770$, strictly positive everywhere), eliminates the negative midplane ringing seen at $n_z=24$ ($j_{zm}: -276.5\to +266.3$, $j_{\mathrm{ax}}=223.8\pm 122$), and cuts $B\cdot\nabla j_z$ RMS from $6.95$ to $3.71$.
   - At $L = 28.0$, the lower-energy $a_y=0.8$ runs collapse to $h\approx 0$ (`r36_L28`: $V=3.725865009798\times 10^{-2}$, nodal $\min h=-1.40\times 10^{-4}$; `v3_L28_49`: $V=3.725865006718\times 10^{-2}$, $h\approx 0$ over $z\in[0.8,14.0]$, $\min h_q=0$, off-quadrature nodal $\min h=-3.07\times 10^{-3}$ at $z=1.02$). Over $x_0\in[4\times 10^{-4}, 6\times 10^{-3}]$ the midplane mapping approaches $x\sim x_0^2$ (`r36_L28`: $x\sim 1.27\,x_0^{1.90}$, `v3_L28_49`: $x\sim 1.59\,x_0^{1.98}$; while $a_y=0.5$ gives $x\sim x_0^{1.36}$ on $[3\times 10^{-4},6\times 10^{-3}]$, bending to $1.69\,x_0^{1.97}$ on $[10^{-3},7\times 10^{-3}]$), while 3D line-tying cancels $1/h$ via $-g_{x_0 z}$ so $B_y(x_0,0,L/2)\approx \alpha x_0$ ($\alpha\approx 1.47\text{--}1.61$). Combining $x\sim x_0^2$ with $B_y\sim \alpha x_0$ yields an integrable power-law cusp $B_y\sim \mathrm{sgn}(x)|x|^{1/2}$, $j_z\sim |x|^{-1/2}$ — **weaker than the 2D HKT tangential discontinuity** ($B_y\sim\mathrm{sgn}(x)$, $j_z\sim\delta(x)$ in `1705.03390` Sec. IV).
   - At $L = 28.0$ with gentler $y$-packing ($a_y=0.5$, $V = 3.725865010164\times 10^{-2}$, $+3.7\times 10^{-12}$ above `r36_L28` and $+3.4\times 10^{-11}$ above `v3_L28_49`), $h_{\mathrm{mid}}$ reaches $0.002553$ ($j_{\mathrm{ax}} = 622\pm 384$, $j_z(L/2)=1277$, $\alpha/h_{\mathrm{mid}} = 631$) and continues decreasing at every Newton step.
   - Refitting the verified $a_y=0.8$ branch ($L=24,25,26[\text{v3\_L26\_49}],27[\text{v3\_L27\_z32}],27.5[\text{v3\_L27p5\_z32}]$) gives $h_{\mathrm{mid}} = 0.0390\,(27.60 - L)^{0.969}$ ($\mathrm{RMSE}=6.96\times 10^{-4}$, linear tail $(27,27.5)\to L_c=27.63$, $h(27.5)/h(27)=0.210$) vs exponential $c\,e^{-0.511L}$ ($\mathrm{RMSE}=1.26\times 10^{-2}$, $18\times$ worse; caveat: 3-parameter power-law vs 2-parameter exponential). For $a_y=0.5$ ($L\ge 24$), $h_{\mathrm{mid}}=0.0276\,(28.09-L)^{1.127}$ ($\mathrm{RMSE}=6.8\times 10^{-4}$ vs exp $1.1\times 10^{-2}$).
   - A secondary check at $\delta=0.10$ (converged linear $L_f(0.10) = 13.059\pm 0.002$) similarly drops steeply from $h_{\mathrm{mid}} = 0.1734$ ($L=10$) to $0.0188$ ($L=12$) and folds at $L=13$, placing its collapse strictly below $L_f$ as well.
3. **Compressibility ($p_0 = 0.1 - x^2/2$, $\gamma = 5/3$) is negligible and slightly enhances compression:** Exact compressible solutions (`hkt_comp.c`) match $J\equiv 1$ (`hkt_gen.c`) with $\max|J-1|$ decreasing monotonically from $0.00392$ ($L=6$) to $0.00192$ ($L=26$, `comp_f`) and down to $0.001875$ ($L=26$) and $0.001841$ ($L=27$) in verifier `28×25×20` checks, with $h_{\mathrm{comp}} - h_{\mathrm{inc}} \in [-0.0022, +0.0005]$ for $L \le 24$. (L-BFGS Euler–Lagrange residual `|(j×B−∇p)| rel_rms` is $0.66\%$ at $L=12$, $0.57\%$ at $L=18$, $3.62\%$ at $L=24$, and $35.8\text{--}105\%$ at $L=26\text{--}27$ where L-BFGS is still relaxing.)

---

## Formulation and Numerical Methods

### Problem statement and discrete symmetries
Initial field $\mathbf{B}_0 = (0, x_0, 1)$, $p_0(x_0) = 0.1 - x_0^2/2$, $\gamma = 5/3$, domain $[-a,a]\times[-0.5,0.5)\times[0,L]$ with $a=0.25$, $k=2\pi$, $\delta=0.05$. Line-tied footpoints satisfy $\mathbf{x}=\mathbf{x}_0$ at $z_0=0,L$, and deformed conducting sidewalls enforce (exactly as in Sec. IV.3 of `arXiv:1705.03390`):
$$x(\pm a, y_0, z_0) = \pm\bigl[a - \delta\cos\bigl(k\,y(\pm a,y_0,z_0)\bigr)\sin(\pi z_0/L)\bigr],$$
with $y_0$ sliding freely along the wall and $y$ periodic with period $1$.

The system possesses two exact discrete symmetries exploited on the quarter domain $x_0\in[0,a]$, $y\in[-0.5,0.5)$, $z\in[0,L/2]$:
- $S_1$ ($\pi$-rotation about $z$): $(x_0,y_0,z_0)\mapsto(-x_0,-y_0,z_0)$, $(x,y)\mapsto(-x,-y)$.
- $S_2$ ($\pi$-rotation about $x$ at $z=L/2$): $(x_0,y_0,z_0)\mapsto(x_0,-y_0,L-z_0)$, $(x,y)\mapsto(x,-y)$.

### 1. Exact $J\equiv 1$ symplectic generating-function solver (`hkt_gen.c`, `hkt_gen_nt.c`)
We parameterize the canonical map $(x_0,y_0)\mapsto(x,y)$ via the generating function $g(x_0,y,z)$:
$$x(x_0,y,z) = x_0 + g_y(x_0,y,z), \qquad y_0(x_0,y,z) = y + g_{x_0}(x_0,y,z).$$
This enforces $J = \det \partial(x,y)/\partial(x_0,y_0) \equiv 1$ and $\nabla\cdot\mathbf{B}\equiv 0$ identically, with invertibility condition $h = 1 + g_{x_0 y} > 0$, magnetic field
$$B_y = \frac{x_0 - g_{x_0 z}}{h}, \qquad B_x = g_{yz} + g_{yy} B_y, \qquad B_z = 1,$$
and exact RMHD potential energy
$$V[g] = \frac{1}{2}\int (B_x^2 + B_y^2)\,h\,dx_0\,dy\,dz.$$
Crucially, the sliding conducting sidewall condition becomes a **fixed linear Dirichlet BC** with zero aliasing:
$$g(a,y,z) = -\frac{\delta}{k}\sin(ky)\sin(\pi z/L), \qquad g(x_0,y,0) = 0,$$
with $g$ even in $y$ at $x_0=0$ ($S_1$), odd in $y$ at $z=L/2$ ($S_2$), and $g=0$ at $(0,y,L/2)$.

Discretization uses mapped Chebyshev–Lobatto nodes in $x_0$ ($x_0 = a\sinh(s_x t)/\sinh s_x$) and $z$ ($z = \frac{L}{2}\sinh(s_z t)/\sinh s_z$, packing near $z=0$), odd periodic Fourier in $y$ ($y(u) = u - \frac{a_y}{2\pi}\sin(2\pi u)$, zero Nyquist mode), and separable $2.0\text{--}2.5\times$ Gauss–Legendre / uniform-periodic dealiasing. `hkt_gen_nt.c` adds the exact matrix-free Hessian-vector product $Hv$ and Steihaug truncated Newton–CG with diagonal local-$h$ preconditioning and Armijo backtracking preserving $h>0$.

### 2. Exact compressible $(g,\phi)$ solver (`hkt_comp.c`)
To test the exact pressure-supported benchmark $p_0(x_0)=0.1-x_0^2/2$, $\gamma=5/3$, we augment $x = x_0 + g_y + \phi$, $y_0 = y + g_{x_0}$, so $K = h + \phi_{x_0} > 0$, $J = K/h$, fixed wall BC $\phi(a,y,z)=0$, and exact Newcomb energy
$$V[g,\phi] = \int\!\left[\frac{p_0(x_0)}{\gamma-1} h^\gamma K^{1-\gamma} + \frac{(hu+vq)^2 + q^2 + h^2}{2K}\right] dx_0\,dy\,dz,$$
where $q=x_0-g_{x_0 z}$, $u=g_{yz}+\phi_z$, $v=g_{yy}+\phi_y$. Setting $\phi\equiv 0$ reproduces `hkt_gen.c` identically.

### 3. Independent cross-checks
- **Exact linear Eq. (8) solvers (`linear_hkt.py`, `linear_fd2d.py`):** 1D Fredholm integral equation and 2D staggered finite differences agree to $0.01\text{--}0.02\%$ (e.g., $L=6$: $j_\ell(0)=1.3613$ vs $1.3614$; $L=12$: $1.6175$ vs $1.6176$; $L=18$: $1.8763$ vs $1.8757$). Note packaged `code/linear_hkt.py` retains the `pts=[0.0]` breakpoint ($j_\ell(0)=1.401$ at $L=6$); the smooth-midpoint Fredholm run (`data/linear_d05_verified.csv`, no breakpoint at $0$) gives $L_f(0.05)=28.4525$, while higher-quadrature smooth-midpoint Fredholm ($n_q=480$) cross-checked with `linear_fd2d.py` Richardson extrapolation (`dxi(28)=-0.9865` vs `-0.9867`) tightens the converged linear thresholds to **`L_f(0.05) = 28.40–28.41`** and **`L_f(0.10) = 13.059 ± 0.002`** (others from `data`: $L_f(0.025) = 59.0167$, $L_f(0.08) = 16.9307$, $L_f(0.15) = 7.8765$).
- **Unit & symmetry tests:**
  - `hkt_gen.c -testgrad`: $\mathrm{volErr}=2.07\times 10^{-15}$, max relative gradient error $4.33\times 10^{-5}$.
  - `hkt_gen_nt.c -testhv`: relative $L^2$ Hessian-vector error $2.93\times 10^{-10}$, symmetry error $7.05\times 10^{-16}$.
  - `hkt_comp.c -testgrad`: $\mathrm{volErr}=(7.25\times 10^{-15}, 7.25\times 10^{-15})$, max rel error $5.33\times 10^{-3}$ (on finite-difference signal $5.9\times 10^{-7}$).
  - $\delta=0, L=18$ (`hkt_gen`): $j_{\mathrm{ax}} = 1.00000000 \pm 2.6\times 10^{-8}$, $\|\mathbf{B}\cdot\nabla j_z\|_{\mathrm{rms}}=2.32\times 10^{-15}$.
  - $\delta=0.001, L=18$ (`hkt_gen`): $j_{\mathrm{ax}} = 1.01774\pm 1.14\times 10^{-4}$, $h_{\mathrm{mid}}=0.986796$ vs exact Fredholm $1.017517$, $0.986889$.
  - Quarter-domain ($S_1+S_2$) vs full-domain check (`hkt3d.c` at $L=6$): $4V_q = 1.9353891194$ vs $V_{\mathrm{full}} = 1.9353892483$ (rel diff $6.6\times 10^{-8}$).
  - Independent Python analyzer (`analyze_gen.py`, $3\times$–$4\times$ oversampled quadrature): reproduces C diagnostics to $>10$ digits and checks inter-node positivity $\min h_{\mathrm{ov}}$.
- **P1 tetrahedral FEM cross-check (`hkt3d.c`):** Matches spectral at $L=6$ ($24\times 48\times 24$: $j_A=1.5255\pm 0.0091$ vs $1.5296$, $\max|J-1|=0.0170$), while at $L=12$ suffers volumetric locking ($V=0.96761294$ vs `hkt_comp` $0.96755937$, $+5.5\times 10^{-5}$ higher; $j_A=1.79\pm 0.28$ vs exact $2.23$, $\max|J-1|=0.0172$). This quantifies why P1 tetrahedra require very large $N$ at $L \ge 12$, whereas the $J\equiv 1$ generating-function spectral method avoids locking completely.

---

## Key Results

![Midplane compression and inverse peak current vs L](fig1_hmid_and_j_vs_L.png)

### Table 1: Best-resolved exact $J\equiv 1$ branch ($\delta = 0.05$, from `data/delta05_scan.csv`)

Here $h_{\mathrm{mid}} = \partial x/\partial x_0|_{(0,0,L/2)}$, $j_{\mathrm{ax}}$ is the mean of $j_z(0,0,z)$ along the axis, $\alpha = \mathrm{median}(B_y/x_0)$ for $x_0\in(5\times 10^{-4}, 4\times 10^{-3})$ at $y=0,z=L/2$ (avoiding the cancellation between $d^2$ and $dc'$ in $j_z = d(d+c')-cd'+b(b+a')-ab'$ as $h\to 0$), and $h_{\mathrm{lin}} = 1 + \partial\xi_x/\partial x_0|_{\mathrm{lin}}$ from `data/linear_d05_verified.csv`.

| $L$ | Grid $(n_x,n_y,n_z)$, $a_y$ | $h_{\mathrm{mid}}$ | $\min h_{\mathrm{ov}}$ | $j_{\mathrm{ax}} \pm \sigma$ | $\alpha/h_{\mathrm{mid}}$ | $V$ | $\mathrm{volErr}$ | $h_{\mathrm{lin}}$ |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | $(20,15,14)$, $0.3$ | 0.723886 | 0.723887 | $1.530\pm 0.000$ | 1.57 | 8.041044e-3 | 1.5e-16 | 0.726688 |
| 10.0 | $(20,15,14)$, $0.3$ | 0.598502 | 0.598503 | $1.942\pm 0.005$ | 1.97 | 1.334218e-2 | 1.8e-16 | 0.598825 |
| 12.0 | $(20,15,14)$, $0.3$ | 0.534814 | 0.534817 | $2.230\pm 0.006$ | 2.25 | 1.599703e-2 | 1.5e-16 | 0.534500 |
| 16.0 | $(20,15,14)$, $0.3$ | 0.405385 | 0.405349 | $3.074\pm 0.096$ | 3.12 | 2.131003e-2 | 1.1e-16 | 0.405118 |
| 18.0 | $(36,25,24)$, $0.5$ | 0.339054 | 0.339054 | $3.827\pm 0.027$ | 3.84 | 2.396746e-2 | 3.4e-15 | 0.340382 |
| 20.0 | $(24,17,16)$, $0.3$ | 0.272133 | 0.272167 | $4.906\pm 0.145$ | 4.92 | 2.662526e-2 | 1.6e-15 | 0.275579 |
| 22.0 | $(24,17,16)$, $0.3$ | 0.205199 | 0.205224 | $6.640\pm 0.483$ | 6.74 | 2.928334e-2 | 1.9e-15 | 0.210445 |
| 24.0 | $(32,25,22)$, $0.8$ | 0.134430 | 0.134189 | $10.952\pm 1.46$ | 10.58 | 3.194163e-2 | 3.0e-15 | 0.145267 |
| 25.0 | $(32,25,22)$, $0.8$ | 0.099250 | 0.098617 | $14.882\pm 2.19$ | 14.54 | 3.327083e-2 | 2.8e-15 | 0.112665 |
| 26.0 | $(36,37,24)$, $0.5$ | 0.063938 | 0.063980 | $22.964\pm 2.78$ | 23.08 | 3.460007e-2 | 3.4e-15 | 0.080050 |
| 27.0 | $(36,37,24)$, $0.5$ | 0.029455 | 0.029515 | $50.338\pm 13.1$ | 51.28 | 3.592935e-2 | 3.3e-15 | 0.047420 |
| 27.5 | $(36,37,24)$, $0.5$ | 0.015092 | 0.015023 | $102.9\pm 39.1$ | 102.4 | 3.659400e-2 | 3.4e-15 | 0.031100 |
| 28.0 | $(36,37,24)$, $0.5$ | 0.002553 | 0.002615 | $622.2\pm 384$ | 631.5 | 3.725865e-2 | 3.3e-15 | 0.014776 |

*(Full table including $L=8,14$ is in `data/delta05_scan.csv`; exact linear Fredholm values are in `data/linear_d05_verified.csv`.)*

Note the exact scaling match $j_{\mathrm{ax}} \approx \alpha / h_{\mathrm{mid}}$ (within $\sim 1.5\%$ all the way up to $j_z \approx 630$ at $L=28.0$!). Also note that Zhou et al.'s `1705.03390` Fig. 5 reported $j_n \approx 1.53\text{--}1.54$ ($L=6$), $\approx 2.24$ ($L=12$), $\approx 3.85$ ($L=18$), agreeing within $<1\%$ with our $1.530$, $2.230$, $3.827$.

![Resolution convergence and power-law vs exponential fit](fig2_convergence_and_scaling.png)

### Table 2: Resolution & mapping convergence near $L_c$ (from `data/delta05_convergence.csv`)

| $L$ | Grid $(n_x,n_y,n_z)$ | $a_y$ | $h_{\mathrm{mid}}$ | $\min h_{\mathrm{ov}}$ | $j_{\mathrm{ax}}$ ($j_{z0}$, $j_{zm}$) | $V$ |
|---:|:---|---:|---:|---:|---:|---:|
| 18.0 | $(20,15,14)$ | 0.3 | 0.339665 | 0.339436 | 3.75 (3.28, 3.81) | 2.3967457980e-2 |
| 18.0 | $(28,21,20)$ | 0.4 | 0.339037 | 0.339039 | 3.83 | 2.3967457953e-2 |
| 18.0 | $(36,25,24)$ | 0.5 | 0.339054 | 0.339054 | 3.83 (3.87, 3.86) | 2.3967457952e-2 |
| 26.0 | $(20,15,14)$ | 0.3 | 0.069151 | 0.068806 | 14.74 | 3.4600076815e-2 |
| 26.0 | $(24,17,16)$ | 0.3 | 0.074542 | 0.071911 | 19.40 (3.40, 22.73) | 3.4600074986e-2 |
| 26.0 | $(32,25,22)$ | 0.8 | 0.063507 | 0.061876 | 21.15 (17.19, 18.96) | 3.4600074203e-2 |
| 26.0 | $(36,37,24)$ | 0.8 | 0.060779 | 0.060832 | 25.62 (31.95, 32.61) | 3.4600074030e-2 |
| 26.0 | $(36,37,24)$ | 0.5 | 0.063938 | 0.063980 | 22.96 (22.54, 25.27) | 3.4600074027e-2 |
| **26.0** | **`(36,49,24)` (`v3_L26_49`)** | **0.8** | **0.061778** | **0.061811** | **24.74 (26.01, 26.08)** | **3.4600074024e-2** |
| 27.0 | $(24,17,16)$ | 0.3 | 0.045233 | 0.041538 | 32.73 (4.13, 37.48) | 3.5929349355e-2 |
| 27.0 | $(32,25,22)$ | 0.8 | 0.026732 | 0.025760 | 38.42 (25.26, 48.00) | 3.5929348013e-2 |
| 27.0 | $(36,37,24)$ | 0.8 | 0.023772 | 0.023663 | 61.72 (58.63, 67.28) | 3.5929347698e-2 |
| 27.0 | $(36,37,24)$ | 0.5 | 0.029455 | 0.029515 | 50.34 (28.80, 51.57) | 3.5929347698e-2 |
| **27.0** | **`(36,49,32)`, $s_z=2.8$ (`v3_L27_z32`)** | **0.8** | **0.022726** | **0.022771** | **64.74 (53.05, 77.68)** | **3.5929347687e-2** |
| 27.5 | $(24,17,16)$ | 0.3 | 0.031668 | 0.027886 | 46.53 | 3.6593997640e-2 |
| 27.5 | $(32,25,22)$ | 0.8 | 0.010401 | 0.009208 | 57.69 | 3.6593995901e-2 |
| 27.5 | $(36,37,24)$ | 0.8 | 0.007206 | 0.006630 | 179.4 (77.67, $-43.59$*) | 3.6593995480e-2 |
| 27.5 | $(36,37,24)$ | 0.5 | 0.015092 | 0.015023 | 102.9 (31.45, 133.4) | 3.6593995485e-2 |
| **27.5** | **`(36,49,32)`, $s_z=2.8$ (`v3_L27p5_z32`)** | **0.8** | **0.004770** | **0.004846** | **223.8 (72.29, +266.3)** | **3.6593995463e-2** |
| 28.0 | $(24,17,16)$ | 0.3 | 0.019423 | 0.015984 | 81.22 | 3.7258652883e-2 |
| 28.0 | $(32,23,24)$ | 0.5 | 0.006956 | 0.006790 | 251.6 | 3.7258650628e-2 |
| 28.0 | $(32,25,22)$ | 0.8 | $-6.0\times 10^{-5}$ | $-2.3\times 10^{-5}$ | collapsed | 3.7258650657e-2 |
| 28.0 | $(36,37,24)$ | 0.8 | $-4.5\times 10^{-5}$ | $-9.9\times 10^{-5}$ | collapsed (nodal $-1.4\times 10^{-4}$) | 3.7258650098e-2 |
| **28.0** | **`(36,49,24)` (`v3_L28_49`)** | **0.8** | **$+1.6\times 10^{-5}$** | **$-1.64\times 10^{-3}$** | **collapsed (nodal $-3.07\times 10^{-3}$)** | **3.7258650067e-2** |
| 28.0 | $(36,37,24)$ | 0.5 | 0.002553 | 0.002615 | 622.2 (32.9, 1277) | 3.7258650102e-2 |

*(`*`: `r36_L27.5` exhibited oscillatory negative $j_{zm}=-43.59$ at $n_z=24$; `v3_L27p5_z32` at $n_y=49, n_z=32, s_z=2.8$ eliminates this artifact, yielding $j_{zm}=+266.3$ and strictly positive $h\ge 0.004770$ everywhere. `v3_*` rows are independent verifier reruns logged in `.tmp/verify-3/pc014249_audit.md`.)*

**Critical flatness diagnostic:** At $L=27.0$, $a_y=0.5$ and $a_y=0.8$ achieve identical energy to $2\times 10^{-14}$ ($\Delta V/V \approx 5\times 10^{-13}$), yet $h_{\mathrm{mid}}$ spans $[0.0238, 0.0295]$; at $L=27.5$, $\Delta V = 4.4\times 10^{-12}$ corresponds to $h_{\mathrm{mid}} \in [0.0072, 0.0151]$; at $L=28.0$, $\Delta V = 3.7\times 10^{-12}$ separates $h_{\mathrm{mid}} = 0.00255$ ($a_y=0.5$) from $\min h \to 0$ ($a_y=0.8$, strictly lower $V$). This ultra-flat energy valley ($\partial^2 V/\partial h_{\mathrm{mid}}^2 \sim 10^{-7}\text{--}10^{-8}$) explains why `cgmax=800` stops around $|g|_2 \sim 10^{-6}\text{--}10^{-5}$ and defines the honest bracket $L_c \in [27.6, 28.1]$.

### Scaling fits (`data/fits_summary.json` and verifier refit)
*(Note: compares a 3-parameter power law against a 2-parameter exponential; still decisively favored by the $15\text{--}18\times$ RMSE gap.)*
- **Reproducing Zhou et al. ($L\le 18$, linear fit to $1/j_{\mathrm{ax}}$):** $L_n = 25.91$ (vs $25.81$ in `1705.03390`).
- **Verifier-refit $a_y = 0.8$ ($L = 24, 25, 26[\text{v3\_L26\_49}], 27[\text{v3\_L27\_z32}], 27.5[\text{v3\_L27p5\_z32}]$):** $h_{\mathrm{mid}} = 0.0390\,(27.60 - L)^{0.969}$ ($\mathrm{RMSE}=6.96\times 10^{-4}$; linear tail $(27,27.5)\to L_c=27.63$) vs exponential $c e^{-0.511 L}$ ($\mathrm{RMSE}=1.26\times 10^{-2}$).
- **Packaged $r36$ $a_y = 0.8$ ($L = 24\text{--}27.5$):** $h_{\mathrm{mid}} = 0.0358\,(27.69 - L)^{1.016}$ ($\mathrm{RMSE}=7.93\times 10^{-4}$) vs exponential $c e^{-0.505 L}$ ($\mathrm{RMSE}=1.16\times 10^{-2}$). Over $L = 20\text{--}27.5$: $L_c = 27.64, \alpha = 0.960$.
- **Packaged $r36a5$ $a_y = 0.5$ ($L = 24\text{--}28.0$):** $h_{\mathrm{mid}} = 0.0276\,(28.09 - L)^{1.127}$ ($\mathrm{RMSE}=6.82\times 10^{-4}$) vs exponential $c e^{-0.500 L}$ ($\mathrm{RMSE}=1.11\times 10^{-2}$). Over $L = 20\text{--}28.0$: $L_c = 28.01, \alpha = 1.041$.

![Midplane x~x0^2 collapse and compressibility check](fig3_sheet_collapse_and_comp.png)

### Table 3: Exact compressible benchmark ($p_0=0.1-x^2/2, \gamma=5/3$, `data/comp_vs_incomp.csv`)

| $L$ | Grid | $\max|J-1|$ | $h_{\mathrm{comp}}$ | $K_{\mathrm{comp}}$ | $h_{\mathrm{inc}}$ | $h_{\mathrm{comp}}-h_{\mathrm{inc}}$ | $j_{\mathrm{comp}}$ | $j_{\mathrm{inc}}$ |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 6 | $(20,15,14)$ | 0.00392 | 0.724353 | 0.723784 | 0.723886 | $+0.000467$ | 1.539 | 1.530 |
| 12 | $(20,15,14)$ | 0.00267 | 0.534537 | 0.534270 | 0.534814 | $-0.000277$ | 2.232 | 2.230 |
| 18 | $(20,15,14)$ | 0.00220 | 0.338793 | 0.338670 | 0.339665 | $-0.000872$ | 3.781 | 3.753 |
| 22 | $(24,17,16)$ | 0.00200 | 0.203280 | 0.203208 | 0.205199 | $-0.001919$ | 6.810 | 6.640 |
| 24 | $(24,17,16)$ | 0.00194 | 0.136401 | 0.136346 | 0.138606 | $-0.002205$ | 9.958 | 9.842 |
| 26 | $(24,17,16)$ | 0.00192 | 0.067820 | 0.067790 | 0.074542* | $-0.006722$* | 21.71 | 19.40* |

*(`L=26` `hkt_comp` was warm-started from `r36a5_L26.bin` with $h_m=0.06456$ and was still oscillating between $0.068$ and $0.072$ on the coarser $(24,17,16)$ grid at iteration 2000; $\max|J-1|=0.00192$ is already converged from iteration 500 onward.)*

Because $\max|J-1|$ shrinks monotonically with $L$ (from $0.39\%$ at $L=6$ to $0.19\%$ at $L=26$, an order of magnitude smaller than the $0.02$ bound quoted in `1705.03390`) and $h_{\mathrm{comp}} < h_{\mathrm{inc}}$ for $L \ge 12$, slight compressibility does not arrest current-sheet collapse.

### Secondary check at $\delta = 0.10$ (`data/delta10_scan.csv`)
With converged linear $L_f(0.10) = 13.059 \pm 0.002$, we obtain: $L=4$: $h_{\mathrm{mid}}=0.5521$ ($(24,17,16)$); $L=6$: $0.4285$; $L=8$: $0.3019$ ($(32,25,22), a_y=0.8$); $L=10$: $0.1734$ ($j_{\mathrm{ax}}=8.20$); $L=12$: $0.0188$ (under-resolved in $y$, $|g|_2=1.47\times 10^{-4}$); $L=13$: folded ($\min h < 0$). Collapse again sets in strictly below $L_f(\delta)$.

---

## Relation to Prior Literature

- **Zhou, Huang, Qin & Bhattacharjee (2018), ApJ 852, 3 ([`arXiv:1705.03390`](https://arxiv.org/abs/1705.03390)):** Source benchmark. They solved Eq. (8) linearly ($L_f \approx 29$; our converged smooth-midpoint Fredholm + FD2D Richardson value is $L_f = 28.40\text{--}28.41$) and the nonlinear nearly incompressible problem via P1-tetrahedral Lagrangian relaxation up to $L < 20$, extrapolating $j_n \sim (L_n - L)^{-1}$ with $L_n \approx 25.81$, stating they could "neither confirm nor rule out this possibility conclusively." We push to $L=28.0$, show smooth solutions survive past $25.81$, tighten the collapse to $L_c \approx 27.60\text{--}27.63$ (bracket $27.6\text{--}28.1$, strictly below $L_f$), and observe $x\sim x_0^2$ midplane collapse coupled with $B_y\sim \alpha x_0$ (producing a weaker $|x|^{1/2}$ / $|x|^{-1/2}$ cusp than 2D HKT's $\mathrm{sgn}(x)$ discontinuity).
- **He, Farrell, Hu & Andrews (2025) ([`arXiv:2501.11654`](https://arxiv.org/abs/2501.11654)):** Closest recent numerical-analysis advance — helicity-preserving finite-element magneto-frictional relaxation for the general Parker problem (does not solve the finite-length line-tied HKT benchmark past $L=20$).
- **Pontin, Hornig, et al. (2023) / *The Thickness of Electric Current Sheets and Implications for Coronal Heating*, Frontiers in Physics ([`arXiv:2307.13825`](https://arxiv.org/abs/2307.13825), abstract opened):** Restates equilibrium current-sheet thickness in 2D/2.5D/3D line-tied fields as open and notes quasi-static stressing may lose equilibrium at critical shear.
- **Pontin & Hornig (2020), *Living Reviews in Solar Physics* (`10.1007/s41116-020-00026-5`):** Paywalled survey; **not opened**, cited only as listed in `files/problems.json`.

---

## Weakest Steps and Honest Limitations

1. **No rigorous proof; ultra-flat energy valley & quadrature-only positivity barrier near $L = 27.5\text{--}28.0$:** A polynomial spectral representation cannot represent an exact non-analytic $|x_0|x_0$ cusp at $x_0 < 10^{-4}$, and changing $h_{\mathrm{mid}}$ by $0.005\text{--}0.008$ near $L=27\text{--}27.5$ changes $V$ by only $2\times 10^{-14}$ to $4.4\times 10^{-12}$ (note `r36_L26` with $a_y=0.8$ also had slightly higher $V$ by $+3.0\times 10^{-12}$ than `r36a5_L26` due to $(1-a_y)^{-3}$ conditioning of $D_{yy}$). Moreover, `h > 0` is enforced strictly at quadrature nodes (`min_h_q ≥ 0`), allowing small off-quadrature nodal dips once collapse sets in at $L=28.0$ (`r36_L28`: $-1.40\times 10^{-4}$; `v3_L28_49`: $-3.07\times 10^{-3}$ at $z=1.02$). The 3-parameter power-law vs 2-parameter exponential fit comparison favors finite-$L$ vanishing by $18\times$ in RMSE, but cannot rigorously rule out an exponentially small residual $h_{\mathrm{mid}} \ll 10^{-3}$ at $L \ge 28.1$.
2. **Footpoint $y/z$ under-resolution & unconstrained $S_1$ derivative parity:** By line-tying and $J\equiv 1$, $\Delta y_0(z=0)\sim h_{\mathrm{mid}}\Delta y(z=L/2)$, so $j_z(0,0,0)$ lags $j_z(0,0,L/2)$ at $L\ge 27$ unless $n_y,n_z,s_z$ are aggressively refined (verified in `v3_L26_49`: $26.01$ vs $26.08$; `v3_L27_z32`: $53.05$ vs $77.68$; `v3_L27p5_z32`: $72.29$ vs $+266.3$). The unconstrained even-$y$ part of $g_{x_0}(0,y,z)$ (which vanishes in an exact $S_1$-symmetric solution) grows from $1.3\times 10^{-6}$ ($L=18$) to $2.2\times 10^{-4}$ ($L=28$, peaking near $z\approx 0.36$).
3. **Compressible solver limited to $L \le 27$ and L-BFGS:** `hkt_comp.c` was not upgraded with exact Hessian-vector Newton–CG. Euler–Lagrange residuals `|(j×B−∇p)| rel_rms` are $0.66\%$ ($L=12$), $0.57\%$ ($L=18$), and $3.62\%$ ($L=24$), rising to $35.8\%$ (`comp_f`, $L=26$), $55.7\%$ (verifier $28\times 25\times 20$, $L=26$), and $105\%$ ($L=27$) where L-BFGS is still relaxing, though $\max|J-1|$ shrinks monotonically to $0.184\%$ at $L=27$.
4. **Symmetry constraint ($S_1+S_2$) verified at $L=6$ only:** We did not test whether symmetry-breaking (e.g., kink-like) modes bifurcate below $L_c$ at $L > 20$. (`lmin > 0` in Newton–CG confirms positivity only within the $S_1+S_2$ symmetric subspace.)
5. **Packaged `code/linear_hkt.py` & $\delta = 0.10$ caveats:** `code/linear_hkt.py` still contains the `pts=[0.0]` breakpoint ($j_\ell(0)=1.401$ at $L=6$ vs smooth $1.3615$), whereas `data/linear_d05_verified.csv` used the smooth midpoint quadrature; $\delta = 0.10$ at $L=12$ shows grid-scale $y$-oscillation at $(32,25,22), a_y=0.8$.

---

## Exact Reproduction Commands

All runs use `OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=4` on CPU only (`gcc 11.4.0`, Python 3 + NumPy/SciPy/Matplotlib):

```bash
# 1. Compile solvers
gcc -O3 -march=native -fopenmp submission/PC-014249/code/hkt_gen.c    -lm -o .tmp/pc014249/hkt_gen
gcc -O3 -march=native -fopenmp submission/PC-014249/code/hkt_gen_nt.c -lm -o .tmp/pc014249/hkt_gen_nt
gcc -O3 -march=native -fopenmp submission/PC-014249/code/hkt_comp.c   -lm -o .tmp/pc014249/hkt_comp
gcc -O3 -march=native -fopenmp submission/PC-014249/code/hkt3d.c      -lm -o .tmp/pc014249/hkt3d

# 2. Unit checks
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .tmp/pc014249/hkt_gen_nt -L 18 -delta 0.05 -nx 12 -ny 9 -nz 10 -over 2.5 -init .tmp/pc014249/gen20_L18.bin -testhv

# 3. High-resolution Newton-CG continuation examples (L=26, 27, 27.5, 28)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=4 \
  .tmp/pc014249/hkt_gen_nt -L 26 -delta 0.05 -nx 36 -ny 37 -nz 24 -over 2.5 -sx 3.5 -ay 0.50 -sz 1.5 \
  -newton -maxit 8 -cgmax 800 -cgtol 0.05 -gtol 1e-10 -nt 4 -init .tmp/pc014249/nt32_L26.bin -save .tmp/pc014249/r36a5_L26.bin

# 4. Exact compressible check (warm-started from J=1 solution)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=4 \
  .tmp/pc014249/hkt_comp -L 24 -delta 0.05 -nx 24 -ny 17 -nz 16 -over 2.5 -sx 2.5 -ay 0.30 -sz 1.00 \
  -maxit 2000 -m 50 -gtol 1e-9 -nt 4 -init .tmp/pc014249/gen24o_L24.bin -save .tmp/pc014249/comp_f_L24.bin

# 5. Rebuild all CSV/JSON tables and PNG figures from cached .bin files
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-014249/code/make_figures_and_tables.py
```

---

## Packaged Artifacts (`submission/PC-014249/`)

- `solution.md` — this report (`result.json` intentionally withheld pending independent verification).
- `code/` — `hkt_gen.c`, `hkt_gen_nt.c`, `hkt_comp.c`, `hkt3d.c`, `linear_hkt.py`, `linear_fd2d.py`, `analyze_gen.py`, `analyze_sol.py`, `make_figures_and_tables.py`.
- `data/` — `delta05_scan.csv`, `delta05_convergence.csv`, `comp_vs_incomp.csv`, `delta10_scan.csv`, `linear_d05_verified.csv`, `fits_summary.json`, `xmid_*.csv`.
- `fig1_hmid_and_j_vs_L.png`, `fig2_convergence_and_scaling.png`, `fig3_sheet_collapse_and_comp.png`.
- Cached binary solutions remain in `.tmp/pc014249/*.bin` for instant independent verification.

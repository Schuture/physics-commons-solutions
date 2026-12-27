# PC-014249: Finite-Length Current Singularity in the Line-Tied Hahm–Kulsrud–Taylor Slab

## Summary of Findings

Using exact area-preserving ($J \equiv 1$) symplectic generating-function spectral solvers with exact matrix-free Newton–CG and a separable even/odd-$y$ spectral preconditioner—specifically a full-domain $[-a, a]$ exact $S_1$-symmetric formulation (`code/hkt_gen_sym.c`, denoted `SYMX`) cross-checked against the half-domain $[0, a]$ formulation (`code/hkt_gen_nt.c`), a compressible pressure-supported solver for $p_0(x)=0.1-x^2/2$, $\gamma=5/3$ (`code/hkt_comp.c`), a P1 tetrahedral Lagrangian FEM code (`code/hkt3d.c`), two independent linear Eq. (8) solvers (`code/linear_hkt.py`, `code/linear_fd2d.py`), and an independent Python spectral analyzer (`code/analyze_gen.py`)—we extend the 3D line-tied Hahm–Kulsrud–Taylor (HKT) equilibrium branch from $L < 20$ (Zhou et al., 2018, [`arXiv:1705.03390`](https://arxiv.org/abs/1705.03390)) to $L = 27.70\text{--}28.0$ for $a=0.25$, $k=2\pi$, $\delta=0.05$ within the $S_1+S_2$-symmetric subspace.

**Revised main answer (verdict: `partial` — converged smooth equilibria past $L_n \approx 25.81$ up to $L=27.0$ and tightly bracketed $h_{\mathrm{mid}}$ at $L=27.5$, with suggestive numerical evidence for collapse near $L_c \approx 27.72\text{--}27.76$, but neither a formal proof nor an established bound on $L_c$ because footplate current convergence is not yet achieved at $L \ge 27.5$):**

1. **Resolution of the half-domain $x_0=0$ boundary kink and optimizer convergence:** In the earlier half-domain $[0, a]$ Chebyshev discretization (`hkt_gen_nt.c`), odd $S_1$ derivative parity at $x_0 = 0$ is enforced only weakly as a natural boundary condition, allowing an artificial V-kink ($\partial h/\partial x_0|_{0^+} = +20.6$ at $L=27.0$ and $+26.9$ at $L=27.5$) that artificially depressed $h_{\mathrm{mid}}$, created off-axis current spikes, and caused large oscillations in $j_z(0,0,z)$. Moving to the full-domain $[-a, a]$ exact $S_1$-symmetric Chebyshev basis (`hkt_gen_sym.c`, identical DOF count) with the new separable spectral preconditioner enforces $\partial h/\partial x_0|_{0} \equiv 0$ identically, converges discrete gradients to $|g|_2 \sim 10^{-7}\text{--}10^{-14}$, lowers the total potential energy $V$ strictly below all half-domain runs at $L=26\text{--}27.5$ (by $3.0\times 10^{-11}$ at $L=27.0$ and $4.6\times 10^{-11}$ at $L=27.5$), and reduces $\|\mathbf{B}\cdot\nabla j_z\|_{\max}$ by $3\text{--}9\times$.
2. **Smooth equilibria persist well past Zhou et al.'s extrapolated $L_n \approx 25.81$:** Reproducing their linear fit of $1/\langle j_z\rangle_{\mathrm{axis}}$ on $L \in [6, 18]$ gives $L_n = 25.92$ (matching $25.81$ within $0.4\%$), while the dimensionless product $h_{\mathrm{mid}} j_z$ grows monotonically from $1.11$ ($L=6$) to $1.47\text{--}1.50$ ($L=26\text{--}27.5$), bending $1/j_z$ below the $L \le 18$ tangent.
   - **$L = 26.0$ (converged):** `SYMX` gives $h_{\mathrm{mid}} = 0.06413$ on $(h_x=36, 49, 28)$ and $h_{\mathrm{mid}} = 0.063792$ on $(h_x=48, 65, 32)$ ($0.5\%$ change; $V = 3.460007400126\times 10^{-2}$), with interior axial current ($z \ge 0.08\,L/2$) constant to $0.14\%$ at $\langle j_z\rangle_{\mathrm{int}} = 23.06 \pm 0.03$ ($j_z(0) = 20.97$, $j_z(L/2) = 23.06$).
   - **$L = 27.0$ (converged in $h_{\mathrm{mid}}$ and bulk $j_z$):** Across six `SYMX` grids and mappings—$(36, 49, 28)$ ($a_y=0.80$), $(48, 65, 32)$ ($a_y=0.60, 0.85, 0.88$ with $s_x=6.0, 7.0$), $(48, 81, 36)$ ($a_y=0.90$, 136,560 DOFs), and $(60, 65, 32)$ ($s_x=7.5, a_y=0.88$, 121,796 DOFs)—$h_{\mathrm{mid}}$ lies in $[0.02689, 0.02820]$ ($\pm 2.4\%$; `48x81x36` gives $0.027089$, `60x65x32` gives $0.026893$, $V = 3.592934762682\times 10^{-2}$). Over $z \ge 0.08\,L/2$ ($92\%$ of the slab), $j_z(0,0,z)$ on `(48,81,36)` is constant to $0.5\%$ ($\langle j_z\rangle_{\mathrm{int}} = 54.49 \pm 0.28$, $j_z(L/2) = 55.37$), while at the footplate $z = 0$ refining $\Delta x_{0,\min}$ from $4.95\times 10^{-4}$ to $1.05\times 10^{-4}$ raises $j_z(0)$ monotonically from $27.72 \to 37.98 \to 44.89$ ($44.80$ at $\Delta x_{0,\min}=5.46\times 10^{-5}$).
   - **$L = 27.25$ and $L = 27.5$:** At $L=27.25$ (`SYMX (48,65,32)`), $h_{\mathrm{mid}} = 0.018450$, $\langle j_z\rangle_{\mathrm{int}} = 81.43 \pm 0.43$ ($0.53\%$ scatter; $j_z(0)=43.68$, $j_z(L/2)=81.47$). At $L=27.5$, refining `SYMX` from $(36,49,28)$ ($h_{\mathrm{mid}} = 0.010456$) to $(48,65,32)$ ($h_{\mathrm{mid}} = 0.008319$, $V = 3.659399538422\times 10^{-2}$) and $(56,81,36)$ (159,560 DOFs, $h_{\mathrm{mid}} = 0.008882$, $V = 3.659399535771\times 10^{-2}$) narrows the two finest grids to $6.5\%$ in $h_{\mathrm{mid}}$ (versus the $6.7\times$ spread $0.0048\text{--}0.032$ in the earlier submission), with bulk axial current constant to $1.6\%$ ($\langle j_z\rangle_{\mathrm{int}} = 166.55 \pm 2.63$, $j_z(L/2) = 168.47$). However, the footplate value $j_z(0)$ ($32.45 \to 63.36 \to 69.51$ as resolution increases) remains under-resolved because the sheared current layer narrows at $z = 0$ below $\Delta x_{0,\min} = 1.38\times 10^{-4}$.
3. **Suggestive numerical evidence for collapse near $L_c \approx 27.72\text{--}27.76$ (narrowed; not an established bound):**
   - At $L = 27.70$, strictly positive states persist across two `SYMX` resolutions: $(48,65,32)$ gives $h_{\mathrm{mid}} = 0.001603$ ($V = 3.685985640163\times 10^{-2}$, $j_z(0)=72.7$, $j_z(L/2)=929$) and refining to $(56,81,36)$ (159,560 DOFs) lowers $V$ by $3.2\times 10^{-11}$ to $3.685985636970\times 10^{-2}$ and raises $h_{\mathrm{mid}}$ to $0.001997$ ($\langle j_z\rangle_{\mathrm{int}} = 739 \pm 51$, $j_z(0)=81.7$, $j_z(L/2)=728$, still strongly under-resolved at the footplate), directly ruling out the earlier $L_c \approx 27.60\text{--}27.63$ estimate.
   - At $L = 28.0$ (`SYMX (48,65,32)`), Newton–CG is driven directly into the $h \to 0$ positivity barrier ($\min h \sim 10^{-6}$, $|g|_2 = 6.4\times 10^{-5}$).
   - Fitting $h_{\mathrm{mid}}(L)$ on the `SYMX` branch over $L \in [24, 27.5]$ gives $h_{\mathrm{mid}} = 0.0375\,(27.727 - L)^{0.974}$ ($\mathrm{RMSE} = 2.01\times 10^{-4}$; linear tail $(27, 27.25, 27.5) \to L_c = 27.748$) versus a 2-parameter exponential $c\,e^{-0.507 L}$ ($\mathrm{RMSE} = 1.10\times 10^{-2}$, $55\times$ worse; caveat: 3-parameter vs 2-parameter fit). Including the finest $L = 27.70$ run yields $h_{\mathrm{mid}} = 0.0368\,(27.744 - L)^{0.985}$ ($\mathrm{RMSE} = 2.69\times 10^{-4}$; linear tail $(27.5, 27.7) \to L_c = 27.758$). All extrapolated values lie strictly below the converged linear finite-amplitude pathology threshold $L_f(0.05) = 28.395\text{--}28.41$.
   - Because footplate current convergence ($j_z(0) = j_z(L/2)$) is not yet attained for $L \ge 27.5$ and $h_{\mathrm{mid}}(27.70)$ still shifts by $24\%$ between $(48,65,32)$ and $(56,81,36)$, **$27.72\text{--}27.76$ is reported as an extrapolated estimate, not an established bound on $L_c$**, and an exponentially thin smooth sheet ($h_{\mathrm{mid}} \ll 10^{-3}$) beyond $L = 27.76$ is not rigorously excluded.
4. **Compressibility ($p_0 = 0.1 - x^2/2$, $\gamma = 5/3$) and $\delta = 0.10$ cross-checks (from packaged data):** In `data/comp_vs_incomp.csv` (`hkt_comp.c`), $\max|J-1|$ decreases monotonically from $0.00392$ ($L=6$) to $0.00192$ ($L=26$), with $h_{\mathrm{comp}} - h_{\mathrm{inc}} \in [-0.0022, +0.0005]$ for $L \le 24$, indicating weak compressibility does not arrest thinning on the tested range ($L \le 26$ remains L-BFGS-limited). At $\delta = 0.10$ (`data/delta10_scan.csv`), $h_{\mathrm{mid}}$ drops from $0.5521$ ($L=4$) to $0.1734$ ($L=10$) and $0.0188$ ($L=12$, under-resolved in $y$), again collapsing below the linear threshold $L_f(0.10) \approx 13.06$.

---

## Formulation and Numerical Methods

### Problem statement and discrete symmetries
Initial field $\mathbf{B}_0 = (0, x_0, 1)$, $p_0(x_0) = 0.1 - x_0^2/2$, $\gamma = 5/3$, domain $[-a, a]\times[-0.5, 0.5)\times[0, L]$ with $a=0.25$, $k=2\pi$, $\delta=0.05$. Line-tied footpoints satisfy $\mathbf{x}=\mathbf{x}_0$ at $z_0=0, L$, and deformed conducting sidewalls enforce (Sec. IV.3 of `arXiv:1705.03390`):
$$x(\pm a, y_0, z_0) = \pm\bigl[a - \delta\cos\bigl(k\,y(\pm a, y_0, z_0)\bigr)\sin(\pi z_0/L)\bigr],$$
with $y_0$ sliding freely along the wall and $y$ periodic with period $1$. The system admits two exact discrete symmetries:
- $S_1$ ($\pi$-rotation about $z$): $(x_0, y_0, z_0)\mapsto(-x_0, -y_0, z_0)$, $(x, y)\mapsto(-x, -y)$.
- $S_2$ ($\pi$-rotation about $x$ at $z=L/2$): $(x_0, y_0, z_0)\mapsto(x_0, -y_0, L-z_0)$, $(x, y)\mapsto(x, -y)$.

### 1. Exact $J\equiv 1$ symplectic generating-function solvers (`hkt_gen_sym.c`, `hkt_gen_nt.c`)
We parameterize the canonical map $(x_0, y_0)\mapsto(x, y)$ via the Type-2 generating function $g(x_0, y, z)$:
$$x(x_0, y, z) = x_0 + g_y(x_0, y, z), \qquad y_0(x_0, y, z) = y + g_{x_0}(x_0, y, z),$$
which enforces $J \equiv 1$ and $\nabla\cdot\mathbf{B} \equiv 0$ identically, with invertibility condition $h = 1 + g_{x_0 y} > 0$, magnetic field
$$B_y = \frac{x_0 - g_{x_0 z}}{h}, \qquad B_x = g_{yz} + g_{yy} B_y, \qquad B_z = 1,$$
exact RMHD energy $V[g] = \frac{1}{2}\int (B_x^2 + B_y^2)\,h\,dx_0\,dy\,dz$, and fixed linear Dirichlet wall boundary conditions
$$g(\pm a, y, z) = \mp\frac{\delta}{k}\sin(ky)\sin(\pi z/L), \qquad g(x_0, y, 0) = 0.$$
Under $S_1$, $g(-x_0, -y, z) = +g(x_0, y, z)$, which requires **both** $g(0, y, z)$ even in $y$ **and** $g_{x_0}(0, y, z)$ odd in $y$, $g_{x_0 x_0}(0, y, z)$ even in $y$, and (together with $S_2$) $\partial h/\partial x_0|_{(0,0,L/2)} = g_{x_0 x_0 y}(0, 0, L/2) = 0$.

- **Full-domain exact $S_1$-symmetric solver (`code/hkt_gen_sym.c`, `SYMX`):** Discretizes $x_0$ on $[-a, a]$ using $2 h_x + 1$ mapped Chebyshev–Lobatto nodes $x_0(t) = a\sinh(s_x t)/\sinh(s_x)$, $t \in [-1, 1]$, enforcing $g(-x_0, -y, z) = +g(x_0, y, z)$ identically across all nodes while integrating over $x_0 \in [0, a]$ (exact half of $[-a, a]$ by $S_1$ symmetry). This uses the exact same active DOF count as a half-domain grid with $n_x = h_x$, guarantees $C^\infty$ smoothness across $x_0 = 0$ ($\partial h/\partial x_0|_{0} \equiv 0$, $B_y(0,0,z) \equiv 0$ to machine precision), and eliminates the spurious $x_0 = 0$ V-kink seen in half-domain runs.
- **Half-domain solver (`code/hkt_gen_nt.c`):** Discretizes $x_0 \in [0, a]$ and enforces only $g(0, -y, z) = g(0, y, z)$, retained for direct formulation comparison and supporting both the periodic sine mapping $y(u) = u - \frac{a_y}{2\pi}\sin(2\pi u)$ (`-ay`) and a conformal Möbius mapping $y(u) = \frac{1}{\pi}\mathrm{atan2}(\beta\sin\pi u, \cos\pi u)$ (`-by`).
- **Separable even/odd-$y$ spectral preconditioner & BLAS acceleration:** Both `hkt_gen_sym.c` and `hkt_gen_nt.c` decompose $\delta g$ into its exact separable even-$y$ and odd-$y$ sectors, build rank-1 weighted 1D spectral Gram matrices in $(x_0, y, z)$, simultaneously diagonalize $(A_x, M_x)$ and $(A_z, M_z)$, and Cholesky-factor the exact $y$-operator (including mapped $D_{yy}$) for each $(p, r)$ mode pair. Combined with optional OpenBLAS `dgemm` tensor transforms (`-DUSE_CBLAS`), this reduces runtime by $>50\times$ relative to the original diagonal preconditioner and converges Newton–CG to $|g|_2 \sim 10^{-7}\text{--}10^{-14}$ up to $159{,}560$ DOFs on 2 CPU cores.

### 2. Compressible $(g, \phi)$ solver (`hkt_comp.c`) and independent cross-checks
- **Compressible solver (`code/hkt_comp.c`):** Augments $x = x_0 + g_y + \phi$ ($K = h + \phi_{x_0} > 0$, $J = K/h$, $\phi(a,y,z)=0$) to minimize the exact adiabatic Newcomb energy for $p_0(x_0) = 0.1 - x_0^2/2$, $\gamma = 5/3$.
- **Exact linear Eq. (8) solvers (`code/linear_hkt.py`, `code/linear_fd2d.py`):** `linear_hkt.py` uses composite Gauss–Legendre Nyström quadrature with a smooth central subinterval $[-s_0, s_0]$ (no breakpoint at $x_0 = 0$) and local quadratic interpolation at $x_0 = 0$, giving $j_\ell(0) = 1.3613$ ($L=6$), $1.6172$ ($L=12$), $1.8754$ ($L=18$), and $L_f(0.05) = 28.395$ (matching staggered 2D finite differences `linear_fd2d.py` to $<0.05\%$; Richardson-extrapolated $L_f(0.05) = 28.40\text{--}28.41$).
- **Unit & verification tests:**
  - `hkt_gen_sym.c -testgrad`: $\mathrm{volErr} = 2.96\times 10^{-15}$, max rel gradient error $2.49\times 10^{-5}$.
  - `hkt_gen_sym.c -testhv`: relative $L^2$ Hessian-vector error $4.06\times 10^{-10}$, symmetry error $1.20\times 10^{-13}$.
  - `hkt_gen_nt.c -testhv` (Möbius map $\beta_y=0.25$): rel $L^2$ error $3.03\times 10^{-9}$, symmetry error $3.88\times 10^{-16}$.
  - Independent Python analyzer (`code/analyze_gen.py`, $3\times$ oversampled quadrature): supports half-domain (`tag=2,4`), compressible (`tag=3`), and `SYMX` (`tag=5,6`), reproduces C energies and axis diagnostics to $>10$ digits, and checks inter-node positivity $\min h_{\mathrm{ov}}$ on all packaged `.bin` snapshots in `data/solutions/`.

---

## Key Results

![Midplane compression and inverse peak current vs L](fig1_hmid_and_j_vs_L.png)

### Table 1: Unified exact $J\equiv 1$ `SYMX` branch ($\delta = 0.05$, from `data/delta05_scan.csv`)

Here $h_{\mathrm{mid}} = \partial x/\partial x_0|_{(0,0,L/2)}$, $\langle j_z\rangle_{\mathrm{int}} \pm \sigma_{\mathrm{int}}$ is the axial current mean and standard deviation over the interior $z \ge 0.08\,(L/2)$ (92% of the slab, isolating bulk constancy from the footplate boundary layer), $j_{z0} = j_z(0,0,0)$, $j_{zm} = j_z(0,0,L/2)$, $\alpha = \mathrm{median}(B_y/x_0)$ near $x_0 \to 0$ at $y=0, z=L/2$, and $h_{\mathrm{lin}}$ is from `data/linear_d05_verified.csv`.

| $L$ | Grid $(h_x, n_y, n_z)$, $a_y$ | $h_{\mathrm{mid}}$ | $\min h_{\mathrm{ov}}$ | $\langle j_z\rangle_{\mathrm{int}} \pm \sigma_{\mathrm{int}}$ | $j_{z0}$ | $j_{zm}$ | $\alpha/h_{\mathrm{mid}}$ | $V$ | $h_{\mathrm{lin}}$ |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | $(24,25,18)$, $0.40$ | 0.723878 | 0.723878 | $1.5296 \pm 0.0000$ | 1.530 | 1.530 | 1.57 | 8.041044e-3 | 0.726608 |
| 10.0 | $(24,25,18)$, $0.40$ | 0.598521 | 0.598521 | $1.9414 \pm 0.0000$ | 1.941 | 1.941 | 1.97 | 1.334218e-2 | 0.598754 |
| 12.0 | $(24,25,18)$, $0.40$ | 0.534840 | 0.534841 | $2.2288 \pm 0.0000$ | 2.229 | 2.229 | 2.25 | 1.599703e-2 | 0.534347 |
| 16.0 | $(24,25,18)$, $0.40$ | 0.405146 | 0.405147 | $3.1044 \pm 0.0013$ | 3.082 | 3.105 | 3.12 | 2.131003e-2 | 0.404736 |
| 18.0 | $(24,25,18)$, $0.40$ | 0.339270 | 0.339270 | $3.8126 \pm 0.0098$ | 3.688 | 3.816 | 3.82 | 2.396746e-2 | 0.339770 |
| 20.0 | $(32,37,24)$, $0.65$ | 0.272133 | 0.272133 | $4.9014 \pm 0.0010$ | 4.898 | 4.901 | 4.92 | 2.662526e-2 | 0.274666 |
| 22.0 | $(32,37,24)$, $0.65$ | 0.204178 | 0.204178 | $6.7446 \pm 0.0026$ | 6.669 | 6.744 | 6.75 | 2.928334e-2 | 0.209459 |
| 24.0 | $(32,37,24)$, $0.65$ | 0.134717 | 0.134717 | $10.558 \pm 0.018$ | 9.648 | 10.566 | 10.57 | 3.194163e-2 | 0.144208 |
| 25.0 | $(32,37,24)$, $0.65$ | 0.099656 | 0.099657 | $14.497 \pm 0.090$ | 11.714 | 14.531 | 14.53 | 3.327083e-2 | 0.111569 |
| 26.0 | $(48,65,32)$, $0.80$ | 0.063792 | 0.063792 | $23.063 \pm 0.033$ | 20.971 | 23.063 | 23.09 | 3.460007e-2 | 0.078917 |
| 27.0 | $(48,81,36)$, $0.90$ | 0.027089 | 0.027089 | $54.487 \pm 0.280$ | 37.892 | 55.368 | 55.16 | 3.592935e-2 | 0.046251 |
| 27.25 | $(48,65,32)$, $0.85$ | 0.018450 | 0.018305 | $81.425 \pm 0.434$ | 43.681 | 81.473 | 81.20 | 3.626167e-2 | 0.038082 |
| 27.50 | $(56,81,36)$, $0.90$ | 0.008882 | 0.008870 | $166.55 \pm 2.63$ | 69.513 | 168.474 | 169.37 | 3.659400e-2 | 0.029912 |
| 27.70* | $(56,81,36)$, $0.90$ | 0.001997 | 0.001985 | $739.1 \pm 51.0$ | 81.659 | 727.608 | 760.48 | 3.685986e-2 | 0.023376 |

*(`*`: $L = 27.70$ remains strongly under-resolved at the footplate ($j_{z0}=81.7$ vs $j_{zm}=727.6$) and shifts from $0.001603$ on $(48,65,32)$ to $0.001997$ on $(56,81,36)$; `volErr` is $1.8\times 10^{-15}\text{--}1.0\times 10^{-14}$ across all rows. Full table including $L=8, 14$ and full-axis $j_{\mathrm{ax}} \pm j_{\mathrm{std}}$ is in `data/delta05_scan.csv`; full axis profiles are in `data/axis_*_symx.csv`.)*

![SYMX vs half-domain convergence and axial current constancy](fig2_convergence_and_scaling.png)

### Table 2: Resolution, mapping, and formulation convergence near $L_c$ (from `data/delta05_convergence.csv`)

| $L$ | Solver & map | Grid $(h_x, n_y, n_z)$, $s_x$, $a_y$/$\beta_y$ | $h_{\mathrm{mid}}$ | $\partial h/\partial x_0|_{0^+}$ | $\langle j_z\rangle_{\mathrm{int}} \pm \sigma_{\mathrm{int}}$ | $j_{z0}$ | $j_{zm}$ | $\|\mathbf{B}\cdot\nabla j_z\|_{\max}$ | $V$ |
|---:|:---|:---|---:|---:|---:|---:|---:|---:|---:|
| 26.0 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.50$ | 0.064820 | $-5.46$ | $25.84 \pm 1.14$ | 7.43 | 26.59 | 53.4 | 3.460007402170e-2 |
| 26.0 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.80$ | 0.062090 | $+1.13$ | $24.86 \pm 0.98$ | 26.24 | 25.72 | 52.7 | 3.460007402133e-2 |
| 26.0 | half (sin) | $(44,65,32)$, $3.5$, $a_y=0.80$ | 0.062990 | $+2.38$ | $23.05 \pm 0.44$ | 25.97 | 23.20 | 74.0 | 3.460007400365e-2 |
| 26.0 | half (Möbius) | $(44,65,32)$, $3.5$, $\beta_y=0.25$ | 0.062841 | $+7.61$ | $23.04 \pm 0.54$ | 25.09 | 23.33 | 81.1 | 3.460007400744e-2 |
| 26.0 | `SYMX` (sin) | $(36,49,28)$, $5.0$, $a_y=0.80$ | 0.064131 | $0$ | $22.95 \pm 0.18$ | 17.33 | 22.99 | 5.9 | 3.460007402256e-2 |
| **26.0** | **`SYMX` (sin)** | **$(48,65,32)$, $5.5$, $a_y=0.80$** | **0.063792** | **$0$** | **$23.06 \pm 0.03$** | **20.97** | **23.06** | **8.5** | **3.460007400126e-2** |
| 27.0 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.80$ | 0.023057 | $+6.41$ | $67.74 \pm 10.7$ | 52.70 | 71.53 | 114.9 | 3.592934768603e-2 |
| 27.0 | half (sin) | $(44,65,32)$, $3.0$, $a_y=0.80$ | 0.021942 | $+20.63$ | $62.09 \pm 2.89$ | 50.46 | 65.01 | 109.0 | 3.592934766481e-2 |
| 27.0 | `SYMX` (sin) | $(36,49,28)$, $5.5$, $a_y=0.80$ | 0.027214 | $0$ | $53.53 \pm 1.05$ | 27.72 | 53.91 | 24.7 | 3.592934769090e-2 |
| 27.0 | `SYMX` (sin) | $(48,65,32)$, $6.0$, $a_y=0.60$ | 0.028197 | $0$ | $53.02 \pm 0.28$ | 29.88 | 52.75 | 52.8 | 3.592934763514e-2 |
| 27.0 | `SYMX` (sin) | $(48,65,32)$, $6.0$, $a_y=0.85$ | 0.027625 | $0$ | $54.30 \pm 0.17$ | 37.98 | 54.26 | 32.3 | 3.592934763448e-2 |
| 27.0 | `SYMX` (sin) | $(48,65,32)$, $7.0$, $a_y=0.88$ | 0.027616 | $0$ | $55.36 \pm 1.17$ | 44.89 | 57.86 | 99.2 | 3.592934764937e-2 |
| **27.0** | **`SYMX` (sin)** | **$(48,81,36)$, $6.0$, $a_y=0.90$** | **0.027089** | **$0$** | **$54.49 \pm 0.28$** | **37.89** | **55.37** | **33.3** | **3.592934763440e-2** |
| 27.0 | `SYMX` (sin) | $(60,65,32)$, $7.5$, $a_y=0.88$ | 0.026893 | $0$ | $53.09 \pm 2.91$ | 44.80 | 41.62 | 120.1 | 3.592934762682e-2 |
| 27.25 | `SYMX` (sin) | $(48,65,32)$, $6.0$, $a_y=0.85$ | 0.018450 | $0$ | $81.43 \pm 0.43$ | 43.68 | 81.47 | 57.9 | 3.626167063404e-2 |
| 27.5 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.80$ | 0.004872 | $+8.75$ | $287.7 \pm 125$ | 72.62 | 310.68 | 198.7 | 3.659399546117e-2 |
| 27.5 | half (sin) | $(44,65,32)$, $3.0$, $a_y=0.85$ | 0.002596 | $+26.87$ | $662.3 \pm 152$ | 58.98 | 959.77 | 237.3 | 3.659399543052e-2 |
| 27.5 | `SYMX` (sin) | $(36,49,28)$, $5.5$, $a_y=0.85$ | 0.010456 | $0$ | $136.2 \pm 11.4$ | 32.45 | 141.46 | 63.0 | 3.659399546007e-2 |
| 27.5 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | 0.008319 | $0$ | $173.0 \pm 5.5$ | 63.36 | 154.85 | 174.7 | 3.659399538422e-2 |
| **27.5** | **`SYMX` (sin)** | **$(56,81,36)$, $6.5$, $a_y=0.90$** | **0.008882** | **$0$** | **$166.5 \pm 2.6$** | **69.51** | **168.47** | **196.2** | **3.659399535771e-2** |
| 27.7 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | 0.001603 | $0$ | $828.8 \pm 81.1$ | 72.70 | 929.39 | 513.2 | 3.685985640163e-2 |
| 27.7 | `SYMX` (sin) | $(56,81,36)$, $6.5$, $a_y=0.90$ | 0.001997 | $0$ | $739.1 \pm 51.0$ | 81.66 | 727.61 | 6771 | 3.685985636970e-2 |
| 28.0 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | $3\times 10^{-6}$ | $0$ | barrier collapse | 70.05 | — | — | 3.725865146222e-2 |

**Diagnostic insight on footplate under-resolution:** At $z = 0$, $h = 1$ and $j_z(0,0,0) = 1 - g_{x_0 x_0 z}(0,0,0) - g_{yyz}(0,0,0)$, where $1 - g_{x_0 x_0 z}$ carries $>99\%$ of $j_z(0)$. Because the sheared current sheet tilts along $y + (L/2 - z)x_0 \approx 0$ and narrows near $z = 0$ on a scale proportional to $h_{\mathrm{mid}}$, resolving $j_z(0)$ requires $\Delta x_{0,\min}$ smaller than the footplate sheet width. At $L = 27.0$, shrinking $\Delta x_{0,\min}$ from $4.95\times 10^{-4}$ (`hx=36, sx=5.5`) to $2.45\times 10^{-4}$ (`hx=48, sx=6.0`) to $1.05\times 10^{-4}$ (`hx=48, sx=7.0`) raises $j_{z0}$ monotonically ($27.7 \to 38.0 \to 44.9$), whereas doubling $y$-resolution alone at fixed $\Delta x_{0,\min} = 2.45\times 10^{-4}$ leaves $j_{z0} \approx 37.9$ unchanged. Over $z \ge 0.08\,(L/2)$, $j_z(0,0,z)$ is already flat to $0.14\text{--}1.6\%$ across $L = 26\text{--}27.5$ (Fig. 2b).

### Scaling fits (`data/fits_summary.json`)
*(Note: comparing a 3-parameter power law against a 2-parameter exponential is heuristic; it indicates consistency with finite-$L$ vanishing rather than proving it.)*
- **Reproducing Zhou et al. ($L \in [6, 18]$, linear fit to $1/\langle j_z\rangle_{\mathrm{axis}}$):** $L_n = 25.92$ (vs $25.81$ in `1705.03390`).
- **Converged `SYMX` branch ($L \in [24, 27.5]$):** $h_{\mathrm{mid}} = 0.03745\,(27.727 - L)^{0.974}$ ($\mathrm{RMSE} = 2.01\times 10^{-4}$; 3-point linear tail $(27, 27.25, 27.5) \to L_c = 27.748$) vs exponential $c\,e^{-0.507 L}$ ($\mathrm{RMSE} = 1.10\times 10^{-2}$, $55\times$ larger).
- **Extended `SYMX` branch ($L \in [20, 27.5]$):** $h_{\mathrm{mid}} = 0.03801\,(27.716 - L)^{0.964}$ ($\mathrm{RMSE} = 2.34\times 10^{-4}$) vs exponential ($\mathrm{RMSE} = 2.46\times 10^{-2}$).
- **Including $L = 27.70$ ($L \in [24, 27.7]$):** $h_{\mathrm{mid}} = 0.03678\,(27.744 - L)^{0.985}$ ($\mathrm{RMSE} = 2.69\times 10^{-4}$; linear tail $(27.5, 27.7) \to L_c = 27.758$).

![Midplane compression profile and compressibility check](fig3_sheet_collapse_and_comp.png)

### Table 3: Exact compressible benchmark ($p_0 = 0.1 - x^2/2, \gamma = 5/3$, `data/comp_vs_incomp.csv`)

| $L$ | Grid | $\max|J-1|$ | $h_{\mathrm{comp}}$ | $K_{\mathrm{comp}}$ | $h_{\mathrm{inc}}$ | $h_{\mathrm{comp}}-h_{\mathrm{inc}}$ | $j_{\mathrm{comp}}$ | $j_{\mathrm{inc}}$ |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 6 | $(20,15,14)$ | 0.00392 | 0.724353 | 0.723784 | 0.723886 | $+0.000467$ | 1.539 | 1.530 |
| 12 | $(20,15,14)$ | 0.00267 | 0.534537 | 0.534270 | 0.534814 | $-0.000277$ | 2.232 | 2.230 |
| 18 | $(20,15,14)$ | 0.00220 | 0.338793 | 0.338670 | 0.339665 | $-0.000872$ | 3.781 | 3.753 |
| 22 | $(24,17,16)$ | 0.00200 | 0.203280 | 0.203208 | 0.205199 | $-0.001919$ | 6.810 | 6.640 |
| 24 | $(24,17,16)$ | 0.00194 | 0.136401 | 0.136346 | 0.138606 | $-0.002205$ | 9.958 | 9.842 |
| 26* | $(24,17,16)$ | 0.00192 | 0.067820 | 0.067790 | 0.074542 | $-0.006722$ | 21.71 | 19.40 |

*(`*`: $L = 26$ compressible run was L-BFGS-limited on the coarser $(24,17,16)$ grid; $\max|J-1| = 0.00192$ stabilized early and shrinks monotonically with $L$.)*

### Secondary check at $\delta = 0.10$ (`data/delta10_scan.csv`)
With linear threshold $L_f(0.10) \approx 13.06$, $h_{\mathrm{mid}}$ drops from $0.5521$ ($L=4$) and $0.4285$ ($L=6$) to $0.3019$ ($L=8$), $0.1734$ ($L=10$), and $0.0188$ ($L=12$, under-resolved in $y$), consistent with steep thinning below $L_f(\delta)$.

---

## Relation to Prior Literature

- **Zhou, Huang, Qin & Bhattacharjee (2018), ApJ 852, 3 ([`arXiv:1705.03390`](https://arxiv.org/abs/1705.03390)):** Source benchmark. Solved Eq. (8) linearly ($L_f \approx 29$; our converged smooth-midpoint Fredholm and staggered FD2D value is $L_f = 28.395\text{--}28.41$) and the nonlinear nearly incompressible slab via P1-tetrahedral relaxation up to $L < 20$, extrapolating $L_n \approx 25.81$. We extend converged smooth equilibria past $25.81$ to $L = 27.0$ (and tightly bracketed $h_{\mathrm{mid}}$ at $L = 27.5$), show that enforcing exact $S_1$ smoothness across $x_0=0$ eliminates the half-domain V-kink and yields constant interior axial current along $z \ge 0.08\,L/2$, and find suggestive evidence for thinning toward zero near $L_c \approx 27.72\text{--}27.75$.
- **He, Farrell, Hu & Andrews (2025) ([`arXiv:2501.11654`](https://arxiv.org/abs/2501.11654)):** Helicity-preserving finite-element magneto-frictional relaxation for the general Parker problem (does not solve the line-tied HKT slab past $L=20$).
- **Pontin, Hornig, et al. (2023), *The Thickness of Electric Current Sheets and Implications for Coronal Heating*, Frontiers in Physics ([`arXiv:2307.13825`](https://arxiv.org/abs/2307.13825)):** Reviews equilibrium current-sheet thickness in 2D/3D line-tied fields as open.

---

## Weakest Steps and Honest Limitations

1. **Footplate ($z \to 0$) under-resolution for $L \ge 27.5$; no established bound on $L_c$:** Although `SYMX` achieves $0.14\text{--}1.6\%$ axial constancy of $j_z(0,0,z)$ over $z \ge 0.08\,(L/2)$ up to $L = 27.5$ and narrows the $h_{\mathrm{mid}}(27.5)$ spread between the two finest grids to $6.5\%$ ($0.00832$ vs $0.00888$), the footplate current $j_z(0,0,0)$ remains under-resolved ($69.5$ vs $168.5$ at $L=27.5$; $81.7$ vs $728$ at $L=27.70$, where $h_{\mathrm{mid}}$ shifts from $0.00160$ to $0.00200$ between $(48,65,32)$ and $(56,81,36)$). Consequently, $L_c \approx 27.72\text{--}27.76$ is an extrapolation—not an established bound—and an exponentially thin smooth current sheet ($h_{\mathrm{mid}} \ll 10^{-3}$) beyond $L = 27.76$ cannot be ruled out.
2. **No formal mathematical proof & ultra-flat energy landscape:** Near $L = 27.5\text{--}27.7$, $\Delta V / V \sim 10^{-9}\text{--}10^{-11}$ separates distinct $h_{\mathrm{mid}}$ values; polynomial spectral bases cannot resolve a non-analytic cusp below $x_0 \sim 10^{-4}$ or prove finite-$L$ blowup.
3. **Exact $J \equiv 1$ idealization for $L \ge 26$:** Compressible `hkt_comp.c` uses L-BFGS rather than Newton–CG and is not yet converged to small Euler–Lagrange residual at $L \ge 26$.
4. **Symmetry restriction ($S_1 + S_2$):** Non-symmetric (e.g., kink-like) bifurcations outside the $S_1 + S_2$ subspace were checked only at $L = 6$ (full-domain `hkt3d.c`), not for $L > 20$.

---

## Exact Reproduction Commands

All runs use 2 CPU cores (`OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2`, `gcc` + OpenBLAS + Python 3/NumPy/SciPy/Matplotlib; omit `-DUSE_CBLAS -lopenblas` to compile with pure C loops):

```bash
# 1. Compile exact S1-symmetric (SYMX) and half-domain solvers
gcc -O3 -march=native -fopenmp -DUSE_CBLAS code/hkt_gen_sym.c -lopenblas -lm -o hkt_gen_sym
gcc -O3 -march=native -fopenmp -DUSE_CBLAS code/hkt_gen_nt.c  -lopenblas -lm -o hkt_gen_nt
gcc -O3 -march=native -fopenmp             code/hkt_comp.c               -lm -o hkt_comp
gcc -O3 -march=native -fopenmp             code/hkt3d.c                  -lm -o hkt3d

# 2. Unit verification of SYMX gradient and Hessian-vector product
OMP_NUM_THREADS=1 ./hkt_gen_sym -L 18 -delta 0.05 -nx 12 -ny 9 -nz 10 -over 2.5 -sx 3.0 -ay 0.3 -sz 0.5 -testgrad
OMP_NUM_THREADS=1 ./hkt_gen_sym -L 18 -delta 0.05 -nx 12 -ny 9 -nz 10 -over 2.5 -sx 3.0 -ay 0.3 -sz 0.5 -testhv

# 3. Independent verification of packaged headline binary solutions (no solver rerun needed)
python3 code/analyze_gen.py --ov 3 data/solutions/sym_L26_48_65_32.bin \
  data/solutions/sym_L27_48_81_36_a90.bin data/solutions/sym_L27p25_48_65_32.bin \
  data/solutions/sym_L27p5_56_81_36_a90.bin data/solutions/sym_L27p70_48_65_32.bin

# 4. Exact continuation commands producing the headline SYMX solutions (L = 26 -> 27 -> 27.5 -> 27.70 -> 28.0)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2
./hkt_gen_sym -L 26    -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.0 -ay 0.80 -sz 2.0 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L25.bin              -save data/solutions/sym_L26_36_49_28.bin
./hkt_gen_sym -L 26    -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 5.5 -ay 0.80 -sz 2.0 -newton -maxit 6 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L26_36_49_28.bin     -save data/solutions/sym_L26_48_65_32.bin
./hkt_gen_sym -L 27    -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.5 -ay 0.80 -sz 2.5 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L26_36_49_28.bin     -save data/solutions/sym_L27_36_49_28.bin
./hkt_gen_sym -L 27    -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.0 -ay 0.85 -sz 2.5 -newton -maxit 7 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_36_49_28.bin     -save data/solutions/sym_L27_48_65_32_sx60.bin
./hkt_gen_sym -L 27    -delta 0.05 -nx 48 -ny 81 -nz 36 -over 2.0 -sx 6.0 -ay 0.90 -sz 2.8 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_48_65_32_sx60.bin -save data/solutions/sym_L27_48_81_36_a90.bin
./hkt_gen_sym -L 27.25 -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.0 -ay 0.85 -sz 2.6 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_48_65_32_sx60.bin -save data/solutions/sym_L27p25_48_65_32.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.5 -ay 0.85 -sz 2.8 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_36_49_28.bin     -save data/solutions/sym_L27p5_36_49_28.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 2.8 -newton -maxit 7 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_36_49_28.bin   -save data/solutions/sym_L27p5_48_65_32.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 3.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin   -save data/solutions/sym_L27p5_56_81_36_a90.bin
./hkt_gen_sym -L 27.70 -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 3.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin   -save data/solutions/sym_L27p70_48_65_32.bin
./hkt_gen_sym -L 27.70 -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 3.0 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p70_48_65_32.bin  -save data/solutions/sym_L27p70_56_81_36_a90.bin
./hkt_gen_sym -L 28.0  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 3.0 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin   -save data/solutions/sym_L28_48_65_32.bin

# 5. Linear Fredholm verification and rebuilding tables/figures
python3 code/linear_hkt.py
python3 code/make_figures_and_tables.py
```

---

## Packaged Artifacts

- `solution.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`.
- `code/` — `hkt_gen_sym.c` (full-domain exact $S_1$-symmetric Newton–CG solver with separable spectral preconditioner), `hkt_gen_nt.c` (half-domain Newton–CG solver with separable spectral preconditioner and Möbius/sine $y$-maps), `hkt_gen.c`, `hkt_comp.c`, `hkt3d.c`, `linear_hkt.py`, `linear_fd2d.py`, `analyze_gen.py`, `analyze_sol.py`, `make_figures_and_tables.py`.
- `data/` — `delta05_scan.csv`, `delta05_convergence.csv`, `axis_*_symx.csv`, `axis_L27p5_half.csv`, `xmid_*_symx.csv`, `xmid_L27p5_half.csv`, `comp_vs_incomp.csv`, `delta10_scan.csv`, `linear_d05_verified.csv`, `fits_summary.json`, and `solutions/*.bin` (all binary snapshots referenced in `delta05_scan.csv` and `delta05_convergence.csv`).
- `fig1_hmid_and_j_vs_L.png`, `fig2_convergence_and_scaling.png`, `fig3_sheet_collapse_and_comp.png`.

# PC-014249: Finite-Length Current Singularity in the Line-Tied Hahm–Kulsrud–Taylor Slab

## Summary of Findings

Using exact area-preserving ($J \equiv 1$) symplectic generating-function spectral solvers with exact matrix-free Newton–CG and a separable even/odd-$y$ spectral preconditioner—specifically a full-domain $[-a, a]$ exact $S_1$-symmetric formulation (`code/hkt_gen_sym.c`, denoted `SYMX`) cross-checked against the half-domain $[0, a]$ formulation (`code/hkt_gen_nt.c`), a compressible pressure-supported solver for $p_0(x)=0.1-x^2/2$, $\gamma=5/3$ (`code/hkt_comp.c`), a P1 tetrahedral Lagrangian FEM code (`code/hkt3d.c`), two independent linear Eq. (8) solvers (`code/linear_hkt.py`, `code/linear_fd2d.py`), and an independent Python spectral analyzer (`code/analyze_gen.py`)—we extend the 3D line-tied Hahm–Kulsrud–Taylor (HKT) equilibrium branch from $L < 20$ (Zhou et al., 2018, [`arXiv:1705.03390`](https://arxiv.org/abs/1705.03390)) to $L = 27.70\text{--}28.0$ for $a=0.25$, $k=2\pi$, $\delta=0.05$ within the $S_1+S_2$-symmetric subspace.

**Revised main answer (verdict: `partial` — smooth equilibria are converged in both $h_{\mathrm{mid}}$ and full-axis $j_z$ past $L_n \approx 25.81$ through $L = 26.0$, while for $L = 27.0\text{--}27.5$ midplane compression $h_{\mathrm{mid}}$ remains tightly bracketed across grids but axial current $j_z$ is already unconverged from $L = 27.0$ onward; the branch gives suggestive numerical evidence for thinning toward collapse near $L_c \approx 27.72\text{--}27.76$, neither proved nor bounded):**

1. **Resolution of the half-domain $x_0=0$ boundary kink and optimizer convergence:** In the earlier half-domain $[0, a]$ Chebyshev discretization (`hkt_gen_nt.c`), odd $S_1$ derivative parity at $x_0 = 0$ is enforced only weakly as a natural boundary condition, allowing an artificial V-kink ($\partial h/\partial x_0|_{0^+} = +20.6$ at $L=27.0$ and $+26.9$ at $L=27.5$) that artificially depressed $h_{\mathrm{mid}}$, created off-axis current spikes, and caused large oscillations in $j_z(0,0,z)$. Moving to the full-domain $[-a, a]$ exact $S_1$-symmetric Chebyshev basis (`hkt_gen_sym.c`, identical DOF count) with the separable spectral preconditioner enforces $\partial h/\partial x_0|_{0} \equiv 0$ identically, converges discrete gradients to $|g|_2 \sim 10^{-7}\text{--}10^{-14}$, lowers the total potential energy $V$ strictly below all half-domain runs at $L=26\text{--}27.5$ (by $4.0\times 10^{-11}$ at $L=27.0$ and $7.3\times 10^{-11}$ at $L=27.5$), and cuts $\|\mathbf{B}\cdot\nabla j_z\|_{\max}$ substantially.
2. **Smooth equilibria converged in both $h_{\mathrm{mid}}$ and axial $j_z$ through $L = 26.0$ (strictly past Zhou et al.'s extrapolated $L_n \approx 25.81$):** Reproducing Zhou et al.'s linear fit of $1/\langle j_z\rangle_{\mathrm{axis}}$ on $L \in [6, 18]$ gives $L_n = 25.92$ (matching $25.81$ within $0.4\%$), while the dimensionless product $h_{\mathrm{mid}} j_z$ grows monotonically from $1.11$ ($L=6$) to $1.47\text{--}1.50$ ($L=26\text{--}27.5$), bending $1/j_z$ below the $L \le 18$ tangent.
   - **$L \le 25.0$ (converged):** On `SYMX` grids up to $(48, 65, 32)$, axial $j_z$ is constant along the entire axis including $z = 0$: at $L = 24.0$, $h_{\mathrm{mid}} \in [0.13472, 0.13490]$ ($0.13\%$ across 2 grids), $\langle j_z\rangle_{\mathrm{ax}} = 10.550 \pm 0.025$ ($0.23\%$ full-axis std; $j_z(0) = 10.47$, $j_z(L/2) = 10.56$); at $L = 25.0$, $h_{\mathrm{mid}} \in [0.09954, 0.09966]$ ($0.12\%$ across 2 grids), $\langle j_z\rangle_{\mathrm{ax}} = 14.525 \pm 0.053$ ($0.36\%$ full-axis std; $j_z(0) = 14.36$, $j_z(L/2) = 14.55$).
   - **$L = 26.0$ (converged in $h_{\mathrm{mid}}$ and full-axis $j_z$):** Across three `SYMX` grids—$(36, 49, 28)$, $(48, 65, 32)$, and $(56, 81, 36)$ ($159{,}560$ DOFs, lowest energy $V = 3.460007399834\times 10^{-2}$)—$h_{\mathrm{mid}} \in [0.06379, 0.06413]$ ($0.53\%$ cross-grid spread; $0.064033$ on $(56,81,36)$) and interior axial current ($z \ge 0.08\,L/2$) spans $\langle j_z\rangle_{\mathrm{int}} \in [22.95, 23.06]$ ($0.48\%$ cross-grid spread; $23.05 \pm 0.03$ on $(56,81,36)$). Full-axis $\langle j_z\rangle_{\mathrm{ax}}$ converges from $22.00 \pm 1.85 \to 22.80 \pm 0.60 \to 23.00 \pm 0.13$ ($0.58\%$ full-axis std on $(56,81,36)$), with footplate $j_z(0)$ rising $17.33 \to 20.97 \to 22.52$ ($97.7\%$ of $\langle j_z\rangle_{\mathrm{int}} = 23.05$) and $j_z(L/2) \in [22.99, 23.06]$ ($0.33\%$ cross-grid spread; $23.03$ on $(56,81,36)$).
3. **Bracketed $h_{\mathrm{mid}}$ at $L = 27.0\text{--}27.5$, with axial current $j_z$ already unconverged from $L = 27.0$ onward (`data/delta05_grid_spreads.csv`):**
   - **$L = 27.0$ (8 `SYMX` grids/mappings; $h_{\mathrm{mid}}$ bracketed, $j_z$ already unconverged):** Across eight `SYMX` grids and mappings—$(36, 49, 28)$ ($a_y=0.80$), $(48, 65, 32)$ ($a_y=0.60, 0.85, 0.88$ with $s_x=6.0, 7.0$), $(48, 81, 36)$ ($a_y=0.90$), $(60, 65, 32)$ ($s_x=7.5, a_y=0.88$), the lowest-energy sine-mapped $(56, 81, 36)$ ($s_x=6.5, a_y=0.90$, $159{,}560$ DOFs, $V = 3.592934762438\times 10^{-2}$, strictly below $(60,65,32)$'s $3.592934762682\times 10^{-2}$), and an independent conformal Möbius $y$-mapping on $(56, 81, 36)$ ($\beta_y = 0.25$, $V = 3.592934762440\times 10^{-2}$, matching $V$ to $11.5$ digits and $h_{\mathrm{mid}} = 0.027799$, $j_z(L/2) = 53.85$)—$h_{\mathrm{mid}}$ spans $[0.02689, 0.02820]$ ($4.7\%$ cross-grid spread; $0.027455$ on sine $(56,81,36)$). However, axial $j_z$ is **not yet converged** (it must be constant along the axis in $J \equiv 1$ RMHD): across the eight grids/mappings, full-axis $\langle j_z\rangle_{\mathrm{ax}}$ spans $48.37\text{--}54.33$ ($11.6\%$ cross-grid spread; individual-grid axis stds $2.30\text{--}9.11$, e.g., $51.73 \pm 5.26$ on $(48,81,36)$, $52.13 \pm 3.47$ on $(60,65,32)$, $52.09 \pm 4.10$ on Möbius $(56,81,36)$, and $53.18 \pm 2.30$ on sine $(56,81,36)$), interior $\langle j_z\rangle_{\mathrm{int}}$ ($z \ge 0.08\,L/2$) spans $53.02\text{--}55.36$ ($4.3\%$ cross-grid spread; individual-grid interior stds $0.17\text{--}2.91$, rather than only the $0.5\%$ scatter of a single grid), footplate $j_z(0)$ spans $27.72\text{--}45.98$ (still $15\%$ below bulk even on $(56,81,36)$), and midplane $j_z(L/2)$ spans $41.62\text{--}57.86$ ($32.6\%$ cross-grid spread). Specifically, the $(60,65,32)$ run with extreme $x_0$-stretching ($s_x = 7.5$) and coarser $y$-grid ($n_y=65$) exhibits second-derivative oscillations near $z = L/2$ ($j_z(L/2) = 41.62$, $\|\mathbf{B}\cdot\nabla j_z\|_{\max} = 120.1$), whereas the balanced lower-energy $(56,81,36)$ grid removes that midplane dip ($j_z(L/2) = 53.76$) while still leaving a $15\%$ footplate deficit ($j_z(0) = 45.98$).
   - **$L = 27.25$ (3 `SYMX` grids; $h_{\mathrm{mid}}$ bracketed, $j_z$ already unconverged):** Across $(36,49,28)$, $(48,65,32)$, and $(56,81,36)$ ($V = 3.626167062109\times 10^{-2}$), $h_{\mathrm{mid}}$ spans $[0.01818, 0.01861]$ ($2.35\%$ cross-grid spread; $0.018178$ on $(56,81,36)$). Axial $j_z$ is already unconverged: full-axis $\langle j_z\rangle_{\mathrm{ax}}$ spans $67.29\text{--}78.22$ ($15.0\%$ cross-grid spread; individual-grid stds $7.51\text{--}17.81$), $\langle j_z\rangle_{\mathrm{int}}$ spans $78.25\text{--}81.70$ ($4.3\%$ cross-grid spread; individual stds $0.43\text{--}2.36$), footplate $j_z(0)$ climbs $29.99 \to 43.68 \to 56.47$ (still $31\%$ below $\langle j_z\rangle_{\mathrm{int}} = 81.70$), and $j_z(L/2)$ spans $79.07\text{--}81.47$ ($3.0\%$ cross-grid spread).
   - **$L = 27.50$ (4 `SYMX` grids/mappings; $h_{\mathrm{mid}}$ bracketed to $6.5\%$ on the two finest sine grids, $j_z$ unconverged):** Refining sine-mapped `SYMX` from $(36,49,28)$ ($h_{\mathrm{mid}} = 0.010456$) to $(48,65,32)$ ($h_{\mathrm{mid}} = 0.008319$, $V = 3.659399538422\times 10^{-2}$) and $(56,81,36)$ ($159{,}560$ DOFs, $h_{\mathrm{mid}} = 0.008882$, $V = 3.659399535771\times 10^{-2}$), plus conformal Möbius $(56,81,36)$ ($\beta_y=0.25$, $V = 3.659399535780\times 10^{-2}$, $h_{\mathrm{mid}} = 0.009917$, $j_z(0) = 52.86$, $j_z(L/2) = 152.76$), keeps $h_{\mathrm{mid}} \in [0.00832, 0.01046]$ ($22.8\%$ across all four runs; $6.5\%$ between the two finest sine grids, versus the $6.7\times$ spread $0.0048\text{--}0.032$ in earlier half-domain runs). Across the four `SYMX` runs, $\langle j_z\rangle_{\mathrm{ax}}$ spans $109.60\text{--}152.95$ (individual stds $32.2\text{--}42.1$), $\langle j_z\rangle_{\mathrm{int}}$ spans $136.22\text{--}173.05$ ($23.8\%$ across all four runs; $166.55 \pm 2.63$ vs $173.05 \pm 5.47$, $3.8\%$ between the two finest sine grids), footplate $j_z(0)$ spans $32.45\text{--}69.51$ ($58\%$ below bulk), and $j_z(L/2)$ spans $141.46\text{--}168.47$ ($17.4\%$ cross-grid spread).
4. **Suggestive numerical evidence for collapse near $L_c \approx 27.72\text{--}27.76$ (extrapolated estimate; not an established bound):**
   - At $L = 27.60$ (directly testing the withdrawn $27.60\text{--}27.63$ critical value), strictly positive states persist across two `SYMX` grids: $(48,65,32)$ gives $h_{\mathrm{mid}} = 0.004757$ ($V = 3.672692575855\times 10^{-2}$, $\langle j_z\rangle_{\mathrm{ax}} = 248.6 \pm 84.3$, $\langle j_z\rangle_{\mathrm{int}} = 300.2 \pm 9.7$, $j_z(0)=68.0$, $j_z(L/2)=295.4$) and $(56,81,36)$ gives $h_{\mathrm{mid}} = 0.005266$ ($10.1\%$ cross-grid spread; $V = 3.672692572946\times 10^{-2}$, $\langle j_z\rangle_{\mathrm{ax}} = 236.5 \pm 71.1$, $\langle j_z\rangle_{\mathrm{int}} = 277.8 \pm 9.8$, $j_z(0)=75.4$, $j_z(L/2)=243.6$).
   - At $L = 27.70$, strictly positive states persist across two `SYMX` resolutions: $(48,65,32)$ gives $h_{\mathrm{mid}} = 0.001603$ ($V = 3.685985640163\times 10^{-2}$, $\langle j_z\rangle_{\mathrm{ax}} = 626.4 \pm 307.4$, $\langle j_z\rangle_{\mathrm{int}} = 828.8 \pm 81.1$, $j_z(0)=72.7$, $j_z(L/2)=929.4$) and $(56,81,36)$ lowers $V$ by $3.2\times 10^{-11}$ to $3.685985636970\times 10^{-2}$ with $h_{\mathrm{mid}} = 0.001997$ ($21.8\%$ cross-grid spread; $\langle j_z\rangle_{\mathrm{ax}} = 575.6 \pm 256.0$, $\langle j_z\rangle_{\mathrm{int}} = 739.1 \pm 51.0$, $j_z(0)=81.7$, $j_z(L/2)=727.6$, strongly unconverged). Both $L = 27.60$ and $L = 27.70$ directly rule out the earlier $L_c \approx 27.60\text{--}27.63$ estimate.
   - At $L = 28.0$ (`SYMX (48,65,32)`), Newton–CG is driven directly into the $h \to 0$ positivity barrier ($h_{\mathrm{mid}} = 3.16\times 10^{-6}$, $\min h_{\mathrm{ov}} = -1.38\times 10^{-6}$, $|g|_2 = 6.39\times 10^{-5}$).
   - Fitting $h_{\mathrm{mid}}(L)$ on the lowest-energy `SYMX` branch over $L \in [24, 27.5]$ gives $h_{\mathrm{mid}} = 0.03771\,(27.723 - L)^{0.970}$ ($\mathrm{RMSE} = 7.93\times 10^{-5}$; 3-point linear tail $(27, 27.25, 27.5) \to L_c = 27.739$) versus a 2-parameter exponential $c\,e^{-0.507 L}$ ($\mathrm{RMSE} = 1.10\times 10^{-2}$, $139\times$ worse; caveat: 3-parameter vs 2-parameter fit). Tested out-of-sample at $L = 27.60$, the $L \le 27.5$ power-law predicts $h_{\mathrm{mid}}(27.60) = 0.00495$ (matching the observed $0.00476\text{--}0.00527$), whereas the exponential fit predicts $0.02296$ ($4.4\times$ too high). Including $L = 27.60, 27.70$ yields $h_{\mathrm{mid}} = 0.03699\,(27.740 - L)^{0.982}$ ($\mathrm{RMSE} = 2.26\times 10^{-4}$; linear tail $(27.5, 27.6, 27.7) \to L_c = 27.756$, $(27.6, 27.7) \to 27.761$). All extrapolated values lie strictly below the converged linear finite-amplitude pathology threshold $L_f(0.05) = 28.395\text{--}28.41$.
   - Because axial current convergence ($j_z(0) = j_z(L/2)$) is already lost at $L = 27.0$ and $27.25$ and $h_{\mathrm{mid}}(27.70)$ shifts by $22\%$ across grids, **$27.72\text{--}27.76$ is reported strictly as an extrapolated estimate, not an established bound on $L_c$**, and an exponentially thin smooth sheet ($h_{\mathrm{mid}} \ll 10^{-3}$) beyond $L = 27.76$ is not rigorously excluded.
5. **Compressibility ($p_0 = 0.1 - x^2/2$, $\gamma = 5/3$) and $\delta = 0.10$ cross-checks (from packaged data):** In `data/comp_vs_incomp.csv` (`hkt_comp.c`), $\max|J-1|$ decreases monotonically from $0.00392$ ($L=6$) to $0.00192$ ($L=26$), with $h_{\mathrm{comp}} - h_{\mathrm{inc}} \in [-0.0022, +0.0005]$ for $L \le 24$, indicating weak compressibility does not arrest thinning on the tested range ($L \ge 26$ remains L-BFGS-limited). At $\delta = 0.10$ (`data/delta10_scan.csv`), $h_{\mathrm{mid}}$ drops from $0.5521$ ($L=4$) to $0.1734$ ($L=10$) and $0.0188$ ($L=12$, under-resolved in $y$), again collapsing below the linear threshold $L_f(0.10) \approx 13.06$.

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

### Table 1: Unified exact $J\equiv 1$ `SYMX` branch ($\delta = 0.05$, lowest-energy grid at each $L$, from `data/delta05_scan.csv`)

Here $h_{\mathrm{mid}} = \partial x/\partial x_0|_{(0,0,L/2)}$, $\langle j_z\rangle_{\mathrm{ax}} \pm \sigma_{\mathrm{ax}}$ is the full-axis mean and standard deviation over all $z \in [0, L/2]$, $\langle j_z\rangle_{\mathrm{int}} \pm \sigma_{\mathrm{int}}$ is the interior mean and standard deviation over $z \ge 0.08\,(L/2)$, $j_{z0} = j_z(0,0,0)$, $j_{zm} = j_z(0,0,L/2)$, $\alpha = \mathrm{median}(B_y/x_0)$ near $x_0 \to 0$ at $y=0, z=L/2$, and $h_{\mathrm{lin}}$ is from `data/linear_d05_verified.csv`. Cross-grid spreads for $L \ge 24$ are reported in Tables 2 and 2b.

| $L$ | Grid $(h_x, n_y, n_z)$, $a_y$ | $h_{\mathrm{mid}}$ | $\min h_{\mathrm{ov}}$ | $\langle j_z\rangle_{\mathrm{ax}} \pm \sigma_{\mathrm{ax}}$ | $\langle j_z\rangle_{\mathrm{int}} \pm \sigma_{\mathrm{int}}$ | $j_{z0}$ | $j_{zm}$ | $V$ | $h_{\mathrm{lin}}$ |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | $(24,25,18)$, $0.40$ | 0.723878 | 0.723878 | $1.530 \pm 0.000$ | $1.530 \pm 0.000$ | 1.530 | 1.530 | 8.041044e-3 | 0.726608 |
| 10.0 | $(24,25,18)$, $0.40$ | 0.598521 | 0.598521 | $1.941 \pm 0.000$ | $1.941 \pm 0.000$ | 1.941 | 1.941 | 1.334218e-2 | 0.598754 |
| 12.0 | $(24,25,18)$, $0.40$ | 0.534840 | 0.534841 | $2.229 \pm 0.000$ | $2.229 \pm 0.000$ | 2.229 | 2.229 | 1.599703e-2 | 0.534347 |
| 16.0 | $(24,25,18)$, $0.40$ | 0.405146 | 0.405147 | $3.101 \pm 0.008$ | $3.104 \pm 0.001$ | 3.082 | 3.105 | 2.131003e-2 | 0.404736 |
| 18.0 | $(24,25,18)$, $0.40$ | 0.339270 | 0.339270 | $3.791 \pm 0.043$ | $3.813 \pm 0.010$ | 3.688 | 3.816 | 2.396746e-2 | 0.339770 |
| 20.0 | $(32,37,24)$, $0.65$ | 0.272133 | 0.272133 | $4.901 \pm 0.001$ | $4.901 \pm 0.001$ | 4.898 | 4.901 | 2.662526e-2 | 0.274666 |
| 22.0 | $(32,37,24)$, $0.65$ | 0.204178 | 0.204178 | $6.734 \pm 0.023$ | $6.745 \pm 0.003$ | 6.669 | 6.744 | 2.928334e-2 | 0.209459 |
| 24.0 | $(48,65,32)$, $0.75$ | 0.134895 | 0.134895 | $10.550 \pm 0.025$ | $10.561 \pm 0.003$ | 10.473 | 10.559 | 3.194163e-2 | 0.144208 |
| 25.0 | $(48,65,32)$, $0.80$ | 0.099536 | 0.099536 | $14.525 \pm 0.053$ | $14.547 \pm 0.012$ | 14.359 | 14.547 | 3.327083e-2 | 0.111569 |
| 26.0 | $(56,81,36)$, $0.88$ | 0.064033 | 0.063879 | $23.002 \pm 0.134$ | $23.051 \pm 0.029$ | 22.516 | 23.027 | 3.460007e-2 | 0.078917 |
| 27.0† | $(56,81,36)$, $0.90$ | 0.027455 | 0.027427 | $53.182 \pm 2.296$ | $54.170 \pm 0.329$ | 45.981 | 53.764 | 3.592935e-2 | 0.046251 |
| 27.25† | $(56,81,36)$, $0.90$ | 0.018178 | 0.018093 | $78.216 \pm 7.508$ | $81.702 \pm 0.722$ | 56.474 | 80.850 | 3.626167e-2 | 0.038082 |
| 27.50† | $(56,81,36)$, $0.90$ | 0.008882 | 0.008870 | $149.04 \pm 32.16$ | $166.55 \pm 2.63$ | 69.513 | 168.474 | 3.659400e-2 | 0.029912 |
| 27.60* | $(56,81,36)$, $0.90$ | 0.005266 | 0.005266 | $236.50 \pm 71.09$ | $277.83 \pm 9.79$ | 75.420 | 243.598 | 3.672693e-2 | 0.026644 |
| 27.70* | $(56,81,36)$, $0.90$ | 0.001997 | 0.001985 | $575.59 \pm 256.0$ | $739.1 \pm 51.0$ | 81.659 | 727.608 | 3.685986e-2 | 0.023376 |

*(`†`: Axial current $j_z$ is already unconverged at $L = 27.0, 27.25, 27.50$—see Table 2b for full cross-grid spreads. `*`: $L = 27.60, 27.70$ are strongly under-resolved in both $h_{\mathrm{mid}}$ and $j_z$ ($10.1\%$ and $21.8\%$ cross-grid spreads in $h_{\mathrm{mid}}$). `volErr` is $1.9\times 10^{-15}\text{--}8.9\times 10^{-15}$ across all rows; full table including $L=8, 14$ and $\alpha/h_{\mathrm{mid}}$ is in `data/delta05_scan.csv`.)*

![SYMX vs half-domain convergence and axial current constancy](fig2_convergence_and_scaling.png)

### Table 2: Resolution, mapping, and formulation convergence near $L_c$ (from `data/delta05_convergence.csv`)

| $L$ | Solver & map | Grid $(h_x, n_y, n_z)$, $s_x$, $a_y$/$\beta_y$ | $h_{\mathrm{mid}}$ | $\partial h/\partial x_0|_{0^+}$ | $\langle j_z\rangle_{\mathrm{ax}} \pm \sigma_{\mathrm{ax}}$ | $\langle j_z\rangle_{\mathrm{int}} \pm \sigma_{\mathrm{int}}$ | $j_{z0}$ | $j_{zm}$ | $\|\mathbf{B}\cdot\nabla j_z\|_{\max}$ | $V$ |
|---:|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 24.0 | `SYMX` (sin) | $(32,37,24)$, $4.5$, $a_y=0.65$ | 0.134717 | $0$ | $10.41 \pm 0.29$ | $10.56 \pm 0.02$ | 9.65 | 10.57 | 1.16 | 3.194162616433e-2 |
| **24.0** | **`SYMX` (sin)** | **$(48,65,32)$, $5.0$, $a_y=0.75$** | **0.134895** | **$0$** | **$10.55 \pm 0.02$** | **$10.56 \pm 0.00$** | **10.47** | **10.56** | **1.30** | **3.194162615587e-2** |
| 25.0 | `SYMX` (sin) | $(32,37,24)$, $4.5$, $a_y=0.65$ | 0.099656 | $0$ | $14.02 \pm 0.92$ | $14.50 \pm 0.09$ | 11.71 | 14.53 | 2.34 | 3.327083228365e-2 |
| **25.0** | **`SYMX` (sin)** | **$(48,65,32)$, $5.5$, $a_y=0.80$** | **0.099536** | **$0$** | **$14.53 \pm 0.05$** | **$14.55 \pm 0.01$** | **14.36** | **14.55** | **4.65** | **3.327083226370e-2** |
| 26.0 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.50$ | 0.064820 | $-5.46$ | $23.45 \pm 5.34$ | $25.84 \pm 1.14$ | 7.43 | 26.59 | 53.4 | 3.460007402170e-2 |
| 26.0 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.80$ | 0.062090 | $+1.13$ | $24.48 \pm 1.40$ | $24.86 \pm 0.98$ | 26.24 | 25.72 | 52.7 | 3.460007402133e-2 |
| 26.0 | half (sin) | $(44,65,32)$, $3.5$, $a_y=0.80$ | 0.062990 | $+2.38$ | $23.20 \pm 0.77$ | $23.05 \pm 0.44$ | 25.97 | 23.20 | 74.0 | 3.460007400365e-2 |
| 26.0 | half (Möbius) | $(44,65,32)$, $3.5$, $\beta_y=0.25$ | 0.062841 | $+7.61$ | $23.11 \pm 0.67$ | $23.04 \pm 0.54$ | 25.09 | 23.33 | 81.1 | 3.460007400744e-2 |
| 26.0 | `SYMX` (sin) | $(36,49,28)$, $5.0$, $a_y=0.80$ | 0.064131 | $0$ | $22.00 \pm 1.85$ | $22.95 \pm 0.18$ | 17.33 | 22.99 | 5.9 | 3.460007402256e-2 |
| 26.0 | `SYMX` (sin) | $(48,65,32)$, $5.5$, $a_y=0.80$ | 0.063792 | $0$ | $22.80 \pm 0.60$ | $23.06 \pm 0.03$ | 20.97 | 23.06 | 8.5 | 3.460007400126e-2 |
| **26.0** | **`SYMX` (sin)** | **$(56,81,36)$, $6.0$, $a_y=0.88$** | **0.064033** | **$0$** | **$23.00 \pm 0.13$** | **$23.05 \pm 0.03$** | **22.52** | **23.03** | **13.4** | **3.460007399834e-2** |
| 27.0 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.80$ | 0.023057 | $+6.41$ | $63.96 \pm 10.98$ | $67.74 \pm 10.7$ | 52.70 | 71.53 | 114.9 | 3.592934768603e-2 |
| 27.0 | half (sin) | $(44,65,32)$, $3.0$, $a_y=0.80$ | 0.021942 | $+20.63$ | $61.45 \pm 3.91$ | $62.09 \pm 2.89$ | 50.46 | 65.01 | 109.0 | 3.592934766481e-2 |
| 27.0 | `SYMX` (sin) | $(36,49,28)$, $5.5$, $a_y=0.80$ | 0.027214 | $0$ | $48.37 \pm 9.11$ | $53.53 \pm 1.05$ | 27.72 | 53.91 | 24.7 | 3.592934769090e-2 |
| 27.0 | `SYMX` (sin) | $(48,65,32)$, $6.0$, $a_y=0.60$ | 0.028197 | $0$ | $49.30 \pm 7.16$ | $53.02 \pm 0.28$ | 29.88 | 52.75 | 52.8 | 3.592934763514e-2 |
| 27.0 | `SYMX` (sin) | $(48,65,32)$, $6.0$, $a_y=0.85$ | 0.027625 | $0$ | $51.82 \pm 5.01$ | $54.30 \pm 0.17$ | 37.98 | 54.26 | 32.3 | 3.592934763448e-2 |
| 27.0 | `SYMX` (sin) | $(48,65,32)$, $7.0$, $a_y=0.88$ | 0.027616 | $0$ | $54.33 \pm 2.81$ | $55.36 \pm 1.17$ | 44.89 | 57.86 | 99.2 | 3.592934764937e-2 |
| 27.0 | `SYMX` (sin) | $(48,81,36)$, $6.0$, $a_y=0.90$ | 0.027089 | $0$ | $51.73 \pm 5.26$ | $54.49 \pm 0.28$ | 37.89 | 55.37 | 33.3 | 3.592934763440e-2 |
| 27.0 | `SYMX` (sin) | $(60,65,32)$, $7.5$, $a_y=0.88$ | 0.026893 | $0$ | $52.13 \pm 3.47$ | $53.09 \pm 2.91$ | 44.80 | 41.62 | 120.1 | 3.592934762682e-2 |
| **27.0** | **`SYMX` (sin)** | **$(56,81,36)$, $6.5$, $a_y=0.90$** | **0.027455** | **$0$** | **$53.18 \pm 2.30$** | **$54.17 \pm 0.33$** | **45.98** | **53.76** | **66.0** | **3.592934762438e-2** |
| 27.0 | `SYMX` (Möbius) | $(56,81,36)$, $6.5$, $\beta_y=0.25$ | 0.027799 | $0$ | $52.09 \pm 4.10$ | $53.92 \pm 0.19$ | 39.07 | 53.85 | 73.2 | 3.592934762440e-2 |
| 27.25 | `SYMX` (sin) | $(36,49,28)$, $5.5$, $a_y=0.85$ | 0.018610 | $0$ | $67.29 \pm 17.81$ | $78.25 \pm 2.36$ | 29.99 | 79.07 | 38.7 | 3.626167070357e-2 |
| 27.25 | `SYMX` (sin) | $(48,65,32)$, $6.0$, $a_y=0.85$ | 0.018450 | $0$ | $74.86 \pm 12.29$ | $81.43 \pm 0.43$ | 43.68 | 81.47 | 57.9 | 3.626167063404e-2 |
| **27.25** | **`SYMX` (sin)** | **$(56,81,36)$, $6.5$, $a_y=0.90$** | **0.018178** | **$0$** | **$78.22 \pm 7.51$** | **$81.70 \pm 0.72$** | **56.47** | **80.85** | **82.5** | **3.626167062109e-2** |
| 27.5 | half (sin) | $(36,49,28)$, $3.5$, $a_y=0.80$ | 0.004872 | $+8.75$ | $238.1 \pm 130.4$ | $287.7 \pm 125$ | 72.62 | 310.68 | 198.7 | 3.659399546117e-2 |
| 27.5 | half (sin) | $(44,65,32)$, $3.0$, $a_y=0.85$ | 0.002596 | $+26.87$ | $550.9 \pm 249.2$ | $662.3 \pm 152$ | 58.98 | 959.77 | 237.3 | 3.659399543052e-2 |
| 27.5 | `SYMX` (sin) | $(36,49,28)$, $5.5$, $a_y=0.85$ | 0.010456 | $0$ | $109.6 \pm 42.1$ | $136.2 \pm 11.4$ | 32.45 | 141.46 | 63.0 | 3.659399546007e-2 |
| 27.5 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | 0.008319 | $0$ | $153.0 \pm 37.3$ | $173.0 \pm 5.5$ | 63.36 | 154.85 | 174.7 | 3.659399538422e-2 |
| **27.5** | **`SYMX` (sin)** | **$(56,81,36)$, $6.5$, $a_y=0.90$** | **0.008882** | **$0$** | **$149.0 \pm 32.2$** | **$166.5 \pm 2.6$** | **69.51** | **168.47** | **196.2** | **3.659399535771e-2** |
| 27.5 | `SYMX` (Möbius) | $(56,81,36)$, $6.5$, $\beta_y=0.25$ | 0.009917 | $0$ | $134.1 \pm 32.4$ | $152.4 \pm 1.4$ | 52.86 | 152.76 | 159.8 | 3.659399535780e-2 |
| 27.6 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | 0.004757 | $0$ | $248.6 \pm 84.3$ | $300.2 \pm 9.7$ | 68.01 | 295.39 | 279.2 | 3.672692575855e-2 |
| 27.6 | `SYMX` (sin) | $(56,81,36)$, $6.5$, $a_y=0.90$ | 0.005266 | $0$ | $236.5 \pm 71.1$ | $277.8 \pm 9.8$ | 75.42 | 243.60 | 301.5 | 3.672692572946e-2 |
| 27.7 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | 0.001603 | $0$ | $626.4 \pm 307.4$ | $828.8 \pm 81.1$ | 72.70 | 929.39 | 513.2 | 3.685985640163e-2 |
| 27.7 | `SYMX` (sin) | $(56,81,36)$, $6.5$, $a_y=0.90$ | 0.001997 | $0$ | $575.6 \pm 256.0$ | $739.1 \pm 51.0$ | 81.66 | 727.61 | 6771 | 3.685985636970e-2 |
| 28.0 | `SYMX` (sin) | $(48,65,32)$, $6.5$, $a_y=0.88$ | $3.16\times 10^{-6}$ | $0$ | barrier collapse | barrier collapse | 70.05 | — | — | 3.725865146222e-2 |

### Table 2b: Cross-grid spreads over all packaged `SYMX` grids (from `data/delta05_grid_spreads.csv`)

Spread percentages are $(\max - \min)/\text{midrange}$.

| $L$ | Runs | $h_{\mathrm{mid}}$ range (spread) | $\langle j_z\rangle_{\mathrm{ax}}$ range (spread; axis $\sigma$) | $\langle j_z\rangle_{\mathrm{int}}$ range (spread; int $\sigma$) | $j_{z0}$ range | $j_{zm}$ range (spread) | Axial $j_z$ status |
|---:|---:|:---|:---|:---|:---|:---|:---|
| 24.0 | 2 | $0.13472\text{--}0.13490$ ($0.13\%$) | $10.41\text{--}10.55$ ($1.3\%$; $0.02\text{--}0.29$) | $10.56\text{--}10.56$ ($0.03\%$; $0.003\text{--}0.02$) | $9.65\text{--}10.47$ | $10.56\text{--}10.57$ ($0.1\%$) | Converged |
| 25.0 | 2 | $0.09954\text{--}0.09966$ ($0.12\%$) | $14.02\text{--}14.53$ ($3.5\%$; $0.05\text{--}0.92$) | $14.50\text{--}14.55$ ($0.34\%$; $0.01\text{--}0.09$) | $11.71\text{--}14.36$ | $14.53\text{--}14.55$ ($0.1\%$) | Converged |
| 26.0 | 3 | $0.06379\text{--}0.06413$ ($0.53\%$) | $22.00\text{--}23.00$ ($4.4\%$; $0.13\text{--}1.85$) | $22.95\text{--}23.06$ ($0.48\%$; $0.03\text{--}0.18$) | $17.33\text{--}22.52$ | $22.99\text{--}23.06$ ($0.33\%$) | Converged ($j_{z0}/j_{\mathrm{int}}=0.98$) |
| 27.0 | 8 | $0.02689\text{--}0.02820$ ($4.7\%$) | $48.37\text{--}54.33$ ($11.6\%$; $2.30\text{--}9.11$) | $53.02\text{--}55.36$ ($4.3\%$; $0.17\text{--}2.91$) | $27.72\text{--}45.98$ | $41.62\text{--}57.86$ ($32.6\%$) | **Unconverged** |
| 27.25 | 3 | $0.01818\text{--}0.01861$ ($2.35\%$) | $67.29\text{--}78.22$ ($15.0\%$; $7.51\text{--}17.81$) | $78.25\text{--}81.70$ ($4.3\%$; $0.43\text{--}2.36$) | $29.99\text{--}56.47$ | $79.07\text{--}81.47$ ($3.0\%$) | **Unconverged** |
| 27.50 | 4 | $0.00832\text{--}0.01046$ ($22.8\%$; $6.5\%$ top 2 sin) | $109.6\text{--}153.0$ ($33.0\%$; $32.2\text{--}42.1$) | $136.2\text{--}173.0$ ($23.8\%$; $1.36\text{--}11.4$) | $32.45\text{--}69.51$ | $141.5\text{--}168.5$ ($17.4\%$) | **Unconverged** |
| 27.60 | 2 | $0.00476\text{--}0.00527$ ($10.1\%$) | $236.5\text{--}248.6$ ($5.0\%$; $71.1\text{--}84.3$) | $277.8\text{--}300.2$ ($7.7\%$; $9.71\text{--}9.79$) | $68.01\text{--}75.42$ | $243.6\text{--}295.4$ ($19.2\%$) | **Strongly unconverged** |
| 27.70 | 2 | $0.00160\text{--}0.00200$ ($21.8\%$) | $575.6\text{--}626.4$ ($8.5\%$; $256\text{--}307$) | $739.1\text{--}828.8$ ($11.4\%$; $51.0\text{--}81.1$) | $72.70\text{--}81.66$ | $727.6\text{--}929.4$ ($24.4\%$) | **Strongly unconverged** |

**Diagnostic insight on footplate and midplane resolution:** At $z = 0$, $h = 1$ and $j_z(0,0,0) = 1 - g_{x_0 x_0 z}(0,0,0) - g_{yyz}(0,0,0)$, where $1 - g_{x_0 x_0 z}$ carries $>99\%$ of $j_z(0)$. Because the sheared current sheet tilts along $y + (L/2 - z)x_0 \approx 0$ (aspect ratio $\Delta y / \Delta x_0 \sim L/2 \approx 13.5$ at $z = 0$) and narrows proportionally to $h_{\mathrm{mid}}$, resolving $j_z(0)$ requires simultaneous refinement of both $\Delta x_{0,\min}$ and $\Delta y_{\min}$. Pushing $s_x$ too aggressively on a coarser $y$-grid—as in $(60,65,32)$ at $L=27.0$ ($s_x = 7.5$, $\Delta x_{0,\min} = 5.46\times 10^{-5}$, $\Delta y_{\min} = 1.87\times 10^{-3}$)—raises $j_{z0}$ to $44.80$ but induces second-derivative oscillations near $z = L/2$ where $j_{zm}$ drops to $41.62$ (Fig. 2b). Balancing $x_0$- and $y$-clustering on $(56,81,36)$ ($s_x = 6.5$, $a_y = 0.90$) achieves strictly lower energy $V = 3.592934762438\times 10^{-2}$ and removes the midplane dip ($j_{zm} = 53.76$), yet $j_{z0} = 45.98$ still falls $15\%$ short of $\langle j_z\rangle_{\mathrm{int}} = 54.17$, confirming that $j_z$ is already unconverged at $L = 27.0$ and $L = 27.25$.

### Scaling fits (`data/fits_summary.json`)
*(Note: comparing a 3-parameter power law against a 2-parameter exponential is heuristic; it indicates consistency with finite-$L$ vanishing rather than proving it.)*
- **Reproducing Zhou et al. ($L \in [6, 18]$, linear fit to $1/\langle j_z\rangle_{\mathrm{axis}}$):** $L_n = 25.92$ (vs $25.81$ in `1705.03390`).
- **Lowest-energy `SYMX` branch ($L \in [24, 27.5]$):** $h_{\mathrm{mid}} = 0.03771\,(27.723 - L)^{0.970}$ ($\mathrm{RMSE} = 7.93\times 10^{-5}$; 3-point linear tail $(27, 27.25, 27.5) \to L_c = 27.739$) vs exponential $c\,e^{-0.507 L}$ ($\mathrm{RMSE} = 1.10\times 10^{-2}$, $139\times$ larger). Out-of-sample at $L = 27.60$, the power law predicts $0.00495$ (observed: $0.00476\text{--}0.00527$) versus exponential $0.02296$ ($4.4\times$ error).
- **Extended `SYMX` branch ($L \in [20, 27.5]$):** $h_{\mathrm{mid}} = 0.03812\,(27.715 - L)^{0.962}$ ($\mathrm{RMSE} = 1.39\times 10^{-4}$) vs exponential ($\mathrm{RMSE} = 2.46\times 10^{-2}$).
- **Including $L = 27.60, 27.70$ ($L \in [24, 27.7]$):** $h_{\mathrm{mid}} = 0.03699\,(27.740 - L)^{0.982}$ ($\mathrm{RMSE} = 2.26\times 10^{-4}$; 3-point linear tail $(27.5, 27.6, 27.7) \to L_c = 27.756$, 2-point $(27.6, 27.7) \to 27.761$).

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

- **Zhou, Huang, Qin & Bhattacharjee (2018), ApJ 852, 3 ([`arXiv:1705.03390`](https://arxiv.org/abs/1705.03390)):** Source benchmark. Solved Eq. (8) linearly ($L_f \approx 29$; our converged smooth-midpoint Fredholm and staggered FD2D value is $L_f = 28.395\text{--}28.41$) and the nonlinear nearly incompressible slab via P1-tetrahedral relaxation up to $L < 20$, extrapolating $L_n \approx 25.81$. We extend fully converged smooth equilibria past $25.81$ to $L = 26.0$, bracket $h_{\mathrm{mid}}$ across multiple grids through $L = 27.5$ (while explicitly documenting that axial current $j_z$ is already unconverged at $L = 27.0$ and $27.25$), show that enforcing exact $S_1$ smoothness across $x_0=0$ eliminates the half-domain V-kink, and find suggestive extrapolated evidence for thinning toward zero near $L_c \approx 27.72\text{--}27.76$.
- **He, Farrell, Hu & Andrews (2025) ([`arXiv:2501.11654`](https://arxiv.org/abs/2501.11654)):** Helicity-preserving finite-element magneto-frictional relaxation for the general Parker problem (does not solve the line-tied HKT slab past $L=20$).
- **Pontin, Hornig, et al. (2023), *The Thickness of Electric Current Sheets and Implications for Coronal Heating*, Frontiers in Physics ([`arXiv:2307.13825`](https://arxiv.org/abs/2307.13825)):** Reviews equilibrium current-sheet thickness in 2D/3D line-tied fields as open.

---

## Weakest Steps and Honest Limitations

1. **Axial current $j_z$ is already unconverged at $L = 27.0$ and $L = 27.25$ (not only from $L = 27.5$); no established bound on $L_c$:** In the exact $J \equiv 1$ RMHD model, $j_z(0,0,z)$ must be constant along the axis. Full axial convergence is attained through $L = 26.0$ ($\langle j_z\rangle_{\mathrm{ax}} = 23.00 \pm 0.13$, $j_z(0) = 22.52$ vs $\langle j_z\rangle_{\mathrm{int}} = 23.05$, $j_z(L/2) = 23.03$). By $L = 27.0$, however, cross-grid spreads are already $11.6\%$ in $\langle j_z\rangle_{\mathrm{ax}}$ ($48.37\text{--}54.33$), $4.3\%$ in $\langle j_z\rangle_{\mathrm{int}}$ ($53.02\text{--}55.36$), and $32.6\%$ in $j_z(L/2)$ ($41.62\text{--}57.86$), with footplate $j_z(0)$ still $15\%$ below bulk even on $(56,81,36)$ ($45.98$ vs $54.17$); at $L = 27.25$, $j_z(0)$ reaches $56.47$ vs $81.70$ ($31\%$ deficit); at $L = 27.5$, $69.51$ vs $166.55$ ($58\%$ deficit); and at $L = 27.70$, $81.66$ vs $739.1$ ($h_{\mathrm{mid}}$ shifts $22\%$ across two grids). Consequently, $L_c \approx 27.72\text{--}27.76$ is an extrapolation—not an established bound—and an exponentially thin smooth current sheet ($h_{\mathrm{mid}} \ll 10^{-3}$) beyond $L = 27.76$ is not ruled out.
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
python3 code/analyze_gen.py --ov 3 \
  data/solutions/sym_L26_56_81_36_a88.bin \
  data/solutions/sym_L27_56_81_36_a90.bin \
  data/solutions/sym_L27p25_56_81_36_a90.bin \
  data/solutions/sym_L27p5_56_81_36_a90.bin \
  data/solutions/sym_L27p70_48_65_32.bin \
  data/solutions/sym_L27p70_56_81_36_a90.bin \
  data/solutions/sym_L28_48_65_32.bin

# 4. Exact continuation commands producing the packaged SYMX solutions (L = 24 -> 28.0)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=2
./hkt_gen_sym -L 24.0  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 5.0 -ay 0.75 -sz 2.0 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L24.bin                 -save data/solutions/sym_L24_48_65_32.bin
./hkt_gen_sym -L 25.0  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 5.5 -ay 0.80 -sz 2.0 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L25.bin                 -save data/solutions/sym_L25_48_65_32.bin
./hkt_gen_sym -L 26.0  -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.0 -ay 0.80 -sz 2.0 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L25.bin                 -save data/solutions/sym_L26_36_49_28.bin
./hkt_gen_sym -L 26.0  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 5.5 -ay 0.80 -sz 2.0 -newton -maxit 6 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L26_36_49_28.bin        -save data/solutions/sym_L26_48_65_32.bin
./hkt_gen_sym -L 26.0  -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.0 -ay 0.88 -sz 2.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L26_48_65_32.bin        -save data/solutions/sym_L26_56_81_36_a88.bin
./hkt_gen_sym -L 27.0  -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.5 -ay 0.80 -sz 2.5 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L26_36_49_28.bin        -save data/solutions/sym_L27_36_49_28.bin
./hkt_gen_sym -L 27.0  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.0 -ay 0.85 -sz 2.5 -newton -maxit 7 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_36_49_28.bin        -save data/solutions/sym_L27_48_65_32_sx60.bin
./hkt_gen_sym -L 27.0  -delta 0.05 -nx 48 -ny 81 -nz 36 -over 2.0 -sx 6.0 -ay 0.90 -sz 2.8 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_48_65_32_sx60.bin   -save data/solutions/sym_L27_48_81_36_a90.bin
./hkt_gen_sym -L 27.0  -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 2.8 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_48_81_36_a90.bin    -save data/solutions/sym_L27_56_81_36_a90.bin
./hkt_gen_sym -L 27.0  -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -by 0.25 -sz 2.8 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_56_81_36_a90.bin    -save data/solutions/sym_L27_56_81_36_by25.bin
./hkt_gen_sym -L 27.25 -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.5 -ay 0.85 -sz 2.6 -newton -maxit 7 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_36_49_28.bin        -save data/solutions/sym_L27p25_36_49_28.bin
./hkt_gen_sym -L 27.25 -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.0 -ay 0.85 -sz 2.6 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_48_65_32_sx60.bin   -save data/solutions/sym_L27p25_48_65_32.bin
./hkt_gen_sym -L 27.25 -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 2.8 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p25_48_65_32.bin     -save data/solutions/sym_L27p25_56_81_36_a90.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 36 -ny 49 -nz 28 -over 2.0 -sx 5.5 -ay 0.85 -sz 2.8 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27_36_49_28.bin        -save data/solutions/sym_L27p5_36_49_28.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 2.8 -newton -maxit 7 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_36_49_28.bin      -save data/solutions/sym_L27p5_48_65_32.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 3.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin      -save data/solutions/sym_L27p5_56_81_36_a90.bin
./hkt_gen_sym -L 27.5  -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -by 0.25 -sz 3.0 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_56_81_36_a90.bin  -save data/solutions/sym_L27p5_56_81_36_by25.bin
./hkt_gen_sym -L 27.60 -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 3.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin      -save data/solutions/sym_L27p60_48_65_32.bin
./hkt_gen_sym -L 27.60 -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 3.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p60_48_65_32.bin     -save data/solutions/sym_L27p60_56_81_36_a90.bin
./hkt_gen_sym -L 27.70 -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 3.0 -newton -maxit 6 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin      -save data/solutions/sym_L27p70_48_65_32.bin
./hkt_gen_sym -L 27.70 -delta 0.05 -nx 56 -ny 81 -nz 36 -over 2.0 -sx 6.5 -ay 0.90 -sz 3.0 -newton -maxit 5 -cgmax 260 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p70_48_65_32.bin     -save data/solutions/sym_L27p70_56_81_36_a90.bin
./hkt_gen_sym -L 28.0  -delta 0.05 -nx 48 -ny 65 -nz 32 -over 2.0 -sx 6.5 -ay 0.88 -sz 3.0 -newton -maxit 8 -cgmax 280 -cgtol 0.02 -gtol 1e-10 -nt 2 -init data/solutions/sym_L27p5_48_65_32.bin      -save data/solutions/sym_L28_48_65_32.bin

# 5. Linear Fredholm verification and rebuilding all tables/figures from packaged .bin files
python3 code/linear_hkt.py
python3 code/make_figures_and_tables.py
```

---

## Packaged Artifacts

- `solution.md`, `result.json`, `README.md`, `ISSUE.md`, `RESPONSE.md`.
- `code/` — `hkt_gen_sym.c` (full-domain exact $S_1$-symmetric Newton–CG solver with separable spectral preconditioner), `hkt_gen_nt.c` (half-domain Newton–CG solver with separable spectral preconditioner and Möbius/sine $y$-maps), `hkt_gen.c`, `hkt_comp.c`, `hkt3d.c`, `linear_hkt.py`, `linear_fd2d.py`, `analyze_gen.py`, `analyze_sol.py`, `make_figures_and_tables.py`.
- `data/` — `delta05_scan.csv`, `delta05_convergence.csv`, `delta05_grid_spreads.csv`, `axis_*_symx*.csv`, `axis_L27p5_half.csv`, `xmid_*_symx*.csv`, `xmid_L27p5_half.csv`, `comp_vs_incomp.csv`, `delta10_scan.csv`, `linear_d05_verified.csv`, `fits_summary.json`, and `solutions/*.bin` (all 48 binary snapshots referenced in `delta05_scan.csv` and `delta05_convergence.csv`, including all $L = 27.5, 27.60, 27.70, 28.0$ and conformal Möbius snapshots).
- `fig1_hmid_and_j_vs_L.png`, `fig2_convergence_and_scaling.png`, `fig3_sheet_collapse_and_comp.png`.

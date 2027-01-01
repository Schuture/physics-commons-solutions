# PC-004826 — Diffusion-Region Dimensions and Reconnection Rates Across 3D Magnetic Geometries

**Claim:** Partial result (empirical power-law scaling fits at moderate, pre-fragmentation Lundquist numbers).

## 1. Scope and Summary of Findings

We address how diffusion-region dimensions $(L, w, d)$, peak current density $J_{\max}$, and reconnection voltage $\Phi_{\max} = \max|\int E_\parallel\,dl|$ depend on uniform resistivity $\eta$, plasma $\beta$, boundary driving speed $u_0$, driving duration $t$, magnetic Prandtl number $\mathrm{Pr}_m = \nu/\eta$, and field asymmetry $\alpha$ across three 3D magnetic geometries—an **inter-null separator**, a **3D null under spine–fan shear**, and a **guide-field quasi-separatrix layer (QSL)**—using a 3D compressible resistive–viscous Evans–Hawley constrained-transport (CT) MHD solver (`code/mhd3d_sep.cpp`), executing **34 driven 3D MHD simulations** across $32^3$, $48^3$, and $64^3$ stretched grids.

All runs lie in the **laminar, moderate-Lundquist-number regime** ($S_L = L/\eta \in [12, 1100]$, geometric inter-null Lundquist number $S_{2z_0} = 2z_0/\eta \in [70, 1120]$ for the separator), well below solar coronal values and the null-fragmentation threshold $S_{\mathrm{crit}} \sim 2\times 10^4$ noted in the problem statement, and evaluate a **fixed driving duration ($t = 2.5$)** rather than an asymptotic steady state.

### Headline quantitative results ($t = 2.5$, uniform $\eta$, $\mathrm{Pr}_m = 1$, $u_0 = 0.05$, $\beta = 0.1$)

All $(L, w, d)$ values below are computed from the **centroid-subtracted horizontal covariance** of the **single 6-connected current layer** with $|\mathbf{J}| \ge 0.5 J_{\max}$ containing the peak (Section 2).

| Scan / series | Grid ($N^3$) | Parameter range | $J_{\max}$ exponent [LOO] ($R^2$) | $\Phi_{\max}$ exponent [LOO] ($R^2$) | $\Phi_{\mathrm{sep}}$ exponent [LOO] ($R^2$) | $w$ exponent [LOO] ($R^2$) | $d$ exponent [LOO] ($R^2$) |
|---|---:|---|---|---|---|---|---|
| **Separator ($\eta$, all)** | $48^3$ | $\eta\in[0.00125,0.02]$ ($n=5$) | $-0.445$ $[-0.508,-0.384]$ ($0.9735$) | $+0.667$ $[+0.628,+0.718]$ ($0.9933$) | $+0.550$ $[+0.482,+0.617]$ ($0.9791$) | $+0.213$ $[+0.175,+0.251]$ ($0.9585$) | $+0.327$ $[+0.289,+0.357]$ ($0.9785$) |
| **Separator ($\eta\ge 0.0025$)** | $48^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.508$ $[-0.569,-0.448]$ ($0.9887$) | $+0.628$ $[+0.571,+0.692]$ ($0.9926$) | $+0.482$ $[+0.413,+0.548]$ ($0.9846$) | $+0.251$ $[+0.215,+0.284]$ ($0.9850$) | $+0.357$ $[+0.311,+0.423]$ ($0.9780$) |
| **Separator ($\eta$, all)** | $32^3$ | $\eta\in[0.00125,0.02]$ ($n=5$) | $-0.378$ $[-0.445,-0.309]$ ($0.9561$) | $+0.712$ $[+0.655,+0.775]$ ($0.9901$) | $+0.621$ $[+0.552,+0.694]$ ($0.9818$) | $+0.218$ $[+0.195,+0.236]$ ($0.9872$) | $+0.256$ $[+0.200,+0.321]$ ($0.9219$) |
| **Separator ($\eta\ge 0.0025$)** | $32^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.445$ $[-0.517,-0.374]$ ($0.9800$) | $+0.655$ $[+0.590,+0.726]$ ($0.9913$) | $+0.552$ $[+0.475,+0.628]$ ($0.9849$) | $+0.236$ $[+0.208,+0.263]$ ($0.9890$) | $+0.321$ $[+0.274,+0.383]$ ($0.9753$) |
| **Null spine–fan shear ($\eta$)** | $48^3$ | $\eta\in[0.0025,0.01]$ ($n=3$) | $-0.518$ $[-0.594,-0.442]$ ($0.9929$) | $+0.608$ $[+0.527,+0.689]$ ($0.9941$) | — | $+0.221$ $[+0.206,+0.235]$ ($0.9986$) | $+0.225$ $[+0.214,+0.237]$ ($0.9992$) |
| **Null spine–fan shear ($\eta$)** | $32^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.536$ $[-0.606,-0.463]$ ($0.9860$) | $+0.601$ $[+0.531,+0.674]$ ($0.9889$) | — | $+0.272$ $[+0.247,+0.303]$ ($0.9912$) | $+0.234$ $[+0.210,+0.252]$ ($0.9928$) |
| **QSL ($b_g=1$, $\eta$)** | $32^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.210$ $[-0.261,-0.145]$ ($0.9390$) | $+0.604$ $[+0.536,+0.674]$ ($0.9896$) | — | $+0.246$ $[+0.231,+0.299]$ ($0.9515$) | $+0.256$ $[+0.214,+0.356]$ ($0.6386$) |
| **Separator ($\beta\le 0.5$)** | $32^3$ | $\beta\in[0.05,0.5]$ ($n=4$) | $-0.200$ $[-0.241,-0.155]$ ($0.9586$) | $-0.157$ $[-0.187,-0.121]$ ($0.9586$) | $-0.231$ $[-0.275,-0.182]$ ($0.9628$) | $+0.065$ $[+0.037,+0.091]$ ($0.8566$) | $+0.141$ $[+0.045,+0.198]$ ($0.7445$) |
| **Separator ($u_0$)** | $32^3$ | $u_0\in[0.025,0.10]$ ($n=3$) | $+1.014$ $[+1.012,+1.015]$ ($1.0000$) | $+0.987$ $[+0.979,+0.994]$ ($1.0000$) | $+0.994$ $[+0.990,+0.997]$ ($1.0000$) | $+0.065$ $[+0.020,+0.110]$ ($0.8616$) | $-0.036$ $[-0.060,-0.013]$ ($0.8769$) |
| **Separator ($\alpha$, proper 3D nulls)** | $32^3$ | $\alpha\in[0.25,1.0]$ ($n=3$) | $+0.560$ $[+0.545,+0.574]$ ($0.9998$) | $+0.454$ $[+0.438,+0.470]$ ($0.9996$) | $+0.532$ $[+0.496,+0.568]$ ($0.9985$) | $-0.141$ $[-0.159,-0.123]$ ($0.9945$) | $-0.223$ $[-0.290,-0.156]$ ($0.9708$) |

*LOO = leave-one-out min/max slope range from dropping one point at a time. For separator $48^3$, the peak-plane local slice metrics give $w_{\mathrm{mid}}\propto\eta^{+0.226}$, $d_{\mathrm{mid}}\propto\eta^{+0.373}$, $w_{\mathrm{FWHM}}\propto\eta^{+0.240}$, and $d_{\mathrm{FWHM}}\propto\eta^{+0.360}$ ($n=5$); and $d_{\mathrm{mid}}\propto\eta^{+0.384}$, $d_{\mathrm{FWHM}}\propto\eta^{+0.383}$ for $\eta\ge 0.0025$ ($n=4$).*

Key physical takeaways:
1. **Isolated inter-null separator current layer with self-consistent rate scaling:** Driving the spine footpoints on $x=\pm L_x$ ($z\approx -z_0$) and $y=\pm L_y$ ($z\approx +z_0$) produces a single centered current ribbon strictly along the inter-null separator: **$100.0\%$** of the connected-layer current weight lies in $|z|<z_0=0.70$ across all five $48^3$ runs (constant length $L = 1.347$ across 26 grid planes vs $2z_0 = 1.40$, centroid $(0,0,0)$, peak $J_{\max}$ at the midplane $z\approx 0$, single midplane peak `pk = 1`). The inter-null voltage $\Phi_{\mathrm{sep}} = |\int_{-z_0}^{+z_0}\eta J_\parallel\,dl|$ accounts for **$73.6\text{--}100.0\%$** of the full-box maximum $\Phi_{\max}$ on $48^3$ (reaching **$100.0\%$** at $\eta=0.00125$, with the argmax seed of $\Phi_{\max}$ always within $\le 0.02$ of the separator axis) and obeys the Ohm's-law identity $\Phi_{\mathrm{sep}} \sim \eta J_{\max} L$ to within $0.005\text{--}0.010$ in exponent: measured $\Phi_{\mathrm{sep}}\propto \eta^{+0.550}$ ($n=5$) and $\eta^{+0.482}$ ($n=4$, $\eta\ge 0.0025$) vs $1 - 0.445 = +0.555$ and $1 - 0.508 = +0.492$.
2. **Geometry contrast in $J_{\max}(\eta)$ and layer dimensions $(w, d)$:** At matched $32^3$ ($\eta\in[0.0025, 0.02]$), current steepening is substantially stronger when a topological null or separator is present ($J_{\max}\propto\eta^{-0.536}$ for null spine–fan shear, $\eta^{-0.445}$ for the inter-null separator, steepening to $\eta^{-0.508}$ at $48^3$) than in the guide-field QSL ($J_{\max}\propto\eta^{-0.210}$), qualitatively reproducing the null-vs-QSL contrast of Effenberger & Craig (2016, `arXiv:1601.02044`). With centroid-subtracted single-component widths, all three geometries show positive thickness scaling with $\eta$: $d\propto\eta^{+0.321}$ (separator $32^3$; $+0.327\text{--}+0.357$ at $48^3$), $\eta^{+0.234}$ (null $32^3$), and $\eta^{+0.256}$ (QSL $32^3$, separating two symmetry-twin ridges at $\eta\le 0.005$).
3. **Strong compressible $\beta$-suppression of separator collapse and reconnection rate:** Unlike exterior fan-plane shear, genuine inter-null separator collapse compresses plasma into the current ribbon and is strongly opposed by gas pressure. Raising $\beta$ from $0.05\to 0.5$ ($10\times$, $32^3$, $\eta=0.005$, $100\%$ inter-null layer) reduces $J_{\max}$ by **$-37.0\%$** ($1.058\to 0.666$, exponent $-0.200$), $\Phi_{\max}$ by **$-30.8\%$** ($6.922\times 10^{-3}\to 4.788\times 10^{-3}$, exponent $-0.157$), and $\Phi_{\mathrm{sep}}$ by **$-41.4\%$** ($6.330\times 10^{-3}\to 3.711\times 10^{-3}$, exponent $-0.231$), while widening $d$ by **$+42.9\%$** ($0.169\to 0.242$). At $\beta = 2.0$, gas back-pressure further reduces the midplane separator peak $J_{\max,\mathrm{sep}}$ by **$-67.8\%$** ($0.340$) and $\Phi_{\mathrm{sep}}$ by **$-72.4\%$** ($1.750\times 10^{-3}$), to $4\%$ below the incoming spine-wave amplitude ($0.355$).
4. **Linear driving-speed scaling:** Over $u_0\in[0.025, 0.10]$ ($32^3$, $\eta=0.005$), the separator responds nearly linearly in amplitude—$J_{\max}\propto u_0^{+1.014}$, $\Phi_{\max}\propto u_0^{+0.987}$, $\Phi_{\mathrm{sep}}\propto u_0^{+0.994}$ ($R^2 = 1.0000$)—with constant length $L = 1.375$ and very slight thinning of thickness ($d\propto u_0^{-0.036}$, $d_{\mathrm{FWHM}}\propto u_0^{-0.132}$).
5. **Null/separator asymmetry $\alpha$ and magnetic Prandtl number $\mathrm{Pr}_m$:** Across proper 3D nulls ($\alpha = 0.25, 0.5, 1.0$, where the fan eigenvalue ratio is $\alpha/(2z_0) = 0.18, 0.36, 0.71$ and the separator transverse-to-guide ratio rises with $z_0+\alpha$), increasing $\alpha$ strengthens separator collapse dramatically: $J_{\max}$ rises **$+117.3\%$** ($0.662\to 0.986\to 1.438$, exponent $+0.560$), $\Phi_{\max}$ rises **$+87.6\%$** ($4.691\times 10^{-3}\to 8.800\times 10^{-3}$), $\Phi_{\mathrm{sep}}$ rises **$+109.1\%$** ($3.917\times 10^{-3}\to 8.190\times 10^{-3}$), and $d$ thins **$-26.6\%$** ($0.212\to 0.156$). At the degenerate limit $\alpha = 0$ (where one fan eigenvalue vanishes at each null), collapse is much weaker ($J_{\max,\mathrm{sep}} = 0.314$, $\Phi_{\mathrm{sep}} = 1.814\times 10^{-3}$). Raising $\mathrm{Pr}_m = \nu/\eta$ from $1\to 4$ ($\eta=0.005, \nu=0.02$) lowers $J_{\max}$ by $-20.8\%$, $\Phi_{\max}$ by $-13.9\%$, $\Phi_{\mathrm{sep}}$ by $-20.0\%$, and Ohmic heating $H_{\mathrm{ohm}}$ by only **$-5.6\%$** ($5.134\times 10^{-4}\to 4.846\times 10^{-4}$), while shifting the viscous heating fraction $f_v = H_{\mathrm{visc}}/(H_{\mathrm{ohm}}+H_{\mathrm{visc}})$ from $0.588$ to $0.735$.
6. **Temporal evolution ($t \le 4.0$):** In `sep32_long_t4`, the spine shear wave reaches the separator at $t\approx 1.0$ and pinches rapidly over $t\in[1.0, 2.5]$ ($d: 0.919\to 0.173$, $w: 0.954\to 0.228$). For $t\in[2.5, 4.0]$, the layer dimensions stabilize ($w = 0.224\text{--}0.244$, $d = 0.167\text{--}0.177$, $d_{\mathrm{FWHM}} = 0.221$ constant, `fin = 1.000`), while $J_{\max}$ ($\propto t^{+0.606}$, reaching $1.351$ at $t=4.0$) and $\Phi_{\mathrm{sep}}$ ($\propto t^{+0.518}$, reaching $7.626\times 10^{-3}$) continue growing slowly in the closed line-tied box.

---

## 2. Numerical Model, Separator Topology, and Diagnostics

### Governing equations & discretization (`code/mhd3d_sep.cpp`)
- **System:** 3D compressible resistive–viscous MHD ($\gamma=5/3$, uniform $\rho_0=1$, uniform $\eta$ and $\nu$, zero explicit numerical damping `num_damp=0.0`, central 2nd-order fluxes, Evans–Hawley staggered-face CT induction preserving $\nabla\cdot\mathbf{B}=0$ to $\le 9.15\times 10^{-14}$ across all 34 runs, RK2 Heun integration with advective + diffusive CFL).
- **Line-tied compact box:** $x\in[-1.2, 1.2]$, $y\in[-1.2, 1.2]$, $z\in[-1.35, 1.35]$, with $\sinh$-stretched clustering at the origin ($s_x=s_y=1.4, s_z=0.6$ at $32^3$, $\Delta x_{\min}=0.05521$; $s_x=s_y=1.6, s_z=0.6$ at $48^3$, $\Delta x_{\min}=0.03370$, and at $64^3$, $\Delta x_{\min}=0.02527$).
- **Potential background fields** (normalized so $B_{\mathrm{rms}}([-0.6,0.6]^3) = 1.0$ identically across all geometries; $p_0 = \frac{1}{2}\beta$):
  - **Separator (`sep`):** $\mathbf{B}_0 = B_0\big(x(z_0-z+\alpha),\; y(-z_0-z-\alpha),\; z^2-z_0^2-\tfrac{1}{2}(x^2+y^2)\big)$, with nulls at $(0,0,\pm z_0)$, $z_0=0.7$, inter-null separator length $2z_0 = 1.40$. Exact normalization: $B_0 = 1.57500$ ($\alpha=0$), $1.40363$ ($\alpha=0.25$), $1.25933$ ($\alpha=0.5$), $1.01135$ ($\alpha=1.0$).
    - **Exact null/fan/spine topology:** Computing $\nabla\mathbf{B}_0$ at the two nulls shows that for $\alpha > 0$:
      - Upper null $(0,0,+z_0)$ has eigenvalues $(\lambda_x, \lambda_y, \lambda_z) = B_0(\alpha,\; -2z_0-\alpha,\; +2z_0)$, so its **spine lies along $y$** and its **fan plane is $y=0$ ($xz$-plane)**.
      - Lower null $(0,0,-z_0)$ has eigenvalues $B_0(2z_0+\alpha,\; -\alpha,\; -2z_0)$, so its **spine lies along $x$** and its **fan plane is $x=0$ ($yz$-plane)**.
      - Between the nulls ($|z| < z_0$), the $z$-axis is the intersection of the two fan planes $x=0$ and $y=0$ (the **separator**), with $B_z < 0$. Beyond each null ($|z| > z_0$), the $z$-axis lies in that null's **fan plane**, *not* on its spine.
  - **3D null (`null`):** $\mathbf{B}_0 = B_0(x,\, y,\, -2z)$ ($B_0 = 1.17999$), spine along $z$, fan in $z=0$.
  - **Guide-field QSL (`qsl`):** $\mathbf{B}_0 = B_0(y,\, x,\, b_g)$ with $b_g = 1.0$ ($B_0 = 0.89824$).

### Why side-wall spine driving (`mode=driven_side`) forms a genuine separator layer (and audit of the earlier $z=\pm L_z$ driving)
- **Diagnostic audit of the earlier $z=\pm L_z$ separator setup (`mode=driven`):** Field-line tracing in $\mathbf{B}_0$ shows that every field line starting on the top/bottom walls $z = \pm 1.35$ exits through the side walls ($y = \pm 1.2$ at $z\in[0.88, 1.30]$ for $+L_z$; $x = \pm 1.2$ at $z\in[-1.30, -0.88]$ for $-L_z$) without ever entering $|z| < z_0 = 0.70$. Consequently, shearing $z = \pm L_z$ drove the exterior fan plane of the lower null ($x=0$, $z\in[-1.35, -0.70]$), not the separator: rerunning the earlier $z=\pm L_z$ setup with the fixed diagnostic confirms that only **$10.8\text{--}18.6\%$** of the above-half current weight lies in $|z| < 0.70$ across $32^3$ ($\eta=0.02\to 0.00125$; $9.7\%$ at $48^3$, $\eta=0.005$), with peak current outside the nulls at $z=-0.772$ ($32^3$) and $z=-0.729$ ($48^3$), and centroid subtraction alone shifts $d$ from $0.184\to 0.130$ ($32^3$, $\eta=0.005$), $0.173\to 0.123$ ($48^3$, $\eta=0.005$), and the $32^3$ 5-point $d$-exponent from $0.146\to 0.231$.
- **Revised separator boundary driving (`mode=driven_side`):** Field-line tracing shows that all field lines passing through the inter-null separator ($|z| < z_0$) enter from the side walls **$y = \pm L_y$** around the upper null's spine ($x\approx 0, z\approx +z_0$) and exit through **$x = \pm L_x$** around the lower null's spine ($y\approx 0, z\approx -z_0$). We therefore apply symmetric tangential spine-shearing flows on the four side walls (leaving $z=\pm L_z$ stationary):
  $$u_y(\pm L_x, y, z, t) = \pm u_0 \tanh\!\left(\frac{t}{0.5}\right)\exp\!\left(-\frac{y^2+(z+z_0)^2}{r_d^2}\right)\cos^2\!\left(\frac{\pi y}{2L_y}\right)\cos^2\!\left(\frac{\pi z}{2L_z}\right),$$
  $$u_x(x, \pm L_y, z, t) = \pm u_0 \tanh\!\left(\frac{t}{0.5}\right)\exp\!\left(-\frac{x^2+(z-z_0)^2}{r_d^2}\right)\cos^2\!\left(\frac{\pi x}{2L_x}\right)\cos^2\!\left(\frac{\pi z}{2L_z}\right),$$
  with $r_d = 0.55$, exact CT line-tied wall electric fields ($E_z = u_y B_x$ on $x=\pm L_x$, $E_z = -u_x B_y$ on $y=\pm L_y$), and corresponding boundary Poynting and viscous work accounting. All four walls constructively inject $E_z > 0$ along the separator with exact $180^\circ$ symmetry about the line $(x=y, z=0)$, producing a classic twisted-ribbon current sheet centered at $(0,0,0)$ strictly between the two nulls (rotating from $\approx 10^\circ$ near $z=-0.52$ through $+45^\circ$ at $z=0$ to $\approx 80^\circ$ near $z=+0.52$, with $J_z \approx |\mathbf{J}|$ along the axis).
- **Null and QSL boundary driving (`mode=driven`):** Unchanged from the earlier setup—smooth odd-in-$z$ shear at $z=\pm L_z$ with $(u_x, u_y) = (A, 0)$ for `null` (spine–fan shearing) and $(u_x, u_y) = (A, -0.25A)$ for `qsl`.

### Centroid-subtracted single-layer diagnostics (`compute_diagnostics` in `code/mhd3d_sep.cpp`)
- **Single connected layer isolation & centroid subtraction:** We locate the global maximum $J_{\max}$ at $(i_m, j_m, k_m)$, threshold $|\mathbf{J}| \ge 0.5 J_{\max}$, and extract the **single 6-connected component $C$ containing the peak** via breadth-first search. Over cells $(i,j,k)\in C$ with weights $w_{ijk} = |\mathbf{J}_{ijk}|\Delta x_i\Delta y_j\Delta z_k$ ($W = \sum_C w_{ijk}$), we compute the exact weighted centroid $(\bar{x}, \bar{y}, \bar{z}) = W^{-1}\sum_C w_{ijk}(x_i, y_j, z_k)$ and the **centered** horizontal covariance matrix
  $$\Sigma_{xx} = \frac{1}{W}\sum_C w_{ijk}(x_i - \bar{x})^2,\quad \Sigma_{yy} = \frac{1}{W}\sum_C w_{ijk}(y_j - \bar{y})^2,\quad \Sigma_{xy} = \frac{1}{W}\sum_C w_{ijk}(x_i - \bar{x})(y_j - \bar{y}),$$
  with principal widths $w = 2\sqrt{3\lambda_{\max}}$, $d = 2\sqrt{3\lambda_{\min}}$ (exact full side lengths for a uniform rectangle) and vertical span $L = z_{\max}(C) - z_{\min}(C)$.
- **Peak-plane local widths and slice FWHM:** Because the separator layer is a twisted 3D ribbon whose 3D $xy$-projection blends rotated cross-sections, we also compute the centroid-subtracted 2D covariance widths $(w_{\mathrm{mid}}, d_{\mathrm{mid}})$ and ray-marched FWHM $(w_{\mathrm{FWHM}}, d_{\mathrm{FWHM}})$ in the peak slice $k_0 = k_m$ restricted to $C \cap \{k = k_0\}$ (fixing the uncentered slice-orientation bug as well), plus $L_{\mathrm{FWHM}}$ through $(x_{\mathrm{peak}}, y_{\mathrm{peak}}, z)$.
- **Effect across all three geometries:**
  - **Separator (`driven_side`):** Isolates the single inter-null ribbon ($100.0\%$ weight in $|z|<0.70$, centroid $(0,0,0)$) cleanly from small disconnected wall-shearing patches (`n_comp = 1` at $\alpha=1.0$, `5–9` at $\alpha=0.5$ where `frac_cc_wt = 0.59–0.74`).
  - **Null (`driven`):** Single centered horizontal fan sheet (`n_comp = 1`, `frac_cc_wt = 1.000`, centroid $(0,0,0)$ on all four runs), so centroid subtraction leaves $(w, d)$ unchanged; $L = 0.080\text{--}0.239$ is the cross-fan thickness quantized to $2\text{--}4$ grid planes while $(w, d)$ are the in-fan horizontal extents.
  - **QSL (`driven`):** At $\eta \le 0.005$, two mirror-symmetric current ridges form (`frac_cc_wt = 0.482, 0.489`, centroids $(+0.123, +0.171, +0.499)$ and $(-0.094, -0.199, +0.556)$). Isolating one connected ridge and subtracting its centroid drops $d$ at $\eta=0.005$ from $0.761$ (both ridges averaged) to **$0.358$** ($d_{\mathrm{mid}} = 0.193$), restoring positive resistivity scaling ($w\propto\eta^{+0.246}$, $d\propto\eta^{+0.256}$, $d_{\mathrm{mid}}\propto\eta^{+0.589}$) in place of the earlier unphysical $d\propto\eta^{-0.042}$. At $\eta \ge 0.01$, diffusive broadening merges the two ridges (`frac_cc_wt = 0.81\text{--}0.95`) and shifts the peak toward the driven upper wall ($z = +1.21$).
- **Reconnection voltage (`compute_phi_max` / `trace_phi_seed`):** Bidirectional RK4 field-line tracing (`ds = 0.5*dmin`, `phi += epar * ds` on both legs, with explicit field-reversal stops `b_curr · b_prev < 0` and `k1 · k4 < 0` at nulls) over a $21\times 21$ coarse seed grid ($|x_0, y_0| \le 0.84$) plus two $15\times 15$ zoom grids around the coarse argmax and around $(0,0)$. We also record the argmax seed $(x_{b,\Phi}, y_{b,\Phi})$: on all 22 separator runs it lies at $|x_{b,\Phi}|, |y_{b,\Phi}| \le 0.02$, confirming that the $\Phi_{\max}$ field line threads the core of the inter-null separator layer, while $\Phi_{\mathrm{sep}}$ evaluates the exact $(0,0,z)$ separator axis terminating at the two nulls.

### Self-tests on the revised `code/mhd3d_sep.cpp`
- **Hydrostatic potential equilibrium (`--mode eq --geom sep`, $16^3$, $\eta=\nu=0$, $t=0.5$):** $E_B = 30.399714 \to 30.399714$, $E_K = 0$, $J_{\max} = 0$, $\nabla\cdot\mathbf{B} = 0$, $|\Delta E_{\mathrm{tot}}/E_0| = 0$.
- **Standing Alfvén wave (`--mode alfven`, $16\times 16\times 32$, $\eta=\nu=0$, $t=2.0$, 1 period):** $E_K = 5.00000\times 10^{-7}\to 4.99208\times 10^{-7}$ ($-0.16\%$), $|\Delta E_{\mathrm{tot}}/E_0| = 4.49\times 10^{-12}$, $\nabla\cdot\mathbf{B} = 4.34\times 10^{-17}$.
- **Synthetic unit test of centroid-subtracted single-component $(w, d)$** (64³ grid): on an off-axis tilted uniform bar ($w_0=0.600, d_0=0.200$ centered at $(0.35, -0.25)$, angle $30^\circ$), uncentered moments fail ($w=1.520, d=0.554$) while centered covariance recovers **$w=0.605, d=0.200$**; on two disconnected bars ($w_0=0.400, d_0=0.160$ at $(\pm 0.4, \pm 0.4)$), all-cell covariance fails ($w=1.996, d=0.311$) while single-component centered covariance recovers **$w=0.411, d=0.145$**.
- **Output-cadence check ($32^3$, $\eta=0.005$):** `sep32_e0.005` (`dt_out=0.5`) and `sep32_long_t4` (`dt_out=0.25`) agree to $0.08\%$ at $t=2.5$ ($J_{\max} = 0.9856$ vs $0.9864$, $\Phi_{\max} = 6.497\times 10^{-3}$ vs $6.502\times 10^{-3}$, $w=0.2279$ vs $0.2279$, $d=0.1733$ vs $0.1733$).
- **Quadrature & 3D-covariance checks ($32^3$, $\eta=0.005$):** Comparing the default 1st-order Euler quadrature at `ds = 0.5*dmin` against 4th-order RK4 quadrature at `ds = 0.1*dmin` bounds the `trace_phi_seed` quadrature error to **$+0.65\%$** on separator $\Phi_{\mathrm{sep}}$, **$+1.27\%$** on separator $\Phi_{\max}$, **$+0.73\%$** on null $\Phi_{\max}$, and **$+0.29\%$** on QSL $\Phi_{\max}$. Full $3\times 3$ centroid-subtracted covariance on `mainCC` confirms: on the separator, the major 3D eigenvector aligns identically with the $z$-axis ($|e_{1,z}| = 1.000$) and $(w_3, d_3) = (0.2279, 0.1733)$ matches horizontal $(w, d)$ to all four decimals ($L_3 = 1.160$); on the null, the minor eigenvector is the cross-fan normal ($|e_{3,z}| = 0.975$, $d_3 = 0.122$) while $(L_3, w_3) = (0.7465, 0.3138)$ matches $(w, d) = (0.7465, 0.3072)$; and on the tilted QSL ridge ($|e_{1,z}| = 0.985, |e_{3,z}| = 0.127$), true 3D perpendicular thickness is $d_3 = 0.2755$ (between horizontal $d = 0.3577$ and slice $d_{\mathrm{mid}} = 0.1928$).

---

## 3. Grid Convergence and Energy Budget

At the reference inter-null separator point (`mode=driven_side`, $\eta=\nu=0.005$, $\beta=0.1$, $u_0=0.05$, $\alpha=0.5$, $t=2.5$):

| Grid | $s_x=s_y$ | $\Delta x_{\min}$ | $J_{\max}$ | $\Phi_{\max}$ | $\Phi_{\mathrm{sep}}$ | $L$ | $w$ | $d$ | $d_{\mathrm{FWHM}}$ | `fin` | $d/\Delta x_{\min}$ | $\Delta E_{\mathrm{rel}}$ | $\Delta E - W_{\mathrm{bndy}}$ | $H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ | $\max|\nabla\cdot\mathbf{B}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $32^3$ | $1.4$ | $0.05521$ | $0.9856$ | $6.497\times 10^{-3}$ | $5.807\times 10^{-3}$ | $1.375$ | $0.2279$ | $0.1733$ | $0.2208$ | $100.0\%$ | $3.14$ | $1.44\times 10^{-4}$ | $4.564\times 10^{-3}$ | $1.245\times 10^{-3}$ | $1.76\times 10^{-14}$ |
| $48^3$ | $1.6$ | $0.03370$ | $1.0350$ | $6.787\times 10^{-3}$ | $6.224\times 10^{-3}$ | $1.347$ | $0.2130$ | $0.1606$ | $0.2022$ | $100.0\%$ | $4.77$ | $7.74\times 10^{-5}$ | $2.460\times 10^{-3}$ | $1.079\times 10^{-3}$ | $4.33\times 10^{-14}$ |
| $64^3$ | $1.6$ | $0.02527$ | $1.0326$ | $6.855\times 10^{-3}$ | $6.283\times 10^{-3}$ | $1.417$ | $0.2004$ | $0.1603$ | $0.1895$ | $99.8\%$ | $6.34$ | $4.39\times 10^{-5}$ | $1.394\times 10^{-3}$ | $9.720\times 10^{-4}$ | $7.14\times 10^{-14}$ |

- **$32^3 \to 48^3$ changes** (stretching $s_x=s_y: 1.4\to 1.6$): $J_{\max}$ $+5.01\%$, $\Phi_{\max}$ $+4.46\%$, $\Phi_{\mathrm{sep}}$ $+7.18\%$, $w$ $-6.51\%$, $d$ $-7.34\%$.
- **$48^3 \to 64^3$ changes** (identical stretching $s_x=s_y=1.6, s_z=0.6$): $J_{\max}$ **$-0.23\%$**, $\Phi_{\max}$ **$+1.01\%$**, $\Phi_{\mathrm{sep}}$ **$+0.95\%$**, $d$ **$-0.21\%$**, $w$ **$-5.95\%$**, $L$ $+5.17\%$ ($1.347\to 1.417$, reflecting one extra grid plane at $z=\pm 0.709$ just straddling $z_0=\pm 0.70$, leaving `fin = 99.8%` inside $|z|<0.70$). All five $48^3$ runs resolve the layer thickness with $d/\Delta x_{\min}\in[3.42, 8.56]$ cells.
- **Energy-budget staggering residual:** The residual $\Delta E_{\mathrm{tot}} - W_{\mathrm{bndy}}$ (arising from cell-centered boundary viscous stress, cell-centered $E_B$, and non-conservative $\mathbf{J}_c\times\mathbf{B}_{cc}$ Lorentz force) shrinks by **$43.3\%$** from $48^3\to 64^3$ ($2.460\times 10^{-3}\to 1.394\times 10^{-3}$; $\Delta E_{\mathrm{rel}}: 7.74\times 10^{-5}\to 4.39\times 10^{-5}$ relative to $E_{\mathrm{tot}}(0)=31.79$).

### Cross-geometry $32^3 \to 48^3$ convergence checks at $\eta=\nu=0.005, \beta=0.1, u_0=0.05$ ($t=2.5$)

| Geometry / Grid | $\Delta x_{\min}$ | $J_{\max}$ | $\Phi_{\max}$ | $L$ (`nz`) | $w$ | $d$ | $d_{\mathrm{FWHM}}$ | `fcc` | $\Delta E_{\mathrm{rel}}$ | $\Delta E - W_{\mathrm{bndy}}$ | $H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ | $\max|\nabla\cdot\mathbf{B}|$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `null32_e0.005` ($32^3$) | $0.05521$ | $1.5759$ | $4.448\times 10^{-3}$ | $0.080$ (2) | $0.7465$ | $0.3072$ | $0.3036$ | $1.000$ | $2.09\times 10^{-4}$ | $7.898\times 10^{-3}$ | $2.042\times 10^{-3}$ | $3.01\times 10^{-14}$ |
| `null48_e0.005` ($48^3$) | $0.03370$ | $1.8245$ | $5.400\times 10^{-3}$ | $0.159$ (4) | $0.7582$ | $0.3083$ | $0.2949$ | $1.000$ | $8.49\times 10^{-5}$ | $3.214\times 10^{-3}$ | $1.736\times 10^{-3}$ | $8.70\times 10^{-14}$ |
| `qsl32_e0.005` ($32^3$) | $0.05521$ | $0.3024$ | $3.042\times 10^{-3}$ | $2.160$ (27) | $0.7301$ | $0.3577$ | $0.3036$ | $0.489$ | $2.40\times 10^{-5}$ | $3.226\times 10^{-4}$ | $4.243\times 10^{-4}$ | $8.80\times 10^{-15}$ |
| `qsl48_e0.005` ($48^3$) | $0.03370$ | $0.3149$ | $3.311\times 10^{-3}$ | $2.335$ (43) | $0.7316$ | $0.3627$ | $0.2865$ | $0.490$ | $9.29\times 10^{-6}$ | $1.250\times 10^{-4}$ | $4.199\times 10^{-4}$ | $2.01\times 10^{-14}$ |

- **Null ($32^3\to 48^3$):** In-fan single-layer widths are already tightly converged ($w$ $+1.56\%$, $d$ $+0.35\%$, $d_{\mathrm{FWHM}}$ $-2.87\%$) and $\Delta E - W_{\mathrm{bndy}}$ drops $-59.3\%$, while resolving the thin cross-fan sheet from 2 to 4 $z$-planes ($L: 0.080\to 0.159$) raises $J_{\max}$ by $+15.77\%$ and $\Phi_{\max}$ by $+21.40\%$. Crucially, a 3-point $48^3$ null $\eta$-scan ($\eta\in\{0.01, 0.005, 0.0025\}$) confirms that the scaling exponents hold closely ($J_{\max}\propto\eta^{-0.518}$ vs $-0.536$, $\Phi_{\max}\propto\eta^{+0.608}$ vs $+0.601$, $d\propto\eta^{+0.225}$ vs $+0.234$, $w\propto\eta^{+0.221}$ vs $+0.272$).
- **QSL ($32^3\to 48^3$):** Centroid-subtracted single-ridge widths converge tightly ($w$ $+0.19\%$, $d$ $+1.41\%$, $d_{\mathrm{mid}}$ $-3.36\%$), `frac_cc_wt` holds at $0.489\to 0.490$ (confirming the two-ridge structure is physical, not a $32^3$ artifact), $J_{\max}$ shifts $+4.14\%$, $\Phi_{\max}$ $+8.84\%$, $H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ $-1.0\%$, and $\Delta E - W_{\mathrm{bndy}}$ shrinks $-61.3\%$.

---

## 4. Complete Run Summary ($t = 2.5$)

Full per-run time series and metadata are in `data/runs/` and the compiled table is `data/master_summary.csv`.

| Tag | $N^3$ | $\eta$ | $\nu$ | $\beta$ | $u_0$ | $\alpha$ | $J_{\max}$ | $\Phi_{\max}$ | $\Phi_{\mathrm{sep}}$ | $(L, w, d)$ | $d_{\mathrm{FWHM}}$ | `fin` | `pk` | $S_L$ | $d/\Delta x_{\min}$ | $f_v$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `sep48_e0.02` | $48^3$ | 0.02 | 0.02 | 0.1 | 0.05 | 0.5 | 0.470 | $1.499\times 10^{-2}$ | $1.104\times 10^{-2}$ | (1.347, 0.316, 0.288) | 0.371 | 100.0% | 1 | 67 | 8.56 | 0.563 |
| `sep48_e0.01` | $48^3$ | 0.01 | 0.01 | 0.1 | 0.05 | 0.5 | 0.725 | $1.065\times 10^{-2}$ | $8.648\times 10^{-3}$ | (1.347, 0.251, 0.214) | 0.270 | 100.0% | 1 | 135 | 6.35 | 0.545 |
| `sep48_e0.005` | $48^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 1.035 | $6.787\times 10^{-3}$ | $6.224\times 10^{-3}$ | (1.347, 0.213, 0.161) | 0.202 | 100.0% | 1 | 269 | 4.77 | 0.512 |
| `sep48_e0.0025` | $48^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | 0.5 | 1.349 | $4.082\times 10^{-3}$ | $4.048\times 10^{-3}$ | (1.347, 0.187, 0.139) | 0.169 | 100.0% | 1 | 539 | 4.13 | 0.476 |
| `sep48_e0.00125` | $48^3$ | 0.00125 | 0.00125 | 0.1 | 0.05 | 0.5 | 1.611 | $2.400\times 10^{-3}$ | $2.400\times 10^{-3}$ | (1.347, 0.175, 0.115) | 0.135 | 100.0% | 1 | 1078 | 3.42 | 0.444 |
| `sep64_e0.005` | $64^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 1.033 | $6.855\times 10^{-3}$ | $6.283\times 10^{-3}$ | (1.417, 0.200, 0.160) | 0.190 | 99.8% | 1 | 283 | 6.34 | 0.444 |
| `sep32_e0.02` | $32^3$ | 0.02 | 0.02 | 0.1 | 0.05 | 0.5 | 0.482 | $1.472\times 10^{-2}$ | $1.122\times 10^{-2}$ | (1.209, 0.328, 0.295) | 0.386 | 100.0% | 1 | 60 | 5.34 | 0.645 |
| `sep32_e0.01` | $32^3$ | 0.01 | 0.01 | 0.1 | 0.05 | 0.5 | 0.723 | $1.035\times 10^{-2}$ | $8.509\times 10^{-3}$ | (1.375, 0.268, 0.224) | 0.276 | 100.0% | 1 | 138 | 4.05 | 0.626 |
| `sep32_e0.005` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 0.986 | $6.497\times 10^{-3}$ | $5.807\times 10^{-3}$ | (1.375, 0.228, 0.173) | 0.221 | 100.0% | 1 | 275 | 3.14 | 0.588 |
| `sep32_e0.0025` | $32^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | 0.5 | 1.215 | $3.782\times 10^{-3}$ | $3.563\times 10^{-3}$ | (1.375, 0.201, 0.153) | 0.193 | 100.0% | 1 | 550 | 2.77 | 0.548 |
| `sep32_e0.00125` | $32^3$ | 0.00125 | 0.00125 | 0.1 | 0.05 | 0.5 | 1.377 | $2.067\times 10^{-3}$ | $2.016\times 10^{-3}$ | (1.375, 0.178, 0.147) | 0.179 | 100.0% | 1 | 1100 | 2.66 | 0.516 |
| `sep32_b0.05` | $32^3$ | 0.005 | 0.005 | 0.05 | 0.05 | 0.5 | 1.058 | $6.922\times 10^{-3}$ | $6.330\times 10^{-3}$ | (1.375, 0.228, 0.169) | 0.221 | 100.0% | 1 | 275 | 3.06 | 0.576 |
| `sep32_b0.25` | $32^3$ | 0.005 | 0.005 | 0.25 | 0.05 | 0.5 | 0.826 | $5.709\times 10^{-3}$ | $4.739\times 10^{-3}$ | (1.209, 0.241, 0.182) | 0.248 | 100.0% | 1 | 242 | 3.29 | 0.601 |
| `sep32_b0.5` | $32^3$ | 0.005 | 0.005 | 0.5 | 0.05 | 0.5 | 0.666 | $4.788\times 10^{-3}$ | $3.711\times 10^{-3}$ | (1.209, 0.265, 0.242) | 0.276 | 100.0% | 1 | 242 | 4.38 | 0.603 |
| `sep32_b2.0` | $32^3$ | 0.005 | 0.005 | 2 | 0.05 | 0.5 | 0.355 (0.340*) | $3.071\times 10^{-3}$ | $1.750\times 10^{-3}$ | (0.832, 0.547, 0.411) | 0.166 | 68.3% | 2 | 166 | 7.44 | 0.556 |
| `sep32_u0.025` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.025 | 0.5 | 0.489 | $3.263\times 10^{-3}$ | $2.909\times 10^{-3}$ | (1.375, 0.225, 0.175) | 0.248 | 100.0% | 1 | 275 | 3.17 | 0.586 |
| `sep32_u0.10` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.1 | 0.5 | 1.992 | $1.281\times 10^{-2}$ | $1.154\times 10^{-2}$ | (1.375, 0.246, 0.166) | 0.207 | 100.0% | 1 | 275 | 3.01 | 0.593 |
| `sep32_a0.0` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0 | 0.431 (0.314*) | $2.687\times 10^{-3}$ | $1.814\times 10^{-3}$ | (0.492, 0.741, 0.405) | 0.207 | 88.2% | 2 | 98 | 7.33 | 0.519 |
| `sep32_a0.25` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.25 | 0.662 | $4.691\times 10^{-3}$ | $3.917\times 10^{-3}$ | (1.375, 0.248, 0.212) | 0.248 | 100.0% | 1 | 275 | 3.84 | 0.554 |
| `sep32_a1.0` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 1 | 1.438 | $8.800\times 10^{-3}$ | $8.190\times 10^{-3}$ | (1.209, 0.204, 0.156) | 0.193 | 100.0% | 1 | 242 | 2.82 | 0.581 |
| `sep32_prm4` | $32^3$ | 0.005 | 0.02 | 0.1 | 0.05 | 0.5 | 0.781 | $5.596\times 10^{-3}$ | $4.647\times 10^{-3}$ | (1.375, 0.271, 0.222) | 0.276 | 100.0% | 1 | 275 | 4.02 | 0.735 |
| `null32_e0.02` | $32^3$ | 0.02 | 0.02 | 0.1 | 0.05 | — | 0.680 | $9.293\times 10^{-3}$ | $1.043\times 10^{-14}$ | (0.239, 1.051, 0.436) | 0.483 | — | 1 | 12 | 7.89 | 0.569 |
| `null32_e0.01` | $32^3$ | 0.01 | 0.01 | 0.1 | 0.05 | — | 1.093 | $6.791\times 10^{-3}$ | $1.601\times 10^{-19}$ | (0.239, 0.911, 0.356) | 0.373 | — | 2 | 24 | 6.46 | 0.557 |
| `null32_e0.005` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | — | 1.576 | $4.448\times 10^{-3}$ | $2.158\times 10^{-19}$ | (0.080, 0.747, 0.307) | 0.304 | — | 2 | 16 | 5.56 | 0.534 |
| `null32_e0.0025` | $32^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | — | 2.077 | $2.669\times 10^{-3}$ | $1.482\times 10^{-20}$ | (0.080, 0.599, 0.266) | 0.248 | — | 2 | 32 | 4.83 | 0.508 |
| `null48_e0.01` | $48^3$ | 0.01 | 0.01 | 0.1 | 0.05 | — | 1.209 | $7.782\times 10^{-3}$ | $1.461\times 10^{-14}$ | (0.159, 0.893, 0.358) | 0.379 | — | 2 | 16 | 10.61 | 0.454 |
| `null48_e0.005` | $48^3$ | 0.005 | 0.005 | 0.1 | 0.05 | — | 1.825 | $5.400\times 10^{-3}$ | $2.559\times 10^{-14}$ | (0.159, 0.758, 0.308) | 0.295 | — | 2 | 32 | 9.15 | 0.432 |
| `null48_e0.0025` | $48^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | — | 2.478 | $3.350\times 10^{-3}$ | $3.462\times 10^{-15}$ | (0.159, 0.657, 0.262) | 0.236 | — | 2 | 64 | 7.76 | 0.412 |
| `qsl32_e0.02` | $32^3$ | 0.02 | 0.02 | 0.1 | 0.05 | — | 0.247 | $6.396\times 10^{-3}$ | $6.419\times 10^{-4}$ | (1.184, 1.106, 0.580) | 0.649 | — | 2 | 59 | 10.51 | 0.478 |
| `qsl32_e0.01` | $32^3$ | 0.01 | 0.01 | 0.1 | 0.05 | — | 0.269 | $4.643\times 10^{-3}$ | $5.637\times 10^{-4}$ | (2.160, 0.959, 0.637) | 0.676 | — | 2 | 216 | 11.54 | 0.463 |
| `qsl32_e0.005` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | — | 0.302 | $3.042\times 10^{-3}$ | $4.354\times 10^{-4}$ | (2.160, 0.730, 0.358) | 0.304 | — | 2 | 432 | 6.48 | 0.453 |
| `qsl32_e0.0025` | $32^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | — | 0.386 | $1.823\times 10^{-3}$ | $2.900\times 10^{-4}$ | (2.075, 0.686, 0.389) | 0.290 | — | 2 | 830 | 7.05 | 0.445 |
| `qsl48_e0.005` | $48^3$ | 0.005 | 0.005 | 0.1 | 0.05 | — | 0.315 | $3.311\times 10^{-3}$ | $5.238\times 10^{-4}$ | (2.335, 0.732, 0.363) | 0.287 | — | 2 | 467 | 10.76 | 0.416 |
| `sep32_long_t4`‡ | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 0.986 | $6.502\times 10^{-3}$ | $5.811\times 10^{-3}$ | (1.375, 0.228, 0.173) | 0.221 | 100.0% | 1 | 275 | 3.14 | 0.588 |

*`fin` = fraction of the single connected layer's current weight lying between the nulls ($|z| < z_0 = 0.70$). `*` denotes the midplane inter-null separator peak $J_{\max,\mathrm{sep}}$ on the two extreme runs (`sep32_b2.0`, `sep32_a0.0`) where suppressed midplane collapse falls slightly below the incoming spine shear wave; on all other 20 separator runs $J_{\max} = J_{\max,\mathrm{sep}}$ identically. `‡` denotes the $t=2.502$ snapshot of `sep32_long_t4`; at $t=4.000$, it reaches $J_{\max}=1.351$, $\Phi_{\max}=8.856\times 10^{-3}$, $\Phi_{\mathrm{sep}}=7.626\times 10^{-3}$, $(L, w, d) = (1.209, 0.244, 0.176)$, $d_{\mathrm{FWHM}}=0.221$, `fin = 100.0%`, `divB_max = 4.92e-14`.*

---

## 5. Figures

1. **`fig1_eta_scaling_geoms.png`** — Peak current density $J_{\max}(\eta)$ and reconnection voltage $\Phi_{\max}(\eta)$ (with separator inter-null $\Phi_{\mathrm{sep}}(\eta)$ overlaid) across the inter-null separator ($48^3, 32^3$), null spine–fan shear ($32^3$), and guide-field QSL ($32^3$), compared to $\eta^{-0.50}$ / $\eta^{+0.50}$ Sweet–Parker slopes and the $\eta^{-0.86}$ null slope from Effenberger & Craig (2016).
2. **`fig2_dimensions_and_conv.png`** — (a) Inter-null separator connected-component centroid-subtracted $(L, w, d)$ and midplane $d_{\mathrm{FWHM}}$ vs $\eta$ at $48^3$ compared to $2z_0 = 1.40$ and $\Delta x_{\min}=0.034$; (b) centroid-subtracted single-component $(w, d)$ vs $\eta$ for all three geometries at $32^3$; (c) $32^3\to 48^3\to 64^3$ separator grid convergence of $J_{\max}$, $\Phi_{\max}$, $\Phi_{\mathrm{sep}}$, $w$, and $d$ at $\eta=\nu=0.005$.
3. **`fig3_params_and_duration.png`** — Separator response at $32^3, \eta=0.005$ to (a) plasma $\beta \in [0.05, 2.0]$, (b) driving speed $u_0 \in [0.025, 0.10]$, (c) null/separator asymmetry $\alpha \in [0.0, 1.0]$, and (d) driving duration $t \le 4.0$.

---

## 6. Comparison to Literature

- **Effenberger & Craig (2016), *Solar Physics*, [`arXiv:1601.02044`](https://arxiv.org/abs/1601.02044):** Using PLUTO on a stretched grid with $\nu=\eta\in[10^{-4},10^{-2}]$ at the time of peak current density of an implosive collapse, they fit $J\propto\eta^{-0.86}$ (null) and $\eta^{-0.40}$ (QSL). Our matched $32^3$ driven comparison reproduces the same qualitative hierarchy (null $-0.536$ and separator $-0.445$ / $-0.508$ at $48^3$ much steeper than QSL $-0.210$), with shallower absolute exponents reflecting fixed-time ($t=2.5$) boundary-driven buildup at larger $\eta\in[0.00125,0.02]$.
- **Stevenson & Parnell (2015/2016), *JGR: Space Physics*, [`arXiv:1509.07729`](https://arxiv.org/abs/1509.07729):** Studies spontaneous separator reconnection with anomalous diffusivity, reporting (Sec. 6.4) that raising background viscosity $\nu$ increases viscous heating and reduces kinetic energy while leaving Ohmic dissipation nearly unchanged. Our driven uniform-$\eta$ `Pr_m = 1 → 4` separator test shows a consistent trend: $f_v$ jumps from $0.588\to 0.735$ while $H_{\mathrm{ohm}}$ changes by only $-5.6\%$ ($5.134\times 10^{-4}\to 4.846\times 10^{-4}$).
- **Parnell (2024), *Phys. Plasmas*, [`arXiv:2403.04076`](https://arxiv.org/abs/2403.04076):** Defines the 3D reconnection rate via $\max|\int E_\parallel\,dl|$ and highlights that the largest integrated parallel voltage locks onto separators. In our inter-null separator runs, $\Phi_{\mathrm{sep}}/\Phi_{\max}$ rises monotonically from $73.6\%$ ($\eta=0.02$) to $100.0\%$ ($\eta=0.00125$) on $48^3$, with the argmax seed of $\Phi_{\max}$ always within $\le 0.02$ of the separator axis.
- **Saddal, Nickeler, Meneses Pacheco & Kraus (2026), *ApJ*, [`arXiv:2610.20015`](https://arxiv.org/abs/2610.20015):** Constructs local stationary resistive incompressible solutions near an isolated 3D null with nonconstant self-consistent resistivity; it does not provide uniform-$\eta$ driven $(L, w, d, \Phi_{\max})$ scalings.
- **Paywalled references:** `doi:10.1007/s41116-022-00032-9`, `doi:10.1007/s41614-022-00096-y`, and `doi:10.3847/1538-4357/aab0a0` were not opened and are not quoted beyond the problem statement.

---

## 7. Honest Limitations and Weakest Steps

1. **Moderate Lundquist numbers, pre-fragmentation only:** $S_L \le 1100$ ($S_{2z_0} \le 1120$) for the separator and $S_L \le 830$ for the QSL, well below solar coronal values and the $S_{\mathrm{crit}}\sim 2\times 10^4$ fragmentation threshold. No secondary plasmoid/tearing instability is reached (`pk = 1` on all resolved inter-null separator runs).
2. **Closed-box driven buildup ($t=2.5$), not relaxed steady state:** Although separator layer thickness stabilizes over $t\in[2.5, 4.0]$ ($d=0.167\text{--}0.177$, $d_{\mathrm{FWHM}}=0.221$), $J_{\max}$ and $\Phi_{\max}$ continue rising slowly ($\propto t^{+0.61}$).
3. **Twisted-ribbon projection vs local cross-section on the separator:** Because the separator sheet rotates from the lower fan ($x=0$) to the upper fan ($y=0$), the 3D-projected horizontal covariance $(w, d)$ slightly blends rotated slices; we therefore report peak-plane local widths $(w_{\mathrm{mid}}, d_{\mathrm{mid}})$ and $(w_{\mathrm{FWHM}}, d_{\mathrm{FWHM}})$ alongside $(w, d)$ (yielding very consistent thickness exponents $+0.327$ vs $+0.373$ and $+0.360$ at $48^3$).
4. **High-$\beta$ and degenerate-null regimes:** At $\beta = 2.0$ and degenerate $\alpha = 0.0$, suppressed midplane separator collapse ($J_{\max,\mathrm{sep}} = 0.340, 0.314$) drops slightly below the incoming spine-wave amplitude ($0.355, 0.431$), so global peak-seeded `mainCC` switches to the incoming wave while `Jmax_sep` and `Phi_sep` continue tracking the inter-null separator.
5. **Missing null twisting mode and limited QSL $48^3$ coverage:** Only spine–fan shearing was simulated at a 3D null (no torsional twisting); the QSL $\eta$-scan remains at $32^3$ (with a $48^3$ convergence check at $\eta=0.005$ showing $w, d$ converged within $0.2\text{--}1.4\%$ and $J_{\max}, \Phi_{\max}$ shifting $+4.1\%, +8.8\%$), while the $48^3$ null scan spans 3 points ($\eta\in[0.0025, 0.01]$), confirming the $32^3$ exponents within $\le 0.02$ in $J_{\max}, \Phi_{\max}, d$.
6. **One-at-a-time parameter scans and small $n$:** $\beta$, $u_0$, $\alpha$, and $\mathrm{Pr}_m$ were varied individually at $32^3, \eta=0.005$ ($n=3\text{--}5$ points per fit; LOO intervals reported).
7. **Quadrature and energy-budget residual:** `trace_phi_seed` uses 1st-order Euler quadrature at `ds = 0.5*dmin` (measured error $0.29\text{--}1.27\%$ against 4th-order RK4 quadrature at `ds = 0.1*dmin`), and cell-centered boundary viscous stress / $E_B$ plus non-conservative $\mathbf{J}_c\times\mathbf{B}_{cc}$ leave an absolute staggering residual $\Delta E_{\mathrm{tot}} - W_{\mathrm{bndy}}$ ($\Delta E_{\mathrm{rel}} \in [9.3\times 10^{-6}, 5.8\times 10^{-4}]$ at $t=2.5$), which converges downward by $43.3\%$ from $48^3\to 64^3$ on the separator and by $59\text{--}61\%$ from $32^3\to 48^3$ on the null and QSL.
8. **Uniform $\eta$ and $\nu$ only:** No anomalous or current-dependent resistivity was tested.

---

## 8. Reproducibility

### Compile
```bash
g++ -O3 -march=native -std=c++17 -fopenmp -Wall -Wextra code/mhd3d_sep.cpp -o mhd3d_sep -lm
```

### Key simulation commands (all 34 runs share `--Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --num_damp 0.0`)
```bash
# Self-tests (hydrostatic potential equilibrium & standing Alfven wave)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./mhd3d_sep --nx 16 --ny 16 --nz 16 --Lx 1.2 --Ly 1.2 --Lz 1.35 --sx 1.0 --sy 1.0 --sz 0.6 --geom sep --mode eq --eta 0 --nu 0 --num_damp 0 --t_end 0.5 --dt_out 0.25 --threads 1 --out_csv test_eq.csv --out_meta test_eq.meta
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./mhd3d_sep --nx 16 --ny 16 --nz 32 --Lx 0.5 --Ly 0.5 --Lz 1.0 --sx 0 --sy 0 --sz 0 --geom alfven --mode alfven --eta 0 --nu 0 --num_damp 0 --t_end 2.0 --dt_out 0.5 --threads 1 --out_csv test_alfven.csv --out_meta test_alfven.meta

# 48^3 inter-null separator eta-scan (eta=nu in {0.02, 0.01, 0.005, 0.0025, 0.00125})
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 ./mhd3d_sep --Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --threads 2 --num_damp 0.0 --nx 48 --ny 48 --nz 48 --sx 1.6 --sy 1.6 --sz 0.6 --t_end 2.5 --dt_out 0.5 --geom sep --mode driven_side --rd 0.55 --zdrv 0.7 --eta 0.005 --nu 0.005 --beta 0.1 --u0 0.05 --alpha 0.5 --out_csv data/runs/sep48_e0.005.csv --out_meta data/runs/sep48_e0.005.meta

# 64^3 separator convergence check at eta=nu=0.005
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 ./mhd3d_sep --Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --threads 2 --num_damp 0.0 --nx 64 --ny 64 --nz 64 --sx 1.6 --sy 1.6 --sz 0.6 --t_end 2.5 --dt_out 0.5 --geom sep --mode driven_side --rd 0.55 --zdrv 0.7 --eta 0.005 --nu 0.005 --beta 0.1 --u0 0.05 --alpha 0.5 --out_csv data/runs/sep64_e0.005.csv --out_meta data/runs/sep64_e0.005.meta

# 32^3 null & QSL eta-scans (geom in {null, qsl}, eta=nu in {0.02, 0.01, 0.005, 0.0025})
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./mhd3d_sep --Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --threads 1 --num_damp 0.0 --nx 32 --ny 32 --nz 32 --sx 1.4 --sy 1.4 --sz 0.6 --t_end 2.5 --dt_out 0.5 --geom null --mode driven --eta 0.005 --nu 0.005 --beta 0.1 --u0 0.05 --out_csv data/runs/null32_e0.005.csv --out_meta data/runs/null32_e0.005.meta
```

### Regenerate tables, fits, and plots (standalone from `data/runs/`)
```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 code/analyze_pc004826.py
```

### Files included
- `code/mhd3d_sep.cpp` — 3D CT resistive–viscous MHD solver with `driven_side` inter-null separator driving, centroid-subtracted single-connected-component $(L, w, d)$ and peak-plane slice diagnostics, and bidirectional RK4 $\Phi_{\max}$ / $\Phi_{\mathrm{sep}}$ tracing.
- `code/analyze_pc004826.py` — standalone analysis, LOO power-law fitting, and plotting script.
- `data/runs/*.{csv,meta}` — all 34 raw time-series CSVs and metadata files.
- `data/master_summary.csv` — compiled $t=2.5$ table for all 34 runs.
- `data/scaling_fits.json` — power-law exponents, prefactors, $R^2$, and leave-one-out slope bounds.
- `fig1_eta_scaling_geoms.png`, `fig2_dimensions_and_conv.png`, `fig3_params_and_duration.png` — regenerated figures.

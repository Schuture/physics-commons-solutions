# PC-004826 — Diffusion-Region Dimensions and Reconnection Rates Across 3D Magnetic Geometries

**Recommended verdict:** `partial` *(revised draft after fixing `trace_phi_seed` sign bug caught by `verifier-1`; awaiting final re-check; `result.json` not yet written)*

## 1. Scope and Summary of Findings

We address the problem's concrete `entry_point` and a matched multi-geometry comparison using a custom 3D compressible resistive–viscous magnetohydrodynamics (MHD) Evans–Hawley constrained-transport (CT) solver (`submission/PC-004826/code/mhd3d_sep.cpp`), executing **28 driven 3D MHD simulations** across uniform resistivity $\eta$, plasma $\beta$, boundary driving speed $u_0$, separator asymmetry $\alpha$, magnetic Prandtl number $\mathrm{Pr}_m = \nu/\eta$, driving duration $t$, grid resolution ($32^3, 48^3, 64^3$), and three magnetic geometries (separator, 3D null spine–fan shear, and guide-field QSL).

All simulations lie in the **laminar / moderate-Lundquist-number regime** ($S_L = L/\eta \in [12, 830]$, $S_{2z_0} = 2z_0/\eta \in [70, 1120]$ for the separator), well below the fragmentation threshold $S_{\mathrm{crit}} \sim 2\times 10^4$ noted in the problem statement, and evaluate a **fixed-duration driven buildup snapshot ($t = 2.5$)** rather than a relaxed steady state.

### Headline quantitative results ($t = 2.5$, uniform $\eta$, $\mathrm{Pr}_m = 1$, $u_0 = 0.05$, $\beta = 0.1$)

| Scan / series | Grid ($N^3$) | Parameter range | $J_{\max}$ exponent [LOO] ($R^2$) | $\Phi_{\max}$ exponent [LOO] ($R^2$) | $w$ exponent [LOO] ($R^2$) | $d$ exponent [LOO] ($R^2$) |
|---|---:|---|---|---|---|---|
| **Separator ($\eta$, all)** | $48^3$ | $\eta\in[0.00125,0.02]$ ($n=5$) | $-0.546$ $[-0.584,-0.529]$ ($0.9944$) | $+0.677$ $[+0.675,+0.682]$ ($0.9999$) | $+0.080$ $[+0.075,+0.092]$ ($0.9739$) | $+0.175$ $[+0.136,+0.217]$ ($0.9303$) |
| **Separator ($\eta\ge 0.0025$)** | $48^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.584$ $[-0.600,-0.579]$ ($0.9987$) | $+0.678$ $[+0.674,+0.687]$ ($0.9999$) | $+0.076$ $[+0.067,+0.097]$ ($0.9481$) | $+0.217$ $[+0.180,+0.257]$ ($0.9750$) |
| **Separator ($\eta\le 0.01$, interior $L_z$)** | $48^3$ | $\eta\in[0.00125,0.01]$ ($n=4$) | $-0.529$ $[-0.588,-0.471]$ ($0.9902$) | $+0.682$ $[+0.676,+0.687]$ ($0.9999$) | $+0.092$ $[+0.083,+0.097]$ ($0.9940$) | $+0.136$ $[+0.091,+0.180]$ ($0.9222$) |
| **Separator ($\eta\ge 0.0025$)** | $32^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.523$ $[-0.551,-0.510]$ ($0.9981$) | $+0.705$ $[+0.667,+0.738]$ ($0.9979$) | $+0.057$ $[+0.048,+0.076]$ ($0.9237$) | $+0.185$ $[+0.129,+0.241]$ ($0.9321$) |
| **Null spine–fan shear ($\eta$)** | $32^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.536$ $[-0.606,-0.463]$ ($0.9860$) | $+0.601$ $[+0.531,+0.674]$ ($0.9889$) | $+0.272$ $[+0.247,+0.303]$ ($0.9912$) | $+0.234$ $[+0.210,+0.252]$ ($0.9928$) |
| **QSL ($b_g=1$, $\eta$)** | $32^3$ | $\eta\in[0.0025,0.02]$ ($n=4$) | $-0.210$ $[-0.261,-0.145]$ ($0.9390$) | $+0.604$ $[+0.536,+0.674]$ ($0.9896$) | $+0.114$ $[+0.098,+0.134]$ ($0.9789$) | $-0.042$ $[-0.088,-0.029]$ ($0.4253$) |
| **Separator ($\beta$)** | $32^3$ | $\beta\in[0.05,2.0]$ ($n=4$) | $-0.106$ $[-0.131,-0.085]$ ($0.9503$) | $-0.001$ $[-0.004,+0.004]$ ($0.0902$) | $+0.039$ $[+0.027,+0.042]$ ($0.9151$) | $+0.123$ $[+0.068,+0.140]$ ($0.9071$) |
| **Separator ($u_0$)** | $32^3$ | $u_0\in[0.025,0.10]$ ($n=3$) | $+0.982$ $[+0.954,+1.010]$ ($0.9997$) | $+0.936$ $[+0.891,+0.981]$ ($0.9992$) | $+0.022$ $[-0.013,+0.057]$ ($0.5482$) | $+0.520$ $[+0.346,+0.695]$ ($0.9638$) |

*LOO = leave-one-out min/max slope range from dropping one data point at a time. Note the critical geometric role swap between separator and null sheets documented in Section 2.*

Key physical takeaways:
1. **Strong geometry contrast in $J_{\max}(\eta)$ (null & separator vs QSL):** At matched $32^3$ driving ($\eta\in[0.0025,0.02]$), current concentration is much steeper when a null or separator is present ($J_{\max}\propto\eta^{-0.536}$ for null, $\eta^{-0.523}$ for separator, steepening to $\eta^{-0.546}$ overall / $\eta^{-0.584}$ for $\eta\ge 0.0025$ at $48^3$) than in the pure guide-field QSL ($J_{\max}\propto\eta^{-0.210}$). This qualitatively echoes Effenberger & Craig (2016, `arXiv:1601.02044`), though our transient driven-buildup slopes are flatter than their peak-collapse slopes ($\eta^{-0.86}$ null, $\eta^{-0.40}$ QSL).
2. **Reconnection voltage locks onto the separator and scales steeper than Sweet–Parker ($\eta^{+0.5}$):** With the fixed `trace_phi_seed` integration (`phi += epar * ds` on both legs), $\Phi_{\max}=\max|\int \eta J_\parallel\,dl|\propto \eta^{+0.677}$ (separator $48^3$, $R^2=0.9999$, LOO $[+0.675,+0.682]$), $\eta^{+0.601}$ (null $32^3$), and $\eta^{+0.604}$ (QSL $32^3$). Along the exact separator axis $(0,0,z)$, $\Phi_{\mathrm{sep}}$ accounts for **$91.3\text{--}100.0\%$** of $\Phi_{\max}$ on $48^3$ (**$91.9\text{--}100.0\%$** on $32^3$, **$97.6\%$** on $64^3$; scaling $\Phi_{\mathrm{sep}}\propto\eta^{+0.711}$ at $48^3$), directly confirming Parnell (2024, `arXiv:2403.04076`) that the maximum voltage occurs on or immediately adjacent to the separator. By contrast, $\Phi_{\mathrm{sep}}\sim 10^{-20}\text{--}10^{-14}$ on the null axis and $10\text{--}16\%$ of $\Phi_{\max}$ on the QSL $(0,0,z)$ axis.
3. **$\beta$-invariance of $\Phi_{\max}$, stronger thickening of the layer:** Over a $40\times$ increase in $\beta$ ($0.05\to 2.0$, $32^3$, $\eta=\nu=0.005$), gas back-pressure reduces $J_{\max}$ by $-33.3\%$ ($1.752\to 1.169$) and widens the principal thickness $d$ by $+61.3\%$ ($0.175\to 0.282$), while $\Phi_{\max}$ changes by only **$-0.52\%$** ($1.616\times 10^{-3}\to 1.608\times 10^{-3}$, exponent $-0.001$).
4. **Nearly linear driving-speed response:** Over $u_0\in[0.025, 0.10]$ ($32^3$, $\eta=\nu=0.005$), $J_{\max}\propto u_0^{+0.982}$ and $\Phi_{\max}=\Phi_{\mathrm{sep}}\propto u_0^{+0.936}$ ($R^2=0.9992$).
5. **Separator asymmetry $\alpha$ and magnetic Prandtl number $\mathrm{Pr}_m$:** Increasing $\alpha$ from $0.0\to 0.5\to 1.0$ ($32^3$, $\eta=\nu=0.005$) lowers $J_{\max}$ ($1.735\to 1.506\to 1.389$, $-19.9\%$) and nearly halves $\Phi_{\max}$ ($2.210\times 10^{-3}\to 1.627\times 10^{-3}\to 1.163\times 10^{-3}$, $-47.4\%$), confirming strong sensitivity to field asymmetry around the nulls. Raising $\mathrm{Pr}_m$ from $1\to 4$ ($\eta=0.005, \nu=0.02$) lowers $J_{\max}$ by $-11.5\%$ ($1.506\to 1.333$) and $\Phi_{\max}$ by $-8.4\%$ ($1.627\times 10^{-3}\to 1.489\times 10^{-3}$), while shifting the viscous heating fraction $f_v = H_{\mathrm{visc}}/(H_{\mathrm{ohm}}+H_{\mathrm{visc}})$ from $0.369$ to $0.567$.
6. **Temporal evolution ($t\le 4.0$):** In `sep32_long_t4`, both $J_{\max}$ and $\Phi_{\max}$ keep rising monotonically through $t=4.0$ ($J_{\max}=2.012$, $\Phi_{\max}=\Phi_{\mathrm{sep}}=2.250\times 10^{-3}$), with approximate power-law growth over $t\in[1.5, 4.0]$ ($n=11$) of $J_{\max}\propto t^{+0.746}$ ($R^2=0.9747$), $\Phi_{\max}\propto t^{+0.791}$ ($R^2=0.9682$), $\Phi_{\mathrm{sep}}\propto t^{+0.827}$ ($R^2=0.9660$), and $d\propto t^{+0.524}$ ($R^2=0.9431$). Thus $t=2.5$ measures a **transient driven buildup**, not a steady state.

---

## 2. Numerical Model, Geometries, and Diagnostics

### Governing equations & discretization (`mhd3d_sep.cpp`)
- **System:** 3D compressible resistive–viscous MHD ($\gamma=5/3$, uniform $\rho_0=1$, uniform $\eta$ and $\nu$, zero explicit numerical damping `num_damp=0.0`, central 2nd-order fluxes, Evans–Hawley staggered-face CT induction update preserving $\nabla\cdot\mathbf{B}=0$ to $\le 8.93\times 10^{-14}$ across all 28 runs, RK2 Heun time integration with advective + diffusive CFL).
- **Line-tied compact box:** $x\in[-1.2, 1.2]$, $y\in[-1.2, 1.2]$, $z\in[-1.35, 1.35]$, with $\sinh$-stretched grid clustering at the origin ($s_x=s_y=1.4, s_z=0.6$ at $32^3$, $\Delta x_{\min}=0.05521$; $s_x=s_y=1.6, s_z=0.6$ at $48^3$, $\Delta x_{\min}=0.03370$, and at $64^3$, $\Delta x_{\min}=0.02527$).
- **Potential background fields** (normalized so $B_{\mathrm{rms}}([-0.6,0.6]^3)=1.0$ identically across all geometries; $p_0=\frac{1}{2}\beta$):
  - **Separator (`sep`):** $\mathbf{B}_0 = B_0\big(x(z_0-z+\alpha),\; y(-z_0-z-\alpha),\; z^2-z_0^2-\tfrac{1}{2}(x^2+y^2)\big)$, with nulls at $(0,0,\pm z_0)$, $z_0=0.7$, inter-null separator length $2z_0=1.40$. Exact normalization: $B_0=1.57500$ ($\alpha=0$), $1.25933$ ($\alpha=0.5$), $1.01135$ ($\alpha=1.0$).
  - **3D null (`null`):** $\mathbf{B}_0 = B_0(x,\, y,\, -2z)$ ($B_0=1.17999$), spine along $z$, fan in $z=0$.
  - **Guide-field QSL (`qsl`):** $\mathbf{B}_0 = B_0(y,\, x,\, b_g)$ with $b_g=1.0$ ($B_0=0.89824$).
- **Boundary driving (`mode=driven`):** Conducting, no-slip side walls ($x=\pm L_x, y=\pm L_y$); odd-in-$z$ smooth shear applied at $z=\pm L_z$:
  $$A(x,y,z,t) = u_0\tanh\!\left(\frac{t}{0.5}\right)\exp\!\left(-\frac{x^2+y^2}{0.65^2}\right)\cos^2\!\left(\frac{\pi x}{2L_x}\right)\cos^2\!\left(\frac{\pi y}{2L_y}\right)\mathrm{sgn}(z),$$
  with $(u_x,u_y)=(A,0)$ for `null` (spine–fan shearing) and $(u_x,u_y)=(A,-0.25A)$ for `sep` and `qsl`.

### Diagnostics, `trace_phi_seed` sign fix, and geometric role swap
- **Reconnection voltage (`trace_phi_seed`):** $\Phi_{\max} = \max|\int \eta J_\parallel\,dl|$ via 2-stage bidirectional RK4 field-line tracing (`ds = 0.5*dmin`): coarse $21\times 21$ seed grid over $|x_0,y_0|\le 0.84$, followed by two $15\times 15$ zoom grids around the coarse argmax and around $(0,0)$ (half-width $0.15$). $\Phi_{\mathrm{sep}}$ evaluates the exact axis seed $(0,0)$.
  - **Fix applied after `verifier-1` audit:** Earlier draft code had `phi += sgn * epar * ds;` (which subtracted the backward leg instead of adding it, returning $0$ for uniform $\mathbf{B}=\mathbf{E}=\hat{\mathbf{z}}$). Fixed in `mhd3d_sep.cpp` to `phi += epar * ds;` on both legs (since changing $u=-s$ on the `dir=-1` leg cancels the reversed limit), plus explicit field-reversal stops (`b_curr · b_prev < 0` and `k1 · k4 < 0`) so traces terminate cleanly at a magnetic null. **All 28 runs were rerun** with the fixed binary; every non-$\Phi$ continuous column matched the prior runs to $\le 1.0\times 10^{-13}$ (and $\le 1.3\times 10^{-14}$ on all `sep` runs). Note `phi += epar * ds` uses 1st-order Euler quadrature along the RK4-integrated field line (`ds = 0.5*dmin`), and `n_peaks_z0` changed by `1` on 3 `null` runs solely from 1- vs 2-thread floating-point tie-breaking.
- **3D principal-moment dimensions $(L_z, w, d)$** (over all cells with $|\mathbf{J}|\ge 0.5 J_{\max}$):
  - `L` $= z_{\max} - z_{\min}$ (vertical extent along $z$).
  - `w`, `d` $= 2\sqrt{3\lambda_{\max,\min}}$ from the horizontal ($xy$) current-weighted covariance matrix (exact full widths for a uniform rectangle).
  - **Crucial location finding from exact stretched-grid coordinates (and `verifier-1` peak-location diagnostic):**
    1. In the **separator** runs, the driver sits at $z=\pm 1.35$ outside the nulls at $z=\pm 0.70$, and the driver asymmetry ($u_x=A, u_y=-0.25A$) favors one end over the other. Thus $L=0.616\text{--}0.702$ equals one spine–null sheath ($|z|\in[0.60\text{--}0.69,\,1.30\text{--}1.33]$, length $\approx L_z - z_0 = 0.65$), **not** a centered midplane $z=0$ separator segment ($[-0.7,+0.7]$). On `sep32_e0.005`, `verifier-1`'s diagnostic confirmed peak $|\mathbf{J}|=1.5063$ at $(i,j,k)=(16,13,7)=(-0.028,-0.196,-0.772)$, right at the lower null $z=-0.70$ extending toward the driven wall. At $\eta=0.02$ and $\beta=2.0$, both ends exceed $0.5 J_{\max}$, so $L=2.16\text{--}2.58$ spans the whole box.
    2. In the **3D null** runs, the fan current sheet lies horizontally in $z\approx 0$, so `L` ($0.080=1\,\Delta z$, $0.239=3\,\Delta z$) is the **cross-fan thickness quantized to grid cells**, while `w` ($0.60\text{--}1.05$) and `d` ($0.27\text{--}0.44$) are the horizontal extents **inside the fan plane**.
    3. In the **QSL** runs, `L` $= 2.607 = z_c[31]-z_c[0]$ spans the entire vertical box (shortening slightly to $2.075$ at $\eta=0.0025$).
- **Slice FWHM diagnostic (`sheet_slice_stats`):** `L_fwhm` along $(0,0,z)$; `w_fwhm`, `d_fwhm` by ray marching in the slice $k_0$ maximizing $|\mathbf{J}|$. When $k_0$ sits on the boundary cell $k_0=1$ or $k_0=N_z$ (`sep48_e0.01`, `sep48_e0.02`, `sep32_e0.02`, `sep32_b0.5`, `sep32_b2.0`, and `sep32_long_t4` at $t\ge 3.25$), `interp_vec`'s strict boundary check returns `false` and outputs `w_fwhm = d_fwhm = 0`. Therefore, the 3D principal-moment $(L, w, d)$ serves as our primary continuous metric, and FWHM fits use only positive interior-slice points.

### Self-tests directly on the fixed `mhd3d_sep.cpp`
- **`trace_phi_seed` unit test** (verbatim extracted `interp_vec` + `trace_phi_seed`, `ds=0.002`, `z ∈ [-1, 1]`): uniform $\mathbf{B}=\mathbf{E}=\hat{\mathbf{z}}$ gives **`1.996000`** (exact $2 - 2\,ds$ endpoint termination vs $2.000000$); odd $\mathbf{E}=z\hat{\mathbf{z}}$ gives **`0.000000`** (vs $0$); reversing field $B_z=-(z-0.25), E_z=1$ gives **`1.246000`** (exact $1.25 - 2\,ds$ stopping at the null $z=+0.25$).
- **Hydrostatic potential equilibrium (`--mode eq --geom sep`, $16^3$, $\eta=\nu=0$, $t=0.5$):** $E_B = 30.399714\to 30.399714$, $E_K = 0$, $J_{\max}=0$, $\nabla\cdot\mathbf{B}=0$, $|\Delta E_{\mathrm{tot}}/E_0|=0$.
- **Standing Alfvén wave (`--mode alfven`, $16\times 16\times 32$, $\eta=\nu=0$, $t=2.0$, 1 period):** $E_K = 5.00000\times 10^{-7}\to 4.99208\times 10^{-7}$ ($-0.16\%$), $|\Delta E_{\mathrm{tot}}/E_0|=4.49\times 10^{-12}$, $\nabla\cdot\mathbf{B}=5.07\times 10^{-17}$.
- **Output-cadence check ($32^3$, $\eta=0.005$):** `sep32_e0.005` (`dt_out=0.5`) and `sep32_long_t4` (`dt_out=0.25`) agree to $<0.025\%$ at $t=2.5$ ($J_{\max}=1.50626$ vs $1.50655$, $\Phi_{\max}=\Phi_{\mathrm{sep}}=1.62681\times 10^{-3}$ vs $1.62719\times 10^{-3}$).

---

## 3. Grid Convergence and Energy Budget

At the reference separator point ($\eta=\nu=0.005$, $\beta=0.1$, $u_0=0.05$, $\alpha=0.5$, $t=2.5$):

| Grid | $s_x=s_y$ | $\Delta x_{\min}$ | $J_{\max}$ | $\Phi_{\max}$ | $\Phi_{\mathrm{sep}}$ | $L$ | $w$ | $d$ | $d_{\mathrm{FWHM}}$ | $d/\Delta x_{\min}$ | $\Delta E_{\mathrm{rel}}$ | $\Delta E - W_{\mathrm{bndy}}$ | $H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ | $\max|\nabla\cdot\mathbf{B}|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $32^3$ | $1.4$ | $0.05521$ | $1.5063$ | $1.6268\times 10^{-3}$ | $1.6268\times 10^{-3}$ | $0.6990$ | $1.1433$ | $0.1841$ | $0.2070$ | $3.33$ | $6.60\times 10^{-5}$ | — | $1.540\times 10^{-3}$ | $2.48\times 10^{-14}$ |
| $48^3$ | $1.6$ | $0.03370$ | $1.7093$ | $1.6831\times 10^{-3}$ | $1.6831\times 10^{-3}$ | $0.7007$ | $1.1111$ | $0.1730$ | $0.1938$ | $5.13$ | $3.25\times 10^{-5}$ | $1.056\times 10^{-3}$ | $1.497\times 10^{-3}$ | $5.16\times 10^{-14}$ |
| $64^3$ | $1.6$ | $0.02527$ | $1.7605$ | $1.7959\times 10^{-3}$ | $1.7534\times 10^{-3}$ | $0.7016$ | $1.1090$ | $0.1718$ | $0.1832$ | $6.80$ | $2.05\times 10^{-5}$ | $6.201\times 10^{-4}$ | $1.476\times 10^{-3}$ | $8.93\times 10^{-14}$ |

- **$32^3 \to 48^3$ changes:** $J_{\max}$ $+13.48\%$, $\Phi_{\max}$ $+3.46\%$, $w$ $-2.82\%$, $d$ $-6.01\%$. (Note stretching changed $s_x=s_y: 1.4\to 1.6$.)
- **$48^3 \to 64^3$ changes (identical stretching $s_x=s_y=1.6, s_z=0.6$):** $J_{\max}$ **$+2.99\%$**, $\Phi_{\max}$ **$+6.70\%$** ($\Phi_{\mathrm{sep}}$ $+4.18\%$, as the off-axis zoom seed at $64^3$ catches a line $2.4\%$ above $(0,0)$), $w$ **$-0.19\%$**, $d$ **$-0.69\%$**, $L$ **$+0.13\%$**. All `48^3` runs have $d/\Delta x_{\min}\in[4.52, 7.33]$.
- **Energy-budget staggering disclosure:** In `mhd3d_sep.cpp` lines 730–745, $W_{\mathrm{bndy}}$ *does* evaluate staggered edge electric fields (`a.Ex, a.Ey`) and face-averaged `s.Bx, s.By` plus `B_pot(±Lz)` at $z=\pm L_z$; the residual $\Delta E_{\mathrm{tot}} - W_{\mathrm{bndy}}$ arises from cell-centered viscous stress (`a.txz, a.tyz`) at $k=1/N_z$, cell-centered `EB`, and the non-conservative $\mathbf{J}_c\times\mathbf{B}_{cc}$ Lorentz force. While comparable in absolute size to $H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ ($1.06\times 10^{-3}$ vs $1.50\times 10^{-3}$ at $48^3$, $\Delta E_{\mathrm{rel}}=3.25\times 10^{-5}$ relative to $E_{\mathrm{tot}}(0)=31.77$), it shrinks by **$41.3\%$** ($1.056\times 10^{-3}\to 6.201\times 10^{-4}$, $\Delta E_{\mathrm{rel}}: 3.25\times 10^{-5}\to 2.05\times 10^{-5}$) from $48^3$ to $64^3$, while total integrated heating $H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ holds within $1.4\%$ ($1.497\times 10^{-3}\to 1.476\times 10^{-3}$).

---

## 4. Complete Run Summary ($t = 2.5$)

Full per-run time series and metadata are in `submission/PC-004826/data/runs/` and the compiled table is `submission/PC-004826/data/master_summary.csv`.

| Tag | $N^3$ | $\eta$ | $\nu$ | $\beta$ | $u_0$ | $\alpha$ | $J_{\max}$ | $\Phi_{\max}$ | $\Phi_{\mathrm{sep}}$ | $(L, w, d)$ | $d_{\mathrm{FWHM}}$ | `pk` | $S_L$ | $d/\Delta x_{\min}$ | $f_v$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `sep48_e0.02` | $48^3$ | 0.02 | 0.02 | 0.1 | 0.05 | 0.5 | 0.744 | $4.285\times 10^{-3}$ | $4.285\times 10^{-3}$ | (2.576, 1.220, 0.247) | 0* | 2 | 129† | 7.33 | 0.398 |
| `sep48_e0.01` | $48^3$ | 0.01 | 0.01 | 0.1 | 0.05 | 0.5 | 1.093 | $2.725\times 10^{-3}$ | $2.725\times 10^{-3}$ | (0.701, 1.201, 0.203) | 0* | 2 | 70 | 6.01 | 0.354 |
| `sep48_e0.005` | $48^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 1.709 | $1.683\times 10^{-3}$ | $1.683\times 10^{-3}$ | (0.701, 1.111, 0.173) | 0.194 | 2 | 140 | 5.13 | 0.320 |
| `sep48_e0.0025` | $48^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | 0.5 | 2.471 | $1.052\times 10^{-3}$ | $9.983\times 10^{-4}$ | (0.701, 1.049, 0.158) | 0.152 | 3 | 280 | 4.69 | 0.301 |
| `sep48_e0.00125` | $48^3$ | 0.00125 | 0.00125 | 0.1 | 0.05 | 0.5 | 3.282 | $6.598\times 10^{-4}$ | $6.024\times 10^{-4}$ | (0.645, 0.991, 0.152) | 0.118 | 4 | 516 | 4.52 | 0.293 |
| `sep64_e0.005` | $64^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 1.760 | $1.796\times 10^{-3}$ | $1.753\times 10^{-3}$ | (0.702, 1.109, 0.172) | 0.183 | 2 | 140 | 6.80 | 0.297 |
| `sep32_e0.02` | $32^3$ | 0.02 | 0.02 | 0.1 | 0.05 | 0.5 | 0.702 | $4.102\times 10^{-3}$ | $4.102\times 10^{-3}$ | (2.514, 1.222, 0.257) | 0* | 2 | 126† | 4.66 | 0.448 |
| `sep32_e0.01` | $32^3$ | 0.01 | 0.01 | 0.1 | 0.05 | 0.5 | 1.018 | $2.627\times 10^{-3}$ | $2.627\times 10^{-3}$ | (0.699, 1.215, 0.209) | 0.248 | 2 | 70 | 3.79 | 0.405 |
| `sep32_e0.005` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 1.506 | $1.627\times 10^{-3}$ | $1.627\times 10^{-3}$ | (0.699, 1.143, 0.184) | 0.207 | 2 | 140 | 3.33 | 0.369 |
| `sep32_e0.0025` | $32^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | 0.5 | 2.065 | $9.436\times 10^{-4}$ | $9.077\times 10^{-4}$ | (0.616, 1.093, 0.175) | 0.179 | 1 | 246 | 3.17 | 0.347 |
| `sep32_e0.00125` | $32^3$ | 0.00125 | 0.00125 | 0.1 | 0.05 | 0.5 | 2.575 | $5.475\times 10^{-4}$ | $5.475\times 10^{-4}$ | (0.616, 1.072, 0.170) | 0.166 | 1 | 493 | 3.08 | 0.339 |
| `sep32_b0.05` | $32^3$ | 0.005 | 0.005 | 0.05 | 0.05 | 0.5 | 1.752 | $1.616\times 10^{-3}$ | $1.616\times 10^{-3}$ | (0.699, 1.087, 0.175) | 0.193 | 1 | 140 | 3.17 | 0.375 |
| `sep32_b0.5` | $32^3$ | 0.005 | 0.005 | 0.5 | 0.05 | 0.5 | 1.276 | $1.633\times 10^{-3}$ | $1.633\times 10^{-3}$ | (0.616, 1.165, 0.205) | 0* | 2 | 123 | 3.71 | 0.350 |
| `sep32_b2.0` | $32^3$ | 0.005 | 0.005 | 2.0 | 0.05 | 0.5 | 1.169 | $1.608\times 10^{-3}$ | $1.608\times 10^{-3}$ | (2.160, 1.276, 0.282) | 0* | 2 | 432† | 5.11 | 0.296 |
| `sep32_u0.025` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.025 | 0.5 | 0.748 | $8.243\times 10^{-4}$ | $8.243\times 10^{-4}$ | (0.699, 1.153, 0.145) | 0.207 | 2 | 140 | 2.62 | 0.367 |
| `sep32_u0.10` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.10 | 0.5 | 2.917 | $3.017\times 10^{-3}$ | $3.017\times 10^{-3}$ | (0.699, 1.189, 0.298) | 0.221 | 1 | 140 | 5.40 | 0.376 |
| `sep32_a0.0` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.0 | 1.735 | $2.210\times 10^{-3}$ | $2.210\times 10^{-3}$ | (0.699, 1.014, 0.187) | 0.235 | 1 | 140 | 3.39 | 0.419 |
| `sep32_a1.0` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 1.0 | 1.389 | $1.163\times 10^{-3}$ | $1.069\times 10^{-3}$ | (0.616, 1.148, 0.184) | 0.207 | 2 | 123 | 3.34 | 0.340 |
| `sep32_prm4` | $32^3$ | 0.005 | 0.02 | 0.1 | 0.05 | 0.5 | 1.333 | $1.489\times 10^{-3}$ | $1.489\times 10^{-3}$ | (0.699, 1.175, 0.210) | 0.235 | 2 | 140 | 3.80 | 0.567 |
| `null32_e0.02` | $32^3$ | 0.02 | 0.02 | 0.1 | 0.05 | — | 0.680 | $9.293\times 10^{-3}$ | $1.04\times 10^{-14}$ | (0.239, 1.051, 0.436) | 0.483 | 1 | 12 | 7.89 | 0.569 |
| `null32_e0.01` | $32^3$ | 0.01 | 0.01 | 0.1 | 0.05 | — | 1.093 | $6.791\times 10^{-3}$ | $1.60\times 10^{-19}$ | (0.239, 0.911, 0.356) | 0.373 | 2 | 24 | 6.46 | 0.557 |
| `null32_e0.005` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | — | 1.576 | $4.448\times 10^{-3}$ | $2.16\times 10^{-19}$ | (0.080, 0.747, 0.307) | 0.304 | 2 | 16 | 5.56 | 0.534 |
| `null32_e0.0025` | $32^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | — | 2.077 | $2.669\times 10^{-3}$ | $1.48\times 10^{-20}$ | (0.080, 0.599, 0.266) | 0.248 | 2 | 32 | 4.83 | 0.508 |
| `qsl32_e0.02` | $32^3$ | 0.02 | 0.02 | 0.1 | 0.05 | — | 0.247 | $6.396\times 10^{-3}$ | $6.42\times 10^{-4}$ | (2.607, 1.036, 0.675) | 0.649 | 2 | 130 | 12.23 | 0.478 |
| `qsl32_e0.01` | $32^3$ | 0.01 | 0.01 | 0.1 | 0.05 | — | 0.269 | $4.643\times 10^{-3}$ | $5.64\times 10^{-4}$ | (2.607, 0.941, 0.678) | 0.676 | 2 | 261 | 12.28 | 0.463 |
| `qsl32_e0.005` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | — | 0.302 | $3.042\times 10^{-3}$ | $4.35\times 10^{-4}$ | (2.607, 0.861, 0.763) | 0.304 | 4 | 521 | 13.82 | 0.453 |
| `qsl32_e0.0025` | $32^3$ | 0.0025 | 0.0025 | 0.1 | 0.05 | — | 0.386 | $1.823\times 10^{-3}$ | $2.90\times 10^{-4}$ | (2.075, 0.821, 0.715) | 0.276 | 4 | 830 | 12.95 | 0.445 |
| `sep32_long_t4` | $32^3$ | 0.005 | 0.005 | 0.1 | 0.05 | 0.5 | 1.507‡ | $1.627\times 10^{-3}$‡ | $1.627\times 10^{-3}$‡ | (0.699, 1.143, 0.184)‡ | 0.207‡ | 2‡ | 140‡ | 3.33‡ | 0.369‡ |

*`0*` indicates the slice maximum $k_0$ landed on the boundary cell $k_0=1$ or $N_z$, where `interp_vec` returns `false`. `†` denotes $S_L=L/\eta$ jumping upward solely because $L$ expands from a single spine–null sheath ($0.62\text{--}0.70$) to box-spanning ($2.16\text{--}2.58$); the geometric inter-null Lundquist number $S_{2z_0}=2z_0/\eta=1.4/\eta$ is strictly monotonic ($70, 140, 280, 560, 1120$ for $\eta=0.02\to 0.00125$). `‡` denotes $t=2.5008$ snapshot; at $t=4.000$, `sep32_long_t4` reaches $J_{\max}=2.012$, $\Phi_{\max}=\Phi_{\mathrm{sep}}=2.250\times 10^{-3}$, $(L,w,d)=(0.699, 1.232, 0.254)$, $d_{\mathrm{FWHM}}=0$ (`k0` at boundary), `divB_max=6.31e-14`. Note `pk = n_peaks_z0` counts 3×3 discrete local maxima above $0.5 J_{\max}$ in slice $k_0$.*

---

## 5. Figures

1. **`fig1_eta_scaling_geoms.png`** — Peak current density $J_{\max}(\eta)$ and fixed reconnection voltage $\Phi_{\max}(\eta)$ comparing separator ($48^3, 32^3$), null shear ($32^3$), and guide-field QSL ($32^3$) against $\eta^{-0.50}$ / $\eta^{+0.50}$ Sweet–Parker slopes and the $\eta^{-0.86}$ null slope from Effenberger & Craig (2016).
2. **`fig2_dimensions_and_conv.png`** — (a) Driven separator dimensions $(L_z, w, d)$ and interior-slice $d_{\mathrm{FWHM}}$ vs $\eta$ at $48^3$ compared to $\Delta x_{\min}=0.034$ (showing $L_z$ jumping to box-spanning $2.58$ at $\eta=0.02$); (b) $32^3\to 48^3\to 64^3$ grid convergence of $J_{\max}$, $\Phi_{\max}$, and $d$ at $\eta=\nu=0.005$.
3. **`fig3_params_and_duration.png`** — Separator response to (a) plasma $\beta$ (flat $\Phi_{\max}$), (b) driving speed $u_0$, and (c) driving duration $t\le 4.0$.

---

## 6. Comparison to Opened Literature

- **Effenberger & Craig (2016), *Solar Physics*, [`arXiv:1601.02044v1`](https://arxiv.org/abs/1601.02044):** Using PLUTO on a stretched grid with $\nu=\eta\in[10^{-4},10^{-2}]$ and evaluating at the *time of peak current density* of an implosive collapse, they report best-fit power laws *"with exponents $\gamma=-0.86$ and $\gamma=-0.40$"* for null-point ($b=0.3$) and QSL-only ($b=0.5$) configurations, respectively. Our matched $32^3$ driven comparison reproduces the same **qualitative hierarchy** in $J_{\max}$ (null & separator much steeper than QSL: $-0.536$ and $-0.523$ vs $-0.210$), while giving shallower absolute slopes because our runs evaluate a fixed-time ($t=2.5$) boundary-driven buildup at larger $\eta\in[0.00125,0.02]$ and lower resolution rather than a freely collapsing peak at $\eta\to 10^{-4}$.
- **Stevenson & Parnell (2015/2016), *JGR: Space Physics*, [`arXiv:1509.07729v3`](https://arxiv.org/abs/1509.07729):** Studies spontaneous (undriven) reconnection at a single separator with *anomalous* diffusivity $\eta_d$ above $j_{\mathrm{crit}}$, finding (Sec. 6.4) that larger background viscosity $\nu$ yields greater viscous heating and smaller kinetic energy while leaving total magnetic energy loss and phase-I Ohmic dissipation nearly unchanged. Our uniform-$\eta$ driven `Pr_m = 1 → 4` test shows a consistent qualitative trend: viscous heating fraction $f_v$ jumps from $0.369\to 0.567$ while $\Phi_{\max}$ drops by only $-8.4\%$ and $H_{\mathrm{ohm}}$ changes by only $-5.2\%$ ($9.72\times 10^{-4}\to 9.21\times 10^{-4}$).
- **Parnell (2024), *Phys. Plasmas*, [`arXiv:2403.04076v2`](https://arxiv.org/abs/2403.04076):** Defines the 3D reconnection rate as the maximum of $\int_l (\mathbf{E}\cdot\mathbf{B}/|\mathbf{B}|)\,dl$ over field lines and emphasizes that in MHD simulations containing separators, the largest integrals coincide with intercluster separators. With the fixed bidirectional line integral, our diagnostic recovers $\Phi_{\mathrm{sep}}/\Phi_{\max}=0.913\text{--}1.000$ ($48^3$), $0.919\text{--}1.000$ ($32^3$), and $0.976$ ($64^3$) across all 20 separator runs.
- **Saddal, Nickeler, Meneses Pacheco & Kraus (2026), *ApJ*, [`arXiv:2610.20015v1`](https://arxiv.org/abs/2610.20015):** Derives local stationary resistive incompressible solutions near an isolated 3D null with *nonconstant* self-consistent resistivity; it does not provide uniform-$\eta$ driven $(L,w,d,\Phi_{\max})$ scaling laws.
- **Note on paywalled sources:** `doi:10.1007/s41116-022-00032-9` (Pontin & Priest 2022), `doi:10.1007/s41614-022-00096-y` (Pontin & Priest 2022 RMP), and `doi:10.3847/1538-4357/aab0a0` (Wyper et al. 2018) were **not** opened due to paywalls and are cited only as listed in `files/problems.json`.

---

## 7. Honest Limitations and Weakest Steps

1. **Moderate Lundquist numbers, pre-fragmentation only:** $S_L \le 516$ ($S_{2z_0}\le 1120$) for the separator and $S_L\le 830$ for the QSL, far below solar coronal values and well below the $S_{\mathrm{crit}}\sim 2\times 10^4$ null-fragmentation threshold. No plasmoid/tearing fragmentation threshold is reached or characterized; `pk = 2..4` at `sep48_e0.0025/e0.00125` and `qsl32` reflects multi-ridge structure in the driven slice (`sep48_e0.00125` has $d_{\mathrm{FWHM}}/\Delta x_{\min}=3.50$ cells), not confirmed secondary flux ropes.
2. **Active separator region includes the spine–null sheath:** In `sep`, `L = 0.616–0.702` matches the one-sided distance $|z|\in[0.60\text{--}0.69, 1.30\text{--}1.33]$ between a null ($|z|=0.70$) and the driven boundary ($|z|=1.35$), rather than a pure midplane inter-null current sheet ($[-0.7,+0.7]$). At $\eta=0.02$ and $\beta=2.0$, both ends exceed $0.5 J_{\max}$ (`L = 2.16–2.58`).
3. **Transient snapshot ($t=2.5$), not steady state:** As shown by `sep32_long_t4`, $J_{\max}$, $\Phi_{\max}$, and $d$ continue evolving through $t=4.0$. Fitted exponents therefore describe fixed-duration driven buildup rather than relaxed asymptotic scalings.
4. **Missing null twisting mode and limited `null`/`qsl` resolution:** Only spine–fan *shearing* was run at a 3D null (no torsional/twisting run), and `null`/`qsl` $\eta$-scans were executed at $32^3$ only (where the null sheet thickness $L_z$ is quantized to $1\text{--}3$ cells across the fan plane).
5. **No $\eta$-scan at multiple $\beta$, $\alpha$, or $\mathrm{Pr}_m$, and small $N$ per fit:** $\beta$, $u_0$, $\alpha$, and $\mathrm{Pr}_m$ were varied one-at-a-time at $32^3, \eta=0.005$ only ($n=3\text{--}5$ points per fit; LOO intervals reported explicitly), and `d_fwhm` is nonzero only on interior-peak slices.
6. **$\Phi_{\max}$ quadrature and $48^3\to 64^3$ sensitivity:** `phi += epar * ds` uses 1st-order Euler quadrature along RK4-traced field lines (`ds = 0.5*dmin`), and `Phi_max` changes $+6.70\%$ from $48^3\to 64^3$ ($\Phi_{\mathrm{sep}}$ $+4.18\%$) compared to $+3.46\%$ from $32^3\to 48^3$.
7. **Energy-budget staggering residual:** $\Delta E_{\mathrm{tot}} - W_{\mathrm{bndy}} \sim H_{\mathrm{ohm}}+H_{\mathrm{visc}}$ in absolute terms ($\Delta E_{\mathrm{rel}} \in [1.6\times 10^{-5},\, 2.7\times 10^{-4}]$ at $t=2.5$; $2.9\times 10^{-4}$ at $t=4.0$; $2.1\times 10^{-5}$ at $64^3$), converging downward with grid refinement ($-41.3\%$ from $48^3\to 64^3$).
8. **Uniform $\eta$ vs anomalous/coronal resistivity:** Only uniform $\eta$ and $\nu$ were simulated.

---

## 8. Reproducibility

### Compile
```bash
g++ -O3 -std=c++17 -fopenmp -march=native -Wall -Wextra submission/PC-004826/code/mhd3d_sep.cpp -o .tmp/pc004826/mhd3d_sep
```

### Key simulation commands (all 28 runs share `--Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --num_damp 0.0 --mode driven`)
```bash
# Self-tests (exact equilibrium & Alfvén wave)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .tmp/pc004826/mhd3d_sep --nx 16 --ny 16 --nz 16 --Lx 1.2 --Ly 1.2 --Lz 1.35 --sx 1.0 --sy 1.0 --sz 0.6 --geom sep --mode eq --eta 0 --nu 0 --num_damp 0 --t_end 0.5 --dt_out 0.25 --threads 1 --out_csv <path> --out_meta <path>
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .tmp/pc004826/mhd3d_sep --nx 16 --ny 16 --nz 32 --Lx 0.5 --Ly 0.5 --Lz 1.0 --sx 0 --sy 0 --sz 0 --geom alfven --mode alfven --eta 0 --nu 0 --num_damp 0 --t_end 2.0 --dt_out 0.5 --threads 1 --out_csv <path> --out_meta <path>

# 48^3 separator eta-scan (e in {0.02, 0.01, 0.005, 0.0025, 0.00125})
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 .tmp/pc004826/mhd3d_sep --Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --threads 2 --num_damp 0.0 --nx 48 --ny 48 --nz 48 --sx 1.6 --sy 1.6 --sz 0.6 --t_end 2.5 --dt_out 0.5 --geom sep --mode driven --eta 0.005 --nu 0.005 --beta 0.1 --u0 0.05 --alpha 0.5 --out_csv sep48_e0.005.csv --out_meta sep48_e0.005.meta

# 64^3 convergence check at eta=nu=0.005 (~3.6 min on 4 cores)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 .tmp/pc004826/mhd3d_sep --Lx 1.2 --Ly 1.2 --Lz 1.35 --n_seed 21 --threads 4 --num_damp 0.0 --nx 64 --ny 64 --nz 64 --sx 1.6 --sy 1.6 --sz 0.6 --t_end 2.5 --dt_out 0.5 --geom sep --mode driven --eta 0.005 --nu 0.005 --beta 0.1 --u0 0.05 --alpha 0.5 --out_csv sep64_e0.005.csv --out_meta sep64_e0.005.meta
```

### Regenerate tables, fits, and plots (standalone from archived `data/runs/`)
```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 submission/PC-004826/code/analyze_pc004826.py
```

### Artifact inventory
- `submission/PC-004826/code/mhd3d_sep.cpp` — 3D CT resistive–viscous MHD solver with fixed bidirectional RK4 $\Phi_{\max}$ (plus null-reversal stop), principal-moment $(L,w,d)$, and slice-FWHM diagnostics.
- `submission/PC-004826/code/analyze_pc004826.py` — standalone analysis, LOO power-law fitting, and plotting script.
- `submission/PC-004826/data/runs/*.{csv,meta}` — all 28 fixed raw time-series CSVs and metadata files.
- `submission/PC-004826/data/master_summary.csv` — compiled $t=2.5$ table for all 28 runs.
- `submission/PC-004826/data/scaling_fits.json` — power-law exponents, prefactors, $R^2$, and leave-one-out slope bounds.
- `submission/PC-004826/fig1_eta_scaling_geoms.png`, `fig2_dimensions_and_conv.png`, `fig3_params_and_duration.png` — regenerated figures.

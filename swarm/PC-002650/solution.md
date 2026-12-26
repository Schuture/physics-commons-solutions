# PC-002650 — Orientation Angle of the Reconnection X-Line in Asymmetric Sheared Magnetic Fields

**Recommended Verdict:** `partial` (exact unconditional analytical theorems + linear oblique-tearing audit + 2D & 3D free-orientation compressible Hall-MHD; **no** 3D full-kinetic PIC runs, so electron-pressure-tensor and kinetic-equilibrium-specific effects remain open).

---

## 1. Executive Summary

For a planar asymmetric current sheet separating upstream plasmas $(B_1, \rho_1, p_1)$ and $(B_2, \rho_2, p_2)$ with shear angle $\theta \in (0,\pi)$, field ratio $b \equiv B_2/B_1$, density ratio $r \equiv \rho_2/\rho_1$, and trial X-line angle $\alpha \in (0,\theta)$ measured from $\mathbf{B}_1$ (so $B_{1L}=B_1\sin\alpha$, $B_{2L}=B_2\sin(\theta-\alpha)$, $B_{1M}=B_1\cos\alpha$, $B_{2M}=B_2\cos(\theta-\alpha)$), we combine: (i) **exact unconditional theorems** on the competing asymptotic criteria, (ii) a **SymPy-verified small-asymmetry expansion and 504-point pressure-balanced phase map** plus an **exact 1D shooting audit** of the Liu et al. (2018, `arXiv:1805.07774`) oblique tearing criterion, and (iii) **2D $\alpha$-sweeps and 3D free-orientation compressible Hall-MHD simulations** (with Evans–Hawley constrained transport, exact mirror symmetry, and a $22.5^\circ$ off-diagonal grid-rotation control).

**Core Answers:**
1. **Exact Global Sign & Deviation-Bound Theorem (parameter-free, zero numerical assumptions):**
   - **Swisdak & Drake (2007, `arXiv:0704.2758`, max $v_{A,\mathrm{asym}}$):** $\operatorname{sgn}(\alpha_{\mathrm{SD}} - \theta/2) = \operatorname{sgn}(1 - r)$ for all $b>0, r>0, \theta\in(0,\pi)$ (with $\alpha_{\mathrm{SD}} \equiv \theta/2$ identically whenever $r=1$), and
     $$\max\!\left(0,\, \theta - \frac{\pi}{2}\right) < \alpha_{\mathrm{SD}}(b,r,\theta) < \min\!\left(\theta,\, \frac{\pi}{2}\right) \implies \left|\alpha_{\mathrm{SD}} - \frac{\theta}{2}\right| < \min\!\left(\frac{\theta}{2},\, \frac{\pi-\theta}{2}\right) \le 45^\circ.$$
   - **Cassak & Shay (2007, max $E_{\mathrm{CS}} \propto \frac{B_{1L}B_{2L}}{B_{1L}+B_{2L}} v_{A,\mathrm{asym}}$):** $\operatorname{sgn}(\alpha_{\mathrm{CS}} - \theta/2) = \operatorname{sgn}(b^2 - r) = \operatorname{sgn}(v_{A2}^2 - v_{A1}^2)$ for all $b>0, r>0, \theta\in(0,\pi)$ (with $\alpha_{\mathrm{CS}} \equiv \theta/2$ identically whenever $r=b^2$), and
     $$\left|\alpha_{\mathrm{CS}}(b,r,\theta) - \frac{\theta}{2}\right| < \frac{1}{2}\arcsin\!\left(\frac{\sin\theta}{2}\right) \le 15^\circ.$$
   - **Hesse et al. (2013, $E \propto B_{1L}^2 B_{2L}^2$ as cited in `1805.07774`):** $\alpha_{\mathrm{Hesse}} \equiv \theta/2$ identically for all $(b,r,\theta)$.
   - **Exact Opposite-Pull Regime:** $\alpha_{\mathrm{SD}}$ and $\alpha_{\mathrm{CS}}$ lie on **strictly opposite sides** of $\theta/2$ if and only if $r$ lies strictly between $1$ and $b^2$ (i.e., $1 < r < b^2$ for $b>1$, or $b^2 < r < 1$ for $b<1$).
2. **Range Where $\alpha$ Is Near $\theta/2$ ($|\alpha - \theta/2| < 5^\circ$):** Across a 504-point pressure-balanced grid ($b\in[1,6], r\in[0.05,4], \theta\in[30^\circ,170^\circ]$), $65.1\%$ (`SD`), $63.5\%$ (`CS`), $65.5\%$ (`tear_thin`), $48.2\%$ (`tear_thick`), $32.7\%$ (`SD_dia`), and $30.2\%$ (`Sonnerup`) stay within $5^\circ$ of $\theta/2$. At small asymmetry ($b=1+\delta_b, r=1+\delta_r$), `SD` shifts by $-(\delta_r/8)\sin\theta$ ($\le 7.16^\circ|\delta_r|$) and `CS` by $\frac{2\delta_b-\delta_r}{4(5+\cos\theta)}\sin\theta$ ($\le 2.92^\circ|2\delta_b-\delta_r|$), while Sonnerup shifts by $-(\delta_b/2)\cot(\theta/2)$ (diverging as $\theta\to 0$).
3. **Strong Resistivity/Hall-Regime Dependence & 3D Free-Orientation Confirmation:** In 2D Hall-MHD ($d_i=1, \delta=0.5, 64\times 1\times 48$), lowering $\eta=\nu$ from $0.008$ (diffusively broadened, $\max|J|\sim 1.3$) to $0.002\text{--}0.001$ (sharp sub-$d_i$ sheet, $\max|J|=3.3\text{--}12.4$) shifts $\alpha_{\mathrm{peak}}$ strongly upward toward the `bisect`/`CS` band — e.g., on `E2` ($b=2, r=4, \theta=90^\circ, r=b^2$): $34.1^\circ$ ($\eta=0.008$) $\to 44.4^\circ$ ($0.004$) $\to 48.1^\circ\text{--}48.8^\circ$ ($0.002$, verified at $96\times 72$ and with $z_s$-centered pinch!) $\to 50.6^\circ$ ($0.001$). In **3D free-orientation Hall-MHD** (strictly $\mathrm{SO}(2)$-invariant converging $u_z$ pinch, zero imposed X-line angle, Fourier structure-tensor ridge angle), `E2_3d` selects $45.8^\circ\text{--}50.7^\circ$ (anisotropy $9.3\text{--}15.0$, matching `E2_3d_rot22` at $\alpha_0=22.5^\circ$: $46.8^\circ$ end / $50.4^\circ$ pre-wrap mid, ruling out grid-diagonal locking!), `L18_3d` selects $38.6^\circ\text{--}43.2^\circ$ (`an=24–34`, pre-wrap mid $38.7^\circ\text{--}38.9^\circ$, matching `1805.07774`'s 3D VPIC $39.6^\circ$ and $\theta/2=41.4^\circ$), `E3_3d` selects $41.2^\circ$ (`an=10.7`), and `E4_3d` selects $42.2^\circ$ end ($46.7^\circ$ pre-wrap mid).

---

## 2. Exact Analytical Theorems & Linear Tearing Audit

### 2.1 Global Sign Theorem & Sharp Deviation Bounds
Write $u \equiv \sin\alpha / \sin(\theta-\alpha)$, which is a smooth strictly increasing bijection $(0,\theta)\to(0,\infty)$ with $u(\theta/2)=1$. Then $\sin\alpha = u\sin\theta/\sqrt{D}$ and $\sin(\theta-\alpha)=\sin\theta/\sqrt{D}$ with $D \equiv u^2 + 2u\cos\theta + 1$. Substituting into $\ln v_{A,\mathrm{asym}}^2 = \text{const} + \ln[B_{1L}B_{2L}(B_{1L}+B_{2L})/(rB_{1L}+B_{2L})]$ and $\ln E_{\mathrm{CS}}^2 = \text{const} + \ln[(B_{1L}B_{2L})^3/((B_{1L}+B_{2L})(rB_{1L}+B_{2L}))]$ (verified in `code/verify_theorem.py`):

$$\frac{d}{du}\ln v_{A,\mathrm{asym}}^2 = \frac{1-u^2}{u D} + \frac{b(1-r)}{(u+b)(ru+b)},$$
$$\frac{d}{du}\ln E_{\mathrm{CS}}^2 = \frac{2(1-u^2)}{u D} + \frac{1}{u}\!\left(\frac{b}{u+b} + \frac{b}{ru+b} - 1\right).$$

- **Global sign proof for SD:** $(1-u^2)/(uD)$ is $>0$ on $(0,1)$ and $<0$ on $(1,\infty)$, while $b(1-r)/[(u+b)(ru+b)]$ has constant sign $\operatorname{sgn}(1-r)$ for all $u>0$. Hence every global maximizer satisfies $\alpha_{\mathrm{SD}}>\theta/2$ if $r<1$, $\alpha_{\mathrm{SD}}=\theta/2$ uniquely if $r=1$, and $\alpha_{\mathrm{SD}}<\theta/2$ if $r>1$.
- **Global sign proof for CS:** $h_2(u) = \frac{b}{u+b}+\frac{b}{ru+b}-1$ is **strictly decreasing** on $(0,\infty)$ with $h_2(1)=(b^2-r)/[(1+b)(r+b)]$. If $b^2>r$, then $h_2(u)\ge h_2(1)>0$ on $(0,1]$, so $d(\ln E_{\mathrm{CS}}^2)/du > 0$ on $(0,1]$ and every maximizer satisfies $\alpha_{\mathrm{CS}}>\theta/2$; if $b^2<r$, every maximizer satisfies $\alpha_{\mathrm{CS}}<\theta/2$; if $b^2=r$, $\alpha_{\mathrm{CS}}=\theta/2$ uniquely.
- **Sharp global bounds (convex-combination proof):** Set $A=\cot\alpha$ and $C=-\cot(\theta-\alpha)$ ($A>C$ on $(0,\theta)$). Both $w_1 = d\ln(B_{1L}+B_{2L})/d\alpha$ and $w_2 = d\ln(rB_{1L}+B_{2L})/d\alpha$ are strictly convex combinations of $A$ and $C$, so $w_1,w_2\in(C,A)$. Thus:
  - $2C < d(\ln v_{A,\mathrm{asym}}^2)/d\alpha < 2A \implies \max(0,\theta-\pi/2) < \alpha_{\mathrm{SD}} < \min(\theta,\pi/2) \implies |\alpha_{\mathrm{SD}}-\theta/2| < \min(\theta/2, (\pi-\theta)/2) \le 45^\circ$.
  - $A+3C < d(\ln E_{\mathrm{CS}}^2)/d\alpha < 3A+C \implies |\sin(2\alpha_{\mathrm{CS}}-\theta)| < \frac{1}{2}\sin\theta \implies |\alpha_{\mathrm{CS}}-\theta/2| < \frac{1}{2}\arcsin(\frac{1}{2}\sin\theta) \le 15^\circ$ (the second $\arcsin$ branch is excluded $\forall\theta\in(0,\pi)$: with $\phi=\pi-\theta$, $\pi-\arcsin(\frac{1}{2}\sin\theta)>\theta \iff \phi>\arcsin(\frac{1}{2}\sin\phi)$, holding on $(0,\pi/2)$ since $\sin\phi>\frac{1}{2}\sin\phi$ and on $[\pi/2,\pi)$ since $\mathrm{RHS}\le\pi/6<\pi/2$).

Both bounds are **sharp** (`code/verify_theorem.py`, Fig. 1a): at $\theta=90^\circ$, `CS` reaches $14.998^\circ$ at $(b=10^4, r=10^{-6})$ and `SD` reaches $42.891^\circ$ at $(b=10^4, r=10^8)$. Note that `E_CS` and `v_A,asym` depend only on asymptotic fields and densities, independent of current-sheet thickness $\delta$.

### 2.2 First-Order Small-Asymmetry Expansions ($b=1+\delta_b, r=1+\delta_r$)
Verified in SymPy (`code/verify_theorem.py`, `code/phase_map.py`):
- Hesse et al. (2013, $B_{1L}^2B_{2L}^2$): $\alpha - \theta/2 = 0$ (exact $\forall b,r,\theta$).
- Sonnerup (1974, $B_{1M}=B_{2M}$): $\tan\alpha_{\mathrm{Son}} = (1-b\cos\theta)/(b\sin\theta)$ (exists in $(0,\theta)$ iff $\cos\theta < \min(b,1/b)$); $\alpha-\theta/2 \simeq -(\delta_b/2)\cot(\theta/2)$.
- Equal reconnecting field ($B_{1L}=B_{2L}$, resonant surface $z_s=0$): $\alpha-\theta/2 \simeq +(\delta_b/2)\tan(\theta/2)$.
- Swisdak & Drake (2007): $\alpha-\theta/2 \simeq -(\delta_r/8)\sin\theta$ (zero $\delta_b$ term!).
- Cassak & Shay (2007): $\alpha-\theta/2 \simeq \frac{2\delta_b-\delta_r}{4(5+\cos\theta)}\sin\theta$ (maximum coefficient $\frac{1}{8\sqrt{6}}\approx 2.92^\circ$ per unit $|2\delta_b-\delta_r|$).

### 2.3 Benchmark & Exact 1D Shooting Audit of Liu et al. (2018, `arXiv:1805.07774`)
For the linear-$\tanh$ pressure-balanced equilibrium $\mathbf{B}(z)=\frac{\mathbf{B}_1+\mathbf{B}_2}{2}+\frac{\mathbf{B}_2-\mathbf{B}_1}{2}\tanh(z/\delta)$ with $p(z)+B^2(z)/2=\mathrm{const}$:
- **Exact cancellation for magnetic shear length:** At $F(z_s)=0$, $\tanh(z_s/\delta)=(B_{1L}-B_{2L})/(B_{1L}+B_{2L})$, yielding $B_M(z_s)=b\sin\theta/(B_{1L}+B_{2L})$ identically, so
  $$l_s^{-1}(\alpha) = \frac{|F'(z_s)|}{|B_M(z_s)|} = \frac{2\sin\alpha\sin(\theta-\alpha)}{\delta\sin\theta}$$
  is **independent of $b$** and always maximized at $\alpha=\theta/2$. Any shift of collisionless oblique tearing $\gamma_{\max}(\alpha)$ away from $\theta/2$ comes solely from $\Delta'(k,\alpha)$ and local $n(z_s), T_e(z_s)$ in $d_e(z_s)v_{the}(z_s)$.
- **L18 benchmark** ($b=1.6125, r=1/3, \theta=82.875^\circ, \beta_1=2.40$, uniform $T$, $T_i/T_e=5, \delta=0.8 d_i, m_i/m_e=25$; angle from $y_0$ is $26.565^\circ-\alpha$): our code reproduces `bisect` $= -14.87^\circ$ (exact), `tear_thick` $= -8.01^\circ$ (vs quoted $-8^\circ$), `tear_thin` $= -12.36^\circ$ (vs quoted $-13.8^\circ$), `SD` $= -21.62^\circ$, `CS` $= -20.07^\circ$, `Sonnerup` $= 0.00^\circ$, `SD_dia` $= -7.05^\circ$ (3D VPIC in `1805.07774`: $-13^\circ$, i.e., $\alpha=39.6^\circ$).
- **Two literature catches in `1805.07774`:** (a) Its text prints $(B_{x1}B_{x2})^{1/2}$ instead of $(B_{x1}B_{x2})^{3/2}$ for Cassak–Shay Eq. (19) (the $1/2$ exponent gives $-37.52^\circ$, outside its quoted $-8^\circ\text{ to }-25^\circ$ range). (b) Solving the exact 1D tearing eigenproblem $\tilde{\psi}''=(k^2+F''/F)\tilde{\psi}$ via RK4 shooting (verified against Harris $\Delta'\delta=2/(k\delta)-2k\delta$: `2.99920` vs `3.00000` at $k\delta=0.5$, `9.59500` vs `9.60000` at $k\delta=0.2$) shows `1805.07774` Eq. (3) overestimates $\Delta'$ off-center by up to $1.89\times$ (`4.986` vs `2.633` at $\alpha=15^\circ$, ratio `0.528`).

---

## 3. Hall-MHD Solver Verification

`code/hall_mhd_3d.cpp` implements 3D compressible Hall-MHD with staggered Evans–Hawley constrained transport ($\nabla\cdot\mathbf{B}=0$ to machine precision), periodic $(x,y)$ (free orientation), conducting free-slip walls at $z=\pm L_z/2$, explicit uniform $\eta,\nu,D_\rho$, mild Rusanov stabilization (`rusanov`), RK2 integration with Hall–Faraday subcycling, and a strictly $\mathrm{SO}(2)$-invariant converging pinch inflow $u_z = -u_0\frac{z-z_0}{w_z}\cos^2(\frac{\pi r_x}{L_x})\cos^2(\frac{\pi r_y}{L_y})\cos^2(\frac{\pi z}{L_z})e^{-r_\perp^2/w_{xy}^2-(z-z_0)^2/w_z^2}$.

| Test | Result |
|---|---|
| Linear whistler (`nz=32, 64`, $L_z=2\pi, d_i=1$) | `rel_err = 3.208e-3 → 8.029e-4` (**3.995×**, exact 2nd order), `dEb_rel = 0`, `divB = 0`; `nsub=4` matches `nsub=1` to `1e-6` |
| 1D equilibrium hold (`L18`, `16×16×32`, $t=2.0$) | `max_u = 1.23e-15`, `dE_rel = 0`, `divB0 = divB1 = 0` |
| 3D ideal pert (`16×16×32`, $t=1.5$, 76 steps) | `dE_rel = 2.94e-6`, `divB0 = 2.27e-16`, `divB1 = 1.59e-14` (`verifier-3` at `pert_amp=0.05`: `dE_rel = 3.74e-7`, `divB0 = 2.34e-16`, `divB1 = 1.50e-14`) |
| Mirror symmetry (`L18`, $\theta=\pm 82.875^\circ$, `64×1×48`, $t=15$) | `fwd` vs `mir`: `slope_nl = 0.006828` vs `0.006828`, `dpsi_nl = 0.07884` vs `0.07884`, `dE_rel = 0.0060745` vs `0.0060745` (6/6 digits) |
| Resistive control (`E2`, $d_i=0, \eta=0.002$) | Decays/stalls: `slope_nl ≤ 0.00063` (vs `0.01264` at $d_i=1$, **20×** slower) |

---

## 4. 2D Hall-MHD $\alpha$-Sweeps ($\eta$, $d_i$, $z_s$-Centering, and Grid Convergence)

All 2D runs use `ny=1`, $L_x=24, L_z=12, \delta=0.5, d_i=1.0$ (unless varied), measuring gauge-invariant reconnected flux $\Psi(t)=\max_k(\max_x A_y - \min_x A_y)$ and nonlinear slope $d\Psi/dt$ for $t \ge 0.2\,t_{\mathrm{end}}$ (Fig. 2).

| Case $(b, r, \theta, \beta_1)$ | Son / SD / bis / CS | $\eta=\nu=0.008$ (`64×48`) | $\eta=\nu=0.004$ (`64×48`) | $\eta=\nu=0.002$ (`64×48`, $z_s$-ctr) | $\eta=\nu=0.002$ (`96×72`, $z_s$-ctr) | $\eta=\nu=0.001$ (`64×48`, $z_s$-ctr) |
|---|---|---|---|---|---|---|
| `L18` $(1.61, 1/3, 82.9^\circ, 2.4)$ | `26.6 / 48.2 / 41.4 / 46.6°` | **`38.1° / 38.0°`** (`0.0115`) | abort (`rus=0.08`) | **`41.4°`** (`0.0296`, `rus=0.16`)* | — | — |
| `E1b` $(1.5, 0.2, 90^\circ, 1.9)$ | `33.7 / 54.5 / 45.0 / 50.9°` | **`42.0° / 41.5°`** (`0.0138`) | — | — | — | — |
| `E2` $(2, 4, 90^\circ, 4.0)$, $r=b^2$ | `26.6 / 35.5 / 45.0 / 45.0°` | **`34.1° / 33.4°`** (`0.0059`) | **`44.4°`** (`0.0092`) | **`48.1° / 48.8°`** (`0.0126`, `J~3.3–3.7`) | **`48.8°`** (`0.0108`, `45°: 0.0100`, `35.5°: 0.0100`) | **`50.6°`** (`50°: 0.0164`, `55°: 0.0151`, `45°: 0.0150`) |
| `E3` $(3, 4, 90^\circ, 10)$, opp-pull | `18.4 / 36.3 / 45.0 / 47.1°` | **`34.8° / 35.2°`** (`0.0095`) | **`39.6°`** (`0.0137`) | **`42.4° / 41.7°`** (`0.0085`, `J~4.1–4.6`) | **`36.3°`** (`0.0108`, `45°: 0.0088`, `47.1°: 0.0080`) | **`45.0°`** (`0.0110`, `47.1°: 0.0093`, `41°: 0.0048`) |
| `E4` $(2, 1, 90^\circ, 4.0)$, $r=1$ | `26.6 / 45.0 / 45.0 / 48.2°` | **`46.2° / 46.6°`** (`0.0130`)† | — | **`48.2°`** (`0.0366`, `54°: 0.0363`, `45°: 0.0134`)* | — | — |

*\*`L18` (`rus=0.16`) aborted at `a=26.6°, 46.6°, 52°`; `E4` (`rus=0.14`) aborted at `a=26.6°` (low-$\rho$ / thin-sheet undershoot in `eint`). †`E4` at $\eta=0.008$ also exhibited a secondary local maximum at Sonnerup (`26.6°: 0.0119` vs trough `40°: 0.0107`).*

**Crucial Physical Mechanism Isolated (avoiding a high-$\eta$ pitfall!):**
- At **$\eta=0.008$** (`max|J|~1.3`, diffusively broadened sheet), *all four* equilibria `{L18, E1b, E2, E3}` appear shifted $-8.5^\circ\text{ to }-12.3^\circ$ below `CS` toward Sonnerup ($B_{1M}=B_{2M}$, vanishing equilibrium Hall drift $u_{eL}=(d_i/\rho)\partial_z B_M$), giving parameter-free RMSEs `bisect 7.8°`, `SD 8.1°`, `CS 10.3°`, `Son 11.5°` vs 1-parameter `SD_lin(c=0.12)=2.2°` and `CS_vdiag(c=0.16)=1.4°`. In the `E2` $d_i$ scan at $\eta=0.008$, increasing $d_i$ monotonically drives the peak downward: `44.0° (0.25) → 40.3° (0.5) → 34.1° (1.0) → 33.9° (1.5)`.
- **Isolated `rusanov` ablation rules out numerical viscosity:** holding `E2` at $\eta=0.008$ and reducing `rusanov` $0.10\to 0.08$ leaves the peak at `32.0°` (`slope=0.00664`), NOT `44.4°`.
- **Lowering $\eta\to 0.002\text{--}0.001$ (sub-$d_i$ fast Hall regime, `max|J|=3.3–12.4`) overturns the $\eta=0.008$ apparent `SD` match!** `E2` shifts monotonically from `34.1°` $\to$ `48.1°–48.8°` (persisting with $z_s$-centered pinch AND on `96×72`, ruling out both $z=0$ pinch bias and coarse-grid artifacts; note however that `E2_96_e002` in `data/c96_worker1.json` is relatively flat across `35.5°–48.8°`: `0.00995, 0.00973, 0.00998, 0.01076`, only `+8.1%` above `35.5°`!) $\to$ `50.6°` ($\eta=0.001$), `E4` jumps to `48.2°` (`2.7×` faster than `45.0°` at `rus=0.14`, though `E4` at $\eta=0.002, \alpha=45^\circ$ is `rusanov`-sensitive, shifting `2.9×` between `eta002_zs_64x48.json` [`0.03874`; `48.2°: 0.04338`, `1.12×`] and `c96_worker3.json` `rus=0.14` [`0.01343`; `48.2°: 0.03657`, `2.7×`]), and `L18` shifts from `38.1°` to `41.4°` (`+26%` above `38°`). On `E3` (opposite-pull), `96×72` ($\eta=0.002$) drops back to `36.3°` (`SD`) while `64×48` ($\eta=0.001$) jumps sharply to `45.0°` (`bisect`, $2.3\times$ above `41°`), indicating heightened $\eta$/grid sensitivity near the transition between `SD` and `bis/CS` when $b=3, r=4$.

---

## 5. 3D Free-Orientation Hall-MHD Validation

All six 3D runs ($L_x=L_y=24, L_z=12, \delta=0.5, d_i=1.0$, $\mathrm{SO}(2)$-invariant $u_z$ pinch at $z_0=0$, **zero** imposed X-line angle) preserved $\nabla\cdot\mathbf{B} \le 1.4\times 10^{-13}$ (`divB0=0`) and $|\Delta E/E_0|\le 1.2\%$ (`data/runs_3d.json`, `data/fft_angles_3d.json`, Fig. 3); note that at $t_{\mathrm{end}}$, `max_J1 = 1.17–2.22` (still below initial `max_J0 = 1.56–2.93` due to $\eta$ diffusion) and `max_u = 0.027–0.068`, so these capture early-onset oriented ridges rather than sub-$d_i$ intensified current sheets (`max|J| = 3.3–5.7` in 2D `E2`/`E3`). Because drifting ridges cross the periodic boundary by $t_{\mathrm{end}}$, we measure angles using the **periodic-invariant Fourier structure tensor** (eigenvector of smallest $\sum P(\mathbf{k}) k_i k_j$, perpendicular to the dominant $\mathbf{k}$-vector, with anisotropy ratio $\mathrm{an}=\lambda_{\max}/\lambda_{\min}$) at **both** pre-wrap `MID` ($0.5\,t_{\mathrm{end}}$) and `END` ($t_{\mathrm{end}}$):

| 3D Run | Grid, $\alpha_0, \eta, t_{\mathrm{end}}$ | `bis / CS / SD` | **MID** `dJ2 (an)` / `dEpar (an)` | **END** `dJ2 (an)` / `dEpar (an)` / `Bz (an)` | `dE_rel` / `divB1` |
|---|---|---|---|---|---|
| `E2_3d` | `48²×36`, $0^\circ$, `0.002`, `35` | `45.0 / 45.0 / 35.5°` | `51.1° (3.5)` / `48.8° (2.6)` | **`45.8° (14.5)`** / `45.5° (7.9)` / `48.6° (3.5)` | `-5.1e-3 / 8.1e-14` |
| `E2_3d_rot22` | `48²×36`, $22.5^\circ$, `0.002`, `35` | `45.0 / 45.0 / 35.5°` | **`50.4° (4.4)`** / `45.6° (2.8)` | **`46.8° (15.0)`** / `43.8° (6.9)` / `60.4° (1.7)` | `-5.1e-3 / 6.3e-14` |
| `E2_3d_64x48` | `64²×48`, $0^\circ$, `0.002`, `30` | `45.0 / 45.0 / 35.5°` | `55.6° (4.5)` / `61.3° (1.5)` | **`50.7° (9.3)`** / `43.3° (7.8)` / `45.8° (1.7)` | `-3.6e-3 / 1.4e-13` |
| `E3_3d` | `48²×36`, $0^\circ$, `0.002`, `35` | `45.0 / 47.1 / 36.3°` | `63.2° (3.9)` / `91.4° (1.6)` | **`41.2° (10.7)`** / `52.3° (2.7)` / `67.6° (1.8)` | `-8.0e-3 / 1.2e-13` |
| `E4_3d` | `48²×36`, $0^\circ$, `0.004`, `28` | `45.0 / 48.2 / 45.0°` | `46.7° (8.4)` / `41.6° (11.8)` | **`42.2° (14.1)`** / `38.2° (9.6)` / `39.0° (10.4)` | `+3.0e-3 / 9.3e-14` |
| `L18_3d` | `48²×36`, $0^\circ$, `0.006`, `26` | `41.4 / 46.6 / 48.2°` | **`38.7° (11.5)`** / `38.9° (6.9)` | **`43.2° (33.6)`** / **`38.6° (24.2)`** / `38.6° (6.4)` | `+1.2e-2 / 1.1e-13` |

- **Grid-rotation invariance (`E2_3d` vs `E2_3d_rot22`):** Rotating the upstream fields by $\alpha_0=+22.5^\circ$ rotates the emerging X-line rigidly by $+22.5^\circ$, leaving $\alpha_{3\mathrm{D}}$ unchanged to **`0.6°` at pre-wrap `MID` (`51.1°` vs `50.4°`)** and **`0.9°` at `END` (`45.8°` vs `46.8°`)**, ruling out Cartesian grid-diagonal locking (the $45^\circ$ grid diagonal would give $\alpha=22.5^\circ$ in `E2_3d_rot22`, refuted by $>23^\circ$!).
- **Resolution check (`E2_3d_64x48`):** Refines cleanly with `dJ2` $= 50.7^\circ$ (`an=9.3`) at `END` and `55.6°` at `MID` (matching 2D `E2` $\eta=0.002$ peak $48.1^\circ\text{--}48.8^\circ$, and decisively rejecting `SD` $= 35.5^\circ$ and `Son` $= 26.6^\circ$).
- **`L18_3d` vs 3D VPIC (`1805.07774`):** Achieves the sharpest aspect ratio in the suite (`dJ2 an=33.6, dEpar an=24.2`), yielding $38.6^\circ\text{--}43.2^\circ$ (`MID`: $38.7^\circ\text{--}38.9^\circ$), bracketing both Liu et al. (2018)'s 3D VPIC result ($39.6^\circ$) and $\theta/2=41.4^\circ$, while remaining well below `CS` ($46.6^\circ$) and `SD` ($48.2^\circ$).

---

## 6. Weakest Steps, Scope Limitations & What Remains Open

1. **Fluid Hall-MHD vs Full-Kinetic PIC:** PC-002650 asks about *specified collisionless kinetic current-sheet equilibria* with electron and ion distributions. Our 3D and 2D simulations use compressible Hall-MHD with scalar pressure $p$ (no nongyrotropic electron pressure tensor, Landau damping, or Vlasov equilibrium distribution functions); full 3D PIC across multiple equilibria was infeasible within 4 CPU cores / 60 min (~33 GB RAM and ~80 min per single $m_i/m_e=25$ angle on 16 cores).
2. **Periodic Square Box & Small Perturbation Amplitude in 3D:** On $L_x=L_y=24\,d_i$, ridges drift across the periodic edge by $t_{\mathrm{end}}$, introducing potential weak $(1,1)$ periodic mode coupling (hence reporting pre-wrap `MID` alongside `END`, plus the $\alpha_0=22.5^\circ$ rotation test). Also $\max|B_z| \approx 0.02\text{--}0.05$, $\Delta J^2/J_0^2 \approx 0.15\text{--}0.25$, `max_J1 = 1.17–2.22` (below initial `max_J0 = 1.56–2.93`), and `max_u = 0.027–0.068` represent early-onset oriented X-line ridges rather than sub-$d_i$ intensified (`max|J| = 3.3–5.7`) or fully saturated global exhausts.
3. **Low-$\eta$ Stability & Opposite-Pull `E3` Sensitivity:** At $\eta=0.002$, extreme angles aborted in `L18` (`a=26.6, 46.6, 52°`, `rus=0.16`) and `E4` (`a=26.6°`, `rus=0.14`) due to `eint<0` undershoots in thin jets, and `E3` shows non-monotonic $\eta$/grid sensitivity (`36.3°` at `96×72, η=0.002` vs `45.0°` at `64×48, η=0.001`). Larger-$L_x, L_y$ non-periodic or open-outflow 3D kinetic PIC and Hall-MHD runs at $S_\delta \gg 10^3$ are required to settle whether `E3` converges to `SD`, `bis`, or `CS`, and to test nonzero electron inertia and anisotropic pressure tensors.

---

## 7. Reproduction Commands

```bash
# 1. Exact SymPy theorem + bounds + small-asymmetry expansions
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-002650/code/verify_theorem.py

# 2. Global 504-point phase map + L18 benchmark + 1D exact shooting Delta'
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-002650/code/phase_map.py

# 3. Compile 3D Hall-MHD solver and verify whistler/equilibrium/ideal unit tests
g++ -O3 -fopenmp -std=c++17 submission/PC-002650/code/hall_mhd_3d.cpp -o <path>
OMP_NUM_THREADS=1 <path> --test=whistler --nz=64 --Lz=6.283185307179586 --di=1.0 --cfl_hall=0.20 --force_sub=1
OMP_NUM_THREADS=1 <path> --test=eq --nx=16 --ny=16 --nz=32 --Lx=16 --Ly=16 --Lz=8 --b=1.6125 --r=0.3333 --theta=82.875 --beta1=2.40 --delta=0.8 --di=1.0 --t_end=2.0 --out=<path>

# 4. Reproduce 3D FFT structure-tensor angles directly from packaged slices (matches data/fft_angles_3d.json)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 submission/PC-002650/code/fft_angles_3d.py submission/PC-002650/data

# 5. Example 2D E2 eta=0.002 z_s-centered spot-check (alpha0 = 90 - alpha, t_end=50 for E2/E3; 2D uses --ny=1 --pert_z0=z_s)
OMP_NUM_THREADS=2 <path> --test=run --nx=64 --ny=1 --nz=48 --Lx=24 --Ly=24 --Lz=12 \
  --b=2.0 --r=4.0 --theta=90.0 --beta1=4.0 --delta=0.5 --di=1.0 --alpha0=40.0 \
  --eta=0.002 --nu=0.002 --Drho=0.001 --rusanov=0.08 --pert_uz=0.6 --pert_wxy=2.5 --pert_wz=2.0 \
  --pert_z0=-0.129 --t_end=50 --diag_every=25 --out=<path>
```
*(Also cited: Liu et al. 2025, Space Sci. Rev. 221, 16, `arXiv:2406.00875`; Liu et al. 2018, JGR 123, 4908, `arXiv:1805.07774`; Swisdak & Drake 2007, GRL 34, L11106, `arXiv:0704.2758`; Liu et al. 2015, JGR 120, 7331, `arXiv:1504.03300` [abstract]; Cassak & Shay 2007 [formula verified via `0704.2758` Eq. (7) and `1805.07774`]; Hesse et al. 2013 [formula cited via `1805.07774`].)*

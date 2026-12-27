# PC-002650 — Orientation Angle of the Reconnection X-Line in Asymmetric Sheared Magnetic Fields

**Recommended Verdict:** `partial` (exact unconditional analytical theorems + linear oblique-tearing audit + quantitative comparison with Schreier et al. 2010, Aunai et al. 2016, and Liu et al. 2018 + unconverged 2D Hall-MHD grid-convergence audit and exploratory 3D Hall-MHD runs; **no** 3D full-kinetic PIC runs and **no** grid-converged low-resistivity fluid sweeps, so kinetic-equilibrium selection in large 3D domains remains open).

---

## 1. Executive Summary

For a planar asymmetric current sheet separating upstream plasmas $(B_1, \rho_1, p_1)$ and $(B_2, \rho_2, p_2)$ with shear angle $\theta \in (0,\pi)$, field ratio $b \equiv B_2/B_1$, density ratio $r \equiv \rho_2/\rho_1$, and trial X-line angle $\alpha \in (0,\theta)$ measured from $\mathbf{B}_1$ (so $B_{1L}=B_1\sin\alpha$, $B_{2L}=B_2\sin(\theta-\alpha)$, $B_{1M}=B_1\cos\alpha$, $B_{2M}=B_2\cos(\theta-\alpha)$), we combine: (i) **exact unconditional theorems** on the competing asymptotic local criteria, (ii) a **SymPy-verified small-asymmetry expansion, 504-point pressure-balanced phase map, and exact 1D shooting audit** of the Liu et al. (2018, `arXiv:1805.07774`) oblique tearing criterion, (iii) a **quantitative comparison with prior orientation studies** including Schreier et al. (2010, `arXiv:1009.1650`) and Aunai et al. (2016, `doi:10.1017/S0022377816000647`), and (iv) **2D grid-convergence tests and exploratory 3D free-orientation runs** in compressible scalar-pressure Hall-MHD (with Evans–Hawley constrained transport).

**Core Answers:**
1. **Exact Global Sign & Deviation-Bound Theorem (parameter-free, zero numerical assumptions):**
   - **Swisdak & Drake (2007, `arXiv:0704.2758`, max $v_{A,\mathrm{asym}}$):** $\operatorname{sgn}(\alpha_{\mathrm{SD}} - \theta/2) = \operatorname{sgn}(1 - r)$ for all $b>0, r>0, \theta\in(0,\pi)$ (with $\alpha_{\mathrm{SD}} \equiv \theta/2$ identically whenever $r=1$), and
     $$\max\!\left(0,\, \theta - \frac{\pi}{2}\right) < \alpha_{\mathrm{SD}}(b,r,\theta) < \min\!\left(\theta,\, \frac{\pi}{2}\right) \implies \left|\alpha_{\mathrm{SD}} - \frac{\theta}{2}\right| < \min\!\left(\frac{\theta}{2},\, \frac{\pi-\theta}{2}\right) \le 45^\circ.$$
   - **Cassak & Shay (2007, max $E_{\mathrm{CS}} \propto \frac{B_{1L}B_{2L}}{B_{1L}+B_{2L}} v_{A,\mathrm{asym}}$):** $\operatorname{sgn}(\alpha_{\mathrm{CS}} - \theta/2) = \operatorname{sgn}(b^2 - r) = \operatorname{sgn}(v_{A2}^2 - v_{A1}^2)$ for all $b>0, r>0, \theta\in(0,\pi)$ (with $\alpha_{\mathrm{CS}} \equiv \theta/2$ identically whenever $r=b^2$), and
     $$\left|\alpha_{\mathrm{CS}}(b,r,\theta) - \frac{\theta}{2}\right| < \frac{1}{2}\arcsin\!\left(\frac{\sin\theta}{2}\right) \le 15^\circ.$$
   - **Hesse et al. (2013, $E \propto B_{1L}^2 B_{2L}^2$ as cited in `1805.07774`):** $\alpha_{\mathrm{Hesse}} \equiv \theta/2$ identically for all $(b,r,\theta)$.
   - **Exact Opposite-Pull Regime:** $\alpha_{\mathrm{SD}}$ and $\alpha_{\mathrm{CS}}$ lie on **strictly opposite sides** of $\theta/2$ if and only if $r$ lies strictly between $1$ and $b^2$ (i.e., $1 < r < b^2$ for $b>1$, or $b^2 < r < 1$ for $b<1$).
2. **Range Where $\alpha$ Is Near $\theta/2$ ($|\alpha - \theta/2| < 5^\circ$) & Context in Prior Studies:** Across a 504-point pressure-balanced grid ($b\in[1,6], r\in[0.05,4], \theta\in[30^\circ,170^\circ]$), $65.1\%$ (`SD`), $63.5\%$ (`CS`), $65.5\%$ (`tear_thin`), $48.2\%$ (`tear_thick`), $32.7\%$ (`SD_dia`), and $30.2\%$ (`Sonnerup`) stay within $5^\circ$ of $\theta/2$. At small asymmetry ($b=1+\delta_b, r=1+\delta_r$), `SD` shifts by $-(\delta_r/8)\sin\theta$ ($\le 7.16^\circ|\delta_r|$) and `CS` by $\frac{2\delta_b-\delta_r}{4(5+\cos\theta)}\sin\theta$ ($\le 2.92^\circ|2\delta_b-\delta_r|$), while Sonnerup shifts by $-(\delta_b/2)\cot(\theta/2)$ (diverging as $\theta\to 0$). These bounds explain why rate-maximizing 2D plane scans such as Aunai et al. (2016, 2D hybrid) and Liu et al. (2018, 2D/3D PIC) find maxima at or near $\theta/2$, and why Schreier et al. (2010, 3D two-fluid Hall-MHD at $b=\sqrt{3}, r=1/4, \theta=54.74^\circ$, same-side regime $r < 1 < b^2$) could not separate $\alpha_{\mathrm{SD}}=34.30^\circ$ from $\alpha_{\mathrm{CS}}=31.99^\circ$ (quoted $31.7^\circ$) within their $\alpha_{\mathrm{sim}}=35.9^\circ \pm 8.5^\circ$ uncertainty.
3. **2D Hall-MHD Grid-Convergence Audit & Exploratory 3D Runs:** Three-level refinement (`64×48` $\to$ `96×72` $\to$ `128×96`) shows that our low-resistivity 2D compressible Hall-MHD sweeps ($\eta \le 0.004$) are **not grid-converged**, and the apparent coarse-grid upward shift on `E2` and `E3` **reverses back toward $\alpha_{\mathrm{SD}}$** upon refinement (`E2` at $\eta=0.002$: `35.5°` rises `0.00511 → 0.00995 → 0.01369`, overtaking `45.0°` [`0.01249`] and `48.8°` [`0.01065`] at `128×96`; `E2` at $\eta=0.004$: `35.5°` [`0.01321`] overtakes `45.0°` [`0.01079`] at `96×72`; `E3` at $\eta=0.002$: `36.3°` rises `0.00688 → 0.01079 → 0.01767`, overtaking `45.0°` [`0.01175`]). Accordingly, **we withdraw all low-resistivity 2D orientation claims and the claim that the preferred 2D angle depends strongly on resistivity.** Our small-box 3D free-orientation Hall-MHD runs ($24^2\times 12\,d_i$) remain **exploratory**: they stay in a decaying-current early stage ($\max|J|(t_{\mathrm{end}}) < \max|J|(0)$), are subject to coarse periodic-box $k$-quantization, and exhibit substantial time and diagnostic spread (e.g., `E3_3d` spans `41.2°` [`dJ2`], `52.3°` [`dEpar`], and `67.6°` [`Bz`] at end time, vs `63.2°` for `dJ2` at mid time).

---

## 2. Exact Analytical Theorems, Linear Tearing Audit & Prior-Study Benchmarks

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
- **Two literature catches in `1805.07774`:** (a) Its text prints $(B_{x1}B_{x2})^{1/2}$ instead of $(B_{x1}B_{x2})^{3/2}$ for Cassak–Shay Eq. (19) (the $1/2$ exponent gives $-37.52^\circ$, outside its quoted $-8^\circ\text{ to }-25^\circ$ range). (b) Solving the exact 1D tearing eigenproblem $\tilde{\psi}''=(k^2+F''/F)\tilde{\psi}$ via RK4 shooting (verified against Harris $\Delta'\delta=2/(k\delta)-2k\delta$: `2.99920` vs `3.00000` at $k\delta=0.5$, `9.59500` vs `9.60000` at $k\delta=0.2$) shows `1805.07774` Eq. (3) overestimates $\Delta'$ off-center by up to $1.89\times$ (`4.986` vs `2.633` at $\alpha=15^\circ$, ratio `0.528`). Replacing Eq. (3) with exact 1D shooting $\Delta'(k,\alpha)$ maximized over $k$ (`code/phase_map.py --exact-tearing`) pulls `tear_thick` closer to $\theta/2$ in all six benchmark equilibria: `L18` `34.34° → 37.81°` (`+3.47°`, $-11.25^\circ$ from $y_0$), `Sch10` `22.73° → 25.99°` (`+3.26°`), `E1b` `60.52° → 58.92°` (`-1.60°`), `E2` `23.15° → 25.51°` (`+2.36°`), `E3` `25.96° → 28.16°` (`+2.20°`), and `E4` `35.67° → 38.23°` (`+2.56°`).

### 2.4 Comparison with Earlier Orientation Studies (Schreier et al. 2010; Aunai et al. 2016; Liu et al. 2018)

| Study | Model & Geometry | Equilibrium $(b, r, \theta)$ | Analytical Criteria (`bis / SD / CS / Son`) | Reported Orientation & Key Finding | Relation to Present Results |
|---|---|---|---|---|---|
| **Schreier et al. (2010)** (`Phys. Plasmas 17, 110704`, `arXiv:1009.1650`) | 3D two-fluid Hall-MHD (`F3D`, $m_e/m_i=1/25$, $d_e=\Delta=0.2\,d_i$, 4th-order hyperdiffusion $10^{-3}$, no explicit $\eta,\nu$); periodic double sheet $51.2\times 51.2\times 409.6\,d_i$, random noise, $t=201$ | $B_1=\sqrt{3}, B_2=3$ ($b=\sqrt{3}$), $\rho_1=4, \rho_2=1$ ($r=1/4$), $\theta=54.74^\circ$ ($\cos\theta=B_1/B_2$), $\beta_1=8/3$, $\delta=0.5\,d_i$ | `27.4° / 34.3° / 32.0°` [quoted `31.7°`] `/ 0.0°` (same-side regime $r<1<b^2$) | Canny+Hough on $J_{xz}$ isosurfaces gives $\alpha_{\mathrm{sim}}=35.9^\circ\pm 8.5^\circ$: agrees with `SD` ($34.3^\circ$), refutes Sonnerup ($0^\circ$), cannot exclude `CS` ($31.7^\circ$) | Theorem places `Sch10` in the same-side regime ($r<1<b^2$, Fig. 1b), explaining why `SD` and `CS` lie only $2.3^\circ$ apart (`CS` bound $\le 12.05^\circ$ at $\theta=54.74^\circ$). Opposite-pull equilibria ($1<r<b^2$) separate them without $b\gg 1$. Note their long $z$-axis ($409.6\,d_i$) sat at $35.26^\circ$, and $\theta/2=27.4^\circ$ lies right at $1\sigma$. |
| **Aunai et al. (2016)** (`J. Plasma Phys. 82, 535820401`, `doi:10.1017/S0022377816000647`, abstract & citations in `1805.07774`/`2406.00875`) | 2D hybrid (kinetic ions, fluid electrons); plane-orientation scan relative to fixed asymmetric magnetopause-like current sheet | Multiple asymmetric non-coplanar equilibria across shear angles, domain sizes, and plasma asymmetries | `Hesse13`: $\theta/2$; `CS`: $|\alpha_{\mathrm{CS}}-\theta/2|<15^\circ$ ($<5^\circ$ on 63.5% of grid) | Reconnection rate maximized along the **bisector** ($\alpha=\theta/2$), robust across shear angles, domain sizes, and asymmetries | Consistent with `Hesse13` ($\alpha\equiv\theta/2$) and our tight `CS` bound ($\le 2.92^\circ|2\delta_b-\delta_r|$ at small asymmetry, explaining why rate-maximizing 2D scans cluster near $\theta/2$). Contrasts with our explicitly resistive/viscous fluid Hall-MHD 2D sweeps (lacking ion kinetics), which peak below $\theta/2$ toward `SD` at $\eta=0.008$ and fail to converge at $\eta\le 0.004$. |
| **Liu et al. (2018)** (`JGR 123, 4908`, `arXiv:1805.07774`) | 3D & companion 2D full-kinetic PIC (`VPIC`, $m_i/m_e=25$, localized pinch) | `L18`: $b=1.6125, r=1/3, \theta=82.875^\circ, \beta_1=2.40, \delta=0.8\,d_i$ | `41.4° / 48.2° / 46.6° / 26.6°` (`tear_thin` $38.9^\circ$) | 3D PIC selects $\alpha\approx 39.6^\circ$ ($-13^\circ$ from $y_0$), close to $\theta/2$ ($41.4^\circ$) and modified $d_e$-scale oblique tearing; companion 2D scans peak near the same orientation | `L18` also lies in the same-side regime ($r<1<b^2$, Fig. 1b), yet 3D kinetic PIC sits slightly *below* $\theta/2$ (away from both `SD` and `CS`), highlighting the role of kinetic electron/ion physics and oblique tearing absent from scalar-pressure fluid criteria. |

Two conclusions emerge directly from placing Schreier et al. (2010) and Aunai et al. (2016) alongside our analytical bounds (`code/phase_map.py`, Fig. 1b):
1. **Why prior studies could not cleanly separate `SD`, `CS`, and `bisect`:** Both Schreier et al. (2010) (`Sch10`, $b=\sqrt{3}, r=1/4$) and Liu et al. (2018) (`L18`, $b=1.61, r=1/3$) sit in the **same-side-pull quadrant** ($r < 1 < b^2$), where $\alpha_{\mathrm{SD}}$ and $\alpha_{\mathrm{CS}}$ are both pushed above $\theta/2$ and remain within $1.5^\circ\text{--}2.3^\circ$ of each other. Schreier et al. (2010) noted that distinguishing `SD` from `CS` might require extreme $b \gg 1$; our Opposite-Pull Theorem shows that instead choosing $1 < r < b^2$ (e.g., `E3` with $b=3, r=4$) puts them on **strictly opposite sides** of $\theta/2$ (`10.8°` apart at $\theta=90^\circ$) at moderate $b$.
2. **Model-physics and scale gap across fluid, hybrid, and kinetic studies:** Schreier et al.'s 3D Hall-MHD run included finite electron inertia ($d_e=0.2\,d_i$), 4th-order hyperdiffusion without explicit $\eta,\nu$, and a vastly larger $51.2\times 51.2\times 409.6\,d_i$ box evolved to nonlinear saturation ($t=201$), finding agreement with `SD` within $\pm 8.5^\circ$, whereas Aunai et al.'s 2D hybrid scans (kinetic ions, fluid electrons) found the exact bisector $\theta/2$, and Liu et al.'s 3D/2D full-kinetic PIC found $39.6^\circ$ (just below $\theta/2=41.4^\circ$). Resolving whether the `SD` vs `bisect` difference stems from dimensionality (3D free X-line interaction vs 2D imposed plane), electron/ion kinetic physics, or dissipation requires large-domain converged 3D kinetic (and converged low-dissipation Hall-MHD/hybrid) comparisons in the opposite-pull regime $1 < r < b^2$.

---

## 3. Hall-MHD Solver Verification

`code/hall_mhd_3d.cpp` implements 3D compressible Hall-MHD with staggered Evans–Hawley constrained transport ($\nabla\cdot\mathbf{B}=0$ to machine precision), periodic $(x,y)$, conducting free-slip walls at $z=\pm L_z/2$, explicit uniform $\eta,\nu,D_\rho$, optional Rusanov stabilization (`rusanov`), RK2 integration with Hall–Faraday subcycling, and an $\mathrm{SO}(2)$-invariant converging pinch inflow $u_z = -u_0\frac{z-z_0}{w_z}\cos^2(\frac{\pi r_x}{L_x})\cos^2(\frac{\pi r_y}{L_y})\cos^2(\frac{\pi z}{L_z})e^{-r_\perp^2/w_{xy}^2-(z-z_0)^2/w_z^2}$.

| Test | Result |
|---|---|
| Linear whistler (`nz=32, 64`, $L_z=2\pi, d_i=1, \text{nsub}=1$) | `rel_err = 3.2076e-3 → 8.0287e-4` (**3.995×**, exact 2nd order), `dEb_rel = 0`, `divB = 0`; `nsub=4` matches `nsub=1` to `1e-6` |
| 1D equilibrium hold (`L18`, `16×16×32`, $t=2.0$) | `max_u = 1.23e-15`, `dE_rel = 0`, `divB0 = divB1 = 0` |
| 3D ideal pert (`L18`, `16×16×32`, `pert_amp=0.05`, $t=1.5$, 76 steps) | `dE_rel = 3.74e-7`, `divB0 = 2.34e-16`, `divB1 = 1.50e-14` |
| Mirror symmetry (`L18`, $\theta=\pm 82.875^\circ$, `64×1×48`, $t=15$) | `fwd` vs `mir`: `slope_nl = 0.006828` vs `0.006828`, `dpsi_nl = 0.07884` vs `0.07884`, `dE_rel = 0.0060745` vs `0.0060745` (6/6 digits) |
| Resistive control (`E2`, $d_i=0, \eta=0.002$, `64×1×48`) | Decays/stalls: `slope_nl ≤ 0.00063` (vs `0.01264` at $d_i=1$ on the same grid) |

---

## 4. 2D Hall-MHD $\alpha$-Sweeps and Grid-Convergence Audit

All 2D runs use `ny=1`, $L_x=24, L_z=12, \delta=0.5, d_i=1.0$ (unless varied), measuring gauge-invariant reconnected flux $\Psi(t)=\max_k(\max_x A_y - \min_x A_y)$ and linear-fit slope $d\Psi/dt$ over $t \ge 0.2\,t_{\mathrm{end}}$ (`t_end = 50` for `E2`/`E3`, `30` for `E1b`/`L18`).

### 4.1 Three-Level Grid-Convergence Audit (`64×48` $\to$ `96×72` $\to$ `128×96`)
To test whether the coarse-grid (`64×48`) low-resistivity peak shifts were physical or numerical artifacts, we extended both `E2` ($b=2, r=4, \theta=90^\circ$; `SD = 35.5°`, `CS = bis = 45.0°`) and `E3` ($b=3, r=4, \theta=90^\circ$; `SD = 36.3°`, `bis = 45.0°`, `CS = 47.1°`) to `96×72` ($\Delta x=0.25, \Delta z=0.167$) and `128×96` ($\Delta x=0.1875, \Delta z=0.125$) (`code/run_2d_convergence.py`, `data/convergence_2d.json`, Fig. 2):

| Case & $\eta$ | Angle $\alpha$ | `64×48` ($\Delta z=0.25$) `slope (max\|J\|)` | `96×72` ($\Delta z=0.167$) `slope (max\|J\|)` | `128×96` ($\Delta z=0.125$) `slope (max\|J\|)` | Grid Trend & Status |
|---|---|---|---|---|---|
| **`E2`, $\eta=0.002$** (`rus=0.08, z_s`-ctr) | `32.0°` | `0.00405 (3.40)` | — | `0.01152 (7.89)` | `+184%` vs `64×48`; **unconverged** |
| **`E2`, $\eta=0.002$** (`rus=0.08, z_s`-ctr) | **`35.5°` (SD)** | `0.00511 (3.71)` | `0.00995 (4.77)` | **`0.01369 (7.59)`** | `+95%` then `+38%`; **reverses to peak; unconverged** |
| **`E2`, $\eta=0.002$** (`rus=0.08, z_s`-ctr) | `45.0°` (CS=bis) | `0.01232 (3.30)` | `0.00998 (4.40)` | `0.01249 (5.89)` | `-19%` then `+25%`; **unconverged** |
| **`E2`, $\eta=0.002$** (`rus=0.08, z_s`-ctr) | `48.8° / 50°` | **`0.01264 (3.31)`** [`50°`] | **`0.01076 (4.34)`** [`48.8°`] | `0.01065 (5.35)` [`48.8°`] | Falls below `35.5°` by `-22.3%` at `128×96` |
| **`E2`, $\eta=0.004$** (`rus=0.08, z_0=0`) | **`35.5°` (SD)** | `0.00745 (2.80)` | **`0.01321 (3.52)`** | — | **`+77%`; reverses above `45.0°`; unconverged** |
| **`E2`, $\eta=0.004$** (`rus=0.08, z_0=0`) | `45.0°` (CS=bis) | **`0.00921`** | `0.01079 (3.06)` | — | `+17%`; loses to `35.5°` by `-18.4%` at `96×72` |
| **`E2`, $\eta=0.008$** (`rus=0.10, z_0=0`) | `32.0°` | `0.00588` | **`0.00764 (2.71)`** | — | `+30%`; peak stays near `32°–35.5°` |
| **`E2`, $\eta=0.008$** (`rus=0.10, z_0=0`) | **`35.5°` (SD)** | **`0.00591`** | `0.00749 (2.69)` | **`0.00852 (2.79)`** | `+27%` then `+14%` ($\mathcal{O}(\Delta)$ Rusanov); `35.5°/45°` = `1.24 → 1.37 → 1.44` |
| **`E2`, $\eta=0.008$** (`rus=0.10, z_0=0`) | `40.0° / 45.0°` | `0.00549 / 0.00476` | `0.00675 / 0.00548` | `— / 0.00593 (2.69)` | `45°`: `+15%` then `+8.3%` ($\mathcal{O}(\Delta)$ Rusanov) |
| **`E3`, $\eta=0.002$** (`rus=0.08, z_s`-ctr) | **`36.3°` (SD)** | `0.00688 (4.44)` | **`0.01079 (7.14)`** | **`0.01767 (12.18)`** | `+57%` then `+64%`; **reverses to peak; unconverged** |
| **`E3`, $\eta=0.002$** (`rus=0.08, z_s`-ctr) | `45.0°` (bis) | **`0.00830 (4.05)`** | `0.00882 (5.99)` | `0.01175 (6.62)` | `+6%` then `+33%`; loses to `36.3°` by `-33.5%` |
| **`E3`, $\eta=0.004$** (`rus=0.08, z_0=0`) | **`36.3°` (SD)** | `0.01294` | **`0.02173 (6.05)`** | — | **`+68%`; reverses above `41.0°`; unconverged** |
| **`E3`, $\eta=0.004$** (`rus=0.08, z_0=0`) | `41.0°` (`64×48` pk) | **`0.01375`** | `0.01775 (4.97)` | — | `+29%`; loses to `36.3°` by `-18.3%` at `96×72` |
| **`E3`, $\eta=0.008$** (`rus=0.10, z_0=0`) | **`36.3°` (SD)** | **`0.00952`** | **`0.01466 (3.43)`** | — | `+54%`; `36.3°/45°` ratio `1.41 → 1.72` |
| **`E3`, $\eta=0.008$** (`rus=0.10, z_0=0`) | `45.0°` (bis) | `0.00674` | `0.00850 (3.23)` | — | `+26%`; rate $\Delta$-dependent |
| **`E2`, $\eta=0.008$** (`rus=0, \nu=0.025, D_\rho=0.015`) | **`35.5°` (SD)** | **`0.00654 (2.63)`** | **`0.00654 (2.60)`** | — | **`-0.02%` (4-digit converged!); beats `45°` by `+32.6%`** |
| **`E2`, $\eta=0.008$** (`rus=0, \nu=0.025, D_\rho=0.015`) | `45.0°` (CS=bis) | `0.00527 (2.58)` | `0.00493 (2.55)` | — | `-6.4%` ($\Delta$-independent PDE converged) |
| **`E2`, $\eta=0.002$** (`rus=0, \nu=0.025, D_\rho=0.015`) | **`35.5°` (SD)** | `0.00500 (3.55)` | **`0.01027 (4.30)`** | — | **`+105%`; reverses above `45.0°` even with `rus=0`!** |
| **`E2`, $\eta=0.002$** (`rus=0, \nu=0.025, D_\rho=0.015`) | `45.0°` (CS=bis) | **`0.01115 (3.35)`** | `0.00906 (4.34)` | — | `-18.8%`; loses to `35.5°` by `-11.7%` at `96×72` |
| **`E3`, $\eta=0.008$** (`rus=0, \nu=0.025, D_\rho=0.015`) | **`36.3°` (SD)** | **`0.01515 (3.31)`** | **`0.01657 (3.31)`** | — | `+9.4%` (`max\|J\|` identical `3.31`); beats `45°` by `+83.7%` |
| **`E3`, $\eta=0.008$** (`rus=0, \nu=0.025, D_\rho=0.015`) | `45.0°` (bis) | `0.01009 (3.17)` | `0.00902 (3.16)` | — | `-10.6%` (`max\|J\|` `3.17 → 3.16`) |
| **`E3`, $\eta=0.002$** (`rus=0, \nu=0.025, D_\rho=0.015`) | **`36.3°` (SD)** | **`0.00870 (4.24)`** | **`0.01166 (7.61)`** | — | `+34.1%` (**unconverged**); beats `45°` (`1.54×`) at both grids |
| **`E3`, $\eta=0.002$** (`rus=0, \nu=0.025, D_\rho=0.015`) | `45.0°` (bis) | `0.00563 (3.90)` | `0.00756 (12.81)` | — | `+34.4%` (`max\|J\|` triples); **unconverged** |

### 4.2 Cause of Non-Convergence and Withdrawal of Low-$\eta$ Resistivity-Shift Claims
1. **Complete reversal of the coarse-grid upward shift:** On `64×48`, lowering $\eta$ from `0.008` to `0.004` and `0.002` produced an apparent upward shift of $\alpha_{\mathrm{peak}}$ on `E2` (`34.1° → 44.4° → 48.1°–48.8°`, and `50.6°` at $\eta=0.001$) and `E3` (`34.8° → 39.6° → 42.4°`, and `45.0°` at $\eta=0.001$). Grid refinement refutes that shift in every tested case (Fig. 2c):
   - On `E2` at $\eta=0.004$, refining from `64×48` to `96×72` causes `35.5°` (`0.00745 → 0.01321`, `+77%`) to overtake `45.0°` (`0.00921 → 0.01079`, `+17%`) by `+22.5%`.
   - On `E3` at $\eta=0.004$, refining from `64×48` to `96×72` similarly causes `36.3°` (`0.01294 → 0.02173`, `+68%`) to overtake the `64×48` peak at `41.0°` (`0.01375 → 0.01775`, `+29%`) by `+22.4%`.
   - On `E2` at $\eta=0.002$, refining `64×48 → 96×72 → 128×96` flips `slope(35.5°)/slope(48.8°–50°)` from `0.40 → 0.93 → 1.29`, so `35.5°` (`0.01369`) overtakes `45.0°` (`0.01249`, `+9.7%`), `48.8°` (`0.01065`, `+28.6%`), and `32.0°` (`0.01152`, `+18.9%`).
   - On `E3` at $\eta=0.002$, `slope(36.3°)/slope(45.0°)` flips from `0.83` (`64×48`) to `1.22` (`96×72`) and `1.50` (`128×96`).
2. **Error separation (Rusanov $\mathcal{O}(\Delta)$ diffusion vs pure spatial under-resolution):** In `code/hall_mhd_3d.cpp`, setting `rusanov = 0` with low explicit viscosity ($\nu = 0.002\text{--}0.008, D_\rho = 0.001\text{--}0.002$) aborts on grid-scale oscillations (`rho → 0` or `eint < 0`) across all four `E2` `64×48` checks (`data/convergence_2d.json`). Adding `rusanov = 0.08–0.10` stabilizes the run via grid-proportional diffusivity $\nu_{\mathrm{num},z} = \frac{1}{2}\,\text{rusanov}\cdot c_f\,\Delta z \approx 0.02\text{--}0.03$ on `64×48`. To separate $\mathcal{O}(\Delta)$ Rusanov drift from spatial truncation error of the current sheet, we ran a strictly $\Delta$-independent PDE control (`rusanov = 0`, elevated fixed explicit $\nu = 0.025, D_\rho = 0.015$) on `E2` at `64×48` and `96×72`:
   - At $\eta = 0.008$, removing Rusanov eliminates grid drift cleanly: on `E2`, `35.5°` converges to **4 digits** (`0.006541 → 0.006540`, `-0.02%`) and `45.0°` settles within `-6.4%` (`0.005272 → 0.004932`), confirming that the `+27% → +14%` rate growth at $\eta=0.008$ was $\mathcal{O}(\Delta)$ Rusanov drift and that the converged $\eta=0.008, \nu=0.025$ solution favors `35.5°` (`SD`) over `45.0°` by `+32.6%`; similarly on `E3`, `max|J|` is grid-invariant (`3.31 → 3.31` at `36.3°`, `3.17 → 3.16` at `45.0°`) with `36.3°` ahead by `+83.7%`.
   - At $\eta = 0.002$, even with `rusanov = 0` (zero grid-dependent diffusion), refining `64×48 → 96×72` **still doubles** `E2` `35.5°` (`0.005002 → 0.010268`, `+105%`) and drops `45.0°` (`0.011154 → 0.009062`, `-18.8%`), immediately reversing the peak back to `35.5°` (`+13.3%` above `45.0°`); on `E3` at $\eta = 0.002$ (`rusanov = 0`), `36.3°` already beats `45.0°` by `1.54×` on both `64×48` (`0.00870` vs `0.00563`) and `96×72` (`0.01166` vs `0.00756`), while both rates jump `+34%` and `max|J|` jumps to `7.61–12.81` (confirming persistent non-convergence at $\eta=0.002$ and zero upward shift with decreasing $\eta$). This isolates pure **spatial under-resolution of the sharper sub-$\delta$ current layer on `64×48`** as the direct cause of the spurious coarse-grid upward peak shift.
3. **Scope of withdrawal:** Because even at `128×96` the $\eta=0.002$ rates still grow by `+38%` (`E2` `35.5°`) and `+64%` (`E3` `36.3°`) from `96×72`—while at $\eta=0.008$, `E2` `35.5°` (`0.00591 → 0.00749 → 0.00852`) and `45.0°` (`0.00476 → 0.00548 → 0.00593`) exhibit slow $\mathcal{O}(\Delta)$ Rusanov drift (`+14%` and `+8.3%` from `96×72` to `128×96`, with `35.5°` consistently ahead by `1.24 → 1.37 → 1.44×`)—**we withdraw all orientation claims from the low-resistivity ($\eta \le 0.004$) 2D sweeps** (including the `64×48` $\eta=0.001$ sweeps and the partially aborted `L18`/`E4` $\eta=0.002$ runs in `data/c96_worker1..3.json` and `data/eta002_zs_64x48.json`) and **retract the claim that the preferred angle in 2D depends strongly on resistivity.** For completeness, the historical `64×48` $\eta=0.008$ sweeps (`data/sweeps_2d_64x48.json`, `data/mechanism_64x48.json`: `L18: 38.1°`, `E1b: 42.0°`, `E2: 34.1°`, `E3: 34.8°`, `E4: 46.2°`, and `E2` $d_i$-scan `44.0° → 40.3° → 34.1° → 33.9°`) are retained in `data/` as unconverged resistive-dissipative benchmarks.

---

## 5. Exploratory 3D Free-Orientation Hall-MHD Runs

We present the six 3D free-orientation runs ($L_x=L_y=24, L_z=12, \delta=0.5, d_i=1.0$, $\mathrm{SO}(2)$-invariant $u_z$ pinch at $z_0=0$, zero imposed X-line angle; `data/runs_3d.json`, `data/fft_angles_3d.json`, `code/fft_angles_3d.py --audit`, Fig. 3) strictly as **exploratory numerical experiments**, **not** as confirmation or validation of any orientation criterion. While all six preserve $\nabla\cdot\mathbf{B} \le 1.4\times 10^{-13}$ and $|\Delta E/E_0|\le 1.2\%$, all six remain in a small-amplitude, resistively decaying early stage where $\max|J|$ at $t_{\mathrm{end}}$ is **below** its $t=0$ value (`max_J1 < max_J0`) and late-time velocities are small (`max_u = 0.027–0.068`).

The table below reports the full periodic-invariant Fourier structure-tensor angles (`code/fft_angles_3d.py --audit`) across **all three diagnostics** (`dJ2`, `dEpar`, `Bz`) and **both times** (`MID` $= 0.5\,t_{\mathrm{end}}$, `END` $= t_{\mathrm{end}}$), together with anisotropy ratios (`an`), cross-diagnostic spread at `END`, and temporal drift of `dJ2`:

| 3D Run (Grid, $\alpha_0, \eta, t_{\mathrm{end}}$) | `bis / CS / SD` | **MID** `dJ2 / dEpar / Bz` `(an)` | **END** `dJ2 / dEpar / Bz` `(an)` | `END` diag spread / `dJ2` MID→END | `J0 → J1` (`u1`) |
|---|---|---|---|---|---|
| `E2_3d` (`48²×36`, $0^\circ$, `0.002`, `35`) | `45.0 / 45.0 / 35.5°` | `51.1° (3.5) / 48.8° (2.6) / 108.8° (1.2)` | `45.8° (14.5) / 45.5° (7.9) / 48.6° (3.5)` | `3.2°` / `-5.3°` | `1.96 → 1.81 (0.033)` |
| `E2_3d_rot22` (`48²×36`, $22.5^\circ$, `0.002`, `35`) | `45.0 / 45.0 / 35.5°` | `50.4° (4.4) / 45.6° (2.8) / 105.1° (1.2)` | `46.8° (15.0) / 43.8° (6.9) / 60.4° (1.7)` | `16.7°` / `-3.7°` | `1.66 → 1.60 (0.033)` |
| `E2_3d_64x48` (`64²×48`, $0^\circ$, `0.002`, `30`) | `45.0 / 45.0 / 35.5°` | `55.6° (4.5) / 61.3° (1.5) / 127.1° (1.4)` | `50.7° (9.3) / 43.3° (7.8) / 45.8° (1.7)` | `7.4°` / `-4.9°` | `1.99 → 1.91 (0.027)` |
| `E3_3d` (`48²×36`, $0^\circ$, `0.002`, `35`) | `45.0 / 47.1 / 36.3°` | `63.2° (3.9) / 91.4° (1.6) / 12.7° (1.2)` | `41.2° (10.7) / 52.3° (2.7) / 67.6° (1.8)` | **`26.4°` / `-22.0°`** | `2.93 → 2.22 (0.029)` |
| `E4_3d` (`48²×36`, $0^\circ$, `0.004`, `28`) | `45.0 / 48.2 / 45.0°` | `46.7° (8.4) / 41.6° (11.8) / 42.4° (3.0)` | `42.2° (14.1) / 38.2° (9.6) / 39.0° (10.4)` | `4.1°` / `-4.5°` | `1.96 → 1.77 (0.068)` |
| `L18_3d` (`48²×36`, $0^\circ$, `0.006`, `26`) | `41.4 / 46.6 / 48.2°` | `38.7° (11.5) / 38.9° (6.9) / 41.7° (2.6)` | `43.2° (33.6) / 38.6° (24.2) / 38.6° (6.4)` | `4.6°` / `+4.5°` | `1.56 → 1.17 (0.030)` |

**Why these 3D runs are exploratory rather than confirmatory:**
1. **Large diagnostic, method, and time dependence:** In `E3_3d`, the single quoted `END dJ2` value (`41.2°`, `an=10.7`) is not stable in time or across diagnostics: `dJ2` drifts `-22.0°` from `MID` (`63.2°`, `an=3.9`) to `END`, while `END dEpar` gives `52.3°` (`an=2.7`) and `END Bz` gives `67.6°` (`an=1.8`), a `26.4°` cross-diagnostic spread with weak anisotropies. Even in `E2_3d_64x48`, `END dJ2` (`50.7°`) and `END dEpar` (`43.3°`) differ by `7.4°`, and `E2_3d_rot22` has `END Bz = 60.4°` (`an=1.7`). Real-space interior-disk PCA (`data/runs_3d.json`, `code/analyze_3d.py`) diverges even further once ridges drift across the periodic boundary (e.g., `E3_3d` `END` PCA `117°–127°`, `E4_3d` `140°–144°`).
2. **Coarse periodic-box Fourier mode quantization:** On a $24 \times 24\,d_i$ periodic box, the lowest discrete wavevectors $(m,n)$ have quantized ridge angles separated by $18^\circ\text{--}27^\circ$ (`0°, 26.6°, 45.0°, 63.4°, 90°`). Spectral decomposition (`code/fft_angles_3d.py --audit`) shows that `60.1%` (`E2_3d`), `60.3%` (`E4_3d`), and `79.9%` (`L18_3d`) of total `END dJ2` variance sits in the single diagonal harmonic pair `(+1,-1)/(+2,-2)` ($\alpha=45.0^\circ$), while `E3_3d` splits nearly evenly among three competing discrete modes: `(+1,-1)` at `45.0°` (`24.1%`), `(+1,-2)` at `26.6°` (`23.1%`), and `(+2,-1)` at `63.4°` (`19.9%`). Removing fundamental box modes (`|m|,|n| <= 1`) shifts `END dJ2` and `dEpar` by $\le 1.1^\circ$ (`end_high_k` in `--audit`), showing that higher harmonics follow the same box-quantized ridge rather than an independent localized structure. Although rotating the equilibrium by $\alpha_0 = 22.5^\circ$ (`E2_3d_rot22`) shifts power away from the Cartesian `(1,-1)` diagonal (`46.9%` in `(+2,-1)` at physical $\alpha=40.9^\circ$ and `27.9%` in `(+1,0)/(+2,0)` at $\alpha=67.5^\circ$, yielding `END dJ2 = 46.8°` vs `45.8°` in `E2_3d`), the box remains too small—and the evolution too early and dissipative—to measure converged free-space X-line angles or discriminate between `bisect`, `CS`, and `SD` (in contrast to Schreier et al. 2010's $51.2\times 51.2\times 409.6\,d_i$ hyperdiffusive run to $t=201$ and Liu et al. 2018's 3D VPIC run).
3. **Coarse spatial resolution:** At `48²×36` ($\Delta x=\Delta y=0.5, \Delta z=0.333$) and `64²×48` ($\Delta z=0.25$), the 3D grids are coarser than the 2D grids (`96×72`, `128×96`) that already failed to converge at $\eta=0.002$ (Section 4).

---

## 6. Weakest Steps, Scope Limitations & What Remains Open

1. **Fluid Hall-MHD vs Full-Kinetic Equilibria:** PC-002650 asks for a predictive X-line orientation criterion for *specified collisionless kinetic current-sheet equilibria* with electron and ion distributions. Our numerical tests use compressible Hall-MHD with scalar pressure $p$ (no nongyrotropic electron pressure tensor, kinetic ion gyroradius effects as in Aunai et al. 2016, Landau damping, or Vlasov distribution functions).
2. **Unconverged 2D Sweeps & Rusanov Diffusivity:** Our central-difference Hall-MHD solver requires grid-proportional Rusanov stabilization (`rusanov = 0.08–0.10`), causing reconnection rates to remain unconverged up to `128×96` and reversing the coarse-grid low-$\eta$ upward shift on both `E2` and `E3`. Establishing converged 2D/3D fluid benchmarks requires a low-dissipation shock-capturing or high-order hyperdiffusive scheme (e.g., 4th-order finite differences with hyperdiffusion as in Schreier et al. 2010) at finer resolution.
3. **Small-Box Early-Stage 3D Runs:** Our exploratory 3D runs ($24^2\times 12\,d_i$, $t \le 35$, `max_J1 < max_J0`) exhibit strong periodic $k$-quantization and time/diagnostic dependence (`22°–26°` in `E3_3d`) and cannot discriminate among `bisect`, `CS`, and `SD`. Large-domain, converged 3D full-kinetic PIC (and 3D hybrid / low-dissipation two-fluid) simulations across the opposite-pull regime $1 < r < b^2$ remain open and necessary to resolve the discrepancy between Schreier et al. (2010, `SD`), Aunai et al. (2016, `bisect`), and Liu et al. (2018, `~bisect/oblique tearing`).

---

## 7. Reproduction Commands

Run from the root of the submission folder (replacing `<bin>` with a temporary executable path):

```bash
# 1. Exact SymPy global sign/bound theorems + small-asymmetry expansions
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/verify_theorem.py

# 2. 504-point phase map + L18 & Schreier (2010) benchmarks + exact 1D RK4 shooting Delta' (add --exact-tearing for 6-case peak shifts)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/phase_map.py data/phase_map.json --exact-tearing

# 3. Compile 3D Hall-MHD solver and verify whistler/equilibrium/ideal unit tests
g++ -O3 -fopenmp -std=c++17 -Wall -Wextra code/hall_mhd_3d.cpp -o <bin>
OMP_NUM_THREADS=1 <bin> --test=whistler --nz=32 --Lz=6.283185307179586 --di=1.0 --cfl_hall=0.20 --force_sub=1
OMP_NUM_THREADS=1 <bin> --test=whistler --nz=64 --Lz=6.283185307179586 --di=1.0 --cfl_hall=0.20 --force_sub=1
OMP_NUM_THREADS=1 <bin> --test=eq --nx=16 --ny=16 --nz=32 --Lx=16 --Ly=16 --Lz=8 --b=1.6125 --r=0.3333 --theta=82.875 --beta1=2.40 --delta=0.8 --di=1.0 --t_end=2.0 --out=<tmp_eq>
OMP_NUM_THREADS=1 <bin> --test=ideal --nx=16 --ny=16 --nz=32 --Lx=16 --Ly=16 --Lz=8 --b=1.6125 --r=0.3333 --theta=82.875 --beta1=2.40 --delta=0.8 --di=1.0 --pert_amp=0.05 --t_end=1.5 --out=<tmp_id>

# 4. Reproduce 2D grid-convergence audit (data/convergence_2d.json; use --filter to run one case)
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/run_2d_convergence.py --bin <bin> --out data/convergence_2d.json --workers 2

# 5. Reproduce exploratory 3D Fourier structure-tensor angles & full diagnostic/mode audit
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/fft_angles_3d.py data
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/fft_angles_3d.py data --audit

# 6. Regenerate Figures 1-3 from packaged data
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 code/make_figures.py data .
```

**References:**
- Swisdak & Drake (2007), *Geophys. Res. Lett.* 34, L11106, `arXiv:0704.2758`.
- Cassak & Shay (2007), *Phys. Plasmas* 14, 102114 (formula verified via `0704.2758` Eq. 7, `1009.1650` Eq. 7, and `1805.07774`).
- Schreier, Swisdak, Drake & Cassak (2010), *Phys. Plasmas* 17, 110704, `arXiv:1009.1650`.
- Hesse, Aunai, Zenitani, Kuznetsova & Birn (2013), *Phys. Plasmas* 20, 061210 (formula cited via `1805.07774`).
- Liu, Hesse & Kuznetsova (2015), *J. Geophys. Res.* 120, 7331, `arXiv:1504.03300` [abstract].
- Aunai, Hesse, Lavraud, Dargent & Smets (2016), *J. Plasma Phys.* 82(4), 535820401, `doi:10.1017/S0022377816000647` [abstract via HAL `hal-01551949` and citations in `1805.07774`, `2406.00875`].
- Liu, Hesse, Li, Kuznetsova & Le (2018), *J. Geophys. Res. Space Physics* 123, 4908, `arXiv:1805.07774`.
- Liu et al. (2025), *Space Sci. Rev.* 221, 16, `arXiv:2406.00875`.

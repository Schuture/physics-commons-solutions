# PC-010516: Testing the $L_c \to g\tau^2$ Crossover Mechanism for Vertical Alignment of Settling Droplets at High $Re_\lambda$

- **Verdict**: `partial`
- **Scope**: Analytical spectral identities and multifractal bounds; direct evaluation on Buaria & Sreenivasan (2020) DNS energy spectra ($R_\lambda = 140\text{–}1300$, vector-extracted from arXiv:2004.06274 `spectra.eps` and cross-checked against `phi1.eps`) plus Pope (2000) model extrapolation to $Re_\lambda = 10^4$; exact quadrature of the linearized droplet-flow correlation function Eq. (`real`) of Fouxon, Lee & Lee (2022); and new 3D forced HIT DNS ($N = 64^3\text{–}128^3$, $Re_\lambda = 13.4\text{–}69.0$) plus slanted-gravity settling-droplet directional RDF DNS ($Re_\lambda = 33.4\text{–}48.8$, $Fr = 0.0333, 0.05$, $St = 1.0$) with grid, timestep, box-aspect-ratio, and slant convergence checks.
- **What remains open**: The nonlinear $Re_\lambda \to 10^4$ limit of $g(r, 0)/g(r, \pi/2)$ at fixed $Fr \ll 1$, $St \approx 1$ (including intermittent 4th-order cumulant and sling/caustic effects) is **not** determined here.

---

## Summary of Results

Fouxon, Lee & Lee (*Phys. Rev. Fluids* **7**, 124303, 2022; arXiv:2205.06972, hereafter **FLL22**) conjectured that settling-droplet vertical columns lose their alignment as $Re_\lambda \to 10^4$ (fixed $Fr \ll 1$, $St \approx 1$) when the horizontal correlation length $L_c$ of effective droplet velocity gradients reaches the vertical settling-relaxation length $\ell_g \equiv g\tau^2 = (St^2/Fr)\eta$ (FLL22 Eq. (`lv`)), proposing a power-law growth $L_c^{\mathrm{Eul}}/\eta \propto Re_\lambda^{\Delta_\lambda}$ ($\Delta_\lambda \sim 0.1$) for the Eulerian scale $L_c^{\mathrm{Eul}}$ (FLL22 Eq. (`corl`)).

We show four concrete, reproducible findings that rule out the Eulerian $L_c^{\mathrm{Eul}} \to g\tau^2$ divergence mechanism at fixed $Fr \lesssim 0.06$ (over $R_\lambda \le 1300$ and the tested NDR tails), characterize the exact linearized droplet-flow correlation length $L_c^{\mathrm{drop,int}}(\ell_g)$, and directly test both Eulerian and settling-droplet observables in converged DNS:

1. **Exact isotropic spectral identity, Cauchy–Schwarz bound, and FLL22 factor-of-2 audit** (§1):
   In the standard convention $\frac{1}{2}\langle u^2\rangle = \int_0^\infty E(k)\,dk$, $\varepsilon_0 = 2\nu\int_0^\infty k^2 E(k)\,dk$, FLL22 Eq. (`corl`) reduces identically to
   $$\frac{L_c^{\mathrm{Eul}}}{\eta} = \frac{5\pi}{8}\,\frac{I_1}{\eta I_2} = 10 c_0, \qquad c_0 = \frac{\pi}{16}\,\frac{I_1}{\eta I_2}, \qquad I_n \equiv \int_0^\infty k^n E(k)\,dk.$$
   We note an intermediate factor-of-2 typo in FLL22 (line 286 of arXiv:2205.06972 writes $\int k^2 E\,dk = \varepsilon_0/\nu$ rather than $\varepsilon_0/(2\nu)$), as well as an internal mismatch between FLL22's quoted $c_0 \approx 1.5$ ($L_c = 15\eta$, Fig. 2 caption) and $\alpha = 12 c_0 Fr \approx 13 Fr$ ($c_0 \approx 1.083$, $L_c \approx 10.8\eta$, Fig. 3 caption and $l_c \simeq 10\eta$ in Figs. 4–5). Our $Re_\lambda = 69.0$ DNS directly yields $c_0 = 1.0579$ ($L_c^{\mathrm{Eul}}/\eta = 10.579$, $12c_0 = 12.695$), agreeing with $13 Fr$ to $2.3\%$.
2. **Eulerian $L_c^{\mathrm{Eul}}/\eta$ is UV-dominated and flat across $R_\lambda = 140\text{–}1300$ — it does not grow as $Re_\lambda^{+0.1}$** (§2):
   For any spectrum with inertial scaling $E(k) \propto \varepsilon_0^{2/3} k_L^{\mu_E} k^{-5/3-\mu_E}$ ($\mu_E < 1/3$), both $I_1$ and $I_2$ are UV-dominated at $k\eta = O(1)$, with IR truncation deficit $\Delta(L_c^{\mathrm{Eul}}/\eta) \approx -(15\pi/4) C_K (k_{\min}\eta)^{1/3} \approx -18.6(k_{\min}\eta)^{1/3}$. Under the Frisch–Vergassola multifractal cutoff $\eta_h = L Re^{-1/(1+h)}$, the exact small-$\mu$ log-normal exponent is **negative**, $\Delta_\lambda = -\frac{9}{64}\mu = -0.1406\mu$ (numerically $-0.0357$ for LN $\mu=0.25$, $-0.0285$ for LN $\mu=0.20$, $-0.0373$ for She–Leveque 1994). Evaluated on Buaria & Sreenivasan (2020) spectra ($R_\lambda = 140\text{–}1300$), $L_c^{\mathrm{Eul}}/\eta$ with K41 IR completion ($C_K = 1.58$) is **$15.296\text{–}15.592$** with log–log slope **$-0.0012 \pm 0.0048$** (extrapolated $15.34$ at $10^4$); with intermittency IR slope $\mu_E = 0.036$, **$-0.0066 \pm 0.0066$** ($15.59$ at $10^4$); over the matched window $k\eta \in [0.015, 2.89]$, **$-0.0026 \pm 0.0106$**. The apparent $+0.0739 \pm 0.0090$ slope of the raw box-truncated integral is quantitatively explained by the finite-$R_\lambda$ IR deficit ($15.382 - 17.26(k_{\min}\eta)^{1/3}$, max residual $0.161$). Replacing $k\eta > 1$ by stretched exponentials $\exp(-\beta (k\eta)^\gamma)$ across $\gamma \in [0.25, 1.00]$ shifts $L_c^{\mathrm{Eul}}/\eta$ by only $0.7\%$ ($15.275\text{–}15.389$). Consequently, for any fixed $Fr \lesssim 0.065$ and $St = 1$, $L_c^{\mathrm{Eul}}$ remains strictly below $g\tau^2 = \eta/Fr$ as $Re_\lambda \to \infty$ (within the tested $R_\lambda \le 1300$ spectra and dissipation-range sensitivity).
3. **Exact linearized droplet-flow correlation $C_{\mathrm{drop}}(r_\perp, z; \ell_g)$ scales as $L_c^{\mathrm{drop,int}}/\eta \sim C_{\mathrm{int}} (\ell_g/\eta)^{2/3} \ll \ell_g/\eta$** (§3):
   Substituting isotropic kinematics into FLL22 Eq. (`real`) gives an exact closed-form integral. Its vertical integral correlation length satisfies $L_c^{\mathrm{drop},z}/\ell_g \to 1$ as $\ell_g/\eta \to \infty$, while in the physical cloud order of limits $\eta \ll \ell_g \ll L_{\mathrm{int}}$ ($Re_\lambda \to \infty$ at fixed $Fr \ll 1$, $St = 1$), the **horizontal** integral length scales sub-linearly as
   $$\frac{L_c^{\mathrm{drop,int}}}{\eta} \longrightarrow C_{\mathrm{int}}\left(\frac{\ell_g}{\eta}\right)^{2/3}, \qquad C_{\mathrm{int}} = \frac{C_K K_{\mathrm{ang}}}{4 c_0}, \qquad K_{\mathrm{ang}} = \frac{\pi}{2}\left[B\!\left(\tfrac{1}{3},\tfrac{3}{2}\right) + B\!\left(\tfrac{4}{3},\tfrac{3}{2}\right)\right] \approx 4.685409.$$
   Hence the linearized aspect ratio $L_c^{\mathrm{drop},z}/L_c^{\mathrm{drop,int}}$ **diverges** as $(\ell_g/\eta)^{1/3}$ as $Fr \to 0$ and saturates strictly above the zero-gravity Eulerian baseline $L_c^{\mathrm{Eul},z}/L_c^{\mathrm{Eul},x} = 8/5 = 1.60$ at fixed $Fr$ (Pope $Re_\lambda = 10^4$: $2.48$ at $\ell_g/\eta = 20$, $2.77$ at $30$, $4.04$ at $100$, $9.32$ at $1000$). Even more starkly, the core half-maximum width $r_{\perp,1/2}/\eta$ grows only from $4.62$ ($\ell_g=0$) to $11.73$ ($\ell_g=1000$), while $z_{1/2}/\eta$ reaches $774.1$ ($z_{1/2}/r_{\perp,1/2} = 66.0$). Thus, **within the Gaussian/linearized approximation, $L_c^{\mathrm{drop}}$ never catches up to $g\tau^2$ at fixed $Fr \ll 1$ and $Re_\lambda \to \infty$**; the only order-of-limits regime where $L_c^{\mathrm{drop,int}} \sim \ell_g$ is $\ell_g \gtrsim L_{\mathrm{int}}$ ($Fr \to 0$ at fixed moderate $Re_\lambda$).
4. **Intermittency / 4th-order cumulant breakdown and converged DNS ($Re_\lambda = 13.4\text{–}69.0$)** (§4–§5):
   In contrast to the UV-saturated $L_c^{\mathrm{Eul}}/\eta$ and sub-linear $L_c^{\mathrm{drop,int}}(\ell_g)$, the 4th-order cumulant breakdown ratio of FLL22 Eq. (`fsa`) diverges with $Re_\lambda$ under standard multifractal models ($\gamma(F_4) = +0.415$ LN $\mu=0.25$, $+0.361$ She–Leveque 1994; $\gamma(K_{4,\mathrm{1D}}) = +0.267 / +0.242$). Our forced 3D HIT DNS ($N = 64^3\text{–}128^3$, $k_{\max}\eta = 1.52\text{–}5.80$, $dt/\tau_\eta = 0.022\text{–}0.026$, converged to $0.12\%$ in $dt/2$ and $0.69\%$ in $N=64\to 96$) confirms $L_c^{\mathrm{Eul}}/\eta$ closely tracks the finite-$R_\lambda$ Pope (2000) transient ($6.76 \to 10.58$ over $Re_\lambda = 18.4\text{–}69.0$, matching real-space $L_c^{\mathrm{real}}/\eta = 10.57$ to $0.07\%$ at $Re_\lambda = 69.0$) while $F_{4,\perp} \propto Re_\lambda^{+0.366 \pm 0.052}$ (She–Leveque $+0.361$) and the axis-averaged 4th-order cumulant integrals grow cleanly across $Re_\lambda = 18.4\text{–}69.0$. Direct slanted-gravity settling-droplet DNS ($St = 1.0$, $Fr = 0.05$ and $0.0333$, $N_p = 8192\text{–}16384$) confirms strong vertical alignment in $1 \le r/\eta \le 3$ that is converged in $dt/2$ ($+0.63\%$) and $N=96^3$ ($+0.61\%$), exposes $+9.0\%$ unslanted periodic-wrap inflation ($1.504$ vs $1.379$), shows modest $+4.2\%$ sensitivity to doubling $L_z$ ($az=2.0$: $1.437$), and is flat to modestly increasing from $1.379\text{–}1.437$ ($Re_\lambda = 33.8\text{–}35.3$) to **$1.433\text{–}1.468$** ($Re_\lambda = 48.8$, $L_z$ matched $\ell_g/L_z = 0.168$; see §5 bin-edge/drift caveat).

---

## 1. Exact Isotropic Identities and Factor-of-2 Audit of FLL22

For incompressible 3D homogeneous isotropic turbulence with standard energy spectrum $\frac{1}{2}\langle u_i u_i\rangle = \int_0^\infty E(k)\,dk$ and dissipation rate $\varepsilon_0 = 2\nu \int_0^\infty k^2 E(k)\,dk$, the spectral velocity covariance is $\Phi_{ij}(\mathbf{k}) = \frac{E(k)}{4\pi k^2}(\delta_{ij} - k_i k_j/k^2)$. For horizontal indices $\alpha, \beta \in \{1, 2\}$ and $\mu = k_z / k$:
$$k_\beta^2 (\delta_{\alpha\alpha} - k_\alpha^2/k^2) = k^2(1 - \mu^2)(1 + \mu^2).$$
Therefore the equal-time vertical correlation of horizontal gradients is
$$C_\perp(z) \equiv \langle \nabla_\beta u_\alpha(0)\nabla_\beta u_\alpha(z\hat{\mathbf{z}})\rangle = \frac{1}{2}\int_0^\infty k^2 E(k)\,dk \int_{-1}^{1} (1-\mu^2)(1+\mu^2)\cos(kz\mu)\,d\mu.$$
Using SymPy (verified in `code/analyze_theory.py`):
- **Single-point value ($z = 0$)**: $C_\perp(0) = \frac{4}{5} I_2 = \frac{2}{5}(\varepsilon_0/\nu)$, matching the isotropic tensor contraction $\frac{1}{30}(4\delta_{\alpha\alpha}\delta_{\beta\beta} - \delta_{\alpha\beta}\delta_{\alpha\beta} - \delta_{\alpha\beta}\delta_{\beta\alpha}) = \frac{2}{5}$.
- **Vertical integral**: Since $\int_0^\infty \cos(kz\mu)\,dz = (\pi/k)\delta(\mu)$, $\int_0^\infty C_\perp(z)\,dz = \frac{\pi}{2} I_1$.
- **Horizontal integral (zero-gravity baseline)**: Along $\hat{\mathbf{x}}$, averaging $e^{ikx\sqrt{1-\mu^2}\cos\phi}$ over $\phi$ yields $J_0(kx\sqrt{1-\mu^2})$, and $\int_0^\infty J_0(ax)\,dx = 1/a$, so
  $$\int_0^\infty C_\perp(x\hat{\mathbf{x}})\,dx = I_1 \int_0^1 \sqrt{1-\mu^2}(1+\mu^2)\,d\mu = \frac{5\pi}{16} I_1.$$
- **Resulting correlation lengths and $c_0$**:
  $$\frac{L_c^{\mathrm{Eul}}}{\eta} \equiv \frac{L_c^{\mathrm{Eul},z}}{\eta} = \frac{5\pi}{8}\,\frac{I_1}{\eta I_2} = 10 c_0, \qquad \frac{L_c^{\mathrm{Eul},x}}{\eta} = \frac{25\pi}{64}\,\frac{I_1}{\eta I_2} = \frac{5}{8}\frac{L_c^{\mathrm{Eul},z}}{\eta}, \qquad c_0 = \frac{\pi}{16}\,\frac{I_1}{\eta I_2}.$$
  Hence the exact zero-gravity Eulerian baseline for the vertical-to-horizontal integral length ratio is $L_c^{\mathrm{Eul},z}/L_c^{\mathrm{Eul},x} = \mathbf{8/5 = 1.60}$ (not $1.0$), because restricting indices to $\alpha, \beta \in \{1, 2\}$ breaks rotational symmetry of the test observable even in isotropic turbulence. Also, $L_c^{\mathrm{all}}/L_c^{\mathrm{Eul}} = \frac{4}{5}$ because $\int_0^\infty \langle \nabla_j u_i(0)\nabla_j u_i(z\hat{\mathbf{z}})\rangle\,dz = \pi I_1$ while $\langle |\nabla\mathbf{u}|^2\rangle = 2 I_2$.
- **Distribution-free Cauchy–Schwarz upper bound**: Using $I_1^2 \le I_0 I_2$, $I_0 = \frac{3}{2}u'^2$, $I_2 = \varepsilon_0/(2\nu)$, and $Re_\lambda = u'^2\sqrt{15/(\nu\varepsilon_0)}$ gives
  $$\frac{L_c^{\mathrm{Eul}}}{\eta} \le \frac{5\pi\sqrt{3}}{8\cdot 15^{1/4}}\,Re_\lambda^{1/2} = 1.728095\,Re_\lambda^{1/2}.$$
- **Audit of FLL22 (`arXiv:2205.06972`)**:
  - Eqs. (`ps`) and (`c0`) ($\lambda_1 = \frac{\pi I_1}{8 g\tau}$, $c_0 = \frac{\pi\nu^{1/4} I_1}{8\varepsilon_0^{3/4}}$) are **exact** in the standard convention $\varepsilon_0 = 2\nu I_2$, and $\kappa_{\alpha\beta\alpha\beta} = 8D$ matches the isotropic contraction $(3\delta_{\alpha\alpha}\delta_{\beta\beta} - \delta_{\alpha\beta}\delta_{\alpha\beta} - \delta_{\alpha\beta}\delta_{\beta\alpha}) = 8$ in Eq. (`d01`).
  - Line 286 of `arXiv:2205.06972` contains a factor-of-2 typo in rewriting $c_0 = \frac{\pi I_1}{8\eta I_2}$ via $\int k^2 E\,dk = \varepsilon_0/\nu$ (missing the factor of 2 in $\varepsilon_0 = 2\nu I_2$).
  - FLL22 also quotes $c_0 \approx 1.5$ ($L_c = 15\eta$) from the Fig. 2 fit $|\lambda_3|\tau = 1.5 Fr$ at $Re_\lambda = 70$, while quoting $\alpha = 12 c_0 Fr \approx 13 Fr$ ($c_0 \approx 1.083$, $L_c \approx 10.8\eta$) in lines 76, 422, and 1131 (matching $l_c \simeq 10\eta$ in Figs. 4–5). We do not speculate on the origin of this internal gap; our $Re_\lambda = 69.0$ DNS measures $c_0 = 1.0579$ ($12c_0 = 12.695$, $L_c^{\mathrm{Eul}}/\eta = 10.579$).
  - FLL22's heuristic citing Ishihara et al. (2005) fit $\tilde{\alpha} = 7.3 Re_\lambda^{-0.47} - 2.9$ in $c_0 = \pi\beta/[8(2+\tilde{\alpha})]$ diverges strictly because extending a near-dissipation-range fit to $k \to 0$ crosses the IR divergence threshold $\tilde{\alpha} = -2$ at $Re_\lambda \approx 85$.

---

## 2. UV Saturation of $L_c^{\mathrm{Eul}}/\eta$ via Multifractal Theory and $R_\lambda = 140\text{–}1300$ Spectra

### 2.1 Multifractal Scaling (Frisch–Vergassola Cutoff)
In the multifractal model with singularity spectrum $D(h)$ and local viscous cutoff $\eta_h = L Re^{-1/(1+h)}$ ($Re \propto Re_\lambda^2$), velocity increments scale as $u_h \sim (\eta_h/L)^h$ over volume fraction $(\eta_h/L)^{3-D(h)}$, so:
- $I_2 \sim \langle u_h^2/\eta_h^2\rangle (\eta_h/L)^{3-D(h)} \propto Re^{g_2}$ with $g_2 = \max_h [(D(h) - 2h - 1)/(1+h)] = 1.000000$ identically (dissipation constraint $\max_h[D(h)-3h]=2$, i.e. $\zeta_3 = 1$).
- $I_1 \sim \langle u_h^2/\eta_h\rangle (\eta_h/L)^{3-D(h)} \propto Re^{g_1}$ with $g_1 = \max_h [(D(h) - 2h - 2)/(1+h)]$, while $\eta \propto Re^{-3/4}$.
- Thus $L_c^{\mathrm{Eul}}/\eta = \frac{5\pi}{8} I_1/(\eta I_2) \propto Re^{g_1 - g_2 + 3/4} = Re_\lambda^{\Delta_\lambda}$ with $\Delta_\lambda = 2(g_1 - g_2 + 3/4)$.

For log-normal $D(h) = 3 - \frac{9}{2\mu}(h - \frac{1}{3} - \frac{\mu}{6})^2$, SymPy gives the exact small-$\mu$ expansion
$$\Delta_\lambda = -\frac{9}{64}\mu = -0.140625\,\mu < 0.$$
Numerical optimization yields:

| Multifractal model | $g_2$ (check $=1$) | $\Delta_\lambda(L_c^{\mathrm{Eul}}/\eta)$ | $\gamma(F_4)$ | $\gamma(K_{4,\mathrm{1D}}^{\mathrm{int}})$ | $\gamma(K_{4,\mathrm{3D}}^{\mathrm{int}})$ |
|---|---:|---:|---:|---:|---:|
| Log-normal ($\mu=0.25$) | $1.000000$ | $-0.03571$ | $+0.4148$ | $+0.2674$ | $+0.0615$ |
| Log-normal ($\mu=0.20$) | $1.000000$ | $-0.02848$ | $+0.3248$ | $+0.2102$ | $+0.0487$ |
| She–Leveque (1994) | $1.000000$ | $-0.03727$ | $+0.3614$ | $+0.2420$ | $+0.0599$ |

Intermittency slightly **decreases** $L_c^{\mathrm{Eul}}/\eta$ with $Re_\lambda$, opposite in sign to FLL22's proposed $+0.1$, because higher-gradient fluctuations shift weight toward smaller $\eta_h$.

### 2.2 Evaluation on Buaria & Sreenivasan (2020) DNS Spectra ($R_\lambda = 140\text{–}1300$)
We extracted the 5 compensated 3D energy spectra $E_{\mathrm{comp}}(k\eta) = E(k)k^{5/3}\varepsilon_0^{-2/3}$ from the MATLAB vector PostScript figure `spectra.eps` of Buaria & Sreenivasan (*Phys. Rev. Fluids* **5**, 092601(R), 2020; arXiv:2004.06274) using `code/extract_buaria2020.py` (axis tick calibration residual $3.55\times 10^{-15}$). Because MATLAB writes unclipped polyline points outside the plot viewport, downstream scripts apply clean lower bounds `keta_min` ($0.011, 0.010, 0.005, 0.0025, 0.0015$) and `E_comp <= 5.0`.

**Independent extraction verification (`code/verify_buaria_eps.py`, `data/buaria2020_phi1_crosscheck.json`)**:
*(Artifact pointer: use `data/theory_results.json` for the clipped, verified spectral integrals below; the raw unclipped `data/buaria2020_summary.json` retains MATLAB's off-viewport points in `R140`, yielding spurious `Lc_over_eta_obs = 1249.2`.)*
1. Dissipation checksum $2\int (k\eta)^2 E^*(k\eta)\,d(k\eta)$: `0.9872` ($R_\lambda=140$), `0.9928` ($240$), `1.0073` ($390$), `0.9983` ($650$), `0.9974` ($1300$).
2. Pointwise log-derivative cross-check against the paper's independently plotted `phi1.eps` ($\mathrm{d}\log E/\mathrm{d}\log k$, tick residuals $1.78\times 10^{-15}$ in $x$, $8.88\times 10^{-15}$ in $y$) across $k\eta \in \{0.2, 0.3, 0.5, 0.8, 1.0, 1.3, 1.6\}$: max $|d\log E/d\log k - \phi_1| = 0.0515$ ($R_\lambda=140$), $0.0343$ ($240$), $0.0147$ ($390$), $0.0329$ ($650$), and $0.0383$ ($1300$, where `phi1.eps` ends at $k\eta = 1.727$).

| $R_\lambda$ | $k_{\min}\eta$ | $2I_2^{\mathrm{obs}}$ | $L_c^{\mathrm{raw}}/\eta$ | $L_c^{\mathrm{K41,1.58}}/\eta$ | $[C_K=1.50,\,1.70]$ | $L_c^{\mathrm{MF},\mu_E=0.036}/\eta$ | $[0.015, 2.89]$ | $[0.1, 2.89]$ | $\mathrm{frac}(k\eta>1)$ diss / $I_1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 140 | 0.0114 | 0.9872 | 11.336 | 15.296 | [15.097, 15.595] | 15.860 | 10.674 | 7.526 | 1.9% / 0.2% |
| 240 | 0.0111 | 0.9928 | 11.685 | 15.592 | [15.396, 15.887] | 16.237 | 11.112 | 7.509 | 2.1% / 0.2% |
| 390 | 0.0057 | 1.0073 | 12.312 | 15.386 | [15.231, 15.619] | 15.904 | 10.856 | 7.346 | 2.5% / 0.3% |
| 650 | 0.0027 | 0.9983 | 12.966 | 15.377 | [15.255, 15.560] | 15.831 | 10.905 | 7.299 | 2.9% / 0.3% |
| 1300 | 0.0020 | 0.9974 | 13.199 | 15.354 | [15.245, 15.517] | 15.772 | 10.711 | 7.152 | 3.6% / 0.4% |

Log–log fits across $R_\lambda = 140\text{–}1300$ (`data/theory_results.json`):
- $L_c^{\mathrm{raw}}/\eta$: slope **$+0.0739 \pm 0.0090$** (IR-truncated box integral!). Matches the analytical IR deficit: $L_c^{\mathrm{raw}}/\eta = 15.382 - 17.26(k_{\min}\eta)^{1/3}$ (K41 predicted coefficient $-\frac{15\pi}{4} C_K = -18.61$, max residual $0.161$), or $14.188 - 35.41 R_\lambda^{-1/2}$ (max residual $0.217$).
- $L_c^{\mathrm{K41,1.58}}/\eta$: slope **$-0.0012 \pm 0.0048$**, extrapolated at $10^4$: **$15.343$** ($C_K=1.50$: $+0.0019\pm 0.0045$, $15.335$; $C_K=1.70$: $-0.0056\pm 0.0053$, $15.358$).
- $L_c^{\mathrm{MF},\mu_E=0.036}/\eta$: slope **$-0.0066 \pm 0.0066$**, extrapolated at $10^4$: **$15.586$**.
- Matched inertial+dissipation window $[0.015, 2.89]$: slope **$-0.0026 \pm 0.0106$**.
- Dissipation range $[0.1, 2.89]$: slope **$-0.0240 \pm 0.0030$** (negative, consistent in sign with the Frisch–Vergassola prediction $-0.036$!).

*(Note: At $R_\lambda = 140$, the box spectrum already shows low-$k$ rolloff with $E_{\mathrm{comp}}(0.015) = 0.937$ below the K41 plateau $1.58$, so replacing the truncated IR tail by a K41/MF plateau gives a conservative upper bound; adding an actual low-$k$ finite-$R_\lambda$ cutoff $f_L$ pulls $L_c^{\mathrm{Eul}}/\eta$ downward to $\approx 13.5\text{–}15.4$, never upward.)*

**Near-dissipation-range (NDR) stretched-exponential tail sensitivity**: Since Buaria & Sreenivasan (2020) report that the NDR ($1 \lesssim k\eta \lesssim 4$) stretched-exponential exponent $\gamma$ decreases with $R_\lambda$, we replace $k\eta > 1$ of the $R_\lambda = 1300$ spectrum with a $C^1$-matched $\exp(-\beta(k\eta)^\gamma)$ tail:

| $\gamma_{\mathrm{NDR}}$ | $\beta$ | $2I_2$ | $L_c^{\mathrm{Eul}}/\eta$ |
|---:|---:|---:|---:|
| 1.00 | 4.04 | 0.9955 | 15.389 |
| 0.67 | 6.03 | 0.9984 | 15.349 |
| 0.50 | 8.08 | 1.0002 | 15.323 |
| 0.36 | 11.22 | 1.0020 | 15.298 |
| 0.25 | 16.16 | 1.0036 | 15.275 |

Because $k\eta > 1$ carries only $0.2\text{–}0.4\%$ of $I_1$ and $1.9\text{–}3.6\%$ of dissipation, even extreme flattening to $\gamma = 0.25$ changes $L_c^{\mathrm{Eul}}/\eta$ by only **$0.7\%$**. By contrast, Pope's (2000) model spectrum ($C_K = 1.58, \beta = 5.2, c_\eta = 0.40$) gives $L_c^{\mathrm{Eul}}/\eta = 5.45$ ($14$), $6.23$ ($20$), $7.28$ ($32$), $8.08$ ($46$), $8.57$ ($58$), $8.96$ ($70$), $10.25$ ($140$), $11.68$ ($390$), $12.19$ ($650$), $12.72$ ($1300$), and $13.55$ ($10^4$).

**Implication for FLL22 Eq. (`lv`)**: For $St = 1$, $\ell_g/\eta = 1/Fr$. With $L_c^{\mathrm{Eul}}/\eta \lesssim 15.4\text{–}15.8$ (flat or slightly declining across $R_\lambda = 140\text{–}1300$), the Eulerian scale never reaches $g\tau^2$ for any fixed $Fr \lesssim 0.063\text{–}0.065$ (e.g., $Fr = 0.05 \Rightarrow \ell_g/\eta = 20$; $Fr = 0.033 \Rightarrow 30$; $Fr = 0.01 \Rightarrow 100$).

---

## 3. Exact Linearized Droplet-Flow Correlation Length (FLL22 Eq. (`real`))

In FLL22 Eq. (`real`), the linearized droplet velocity-gradient correlation is
$$\langle \nabla_i v_k(0)\nabla_l v_m(\mathbf{x})\rangle \approx \int_{-\infty}^0 \exp\!\left(\frac{t_1+t_2}{\tau}\right)\langle \nabla_k u_i(\mathbf{g}\tau t_1)\nabla_l u_m(\mathbf{x}+\mathbf{g}\tau t_2)\rangle\,\frac{dt_1 dt_2}{\tau^2}.$$
**Taylor frozen-field validity check** (SymPy-verified): For an eddy of size $r \le \ell_g = g\tau^2 = (St^2/Fr)\eta$, the ratio of sweeping time $t_g(r) = r/(g\tau)$ to eddy turnover time $\tau(r) = r^{2/3}\varepsilon_0^{-1/3}$ is
$$\frac{t_g(r)}{\tau(r)} = \left(\frac{r}{\ell_g}\right)^{1/3}\left(\frac{Fr^2}{St}\right)^{1/3} \le \left(\frac{Fr^2}{St}\right)^{1/3} \ll 1,$$
so Taylor's hypothesis holds uniformly for all $r \le g\tau^2$ as $Re_\lambda \to \infty$ at fixed $Fr \ll 1, St = 1$.

Evaluating the double exponential time integral in Fourier space gives the exact closed-form correlation for horizontal indices $\alpha, \beta \in \{1,2\}$:
$$C_{\mathrm{drop}}(r_\perp, z; \ell_g) = \frac{1}{2}\int_0^\infty k^2 E(k)\,dk \int_{-1}^{1} \frac{(1-\mu^4)\,J_0\!\bigl(k r_\perp\sqrt{1-\mu^2}\bigr)\cos(kz\mu)}{1 + (k\ell_g\mu)^2}\,d\mu.$$
Using the exact substitution $\mu = \tan u/(k\ell_g)$ (removing the sharp peak at $\mu \sim (k\ell_g)^{-1}$ for arbitrarily large $\ell_g$), we obtain exact quadrature verified against direct Bessel/cosine integration on a finite-$x_L$ test spectrum ($x_L=0.05, \ell_g=20$: $L_c^{\mathrm{drop,int}} = 3.94456$ vs $3.94543$, $0.02\%$; $L_c^{\mathrm{drop},z} = 23.74080$ vs $23.80066$, $0.25\%$):

- **$\ell_g \to 0$ limit**: recovers $C_\perp(r_\perp, z)$ with $C_{\mathrm{drop}}(0;0) = \frac{4}{5} I_2$ and $L_c^{\mathrm{drop},z}/L_c^{\mathrm{drop,int}} = 8/5 = 1.60$.
- **Exact vertical integral (all $\ell_g$)**: $\int_0^\infty C_{\mathrm{drop}}(0, z; \ell_g)\,dz = \frac{\pi}{2} I_1$ is strictly independent of $\ell_g$, and as $\ell_g/\eta \to \infty$, $C_{\mathrm{drop}}(0; \ell_g) \to \frac{\pi}{2\ell_g} I_1$ (matching FLL22 Eq. (`d01`) trace $8$). Hence $L_c^{\mathrm{drop},z}/\ell_g \to 1$.
- **Two non-commuting limits for the horizontal integral length $L_c^{\mathrm{drop,int}}$**:
  1. **$\ell_g \gg L_{\mathrm{int}}$** ($Fr \to 0$ at fixed moderate $Re_\lambda$): $L_c^{\mathrm{drop,int}}/\eta \to I_0/(\eta I_1) = \frac{3\pi}{16\sqrt{15}\,c_0} Re_\lambda \approx 0.11 Re_\lambda$ (yielding $\sim 7\text{–}10\eta$ at $Re_\lambda = 70$, explaining why all scales overlapped in FLL22's moderate-$Re_\lambda$ DNS).
  2. **$\eta \ll \ell_g \ll L_{\mathrm{int}}$** ($Re_\lambda \to \infty$ at fixed $Fr \ll 1, St = 1$, the cloud limit): Substituting $s = k\ell_g$ and $\int_0^\infty s^{-2/3}(1+s^2\mu^2)^{-1}ds = \pi\mu^{-1/3}$ yields the exact K41 asymptotic scaling
     $$\frac{L_c^{\mathrm{drop,int}}}{\eta} \longrightarrow C_{\mathrm{int}}\left(\frac{\ell_g}{\eta}\right)^{2/3} \ll \frac{\ell_g}{\eta}, \qquad C_{\mathrm{int}} = \frac{C_K K_{\mathrm{ang}}}{4 c_0}, \qquad K_{\mathrm{ang}} = \frac{\pi}{2}\left[B\!\left(\tfrac{1}{3},\tfrac{3}{2}\right) + B\!\left(\tfrac{4}{3},\tfrac{3}{2}\right)\right] = 4.685409.$$
     On a pure K41 spectrum $E(k) = C_K k^{-5/3}$ on $[k_L, 1]$, the exact continuum constant is $C_{\mathrm{int}} = \frac{2K_{\mathrm{ang}}}{3\pi} = 0.994275$ (discrete 20,000-point grid value $0.994374$), verified numerically for $\ell_g = 10^2 \to 10^7$ ($k_L=10^{-12}$): ratio $L_c^{\mathrm{drop,int}}/(C_{\mathrm{int}}\ell_g^{2/3}) = 1.3322, 1.1370, 1.0593, 1.0245, 1.0062, 0.9921$ (the slight crossing below $1$ at $10^7$ is the negative IR correction $-(k_L\ell_g)^{1/3}$ overtaking the positive UV correction). On Pope ($x_L=10^{-10}$, $C_{\mathrm{int}}=1.25853$): $1.4372, 1.1711, 1.0655, 1.0110, 0.9662$ for $\ell_g = 10^2\text{–}10^6$ ($L_z/\ell_g = 1.5001 \to 1.0152$).

| Model / $R_\lambda$ | $\ell_g/\eta$ | $L_c^{\mathrm{drop,int}}/\eta$ | $L_c^{\mathrm{drop},z}/\eta$ | Aspect $L_z/L_{\mathrm{int}}$ | $\times$ Eulerian ($1.60$) | $L_c^{\mathrm{drop,int}}/\ell_g$ |
|---|---:|---:|---:|---:|---:|---:|
| B&S20 $R_\lambda=140$ | 20 | 11.11 | 32.65 | 2.94 | 1.84 | 0.555 |
| B&S20 $R_\lambda=390$ | 20 | 13.83 | 36.82 | 2.66 | 1.66 | 0.692 |
| B&S20 $R_\lambda=650$ | 20 | 14.92 | 38.54 | 2.58 | 1.61 | 0.746 |
| B&S20 $R_\lambda=1300$ | 20 | 16.15 | 40.50 | 2.51 | 1.57 | 0.808 |
| Pope $Re_\lambda=10^4$ | 20 | 16.99 | 42.13 | 2.48 | 1.55 | 0.849 |
| B&S20 $R_\lambda=1300$ | 30 | 18.79 | 53.48 | 2.85 | 1.78 | 0.626 |
| Pope $Re_\lambda=10^4$ | 30 | 20.18 | 55.98 | 2.77 | 1.73 | 0.673 |
| B&S20 $R_\lambda=1300$ | 100 | 31.29 | 137.43 | 4.39 | 2.74 | 0.313 |
| Pope $Re_\lambda=10^4$ | 100 | 35.91 | 145.11 | 4.04 | 2.53 | 0.359 |
| Pope $Re_\lambda=10^4$ | 1000 | 123.19 | 1148.47 | 9.32 | 5.83 | 0.123 |
| Pope $Re_\lambda=10^4$ | 3000 | 222.12 | 3259.56 | 14.67 | 9.17 | 0.074 |

**Core half-maximum widths ($C_{\mathrm{drop}}/C_{\mathrm{drop}}(0) = 0.5$, Pope $Re_\lambda=10^4$)**: Because of the algebraic $r_\perp^{-1/3}$ inertial-range tail, the integral scale $L_c^{\mathrm{drop,int}}$ overstates the core radius:
- $\ell_g/\eta = 0$: $r_{\perp,1/2}/\eta = 4.623$, $z_{1/2}/\eta = 6.201$ ($z_{1/2}/r_{\perp,1/2} = 1.341$).
- $\ell_g/\eta = 20$: $r_{\perp,1/2}/\eta = 6.533$, $z_{1/2}/\eta = 24.229$ ($3.709$).
- $\ell_g/\eta = 30$: $r_{\perp,1/2}/\eta = 6.978$, $z_{1/2}/\eta = 33.072$ ($4.740$).
- $\ell_g/\eta = 100$: $r_{\perp,1/2}/\eta = 8.489$, $z_{1/2}/\eta = 91.333$ ($10.759$).
- $\ell_g/\eta = 1000$: $r_{\perp,1/2}/\eta = 11.726$, $z_{1/2}/\eta = 774.110$ ($66.018$).

Thus, at fixed $Fr = 0.05$ ($\ell_g/\eta = 20$), the linearized aspect ratio decreases modestly with $Re_\lambda$ (from $2.94$ at $140$ to $2.48$ at $10^4$) purely from the filling in of the inertial-range tail, never approaching $1.0$ (or even the Eulerian baseline $1.60$), and for smaller fixed $Fr$ the asymptotic aspect ratio diverges as $(\ell_g/\eta)^{1/3} = St^{2/3} Fr^{-1/3}$.

---

## 4. Direct 3D Forced HIT DNS: Eulerian $L_c$, Non-Gaussian Cumulants, and Convergence

We wrote a tri-periodic pseudo-spectral 3D HIT DNS solver (`code/hit_dns.c`: exact 2/3-rule spherical dealiasing, rotational form $\mathbf{u}\times\boldsymbol{\omega}$, integrating-factor 3-stage RK3, constant-power forcing $\varepsilon_{\mathrm{inj}} = 0.5$ on $1 \le |\mathbf{k}| \le 2$, Fourier-prefiltered periodic cubic B-spline interpolation). Unit tests (`hit_dns --test`) verify B-spline Taylor–Green vortex (TGV) interpolation error ($\max|\Delta u| = 6.74\times 10^{-7}$, $\max|\Delta A| = 7.01\times 10^{-7}$), inviscid TGV energy conservation ($\Delta E/E = -8.85\times 10^{-9}$, $\mathrm{div} = 7.46\times 10^{-20}$), and exact viscous TGV dissipation $\langle|\nabla\mathbf{u}|^2\rangle = \varepsilon/\nu$ to 8 digits.

### 4.1 Summary of HIT DNS Runs (`data/hit_runs/`, `data/dns_summary.csv`)

| Run | $N^3$ | $Re_\lambda$ | $k_{\max}\eta$ | $L_c^{\mathrm{spec}}/\eta$ | $L_c^{\mathrm{real}}/\eta$ | $L_c^{\mathrm{all}}/L_c^{\mathrm{perp}}$ | $S_3$ | $F_{4,\parallel}$ | $F_{4,\perp}$ | $\mathcal{I}_{\mathrm{cum},11}$ ($r\le 10\eta$) | $\mathcal{I}_{\mathrm{cum},12}$ ($r\le 10\eta$) | $R_{4,11}$ | $R_{4,12}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Re14_N64`* | $64^3$ | 13.41 | 5.801 | 6.116 | 8.080 | 0.749 | -0.134 | 3.945 | 2.205 | 7.49 | -1.35 | 1.24 | -0.19 |
| `Re20_N64`* | $64^3$ | 18.35 | 3.765 | 6.756 | 6.791 | 0.868 | -0.164 | 3.356 | 3.800 | 1.51 | 3.05 | 0.27 | 0.55 |
| `Re32_N64` | $64^3$ | 34.88 | 1.798 | 8.590 | 7.818 | 0.872 | -0.499 | 3.875 | 5.223 | 2.74 | 5.90 | 0.42 | 0.99 |
| `Re32_N64_dt2` | $64^3$ | 34.70 | 1.802 | 8.580 | 8.001 | 0.855 | -0.543 | 3.829 | 4.703 | 2.16 | 5.19 | 0.32 | 0.87 |
| `Re32_N96_conv` | $96^3$ | 34.14 | 2.736 | 8.531 | 7.934 | 0.860 | -0.558 | 3.927 | 4.799 | 2.07 | 5.58 | 0.31 | 0.95 |
| `Re46_N96` | $96^3$ | 49.54 | 1.627 | 9.641 | 9.003 | 0.856 | -0.459 | 4.329 | 5.725 | 4.82 | 9.71 | 0.68 | 1.66 |
| `Re58_N128` | $128^3$ | 68.99 | 1.525 | 10.579 | 10.572 | 0.823 | -0.467 | 4.587 | 6.131 | 5.56 | 11.68 | 0.77 | 1.94 |

*\*Forcing-band anisotropy disclosure*: Diagonal $\langle\hat{A}_{ii}^2\rangle$ (isotropic $=0.0667$) and off-diagonal range ($=0.1333$): `Re14_N64` $[0.0164, 0.0173, 0.0163]$ / $[0.115, 0.203]$ (excluded from fits); `Re20_N64` $[0.0420, 0.0452, 0.0419]$ / $[0.093, 0.234]$; `Re32_N64` $[0.0576, 0.0672, 0.0603]$ / $[0.118, 0.155]$; `Re32_N96_conv` $[0.0596, 0.0682, 0.0595]$ / $[0.120, 0.149]$; `Re46_N96` $[0.0647, 0.0617, 0.0652]$ / $[0.130, 0.137]$; `Re58_N128` $[0.0622, 0.0675, 0.0685]$ / $[0.127, 0.144]$.

**Convergence (`Re32_N64` vs `dt/2` and $N=96^3$)**:
- Halving timestep ($dt = 0.006 \to 0.003$, `T_prod = 12.0`): $E(t=6.0) = 1.6176 \to 1.6177$, $\varepsilon(t=6.0) = 0.5181 \to 0.5182$ ($0.006\%$ trajectory agreement after $65\tau_\eta$); $L_c^{\mathrm{spec}}/\eta = 8.590 \to 8.580$ (**$0.12\%$**); $F_{4,\parallel} = 3.875 \to 3.829$ ($1.2\%$); $F_{4,\perp} = 5.223 \to 4.703$ (matching `Re32_N96_conv`'s `4.799` to $2.0\%$ over identical `T_prod = 12.0`).
- Grid doubling $64^3 \to 96^3$ ($k_{\max}\eta = 1.80 \to 2.74$): $L_c^{\mathrm{spec}}/\eta = 8.590 \to 8.531$ (**$0.69\%$**); $L_c^{\mathrm{real}}/\eta = 7.818 \to 7.934$ (**$1.48\%$**); $F_{4,\parallel} = 3.875 \to 3.927$ ($1.3\%$).
- **Verification of `I_cum11` / `I_cum12`**: On `Re32_N64_dt2` (`T_prod = 12.0`), $\mathcal{I}_{\mathrm{cum},11} = 2.16$, $\mathcal{I}_{\mathrm{cum},12} = 5.19$, $R_{4,11} = 0.32$, $R_{4,12} = 0.87$, matching `Re32_N96_conv` (`2.07, 5.58, 0.31, 0.95`) over the same window.
- Note on 4th-order cumulants: In `code/analyze_dns.py`, we subtract and normalize using the **exact axis-averaged variances** $C_{11}(0)$ and $C_{12}(0)$ from `corr.csv` (not single-component `meta.json` `g11_var`/`g12_var`, which differ slightly at finite $Re_\lambda$ and otherwise introduce a spurious $O(L/\eta)$ drift). Core ($r \le 10\eta$) and full-box ($r \le L/2$) integrals agree consistently (`Re58_N128`: $\mathcal{I}_{\mathrm{cum},11} = 5.56$ vs $7.87$, $\mathcal{I}_{\mathrm{cum},12} = 11.68$ vs $15.46$; full values in `data/dns_summary.csv`). Snapshot SE proxies (`I_cum11_se`, `I_cum12_se`) are taken from `diag_series.csv`; note that at `Re20_N64`, `I_cum12` has a large single-component snapshot SE (`3.045 ± 15.674`, visible in panel (c)) reflecting low-$Re_\lambda$ forcing-band variance.

**Scaling interpretation across $Re_\lambda = 18.4\text{–}69.0$ (`data/dns_fits.json`)**:
- $L_c^{\mathrm{spec}}/\eta \propto Re_\lambda^{+0.341 \pm 0.015}$ closely parallels the Pope (2000) K41 finite-$R_\lambda$ IR transient across $Re_\lambda = 20\text{–}70$ ($+0.291$), and flattens toward $15.3\text{–}15.6$ once $R_\lambda \ge 140$ (§2.2). At $Re_\lambda = 69.0$, $L_c^{\mathrm{spec}}/\eta = 10.579$ matches real-space $L_c^{\mathrm{real}}/\eta = 10.572$ to $0.07\%$ and FLL22's $l_c \simeq 10\eta$ / $13/12\times 10 = 10.83\eta$.
- $F_{4,\parallel} \propto Re_\lambda^{+0.242 \pm 0.014}$; $F_{4,\perp} \propto Re_\lambda^{+0.366 \pm 0.052}$ (matching She–Leveque 1994: $+0.361$).
- $\mathcal{I}_{\mathrm{cum},11} \propto Re_\lambda^{+1.034 \pm 0.117}$ ($R_{4,11} \propto Re_\lambda^{+0.828 \pm 0.106}$); $\mathcal{I}_{\mathrm{cum},12} \propto Re_\lambda^{+1.054 \pm 0.089}$ ($R_{4,12} \propto Re_\lambda^{+0.995 \pm 0.099}$). **Caution**: These steep low-$Re_\lambda$ effective slopes do *not* imply asymptotic exponents $\approx 1.0$; they reflect the zero-crossing of the Gaussian excess $(F_4 - 3)$ at $Re_\lambda \to 0$ (indeed $(F_{4,\parallel}-3) \propto Re_\lambda^{+1.164}$ and $(F_{4,\perp}-3) \propto Re_\lambda^{+1.047}$ over $18.4\text{–}69.0$). Asymptotically, multifractal models give $\gamma(K_{4,\mathrm{1D}}) \approx +0.24\text{–}0.27$ and $\gamma(F_4) \approx +0.36\text{–}0.41$ — still strictly **positive and diverging**, unlike $L_c^{\mathrm{Eul}}/\eta$. *(Isotropic-only 3-run check excluding `Re20_N64`, i.e. `Re32_N96_conv`, `Re46_N96`, `Re58_N128`: $L_c^{\mathrm{spec}}/\eta \propto Re_\lambda^{+0.306}$, $F_{4,\parallel} \propto Re_\lambda^{+0.222}$, $F_{4,\perp} \propto Re_\lambda^{+0.351}$, $\mathcal{I}_{\mathrm{cum},11} \propto Re_\lambda^{+1.421}$, $\mathcal{I}_{\mathrm{cum},12} \propto Re_\lambda^{+1.059}$.)*

---

## 5. Direct Slanted-Gravity Settling-Droplet RDF DNS (`code/settling_rdf.c`)

To directly measure $g(r, 0)/g(r, \pi/2)$ and explicitly check the vertical-periodicity artifact warned of in Ireland, Bragg & Collins (*J. Fluid Mech.* **796**, 659–711, 2016, Part 2; arXiv:1507.07022), we evolved $N_p = 8192$ ($16384$ at $a_z=2.0$ to match number density) settling heavy Stokes droplets ($St = 1.0$) with slanted gravity $\hat{\mathbf{g}} = (0.13, 0.29, 1)/\sqrt{1.101}$ (following FLL22), long warmup $T_{\mathrm{pwarm}} \approx 29\text{–}41\,\tau_p$ (comparable to $\sim 2/\lambda_1$), and $O(N_p)$ cell-linked-list directional RDF binning across $16$ log-$r$ bins ($0.25\eta\text{–}\min(12\eta, 0.3L_x)$) and $10$ uniform $|\cos\theta|$ bins.

**Table: Directional RDF anisotropy in $1.0 \le r/\eta \le 3.0$ ($St = 1.0$, `data/rdf_summary.csv`)**:

| Run | Grid ($a_z$) | $Re_\lambda$ | $Fr$ | slant | $dt$ | $\ell_g/L_z$ | $g_{\mathrm{hor}}$ | $g_{\mathrm{ver}}$ | $\tilde{g}_{\mathrm{all}}$ | $g_{\mathrm{ver}}/g_{\mathrm{hor}}$ | SE$_{\mathrm{boot}}$ | SE$_{\mathrm{half}}$ | $\alpha_{\mathrm{fit}}$ ($0.5\text{–}4\eta$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Re34_N64_az1_Fr005` | $64^3$ (1.0) | 35.27 | 0.0500 | 1 | 0.0060 | 0.281 | 1.643 | 2.266 | 1.822 | **1.379** | 0.0058 | 0.0084 | 0.371 |
| `Re34_N64_dt2_Fr005` | $64^3$ (1.0) | 35.31 | 0.0500 | 1 | 0.0030 | 0.281 | 1.639 | 2.274 | 1.824 | **1.388** | 0.0071 | 0.0100 | — |
| `Re34_N96_az1_Fr005` | $96^3$ (1.0) | 35.69 | 0.0500 | 1 | 0.0060 | 0.281 | 1.656 | 2.298 | 1.847 | **1.388** | 0.0079 | 0.0022 | — |
| `Re34_N64_az2_Fr005` | $64^2\times 128$ (2.0) | 33.80 | 0.0500 | 1 | 0.0060 | 0.140 | 1.691 | 2.429 | 1.913 | **1.437** | 0.0059 | 0.0073 | 0.406 |
| `Re34_N64_az1_Fr005_noslant` | $64^3$ (1.0) | 35.27 | 0.0500 | **0** | 0.0060 | 0.281 | 1.790 | 2.692 | 2.048 | **1.504** | 0.0074 | 0.0099 | 0.369 |
| `Re34_N64_az1_Fr0033` | $64^3$ (1.0) | 33.42 | 0.0333 | 1 | 0.0050 | 0.426 | 1.437 | 1.987 | 1.610 | **1.383** | 0.0099 | 0.0099 | 0.326 |
| `Re50_N96_az1_Fr005` | $96^3$ (1.0) | 48.82 | 0.0500 | 1 | 0.0045 | 0.168 | 1.844 | 2.707 | 2.099 | **1.468** | 0.0111 | 0.0008 | 0.381 |

Key checks (pair counts in $1\text{–}3\eta$: $7.5\times 10^4\text{–}9.7\times 10^5$ per angular band; see `figs/pc010516_summary.png` panel (d)):
- **Timestep & grid convergence**: `dt/2` ($0.23\eta$ settling step) shifts $g_{\mathrm{ver}}/g_{\mathrm{hor}}$ by $+0.63\%$; refining $64^3 \to 96^3$ ($k_{\max}\eta = 1.81 \to 2.76$) shifts it by $+0.61\%$ (both $< 1.2\sigma$).
- **Periodicity / slant control**: Removing slant (`slant=0`) inflates $g_{\mathrm{ver}}/g_{\mathrm{hor}}$ by **$+9.0\%$** ($1.504$ vs $1.379$, $>13\sigma$) and `g_all` by $+12.4\%$, directly demonstrating periodic-wrap amplification. With slant enabled, doubling vertical domain height ($a_z = 2.0$, $\ell_g/L_z = 0.140$) yields a modest $+4.2\%$ shift ($1.437$ vs $1.379$, partly reflecting $Re_\lambda = 33.8$ vs $35.3$).
- **Comparison with FLL22 $\alpha = 12 c_0 Fr$**: At $Fr = 0.0333$ ($Re_\lambda = 33.4$, $c_0 \approx 0.856$), $\alpha_{\mathrm{fit}} = 0.326$ agrees with $12 c_0 Fr = 0.342$ to $4.7\%$. At $Fr = 0.05$ (outside $\alpha \ll 1$), $\alpha_{\mathrm{fit}} = 0.371\text{–}0.406$ sits $21\text{–}28\%$ below $12 c_0 Fr = 0.514$ at $Re_\lambda = 35$ and $34\%$ below $0.578$ at $Re_\lambda = 49$, matching the $\sim 30\%$ finite-$Fr$ deviation noted in FLL22 and Ireland et al. (2016).
- **Trend with $Re_\lambda$**: From $Re_\lambda = 33.8\text{–}35.3$ ($1.379\text{–}1.437$) to $48.8$ ($1.433\text{–}1.468$, matched $\ell_g/L_z = 0.168$), overall clustering strengthens ($1.82\text{–}1.91 \to 2.10$) while vertical alignment is flat to modestly increasing within discrete bin-edge and finite-window drift uncertainty (see note below), consistent with rising $c_0(Re_\lambda)$ and $L_c^{\mathrm{drop,int}} \ll g\tau^2$.
- **Bin-edge & stationarity caveat (`Re50_N96_az1_Fr005`)**: `series.csv` (which bins using spinup $\eta_{\mathrm{ref}} = 0.05273$) gives half-1/half-2 ratios $1.417 \to 1.448$ (mean $1.433$; first/last quarter $1.423 \to 1.440$), with `g_ver_1_3` rising $+6.51\%$ ($2.373 \to 2.528$), `g_hor_1_3` $+4.21\%$ ($1.675 \to 1.746$), and `g_ver_05_15` $+13.89\%$ ($3.226 \to 3.674$) over $T_{\mathrm{prod}} = 8.5$ time units ($45.5\,\tau_p$); re-binning with production-mean $\eta = 0.0508$ in `rdf_summary.csv` shifts one inner bin across $r/\eta = 1.0$, raising the discrete-binned ratio to $1.468$ (`+2.46%` over $1.433$, `se_half = 0.0008`, `se_boot = 0.0111`). Thus $1.437$ ($Re_\lambda = 33.8, a_z=2$) $\to 1.433\text{–}1.468$ ($Re_\lambda = 48.8$) is best read as flat to modestly increasing within bin-edge and finite-window error.

![Summary of PC-010516 results](figs/pc010516_summary.png)

---

## 6. What Remains Open & Weakest Step

- **Still open**: Whether $g(r, 0)/g(r, \pi/2) \to 1$ as $Re_\lambda \to 10^4$ at fixed $Fr \ll 1$, $St \approx 1$ — once **nonlinear** terms ($\sigma^2$ slings/caustics, intermittent bursts, and non-Gaussian 4th-order cumulants of FLL22 Eq. (`fsa`)) dominate — remains unresolved. Direct settling-droplet DNS here reaches only $Re_\lambda = 48.8$ (well below atmospheric cloud $Re_\lambda \approx 10^4$), and Eulerian spectra extend to $R_\lambda = 1300$.
- **Weakest step**: Our high-$Re_\lambda$ test of $L_c^{\mathrm{Eul}}/\eta$ relies on secondary vector-PostScript extraction of the 5 Buaria & Sreenivasan (2020) spectra (rather than raw archival tables), combined with K41/MF IR completion and NDR tail extrapolation above $R_\lambda = 1300$. Although verified by dissipation checksums ($0.987\text{–}1.007$) and `phi1.eps` log-derivatives (max diff $0.015\text{–}0.051$), raw archival data at $R_\lambda > 1300$ would remove extraction uncertainty. Likewise, our exact $C_{\mathrm{drop}}$ analysis is strictly linearized/Gaussian (FLL22 Eq. (`real`)) and omits intermittent bursts.

---

## 7. Reproduction Command

From `submission/PC-010516/`:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash reproduce.sh
```
This runs: (1) `code/analyze_theory.py` (SymPy proofs, multifractal optimization, B&S20 integrals, NDR sensitivity, exact $C_{\mathrm{drop}}$ quadrature $\to$ `data/theory_results.json`); (2) compilation & `hit_dns --test` unit tests of `code/hit_dns.c` and warning-free compilation of `code/settling_rdf.c`; and (3) `code/analyze_dns.py` (regenerating `data/dns_summary.csv`, `data/dns_fits.json`, `data/rdf_summary.csv`, and `figs/pc010516_summary.png`). Raw EPS extraction scripts `code/extract_buaria2020.py` and `code/verify_buaria_eps.py` are included for audit against arXiv:2004.06274 source EPS files.

---

## 8. References

**Full texts / TeX opened and read**:
1. I. Fouxon, S. Lee, and C. Lee, *Intermittency and collisions of fast sedimenting droplets in turbulence*, Phys. Rev. Fluids **7**, 124303 (2022); [arXiv:2205.06972](https://arxiv.org/abs/2205.06972).
2. D. Buaria and K. R. Sreenivasan, *Dissipation range of the energy spectrum in high Reynolds number turbulence*, Phys. Rev. Fluids **5**, 092601(R) (2020); [arXiv:2004.06274](https://arxiv.org/abs/2004.06274). *(Vector EPS files `spectra.eps` and `phi1.eps` extracted and cross-checked.)*
3. P. J. Ireland, A. D. Bragg, and L. R. Collins, *The effect of Reynolds number on inertial particle dynamics in isotropic turbulence. Part 2. Simulations with gravitational effects*, J. Fluid Mech. **796**, 659–711 (2016); [arXiv:1507.07022](https://arxiv.org/abs/1507.07022).

**Metadata / search summary only (full text gated / not opened)**:
4. I. Fouxon and C. Lee, *Extension of the Oseledets theorem and preferential concentration of particles that sediment in turbulence*, Phys. Scr. **100**, 095309 (2025); `doi:10.1088/1402-4896/ae078e` *(IOP metadata HTTP 200; does not resolve the $Re_\lambda \to 10^4$ crossover)*.

**Classic background references (cited in Refs. 1–3; not independently opened)**:
5. S. B. Pope, *Turbulent Flows* (Cambridge University Press, 2000) *(model spectrum parameters $C_K = 1.58, \beta = 5.2, c_\eta = 0.40$)*.
6. Z.-S. She and E. Leveque, Phys. Rev. Lett. **72**, 336 (1994) *(multifractal $D(h)$ model)*.
7. U. Frisch and M. Vergassola, Europhys. Lett. **14**, 439–444 (1991) *(fluctuating viscous cutoff $\eta_h = L Re^{-1/(1+h)}$)*.
8. T. Ishihara et al., J. Phys. Soc. Jpn. **74**, 1464 (2005) *(dissipation-range fit cited in FLL22)*.
9. J. Bec, H. Homann, and S. S. Ray, Phys. Rev. Lett. **112**, 184501 (2014) *(vertical alignment and settling-particle clustering at $Fr \ll 1$, cited in FLL22)*.
10. K. Gustavsson, S. Vajedi, and B. Mehlig, Phys. Rev. Lett. **112**, 214501 (2014) *(clustering of settling particles in random flows, cited in FLL22)*.
11. Y. Park and C. Lee, Phys. Rev. E **89**, 061004(R) (2014) *(columnar clustering patterns of settling particles, cited in FLL22)*.

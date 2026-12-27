# PC-007890: Primary Electron Acceleration Site in the Flare Corona — Analytical Regime Theory, Converged Fokker–Planck PDE/SDE Attribution, and 2.5D Resistive MHD Verification

## 1. Exact Claim and Scope

**Target Claim.** Within the isotropic Parker–Fokker–Planck transport framework (the exact transport model used in recent 3D/2.5D flare simulations by Li et al. 2025 `arXiv:2508.12990`, Ren et al. 2026 `arXiv:2609.02151`, and Seo et al. 2026 `arXiv:2611.06763`), extended here to include relativistic Coulomb energy losses, above-the-loop-top (ALT) magnetic-bottle escape, and exact additive-functional trajectory energy-gain attribution, the dominant acceleration site of nonthermal electrons observed in an ALT coronal flare source—locally near the base of the current sheet and termination shock/ALT ($y \le y_{\rm base}$) versus higher in the reconnecting current sheet ($y > y_{\rm base}$)—is controlled quantitatively by five dimensionless flare parameters:
1. the current-sheet (CS) Péclet number $\mathrm{Pe}_{\rm CS}(E) = u_1 L_{\rm CS} / \kappa_\parallel(E)$,
2. the fast-mode termination-shock (TS) compression ratio $r_s = u_1/u_2$ (controlled self-consistently in MHD by the guide-field ratio $B_g/B_0$ and upstream plasma beta $\beta_0$ through the fast-mode Mach number $M_{\rm fast}$),
3. the integrated CS vs. distributed ALT compression numbers $\Gamma_{\rm CS} = \bar{\mathcal{C}}_{\rm CS} L_{\rm CS}/u_1$ and $\Gamma_{\rm ALT} = \bar{\mathcal{C}}_{\rm ALT} L_{\rm ALT}/u_2$ (and their local compression-rate ratio $\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS}$),
4. the magnetic-bottle escape parameter $\beta_{\rm esc} = v_{\rm esc}/u_2$, and
5. the relativistic collisional transit number $\Lambda_{\rm coll}(E) = (L_{\rm CS}/u_1)\,|\dot{E}_{\rm coll}(E)|/E = (L_{\rm CS}/u_1)(1 + \gamma_L^{-1}) L(p)/p \propto n_{\rm CS} L_{\rm CS}/(u_1 E^{3/2})$.

Specifically, we establish four quantitatively verified results:
1. **Exact Feynman–Hellmann Energy-Gain Attribution Theorem (1D Flux-Channel Limit):** For steady coupled CS + TS + ALT Parker transport with constant $\kappa$, the asymptotic power-law index $\gamma_*$ of $F = p^3 f \propto p^{-\gamma_*}$ satisfies the closed-form dispersion relation $Y_2(\gamma_*) - r_s Y_1(\gamma_*) - \frac{r_s-1}{3}\gamma_* = 0$, and the exact regional log-momentum gain partition is $F_k^{(\infty)} = -\partial \ln \gamma_* / \partial \ln \theta_k$ ($k \in \{\text{CS}, \text{TS}, \text{ALT}\}$), verified against finite-volume PDE solutions to $\le 0.0028$ absolute error across all regimes. In the high-Péclet coherent-shock regime ($\mathrm{Pe}_{\rm CS} \gg 1$, $r_s > 1$), repeated shock crossings sample only an upstream precursor depth $\ell_{\rm diff} = L_{\rm CS}/\mathrm{Pe}_{\rm CS}$, giving the closed-form scaling $F_{\rm CS}^{(\infty)}/F_{\rm TS}^{(\infty)} \approx \Gamma_{\rm CS}/[\mathrm{Pe}_{\rm CS}(1 - r_s^{-1})]$, whereas low-to-intermediate energies receive a single-pass CS pre-acceleration floor $\Delta\ln p_{\rm CS,1} \approx \frac{1}{3}\Gamma_{\rm CS}$.
2. **Quantified Transport/Trapping Illusion and Topology-Dependent Spectral-Index Jump $\Delta\delta = \delta_{\rm CS} - \delta_{\rm ALT}$:**
   - Across our 180-point 1D QLT dimensionless regime grid (`regime_map_1d.csv`), **20/180 parameter points** occupy a **Transport/Trapping Illusion zone** with **bright ALT concentration ($\mathcal{R}_n(100\,\mathrm{keV}) = \bar{n}_{\rm ALT}/\bar{n}_{\rm CS} = 3.016\text{--}24.987$)** even though **$50.2\%\text{--}89.3\%$ of those electrons' energy was gained higher in the CS** ($F_{\rm base}(100\,\mathrm{keV}) = 0.1073\text{--}0.4978$). Separately, in our 2.5D MHD runs at high guide field ($B_g/B_0 = 1.00\text{--}1.20$), 20–40 keV electrons likewise remain concentrated in the ALT ($\mathcal{R}_n(20\text{--}40) = 1.336\text{--}2.180$, up to $3.074$ at offset $+0.06$) while gaining $71.9\%\text{--}82.0\%$ of their net energy in the CS ($F_{\rm base,net} = 0.1805\text{--}0.2812$). Thus a bright ALT coronal source alone does not prove local ALT acceleration.
   - **Topology-dependent $\Delta\delta = \delta_{\rm CS} - \delta_{\rm ALT}$:** Crucially, the sign of $\Delta\delta$ is **NOT** a universal indicator independent of magnetic connectivity:
     - In a **1D magnetically connected flux channel** with QLT $\kappa \propto v^{4/3}$, TS-accelerated high-energy electrons diffuse further upstream into the CS over $\ell_{\rm diff}(E) \propto E^{2/3}$, making the CS spectrum *harder* than the ALT spectrum ($\Delta\delta < 0$ in **105/113 = 92.9%** of TS/ALT-dominated points in `regime_map_1d.csv`, median $-0.248$, range $[-1.767, +0.244]$), whereas the 20 trapping-illusion CS-dominated rows span $[-0.435, +0.485]$ (7/20 positive) and shockless CS-dominated Coulomb regimes reach $\Delta\delta = +0.83\text{ to }+2.23$.
     - In **2D magnetically disconnected closed loop arcades** (Pillar 3 at $\kappa_\perp/\kappa_\parallel = 0.01$, small $\kappa_0 = 3\times 10^{-3}$), closed arcade loops magnetically insulate ALT-accelerated electrons from freshly injected soft CS electrons, producing **positive** $\Delta\delta > 0$ ($+0.54$ to $+2.11$ depending on grid resolution and $\beta_0$) when TS acceleration dominates; increasing $\kappa_0$ to $1.2\times 10^{-2}$ restores upstream precursor penetration and drives $\Delta\delta \to 0$ / negative ($+0.102$ at $256^2$, $-0.009$ at $320^2$), bridging Pillar 3 smoothly back to Pillar 1.
3. **Compression-Rate High-Pass Filtering by Coronal Coulomb Losses:** Relativistic Coulomb drag acts as a high-pass filter favoring whichever spatial region has the larger local compression rate $\mathcal{C}$:
   - In flares with a coherent or weak termination shock ($r_s \ge 1.4$) **or** in shockless flares whose distributed ALT compression rate exceeds CS compression ($\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS} > 1$, e.g., `No_TS_StrongALT` with $\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS} = 6.00$), adding realistic coronal densities ($n_e = 10^9\text{--}10^{10}\,\mathrm{cm}^{-3}$, $\Lambda_{\rm coll}(30\,\mathrm{keV}) = 1.24\text{--}12.41$) **strongly increases local base/TS dominance** at $25\text{--}100\,\mathrm{keV}$ (at $r_s=2.5$, $F_{\rm base}(25\,\mathrm{keV})$ rises from $0.5918$ at $n_e=0$ to $0.9168$ at $10^9\,\mathrm{cm}^{-3}$ and $0.9868$ at $10^{10}\,\mathrm{cm}^{-3}$; in `No_TS_StrongALT`, $F_{\rm base}(50\,\mathrm{keV})$ rises from $0.8866 \to 0.9982$) because Coulomb drag wipes out slower CS pre-acceleration en route while strong local TS/ALT compression overcomes drag.
   - Conversely, in shockless turbulent flares where CS compression outpaces ALT compression ($\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS} < 1$, e.g., `No_TS_TurbCS` with $r_s=1.0, \Gamma_{\rm CS}=2.5, \Gamma_{\rm ALT}=0.6$, $\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS} = 0.96$), Coulomb losses **reduce** $F_{\rm base}(50\,\mathrm{keV})$ from $0.4542$ to $0.2740\text{--}0.2918$ (and $F_{\rm base}(100\,\mathrm{keV})$ from $0.5514 \to 0.2575$) while suppressing $\mathcal{R}_n(50\,\mathrm{keV})$ from $8.404$ to $0.408$ as trapped ALT electrons cool faster than distributed ALT turbulence can re-accelerate them.
4. **Self-Consistent 2.5D Compressible Resistive MHD Guide-Field Crossover:** In 2.5D resistive MHD flare simulations ($128^2 \to 192^2 \to 256^2 \to 320^2$, $\langle|\nabla\cdot\mathbf{B}|\rangle\Delta x \le 2.4\times 10^{-4}$ at $256^2$) coupled to 2D anisotropic-diffusion ($\kappa_\perp/\kappa_\parallel=0.01$) trajectory-tagged Parker SDEs at $\beta_0=0.04$ with a uniform unclamped region split $y_{\rm split} = y_{\rm TS} + 0.04$, increasing $B_g/B_0$ from $0.00 \to 1.20$ lowers the downward jet fast-mode Mach number monotonically ($M_{\rm fast} = 1.611 \to 0.264$) and eliminates the termination shock ($r_s = 1.733 \to 1.025$). Consequently, the net base/ALT energy-gain share flips from **strongly local base/TS-dominated** at weak guide field ($B_g/B_0 = 0.00$: $F_{\rm base,net} = 0.7515$ at $20\text{--}40\,\mathrm{keV}$, $0.8343$ at $50\text{--}100\,\mathrm{keV}$, $0.8878$ at $100\text{--}300\,\mathrm{keV}$ at $\kappa_0=3\times 10^{-3}$; and $0.6994, 0.7133, 0.6861$ at $\kappa_0=1.2\times 10^{-2}$ converging to within $1.8\%\text{--}3.1\%$ from $256^2 \to 320^2$) to **CS-dominated** above **$B_g/B_0 \approx 0.72\text{--}0.89$** ($M_{\rm fast} \approx 0.45\text{--}0.60$, bracketing both $192^2$/$256^2$ resolution and boundary offsets $\Delta y_{\rm split} \in \{+0.02, +0.04, +0.06\}$; at $256^2$, $F_{\rm base,net}(20\text{--}40) = 0.5487$ at $B_g=0.80$, dropping to $0.1805$ at $B_g=1.00$ and $0.2812$ at $B_g=1.20$). **Explicit high-$B_g$ tail scope:** At $S = 10^4$ in 2.5D Petschek MHD, strong guide fields $B_g/B_0 \ge 0.80$ suppress both the termination shock and $>30\,\mathrm{keV}$ nonthermal tail formation ($\mathrm{frac}_{>30\,\mathrm{keV}} \le 3.7\times 10^{-4}$), so the high-$B_g$ crossover in Pillar 3 is measured on the $20\text{--}40\,\mathrm{keV}$ energization band, whereas strong $>50\,\mathrm{keV}$ CS-dominated nonthermal tails require turbulent/3D CS compression ($\Gamma_{\rm CS} \gtrsim 1.5\text{--}2.5$) as parameterized in Pillar 1.

**Scope & Model Assumptions:**
- Transport uses the isotropic Parker–Fokker–Planck equation (assuming turbulent pitch-angle isotropization $\lambda_{\rm mfp} \ll L_{\rm CS}$ and QLT parallel diffusivity $\kappa_\parallel \propto v^{4/3} B^{-1/3}$), without test-particle nonthermal pressure back-reaction onto the MHD plasma (as in Seo et al. 2026) and without kinetic/anisotropic pitch-angle or direct $E_\parallel$ X-line acceleration.
- The MHD parameter scan is 2.5D with localized Petschek resistivity ($\eta_0 = 10^{-4}$, $\eta_{\rm loc} = 1.2\times 10^{-3}$ at $y_X = 0.62$, square grids up to $320^2$), capturing self-consistent outflow jets, fast-mode termination shocks, closed line-tied loop arcades, and guide-field/beta scalings, without 3D flux-rope/interchange turbulence (Li et al. 2025; Ren et al. 2026) or radiative/conductive MHD cooling.

---

## 2. Pillar 1: Exact Analytical Theory & 1D Finite-Volume PDE Attribution

### 2.1 Governing Equations and Exact Additive-Functional Attribution Identity

In conservative flux-channel form for $F(\mathbf{x}, u, t) = p^3 f(\mathbf{x}, p, t)$ with $u = \ln(p/p_0)$ (so $N(E)\,dE = 4\pi F\,du$, i.e. $N(E) \propto F / (dE/du)$), Parker's transport equation with relativistic Coulomb drag $L(\mathbf{x}, p) = 4\pi e^4 n_e \ln\Lambda / (m_e v^2)$ is:
$$\mathcal{L}_{\rm FP}[F] \equiv \frac{\partial F}{\partial t} + \nabla\cdot(\mathbf{V} F - \boldsymbol{\kappa}\nabla F) + \frac{\partial}{\partial u}\!\left[\left(\frac{1}{3}\mathcal{C}(\mathbf{x}) - \frac{L(\mathbf{x}, p)}{p}\right) F\right] = S(\mathbf{x}, u),$$
where $\mathcal{C}(\mathbf{x}) = -\nabla\cdot\mathbf{V}$ is the flow compression rate. Decomposing $\dot{E}(\mathbf{x}, u) = \sum_{k} \dot{E}_k(\mathbf{x}, u)$ across disjoint physical channels $k \in \{\text{CS}, \text{TS}, \text{ALT}, \text{coll}\}$, the phase-space density of energy gained in channel $k$ by particles currently at $(\mathbf{x}, u, t)$, namely $W_k(\mathbf{x}, u, t) \equiv \langle \Delta E_k \rangle_{(\mathbf{x},u,t)} F(\mathbf{x}, u, t)$, satisfies the exact linear moment PDE:
$$\mathcal{L}_{\rm FP}[W_k] = \dot{E}_k(\mathbf{x}, u)\,F(\mathbf{x}, u, t), \qquad \sum_k W_k(\mathbf{x}, u, t) \equiv \bigl(E(u) - E_0\bigr)\,F(\mathbf{x}, u, t)$$
for monoenergetic injection $S \propto \delta(u)$ (and identically for log-momentum gain $W_k^{(u)}$ summing to $u F$). Unlike region turn-on/off ablations (which alter the coupled transport distribution), this identity decomposes the exact full coupled solution without perturbing the dynamics.

### 2.2 Closed-Form 1D Dispersion Relation and Feynman–Hellmann Theorem

Consider $y \in [0, L]$ with ALT magnetic bottle $y \in (0, L_{\rm ALT})$ (downward speed $u_2 = u_1/r_s$, diffusivity $\kappa_2$, distributed compression $\Gamma_{\rm ALT} = \mathcal{C}_{\rm ALT} L_{\rm ALT}/u_2$, Péclet number $\mathrm{Pe}_2 = u_2 L_{\rm ALT}/\kappa_2$), termination shock at $y = L_{\rm ALT}$ ($\mathcal{C}_{\rm TS} = (u_1 - u_2)\delta(y - L_{\rm ALT})$), and current sheet $y \in (L_{\rm ALT}, L)$ (speed $u_1$, diffusivity $\kappa_1$, $\Gamma_{\rm CS} = \mathcal{C}_{\rm CS} L_{\rm CS}/u_1$, $\mathrm{Pe}_1 = u_1 L_{\rm CS}/\kappa_1$). At $y=0$, magnetic-bottle escape imposes the Robin BC $u_2 F(0) + \kappa_2 \partial_y F(0) = \beta_{\rm esc} u_2 F(0)$ ($\beta_{\rm esc} = v_{\rm esc}/u_2 \ll 1$ for strong mirror/turbulent confinement; $\beta_{\rm esc} = 1$ for standard free-advection DSA). At $y = L$, either reflecting X-point ($u_1 F + \kappa_1 \partial_y F = 0$) or open CME escape ($F(L) = 0$) is imposed.

Taking the Laplace transform $\tilde{F}(y, \lambda) = \int_0^\infty e^{-\lambda u} F(y, u)\,du$ at constant $\kappa$ and setting $\lambda = -\gamma$ ($\gamma > 0$ is the spectral index of $F \propto p^{-\gamma}$, corresponding to $f \propto p^{-(3+\gamma)}$ and non-relativistic $N(E) \propto E^{-(1+\gamma/2)}$), defining $q_j = \sqrt{1 - \frac{4\Gamma_j \gamma}{3\mathrm{Pe}_j}}$ and the smooth analytic function $T_j(\gamma) = \tanh(\mathrm{Pe}_j q_j/2)/q_j$ (continuing to $\tan(\mathrm{Pe}_j\tilde{q}_j/2)/\tilde{q}_j$ when $q_j^2 < 0$), the exact regional admittances $\Phi_j / F_{\rm TS}$ at $y = L_{\rm ALT}^\pm$ are:
$$Y_1^{\rm ref}(\gamma) = \frac{\frac{2\Gamma_{\rm CS}\gamma}{3\mathrm{Pe}_1}\,T_1}{1 + T_1}, \qquad Y_1^{\rm open}(\gamma) = \frac{1}{2} - \frac{1}{2 T_1}, \qquad Y_2(\gamma) = \frac{\beta_{\rm esc}(1 + T_2) - \frac{2\Gamma_{\rm ALT}\gamma}{3\mathrm{Pe}_2}\,T_2}{(2\beta_{\rm esc} - 1) T_2 + 1}.$$
Integrating across the termination shock yields the exact dispersion relation determining the principal eigenvalue $\gamma_*$:
$$\mathcal{D}(\gamma_*; \theta_{\rm CS}, \theta_{\rm TS}, \theta_{\rm ALT}) \equiv Y_2(\gamma_*; \theta_{\rm ALT}\Gamma_{\rm ALT}) - r_s\,Y_1(\gamma_*; \theta_{\rm CS}\Gamma_{\rm CS}) - \theta_{\rm TS}\frac{r_s - 1}{3}\gamma_* = 0.$$
Differentiating $\mathcal{L}_\lambda \tilde{F} = \tilde{S}$ with respect to the regional compression multipliers $\theta_k$ (at $\theta_k = 1$) gives $\tilde{W}_k^{(u)}(y, \lambda) = -\lambda^{-1}\partial\tilde{F}/\partial\theta_k$. Extracting the dominant pole at $\lambda = -\gamma_*$ yields the **exact asymptotic attribution theorem**:
$$F_k^{(\infty)} \equiv \lim_{p\to\infty}\frac{\langle \Delta\ln p_k \rangle}{\ln(p/p_0)} = -\left.\frac{\partial \ln \gamma_*}{\partial \ln \theta_k}\right|_{\theta=1}, \qquad \sum_{k\in\{\rm CS, TS, ALT\}} F_k^{(\infty)} = 1.$$
Special limits check immediately:
- **Classical 1D DSA** ($\Gamma_{\rm CS} = \Gamma_{\rm ALT} = 0$, $\beta_{\rm esc} = 1$, $\mathrm{Pe}_1 \to \infty$): $Y_1 = 0$, $Y_2 = 1 \implies \gamma_* = 3/(r_s - 1)$, $F_{\rm TS}^{(\infty)} = 1$.
- **Magnetic-bottle hardening & pile-up** ($\Gamma_{\rm ALT} = 0$, $\beta_{\rm esc} < 1$): $Y_2 = \beta_{\rm esc} e^{\mathrm{Pe}_2}/[\beta_{\rm esc}(e^{\mathrm{Pe}_2}-1)+1] < 1$ and $F_{\rm ALT}(0)/F_{\rm TS} = e^{\mathrm{Pe}_2}/[\beta_{\rm esc}(e^{\mathrm{Pe}_2}-1)+1]$.
- **High-Péclet scaling** ($\mathrm{Pe}_1 \gg 1$, $r_s > 1$): $T_1 \to 1$, $Y_1^{\rm ref} \approx \frac{\Gamma_{\rm CS}\gamma}{3\mathrm{Pe}_1}$, hence $F_{\rm CS}^{(\infty)} / F_{\rm TS}^{(\infty)} \approx \frac{\Gamma_{\rm CS}}{\mathrm{Pe}_1(1 - r_s^{-1})}$.

### 2.3 Limiting-Case Verifications and Grid Convergence Table (1D Finite-Volume PDE)

We discretize the steady-state $(y, u)$ PDE with exponentially fitted Scharfetter–Gummel spatial fluxes and split positive/negative momentum fluxes (`analytical_and_1d_pde.py`), whose discrete telescoping product rule enforces $\sum_k W_k = (E - E_0) F$ to machine precision ($\le 1.40\times 10^{-14}$).

**Table 1: Limiting-case and exact analytical Feynman–Hellmann verification ($N_y=400, N_u=640$).**

| Benchmark | Exact / Analytical $\gamma$ | PDE $\gamma$ | Rel. Err. | Analytical $F_{\rm base}^{(\infty)}$ | PDE Slope $F_{\rm base}$ | Abs. Diff. | $\mathcal{R}_n$ (Ana / PDE) | Sum-Rule Err. |
|---|---|---|---|---|---|---|---|---|
| 1D DSA ($r_s=2.0$) | 3.00000 | 2.97154 | 0.95% | 1.0000 | 1.0000 | 0.0000 | — | $2.83\times 10^{-15}$ |
| 1D DSA ($r_s=2.5$) | 2.00000 | 1.98730 | 0.64% | 1.0000 | 1.0000 | 0.0000 | — | $4.32\times 10^{-15}$ |
| 1D DSA ($r_s=3.0$) | 1.50000 | 1.49284 | 0.48% | 1.0000 | 1.0000 | 0.0000 | — | $4.32\times 10^{-15}$ |
| 1D DSA ($r_s=4.0$) | 1.00000 | 0.99681 | 0.32% | 1.0000 | 1.0000 | 0.0000 | — | $4.53\times 10^{-15}$ |
| HighPe_TS_dom ($\mathrm{Pe}_1=20, r_s=2.5$) | 1.22470 | 1.21597 | 0.71% | 0.8934 | 0.8962 | 0.0028 | 31.35 / 32.20 | $3.22\times 10^{-15}$ |
| MidPe_Synergy ($\mathrm{Pe}_1=5, r_s=2.5$) | 0.49736 | 0.49626 | 0.22% | 0.6753 | 0.6768 | 0.0015 | 5.66 / 5.69 | $3.55\times 10^{-15}$ |
| LowPe_CS_dom ($\mathrm{Pe}_1=1.5, r_s=2.5$) | 0.26854 | 0.26829 | 0.09% | 0.4510 | 0.4514 | 0.0005 | 1.97 / 1.97 | $2.74\times 10^{-15}$ |
| OpenUpper_MidPe ($\mathrm{Pe}_1=3, r_s=2.5$) | 0.54884 | 0.54699 | 0.34% | 0.6191 | 0.6201 | 0.0010 | 3.77 / 3.79 | $2.90\times 10^{-15}$ |
| NoShock_TurbCS ($r_s=1.0, \Gamma_{\rm CS}=2.0$) | 1.21682 | 1.20866 | 0.67% | 0.5524 | 0.5524 | 0.0000 | 7.13 / 7.13 | $2.88\times 10^{-15}$ |
| TrappingIllusion ($r_s=1.1, \Gamma_{\rm CS}=2.5$) | 0.45243 | 0.45134 | 0.24% | 0.1756 | 0.1758 | 0.0003 | 3.88 / 3.88 | $4.11\times 10^{-15}$ |
| Pure Coulomb slowing-down ($4\text{--}17\,\mathrm{keV}$) | Exact $p/L(p)$ | — | 1.62% max | — | — | — | — | — |

**Table 2: 1D PDE Grid Convergence Table (QLT $\kappa \propto v^{4/3}$ + Coulomb $n_e = 3\times 10^9\,\mathrm{cm}^{-3}$, $r_s=2.5$, $\Gamma_{\rm CS}=1.5$, $\beta_{\rm esc}=0.3$, open upper CS; production grid $400\times 320$, plus one full refinement beyond at $800\times 640$).**

| Grid ($N_y \times N_u$) | Wall (s) | $F_{\rm base}(30\,\mathrm{keV})$ | $F_{\rm base}(100\,\mathrm{keV})$ | $F_{\rm base}(300\,\mathrm{keV})$ | $\mathcal{R}_n(100\,\mathrm{keV})$ | $\delta_{\rm ALT}$ (40–300 keV) | $\delta_{\rm CS}$ (40–300 keV) | Sum-Rule Err. |
|---|---|---|---|---|---|---|---|---|
| $100 \times 80$ | 0.04 | 0.9385 | 0.8749 | 0.8065 | 9.090 | 1.9206 | 1.6176 | $3.51\times 10^{-15}$ |
| $200 \times 160$ | 0.25 | 0.9406 | 0.8721 | 0.8032 | 8.739 | 2.0012 | 1.7335 | $7.72\times 10^{-15}$ |
| **$400 \times 320$ (prod.)** | 1.58 | **0.9433** | **0.8721** | **0.8027** | **8.558** | **2.0675** | **1.8260** | $1.37\times 10^{-14}$ |
| **$800 \times 640$ (+1 beyond)** | 10.50 | **0.9452** | **0.8727** | **0.8030** | **8.465** | **2.1025** | **1.8747** | $1.40\times 10^{-14}$ |

Change from $400\times 320$ to $800\times 640$ is $0.06\%$ in $F_{\rm base}(100\,\mathrm{keV})$, $0.03\%$ in $F_{\rm base}(300\,\mathrm{keV})$, and $1.09\%$ in $\mathcal{R}_n(100\,\mathrm{keV})$. Note $\Delta\delta = \delta_{\rm CS} - \delta_{\rm ALT} = -0.228 < 0$ at $800\times 640$, reflecting upstream shock-precursor hardening ($\ell_{\rm diff} \propto E^{2/3}$) in a 1D connected flux channel.

---

## 3. Pillar 2: Independent Trajectory-Tagged Itô-SDE Verification ($<1\%$ Agreement on $F_{\rm base}$)

To verify the deterministic PDE attribution independently, `pde_vs_sde_2d_verify.py` integrates individual pseudo-particle trajectories in Numba with running energy-gain counters $(\Delta E_{\rm CS}, \Delta E_{\rm TS}, \Delta E_{\rm ALT}, \Delta E_{\rm coll})$ and the drift-corrected partially reflecting Robin boundary exit probability $P_{\rm abs} = v_{\rm esc}\Delta t / (\sqrt{\kappa\Delta t/\pi} + \frac{1}{2}u_2\Delta t)$ across a resolved $1.5\,\mathrm{Mm}$ shock ramp (`ts_width_cm = 1.5e8`).

**Table 3: Independent Itô-SDE convergence in $(N_p, \Delta t)$ vs. $800\times 640$ PDE (Case 1: Collisionless QLT $\kappa(p)$, $\mathrm{Pe}_{1,0}=15$, $r_s=2.5$, $\Gamma_{\rm CS}=1.5$, $\beta_{\rm esc}=0.3$).**

| Solver / $(N_p, \Delta t)$ | $F_{\rm base}(30, 100, 250\,\mathrm{keV})$ | Rel. Err. $F_{\rm base}(100)$ | $\mathcal{R}_n(100\,\mathrm{keV})$ | Rel. Err. $\mathcal{R}_n$ | $\delta_{\rm ALT}$ | Rel. Err. $\delta_{\rm ALT}$ |
|---|---|---|---|---|---|---|
| **PDE Reference ($800\times 640$)** | **(0.6167, 0.7115, 0.6846)** | — | **5.110** | — | **1.4045** | — |
| SDE $(15\text{k}, 0.032\,\mathrm{s})$ | (0.6068, 0.7105, 0.6789) | 0.15% | 5.276 | 3.25% | 1.4085 | 0.29% |
| SDE $(30\text{k}, 0.016\,\mathrm{s})$ | (0.6137, 0.7091, 0.6849) | 0.34% | 5.247 | 2.68% | 1.3992 | 0.38% |
| **SDE $(60\text{k}, 0.008\,\mathrm{s})$ (prod.)** | **(0.6124, 0.7100, 0.6862)** | **0.22%** | **5.090** | **0.40%** | **1.4080** | **0.25%** |
| **SDE $(120\text{k}, 0.004\,\mathrm{s})$ (+1 beyond)** | **(0.6179, 0.7113, 0.6847)** | **0.04%** | **5.055** | **1.07%** | **1.4011** | **0.24%** |

Two additional independent PDE-vs-SDE regime checks (`pillar2_sde_verify.json`; $<1\%$ agreement applies specifically to $F_{\rm base}$ across all three cases):
- **Case 2 (Collisional QLT, $n_e = 2\times 10^9\,\mathrm{cm}^{-3}$, $E_0=25\,\mathrm{keV}$, $N_p = 2.5\times 10^5$, $100\,\mathrm{keV}$):** PDE $F_{\rm base} = 0.8467$ vs. SDE $0.8498$ (**$0.36\%$ rel. err.**); PDE $\mathcal{R}_n = 8.657$ vs. SDE $7.719$ ($10.83\%$ MC sampling variance from the collisionally depleted $100\,\mathrm{keV}$ CS denominator).
- **Case 3 (CS-Dominated Trapping Illusion, $r_s=1.1$, $\Gamma_{\rm CS}=2.2$, $\beta_{\rm esc}=0.15$, $50\,\mathrm{keV}$):** PDE $F_{\rm base} = 0.3747$ vs. SDE $0.3745$ (**$0.0001$ abs. diff.**); PDE $\mathcal{R}_n = 8.117$ vs. SDE $8.292$ ($2.16\%$ rel. err.).

---

## 4. Coronal Coulomb Collisions and Unified Placement of 2021–2026 Studies

**Table 4: Compression-rate high-pass filtering by relativistic coronal Coulomb losses ($400\times 320$ PDE, QLT $\kappa$, $L_{\rm CS}=60\,\mathrm{Mm}$, $L_{\rm ALT}=15\,\mathrm{Mm}$, $u_1=1500\,\mathrm{km\,s}^{-1}$, $\mathrm{Pe}_{1,0}=30$, $\beta_{\rm esc}=0.3$; exact relativistic $\Lambda_{\rm coll}(30\,\mathrm{keV}) = (L_{\rm CS}/u_1)(1+\gamma_L^{-1})L(p)/p$).**

| Regime ($\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS}$) | $n_e\,(\mathrm{cm}^{-3})$ | $\Lambda_{\rm coll}(30\,\mathrm{keV})$ | $F_{\rm base}(25\,\mathrm{keV})$ | $F_{\rm base}(50\,\mathrm{keV})$ | $F_{\rm base}(100\,\mathrm{keV})$ | $F_{\rm base}(300\,\mathrm{keV})$ | $\mathcal{R}_n(50\,\mathrm{keV})$ | $\delta_{\rm ALT}$ | $\delta_{\rm CS}$ |
|---|---|---|---|---|---|---|---|---|---|
| Coherent TS ($r_s=2.5, \Gamma_{\rm CS}=1.5, \Gamma_{\rm ALT}=0.2$; $0.21$) | 0 | 0.00 | 0.5918 | 0.7150 | 0.7766 | 0.7665 | 15.567 | 1.496 | 0.927 |
| Coherent TS ($r_s=2.5$) | $10^9$ | 1.24 | 0.9168 | 0.8933 | 0.8621 | 0.7976 | 12.684 | 1.681 | 1.256 |
| Coherent TS ($r_s=2.5$) | $3\times 10^9$ | 3.72 | 0.9522 | 0.9141 | 0.8720 | 0.8027 | 9.120 | 2.226 | 2.038 |
| Coherent TS ($r_s=2.5$) | $10^{10}$ | 12.41 | 0.9868 | 0.9666 | 0.9160 | 0.8173 | 5.854 | 5.281 | 5.351 |
| Weak TS ($r_s=1.4, \Gamma_{\rm CS}=2.0, \Gamma_{\rm ALT}=0.4$; $0.57$) | 0 | 0.00 | 0.5119 | 0.5669 | 0.6457 | 0.6678 | 13.883 | 1.942 | 1.596 |
| Weak TS ($r_s=1.4$) | $3\times 10^9$ | 3.72 | 0.9280 | 0.8506 | 0.7774 | 0.7028 | 9.150 | 3.911 | 3.812 |
| No TS / Turb. CS ($r_s=1.0, \Gamma_{\rm CS}=2.5, \Gamma_{\rm ALT}=0.6$; **$0.96 < 1$**) | 0 | 0.00 | 0.4144 | 0.4542 | 0.5514 | 0.6283 | 8.404 | 1.940 | 2.084 |
| No TS / Turb. CS ($0.96 < 1$) | $3\times 10^9$ | 3.72 | 0.3438 | 0.2740 | 0.3763 | 0.5102 | 3.391 | 4.228 | 5.061 |
| No TS / Turb. CS ($0.96 < 1$) | $10^{10}$ | 12.41 | 0.3458 | 0.2918 | 0.2575 | 0.4082 | 0.408 | 20.419 | 22.645 |
| No TS / Strong ALT ($r_s=1.0, \Gamma_{\rm CS}=0.8, \Gamma_{\rm ALT}=1.2$; **$6.00 > 1$**) | 0 | 0.00 | 0.7446 | 0.8866 | 0.9368 | 0.9443 | 49.616 | 1.753 | 0.657 |
| No TS / Strong ALT ($6.00 > 1$) | $3\times 10^9$ | 3.72 | 0.9963 | 0.9957 | 0.9888 | 0.9661 | 71.218 | 2.713 | 1.325 |
| No TS / Strong ALT ($6.00 > 1$) | $10^{10}$ | 12.41 | 0.9953 | 0.9982 | 0.9949 | 0.9738 | 278.569 | 9.635 | 7.367 |

**Table 5: 1D-effective placement of published 2021–2026 benchmarks onto our regime map (`pillar1_results.json`).** Exact published physical parameters $(B_0, n_0, \kappa_\parallel)$ from the opened papers are used where specified; $(L_{\rm ALT}, L_{\rm CS}, r_s, \Gamma_{\rm CS}, \Gamma_{\rm ALT}, \beta_{\rm esc})$ represent 1D-effective transport surrogates.

| Study / Benchmark | Published $(B_0, n_0)$ & $\kappa_\parallel(10\,\mathrm{keV})$ | $\mathrm{Pe}_{1}(10\,\mathrm{keV})$ | 1D-Effective $(r_s, \Gamma_{\rm CS}, \Gamma_{\rm ALT}, \beta_{\rm esc})$ | $F_{\rm base}(30, 100, 300\,\mathrm{keV})$ as modeled | $F_{\rm base}(30, 100, 300\,\mathrm{keV})$ w/ real $n_e$ | $\mathcal{R}_n(100)$ (1D) | Dominant Site |
|---|---|---|---|---|---|---|---|
| Li et al. (2025, `2508.12990`) | $9.9\,\mathrm{G}$, $2.5\times 10^8\,\mathrm{cm}^{-3}$; QLT $6.59\times 10^{15}$ | 84.98 | $(2.3, 0.7, 0.25, 0.25)$ | (0.8335, 0.9396, 0.9452) [$n=0$] | (0.9748, 0.9698, 0.9546) [$2.5\times 10^8$] | 43.28 / 36.38 | Local TS/base |
| Ren et al. (2026, `2609.02151`) | $20\,\mathrm{G}$, $10^9\,\mathrm{cm}^{-3}$; QLT $3.28\times 10^{15}$ | 146.17 | $(1.0, 1.2, 1.20, 0.25)$ | (0.6521, 0.8784, 0.9611) [$n=0$] | (0.9935, 0.9981, 0.9992) [$10^9$] | $2.36\times 10^4$* | Local turbulent ALT ($\mathcal{C}_{\rm ALT}>\mathcal{C}_{\rm CS}$); CS $=12\text{--}35\%$ vs. paper's $\delta E_{\rm CS}/\delta E_{\rm LT}=21\%$ ($17.4\%$ of total) |
| Seo et al. (2026, `2611.06763` Sec. II.2) | $50\,\mathrm{G}$, $2.5\times 10^9\,\mathrm{cm}^{-3}$, $V_{A0}=2181\,\mathrm{km\,s}^{-1}$; paper $\kappa_\parallel=6.1\times 10^{-5} L_0 V_{A0}=3.99\times 10^{14}$ | 1879.23 | $(2.6, 1.4, 0.20, 0.15)$ | (0.6343, 0.9107, 0.9701) [$n=0$] | (0.9955, 0.9975, 0.9970) [$2.5\times 10^9$] | 1307.6 / 941.4 | Local TS/base (Coulomb boosts 30 keV base share) |
| Chen et al. (2021, `2102.05173` Sec. IV) | Fitted $B=845^{+198}_{-47}\,\mathrm{G}$, $n_{\rm th}=2.4^{+0.9}_{-0.6}\times 10^{10}$ (DEM $3.8\times 10^{10}$), $v_A\approx 10^4\,\mathrm{km\,s}^{-1}$; 1D QLT $9.43\times 10^{14}$ | 1272.76 | $(2.5, 1.2, 0.40, 0.20)$, $u_1=3000\,\mathrm{km\,s}^{-1}$ | (0.9984, 0.9977, 0.9961) [$2.4\times 10^{10}$] | (0.9984, 0.9977, 0.9961) [$2.4\times 10^{10}$] | 226.14 | Strongly local ALT/TS |
| High-$B_g$ Confined Flare (prediction) | $30\,\mathrm{G}$, $5\times 10^8\,\mathrm{cm}^{-3}$; QLT $9.11\times 10^{15}$ | 65.88 | $(1.1, 2.2, 0.15, 0.15)$ | (0.3378, 0.2718, 0.4013) [$5\times 10^8$] | (0.3378, 0.2718, 0.4013) [$5\times 10^8$] | **22.49** | **CS-dominated w/ Trapping Illusion** |

*\*Note on 1D $\mathcal{R}_n(100)$ in `Ren_2026` ($23{,}633$ collisionless; $164{,}126$ with Coulomb):* In a 1D shockless channel at $\mathrm{Pe}_{1,0}=146$, unidirectional advection strongly suppresses upstream back-diffusion into the CS, producing an unphysically large 1D density contrast; in Ren et al.'s actual 3D MHD simulation, cross-field turbulent/flux-rope mixing populates the CS to moderate $\mathcal{R}_n$. Also note that in `Ren_2026`, $\mathcal{C}_{\rm ALT}/\mathcal{C}_{\rm CS} = 3.0 > 1$, so adding Coulomb losses *raises* $F_{\rm base}$ in full agreement with our Claim 3 compression-rate criterion.

---

## 5. Pillar 3: Self-Consistent 2.5D Compressible Resistive MHD + Anisotropic-Diffusion SDE Verification

We solve the 2.5D compressible resistive MHD equations (2nd-order MUSCL-MC + HLL Riemann solver + Dedner GLM divergence cleaning + RK2) on $[-0.5, 0.5] \times [0, 1.0]$ ($L_0 = 100\,\mathrm{Mm}$) with line-tied photosphere at $y=0$, open top/sides, and localized Petschek resistivity ($\eta_0 = 10^{-4}$, $\eta_{\rm loc} = 1.2\times 10^{-3}$ at $y_X=0.62$), saving 15 snapshots over $t \in [1.4, 2.8]\,t_A$. We then push $10^5\text{--}2.5\times 10^5$ pseudo-particles with 2D anisotropic QLT diffusion ($\kappa_\perp/\kappa_\parallel = 0.01$, projected in-plane field-line diffusion $\lambda_1 = \kappa_\perp + (\kappa_\parallel - \kappa_\perp)(1 - b_z^2)$) and trajectory-tagged energy accounting (`mhd_2d_flare_scan.py`).

**Explicit Pillar 3 SDE Boundary & Injection Specification:**
- **CS-only injection:** Monoenergetic $E_0 = 10\,\mathrm{keV}$ injection uniformly over $|x| \le 0.035$, $y \in [y_{\rm inj,lo}, 0.72]$ with $y_{\rm inj,lo} = \min(y_{\rm split} + 0.04, 0.66)$ (strictly above $y_{\rm split}$).
- **Open chromospheric precipitation:** Particles crossing $y < 0$ are absorbed immediately (open chromospheric loss without magnetic-bottle reflection), alongside open escape at $x = \pm 0.5$ and $y = 1.0$.
- **Uniform unclamped region split:** Every run uses the identical objective partition $y_{\rm split} = y_{\rm TS} + \Delta y_{\rm split}$ (default $+0.04$; no upper cap or clamp).

### 5.1 MHD Grid Convergence, Shock-Péclet Resolution Analysis, SDE Convergence, and Boundary Sensitivity

**Table 6a: 2.5D MHD + SDE Grid Convergence at $B_g/B_0 = 0.0$, $\beta_0 = 0.04$, $S = 10^4$, $\kappa_0 = 3\times 10^{-3}$ (ALL transport columns reported; production $256^2$, plus one resolution beyond at $320^2$).**

| Grid | Wall (s) | $\langle|\nabla\cdot\mathbf{B}|\rangle\Delta x$ | $\delta_{\rm sh}$ (FWHM) | $\mathrm{Pe}_{\rm sh,\parallel}(10)$ | $v_{\rm jet}$ | $M_{\rm fast}$ | $r_s$ | $y_{\rm TS}$ | $F_{\rm base,net}(20\text{--}40, 50\text{--}100, 100\text{--}300)$ | $\mathcal{R}_n(50\text{--}100, 100\text{--}300)$ | $\mathrm{frac}_{>100}$ | $\delta_{\rm ALT}$ | $\delta_{\rm CS}$ | $\Delta\delta$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $128^2$ | 10.6 | $4.2\times 10^{-4}$ | 0.03385 | 7.90 | 0.700 | 1.216 | 1.773 | 0.328 | (0.7738, 0.9083, 0.9602) | (76.02, —) | 0.00016 | 5.044 | 7.213 | +2.169 |
| $192^2$ | 29.1 | $3.0\times 10^{-4}$ | 0.02535 | 6.45 | 0.763 | 1.468 | 1.781 | 0.333 | (0.7634, 0.9069, 0.9558) | (18.69, 53.36) | 0.00255 | 3.577 | 5.306 | +1.729 |
| **$256^2$** | 83.5 | $2.4\times 10^{-4}$ | 0.02031 | 5.40 | **0.797** | **1.611** | **1.733** | **0.326** | **(0.7515, 0.8343, 0.8878)** | (8.278, 17.16) | 0.00903 | 2.919 | 3.954 | +1.035 |
| **$320^2$** | 178.9 | $1.9\times 10^{-4}$ | 0.01667 | 4.55 | **0.818** | **1.695** | **1.741** | **0.326** | **(0.7457, 0.7946, 0.7950)** | (4.758, 6.073) | 0.02214 | 2.558 | 3.102 | +0.544 |

**Table 6b: Same 2.5D MHD Grid Convergence at Higher Diffusivity $\kappa_0 = 1.2\times 10^{-2}$ ($\mathrm{Pe}_{\rm sh,\parallel}(10\,\mathrm{keV}) = 1.35 \to 1.14$, $\mathrm{Pe}_{\rm sh,\parallel}(30\,\mathrm{keV}) \approx 0.6$).**

| Grid | $\mathrm{Pe}_{\rm sh,\parallel}(10)$ | $F_{\rm base,net}(20\text{--}40)$ | $F_{\rm base,net}(50\text{--}100)$ | $F_{\rm base,net}(100\text{--}300)$ | $\mathcal{R}_n(50\text{--}100)$ | $\mathcal{R}_n(100\text{--}300)$ | $\mathrm{frac}_{>100}$ | $\delta_{\rm ALT}$ | $\delta_{\rm CS}$ | $\Delta\delta$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $128^2$ | 1.97 | 0.7480 | 0.8575 | 0.6710 | 6.108 | 1.372 | 0.00020 | 4.951 | 4.627 | $-0.324$ |
| $192^2$ | 1.61 | 0.7185 | 0.7806 | 0.6909 | 4.109 | 2.442 | 0.00169 | 3.678 | 3.645 | $-0.033$ |
| **$256^2$** | 1.35 | **0.6994** | **0.7133** | **0.6861** | **3.538** | **2.804** | 0.00624 | 3.049 | 3.151 | $+0.102$ |
| **$320^2$** | 1.14 | **0.6869** | **0.6914** | **0.6726** | **2.882** | **2.449** | 0.01436 | 2.688 | 2.679 | $-0.009$ |

**Explicit Shock-Resolution Convergence Diagnosis:**
- **Strictly grid-converged quantities ($256^2 \to 320^2$):** Macroscopic shock geometry and jump ($y_{\rm TS}: 0.3264 \to 0.3261$, $0.1\%$; $r_s: 1.733 \to 1.741$, $+0.5\%$; $v_{\rm jet}: 0.797 \to 0.818$, $+2.6\%$) and the net regional attribution $F_{\rm base,net}$ at $\kappa_0 = 1.2\times 10^{-2}$ across ALL three energy bands ($20\text{--}40$: $-1.8\%$; $50\text{--}100$: $-3.1\%$; $100\text{--}300$: $-2.0\%$), as well as $F_{\rm base,net}(20\text{--}40, 50\text{--}100)$ at $\kappa_0 = 3\times 10^{-3}$ ($-0.8\%$, $-4.8\%$; $100\text{--}300$: $-10.5\%$).
- **Resolution-drifting quantities ($\mathrm{Pe}_{\rm sh} > 1$ mechanism):** Because the inviscid HLL Riemann solver narrows the shock FWHM as $\delta_{\rm sh} \propto \Delta y$ ($0.0339 \to 0.0254 \to 0.0203 \to 0.0167$; peak $-\partial_y v_y = 24.0 \to 37.7 \to 52.8 \to 69.1$), low-energy $\mathrm{Pe}_{\rm sh,\parallel}(10\,\mathrm{keV}) = 5.40 \to 4.55$ at $\kappa_0 = 3\times 10^{-3}$ AND perpendicular shock Péclet $\mathrm{Pe}_{\rm sh,\perp} = \delta_{\rm sh} v_{\rm jet}/\kappa_\perp \gg 1$ across the horizontal-field loop-top core remain $>1$. Raising $\kappa_0$ from $3\times 10^{-3}$ to $1.2\times 10^{-2}$ sharply cuts the $256^2 \to 320^2$ drift in $\mathcal{R}_n(50\text{--}100)$ ($-42.5\% \to -18.5\%$) and $\mathcal{R}_n(100\text{--}300)$ ($-64.6\% \to -12.7\%$), while spectral hardness ($\delta_{\rm ALT}: 3.05 \to 2.69$) and high-energy tail yield ($\mathrm{frac}_{>100}: 0.0062 \to 0.0144$) continue to sharpen with finer shock cells. Consequently, we claim strict grid convergence only for the shock macrostructure ($y_{\rm TS}, r_s, v_{\rm jet}$) and base energy-gain attribution ($F_{\rm base,net}$), not for absolute high-energy tail amplitude $\mathrm{frac}_{>100}$ or $\mathcal{R}_n$ at $\kappa_0 = 3\times 10^{-3}$.

**Table 7: SDE Convergence in $(N_p, \Delta t)$ on Fiducial $256^2$ MHD and Unclamped Boundary-Placement Sensitivity ($y_{\rm split} = y_{\rm TS} + \Delta y_{\rm split}$).**

| Test / Case | Configuration | $y_{\rm split}$ | $F_{\rm base,net}(20\text{--}40)$ | $F_{\rm base,net}(50\text{--}100)$ | $F_{\rm base,net}(100\text{--}300)$ | $F_{\rm base,pos}(20\text{--}40)$ | $\mathcal{R}_n(20\text{--}40, 50\text{--}100)$ | $\delta_{\rm ALT}$ | Sum Err. |
|---|---|---|---|---|---|---|---|---|---|
| SDE Conv. ($B_g=0$) | $N_p=30\text{k}, \Delta t=1.0\times 10^{-3}$ | 0.3664 | 0.7444 | 0.8383 | 0.8858 | 0.7135 | (3.046, 8.248) | 2.954 | $3.12\times 10^{-3}$ |
| **SDE Conv. (prod.)** | **$N_p=100\text{k}, \Delta t=5.0\times 10^{-4}$** | 0.3664 | **0.7515** | **0.8343** | **0.8878** | **0.7184** | **(3.172, 8.278)** | **2.919** | $2.40\times 10^{-3}$ |
| **SDE Conv. (+1)** | **$N_p=250\text{k}, \Delta t=2.5\times 10^{-4}$** | 0.3664 | **0.7548** | **0.8343** | **0.9035** | **0.7198** | **(3.200, 8.292)** | **2.915** | $2.14\times 10^{-3}$ |
| Boundary ($B_g=0.00$) | $\Delta y_{\rm split} = +0.02, +0.04, +0.06$ | 0.346–0.386 | 0.6613 / 0.7515 / 0.7406 | 0.7613 / 0.8343 / 0.8525 | 0.8478 / 0.8878 / 0.9177 | 0.6341 / 0.7184 / 0.7472 | (2.22–4.17, 5.17–13.02) | — | — |
| Boundary ($B_g=0.80$) | $\Delta y_{\rm split} = +0.02, +0.04, +0.06$ | 0.446–0.486 | 0.4700 / 0.5487 / 0.6454 | — | — | 0.5069 / 0.5833 / 0.6786 | (2.826–12.812, —) | — | — |
| Boundary ($B_g=1.00$) | $\Delta y_{\rm split} = +0.02, +0.04, +0.06$ | 0.380–0.420 | 0.1611 / 0.1805 / 0.3172 | — | — | 0.1745 / 0.1929 / 0.3235 | (0.959–3.074, —) | — | — |

### 5.2 Self-Consistent Flare-Condition Scan ($B_g/B_0$, $\beta_0$, $\kappa_0$, $n_0$) & Two-Resolution Crossover Check

**Table 8: Self-Consistent 2.5D MHD Parameter Scan at $256^2$ ($\kappa_0 = 3\times 10^{-3}$, $n_0 = 0$, $N_p = 10^5$, $\Delta t = 5\times 10^{-4}$, uniform unclamped $y_{\rm split} = y_{\rm TS} + 0.04$).** Spectral indices $\delta$ are reported as `—` (`null` in JSON) whenever $\mathrm{frac}_{>30\,\mathrm{keV}} < 10^{-3}$ (no genuine $>30\,\mathrm{keV}$ nonthermal tail).

| Case ($B_g/B_0, \beta_0$) | $y_{\rm TS}$ / $y_{\rm split}$ | $v_{\rm jet}$ | $M_{\rm fast}$ | $r_s$ | $F_{\rm base,net}(20\text{--}40)$ | $F_{\rm base,net}(50\text{--}100)$ | $F_{\rm base,net}(100\text{--}300)$ | $\mathcal{R}_n(20\text{--}40)$ | $\mathcal{R}_n(50\text{--}100)$ | $\mathrm{frac}_{>30\,\mathrm{keV}}$ | $\delta_{\rm ALT}$ | $\delta_{\rm CS}$ | $\Delta\delta$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $(0.00, 0.04)$ | 0.326 / 0.366 | 0.797 | **1.611** | **1.733** | **0.7515** | **0.8343** | **0.8878** | 3.172 | 8.278 | 0.15471 | 2.919 | 3.954 | +1.035 |
| $(0.25, 0.04)$ | 0.342 / 0.382 | 0.769 | **1.412** | **1.627** | **0.7027** | **0.8273** | **0.9151** | 3.115 | 11.211 | 0.12311 | 3.500 | 4.984 | +1.484 |
| $(0.50, 0.04)$ | 0.371 / 0.411 | 0.670 | **0.972** | **1.438** | **0.6088** | **0.7681** | — | 2.505 | 12.763 | 0.03857 | 6.124 | 7.408 | +1.284 |
| $(0.80, 0.04)$ | 0.426 / 0.466 | 0.522 | **0.547** | **1.138** | **0.5487** | — | — | **6.033** | — | 0.00037 | — | — | — |
| $(1.00, 0.04)$ | 0.360 / 0.400 | 0.429 | **0.372** | **1.056** | **0.1805** | — | — | **1.336** | — | 0.00000 | — | — | — |
| $(1.20, 0.04)$ | 0.382 / 0.422 | 0.367 | **0.264** | **1.025** | **0.2812** | — | — | **2.180** | — | 0.00000 | — | — | — |
| $(0.00, 0.15)$ | 0.344 / 0.384 | 0.719 | **1.249** | **1.621** | **0.7758** | **0.9240** | **0.9547** | 2.568 | 15.194 | 0.08421 | 4.127 | 6.240 | +2.113 |
| $(0.00, 0.40)$ | 0.392 / 0.432 | 0.631 | **0.883** | **1.397** | **0.7972** | **0.9408** | — | 16.446 | — | 0.00690 | 8.090 | 8.400 | +0.310 |

**Two-Resolution & Boundary-Offset Bracket on the Guide-Field Crossover (`mhd_bg_scan_192_check`, `boundary_sensitivity`):**
- At $256^2$ with uniform unclamped $y_{\rm split} = y_{\rm TS} + 0.04$, $F_{\rm base,net}(20\text{--}40)$ crosses $0.50$ at $B_g/B_0 = 0.83$ ($M_{\rm fast} \approx 0.52$). Varying the region boundary across $\Delta y_{\rm split} \in \{+0.02, +0.04, +0.06\}$ shifts the $256^2$ crossing across $B_g/B_0 \in [0.74, 0.89]$ (while $B_g = 1.00$ stays strongly CS-dominated at $0.1611\text{--}0.3172$ for all offsets and all $\kappa_0 \in \{10^{-3}, 3\times 10^{-3}, 1.2\times 10^{-2}\}$: $0.0681, 0.1805, 0.3974$).
- Independent $192^2$ cross-check yields $F_{\rm base,net}(20\text{--}40) = 0.7634, 0.6309, 0.4536, 0.4976$ at $B_g = 0.00, 0.50, 0.80, 1.00$ (crossing $0.50$ at $B_g/B_0 = 0.72$, $M_{\rm fast} = 0.59$). Together, the two resolutions and boundary offsets bracket the 2.5D Petschek MHD ($S=10^4$) 20–40 keV crossover to **$B_g/B_0 \approx 0.72\text{--}0.89$ ($M_{\rm fast} \approx 0.45\text{--}0.60$)**.

**Diffusivity ($\kappa_0$) & Collisionality ($n_0$) Scan in 2.5D MHD (`mhd_kappa_coulomb_scan`):**
- At $B_g = 0.00$ (coherent TS), increasing $\kappa_0$ from $10^{-3} \to 3\times 10^{-3} \to 1.2\times 10^{-2}$ (lowering $\mathrm{Pe}_{\rm CS}$ by $12\times$) lowers $F_{\rm base,net}(100\text{--}300\,\mathrm{keV})$ monotonically from **$0.9234 \to 0.8878 \to 0.6861$**, $\mathcal{R}_n(50\text{--}100\,\mathrm{keV})$ from **$13.044 \to 8.278 \to 3.538$**, and $\Delta\delta$ from **$+1.753 \to +1.035 \to +0.102$** (and $-0.009$ at $320^2$), directly confirming Pillar 1's upstream shock-precursor expansion scaling.
- Turning on coronal Coulomb drag ($n_0 = 2\times 10^9$ and $6\times 10^9\,\mathrm{cm}^{-3}$) for $10\,\mathrm{keV}$ CS-injected electrons in the $100\,\mathrm{Mm}$ MHD flare thermalizes virtually $100\%$ of CS-injected electrons before they reach $>20\,\mathrm{keV}$ in the ALT source (all $>20\,\mathrm{keV}$ bands return `null`), reinforcing Pillar 1's collisional survival barrier: in dense impulsive flares ($n_e \gtrsim 2\times 10^9\,\mathrm{cm}^{-3}$), low-energy ($15\text{--}40\,\mathrm{keV}$) ALT electrons cannot originate from $10\,\mathrm{keV}$ thermal-tail injection high in the CS and must be injected/accelerated locally near the loop-top base.

---

## 6. Literature Searches, Closest Prior Results, Weakest Step, and Open Questions

- **Exact Searches Conducted (up through Dec 2026):**
  - Opened & read full arXiv HTML: `2508.12990` (Li et al. 2025, ApJ 991:202), `2611.06763` (Seo et al. 2026, ApJ 997:313), `2102.05173` (Chen et al. 2021, ApJL), `2607.01644` (= `10.3847/1538-4357/ae877b`, Sato et al. 2026, ApJ 1006:189), and newly discovered `2609.02151` (Ren, Cheng, Wang & Ding 2026, ApJ accepted). Opened Crossref metadata & web summaries for `10.1007/s11214-025-01153-x` (Drake et al. 2025, SSR 221:27) and `10.1007/s11214-026-01341-3` (Artemyev et al. 2026, SSR).
  - Web/arXiv queries: `"10.3847/1538-4357/ae877b" OR "loop-top" "test particles" "plasmoid" solar flare 2025 2026`; `"primary electron acceleration" solar flare "loop-top" "current sheet" 2025 2026`; `site:arxiv.org ("2608." OR "2609." OR "2610." OR "2611." OR "2612.") "solar flare" "electron acceleration" ("loop-top" OR "looptop" OR "current sheet" OR "termination shock")`; `"solar flare" "electron acceleration" "termination shock" "current sheet" 2026 site:arxiv.org`; `"turbulence-driven compression" OR "turbulent reconnection" "loop-top" "termination shock" "solar flare" site:arxiv.org 2025 OR 2026`; `"solar flare" "electron acceleration" "regime" OR "condition" ("current sheet" "loop-top" OR "termination shock") site:arxiv.org 2025 OR 2026`.
- **Closest Prior Results & What Is New Here:**
  - *Li et al. (2025, ApJ 991:202, `2508.12990`, Sec. III.5.4)* performed regional turn-on/off ablations in a single 3D MHD flare ($R_m=5\times 10^4$, collisionless, single $\kappa_0$); *Ren et al. (2026, `2609.02151`, Sec. IV)* tracked trajectories in a single 3D turbulent MHD run (no coherent TS, collisionless) finding $\delta E_{\rm CS}/\delta E_{\rm LT} = 21\%$ ($17.4\%$ of total gain); *Seo et al. (2026, ApJ 997:313, `2611.06763`)* simulated one 2D $B_g=0$ eruption with nonthermal pressure feedback (collisionless); *Sato et al. (2026, `2607.01644`)* compared two 2.5D loop-top snapshots.
  - **What is new:** (1) The exact analytical coupled CS–TS–ALT eigenvalue dispersion relation and Feynman–Hellmann regional energy-gain attribution theorem (exact additive-functional PDE decomposition without ablating the coupled dynamics); (2) the full 180-point dimensionless regime map quantifying the Transport/Trapping Illusion zone and establishing why the spatial spectral-index jump $\Delta\delta$ reverses sign between 1D connected channels ($\Delta\delta < 0$) and 2D magnetically disconnected closed arcades ($\Delta\delta > 0$); (3) the compression-rate high-pass filter law for relativistic Coulomb losses (amplifying whichever of TS/ALT vs. CS has the larger local compression rate); (4) the 2.5D resistive MHD parameter scan establishing the self-consistent guide-field crossover ($B_g/B_0 \approx 0.72\text{--}0.89$, $M_{\rm fast} \approx 0.45\text{--}0.60$ on $20\text{--}40\,\mathrm{keV}$ energization); and (5) unified 1D-effective placement of `2102.05173`, `2508.12990`, `2609.02151`, and `2611.06763` using their exact published $(B_0, n_0, \kappa_\parallel)$.
- **Weakest Step:** The MHD scan is 2.5D with localized Petschek resistivity ($S = 10^4$) and test-particle isotropic Parker transport (neglecting 3D oblique plasmoid/turbulent fragmentation of CS and TS, kinetic/anisotropic pitch-angle scattering, direct $E_\parallel$ X-line injection, and nonthermal pressure feedback on $r_s$). At $S = 10^4$, strong guide fields ($B_g/B_0 \ge 0.8$) suppress $>30\,\mathrm{keV}$ tail formation so Pillar 3's high-$B_g$ crossover is measured on 20–40 keV energization, and because the inviscid HLL shock thickness narrows with grid size ($\mathrm{Pe}_{\rm sh,\perp} > 1$), absolute tail yield $\mathrm{frac}_{>100}$ and spectral index $\delta$ still drift from $256^2 \to 320^2$ even though macroscopic shock structure and $F_{\rm base,net}$ converge cleanly.
- **What Remains Open:** Self-consistent 3D high-Lundquist ($S \gtrsim 10^6$) MHD + kinetic/focused-transport parameter scans combining (i) anisotropic pitch-angle scattering and direct X-line injection, (ii) Coulomb collisions, (iii) nonthermal pressure feedback on termination-shock compression, (iv) shock-resolved cross-field transport across quasi-perpendicular termination shocks, and (v) forward-modeled synthetic EOVSA/STIX microwave + HXR imaging spectroscopy to test the topology-dependent $\Delta\delta(B_g/B_0, n_e)$ prediction statistically across observed impulsive limb flares.

---

## 7. Files and Exact Reproduction Commands

All deliverables reside in `submission/PC-007890/` (all JSONs strictly RFC-8259 valid):
- `analytical_and_1d_pde.py` $\to$ produces `pillar1_results.json` and `regime_map_1d.csv`
- `pde_vs_sde_2d_verify.py` $\to$ produces `pillar2_sde_verify.json`
- `mhd_2d_flare_scan.py` $\to$ produces `pillar3_mhd_results.json` and `mhd_scan_summary.csv`
- `solution.md` (this report)

**Exact Reproduction Command (<=2 CPU cores):**
```bash
NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-007890/analytical_and_1d_pde.py && \
NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-007890/pde_vs_sde_2d_verify.py && \
NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-007890/mhd_2d_flare_scan.py
```

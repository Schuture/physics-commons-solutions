# Sub-Ion Collisionless Tearing of Sinusoidal and Harris Sheets: Unified KREHM-to-EMHD Asymptotics, Validity Boundaries, and Illustrative Nonlinear Simulations (PC-005921)

## Executive Summary (Scope: Partial Result)

This submission is a **partial result** addressing when collisionless tearing of thin current sheets can compete with a kinetic-Alfvén-wave (KAW) cascade in the sub-ion range ($d_e \ll \lambda \ll \rho_i$) and what magnetic-energy spectra linear tearing-mediated scaling estimates imply, compared with the $k_\perp^{-8/3}$ scaling of intermittent 2D-sheet KAW turbulence. The full nonlinear transition between volume-filling KAW, intermittent KAW, and tearing-mediated regimes across plasma $\beta$ and driving, finite-$\beta_e$ kinetic-electron / electron-FLR physics (including $\beta_i \sim \beta_e \sim 1\text{--}100$), 3D tearing-driven dual transfer, and imbalanced driving remain open.

Our analysis combines:
1. **Extended two-field sub-ion collisionless tearing theory with exact $\delta B_\parallel$ electron inertia** (Part 1, [`part1_tearing_eigenproblem.py`](part1_tearing_eigenproblem.py)), unifying the ultra-low-$\beta$ KREHM limit and the cold-electron finite-$\beta_i$ compressible EMHD limit via an exact parabolic-cylinder inner matching integral, cross-validated to $\le 1.04\times 10^{-7}$ between two independent spectral methods (`sinh`-mapped 2-field Chebyshev collocation up to $N=256$ and an exact $O(M)$ tridiagonal Sturm-bisection Fourier-Galerkin solver up to $M=524{,}288$ with exact fluid-ion gyrokinetic FLR operators $\Gamma_0, \Gamma_1$); and
2. **Illustrative 2D ($160^2 \to 384^2$) and modest-resolution 3D ($64^2\times 32 \to 96^2\times 48$) nonlinear pseudospectral simulations** (Part 2, [`part2_nonlinear_turbulence.py`](part2_nonlinear_turbulence.py)) of the free-energy- and generalized-helicity-conserving reduced fluid equations, used to illustrate transfer duality, flux-unfreezing sensitivity, and the direct fluid-PDE effect of restoring $\delta B_\parallel$ electron inertia.

### Principal Results

1. **Unified KREHM-to-EMHD Sub-Ion Collisionless Tearing Dispersion Relations (Theorems 1–2):**
   - Restoring perpendicular electron inertia on $\delta B_\parallel$ in the Boltzmann-ion, cold/isothermal-electron sub-ion two-field system introduces the exact finite-$\beta$ parameter
     $$\alpha_\beta \equiv \frac{\rho_{\rm eff}^2}{d_i^2} = \frac{\beta_i(1 + \tau^{-1})}{2 + \beta_i(1 + \tau^{-1})} = \frac{\beta_i + \beta_e}{2 + \beta_i + \beta_e} \in [0, 1),$$
     replacing $\partial_t\tilde\Phi$ by $\partial_t(\tilde\Phi - \alpha_\beta d_e^2\nabla_\perp^2\tilde\Phi) - \alpha_\beta d_e^2\{\tilde\Phi, \nabla_\perp^2\tilde\Phi\}$.
   - Exact Fourier / parabolic-cylinder matching across the inner layer (width $\delta_{\rm in} = \max(\Lambda, \alpha_\beta^{1/4}\Lambda^{1/2})\,d_e$, with $\Lambda = \tilde\gamma/\tilde k$, $\tilde\gamma = \gamma\lambda^2/(v_{A\lambda}\rho_{\rm eff})$, $\tilde k = k\lambda$, $\hat d_e = d_e/\lambda$) yields the closed-form matching integral
     $$\mathcal{I}(\mu) = \pi\mu^{1/4}\frac{\Gamma\!\left(\frac{3+\mu^{-1/2}}{4}\right)}{\Gamma\!\left(\frac{1+\mu^{-1/2}}{4}\right)}, \qquad \mu \equiv \frac{\alpha_\beta}{\Lambda^2},$$
     giving **unified matched-asymptotic dispersion relations** valid for all $\alpha_\beta \in [0, 1)$:
     - **Sinusoidal sheets ($f = \sin(x/\lambda)$):** $\mathcal{I}(\alpha_\beta/\Lambda^2)\left(\frac{\pi}{2}\Lambda^3 + \frac{\pi}{4}\tilde k^2\Lambda\right) = \hat d_e$, agreeing with exact eigenvalues to $3.1\%\text{--}3.7\%$ in $\tilde\gamma_{\max}$ and $0.01\%\text{--}0.44\%$ in $\tilde k_{\max}$ at $\hat d_e = 10^{-3}$ across $\alpha_\beta \in [0, 1]$.
       - *Ultra-low-$\beta$ KREHM limit ($\alpha_\beta \ll \Lambda^2$):* $\frac{\pi^2}{4}\Lambda^3 + \frac{\pi^2}{8}\tilde k^2\Lambda = \hat d_e \implies \tilde\gamma_{\max} = \sqrt{6}\,\pi^{-4/3}\hat d_e^{2/3} = 0.532365\,\hat d_e^{2/3}$, $\tilde k_{\max} = \sqrt{6}\,\pi^{-2/3}\hat d_e^{1/3} = 1.141938\,\hat d_e^{1/3}$, implying $E_B \propto k_\perp^{-25/9}$ (`-2.778`), $k_\parallel \propto k_\perp^{7/9}$.
       - *Finite-$\beta_i$ / EMHD limit ($\alpha_\beta \gg \Lambda^2$, cold electrons):* $C_0\alpha_\beta^{1/4}\left(\frac{\pi}{2}\Lambda^{5/2} + \frac{\pi}{4}\tilde k^2\Lambda^{1/2}\right) = \hat d_e$ with $C_0 = \pi\Gamma(3/4)/\Gamma(1/4) = 1.061824$, yielding $\tilde\gamma_{\max} = 0.553256\,\alpha_\beta^{-1/5}\hat d_e^{4/5}$, $\tilde k_{\max} = 1.005039\,\alpha_\beta^{-1/10}\hat d_e^{2/5}$, implying $E_B \propto k_\perp^{-43/15}$ (`-2.867`), $k_\parallel \propto k_\perp^{13/15}$.
     - **Harris sheets ($f = \tanh(x/\lambda)$):** $\mathcal{I}(\alpha_\beta/\Lambda^2)\frac{\Lambda\sqrt{\tilde k^2+\Lambda^2}}{1-\tilde k^2-\Lambda^2} = \hat d_e$, agreeing with exact eigenvalues to $0.53\%\text{--}2.35\%$ in $\tilde\gamma_{\max}$ and $0.74\%$ in $\tilde k_{\max}$ (at $\alpha_\beta=1$) at $\hat d_e = 3\times 10^{-3}$ across $\alpha_\beta \in [0, 1]$.
       - *Small-$\mu$ / ultra-low-$\beta$ KREHM limit ($\alpha_\beta \ll \hat d_e$, where $\mu = \alpha_\beta/\Lambda^2 \ll 1$ at the peak):* retaining the $\mu/4$ term of $\mathcal{I}(\mu) = \frac{\pi}{2}(1 + \frac{1}{4}\mu + \cdots)$ when optimizing Eq. (16) gives $C_\alpha \equiv 1 + \frac{\pi^2\alpha_\beta}{16\hat d_e^2}$, $\tilde\gamma_{\max} = \frac{2}{\pi}\hat d_e[1 - 1.110055\,C_\alpha^{2/3}\hat d_e^{2/3}]$, and $\tilde k_{\max} = 0.860254\,C_\alpha^{-1/6}\hat d_e^{1/3}$. The unmodified $\alpha_\beta = 0$ peak coefficients ($\tilde k_{\max}/\hat d_e^{1/3} = 0.860254$ and growth-correction coefficient $1.110055$, $C_\alpha = 1$) require the stronger ordering $\alpha_\beta \ll \hat d_e^2$ (for $\alpha_\beta = \hat d_e^2$, $\mu \to 0$ yet $C_\alpha = 1 + \pi^2/16 = 1.617$ shifts them to `0.794051` and `1.529177`, respectively). Across $\alpha_\beta \ll \hat d_e$, the leading plateau $\tilde\gamma_{\max} \approx \frac{2}{\pi}\hat d_e$ implies $E_B \propto k_\perp^{-3}$, $k_\parallel \propto k_\perp$.
       - *Finite-$\beta_i$ / EMHD limit ($\alpha_\beta \gg \Lambda^2$, i.e. $\alpha_\beta \gg \hat d_e$ at the Harris peak, cold electrons):* recovers both the exact EMHD small-$\Delta'$ growth rate $\tilde\gamma = \frac{\Gamma(1/4)^4}{8\pi^4}\alpha_\beta^{-1/2}\tilde k\hat d_e^2(\Delta')^2$ (Bulanov, Pegoraro & Sakharov 1992; Attico, Califano & Pegoraro 2000) and the large-$\Delta'$ branch $\tilde\gamma = (\hat d_e / (C_0\alpha_\beta^{1/4}))^{2/3}\tilde k$, and yields $\tilde\gamma_{\max} = 0.634528\,\alpha_\beta^{-1/3}\hat d_e^{4/3}$, $\tilde k_{\max} = 1.048348\,\alpha_\beta^{-1/6}\hat d_e^{2/3}$ (matching numerical eigenvalues at $\hat d_e = 10^{-4}$ to `0.37%` and `0.037%`), implying $E_B \propto k_\perp^{-29/9}$ (`-3.222`).
     - **Hyper-resistive flux unfreezing ($\alpha_\beta = 0$, $\nu_H(-\nabla_\perp^2)^{\alpha_H}$, spatial order $\alpha = 2\alpha_H \in \{2,4,6\}$):** Exact sub-ion Fredholm asymptotics give $p_\gamma = 1/(4\alpha_H)$, $p_k = 1/(8\alpha_H)$, and $E_B \propto k_\perp^{-27/11}$ (`-2.455`), $k_\perp^{-59/23}$ (`-2.565`), $k_\perp^{-13/5}$ (`-2.600`), systematically steeper by `0.021–0.027` than the heuristic Eq. (19) of Zhou, Liu & Loureiro (`arXiv:2208.02441`).

2. **Exact Inner-Layer Validity Boundaries in $(\beta_i, \beta_e)$ and Cold-Electron Critical Aspect Ratios (Section 3):**
   - Because $\delta_{\rm in} < d_e$, neglecting $\delta B_\parallel$ inertia ($\mu = \alpha_\beta/\Lambda^2 \ll 1$) at a given mode requires $\beta_i + \beta_e \ll 2\Lambda^2$ ($\ll 0.435\,\hat d_e^{2/3}$ at the sinusoidal peak); for Harris sheets, keeping the leading plateau $\tilde\gamma_{\max} \approx \frac{2}{\pi}\hat d_e$ holds up to $\alpha_\beta \ll \hat d_e$ ($\beta_i + \beta_e \ll 2\hat d_e$), whereas keeping the unmodified $\alpha_\beta = 0$ peak wavenumber and first growth correction ($C_\alpha = 1$) requires the stricter ordering $\alpha_\beta \ll \frac{16}{\pi^2}\hat d_e^2$ ($\beta_i + \beta_e \ll 3.24\,\hat d_e^2$). At $\beta_i = \beta_e = 1$ ($\alpha_\beta = 0.5$) and $\hat d_e = 0.01$, restoring $\delta B_\parallel$ inertia alone reduces the sinusoidal growth rate at the original asymptotic peak wavenumber $\tilde k = 0.2460$ to **`0.4278`** of the $\alpha_\beta = 0$ value (`0.4442` at numerical $\tilde k = 0.2410$; re-optimized peak shifts to $\tilde k_{\max} = 0.1651$ at `0.5965` of the $\alpha_\beta = 0$ peak).
   - Even with $\delta B_\parallel$ inertia restored, neglecting electron gyroradius effects ($\rho_e \ll \delta_{\rm in}$) requires $\beta_e \ll \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$. Remarkably, in the EMHD regime ($\alpha_\beta \gg \Lambda^2$) we prove the exact identity $\rho_e/\delta_{\rm EMHD} = k_\parallel(\delta_{\rm EMHD})v_{{\rm th}e}/\gamma = \sqrt{\beta_e/(\alpha_\beta^{1/2}\Lambda)}$, so $\beta_e \ll \alpha_\beta^{1/2}\Lambda$ simultaneously guarantees negligible electron FLR and negligible parallel electron thermal streaming.
   - Accordingly, the extended fluid derivation is valid across arbitrary $\beta_i > 0$ **only in the cold-electron regime** $\beta_e \ll \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$. Maximizing linear growth over periodic modes that fit the sheet ($\tilde k_m = 2\pi m/A < 1$, solving $A\,\tilde\gamma_{\rm fit}^{\rm (per)}(A) = 1$ under the assumed aligned-KAW turnover rate $\gamma_{\rm KAW} = A^{-1}v_{A\lambda}\rho_{\rm eff}/\lambda^2$) shows that increasing $\beta_i$ monotonically raises the linear critical sheet aspect ratio $A_{\rm crit}^{\rm (per)}$ (strictly exceeding the unconstrained necessary lower bound $1/\tilde\gamma_{\max}$ whenever $\tilde k_{\max}$ does not match a fitted periodic harmonic; e.g. at $m_i/m_e = 1836$, $\lambda = 0.5\rho_{\rm eff}$: $A_{\rm crit}^{\rm sin}$ rises from `8.12` at $\beta_i = 0.03$ to `9.55` at $\beta_i = 0.1$, `16.71` at $\beta_i = 1$, and `30.38` at $\beta_i = 100$, while $A_{\rm crit}^{\rm Harris}$ rises from `10.40` to `14.69`, `48.93`, and `119.24`). For $\beta_e \gtrsim \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$—which already includes $\beta_i = \beta_e \sim 1$ and high-$\beta$ plasmas with $\tau \sim 1$—electron FLR and kinetic electron effects enter the inner layer, so **no finite-$\beta$ phase diagram at $\tau \sim 1$ up to $\beta_i \sim 100$ is claimed here**.

3. **Illustrative Nonlinear Reduced-Fluid Simulations (Section 4):**
   - **Exp A & Exp B (illustrative 2D KREHM, $\alpha_\beta = 0$, $160^2 \to 384^2$):** Illustrate that within the 2D KREHM fluid PDE, isotropic initial conditions (`A1`) produce forward-dominated transfer ($\Pi_+ = 8.63 \gg \Pi_- = 0.80$, Aluie Gaussian ratio `0.073`) insensitive to $d_e$ vs. $\nu_H$ (`-9%/+5%`), whereas pre-aligned sheets (`A16`, $A_{\rm spec,0} = 19.77$) undergo tearing disruption with strong 2D dual transfer ($\Pi_+ = 1.09, \Pi_- = 1.16$, Aluie ratio `0.96`), sensitivity to $d_e$ (`+59%/+54%` at $2\times d_e$, $t_{\rm dis}: 0.245 \to 0.208$) vs. $\nu_H$ (`-16%`, $t_{\rm dis} \to 0.276$), and anisotropy relaxation ($A_{\rm spec} \to 1.24$).
   - **Exp C (illustrative 2D cold-electron extended PDE, $\alpha_\beta \in \{0.0, 0.5, 1.0\}$, $c_{\rm in} = 1$, fixed $d_e = 0.04$):** Without introducing any assumed $d_{\rm eff}(\beta)$, restoring $\delta B_\parallel$ electron inertia on pre-aligned `A16` monotonically delays sheet disruption ($t_{\rm dis}: 0.235 \to 0.253 \to 0.264$), reduces mid-disruption transfer at $t=0.24$ ($\Pi_+: 1.098 \to 0.986 \to 0.884$; $\Pi_-: 1.049 \to 0.810 \to 0.654$) and peak transfer ($\Pi_+: 1.133 \to 1.104 \to 1.049$; $\Pi_-: 1.255 \to 1.121 \to 1.062$), and slows isotropization ($A_{\rm spec,end}: 1.13 \to 1.38 \to 1.41$, PCA aspect `4.42 -> 5.71 -> 6.28`, converged within `0.70%` across $192^2\text{--}384^2$), in sharp contrast to the isotropic `A1` control ($\Pi_+: 8.69 \to 9.28$).
   - **Exp D (illustrative modest-resolution 3D KREHM, $\alpha_\beta = 0$, $64^2\times 32 \to 96^2\times 48$):** `3D_iso` illustrates forward-dominated transfer ($\Pi_+ = 3.57, \Pi_- = 0.081, F_{\rm inv} = 0.047$) with a developing parallel cascade ($\bar k_z(k_\perp): 1.81 \to 5.20$). In `3D_aligned`, both peak forward flux (`0.096` vs. `3.57`) and peak inverse flux (`0.034` vs. `0.081`) are substantially lower than in `3D_iso`; the higher ratio $F_{\rm inv} = 0.355$ reflects the much smaller forward flux rather than enhanced inverse transfer, so these modest decaying 3D runs do **not** demonstrate tearing-driven dual transfer in 3D.

---

## 1. Extended Two-Field Sub-Ion Governing Equations with $\delta B_\parallel$ Electron Inertia

We consider a weakly collisional electron–ion plasma ($Z=1$) in a strong uniform guide field $\mathbf{B}_0 = B_0\hat{\mathbf{z}}$ with low-frequency anisotropic fluctuations ($k_\parallel \ll k_\perp$, $\omega \ll \Omega_i$, $\delta B/B_0 \ll 1$). Using the gyrokinetic thermal-speed convention $\rho_i \equiv v_{{\rm th}i}/\Omega_i = \sqrt{2T_{0i}/m_i}/\Omega_i = \sqrt{\beta_i}\,d_i$, $\beta_i \equiv 8\pi n_0 T_{0i}/B_0^2$, $\tau \equiv T_{0i}/T_{0e}$, and $\beta_e = \beta_i/\tau$:

1. **Boltzmann ions ($k_\perp\rho_i \gg 1$) and perpendicular pressure balance ($k_\perp\rho_e \ll 1$):**
   In the sub-ion limit $\hat\Gamma_0(b_i) = I_0(b_i)e^{-b_i} \to 0$ ($b_i = \frac{1}{2}k_\perp^2\rho_i^2$), gyrokinetic/fluid ions obey the Boltzmann response $\delta n_i/n_0 = -e\varphi/T_{0i}$, $\delta p_{\perp i} = -n_0 e\varphi$, $\mathbf{u}_i \approx 0$ (Schekochihin et al. 2009 §7.3). For isothermal/cold fluid electrons with $k_\perp\rho_e \ll 1$, $\delta n_e = \delta n_i$, $\delta p_e = T_{0e}\delta n_e = -\tau^{-1}n_0 e\varphi$, and the irrotational part of perpendicular force balance ($\delta p_{\perp i} + \delta p_e + B_0\delta B_\parallel/(4\pi) = 0$) gives
   $$\frac{\delta B_\parallel}{B_0} = \frac{\beta_i}{2}(1 + \tau^{-1})\frac{e\varphi}{T_{0i}}, \qquad \sigma_\beta \equiv 1 + \frac{\beta_i}{2}(1 + \tau^{-1}), \qquad \tilde\Phi \equiv (1+\tau^{-1})\frac{c}{B_0}\varphi = \frac{c}{4\pi e n_0}\delta B_\parallel. \tag{1}$$
   Thus the solenoidal perpendicular electron velocity from Ampère's law $\mathbf{J}_\perp = \frac{c}{4\pi}\nabla_\perp\delta B_\parallel\times\hat{\mathbf{z}} = -e n_0 \mathbf{u}_{e\perp}^{\rm sol}$ is exactly $\mathbf{u}_{e\perp}^{\rm sol} = \hat{\mathbf{z}}\times\nabla_\perp\tilde\Phi$.

2. **Restoring $\delta B_\parallel$ electron inertia (curl of the electron momentum equation):**
   Taking the $z$-component of the curl of the barotropic fluid electron momentum equation $m_e d_e\mathbf{u}_e/dt = -e(\mathbf{E} + \mathbf{u}_e\times\mathbf{B}/c) - \nabla p_e / n_e$, using Faraday's law $\nabla\times\mathbf{E} = -\partial_t\mathbf{B}/c$, electron continuity $\nabla\cdot\mathbf{u}_e = -d_e(\delta n_e/n_0)/dt$, and $-\frac{m_e c}{e}(\nabla\times\mathbf{u}_e)_z = -d_e^2\nabla_\perp^2\delta B_\parallel$ yields the exact canonical-vorticity conservation equation
   $$\frac{\partial}{\partial t}\left[(1 - d_e^2\nabla_\perp^2)\frac{\delta B_\parallel}{B_0} - \frac{\delta n_e}{n_0}\right] + \mathbf{u}_{e\perp}\cdot\nabla_\perp\left(-d_e^2\nabla_\perp^2\frac{\delta B_\parallel}{B_0}\right) = \hat{\mathbf{b}}\cdot\nabla u_{ez}.$$
   Substituting Eq. (1) and $\Psi \equiv -(v_A/B_0)A_z$ ($\mathbf{b}_\perp = \hat{\mathbf{z}}\times\nabla_\perp\Psi$, $\{f,g\} = \partial_x f\partial_y g - \partial_y f\partial_x g$) gives the **extended two-field sub-ion system (compressible finite-$\beta$ EMHD)**:
   $$\frac{1}{\rho_{\rm eff}^2}\left[\frac{\partial}{\partial t}\left(\tilde\Phi - \alpha_\beta d_e^2\nabla_\perp^2\tilde\Phi\right) - \alpha_\beta d_e^2\{\tilde\Phi, \nabla_\perp^2\tilde\Phi\}\right] + \{\Psi, \nabla_\perp^2\Psi\} + v_A\partial_z\nabla_\perp^2\Psi = \mathcal{D}_\Phi, \tag{2}$$
   $$\frac{\partial}{\partial t}\left(\Psi - d_e^2\nabla_\perp^2\Psi\right) + \{\tilde\Phi, \Psi\} - c_{\rm in} d_e^2\{\tilde\Phi, \nabla_\perp^2\Psi\} = v_A\partial_z\tilde\Phi + \mathcal{D}_\Psi, \tag{3}$$
   where the effective KAW scale $\rho_{\rm eff}$ and exact $\delta B_\parallel$-inertia weight $\alpha_\beta$ are
   $$\rho_{\rm eff}(\beta_i, \tau) \equiv \frac{\rho_i}{\sqrt{\beta_i + \frac{2}{1+\tau^{-1}}}} = \frac{d_i}{\sqrt{1 + \frac{2}{\beta_i(1+\tau^{-1})}}}, \qquad \alpha_\beta(\beta_i, \tau) \equiv \frac{\rho_{\rm eff}^2}{d_i^2} = \frac{\beta_i(1+\tau^{-1})}{2 + \beta_i(1+\tau^{-1})} = \frac{\beta_i + \beta_e}{2 + \beta_i + \beta_e} \in [0, 1). \tag{4}$$
   Note the exact identity $\alpha_\beta d_e^2/\rho_{\rm eff}^2 = d_e^2/d_i^2 = m_e/m_i$ (verified symbolically with residual `0` in `part1_tearing_eigenproblem.py`). In Eq. (3), $c_{\rm in} = 1$ in fluid EMHD (exact in the cold-electron limit $\tau \to \infty$ where $T_{0e}\to 0$), while $c_{\rm in} = c_\tau = (1+\tau^{-1})^{-1}$ includes low-$\beta$ electron gyroviscous cancellation (Zocco & Schekochihin 2011; Zhou et al. 2023).

   - **Exact extended linear dispersion relation (symbolic `sympy` verification):**
     $$\omega^2(k_\perp, k_z) = \frac{k_z^2 v_A^2 k_\perp^2 \rho_{\rm eff}^2}{(1 + k_\perp^2 d_e^2)(1 + \alpha_\beta k_\perp^2 d_e^2)}, \tag{5}$$
     which reduces to the exact low-$\beta$ KREHM KAW dispersion $\omega^2 = k_z^2 v_A^2 k_\perp^2\rho_i^2(1+\tau^{-1})/[2(1+k_\perp^2 d_e^2)]$ as $\beta_i \to 0$ ($\alpha_\beta \to 0$) and to the exact incompressible EMHD / whistler dispersion $\omega = k_z v_A k_\perp d_i / (1 + k_\perp^2 d_e^2)$ as $\beta_i + \beta_e \to \infty$ ($\alpha_\beta \to 1, \rho_{\rm eff} \to d_i$).
   - **Exact quadratic nonlinear invariants ($\mathcal{D}_\Phi = \mathcal{D}_\Psi = 0$, in 2D and 3D):**
     1. **Total Free Energy $W_{\rm ext}$** (exact for any $c_{\rm in}$, now including perpendicular electron kinetic energy $\frac{1}{2}\int (d_e^2/d_i^2)|\nabla_\perp\tilde\Phi|^2\,dV$):
        $$W_{\rm ext} = \frac{1}{2}\int\left[\frac{\tilde\Phi^2}{\rho_{\rm eff}^2} + \frac{\alpha_\beta d_e^2}{\rho_{\rm eff}^2}|\nabla_\perp\tilde\Phi|^2 + |\nabla_\perp\Psi|^2 + d_e^2|\nabla_\perp^2\Psi|^2\right]dV, \qquad \frac{dW_{\rm ext}}{dt} = 0. \tag{6}$$
        Linear eigenmodes satisfy exact equipartition $W_{\Phi,\rm tot} \equiv W_\Phi + W_{e\perp} = W_B + W_e$ for all $\alpha_\beta \in [0, 1]$.
     2. **Generalized Magnetic Helicity $H_{\rm ext}$** (exact for any $c_{\rm in}$ when $\alpha_\beta = 0$, and for $c_{\rm in} = 1$ when $\alpha_\beta > 0$):
        $$H_{\rm ext} = \int \left(\tilde\Phi - \alpha_\beta d_e^2\nabla_\perp^2\tilde\Phi\right)\left(\Psi - d_e^2\nabla_\perp^2\Psi\right)dV, \qquad \frac{dH_{\rm ext}}{dt} = 0. \tag{7}$$

3. **Fluid-ion gyrokinetic FLR extension across $\lambda \sim \rho_i$:**
   Retaining exact Maxwellian gyroaveraged Bessel moments $\Gamma_0(b_i) = I_0(b_i)e^{-b_i}$, $I_{01}(b_i) = \Gamma_0(b_i) - \Gamma_1(b_i)$ ($b_i = \frac{1}{2}k_\perp^2\rho_i^2$) alongside perpendicular electron inertia gives
   $$r_B(b_i) = \frac{\frac{\beta_i}{2}\left[(1 - I_{01}) + \frac{1-\Gamma_0}{\tau}\right]}{1 + \frac{\beta_i}{2}(2 + \tau^{-1})I_{01}}, \qquad W_{\rm FLR}^{\rm GK}(k_\perp) = \frac{\frac{1}{2}\rho_i^2(1 + N_e/\tau)}{N_{\rm tot}}, \qquad W_{\rm tot}^{-1}(k_\perp) = \left[W_{\rm FLR}^{\rm GK}(k_\perp)\right]^{-1} + \frac{d_e^2}{d_i^2}k_\perp^2, \tag{8}$$
   where $N_e = (1-\Gamma_0) - I_{01}r_B$ and $N_{\rm tot} = (1-\Gamma_0) + (1-I_{01})r_B$. This matches both the MHD limit $W_{\rm tot}^{-1} \to (1 + m_e/m_i)k_\perp^2$ ($b_i \ll 1$) and the exact sub-ion limit $W_{\rm tot}^{-1} \to \rho_{\rm eff}^{-2}(1 + \alpha_\beta k_\perp^2 d_e^2)$ ($b_i \gg 1$).

---

## 2. Unified KREHM-to-EMHD Sub-Ion Collisionless Tearing Theorems (Part 1)

Linearizing Eqs. (2)–(3) around a 1D current sheet $B_{0y}(x) = -\Psi_0'(x) = v_{A\lambda} f(x/\lambda)$ for perturbations $(\tilde\phi, \psi)e^{\gamma t + i k_y y}$ yields, in normalized sub-ion units ($x \to x/\lambda$, $\tilde k = k_y\lambda$, $\hat d_e = d_e/\lambda$, $\tilde\gamma = \gamma\lambda^2/(v_{A\lambda}\rho_{\rm eff})$, $\phi = i\tilde\phi$, $\mathcal{L} = \partial_x^2 - \tilde k^2$):
$$\tilde\gamma\left(1 - \alpha_\beta \hat d_e^2\mathcal{L}\right)\phi = \tilde k\left[f(x)\mathcal{L}\psi - f''(x)\psi\right], \qquad \tilde\gamma\left(1 - \hat d_e^2\mathcal{L}\right)\psi = \tilde k f_{\rm eff}(x)\phi, \tag{9}$$
where $f_{\rm eff}(x) = f(x) - c_{\rm in}\hat d_e^2 f''(x)$ (the equilibrium-inertia term enters only at $O(\hat d_e^2)$).

### 2.1 Exact Unified Inner-Layer Matching Integral (Parabolic-Cylinder Derivation)

Near the resonant surface $|x| \ll 1$ where $f(x) \approx x$ and $f''(0) = 0$, letting $\Lambda \equiv \tilde\gamma/\tilde k$, Eq. (9) gives $\psi'' = (\psi - (x/\Lambda)\phi)/\hat d_e^2$ and
$$-\alpha_\beta \hat d_e^2 \phi'' + \left(1 + \frac{x^2}{\Lambda^2 \hat d_e^2}\right)\phi = \frac{x}{\Lambda \hat d_e^2}\psi(x).$$
Introducing the dimensionless crossover parameter $\mu \equiv \alpha_\beta/\Lambda^2$ and rescaled inner coordinate $y = x/(\alpha_\beta^{1/4}\Lambda^{1/2}\hat d_e)$ (with $z \equiv \mu^{-1/2} = \Lambda/\alpha_\beta^{1/2}$), setting $\phi(x) = (\Lambda/\delta_{\rm EMHD})\psi(0^+)\,\Phi(y)$ (where $\delta_{\rm EMHD} = \alpha_\beta^{1/4}\Lambda^{1/2}\hat d_e$) yields the canonical inhomogeneous harmonic-oscillator ODE
$$-\Phi''(y) + (y^2 + z)\Phi(y) = y, \qquad \Phi(0) = 0, \qquad \Phi(y) \sim \frac{1}{y} \quad (y \to \infty). \tag{10}$$
Integrating $\psi''$ across the inner layer in the constant-$\psi$ approximation gives $\psi'(0^+)/\psi(0^+) = (\Lambda/\hat d_e)\,\mathcal{I}(\mu)$, where $\mathcal{I}(\mu) = \mu^{1/4}J(z)$ and $J(z) = \int_0^\infty [1 - y\Phi(y)]\,dy$. We evaluate $J(z)$ in exact closed form in four lines:
1. Take the Fourier transform $\hat\Phi(q) = \int_{-\infty}^\infty \Phi(y)e^{-iqy}\,dy = -i F(q)$ ($F$ odd). Since $\mathcal{F}[y] = 2\pi i\,\delta'(q)$ and $\mathcal{F}[y\Phi(y)] = i\hat\Phi'(q) = F'(q)$, Eq. (10) becomes $-F'' + (q^2 + z)F = -2\pi\delta'(q)$, i.e. $-F'' + (q^2 + z)F = 0$ on $q > 0$ with jump $F(0^+) = \pi$ and $F(\infty) = 0$.
2. The unique decaying solution on $q > 0$ is $F(q) = \pi\,D_\nu(\sqrt{2}\,q)/D_\nu(0)$ with $\nu = -(1+z)/2$, where $D_\nu$ is the parabolic cylinder function.
3. Because $\mathcal{F}[1 - y\Phi(y)](q) = 2\pi\delta(q) - F'(q) = -F'_{\rm reg}(q)$ (the $2\pi\delta(q)$ jump in $F'$ cancels $\mathcal{F}[1]$ identically), evaluating at $q \to 0^+$ yields
   $$J(z) = -\frac{1}{2}F'(0^+) = -\frac{\pi}{\sqrt{2}}\frac{D_\nu'(0)}{D_\nu(0)} = \pi\frac{\Gamma\!\left(\frac{3+z}{4}\right)}{\Gamma\!\left(\frac{1+z}{4}\right)}, \qquad \mathcal{I}(\mu) = \pi\mu^{1/4}\frac{\Gamma\!\left(\frac{3+\mu^{-1/2}}{4}\right)}{\Gamma\!\left(\frac{1+\mu^{-1/2}}{4}\right)}, \tag{11}$$
   verified symbolically (`residual = 0`) and against Mehler quadrature to $8.37\times 10^{-13}$.
4. **Asymptotic limits of $\mathcal{I}(\mu)$:**
   - **Ultra-low-$\beta$ KREHM limit ($\mu = \alpha_\beta/\Lambda^2 \ll 1$, inner width $\delta_{\rm KREHM} = \Lambda\hat d_e$):** $\mathcal{I}(\mu) = \frac{\pi}{2}(1 + \frac{1}{4}\mu + \cdots)$, giving $\psi'(0^+)/\psi(0^+) = \frac{\pi\Lambda}{2\hat d_e}$ and small-$\Delta'$ growth rate $\tilde\gamma = \frac{1}{\pi}\tilde k\hat d_e\Delta'$.
   - **Finite-$\beta_i$ / EMHD limit ($\mu = \alpha_\beta/\Lambda^2 \gg 1$, inner width $\delta_{\rm EMHD} = \alpha_\beta^{1/4}\Lambda^{1/2}\hat d_e$):** $\mathcal{I}(\mu) \to C_0\mu^{1/4}$ with $C_0 = \frac{\pi\Gamma(3/4)}{\Gamma(1/4)} = \frac{\Gamma(3/4)^2}{\sqrt{2}} = 1.061824$, recovering the exact EMHD small-$\Delta'$ scaling (Bulanov, Pegoraro & Sakharov 1992; Attico, Califano & Pegoraro 2000; Del Sarto et al. 2016)
     $$\tilde\gamma = \frac{1}{4C_0^2}\alpha_\beta^{-1/2}\tilde k\hat d_e^2(\Delta')^2 = \frac{\Gamma(1/4)^4}{8\pi^4}\alpha_\beta^{-1/2}\tilde k\hat d_e^2(\Delta')^2 = 0.221735\,\alpha_\beta^{-1/2}\tilde k\hat d_e^2(\Delta')^2. \tag{12}$$

### 2.2 Unified Fredholm Solvability Theorems and Implied Turbulence Scalings

In the outer region $|x| \gg \hat d_e$, both $\hat d_e^2\mathcal{L}$ and $\alpha_\beta\hat d_e^2\mathcal{L}$ are negligible, so the outer equation $\psi'' - (f''/f + \tilde k^2)\psi = (\Lambda^2/f^2)\psi$ and its exact adjoint Fredholm solvability identities are **independent of $\alpha_\beta$**. Combining them with $\psi(0^+)/\psi'(0^+) = \hat d_e / [\Lambda\,\mathcal{I}(\alpha_\beta/\Lambda^2)]$ proves two unified dispersion relations valid across all $\alpha_\beta \in [0, 1)$ (note that at the fastest-growing mode, $\Delta'\delta_{\rm in}/2 \sim \Lambda^2 \ll 1$ for KREHM and $\sim C_0\alpha_\beta^{1/2}\Lambda \ll 1$ for EMHD, so constant-$\psi$ matching remains asymptotically exact at $\tilde k_{\max}$ in both regimes!):

- **Theorem 1 (Unified Sub-Ion Sinusoidal Sheet, $f(x)=\sin x$ on $[0,\pi/2]$ with $\psi'(\pi/2)=0$):**
  $$\mathcal{I}\!\left(\frac{\alpha_\beta}{\Lambda^2}\right)\left(\frac{\pi}{2}\Lambda^3 + \frac{\pi}{4}\tilde k^2\Lambda\right) = \hat d_e, \qquad \tilde\gamma = \tilde k\Lambda. \tag{13}$$
  *(For finite $\tilde k \sim O(1)$, replacing $\frac{\pi}{4}\tilde k^2$ by the exact outer factor $\cot(\frac{\pi}{2}\sqrt{1-\tilde k^2})/\sqrt{1-\tilde k^2} = \frac{\pi}{4}\tilde k^2 + O(\tilde k^4)$ extends Eq. (13) uniformly up to $\tilde k \to 1$.)*
  - *KREHM limit ($\alpha_\beta \ll \Lambda^2$):* $\frac{\pi^2}{4}\Lambda^3 + \frac{\pi^2}{8}\tilde k^2\Lambda = \hat d_e$, giving
    $$\tilde\gamma_{\max}^{(\rm sin,KREHM)} = \sqrt{6}\,\pi^{-4/3}\hat d_e^{2/3} = \mathbf{0.532365\,\hat d_e^{2/3}}, \qquad \tilde k_{\max}^{(\rm sin,KREHM)} = \sqrt{6}\,\pi^{-2/3}\hat d_e^{1/3} = \mathbf{1.141938\,\hat d_e^{1/3}}, \tag{14}$$
    implying via constant energy flux $\varepsilon \sim \gamma_{\max}v_{A\lambda}^2$ ($v_{A\lambda}\propto\lambda^{8/9}$) and critical balance $\omega_{\rm KAW}\sim\gamma_{\max}$: $E_B(k_\perp) \propto \mathbf{k_\perp^{-25/9}}$ (`-2.778`), $k_\parallel \propto k_\perp^{7/9}$.
  - *EMHD limit ($\alpha_\beta \gg \Lambda^2$, cold electrons):* $C_0\alpha_\beta^{1/4}\left(\frac{\pi}{2}\Lambda^{5/2} + \frac{\pi}{4}\tilde k^2\Lambda^{1/2}\right) = \hat d_e$, giving
    $$\tilde\gamma_{\max}^{(\rm sin,EMHD)} = \sqrt{\frac{10}{3}}\left(\frac{3}{4\pi C_0}\right)^{4/5}\alpha_\beta^{-1/5}\hat d_e^{4/5} = \mathbf{0.553256\,\alpha_\beta^{-1/5}\hat d_e^{4/5}}, \qquad \tilde k_{\max}^{(\rm sin,EMHD)} = \sqrt{\frac{10}{3}}\left(\frac{3}{4\pi C_0}\right)^{2/5}\alpha_\beta^{-1/10}\hat d_e^{2/5} = \mathbf{1.005039\,\alpha_\beta^{-1/10}\hat d_e^{2/5}}, \tag{15}$$
    implying $\gamma_{\max} \propto v_{A\lambda}\rho_{\rm eff}d_e^{4/5}\lambda^{-14/5} \implies v_{A\lambda}\propto\lambda^{14/15}$, $E_B(k_\perp) \propto \mathbf{k_\perp^{-43/15}}$ (`-2.867`), $k_\parallel \propto k_\perp^{13/15}$.

- **Theorem 2 (Unified Sub-Ion Harris Sheet, $f(x)=\tanh x$ on $[0,\infty)$):**
  Using the exact identity $\tanh^{-2} x = 1 + \sinh^{-2} x$ rewrites the outer Harris equation as $\psi'' + (2\operatorname{sech}^2 x - \kappa^2)\psi = (\Lambda^2/\sinh^2 x)\psi$ with exact far-outer decay rate $\kappa \equiv \sqrt{\tilde k^2 + \Lambda^2}$. The exact homogeneous outer solution $\psi_{\rm hom}(x) = e^{-\kappa x}(\tanh x + \kappa)$ satisfies $\psi_{\rm hom}(0)/\psi_{\rm hom}'(0) = \kappa/(1-\kappa^2)$ (while the remaining $\Lambda^2/\sinh^2 x$ integral enters only at $O(\Lambda^2)$ subleading order), yielding the unified Harris dispersion relation valid for arbitrary ratio $u = \Lambda/\tilde k \in [0, \infty)$:
  $$\mathcal{I}\!\left(\frac{\alpha_\beta}{\Lambda^2}\right)\frac{\Lambda\sqrt{\tilde k^2 + \Lambda^2}}{1 - \tilde k^2 - \Lambda^2} = \hat d_e, \qquad \tilde\gamma = \tilde k\Lambda. \tag{16}$$
  - *Small-$\mu$ / ultra-low-$\beta$ KREHM limit ($\alpha_\beta \ll \hat d_e$, where both $\mu = \alpha_\beta/\Lambda^2 \ll 1$ and $\Lambda/\tilde k \ll 1$ at the peak):* because the leading-order Harris growth rate $\tilde\gamma \approx \frac{2}{\pi}\hat d_e$ is a flat plateau independent of $\tilde k$, peak selection occurs at subleading order where the $\mu/4$ correction in $\mathcal{I}(\mu) = \frac{\pi}{2}(1 + \frac{1}{4}\mu + O(\mu^2))$ contributes $\frac{1}{4}\mu = \frac{\alpha_\beta\tilde k^2}{4\tilde\gamma^2} \approx \frac{\pi^2\alpha_\beta}{16\hat d_e^2}\tilde k^2$ with the **same $\tilde k^2$ dependence** as the outer cutoff $-\tilde k^2$. Expanding Eq. (16) with $\mu/4$ retained gives
    $$\tilde\gamma(\tilde k) = \frac{2}{\pi}\hat d_e\left[1 - C_\alpha\tilde k^2 - \frac{2}{\pi^2}\frac{\hat d_e^2}{\tilde k^4} + \cdots\right], \qquad C_\alpha \equiv 1 + \frac{\pi^2\alpha_\beta}{16\hat d_e^2},$$
    and optimizing over $\tilde k$ yields, throughout $\alpha_\beta \ll \hat d_e$,
    $$\tilde\gamma_{\max}^{(\rm Harris,KREHM)} = \frac{2}{\pi}\hat d_e\left[1 - \frac{3}{(2\pi^2)^{1/3}}C_\alpha^{2/3}\,\hat d_e^{2/3} + \cdots\right] = \frac{2}{\pi}\hat d_e\left[1 - 1.110055\,C_\alpha^{2/3}\,\hat d_e^{2/3} + \cdots\right], \qquad \tilde k_{\max}^{(\rm Harris,KREHM)} = \left(\frac{4}{\pi^2 C_\alpha}\right)^{1/6}\hat d_e^{1/3} = \mathbf{0.860254\,C_\alpha^{-1/6}\,\hat d_e^{1/3}}, \tag{17}$$
    implying via the leading plateau $\frac{2}{\pi}\hat d_e$ that $E_B(k_\perp) \propto \mathbf{k_\perp^{-3}}$, $k_\parallel \propto k_\perp$. Specifically:
    - *Strict $\alpha_\beta = 0$ (or $\alpha_\beta \ll \hat d_e^2$) limit:* $C_\alpha \to 1$, recovering $\tilde\gamma_{\max} = \frac{2}{\pi}\hat d_e[1 - 1.110055\,\hat d_e^{2/3} + \cdots]$ and $\tilde k_{\max} = 0.860254\,\hat d_e^{1/3}$.
    - *Distinguished balance $\alpha_\beta = \hat d_e^2$:* even though $\mu = \alpha_\beta/\Lambda_{\max}^2 \approx 1.556\,\hat d_e^{2/3} \to 0$ as $\hat d_e \to 0$, $C_\alpha = 1 + \pi^2/16 = 1.616850$ modifies both peak coefficients at leading selection order to $\tilde k_{\max} = \mathbf{0.794051\,\hat d_e^{1/3}}$ and first growth-correction coefficient **`1.529177`**.
    - *Intermediate small-$\mu$ sub-regime $\hat d_e^2 \ll \alpha_\beta \ll \hat d_e$ ($C_\alpha \gg 1$):* $\tilde k_{\max} \to 2\pi^{-2/3}\alpha_\beta^{-1/6}\hat d_e^{2/3} = 0.932388\,\alpha_\beta^{-1/6}\hat d_e^{2/3}$ while $\tilde\gamma_{\max} = \frac{2}{\pi}\hat d_e[1 - \frac{3\pi^{2/3}}{8}(\alpha_\beta/\hat d_e)^{2/3} + \cdots]$ retains the leading plateau $\frac{2}{\pi}\hat d_e$ with $\mu \sim (\alpha_\beta/\hat d_e)^{2/3} \ll 1$, bridging smoothly to the EMHD Harris branch at $\alpha_\beta \sim \hat d_e$.
  - *EMHD limit ($\alpha_\beta \gg \Lambda^2$, which at the Harris peak corresponds to $\alpha_\beta \gg \hat d_e$, cold electrons, with $u = \Lambda/\tilde k \sim O(1)$):* $C_0\alpha_\beta^{1/4}\frac{\Lambda^{1/2}\sqrt{\tilde k^2+\Lambda^2}}{1-\tilde k^2-\Lambda^2} = \hat d_e$. On the large-$\Delta'$ branch ($\tilde k \ll \Lambda$), $\Lambda \to (\hat d_e/(C_0\alpha_\beta^{1/4}))^{2/3} \implies \tilde\gamma = (\hat d_e/(C_0\alpha_\beta^{1/4}))^{2/3}\tilde k = 0.9608\,\alpha_\beta^{-1/6}\hat d_e^{2/3}\tilde k$. At the fastest-growing mode, writing $u = \Lambda/\tilde k$ minimizes $u^{-1/4}\sqrt{1+u^2}$ at $u_{\rm opt} = 1/\sqrt{3}$, giving
    $$\tilde\gamma_{\max}^{(\rm Harris,EMHD)} = \frac{\sqrt{3}}{(2C_0)^{4/3}}\alpha_\beta^{-1/3}\hat d_e^{4/3} = \mathbf{0.634528\,\alpha_\beta^{-1/3}\hat d_e^{4/3}}, \qquad \tilde k_{\max}^{(\rm Harris,EMHD)} = \frac{\sqrt{3}}{(2C_0)^{2/3}}\alpha_\beta^{-1/6}\hat d_e^{2/3} = \mathbf{1.048348\,\alpha_\beta^{-1/6}\hat d_e^{2/3}}, \tag{18}$$
    implying $\gamma_{\max} \propto v_{A\lambda}\rho_{\rm eff}d_e^{4/3}\lambda^{-10/3} \implies v_{A\lambda}\propto\lambda^{10/9}$, $E_B(k_\perp) \propto \mathbf{k_\perp^{-29/9}}$ (`-3.222`) (with formal critical-balance scaling $k_\parallel \propto k_\perp^{11/9}$, which would eventually violate $k_\parallel \ll k_\perp$ over a wide range).

### 2.3 Five-Level Convergence, Cross-Method Validation, and Reviewer $\beta_i = \beta_e = 1$ Diagnostic Check

We verify Eq. (9) across both $\alpha_\beta = 0$ and $\alpha_\beta \in (0, 1]$ using two independent solvers:
- **Method A (`solve_subion_cheb`):** 2-field `sinh`-mapped Chebyshev collocation eliminating $\phi$ algebraically via $(I - \alpha_\beta\hat d_e^2\mathcal{L})^{-1}$, with Chebyshev spectral tails $\sim 10^{-14}\text{--}10^{-15}$.
- **Method B (`solve_sin_tridiag_general`):** Exact $O(M)$ orthonormal Fourier-Galerkin tridiagonal Sturm bisection where $(1 + \alpha_\beta\hat d_e^2 k_{\perp,\rm odd}^2)^{-1}$ enters diagonally on odd cosine modes up to $M = 524{,}288$.

| Validation / Convergence Test | Level 1 | Level 3 | Level 4 (Relied) | Level 5 (Beyond) | Relative Error / Diff |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Harris KREHM Cheb $N$** ($\tilde k=0.2, \hat d_e=0.01, \alpha_\beta=0$) | $N=64$: `0.0059446007` | $N=128$: `0.0059445710` | $N=192$: `0.0059445710` | $N=256$: `0.0059445709` | **`3.35e-9`** ($192\to 256$) |
| **Harris EMHD Cheb $N$** ($\tilde k=0.05, \hat d_e=0.01, \alpha_\beta=1$) | $N=64$: `0.0012583760` | $N=128$: `0.0012553050` | $N=192$: `0.0012553050` | $N=256$: `0.0012553050` | **`1.32e-9`** ($192\to 256$) |
| **Sin EMHD Cheb $N$** ($\tilde k=0.15, \hat d_e=0.01, \alpha_\beta=1$) | $N=64$: `0.0118331550` | $N=128$: `0.0118331520` | $N=192$: `0.0118331520` | $N=256$: `0.0118331520` | **`1.30e-10`** ($192\to 256$) |
| **Cross-method Sin KREHM** ($\tilde k=0.2, \hat d_e=0.001, \alpha_\beta=0$) | $M=16\text{k}$: `0.0053288` | $M=131\text{k}$: `0.0038316` | $M=262\text{k}$: `0.00383133` | $M=524\text{k}$: `0.00383133` | **`7.28e-8`** vs Cheb $N=192$ |
| **Cross-method Sin EMHD** ($\tilde k=0.2, \hat d_e=0.001, \alpha_\beta=0.5$) | $M=16\text{k}$: `0.00047135` | $M=131\text{k}$: `0.000237954` | $M=262\text{k}$: `0.000237954` | $M=524\text{k}$: `0.000237954` | **`7.52e-9`** vs Cheb $N=192$ |
| **Cross-method Sin EMHD** ($\tilde k=0.2, \hat d_e=0.001, \alpha_\beta=1.0$) | $M=16\text{k}$: `0.00033403` | $M=131\text{k}$: `0.000168497` | $M=262\text{k}$: `0.000168497` | $M=524\text{k}$: `0.000168497` | **`1.04e-7`** vs Cheb $N=192$ |
| **Small-$\Delta'$ KREHM** (Harris $\tilde k=0.5, \Delta'=3$; exact $1/\pi=0.318310$) | $\hat d_e=0.05$: `0.308177` | $\hat d_e=0.002$: `0.318278` | $\hat d_e=0.0005$: `0.318308` | — | **`6.71e-6`** at $\hat d_e=0.0005$ |
| **Small-$\Delta'$ EMHD** (Harris $\tilde k=0.5, \Delta'=3, \alpha_\beta=1$; exact `0.221735`) | $\hat d_e=0.03$: `0.219686` | $\hat d_e=0.003$: `0.221715` | $\hat d_e=0.001$: `0.221733` | — | **`9.92e-6`** at $\hat d_e=0.001$ |
| **Large-$\Delta'$ EMHD** (Harris $\hat d_e=0.001, \alpha_\beta=1$; exact $(\hat d_e/C_0)^{2/3}=0.009608$) | $\tilde k=0.003$: `0.009136` | $\tilde k=0.001$: `0.009410` | $\tilde k=0.0003$: `0.009441` | — | **`98.3%`** of asymptote |
| **Global 3-decade curves** ($\hat d_e=0.001$, $\tilde k\in[10^{-3},0.8]$, Cheb $N=180$) | KREHM Har Eq. (16): $\le 1.80\%$ | EMHD Har Eq. (16): $\le 1.23\%$ | EMHD Sin exact-outer: `0.00%–3.58%` | — | **Uniform across $\tilde k\in(0,1)$** |

**Direct diagnostic check at $\beta_i = \beta_e = 1$ ($\alpha_\beta = 0.5$) and $\hat d_e = 0.01$:**
Restoring only the $\delta B_\parallel$ electron inertia term ($\alpha_\beta = 0.5$) reduces the sinusoidal growth rate at the $\alpha_\beta=0$ asymptotic peak wavenumber $\tilde k = 0.246023$ from `0.022413` to `0.009588` (ratio **`0.4278`**, i.e. `0.43`), and at the $\alpha_\beta=0$ numerical peak wavenumber $\tilde k = 0.241018$ from `0.022422` to `0.009959` (ratio **`0.4442`**). Re-optimizing over $\tilde k$ shifts the fastest-growing wavenumber down to $\tilde k_{\max} = 0.165134$ with peak $\tilde\gamma_{\max} = 0.013375$ (`0.5965` of the $\alpha_\beta = 0$ peak). Direct extraction of the numerical eigenfunction $|\phi(x)|$ at this re-optimized peak gives an inner-layer peak location $x_{\rm peak}(|\phi|)/d_e = \mathbf{0.3725} < 1$, so at $\beta_e = 1$ ($\rho_e = d_e$) the ratio $\rho_e/x_{\rm peak}(|\phi|) = \mathbf{2.68} > 1$ (and $\beta_e = 1$ violates the cold-electron bound $\beta_e \ll \alpha_\beta^{1/2}\Lambda \approx 0.057$), confirming directly from the eigenfunction that $\beta_i = \beta_e = 1$ lies outside fluid validity.

#### Asymptotic Sweeps in the KREHM ($\alpha_\beta = 0$) and EMHD ($\alpha_\beta = 1$) Limits

| $\hat d_e$ | KREHM Sin $\tilde\gamma_{\max}/\hat d_e^{2/3}$ (`0.532365`) | KREHM Har $\tilde\gamma_{\max}/\hat d_e$ (`0.636620`) | EMHD Sin $\tilde\gamma_{\max}/\hat d_e^{4/5}$ (`0.553256`) | EMHD Sin $\tilde k_{\max}/\hat d_e^{2/5}$ (`1.005039`) | EMHD Har $\tilde\gamma_{\max}/\hat d_e^{4/3}$ (`0.634528`) | EMHD Har $\tilde k_{\max}/\hat d_e^{2/3}$ (`1.048348`) | EMHD rel. eq.-in. shift ($c_{\rm in}=1$, Sin / Har) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.1000` | `0.410146` | `0.453285` | `0.371764` | `0.876007` | `0.423533` | `1.010248` | `+5.0e-3 / +8.2e-3` |
| `0.0300` | `0.454085` | `0.547288` | `0.430775` | `0.947055` | `0.530069` | `1.065823` | `+4.5e-4 / +7.0e-4` |
| `0.0100` | `0.483076` | `0.594468` | `0.471711` | `0.976338` | `0.582767` | `1.062290` | `+5.0e-5 / +7.3e-5` |
| `0.0030` | `0.504283` | `0.618873` | `0.503376` | `0.990807` | `0.611439` | `1.055250` | `+4.5e-6 / +6.3e-6` |
| `0.0010` | `0.516239` | `0.628566` | `0.522202` | `0.996976` | `0.623577` | `1.051701` | `+5.0e-7 / +6.8e-7` |
| `0.0003` | `0.523884` | `0.633181` | `0.534979` | `1.000418` | `0.629683` | `1.049799` | `+4.4e-8 / +6.6e-8` |
| `0.0001` | — | — | `0.541984` | `1.002190` | `0.632192` | `1.048734` | `+4.4e-9 / <1e-7` ($N=180$ floor) |

#### Unified KREHM-to-EMHD Crossover and Direct Eigenfunction Inner-Layer Width $x_{\rm peak}(|\phi|)$ Across $\alpha_\beta \in [0, 1]$

| $\alpha_\beta$ | Sin ($\hat d_e=10^{-3}$): $\mu = \alpha_\beta/\Lambda^2$ | Sin $\tilde\gamma_{\max}$ exact / unified (err) | Sin $\tilde k_{\max}$ exact / unified (err) | Sin $x_{\rm peak}(\lvert\phi\rvert)/d_e$ (KREHM $\Lambda$ / EMHD $1.480\alpha_\beta^{1/4}\Lambda^{1/2}$) | Harris ($\hat d_e=3\times 10^{-3}$): $\tilde\gamma_{\max}$ exact / unified (err) | Harris $\tilde k_{\max}$ exact / unified (err) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.0000` | `0.00` | `5.162e-3 / 5.324e-3` (`3.12%`) | `0.11425 / 0.11419` (`0.05%`) | **`0.0457`** (`0.0452 / —`) | `1.857e-3 / 1.866e-3` (`0.53%`) | `0.13074 / 0.12281` (`6.07%`) |
| `0.0001` | `0.05` | `5.125e-3 / 5.287e-3` (`3.15%`) | `0.11308 / 0.11307` (`0.01%`) | `0.0496` (`0.0453 / 0.0315`) | `1.749e-3 / 1.766e-3` (`1.01%`) | `0.09436 / 0.09051` (`4.09%`) |
| `0.0010` | `0.45` | `4.916e-3 / 5.074e-3` (`3.22%`) | `0.10776 / 0.10787` (`0.10%`) | `0.0664` (`0.0456 / 0.0562`) | `1.477e-3 / 1.502e-3` (`1.68%`) | `0.06810 / 0.06623` (`2.74%`) |
| `0.0100` | `4.75` | `4.233e-3 / 4.371e-3` (`3.25%`) | `0.09503 / 0.09523` (`0.21%`) | `0.1045` (`— / 0.0988`) | `1.003e-3 / 1.025e-3` (`2.16%`) | `0.04736 / 0.04652` (`1.77%`) |
| `0.1000` | `59.2` | `3.134e-3 / 3.233e-3` (`3.16%`) | `0.07847 / 0.07868` (`0.27%`) | `0.1704` (`— / 0.1663`) | `5.461e-4 / 5.579e-4` (`2.16%`) | `0.03230 / 0.03193` (`1.15%`) |
| `0.5000` | `380` | `2.371e-3 / 2.452e-3` (`3.41%`) | `0.06734 / 0.06759` (`0.37%`) | `0.2387` (`— / 0.2336`) | `3.312e-4 / 3.386e-4` (`2.23%`) | `0.02466 / 0.02445` (`0.84%`) |
| `1.0000` | `858` | `2.079e-3 / 2.157e-3` (`3.73%`) | `0.06290 / 0.06318` (`0.44%`) | **`0.2758`** (`— / 0.2691`) | `2.646e-4 / 2.708e-4` (`2.35%`) | `0.02195 / 0.02179` (`0.74%`) |

#### Verification of Eq. (17) ($C_\alpha$ Retention of $\mu/4$) for Harris Sheets at $\alpha_\beta = c\,\hat d_e^2$

Direct Chebyshev eigenvalues ($N = 160\text{--}192$) and numerical solutions of Eq. (16) confirm that even as $\mu = \alpha_\beta/\Lambda_{\max}^2 \to 0$ along $\alpha_\beta = c\,\hat d_e^2$, both the peak wavenumber coefficient $\tilde k_{\max}/\hat d_e^{1/3}$ and the first growth-correction coefficient $c_1 \equiv [1 - \tilde\gamma_{\max}/(\frac{2}{\pi}\hat d_e)]/\hat d_e^{2/3}$ converge to the $C_\alpha$-modified values of Eq. (17) rather than the $\alpha_\beta = 0$ values (`0.86025` and `1.1101`):

| Scaling $\alpha_\beta = c\,\hat d_e^2$ ($C_\alpha$) | $\hat d_e$ | $\mu = \alpha_\beta/\Lambda_{\max}^2$ | $\tilde k_{\max}/\hat d_e^{1/3}$: Cheb / Eq. (16) / **Eq. (17) $C_\alpha$** | $c_1$: Cheb / Eq. (16) / **Eq. (17) $C_\alpha$** |
| :--- | :---: | :---: | :---: | :---: |
| $c = 0$ ($C_\alpha = 1.0000$) | `3e-3` $\to$ `1e-4` | `0.0000` | `0.9065 -> 0.8736` / `0.8515 -> 0.8593` / **`0.8603`** | `1.340 -> 1.170` / `1.095 -> 1.108` / **`1.110`** |
| $c = 1$ ($C_\alpha = 1.6169$) | `3e-3` $\to$ `1e-4` | `0.0383 -> 0.0035` | `0.8325 -> 0.8056` / `0.7873 -> 0.7935` / **`0.7941`** | `1.774 -> 1.599` / `1.483 -> 1.524` / **`1.529`** |
| $c = 4$ ($C_\alpha = 3.4674$) | `3e-3` $\to$ `1e-4` | `0.1257 -> 0.0108` | `0.7391 -> 0.7097` / `0.7042 -> 0.7007` / **`0.6992`** | `2.674 -> 2.612` / `2.311 -> 2.511` / **`2.543`** |

### 2.4 Full Ion-FLR Transition ($\lambda \gg \rho_i \to \lambda \ll \rho_i$) and Hyper-Resistive Comparison

1. **MHD-scale Porcelli limit ($\beta_i = 0$, $\lambda \gg \rho_i \gg d_e$):** Across an $8\times$ sweep $\rho_i/\lambda \in \{0.1, 0.05, 0.025, 0.0125\}$ at $\hat d_e = 0.001$ ($M=131\text{k}$ and $262\text{k}$ matching to 8 digits), $\gamma_{\max}/[(v_{A\lambda}/\lambda)(\rho_i/\lambda)^{5/6}(d_e/\lambda)^{2/3}] = \{0.5269, 0.5165, 0.5068, 0.5004\}$ and $k_{\max}\lambda/[(\rho_i/\lambda)^{1/6}(d_e/\lambda)^{1/3}] = \{1.090, 1.098, 1.104, 1.105\}$, verifying the MHD-scale $\lambda^{-5/2} \implies E_B \propto k_\perp^{-8/3}$ scaling of Loureiro & Boldyrev (2017b).
2. **Cold-electron ($\beta_e = 0$) full ion-FLR transition with $\delta B_\parallel$ electron inertia (Eq. 8, $m_i/m_e = 1836$):** Restoring $(d_e^2/d_i^2)k_\perp^2$ suppresses growth rates across the entire $\lambda/\rho_i \in [0.0625, 4.0]$ transition (even at $\lambda/\rho_i = 4$, because the inner tearing layer is sub-ion!): the suppression ratio $\gamma_{\max}^{\rm ext}/\gamma_{\max}^{\rm no\,\delta B_\parallel}$ is `0.956–0.974` at $\beta_i = 0.05$ ($\alpha_\beta = 0.024$), `0.727–0.835` at $\beta_i = 1.0$ ($\alpha_\beta = 0.333$), and `0.598–0.697` at $\beta_i = 10.0$ ($\alpha_\beta = 0.833$). Padé approximations match exact $\Gamma_0, \Gamma_1$ within `0.06%–2.61%`.
3. **Hyper-resistive flux unfreezing in the KREHM limit ($\alpha_\beta = 0$, $\nu_H(-\nabla_\perp^2)^{\alpha_H}$, spatial order $\alpha = 2\alpha_H \in \{2,4,6\}$):** Combining the outer Fredholm balance with the inner hyper-resistive layer width $\delta \sim (\Lambda\nu_H/\tilde k)^{1/(2\alpha_H)}$ gives exact sub-ion exponents $p_\gamma = 1/(4\alpha_H)$, $p_k = 1/(8\alpha_H)$, and $E_B \propto k_\perp^{-(32\alpha_H-5)/(12\alpha_H-1)}$:

| Derivative Order $\alpha = 2\alpha_H$ | $\nu_H$ range tested | Empirical $p_\gamma$ (Exact $\frac{1}{4\alpha_H}$) | Empirical $p_k$ (Exact $\frac{1}{8\alpha_H}$) | **Exact Fredholm Sub-Ion $E_B(k_\perp)$** | Sub-Ion Heuristic Zhou+2023 Eq. (19) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $\alpha = 2$ ($\nabla_\perp^2$, resistive) | $10^{-2}\text{--}10^{-6}$ | `0.2363` (`0.2500`) | `0.1173` (`0.1250`) | **$k_\perp^{-27/11}$ (`-2.455`)** | $k_\perp^{-17/7}$ (`-2.429`) |
| $\alpha = 4$ ($\nabla_\perp^4$, hyper-res.) | $10^{-4}\text{--}10^{-12}$ | `0.1178` (`0.1250`) | `0.0550` (`0.0625`) | **$k_\perp^{-59/23}$ (`-2.565`)** | $k_\perp^{-33/13}$ (`-2.538`) |
| $\alpha = 6$ ($\nabla_\perp^6$, hyper-res.) | $10^{-6}\text{--}10^{-15}$ | `0.0754` (`0.0833`) | `0.0296` (`0.0417`) | **$k_\perp^{-13/5}$ (`-2.600`)** | $k_\perp^{-49/19}$ (`-2.579`) |
| Electron inertia, KREHM ($\alpha_\beta \ll \Lambda^2$) | $\hat d_e\in[3\times 10^{-4},0.3]$ | $\hat d_e^{2/3}$ | $\hat d_e^{1/3}$ | **$k_\perp^{-25/9}$ (`-2.778`)** | $k_\perp^{-8/3}$ (`-2.667`, SM Eq. S11) |
| Electron inertia, EMHD ($\alpha_\beta \gg \Lambda^2$) | $\hat d_e\in[3\times 10^{-4},0.3]$ | $\hat d_e^{4/5}$ | $\hat d_e^{2/5}$ | **$k_\perp^{-43/15}$ (`-2.867`)** | — |

---

## 3. Validity Boundaries in $(\beta_i, \beta_e)$ and Cold-Electron Critical Aspect Ratios

### 3.1 Exact Inner-Layer Validity Criteria

Because the tearing inner layer width $\delta_{\rm in}$ is **smaller than $d_e$** in both the KREHM ($\delta_{\rm KREHM} = \Lambda d_e$) and EMHD ($\delta_{\rm EMHD} = \alpha_\beta^{1/4}\Lambda^{1/2}d_e$) regimes, the two-field fluid derivation requires strict inner-layer bounds on $\beta_i$ and $\beta_e$:

1. **KREHM model without $\delta B_\parallel$ inertia ($\alpha_\beta = 0$):**
   - Neglecting $\delta B_\parallel$ inertia in $\mathcal{I}(\mu)$ ($\mu = \alpha_\beta/\Lambda^2 \ll 1$) at a given mode requires $\beta_i + \beta_e \ll 2\Lambda^2$. At the **sinusoidal** peak, this gives $\beta_i + \beta_e \ll 0.435\,\hat d_e^{2/3}$ (sufficient for both $\tilde\gamma_{\max}$ and $\tilde k_{\max}$). At the **Harris** peak, $\mu \ll 1$ and the leading plateau $\tilde\gamma_{\max} \approx \frac{2}{\pi}\hat d_e$ hold across $\alpha_\beta \ll \hat d_e$ ($\beta_i + \beta_e \ll 2\hat d_e$) with $\tilde k_{\max}$ shifted by $C_\alpha$ in Eq. (17), whereas keeping the *unmodified* $\alpha_\beta = 0$ Harris peak wavenumber and first growth correction ($C_\alpha = 1$) requires the stricter ordering $\alpha_\beta \ll \frac{16}{\pi^2}\hat d_e^2$ ($\beta_i + \beta_e \ll 3.24\,\hat d_e^2$; at the $\alpha_\beta = 0$ Harris peak wavenumber itself, $2\Lambda_0^2 = 1.095\,\hat d_e^{4/3}$).
   - Neglecting electron FLR ($\rho_e = \sqrt{\beta_e}\,d_e \ll \delta_{\rm KREHM}$) requires $\beta_e \ll \Lambda^2$ ($\ll 0.217\,\hat d_e^{2/3}$ for sinusoidal; $\ll 0.548\,\hat d_e^{4/3}$ at the $\alpha_\beta = 0$ Harris peak, relaxing to $\ll 0.466\,\alpha_\beta^{1/3}\hat d_e^{2/3}$ in the intermediate $\hat d_e^2 \ll \alpha_\beta \ll \hat d_e$ Harris sub-regime).

2. **Extended model with $\delta B_\parallel$ electron inertia (Eqs. 2–3, arbitrary $\alpha_\beta \in [0, 1)$):**
   - The $\beta_i$ restriction is removed completely: $\delta B_\parallel$ electron inertia is exact for all $\beta_i > 0$.
   - Neglecting electron FLR ($\rho_e \ll \delta_{\rm in}$) requires $\beta_e \ll \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$. In the EMHD regime ($\alpha_\beta \gg \Lambda^2$), this becomes $\beta_e \ll \alpha_\beta^{1/2}\Lambda$ ($\ll 0.550\,\alpha_\beta^{2/5}\hat d_e^{2/5}$ for sinusoidal peak; $\ll 0.605\,\alpha_\beta^{1/3}\hat d_e^{2/3}$ for Harris peak).
   - **Simultaneous kinetic parallel-streaming check:** At the edge of the EMHD inner layer $x = \delta_{\rm EMHD}$, using $k_\parallel(\delta_{\rm EMHD}) = \tilde k (v_{A\lambda}/v_A)(\delta_{\rm EMHD}/\lambda^2)$, $v_{{\rm th}e} = \sqrt{\beta_e}(v_A d_i/d_e)$, and $\rho_{\rm eff}/d_i = \sqrt{\alpha_\beta}$, we obtain the exact identity
     $$\frac{\rho_e}{\delta_{\rm EMHD}} = \frac{k_\parallel(\delta_{\rm EMHD})\,v_{{\rm th}e}}{\gamma} = \sqrt{\frac{\beta_e}{\alpha_\beta^{1/2}\Lambda}}. \tag{19}$$
     Thus $\beta_e \ll \alpha_\beta^{1/2}\Lambda$ simultaneously guarantees negligible electron FLR **and** cold-electron kinetic validity ($k_\parallel v_{{\rm th}e} \ll \gamma$ inside the inner layer, eliminating electron Landau damping / parallel pressure gradients).

3. **Outside fluid validity ($\beta_e \gtrsim \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$):**
   Both electron gyroradius effects ($\rho_e \gtrsim \delta_{\rm in}$) and kinetic parallel electron thermal response ($k_\parallel v_{{\rm th}e} \gtrsim \gamma$) enter the inner layer simultaneously. As the table below quantifies, this threshold is $\beta_e \sim 0.01\text{--}0.20$ for sinusoidal sheets and $\beta_e \sim 10^{-4}\text{--}0.12$ for Harris sheets, so **plasmas with $\beta_i \sim \beta_e \sim 1$ and high-$\beta$ plasmas at $\tau \sim 1$ (up to $\beta_i \sim 100$) are outside the domain of fluid tearing theory**. Accordingly, we do not present a $\tau \sim 1$ finite-$\beta$ phase diagram up to $\beta_i \sim 100$; establishing the finite-$\beta_e$ tearing rate and regime boundary requires kinetic-electron theory and remains open.

| $\hat d_e = d_e/\lambda$ | KREHM Sin: $\beta_e \ll \Lambda^2$ / $\beta_{\rm tot} \ll 2\Lambda^2$ | KREHM Harris ($\alpha_\beta=0$): $\beta_e \ll \Lambda_0^2$ / $\beta_{\rm tot} \ll 2\Lambda_0^2$ | Extended EMHD ($\alpha_\beta=1$) Sin: $\beta_e \ll \Lambda$ | Extended EMHD ($\alpha_\beta=1$) Harris: $\beta_e \ll \Lambda$ |
| :---: | :---: | :---: | :---: | :---: |
| `0.100` | `0.047 / 0.094` | `0.0195 / 0.0391` | `0.200` | `0.117` |
| `0.030` | `0.021 / 0.042` | `0.0045 / 0.0091` | `0.127` | `0.055` |
| `0.010` | `0.010 / 0.020` | `0.0011 / 0.0022` | `0.084` | `0.027` |
| `0.003` | `0.0045 / 0.0090` | `0.00023 / 0.00046` | `0.052` | `0.012` |
| `0.001` | `0.0022 / 0.0043` | `0.000054 / 0.00011` | `0.034` | `0.0060` |

*(For KREHM Harris sheets, $\beta_{\rm tot} \ll 2\Lambda_0^2$ is the $\mu \ll 1$ condition evaluated at the $\alpha_\beta = 0$ peak wavenumber $\tilde k_0$; keeping the unmodified $C_\alpha = 1$ Harris peak coefficients in Eq. 17 requires the stricter ordering $\beta_{\rm tot} \ll \frac{32}{\pi^2}\hat d_e^2$, e.g. $3.2\times 10^{-4}$ at $\hat d_e = 0.01$ and $3.2\times 10^{-6}$ at $\hat d_e = 0.001$.)*

### 3.2 Linear Critical Aspect Ratio Maximized Over Modes Fitting the Sheet (Cold-Electron Domain)

For a periodic current sheet of thickness $\lambda$ and perpendicular length $\xi = A\lambda$, only discrete harmonics $\tilde k_m = k_m\lambda = 2\pi m / A$ ($m \in \mathbb{Z}_{\ge 1}$) inside the unstable tearing band $0 < \tilde k_m < 1$ fit the sheet. Maximizing the linear tearing rate over modes that fit the sheet gives
$$\tilde\gamma_{\rm fit}^{\rm (per)}(A;\, \hat d_e, \alpha_\beta) \equiv \max_{\substack{m \in \mathbb{Z}_{\ge 1} \\ 2\pi m / A < 1}} \tilde\gamma\!\left(\frac{2\pi m}{A};\, \hat d_e, \alpha_\beta\right) \qquad (\tilde\gamma_{\rm fit}^{\rm (per)} \equiv 0 \text{ for } A \le 2\pi). \tag{20}$$
Comparing $\gamma_{\rm fit}^{\rm (per)}(A) = \tilde\gamma_{\rm fit}^{\rm (per)}(A)\,(v_{A\lambda}\rho_{\rm eff}/\lambda^2)$ against the order-unity aligned-KAW turnover estimate $\gamma_{\rm KAW}(A) = A^{-1}(v_{A\lambda}\rho_{\rm eff}/\lambda^2)$ gives the linear tearing criterion
$$A\,\tilde\gamma_{\rm fit}^{\rm (per)}(A;\, \hat d_e, \alpha_\beta) \ge 1. \tag{21}$$
Because $\Lambda(\tilde k) = \tilde\gamma(\tilde k)/\tilde k$ is strictly decreasing on $(0, 1)$ (exact via Loewner monotonicity of the Fourier–Galerkin operator for sinusoidal sheets, implicit differentiation of Eqs. 13 and 16, and numerical verification across $(0, 1)$ for all Table 3.2 Harris rows), each harmonic satisfies $A\,\tilde\gamma(2\pi m/A) = 2\pi m\,\Lambda(2\pi m/A)$, which is continuous and strictly increasing in $A$ for all $A > 2\pi m$. Hence $A\,\tilde\gamma_{\rm fit}^{\rm (per)}(A)$ is strictly increasing on $(2\pi, \infty)$ and crosses $1$ at a **unique** critical aspect ratio $A_{\rm crit}^{\rm (per)}(\hat d_e, \alpha_\beta)$: every fitted periodic mode has $\gamma(k_m) < \gamma_{\rm KAW}$ for $A < A_{\rm crit}^{\rm (per)}$, and at least one fitted mode has $\gamma(k_m) > \gamma_{\rm KAW}$ for $A > A_{\rm crit}^{\rm (per)}$.

By contrast, the unconstrained quantity $A_{\rm lb} \equiv 1/\tilde\gamma_{\max}$ is only a **necessary lower bound** ($A_{\rm crit}^{\rm (per)} \ge A_{\rm crit}^{\rm (cont)} \ge 1/\tilde\gamma_{\max}$, where $A_{\rm crit}^{\rm (cont)}$ maximizes over continuous $\tilde k \in [2\pi/A, 1)$ and coincides identically with $A_{\rm crit}^{\rm (per)}$ whenever $2\pi/A_{\rm crit} \ge \tilde k_{\max}$, or equals $1/\tilde\gamma_{\max}$ otherwise). Whenever $1/\tilde\gamma_{\max} < 2\pi/\tilde k_{\max}$, the fastest-growing wavelength does not fit the sheet at $A = 1/\tilde\gamma_{\max}$. For example, at $\beta_i = 0.1$ and $m_i/m_e = 1836$ ($\lambda = 0.5\rho_{\rm eff}$, $\hat d_e = 0.2139$, $\alpha_\beta = 0.0476$), a sinusoidal sheet has unconstrained peak $\tilde\gamma_{\max} = 0.1261$ at $\tilde k_{\max} = 0.4944$ ($1/\tilde\gamma_{\max} = 7.93$, requiring $A \ge 2\pi/\tilde k_{\max} = 12.71$ to fit one peak wavelength); at $A = 8$, the only unstable periodic mode is $m = 1$ ($\tilde k_1 = \pi/4 = 0.7854$), yielding $\tilde\gamma(\pi/4) = 0.06096$ and $A\tilde\gamma(\pi/4) = \mathbf{0.488} < 1$, whereas $A\,\tilde\gamma_{\rm fit}^{\rm (per)}(A) = 1$ is first reached at $A_{\rm crit}^{\rm sin} = \mathbf{9.55}$ ($m_* = 1$, $\tilde k_* = 0.658$).

Evaluating $A_{\rm crit}^{\rm (per)}$ strictly inside the cold-electron fluid validity domain ($\beta_e \ll \max(\Lambda_*^2, \alpha_\beta^{1/2}\Lambda_*)$ at the threshold fitted mode $\tilde k_* = 2\pi m_*/A_{\rm crit}^{\rm (per)}$, where $\Lambda_* = \tilde\gamma(\tilde k_*)/\tilde k_* = 1/(2\pi m_*)$; $\tau \gg 1$, $\alpha_\beta = \beta_i/(2+\beta_i)$, $\rho_{\rm eff}/d_e = \sqrt{(m_i/m_e)\alpha_\beta}$) at the sub-ion entry scale $\lambda = 0.5\rho_{\rm eff}$ confirms that increasing $\beta_i$ **monotonically suppresses** collisionless tearing through both wider scale separation $\rho_{\rm eff}/d_e \to \sqrt{m_i/m_e}$ and the $\delta B_\parallel$-inertia factor, while reduced mass ratios ($m_i/m_e = 25\text{--}100$) shrink $\rho_{\rm eff}/d_e$ and strongly lower $A_{\rm crit}^{\rm (per)}$:

| $m_i/m_e$ | $\beta_i$ | $\alpha_\beta$ | $\rho_{\rm eff}/d_e$ | $A_{\rm crit}^{\rm sin}$ periodic [$m_*$] (unconstr. $1/\tilde\gamma_{\max}$) | $A_{\rm crit}^{\rm sin}$ periodic, no $\delta B_\parallel$ (unconstr.) | $A_{\rm crit}^{\rm Harris}$ periodic [$m_*$] (unconstr. $1/\tilde\gamma_{\max}$) | Cold-$e^-$ limit $\beta_e \ll$ at $\tilde k_*$ (Sin / Harris) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1836` | `0.01` | `0.0050` | `3.02` | — (at $d_e$) | — | — (at $d_e$) | — |
| `1836` | `0.03` | `0.0148` | `5.21` | **`8.12`** [`1`] (`5.75`) | `7.96` (`5.65`) | **`10.40`** [`1`] (`9.61`) | `0.025 / 0.025` |
| `1836` | `0.10` | `0.0476` | `9.35` | **`9.55`** [`1`] (`7.93`) | `9.02` (`7.48`) | **`14.69`** [`1`] (`14.67`) | `0.035 / 0.035` |
| `1836` | `0.30` | `0.1304` | `15.48` | **`12.09`** [`1`] (`11.26`) | `10.63` (`9.81`) | **`27.63`** [`1`] (`25.17`) | `0.057 / 0.057` |
| `1836` | `1.00` | `0.3333` | `24.74` | **`16.71`** [`1`] (`16.63`) | `13.01` (`12.77`) | **`48.93`** [`2`] (`48.19`) | `0.092 / 0.046` |
| `1836` | `3.00` | `0.6000` | `33.19` | **`22.07`** [`1`] (`21.87`) | `15.14` (`15.12`) | **`77.42`** [`2`] (`77.06`) | `0.123 / 0.062` |
| `1836` | `10.0` | `0.8333` | `39.12` | **`26.96`** [`1`] (`25.74`) | `16.64` (`16.64`) | **`104.97`** [`3`] (`101.87`) | `0.145 / 0.048` |
| `1836` | `100` | `0.9804` | `42.43` | **`30.38`** [`1`] (`27.96`) | `17.49` (`17.45`) | **`119.24`** [`3`] (`117.39`) | `0.158 / 0.053` |
| `100` | `1.00` | `0.3333` | `5.77` | **`9.20`** [`1`] (`7.09`) | `8.10` (`5.91`) | **`13.98`** [`1`] (`13.76`) | `0.092 / 0.092` |
| `100` | `10.0` | `0.8333` | `9.13` | **`11.40`** [`1`] (`10.17`) | `8.96` (`7.39`) | **`23.90`** [`1`] (`23.01`) | `0.145 / 0.145` |
| `25` | `1.00` | `0.3333` | `2.89` | — (at $d_e$) | — | — (at $d_e$) | — |
| `25` | `10.0` | `0.8333` | `4.56` | **`9.34`** [`1`] (`7.29`) | `7.81` (`5.35`) | **`15.10`** [`1`] (`15.01`) | `0.145 / 0.145` |

*(Remark on conventions, continuous fitting, small-$\hat d_e$ asymptotics, and $\beta_e \gtrsim 1$:)* The table above evaluates Eq. (9) with $f_{\rm eff} = f$, periodic boundaries, and unit prefactor in $\gamma_{\rm KAW}$, and reports the inner-layer electron-FLR bound $\beta_e \ll \max(\Lambda_*^2, \alpha_\beta^{1/2}\Lambda_*)$ alongside $\tau \gg 1$ (which additionally enforces $\beta_e \ll \beta_i$, i.e. $\beta_e \ll \alpha_\beta$ on the $\mu_* < 1$ side at $\beta_i = 0.03$); non-periodic boundaries, an $O(1)$ turnover prefactor, or $O(\hat d_e^2)$ equilibrium-inertia / ion-FLR corrections at the moderate $\hat d_e \sim 0.2\text{--}0.4$ rows shift the numerical thresholds modestly without changing the monotonic $\beta_i$ trend. Under the continuous constraint $\tilde k \in [2\pi/A, 1)$ (without periodic quantization), $A_{\rm crit}^{\rm (cont)}$ equals $A_{\rm crit}^{\rm (per)}$ in all rows where $2\pi/A_{\rm crit} \ge \tilde k_{\max}$ (sinusoidal $\beta_i \le 1$ at $m_i/m_e = 1836$ and all $m_i/m_e = 100, 25$ sinusoidal rows; Harris $\beta_i \le 0.1$ at $m_i/m_e = 1836$ and $\beta_i = 1$ at $m_i/m_e = 100$, $\beta_i = 10$ at $m_i/m_e = 25$) and equals the unconstrained $1/\tilde\gamma_{\max}$ in the remaining rows (full values in `results/part1_results.json`). Note that in the deep asymptotic limit $\hat d_e \to 0$, $2\pi/\tilde k_{\max} \ll 1/\tilde\gamma_{\max}$ in all four regimes of Theorems 1–2 so $A_{\rm crit}^{\rm (per)}/(1/\tilde\gamma_{\max}) \to 1$, whereas at the moderate $\hat d_e \sim 0.05\text{--}0.44$ values of the physical entry scale $\lambda = 0.5\rho_{\rm eff}$, finite-length mode fitting materially raises $A_{\rm crit}^{\rm (per)}$ above $1/\tilde\gamma_{\max}$. Qualitatively, when $\beta_e \gtrsim 1$ the electron gyroradius $\rho_e = \sqrt{\beta_e}\,d_e$ exceeds $d_e$ while $\rho_{\rm eff} \to d_i$, shrinking the scale separation $d_i/\rho_e = \sqrt{(m_i/m_e)/\beta_e}$; however, because kinetic electron pressure-tensor and FLR physics control reconnection there, neither our fluid $A_{\rm crit}$ values nor a quantitative high-$\beta_e$ phase boundary can be extrapolated into $\beta_e \gtrsim \alpha_\beta^{1/2}\Lambda$.

### 3.3 Summary of Competing Sub-Ion Scaling Descriptions

| Description | Linear / Scaling Criterion | Implied Spectrum $E_B(k_\perp)$ & $k_\parallel(k_\perp)$ | Qualitative Flux & Flux-Unfreezing Signatures |
| :--- | :--- | :--- | :--- |
| **1. Volume-filling CB KAW** (Cho & Lazarian 2004; Schekochihin+2009) | Weak/incoherent fluctuations without sheet concentration ($f_J \sim 1$) | $k_\perp^{-7/3}$ (`-2.33`), $k_\parallel \propto k_\perp^{1/3}$ | Forward cascade; insensitive to $d_e$ vs. $\nu_H$ for $k_\perp d_e \ll 1$ |
| **2. Intermittent 2D-Sheet CB KAW** (Boldyrev & Perez 2012; Zhou+2023) | Sub-critical sheets ($A < A_{\rm crit}^{\rm (per)}$, i.e. $A\tilde\gamma_{\rm fit}^{\rm (per)}(A) < 1$ under $\gamma_{\rm KAW} = A^{-1}v_{A\lambda}\rho_{\rm eff}/\lambda^2$; necessarily satisfied if $A < 1/\tilde\gamma_{\max}$) with filling fraction $f_J \propto \ell/\lambda_{\rm break}$ | $k_\perp^{-8/3}$ (`-2.67`), $k_\parallel \propto k_\perp^{2/3}$ | Forward-dominated; insensitive to $d_e$ vs. $\nu_H$ for $k_\perp d_e \ll 1$ |
| **3. Collisionless Tearing-Mediated Scaling** (Theorems 1–2; Loureiro & Boldyrev 2017b; Boldyrev & Loureiro 2019) | Super-critical sheets ($A > A_{\rm crit}^{\rm (per)}$, i.e. $A\tilde\gamma(\tilde k_m) > 1$ for at least one unstable fitted mode $\tilde k_m = 2\pi m/A < 1$) within cold-electron fluid domain ($\beta_e \ll \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$) | **KREHM:** $-25/9$ (`-2.78`, sin), $-3$ (Harris); **EMHD:** $-43/15$ (`-2.87`, sin), $-29/9$ (`-3.22`, Harris); **$\nu_H$:** $-2.45$ to $-2.60$ | Disruption rate and transfer sensitive to $d_e$ vs. $\nu_H$ and to $\alpha_\beta$; 2D dual transfer during sheet breakup (3D nonlinear transition remains open) |

---

## 4. Illustrative 2D and 3D Nonlinear Reduced-Fluid Simulations (Part 2)

The simulations below are **illustrative** decaying runs of the reduced two-field fluid equations (Eqs. 2–3) using a double-precision (`float64`/`complex128`) 2/3-dealiased pseudospectral IF-RK4 solver ([`part2_nonlinear_turbulence.py`](part2_nonlinear_turbulence.py)). They test the behavior of the reduced PDEs under controlled initial conditions and parameter variations, rather than establishing the full driven 3D kinetic-plasma transition across $\beta$ and driving.

### 4.1 Code Validation Suite (V1–V3, Both KREHM and Extended EMHD)

| Validation Benchmark | Configuration | Reference Value | Nonlinear Solver Result | Relative Error |
| :--- | :--- | :---: | :---: | :---: |
| **V1: 3D Linear Dispersion** (`16^3`, $k=(3,4,2), d_e=0.15$) | KREHM ($\alpha_\beta=0.0, \rho_{\rm eff}=1.0$) | $\omega = 8.00000000$, equip $=1$ | Complex err `5.10e-8`, equip `1.0000000000` | **`5.10e-8`** |
| **V1: 3D Linear Dispersion** | Extended ($\alpha_\beta=0.5, \rho_{\rm eff}=0.7071$) | $\omega = 4.99756037$, equip $=1$ | Complex err `5.10e-8`, equip `1.0000000000` | **`5.10e-8`** |
| **V1: 3D Linear Dispersion** | EMHD ($\alpha_\beta=1.0, \rho_{\rm eff}=1.0$) | $\omega = 6.40000000$, equip $=1$ | Complex err `5.10e-8`, equip `1.0000000000` | **`5.10e-8`** |
| **V2: Inviscid Conservation** (`2D 64^2`, $\nu=0$) | KREHM ($\alpha_\beta=0, c_{\rm in}=0.5$) | $\Delta W=\Delta H=\Pi_{\max}=0$ | $\Delta W/W_0=1.53\times 10^{-12}$, $\Delta H/H_0=1.10\times 10^{-12}$, zsum `1.95e-17` | **`<= 1.5e-12`** |
| **V2: Inviscid Conservation** (`3D 32^2x16`, $\nu=0$) | KREHM ($\alpha_\beta=0, c_{\rm in}=0.5$) | $\Delta W=\Delta H=\Pi_{\max}=0$ | $\Delta W/W_0=1.19\times 10^{-13}$, $\Delta H/H_0=1.00\times 10^{-13}$, zsum `2.36e-17` | **`<= 1.2e-13`** |
| **V2: Inviscid Conservation** (`2D 64^2`, $\nu=0$) | Extended EMHD ($\alpha_\beta=0.5, c_{\rm in}=1.0$) | $\Delta W=\Delta H=\Pi_{\max}=0$ | $\Delta W/W_0=1.36\times 10^{-12}$, $\Delta H/H_0=2.23\times 10^{-12}$, zsum `2.10e-17` | **`<= 2.2e-12`** |
| **V2: Inviscid Conservation** (`3D 32^2x16`, $\nu=0$) | Extended EMHD ($\alpha_\beta=0.5, c_{\rm in}=1.0$) | $\Delta W=\Delta H=\Pi_{\max}=0$ | $\Delta W/W_0=9.49\times 10^{-14}$, $\Delta H/H_0=6.73\times 10^{-14}$, zsum `2.28e-17` | **`<= 9.5e-14`** |
| **V3: 2D Single-Sheet Tearing** (`192x8`, $f=\sin x, k_y=0.5$) | KREHM ($\alpha_\beta=0, d_e=0.15$, no eq.-in.) | $\gamma_{\rm Part1} = 0.110546$ | $\gamma_{\rm NL} = 0.110192$ | **`0.32%`** |
| **V3: 2D Single-Sheet Tearing** | KREHM ($\alpha_\beta=0, d_e=0.15, c_{\rm in}=0.5$) | $\gamma_{\rm Part1} = 0.111167$ | $\gamma_{\rm NL} = 0.110791$ | **`0.34%`** |
| **V3: 2D Single-Sheet Tearing** | Hyper-res. ($\alpha_\beta=0, \nu_H=10^{-3}, \alpha_H=2$) | $\gamma_{\rm Part1} = 0.170341$ | $\gamma_{\rm NL} = 0.170614$ | **`0.16%`** |
| **V3: 2D Single-Sheet Tearing** | Extended ($\alpha_\beta=0.5, d_e=0.15, c_{\rm in}=1.0$) | $\gamma_{\rm Part1} = 0.079430$ | $\gamma_{\rm NL} = 0.079568$ | **`0.17%`** |
| **V3: 2D Single-Sheet Tearing** | EMHD ($\alpha_\beta=1.0, d_e=0.15, c_{\rm in}=1.0$) | $\gamma_{\rm Part1} = 0.068519$ | $\gamma_{\rm NL} = 0.068642$ | **`0.18%`** |

### 4.2 Exp A (Illustrative 2D KREHM, $\alpha_\beta = 0$): Aspect-Ratio Scan and 4-Level Grid Convergence

In the ultra-low-$\beta$ 2D KREHM limit ($\alpha_\beta = 0, \rho_{\rm eff} = 1, d_e = 0.04, k_{\rm sheet} = 6, W_{B,0} = 0.5$, fixed physical $\nu_8 = 20/(160/3)^8$), mode-matched initial conditions across $160^2 \to 192^2 \to 256^2 \to 384^2$ converge within **`0.003%–1.46%`** between $256^2$ and $384^2$:

| Run | Grid | $W_{\rm final}$ | $\Pi_{\rm fwd,max}$ | $\Pi_{\rm inv,max}$ | $F_{\rm inv}$ (peak inv.) | $K_J$ (peak $J$) | $A_{\rm spec,0} \to A_{\rm spec,end}$ | PCA $\langle\xi/\lambda\rangle_{\rm end}$ | $E_B$ slope ($k\in[8,24]$, final) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `A1_N160` (iso) | $160^2$ | `0.8641` | `8.637` | `0.802` | `0.383` | `3.107` | `0.98 -> 0.961` | `3.07` | `-2.60` (`-3.11` peak $J$) |
| `A1_N192` | $192^2$ | `0.8237` | `8.629` | `0.798` | `0.254` | `3.000` | `0.98 -> 0.950` | `3.28` | `-2.80` (`-3.28` peak $J$) |
| `A1_N256` | $256^2$ | `0.8078` | `8.629` | `0.796` | `0.251` | `2.973` | `0.98 -> 0.928` | `3.83` | `-2.87` (`-3.24` peak $J$) |
| **`A1_N384`** | **$384^2$** | **`0.8037`** | **`8.632`** | **`0.796`** | **`0.250`** | **`2.973`** | **`0.98 -> 0.937`** | **`4.24`** | **`-2.88`** (`-3.23` peak $J$) |
| `A3_N256` (short) | $256^2$ | `0.4951` | `1.554` | `1.283` | `0.888` | `3.346` | `1.99 -> 0.937` | `3.65` | `-3.15` |
| `A8_N256` (elong.) | $256^2$ | `0.4680` | `1.367` | `1.826` | `1.483` | `3.941` | `8.24 -> 0.934` | `3.35` | `-2.70` |
| `A16_N160` (aligned) | $160^2$ | `0.5093` | `1.096` | `1.131` | `1.031` | `3.819` | `19.77 -> 1.088` | `4.77` | `-3.00` |
| `A16_N192` | $192^2$ | `0.5029` | `1.094` | `1.137` | `1.039` | `4.123` | `19.77 -> 1.166` | `4.55` | `-2.94` |
| `A16_N256` | $256^2$ | `0.5015` | `1.089` | `1.153` | `1.059` | `4.370` | `19.77 -> 1.232` | `4.56` | `-2.97` |
| **`A16_N384`** | **$384^2$** | **`0.5015`** | **`1.088`** | **`1.158`** | **`1.064`** | **`4.435`** | **`19.77 -> 1.241`** | **`4.67`** | **`-2.97`** |

In these illustrative 2D KREHM runs, isotropic initial conditions (`A1_N384`) produce strongly forward-dominated Aluie Gaussian space-filtered flux ($\Pi_{\rm Gauss}(K=3,4,6,8,16) = [-0.139, +0.055, +0.794, +1.341, +1.894]$, peak inverse/forward ratio `0.073`) alongside rising small-scale current kurtosis ($K_J(K_c=4..48): 2.86 \to 3.93$, $f_J(48) = 0.763$). Pre-aligned sheets (`A8_N256`, `A16_N384`) disrupt into bidirectional 2D transfer switching sign near $K = k_{\rm sheet} = 6$ (`A16_N384`: $\Pi_{\rm Gauss} = [-0.232, -0.211, -0.003, +0.132, +0.242]$, ratio `0.961`; `A8_N256`: ratio `1.195`), sharper small-scale kurtosis (`A16_N384`: $K_J: 2.45 \to 5.10$, $f_J(48) = 0.588$), and global anisotropy collapse ($A_{\rm spec}: 19.77 \to 1.24$, PCA aspect $\to 3.35\text{--}4.67$), illustrating how 2D sheet disruption relaxes toward lower aspect ratios even when magnetic spectral slopes overlap (`-2.70` to `-3.15`).

### 4.3 Exp B (Illustrative 2D KREHM, $\alpha_\beta = 0$): Flux-Unfreezing Sensitivity

Comparing $d_e = 0.04$, $d_e = 0.08$, and $\nu_H\nabla_\perp^4$ ($\nu_H = 1.5\times 10^{-5}$, floor $d_e = 0.018$) at $256^2$ in the 2D KREHM model (note: `A1` starts at equipartition $W_\Phi/W_B = 1$, so the $W_\Phi/W_B \ge 0.15$ disruption-onset time $t_{\rm dis}$ applies specifically to the initially magnetic pre-aligned sheet `A16` where $W_{\Phi,0}/W_{B,0} = 0.01$):

| Case | Physics ($\alpha_\beta = 0$) | $t_{\rm dis}$ ($W_{\Phi,\rm tot}/W_B \ge 0.15$) | $\Pi_{\rm fwd,max}$ (rel. to base) | $\Pi_{\rm inv,max}$ (rel. to base) | $F_{\rm inv}$ | $A_{\rm spec,end}$ | PCA $\langle\xi/\lambda\rangle_{\rm end}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `A1_de004` | Isotropic, $d_e=0.04$ | n/a ($W_{\Phi,0}=W_{B,0}$) | `8.629` (base) | `0.796` (base) | `0.251` | `0.928` | `3.83` |
| `A1_de008` | Isotropic, $d_e=0.08$ | n/a | `7.841` (`-9.1%`) | `1.007` (`+26%`) | `0.285` | `0.940` | `2.54` |
| `A1_nuH` | Isotropic, $\nu_H=1.5\times 10^{-5}$ | n/a | `9.060` (`+5.0%`) | `0.758` (`-4.8%`) | `0.256` | `0.893` | `3.99` |
| `A16_de004` | Pre-aligned, $d_e=0.04$ | `0.2446` (base) | `1.089` (base) | `1.153` (base) | `1.059` | `1.232` | `4.56` |
| `A16_de008` | Pre-aligned, $d_e=0.08$ | `0.2079` (`-15.0%`) | `1.728` (`+58.7%`) | `1.773` (`+53.8%`) | `1.026` | `0.990` | `3.67` |
| `A16_nuH` | Pre-aligned, $\nu_H=1.5\times 10^{-5}$ | `0.2759` (`+12.8%`) | `0.911` (`-16.3%`) | `0.965` (`-16.3%`) | `1.128` | `1.569` | `5.89` |

### 4.4 Exp C (Illustrative 2D Cold-Electron Extended PDE): Self-Consistent $\delta B_\parallel$-Inertia Comparison and Grid Convergence

Rather than feeding an assumed phenomenological $d_{\rm eff}(\beta)$ into an $\alpha_\beta=0$ solver (which cannot independently test finite-$\beta$ behavior), Exp C directly integrates the extended cold-electron PDE (Eqs. 2–3 with $c_{\rm in}=1$, fixed $d_e = 0.04, \rho_{\rm eff} = 1, k_{\rm sheet} = 6$) across $\alpha_\beta \in \{0.0, 0.5, 1.0\}$ (KREHM $\to$ cold-electron $\beta_i = 2$ $\to$ pure EMHD) for both pre-aligned sheets (`A16`, $T_{\rm end} = 0.40$) and the isotropic control (`A1`, $T_{\rm end} = 0.20$), plus a 3-level grid convergence test of `A16_ab10_EMHD` ($192^2 \to 256^2 \to 384^2$):

| Case | Grid | $\alpha_\beta$ | $t_{\rm dis}$ ($W_{\Phi,\rm tot}/W_B \ge 0.15$) | $t=0.24$: $\Pi_+$ / $\Pi_-$ | Peak $\Pi_{\rm fwd,max}$ / $\Pi_{\rm inv,max}$ | $F_{\rm inv}$ | Final $A_{\rm spec}$ / PCA aspect |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `A16_ab00_KREHM` | $256^2$ | `0.0` | `0.2349` | `1.098` / `1.049` | `1.133` / `1.255` | `1.108` | `1.127` / `4.42` |
| `A16_ab05_bi2` | $256^2$ | `0.5` | `0.2525` (`+7.5%`) | `0.986` / `0.810` | `1.104` / `1.121` | `1.015` | `1.385` / `5.71` |
| `A16_ab10_EMHD` | $256^2$ | `1.0` | `0.2639` (`+12.3%`) | `0.884` / `0.654` | `1.049` / `1.062` | `1.063` | `1.409` / `6.28` |
| `A16_ab10_N192` | $192^2$ | `1.0` | `0.2655` | `0.879` / `0.644` | `1.044` / `1.054` | `1.054` | `1.331` / `5.67` |
| `A16_ab10_N384` | $384^2$ | `1.0` | `0.2641` (`0.08%`) | `0.885` / `0.655` | `1.049` / `1.061` | `1.063` | `1.419` / `6.50` |
| `A1_ab00_KREHM` (iso) | $256^2$ | `0.0` | n/a ($W_{\Phi,0}=W_{B,0}$) | — | `8.687` / `0.811` | `0.260` | `0.922` / `3.38` |
| `A1_ab05_bi2` (iso) | $256^2$ | `0.5` | n/a | — | `9.014` / `0.793` | `0.384` | `0.939` / `3.95` |
| `A1_ab10_EMHD` (iso) | $256^2$ | `1.0` | n/a | — | `9.277` / `0.746` | `0.228` | `0.948` / `3.90` |

Consistent with the Part 1 linear eigenvalue suppression (at $\hat d_e = 0.24$, $\tilde\gamma_{\max}$ falls by `21.5%` at $\alpha_\beta=0.5$ and `29.2%` at $\alpha_\beta=1.0$), restoring $\delta B_\parallel$ electron inertia on `A16` monotonically delays disruption onset, suppresses mid-disruption transfer (`-19.5%` forward, `-37.7%` inverse at $t=0.24$) and peak transfer (`-7.4%` forward, `-15.4%` inverse), and leaves sheets more elongated at $T_{\rm end} = 0.40$ (converging within `0.00%–0.70%` between $256^2$ and $384^2$). In contrast, the isotropic control `A1` shows no transfer suppression ($\Pi_+: 8.69 \to 9.28$) and remains forward-dominated across $\alpha_\beta \in [0, 1]$.

### 4.5 Exp D (Illustrative Modest-Resolution 3D KREHM, $\alpha_\beta = 0$): Isotropic vs. Pre-Aligned Initial Conditions

We run two modest-resolution 3D decaying cases in the $\alpha_\beta = 0$ KREHM PDE at box-normalized $\rho_{\rm eff} = 0.7071$ (a dimensionless box scale choice, not $\beta_i = 1$), $d_e = 0.07$, across $64^2\times 32 \to 96^2\times 48$:

| 3D Run | Grid | $A_{\rm spec,0} \to A_{\rm spec,end}$ | Peak $\Pi_{\rm fwd,max}$ | Peak $\Pi_{\rm inv,max}$ | $F_{\rm inv}$ (at peak inv.) | $K_J$ (peak $J$) | $\bar k_z(k_\perp = 2, 4, 6, 8, 12, 16)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3D_iso_64x32` | $64^2\times 32$ | `1.00 -> 1.00` | `3.583` | `0.081` | `0.048` | `2.916` | `2.13, 1.82, 2.49, 2.80, 4.19, 4.92` |
| `3D_iso_96x48` | $96^2\times 48$ | `1.00 -> 1.00` | `3.572` | `0.081` | `0.047` | `2.945` | `2.12, 1.81, 2.49, 2.81, 4.24, 5.20` |
| `3D_aligned_64x32` | $64^2\times 32$ | `13.00 -> 3.59` | `0.103` | `0.036` | `0.346` | `2.680` | `1.52, 0.49, 1.38, 1.47, 1.84, 1.83` |
| `3D_aligned_96x48` | $96^2\times 48$ | `13.00 -> 4.10` | `0.096` | `0.034` | `0.355` | `2.689` | `1.52, 0.49, 1.36, 1.49, 1.87, 1.71` |

In `3D_iso`, balanced KAW wavepackets drive a forward-dominated cascade ($\Pi_+ = 3.57$, $\Pi_- = 0.081$, $F_{\rm inv} = 0.047$) with a developing parallel cascade ($\bar k_z$ rising from `1.81` at $k_\perp=4$ to `5.20` at $k_\perp=16$). In `3D_aligned`, anisotropy decreases (`13.00 -> 4.10`), but **both** peak forward flux (`0.096` vs. `3.57`, $37\times$ smaller) **and** peak inverse flux (`0.034` vs. `0.081`, $2.4\times$ smaller) are substantially lower than in `3D_iso` (and Aluie Gaussian flux is already positive at $K=3$). Thus the larger ratio $F_{\rm inv} = 0.355$ is driven by the much smaller forward flux rather than enhanced inverse transfer, and **these decaying 3D runs do not show tearing-driven dual transfer in 3D**.

---

## 5. Comparison with Prior Literature and Open Questions

### 5.1 Relation to Prior Work

- **EMHD tearing theory — Bulanov, Pegoraro & Sakharov (1992, *Phys. Fluids B* 4, 2499), Attico, Califano & Pegoraro (2000, *Phys. Plasmas* 7, 2381), Del Sarto, Pucci, Tenerani & Velli (2016, *J. Geophys. Res. Space Phys.* 121, 1857):** Established the collisionless EMHD small-$\Delta'$ tearing law $\tilde\gamma \propto \tilde k\hat d_e^2(\Delta')^2$ retaining electron inertia on both flux components. Our Section 2 generalizes this continuously across arbitrary $\alpha_\beta \in [0, 1)$ via the exact parabolic-cylinder matching integral $\mathcal{I}(\alpha_\beta/\Lambda^2)$, connecting low-$\beta$ KREHM ($\hat d_e\Delta'$) to EMHD ($\hat d_e^2(\Delta')^2$) and coupling it to the exact outer matching condition to obtain the closed-form fastest-growing EMHD scaling $\tilde\gamma_{\max}^{\rm sin} = 0.553\,\alpha_\beta^{-1/5}\hat d_e^{4/5}$ and $\tilde\gamma_{\max}^{\rm Harris} = 0.635\,\alpha_\beta^{-1/3}\hat d_e^{4/3}$ (plus the Harris large-$\Delta'$ branch $\tilde\gamma \propto \tilde k\hat d_e^{2/3}$).
- **Tearing-mediated sub-ion turbulence — Loureiro & Boldyrev (2017b, *ApJ* 850, 182), Boldyrev & Loureiro (2019, *Phys. Rev. Research* 1, 012006, `arXiv:1901.10096`), Schekochihin (2022, *J. Plasma Phys.* 88, 905880501, `arXiv:2010.00699` §14.1):** Proposed sub-ion tearing-mediated spectra between $-8/3$ and $-3$. Our exact outer Fredholm + inner matching analysis refines the sub-ion sinusoidal scaling from the heuristic $-8/3$ to $-25/9$ (KREHM) and $-43/15$ (EMHD), and Harris from $-3$ (KREHM) to $-29/9$ (EMHD), while clarifying the $\lambda \gg \rho_i$ Porcelli origin of the MHD-scale $-8/3$ scaling.
- **Zhou, Liu & Loureiro (2023, `arXiv:2208.02441`; companion MNRAS `10.1093/mnras/stad2231`):** Found intermittent KAW turbulence insensitive to flux unfreezing in low-$\beta$ KREHM with isotropic driving; our exact Fredholm hyper-resistive scalings refine their sub-ion Eq. (19) exponents by `0.021–0.027`, and our illustrative 2D KREHM runs (Exp A–B) contrast isotropic vs. pre-aligned initial conditions within the same low-$\beta$ fluid model.
- **Foldes, Cerri, Marino & Camporeale (2024, `arXiv:2408.02505`), Ferreira-Santos, Kowal & Falceta-Gonçalves (2025, `arXiv:2503.12702`), Sharma et al. (2026, `arXiv:2601.18131`):** Respectively report hybrid-Vlasov sub-ion dual transfer, MHD-scale gyrotropic $\beta^{-1/4}$ resistive tearing suppression, and $d_e$-scale current sheets in 3D PIC KAW turbulence at $m_i/m_e = 25\text{--}100$. Our cold-electron table (Section 3.2) notes why reduced $m_i/m_e$ strongly lowers $A_{\rm crit}$, while full kinetic/hybrid 3D dual transfer and $\beta_e \sim 1$ physics lie beyond our fluid model.

### 5.2 Honest Scope and What Remains Open

1. **Finite-$\beta_e$ and kinetic-electron physics ($\beta_e \gtrsim \max(\Lambda^2, \alpha_\beta^{1/2}\Lambda)$):** Whenever $\rho_e \gtrsim \delta_{\rm in}$ (which includes $\beta_i = \beta_e \sim 1$ and $\beta_i \sim 1\text{--}100$ at $\tau \sim 1$), both electron FLR and kinetic parallel electron thermal motion ($k_\parallel v_{{\rm th}e} \gtrsim \gamma$, Eq. 19) enter the inner layer. Determining tearing growth rates, critical aspect ratios, and a quantitative $\beta$ phase diagram at $\beta_e \gtrsim \alpha_\beta^{1/2}\Lambda$ requires kinetic-electron (Vlasov–Maxwell / gyrokinetic) analysis and remains open.
2. **Nonlinear 3D transition and driven steady-state turbulence:** Our Part 2 runs are illustrative decaying fluid simulations (2D up to $384^2$, 3D up to $96^2\times 48$). Establishing the full nonlinear transition between volume-filling KAW, intermittent KAW, and tearing-mediated regimes—including whether and when collisionless tearing drives sustained 3D dual transfer—requires high-resolution driven 3D kinetic simulations at realistic $m_i/m_e$.
3. **Imbalanced driving / helicity barrier:** Balanced initial conditions do not test imbalanced cross-helicity driving and helicity-barrier formation at $k_\perp\rho_i \sim 1$, which remains open.

---

## 6. Exact 1-Command Reproduction

All Part 1 and Part 2 numbers are reproduced directly from the scripts in this folder:
- **Full reproduction** (~15 min on 2 CPU cores: full Part 1 + full V1–V3 validation + Exp A–D including $384^2$ 2D and $96^2\times 48$ 3D):
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py
  ```
- **Fast verification mode** (~11–12 min: full Part 1 + full V1–V3 validation + $192^2/256^2$ 2D and $64^2\times 32$ 3D):
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py --fast
  ```
- **Part 1 eigenproblem & asymptotics only** (~160 s):
  ```bash
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce.py --part1-only
  ```

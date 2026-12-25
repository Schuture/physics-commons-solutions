# PC-014865: Do OTOC-defined many-body Lyapunov exponents enter the weak-localization correction of interacting metals?

## Answer and Verdict

**Verdict: `result` — No.** In a weakly disordered, weakly interacting diffusive metal ($\hbar = e = k_B = 1$, dimensionless inverse conductance $g = 2/(\pi\nu_0 D) \ll 1$, $T \ll \tau_{\mathrm{el}}^{-1}$, short-range density-density interaction $\gamma = \nu_0 U_0/(1+\nu_0 U_0) \in (0,1]$ or dynamically screened Coulomb interaction, neglecting the Cooper/BCS channel), **neither the regularized ($\lambda^{(r)}$) nor the unregularized ($\lambda^{(u)}$) OTOC-defined many-body Lyapunov exponent enters the weak-localization correction $\delta\sigma_{\mathrm{WL}}(\omega, T)$**, either in place of or in addition to the single-particle classical Lyapunov exponent $\lambda_{\mathrm{cl}}$ of Aleiner and Larkin (PRB 54, 14423, 1996).

This negative answer holds at **four independent levels**, closing both the contour loophole and the "same value by coincidence" loophole:

1. **Exact all-orders augmented-Keldysh decoupling:** Because $\sigma_{\alpha\beta}(\omega, T)$ is a retarded two-point correlator on a single world ($u$), unitarity of the unperturbed second world ($U_l^\dagger U_l = \hat{1}$, commuting with $\hat{\rho}^{1/2}$) forces $Z^{(r)}[\mathbf{A}_u, 0; u] = Z^{(u)}[\mathbf{A}_u, 0; u] = Z^{(1\text{-world})}_{\mathrm{Keldysh}}[\mathbf{A}_u; u]$ identically for every disorder realization $u(\mathbf{r})$ and both contour regularizations. All inter-world distribution functions ($\Gamma_\omega, \bar{\Gamma}_\omega, \Gamma^{(B)}_\omega, \bar{\Gamma}^{(B)}_\omega$) and inter-world diffusive modes decouple identically from $\delta\sigma_{\mathrm{WL}}(\omega, T)$.
2. **Non-negativity of the single-world Cooperon action and parametric separation from $\tau_\phi^{-1}$:** Even though $\lambda_{\mathrm{cl}}$ enters *both* the 4-branch OTOC and the 2-branch $\delta\sigma_{\mathrm{WL}}(\omega)$ in the non-interacting finite-size-scatterer model, the interacting single-world Cooperon satisfies $0 \le C_{\mathrm{AAK}}(\mathbf{0}, \mathbf{0}; t) \le C_0(\mathbf{0}, \mathbf{0}; t)$ non-perturbatively in the classical AAK field $\phi_{u,\mathrm{cl}}$ (no growing mode and no Ehrenfest delay $t_E$). Its UV ($\xi \gg T$) real phase-breaking kernel decays exponentially as $e^{-\beta\xi}$ (excluding $\lambda^{(u)}$'s $T$-independent $g\tau_{\mathrm{el}}^{-1}$ rate), and its dephasing scale $\tau_\phi^{-1}$ is parametrically separated from Liao & Galitski's $\lambda^{(r)}_{\mathrm{LG18}}$ in $d=1$ ($T^{2/3}$ vs. $T^{1/2}$) and $d=2$ ($\frac{1}{2}\ln(4/g)$ vs. $\ln 2$), and differs by $\sqrt{2}+1$ in $d=3$ Coulomb (FA). The exact 2D AAK return probability and $\mathrm{Re}[\delta\sigma_{\mathrm{AAK}}(\omega) - \delta\sigma_{\mathrm{AAK}}(0)]$ are smooth with $t_E = 0$, governed solely by the single-world confining logarithmic potential $W(r) = 2\alpha_0 \ln(r/r_0)$ ($\alpha_0 = T/(2\pi\nu_0 D)$).
3. **Interacting extension of Aleiner–Larkin (1996):** In a smooth-disorder conductor ($a^2 > \lambda_F l_{\mathrm{tr}}$, $\lambda_{\mathrm{cl}} > 0$) with dynamic thermal screened Coulomb noise $\phi_{\mathrm{cl}}(\mathbf{r}, t)$, the stochastic trajectory-divergence exponent obeys $\lambda_{\mathrm{dyn}}^{\mathrm{diff}} \sim g\,T^{2/3}\tau_{\mathrm{el}}^{-1/3}$ (and $\lambda_{\mathrm{dyn}}^{\mathrm{ball}} \sim T^2/\varepsilon_F$ in the clean limit), parametrically distinct from both $\lambda^{(r)}_{\mathrm{LG18}} \sim g T$ and $\lambda^{(u)}_{\mathrm{LG18}} \sim g\tau_{\mathrm{el}}^{-1}$, and negligible compared to $\lambda_{\mathrm{cl}}$ at $g \ll 1, T\tau_{\mathrm{el}} \ll 1$. For $\delta$-impurities ($a \ll \lambda_F$), the transverse deflection per $\tau_{\mathrm{el}}$ satisfies $\delta r_\perp/\lambda_F \sim g^{1/2}(T\tau_{\mathrm{el}})\sqrt{\ln(1/T\tau_{\mathrm{el}})} \ll 1$, so no Ehrenfest delay forms. Moreover, evaluating the AAK action inside the AL96 Lyapunov region ($0 < \tau < t_E = \lambda_{\mathrm{cl}}^{-1}\ln(a/\lambda_F)$) resolves the caveat at the end of AL96 Sec. V.A and yields only $\lambda_{\mathrm{cl}}$-controlled terms (negligible for $a \ll \sqrt{D/T}$, and $\frac{\alpha_0}{2\lambda_{\mathrm{cl}}}[\ln(a/\sqrt{D/T})]^2$ for $a \gg \sqrt{D/T}$).
4. **Secondary finding on the one-loop regularized OTOC kernel:** Retaining the exact fermion-energy dependence of $\Sigma_{\mathrm{dia}}(\varepsilon_1)$ in Liao & Galitski (PRB 98, 205124, 2018, `eq:S0ullu`) and Patel et al. (PRX 7, 031047, 2017, Sec. III) — rather than replacing $\Sigma_{\mathrm{dia}}(\varepsilon_1)$ by $\Sigma_{\mathrm{dia}}(0)$ — turns the exact one-loop regularized inter-world operator $-\hat{\Sigma}_{ul}^{(r)}$ into the **positive-semidefinite** symmetric linearized Boltzmann collision operator $\hat{M}_D \succeq 0$, with exact zero mode $g_0(\varepsilon) = \mathrm{sech}(\beta\varepsilon/2)$ and **no** negative (growing) eigenvalue at $\mathcal{O}(g T^{d/2})$ in $d = 1, 2, 3$. The positive $\lambda^{(r)}$ values quoted in LG18 and Patel17 at $\mathcal{O}(g T^{d/2})$ arise from the $\Sigma_{\mathrm{dia}}(\varepsilon_1) \to \Sigma_{\mathrm{dia}}(0)$ replacement. By contrast, the unregularized operator $-\hat{\Sigma}_{ul}^{(u)}$ retains a UV-dominated negative eigenvalue $\approx -\lambda^{(u)}_{\mathrm{LG18}}$ even with exact $\Sigma_{\mathrm{dia}}(\varepsilon_1)$, while the non-diffusive direct rung outside the FNL$\sigma$M (Patel17 Fig. 5a) produces a positive shift $\frac{2}{3}\lambda_L^{(0)} \propto T^2\ln(4\mu\tau_{\mathrm{el}})$ when projected onto $g_0(\varepsilon) = \mathrm{sech}(\beta\varepsilon/2)$.

---

## Scope, Conventions, and Opened Sources

Following Liao & Galitski (PRB 98, 205124, 2018; arXiv:1807.09799, referred to as **LG18**; source `OTOC_Nov14.tex` read directly), we set $\hbar = e = k_B = 1$ and consider spinless fermions with Gaussian white-noise disorder ($\nu_0$ density of states per volume, $\tau_{\mathrm{el}}$ elastic scattering time, $D = v_F^2\tau_{\mathrm{el}}/d$ diffusion constant) and either short-range density-density interaction $U_0$ ($\gamma = \nu_0 U_0/(1+\nu_0 U_0) \in (0,1]$) or dynamically screened Coulomb interaction. LG18 defines:
$$h = \frac{\pi\nu_0}{2}, \qquad \frac{1}{g} = \frac{\pi\nu_0}{2} D \quad \Longrightarrow \quad hg = \frac{1}{D}, \qquad \alpha_0 \equiv \frac{T}{2\pi\nu_0 D} = \frac{gT}{4}.$$
Other opened primary sources:
- **AL96**: I. L. Aleiner and A. I. Larkin, PRB 54, 14423 (1996), arXiv:cond-mat/9603121 (`paper.tex` read directly).
- **Patel17**: A. A. Patel, D. Chowdhury, S. Sachdev, and B. Swingle, PRX 7, 031047 (2017), arXiv:1703.07353 (`ChaosDisorder3.tex` read directly).

All calculations below are reproducible by running:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=.tmp \
python3 submission/PC-014865/verify_pc014865.py
```
which writes all numerical tables to [results_data.json](file://results_data.json).

**Out of scope:** Strong disorder/Anderson-insulating regime ($g \gtrsim 1$), superconductivity/BCS Cooper-channel interactions, non-Fermi liquids / holographic strange metals, many-body localization, and nonlinear/out-of-equilibrium conductivity beyond linear response.

---

## 1. Exact Augmented-Keldysh Unitarity and Contour-Decoupling Theorem

The linear-response AC conductivity tensor is fixed by the retarded current-current correlator $\Pi^R_{\alpha\beta}(\omega)$:
$$\sigma_{\alpha\beta}(\omega, T) = \frac{i}{\omega}\left[\Pi^R_{\alpha\beta}(\omega) - \Pi^R_{\alpha\beta}(0)\right] = \frac{i}{\omega}\left[\Pi^R_{\alpha\beta}(\omega) + \frac{n}{m}\delta_{\alpha\beta}\right].$$
Embed this generating functional into the two-world augmented Keldysh path integral of LG18 (`eq:ZAK`), coupling the vector-potential source $\mathbf{A}_u$ strictly to world $u$ and setting $\mathbf{A}_l = 0$ on world $l$. With $\hat{H}_{\mathrm{int}} = \hat{H}_{\mathrm{int}, u} + \hat{H}_{\mathrm{int}, l}$ (no bare inter-world coupling), the time-evolution operator on world $l$ satisfies $U_l^\dagger U_l = \hat{1}$ for every fixed disorder realization $u(\mathbf{r})$. Therefore, for **both** the unregularized ($u$) and regularized ($r$, $\beta/2$-split) contours:
$$Z^{(r)}[\mathbf{A}_u, 0; u] = \mathrm{Tr}\!\left[\hat{\rho}^{1/2}\, \underbrace{U_l^\dagger U_l}_{=\hat{1}}\, \hat{\rho}^{1/2}\, U_{u,-}^\dagger[\mathbf{A}_{u,-}]\, U_{u,+}[\mathbf{A}_{u,+}]\right] = \mathrm{Tr}\!\left[\hat{\rho}\, U_{u,-}^\dagger[\mathbf{A}_{u,-}]\, U_{u,+}[\mathbf{A}_{u,+}]\right] = Z^{(u)}[\mathbf{A}_u, 0; u] = Z^{(1\text{-world})}_{\mathrm{Keldysh}}[\mathbf{A}_u; u].$$
Since $Z_{\mathrm{Keldysh}}^{(1\text{-world})}[0; u] = 1$ identically for every disorder realization $u(\mathbf{r})$, disorder averaging preserves exact equality to **all orders** in $g$, $\gamma$ (or $V_C$), $\omega$, and $T$.

We verify this mechanism diagrammatically in SymPy (`test1_contour_decoupling` in [verify_pc014865.py](file://verify_pc014865.py)):

1. **Exact rotations:** Applying LG18's Keldysh rotation $\hat{U}_K = (\hat{1}+i\hat{\tau}^2)/\sqrt{2}$ and thermal rotation $\hat{M}_F\hat{M}_\Gamma$ maps the augmented Green's function $\hat{\mathcal{G}}$ (`eq:G2`) to $\hat{\mathcal{G}}' = \begin{pmatrix} G_R & G_K & 0 & G_{\bar\Gamma} \\ 0 & G_A & 0 & 0 \\ 0 & G_\Gamma & G_R & G_K \\ 0 & 0 & 0 & G_A \end{pmatrix}$ and $\hat{\mathcal{G}}_{\mathrm{rot}} = \mathrm{diag}(G_R, G_A, G_R, G_A)$.
2. **Exact Hubbard–Stratonovich (HS) propagator decoupling:** Inverting $[(\hat{\mathcal{G}}_\phi^{(0)})^{-1} - \hat{\Sigma}_\phi]^{-1}$ symbolically for the general $4\times 4$ matrix with arbitrary $\Sigma_\phi^{(R)}, \Sigma_\phi^{(A)}, \Sigma_\phi^{(K)}, \Sigma_\phi^{(\Gamma)}, \Sigma_\phi^{(\bar\Gamma)}$ yields a $(u,u)$ block strictly independent of $\Sigma_\phi^{(\Gamma)}$ and $\Sigma_\phi^{(\bar\Gamma)}$, and zero entries in $(\phi_{u,\alpha}, \phi_{l,q})$ and $(\phi_{l,q}, \phi_{u,\alpha})$ for $\alpha \in \{\mathrm{cl}, q\}$.
3. **Inter-world fermion loops:** In the unrotated contour basis, $\phi_{a,\mathrm{cl}}$ couples to $\tau^3_a$ ($\zeta_s = \pm 1$) and $\phi_{a,q}$ couples to $\hat{1}_a$. Checking all distinct Green's functions $G_1, G_2, G_3, G_4$:
   - Among all 2-point bubbles $\mathrm{Tr}[v_u G_1 v_l G_2]$, **only** $(u_q, l_q)$ is nonzero ($\tilde{G}_2 \tilde{\bar{G}}_1$), which generates $\Sigma_\phi^{(\Gamma)}, \Sigma_\phi^{(\bar\Gamma)}$ and cannot enter the $(u,u)$ block of $\hat{\mathcal{G}}_\phi$.
   - All 3-point loops $(u_\alpha, u_\beta, l_{\mathrm{cl}})$ and all 4-point loops $(u_\alpha, u_\beta, u_\gamma, l_{\mathrm{cl}})$ vanish identically.
   - The three nonzero 3-point loops with one world-$l$ leg — $(u_{\mathrm{cl}}, u_q, l_q) = G_{A1}\tilde{G}_3\tilde{\bar{G}}_2$, $(u_q, u_{\mathrm{cl}}, l_q) = G_{R1}\tilde{G}_3\tilde{\bar{G}}_2$, and $(u_q, u_q, l_q) = G_{K1}\tilde{G}_3\tilde{\bar{G}}_2$ — and the nonzero 3-point loop with two world-$l$ legs $(u_q, l_{\mathrm{cl}}, l_q) = G_{A2}\tilde{G}_3\tilde{\bar{G}}_1$ (whereas $(u_{\mathrm{cl}}, l_{\mathrm{cl}}, l_q) = 0$) all attach solely to $\phi_{l,q}$, which in $\hat{\mathcal{G}}_\phi$ has zero propagator to world $u$ and connects only to $\phi_{l,\mathrm{cl}}$ on world $l$ (only $\phi_{u,\mathrm{cl}}$ couples to $\phi_{l,\mathrm{cl}}$, which cannot feed back to world $u$ without $\phi_{l,q}$ since $Z_l[\phi_{l,\mathrm{cl}}, 0] = 1$).
4. **Inter-world diffuson/Cooperon loops in class AII (`eq:AII_SQ`):** A 1-loop tadpole of $X^{u,l}$ cancels against the $\hat{Q}$-manifold Jacobian (and in real time equals $\theta(0^+)$, independent of any mass shift $\lambda$ for causal propagation). A 2-propagator bubble of $X^{u,l}_{2,3} X^{\dagger l,u}_{7,8}$ and $X^{u,l}_{6,7} X^{\dagger l,u}_{3,4}$ gives
   $$\int_{-\infty}^\infty \frac{d\omega_3}{2\pi}\,\frac{1}{[\gamma_1 - i(\omega_3-\omega_2)][\gamma_2 - i(\omega_3-\omega_4)]} = 0$$
   because both poles $\omega_3 = \omega_2 - i\gamma_1$ and $\omega_3 = \omega_4 - i\gamma_2$ lie in the lower half-plane (verified numerically to $(-3.53 \times 10^{-17} + 1.10 \times 10^{-18} i)$ for $\omega_2=0.3,\omega_4=-0.7,\gamma_1=0.5,\gamma_2=1.2$). The same holds for $Y^{u,l}$.

Thus, $\delta\sigma_{\mathrm{WL}}(\omega, T)$ is governed strictly by the **single-world** Cooperon $\langle Y^{u,u} Y^{\dagger u,u}\rangle$ (plus intra-world diffusons and $\hat{\mathcal{G}}_{\phi, uu}$ at higher orders in $g$).

*(Note on related observables: the Altshuler–Aronov conductivity correction $\delta\sigma_{\mathrm{AA}}(\omega, T)$ and thermal conductivity are likewise 1-world Kubo correlators; universal conductance fluctuations $\langle \sigma[u]\sigma[u]\rangle_{\mathrm{dis}}$ multiply two separate 1-world thermal traces linked only by quenched disorder, never by $G_\phi^{(\Gamma)}$.)*

---

## 2. Single-World Cooperon vs. LG18 OTOC Exponents in $d = 1, 2, 3$

To close the AL96 loophole — where the *same* classical exponent $\lambda_{\mathrm{cl}}$ enters both the 4-branch OTOC and the 2-branch Cooperon — we compare the exact single-world Cooperon (class AII, world $u$ only) against LG18's inter-world exponents $\lambda^{(r)}_{\mathrm{LG18}}$ and $\lambda^{(u)}_{\mathrm{LG18}}$.

### 2.1 Non-perturbative positivity of the single-world Cooperon and absence of $\lambda^{(u)}$

From LG18 `eq:AII_Sc` restricted to world $u$, SymPy confirms $\hat{M}_F(\omega_2)(2\phi_{\mathrm{cl}}\tau^0 + 2\phi_q\tau^1)\hat{M}_F(\omega_1)$ has $(0,0)$ entry $2\phi_{\mathrm{cl}} + 2F_2\phi_q$ and $(1,1)$ entry $2\phi_{\mathrm{cl}} - 2F_1\phi_q$. Under the particle-hole projection $(\hat{1}+\hat{\sigma}^3)/2$, there is **no linear Cooperon–HS coupling**; $\phi_{u,\mathrm{cl}}$ couples quadratically to time-reversed paths $\mathbf{y}(\tau)$ and $\mathbf{y}(t-\tau)$ with opposite sign, generating the single-world phase factor $\exp(iS_{\mathrm{phase}})$, $S_{\mathrm{phase}} = \int_0^t d\tau\,[\phi_{u,\mathrm{cl}}(\mathbf{y}(\tau),\tau) - \phi_{u,\mathrm{cl}}(\mathbf{y}(t-\tau),\tau)]$.

Because the single-world classical HS correlator satisfies
$$\langle \phi_{u,\mathrm{cl}}(\mathbf{q},\xi)\,\phi_{u,\mathrm{cl}}(-\mathbf{q},-\xi)\rangle = -\mathrm{Im}\,G_\phi^R(\mathbf{q},\xi)\,\coth\!\left(\frac{\beta\xi}{2}\right) \ge 0 \qquad \forall\, \mathbf{q}, \xi$$
(exact from passivity $-\mathrm{sgn}(\xi)\,\mathrm{Im}\,G_\phi^R \ge 0$ and the FDT; for Coulomb, $G_\phi^R = \frac{1}{2\nu_0}\frac{Dq^2-i\xi}{Dq^2}$ gives $\frac{T}{\nu_0 Dq^2}$ for $|\xi| < T$, checking the factor of $\frac{1}{2}$ from $\phi_{\mathrm{cl}} = (\phi_++\phi_-)/2$ against the standard spinless AAK result $\tau_\phi^{-1} = \frac{T}{4\pi\nu_0 D}\ln(2\pi\nu_0 D)$), the Gaussian average obeys
$$S_{\mathrm{AAK}}[\mathbf{y}] = \frac{1}{2}\langle S_{\mathrm{phase}}^2 \rangle \ge 0 \quad \Longrightarrow \quad 0 \le C_{\mathrm{AAK}}(\mathbf{0},\mathbf{0}; t) \le C_0(\mathbf{0},\mathbf{0}; t) = \frac{1}{(4\pi D t)^{d/2}} \quad \forall\, t > 0.$$
Thus, no exponentially growing mode ($\lambda > 0$) can occur in the single-world Cooperon to all orders in $\phi_{u,\mathrm{cl}}$.

For large energy transfers $\xi \gg T$, compare the weighting kernels at $\varepsilon = 0$ (`test3f` in [results_data.json](file://results_data.json)):

| $\beta\xi$ | $\tilde{F}^{(r)}(\xi) = 2\mathrm{csch}(\beta\xi/2) - 4\mathrm{csch}(\beta\xi)$ | $\tilde{F}^{(u)}(\xi) = 2\coth(\beta\xi/2) - 4\mathrm{csch}(\beta\xi)$ | $F_{C,\mathrm{inel}}(\xi,\varepsilon=0) = 4\mathrm{csch}(\beta\xi)$ |
|---:|---:|---:|---:|
| 1.0 | 0.43440 | 0.92423 | 3.40367 |
| 2.0 | 0.59895 | 1.52319 | 1.10288 |
| 5.0 | 0.27666 | 1.97323 | 0.05391 |
| 10.0 | 0.02659 | 1.99982 | $3.63\times 10^{-4}$ |
| 20.0 | $1.82\times 10^{-4}$ | 2.00000 | $1.65\times 10^{-8}$ |

Whereas $\tilde{F}^{(u)}(\xi) \to 2$ produces the $T$-independent rate $\lambda^{(u)}_{\mathrm{LG18}}(T\to 0) = \frac{\tau_{\mathrm{el}}^{-1}}{4\pi\nu_0 D}\frac{\gamma^2}{2-\gamma}$ (LG18 `eq:lbun`, `eq:lbCoulomb`), the real inelastic Cooperon kernel decays exponentially as $8e^{-\beta\xi}$; virtual $\xi \gg T$ processes yield only logarithmic renormalizations ($Z, \delta D_{\mathrm{AA}}$), never a $g\tau_{\mathrm{el}}^{-1}$ rate. Moreover, static disorder-induced Friedel oscillations have wavelength $\pi/k_F = \lambda_F/2$, so $a^2 \sim \lambda_F^2 \ll \lambda_F l_{\mathrm{tr}}$, placing them deep in AL96's *quantum diffraction* (QD) regime rather than the chaotic (QC) regime. Hence $\lambda^{(u)}$ is completely excluded.

### 2.2 Exact comparison of $\lambda^{(r)}_{\mathrm{LG18}}$ vs. $\tau_\phi^{-1}$ across $d = 1, 2, 3$

We first verified LG18's exact 2D momentum integrals (`eq:lb0`, `eq:lbreg`, `eq:lbCoulomb`) numerically to relative error $< 10^{-14}$ for $\gamma \in \{0.1, 0.3, 0.5, 0.8, 0.99\}$ and verified $\int_0^\infty [2\mathrm{csch}(x/2)-4\mathrm{csch}(x)]\,dx = 4\ln 2$ (ratio $0.99999999999973$), confirming $\lambda^{(r)}_{\mathrm{LG18}} = \alpha_0 \frac{\gamma^2}{2-\gamma}\ln 2$ in 2D (Coulomb: $\gamma \to 1$). Extending LG18 `eq:lb2` to 1D and 3D:

- **1D Coulomb:** $\lambda^{(r)}_{\mathrm{LG18}} = c_{1}\,\frac{T^{1/2}}{\nu_0 D^{1/2}}$ with $c_1 = \frac{(2\sqrt{2}-4)(1-2^{-1/2})\zeta(1/2)}{\sqrt{2\pi}} = 0.199916$ (numerical check agrees to $< 10^{-7}$). In contrast, the exact 1D AAK action $S_{\mathrm{AAK}}[\mathbf{y}] = \frac{T}{2\nu_0 D}\int_0^t |y(\tau) - y(t-\tau)|\,d\tau$ maps to the Airy operator $-2D\partial_r^2 + \frac{T}{\nu_0 D}|r|$ (Neumann ground-state zero $|a_1'| = 1.018793$), giving $\tau_\phi^{-1} \propto \left(\frac{T}{\nu_0 D^{1/2}}\right)^{2/3} \propto T^{2/3}$. Thus $\lambda^{(r)}_{\mathrm{LG18}}/\tau_\phi^{-1} \propto g_{1D}(T)^{1/3} \ll 1$ with distinct power laws in both $T$ and $g_{1D}(T) = (\nu_0\sqrt{DT})^{-1}$.
- **2D Coulomb:** $\lambda^{(r)}_{\mathrm{LG18}} = \alpha_0 \ln 2 = 0.693147\,\alpha_0$, whereas the exact 2D AAK dephasing rate (Sec. 2.3) is $\tau_\phi^{-1} = \alpha_0\left[\frac{1}{2}\ln(4/g) + \epsilon_0\right]$ ($\epsilon_0 = 0.52641$). Comparison with the self-consistent 1-loop (Fukuyama–Abrahams) equation $\eta = \frac{g}{4}\int_0^{\Lambda}\frac{dy}{\pi\sinh y}\big[\arctan(\Lambda/y) - \arctan(\eta/y)\big]$ ($\Lambda = 1000$, $\eta = (T\tau_\phi)^{-1}$):

| $g = 2/(\pi\nu_0 D)$ | $\tau_{\phi,\mathrm{SC}}^{-1}/\alpha_0$ | $\tau_{\phi,\mathrm{AAK}}^{-1}/\alpha_0$ | $\lambda^{(r)}_{\mathrm{LG18}}/\alpha_0$ | $\tau_{\phi,\mathrm{AAK}}^{-1}/\lambda^{(r)}_{\mathrm{LG18}}$ |
|---:|---:|---:|---:|---:|
| 0.100 | 1.8839 | 2.3708 | 0.6931 | 3.420 |
| 0.030 | 2.3656 | 2.9728 | 0.6931 | 4.289 |
| 0.010 | 2.8240 | 3.5221 | 0.6931 | 5.081 |
| 0.003 | 3.3408 | 4.1241 | 0.6931 | 5.950 |
| 0.001 | 3.8223 | 4.6734 | 0.6931 | 6.742 |

- **2D short-range ($\gamma \in (0,1)$):** Using LG18's dressed HS propagator `eq:Grho2`, the exact 1-loop self-consistent Cooperon rate has the same $\frac{\gamma^2}{2-\gamma}$ prefactor as $\lambda^{(r)}_{\mathrm{LG18}}$, but with the logarithmic factor $\frac{1}{2}\ln(T\tau_\phi)$: changing $\eta$ from $10^{-2}$ to $10^{-4}$ shifts $\tau_\phi^{-1}/\alpha_0$ by $\frac{1}{2}\frac{\gamma^2}{2-\gamma}\ln 100$ (e.g., $\gamma=0.5$: $0.3830$ vs. $0.3838$; $\gamma=0.8$: $1.2260$ vs. $1.2280$; $\gamma=1.0$: $2.2973$ vs. $2.3026$). Thus $\lambda^{(r)}_{\mathrm{LG18}}$ again lacks $\ln(T\tau_\phi)$ at every $\gamma \in (0,1]$.
- **3D Coulomb and short-range:** Extending `eq:lb2` to 3D yields the momentum factor $\frac{1}{2\sqrt{2}\pi\nu_0 D^{3/2}}\frac{\gamma[1-(1-\gamma)^{3/2}]}{2-\gamma}\xi^{1/2}$ (verified to $<10^{-7}$ across $\gamma \in [0.1,1.0]$). For Coulomb ($\gamma=1$), $\lambda^{(r)}_{\mathrm{LG18}} = 0.088829\,\frac{T^{3/2}}{\nu_0 D^{3/2}}$ (matching Patel17's $1.116/(4\pi) = 0.08884$ for $K^2 = 4\pi e^2\nu_0$), whereas the 3D Fukuyama–Abrahams rate $\tau_{\phi,\mathrm{FA}}^{-1} = 0.214451\,\frac{T^{3/2}}{\nu_0 D^{3/2}}$ (matching Patel17's $2.695/(4\pi)$), giving the exact ratio $\tau_{\phi,\mathrm{FA}}^{-1}/\lambda^{(r)}_{\mathrm{LG18}} = \sqrt{2} + 1 = 2.414214$.

### 2.3 Exact 2D AAK return probability and finite-frequency $\delta\sigma_{\mathrm{WL}}(\omega, T)$

Changing variables for $\tau \in [0, t/2]$ to $\mathbf{R}(\tau) = \frac{1}{2}[\mathbf{y}(\tau)+\mathbf{y}(t-\tau)]$ and $\mathbf{r}(\tau) = \mathbf{y}(\tau) - \mathbf{y}(t-\tau)$ (with $\mathbf{r}(0)=\mathbf{r}(t/2)=\mathbf{0}$ and free $\mathbf{R}(t/2)$), the 2D Coulomb AAK path integral reduces to
$$C_{\mathrm{AAK}}(\mathbf{0},\mathbf{0}; t) = \langle \mathbf{0} | e^{-(t/2)\hat{H}_{\mathrm{AAK}}} | \mathbf{0} \rangle, \qquad \hat{H}_{\mathrm{AAK}} = -2D\nabla_{\mathbf{r}}^2 + 2\alpha_0\ln\!\left(\frac{r}{r_0}\right), \quad r_0 = \sqrt{D/T}.$$
Rescaling $\mathbf{r} = L_T\boldsymbol{\rho}$ with $L_T = \sqrt{D/\alpha_0}$ gives $\hat{H}_{\mathrm{AAK}} = 2\alpha_0[-\nabla_{\boldsymbol{\rho}}^2 + \ln\rho + \frac{1}{2}\ln(4/g)]$. Solving the radial $s$-wave eigenproblem $-\nabla_\rho^2\psi_n + \ln\rho\,\psi_n = \epsilon_n\psi_n$ by symmetric finite-volume discretization (`test4_aak_2d_and_1d`) converges cleanly:

| $R_{\max}$ | $N_r$ | $\epsilon_0$ | $\epsilon_1$ | $\epsilon_2$ | $\epsilon_3$ | $w_0 = |\psi_0(0)|^2$ |
|---:|---:|---:|---:|---:|---:|---:|
| 12.0 | 400 | 0.526223 | 1.661146 | 2.182389 | 2.605361 | 0.214290 |
| 16.0 | 600 | 0.526279 | 1.661154 | 2.177133 | 2.518792 | 0.214238 |
| 20.0 | 1000 | 0.526373 | 1.661195 | 2.177139 | 2.515438 | 0.214147 |
| 24.0 | 1400 | 0.526407 | 1.661209 | 2.177150 | 2.515420 | 0.214112 |

At $g = 0.01$ ($\gamma_0 = \tau_\phi^{-1} = 3.5221\,\alpha_0$, vs. $\lambda^{(r)}_{\mathrm{LG18}} = 0.6931\,\alpha_0$), the dimensionless envelope $R_{\mathrm{AAK}}(t) = C_{\mathrm{AAK}}(\mathbf{0},\mathbf{0}; t)/C_0(\mathbf{0},\mathbf{0}; t) = 4\pi\alpha_0 t \sum_n w_n e^{-\gamma_n t}$ (with $\gamma_n = \alpha_0[\epsilon_n + \frac{1}{2}\ln(4/g)]$, $n_{\mathrm{eigs}} = 240$) is smooth with **no Ehrenfest delay** ($R_{\mathrm{AAK}} = 0.9932$ at $\alpha_0 t = 0.02$, $0.9570$ at $0.05$, $0.8836$ at $0.10$, $0.7285$ at $0.20$, $0.4634$ at $0.40$, $0.1649$ at $0.80$, $0.0222$ at $1.50$, $2.10\times 10^{-4}$ at $3.00$).

The UV-finite frequency shift $\Delta_{\mathrm{AAK}}(\omega) \equiv \mathrm{Re}[\delta\sigma_{\mathrm{WL}}(\omega)-\delta\sigma_{\mathrm{WL}}(0)] / \bigl(\frac{e^2}{4\pi^2}\bigr) = 4\pi\sum_n w_n \frac{\omega^2}{\gamma_n(\gamma_n^2+\omega^2)}$ converges cleanly with eigenstate cutoff (`n_eigs = 40, 80, 120, 180, 240` gives $\Delta_{\mathrm{AAK}}(20\alpha_0) = 2.25432, 2.39846, 2.41027, 2.41281, 2.41326$) and compares against the constant-$\tau_\phi$ Gor'kov–Larkin–Khmelnitskii formula $\Delta_{\mathrm{GLK}}(\omega) = \frac{1}{2}\ln(1+\omega^2/\gamma_0^2)$ and a hypothetical AL96 suppression factor $|\Gamma_{\mathrm{AL96}}(\omega)| = \exp(-2\omega^2 t_E/\lambda)$ with $\lambda = \lambda^{(r)}_{\mathrm{LG18}}$ and $t_E = \ln(1/g)/\lambda^{(r)}_{\mathrm{LG18}} = 6.644/\alpha_0$:

| $\omega/\alpha_0$ | $\omega\tau_\phi$ | $\Delta_{\mathrm{AAK}}(\omega)$ | $\Delta_{\mathrm{GLK}}(\omega)$ | $|\Gamma_{\mathrm{AL96}}(\lambda^{(r)}_{\mathrm{LG18}})|$ |
|---:|---:|---:|---:|---:|
| 0.0 | 0.00 | 0.0000 | 0.0000 | $1.00$ |
| 0.5 | 0.14 | 0.0225 | 0.0100 | $8.29\times 10^{-3}$ |
| 1.0 | 0.28 | 0.0862 | 0.0388 | $4.73\times 10^{-9}$ |
| 2.0 | 0.57 | 0.2948 | 0.1397 | $4.99\times 10^{-34}$ |
| 3.5 | 0.99 | 0.6604 | 0.3434 | $1.03\times 10^{-102}$ |
| 6.0 | 1.70 | 1.1615 | 0.6807 | $1.92\times 10^{-300}$ |
| 10.0 | 2.84 | 1.6899 | 1.1020 | $0$ |
| 20.0 | 5.68 | 2.4133 | 1.7519 | $0$ |

The smooth $\mathcal{O}(1)$ ratio $\Delta_{\mathrm{AAK}}/\Delta_{\mathrm{GLK}}$ ($2.26 \to 1.38$) reflects purely the single-world logarithmic confinement of $\mathbf{r}(\tau)$ at length $L_T = \sqrt{D/\alpha_0}$ (which turns $C_{\mathrm{AAK}}(0,0;t)$ from $1/(4\pi Dt)$ into $w_0 L_T^{-2} e^{-\gamma_0 t}$ at $t \gtrsim \alpha_0^{-1}$), with **zero** Ehrenfest delay and **no** Gaussian suppression or oscillation.

---

## 3. Interacting Extension of Aleiner–Larkin (1996)

In AL96 (`paper.tex`, Secs. I–V), the classical Lyapunov exponent $\lambda_{\mathrm{cl}}$ enters $\delta\sigma_{\mathrm{WL}}(\omega)$ through the renormalization factor $\Gamma(\omega) = \exp(2i\omega t_E - 2\omega^2 \lambda_2 t_E/\lambda_{\mathrm{cl}}^2)$, $t_E = \lambda_{\mathrm{cl}}^{-1}\ln(a/\lambda_F)$, arising from the divergence of two nearby classical trajectories in the *same* single-world smooth potential ($a^2 > \lambda_F l_{\mathrm{tr}}$). Does the dynamic thermal Coulomb field $\phi_{u,\mathrm{cl}}(\mathbf{r}, t)$ generate an interaction-induced analog matching $\lambda^{(r)}$ or $\lambda^{(u)}$?

### 3.1 Stochastic trajectory-divergence exponent $\lambda_{\mathrm{dyn}}$

The linearized transverse deviation obeys $\delta\ddot{x} = \eta(t)\delta x$, where $\eta(t) = -\frac{1}{m}\partial_x^2 \phi_{u,\mathrm{cl}}(\mathbf{r}(t), t)$. In the white-noise regime $\langle\eta(t)\eta(0)\rangle = 2D_\eta\delta(t)$ ($\lambda_{\mathrm{dyn}}\tau_c \ll 1$), setting $z = \delta\dot{x}/\delta x$ gives $dz = -z^2 dt + \sqrt{2D_\eta}\,dW$, whose stationary Fokker–Planck equation $z^2 P + D_\eta P' = J$ yields the exact Halperin/Lifshitz–Gredeskul–Pastur exponent:
$$\lambda_{\mathrm{dyn}} = c_{\mathrm{FP}}\,D_\eta^{1/3}, \qquad c_{\mathrm{FP}} = \left(\frac{3}{2}\right)^{1/3}\frac{\sqrt{\pi}}{\Gamma(1/6)} = 0.364506.$$
We verified $c_{\mathrm{FP}}$ both by direct Fokker–Planck quadrature ($0.364506$, agreement $<10^{-8}$) and by vectorized Benettin SDE integration ($M = 200$ independent trajectories, $T = 400$ each, `test5_dynamic_lyapunov_al96`):

| $\Delta t$ | Steps/path | $\lambda_{\mathrm{SDE}} \pm \mathrm{SE}$ | Relative error vs. $c_{\mathrm{FP}}$ |
|---:|---:|---:|---:|
| 0.040 | 10000 | $0.3736 \pm 0.0021$ | $+2.50\%$ |
| 0.020 | 20000 | $0.3686 \pm 0.0021$ | $+1.13\%$ |
| 0.010 | 40000 | $0.3655 \pm 0.0024$ | $+0.28\%$ |
| 0.005 | 80000 | $0.3629 \pm 0.0021$ | $-0.44\%$ |

Evaluating $2D_\eta$ along a diffusive trajectory with $\langle \phi_{\mathrm{cl}}(\mathbf{q},\omega)\phi_{\mathrm{cl}}(-\mathbf{q},-\omega)\rangle = \frac{T}{\nu_0 Dq^2}$ ($q \le l_{\mathrm{el}}^{-1}$, $|\omega| \le T$) and diffusive dynamic structure factor $\frac{2Dq^2}{(Dq^2)^2+\omega^2}$ gives (for $T\tau_{\mathrm{el}} \ll 1$):
$$2D_\eta \simeq \frac{1}{m^2}\int_0^{l_{\mathrm{el}}^{-1}}\frac{q\,dq}{2\pi}\frac{3}{8}q^4\frac{T}{\nu_0 Dq^2}\frac{2}{\pi}\arctan\!\left(\frac{T}{Dq^2}\right) \simeq \frac{3}{16\pi^2}\frac{T^2}{\nu_0 m^2 D^2 l_{\mathrm{el}}^2} = \frac{3}{16\pi}\frac{T^2}{\varepsilon_F^3 \tau_{\mathrm{el}}^4},$$
using 2D spinless identities $\nu_0 = m/(2\pi)$, $D = \frac{1}{2}v_F^2\tau_{\mathrm{el}}$, $l_{\mathrm{el}} = v_F\tau_{\mathrm{el}}$, $m v_F^2 = 2\varepsilon_F$, and $g = 2/(\pi\nu_0 D) = 4/(\varepsilon_F\tau_{\mathrm{el}})$. Thus:
$$\lambda_{\mathrm{dyn}}^{\mathrm{diff}} \sim \left(\frac{T^2}{\varepsilon_F^3\tau_{\mathrm{el}}^4}\right)^{1/3} \sim g\,T^{2/3}\tau_{\mathrm{el}}^{-1/3}, \qquad \lambda_{\mathrm{dyn}}^{\mathrm{diff}}\tau_c \sim g(T\tau_{\mathrm{el}})^{2/3} \ll 1,$$
with diffusive correlation time $\tau_c = (Dl_{\mathrm{el}}^{-2})^{-1} \sim \tau_{\mathrm{el}}$, confirming self-consistency of the white-noise limit (in the ballistic limit $q_{\max} = T/v_F$, folding in the ballistic crossing time $\tau_c(q) \sim (v_F q)^{-1}$ gives $D_\eta^{\mathrm{ball}} \sim \frac{T^6}{\varepsilon_F^3}$ and $\lambda_{\mathrm{dyn}}^{\mathrm{ball}} \sim T^2/\varepsilon_F$). Neither matches $\lambda^{(r)}_{\mathrm{LG18}} \sim gT$ nor $\lambda^{(u)}_{\mathrm{LG18}} \sim g\tau_{\mathrm{el}}^{-1}$.
- For **point-like impurities** ($a \ll \lambda_F$), the RMS transverse displacement accumulated over one elastic mean free time is $\delta r_\perp/\lambda_F \sim \sqrt{g}\,(T\tau_{\mathrm{el}})\sqrt{\ln(1/T\tau_{\mathrm{el}})} \ll 1$, while each $\delta$-impurity already diffracts the wavepacket by $\mathcal{O}(\pi)$ radians — no Ehrenfest delay develops.
- For **smooth disorder** ($a^2 > \lambda_F l_{\mathrm{tr}}$), restricting $q \le a^{-1}$ further suppresses $\lambda_{\mathrm{dyn}}^{\mathrm{diff}}$ by $(l_{\mathrm{el}}/a)^{2/3}$, leaving it parametrically negligible compared to $\lambda_{\mathrm{cl}}$.

### 3.2 AAK dephasing inside the AL96 Lyapunov region

AL96 Sec. V.A (`paper.tex`, lines 1970–1984) explicitly leaves open how small-energy-transfer AAK dephasing affects the Lyapunov region $0 < \tau < t_E = \lambda_{\mathrm{cl}}^{-1}\ln(a/\lambda_F)$, where the paired trajectories separate as $\rho(\tau) \simeq \lambda_F e^{\lambda_{\mathrm{cl}}\tau} < a$. For 2D diffusive Coulomb modes ($\rho > r_0 = \sqrt{D/T}$):
- If $a \ll \sqrt{D/T}$, the phase-difference variance inside $[0, t_E]$ is suppressed by $\rho^2/r_0^2 \ll 1$, giving $S_{\mathrm{AAK}}^{\mathrm{Lyap}} \sim \frac{\alpha_0}{\lambda_{\mathrm{cl}}}\frac{a^2 T}{D} \ll 1$; thus diffusive AAK dephasing acts essentially only outside the Lyapunov region ($t > t_E$), confirming AL96's qualitative caveat.
- If $a \gg \sqrt{D/T}$, integrating from $t_1 = \lambda_{\mathrm{cl}}^{-1}\ln(r_0/\lambda_F)$ to $t_E = \lambda_{\mathrm{cl}}^{-1}\ln(a/\lambda_F)$ yields
  $$S_{\mathrm{AAK}}^{\mathrm{Lyap}} = \int_{t_1}^{t_E} d\tau\,\alpha_0\ln\!\left(\frac{\lambda_F e^{\lambda_{\mathrm{cl}}\tau}}{r_0}\right) = \frac{\alpha_0}{2\lambda_{\mathrm{cl}}}\left[\ln\!\left(\frac{a}{\sqrt{D/T}}\right)\right]^2$$
  (verified numerically to $< 10^{-10}$ in `test5`). This gives a non-exponential $T$-dependent damping controlled by $\lambda_{\mathrm{cl}}$ and $\alpha_0 = T/(2\pi\nu_0 D)$, not by $\lambda^{(r)}$ or $\lambda^{(u)}$.

---

## 4. Exact One-Loop Regularized OTOC Operator $\hat{M}_r = \hat{M}_D \succeq 0$

In verifying LG18's `eq:S0ullu` (and Patel17's `eq:lambda`), we identified an important mathematical subtlety independent of the main contour theorem.

Combining lines 1–4 (diagonal in fermion energy $\varepsilon_1$) and lines 5–6 (off-diagonal, energy transfer $\xi = \varepsilon_1 - \varepsilon_2$) of LG18 `eq:S0ullu` — confirmed directly by SymPy Wick contraction (`test3_energy_operators`) — yields for the regularized contour ($\Gamma^{(B)}_\xi = \bar{\Gamma}^{(B)}_\xi = \mathrm{csch}(\beta\xi/2)$):
$$\bigl(-\hat{\Sigma}_{ul}^{(r)} f\bigr)(\varepsilon_1) = \int_{-\infty}^\infty d\varepsilon_2\, K(\varepsilon_1-\varepsilon_2)\left[\frac{2\coth(\beta|\xi|/2) + \tanh(\beta(\varepsilon_1-|\xi|)/2) - \tanh(\beta(\varepsilon_1+|\xi|)/2)}{2}\,f(\varepsilon_1) - \frac{f(\varepsilon_2)}{\sinh(\beta|\xi|/2)}\right],$$
where $K(\xi) \ge 0$ is even in $\xi$ (for 2D Coulomb, $K(\xi) = \frac{\alpha_0}{4}\cdot\frac{2}{\pi}[\arctan(\Lambda_D/|\xi|)-\arctan(\eta_{\mathrm{IR}}/|\xi|)]$). Using the exact hyperbolic identity (verified symbolically in SymPy to 0):
$$2\coth\frac{y}{2} + \tanh\frac{x_1-y}{2} - \tanh\frac{x_1+y}{2} = \frac{\cosh(x_1/2)}{\sinh(y/2)}\left[\frac{1}{\cosh((x_1-y)/2)} + \frac{1}{\cosh((x_1+y)/2)}\right],$$
the unapproximated operator $-\hat{\Sigma}_{ul}^{(r)}$ is **identical** to the symmetric linearized Boltzmann collision operator $\hat{M}_D$:
$$\langle g | \hat{M}_D | g \rangle = \frac{1}{2}\int dx_1\,dx_2\,\frac{K(x_1-x_2)}{\sinh(|x_1-x_2|/2)\cosh(x_1/2)\cosh(x_2/2)}\Bigl[\cosh(x_1/2)g(x_1) - \cosh(x_2/2)g(x_2)\Bigr]^2 \ge 0.$$
It is positive semidefinite for **all** $d = 1, 2, 3$ and **all** $\gamma \in (0, 1]$, with exact unique zero mode $g_0(x) = \mathrm{sech}(x/2)$ ($\lambda = 0$). Both LG18 (`eq:fG`: *"we further approximate $\Sigma_{\mathrm{dia}}(\varepsilon)$ in the denominator with its value at $\varepsilon=0$"*) and Patel17 (analytically continuing $\varepsilon_n \to 0$ on line 259 and replacing $\Sigma_L^R(k_0)$ with $\Sigma_L^R(0,0)$ on line 261) obtained a positive $\mathcal{O}(gT^{d/2})$ exponent solely from dropping the $\varepsilon_1$-dependence of $\Sigma_{\mathrm{dia}}(\varepsilon_1)$.

Grid-convergence check in 2D (`eta_ir = 1e-3`, `lam_uv = 100.0`, units of $\alpha_0$):

| $N$ | $x_{\max}$ | $\min\mathrm{eig}(\hat{M}_D)$ | $\min\mathrm{eig}(\hat{M}_r)$ | $\min\mathrm{eig}(\hat{M}_r^{(0)})$ [LG18] | $\min\mathrm{eig}(\hat{M}_u)$ [unreg] | $\|\hat{M}_r g_0\|_{\infty,\mathrm{int}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 101 | 10.0 | $-5.3\times 10^{-15}$ | $-1.26\times 10^{-2}$ | $-0.5790$ | $-3.021$ | $0.0204$ |
| 201 | 14.0 | $+5.3\times 10^{-15}$ | $-1.65\times 10^{-3}$ | $-0.6168$ | $-4.189$ | $0.0209$ |
| 301 | 18.0 | $-1.8\times 10^{-15}$ | $-2.10\times 10^{-4}$ | $-0.6364$ | $-5.306$ | $0.0076$ |
| 401 | 22.0 | $+1.1\times 10^{-14}$ | $-2.71\times 10^{-5}$ | $-0.6479$ | $-6.371$ | $0.0028$ |

The lowest 3 eigenvalues of $\hat{M}_r$ at $N=241, x_{\max}=18$ confirm positivity across all dimensions:
- 1D: $[-4.36\times 10^{-5}, 0.4196, 0.6563]$ (vs. $\hat{M}_r^{(0)}$: $[-0.2687, -0.2310]$).
- 2D: $[-2.08\times 10^{-4}, 0.9795, 1.4733]$ (vs. $\hat{M}_r^{(0)}$: $[-0.6364, -0.5222]$).
- 3D: $[-3.29\times 10^{-4}, 0.7236, 0.9376]$ (vs. $\hat{M}_r^{(0)}$: $[-0.5148, -0.3970]$).

Under exact 2D time evolution from $F(0, x) = 1$ ($N=201, x_{\max}=16$), $f_{\mathrm{exact}}(t) = \frac{1}{N}\langle 1 | e^{-t\hat{M}_r} | 1\rangle$ **decays and saturates** ($1.000 \to 0.734 \to 0.520 \to 0.380 \to 0.322 \to 0.313$ at $\alpha_0 t = 6.0$), and $f_{\mathrm{exact}}(t, \varepsilon=0)$ rises transiently to saturation ($1.000 \to 1.588$), whereas the $\Sigma_{\mathrm{dia}}(0)$ approximation explodes as $f_{\mathrm{LG18}}(6.0) = 40.82$ (cf. $e^{6\ln 2} = 64.00$).

Finally, projecting the non-diffusive **direct rung** $\hat{A}_0(x_1, x_2) = \frac{1}{2\pi}\frac{x_1-x_2}{\sinh((x_1-x_2)/2)}$ (Patel17 Fig. 5a, lying outside the low-energy FNL$\sigma$M) onto the zero mode $g_0(x) = \mathrm{sech}(x/2)$ gives $\langle g_0|\hat{A}_0|g_0\rangle / \langle g_0|g_0\rangle = \frac{2\pi}{3} = 2.094395$ (numerically $2.094395$; matrix perturbation $-\lambda_{\min}(\hat{M}_3 - \varepsilon\hat{A}_0)/\varepsilon = 2.1004, 2.1235, 2.1502$ for $\varepsilon = 0.01, 0.05, 0.10$), yielding a positive growth exponent $\frac{2}{3}\lambda_L^{(0)} = \frac{4\pi e^2}{3 v_F D K^2} T^2 \ln(4\mu\tau_{\mathrm{el}})$ in 3D Coulomb (in the regime $\lambda_L^{(0)} \ll \mathrm{gap}(\hat{M}_D)$).

---

## 5. Summary and Weakest Steps

- **Main question (PC-014865):** **Settled in the negative** for weakly disordered, weakly interacting diffusive metals (both $\delta$-impurities and smooth scatterers; both short-range and screened Coulomb interactions). Neither $\lambda^{(r)}$ nor $\lambda^{(u)}$ enters $\delta\sigma_{\mathrm{WL}}(\omega, T)$ beyond $\tau_\phi^{-1}$.
- **Weakest steps to scrutinize:**
  1. Our exact non-perturbative proof in Sec. 1 relies on standard equilibrium Keldysh causality and unitarity for a single-world observable ($Z[\mathbf{A}_u, 0] = Z^{(1\text{-world})}_{\mathrm{Keldysh}}[\mathbf{A}_u]$); it does not rule out non-perturbative/strong-coupling scenarios ($g \gtrsim 1$) or BCS/pairing instabilities outside our model.
  2. In Sec. 3.1, the diffusive estimate $\lambda_{\mathrm{dyn}}^{\mathrm{diff}} \sim g\,T^{2/3}\tau_{\mathrm{el}}^{-1/3}$ uses a 1D prototype Langevin tangent equation $\delta\ddot{x} = \eta(t)\delta x$ with white-noise diffusivity $D_\eta$ computed from the diffusive density correlator; an exact 2D coupled kinetic-Boltzmann treatment of elastic + dynamic Coulomb deflections would only refine the $\mathcal{O}(1)$ prefactor (and confirm the suppression for $a \gg l_{\mathrm{el}}$).
  3. Our secondary finding in Sec. 4 ($\hat{M}_r = \hat{M}_D \succeq 0$) holds strictly at **one-loop order** in LG18's augmented Keldysh FNL$\sigma$M (`eq:S0ullu`, where lines 1–4 combine to $2F_\xi^{(B)} + F_{\varepsilon_1-\xi} - F_{\varepsilon_1+\xi}$). Higher-loop crossed interaction diagrams (beyond one-loop FNL$\sigma$M; note that LG18's polymer path integral `eq:Fpath` also used the $\Sigma_{\mathrm{dia}}(\varepsilon_1) \to \Sigma_{\mathrm{dia}}(0)$ replacement) or the subleading non-diffusive direct rung (Patel17 Fig. 5a) can lift the zero mode $g_0(\varepsilon) = \mathrm{sech}(\beta\varepsilon/2)$.

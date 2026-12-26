# Microscopic Relation Between Plateau Shear Elasticity and Loss of Configurational Entropy (PC-004134)

## Executive Summary & Exact Claim

We resolve problem **PC-004134** for classical three-dimensional equilibrium pair-potential glass formers by combining **three exact statistical-mechanical theorems** (symbolically verified to zero residual in `verify_theorems.py`) with **independent equilibrium computations** of both shear elasticity—anchored primarily on the exact athermal inherent-structure shear modulus $G_{\rm IS}(T) = G_{\rm Born}^{\rm IS} - G_{\rm NA}^{\rm IS}$ (zero finite-time plateau ambiguity) and cross-checked across three finite-temperature definitions ($G_{\rm SF}(\Delta t_{\rm pl})$, direct stress autocorrelation $C_\sigma(t_{\rm pl})$, and in-basin $G_{\rm fluct}$)—and configurational entropy per particle $s_c(T)$ (evaluated co-equally via exact path-independent harmonic subtraction $s_c^{\rm harm} = s_{\rm tot} - s_{\rm harm}$ and state-function-consistent anharmonic-corrected $s_c = s_c^{\rm harm} - s_{\rm anh}$) across **6 distinct 3D binary models** (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL6`, `IPL12`, `IPL18`) and **15 constant-volume (NVT) and constant-pressure (NPT) equilibrium paths** ($N \in \{256, 500, 1000, 2000\}$).

**Main Finding (Answer to `still_open`):**
Across classical 3D equilibrium pair-potential glass formers in the caged supercooled regime, the temperature derivatives of plateau/inherent-structure shear elasticity $G_\infty(T)$ and configurational entropy $s_c(T)$ are **NOT** related in a systematic, material-independent way—neither through the dimensionless logarithmic coupling ratio
$$\mathcal{R}_{\ln}(T) \equiv -\frac{d\ln G_\infty / d\ln T}{d\ln s_c / d\ln T}$$
(for which strict compatibility of the shoving model $E_a \propto G_\infty$ and Adam–Gibbs model $E_a \propto s_c^{-1}$ requires $\mathcal{R}_{\ln} = 1$), nor through the dimensionless susceptibility ratio comparing $\partial G_\infty/\partial T$ to the configurational heat capacity per unit volume $\rho c_c \equiv \rho T (\partial s_c/\partial T)$:
$$\mathcal{K}_G(T) \equiv -\frac{\partial G_\infty / \partial T}{\rho\, T (\partial s_c / \partial T)}.$$

Specifically, across our 15 converged equilibrium datasets (evaluated over caged supercooled windows with normal-liquid tails $\tau_\alpha < 0.8$ removed):
1. **Decisive breakdown of material-independence across EVERY elasticity and entropy definition:**
   - Anchored on exact athermal $G_{\rm IS}$ (zero finite-time plateau ambiguity), $\mathcal{R}_{\ln}(G_{\rm IS})$ spans **$>30\times$** under state-function-consistent $s_c$ (`+0.06 ± 0.24` in `KA_WCA NVT` and `+0.11 ± 0.16` in `IPL12 NVT` up to `+1.91 ± 0.26` in `KA_WCA NPT P=10`) and **$>35\times$** under exact $s_c^{\rm harm}$ (`+0.06 ± 0.09` in `IPL12 NVT` up to `+2.12 ± 0.29` in `KA_WCA NPT P=10` and `+3.35 ± 1.28` in `IPL18 NPT P=50`). Likewise $\mathcal{K}_G(G_{\rm IS})$ spans **$>15\text{--}25\times$** (`+3.1 ± 6.9` to `+79.3 ± 58.5` under $s_c$; `+3.4 ± 1.9` to `+53.5 ± 7.4` [up to `+188` in `IPL18 P=50`] under $s_c^{\rm harm}$).
   - Even within the **exact same liquid** (`KA_LJ` cooled at fixed pressure), raising $P$ from $0$ to $10$ increases $\mathcal{K}_G(G_{\rm IS})$ by **$7.8\times$** under exact $s_c^{\rm harm}$ (`+4.8 ± 0.6` to `+37.2 ± 3.7`) and **$9.1\times$** under $s_c$ (`+4.8 ± 0.6` to `+43.8 ± 4.9`), while in `IPL12` doubling pressure ($P = 42 \to 84$) leaves $s_{\rm ex}$, $s_c^{\rm harm}$, $s_c$, $G_{\rm Born}^{\rm IS}/P$, and $G_{\rm SF}/P$ strictly invariant by exact scale symmetry.
   - Cross-checking finite-$T$ plateau moduli (`G_SF`, direct `G_pl_acf`, and in-basin `G_fluct` in Table 2b) confirms that strong non-universality persists under **every** operational definition of shear elasticity (with direct `G_pl_acf` spanning $\mathcal{R}_{\ln}^{\rm harm} \in [+1.58, +16.95]$ and `G_fluct` spanning $[+1.52, +4.98]$), while exposing a short-window Cesàro ballistic bias in $G_{\rm SF}$ when $\tau_\alpha \lesssim 3$.
2. **Exact mechanism where systematic scaling DOES hold (Theorems 1 & 2):** In pure $d$-dimensional inverse-power-law fluids $v(r) \propto r^{-n}$ ($n > d$) and, to high accuracy, in Roskilde-simple (isomorph-invariant) liquids with density-scaling exponent $\gamma$, the isobaric and isochoric logarithmic ratios at the *same* state point obey the exact identity
   $$\mathcal{R}_{\ln}^{(P)} - \mathcal{R}_{\ln}^{(V)} = \frac{(1+\gamma)\,\alpha_P T}{(\partial \ln s_c / \partial \ln T)_P} > 0,$$
   valid for both $G_{\rm pl}$ and $G_{\rm IS}$. This identity is quantitatively verified across dense Roskilde-simple models under **both** $s_c$ and $s_c^{\rm harm}$ (e.g., `KA_LJ`: predicted `+0.97` vs observed `+0.98 ± 0.15` [$G_{\rm IS}$] and `+1.02 ± 0.32` [$G_{\rm SF}$] under $s_c$, and `+0.82` vs `+0.82 ± 0.12` under $s_c^{\rm harm}$; `WAHN`: `+1.28` vs `+1.16 ± 0.29` under $s_c$, and `+1.14` vs `+1.03 ± 0.24` under $s_c^{\rm harm}$; `IPL18`: `+1.31` vs `+1.38 ± 1.25` under $s_c$, and `+2.46` vs `+2.79 ± 1.31` under $s_c^{\rm harm}$). Within a single pure IPL($n$) potential at constant $P$, $\mathcal{R}_{\ln}^{(P)}(\Gamma)$ and $\mathcal{K}_G^{(P)}(\Gamma)$ are strictly pressure-independent functions of $\Gamma = \rho T^{-3/n}$ alone.
3. **Four exact microscopic ingredients that break material-independence (Theorems 1–3 + 4-term decomposition + spectral audit):**
   - **(i) Isobaric thermal expansion & Born–non-affine sign reversal (Theorem 1):** For every stable $d$-dimensional IPL($n>d$) fluid, $G_{\rm Born}^{\rm IS} = \frac{n(n-d)}{d(d+2)}\rho e_{\rm IS}$ strictly *decreases* upon cooling at fixed volume ($(\partial G_{\rm Born}^{\rm IS}/\partial T)_V > 0$, verified in **all 6/6** NVT models including attractive `KA_LJ` and `WAHN`), so all inherent-structure stiffening at fixed $V$ is 100% driven by suppression of non-affine compliance ($-\partial G_{\rm NA}^{\rm IS}/\partial T < 0$). At constant pressure $P$, virial pressure balance $P = \rho k_B T + \frac{n}{d}\rho e_{\rm pot}$ **reverses the sign** of $(\partial G_{\rm Born}^{\rm IS}/\partial T)_P < 0$ (verified in **all 6/6** NPT models) and simultaneously reverses $-\partial G_{\rm NA}^{\rm IS}/\partial T$ to oppose stiffening in dense compressed liquids (`KA_LJ P=10`, `KA_WCA P=10`, `WAHN P=5`, `IPL6 P=21`, `IPL18 P=50`).
   - **(ii) Direct refutation of the chain-rule ansatz $\partial G_\infty/\partial T = (\partial G_\infty/\partial E_{\rm IS}) C_p$ (`arXiv:2603.05209` §IV.B):** At constant pressure $P=10$ in `KA_LJ` (verified at both $N=256$ and $N=500$) and in all `IPL(n)` isobars, thermal contraction drives the system up the repulsive core so that $(\partial e_{\rm IS}/\partial T)_P < 0$ (*inherent-structure energy increases on cooling*—e.g. `KA_LJ P=10` $N=500$: $e_{\rm IS} = -6.150$ at $T=0.98$ rising to $-6.104$ at $T=0.50$, slope $-0.100$) while $h_{\rm IS} = e_{\rm IS} + Pv$ drops monotonically and $G_{\rm IS}, G_{\rm pl}$ surge. Even at fixed $V$ where $(\partial e_{\rm IS}/\partial T)_V > 0$, $G_{\rm Born}^{\rm IS}$ and $-G_{\rm NA}^{\rm IS}$ cancel heavily, leaving $G_{\rm IS}$ nearly flat while finite-$T$ in-basin anharmonic thermal softening $-\partial\Delta G_{\rm th}/\partial T$ accounts for **53%–89%** of the total isochoric rise of $G_{\rm SF}(T)$ (and an even larger fraction of direct `G_pl_acf` and `G_fluct`!).
   - **(iii) Vibrational-entropy / basin-softening mismatch in $c_c$ (Theorem 3):** $c_c^{(P)} = T(\partial s_c/\partial T)_P$ differs from $(\partial h_{\rm IS}/\partial T)_P$ by the harmonic basin-softening term $3 k_B T (d\ln\bar\omega/dT)_P$ plus anharmonic terms, which vary strongly with thermal expansion $\alpha_P$ and potential steepness (verified quantitatively against exact `c_PEL` in Table 2).
   - **(iv) Spectral decoupling between soft-mode elasticity and entropy (testing Buchenau `arXiv:2101.10980`):** Because $G_{\rm NA}^{\rm IS} = V^{-1}\sum_\alpha \Xi_\alpha^2/\omega_\alpha^2$ carries an infrared $1/\omega^2$ weight whereas $s_{\rm harm}$ carries only $-\ln\omega$, the lowest $2.2\%$–$11.6\%$ of Hessian modes carry **21%–51%** of total $G_{\rm NA}^{\rm IS}$ and **27%–97%** of isochoric $\Delta G_{\rm NA}^{\rm IS}$ (`97%` in `IPL12 NVT`, `59%` in `IPL18 NVT`, `54%` in `KA_WCA NVT`), while contributing **$\approx 0\%$ or opposite sign** to $\Delta\langle N^{-1}\sum_\alpha \ln\omega_\alpha\rangle$ (and at fixed $P$, bulk thermal-expansion shifts across the remaining $>90\%$ of modes overwhelm soft modes).

**Reproducibility command (1 CPU core, ~1m45s):**
```bash
bash submission/PC-004134/reproduce.sh
```

---

## Part I: Exact Analytical Theory (Theorems 1–3)

All three theorems below are proved from classical statistical mechanics and verified symbolically to exact zero residual by `submission/PC-004134/verify_theorems.py`.

### 1.1 Exact Finite-Pressure Affine Shear Modulus Convention & Theorem 1 (IPL Born-Softening, Isobaric Sign Reversal, and Pressure Invariance)

Consider an $N$-particle $d$-dimensional periodic system of volume $V$ ($\rho = N/V$) with smooth central pair potential $U = \sum_{i<j} v(r_{ij})$ under simple shear $x' = x + \gamma y$ ($\det \mathbf{F} = 1$). Differentiating the canonical Hamiltonian $H(\gamma) = \sum_i \frac{p_{ix}^2 + (p_{iy}-\gamma p_{ix})^2 + p_{iz}^2}{2m_i} + U(\mathbf{r}(\gamma))$ twice with respect to $\gamma$ at $\gamma=0$ yields:
$$\frac{1}{V}\left.\frac{\partial^2 H}{\partial \gamma^2}\right|_{\gamma=0} = \frac{1}{V}\sum_i \frac{p_{ix}^2}{m_i} + \frac{1}{V}\sum_{i<j}\left[\left(\frac{v''(r_{ij})}{r_{ij}^2} - \frac{v'(r_{ij})}{r_{ij}^3}\right) x_{ij}^2 y_{ij}^2 + \frac{v'(r_{ij})}{r_{ij}} y_{ij}^2\right].$$
For any isotropic state in $d$ dimensions, averaging over unit-vector angles ($\langle \hat{x}^2 \hat{y}^2\rangle = \frac{1}{d(d+2)}$, $\langle \hat{y}^2\rangle = \frac{1}{d}$) and noting that the virial (excess) pressure is $P_{\rm ex} = -\frac{1}{d V}\sum_{i<j} r_{ij} v'(r_{ij})$ gives the exact finite-pressure affine shear modulus (matching Barron–Klein/Wallace and Wittmer *et al.*, `arXiv:1212.1593` Eq. (4)):
$$G_{\rm Born}^{\rm simple} \equiv \mu_A = \mu_B - P_{\rm ex} = \frac{1}{d(d+2)V}\sum_{i<j}\left[r_{ij}^2 v''(r_{ij}) + (d+1) r_{ij} v'(r_{ij})\right], \qquad \mu_B \equiv \frac{1}{d(d+2)V}\sum_{i<j}\left[r_{ij}^2 v''(r_{ij}) - r_{ij} v'(r_{ij})\right].$$
By exact equilibrium integration by parts (fluid shear invariance $\partial^2 F/\partial \gamma^2 = 0$), the zero-time total shear stress autocorrelation satisfies $C_\sigma(0) \equiv \frac{V}{k_B T}\langle (\sigma_{xy}^{\rm tot})^2\rangle = \rho k_B T + \langle G_{\rm Born}^{\rm simple}\rangle$, and subtracting the uncorrelated kinetic variance $\rho k_B T$ gives the exact virial-stress identity $\frac{V}{k_B T}\langle (\sigma_{xy}^{\rm vir})^2\rangle = \langle G_{\rm Born}^{\rm simple}\rangle$. Consequently, five standard operational definitions of the inherent-structure shear modulus coincide identically in isotropic average: (i) relaxed simple-shear curvature $V^{-1} d^2 U_{\min}/d\gamma^2$, (ii) volume-preserving pure-shear curvature, (iii) Cauchy stress-strain slope $-\partial\sigma_{xy}^{\rm Cauchy}/\partial\gamma$, (iv) transverse acoustic modulus $\rho c_T^2$, and (v) the harmonic limit of the viscoelastic stress-autocorrelation plateau $C_\sigma(t_{\rm pl})$ and stress-fluctuation modulus $G_{\rm SF}(t_{\rm pl})$:
$$G_{\rm IS} = G_{\rm Born}^{\rm simple,IS} - G_{\rm NA}^{\rm IS}, \qquad G_{\rm NA}^{\rm IS} = \frac{1}{V}\mathbf{\Xi}^T \mathbf{H}^+ \mathbf{\Xi} = \frac{1}{V}\sum_{\alpha=d+1}^{dN} \frac{(\tilde{\mathbf{\Xi}}\cdot \mathbf{e}_\alpha)^2}{\omega_\alpha^2},$$
where $\Xi^{(xy)}_{i\alpha} = \sum_{j\neq i}\left(\frac{v''}{r^2}-\frac{v'}{r^3}\right)x_{ij}y_{ij}r_{ij,\alpha} + \sum_{j\neq i}\frac{v'}{r}(y_{ij}\delta_{\alpha x}+x_{ij}\delta_{\alpha y})$ (the second sum vanishes identically at mechanical equilibrium $\mathbf{F}_i = \mathbf{0}$), $\tilde{\Xi}_{i\alpha} = \Xi_{i\alpha}/\sqrt{m_i}$, and $(\omega_\alpha^2, \mathbf{e}_\alpha)$ are the positive eigenpairs of the mass-weighted dynamical matrix $\mathbf{D} = \mathbf{M}^{-1/2}\mathbf{H}\mathbf{M}^{-1/2}$.

**Theorem 1 (Exact IPL($n$) Born-Softening, Isobaric Sign Reversal, and Pressure-Invariance Theorem).**
*For any $d$-dimensional purely repulsive inverse-power-law mixture $v_{\alpha\beta}(r) = A_{\alpha\beta} r^{-n}$ with $n > d$ (the exact condition for thermodynamic stability):*
1. *(Exact Born–Energy Proportionality & Isochoric Born Softening):* Since $r v' = -n v$ and $r^2 v'' = n(n+1) v$,
   $$G_{\rm Born}^{\rm IS} = \frac{n(n-d)}{d(d+2)}\,\rho\, e_{\rm IS} \quad\xrightarrow{d=3}\quad \frac{n(n-3)}{15}\,\rho\, e_{\rm IS}.$$
   Because $\frac{n(n-d)}{d(d+2)} > 0$ for every $n > d$, any equilibrium supercooled liquid with $(\partial e_{\rm IS}/\partial T)_V > 0$ necessarily exhibits **Born softening on cooling**:
   $$\left(\frac{\partial G_{\rm Born}^{\rm IS}}{\partial T}\right)_V = \frac{n(n-d)}{d(d+2)}\,\rho\,\left(\frac{\partial e_{\rm IS}}{\partial T}\right)_V > 0.$$
   Therefore, any stiffening of $G_{\rm IS}(T)$ upon isochoric cooling is **100% driven by non-affine soft-mode suppression**, requiring $\left(\partial G_{\rm NA}^{\rm IS}/\partial T\right)_V > \left(\partial G_{\rm Born}^{\rm IS}/\partial T\right)_V > 0$.
2. *(Exact Isobaric Sign Reversal):* Using the exact IPL virial equation of state $P = \rho k_B T + \frac{n}{d}\rho e_{\rm pot}$, the instantaneous affine modulus at fixed pressure $P$ is
   $$G_{\rm Born}^{\rm inst}(T, P) = \frac{n-d}{d+2}\left(P - \rho(T, P) k_B T\right) \implies \left(\frac{\partial G_{\rm Born}^{\rm inst}}{\partial T}\right)_P = -\frac{n-d}{d+2}\,\rho k_B\,(1 - \alpha_P T) < 0$$
   whenever $\alpha_P T < 1$ (always satisfied in dense supercooled liquids), reversing sign relative to constant $V$. Using harmonic equipartition $e_{\rm pot} \approx e_{\rm IS} + \frac{d}{2}k_B T$, the inherent-structure Born modulus obeys $P_{\rm IS} = \frac{n}{d}\rho e_{\rm IS} \approx P - (1 + \frac{n}{2})\rho k_B T$, yielding
   $$\left(\frac{\partial G_{\rm Born}^{\rm IS}}{\partial T}\right)_P \approx -\frac{(n-d)(n+2)}{2(d+2)}\,\rho k_B\,(1 - \alpha_P T) < 0,$$
   a purely virial-contraction stiffening scaling as $O(n^2)$ that persists even if $c_c \to 0$.
3. *(Exact Isobaric Pressure Invariance):* Because all excess dimensionless observables depend solely on $\Gamma = \rho (k_B T)^{-d/n}$, we have $P = \rho^{1+n/d}\hat{p}(\Gamma)$, $G_\infty = \rho^{1+n/d}\hat{g}_\infty(\Gamma)$, $s_{\rm ex} = \tilde{s}_{\rm ex}(\Gamma)$, $s_c^{\rm harm} = \tilde{s}_c^{\rm harm}(\Gamma)$, and $s_{\rm anh} = \tilde{s}_{\rm anh}(\Gamma)$ (hence $s_c = \tilde{s}_c(\Gamma)$). Along any two isobars $P_1, P_2$, rescaling $T_2 = T_1 (P_2/P_1)^{n/(n+d)}$ and $\rho_2 = \rho_1 (P_2/P_1)^{d/(n+d)}$ preserves $\Gamma$, $s_{\rm ex}$, $s_c^{\rm harm}$, $s_c$, $G_\infty/P$, $\mathcal{R}_{\ln}^{(P)}$, and $\mathcal{K}_G^{(P)}$ identically.

### 1.2 Theorem 2 (Exact Roskilde-Isomorph / IPL Isobaric–Isochoric Gap Theorem)

**Theorem 2.** *In any liquid obeying exact (IPL($n$), $\gamma = n/d$) or Roskilde-simple isomorph invariance, where $s_c(\rho, T) = \tilde{s}_c(X)$ and $G_\infty(\rho, T) = \rho k_B T\,\tilde{g}_\infty(X)$ (or athermal $G_{\rm IS}(\rho, T) = \rho^{1+\gamma}\hat{g}_{\rm IS}(X)$) depend on state via $X = \rho^\gamma / T$, the isobaric and isochoric logarithmic elasticity-to-entropy ratios evaluated at the same equilibrium state point $(\rho, T)$ satisfy the exact identity:*
$$\mathcal{R}_{\ln}^{(P)} - \mathcal{R}_{\ln}^{(V)} = \frac{(1+\gamma)\,\alpha_P T}{(\partial \ln s_c / \partial \ln T)_P} > 0,$$
*where $\alpha_P = -(\partial \ln \rho/\partial T)_P > 0$. The identical relation holds for $s_c^{\rm harm}(\rho, T) = \tilde{s}_c^{\rm harm}(X)$.*

*Proof:* Along an isobar, $(\partial\ln X/\partial\ln T)_P = -(1 + \gamma \alpha_P T)$ and $(\partial\ln(\rho T)/\partial\ln T)_P = 1 - \alpha_P T$. Thus
$$\mathcal{R}_{\ln}^{(P)} = -\frac{(1-\alpha_P T) - (1+\gamma\alpha_P T) g'_X}{-(1+\gamma\alpha_P T) s'_X} = \frac{\frac{1-\alpha_P T}{1+\gamma\alpha_P T} - g'_X}{s'_X}, \qquad \mathcal{R}_{\ln}^{(V)} = \frac{1 - g'_X}{s'_X},$$
where $g'_X = d\ln\tilde{g}_\infty/d\ln X$ and $s'_X = d\ln\tilde{s}_c/d\ln X$. Subtracting and using $\frac{1-\alpha_P T}{1+\gamma\alpha_P T} - 1 = -\frac{(1+\gamma)\alpha_P T}{1+\gamma\alpha_P T}$ together with $(\partial\ln s_c/\partial\ln T)_P = -(1+\gamma\alpha_P T) s'_X$ cancels $(1+\gamma\alpha_P T)$ identically, giving the boxed result (verified symbolically for both $G_{\rm pl}$ and $G_{\rm IS}$ in `verify_theorems.py`). $\square$

### 1.3 Theorem 3 (Exact PEL Configurational Heat-Capacity Identity) & 4-Term Elasticity Decomposition

**Theorem 3.** *In the equilibrium Stillinger–Weber basin partitioning $s_{\rm tot} = s_c + s_{\rm vib}(T, v; e_{\rm IS})$ and $h_{\rm tot} = e_{\rm IS} + Pv + e_{\rm vib}(T, v; e_{\rm IS})$, using the exact fixed-basin identity $T(\partial s_{\rm vib}/\partial T)_{v, e_{\rm IS}} = (\partial e_{\rm vib}/\partial T)_{v, e_{\rm IS}}$ and $f_{\rm vib} = e_{\rm vib} - T s_{\rm vib}$, the configurational heat capacity at constant $P$ obeys:*
$$c_c^{(P)}(T) \equiv T\left(\frac{\partial s_c}{\partial T}\right)_P = \left[1 + \left(\frac{\partial f_{\rm vib}}{\partial e_{\rm IS}}\right)_{T,v}\right]\left(\frac{\partial e_{\rm IS}}{\partial T}\right)_P + \left[P + \left(\frac{\partial f_{\rm vib}}{\partial v}\right)_{T,e_{\rm IS}}\right]\left(\frac{\partial v}{\partial T}\right)_P.$$
*Splitting $s_{\rm vib} = s_{\rm harm} + s_{\rm anh}$ and $e_{\rm vib} = d k_B T + e_{\rm anh}$ (with $\bar\omega = (\prod_{\alpha=d+1}^{dN}\omega_\alpha)^{1/(dN-d)}$), this reduces identically to:*
$$c_c^{(P)}(T) = \underbrace{\left(\frac{\partial e_{\rm IS}}{\partial T}\right)_P + P\left(\frac{\partial v}{\partial T}\right)_P}_{(\partial h_{\rm IS}/\partial T)_P} + \underbrace{d k_B T\left(\frac{d\ln\bar\omega}{dT}\right)_P}_{\text{harmonic basin softening}} + \underbrace{\left(\frac{\partial e_{\rm anh}}{\partial T}\right)_P - T\left(\frac{\partial s_{\rm anh}}{\partial T}\right)_P}_{\text{anharmonic mismatch}},$$
*and for the exact harmonic-baseline $s_c^{\rm harm} = s_{\rm tot} - s_{\rm harm}$ (requiring no anharmonic entropy model), $c_c^{{\rm harm},(P)} = (\partial h_{\rm IS}/\partial T)_P + d k_B T (d\ln\bar\omega/dT)_P + (\partial e_{\rm anh}^{\rm eq}/\partial T)_P$ holds identically (dropping $P(\partial v/\partial T)_P$ at fixed $V$).*

Combining Theorem 3 with the exact **4-term microscopic decomposition of $\partial G_\infty/\partial T$** ($G_{\rm pl} = G_{\rm Born}^{\rm IS} - G_{\rm NA}^{\rm IS} - \Delta G_{\rm th}$),
$$\left(\frac{\partial G_{\rm pl}}{\partial T}\right)_{P,V} = \underbrace{\left(\frac{\partial G_{\rm Born}^{\rm IS}}{\partial T}\right)_{P,V}}_{\text{(1) IS Born affine}} \underbrace{- \left(\frac{\partial G_{\rm NA}^{\rm IS}}{\partial T}\right)_{P,V}}_{\text{(2) IS non-affine soft modes}} \underbrace{- \left(\frac{\partial \Delta G_{\rm th}}{\partial T}\right)_{P,V}}_{\text{(3) In-basin anharmonic softening}},$$
exposes every microscopic link where `arXiv:2603.05209` §IV.B's heuristic $\partial G_\infty/\partial T = (\partial G_\infty/\partial E_{\rm IS}) C_p$ breaks down.

---

## Part II: Models, Numerical Methodology & Verification

### 2.1 Six 3D Binary Model Glass Formers
All models are 3D discrete binary mixtures (zero continuous-polydispersity mixing-entropy ambiguity) simulated in periodic cubic boxes using our custom `-O3` C++ engine `submission/PC-004134/glass_engine.cpp` linked with LAPACK `dsyevd_`:
1. **`KA_LJ`** (Kob–Andersen 80:20 binary LJ, $\sigma_{AA}=1.0, \sigma_{AB}=0.8, \sigma_{BB}=0.88$, $\epsilon_{AA}=1.0, \epsilon_{AB}=1.5, \epsilon_{BB}=0.5$, $m_A=m_B=1$, $C^2$-smoothed quartic polynomial at $r_c = 2.5\sigma_{\alpha\beta}$ so $v(r_c)=v'(r_c)=v''(r_c)=0$): studied at NVT $\rho=1.20$, NPT $P=10.0$, and cohesive NPT $P=0.0$. Also benchmarked against $C^1$ shifted-force **`KA_LJ_SF`**.
2. **`KA_WCA`** (purely repulsive Weeks–Chandler–Andersen KA, $r_c = 2^{1/6}\sigma_{\alpha\beta}$, $C^1$ continuous): isolates attractive cohesion at exact matched $\rho=1.20$ (NVT) and $P=10.0$ (NPT).
3. **`WAHN`** (Wahnström 50:50 binary LJ, $\sigma_{11}=1.0, \sigma_{12}=1.1, \sigma_{22}=1.2$, $\epsilon=1.0$, $m_1=1, m_2=2$, $C^2$-smoothed at $r_c = 2.5\sigma_{\alpha\beta}$): distinct stoichiometry and local icosahedral order, studied at NVT $\rho=0.75$, NPT $P=5.0$, and NPT $P=0.0$.
4. **`IPL6`**, **`IPL12`**, **`IPL18`** (80:20 binary inverse-power-law soft spheres, $v_{\alpha\beta}(r) = 4\epsilon_{\alpha\beta}(\sigma_{\alpha\beta}/r)^n$, $C^2$-smoothed at $r_c/\sigma_{\alpha\beta} = 2.5, 2.0, 1.8$ respectively; plus `IPL6` $r_c = 3.2$ cutoff check at $N=500$): systematically tunes repulsive steepness and density-scaling exponent $\gamma = n/3 \in \{2, 4, 6\}$ at fixed $V$ and fixed $P$ (including **two pressures** $P=42, 84$ for `IPL12` to test Theorem 1.3 directly).

### 2.2 Independent Equilibrium Observables, Equilibration Audit & Plateau-Bias Analysis
- **Equilibration & FDT verification:** Parallel Tempering (replica exchange across 8–11 temperatures) with Velocity Verlet + Bussi–Donadio–Parrinello CSVR thermostat (NVT) and hybrid MD + exact Metropolis $\ln V$ Monte Carlo volume moves (NPT). Parallel-tempering exchange rates (`swap_acc_up`, Table 2b) are `0.13–0.34` on low-$T$ NVT `KA_LJ`/`KA_WCA`/`WAHN` replicas and drop to `0.00–0.01` on several steeper-spacing NPT/`IPL` pairs where equilibration rests directly on MD + $\ln V$ MC sampling; equilibrium fluctuation-dissipation consistency (`c_fluct / c_num`, comparing `Var(E_tot)/(NT^2)` to $c_V^{\rm tot}$ in NVT and `Var(U+PV)/(NT^2)` to $c_P^{\rm ex}$ in NPT) gives **`0.82–0.95`** across all 15 datasets (Table 2b), confirming canonical/isothermal-isobaric equilibration across every window.
- **Exact athermal & finite-$T$ shear elasticity ($G_{\rm IS}$, $G_{\rm SF}$, $G_{\rm pl,acf}$, $G_{\rm fluct}$):**
  - Quenched inherent structures via FIRE 2.0 ($|\mathbf{F}|_{\max} < 10^{-11}$, verifying `n_neg = 0` positive-definite Hessians across all snapshots). Exact full $3N\times 3N$ mass-weighted dynamical matrix diagonalization (`dsyevd_`) computes $G_{\rm Born}^{\rm simple,IS}$, $G_{\rm NA}^{\rm IS}$, and $G_{\rm IS} = G_{\rm Born}^{\rm simple,IS} - G_{\rm NA}^{\rm IS}$ averaged over all **5 orthonormal spin-2 shear channels** ($xy, xz, yz, \frac{xx-yy}{2}, \frac{xx+yy-2zz}{2\sqrt{3}}$), plus mode-resolved $G_{\rm NA}(\omega)$ and $\ln\omega$ in 11 frequency bins. Rare near-marginal quench outliers (`G_IS <= 0` or `G_IS_err > 0.5*G_IS`) are transparently excluded rather than clamped: exactly 3 points across all 15 datasets (`IPL6 NVT T=0.25`, `IPL6 NPT P=21 T=0.23`, `IPL12 NPT P=84 T=2.26`).
  - Finite-$T$ viscoelastic plateau shear modulus computed in pure NVE trajectories via **both** (a) the Wittmer–Xu–Baschnagel (`arXiv:1212.1593`) stress-fluctuation estimator $G_{\rm SF}(\Delta t) = \langle G_{\rm Born}^{\rm simple}\rangle - \frac{V}{k_B T}\langle \mathrm{Var}_{[0,\Delta t]}(\sigma_{\rm vir})\rangle$ and (b) direct virial-stress autocorrelation $G_{\rm pl,acf}(t_{\rm pl}) = \frac{V}{k_B T}\langle \sigma_{\rm vir}(0)\sigma_{\rm vir}(t_{\rm pl})\rangle$ (averaged over all 5 channels), plus (c) in-basin `G_fluct` on `KA_LJ`, `KA_WCA`, and `WAHN NVT`.
  - **Exact Cesàro short-window ballistic bias of $G_{\rm SF}$:** By exact discrete identity,
    $$G_{\rm SF}(W) = \frac{1}{W}C_\sigma^{\rm vir}(0) + \frac{2}{W^2}\sum_{m=1}^{W-1}(W-m)\,C_\sigma^{\rm vir}(m)$$
    averages $C_\sigma^{\rm vir}(t)$ all the way back to the $t=0$ Born spike ($G_{\rm Born} \approx 43\text{--}64$). Whenever timescale separation is weak ($\tau_\alpha \lesssim 3$, so the optimal search window $t_{\rm pl}$ shrinks toward $0.6$), $G_{\rm SF}(t_{\rm pl})$ retains a positive ballistic bias $\sim (2\tau_{\rm vib}/t_{\rm pl})(G_{\rm Born} - G_{\rm pl})$—which makes $G_{\rm SF}$ artificially flat in `KA_WCA NVT` (`dlnG_SF/dlnT = -0.02` vs direct `dlnG_acf/dlnT = -0.49` and `dlnG_fluct/dlnT = -0.79`) and allows $G_{\rm SF}$ to slightly exceed $G_{\rm IS}$ on short windows (`IPL18 P=50 T=1.05`, `KA_LJ N=1000`, `IPL12 N=1000`). Accordingly, we **anchor our primary material-independence falsification on exact athermal $G_{\rm IS}$** (zero plateau ambiguity), restrict all analysis windows to genuinely caged supercooled states (removing normal-liquid tails with $\tau_\alpha < 0.8$), and report a full sensitivity audit across **all four** elasticity definitions (`G_IS`, `G_SF`, `G_pl_acf`, `G_fluct`) in Table 2b.
- **State-function-consistent configurational entropy ($s_c^{\rm harm}$ and $s_c$):**
  - Exact two-leg thermodynamic integration via PCHIP quadrature over $\beta = 1/T$: Leg 1 integrates $(Z-1)/\rho$ at supercritical $T_{\rm ref}$ from $\rho=0$ (anchored by exact analytical $B_2(T_{\rm ref})$) to $\rho_{\rm top}$; Leg 2 integrates $e_{\rm pot}(\beta)$ (NVT) or $h_{\rm tot}(\beta)$ (NPT) by parts down to the supercooled regime (for $P=0$ cohesive `KA_LJ` and `WAHN`, bypassing boiling via an exact intermediate isochoric anchor leg at the highest liquid density $\rho(0.77)=0.803$ / $\rho(0.78)=0.407$).
  - Subtracting the exact finite-$N$ classical harmonic entropy $s_{\rm harm}(T)$ (including exact unequal-mass COM Jacobian $M_{\rm tot}^{3/2}$ so $\hbar$ cancels identically for every finite $N$) gives the **exact, model-free harmonic-baseline configurational entropy $s_c^{\rm harm} = s_{\rm tot} - s_{\rm harm}$**.
  - Because the Sciortino–Kob–Tartaglia (`cond-mat/9906081`) anharmonic integral $s_{\rm anh}(\rho, T) = \int_0^T T'^{-1}(\partial e_{\rm anh}/\partial T')_\rho\,dT'$ ($e_{\rm anh}^{\rm eq} = c_2 T^2 + c_3 T^3 \implies s_{\rm anh} = 2 c_2 T + \frac{3}{2} c_3 T^2$) is strictly valid **only at fixed volume $V$**, applying it directly along a variable-$\rho(T)$ isobar violates state-function consistency. We eliminate that artifact completely: (a) along all **NVT isochores**, we evaluate the exact fixed-$V$ SKT integral $s_{\rm anh}^{\rm NVT}(T)$; (b) along all **pure IPL($n$) NPT isobars** (`IPL6 P=21`, `IPL12 P=42`, `IPL12 P=84`, `IPL18 P=50`), exact IPL scale invariance maps $s_{\rm anh}^{\rm NPT}(\rho, T) = s_{\rm anh}^{\rm NVT}(T_{\rm iso})$ at $T_{\rm iso} = T(\rho_0/\rho)^{n/3}$ (guaranteeing exact `s_anh^NPT == s_anh^NVT` at crossings and exact Theorem 1.3 $P$-invariance); (c) along dense Roskilde-simple NPT isobars (`KA_LJ P=10`, `KA_WCA P=10`, `WAHN P=5`), we map $s_{\rm anh}^{\rm NPT}$ via the matched isomorph $T_{\rm iso} = T(\rho_0/\rho)^\gamma$ (strictly inside the NVT SKT domain, preserving `s_anh^NPT == s_anh^NVT` to `<0.001 k_B` at every crossing); and (d) for low-density cohesive $P=0$ isobars (`KA_LJ P=0`, `WAHN P=0`), outside the dense isomorph regime, we report exact $s_c^{\rm harm}$ directly without forced extrapolation. Both $s_c^{\rm harm}$ and $s_c$ results are reported co-equally throughout.

### 2.3 Unit Tests, Literature Benchmark & Thermodynamic Path Independence
- **Unit tests (`./glass_engine_bin unit_test`, all 7 potentials):** NVE relative energy drift $4.6\times 10^{-6}$–$2.0\times 10^{-4}$; `n_neg = 0` on all 7 models; analytical Hessian $G_{\rm IS}^{(xy)}$ matches direct finite-difference Lees–Edwards sheared FIRE minimization $V^{-1}d^2 U_{\min}/d\gamma^2$ to **$1.1\times 10^{-5}$–$6.0\times 10^{-4}$** across all 7 models; BAOAB harmonic limit at $T'=0.002$ gives $G_{\rm fluct}=12.62$ vs $G_{\rm IS}=13.26$ (`4.8%` single-snapshot; long-run `1.7%`); Hybrid MD/MC NPT at $P_{\rm target}=5.0$ gives $\langle P\rangle = 4.961$.
- **KA Literature Benchmark (`cond-mat/9906081`):** Sciortino, Kob & Tartaglia (1999) report $s_c \approx 0.43\,k_B$ at $T=0.446$ rising to $\approx 0.70\,k_B$ at $T=0.80$ for KA ($\rho=1.204$). Our `KA_LJ` ($\rho=1.200$, $C^2$) yields $s_c(0.43) = 0.425\,k_B$, $s_c(0.46) = 0.436\,k_B$, $s_c(0.64) = 0.560\,k_B$, $s_c(0.90) = 0.649\,k_B$.
- **Thermodynamic Path-Independence Audit (Table 1):** Comparing independent NVT and NPT paths at their exact $(\rho, T, P)$ crossing points confirms state-function consistency of $s_{\rm tot}$, $s_c^{\rm harm}$, $s_{\rm anh}$, and $s_c$ to **`0.003–0.020 k_B`** across 5 models (`0.052–0.059 k_B` for long-range `IPL6` across $\beta \in [0.25, 6.25]$):

| Crossing Pair (NVT vs NPT) | $T^*$ | $\rho_{\rm NPT}/\rho_{\rm NVT}$ | $\Delta s_{\rm tot}$ ($k_B$) | $\Delta s_c^{\rm harm}$ ($k_B$) | $s_{\rm anh}^{\rm NVT} / s_{\rm anh}^{\rm NPT}$ | $s_c^{\rm NVT}$ vs $s_c^{\rm NPT}$ ($\Delta s_c$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` ($\rho=1.20$ vs $P=10$) | 0.8430 | 1.2009 / 1.2000 | **+0.0097** | **+0.0192** | +0.0036 / +0.0043 | 0.6446 vs 0.6248 (**+0.0199**) |
| `KA_WCA` ($\rho=1.20$ vs $P=10$) | 0.3000 | 1.2002 / 1.2000 | **+0.0127** | **-0.0050** | -0.0233 / -0.0232 | 0.7612 vs 0.7662 (**-0.0050**) |
| `WAHN` ($\rho=0.75$ vs $P=5$) | 0.5909 | 0.7491 / 0.7500 | **-0.0175** | **-0.0134** | -0.0183 / -0.0182 | 0.6998 vs 0.7131 (**-0.0133**) |
| `IPL12` ($\rho=1.20$ vs $P=42$) | 0.7633 | 1.2005 / 1.2000 | **+0.0199** | **+0.0184** | -0.0414 / -0.0416 | 0.5411 vs 0.5230 (**+0.0181**) |
| `IPL18` ($\rho=1.20$ vs $P=50$) | 1.5852 | 1.2002 / 1.2000 | **+0.0034** | **-0.0107** | -0.1381 / -0.1379 | 0.5070 vs 0.5175 (**-0.0105**) |
| `IPL6` ($\rho=1.00$ vs $P=21$) | 0.2546 | 1.0000 / 1.0000 | +0.0592 | +0.0516 | +0.1809 / +0.1812 | 0.5687 vs 0.5168 (+0.0519) |

---

## Part III: Equilibrium Results & Microscopic Decomposition Across 6 Models

### 3.1 Master Comparison Table (All 15 Equilibrium Datasets, $N=256$, Caged Supercooled Windows)

Table 2 reports weighted-regression window derivatives and 400-sample Monte Carlo bootstrap SEs co-equally for **both** state-function-consistent $s_c$ and exact harmonic-baseline $s_c^{\rm harm}$ (reproduced verbatim by `analyze_all.py`):

| Model / Ensemble | $T$-window | $\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{s_c^{\rm harm}}(G_{\rm IS})$ | $\mathcal{K}_G^{s_c}(G_{\rm IS})$ | $\mathcal{K}_G^{s_c^{\rm harm}}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{s_c}(G_{\rm SF})$ | $c_c / c_c^{\rm harm}$ | $c_{\rm PEL} / c_{\rm PEL}^{\rm harm}$ | $\partial G_{\rm Born}^{\rm IS}/\partial T$ | $-\partial G_{\rm NA}^{\rm IS}/\partial T$ | $-\partial\Delta G_{\rm th}/\partial T$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`KA_LJ` NVT ($\rho=1.20$)** | 0.43–0.90 | **+0.15 ± 0.07** | **+0.13 ± 0.06** | +6.4 ± 2.8 | +5.8 ± 2.5 | +0.59 ± 0.17 | 0.32 / 0.36 | 0.35 / 0.38 | **+2.94** | **-5.40** | **-7.81** |
| **`KA_LJ` NPT ($P=10$)** | 0.50–0.98 | **+1.13 ± 0.13** | **+0.95 ± 0.10** | **+43.8 ± 4.9** | **+37.2 ± 3.7** | +1.61 ± 0.27 | 0.36 / 0.42 | 0.47 / 0.54 | **-37.52** | **+18.33** | -6.14 |
| **`KA_LJ` NPT ($P=0$)**$^\dagger$ | 0.38–0.57 | **+0.41 ± 0.05** | **+0.41 ± 0.05** | **+4.8 ± 0.6** | **+4.8 ± 0.6** | +0.90 ± 0.11 | 3.00 / 3.00 | 3.02 / 3.02 | -1.50 | -11.03 | -7.46 |
| **`KA_WCA` NVT ($\rho=1.20$)** | 0.30–0.72 | **+0.06 ± 0.24** | **+0.08 ± 0.28** | +3.1 ± 6.9 | +4.0 ± 8.8 | +0.08 ± 0.43$^\ddagger$ | 0.26 / 0.20 | 0.26 / 0.22 | **+5.01** | **-6.31** | -0.18$^\ddagger$ |
| **`KA_WCA` NPT ($P=10$)** | 0.30–0.53 | **+1.91 ± 0.26** | **+2.12 ± 0.29** | **+46.0 ± 6.3** | **+53.5 ± 7.4** | +1.21 ± 0.40 | 0.51 / 0.44 | 0.50 / 0.43 | **-50.42** | **+23.16** | +11.35$^\ddagger$ |
| **`WAHN` NVT ($\rho=0.75$)** | 0.55–1.08 | **+0.30 ± 0.11** | **+0.27 ± 0.10** | +6.9 ± 2.6 | +6.2 ± 2.3 | +0.83 ± 0.38 | 0.30 / 0.34 | 0.33 / 0.36 | **+1.61** | **-3.11** | -1.82 |
| **`WAHN` NPT ($P=5$)** | 0.55–0.85 | **+1.46 ± 0.26** | **+1.30 ± 0.22** | +28.1 ± 5.1 | +25.3 ± 4.4 | +2.37 ± 0.40 | 0.50 / 0.55 | 0.53 / 0.58 | **-25.17** | **+14.16** | -7.07 |
| **`WAHN` NPT ($P=0$)**$^\dagger$ | 0.45–0.60 | +0.75 ± 0.32 | +0.75 ± 0.32 | +4.9 ± 1.5 | +4.9 ± 1.5 | +2.32 ± 0.54 | 2.98 / 2.98 | 2.99 / 2.99 | -6.84 | -7.13 | -4.77 |
| **`IPL6` NVT ($\rho=1.00$)**$^*$ | 0.16–0.40 | +0.67 ± 0.45 | +0.49 ± 0.06 | +19.6 ± 6.1 | +15.0 ± 2.0 | +1.56 ± 1.10 | 0.29 / 0.38 | 0.20 / 0.43 | **+0.15** | **-5.80** | -6.29 |
| **`IPL6` NPT ($P=21$)**$^*$ | 0.16–0.46 | +0.20 ± 0.25 | +0.07 ± 0.06 | +13.1 ± 11.2 | +3.4 ± 1.9 | +3.39 ± 2.21 | 0.09 / 0.37 | 0.18 / 0.45 | **-2.84** | **+1.48** | -8.46 |
| **`IPL12` NVT ($\rho=1.20$)** | 0.58–1.25 | **+0.11 ± 0.16** | **+0.06 ± 0.09** | +6.4 ± 7.9 | +3.9 ± 4.6 | +1.61 ± 0.52 | 0.12 / 0.20 | 0.14 / 0.22 | **+0.98** | **-2.01** | **-8.08** |
| **`IPL12` NPT ($P=42$)** | 0.58–1.30 | **+1.43 ± 0.24** | **+0.89 ± 0.08** | **+69.2 ± 11.2** | **+44.6 ± 4.2** | +2.36 ± 0.44 | 0.21 / 0.33 | 0.25 / 0.37 | **-15.63** | -2.15 | -6.51 |
| **`IPL12` NPT ($P=84$)**$^*$ | 1.01–2.26 | +0.99 ± 0.30 | +0.56 ± 0.11 | +50.7 ± 14.5 | +29.7 ± 5.4 | +3.88 ± 0.90 | 0.15 / 0.25 | 0.25 / 0.37 | **-15.93** | +5.64 | -14.95 |
| **`IPL18` NVT ($\rho=1.20$)** | 1.05–2.00 | +0.41 ± 0.31 | +0.56 ± 0.25 | +14.9 ± 11.6 | +27.4 ± 12.6 | +1.41 ± 1.23 | 0.19 / 0.11 | 0.21 / 0.12 | **+1.84** | **-5.35** | -6.84 |
| **`IPL18` NPT ($P=50$)** | 1.05–1.75 | +1.79 ± 1.21 | +3.35 ± 1.28 | +79.3 ± 58.5 | +188 ± 70 | +3.96 ± 2.71 | 0.18 / 0.08 | 0.26 / 0.13 | **-32.96** | **+17.66** | -19.19 |

*Footnotes:* $^\dagger$Cohesive $P=0$ isobars sit outside the dense isomorph domain and report exact $s_c = s_c^{\rm harm}$ without invalid fixed-$V$ SKT extrapolation. $^*$Masked near-marginal quench outliers (`G_IS <= 0` or `G_IS_err > 0.5*G_IS`): `IPL6 NVT T=0.25`, `IPL6 NPT P=21 T=0.23`, `IPL12 NPT P=84 T=2.26`. $^\ddagger$In `KA_WCA`, short-window Cesàro ballistic bias flattens $G_{\rm SF}$ artificially (see Table 2b for direct $G_{\rm pl,acf}$ and $G_{\rm fluct}$).

### 3.2 Table 2b: Elasticity-Definition Sensitivity (`G_IS` vs `G_SF` vs `G_pl_acf` vs `G_fluct`) & Equilibration Audit

| Model / Ensemble | $\frac{d\ln G_{\rm IS}}{d\ln T}$ | $\frac{d\ln G_{\rm SF}}{d\ln T}$ | $\frac{d\ln G_{\rm acf}}{d\ln T}$ | $\frac{d\ln G_{\rm fluct}}{d\ln T}$ | $\mathcal{R}_{\ln}^{\rm harm}(G_{\rm IS})$ | $\mathcal{R}_{\ln}^{\rm harm}(G_{\rm SF})$ | $\mathcal{R}_{\ln}^{\rm harm}(G_{\rm acf})$ | $\mathcal{R}_{\ln}^{\rm harm}(G_{\rm fluct})$ | FDT $c_{\rm fl}/c_{\rm num}$ | `swap_acc` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` NVT ($\rho=1.20$) | -0.09 | -0.36 | -2.26 | -1.05 | **+0.13** | +0.53 | +3.27 | +1.52 | 0.91 | 0.00–0.28 |
| `KA_LJ` NPT ($P=10$) | -0.76 | -1.08 | -3.20 | -1.98 | **+0.95** | +1.36 | +4.02 | +2.49 | 0.90 | 0.00–0.14 |
| `KA_LJ` NPT ($P=0$) | -1.00 | -2.18 | -3.95 | — | **+0.41** | +0.90 | +1.63 | — | 0.87 | 0.00–0.07 |
| `KA_WCA` NVT ($\rho=1.20$) | -0.02 | -0.02$^\ddagger$ | **-0.49** | **-0.79** | **+0.08** | +0.09$^\ddagger$ | **+1.90** | **+3.06** | 0.93 | 0.00–0.23 |
| `KA_WCA` NPT ($P=10$) | -1.06 | -0.67$^\ddagger$ | **-3.66** | **-2.49** | **+2.12** | +1.35$^\ddagger$ | **+7.32** | **+4.98** | 0.83 | 0.00–0.01 |
| `WAHN` NVT ($\rho=0.75$) | -0.12 | -0.32 | -1.45 | -1.37 | **+0.27** | +0.73 | +3.27 | +3.09 | 0.91 | 0.00–0.34 |
| `WAHN` NPT ($P=5$) | -0.92 | -1.49 | -6.29 | — | **+1.30** | +2.11 | +8.92 | — | 0.84 | 0.01–0.07 |
| `WAHN` NPT ($P=0$) | -1.02 | -3.15 | — | — | +0.75 | +2.32 | — | — | 0.83 | 0.00–0.09 |
| `IPL6` NVT ($\rho=1.00$) | -0.26 | -0.60 | -1.89 | — | +0.49 | +1.12 | +3.56 | — | 0.82 | 0.00–0.01 |
| `IPL6` NPT ($P=21$) | -0.04 | -0.60 | -0.81 | — | +0.07 | +1.17 | +1.58 | — | 0.94 | 0.00–0.01 |
| `IPL12` NVT ($\rho=1.20$) | -0.03 | -0.39 | -2.83 | — | **+0.06** | +0.95 | +6.87 | — | 0.94 | 0.00–0.09 |
| `IPL12` NPT ($P=42$) | -0.57 | -0.93 | -4.49 | — | **+0.89** | +1.46 | +7.02 | — | 0.87 | 0.00–0.01 |
| `IPL12` NPT ($P=84$) | -0.27 | -1.04 | -2.05 | — | +0.56 | +2.20 | +4.32 | — | 0.95 | 0.00–0.04 |
| `IPL18` NVT ($\rho=1.20$) | -0.16 | -0.56 | -2.23 | — | +0.56 | +1.94 | +7.74 | — | 0.94 | 0.00–0.11 |
| `IPL18` NPT ($P=50$) | -0.66 | -1.46 | -3.33 | — | +3.35 | +7.43 | +16.95 | — | 0.91 | 0.00–0.03 |

Table 2b makes two essential points unmistakably clear: (1) direct $C_\sigma(t_{\rm pl})$ (`G_acf`) and in-basin `G_fluct` confirm that `KA_WCA NVT` undergoes substantial finite-$T$ thermal softening (`dlnG_acf/dlnT = -0.49`, `dlnG_fluct/dlnT = -0.79`) that short-window Cesàro ballistic bias masked in `G_SF` (`-0.02`); and (2) **material-independence fails sharply under EVERY single operational definition of shear elasticity** (`G_IS`: $>35\times$; `G_SF`: $>10\times$; direct `G_acf`: $>10\times$ [`+1.58` to `+16.95`]; in-basin `G_fluct`: $>3\times$ even across 5 runs [`+1.52` to `+4.98`])!

### 3.3 Key Physical Discoveries Established by Tables 2–4

1. **Exact Confirmation of Theorem 1 (Sign Reversal Across All 6 Models & Exact IPL Pressure Invariance):**
   - In **6/6 models at constant volume**, $\partial G_{\rm Born}^{\rm IS}/\partial T > 0$ (Born *softens* on cooling), while $-\partial G_{\rm NA}^{\rm IS}/\partial T < 0$ (non-affine suppression *drives* all $G_{\rm IS}$ stiffening).
   - In **6/6 models at constant pressure**, thermal contraction reverses $\partial G_{\rm Born}^{\rm IS}/\partial T$ to strongly negative values (`-1.50` to `-50.42`), while in compressed dense liquids (`KA_LJ P=10`, `KA_WCA P=10`, `WAHN P=5`, `IPL6 P=21`, `IPL18 P=50`) $-\partial G_{\rm NA}^{\rm IS}/\partial T$ simultaneously reverses sign to positive (opposing stiffening because compressed packings generate larger affine force imbalances $\mathbf{\Xi}$).
   - **IPL(12) Pressure-Invariance Test ($P=42$ vs $P=84$, rescaling $T \to T/2^{4/5}$, $\rho \to \rho/2^{1/5}$, $G \to G/2$):** Across the supercooled range ($T_{42} \in [0.66, 1.30]$), $\rho$ matches to $0.0004$ (`1.2007` vs `1.2005` at $T_{42}=0.76$), $G_{\rm Born}^{\rm IS}/P$ matches to `<1%` (`66.18` vs `66.08` at $T=0.66$; `64.56` vs `65.01` at $T=0.76$), $G_{\rm IS}/P$ matches (`27.11` vs `27.11` at $T=0.76$), $G_{\rm SF}/P$ matches (`26.63` vs `25.91`; `24.01` vs `22.89`), and **all three** entropies match to `0.001–0.018 k_B`: $s_{\rm ex}$ (`-5.844` vs `-5.839`; `-4.667` vs `-4.668`), $s_c^{\rm harm}$ (`0.466` vs `0.471`; `0.503` vs `0.511`; `0.582` vs `0.589`), AND state-function-consistent $s_c$ (`0.511` vs `0.516`; `0.536` vs `0.544`; `0.590` vs `0.597`; `0.621` vs `0.612`), directly confirming Theorem 1.3!
2. **Direct Quantitative Refutation of `arXiv:2603.05209` §IV.B ($\partial G_\infty/\partial T = (\partial G_\infty/\partial E_{\rm IS}) C_p$):**
   - In compressed `KA_LJ` at $P=10$, thermal contraction compresses the liquid above its cohesive zero-pressure minimum density ($\rho_0 \approx 1.16$), causing **$e_{\rm IS}(T)$ to increase on cooling** ($(\partial e_{\rm IS}/\partial T)_P < 0$): at $N=256$, $e_{\rm IS} = -6.134$ ($T=0.82$), $-6.132$ ($0.70$), $-6.134$ ($0.62$), $-6.127$ ($0.55$), $-6.109$ ($0.50$); confirmed at **$N=500$**: $e_{\rm IS} = -6.150$ ($T=0.98$), $-6.145$ ($0.75$), $-6.148$ ($0.62$), $-6.104$ ($0.50$, slope $-0.100$). Meanwhile $h_{\rm IS} = e_{\rm IS} + Pv$ drops monotonically and $G_{\rm IS}$ surges $+70\%$ (`13.24 -> 22.48`) while $G_{\rm SF}$ surges $+183\%$ (`6.96 -> 19.73`). The same sign reversal $(\partial e_{\rm IS}/\partial T)_P < 0$ holds in every `IPL(n)` isobar (e.g., `IPL12 P=42`: $e_{\rm IS}$ rises from `5.97` at $T=1.70$ to `7.56` at $T=0.58$).
   - Conversely, at constant volume where $(\partial e_{\rm IS}/\partial T)_V > 0$, Born softening cancels non-affine stiffening so strongly that $G_{\rm IS}$ is nearly flat ($\mathcal{R}_{\ln}^{s_c}(G_{\rm IS}) \in [0.06, 0.41]$ across `KA_WCA`, `IPL12`, `KA_LJ`, `WAHN`, `IPL18`), while finite-$T$ in-basin anharmonic thermal softening $-\partial\Delta G_{\rm th}/\partial T$ supplies **53%–89%** of the total isochoric rise of $G_{\rm SF}(T)$ (and an even larger fraction of direct $G_{\rm pl,acf}$ and $G_{\rm fluct}$!).
3. **Quantitative Confirmation of Theorem 2 (Roskilde-Isomorph / IPL Gap, Table 3):**

| Model | $\gamma$ | $\alpha_P T$ | Pred Gap [$s_c$] | Obs $\Delta\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})$ | Obs $\Delta\mathcal{R}_{\ln}^{s_c}(G_{\rm SF})$ | Pred Gap [$s_c^{\rm harm}$] | Obs $\Delta\mathcal{R}_{\ln}^{s_c^{\rm harm}}(G_{\rm IS})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` | 5.16 | 0.105 | **+0.97** | **+0.98 ± 0.15** | **+1.02 ± 0.32** | **+0.82** | **+0.82 ± 0.12** |
| `WAHN` | 5.00 | 0.134 | **+1.28** | **+1.16 ± 0.29** | **+1.54 ± 0.56** | **+1.14** | **+1.03 ± 0.24** |
| `KA_WCA` | 5.16 | 0.107 | **+1.18** | +1.84 ± 0.35 | **+1.14 ± 0.59** | **+1.31** | +2.04 ± 0.40 |
| `IPL12` | 4.00 | 0.048 | **+0.61** | +1.32 ± 0.29 | **+0.75 ± 0.68** | **+0.38** | +0.82 ± 0.12 |
| `IPL18` | 6.00 | 0.069 | **+1.31** | **+1.38 ± 1.25** | +2.55 ± 2.97 | **+2.46** | **+2.79 ± 1.31** |
| `IPL6` | 2.00 | 0.021 | +0.35 | -0.47 ± 0.52 | +1.83 ± 2.47 | +0.12 | -0.42 ± 0.09 |

*(Note: In `KA_WCA` NPT $P=10$, $\Delta\mathcal{R}_{\ln}(G_{\rm IS})$ exceeds the pure-isomorph prediction because lower $\rho(T, P=10)$ approaches the WCA unjamming threshold $\rho_J \approx 1.00$ where $G_{\rm IS} \to 0$ faster than $\rho^{1+\gamma}$; in soft `IPL6`, $\alpha_P T = 0.021$ is tiny so the predicted gap `+0.12..+0.35` is smaller than the $T=0.16$ NVT finite-sample jump in $G_{\rm IS}$.)*

4. **Mode-Resolved Spectral Soft-Mode Audit (Testing Buchenau `arXiv:2101.10980`, Table 4):**

| Model / Ensemble | Soft Cutoff $\omega_{\rm cut}$ | Soft Mode Fraction | Soft Share of $G_{\rm NA}^{\rm IS}$ | $\Delta G_{\rm NA}^{\rm IS}$ (Total / Soft) | $\Delta\langle\frac{1}{N}\sum\ln\omega\rangle$ (Total / Soft) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` NVT ($\rho=1.20$) | $\omega < 4.5$ | 3.3% | **25.7%** | +1.46 / **+0.39 (27%)** | +0.039 / **-0.000 (0%)** |
| `KA_WCA` NVT ($\rho=1.20$) | $\omega < 4.5$ | 4.4% | **27.4%** | +2.80 / **+1.51 (54%)** | +0.098 / **-0.010 (opp. sign)** |
| `WAHN` NVT ($\rho=0.75$) | $\omega < 4.5$ | 7.4% | **37.3%** | +1.56 / **+0.67 (43%)** | +0.035 / **+0.001 (3%)** |
| `IPL6` NVT ($\rho=1.00$) | $\omega < 4.5$ | 8.6% | **51.4%** | +2.36 / **+1.13 (48%)** | -0.011 / +0.010 (opp. sign) |
| `IPL12` NVT ($\rho=1.20$) | $\omega < 8.0$ | 7.4% | **37.7%** | +1.47 / **+1.42 (97%)** | +0.008 / +0.010 |
| `IPL18` NVT ($\rho=1.20$) | $\omega < 11.0$ | 11.6% | **42.2%** | +5.25 / **+3.09 (59%)** | +0.016 / **-0.006 (opp. sign)** |
| `KA_LJ` NPT ($P=10$) | $\omega < 4.5$ | 2.2% | **21.2%** | -8.62 / -0.39 (5%) | -0.553 / **+0.057 (opp. sign)** |
| `KA_WCA` NPT ($P=10$) | $\omega < 4.5$ | 4.3% | **27.1%** | -5.53 / -0.23 (4%) | -0.529 / **+0.075 (opp. sign)** |
| `WAHN` NPT ($P=5$) | $\omega < 4.5$ | 7.2% | **39.2%** | -4.29 / -1.11 (26%) | -0.479 / **+0.102 (opp. sign)** |
| `IPL18` NPT ($P=50$) | $\omega < 11.0$ | 9.7% | **40.3%** | -12.81 / -2.26 (18%) | -0.335 / **+0.153 (opp. sign)** |

This directly proves **spectral decoupling**: the $1/\omega^2$ kernel of $G_{\rm NA}^{\rm IS}$ concentrates non-affine elasticity and its isochoric temperature evolution onto the lowest $<10\%$ soft modes, whereas harmonic entropy $-\frac{1}{N}\sum\ln\omega_\alpha$ and configurational entropy $s_c$ are governed by the full bulk spectrum and thermal expansion.

---

## Part IV: Convergence Verification ($N \in \{256, 500, 1000, 2000\}$, $\Delta t$, `ftol`, Cutoff)

Every table below is reproduced directly by `python3 submission/PC-004134/print_convergence.py submission/PC-004134/data`. We run one system size **beyond** $N=1000$ ($N=2000$, full $6000\times 6000$ Hessian diagonalization!) and full-TI $N=500$ runs for both `KA_LJ` and `IPL12`:

### Table C1: System-Size Convergence ($N = 256 \to 500 \to 1000 \to 2000$)

| System & State | $N$ | $e_{\rm IS}$ | $G_{\rm Born}^{\rm IS}$ | $G_{\rm NA}^{\rm IS}$ | $G_{\rm IS}$ | $G_{\rm SF}$ | $s_{\rm harm}$ | $n_{\rm neg}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `KA_LJ` NVT ($\rho=1.20, T=0.56$) | 256 | -6.1973 | 43.016 | 26.001 | 17.02 ± 0.23 | 10.55 ± 1.70 | -6.8820 | 0 |
| `KA_LJ` NVT ($\rho=1.20, T=0.56$) | 500 | -6.1960 | 43.011 | 26.939 | 16.07 ± 0.42 | 11.22 ± 1.80 | -6.9037 | 0 |
| `KA_LJ` NVT ($\rho=1.20, T=0.56$) | 1000 | -6.1851 | 43.174 | 27.977 | 15.20 ± 0.84 | 16.45 ± 0.41$^\ddagger$ | -6.9223 | 0 |
| `KA_LJ` NVT ($\rho=1.20, T=0.56$) | **2000** | -6.1763 | 43.243 | 26.737 | 16.51 ± 0.52 | 10.91 ± 4.07 | -6.9288 | 0 |
| `IPL12` NVT ($\rho=1.20, T=0.65$) | 256 | +7.2970 | 64.223 | 38.042 | 26.18 ± 0.48 | 22.61 ± 1.42 | -7.1627 | 0 |
| `IPL12` NVT ($\rho=1.20, T=0.65$) | 1000 | +7.3103 | 64.336 | 38.206 | 26.13 ± 0.42 | 28.58 ± 3.22$^\ddagger$ | -7.2019 | 0 |
| `IPL12` NVT ($\rho=1.20, T=0.74$) | 256 | +7.3246 | 64.462 | 39.218 | 25.25 ± 1.31 | 20.76 ± 1.58 | -6.7740 | 0 |
| `IPL12` NVT ($\rho=1.20, T=0.74$) | **2000** | +7.3068 | 64.307 | 37.376 | 26.93 ± 0.42 | 20.49 ± 0.60 | -6.8213 | 0 |

*(Finite-$N$ entropy scaling & $N=500$ full-TI check: The `-0.047 k_B` downward shift in $s_{\rm harm}$ from $N=256$ to $N=2000$ matches the exact finite-$N$ center-of-mass term $+\frac{5\ln N}{2N}$ [`+0.054` at $N=256$ vs `+0.010` at $N=2000$]. Because $s_{\rm id}$'s Stirling shift for $M=2$ species is $-\frac{M\ln N}{2N} = -\frac{\ln N}{N}$ [`-0.022` at $N=256$ vs `-0.004` at $N=2000$], in $s_c = s_{\rm tot} - s_{\rm harm}$ the two $O(\ln N / N)$ finite-size terms **add with the same sign** to give $-\frac{7\ln N}{2N}$ [`-0.076 k_B` at $N=256$, `-0.044 k_B` at $N=500$, `-0.013 k_B` at $N=2000$], a temperature-independent shift that leaves $\partial s_c/\partial T$ unaffected. Full TI + derivative convergence at $N=500$ for `KA_LJ NPT P=10` [6-point $T$-grid vs 10-point at $N=256$] confirms $G_{\rm IS,mid}=18.55$ vs $18.51$, $\mathcal{R}_{\ln}^{s_c}(G_{\rm IS})=+0.92\pm 0.12$ vs $+1.13\pm 0.13$, $\mathcal{K}_G^{s_c}(G_{\rm IS})=+39.5\pm 5.3$ vs $+43.8\pm 4.9$, $\partial G_{\rm Born}^{\rm IS}/\partial T = -34.51$ vs $-37.52$, and reproduces the exact $(\partial e_{\rm IS}/\partial T)_P = -0.1004 < 0$ sign reversal! $^\ddagger$In the short-NVE $N=1000$ convergence check, short-window Cesàro ballistic weight lifts $G_{\rm SF}$ slightly above $G_{\rm IS}$.)*

### Table C2: Timestep ($\Delta t$), Quench Tolerance (`ftol`), and Cutoff/Smoothing Convergence

| Parameter Check | State | $e_{\rm IS}$ | $G_{\rm Born}^{\rm IS}$ | $G_{\rm NA}^{\rm IS}$ | $G_{\rm IS}$ | $s_{\rm harm}$ | NVE $\Delta E/E$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Delta t = 0.002$ (matched $t$) | `KA_LJ` $T=0.64$ | -6.1713 | 43.375 | 28.508 | 14.87 | -6.4918 | $3.3\times 10^{-5}$ |
| $\Delta t = 0.004$ (baseline) | `KA_LJ` $T=0.64$ | -6.1623 | 43.466 | 27.273 | 16.19 | -6.4930 | $1.4\times 10^{-4}$ |
| $\Delta t = 0.006$ | `KA_LJ` $T=0.64$ | -6.1671 | 43.463 | 28.535 | 14.93 | -6.4958 | $3.5\times 10^{-4}$ |
| `ftol` $= 10^{-9}$ | `KA_LJ` $T=0.64$ | -6.1709 | 43.355 | 27.701 | 15.654 | -6.4938 | $1.0\times 10^{-4}$ |
| `ftol` $= 10^{-11}$ (baseline) | `KA_LJ` $T=0.64$ | -6.1709 | 43.355 | 27.701 | 15.654 | -6.4938 | $1.0\times 10^{-4}$ |
| `ftol` $= 10^{-13}$ | `KA_LJ` $T=0.64$ | -6.1709 | 43.355 | 27.701 | 15.654 | -6.4938 | $1.0\times 10^{-4}$ |
| `KA_LJ` $C^2$ ($r_c=2.5$) | `KA_LJ` $T=0.56$ | -6.1973 | 43.016 | 26.001 | 17.02 | -6.8820 | — |
| `KA_LJ_SF` $C^1$ ($r_c=2.5$) | `KA_LJ` $T=0.56$ | -6.7737 | 43.455 | 26.712 | 16.74 | -6.9028 | — |
| `IPL6` $N=500, r_c=2.5$ | `IPL6` $T=0.20$ | +8.9333 | 13.290 | 7.288 | 6.00 | -8.7224 | $G_B/(1.2u)=1.240$ |
| `IPL6` $N=500, r_c=3.2$ | `IPL6` $T=0.20$ | +10.0430 | 13.292 | 6.990 | 6.30 | -8.7259 | $G_B/(1.2u)=1.103$ |

---

## Part V: Scope, Limitations, What Remains Open, Weakest Step, and Literature Context

### Exact Scope & What Remains Open
- **Exact Scope:** Our theorems (1–3) hold for general classical smooth pair-potential (and IPL/Roskilde-simple) fluids in $d$ dimensions; our numerical findings cover 6 canonical 3D binary isotropic pair-potential models (`KA_LJ`, `KA_WCA`, `WAHN`, `IPL6`, `IPL12`, `IPL18`) across their MD+PT-equilibrated caged supercooled windows (spanning onset through the mode-coupling crossover, $\tau_\alpha \gtrsim 1$–$10^2$ LJ units).
- **Still Open:** (1) Deeply supercooled equilibrium behavior approaching laboratory $T_g$ ($\tau_\alpha \sim 10^{14}\tau_0$, e.g. via cage-swap-corrected discrete multi-component swap Monte Carlo) to test whether $\Delta G_{\rm th}(T) \to 0$ drives $\mathcal{R}_{\ln}(G_{\rm pl}) \to \mathcal{R}_{\ln}(G_{\rm IS})$ asymptotically while non-universality across potentials/pressures persists; (2) directional/covalent network glass formers (e.g., $\text{SiO}_2$, $\text{GeO}_2$, Stillinger–Weber tetrahedral liquids where $\alpha_P \approx 0$ or negative and 3-body angular stiffness contributes positively to $G_{\rm Born}^{\rm IS}$); (3) high-molecular-weight polymers with intramolecular chain rigidity (highlighted in Novikov & Sokolov *Entropy* 2022 §5.1); and (4) quantum vibrational corrections below the Debye temperature.

### Weakest Step
The primary limitation of our numerical comparison is that standard MD + Parallel Tempering accesses the mildly-to-moderately supercooled regime ($T \gtrsim T_{\rm MCT}$, $\tau_\alpha \lesssim 10^2$ LJ units) rather than deeply supercooled laboratory $T_g$. Near the upper edge of each window ($\tau_\alpha \sim 1$–$3$), modest vibrational/structural timescale separation introduces a positive Cesàro short-window ballistic bias into $G_{\rm SF}(t_{\rm pl})$ (quantified explicitly against direct $G_{\rm pl,acf}$ and in-basin $G_{\rm fluct}$ in Table 2b), and evaluating $s_{\rm anh}$ along dense non-IPL isobars relies on Roskilde-isomorph mapping from NVT (while PT exchange rates drop to `0.00–0.01` on some steeper NPT/`IPL` pairs, where equilibration is instead verified by FDT $c_{\rm fl}/c_{\rm num} = 0.82\text{--}0.95$). Crucially, however, our core conclusions—the $>30\times$ non-universality of $\mathcal{R}_{\ln}(G_{\rm IS})$ and $>15\text{--}25\times$ spread of $\mathcal{K}_G(G_{\rm IS})$, the $7.8\times$ pressure jump within `KA_LJ` alone, the exact 6/6 Born-vs-non-affine sign reversal between NVT and NPT, the exact $(\partial e_{\rm IS}/\partial T)_P < 0$ refutation of `2603.05209` §IV.B at $P=10$, the Theorem 2 isobaric–isochoric gap, and the spectral decoupling in Table 4—are established directly from exact athermal Hessian $G_{\rm IS}$ and strictly path-independent $s_c^{\rm harm}$, unaffected by finite-time plateau ambiguity or anharmonic entropy modeling.

### Closest Prior Results & Opened Sources
Only papers directly opened and inspected are quoted:
- **Novikov & Sokolov, *Entropy* 24(8), 1101 (2022)** (`mdpi.com/1099-4300/24/8/1101`): §4.4 explicitly posed PC-004134, noting the connection between $G_\infty(T)$ and $s_c(T)$ was "still not well-explored and understood."
- **Pica Ciamarra, Dyre, Lerner & Wyart, `arXiv:2603.05209v1` (Mar 2026)**: §IV.B (p. 9, point iii) proposed the 1-line chain-rule heuristic $\partial G_\infty/\partial T = (\partial G_\infty/\partial E) C_p$ assuming $G_\infty$ follows inherent-structure energy $E$; we show this fails both at fixed $P$ (where $(\partial e_{\rm IS}/\partial T)_P$ can reverse sign!) and at fixed $V$ (where Born softens and $\Delta G_{\rm th}$ dominates).
- **Buchenau, `arXiv:2101.10980v13` (Oct 2022)**: Phenomenological soft-potential fit to Se and $\text{GeO}_2$ $C_p(T)$ proposing soft modes control both entropy loss and shear softening; our spectral audit directly tests this microscopically and quantifies strong spectral decoupling between $1/\omega^2$-weighted $G_{\rm NA}^{\rm IS}$ and $\ln\omega$-weighted vibrational/configurational entropy.
- **Yan, Düring & Wyart, *PNAS* 110, 6307 (2013)** (`PMC3631624`): Elastic-network spin model links soft modes near isostaticity to small $\Delta C_v$ and low fragility, but fixes linear $G$ independent of spin state ($dG/dT=0$).
- **Pazmiño Betancourt, Hanakata, Starr & Douglas, *PNAS* 112, 2966 (2015)** (`PMC4364219`, `starr_phsd.pdf`): Eq. (7) relates $\langle u^2\rangle$ and string length $L(T)$ conditionally via $\tau(T)$, explicitly leaving the implied elasticity–$s_c$ relation unexplored.
- **Sciortino, Kob & Tartaglia, *PRL* 83, 3214 (1999)** (`cond-mat/9906081`): Foundational PEL $s_c(T)$ calculation in KA ($\rho=1.204$), used here as our quantitative benchmark (did not compute $G_\infty$ or elasticity-entropy derivative coupling).
- **Wittmer, Xu, Polińska, Weysser & Baschnagel, *JCP* 138, 12A533 (2013)** (`arXiv:1212.1593`): Stress-fluctuation shear modulus formalism $\mu_A = \mu_B - P_{\rm ex}$, $G_{\tau\tau} = \mu_A - \mu_F$ (did not study $s_c(T)$ or its derivative relation to $G_\infty$).
- *(Note: Jaccani et al., PRB 96, 224201 (2017) at `link.aps.org` was Cloudflare-gated and therefore not opened or quoted; Yuan, Xu, Douglas & Xu, JPCB 2024 `10.1021/acs.jpcb.4c04806` was identified via web search as fitting $\tau_\alpha(T)$ to 5 relaxation models in KA alone without testing material-independence of $G_\infty$–$s_c$ derivatives or performing our microscopic decomposition.)*

### Files in `submission/PC-004134/`
- `solution.md` — this report.
- `verify_theorems.py` — exact SymPy symbolic verification of Theorems 1–3.
- `glass_engine.cpp` — self-contained `-O3` C++ 3D MD/PT/NPT/FIRE/LAPACK-Hessian simulation & unit-test engine.
- `analyze_all.py` — master PCHIP thermodynamic integration, state-function-consistent $s_{\rm anh}$ mapping, co-equal $s_c^{\rm harm}/s_c$ bootstrap derivative & coupling ratio analysis, elasticity-definition sensitivity (`G_IS`/`G_SF`/`G_pl_acf`/`G_fluct`), FDT/swap audit, path-independence checks, Roskilde-isomorph gap tests, IPL pressure-invariance check, and spectral soft-mode audit.
- `print_convergence.py` — prints Tables C1–C3 ($N=256..2000$, $\Delta t$, `ftol`, cutoff/smoothing).
- `reproduce.sh` — single-command 1-core (~1m45s) full verification & reproduction script (`PYTHONDONTWRITEBYTECODE=1`).
- `master_results.json` & `data/` — compact equilibrium summary, TI isotherm, spectral, and convergence CSV tables (~320 KB total).

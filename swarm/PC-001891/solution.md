# Quantitative Predictions for Specific Heat and Four-Point Dynamic Susceptibility in 3D Frustration-Limited Domain Models

**Problem ID:** PC-001891  
**Verdict:** `partial` (quantitative analytical predictions and converged 3D lattice Monte Carlo tests for coarse-grained/spin realizations of FLD theory versus continuous and weakly first-order unfrustrated ordering; off-lattice 3D molecular liquids with icosahedral vs. crystal-like local order and constant-pressure $c_p(T)$ remain open.)

---

## 1. Executive Summary and Discriminating Observables

Berthier and Biroli (*Rev. Mod. Phys.* **83**, 587 (2011), [arXiv:1011.2578](https://arxiv.org/abs/1011.2578), Sec. IV.F) point out that testing frustration-limited domain (FLD) theory requires quantitative, testable predictions for thermodynamic observables (such as specific heat) and dynamic correlations (such as the four-point dynamic susceptibility $\chi_4(t)$). Here we derive and numerically test those predictions across **three concrete 3D levels**, keeping every model's assumptions strictly separate:

1. **Level 1 — Phenomenological 3D TKV FLD mosaic model** (Tarjus, Kivelson, Nussinov, & Viot, *J. Phys.: Condens. Matter* **17**, R1143 (2005), [arXiv:cond-mat/0509127](https://arxiv.org/abs/cond-mat/0509127), Eqs. (30)–(38)): exact domain-ensemble quadrature (and Laplace asymptotics with a crucial $\beta_{\rm KWW}^2$ polydispersity factor) for excess specific heat $c_{\rm exc}(T,K)$, $\chi_4^{\rm coop}(t)$, $\chi_4^{\rm therm}(t) = T^2 \chi_T(t)^2 / c_{\rm tot}(T)$, and the Berthier–Biroli ratio $\mathcal{R} = \chi_4^{\rm therm} / \chi_4^{NVT}$, contrasting the KKT (1995) ansatz against physical 3D Coulomb strain $s = K m^2$ and against RFOT mosaic scaling.
2. **Level 2 — Exact 3D Coulomb-frustrated $O(N\!\to\!\infty)$ spherical model** (Model A overdamped Langevin dynamics, inverse lattice Laplacian $\hat v(\mathbf{k}) = 4\pi/\hat k^2$): closed-form universal avoided-criticality scaling functions $\Phi_c(x)$, $\Phi_4(x)$, and $\tilde\Delta(x)$ around $T_c^0$, exact canonical (conditional) vs. radial-rescaled vs. unconstrained $\chi_4(t)$, exact scaling exponents contrasting $Q=0$ vs. $Q>0$, plus an exact algebraic reduction of the Brazovskii (1975) Hartree coexistence equations yielding $Q$-independent $T_{DO}^+$ predictions for $\chi_4^{\rm G}$ and $c_v$.
3. **Level 3 — Converged 3D lattice Monte Carlo** (151 runs; inverse-Laplacian and Ewald Coulomb; exact $M=0$ global pair swap plus $Q=0$ single-spin control): Coulomb-frustrated 3D Ising ($q=2$, $L=8,12,16,20$) and 5-state clock ($q=5$, $L=10,15$) models, tested directly against **two unfrustrated baselines**: continuous $Q=0$ 3D Ising ($L=12,16,20,24$, both `swap` and `single`) and weakly first-order 3D 3-state Potts ($L=12,16,20,24,32$).

### Summary Comparison: Can $c_v(T)$ and $\chi_4(t)$ Distinguish FLD from Crystal-Like / Unfrustrated Ordering?

| Mechanism | Specific heat $c_v(T)$ | Static structure peak $S(\mathbf{k})$ | Mode decay $C_{\mathbf{k}_{\rm pk}}(t)$ | $\chi_4^\star$ scaling | Berthier–Biroli ratio $\mathcal{R}$ |
|---|---|---|---|---|---|
| **RFOT mosaic** ($s_c \sim T-T_K$, $\theta=2,\psi=2$) | Jump/rise toward $T_K$ | No diverging Bragg peak | Non-exponential | $\chi_4^{\rm coop}\!\sim\!(\ln\tau)^{3/2}$; $\chi_4^{\rm therm}\!\sim\!(\ln\tau)^3$ | $\mathcal{R}\!\to\!1$ rapidly ($0.72\!\to\!0.997$) |
| **TKV FLD mosaic — KKT** ($\nu=2/3,\psi=8/3$) | Rounded peak near $T_1$; $c_{\rm fluct}>0$ | Finite $k_0$; modulated $G_2(r)$ | Assumed domain-exponential ($\beta_{\rm KWW}\!=\!0.20\text{--}0.70$) | $\chi_4^{\rm coop}\!\sim\!(\ln\tau)^{3/4}$; $\chi_4^{\rm therm}\!\sim\!c_{\rm tot}^{-1}(\ln\tau)^{5/4}$ | $\mathcal{R}\!\approx\!0.36\text{--}0.59$ (grows as $T\downarrow, K\downarrow$) |
| **TKV FLD mosaic — Coulomb** ($\nu=0.6301,\eta=0.0363$) | Dome near $T_1$; $c_{\rm fluct}<0$ near $T_1$ | Finite $k_0$; modulated $G_2(r)$ | Non-exponential ($\beta_{\rm KWW}\!=\!0.38\text{--}0.69$) | $\chi_4^{\rm coop}\!\sim\!(\ln\tau)^{0.365}$; $\chi_4^{\rm therm}\!\sim\!c_{\rm tot}^{-1}(\ln\tau)^{0.799}$ | $\mathcal{R}\!\approx\!0.34\text{--}0.45$ (grows as $T\downarrow, K\downarrow$) |
| **3D Coulomb $O(N\!\to\!\infty)$** (exact) | Smooth crossover $(1/2-c_v)\propto Q^{1/4}\Phi_c(x)$; no peak | Shell $k_0=(4\pi Q)^{1/4}$ | Pure exp. $\exp(-\Gamma G_k^{-1} t)$ | $\chi_4^{\rm G}(\infty)\propto Q^{1/2}\tau^{3/2}$ (shell) | $\mathcal{R}_{\rm stat}\propto Q^{-1/2}\tau^{-3/2}\!\to\!0$ |
| **3D Coulomb-Ising / clock MC** ($q=2,5$) | Weakly rounded ($c_v^{\max}\approx 0.40\text{--}0.70$ at $Q\ge 0.02$; $1.01$ at $Q=0.005$) | Shell $k_{\rm pk}\!\approx\!(4\pi Q)^{1/4}$; $G_2$ zero at $\approx\pi/k_{\rm pk}$ | **Pure exp.** (series means $\beta_{k_{\rm pk}}=0.96\text{--}1.05$, $\beta_C=0.22\text{--}0.52$) | $\chi_4^{(Q)}\!\to\!\chi_{4,\infty}^{(Q)}\!\sim\!S_{\max}^{0.88\text{--}1.12}$ ($q=2$); $0.67\text{--}0.92$ ($q=5$) | $\mathcal{R}_Q(t_{\rm pk}^Q)\!\le\!0.02$ at slow peak ($\mathcal{R}_P\!=\!0.30\text{--}0.62$ at short time) |
| **Unfrustrated $Q=0$ 3D Ising** (`swap` & `single`) | Diverging/growing toward $T_c^0=4.5115$ (`single` $c_v=1.191$ at $T=4.55$) | $k=0$ (`single`) / $2\pi/L$ (`swap`); $G_2>0$ | Pure exp. ($\beta_{k_{\rm pk}}=0.98\text{--}1.02$) | $\chi_{4,\infty}^{(Q)}\!\sim\!S_{\max}^{0.522\text{--}0.526}$ (exact $0.500$) | $\mathcal{R}_P\!=\!0.55\text{--}0.74$; $\mathcal{R}_Q(t_{\rm pk}^Q)\!\le\!0.015$ |
| **Unfrustrated 3D 3-state Potts** (weakly 1st-order) | Sharp rise toward latent-heat peak ($c_v=1.59$ at $L=32$, $2.28$ at $L=24$, $T=1.825$) | $k=0$ ($\chi_0=108\text{--}134$) | N/A ($k=0$ order) | $\chi_4^{(P)}\!\to\!1.36\text{--}1.97$; $\chi_4^{(Q)}\!\to\!2.76\text{--}4.11$ | **$\mathcal{R}_P\!=\!0.72\text{--}0.80$, $\mathcal{R}_Q\!=\!0.37\text{--}0.47$** |

**Key answer to the discriminating-power question:** In 3D, a *single* observable ($c_v(T)$ alone, or $\chi_4^\star(T)$ alone, or stretching of real-space $C(t)$ alone) **does not** uniquely identify FLD domains. However, the **joint signature** of (i) peak location of $S(\mathbf{k})$ ($k_0 \simeq (4\pi Q)^{1/4}$ with oscillatory $G_2(r)$ crossing zero near $\pi/k_0$, vs. $k=0$ positive $G_2$), (ii) the **susceptibility–structure-factor exponent** $d\ln\chi_{4,\infty}^{(Q)}/d\ln S_{\max}$ ($\approx 0.9\text{--}1.1$ in finite-$Q$ Coulomb Ising, crossing over to $3/2$ as $Q\to 0$, vs. $\approx 0.50$ at $Q=0$), (iii) **mode-resolved exponentiality** $C_{k_{\rm pk}}(t)$ ($\beta_{k_{\rm pk}}\approx 1$ distinguishes Brazovskii/Gaussian avoided criticality from activated FLD mosaic dynamics), and (iv) the **Berthier–Biroli ratio $\mathcal{R}$ together with $c_v(T)$** (large rising $\mathcal{R}_P,\mathcal{R}_Q$ and surging $c_v$ in weakly first-order crystal-like Potts; moderate growing $\mathcal{R}\approx 0.35\text{--}0.60$ in activated FLD; $\mathcal{R}_Q \to 0$ at the slow peak in Coulomb-frustrated spin models) cleanly separates all four mechanisms.

---

## 2. Level 1: Phenomenological 3D TKV FLD Mosaic Theory

From Tarjus et al. ([arXiv:cond-mat/0509127](https://arxiv.org/abs/cond-mat/0509127), Eqs. (30)–(31), (36)–(38)), the free-energy density of a domain of linear size $L$ below the avoided critical temperature $T^*$ (setting $T^* = a = \tau_\infty = 1$, $E_\infty = 0$, $t \equiv 1 - T/T^* > 0$) is
$$\Phi(L, T) = \frac{\sigma(T)}{L} - \phi(T) + s(T) L^2, \qquad L^*(T) = \left(\frac{\sigma}{2s}\right)^{1/3}, \qquad \Phi_*(T) = \frac{3}{2}(2 s \sigma^2)^{1/3} - \phi(T).$$
The mosaic domain-size distribution and collective barrier take the scaled forms ($x = L/L^*$, $\gamma(T) = B_0 \sigma L^{*2}/T$, $m_{\rm sh} = 0$, $\kappa = 1$ in the canonical unshifted case):
$$\rho(x, T) \propto \exp\!\left[-\gamma(T)\left(\kappa x^2 - \tfrac{3}{2} x^3 + \tfrac{1}{2} x^5\right)\right], \qquad \frac{\Delta E(x, T)}{T} = b\gamma(T) x^2,$$
with volume-weighted relaxation $f_\alpha(t) = \int_0^\infty dx\, w_v(x)\, e^{-t/\tau(x)}$, $w_v(x) = x^3 \rho(x)/\langle x^3\rangle$. *(Weighting note: [cond-mat/0509127](https://arxiv.org/abs/cond-mat/0509127) Eq. (38) writes the surface-like measure $L^2 \rho(L,T)\,dL$, whereas `level1_fld_mosaic.py` uses volume weighting $x^3 \rho(x)\,dx$ so that $f_\alpha(t)$ matches the volume-normalized single-spin correlator and $\chi_4^{\rm coop}(t)$ normalization; switching from $x^3$ to $x^2$ shifts $\chi_4^{\rm therm}$ by $\sim 20\%$ and $\mathcal{R}$ by $\sim 0.05$, e.g., $0.438 \to 0.381$ at KKT $K=0.05, T/T^*=0.65$, leaving all trends and asymptotic exponents unchanged.)*

### 2.1 Excess Specific Heat and KKT vs. Coulomb-Strain Discrepancy

With 3D hyperscaling $\sigma \sim \xi_0^{-2} \sim t^{2\nu}$ and $\phi \sim \xi_0^{-3} \sim t^{3\nu} = t^{2-\alpha}$:

- **KKT (1995) ansatz** (reviewed in [cond-mat/0509127](https://arxiv.org/abs/cond-mat/0509127), Sec. 5.1): $L^* = K^{-1/2} t^\nu$, so $\Delta E^* = \sigma L^{*2} \propto K^{-1} t^{4\nu}$ ($\psi = 4\nu = 8/3$ for $\nu = 2/3$). Self-consistency with $L^* = (\sigma/2s)^{1/3}$ requires $s = \sigma/(2L^{*3}) \propto K^{3/2} t^{-\nu}$, giving a frustration free-energy penalty $\delta\Phi = \frac{3}{2}\sigma/L^* \propto K^{1/2} t^\nu$. Because $p = \nu = 2/3 < 1$, $-T\partial_T^2(+\delta\Phi) > 0$ (frustration *enhances* $c_{\rm bulk}$ near $T^*$).
- **Physical 3D Coulomb strain**: For a uniform order parameter $m \sim t^\beta = t^{(1+\eta)\nu/2}$ (3D hyperscaling $2\beta + \gamma = d\nu$), the Coulomb energy of a domain of size $L$ scales as $K m^2 L^5$, so $s = K m^2 = K t^{(1+\eta)\nu}$. Minimizing $\Phi$ yields
  $$L^*(T, K) \propto K^{-1/3} t^{(1-\eta)\nu/3}, \qquad \Delta E^*(T, K) \propto K^{-2/3} t^{(8-2\eta)\nu/3}, \qquad \delta\Phi \propto K^{1/3} t^{(5+\eta)\nu/3}.$$
  Balancing $\delta\Phi \sim \phi \sim t^{3\nu}$ yields the crossover scale $t_K \sim K^{1/[(4-\eta)\nu]}$, which matches the exact RG scaling dimension $[Q] = d + 2 - 2\Delta_\phi = 4 - \eta$ of the Coulomb operator $\phi(-\nabla^2)^{-1}\phi$ at the 3D Wilson–Fisher fixed point ($\phi_Q = (4-\eta)\nu$; $1/\phi_Q = 0.400$ for 3D Ising, $0.500$ mean field, $0.250$ spherical). For 3D Ising ($\nu=0.6301, \eta=0.0363$), $\psi_C = 1.665$ (distinct from $8/3$), and $p = (5+\eta)\nu/3 = 1.058 > 1$, so frustration *suppresses* $c_{\rm bulk}$ below the unfrustrated curve.

Including domain-size fluctuations $f_{\rm fluct}(T) = -T \ln(L^* Z_{\rm dom}) / (L^{*3}\langle x^3\rangle)$ produces $c_{\rm exc} = c_{\rm bulk} + c_{\rm fluct}$ ($c_{\rm tot} = c_{\rm bg} + c_{\rm exc}$, $c_{\rm bg}=1.5$).

### 2.2 Four-Point Susceptibility $\chi_4(t)$ and Berthier–Biroli Ratio

For independent domains of volume $v(L)=L^3$ that switch as Poisson events with persistence $p_L(t) = e^{-t/\tau(L)}$ (so $\text{Var}[c_d(t)] = p_L(1-p_L)$), the volume-normalized intra-domain susceptibility is
$$\chi_4^{\rm coop}(t; T) = L^{*3} \frac{\int_0^\infty dx\, x^6 \rho(x,T)\, e^{-t/\tau(x)}\left(1 - e^{-t/\tau(x)}\right)}{\int_0^\infty dx\, x^3 \rho(x,T)}.$$
Adding the canonical enthalpy-fluctuation term (Berthier–Biroli inequality, [arXiv:1011.2578](https://arxiv.org/abs/1011.2578), line 2041) gives
$$\chi_4^{NVT}(t; T) = \chi_4^{\rm coop}(t; T) + \frac{T^2}{c_{\rm tot}(T)}\left[\frac{\partial f_\alpha(t;T)}{\partial T}\right]^2 \equiv \chi_4^{\rm coop}(t) + \chi_4^{\rm therm}(t).$$
In the narrow-distribution Laplace limit ($\gamma \gg 1$, $\kappa=1$, $f''_{\rm dom}(1) = 3$), a monodisperse domain gives $\chi_4^{\rm coop,\star} \simeq \frac{1}{4} L^{*3}$ and $\chi_T(\tau_\alpha) \simeq -(e T^2)^{-1} \Delta E^*(1 + \psi T/t)$. Crucially, **domain polydispersity stretches $f_\alpha(t)$ to $\beta_{\rm KWW} < 1$**, multiplying $\chi_T$ by $\beta_{\rm KWW}$ and hence multiplying $\chi_4^{\rm therm}$ by $\beta_{\rm KWW}^2$! As $t \to 0$ (with $\gamma \gg 1$, i.e. $K \to 0$):
- **KKT ($\psi = 4\nu$):** $\chi_4^{\rm coop,\star} \propto K^{-3/2} t^{3\nu} \propto (\ln\tau_\alpha)^{3/4}$; $\chi_4^{\rm therm,\star} \propto c_{\rm tot}^{-1} K^{-2} t^{8\nu-2} \propto c_{\rm tot}^{-1}(\ln\tau_\alpha)^{2 - 1/(2\nu)}$ ($= 5/4$ for $\nu=2/3$). Thus $\chi_4^{\rm therm}/\chi_4^{\rm coop} \propto K^{-1/2} t^{5\nu-2}/c_{\rm tot}$.
- **Coulomb strain ($\psi_C = \frac{8-2\eta}{3}\nu$):** $\chi_4^{\rm coop,\star} \propto (\ln\tau_\alpha)^{3(1-\eta)/(8-2\eta)}$ ($= 0.3647$); $\chi_4^{\rm therm,\star} \propto c_{\rm tot}^{-1}(\ln\tau_\alpha)^{2 - 3/[(4-\eta)\nu]}$ ($= 0.7988$).

### 2.3 Quadrature Convergence and Quantitative Level 1 Tables

Reproduced by `python3 submission/PC-001891/level1_fld_mosaic.py` (`data/level1_data.json`). Gauss–Legendre order convergence (`KKT`, $K=0.05$, $T/T^*=0.65$, $\kappa=1$, $L_{\max}/L^*=4.5$):

| `n_quad` | $c_{\rm bulk}$ | $c_{\rm fluct}$ | $\tau_\alpha$ | $\chi_4^{\rm coop,\star}$ | $\chi_4^{\rm therm,\star}$ | $\mathcal{R}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 80 | +1.49642030 | +0.71202927 | 1.338351e+01 | 3.410666 | 2.653529 | 0.438115 |
| 160 | +1.49642030 | +0.71202927 | 1.338351e+01 | 3.410666 | 2.653529 | 0.438115 |
| 320 | +1.49642030 | +0.71202926 | 1.338351e+01 | 3.410666 | 2.653529 | 0.438115 |
| 640 | +1.49642030 | +0.71202927 | 1.338351e+01 | 3.410666 | 2.653529 | 0.438115 |

Representative results (flag `OK` means FLD domain validity $L^* \ge \xi_0 = t^{-\nu}$):

| Mode | $K$ | $T/T^*$ | Valid | $L^*$ | $\xi_0$ | $\Delta E^*$ | $c_{\rm bulk}$ | $c_{\rm fluct}$ | $c_{\rm exc}$ | $\chi_4^{\rm coop,\star}$ | $\chi_4^{\rm therm,\star}$ | $\beta_{\rm KWW}^2 \chi_{4,\rm asym}^{\rm therm}$ | $\beta_{\rm KWW}$ | $\mathcal{R}$ |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| KKT | 0.05 | 0.80 | no | 1.53 | 2.92 | 0.27 | +2.110 | +1.859 | +3.969 | 2.85 | 0.80 | 0.36 | 0.952 | 0.2153 |
| KKT | 0.05 | 0.65 | OK | 2.22 | 2.01 | 1.22 | +1.496 | +0.712 | +2.208 | 3.41 | 2.65 | 2.09 | 0.679 | 0.4381 |
| KKT | 0.05 | 0.55 | OK | 2.63 | 1.70 | 2.38 | +1.219 | +0.460 | +1.679 | 3.19 | 3.57 | 3.14 | 0.466 | 0.5285 |
| KKT | 0.01 | 0.80 | OK | 3.42 | 2.92 | 1.37 | +1.828 | +1.287 | +3.115 | 13.18 | 7.43 | 5.75 | 0.702 | 0.3611 |
| KKT | 0.01 | 0.65 | OK | 4.97 | 2.01 | 6.08 | +1.388 | +0.426 | +1.814 | 12.39 | 13.11 | 12.11 | 0.309 | 0.5144 |
| KKT | 0.01 | 0.55 | OK | 5.87 | 1.70 | 11.89 | +1.153 | +0.243 | +1.396 | 11.72 | 16.49 | 15.31 | 0.197 | 0.5851 |
| Coulomb | 0.05 | 0.55 | OK | 1.83 | 1.65 | 1.23 | +0.961 | -0.132 | +0.828 | 1.71 | 1.32 | 1.07 | 0.633 | 0.4359 |
| Coulomb | 0.01 | 0.80 | no | 2.66 | 2.76 | 0.93 | +1.516 | -0.342 | +1.174 | 7.82 | 3.55 | 2.53 | 0.793 | 0.3112 |
| Coulomb | 0.01 | 0.75 | OK | 2.78 | 2.40 | 1.35 | +1.401 | -0.180 | +1.221 | 6.88 | 3.52 | 2.75 | 0.689 | 0.3389 |
| Coulomb | 0.01 | 0.65 | OK | 2.98 | 1.94 | 2.36 | +1.184 | -0.038 | +1.146 | 5.26 | 3.39 | 2.92 | 0.508 | 0.3918 |
| Coulomb | 0.01 | 0.55 | OK | 3.13 | 1.65 | 3.59 | +0.981 | +0.025 | +1.006 | 4.03 | 3.30 | 3.00 | 0.376 | 0.4504 |

*(Note: at KKT $K=0.01, T/T^*=0.65$, uncorrected single-domain Laplace gives $\chi_{4,\rm asym}^{\rm therm} = 126.77$, nearly $10\times$ above the exact value $13.11$; multiplying by $\beta_{\rm KWW}^2 = 0.309^2$ yields $12.11$, within $8\%$.)*  
Asymptotic log–log slopes at $K=10^{-4}$ ($T/T^*=0.98\text{--}0.99$): KKT `coop` = `0.7500` (exact `0.7500`), `therm` = `1.2610` (exact `1.2500`); Coulomb `coop` = `0.3647` (exact `0.3647`), `therm` = `0.8164` (exact `0.7988`). By contrast, RFOT ($T_K=1$, $\xi=(T-1)^{-1}$, $\Delta E^*=(T-1)^{-2}$, $c_{\rm tot}=2.5$) yields $\mathcal{R} = 0.7165$ ($T=1.80$), $0.9041$ ($1.50$), $0.9756$ ($1.30$), $0.9922$ ($1.20$), $0.9966$ ($1.15$).

---

## 3. Level 2: Exact 3D Coulomb-Frustrated $O(N\!\to\!\infty)$ Spherical Model & Brazovskii Reduction

### 3.1 Exact Avoided-Criticality Scaling Functions

On a 3D simple cubic lattice ($V=L^3$, $J=1$, $\hat{\mathbf{S}}_0 = 0$, spherical constraint $(NV)^{-1}\sum_i |\mathbf{S}_i|^2 = 1$), the Hamiltonian is
$$H = \frac{1}{2}\sum_{\mathbf{k}\neq 0} \epsilon(\mathbf{k}) |\hat{\mathbf{S}}_{\mathbf{k}}|^2 - 3JNV, \qquad \epsilon(\mathbf{k}) = J\hat k^2 + \frac{4\pi Q}{\hat k^2}, \qquad \hat k^2 = 2\sum_{\mu=1}^3 (1 - \cos k_\mu).$$
The Lagrange multiplier $\mu$ (with gap $\Delta \equiv \mu + \epsilon_{\min} > 0$, propagator $G(\mathbf{k}) = (\Delta + \epsilon(\mathbf{k}) - \epsilon_{\min})^{-1}$, and moments $I_n = V^{-1}\sum_{\mathbf{k}\neq 0} G(\mathbf{k})^n$) satisfies $I_1 = 1/T$, yielding exact energy per component $e = \frac{1}{2}(\frac{V-1}{V} T - \mu) - 3J$ and specific heat
$$c_v(T, Q) = \frac{1}{2}\left(\frac{V-1}{V} - \frac{1}{T^2 I_2(T, Q)}\right).$$
For $Q \ll J$ in the continuum ($k_0 = (4\pi Q/J)^{1/4}$, $\tilde\Delta = \Delta/(Jk_0^2)$), subtracting the $Q=0$ Watson integral $W(0) = 1/T_c^0$ leaves a UV-convergent integral evaluated in closed form using $\int_0^\infty (x^4 + ax^2 + 1)^{-1} dx = \int_0^\infty x^2(x^4 + ax^2 + 1)^{-1} dx = \frac{\pi}{2\sqrt{a+2}}$:
$$I_1 - W(0) = \frac{k_0}{J} F(\tilde\Delta), \qquad F(\tilde\Delta) = -\frac{\tilde\Delta - 1}{4\pi\sqrt{\tilde\Delta}}, \qquad F'(\tilde\Delta) = -\frac{\tilde\Delta + 1}{8\pi\tilde\Delta^{3/2}}.$$
*(Verified against numerical quadrature for $\tilde\Delta \in [0.01, 20]$ to relative error $7.9\times 10^{-12}$ to $2.0\times 10^{-9}$.)*

Defining the scaling variable $x \equiv \frac{4\pi J}{k_0}(T^{-1} - T_c^{0\,-1})$, the gap equation $(1-\tilde\Delta)/\sqrt{\tilde\Delta} = x$ solves **exactly**:
$$\tilde\Delta(x) = \left(\frac{\sqrt{x^2+4}-x}{2}\right)^2, \qquad \frac{1/2 - c_v(T,Q)}{Q^{1/4}} \to \frac{4\pi J^2 (4\pi/J)^{1/4}}{T_c^{0\,2}} \frac{\tilde\Delta^{3/2}}{\tilde\Delta+1},$$
$$Q^{1/4}\chi_4^{\rm G}(\infty) \to \frac{T_c^{0\,2}}{8\pi J^2(4\pi/J)^{1/4}} \frac{\tilde\Delta+1}{\tilde\Delta^{3/2}}, \qquad Q^{1/2}\tau \to \frac{1}{\Gamma J(4\pi/J)^{1/2}\tilde\Delta}.$$
Hence $T_c(Q>0) = 0$ (genuinely avoided criticality with RG crossover width $\Delta T \propto Q^{1/(4\nu)} = Q^{1/4}$ since $\nu=1,\eta=0$). With Model A dynamics ($\partial_t \mathbf{S}_{\mathbf{k}} = -\Gamma G(\mathbf{k})^{-1}\mathbf{S}_{\mathbf{k}} + \boldsymbol{\eta}_{\mathbf{k}}$, $\Gamma=1$):
- **Unfrustrated ($Q=0, T\to T_c^{0\,+}$):** $I_2 \propto \Delta^{-1/2} \propto \tau^{1/2}$ (numerical slope: `0.5025`).
- **Frustrated shell ($Q>0, T<T_c^0$):** $I_2 \propto k_0^2 \Delta^{-3/2} \propto Q^{1/2}\tau^{3/2}$ (numerical slopes: `1.4994` at fixed $Q=10^{-8}$, `1.4997` at fixed $T=4.0$ varying $Q$).

Quadrature convergence (`x=+2.0`, $Q=10^{-6}$, $\Lambda=\pi$, $k=k_0 e^u$ arctan-clustered grid): `nu_pts = 2001, 5001, 10001, 20001, 40001` give $\chi_4^{\rm G}(\infty) = 374.305, 391.604, 394.230, 394.892, 395.058$ and $c_v = 0.498664, 0.498723, 0.498732, 0.498734, 0.498734$. Scaling collapse at $Q=10^{-8}$ matches theory to $0.04\text{--}1.5\%$ for $x\in[-2,2]$ (`x=+0.0`: theory `(0.29966, 1.66858, 0.28209)` vs `Q=1e-8`: `(0.29989, 1.66730, 0.28295)`).

### 3.2 Exact Canonical vs. Radial vs. Unconstrained $\chi_4(t)$ and Berthier–Biroli Bound

Defining $Q(t) = (NV)^{-1}\sum_i \mathbf{S}_i(0)\cdot\mathbf{S}_i(t)$, $I_{1,\rm dyn}(t) = V^{-1}\sum_{\mathbf{k}} G_{\mathbf{k}}^2 e^{-\Gamma G_{\mathbf{k}}^{-1} t}$, and $I_{2,\rm dyn}(t) = V^{-1}\sum_{\mathbf{k}} G_{\mathbf{k}}^2 e^{-2\Gamma G_{\mathbf{k}}^{-1} t}$, Gaussian Wick contraction gives three distinct ensembles:
- **Unconstrained Gaussian:** $\chi_4^{\rm unc}(t) = T^2[I_2 + I_{2,\rm dyn}(t)]$.
- **Radial-rescaled** $Q_{\rm rad}(t) = Q(t)/\sqrt{n_0 n_t}$: $\chi_4^{\rm rad}(t) = T^2[I_2 + I_{2,\rm dyn}(t) - 4 C(t) I_{1,\rm dyn}(t) + C(t)^2(I_2 + I_{2,\rm dyn}(t))]$.
- **Conditional canonical spherical ensemble** ($n_0 = n_t = 1$):
  $$\chi_4^{\rm canon}(t) = T^2\left[I_2 + I_{2,\rm dyn}(t) - \frac{4 I_{1,\rm dyn}(t)^2}{I_2 + I_{2,\rm dyn}(t)}\right], \qquad \chi_T^{\rm stat}(t) = \frac{1}{T}\left[C(t) - \frac{I_{1,\rm dyn}(t)}{I_2}\right].$$
*(Note on stochastic dynamics: in equilibrium Hamiltonian MD, $\chi_T = \partial_T C = T^{-2}\langle\delta E(0)\delta Q(t)\rangle$; in stochastic MC/Langevin dynamics, the transition kernel depends on $\beta$, so the exact Cauchy–Schwarz lower bound uses the static-initial-energy part $\chi_T^{\rm stat}(t) \equiv T^{-2}\langle\delta E(0)\delta Q(t)\rangle$: $\chi_4(t) \ge T^2[\chi_T^{\rm stat}(t)]^2 / c_v(T)$.)*

Independent 80,000-sample trajectory verification (`L=4, Q=0.05, T=3.0, N=16` in `level2_spherical.py`):

| $s=t/\tau$ | $\chi_4^{\rm unc}$ MC (th) | $\chi_4^{\rm rad}$ MC (th) | $\chi_4^{\rm cond}$ OLS (th) | $\chi_4^{\rm cond}$ slice $|n\!-\!1|\!<\!0.008$ [$n$] |
|---:|---:|---:|---:|---:|
| 0.0 | 4.0612 (4.0497) | 0.0000 (0.0000) | 0.0000 (0.0000) | 0.0000 [80000] |
| 0.3 | 3.2126 (3.2250) | 0.7982 (0.8018) | 0.3704 (0.3715) | 0.3515 [1045] |
| 1.0 | 2.5260 (2.5262) | 1.7376 (1.7398) | 1.2051 (1.2006) | 1.2581 [817] |
| 3.0 | 2.0904 (2.0778) | 2.0107 (2.0074) | 1.9334 (1.9226) | 1.9419 [786] |

On $L=32$ ($Q=0.02, T=4.5\!\to\!2.4$), $\min_t(\chi_4^{\rm canon}-\text{BB}) \ge -1.86\times 10^{-29}$ everywhere, while $\mathcal{R}_{\rm stat} = \max_t\text{BB}/\chi_4^{\rm G}(\infty)$ drops from `0.1201` ($T=3.8$) to `0.0497` ($T=2.4$). Asymptotically, $\chi_T^{\rm stat} = O(1/T)$ and $c_v \to 1/2$, so **$\mathcal{R}_{\rm stat} \propto Q^{-1/2}\tau^{-3/2} \to 0$** in the frustrated shell — opposite to activated FLD mosaic theory.

### 3.3 Exact Reduction of the Brazovskii (1975) Hartree Coexistence Equations

For the scalar 3D Coulomb-frustrated $\phi^4$ Hamiltonian $H = \int[\frac{1}{2}r_0\phi^2 + \frac{1}{2}(\nabla\phi)^2 + \frac{u}{4}\phi^4] + \frac{Q}{8\pi}\iint\phi(x)\phi(x')/|x-x'|$ (reviewed in [arXiv:1011.2578](https://arxiv.org/abs/1011.2578), Eq. `fieldtheo`, and [cond-mat/0111305](https://arxiv.org/abs/cond-mat/0111305)), with near-shell dispersion $\epsilon(k) \simeq 2k_0^2 + 4(k-k_0)^2$, $I_1 = k_0^2/(4\pi\Delta^{1/2})$, $I_2 = k_0^2/(8\pi\Delta^{3/2})$, setting $\alpha \equiv 3uTk_0^2/(4\pi)$, $x_0 = (r_0+2k_0^2)/\alpha^{2/3}$, $x_d = \Delta_d/\alpha^{2/3}$ (disordered), and $x_1 = \Delta_1/\alpha^{2/3} = 3ua^2/\alpha^{2/3}$ (one-mode lamellar $\bar\phi = 2a\cos(k_0 z)$), the coexistence conditions $x_d - x_d^{-1/2} = x_0 = -x_1 - x_1^{-1/2}$ and $f_1 = -x_1^2 - \frac{1}{2}x_1^{-1} = 2x_d^{1/2} - \frac{1}{2}x_d^{-1} = f_d$ reduce (verified algebraically with SymPy to $2.67\times 10^{-51}$ at 50 digits) to:
$$x_1^{3/2} - x_d^{3/2} = 1, \qquad 2u_d^4 + 4u_d^3 + 12u_d^2 + 10u_d - 1 = 0 \quad (u_d \equiv x_d^{3/2}).$$
This gives $u_d = 0.0899798398$, $x_d = 0.2007998930$, $x_1 = 1.0591211569$, $x_{0,c} = -2.0308099150$ (`f_resid = 2.22e-16`), and the **exact integer jump** $(-f_1'') - (-f_d'') = \frac{4x_1^{3/2}-1}{2x_1^{3/2}-1} - \frac{1}{1+2x_d^{3/2}} = 2$! Crucially, all factors of $Q$ cancel in $\chi_4^{\rm G}$ and $c_v$ at $T_{DO}^+$:
$$\chi_4^{\rm G}(T_{DO}^+) = \frac{T_{DO}}{6 u x_d^{3/2}}, \qquad c_v(T_{DO}^+) = \frac{T_{DO}(r_0')^2}{6 u (1 + 2 x_d^{3/2})}, \qquad \Delta c_v = \frac{T_{DO}(r_0')^2}{3 u}, \qquad \frac{\chi_4^{\rm G}(T_{DO}^+)}{c_v(T_{DO}^+)} = \frac{13.1136}{(r_0')^2}.$$
With bare mean-field Ising parameters ($u = T/3$, $r_0' = 1$, from $\beta f = \frac{1}{2}\phi^2 - \ln\cosh\phi$), these yield zero-parameter values $\chi_4^{\rm G}(T_{DO}^+) = 5.5568$ and $c_v(T_{DO}^+) = 0.4237$ (independent of $Q$ before Wilson–Fisher renormalization of $u_{\rm eff}$ as $Q \to 0$).

---

## 4. Level 3: Converged 3D Lattice Monte Carlo

### 4.1 Models, Algorithms, and Observables

`coulomb_mc.cpp` simulates 3D cubic lattices ($J=1$; requires $L \ge 3$, since at $L=2$ periodic wrapping `(L-1)%L == 1` double-subtracts $J$) for Ising ($q=2$, $S_i=\pm 1$) and 5-state planar clock ($q=5$, $\mathbf{S}_i = (\cos 2\pi s_i/5, \sin 2\pi s_i/5)$) with either inverse-lattice-Laplacian (`lap`, $\hat v(\mathbf{k}) = 4\pi/\hat k^2$) or exact 3D periodic Ewald Coulomb (`ewald`, $\alpha = 5.6/L$, $k_{\max}=7$, $r_{\max}=2$, $k=0$ omitted), using incremental $O(N)$ local fields with periodic exact recomputation every 500 sweeps (startup energy self-test $|\Delta E| < 10^{-7}(1+|E|)$). To enforce zero total magnetization strictly without imposing local diffusive conservation, `dyn=swap` exchanges random pairs of distinct-state spins (required for all $Q > 0$ Coulomb runs to maintain exact charge neutrality $M=0$); for $Q=0$ Ising we also run unconstrained single-spin Metropolis (`dyn=single`). `potts3d.cpp` simulates the 3D 3-state ferromagnetic Potts model ($H = -\sum_{\langle ij\rangle}\delta_{s_i,s_j}$, weakly first-order $T_c \approx 1.8163$, initialized disordered to probe the supercooled liquid branch).

All 151 production runs (`mc_summary.json`, 4,436 lag points) compute blocking standard errors over `nblocks` sequential blocks (`nblocks = 6–8` for $L\le 16$, `4` for $L=20$ and clock $L=15$, `8` for Potts and $Q=0$):
- Self-correlator $C(t) = \langle Q(t)\rangle$, $Q(t)=N^{-1}\sum_i \mathbf{S}_i(0)\cdot\mathbf{S}_i(t)$, and $\chi_4^{(Q)}(t) = N\,\text{Var}(Q(t))$ with static Gaussian plateau $\chi_{4,\infty}^{(Q)} = \frac{\kappa_q}{N}\sum_{\mathbf{k}\neq 0} S(\mathbf{k})^2$ ($\kappa_2 = 1$, $\kappa_5 = 1/2$).
- Persistence $P(t) = N^{-1}\sum_i \mathbb{1}[\text{site } i \text{ never flipped in }(0,t]]$ and $\chi_4^{(P)}(t) = N\,\text{Var}(P(t))$, which satisfies $\chi_4^{(P)}(0)=\chi_4^{(P)}(\infty)=0$ identically.
- Peak-shell mode correlator $C_{k_{\rm pk}}(t) = \langle\mathbf{S}_{\mathbf{k}}(0)\cdot\mathbf{S}_{-\mathbf{k}}(t)\rangle / S(\mathbf{k})$, fit to $\exp(-t/\tau_k)$ and $\exp(-(t/\tau)^{\beta_{k_{\rm pk}}})$.
- Static-initial-energy responses $\chi_T^{\rm stat,(Q,P)}(t) = T^{-2}\langle\delta E(0)\,\delta(Q,P)(t)\rangle$ and bounds $\text{BB}^{(Q,P)}(t) = T^2[\chi_T^{\rm stat,(Q,P)}(t)]^2/c_v$. **Audit across all 151 runs and 4,436 lag points:** $\max(\text{BB}_P - \chi_4^{(P)}) = +0.000000$ and $\max(\text{BB}_Q - \chi_4^{(Q)}) = -0.236632$.

Equilibrium check: across `q=2, Q>0`, the two closest-to-$T_{DO}$ points (`is_Q0.005_L12_T3.50`: $M_{\rm ord}^2/S_{\max}=0.131, S_{\max}/N=0.072$; `is_Q0.02_L16_T2.88`: $M_{\rm ord}^2/S_{\max}=0.085, S_{\max}/N=0.022$) are flagged explicitly. Five additional `q=2, Q>0` runs exceed $M_{\rm ord}^2/S_{\max} = 0.04$ purely from finite-sample noise while remaining well inside the disordered phase ($S_{\max}/N \le 0.022$): `is_Q0.02_L20_T3.00` ($0.0962$, $S_{\max}/N=0.0072$), `is_Q0.02_L20_T3.15` ($0.0765$, $0.0055$), `is_Q0.10_L20_T2.15` ($0.0581$, $0.0027$), `is_Q0.02_L16_T3.00` ($0.0523$, $0.0177$), and `is_ewald_Q0.02_L12_T3.15` ($0.0411$, $0.0192$). All remaining `q=2, Q>0` runs have $M_{\rm ord}^2/S_{\max} \le 0.04$ and $S_{\max}/N \le 0.04$, except the smallest box `is_Q0.02_L8_T3.00` ($M_{\rm ord}^2/S_{\max}=0.022$, $S_{\max}/N=0.080$ solely because $N=512$).

### 4.2 Finite-Size Convergence (Including One Size Beyond Relied-On Size)

| System & $(Q, T)$ | $L$ | $k_{\rm pk}$ | $c_v$ (SE) | $S_{\max}$ | $\tau_k$ ($\beta_{k_{\rm pk}}$) | $\chi_{4,\infty}^{(Q)}$ (SE) | $\chi_4^{(Q),\rm pk}$ | $\chi_4^{(P),\rm pk}$ ($\mathcal{R}_P$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ising $Q=0.02, T=3.60$ | 12 | 0.740 | 0.4823 (0.0120) | 16.4 | 31.9 (0.96) | 3.63 (0.06) | 3.86 | 1.27 (0.463) |
| Ising $Q=0.02, T=3.60$ | 16 | 0.680 | 0.4565 (0.0123) | 17.7 | 33.4 (0.94) | 3.51 (0.03) | 3.65 | 1.22 (0.460) |
| Ising $Q=0.02, T=3.60$ | **20** | 0.702 | 0.4628 (0.0118) | 19.1 | 32.2 (1.00) | 3.63 (0.04) | 3.81 | 1.24 (0.462) |
| Ising $Q=0.02, T=3.15$ | 12 | 0.740 | 0.6220 (0.0190) | 33.1 | 94.6 (1.01) | 8.43 (0.19) | 8.77 | 1.52 (0.461) |
| Ising $Q=0.02, T=3.15$ | 16 | 0.680 | 0.6612 (0.0234) | 45.3 | 137.8 (0.98) | 8.59 (0.21) | 8.49 | 1.66 (0.486) |
| Ising $Q=0.02, T=3.15$ | **20** | 0.702 | 0.6903 (0.0366) | 44.4 | 111.8 (1.12) | 9.00 (0.20) | 9.06 | 1.76 (0.511) |
| Ising $Q=0.02, T=3.00$ | 8 | 0.785 | 0.7509 (0.0205) | 40.8 | 134.1 (0.88) | 12.65 (0.51) | 13.89 | 1.84 (0.507) |
| Ising $Q=0.02, T=3.00$ | 12 | 0.740 | 0.6529 (0.0196) | 44.2 | 147.3 (0.98) | 11.77 (0.42) | 12.41 | 1.60 (0.442) |
| Ising $Q=0.02, T=3.00$ | 16 | 0.680 | 0.7159 (0.0385) | 72.5 | 246.7 (0.90) | 13.76 (0.51) | 13.36 | 1.76 (0.478) |
| Ising $Q=0.02, T=3.00$ | **20** | 0.702 | 0.7000 (0.0303) | 57.7 | 172.1 (1.03) | 12.69 (0.17) | 11.70 | 1.68 (0.468) |
| Ising $Q=0.02, T=2.88$* | 12 | 0.740 | 0.6474 (0.0211) | 49.7 | 219.4 (0.99) | 14.99 (0.28) | 14.23 | 1.60 (0.452) |
| Ising $Q=0.02, T=2.88$* | 16 | 0.680 | 0.6867 (0.0300) | 90.8 | 434.1 (0.97) | 19.92 (1.23) | 15.71 | 1.68 (0.468) |
| Ising $Q=0.10, T=2.15$ | 12 | 1.047 | 0.4606 (0.0106) | 20.3 | 83.8 (1.02) | 5.51 (0.05) | 5.51 | 1.24 (0.358) |
| Ising $Q=0.10, T=2.15$ | 16 | 1.178 | 0.4639 (0.0190) | 17.1 | 71.1 (0.99) | 5.25 (0.03) | 5.38 | 1.26 (0.361) |
| Ising $Q=0.10, T=2.15$ | **20** | 1.042 | 0.4793 (0.0248) | 21.4 | 66.8 (0.93) | 5.59 (0.02) | 5.77 | 1.31 (0.391) |
| Clock5 $Q=0.025, T=1.70$ | 10 | 0.628 | 0.8449 (0.0302) | 11.7 | 52.5 (0.97) | 1.71 (0.01) | 1.87 | 0.67 (0.423) |
| Clock5 $Q=0.025, T=1.70$ | **15** | 0.726 | 0.8691 (0.0144) | 16.6 | 71.6 (0.94) | 1.70 (0.02) | 1.87 | 0.66 (0.442) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 12 | 0.524 | 0.4177 (0.0094) | 19.2 | 24.0 (0.98) | 2.82 (0.05) | 3.02 | 1.20 (0.498) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 16 | 0.393 | 0.4857 (0.0061) | 29.9 | 38.9 (1.01) | 3.30 (0.04) | 3.65 | 1.38 (0.554) |
| Ising $Q=0$ (`swap`), $T=4.55$ | 20 | 0.314 | 0.5562 (0.0086) | 44.4 | 58.3 (0.94) | 3.87 (0.02) | 4.10 | 1.56 (0.595) |
| Ising $Q=0$ (`swap`), $T=4.55$ | **24** | 0.262 | 0.6130 (0.0146) | 61.2 | 83.3 (1.02) | 4.29 (0.10) | 4.56 | 1.68 (0.624) |
| Potts3D $T=1.840$ | 12 | 0 | 3.455 (0.317) | $\chi_0\!=\!87.3$ | — | — | 6.56 ($\mathcal{R}_Q\!=\!0.650$) | 3.08 (0.864) |
| Potts3D $T=1.840$ | 16 | 0 | 2.394 (0.500) | $\chi_0\!=\!83.9$ | — | — | 4.55 ($\mathcal{R}_Q\!=\!0.542$) | 2.11 (0.814) |
| Potts3D $T=1.840$ | 20 | 0 | 1.380 (0.090) | $\chi_0\!=\!64.4$ | — | — | 2.44 ($\mathcal{R}_Q\!=\!0.379$) | 1.18 (0.689) |
| Potts3D $T=1.840$ | 24 | 0 | 1.161 (0.041) | $\chi_0\!=\!47.1$ | — | — | 1.98 ($\mathcal{R}_Q\!=\!0.333$) | 0.98 (0.666) |
| Potts3D $T=1.825$ | 24 | 0 | 2.277 (0.239) | $\chi_0\!=\!134.1$ | — | — | 4.11 ($\mathcal{R}_Q\!=\!0.474$) | 1.97 (0.801) |
| Potts3D $T=1.825$ | **32** | 0 | 1.594 (0.037) | $\chi_0\!=\!107.9$ | — | — | 2.76 ($\mathcal{R}_Q\!=\!0.365$) | 1.36 (0.719) |

*At $Q=0.02, T=2.88$ (asterisk), $S_{\max}$ and $\chi_{4,\infty}^{(Q)}$ grow substantially from $L=12$ to $L=16$; quantitative convergence claims therefore rely on $T \ge 3.00$. Note also that for Potts3D, $L=12,16$ at $T=1.840$ and $L=24$ at $T=1.825$ exhibit finite-size transient ordered-phase excursions ($m^2 = 0.0097\text{--}0.0505$), whereas $L=32$ at $T=1.825$ stays cleanly disordered ($m^2=0.0033$) with $c_v = 1.594(0.037)$, $\chi_0=107.9$, $\mathcal{R}_P=0.719$, and $\mathcal{R}_Q=0.365$.*  
Commensurability explains the small non-monotonicity between $L=12,16,20$: at $Q=0.02$, continuum $k_0 = (4\pi\cdot 0.02)^{1/4} = 0.708$ (closest to $L=20$: $0.702$); at $Q=0.10$, $k_0 = 1.059$ (closest to $L=12$: $1.047$ and $L=20$: $1.042$, while $L=16$ jumps to $1.178$).

### 4.3 Ewald vs. Inverse-Laplacian Coulomb Cross-Check ($q=2, L=12$)

At $Q=0.02$, `lap` and `ewald` agree within $\sim 1\sigma$ across all temperatures ($T=3.60$: $c_v=0.482(0.012)$ vs. $0.489(0.007)$, $\chi_{4,\infty}^{(Q)}=3.63$ vs. $3.55$, $\tau_k=31.9$ vs. $31.8$; $T=3.15$: $c_v=0.622(0.019)$ vs. $0.640(0.022)$, $\chi_{4,\infty}^{(Q)}=8.43$ vs. $8.45$, $\tau_k=94.6$ vs. $98.0$; $T=2.88$: $c_v=0.647(0.021)$ vs. $0.628(0.018)$, $\chi_{4,\infty}^{(Q)}=14.99$ vs. $14.67$, $\tau_k=219.4$ vs. $200.9$). At $Q=0.10$, agreement is tight at $T=3.40, 2.55$, while at $T=2.15$ (close to $T_{DO}$) `ewald` gives larger $\chi_{4,\infty}^{(Q)}=7.16$ vs. $5.51$ and $\tau_k=186.3$ vs. $83.8$ ($c_v=0.528(0.017)$ vs. $0.461(0.011)$) due to $O(k^2)$ lattice dispersion differences shifting $T_{DO}(Q=0.10)$ slightly.

### 4.4 Core Quantitative Findings

1. **Extension of Geissler–Reichman (2004) to hard-spin Coulomb Ising & 5-state clock:** Across all frustrated series, $C_{k_{\rm pk}}(t)$ stays purely exponential (**series means** of `beta_kpk`: Ising $Q=0.005\text{--}0.20$: `0.964–1.050`, mean RMSE `0.0062–0.0161`; Clock5 $Q=0.00625\text{--}0.10$: `0.974–1.018`, mean RMSE `0.0041–0.0086`; individual `lap` $L=12$ Ising runs span `0.907–1.130`, RMSE `0.0009–0.0243`, all $q=2, Q>0$ runs span `0.882–1.130`, and all $q=5, Q>0$ runs span `0.942–1.071`) with $\tau_k \cdot \text{acc} \propto S_{\max}^{1.00\text{--}1.18}$, while real-space $C(t)$ stretches down to $\beta_C = 0.22\text{--}0.49$ (Ising) and $0.33\text{--}0.52$ (Clock5) purely through mode superposition.
2. **Absence of slow-time non-Gaussian $\chi_4^{(Q)}$ excess in Coulomb-Ising:** For all `lap` $L=12$ $q=2$ series ($Q=0.005\text{--}0.20$, lags with $C(t)\ge 0.03$), $\max(\chi_4^{(Q)}(t) - \chi_{4,\infty}^{(Q)}) \le +0.05$ ($\le 2.51\sigma$). Larger-size and Ewald runs (`is_Q0.02_L16_T3.9`: $+0.072$; `is_Q0.10_L16_T2.15`: $+0.132$; `is_Q0.10_L20_T2.15`: $+0.179$; `is_ewald_Q0.10_L12_T2.15`: $+0.163$) remain within $\le 1.2\sigma$ of the plateau given blocking SEs `0.13–0.28`. In 5-state clock (`q=5`), there is a short-time ($t=2\text{--}3$, high-$T$ single-spin) bump of $+0.13\text{--}+0.19$ above $\chi_{4,\infty}^{(Q)}$ before relaxing to the floor at $t \ge 10$. At the late-time peak lag, real-space $G_4^{(Q)}(d)$ in the representative Ising/clock examples matches the disconnected Wick factorization $\kappa_q G_2(d)^2$ to $\le 0.004$ (`is_Q0.02_L20_T3.00`, $t=888$, $d=0\text{--}4$: $G_4^{(Q)} = [1.000, 0.2452, 0.0684, 0.0099, -0.0019]$ vs. $G_2^2 = [1.000, 0.2473, 0.0697, 0.0132, 0.0004]$, max diff `0.0032`; `is_Q0.02_L12_T3.00`, $d=0\text{--}4$: max diff `0.0035`; `cl_Q0.025_L15_T1.70`, $t=363$, $d=0\text{--}3$: $G_4^{(Q)} = [0.5005, 0.0655, 0.0080, -0.0006]$ vs. $\frac{1}{2}G_2^2 = [0.5000, 0.0667, 0.0092, 0.0005]$, max diff `0.0012`; high-$T$ short-$t_{\rm pk}$ runs reach `~0.009` for $q=2$ and `~0.024` for $q=5$). Note: $G_4^{(Q)}(d)$ was saved at the peak lag (plateau); measuring full time-resolved $G_4^{(Q)}(d, t\sim\tau_k)$ remains for future work.
3. **Doubling of the $\chi_{4,\infty}^{(Q)}$ vs. $S_{\max}$ exponent (and $G_2$ zero crossing):**
   - Unfrustrated $Q=0$ Ising: $d\ln\chi_{4,\infty}^{(Q)}/d\ln S_{\max} = 0.526 \pm 0.034$ ($L=16$, `swap`), $0.522 \pm 0.034$ ($L=20$, `swap`), $0.458 \pm 0.018$ ($L=16$, `single`), matching the exact unfrustrated exponent $0.500$.
   - Frustrated $Q>0$ Ising: `1.002±0.080` ($Q=0.005, L=12$), `0.995±0.054` ($Q=0.02, L=12$), `0.946±0.041` ($Q=0.02, L=16$), `1.118±0.045` ($Q=0.02, L=20$), `0.887±0.049` ($Q=0.05, L=12$), `0.877±0.027` ($Q=0.10, L=12$), `0.918±0.024` ($Q=0.20, L=12$) — quantitatively matching the finite-$Q$ exact spherical crossover (`0.671–0.938` over the same $(L,Q,T)$ points) en route to the asymptotic shell value $3/2$. Clock5 shows the same upward shift (`0.598±0.072` at $Q=0$ vs. `0.856±0.094` at $Q=0.00625$ and `0.918±0.052` at $Q=0.025$).
   - Real-space $G_2(d)$ stays strictly positive at $Q=0$ (`[1.000, 0.309, 0.131, 0.069, 0.039, 0.022]`), whereas at $Q>0$ it oscillates and crosses zero near $\pi/k_{\rm pk}$ ($Q=0.02, L=20$: crossing $\approx 4.4$ vs. $\pi/0.702=4.47$; $Q=0.10, L=20$: crossing $\approx 2.9$ vs. $\pi/1.042=3.02$).
4. **Comparison to bare Brazovskii ($u=T/3, r_0'=1$):** At $Q=0.10, L=20, T=2.15$, $c_v = 0.479(0.025)$, $\chi_{4,\infty}^{(Q)} = 5.59(0.02)$, ratio $11.66$ — right next to the zero-parameter bare Brazovskii values ($0.424$, $5.56$, ratio $13.11$). Decreasing $Q$ moves $\chi_{4,\infty}^{(Q)}$ upward (`8.64–9.75` at $Q=0.05$, `12.69–14.99` at $Q=0.02$, `14.52` at $Q=0.005, T=3.65$), consistent with Wilson–Fisher downward running of $u_{\rm eff}$ as $k_0 = (4\pi Q)^{1/4}$ enters the critical region.
5. **Contrast with weakly first-order crystal-like ordering (`potts3d`):** At $L=32, T=1.825$ (disordered, $m^2=0.0033$), $c_v$ rises $8.1\times$ from `0.196` ($T=2.40$) to `1.594(0.037)`, $\chi_0$ rises $25\times$ to `107.9`, $\chi_4^{(P)}$ rises $5.4\times$ to `1.36` with $\mathcal{R}_P = 0.719$, and $\chi_4^{(Q)} = 2.76$ at $t=19$ with $\mathcal{R}_Q = 0.365$ (at $L=24, T=1.825$: $c_v=2.28$, $\mathcal{R}_P=0.801$, $\mathcal{R}_Q=0.474$). In contrast, at $Q=0.02, L=20, T=3.00$, $c_v$ plateaus weakly near `0.70`, $\chi_4^{(Q)}$ reaches `11.70` at $t=888$ with $\mathcal{R}_Q = 0.000$ (and $\mathcal{R}_P = 0.468$ only at the short single-spin time $t=9$). Note also that the $Q=0$ `single` control at $L=16, T=4.55$ has surging $c_v=1.191(0.067)$, $\mathcal{R}_P=0.744$, and small late-time $\mathcal{R}_Q=0.015$ — showing that *both* the $M=0$ constraint (suppressing $k=0$ $c_v$) and the finite-$k_0$ shift of $S(\mathbf{k})$ must be tracked together.

---

## 5. Scope, Limitations, and What Remains Open

- **Models vs. real molecular liquids:** The lattice Coulomb-frustrated Ising and 5-state clock models confirm Geissler–Reichman exponential single-mode relaxation; they test the *avoided-criticality / Brazovskii* realization of FLD theory rather than an activated, non-Gaussian FLD mosaic regime or an off-lattice 3D liquid (such as Wahnström LJ with icosahedral LPS vs. crystal-forming mixtures, or $S^3$ curved-space MD).
- **$c_v$ vs. $c_p$:** All derivations and simulations compute constant-volume / fixed-lattice $c_v(T)$ without density/pressure coupling or vibrational/anharmonic backgrounds present in experimental $c_p(T)$.
- **Remaining technical gaps:** (i) Time-resolved connected $G_4^{(Q)}(r, t\sim\tau_k)$ was not stored separately from the late-time peak lag; (ii) $Q=0.02, T=2.88$ shows finite-size growth from $L=12$ to $L=16$, and $Q=0.005$ was only run at $L=12$ (cluster/parallel-tempering acceleration is needed closer to $T_{DO}$ at $L\ge 24$); (iii) Level 1 omits inter-domain elasticity and the low-$T$ defect-saturation crossover $T_x$.

---

## 6. Reproducing All Results

Files in `submission/PC-001891/`: `level1_fld_mosaic.py`, `level2_spherical.py`, `coulomb_mc.cpp`, `potts3d.cpp`, `analyze_all.py`, `run_all.sh`, `data/level1_data.json`, `data/level2_data.json`, `data/mc_summary.json` (151 runs), and `data/curves/*.json` (9 representative full curves). Total size < 400 KB.

```bash
# Quick end-to-end reproduce (~30s, single core): compiles C++, regenerates Level 1 & 2 JSONs,
# prints all MC tables/audits from data/mc_summary.json, and runs smoke MC tests (lap, ewald, potts3d).
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  bash submission/PC-001891/run_all.sh --smoke

# Example individual full MC run (single core, ~6-90s depending on L; requires L>=3 and dyn=swap for Q>0):
./submission/PC-001891/coulomb_mc 2 16 0.02 3.15 2000 2500 6 602 lap swap out.json
./submission/PC-001891/potts3d 32 1.825 3000 5000 8 204 potts_out.json
```

---

## 7. References (All Directly Opened)

1. L. Berthier and G. Biroli, *Theoretical perspective on the glass transition and amorphous materials*, Rev. Mod. Phys. **83**, 587 (2011), [arXiv:1011.2578](https://arxiv.org/abs/1011.2578) (Sec. IV.F and $\chi_4$ inequality; cites Brazovskii 1975 *Sov. Phys. JETP* **41**, 85 and Geissler & Reichman 2004 *Phys. Rev. E* **69**, 021501).
2. G. Tarjus, S. A. Kivelson, Z. Nussinov, and P. Viot, *The frustration-based approach of supercooled liquids and the glass transition: a review and critical assessment*, J. Phys.: Condens. Matter **17**, R1143 (2005), [arXiv:cond-mat/0509127](https://arxiv.org/abs/cond-mat/0509127) (Sec. 5, Eqs. (30)–(38); Sec. 6).
3. F. Sausset and G. Tarjus, *Growing static and dynamic length scales in a glass-forming liquid*, Phys. Rev. Lett. **104**, 065701 (2010), [arXiv:0909.0201](https://arxiv.org/abs/0909.0201).
4. F. Turci, G. Tarjus, and C. P. Royall, *From glass formation to icosahedral ordering by curving three-dimensional space*, Phys. Rev. Lett. **118**, 215501 (2017), [arXiv:1609.03044](https://arxiv.org/abs/1609.03044).
5. M. Grousson, G. Tarjus, and P. Viot, *A Monte Carlo study of the three-dimensional Coulomb frustrated Ising ferromagnet*, Phys. Rev. E **64**, 036109 (2001), [arXiv:cond-mat/0104364](https://arxiv.org/abs/cond-mat/0104364).
6. M. Grousson, G. Tarjus, and P. Viot, *Evidence for "fragile" glass-forming behavior in the relaxation of Coulomb frustrated three-dimensional systems*, Phys. Rev. E **65**, 065103(R) (2002), [arXiv:cond-mat/0111305](https://arxiv.org/abs/cond-mat/0111305).
7. I. Esterlis, S. A. Kivelson, and G. Tarjus, *Avoided criticality and slow relaxation in frustrated two dimensional models*, Phys. Rev. B **96**, 144305 (2017), [arXiv:1705.03971](https://arxiv.org/abs/1705.03971).

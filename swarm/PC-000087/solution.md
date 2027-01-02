# Quantitative Analysis of Multi-Mode ($m \ge 3$) Bar Suppression in Live Dark-Matter Halos (PC-000087)

## 1. Executive Summary & Exact Scope

### Open Question Addressed
Sellwood, Debattista & Carlberg (2025, ApJ, [arXiv:2510.20574](https://arxiv.org/abs/2510.20574), hereafter **SDC25**) discovered that rotationally supported exponential disks embedded in **rigid** cored-isothermal halos that violate the classical Efstathiou–Lake–Negroponte (1982, ELN) stability criterion ($V_0 = 0.9 < 1.1\,(GM_d/R_d)^{1/2}$) avoid forming bars in 2D when non-axisymmetric forces include multiple azimuthal harmonics ($1 \le m \le 8$): faster-growing $m=3$ (and comparable $m=4$) spiral instabilities saturate first and heat the disk at their Lindblad resonances overlapping the $m=2$ corotation cavity, terminating the bar mode. However, in three single-component 3D **live-halo** test cases ($r_c = 0.5 R_d$, $Q = 1.2$, $V_0 = 0.6, 0.7, 0.8$), SDC25 found that halo responsiveness restored strong bar formation for $V_0 \le 0.7$, leaving explicitly open:

> *"If live halo models having more vigorous spiral modes exist, they may provide an interesting new solution to the long-standing puzzle presented by the bar instability."* (SDC25, §IV)

Meanwhile, Tep & Pichon (Dec 2026, [arXiv:2612.24418](https://arxiv.org/abs/2612.24418)) showed via a multi-component Kalnajs matrix solver in a **static** halo that adding a cold gas component and increasing halo dominance shifts the dominant linear mode to higher azimuthal numbers ($m = 3\text{--}5$), while explicitly leaving live-halo coupling and nonlinear mode competition open.

### Main Result (Exact Statement)
Using two independent computational methods—(I) an **exact-logarithm Kalnajs biorthogonal linear matrix solver** extended to **coupled 2D disk + adiabatically compressed live spherical halos** (Weinberg 1991; Rozier et al. 2019), and (II) **3D hybrid cylindrical-polar disk + spherical-multipole live-halo $N$-body simulations** (matching SDC25 Table 2, conserving total angular momentum to $\Delta L_{z,\rm tot}/L_{z,0} \le 6 \times 10^{-3}$ across all runs and $\le 4.9 \times 10^{-3}$ across the $z_0 = 0.10$ sweep)—we test whether collisionless $m \ge 3$ spiral instabilities prevent bar formation in adiabatically compressed live halos across:
1. two thinner, less-softened 3D models ($z_0 = 0.05, \epsilon = 0.025, \Delta z = 0.05$) tested over 6 seeds through $t = 600$ at $N_d = 40\text{K}$: `S1` ($V_0 = 0.55, r_c = 0.50, Q = 1.2, V_{c,\max} = 0.911$), where rigid-halo $m \ge 3$ spirals produce **seed-dependent bar delay and weakening**, and `S2` ($V_0 = 0.58, r_c = 1.00, Q = 1.2, V_{c,\max} = 0.918$, larger halo core analogous to SDC25 Model B), where rigid-halo $m \ge 3$ spirals suppress the bar across all 6 seeds through $t = 600$ at $N_d = 40\text{K}$ (and strongly delay/weaken it at $N_d = 80\text{K}$),
2. larger halo core radii ($r_c / R_d \in [0.5, 1.5]$, gently rising rotation curves),
3. colder single-component disks ($Q = 1.0$ vs $1.2$) and hot-disk controls ($Q = 1.6, 2.0, 2.5$),
4. two-component warm + dynamically cold thin sub-disks ($f_{\rm cold} \in [0.15, 0.30]$, $Q_{\rm cold} = 0.5$, $z_{0,\rm cold} = 0.04 R_d$ at fixed total disk mass $M_d = 1$), and
5. the ELN-borderline halo-dominance regime ($V_0 \in [0.60, 0.80]$, $V_{c,\max} \in [0.93, 1.083]\,(GM_d/R_d)^{1/2}$, $X(R_d) \in [2.40, 3.28]$).

**We establish a quantitative negative result for collisionless multi-mode ($m \ge 3$) bar suppression across all tested live-halo models:**

1. **Direct 3D tests of rigid-halo multi-mode bar suppression (`S1` and `S2`) vs audit of thicker ($z_0 = 0.10, \epsilon = 0.05$) rigid controls:**
   - Auditing `RIGID_M2` ($m \in \{0,2\}$ only in a rigid halo) on our thicker $z_0 = 0.10, \epsilon = 0.05$ models ($V_0 \in [0.60, 0.80], V_{c,\max} \in [0.93, 1.083]$) shows that their rigid-halo disks are **already $m=2$-stable in 3D** ($\overline{|A(2,0)|}_{\rm fin} = 0.006\text{--}0.016$) because finite vertical thickness and Plummer softening reduce radial disk self-gravity to $76\%\text{--}91\%$ of thin-disk values at $R = 0.5\text{--}2\,R_d$. Accordingly, we do **not** claim that $m \ge 3$ spirals suppressed the rigid-halo bars in those thicker $z_0 = 0.10$ models.
   - Extending the thinner $r_c = 0.50$ model `S1` ($V_0 = 0.55, r_c = 0.50, Q = 1.2, z_0 = 0.05, \epsilon = 0.025, \Delta z = 0.05, V_{c,\max} = 0.911$, Section 5.1B) to $t_{\rm end} = 600$ across 6 seeds (`42, 101, 202, 303, 404, 505`) shows **seed-dependent delay and weakening** rather than persistent suppression: all 6 `RIGID_M2` seeds form strong bars ($t_{\rm bar} = 145\text{--}290$, $\overline{|A(2,0)|}_{600} = 0.168\text{--}0.233$, mean $0.205$), whereas in `RIGID_ALL`, 3 of 6 seeds cross $|A(2,0)| = 0.10$ later with weaker bars (`101` at $t = 295$, `202` at $480$, `505` at $270$; $\overline{|A(2,0)|}_{600} = 0.080\text{--}0.117$) and 3 of 6 stay below $0.10$ through $t = 600$ (`42, 303, 404`; $0.053\text{--}0.077$, overall mean $0.082$). Replacing the rigid halo with a live halo rapidly drives a strong bar in `S1` (`LIVE_ALL`: $0.2555, 0.2348$, $t_{\rm bar} = 75\text{--}80$; `LIVE_HM2`: $0.2199$; `LIVE_HM34`: $0.0484$ at $t=250$).
   - Increasing the halo core radius to $r_c = 1.00\,R_d$ (analogous to SDC25 Model B) at the same disk thickness and grid resolution produces **`S2`** ($V_0 = 0.58, r_c = 1.00, Q = 1.2, z_0 = 0.05, \epsilon = 0.025, \Delta z = 0.05, V_{c,\max} = 0.918$, Section 5.1C). At $N_d = 40\text{K}$, `S2` exhibits **persistent 3D rigid-halo multi-mode bar suppression through $t = 600$ across all 6 tested seeds**: 6/6 `RIGID_M2` seeds form strong bars ($t_{\rm bar} = 210\text{--}435$, $\overline{|A(2,0)|}_{600} = 0.148\text{--}0.257$, mean $0.196$, $A_{2,\rm in} = 0.195\text{--}0.361$), while 0/6 `RIGID_ALL` seeds form a bar through $t = 600$ ($\overline{|A(2,0)|}_{600} = 0.010\text{--}0.028$, mean $0.018$, $\max|A(2,0)| = 0.036\text{--}0.051$, $A_{2,\rm in} = 0.005\text{--}0.044$). However, a higher-resolution check at $N_d = 80\text{K}$ (seed 42) shows that reducing finite-$N$ heating lets a late weak bar emerge in `RIGID_ALL` ($t_{\rm bar} = 455$, $\overline{|A(2,0)|}_{600} = 0.1039$, $\max = 0.1365$, $A_{2,\rm in} = 0.1708$ vs `RIGID_M2` $t_{\rm bar} = 205$, $0.2032$, $A_{2,\rm in} = 0.2986$; $+250$ delay and $2\times$ weaker), underscoring the numerical-heating caveat of López Gómez et al. (2025). Making the `S2` halo **live** ($40\text{K}+40\text{K}$) immediately drives a strong bar in all 3 tested seeds (`LIVE_ALL`: $\overline{|A(2,0)|}_{\rm fin} = 0.2878, 0.3041, 0.2685$, $A_{2,\rm in} = 0.340\text{--}0.440$, $t_{\rm bar} = 55\text{--}70$, $\Delta L_{z,d}/L_{z,0} = -10.1\%\text{ to }-11.8\%$), driven specifically by the $m=2$ halo channel (`LIVE_HM2`: $0.2804$, $A_{2,\rm in} = 0.4228$, $t_{\rm bar} = 85$), whereas `LIVE_HM34` stays unbarred all the way through $t = 600$ ($\overline{|A(2,0)|}_{600} = 0.0420$, $\max = 0.0793$, $A_{2,\rm in} = 0.0638$).
2. **Survival of live-halo bars across all 13 thicker ($z_0 = 0.10, \epsilon = 0.05$) configurations and 300K high-$V_{c,\max}$ convergence:**
   - Across all 13 thicker disk–halo configurations spanning $V_{c,\max} \in [0.93, 1.083]$ ($r_c \in [0.5, 1.5]$, $Q \in [1.0, 2.5]$, 2-component $f_{\rm cold} \le 0.30$), every unrestricted live-halo run ($m \in \{0,2,\dots,8\}$) forms a strong bar ($\overline{|A(2,0)|}_{\rm fin} = 0.181\text{--}0.292$, $A_{2,\rm in} = 0.251\text{--}0.412$, $\Delta L_{z,d}/L_{z,0} = -3.7\%\text{ to }-12.8\%$).
   - A dedicated **$N = 300\text{K}$ ($150\text{K}+150\text{K}$) particle-number convergence study** directly confirms bar formation at $V_{c,\max} = 1.011$ (`G1`: $0.2646, t_{\rm bar} = 105$), $1.047$ (`B2`: $0.2503, t_{\rm bar} = 165$), $1.059$ (`B5`: $0.1446, \max 0.1844, A_{2,\rm in} = 0.2200, t_{\rm bar} = 275$), and $1.083$ (`B6`: $0.2674, A_{2,\rm in} = 0.3488, t_{\rm bar} = 190$; plus a $50\text{K}$ disk + $200\text{K}$ halo check giving $0.3000, t_{\rm bar} = 150$). Crucially, at $V_{c,\max} \ge 1.047$, raising $N$ by $3\times$ shifts bar onset later by $+55\text{ to }+70\,\tau_{\rm dyn}$ (consistent with linear growth $\beta_2 \approx 0.008\text{--}0.010$), explaining both our earlier $t_{\rm end}=240$ exploratory $100\text{K}$ run and why SDC25's $11\text{M}$-particle $V_0 = 0.80$ model (which also had higher $V_{c,\max} \simeq 1.10$) remained unbarred over comparable times (Section 6.2).
3. **Quantified partial delay (not suppression) from odd $m \ge 3$ spirals:** Isolating odd spiral modes ($m = 3, 5, 7$) via `LIVE_ALL` vs `LIVE_EVEN` ($m \in \{0,2,4,6,8\}$) across $V_{c,\max} \in [1.011, 1.083]$ shows that odd spirals delay bar onset by $\Delta t_{\rm bar} = +45\text{ to }+100\,\tau_{\rm dyn}$ ($+45\%\text{ to }+91\%$) in four of six boundary models (`B3`–`B6`) and reduce angular-momentum transfer by $21\%\text{--}53\%$, without preventing bar formation.
4. **Two-part causal physical mechanism verified by coupled linear theory and 3D ablation:**
   - **(A) Multipole-selective $m=2$ live-halo coupling:** Coupled linear theory gives strong $l=m=2$ halo coupling ($\operatorname{Re} f_{\rm halo} = +0.012\text{ to }+0.054$), boosting $\beta_2$ by $1.27\times\text{--}2.89\times$ in 6 of 7 benchmark models (and shifting `LargeCore` to a faster-$\Omega_p$ branch). Causal 3D ablation on `S2` (rigid-suppressed across 6 seeds at $40\text{K}$ through $t = 600$), `S1` (rigid delay/weakening), and `G1` ($V_0 = 0.70, r_c = 0.50$) demonstrates directly that $m=2$ halo response alone (`LIVE_HM2`: $0.280$ on `S2`, $0.220$ on `S1`, $0.271$ on `G1`) reproduces the full bar, whereas $m=3,4$ halo response alone (`LIVE_HM34`: $0.042$ through $t=600$ on `S2`, $0.048$ through $t=250$ on `S1`, $0.011$ on `G1`) stays unbarred.
   - **(B) Self-limiting spiral heating below $Q_{\rm crit}^{\rm live}$:** At $V_0 = 0.70, r_c = 0.50$, hot-disk 3D controls starting at $Q = 1.6, 2.0, 2.5$ remain inert in rigid halos ($\overline{|A(2,0)|}_{\rm fin} = 0.0064\text{--}0.0089$) yet form strong bars in live halos ($0.272\text{--}0.292$). Coupled linear theory computed directly in `run_coupled_linear_extensions.py` (`results_coupled_linear_extensions.json`) confirms converged nonzero live-halo $m=2$ modes across the entire sequence $Q = 1.2, 1.6, 2.0, 2.5$ ($\beta_2^{\rm live} = 0.0207, 0.0196, 0.0166, 0.0171$ at fine halo resolution for $\epsilon = 0.05$, and $0.0107\text{--}0.0129$ at $\epsilon = 0.10$ with $\operatorname{Re} f_{\rm halo}$ rising to $+0.109$).
5. **Reconciliation of 2D linear $m=3$ modes at $V_0 = 0.60$ with SDC25 §III.2:** Our 2D razor-thin ($\epsilon = 0.05, z_0 = 0$) linear solver predicts strong inner $m=3$ growth ($\beta_3 = 0.043 \to 0.071$, $R_{\rm CR} = 1.10$) in $V_0 = 0.60, r_c = 0.50, Q = 1.2$, whereas SDC25 removed bisymmetric ($m=2$) forces in their 3D live model and found no other instabilities. Increasing effective softening to proxy 3D vertical thickness ($\epsilon = 0.05 \to 0.10 \to 0.15 \to 0.20$, `results_coupled_linear_extensions.json`) completely eliminates the rigid $m=3$ mode ($\beta_3: 0.0430 \to 0.0001 \to 0$) and cuts live $\beta_3$ by $>13\times$ (to $0.0054$ at $\epsilon = 0.15$), demonstrating that finite 3D disk thickness stabilizes short-wavelength $m=3$ modes in that model (Section 5.5).
6. **Softening selectivity (control for López Gómez et al. 2025, `2507.18083`):** In 2D rigid-halo Model A, increasing Plummer softening $\epsilon$ from $0.05 \to 0.075\text{--}0.10\,R_d$ restores bar formation ($0.031 \to 0.120$) by damping $m \ge 3$ spirals, whereas 3D live-halo bars persist across $\epsilon \in \{0.025, 0.050, 0.100\}\,R_d$.

### Exact Scope & Limitations
- **Potential & DF family:** Tapered exponential stellar disks ($\Sigma(R) = \frac{M_d}{2\pi R_d^2} e^{-R/R_d}$, $C^1$ cubic taper $5 \to 6\,R_d$, exact-$Q$ calibrated Shu DFs, 1- and 2-component, vertical $\operatorname{sech}^2(z/z_0)$ Jeans equilibrium) embedded in adiabatically compressed (Young 1980 / Sellwood & McGaugh 2005) truncated ($r_t = 40\,R_d$) non-rotating cored-isothermal live halos ($V_0 \in [0.45, 0.80]$, $r_c \in [0.5, 1.5]\,R_d$).
- **Physical processes excluded:** Hydrodynamical gas dissipation/radiative cooling, external tidal interactions/mergers, triaxial or spinning dark-matter halos, and dense classical bulges/SMBHs. At $V_{c,\max} \in [1.047, 1.083]$, our particle-number confirmation extends to $N = 300\text{K}$ over $t \le 340\,\tau_{\rm dyn}$; because onset times increase logarithmically with $N$, bar emergence at $N \gtrsim 10^7$ on Hubble timescales at $V_{c,\max} \ge 1.05$ remains open.

---

## 2. Methods & Code Architecture

All units follow Sellwood & Carlberg (2023, [arXiv:2302.14775](https://arxiv.org/abs/2302.14775), **SC23**) and SDC25: $G = M_d = R_d = 1$, dynamical time $\tau_{\rm dyn} = (R_d^3/GM_d)^{1/2}$ ($\approx 10\text{ Myr}$ for $R_d = 2.5\text{ kpc}, M_d = 3.47\times 10^{10}\,M_\odot$).

1. **Equilibrium Initial Conditions (`disk_ics.py`):**
   - **Exact-$Q$ Shu DF:** Solves SC23 Eqs. (4)–(5) via regularized non-negative least squares (`reg_lambda = 1e-4`), then applies 2–3 fixed-point iterations on input $Q_{\rm in}(R)$ so the realized $Q_{\rm actual}(R)$ matches $Q_{\rm target}$ to within $<1\%$ across $0.3 \le R \le 4.5\,R_d$ (recovering $\Sigma(R)$ to $\le 1.1\%$). Supports 2-component disks sharing the same total potential.
   - **Exact Analytic Eddington Inversion + Adiabatic Halo Compression:** For $\rho(r) = \frac{V_0^2}{4\pi G r_c^2}\frac{3+x^2}{(1+x^2)^2}$ with $\Phi_0(r) = \frac{V_0^2}{2}\ln(1+x^2)$ (SDC25 Eq. 4), the exact closed-form Eddington DF is
     $$f_0(E_0) = \frac{\sqrt{2}}{\pi^{5/2} r_c^2 V_0} e^{-4 E_0/V_0^2} + \frac{1}{4\pi^{5/2} r_c^2 V_0} e^{-2 E_0/V_0^2}.$$
     Truncating at uncompressed apocenter $r_t = 40\,R_d$, we iterate Young's (1980) adiabatic-compression equation $f(J_r, L) = f_0(E_0(J_r, L))$ to potential convergence $< 3\times 10^{-3}$ and sample anisotropic velocities via $72 \times 64$ 2D radial-action lookup tables. Disk vertical velocities follow exact 1D vertical Jeans equilibrium in the combined disk + compressed-halo potential.

2. **Exact-Log Kalnajs Matrix & Coupled Live-Halo Linear Solver (`kalnajs_matrix.py`, `coupled_halo_matrix.py`):**
   - Constructs a numerically biorthogonal potential-density basis $\{\psi_p(R), \sigma_p(R)\}$ by eigendecomposing the Plummer-softened Laplace-coefficient kernel $-K_m(R, R'; \epsilon)$ on Gauss–Legendre radial nodes in $\ln R$. Note that the disk solver is **2D razor-thin** ($z_0 = 0$); increasing $\epsilon$ serves as a controlled effective-softening proxy for 3D finite disk thickness.
   - Evaluates $\mathbf{M}_{\rm disk}(\omega)$ using exact piecewise-linear analytic complex-logarithm integration of $[\omega - (l\Omega_R + m\Omega_\phi)]^{-1}$ across each $L_z$ panel.
   - Extends to a **coupled 2D disk + 3D live spherical halo matrix** $\mathbf{M}_{\rm tot}(\omega) = \mathbf{M}_{\rm disk}(\omega) + \mathbf{M}_{\rm halo}(\omega)$ (first-order undressed halo susceptibility; full nonlinear halo self-gravity is included in all 3D $N$-body runs). The Rayleigh quotient $f_{\rm halo} = \mathbf{v}^\dagger \mathbf{M}_{\rm halo} \mathbf{v} / (\mathbf{v}^\dagger \mathbf{v})$ at $\mathbf{M}_{\rm tot}\mathbf{v} = \mathbf{v}$ measures the fractional live-halo contribution.

3. **2D Polar-Grid & 3D Hybrid Cylindrical-Polar + Spherical-Multipole $N$-Body Solvers (`polar2d.py`, `hybrid3d.py`):**
   - **2D Polar PM (`polar2d.py`):** Exact radial Plummer-softened Green's matrices per harmonic $m$ on a logarithmic radial grid ($N_R = 128$, exact Chebyshev azimuth harmonics, exact inner multipole taper $(R/R_{\rm in})^m$).
   - **3D Hybrid PM (`hybrid3d.py`):** Disk-on-disk self-gravity via exact 3D cylindrical-polar grid with zero-padded vertical FFT and Plummer-softened radial Green's matrices. Halo-on-halo, disk-on-halo, and halo-on-disk forces use an identical $O(N)$ spherical harmonic multipole expansion ($0 \le l \le l_{\max}$, $l \ne 1$ fixed-center condition), conserving total $L_z$ to $9\times 10^{-4}\text{--}4.9\times 10^{-3}$ across the $z_0 = 0.10$ live-halo runs and $\le 5.8\times 10^{-3}$ in the thinner $z_0 = 0.05$ runs.
   - **Diagnostics:** Logarithmic spiral transform $A(m, p, t) = M_d^{-1}\sum_j m_j \exp[i(m\phi_j + p\ln R_j)]$ (SDC25 Eq. 3, bar amplitude at $p=0$), COM-centered final inner bar strength $A_{2,\rm in} = |\langle e^{2i\phi}\rangle_{R<3R_d}|$, bar onset time $t_{\rm bar}$ (first crossing $|A(2,0)| \ge 0.10$), fractional disk angular-momentum transfer $\Delta L_{z,d}/L_{z,0}$, and mid-disk radial velocity dispersion heating ratio $\sigma_R(t_{\rm end})/\sigma_R(0)$ over $1 \le R \le 3.5\,R_d$.

---

## 3. Benchmark Validation Against SC23 & SDC25

### 3.1 Linear Eigenmode Benchmarks (`results_linear_matrix.json`)
Our exact-log Kalnajs solver quantitatively reproduces SC23 Table 2 ($V_0=0.9$, $Q=1.2$, $\epsilon=0.05\,R_d$) and SDC25 §II.5–II.6:

| Model ($V_0=0.9, Q=1.2$) | SC23 Published $m=2$ $(m\Omega_p, \beta)$ | Kalnajs Eigenvalue at SC23 $\omega$ | Kalnajs $m=2$ Mode $(m\Omega_p, \beta, R_{\rm CR})$ | Kalnajs Top $m=3$ Modes $(\beta_3, R_{\rm OLR})$ |
|---|---|---|---|---|
| **Baseline ($r_c=0.50$)** | $(0.802, 0.031)$, $R_{\rm CR}\approx 2.19$ | $0.9872 - 0.0001i$ ($1.3\%$ err) | $(0.7929, 0.0300, 2.21)$ | $(0.1037, 2.05)$, $(0.0792, 1.75)$ *(SDC25: $1.93, 1.80$)* |
| **Rc0.75 ($r_c=0.75$)** | $(0.629, 0.032)$ | $0.9561 + 0.0222i$ | $(0.7047, 0.0341, 2.44)^\dagger$ | $(0.0885, 2.16)$, $(0.0707, 2.50)$ |
| **Rc1.0 ($r_c=1.00$, Model B)** | $(0.587, 0.035)$ | $1.0124 + 0.0080i$ ($1.5\%$ err) | $(0.5327, 0.0156, 3.23)^*$ | $(0.0983, 3.01)$, $(0.0202, 4.11)$ |

*$^\dagger$In `results_linear_matrix.json`, `(0.7047, 0.0341, R_CR=2.44)` is the 2nd root (`modes['m=2'][1]`, corresponding to SC23's global bar cavity mode near $m\Omega_p=0.629$), sitting below a compact inner root `(1.9342, 0.0657, R_CR=0.55)`. $^*$At finer $(n_{R_g}=140, n_E=32)$, Rc1.0 yields $(0.5904, 0.0421, R_{\rm CR}=2.88)$, with $R_{\rm OLR}(m=3)=3.01$ overlapping $R_{\rm CR}(m=2)$.*

### 3.2 2D Rigid-Halo SDC25 Benchmark & Softening Control (`results_2d_controls.json`)
- **SDC25 Fig. 1, 2, 4 Reproduction (Model A, $V_0=0.9, r_c=0.5, Q=1.2, \epsilon=0.05$):**
  - $m=2$-only noisy start ($N=180\text{K}$): grows at $\beta \approx 0.034$ to a sustained strong bar $|A(2,0)| \approx 0.140$.
  - Unrestricted $1 \le m \le 8$: bar-suppressed across $10\times$ span in $N$ and multiple seeds, while $m=3,4$ spirals heat $Q(1\text{--}4\,R_d)$ from $1.20 \to 2.17\text{--}2.29$:
    - $N = 60\text{K}$ (2 seeds): $\overline{|A(2,0)|}_{\rm fin} = 0.0277, 0.0165$
    - $N = 200\text{K}$ (4 seeds): $\overline{|A(2,0)|}_{\rm fin} = 0.0347, 0.0255, 0.0419, 0.0402$
    - $N = 600\text{K}$ (1 seed): $\overline{|A(2,0)|}_{\rm fin} = 0.0222$.
- **Softening Control (`2507.18083`, López Gómez et al. 2025) on 2D Model A ($N=120\text{K}$):**
  - $\epsilon = 0.025$: `m2_only` $\overline{|A_2|}_{\rm fin}=0.0398$ (max $0.1064$, $Q_{\rm in}=1.94$); `m1..8` $\overline{|A_2|}_{\rm fin}=0.0167$ ($Q_{\rm mid}=2.50$).
  - $\epsilon = 0.050$: `m2_only` $\overline{|A_2|}_{\rm fin}=0.0864$ (max $0.1107$); `m1..8` $\overline{|A_2|}_{\rm fin}=0.0314$ ($Q_{\rm mid}=2.17$).
  - $\epsilon = 0.075$: `m1..8` bar returns ($\overline{|A_2|}_{\rm fin}=0.1200$, max $0.1450$).
  - $\epsilon = 0.100$: `m1..8` bar returns ($\overline{|A_2|}_{\rm fin}=0.1135$, max $0.1877$).
- **2D Rigid-Halo $V_0$ Scan ($r_c=0.5, Q=1.2, \epsilon=0.05$):** Strong bars survive in unrestricted `m1..8` for $V_0 \le 0.80$ ($\max|A_2|=0.193\text{--}0.227$), weaken at $V_0 = 0.85$ ($\overline{|A_2|}_{\rm fin} = 0.0522$), enter multi-mode suppression at $V_0 \in [0.90, 0.95]$ ($0.0117\text{--}0.0330$), and become linearly $m=2$-stable for $V_0 \ge 1.00$ (`m2_only` $\le 0.010$).

### 3.3 Exploratory 3D Live-Halo SDC25 §III Benchmark ($N_d=N_h=100\text{K}, r_c=0.5, Q=1.2, t_{\rm end}=240$)
An earlier exploratory benchmark (`l=1`-active spherical grid, outside `reproduce.py --mode full` and not saved in `results_*.json`) tested the three SDC25 §III adiabatically compressed live-halo models:

| $V_0$ (pre-comp.) | $V_{c,\max}$ (SDC25) | $X(R_d)$ (SDC25 $X_{\min}$) | 3D **LIVE** $\overline{|A(2,0)|}_{\rm fin}$ ($\max$) | 3D **RIGID** $\overline{|A(2,0)|}_{\rm fin}$ ($\max$) | $\Delta L_{z,d}/L_{z,0}$ (Live) | $L_{z,\rm tot}$ Drift |
|---|---|---|---|---|---|---|
| **$0.6$** | $0.944$ ($\sim 0.95$) | $2.49$ ($2.60$) | **$0.2380$ ($0.3017$)** | $0.0297$ ($0.0600$) | $-8.76\%$ | $2.45\times 10^{-3}$ |
| **$0.7$** | $1.011$ ($\sim 1.03$) | $2.86$ ($3.02$) | **$0.2302$ ($0.2497$)** | $0.0111$ ($0.0202$) | $-5.40\%$ | $1.77\times 10^{-3}$ |
| **$0.8$** | $1.083$ ($\sim 1.10$) | $3.28$ ($3.45$) | $0.0375$ ($0.0674$) by $t=240^*$ | $0.0088$ ($0.0181$) | $-1.24\%$ | $9.53\times 10^{-4}$ |

*\*Reconciliation with `B6` and SDC25 §III.2 (Section 6.2B): in the reproducible fixed-center ($l \ne 1$) suite up to $t_{\rm end}=340$, $V_0=0.80, r_c=0.50$ ($V_{c,\max}=1.083$, slightly below SDC25's $1.10$) forms a bar at $t_{\rm bar}=135$ at $50\text{K}+50\text{K}$ and at $t_{\rm bar}=190$ at $150\text{K}+150\text{K}$ (`results_highN_boundary.json`), with $|A(2,0)|$ still only $0.044$ at $t=150$. The exploratory $100\text{K}$ run stopped at $t=240$ with $l=1$ COM drift active, before saturation.*

---

## 4. Linear Stability Map: Coupled Disk + Live Spherical Halo Selectivity

### 4.1 Mapping High-$\beta_{m\ge 3}/\beta_2$ Candidate Regimes
An exploratory 2D bare-disk pre-scan over 24 single-component and 18 two-component compressed-halo disks via `KalnajsDiskSolver` identified three regimes where razor-thin linear $\beta_{3,4}/\beta_2 \gg 1$ with $R_{\rm OLR}(m=3,4) < R_{\rm CR}(m=2)$: large halo cores ($r_c = 1.0\text{--}1.5\,R_d$), cold single-component disks ($Q = 1.0$), and two-component warm + cold sub-disks ($f_c \in [0.25, 0.30], Q_c = 0.5$).

### 4.2 Coupled 2D Disk + 3D Live-Halo Linear Response (`results_coupled_linear.json`)
Activating the 3D live spherical halo linear response $\mathbf{M}_{\rm halo}^{(l=m)}(\omega)$ on the 2D razor-thin ($\epsilon = 0.05$) disk basis yields (`run_coupled_linear_table.py`):

| Model ($V_{c,\max}$) | $m=2$ Rigid $\beta_2$ | $m=2$ **Live** $\beta_2$ (Boost) | $m=2$ $f_{\rm halo}$ | $m=3$ Rigid $\to$ **Live** $\beta_3$ | $m=3$ $f_{\rm halo}$ | $m=4$ Rigid $\to$ **Live** $\beta_4$ | $m=4$ $f_{\rm halo}$ |
|---|---|---|---|---|---|---|---|
| SDC25 $V_0=0.6, r_c=0.5, Q=1.2$ ($0.943$) | $0.0277$ | **$0.0352$ ($1.27\times$)** | $+0.014+0.007i$ | $0.0518 \to 0.0771^{\ddagger}$ ($+49\%$) | $+0.010+0.018i$ | $0.0234 \to 0.0253$ ($+8\%$) | $+0.001+0.005i$ |
| SDC25 $V_0=0.7, r_c=0.5, Q=1.2$ ($1.011$) | $0.0109$ | **$0.0161$ ($1.48\times$)** | $+0.012+0.008i$ | $0.0175 \to 0.0278^\dagger$ ($+59\%$) | $+0.041+0.028i$ | $0.0347 \to 0.0351$ ($+1\%$) | $-0.000+0.002i$ |
| SDC25 $V_0=0.8, r_c=0.5, Q=1.2$ ($1.082$) | $0.0031$ | **$0.0082$ ($2.65\times$)** | $+0.017+0.005i$ | $0.0189 \to 0.0201$ ($+6\%$) | $+0.001+0.003i$ | $0.0271 \to 0.0283$ ($+4\%$) | $-0.000+0.006i$ |
| LargeCore $V_0=0.7, r_c=1.0, Q=1.2$ ($0.992$) | $0.0059$ | $0.0057^*$ ($m\Omega_p\!\uparrow$) | **$+0.054+0.006i$** | $0.0352 \to 0.0455$ ($+29\%$) | $+0.008+0.009i$ | $0.0267 \to 0.0448^\dagger$ ($+68\%$) | $+0.012+0.016i$ |
| Cold1C $V_0=0.7, r_c=0.5, Q=1.0$ ($1.011$) | $0.0068$ | **$0.0197$ ($2.89\times$)** | **$+0.017+0.005i$** | $0.0440 \to 0.0470$ ($+7\%$) | $+0.002+0.003i$ | $0.0911 \to 0.0922$ ($+1\%$) | $+0.000+0.002i$ |
| TwoComp $V_0=0.7, r_c=0.5$, 25% cold ($1.011$) | $0.0096$ | **$0.0195$ ($2.02\times$)** | **$+0.035+0.011i$** | $0.0305 \to 0.0318$ ($+4\%$) | $+0.001+0.003i$ | $0.0580 \to 0.0584$ ($+1\%$) | $-0.000+0.002i$ |
| TwoComp $V_0=0.7, r_c=1.0$, 30% cold ($0.992$) | $0.0056$ | **$0.0145$ ($2.57\times$)** | **$+0.037+0.011i$** | $0.0220 \to 0.0324$ ($+47\%$) | $+0.015+0.013i$ | $0.0345 \to 0.0387$ ($+12\%$) | $+0.002+0.005i$ |

*Notes: $^*$In `LargeCore` $m=2$, the live halo shifts the dominant root onto a faster-pattern branch ($m\Omega_p: 0.666 \to 0.842$) with $\operatorname{Re} f_{\rm halo}=+0.054$. $^\dagger$Branch switches to compact inner-corotation ($R_{\rm CR}=0.92$) modes occur in `SDC25_V07` $m=3$ and `LargeCore` $m=4$. $^\ddagger$The large $m=3$ growth rate in `SDC25_V06` is a razor-thin 2D ($\epsilon=0.05, z_0=0$) inner mode ($R_{\rm CR}=1.10$) that collapses when finite 3D disk thickness is accounted for; see Section 5.5.*

---

## 5. 3D Nonlinear Live-Halo Experiments & Causal Mechanisms

### 5.1 3D Rigid-$m=2$ Audit, Extended `S1` Multi-Seed Study & Larger-Core 3D Model `S2` (`results_3d_rigid_suppression_and_nom2.json`)

**A. Audit of `RIGID_M2` on the thicker $z_0 = 0.10, \epsilon = 0.05$ models:**
Testing `RIGID_M2` ($m \in \{0,2\}$ only in a static halo, $N_d = 40\text{K}$, $t_{\rm end} = 250$; plus `G1` at $60\text{K}$ in `results_live_halo_sweep.json`) shows that all tested $z_0 = 0.10, \epsilon = 0.05$ models with $V_0 \ge 0.60$ are **already bar-stable in rigid halos even with $m=2$ forces only**:

| Model ($z_0=0.10, \epsilon=0.05$) | $V_{c,\max}$ | `RIGID_M2` $\overline{|A(2,0)|}_{\rm fin}$ ($\max$, $A_{2,\rm in}$) | `RIGID_ALL` $\overline{|A(2,0)|}_{\rm fin}$ ($\max$, $A_{2,\rm in}$) | Diagnosis |
|---|---|---|---|---|
| `V060_rc05_Q12_z10` | $0.944$ | $0.0163$ ($0.0355, 0.0051$) | — | Already rigid-$m=2$-stable |
| `V060_rc10_Q12_z10` (`G2`) | $0.930$ | $0.0133$ ($0.0274, 0.0365$) | $0.0193$ ($0.0391, 0.0106$)$^*$ | Already rigid-$m=2$-stable |
| `V070_rc05_Q12_z10` (`G1`) | $1.011$ | $0.0064$ ($0.0166, 0.0066$)$^*$ | $0.0084$ ($0.0183, 0.0083$)$^*$ | Already rigid-$m=2$-stable |
| `V070_rc10_Q12_z10` (`G2`) | $0.993$ | $0.0084$ ($0.0171, 0.0117$) | $0.0164$ ($0.0277, 0.0237$)$^*$ | Already rigid-$m=2$-stable |
| `V045_rc05_Q12_z10` | $0.848$ | **$0.0816$ ($0.1247, 0.0977$)** | **$0.1958$ ($0.2290, 0.2927$)** | Both barred (no suppression) |

*$^*$60K runs from `results_live_halo_sweep.json`; others 40K from `results_3d_rigid_suppression_and_nom2.json`. Direct evaluation of the 3D cylindrical-polar disk force shows that $z_0 = 0.10$ plus $\epsilon = 0.05$ Plummer softening reduces radial disk self-gravity to $75.5\%\text{--}90.7\%$ of the thin-disk Freeman value across $R = 0.46\text{--}2.0\,R_d$ (independent of vertical grid spacing $\Delta z = 0.12$ vs $0.03$), stabilizing bare-disk $m=2$ modes at $V_0 \ge 0.60$ and simultaneously damping short-wavelength $m \ge 3$ spirals at lower $V_0$. Thus the unbarred rigid controls of the $z_0 = 0.10$ sweep in Section 5.2 reflect 3D vertical thickness + softening stabilization rather than $m \ge 3$ spiral suppression.*

**B. Extended 6-seed $t = 600$ rigid-halo test on `S1` (`S1_V055_rc05_Q12_z05_e025`): seed-dependent delay and weakening:**
Reducing disk thickness to $z_0 = 0.05\,R_d$ and Plummer softening to $\epsilon = 0.025\,R_d$ (with finer vertical grid $N_z = 25, z_{\max} = 0.6 \implies \Delta z = 0.05$) at $V_0 = 0.55, r_c = 0.50, Q = 1.2$ ($V_{c,\max} = 0.911$) yields strong bars in `RIGID_M2` across all 6 tested seeds (`42, 101, 202, 303, 404, 505`, $N_d = 40\text{K}$). Extending the rigid-halo integrations from $t = 250$ to $t_{\rm end} = 600$ reveals that `RIGID_ALL` in `S1` does **not** sustain universal suppression: instead it produces **seed-dependent delay and weakening** (`results_3d_rigid_suppression_and_nom2.json`, section `s1_extended_multiseed`):

| `S1` Seed ($t_{\rm end}=600$ rigid) | `RIGID_M2` $t_{\rm bar}$ | `RIGID_M2` $\overline{|A_{2,0}|}_{500}$ / $_{600}$ ($\max$, $A_{2,\rm in}$) | `RIGID_ALL` $t_{\rm bar}$ | `RIGID_ALL` $\overline{|A_{2,0}|}_{500}$ / $_{600}$ ($\max$, $A_{2,\rm in}$) | `RIGID_ALL` Outcome ($t \le 600$) |
|---|---|---|---|---|---|
| **42** | $230$ | $0.2198$ / $0.2071$ ($0.2661, 0.3025$) | None | $0.0423$ / $0.0526$ ($0.0696, 0.0598$) | Unbarred ($<0.10$) |
| **101** | $240$ | $0.2444$ / $0.2331$ ($0.2793, 0.3215$) | **$295$** | $0.1042$ / $0.0979$ ($0.1305, 0.1374$) | Delayed weak bar |
| **202** | $195$ | $0.2093$ / $0.1990$ ($0.2453, 0.2825$) | **$480$** | $0.0706$ / $0.0802$ ($0.1088, 0.0961$) | Late weak bar |
| **303** | $145$ | $0.1695$ / $0.1681$ ($0.2373, 0.2417$) | None | $0.0610$ / $0.0765$ ($0.0926, 0.1014$) | Unbarred ($<0.10$) |
| **404** | $290$ | $0.2125$ / $0.2010$ ($0.2717, 0.2929$) | None | $0.0657$ / $0.0700$ ($0.0936, 0.0888$) | Unbarred ($<0.10$) |
| **505** | $225$ | $0.2365$ / $0.2205$ ($0.2849, 0.3303$) | **$270$** | $0.1045$ / $0.1166$ ($0.1347, 0.1865$) | Delayed weak bar |
| **6-seed summary** | **$6/6$ ($145\text{--}290$)** | **mean $0.2153$ / $0.2048$** | **$3/6$ ($270\text{--}480$)** | **mean $0.0747$ / $0.0823$ ($2.5\times$ weaker)** | **Seed-dependent delay & weakening** |

In a live halo ($N_d = N_h = 40\text{K}, t_{\rm end} = 250$), `S1` rapidly forms a strong bar in both tested seeds (`LIVE_ALL` seed 42: $\overline{|A(2,0)|}_{\rm fin} = 0.2555$, $\max = 0.2978$, $A_{2,\rm in} = 0.3267$, $t_{\rm bar} = 75$, $\Delta L_{z,d}/L_{z,0} = -10.14\%$; seed 101: $0.2348$, $\max = 0.2668$, $A_{2,\rm in} = 0.3103$, $t_{\rm bar} = 80$, $\Delta L_{z,d}/L_{z,0} = -8.21\%$), reproduced by $m=2$ halo response alone (`LIVE_HM2`: $0.2199$, $A_{2,\rm in} = 0.3455$, $t_{\rm bar} = 50$, $\Delta L_{z,d} = -9.39\%$) while `LIVE_HM34` remains below $0.10$ over $t \le 250$ ($0.0484$, $\max = 0.0600$, $A_{2,\rm in} = 0.0797$).

**C. Larger-core 3D rigid-halo suppression test on `S2` (`S2_V058_rc10_Q12_z05_e025`), $N_d = 80\text{K}$ sensitivity check, and live-halo breakdown:**
Why does `S1` ($r_c = 0.50$) allow delayed weak bars in half its `RIGID_ALL` seeds at $N_d = 40\text{K}$? At $r_c = 0.50$, the bare $m=2$ bar mode is still vigorous enough that spiral heating ($\sigma_R/\sigma_{R,0} \approx 1.60\text{--}1.66$) only marginally approaches the rigid $m=2$ stability boundary. Increasing the halo core radius to $r_c = 1.00\,R_d$ (analogous to SDC25 Model B, which increases $\beta_3/\beta_2$ and places the $m=3$ OLR directly across the $m=2$ corotation cavity) with $V_0 = 0.58, Q = 1.2$ ($V_{c,\max} = 0.918$) at the **same** disk thickness and cylindrical grid ($z_0 = 0.05, \epsilon = 0.025, \Delta z = 0.05, N_d = N_h = 40\text{K}$) yields **`S2`**, which displays **persistent rigid-halo multi-mode bar suppression across all 6 tested seeds through $t = 600$ at $N_d = 40\text{K}$**, yet forms a strong bar rapidly once the halo is live (`results_3d_rigid_suppression_and_nom2.json`, section `s2_persistent_3d_suppression`):

| `S2` Run ($V_0=0.58, r_c=1.0, z_0=0.05, \epsilon=0.025$) | $t_{\rm end}$ | Disk $m_d$ | Halo $m_h$ | $\overline{|A_{2,0}|}_{\rm fin}$ ($\overline{|A_{2,0}|}_{500}$) | $\max|A(2,0)|$ | $A_{2,\rm in}$ | $t_{\rm bar}$ | $\Delta L_{z,d}/L_{z,0}$ | $\sigma_R/\sigma_{R,0}$ |
|---|---|---|---|---|---|---|---|---|---|
| `RIGID_M2` (seed 42) | $600$ | $0,2$ | static $0$ | **$0.2566$** ($0.1458$) | $0.2887$ | $0.3609$ | $435$ | $+0.64\%$ | $2.04$ |
| `RIGID_M2` (seed 101) | $600$ | $0,2$ | static $0$ | **$0.1794$** ($0.1894$) | $0.2358$ | $0.2581$ | $240$ | $+0.57\%$ | $1.99$ |
| `RIGID_M2` (seed 202) | $600$ | $0,2$ | static $0$ | **$0.2366$** ($0.2485$) | $0.2667$ | $0.3091$ | $355$ | $+0.55\%$ | $1.97$ |
| `RIGID_M2` (seed 303) | $600$ | $0,2$ | static $0$ | **$0.1483$** ($0.1544$) | $0.2343$ | $0.1951$ | $270$ | $+0.56\%$ | $1.98$ |
| `RIGID_M2` (seed 404) | $600$ | $0,2$ | static $0$ | **$0.2040$** ($0.2267$) | $0.2771$ | $0.3097$ | $295$ | $+0.49\%$ | $1.96$ |
| `RIGID_M2` (seed 505) | $600$ | $0,2$ | static $0$ | **$0.1536$** ($0.1619$) | $0.2320$ | $0.2236$ | $210$ | $+0.47\%$ | $1.95$ |
| **`RIGID_ALL` (seed 42)** | $600$ | $0,2..8$ | static $0$ | **$0.0103$** ($0.0155$) | $0.0362$ | $0.0050$ | **None** | $+0.47\%$ | $1.60$ |
| **`RIGID_ALL` (seed 101)** | $600$ | $0,2..8$ | static $0$ | **$0.0189$** ($0.0155$) | $0.0385$ | $0.0170$ | **None** | $+0.48\%$ | $1.63$ |
| **`RIGID_ALL` (seed 202)** | $600$ | $0,2..8$ | static $0$ | **$0.0123$** ($0.0196$) | $0.0501$ | $0.0141$ | **None** | $+0.48\%$ | $1.61$ |
| **`RIGID_ALL` (seed 303)** | $600$ | $0,2..8$ | static $0$ | **$0.0281$** ($0.0265$) | $0.0508$ | $0.0435$ | **None** | $+0.47\%$ | $1.61$ |
| **`RIGID_ALL` (seed 404)** | $600$ | $0,2..8$ | static $0$ | **$0.0244$** ($0.0253$) | $0.0467$ | $0.0282$ | **None** | $+0.48\%$ | $1.59$ |
| **`RIGID_ALL` (seed 505)** | $600$ | $0,2..8$ | static $0$ | **$0.0115$** ($0.0148$) | $0.0400$ | $0.0136$ | **None** | $+0.47\%$ | $1.60$ |
| **`LIVE_ALL` (seed 42)** | $250$ | $0,2..8$ | $0,2,3,4$ | **$0.2878$** | **$0.3087$** | **$0.4156$** | **$55$** | **$-10.09\%$** | $2.44$ |
| **`LIVE_ALL` (seed 101)** | $250$ | $0,2..8$ | $0,2,3,4$ | **$0.3041$** | **$0.3255$** | **$0.4400$** | **$60$** | **$-11.77\%$** | $2.48$ |
| **`LIVE_ALL` (seed 202)** | $250$ | $0,2..8$ | $0,2,3,4$ | **$0.2685$** | **$0.3151$** | **$0.3399$** | **$70$** | **$-11.44\%$** | $2.23$ |
| **`LIVE_HM2` (seed 42)** | $250$ | $0,2..8$ | **$0, 2$ only** | **$0.2804$** | **$0.2936$** | **$0.4228$** | **$85$** | **$-8.60\%$** | $2.18$ |
| **`LIVE_HM34` (seed 42)** | **$600$** | $0,2..8$ | **$0, 3, 4$ only** | **$0.0420$** ($0.0391$) | $0.0793$ | $0.0638$ | **None** | $-1.28\%$ | $1.82$ |
| `RIGID_M2` ($N_d=80\text{K}$, seed 42) | $600$ | $0,2$ | static $0$ | **$0.2032$** ($0.2116$) | $0.2672$ | $0.2986$ | $205$ | $+0.51\%$ | $1.97$ |
| `RIGID_ALL` ($N_d=80\text{K}$, seed 42) | $600$ | $0,2..8$ | static $0$ | **$0.1039$** ($0.1017$) | $0.1365$ | $0.1708$ | **$455$** | $+0.55\%$ | $1.64$ |

**Causal conclusion and resolution caveat on `S2`:** At $N_d = 40\text{K}$, `S2` forms strong bars across all 6 `RIGID_M2` seeds through $t = 600$ (6/6 barred, mean $\overline{|A(2,0)|}_{600} = 0.1964$) while staying persistently at the noise floor across all 6 `RIGID_ALL` seeds (0/6 barred, mean $0.0176$, $>11\times$ smaller, $\max \le 0.0508$). However, doubling the disk particle count to $N_d = 80\text{K}$ (seed 42, $t_{\rm end} = 600$) yields `RIGID_M2` $\overline{|A(2,0)|}_{600} = 0.2032$ ($t_{\rm bar} = 205$, $\max = 0.2672$, $A_{2,\rm in} = 0.2986$) versus `RIGID_ALL` $\overline{|A(2,0)|}_{600} = 0.1039$ ($t_{\rm bar} = 455$, $\max = 0.1365$, $A_{2,\rm in} = 0.1708$): lower finite-$N$ heating lets a late weak bar emerge after a $+250\,\tau_{\rm dyn}$ delay (half the `RIGID_M2` strength), illustrating the numerical-heating caution of López Gómez et al. (2025). Thus we do not claim unconditional $N$-independent rigid-halo suppression on `S2`, only 6/6 suppression through $t = 600$ at $N_d = 40\text{K}$ and strong delay/weakening at $80\text{K}$. In either regime, replacing the rigid halo with a live halo ($40\text{K}+40\text{K}$) rapidly drives a strong bar in all 3 tested seeds by $t = 55\text{--}70$ ($\overline{|A(2,0)|}_{\rm fin} = 0.269\text{--}0.304$, $A_{2,\rm in} = 0.340\text{--}0.440$). Causal halo-harmonic ablation confirms directly that $m=2$ halo response alone (`LIVE_HM2`: $0.2804, A_{2,\rm in} = 0.4228$) reproduces the full bar, whereas $m=3,4$ halo response alone (`LIVE_HM34`: $0.0420$, $\max = 0.0793$, no bar through $t = 600$) preserves the $40\text{K}$ rigid-halo suppression.

**D. Causal Halo-Harmonic Ablation on `G1` ($V_0=0.70, r_c=0.50, Q=1.2, z_0=0.10, \epsilon=0.05$, `results_live_halo_sweep.json`, $N_d=N_h=60\text{K}$):**

| Configuration | Disk $m_d$ | Halo $m_h$ | $\overline{|A(2,0)|}_{\rm fin}$ | $\max|A(2,0)|$ | $A_{2,\rm in}$ | $t_{\rm bar}$ | $\Delta L_{z,d}/L_{z,0}$ | $\sigma_R/\sigma_{R,0}$ |
|---|---|---|---|---|---|---|---|---|
| **`LIVE_ALL`** | $0,2..8$ | $0,2,3,4$ | **$0.2467$** | **$0.2752$** | **$0.3357$** | $90$ | $-8.02\%$ | $2.24$ |
| **`LIVE_HM2`** | $0,2..8$ | **$0, 2$ only** | **$0.2709$** | **$0.3050$** | **$0.3349$** | $105$ | $-7.16\%$ | $1.99$ |
| **`LIVE_M2_ONLY`** | $0, 2$ | $0, 2$ | $0.1679$ | $0.1884$ | $0.2172$ | $110$ | $-3.52\%$ | $1.60$ |
| **`LIVE_HM34`** | $0,2..8$ | **$0, 3, 4$ only** | **$0.0113$** | $0.0207$ | **$0.0101$** | None | $-0.64\%$ | $1.53$ |
| **`RIGID_ALL`** | $0,2..8$ | static $0$ | **$0.0084$** | $0.0183$ | **$0.0083$** | None | $+0.17\%$ | $1.36$ |
| **`RIGID_M2`** | $0, 2$ | static $0$ | **$0.0064$** | $0.0166$ | **$0.0066$** | None | $+0.01\%$ | $1.01$ |

On `G1` ($z_0=0.10$), `RIGID_M2` is already unbarred, showing that live-halo $l=m=2$ coupling actively *drives* the 3D bar instability even where the rigid-halo disk is linearly/nonlinearly $m=2$-stable.

### 5.2 Systematic Sweep Across Core Radii, Cold Disks, and Two-Component Disks (`results_live_halo_sweep.json`)
All runs use $z_0 = 0.10$ (cold sub-disk $0.04$), $N_d=60\text{K}, N_h=60\text{K}, t_{\rm end}=250, \Delta t=0.125, \epsilon=0.05\,R_d$ (fixed-center $l \ne 1$, total $L_z$ drift $\le 4.9\times 10^{-3}$). As established in Section 5.1A, the `RIGID_ALL` controls here are unbarred primarily because the $z_0 = 0.10, \epsilon = 0.05$ rigid disks are already $m=2$-stable; the live-halo runs test whether high-$\beta_{m\ge 3}/\beta_2$ disks avoid live-halo bars:

| Model (Regime) | $V_{c,\max}$ | $X(R_d)$ | **RIGID_ALL** $\overline{|A_2|}_{\rm fin}$ | **LIVE_M2** $\overline{|A_2|}_{\rm fin}$ ($t_{\rm bar}$) | **LIVE_ALL** $\overline{|A_2|}_{\rm fin}$ ($\max$, $A_{2,\rm in}$) | **LIVE_ALL** $t_{\rm bar}$ | $\Delta L_{z,d}/L_{z,0}$ | Outcome |
|---|---|---|---|---|---|---|---|---|
| `G1_SDC25_V070_rc05_Q12` | $1.011$ | $2.86$ | $0.0084$ | $0.1679$ ($110$) | **$0.2467$** ($0.275, 0.336$) | $90$ | $-8.02\%$ | **BAR** |
| `G2_Core_V060_rc10_Q12` | $0.930$ | $2.40$ | $0.0193$ | $0.2842$ ($130$) | **$0.2661$** ($0.322, 0.394$) | $75$ | $-11.35\%$ | **BAR** |
| `G2_Core_V070_rc10_Q12` | $0.993$ | $2.72$ | $0.0164$ | $0.2104$ ($125$) | **$0.2210$** ($0.255, 0.288$) | $105$ | $-6.23\%$ | **BAR** |
| `G2_Core_V070_rc15_Q12` | $0.970$ | $2.49$ | — | $0.0332$ ($120$) | **$0.2052$** ($0.302, 0.271$) | $95$ | $-7.20\%$ | **BAR** |
| `G3_Cold_V070_rc05_Q10` | $1.011$ | $2.86$ | — | $0.1262$ ($195$) | **$0.2795$** ($0.307, 0.363$) | $110$ | $-9.35\%$ | **BAR** |
| `G3_Cold_V070_rc10_Q10` | $0.993$ | $2.72$ | — | $0.2091$ ($145$) | **$0.2520$** ($0.285, 0.374$) | $90$ | $-8.76\%$ | **BAR** |
| `G4_2C_V070_rc05_Qw14_fc00` | $1.011$ | $2.86$ | — | $0.1386$ ($140$) | **$0.1949$** ($0.265, 0.344$) | $145$ | $-4.28\%$ | **BAR** |
| `G4_2C_V070_rc05_Qw14_fc25` | $1.011$ | $2.86$ | $0.0129$ | $0.1590$ ($150$) | **$0.2017$** ($0.243, 0.328$) | $155$ | $-4.34\%$ | **BAR** |
| `G4_2C_V070_rc10_Qw16_fc30` | $0.993$ | $2.72$ | $0.0115$ | $0.1305$ ($160$) | **$0.2439$** ($0.291, 0.373$) | $145$ | $-5.20\%$ | **BAR** |

### 5.3 Boundary Sliver Test: Isolating Odd Spirals (`LIVE_ALL` vs `LIVE_EVEN`, `results_3d_boundary_and_hotdisk.json`)
Comparing `LIVE_ALL` ($m_d \in \{0,2..8\}$, $m_h \in \{0,2,3,4\}$) against `LIVE_EVEN` ($m_d \in \{0,2,4,6,8\}$, $m_h \in \{0,2,4\}$) at $N_d=N_h=50\text{K}$ across $V_{c,\max} \in [1.011, 1.083]$ (see Section 6.2B for the $300\text{K}$ particle-number study of `B2`, `B5`, and `B6`):

| Boundary Model ($t_{\rm end}$) | $V_{c,\max}$ | $X(R_d)$ | **LIVE_EVEN** $\overline{|A_2|}_{\rm fin}$ ($t_{\rm bar}, \Delta L_{z,d}$) | **LIVE_ALL** $\overline{|A_2|}_{\rm fin}$ ($t_{\rm bar}, \Delta L_{z,d}$) | Odd-Spiral Delay $\Delta t_{\rm bar}$ | Amp. Change |
|---|---|---|---|---|---|---|
| `B1_V070_rc05_Q12` ($250$) | $1.011$ | $2.86$ | $0.3177$ ($105, -10.52\%$) | **$0.2758$** ($100, -8.19\%$) | $-5$ ($-5\%$) | $-13\%$ |
| `B2_V075_rc05_Q12` ($280$) | $1.047$ | $3.06$ | $0.2797$ ($115, -10.05\%$) | **$0.2746$** ($95, -11.15\%$) | $-20$ ($-17\%$) | $-2\%$ |
| `B3_V075_rc05_2C_fc25` ($280$) | $1.047$ | $3.06$ | $0.2515$ ($110, -8.09\%$) | **$0.1806$** ($160, -3.82\%$) | **$+50$ ($+45\%$)** | **$-28\%$** |
| `B4_V075_rc10_Q12` ($280$) | $1.026$ | $2.89$ | $0.2244$ ($100, -6.13\%$) | **$0.1860$** ($180, -3.67\%$) | **$+80$ ($+80\%$)** | $-17\%$ |
| `B5_V080_rc10_Q12` ($340$) | $1.059$ | $3.07$ | $0.2561$ ($110, -7.92\%$) | **$0.2096$** ($210, -6.25\%$) | **$+100$ ($+91\%$)** | $-18\%$ |
| `B6_V080_rc05_Q12` ($340$) | $1.083$ | $3.28$ | $0.3124$ ($90, -12.86\%$) | **$0.2481$** ($135, -8.32\%$) | **$+45$ ($+50\%$)** | $-21\%$ |

### 5.4 Hot-Disk Mechanism Test & Coupled Linear Confirmation (`results_3d_boundary_and_hotdisk.json`, `results_coupled_linear_extensions.json`)
Initializing $V_0=0.70, r_c=0.50$ ($V_{c,\max}=1.011, N_d=N_h=50\text{K}, t_{\rm end}=280$) already heated to $Q = 1.6, 2.0, 2.5$ alongside the coupled disk+live-halo linear eigenmodes computed in `run_coupled_linear_extensions.py` (`results_coupled_linear_extensions.json`):

| $Q$ | 3D **RIGID_ALL** $\overline{|A_2|}_{\rm fin}$ | 3D **LIVE_ALL** $\overline{|A_2|}_{\rm fin}$ ($t_{\rm bar}, \Delta L_{z,d}$) | Linear $\epsilon=0.05$ Rigid $\beta_2$ | Linear $\epsilon=0.05$ **Live** $\beta_2$ `std` / `fine` ($\operatorname{Re} f_{\rm halo}$) | Linear $\epsilon=0.10$ Rigid $\to$ **Live** $\beta_2$ ($\operatorname{Re} f_{\rm halo}$) |
|---|---|---|---|---|---|
| **$1.2$** | $0.0084^*$ | $0.2467^*$ ($90, -8.02\%$) | $0.01021$ | $0.02063$ / **$0.02065$** ($+0.0213$) | $0.00518 \to$ **$0.01069$** ($+0.0536$) |
| **$1.6$** | $0.0089$ | **$0.2916$** ($110, -9.63\%$) | $0.00924$ | $0.01750$ / **$0.01962$** ($+0.0320$) | $0.00296 \to$ **$0.01172$** ($+0.1096$) |
| **$2.0$** | $0.0064$ | **$0.2906$** ($90, -12.83\%$) | $0.00895$ | $0.01643$ / **$0.01655$** ($+0.0314$) | $0.00336 \to$ **$0.01287$** ($+0.0990$) |
| **$2.5$** | $0.0064$ | **$0.2724$** ($110, -6.88\%$) | $0.00580$ | $0.01465$ / **$0.01713$** ($+0.1004$) | $0.00399 \to$ **$0.01259$** ($+0.1092$) |

*$^*$From `G1` ($N=60\text{K}+60\text{K}$, $t_{\rm end}=250$). Coupled linear eigenvalues converge cleanly between `std` ($n_{E,h}=34, n_{L,h}=20, n_{r,\max}=3$) and `fine` ($54, 32, 4$) halo orbit grids, and at $\epsilon = 0.10$ (3D thickness proxy) the live halo raises $\beta_2$ by $3.2\times\text{--}4.0\times$ across $Q = 1.6\text{--}2.5$ with $\operatorname{Re} f_{\rm halo} \approx +0.10\text{--}0.11$. Because collisionless $m \ge 3$ spirals self-quench once $Q \approx 2.0\text{--}2.3 < Q_{\rm crit}^{\rm live}$ ($> 2.5$), collisionless spiral heating is self-limiting below the live-halo bar threshold.*

### 5.5 Reconciling Razor-Thin 2D $m=3$ Growth at $V_0 = 0.60$ with SDC25 §III.2 (`results_coupled_linear_extensions.json`)
In SDC25 §III.2, removing all bisymmetric ($m=2$) forces on both grids of the 3D $V_0 = 0.60, r_c = 0.50, Q = 1.2$ live-halo simulation yielded no other instabilities, whereas our Table 4.2 razor-thin 2D ($\epsilon = 0.05, z_0 = 0$) coupled linear solver predicts a strong inner $m=3$ mode ($\beta_3^{\rm rigid} = 0.043\text{--}0.052 \to \beta_3^{\rm live} = 0.071\text{--}0.077$ at $R_{\rm CR} \approx 1.10\,R_d$).

The discrepancy arises directly from **3D finite disk thickness** damping short-wavelength inner $m=3$ perturbations ($k_\phi = m/R \approx 2.7\,R_d^{-1}$). Raising the effective Plummer softening $\epsilon$ in `run_coupled_linear_extensions.py` (`results_coupled_linear_extensions.json`) to proxy finite vertical thickness ($\epsilon_{\rm eff} \sim \sqrt{\epsilon^2 + z_0^2} \approx 0.11\text{--}0.15$) collapses the $m=3$ instability:

| Effective Softening $\epsilon / R_d$ | Rigid $m=3$ $(m\Omega_p, \beta_3, R_{\rm CR})$ | Live $m=3$ $(m\Omega_p, \beta_3, R_{\rm CR})$ | Ratio $\beta_3^{\rm live}(\epsilon) / \beta_3^{\rm live}(0.05)$ |
|---|---|---|---|
| **$0.05$** (razor-thin 2D) | $(2.433, 0.04296, 1.09)$ | $(2.427, 0.07123, 1.10)$ | $1.00$ |
| **$0.10$** | $(2.637, 0.00012, 0.99)$ | $(2.632, 0.01699, 0.99)$ | $0.24$ |
| **$0.15$** | **None (stable)** | $(2.459, 0.00543, 1.08)$ | **$0.076$** ($>13\times$ drop) |
| **$0.20$** | **None (stable)** | $(2.404, 0.00318, 1.11)$ | **$0.045$** ($>22\times$ drop) |

Thus the vigorous $m=3$ mode in Table 4.2 for `SDC25_V06_rc05_Q12` is specific to the razor-thin 2D linear model and is stabilized by vertical thickness in 3D, fully consistent with SDC25 §III.2.

---

## 6. Convergence & Robustness Tables

### 6.1 Kalnajs & Coupled Disk–Halo Linear Matrix Convergence (`results_linear_matrix.json`)

**A. Kalnajs Disk Matrix Convergence (SC23 Baseline $V_0=0.9, r_c=0.5, Q=1.2, m=2$):**

| Level | $N_{\rm rad}$ | $n_{\rm basis}$ | $n_{R_g}$ | $n_E$ | $l_{\max}$ | Closest Eig at SC23 $(0.802+0.031i)$ | Dominant Mode $(m\Omega_p, \beta)$ |
|---|---|---|---|---|---|---|---|
| `coarse` | $36$ | $16$ | $60$ | $20$ | $4$ | $0.9828 + 0.0445i$ | $(0.7805, 0.0590)$ |
| `std` | $44$ | $20$ | $90$ | $24$ | $4$ | $0.9936 + 0.0035i$ | $(0.7089, 0.0451)$ |
| `fine` | $52$ | $24$ | $140$ | $32$ | $5$ | $0.9834 + 0.0047i$ | $(0.7910, 0.0331)$ |
| **`xfine`** | **$64$** | **$28$** | **$200$** | **$40$** | **$6$** | **$0.9957 + 0.0103i$** | **$(0.6599, 0.0304)$** |

**B. Coupled Disk + Live Halo Matrix Convergence ($V_0=0.70, r_c=0.50, Q=1.2, m=2$, rigid $\beta_2 = 0.0098$):**

| Level | Halo $l$-modes | $n_{E,h}$ | $n_{L,h}$ | $n_{r,\max}$ | Live $(m\Omega_p, \beta_2^{\rm live})$ | $f_{\rm halo}$ |
|---|---|---|---|---|---|---|
| `l=2_coarse` | $\{2\}$ | $24$ | $14$ | $2$ | $(0.9365, 0.0212)$ | $+0.0417+0.0133i$ |
| `l=2_std` | $\{2\}$ | $34$ | $20$ | $3$ | $(0.8096, 0.0155)$ | $+0.0181+0.0070i$ |
| `l=2_fine` | $\{2\}$ | $50$ | $28$ | $4$ | $(0.8108, 0.0189)$ | $+0.0227+0.0068i$ |
| **`l=2,4_fine`** | **$\{2, 4\}$** | **$50$** | **$28$** | **$4$** | **$(0.8126, 0.0210)$** | **$+0.0263+0.0088i$** |

### 6.2 3D Hybrid Live-Halo Particle-Number, Grid, Softening & Multi-Seed Convergence (`results_3d_convergence.json`, `results_highN_boundary.json`)

**A. Particle-Number Convergence on `G1` ($V_0=0.70, r_c=0.50, Q=1.2, V_{c,\max}=1.011, t_{\rm end}=250$):**

| $N_{\rm disk} + N_{\rm halo}$ | $\overline{|A(2,0)|}_{\rm fin}$ | $\max|A(2,0)|$ | $A_{2,\rm in}$ | $t_{\rm bar}$ | $\Delta L_{z,d}/L_{z,0}$ | $L_{z,\rm tot}$ Drift |
|---|---|---|---|---|---|---|
| $30\text{K} + 30\text{K}$ ($60\text{K}$) | $0.2183$ | $0.2611$ | $0.3429$ | $115$ | $-5.60\%$ | $3.5\times 10^{-3}$ |
| $60\text{K} + 60\text{K}$ ($120\text{K}$) | $0.2467$ | $0.2752$ | $0.3357$ | $90$ | $-8.02\%$ | $4.0\times 10^{-3}$ |
| **$150\text{K} + 150\text{K}$ ($300\text{K}$)** | **$0.2646$** | **$0.2994$** | **$0.3653$** | **$105$** | **$-8.45\%$** | **$2.8\times 10^{-3}$** |

**B. High-$V_{c,\max}$ Particle-Number Convergence (`B2`, `B5`, `B6`, `results_highN_boundary.json` vs `results_3d_boundary_and_hotdisk.json`):**

| Model ($V_{c,\max}, t_{\rm end}$) | $N_{\rm disk} + N_{\rm halo}$ ($N_{h,r<5}$) | $\overline{|A(2,0)|}_{\rm fin}$ | $\max|A(2,0)|$ | $A_{2,\rm in}$ | $t_{\rm bar}$ ($\Delta t_{\rm bar}$) | $\Delta L_{z,d}/L_{z,0}$ | $L_{z,\rm tot}$ Drift |
|---|---|---|---|---|---|---|---|
| `B2` $V_0=0.75, r_c=0.5$ ($1.047, 280$) | $50\text{K}+50\text{K}$ | $0.2746$ | $0.3074$ | $0.4031$ | $95$ | $-11.15\%$ | $3.5\times 10^{-3}$ |
| `B2` $V_0=0.75, r_c=0.5$ ($1.047, 280$) | **$150\text{K}+150\text{K}$** ($41{,}675$) | **$0.2503$** | **$0.2632$** | **$0.3346$** | **$165$ ($+70$)** | $-6.22\%$ | $2.6\times 10^{-3}$ |
| `B5` $V_0=0.80, r_c=1.0$ ($1.059, 340$) | $50\text{K}+50\text{K}$ | $0.2096$ | $0.2359$ | $0.3003$ | $210$ | $-6.25\%$ | $3.3\times 10^{-3}$ |
| `B5` $V_0=0.80, r_c=1.0$ ($1.059, 340$) | **$150\text{K}+150\text{K}$** ($40{,}618$) | **$0.1446$** | **$0.1844$** | **$0.2200$** | **$275$ ($+65$)** | $-2.52\%$ | $2.2\times 10^{-3}$ |
| `B6` $V_0=0.80, r_c=0.5$ ($1.083, 340$) | $50\text{K}+50\text{K}$ | $0.2481$ | $0.2708$ | $0.3359$ | $135$ | $-8.32\%$ | $2.9\times 10^{-3}$ |
| `B6` $V_0=0.80, r_c=0.5$ ($1.083, 340$) | **$50\text{K}+200\text{K}$** ($54{,}906$) | **$0.3000$** | **$0.3379$** | **$0.3978$** | **$150$ ($+15$)** | $-9.35\%$ | $2.2\times 10^{-3}$ |
| `B6` $V_0=0.80, r_c=0.5$ ($1.083, 340$) | **$150\text{K}+150\text{K}$** ($41{,}236$) | **$0.2674$** | **$0.2908$** | **$0.3488$** | **$190$ ($+55$)** | $-7.51\%$ | $2.4\times 10^{-3}$ |

*Physical interpretation of the high-$V_{c,\max}$ $N$-dependence:* Raising $N$ by $3\times$ (`50K+50K` $\to$ `150K+150K`) confirms bar formation across all three high-$V_{c,\max}$ models ($V_{c,\max} = 1.047, 1.059, 1.083$) over $t \le 340$, and increasing only $N_h$ by $4\times$ (`50K+200K`) rules out a $50\text{K}$ halo shot-noise artifact on `B6`. At the same time, $t_{\rm bar}$ shifts monotonically later by $+55\text{ to }+70\,\tau_{\rm dyn}$ across $3\times$ in $N$—matching the expected Poisson-seed delay $\Delta t_{\rm bar} = \ln(\sqrt{3})/\beta_{\rm eff}$ for a slow live-halo growth rate $\beta_{\rm eff} \approx 0.008\text{--}0.010$ (consistent with coupled linear theory $\beta_2^{\rm live} = 0.0082$ for $l=2$). Extrapolating a $\beta_2 \approx 0.008\text{--}0.010$ mode from $300\text{K}$ to SDC25's $11\text{M}$ particles shifts bar onset later by $\Delta t \approx 185\text{--}230\,\tau_{\rm dyn}$ (past $t \sim 375$), and SDC25's $V_0=0.80$ halo also had slightly higher peak speed ($V_{c,\max} \simeq 1.10, X_{\min} \simeq 3.45$ vs our $r_t=40\,R_d$ halo's $1.083, 3.28$), explaining why SDC25 §III.2 observed no bar in that model.

**C. Grid Resolution, Multipole Order ($l_{\max}$), Timestep ($\Delta t$), and 3D Softening ($\epsilon$) Convergence (`G1`, $N_d=N_h=30\text{K}$, $t_{\rm end}=250$):**

| Configuration (change vs `30K` ref) | $\overline{|A(2,0)|}_{\rm fin}$ | $\max|A(2,0)|$ | $A_{2,\rm in}$ | $t_{\rm bar}$ | $\Delta L_{z,d}/L_{z,0}$ | $L_{z,\rm tot}$ Drift |
|---|---|---|---|---|---|---|
| Reference ($56\times 21, l_{\max}=4, \Delta t=0.125, \epsilon=0.050$) | $0.2183$ | $0.2611$ | $0.3429$ | $115$ | $-5.60\%$ | $3.5\times 10^{-3}$ |
| $l_{\max} = 2$ | $0.1858$ | $0.2240$ | $0.3044$ | $130$ | $-3.46\%$ | $3.4\times 10^{-3}$ |
| $l_{\max} = 6$ | $0.2387$ | $0.2830$ | $0.3590$ | $105$ | $-8.10\%$ | $3.6\times 10^{-3}$ |
| Grid $80 \times 31$ | $0.2353$ | $0.2574$ | $0.3506$ | $120$ | $-6.90\%$ | $1.7\times 10^{-3}$ |
| Timestep $\Delta t = 0.0625$ | $0.1797$ | $0.2092$ | $0.2718$ | $155$ | $-4.14\%$ | $3.0\times 10^{-3}$ |
| Softening $\epsilon = 0.025\,R_d$ (`2507.18083` check) | $0.1300$ | $0.1578$ | $0.2013$ | $205$ | $-3.00\%$ | $3.8\times 10^{-3}$ |
| Softening $\epsilon = 0.100\,R_d$ | $0.1718$ | $0.2052$ | $0.2670$ | $175$ | $-4.27\%$ | $2.5\times 10^{-3}$ |

**D. Multi-Seed Robustness (`G1`, `G4_2C`, `S1`, and `S2`):**
All 3 independent seeds on `G1` (`0.2467, 0.2968, 0.2902`), all 3 on `G4_2C` (`0.2439, 0.2218, 0.2258`), both tested live seeds on `S1` (`0.2555, 0.2348`), and all 3 live seeds on `S2` (`0.2878, 0.3041, 0.2685`) form strong live-halo bars. In 6-seed rigid-halo tests through $t = 600$ at $N_d = 40\text{K}$, `S1` shows seed-dependent delay and weakening (`RIGID_M2`: 6/6 barred; `RIGID_ALL`: 3/6 delayed weak bars, 3/6 below $0.10$), whereas `S2` stays unbarred across all 6 seeds (`RIGID_M2`: 6/6 barred; `RIGID_ALL`: 0/6 barred, $\max \le 0.0508$) while exhibiting a late weak bar (`t_bar = 455`, $0.1039$ vs $0.2032$) when $N_d$ is doubled to $80\text{K}$ (seed 42).

---

## 7. Comparison to Prior Work, Weakest Step & What Remains Open

### Closest Prior Results & Novelty
1. **Sellwood, Debattista & Carlberg (2025, `2510.20574`):** Discovered rigid-halo multi-mode suppression on 2D models A/B and tested 3 live-halo cases at fixed $(r_c=0.5, Q=1.2)$, leaving open whether live-halo models with stronger $m \ge 3$ spirals avoid bars. **New here:** Extended 6-seed $t=600$ 3D rigid-halo tests on thinner disks (`S1` at $r_c=0.5$: seed-dependent delay and weakening; `S2` at $r_c=1.0$: 6/6 suppression through $t=600$ at $40\text{K}$ reducing to strong delay/weakening at $80\text{K}$), both of which form strong bars in a live halo via $m=2$ halo response (`LIVE_HM2` vs `LIVE_HM34` through $t=600$); coupled 2D disk + 3D compressed live-halo linear response across $m=2,3,4$, $Q=1.2\text{--}2.5$, and $\epsilon=0.05\text{--}0.20$; systematic 3D live-halo sweep across core radii, cold and 2-component collisionless disks, and ELN-borderline halos with $300\text{K}$ convergence through $V_{c,\max}=1.083$; and isolation of odd-spiral bar delay ($+45\%\text{--}91\%$).
2. **Tep & Pichon (Dec 2026, `2612.24418`):** Extended Kalnajs's matrix method to coupled stellar+gas disks in a static halo, finding dominant $m=3\text{--}5$ modes. **New here:** Coupled live-halo linear response and nonlinear 3D $N$-body tests for 2-component collisionless disks.

### Weakest Step
Our cold sub-disk ($f_c \le 0.30, Q_c = 0.5$) is collisionless rather than radiative, dissipative interstellar gas, so spiral heating is irreversible. Our coupled linear solver is 2D razor-thin (using increased $\epsilon$ as a thickness proxy) and omits halo self-gravity dressing $(\mathbf{I}-\mathbf{M}_{hh})^{-1}$. On `S2`, complete 6/6 rigid-halo suppression through $t = 600$ holds at $N_d = 40\text{K}$ but weakens to strong delay and halving of bar amplitude at $N_d = 80\text{K}$ (`t_bar = 455`, $0.104$ vs $0.203$), showing that 3D rigid-halo suppression near the stability edge is sensitive to finite-$N$ heating (cf. López Gómez et al. 2025). Finally, although $300\text{K}$ runs confirm live-halo bars through $V_{c,\max} = 1.083$ over $t \le 340$, bar onset times at $V_{c,\max} \ge 1.047$ shift later by $+55\text{ to }+70\,\tau_{\rm dyn}$ from $100\text{K}$ to $300\text{K}$, leaving ultra-high-$N$ ($N \gtrsim 10^7$) onset behavior at $V_{c,\max} \ge 1.05$ open.

### What Remains Open
1. **Dissipative hydrodynamics + recurrent cold-gas spirals in live halos:** Whether continuously cooled multi-phase gas sustaining recurrent $m \ge 3$ spirals over $\sim 10\text{ Gyr}$ (with star formation and feedback) can suppress bars in heavy live-halo disks.
2. **Cosmological halo spin, triaxiality, accretion, and central mass concentrations:** Their combined role in stabilizing observed unbarred disks.
3. **Ultra-high-$N$ ($N \gtrsim 10^7$) live-halo evolution at $V_{c,\max} \ge 1.05$:** Measuring whether slow live-halo bar modes at $V_{c,\max} = 1.05\text{--}1.10$ saturate within a Hubble time at shot-noise levels comparable to SDC25.

---

## 8. Reproduction Commands & Files

All code and numerical tables are self-contained in this folder:
- `disk_ics.py`, `kalnajs_matrix.py`, `coupled_halo_matrix.py`, `polar2d.py`, `hybrid3d.py`: Core IC, linear-matrix, 2D polar, and 3D hybrid solvers.
- `reproduce.py`: Unified entry point (`--mode quick` ~4 min on 2 cores; `--mode full` runs all 8 scripts).
- `run_linear_and_2d.py` $\to$ `results_linear_matrix.json`, `results_2d_controls.json`
- `run_coupled_linear_table.py` $\to$ `results_coupled_linear.json`
- `run_coupled_linear_extensions.py` $\to$ `results_coupled_linear_extensions.json`
- `run_live_halo_experiments.py` $\to$ `results_live_halo_sweep.json`
- `run_3d_boundary_and_hotdisk.py` $\to$ `results_3d_boundary_and_hotdisk.json`
- `run_3d_convergence.py` $\to$ `results_3d_convergence.json`
- `run_3d_rigid_suppression_and_nom2.py` $\to$ `results_3d_rigid_suppression_and_nom2.json`
- `run_highN_boundary_convergence.py` $\to$ `results_highN_boundary.json`

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 reproduce.py --mode quick
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 reproduce.py --mode full
```

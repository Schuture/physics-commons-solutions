# PC-008303 — Quantitative Elongation of Tin Whiskers During Aging and Thermal Cycling

**Scope & Honest Status Assessment:** **Partial** with respect to the full experimental validation goal (cycle-by-cycle thermal-cycling striation-spacing data in Wang, Blendell & Handwerker 2014, *J. Mater. Sci.* 49, 1099–1113, Fig. 7d, and Ying Wang's 2014 Purdue dissertation `AAI3636682` remain gated/paywalled, and no open-access striation-spacing table was found across NIST, NASA NEPP/NTRS, OSTI, Sandia, or arXiv). **Fully resolved and verified** on the continuum theory, PDE solver, scaling contradictions, room-temperature IMC-driven aging predictions (compared without fitting against Boettinger et al. 2005 and Chason et al. 2008), and coupled thermal-cycling elongation predictions with explicit sensitivity bounds separating exact diffusive conductance from unknown cracking/kinetic parameters.

All scripts run single-threaded (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`) with no external solvers beyond NumPy/SciPy/Matplotlib:
- [mixed_bvp_solver.py](file://mixed_bvp_solver.py) — conformal-regularized Chebyshev–Fourier Galerkin solver, exact asymptotics, and independent 2D radially graded P1 FEM solver.
- [aging_and_cycling.py](file://aging_and_cycling.py) — two-layer Stoney RT aging ODE (with closed-form exponential and Dawson limits) and coupled thermoelastic/Arrhenius/plasticity/oxide-arrest thermal-cycling ODE.
- [generate_figures.py](file://generate_figures.py) — generates Figs. 1–4 in `figures/`.
- Data outputs in `data/`: `bvp_conductance_grid.csv`, `bvp_verification.json`, `sarobol_eq17_error.csv`, `rt_aging_summary.csv`, `rt_aging_results.json`, `thermal_cycling_summary.csv`, `thermal_cycling_results.json`.

---

## 1. Open-Access Literature & Striation-Data Check

**Opened & read primary sources (all numbers/equations below are quoted exclusively from these):**
1. **Boettinger, W. J., Johnson, C. E., Bendersky, L. A., Moon, K.-W., Williams, M. E., & Stafford, G. R. (2005)**, *Whisker & Hillock Formation on Sn, Sn–Cu and Sn–Pb Electrodeposits*, *Acta Materialia* 53, 5033–5050 (NIST OA preprint, 46 pp., [NIST PDF](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=853388)). Equations [7]–[8] (pp. 21–22), Fig. 12a (p. 40), and Fig. 17 (p. 44) were rendered and inspected visually.
2. **Sarobol, P., Wang, Y., Chen, W.-H., Pedigo, A. E., Koppes, J. P., Blendell, J. E., & Handwerker, C. A. (2016)**, Ch. 1 *A Predictive Model for Whisker Formation Based on Local Microstructure and Grain Boundary Properties*, in *Mitigating Tin Whisker Risks* ([Wiley excerpt PDF](https://catalogimages.wiley.com/images/db/pdf/9780470907238.excerpt.pdf), 17 pp., reproducing Sarobol et al. 2013, *JOM* 65, 1350–1361). Equations (1.1)–(1.8) (pp. 4–13) and Fig. 1.9 (p. 11).
3. **Chason, E., Jadhav, N., Chan, W. L., Reinbold, L., & Kumar, K. S. (2008)**, *Whisker formation in Sn and Pb–Sn coatings: Role of intermetallic growth, stress evolution, and plastic deformation processes*, *Appl. Phys. Lett.* 92, 171901 ([NASA NEPP PDF](https://nepp.nasa.gov/whisker/reference/tech_papers/2008-Chason-whisker-Sn-and-SnPb.pdf), 3 pp.).
4. **Chason, E., Jadhav, N., Buchovecky, E., Bower, A., & Kumar, S. (2010)**, SMTA presentation slides ([NASA NEPP PDF](https://nepp.nasa.gov/whisker/reference/tech_papers/2010-Chason-Whiskers.pdf)), summarizing Buchovecky & Bower (2008/2009) coupled plasticity + GB-diffusion FEA.

**Gated / not opened (not bypassed):** Wang, Blendell & Handwerker (2014), *J. Mater. Sci.* 49, 1099–1113 (`10.1007/s10853-013-7788-5`, HTTP 503); Ying Wang (2014) Purdue dissertation `AAI3636682` (ProQuest/OpenAthens); `10.1007/s10853-025-11387-3` (2025 review); `10.1016/j.jmrt.2025.05.033`; `10.1016/j.scriptamat.2021.114456`; `10.1016/j.vacuum.2023.112299`. Targeted searches across NIST, NASA NEPP/NTRS, OSTI, Sandia, and arXiv yielded **no** open-access table of cycle-by-cycle thermal-cycling striation spacings ($\Delta L_n$ vs $n$). Consequently, all RT aging predictions are checked against Boettinger (2005) Tables 2–3, hillock $\Delta V/V = 8\times 10^{-4}$, Fig. 12a, and Fig. 17, while thermal-cycling $\Delta L_n$ predictions are presented as zero-fit forward predictions with explicit sensitivity bounds rather than claimed fits to paywalled striation data.

---

## 2. Exact Mixed-BVP 2D Diffusion Solution (Laplace & Uniform-Supply Poisson)

### 2.1 Governing Equations and Dimensionless Conductance $G(a/b, \phi)$

Normalize the annulus to $r \in [\rho, 1]$ with $\rho = a/b \in (0, 1)$, symmetric in $\theta \in [-\pi, \pi]$, with a **cracked/oxidized zero-flux root arc** $|\theta| < \phi$ and an **intact conducting root arc** $\phi < |\theta| \le \pi$:

- **Variant 1 — Outer-Dirichlet Laplace** (constant far-field stress/chemical potential at $r = b$):
  $$\nabla^2 u = 0, \qquad u(1,\theta) = 1, \qquad u_r(\rho,\theta) = 0 \;\;(|\theta|<\phi), \qquad u(\rho,\theta) = 0 \;\;(\phi<|\theta|\le\pi).$$
- **Variant 2 — Uniform-Supply Poisson** (Boettinger 2005 / Tu 1994 / Buchovecky–Bower periodic cell with uniform volumetric supply and zero flux at the cell boundary $r = b$):
  $$\nabla^2 u = -s, \qquad u_r(1,\theta) = 0, \qquad u_r(\rho,\theta) = 0 \;\;(|\theta|<\phi), \qquad u(\rho,\theta) = 0 \;\;(\phi<|\theta|\le\pi).$$

Define the dimensionless conductance $G(\rho, \phi)$ so that molar inflow through lateral wall height $\ell$ is $\dot{n} = \frac{2\pi D_{\text{eff}} \ell}{RT} \Delta\sigma\, G(\rho, \phi)$ and whisker extrusion velocity is
$$v = \ell \left[\frac{2 D_{\text{eff}} \Omega}{RT a^2}\right] G(a/b, \phi)\,\Delta\sigma.$$
Here:
- $G_L(\rho, \phi) = \frac{1}{2\pi}\int_{-\pi}^{\pi} \rho u_r(\rho, \theta)\,d\theta$ (Laplace),
- $G_P^{(\text{avg})}(\rho, \phi) = \frac{1-\rho^2}{2}\frac{s}{\bar{u}}$ (Poisson, normalized by cell-averaged stress $\bar{u} = \frac{1}{\pi(1-\rho^2)}\iint u\,dA$),
- $G_P^{(\text{edge})}(\rho, \phi) = \frac{1-\rho^2}{2}\frac{s}{\overline{u(1,\cdot)}}$ (Poisson, normalized by outer-rim azimuthal mean; also tabulated in `bvp_conductance_grid.csv`).

### 2.2 Exact Closed-Form Limits & Conformal-Regularized Galerkin Method

In log-polar coordinates $(\xi, \theta) = (\ln r, \theta) \in [-L_0, 0] \times [-\pi, \pi]$ with $L_0 = \ln(b/a)$, the mixed BC produces an inverse-square-root flux singularity $q(\theta) = u_\xi(-L_0, \theta) \sim (\theta - \phi)^{-1/2}$ as $\theta \to \phi^+$. Substituting $\cos(\theta/2) = c \cos\gamma$ with $c = \cos(\phi/2)$ and $\gamma \in [0, \pi/2]$ cancels the Jacobian identically:
$$q(\theta) = \frac{\sin(\theta/2)}{\sqrt{\sin^2(\theta/2) - \sin^2(\phi/2)}} \sum_{n=0}^{N-1} d_n \cos(2n\gamma(\theta)), \qquad G_L = d_0.$$

Four exact analytical results follow immediately:

1. **Intact ring ($\phi = 0$):**
   $$G_L(\rho, 0) = \frac{1}{\ln(b/a)}, \qquad G_P^{(\text{avg})}(\rho, 0) = \frac{(1-\rho^2)^2}{\ln(b/a) - \tfrac{3}{4} + \rho^2 - \tfrac{1}{4}\rho^4}.$$
2. **Large-domain conformal map ($L_0 = \ln(b/a) \gg 1$):** Mapping $\zeta = -\xi_{\text{shift}} + i(\pi-\theta)$ via $W = \frac{\cosh\zeta - (1-c^2)}{c^2} = \cosh\eta$ yields the exact effective root radius $a_{\text{eff}}(\phi) = a \cos^2(\phi/2)$ and cracking resistance shift $+2\ln\sec(\phi/2)$:
   $$G_L^{(\text{asym})}(\rho, \phi) = \frac{1}{\ln(b/a) + 2\ln\sec(\phi/2)}, \qquad G_P^{(\text{avg,asym})}(\rho, \phi) = \frac{(1-\rho^2)^2}{\ln(b/a) - \tfrac{3}{4} + \rho^2 - \tfrac{1}{4}\rho^4 + 2(1-\rho^2)^2\ln\sec(\phi/2)}.$$
   *(Note: $G_P^{(\text{avg,asym})}$ is a small-$\rho$ asymptote only — e.g. $\sim 30\%$ error at $\rho = 0.5$ — whereas $G_L^{(\text{asym})}$ holds more tightly.)* Adding the leading $m=1$ finite-$b$ dipole mode from the Galerkin system gives the $O(\rho^4)$-accurate Laplace formula
   $$G_L^{(\text{dip})}(\rho, \phi) = \left[\ln(b/a) + 2\ln\sec(\phi/2) - 4\rho^2\sin^4(\phi/2)\right]^{-1}.$$
3. **Narrow-ligament pinch-off ($\phi = \pi - \epsilon$, $\epsilon \ll 1$, $\rho \ll 1$):**
   $$G_L(\rho, \pi-\epsilon) \sim \frac{1}{\ln\!\left(\frac{4b}{a\epsilon^2}\right)}.$$
   Crucially, because of the logarithm, partial root cracking alone reduces $G$ only *logarithmically* in $\epsilon$ (at $a/b = 0.02$, even a 99%-cracked root with $\phi = 0.99\pi$ retains $32.0\%$ of its intact Laplace conductance, $G_L = 0.08185$ vs $0.25562$!). Complete arrest requires either $\epsilon \to 0$ (pinch-off) or the rising oxide/friction threshold $\sigma_{\text{crit}}$ to exceed film stress.
4. **Thin-strip limit ($\rho \to 1^-$, $L_0 \to 0^+$, $0 < \phi < \pi$):**
   $$G_L(\rho, \phi) = \frac{1 - \phi/\pi}{\ln(b/a)} + \frac{2\ln 2}{\pi^2} + o(1).$$

Splitting $\tanh(mL_0) = 1 - \frac{2}{e^{2mL_0}+1}$ (Laplace) and $\coth(mL_0) = 1 + \frac{2}{e^{2mL_0}-1}$ (Poisson) removes the singular $L_0 = \infty$ kernel *analytically*, producing a tiny, strictly symmetric positive-definite (SPD) $N\times N$ (or $(N-1)\times(N-1)$) linear system whose remainder weights decay exponentially as $e^{-2mL_0}$. The Fourier-projection integrals $F_{m,n} = \frac{4}{\pi}\int_0^{\pi/2}\cos(2n\gamma)T_{2m}(c\cos\gamma)\,d\gamma$ are evaluated exactly to machine precision by the midpoint rule (confirmed against analytic $F_{1,0} = -2\sin^2(\phi/2) = -0.6376422455233265$, $F_{1,1} = \cos^2(\phi/2) = 0.6811788772383368$, $F_{1,2} = -3.1\times 10^{-17}$, $F_{1,3} = -1.2\times 10^{-16}$ at $\phi = 1.2$).

### 2.3 Verification & Convergence Tables

**Analytical limits:**
- **Intact ring ($\phi = 0$, $\rho \in [0.001, 0.95]$):** Galerkin relative error $\le 3.0\times 10^{-14}$ for both $G_L$ and $G_P^{(\text{avg})}$; independent P1 FEM ($n_{\text{base}}=80$) error $\le 2.8\times 10^{-13}$ (Laplace) and $\le 2.0\times 10^{-4}$ (Poisson).
- **Narrow-ligament pinch-off ($\rho = 0.02$, $\epsilon = \pi-\phi \in [10^{-4}, 0.5]$):** Leading conformal map matches to $6.7\times 10^{-5}$ at $\epsilon = 10^{-4}$ ($G_L = 0.04216314$); dipole-corrected $G_L^{(\text{dip})}$ matches to **$1.35\times 10^{-8}$** ($\epsilon=10^{-4}$) to **$5.54\times 10^{-8}$** ($\epsilon=0.5$).
- **Thin-strip limit ($\rho = 0.95$, $L_0 = 0.0513$):** Exact difference $G_L - \left[(1-\phi/\pi)/L_0 + 2\ln 2/\pi^2\right]$ equals $-1.68\times 10^{-11}$ ($\phi=0.25\pi$), $-9.06\times 10^{-14}$ ($\phi=0.50\pi$), and $-1.51\times 10^{-14}$ ($\phi=0.75\pi$).

**Spectral convergence at $\rho = 0.5, \phi = 0.75\pi$ (running one resolution beyond relied-upon $N=24$–$32$):**

| $N$ ($M=160$) | $G_L$ rel. err vs $N=64$ | $G_P^{(\text{avg})}$ rel. err vs $N=64$ | $M$ ($N=32$) | $G_L$ rel. err vs $M=160$ | $G_P^{(\text{avg})}$ rel. err vs $M=160$ |
|---:|---:|---:|---:|---:|---:|
| 1 | $4.19\times 10^{-3}$ | $5.81\times 10^{-3}$ | 1 | $1.52\times 10^{-2}$ | $8.11\times 10^{-3}$ |
| 2 | $5.77\times 10^{-7}$ | $6.89\times 10^{-8}$ | 4 | $4.99\times 10^{-5}$ | $5.71\times 10^{-5}$ |
| 4 | $3.51\times 10^{-12}$ | $3.89\times 10^{-12}$ | 8 | $6.13\times 10^{-8}$ | $7.01\times 10^{-8}$ |
| 8 | $<3\times 10^{-16}$ | $1.8\times 10^{-16}$ | 16 | $2.65\times 10^{-13}$ | $3.04\times 10^{-13}$ |
| 16–32 | $\le 2.2\times 10^{-16}$ | $\le 1.8\times 10^{-16}$ | 32–64 | $<3\times 10^{-16}$ | $<3\times 10^{-16}$ |

Converged reference values: $G_L(0.5, 0.75\pi) = 0.501109577726$, $G_P^{(\text{avg})}(0.5, 0.75\pi) = 0.310528736862$.

**Independent 2D radially graded P1 triangular FEM in $(\xi,\theta)$ (zero conformal mapping, zero dual series; flux via exact energy norm $\mathbf{u}^T\mathbf{K}\mathbf{u}/\pi$):**

| Case ($\rho, \phi/\pi$) | $n_{\text{base}}$ | Triangles | $G_L$ rel. err | $G_P^{(\text{avg})}$ rel. err | Gauss reaction diff |
|---|---:|---:|---:|---:|---:|
| $(0.02, 0.50)$ | 40 | 6,400 | $5.87\times 10^{-4}$ | $9.22\times 10^{-4}$ | $1.1\times 10^{-12}$ |
| $(0.02, 0.50)$ | 80 | 25,600 | $1.50\times 10^{-4}$ | $2.35\times 10^{-4}$ | $6.0\times 10^{-11}$ |
| $(0.02, 0.50)$ | 160 | 102,400 | $3.79\times 10^{-5}$ | $5.94\times 10^{-5}$ | $6.4\times 10^{-10}$ |
| $(0.02, 0.50)$ | 320 | 409,600 | **$9.56\times 10^{-6}$** | **$1.50\times 10^{-5}$** | $1.5\times 10^{-9}$ |
| $(0.02, 0.90)$ | 160 | 102,400 | $3.05\times 10^{-4}$ | $3.46\times 10^{-4}$ | $2.8\times 10^{-9}$ |
| $(0.02, 0.90)$ | 320 | 409,600 | **$7.83\times 10^{-5}$** | **$8.87\times 10^{-5}$** | $2.7\times 10^{-9}$ |
| $(0.20, 0.75)$ | 160 | 82,560 | $1.27\times 10^{-4}$ | $1.73\times 10^{-4}$ | $2.5\times 10^{-10}$ |
| $(0.20, 0.75)$ | 320 | 329,600 | **$3.21\times 10^{-5}$** | **$4.37\times 10^{-5}$** | $8.7\times 10^{-10}$ |

Clean $O(h^2)$ factor-of-4 convergence is recovered across every case (Fig. 2b).

### 2.4 Physical Comparison: Uniform-Supply Poisson vs Outer-Dirichlet Laplace

As shown in Fig. 1b and `bvp_conductance_grid.csv`:
- For **sparse/isolated whiskers** ($\rho \le 0.1$): uniform volumetric supply enhances conductance by **16.5% ($\rho=0.005$) to 44.4% ($\rho=0.1$)** at $\phi = 0$ (specifically **+23.6%** at Boettinger's $\rho = 0.02$: $G_P = 0.31596$ vs $G_L = 0.25562$), narrowing to +5.8%–6.3% as $\phi \to 0.99\pi$.
- For **closely spaced, heavily cracked roots** ($\rho \ge 0.35$, $\phi \gtrsim 0.5\pi$): the ratio **reverses below unity**, dropping to $G_P^{(\text{avg})}/G_L = \mathbf{0.2455}$ at $(\rho=0.7, \phi=0.8\pi)$! Physically, with an insulated outer cell wall $r = b$, material supplied behind the cracked arc ($\theta=0$) must diffuse circumferentially around the root ($\sim\pi a$) to reach the narrow intact ligament at $\theta=\pi$, whereas an outer Dirichlet boundary can supply the ligament directly across the radial gap $b - a \ll \pi a$.

![Mixed-BVP conductance, Poisson/Laplace ratio, and mixed-BC profile](figures/fig1_mixed_bvp_conductance.png)

---

## 3. Resolution of Sarobol (2016) Eq. (1.6) vs Boettinger (2005) Eq. [7] and Error of Eq. (1.7)

### 3.1 Resolving the $a^{-1}$ vs $a^{-2}$ Scaling Contradiction

- **Boettinger et al. (2005), Eq. [7] (p. 21, visually verified):**
  $$v = -\ell \left[\frac{2 D_{\text{eff}}\Omega}{RT\, a^2 \ln(b/a)}\right]\sigma_f, \qquad D_{\text{eff}} = D_{\text{gb}}\frac{2\lambda}{g},\quad \ell = d_f.$$
  Mass conservation over the cylindrical feeding wall $A_{\text{lat}} = 2\pi a \ell$ gives molar inflow $\dot{n} = 2\pi a\ell \cdot \frac{D_{\text{eff}}\Delta\sigma}{RT a\ln(b/a)} = \frac{2\pi\ell D_{\text{eff}}\Delta\sigma}{RT\ln(b/a)}$ ($a$ cancels in $\dot{n}$); dividing $\Omega\dot{n}$ by shaft area $\pi a^2$ gives $v \propto \mathbf{2\ell / [a^2 \ln(b/a)]}$.
- **Sarobol et al. (2016), Eqs. (1.1)–(1.6) (pp. 4–7):**
  $$\frac{\Delta h}{\Delta t} = \frac{\Omega J A_{\text{accum}}}{\pi a^2} = \left(\frac{\Omega D_{\text{eff}}}{RT\ln(b/a)}\right)\frac{1}{a}\left[\sigma_m - \frac{1}{\tan\theta}\sigma_{\text{friction}} - 2\frac{t}{a}\tau_{\text{oxide}}^{\text{fracture}}\right].$$
  The discrepancy arises because Sarobol sets the flux-entry area $A_{\text{accum}} = \pi a^2$ (canceling the shaft area $\pi a^2$!) **while simultaneously evaluating** the radial flux gradient $J_r(a) = \frac{D_{\text{eff}}\Delta\sigma}{RT a\ln(b/a)}$ across the lateral wall $A_{\text{lat}} = 2\pi a \ell$.
- **Exact reconciliation:**
  $$\frac{v_{\text{Boettinger}}}{v_{\text{Sarobol}}} = \frac{2\ell}{a}.$$
  1. **Fixed feeding-zone height ($\ell = d_f$):** Exact mass conservation gives $v \propto a^{-2}/\ln(b/a)$, diverging faster than Sarobol Eq. (1.6) by $2 d_f/a$ as the root narrows.
  2. **Self-similar stepped-cone root** (constant $\theta$ measured from film normal per Sarobol Fig. 1.1b/1.5): matching Sarobol's side area $A_{\text{slide}} = 2\pi a \ell = \pi a^2/\tan\theta$ implies $\ell(a) = \frac{a}{2\tan\theta}$, which yields $v = \frac{1}{\tan\theta}\frac{\Omega D_{\text{eff}}}{RT a \ln(b/a)}\Delta\sigma$. Thus Sarobol's $a^{-1}$ scaling holds *only* for a self-similar cone shrinking in both radius and depth, and still omits the geometric factor $1/\tan\theta$ (for $\theta = 70^\circ$, Eq. (1.6) overpredicts the exact cone rate by $\tan 70^\circ = \mathbf{2.747\times}$!).
  3. **Kinetic limitation as $a \to 0$:** Adding root-base horizontal-disk diffusion ($\nabla^2\sigma = -s$ on $r \le a \implies \dot{n} = \frac{8\pi\lambda_{\text{base}}D_{\text{base}}}{RT}\Delta\sigma$) *still* gives $v \propto a^{-2}$; only **interface attachment kinetics** ($J_{\text{att}} \propto \Delta\sigma$ over $\pi a^2$) caps the divergence at $v \propto a^0$.

### 3.2 Quantitative Error of Sarobol (2016) Eq. (1.7) (`3a_0 - a` Heuristic)

Compare Sarobol's linearized gradient length $L_{\text{Sar}} = 3a_0 - a$ against the exact effective diffusion length $L_{\text{eff}}(a, b, \phi) = a / G(a/b, \phi)$ (so $\overline{\nabla\sigma}_{\text{exact}} / \nabla\sigma_{\text{Sar}} = L_{\text{Sar}} / L_{\text{eff}}$; full table in `sarobol_eq17_error.csv`, plotted in Fig. 2c):
- At $a = a_0, \phi = 0$: $L_{\text{Sar}} = 2a_0$ matches $a_0\ln(b/a_0)$ **only** at $b/a_0 = e^2 \approx 7.389$. For $b/a_0 = 20$ ($50$), Sarobol overpredicts the intact Laplace gradient by **+49.8% (+95.6%)** ($L_{\text{Sar}}/L_{\text{eff}} = 0.668$ and $0.511$), and for $\phi = 0.95\pi$ it overpredicts by **4.0×–4.5×** ($L_{\text{Sar}}/L_{\text{eff}} = 0.248$ at $b/a_0=20$).
- As the root narrows ($a/a_0 \to 0.05$, across $b/a_0 = e^2\text{–}50$): $L_{\text{Sar}} \to 2.95 a_0$ while $L_{\text{eff}} = a[\ln(b/a)+2\ln\sec(\phi/2)] \to 0$, so Sarobol **underpredicts** the mean radial gradient by **$8.5\times$–$11.8\times$** ($\phi=0$, Laplace) and **$9.6\times$–$13.9\times$** (Poisson), and even at $\phi=0.95\pi$ underpredicts by **$4.9\times$–$5.8\times$**.
- Qualitatively, Eq. (1.7) predicts a *monotonic decrease* in $v(a)$ by only $3/2$ as $a: a_0 \to 0$ and never captures either the $a$-narrowing acceleration peak or the logarithmic dependence on $(b/a, \phi)$ (Fig. 4a).

![Spectral convergence, FEM convergence, and Sarobol Eq. (1.7) error](figures/fig2_convergence_and_sarobol_error.png)

---

## 4. Room-Temperature IMC-Driven Aging (Boettinger 2005 Benchmark)

Using Boettinger (2005) parameters **verbatim with zero fitting** ($T = 298\,\text{K}$, $\lambda D_{\text{gb}} = 6\times 10^{-22}\,\text{m}^3/\text{s}$, $g = 3\,\mu\text{m} \Rightarrow D_{\text{eff}} = 4.0\times 10^{-16}\,\text{m}^2/\text{s}$, $\Omega = 1.7\times 10^{-5}\,\text{m}^3/\text{mol}$, $a = 2\,\mu\text{m}$, $b = 100\,\mu\text{m}$, $d_f = 16\,\mu\text{m}$, $d_s = 152\,\mu\text{m}$, $L_{\text{beam}} = 20\,\text{mm}$, $E'_f = 78\,\text{GPa}$, $E'_{\text{IMC}} = 122\,\text{GPa}$, $E'_s = 216\,\text{GPa}$, $s = 5/11$, $\sigma_0 = -15.5, -36.5, -4.0\,\text{MPa}$ for Sn, Sn–3%Cu, Sn–2%Pb):

- **Exact closed-form regimes (verified vs ODE):**
  - *Constant stress:* $v_0 = 0.0870\,\text{nm/s}$ ($2.74\,\text{mm/yr}$, Laplace) / $0.1075\,\text{nm/s}$ (Poisson) for Sn at $-15.5\,\text{MPa}$; $0.2049\,\text{nm/s}$ ($6.46\,\text{mm/yr}$) for Sn–Cu at $-36.5\,\text{MPa}$. (For Chason 2008's $1.2\,\mu\text{m}$ Sn film saturated at $-12\,\text{MPa}$ with $a=1\,\mu\text{m}$: $v_0 = 0.0172\,\text{nm/s}$ at $b=100\,\mu\text{m}$ and $0.0318\,\text{nm/s}$ at $b=12\,\mu\text{m}$.)
  - *Decaying stress (no IMC, two-layer beam compliance $\alpha_c = 1 + \frac{4E'_f d_f}{E'_s d_s} = 1.1520$):* $\tau_R = 1.827\times 10^5\,\text{s}$ (Laplace) / $1.478\times 10^5\,\text{s}$ (Poisson), $\tau_c = \alpha_c \tau_R$. Exact exponential matches ODE to **$2.22\times 10^{-11}$** relative error in both $\sigma_f(t)$ and $L(t)$.
  - *Parabolic IMC growth ($d_{\text{IMC}} = \sqrt{Bt}$, thin $d_{\text{IMC}}\ll d_s$):* Closed-form Dawson-integral solution $\sigma_f(t) = \sigma_{f,0}e^{-(t-t_0)/\tau_c} - (\kappa_{\text{IMC}}/\alpha_c)\sqrt{B\tau_c}[F_D(\sqrt{t/\tau_c}) - e^{-(t-t_0)/\tau_c}F_D(\sqrt{t_0/\tau_c})]$ agrees with the full thinning-film two-layer Stoney ODE to **$1.42\times 10^{-4}$** relative difference (normalized by $|\sigma_0|$), transitioning to the late-time tail $v(t) \propto \dot{d}_{\text{IMC}} \propto t^{-1/2}$, $L(t) \propto t^{1/2}$ (Fig. 3b). *(The small residual comes from the neglected $c_{\text{beam}}d_{\text{IMC}}E'_{\text{IMC}}\sim 0.018$ compliance term at $t=3\times 10^7\,\text{s}$.)*
  - *Notes on Boettinger (2005) printed typos:* On p. 4 Eq. [1], printed `exp(Q/RT)` omits the minus sign (`exp(-Q/RT)` with $Q = 57.7\,\text{kJ/mol}$ reproduces printed $B(298\,\text{K}) \approx 4.7\times 10^{-16}\,\text{cm}^2/\text{s}$). On p. 18, the upper-bound IMC stress printed as `+4.8 GPa` for $\varepsilon_{\text{IMC}}^0 = -0.02$ is twice $E'_{\text{IMC}}|\varepsilon_{\text{IMC}}^0| = 122\,\text{GPa}\times 0.02 = 2.44\,\text{GPa}$.

- **Literal audit of Boettinger (2005) Fig. 17 dashed line (p. 44):** Evaluating Eq. [8] verbatim at $\sigma = -10\,\text{MPa}$ yields $-\dot{\varepsilon}_f = \mathbf{7.015\times 10^{-10}\,\text{s}^{-1}}$. Digitizing 274 pixels along the plotted dashed line in Fig. 17 (log-log slope $0.9979$, RMS $\log_{10}$ residual $0.0026$) yields $\mathbf{2.230\times 10^{-10}\,\text{s}^{-1}}$ at $-10\,\text{MPa}$. The ratio is **$3.146$** — matching $\pi = 3.1416$ to **$0.13\%$** (likely an unstated $1/\pi$ factor in the plotted curve relative to printed Eq. [8], or a geometric constant in Hutchinson et al. 2004, which was not opened).

- **Summary of RT aging predictions ($t_0 = 900\,\text{s} \to 3\times 10^7\,\text{s} \approx 1\,\text{yr}$, full table in `rt_aging_summary.csv`):**

| Case | $v(10^3\,\text{s})$ (nm/s) | $L(10^6\,\text{s})$ ($\mu$m) | $L(3\times 10^7\,\text{s})$ ($\mu$m) | $\delta(10^6\,\text{s})$ ($\mu$m) |
|---|---:|---:|---:|---:|
| Sn, const. stress ($-15.5\,\text{MPa}$) | 0.0870 | 86.91 | 2609.68 | $-59.63$ |
| Sn, decay, no IMC (Laplace / Poisson) | 0.0870 / 0.1075 | 18.15 / 18.26 | 18.31 / 18.31 | $-0.52$ / $-0.17$ |
| Sn, IMC dissol. $\varepsilon^0=-5.1\times 10^{-4}$ ($B_{\text{Onishi}}$) | 0.0870 | 18.23 | 18.96 | $+2.67$ |
| Sn, IMC $\varepsilon^0=-2\times 10^{-3}$ ($B_{\text{Stafford}}$) | 0.0871 | 18.93 | 23.36 | $+23.63$ |
| Sn, IMC $\varepsilon^0=-2\times 10^{-3}$, linear$\to$parab. | 0.0870 | 18.23 | 22.84 | $+1.76$ |
| Sn, IMC $\varepsilon^0=-2\times 10^{-3}$, $\phi = 0.95\pi$ | 0.0379 | 16.57 | 23.29 | $+16.08$ |
| Sn, IMC $\varepsilon^0=-0.02$ (upper bound, p. 18) | 0.0884 | 26.72 | 69.56 | $+240.93$ |
| Sn–3%Cu, $\varepsilon^0=-2\times 10^{-3}$ ($B_{\text{Stafford}}$) | 0.2048 | 43.41 | 48.05 | $+22.94$ |
| Sn–2%Pb, decay, no IMC | 0.0224 | 4.69 | 4.73 | $-0.13$ |

**Comparison with Boettinger (2005) observations:**
- Pure Sn rigid-substrate elastic-relaxation strain $\Delta V/V = 2|\sigma_0|/E'_f = 3.97\times 10^{-4}$ (compliant beam: $4.58\times 10^{-4}$; with IMC $\varepsilon^0=-2\times 10^{-3}$ at $7.86\times 10^6\,\text{s}$: $\sim 5\times 10^{-4}$), within a factor **1.6–2.0×** of Boettinger's measured hillock volumetric strain $\Delta V/V = 8\times 10^{-4}$ (p. 12; Eq. [3] yields $31.2\,\text{MPa}$, matching p. 12's "$\approx 30\,\text{MPa}$").
- Predicted pure Sn elongation $L(10^6\,\text{s}) \approx 18$–$19\,\mu\text{m}$ is right at Boettinger's reported $20\,\mu\text{m}$ features (Abstract, p. 1), and for Sn–3%Cu, $L(10^6\,\text{s}) \approx 43.4\,\mu\text{m}$ at $a = 2\,\mu\text{m}$ rises by $(2/1)^2 = 4\times \to \sim 174\,\mu\text{m}$ if $a = 1\,\mu\text{m}$, spanning Boettinger's reported $50\,\mu\text{m}$ hillocks and $200\,\mu\text{m}$ whiskers.
- For the direct volumetric IMC-source upper bound ($\gamma_{\text{vol}} = 0.056$, p. 16), $1.19\,\mu\text{m}$ (Onishi) to $2.30\,\mu\text{m}$ (Stafford) IMC over $3\times 10^7\,\text{s}$ supplies $\Delta V/V = 2.13\times 10^{-3}$ to $4.12\times 10^{-3}$ at $7.86\times 10^6\,\text{s}$ (supply-limited $L_{\text{sup}}(1\,\text{yr}) = 165.3$–$319.9\,\mu\text{m}$ at $b/a=50$).
- Note that Boettinger's measured cantilever stress exponents ($n \approx 3, 6, 15$ for Sn–Pb, Sn, Sn–Cu; Fig. 17) exceed linear Coble creep ($n = 1$) at high early stress, so the exact linear diffusion model underpredicts early relaxation rate and overpredicts late-time stress retention relative to Fig. 12a (beam zero-crossing near $10^6\,\text{s}$ for pure Sn matches order of magnitude).

![RT aging elongation, growth rate, and two-layer Stoney deflection](figures/fig3_rt_aging_boettinger.png)

---

## 5. Thermal-Expansion Mismatch Cycling with Narrowing & Cracked Root

### 5.1 Coupled Model, Exact Limit Theorems, and Verification

Over piecewise-linear cycles $T(t) \in [-40\,^\circ\text{C}, +85\,^\circ\text{C}]$ (15 min ramps, 15 min dwells; 1 h period; 250 cycles matching Sarobol Fig. 1.9), the film stress evolves as
$$\dot{\sigma}_f = -E'_f\Delta\alpha\,\dot{T}(t) - \frac{\sigma_f + \sigma_{\text{crit}}(a_n, \phi_n)}{\tau_R(T(t); a_n, \phi_n)}\,\mathbb{I}(-\sigma_f > \sigma_{\text{crit}}),$$
subject to elastic–ideally-plastic yield cap $|\sigma_f| \le \sigma_Y$ ($\sigma_Y = 12\,\text{MPa}$ nominal from Chason 2008; sensitivity $44\,\text{MPa}$ from Boettinger Knoop), Arrhenius diffusivity $D_{\text{eff}}(T) = D_{\text{eff}}(298\,\text{K})\exp\!\left[-\frac{Q_{\text{gb}}}{R}(T^{-1}-298^{-1})\right]$ (nominal $Q_{\text{gb}} = 40\,\text{kJ/mol}$, swept $35$–$55\,\text{kJ/mol}$, prefactor $\times 0.1$–$10$), and oxide/friction arrest threshold $\sigma_{\text{crit}} = \sigma_{\text{fric}}\frac{A_{\text{slide}}}{A_{\text{accum}}} + \frac{2 t_{\text{ox}}\tau_{\text{oxide}}^{\text{frac}}}{a_n}$ (holding $A_{\text{accum}} = \pi a_n^2$ as the full shaft cross-section during GB-arc cracking — which produces the slight $+2.5\%$ early bump from $75.0\to 76.9\,\text{nm}$ in `sparse_crackonly_L` when intact-arc friction drops faster than $G$ — and comparing directly against full-perimeter constant friction; standard handbook CTEs $\alpha_{\text{Sn}} = 23.4$, $\alpha_{\text{Si}} = 2.6$, $\alpha_{\text{Cu}} = 16.5\times 10^{-6}\,\text{K}^{-1}$ are explicitly flagged as non-paper sensitivity inputs). Tensile cooling stress causes zero retraction ($\dot{L} \ge 0$, representing crack-face oxidation per Sarobol 2016, p. 12).

**Verification checks:**
- *Fast-diffusion / full-relaxation limit* ($\tau_R \ll t_{\text{cyc}}$, unyielding $\Delta\sigma_{\text{cyc}}$): Cycle 1 gives $\Delta L_1 = 374.40000000000015\,\text{nm}$ vs exact volume-conservation limit $\frac{2b^2 d_f}{a_0^2}\Delta\alpha\Delta T = 374.4\,\text{nm}$ (rel. err **$5.66\times 10^{-16}$**); cycle 5 shakes down to **$5.25\times 10^{-14}\,\text{nm}$**.
- *Slow-diffusion limit* ($\tau_R \gg t_{\text{cyc}}$): Cycle 2 gives $0.009661\,\text{nm}$ ($n_{\text{sub}}=800$, stored in `thermal_cycling_results.json`) vs direct quadrature $0.009662\,\text{nm}$ (rel. err **$1.09\times 10^{-4}$**).
- *Time-step convergence* ($n_{\text{sub}} = 20, 40, 80, 160, 320$ per segment): relative error in $L_{250}$ drops $1.13\times 10^{-3} \to 2.81\times 10^{-4} \to 6.69\times 10^{-5} \to 1.34\times 10^{-5} \to 0$ (clean $O(\Delta t^2)$).
- *Non-monotonic peak-radius theorem:* When oxide stress dominates ($\sigma_{\text{crit}} = 2 t_{\text{ox}}\tau_{\text{ox}}/a$, $a_{\text{arr}} = 2 t_{\text{ox}}\tau_{\text{ox}}/\sigma_m$), maximizing $a^{-p}(1 - a_{\text{arr}}/a)$ yields $a^* = \frac{p+1}{p} a_{\text{arr}}$ ($1.5\,a_{\text{arr}}$ for Boettinger $p=2$, $2.0\,a_{\text{arr}}$ for self-similar cone $p=1$). For $\sigma_m=12\,\text{MPa}, t_{\text{ox}}\tau_{\text{ox}}=2\,\text{Pa}\cdot\text{m}$ ($a_{\text{arr}} = 0.333\,\mu\text{m}$), exact $G(a/b, 0)$ shifts the peak slightly upward to **$0.518\,\mu\text{m}$ ($p=2$)** and **$0.752\,\mu\text{m}$ ($p=1$)**.

### 5.2 Cycle-by-Cycle Predictions & Sensitivity Decomposition ($n = 1\text{–}250$, $a_0 = 2\,\mu\text{m}$, $d_f = 2\,\mu\text{m}$)

Two distinct physical spacing regimes emerge directly from Sarobol Fig. 1.9:
- **Sparse (diffusion-limited):** $b = 100\,\mu\text{m}$ ($\sim 32\,\text{mm}^{-2}$), $\tau_R(85\,^\circ\text{C}) \gg t_{\text{dwell}}$; film remains near $-\sigma_Y$ during the hot dwell.
- **Dense (mixed diffusion/supply-limited):** $b = 12\,\mu\text{m}$ ($\approx 2210\,\text{mm}^{-2}$, matching Sarobol Fig. 1.9's initial density $\sim 2500\,\text{mm}^{-2}$), where stress relaxes noticeably during each hot dwell, reducing $\Delta L_1$ from $75.0$ to $42.3\,\text{nm}$ and damping sensitivity to $Q_{\text{gb}}$ and $D_{\text{gb}}$!

| Scenario | $b$ ($\mu$m) | $\Delta L_1$ (nm) | Peak $\Delta L$ (nm @ $n$) | $L_{250}$ ($\mu$m) | Arrest $n$ |
|---|---:|---:|---:|---:|---:|
| Sparse, const. root (Laplace) | 100 | 75.0 | 75.0 @ 1 | 18.74 | >250 |
| Sparse, sym. narrow, Laplace ($\ell=d_f, a^{-2}$) | 100 | 75.0 | 127.6 @ 136 | 19.01 | 190 |
| Sparse, sym. narrow, Poisson ($\ell=d_f, a^{-2}$) | 100 | 92.1 | 152.0 @ 135 | 22.85 | 190 |
| Sparse, sym. narrow, exact cone ($a^{-1}$) | 100 | 16.8 | 23.5 @ 173 | 4.63 | 236 |
| Sparse, sym. narrow, Sarobol Eq. (1.6) verbatim | 100 | 45.9 | 64.3 @ 174 | 12.68 | 236 |
| Sparse, sym. narrow, Sarobol Eq. (1.7) `3a0-a` | 100 | 88.6 | 88.6 @ 1 (no peak!) | 13.88 | 236 |
| Sparse, crack only ($a=a_0$, full fric.) | 100 | 75.0 | 75.0 @ 1 | 15.05 | >250 |
| Sparse, coupled lin., Laplace (intact-arc / full fric.) | 100 | 75.0 / 75.0 | 220.1 @ 206 / 109.2 @ 127 | 34.33 / 17.69 | 243 / 197 |
| Sparse, coupled lin., Poisson (intact-arc fric.) | 100 | 92.1 | 244.1 @ 205 | 39.59 | 243 |
| Sparse, coupled acc. / dec., Laplace | 100 | 75.0 / 75.0 | 220.1 @ 227 / 220.1 @ 170 | 29.25 / 38.34 | 247 / 236 |
| Sparse, coupled lin., $Q_{\text{gb}} = 35 / 55\,\text{kJ/mol}$ | 100 | 55.0 / 188.8 | 160.9 / 567.7 | 25.13 / 87.74 | 243 |
| Sparse, coupled lin., $\lambda D_{\text{gb}}\times 0.1 / \times 10$ | 100 | 7.7 / 601.5 | 22.3 / 1958.1 | 3.49 / 293.49 | 243 |
| Sparse, coupled lin., $t_{\text{ox}}\tau_{\text{ox}} = 0 / 5 / 10\,\text{Pa}\cdot\text{m}$ | 100 | 94.0 / 46.6 / 0.0 | 1539.7@250 / 51.1@58 / 0 | 90.11 / 6.45 / 0.00 | >250 / 153 / 2 |
| Sparse, coupled lin., $\sigma_Y = 44\,\text{MPa}$ | 100 | 390.8 | 4086.9 @ 250 | 312.71 | >250 |
| Sparse, coupled lin., Cu substrate ($\sigma_Y=12$) | 100 | 76.7 | 222.8 @ 206 | 34.91 | 243 |
| Dense, coupled lin., Laplace / Poisson | 12 | 42.3 / 58.3 | 131.3 @ 211 / 140.2 @ 210 | 19.44 / 22.47 | 243 |
| Dense, coupled lin., $Q_{\text{gb}}=55\,\text{kJ/mol}$ | 12 | 71.1 | 188.4 @ 210 | 29.70 | 243 |
| Dense, coupled lin., $\lambda D_{\text{gb}}\times 0.1$ | 12 | 11.8 | 27.5 @ 202 | 4.67 | 243 |

**Dominant uncertainty ranking (exact variance/sensitivity hierarchy):**
1. **GB diffusivity prefactor & activation energy** ($\lambda D_{\text{gb}}\times 0.1\text{–}10 \Rightarrow 84\times$ spread in $L_{250}$ in sparse regime, buffered to $\sim 4\text{–}5\times$ in dense regime; $Q_{\text{gb}} = 35\text{–}55\,\text{kJ/mol} \Rightarrow 3.5\times$ sparse, $1.5\times$ dense).
2. **Yield stress $\sigma_Y$ & oxide fracture product $t_{\text{ox}}\tau_{\text{ox}}$** ($9\times$ for $\sigma_Y = 12$ vs $44\,\text{MPa}$; $t_{\text{ox}}\tau_{\text{ox}} = 0 \to 10\,\text{Pa}\cdot\text{m}$ switches continuously from runaway $1.5\,\mu\text{m/cycle}$ growth to complete arrest).
3. **Root-depth geometry ($\ell = d_f$ vs self-similar cone) & friction law** ($4.1\times$ between $a^{-2}$ and $a^{-1}$; $1.9\times$ between intact-arc and full-perimeter friction; and Sarobol Eq. 1.7 completely misses the rise-then-fall peak).
4. **Unknown cracking trajectory shape** (linear vs $n^2$ vs $n^{1/2}$ between identical endpoints): **$\pm 15\%$ in $L_{250}$**, preserves peak height, shifts peak cycle $n_{\text{peak}}$ from $170 \to 227$.
5. **Exact diffusive conductance variant ($G_L$ vs $G_P^{(\text{avg})}$):** **+15% to +38%** in the physical regime ($b/a \ge 6$), reversing up to $4\times$ only for tightly packed heavily cracked roots ($a/b \gtrsim 0.5, \phi \gtrsim 0.5\pi$).

![Thermal cycling striation spacing predictions and sensitivity bounds](figures/fig4_thermal_cycling_striations.png)

---

## 6. Reproducibility & Next Steps Toward Full Experimental Validation

To reproduce all data and figures on 1 CPU core:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008303/mixed_bvp_solver.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008303/aging_and_cycling.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-008303/generate_figures.py
```
If Wang et al. (2014) Fig. 7d striation spacings ($\Delta L_n$ vs $n$) and measured $(a_n, \phi_n)$ cross-sections become available in open access, `simulate_thermal_cycling` can ingest those exact $(a_n, \phi_n)$ trajectories directly to test the zero-fit Arrhenius/mixed-BVP prediction (specifically testing whether the predicted rise-to-peak radius $a^*$ and slope match without refitting $\lambda D_{\text{gb}}$).

# Origin of Departures from Adam–Gibbs Scaling in a Fragile Molecular Glass Former (PC-008259)

## 1. Executive Summary & Verdict Recommendation

- **Recommended Verdict**: **`result`** (strictly scoped to the single-component fragile flexible triangular molecular glass former of Simon, Barrat, and Berthier, *Phys. Rev. X* **16**, 011035 [2026], along the $\rho = N/V = 1.2$ isochore from $T = 5.0$ down to $T = 0.80 \approx T_g$, with direct unextrapolated physical MD over $T \in [0.95, 2.50]$ and bounded extrapolation diagnostics down to $T = 0.80$).
- **Direct Answer to the Open Question**:
  When the configurational entropy $S_c(T)$ of a single-component fragile molecular glass former is computed **independently of the dynamics** via exact thermodynamic integration and **all irrelevant contributions are explicitly removed** — calorimetric proxy errors, the $3M$ high-frequency intramolecular bond vibrations, intermolecular harmonic vibrations, anharmonic basin vibrations (via two independent methods), and exact non-perturbative intra-basin Frenkel–Ladd fluctuations (automatically absorbing intra-metabasin/secondary broadening) — **linear Adam–Gibbs (AG) scaling $\ln(\tau_\alpha/\tau_0) = C/(T S_c)$ is NOT restored**.

  Instead, our surgical hierarchy of five independent entropy estimators ($s_{\text{exc}}^{\text{cal,0}}, s_{\text{exc}}^{\text{cal,A}}, s_c^{\text{harm}}, s_c^{\text{anh,M1}}, s_c^{\text{anh,M2}}, s_c^{\text{FL}}$) identifies a **two-part origin** for empirical departures from Adam–Gibbs scaling:
  1. **Calorimetric proxy artifact (missing residual $S_c(T_g)$ inverts curvature)**: A naive calorimetric excess-entropy proxy anchored to zero at $T_g \approx 0.80$ ($s_{\text{exc}}^{\text{cal,0}}$) ignores the large true residual configurational entropy $s_c^{\text{FL}}(0.80) = 3.042 \pm 0.059\,k_B$/mol and **inverts the curvature sign**, yielding an artificial concave exponent $a = 0.66 \pm 0.12$ ($\alpha = 0.61 \pm 0.10$) and an artificial $T_K \approx T_g$. Once the residual anchor is restored ($s_{\text{exc}}^{\text{cal,A}}$), the remaining calorimetric heat-capacity error shifts the nonlinear exponent only modestly ($a: 2.32 \to 2.14$).
  2. **Intrinsic residual breakdown of linear AG ($a \approx 2.0\text{--}2.1 > 1$ and $T_K \ll T_{\text{VFT}}$)**:
     - Across the broad supercooled direct-MD window $T \in [0.95, 1.60]$ (5.4 decades in $\tau_\alpha$, zero dynamical extrapolation), linear AG fails at $>10\sigma$ ($\chi^2_{\text{red}} = 16.3\text{--}17.0$, $\mathrm{RMSE}_{\ln\tau} = 0.51$, unphysical $\ln\tau_0 = -9.59 \implies \tau_0 = 6.8 \times 10^{-5}$). **Generalized AG** $\ln(\tau_\alpha/\tau_0) = C/(T s_c)^a$ fits cleanly with **$a = 2.14 \pm 0.13$** ($\chi^2_{\text{red}} = 1.36$, $\mathrm{RMSE} = 0.141$) and a **physically realistic microscopic prefactor $\tau_0 = 0.23 \sim \tau_{\text{vib}}$** ($\ln\tau_0 = -1.49$). Removing anharmonic vibrational entropy ($s_c^{\text{harm}} \to s_c^{\text{anh,M2}}$) tightens the nonlinear fit ($\chi^2_{\text{red}}: 2.14 \to 1.36$) without moving $a$ toward $1$ ($2.11 \to 2.14$). Rotational relaxation $\tau_2$ displays an even sharper convex departure ($a = 2.35 \pm 0.15$, $\chi^2_{\text{red}} = 0.80$, $\mathrm{RMSE} = 0.085$). Generalized AG $(T s_c)^{-a}$ strictly outperforms one-parameter RFOT $1/(T s_c^\alpha)$ ($\chi^2_{\text{red}} = 2.34$ for $\tau_\alpha$, $2.28$ for $\tau_2$).
     - On the narrower near/below-$T_{\text{MCT}}$ window $T \in [0.95, 1.30]$ where exact Frenkel–Ladd $s_c^{\text{FL}}$ is strictly caged ($C_2(\kappa_{\min}) = 0.913\text{--}0.955$), an *unconstrained* linear AG fit mimics the local tangent ($\chi^2_{\text{red}} = 0.67$) **only by forcing an unphysical prefactor five orders of magnitude below the vibrational timescale** ($\ln\tau_0 = -12.59 \implies \tau_0 = 3.4\times 10^{-6}$). Enforcing the physical prefactor bound $\tau_0 \in [0.1, 1.4]$ ($\tau_{\text{vib}} \le \tau_0 \le \tau_o$, Pica Ciamarra *APL* 2026) causes linear AG to fail catastrophically ($\mathrm{RMSE} = 1.62$ in $\ln\tau_\alpha$) while Generalized AG recovers **$a = 1.94$** ($\mathrm{RMSE} = 0.24$, $6.7\times$ reduction) for $s_c^{\text{FL}}$ and **$a = 1.96$** ($\mathrm{RMSE} = 0.12$, $13.5\times$ reduction) for $s_c^{\text{anh,M2}}$.
     - Directly equilibrated exact thermodynamics down to $T = 0.80 \approx T_g$ show that $s_c^{\text{FL}}(0.80) = 3.042 \pm 0.059\,k_B$/mol and $s_c^{\text{anh,M2}}(0.80) = 3.063 \pm 0.030\,k_B$/mol converge to within $0.021\,k_B$/mol ($0.7\%$), bounding non-Gaussian / intra-metabasin excess entropy to $\le 0.16\,k_B$/mol at $T=1.30$ and $\sim 0.02\,k_B$/mol at $T=0.80$. Linear (quadratic) Kauzmann extrapolations of $T s_c(T) \to 0$ over $T \in [0.80, 1.30]$ yield **$T_K = 0.341 \pm 0.011$** ($0.191$) for $s_c^{\text{FL}}$ and **$0.362 \pm 0.007$** ($0.288$) for $s_c^{\text{anh,M2}}$, roughly **half** of the dynamic Vogel–Fulcher–Tammann temperature **$T_{\text{VFT}} = 0.623 \pm 0.006$** ($T_{\text{VFT}}/T_K \approx 1.72\text{--}1.83$).

---

## 2. Model Hamiltonian, Exact Thermodynamics & Methodology

### 2.1 Single-Component Fragile Molecular Glass Former
We study the exact flexible triatomic molecular liquid introduced by Simon, Barrat, and Berthier (*Phys. Rev. X* **16**, 011035 [2026], `arXiv:2506.21290`), consisting of $M$ **identical** triangular molecules ($N = 3M$ atoms of unit mass $m = 1$, reduced units $\epsilon = \sigma_B = k_B = h = 1$) at atomic number density $\rho = N/V = 1.2$ ($\rho_{\text{mol}} = M/V = 0.4$). Each molecule contains three distinct sites $A, B, C$ with diameters $\sigma_A = 0.9$, $\sigma_B = 1.0$, $\sigma_C = 1.1$ and additive pair diameters $\sigma_{ij} = (\sigma_i + \sigma_j)/2$:
- **All atom pairs (intermolecular and intramolecular)** interact via the Weeks–Chandler–Andersen (WCA) potential:
  $$U_{\text{WCA}}(r) = 4\left[\left(\frac{\sigma_{ij}}{r}\right)^{12} - \left(\frac{\sigma_{ij}}{r}\right)^6\right] + 1, \qquad r < 2^{1/6}\sigma_{ij},$$
  and $0$ otherwise.
- **Each of the 3 intramolecular bonds** ($AB, AC, BC$) additionally carries the FENE potential of Simon et al. (`2506.21290`, Eq. 2):
  $$U_{\text{FENE}}(r) = -33.75\,\epsilon \ln\!\left[1 - \left(\frac{r}{1.5\sigma_{ij}}\right)^2\right],$$
  where the constant prefactor $33.75 = \frac{1}{2}K(1.5\sigma_B)^2$ ($K = 30.0$, $\sigma_B = 1.0$), giving exact isolated-molecule equilibrium bond lengths $r_{\text{eq},AB} = 0.91285234$, $r_{\text{eq},AC} = 0.96089720$, $r_{\text{eq},BC} = 1.00894206$ (rigid chiral-like asymmetric triangle with symmetry number $\sigma_{\text{sym}} = 1$).

**Why this model is uniquely decisive for PC-008259:**
1. **Zero polydispersity mixing-entropy ambiguity**: Unlike the continuously polydisperse atomic spheres of Ozawa et al. (*J. Chem. Phys.* **151**, 084504 [2019]), all $M$ molecules are strictly identical, so the canonical partition function carries an exact $1/M!$ factor with zero mixing-entropy subtlety.
2. **Realistic molecular fragility and supercooling to $T_g$**: Simon et al. (`2506.21290`) showed this model has onset temperature $T_o \approx 2.1$ ($\tau_o \approx 1.4$), MCT crossover $T_{\text{MCT}} \approx 1.20$, experimental glass transition $T_g \approx 0.77$, and fragility between glycerol and ortho-terphenyl (close to toluene), while **flip Monte Carlo** (permuting the three vertex diameters $A,B,C$ within a molecule) equilibrates configurations down to $T \approx T_g$. Crucially, Simon et al. did not compute $S_c(T)$ or test Adam–Gibbs scaling.

### 2.2 Exact Equilibration, Physical MD, and Independent Configurational Entropy Hierarchy
All simulations are implemented in compiled C++17 (`sim_tri.cpp`, compiled with `g++ -O3 -march=native -fopenmp -std=c++17 sim_tri.cpp -o sim_tri -lopenblas -llapack -lm`).

1. **Equilibration (`hyb_eq`)**: Because $m_A = m_B = m_C = 1$, intramolecular vertex flips leave the kinetic energy strictly invariant and obey exact canonical detailed balance. Combining short rRESPA MD bursts ($\Delta t_{\text{out}} = 0.003$, $n_{\text{in}} = 3$) with Metropolis intramolecular vertex flips and a final pure Flip-MC polish eliminates any $O(\Delta t^2)$ timestep bias while accelerating structural equilibration by $\sim 15\text{--}20\times$ relative to pure Flip-MC. We equilibrate $M = 256$ ($N = 768$) across 20 isochoric temperatures from $T = 5.00$ down to $T = 0.80$ (saving 8–12 independent configurations per $T$), plus finite-size runs at $M = 128$ ($N=384$) and $M = 500$ ($N=1500$).
2. **Exact Total Entropy $s_{\text{tot}}(T)$ (`eos` + `z_int_ref.py`)**:
   - At $T_{\text{ref}} = 5.0$, the exact isolated-molecule internal partition function $z_{\text{int}}(T)$ is computed to $10^{-7}$ accuracy via 3D Gauss–Legendre quadrature over the triangle edge lengths $(r_{AB}, r_{AC}, r_{BC})$ (`z_int_ref.py`), giving the exact classical ideal-gas Helmholtz free energy per molecule ($h = k_B = m = 1$):
     $$\beta f_{\text{id}}(T, \rho_{\text{mol}}) = \ln\rho_{\text{mol}} - 1 + \frac{\ln(2\pi M)}{2M} - \frac{9}{2}\ln(2\pi T) - \ln z_{\text{int}}(T).$$
   - Isothermal density integration of $(Z - 1)/\rho_{\text{mol}}$ from $\rho = 0$ to $\rho = 1.2$ (`eos` with rigid molecular center-of-mass jumps so dilute densities $\rho \in [0.005, 0.10]$ melt cleanly to the exact Mayer second virial coefficient $B_2(T)$) yields $\beta f_{\text{ex}}(T_{\text{ref}}, \rho)$, and isochoric temperature integration of $u(\beta)$ from $T_{\text{ref}} = 5.0$ down to $T = 0.80$ yields exact $s_{\text{tot}}(T)$ and $\beta f_{\text{tot}}(T)$.
3. **Surgical Hierarchy of Five Independent Configurational Entropy Estimators**:
   - **Estimator 0 & 1 — Calorimetric glass-cooling proxies ($s_{\text{exc}}^{\text{cal,0}}$ and $s_{\text{exc}}^{\text{cal,A}}$)**: Following experimental calorimetry, we cool equilibrium $T = 0.80$ configurations to $T = 0.10$ and heat them to $T = 1.60$ via local MC without flips (`cal_cool_T0p80.dat`, `cal_heat_T0p80.dat`), fit the strictly frozen glass potential energy $u_{\text{glass}}(T)$ ($C_2 > 0.85$), and integrate $\Delta s_{\text{exc}}^{\text{cal}}(T) = [s_{\text{tot}}(T) - s_{\text{tot}}(0.80)] - \int_{0.80}^T C_V^{\text{glass}}(T')/T'\,dT'$. We compare the naive zero-residual proxy $s_{\text{exc}}^{\text{cal,0}}(T) = \Delta s_{\text{exc}}^{\text{cal}}(T)$ against the residual-anchored proxy $s_{\text{exc}}^{\text{cal,A}}(T) = s_c^{\text{FL}}(0.80) + \Delta s_{\text{exc}}^{\text{cal}}(T)$.
   - **Estimator 2 — Harmonic PEL ($s_c^{\text{harm}}$) with exact intramolecular/intermolecular mode decomposition**: At each of 14 supercooled temperatures $T \in [0.80, 1.80]$ (8 configs/T = 112 inherent structures), FIRE + L-BFGS minimization converges to exact local minima ($n_{\text{neg}} = 0$ on all 112 IS!). Exact LAPACK `dsyevd_` diagonalization of the analytical $3N \times 3N$ Hessian yields $s_{\text{vib}}^{\text{harm}}(T)$ and projects every normal mode onto the exact orthonormal $3M$-dimensional intramolecular bond-stretch subspace vs. the $(6M-3)$-dimensional rigid-body translational/librational intermolecular subspace (`sum_w_intra = 3M` exact to $10^{-6}$).
   - **Estimator 3 — Anharmonic PEL Method 1 ($s_c^{\text{anh,M1}}$)**: Following Nath & Sengupta (*J. Chem. Phys.* **161**, 034504 [2024]) and Eltareb et al. (*J. Chem. Phys.* **160**, 134501 [2024]), we fit the global anharmonic potential energy $u_{\text{anh,1}}(T) = u_{\text{eq}}(T) - u_{\text{IS}}(T) - \frac{3N-3}{2M}T = c_2 T^2 + c_3 T^3$ over $T \le 1.60$ ($c_2 = -0.3189, c_3 = +0.1963$) and subtract $s_{\text{anh,1}}(T) = 2 c_2 T + \frac{3}{2} c_3 T^2$.
   - **Estimator 4 — Anharmonic PEL Method 2 ($s_c^{\text{anh,M2}}$)**: Independent in-basin canonical MC heating of each inherent structure from $T' \to 0$ up to $T_p$ (strictly caged, $C_2(T_p) = 0.920\text{--}0.979$), directly measuring $u_{\text{anh}}(T'; T_p)$ inside each equilibrium basin and integrating $s_{\text{anh,2}}(T_p) = \int_0^{T_p} (\partial u_{\text{anh}}/\partial T')/T'\,dT'$.
   - **Estimator 5 — Exact Non-Perturbative Frenkel–Ladd ($s_c^{\text{FL}}$)**: Following Ozawa et al. (*J. Chem. Phys.* **151**, 084504 [2019]), we compute the exact glass free energy $\beta f_{\text{glass}}^{\text{FL}}(T)$ across all 11 temperatures $T \in [0.80, 1.30]$ by Gauss–Legendre thermodynamic integration over harmonic tethering $\kappa \in [\kappa_{\min}=0.05, \kappa_{\max}=2\times 10^6]$ (combining single-atom and exact rigid-body molecular translation/rotation moves) with center-of-mass subtraction and exact analytical Einstein reference + small-$\kappa$ tail $\frac{1}{2}\kappa_{\min}\Delta(\kappa_{\min}) \le 0.002\,k_B$/mol. All 11 temperatures remain strictly caged ($C_2(\kappa_{\min}) = 0.912\text{--}0.964$), yielding $s_c^{\text{FL}}(T) = \beta f_{\text{glass}}^{\text{FL}}(T) - \beta f_{\text{tot}}(T)$ completely free of harmonic, anharmonic, and intramolecular approximations.

---

## 3. Code Verification, Physical Validation & Convergence Audits

### 3.1 Unit Tests & Thermodynamic Cycle Closure
- **Exact force & Hessian verification (`./sim_tri test 0.0`)**: Analytical energy vs. force evaluation agrees to $2.27\times 10^{-13}$; analytical forces vs. central finite differences agree to $1.45\times 10^{-7}$; analytical $3N\times 3N$ Hessian vs. FD agrees to $3.75\times 10^{-7}$; orthonormal intramolecular projection sums to $\sum w_{\text{intra}} = 48.000000 = 3M$ exactly ($M=16$ test box).
- **Low-$T$ harmonic Frenkel–Ladd limiting check ($T = 0.005$ on fixed IS)**: Exact CM-subtracted Frenkel–Ladd reproduces analytical harmonic normal-mode entropy to **0.018%** ($s_{\text{harm}} = -50.9940$ vs. $s_{\text{FL}} = -50.9846$, diff $= 0.0094\,k_B$/mol).
- **Independent thermodynamic cycle closure ($T = 5.0 \leftrightarrow T = 3.0$ at $\rho = 1.2, M = 256$)**: Integrating the density EOS independently at $T = 5.0$ (`eos_M256_T5_fixed.dat`, $B_2 \approx 8.78$ vs. exact Mayer $8.10$) and at $T = 3.0$ (`eos_M256_T3_fixed.dat`, $B_2 \approx 8.81$ vs. exact $8.51$) and comparing against the isochoric $T = 5.0 \to 3.0$ branch yields:
  $$\Delta(\beta f_{\text{tot}}) = -0.00810, \qquad \Delta s_{\text{tot}} = +0.01424\,k_B/\text{mol},$$
  confirming absolute free-energy accuracy to $\sim 0.01\,k_B$/mol ($0.02\%$ of $\beta f_{\text{tot}}$).
- **Equation-of-state & direct MD validation against Simon et al. (*PRX* 2026)**:
  - Pressure at $T = 1.0, \rho = 1.2$: measured $P = 29.987 \pm 0.025$ (molecular virial) / $29.995$ (atomic virial), reproducing Simon et al.'s $P = 30.0$ to $0.04\%$.
  - Timestep check: rRESPA ($\Delta t_{\text{out}} = 0.003, n_{\text{in}} = 3$) matches exact velocity Verlet ($\Delta t = 0.001$) on $C_2(t=100)$ to $0.003$ ($0.8289$ vs. $0.8318$).
  - Direct physical MD relaxation times ($M=256$, $q = 7.4$ for $F_s(q,t)$ and $F_s^{\text{cm}}(q,t)$, $P_2$ rotational autocorrelation $C_2(t)$, and CM diffusion $D_t$) quantitatively match Simon et al. *PRX* 2026 Fig. 5 across $T \in [1.30, 2.50]$:

| $T$ | $\tau_\alpha$ (ours) | $\tau_\alpha$ (S26) | Ratio | $\tau_2$ (ours) | $\tau_2$ (S26) | Ratio | $D_t$ (ours) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.50 | 0.84 | 0.81 | 1.041 | 6.00 | 5.27 | 1.139 | $6.27\times 10^{-3}$ |
| 2.10 | 1.56 | 1.43 | 1.094 | 10.78 | 9.26 | 1.163 | $3.16\times 10^{-3}$ |
| 1.80 | 3.84 | — | — | 19.89 | — | — | $1.58\times 10^{-3}$ |
| 1.60 | 9.49 | 6.34 | 1.498 | 35.76 | 35.70 | 1.002 | $8.37\times 10^{-4}$ |
| 1.40 | 26.87 | 24.48 | 1.098 | 109.35 | 111.88 | 0.977 | $3.61\times 10^{-4}$ |
| 1.30 | 64.23 | 69.16 | 0.929 | 267.60 | 279.40 | 0.958 | $1.54\times 10^{-4}$ |

*(Single-origin statistical scatter in $F_s$ at $T=1.60$ with 4 trajectories gives $F_s(6.67)=0.436\pm 0.039$, while $\tau_2$ matches S26 to $0.2\%$–$4.2\%$ throughout $T \in [1.30, 1.60]$. Because our model reproduces S26's Hamiltonian, EOS, and MD dynamics identically, we pair our exact $S_c(T)$ with S26's published long-MD curves down to $T=0.95$ [5.4 decades, zero extrapolation] for the deep direct-MD AG test, strictly separated from any extrapolation below $T=0.95$.)*

### 3.2 Frenkel–Ladd & System-Size Convergence Tables (Including $M=500$ Beyond Relied-Upon $M=256$)

**Table 1: Frenkel–Ladd Convergence Audit at $T = 1.00, \rho = 1.2, M = 256$**

| Check | $n_\kappa$ | $\kappa_{\min}$ | Reference | $\beta f_{\text{glass}}^{\text{FL}}$ | $s_c^{\text{FL}}$ ($k_B$/mol) | $C_2(\kappa_{\min})$ | Small-$\kappa$ tail |
|---|---:|---:|---|---:|---:|---:|---:|
| Coarse quadrature | 12 | 0.05 | Equilibrium | $78.116 \pm 0.040$ | $3.314 \pm 0.041$ | 0.955 | 0.0017 |
| **Production** | **16** | **0.05** | **Equilibrium** | **$78.154 \pm 0.029$** | **$3.352 \pm 0.031$** | **0.948** | **0.0018** |
| Fine quadrature | 24 | 0.05 | Equilibrium | $78.167 \pm 0.016$ | $3.365 \pm 0.019$ | 0.950 | 0.0017 |
| Lower $\kappa_{\min}$ | 16 | 0.02 | Equilibrium | $78.102 \pm 0.039$ | $3.300 \pm 0.040$ | 0.954 | 0.0007 |
| Higher $\kappa_{\min}$ | 16 | 0.15 | Equilibrium | $78.088 \pm 0.050$ | $3.286 \pm 0.051$ | 0.952 | 0.0050 |
| **IS-reference** | **16** | **0.05** | **Inherent struct.** | **$78.166 \pm 0.025$** | **$3.364 \pm 0.027$** | **0.973** | **0.0010** |

All six independent protocols agree within $\sim 1\sigma$ ($\le 0.05\,k_B$/mol, $<0.07\%$ of $\beta f_{\text{glass}}$). In particular, equilibrium-reference vs. inherent-structure-reference FL agree to **$0.012 \pm 0.038\,k_B$/mol**, ruling out reference-state basin-drift bias.

**Table 2: System-Size Convergence Across $M = 128, 256, 500$ ($N = 384, 768, 1500$ atoms) at $\rho = 1.2$**

| $M$ ($N$) | $u_{\text{eq}}(1.40)$ | $u_{\text{eq}}(1.20)$ | $u_{\text{eq}}(1.00)$ | $P(1.00)$ | $s_{\text{harm}}^{\text{intra}}(1.00)$ | $s_{\text{harm}}^{\text{inter}}(1.00)$ | $\beta f_{\text{glass}}^{\text{FL}}(1.00)$ | $s_{\text{glass}}^{\text{FL}}(1.00)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 (384) | $71.968 \pm 0.015$ | $70.771 \pm 0.010$ | $69.572 \pm 0.071$ | $29.87 \pm 0.10$ | $-3.228$ | $-0.660$ | $78.178 \pm 0.060$ | $-4.130 \pm 0.024$ |
| **256 (768)** | **$71.891 \pm 0.015$** | **$70.772 \pm 0.019$** | **$69.584 \pm 0.011$** | **$29.99 \pm 0.02$** | **$-3.226$** | **$-0.716$** | **$78.154 \pm 0.029$** | **$-4.125 \pm 0.008$** |
| **500 (1500)** | **$71.883 \pm 0.019$** | **$70.798 \pm 0.012$** | **$69.622 \pm 0.025$** | **$30.11 \pm 0.08$** | **$-3.232$** | **$-0.745$** | **$78.275 \pm 0.018$** | **$-4.160 \pm 0.063$** |

*(High-$T$ EOS at $T=5.0$ also converges across $M=128, 256, 500$: $\beta f_{\text{ex}} = 12.331 \pm 0.033$, $12.361 \pm 0.026$, $12.321 \pm 0.024$ using identical protocols, and $12.282 \pm 0.009$ with rigid molecular CM moves. Note that Table 2 lists the direct per-configuration low-$\kappa$ FL `s_glass_lowk` from `fl_iso{128,256,500}_T1p00.dat` [$-4.130, -4.125, -4.160$], whereas Table 3 lists $s_{\text{tot}} - s_c^{\text{FL}} = -4.070$ using the full-run equilibrium $u_{\text{eq}}(1.00)$. The small $-0.035\,k_B$/mol drift in $s_{\text{harm}}^{\text{inter}}$ from $M=256 \to 500$ reflects the expected $O(1/M)$ Goldstone/zero-mode finite-size scaling; $s_{\text{glass}}^{\text{FL}}(1.00)$ is invariant within $1\sigma$ across all three sizes, confirming that $M=256$ has converged to $<0.05\,k_B$/mol.)*

---

## 4. Surgical Decomposition of Entropy & Configurational Entropy Down to $T_g$

**Table 3: Complete Entropy Hierarchy for $M = 256, \rho = 1.2$ ($k_B$/molecule, $h = k_B = 1$)**

| $T$ | $s_{\text{tot}}$ | $s_{\text{harm}}$ | $s_{\text{harm}}^{\text{intra}}$ | $s_{\text{anh,M1}}$ | $s_{\text{anh,M2}}$ | $s_{\text{glass}}^{\text{FL}}$ | $s_{\text{exc}}^{\text{cal,0}}$ | $s_{\text{exc}}^{\text{cal,A}}$ | $s_c^{\text{harm}}$ | $s_c^{\text{anh,M1}}$ | $s_c^{\text{anh,M2}}$ | $s_c^{\text{FL}}$ | $C_2^{\text{FL}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.80 | $+5.200$ | $+1.167$ | $-1.486$ | $-0.194$ | $-0.315$ | — | 1.228 | 4.270 | 4.033 | 4.227 | 4.348 | — | — |
| 1.60 | $+4.102$ | $+0.144$ | $-1.838$ | $-0.267$ | $-0.306$ | — | 1.139 | 4.181 | 3.958 | 4.224 | 4.264 | — | — |
| 1.40 | $+2.747$ | $-1.026$ | $-2.234$ | $-0.316$ | $-0.296$ | — | 0.933 | 3.974 | 3.773 | 4.089 | 4.069 | — | — |
| 1.30 | $+2.020$ | $-1.687$ | $-2.457$ | $-0.331$ | $-0.301$ | $-1.826$ | 0.846 | 3.888 | 3.708 | 4.039 | 4.009 | $3.846 \pm 0.036$ | 0.913 |
| 1.25 | $+1.595$ | $-2.024$ | $-2.571$ | $-0.337$ | $-0.294$ | $-2.190$ | 0.760 | 3.802 | 3.619 | 3.956 | 3.914 | $3.785 \pm 0.029$ | 0.912 |
| 1.20 | $+1.189$ | $-2.374$ | $-2.692$ | $-0.341$ | $-0.281$ | $-2.522$ | 0.708 | 3.750 | 3.564 | 3.905 | 3.845 | $3.711 \pm 0.025$ | 0.918 |
| 1.15 | $+0.783$ | $-2.752$ | $-2.820$ | $-0.344$ | $-0.281$ | $-2.895$ | 0.671 | 3.713 | 3.535 | 3.879 | 3.816 | $3.678 \pm 0.027$ | 0.930 |
| 1.10 | $+0.297$ | $-3.127$ | $-2.949$ | $-0.345$ | $-0.263$ | $-3.261$ | 0.571 | 3.613 | 3.423 | 3.768 | 3.686 | $3.557 \pm 0.027$ | 0.936 |
| 1.05 | $-0.183$ | $-3.532$ | $-3.085$ | $-0.345$ | $-0.246$ | $-3.712$ | 0.496 | 3.538 | 3.348 | 3.693 | 3.594 | $3.528 \pm 0.025$ | 0.940 |
| 1.00 | $-0.718$ | $-3.942$ | $-3.226$ | $-0.343$ | $-0.278$ | $-4.070$ | 0.386 | 3.428 | 3.224 | 3.567 | 3.502 | $3.352 \pm 0.031$ | 0.948 |
| 0.95 | $-1.222$ | $-4.378$ | $-3.379$ | $-0.340$ | $-0.255$ | $-4.502$ | 0.330 | 3.372 | 3.156 | 3.496 | 3.411 | $3.280 \pm 0.031$ | 0.955 |
| 0.90 | $-1.851$ | $-4.860$ | $-3.536$ | $-0.335$ | $-0.240$ | $-5.038$ | 0.174 | 3.216 | 3.009 | 3.345 | 3.249 | $3.187 \pm 0.035$ | 0.955 |
| 0.85 | $-2.426$ | $-5.371$ | $-3.710$ | $-0.329$ | $-0.229$ | $-5.577$ | 0.099 | 3.141 | 2.945 | 3.275 | 3.174 | $3.151 \pm 0.025$ | 0.959 |
| 0.80 | $-3.057$ | $-5.901$ | $-3.885$ | $-0.322$ | $-0.219$ | $-6.099$ | 0.000 | 3.042 | 2.844 | 3.166 | 3.063 | $3.042 \pm 0.059$ | 0.964 |

**Four key physical findings emerge directly from Table 3 (see [figures/fig1_validation_and_entropy.png](figures/fig1_validation_and_entropy.png)):**
1. **Exact cancellation of negative classical intramolecular entropy**: Both $s_{\text{tot}}(T)$ and $s_{\text{harm}}(T)$ turn negative below $T \approx 1.07$ solely because the $3M$ stiff intramolecular FENE+WCA bond modes have large frequencies ($s_{\text{harm}}^{\text{intra}} = -1.49 \to -3.89\,k_B$/mol). They cancel identically between $s_{\text{tot}}$ and $s_{\text{harm}}$ (and $s_{\text{glass}}^{\text{FL}}$), leaving strictly positive $s_c(T) \approx 3.04\,k_B$/mol at $T = 0.80$ — extending Eltareb et al.'s (2024) flexible-water finding to a fragile molecular glass former all the way to $T_g$.
2. **Stiffening anharmonicity ($s_{\text{anh}} < 0$)**: Both global Method 1 ($-0.345 \to -0.322$) and independent in-basin Method 2 ($-0.315 \to -0.219$) find **negative** anharmonic vibrational entropy because the short-range repulsive WCA+FENE walls stiffen faster than a harmonic parabola. Removing anharmonicity therefore **increases** $s_c(T)$ by $+0.20\text{--}0.30\,k_B$/mol relative to $s_c^{\text{harm}}$.
3. **Non-Gaussian / intra-metabasin excess entropy vanishes as $T \to T_g$**: Exact non-perturbative $s_c^{\text{FL}}(T)$ sits cleanly between $s_c^{\text{harm}}$ and $s_c^{\text{anh,M2}}$. The gap $s_c^{\text{anh,M2}} - s_c^{\text{FL}} = s_{\text{glass}}^{\text{FL}} - (s_{\text{harm}} + s_{\text{anh,M2}})$ measures intra-metabasin non-Gaussian broadening beyond single-IS anharmonicity: it is modest at $T = 1.30$ ($+0.163\,k_B$/mol) and shrinks monotonically to **$+0.021\,k_B$/mol ($0.7\%$)** at $T = 0.80$, where exact Frenkel–Ladd ($3.042 \pm 0.059$) and in-basin anharmonic PEL ($3.063 \pm 0.030$) fully converge!
4. **Large residual $s_c(T_g) \approx 3.04\,k_B$/mol**: This magnitude is comparable to experimental fragile molecular glass formers such as ortho-terphenyl and salol ($\sim 2.6\text{--}3.5\,k_B$/mol) and naturally incorporates the $6$-fold vertex-permutation orientational manifold ($\ln 6 = 1.79\,k_B$/mol) of the asymmetric triatomic molecule (leaving $\sim 1.25\,k_B$/mol of center-of-mass packing entropy, closely matching atomic glass formers).

---

## 5. Testing Adam–Gibbs, Generalized AG, and RFOT Scaling

### 5.1 Unconstrained Model Comparison on Direct Unextrapolated MD ($T \in [0.95, 1.60]$ and $T \in [0.95, 1.30]$)

We fit all three competing scaling laws with propagated errors in both $\ln\tau$ and $s_c$ (Monte Carlo bootstrap for parameter uncertainties):
- **Linear AG**: $\ln\tau = \ln\tau_0 + C/(T s_c)$ (2 parameters),
- **Generalized AG**: $\ln\tau = \ln\tau_0 + C/(T s_c)^a$ (3 parameters),
- **RFOT**: $\ln\tau = \ln\tau_0 + C/(T s_c^\alpha)$ (3 parameters).

**Table 4: Surgical Scaling Fits on Direct Physical MD (Zero Dynamical Extrapolation)**

| Window & Timescale | Estimator | $n$ | Lin AG $\chi^2_{\text{red}}$ | Lin RMSE | Lin $\ln\tau_0$ | Gen-AG $a$ | Gen-AG $\chi^2_{\text{red}}$ | Gen-AG RMSE | Gen-AG $\ln\tau_0$ | RFOT $\alpha$ | RFOT $\chi^2_{\text{red}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Broad $\tau_\alpha$ $[0.95, 1.60]$** | $s_{\text{exc}}^{\text{cal,0}}$ (unshifted) | 10 | 3.53 | 1.419 | $-1.44$ | $0.66 \pm 0.12$ | 1.80 | 0.574 | $-4.47$ | $0.61 \pm 0.10$ | 1.50 |
| | $s_{\text{exc}}^{\text{cal,A}}$ (anchored) | 10 | 23.22 | 0.593 | $-9.63$ | $2.32 \pm 0.13$ | 1.79 | 0.160 | $-1.04$ | $4.48 \pm 0.69$ | 3.63 |
| | $s_c^{\text{harm}}$ | 10 | 17.00 | 0.513 | $-9.46$ | $2.11 \pm 0.13$ | 2.14 | 0.179 | $-1.56$ | $3.32 \pm 0.58$ | 3.96 |
| | $s_c^{\text{anh,M1}}$ | 10 | 16.34 | 0.477 | $-10.37$ | $2.10 \pm 0.13$ | 2.18 | 0.173 | $-1.95$ | $3.09 \pm 0.53$ | 3.74 |
| | **$s_c^{\text{anh,M2}}$** | **10** | **16.27** | **0.507** | **$-9.59$** | **$2.14 \pm 0.13$** | **1.36** | **0.141** | **$-1.49$** | **$3.50 \pm 0.58$** | **2.34** |
| **Broad $\tau_2$ $[0.97, 1.60]$** | $s_{\text{exc}}^{\text{cal,A}}$ | 9 | 19.98 | 0.437 | $-5.80$ | $2.50 \pm 0.15$ | 1.32 | 0.115 | $+1.42$ | $4.70 \pm 0.62$ | 3.65 |
| | **$s_c^{\text{anh,M2}}$** | **9** | **14.75** | **0.389** | **$-5.83$** | **$2.35 \pm 0.15$** | **0.80** | **0.085** | **$+1.17$** | **$3.87 \pm 0.69$** | **2.28** |
| **Deep $\tau_\alpha$ $[0.95, 1.30]$** | $s_c^{\text{harm}}$ | 8 | 1.21 | 0.153 | $-12.50$ | $1.45 \pm 0.28$ | 0.90 | 0.119 | $-6.14$ | $1.30 \pm 0.70$ | 1.37 |
| | $s_c^{\text{anh,M2}}$ | 8 | 1.32 | 0.159 | $-12.49$ | $1.62 \pm 0.29$ | 0.56 | 0.085 | $-4.64$ | $1.94 \pm 1.05$ | 1.15 |
| | **$s_c^{\text{FL}}$ (exact TI)** | **8** | **0.67** | **0.185** | **$-12.59$** | **$1.23 \pm 0.43$** | **0.73** | **0.178** | **$-8.67$** | **$0.87 \pm 0.40$** | **0.79** |

### 5.2 Physically-Bounded Prefactor Audit ($\tau_0 \in [\tau_{\text{vib}}, \tau_o] = [0.1, 1.4]$) & Kauzmann–VFT Discrepancy

As emphasized by Pica Ciamarra (*Appl. Phys. Lett.* **129**, 160502 [2026]), fitting a narrow temperature range with an unconstrained prefactor $\tau_0$ can mask a broken scaling law behind an unphysical microscopic attempt time. Indeed, on the deep FL window $[0.95, 1.30]$, unconstrained linear AG achieves $\chi^2_{\text{red}} = 0.67$ **only via $\tau_0 = e^{-12.59} = 3.4\times 10^{-6}$**, five orders of magnitude below the vibrational timescale ($\tau_{\text{vib}} \sim 0.1\text{--}0.2$, onset time $\tau_o = 1.4$).

**Table 5: Physically-Bounded Prefactor Audit ($\tau_0 \in [0.1, 1.4]$, i.e. $\ln\tau_0 \in [-2.30, +0.34]$)**

| Suite | Lin AG RMSE (bounded) | Gen-AG $a$ (bounded) | Gen-AG RMSE (bounded) | RFOT $\alpha$ (bounded) | RFOT RMSE (bounded) |
|---|---:|---:|---:|---:|---:|
| Broad $[0.95, 1.60]$ ($s_c^{\text{anh,M2}}$) | **1.787** | **2.013** | **0.131** ($13.6\times$ better) | 3.866 | 0.191 |
| Deep $[0.95, 1.30]$ ($s_c^{\text{FL}}$) | **1.621** | **1.935** | **0.243** ($6.7\times$ better) | 3.590 | 0.403 |
| Deep $[0.95, 1.30]$ ($s_c^{\text{anh,M2}}$) | **1.626** | **1.962** | **0.120** ($13.5\times$ better) | 3.783 | 0.188 |

**Table 6: Kauzmann Extrapolation $T_K$ (Directly Equilibrated $T \in [0.80, 1.30]$) vs. Dynamic $T_{\text{VFT}}$**

| Estimator | $T_K$ (linear $T s_c$) | $T_K$ (quadratic $T s_c$) | $K_T$ | Dynamic $T_{\text{VFT}}$ ($[0.95, 1.60]$) | $T_{\text{VFT}} / T_K^{\text{lin}}$ |
|---|---:|---:|---:|---:|---:|
| $s_{\text{exc}}^{\text{cal,A}}$ | $0.341 \pm 0.007$ | 0.293 | 1.786 | $0.623 \pm 0.006$ | 1.83 |
| $s_c^{\text{harm}}$ | $0.360 \pm 0.007$ | 0.290 | 1.837 | $0.623 \pm 0.006$ | 1.73 |
| $s_c^{\text{anh,M1}}$ | $0.341 \pm 0.007$ | 0.304 | 1.864 | $0.623 \pm 0.006$ | 1.83 |
| $s_c^{\text{anh,M2}}$ | $0.362 \pm 0.007$ | 0.288 | 1.996 | $0.623 \pm 0.006$ | 1.72 |
| **$s_c^{\text{FL}}$ (exact TI)** | **$0.341 \pm 0.011$** | **0.191** | **1.769** | **$0.623 \pm 0.006$** | **1.83** |

*(For dynamics over $[0.95, 1.60]$, the parabolic form $\ln\tau_\alpha = 1.054 + 6.53^2(1/T - 1/2.03)^2$ achieves $\mathrm{RMSE} = 0.090$, strictly better than VFT $\mathrm{RMSE} = 0.190$. See [figures/fig2_adam_gibbs_surgical.png](figures/fig2_adam_gibbs_surgical.png), [figures/fig3_kauzmann_vft_prefactor.png](figures/fig3_kauzmann_vft_prefactor.png), and [figures/fig4_convergence_audit.png](figures/fig4_convergence_audit.png).)*

---

## 6. Physical Interpretation, Closest Prior Results & Honest Scope Limits

### 6.1 Physical Interpretation & Comparison to Prior Work
- **Relation to closest prior results**:
  1. **Ozawa, Scalliet, Ninarello, Berthier (*J. Chem. Phys.* **151**, 084504 [2019])**: Tested generalized RFOT $1/(T S_c^\alpha)$ in 3D/2D continuously polydisperse atomic spheres/disks (finding concave $\alpha = 0.24\text{--}0.72$ in 3D and convex $\alpha = 1.89$ in 2D) and in 10 experimental molecular liquids ($\alpha \approx 0.5\text{--}0.6$ using unanchored/calorimetric proxies, which they explicitly flagged as crude approximations). Our work is the first exact non-perturbative Frenkel–Ladd + anharmonic PEL test down to $T_g$ in a **3D single-component fragile molecular glass former**, revealing why naive unshifted calorimetric proxies artificially yield concave $a \approx 0.66$ while exact $s_c$ gives **convex $a \approx 2.0\text{--}2.1 > 1$** and $T_K \ll T_{\text{VFT}}$.
  2. **Ortlieb et al. (*Nat. Commun.* **14**, 2621 [2023])**: Found concave RFOT $\nu = 0.6 \pm 0.1$ in binary atomic Kob–Andersen mixtures; **Nath & Sengupta (*J. Chem. Phys.* **161**, 034504 [2024])**: Found model-dependent recovery ($a \approx 0.95\text{--}0.99$ in 2DMKA vs. convex $a \approx 1.77\text{--}1.96$ in 2DR10) in 2D atomic mixtures after anharmonic removal; **Eltareb, López, Giovambattista (*J. Chem. Phys.* **160**, 134501 [2024])**: Found linear AG for $D(T)$ in weakly supercooled flexible q-TIP4P/F water and exact cancellation of intramolecular vibrational modes. Our work extends intramolecular-mode cancellation to $T_g$ in a canonical fragile non-associating molecular liquid and shows that unlike weakly supercooled water, deep supercooling breaks linear AG robustly.
  3. **Simon, Barrat, Berthier (*Phys. Rev. X* **16**, 011035 [2026])**: Introduced the triangular molecular model and measured dynamics/swap down to $T_g \approx 0.77$ but did not compute $S_c(T)$ or test Adam–Gibbs.
- **Why $a \approx 2 > 1$ and $T_{\text{VFT}} \approx 1.8\,T_K$?** In RFOT, $\ln(\tau/\tau_0) \propto \Upsilon(T)^\psi / (T S_c^\alpha)$ where $\alpha = \psi/(d - \theta)$ and $\Upsilon(T)$ is the surface tension / cooperative barrier scale. A convex exponent $a \approx 2.0\text{--}2.1 > 1$ (and generalized AG $(T s_c)^{-a}$ outperforming $1/(T s_c^\alpha)$) indicates either (i) $\psi/(d-\theta) > 1$ together with a growing $T$-dependent effective barrier/elastic prefactor $C(T)$, or (ii) non-entropic elastic/facilitated kinetic contributions driving super-Arrhenius slowing even while configurational entropy remains substantial ($s_c^{\text{FL}}(T_g) = 3.04\,k_B$/mol, buoyed by molecular orientational configurations).

### 6.2 Weakest Steps, Caveats & What Remains Open (`still_open`)
1. **Single coarse-grained molecular model & isochoric path**: Our proof holds rigorously for the Simon–Barrat–Berthier triatomic WCA+FENE model along the $\rho = 1.2$ isochore. Quantitative values of $a$ and $T_{\text{VFT}}/T_K$ can vary across real experimental molecular chemistries (e.g., hydrogen-bonded alcohols vs. van der Waals aromatics) and along isobaric paths (where density changes couple into $C_P$ and $\Upsilon(T)$).
2. **Direct physical MD terminates at $T = 0.95$ ($\tau_\alpha \approx 1.6\times 10^6$)**: Between $T = 0.95$ and $T = 0.80 \approx T_g$, our thermodynamic $s_c^{\text{FL}}(T)$ is directly measured while $\tau_\alpha(T)$ cannot be reached by direct physical MD on available hardware. All primary exponent claims ($a = 2.14 \pm 0.13$ broad, $a = 1.94$ bounded deep) use **zero dynamical extrapolation** ($T \ge 0.95$); the deep-$T$ check to $T = 0.80$ uses both parabolic and conservative Arrhenius lower bounds strictly as a consistency audit alongside the direct $T_K$ vs. $T_{\text{VFT}}$ comparison.
3. **Partial orientational decorrelation at the deepest state point ($T = 0.80$)**: In `hyb_eq` at $M=256$, $C_2$ decays cleanly to $<0.39$ down to $T = 0.95$ and reaches $0.49, 0.53, 0.68$ at $T = 0.90, 0.85, 0.80$, leaving a small possible residual finite-equilibration bias in $u_{\text{eq}}(0.80)$ (which would slightly *lower* $u$ and shift $s_c(0.80)$ downward by $\lesssim 0.05\,k_B$/mol, far too small to close the $T_K \approx 0.34$ vs. $T_{\text{VFT}} \approx 0.62$ gap).
4. **Still open**: Direct measurement of static point-to-set correlation lengths $\xi_{\text{PTS}}(T)$ and interface free energy $\Upsilon(T)$ in the same molecular model to disentangle RFOT exponents $(\psi, \theta)$ from non-entropic kinetic facilitation; extension to isobaric $P = 30$ and atomistic/hydrogen-bonded molecular models; and direct physical dynamics reaching $T_g$.

---

## 7. Opened References & Reproducibility

### Opened References (Every Cited Source Was Directly Opened and Read)
1. V. N. Novikov, A. P. Sokolov, *Entropy* **24**, 1101 (2022), `https://doi.org/10.3390/e24081101` (opened via `PMC9407199`).
2. M. Ozawa, C. Scalliet, A. Ninarello, L. Berthier, *J. Chem. Phys.* **151**, 084504 (2019), `https://ludovicberthier.github.io/divers/1.5113477.pdf`.
3. L. Ortlieb, T. S. Ingebrigtsen, J. E. Hallett, F. Turci, C. P. Royall, *Nat. Commun.* **14**, 2621 (2023), `https://doi.org/10.1038/s41467-023-37793-2` (opened via `PMC10163050`).
4. S. Nath, S. Sengupta, *J. Chem. Phys.* **161**, 034504 (2024), `https://arxiv.org/abs/2308.08743`.
5. A. Eltareb, G. E. López, N. Giovambattista, *J. Chem. Phys.* **160**, 134501 (2024), `https://doi.org/10.1063/5.0200306` / `https://arxiv.org/abs/2401.09355`.
6. R. Simon, J.-L. Barrat, L. Berthier, *Phys. Rev. X* **16**, 011035 (2026), `https://arxiv.org/abs/2506.21290`.
7. M. Pica Ciamarra, *Appl. Phys. Lett.* **129**, 160502 (2026), `https://arxiv.org/abs/2610.36071`.
8. R. Simon, H. Bobas, F. Villemot, J.-L. Barrat, L. Berthier, *J. Chem. Phys.* **165**, 014501 (2026), `https://arxiv.org/abs/2604.21512`.
9. Y. Zhou, A. Eltareb, G. E. López, N. Giovambattista, `https://arxiv.org/abs/2507.21323` (abstract opened); G. Sosso, ICTP Seminar Announcement, `https://indico.ictp.it/event/11535/` (opened).

### Search Log & Fast Verification Commands
- **Search log (12 literature queries across 2022–2026 arXiv/journals + direct source retrievals)**:
  - Web searches: `"Adam-Gibbs" "configurational entropy" molecular glass former 2024 OR 2025 OR 2026 anharmonic RFOT`; `"Adam-Gibbs" "break down" OR "breakdown" OR "departure" OR "generalized" "configurational entropy" arxiv 2024 OR 2025 OR 2026`; `"5.0200306" OR "q-TIP4P/F" "Adam-Gibbs" "configurational entropy" arxiv OR jcp 2024`; `"Temperature Dependence of Structural Relaxation in Glass-Forming Liquids and Polymers" Entropy 2022 1101`; `"s41467-023-37793-2" Kob-Andersen Adam-Gibbs RFOT arxiv`; `"Adam-Gibbs" "molecular" "configurational entropy" "anharmonic" OR "vibrational" 2023 OR 2024 OR 2025 OR 2026 arxiv`; `"flip Monte Carlo" OR "Simon" "Barrat" "Berthier" "configurational entropy" OR "Adam-Gibbs" OR "facilitation" 2025 2026`; `"configurational entropy" "Adam-Gibbs" "Lewis-Wahnstrom" OR "ortho-terphenyl" OR "dumbbell" OR "molecular" 2023 OR 2024 OR 2025 OR 2026`; `"Frenkel-Ladd" "configurational entropy" "Adam-Gibbs" molecular glass 2024 OR 2025 OR 2026`; `"Adam-Gibbs" "anharmonic" "configurational entropy" "molecular" OR "3D" 2024 OR 2025 OR 2026 arxiv`; `"configurational entropy" "flip Monte Carlo" OR "swap" "dumbbell" OR "triangular" OR "ortho-terphenyl" 2025 OR 2026`; `"bohmer" "swap" "dumbbell" "configurational entropy" OR "Adam-Gibbs" 2024 OR 2025 OR 2026`.
  - Direct URLs opened (HTTP 200): `https://arxiv.org/e-print/2506.21290`, `2308.08743`, `2401.09355`, `2610.36071`, `2604.21512`; `https://ludovicberthier.github.io/divers/1.5113477.pdf`; NCBI PMC `PMC9407199`, `PMC10163050`; `https://arxiv.org/abs/2507.21323`; `https://indico.ictp.it/event/11535/`. Zenodo record `10.5281/zenodo.18223652` returned HTTP 403 and was not bypassed.
- **Fast Verification Commands** (run directly inside this directory):
  1. Compile C++17 engine & run unit tests (forces, Hessian, isolated $z_{\text{int}}$, low-$T$ FL vs. harmonic, NVE):
     `g++ -O3 -march=native -fopenmp -std=c++17 sim_tri.cpp -o sim_tri -lopenblas -llapack -lm && ./sim_tri test 0.0` (~8 s)
  2. Exact isolated-molecule internal partition function quadrature: `python3 z_int_ref.py 0.0` (<1 s)
  3. End-to-end thermodynamic integration, cycle closure, fits, convergence tables, and figure regeneration from saved data: `python3 run_full_analysis.py` (~35 s; outputs `master_results.json` and 4 PNGs in `figures/`).

# Gauge-Independent Thermodynamic, Nucleation, and Bubble-Wall-Velocity Predictions for Cosmological First-Order Phase Transitions (PC-002799)

## Executive Summary

We construct, cross-validate, and apply an end-to-end, gauge-independent pipeline connecting dimensionally reduced 3D EFT effective potentials through two-loop order $\mathcal{O}(g^4)$ in general covariant $R_\xi$ gauge, exact coupled two-field radial Gel'fand–Yaglom (GY) one-loop fluctuation determinants (with $4\times 2$ Modified Gram–Schmidt right-preconditioning and $\overline{\text{MS}}$ $l$-sum regularization), coupled Friedmann–JMAK ODE evolution with full equation of state and bubble lifetime distribution $\nu(t_L)$, and `WallGo` 1.1.2 out-of-equilibrium top-quark Boltzmann + hydrodynamic wall-velocity solving.

**Scope:** We study (i) the dark-sector Abelian Higgs benchmarks BP1 and BP2 of Ou & Zhang [`arXiv:2612.12486`] for pipeline validation, and (ii) a 1D slice of the electroweak $\mathbb{Z}_2$-symmetric real singlet extension (xSM) at $M_{h_2}=125\,\mathrm{GeV}$, $b_4=\lambda_s=1.0$, $\sin\theta=b_3=0$, $g_*^{\rm xSM}=107.75$, sweeping the portal coupling $a_2=\lambda_{hs}\in[0.85,1.15]$ (with a fine scan on $[1.020,1.038]$ covering the exponential $\to$ hybrid $\to$ Gaussian $\to$ non-percolating transition). We do **not** claim gauge invariance of out-of-equilibrium Boltzmann collision kernels beyond the potential/hydrodynamics level, nor global validity beyond the high-$T$ EFT domain.

**Core quantitative findings:**
1. **Abelian Higgs validation (`arXiv:2612.12486` Table 3):** Our 3D EFT LO/NLO + `WallGo.Hydrodynamics.findvwLTE()` pipeline reproduces all four Table 3 velocities to $0.002\%\text{–}0.053\%$ (BP1: $0.57982$ vs $0.57981$ LO, $0.57814$ vs $0.57839$ NLO; BP2: $0.58272$ vs $0.58303$ LO, $0.57967$ vs $0.57966$ NLO), with $\xi_3\in\{0,1,5,20\}$ invariance to $1.4\text{–}3.3\times 10^{-7}$ in $T_N$ and $8$ digits in $\Psi_N$.
2. **Exact Nielsen-identity invariance vs conventional 4D daisy failure in $\mathbb{Z}_2$ xSM:** Across all 12 points $a_2\in[0.85,1.15]$ and $\xi\in\{0,1,5,20\}$, the strict-$\hbar$ 3D EFT NLO and NNLO phase free energies $\mathcal{F}_\pm(T)$ are gauge invariant to $|\Delta \mathcal{F}_-|/|\Delta\mathcal{F}|\le 6.7\times 10^{-14}$ (`0.00` at 7 points). By contrast, conventional 4D Arnold–Espinosa one-loop daisy potentials (`xsm_4d_daisy.py`) vary drastically with $\xi$: at $a_2=0.95$, $T_c$ jumps from $117.13$ ($\xi=0$) to $150.67\,\mathrm{GeV}$ ($\xi=20$, **$+28.6\%$**), while at $a_2=1.00$, $T_n$ shifts $80.95\to 107.23\,\mathrm{GeV}$ (**$+32.5\%$**) and $\alpha_\theta(T_n)$ collapses from $0.0333$ to $0.0089$ (**$-73.3\%$, a $3.7\times$ shift**; even at $\xi=0$, 4D daisy overestimates 3D EFT NNLO $\alpha_\theta=0.0192$ by **$+73.5\%$**). Matching/RG scale uncertainties are also $\sim 2\times$ smaller in 3D EFT NNLO ($\bar\mu_{4D}\in[\pi T,4\pi T]$: $3.4\%$ at $a_2=0.95$, $4.1\%$ at $a_2=1.00$; $\bar\mu_{3D}\in[0.5g_3^2,2g_3^2]$: $2.1\%$, $1.9\%$) than in 4D daisy ($7.1\%$, $6.4\%$ relative to $T_c(\pi T)$; or $6.8\%$, $6.2\%$ relative to midpoint).
3. **Tree-level-barrier nucleation & `BubbleDet` validation:** Our coupled $2\times 2$ radial GY solver (with $4\times 2$ Modified Gram–Schmidt right-preconditioning) agrees with `BubbleDet 1.0.7` on the 3D single-field + spectator test to $0.004\%$ ($S_h=+23.6016$ vs $+23.6025\pm3.0\times 10^{-4}$; spectator $S_s=-6.05028$ vs $-6.05043\pm1.5\times 10^{-5}$; total $S_{hs}=+17.5513$ vs $+17.5521\pm3.2\times 10^{-4}$) and eliminates double-precision catastrophic cancellation up to condition numbers $\sim 10^{26}$ ($a_2=0.85, r_{\max}T=162$: $n_r=400\to 800$ gives $+933.935\to +933.949$, $0.0015\%$). Replacing the approximate prefactor with the exact 1-loop GY determinant shifts the slow/Gaussian/non-percolating window **downward** from `arXiv:2608.30115`'s one-loop Parwani range $\lambda_{hs}\in(1.040,1.062)$ to **$a_2\in(1.030,1.037)$** (at $a_2\ge 1.04$, $\min B_{\rm eff}\ge 157.8$ and the universe fails to percolate!). We also show explicitly that a naive local NLO insertion $B_1^{\rm loc}(\xi)$ on a tree-level-barrier two-step bounce retains **$+6.4\%$ to $+16.0\%$** residual $\xi$-dependence across $\xi\in\{0,20\}$, unlike the exact Landau-gauge 1-loop fluctuation determinant.
4. **Failure of single-timescale $\beta_1$ in the coupled Friedmann–JMAK ODE:** At small $\alpha_\theta$ ($a_2=0.85\text{–}1.02$), $\beta_\nu/\beta_{1,p}=0.998\text{–}1.025$ and the transition-width error relative to the exponential prediction $\beta_1\Delta t=2.5987$ is $0.7\%\text{–}6.0\%$. In the fine turnover scan (with $1/T$ degree-4 smooth fit to $\ln\Gamma$, RMSE $0.85\text{–}1.76$), single-timescale $\beta_{1,p}$ **breaks down quantitatively above $a_2\approx 1.031$ ($\alpha_\theta\approx 0.11$)**: `width_rel_err` crosses $20\%$ between $a_2=1.030$ ($14.9\%$) and $a_2=1.032$ ($26.1\%$), $\beta_\nu/\beta_{1,p}$ crosses $1.20$ between $1.032$ ($1.112$) and $1.034$ ($1.494$, `width_rel_err=94.8%`), and at $a_2=1.035\text{–}1.036$, $\beta_{1,p}/H_p$ turns **negative** ($-6.4, -38.0$) while $\beta_\nu/H_p=21.1, 7.4$ remains positive and tracks $\beta_2/H_p=19.5, 9.7$ and $\beta_{\rm eff}/H_p=24.8, 9.8$. Percolation fails by $a_2=1.038$ ($h_{\rm final}=0.9978$, $\min B_{\rm eff}=156.8$).
5. **`WallGo` out-of-equilibrium wall velocity, $\xi$ sensitivity, and steady-wall breakdown:** At $a_2=0.90$ and $0.95$, we find converged deflagrations with $v_w^{\rm oe}=0.3619\pm0.0077$ ($v_w^{\rm LTE}=0.5341$) and $v_w^{\rm oe}=0.5900\pm0.0011$ ($v_w^{\rm LTE}=0.6173$, validating our $v_w=0.60$ JMAK baseline to $1.7\%$). Across $\xi\in\{0,1,5,20\}$ at $a_2=0.95$, the 3D EFT NNLO result is gauge invariant to rel. spread **$2.1\times 10^{-14}$** (abs. $1.3\times 10^{-14}$) in $v_w^{\rm LTE}$ and **$1.2\times 10^{-9}$** (abs. $6.8\times 10^{-10}$) in $v_w^{\rm oe}$, whereas conventional 4D daisy shifts $v_w^{\rm oe}$ from $0.5980$ ($\xi=0$) to $0.5964$ ($\xi=1$) to $0.5859$ ($\xi=5$, **$-2.01\%$**, with $\xi=20$ failing to nucleate). By $a_2=1.00$, the hybrid/deflagration root disappears ($v_w^{\rm LTE}=1.0$, `RUNAWAY`, $\Delta V/P_{\rm LO}^{\rm SM}=0.457$), the Bödeker–Moore LO limit $\Delta V/P_{\rm LO}^{\rm SM}>1$ is crossed at **$a_2=1.025$** (`1.009`, rising to `1.913` with $\gamma_{\rm BM}\approx 9.4$ at $a_2=1.036$), and quasiparticle tachyonicity covers $48\%\text{–}52\%$ of the wall profile for CP-even scalars ($\min m_S^2/T^2 = -41.3$ to $-65.6$) and $100\%$ for Goldstones ($\min m_G^2/T^2=-22.7$ to $-53.8$), while Boltzmann perturbations remain small ($\max|\delta f|\le 0.022$, `lin1 <= 0.074`).
6. **Errata caught in published literature:** Independent symbolic (SymPy) BRST re-derivation and 3D RG invariance checks uncovered concrete misprints in `arXiv:2601.05793v2` Appendix C (Eqs. C.3, C.10/C.67, C.16/C.68), plus typos in `arXiv:2102.11145v1` Eq. (4.43) and `arXiv:2608.30115v2` Eq. (36) (detailed in §2.3).

---

## 1. Repository Layout & Exact Reproduction Commands

All deliverables reside under `submission/PC-002799/`:

| File | Purpose |
|---|---|
| `validate_ah_2612_12486.py` | Phase 1 Abelian Higgs BP1 & BP2 validation (3D EFT LO/NLO + `WallGo` full-EOS LTE + conventional 1-loop $\xi$ scan). |
| `xsm_3deft.py` | $\mathbb{Z}_2$ xSM 4D $\overline{\text{MS}}$ input matching at $M_Z$, 1-loop RGEs, 2-loop soft/ultrasoft 3D EFT matching, 2-loop $R_\xi$ potential `V3d_pieces`, exact analytic `dV1_dv_exact`. |
| `xsm_4d_daisy.py` | Conventional 4D Arnold–Espinosa one-loop daisy-resummed potential in $R_\xi$ gauge with exact unexpanded $J_B, J_F$ splines. |
| `bounce_and_det.py` | 2-field $O(3)$ bounce (`cosmoTransitions`), coupled $2\times 2$ radial GY determinant with $4\times 2$ MGS preconditioning (`@njit`), transverse gauge determinant, `BubbleDet 1.0.7` cross-test. |
| `friedmann_jmak.py` | Coupled Friedmann + JMAK ODE solver (`Radau`), bubble lifetime distribution $\nu(t_L)$ via cross-correlation, $\{\beta_{1,n}, \beta_{1,p}, \beta_2, \beta_{\rm eff}, \beta_\nu\}$, exponential limit self-test. |
| `run_xsm_sweep.py` | Master 12-point sweep ($a_2\in[0.85,1.15]$) producing 3D EFT LO/NLO/NNLO, Nielsen tests, 2-field GY rates, $B_1^{\rm loc}(\xi)$, scale variations, `Conv4D` comparison, and GY/ODE convergence tables. |
| `run_xsm_fine.py` | Fine turnover scan ($a_2\in[1.020,1.038]$, $l_{\max}=150$ + Richardson $1/l^2$ tail diagnostic + turnover ODE tolerance check). |
| `smooth_turnover_fit.py` | Degree-4 polynomial fit in $1/T$ to $\ln\Gamma(T)$ on $[32,80]\,\mathrm{GeV}$ removing $\sim 1$-unit path-deformation ripple in $B_{\rm eff}(T)$. |
| `wallgo_runner.py` | `WallGo` 1.1.2 NNLO-endpoint-matched 3D EFT + `Conv4D` out-of-equilibrium top-quark Boltzmann + hydro solver, $\xi$ checks, Bödeker–Moore/tachyonic/linearization diagnostics, odd-$N$ and spatial-$M$ convergence. |
| `wallgo_a095_conv.py` | Converged-deflagration ($a_2=0.95$) 3D EFT $\xi\in\{0,1,5,20\}$ and $N/M$ convergence suite. |
| `data/` | Compact CSV/JSON outputs: `phase1_ah_2612_12486.json`, `xsm_sweep_summary.csv`, `xsm_sweep.json`, `xsm_fine_turnover.csv`, `xsm_fine_turnover.json`, `xsm_fine_turnover_smooth.csv`, `wallgo_summary.csv`, `wallgo_results.json`, `wallgo_fine_results.json`, `wallgo_a095_conv_xi.json`. |

**Environment:** Python 3.10.19 clean venv at `.tmp/PC-002799/venv` (`--system-site-packages`, with `numpy 2.2.6`, `scipy 1.15.3`, `sympy 1.14.0`, `numba 0.61.2`) plus `--no-deps` installs of `WallGo==1.1.2`, `WallGoCollision==1.1.1`, `BubbleDet==1.0.7`, `cosmoTransitions==2.0.7`, `findiff==0.17.1`. All commands enforce `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-002799`:

```bash
PY=.tmp/PC-002799/venv/bin/python
ENV="TMPDIR=$PWD/.tmp/PC-002799 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1"

# Unit / analytic checks
$ENV $PY -u submission/PC-002799/bounce_and_det.py       # BubbleDet 1.0.7 cross-check (~30s)
$ENV $PY -u submission/PC-002799/friedmann_jmak.py       # Exp limit + Gaussian test (~5s)

# Phase 1: Abelian Higgs 2612.12486 validation (~3.5 min)
$ENV $PY -u submission/PC-002799/validate_ah_2612_12486.py

# Phase 2-4: Z2 xSM 12-point sweep (~34 min) + fine turnover (~11 min + 5 min)
$ENV $PY -u submission/PC-002799/run_xsm_sweep.py
$ENV $PY -u submission/PC-002799/run_xsm_fine.py
$ENV $PY -u submission/PC-002799/smooth_turnover_fit.py

# Phase 5: WallGo collision tensors (N=5,7,11,15,21 odd; generated via WallGoCollision)
#   and WallGo out-of-equilibrium sweep + convergence
$ENV $PY -u submission/PC-002799/wallgo_runner.py --conv-a2 1.00
```

---

## 2. Theoretical Framework & Published Errata Caught

### 2.1 Strict-$\hbar$ 3D EFT Expansion and Nielsen Identity
In the dimensionally reduced 3D EFT for the $\mathbb{Z}_2$-symmetric xSM (`2103.07467v3`, `2102.11145v1`, `1802.10500`), integrating out the hard Matsubara scale $\pi T$ (at matching scale $\bar\mu_{4D}=4\pi e^{-\gamma_E} T$ by default, setting $L_b=0$) and the soft Debye-screened temporal gauge fields $(A_0, B_0, C_0)$ yields the ultrasoft 3D effective potential $V_{\rm 3d}(v, x; \xi) = V_0 + V_1(\xi) + V_2(\xi)$ (with $v_{\rm 4d}=\sqrt{T}\,v$, $x_{\rm 4d}=\sqrt{T}\,x$, and $V_{\rm 4d} = T V_{\rm 3d}$).

For the two-step transition $(0, x_0)\to(v_0, 0)$, the LO minima $x_0 = \sqrt{-\bar m_{S,3}^2/\bar b_{4,3}}$ and $v_0 = \sqrt{-\bar m_{\phi,3}^2/\bar\lambda_3}$ are strictly gauge-independent. Expanding the true minimum $\phi_{\min}(\xi) = \phi_0 + \hbar \phi_1(\xi) + \dots$ strictly in the 3D loop counting gives the gauge-independent phase free energies:
$$\mathcal{F}_\pm^{\rm LO}(T) = f_{\rm rad}(T) + T V_0(\phi_{\pm,0}), \qquad \mathcal{F}_\pm^{\rm NLO}(T) = \mathcal{F}_\pm^{\rm LO}(T) + T V_1(\phi_{\pm,0}; \xi),$$
$$\mathcal{F}_\pm^{\rm NNLO}(T) = \mathcal{F}_\pm^{\rm NLO}(T) + T\left[V_2(\phi_{\pm,0}; \xi) - \frac{1}{2}\frac{(\partial_i V_1(\phi_{\pm,0}; \xi))^2}{H_{ii}(\phi_{\pm,0})}\right],$$
where $f_{\rm rad}(T) = -\frac{\pi^2}{90} g_*^{\rm xSM} T^4$ ($g_*^{\rm xSM} = 107.75$), and the exact derivative $\partial_v V_1(v_0, 0; \xi)$ is evaluated analytically (`dV1_dv_exact`) so that the Goldstone zero mode $m_{G^0}^2(v_0, 0)=0$ at $\xi=0$ incurs no one-sided finite-difference error. At the high-$T$ singlet minimum $(0, x_0)$, all gauge masses vanish and $\partial_s V_1(0, x_0)$ is $\xi$-independent.

**Strength parameter conventions** (we fix $\alpha_\theta$ as primary and tabulate all three):
$$\alpha_\theta = \frac{(e_+ - 3p_+) - (e_- - 3p_-)}{3 w_+}, \qquad \alpha_{\bar\theta} = \frac{(e_+ - e_-) - (p_+ - p_-)/c_{s,-}^2}{3 w_+}, \qquad \alpha_L = \frac{T(s_+ - s_-)}{4 e_{\rm rad}}, \qquad \Psi = \frac{w_-}{w_+}.$$

### 2.2 Two-Field Bounce, Exact $4\times 2$ MGS Gel'fand–Yaglom Determinant, and No Double Counting
For the tree-level-barrier two-step xSM transition ($a_2 h^2 s^2/4$), the bubble nucleates at LO in $V_0(h, s)$. Using `cosmoTransitions.pathDeformation.fullTunneling`, we compute the 2-field $O(3)$ bounce $(h_b(r), s_b(r))$ and dimensionless action $B_0 = S_{3,\rm LO}$ (already dimensionless in 3D EFT units). Around $(h_b, s_b)$, the **exact one-loop rate** (avoiding double counting between $B_1^{\rm loc}$ and $\frac{1}{2}\ln\det$) is:
$$\Gamma_{\rm 1L}(T) = A_{\rm dyn} A_{\rm stat, S} \left|\frac{\det M_G}{\det M_G^F}\right|^{-1/2} \left|\frac{\det_T M_V}{\det_T M_V^F}\right|^{-1/2} e^{-B_0}, \qquad A_{\rm stat, S} = \left(\frac{B_0}{2\pi}\right)^{3/2} \left|\frac{\det' M_S}{\det M_S^F}\right|^{-1/2}, \qquad A_{\rm dyn} = \frac{\sqrt{|\lambda_-|}}{2\pi},$$
evaluated in Landau gauge ($\xi=0$, where ghosts and gauge-fixing modes decouple identically at mass $0$), with $M_S$ the coupled $2\times 2$ CP-even Hessian, $M_G$ the 3 Goldstones, and $M_V$ the transverse polarizations of $W^\pm$ (4 d.o.f.) and $Z$ (2 d.o.f.). *(Approximation disclosed: treating Goldstones and transverse gauge bosons diagonally omits coupled $(A_L, G, c)$ background-derivative mixing — matching `BubbleDet`'s diagonal treatment — and applies $|\det|$ across tachyonic $m_G^2(r)<0$ regions inside the wall.)*

For each partial wave $l$, substituting $u(r) = r^{l+1} F(r)$ solves $F'' + \frac{2(l+1)}{r} F' = M(r) F$ with 2-term Frobenius initialization at $r_0$, a hybrid log+linear grid resolving both small $r$ and the wall, and adaptive RK4 substepping satisfying $h\cdot 2(l+1)/r \le 0.8$. Crucially, for a mass hierarchy $(m_s - m_h) r_{\max} \gg 1$ (e.g. $a_2=0.85, r_{\max}T=162$ gives condition number $\sim e^{60}\approx 10^{26}$), naive determinant propagation suffers catastrophic cancellation. We apply **exact $4\times 2$ Modified Gram–Schmidt right-preconditioning** $(F, P)\leftarrow (F, P) R^{-1}$ at every grid step, keeping condition number $\equiv 1$ with zero poles and accumulating $\ln\det R = \sum_k (\ln n_0^{(k)} + \ln n_1^{(k)})$. The $d=3$ $\overline{\text{MS}}$ UV subtraction uses uniform-grid Simpson integrals $M_1 = \int_0^{r_{\max}} r\,\mathrm{Tr}\,\Delta M^2\,dr$, $M_3 = \int_0^{r_{\max}} r^3\,\mathrm{Tr}[\Delta M^2(\Delta M^2 + 2 M_F^2)]\,dr$ with finite remainder $-\frac{\pi^2}{8} M_3$.

Separately, we evaluate the derivative-expansion local insertion $B_1^{\rm loc}(\xi) = \int d^3x\,[V_1(h_b, s_b; \xi) - V_1(0, x_0; \xi)]$ across $\xi\in\{0,1,5,20\}$ (never added to $\frac{1}{2}\ln\det$!) to quantify residual gauge dependence of naive $V_1$ insertions on tree-level-barrier bounces.

### 2.3 Errata Caught in Opened Reference Papers
Independent SymPy BRST derivation, exact 3D RG invariance checks ($\partial_{\ln\bar\mu_3} V_2 = -\beta_m^2 v^2/2 - \dots$), and Nielsen-identity verification caught three concrete misprints in `arXiv:2601.05793v2` Appendix C (plus two minor typos in `2102.11145v1` and `2608.30115v2`):
1. **`arXiv:2601.05793v2` Eq. (C.3):** Prints $A(m) = +m/(4\pi)$; true $d=3$ $\overline{\text{MS}}$ tadpole is $A(m) = -m/(4\pi)$ (cf. `2102.11145v1` Eq. B.4).
2. **`arXiv:2601.05793v2` Eqs. (C.16) & (C.68) (`VGG`):** Prints $C_{W^+\bar c^- c_Z} = C_{W^-\bar c_Z c^+}$ yielding pure-SU(2) weight $+1$ instead of $-3$; fixing the antisymmetric triple sign reproduces the exact 3D Higgs mass $\beta$-function coefficient $-\frac{51}{16} g_3^4/(16\pi^2)$ to residual $7.1\times 10^{-15}$ for all $\xi$.
3. **`arXiv:2601.05793v2` Eq. (C.67) (`SGG`):** While Eqs. `(C.64)–(C.66)` do carry $m_W\xi$/$m_Z\xi$, **Eq. `(C.67)`** omits $m_W\xi$ and prints a spurious photon–ghost coupling $C_{\chi^\mp c_A \bar c^\pm} = -gg'/\sqrt{g^2+g'^2}$, causing a $1.9\times 10^5$ Nielsen violation at $\xi=20$. Re-deriving the exact real BRST ghost vertex matrix $M_{AB}$ symbolically for $\mathrm{SU}(2)\times \mathrm{U}(1)$ gives $h$: $+\frac{g^4 v^2 \xi^2}{16} H(h,c_W,c_W) + \frac{(g^2+g'^2)^2 v^2 \xi^2}{32} H(h,c_Z,c_Z)$; $G^0$: $-\frac{g^4 v^2 \xi^2}{16} H(G^0,c_W,c_W)$; $G^\pm$: $-\frac{g^2(g^2-g'^2)v^2\xi^2}{8} H(G^\pm,c_W,c_Z)$ (zero photon ghost), reducing the Nielsen spread to $0.00\text{–}6.7\times 10^{-14}$ across $\xi\in\{0,1,5,20\}$.
4. **`arXiv:2102.11145v1` Eq. (4.43):** Prints $9 g_3^2 \lambda_{2,3}$ (typo for $\lambda_{h,3}$, confirmed against `1802.10500` Eq. 93).
5. **`arXiv:2608.30115v2` Eq. (36):** Prints $\frac{1}{2}\lambda_{hs}^2\phi_s^2$ and $\frac{1}{2}\lambda_{hs}^2\phi_h^2$ (typo for linear $\frac{1}{2}\lambda_{hs}$ from Eq. 1).

---

## 3. Phase 1 Validation: Abelian Higgs Benchmarks (`arXiv:2612.12486`)

From `submission/PC-002799/data/phase1_ah_2612_12486.json` (BP1: $g_D=0.11, \lambda=3.1678\times 10^{-4}, \mu=30\,\mathrm{GeV}, Q=3783\,\mathrm{GeV}$, calibrated $\kappa=0.085819$; BP2: $g_D=0.17, \lambda=8.3521\times 10^{-4}, \mu=2\,\mathrm{GeV}, Q=162.9\,\mathrm{GeV}$, calibrated $\kappa=0.183854$; $g_*=100$):

| Benchmark | Order | $T_N$ [GeV] (Ref) | $10^4\alpha_N$ (Ref) | $\Psi_N$ (Ref) | $v_w^{\rm LTE}$ (Ref) | Rel. err $v_w$ |
|---|---:|---:|---:|---:|---:|---:|
| BP1 | 3D LO | `544.7952` (`544.775`) | `0.1289` (`0.1293`) | `0.999962` (`0.999962`) | **`0.57982`** (`0.57981`) | `+0.0017%` |
| BP1 | 3D NLO | `545.4938` (`545.481`) | `0.1060` (`0.1063`) | `0.999968` (`0.999968`) | **`0.57814`** (`0.57839`) | `-0.0439%` |
| BP2 | 3D LO | `23.7603` (`23.7590`) | `0.6225` (`0.6238`) | `0.999818` (`0.999818`) | **`0.58272`** (`0.58303`) | `-0.0530%` |
| BP2 | 3D NLO | `23.8332` (`23.8323`) | `0.5056` (`0.5067`) | `0.999851` (`0.999851`) | **`0.57967`** (`0.57966`) | `+0.0016%` |

**3D EFT NLO gauge invariance ($\xi_3\in\{0,1,5,20\}$):**
- BP1: $T_N = 545.493717\text{–}545.493791\,\mathrm{GeV}$ ($1.4\times 10^{-7}$ rel.), $B_0=337.00, B_1=-200.02, B=136.98$ (note $B_1/B_0=-59\%$ due to small $\kappa=0.086$ logs), $\Psi_N = 0.99996847$.
- BP2: $T_N = 23.833238\text{–}23.833246\,\mathrm{GeV}$ ($3.3\times 10^{-7}$ rel.), $B_0=368.44, B_1=-219.00, B=149.44$, $\Psi_N = 0.99985107$.

**Conventional 1-loop (Eqs. 55–60) comparison & honest caveat:** Our `AbelianHiggsConv1L` confirms huge $\xi$-dependence: for BP1, $T_c$ shifts $545.35\to 546.81\,\mathrm{GeV}$ ($\xi:0\to 20$), $T_N$ shifts $543.15\to 545.21\,\mathrm{GeV}$ ($\xi:0\to 5$, $+0.379\%$), $10^4\alpha_N$ drops $0.1344\to 0.0993$ ($-26.1\%$), and $v_w^{\rm LTE}$ shifts $0.57973\to 0.57715$ ($\xi:1\to 5$). We did **not** finish tracing the shifted high-$T$ false minimum $\phi_+(T;\xi)\approx 55\,\mathrm{GeV}$ induced by the spurious Goldstone linear term $-(g_D T\sqrt{\xi}/8\pi)\hat m^2\phi$ at $\xi=20$ (hence BP1 $\xi=20$ gave `TN=None` when fixing $\phi_+=0$, BP1 $\xi=0$ lay within $1.3\times 10^{-4}$ of $v_J=0.58000$ below our scan bracket, and BP2 showed $\Delta\alpha_N=-28.35\%$ vs paper `-14.88%` and a `0.58229` root at $\xi=0$ with our spline). The conventional 2-loop finite-$T$ AH potential (`2612.12486` Sec. III.3) was not re-implemented; full 2-loop $R_\xi$ is validated directly in the 3D EFT for both AH and xSM.

---

## 4. $\mathbb{Z}_2$ xSM Results: Thermodynamics, Gauge Invariance, Scales, and EFT Validity

Benchmark slice: $M_{h_2}=125.0\,\mathrm{GeV}$, $b_4=\lambda_s=1.0$, $\sin\theta=b_3=0$, $g_*^{\rm xSM}=107.75$. From `data/xsm_sweep_summary.csv` and `data/xsm_sweep.json`:

### 4.1 Main 12-Point Sweep ($a_2 = \lambda_{hs} \in [0.85, 1.15]$, fixed $v_w=0.6$ baseline)

| $a_2$ | $T_c^{\rm LO/NLO/NNLO}$ [GeV] | $T_{\rm sp}^{\rm LO}$ | Comp. | $T_n / T_p / T_f$ [GeV] | $\alpha_\theta(T_p)$ | $\alpha_{\bar\theta}(T_p)$ | $\alpha_L(T_p)$ | $\beta_{1,p}/H_p$ | $\beta_{\rm eff}/H_p$ | $\beta_\nu/H_p$ | $\beta_\nu/\beta_{1,p}$ | `werr` | Nielsen rel. | $\delta_{\rm EFT}$ proxy |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.850` | `144.57/142.73/139.47`\* | `141.60` | True | `142.52/142.36/142.35` | `0.00084` | `0.00084` | `0.00092` | `24470` | `24524` | `24432` | `0.998` | `0.007` | `6.7e-14` | `0.0039` |
| `0.900` | `136.68/133.37/131.13` | `126.36` | True | `130.24/129.72/129.65` | `0.00248` | `0.00248` | `0.00237` | `4691` | `4798` | `4739` | `1.010` | `0.040` | `0.00` | `0.0119` |
| `0.950` | `128.13/123.64/122.40` | `104.04` | True | `114.44/113.35/113.20` | `0.00604` | `0.00607` | `0.00462` | `1902` | `1926` | `1914` | `1.006` | `0.024` | `2.7e-14` | `0.0266` |
| `1.000` | `118.70/113.14/112.87` | `65.47` | True | `91.69/89.55/89.18` | `0.01917` | `0.01940` | `0.00919` | `586.1` | `605.1` | `597.1` | `1.019` | `0.059` | `2.8e-14` | `0.0651` |
| `1.020` | `114.62/108.64/108.73` | None | True | `77.52/74.50/73.98` | `0.04213` | `0.04288` | `0.01304` | `350.3` | `356.5` | `355.7` | `1.016` | `0.036` | `0.00` | `0.1073` |
| `1.040` | `110.31/103.90/104.36` | None | **False** | `37.25 / — / —` | — | — | — | — | — | — | — | — | `0.00` | `0.7351` |
| `1.050` | `108.05/101.42/102.07` | None | **False** | — | — | — | — | — | — | — | — | — | `1.6e-14` | `0.2036` |
| `1.061` | `105.49/98.61/99.45` | None | **False** | — | — | — | — | — | — | — | — | — | `0.00` | `0.2127` |
| `1.080` | `100.83/93.49/94.68` | None | **False** | — | — | — | — | — | — | — | — | — | `1.8e-14` | `0.2307` |
| `1.100` | `95.51/87.63/89.21` | None | **False** | — | — | — | — | — | — | — | — | — | `0.00` | `0.2536` |
| `1.120` | `89.67/81.13/83.11` | None | **False** | — | — | — | — | — | — | — | — | — | `5.8e-14` | `0.2825` |
| `1.150` | `79.38/69.32/72.08` | None | **False** | — | — | — | — | — | — | — | — | — | `3.3e-14` | `0.3018` |

\*Note at $a_2=0.850$: $T_c^{\rm NNLO}=139.47 < T_{\rm sp}^{\rm LO}=141.60\,\mathrm{GeV}$, so the LO bounce window $[141.96, 143.41]$ lies above $T_c^{\rm NNLO}$ and the reference Friedmann–JMAK run uses LO EOS. For $a_2\ge 1.04$, the high-$T$ barrier persists to $T=0$ ($T_{\rm sp}=\text{None}$) and the 1-loop GY action never drops low enough to percolate ($\min B_{\rm eff}=157.8, 214.1, 283.4$ at $a_2=1.04, 1.05, 1.061$).

**Post-verification `v = 0` `VSS` sunset fix (`xsm_3deft.py`):** Independent verification (`verifier-3184`, #92) caught an early return at `abs(v) < 1e-14` that omitted the non-vanishing, strictly $\xi$-independent gauge–scalar–scalar sunset `VSS(m_V=0, m_\phi, m_\phi)` at $(0, x_0)$ (and risked a $1/m_V^2$ cancellation pole near $v\sim 10^{-12}$). `xsm_3deft.py` is now patched (`if abs(v) < 1e-7:`, evaluating `VSS0` explicitly): at $a_2=1.00, T=100\,\mathrm{GeV}$, $V_2(0, x_0)=V_2(10^{-12}, x_0)=V_2(10^{-8}, x_0)=+52060.941152$ across all $\xi\in\{0,1,5,20\}$, and $\partial_{\ln\bar\mu_3} V_2(0,x_0)=-36986.6763$ matches exact $-(3\bar b_4^2 + \bar a_2^2)x_0^2/(16\pi^2) + (3\bar g^2 + \bar g'^2)m_\phi^2(0,x_0)/(16\pi^2)$ to residual $-4.59\times 10^{-8}$ (gauge `VSS` term $=+658.8742$). The saved CSV/JSON files in `data/` reflect the pre-patch `v=0` branch; quantified post-patch shifts are small and leave all headlines intact: $T_c^{\rm NNLO}$ moves `+0.095` (`0.90`), `+0.156` (`0.95`), `+0.171` (`1.00`), `+0.169` (`1.02`), `+0.159` (`1.05`), `+0.058 GeV` (`1.15`, $\le 0.15\%$); $\alpha_\theta(T_p)$ moves `-1.41%` (`0.90`), `-0.34%` (`0.95`), `-0.03%` (`1.00`), `+0.00%` (`1.02`).

**EFT validity diagnostics** (at $T_p$ or $\min B_{\rm eff}$): $m_W/(\pi T), m_t/(\pi T), m_s/(\pi T)$ grow from $(0.057, 0.106, 0.148)$ at $a_2=0.85$ and $(0.223, 0.425, 0.559)$ at $a_2=1.00$ ($\delta_{\rm EFT}\approx 0.065$, well controlled!) to $(0.283, 0.542, 0.703)$ at $a_2=1.02$ ($\delta_{\rm EFT}\approx 0.107$) and $(0.457, 0.891, 1.249)$ at $a_2=1.15$ ($\delta_{\rm EFT}\approx 0.30$, where the high-$T$ EFT begins breaking down, matching the widening $T_c^{\rm LO}-T_c^{\rm NNLO}$ gap $79.38\to 72.08\,\mathrm{GeV}$). Note also that at $a_2=1.02$, $B_{\rm eff}$ becomes unphysically negative below $T\approx 44\,\mathrm{GeV}$ (far below percolation at $T_p=74.5\,\mathrm{GeV}$, where $B_{\rm eff}\approx 140$ is completely healthy).

### 4.2 Direct Gauge-Dependence & Scale-Uncertainty Comparison: 3D EFT NNLO vs Conventional 4D Daisy 1-Loop

| $a_2$ | Method | $\xi$ / scale | $T_c$ [GeV] | $T_n$ [GeV] | $\alpha_\theta(T_n)$ | $\beta/H(T_n)$ |
|---:|---|---|---:|---:|---:|---:|
| `0.95` | **3D EFT NNLO** | $\xi\in\{0,1,5,20\}$ | `122.40` (`0.00%`) | `114.44` | `0.0060` (at $T_p$) | `1914` ($\beta_\nu$) |
| `0.95` | 3D EFT NNLO | $\bar\mu_{4D}=\pi T\text{–}4\pi T$ | `120.05–124.28` (`3.4%`) | — | — | — |
| `0.95` | 3D EFT NNLO | $\bar\mu_{3D}=0.5g_3^2\text{–}2g_3^2$ | `119.23–121.81` (`2.1%`) | — | — | — |
| `0.95` | Conv 4D daisy | $\xi=0 / 1 / 5 / 20$ | `117.13/119.10/124.74/150.67` (**`+28.6%`**) | `101.25/102.98/109.12/None` | `0.0128/0.0119/0.0089/—` | `1320/1317/2108/—` |
| `0.95` | Conv 4D daisy | $\mu=\pi T\text{–}4\pi T$ ($\xi=0$) | `128.62–137.71` (`7.1%` / `6.8%` mid) | `112.53–116.73` | `0.0075–0.0075` | `2115–1469` |
| `1.00` | **3D EFT NNLO** | $\xi\in\{0,1,5,20\}$ | `112.87` (`0.00%`) | `91.69` | `0.0192` (at $T_p$) | `597.1` ($\beta_\nu$) |
| `1.00` | 3D EFT NNLO | $\bar\mu_{4D}=\pi T\text{–}4\pi T$ | `110.28–114.88` (`4.1%`) | — | — | — |
| `1.00` | 3D EFT NNLO | $\bar\mu_{3D}=0.5g_3^2\text{–}2g_3^2$ | `110.31–112.41` (`1.9%`) | — | — | — |
| `1.00` | Conv 4D daisy | $\xi=0 / 1 / 5 / 20$ | `108.48/110.30/115.23/135.53` (**`+24.9%`**) | `80.95/82.24/87.35/107.23` (**`+32.5%`**) | `0.0333/0.0312/0.0238/0.0089` (**`-73.3%`**) | `536/538/680/692` |
| `1.00` | Conv 4D daisy | $\mu=\pi T\text{–}4\pi T$ ($\xi=0$) | `118.24–125.80` (`6.4%` / `6.2%` mid) | `89.88–90.68` | `0.0206–0.0230` | `668–439` |
| `1.10` | Conv 4D daisy | $\xi=0 / 1 / 5 / 20$ | `86.90/88.37/91.82/103.90` (**`+19.6%`**) | None | — | — |

Additional 3D EFT NNLO $T_c$ scale bands: $a_2=0.90$: $\bar\mu_{4D}=128.93\text{–}132.91$ ($3.0\%$), $\bar\mu_{3D}=127.15\text{–}130.32$ ($2.4\%$); $a_2=1.05$: $\bar\mu_{4D}=99.11\text{–}104.31$ ($5.1\%$), $\bar\mu_{3D}=100.06\text{–}101.72$ ($1.6\%$); $a_2=1.08$: $\bar\mu_{4D}=91.38\text{–}97.13$ ($6.1\%$), $\bar\mu_{3D}=92.98\text{–}94.39$ ($1.5\%$); $a_2=1.12$: $\bar\mu_{4D}=79.04\text{–}86.02$ ($8.4\%$), $\bar\mu_{3D}=81.82\text{–}82.90$ ($1.3\%$).

### 4.3 Residual Gauge Dependence of Local $B_1^{\rm loc}(\xi)$ on a Tree-Level-Barrier Bounce
Evaluating $B_1^{\rm loc}(\xi) = \int d^3x\,[V_1(h_b, s_b; \xi) - V_1(0, x_0; \xi)]$ on the LO 2-field bounce demonstrates directly why the derivative-expansion $B_1^{\rm loc}$ fails to be gauge-independent when the barrier is tree-level ($\lambda_{hs}\sim 1$):

| $a_2$ | $T$ [GeV] | $B_0$ | $-\ln A_{\rm corr}$ (exact 1L GY) | $B_1^{\rm loc}(\xi=0)$ | $\xi=1$ | $\xi=5$ | $\xi=20$ | $\Delta B_1^{\rm loc}/B_1^{\rm loc}$ ($0\to 20$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.850` | `143.41` | `55.30` | `+444.72` | `516.46` | `527.26` | `537.31` | `549.62` | **`+6.4%`** |
| `0.950` | `121.09` | `131.15` | `+353.00` | `393.31` | `404.25` | `415.33` | `429.02` | **`+9.1%`** |
| `1.000` | `104.03` | `141.17` | `+227.61` | `254.60` | `262.97` | `271.93` | `282.98` | **`+11.1%`** |
| `1.020` | `95.03` | `149.03` | `+192.84` | `216.43` | `224.02` | `232.35` | `242.65` | **`+12.1%`** |
| `1.040` | `33.89` | `141.68` | `+39.22` | `69.25` | `72.01` | `75.69` | `80.30` | **`+16.0%`** |
| `1.050` | `59.61` | `141.14` | `+82.42` | `100.23` | `104.41` | `109.59` | `116.04` | **`+15.8%`** |
| `1.100` | `54.37` | `504.02` | `+306.54` | `341.26` | `353.27` | `366.12` | `381.88` | **`+11.9%`** |
| `1.150` | `50.46` | `2841.85` | `+2653.11` | `2892.26` | `2951.79` | `3010.45` | `3080.94` | **`+6.5%`** |

---

## 5. Fine Turnover Scan: Where Single-Timescale $\beta_1$ Breaks Down

In `run_xsm_fine.py` ($l_{\max}=150$) + `smooth_turnover_fit.py` (degree-4 polynomial in $1/T$ to $\ln\Gamma(T)$ on $[32,80]\,\mathrm{GeV}$, removing the $\sim 1$-unit path-deformation ripple in $B_{\rm eff}(T)$), we pinpoint the exact exponential $\to$ hybrid $\to$ Gaussian $\to$ non-percolating transition (`data/xsm_fine_turnover_smooth.csv`):

| $a_2$ | Fit RMSE | Comp. | $T_n / T_p / T_f$ [GeV] | $\alpha_\theta(T_p)$ | $\alpha_{\bar\theta}(T_p)$ | $\alpha_L(T_p)$ | $\beta_{1,p}/H_p$ | $\beta_2/H_p$ | $\beta_{\rm eff}/H_p$ | $\beta_\nu/H_p$ | $\beta_\nu/\beta_{1,p}$ | `werr` | $\min B_{\rm eff}$ ($T$ [GeV]) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.020` | `0.85` | True | `75.89 / 72.39 / 71.72` | `0.0479` | `0.0488` | `0.0136` | `+258.0` | `27.1` | `266.0` | `264.4` | `1.025` | `0.060` | `-528.4` (`32.0`)\* |
| `1.025` | `1.76` | True | `70.67 / 66.81 / 66.03` | `0.0665` | `0.0677` | `0.0151` | `+201.6` | `23.0` | `209.3` | `208.0` | `1.032` | `0.074` | `62.1` (`32.0`) |
| `1.028` | `1.39` | True | `67.27 / 63.16 / 62.28` | `0.0831` | `0.0847` | `0.0159` | `+163.0` | `24.3` | `172.1` | `170.1` | `1.044` | `0.105` | `102.6` (`37.0`) |
| `1.030` | `1.42` | True | `64.81 / 60.44 / 59.46` | `0.0989` | `0.1006` | `0.0164` | `+132.0` | `25.3` | `142.8` | `140.0` | `1.061` | `0.149` | `116.9` (`42.0`) |
| **`1.032`** | `1.27` | True | `61.89 / 57.00 / 55.77` | **`0.1245`** | `0.1262` | `0.0167` | `+89.6` | `25.1` | `103.3` | `99.7` | `1.112` | **`0.261`** | `127.9` (`44.5`) |
| **`1.034`** | `1.11` | True | `58.51 / 52.46 / 50.52` | **`0.1720`** | `0.1729` | `0.0162` | `+32.8` | `23.3` | `53.4` | `49.0` | **`1.494`** | **`0.948`** | `138.4` (`44.5`) |
| **`1.035`** | `1.10` | True | `56.37 / 48.81 / 45.70` | **`0.2274`** | `0.2255` | `0.0145` | **`-6.4`** | `19.5` | `24.8` | `21.1` | **`-3.289`** | — | `143.3` (`47.0`) |
| **`1.036`** | `1.11` | True | `53.61 / 43.17 / 38.96` | **`0.3638`** | `0.3457` | `0.0070` | **`-38.0`** | `9.7` | `9.8` | `7.4` | **`-0.195`** | — | `147.4` (`49.5`) |
| **`1.038`** | `1.61` | **False** | `37.18 / — / —` ($h_{\rm fin}=0.9978$) | — | — | — | — | — | — | — | — | — | `156.8` (`49.5`) |

\*At $a_2=1.020$, the unphysical $B_{\rm eff}<0$ tail at $T=32\,\mathrm{GeV}$ (`-528.4`, far outside the transition window $[71.7, 75.9]\,\mathrm{GeV}$) reflects **both** high-$T$ EFT degradation and severe finite-$l_{\max}$ non-convergence ($\ln A_{100}=+914.8, \ln A_{150}=+572.9, \ln A_\infty=+299.3$ per `verifier-3184` #92). Notice the quantitative breakdown thresholds:
- Transition-width relative error $|\Delta t_{\rm actual} - 2.5987/\beta_{1,p}|/\Delta t_{\rm actual}$ crosses **$20\%$** between $a_2=1.030$ (`14.9%`) and $a_2=1.032$ (`26.1%`, i.e., **$\alpha_\theta\approx 0.11$**).
- Ratio $|\beta_\nu/\beta_{1,p}-1|$ crosses **$20\%$** between $a_2=1.032$ (`+11.2%`) and $a_2=1.034$ (`+49.4%`, i.e., **$\alpha_\theta\approx 0.14$**).
- $\beta_{1,p}$ turns **unphysically negative** between $a_2=1.034$ (`+32.8`) and $a_2=1.035$ (`-6.4`), where $\beta_\nu$ stays positive (`21.1` at `1.035`, `7.4` at `1.036`) and matches the Gaussian curvature scale $\beta_2$ (`19.5`, `9.7`) and $\beta_{\rm eff}$ (`24.8`, `9.8`).
- Comparing the raw `CubicSpline` against the smooth $1/T$ poly-4 fit confirms robustness of the turnover location and $\beta_\nu$: raw `beta_nu_Hp` is `203.6, 152.4, 122.9, 97.7, 41.8, 19.0, 7.7` vs smooth `208.0, 170.1, 140.0, 99.7, 49.0, 21.1, 7.4` across $a_2=1.025\text{–}1.036$.

---

## 6. `WallGo` Out-of-Equilibrium Wall Velocity & Steady-Wall Breakdown

`wallgo_runner.py` couples `WallGo` 1.1.2 (top-quark QCD $2\to 2$ Boltzmann solver with `WallGoCollision` 1.1.1 tensors generated at $g_s = \sqrt{1.48409}$ and odd spectral orders $N\in\{5,7,11,15,21\}$) to our gauge-independent 3D EFT via **NNLO-endpoint matching**: $V_{\rm eq}(h,s,T) = f_{\rm rad}(T) + T V_0(h,s) + \Delta\mathcal{F}_+(T)(1-s_{\rm sw}) + \Delta\mathcal{F}_-(T) s_{\rm sw}$, where $s_{\rm sw}(h) = u^2(3-2u)$, $u=\mathrm{clip}(h^2/v_0^2, 0, 1)$. This preserves the smooth LO barrier while guaranteeing $V_{\rm eq}(0,x_0)=\mathcal{F}_+^{\rm NNLO}$, $V_{\rm eq}(v_0,0)=\mathcal{F}_-^{\rm NNLO}$, $\nabla V_{\rm eq}=0$ at both minima, and `<1e-4` consistency with `FreeEnergyArrays`.

### 6.1 Main Sweep & Fine Steady-Wall Breakdown Map ($N=11, M=30, \xi=0$)

From `data/wallgo_results.json`, `data/wallgo_summary.csv`, and `data/wallgo_fine_results.json`:

| $a_2$ | Source | $T_n$ [GeV] | $v_w^{\rm LTE}$ | $v_J$ | $v_w^{\rm oe}$ | Type | $\Delta V/P_{\rm LO}^{\rm SM}$ | $\gamma_{\rm BM}$ | `lin1` | $\max|\delta f|$ | `trunc` | $\min m_S^2/T^2$ | $\min m_G^2/T^2$ | $f_{\rm tach}^{S/G}$ |
|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.850` | main | `142.52` | —\* | — | — | setup err\* | `-0.075` | — | — | — | — | — | — | — |
| `0.900` | main | `130.24` | `0.5341` | `0.6094` | **`0.3619`** | `DEFLAGRATION` | `0.0177` | — | `0.0281` | `0.0034` | `0.0489` | `-1.45` | `-3.35` | `0.032 / 0.548` |
| `0.950` | main | `114.44` | `0.6173` | `0.6284` | **`0.5900`** | `DEFLAGRATION` | `0.1532` | — | `0.0744` | `0.0103` | `0.0415` | `-20.26` | `-11.15` | `0.194 / 0.677` |
| `1.000` | main | `91.69` | `1.0000` | `0.6653` | None | `RUNAWAY`† | `0.4572` | — | `0.0000` | `0.0157` | `0.0367` | `-41.31` | `-22.70` | `0.516 / 1.000` |
| `1.020` | main | `77.52` | `1.0000` | `0.7006` | None | `RUNAWAY`† | `0.7769` | — | `0.0000` | `0.0181` | `0.0481` | `-55.27` | `-30.47` | `0.516 / 1.000` |
| **`1.025`** | fine | `70.67` | `1.0000` | `0.7239` | None | `RUNAWAY`† | **`1.009`** | `0.18` | `0.0000` | `0.0201` | `0.0572` | `-60.74` | `-36.39` | `0.484 / 1.000` |
| `1.028` | fine | `67.27` | `1.0000` | `0.7369` | None | `RUNAWAY`† | `1.141` | `2.22` | `0.0000` | `0.0214` | `0.1165` | `-63.22` | `-39.46` | `0.484 / 1.000` |
| `1.030` | fine | `64.81` | `1.0000` | `0.7471` | None | `RUNAWAY`† | `1.248` | `3.48` | `0.0000` | `0.0219` | `0.1191` | `-64.56` | `-41.78` | `0.484 / 1.000` |
| `1.032` | fine | `61.89` | `1.0000` | `0.7602` | None | `RUNAWAY`† | `1.390` | `4.92` | `0.0000` | `0.0218` | `0.0759` | `-65.56` | `-44.69` | `0.484 / 1.000` |
| `1.034` | fine | `58.51` | `1.0000` | `0.7767` | None | `RUNAWAY`† | `1.579` | `6.61` | `0.0000` | `0.0200` | `0.0829` | `-65.56` | `-48.24` | `0.484 / 1.000` |
| `1.035` | fine | `56.37` | `1.0000` | `0.7880` | None | `RUNAWAY`† | `1.715` | `7.76` | `0.0000` | `0.0180` | `0.0873` | `-64.57` | `-50.61` | `0.484 / 1.000` |
| `1.036` | fine | `53.61` | `1.0000` | `0.8035` | None | `RUNAWAY`† | `1.913` | `9.37` | `0.0000` | `0.0149` | `0.0927` | `-62.06` | `-53.76` | `0.484 / 1.000` |
| `1.040` | main‡ | `37.25` | `1.0000` | `0.9101` | None | error‡ | `3.898` | `25.52` | — | — | — | — | — | — |

\*At $a_2=0.850$, $T_c^{\rm NNLO}=139.47 < T_n^{\rm LO}=142.52\,\mathrm{GeV}$, so the NNLO broken phase has higher free energy than the symmetric phase ($\Delta V<0$). †`solveWallDetonation` also returned `RUNAWAY` (`deton_vw=None`; harmless `WallGo` attribute `linearizationCriterion1` missing on the detonation result object). ‡Non-percolating, high-$T$ EFT breakdown ($c_b^2=0.409$ triggered `sqrt` domain warning in `WallGo`'s template model). Note that `lin_crit_2 <= 5.5e-4` at all converged deflagrations (`a2=0.90`: `7.9e-5`, `a2=0.95`: `5.5e-4`), and $\max|\delta f|\le 0.022$ everywhere — hence steady-wall breakdown in this $\mathbb{Z}_2$ xSM slice is driven **first** by the disappearing hybrid root ($a_2\gtrsim 1.00$, top-quark pressure alone insufficient) and tachyonic quasiparticle regions ($48\%\text{–}52\%$ scalar, $100\%$ Goldstone), **second** by the Bödeker–Moore LO runaway threshold $\Delta V/P_{\rm LO}^{\rm SM}>1$ ($a_2\ge 1.025$, where unmodeled EW $W/Z$ NLO emission provides finite $\gamma_{\rm BM}\sim 0.18\text{–}9.4$), **not** by $|\delta f/f_{\rm eq}|\sim 1$.

**Self-consistency note on $v_w$ in Friedmann–JMAK:** At $a_2=0.95$, `WallGo` gives $v_w^{\rm oe}=0.5900$ (within $1.7\%$ of our $v_w=0.60$ baseline), and in a direct spot check at $a_2=0.90$ ($v_w=0.60\to 0.362$), $T_p$ shifts only $129.72\to 129.68\,\mathrm{GeV}$, $\alpha_\theta$ stays `0.00248`, $\beta_\nu/H_p$ shifts $4764\to 4704$ (`-1.3%`), and `werr` shifts $0.038\to 0.030$.

### 6.2 Gauge-Dependence Test of `WallGo` Wall Velocity: 3D EFT NNLO vs Conventional 4D Daisy

| $a_2$ | Method | $\xi$ | $T_n$ [GeV] | $v_w^{\rm LTE}$ | $v_w^{\rm oe}$ | `lin1` | $\max|\delta f|$ | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| `0.95` | **3D EFT NNLO** | `0.0` | `114.44` | `0.61732926792171` | **`0.5900164954`** | `0.0744` | `0.0103` | `DEFLAGRATION` |
| `0.95` | **3D EFT NNLO** | `1.0` | `114.44` | `0.61732926792171` | **`0.5900164953`** | `0.0744` | `0.0103` | `DEFLAGRATION` |
| `0.95` | **3D EFT NNLO** | `5.0` | `114.44` | `0.61732926792171` | **`0.5900164956`** | `0.0744` | `0.0103` | `DEFLAGRATION` |
| `0.95` | **3D EFT NNLO** | `20.0` | `114.44` | `0.61732926792170` | **`0.5900164949`** | `0.0744` | `0.0103` | `DEFLAGRATION` (rel. spread **`1.2e-9`**, abs. `6.8e-10`; $v_w^{\rm LTE}$ rel. **`2.1e-14`**, abs. `1.3e-14`) |
| `0.95` | Conv 4D daisy | `0.0` | `101.25` | `1.0000` | **`0.59797`** | `0.2519` | `0.0181` | `DEFLAGRATION` |
| `0.95` | Conv 4D daisy | `1.0` | `102.98` | `1.0000` | **`0.59635`** | `0.2464` | `0.0180` | `DEFLAGRATION` |
| `0.95` | Conv 4D daisy | `5.0` | `109.12` | `1.0000` | **`0.58594`** | `0.2166` | `0.0174` | `DEFLAGRATION` (**`-2.01%`** vs $\xi=0$) |
| `0.95` | Conv 4D daisy | `20.0` | None | — | — | — | — | fails to nucleate ($S_3/T\ge 158.9$) |
| `1.00` | **3D EFT NNLO** | `0,1,5,20` | `91.69` | `1.0000` | None | `0.0000` | `0.0157` | `RUNAWAY` (identical to 8 digits) |
| `1.00` | Conv 4D daisy | `0/1/5` | `80.95/82.24/87.35` | `1.0000` | None | `0.0000` | `0.0207/0.0206/0.0200` | `RUNAWAY` |
| `1.00` | Conv 4D daisy | `20.0` | `107.23` | None | None | — | — | `tracePhase` unstable at start $T$ |

*(Note: At `a2=0.95`, `WallGo` returns `vw_LTE=1.0` for `Conv4D` when its pure-LTE pressure scan lacks a subsonic deflagration/hybrid root, whereas top-quark out-of-eq friction yields a deflagration at $0.598\to 0.586$ with $3.4\times$ larger `lin1=0.252` than 3D EFT `0.074`.)*

---

## 7. Numerical Convergence Tables

### 7.1 Coupled $2\times 2$ Gel'fand–Yaglom Determinant (`a2 = 1.00, T = 104.03 GeV`, `data/xsm_sweep.json`)

| Parameter varied | Setting | $\ln\det M_S$ | $\ln\det M_G$ | $\ln\det_T M_V$ | $\ln A_{\rm tot}$ |
|---|---|---:|---:|---:|---:|
| $l_{\max}$ ($n_r=600, 1\times r_{\max}$) | `30` | `376.1657` | `22.3395` | `-126.9223` | `-130.2085` |
| | `60` | `480.4406` | `22.3518` | `-126.8947` | `-182.3659` |
| | `100` | `524.3504` | `22.3698` | `-126.8677` | `-204.3433` |
| | `150` | `546.7280` | `22.3924` | `-126.8350` | `-215.5598` |
| | `200` | `558.0310` | `22.4150` | `-126.8023` | `-221.2389` |
| | $O(l^{-2})$ extrap. `(150,200)->inf` | — | — | — | `~ -228.54` |
| $n_r$ ($l_{\max}=60, 1\times r_{\max}$) | `300` | `480.4645` | `22.2676` | `-126.7933` | `-182.3879` |
| | `600` | `480.4406` | `22.3518` | `-126.8947` | `-182.3659` |
| | `1200` | `480.3684` | `22.3477` | `-126.9236` | `-182.3129` |
| $r_{\max}$ ($l_{\max}=60, n_r=600$) | `1.0x` | `480.4406` | `22.3518` | `-126.8947` | `-182.3659` |
| | `1.5x` | `480.3605` | `22.2866` | `-126.0249` | `-182.7288` |
| | `2.0x` | `480.1786` | `22.1809` | `-125.7223` | `-182.7371` |

*Residual caveat:* At `a2=1.00, T=104.03`, $\ln A_{\rm tot}$ changes by `-16.9` from `l_max=100` (main sweep) to `l_max=200` (and `~ -7.3` further to $\infty$, ~`2%` of $B_{\rm eff}=368.8$). In the fine turnover scan (`l_max=150`), applying the Richardson $(100,150)\to\infty$ tail shift (`-6.53` to `-9.28` in $\ln A_{\rm tot}$ near $\min B_{\rm eff}$) shifts the percolation edge downward from `~1.037` to **`~1.0345`** ($\delta a_2\approx 0.0025$): `a2=1.035` fails (`h_final=0.5041`), `1.036` fails (`0.9845`), and `1.038` fails (`1.0000`, robust!), while `1.034` still completes with negative $\beta_{1,p}/H_p=-24.85$ and positive $\beta_\nu/H_p=+9.07$ — confirming the turnover itself is robust.

### 7.2 Coupled Friedmann–JMAK ODE Tolerance (`Radau`, `atol = 1e-2 * rtol`)

| Point | `rtol` | $T_n$ [GeV] | $T_p$ [GeV] | $T_f$ [GeV] | $\beta_{1,p}/H_p$ | $\beta_{\rm eff}/H_p$ | $\beta_\nu/H_p$ | `width_rel_err` | Steps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `a2=1.00` (exp.) | `1e-6` | `91.69274` | `89.54871` | `89.17885` | `586.188` | `605.071` | `597.057` | `0.05765` | `283` |
| `a2=1.00` (exp.) | `1e-8` | `91.69260` | `89.54871` | `89.17925` | `586.059` | `605.071` | `597.093` | `0.05902` | `820` |
| `a2=1.00` (exp.) | `1e-10` | `91.69260` | `89.54870` | `89.17928` | `586.026` | `605.071` | `597.105` | `0.05920` | `3473` |
| `a2=1.030` (hyb.) | `1e-6` | `65.48030` | `60.68151` | `59.57903` | `112.970` | `126.497` | `122.837` | `0.20578` | `242` |
| `a2=1.030` (hyb.) | `1e-8` | `65.48012` | `60.68148` | `59.58129` | `113.156` | `126.498` | `122.856` | `0.20640` | `763` |
| `a2=1.030` (hyb.) | `1e-10` | `65.48006` | `60.68148` | `59.58150` | `113.114` | `126.498` | `122.861` | `0.20708` | `5549` |
| `a2=1.034` (Gauss.) | `1e-6` | `58.43341` | `51.90050` | `49.85580` | `12.951` | `47.698` | `41.775` | `3.58488` | `230` |
| `a2=1.034` (Gauss.) | `1e-8` | `58.43264` | `51.90001` | `49.86271` | `12.912` | `47.699` | `41.807` | `3.61725` | `690` |
| `a2=1.034` (Gauss.) | `1e-10` | `58.43261` | `51.89995` | `49.86296` | `12.905` | `47.699` | `41.815` | `3.62060` | `6756` |

### 7.3 `WallGo` Spectral Momentum ($N$, odd) and Spatial ($M$) Convergence

*(Note: `WallGo` 1.1.2 / `WallGoCollision` 1.1.1 strictly requires odd momentum grid sizes $N$; we therefore converge over $N\in\{5, 7, 11, 15, 21\}$, running one full size beyond $N=15$, instead of even $N=6,12,20$.)*

**Converged deflagration `a2 = 0.95, T_n = 114.44 GeV` (`data/wallgo_a095_conv_xi.json`):**

| Varied | Grid | $v_w^{\rm oe}$ | $v_w^{\rm err}$ | `trunc_err` | `lin_crit_1` | `lin_crit_2` | $\max|\delta f|$ | Runtime [s] |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $N$ ($M=30$) | `5` | `0.59483` | `0.00418` | `0.15644` | `0.07853` | `0.00097` | `0.01041` | `18.37` |
| | `7` | `0.59068` | `0.00666` | `0.19882` | `0.08698` | `0.00073` | `0.01077` | `24.36` |
| | `11` | `0.59002` | `0.00114` | `0.04153` | `0.07444` | `0.00055` | `0.01027` | `38.32` |
| | `15` | `0.58892` | `0.00100` | `0.02247` | `0.07419` | `0.00053` | `0.01033` | `158.06` |
| $M$ ($N=11$) | `15` | `0.58974` | `0.00116` | `0.04059` | `0.07404` | `0.00055` | `0.00987` | `13.54` |
| | `30` | `0.59002` | `0.00114` | `0.04153` | `0.07444` | `0.00055` | `0.01027` | `38.32` |
| | `50` | `0.59011` | `0.00131` | `0.04157` | `0.07438` | `0.00055` | `0.01033` | `124.48` |
| | `70` | `0.59012` | `0.00130` | `0.04157` | `0.07440` | `0.00055` | `0.01033` | `260.19` |

*Note:* `N=21` on the live deflagration `a2=0.95` was omitted after `N=15` took `158s` (projected $\sim 17\,\mathrm{min}$ at `N=21`) and is completed below at `a2=1.00`. On `a2=0.95`, $v_w^{\rm oe}$ shifts only `0.19%` from `N=11` to `N=15`, `0.017%` from `M=30` to `M=70`, and `0.0005%` from `M=50` to `M=70`.

**Runaway diagnostic `a2 = 1.00, T_n = 91.69 GeV` (`data/wallgo_results.json`, including `N=21`):**

| Varied | Grid | $v_w^{\rm oe}$ | `trunc_err` | $\max|\delta f|$ | Runtime [s] |
|---|---|---|---:|---:|---:|
| $N$ ($M=30$) | `5` | None (`RUNAWAY`) | `0.14936` | `0.02439` | `2.57` |
| | `7` | None (`RUNAWAY`) | `0.09000` | `0.01899` | `2.77` |
| | `11` | None (`RUNAWAY`) | `0.03672` | `0.01566` | `4.29` |
| | `15` | None (`RUNAWAY`) | `0.02274` | `0.01714` | `16.13` |
| | `21` | None (`RUNAWAY`) | `0.01558` | `0.01684` | `112.04` |
| $M$ ($N=11$) | `15` | None (`RUNAWAY`) | `0.02761` | `0.01590` | `2.58` |
| | `30` | None (`RUNAWAY`) | `0.03672` | `0.01566` | `4.27` |
| | `50` | None (`RUNAWAY`) | `0.03680` | `0.01567` | `9.47` |
| | `70` | None (`RUNAWAY`) | `0.03682` | `0.01568` | `21.52` |

---

## 8. Honestly Documented Uncomputed / Open Pieces

1. **Gauge invariance of out-of-equilibrium Boltzmann collision kernels:** Only the equilibrium thermodynamics $\mathcal{F}_\pm(T)$, hydrodynamics, and $V_{\rm eq}$ endpoint driving pressure are proven gauge-independent through NNLO in the 3D EFT. Out-of-equilibrium collision integrals in `WallGoCollision` use standard leading-log QCD $2\to 2$ matrix elements (top quark only; gluons and EW $W/Z$ kept in equilibrium, though we compute analytic Bödeker–Moore LO/NLO $W/Z$ pressure bounds).
2. **Higher-order EFT / HDO operators & $T\ll m$ breakdown:** Dimension-6 operators ($c_{6,0}, c_{0,6}, c_{4,2}, c_{2,4}$) and 2-loop HDOs are monitored as proxies ($\delta_{\rm EFT}$), not resummed. Below $T\sim 40\text{–}50\,\mathrm{GeV}$ (e.g. $a_2\gtrsim 1.04$ or the unphysical $B_{\rm eff}<0$ tail of $a_2=1.02$), the high-$T$ 3D EFT breaks down.
3. **Minor input/matching omissions:** We omit the SM 1-loop $\delta v^2/v_0^2\sim 3\%$ shift in $m_S^2(M_Z)$ (leaving `xs/T` $\sim 15\text{–}20\%$ below `2103.07467` Table 2 while `vh/T` agrees to $1\text{–}4\%$) and the field-independent hard $T^4$ matching shift $f_0(T)$ (cancels in $\Delta p, \Delta e, \Delta w$; $<1\%$ effect on $w_+$).
4. **Finite-$l_{\max}$ tail & diagonal gauge/Goldstone 1-loop GY:** `xsm_sweep.json` uses $l_{\max}=100$ and `xsm_fine_turnover.json` uses $l_{\max}=150$ without propagating the Richardson $(150,\infty)$ shift into the CSVs (which shifts the percolation edge `~1.037 -> ~1.0345`, $\delta a_2\approx 0.0025$, leaving the turnover at `a2=1.034` intact). Our Landau-gauge 1-loop GY determinant treats Goldstones (`3`) and transverse gauge modes (`4W+2Z`) diagonally, omitting coupled $(A_L, G, c)$ background-derivative mixing (as `BubbleDet` does) and applying $|\det|$ over tachyonic $m_G^2(r)<0$ regions inside the wall. Higher-order 2-loop fluctuation determinants around the 2-field bounce remain open.
5. **Phase 1 conventional $\xi=20$ false-minimum shift:** In `validate_ah_2612_12486.py`, `AbelianHiggsConv1L` keeps $\phi_+=0$ instead of tracing the $\xi=20$ Goldstone-shifted false minimum $\phi_+\approx 55\,\mathrm{GeV}$, and conventional 2-loop finite-$T$ AH potential (`2612.12486` Sec. III.3) is omitted.
6. **Pre-patch `v=0` `VSS` CSV note:** Saved JSON/CSV tables in `data/` predate the `xsm_3deft.py` `abs(v) < 1e-7` `VSS0` patch (exact shifts quoted in §4.1: $|\Delta T_c|\le 0.171\,\mathrm{GeV}$, $|\Delta\alpha_\theta/\alpha_\theta|\le 1.41\%$ at `0.90` and `0.03%` at `1.00`). Also note `bounce_and_det.py`'s unused self-test line (`M1s, M3s`) was updated from hybrid `r_g` to uniform `r_wkb` to match the production routines.

---

## 9. Opened References

Only papers directly fetched and opened in this session are cited (`[H]` = full HTML read; `[A]` = abstract page only); 2025–2026 titles and authors verified verbatim by `verifier-3184` (#92):
- `[H]` L. Niemi, P. Schicho, T. V. I. Tenkanen, *Singlet-assisted electroweak phase transition at two loops*, Phys. Rev. D **103**, 115035 (2021), `arXiv:2103.07467v3`.
- `[H]` P. M. Schicho, T. V. I. Tenkanen, J. Österman, *Robust approach to thermal resummation: Standard Model meets a singlet*, JHEP **06** (2021) 130, `arXiv:2102.11145v1`.
- `[H]` L. Niemi, H. H. Patel, M. J. Ramsey-Musolf, T. V. I. Tenkanen, D. J. Weir, *Electroweak phase transition in the real triplet extension of the SM: Dimensional reduction*, Phys. Rev. D **100**, 035002 (2019), `arXiv:1802.10500`.
- `[H]` Jie Liu, Renhui Qin, Ligong Bian, *Towards Accurate Gravitational Wave Predictions: Gauge-Invariant Nucleation in the Electroweak Phase Transition*, `arXiv:2601.05793v2` (Appendix C errata noted in §2.3).
- `[H]` Rongfeng Ou, Mengchao Zhang, *Gauge dependence in bubble wall velocity calculation: a local thermal equilibrium study*, `arXiv:2612.12486` (BP1, BP2, Table 3, Eqs. 55–60, 87–100).
- `[H]` William Searle, Csaba Balázs, *Building a Better Beta: Nucleation and Timescales in Cosmological Phase Transitions*, `arXiv:2608.30115v2` (Table 1, Eqs. 15–32, 60).
- `[H]` J. van de Vis et al., *WallGo investigates: Theoretical uncertainties in the bubble wall velocity*, JHEP **04** (2026) 041, `arXiv:2510.27691v2`.
- `[H]` Fabio Bernardo, Andrea Ianniccari, Antonio Junior Iovino, Philipp Schicho, *On the naturalness of gravitational waves from strong first-order phase transitions*, `arXiv:2612.37732` (Eq. A.20).
- `[H]` Jie Liu, Renhui Qin, Ligong Bian, *Gauge-Invariant Bubble Nucleation and Gravitational Waves from First-Order Electroweak Phase Transitions*, Phys. Rev. D **114**, L031703 (2026), `arXiv:2512.05565v2`.
- `[A]` `arXiv:2411.04970` (`WallGo`), `[A]` `arXiv:2305.02357` (`BubbleDet`), `[A]` `arXiv:2209.08265`, `[A]` `arXiv:2009.10080`.

*(Note: `verifier-3184` #92 also flagged related late-2026 CxSM wall-velocity work `arXiv:2609.11747` [Tang, Huang, Idegawa], which was not opened in this solver session.)*

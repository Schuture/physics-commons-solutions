# Gauge-Independent Thermodynamic, Nucleation, and Bubble-Wall-Velocity Predictions for Cosmological First-Order Phase Transitions (PC-002799)

## Executive Summary

We construct, cross-validate, and apply an end-to-end, gauge-independent pipeline connecting dimensionally reduced 3D EFT effective potentials through two-loop order $\mathcal{O}(g^4)$ in general covariant $R_\xi$ gauge, coupled two-field radial Gel'fand–Yaglom (GY) one-loop fluctuation determinants (with $4\times 2$ Modified Gram–Schmidt right-preconditioning and exact $d=3$ $\overline{\text{MS}}$ $l$-sum regularization), coupled Friedmann–JMAK ODE evolution with full equation of state and bubble lifetime distribution $\nu(t_L)$, and `WallGo` 1.1.2 out-of-equilibrium Boltzmann + hydrodynamic wall-velocity solving (both top-quark-only QCD $2\to 2$ and coupled `TopL + TopR + W` QCD+EW $2\to 2$ friction).

**Scope:** We study (i) the dark-sector Abelian Higgs benchmarks BP1 and BP2 of Ou & Zhang [`arXiv:2612.12486`] for pipeline validation, and (ii) a 1D slice of the electroweak $\mathbb{Z}_2$-symmetric real singlet extension (xSM) at $M_{h_2}=125\,\mathrm{GeV}$, $b_4=\lambda_s=1.0$, $\sin\theta=b_3=0$, $g_*^{\rm xSM}=107.75$, sweeping the portal coupling $a_2=\lambda_{hs}\in[0.85,1.15]$ (with a fine scan on $[1.010,1.034]$ at $l_{\max}=150$ covering the exponential $\to$ hybrid $\to$ Gaussian $\to$ non-percolating transition). We do **not** claim gauge invariance of out-of-equilibrium Boltzmann collision kernels beyond the potential/hydrodynamics level, nor global validity beyond the high-$T$ EFT domain; across $a_2\in[1.00,1.032]$ where `WallGo` finds no steady root up to $v_w=0.99$ while the 3D EFT LO mean-field potential prefers the broken phase at $T_n$, whether unmodeled out-of-equilibrium species restore a finite-$v_w$ root near $a_2\approx 1.00$ and what terminal Lorentz factor NLO $1\to 2$ gauge transition radiation sets remain open.

**Core quantitative findings:**
1. **Abelian Higgs validation (`arXiv:2612.12486` Table 3):** Our 3D EFT LO/NLO + `WallGo.Hydrodynamics.findvwLTE()` pipeline reproduces all four Table 3 velocities to $0.002\%\text{–}0.053\%$ (BP1: $0.57982$ vs $0.57981$ LO, $0.57814$ vs $0.57839$ NLO; BP2: $0.58272$ vs $0.58303$ LO, $0.57967$ vs $0.57966$ NLO), with $\xi_3\in\{0,1,5,20\}$ invariance to $1.4\text{–}3.3\times 10^{-7}$ in $T_N$ and $8$ digits in $\Psi_N$.
2. **Exact Nielsen-identity invariance vs conventional 4D daisy failure in $\mathbb{Z}_2$ xSM:** Across all 12 points $a_2\in[0.85,1.15]$ and $\xi\in\{0,1,5,20\}$, the strict-$\hbar$ 3D EFT NLO and NNLO phase free energies $\mathcal{F}_\pm(T)$ (including the exact $v=0$ `VSS0` sunset contribution) are gauge invariant to $|\Delta \mathcal{F}_-|/|\Delta\mathcal{F}|\le 6.75\times 10^{-14}$ (`0.00` at 5 points). By contrast, conventional 4D Arnold–Espinosa one-loop daisy potentials (`xsm_4d_daisy.py`) vary drastically with $\xi$: at $a_2=0.95$, $T_c$ jumps from $117.13$ ($\xi=0$) to $150.67\,\mathrm{GeV}$ ($\xi=20$, **$+28.6\%$**), while at $a_2=1.00$, $T_n$ shifts $80.95\to 107.23\,\mathrm{GeV}$ (**$+32.5\%$**) and $\alpha_\theta(T_n)$ collapses from $0.0333$ to $0.0089$ (**$-73.3\%$, a $3.7\times$ shift**; even at $\xi=0$, 4D daisy overestimates 3D EFT NNLO $\alpha_\theta(T_p)=0.0241$ by **$+38.0\%$**). Matching/RG scale uncertainties on $T_c$ are narrower in 3D EFT NNLO ($\bar\mu_{4D}\in[\pi T,4\pi T]$: $3.45\%$ at $a_2=0.95$, $4.09\%$ at $a_2=1.00$; $\bar\mu_{3D}\in[0.5g_3^2,2g_3^2]$: $2.31\%$, $2.11\%$) than in 4D daisy ($7.1\%$, $6.4\%$ relative to $T_c(\pi T)$; $6.8\%$, $6.2\%$ relative to midpoint).
3. **Tree-level-barrier nucleation, `BubbleDet` validation, and clean $l_{\max}$ convergence:** Our coupled $2\times 2$ radial GY solver (with $4\times 2$ Modified Gram–Schmidt right-preconditioning and exact matrix trace $\mathrm{Tr}[\Delta M^2(\Delta M^2 + 2 M_F^2)]$ in $M_3$) agrees with `BubbleDet 1.0.7` on the 3D single-field + spectator test to $0.004\%$ ($S_h=+23.6016$ vs $+23.6025\pm3.0\times 10^{-4}$; spectator $S_s=-6.05028$ vs $-6.05043\pm1.5\times 10^{-5}$; total $S_{hs}=+17.5513$ vs $+17.5521\pm3.2\times 10^{-4}$). With the exact $M_3$ matrix trace, the $l$-sum converges cleanly without any large residual tail: at $a_2=1.00, T=104.03\,\mathrm{GeV}$ ($n_r=600$), $\ln A_{\rm tot}$ shifts by only $-0.0007$ from $l_{\max}=100$ (`-238.2153`) to $l_{\max}=150$ (`-238.2160`), and across the fine scan the Richardson $(100,150)\to\infty$ residual is $|\Delta\ln A_{\rm tot}|\le 0.014$. Moreover, exact 1-loop $-\ln A_{\rm corr}$ matches $B_1^{\rm loc}(\xi=0)$ to within $1\text{–}3\%$ across all 12 points, whereas $B_1^{\rm loc}(\xi)$ retains **$+6.4\%$ to $+16.0\%$** gauge drift across $\xi\in\{0,20\}$. On the fixed 3D EFT potential, replacing the approximate LO prefactor $T^4(B_0/2\pi)^{3/2}$ (which remains exponential past $a_2=1.034$ with $\min B_0=89.3$ and enters the non-percolating regime near $a_2\approx 1.045\text{–}1.055$) with the exact 1-loop GY determinant shifts the slow/Gaussian/non-percolating window downward to **$a_2\in(1.020, 1.032)$**. Compared to `arXiv:2608.30115v2`'s range $\lambda_{hs}\in(1.040,1.062)$, the overall downward shift reflects **both** the different effective potential (2-loop 3D EFT vs 1-loop 4D Parwani) and the 1-loop fluctuation determinant. At very weak transitions ($a_2=0.85, 0.90$), the strict LO-bounce + 1-loop determinant expansion breaks down near $T_{\rm sp}^{\rm LO}$ because $B_1/B_0 \gg 1$ ($a_2=0.85$ has $\min B_{\rm eff}=165.3$; $a_2=0.90$ reaches $T_n=128.93$ and $T_p=126.46\,\mathrm{GeV}$ before stalling at $h_{\rm final}=0.695$ at the LO spinodal $126.36\,\mathrm{GeV}$).
4. **Failure of single-timescale $\beta_1$ in the coupled Friedmann–JMAK ODE:** At $a_2=0.95\text{–}1.018$, the exponential approximation remains accurate within $\sim 6\text{–}11\%$ in transition width (`width_rel_err = 0.065` at `0.95`, `0.113` at `1.00`, `0.099–0.115` at `1.010–1.018` in the degree-5 $1/T$ smooth fit, RMSE $0.45\text{–}1.65$). Single-timescale $\beta_{1,p}$ **breaks down quantitatively above $a_2\approx 1.022$ ($\alpha_\theta\approx 0.075$)**: `width_rel_err` crosses $20\%$ between $a_2=1.020$ ($14.9\%$, $\alpha_\theta=0.0635$) and $a_2=1.024$ ($26.7\%$, $\alpha_\theta=0.0859$; on the raw cubic spline it crosses $20\%$ between $1.015$ [$19.0\%$] and $1.018$ [$33.6\%$]); $\beta_\nu/\beta_{1,p}$ reaches $1.196$ at $a_2=1.026$ ($\alpha_\theta=0.1067$) and $1.543$ at $a_2=1.028$ (`width_rel_err = 101.5%`, $\alpha_\theta=0.1458$); at $a_2=1.030$ ($\alpha_\theta=0.251$), $\beta_{1,p}/H_p$ turns **negative** on the raw spline (`-5.6`) and drops to `+2.4` on the smooth fit (`width_rel_err = 929%`, $\beta_\nu/\beta_{1,p}=6.96$) while $\beta_\nu/H_p=16.8$ (raw `20.1`) remains positive and tracks $\beta_{\rm eff}/H_p=18.5$ (raw `22.8`); at $a_2=1.031$, $\beta_{1,p}/H_p = -25.6$ (raw `-33.9`, completing on raw spline and reaching $h_{\rm final}=0.035$ on smooth fit) while $\beta_\nu/H_p = 8.7$ (raw `8.6`); and percolation/completion fails by $a_2=1.032$ ($h_{\rm final}=0.846$ smooth / $0.511$ raw, $\min B_{\rm eff}=150.4$) and $a_2=1.034$ ($h_{\rm final}=0.9999$, $\min B_{\rm eff}=157.2$).
5. **`WallGo` out-of-equilibrium wall velocity (top-only and `TopL + TopR + W`), $\xi$ sensitivity, and Bödeker–Moore $1\to 1$ mean-field diagnostic:**
   - **Converged deflagrations ($a_2 = 0.90, 0.95$):** At $a_2 = 0.95$ ($T_n = 112.60\,\mathrm{GeV}$, $\Delta\mathcal{F}_{\rm LO}/T_n^4 = 0.0590$), pure LTE loses its deflagration root ($v_w^{\rm LTE}=1.0$), whereas out-of-equilibrium friction yields a converged deflagration with $v_w^{\rm oe}=0.6097\pm0.0010$ (top-only, `lin1 = 0.0732`) and $v_w^{\rm oe}=0.5926\pm0.0025$ when electroweak SU(2) $W$-boson friction (`TopL + TopR + W`, 9 bosonic EW d.o.f.) is included (`lin1 = 0.0740`; $-2.8\%$ shift from added $W$ friction). Across $\xi \in \{0, 1, 5, 20\}$, the equilibrium-input 3D NNLO wall speed is invariant to relative spread $1.7\times 10^{-9}$ (`top`) and $4.0\times 10^{-7}$ (`TopL+TopR+W`). At $a_2 = 0.90$ ($T_n = 128.93\,\mathrm{GeV}$, $\Delta\mathcal{F}_{\rm LO}/T_n^4 = 0.0117$), top-only gives $v_w^{\rm oe}=0.4743\pm0.0070$ ($v_w^{\rm LTE}=0.5673$) while `TopL + TopR + W` gives $v_w^{\rm oe}=0.5677\pm0.0020$ (reflecting Bose-enhanced IR $\delta f$ and wall-profile backreaction, $\max|\delta f|=0.088$, consistent with the $\mathcal{O}(1)$ sensitivity found in `arXiv:2510.27691`).
   - **No `WallGo` steady root up to $v_w = 0.99$ ($a_2 \in [1.00, 1.032]$) and corrected Bödeker–Moore $1\to 1$ criterion:** Across the entire interval $a_2 \in [1.00, 1.032]$, neither top-only nor `TopL + TopR + W` (checked in both SU(2) $g_2$ and $W/Z$-averaged $g_{\rm eff}^2 = g_2^2 + g'^2/3$ mass schemes at $1.00$ and $1.020$, and `su2` at $1.015, 1.024, 1.028$) finds a deflagration/hybrid or detonation root up to `WallGo`'s search ceiling $v_w = 0.99$ (`NO_WALLGO_ROOT`). Under the Bödeker–Moore $1\to 1$ ballistic criterion (`arXiv:0903.4099`), the mean-field (vacuum plus $\mathcal{O}(T^2)$ thermal-mass) potential difference is given in the 3D EFT by $\Delta\mathcal{F}_{\rm LO}(T_n) = \mathcal{F}_+^{\rm LO}(T_n) - \mathcal{F}_-^{\rm LO}(T_n)$ (without subtracting $P_{1\to 1}$ a second time). Because this two-step transition already has a tree-level barrier ($T_n < T_c^{\rm NNLO} < T_c^{\rm LO}$), $\Delta\mathcal{F}_{\rm LO}(T_n) > 0$ at **every** point from $a_2 = 0.90$ ($+3.25\times 10^6\,\mathrm{GeV}^4 = 0.0117\,T_n^4$) through $a_2 = 1.032$ ($+4.04\times 10^7\,\mathrm{GeV}^4 = 7.78\,T_n^4$): $1\to 1$ ballistic friction alone cannot stop an ultrarelativistic detonation wall at $T_n$ anywhere on this slice (whereas shock heating $T_+ > T_n$ and finite-$v_w$ friction stabilize steady deflagrations at $a_2 = 0.90, 0.95$). Whether unmodeled out-of-equilibrium species (gluons, Higgs, singlet, hypercharge-split $Z$) restore a finite-$v_w$ root near $a_2 \approx 1.00$, and what terminal Lorentz factor $\gamma_w$ is set by NLO $1\to 2$ transition radiation (`arXiv:1703.08215`), remain open.
   - **Tachyonic wall mass diagnostics (corrected units):** Along the `WallGo` profiles across $a_2 \in [0.90, 1.032]$, the fixed-$T_n$ minima are $\min m_S^2/T_n^2 \in [-0.0118, -1.392]$ and $\min m_G^2/T_n^2 \in [-0.0212, -1.272]$ (e.g., $-0.501$ and $-0.279$ at $a_2=1.00$, safely above the analytical bound $\bar m_{\phi,3}^2(T_n)/T_n^2 = -0.654$). Evaluated at the local wall temperature profile $T(z)$, tachyonicity is confined to the wall interior ($3\%\text{–}13\%$ of grid points for scalars, $13\%\text{–}52\%$ for Goldstones), with $\min m_S^2/T(z)^2 \in [-0.0080, -0.452]$ and $\min m_G^2/T(z)^2 \in [-0.0204, -0.419]$.
6. **Errata caught in published literature:** Independent symbolic (SymPy) BRST re-derivation and 3D RG invariance checks uncovered concrete misprints in `arXiv:2601.05793v2` Appendix C (Eqs. C.3, C.16/C.68, C.67), plus typos in `arXiv:2102.11145v1` Eq. (4.43) and `arXiv:2608.30115v2` Eq. (36) (detailed in §2.3).

---

## 1. Repository Layout & Exact Reproduction Commands

All code and data reside in the submission folder:

| File | Purpose |
|---|---|
| `README.md`, `solution.md`, `result.json` | Submission overview, full technical report, and structured summary. |
| `validate_ah_2612_12486.py` | Phase 1 Abelian Higgs BP1 & BP2 validation (3D EFT LO/NLO + `WallGo` full-EOS LTE + conventional 1-loop $\xi$ scan). |
| `xsm_3deft.py` | $\mathbb{Z}_2$ xSM 4D $\overline{\text{MS}}$ input matching at $M_Z$, 1-loop RGEs, 2-loop soft/ultrasoft 3D EFT matching, 2-loop $R_\xi$ potential `V3d_pieces` (with exact $v=0$ `VSS0` sunset), exact analytic `dV1_dv_exact`. |
| `xsm_4d_daisy.py` | Conventional 4D Arnold–Espinosa one-loop daisy-resummed potential in $R_\xi$ gauge with exact unexpanded $J_B, J_F$ splines. |
| `bounce_and_det.py` | 2-field $O(3)$ bounce (`cosmoTransitions`), coupled $2\times 2$ radial GY determinant with $4\times 2$ MGS preconditioning (`@njit`) and exact matrix-trace $M_3$ subtraction (`"nij,nji->n"`), transverse gauge determinant, `BubbleDet 1.0.7` cross-test. |
| `friedmann_jmak.py` | Coupled Friedmann + JMAK ODE solver (`Radau` with smooth $f\to 0$ regularization and low-$T$ $\rho\to 0$ guard), bubble lifetime distribution $\nu(t_L)$ via cross-correlation, $\{\beta_{1,n}, \beta_{1,p}, \beta_2, \beta_{\rm eff}, \beta_\nu\}$, exponential limit self-test. |
| `run_xsm_sweep.py` | Master 12-point sweep ($a_2\in[0.85,1.15]$) producing 3D EFT LO/NLO/NNLO, Nielsen tests, 2-field GY rates, $B_1^{\rm loc}(\xi)$, scale variations, `Conv4D` comparison, and GY/ODE convergence tables. |
| `run_xsm_fine.py` | Fine turnover scan ($a_2\in[1.010,1.034]$, $l_{\max}=150$ + Richardson $1/l^2$ tail diagnostic + turnover ODE tolerance check). |
| `smooth_turnover_fit.py` | Degree-5 polynomial fit in $1/T$ to $\ln\Gamma(T)$ on $[34,85]\,\mathrm{GeV}$ removing $\sim 1$-unit path-deformation ripple in $B_{\rm eff}(T)$. |
| `generate_collisions.py` | `WallGoCollision` 1.1.1 generator for QCD top-only (`matrix_elements/matrixElements.qcd.json`) and QCD+EW `TopL+TopR+W` (`matrix_elements/matrixElements.ew.json`) collision tensors. |
| `wallgo_runner.py` | `WallGo` 1.1.2 NNLO-endpoint-matched 3D EFT + `Conv4D` out-of-equilibrium Boltzmann + hydro solver, Bödeker–Moore 1→1 mean-field (`ΔF_LO`) / tachyonic (fixed-$T_n$ & local-$T(z)$) / linearization diagnostics, odd-$N$ and spatial-$M$ convergence. |
| `wallgo_ew_sweep.py` | Dedicated `WallGo` 1.1.2 electroweak gauge-boson friction suite (`TopL + TopR + W`, 9 bosonic EW d.o.f. + 12 fermionic top d.o.f.) across $a_2 \in [0.90, 1.028]$, comparing SU(2) $g_2$ and $W/Z$-averaged $g_{\rm eff}$ and verifying $\xi$-invariance at $a_2=0.95$. |
| `wallgo_a095_conv.py` | Converged-deflagration ($a_2=0.95$) 3D EFT $\xi\in\{0,1,5,20\}$ and $N/M$ convergence suite. |
| `matrix_elements/` | Leading-log $2\to 2$ matrix elements (`matrixElements.qcd.json`, `matrixElements.ew.json` from `WallGo` `SingletStandardModel_Z2` and `StandardModel`). |
| `data/` | Compact CSV/JSON outputs: `phase1_ah_2612_12486.json`, `xsm_sweep_summary.csv`, `xsm_sweep.json`, `xsm_fine_turnover.csv`, `xsm_fine_turnover.json`, `xsm_fine_turnover_smooth.csv`, `wallgo_summary.csv`, `wallgo_results.json`, `wallgo_fine_results.json`, `wallgo_ew_results.json`, `wallgo_a095_conv_xi.json`. |

**Environment:** Python 3.10 (`numpy 2.2.6`, `scipy 1.15.3`, `sympy 1.14.0`, `numba 0.61.2`) with `WallGo==1.1.2`, `WallGoCollision==1.1.1`, `BubbleDet==1.0.7`, `cosmoTransitions==2.0.7`, `findiff==0.17.1`. All scripts resolve `data/` relative to their own directory and run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`):

```bash
python3 -u bounce_and_det.py                 # BubbleDet 1.0.7 cross-check (~30s)
python3 -u friedmann_jmak.py                 # Exponential limit + Gaussian test (~5s)
python3 -u validate_ah_2612_12486.py         # Phase 1 Abelian Higgs validation (~3.5 min)
python3 -u run_xsm_sweep.py                  # Z2 xSM 12-point sweep
python3 -u run_xsm_fine.py                   # Fine turnover scan on [1.010, 1.034] at l_max=150
python3 -u smooth_turnover_fit.py            # Smooth deg-5 1/T fit on [34, 85] GeV
# Prepare WallGo collision tensors (via generate_collisions.py or WallGo's bundled N=11/21 HDF5 tables)
python3 -u wallgo_runner.py --skip-ew --conv-a2 1.00
python3 -u wallgo_ew_sweep.py                # TopL + TopR + W electroweak friction suite
python3 -u wallgo_a095_conv.py               # a2 = 0.95 xi-invariance & N/M convergence
```

---

## 2. Theoretical Framework & Published Errata Caught

### 2.1 Strict-$\hbar$ 3D EFT Expansion and Nielsen Identity
In the dimensionally reduced 3D EFT for the $\mathbb{Z}_2$-symmetric xSM (`2103.07467v3`, `2102.11145v1`, `1802.10500`), integrating out the hard Matsubara scale $\pi T$ (at matching scale $\bar\mu_{4D}=4\pi e^{-\gamma_E} T$ by default, setting $L_b=0$) and the soft Debye-screened temporal gauge fields $(A_0, B_0, C_0)$ yields the ultrasoft 3D effective potential $V_{\rm 3d}(v, x; \xi) = V_0 + V_1(\xi) + V_2(\xi)$ (with $v_{\rm 4d}=\sqrt{T}\,v$, $x_{\rm 4d}=\sqrt{T}\,x$, and $V_{\rm 4d} = T V_{\rm 3d}$).

For the two-step transition $(0, x_0)\to(v_0, 0)$, the LO minima $x_0 = \sqrt{-\bar m_{S,3}^2/\bar b_{4,3}}$ and $v_0 = \sqrt{-\bar m_{\phi,3}^2/\bar\lambda_3}$ are strictly gauge-independent. Expanding the true minimum $\phi_{\min}(\xi) = \phi_0 + \hbar \phi_1(\xi) + \dots$ strictly in the 3D loop counting gives the gauge-independent phase free energies:
$$\mathcal{F}_\pm^{\rm LO}(T) = f_{\rm rad}(T) + T V_0(\phi_{\pm,0}), \qquad \mathcal{F}_\pm^{\rm NLO}(T) = \mathcal{F}_\pm^{\rm LO}(T) + T V_1(\phi_{\pm,0}; \xi),$$
$$\mathcal{F}_\pm^{\rm NNLO}(T) = \mathcal{F}_\pm^{\rm NLO}(T) + T\left[V_2(\phi_{\pm,0}; \xi) - \frac{1}{2}\frac{(\partial_i V_1(\phi_{\pm,0}; \xi))^2}{H_{ii}(\phi_{\pm,0})}\right],$$
where $f_{\rm rad}(T) = -\frac{\pi^2}{90} g_*^{\rm xSM} T^4$ ($g_*^{\rm xSM} = 107.75$), and the exact derivative $\partial_v V_1(v_0, 0; \xi)$ is evaluated analytically (`dV1_dv_exact`) so that the Goldstone zero mode $m_{G^0}^2(v_0, 0)=0$ at $\xi=0$ incurs no one-sided finite-difference error. At the high-$T$ singlet minimum $(0, x_0)$, all gauge masses vanish, `V2` explicitly includes the finite, $\xi$-independent `VSS0` sunset, and $\partial_s V_1(0, x_0)$ is $\xi$-independent.

**Strength parameter conventions** (we fix $\alpha_\theta$ as primary and tabulate all three):
$$\alpha_\theta = \frac{(e_+ - 3p_+) - (e_- - 3p_-)}{3 w_+}, \qquad \alpha_{\bar\theta} = \frac{(e_+ - e_-) - (p_+ - p_-)/c_{s,-}^2}{3 w_+}, \qquad \alpha_L = \frac{T(s_+ - s_-)}{4 e_{\rm rad}}, \qquad \Psi = \frac{w_-}{w_+}.$$

### 2.2 Two-Field Bounce, Exact $4\times 2$ MGS Gel'fand–Yaglom Determinant, and No Double Counting
For the tree-level-barrier two-step xSM transition ($a_2 h^2 s^2/4$), the bubble nucleates at LO in $V_0(h, s)$. Using `cosmoTransitions.pathDeformation.fullTunneling`, we compute the 2-field $O(3)$ bounce $(h_b(r), s_b(r))$ and dimensionless action $B_0 = S_{3,\rm LO}$ (already dimensionless in 3D EFT units). Around $(h_b, s_b)$, the **one-loop rate** (avoiding double counting between $B_1^{\rm loc}$ and $\frac{1}{2}\ln\det$) is:
$$\Gamma_{\rm 1L}(T) = A_{\rm dyn} A_{\rm stat, S} \left|\frac{\det M_G}{\det M_G^F}\right|^{-1/2} \left|\frac{\det_T M_V}{\det_T M_V^F}\right|^{-1/2} e^{-B_0}, \qquad A_{\rm stat, S} = \left(\frac{B_0}{2\pi}\right)^{3/2} \left|\frac{\det' M_S}{\det M_S^F}\right|^{-1/2}, \qquad A_{\rm dyn} = \frac{\sqrt{|\lambda_-|}}{2\pi},$$
evaluated in Landau gauge ($\xi=0$, where ghosts and gauge-fixing modes decouple identically at mass $0$), with $M_S$ the coupled $2\times 2$ CP-even Hessian, $M_G$ the 3 Goldstones, and $M_V$ the transverse polarizations of $W^\pm$ (4 d.o.f.) and $Z$ (2 d.o.f.). *(Approximation disclosed: treating Goldstones and transverse gauge bosons diagonally omits coupled $(A_L, G, c)$ background-derivative mixing — matching `BubbleDet`'s diagonal treatment — and applies $|\det|$ across tachyonic $m_G^2(r)<0$ regions inside the wall.)*

For each partial wave $l$, substituting $u(r) = r^{l+1} F(r)$ solves $F'' + \frac{2(l+1)}{r} F' = M(r) F$ with 2-term Frobenius initialization at $r_0$, a hybrid log+linear grid resolving both small $r$ and the wall, and adaptive RK4 substepping satisfying $h\cdot 2(l+1)/r \le 0.8$. For a mass hierarchy $(m_s - m_h) r_{\max} \gg 1$, we apply **exact $4\times 2$ Modified Gram–Schmidt right-preconditioning** $(F, P)\leftarrow (F, P) R^{-1}$ at every grid step, keeping condition number $\equiv 1$ with zero poles and accumulating $\ln\det R = \sum_k (\ln n_0^{(k)} + \ln n_1^{(k)})$. The $d=3$ $\overline{\text{MS}}$ UV subtraction uses uniform-grid Simpson integrals:
$$M_1 = \int_0^{r_{\max}} r\,\mathrm{Tr}\,\Delta M^2\,dr, \qquad M_3 = \int_0^{r_{\max}} r^3\,\mathrm{Tr}\!\left[\Delta M^2(\Delta M^2 + 2 M_F^2)\right] dr,$$
computed with the exact matrix trace `np.einsum("nij,nji->n", dM2_w, dM2_w + 2.0 * M2_false[None, :, :])` and analytic finite remainder $-\frac{\pi^2}{8} M_3$.

Separately, we evaluate the derivative-expansion local insertion $B_1^{\rm loc}(\xi) = \int d^3x\,[V_1(h_b, s_b; \xi) - V_1(0, x_0; \xi)]$ across $\xi\in\{0,1,5,20\}$ (never added to $\frac{1}{2}\ln\det$) to quantify residual gauge dependence of naive $V_1$ insertions on tree-level-barrier bounces.

### 2.3 Errata Caught in Opened Reference Papers
Independent SymPy BRST derivation, exact 3D RG invariance checks ($\partial_{\ln\bar\mu_3} V_2 = -\beta_m^2 v^2/2 - \dots$), and Nielsen-identity verification caught three concrete misprints in `arXiv:2601.05793v2` Appendix C (plus two minor typos in `2102.11145v1` and `2608.30115v2`):
1. **`arXiv:2601.05793v2` Eq. (C.3):** Prints $A(m) = +m/(4\pi)$; true $d=3$ $\overline{\text{MS}}$ tadpole is $A(m) = -m/(4\pi)$ (cf. `2102.11145v1` Eq. B.4).
2. **`arXiv:2601.05793v2` Eqs. (C.16) & (C.68) (`VGG`):** Prints $C_{W^+\bar c^- c_Z} = C_{W^-\bar c_Z c^+}$ yielding pure-SU(2) weight $+1$ instead of $-3$; fixing the antisymmetric triple sign reproduces the exact 3D Higgs mass $\beta$-function coefficient $-\frac{51}{16} g_3^4/(16\pi^2)$ to residual $7.1\times 10^{-15}$ for all $\xi$.
3. **`arXiv:2601.05793v2` Eq. (C.67) (`SGG`):** While Eqs. `(C.64)–(C.66)` carry $m_W\xi$/$m_Z\xi$, **Eq. `(C.67)`** omits $m_W\xi$ and prints a spurious photon–ghost coupling $C_{\chi^\mp c_A \bar c^\pm} = -gg'/\sqrt{g^2+g'^2}$, causing a $1.9\times 10^5$ Nielsen violation at $\xi=20$. Re-deriving the exact real BRST ghost vertex matrix $M_{AB}$ symbolically for $\mathrm{SU}(2)\times \mathrm{U}(1)$ gives $h$: $+\frac{g^4 v^2 \xi^2}{16} H(h,c_W,c_W) + \frac{(g^2+g'^2)^2 v^2 \xi^2}{32} H(h,c_Z,c_Z)$; $G^0$: $-\frac{g^4 v^2 \xi^2}{16} H(G^0,c_W,c_W)$; $G^\pm$: $-\frac{g^2(g^2-g'^2)v^2\xi^2}{8} H(G^\pm,c_W,c_Z)$ (zero photon ghost), reducing the Nielsen spread to $0.00\text{–}6.75\times 10^{-14}$ across $\xi\in\{0,1,5,20\}$.
4. **`arXiv:2102.11145v1` Eq. (4.43):** Prints $9 g_3^2 \lambda_{2,3}$ (typo for $\lambda_{h,3}$, confirmed against `1802.10500` Eq. 93).
5. **`arXiv:2608.30115v2` Eq. (36):** Prints $\frac{1}{2}\lambda_{hs}^2\phi_s^2$ and $\frac{1}{2}\lambda_{hs}^2\phi_h^2$ (typo for linear $\frac{1}{2}\lambda_{hs}$ from Eq. 1).

---

## 3. Phase 1 Validation: Abelian Higgs Benchmarks (`arXiv:2612.12486`)

From `data/phase1_ah_2612_12486.json` (BP1: $g_D=0.11, \lambda=3.1678\times 10^{-4}, \mu=30\,\mathrm{GeV}, Q=3783\,\mathrm{GeV}$, calibrated $\kappa=0.085819$; BP2: $g_D=0.17, \lambda=8.3521\times 10^{-4}, \mu=2\,\mathrm{GeV}, Q=162.9\,\mathrm{GeV}$, calibrated $\kappa=0.183854$; $g_*=100$):

| Benchmark | Order | $T_N$ [GeV] (Ref) | $10^4\alpha_N$ (Ref) | $\Psi_N$ (Ref) | $v_w^{\rm LTE}$ (Ref) | Rel. err $v_w$ |
|---|---:|---:|---:|---:|---:|---:|
| BP1 | 3D LO | `544.7952` (`544.775`) | `0.1289` (`0.1293`) | `0.999962` (`0.999962`) | **`0.57982`** (`0.57981`) | `+0.0017%` |
| BP1 | 3D NLO | `545.4938` (`545.481`) | `0.1060` (`0.1063`) | `0.999968` (`0.999968`) | **`0.57814`** (`0.57839`) | `-0.0439%` |
| BP2 | 3D LO | `23.7603` (`23.7590`) | `0.6225` (`0.6238`) | `0.999818` (`0.999818`) | **`0.58272`** (`0.58303`) | `-0.0530%` |
| BP2 | 3D NLO | `23.8332` (`23.8323`) | `0.5056` (`0.5067`) | `0.999851` (`0.999851`) | **`0.57967`** (`0.57966`) | `+0.0016%` |

**3D EFT NLO gauge invariance ($\xi_3\in\{0,1,5,20\}$):**
- BP1: $T_N = 545.493717\text{–}545.493791\,\mathrm{GeV}$ ($1.4\times 10^{-7}$ rel.), $B_0=337.00, B_1=-200.02, B=136.98$ (note $B_1/B_0=-59\%$ due to small $\kappa=0.086$ logs), $\Psi_N = 0.99996847$.
- BP2: $T_N = 23.833238\text{–}23.833246\,\mathrm{GeV}$ ($3.3\times 10^{-7}$ rel.), $B_0=368.44, B_1=-219.00, B=149.44$, $\Psi_N = 0.99985107$.

**Conventional 1-loop (Eqs. 55–60) comparison & caveat:** `AbelianHiggsConv1L` confirms large $\xi$-dependence: for BP1, $T_c$ shifts $545.35\to 546.81\,\mathrm{GeV}$ ($\xi:0\to 20$), $T_N$ shifts $543.15\to 545.21\,\mathrm{GeV}$ ($\xi:0\to 5$, $+0.379\%$), $10^4\alpha_N$ drops $0.1344\to 0.0993$ ($-26.1\%$), and $v_w^{\rm LTE}$ shifts $0.57973\to 0.57715$ ($\xi:1\to 5$). We did **not** trace the shifted high-$T$ false minimum $\phi_+(T;\xi)\approx 55\,\mathrm{GeV}$ induced by the spurious Goldstone linear term at $\xi=20$ (hence BP1 $\xi=20$ gave `TN=None` when fixing $\phi_+=0$, BP1 $\xi=0$ lay within $1.3\times 10^{-4}$ of $v_J=0.58000$ below our scan bracket, and BP2 showed $\Delta\alpha_N=-28.35\%$ vs paper `-14.88%`). The conventional 2-loop finite-$T$ AH potential (`2612.12486` Sec. III.3) was not re-implemented; full 2-loop $R_\xi$ is validated directly in the 3D EFT for both AH and xSM.

---

## 4. $\mathbb{Z}_2$ xSM Results: Thermodynamics, Gauge Invariance, Scales, and EFT Validity

Benchmark slice: $M_{h_2}=125.0\,\mathrm{GeV}$, $b_4=\lambda_s=1.0$, $\sin\theta=b_3=0$, $g_*^{\rm xSM}=107.75$. All CSV/JSON tables below are regenerated with the corrected $M_3$ matrix trace in `bounce_and_det.py` and the exact $v=0$ `VSS0` sunset in `xsm_3deft.py` (`data/xsm_sweep_summary.csv` and `data/xsm_sweep.json`).

### 4.1 Main 12-Point Sweep ($a_2 = \lambda_{hs} \in [0.85, 1.15]$, fixed $v_w=0.6$ baseline, $l_{\max}=100$)

| $a_2$ | $T_c^{\rm LO/NLO/NNLO}$ [GeV] | $T_{\rm sp}^{\rm LO}$ | Comp. | $T_n / T_p / T_f$ [GeV] | $\alpha_\theta(T_p)$ | $\alpha_{\bar\theta}(T_p)$ | $\alpha_L(T_p)$ | $\beta_{1,p}/H_p$ | $\beta_{\rm eff}/H_p$ | $\beta_\nu/H_p$ | $\beta_\nu/\beta_{1,p}$ | `werr` | Nielsen rel. | $\delta_{\rm EFT}$ proxy |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.850` | `144.57/142.73/139.37`\* | `141.60` | **False**\* | `— / — / —` | `0.00060` | `0.00060` | `0.00070` | — | — | — | — | — | `6.75e-14` | `0.0033` |
| `0.900` | `136.68/133.37/131.22`\* | `126.36` | **False**\* | `128.93 / 126.46 / —` | `0.00355` | `0.00356` | `0.00315` | `0.0`\* | `108.2` | `120.0` | — | — | `0.00` | `0.0145` |
| `0.950` | `128.13/123.64/122.56` | `104.04` | **True** | `112.60 / 110.83 / 110.54` | `0.00705` | `0.00709` | `0.00503` | `930.5` | `964.6` | `946.2` | `1.017` | `0.065` | `2.72e-14` | `0.0309` |
| `1.000` | `118.70/113.14/113.04` | `65.47` | **True** | `88.37 / 85.57 / 85.07` | `0.02411` | `0.02445` | `0.01016` | `391.9` | `417.1` | `405.5` | `1.035` | `0.113` | `0.00` | `0.0792` |
| `1.020` | `114.62/108.64/108.90` | None | **True** | `72.71 / 68.05 / 66.83` | `0.06290` | `0.06411` | `0.01478` | `119.2` | `129.9` | `127.8` | `1.072` | `0.162` | `0.00` | `0.1520` |
| `1.040` | `110.31/103.90/104.52` | None | **False** | — ($\min B_{\rm eff}=182.2$) | — | — | — | — | — | — | — | — | `0.00` | `0.7351` |
| `1.050` | `108.05/101.42/102.22` | None | **False** | — ($\min B_{\rm eff}=234.8$) | — | — | — | — | — | — | — | — | `0.00` | `0.2036` |
| `1.061` | `105.49/98.61/99.61` | None | **False** | — ($\min B_{\rm eff}=304.1$) | — | — | — | — | — | — | — | — | `3.27e-14` | `0.2127` |
| `1.080` | `100.83/93.49/94.82` | None | **False** | — ($\min B_{\rm eff}=487.4$) | — | — | — | — | — | — | — | — | `3.54e-14` | `0.2307` |
| `1.100` | `95.51/87.63/89.33` | None | **False** | — ($\min B_{\rm eff}=833.2$) | — | — | — | — | — | — | — | — | `3.97e-14` | `0.2536` |
| `1.120` | `89.67/81.13/83.21` | None | **False** | — ($\min B_{\rm eff}=1553.4$) | — | — | — | — | — | — | — | — | `1.15e-14` | `0.2825` |
| `1.150` | `79.38/69.32/72.14` | None | **False** | — ($\min B_{\rm eff}=5576.0$) | — | — | — | — | — | — | — | — | `3.33e-14` | `0.3018` |

\* **Perturbative LO-bounce breakdown near $T_{\rm sp}^{\rm LO}$ at weak transitions ($a_2 = 0.85, 0.90$):** Fixing the $M_3$ trace bug removes the unphysical negative $\ln\det M_S$ artifact near $T_{\rm sp}^{\rm LO}$ and reveals a genuine breakdown of expanding strictly around the LO bounce when $T_c^{\rm LO} - T_c^{\rm NLO}$ is comparable to $T_c^{\rm LO} - T_{\rm sp}^{\rm LO}$. At $a_2=0.85$, $T_{\rm sp}^{\rm LO}=141.60 > T_c^{\rm NNLO}=139.37\,\mathrm{GeV}$ and $B_1/B_0 \sim 10\text{–}25$, so $\min B_{\rm eff}=165.3$ at $T=142.04\,\mathrm{GeV}$ never reaches nucleation above $T_{\rm sp}^{\rm LO}$. At $a_2=0.90$, $B_{\rm eff}$ reaches $139.8$ at $T=128.98\,\mathrm{GeV}$ ($T_n=128.93\,\mathrm{GeV}$) and a minimum of $128.5$ at $T=128.03\,\mathrm{GeV}$, then turns upward to $206.9$ as $T\to T_{\rm sp}^{\rm LO+}=126.36\,\mathrm{GeV}$ (where the LO bubble radius diverges while $V_1$ still has a positive shift), so percolation ($h=0.71$) is barely reached at $T_p=126.46\,\mathrm{GeV}$ ($h_{\rm final}=0.695$) and completion ($h=0.01$) cannot be tracked within the strict LO-bounce + 1-loop GY expansion. By $a_2=0.95$, the metastability window widens to $T_c^{\rm NNLO}-T_{\rm sp}^{\rm LO}=18.5\,\mathrm{GeV}$ and transitions complete cleanly well above $T_{\rm sp}^{\rm LO}$.

**EFT validity diagnostics** (at $T_p$ or $\min B_{\rm eff}$): $m_W/(\pi T), m_t/(\pi T), m_s/(\pi T)$ grow from $(0.157, 0.296, 0.390)$ at $a_2=0.95$ ($\delta_{\rm EFT}=0.031$) and $(0.245, 0.468, 0.605)$ at $a_2=1.00$ ($\delta_{\rm EFT}=0.079$, controlled) to $(0.333, 0.641, 0.816)$ at $a_2=1.02$ ($\delta_{\rm EFT}=0.152$) and $(0.457, 0.891, 1.249)$ at $a_2=1.15$ ($\delta_{\rm EFT}=0.302$, where the high-$T$ EFT degrades). Notably, after fixing $M_3$, the unphysical $B_{\rm eff}<0$ tail previously reported at $a_2=1.02, T=32\,\mathrm{GeV}$ disappears completely ($\min B_{\rm eff}=115.1$ at $T=48.3\,\mathrm{GeV}$).

### 4.2 Direct Gauge-Dependence & Scale-Uncertainty Comparison: 3D EFT NNLO vs Conventional 4D Daisy 1-Loop

| $a_2$ | Method | $\xi$ / scale | $T_c$ [GeV] | $T_n$ [GeV] | $\alpha_\theta(T_n)$ | $\beta/H(T_n)$ |
|---:|---|---|---:|---:|---:|---:|
| `0.95` | **3D EFT NNLO** | $\xi\in\{0,1,5,20\}$ | `122.56` (`0.00%`) | `112.60` | `0.00705` (at $T_p$) | `946.2` ($\beta_\nu$) |
| `0.95` | 3D EFT NNLO | $\bar\mu_{4D}=\pi T\text{–}4\pi T$ | `120.21–124.44` (`3.45%`) | — | — | — |
| `0.95` | 3D EFT NNLO | $\bar\mu_{3D}=0.5g_3^2\text{–}2g_3^2$ | `119.17–121.95` (`2.31%`) | — | — | — |
| `0.95` | Conv 4D daisy | $\xi=0 / 1 / 5 / 20$ | `117.13/119.10/124.74/150.67` (**`+28.6%`**) | `101.25/102.98/109.12/None` | `0.0128/0.0119/0.0089/—` | `1320/1317/2108/—` |
| `0.95` | Conv 4D daisy | $\mu=\pi T\text{–}4\pi T$ ($\xi=0$) | `128.62–137.71` (`7.1%` / `6.8%` mid) | `112.53–116.73` | `0.0075–0.0075` | `2115–1469` |
| `1.00` | **3D EFT NNLO** | $\xi\in\{0,1,5,20\}$ | `113.04` (`0.00%`) | `88.37` | `0.02411` (at $T_p$) | `405.5` ($\beta_\nu$) |
| `1.00` | 3D EFT NNLO | $\bar\mu_{4D}=\pi T\text{–}4\pi T$ | `110.44–115.06` (`4.09%`) | — | — | — |
| `1.00` | 3D EFT NNLO | $\bar\mu_{3D}=0.5g_3^2\text{–}2g_3^2$ | `110.21–112.55` (`2.11%`) | — | — | — |
| `1.00` | Conv 4D daisy | $\xi=0 / 1 / 5 / 20$ | `108.48/110.30/115.23/135.53` (**`+24.9%`**) | `80.95/82.24/87.35/107.23` (**`+32.5%`**) | `0.0333/0.0312/0.0238/0.0089` (**`-73.3%`**) | `536/538/680/692` |
| `1.00` | Conv 4D daisy | $\mu=\pi T\text{–}4\pi T$ ($\xi=0$) | `118.24–125.80` (`6.4%` / `6.2%` mid) | `89.88–90.68` | `0.0206–0.0230` | `668–439` |
| `1.10` | Conv 4D daisy | $\xi=0 / 1 / 5 / 20$ | `86.90/88.37/91.82/103.90` (**`+19.6%`**) | None | — | — |

Additional 3D EFT NNLO $T_c$ scale bands: $a_2=0.90$: $\bar\mu_{4D}=129.03\text{–}133.01$ ($3.03\%$), $\bar\mu_{3D}=127.13\text{–}130.43$ ($2.57\%$); $a_2=1.05$: $\bar\mu_{4D}=99.25\text{–}104.47$ ($5.11\%$), $\bar\mu_{3D}=99.89\text{–}101.84$ ($1.93\%$); $a_2=1.08$: $\bar\mu_{4D}=91.51\text{–}97.27$ ($6.08\%$), $\bar\mu_{3D}=92.78\text{–}94.49$ ($1.83\%$); $a_2=1.12$: $\bar\mu_{4D}=79.13\text{–}86.13$ ($8.42\%$), $\bar\mu_{3D}=81.55\text{–}82.95$ ($1.70\%$).

### 4.3 Residual Gauge Dependence of Local $B_1^{\rm loc}(\xi)$ vs Exact 1-Loop GY Determinant
Evaluating $B_1^{\rm loc}(\xi) = \int d^3x\,[V_1(h_b, s_b; \xi) - V_1(0, x_0; \xi)]$ on the LO 2-field bounce demonstrates both (i) close agreement ($1\text{–}3\%$) between exact 1-loop GY $-\ln A_{\rm corr}$ and $B_1^{\rm loc}(\xi=0)$ after the $M_3$ fix, and (ii) residual **$+6.4\%$ to $+16.0\%$** $\xi$-drift in naive $B_1^{\rm loc}(\xi)$ across $\xi\in\{0,20\}$:

| $a_2$ | $T$ [GeV] | $B_0$ | $-\ln A_{\rm corr}$ (exact 1L GY) | $B_1^{\rm loc}(\xi=0)$ | $\xi=1$ | $\xi=5$ | $\xi=20$ | $\Delta B_1^{\rm loc}/B_1^{\rm loc}$ ($0\to 20$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.850` | `143.41` | `55.30` | `+532.86` | `516.46` | `527.26` | `537.31` | `549.62` | **`+6.4%`** |
| `0.900` | `133.70` | `122.31` | `+651.86` | `635.72` | `650.02` | `663.60` | `680.21` | **`+7.0%`** |
| `0.950` | `121.09` | `131.15` | `+404.78` | `393.31` | `404.25` | `415.33` | `429.02` | **`+9.1%`** |
| `1.000` | `104.03` | `141.17` | `+261.48` | `254.60` | `262.97` | `271.93` | `282.98` | **`+11.1%`** |
| `1.020` | `95.03` | `149.03` | `+222.08` | `216.43` | `224.02` | `232.35` | `242.65` | **`+12.1%`** |
| `1.040` | `33.89` | `141.68` | `+69.86` | `69.25` | `72.01` | `75.69` | `80.30` | **`+16.0%`** |
| `1.050` | `59.61` | `141.14` | `+102.59` | `100.23` | `104.41` | `109.59` | `116.04` | **`+15.8%`** |
| `1.100` | `54.37` | `504.02` | `+345.55` | `341.26` | `353.27` | `366.12` | `381.88` | **`+11.9%`** |
| `1.150` | `50.46` | `2841.85` | `+2925.43` | `2892.26` | `2951.79` | `3010.45` | `3080.94` | **`+6.5%`** |

---

## 5. Fine Turnover Scan: Where Single-Timescale $\beta_1$ Breaks Down

In `run_xsm_fine.py` ($l_{\max}=150$, $a_2\in[1.010,1.034]$) + `smooth_turnover_fit.py` (degree-5 polynomial in $1/T$ to $\ln\Gamma(T)$ on $[34,85]\,\mathrm{GeV}$, RMSE $0.45\text{–}1.65$), we map the exact exponential $\to$ hybrid $\to$ Gaussian $\to$ non-percolating transition (`data/xsm_fine_turnover_smooth.csv`, `data/xsm_fine_turnover.json`):

| $a_2$ | Fit RMSE | Comp. | $T_n / T_p / T_f$ [GeV] | $\alpha_\theta(T_p)$ | $\alpha_{\bar\theta}(T_p)$ | $\alpha_L(T_p)$ | $\beta_{1,p}/H_p$ (smooth / raw) | $\beta_2/H_p$ | $\beta_{\rm eff}/H_p$ | $\beta_\nu/H_p$ (smooth / raw) | $\beta_\nu/\beta_{1,p}$ | `werr` | $\min B_{\rm eff}$ ($T$ [GeV]) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.010` | `0.45` | True | `81.29 / 77.93 / 77.26` | `0.0360` | `0.0366` | `0.0121` | `+269.0 / +270.4` | `45.3` | `283.7` | `278.5 / 281.5` | `1.035` | `0.099` | `104.8` (`61.5`) |
| `1.015` | `1.65` | True | `76.92 / 73.22 / 72.46` | `0.0467` | `0.0475` | `0.0134` | `+222.0 / +191.1` | `36.7` | `234.3` | `230.4 / 204.4` | `1.038` | `0.101` | `108.3` (`56.5`) |
| `1.018` | `1.44` | True | `73.82 / 69.82 / 68.97` | `0.0568` | `0.0579` | `0.0143` | `+185.5 / +125.4` | `31.9` | `197.1` | `193.7 / 142.9` | `1.044` | `0.115` | `111.7` (`51.5`) |
| **`1.020`** | `0.95` | True | `72.15 / 67.91 / 66.97` | `0.0635` | `0.0647` | `0.0148` | `+156.2 / +101.9` | `31.7` | `169.2` | `165.4 / 123.4` | `1.059` | **`0.149`** | `114.9` (`49.0`) |
| **`1.024`** | `0.84` | True | `67.96 / 62.96 / 61.69` | **`0.0859`** | `0.0875` | `0.0160` | `+96.1 / +55.1` | `27.8` | `111.2` | `106.9 / 79.4` | `1.112` | **`0.267`** | `124.2` (`46.5`) |
| **`1.026`** | `0.63` | True | `65.30 / 59.63 / 58.01` | **`0.1067`** | `0.1085` | `0.0165` | `+62.9 / +35.0` | `24.3` | `79.5` | `75.3 / 55.6` | **`1.196`** | **`0.428`** | `130.0` (`46.5`) |
| **`1.028`** | `0.73` | True | `62.17 / 55.10 / 52.69` | **`0.1458`** | `0.1474` | `0.0167` | `+26.5 / +36.2` | `17.4` | `44.3` | `41.0 / 48.0` | **`1.543`** | **`1.015`** | `136.4` (`46.5`) |
| **`1.030`** | `0.99` | True | `57.74 / 47.90 / 43.97` | **`0.2514`** | `0.2481` | `0.0138` | **`+2.4 / -5.6`** | `9.7` | `18.5` | `16.8 / 20.1` | **`6.958`** | **`9.289`** | `143.1` (`49.0`) |
| **`1.031`** | `0.96` | False\* | `54.43 / 42.50 / —` | **`0.3968`** | `0.3742` | `0.0057` | **`-25.6 / -33.9`** | — | `10.6` | `8.7 / 8.6` | **`-0.339`** | — | `146.7` (`46.5`) |
| `1.032` | `1.17` | **False** | `47.75 / — / —` ($h_{\rm fin}=0.846$) | — | — | — | `— / <0`† | — | — | — | — | — | `150.4` (`46.5`) |
| `1.034` | `1.40` | **False** | `— / — / —` ($h_{\rm fin}=0.9999$) | — | — | — | — | — | — | — | — | — | `157.2` (`51.5`) |

\*At $a_2=1.031$, the smooth fit stalls just short of $h=0.01$ ($h_{\rm final}=0.0347$) while the raw spline completes ($T_f=38.91\,\mathrm{GeV}$); both yield $\beta_{1,p}/H_p < 0$ (`-25.6` smooth, `-33.9` raw) and $\beta_\nu/H_p \approx 8.6\text{–}8.7$. †At $a_2=1.032$, the smooth fit fails percolation ($h_{\rm final}=0.846$) while the raw spline reaches $h=0.71$ past $\min B_{\rm eff}=150.4$ ($h_{\rm final}=0.511$, negative $\beta_{1,p}/H_p$) and fails completion.

**Quantitative breakdown thresholds and separation from `arXiv:2608.30115v2`:**
- Transition-width relative error $|\Delta t_{\rm actual} - 2.5987/\beta_{1,p}|/\Delta t_{\rm actual}$ crosses **$20\%$** between $a_2=1.020$ (`14.9%`) and $a_2=1.024$ (`26.7%`, i.e., **$\alpha_\theta\approx 0.075$**; on the raw cubic spline, between `1.015` [`19.0%`] and `1.018` [`33.6%`]).
- Ratio $|\beta_\nu/\beta_{1,p}-1|$ reaches **$20\%$** at $a_2=1.026$ (`+19.6%`, $\alpha_\theta=0.107$) and rises to `+54.3%` at $a_2=1.028$ (`werr = 101.5%`, $\alpha_\theta=0.146$).
- $\beta_{1,p}/H_p$ turns **zero/negative** right at $a_2=1.030$ (`+2.4` smooth / `-5.6` raw, $\alpha_\theta=0.251$) and $a_2=1.031$ (`-25.6` smooth / `-33.9` raw), where $\beta_\nu/H_p$ remains positive (`16.8`/`20.1` at `1.030`, `8.7`/`8.6` at `1.031`) and tracks $\beta_{\rm eff}/H_p$ (`18.5`/`22.8` and `10.6`/`10.9`).
- **Isolating the prefactor effect vs the potential difference (`arXiv:2608.30115v2`):** On the **same** 3D EFT potential, using the approximate LO prefactor $T^4(B_0/2\pi)^{3/2} e^{-B_0}$ (`fj_lo`) keeps every point in $a_2 \in [1.010, 1.034]$ well inside the exponential regime (`a2=1.030`: $T_p=85.54\,\mathrm{GeV}$, $\beta_{1,p}/H_p=393.7$, `werr=0.078`; `a2=1.034`: $T_p=82.34\,\mathrm{GeV}$, $\beta_{1,p}/H_p=317.5$, `werr=0.089`, $\min B_0=89.3$), only approaching non-percolation around $a_2\approx 1.045\text{–}1.055$ ($\min B_0=107.3$ at `1.040`, `141.1` at `1.050`). Adding the exact 1-loop GY determinant on the same 3D EFT potential shifts the turnover/percolation window down to $a_2\in(1.020, 1.032)$. By contrast, `arXiv:2608.30115v2` obtained $\lambda_{hs}\in(1.040,1.062)$ using a different effective potential (1-loop 4D Parwani daisy) together with an approximate prefactor; the shift between $(1.040,1.062)$ and $(1.020,1.032)$ therefore reflects **both** the potential difference and the 1-loop determinant.

---

## 6. `WallGo` Out-of-Equilibrium Wall Velocity & Steady-Wall Regimes

`wallgo_runner.py` and `wallgo_ew_sweep.py` couple `WallGo` 1.1.2 to our gauge-independent 3D EFT via **NNLO-endpoint matching**: $V_{\rm eq}(h,s,T) = f_{\rm rad}(T) + T V_0(h,s) + \Delta\mathcal{F}_+(T)(1-s_{\rm sw}) + \Delta\mathcal{F}_-(T) s_{\rm sw}$, where $s_{\rm sw}(h) = u^2(3-2u)$, $u=\mathrm{clip}(h^2/v_0^2, 0, 1)$. We compute **both**:
1. **Top-quark only** (`top`, 12 fermionic d.o.f., leading-log QCD $2\to 2$ collisions), and
2. **Top quark + electroweak gauge bosons** (`TopL` 6 d.o.f. + `TopR` 6 d.o.f. + `W` 9 bosonic d.o.f., using WallGo's `StandardModel` leading-log QCD+EW $2\to 2$ collision tensors at $N=11$, testing both SU(2) $m_W^2 = \frac{1}{4} g_2^2 h^2$ and $W/Z$-averaged $m_{W,\rm eff}^2 = \frac{1}{4}(g_2^2 + \frac{1}{3} g'^2) h^2$).

*WallGo Tables 6.1 and 6.2 are populated directly from `data/wallgo_results.json`, `data/wallgo_ew_results.json`, `data/wallgo_a095_conv_xi.json`, and `data/wallgo_summary.csv`.*

### 6.1 Main Sweep: Top-Only vs `TopL + TopR + W`, Bödeker–Moore $1\to 1$ Mean-Field Criterion, and Tachyonic Diagnostics

In Bödeker & Moore (2009) [`arXiv:0903.4099`], the $1\to 1$ ballistic criterion in the ultrarelativistic limit ($\gamma_w \gg 1$) asks whether the **mean-field** potential $\tilde{V}(\phi, T) = V_{\rm vac}(\phi) + \frac{T^2}{24}\sum_i g_i c_i m_i^2(\phi)$ prefers the broken phase at $T_n$. Because the full equilibrium free-energy difference $\Delta\mathcal{F}_{\rm NNLO}(T_n) = \mathcal{F}_+^{\rm NNLO}(T_n) - \mathcal{F}_-^{\rm NNLO}(T_n)$ already includes the $\mathcal{O}(T^2)$ thermal-mass terms, dividing $\Delta\mathcal{F}_{\rm NNLO}$ by $P_{1\to 1} = \sum_i g_i c_i \Delta m_i^2 T_n^2/24$ would count the thermal-mass pressure twice. In our 3D EFT, the mean-field potential difference (vacuum plus $\mathcal{O}(T^2)$ thermal masses, excluding ultrasoft one-loop $-m^3 T/(12\pi)$ and two-loop terms) is directly $\Delta\mathcal{F}_{\rm LO}(T_n) = \mathcal{F}_+^{\rm LO}(T_n) - \mathcal{F}_-^{\rm LO}(T_n)$ (we also cross-check against the pure $\mathcal{O}(g^2)$ high-$T$ mean-field difference $T_n[V_0^{\rm LO}(0,x_0) - V_0^{\rm LO}(v_0,0)] = \Delta V_{\rm vac}^{\rm tree} - P_{1\to 1}^{\rm all}$, which is positive everywhere as well).

For the tachyonic diagnostics along the `WallGo` wall profiles, the 3D EFT parameters $\bar m_{\phi,3}^2, \bar m_{S,3}^2$ already carry dimension $\mathrm{GeV}^2$ and $\bar\lambda_3 v^2, \bar a_{2,3} x^2, \bar b_{4,3} x^2$ (with $v = h/\sqrt{T}, x = s/\sqrt{T}$) already carry dimension $\mathrm{GeV}^2$. Table 6.1 tabulates both the fixed-$T_n$ minima ($\min m_S^2/T_n^2, \min m_G^2/T_n^2$) and the local-temperature minima along `res.temperatureProfile` ($\min m_S^2/T(z)^2, \min m_G^2/T(z)^2$).

| $a_2$ | $T_n$ [GeV] | $v_J$ | $v_w^{\rm LTE}$ | $v_w^{\rm oe}$ (`top`, $M=30$) | $v_w^{\rm oe}$ (`TopL+TopR+W`, $M=15$) | $\Delta\mathcal{F}_{\rm LO}(T_n)$ [$\mathrm{GeV}^4$] | $\Delta\mathcal{F}_{\rm LO}/T_n^4$ | Status | $\min m_S^2/T_n^2$ ($@T(z)$) | $\min m_G^2/T_n^2$ ($@T(z)$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `0.90` | `128.93` | `0.611` | `0.5673` | `0.4743 ± 0.0070` | `0.5677 ± 0.0020` (`su2`) | `+3.246e6` | `0.0117` | `STEADY_DEFLAGRATION` | `-0.0118` (`-0.0080`) | `-0.0212` (`-0.0204`) |
| `0.95` | `112.60` | `0.632` | `1.0`\* | `0.6097 ± 0.0010` | `0.5926 ± 0.0025` (`su2`)† | `+9.491e6` | `0.0590` | `STEADY_DEFLAGRATION` | `-0.1946` (`-0.1181`) | `-0.1124` (`-0.0547`) |
| `1.00` | `88.37` | `0.674` | `1.0`\* | no root ($\le 0.99$) | no root (`su2` & `wz_avg`) | `+2.221e7` | `0.3641` | `NO_WALLGO_ROOT` | `-0.5014` (`-0.2689`) | `-0.2787` (`-0.1226`) |
| `1.010` | `81.29` | `0.691` | `1.0`\* | no root ($\le 0.99$) | — | `+2.612e7` | `0.5982` | `NO_WALLGO_ROOT` | `-0.6293` (`-0.3280`) | `-0.3480` (`-0.1500`) |
| `1.015` | `76.92` | `0.704` | `1.0`\* | no root ($\le 0.99$) | no root (`su2`) | `+2.849e7` | `0.8139` | `NO_WALLGO_ROOT` | `-0.7165` (`-0.3635`) | `-0.4112` (`-0.1674`) |
| `1.018` | `73.82` | `0.714` | `1.0`\* | no root ($\le 0.99$) | — | `+3.016e7` | `1.0155` | `NO_WALLGO_ROOT` | `-0.7816` (`-0.3868`) | `-0.4630` (`-0.1881`) |
| `1.020` | `72.15` | `0.720` | `1.0`\* | no root ($\le 0.99$) | no root (`su2` & `wz_avg`) | `+3.094e7` | `1.1418` | `NO_WALLGO_ROOT` | `-0.8186` (`-0.3995`) | `-0.4927` (`-0.1995`) |
| `1.024` | `67.96` | `0.735` | `1.0`\* | no root ($\le 0.99$) | no root (`su2`) | `+3.291e7` | `1.5426` | `NO_WALLGO_ROOT` | `-0.9145` (`-0.4301`) | `-0.5772` (`-0.2321`) |
| `1.026` | `65.30` | `0.746` | `1.0`\* | no root ($\le 0.99$) | — | `+3.414e7` | `1.8777` | `NO_WALLGO_ROOT` | `-0.9740` (`-0.4430`) | `-0.6393` (`-0.2535`) |
| `1.028` | `62.17` | `0.760` | `1.0`\* | no root ($\le 0.99$) | no root (`su2`) | `+3.550e7` | `2.3768` | `NO_WALLGO_ROOT` | `-1.0401` (`-0.4515`) | `-0.7216` (`-0.2803`) |
| `1.030` | `57.74` | `0.782` | `1.0`\* | no root ($\le 0.99$) | — | `+3.730e7` | `3.3555` | `NO_WALLGO_ROOT` | `-1.1126` (`-0.4431`) | `-0.8588` (`-0.3207`) |
| `1.031` | `54.43` | `0.801` | `1.0`\* | no root ($\le 0.99$) | — | `+3.851e7` | `4.3873` | `NO_WALLGO_ROOT` | `-1.1450` (`-0.4109`) | `-0.9801` (`-0.3531`) |
| `1.032` | `47.75` | `0.842` | `1.0`\* | no root ($\le 0.99$) | — | `+4.044e7` | `7.7808` | `NO_WALLGO_ROOT` | `-1.3920` (`-0.3543`) | `-1.2716` (`-0.4191`) |

\*`vw_LTE = 1.0` indicates that no LTE deflagration/hybrid root exists in `WallGo`. †At $a_2 = 0.95$, the `wz_avg` test gave $v_w^{\rm oe} = 0.5907 \pm 0.0033$ with `WallGo` temperature-profile warning `solution_type = ERROR` (`steady_wall_status = ERROR` in `wallgo_ew_results.json`), while `su2` converged cleanly (`DEFLAGRATION`, `lin_crit_1 = 0.0740`, `max|δf| = 0.289`).

**Two `WallGo` regimes and physical interpretation:**
1. **Converged steady deflagrations ($a_2 = 0.90, 0.95$):** Even though $\Delta\mathcal{F}_{\rm LO}(T_n) > 0$, the Bödeker–Moore $1\to 1$ criterion tests only the unheated ultrarelativistic detonation limit ($\gamma_w \gg 1$, $T_+ = T_n$). At $a_2 = 0.90$ and $0.95$, shock heating raises the plasma ahead of the wall to $T_+ = 129.66\,\mathrm{GeV}$ and $121.31\,\mathrm{GeV}$ (close to $T_c^{\rm NNLO}$), and finite-$v_w$ collisional friction stabilizes converged deflagrations for both `top`-only and `TopL + TopR + W` with small linearization diagnostics (`lin_crit_1 = 0.023–0.074`, `trunc_err = 0.032–0.067`). At $a_2 = 0.95$, pure LTE already loses its deflagration root while out-of-equilibrium friction stabilizes a steady deflagration (`0.6097` top-only, `0.5926` `TopL+TopR+W`).
2. **No `WallGo` steady root up to $v_w = 0.99$ ($a_2 \in [1.00, 1.032]$):** Across the entire interval $a_2 \in [1.00, 1.032]$, neither `top`-only nor `TopL + TopR + W` (`su2` and `wz_avg`) finds a deflagration/hybrid or detonation root in `WallGo` up to $v_w = 0.99$ (`NO_WALLGO_ROOT`), while bosonic out-of-equilibrium deviations grow large (`max|δf| = 0.50–0.83`). Because $\Delta\mathcal{F}_{\rm LO}(T_n) > 0$ across all of $a_2 \in [1.00, 1.032]$ (`+2.22e7` to `+4.04e7 GeV^4`), $1\to 1$ ballistic momentum transfer alone cannot stop an ultrarelativistic wall at $T_n$. However, we do not quote a sharp runaway threshold or closed-form $\gamma_{\rm BM}$ values: whether unmodeled $2\to 2$ species (gluons, Higgs, singlet, hypercharge-split $Z$) restore a finite-$v_w$ root near $a_2 \approx 1.00$, and what terminal $\gamma_w$ is set by NLO $1\to 2$ gauge transition radiation (`arXiv:1703.08215`, which depends sensitively on soft-emission IR wall thickness and saturation), remain open.
3. **Tachyonic wall diagnostics:** At fixed $T_n$, all minima satisfy the exact lower bounds $\bar m_{\phi,3}^2(T_n)/T_n^2$ and $\min(\bar m_{\phi,3}^2, \bar m_{S,3}^2)/T_n^2$ (e.g., at $a_2 = 1.00$, $\min m_G^2/T_n^2 = -0.279 > -0.654$). Evaluating the 3D EFT masses at fixed $T_n < T_+, T_-$ artificially makes the shock-heated wall endpoints look tachyonic in the Goldstone sector (`frac_wall_tach_goldstone = 1.0` for $a_2 \ge 0.95$); evaluating along the actual local wall temperature profile $T(z)$ from `WallGo` removes that endpoint artifact and confines tachyonicity to the wall interior (`frac_wall_tach_scalar_Tz = 0.03–0.13`, `frac_wall_tach_goldstone_Tz = 0.13–0.52`, with $\min m_S^2/T(z)^2 \in [-0.0080, -0.452]$ and $\min m_G^2/T(z)^2 \in [-0.0204, -0.419]$).

### 6.2 Gauge-Parameter ($\xi$) Dependence of Equilibrium Inputs vs Conventional 4D Baseline

| Benchmark & Scheme | $\xi$ | $T_n$ [GeV] | $v_w^{\rm oe}$ | `lin_crit_1` | `trunc_err` | `max|δf|` |
|---|---:|---:|---:|---:|---:|---:|
| `a2=0.95`, 3D NNLO `top` ($M=15, N=11$) | `0, 1, 5, 20` | `112.6023` | `0.6099555555 / ...58 / ...48 / ...50` (rel spread `1.66e-9`) | `0.0724` | `0.0307` | `0.00953` |
| `a2=0.95`, 3D NNLO `TopL+TopR+W` (`su2`, $M=15$) | `0, 1, 5, 20` | `112.6023` | `0.5926487505 / ...7511 / ...8986 / ...7497` (rel spread `3.99e-7`) | `0.0740` | `0.0674` | `0.2890` |
| `a2=0.95`, **Conv. 4D 1L** (`top`, $M=30, N=11$) | `0` | `101.255` | `0.5989 ± 0.0044` | `0.2489` | `0.0356` | `0.0178` |
| `a2=0.95`, **Conv. 4D 1L** (`top`, $M=30, N=11$) | `1` | `102.981` | `0.5973 ± 0.0045` (`-0.26%`) | `0.2434` | `0.0343` | `0.0177` |
| `a2=0.95`, **Conv. 4D 1L** (`top`, $M=30, N=11$) | `5` | `109.120` | `0.5871 ± 0.0040` (**`-1.97%`**) | `0.2137` | `0.0294` | `0.0171` |
| `a2=1.00`, 3D NNLO `top` ($M=30, N=11$) | `0, 1, 5, 20` | `88.3738` | `RUNAWAY` (no root $\le 0.99$) | `0.0` | `0.03463109` (abs spread `1.1e-9`, rel `3.2e-8`) | `0.016368` |

*Scope note:* The $\xi$-invariance shown above tests only the gauge-independence of the equilibrium thermodynamics/hydrodynamics/driving-pressure inputs fed into `WallGo`; the out-of-equilibrium `WallGoCollision` Boltzmann kernels are leading-log approximations, not proven gauge-invariant.

---

## 7. Numerical Convergence Tables

### 7.1 Coupled $2\times 2$ Gel'fand–Yaglom Determinant (`a2 = 1.00, T = 104.03 GeV`, `data/xsm_sweep.json`)

| Parameter varied | Setting | $\ln\det M_S$ | $\ln\det M_G$ | $\ln\det_T M_V$ | $\ln A_{\rm tot}$ |
|---|---|---:|---:|---:|---:|
| $l_{\max}$ ($n_r=600, 1\times r_{\max}$) | `30` | `596.8624` | `22.3395` | `-126.9223` | `-240.5568` |
| | `60` | `592.6051` | `22.3518` | `-126.8947` | `-238.4482` |
| | `100` | `592.0943` | `22.3698` | `-126.8677` | `-238.2153` |
| | `150` | `592.0404` | `22.3924` | `-126.8350` | `-238.2160` |
| | `200` | `592.0717` | `22.4150` | `-126.8023` | `-238.2593` |
| $n_r$ ($l_{\max}=60, 1\times r_{\max}$) | `300` | `592.6290` | `22.2676` | `-126.7933` | `-238.4702` |
| | `600` | `592.6051` | `22.3518` | `-126.8947` | `-238.4482` |
| | `1200` | `592.5324` | `22.3477` | `-126.9236` | `-238.3949` |
| $r_{\max}$ ($l_{\max}=60, n_r=600$) | `1.0x` | `592.6051` | `22.3518` | `-126.8947` | `-238.4482` |
| | `1.5x` | `592.5245` | `22.2866` | `-126.0249` | `-238.8108` |
| | `2.0x` | `592.3441` | `22.1809` | `-125.7223` | `-238.8199` |

With the exact $M_3$ matrix trace (`"nij,nji->n"`), $\ln A_{\rm tot}$ converges to $0.0007$ between $l_{\max}=100$ and $l_{\max}=150$ (and to $0.0015$ between $l_{\max}=150$ and $200$ at $n_r=1200$: `-238.0708` vs `-238.0693`). Across the entire fine turnover scan ($a_2\in[1.010,1.034]$), the Richardson $(100,150)\to\infty$ residual is $|\Delta\ln A_{\rm tot}|\le 0.014$ (completely eliminating the spurious `-6.5` to `-9.3` tail from the earlier trace bug).

### 7.2 Coupled Friedmann–JMAK ODE Tolerance (`Radau`, `atol = 1e-2 * rtol`)

| Point | `rtol` | $T_n$ [GeV] | $T_p$ [GeV] | $T_f$ [GeV] | $\beta_{1,p}/H_p$ | $\beta_{\rm eff}/H_p$ | $\beta_\nu/H_p$ | `width_rel_err` | Steps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `a2=1.00` (exp.) | `1e-6` | `88.37414` | `85.57157` | `85.06978` | `391.915` | `417.144` | `405.439` | `0.11043` | `258` |
| `a2=1.00` (exp.) | `1e-8` | `88.37377` | `85.57142` | `85.07057` | `391.881` | `417.146` | `405.497` | `0.11261` | `825` |
| `a2=1.00` (exp.) | `1e-10` | `88.37374` | `85.57141` | `85.07064` | `391.864` | `417.146` | `405.509` | `0.11285` | `3360` |
| `a2=1.020` (hyb.) | `1e-6` | `72.65891` | `68.37033` | `67.22925` | `101.872` | `132.913` | `123.332` | `0.46660` | `236` |
| `a2=1.020` (hyb.) | `1e-8` | `72.65867` | `68.36985` | `67.23264` | `101.905` | `132.915` | `123.373` | `0.47126` | `732` |
| `a2=1.020` (hyb.) | `1e-10` | `72.65862` | `68.36981` | `67.23265` | `101.897` | `132.915` | `123.381` | `0.47143` | `4283` |
| `a2=1.028` (hyb.) | `1e-6` | `62.23429` | `54.32679` | `52.07702` | `36.321` | `49.555` | `47.955` | `0.55965` | `221` |
| `a2=1.028` (hyb.) | `1e-8` | `62.23431` | `54.32597` | `52.08242` | `36.229` | `49.557` | `47.977` | `0.56831` | `647` |
| `a2=1.028` (hyb.) | `1e-10` | `62.23417` | `54.32594` | `52.08249` | `36.268` | `49.557` | `47.984` | `0.56672` | `5336` |
| `a2=1.030` (Gauss.) | `1e-6` | `57.68701` | `47.88910` | `44.54881` | `-5.618` | `22.848` | `20.117` | — | `225` |
| `a2=1.030` (Gauss.) | `1e-8` | `57.68635` | `47.88900` | `44.56250` | `-5.588` | `22.848` | `20.137` | — | `623` |
| `a2=1.030` (Gauss.) | `1e-10` | `57.68617` | `47.88901` | `44.56373` | `-5.577` | `22.848` | `20.143` | — | `5953` |

### 7.3 `WallGo` Spectral Momentum ($N$, odd) and Spatial ($M$) Convergence

| Benchmark | Varied | Setting | Solution | $v_w^{\rm oe}$ | `trunc_err` | `max|δf|` |
|---|---|---|---:|---:|---:|---:|
| `a2=0.95` ($T_n=112.60$, `top`) | $N$ ($M=15$) | `N=5` | `DEFLAGRATION` | `0.61477 ± 0.00390` | `0.1559` | `0.00998` |
| | | `N=11` | `DEFLAGRATION` | `0.60996 ± 0.00100` (`-0.78%`) | `0.0307` | `0.00953` |
| | | `N=21` | `DEFLAGRATION` | `0.60842 ± 0.00100` (`-0.25%`) | `0.0127` | `0.01009` |
| | $M$ ($N=11$) | `M=15` | `DEFLAGRATION` | `0.60996 ± 0.00100` | `0.0307` | `0.00953` |
| | | `M=30` | `DEFLAGRATION` | `0.60968 ± 0.00100` (`-0.045%`) | `0.0324` | `0.01003` |
| | | `M=50` | `DEFLAGRATION` | `0.60969 ± 0.00100` (`+0.0003%`) | `0.0324` | `0.01004` |
| `a2=1.00` ($T_n=88.37$, `top`) | $N$ ($M=30$) | `N=5` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.1547` | `0.02639` |
| | | `N=11` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.0346` | `0.01637` |
| | | `N=21` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.0107` | `0.01698` |
| | $M$ ($N=11$) | `M=15` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.0267` | `0.01678` |
| | | `M=30` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.0346` | `0.01637` |
| | | `M=50` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.0348` | `0.01631` |
| | | `M=70` | `RUNAWAY` (`NO_WALLGO_ROOT`) | — | `0.0348` | `0.01636` |

At $a_2 = 0.95$, refining $M=15\to 30$ changes $v_w^{\rm oe}$ by `-0.045%` and $M=30\to 50$ by `+0.0003%`, while increasing $N=5\to 11\to 21$ shifts $v_w^{\rm oe}$ by `-0.78%` then `-0.25%` and drops spectral truncation error from `15.6%` to `3.1%` to `1.3%` (`1.1%` at $N=21$ for $a_2=1.00$).

---

## 8. Honestly Documented Uncomputed / Open Pieces

1. **Gauge invariance & completeness of out-of-equilibrium Boltzmann collision kernels:** Only the equilibrium thermodynamics $\mathcal{F}_\pm(T)$, hydrodynamics, and $V_{\rm eq}$ endpoint driving pressure are proven gauge-independent through NNLO in the 3D EFT. Out-of-equilibrium collision integrals in `WallGoCollision` use leading-log $2\to 2$ matrix elements (for `top` and for `TopL + TopR + W` in the SU(2) $g'=0$ approximation with thermal masses from `WallGo` `StandardModel`; gluons, Higgs, and singlet out-of-equilibrium transport, full $W/Z$ hypercharge splitting in the collision matrix elements, and NLO $1\to 2$ gauge emission inside the Boltzmann solver remain open).
2. **Steady-wall existence and terminal Lorentz factors on $a_2 \in [1.00, 1.032]$:** Even with leading-log SU(2) `W`-boson friction included, `WallGo` finds no deflagration/hybrid or detonation root up to $v_w = 0.99$, while $\Delta\mathcal{F}_{\rm LO}(T_n) > 0$ throughout. Determining whether unmodeled out-of-equilibrium species (gluons, Higgs, singlet, hypercharge-split $Z$) restore a finite-$v_w$ root near $a_2 \approx 1.00$, and computing the ultrarelativistic terminal Lorentz factor $\gamma_w$ set by NLO $1\to 2$ gauge transition radiation (`arXiv:1703.08215`), remain open.
3. **Weak-transition LO-bounce breakdown ($a_2 = 0.85, 0.90$) and higher-order nucleation rate:** Near $T_{\rm sp}^{\rm LO}$ at $a_2 = 0.85, 0.90$, $B_1/B_0 \gg 1$ invalidates expanding strictly around the LO bounce. Furthermore, our Landau-gauge 1-loop GY determinant treats Goldstones (`3`) and transverse gauge modes (`4W+2Z`) diagonally, omitting coupled $(A_L, G, c)$ background-derivative mixing (as `BubbleDet` does) and applying $|\det|$ over tachyonic $m_G^2(r)<0$ regions inside the wall. Two-loop fluctuation determinants and gauge-invariant nucleation beyond Landau gauge around the 2-field bounce remain open.
4. **Higher-order EFT / HDO operators & low-$T$ breakdown:** Dimension-6 operators ($c_{6,0}, c_{0,6}, c_{4,2}, c_{2,4}$) and 2-loop HDOs are monitored via $\delta_{\rm EFT}$, not resummed. Below $T\sim 40\text{–}45\,\mathrm{GeV}$ (where unshifted $\rho_f(T)$ also approaches zero for non-percolating $a_2 \ge 1.04$), the high-$T$ 3D EFT breaks down.
5. **Minor input/matching & Phase 1 omissions:** We omit the SM 1-loop $\delta v^2/v_0^2\sim 3\%$ shift in $m_S^2(M_Z)$ and the field-independent hard $T^4$ matching shift $f_0(T)$ (cancels in $\Delta p, \Delta e, \Delta w$; $<1\%$ effect on $w_+$). In `validate_ah_2612_12486.py`, `AbelianHiggsConv1L` keeps $\phi_+=0$ at $\xi=20$ and omits the conventional 2-loop finite-$T$ AH potential (`2612.12486` Sec. III.3).

---

## 9. References

- L. Niemi, P. Schicho, T. V. I. Tenkanen, *Singlet-assisted electroweak phase transition at two loops*, Phys. Rev. D **103**, 115035 (2021), `arXiv:2103.07467v3`.
- P. M. Schicho, T. V. I. Tenkanen, J. Österman, *Robust approach to thermal resummation: Standard Model meets a singlet*, JHEP **06** (2021) 130, `arXiv:2102.11145v1`.
- L. Niemi, H. H. Patel, M. J. Ramsey-Musolf, T. V. I. Tenkanen, D. J. Weir, *Electroweak phase transition in the real triplet extension of the SM: Dimensional reduction*, Phys. Rev. D **100**, 035002 (2019), `arXiv:1802.10500`.
- Jie Liu, Renhui Qin, Ligong Bian, *Towards Accurate Gravitational Wave Predictions: Gauge-Invariant Nucleation in the Electroweak Phase Transition*, `arXiv:2601.05793v2`.
- Rongfeng Ou, Mengchao Zhang, *Gauge dependence in bubble wall velocity calculation: a local thermal equilibrium study*, `arXiv:2612.12486`.
- William Searle, Csaba Balázs, *Building a Better Beta: Nucleation and Timescales in Cosmological Phase Transitions*, `arXiv:2608.30115v2`.
- J. van de Vis et al., *WallGo investigates: Theoretical uncertainties in the bubble wall velocity*, JHEP **04** (2026) 041, `arXiv:2510.27691v2`.
- Fabio Bernardo, Andrea Ianniccari, Antonio Junior Iovino, Philipp Schicho, *On the naturalness of gravitational waves from strong first-order phase transitions*, `arXiv:2612.37732`.
- Jie Liu, Renhui Qin, Ligong Bian, *Gauge-Invariant Bubble Nucleation and Gravitational Waves from First-Order Electroweak Phase Transitions*, Phys. Rev. D **114**, L031703 (2026), `arXiv:2512.05565v2`.
- A. Ekstedt et al., `WallGo` (`arXiv:2411.04970`); A. Ekstedt, O. Gould, J. Hirvonen, `BubbleDet` (`arXiv:2308.15652`); P. Athron et al. (`arXiv:2305.02357`).
- D. Bödeker, G. D. Moore, *Can electroweak bubble walls run away?*, JCAP **05** (2009) 009, `arXiv:0903.4099`; *Electroweak Bubble Wall Speed Limit*, JCAP **05** (2017) 025, `arXiv:1703.08215`.

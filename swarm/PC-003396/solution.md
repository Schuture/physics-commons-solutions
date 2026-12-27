# PC-003396 · Electroweak baryogenesis in two classically conformal Higgs sectors

## 1. Result and scope

**Partial result.** We studied a finite grid of scale-invariant two-Higgs-doublet models and two examples with an additional dark scalar. **BM-A and BM-B are excluded by $B_s$ mixing** under the flavor constraint of [Nhi and Senaha, Fig. 5](https://arxiv.org/html/2509.14708v1#S3.F5). Neither the construction of an allowed model producing $Y_B^{\rm obs}=8.7\times10^{-11}$ nor a class-wide exclusion follows from these calculations.

* **Without the singlet**, 23 of 120 inputs pass the original Higgs-coupling, sampled quartic-positivity and electron-EDM screens. Re-evaluating all 69 signed transport estimates on the domain-converged interval $-1000\le zT_n\le3000$ (§3.2–3.4), the maximum values of $|Y_B|/Y_B^{\rm obs}$ at $v_w=0.10,0.30,0.55$ are **0.099871** (signed $+0.099871$, grid 37), **0.127857** (signed $-0.127857$, grid 14) and **0.116618** (signed $-0.116618$, grid 14), respectively, with overall maximum **0.127857** at $v_w=0.30$. Across all 69 solves, these results agree to $\le2.7\times10^{-8}$ with exact infinite-domain asymptotic boundary conditions (§3.4). These are production estimates at prescribed speeds and do not determine physical wall velocities or bound the asymmetry in a class of models.
* **With the singlet**, the calculated charged-Higgs shifts in $\Delta M_s$ are **+8.68%** (BM-A) and **+8.41%** (BM-B), versus **+2.75%** at the approximate reference boundary (§5.2). The original thermal histories illustrate how the computed wall velocities, CP-violating transport and washout enter the prediction. The two friction prescriptions give $Y_B^{\rm fin}/Y_B^{\rm obs}=0.609$ and $0.868$ for BM-A, $0.277$ and $0.387$ for BM-B. Their spread is a sensitivity check. Neither example reaches the central target with our default sphaleron rate. At zero subtraction momentum the computed three-loop electron-EDM insertion alone exceeds the JILA limit for BM-A. For BM-B this one term is just below the limit. The full EDM remains undetermined (§5.3).

## 2. Model and conventions

In the Higgs basis let $\Phi_1,\Phi_2$ be weak doublets with the same SM charges. In the extended model only the complex SM singlet $\mathbb S$ carries dark $U(1)_X$ charge, taken as unity. There are no new chiral fermions. We impose $Z'_\mu\mapsto-Z'_\mu$, $\mathbb S\mapsto\mathbb S^*$ to forbid kinetic mixing. All tree-level couplings in the scalar potential are dimensionless. Write $X_i=\Phi_i^\dagger\Phi_i$, $Z=\Phi_1^\dagger\Phi_2$ and $X_S=|\mathbb S|^2$. Then
$$
\begin{aligned}
V_0 ={}& \tfrac12\lambda_1 X_1^2+\tfrac12\lambda_2 X_2^2+\lambda_3 X_1 X_2+\lambda_4 |Z|^2
+\left[\tfrac12\lambda_5 Z^2+(\lambda_6 X_1+\lambda_7 X_2)Z+\mathrm{h.c.}\right]\\
 &+\lambda_S X_S^2 + X_S\left(\lambda_{S1}X_1+\lambda_{S2}X_2
 -[\lambda_{S12}Z+\mathrm{h.c.}]\right).
\end{aligned}
$$
For the singlet-free model drop the second line and the dark gauge sector. The top interactions are
$$
-\mathcal L_Y\supset\bar Q_{3L}(y_t\widetilde\Phi_1+\rho_{tt}\widetilde\Phi_2)t_R+\mathrm{h.c.},\qquad
y_t=\sqrt{2}m_t/v.
$$
All other extra Yukawas, including $\rho_{ee}$, are set to zero at the input scale. We use neutral backgrounds $\sqrt{2}(\Phi_1^0,\Phi_2^0)=(\varphi_1,\varphi_2+i\varphi_3)$, so
$$
m_t(\varphi)=\frac{y_t\varphi_1+\rho_{tt}(\varphi_2-i\varphi_3)}{\sqrt{2}}.
$$
The transport source depends on the spatially varying phase of this mass. The thermal mixing coefficient is $c_{12}=(\lambda_6+\lambda_7+y_t\rho_{tt}^*)/4$. The extra Yukawa assumption defines the calculation at this scale. We do not claim that the zeros persist under general renormalization-group evolution.

[model.py](model.py) evaluates the one-loop effective potential with Parwani thermal resummation by default. The common inputs $(v,m_h,m_t,m_W,m_Z)$ in GeV are $(246.22,125.18,172.69,80.377,91.1876)$. In the extended model, radiative breaking gives $\langle\mathbb S\rangle=v_S/\sqrt2$ and generates
$$
(\mu_{11}^2,\mu_{22}^2,\mu_{12}^2)=\tfrac12 v_S^2(\lambda_{S1},\lambda_{S2},\lambda_{S12}).
$$
We freeze the singlet at its broken minimum during the electroweak step and estimate the induced displacement. In this effective theory the adjustable mixed quadratic term and finite quartic counterterms allow tadpole cancellation and alignment of the neutral effective-potential Hessian at $p^2=0$. Pole observables and amplitudes at nonzero momentum need not share this alignment.

## 3. Singlet-free grid and fixed-speed transport

### 3.1 Selection

Here all three quadratic parameters vanish. The Gildener–Weinberg mass relation used in `build_cc_g2hdm` is
$$
2m_{H^\pm}^4+m_{H_2}^4+m_{H_3}^4+6m_W^4+3m_Z^4-12m_t^4=8\pi^2v^2m_h^2 .
$$
With real $\lambda_5$ the heavy squared masses entering this relation are $v^2/2$ times $\lambda_3,\lambda_3+\lambda_4+\lambda_5,\lambda_3+\lambda_4-\lambda_5$, respectively. We solve for $\lambda_3$ at each splitting. At $\lambda_4=\lambda_5=0$ the result is $\lambda_3=4.8154$ and $\Lambda_{\rm GW}=257.6$ GeV. Starting from the flat-direction values $\lambda_1=\lambda_6=0$, the code iterates the tadpole conditions five times, then diagonalizes the one-loop neutral Hessian.

The Cartesian grid is
$$
\begin{aligned}
\lambda_2&\in\{0.5,1.0\},&\lambda_4=\lambda_5&\in\{0,-1,-1.5,-2,-2.5\},\\
\lambda_7&\in\{0,0.03,0.1,0.2,0.5,1\}\quad(\text{real}),&
|\rho_{tt}|&\in\{0.2,0.5\}.
\end{aligned}
$$
There is **one phase per input**. Set $\arg\rho_{tt}=\pi/4$ for $\lambda_4\ne0$ and $\lambda_7=0$ together, and $\pi/2$ otherwise. The $2\times5\times6\times2=120$ points are indexed in this order with $|\rho_{tt}|$ varying fastest. The three original cuts are unchanged.

1. Find the neutral eigenstate with largest overlap with $\varphi_1$ and require its squared overlap $\kappa_V^2\ge0.90$.
2. Require $\lambda_2>0$ and a positive sampled minimum of the doublet quartic. For $X_1=u$, $X_2=1-u$, $Z=r\sqrt{u(1-u)}e^{i\phi}$, the code samples 2,000 uniform triples in $[0,1]^2\times[0,2\pi)$ with NumPy seed 42 at each point. The flag `pass_bfb` denotes this numerical screen only. It does not certify boundedness in every direction or a global vacuum.
3. Require $|d_e^{\rm BZ}|<4.1\times10^{-30}\ e\,\mathrm{cm}$, the [JILA 2023 limit](https://arxiv.org/abs/2212.11841) applied to the included top-loop photon and $Z$ Barr–Zee terms in [edms.py](edms.py). For neutral eigenstates $H_i=R_{ij}\varphi_j$ the CP-odd top coupling in that convention is $-(\mathrm{Im}\,\rho_{tt} R_{i2}-\mathrm{Re}\,\rho_{tt} R_{i3})/y_t$ (one-based indices).

Of 120 points, 105 pass the overlap test, 106 pass the sampled quartic test and 23 pass the EDM test when counted separately. Exactly 23 pass all three. $B_s$ mixing is **not** an additional selection in this count. The largest $|\mathrm{Im}(\lambda_7\rho_{tt})|$ among the 23 is 0.015. That number does not bound the CP source. Under $\Phi_2\to e^{i\chi}\Phi_2$ the transformed couplings include $\rho_{tt}\to e^{i\chi}\rho_{tt}$ and $\lambda_5\to e^{-2i\chi}\lambda_5$. Thus $\mathrm{Im}(\lambda_5\rho_{tt}^2)$ is also invariant and can be nonzero when $\lambda_7=0$. The split, $\pi/4$ rows are essential.

**What the stability screen misses.** A direct check of the same polynomial gives a counterexample to interpreting the sampled minimum as a boundedness certificate. Set $\Phi_2=i t\Phi_1$ with $t=1/500$, so $X_2=t^2X_1$ and $Z=i t X_1$. Because $\lambda_4=\lambda_5$ and $\lambda_7$ is real,
$$
\frac{V_4}{X_1^2}=\frac{\lambda_1}{2}+\lambda_3 t^2+\frac{\lambda_2}{2}t^4-2t\,\mathrm{Im}\,\lambda_6 .
$$
For the 23 sets of **tadpole-adjusted** coefficients this ranges from $-1.2952\times10^{-4}$ to $-1.7869\times10^{-5}$. [verify.py](verify.py) evaluates both the unreduced and reduced expressions, with each value recorded in [scan.csv](scan.csv). This checks the polynomial actually sampled, which includes loop-sized shifts to $\lambda_1,\lambda_6$. It is distinct from the leading flat-direction potential and from a stability analysis of the full loop-corrected theory. We retain the original selection for the requested comparison and make no claim of physical vacuum stability for these 23 points.

### 3.2 Calculation for all survivors

[run_nogo_cc_g2hdm.py](run_nogo_cc_g2hdm.py) first screens the grid and then calls `eval_pure_point(..., run_ewbg=True)` for **every** survivor. We find $T_c$ on the $\varphi_1$ axis and use the one-dimensional $S_3/T\simeq140$ crossing (temperature root tolerance 0.1 GeV) as a proxy for $T_n$. We hold this radial profile fixed and solve for the two transverse fields with 65 initial nodes (`full_coupled=False`). Across all 23 survivors the bounce profile support lies strictly inside $-5.0<zT_n<12.7$.

The wall profile supplies $|m_t|$ and $\arg m_t$ to the transport calculation of §7.1 on the converged interval $-1000\le zT_n\le3000$ with Dirichlet boundary conditions $\mu_i=0$ at both endpoints, BVP tolerance $10^{-6}$ and 761 initial nodes: uniform spacing $\Delta(zT_n)=0.125$ across the wall core $[-20,30]$ joined smoothly to geometrically graded constant-field tails (160 nodes on $[-1000,-20]$ and 200 nodes on $[30,3000]$, adjacent step ratio $\le1.033$). We pass $T_n$ and **prescribed** speeds $0.10,0.30,0.55$ to the solver and retain signs. As an independent domain check, every survivor and speed is also solved on $[-20,30]$ with exact invariant-subspace asymptotic boundary conditions and the analytic symmetric-phase tail integral (§3.4); the two agree to $\le2.71\times10^{-8}$ across all 69 evaluations.

These are production estimates before any subsequent washout or entropy dilution. This scan does not compute percolation, wall dynamics, hydrodynamic heating or reheating for its 23 points. It cannot establish the final yield for a self-consistent history in this sector.

### 3.3 Signed yields

The last three columns are converged signed $Y_B/Y_B^{\rm obs}$ on $-1000\le zT_n\le3000$. Here $L=\lambda_4=\lambda_5$, $r=|\rho_{tt}|$, $\phi=\arg\rho_{tt}$ in degrees and $d=|d_e^{\rm BZ}|/(4.1\times10^{-30}\ e\,\mathrm{cm})$. The first index counts only survivors and the second counts all original inputs. [scan.csv](scan.csv) includes the unnormalized $Y_B$ as well. [nogo_cc_g2hdm.json](nogo_cc_g2hdm.json) records all 120 cut decisions, solver diagnostics and the per-point asymptotic-BC cross-checks.

| Pass | Grid | $\lambda_2$ | $L$ | $\lambda_7$ | $r$ | $\phi$ | $d$ | 0.10 | 0.30 | 0.55 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 0.5 | 0 | 0 | 0.2 | 90 | 0.0000 | 0 | 0 | 0 |
| 2 | 2 | 0.5 | 0 | 0 | 0.5 | 90 | 0.0000 | 0 | 0 | 0 |
| 3 | 3 | 0.5 | 0 | 0.03 | 0.2 | 90 | 0.3434 | -0.015502 | -0.002591 | +0.001095 |
| 4 | 4 | 0.5 | 0 | 0.03 | 0.5 | 90 | 0.8565 | -0.037104 | -0.005377 | +0.003225 |
| 5 | 13 | 0.5 | -1 | 0 | 0.2 | 45 | 0.1607 | +0.007614 | -0.022713 | -0.019865 |
| 6 | 14 | 0.5 | -1 | 0 | 0.5 | 45 | 0.9935 | +0.060546 | **-0.127857** | **-0.116618** |
| 7 | 15 | 0.5 | -1 | 0.03 | 0.2 | 90 | 0.4107 | -0.024169 | -0.008887 | -0.002216 |
| 8 | 25 | 0.5 | -1.5 | 0 | 0.2 | 45 | 0.2951 | +0.027257 | -0.035759 | -0.034351 |
| 9 | 27 | 0.5 | -1.5 | 0.03 | 0.2 | 90 | 0.4684 | -0.030515 | -0.013235 | -0.004440 |
| 10 | 37 | 0.5 | -2 | 0 | 0.2 | 45 | 0.5481 | **+0.099871** | -0.044794 | -0.056236 |
| 11 | 39 | 0.5 | -2 | 0.03 | 0.2 | 90 | 0.5782 | -0.040341 | -0.019410 | -0.007455 |
| 12 | 51 | 0.5 | -2.5 | 0.03 | 0.2 | 90 | 0.9546 | -0.065055 | -0.030847 | -0.011886 |
| 13 | 61 | 1.0 | 0 | 0 | 0.2 | 90 | 0.0000 | 0 | 0 | 0 |
| 14 | 62 | 1.0 | 0 | 0 | 0.5 | 90 | 0.0000 | 0 | 0 | 0 |
| 15 | 63 | 1.0 | 0 | 0.03 | 0.2 | 90 | 0.3439 | -0.013301 | -0.000980 | +0.001750 |
| 16 | 64 | 1.0 | 0 | 0.03 | 0.5 | 90 | 0.8579 | -0.031815 | -0.001577 | +0.004767 |
| 17 | 73 | 1.0 | -1 | 0 | 0.2 | 45 | 0.1621 | +0.005199 | -0.023897 | -0.019544 |
| 18 | 75 | 1.0 | -1 | 0.03 | 0.2 | 90 | 0.4120 | -0.022020 | -0.007055 | -0.001340 |
| 19 | 85 | 1.0 | -1.5 | 0 | 0.2 | 45 | 0.2981 | +0.023411 | -0.037788 | -0.033704 |
| 20 | 87 | 1.0 | -1.5 | 0.03 | 0.2 | 90 | 0.4706 | -0.028457 | -0.011238 | -0.003388 |
| 21 | 97 | 1.0 | -2 | 0 | 0.2 | 45 | 0.5550 | +0.095813 | -0.047693 | -0.054799 |
| 22 | 99 | 1.0 | -2 | 0.03 | 0.2 | 90 | 0.5824 | -0.038687 | -0.017233 | -0.006140 |
| 23 | 111 | 1.0 | -2.5 | 0.03 | 0.2 | 90 | 0.9685 | -0.068743 | -0.029474 | -0.010157 |

**Extrema on this grid.** Across the three speeds, the absolute maxima no longer occur at a single point:

* At $v_w=0.10$, the maximum magnitude occurs at **pass 10 (grid 37)**, $(\lambda_2,\lambda_4,\lambda_5,\lambda_7,\rho_{tt})=(0.5,-2,-2,0,0.2e^{i\pi/4})$, with signed yield $Y_B=+8.68879\times10^{-12}$ and signed ratio **+0.099871** ($|Y_B|/Y_B^{\rm obs}=0.099871$). At this speed pass 6 (grid 14) drops from the short-interval artifact $-0.256741$ to $+0.060546$ (fifth largest in magnitude, behind grids 37, 97, 111 and 51).
* At $v_w=0.30$ and $0.55$, the maxima remain at **pass 6 (grid 14)**, $(\lambda_2,\lambda_4,\lambda_5,\lambda_7,\rho_{tt})=(0.5,-1,-1,0,0.5e^{i\pi/4})$, with signed yields $(-1.11235,-1.01458)\times10^{-11}$ and signed ratios **-0.127857** and **-0.116618** ($|Y_B|/Y_B^{\rm obs}=0.127857$ and $0.116618$). The overall grid maximum across all 69 converged evaluations is **0.127857** at $v_w=0.30$ (grid 14).
* Restricted to fixed mass splittings $L=0,-1,-1.5,-2,-2.5$, the largest magnitudes across all three speeds are 0.037104 (pass 4, $v_w=0.10$, signed $-0.037104$), 0.127857 (pass 6, $v_w=0.30$, signed $-0.127857$), 0.037788 (pass 19, $v_w=0.30$, signed $-0.037788$), 0.099871 (pass 10, $v_w=0.10$, signed $+0.099871$) and 0.068743 (pass 23, $v_w=0.10$, signed $-0.068743$).

At grid 14, $\mathrm{Im}(\lambda_5\rho_{tt}^2)=-0.25$, $\kappa_V^2=0.99984$, the sampled minimum is 0.002374 and $d_e^{\rm BZ}=-4.0733\times10^{-30}\ e\,\mathrm{cm}$ ($d=0.99350$; changing only $\lambda_2$ to 1 gives $d=1.00223$ at grid 74, just outside the cut). For orientation, evaluating the §5.2 formula at grid 14 with $m_{H^\pm}=v\sqrt{\lambda_3/2}=398.42$ GeV gives a +7.49% shift in $\Delta M_s$, above the cited reference. At grid 37, $\mathrm{Im}(\lambda_5\rho_{tt}^2)=-0.08$, $\kappa_V^2=0.99986$, the sampled minimum is 0.002998, $d_e^{\rm BZ}=-2.2472\times10^{-30}\ e\,\mathrm{cm}$ ($d=0.54810$), and with $m_{H^\pm}=408.05$ GeV and $|\rho_{tt}|=0.2$ the §5.2 formula gives +1.12%. These diagnostics leave the original selection unchanged.

The nine named comparisons in `ewbg_benchmarks` are kept separate and are re-evaluated on the same converged interval. In particular, `BM_cust_m2p0_l7_0p02` has $\lambda_2=0.8$, $\lambda_7=0.02$ and lies outside this grid; its short-interval value ($0.034$) was previously mistaken for a grid extremum.

All 23 transverse solves and 69 transport solves report success. Supplying the exact analytical Jacobian for the linear transport ODE in [transport.py](transport.py) reproduces the unvectorized original solver to $<4\times10^{-12}$ on identical inputs while allowing long-domain runs and full convergence checks. The maximum $|K/(-3P)-1|$ for the 1D profiles is $1.26\times10^{-4}$, where $K$ and $P$ are the integrated gradient and potential terms of $S_3$. The largest absolute endpoint residual for the transport boundary conditions is $4.51\times10^{-25}$, and the largest absolute difference between $[-1000,3000]$ Dirichlet BCs and exact infinite-domain asymptotic BCs across all 69 evaluations is $2.71\times10^{-8}$. The four rows with $L=\lambda_7=0$ give zero at all three speeds, as expected when the phase can be removed.

**Limit of the transport approximation.** For $h(r)=\sqrt{\sum_i\varphi_i^2}$ we estimate $L_w=h(0)/(2|h'(r_{1/2})|)$ at the grid point nearest $h(0)/2$. Across the 23 rows $L_wT_n$ ranges from 1.95 to 2.03 (1.98 at grid 14, 1.96 at grid 37). The gradient expansion used for the semiclassical source assumes $L_wT\gg1$ [van de Vis, de Vries and Postma, Eq. (3.1)](https://arxiv.org/pdf/2508.09989#page=22). The profiles provide little scale separation. Even an accurate numerical solution of the transport equations can therefore have a large modeling error.

### 3.4 Transport domain convergence and resolution at grids 14 and 37

Outside the bounce-profile support ($-5.0<zT_n<12.7$), the fields are constant and the 8-ODE system reduces to homogeneous constant-coefficient linear equations $U'(\zeta)=M_{\pm\infty}U(\zeta)$. The eigenvalues of $M_{\pm\infty}$ explain why short intervals fail, particularly at $v_w=0.10$:

* In the **symmetric phase** ($\zeta\to+\infty$), $M_{+\infty}$ has four negative eigenvalues, one exact zero mode (conserved hypercharge combination with $\mu_{B_L}=0$) and three positive eigenvalues. The longest symmetric-phase decay lengths $\ell_{\rm sym}=-1/\lambda_{-1}$ are **157.29** ($v_w=0.10$), **49.19** ($v_w=0.30$) and **19.87** ($v_w=0.55$). Imposing $\mu_i(z_{\max})=0$ on a short interval truncates the symmetric-phase diffusion tail and excites the $\lambda=0$ mode.
* In the **broken phase** ($\zeta\to-\infty$), $M_{-\infty}$ has four positive (decaying) and four negative (growing) eigenvalues. At grid 14 ($m_t(0)/T_n=2.046$, $m_W(0)/T_n=0.954$), the slowest decaying lengths $\ell_{\rm brk}=1/\lambda_{+1}$ are **60.01, 105.53 and 172.22**, while the round-trip attenuation lengths $1/(\lambda_{+1}+|\lambda_{-1}|)$ governing reflections from an artificial boundary at $z_{\min}$ back to the wall are **20.53, 19.77 and 13.67** at $v_w=0.10,0.30,0.55$ (and nearly identical at grid 37: 20.52, 19.74 and 13.65).

Thus $z_{\min}T_n=-50$ or $-80$ still leaves $O(2\%\text{–}9\%)$ broken-phase boundary reflections at $v_w=0.10$, and $z_{\max}T_n=500$ leaves $e^{-500/157.3}\approx4\%$ symmetric-phase tail truncation. At $zT_n\in[-1000,3000]$ both boundary effects fall below $10^{-8}$.

[scan_sensitivity.py](scan_sensitivity.py) tests domain convergence, mesh grading, exact asymptotic boundary conditions, solver tolerance, wall-mesh spacing and radial profile sampling at both grid 14 ($T_n=76.7341$ GeV) and grid 37 ($T_n=76.7689$ GeV). The exact asymptotic-BC test projects out the four growing broken-phase modes at $\zeta=-20$ and the four non-decaying symmetric-phase modes ($\lambda\ge0$) at $\zeta=30$, then adds the exact analytic tail integral $\int_{30}^{\infty}\mu_{B_L}(\zeta)e^{-\gamma_{\rm damp}\zeta}\,d\zeta$ from the eigen-decomposition of $M_{+\infty}$. Each of the last three columns is signed $Y_B/Y_B^{\rm obs}$; [scan_sensitivity.json](scan_sensitivity.json) records all eigenvalues and solver diagnostics.

**Grid 14 (pass 6, maximizer at $v_w=0.30$ and $0.55$):**

| Test | $n_r$ | $zT_n$ interval | $n_z$ | Tolerance | 0.10 | 0.30 | 0.55 |
|---|---:|:---:|---:|---:|---:|---:|---:|
| Original short | 65 | $[-30,50]$ | 320 | $10^{-4}$ | -0.256741 | -0.166046 | -0.116069 |
| Short, finer mesh | 65 | $[-30,50]$ | 641 | $10^{-6}$ | -0.255225 | -0.164745 | -0.115321 |
| Review $[-50,500]$ | 65 | $[-50,500]$ | 761 | $10^{-6}$ | +0.021332 | -0.130287 | -0.116671 |
| Review $[-80,500]$ | 65 | $[-80,500]$ | 761 | $10^{-6}$ | +0.050999 | -0.128080 | -0.116622 |
| Extended broken | 65 | $[-150,500]$ | 761 | $10^{-6}$ | +0.059339 | -0.127853 | -0.116618 |
| Medium domain | 65 | $[-300,1000]$ | 761 | $10^{-6}$ | +0.060502 | -0.127857 | -0.116618 |
| Long domain (stretched) | 65 | $[-500,1500]$ | 761 | $10^{-6}$ | +0.060544 | -0.127857 | -0.116618 |
| Long domain (uniform) | 65 | $[-500,1500]$ | 16001 | $10^{-6}$ | +0.060544 | -0.127857 | -0.116618 |
| Production (stretched) | 65 | $[-1000,3000]$ | 761 | $10^{-6}$ | **+0.060546** | **-0.127857** | **-0.116618** |
| Longest domain | 65 | $[-1500,4000]$ | 761 | $10^{-6}$ | +0.060546 | -0.127857 | -0.116618 |
| Exact asymptotic BCs | 65 | $[-20,30]$ | 401 | $10^{-6}$ | +0.060546 | -0.127857 | -0.116618 |
| Tighter tolerance | 65 | $[-1000,3000]$ | 761 | $10^{-7}$ | +0.060537 | -0.127516 | -0.116532 |
| Finer wall mesh ($\Delta=0.0625$) | 65 | $[-1000,3000]$ | 1161 | $10^{-6}$ | +0.061862 | -0.127321 | -0.116530 |
| Finer radial mesh | 129 | $[-1000,3000]$ | 761 | $10^{-6}$ | +0.061599 | -0.127550 | -0.116778 |
| Finer radial + wall | 129 | $[-1000,3000]$ | 1161 | $10^{-6}$ | +0.062408 | -0.127019 | -0.116572 |

**Grid 37 (pass 10, maximizer at $v_w=0.10$):**

| Test | $n_r$ | $zT_n$ interval | $n_z$ | Tolerance | 0.10 | 0.30 | 0.55 |
|---|---:|:---:|---:|---:|---:|---:|---:|
| Original short | 65 | $[-30,50]$ | 320 | $10^{-4}$ | -0.118161 | -0.072584 | -0.056299 |
| Short, finer mesh | 65 | $[-30,50]$ | 641 | $10^{-6}$ | -0.117271 | -0.071684 | -0.055686 |
| Review $[-50,500]$ | 65 | $[-50,500]$ | 761 | $10^{-6}$ | +0.072506 | -0.046553 | -0.056271 |
| Review $[-80,500]$ | 65 | $[-80,500]$ | 761 | $10^{-6}$ | +0.093276 | -0.044958 | -0.056238 |
| Extended broken | 65 | $[-150,500]$ | 761 | $10^{-6}$ | +0.099103 | -0.044792 | -0.056236 |
| Medium domain | 65 | $[-300,1000]$ | 761 | $10^{-6}$ | +0.099844 | -0.044794 | -0.056236 |
| Long domain (stretched) | 65 | $[-500,1500]$ | 761 | $10^{-6}$ | +0.099870 | -0.044794 | -0.056236 |
| Long domain (uniform) | 65 | $[-500,1500]$ | 16001 | $10^{-6}$ | +0.099870 | -0.044794 | -0.056236 |
| Production (stretched) | 65 | $[-1000,3000]$ | 761 | $10^{-6}$ | **+0.099871** | **-0.044794** | **-0.056236** |
| Longest domain | 65 | $[-1500,4000]$ | 761 | $10^{-6}$ | +0.099871 | -0.044794 | -0.056236 |
| Exact asymptotic BCs | 65 | $[-20,30]$ | 401 | $10^{-6}$ | +0.099871 | -0.044794 | -0.056236 |
| Tighter tolerance | 65 | $[-1000,3000]$ | 761 | $10^{-7}$ | +0.099871 | -0.044793 | -0.056238 |
| Finer wall mesh ($\Delta=0.0625$) | 65 | $[-1000,3000]$ | 1161 | $10^{-6}$ | +0.100442 | -0.044448 | -0.056166 |
| Finer radial mesh | 129 | $[-1000,3000]$ | 761 | $10^{-6}$ | +0.100855 | -0.044444 | -0.056299 |
| Finer radial + wall | 129 | $[-1000,3000]$ | 1161 | $10^{-6}$ | +0.101230 | -0.044117 | -0.056139 |

At both points, extending from $[-1000,3000]$ to $[-1500,4000]$ leaves all six decimal places unchanged (differences $<6\times10^{-9}$), the stretched grid on $[-500,1500]$ matches the 16,001-node uniform grid at the same $\Delta(zT_n)=0.125$ to $3\times10^{-8}$, and the $[-1000,3000]$ Dirichlet solutions match the exact infinite-domain asymptotic-BC solutions to $\le2.7\times10^{-8}$. Physically, on the $\lambda_7=0,\ \phi=45^\circ$ branch (including grids 14 and 37), $\mu_{B_L}(\zeta)$ changes sign ahead of the wall—negative near the wall ($0<\zeta\lesssim20$) and positive in a broad intermediate diffusion lobe ($20\lesssim\zeta\lesssim150$) before decaying over $\ell_{\rm sym}=157.3$—so imposing $\mu_i(50)=0$ truncated the positive lobe and caused the large artificial negative yield at $v_w=0.10$.

![Domain convergence and asymptotic-BC residual at grids 14 and 37](fig_convergence.png)

With domain truncation eliminated, [scan_sensitivity.json](scan_sensitivity.json) separates the remaining discretization and profile-modeling sensitivities on $[-1000,3000]$:

* **Wall and radial discretization:** halving the wall spacing to $\Delta(zT_n)=0.0625$ and doubling the radial bounce mesh to $n_r=129$ shifts the converged ratios by at most 3.1% at grid 14 ($+0.060546$ to $+0.062408$ at $v_w=0.10$; $-0.127857$ to $-0.127019$ at $0.30$; $-0.116618$ to $-0.116572$ at $0.55$) and 1.5% at grid 37 ($+0.099871$ to $+0.101230$ at $0.10$). Doubling the CK coefficient quadrature resolution (`_NW=128, _NY=80, nx=100`) shifts grid 14 by $\le0.24\%$.
* **Nucleation proxy and phase cutoff:** tightening the $S_3/T=140$ root tolerance from $0.1$ to $10^{-4}$ GeV shifts $T_n$ by $\le0.01$ GeV and changes the ratios by $\le0.15\%$ at both points (`tight_Tn`). Lowering the phase-freeze threshold from $2\%$ to $1\%$ of $h_0$ shifts the ratios by $-2.9\%,+0.5\%,-0.02\%$ at grid 14 and $-1.1\%,+0.9\%,0.0\%$ at grid 37 (`phase_cutoff_0p01`), because the source is weighted by $|m_t|^2\propto h^2$ in the outer tail.
* **Full three-field bounce relaxation:** solving the fully coupled 3-field bounce (`full_coupled=True`, $n_r=80$) leaves grid 37 almost unchanged ($+0.099836,-0.044880,-0.056256$; $\le0.19\%$), and shifts grid 14 to $+0.050423,-0.132430,-0.116971$ ($-16.7\%,+3.6\%,+0.3\%$), preserving the maximizer at every speed. All of these shifts remain smaller than the WKB gradient-expansion uncertainty expected at $L_wT_n\approx2$.

## 4. Extended model, first transition

Both illustrations use $v_S=3500$ GeV, $g_X=1$ and a Coleman–Weinberg minimum in the singlet direction. The gauge-dominated Gildener–Weinberg prescription gives $\mu=m_{Z'}e^{-1/6}=2962.7$ GeV, $\lambda_S(\mu)=0$, $m_{Z'}=g_Xv_S=3500$ GeV and $m_{h_s}=\sqrt{3g_X^4/(8\pi^2)}v_S=682.2$ GeV. We treat this step as one-dimensional and use an assumed speed 0.95 for its percolation integral. Baryogenesis takes place in the subsequent electroweak step in this calculation.

In [bounce.py](bounce.py) the rate ansatz is $\Gamma=T^4[S_3/(2\pi T)]^{3/2} e^{-S_3/T}$ and $H^2=8\pi e_s/(3M_{\rm Pl}^2)$ in the symmetric phase. The subscripts $s,b$ denote the two phases of the step under study. For the adiabatic cooling law $\dot T=-HT$ and a constant expansion speed, the fraction of the old phase is $e^{-I}$ with
$$
I(T)=\frac{4\pi}{3}\int_T^{T_{\rm top}} \frac{dT'\,\Gamma(T')}{T'^4 H(T')}
\left[\int_T^{T'} \frac{v_w\,dT''}{H(T'')}\right]^3 .
$$
The upper limit is the top of the action table capped at $0.999T_c$. We locate nucleation by $\Gamma/H^4=1$, percolation near $I=0.34$ and quote $T_e$ at $I=1$. Decreasing physical false-vacuum volume near percolation requires $3+T\,dI/dT<0$, used as a local completion diagnostic. Instantaneous energy conservation gives $e_b(T_{\rm reh})=e_s(T_p)$ and $D=s_b(T_{\rm reh})/s_s(T_p)$.

| First step | Value |
|---|---:|
| $T_c,T_n,T_p,T_e$ (GeV) | 1112.6, 515.2, 466.5, 463.0 |
| $S_3/T$ at $T_n,T_p$ | 144.0, 128.7 |
| $K/(-3P)$ for the radial bounce at $T_p$ | 1.0001 |
| $I(T_p)$ and $3+T_p I'(T_p)$ | 0.3400, −47.11 |
| $\alpha(T_p),\ \beta/H$ | 0.2002, 135.8 |
| $T_{\rm reh}$ (GeV), $D_1$ | 491.1, 1.140 |

The estimated $\Phi_1$ curvature at this stage is positive for BM-A ($2.31\times10^5\ \mathrm{GeV}^2$). The reheating temperature exceeds both electroweak critical temperatures below. We apply no $D_1$ dilution to baryon number produced later. Ancillary dark-sector estimates remain in [results_main.json](results_main.json) under `constraints.dark_u1x` and play no role in the flavor test or the baryon yield.

## 5. Extended model, spectrum and constraints

### 5.1 Two excluded examples

We retain the original parameter sets for reproducibility. Both have $M=0$, $\lambda_2=0.8$, $\lambda_4=\lambda_5=0$, $\rho_{tt}=-0.5i$ and $\mu=m_\Phi$. The input $M$ specifies the tree-level doublet mass contribution before the finite effective-potential counterterms. The charged-Higgs mass used in the flavor calculation is the input $m_\Phi$. The nonzero neutral mass splitting in the table comes from the one-loop Hessian.

| Quantity | BM-A | BM-B |
|---|---:|---:|
| $m_\Phi$ (GeV) | 350 | 360 |
| $\lambda_7$ | 1.00 | 0.44 |
| $\lambda_1^{\rm eff},\ \lambda_3$ | 0.2138, 4.041 | 0.2120, 4.276 |
| $10^4(\lambda_{S1}^{\rm eff},\lambda_{S2}^{\rm eff})$ | −4.30, 10.32 | −3.08, 11.53 |
| $10^4\lambda_{S12}^{\rm eff}$ | $-3.80+0.92i$ | $-1.77+0.92i$ |
| Neutral masses (GeV) | 125.18, 350.00, 351.14 | 125.18, 360.00, 361.15 |
| $\delta s/v_S$ at electroweak minimum | $2.8\times10^{-5}$ | $2\times10^{-5}$ |
| $\kappa_V,\kappa_t,\kappa_b,\kappa_\tau$ | $\simeq1$ | $\simeq1$ |
| $\kappa_\gamma,\ \kappa_3$ | 0.9478, 1.450 | 0.9478, 1.514 |
| Maximum absolute scattering eigenvalue | 11.15 | 10.43 |
| Scale at which the running quartic reaches $4\pi$ (TeV) | 6.55 | 7.76 |

The effective-potential counterterms use a Goldstone infrared regulator $m_{\rm IR}=m_h$. The coupling modifiers and the numerical stability, scattering and running diagnostics in [pheno_rge.py](pheno_rge.py) and [model.py](model.py) are limited checks. Near-alignment of the light neutral scalar leaves charged-Higgs boxes active.

### 5.2 Charged-Higgs contribution to $B_s$ mixing

**BM-A and BM-B are excluded under the $\Delta M_{B_s}$ constraint used in the discussion of [Nhi and Senaha, Fig. 5](https://arxiv.org/html/2509.14708v1#S3.F5).** We keep the two thermal calculations as illustrations. They do not provide phenomenologically allowed examples.

The charged interaction contains $H^+\bar t_R\rho_{tt}^{*}V_{tq}q_L$ for $q=s,b$ up to an overall sign. Each charged-Higgs propagator pairs $\rho_{tt}$ with its conjugate. With the other extra Yukawas set to zero and neglecting light-quark masses, the boxes multiply the SM left-handed operator $(\bar s_L\gamma_\mu b_L)^2$ with the same CKM factor $(V_{ts}^* V_{tb})^2$. Hence the phase $-\pi/2$ does not protect either point. Neither the singlet nor the dark gauge boson has a direct quark coupling to supply a competing box at this order. In particular, $\rho_{bb}=0$ does **not** switch off charged-Higgs flavor effects. The charged-Higgs contribution to the radiative decay also contains a term proportional to $|\rho_{tt}|^2$, as can be seen in [Iguro and Tobe, Eq. (C12)](https://arxiv.org/pdf/1708.06176#page=58). We withdraw the earlier assertion about $B\to X_s\gamma$ and do not apply a separate radiative-decay or direct-search fit here.

For $\Delta M_s\simeq 2|M_{12}^s|$, take the top-dominated leading-order (LO) ratio, treating short-distance running below the common matching scale as common to the three terms. CKM and hadronic factors then cancel. In the notation of [Modak and Oda, Eqs. (47)–(50)](https://arxiv.org/pdf/2007.08141#page=7), set $w=m_t^2/m_W^2$, $h=m_t^2/m_{H^\pm}^2$, $x=w/h$, $\xi=|\rho_{tt}|/y_t$, $y_t=\sqrt{2}m_t/v$. The functions used by [bs_mixing.py](bs_mixing.py) are
$$
\begin{aligned}
F_{WW}&=1+\frac{9(1-w)-6}{(1-w)^2}-\frac{6w^2\ln w}{(1-w)^3},\\
F_{WH}&=h\left[\frac{(2x-8)\ln h}{(1-x)(1-h)^2}
+\frac{6x\ln w}{(1-x)(1-w)^2}-\frac{8-2w}{(1-w)(1-h)}\right],\\
F_{HH}&=h\left[\frac{1+h}{(1-h)^2}+\frac{2h\ln h}{(1-h)^3}\right],\\
R_s&=\frac{\Delta M_s}{\Delta M_s^{\rm SM}}
=\left|1+\frac{\xi^2 F_{WH}+\xi^4 F_{HH}}{F_{WW}}\right|.
\end{aligned}
$$
$F_{WH}$ already includes the two orderings of the mixed box. Using $(m_t,m_W,v)=(172.69,80.377,246.22)$ GeV as in the model gives $y_t=0.99188$ and $F_{WW}=2.18794$. All percentage shifts below are relative to the SM. The reference uses the approximate phase-independent boundary $|\rho_{tt}|\simeq0.30$ at $382$ GeV quoted with Fig. 5.

| Point | $m_{H^\pm}$ (GeV) | $\lvert\rho_{tt}\rvert$ | $WH$ | $HH$ | $R_s-1$ | $R_s$ |
|---|---:|---:|---:|---:|---:|---:|
| Fig. 5 reference | 382 | 0.30 | +2.6974% | +0.0480% | +2.7454% | 1.02745 |
| BM-A | 350 | 0.50 | +8.2587% | +0.4195% | **+8.6782%** | **1.08678** |
| BM-B | 360 | 0.50 | +8.0065% | +0.4031% | **+8.4096%** | **1.08410** |

One can check the mass dependence without extrapolating a constant limit on $|\rho_{tt}|$. Put $A=(1-u)/w$, $B=(1-u)/h$. Integrating the following rational functions on $0\le u\le1$ by partial fractions gives $F_{WW}, F_{WH}, F_{HH}$, respectively,
$$
\frac{u^2+8uA+4A^2}{(u+A)^2},\qquad
\frac{2u(u+4A)}{(u+A)(u+B)},\qquad
\frac{u^2}{(u+B)^2}.
$$
Both new terms are positive and increase as $m_{H^\pm}$ decreases. Composite Simpson integration with 4,096 panels agrees with the three closed forms to $10^{-10}$ in absolute value at all three masses. The shifts exceed the reference shift by factors of 3.16 and 3.06. Equating the shift to the reference gives indicative $|\rho_{tt}|$ boundaries of about 0.286 and 0.290, far below 0.50. Substituting $m_t=163$ GeV in both the loops and $y_t$ as a sensitivity test gives +9.10% and +8.81% against +2.87%. The Fig. 5 comparison is approximate. Its precision is limited by the quoted boundary and LO matching, including the top-mass convention and omitted differential QCD corrections. We infer no new confidence level.

For an absolute scale, multiplying the SM estimate $18.23\pm0.63\ \mathrm{ps}^{-1}$ from [Albrecht et al., Eq. (31) of the preprint](https://arxiv.org/pdf/2402.04224v1#page=13) by $R_s$ gives $19.81\pm0.68$ and $19.76\pm0.68\ \mathrm{ps}^{-1}$ (SM input error alone). [HFLAV, Eq. (66)](https://arxiv.org/pdf/2411.18639#page=49) quotes $17.766\pm0.004\pm0.004\ \mathrm{ps}^{-1}$. This comparison illustrates the dependence on the SM prediction. The small experimental error alone cannot set the allowed shift. The exclusion above uses the cited Fig. 5 prescription. [bs_mixing.json](bs_mixing.json) gives the inputs, separate boxes, quadrature checks and mass variation.

### 5.3 Selected EDM contributions

[edms.py](edms.py) implements the neutral top-loop Barr–Zee terms, top (chromo-)EDM estimates following [Aiko et al.](https://arxiv.org/abs/2504.07705), and the three-loop contribution obtained by inserting the mixed self-energy $\widehat\Pi^{\lambda_7}_{12,13}(-Q^2)$ into the top-loop Barr–Zee graph. The last calculation uses the finite difference $B_0(-Q^2)-B_0(0)$ for zero-momentum alignment and integrates over Euclidean $Q^2$. We quote magnitudes in $e\,\mathrm{cm}$.

| Contribution | BM-A | BM-B |
|---|---:|---:|
| $d_n$ from the two-loop top chromo-EDM | $1.12\times10^{-28}$ | $4.84\times10^{-29}$ |
| $d_p$ from the same source | $1.60\times10^{-28}$ | $6.90\times10^{-29}$ |
| $d_e^{\rm top}(m_Z)$ | $6.72\times10^{-31}$ | $3.02\times10^{-31}$ |
| Three-loop $d_e$ insertion, photon | $9.04\times10^{-30}$ | $3.91\times10^{-30}$ |
| Same insertion with estimated $Z$ correction | $9.25\times10^{-30}$ | $4.01\times10^{-30}$ |

For BM-A the photon insertion alone is 2.20 times the electron-EDM limit. For BM-B it is 0.95 times the limit, or 0.98 including the estimated $Z$ correction. The table lists **separate contributions**. A prediction for the total requires additional diagrams. In particular, other three-loop vertices and triangle graphs are missing. The finite subtraction scan in `run_all.py` illustrates sensitivity to the alignment condition. Changing that condition does not establish compliance at fixed physical inputs and cannot remove the mixing exclusion. As in the original estimates, a Peccei–Quinn mechanism is assumed for the strong-CP shift.

## 6. Electroweak transition and wall velocity in the two excluded examples

### 6.1 Thermal history

[run_all.py](run_all.py) tabulates the action by shooting on the $\varphi_1$ axis and applies the criteria in §4. A first temperature table (16 trial temperatures) determines the nucleation temperature used for hydrodynamics. The calculation then repeats the history with 14 trial temperatures and the computed $tWZ$ speed held constant in the percolation integral. The second table gives the temperatures below. The first and second estimates of $T_n$ are 98.1668 and 98.1682 GeV for BM-A, and 94.1940 and 94.1921 GeV for BM-B. The earlier value is recorded as `Tn_used_for_hydro_GeV` in each `step2_history`. At $T_p$ we solve the coupled three-field boundary-value problem
$$
\varphi_i''+\frac{2}{r}\varphi_i'=\partial_i V_{\rm eff},\quad
\varphi_i'(0)=0,\quad\varphi_i(\infty)=0
$$
and use the resulting **profile** for transport. The coupled action is a diagnostic at that temperature. The nucleation and percolation integrals still use the one-dimensional action.

| Electroweak step | BM-A | BM-B |
|---|---:|---:|
| $T_c,T_n,T_p,T_e$ (GeV) | 104.99, 98.17, 97.17, 97.13 | 102.74, 94.19, 92.98, 92.92 |
| $S_3/T$ at $T_n,T_p$ (interpolated 1D) | 150.8, 122.3 | 151.0, 123.5 |
| $I(T_p)$, $3+T_p I'(T_p)$ | 0.362, −1061 | 0.341, −748 |
| $\alpha(T_p),\ \beta/H$ | 0.0175, 2220 | 0.0207, 1803 |
| $T_{\rm reh}$ (GeV), $D_2$ | 98.53, 1.0029 | 94.45, 1.0043 |
| $v_n/T_n,v_p/T_p,v_{\rm reh}/T_{\rm reh}$ | 2.16, 2.20, 2.14 | 2.32, 2.37, 2.31 |
| $S_3/T$ at $T_p$ (direct 1D, coupled) | 123.08, 105.94 | 123.31, 120.01 |
| Coupled $K/(-3P)$ | 0.9998 | 0.9999 |
| $L_w T_p,\ \Delta\theta$ (rad for phase) | 3.083, −0.1156 | 2.654, −0.0489 |

The 0.01 GeV temperature root tolerance and steep slope of $I(T)$ leave a visible residual relative to 0.34, especially for BM-A. Both local volume derivatives indicate shrinking false-vacuum volume. The difference between direct and interpolated 1D actions and the larger reduction of the action when transverse fields relax limit the accuracy of these histories.

![First transition, electroweak action and coupled profile for the excluded BM-A](fig_phase_transition.png)

### 6.2 Hydrodynamics

[wall_velocity.py](wall_velocity.py) interpolates the phase pressures and matches the energy and momentum fluxes $w\gamma^2 v$ and $w\gamma^2 v^2+p$ across the wall and shock, where $w$ denotes enthalpy density here. The local thermal equilibrium (LTE) estimate imposes continuity of entropy flux. The other two estimates solve pressure and gradient moments on a tanh ansatz using [Laurent and Cline](https://arxiv.org/abs/2204.13120) and the hydrodynamic treatment of [Ai, Laurent and van de Vis](https://arxiv.org/abs/2303.10171). The `twz` estimate uses the top, $W$ and $Z$. The `twzphi` variant includes a Boltzmann-weighted heavy-scalar term using the same friction fit. The latter is a modeling assumption. The velocity $v_w$ refers to the far plasma, while $v_+$ is the incoming speed in the wall frame immediately ahead of the wall.

| Example | Closure | Branch | $v_w$ | $T_+$ (GeV) | $v_+$ | $T_-$ (GeV) | $v_-$ |
|---|---|---|---:|---:|---:|---:|---:|
| BM-A | LTE | hybrid | 0.5924 | 106.84 | 0.4851 | 100.64 | 0.5670 |
| BM-A | `twz` | hybrid | 0.5975 | 107.23 | 0.4864 | 101.12 | 0.5668 |
| BM-A | `twzphi` | deflagration | 0.4304 | 100.12 | 0.3967 | 98.23 | 0.4304 |
| BM-B | LTE | hybrid | 0.6127 | 104.63 | 0.4824 | 98.37 | 0.5672 |
| BM-B | `twz` | hybrid | 0.6148 | 104.80 | 0.4830 | 98.59 | 0.5671 |
| BM-B | `twzphi` | deflagration | 0.4320 | 96.37 | 0.3927 | 94.19 | 0.4320 |

Only `twz` sets the expansion speed in the final percolation calculation. The other closures vary the local state used in transport on the same history. A collisionless reflection and transmission calculation gives $P_{\rm coll}^{tWZ}/T_n^4=0.579,0.716$ at the two `twz` solutions, compared with the fitted $P_{\rm out}/T_n^4=0.0261,0.0362$. The collisionless values are diagnostic. They do not establish a rigorous interval for physical wall speeds or rule out runaway by themselves.

## 7. CP-violating transport and washout

### 7.1 Production

[transport.py](transport.py) solves the two-moment WKB transport system of [Cline and Kainulainen](https://arxiv.org/abs/2001.00568) for the chemical potentials and velocity moments of $t_L,b_L,t_R$ and the Higgs. The broken phase is at $z<0$. We subtract the singular part of the angular integrals at the zero of $p_z$ and integrate that part analytically. The source terms use derivatives of $|m_t|^2\theta'$ and $|m_t|^2$, with $\theta=\arg m_t(z)$. We unwrap the phase and hold it fixed once the Higgs magnitude drops below 2% of its central value. In the profile tables $\Delta\theta$ is the central value minus this outer value. We leave `sign_flip_positive=False`.

With $\zeta=zT$, $\gamma=(1-v^2)^{-1/2}$, dimensionless left-handed chemical potential $\mu_{B_L}$ and $q=\Gamma_{\rm sph,s}/T^4$, the normalization implemented in the code is
$$
Y_B^{\rm init}=\frac{405\,q}{4\pi^2 v\gamma\,g_*}
\int d\zeta\,\mu_{B_L}(\zeta) f_{\rm sph}(\zeta)
\exp\!\left[-\frac{45q\max(\zeta,0)}{4v\gamma}\right].
$$
Here $f_{\rm sph}=\min(1,2.4\exp[-40\,|\varphi|/T]/q)$, $q=13.9\,\alpha_W^5$, $\alpha_W=0.6529^2/(4\pi)$, $g_*=110.75$. Section 3 uses $(T_n,v_w)$ for its proxy calculation. For the extended examples we use $(T_+,v_+)$ on the radial profile of §6.1 centered at the wall midpoint. This approximates a moving wall by a translated critical bubble. We also record a speed sensitivity using $(T_+,v_w)$.

### 7.2 After reheating

For the extended examples, [pheno_rge.py](pheno_rge.py) estimates the broken-phase rate using the perturbative prescription discussed in [van de Vis, de Vries and Postma](https://arxiv.org/abs/2508.09989), with sphaleron energy $E_{\rm sph}=4\pi Bv(T)/g$, $B\simeq1.957$ and determinant factor 0.3. Integrating $\mathcal R_b=(45/4)\Gamma_{\rm sph,b}/T^3$ on the cooling trajectory gives
$$
I_{\rm wash}=\int_{\max(20\,\mathrm{GeV},T_{\rm reh}/4)}^{T_{\rm reh}}
\frac{dT}{T}\frac{\mathcal R_b(T)}{H(T)},\qquad
Y_B^{\rm fin}=Y_B^{\rm init}\,e^{-I_{\rm wash}}/D_2.
$$
The integral uses radiation domination with $g_*=106.75$. BM-A and BM-B give $E_{\rm sph}/T_{\rm reh}=80.75,87.00$ and $I_{\rm wash}=8.39\times10^{-15},2.89\times10^{-17}$, respectively. Thus dilution dominates the small correction in this prescription. This is a perturbative estimate. The auxiliary quartic estimate in the code, clipped at $-0.1$, does not provide a matched three-dimensional effective theory or a nonperturbative washout check.

All entries below are signed ratios to $8.7\times10^{-11}$. Both examples are excluded by §5.2.

| Example | Closure | Initial at $v_+$ | Final at $v_+$ | Final using $v_w$ |
|---|---|---:|---:|---:|
| BM-A | LTE | 0.6165 | 0.6147 | 0.3802 |
| BM-A | `twz` | 0.6106 | 0.6088 | 0.3670 |
| BM-A | `twzphi` | 0.8706 | 0.8681 | 0.7919 |
| BM-B | LTE | 0.2795 | 0.2783 | 0.1565 |
| BM-B | `twz` | 0.2784 | 0.2772 | 0.1539 |
| BM-B | `twzphi` | 0.3888 | 0.3871 | 0.3509 |

The field `YB_ck20_at_vp` in the archive uses $q=10^{-6}$, $g_*=106.75$ before final washout and dilution as a normalization comparison. We use the default prescription above for all reported maxima and final yields. The following figure retains the archived $[-30,50]$ speed scan with $T_+$ fixed at the BM-A `twz` value; points on that curve are not separate thermal histories. As checked in §8 and [scan_sensitivity.json](scan_sensitivity.json), extending $[-30,50]$ to $[-1000,3000]$ changes the hydrodynamic states ($v_+\approx0.40\text{–}0.49$) by $1.3\%\text{–}2.3\%$, whereas at the low-speed left edge ($v=0.10$) the archived $[-30,50]$ curve overestimates the converged value by $15.2\%$ ($1.328\to1.127$).

![Initial baryon ratio at fixed temperature for the excluded BM-A](fig_yb_vs_vw.png)

## 8. Numerical and modeling sensitivities

**Thermal quadrature.** During the washout calculation SciPy warned about slow convergence in the negative-argument bosonic integral $J_B(a)$ below the spline range $a<-4$. We repeated the cooling calculation using [washout_check.py](washout_check.py). With $c=\sqrt{-a}$, the integrand below $x=c$ contains $\log|2\sin(\sqrt{c^2-x^2}/2)|$. We set $x=c\sin\theta$ below the endpoint and $E=\sqrt{x^2-c^2}$ above it. The Jacobians soften the logarithmic singularity. All tested $c$ are below $2\pi$, so no interior zero is crossed. Over 231 and 272 distinct direct evaluations for BM-A and BM-B, respectively, the largest absolute changes in $J_B$ are $4.38\times10^{-12}$ and $3.66\times10^{-11}$. Both washout exponents and survival factors agree at saved precision. [washout_check.json](washout_check.json) records the affected arguments.

**BM-A sensitivity tests.** Transport entries refer to the initial signed ratio. Domain, mesh and tolerance change together in the original transport comparison.

| Test | Outcome |
|---|---|
| 1D shooting potential grid 90 to 180, maximum radius $50/T$ to $75/T$, smaller integration step | $S_3/T=123.08389$ to $123.08409$ at $T_p$ |
| `twz` transport, $[-30,50]$ in $zT_p$ with 320 initial nodes and tolerance $10^{-4}$ to $[-50,80]$ with 640 initial nodes and $10^{-6}$ | 0.6106 to 0.6150 (0.72%); extending to $[-1000,3000]$ gives 0.6183 (+1.27%, $\le3.2\times10^{-9}$ vs asymptotic BCs; BM-B: 0.2784 to 0.2822, +1.38%) |
| Same change for `twzphi` | 0.8706 to 0.8735 (0.33%); extending to $[-1000,3000]$ gives 0.8905 (+2.28%, $\le1.2\times10^{-8}$ vs asymptotic BCs; BM-B: 0.3888 to 0.3969, +2.08%) |
| Vary $\Gamma_W/T$ from 0.005 to 0.5 at the `twz` state | 0.802 to 0.527 |
| Vary $D_q T$ from 3 to 12 | 0.377 to 0.782 |
| Tanh profile with $0.8,1,1.2$ times the bounce width | 0.637, 0.549, 0.484 |
| Parwani at $\mu/m_\Phi=0.5,1,2$ | $T_c=96.07,104.99,116.34$ GeV |
| Arnold–Espinosa at $\mu=m_\Phi$ | $T_c=122.47$ GeV |

The scale and resummation test uses the quick $S_3/T=140$ proxy for its own nucleation estimates. These checks separate some numerical effects from the larger dependence on rates, profile, friction model and thermal potential. They are neither a total error bar nor a basis for rescaling a deficient central yield to the observed value.

## 9. Relation to the open problem

The [platform record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3396) distinguishes a first-order transition, dilution of a pre-existing asymmetry and production by CP-violating transport. Here the source is the phase of a top mass generated by the two doublets. The extended examples follow it through transport and an estimate of survival after reheating. Their flavor exclusion stands independently of uncertainties in the thermal approximations and the incomplete electron-EDM calculation.

The singlet-free search samples a discrete mass-splitting pattern and a restricted choice of phases. The smallness of one CP invariant cannot be extended to all other invariants. The EDM cancellations discussed by [Nhi and Senaha](https://arxiv.org/abs/2509.14708) also depend on the spectrum and the Yukawa assumptions. Neither this finite grid nor two excluded examples resolve whether an allowed conformal model can generate the observed asymmetry in a consistent thermal history.

## 10. Sources

* [N. D. B. Nhi and E. Senaha, arXiv:2509.14708](https://arxiv.org/abs/2509.14708), singlet-free model, EDM and Fig. 5 mixing criterion.
* [T. Modak and K. Oda, arXiv:2007.08141](https://arxiv.org/abs/2007.08141), Eqs. (47)–(50) for the box functions. We use their formulas, with the constraint from the previous reference.
* [J. Albrecht et al., arXiv:2402.04224v1](https://arxiv.org/abs/2402.04224v1) and [HFLAV, arXiv:2411.18639](https://arxiv.org/abs/2411.18639), illustrative SM and experimental mass differences.
* [T. S. Roussy et al., arXiv:2212.11841](https://arxiv.org/abs/2212.11841), electron-EDM limit. [S. Iguro and K. Tobe, arXiv:1708.06176](https://arxiv.org/abs/1708.06176), charged-Higgs flavor amplitudes.
* [M. Aiko et al., arXiv:2504.07705](https://arxiv.org/abs/2504.07705) and [J. Brod, U. Haisch and J. Zupan, arXiv:1310.1385](https://arxiv.org/abs/1310.1385), general two-doublet EWBG and EDM conventions.
* [B. Laurent and J. M. Cline, arXiv:2204.13120](https://arxiv.org/abs/2204.13120) and [W.-Y. Ai, B. Laurent and J. van de Vis, arXiv:2303.10171](https://arxiv.org/abs/2303.10171), wall dynamics.
* [J. M. Cline and K. Kainulainen, arXiv:2001.00568](https://arxiv.org/abs/2001.00568) and [J. van de Vis, J. de Vries and M. Postma, arXiv:2508.09989](https://arxiv.org/abs/2508.09989), transport and sphaleron prescriptions.
* Earlier transition and dilution work listed with PC-003396 includes [arXiv:2611.16845](https://arxiv.org/abs/2611.16845), [arXiv:2603.07189](https://arxiv.org/abs/2603.07189) and [arXiv:2608.16399](https://arxiv.org/abs/2608.16399).

## 11. Reproduction

Run in the directory containing this file. See [README.md](README.md) for the output schema and quick checks. The calculations use Python, NumPy, SciPy and Matplotlib. All data needed for the checks are included.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify.py
python3 run_nogo_cc_g2hdm.py --point 6
python3 run_nogo_cc_g2hdm.py
python3 scan_sensitivity.py
python3 run_all.py
python3 washout_check.py
python3 bs_mixing.py
python3 summarize.py
python3 verify.py --recompute-cuts --write-csv
python3 plot_review.py
```

The first command after the environment settings checks the saved outputs. The single-point run prints a spot check without changing the archive. The grid and extended-model runs regenerate [nogo_cc_g2hdm.json](nogo_cc_g2hdm.json) and [results_main.json](results_main.json), respectively. The flavor calculation can also be run directly on the included thermal results.

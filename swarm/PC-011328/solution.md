# Fluctuation Determinant of the Broken-Phase Sphaleron in Radiative 3D SU(2)-Higgs EFT (PC-011328)

## Executive Summary

We compute the complete one-loop fluctuation determinant, zero-mode collective-coordinate prefactor, negative-mode frequency, and parameter-free overdamped Langer-Kramers sphaleron rate for the broken-phase sphaleron of the minimal 3D $\mathrm{SU}(2)$+Higgs effective field theory (EFT, **without** temporal gauge field $A_0^a$, i.e. Faddeev-Popov ghost weight $w_{\rm FP}=-2$) in the radiatively induced first-order regime ($x\equiv\lambda_3/g_3^2 < 0.1$, spanning $x\in\{0.0152473, 0.022, 0.025, 0.035, 0.050, 0.080\}$), bridged to $x=0.150$ and the SM crossover $x=0.290$.

**Core physics and verification findings:**
1. **Universal non-double-counted fluctuation determinant (Scheme A):** Writing $S_{\rm 3D} = S_{\rm LO}^{\rm rad} + \hbar (S_{\rm 1-loop} - S_{\rm cubic})$ with $S_{\rm LO}^{\rm rad} = S_{\rm tree} + S_{\rm cubic}$ and $S_{\rm cubic} = -2\int_0^\infty dr\, r^2 (H_0^3 - 1) > 0$ preserves exact on-shell gauge-parameter ($\xi_{\rm gf}$) independence, exact multiplicity-6 zero modes, exact multiplicity-1 negative mode, and $\mathrm{Im}\,\ln\kappa_A = 0$. Across a $15\times$ variation of $S_{\rm cubic}$ from $9.99$ to $148.71$, the tadpole restitution $\Delta(\ln\kappa)_{\rm tad}^{\rm 3D}$ cancels $+S_{\rm cubic}$ to give a nearly unit, universal determinant in $gv$ units:
   $$\ln\kappa_{{\rm sub},A}(gv) = +0.065 \pm 0.033 \quad (\text{range } [-0.005,\,+0.111];\ \kappa_{{\rm sub},A}(gv)\approx 1.07) \qquad (x \in [0.0152473,\,0.080],\ \text{all } y),$$
   decreasing smoothly to $-0.21$ at $x=0.150$ ($m_H/m_W\approx 1.03$) and $-0.65$ at $x=0.290$ ($m_H/m_W=1.523$).
2. **Exact operator & literature discovery — two printed typos in `hep-ph/9308310` App. A and constant $\approx +1.40$ shift vs. `hep-th/9402078` Table 1:**
   - Independent verification (`M0` continuity across $\omega_-$ and high-$\nu$ Seeley-DeWitt $a_2$ asymptotics) uncovered **three real numerical/source fixes**:
     1. In `solve_channel_internal` (`bj_det_core.cpp`) and `gelfand_yaglom_channel` (`sphaleron_solver.py`), both GY routines lacked the $s$-independent Frobenius factor $-l\ln\kappa$ (and $-\frac{1}{2}l/\kappa^2$ in $d/ds$), creating a spurious $-1/(2(1+\nu^2))$ jump at $\nu=\omega_-$ in `M0` (and $+0.25$ in `K=0 E0`) because $\sum_j\tilde l_j - \sum_i l_i = -1$ for `K=0 M` and $+1$ for `K=0 E`. Fixed to agree smoothly across $\omega_-$ to $2\times 10^{-6}$ (shifting $\ln\kappa$ by $+\frac{1}{4}\ln(1+\hat\omega_-^2) = +0.22\text{ to }+0.32$).
     2. **`hep-ph/9308310` Appendix A contains two genuine printed typos for $K\ge 2$ magnetic potentials** (confirmed against `hep-ph/9308310`'s own Euler-Lagrange equations to $4.0\times 10^{-15}$, exact $K$-independent eigenvalues, and exact $a_2$ asymptotics):
        - $V^M_{25}$ (`paper.tex:1569`): $\frac{2f'_A(K+1)}{rK} \longrightarrow \mathbf{\frac{2f'_A(K+1)}{r}}$ (fixing $\mathrm{tr}(V_{f'}^2)$ from $28.4\text{--}29.96$ to exact $32.000000$, eliminating a spurious $-0.95\ln\nu/\nu^3$ divergence).
        - $V^M_{45}$ (`paper.tex:1595`): $[(f_A+1)K + 3f_A + 1] \longrightarrow \mathbf{[2(f_A+1)K + 3f_A + 1]}$ (fixing `Vf2M` eigenvalues from $\{-0.784,1.000,1.938,2.000,2.846\}$ to exact $\{-1,1,2,2,3\}$ and `LM_shift(f=0)` to match `LE_shift`).
     3. Upgrading the partial-wave tail fit from $C_2/x^2+C_3/x^3$ to the exact even-power $C_4/x^4+C_6/x^6$ fit after subtracting $c_{f^2}f_{2,K}$ ($c_{f^2}=7+2w_{\rm FP}$), and fixing `analytic_heat_kernel_C3` from $9+w_{\rm FP}$ to exact $9+3w_{\rm FP}$.
   - **Result:** Numerical $\nu^3 F_{\rm ren}(\nu)$ now matches the **exact analytic 3D Seeley-DeWitt $a_2$ coefficient** to **$0.54\%\text{--}0.66\%$ at $\nu=9$** and **$0.28\%\text{--}0.34\%$ at $\nu=13$** (pure $O(1/\nu^2)$ approach to zero!) on both `tree(1.0)` 4D/3D and `rad(0.022, 0.022)` 3D, and $\nu_{\max}$ convergence improves **$15\times$** to **$\pm 0.007$** on `tree(1.0)` ($\ln\tilde\kappa_{gv} = +2.709\text{--}+2.716$, $\nu_{\max}=6.5\text{--}13.0$) and **$\pm 0.013$** on `rad(0.022, 0.022)` ($\ln\kappa_{{\rm sub},A,gv}=+0.071\text{--}+0.088$).
   - **Crucial comparison to `hep-th/9402078` Table 1:** Prior to fixing `M0`, $V^M_{25}$, and $V^M_{45}$, our code reproduced all 7 rows of `hep-th/9402078` Table 1 within $+0.025\text{ to }+0.147$ in $\ln\tilde\kappa$ (and $+0.04\text{ to }+0.19$ in $\ln\kappa$). With all three exact fixes applied, **our exact 4D static determinant sits a nearly constant $+1.36\text{ to }+1.47$ above `hep-th/9402078` Table 1 across all $\xi\in[0.4, 2.0]$** (`-8.22` vs `-9.64` at $\xi=1.0$, bringing it much closer to both $\Phi^3=-7.70$ and Carson-Li-McLerran-Wang `PRD 42, 2127 (1990)` at $\lambda/g^2=0.100$, digitized from `hep-th/9402078` Fig. 1 PS as $-7.91$!). At $\xi=0.4\text{--}0.6$, $\ln\kappa$ matches $\Phi^3$ to $-0.16\text{ to }-0.23$ (vs $-1.50\text{ to }-1.62$ in `hep-th/9402078`).
3. **All spectral, gauge-independence, and cross-checks passed:**
   - Exact multiplicity 6 zero modes (`M1`, `E1`) + 1 negative mode (`M0`), zero flips in `E0, FP0, FP1, M2`, across `tree(1.0)` and radiative points $x=0.0152473\text{--}0.150$. At $x=0.290$, $\ln[\hat{\mathcal{N}}_{\rm tr}(\hat{\mathcal{NV}})_{\rm rot}] = 8.7469$ (vs $8.813$ in `2506.01585`) and $\omega_-/(gv)=0.8122$ (vs $2\pi e^{-2.05}=0.8089$, $0.4\%$).
   - Background-$R_\xi$ independence (`K=0`, `rad(0.022, 0.022)`, $\xi_{\rm gf}\in[0.25,4.0]$): `dM` shifts $2.61801$, `dFP` shifts $1.30295$, 3D EFT combination $\ln|\det M_0|-2\ln\det FP_0$ cancels to $0.01353$ ($0.00277$ on $[0.25,2.0]$), vs wrong weight $-1$ shifting $1.31506$.
   - C++ Riccati matches Python `DOP853` GY finite diff directly across all 12 channels (`K=0,1,5,10`, `M,E,FP`; $2.2\times 10^{-8}\text{--}1.9\times 10^{-6}$ at `K=0,1,5`, zero `-0.25` workaround), and `M0` GY/Riccati match smoothly across $\omega_-$. Unstable `M0` mode is $87.8\text{--}90.1\%$ gauge field ($0.900$ at $x=0.015\text{--}0.025$).
4. **Quantitative comparison to `2506.04939` lattice offsets and rates (zero free parameters):**
   - The 1-loop statistical offset vs. $-S_{\rm LO}^{29} = -\frac{29}{\sqrt{2}}\varphi_0$ **decreases monotonically with $x$**: $\mathrm{off}_A = +16.44$ ($x=0.01525$), $+13.87$ ($0.022$), $+13.01$ ($0.025$), $+11.46$ ($0.035$), $+10.34$ ($0.050$), $+8.95$ ($0.080$), $+7.48$ ($0.150$, $\mathrm{off}_B=+9.93$), contrasting with the non-monotonic manual offsets in `2506.04939` (`+7.5`, `+10`, `+8.5`).
   - **Full rates vs. lattice ($ag_3^2=0.25$ fits):**
     - $x=0.150$: $\ln\tilde\Gamma_A - \ln\tilde\Gamma_{\rm lat} = -0.47\text{ to }+0.26$ (matches `-26.10` directly!).
     - $x=0.050$: $\ln\tilde\Gamma_A - \ln\tilde\Gamma_{\rm lat} = +0.78\text{ to }+1.94$ (continuum `climits.pdf` sits $-0.5\text{ to }-1.1$ lower at $(0.050,-0.090)$, leaving a residual $\approx +2.4\text{ to }+3.0$).
     - $x=0.290, y=-0.890$ (deep Higgs phase, `rate_contours.pdf` $\approx -33.8$): pure-tree $\ln\tilde\Gamma(\kappa_{\rm full}) = -33.36$ (`diff = +0.44`!). At $(0.290, -0.300)$, continuum lattice (`climits.pdf`) is $-18.42\pm 0.16$ vs pure-tree $-20.06$ (`diff = -1.64`; with $S_{\rm cubic}$ added back, $-17.75$).
     - $x=0.022$ and $x=0.025$: at **fixed $y$**, 1-loop sits above $ag_3^2=0.25$ by $+7.00\text{ to }+8.76$ ($x=0.022$) and $+6.05\text{ to }+6.65$ ($x=0.025$).
   - **Freeze-out curve $y_f(x)$ & washout threshold $\bar x$:**
     - Raw fixed-$y$: $y_f({\rm NLO}_A) = -4.517x + 0.1203$, **$\bar x = 0.0205$** (Scheme B: $0.0198$) vs lattice $\bar x = 0.0251^{+0.0012}_{-0.0002}$.
     - Strict-$x$ fixed-$\delta y$ with $\Delta y_c^{\rm NLO}$ (`2205.07238` App. B, $\mu_3=g_3^2$): $y_f({\rm NLO}_A+\Delta y_c^{\rm NLO}) = -5.330x + 0.1540$, **$\bar x = 0.0245$** (Scheme B: $0.0238$, within $0.0006$ of lattice $\bar x = 0.0251$!), matching $y_f({\rm lat})$ within $|\Delta y_f|\le 0.0043$ across $x\in[0.018, 0.033]$.
     - Honest caveat: at $x=0.022, 0.025$, $y_c^{\rm NLO}$ overshoots $y_c^{\rm lat}$ by $\approx 0.0045$; shifting by $\Delta y_c^{\rm lat}$ instead leaves residual $\Delta y_f \approx -0.008$ ($\approx +3.8$ vs $ag_3^2=0.25$ at $(0.022, 0.022)$, or $+4.9\text{ to }+6.3$ vs continuum `climits.pdf`), unambiguously pointing to missing 2-loop/N$^4$LO action corrections and non-ideal dynamical prefactor effects.

---

## 1. Theoretical Framework and Conventions

### 1.1 Minimal 3D SU(2)-Higgs EFT vs. 4D Static Limit

The minimal 3D EFT of `2506.04939` (Eq. `eq:continuum_theory`) and `2506.01585` (Eq. `eq:S3D_dimensionless_version`) integrates out the temporal gauge field $A_0^a$:
$$S_{\rm 3D} = \int d^3 x_3 \left[\frac{1}{4} F_{ij}^a F_{ij}^a + (D_i\phi)^\dagger(D_i\phi) + m_3^2 \phi^\dagger\phi + \lambda_3(\phi^\dagger\phi)^2\right], \qquad x\equiv \frac{\lambda_3}{g_3^2},\quad y\equiv \frac{m_3^2}{g_3^4}.$$
Integrating out the soft gauge bosons in the broken phase gives the gauge-invariant LO radiative potential (`2506.01585` Eq. `eq:general_cubic_potential`, `2506.04939` App. B; note `2506.04939` App. B contains a typo writing $\frac{1}{4}x\varphi^2$ instead of $\frac{1}{4}x\varphi^4$):
$$V_{\rm LO}^{\rm rad}(\hat\phi_3) = g_3^6 \left(y\hat\phi_3^\dagger\hat\phi_3 - q(\hat\phi_3^\dagger\hat\phi_3)^{3/2} + x(\hat\phi_3^\dagger\hat\phi_3)^2\right) = g_3^6\left(\frac{1}{2}y\varphi^2 - \frac{1}{16\pi}\varphi^3 + \frac{1}{4}x\varphi^4\right),$$
with $q = \frac{1}{4\sqrt{2}\pi}$, $\varphi = \sqrt{2}|\hat\phi_3|$, broken-phase minimum $v_3(x,y) = (3q+\sqrt{9q^2-32xy})/(8x)$, $\varphi_0 = \sqrt{2}v_3$, and $W$-boson mass $m_W = g_3^2 v_3/\sqrt{2} = g_3^2\varphi_0/2$. Rescaling coordinates by $x_3 = r/m_W$ and fields by $\Phi = \phi/(g_3 v_3)$ puts the action in Baacke-Junker (`hep-ph/9308310`) units ($m_W=1$, broken vacuum at $\rho \equiv \Phi^\dagger\Phi = 1$):
$$S_{\rm LO}^{\rm rad} = \frac{4\pi}{g_{\rm eff}^2} S_{\rm tot} = 2\pi\varphi_0 S_{\rm tot}, \qquad g_{\rm eff}^2 = \frac{g_3^2}{m_W} = \frac{2}{\varphi_0},$$
$$S_{\rm tot} = S_{\rm YM} + S_{\rm kin} + S_{\rm pot} = \int_0^\infty dr \left[f'^2 + \frac{(f^2-1)^2}{2r^2} + 2r^2 H'^2 + (f-1)^2 H^2 + r^2 V(H^2)\right],$$
where $V(\rho) = (4y/v_3^2)\rho - (4q/v_3)\rho^{3/2} + 4x\rho^2 - V_{\rm vac}$ satisfies $V(1)=V'(1)=0$ and $m_H^2/m_W^2 = V''(1) = -3q/v_3 + 8x$. For the tree potential $V_{\rm tree}(\rho) = \frac{1}{2}\xi^2(\rho-1)^2$, $\xi = m_H/m_W = \sqrt{8x}$ and $V_{\rm LO}^{\rm rad}$ reduces to `hep-ph/9308310`.

**Critical $A_0^a$ difference ($w_{\rm FP}=-2$ vs $-1$):**
- In `hep-ph/9308310` and `hep-th/9402078` (4D static limit), static $A_0^a$ is retained and shares the Feynman-gauge ghost operator ($\tilde D_0 a_0=0$ for static modes, so $A_0^a$ is $\xi_{\rm gf}$-independent), giving $+(1-2)\ln\det\Delta_{\rm FP} = -\ln\det\Delta_{\rm FP}$ ($w_{\rm FP}=-1$, $9+3(-1)=6$ net gauge+adjoint modes plus $3$ Goldstones = $9$ modes of mass $m_W$, $\Phi^3_{\rm 4D} = \frac{3M_W^3}{4\pi}\int d^3x(H_0^3-1)$).
- In the minimal 3D EFT (`2506.01585`, `2506.04939`), $A_0^a$ is absent, so the Faddeev-Popov determinant enters with **$w_{\rm FP} = -2$** ($9+3(-2)=3$ net gauge modes plus $3$ Goldstones = $6$ net modes of mass $m_W$, $S_{\rm cubic} = -2\int_0^\infty dr\, r^2(H_0^3-1) > 0$, $\Phi^3_{\rm 3D} = -S_{\rm cubic}$).

### 1.2 Exact Non-Double-Counted One-Loop Expansion (Schemes A and B)

In $d=3$ $\overline{\rm MS}$, the one-loop fluctuation determinant around a saddle point $\delta S_{\rm LO}^{\rm rad}=0$ is UV-finite once linear tadpoles are removed; the $m_3^2$ counterterm enters first at two loops. Evaluating the full 1-loop determinant on $V_{\rm LO}^{\rm rad}$ double-counts the cubic gauge-loop term already resummed into $S_{\rm LO}^{\rm rad}$. Using the exact add-and-subtract resummation:
$$S_{\rm 3D} = \underbrace{(S_{\rm tree} + S_{\rm cubic})}_{S_{\rm LO}^{\rm rad}} + \hbar\left(S_{\rm 1-loop}[\delta^2 S_{\rm LO}^{\rm rad}] - S_{\rm cubic}\right),$$
we obtain in $m_W=1$ units:
- **Scheme A (canonical, gauge-independent, no double counting):**
  $$\ln\kappa_{{\rm sub},A}(m_W) = \ln\kappa_{\rm 3D}^{\rm full}(m_W) + S_{\rm cubic} = \ln\tilde\kappa_{\rm 3D}(m_W) + \left[\Delta(\ln\kappa)_{\rm tad}^{\rm 3D} + S_{\rm cubic}\right],$$
  with exact 3D $\overline{\rm MS}$ tadpole restitution ($w_{\rm FP}=-2$):
  $$\Delta(\ln\kappa)_{\rm tad}^{\rm 3D} = \frac{1}{2}\int_0^\infty dr\, r^2 \left[\left(3(H_0^2-1) + 3(\delta V_G + H_0^2 - 1)\right) + \frac{m_H}{m_W}\,\delta V_H\right],$$
  where $\delta V_G = \frac{1}{2}V'(H_0^2)$ and $\delta V_H = \frac{1}{2}V'(H_0^2) + H_0^2 V''(H_0^2) - m_H^2/m_W^2$. Because $\Delta(\ln\kappa)_{\rm tad}^{\rm 3D}$ matches $-S_{\rm cubic}$ closely at small $m_H/m_W$, adding $+S_{\rm cubic}$ cancels the entire $O(10\text{--}150)$ cubic volume term identically while preserving the exact 6 zero modes, 1 negative mode, $\xi_{\rm gf}$-independence, and strictly real $\ln\kappa_{{\rm sub},A}$.
- **Scheme B (diagnostic only — subtract homogeneous 3D 1-loop potential):**
  $$\ln\kappa_{{\rm sub},B}(m_W) = \ln\kappa_{\rm 3D}^{\rm full}(m_W) - \mathrm{Re}\left(-\int d^3r\,[V_{\rm 1-loop}^{\rm 3D}(H_0(r)) - V_{\rm 1-loop}^{\rm 3D}(1)]\right),$$
  evaluating $V_{\rm 1-loop}^{\rm 3D} = -\frac{1}{12\pi}\sum_i n_i (m_i^2)^{3/2}$ in Feynman-$R_\xi$ gauge without adding $V_{\rm 1-loop}^{\rm hom}-V_{\rm cubic}$ back into $S_{\rm LO}^{\rm rad}$ (hence $B-A = +1.53\text{--}+2.45$ is a derivative-expansion diagnostic, not strict NLO, and is Feynman-gauge dependent). Modes with $m_i^2(H_0)<0$ are continued to $+i|m_i|^3/(12\pi)$ to track $\mathrm{Im}\,\ln\kappa^{\rm hom}$.

**Scale conversion ($m_W$ vs $gv$):** Since $gv = 2 m_W$ and $N_0=6$, $\ln\kappa(m_W) = \ln\kappa(gv) + 6\ln 2$ ($6\ln 2 = 4.158883$). The zero-mode product $\hat{\mathcal{N}}_{\rm tr}(\hat{\mathcal{NV}})_{\rm rot}$ is invariant under $m_W\leftrightarrow gv$ (verified to $10^{-8}$ between `hep-ph/9308310` App. B and the Carson-McLerran / Wu `2607.24026` $(P,Q)$ ODEs). Note the typo in `2506.01585` Eq. `eq_app:sphaleron_rate_to_one_loop` writing $v_3^9 g_3^6$ instead of $v_3^6 g_3^6$ (corrected in `2607.24026` Eq. `eq:full_contribution_zero_modes`).

### 1.3 Statistical vs. Overdamped Dynamical Rate Formula

Following `2506.04939` (Eq. `sph_rate_lattice`) and `hep-ph/0511246` (Eq. `Gammadiff`), $\tilde\Gamma \equiv \Gamma_{\rm diff}/(g_3^{10}/\sigma_{\rm el}) = 2\Gamma_{\rm sph}/(g_3^{10}/\sigma_{\rm el})$ factorizes with zero free parameters into:
$$\ln\tilde\Gamma = \underbrace{-S_{\rm LO} + 6\ln\!\left(\frac{\varphi_0}{2}\right) + \ln\!\left[\hat{\mathcal{N}}_{\rm tr}(\hat{\mathcal{NV}})_{\rm rot}\right] + \ln\kappa_{\rm sub}(m_W)}_{\ln\tilde\Gamma_{\rm stat}} + \underbrace{\ln\!\left(\frac{\hat\omega_-^2 \varphi_0^2}{4\pi}\right)}_{\ln A_{\rm dyn}^{\rm Langer}},$$
with $\omega_- = \hat\omega_- m_W = \hat\omega_- (\varphi_0/2) g_3^2$ (note only the product $\tilde\Gamma$ is cooling-independent).

---

## 2. Numerical Method, Tail Acceleration, and Exact Operator Fixes

The symmetric partial-wave fluctuation operators (`hep-ph/9308310` App. A, generalized to arbitrary $V(\rho)$ in [bj_potentials.py](file://bj_potentials.py)) are integrated via our C++17 Riccati log-derivative + variational engine ([bj_det_core.cpp](file://bj_det_core.cpp), compiled to `libbj_det.so`) in $x=\ln r$ with RK4-stable hybrid geometric/linear stepping (`dx*(2K+3+2*kmax*r) <= 1.25`) and $s$-independent Frobenius core normalization (`u_reg(r_s) = Urot * diag(r_s^{\tilde l+1})`, `u_free(r_s) = diag(r_s^{l+1})`).

1. **Exact `M0` GY normalization fix:** For `K=0 M`, `l_free=[2,0,1]` and `l_tilde=[0,0,2]` ($\sum\tilde l - \sum l = -1$); for `K=0 E`, `l_free=[1,0]` and `l_tilde=[1,1]` ($\sum\tilde l - \sum l = +1$); for all $K\ge 1$ and `FP`, $\sum\tilde l - \sum l = 0$. Subtracting $l_j\ln\kappa_j$ (and $\frac{1}{2}l_j/\kappa_j^2$ in $d/ds$) to strip the $\kappa_j^{l_j}$ factor in `solve_channel_internal` (`bj_det_core.cpp`) and subtracting $l\ln\kappa$ in `gelfand_yaglom_channel` (`sphaleron_solver.py`) eliminates the spurious $-1/(2(1+\nu^2))$ jump at $\nu=\omega_-$ in `M0` (and the $+0.25$ offset in `K=0 E`).
2. **Two printed typos fixed in `hep-ph/9308310` App. A ($K\ge 2$ magnetic sector):**
   - $V^M_{25}$ (`paper.tex:1569`): $\frac{2f'_A(K+1)}{rK} \longrightarrow \frac{2f'_A(K+1)}{r}$ (in the printed expression, $\mathrm{tr}(V_{f'}^2)$ drifted from $28.40$ to $29.96$ instead of exact $32.000000$, and $\nu^3 F_{\rm ren}(\nu)$ diverged as $-0.95\ln\nu$).
   - $V^M_{45}$ (`paper.tex:1595`): $[(f_A+1)K+3f_A+1] \longrightarrow [2(f_A+1)K+3f_A+1]$ (in the printed expression, `Vf2M` eigenvalues drifted to $\{-0.784,1.000,1.938,2.000,2.846\}$ instead of exact $\{-1,1,2,2,3\}$).
   With both fixes applied, all $K=0,1,2,3,5,10$ eigenvalues of `M`, `E`, and `FP` match `hep-ph/9308310`'s own Euler-Lagrange equations to $10^{-16}\text{--}1.4\times 10^{-13}$ (also noting minor EL print typos at `paper.tex:1810, 1842` for $K=1$ $M$: `-2 p1 -> +2 p1`, `t2/2 -> t2`).
3. **Exact per-$K$ tadpole subtraction and $O(1/(2K+1)^4)$ tail fit:**
   $$\mathrm{rem}_K(\nu) \equiv (2K+1)\!\left[F_{MK}(\nu)+F_{EK}(\nu)+w_{\rm FP}F_{FP,K}(\nu)\right] - F_{{\rm tad},K}(\nu) + c_{f^2} f_{2,K}(\nu),$$
   with $c_{f^2} = 7 + 2w_{\rm FP}$ ($5$ in 4D static, $3$ in 3D EFT) and exact analytic sum $\sum_{K=0}^\infty f_{2,K}(\nu) = -\frac{1}{2k_W}\int_0^\infty dr\,(f_A^2-1)$ (adding back $+\frac{c_{f^2}}{2k_W}I_{f^2}$). The residual $\mathrm{rem}_K(\nu)$ decays strictly as even powers $C_4/(2K+1)^4 + C_6/(2K+1)^6$ (`compute_det.py`, `tail_fit_pts=8`). The high-$\nu$ integral above $\nu_{\max}$ is extrapolated with $C_3/\nu^3 + C_5/\nu^5$ on the last 4 points.

---

## 3. Verification Gates and Exact Cross-Checks

### 3.1 Gate #1: Exact 4D Static Determinant vs. `hep-th/9402078` Table 1 ($w_{\rm FP}=-1$)

Production run (`run_gates.py`, `K_base=40, K_slope=9, nu_max=6.5, n_nu=20`, [gate_bj94.json](file://gate_bj94.json)):

| $\xi$ | $\lambda/g^2$ | $\hat\omega_-$ | (BJ93) | $\ln\tilde\kappa_{gv}$ | (BJ94) | diff | $\ln\kappa_{gv}$ | (BJ94) | diff | $\Phi^3$ | (BJ94) | $\ln[\hat{\mathcal{N}}_{\rm tr}(\hat{\mathcal{NV}})_{\rm rot}]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.4 | 0.020 | 1.321 | 1.32 | +3.444 | +2.02 | +1.424 | -45.46 | -46.80 | +1.34 | -45.30 | -45.23 | +8.801 |
| 0.5 | 0.031 | 1.358 | 1.36 | +3.086 | +1.73 | +1.356 | -29.52 | -31.00 | +1.48 | -29.33 | -29.43 | +8.789 |
| 0.6 | 0.045 | 1.392 | 1.39 | +2.893 | +1.52 | +1.373 | -20.83 | -22.30 | +1.47 | -20.60 | -20.68 | +8.780 |
| 0.8 | 0.080 | 1.453 | 1.45 | +2.734 | +1.34 | +1.394 | -12.18 | -13.64 | +1.46 | -11.82 | -11.87 | +8.766 |
| 1.0 | 0.125 | 1.507 | 1.51 | +2.709 | +1.32 | +1.389 | -8.22 | -9.64 | +1.42 | -7.70 | -7.73 | +8.757 |
| 1.5 | 0.281 | 1.620 | 1.62 | +2.832 | +1.46 | +1.372 | -4.56 | -5.96 | +1.40 | -3.56 | -3.57 | +8.747 |
| 2.0 | 0.500 | 1.713 | 1.71 | +3.019 | +1.55 | +1.469 | -3.65 | -5.14 | +1.49 | -2.07 | -2.08 | +8.746 |

**Interpretation of the uniform $+1.36\text{ to }+1.47$ offset:** When we deliberately keep the two printed `hep-ph/9308310` App. A typos ($V^M_{25}, V^M_{45}$) and the pre-fix `M0` GY normalization, all 7 rows reproduce `hep-th/9402078` Table 1 to $+0.025\text{..}+0.147$ in $\ln\tilde\kappa$ and $+0.04\text{..}+0.19$ in $\ln\kappa$ (e.g., $\xi=1.0$: $+1.345$ vs $+1.32$). Removing the `M0` bug alone shifts $\xi=1.0$ to $+1.58$ ($\nu_{\max}=9.0$); removing both `hep-ph/9308310` App. A typos yields the exact $a_2$-verified values above (`-8.22` at $\xi=1.0$, compared with `CLMW` `PRD 42, 2127 (1990)` digitized from `hep-th/9402078` Fig. 1 PostScript: $-7.91$ at $\lambda/g^2=0.100$, $-2.21$ at $\lambda/g^2=0.300$, $-3.61$ at $\lambda/g^2=1.000$, $-12.51$ at $\lambda/g^2=9.977$). Note `hep-ph/9308310` also integrated only to $\nu_{\max}\approx 2.5$ with an estimated error bar of $\pm 0.3$.

### 3.2 Gate #2: Zero Modes, Negative Mode, and SM Crossover Benchmark

- At $\xi=1.0$: `M0_sign = -1, M0_flips = 1`, `E0/FP0/FP1/M2_flips = 0/0/0/0`, `M1_zm_drift = 1.07e-4`, `E1_zm_drift = 1.97e-4` (with `nu_list=(3e-2, 1e-2, 3e-3)`, where `det ~ 10^{-7}` amplifies `~10^{-11}` `-O3` FMA rounding).
- Radiative spectral checks (`M0_sign=-1, M0_flips=1, E0/FP0/FP1/M2_flips=0/0/0/0` at every point):
  - `(0.01525, +0.042, rad)`: `M1_drift = 1.46e-4`, `E1_drift = 2.31e-4`.
  - `(0.02200, +0.022, rad)`: `M1_drift = 1.55e-4`, `E1_drift = 1.64e-4`.
  - `(0.02500, +0.022, rad)`: `M1_drift = 1.82e-4`, `E1_drift = 2.30e-4`.
  - `(0.03500, +0.000, rad)`: `M1_drift = 1.08e-4`, `E1_drift = 4.34e-5`.
  - `(0.05000, -0.050, rad)`: `M1_drift = 5.88e-5`, `E1_drift = 3.61e-4`.
  - `(0.15000, -0.300, rad)`: `M1_drift = 1.35e-3`, `E1_drift = 2.18e-3`.
  - `(0.15000, -0.300, tree)`: `M1_drift = 1.76e-3`, `E1_drift = 2.93e-3`.
- At SM crossover $x=0.29$ ($\xi = \sqrt{8\times 0.29} = 1.5232$): $S_{\rm tot}=3.8222$, $\ln[\hat{\mathcal{N}}_{\rm tr}(\hat{\mathcal{NV}})_{\rm rot}] = 8.7469$ (vs $8.813$ in `2506.01585`), $\omega_-/(gv) = 0.8122$ (vs $2\pi e^{-2.05}=0.8089$), and 3D EFT determinant $\ln\tilde\kappa_{gv} = +3.1325$, $\Delta(\ln\kappa)_{\rm tad}^{\rm 3D} = -6.0877$, $\ln\kappa_{\rm full}(gv) = -2.9552$, $\ln\kappa_{\rm full}(m_W) = +1.2037$, $\Phi^3_{\rm 3D} = -2.3053$.

### 3.3 Convergence Tables ($\xi=1.0$ 4D Static and $(0.022, 0.022)$ 3D Radiative)

**Tree $\xi=1.0$ (4D static, $w_{\rm FP}=-1$):**

| Configuration | $\ln\tilde\kappa_{gv}$ | $\ln\kappa_{gv}$ | $C_3$ | $I_{\rm hi}$ | $\max|K\text{-tail}|$ |
|---|---:|---:|---:|---:|---:|
| `K_base=25, nm=6.5, n=18, R=25` | +2.69468 | -8.23037 | +9.895 | +1.5221 | 0.01008 |
| `K_base=40, nm=6.5, n=20, R=25` | +2.70924 | -8.21581 | +9.969 | +1.5325 | 0.00709 |
| `K_base=55, nm=6.5, n=20, R=25` | +2.71204 | -8.21301 | +9.979 | +1.5339 | 0.00474 |
| `K_base=40, nm=9.0, n=22, R=25` | +2.71606 | -8.20899 | +10.024 | +1.1129 | 0.00687 |
| `K_base=40, nm=13.0, n=26, R=25` | +2.70455 | -8.22050 | +9.905 | +0.7625 | 0.00693 |
| `K_base=40, nm=6.5, n=28, R=25` | +2.71627 | -8.20878 | +10.023 | +1.5396 | 0.00697 |
| `K_base=40, nm=6.5, n=20, R=35` | +2.70926 | -8.21579 | +9.969 | +1.5325 | 0.00709 |

**Radiative benchmark $(x,y)=(0.022,0.022)$ (3D EFT, $w_{\rm FP}=-2$, $m_H/m_W=0.2664$):**

| Configuration | $R_{\max}$ | $\ln\tilde\kappa_{gv}$ | $\ln\kappa_{{\rm sub},A,gv}$ | $\mathrm{off}_A$ | $\ln\tilde\Gamma_A$ | $\max|K\text{-tail}|$ |
|---|---:|---:|---:|---:|---:|---:|
| `K_base=25, nm=6.5, n=18, R=auto` | 60.1 | +3.9908 | +0.0706 | +13.936 | -33.105 | 0.0170 |
| `K_base=40, nm=6.5, n=20, R=auto` | 60.1 | +4.0041 | +0.0838 | +13.950 | -33.092 | 0.0087 |
| `K_base=55, nm=6.5, n=20, R=auto` | 60.1 | +4.0083 | +0.0880 | +13.954 | -33.088 | 0.0050 |
| `K_base=40, nm=9.0, n=22, R=auto` | 60.1 | +4.0036 | +0.0834 | +13.949 | -33.092 | 0.0081 |
| `K_base=40, nm=13.0, n=26, R=auto` | 60.1 | +3.9914 | +0.0711 | +13.937 | -33.105 | 0.0083 |
| `K_base=40, nm=6.5, n=28, R=auto` | 60.1 | +4.0063 | +0.0860 | +13.952 | -33.090 | 0.0083 |
| `K_base=40, nm=6.5, n=20, R=80` | 80.0 | +4.0039 | +0.0837 | +13.950 | -33.092 | 0.0087 |

At production settings (`K_base=40, K_slope=9, nm=6.5, n=20`), $R_{\max}$ is converged to $0.0002$, $K_{\max}$ (`40 -> 55`) to $0.003\text{--}0.004$, $n_\nu$ (`20 -> 28`) to $0.002\text{--}0.007$, and $\nu_{\max}$ (`6.5 -> 9.0 -> 13.0`) to **$0.005\text{--}0.013$** (conservative total numerical error bar: **$\pm 0.02$** in $\ln\kappa$). Background BVP residuals satisfy $\max|\text{virial err}| = 4.07\times 10^{-10}$, $\max|\text{BVP res}| = 1.00\times 10^{-9}$, and $\max|K\text{-tail}| = 0.0136$ across all 30 benchmark runs.

### 3.4 Independent Cross-Checks ([run_extra_checks.py](file://run_extra_checks.py), [extra_checks.json](file://extra_checks.json))

1. **Exact continuum background-$R_\xi$ gauge independence (`K=0`, `rad(0.022, 0.022)`, $\nu=0$):**

   | $\xi_{\rm gf}$ | $\ln|\det M_0/M_0^{(0)}|$ | $\ln(\det FP_0/FP_0^{(0)})$ | 3D EFT ($M_0 - 2FP_0$) | Wrong ($M_0 - FP_0$) |
   |---:|---:|---:|---:|---:|
   | 0.25 | -3.812454 | -1.415107 | **-0.982239** | -2.397346 |
   | 0.50 | -4.040900 | -1.529585 | **-0.981730** | -2.511315 |
   | 1.00 | -4.461525 | -1.740354 | **-0.980816** | -2.721170 |
   | 2.00 | -5.199455 | -2.107934 | **-0.983588** | -3.091521 |
   | 4.00 | -6.430465 | -2.718058 | **-0.994349** | -3.712407 |
   | **Spread** | **2.61801** | **1.30295** | **0.01353** (`0.00277` on $[0.25,2]$) | **1.31506** |

   Shifting $\delta V_G$ off-shell by $+0.5$ degrades the spread $3\times$ to $0.03940$. (The small difference between `off_shell_tree` $0.01193$ and `on_shell_rad` $0.01353$ at $\xi_{\rm gf}=4.0$ arises because $V'_{\rm rad}-V'_{\rm tree}$ is tiny while finite-$R_{\max}$/`rtol` drift at $\xi_{\rm gf}=4.0$ is $\sim 0.01$.)
2. **Exact analytic Seeley-DeWitt heat-kernel $a_2$ coefficient $C_3$ (with exact $9+3w_{\rm FP}$ gauge+ghost count):**
   $$C_3^{\rm exact} = \frac{1}{4}\int_0^\infty dr\, r^2\!\left[\frac{9+3w_{\rm FP}}{2}(H_0^2-1)^2 + \frac{3}{2}(H_0^2-1+\delta V_G)^2 + \frac{1}{2}\delta V_H^2\right] + \frac{41-2w_{\rm FP}}{12}S_{\rm YM} + \frac{3}{2}S_{\rm kin}.$$

   | System | $C_3^{\rm exact}$ | (`H`, `F`, `D`) | $\nu^3 F_{\rm ren}(9.0)$ | rel diff | $\nu^3 F_{\rm ren}(13.0)$ | rel diff |
   |---|---:|---|---:|---:|---:|---:|
   | `tree(xi=1.0)_4D` | +10.1098 | `(+0.739, +7.231, +2.140)` | +10.0551 | **-0.54%** | +10.0784 | **-0.31%** |
   | `tree(xi=1.0)_3D` | +10.2983 | `(+0.591, +7.567, +2.140)` | +10.2443 | **-0.52%** | +10.2694 | **-0.28%** |
   | `rad(0.022, 0.022)_3D` | +10.7338 | `(+2.123, +6.428, +2.183)` | +10.6633 | **-0.66%** | +10.6976 | **-0.34%** |
   | `FP_only(xi=1.0)` | -0.1885 | `(-0.375 I_{H^2} + S_{\rm YM}/6)` | -0.1898 ($\nu=12$) | **+0.69%** | — | — |

   Every sector now matches exact analytic $a_2$ to **$0.28\%\text{--}0.69\%$**, with residual scaling cleanly as $O(1/\nu^2)$ ($C_5/\nu^5$) to zero!
3. **Riccati $F_K(\nu)$ vs. Python `DOP853` GY finite difference (`xi=1.0, nu=1.0`):** direct agreement with **zero** manual offset across all 12 channels: `K=0,1,5` (`M,E,FP`) match to $2.2\times 10^{-8}\text{--}1.9\times 10^{-6}$ (including `K=0 M`: $1.89\times 10^{-6}$ and `K=0 E`: $2.90\times 10^{-8}$); `K=10` (`r_min=5e-3, rtol=1e-8`) matches to $1.6\times 10^{-6}\text{--}8.9\times 10^{-6}$.
4. **`M0` continuity across $\hat\omega_- = 1.506933$ (`tree(1.0)`):** subtracting the exact pole $1/(\nu^2-\hat\omega_-^2)$ gives `GY-pole = +0.063450, +0.059660, +0.056778, +0.054022, +0.052037, +0.049494, +0.029717, +0.000241` for $\nu = 1.40, 1.45, 1.49, 1.53, 1.56, 1.60, 2.00, 4.00$, matching `Ric-pole = +0.054029, +0.052039, +0.049496, +0.029719, +0.000254` smoothly across the pole.
5. **Euler-Lagrange spectrum verification (`hep-ph/9308310` App. A):** fixed `M`, `E`, `FP` potentials match the unsymmetrized Euler-Lagrange eigenvalues to `4.00e-15` ($K=2$), `1.07e-14` ($K=3$), `3.20e-14` ($K=5$), and `1.42e-13` ($K=10$).
6. **Unstable-mode gauge-field fraction ($M_0$ eigenfunction):**

   | Point | $m_H/m_W$ | $\hat\omega_-$ (shoot) | $\hat\omega_-$ (FD) | $f_{\rm gauge}$ | $f_{\rm Goldstone}$ |
   |---|---:|---:|---:|---:|---:|
   | `rad(0.0152473, 0.042)` | 0.206 | 1.2274 | 1.2286 | 0.9006 | 0.0994 |
   | `rad(0.022, 0.022)` | 0.266 | 1.2558 | 1.2570 | 0.9002 | 0.0998 |
   | `rad(0.025, 0.022)` | 0.276 | 1.2590 | 1.2602 | 0.9002 | 0.0998 |
   | `rad(0.050, -0.050)` | 0.514 | 1.3574 | 1.3589 | 0.8973 | 0.1027 |
   | `rad(0.150, -0.300)` | 1.026 | 1.5109 | 1.5131 | 0.8888 | 0.1112 |
   | `tree(x=0.29)` | 1.523 | 1.6245 | 1.6272 | 0.8784 | 0.1216 |

---

## 4. Radiative 3D EFT Results and Comparison to Lattice (`2506.04939`, `2508.09989`)

Full production table (`run_radiative_3d.py`, `K_base=40, K_slope=9, nu_max=6.5, n_nu=20`, [radiative_results.json](file://radiative_results.json)):

| $x$ | $y$ | mode | $\varphi_0$ | $m_H/m_W$ | $\hat\omega_-$ | $S_{\rm LO}$ | $\delta S_{29}$ | $S_{\rm cubic}$ | $\ln Z_{0,g_3}$ | $\ln\tilde\kappa_{gv}$ | $\text{tad}+S_{\rm cub}$ | $\ln\kappa_{A,gv}$ | $\mathrm{off}_A$ | $\mathrm{off}_B$ | $\ln A_{\rm dyn}$ | $\ln\tilde\Gamma_A$ | $\ln\tilde\Gamma_{\rm lat}$ | diff |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01525 | +0.032 | rad | 3.273 | 0.221 | 1.237 | 66.34 | +0.78 | 100.02 | +11.79 | +4.49 | -4.39 | +0.11 | +16.83 | +18.36 | +0.27 | -50.02 | n/a | n/a |
| 0.01525 | +0.042 | rad | 2.994 | 0.206 | 1.227 | 60.44 | +0.96 | 116.78 | +11.26 | +4.77 | -4.69 | +0.07 | +16.46 | +17.99 | +0.07 | -44.88 | n/a | n/a |
| 0.01525 | +0.050 | rad | 2.700 | 0.183 | 1.214 | 54.16 | +1.20 | 148.71 | +10.64 | +5.26 | -5.24 | +0.02 | +16.02 | +17.56 | -0.16 | -39.50 | n/a | n/a |
| 0.02200 | +0.016 | rad | 2.411 | 0.277 | 1.262 | 49.46 | -0.01 | 64.19 | +9.95 | +3.90 | -3.80 | +0.10 | +14.20 | +15.80 | -0.31 | -35.56 | -42.56 | +7.00 |
| 0.02200 | +0.020 | rad | 2.321 | 0.270 | 1.258 | 47.53 | +0.07 | 67.70 | +9.72 | +3.96 | -3.87 | +0.09 | +14.04 | +15.64 | -0.39 | -33.95 | -41.22 | +7.27 |
| 0.02200 | +0.022 | rad | 2.273 | 0.266 | 1.256 | 46.49 | +0.11 | 69.88 | +9.59 | +4.00 | -3.92 | +0.08 | +13.95 | +15.56 | -0.43 | -33.09 | -40.55 | +7.46 |
| 0.02200 | +0.028 | rad | 2.110 | 0.251 | 1.247 | 42.99 | +0.27 | 79.36 | +9.15 | +4.18 | -4.12 | +0.06 | +13.64 | +15.25 | -0.60 | -30.22 | -38.55 | +8.33 |
| 0.02200 | +0.030 | rad | 2.047 | 0.244 | 1.243 | 41.63 | +0.34 | 84.26 | +8.97 | +4.27 | -4.22 | +0.04 | +13.51 | +15.12 | -0.66 | -29.12 | -37.88 | +8.76 |
| 0.02500 | +0.010 | rad | 2.206 | 0.303 | 1.273 | 45.48 | -0.25 | 53.96 | +9.41 | +3.71 | -3.61 | +0.10 | +13.42 | +15.06 | -0.47 | -32.28 | -38.33 | +6.05 |
| 0.02500 | +0.018 | rad | 2.033 | 0.287 | 1.265 | 41.77 | -0.08 | 60.23 | +8.92 | +3.83 | -3.75 | +0.08 | +13.08 | +14.72 | -0.64 | -29.25 | -35.31 | +6.06 |
| 0.02500 | +0.022 | rad | 1.932 | 0.276 | 1.259 | 39.58 | +0.03 | 65.32 | +8.62 | +3.93 | -3.87 | +0.06 | +12.87 | +14.51 | -0.75 | -27.50 | -33.81 | +6.31 |
| 0.02500 | +0.025 | rad | 1.845 | 0.266 | 1.253 | 37.72 | +0.13 | 70.94 | +8.34 | +4.04 | -4.00 | +0.04 | +12.67 | +14.32 | -0.85 | -26.02 | -32.67 | +6.65 |
| 0.03500 | -0.020 | rad | 1.992 | 0.400 | 1.314 | 41.86 | -1.01 | 31.00 | +8.78 | +3.26 | -3.15 | +0.11 | +12.04 | +13.77 | -0.61 | -29.42 | n/a | n/a |
| 0.03500 | +0.000 | rad | 1.705 | 0.374 | 1.302 | 35.64 | -0.67 | 35.64 | +7.85 | +3.36 | -3.27 | +0.08 | +11.42 | +13.15 | -0.94 | -24.48 | n/a | n/a |
| 0.03500 | +0.010 | rad | 1.517 | 0.350 | 1.291 | 31.54 | -0.44 | 40.93 | +7.15 | +3.47 | -3.42 | +0.06 | +10.93 | +12.66 | -1.19 | -21.36 | n/a | n/a |
| 0.05000 | -0.090 | rad | 2.065 | 0.533 | 1.365 | 44.41 | -2.06 | 17.55 | +8.98 | +3.00 | -2.90 | +0.10 | +11.17 | +13.04 | -0.46 | -31.63 | -33.57 | +1.94 |
| 0.05000 | -0.050 | rad | 1.761 | 0.514 | 1.357 | 37.75 | -1.63 | 18.91 | +8.03 | +3.03 | -2.94 | +0.09 | +10.64 | +12.50 | -0.79 | -26.27 | -27.05 | +0.78 |
| 0.05000 | -0.020 | rad | 1.466 | 0.487 | 1.346 | 31.27 | -1.20 | 21.16 | +6.93 | +3.07 | -3.01 | +0.07 | +9.96 | +11.81 | -1.17 | -21.29 | -22.16 | +0.87 |
| 0.05000 | -0.010 | rad | 1.343 | 0.471 | 1.339 | 28.55 | -1.02 | 22.64 | +6.40 | +3.10 | -3.05 | +0.05 | +9.60 | +11.45 | -1.36 | -19.29 | -20.53 | +1.24 |
| 0.08000 | -0.150 | rad | 1.792 | 0.712 | 1.424 | 39.56 | -2.81 | 9.99 | +8.11 | +2.90 | -2.89 | +0.01 | +9.47 | +11.55 | -0.66 | -27.94 | n/a | n/a |
| 0.08000 | -0.100 | rad | 1.552 | 0.697 | 1.418 | 34.18 | -2.36 | 10.42 | +7.25 | +2.91 | -2.90 | +0.01 | +9.06 | +11.13 | -0.95 | -23.71 | n/a | n/a |
| 0.08000 | -0.050 | rad | 1.247 | 0.670 | 1.408 | 27.35 | -1.78 | 11.32 | +5.94 | +2.92 | -2.92 | -0.00 | +8.32 | +10.38 | -1.40 | -18.66 | n/a | n/a |
| 0.15000 | -0.450 | rad | 1.942 | 1.038 | 1.514 | 44.59 | -4.76 | 4.81 | +8.58 | +2.94 | -3.16 | -0.21 | +7.76 | +10.22 | -0.37 | -32.44 | -32.70 | +0.26 |
| 0.15000 | -0.300 | rad | 1.627 | 1.026 | 1.511 | 37.30 | -3.94 | 4.92 | +7.52 | +2.94 | -3.15 | -0.21 | +7.52 | +9.97 | -0.73 | -26.57 | -26.10 | -0.47 |
| 0.15000 | -0.200 | rad | 1.371 | 1.013 | 1.507 | 31.38 | -3.27 | 5.06 | +6.49 | +2.94 | -3.15 | -0.21 | +7.17 | +9.61 | -1.08 | -22.02 | -21.70 | -0.32 |

**Pure-tree comparisons** (for pure $S_{\rm tree}$, the cubic term is **not** in $S_{\rm LO}$, so the non-double-counted rate uses $\ln\kappa_{\rm full}$, not $\ln\kappa_{{\rm sub},A}$):

| $x$ | $y$ | $\varphi_0$ | $S_{\rm tree}$ | $\ln Z_{0,g_3}$ | $\ln\kappa_{\rm full}(m_W)$ | $\ln\kappa_{{\rm sub},A}(m_W)$ | $\ln A_{\rm dyn}$ | $\ln\tilde\Gamma(\kappa_{\rm full})$ | $\ln\tilde\Gamma(\kappa_{{\rm sub},A})$ | Lattice |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.050 | -0.050 | 1.000 | 21.86 | +4.62 | -8.10 | +4.30 | -1.85 | -27.20 | -14.80 | -27.05 ($ag_3^2=0.25$) |
| 0.080 | -0.100 | 1.118 | 24.99 | +5.28 | -3.69 | +4.19 | -1.56 | -24.97 | -17.09 | n/a |
| 0.150 | -0.300 | 1.414 | 32.68 | +6.67 | -0.37 | +3.94 | -0.99 | -27.37 | -23.05 | -26.10 ($ag_3^2=0.25$) |
| 0.290 | -0.300 | 1.017 | 24.43 | +4.69 | +1.20 | +3.51 | -1.53 | **-20.06** | -17.75 | **-18.42$\pm$0.16** (cont.) |
| 0.290 | -0.500 | 1.313 | 31.53 | +6.22 | +1.20 | +3.51 | -1.02 | -25.12 | -22.82 | n/a |
| 0.290 | -0.890 | 1.752 | 42.07 | +7.95 | +1.20 | +3.51 | -0.44 | **-33.36** | -31.05 | **$\approx$-33.8** (`rate_contours.pdf`) |

*(Values for $y=-0.890$ computed directly from `gate_bj94.json` `sm_crossover_x029`! At $x=0.290, y=-0.300$, $\ln\kappa_{\rm full}(m_W)=+1.20$ vs $\kappa=1$ giving $-21.26$; deep in the Higgs phase at $y=-0.890$, our full 1-loop prediction $-33.36$ agrees with `rate_contours.pdf` $-33.8$ to $+0.44$.)*

*Lattice fits used above (visually verified from `2506.04939` PDFs and `2508.09989` Eq. `eq:fitSph`):*
- $x=0.022$ ($ag_3^2=0.25$): $(334\pm 14)y - (47.9\pm 0.3)$, manual stat shift $+7.5$.
- $x=0.025$ (`2508.09989` Eq. `eq:fitSph`): $(377\pm 9)y - (42.1\pm 0.1)$.
- $x=0.050$ ($ag_3^2=0.25$): $(163\pm 2)y - (18.9\pm 0.1)$, manual stat shift $+10$.
- $x=0.150$ ($ag_3^2=0.25$): $(44\pm 0)y - (12.9\pm 0.2)$, manual stat shift $+8.5$.
- Continuum extrapolations (`2506.04939` `figs/climits.pdf`): at $(0.022, 0.028)$, $ag_3^2=0.25$ sits $-1.1$ (quad) to $-2.5$ (lin) above continuum; at $(0.050, -0.090)$, $-0.5$ to $-1.1$; at $(0.290, -0.300)$, $-18.42\pm 0.16$ (quad) / $-18.51\pm 0.27$ (lin).

### 4.1 Tachyonic Barrier/Core Modes in Homogeneous 1-Loop Potential vs. Full Spectrum

| Benchmark | $m_{H,\min}^2/m_W^2$ | $m_{G,\min}^2/m_W^2$ | $\ln\kappa_{\rm gauge}^{\rm hom}$ | $\mathrm{Re}\,\ln\kappa_{\rm Gold}^{\rm hom}$ | $\mathrm{Re}\,\ln\kappa_H^{\rm hom}$ | $\mathrm{Im}\,\ln\kappa^{\rm hom}$ | $B-A$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(0.01525, +0.042)` | -0.016 | +0.017 | -58.39 | -59.53 | -0.39 | 0.0007 | +1.53 |
| `(0.02200, +0.022)` | -0.025 | +0.014 | -34.94 | -36.08 | -0.46 | 0.0009 | +1.61 |
| `(0.02500, +0.022)` | -0.027 | +0.020 | -32.66 | -33.80 | -0.50 | 0.0011 | +1.64 |
| `(0.03500, +0.000)` | -0.047 | -0.004 | -17.82 | -18.97 | -0.59 | 0.0013 | +1.73 |
| `(0.05000, -0.050)` | -0.095 | -0.068 | -9.46 | -10.60 | -0.71 | 0.0019 | +1.86 |
| `(0.15000, -0.300)` | -0.465 | -0.457 | -2.46 | -3.59 | -1.32 | 0.0177 | +2.45 |

The homogeneous Higgs curvature turns tachyonic inside the barrier everywhere (and Goldstone for $y<0$), yielding a tiny imaginary part ($\mathrm{Im}\,\ln\kappa^{\rm hom} = 0.0007\text{--}0.0013$ for $x\le 0.035$, $0.0177$ at $x=0.150$). In the **exact inhomogeneous fluctuation operator**, the kinetic barrier lifts all homogeneous tachyonic modes: spectral checks confirm **strictly 1 negative mode (`M0`) and 0 in `E0, FP0, FP1, M2`** across all points.

### 4.2 Freeze-Out Curve $y_f(x)$ and Washout Threshold $\bar x$

Using the SM freeze-out condition of `2506.04939` Eq. `rate_freeze_cond` ($\ln\tilde\Gamma_f = -33.80\pm 0.50$), we compute $y_f(x)$ both at **fixed $y$** (raw) and at **fixed $\delta y = y_c - y$** using the analytic NLO shift $\Delta y_c^{\rm NLO} = y_c^{\rm NLO} - y_c^{\rm LO}$ from `2205.07238` App. B ($\mu_3 = g_3^2$): $y_c^{\rm NLO} = \frac{1-\frac{51}{2}x\ln\tilde\mu_3}{128\pi^2 x}$, $\tilde\mu_3 = e^{11/34-(42/34)\ln(3/2)}\cdot 8\pi x$.

| $x$ | $y_c^{\rm LO}$ | $\Delta y_c^{\rm NLO}$ | $y_f({\rm LO}_{29})$ | $y_f({\rm NLO}_A)$ | $y_f({\rm NLO}_A)+\Delta y_c^{\rm NLO}$ | $y_f({\rm NLO}_B)$ | $y_f({\rm NLO}_B)+\Delta y_c^{\rm NLO}$ | $y_f({\rm lat})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.018 | +0.0440 | +0.0196 | none | +0.0406 [+.0400,+.0413] | +0.0602 | +0.0384 | +0.0580 | +0.0623 |
| 0.020 | +0.0396 | +0.0175 | +0.0440 | +0.0306 [+.0296,+.0315] | +0.0480 | +0.0274 | +0.0448 | +0.0510 |
| 0.022 | +0.0360 | +0.0155 | +0.0386 | +0.0203 [+.0191,+.0215] | +0.0359 | +0.0164 | +0.0319 | +0.0397 |
| 0.025 | +0.0317 | +0.0130 | +0.0305 | +0.0055\* [+.0056,+.0070] | +0.0185 | +0.0033 | +0.0162 | +0.0227 |
| 0.028 | +0.0283 | +0.0107 | +0.0223 | -0.0090\* [-.0082,-.0071] | +0.0017 | -0.0111 | -0.0004 | +0.0058 |
| 0.030 | +0.0264 | +0.0093 | +0.0169 | -0.0148 [-.0162,-.0134] | -0.0055 | -0.0194 | -0.0101 | -0.0055 |
| 0.033 | +0.0240 | +0.0074 | +0.0087 | -0.0263 [-.0279,-.0248] | -0.0190 | -0.0315 | -0.0242 | -0.0225 |
| 0.040 | +0.0198 | +0.0035 | -0.0103 | -0.0549 [-.0570,-.0528] | -0.0514 | -0.0623 | -0.0588 | n/a |
| 0.050 | +0.0158 | -0.0010 | -0.0375 | -0.0978 [-.1009,-.0947] | -0.0989 | -0.1095 | -0.1105 | $\approx$-0.0914 |

*(\*At $x=0.025$ and $0.028$, the central root fell marginally below the `lo_b` spline edge; linear interpolation from the production `benchmarks` table at $x=0.025$ (`y=0.010: -32.28, y=0.018: -29.25`) gives $+0.0060$, squarely inside `[+0.0056, +0.0070]`.)*

Linear fits on $x\in[0.018, 0.033]$ intersected with the lattice percolation curve $y_p(x)\approx -1.076 x + 0.0496$ (`2506.04939` `figs/yp_yf_yc.pdf`):
- `LO_29` ($x\ge 0.020$): slope $-2.717$, intercept $+0.0984$, $\bar x = 0.0297$.
- `NLO_A` raw (fixed $y$): slope $-4.517$, intercept $+0.1203$, **$\bar x = 0.0205$** (Scheme B: $\bar x = 0.0198$).
- `NLO_A` $+\Delta y_c^{\rm NLO}$ (fixed $\delta y$): slope $-5.330$, intercept $+0.1540$, **$\bar x = 0.0245$** (Scheme B: $\bar x = 0.0238$).
- Lattice (`2506.04939` `figs/yp_yf_yc.pdf`): $y_f = (-5.65\pm 0.14)x + (0.164\pm 0.004)$, **$\bar x = 0.0251^{+0.0012}_{-0.0002}$**.

**Diagnostic caveat on $\Delta y_c^{\rm NLO}$ vs. $\Delta y_c^{\rm lat}$:** At $x=0.022, 0.025$, $y_c^{\rm NLO}$ ($0.0515, 0.0446$) overshoots $y_c^{\rm lat}$ ($\approx 0.0470, 0.0401$) by $\approx 0.0045$. Shifting by $\Delta y_c^{\rm lat}$ instead (`+0.0110, +0.0084`) gives $y_f = +0.0313$ (vs $+0.0397$) at $x=0.022$ and $+0.0144$ (vs $+0.0227$) at $x=0.025$ — i.e., at $(0.022, 0.022)$, $\ln\tilde\Gamma_A - \ln\tilde\Gamma_{\rm lat}(0.25) - 334\Delta y_c^{\rm lat} = +7.46 - 3.67 = +3.79$ (`+4.9` to `+6.3` vs continuum `climits.pdf`).

---

## 5. Limitations and Open Pieces

1. **Missing two-loop / higher-order action corrections at small $x$:** Closing the remaining $+3.8$ (vs $ag_3^2=0.25$) to $+4.9\text{--}+6.3$ (vs continuum `climits.pdf`) residual at $x\le 0.025$ (and $+2.4\text{--}+3.0$ at $x=0.050$) requires a full gauge-invariant 2-loop computation of the sphaleron action (simultaneously including $\delta m_3^2/y_c$, the $-(11g_3/16\pi m_W)|\partial\phi|^2$ kinetic renormalization of `2205.07238` App. B, and the N$^2$LO–N$^4$LO Higgs condensate shift; pure 2-loop $V_{\rm LO}+V_{\rm NLO}$ at $\mu_3=g_3^2$ overshoots `phi2_contours.pdf`).
2. **Non-ideal dynamical prefactor & cooling dependence:** The lattice statistical/dynamical split in `2506.04939` is cooling-dependent, so comparing $\ln\tilde\Gamma_{\rm stat}$ to `+7.5, +10, +8.5` is qualitative; only the full rate $\ln\tilde\Gamma$ is cooling-independent. Ideal overdamped Langer dynamics ignores the $\approx 10\text{--}12\%$ Goldstone component of `M0`, multiple barrier crossings, and $\mathcal{O}(1/\ln(1/g))$ corrections.
3. **Literature discrepancy vs. `hep-th/9402078` Table 1:** While we proved that fixing the two printed `hep-ph/9308310` App. A typos ($V^M_{25}, V^M_{45}$) and `M0` GY normalization matches `hep-ph/9308310`'s own Euler-Lagrange equations to $4\times 10^{-15}$ and exact 3D Seeley-DeWitt $a_2$ to $0.28\%\text{--}0.34\%$, our exact 4D static $\ln\kappa_{gv}$ lies $+1.36\text{ to }+1.47$ above `hep-th/9402078` Table 1 (and closer to `CLMW` and $\Phi^3$). Independent confirmation of this historical $+1.4$ shift in the 4D static limit would be a valuable standalone follow-up.
4. **Data access & scope:** Zenodo dataset `10.5281/zenodo.15599387` returned HTTP 403 (anti-bot gate, not bypassed); lattice comparisons rely on published fits in `2506.04939` and `2508.09989` and direct visual inspection of `2506.04939` PDF figures. Results cover minimal 3D $\mathrm{SU}(2)$+Higgs EFT only (no $A_0^a$, no $U(1)_Y$, no light BSM fields).

---

## 6. Reproducibility & Files

All files reside in `submission/PC-011328/` (run strictly single-threaded):
- [bj_potentials.py](file://bj_potentials.py) — symmetric partial-wave fluctuation potentials for arbitrary $V(\rho)$ (incl. $V^M_{25}$ and $V^M_{45}$ fixes).
- [sphaleron_solver.py](file://sphaleron_solver.py) — BVP sphaleron solver, Derrick check, negative-mode shooting, Python GY reference (incl. $s$-independent Frobenius normalization fix).
- [bj_det_core.cpp](file://bj_det_core.cpp) / `libbj_det.so` — C++17 Riccati log-derivative + variational engine (with fixed GY matrix fallback for `M0` poles/flips, and fixed $V^M_{25}, V^M_{45}$).
- [compute_det.py](file://compute_det.py) — per-$K$ tadpole subtraction, $c_{f^2} f_{2,K}$ acceleration with $C_4/C_6$ tail fit, $(P,Q)$ zero-mode solver, homogeneous 3D 1-loop integral.
- [run_gates.py](file://run_gates.py) $\to$ [gate_bj94.json](file://gate_bj94.json).
- [run_extra_checks.py](file://run_extra_checks.py) $\to$ [extra_checks.json](file://extra_checks.json).
- [run_radiative_3d.py](file://run_radiative_3d.py) $\to$ [radiative_results.json](file://radiative_results.json).

```bash
g++ -O3 -shared -fPIC -std=c++17 submission/PC-011328/bj_det_core.cpp -o submission/PC-011328/libbj_det.so
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011328/run_gates.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011328/run_extra_checks.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011328/run_radiative_3d.py
```

### Opened Sources Cited
- J. Baacke and S. Junker, `hep-ph/9308310` (*Phys. Rev. D* 49, 2055 (1994))
- J. Baacke and S. Junker, `hep-th/9402078` (*Phys. Rev. D* 50, 4227 (1994))
- Y. Burnier, M. Laine, and M. Shaposhnikov, `hep-ph/0511246` (*JCAP* 02, 007 (2006))
- O. Gould, S. Güyer, and K. Rummukainen, `2205.07238` (*Phys. Rev. D* 106, 114507 (2022))
- X.-X. Li et al., `2506.01585` (2025)
- J. Annala, K. Rummukainen, and T. V. I. Tenkanen, `2506.04939` (2025)
- `2508.09989` (sphaleron review/EWBG section `sphaleron.tex`, Eq. `eq:fitSph`)
- Y. Wu, `2607.24026` (`Thesis.tex`, zero-mode $(P,Q)$ ODEs & scaling appendix)

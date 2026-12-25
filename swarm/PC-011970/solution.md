# PC-011970: Coupled Metric–Scalar QNM Spectrum of Rapidly Rotating Black Holes ($\chi \ge 0.95$) in dCS and Shift-Symmetric sGB Gravity

**Verdict:** `partial` (leading-order perturbative $O(\zeta)$ coupled metric–scalar spectrum on exact non-slowly-rotating spectral backgrounds through $\chi = 0.98$ (plus converged fixed-$(\kappa,\Omega_H)$ background at $\chi = 0.99$; $\chi=0.99$ QNM production pending beyond cutoff), with background regularity, EFT validity bounds, DM/ZDM damping ratios, and longest-lived branch identification; finite-coupling non-perturbative EdGB/EsGB beyond $O(\zeta)$ and overtones $n \ge 1$ remain open).

## 1. Action, Conventions, and Equivalence to EdGB at $O(\zeta)$

In geometric units $G = c = M = 1$ with metric signature $(-,+,+,+)$, we consider the two quadratic curvature-coupled scalar-tensor theories in the unified normalization of Refs. `2407.20760`, `2412.09377`, `2503.11759`, `2604.02214`, `2608.05268`, and `2610.16054`:
$$
S_q = \frac{1}{16\pi} \int d^4x \sqrt{-g} \left[ R - \frac{1}{2}(\nabla \varphi_q)^2 + \alpha_q \varphi_q \mathcal{Q}_q \right],
$$
where $q \in \{\mathrm{sGB}, \mathrm{dCS}\}$, $\mathcal{Q}_{\mathrm{sGB}} = R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma} - 4 R_{\mu\nu}R^{\mu\nu} + R^2$ (Gauss–Bonnet invariant), $\mathcal{Q}_{\mathrm{dCS}} = \tilde{R}_{\mu\nu\rho\sigma} R^{\mu\nu\rho\sigma}$ (Pontryagin density) with $\tilde{R}^{\mu\nu}{}_{\rho\sigma} = \frac{1}{2}\varepsilon^{\mu\nu\alpha\beta} R_{\alpha\beta\rho\sigma}$, and in right-handed Boyer–Lindquist coordinates $(t, r, \chi = \cos\theta, \phi)$ the Levi-Civita convention is $[t r \chi \phi] = +1$, i.e., $\varepsilon^{t r \chi \phi} = +1/\sqrt{-g}$. Defining the rescaled scalar $\vartheta = \varphi_q / \alpha_q$ and dimensionless coupling $\zeta = \alpha_q^2 / M^4 = (\ell/M)^4$ (noting $\zeta = \xi^2$ in `2412.09377`), the trace-reversed field equations are
$$
R_\mu{}^\nu + \zeta S_\mu{}^\nu[g, \vartheta] = 0, \qquad \Box_g \vartheta + \mathcal{Q}_q[g] = 0,
$$
where $S_\mu{}^\nu = \mathcal{A}_\mu{}^\nu - \frac{1}{2}(\nabla_\mu \vartheta)(\nabla^\nu \vartheta)$, with:
- **sGB:** $\mathcal{A}_\mu{}^\nu = \left(\delta^{\nu\sigma\alpha\beta}_{\mu\lambda\gamma\delta} - \frac{1}{2}\delta^\nu_\mu \delta^{\eta\sigma\alpha\beta}_{\eta\lambda\gamma\delta}\right) R^{\gamma\delta}{}_{\alpha\beta} \nabla^\lambda \nabla_\sigma \vartheta$, evaluated identically via the 4D Lorentzian identity $\delta^{\nu\sigma\alpha\beta}_{\mu\lambda\gamma\delta} = \epsilon^{\nu\sigma\alpha\beta}_{\rm sym} \epsilon_{\mu\lambda\gamma\delta}^{\rm sym}$ (valid on non-vacuum perturbed metrics as well as Kerr).
- **dCS:** $-\frac{1}{4}\mathcal{A}^{\mu\nu} = (\nabla_\sigma \vartheta)\varepsilon^{\sigma\delta\alpha(\mu|}\nabla_\alpha R^{|\nu)}{}_\delta + (\nabla_\sigma \nabla_\delta \vartheta)\tilde{R}^{\delta(\mu\nu)\sigma}$ (the Ricci-gradient term vanishes identically on both Kerr and linearized GR QNMs).

**Equivalence to EdGB at $O(\zeta)$:** For Einstein–dilaton–Gauss–Bonnet gravity with $f(\varphi) = \alpha e^{-\varphi} = \alpha(1 - \varphi + O(\varphi^2))$, the constant term multiplies the topological invariant $\mathcal{Q}_{\mathrm{sGB}}$ and does not affect the equations of motion, while $\vartheta = -\varphi/\alpha$ obeys the identical linearized equations and $O(\zeta)$ metric backreaction as shift-symmetric EsGB (up to an irrelevant sign flip of $\varphi$). Consequently, all $O(\zeta)$ coupled gravity-led and scalar-led QNM shifts reported here for shift-symmetric sGB apply equally to EdGB at $O(\zeta)$.

## 2. Numerical Formulation and Three Crucial Mathematical/Numerical Findings

All calculations are implemented in pure Python/NumPy/SciPy inside `submission/PC-011970/`:
- `background.py`: 2D Chebyshev–Legendre spectral collocation solver for $\vartheta^{(0)}(r, \chi)$ and $H_1, H_2, H_3, H_4(r, \chi)$ in the Boyer–Lindquist ansatz of `2608.05268`, supporting both fixed physical ADM charges (`fix_adm=True`) and fixed horizon surface gravity / angular velocity (`fix_adm=False`), with exact complex-step Ricci Jacobians and exact BLAS-backed Levi-Civita contractions.
- `qnm_solver.py`: Hyperboloidal ingoing-Kerr $(v, r, \theta, \varphi_{\rm in})$ Galerkin–collocation coupled QNM solver using real spin-weighted spherical harmonics (`swsh_real`, `tensor_angular_basis`, `scalar_angular_basis`) on Chebyshev–Gauss radial nodes $y = r_+/r \in (0,1)$, factoring $A(r) = e^{i\omega F_\zeta(r)}/r$, and solving the exact block-triangular $O(\zeta)$ system:
  - **Gravity-led:** $\mathbf{Q}_s(\omega_0)\mathbf{v}_s^{(0)} = -\mathbf{Q}_g(\omega_0)\mathbf{v}_g^{(0)}$, then $\mathbf{E}_0(\omega_0)\mathbf{v}_g^{(1)} + \omega_g^{(1)}\partial_\omega\mathbf{E}_0(\omega_0)\mathbf{v}_g^{(0)} = -\left[(\partial_\zeta\mathbf{E} + \mathbf{S}_g)\mathbf{v}_g^{(0)} + \mathbf{S}_s\mathbf{v}_s^{(0)}\right]$.
  - **Scalar-led:** $\mathcal{R}^{(1)}(\omega_0)\mathbf{v}_g^{(1)} = -\mathbf{S}_s(\omega_0)\mathbf{v}_s^{(0)}$, then $\mathbf{Q}_s(\omega_0)\mathbf{v}_s^{(1)} + \omega_s^{(1)}\partial_\omega\mathbf{Q}_s(\omega_0)\mathbf{v}_s^{(0)} = -\mathbf{Q}_s^{(1)}(\omega_0)\mathbf{v}_s^{(0)} - \mathbf{Q}_g(\omega_0)\mathbf{v}_g^{(1)}$.
- `run_production.py` & `fix_and_converge.py`: Production sweep, literature validation, fixed-$(\kappa,\Omega_H)$ ADM rescaling, and convergence suite.
- `build_report_tables.py`: Rebuilds all tables directly from `data/{spectrum,validation,convergence}.json`.

### Key Technical Results Discovered & Resolved

1. **Orientation sign under Boyer–Lindquist to ingoing Kerr transformation (dCS):**
   Because $\chi = \cos\theta \implies d\chi = -\sin\theta\,d\theta$, the coordinate map $(t, r, \chi, \phi) \to (v, r, \theta, \varphi_{\rm in})$ has negative Jacobian determinant $\det(\partial x_{\rm BL}/\partial x_{\rm in}) = -\sin\theta < 0$. Keeping $\varepsilon^{v r \theta \varphi_{\rm in}} = -1/\sqrt{-g}$ (`eps_sign=-1.0`) is mandatory in ingoing coordinates; failing to flip this sign flips the sign of $P$, $S_{\rm dCS}$, and $S_g$ (giving `max|Ric^(1)+S| = 8.95` instead of `1.93e-12`, and flipping the sign of `dw_Sg`!). After this fix, dCS satisfies the ingoing background field equations to $1.93 \times 10^{-12}$ (scalar equation to $1.03 \times 10^{-14}$) and reproduces `2503.11759`/`2610.16054` across all tested spins.

2. **Harmonic-gauge Fredholm obstruction in same-parity scalar-led QNMs (sGB):**
   On any Ricci-flat Kerr spacetime at a Kerr scalar QNM frequency $\omega_s^{(0)}$ ($\Box_0 \phi_s = 0$), the harmonic-gauge reduced tensor wave operator $\mathcal{L}^{\rm red}[h] = \Box_0 h_{\mu\nu} + 2 R_{\mu\alpha\nu\beta} h^{\alpha\beta}$ has an **exact 2-dimensional kernel** in the scalar's reflection-parity sector:
   - $h^{(1)}_{\mu\nu} = 2\nabla_\mu \nabla_\nu \phi_s$ (pure diffeomorphism, $C_\mu[h^{(1)}] = 0$), and
   - $h^{(2)}_{\mu\nu} = g_{\mu\nu}\phi_s$ (pure trace mode, $C_\mu[h^{(2)}] = -\nabla_\mu\phi_s \ne 0$).
   In sGB, the trace-reversed source satisfies $\mathrm{tr}(S_s[v_s]) \ne 0$ and has a nonzero Fredholm pairing with the left null vector of $\mathbf{Q}_s(\omega_s^{(0)})$ (measured $|\mathbf{l}_s^T \mathrm{tr}(S_s)| / (\|\mathbf{l}_s\|\|\mathrm{tr}(S_s)\|) = 0.0608$ for Schwarzschild $(2,2,0)$), obstructing a smooth harmonic-gauge solution of $\mathcal{L}^{\rm red}[h] = -2 S_s[v_s]$ at $\omega = \omega_s^{(0)}$ (causing `pinv(E_0)` to retain a $0.020$ real error and finite-$\zeta$ harmonic-gauge Newton iterates to develop a $1/\zeta$ trace pole).
   Replacing $\mathbf{E}_0$ with the **exact unreduced linearized Ricci operator** $\mathcal{R}^{(1)} = -2\Sigma R_{\mu\nu}^{(1)}/(l_\mu l_\nu)$ solved by row-scaled SVD (`use_unreduced=True`) eliminates this obstruction entirely:
   - It is invariant across `rcond` $\in \{10^{-6}, 10^{-8}, 10^{-10}\}$ to all printed digits (residual $\sim 10^{-7}$–$10^{-6}$).
   - On sGB Schwarzschild and spinning scalar-led modes it agrees with an independent **ingoing radiation gauge** solve ($h_{r\mu} = 0$, zero differential gauge constraints) to $5\times 10^{-6}$–$2\times 10^{-4}$.
   - On dCS $(2,2,0)$ scalar-led at $a=0.5$ (opposite parity, where harmonic $\mathbf{E}_0$ is non-singular), unreduced $\mathcal{R}^{(1)}$ agrees with harmonic $\mathbf{E}_0$ to $1.0\times 10^{-5}$ (`0.679177 - 0.029849i` vs `0.679167 - 0.029842i`).

3. **Fixed-$(\kappa, \Omega_H)$ background conditioning + exact ADM rescaling at $\chi \ge 0.95$:**
   At $\chi = 0.99$ ($\kappa_0 = 0.0618$), direct fixed-ADM collocation (`fix_adm=True`) suffers severe boundary-layer ill-conditioning ($\mathrm{cond} \approx 1.9 \times 10^9$, zeroth-law spread $\sim 2.8 \times 10^{-7}$, `offgrid_rel` $\approx 1.1\times 10^{-4}$ at $(70,22)$), polluting $\partial_\zeta \mathbf{E}$ near the horizon and causing `dw_bg` to drift sharply at $\chi = 0.99$. Switching to the `2608.05268` fixed-$(\kappa, \Omega_H)$ boundary conditions (`fix_adm=False`) drops the condition number by $2\times 10^4\times$ to $9.4\times 10^4$, improves zeroth-law constancy to $6.4\times 10^{-13}$, and drops `offgrid_rel` to $4.1\times 10^{-7}$ at $(48,16)$. We then map QNM shifts and curvature diagnostics **exactly** to fixed physical ADM charges $(M=1, J=a)$ using:
   - Outgoing radial phase: $F_\zeta'(r) = 2(1 + \frac{1}{2}\zeta c_\infty) + \frac{4(1 + \zeta\,\delta M_{\rm ADM})}{r}$ (verified directly against $2g^{vr}/g^{rr}$ to 6 digits).
   - Frequency shift: $M\omega^{(1)}|_{M=1,J=a} = M\omega^{(1)}|_{\kappa,\Omega_H} + \delta M_{\rm ADM}\,\omega_0(a) - (\delta J_{\rm ADM} - 2a\,\delta M_{\rm ADM})\,\frac{d\omega_0}{da}$.
   - Horizon invariants: $K^{(1)}|_{M,J} = K^{(1)}|_{\kappa,\Omega_H} - (-4\,\delta M\,K_0 + \delta a_{\rm eff} K_0')$, $\mathcal{R}_{\hat\chi\hat\chi}^{(1)}|_{M,J} = \mathcal{R}_{\hat\chi\hat\chi}^{(1)}|_{\kappa,\Omega_H} - (-2\,\delta M\,\mathcal{R}_0 + \delta a_{\rm eff} \mathcal{R}_0')$.
   At $\chi = 0.5$ $(20,6)$ this reproduces `fix_adm=True` to `4.8e-6` (dCS) / `2.7e-6` (sGB) on `220_A`, `1.7e-6` / `2.4e-6` on `S220`, `4.14e-4` (dCS) / `2.93e-3` (sGB) on `220_P`, `9.9e-4` / `1.1e-3` on `K1_eq` (evaluated at $r_+\times 1.0005$ rather than strictly $r_+$), and `3.3e-8` / `4.0e-9` on $\mathcal{R}_{\hat\chi\hat\chi}^{(1)}$ (while improving `220_P` accuracy; at $(24,7)$ dCS `220_P` hits `-0.098651 - 0.076386i` with $\epsilon_C = 6.0\times 10^{-7}$).

## 3. Background Regularity and EFT Validity (Connection to `2608.05268`)

At any strictly sub-extremal spin $\chi \le 0.99$, the horizon surface gravity remains bounded away from zero ($\kappa_0 = 0.1190$ at $\chi=0.95$, $0.0928$ at $\chi=0.97$, $0.0830$ at $\chi=0.98$, $0.0618$ at $\chi=0.99$). Thus the $O(\zeta)$ spectral rotating backgrounds in **both** dCS and shift-symmetric sGB (and EdGB at $O(\zeta)$) are globally smooth and regular across the entire exterior and horizon — the logarithmic scalar divergence $\vartheta_{l=0} \sim 4\ln\kappa$ and $\kappa^{-2}$ tidal divergence of `2608.05268` appear asymptotically as $\kappa \to 0$, producing rapid but still finite growth of $K^{(1)}$, $\mathcal{R}_{\hat\chi\hat\chi}^{(1)}$, and $\delta\kappa/\kappa_0$ at $\chi \ge 0.95$. Our solver independently reproduces the `2608.05268` zero-crossings of the equatorial orthonormal polar tidal force $\mathcal{R}_{\hat\chi\hat\chi}^{(1)}$ near $\kappa \approx 0.12$ (dCS: $-3.27$ at $\chi=0.95$ to $+93.2$ at $\chi=0.98$) and $\kappa \approx 0.09$–$0.10$ (sGB: $+43.2$ at $\chi=0.95$ to $-41.1$ at $\chi=0.98$).

Note on `sGB a=0` residual diagnostic: in the initial `spectrum.json`, `sGB a=0` printed `offgrid_rel=0.645` because the `(1,2)` component of $S_\mu{}^\nu$ vanishes identically by spherical symmetry and dividing $7.94\times 10^{-13}$ rounding noise by the floor `env=1e-12` gives $O(0.7)$. Its actual `pde_res = 1.03e-14`, `offgrid_abs = 7.94e-13`, scalar charge $Q = 2.000000000000$, and exact surface-gravity shift $\delta\kappa/\kappa_0 = 0.608333333355$ (exact $49/80 - 1/240 = 0.608333333333$).

## 4. Quantitative Results & Validation Tables

### 4.1 Background Regularity & EFT Validity (Fixed physical $M=1, J=a$)

*(Note: `dCS` at $\chi=0.95, 0.97$ used fixed-$(\kappa,\Omega_H)$ + exact ADM rescaling (`kO->ADM`); remaining spins shown used `fix_adm=True` (`ADM`). `sGB` $\chi=0$ `offgrid_rel=0.645` divides `7.94e-13` rounding noise in the identically zero `(1,2)` component by floor `1e-12`, while `pde_res=1.03e-14` and `offgrid_abs=7.94e-13`.)*

| Theory | $\chi$ | BC | $r_+$ | $\kappa_0$ | $\Omega_0$ | $\vartheta(r_+,\tfrac{1}{2})$ | $\delta\kappa/\kappa_0$ | $\delta\Omega_H/\Omega_H$ | $K^{(1)}(r_+,0)$ | $\mathcal{R}_{\hat\chi\hat\chi}^{(1)}$ | $\zeta_K$ | $\zeta_{\mathcal{R}}$ | $\zeta_{\max}$ | $\ell_{\max}/M$ | residual |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| dCS | 0.00 | ADM | 2.0000 | 0.2500 | 0.0000 | +0.0000 | +0.0000 | +0.0000 | +0 | +0 | inf | inf | inf | inf | 0.0e+00 |
| dCS | 0.50 | ADM | 1.8660 | 0.2321 | 0.1340 | -0.5189 | +0.3769 | -1.6135 | -2.32 | -1.08 | 0.489 | 0.0306 | 0.0306 | 0.4183 | 1.1e-09 |
| dCS | 0.80 | ADM | 1.6000 | 0.1875 | 0.2500 | -1.1011 | +1.8774 | -1.9152 | -33.7 | -6.88 | 0.085 | 0.0266 | 0.0266 | 0.4040 | 2.3e-09 |
| dCS | 0.90 | ADM | 1.4359 | 0.1518 | 0.3134 | -1.4773 | +4.5793 | -2.5639 | -150 | -12.5 | 0.0365 | 0.032 | 0.032 | 0.4228 | 1.3e-08 |
| dCS | 0.95 | kO->ADM | 1.3122 | 0.1190 | 0.3620 | -1.7634 | +10.7036 | -3.7983 | -488 | -3.27 | 0.0193 | 0.213 | 0.0193 | 0.3725 | 2.2e-08 |
| dCS | 0.97 | kO->ADM | 1.2431 | 0.0978 | 0.3902 | -1.9077 | +19.7621 | -5.2145 | -981 | +32.8 | 0.0133 | 0.029 | 0.0133 | 0.3393 | 6.7e-08 |
| dCS | 0.98 | ADM | 1.1990 | 0.0830 | 0.4087 | -1.9833 | +31.8527 | -6.7209 | -1.57e+03 | +93.1 | 0.0103 | 0.0125 | 0.0103 | 0.3187 | 5.9e-06 |
| sGB | 0.00 | ADM | 2.0000 | 0.2500 | 0.0000 | +1.8333 | +0.6083 | -0.0000 | +4.06 | +0 | 0.185 | inf | 0.185 | 0.6556 | 7.9e-13 (abs) |
| sGB | 0.50 | ADM | 1.8660 | 0.2321 | 0.1340 | +1.7981 | +0.4945 | +0.8330 | +6.97 | +3.92 | 0.163 | 0.00846 | 0.00846 | 0.3033 | 3.8e-10 |
| sGB | 0.80 | ADM | 1.6000 | 0.1875 | 0.2500 | +1.5208 | +0.7191 | +0.0176 | +19.8 | +15.7 | 0.145 | 0.0117 | 0.0117 | 0.3287 | 8.4e-09 |
| sGB | 0.90 | ADM | 1.4359 | 0.1518 | 0.3134 | +1.0490 | +2.5426 | -1.1695 | +31.9 | +32.6 | 0.172 | 0.0122 | 0.0122 | 0.3325 | 1.9e-08 |
| sGB | 0.95 | ADM | 1.3122 | 0.1190 | 0.3620 | +0.3420 | +8.7277 | -3.1535 | +17.3 | +43.2 | 0.543 | 0.0161 | 0.0161 | 0.3562 | 6.1e-07 |
| sGB | 0.97 | ADM | 1.2431 | 0.0978 | 0.3902 | -0.3117 | +19.4953 | -5.3463 | -54.6 | +21.6 | 0.238 | 0.0441 | 0.0441 | 0.4582 | 3.0e-06 |
| sGB | 0.98 | ADM | 1.1990 | 0.0830 | 0.4087 | -0.8970 | +35.0267 | -7.6682 | -191 | -41.2 | 0.0845 | 0.0282 | 0.0282 | 0.4098 | 9.3e-06 |

*(Excluded from main table: `dCS` $\chi=0.99$ `fix_adm=True` had `offgrid_rel=1.08e-4`, `cond=1.9e9`, `dk` drifted `70.47->69.19`, `S220_hd=0.13`, `220P=-34.9+52.3i`; its `fix_adm=False` background is cleanly converged at $(48,16)$ with `offgrid_rel=4.06e-7`, `cond=9.44e4`, `dkappa_rel=+70.4738`, `dOmega_rel=-10.2794`, `dk_sp=6.4e-13`, while QNM production at $\chi=0.99$ did not finish before the 10:30 EST cutoff.)*

### 4.2 Coupled $O(\zeta)$ Gravity-Led QNM Shifts ($M=1, J=a$; flagged spurious-seed rows omitted)

#### dCS Gravity-Led
| $\chi$ | Mode | $(N,K)$ | $M\omega_0$ | $M\omega_A^{(1)}$ | $M\omega_P^{(1)}$ | $\omega_{I,A}^{(1)}/\omega_{I,0}$ | $\omega_{I,P}^{(1)}/\omega_{I,0}$ | $\zeta_{\rm ZDM/D}$ | $\epsilon_{C,A}$ | $\epsilon_{C,P}$ |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | (2,2,0) | (20,6) | +0.37367 -0.08896i | -0.2461 -0.1256i | +0.0000 +0.0000i | +1.412 | -0.000 | 0.7083 | 7.6e-08 | 9.0e-06 |
| 0 | (3,3,0) | (20,6) | +0.59944 -0.09270i | -0.9142 -0.1652i | +0.0000 -0.0000i | +1.782 | +0.000 | 0.5613 | 8.5e-09 | 1.0e-06 |
| 0 | (2,1,0) | (20,6) | +0.37366 -0.08896i | -0.0000 +0.0000i | -0.2461 -0.1256i | -0.000 | +1.412 | 0.7083 | 9.0e-06 | 7.2e-08 |
| 0 | (3,2,0) | (20,6) | +0.59944 -0.09270i | -0.0000 -0.0000i | -0.9142 -0.1652i | +0.000 | +1.782 | 0.5613 | 1.0e-06 | 8.0e-09 |
| 0.5 | (2,2,0) | (20,6) | +0.46412 -0.08564i | -0.5651 -0.1506i | -0.0998 -0.0769i | +1.759 | +0.897 | 0.5685 | 1.5e-07 | 5.9e-06 |
| 0.5 | (3,3,0) | (20,6) | +0.74092 -0.08868i | -1.8009 -0.1098i | -0.1559 -0.0799i | +1.238 | +0.901 | 0.8080 | 1.2e-08 | 6.2e-07 |
| 0.5 | (2,1,0) | (20,6) | +0.42063 -0.08617i | +0.0236 -0.0433i | -0.3703 -0.1354i | +0.503 | +1.572 | 0.6362 | 9.0e-06 | 1.9e-05 |
| 0.5 | (3,2,0) | (20,6) | +0.69344 -0.08928i | -0.0010 -0.0613i | -1.3501 -0.1041i | +0.687 | +1.165 | 0.8580 | 8.8e-07 | 3.4e-07 |
| 0.8 | (2,2,0) | (20,6) | +0.58602 -0.07563i | -1.0302 -0.1192i | -0.6980 -0.1042i | +1.576 | +1.378 | 0.6347 | 3.9e-07 | 7.3e-06 |
| 0.8 | (3,3,0) | (20,6) | +0.92188 -0.07700i | -2.9879 +0.0374i | -1.1172 -0.1274i | -0.486 | +1.655 | 0.6043 | 7.4e-08 | 8.2e-07 |
| 0.8 | (2,1,0) | (20,6) | +0.48023 -0.07795i | +0.0802 -0.2106i | -0.5279 -0.1082i | +2.702 | +1.388 | 0.3700 | 1.5e-05 | 5.5e-05 |
| 0.8 | (3,2,0) | (20,6) | +0.80678 -0.07905i | +0.0144 -0.2155i | -1.6022 -0.0054i | +2.726 | +0.068 | 0.3668 | 1.6e-06 | 1.5e-06 |
| 0.9 | (2,2,0) | (22,7) | +0.67161 -0.06487i | -1.6101 -0.2371i | -1.5214 -0.1084i | +3.655 | +1.671 | 0.2736 | 2.4e-07 | 2.7e-06 |
| 0.9 | (3,3,0) | (22,7) | +1.04464 -0.06546i | -3.9504 -0.0706i | -2.5058 -0.0705i | +1.079 | +1.077 | 0.9270 | 8.4e-08 | 2.6e-07 |
| 0.9 | (2,1,0) | (22,7) | +0.51629 -0.06980i | +0.0468 -0.3775i | -0.7053 -0.1832i | +5.409 | +2.624 | 0.1849 | 7.3e-06 | 2.9e-05 |
| 0.9 | (3,2,0) | (22,7) | +0.87618 -0.06890i | +0.0029 -0.3990i | -1.7818 -0.1195i | +5.791 | +1.735 | 0.1727 | 8.8e-07 | 9.0e-07 |
| 0.95 | (2,2,0) | (24,8) | +0.74632 -0.05315i | -2.6496 -0.5127i | -2.8038 -0.3005i | +9.646 | +5.654 | 0.1037 | 1.4e-07 | 8.8e-07 |
| 0.95 | (3,3,0) | (24,8) | +1.14998 -0.05339i | -5.3231 -0.3740i | -4.5301 -0.2172i | +7.005 | +4.069 | 0.1427 | 6.0e-08 | 7.8e-08 |
| 0.95 | (2,1,0) | (24,8) | +0.54269 -0.06137i | -0.0860 -0.6036i | -0.9752 -0.4087i | +9.834 | +6.659 | 0.1017 | 3.3e-06 | 1.3e-05 |
| 0.95 | (3,2,0) | (24,8) | +0.92937 -0.05827i | -0.2061 -0.6697i | -2.2355 -0.4197i | +11.494 | +7.202 | 0.0870 | 4.9e-07 | 4.4e-07 |
| 0.97 | (2,2,0) | (24,8) | +0.79321 -0.04479i | -3.8729 -0.8316i | -4.1360 -0.6402i | +18.567 | +14.293 | 0.0539 | 3.2e-07 | 8.5e-07 |
| 0.97 | (3,3,0) | (24,8) | +1.21547 -0.04490i | -6.8772 -0.7107i | -6.4915 -0.5239i | +15.827 | +11.667 | 0.0632 | 1.6e-07 | 1.2e-07 |
| 0.97 | (2,1,0) | (24,8) | +0.55633 -0.05565i | -0.2233 -0.8223i | -1.2102 -0.6826i | +14.778 | +12.266 | 0.0677 | 4.5e-06 | 1.5e-05 |
| 0.97 | (3,2,0) | (24,8) | +0.95878 -0.05078i | -0.5573 -0.9849i | -2.8172 -0.7637i | +19.395 | +15.039 | 0.0516 | 1.1e-06 | 8.9e-07 |
| 0.98 | (2,2,0) | (30,9) | +0.82543 -0.03863i | -5.2036 -1.1684i | -5.2827 -0.7549i | +30.247 | +19.541 | 0.0331 | 8.5e-08 | 6.0e-08 |
| 0.98 | (3,3,0) | (30,9) | +1.26023 -0.03869i | -8.6169 -1.0451i | -9.0209 -0.9226i | +27.015 | +23.848 | 0.0370 | 4.1e-08 | 2.7e-08 |
| 0.98 | (3,2,0) | (30,9) | +0.97692 -0.04529i | -0.4875 -1.2742i | omitted (seed) | +28.132 | — | 0.0355 | 3.0e-07 | — |

#### sGB Gravity-Led
| $\chi$ | Mode | $(N,K)$ | $M\omega_0$ | $M\omega_A^{(1)}$ | $M\omega_P^{(1)}$ | $\omega_{I,A}^{(1)}/\omega_{I,0}$ | $\omega_{I,P}^{(1)}/\omega_{I,0}$ | $\zeta_{\rm ZDM/D}$ | $\epsilon_{C,A}$ | $\epsilon_{C,P}$ |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | (2,2,0) | (20,6) | +0.37367 -0.08896i | +0.0593 +0.0068i | -0.2248 -0.0751i | -0.076 | +0.844 | 1.1843 | 7.6e-08 | 9.0e-06 |
| 0 | (3,3,0) | (20,6) | +0.59944 -0.09270i | +0.1120 +0.0069i | -0.8734 -0.1113i | -0.074 | +1.200 | 0.8331 | 8.5e-09 | 1.0e-06 |
| 0 | (2,1,0) | (20,6) | +0.37366 -0.08896i | -0.2246 -0.0759i | +0.0593 +0.0068i | +0.853 | -0.076 | 1.1718 | 9.0e-06 | 7.2e-08 |
| 0 | (3,2,0) | (20,6) | +0.59944 -0.09270i | -0.8736 -0.1126i | +0.1120 +0.0069i | +1.214 | -0.075 | 0.8235 | 1.0e-06 | 8.0e-09 |
| 0.5 | (2,2,0) | (20,6) | +0.46412 -0.08564i | +0.1432 -0.0323i | -0.4690 +0.0545i | +0.377 | -0.637 | 1.5701 | 1.5e-07 | 5.9e-06 |
| 0.5 | (3,3,0) | (20,6) | +0.74092 -0.08868i | +0.1886 -0.0311i | -1.7216 +0.0782i | +0.350 | -0.882 | 1.1344 | 1.2e-08 | 6.2e-07 |
| 0.5 | (2,1,0) | (20,6) | +0.42063 -0.08617i | -0.2932 -0.0221i | +0.1585 +0.0021i | +0.256 | -0.025 | 3.9015 | 9.0e-06 | 1.9e-05 |
| 0.5 | (3,2,0) | (20,6) | +0.69344 -0.08928i | -1.2407 +0.0190i | +0.2531 -0.0218i | -0.213 | +0.244 | 4.0931 | 8.8e-07 | 3.4e-07 |
| 0.8 | (2,2,0) | (20,6) | +0.58602 -0.07563i | -0.0519 -0.1883i | -0.7841 +0.1553i | +2.490 | -2.053 | 0.4017 | 3.9e-07 | 7.3e-06 |
| 0.8 | (3,3,0) | (20,6) | +0.92188 -0.07700i | -0.2908 -0.1342i | -2.8760 +0.3576i | +1.743 | -4.644 | 0.2153 | 7.4e-08 | 8.2e-07 |
| 0.8 | (2,1,0) | (20,6) | +0.48023 -0.07795i | -0.3102 +0.0474i | +0.3586 -0.1160i | -0.608 | +1.489 | 0.6717 | 1.5e-05 | 5.5e-05 |
| 0.8 | (3,2,0) | (20,6) | +0.80678 -0.07905i | -1.3288 +0.1535i | +0.5075 -0.1661i | -1.942 | +2.101 | 0.4760 | 1.6e-06 | 1.5e-06 |
| 0.9 | (2,2,0) | (22,7) | +0.67161 -0.06487i | -0.6419 -0.2878i | -1.3406 -0.0251i | +4.436 | +0.387 | 0.2254 | 2.4e-07 | 2.7e-06 |
| 0.9 | (3,3,0) | (22,7) | +1.04464 -0.06546i | -1.3918 -0.1697i | -3.8669 +0.2341i | +2.593 | -3.575 | 0.2797 | 8.4e-08 | 2.6e-07 |
| 0.9 | (2,1,0) | (22,7) | +0.51629 -0.06980i | -0.4115 -0.0387i | omitted (seed) | +0.555 | — | 1.8025 | 7.3e-06 | — |
| 0.9 | (3,2,0) | (22,7) | +0.87618 -0.06890i | -1.4321 +0.0143i | omitted (seed) | -0.208 | — | 4.8023 | 8.8e-07 | — |
| 0.95 | (2,2,0) | (26,8) | +0.74632 -0.05315i | -1.9799 -0.4886i | -2.5689 -0.3607i | +9.193 | +6.786 | 0.1088 | 1.2e-07 | 2.8e-07 |
| 0.95 | (3,3,0) | (26,8) | +1.14998 -0.05339i | -3.4843 -0.3505i | -5.5405 -0.1530i | +6.564 | +2.865 | 0.1523 | 6.0e-08 | 4.7e-08 |
| 0.95 | (2,1,0) | (26,8) | +0.54269 -0.06137i | -0.6704 -0.3295i | omitted (seed) | +5.369 | — | 0.1863 | 1.7e-06 | — |
| 0.95 | (3,2,0) | (26,8) | +0.92937 -0.05827i | -1.8788 -0.3378i | omitted (seed) | +5.798 | — | 0.1725 | 4.7e-07 | — |
| 0.97 | (2,2,0) | (28,9) | +0.79321 -0.04479i | -3.7228 -0.8129i | -4.2144 -0.7442i | +18.149 | +16.615 | 0.0551 | 4.6e-08 | 9.1e-08 |
| 0.97 | (3,3,0) | (28,9) | +1.21547 -0.04490i | -5.9631 -0.6986i | -7.6608 -0.5930i | +15.558 | +13.205 | 0.0643 | 2.2e-08 | 1.6e-08 |
| 0.97 | (2,1,0) | (28,9) | +0.55633 -0.05564i | -0.9244 -0.6571i | omitted (seed) | +11.810 | — | 0.0847 | 6.4e-07 | — |
| 0.97 | (3,2,0) | (28,9) | +0.85062 -0.04596i | -0.2828 -2.2279i | omitted (seed) | +48.474 | — | 0.0206 | 3.4e-05 | — |
| 0.98 | (2,2,0) | (30,9) | +0.82543 -0.03863i | -5.7032 -1.2371i | -5.8700 -0.8960i | +32.024 | +23.194 | 0.0312 | 8.5e-08 | 6.0e-08 |
| 0.98 | (3,3,0) | (30,9) | +1.26023 -0.03869i | -8.7209 -1.1334i | -10.8077 -1.1354i | +29.296 | +29.349 | 0.0341 | 4.1e-08 | 2.7e-08 |
| 0.98 | (3,2,0) | (30,9) | +0.97692 -0.04529i | -2.8033 -1.2377i | omitted (seed) | +27.327 | — | 0.0366 | 3.0e-07 | — |

### 4.3 Coupled $O(\zeta)$ Scalar-Led QNM Shifts vs Test-Scalar Proxy (Husken et al. `2604.02214`)

#### dCS Scalar-Led
| $\chi$ | Mode | $M\omega_0$ | $M\omega_{\rm test}^{(1)}$ | $M\omega_{\rm coup}^{(1)}$ | $M\omega_{\rm tot}^{(1)}$ | $|\omega_{\rm coup}/\omega_{\rm test}|$ | $\omega_{I,\rm tot}^{(1)}/\omega_{I,0}$ | `hdiff` | `gres` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | (0,0,0) | +0.11044 -0.10490i | -0.0000 +0.0000i | -0.0000 +0.0000i | -0.0000 +0.0000i | inf | -0.000 | - | 3.9e+00 |
| 0 | (1,1,0) | +0.29294 -0.09766i | +0.0000 +0.0000i | +0.1732 +0.0448i | +0.1732 +0.0448i | inf | -0.459 | - | 2.3e-07 |
| 0 | (2,2,0) | +0.48364 -0.09676i | +0.0000 -0.0000i | +0.5796 +0.0793i | +0.5796 +0.0793i | inf | -0.819 | - | 2.1e-07 |
| 0 | (3,3,0) | +0.67537 -0.09650i | +0.0000 -0.0000i | +1.4095 +0.1136i | +1.4095 +0.1136i | inf | -1.178 | - | 2.4e-07 |
| 0 | (2,1,0) | +0.48364 -0.09676i | +0.0000 -0.0000i | +0.5796 +0.0793i | +0.5796 +0.0793i | inf | -0.819 | - | 2.1e-07 |
| 0 | (3,2,0) | +0.67537 -0.09650i | +0.0000 +0.0000i | +1.4095 +0.1136i | +1.4095 +0.1136i | inf | -1.178 | - | 2.4e-07 |
| 0.5 | (0,0,0) | +0.11237 -0.10217i | +0.0096 +0.0008i | +0.0041 +0.0026i | +0.0137 +0.0033i | 0.51 | -0.033 | 5.8e-05 | 8.1e-06 |
| 0.5 | (1,1,0) | +0.34475 -0.09439i | -0.0201 -0.0323i | +0.1265 +0.0265i | +0.1063 -0.0057i | 3.40 | +0.061 | 4.1e-07 | 1.3e-06 |
| 0.5 | (2,2,0) | +0.58599 -0.09349i | -0.0414 -0.0423i | +0.7206 +0.0124i | +0.6792 -0.0299i | 12.17 | +0.319 | 1.7e-06 | 8.5e-07 |
| 0.5 | (3,3,0) | +0.82880 -0.09324i | -0.0617 -0.0472i | +2.0870 -0.0255i | +2.0253 -0.0727i | 26.86 | +0.780 | 6.3e-07 | 4.9e-07 |
| 0.5 | (2,1,0) | +0.53536 -0.09396i | -0.0206 -0.0145i | +0.5641 +0.0092i | +0.5435 -0.0053i | 22.41 | +0.056 | 1.8e-07 | 7.6e-06 |
| 0.5 | (3,2,0) | +0.77622 -0.09351i | -0.0413 -0.0246i | +1.6458 -0.0209i | +1.6045 -0.0455i | 34.22 | +0.487 | 4.9e-07 | 1.8e-06 |
| 0.8 | (0,0,0) | +0.11455 -0.09569i | +0.0409 +0.0128i | +0.0132 -0.0065i | +0.0541 +0.0063i | 0.34 | -0.066 | 2.7e-04 | 1.9e-05 |
| 0.8 | (1,1,0) | +0.40327 -0.08313i | -0.0541 -0.1086i | -0.1306 +0.0416i | -0.1846 -0.0670i | 1.13 | +0.806 | 2.6e-07 | 5.8e-06 |
| 0.8 | (2,2,0) | +0.70682 -0.08152i | -0.1513 -0.1479i | +0.3552 +0.0089i | +0.2039 -0.1391i | 1.68 | +1.706 | 8.3e-08 | 5.3e-06 |
| 0.8 | (3,3,0) | +1.01333 -0.08107i | -0.2452 -0.1672i | +1.9750 -0.0867i | +1.7298 -0.2539i | 6.66 | +3.132 | 6.2e-07 | 7.2e-06 |
| 0.8 | (2,1,0) | +0.59202 -0.08513i | -0.0418 -0.0419i | +0.2562 -0.0831i | +0.2144 -0.1250i | 4.55 | +1.469 | 9.0e-07 | 8.3e-06 |
| 0.8 | (3,2,0) | +0.88948 -0.08309i | -0.1176 -0.0808i | +1.0423 -0.1634i | +0.9247 -0.2443i | 7.39 | +2.940 | 3.9e-07 | 1.3e-05 |
| 0.9 | (0,0,0) | +0.11385 -0.09156i | +0.0762 +0.0423i | +0.0319 -0.0208i | +0.1081 +0.0215i | 0.44 | -0.235 | 4.5e-04 | 1.4e-05 |
| 0.9 | (1,1,0) | +0.43723 -0.07185i | -0.1154 -0.2339i | -0.3942 +0.0946i | -0.5096 -0.1392i | 1.55 | +1.938 | 8.3e-07 | 4.4e-06 |
| 0.9 | (2,2,0) | +0.78164 -0.06929i | -0.3874 -0.3080i | -0.2818 +0.1341i | -0.6692 -0.1739i | 0.63 | +2.509 | 1.3e-07 | 2.1e-06 |
| 0.9 | (3,3,0) | +1.13011 -0.06863i | -0.6623 -0.3382i | +0.9866 +0.0847i | +0.3243 -0.2534i | 1.33 | +3.693 | 8.3e-07 | 3.9e-06 |
| 0.9 | (2,1,0) | +0.62183 -0.07717i | -0.0468 -0.0834i | -0.0146 -0.0889i | -0.0614 -0.1723i | 0.94 | +2.232 | 4.4e-07 | 1.2e-05 |
| 0.9 | (3,2,0) | +0.95390 -0.07286i | -0.2197 -0.1743i | +0.2469 -0.1348i | +0.0272 -0.3090i | 1.00 | +4.241 | 8.7e-07 | 4.0e-06 |
| 0.95 | (0,0,0) | +0.11199 -0.08955i | +0.0980 +0.1135i | +0.0605 -0.0180i | +0.1586 +0.0955i | 0.42 | -1.067 | 1.3e-04 | 1.3e-05 |
| 0.95 | (1,1,0) | +0.46226 -0.06009i | -0.2403 -0.4802i | -0.6290 +0.1665i | -0.8693 -0.3137i | 1.21 | +5.220 | 1.6e-07 | 2.3e-06 |
| 0.95 | (2,2,0) | +0.84098 -0.05647i | -0.9094 -0.5999i | -0.9698 +0.3000i | -1.8792 -0.2999i | 0.93 | +5.311 | 3.8e-07 | 6.2e-07 |
| 0.95 | (3,3,0) | +1.22470 -0.05565i | -1.6001 -0.6329i | -0.3358 +0.3227i | -1.9359 -0.3102i | 0.27 | +5.574 | 8.8e-07 | 8.0e-07 |
| 0.95 | (2,1,0) | +0.64112 -0.06991i | -0.0349 -0.1482i | -0.2202 -0.0379i | -0.2551 -0.1861i | 1.47 | +2.662 | 3.3e-07 | 8.7e-06 |
| 0.95 | (3,2,0) | +1.00006 -0.06250i | -0.3844 -0.3538i | -0.4413 -0.0127i | -0.8257 -0.3666i | 0.85 | +5.865 | 1.8e-07 | 1.5e-06 |
| 0.97 | (0,0,0) | +0.11096 -0.08937i | +0.0593 +0.1708i | +0.0696 +0.0020i | +0.1289 +0.1728i | 0.39 | -1.933 | 3.5e-04 | 1.4e-05 |
| 0.97 | (1,1,0) | +0.47568 -0.05185i | -0.3804 -0.7834i | -0.7525 +0.2241i | -1.1330 -0.5593i | 0.90 | +10.787 | 1.2e-07 | 1.9e-06 |
| 0.97 | (2,2,0) | +0.87551 -0.04748i | -1.5701 -0.9412i | -1.3751 +0.3987i | -2.9452 -0.5425i | 0.78 | +11.424 | 8.5e-07 | 2.9e-07 |
| 0.97 | (3,3,0) | +1.28086 -0.04660i | -2.7994 -0.9662i | -1.2153 +0.4491i | -4.0147 -0.5171i | 0.44 | +11.095 | 5.5e-07 | 5.6e-07 |
| 0.97 | (2,1,0) | +0.65001 -0.06558i | -0.0099 -0.2022i | -0.3237 +0.0248i | -0.3337 -0.1774i | 1.60 | +2.705 | 8.1e-07 | 6.6e-06 |
| 0.97 | (3,2,0) | +1.02397 -0.05550i | -0.5392 -0.5618i | -0.7613 +0.1127i | -1.3005 -0.4491i | 0.99 | +8.092 | 4.3e-07 | 1.0e-06 |
| 0.98 | (0,0,0) | +0.11062 -0.08948i | +0.0117 +0.1727i | +0.0622 +0.0163i | +0.0739 +0.1890i | 0.37 | -2.112 | 9.7e-04 | 3.7e-06 |
| 0.98 | (1,1,0) | +0.48377 -0.04580i | -0.5157 -1.1239i | -0.8145 +0.2699i | -1.3302 -0.8540i | 0.69 | +18.644 | 2.0e-04 | 2.3e-06 |
| 0.98 | (2,2,0) | +0.89802 -0.04090i | -2.3084 -1.3122i | -1.5973 +0.4476i | -3.9057 -0.8646i | 0.62 | +21.138 | 4.6e-04 | 2.8e-07 |
| 0.98 | (3,3,0) | +1.31805 -0.04002i | -4.1517 -1.3225i | -1.7486 +0.4952i | -5.9003 -0.8273i | 0.42 | +20.674 | 7.3e-04 | 2.7e-07 |
| 0.98 | (2,1,0) | +0.65471 -0.06290i | +0.0187 -0.2396i | -0.3858 +0.0806i | -0.3671 -0.1590i | 1.64 | +2.528 | 1.4e-04 | 5.2e-06 |
| 0.98 | (3,2,0) | +1.03792 -0.05057i | -0.6651 -0.7764i | -0.8940 +0.2263i | -1.5591 -0.5501i | 0.90 | +10.877 | 3.2e-04 | 4.8e-07 |

#### sGB Scalar-Led
| $\chi$ | Mode | $M\omega_0$ | $M\omega_{\rm test}^{(1)}$ | $M\omega_{\rm coup}^{(1)}$ | $M\omega_{\rm tot}^{(1)}$ | $|\omega_{\rm coup}/\omega_{\rm test}|$ | $\omega_{I,\rm tot}^{(1)}/\omega_{I,0}$ | `hdiff` | `gres` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | (0,0,0) | +0.11044 -0.10490i | +0.0515 +0.0014i | -0.0233 +0.0323i | +0.0282 +0.0337i | 0.77 | -0.321 | - | 6.6e-05 |
| 0 | (1,1,0) | +0.29294 -0.09766i | +0.0709 +0.0070i | +0.1639 +0.0406i | +0.2348 +0.0476i | 2.37 | -0.487 | - | 1.1e-06 |
| 0 | (2,2,0) | +0.48364 -0.09676i | +0.1045 +0.0079i | +0.6022 +0.0583i | +0.7067 +0.0662i | 5.77 | -0.684 | - | 2.7e-07 |
| 0 | (3,3,0) | +0.67537 -0.09650i | +0.1409 +0.0080i | +1.4624 +0.0866i | +1.6033 +0.0947i | 10.38 | -0.981 | - | 1.4e-07 |
| 0 | (2,1,0) | +0.48364 -0.09676i | +0.1045 +0.0079i | +0.6022 +0.0583i | +0.7067 +0.0662i | 5.77 | -0.684 | - | 2.7e-07 |
| 0 | (3,2,0) | +0.67537 -0.09650i | +0.1409 +0.0080i | +1.4624 +0.0866i | +1.6033 +0.0947i | 10.38 | -0.981 | - | 1.3e-07 |
| 0.5 | (0,0,0) | +0.11237 -0.10217i | +0.0515 +0.0086i | +0.0192 +0.0416i | +0.0707 +0.0502i | 0.88 | -0.491 | 9.2e-05 | 2.7e-05 |
| 0.5 | (1,1,0) | +0.34475 -0.09439i | +0.1218 +0.0070i | +0.1845 -0.0004i | +0.3063 +0.0066i | 1.51 | -0.070 | 6.5e-07 | 4.4e-06 |
| 0.5 | (2,2,0) | +0.58599 -0.09349i | +0.2015 +0.0075i | +0.8582 -0.0317i | +1.0596 -0.0242i | 4.26 | +0.259 | 5.3e-07 | 3.3e-06 |
| 0.5 | (3,3,0) | +0.82880 -0.09324i | +0.2830 +0.0077i | +2.3093 -0.0839i | +2.5923 -0.0762i | 8.16 | +0.817 | 5.4e-07 | 2.2e-06 |
| 0.5 | (2,1,0) | +0.53536 -0.09396i | +0.1619 +0.0102i | +0.6177 -0.0265i | +0.7796 -0.0163i | 3.81 | +0.173 | 8.5e-08 | 7.7e-06 |
| 0.5 | (3,2,0) | +0.77622 -0.09351i | +0.2460 +0.0098i | +1.7691 -0.0655i | +2.0151 -0.0557i | 7.19 | +0.596 | 1.2e-07 | 5.7e-06 |
| 0.8 | (0,0,0) | +0.11455 -0.09569i | +0.0491 +0.0212i | +0.1548 +0.1169i | +0.2039 +0.1381i | 3.63 | -1.443 | 1.2e-04 | 5.3e-05 |
| 0.8 | (1,1,0) | +0.40327 -0.08313i | +0.1382 -0.0292i | +0.0249 -0.0589i | +0.1631 -0.0881i | 0.45 | +1.060 | 9.7e-07 | 3.7e-06 |
| 0.8 | (2,2,0) | +0.70682 -0.08152i | +0.2137 -0.0439i | +0.7294 -0.0989i | +0.9431 -0.1428i | 3.37 | +1.752 | 4.9e-07 | 5.5e-06 |
| 0.8 | (3,3,0) | +1.01333 -0.08107i | +0.2830 -0.0497i | +2.5803 -0.2166i | +2.8633 -0.2663i | 9.01 | +3.284 | 5.0e-07 | 8.1e-06 |
| 0.8 | (2,1,0) | +0.59202 -0.08513i | +0.2164 -0.0012i | +0.2781 -0.1816i | +0.4945 -0.1828i | 1.53 | +2.148 | 3.6e-07 | 4.1e-06 |
| 0.8 | (3,2,0) | +0.88948 -0.08309i | +0.3301 -0.0199i | +1.1555 -0.2549i | +1.4856 -0.2748i | 3.58 | +3.307 | 8.3e-07 | 6.1e-06 |
| 0.9 | (0,0,0) | +0.11385 -0.09156i | +0.0575 +0.0284i | +0.2751 +0.2968i | +0.3326 +0.3252i | 6.31 | -3.552 | 1.2e-04 | 3.8e-05 |
| 0.9 | (1,1,0) | +0.43723 -0.07185i | +0.0569 -0.1494i | -0.1952 -0.0626i | -0.1384 -0.2119i | 1.28 | +2.950 | 2.4e-07 | 5.3e-06 |
| 0.9 | (2,2,0) | +0.78164 -0.06929i | -0.0366 -0.1940i | +0.2523 -0.0132i | +0.2157 -0.2073i | 1.28 | +2.991 | 8.4e-07 | 1.5e-06 |
| 0.9 | (3,3,0) | +1.13011 -0.06863i | -0.1549 -0.2076i | +1.8890 -0.0870i | +1.7341 -0.2946i | 7.30 | +4.292 | 9.4e-07 | 2.8e-06 |
| 0.9 | (2,1,0) | +0.62183 -0.07717i | +0.2116 -0.0466i | -0.0859 -0.2793i | +0.1257 -0.3259i | 1.35 | +4.223 | 1.4e-06 | 3.5e-06 |
| 0.9 | (3,2,0) | +0.95390 -0.07286i | +0.2580 -0.1159i | +0.1953 -0.2840i | +0.4532 -0.3999i | 1.22 | +5.488 | 1.2e-06 | 1.9e-06 |
| 0.95 | (0,0,0) | +0.11199 -0.08956i | +0.0773 +0.0640i | +0.2569 +0.6487i | +0.3342 +0.7127i | 6.95 | -7.958 | 4.1e-04 | 1.5e-05 |
| 0.95 | (1,1,0) | +0.46226 -0.06009i | -0.1541 -0.4422i | -0.4240 -0.0299i | -0.5781 -0.4721i | 0.91 | +7.856 | 1.2e-07 | 4.1e-06 |
| 0.95 | (2,2,0) | +0.84098 -0.05647i | -0.7355 -0.5352i | -0.3577 +0.1461i | -1.0933 -0.3890i | 0.42 | +6.889 | 4.5e-07 | 9.9e-07 |
| 0.95 | (3,3,0) | +1.22470 -0.05565i | -1.3739 -0.5519i | +0.7461 +0.1489i | -0.6278 -0.4030i | 0.51 | +7.243 | 8.5e-07 | 1.0e-06 |
| 0.95 | (2,1,0) | +0.64112 -0.06991i | +0.1731 -0.1440i | -0.4086 -0.3590i | -0.2355 -0.5030i | 2.42 | +7.196 | 4.3e-07 | 1.8e-06 |
| 0.95 | (3,2,0) | +1.00006 -0.06250i | +0.0020 -0.3410i | -0.7915 -0.2411i | -0.7895 -0.5820i | 2.43 | +9.313 | 8.5e-07 | 2.2e-06 |
| 0.97 | (0,0,0) | +0.11095 -0.08938i | +0.0527 +0.1106i | -0.0020 +0.9007i | +0.0507 +1.0113i | 7.35 | -11.314 | 8.5e-04 | 1.0e-05 |
| 0.97 | (1,1,0) | +0.47568 -0.05185i | -0.4042 -0.8380i | -0.5633 +0.0102i | -0.9675 -0.8277i | 0.61 | +15.963 | 3.9e-06 | 4.4e-06 |
| 0.97 | (2,2,0) | +0.87551 -0.04748i | -1.6817 -0.9768i | -0.7659 +0.2609i | -2.4477 -0.7159i | 0.42 | +15.076 | 8.7e-06 | 8.1e-07 |
| 0.97 | (3,3,0) | +1.28086 -0.04660i | -3.0444 -0.9865i | -0.1047 +0.2983i | -3.1491 -0.6882i | 0.10 | +14.768 | 1.3e-05 | 6.6e-07 |
| 0.97 | (2,1,0) | +0.65001 -0.06558i | +0.1438 -0.2445i | -0.5834 -0.4061i | -0.4396 -0.6505i | 2.51 | +9.919 | 3.0e-06 | 1.4e-06 |
| 0.97 | (3,2,0) | +1.02397 -0.05550i | -0.3005 -0.6285i | -1.3816 -0.1867i | -1.6821 -0.8152i | 2.00 | +14.688 | 6.8e-06 | 1.3e-06 |
| 0.98 | (0,0,0) | +0.11062 -0.08948i | +0.0085 +0.1118i | -0.3082 +0.9327i | -0.2997 +1.0446i | 8.76 | -11.673 | 1.1e-03 | 6.1e-06 |
| 0.98 | (1,1,0) | +0.48377 -0.04580i | -0.6530 -1.3053i | -0.6462 +0.0475i | -1.2992 -1.2578i | 0.44 | +27.460 | 2.2e-04 | 3.8e-06 |
| 0.98 | (2,2,0) | +0.89802 -0.04090i | -2.7723 -1.4848i | -1.0206 +0.3305i | -3.7928 -1.1543i | 0.34 | +28.220 | 5.1e-04 | 4.9e-07 |
| 0.98 | (3,3,0) | +1.31805 -0.04002i | -4.9943 -1.4796i | -0.6724 +0.3711i | -5.6667 -1.1085i | 0.15 | +27.702 | 8.0e-04 | 3.6e-07 |
| 0.98 | (2,1,0) | +0.65471 -0.06290i | +0.1296 -0.3288i | -0.6816 -0.4350i | -0.5519 -0.7638i | 2.29 | +12.144 | 1.5e-04 | 7.4e-07 |
| 0.98 | (3,2,0) | +1.03792 -0.05057i | -0.5811 -0.9434i | -1.7352 -0.1362i | -2.3163 -1.0796i | 1.57 | +21.348 | 3.5e-04 | 1.2e-06 |

### 4.4 Longest-Lived Branch Ranking ($\min |M\omega_I|$ among clean computed $n=0$ modes)

| Theory | $\chi$ | $\zeta$ | $\zeta/\zeta_{\max}$ | Longest-lived mode | $M\omega_I$ | Kerr longest ($\zeta=0$) | Runner-up ($M\omega_I$) |
|---|---:|---:|---:|---|---:|---|---:|
| dCS | 0.9 | 1e-03 | 0.031 | G(220_P) | -0.06498 | G(220_P) (-0.06487) | G(220_A) (-0.06511) |
| dCS | 0.9 | 5e-03 | 0.156 | G(220_P) | -0.06541 | G(220_P) (-0.06487) | G(330_P) (-0.06582) |
| dCS | 0.9 | 1e-02 | 0.313 | G(220_P) | -0.06595 | G(220_P) (-0.06487) | G(330_P) (-0.06617) |
| dCS | 0.95 | 1e-03 | 0.052 | G(220_P) | -0.05345 | G(220_P) (-0.05315) | G(330_P) (-0.05361) |
| dCS | 0.95 | 5e-03 | 0.260 | G(330_P) | -0.05447 | G(220_P) (-0.05315) | G(220_P) (-0.05465) |
| dCS | 0.95 | 1e-02 | 0.519 | G(330_P) | -0.05556 | G(220_P) (-0.05315) | G(220_P) (-0.05615) |
| dCS | 0.97 | 1e-03 | 0.075 | G(330_P) | -0.04543 | G(220_P) (-0.04479) | G(220_P) (-0.04543) |
| dCS | 0.97 | 5e-03 | 0.377 | G(330_P) | -0.04752 | G(220_P) (-0.04479) | G(220_P) (-0.04799) |
| dCS | 0.97 | 1e-02 | 0.754 | G(330_P) | -0.05014 | G(220_P) (-0.04479) | G(220_P) (-0.05119) |
| dCS | 0.98 | 1e-03 | 0.097 | G(220_P) | -0.03939 | G(220_A) (-0.03863) | G(330_P) (-0.03961) |
| dCS | 0.98 | 5e-03 | 0.485 | G(220_P) | -0.04240 | G(220_A) (-0.03863) | G(330_P) (-0.04330) |
| dCS | 0.98 | 1e-02 | 0.970 | G(220_P) | -0.04618 | G(220_A) (-0.03863) | G(330_P) (-0.04791) |
| sGB | 0.9 | 1e-03 | 0.082 | G(220_P) | -0.06489 | G(220_P) (-0.06487) | G(220_A) (-0.06516) |
| sGB | 0.9 | 5e-03 | 0.409 | G(330_P) | -0.06429 | G(220_P) (-0.06487) | G(220_P) (-0.06499) |
| sGB | 0.9 | 1e-02 | 0.818 | G(330_P) | -0.06312 | G(220_P) (-0.06487) | G(220_P) (-0.06512) |
| sGB | 0.95 | 1e-03 | 0.062 | G(220_P) | -0.05351 | G(220_P) (-0.05315) | G(330_P) (-0.05354) |
| sGB | 0.95 | 5e-03 | 0.311 | G(330_P) | -0.05415 | G(220_P) (-0.05315) | G(220_P) (-0.05495) |
| sGB | 0.95 | 1e-02 | 0.621 | G(330_P) | -0.05492 | G(220_P) (-0.05315) | G(220_P) (-0.05676) |
| sGB | 0.97 | 1e-03 | 0.023 | G(330_P) | -0.04550 | G(220_A) (-0.04479) | G(220_P) (-0.04553) |
| sGB | 0.97 | 5e-03 | 0.113 | G(330_P) | -0.04787 | G(220_A) (-0.04479) | G(330_A) (-0.04840) |
| sGB | 0.97 | 1e-02 | 0.227 | G(330_P) | -0.05083 | G(220_A) (-0.04479) | G(330_A) (-0.05189) |
| sGB | 0.98 | 1e-03 | 0.035 | G(220_P) | -0.03953 | G(220_A) (-0.03863) | G(330_A) (-0.03982) |
| sGB | 0.98 | 5e-03 | 0.177 | G(220_P) | -0.04311 | G(220_A) (-0.03863) | G(330_A) (-0.04436) |
| sGB | 0.98 | 1e-02 | 0.354 | G(220_P) | -0.04759 | G(220_A) (-0.03863) | G(330_A) (-0.05002) |

### 4.5 Literature Validation: dCS vs `2503.11759` Tables II/III & `2610.16054`

| Mode | $\chi$ | Ours (A) | Ref (A) | $|\Delta A|$ | Ours (P) | Ref (P) | $|\Delta P|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| (2,2,0) | 0 | -0.246143 -0.125599i | -0.246143 -0.125599i | 4.23e-07 | +0.000000 +0.000000i | +0.000000 +0.000000i | 9.27e-26 |
| (2,2,0) | 0.2 | -0.339315 -0.155944i | -0.339280 -0.155968i | 4.23e-05 | -0.008641 -0.009696i | -0.008004 -0.008157i | 1.67e-03 |
| (2,2,0) | 0.5 | -0.565051 -0.150630i | -0.564944 -0.149474i | 1.16e-03 | -0.099767 -0.076856i | -0.098965 -0.076299i | 9.76e-04 |
| (2,2,0) | 0.69 | -0.791426 -0.116276i | -0.789015 -0.115284i | 2.61e-03 | -0.344577 -0.121344i | -0.342979 -0.117910i | 3.79e-03 |
| (2,2,0) | 0.753 | -0.907894 -0.111730i | -0.908022 -0.110543i | 1.19e-03 | -0.512187 -0.119940i | -0.511408 -0.114642i | 5.35e-03 |
| (3,3,0) | 0 | -0.914179 -0.165163i | -0.912752 -0.164615i | 1.53e-03 | +0.000000 -0.000000i | +0.000000 +0.000000i | 6.28e-27 |
| (3,3,0) | 0.753 | -2.719750 +0.026343i | -2.718460 +0.028960i | 2.92e-03 | -0.787692 -0.134748i | -0.797755 -0.135553i | 1.01e-02 |

*(At $\chi=0$ $(2,2,0)$ axial, `2610.16054` exact first-order value is `-0.2461427 - 0.1255990i`, giving diff `4.3e-7`; at $\chi=0.2..0.753$, diffs vs `2503.11759` match `2610.16054` Fig. `cly`, which reports `4.6e-5` at $\chi=0.2$ and `1.2e-3` at $\chi=0.753$.)*

### 4.6 Convergence, Cross-BC, and Second-Gauge Cross-Checks (from logged runs)

| Check | Theory | $\chi$ | Config 1 | Config 2 | Value 1 | Value 2 | Diff |
|---|---|---:|---|---|---:|---:|---:|
| Unred `R^(1)` vs `pinv(E_0)` (`S220`) | sGB | 0.00 | `pinv(E_0)` (18,5) | Unred `R^(1)` (18,5) | `+0.68655+0.06968i` | `+0.70686+0.06620i` | `2.06e-2` (obstruction!) |
| Unred `R^(1)` vs IRG (`h_rm=0`) | sGB | 0.00 | Unred (18,5) | IRG (18,5) | `+0.706863+0.066203i` | `+0.706642+0.066382i` | `2.8e-4` |
| Unred `R^(1)` vs IRG (`h_rm=0`) | sGB | 0.50 | Unred (20,6) | IRG (20,6) | `+1.059647-0.024225i` | `irg_d=6.8e-6` | `6.8e-6` |
| Unred `R^(1)` vs Harm `E_0` | dCS | 0.50 | Unred (18,5) | Harm (18,5) | `+0.679177-0.029849i` | `+0.679167-0.029842i` | `1.2e-5` |
| Unred `S220` `(18,5)` vs `(20,6)` | dCS | 0.50 | (18,5) | (20,6) | `+0.679177-0.029849i` | `+0.679180-0.029856i` | `7.6e-6` |
| Cross-BC (`fix_adm` T vs F) | dCS | 0.50 | ADM (20,6) | kO->ADM (20,6) | `220A / 220P / S220` | — | `4.8e-6 / 4.1e-4 / 1.7e-6` |
| Cross-BC (`fix_adm` T vs F) | sGB | 0.50 | ADM (20,6) | kO->ADM (20,6) | `220A / 220P / S220` | — | `2.7e-6 / 2.9e-3 / 2.4e-6` |
| Cross-res + BC (`220A`) | dCS | 0.95 | ADM (26,8) | kO->ADM (24,8) | `-2.64923-0.51399i` | `-2.64957-0.51269i` | `1.3e-3` |
| Cross-res + BC (`220P`) | dCS | 0.95 | ADM (26,8) | kO->ADM (24,8) | `-2.78418-0.31029i` | `-2.80384-0.30049i` | `2.2e-2` |
| Cross-res + BC (`S220`) | dCS | 0.95 | ADM (26,8) | kO->ADM (24,8) | `-1.87925-0.29993i` (`hd=4.5e-7`) | `-1.87925-0.29993i` (`hd=3.8e-7`) | `<1e-4` |
| Cross-res + BC (`220A`) | dCS | 0.97 | ADM (28,9) | kO->ADM (24,8) | `-3.87387-0.83072i` | `-3.87290-0.83160i` | `1.3e-3` |
| Cross-res + BC (`220P`) | dCS | 0.97 | ADM (28,9) | kO->ADM (24,8) | `-4.14751-0.64146i` | `-4.13600-0.64020i` | `1.2e-2` |
| Cross-res + BC (`S220`) | dCS | 0.97 | ADM (28,9) | kO->ADM (24,8) | `hd=7.8e-6` | `hd=8.5e-7` | `7.8e-6` |
| Bg `kO->ADM` `dkappa_rel` | dCS | 0.99 | (40,14) | (48,16) | `+70.473679` (`off=9.1e-6`) | `+70.473817` (`off=4.1e-7`) | `1.4e-4` |
| Bg `kO->ADM` `dOmega_rel` | dCS | 0.99 | (40,14) | (48,16) | `-10.279405` (`cond=6.5e4`) | `-10.279430` (`cond=9.4e4`) | `2.5e-5` |


## 5. Key Physical Conclusions

1. **Test-scalar proxy fails qualitatively even in the ZDM regime:** Across both theories and spins up to $\chi = 0.98$, our `dw_test` matches Husken et al. (`2604.02214`) CSV benchmarks across $\chi=0.5$–$0.98$ to $8.3\times 10^{-8}$–$7.3\times 10^{-4}$ (dCS) and $8.5\times 10^{-8}$–$8.0\times 10^{-4}$ (sGB) on all $m \ge 1$ modes (max $\le 1.3\times 10^{-5}$ for $\chi \le 0.97$!), and $5.8\times 10^{-5}$–$1.1\times 10^{-3}$ on the slowly decaying $m=0$ mode. However, the omitted dynamical metric–scalar coupling $\omega_{\rm coup}^{(1)} = -\mathbf{Q}_g (\mathcal{R}^{(1)})^{-1} \mathbf{S}_s$ enters at the exact same $O(\zeta)$ order and is **often $O(1)$ to $34\times$ larger than $\omega_{\rm test}^{(1)}$**, flipping the sign of $\mathrm{Re}\,\omega^{(1)}$ or $\mathrm{Im}\,\omega^{(1)}$ at moderate spin (e.g., sGB $\chi=0.5$ $(2,2,0)$: test $+0.2015+0.0075i$ vs total $+1.0596-0.0242i$) and cutting the ZDM damping shift in half at high spin (e.g., dCS $\chi=0.95$ $(2,2,0)$: test $-0.9094-0.5999i$ vs total $-1.8792-0.2999i$; $\chi=0.97$: test $-1.5701-0.9412i$ vs total $-2.9452-0.5425i$).
2. **Gravity-led spectra beyond $\chi = 0.9$ (extending `2610.16054`):** Both dCS and sGB exhibit steep amplification of the fundamental $(2,2,0)$ and $(3,3,0)$ ZDM shifts for $\chi \ge 0.95$, with polar-led real shifts overtaking axial-led real shifts in magnitude (and isospectrality strongly broken in both frequency and damping rate). In both theories the perturbative validity bound from the ZDM damping ratio $\zeta_{\rm ZDM} = |\omega_I^{(0)}/\omega_I^{(1)}|$ tightens rapidly alongside the background curvature/tidal bound $\zeta_{\max} = \min(\zeta_K, \zeta_{\mathcal{R}})$ (typically $\ell_{\max}/M \approx 0.27$–$0.46$ for $\chi = 0.95$–$0.98$, i.e., $\zeta_{\max} \approx 5\times 10^{-3}$–$4\times 10^{-2}$).
3. **Validation against prior literature:**
   - **dCS vs `2503.11759` / `2610.16054`:** At $\chi = 0$, $(2,2,0)$ axial gives $-0.2461426 - 0.1255994i$ (diff $4\times 10^{-7}$ from exact `2610.16054` value $-0.2461427 - 0.1255990i$), polar gives $9\times 10^{-26}$. At $\chi = 0.2, 0.5, 0.69, 0.753$, our differences vs `2503.11759` Table II match the exact differences reported in `2610.16054` ($4\times 10^{-5}$ at $\chi=0.2$, $\sim 1.2\times 10^{-3}$ at $\chi=0.753$).
   - **sGB vs `2412.09377` & `1609.01286`:** Exact photon-sphere orbital-frequency shift $\delta\Omega_c/\Omega_c = 0.2010517$ matches `1609.01286` $16 R_2^{\rm geo} = 0.20112$ (ratio $15.995$). At $\chi=0$, $(2,2,0)$ axial $+0.05928+0.00679i$, polar $-0.22478-0.07512i$, scalar $+0.70670+0.06618i$ agree closely with `2412.09377` polynomial fits ($C_{\xi^2} \approx +0.0684, -0.2399, +0.6655+0.0941i$ fitted up to $\xi \approx 0.29$–$0.32$), confirming the dynamical backreaction brings scalar-led sGB from $+0.1045$ straight to $+0.7067$.
4. **Damped/zero-damped boundary and longest-lived branch:** See Table 4.4 above (auto-generated from `data/spectrum.json`) for the exact crossing behavior among clean computed $n=0$ modes at $\zeta \in \{10^{-3}, 5\times 10^{-3}, 10^{-2}\}$ within $\zeta < \zeta_{\max}$. Because $\omega_I^{(1)} < 0$ for the $(2,2,0)$ and $(3,3,0)$ ZDM branches at $\chi \ge 0.95$ in both theories, positive $\zeta > 0$ **increases** $|\omega_I|$ (shortens damping time) relative to Kerr, and polar-led gravity modes stay longer-lived than axial-led and scalar-led $(2,2,0)/(3,3,0)$ modes; remarkably, in both dCS and sGB at $\chi = 0.95$–$0.97$, polar-led **`G(330_P)` overtakes `G(220_P)` as the longest-lived mode** once $\zeta \gtrsim 10^{-3}$–$5\times 10^{-3}$ (still well below $\zeta_{\max}$, e.g. sGB $\chi=0.95$, $\zeta=5\times 10^{-3}$: `G(330_P)` $-0.05415$ vs `G(220_P)` $-0.05495$).

## 6. Exact Scope, Limitations, and What Remains Open

- **Leading-order perturbative $O(\zeta)$ only:** Non-perturbative finite-coupling EdGB/EsGB QNMs beyond $\chi = 0.8$ (including the nonlinear boundary layer, shift-symmetry breaking terms $\propto \varphi^2$ in EdGB at $O(\zeta^2)$, and scalarization/horizon-existence limits at finite $\zeta$) remain open.
- **Fundamental modes ($n = 0$) only, $\chi \le 0.98$ (plus $\chi=0.99$ background):** Overtones ($n \ge 1$) and the asymptotic $\chi \to 1$ ($\kappa \lesssim 10^{-2}$) regime—where the `2608.05268` sGB $\ln\kappa$ scalar divergence and $\kappa^{-2}$ tidal divergence dominate—remain open.
- **Background-EFT validity ceiling:** All predictions are strictly valid only for $\zeta \ll \min(\zeta_K, \zeta_{\mathcal{R}}, \zeta_{\rm ZDM})$, and any claim of "longest-lived" applies strictly to the subset of modes computed here (`grav`: $(2,2,0), (3,3,0), (2,1,0), (3,2,0)$ A/P; `scalar`: $(0,0,0), (1,1,0), (2,2,0), (3,3,0), (2,1,0), (3,2,0)$).

## 7. Literature Opened & Exact Search Log

Papers downloaded, extracted, and inspected directly (no CAPTCHAs bypassed): `1609.01286` (Blázquez-Salcedo et al. 2016), `2407.20760` (Blázquez-Salcedo et al. 2024/2025), `2412.09377` (Khoo et al. 2024/2025), `2503.11759` (Chung, Lam, Yunes 2025), `2503.15606` (Li et al. 2025), `2505.23895` (BH spectroscopy review, Sec. III), `2603.10102` (Boyce & Santos 2026), `2604.02214` (Husken et al. 2026 + GitHub CSV benchmarks `StefHusken/scalar-QNMs-higher-derivative-gravity`), `2604.11755` (van der Steen et al. 2026), `2604.18680` (Karikos et al. 2026), `2607.08619` (Asuncion et al. 2026), `2608.05268v2` (Lam, Horowitz, Yunes Nov 2026), `2610.16054` (Lui & Chung Oct 2026), `2612.13401` (Gannouji et al. 2026), `2612.35641` (Chung Dec 21 2026 + `akwchung2026/METRICS`).

## 8. Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011970/background.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011970/run_production.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011970/fix_and_converge.py
python3 submission/PC-011970/build_report_tables.py
```
Data artifacts reside in `submission/PC-011970/data/{spectrum.json, validation.json, tables.md}` (note: `convergence.json` was not completed before the 10:30 EST cutoff; all logged cross-resolution, cross-BC, and second-gauge checks are tabulated in Section 4.6).

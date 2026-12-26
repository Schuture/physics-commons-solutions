# PC-000982 · Phase response for slightly eccentric equatorial Kerr inspirals

**Partial result.** A first post-adiabatic (1PA) phase model needs both the slow drift of the orbital elements and frequency corrections. Sections 1–3 calculate how supplied corrections affect the azimuthal phase through $e_i^2$. They use a numerical adiabatic (0PA) flux grid. For a one-year circular reference inspiral, the 0.1 rad budget corresponds to a constant error in the second-order circular flux coefficient of about **10.2% of the leading flux at $a=-0.9$ and 0.74% at $a=+0.9$**. Section 3 explains the change from the earlier 10.1% for the retrograde example.

Section 4 treats a separate local resonance model with constant drift, linear detuning and affine forcing amplitudes. Its phase-averaged $O(\epsilon\eta^2)$ action jump includes feedback through the resonant phase. The action-gradient contribution alone gives the opposite sign for one action. We do not convert the tabulated Kerr flux ranges into phase shifts.

The platform distinguishes [generic adiabatic Kerr waveforms](https://arxiv.org/abs/2111.05288v3), [1PA progress in special geometries](https://arxiv.org/abs/2311.01300v3) and [first-order Kerr perturbations](https://arxiv.org/abs/2611.05259v2) from its target. Here the generic Kerr dissipative second-order gravitational self-force (2GSF) and the conservative first-order frequency shifts are still inputs. This calculation does not evolve an inclined inspiral through resonance and plunge, include general secondary-spin evolution, or validate a long-observation waveform for LISA. We use $G=c=M=1$ except when converting times, $\epsilon=\mu/M$, and signed dimensionless spin $a$, positive for prograde motion.

## 1. Exact $\mathcal{O}(e^0)+\mathcal{O}(e^2)$ Two-Timescale 1PA System & ISCO Pole Theorem

### 1.1 Regular variables and exact equatorial Kerr geodesics (`kerr_geodesics.py`)
Using $(p, y\equiv e^2)$ (smooth at $e=0$), with turning points $r_{p,a}=p/(1\pm e)$, implicit differentiation of the exact Schmidt quadratic $FX^2 - 2NX + C = 0$ ($X=(L_z-aE)^2$) and $\chi$-averaging of $d\chi/d\lambda = \sqrt{[p^2-(3-y)X-2eX\cos\chi]/p}$ yields exact closed-form $\mathcal{O}(y^0)$ and $\mathcal{O}(y^1)$ coefficients for $E, L_z, x, \Upsilon_r, \Upsilon_\phi, \Gamma, \Omega_r, \Omega_\phi$ at arbitrary $|a|<1$. Cross-checked against finite-$e$ ($e=10^{-3}$) 64-point spectral quadrature across $a\in\{-0.9,-0.5,0,0.5,0.9\}$: maximum relative difference $3.72\times10^{-7}$ (consistent with $\mathcal{O}(e^2)=10^{-6}$).

We also derive symbolically (`sympy`) the exact aligned secondary-spin ($s=\epsilon\chi_2$) circular equatorial Kerr MPD (Tulczyjew–Dixon SSC) conservative shifts ($u=p^{-1/2}$):
$$\left.\frac{\partial\Omega_\phi}{\partial s}\right|_r = -\frac{3 u^6(1-au)}{2(1+au^3)^2}, \qquad \left.\frac{\partial E}{\partial s}\right|_\Omega = -\frac{u^5(1-au)}{\sqrt{1-3u^2+2au^3}}.$$
At $a=0$ this matches `WaSABI` `1PAT1R.m` identically (`0.00e+00` error); for $a\in[-0.9,0.9]$ the exact circular identity $\partial_r(\partial_s E|_r) - \Omega_0\partial_r(\partial_s J_z|_r) - (\partial_s\Omega|_r)L_0' = 0$ holds to $\le 4.8\times10^{-13}$.

### 1.2 Exact 1PA quadratures & Fubini sensitivity kernels (`two_timescale_1pa.py`)
Writing $E=E_0+E_1 y$, $L_z=L_0+L_1 y$, $\mathcal{F}_{E,L}=\mathcal{F}_{E,L,0}+\mathcal{F}_{E,L,2}y + \epsilon(\mathcal{F}_{E,L,0}^{(1)}+\mathcal{F}_{E,L,2}^{(1)}y)$ and using $E_0'=\Omega_0 L_0'$, $\mathcal{F}_{E0}=\Omega_0\mathcal{F}_{L0}$, with $D_E(p;a)\equiv E_1-\Omega_0 L_1$:
$$\frac{dp}{d\tilde t} = f_0(p) + f_2(p)y + \epsilon(\delta f_0^{(1)} + \delta f_2^{(1)}y), \qquad \frac{dy}{d\tilde t} = (\alpha_0(p)+\epsilon\delta\alpha_1(p))y,$$
$$f_0 = -\frac{\mathcal{F}_{L0}}{L_0'}, \qquad \alpha_0 = -\frac{\mathcal{F}_{E2}-\Omega_0\mathcal{F}_{L2}+(E_1'-\Omega_0 L_1')f_0}{D_E}, \qquad f_2 = -\frac{\mathcal{F}_{L2}+L_1' f_0+L_1\alpha_0}{L_0'}.$$
Linearizing $p=p_0+\epsilon p_1$, $y=y_0+\epsilon y_1$ around $y_0(p_0)=y_i\mathcal{E}(p_0)$ with $\mathcal{E}(p_0)=\exp\!\int_{p_i}^{p_0}(\alpha_0/f_0)\,dq$ yields exact closed-form 1D quadratures:
- $p_1^{(0)} = f_0\int (\delta f_0^{(1)}/f_0^2)\,dq$,
- $y_1^{(0)} \equiv y_1/y_i = \mathcal{E}\int [(\alpha_0' p_1^{(0)} + \delta\alpha_1)/f_0]\,dq$,
- $p_1^{(2)} = f_0\int f_0^{-2}[\delta f_2^{(1)}\mathcal{E} + f_2 y_1^{(0)} + (f_2' - f_2 f_0'/f_0)\mathcal{E} p_1^{(0)} - (f_2\mathcal{E}/f_0)\delta f_0^{(1)}]\,dq$ (note: the $-f_2 f_0'\mathcal{E} p_1^{(0)}/f_0$ term from differentiating $y_0$ in the integrating factor was caught and confirmed by our variational ODE check!).
- $\Phi_\phi^{(1,0)} = \int (\Omega_0' p_1^{(0)} + \delta\Omega_\phi^{(1,0)}) f_0^{-1}\,dq$, and $\Phi_\phi^{(1,2)} = \int [\Omega_0' p_1^{(2)} + \Omega_1' p_1^{(0)}\mathcal{E} + \Omega_1 y_1^{(0)} + \delta\Omega_\phi^{(1,2)}\mathcal{E} - (f_2\mathcal{E}/f_0)(\Omega_0' p_1^{(0)}+\delta\Omega_\phi^{(1,0)})] f_0^{-1}\,dq$.

**Verification:** Fubini-reduced adjoint kernels match the forward quadratures to `rel_err_0 = 3.26e-08`, `rel_err_2 = 9.94e-08` ($n=4001$). Against exact variational `DOP853` integration at $a=0.7$, $p:12\to7$:
- $\epsilon=10^{-2}$: $|e\Phi_1^{(0)}|=1.35\times10^{-2}$ ($1.35\epsilon$), $|e\Phi_1^{(2)}|=9.40\times10^{-3}$ ($0.94\epsilon$), $|ep_1^{(2)}|=3.20\times10^{-2}$ ($3.20\epsilon$);
- $\epsilon=3\times10^{-3}$: $|e\Phi_1^{(0)}|=4.14\times10^{-3}$ ($1.38\epsilon$), $|e\Phi_1^{(2)}|=2.98\times10^{-3}$ ($0.99\epsilon$), $|ep_1^{(2)}|=9.83\times10^{-3}$ ($3.28\epsilon$);
- $\epsilon=10^{-3}$: $|e\Phi_1^{(0)}|=1.50\times10^{-3}$ ($1.50\epsilon$), $|e\Phi_1^{(2)}|=1.34\times10^{-3}$ ($1.34\epsilon$), $|ep_1^{(2)}|=3.54\times10^{-3}$ ($3.54\epsilon$).

### 1.3 Universal Kerr ISCO Pole-Order Theorem
Because $D_E(p;a)\equiv E_1(p;a)-\Omega_0(p;a)L_1(p;a) = \kappa_D(a)\,\delta p + \mathcal{O}(\delta p^2)$ vanishes **linearly** at $p_{\rm ISCO}(a)$ for all Kerr spins (analytically at $a=0$: $E_1(6)=1/(18\sqrt{2})=\Omega_0(6)L_1(6)$, $\kappa_D(0)=\sqrt{2}/48=1/(24\sqrt{2})\approx0.029463$, verified numerically by `D_E(6+1e-4)/1e-4 = 0.02946131`), the regular evolution rates diverge strictly faster than the circular rate:

| Spin $a/M$ | $p_{\rm ISCO}$ | $f_0$ (exp $-1$) | $\alpha_0$ (exp $-2$) | $f_2$ (exp $-3$) | $D_E$ (exp $+1$) | $L_0'$ (exp $+1$) |
|---:|---:|---:|---:|---:|---:|---:|
| $-0.9$ | $8.7174$ | $-0.9988$ | $-2.0346$ | $-3.0329$ | $+0.9987$ | $+0.9988$ |
| $0.0$ | $6.0000$ | $-0.9980$ | $-2.0309$ | $-3.0281$ | $+0.9980$ | $+0.9980$ |
| $+0.5$ | $4.2330$ | $-0.9968$ | $-2.0292$ | $-3.0246$ | $+0.9970$ | $+0.9968$ |
| $+0.9$ | $2.3209$ | $-0.9920$ | $-2.0310$ | $-3.0185$ | $+0.9930$ | $+0.9920$ |

Fitted log–log slopes on $\delta p\in\{10^{-2},3\times10^{-3},10^{-3}\}$ confirm $f_0\sim\delta p^{-1}$, $\alpha_0\sim\delta p^{-2}$, $f_2\sim\delta p^{-3}$ universally across Kerr spin. Combined with the linear separatrix shift $p_{\rm sep}(e,a)-p_{\rm ISCO}(a)\propto e$, the small-$e$ expansion breaks down by $\delta p\sim e$ (before the circular Ori–Thorne transition scale $\delta p\sim\epsilon^{2/5}$ for LISA EMRIs with $e\gtrsim10^{-2}$).

---

## 2. First-Principles Kerr Sasaki–Nakamura Solver (`kerr_sn_solver.py`)

We implement a self-contained spectral tridiagonal spin-weighted spheroidal harmonic solver ($s=-2$) and Sasaki–Nakamura (SN) radial ODE solver (`DOP853` in $r_*$, Cauchy-FFT Frobenius asymptotic series at horizon and infinity, exact symbolic equatorial Teukolsky source adjoints for $k\in\{-1,0,+1\}$).

**Internal identities:** SN determinant identity $|\det-\eta|/|\eta|=6.57\times10^{-16}$; Wronskian constancy $|W_R(8)/W_R(10)-1|=1.6\times10^{-13}$; $|R'_{\rm rec}-R'_{\rm FD}|/|R'|=2.7\times10^{-11}$.

**Validation vs MIT-licensed `WaSABI` exact tables** (before fast `log(r-r_+)` spline; `l_max=10` Schw, `l_max=8` Kerr):
- Schw $r_0=10$: `rel_inf = 7.73e-08`, `rel_hor = 1.37e-10`; $r_0=20$: `rel_inf = 6.37e-08`, `rel_hor = 2.19e-10`.
- Kerr $a=-0.843101, r=10.07063$: `rel_inf = 3.91e-06`, `rel_hor = 6.80e-11` (`hor=+4.4656e-7`).
- Kerr $a=-0.354892, r=10.14004$: `rel_inf = 2.71e-06`, `rel_hor = 2.40e-11`.
- Kerr $a=+0.480706, r=10.18569$: `rel_inf = 1.70e-06`, `rel_hor = 3.18e-11` (superradiant `hor=-2.9100e-8`).
- Kerr $a=+0.997964, r=10.13163$ (Thorne limit): `rel_inf = 1.43e-06`, `rel_hor = 1.30e-07` (`hor=-1.4301e-7`).

**Convergence tables (`data/kerr_sn_convergence.json`, using fast `log(d)` spline with `rel_hor = 3.4e-7`–`6.1e-7` vs `WaSABI SMRfluxdata2025` and `l_max=5` grid `rel_inf = 3.38e-3` at $p=6.25$ falling to `1.17e-5` at $p=26$):**
- Circular Schw $r_0=10$: `l_max = 4, 6, 8, 10, 12` $\implies$ `rel_inf = 3.00e-3, 8.39e-5, 2.34e-6, 2.69e-8, 9.50e-8`.
- $\mathcal{O}(e^2)$ Kerr ($a=+0.5, p=8.0$):
  - `l_max = 4, 5, 6, 7`: $\mathcal{F}_{E2} = 4.0138, 4.0914, 4.1127, 4.1183\times10^{-4}$; $\mathcal{F}_{E2}^{\mathcal{H}} = -9.087852, -9.087900, -9.087901, -9.087901\times10^{-7}$.
  - `e_probe = 0.04, 0.02, 0.01, 0.005`: $\mathcal{F}_{E2} = 3.7611, 4.0247, 4.0915, 4.1082\times10^{-4}$ (clean $4\times$ $\mathcal{O}(e_{\rm probe}^2)$ scaling).
  - `n_chi = 16, 24, 32, 48`: identical to 9 digits (`4.09145546e-4`).
  - `rtol = 1e-7, 1e-9, 1e-11`: `4.09137, 4.09143, 4.09146e-4`.

**Strong-field Kerr grid (`data/kerr_sn_flux_grid.json`, 50 points, `l_max=5`, $p\in[p_{\rm ISCO}+0.25, p_{\rm ISCO}+20]$) & Kennefick zero crossing $p_{\rm crit}(a)$ ($\alpha_0=0$):**
- `l_max=5` grid: $a=-0.9: p_{\rm crit}=9.724$ ($\delta p=1.006$); $a=-0.5: 8.482$ ($0.927$); $a=0.0: 6.614$ ($0.614$); $a=+0.5: 4.697$ ($0.464$); $a=+0.9: 2.574$ ($0.253$).
- Refined `l_max=7, e_probe=0.005` check at $a=0$ (`data/o_e4_and_pcrit.json`): **$p_{\rm crit}(0)=6.6799$**, matching Cutler–Kennefick–Poisson (1994) $6.679$ to **$0.014\%$** (`l_max=5` shifts $p_{\rm crit}$ low by $\sim0.066$ near ISCO because $\alpha_0$ crosses zero with small slope; `a!=0` `p_crit` values carry a comparable $\sim0.03$–$0.07$ `l_max=5` truncation uncertainty).
- $\mathcal{O}(e_i^4)$ truncation check (exact Peters–Mathews 0PN, $p:12\to6.5$): relative phase remainder is $0.15\%$ ($e_i=0.05$), $0.61\%$ ($0.10$), $1.37\%$ ($0.15$), $2.41\%$ ($0.20$), $5.31\%$ ($0.30$), scaling strictly as $3.57\,e_i^4$.

---

## 3. Phase benchmarks and a circular flux error budget

### 3.1 Schwarzschild benchmark at fixed final frequency

For a consistency check, run_1pa_science.py integrates a circular 1PAT1 frequency ODE using the supplied [WaSABI](https://doi.org/10.5281/zenodo.16358046) subset and compares it with the expanded quadrature using the same inputs. This comparison uses the symmetric mass ratio $\nu=\epsilon/(1+\epsilon)^2$ in the equations, and the two reference parameter ranges from [Burke et al.](https://arxiv.org/abs/2310.08927v2). At fixed final radius the orbital correction includes the endpoint term $-\Omega_f p_1/f_0$. The integrated ODE retains higher powers of $\nu$ in its phase.

| $p_i\to p_f$ | $\epsilon$ | 1PA orbital change, ODE [rad] | Quadrature [rad] |
|---|---:|---:|---:|
| $10.6025\to6.30$ | $10^{-5}$ | $+7.1184$ | $+7.1192$ |
| $15.7905\to7.00$ | $10^{-4}$ | $+12.2102$ | $+12.2085$ |

### 3.2 What the one-year percentages measure

Write the scaled circular energy flux as $\mathcal F_0^{(0)}+\epsilon\mathcal F_0^{(1)}+\cdots$. Consider a single coherent coefficient error
$$
\delta\mathcal F_{E0}^{(1)}(p)=r\mathcal F_{E0}^{(0)}(p),\qquad
\delta\mathcal F_{L0}^{(1)}(p)=r\mathcal F_{L0}^{(0)}(p)
$$
with **constant** $r$, preserving the circular balance identity. All other inputs remain fixed. The percentage is $100|r|$, the allowed error in the second-order coefficient **in units of the leading (0PA) circular flux**. Converting this to $|\delta\mathcal F_0^{(1)}/\mathcal F_0^{(1)}|$ requires the unknown coefficient itself. The relative perturbation of the physical flux at this order is $\epsilon r$.

For $\epsilon=10^{-5}$, $M=10^6M_\odot$, a year of 365.25 days corresponds to slow time $\mathcal T=\epsilon T_{\rm sec}/(GM/c^3)=64.0699584$. Define $q=E_0'/\mathcal F_{E0}^{(0)}=-1/f_0>0$. With $p_f=p_{\rm ISCO}+0.50$, solve $\int_{p_f}^{p_i}q\,dp=\mathcal T$ for the **reference** orbit. Perturbations have the same $p_i$, duration and initial phase. The perturbed endpoint is free to move.

The induced change in $f_0$ is $\epsilon r f_0$. Thus $p_1=r f_0\tilde t$ along the reference trajectory, and integrating the frequency perturbation by parts gives $\delta\Phi_{22}=rS_t$ at 1PA with
$$
S_t=2\int_{p_f}^{p_i}(\Omega_f-\Omega_0(p))\,q(p)\,dp,\qquad
S_{p_f}=-2\int_{p_f}^{p_i}\Omega_0(p)\,q(p)\,dp .
$$
The second expression applies if the stopping radius is fixed instead. The difference is $2\Omega_f\mathcal T$. The table uses $|r|_{\rm lim}=0.1/|S_t|$ for an illustrative 0.1 rad $(2,2)$ phase budget. These numbers depend on the leading flux, error shape, duration and endpoints. A general $r(p)$ belongs inside the integral.

| $a$ | $p_i$ | $p_f$ | $S_t$ [rad] | $S_{p_f}$ [rad] | $100|r|_{\rm lim}$ [%] |
|---:|---:|---:|---:|---:|---:|
| $-0.9$ | 11.618241 | 9.217352 | 0.980669 | −3.750541 | 10.1971 |
| $-0.5$ | 10.678017 | 8.054585 | 1.414854 | −4.316066 | 7.0679 |
| $0$ | 9.483806 | 6.500000 | 2.443724 | −5.288678 | 4.0921 |
| $+0.5$ | 8.250038 | 4.733003 | 5.048481 | −6.819769 | 1.9808 |
| $+0.9$ | 7.168926 | 2.820883 | 13.495405 | −9.233265 | 0.7410 |

The extra digits identify the numerical calculation on the supplied $\ell_{\max}=5$ grid. We spline the total circular energy flux against $\log(p-p_{\rm ISCO})$, split quadrature at the knots, and use a bracketed root solve. The old 2,001-point scan took the first radius meeting or exceeding one year. At the extreme spins these were $11.625602$ and $7.169383$, giving 1.005983 and 1.000254 yr. They reproduce the earlier **10.1% and 0.74%** (10.1094% and 0.7408%). Using one year gives **10.2% and 0.74%**.

As an independent endpoint check, circular_targets.py rescales the flux by $1+\lambda$, solves for the moved endpoint at fixed time, and differences $2\int\Omega_0\,d\tilde t$ at $\pm\lambda$. At $\lambda=10^{-6}$ the maximum relative deviation from $S_t$ across the five spins is below $4\times10^{-10}$. This tests quadrature and normalization on the same spline. It does not measure the error due to truncating the modes or interpolating sparse flux samples.

## 4. Incoming-phase average at an isolated resonance

### 4.1 Local assumptions and the corrected coefficient

This calculation is separate from the equatorial inspiral. A radial–polar resonance requires polar motion. Translate the action origin to the unperturbed resonance, and take the local equations
$$
\dot J=\epsilon\!\left[F+2\eta\,{\rm Re}\sum_{s>0}(g_s+B_sJ)e^{is\chi}\right],
\qquad \dot\chi=w\cdot J .
$$
Here $F,w$ are real constants, $g_s$ are complex column vectors, $(B_s)_{ij}=\partial_j g_{i,s}$, and the sum is finite. The factor $\eta$ is outside these coefficients. Define $D=F\cdot\nabla$, $\alpha=w\cdot F\ne0$, $c_s(J)=w\cdot(g_s+B_sJ)$, $h_s=Dg_s=B_sF$, and $d_s=Dc_s=w\cdot h_s$. Unless an argument is shown, evaluate at $J=0$.

Use $\delta=\sqrt{\epsilon}$, $\tau=\delta(t-t_r)$ and $j=J/\delta$. The incoming reference is $j=F\tau$, $\chi=\chi_0+\alpha\tau^2/2$. Average uniformly over the **incoming intercept** $\chi_0$ with zero incoming perturbations. This does not fix the actual phase at the perturbed crossing. Define the jump by subtracting the background drift and smoothly switching the resonant forcing off in both tails. Extract the series coefficient at finite window before removing the window as in §4.2.

The coefficient of $\epsilon\eta^2$ in $\langle\Delta J_i\rangle$ is
$$
\boxed{
C_i=\sum_{s>0}\frac{2\pi}{|s\alpha|}\,
{\rm Re}\!\left[
 (B_s)_{ij}g_{j,s}^{*}
 -\frac{h_{i,s}c_s^*+g_{i,s}d_s^*}{\alpha}
\right] .}
$$
Repeated action indices are summed. The **partial action-gradient contribution** is the first term. It gives the drift at this order only when the summed phase back-reaction vanishes. For example, $c_s(J)\equiv0$ implies $c_s=d_s=0$. A zero at the crossing alone leaves the $g_{i,s}d_s^*$ term. In one dimension $h=FB$, $c=wg$, $d=wFB$, and $\alpha=wF$. The real part of the feedback is minus twice the action term, so the sum **reverses sign**. This reduction uses the stated linear detuning. No claim is made for a general curved frequency map, variable background drift or a full matched Kerr crossing.

### 4.2 Derivation by even-window moments

For each positive $s$ write $a_s=s\alpha$ and $A(\tau)=W(\tau)e^{ia_s\tau^2/2}$, with an even real decaying window applied to the force. Define
$$
I(\tau)=\int_{-\infty}^{\tau}A(u)\,du,\quad
U(\tau)=\int_{-\infty}^{\tau}uA(u)\,du,\quad
H(\tau)=\int_{-\infty}^{\tau}I(v)\,dv,\quad
V(\tau)=\int_{-\infty}^{\tau}U(v)\,dv .
$$
Suppress the harmonic index. At first order in $\eta$ the coefficients of $e^{is\chi_0}$ in $j$ and $\chi$ are respectively
$$
j_{1,+}=gI+\delta hU,\qquad \chi_{1,+}=cH+\delta dV.
$$
Indeed $j'=F+2\eta\,{\rm Re}[(g+\delta Bj)e^{is\chi}]W$ and $\chi'=w\cdot j$, with primes here denoting $d/d\tau$. The phase average pairs only opposite harmonics. The $\delta\eta^2$ coefficient of $j'$ (hence the $\epsilon\eta^2$ coefficient of $\dot J$ after integration in physical time) is
$$
2\,{\rm Re}\left[A\,B g^* I^*
 + is\,\tau A\,h c^* H^* + is\,A\,g d^* V^*\right].
$$
The last two terms come from varying the phase in the force, including the slope in the outer and inner factors respectively.

Let $M_n=\int_{\mathbb R} u^n A(u)\,du$. The three integrals over $\tau$ reduce to
$$
\int A I^*=\tfrac12|M_0|^2,\qquad
\int\tau A H^*=\tfrac12 M_2 M_0^*,\qquad
\int A V^*=-\tfrac12 M_0 M_2^* .
$$
To see this, write each as a double integral over $\tau>u$ with common factor $A(\tau)A(u)^*$ and weights $1,\ \tau(\tau-u),\ u(\tau-u)$ respectively. Simultaneous sign reversal maps the half-plane to its complement and preserves the integrand. Half the integral over the whole plane gives the identities since $M_1=0$.

For Abel regularization $W=e^{-\lambda\tau^2}$, take $z=\lambda-ia_s/2$, $M_0=\sqrt{\pi/z}$ and $M_2=M_0/(2z)$. As $\lambda\downarrow0$, $|M_0|^2\to2\pi/|a_s|$ and $M_2/M_0\to i/a_s$. Both phase terms therefore acquire the factor $is(i/a_s)=-1/\alpha$. This also shows why a finite-window mean at a different order must not be divided by $\epsilon\eta^2$ without separation.

### 4.3 Direct phase-coupled tests

The routine paired_ode in resonance_1pa.py integrates the nonlinear equations with DOP853, evolving $j-F\tau$ and $\chi-\chi_0-\alpha\tau^2/2$ from zero. Use 16 equally spaced incoming phases, $\epsilon=10^{-3}$, $W=\exp[-(\tau/T)^8]$, $L=T\sqrt{|s\alpha|}=16$, and endpoints $\pm2T$. For each amplitude take
$$
C_{\rm num}(\eta)=\frac{\langle\Delta J(B)\rangle-\langle\Delta J(-B)\rangle}
{2\epsilon\eta^2}.
$$
At order $\eta^2$, the gradient-independent term, including the finite-window $O(\sqrt\epsilon\,\eta^2)$ mean, cancels. The quadratic-in-$B$ piece cancels as well. Only the linear-in-$B$ coefficient survives. For a single harmonic changing the sign of $\eta$ is a phase shift by $\pi/s$, sampled on both phase grids. Hence we remove the leading $O(\eta^2)$ bias in the normalized estimate by $(4C_{\rm num}(0.002)-C_{\rm num}(0.004))/3$. The comparison is to the infinite-window formula, without fitting its value.

* Scalar, $s=1$, $F=w=1$, $g=0.8+0.3i$, $B=0.6-0.2i$. The action contribution is $+2.63893783$ and the feedback is $-5.27787566$.
* Two actions, $s=2$, $F=(-1,-0.4)$, $w=(1.2,-0.7)$, $g=(0.8+0.3i,0.2-0.5i)^T$,
  $B=\left(\begin{smallmatrix}0.6-0.2i&-0.3+0.5i\\0.1+0.4i&0.7-0.2i\end{smallmatrix}\right)$.
  Here $\alpha=-0.92$, $c=0.82+0.71i$, $h=(-0.48,-0.38-0.32i)^T$, $d=-0.31+0.224i$. The action contribution $(0.375625,1.502501)$ receives a correction $(-2.132007,-2.645708)$.

| Estimate | Scalar | Two actions |
|---|---:|---:|
| $\eta=0.008$ | $-2.63906111$ | $(-1.75643594,-1.14317783)$ |
| $0.004$ | $-2.63896778$ | $(-1.75639504,-1.14319939)$ |
| $0.002$ | $-2.63894445$ | $(-1.75638481,-1.14320479)$ |
| Extrapolated | $-2.63893667$ | $(-1.75638140,-1.14320658)$ |
| Formula | $-2.63893783$ | $(-1.75638190,-1.14320716)$ |
| Relative Euclidean error after extrapolation | $4.40\times10^{-7}$ | $3.64\times10^{-7}$ |

The independent finite-window moments, smaller windows, a Gaussian check, a 32-phase grid, $\epsilon=2.5\times10^{-4}$ and tighter integration tolerances are recorded in data/resonance_checks.json. The original null-feedback geometry gives $(0.427335,0.732574)$. As a check of the distinction between a pointwise and an identically vanishing $c$, choose $F=w=(1,0)$, $g=(0,1)$, $B={\rm diag}(1,1/4)$, $s=1$. Then $c=0$ but $d=1$. The second component changes from $+\pi/2$ to $-3\pi/2$, with numerical value $-4.712388$.

### 4.4 What the Kerr flux ranges constrain

[Levati, Keeble & Cárdenas-Avendaño, Eq. (69) and Table 2](https://arxiv.org/html/2609.25392v2) give peak-to-trough ranges normalized by the midpoint of the two flux magnitudes. For $a=0.90$, $e=0.30$, $x_I=0.34202$, the dimensionless energy half-ranges are as follows.

| Resonance | $p/M$ | Total energy range in percent | Half-range as a fraction |
|---|---:|---:|---:|
| $3{:}1$ | 5.04884 | 0.0018 | $9.0\times10^{-6}$ |
| $2{:}1$ | 6.12789 | 0.023 | $1.15\times10^{-4}$ |
| $3{:}2$ | 8.65334 | 0.21 | $1.05\times10^{-3}$ |

For a single sinusoid of fixed-sign total flux the half-range is $2\eta |g_E|/|F_E|$. Even knowing the entire modulation at the crossing would leave its normal derivative undetermined. For example, the two scalar amplitudes $g+BJ$ and $g-BJ$ of §4.3 agree for every phase at $J=0$, but give opposite $C$. This is a counterexample to inferring the drift from those ranges. A Kerr phase also needs the complex mode data, sweep, gradients, and propagation of the action perturbation into the subsequent waveform. The earlier numerical phase estimates based on assumed prefactors, and the inference about which phase effect dominates, are withdrawn for all three examples.

## Reproduction and limitations

Use Python 3.10 or newer, NumPy and SciPy. Run from the directory containing this file. For the two review checks alone, run the first two Python commands. The third recalculates the science tables using the included flux grid and Schwarzschild data. To rebuild the leading-flux grid and its convergence data, run generate_sn_grid.py before the science driver.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 circular_targets.py
python3 resonance_1pa.py
python3 run_1pa_science.py
python3 kerr_geodesics.py
python3 two_timescale_1pa.py
python3 pn_eccentric_check.py
~~~

The leading numerical fluxes and the imposed error model control the interpretation of §3. The local coefficients in §4 are illustrative. Completing PC-000982 would require the self-force and spin inputs on generic Kerr orbits, a prescribed matching of the inclined dynamics across resonances and into plunge, and waveform accuracy tests under LISA observing conditions.

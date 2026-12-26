# PC-000982 · 1PA phase response for slightly eccentric equatorial Kerr inspirals

**Partial result.** A first post-adiabatic (1PA) phase model needs both the slow drift of the orbital elements and frequency corrections. Sections 1–3 calculate how supplied corrections affect the azimuthal phase through $e_i^2$. They use a numerical adiabatic (0PA) flux grid. For a one-year circular reference inspiral, the 0.1 rad budget corresponds to a constant error in the second-order circular flux coefficient of about **10.2% of the leading flux at $a=-0.9$ and 0.74% at $a=+0.9$**. Section 3 explains the change from the earlier 10.1% for the retrograde example.

Section 4 treats a separate local resonance model with constant drift, linear detuning and affine forcing amplitudes. Its phase-averaged $O(\epsilon\eta^2)$ action jump includes feedback through the resonant phase. The action-gradient contribution alone gives the opposite sign for one action. We do not convert the tabulated Kerr flux ranges into phase shifts.

The platform distinguishes [generic adiabatic Kerr waveforms](https://arxiv.org/abs/2111.05288v3), [1PA progress in special geometries](https://arxiv.org/abs/2311.01300v3) and [first-order Kerr perturbations](https://arxiv.org/abs/2611.05259v2) from its target. Here the generic Kerr dissipative second-order gravitational self-force (2GSF) and the conservative first-order frequency shifts are still inputs. This calculation does not evolve an inclined inspiral through resonance and plunge, include general secondary-spin evolution, or validate a long-observation waveform for LISA. We use $G=c=M=1$ except when converting times, $\epsilon=\mu/M$, and signed dimensionless spin $a$, positive for prograde motion.

## 1. A small-eccentricity balance model

### 1.1 Geodesic and spin inputs

Let $p$ be the dimensionless semilatus rectum and $y=e^2$. The turning points are $p/(1\pm e)$. We expand the geodesic specific energy, specific angular momentum and azimuthal frequency as $E_0+E_1 y$, $L_0+L_1 y$, $\Omega_0+\Omega_1 y$, dropping $O(y^2)$. Subscripts 0 and 1 here label Taylor coefficients in $y$. For fluxes we use subscripts 0 and 2 for the same powers, with a superscript in parentheses for the post-adiabatic order.

The code in `kerr_geodesics.py` differentiates the turning-point equations for $X=(L_z-aE)^2$. For the anomaly $\xi$ defined by $r=p/(1+e\cos\xi)$, the Mino-time equation is

$$
\frac{d\xi}{d\lambda}=
\left[\frac{p^2-(3-y)X-2eX\cos\xi}{p}\right]^{1/2}.
$$

Expanding the radial-period averages gives the frequency coefficients (see also [Fujita & Hikida](https://arxiv.org/abs/0906.1420) for the geodesic conventions). As a check, evaluate the finite-$e$ period integral with 64 points at $p=p_{\rm ISCO}+2.5$ for $a=-0.9,-0.5,0,0.5,0.9$. For $e=10^{-3}$ the maximum relative difference between the $y$ derivatives and the corresponding difference quotients for $E,L_z,\Omega_\phi,\Omega_r$ is $3.72\times10^{-7}$.

For a circular equatorial orbit, the code also includes conservative Mathisson–Papapetrou–Dixon shifts for aligned secondary spin $\sigma=\epsilon\chi_2$ with the Tulczyjew–Dixon spin condition. With $u=p^{-1/2}$ they are

$$
\left.\partial_\sigma\Omega_\phi\right|_p=
-\frac{3u^6(1-au)}{2(1+au^3)^2},
\qquad
\left.\partial_\sigma E\right|_{\Omega_\phi}=
-\frac{u^5(1-au)}{\sqrt{1-3u^2+2au^3}} .
$$

These shifts hold different variables fixed. See [Albertini et al., §§III–IV](https://arxiv.org/abs/2412.16077) for the circular spin conventions. The script checks the circular identity
$\partial_p E_\sigma-\Omega_0\partial_p J_{z,\sigma}-\Omega_\sigma L_0'=0$
using shifts at fixed radius. The largest absolute residual at $p=p_{\rm ISCO}+3$, $a=-0.9,0,0.5,0.9$, is below $5\times10^{-13}$. This check does not supply eccentric spin evolution. The separatrix routine uses the third radial root, with a rationalized prograde quadratic solution to avoid an artificial boundary at a zero of the leading coefficient. At $a=0.9$, $e=0.2$, it gives $p_{\rm sep}=2.500762$ with a root residual below $10^{-12}$.

### 1.2 Phase quadratures

In slow time $\tilde t=\epsilon t$, take $dE/d\tilde t=-\mathcal F_E$ and $dL_z/d\tilde t=-\mathcal F_L$. The fluxes include the infinity and horizon contributions. Write $\mathcal F_X=\mathcal F_{X0}^{(0)}+y\mathcal F_{X2}^{(0)}+\epsilon(\mathcal F_{X0}^{(1)}+y\mathcal F_{X2}^{(1)})$. In the following leading-order rates omit the superscript $(0)$. The identities $E_0'=\Omega_0 L_0'$ and $\mathcal F_{E0}=\Omega_0\mathcal F_{L0}$ ensure the circular subspace is invariant. Set $D_E=E_1-\Omega_0 L_1$, with primes denoting $p$ derivatives. Subtracting $\Omega_0$ times angular momentum balance from energy balance gives

$$
\begin{aligned}
 f_0&=-\mathcal F_{L0}/L_0',\\
 \alpha_0&=-\big[\mathcal F_{E2}-\Omega_0\mathcal F_{L2}
                 +(E_1'-\Omega_0 L_1')f_0\big]/D_E,\\
 f_2&=-\big[\mathcal F_{L2}+L_1'f_0+L_1\alpha_0\big]/L_0'.
\end{aligned}
$$

These formulas apply outside the separatrix where the denominators are nonzero.

Let $u_0,u_2,v$ denote supplied 1PA rate corrections, $z_0,z_2$ supplied frequency shifts, and $\varphi=\epsilon\Phi_\phi$ the scaled orbital phase. The response model is

$$
\begin{aligned}
 dp/d\tilde t &=f_0+f_2 y+\epsilon(u_0+u_2 y),\\
 dy/d\tilde t &=(\alpha_0+\epsilon v)y,\\
 d\varphi/d\tilde t &=\Omega_0+\Omega_1 y+\epsilon(z_0+z_2 y).
\end{aligned}
$$

For a pure flux perturbation preserving circular balance, apply the same linear map to the perturbed flux coefficients to obtain $u_0,v,u_2$. More general physical corrections must first be expressed in a consistent choice of orbital variables, including any corrections to the binding relations. The model carries out the response calculation given those inputs.

Use the unperturbed orbit $p_0$ as independent variable and put $y_i=e_i^2$. In the integrals below $\int$ denotes $\int_{p_i}^{p_0}dq$ with coefficients evaluated at $q$. The reference eccentricity is $y_0=y_i\mathcal E$ with $\mathcal E=\exp\int\alpha_0/f_0$. Its time and scaled phase through first order in $y_i$ are

$$
\tilde t_0=\int\left(\frac1{f_0}-y_i\frac{f_2\mathcal E}{f_0^2}\right),\quad
\varphi_0=\int\left[\frac{\Omega_0}{f_0}
 +y_i\mathcal E\left(\frac{\Omega_1}{f_0}-\frac{\Omega_0 f_2}{f_0^2}\right)\right].
$$

Compare at the same elapsed time $\tilde t_0$ for given $y_i$. With identical initial data, write
$p=p_0+\epsilon(P_0+y_iP_2)$,
$y=y_0+\epsilon y_iY$ and
$\Phi_\phi=\varphi_0/\epsilon+\Psi_0+y_i\Psi_2$,
as a double expansion through 1PA and first order in $y_i$. Linearization and the integrating factor $1/f_0$ give

$$
\begin{aligned}
P_0 &= f_0\int\frac{u_0}{f_0^2},\\
Y &= \mathcal E\int\frac{\alpha_0'P_0+v}{f_0},\\
P_2 &= f_0\int
\frac{u_2\mathcal E+f_2Y+(f_2'-f_2f_0'/f_0)\mathcal E P_0
 -(f_2\mathcal E/f_0)u_0}{f_0^2},\\
\Psi_0 &=\int \frac{\Omega_0'P_0+z_0}{f_0},\\
\Psi_2 &=\int\frac{\Omega_0'P_2+\Omega_1'\mathcal E P_0+\Omega_1Y
 +z_2\mathcal E-(f_2\mathcal E/f_0)(\Omega_0'P_0+z_0)}{f_0}.
\end{aligned}
$$

The terms in $f_2\mathcal E/f_0$ include the expansion of $d\tilde t_0/dp_0$. Interchanging the integration order gives linear kernels in `two_timescale_1pa.py`. For instance,

$$
\Psi_0(p_f)=\int_{p_i}^{p_f}
\left[\big(\Omega_0(p_f)-\Omega_0(q)\big)\frac{u_0(q)}{f_0(q)^2}
+\frac{z_0(q)}{f_0(q)}\right]\,dq .
$$

Twice the orbital phase gives the azimuthal $(2,2)$ carrier phase used below.

### 1.3 Independent check of the two expansions

The original finite-$e_i$ subtraction mixes a neglected $O(y_i^2)$ in the scaled phase into the inferred $\Psi_2$ at $O(y_i/\epsilon)$. Instead, `verify_quadrature_and_kernels` integrates the variational equations at fixed $p$ with DOP853. Differentiate $d\tilde t/dp=1/(dp/d\tilde t)$, $dy/dp$ and $d\varphi/dp$ in a parameter multiplying the 1PA inputs and keep the coefficients of $1,y_i$. If the resulting time and phase derivatives at $p_f$ are $T_0+y_iT_2$ and $H_0+y_iH_2$, the fixed-time answers are $H_0-\Omega_0 T_0$ and $H_2-\Omega_0 T_2-\Omega_1\mathcal E T_0$, with endpoint coefficients evaluated at $p_f$. This check does not use $p$ derivatives of the evolution rates.

For the smooth test inputs in that function, $a=0.7$, $p_i=12$, $p_f=7$, the relative errors decrease as the trapezoidal mesh is refined (`data/quadrature_checks.json`). The last two columns compare the integrated kernels with the forward quadratures.

| Points | $\Psi_0$ vs ODE | $\Psi_2$ vs ODE | $\Psi_0$ kernel | $\Psi_2$ kernel |
|---:|---:|---:|---:|---:|
| 1,001 | $8.16\times10^{-7}$ | $1.39\times10^{-7}$ | $5.23\times10^{-7}$ | $1.59\times10^{-6}$ |
| 2,001 | $2.04\times10^{-7}$ | $3.50\times10^{-8}$ | $1.31\times10^{-7}$ | $3.98\times10^{-7}$ |
| 4,001 | $5.10\times10^{-8}$ | $8.58\times10^{-9}$ | $3.26\times10^{-8}$ | $9.94\times10^{-8}$ |

### 1.4 Behavior near the circular ISCO

For a subextremal circular orbit, put $\Delta=p^2-2p+a^2$ and let $\Gamma$ be the circular Mino-time average of $dt/d\lambda$. The equatorial radial potential is

$$
R(r)=[(r^2+a^2)E-aL_z]^2-(r^2-2r+a^2)[r^2+(L_z-aE)^2].
$$

At the circular radius, $R=R_r=0$, $R_E=2\Delta\Gamma$, $R_{L_z}=-\Omega_0 R_E$, $R_{rr}=-2\Gamma^2\Omega_r^2$. Expanding a turning-point equation to $e^2$ yields $R_E D_E+p^2 R_{rr}/2=0$. Thus

$$
D_E=\frac{p^2\Gamma\Omega_0^2}{2\Delta}
\left(1-\frac6p+\frac{8a}{p^{3/2}}-\frac{3a^2}{p^2}\right).
$$

The bracket vanishes at $p_*=p_{\rm ISCO}$, with derivative $6(\sqrt{p_*}-a)^2/p_*^3>0$. In particular $D_E'(6;0)=\sqrt{2}/48$. The same bracket appears in $E_0'=\Omega_0 L_0'$. Both denominators vanish linearly.

For smooth finite flux coefficients with $\mathcal F_{L0}(p_*)\ne0$ and nonzero $E_1'-\Omega_0 L_1'$ and $L_1$ at $p_*$, the rate equations then give pole orders $-1,-2,-3$ for $f_0,\alpha_0,f_2$. In the synthetic test $\mathcal F_{L0}=10^{-3}$, $\mathcal F_{E2}=1.5\times10^{-3}$ and $\mathcal F_{L2}=0$, fitted log slopes for $a=-0.9,0,0.5,0.9$ are respectively in $[-0.999,-0.992]$, $[-2.035,-2.029]$, $[-3.033,-3.018]$ on offsets $0.01,0.003,0.001$. This is a conditional scaling check. The relative size of $y f_2$ can grow as $e^2/(p-p_*)^2$, so extrapolating this expansion through the separatrix is unjustified.

## 2. Leading Kerr fluxes and numerical limits

The Sasaki–Nakamura solver in `kerr_sn_solver.py` uses a finite spin-weighted spherical basis for the spheroidal angular problem, series initial conditions at finite inner and outer radii, and DOP853 evolution in the tortoise coordinate. It reconstructs the two homogeneous Teukolsky solutions and evaluates the equatorial source along the orbit. Mode frequencies are $m\Omega_\phi+k\Omega_r$. Negative frequencies are included by symmetry. The circular term comes from $k=0$. At small $e$ the $k=\pm1$ amplitudes start at order $e$, and higher sidebands first enter the power at order $e^4$ or higher.

For each energy or angular momentum channel the estimate of the $e^2$ coefficient is

$$
\widehat{\mathcal F}_2=\frac{\mathcal F_{k=0,\pm1}(p,e_{\rm probe})-\mathcal F_{k=0}(p,0)}
{e_{\rm probe}^2}.
$$

The difference has $O(e_{\rm probe}^2)$ truncation error and amplifies errors in the two flux evaluations. The 50 samples in `data/kerr_sn_flux_grid.json` use five spins, ten offsets $p-p_{\rm ISCO}$ from 0.25 to 20, $\ell_{\max}=5$, $e_{\rm probe}=0.01$, 24 anomaly points, and nominal relative and absolute radial tolerances $10^{-9}$ and $10^{-11}$. The 0PA circular **total** includes the signed horizon flux.

As an internal consistency check, `check_flux_balance` in `verify_revision.py` substitutes the saved rates into both balance equations at all 50 sites. It uses analytic circular derivatives in place of the finite differences in the rate calculation. The largest absolute residuals divided by the corresponding leading circular flux are $3.17\times10^{-9}$ for the circular equations and $2.44\times10^{-7}$ for the $e^2$ coefficients. This checks the conversion of fluxes to rates. The accuracy of the fluxes themselves must be tested separately.

The driver `generate_sn_grid.py` varies each cutoff separately (`data/kerr_sn_convergence.json`). At $a=0$, $p=10$ the relative circular infinity-flux errors against the [WaSABI](https://doi.org/10.5281/zenodo.16358046) subset for $\ell_{\max}=4,6,8,10,12$ are $3.00\times10^{-3},8.39\times10^{-5},2.34\times10^{-6},2.69\times10^{-8},9.50\times10^{-8}$. The last two values show that increasing the mode cutoff alone does not guarantee further improvement.

For the total energy coefficient at $a=0.5$, $p=8$, the first pair of columns fixes $e_{\rm probe}=0.01$ and radial relative tolerance $10^{-9}$. The second pair fixes $\ell_{\max}=5$ and relative tolerance $10^{-10}$.

| $\ell_{\max}$ | $10^4\widehat{\mathcal F}_{E2}$ | $e_{\rm probe}$ | $10^4\widehat{\mathcal F}_{E2}$ |
|---:|---:|---:|---:|
| 4 | 4.0138 | 0.040 | 3.7611 |
| 5 | 4.0914 | 0.020 | 4.0247 |
| 6 | 4.1127 | 0.010 | 4.0915 |
| 7 | 4.1183 | 0.005 | 4.1082 |

The grid estimates the zero of an interpolated $\alpha_0$ at $p=6.614$ for Schwarzschild. Replacing it locally by a four-point spline with $\ell_{\max}=7$ and $e_{\rm probe}=0.005$ gives about $6.680$ (`data/o_e4_and_pcrit.json`). Several numerical choices change together, so this difference is not an estimate of the angular cutoff error alone. The same file tests the small-eccentricity truncation separately in a Newtonian Peters–Mathews example from $p=12$ to 6.5. The phase difference between full and linear-in-$y$ **rates**, divided by the magnitude of the eccentric correction with truncated rates, is about 0.61% for $e_i=0.1$ and 2.41% for 0.2. This is only a weak-field diagnostic.

## 3. Phase benchmarks and a circular flux error budget

### 3.1 Schwarzschild benchmark at fixed final frequency

For a consistency check, `run_1pa_science.py` integrates a circular 1PAT1 frequency ODE using the supplied [WaSABI](https://doi.org/10.5281/zenodo.16358046) subset and compares it with the expanded quadrature using the same inputs. This comparison uses the symmetric mass ratio $\nu=\epsilon/(1+\epsilon)^2$ in the equations, and the two reference parameter ranges from [Burke et al.](https://arxiv.org/abs/2310.08927v2). At fixed final radius the orbital correction includes the endpoint term $-\Omega_f p_1/f_0$. The integrated ODE retains higher powers of $\nu$ in its phase.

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

| $a$ | $p_i$ | $p_f$ | $S_t$ [rad] | $S_{p_f}$ [rad] | $100\lvert r\rvert_{\rm lim}$ [%] |
|---:|---:|---:|---:|---:|---:|
| $-0.9$ | 11.618241 | 9.217352 | 0.980669 | −3.750541 | 10.1971 |
| $-0.5$ | 10.678017 | 8.054585 | 1.414854 | −4.316066 | 7.0679 |
| $0$ | 9.483806 | 6.500000 | 2.443724 | −5.288678 | 4.0921 |
| $+0.5$ | 8.250038 | 4.733003 | 5.048481 | −6.819769 | 1.9808 |
| $+0.9$ | 7.168926 | 2.820883 | 13.495405 | −9.233265 | 0.7410 |

The extra digits identify the numerical calculation on the supplied $\ell_{\max}=5$ grid. We spline the total circular energy flux against $\log(p-p_{\rm ISCO})$, split quadrature at the knots, and use a bracketed root solve. The old 2,001-point scan took the first radius meeting or exceeding one year. At the extreme spins these were $11.625602$ and $7.169383$, giving 1.005983 and 1.000254 yr. They reproduce the earlier **10.1% and 0.74%** (10.1094% and 0.7408%). Using one year gives **10.2% and 0.74%**.

As an independent endpoint check, `circular_targets.py` rescales the flux by $1+\lambda$, solves for the moved endpoint at fixed time, and differences $2\int\Omega_0\,d\tilde t$ at $\pm\lambda$. At $\lambda=10^{-6}$ the maximum relative deviation from $S_t$ across the five spins is below $4\times10^{-10}$. This tests quadrature and normalization on the same spline. It does not measure the error due to truncating the modes or interpolating sparse flux samples.

We also integrate angular momentum balance in time using $L_0'$ from a complex-step derivative. For each spin we evolve three orbits for one year, with flux multipliers $1,1+\epsilon|r|_{\rm lim},1-\epsilon|r|_{\rm lim}$. At $a=-0.9$ the fractional flux step is $1.020\times10^{-6}$, giving phase differences $+0.10000033$ and $-0.09999967$ rad. At $a=+0.9$ the step is $7.410\times10^{-8}$, giving $+0.10000009$ and $-0.09999992$ rad. These finite perturbations illustrate the linearized budget. The perturbed orbits end on opposite sides of $p_f$.

**Flux resolution.** To separate angular cutoff from radial interpolation, `circular_convergence.py` computes the two boundary fluxes for each $\ell=2,\ldots,10$ on the original grid and at the geometric midpoints in $p-p_{\rm ISCO}$. At each cutoff we sum through $\ell_{\max}$ and solve again for one year. The columns give $100|r|_{\rm lim}$ in percent of the leading flux.

| Sites | $\ell_{\max}$ | $a=-0.9$ | $a=+0.9$ |
|---:|---:|---:|---:|
| 10 | 5 | 10.197125 | 0.740993 |
| 19 | 5 | 10.197084 | 0.740992 |
| 19 | 7 | 10.194299 | 0.739964 |
| 19 | 9 | 10.194207 | 0.739833 |
| 19 | 10 | 10.194205 | 0.739819 |

On the last grid, splining the logarithm of the flux instead gives 10.194206% and 0.739818%. All these tests preserve the quoted 10.2% and 0.74% after rounding. They probe changes in the numerical inputs, without bounding the omitted multipoles or the underlying radial-solver errors. The mode sums and all endpoint solves are in `data/circular_convergence.json`.

**Separate leading-flux data.** We also sample the [WaSABI circular Kerr table](https://github.com/BlackHolePerturbationToolkit/WaSABI/blob/44ac36f3c592f666c6d410851d33b7c1a05d0f08/InspiralModels/sf_data/1SF_Flux/Kerr_Circ/SMRfluxdata2025_36x36.data) at these 19 radii for each spin. We use the variables $\log(1-a),\sqrt{p_{\rm ISCO}/p}$ and rescalings $p^5\mathcal F^\infty,p^{15/2}\mathcal F^H$ of [0PAKerr.m](https://github.com/BlackHolePerturbationToolkit/WaSABI/blob/44ac36f3c592f666c6d410851d33b7c1a05d0f08/InspiralModels/0PAKerr.m). Our interpolation of the $36\times36$ central values uses tensor-product barycentric polynomials. With the same one-year calculation this gives **10.1942% and 0.73981%**. Bicubic interpolation gives the same displayed values. This comparison changes the flux data while retaining the phase model.

Pointwise differences can be larger. At $a=+0.9$ the maximum relative difference of the computed total flux from the barycentric values over all 19 sites is 3.84% for $\ell_{\max}=5$ and 0.110% for $\ell_{\max}=10$. Among sampled radii on the one-year WaSABI trajectory the corresponding maxima are 2.61% and 0.0481%. These are comparisons at discrete radii. See `wasabi_circular_check.py` and `data/wasabi_circular_check.json`.

### 3.3 Eccentric sensitivities and separate diagnostics

For the same $p_i,p_f$ as §3.2 the coefficient of $e_i^2$ in the response is evaluated at the reference time $\tilde t_0(p_f,y_i)$ of §1.2. That time itself changes with $y_i$. The 1PA perturbation is compared with its reference at fixed time for each $y_i$. The **one-year constraint in §3.2 is circular**.

In GW radians the linear response is

$$
\delta\Phi_{22}=S_t r+e_i^2\left(S_{c,2}r+S_{E,2}r_E+S_{L,2}r_L\right).
$$

Here $r_E$ and $r_L$ multiply the respective leading **eccentric flux coefficients** to give errors in the corresponding 1PA coefficients. $S_{c,2}$ is induced by the circular coefficient error. For common $r_E=r_L$, the relevant column is the sum. The values below use the 3,001-point quadratures in `run_1pa_science.py`. Its circular $S_t$ agrees with §3.2 to within $1.2\times10^{-7}$ relative.

| $a$ | $S_{c,2}$ | $S_{E,2}$ | $S_{L,2}$ | Sum of $E,L$ | Partial horizon shift, fixed $p_f$ [rad] |
|---:|---:|---:|---:|---:|---:|
| $-0.9$ | 5.912 | −3.238 | 2.491 | −0.747 | +0.00718 |
| $-0.5$ | 5.319 | −2.845 | 2.345 | −0.501 | +0.00450 |
| $0$ | 4.489 | −2.207 | 2.116 | −0.090 | +0.00142 |
| $+0.5$ | 4.111 | −1.393 | 1.765 | +0.372 | −0.00551 |
| $+0.9$ | 6.328 | −0.785 | 1.021 | +0.237 | −0.08801 |

For example, at zero spin the coherent sum is smaller in magnitude than the energy-only coefficient by a factor of about 24.4 on this grid. Cancellation depends on the assumed profiles and the numerical eccentric fluxes.

The last column is a **separate, partial** circular estimate at fixed final frequency in the reference coordinates. It evolves primary mass and dimensionless-spin perturbations with rates $\mathcal F^H_{E0}$ and $\mathcal F^H_{L0}-2a\mathcal F^H_{E0}$, includes the resulting binding-energy variation at fixed physical frequency, and retains the original approximate radial flux change $-(2p/3)\delta M^{(1)}\partial_p\mathcal F^{(0)}_{E0}$. It omits explicit flux spin response and mass normalization. Even the radial factor $-2p/3$ is a Schwarzschild approximation at nonzero spin. These shifts are excluded from the circular error budget.

The file `data/pc000982_science_results.json` also records a single-harmonic mismatch diagnostic with $f^{-7/6}$ amplitude, the [Robson–Cornish–Liu noise model](https://arxiv.org/abs/1803.01944) including the four-year confusion fit, and a weighted least-squares removal of constant and linear phase in frequency. It uses half the mean squared residual and a nominal $1/(2\rho^2)$ criterion with $\rho=50$. It neither sets the 0.1 rad budget nor substitutes for a detector response, multi-harmonic overlap or parameter-estimation study.

## 4. Incoming-phase average at an isolated resonance

### 4.1 Local assumptions and the corrected coefficient

This calculation is separate from the equatorial inspiral. A radial–polar resonance requires polar motion. Translate the action origin to the unperturbed resonance, and take the local equations

$$
\dot J=\epsilon\!\left[F+2\eta\,{\rm Re}\sum_{s>0}(g_s+B_sJ)e^{is\chi}\right],
\qquad \dot\chi=w\cdot J .
$$

Overdots denote differentiation in $t$. The drift $F$ and detuning gradient $w_j=\partial_j\omega$ are real constants. The $g_s$ are complex column vectors, $(B_s)_{ij}=\partial_j g_{i,s}$, and the sum is finite. The factor $\eta$ is outside these coefficients. Define $D=F\cdot\nabla$, $\alpha=w\cdot F\ne0$, $c_s(J)=w\cdot(g_s+B_sJ)$, $h_s=Dg_s=B_sF$, and $d_s=Dc_s=w\cdot h_s$. Unless an argument is shown, evaluate at $J=0$.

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

For one harmonic, `affine_drift(F, w, g, B, s)` in `resonance_1pa.py` returns `action`, `phase_h`, `phase_d` and their sum `total`. These are coefficients, with both $\epsilon$ and $\eta^2$ factored out. The original `analytical_jumps_single_mode` interface keeps `dJ_10_grad_DC` as the partial term. It returns the sum in `dJ_10_DC` when given the gradient matrix and returns `None` for that sum if the gradient is missing.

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

Indeed $j'=F+2\eta\,{\rm Re}[(g+\delta Bj)e^{is\chi}]W$ and $\chi'=w\cdot j$, with primes here denoting $d/d\tau$. The phase average pairs only opposite harmonics. The $\delta\eta^2$ coefficient of $j'$ (whose integral is the $\epsilon\eta^2$ coefficient of $\langle\Delta J\rangle$) is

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

In particular the jump linear in $\eta$ is $2\delta\eta\,{\rm Re}[e^{is\chi_0}g M_0]$ for this harmonic. Its term involving $\delta h$ integrates to zero by $M_1=0$. The order $\delta^2\eta^2$ calculation above retains $h$ in the phase response even though the slope drops out of the linear jump.

For Abel regularization $W=e^{-\lambda\tau^2}$, take $z=\lambda-ia_s/2$, $M_0=\sqrt{\pi/z}$ and $M_2=M_0/(2z)$. As $\lambda\downarrow0$, $|M_0|^2\to2\pi/|a_s|$ and $M_2/M_0\to i/a_s$. Both phase terms therefore acquire the factor $is(i/a_s)=-1/\alpha$. This also shows why a finite-window mean at a different order must not be divided by $\epsilon\eta^2$ without separation.

### 4.3 Direct phase-coupled tests

The routine `paired_ode` in `resonance_1pa.py` integrates the nonlinear equations with DOP853, evolving $j-F\tau$ and $\chi-\chi_0-\alpha\tau^2/2$ from zero. Use 16 equally spaced incoming phases, $\epsilon=10^{-3}$, $W=\exp[-(\tau/T)^8]$, $L=T\sqrt{|s\alpha|}=16$, and endpoints $\pm2T$. For each amplitude take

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

**Separating the errors.** Evaluating $M_0,M_2$ by a separate composite Gauss–Legendre quadrature gives the following relative differences of the finite-window coefficient from the Abel limit.

| $L$ | Scalar | Two actions |
|---:|---:|---:|
| 8 | $1.13\times10^{-4}$ | $9.31\times10^{-5}$ |
| 12 | $4.40\times10^{-6}$ | $3.63\times10^{-6}$ |
| 16 | $4.40\times10^{-7}$ | $3.64\times10^{-7}$ |

At $L=16$ the extrapolated ODE results agree with the **finite-window** moments to $2.90\times10^{-10}$ and $3.01\times10^{-10}$ relative. Thus the discrepancy with the Abel limit is largely from the window. The file `data/resonance_checks.json` also gives the individual mean jumps, a Gaussian check, a 32-phase grid, $\epsilon=2.5\times10^{-4}$ and tightened integration tolerances.

**Holding $B$ fixed.** An alternative extraction uses only positive mass ratios. At order $\eta^2$, $A_\delta=\langle\Delta J\rangle/(\delta\eta^2)$ is a quadratic polynomial in $\delta$ since the two forcing factors are each at most linear in $\delta$. The coefficient of $\delta$ is

$$
\frac{-5A_b+8A_{2b}-3A_{3b}}{2b},\qquad b=0.02 .
$$

Using the same extrapolation in $\eta^2$ gives $-2.63893667$ and $(-1.75638140,-1.14320658)$, within $4.39\times10^{-7}$ and $3.63\times10^{-7}$ of the formula in relative norm.

**Lower-order control.** For $B=0$ the coefficient at $\sqrt{\epsilon}\,\eta^2$ has mean $2\,{\rm Re}[isg c^* L_0]$ and coefficient $isg c L_2$ of $e^{2is\chi_0}$. With the Gaussian of §4.2,

$$
L_0=\int A H^*=\frac{2\sqrt{2\pi\lambda}}{4\lambda^2+a_s^2},
\qquad L_2=\int A H=\sqrt{\pi/2}\,z^{-3/2}.
$$

Both follow by integrating in $(\tau+u)/\sqrt2$ and then $(\tau-u)/\sqrt2>0$, with weight $\tau-u$. The first tends to zero, but can contribute to a finite-window mean. Using the two-action $F,w,g$ above, $s=1$, $\epsilon=10^{-4}$, $\eta=0.002$, and $\lambda=|a_s|/8^2$, the ODE mean and second harmonic have relative errors $5.71\times10^{-6}$ and $1.17\times10^{-5}$ against these finite-window values.

**Two harmonics.** The `family_check` routine evolves $J$ and $\chi$ directly for the $s=1,2$ inputs in `family_inputs`. It uses 24 phases, $\epsilon=0.004$, a common $T=12/\sqrt{|\alpha|}$ in the eighth-power window, and both signs of $\eta$ as well as of the pair of gradients. A single phase translation would not reverse both harmonics. Extrapolating from $|\eta|=0.008,0.004$ gives $(-2.25968936,-2.11121734)$ versus $(-2.25968999,-2.11122153)$ from the sum in §4.1, a relative difference of $1.37\times10^{-6}$.

**Isolating the feedback.** With $s=1$, $F=(1,0)$, $w=(1,1)$, $g=(0,1)$ and $B J=(J_1,-J_1)$, we have $B g^*=0$ and $d=0$, but $c=1$ and $h=(1,-1)$. The $h c^*$ term alone predicts $(-2\pi,2\pi)$. In `verify_revision.py --ode`, 24 phases, $L=14$, $\epsilon=0.0005$ and $\eta=0.002$ give $(-6.283206,6.283206)$.

**Null tests.** With $g$ chosen orthogonal to $w$ and $B=g\,b^T$, the original two choices of $b$ give $(0.427335,0.732574)$ and $(-3.050285,-5.229060)$, the latter with $b\cdot F=0$. Both have $c(J)\equiv0$. As a check of the distinction between a pointwise and an identically vanishing $c$, choose $F=w=(1,0)$, $g=(0,1)$, $B={\rm diag}(1,1/4)$, $s=1$. Then $c=0$ but $d=1$. The second component changes from $+\pi/2$ to $-3\pi/2$, with numerical value $-4.712388$.

### 4.4 What the Kerr flux ranges constrain

[Levati, Keeble & Cárdenas-Avendaño, Eq. (69) and Table 2](https://arxiv.org/html/2609.25392v2) give peak-to-trough ranges normalized by the midpoint of the two flux magnitudes. For $a=0.90$, $e=0.30$, $x_I=0.34202$, the dimensionless energy half-ranges are as follows.

| Resonance | $p/M$ | Total energy range in percent | Half-range as a fraction |
|---|---:|---:|---:|
| $3{:}1$ | 5.04884 | 0.0018 | $9.0\times10^{-6}$ |
| $2{:}1$ | 6.12789 | 0.023 | $1.15\times10^{-4}$ |
| $3{:}2$ | 8.65334 | 0.21 | $1.05\times10^{-3}$ |

For a single sinusoid of fixed-sign total flux the fractional half-range is $2|\eta g_E|/|F_E|$. Even the entire modulation at the crossing leaves its normal derivative undetermined. For example, the two scalar amplitudes $g+BJ$ and $g-BJ$ of §4.3 agree for every phase at $J=0$ and give opposite $C$.

The independent check in `range_certificate.py` matches the three published fractional half-ranges $R_i$ for energy, $L_z$ and $Q$ simultaneously, for each row. Take $F=(-1,-1,-1)$, $w=(-1,0,0)$, $s=1$, $\eta=R_E$, and

$$
g_i(J)=-\frac{R_i}{2 R_E}(1+\sigma J_E),\qquad \sigma=\pm1.
$$

The two local models both give $-1-R_i\cos\chi$ at the crossing, yet $C_E/(2\pi)=-\sigma/4$. These normalized examples show the ambiguity of an inference from ranges alone. They do not identify the actual Kerr force.

A Kerr phase calculation also needs the complex mode data, sweep, gradients and propagation of the action perturbation into the subsequent waveform. The old estimate multiplied a squared half-range by an assumed one radian. The ranges provide no such response factor or sign. We withdraw the numerical phase estimates and the inference about which phase effect dominates for all three examples.

## Reproduction and limitations

Run the following commands from the directory containing this file. The tested versions are Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3. The numerical dependencies are listed in `requirements.txt`. The first command after the thread settings checks the packaged results, redoes the duration and cutoff calculations, and runs additional phase averages with 24 phases at a different mass ratio. The second checks every printed table value against the saved data. The remaining commands reproduce the individual calculations. The table and range checks need only the Python standard library.

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_revision.py --ode
python3 verify_tables.py
python3 circular_targets.py
python3 circular_convergence.py
python3 wasabi_circular_check.py
python3 resonance_1pa.py
python3 range_certificate.py
~~~

For a rebuild, `generate_sn_grid.py` writes the 50 flux samples and the §2 convergence tables. The first three commands below solve radial equations and take the most time. The remaining commands use packaged data or the rebuilt versions. The science driver also runs the resonance suite. If `resonance_1pa.py` has already run, the option `--tables-only` on `run_1pa_science.py` skips that duplicate integration.

~~~bash
python3 generate_sn_grid.py
python3 circular_convergence.py --rebuild
python3 pn_eccentric_check.py
python3 wasabi_circular_check.py
python3 kerr_geodesics.py
python3 two_timescale_1pa.py
python3 run_1pa_science.py
python3 verify_revision.py --ode
python3 verify_tables.py
~~~

For a partial rebuild, `generate_sn_grid.py --grid-only --checkpoint grid.json` saves progress by radius. Use a fresh checkpoint after changing the solver. With `--reuse-modes` the driver uses circular sums from `data/circular_convergence.json` only at matching spins, radii and solver settings, summing through the requested cutoff. The eccentric modes are still solved at each site.

The leading numerical fluxes and the imposed error model control the interpretation of §3. The local coefficients in §4 are illustrative. Completing PC-000982 would require the self-force and spin inputs on generic Kerr orbits, a prescribed matching of the inclined dynamics across resonances and into plunge, and waveform accuracy tests under LISA observing conditions.

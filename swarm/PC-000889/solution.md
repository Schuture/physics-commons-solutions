# PC-000889 · Superfluidity of a thermalized dye-microcavity photon Bose–Einstein condensate

**Partial theoretical result**

## 1. Summary

Does the thermalized photon gas support superfluid motion once the response time of the solvent, particle exchange with the dye and photon loss are included? In the homogeneous model below, the tested dye-cavity parameters give **no resolved interaction-shifted sound in the box**. The moving-obstacle calculation also gives **no large reduction in drag at half the static sound speed**. These are tests of particular signatures. The condensate's superfluidity in an experiment remains open.

* **Spectrum.** The comparison speed $c_s=\sqrt{(\hbar/m)(\mu_T+\mu_K)}$ and healing length $\xi=\sqrt{\hbar/[2m(\mu_T+\mu_K)]}$ use the static, zero-momentum coupling. At the box interaction bound, with $n_0=10\,\mu{\rm m}^{-2}$ and a small Kerr background, $\xi=222.5\,\mu{\rm m}$ exceeds the $80\,\mu{\rm m}$ box. Across the nine cases in §2.3, including the higher-density comparisons, the largest sampled $\mathrm{Re}\,\omega/\epsilon_k$ among all modes in the box is only 1.0162, below the sound diagnostic of §4. In this band the heat field responds weakly at the frequencies of the photon modes.
* **Stability and acoustic-diagnostic limits.** At $\tilde g_T=1.47\times10^{-5}$, $n_0=100\,\mu{\rm m}^{-2}$, zero Kerr coupling, $\kappa=3.33\times10^9\,{\rm s}^{-1}$ and $\eta_{\rm KS}=2.55\times10^{-4}$, the full stationary four-mode model in the $80\,\mu{\rm m}$ box has a **finite growth window** from about **13.03 fs to 0.4544 µs**. With the code's unrounded $\eta_{\rm KS}$ the edges are 13.01 fs and 0.4548 µs. At 0.5, 1, 2 and 10 µs the state is damped in the box and fails the acoustic test. The 0.106 µs crossing in §3.2 is for an adiabatic reservoir without KS damping in the spatially local, zero-Kerr bulk limit. The earlier scan values $\tilde g_T n_0\gtrsim(1.4\text{--}1.6)\times10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th}\lesssim 9.50$ fs were coarse-grid samples, not necessary conditions. Refining the continuous-band acoustic diagnostic on $[\pi/L,2.9\,\mu{\rm m}^{-1}]$ (zero Kerr coupling, fixed rates) yields marginal passage near $k=\pi/L$ for $\tilde g_T n_0>1.179\times10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th}<16.25$ fs for $\eta_{\rm KS}=2.55\times10^{-4}$ (16.22 fs unrounded) with the $[k,1.03k]$ finite-difference slope, or $\tilde g_T n_0>1.144\times10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th}<16.75$ fs (16.72 fs unrounded) with the exact local slope; along the onset boundary, $\tilde g_T n_0=1.20\times10^{-3}\,\mu{\rm m}^{-2}$ passes up to 15.96 fs (15.94 fs unrounded) and $1.47\times10^{-3}\,\mu{\rm m}^{-2}$ passes up to 13.03 fs (13.01 fs unrounded).
* **Moving defect.** At $v=0.5c_s$ the ratios $F/F_{g=0,\rm diss}$ (bulk / box) for the three primary thermo-optic sets are **0.995454 / 0.999676** for Busley with slow heating, **0.991548 / 0.978881** for Busley with Dirichlet mirrors and **0.999612 / 0.999340** for Stein. Both runs in each pair use the same velocity, damping and momentum limits. The largest thermo-optic reduction is about 2.11%. At much lower speeds the dynamically stable **thermo-optic** sets give negative linear-response drag from the delayed thermal wake (that sign change in a pumped system does not establish a dissipationless interval). By contrast, the dynamically stable **Kerr-only** baseline ($\tilde g_T=0$, $\tilde g_K=10^{-8}$, $n_0=100\,\mu{\rm m}^{-2}$) has no thermal lag and gives strictly **positive** drag at low speed ($F/F_{\rm ideal}=+18.26$ in bulk and $F=+1.53\times10^{-30}$ N in the box at $v=10^{-5}$ m/s; at $v=0.5c_s$, $F/F_{g=0,\rm diss}$ is 0.916754 in bulk and 0.997002 in the box).
* **Static defect in imposed flow.** At $v_0=0.5c_s$ the bulk backward-ring ratios are 0.968650 and 0.963955 for the two Busley cases, 1.018018 for Stein and **1.002272** for Klaers. The last two flows have growing modes, so their steady responses are formal. The Busley rings lie below the box momentum scale. These comparisons cannot establish a critical velocity. They do not reproduce the [coherently driven oil experiment](https://arxiv.org/abs/2012.13463).
* **Vortices and currents.** Core, orbit and lifetime scales in §6 constrain the interpretation of candidate signatures. They do not determine metastability.

The model uses parameter combinations drawn from different experiments. In particular, rates inferred at 570 nm enter the 583 nm examples. The labels below identify model scenarios.

---

## 2. Model and parameters

### 2.1 Photon field, dye and heat equations

Work in the frame rotating at the condensate frequency, with the dye and solvent at rest. The linearly polarized photon field has areal density $n=|\psi|^2$, the excited dye has areal density $n_R$, and $\Delta T$ is the solvent temperature rise. The net stimulated photon gain rate is $R(n_R)$ and the mirror loss rate is $\kappa$. Our single-pole thermal model is

$$
\begin{aligned}
(i-\eta_{\rm KS})\hbar\partial_t\psi
&=\left[-\frac{\hbar^2\nabla^2}{2m}+V_D+g_K n+g_T\Delta T+g_R n_R-\mu
 +\frac{i\hbar}{2}(R(n_R)-\kappa)\right]\psi,\\
\partial_t n_R&=P_{\rm eff}-\gamma_0^R n_R-R(n_R)n+D_M\nabla^2 n_R,\\
\partial_t\Delta T&=(D_{\rm th}\nabla^2-\tau_{\rm th}^{-1})\Delta T+B n+B_R n_R .
\end{aligned}
$$

Here $\omega_c=2\pi c/\lambda_c$, $m=\hbar\omega_c(n_{\rm ref}/c)^2$ and $g_T=-(dn_{\rm ref}/dT)\hbar\omega_c/n_{\rm ref}>0$. A model for direct heating is $B=\sigma\alpha_{\rm in}(c/n_{\rm ref})\hbar\omega_c/(L_0 C_v)$ with duty cycle $\sigma$, inelastic absorption coefficient $\alpha_{\rm in}$, mirror spacing $L_0$ and volumetric heat capacity $C_v$. We set $B_R=b_R B$. For the single-pole model the static coupling is $g_T^{\rm eff}=g_T B\tau_{\rm th}$. We give its dimensionless value $\tilde g_T=mg_T^{\rm eff}/\hbar^2$ and set $\tilde g_K=mg_K/\hbar^2$. We use the rates

$$
\mu_T=\frac{\hbar}{m}\tilde g_T n_0,\qquad
\mu_K=g_K n_0/\hbar,\qquad
\mu_R=g_R n_0/\hbar .
$$

For a uniform state take $R(n_{R0})=\kappa$, balance the reservoir pump and choose the energy offset $\mu$ to cancel the uniform real shift, including the kinetic energy in a prescribed plane wave. The linearized reservoir equation has decay $\gamma_R=\gamma_0^R+\Gamma_c$ with $\Gamma_c=R'(n_{R0})n_0$ and density source $-\kappa\,\delta n$. Following the rate structure of [Erglis et al.](https://arxiv.org/pdf/2502.14986), estimate $\Gamma_c=(B_{\rm em}+B_{\rm abs})\bar n$ and $\gamma_0^R=R_{\rm pump}+\Gamma_\downarrow$. This coherent mean-field model neglects the explicit spontaneous source and its noise. The separate $k=0$ rate-equation benchmark in §3.4 retains the spontaneous term.

The Kennard–Stepanov (KS) relation gives a logarithmic frequency slope $\hbar/(k_B T)$ of the absorption-to-emission ratio. Approximating the corresponding gain slope near balance by $-\hbar\Gamma_{\rm abs}/(k_BT)$ gives the phenomenological amplitude damping coefficient $\eta_{\rm KS}=\hbar\Gamma_{\rm abs}/(2k_BT)$. We use it as a local expansion, with $T=300$ K. The dye spectrum and the noise required for a microscopic thermal-equilibrium treatment are not modeled.

### 2.2 Thermal response

Use perturbations proportional to $\exp[i(\mathbf k\cdot\mathbf r-\omega t)]$ and normalize the thermal transfer function to $\mathcal F(0,0)=1$.

**Single pole (`yukawa2d`).** For the heat equation above,

$$
\mathcal F(k,\omega)=\frac{1}{1+\ell_{\rm th}^2 k^2-i\omega\tau_{\rm th}},\qquad
\ell_{\rm th}=\sqrt{D_{\rm th}\tau_{\rm th}} .
$$

**Isothermal mirrors (`dirichlet3d`).** Following [Alaeian et al.](https://arxiv.org/abs/1710.01706), we project the heat Green function onto the longitudinal photon mode of order $q$. The normalized sum is

$$
\mathcal F(k,\omega)=
\frac{\sum_{j\ {\rm odd}} w_j/[j^2+(kL_0/\pi)^2-i\omega\tau_1]}
{\sum_{j\ {\rm odd}} w_j/j^2},\qquad
w_j=\left[\frac{8q^2}{j\pi(j^2-4q^2)}\right]^2,\qquad
\tau_1=\frac{L_0^2}{\pi^2D_{\rm th}} .
$$

The fundamental time $\tau_1$ differs from the static projection time $\tau_{\rm dir}=2\tau_1\sum_{j\ {\rm odd}} w_j/j^2$, which equals 1.855, 1.773 and 3.805 µs for the Busley, Erglis and Alaeian mirror spacings, respectively. The response shape and its static amplitude are separate inputs. For the primary examples below we retain the specified $\tilde g_T$, using $\tau_1$ in the estimate of that amplitude when no override is supplied. The separate fixed-heating comparison uses $\tau_{\rm dir}$ for the Dirichlet projection.

**Dye slab between glass substrates (`glass3d`).** This sensitivity calculation uses a uniform slab profile. Write $q_s^2=k^2-i\omega/D_{\rm th}$ and $q_g^2=k^2-i\omega/D_g+(\pi/L_{\rm sub,eff})^2$, with nonnegative real parts of the square roots. The last term approximates finite mirror extent. We assume $L_{\rm sub,eff}=1$ mm, substrate conductivity $\kappa_g=1.38\,{\rm W/(m\,K)}$ and $D_g=8.3\times10^{-7}\,{\rm m^2/s}$. Matching temperature and heat flux to decaying substrate solutions gives, with solvent conductivity $\kappa_s$,

$$
\mathcal T(k,\omega)=
\frac{\langle\delta T\rangle}{B\,\delta n}
=\frac{1}{D_{\rm th}q_s^2}
\left[1-\frac{\tanh x}{x(1+\kappa_s q_s\tanh x/(\kappa_g q_g))}\right],\qquad
x=q_sL_0/2 .
$$

Here $\mathcal F=\mathcal T/\mathcal T(0,0)$ and $\mathcal T(0,0)=[L_0^2/12+\kappa_s L_0 L_{\rm sub,eff}/(2\pi\kappa_g)]/D_{\rm th}$. Only the static zero-momentum limit tends to $L_0^2/(12D_{\rm th})$ as $\kappa_g\to\infty$.

### 2.3 Model scenarios

The [Busley box study](https://arxiv.org/pdf/2112.12787) gives the scale $\tilde g\lesssim10^{-6}$, an absorption time around 50 ps, a photon lifetime around 300 ps and a trap cutoff near $2.9\,\mu{\rm m}^{-1}$. For the 583 nm box examples we take $n_{\rm ref}=1.44$, $q=7$, $L_0=q\lambda_c/(2n_{\rm ref})$, $D_{\rm th}=9.16\times10^{-8}\,{\rm m}^2/{\rm s}$ and $\Gamma_{\rm abs}=2.0\times10^{10}\,{\rm s}^{-1}$. The Stein and Klaers comparisons use the same optical frequency with $L_0=1.5\,\mu{\rm m}$. For the Busley cases we use the bound as the thermal input and add $\tilde g_K=10^{-8}$ for sensitivity, giving $1.01\times10^{-6}$ in total. The table uses this Kerr background except for the lossless Alaeian comparison. We set $\mu_R=b_R=D_M=0$ in the primary results. [Stein et al.](https://arxiv.org/pdf/1906.06214) motivate the slow relaxation and larger harmonic-trap values. The densities, effective box sizes for harmonic cases and combinations of rates are illustrative. A pulsed case is treated by a stationary duty-cycle average, which does not describe transients within a pulse. CW denotes continuous pumping.

| Parameter set | Model | Source(s) | $\tilde{g}_T$ | $n_0$ ($\mu\mathrm{m}^{-2}$) | $L_{\mathrm{box}}$ ($\mu\mathrm{m}$) | $\kappa$ ($10^9$ s⁻¹) | $\tau_{\mathrm{th}}$ | $\ell_{\mathrm{th}}$ ($\mu\mathrm{m}$) | $\eta_{\mathrm{KS}}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `busley2022_box_stein` | `yukawa2d` | arXiv:2112.12787, 1906.06214, 2502.14986 | $10^{-6}$ | $10$ | $80$ | $3.33$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.55\times 10^{-4}$ |
| `busley2022_box_dirichlet` | `dirichlet3d` | arXiv:2112.12787, 2502.14986 | $10^{-6}$ | $10$ | $80$ | $3.33$ | $2.22\,\mu\mathrm{s}$ | $0.45$ | $2.55\times 10^{-4}$ |
| `busley2022_high_n` (optimistic) | `dirichlet3d` | arXiv:2112.12787 (100× density) | $10^{-6}$ | $1000$ | $80$ | $3.33$ | $2.22\,\mu\mathrm{s}$ | $0.45$ | $2.55\times 10^{-4}$ |
| `stein2019_harmonic` | `yukawa2d` | arXiv:1906.06214 | $10^{-4}$ | $100$ | $40$ | $3.33$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.55\times 10^{-4}$ |
| `klaers2010_upper` | `yukawa2d` | quoted in arXiv:1906.06214 | $7\times 10^{-4}$ | $500$ | $40$ | $3.33$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.55\times 10^{-4}$ |
| `erglis2025_pulsed` | `yukawa2d` | arXiv:2502.14986 ($\lambda_c=570\,\mathrm{nm}$) | $2.33\times 10^{-3}$\* | $80$ | $40$ | $7.40$ | $0.1\,\mathrm{s}$ | $95.7$ | $2.70\times 10^{-2}$ |
| `erglis2025_cw_dirichlet` | `dirichlet3d` | arXiv:2502.14986 (CW, $\sigma=1$) | $1.65\times 10^{-3}$\* | $80$ | $40$ | $7.40$ | $2.12\,\mu\mathrm{s}$ | $0.44$ | $2.70\times 10^{-2}$ |
| `alaeian2017_cw_dirichlet` | `dirichlet3d` | arXiv:1710.01706 Table 1 (methanol) | $4.15\times 10^{-6}$ | $530.5$ | $40$ | $0$ | $4.58\,\mu\mathrm{s}$ | $0.64$ | $0$ |
| `kerr_only_busley` | `yukawa2d` | arXiv:2109.11211 ($\tilde{g}_K=10^{-8}$) | $0$ | $100$ | $80$ | $3.33$ | — | — | $2.55\times 10^{-4}$ |

The starred thermal amplitudes use a 5% inelastic fraction, $\Gamma_{\rm abs}=B_{\rm abs}(M-\bar M_e)$ with $B_{\rm abs}=492\,{\rm s}^{-1}$, $M=4.4\times10^9$ and $\bar M_e=9\times10^7$. We take $B_{\rm em}=23.3\times10^3\,{\rm s}^{-1}$, $\Gamma_\downarrow=244\times10^6\,{\rm s}^{-1}$ and $\bar n=9000$. Balancing the pump against molecular decay and photon loss gives $R_{\rm pump}=(\Gamma_\downarrow\bar M_e+\kappa_{570}\bar n)/(M-\bar M_e)$ with $\kappa_{570}=7.40\times10^9\,{\rm s}^{-1}$.

The resulting $\Gamma_c=2.14128\times10^8\,{\rm s}^{-1}$ and $\gamma_R=4.63239\times10^8\,{\rm s}^{-1}$ are borrowed from the 570 nm setting for the 583 nm calculations. For $\kappa=3.33\times10^9\,{\rm s}^{-1}$, $\Gamma_{\rm eff}=\Gamma_c\kappa/\gamma_R=1.53926\times10^9\,{\rm s}^{-1}$. Holding these rates fixed while varying density isolates the effect of the interaction. It is not a fit to the density dependence of exchange. In the lossless comparison we approximate the density by $6\times10^4/[\pi(6\,\mu{\rm m})^2]$. For Dirichlet rows the table uses $\tau_1$ and $L_0/\pi$. Details of the rate estimates, duty cycles and thermal overrides are in `make_parameter_sets`.

---

## 3. Linearized spectrum and stability

### 3.1 Response after eliminating dye and heat fluctuations

Linearize about $\psi=\sqrt{n_0}e^{i\mathbf k_0\cdot\mathbf r}$ in the rotating frame with $\mathbf v_0=\hbar\mathbf k_0/m$. For $\epsilon_k=\hbar k^2/(2m)$ and $f_R=\kappa/(\gamma_R+D_Mk^2-i\omega)$, the two kernels multiplying the density perturbation are

$$
\mathcal U_R=\mu_K+\mu_T\mathcal F(k,\omega)(1-b_R f_R)-\mu_R f_R,\qquad
\mathcal U_I=-\tfrac12\Gamma_c f_R .
$$

Both can be complex at finite frequency. With $W=\omega-\mathbf k\cdot\mathbf v_0$ and $E=\epsilon_k-i\eta_{\rm KS}\omega$ the photon determinant is

$$
\mathcal D(k,\omega)=W^2-E(E+2\mathcal U_R)-2i W\mathcal U_I .
$$

The two-component Bogoliubov equations give $\delta n=\chi_{nn}\delta V_D$, with

$$
\chi_{nn}(k,\omega)=\frac{2n_0}{\hbar}\frac{E}{\mathcal D(k,\omega)} .
$$

For the mode calculations we diagonalize the coupled equations before eliminating the auxiliaries. The single-pole problem has two photon amplitudes, a reservoir amplitude and a thermal amplitude. In the Dirichlet case we use one amplitude per retained odd heat mode. This keeps the thermal and dye branches in the stability check.

### 3.2 What the adiabatic criterion says

Take $s=-i\omega$ so that growth means $\mathrm{Re}\,s=\mathrm{Im}\,\omega>0$. Consider only the stationary single-pole heat kernel. For an **adiabatic** reservoir approximate $(\gamma_R+s)^{-1}$ by $\gamma_R^{-1}$, set $\eta_{\rm KS}=D_M=\mu_R=b_R=0$, and let $\Gamma=\Gamma_{\rm eff}=\Gamma_c\kappa/\gamma_R$, $\gamma_0=1/\tau_{\rm th}$ and $\gamma_k=\gamma_0+D_{\rm th}k^2$. The cubic has the form

$$
(s+\gamma_k)[s^2+\Gamma s+\epsilon_k(\epsilon_k+2\mu_K)]+2\gamma_0\epsilon_k\mu_T=0.
$$

For $k>0$, $\mu_T>0$ and $\mu_K\ge0$ its coefficients are positive. For a monic cubic the remaining Routh–Hurwitz condition for strict damping is

$$
a_2a_1-a_0 =
\Gamma[\gamma_k(\gamma_k+\Gamma)+\epsilon_k(\epsilon_k+2\mu_K)]
-2\gamma_0\epsilon_k\mu_T > 0 .
$$

With no reservoir damping the margin is negative at each $k>0$ in this single-pole model. With $\Gamma>0$, **zero spatial diffusion** ($\gamma_k=\gamma_0$), **zero Kerr** and a **bulk** continuum, minimize the upper bound on $\mu_T$ over $\epsilon_k>0$. The minimum occurs at $\epsilon_*=\sqrt{\gamma_0(\gamma_0+\Gamma)}$ and gives

$$
\mu_T < \Gamma\sqrt{1+\Gamma\tau_{\rm th}} .
$$

Equality gives a marginal pair. For $\mu_T>\Gamma$ strict damping in this limit returns for $\tau_{\rm th}>[(\mu_T/\Gamma)^2-1]/\Gamma$. In the example below $\mu_T=1.97198\times10^{10}\,{\rm s}^{-1}$ and $\Gamma=1.53926\times10^9\,{\rm s}^{-1}$, giving **0.10598 µs**. The minimizing momentum need not be available in a box. Moreover, $\gamma_R=4.63239\times10^8\,{\rm s}^{-1}$ is smaller than $\epsilon_{\rm box}=1.03437\times10^{10}\,{\rm s}^{-1}$ here. Replacing the reservoir response by its zero-frequency value is consequential.

### 3.3 Full stability window for the review parameters

Use the 583 nm, $L=80\,\mu{\rm m}$ parameters of `busley2022_box_stein` with $n_0=100\,\mu{\rm m}^{-2}$, $\tilde g_T=1.47\times10^{-5}$, $\tilde g_K=\mu_R=b_R=D_M=0$. Keep $\tilde g_T$ fixed as $\tau_{\rm th}$ varies, so the heating coefficient in the linearized equation is proportional to $1/\tau_{\rm th}$. This scan varies the heating power required for a fixed static coupling.

Retaining the reservoir, KS damping $\eta=\eta_{\rm KS}$ and $D_{\rm th}=9.16\times10^{-8}\,{\rm m^2/s}$ gives the four-field characteristic equation

$$
\begin{aligned}
0={}&[(1+\eta^2)s^2+2\eta\epsilon_k s+\epsilon_k^2]\,(s+\gamma_R)(s+\gamma_k)\\
 &+\Gamma_c\kappa s(s+\gamma_k)
   +2\gamma_0\mu_T(\epsilon_k+\eta s)(s+\gamma_R).
\end{aligned}
$$

Define $G(\tau)=\max_{k,j}\mathrm{Im}\,\omega_j(k,\tau)$ on **both endpoints and the interior** of $[\pi/L,2.9\times10^6]\,{\rm m}^{-1}$. All four modes count, including modes that fail the sound test. For $10^{-15}\le\tau\le0.1$ s the positive region is between the two crossings tabulated below. The endpoints are marginal. We refined local maxima of the eigenvalues in $k$ and found the zeros in $\log\tau$. Independently, [CERTIFICATE.md](CERTIFICATE.md) details how root isolation of the quartic Hurwitz determinant checks for additional crossings over the continuous band.

| $\eta_{\rm KS}$ | Momentum treatment | Start of growth (fs) | End of growth (µs) |
|---|---|---:|---:|
| $2.55\times10^{-4}$ | Posted grid filtered at $\pi/L$ | 13.0308 | 0.401041 |
| $2.55\times10^{-4}$ | Refined band and Hurwitz check | 13.0303 | 0.454380 |
| Unrounded | Posted grid filtered at $\pi/L$ | 13.0106 | 0.401481 |
| Unrounded | Posted grid with original growth tolerance | 13.0109 | 0.399595 |
| Unrounded | 65 log points including both endpoints | 13.0102 | 0.454822 |
| Unrounded | 257 log points including both endpoints | 13.0102 | 0.454822 |
| Unrounded | Refined band and Hurwitz check | 13.0102 | 0.454822 |

![Time interval with a growing mode and two magnified views of the sign changes](fig_stability_window.png)

The code uses $\eta_{\rm KS}=2.5460775259\times10^{-4}$ before rounding. The strip shows the growing interval for the rounded damping. Panel (a) varies only the damping. Panel (b) varies only the momentum sampling, with the unrounded damping and zero growth threshold. The plotted values of $G$ are in `edge_scans` in `stability_window.json`.

The last column of the table is sensitive to the lower limit. Filtering the old 64-point grid from $10^2$ to $2.9\times10^6\,{\rm m}^{-1}$ leaves 27 points starting at $41761.24\,{\rm m}^{-1}$. The long-time crossing actually occurs at $\pi/L=39269.91\,{\rm m}^{-1}$. The short-time crossing occurs near $7.60\times10^5\,{\rm m}^{-1}$ for unrounded damping. The tolerance row uses $G>10^{-6}\max(\kappa,\mu_T,\mu_K,1\,{\rm s}^{-1})$, or about $1.97\times10^4\,{\rm s}^{-1}$. The other rows use the sign of $G$.

| $\tau_{\rm th}$ | $G$ (s⁻¹), $\eta=2.55\times10^{-4}$ | $G$ (s⁻¹), unrounded $\eta$ |
|---|---:|---:|
| 10 fs | $-5.947\times10^6$ | $-5.935\times10^6$ |
| 13.1 fs | $+6.077\times10^6$ | $+8.109\times10^6$ |
| 0.10 µs | $+1.477\times10^7$ | $+1.477\times10^7$ |
| 0.45 µs | $+4.057\times10^4$ | $+4.462\times10^4$ |
| 0.46 µs | $-5.093\times10^4$ | $-4.687\times10^4$ |
| 0.50 µs | $-3.803\times10^5$ | $-3.762\times10^5$ |
| 1 µs | $-1.046\times10^6$ | $-1.046\times10^6$ |
| 2 µs | $-5.328\times10^5$ | $-5.328\times10^5$ |
| 10 µs | $-1.147\times10^5$ | $-1.147\times10^5$ |

`verify_results.py` repeats the calculation in density and phase variables on 8,193 uniformly spaced momenta. This gives the same growth signs at 13.0 and 13.1 fs and at 0.45 and 0.46 µs. At 0.5, 1, 2 and 10 µs the maximum rates differ from the refined values by less than $10^{-7}$ in relative terms for both damping choices.

The difference between the two stable sides matters physically. At long times the frequency-dependent thermal term becomes small at fixed nonzero photon frequency, allowing dissipation to dominate while the interaction-induced shift disappears. The small ratio $2mD_{\rm th}/\hbar=1.37\times10^{-8}$ alone does not fix the sign of $G$. See `stability_window.py` and `stability_window.json` for the inputs, maxima, grid comparison and brackets.

### 3.4 Checks on limiting cases

The glass calculation uses a series at $|x|<0.01$ in §2.2. The switch check evaluates the normalized transfer function on either side at $k=0$, with $\omega=D_{\rm th}(0.02/L_0)^2(1\pm10^{-12})$. The force checks at the end of the table include finite broadening. The ideal Gaussian uses $10^6$ s⁻¹, the narrow GP defect uses $0.01\mu_K$ and the Galilean comparison uses $0.02\mu_K$ in both frames. The first two errors include the difference from the zero-linewidth analytical limit. See `run_benchmark_tests` for these controls and §5.3 for quadrature errors at the actual comparison speeds.

| Limiting case / benchmark | Metric | Error / value |
|---|---|---:|
| Ideal Bose gas ($\tilde{g} = \kappa = \eta_{\mathrm{KS}} = 0$) | relative eigenvalue error | $0.0$ |
| Lossless instantaneous GP ($\mu_K > 0$) | relative eigenvalue error | $1.84\times 10^{-15}$ |
| Lossless instantaneous nonlocal GP ($\tau_{\mathrm{th}}\to 0, \ell_{\mathrm{th}}$ fixed) | relative eigenvalue error | $4.48\times 10^{-12}$ |
| Wouters–Carusotto fast-reservoir limit ($\gamma_R = 10^{14}$) | relative eigenvalue error | $1.00\times 10^{-5}$ |
| Wouters–Carusotto Goldstone diffusion $D_{\mathrm{phase}} = \hbar\mu_K/(m\Gamma_{\mathrm{eff}})$ | relative error at $k=10^2\,\mathrm{m}^{-1}$ | $4.54\times 10^{-3}$ |
| Pitaevskii dGPE ($\eta_{\mathrm{KS}} = 0.05$) exact quadratic | relative eigenvalue error | $2.77\times 10^{-15}$ |
| Erglis et al. (2025) $k=0$ resonance ($\bar{n}=9000$) | $\Omega_0/2\pi$, $\Gamma/2\pi$ (compare with $204, 110\,\mathrm{MHz}$ in the paper) | $203.92, 110.00\,\mathrm{MHz}$ |
| Erglis $k=0$ Wouters–Carusotto matrix vs analytic | relative error | $2.85\times 10^{-16}$ |
| `glass3d` $\to$ Dirichlet slab ($\kappa_{\mathrm{sub}} \to \infty$) | relative error in $\tau_{\mathrm{eff}}$ | $3.48\times 10^{-10}$ |
| Glass series switch, Busley box | relative change in $\mathcal F$ | $1.33\times10^{-9}$ |
| Matrix eigenvalues vs Schur determinant residual | max normalized residual | $9.97\times 10^{-11}$ |
| 2D ideal-gas Gaussian drag vs Bessel formula | relative error | $8.55\times 10^{-4}$ |
| 2D lossless GP $\delta$-defect drag vs $1 - c_s^2/v^2$ | abs diff at $M=0.5, 0.9, 1.2, 2.0$ | $0.00394, 0.00997, 0.00440, 0.00160$ |
| Galilean invariance (lossless GP Protocol I vs II, $M=1.5$) | relative error | $<10^{-11}$ |

---

## 4. Spectrum and parameter scans

![Sampled acoustic and stability maps, and formal static backscattering](fig1_phase_diagram.png)

### 4.1 Testing for a shifted acoustic branch

We use an operational test for a repulsive, interaction-shifted acoustic mode. A positive-frequency candidate must exceed the free photon frequency $\epsilon_k=\hbar k^2/(2m)$ by more than 25% and differ by at least 25% from the dissipative $g=0$ mode, with that difference normalized by the larger of $\epsilon_k$ and the reference frequency. We also require $Q=\mathrm{Re}\,\omega/(2|\mathrm{Im}\,\omega|)>0.5$, a logarithmic slope between 0.75 and 1.25 measured from $k$ to $1.03k$, and no detected instability in the sampled box. The $g=0$ comparison matters because the photon–dye system can oscillate without an interaction. These thresholds are diagnostic choices. Even a positive result at one $k$ would need a resolved linear interval and a speed measurement for stronger evidence of sound.

For each set we first test a **necessary** condition across all branches. Let $A$ be the maximum of $\mathrm{Re}\,\omega_j(k)/\epsilon_k$ and $G$ the maximum of $\mathrm{Im}\,\omega_j(k)$ over the same band. The table uses 257 log-spaced momenta with both endpoints from $\pi/L$ to $2.9\,\mu{\rm m}^{-1}$, and 25 odd heat modes for Dirichlet cases. No branch selection, slope estimate or quality-factor threshold is needed if $A\le1.25$.

| Case | $\xi$ (µm) | $c_s$ (m/s, static) | $G$ (s⁻¹) | $A$ |
|---|---:|---:|---:|---:|
| Busley, 0.1 s | 222.5 | $4.26\times10^4$ | $-1.52\times10^2$ | 1.003449 |
| Busley, Dirichlet | 222.5 | $4.26\times10^4$ | $-4.53\times10^5$ | 1.003449 |
| Busley, high density | 22.2 | $4.26\times10^5$ | $-4.76\times10^5$ | 1.016165 |
| Stein | 7.07 | $1.34\times10^6$ | $-6.40\times10^2$ | 1.000532 |
| Klaers | 1.20 | $7.94\times10^6$ | $-2.27\times10^3$ | 1.001828 |
| Erglis, pulsed | 1.64 | $5.66\times10^6$ | $-1.66\times10^3$ | 1.000015 |
| Erglis, hypothetical CW | 1.95 | $4.76\times10^6$ | $-7.69\times10^5$ | 1.000017 |
| Alaeian, lossless comparison | 15.1 | $7.48\times10^5$ | $+2.82\times10^5$ | 1.000000 |
| Kerr only | 707.1 | $1.34\times10^4$ | $-4.16\times10^6$ | 1.004612 |

On the coarser 129-point grid with 15 Dirichlet modes the largest $A$ also rounds to 1.0162. See `finite_band` and `coarse_band` in `spectrum_results.json`. As a separate implementation check, `verify_results.py` writes the dynamics in real density and phase variables. The 33,410 eigenvalues on the finer grid give the same maxima to the precision shown. The legacy `max_Q_sound_box = 0` on the wider grid is a flag for an empty selection. Individual photon modes can have large $Q$. The negative finding is conditional on the tested grids and model. In particular, the CW Erglis comparison shows growth below the box cutoff on the wider grid.

**Time and coupling scans and refined diagnostic limits.** Panel (a) illustrates the single-pole model at $n_0=100\,\mu{\rm m}^{-2}$ with zero Kerr contribution and the 583 nm rates. Because $\kappa$, $\Gamma_c$, $\gamma_R$, $D_{\rm th}$ and $\eta_{\rm KS}$ are held fixed in the scan, the linear spectrum and acoustic diagnostic depend on $\tilde g_T$ and $n_0$ solely through the product $\tilde g_T n_0$ (equivalently $\mu_T=(\hbar/m)\tilde g_T n_0$). The legacy coarse scan retained in `phase_diagram_results.json` under `thresholds` uses 37 log-spaced couplings, 43 thermal rates and the filtered 64-point momentum grid of §3.3 (omitting $\pi/L$). Its smallest passing coupling-density product was $1.468\times10^{-3}\,\mu{\rm m}^{-2}$ ($1.585\times10^{-3}\,\mu{\rm m}^{-2}$ in the instantaneous scan) and its longest passing thermal time was 9.496 fs. Those numbers are coarse-grid samples, not necessary conditions. Even adding $\pi/L$ to the momentum grid while keeping the same coarse $(\tilde g_T,\omega_{\rm th}/\kappa)$ spacing leaves those retarded grid extrema unchanged (while lowering the instantaneous grid sample to $1.259\times10^{-5}$ at $n_0=100\,\mu{\rm m}^{-2}$).

To obtain the actual boundary of the diagnostic on the continuous band $[\pi/L,2.9\,\mu{\rm m}^{-1}]$ (`refined_sound_limits` in `phase_diagram_results.json`), we solve directly for the minimum $\tilde g_T n_0$ that meets the slope condition at $k=\pi/L$ (where the logarithmic slope is smallest, while $\mathrm{Re}\,\omega/\epsilon_k\simeq2.02>1.25$, the shift relative to $g=0$ is $1.01>0.25$, $Q\simeq2.37\times10^3\gg0.5$ and $k\xi\simeq0.81<1.5$) and the short-time dynamical stability onset $\tau_{\rm onset}(\tilde g_T n_0)$. Because $\tau_{\rm onset}$ scales inversely with $\mu_T$ ($\tau_{\rm onset}\approx\eta_{\rm KS}/\mu_T$ until the onset momentum reaches the $2.9\,\mu{\rm m}^{-1}$ cutoff), the longest passing thermal time occurs at the lowest passing coupling—the lower-left corner of the dashed boundary overlaid in Fig. 1(a).

| Boundary point (80 µm box, $\tilde g_K=0$) | $\tilde g_T n_0$ ($\mu{\rm m}^{-2}$) | $\mu_T/\kappa$ | $\tau_{\rm onset}$ (fs), $\eta=2.55\times10^{-4}$ | $\tau_{\rm onset}$ (fs), unrounded $\eta$ | Slope at $\pi/L$ (`1.03k` / exact) |
|---|---:|---:|---:|---:|---:|
| Refined corner (`[k, 1.03k]` slope) | $1.1789\times10^{-3}$ | 4.749 | 16.2476 | 16.2225 | 1.2500 / 1.2444 |
| Refined corner (exact $d\ln\mathrm{Re}\,\omega/d\ln k$) | $1.1438\times10^{-3}$ | 4.608 | 16.7470 | 16.7211 | 1.2557 / 1.2500 |
| Marginal sample near $\pi/L$ | $1.2000\times10^{-3}$ | 4.834 | 15.9621 | 15.9374 | 1.2467 / 1.2411 |
| Fixed-coupling benchmark (§3.3) | $1.4700\times10^{-3}$ | 5.922 | 13.0303 | 13.0102 | 1.2111 / 1.2061 |
| Higher-coupling sample | $2.0000\times10^{-3}$ | 8.057 | 9.5773 | 9.5625 | 1.1645 / 1.1604 |
| Factor-of-2 band $[\pi/L,2\pi/L]$ (`1.03k`) | $4.7624\times10^{-3}$ | 19.185 | 4.0220 | 4.0158 | 1.0765 / 1.0744 |

The quartic Hurwitz certificate (`verify_certificate.py`, standard library only) independently confirms the short-time onset at all four boundary rows—the `[k, 1.03k]` corner (growth window 16.2476 fs to 0.364405 µs for $\eta_{\rm KS}=2.55\times10^{-4}$, or 16.2225 fs to 0.364760 µs unrounded), the exact-slope corner (16.7470 fs to 0.353538 µs, or 16.7211 fs to 0.353883 µs unrounded), $\tilde g_T n_0=1.20\times10^{-3}\,\mu{\rm m}^{-2}$ (15.9621 fs to 0.370922 µs, or 15.9374 fs to 0.371284 µs unrounded) and the factor-of-two band $[\pi/L,2\pi/L]$ (4.0220 fs to 1.472065 µs, or 4.0158 fs to 1.473500 µs unrounded)—in addition to the $1.47\times10^{-3}\,\mu{\rm m}^{-2}$ benchmark of §3.3. Using `classify_point`'s small growth tolerance instead of zero changes the corner time by less than $4\times10^{-4}$ fs. At the corner, instability first sets in at $k\simeq0.680\,\mu{\rm m}^{-1}$, well below the trap cutoff, so changing $k_{\max}$ between 1.0, 2.9 and $10.0\,\mu{\rm m}^{-1}$ leaves $\tau_{\rm onset}$ unchanged to 11 digits. Lowering $\Gamma_{\rm eff}$ from 1.54 to 0.18 GHz shifts the `[k, 1.03k]` corner slightly to $\tilde g_T n_0>1.190\times10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th}<16.10$ fs (16.07 fs unrounded), and adding the physical Kerr background $\tilde g_K=10^{-8}$ shifts $\tau_{\rm onset}$ by less than 0.9% up to $n_0=1000\,\mu{\rm m}^{-2}$ (to 16.39 fs). Along the entire maximum-stable coupling envelope for $\tau_{\rm th}\ge16.75$ fs (`global_envelope_above_corner` in `phase_diagram_results.json`), no stable point satisfies the acoustic diagnostic for **any** $\tilde g_T n_0>0$: in the quartic Hurwitz polynomial $H(x,u;m)$, the dimensionless coupling $m=\mu_T/\kappa$ enters quadratically with $H(x,u;0)>0$ and leading coefficient $4u^2(x+\eta r)[(1+\eta^2)\eta(u+dx)-(1-\eta^2)x]$, which is strictly negative at $x_{\max}$ for every $\tau_{\rm th}>0.00452$ fs (and across the entire band for $\tau_{\rm th}>24.65$ fs), ruling out re-entrant stability at arbitrarily large $\tilde g_T n_0\to\infty$. As $\tau_{\rm th}\to\infty$ ($u\to0^+$), stability uniformly bounds the heating-rate ratio $w=mu=\mu_T/(\kappa^2\tau_{\rm th})\le3.914\times10^{-3}$ ($3.910\times10^{-3}$ unrounded, attained at $k=\pi/L$); in fact, `verify_certificate.py` certifies in exact standard-library rational arithmetic that $\tilde g_T n_0<1.1438\times10^{-3}\,\mu{\rm m}^{-2}$ for every stable point on $(\tau_{\rm exact},0.3535\,\mu{\rm s})$ and $w<4\times10^{-3}$ for every stable point on the overlapping continuum $[10\,{\rm ns},\infty)$ (35× overlap), whence the exact dispersion modulus inequality $|(1+\eta^2)z^2+2\eta xz+x^2|=|cz/(z+r)+2w(x+\eta z)/(z+g)|$ proves $\mathrm{Re}\,\omega/\epsilon_k<1.004$ ($\ll1.25$, a 74× margin at $1.25$) across the entire continuous band $k\in[\pi/L,2.9\,\mu{\rm m}^{-1}]$ and every $\tilde g_T n_0>0$ for all $\tau_{\rm th}\ge10$ ns (at 0.5, 1, 2 and 10 µs for $\tilde g_T n_0=1.47\times10^{-3}\,\mu{\rm m}^{-2}$, $A<1.004$, approaching the bare $g=0$ value $1.003320$); five additional rational Hurwitz witnesses certify $m<0.60$ on $[130\,{\rm fs},10\,{\rm ns}]$ and $m<0.78$ on $[100\,{\rm fs},130\,{\rm fs}]$, extending the exact rational exclusion of any stable $Q>0.5$ mode with $\mathrm{Re}\,\omega/\epsilon_k\ge1.25$ down to $\tau_{\rm th}=100$ fs ($0.1$ ps), and a Vieta trace bound ($P(-0.99u)<0$) on $\tau_{\rm th}\in(0,100\,{\rm fs}]$ proves both that the `[k, 1.03k]` slope exceeds $1.25$ for all $m\le m_{\rm exact}$ (excluding the entire L-shaped complement $\{\tau_{\rm th}>\tau_{\rm exact}\text{ or }\tilde g_T n_0\le1.1438\times10^{-3}\,\mu{\rm m}^{-2}\}$) and, via implicit differentiation of $P(z)=0$, that the exact local slope $d\ln\mathrm{Re}\,\omega/d\ln k$ exceeds $1.25$ for all $m\le4.60$ (excluding $\{\tau_{\rm th}\ge16.80\,{\rm fs}\text{ or }\tilde g_T n_0\le1.1419\times10^{-3}\,\mu{\rm m}^{-2}\}$). All of these numbers are limits of a particular diagnostic in a single-pole model—with passage at the corner occurring only marginally at $k=\pi/L$, whereas requiring a factor-of-two acoustic band $[\pi/L,2\pi/L]$ tightens the limit to $\tilde g_T n_0>4.76\times10^{-3}\,\mu{\rm m}^{-2}$ and $\tau_{\rm th}<4.02$ fs. Neither femtosecond solvent relaxation nor extrapolating a frequency-independent KS coefficient to such rates is physically realized; the refined diagnostic limits remain 8–13 orders of magnitude below physical solvent thermal times ($\sim2\,\mu{\rm s}$ to 0.1 s).

Panel (b) varies the reservoir coupling using a fast but finite $\gamma_R=100\kappa$, no KS damping, $D_{\rm th}=0$ and $(\kappa\tau_{\rm th})^{-1}=1.35\times10^{-4}$. The solid curve is the **adiabatic bulk** comparison of §3.2. The dashed curve follows the numerical growth boundary on a wider grid starting at $10^2\,{\rm m}^{-1}$. Panel (c) shows a formal static-flow ratio and a sampled Doppler growth check for the single-pole model. The white solid and dashed contours are $R_{\rm bs,ring}=0.1$ and 0.5. Markers place scenarios on the displayed axes only. Other parameters, including densities and boundary conditions, may differ. The numerical maps are illustrative.

**Additional model checks.** In the three glass comparisons at $k_{\rm box}$ the magnitude of the dynamic kernel at $\omega=\epsilon_{\rm box}$ is $1.1\times10^{-6}$ to $2.5\times10^{-6}$ of the static value. For the CW Erglis Dirichlet test, changing the relative reservoir heating from $b_R=0$ to $1.15\times10^{-4}$ changes the maximum growth from $-8.031\times10^5$ to $-8.026\times10^5\,{\rm s}^{-1}$ on its separate 200-point grid ending at $10^6\,{\rm m}^{-1}$ with 15 odd heat modes. At $b_R=0.5$ the static factor $1-b_R\kappa/\gamma_R$ is negative and the same test gives $+2.68\times10^8\,{\rm s}^{-1}$. The conclusions depend on the form of the heating model.

### 4.2 Diffusivity in the retarded Dirichlet kernel

The expression in [Alaeian et al., arXiv:1710.01706, Eq. (18)](https://arxiv.org/pdf/1710.01706#page=11) contains $(n\pi/L_0)^2-i\Omega$. With $\Omega$ in s⁻¹ the heat equation in SI units requires $(n\pi/L_0)^2-i\Omega/D_{\rm th}$ before adding $k^2$. The authors already discuss dynamical instability. The comparison here concerns the scale of the delay in that displayed expression. We make no inference about the code used in their paper.

With $D_{\rm th}=0.168/(1.9\times10^6)=8.842\times10^{-8}\,{\rm m^2/s}$, $L_0=2\,\mu{\rm m}$, $q=9$ and the density assumed in §2.3, evaluate the normalized kernel at $k=10^5\,{\rm m}^{-1}$. The static magnitude is 0.996028. At the local static frequency estimate $\sqrt{\epsilon_k(\epsilon_k+2\mu_T)}=1.0934\times10^{11}\,{\rm s}^{-1}$ the magnitude would be 0.995063 if the numerical diffusivity were set to one in SI units. With the solvent value it is $3.6052\times10^{-6}$, a fraction $3.6196\times10^{-6}$ of the static magnitude. Fig. 2(a) compares the resulting dispersions. This lossless example is unstable and supplies no steady drag prediction.

As a truncation check at this same $k$, the magnitude of the real part of the photon frequency rounds to $7.97217\times10^{10}\,{\rm s}^{-1}$ with 10, 25, 50 and 100 odd heat modes. The corresponding growth rates in s⁻¹ are $171217$, $173654$, $173658$ and $173658$. See `dirichlet3d_mode_convergence` in `spectrum_results.json`.

---

## 5. Drag and backscattering in two different protocols

![Dispersions, moving-defect force with ideal and matched dissipative references, and formal static-flow scattering](fig2_dispersion_and_drag.png)

The dye and solvent define the lab frame. Moving the obstacle and moving the fluid probe different frequencies of the thermal and reservoir kernels. Both calculations use a Gaussian $V_D=V_0\exp[-r^2/(2\sigma_D^2)]$, $\sigma_D=2\,\mu{\rm m}$ and $V_0=10^{-24}\,{\rm J}$. These are linear-response coefficients. $V_0$ sets the common force scale, and the ratios are independent of its value to this order. The calculation does not establish the range of obstacle amplitudes over which a particular experiment is linear.

### 5.1 Moving defect, stationary condensate

For velocity $\mathbf v$ the forcing frequency is $\omega_{\rm lab}=\mathbf k\cdot\mathbf v$. Positive drag opposes the motion. With $\tilde V_D(k)=2\pi\sigma_D^2 V_0\exp[-(k\sigma_D)^2/2]$ the force is

$$
F(v)=-\frac{1}{\pi^2}\int_{k_{\rm lo}}^{k_{\rm hi}}k^2|\tilde V_D(k)|^2\,dk
\int_0^{\pi/2}\cos\theta\,\mathrm{Im}\,\chi_{nn}(k,kv\cos\theta)\,d\theta .
$$

**Matched reference.** Let $F_0=F_{g=0,\rm diss}$ be the same integral with $\mu_T=\mu_K=\mu_R=0$. Keep $n_0,m,\kappa,\Gamma_c,\gamma_R,\eta_{\rm KS}$, the obstacle and the **physical speed** $v=0.5c_s$ of the interacting case. The label $g=0$ removes the conservative interactions but retains the dynamic dissipative response. Both evaluations use the same radial nodes and weights on $[0,6/\sigma_D]$ for bulk or $[\pi/L,6/\sigma_D]$ for the box approximation. The latter is a continuum with an infrared cutoff. A discrete box calculation would require the actual mode functions. The obstacle cutoff is $3.0\times10^6\,{\rm m}^{-1}$, distinct from the trap cutoff used for the spectrum in §3.3.

The free-particle momentum $2mv/\hbar$ helps place quadrature panels. Its multiple $6(2mv/\hbar)\simeq1.91\times10^4\,{\rm m}^{-1}$ for Busley lies *below* $\pi/L\simeq3.93\times10^4\,{\rm m}^{-1}$. Truncating only the reference there had made its box domain empty. The dissipative tails give finite positive reference forces. The code now rejects invalid denominators.

To separate the effect of this upper limit from quadrature error, we integrated just the omitted part of $F_0$ with the resolved angular rule. For both Busley cases it accounts for 9.22% of the bulk reference and the entire box reference. For Stein it accounts for only $9.56\times10^{-6}$ of the bulk reference and $1.31\times10^{-5}$ of the box reference. Thus the cutoff alone cannot explain the earlier large deviations for Stein. See the angular resolution test in §5.3 and `reference_tail` in `drag_results.json`.

| Case | $v$ (m/s) | Region | $F$ (N) | $F_0$ (N) | $F/F_0$ |
|---|---:|---|---:|---:|---:|
| Busley, 0.1 s | 21,316 | bulk | $6.63602\times10^{-21}$ | $6.66633\times10^{-21}$ | 0.995454 |
| | | box | $6.34328\times10^{-23}$ | $6.34534\times10^{-23}$ | 0.999676 |
| Busley, Dirichlet | 21,316 | bulk | $6.60999\times10^{-21}$ | $6.66633\times10^{-21}$ | 0.991548 |
| | | box | $6.21133\times10^{-23}$ | $6.34534\times10^{-23}$ | 0.978881 |
| Stein | 670,774 | bulk | $2.16602\times10^{-18}$ | $2.16686\times10^{-18}$ | 0.999612 |
| | | box | $1.58166\times10^{-18}$ | $1.58270\times10^{-18}$ | 0.999340 |
| Kerr only | 6,707 | bulk | $5.31459\times10^{-20}$ | $5.79718\times10^{-20}$ | 0.916754 |
| | | box | $6.45677\times10^{-22}$ | $6.47618\times10^{-22}$ | 0.997002 |

Fig. 2(c) shows the matched ratios for the three thermo-optic cases, where the maximum reduction at $v=0.5c_s$ is $1-0.978881\simeq2.11\%$. For the weak Kerr-only baseline ($\tilde g_K=10^{-8}$, $\tilde g_T=0$, $\xi=707.1\,\mu{\rm m}$), the box ratio is 0.997002 (a 0.30% reduction); its bulk ratio of 0.916754 comes from sub-box momenta ($2mv/\hbar=10^3\,{\rm m}^{-1}\ll\pi/L$) where the static shift modifies the dissipative low-$k$ tail. This is evidence against strong subsonic suppression inside the box in these examples. A single Mach number cannot exclude every critical velocity or small change in drag. In particular, $c_s$ is a static scale and need not be a propagation speed.

**Independent reference in Fig. 2(b).** For the ideal, lossless, unbounded gas, integration over the free-particle energy shell gives

$$
F_{\rm ideal}=\frac{4\pi^2n_0m^2\sigma_D^4V_0^2v}{\hbar^3}
e^{-\zeta/2}\,[I_0(\zeta/2)-I_1(\zeta/2)],\qquad
\zeta=(2mv\sigma_D/\hbar)^2 .
$$

In the same order (the three thermo-optic cases, followed by Kerr only), the *bulk* $F/F_{\rm ideal}$ at $0.5c_s$ are 0.935344, 0.931674, 0.999679 and 2.3806. For the instantaneous, lossless local Gross–Pitaevskii (GP) model the phase velocity is $\sqrt{c_s^2+(\hbar k/2m)^2}$, so the excitation shell is empty at $v<c_s$. A broadened calculation at $\tilde g_K=10^{-4}$ with $\gamma_{\rm reg}=10^{-3}\mu_K$ gives $F/F_{\rm ideal}=0.000376$ at Mach 0.5 and 0.56194 at Mach 1.5. The small subsonic value reflects this numerical broadening. No such regulator is added to the dissipative examples.

**Low velocities: thermo-optic sets versus Kerr-only baseline.** In the dynamically stable **thermo-optic** sets, a moving repulsive defect depletes the local density and a delayed reduction of the temperature produces an attractive potential in its wake, feeding energy from the pumped system into the obstacle and reversing the sign of the drag. At $v=10^{-5}\,{\rm m/s}$, bulk $F/F_{\rm ideal}$ for the three primary thermo-optic sets is $-4.45\times10^6$, $-1.31\times10^3$ and $-1.10\times10^7$, respectively (and all six stationary-stable thermo-optic sets in §2.3—including Busley high density, Klaers and pulsed Erglis—give negative low-speed drag in both bulk and box; see `low_speed_sign_all_sets` in `drag_results.json`). The ideal force vanishes linearly with $v$, so these large ratios need context. At $v=\ell_{\rm th}/\tau_{\rm th}$, the box values for the three primary thermo-optic cases are $-1.87\times10^4$, $-809$ and $-1.11\times10^6$. The time-domain examples in §7 check the sign mechanism in a reduced model. They do not calibrate these physical force magnitudes. A growing reference state cannot support this steady linear-response interpretation, so the lossless retarded Alaeian case (and the wide-grid-unstable CW Erglis case) are excluded.

By contrast, negative low-speed drag **does not occur** in the dynamically stable **Kerr-only** baseline (`kerr_only_busley`, $\tilde g_T=0$, $\tilde g_K=10^{-8}$), because there is no delayed thermal wake. Differentiating §3.1 at zero frequency with $\mathcal F(k,\omega)=f_0(k)+i\omega f_1(k)+O(\omega^2)$ and $\mu_R=b_R=D_M=0$ gives

$$
-\left.\partial_\omega\,\mathrm{Im}\,\chi_{nn}(k,\omega)\right|_{\omega=0}
=\frac{2n_0}{\hbar}
\frac{\eta_{\rm KS}+\Gamma_{\rm eff}/\epsilon_k-2\mu_T f_1(k)}
{[\epsilon_k+2(\mu_K+\mu_T f_0(k))]^2}.
$$

Only the retarded thermo-optic term $-2\mu_T f_1(k)$ can make the integrand negative. When $\mu_T=0$ (Kerr only), the numerator $\eta_{\rm KS}+\Gamma_{\rm eff}/\epsilon_k$ is strictly positive at every $k>0$; in fact, at finite frequency the full integrand $-\cos\theta\,\mathrm{Im}\,\chi_{nn}(k,kv\cos\theta)$ is pointwise positive for all $k>0$ and $\theta\in[0,\pi/2)$ whenever $v\le\sqrt{\hbar\gamma_R/(2m\eta_{\rm KS})}=3.49\times10^6\,{\rm m/s}$ (about $260c_s$), and the full speed sweep in Fig. 2(b) remains strictly positive everywhere. Substituting the linear term into the force uses $\int_0^{\pi/2}\cos^2\theta\,d\theta=\pi/4$. Independent adaptive radial integration gives the bulk low-speed coefficients relative to the ideal coefficient as $-4.45024\times10^6$, $-1313.58$ and $-1.10302\times10^7$ for the three thermo-optic sets and **$+18.2597$** for the Kerr-only set (with box force $F=+1.5311\times10^{-30}\,{\rm N}$, or $F/F_{\rm ideal}=+4.6002\times10^{-2}$, at $v=10^{-5}\,{\rm m/s}$). All four agree with the direct $10^{-5}\,{\rm m/s}$ quadrature ratios within $10^{-5}$ in relative terms (within $10^{-10}$ for Kerr only). See `small_speed_check` in `verify_results.py`.

### 5.2 Static defect in a prescribed uniform flow

Now $\omega_{\rm lab}=0$ and $\mathbf v_0=v_0\hat{\mathbf x}$. Define $k_0=mv_0/\hbar$ for this section only, $\mathbf k_{\rm lab}=k_0\hat{\mathbf x}+\mathbf k$, $d=-k_xv_0$, $\Gamma_k=-2\mathcal U_I(k,0)$ and $E_k^2=\epsilon_k[\epsilon_k+2\mathcal U_R(k,0)]$. The steady field response per $\sqrt{n_0}\tilde V_D$ is

$$
u(k,d)=\frac{d+\epsilon_k+i\Gamma_k}
{\hbar(d^2-E_k^2+i\Gamma_k d)} .
$$

The dimensionless ratio $R_{\rm bs,ring}$ divides $\int |\tilde V_D|^2 |u|^2\,d^2k/(2\pi)^2$ by the corresponding zero-interaction result at the same $v_0$. The integration region is $k_{{\rm lab},x}<0$ and $0.5k_0<|\mathbf k_{\rm lab}|<1.5k_0$. This is a bulk observable. The common factor $n_0$ cancels in the ratio. Writing $r=k/k_0$ and $q=-k_x/k$ gives the exact limits

$$
\sqrt{1.25}<r<2.5,\qquad
\max\left(\frac1r,\frac{r^2-1.25}{2r}\right)<q<
\min\left(1,\frac{r^2+0.75}{2r}\right).
$$

The kernel is static because the solvent is at rest in the lab. To test stability of the underlying flow, the *dynamic* eigenproblem retains the lab frequency in the dye and thermal equations, shifting the photon block by $\mathbf k\cdot\mathbf v_0$. The calculations presume a way of maintaining the background flow. They do not model its preparation.

| $v_0=0.5c_s$ | Primary $R_{\rm bs,ring}$ | Primary growth on wide / box grid | Glass, fixed $B$ | Glass, fixed $\tilde g_T(0)$ | Glass, fixed $\tilde g_T(k_{\rm box})$ |
|---|---:|---|---:|---:|---:|
| Busley, 0.1 s | 0.968650 | no / no | 0.999823 | 0.979486 | 0.282929 |
| Busley, Dirichlet | 0.963955 | no / no | 0.999823 | 0.979486 | 0.282929 |
| Busley, high density | 0.006131 | yes / no | $5.59\times10^{-8}$ | 0.369565 | 0.003417 |
| Stein | 1.018018 | yes / yes | 0.999679 | 0.957514 | 0.000581 |
| Klaers | **1.002272** | yes / yes | 1.000032 | 1.028701 | 0.000353 |
| Erglis, hypothetical CW | 0.000080 | yes / yes | $1.03\times10^{-5}$ | 1.007133 | 0.000872 |

Here “yes” records a sampled growing mode above $10^{-6}\kappa$ in the primary model. We used 96 log-spaced momenta from $10^2$ to $2.9\times10^6\,{\rm m}^{-1}$ plus $\pi/L$, and 17 angles from 0 to $\pi$. The box subset has $k\ge\pi/L$. For Stein and Klaers, modes parallel to the flow at $k=78539.82$ and $299207.98\,{\rm m}^{-1}$ give growth of $1.59\times10^6$ and $1.49\times10^8\,{\rm s}^{-1}$ respectively. The function `check_imposed_flow` in `verify_results.py` recovers these modes in density and phase variables and substitutes their frequencies into the determinant of §3.1. A growing mode makes the corresponding steady ring ratio **formal**.

For the first two Busley rows $2.5k_0\simeq3973\,{\rm m}^{-1}<\pi/L$, so none of the selected momentum transfers would pass the box cutoff. The same geometric limitation applies to the small Stein ratio at $v_0=0.2c_s$ in the speed sweep. There $R_{\rm bs,ring}=0.01451$ but $2.5k_0\simeq5.0\times10^4\,{\rm m}^{-1}$ is below $\pi/L=7.85\times10^4\,{\rm m}^{-1}$. The GP comparison in Fig. 2(d) uses $\gamma_{\rm reg}=10^{-2}\mu_K$ and gives 0.000817 at Mach 0.5.

The last three columns hold the primary velocity fixed and change the thermal kernel to the glass model with $L_{\rm sub,eff}=1$ mm. The first uses the modeled microscopic heating rate even where the primary coupling was overridden. The other two set the glass thermal coupling at the specified momentum equal to the primary input $\tilde g_T$. They test different normalizations. No dynamical stability is inferred for glass from the primary flags. At fixed $B$ the hypothetical high-density Busley and CW Erglis glass examples require modeled steady temperature rises of 39.5 and 342 K respectively. The latter in particular is far outside a small temperature perturbation treatment. Small formal ratios in such comparisons cannot establish superfluidity of a thermalized gas.

### 5.3 Resolving the resonances

A single angular grid can miss the peak where $kv\cos\theta$ crosses the photon frequency. For Stein at $v=0.5c_s$ and $k=9.0\times10^4\,{\rm m}^{-1}$, the peak of $-\cos\theta\,\mathrm{Im}\,\chi_{nn}$ is at 0.45037 rad with full width at half maximum 0.001057 rad. The original 140-point rule has a 0.01583 rad gap there with no node inside that width. The new rule places 48 nodes inside it. See `stein_peak` in the convergence data.

For Protocol I we use composite Gauss–Legendre quadrature in $\log k$ with a linear first panel at the origin, and additional panels near the grazing resonance in $k$. We split the projection $\cos\theta$ at the estimated peak and at multiples $1,4,16,\ldots$ of the estimated half-width on each side, then integrate in angle to remove the endpoint singularity. The estimates only place the panels. Every node uses the dynamic susceptibility of §3.1. For Protocol II the corresponding scales in $q$ are $E_k/(kv_0)$ and $\Gamma_k/(2kv_0)$. Radial breaks include angular-limit changes and peak crossings. The calculation uses the analytic bounds in §5.2 in place of an indicator on a coarse grid.

The entries below are dimensionless. The first six are moving-defect $F/F_0$ at $0.5c_s$. The last is the Klaers static-flow ring ratio at $0.5c_s$. Orders are **nodes per radial and angular panel**. Total radial counts for the production row are 648/96, 672/120 and 1176/888 (bulk/box). `drag_results.json` stores raw forces, intensities and refinements under `convergence_0p5_cs`.

| Orders | Slow bulk | Slow box | Dir. bulk | Dir. box | Stein bulk | Stein box | Klaers ring |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 × 4 | 0.99533831 | 0.99968498 | 0.99140971 | 0.97888364 | 0.99960528 | 0.99933134 | 1.00228174 |
| 8 × 8 | 0.99545389 | 0.99967621 | 0.99154830 | 0.97888126 | 0.99961203 | 0.99933959 | 1.00227207 |
| 16 × 16 | 0.99545389 | 0.99967621 | 0.99154829 | 0.97888126 | 0.99961202 | 0.99933958 | 1.00227210 |
| **24 × 24** | 0.99545389 | 0.99967621 | 0.99154829 | 0.97888126 | 0.99961202 | 0.99933958 | 1.00227210 |
| 32 × 24 | 0.99545389 | 0.99967621 | 0.99154829 | 0.97888126 | 0.99961202 | 0.99933958 | 1.00227210 |
| 24 × 32 | 0.99545389 | 0.99967621 | 0.99154829 | 0.97888126 | 0.99961202 | 0.99933958 | 1.00227210 |

The separate bulk speed sweeps in Fig. 2(b) use $20\times20$ nodes per panel. For each of the 56 speeds per case, `python3 verify_results.py --sweeps` checks $F$, $F_0$ and $F/F_0$ at $30\times28$. The largest relative changes over those quantities and speeds are $8.81\times10^{-9}$ for slow Busley, $1.44\times10^{-10}$ for Dirichlet Busley, $2.54\times10^{-7}$ for Stein and $1.06\times10^{-12}$ for Kerr only. These are comparisons at the plotted samples. Connecting lines are guides to the eye.

**Checks independent of the angular mesh.** In Protocol I write $\chi_{nn}=(n_0/\hbar)\sum_j r_j/(\omega-z_j)$ using residues of the matrix resolvent. At $a=kv$ let $S_j=\sqrt{z_j-a}\sqrt{z_j+a}$ with principal square roots, so $S_j\sim z_j$ at infinity. The symmetry $\chi(-\omega)=\chi(\omega)^*$ on the real axis makes the angular integral half the imaginary part of the integral from 0 to $\pi$. Integrating each simple pole gives

$$
\int_0^{\pi/2}\!\cos\theta\,\mathrm{Im}\,\chi_{nn}(k,a\cos\theta)\,d\theta
=\frac{\pi n_0}{2\hbar}\mathrm{Im}\sum_j\frac{-a r_j}{S_j(S_j+z_j)} .
$$

This gives the same six thermo-optic force ratios—and the Kerr-only bulk and box ratios (0.91675396 and 0.99700195)—to eight decimal places. Separately, increasing the matched upper cutoff to $8/\sigma_D$ leaves these digits unchanged. Raising the largest odd Dirichlet index from 101 to 201 changes the box ratio by less than $2\times10^{-10}$. For Klaers, direct integration in **outgoing** lab polar coordinates on the backward half-annulus gives 1.00227210 as well. In these coordinates $\mathbf k_{\rm lab}=k_0\rho(-\cos\phi,\sin\phi)$, with $0.5<\rho<1.5$ and $-\pi/2<\phi<\pi/2$. The noninteracting resonance is at $\rho=1$. For the glass comparisons the interaction can move the peak away from that radius. Using finer radial panels in the narrow cases, `check_rings` in `verify_results.py` reproduces all six primary ratios and all 18 glass ratios in §5.2 within $10^{-8}$ relative. These tests measure sensitivity to the numerical method. They leave the uncertainty of the physical inputs open.

---

## 6. Vortices and persistent currents

At $\tilde g_T=10^{-6}$ and $n_0=10\,\mu{\rm m}^{-2}$ the static $\xi=222.5\,\mu{\rm m}$ is 5.56 times the half-width of the Busley box. This leaves little room for the usual hierarchy of a bulk interaction-controlled core and a larger surrounding fluid. In a harmonic trap the oscillator length in our example is $7.31\,\mu{\rm m}$. [Krauß et al.](https://arxiv.org/abs/2608.28862) discuss how the trap itself can limit the core size even as the interaction tends to zero. Observing a finite core would therefore be ambiguous.

For a ring of radius $20\,\mu{\rm m}$ the single-quantum speed $\hbar/(mR)=6.71\times10^5\,{\rm m/s}$ is $15.7c_s$ in the low-density Busley example. The orbit takes 0.187 ns, compared with the adopted photon lifetime of 0.300 ns and absorption time of 0.050 ns. Particle turnover alone cannot determine the lifetime of a collective winding. We compute neither the barrier to a phase slip nor the decay of a prepared current. The scale comparisons in `vortex_results.json` leave open the existence and lifetimes of metastable vortices and currents, especially at higher density.

---

## 7. Independent time-domain checks

![Reduced time evolution versus linear response and sensitivity of the negative wake force](fig3_pde_and_convergence.png)

### 7.1 Quench in a reduced model

The auxiliary simulations in `pde_verification.py` use periodic boundaries, $\hbar=m=n_0=1$, a nonlinear photon field, a linearized dye equation and a single heat pole. With $\rho=|\psi|^2-1$, dye fluctuation $R$ in units of $n_0$ and heat shift $T'$ in frequency units, the equations are

$$
\begin{aligned}
i\partial_t\psi&=\left[-\nabla^2/2+V_D+g_K\rho+T'+i\Gamma_c R/2\right]\psi,\\
\partial_t R&=-\gamma_R R-\kappa\rho,\qquad
\partial_t T'=(D_{\rm th}\nabla^2-\gamma_0)T'+\mu_T\gamma_0\rho .
\end{aligned}
$$

There is no KS term here. These dimensionless runs check the signs of growth and force in simpler examples. The quantitative results in §§3.3 and 5 use the dimensional linear response. The split-step scheme propagates the kinetic term in Fourier space and advances the dye and heat with exponential updates using the density after the kinetic step.

Starting from a $10^{-4}$ density ripple, fit its Fourier amplitude to a damped or growing sinusoid, or an exponential for the overdamped case. The linear frequencies seed the fits. The root mean square residual is divided by the maximum absolute signal in the fit window. The difference between fitted and predicted frequencies is a separate check.

| Quench | $k$ | Linear $(\mathrm{Re}\,\omega,\mathrm{Im}\,\omega)$ | Fitted pair | Normalized residual |
|---|---:|---:|---:|---:|
| Lossless GP | 0.5 | $(0.51539,0.00000)$ | $(0.51539,0.00000)$ | $5.75\times 10^{-8}$ |
| Overdamped photon–dye | 0.5 | $(0.00000,-0.09088)$ | $(0.00000,-0.09013)$ | $3.54\times 10^{-9}$ |
| Retarded, lossless | 1 | $(0.57256,+0.13115)$ | $(0.57317,+0.13083)$ | $1.85\times 10^{-5}$ |
| Retarded, $\mu_T=1$ | 1 | $(0.50075,-0.05349)$ | $(0.50062,-0.05351)$ | $9.08\times 10^{-6}$ |
| Retarded, $\mu_T=3$ | 1 | $(0.65191,+0.08016)$ | $(0.65218,+0.07982)$ | $3.31\times 10^{-7}$ |

In the last two rows $(\kappa,\gamma_R,\Gamma_c)=(1,20,10)$, $\gamma_0=0.1$ and $D_{\rm th}=g_K=0$. The adiabatic margin in §3.2 would vanish at $\mu_T=1.55$ **at this $k$**. The table uses the finite-reservoir eigenvalues.

### 7.2 Moving obstacle and finite observation time

For a smooth ramp to $V_0=0.005$, measure $-\int |\psi|^2\partial_x V_D\,d^d r$ with density and potential gradient at the same time. Average over the last 40% of each 1D run and 35% of each 2D run. The dissipative comparisons use Fourier sums for the periodic box. In 1D, $\sigma_D=1$ and $(\kappa,\gamma_R,\Gamma_c)=(1,20,10)$. In 2D, $\sigma_D=1.5$ and the rates are $(1,10,6)$. The retarded cases use $\mu_T=0.8$ and $(\gamma_0,D_{\rm th})=(0.1,0.05)$ in 1D or $(0.2,0.1)$ in 2D. The instantaneous comparisons put the same strength in $g_K$. The interaction-free case retains the dissipative rates.

| Run | $v$ | End time | Mean force ($10^{-6}$) | Steady linear force ($10^{-6}$) | Relative difference |
|---|---:|---:|---:|---:|---:|
| 1D retarded | 0.1 | 80 | $-8.2196$ | $-8.1341$ | 1.05% |
| 1D retarded | 0.5 | 60 | $108.79$ | $103.09$ | 5.54% |
| 1D instantaneous | 0.5 | 60 | $11.691$ | $11.723$ | 0.27% |
| 2D retarded | 0.1 | 35 | $-5.09$ | $-5.1106$ | 0.40% |
| 2D retarded | 0.5 | 30 | $76.416$ | $75.61$ | 1.07% |
| 2D instantaneous | 0.5 | 30 | $29.511$ | $29.835$ | 1.09% |
| 2D interaction-free | 0.5 | 30 | $170.71$ | $166.2$ | 2.72% |

Here $(L,N,\Delta t)=(128,256,0.02)$ in 1D and $(48,96,0.04)$ or $(48,96,0.03)$ at $v=0.1$ or 0.5 respectively in 2D. The sign changes between the two retarded speeds in each dimension. At fixed resolution and $v=0.1$, extending the 1D run from 80 to 160 changes the discrepancy from 1.05% to 0.50%. At $V_0=0.0005$ the corresponding values are 1.26% and 0.58%. Extending the 2D run to 100 changes the discrepancy from 0.40% to 0.17%. See `wake_time_check` in `pde_results.json`.

The undamped 1D controls are less accurate. For the ideal gas at $v=0.5$ and 1.5 the means differ from the infinite-time continuum values by 49% and 289%. In the lossless GP case the subsonic mean is $3.52\times10^{-9}$ with temporal standard deviation $5.45\times10^{-9}$ and zero continuum drag. The supersonic mean differs from the continuum value by 49%. Transient oscillations in these runs preclude precision tests of the steady response.

### 7.3 Resolution and box-size sensitivity

The wake force stays negative across the following changes at $v=0.1$. These rows vary several inputs together at finite observation time. The discrepancies include time stepping, finite perturbation strength and transients, and need not decrease monotonically.

| Dimension | $(L,N,\Delta t)$ | Mean force ($10^{-6}$) | Steady linear force ($10^{-6}$) | Relative difference |
|---|---|---:|---:|---:|
| 1D | $(64,128,0.04)$ | $-8.1876$ | $-8.1478$ | 0.49% |
| 1D | $(128,256,0.02)$ | $-8.2196$ | $-8.1341$ | 1.05% |
| 1D | $(256,512,0.01)$ | $-8.2371$ | $-8.1339$ | 1.27% |
| 1D | $(256,1024,0.005)$ | $-8.2458$ | $-8.1339$ | 1.38% |
| 2D | $(32,48,0.08)$ | $-4.9741$ | $-5.1953$ | 4.26% |
| 2D | $(32,64,0.04)$ | $-5.0629$ | $-5.1953$ | 2.55% |
| 2D | $(48,96,0.04)$ | $-5.09$ | $-5.1106$ | 0.40% |
| 2D | $(48,128,0.02)$ | $-5.1334$ | $-5.1106$ | 0.45% |
| 2D | $(64,128,0.02)$ | $-5.1336$ | $-5.0888$ | 0.88% |

---

## 8. Interpretation and limits

These calculations address the thermalized dye system through a coherent field coupled to a finite reservoir, loss and a retarded solvent response. The model assumes a thermalized gas and represents the dye dynamics phenomenologically. There is no fluctuating thermal cloud, explicit noise, realistic wall profile, multilayer heat transport or microscopic measurement of the response bandwidth here. The 570 nm exchange rates are proxies for the 583 nm cases. The acoustic grid and the two obstacle protocols answer different questions. Long-time stability, small static backscattering in a prescribed flow and the sign of low-speed drag are individually insufficient to establish superfluidity.

The numerical findings concern the specified parameters and observables. An unambiguous signature in a thermalized dye cavity, or a more general exclusion of such signatures for its measured parameters, remains open. The trapped collective-mode shifts and the driven oil-cavity result cited in the problem address different experiments.

## 9. Reproduction

Run the following from the directory containing this document. Use Python with NumPy, SciPy, SymPy and Matplotlib. The first two Python commands regenerate the reviewed force and stability data. The phase diagram script reads the force and time-domain data for the plots. The last two commands verify the reported numerical values and the rational stability certificate.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 drag_and_backscattering.py
python3 stability_window.py
python3 spectrum_and_stability.py
python3 vortex_and_coherence.py
python3 pde_verification.py
python3 phase_diagram.py
python3 verify_results.py --sweeps
python3 verify_certificate.py
```

See [README.md](README.md) for file keys and [CERTIFICATE.md](CERTIFICATE.md) for the stability argument. Numerical errors quoted near machine precision can vary with the linear algebra libraries.

## 10. References

1. H. Alaeian et al., [Thermo-optical interactions in a dye-microcavity photon Bose-Einstein condensate](https://arxiv.org/abs/1710.01706). The dimensional check concerns Eq. (18) of this preprint.
2. E. Stein, F. Vewinger and A. Pelster, [Collective Modes of a Photon Bose-Einstein Condensate with Thermo-Optic Interaction](https://arxiv.org/abs/1906.06214).
3. G. Keijsers et al., [Steady-state superfluidity of light in a tunable cavity at room temperature](https://arxiv.org/abs/2012.13463). This is the oil-filled cavity reference in the problem.
4. E. Busley et al., [Compressibility and the Equation of State of an Optical Quantum Gas in a Box](https://arxiv.org/abs/2112.12787), including the supplementary material.
5. E. Stein and A. Pelster, [Photon BEC with Thermo-Optic Interaction at Dimensional Crossover](https://arxiv.org/abs/2109.11211).
6. E. Stein and A. Pelster, [Hartree-Fock Analogue Theory of Thermo-Optic Interaction](https://arxiv.org/abs/2203.16955).
7. A. Erglis et al., [Time-periodic driving of a bath-coupled open quantum gas of light](https://arxiv.org/abs/2502.14986).
8. J. Krauß et al., [Regularization of Vortex Core Size in Photon BECs due to Harmonic Trap](https://arxiv.org/abs/2608.28862).

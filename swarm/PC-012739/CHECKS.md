# Checks on buried-junction pore topology, intact-film boundaries and front coefficients

These checks concern the buried $n$-$p^+$-Si circuit topology, the four-regime
intact-film operating map and the conditional drift models. Run
`python3 review_checks.py` to regenerate [the numerical values](data/review_checks.json).
The calculations use SI units internally.

## Buried $n$-$p^+$ oxide-only pore circuit topology

Let node $B$ be the $n$-Si base (back contact), node $E$ be the $p^+$ Si emitter
and node $S$ be the bulk aqueous electrolyte. For a buried $n$-$p^+$-Si /
a-TiO$_2$ / NiFe photoanode, the illuminated homojunction connects $B$ to $E$:

$$
I_{\rm junc}(V_d)=J_L-J_{0,b}\left[\exp\!\left(\frac{V_d}{U}\right)-1\right],
\qquad V_d=\phi_E-\phi_B,\qquad U=n_{\rm id}V_T.
$$

A cylindrical pore of radius $a$ and depth $L$ through the a-TiO$_2$ oxide alone
terminates on the $p^+$ emitter (node $E$), not on the $n$-Si base (node $B$).
Therefore, between $E$ and $S$ there are two parallel paths:

1. The intact coating + catalyst branch (area fraction $1-f$, $f=\rho_{\rm pin}\pi a^2$),
   with oxide area resistance $R_{\rm ox}=L/\sigma_{e,0}$ in series with OER
   kinetics $\eta_{\rm OER}(i_{\rm int})$.
2. The oxide-only pore branch (density $\rho_{\rm pin}$), with pore plus access
   electrolyte resistance $R_{\rm pin}=[L/(\pi a^2)+1/(4a)]/\kappa_{\rm el}$ in
   series with the $p^+$-Si/electrolyte interfacial impedance $Z_{p^+\text{-Si/el}}$.

Both branches are in **series** with the buried $n$-$p^+$ diode ($B\to E$) and
in **parallel with each other** ($E\to S$). By Kirchhoff's current law at node
$B$, the external terminal current density equals the junction current:

$$
J = I_{\rm junc}(V_d) = (1-f)\,i_{\rm int} + \rho_{\rm pin}\,I_{\rm pore}.
$$

At open circuit ($J=0$), $I_{\rm junc}=0$ identically, so

$$
V_d = V_0 = U\ln\!\left(1+\frac{J_L}{J_{0,b}}\right) = 0.58242960\ {\rm V},
$$

independent of $\rho_{\rm pin}$, $a$, $L$ and $R_{\rm pin}$. Absent a separate
galvanic mixed-potential corrosion loop between bare $p^+$-Si and the NiFe
catalyst, both $E\to S$ branches equilibrate at $\phi_E-\phi_S=0$ when $J=0$,
giving $V_{\rm oc}=V_0$ with zero shunting loss. Even under anodic load in an
idealized ohmic pore limit ($R_{\rm int,pore}\ge 0$), the effective parallel
area resistance between $E$ and $S$,

$$
R_{{\rm eff},ES}=\left[\frac{1-f}{R_{\rm ox}}+\frac{\rho_{\rm pin}}{R_{\rm pin}+R_{\rm int,pore}}\right]^{-1}\le\frac{R_{\rm ox}}{1-f},
$$

acts across the oxide rather than across the buried junction.

By contrast, the withdrawn circuit $J=(1-f)i-\rho_{\rm pin}V_{\rm ph}/R_{\rm pin}$
places $R_{\rm pin}$ directly from $S$ to $B$ (in parallel with the junction),
which requires a defect penetrating through the entire $p^+$ emitter to the
$n$-Si base and neglects $n$-Si/electrolyte interfacial kinetics. Because
neither assumption is supported for an as-deposited ALD oxide pore of depth $L_0$,
the buried-junction pinhole shunt screen and its thickness boundary (previously
28.20 nm / 29.0 nm) are withdrawn. `review_checks.py` solves the coupled
three-node nonlinear KCL circuit (`solve_buried_oxide_pore_jv` and
`buried_oxide_pore_open_circuit`) numerically by root-finding across 28
thickness–density pairs spanning $L_0=1$–$2500$ nm and
$\rho_{\rm pin}=0$–$10^8$ cm$^{-2}$, verifying $\max|V_{\rm oc}-V_0|=7.7\times10^{-13}$ V
and $R_{{\rm eff},ES}\le R_{\rm ox}/(1-f)$, and confirming at $L_0=1500$ nm,
$V_{\rm app}=0.30$ V that an idealized ohmic oxide-only pore ($10^5$ cm$^{-2}$)
bypasses $R_{\rm ox}$ (raising $J$ from 12.35 to 21.30 mA cm$^{-2}$) rather than
shunting the buried junction. A companion galvanic check
(`buried_oxide_pore_galvanic_check`) further confirms that even when bare
$p^+$-Si at the pore base drives a nonzero local anodic corrosion current
($1$–$100$ mA cm$^{-2}$ at $L_0=50$ nm, $\rho_{\rm pin}=10^5$ cm$^{-2}$), KCL
at node $B$ still enforces $I_{\rm junc}=0$ and $V_d=V_0$ identically
($|V_d-V_0|<10^{-13}$ V), while the internal cathodic balance on NiFe shifts
only $\Delta\phi_{ES}$ negatively ($-25.5$ to $-254.4$ mV) rather than shunting
the buried junction. Accounting for finite lateral $p^+$ emitter sheet
resistance $R_{\rm sh}$ leaves $\phi_E(r)\equiv\phi_S$, $V_{\rm oc}=V_0$ as the
exact open-circuit solution at equal reversible potential, and even under a
$100$ mA cm$^{-2}$ local anodic corrosion current at a 50 nm pore
($\rho_{\rm pin}=10^5$ cm$^{-2}$, $R_{\rm cell}=17.84\ \mu$m) with
$R_{\rm sh}=100\ \Omega/\square$, the axisymmetric lateral spreading drop
$(R_{\rm sh}I_{\rm pore}/2\pi)\ln(R_{\rm cell}/a)=7.4\times10^{-10}$ V $<1$ nV,
justifying the lumped node-$E$ model. Solving the full 2D axisymmetric Laplace
PDE (`solve_pinhole_resistance_2d` with finite coating conductivity
$\sigma_{\rm coat}=\sigma_{e,0}=3\times10^{-4}$ S m$^{-1}$ on the equipotential
$p^+$ emitter base at $R_{\rm cell}=17.84\ \mu$m) directly confirms the
parallel-to-oxide decomposition $R_{{\rm eff},ES}$ within $0.26$–$1.79\%$ across
$L_0=25, 100$ and $500$ nm ($R_{\rm eff,2D}<R_{\rm ox}$ in every case, flux
conservation $\le 4.5\times10^{-11}$).

As an independent 2D check of the steady aqueous OH$^-$ supply formula in §5.4,
`solve_pinhole_oh_depletion_2d` solves $-\nabla\cdot(D_{\rm OH,aq}\nabla u)=0$
with uniform Neumann flux $q=J_{\rm corr}/F_{\rm Far}$ on the pore base disk.
For a flush disk ($L=0$, $a=50$ nm), refining $n_r=n_z=24,48,72,96$ converges
monotonically toward the exact Carslaw–Jaeger values $8a/(3\pi)=0.84883a$ and
$1.00000a$: at $n=72$ it gives $0.8509a$ (+0.24%) and $1.0010a$ (+0.10%), and
at $n=96$ it reaches $0.8495a$ (+0.081%) and $1.0001a$ (+0.012%), with flux
conservation error $\le 5.1\times10^{-12}$. At $L=100$ nm and $100$ mA cm$^{-2}$, the 2D
base-averaged OH$^-$ depletion agrees with the Holm/pore series estimate within
0.7–4.5% across $a=10$–$500$ nm ($2.12\times10^{-4}$ to $1.01\times10^{-3}$;
center peak $1.09\times10^{-3}$ at $a=500$ nm).

## Intact-film operating-map boundaries

For the intact (pinhole-free) buried $n$-$p^+$ operating scenario at $E_{\rm RHE}=1.53$ V
($V_{\rm app}=0.30$ V), $J_*=J_L/2=175$ A m$^{-2}$, $\sigma_{e,0}=3\times10^{-4}$ S m$^{-1}$,
$\sigma_p=0.01\sigma_{e,0}=3\times10^{-6}$ S m$^{-1}$, $v_{\rm diss}=0.05$ nm h$^{-1}$
and horizon $t_*=1000$ h, the available voltage budget is

$$
\Delta V_{\rm av}=V_0+V_{\rm app}-\eta(J_*)=0.62268954\ {\rm V},
\qquad R_*=\frac{\Delta V_{\rm av}}{J_*}=3.558226\times10^{-3}\ \Omega\,{\rm m}^2.
$$

This sets three exact thickness landmarks in the reduced 1D classifier:

- **Initial ohmic limit:** $L_{\rm ohm}=\sigma_{e,0}R_*=1067.468$ nm. For
  $L_0\ge L_{\rm ohm}$, the unpassivated film resistance already meets or
  exceeds $R_*$ (Regime 1).
- **Minimum thickness for half-current self-passivation:** the fixed-thickness
  skin target $\ell_{p,50}=(R_*-L_0/\sigma_{e,0})/(1/\sigma_p-1/\sigma_{e,0})$
  satisfies $\ell_{p,50}\le L_0$ if and only if $L_0/\sigma_p\ge R_*$, i.e.

  $$
  L_{\rm pass,min}=\sigma_p R_*=\frac{\sigma_p}{\sigma_{e,0}}L_{\rm ohm}=10.6747\ {\rm nm}.
  $$

  For $L_0<L_{\rm pass,min}$, even a completely passivated film at conductivity
  $\sigma_p$ has resistance below $R_*$, so self-passivation cannot trigger the
  $J_L/2$ criterion and uniform dissolution wins (Regime 3).
- **Uniform dissolution limit:** $L_{\rm diss}=v_{\rm diss}t_*=50.00$ nm. For
  $L_0\le L_{\rm diss}$ without prior passivation, the film dissolves before
  $t_*$ (Regime 3).

For $L_{\rm pass,min}\le L_0<L_{\rm ohm}$, the reduced stripping ODE
$\dot\ell_p=K/\ell_p-v_{\rm diss}$ with $K=D_{\rm ion}\lambda(1+\Delta V_{\rm av}/V_T)$
reaches $\ell_{p,50}$ in time

$$
t_{p50}=\frac{\ell_{p,50}}{v_{\rm diss}}\left[-1-\frac{\ln(1-x)}{x}\right],
\qquad x=\frac{v_{\rm diss}\ell_{p,50}}{K}\in(0,1),
$$

which increases strictly from $0$ to $\infty$ as $x$ increases from $0$ to $1$.
The critical diffusivity $D_{\rm crit}(L_0)$ solving
$t_{p50}=\min(t_*,L_0/v_{\rm diss})$ is therefore unique and scales inversely
with $\lambda$:

$$
\frac{D_{\rm crit,vac}(L_0)}{D_{\rm crit,const}(L_0)}
 = \frac{\lambda_{\rm const}(\nu)}{\lambda_{\rm vac}(\nu)}
 = \left(1+\sqrt{\frac{\nu}{1+\nu}}\right)^2.
$$

At $\nu=0.1$, this ratio is $1.69393$ at every $L_0\in[L_{\rm pass,min},L_{\rm ohm})$
(for example, $9.520\times10^{-24}$ vs $5.620\times10^{-24}$ m$^2$ s$^{-1}$ at
$L_0=150$ nm). As $L_0\to L_{\rm ohm}^-$, $\ell_{p,50}\to 0$ and
$v_{\rm diss}t_*/\ell_{p,50}\to\infty$, so $1-x\to 0$ exponentially and
$K_{\rm crit}\to v_{\rm diss}\ell_{p,50}$. Because $\ell_{p,50}$ is evaluated at the initial thickness $L_0$, films just
above $L_{\rm pass,min}$ can thin below $L_{\rm pass,min}$ at
$t_{\rm thin}=(L_0-L_{\rm pass,min})/v_{\rm diss}<t_{\rm diss}$ before reaching
$\ell_{p,50}$. Replacing the fixed target with the moving-thickness target
$\ell_{p,50}(t)=\ell_{p,50}(0)+\frac{\sigma_p}{\sigma_{e,0}-\sigma_p}v_{\rm diss}t$
up to $\min(t_*,t_{\rm thin})$ (`critical_D_moving_target` in `regime_model.py`)
quantifies this approximation directly: for $L_0\ge50$ nm it raises $D_{\rm crit}$
by only $4.6$–$4.9\%$ ($9.52\times10^{-24}\to9.97\times10^{-24}$ m$^2$ s$^{-1}$
at $150$ nm), whereas right above $L_{\rm pass,min}$ it raises $D_{\rm crit}$ by
$1.24\times$ at $20$ nm, $1.72\times$ at $15$ nm and $3.90\times$ at $12$ nm
(approaching the $N_{\rm ox}=241$ 1D MIEC PDE half-current thresholds
$1.28\times10^{-23}$, $1.90\times10^{-23}$ and $4.32\times10^{-23}$ m$^2$ s$^{-1}$
saved in `data/regime_map_5regime.json` within $11$–$16\%$). `review_checks.py` verifies the exact reduced boundary
inversions, moving-target ratios, independent DOP853 time-stepping integration of
$d(\ell_p^2)/dt=2K-2v_{\rm diss}\sqrt{\ell_p^2}$ (matching `critical_D` within
$1.4\times10^{-13}$ relative error and `critical_D_moving_target` within
$1.7\times10^{-8}$ nm across $L_0=12$–$500$ nm) and grid counts across $180\times160$ points.

## Drift comparison

For $u=c/c_{\max}$ and $\nu=N_{d,0}/c_{\max}$, the drift-only balance across
a front with saturated supply is $(u_f+\nu)\lambda=F(u_f)$. With vacancy-dependent
mobility, $F=u(1-u)$ and the fan in §3 gives $u_f=(1-\lambda)/2$.
The inlet trace $u=1/2$ supplies $F=1/4$. Integrating the fan gives
$\lambda(\nu+1/2-\lambda/4)=1/4$, an independent total-storage check.
For constant mobility $F=u$ and $u_f=1$, so $\lambda(1+\nu)=1$.
The script checks both identities and evaluates the smaller quadratic root
as $1/(\sqrt{1+\nu}+\sqrt{\nu})^2$ to avoid cancellation.

At fixed depth, diffusivity and voltage drop, the drift time is proportional to
$1/\lambda$. The ratio of the vacancy-model time to the constant-mobility
time is $(1+\sqrt{\nu/(1+\nu)})^2$. It approaches four as $\nu$ grows.
For a tenfold increase **within** each model, the time ratio instead equals
$\lambda(\nu)/\lambda(10\nu)$. From 100 to 1000 this gives 9.9553
(vacancy-dependent) and 9.9109 (constant). Both ratios tend to ten.

## Front selection and numerical flux check

One can recover the rarefaction and the front condition without guessing a concentration profile. In the irreversible, sharp-front approximation write $w$ for stored ions per site, counting bound and free ions. At each location traps fill first. The free fraction is $u=(w-\nu)_+$, with $0\leq u\leq1$. The dry state has $w=0$ and the reservoir has $w=1+\nu$. Change variables from time to $\tau=\int_0^t K_{\rm drift}/\ell_p\,dt'$, measured in units of length. In these variables

$$
w_\tau+\partial_y G(w)=0,\qquad G(w)=F((w-\nu)_+).
$$

The speed of the jump to the dry state is the secant $G(w_f)/w_f$. For a descending step, the admissible jump must have flux below or on its chord between the two states. With $F=u(1-u)$ and $\nu>0$, maximizing $u(1-u)/(\nu+u)$ gives $u_f=\sqrt{\nu^2+\nu}-\nu$. The line of slope $\lambda=1-2u_f$ from the origin is tangent there. For $w=\nu+u$, its excess above the flux is $(u-u_f)^2$, and for $0\leq w\leq\nu$ the excess is $\lambda w$. The concave part above $u_f$ supplies the fan with speed $1-2u$. Positive $y/\tau$ starts at the $u=1/2$ trace. For constant mobility $u/(\nu+u)$ is increasing, so the secant goes straight to the saturated state with speed $1/(1+\nu)$. In both cases $\ell_p=\lambda\tau$ gives $\ell_p\dot\ell_p=\lambda K_{\rm drift}$ in physical time. At $\nu=0$ one can take the limiting speeds.

[front_checks.py](front_checks.py) evolves this conservation law without prescribing the front speed. On a unit interval at CFL number 0.8, the Godunov flux from the saturated reservoir is $1/4$ for vacancy-dependent mobility and 1 for constant mobility. Interior states stay on the nondecreasing part of the flux curve, so the remaining faces take the left flux. We estimate the front location by the integral of the fraction of filled traps, $\int\min(w/\nu,1)\,dy$. At $\tau=0.8$ the front has not reached the right boundary. The following are maximum absolute relative differences of $\ell_p/\tau$ from the drift formulas over $\nu=0.05,0.1,0.25,0.5,1,2$.

| Cells | Vacancy-dependent mobility | Constant mobility |
|---:|---:|---:|
| 400 | 2.128% | 0.734% |
| 800 | 1.210% | 0.406% |
| 1600 | 0.678% | 0.176% |

The script checks the difference between integrated storage and supplied mass against $10^{-12}$ in these units. Run `python3 front_checks.py --drift-only` for the quick test. [The full output](data/front_checks.json) separates these drift-only tests from refinement of the finite-field MIEC runs. Neither test selects a material mobility law experimentally.

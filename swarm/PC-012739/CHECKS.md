# Checks on the pinhole screen and front coefficients

These checks concern the stated idealized circuit and drift models. Run
`python3 review_checks.py` to regenerate [the numerical values](data/review_checks.json).
The calculations use SI units internally.

## Open circuit

Let $V=V_{\rm oc}$, $U=n_{\rm id}V_T$, $J_0=J_{0,b}$,
$\sigma=\sigma_{e,0}$ and $L=L_0$. Write $a$ for the pore radius, $A=\pi a^2$,
$\rho=\rho_0 e^{-L/d}$, $f=A\rho$, $f_0=A\rho_0$, $b=\pi a/4$ and
$C_0=\kappa_{\rm el} f_0$. Here $b$ is a geometric length, unrelated to ion mobility.
The constant-density control sets $d=\infty$. The area fraction is at most
$7.854\times10^{-6}$ in these tests, below the numerical area cap.
The series estimate for one pore and its access region gives

$$
R_{\rm pin}=\frac{L+b}{\kappa_{\rm el}A},\qquad
S=\frac{(1-f)R_{\rm pin}}{\rho}
 = \frac{(L+b)(e^{L/d}-f_0)}{C_0}.
$$

$S$ has units of $\Omega\,{\rm m}^2$. At zero terminal current, the intact branch still
carries a current density $i$ per intact area to supply the shunt.
Thus $(1-f)i=\rho V/R_{\rm pin}$ and the intact diode voltage $V_d$ includes
the drop across $L/\sigma$ even at open circuit. The equations are

$$
V=i S,\qquad V_d=i(S+L/\sigma),\qquad
i=J_L-J_0[\exp(V_d/U)-1].
$$

The right-hand side of the last equation decreases strictly in $i$. The solution
is positive and $i\le J_L$. Setting $i=0$ in the unshunted diode gives
$V_0=U\log(1+J_L/J_0)=0.58242960$ V. The shunt cutoff is $qV_0$ with $q=0.75$
in the baseline. To check the root independently, set $V=qV_0$ first and solve

$$
J_L-\frac{V}{S}-J_0\left[\exp\left(\frac{V(1+L/(\sigma S))}{U}\right)-1\right]=0
$$

for $L$. The sign of this residual is the sign of $V_{\rm oc}-qV_0$.

The new single-voltage solve in `solve_pinhole_voc` and the fixed-voltage calculation
agree within $10^{-8}$ nm at all 32 crossings. As a check with the original
nested solver, `solve_pinhole_voc_via_jv` brackets every threshold at the
reported root $\pm 0.1$ nm. Over the 180 baseline thicknesses the largest
absolute difference in voltage fraction is $9.43\times10^{-5}$, and all 180
shunt decisions agree. The numerical agreement concerns the equations.
The pinhole density, geometry and cutoff have much larger physical uncertainty.

## Constant-density maximum

Put $g=J_0\exp(V_d/U)/U$. Differentiating the open-circuit equations gives

$$
\frac{dV}{dL}
 = \frac{i\,[S'+g(LS'-S)/\sigma]}{1+g(S+L/\sigma)}.
$$

For constant density, $C=C_0/(1-f_0)$ and $S=(L+b)/C$. Hence the derivative
has the sign of $1-gb/\sigma$. The diode voltage increases strictly with
$T=S+L/\sigma$ since $dV_d/dT=i/(1+gT)>0$. Therefore $g$ increases with $L$,
and a positive stationary thickness is the unique maximum.
Solving $g=\sigma/b$ gives

$$
V_d^*=U\ln\frac{\sigma U}{bJ_0},\quad
i^*=J_L+J_0-\frac{\sigma U}{b},\quad
L^*=\frac{V_d^*/i^*-b/C}{1/C+1/\sigma}.
$$

At $\rho_0=10^9$ m$^{-2}$, $a=50$ nm, $\kappa_{\rm el}=21$ S/m,
$\sigma=3\times10^{-4}$ S/m, $J_L=350$ A/m$^2$, $J_0=5\times10^{-8}$ A/m$^2$
and $U=k_B(298.15\,{\rm K})/e$, this gives $L^*=367.596$ nm and
$V^*=i^*(L^*+b)/C=0.379209$ V. The maximum fraction **0.651081** is below
0.75. The integer grid from 2 through 2000 nm independently peaks at 368 nm.
Thus none of these thicknesses passes the pinhole screen with constant density.
The regime classifier gives initial ohmic limitation priority where both tests fail.

## Decaying densities and the 50 nm limit

For $0<d\le60$ nm, $V$ is increasing for this parameter set. To see this,
$S'>0$ and $LS'\ge S$ already imply $V'>0$. In the remaining case $LS'<S$,
the expression for $S$ gives $L(L+b)<bd$, so $L<32.727$ nm and $L/d<1$.
Then

$$
V_d\le J_L(S+L/\sigma)
 < J_L\left[\frac{(33\,{\rm nm}+b)\exp(1)}{C_0}
                 +\frac{33\,{\rm nm}}{\sigma}\right]
 \simeq 0.45538\,{\rm V}<V_d^*=0.56757\,{\rm V}.
$$

Consequently $g<\sigma/b$. Since $S/S'\le L+b$, the numerator in $V'$ is
at least $iS'(1-gb/\sigma)>0$. The bracketed crossings of the decaying
cases are therefore unambiguous.

There is also a short separate check for $d=60$ nm. Since $S$ increases,
every film with $0\le L\le50$ nm satisfies

$$
V=iS\le J_L S(50\,{\rm nm})=0.435888\,{\rm V}
 <0.75 V_0=0.436822\,{\rm V}.
$$

The solved ratio at 50 nm is 0.732386. The initial shunt test therefore
removes the entire interval in which uniform dissolution could be the first
classified loss by 1000 h at 0.05 nm/h. The chemical thinning process still
occurs in the model.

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

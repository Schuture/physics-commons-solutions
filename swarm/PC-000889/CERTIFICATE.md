# Checking the fixed-coupling stability window

This check concerns the **stationary four-mode Yukawa model** in §3, at one interaction and two close values of the damping. The interval is $10^{-15}\leq\tau\leq0.1$ s, $\pi/(80\,\mu{\rm m})\leq k\leq2.9\times10^6\,{\rm m}^{-1}$. It addresses growth in this model. The sound and drag results are numerical diagnostics on specified grids.

Run `python3 stability_window.py` with normal Python settings so that assertions are checked. It recomputes the crossings two ways and writes `stability_window.json`. The rational inputs, root brackets and sample decisions are in each `certificate` object. Read `increasing_u_events` in reverse order for increasing thermal time. Each `u_rational` specifies an exact test slice. Each `x_rational` is a negative witness on a growing slice. All model parameters appear at the top of the JSON. The two cases use the unrounded KS coefficient of the code and the literal $2.55\times10^{-4}$ in the question. Decimal representations of the normalized coefficients and band edges are treated as rationals for the polynomial part. This precision controls algebraic checks for those inputs and carries no implication of experimental precision.

## Polynomial test

Take $s=-i\omega$, $z=s/\kappa$, $x=\epsilon_k/\kappa$, $u=1/(\kappa\tau)$,
$d=2D_{\rm th}/(\hbar/m_{\rm ph})$, $g=u+dx$,
$r=\gamma_R/\kappa$, $c=\Gamma_c/\kappa$,
$m=\mu_T/\kappa$ and $\eta=\eta_{\rm KS}$. Here $m$ denotes a dimensionless frequency ratio. The sample sets $\mu_K=\mu_R=b_R=D_M=0$. In particular the heat source in frequency units is $\mu_T/\tau$ as $\tau$ varies at fixed static interaction. Multiplying out the dye and heat equations in the photon determinant gives

$$
P(z)=[(1+\eta^2)z^2+2\eta xz+x^2]\,(z+r)(z+g)
       + c z(z+g) + 2\,m\,u(x+\eta z)(z+r).
$$

The polynomial is the full four-field characteristic determinant up to a positive factor. With coefficients $a_j$ of $z^j$ all positive on the band, strict damping at fixed $x,u$ is equivalent to

$$
H=a_3a_2a_1-a_4a_1^2-a_3^2a_0>0.
$$

Indeed, this is the third Hurwitz minor. Its positivity implies that of the second minor $a_3a_2-a_4a_1$. The fourth minor equals $a_0H$. Equality $H=0$ gives roots $z=\pm i\sqrt{a_1/a_3}$ with the remaining quadratic strictly damped. Since $a_0>0$, a zero root is excluded. Thus $H<0$ gives growth. No adiabatic elimination or small-$\eta$ expansion enters the test.

## Accounting for the continuum of momenta

$H$ has degrees $(6,3)$ in $(x,u)$. Division by a positive common factor does not change the sign. The minimum over the compact $x$ interval is continuous in $u$. A zero minimum must occur at a band edge or where both $H=0$ and $\partial_x H=0$. Consequently every transition is among the real roots of the two endpoint polynomials and the resultant $\mathrm{Res}_x(H,\partial_xH)$. The code isolates roots of these degree $3,3,24$ polynomials using rational intervals. It filters by the target $u$ interval and checks disjointness.

* Between successive candidates it suffices to test one $u$. A positive value at the left $x$ endpoint with no real root on the band gives strict damping. A negative value at a specified $x$ witnesses growth. The script evaluates these signs with rationals.
* Across an isolated candidate with opposite classifications on either side, continuity gives a transition and the isolating interval contains only one candidate. The reported $\tau$ comes from its midpoint in $u$.
* Candidates with equal classifications on both sides require an extra test. For the two on the damped side, every coefficient of $H(x_{\min}+y,u)$ as a polynomial in $y$ is positive throughout the small isolating interval. For the one inside the growth window $H((x_{\min}+x_{\max})/2,u)$ is negative throughout. To bound each signed polynomial from below, positive monomials are evaluated at the lower bound of $u$ and negative ones at the upper bound. This also excludes an isolated marginal point in those brackets.

| Candidate in increasing $\tau$ | $\eta=2.55\times10^{-4}$ | Unrounded $\eta$ | Outcome |
|---|---:|---:|---|
| Interior multiple root | 13.0303 fs | 13.0102 fs | Growth starts |
| Lower band edge | 39.1535 fs | 39.0957 fs | Other momenta already grow |
| Lower band edge | 0.454380 µs | 0.454822 µs | Growth ends |
| Resultant root | 0.545525 µs | 0.545806 µs | Strictly damped in band |
| Resultant root | 0.572256 µs | 0.572261 µs | Strictly damped in band |

For every isolating interval $[a,b]$ in the archived data, $2(b-a)/(b+a)<2\times10^{-13}$. For the exact rational inputs, evaluating $\tau$ at the midpoint in $u$ therefore introduces less than $10^{-13}$ relative error before conversion to a floating point number. The table rounds these estimates for display.

A separate numerical check searches all four eigenvalues over a logarithmic grid including both endpoints and refines local maxima in $k$. It brackets the two sign changes in log time. The script compares these estimates with the independently isolated endpoints. The posted grid and the original nonzero instability tolerance are evaluated separately.

## Standalone check

Run `python3 verify_certificate.py` next to the archived `stability_window.json`. This check uses only the Python standard library. It independently reconstructs the polynomial from the following dimensionless matrix acting on the relative density, twice the phase, the reservoir fluctuation in units of $n_0$ and the thermal frequency shift in units of $\kappa$.

$$
P(z)=-\det\begin{pmatrix}
x+\eta z & z & 0 & 2\\
z & -(x+\eta z) & -c & 0\\
1 & 0 & z+r & 0\\
-m\,u & 0 & 0 & z+g
\end{pmatrix}.
$$

The sign makes the leading coefficient positive. Rational interpolation needs five evaluations for this quartic. From the displayed determinant, $a_3,a_2,a_1,a_0$ have degrees at most $1,2,3,3$ in $x$ and at most one in $u$. Thus seven $x$ values and four $u$ values suffice for $H$. Its Sylvester determinant with $\partial_xH$ has 11 rows with entries at most cubic in $u$. Interpolating that determinant at 34 integer values covers degree at most 33 and recovers degree 24. The checker clears denominators using positive factors.

For a polynomial $f$ of degree at most $n$ on an interval $(a,b)$ the checker counts sign variations in the coefficients of

$$
(1+t)^n f\!\left(\frac{a+bt}{1+t}\right).
$$

Positive $t$ traverses the interval. By Descartes' rule, zero or one sign variation gives the exact number of roots there. For more variations the checker bisects and repeats. It checks shared endpoints for zeros separately. It verifies one root of the indicated polynomial and none of the other two in each candidate bracket, and no roots of any of them in the gaps. It also checks the slice and bracket signs described above and converts the isolated transitions back to seconds. These checks operate on the published rational inputs. `verify_results.py` separately compares the physical eigenvalues and the crossing estimates.

When `phase_diagram_results.json` is present, `verify_certificate.py` also checks the eight additional rational Hurwitz certificates archived under `refined_sound_limits[...]["hurwitz_certificates"]` (for both rounded and unrounded $\eta_{\rm KS}$): the refined `[k, 1.03k]` corner ($\tilde g_T n_0 = 1.178915\times 10^{-3}\,\mu{\rm m}^{-2}$, onset $16.2476$ / $16.2225$ fs), the exact-slope corner ($1.143760\times 10^{-3}\,\mu{\rm m}^{-2}$, onset $16.7470$ / $16.7211$ fs), the marginal benchmark $1.20\times 10^{-3}\,\mu{\rm m}^{-2}$ (onset $15.9621$ / $15.9374$ fs), and the factor-of-two band $[\pi/L,2\pi/L]$ ($4.762396\times 10^{-3}\,\mu{\rm m}^{-2}$, onset $4.0220$ / $4.0158$ fs). On growth brackets where the midpoint $(x_{\min}+x_{\max})/2$ lies outside the unstable $x$-subinterval, `certify()` records an explicit rational witness $x\in[x_{\min},x_{\max}]$ (`x_witness_rational`) whose strict negativity over the isolating $u$-bracket is checked identically by `verify_certificate.py`. Finally, `verify_certificate.py` certifies a gap-free continuum bound over all $\tau\ge\tau_{\rm corner}$ and all $m>0$ in exact rational arithmetic: (i) $H(x,u;0)>0$ identically for all $x,u>0$; (ii) the quadratic $m^2$ coefficient $4u^2(x+\eta r)[(1+\eta^2)\eta(u+dx)-(1-\eta^2)x]$ of $H(x,u;m)$ is strictly negative at $x_{\max}$ for all $\tau\ge\tau_{\rm corner}$ (excluding re-entrant stability as $m\to\infty$); (iii) on the unstable window of `corner_exact` ($\tau\in(\tau_{\rm corner},0.3535\,\mu{\rm s})$, or $0.3539\,\mu{\rm s}$ unrounded), a single shifted bivariate lower bound proves $H(x,u;m_{\rm corner})>0$ on $[x_{\min},5]\times[u_{\rm conc}(x_{\min}),u_{\rm high}]$, so every negative witness satisfies $A(x,u)<0$ and all $m\ge m_{\rm corner}$ are unstable throughout that interval; (iv) on the overlapping long-time continuum $\tau\in[10\,{\rm ns},\infty)$ (35× overlap), exact Descartes isolation certifies $H(x_{\min},u;w=4\times10^{-3})<0$ and $A(x_{\min},u)<0$, forcing $w=\mu_T/(\kappa^2\tau)<4\times10^{-3}$ for every stable point, which via the exact modulus inequality $|(1+\eta^2)z^2+2\eta xz+x^2|=|cz/(z+r)+2w(x+\eta z)/(z+g)|$ proves $\mathrm{Re}\,\omega/\epsilon_k<1.004$ ($\ll 1.25$, a 74× margin at $1.25$) for every mode on the continuous band $[x_{\min},x_{\max}]$ and every $\tilde g_T n_0>0$; (v) on the contiguous intermediate continuum $\tau\in[100\,{\rm fs},10\,{\rm ns}]$, five witness momenta ($x=x_{\min},10,40,120$ for $m<0.60$ on $[130\,{\rm fs},10\,{\rm ns}]$ and $x=150$ for $m<0.78$ on $[100\,{\rm fs},130\,{\rm fs}]$ with $x\ge25$ and $\rho\ge5$ excluded for all $m\le m_{\rm corner}$) prove $\mathrm{Re}\,\omega/\epsilon_k<1.25$ for every stable $Q>0.5$ mode on $[100\,{\rm fs},\infty)$ and every $\tilde g_T n_0>0$; (vi) on the remaining strip $\tau\in(0,100\,{\rm fs}]$, certifying $P(-0.99u)<0$ places a real thermal root below $-0.99u$, whence Vieta's trace bound gives $|\sigma|<0.01u$ for all complex roots and splitting $x\in[x_{\min},4]$ and $[4,25]$ proves $\Omega(1.03k)^2/\Omega(k)^2>1.076696>1.03^{2.5}$ (`[k, 1.03k]` slope $>1.25$) for all $m\in[0,m_{\rm corner}]$ (excluding the entire L-shaped complement $\{\tau>\tau_{\rm exact\_corner}\text{ or }m\le m_{\rm corner}\}$); similarly, two witnesses ($x=300,900$) certify $m<4.60$ on $[16.80\,{\rm fs},100\,{\rm fs}]$ and implicit differentiation of $P(z)=0$ proves $d\ln\Omega/d\ln k>1.25$ for all $m\le4.60$ and all $\tau\in(0,100\,{\rm fs}]$ (excluding $\{\tau\ge16.80\,{\rm fs}\text{ or }\tilde g_T n_0\le1.1419\times10^{-3}\,\mu{\rm m}^{-2}\}$); and (vii) Descartes isolation on $[x_{\min},x_{\max}]$ brackets the exact $u\to0^+$ limit $w_\infty=3.913761\times10^{-3}$ ($3.909952\times10^{-3}$ unrounded).

## What this does not test

Neither this certificate nor the illustrative diagrams establish any absence of superfluidity in nature. A finite grid can miss an acoustic interval, a static scattering ratio can refer to an unstable flow, and estimates of core and orbit scales cannot settle metastability. The long-time stability here depends on the lower momentum limit, reservoir rates, and assumed coupling. It is distinct from the bulk criterion of §3.2.

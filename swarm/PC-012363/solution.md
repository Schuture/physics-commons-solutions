# PC-012363 · Critical wall tension and classical point defects in the symmetric dual-gated electron gas

## Result

**Partial result.** For a periodic partition into two phases of fixed density contrast $\Delta n\ne0$, with sharp walls of positive tension $\sigma$, a uniform neutralizing background and $v(q)=2\pi\tanh(qd)/q$ in Hartree atomic units, the threshold for comparison with macroscopic phase separation (MPS) is
$$\sigma_c^{\rm sharp}=\frac{7\zeta(3)}{\pi^2}d^2(\Delta n)^2
\simeq 0.852557\, d^2(\Delta n)^2.$$
At and above this tension MPS has strictly lower energy per area than any nontrivial periodic partition of finite perimeter in this model. Below it, at each area fraction $0<x<1$, finite-period alternating stripes can lower the energy relative to MPS. Separately, a size extrapolation for relaxed **classical** point defects in the triangular lattice puts the sign change of $E_{\rm vac}-E_{\rm int}$ near **$d/a\simeq 0.227$**, where $a$ is the bulk lattice spacing. The vacancy costs less immediately below this crossing, and the interstitial immediately above.

## Summary and scope

1. Section 2 derives the wall criterion and the logarithmic growth of the optimal stripe period. It also compares stripe and disk trial patterns, and treats wall profiles and charge relaxation in specified models. The symmetric quadratic relaxation result assumes a common nonnegative bare susceptibility.
2. Section 3 uses approximate crystal and liquid energies to estimate the inputs on the higher-density and low-density reentrant edges. The microscopic crystal–liquid wall tension is unknown here. The calculations of [Valenti et al.](https://arxiv.org/html/2501.16430v1) compare crystalline and liquid states and leave the partially melted candidates untested.
3. Section 4 discusses elastic parameters and extrapolates the classical defect crossing near $d/a=0.227$ from two finite-cell conventions. The extrapolation compares two isolated defect costs in a classical crystal. It gives neither a criterion for their proliferation nor an asymptotic law for their energy ratio.
4. **The equilibrium question remains open on both edges.** The wall calculation compares patterns at fixed phase densities and fraction. It does not select the ground state of the spin-½ electron gas. The order of an intervening phase, if present, is undetermined (Section 5).

---

## 1. Model and conventions

Use Hartree atomic units and write $n=1/(\pi r_s^2)$. The triangular lattice spacing at that density is $a=\sqrt{2/(\sqrt{3}\,n)}$. For symmetric ideal gates at $z=\pm d$ and $0<d<\infty$, the Hamiltonian and interaction are
$$
H=-\tfrac12\sum_i\nabla_i^2+\sum_{i<j}V_{\rm sc}(|\mathbf r_i-\mathbf r_j|)+H_{\rm bg},
\qquad v_{\rm sc}(q)=\frac{2\pi}{q}\tanh(qd).
$$
Here $H_{\rm bg}$ includes the uniform neutralizing background. The microscopic wave function is fermionic with spin $1/2$. Section 2 treats a separate sharp-wall model. Section 4.2 omits kinetic energy and exchange.

Set $c_j=(j+1/2)\pi$ for $j=0,1,\ldots$. The logarithmic derivative of the product for $\cosh u$ gives $\tanh u/u=2\sum_j (u^2+c_j^2)^{-1}$. The two-dimensional inverse transform of $2\pi/(q^2+m^2)$ is $K_0(mr)$. Thus
$$
V_{\rm sc}(r)=\frac{2}{d}\sum_{j\ge0}K_0(c_jr/d)>0\quad(r>0),
\qquad \int_{\mathbb R^2}V_{\rm sc}(|\mathbf h|)\,d^2h=2\pi d.
$$
The sum has the Coulomb singularity at the origin and decays as $2e^{-\pi r/(2d)}/\sqrt{dr}$ at large $r/d$. Both its mass and its first spatial moment are finite.

## 2. Periodic sharp-wall comparison

### 2.1 Reference energy and translation identity

Fix densities $n_1,n_2$ with $\Delta n=n_2-n_1\ne0$. Let $u=\mathbf{1}_\Omega$ be periodic on a two-dimensional lattice $\Lambda$, with torus $\mathbb T^2_\Lambda$ of area $A$, cell average $x\in(0,1)$ and perimeter $P$ on the cell torus. Assume $P<\infty$. Relative to the uniform background $\bar n=n_1+x\Delta n$, the density is $\delta n=\Delta n(u-x)$. Local bulk contributions cancel in comparisons at fixed densities and fractions. Add the wall cost $\sigma P/A$ with $\sigma>0$.

Macroscopic phase separation (MPS) has electrostatic energy per area
$$e_{\rm MPS}=\tfrac12 v_{\rm sc}(0)\langle\delta n^2\rangle=\pi d(\Delta n)^2 x(1-x).$$
Indeed, for domains scaled to infinite size the fraction of points changing phase under any fixed translation tends to zero. The integrable kernel then gives the stated limit, and the wall cost tends to zero.

Let $T(\mathbf h)=\int_{\rm cell}|u(\mathbf r+\mathbf h)-u(\mathbf r)|\,d^2r$. In the electrostatic energy $\tfrac12\int V_{\rm sc}(|\mathbf h|)\langle\delta n(\mathbf r)\delta n(\mathbf r+\mathbf h)\rangle\,d^2h$, expand the product using the squared difference. For indicators the squared difference equals its absolute value. The total excess per area is therefore
$$
\Delta e=\frac{\sigma P}{A}-\frac{(\Delta n)^2}{4A}
\int_{\mathbb R^2} V_{\rm sc}(|\mathbf h|)\,T(\mathbf h)\,d^2h. \tag{1}
$$
Using the whole plane in (1) includes all periodic images.

### 2.2 Threshold and stripe period

For every translation,
$$
T(\mathbf h)\le\int_{\partial^*\Omega\cap\mathbb T^2_\Lambda}|\mathbf h\cdot\boldsymbol\nu|\,d\mathcal H^1,
$$
where $\partial^*\Omega$ and $\boldsymbol\nu$ are the reduced boundary and its measure-theoretic normal. To see this, smooth $u$ by a nonnegative periodic mollifier of mass one. Integrating the directional derivative along each translated segment bounds the left side for the smoothed function by the $L^1$ norm of that derivative. Convolution bounds this norm by the total variation of the measure $\mathbf h\cdot Du$, which is the right side above. Now pass to the limit in $L^1$ on the left.

Angular integration gives $\int_0^{2\pi}|\cos\theta|\,d\theta=4$. With $\int_0^\infty r^2K_0(mr)\,dr=\pi/(2m^3)$, (1) implies
$$
\Delta e\ge(\sigma-\sigma_c^{\rm sharp})P/A,
\qquad \sigma_c^{\rm sharp}=(\Delta n)^2\int_0^\infty r^2V_{\rm sc}(r)\,dr
=d^2(\Delta n)^2\underbrace{\pi\sum_{j\ge0}c_j^{-3}}_{I_0=7\zeta(3)/\pi^2}. \tag{2}
$$
The bound is strict for a nontrivial partition. Equality would require saturation of the translation inequality almost everywhere since $V_{\rm sc}>0$. Both sides are continuous in $\mathbf h$ by translation continuity in $L^1$ and finiteness of $P$. At each of two independent lattice periods, $T=0$. Saturation would force the unit normal to be orthogonal to both periods almost everywhere on a boundary of positive length. Thus MPS wins strictly even at $\sigma=\sigma_c^{\rm sharp}$. There is no uniform positive gap over all periods, since the energy of increasingly wide stripes approaches the MPS reference.

To establish the converse, let $\ell=L_p/d$ for a stripe period $L_p$, $\tilde\sigma=\sigma/[d^2(\Delta n)^2]$ and $\epsilon=I_0-\tilde\sigma$. For each fixed $x\in(0,1)$ and $\epsilon>0$, some finite $\ell$ gives a negative excess. As $\epsilon\downarrow0$, the optimizing period within the stripe family obeys
$$
b\ell_* = \log(A_x/\epsilon)+\log\log(A_x/\epsilon)+o(1),
\quad b=\tfrac{\pi}{2}\min(x,1-x),\quad
A_x=\tfrac{8}{\pi^2}(1+\mathbf{1}_{x=1/2}). \tag{3}
$$

In detail, a centered stripe has density coefficients $\Delta n\sin(\pi m x)/(\pi m)$ for $m\ne0$. Define $\mathcal E=\Delta e/[d(\Delta n)^2]$. For $\beta=2\pi/\ell$ the electrostatic part before subtracting MPS is
$$
\frac{e_{\rm el}^{\rm stripe}}{d(\Delta n)^2}
=2\pi\sum_{m\ge1}\frac{\tanh(\beta m)}{\beta m}
\frac{\sin^2(\pi m x)}{\pi^2m^2}. \tag{4}
$$
Replacing $\tanh(\beta m)/(\beta m)$ by one gives the MPS term by Parseval. For the difference use
$$
f(u)=\frac{u-\tanh u}{u^3}
=2\sum_{j\ge0}\frac{1}{c_j^2(u^2+c_j^2)},\qquad
\widehat f(y)=\int_{\mathbb R} e^{iuy} f(u)\,du
=2\pi\sum_{j\ge0}\frac{e^{-c_j|y|}}{c_j^3}.
$$
Apply Poisson summation to $f(\beta m)[1-\cos(2\pi mx)]$. Summing the images geometrically and adding the two walls per period gives
$$
\mathcal E_{\rm stripe}=\frac{2}{\ell}[-\epsilon+H(\ell,x)],\qquad
H=\pi\sum_{j\ge0}\frac{e^{-c_jx\ell}+e^{-c_j(1-x)\ell}-2e^{-c_j\ell}}
{c_j^3(1-e^{-c_j\ell})}. \tag{5}
$$
Here $H>0$ and $H\to0$ for $\ell\to\infty$. This gives the required stripe competitor below threshold. Its minimum occurs at finite period because the wall cost diverges at small period and the excess tends to zero at large period. As $\epsilon\downarrow0$ the minimizer must escape every bounded interval by positivity of $H$ and the small-period wall cost. The leading exponential in $H$ is $A_x e^{-b\ell}$, with exponentially smaller terms also after differentiation at fixed $x$. The stationarity equation $\epsilon=H-\ell\partial_\ell H$ thus gives $\epsilon=A_x(1+b\ell_*)e^{-b\ell_*}[1+o(1)]$, yielding (3).

This comparison prescribes both densities. For a comparison with uniform phases at a given $\bar n$, one would first need consistent bulk energy densities $f_i(n)$ for neutral uniform phases. The MPS energy then uses a common tangent to $f_i(n)+\pi d n^2$ with $\pi d\bar n^2$ subtracted. Equations (1)–(5) alone cannot locate such coexistence or determine the optimal geometry.

### 2.3 Circular disks and numerical comparisons

For disjoint disks of radius $R$ on a Bravais lattice of spacing $a_b$ and cell area $A_b=\pi R^2/x$, take $x\le1/2$ to be the minority fraction. Interchanging the two labels leaves the energy invariant. The nonzero density coefficients are $2x\Delta n J_1(GR)/(GR)$, so
$$
\frac{e_{\rm el}^{\rm disk}}{d(\Delta n)^2}
=4\pi x^2 \sum_{\mathbf G\ne0}\frac{\tanh(Gd)}{Gd}
\left[\frac{J_1(GR)}{GR}\right]^2. \tag{6}
$$
Add $2x\tilde\sigma d/R$ and subtract $\pi x(1-x)$ to obtain $\mathcal E$.

For an isolated disk, its symmetric difference with a translate by distance $h$ has area $4R^2(\arcsin s+s\sqrt{1-s^2})$ for $s=h/(2R)<1$ and $2\pi R^2$ otherwise. At small $s$ this is $4Rh[1-h^2/(24R^2)+O((h/R)^4)]$. Insert it in (1) and divide the electrostatic gain by the perimeter and by $d^2(\Delta n)^2$. The resulting dimensionless gain is
$$
I_{\rm disk}(R/d)=I_0-I_2(d/R)^2+O((d/R)^4),
\quad I_2=\frac{1}{24d^4}\int_0^\infty h^4 V_{\rm sc}(h)\,dh
=\frac{93\zeta(5)}{8\pi^4}. \tag{7}
$$
Here $\int_0^\infty h^4 K_0(mh)\,dh=9\pi/(2m^5)$ and the part with $h>R$ is exponentially small as $R/d\to\infty$. Thus curvature decreases the gain for a large isolated circle.

**Table 1. Checks of moments, disk curvature and stripe energies** from [the wall calculations](data/microemulsion_exact.json). For the stripe rows the columns compare (4) at $5\times10^5$ modes with an averaged tail and (5) with the wall cost removed and MPS restored. Energies are in units of $d(\Delta n)^2$.

| Quantity | Numerical integral or Fourier sum | Formula or limiting value |
|---|---:|---:|
| $I_0$ by radial integration | 0.852556797635 | 0.852556797635 |
| $I_2$ by radial integration | 0.123749077479 | 0.123749077479 |
| $(I_0-I_{\rm disk})(R/d)^2$, $R/d=5$ | 0.125787 | 0.123749 |
| Same, $R/d=20$ | 0.123867 | 0.123749 |
| Same, $R/d=50$ | 0.123768 | 0.123749 |
| Stripe, $(\ell,x)=(2,1/2)$ | 0.2123837640120 | 0.2123837640113 |
| Stripe, $(4,1/4)$ | 0.2494454818528 | 0.2494454818522 |
| Stripe, $(10,1/2)$ | 0.6150126212950 | 0.6150126212944 |

The radial quadrature uses `radial_kernel.py`. For $r/d\le0.2$ it expands the image representation $1/r+\sum_{k\ge1}2(-1)^k/\sqrt{r^2+4k^2d^2}$ through degree nine in $(r/2d)^2$ to avoid slow convergence of the Bessel sum. At $x=1/2$, minimizing the stripe energy for $\epsilon=10^{-2},10^{-3},10^{-4}$ gives $\ell_*=9.1543,12.4361,15.6350$. Keeping only $A_x e^{-b\ell}$ in $H$ gives $9.1564,12.4363,15.6350$. In the rigid unscreened limit at $x=1/2$, $\sigma=\Delta n=1$, minimizing $2/L_p+L_p\,7\zeta(3)/(8\pi^2)$ gives $L_p=4.33210$, compared with $4.33213$ at $d=5$.

**Table 2. Numerical crossings of optimized stripe and triangular disk trials.** The columns labeled $K$ give $\tilde\sigma$ at equal trial energies, with reciprocal cutoff $Ga_b\le 2\pi K$. The last three columns use $K=240$. The two cutoffs indicate numerical sensitivity.

| $x$ | $K=120$ | $K=240$ | $L_p/d$ | $a_b/d$ | $R/d$ |
|---:|---:|---:|---:|---:|---:|
| 0.02 | 0.726583 | 0.726615 | 105.898 | 25.403 | 1.886 |
| 0.05 | 0.726596 | 0.726608 | 42.358 | 16.066 | 1.886 |
| 0.08 | 0.726615 | 0.726604 | 26.474 | 12.701 | 1.886 |
| 0.10 | 0.726584 | 0.726587 | 21.178 | 11.361 | 1.886 |
| 0.12 | 0.726512 | 0.726506 | 17.644 | 10.371 | 1.886 |
| 0.15 | 0.726013 | 0.726013 | 14.093 | 9.277 | 1.886 |
| 0.18 | 0.724355 | 0.724351 | 11.685 | 8.461 | 1.885 |
| 0.20 | 0.721900 | 0.721898 | 10.438 | 8.007 | 1.880 |
| 0.22 | 0.717534 | 0.717536 | 9.367 | 7.592 | 1.870 |
| 0.25 | 0.704480 | 0.704481 | 7.946 | 6.979 | 1.832 |
| 0.28 | 0.674478 | 0.674475 | 6.582 | 6.260 | 1.739 |
| 0.30 | 0.631206 | 0.631208 | 5.593 | 5.608 | 1.613 |
| 0.32 | 0.534935 | 0.534935 | 4.383 | 4.627 | 1.374 |

We minimize (5) and the disk trial energy over their respective length scales using a logarithmic grid followed by bounded scalar minimization. For disks we use (6), replacing its high-$G$ tail by an integral with reciprocal point density $A_b/(2\pi)^2$ and average $J_1(z)^2\simeq 1/(\pi z)$. For example, at $x=0.2,\ a_b/d=2$, the direct electrostatic sum without a tail changes from $0.109787$ at $K=40$ to $0.109811$ at $K=120$. A Parseval subtraction with an averaged tail at $K=120$ gives $0.109818$. The cutoff check in Table 2 repeats the optimizations and root search. Its displayed digits serve to compare cutoffs.

For the listed fractions the disk trial is lower at $\tilde\sigma=0.005$, and the stripe trial is lower at $0.84$. At the other sampled fractions $0.35,0.40,0.45,0.50$ these endpoints do not bracket a crossing. We draw no conclusion about additional crossings or other shapes. In the dilute limit we can compare a single slab of width $wd$ and a single disk of radius $\rho d$ by minimizing the excess per minority area,
$$
\frac{2}{w}\left[\tilde\sigma-I_0+\pi\sum_{j\ge0}e^{-c_j w}/c_j^3\right]
\quad\text{and}\quad
\frac{2}{\rho}\left[\tilde\sigma-I_{\rm disk}(\rho)\right].
$$
Using the disk overlap integral directly gives the numerical crossing $\tilde\sigma\simeq0.726606$, $w\simeq2.118$, $\rho\simeq1.886$ (`isolated_sigma_sb_x0` in [the refinement data](data/refine_boundary_and_defects.json)). These tests compare specified families only.

### 2.4 Wall profiles and charge relaxation

For a radial positive kernel with finite mass and first moment, the line gain in (2) can also be computed from
$$
\int_0^\infty r^2 V(r)\,dr=\frac{1}{2\pi}\int_0^\infty\frac{v(0)-v(q)}{q^2}\,dq.
$$
Indeed $\int_0^\infty(1-\cos qX)\,dq/q^2=\pi |X|/2$, and angular integration gives the formula. For a smooth planar wall, subtract the local capacitor energy **of that profile**. Relative to this convention the nonlocal gain in units of $d^2(\Delta n)^2$ becomes $\int_0^\infty f(u)|\hat\phi_w(u/d)|^2\,du$, since the Fourier amplitude of the step is multiplied by the transform of the normalized wall derivative $\phi_w$. The profiles $[1+\tanh(X/w)]/2$ and $[1+\operatorname{erf}(X/w)]/2$ have factors $(\pi qw/2)/\sinh(\pi qw/2)$ and $e^{-q^2w^2/4}$. For $w/d=0.1,0.5,1$ the respective gains divided by $I_0$ are $(0.848,0.518,0.337)$ and $(0.875,0.572,0.386)$. A microscopic wall tension would also include local terms.

**Common susceptibility.** Take a prescribed step of contrast $\Delta n_0$ and allow a mean-zero density change $\eta$ with local cost $\langle\eta^2\rangle/(2\chi)$ in both phases, $\chi>0$. Set $q_{\rm TF}=2\pi\chi$ and $\lambda=q_{\rm TF}d$. Minimizing the sum of this cost and the electrostatic energy mode by mode gives $v_{\rm eff}=v_{\rm sc}/(1+\chi v_{\rm sc})$. The limit $\chi=0$ enforces rigidity. For MPS the relaxed jump is $\Delta n_0/(1+\lambda)$.

The effective kernel is positive in real space. In the slab with Dirichlet gates the bare transverse resolvent at $z=z'=0$ is $v_{\rm sc}(q)/(4\pi)$. Adding $2q_{\rm TF}\delta(z)$ to $-\partial_z^2$ gives the resolvent equation $v_{\rm eff}=v_{\rm sc}-\chi v_{\rm sc}v_{\rm eff}$ at the layer. With normalized transverse eigenfunctions $\psi_j$ and positive eigenvalues $m_j^2$, the inverse transform is $2\sum_j |\psi_j(0)|^2 K_0(m_jr)$. The lowest even mode has nonzero weight. The moment is finite by the Fourier integral above since $v_{\rm eff}(0)-v_{\rm eff}(q)=O(q^2)$ at zero.

The strict bound therefore extends to the minimized functional. Long stripes approach its line gain because for each fixed translation their symmetric difference per unit perimeter tends to the absolute normal displacement, with the translation inequality providing an integrable bound. The resulting threshold in this quadratic model is
$$
\sigma_c^{\rm RPA}=\frac{d^2(\Delta n_0)^2}{1+\lambda}
\int_0^\infty\frac{u-\tanh u}{u^2(u+\lambda\tanh u)}\,du. \tag{8}
$$
For $\chi>0$ write $\Delta\mu=\Delta n_0/\chi$ and $F(u)=(u-\tanh u)/(u^2\tanh u)$. Then as $\lambda\to\infty$,
$$
\frac{4\pi^2\sigma_c^{\rm RPA}}{(\Delta\mu)^2}
=\log\lambda+c_{\rm RPA}+o(1),\qquad
c_{\rm RPA}=\int_0^\infty\left[F(u)-\frac{\mathbf{1}_{u\ge1}}{u}\right]du
\simeq-0.56751422. \tag{9}
$$
Indeed the normalized integral is $\lambda/(1+\lambda)$ times the integral of $F(u)/(1+u\coth u/\lambda)$. The subtracted part of $F$ leaves an integrable remainder. In the $1/u$ term on $[1,\infty)$ replacing $\coth u$ by 1 costs at most $\lambda^{-1}\int_1^\infty(\coth u-1)\,du$, leaving $\log(1+\lambda)$. The offsets after subtracting $\log\lambda$ at $\lambda=10^2,10^4,10^6$ are $-0.557484,-0.567414,-0.567513$ (`check_defect_crossover.py`).

**Unequal susceptibilities.** As a finite-period check, `stripe_asymmetric_compressibility` eliminates the constant mode to enforce mean-zero relaxation and solves the resulting linear system in a cosine basis. At $x=1/2$, $L_p/d=20$, with $(\lambda_1,\lambda_2)=(0,1)$ or $(0,5)$, the minimized energy gain relative to MPS per wall length in units of $d^2(\Delta n_0)^2$ is $0.95113$ or $1.08324$ at 400 modes and $0.95109$ or $1.08311$ at 800 modes. The rigid phase fixes the bulk contrast while charge can rearrange near the walls in the other phase. These values describe the chosen stripes. Neither the equal-susceptibility threshold nor this example applies directly to the negative bare curvatures sampled in Section 3.

## 3. Approximate inputs on both melting edges

The threshold in (2) scales as the **square** of the density difference. Here we estimate the sensitivity of that scale to approximate bulk inputs. We use the approaches of [Valenti et al., Appendices A and B](https://arxiv.org/html/2501.16430v1), as implemented in `phase_boundary_defects.py`.

**Crystal.** The triangular Wigner crystal (WC) calculation uses a classical pair sum with the neutral background, evaluated directly for $d/r_s\le0.75$ and by Ewald summation otherwise. The harmonic approximation adds half the sum of the phonon frequencies per particle. The Lindemann ratio $\gamma$ is the root mean square displacement in units of $a$. Write $\Upsilon(d/a)=\gamma^2\sqrt{r_s}$. Matching the Coulomb limit at $r_s=30.1$ gives the heuristic boundary
$$
r_s^*=30.1[\Upsilon(d/a)/\Upsilon(\infty)]^2.
$$
The reciprocal grid has $(2N_{\rm BZ})^2$ points with the translational mode omitted. At $N_{\rm BZ}=8,12,16,24$, $\Upsilon(\infty)$ is $0.4779,0.4870,0.4916,0.4961$. The calibration uses $N_{\rm BZ}=20$ ($\gamma_c=0.30016$) and the finite-$d$ scan uses 16. The smallest $d$ on the sampled curve is $35.80\,a_B$ at $r_s=40.24$. Mesh sensitivity and the empirical melting criterion limit its accuracy.

**Fluid.** The unpolarized Fermi liquid (FL) estimate varies the density parameter of a scaled Coulomb trial fluid (Skinner–Fogler prescription), using the Attaccalite et al. energy and Gori-Giorgi et al. pair distribution [4,5]. At $r_s=30$ in the Coulomb check the residual $S(0)$ is $3.1\times10^{-5}$. Calibrating the Hansen–Verlet peak at the same Coulomb parameter 30.1 gives $S_c\simeq1.401$. The sampled maximum of the optimal trial parameter increases from 29.779 to 30.593 between $d=35$ and $36\,a_B$, giving roughly $35.4\,a_B$ by interpolation. Both approximate gate distances exceed the roughly $29\,a_B$ found in the diffusion Monte Carlo comparison of [Valenti et al.](https://arxiv.org/abs/2501.16430). The two heuristics use the same calibration.

At $r_s=30$ the trial fluid energy minus the Yang et al. fit [3] in Ha per electron is $(-1.50,0.616,1.74,1.43)\times10^{-5}$ for $d=40,60,100,200\,a_B$ respectively. These differences are comparable to some of the WC–FL splittings below. They illustrate model sensitivity without establishing an error bound.

**Linearized contrast.** Take the rounded Lindemann points from [the boundary calculation](data/phase_boundary_defects.json). Write $f_i=n e_i$ for each neutral energy density, $\delta\mu=f'_{\rm FL}-f'_{\rm WC}$ and $K_i=f_i''+2\pi d$ at fixed $d$. We use central differences with step $0.01n$, reoptimizing the trial fluid locally. At the finite-$d$ points shown, the bare curvatures are negative but $K_i>0$. If both shifted energy densities had the same curvature $K$ near a crossing, equality of slopes would give a density difference of magnitude $|\delta\mu|/K$. For a local estimate use
$$
\Delta n_{\rm lin}=\frac{|\delta\mu|}{(K_{\rm WC}+K_{\rm FL})/2},
\qquad \sigma_{c,{\rm lin}}=I_0\,d^2(\Delta n_{\rm lin})^2.
$$
The energy differences $\delta e=e_{\rm WC}-e_{\rm FL}$ in Table 3 are nonzero. Consequently these inputs do not constitute a common-tangent construction. The contrast and the comparison tension are illustrative, especially when $\delta\mu$ is small.

**Table 3. Scales evaluated at approximate Lindemann points** from `boundary_maxwell_mh` in [the refinement data](data/refine_boundary_and_defects.json). H denotes the higher-density edge and R the low-density reentrant edge. Gate distance is in $a_B$, $\delta e$ and $\delta\mu$ in Ha, and tension in $\mathrm{Ha}/a_B$. The last two columns use classical elastic constants (Section 4.1).

| Edge | $d$ | $r_s$ | $d/a$ | $\delta e$ | $\delta\mu$ | $\Delta n_{\rm lin}/n$ | $\sigma_{c,{\rm lin}}$ | $l_{\rm sc}/d$ | $\alpha$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| H | 200 | 29.85 | 3.518 | -1.06e-05 | -4.30e-05 | 1.01e-04 | 4.41e-11 | -0.0516 | 0.0109 |
| R | 200 | 560.11 | 0.187 | -7.20e-06 | +1.65e-05 | 1.06e-01 | 3.91e-10 | -0.9338 | 0.2300 |
| H | 100 | 30.13 | 1.743 | -1.47e-05 | -3.99e-05 | 2.00e-04 | 4.20e-11 | -0.1041 | 0.0233 |
| R | 100 | 236.03 | 0.222 | -2.44e-05 | +4.35e-05 | 5.84e-02 | 9.50e-10 | -0.8611 | 0.2119 |
| H | 60 | 30.88 | 1.020 | -2.86e-05 | -2.98e-05 | 2.84e-04 | 2.75e-11 | -0.1779 | 0.0433 |
| R | 60 | 117.99 | 0.267 | -6.07e-05 | +8.33e-05 | 3.05e-02 | 1.49e-09 | -0.7525 | 0.1900 |
| H | 45 | 32.25 | 0.733 | -5.31e-05 | -1.34e-05 | 2.01e-04 | 6.53e-12 | -0.2485 | 0.0655 |
| R | 45 | 75.36 | 0.314 | -9.91e-05 | +1.12e-04 | 1.69e-02 | 1.54e-09 | -0.6437 | 0.1689 |
| H | 40 | 33.79 | 0.622 | -7.45e-05 | +4.05e-06 | 7.96e-05 | 6.71e-13 | -0.2950 | 0.0808 |
| R | 40 | 60.42 | 0.348 | -1.18e-04 | +1.16e-04 | 1.10e-02 | 1.26e-09 | -0.5744 | 0.1548 |
| H | 36 | 38.85 | 0.487 | -1.13e-04 | +5.30e-05 | 1.73e-03 | 1.47e-10 | -0.3872 | 0.1092 |
| R | 36 | 44.76 | 0.422 | -1.27e-04 | +8.82e-05 | 4.21e-03 | 4.94e-10 | -0.4572 | 0.1279 |

Equation (2) would require the actual tension and contrast for the same pair of phases and the same convention for local electrostatic terms. The table supplies neither a microscopic tension nor a bound on it.

## 4. Elastic parameters and classical point defects

### 4.1 Classical elastic estimate at small $d/a$

For comparison with [Matus and Holder, Eqs. (22), (23) and (29)](https://arxiv.org/html/2607.18477v2), take $C_s=2\mu$ for shear modulus $\mu$ and $C_b^{\rm MH}=2B_{\rm Cl}$, with $B_{\rm Cl}=n^2\partial_n^2(n e_{\rm Cl})$ computed from the neutral classical energy. The longitudinal coefficient restores the capacitor term once,
$$
C_b^{\rm tot}=C_b^{\rm MH}+4\pi n^2d,\qquad
\omega_L^2\simeq\frac{C_s+C_b^{\rm tot}}{2n}q^2,
\qquad \omega_T^2\simeq\frac{C_s}{2n}q^2.
$$
For example at $r_s=1$, $d/r_s=0.5,1,2,5$, the absolute differences between moduli inferred from the dynamical matrix and homogeneous strains are below $4\times10^{-8}$ in atomic units for both $C_s$ and $C_b^{\rm MH}$ (`moduli_crosscheck`). Use
$$
l_{\rm sc}=\frac{C_s+C_b^{\rm MH}}{4\pi n^2},
\qquad \alpha=\frac{C_s}{C_s+C_b^{\rm tot}}.
$$
With this convention $l_{\rm sc}$ is negative at the points in Table 3 while $d+l_{\rm sc}$ is positive. A formula using $k_*^2=3(d+l_{\rm sc})/(d^2l_{\rm sc})$ as the square of a real inverse length cannot simply be applied with those parameters.

For finite $d$, direct differentiation of the pair sum gives
$$
C_s=\frac n8\sum_{\mathbf R\ne0}(R^2V_{\rm sc}''+3RV_{\rm sc}'),\qquad
C_b^{\rm tot}=\frac n4\sum_{\mathbf R\ne0}(R^2V_{\rm sc}''-RV_{\rm sc}'),
$$
where all derivatives are evaluated at $R$. For shear $X\mapsto X+\gamma Y$, the averages of $(\partial_\gamma R)^2$ and $\partial_\gamma^2 R$ on each sixfold shell at zero shear are $R^2/8$ and $3R/8$. The bulk expression follows by $R\propto n^{-1/2}$, with the neutral background removed. For $d/r_s\le0.75$ the code evaluates these sums to avoid cancellation in $C_b^{\rm tot}$.

As $d/a\to0$, the nearest shell dominates and $|V'_{\rm sc}(a)|/[aV''_{\rm sc}(a)]\to0$. Thus $C_b^{\rm tot}/C_s\to 2$, $\alpha\to1/3$, and $1+l_{\rm sc}/d=(C_s+C_b^{\rm tot})/(4\pi n^2d)\to0^+$ within this classical calculation. At $d/r_s=0.50,0.30,0.20,0.15,0.12$ the ratios $C_b^{\rm tot}/C_s$ are $4.2048,3.0647,2.6409,2.4581,2.3564$, giving $\alpha=0.1921,0.2460,0.2747,0.2892,0.2979$ (`mh_deep_reentrant`). An approximation requiring $\alpha\ll1$ becomes questionable here. The limiting argument concerns the perfect lattice. It gives no formation energy or proliferation threshold for a relaxed defect.

### 4.2 Finite-size scaling of relaxed classical point defects

Let $t=d/a$, $S=M^2$, $q=-1$ for a vacancy and $q=+1$ for an interstitial, and $N=S+q$. Set $a=1$, so $n=2/\sqrt3$, and measure energies in $e^2/(4\pi\varepsilon a)$. The reference cell is a rhombus of side $M$ with angle $60^\circ$ and area $A=S/n$. Let $U_q(b)$ be its relaxed periodic **pair** energy with both box vectors scaled by $b$, at the same physical $d$. Write $u=\frac12\sum_{\mathbf R\ne0} V_{\rm sc}(R)$ for the bulk pair energy per particle at spacing 1. A prime on $V$ denotes a radial derivative. We compare two conventions.

- **Fixed lattice spacing (F).** The box is unchanged. With $\mu_p=\partial(nu)/\partial n=u-\frac14\sum_{\mathbf R\ne0} R V'_{\rm sc}(R)$ at fixed $d$, use
  $$E_q^{\rm F}=U_q(1)-S u-q\mu_p.$$
  The derivative follows from $R\propto n^{-1/2}$. In the earlier neutral-cell calculation the background adds $-\pi d N^2/A$ to $U_q$ and $-2\pi dn$ to $\mu_p$. In the formation energy the net addition is $-\pi d q^2/A$. Adding $\pi dn/S$ removes it equally for both signs of $q$. This leaves $E_{-1}^{\rm F}-E_{+1}^{\rm F}$ unchanged and still leaves a periodic array of defects. Elastic relaxation and cell strain can have finite-size effects even for an exponentially screened pair interaction.
- **Density matched (D).** Set $b_q=\sqrt{N/S}$ so the actual area is $N/n$. Relax again in this box, holding $d$ fixed, and compare to $N$ bulk particles at the same density,
  $$E_q^{\rm D}=U_q(b_q)-N u.$$
  Background contributions cancel here. In both conventions the horizontal axis is $d/a$ using the **bulk** $a$.

**Numerical method.** For the crossing runs, remove the particle at the origin or add one at a triangle center. Relax all particle coordinates by L-BFGS-B with analytic forces, using an invertible Fourier change of variables to condition long-wavelength displacements. A Newton correction using the pair Hessian reduces residual forces. To avoid losing the small signal at short gate separation, difference the distorted bonds against reference bonds and optimize in units of $V_{\rm sc}(a)$. For $k=\pi/(2t)$, include periodic bonds of reference length up to $1+C/k$ in units of $a$, retaining distinct images. Keep the leading $K_0$ and include higher odd terms through argument $k+C$, with $C=30$ for relaxation and $46$ in the bulk sums. The largest final force component in the crossing runs was below $1.2\times10^{-11}V_{\rm sc}(a)/a$. These are local relaxations.

**Table 4. Relaxed classical energies and finite-size crossover**

*A. Original fixed-spacing, background-corrected finite cells.* These are finite-$M$ results of `check_defect_crossover.py` (vacancy and triangle-center starts), retained as a baseline. The last column compares the two configurations obtained at $M=10$. For $t\le0.35$ this earlier implementation uses a direct cutoff $\min(0.49M\sqrt{3}/2,34/k)$, and for the $t=0.50$ row it uses Ewald summation. The displayed digits document that calculation. We do not assume that these branches are stable or globally optimal. The differences use unrounded energies.

| $d/a$ | vac ($M=8$) | int ($M=8$) | vac ($M=10$) | int ($M=10$) | $E_{\mathrm{vac}} - E_{\mathrm{int}}$ ($M=10$) | Lower cost ($M=10$) |
|---:|---:|---:|---:|---:|---:|---|
| 0.15 | 0.001703 | 0.002714 | 0.001697 | 0.002599 | -0.000901 | Vacancy |
| 0.20 | 0.013474 | 0.016178 | 0.013406 | 0.015600 | -0.002194 | Vacancy |
| 0.22 | 0.022722 | 0.025078 | 0.022589 | 0.024208 | -0.001619 | Vacancy |
| 0.24 | 0.034443 | 0.035377 | 0.034212 | 0.034167 | +0.000045 | Interstitial |
| 0.25 | 0.041087 | 0.040875 | 0.040793 | 0.039480 | +0.001314 | Interstitial |
| 0.27 | 0.055573 | 0.052226 | 0.055125 | 0.050439 | +0.004686 | Interstitial |
| 0.30 | 0.079126 | 0.069294 | 0.078372 | 0.066878 | +0.011494 | Interstitial |
| 0.50 | 0.204530 | 0.144875 | 0.200212 | 0.138025 | +0.062187 | Interstitial |

At $t=0.24$ the sign itself changes between $M=8$ and $M=10$. Both energies depend on the size. We therefore exclude these small cells from the fits.

*B. Extrapolation.* See `defect_scaling.py` for the direct pair sums. At fixed $t$, the sign observable is $D_M=E_{-1}-E_{+1}$. For a sign bracket $[t_-,t_+]$ we interpolate to
$$t_M=t_- -D_M(t_-)\frac{t_+-t_-}{D_M(t_+)-D_M(t_-)}.$$
We first bracket on a $0.005$ grid, then repeat on a bracket of width $0.0005$ centered on the first interpolant. We fit $t_M=t_\infty+c/M^2$ by unweighted least squares on $M=16,24,32,48$ separately for F and D. The inverse reference area scales as $1/M^2$. In particular, the uniform strain in D is $b_q-1=q/(2M^2)+O(M^{-4})$. The extrapolation assumes this leading dependence, and the fit variations test its sensitivity.

| $M$ | F, coarse $t_M$ | D, coarse $t_M$ | F, refined $t_M$ | D, refined $t_M$ |
|---:|---:|---:|---:|---:|
| 8 | 0.248261 | 0.224113 | 0.248326 | 0.224172 |
| 10 | 0.239574 | 0.224058 | 0.239599 | 0.224120 |
| 16 | 0.231581 | 0.225540 | 0.231660 | 0.225579 |
| 24 | 0.228944 | 0.226224 | 0.229007 | 0.226297 |
| 32 | 0.227995 | 0.226479 | 0.228087 | 0.226561 |
| 48 | 0.227335 | 0.226666 | 0.227432 | 0.226754 |
| 64 (check) | 0.227108 | 0.226732 | 0.227204 | 0.226822 |
| $1/M^2\to 0$, fit to 16–48 | 0.226807 | 0.226796 | **0.226899** | **0.226893** |

For example, the $M=48$ F bracket is $[0.22708503,0.22758503]$ with $10^6 D_M=(-31.735,+13.939)$. D gives $[0.22641591,0.22691591]$ with $10^6 D_M=(-30.493,+14.643)$. The refined slopes $c$ are $+1.2183$ and $-0.3374$ respectively. Omitting $M=16$ gives intercepts $0.226907$ and $0.226905$. Including a $1/M^4$ term on the four sizes gives $0.226910$ in both conventions. For the $M=64$ check outside the fit, the linear predictions are $0.227196$ and $0.226810$, within $1.2\times10^{-5}$ of the corresponding refined crossings. The extra digits describe the fits. The grid and fit variations gauge sensitivity without providing statistical confidence intervals. We estimate **$d_{\rm vi}/a\simeq0.227$**.

**Checks on the energy calculation.** At $M=10,\ t=0.24$, a separate all-pairs sum over nine translated cells, with a five-point density derivative for $\mu_p$, agrees with the bond calculation to within $2\times10^{-14}$ for the two defects in both boxes. At $M=16$ the following changes are small compared with the shifts in the crossing with size.

- Raising $C$ from 30 to 41 and relaxing again changes $D_M$ by less than $2\times10^{-14}$ at $t=0.225,0.230$ in both conventions.
- At $t=0.227$ a random kick of up to $0.005a$ per component on the vacancy configuration and an off-center bridge start for the interstitial give the same respective energies as the original starts to within $2\times10^{-15}$ in both conventions.

The quoted differences are for the indicated tests only. The underlying values, a force and Hessian check by finite differences, and repeated small-cell calculations are in [the numerical checks](data/defect_checks.json).

*C. Small-$t$ check at matched density.* For each $M$ we take the lowest interstitial energy found from three starts. The extra particle begins at a triangle center, at a bond midpoint, or as one of two particles at $\pm0.4 b_q$ along a lattice vector about a former site (split start). The vacancy starts from removing one site. The four ratio columns are labeled by $M$. Energies in the last two columns are for $M=48$.

| $t$ | $E_{\rm vac}/E_{\rm int}$, 16 | 24 | 32 | 48 | $E_{\rm vac}$ | $E_{\rm int}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.15 | 0.6998 | 0.6973 | 0.6964 | 0.6957 | `1.68827e-3` | `2.42674e-3` |
| 0.10 | 0.4789 | 0.4781 | 0.4778 | 0.4775 | `1.85027e-5` | `3.87520e-5` |
| 0.07 | 0.3490 | 0.3502 | 0.3504 | 0.3505 | `4.01316e-8` | `1.14485e-7` |
| 0.05 | 0.2567 | 0.2614 | 0.2625 | 0.2633 | `8.75197e-12` | `3.32438e-11` |

Allowing different starts matters. For instance, at $M=16,\ t=0.10$ the triangle-center configuration relaxes to a stationary point with negative curvature (lowest Hessian eigenvalue about $-2.98\, V_{\rm sc}(a)/a^2$). The bond start lowers $E_{\rm int}$ from $3.94660\times10^{-5}$ to $3.89726\times10^{-5}$. All three runs per row and the $M=16$ curvature checks are in `data/defect_ratios.json`. Even at $t=0.05$ the change of the $M=16$ ratio on increasing $C$ to 41 is below $10^{-10}$.

**Stability of the selected configurations.** For $M=16,48$ we repeated both defect relaxations at $t=0.227$ in each box convention. We also repeated the selected density-matched runs for those sizes at each $t$ in part C. In the Hessian we omit the dummy coordinates of the vacant site and shift the two translation modes above the low spectrum by adding 1000 times the projector onto uniform displacements in units of $V_{\rm sc}(a)/a^2$. The estimated lowest remaining eigenvalues are positive in these 24 tests. At $M=48,\ t=0.227$, the vacancy and interstitial values are $(0.2708,0.2784)$ in F and $(0.2712,0.2780)$ in D. In part C the selected $M=48$ interstitial has a much softer mode, down to $9.21\times10^{-6}$ at $t=0.05$. The residual norm of each normalized eigenpair is below $5\times10^{-6}$ times its eigenvalue. These [local stability checks](data/defect_modes.json) do not rule out lower-energy arrangements.

The original $M=10$ fixed-spacing ratio at $t=0.15$ is $0.653$. For the matched $M=48$ cells in the table the shortest pair separation in the relaxed interstitial configuration grows from $0.881a$ to $0.930a$ across the four samples. A prescribed pocket distance misses this rearrangement, the energy of the rest of the lattice and the bulk subtraction. For comparison the discarded estimate $\exp[-0.3\pi/(2t)]$ gives $0.0432,0.00898,0.00119,0.0000807$ in row order. We infer **no asymptotic law** from these finite cells. The crossing estimate rests on the sign brackets in part B.

![The refined fixed-spacing and density-matched crossings extrapolate to about 0.227. The four measured energy ratios lie well above the discarded estimate.](data/defect_comparison.png)

**Figure 1.** Left, the two lines fit the refined $M=16,24,32,48$ crossings in Table 4B. The open $M=64$ points are separate checks. Right, the matched $M=48$ ratios in Table 4C are shown on a logarithmic scale. The dashed curve is the frozen-pocket estimate, shown to illustrate the discrepancy.

---

## 5. What remains open

At a fixed gate distance, lowering the density increases $a$, moving toward smaller $d/a$ and eventually the reentrant melting edge when a crystal dome is present. In Table 3 the reentrant estimates $d/a=0.267$ at $d=60\,a_B$ and $0.222$ at $d=100\,a_B$ lie on opposite sides of the classical crossing. These are points on an approximate boundary. A ranking of two classical costs does not determine whether either defect becomes favorable at a finite concentration. Core rearrangements, zero-point motion, spin and fermionic exchange can matter near quantum melting.

For the spin-½ system the existence of a finite equilibrium liquid-crystalline region, including on the reentrant side, and its translational and orientational order remain open. A stripe trial pattern modulates the coarse density in one direction. A lattice of bubbles modulates it in two. Neither comparison measures electronic bond-orientational correlations. A hexatic would have lost crystalline translational order while retaining sixfold bond-orientational order. [Matus and Holder, Sec. IV](https://arxiv.org/html/2607.18477v2#S4) model this case assuming dislocation proliferation, with spin and statistics omitted. Point defects alone do not establish that assumption.

The missing microscopic inputs include the wall tension and its dependence on wall width, density relaxation and spin. One would also need ground-state energy comparisons with the candidate intermediate states and their order correlations on both edges. The approximate Table 3 energy differences and the classical Table 4 extrapolation do not provide these comparisons.

---

## 6. Reproduction

Run the commands in [README.md](README.md) from the folder containing this file. All outputs are relative to the scripts. Section 2 uses `microemulsion_exact.py`, with the isolated-object calculation in `refine_boundary_and_defects.py` and the large-$\lambda$ check in `check_defect_crossover.py`. Sections 3 and 4.1 use `phase_boundary_defects.py` and `refine_boundary_and_defects.py`. Table 4 uses `data/defect_crossover_and_c_rpa.json` for the original baseline and `data/defect_scaling.json` for the new supercells and fits. The ratios and starts are in `data/defect_ratios.json`. The script `defect_modes.py` repeats selected relaxations for the Hessian checks. The scripts `verify_support.py` and `verify_defects.py` compare the printed tables with the saved data. The optional `plot_defects.py` generates Figure 1.

---

## References

1. A. Valenti, V. Calvera, Y. Yang, M. A. Morales, S. A. Kivelson, I. Esterlis, and S. Zhang, *Critical gate distance for Wigner crystallization in the two-dimensional electron gas*, Phys. Rev. Lett. **135**, 166501 (2025), [arXiv:2501.16430](https://arxiv.org/abs/2501.16430).
2. P. Matus and T. Holder, *Theory of two-dimensional Wigner crystals with defects: Interactions, melting transitions and collective modes*, Phys. Rev. B **114**, 245107 (2026), [arXiv:2607.18477](https://arxiv.org/abs/2607.18477).
3. Y. Yang, Y. Yang, K. Chen, M. A. Morales, and S. Zhang, *The two-dimensional homogeneous electron gas with symmetric dual-gate screening: exchange-correlation functional and other ground-state properties*, [arXiv:2410.07445](https://arxiv.org/abs/2410.07445) (2024).
4. C. Attaccalite, S. Moroni, P. Gori-Giorgi, and G. B. Bachelet, *Correlation energy and spin polarization in the 2D electron gas*, Phys. Rev. Lett. **88**, 256601 (2002), erratum **91**, 109902(E) (2003), [arXiv:cond-mat/0109492](https://arxiv.org/abs/cond-mat/0109492).
5. P. Gori-Giorgi, S. Moroni, and G. B. Bachelet, *Pair-distribution functions of the two-dimensional electron gas*, Phys. Rev. B **70**, 115102 (2004), [arXiv:cond-mat/0403050](https://arxiv.org/abs/cond-mat/0403050).

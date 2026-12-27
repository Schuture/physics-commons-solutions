# Mixed-state checks for the two-branch model

This appendix gives the derivations behind Sections 3.3 and 3.5. The Gaussian inequalities below are analytic. The tabulated threshold brackets use those inequalities and numerical matrix calculations in double precision. Section 3.5.1 applies them directly to the abstract two-branch Gaussian state parameterized by $(b, r, \ell)$, while Section 3.5.2 applies them to the field-consistent strong-field calibration constraints tying $E = 2g\sinh r$ to $E_0 = 0.053\text{ a.u.}$

## 1. Factor the partial transpose

Use $[X,P]=i$, $\ell=1-\eta$, $s=e^{-r}$ and positive lab amplitude $b$. Define
$$
 A=\eta s^2+\ell,\quad C=\eta+\ell s^2,\quad B=C/s^2,\quad
 \nu=\sqrt{AB}=\sqrt{1+4\eta\ell\sinh^2r},
$$
$$
 a=\sqrt{2\eta}\,b,\quad v=a/C,\quad h=2\ell b^2/C,\quad k=e^{-h}.
$$
A branch has variances $A/2,B/2$ and mean position $+a$ or $-a$. Let $Y=(x+x')/2$, $Z=(x-x')/2$ and $U(t)=\exp(-itP)$, which translates position by $t$. The centered, trace-one kernel is
$$
 T(x,x')=(\pi A)^{-1/2}\exp(-Y^2/A-BZ^2).
$$
For input branches $D(\pm b)S(r)|0\rangle$, the attenuated diagonal operators are $T_{\pm a}=U(\pm a)TU(\pm a)^\dagger$. The attenuated $|+b,r\rangle\langle-b,r|$ has kernel
$$
 (\pi A)^{-1/2}\exp[-Y^2/A-B(Z-v)^2-h]
$$
and equals $k U(v)TU(v)$. To obtain this, rotate the input and vacuum coordinates by a beam splitter with amplitudes $\sqrt\eta,\sqrt\ell$, and integrate out the common environment coordinate. The mean-coordinate Gaussian gains variance $\ell/2$. The difference-coordinate exponent is
$-(\sqrt\eta Z-\sqrt 2 b)^2/s^2-\ell Z^2=-B(Z-v)^2-h$.
For example, the trace of this off-diagonal operator is $k e^{-Bv^2}=e^{-2b^2/s^2}$, as required by trace preservation.

Transposing the matter qubit exchanges the off-diagonal blocks. Now conjugate by $\operatorname{diag}(U(v),U(-v))$. This is a change of basis on the **already transposed operator**, used only to compute its norm. The result is
$$
 H=\tfrac12\begin{pmatrix}
 T_L & kT\\ kT & T_{-L}
 \end{pmatrix},\qquad L=a+v.
$$
Thus $E_{\mathcal N}=\log_2\|H\|_1$. Scaling the position variable by $\sqrt A$ gives branch variances $(1,\nu^2)/2$ and shift $w=L/\sqrt A$. The three inputs to `thermal_en` are $\nu,w,h$. All three matter under loss.

For symmetric **complex** lab displacements $\pm(b_r+ib_i)$, the same unitary conjugation with $W=\exp(iv_p X)\exp(-iv_x P)$ ($v_x=\sqrt{2\eta}\,b_r/C$, $v_p=\sqrt{2\eta}\,s^2 b_i/A$) reduces the partial transpose to $H=\tfrac12\bigl(\begin{smallmatrix}T_{\mathbf L}&k_{\rm c}T\\ k_{\rm c}T&T_{-\mathbf L}\end{smallmatrix}\bigr)$ with $h_{\rm c}=2\ell(b_r^2/C+s^2 b_i^2/A)$, $k_{\rm c}=e^{-h_{\rm c}}$, $L_x=\sqrt{2\eta}\,b_r(1+1/C)$ and $L_p=\sqrt{2\eta}\,b_i(1+s^2/A)$. Squeezing $(X,P)\mapsto(X(B/A)^{1/4},P(A/B)^{1/4})$ makes $T$ isotropic thermal $\tilde T$, and a phase-space rotation commuting with both $\tilde T$ and $(-1)^{\hat n}$ aligns the shift along $X$ with effective parameter $w_{\rm eff}=\sqrt{L_x^2/A+L_p^2/B}$. Thus `complex_thermal_en` evaluates complex-branch $E_{\mathcal N}$ directly via `thermal_en(nu, w_eff, h_c)` without a position grid.

## 2. Tight bounds without resolving a narrow kernel

For $D>0$, write $f_D(x)=e^{-x^2/D}/\sqrt{\pi D}$ and define
$$
 M_D(x)=\tfrac12\begin{pmatrix}
 f_D(x-L)& k f_D(x)\\
 k f_D(x)& f_D(x+L)
 \end{pmatrix},\qquad J_D=\int_{\mathbb R}\|M_D(x)\|_1\,dx .
$$

* **Lower bound.** Measuring position on the optical factor of $H$ gives the matrix density $M_A(x)$. The trace norm of a Hermitian input contracts under a trace-preserving positive map. One can also test $H$ against multiplication by the pointwise matrix sign of $M_A$, an operator of norm at most one. Hence $J_A\le\|H\|_1$.
* **Upper bound.** When $\nu>1$, put $D_*=A-1/B$. Let $|\phi_x\rangle$ be a pure Gaussian centered at $x$, with variances $1/(2B),B/2$ and zero mean momentum. Gaussian convolution gives $T=\int f_{D_*}(x)|\phi_x\rangle\langle\phi_x|\,dx$. Translating the weight gives the same representation for each diagonal block. Thus $H=\int M_{D_*}(x)\otimes|\phi_x\rangle\langle\phi_x|\,dx$ and the triangle inequality gives $\|H\|_1\le J_{D_*}$.

Put $z=L^2/D$, $\Delta_D=\max(0,k^2-e^{-2z})$ and $t_D(x)=e^{-z}\cosh(2Lx/D)$. Diagonalizing the $2\times2$ matrix gives
$$
 J_D=\mathbb{E}_{f_D}\sqrt{t_D^2+\Delta_D}.
$$
Indeed $\operatorname{tr} M_D=f_D t_D$ and $4\det M_D=f_D^2(e^{-2z}-k^2)$. For a nonnegative determinant the integrand reduces to the trace. Since $\mathbb{E}t_D=1$ and $t\mapsto\sqrt{t^2+\Delta_D}$ is convex, $J_D\ge\sqrt{1+\Delta_D}$. Also $t_D\ge e^{-z}$ and $\sqrt{t^2+\Delta_D}-t$ is decreasing for $t\ge0$. This gives $J_D\le1+\max(0,k-e^{-z})$. In particular,
$$
\boxed{
 \tfrac12\log_2(1+\Delta_A)
 \ \le E_{\mathcal N}\le\
 \log_2(1+\max(0,k-e^{-L^2/D_*})) .
}
$$
These bounds are useful when the optical state is highly mixed. For $\nu=1$ one can always use the triangle bound $\log_2(1+k)$ instead. To avoid subtracting nearby exponentials, `gaussian_bounds` uses `expm1` and `log1p`. For $0<\ell<1$ and $r>0$,
$$
 L^2/D_* -h=\frac{8b^2}{\ell(1-s^2)^2}.
$$

At $r=10.4$, $b=0.6e^{-r}$, rounding the endpoints **outwards** gives the following intervals.

| Loss | Lower | Upper |
|---:|---:|---:|
| $10^{-6}$ | $0.0038241180$ | $0.0038378233$ |
| $10^{-4}$ | $3.8478188\,10^{-5}$ | $3.8479571\,10^{-5}$ |
| $0.01$ | $3.8480573\,10^{-7}$ | $3.8480587\,10^{-7}$ |
| $0.05$ | $7.6961184\,10^{-8}$ | $7.6961191\,10^{-8}$ |

The first interval provides a separate check on direct diagonalization. The last two resolve positive values to six significant figures with no discretization. The code records the midpoint and both endpoints when using an interval estimate.

## 3. Thermal basis and a truncation bound

A further optical rescaling makes both centered variances $\nu/2$. In these coordinates $T$ is a thermal state with $\bar n=(\nu-1)/2$, $t=\bar n/(1+\bar n)$ and diagonal entries $(1-t)t^j$. Equivalently, summing its oscillator kernels by Mehler's formula yields the Gaussian above. Now $T_L$ becomes $F=D(\alpha)TD(\alpha)^\dagger$ with $\alpha=w\sqrt{\nu/2}$. Parity $R=(-1)^{\hat n}$ exchanges $T_L,T_{-L}$ and commutes with $T$. The subspaces $(f,\pm R f)/\sqrt2$ reduce $H$ to
$$
 H_\pm=\tfrac12(F\pm k TR).
$$
For a cutoff $m$ keep $0\le j<m$ in each block. The generating function
$$
 \sum_{i,j\ge0} F_{ij}\frac{x^i y^j}{\sqrt{i!\,j!}}
 = (1-t)e^{-(1-t)\alpha^2}
   \exp[(1-t)\alpha(x+y)+txy]
$$
follows by averaging coherent projectors with circular Gaussian amplitude of mean $\alpha$ and variance $\bar n$. Differentiation gives the positive-entry recurrence used by `thermal_en`. This avoids squeezing an enormous input Fock expansion. If the retained blocks have negative eigenvalues $\lambda_j$, put $Q_m=1+2\sum_{\lambda_j<0}|\lambda_j|$. Compression cannot increase negative mass, so $Q_m\le\|H\|_1$.

Let $P_m$ be the oscillator projection and $p=\operatorname{tr}[(1-P_m)F]$. For any $y>1$ with $c=1-\bar n(y-1)>0$, the same Gaussian mixture gives
$$
 p\le y^{-m}\operatorname{tr}(y^{\hat n}F)
   =y^{-m}c^{-1}\exp[\alpha^2(y-1)/c].
$$
Using $F-P_mFP_m=(1-P_m)F+P_m F(1-P_m)$ and the Hilbert–Schmidt product inequality with factors $\sqrt F$ gives $\|F-P_mFP_m\|_1\le2\sqrt{p}$. The discarded norm of $kTR$ is $kt^m$. Adding the two half-block errors, and using $\operatorname{tr}(P_m F)\le1$, gives
$$
 Q_m\le\|H\|_1\le Q_m+2\sqrt p+kt^m .
$$
The log of the ratio of these endpoints is the reported cutoff bound in bits. It does not include floating-point roundoff. The position grid in Sec. 3.3 uses the **untranslated** kernel of Sec. 1 and provides an independent check.

### Unsqueezed comparison in Section 3.5.1

When $r=0$, $T$ is the vacuum projector and $F$ projects onto the coherent state of amplitude $2\sqrt{\eta}\,b$. Only $H_-$ has a negative eigenvalue for $b>0$ and $\eta>0$. Put $u=b^2$, $k=e^{-2\ell u}$ and $c=e^{-4\eta u}$, the squared overlap with vacuum. Diagonalization in the span of these two states gives
$$
 y=\|H\|_1-1=\frac{\sqrt{(1+k)^2-4kc}-(1-k)}2,\qquad
 y^2+(1-k)y=k(1-c).
$$
The $r=0$ comparison column solves $\log_2(1+y)=0.10$ on $0\le b\le0.1$. This finds the first crossing. Indeed, for $0<u\le0.01$ and the tabulated $\ell\le1/2$,
$$
 (2y+1-k)\frac{dy}{du}=k[4\eta c-2\ell(y+1-c)]>0
$$
because $c\ge e^{-0.04}>0.96$ and $0\le y\le1$. The code also evaluates the thermal blocks directly at these crossings.

## 4. Excluding parameter regions for log-negativity

In the scaled coordinates of Sec. 1 the norm of $H(\nu,w,h)$ is nonincreasing in $\nu$, nondecreasing in $w\ge0$, and nonincreasing in $h$. Each assertion follows from trace-norm contraction for Hermitian inputs.

* Increasing $\nu$ at fixed $w,h$ adds independent Gaussian momentum noise to each block.
* Reducing $w$ by a factor $u\in[0,1]$ mixes the optical mode on a beam splitter of amplitude transmission $u$ with a centered copy of the same Gaussian $T$. This preserves the covariance and scales both translated means.
* Increasing $h$ dephases the matter off-diagonal blocks.

At fixed $\ell$, $\nu,w,h$ are nondecreasing in $r\ge0$, as seen from Sec. 1. At fixed $r$, $w,h$ increase with $b$ and $\nu$ is independent of $b$. A box in $x=e^{-2r}\in[x_0,x_1]\subseteq[0,1]$ and $b\in[b_0,b_1]$ therefore admits an upper bound from a **single** evaluation at $(\nu_{\min},w_{\max},h_{\min})=(\nu(x_1),w(b_1,x_0),h(b_0,x_1))$, including the thermal cutoff error, where
$$
 w(b,x)=\frac{\sqrt{2\eta}\,b}{\sqrt{\eta x+\ell}}
 \left(1+\frac{1}{\eta+\ell x}\right)
$$
extends continuously to $x=0$.

This single box bound handles all three $E_{\mathcal N}$ exclusion studies:

1. **Abstract state (Sec. 3.5.1):** rectangles in $(x,b)\in[0,1]\times[0,b_-]$ cover all $r\ge0$ and $0\le b\le b_-$.
2. **Fixed drive $E=2g\sinh r=E_0$ (Sec. 3.5.2):** as $g$ increases on $[g_0,g_1]\subseteq[0,g_-]$, $b=d_0g$ increases on $[d_0g_0,d_0g_1]$ while $r(g)=\operatorname{asinh}(E_0/(2g))$ decreases, so $x(g)=e^{-2r(g)}=(\sqrt{1+(E_0/2g)^2}+E_0/(2g))^{-2}$ increases on $[x(g_0),x(g_1)]$ (with $x(0)=0$). A 1D bisection in $g$ covers all $g\in(0,g_-]$.
3. **Field-scaled displacement $b=d_0(E/E_0)g$ with $E\le E_0$ (Sec. 3.5.2):** set $u=E/E_0\in[0,1]$, so $b=d_0 u g$ and $\sinh r=u E_0/(2g)$. On any rectangle $[u_0,u_1]\times[g_0,g_1]\subseteq[0,1]\times[0,g_-]$, $b\in[d_0 u_0 g_0,d_0 u_1 g_1]$ while $x\in[x(u_1 E_0/(2g_0)),\,x(u_0 E_0/(2g_1))]$ (taking $x_0=0$ when $g_0=0,u_1>0$ and $x_0=1$ when $u_1=0$). A 2D bisection in $(u,g)$ covers the entire $E\le E_0$ domain.

## 5. Excluding parameter regions for displaced-parity CHSH

Write the displacement as $\beta=(\sqrt A\,x+i\sqrt B\,p)/\sqrt2$, with dimensionless $x,p$. Put $d=a/\sqrt A$ and $q=v\sqrt B$. Integrating the untransposed kernels with the parity phase gives the Pauli–parity vector
$$
 \mathbf v(x,p)=\nu^{-1}e^{-x^2-p^2}
 (k\cos(2qp),\ k\sin(2qp),\ e^{-d^2}\sinh(2dx)).
$$
For two settings, optimizing the matter axes gives
$\mathcal B=\|\mathbf v_0+\mathbf v_1\|+\|\mathbf v_0-\mathbf v_1\|$.
In particular $(0,\pm p)$ with $0\le 2qp\le\pi/4$ gives
$$
 \mathcal B_{\rm pair}=\frac{2k}{\nu}e^{-p^2}[\cos(2qp)+\sin(2qp)].
$$
Solving $u=2q^2\tan(\pi/4-u)$ on $[0,\pi/4]$ and setting $p=u/(2q)$ maximizes this expression on the first lobe without numerical cancellation at large $q$. The pair supplies a **working setting**. The upper bounds below allow unequal displacements anywhere in the complex plane.

### Ellipsoid and universal $z$-component bounds

Suppose $v_x^2+R(v_y^2+v_z^2)\le M/\nu^2$ for every setting, with $R\ge1$. Each $\mathbf v$ is then $D\mathbf u$ for some $\|\mathbf u\|\le1$, where $D=\sqrt M\,\operatorname{diag}(1,R^{-1/2},R^{-1/2})/\nu$. The CHSH objective is convex in each $\mathbf u$, so its maximum over the balls can be taken on both unit spheres. The sum and difference of two unit vectors are orthogonal, with lengths $2\cos\theta,2\sin\theta$ for some $\theta$. Cauchy–Schwarz and the two largest squared axes of $D$ then give
$$
 \mathcal B\le\frac2\nu\sqrt{M(1+1/R)}.
$$

On a parameter box with $d\le d_+$, $q\le q_+$, $h\ge h_-$ and $\nu\ge\nu_-$ (all four are nondecreasing in $b,r$), the weighted transverse components satisfy $\nu^2(v_x^2+Rv_y^2)\le e^{-2x^2}M_p$, where
$$
 M_p=e^{-2h_-}\sup_{p\ge0}e^{-2p^2}[1+(R-1)\sin^2(2q_+p)].
$$
For fixed phase, increasing $q$ reduces the required $p$. The first quarter-period suffices since later phases can only add damping for the same $\sin^2$. With $u=4q_+p$, the maximizing phase is zero if $2(R-1)q_+^2\le1$. Otherwise it is the unique root in $(0,\pi)$ of
$$
 (R-1)\left(2q_+^2\frac{\sin u}{u}-\sin^2(u/2)\right)=1,
$$
whose left side is strictly decreasing there.

For the $z$ component, notice that for **all** real $x,d$, the antisymmetric Fock-space combinations of coherent states $|\psi_x\rangle=(|\sqrt2\,x\rangle-|-\sqrt2\,x\rangle)/\sqrt2$ and $|\psi_d\rangle=(|\sqrt2\,d\rangle-|-\sqrt2\,d\rangle)/\sqrt2$ satisfy $\langle\psi_x|\psi_d\rangle=e^{-(x-d)^2}-e^{-(x+d)^2}$, $\|\psi_x\|^2=1-e^{-4x^2}$ and $\|\psi_d\|^2=1-e^{-4d^2}$. By Cauchy–Schwarz,
$$
 \big(e^{-(x-d)^2}-e^{-(x+d)^2}\big)^2
 \le (1-e^{-4x^2})(1-e^{-4d^2})
 \le 2(1-e^{-2x^2})(1-e^{-4d^2}),
$$
so for every $d\le d_+$ and all $x,p\in\mathbb R$,
$$
 \nu^2 v_z^2=e^{-2p^2}\frac{\big(e^{-(x-d)^2}-e^{-(x+d)^2}\big)^2}{4}
 \le \frac{1-e^{-4d_+^2}}{2}\,(1-e^{-2x^2}).
$$
When $d_+^2\le3/4$, series comparison $\sinh z/z\le e^{z^2/6}$ also gives $\sinh^2(2dx)\le 2d^2(e^{2x^2}-1)$, yielding the tighter small-$d$ factor $2me^{-2m}$ with $m=\min(d_+^2,1/2)$. Putting
$$
 z(d_+)=\begin{cases}
  \min\!\big(2me^{-2m},\ \tfrac12(1-e^{-4d_+^2})\big), & d_+^2\le3/4,\\
  \tfrac12(1-e^{-4d_+^2}), & d_+^2>3/4,
 \end{cases}
$$
gives a nondecreasing function of $d_+\ge0$ satisfying $\nu^2 v_z^2\le z(d_+)(1-e^{-2x^2})$ for all $d\le d_+$. Hence $M=\max\{M_p,\,R\,z(d_+)\}$ is valid for every $R\ge1$ and **every** $d_+\ge0$. The same inequality directly puts $\mathbf v$ in the isotropic-$xy$ ellipsoid with semi-axes $(k,k,\sqrt{z(d_+)})/\nu_-$ ($k=e^{-h_-}$), giving
$$
 \mathcal B\le\frac{2}{\nu_-}\sqrt{k^2+\max(k^2,z(d_+))}
$$
(and $2\sqrt{k^2+z(d_+)}/\nu_-$ when $q_+=0$, where $v_y=0$).

### Cylinder bound and large-$g$ / large-$r$ tails

Independently of $d$ and $q$, $\sqrt{v_x^2+v_y^2}\le k/\nu_-$ and $|v_z|\le 1/(2\nu_-)$. Writing $\mathbf v_j=(\mathbf r_j,z_j)$, convexity places the maximum at $\|\mathbf r_0\|=\|\mathbf r_1\|=k/\nu_-$ and $z_0=z_1=1/(2\nu_-)$. Optimizing the angle between $\mathbf r_0$ and $\mathbf r_1$ gives
$$
 \mathcal B\le\frac{1}{\nu_-}\begin{cases}
  \sqrt{8k^2+2}, & k\ge1/2,\\
  1+2k, & k<1/2.
 \end{cases}
$$
Taking $k\le1$ recovers the large-$r$ tail bound $\mathcal B\le\sqrt{10}/\nu_-$. Taking $k<1/2$ handles large displacements at fixed $E=E_0$: since $C=\eta+\ell e^{-2r}\le1$, $h=2\ell b^2/C\ge2\ell(d_0 g)^2$, so every $g\ge g_{\rm hi}=\sqrt{-\ln(k_{\rm req})/(2\ell)}/d_0$ satisfies $\mathcal B\le 1+2k_{\rm req}$. At fixed $E=E_0$, combining the small-$g$ tail $g\le g_{\rm lo}=E_0/(2\sinh r_{\rm cut})$, the large-$g$ tail $g\ge g_{\rm hi}$, and 1D bisection on $[g_{\rm lo},g_{\rm hi}]$ certifies sharp all-$g$ ceilings strictly below 2: $\mathcal B<1.86$ at 10% loss, $\mathcal B<1.26$ at 30% loss, and $\mathcal B<1.05$ at 50% loss (all $g>0$).

### Extension to complex lab displacements $b=b_r+ib_i$

For symmetric complex branches $\pm(b_r+ib_i)$, the off-diagonal parity has magnitude $\nu^{-1}k_{\rm c}e^{-x^2-p^2}$ with $k_{\rm c}=\exp(-h_{\rm c})$ and $h_{\rm c}=2\ell(b_r^2/C+s^2 b_i^2/A)$, while the diagonal parity difference is $\nu^{-1}[e^{-(x-d_x)^2-(p-d_p)^2}-e^{-(x+d_x)^2-(p+d_p)^2}]/2$ ($d_x=\sqrt{2\eta}\,b_r/\sqrt A$, $d_p=\sqrt{2\eta}\,b_i/\sqrt B$). Applying Cauchy–Schwarz to two-mode antisymmetric coherent states $(|\sqrt2\,x,\sqrt2\,p\rangle-|-\sqrt2\,x,-\sqrt2\,p\rangle)/\sqrt2$ and $(|\sqrt2\,d_x,\sqrt2\,d_p\rangle-|-\sqrt2\,d_x,-\sqrt2\,d_p\rangle)/\sqrt2$ yields
$$
 \nu^2 v_z(x,p)^2\le \tfrac12\big(1-e^{-4(d_x^2+d_p^2)}\big)\big(1-e^{-2(x^2+p^2)}\big)
 \le \tfrac12\big(1-e^{-2(x^2+p^2)}\big),
$$
so $\mathbf v$ lies in the ellipsoid with semi-axes $(k_{\rm c},k_{\rm c},1/\sqrt2)/\nu$, giving
$$
 \mathcal B\le\frac{2}{\nu}\sqrt{k_{\rm c}^2+\max(k_{\rm c}^2,1/2)}
$$
alongside the cylinder bound with $k_{\rm c}$. Along $E=2g\sinh r=E_0$, $x(g)=e^{-2r(g)}$ increases with $g$, so $x(g)g^2/(\eta x(g)+\ell)$ is strictly increasing in $g$. On $[g_0,g_1]$, $h_{\rm c}\ge 2\ell[d_r^2 g_0^2/(\eta+\ell x_1)+x_0 d_i^2 g_0^2/(\eta x_0+\ell)]$ and $\nu\ge\nu(x_1)$. For the full analytic two-trajectory displacement $(d_r,d_i)=(47.4172,-114.4752)$ from `dati_F`, 1D bisection plus the same small-$g$ and large-$g$ tails certifies $\mathcal B<1.81$ at 5% loss and $\mathcal B<1.41$ at 10% loss for **all** $g>0$.

### The 50% loss row

For $\eta\le1/2$, mix the input mode with vacuum to form **two** outputs, each with amplitude transmission $\sqrt\eta$ from the input. For instance, first attenuate to $2\eta$, then split equally, correcting a fixed phase at one port. Both matter–single-output marginals are the desired state. This is an extension, without any assertion that the two outputs are independent. Measure one optical setting on each port. Their joint signs $(b_0,b_1)$ have a distribution independent of the chosen matter axis. Averaging the two conditional matter expectations $a_0,a_1\in[-1,1]$ recovers the original four correlations. Pointwise,
$$
 |a_0(b_0+b_1)+a_1(b_0-b_1)|\le |b_0+b_1|+|b_0-b_1|=2.
$$
Thus a target of 2.05 is excluded at 50% loss for any unconditional two-branch test of Section 3.5. This argument does not apply to the coincidence-conditioned statistic of Section 5.

## 6. Replaying the subdivisions

[feasibility.py](feasibility.py) builds working points and exclusion certificates for all three studies in Section 3.5, using a margin `PAD = 2e-8` below each target (including the thermal cutoff allowance for $E_{\mathcal N}$). These are double-precision numerical enclosures without directed rounding.

[threshold_covers.json](data/threshold_covers.json) stores all preorder binary trees under three keys:

* `abstract`: 2D trees in $(e^{-2r},b)$ for $E_{\mathcal N}$ and $(r,b)$ for CHSH on $0\le b\le b_-=0.998b_+$ (`g` bisects $b$, `r` bisects the squeezing coordinate, `.` is a leaf; 50% CHSH uses `extension`).
* `fixed_E0`: for each loss, 1D trees in $g$ on $(0,g_-]$ for $E_{\mathcal N}$ (`EN_fixed_E0`), 2D trees in $(u,g)\in[0,1]\times[0,g_-]$ for field-scaled $E\le E_0$ $E_{\mathcal N}$ (`EN_scaled_E_le_E0`, where `u` bisects $E/E_0$ and `g` bisects $g$), and 1D trees in $g$ for fixed-$E_0$ CHSH (`CHSH_fixed_E0`, covering $[g_{\rm lo},g_-]$ for $\ell\le5\%$ and $[g_{\rm lo},g_{\rm hi}]$ for sharp all-$g$ ceilings $<1.86, <1.26, <1.05$ at $\ell=10\%,30\%,50\%$).
* `scaled_CHSH`: 2D trees in $(r,g)\in[0,r_{\rm cut}]\times[0,g_-]$ for CHSH with $b=(2d_0/E_0)g^2\sinh r$ (`r` bisects $r$, `g` bisects $g$; 50% uses `extension`).
* `complex_fixed_E0_CHSH`: 1D trees in $g$ certifying $\mathcal B<1.81$ at 5% loss and $\mathcal B<1.41$ at 10% loss across all $g>0$ for the full complex two-trajectory displacement $b=g(d_r+id_i)$ along $E=E_0$.

For the four historical Round-1 couplings, `old_couplings_diagnostic` in [the main data](data/dati_squeezed_loss.json) retains the 863-leaf subdivisions under `upper_checks` on $0\le r\le4$. [verify_revision.py](verify_revision.py) independently replays all 9,021 boxes across these datasets, verifies every reported working point and cross-check, and (when `mpmath` is installed) certifies all 30 working points (16 CHSH, 14 $E_{\mathcal N}$), the $r=10.4$ ($10^{-6}$ loss) enclosure $[0.003827675761,0.003827675767]$, all 7 high-$r$ Gaussian intervals, and all 8,158 Section 3.5 exclusion boxes (6,980 CHSH in 30-digit `mpmath.iv` plus 1,178 $E_{\mathcal N}$ using directed-rounding nonnegative Gram construction and Higham/Weyl IEEE-754 trace-norm roundoff bounds).

# Mixed-state checks for the two-branch model

This appendix gives the derivations behind Sections 3.3 and 3.5. The Gaussian inequalities below are analytic. The tabulated threshold brackets use those inequalities and numerical matrix calculations in double precision. Their precision is conditional on the model and its fixed displacement calibration.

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

### Unsqueezed comparison in Section 3.5

When $r=0$, $T$ is the vacuum projector and $F$ projects onto the coherent state of amplitude $2\sqrt{\eta}\,b$. Only $H_-$ has a negative eigenvalue for $b>0$ and $\eta>0$. Put $u=b^2$, $k=e^{-2\ell u}$ and $c=e^{-4\eta u}$, the squared overlap with vacuum. Diagonalization in the span of these two states gives
$$
 y=\|H\|_1-1=\frac{\sqrt{(1+k)^2-4kc}-(1-k)}2,\qquad
 y^2+(1-k)y=k(1-c).
$$
The comparison column solves $\log_2(1+y)=0.10$ on $0\le b\le0.1$. This finds the first crossing. Indeed, for $0<u\le0.01$ and the tabulated $\ell\le1/2$,
$$
 (2y+1-k)\frac{dy}{du}=k[4\eta c-2\ell(y+1-c)]>0
$$
because $c\ge e^{-0.04}>0.96$ and $0\le y\le1$. The code also evaluates the thermal blocks directly at these crossings.

## 4. Excluding a range of couplings for log-negativity

In the scaled coordinates of Sec. 1 the norm of $H(\nu,w,h)$ is nonincreasing in $\nu$, nondecreasing in $w\ge0$, and nonincreasing in $h$. Each assertion follows from trace-norm contraction for Hermitian inputs.

* Increasing $\nu$ at fixed $w,h$ adds independent Gaussian momentum noise to each block.
* Reducing $w$ by a factor $u\in[0,1]$ mixes the optical mode on a beam splitter of amplitude transmission $u$ with a centered copy of the same Gaussian $T$. This preserves the covariance and scales both translated means.
* Increasing $h$ dephases the matter off-diagonal blocks.

At fixed $\ell$, $\nu,w,h$ are nondecreasing in $r\ge0$, as seen from Sec. 1. At fixed $r$, $w,h$ increase with $b$ and $\nu$ is independent of $b$. A box in $x=e^{-2r}\in[0,1]$ and $b=d_0g$ therefore admits an upper bound from a **single** evaluation at $(\nu_{\min},w_{\max},h_{\min})$, including the thermal cutoff error. Use
$$
 w=\frac{\sqrt{2\eta}\,b}{\sqrt{\eta x+\ell}}
 \left(1+\frac{1}{\eta+\ell x}\right)
$$
at the upper $b$ and lower $x$, including $x=0$ by continuity. This estimates the whole large-$r$ tail without assuming a finite optimal $r$. There is no assumption of joint monotonicity in $g$ or $r$.


## 5. Excluding a range of couplings for displaced-parity CHSH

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
Taking $p=q\tan(\pi/4-2qp)$ maximizes this expression on the first lobe. The pair supplies a **working setting**. The following upper bound allows unequal displacements anywhere in the complex plane.

Suppose $v_x^2+R(v_y^2+v_z^2)\le M/\nu^2$ for every setting, with $R\ge1$. Each $\mathbf v$ is then $D\mathbf u$ for some $\|\mathbf u\|\le1$, where $D=\sqrt M\,\operatorname{diag}(1,R^{-1/2},R^{-1/2})/\nu$. The CHSH objective is convex in each $\mathbf u$, so its maximum over the balls can be taken on both unit spheres. The sum and difference of two unit vectors are orthogonal, with lengths $2\cos\theta,2\sin\theta$ for some $\theta$. Cauchy–Schwarz and the two largest squared axes of $D$ then give
$$
 \mathcal B\le\frac2\nu\sqrt{M(1+1/R)}.
$$

To find a valid $M$ in a box, take $d\le d_+$, $q\le q_+$, $h\ge h_-$ and $\nu\ge\nu_-$ using the corner values (all four parameters are nondecreasing in $b,r$). The squared transverse components, weighted by $1,R$ and multiplied by $\nu^2$, are bounded by $e^{-2x^2}M_p$ where
$$
 M_p=e^{-2h_-}\sup_{p\ge0}e^{-2p^2}[1+(R-1)\sin^2(2q_+p)].
$$
For fixed phase, increasing $q$ reduces the required $p$. The first quarter-period suffices since later phases can only add damping for the same $\sin^2$. With $u=4q_+p$, the maximizing phase is zero if $2(R-1)q_+^2\le1$. Otherwise it is the unique root in $(0,\pi)$ of
$$
 (R-1)\left(2q_+^2\frac{\sin u}{u}-\sin^2(u/2)\right)=1,
$$
whose left side is strictly decreasing there.

For $d_+^2\le3/4$,
$$
 \sinh^2(2dx)\le4d^2x^2 e^{4d^2x^2/3}
 \le4d^2x^2 e^{x^2}\le 2d^2(e^{2x^2}-1).
$$
The first inequality follows from $\sinh z/z\le e^{z^2/6}$ by series comparison, using $(2j+1)!\ge6^j j!$. The last uses $\sinh(x^2)\ge x^2$. Consequently $\nu^2 Rv_z^2\le (1-e^{-2x^2})R\,2m e^{-2m}$ with $m=\min(d_+^2,1/2)$. Combining the two terms gives a valid
$$
 M=\max\{M_p,\ R\,2m e^{-2m}\}.
$$
The code starts from $R=\cot(2q_+p_*)$ at the symmetric setting and, when useful, decreases it to balance these terms. The inequality holds for every $R\ge1$. Independently, $\nu^2(v_x^2+v_y^2)\le1$ and $|\nu v_z|\le 1/2$ by the difference of two Gaussians. This gives $\mathcal B\le\sqrt{10}/\nu$ for all $d$, used also to bound the entire large-$r$ tail.

### The 50% loss row

For $\eta\le1/2$, mix the input mode with vacuum to form **two** outputs, each with amplitude transmission $\sqrt\eta$ from the input. For instance, first attenuate to $2\eta$, then split equally, correcting a fixed phase at one port. Both matter–single-output marginals are the desired state. This is an extension, without any assertion that the two outputs are independent. Measure one optical setting on each port. Their joint signs $(b_0,b_1)$ have a distribution independent of the chosen matter axis. Averaging the two conditional matter expectations $a_0,a_1\in[-1,1]$ recovers the original four correlations. Pointwise,
$$
 |a_0(b_0+b_1)+a_1(b_0-b_1)|\le |b_0+b_1|+|b_0-b_1|=2.
$$
Thus a target of 2.05 is excluded at 50% loss for the unconditional test of Section 3.5. This argument does not apply to the coincidence-conditioned statistic of Section 5.

## 6. Replaying the subdivisions

[feasibility.py](feasibility.py) searches for a working point $g_+$ and separately tests the entire range $0\le b\le d_0 g_-$, with $g_-=0.998g_+$. Each successful leaf has an upper value at least $2\times10^{-8}$ below the target, including the explicit thermal cutoff allowance for $E_{\mathcal N}$. The parity tail uses $\sqrt{10}/\nu$ at a cutoff chosen $10^{-5}$ below the target. These are checks with roundoff margins, without directed rounding.

[threshold_covers.json](data/threshold_covers.json) gives one tree per loss and target. The root covers the full amplitude interval and the stored squeezing domain. The latter uses $e^{-2r}$ for log-negativity and $r$ for CHSH. Read the tree in preorder. A `g` bisects the amplitude at its midpoint and an `r` bisects the squeezing coordinate. Visit the lower half first. A dot marks a leaf. The 50% CHSH entry uses the preceding analytic proof. [verify_revision.py](verify_revision.py) checks the bounds and attained values from the saved data. Running `python3 dati_squeezed_loss.py` also rebuilds the subdivisions from scratch.


For the four earlier couplings, `old_couplings_diagnostic` in [the main data](data/dati_squeezed_loss.json) contains the same subdivision information under `upper_checks`. The domain is $0\le r\le4$ and the tested upper limit is the attained value plus $2\times10^{-5}$. The checker reconstructs the achieved values at the stored $r$ and independently checks all 863 leaves for these four comparisons.

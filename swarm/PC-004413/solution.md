# PC-004413 · A conditional quartic vibrational spectrum in the KHGPS glass

## Result and scope

**Partial result.** For the diagonal-controlled full replica-symmetry-broken (fRSB) phase with shifted stiffnesses of both signs, **we assume $\Lambda>0$**. Here $\Lambda=1-J^2\int_0^\infty p_a(a)a^{-2}\,da$ is the difference between marginality and the regular contribution of the local curvatures. We also assume that the double-well layer carries this entire difference in the limit (§2). The definition alone gives no strict lower bound. A [separate calculation](marginality_bound.md) gives sufficient conditions for strict positivity using additional regularity of the forward diffusion and a lower bound on one scaled region.

Write $B=1/T$ for inverse temperature and $b=\beta_{\rm exp}$ for the decay exponent of the Parisi diffusion coefficient $D_P$. For
$$
D_P(y)\sim C y^{-b},\qquad C>0,\qquad \boxed{5/2<b<3},
$$
the **conditional** balance in §4 selects $b=13/5$. It uses an unproved bound on the local magnetization slope and assumptions about matching and concentration of the double-well contribution. It does not settle $b=5/2$.

The spectral implication can be stated separately. Under the equilibrium cavity and Pastur description, if the two field densities sampled in §3 approach the same finite $P_0=P(\infty,0;0)>0$ with integrable domination, and if $\Lambda>0$, then
$$
\boxed{D(\omega)=\frac{4\sqrt{3}\,P_m(0)P_0}{\Lambda^{5/2}}\,\omega^4+o(\omega^4).}
$$
The power is independent of $\alpha\ge0$ under these hypotheses. All three factors $P_m(0), P_0,\Lambda$ can depend on the stiffness distribution. The scaling argument addresses why this field limit might hold in the interacting model. It does not establish all the hypotheses.

**Numerical status.** The archived calculations through $B=1000$ do **not** confirm $b=13/5$. For $\alpha=0$ and $J=0.40,0.55$, respectively, $P(B,0;0)$ has not saturated. It falls from $0.3141$ to $0.2139$ and from $0.1108$ to $0.0786$ between $B=300$ and $1000$. At $1000$ the fits give $p_{\rm fit}=1.454,1.527$ versus $p=b-1=1.600$. The corresponding $C_{\rm num}/C_{\rm pred}$ ratios **increase** from $0.96$ to $1.37$ and from $1.32$ to $1.68$. Both end farther from unity (§5).

## 1. The interacting model and the open question

For $h>0$ the energy is
$$
H(x)=\sum_i\left(\frac{x_i^4}{24}+\frac{\kappa_i x_i^2}{2}-h x_i\right)+\sum_{i<j}J_{ij}x_ix_j .
$$
The $J_{ij}$ for $i<j$ are independent centered Gaussians of variance $J^2/N$, with $J_{ji}=J_{ij}$ and $J_{ii}=0$. The independent stiffnesses have density
$$
P_\kappa(k)=\frac{(\alpha+1)(k-\kappa_m)^\alpha}{(\kappa_M-\kappa_m)^{\alpha+1}},
\quad \kappa_m\le k\le\kappa_M,\qquad 0<\kappa_m<\kappa_M,\quad \alpha\ge0.
$$
At the ground state the Hessian has entries $M_{ij}=J_{ij}+\delta_{ij}(\kappa_i+(x_i^*)^2/2)$ and $D(\omega)=2\omega\rho_M(\omega^2)$ for unit masses. Work at fixed parameters inside the phase entered through the diagonal-controlled transition. With $\chi$ the zero-temperature fRSB susceptibility, put
$$
m=\kappa-J^2\chi,\qquad m_m=\kappa_m-J^2\chi<0<m_M=\kappa_M-J^2\chi .
$$
Thus $P_m(m)=P_\kappa(m+J^2\chi)$ is continuous near zero, with
$$
P_m(0)=\frac{(\alpha+1)(J^2\chi-\kappa_m)^\alpha}{(\kappa_M-\kappa_m)^{\alpha+1}}>0.
$$
This observation fixes the stiffness factor. It leaves undetermined the distribution of the effective field at those stiffnesses and the contribution of the narrow double-well region to marginality.

[Folena and Urbani, Eqs. (8)–(13) and p. 4](https://arxiv.org/pdf/2106.16221) formulate the fRSB description and discuss a quartic law assuming a positive critical field density. [Pettinari, Lerner and Düring, Eqs. (23)–(24), §III and Appendix A](https://arxiv.org/pdf/2611.27564) distinguish the transition-line law from the glassy regime and analyze a simplified model for the crossover. [Suda, Lerner and Bouchbinder](https://arxiv.org/abs/2607.23603) study a nonequilibrium quench. Here the target is the equilibrium, interacting, zero-temperature limit inside the glass. The remaining question is how the coupled field distribution behaves as the shifted stiffness approaches zero from both sides.

## 2. Marginality and the positive-share assumption

### 2.1 Equations used

Take as input a regular equilibrium fRSB solution in the zero-temperature coordinate $y=Bx$ for Parisi coordinate $x\in[0,1]$. Denote the limiting overlap by $Q(y)$ and let $D_P=J^2 Q'/2$. Write $\langle F\rangle_y=\int P_m(m)\,dm\int P(y,u;m)F(y,u;m)\,du$, where $P$ is the conditional density of the field $u$. With $\mu=f_u$, use
$$
\begin{aligned}
 f_y&=-D_P(f_{uu}+y f_u^2),\\
 \mu_y&=-D_P(\mu_{uu}+2y\mu\mu_u),\\
 P_y&=D_P[P_{uu}-2y(\mu P)_u],\qquad Q(y)=\langle \mu^2\rangle_y .
\end{aligned}
$$
The coefficient $2y$ in the magnetization equation follows by differentiation of $y f_u^2$. This fixes our convention even where the printed Eq. (9) of [Folena and Urbani](https://arxiv.org/pdf/2106.16221) differs. It agrees with the drift in their Eq. (8). Start $P$ at the Gaussian with mean $h$ and variance $J^2Q(0)>0$. At $y=\infty$, $\mu$ is the global minimizer $x^*(u,m)$ of $x^4/24+mx^2/2-ux$. For $m<0$, it jumps between $-x_0$ and $x_0$ at $u=0$, with $x_0=\sqrt{-6m}$.

For smooth finite-$y$ solutions with the requisite decay, integration by parts gives
$$
\frac{d}{dy}\langle F\rangle_y
=\left\langle F_y+D_P(F_{uu}+2y\mu F_u)\right\rangle_y .
$$
Taking $F=\mu^2$ gives $Q'=2D_P\langle\mu_u^2\rangle_y$. On the active band $D_P>0$, assumed to extend to large $y$ in the scaling argument, this implies
$$
\Delta(y)=J^2\langle\mu_u^2\rangle_y=1 .
$$
Taking $F=\mu_u^2$ gives
$$
\Delta'(y)=2J^2D_P\langle\mu_{uu}^2-2y\mu_u^3\rangle_y=0 .
$$
This derivative identity holds for the **sum**. It does not set the derivative of a restricted integral over a moving double-well region to zero.

### 2.2 What is assumed about $\Lambda$

Let $P_\infty(u;m)=P(\infty,u;m)$ and $a=m+x^*(u,m)^2/2$ (the shifted curvature $\tilde a$). Write $p_a$ for its density under $P_m P_\infty$. Away from the jump and the zero-curvature point, $\partial_u x^*=1/a$. Define
$$
\Delta_{\rm bulk}=J^2\int_0^\infty \frac{p_a(a)}{a^2}\,da,\qquad
\Lambda=1-\Delta_{\rm bulk}.
$$
If $P\to P_\infty$ and $\mu_u\to1/a$ almost everywhere off the jump, Fatou's lemma gives $\Delta_{\rm bulk}\le\liminf_y\Delta(y)=1$. The integral is positive for $J>0$, so this shows only $0\le\Lambda<1$. Even a jump in $x^*$ for every $m<0$ does not specify how much density is left where the slope grows. For example, at fixed $m<0$ a slope of order $y$ over width $1/y$ contributes order $y$ times the typical field density in that width. A density $o(1/y)$ there would give a vanishing contribution at this $m$.

We make two additional hypotheses.

1. **Strict positivity.** Assume $\boxed{\Lambda>0}$. The spectral expansion in §3 and the lower-exponent exclusion in Step 2b both use it.
2. **Decomposition.** For a shrinking layer around the double-well jump, assume its complement contributes $\Delta_{\rm bulk}+o(1)$, including the regular parts of both signs of $m$. Thus $\lim_{y\to\infty}\Delta_{\rm DW}(y)=\Lambda$. Step 2a specifies the further localization needed to evaluate this limit in scaled variables. An additional contribution from another shrinking region would invalidate that identification.

We also use $\chi=\int p_a(a)a^{-1}\,da$, the regular susceptibility entering the Hessian relation. This requires that the rounded jump carry no limiting weight in the **first** moment of $\mu_u$. For a layer of probability tending to zero this follows by Cauchy–Schwarz from $\langle\mu_u^2\rangle_y=1/J^2$. A finite contribution to the second moment remains possible. The passage from the interacting equilibrium problem to these limiting cavity equations is an input throughout.

## 3. From the field density to the spectral edge

### 3.1 Curvature change of variables

On the stable global branch, $u=mx+x^3/6$, $x=\pm\sqrt{2(a-m)}$ and $|du/da|=a/\sqrt{2(a-m)}$. For $m<0$ the ground-state choice requires $x^2\ge-6m$, i.e. $m\ge-a/2$. Together with $m\le a$, this gives the following formula after putting $m=\xi a$ and extending $P_m$ by zero off its support.
$$
\begin{aligned}
\widehat u(\xi)&=\frac{\sqrt{2}}{3}\sqrt{1-\xi}\,(1+2\xi),\\
p_a(a)&=\frac{a^{3/2}}{\sqrt{2}}\int_{-1/2}^1
 \frac{P_m(\xi a)}{\sqrt{1-\xi}}
 \sum_{\pm}P_\infty\big(\pm a^{3/2}\widehat u(\xi);\xi a\big)\,d\xi .
\end{aligned}
$$
The sum is needed because $h>0$ need not give an even field density. Setting $t=\sqrt{1-\xi}$ removes the integrable endpoint singularity.

The required **field limit** is
$$
P_\infty\big(\pm a^{3/2}\widehat u(\xi);\xi a\big)\longrightarrow
P_0\in(0,\infty)
\quad\text{for a.e. }-1/2<\xi<1,\quad a\downarrow0,
$$
with a common integrable bound in the measure $d\xi/\sqrt{1-\xi}$. A value at the single point $(u,m)=(0,0)$ by itself is insufficient. In particular, the limit can coexist with $P_\infty(0;m)=0$ at each fixed $m<0$. Section 4 discusses what justifies and what remains assumed about this limit.

Dominated convergence and $\sqrt{2}\int_{-1/2}^1(1-\xi)^{-1/2}\,d\xi=2\sqrt{3}$ give
$$
p_a(a)\sim A_d a^{3/2},\qquad A_d=2\sqrt{3}\,P_m(0)P_0 .
$$
At the diagonal-controlled transition $m_m=0$ only $0\le\xi\le1$ contributes and $P_m(\xi a)$ supplies the additional factor $a^\alpha\xi^\alpha$. With regular, nonvanishing fields there the curvature power becomes $3/2+\alpha$. This difference comes from the lower edge of the stiffness support.

### 3.2 Why the prefactor needs $\Lambda>0$

Use the Pastur relation for the limiting ground-state resolvent $g(z)=\lim N^{-1}{\rm Tr}\,(z-M)^{-1}$, with $\operatorname{Im}z>0$ and $g(0)=-\chi$. This is a mean-field input for a Hessian whose diagonal depends on the disorder. It does not follow merely by declaring the diagonal independent of the couplings. Since the physical diagonal is $a+J^2\chi$, put
$$
w=z-J^2(g+\chi),\qquad g=\int_0^\infty\frac{p_a(a)}{w-a}\,da,\qquad
z=w\left[1+J^2\int_0^\infty\frac{p_a(a)}{a(w-a)}\,da\right].
$$
The inverse-square spectral moment illustrates the significance of the assumption. For real $z<0$ the ground-state spectrum is nonnegative, $g(z)>g(0)$ and $w<0$. The two resolvent representations give, as $z\uparrow0$,
$$
\frac{z}{w}\to\Lambda,\qquad
\frac{w}{z}=1+J^2\int_0^\infty\frac{\rho_M(\lambda)}{\lambda(\lambda-z)}\,d\lambda
\to 1+J^2\int_0^\infty\frac{\rho_M(\lambda)}{\lambda^2}\,d\lambda .
$$
The first limit follows by domination with $p_a/a^2$ and the second by monotone convergence. Thus the reciprocal formula for $\Lambda$ permits zero when the spectral moment is infinite. Finiteness of that moment would suffice for positivity, but we have no independent estimate of it here.

On the spectral boundary $w=r+iv$ at $z=\lambda+i0^+$, $\rho_M(\lambda)=v/(\pi J^2)$.

For clarity, let $p_a(a)\sim A_d a^\nu$ with $A_d>0$, $\nu>1$. For each sufficiently small $r>0$ the condition $\operatorname{Im}z=0$, $v>0$, is
$$
\frac{1}{J^2}=\int_0^\infty \frac{p_a(a)}{(a-r)^2+v^2}\,da .
$$
There is a unique such $v=v(r)$ since the right side decreases continuously from infinity to zero. If $v/r$ stayed bounded below on a subsequence as $r\downarrow0$, the integrand would be bounded by a constant times $p_a(a)/a^2$. By dominated convergence on a further subsequence on which $v$ has a limit in $[0,\infty]$, the integral would have limit at most $(1-\Lambda)/J^2$, a contradiction for **$\Lambda>0$**. Hence $v=o(r)$.

Outside $[r/2,3r/2]$ the integral tends to $(1-\Lambda)/J^2$ by domination. Inside that interval, substituting $a=r+vt$ gives $(\pi A_d+o(1))r^\nu/v$ by domination with a multiple of $1/(1+t^2)$. Thus
$$
v\sim\frac{\pi J^2 A_d}{\Lambda}\,r^\nu .
$$
In the equation for $z/w$ the same inner interval contributes $O(r^{\nu-1}[1+\log(r/v)])=o(1)$, and the rest gives $z/w\to\Lambda$. Consequently $\lambda\sim\Lambda r$.

This parametrization follows the physical boundary. Indeed $\operatorname{Re}(dz/dw)=2J^2v^2\int p_a(a)|w-a|^{-4}\,da>0$ on it, using the imaginary-part equation. Hence $d\lambda/dr=|dz/dw|^2/\operatorname{Re}(dz/dw)>0$, with a local inverse continuing to $\operatorname{Im}z>0$. There the upper-half-plane solution is unique. Two distinct such solutions $w_i$ would require $1=J^2\int p_a(a)/[(w_1-a)(w_2-a)]\,da$, impossible by Cauchy–Schwarz since each $J^2\int p_a(a)/|w_i-a|^2\,da<1$ by $\operatorname{Im}z>0$.

It follows that
$$
\rho_M(\lambda)\sim\frac{A_d}{\Lambda^{\nu+1}}\lambda^\nu,\qquad
D(\omega)\sim\frac{2A_d}{\Lambda^{\nu+1}}\omega^{2\nu+1}.
$$
For $\nu=3/2$ this is the stated quartic law. For $\nu=3/2+\alpha$ it recovers the transition-line power $4+2\alpha$ away from the meeting point. The transition-line check uses the spectral condition $\Lambda>0$ alone, without the fRSB decomposition of §2.2. At $\Lambda=0$ the positive difference in the integral and the linear term in the map to $\lambda$ are both lost. The argument makes no prediction there.

## 4. Conditional large-$y$ analysis

### Step 1. A separate check of the $b=3$ similarity ansatz

This check concerns SK/Pankov scaling and is separate from the selection argument on $5/2<b<3$. Suppose $D_P\sim C/y^3$ and, for fixed small negative $m$, the normalized jump profile $\mu/x_0$ tends locally with its field derivative in the variable $t=yu/\sqrt C$ to the odd increasing similarity solution $H(t)$, where $\xi=\sqrt C\,x_0$ and
$$
H''+(t+2\xi H)H'=0,\qquad H(\pm\infty)=\pm1 .
$$
Such convergence is an additional hypothesis. The limiting field equation for a mode $y^{-\lambda}\Phi(t)$ gives the Sturm–Liouville problem
$$
-W^{-1}(W\Phi')'+2\xi H'\Phi=\lambda\Phi,\qquad W=H'\propto
\exp\!\left[-\int_0^t (v+2\xi H(v))\,dv\right].
$$
Conjugation by $\sqrt W$ gives potential $(t+2\xi H)^2/4-1/2+\xi H'$. At $\xi=0$ this is a shifted harmonic oscillator with lowest eigenvalue zero. The linear perturbation has ground-state expectation $\mathbb E[Z H_0(Z)+H_0'(Z)]=2/\sqrt\pi$ for $Z$ standard normal and $H_0(t)=\operatorname{erf}(t/\sqrt{2})$. The small eigenvalue suggests slow depletion near a weak jump.

One can see the conflict with marginality under the stated similarity hypothesis without estimating the excitation of this mode uniformly in $m$. Set $\tau=\log y$, $d=y^3D_P/C\to1$, and write $U(\tau,t)=\mu/x_0$ and $\widehat P(\tau,t)=P(y,u;m)$. Then
$$
\partial_\tau\widehat P=L_\tau\widehat P,\qquad
L_\tau=d\,\partial_{tt}-(t+2\xi d U)\partial_t-2\xi d U_t .
$$
Assume the finite-$y$ magnetization is odd and increasing, as in the convex local free energy, and the field density positive. On $[-R,R]$ let $\phi(t)=\cos(\pi t/(2R))$. The drift term in $L_\tau\phi$ is nonnegative. The limiting $\sup H'$ stays bounded as $\xi\downarrow0$, since
$1=\int_0^\infty H'(t)\,dt\ge H'(0)\int_0^\infty e^{-t^2/2-2\xi t}\,dt$.
Choose $R$ large, then $\xi$ small. By the assumed local convergence, eventually
$$
L_\tau\phi\ge-d\big[(\pi/(2R))^2+2\xi\sup_{[-R,R]}U_t\big]\phi\ge-\eta\phi
\qquad\text{with }\eta<1 .
$$
The comparison principle, starting at a finite $\tau$ with a sufficiently small positive multiple of $\phi$ and using $\phi(\pm R)=0$, gives $\widehat P\ge c(m)y^{-\eta}\phi$. Since $\mu_u=y x_0 U_t/\sqrt C$ and $du=\sqrt C\,dt/y$, the contribution at this fixed $m$ is bounded below by a positive multiple of $y^{1-\eta}$ for large $y$. If the similarity hypothesis holds for a positive-measure set of such $m$, Fatou's lemma contradicts $\Delta=1$. This rules out that similarity scenario. A tail $D_P\sim C/y^3$ alone has not been shown here to imply the hypothesis.

### Step 2a. Double-well scaling and the mass it must capture

Now suppose $D_P(y)\sim C y^{-b}$, **$5/2<b<3$**, and put $\alpha_s=3-b\in(0,1/2)$. The symbol $\alpha_s$ is unrelated to the disorder exponent $\alpha$. For $m<0$ use
$$
s=C x_0^2 y^{\alpha_s}=6C(-m)y^{\alpha_s},\qquad z=yx_0u .
$$
Here $s\sim x_0^2 y^3D_P(y)$. Using the displayed *definition* of $s$ avoids differentiating a power-law equivalent. For $s$ of order one, the field width is $1/(y x_0)$. Relative to the scale $|m|^{3/2}$ for a substantial change of the individual wells, the ratio is of order $(y|m|^2)^{-1}\asymp y^{2\alpha_s-1}\to0$.

This motivates the following **matching hypotheses**. On compact $s$ intervals bounded away from zero and bounded $z$, assume the leading profiles are
$$
\mu/x_0\longrightarrow M(s,z),\qquad
\mu_u/(yx_0^2)\longrightarrow M_z(s,z),\qquad
P(y,u;m)\longrightarrow P_0 F(s,z)
$$
in these variables, locally uniformly, with $0<P_0<\infty$ as discussed in Step 2b. With sufficient derivative control to take leading terms, $y\partial_y$ at fixed $m,u$ acts as $\alpha_s s\partial_s+z\partial_z$ on the profiles. The reduced equations are
$$
\begin{aligned}
\alpha_s s M_s+zM_z&=-s(M_{zz}+2MM_z),\\
\alpha_s s F_s+zF_z&=s(F_{zz}-2(MF)_z).
\end{aligned}
$$
The boundary data used for the reduced calculation are $M(s,\pm\infty)=\pm1$, $M(\infty,z)=\tanh z$, $F(0,z)=1$ and $F(s,\pm\infty)=1$. This normalization of the inner density by the outer value $P_0$ requires control of the overlap of the two descriptions.

For $R>1$ write $\Delta_R(y)$ for the integral defining $\Delta(y)$ restricted to $m<0$, $R^{-1}<s<R$, $|z|<R$. Then
$$
\begin{aligned}
\mathcal I_R &=\int_{1/R}^{R} s^{3/2}\,ds\int_{-R}^{R}F M_z^2\,dz,\\
\Delta_R(y)&=\frac{J^2P_m(0)P_0}{6 C^{5/2}}\,
y^{(5b-13)/2}\,[\mathcal I_R+o(1)]\qquad (R\text{ fixed}).
\end{aligned}
$$
Indeed $|dm|=ds/(6C y^{\alpha_s})$, $du=dz/(y x_0)$, and the squared slope contributes $y^2x_0^4 M_z^2$. Together they give $y^{1-5\alpha_s/2}s^{3/2}/(6C^{5/2})$.

Assume $0<\mathcal I(\alpha_s)=\lim_{R\to\infty}\mathcal I_R<\infty$. To use the decomposition of §2.2 we need the scaled boxes to exhaust the limiting double-well contribution. Precisely, assume
$$
\lim_{R\to\infty}\limsup_{y\to\infty}
\left|\,\Delta(y)-\Delta_R(y)-\Delta_{\rm bulk}\,\right|=0 .
$$
This rules out a remaining contribution at large or small $s$, large $|z|$ or another shrinking scale beyond the regular bulk. Local profile convergence by itself does not justify this step. The fixed-$R$ calculation makes explicit where this extra assumption is needed.

### Step 2b. The slope bound and selection within $5/2<b<3$

**The positive-stiffness side.** Define $\sigma(y)^2=2\int_y^\infty D_P(s)\,ds\sim 2C y^{1-b}/(b-1)$. For $m\ge0$, $u\ne0$, put $t=|x^*|/(6|u|)^{1/3}\in(0,1]$. The cubic equation gives
$$
\frac{a}{(6|u|)^{2/3}}=\frac{1+2t^3}{6t}\ge 2^{-4/3},
\qquad
0<\partial_u x^*\le(2/3)^{2/3}|u|^{-2/3}.
$$
At field scale $\sigma$ the ratio of nonlinear transport to heat diffusion suggested by this cubic scaling is $y\sigma^{4/3}\asymp y^{(5-2b)/3}$. Its decay for $b>5/2$ motivates the **slope assumption** below. We assume, for $m\ge0$ near zero, all $u$ and sufficiently large $y$, that
$$
0\le \mu_u(y,u;m)\le C_1(u^2+\sigma(y)^2)^{-1/3}\le C_1\sigma(y)^{-2/3}.
$$

[The field estimates](field_bounds.md) derive this bound under additional concavity, growth and regularity hypotheses. We use the bound as an input here.

Take finite $y_0$ in the range of the bound. Assume $P(y_0,\cdot\,;\cdot)$ is bounded, continuous and strictly positive, and $\mu,\mu_u$ are continuous in $u,m$ at finite $y$. Use reverse time $r=\sigma(s)^2/2$, writing $s=s(r)$, $r_y=\sigma(y)^2/2$. Starting at $X_{r_y}=u$, set
$$
dX_r=-2s(r)\mu(s(r),X_r;m)\,dr+\sqrt2\,dW_r .
$$
The backward Feynman–Kac formula for the field equation is
$$
P(y,u;m)=\mathbb E\left[
P(y_0,X_{r_{y_0}};m)\exp\left(-\int_{r_y}^{r_{y_0}}2s(r)\mu_u(s(r),X_r;m)\,dr\right)
\right].
$$
The exponent in absolute value and the time integral of the Lipschitz constant of the drift are bounded by
$$
K(y_0)=2C_1\int_{y_0}^\infty sD_P(s)\sigma(s)^{-2/3}\,ds
\asymp\int_{y_0}^\infty s^{(2-2b)/3}\,ds
\asymp y_0^{(5-2b)/3}<\infty .
$$
Since $\mu(s,0;m)=0$, the integrable Lipschitz bound also controls drift growth. To extend the process to $r=0$, couple the solutions with the same Brownian path. Continuity of its increments and Grönwall's inequality give convergence of the paths as $r_y\downarrow0$ and $(u,m)\to(0,0)$ with $m\ge0$. For parameter variations the drift difference along the limiting path tends to zero in time integral by the same bound and finite-$s$ continuity. Dominated convergence then applies to the potential integral and the expectation. Its limit is finite and strictly positive since the weight is at least $e^{-K(y_0)}$ and the finite-$y_0$ density is positive. This gives $P_0>0$ and continuity from $m\ge0$ **conditional on the bound and regularity**.

**The balance.** With the inner matching of Step 2a, $P_0$ is finite and positive. The power $1-5\alpha_s/2=(5b-13)/2$ then determines what happens to $\Delta_R$ at fixed $R$.

* For $5/2<b<13/5$, $\Delta_R(y)$ tends to zero for each fixed $R$. Exhaustion would give $\Lambda=0$, contradicting the **assumed $\Lambda>0$**. If the regular part could saturate marginality, this inference would fail.
* For $13/5<b<3$, choose a fixed $R$ with $\mathcal I_R>0$. Its contribution would diverge, contradicting $0\le\Delta_R(y)\le\Delta(y)=1$. This step needs neither a positive remainder nor the large-$R$ exhaustion.
* At $b=13/5$ the exponent vanishes. Taking $y\to\infty$ first and then $R\to\infty$ gives
$$
\Lambda=\frac{J^2P_m(0)P_0\,\mathcal I(2/5)}{6C^{5/2}},
\qquad
C=\left(\frac{J^2P_m(0)P_0\,\mathcal I(2/5)}{6\Lambda}\right)^{2/5}.
$$

This selects the only candidate **within the stated interval and hypotheses**. Existence of a self-consistent solution with this balance remains open.

**An alternative bound from marginality.** Under extra regularity and terminal convergence hypotheses on the forward diffusion, [the marginality estimate](marginality_bound.md) gives, without assuming positivity,
$$
\Delta_R(y)\le \Lambda+O_R\big(y^{(1-b)/6}\big).
$$
It compares the finite-$y$ slope with the conditional mean of the terminal inverse curvature. A bound on the conditional variance controls how much regular weight can be lost. If one fixed box has the nonzero leading coefficient of Step 2a, its power exceeds the error power by $4(2b-5)/3$. Thus for $5/2<b<13/5$ the upper bound with $\Lambda=0$ would be violated for all sufficiently large $y$. Part 4 of the note gives a sufficient lower bound on the box contribution under further finite-time positivity and regularity assumptions. This is an alternative route to strict positivity of $\Lambda$ under the extra hypotheses. Identifying the limit with the scaled layer still requires exhaustion. We have not justified those inputs for the interacting ground state.

**Why the endpoint is left open.** At $b=5/2$ the double-well scale $|m|\asymp y^{-1/2}$ coincides with the near-critical scale $\sigma^{2/3}$ and $|u|\asymp y^{-3/4}$ is of order $|m|^{3/2}$. The frozen-well reduction in Step 2a loses its separation of scales. For example, at the critical scaling $\mu=O(y^{-1/4})$ with a smooth scaled profile, $dm\,du\,\mu_u^2$ scales as $y^{-1/2-3/4+1}=y^{-1/4}$, the same power as the formal double-well expression before weighting by the field density. Also the integral used for $K$ becomes logarithmic. We do not extrapolate this balance to $b=5/2$ or below.

### Step 2c. Matching on the negative-stiffness side

For $b=13/5$ and $m<0$ the scale $s=1$ occurs at $y_{\rm DW}=(6C|m|)^{-5/2}$. The remaining diffusion width and the drift displacement estimated with $|\mu|$ of order $x_0$ are
$$
\sigma(y_{\rm DW})\asymp |m|^2,\qquad
2x_0\int_{y_{\rm DW}}^\infty y D_P(y)\,dy\asymp |m|^{1/2}y_{\rm DW}^{-3/5}\asymp |m|^2 .
$$
For fixed $\xi\in(-1/2,0)$, $m=\xi a$ and $|u|=a^{3/2}\widehat u(\xi)$ are therefore outside this estimated width as $a\to0$. Near $\xi=-1/2$ the two scales become comparable within $O(a^{1/2})$ in $\xi$, of vanishing weight for a bounded density.

This comparison explains how a depleted density at $u=0$, $m<0$ could coexist with the field limit in §3.1. It does not control the density prepared **before** $y_{\rm DW}$. We still assume the outer density tends to $P_0$ on the negative-$m$ paths in §3.1. Bounded domination follows, for example, for regular solutions with $\mu_u\ge0$ for all $m$ and sufficient decay, by the maximum principle for $P$ with nonpositive zeroth-order coefficient $-2yD_P\mu_u$.

For an explicit sufficient set of estimates see [the field estimates, part 3](field_bounds.md). Under the additional shape and growth hypotheses there, one can split at $y_*=|m|^{-2}$, control the density up to $y_*$ by the reverse diffusion, and control the probability of leaving the field interval after $y_*$. We have not established those hypotheses for the coupled ground-state solution.

At the selected exponent the tail bound in Step 2b is of order $y^{-1/15}$. It bounds a term in the representation. It does not determine a correction factor to $P$ or $D(\omega)$, or a temperature at which saturation must occur.

### Step 2d. What the reduced calculation checks

The derivative identity provides a consistency test. Write $I(s)=\int F M_z^2\,dz$ and $K_s=\int F(M_{zz}^2-2M_z^3)\,dz$. For smooth profiles with vanishing integration-by-parts boundary terms, differentiate $I$ and substitute the two reduced equations. Transport by $z$ yields $-I$ and the diffusion and nonlinear terms give $2sK_s$, so
$$
\alpha_s s I'=-I+2sK_s .
$$
Multiplication by $s^{3/2}$ and integration, assuming convergence and $s^{5/2}I(s)\to0$ at both ends, give
$$
\mathcal J=\int_0^\infty s^{5/2}K_s\,ds
=\frac{2-5\alpha_s}{4}\,\mathcal I .
$$
In particular $\mathcal J=0$ for $\alpha_s=2/5$ follows from the reduced equations with these boundary conditions. It supplies no independent evidence for exponent selection or a positive share.

`theory_checks.py` solves the reduced equations on $10^{-4}\le s\le20$ with a logarithmic $s$ grid, first-order upwind transport for $M$, and a flux discretization for $F$. The last column is the sampled maximum location of $s^{5/2}I(s)$, the weight per $\log(-m)$. The three $b=13/5$ runs in `data/exact_theory_checks.json` give the following estimates.

| $n_s$ | $n_z$ | $z_{\max}$ | $\mathcal I$ | $\mathcal J$ | $s_{\rm peak}$ |
|---:|---:|---:|---:|---:|---:|
| 240 | 321 | 100 | 0.012247 | −0.000722 | 0.3786 |
| 480 | 481 | 160 | 0.011672 | −0.000418 | 0.3691 |
| 800 | 641 | 220 | 0.011432 | −0.000292 | 0.3672 |

Both the grid and the cutoff vary in these runs, and the estimates still change under refinement. These runs assume the inner equations and their boundary data. The additional sweep in the JSON evaluates the same reduced equations even at $\alpha_s\ge1/2$, where Step 2a gives no reduction of the interacting problem.

## 5. Finite-temperature diagnostics

### 5.1 Conventions and provenance

In this section $B$ is inverse temperature (the code's `beta`). Denote the endpoint density by $P_B=P(B,0;0)$ (the code's `P0`). This finite-$B$ quantity must be distinguished from the limiting $P_0$. In a power-law regime the relationship for the overlap rate is
$$
\frac{dQ}{d\log y}=\frac{2yD_P(y)}{J^2}\sim\frac{2C}{J^2}y^{-p},\qquad p=b-1 .
$$
The test value for the log-rate fit is therefore $p=8/5=1.600$. On the positive $y$ grid, `khgps_solver.py` forms $r_i=\Delta Q_i/\Delta\log y_i$ at geometric midpoints $\bar y_i$. It estimates $p_{\rm fit}$ as minus the unweighted slope of $\log r_i$ against $\log\bar y_i$ on $4\le\bar y_i\le0.30B$ with $r_i>10^{-12}$. The amplitude comparison uses
$$
 C_{\rm num}=\frac{J^2}{2}\operatorname{median}_i\big[\bar y_i^{1.6}r_i\big],\qquad
 C_{\rm pred}=\left[\frac{J^2P_m(0)P_B\,(0.01143)}{6\Lambda_B}\right]^{2/5}.
$$
Here $P_m(0)$ is evaluated with the run's susceptibility, $\Lambda_B$ is its finite-temperature Pastur estimate (`Lam_pastur`), and $0.01143$ is the rounded finest $\mathcal I$ from Step 2d, kept for comparison with the posted table. These are finite-$B$ substitutions into the asymptotic formula. The stored field `C_pred` in `data/all_runs_summary.json` used `Lam_quad`, a separate direct quadrature estimate. It is nonpositive in seven of the ten summaries, including both $B=300$ rows at $\alpha=0$. Those seven entries store zero for `C_pred`. Dividing by that stored field would give a different or undefined ratio. `review_checks.py` recomputes the displayed predictions and ratios from unrounded run summaries, then rounds the results.

The fitted power is free in the regression. The proposed value $1.6$ already enters the amplitude statistic and the solver’s default initial rate $0.25(\bar y_i/0.8)^{-1.6}$. The fit window changes with $B$. Thus agreement of amplitudes would have limited force as an independent exponent test. Likewise, a smooth finite-temperature density inserted in the zero-temperature curvature formula can give a quartic edge at fixed $B$. This order of limits does not test the ground-state exponent.

### 5.2 Posted runs and the two series reaching $B=1000$

The archive supplies $p_{\rm fit}$ and $C_{\rm num}$ as historical inputs. We reconstruct the reported comparisons from those summaries, which omit the original node profiles. Section 5.3 provides a separate check with the underlying increments saved. All rows use $h=0.20$, $\kappa_m=0.1$ and $\kappa_M=1.0$. The final column is $R_C=C_{\rm num}/C_{\rm pred}$.

| $\alpha$ | $J$ | $B$ | $P_B$ | $\Lambda_B$ | $p_{\rm fit}$ | $C_{\rm num}$ | $C_{\rm pred}$ | $R_C$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.40 | 100 | 0.4590 | 0.3239 | 1.784 | 0.0279 | 0.0470 | 0.59 |
| 0 | 0.40 | 300 | 0.3141 | 0.4086 | 1.448 | 0.0355 | 0.0368 | 0.96 |
| 0 | 0.40 | 1000 | 0.2139 | 0.4572 | 1.454 | 0.0415 | 0.0302 | 1.37 |
| 0 | 0.55 | 100 | 0.1600 | 0.4128 | 1.491 | 0.0319 | 0.0361 | 0.88 |
| 0 | 0.55 | 300 | 0.1108 | 0.4708 | 1.515 | 0.0390 | 0.0296 | 1.32 |
| 0 | 0.55 | 1000 | 0.0786 | 0.5011 | 1.527 | 0.0423 | 0.0252 | 1.68 |
| 1 | 0.60 | 100 | 0.1956 | 0.2482 | 1.506 | 0.0201 | 0.0437 | 0.46 |
| 1 | 0.60 | 300 | 0.1361 | 0.3142 | 1.382 | 0.0328 | 0.0339 | 0.97 |
| 2 | 0.70 | 100 | 0.1604 | 0.1628 | 1.581 | 0.0127 | 0.0496 | 0.26 |
| 2 | 0.70 | 300 | 0.1120 | 0.2326 | 1.254 | 0.0257 | 0.0364 | 0.71 |

**The data do not yet confirm $b=13/5$.** For $J=0.40,0.55$, respectively, the log slopes $\log[P_{1000}/P_{300}]/\log(1000/300)$ are $-0.319,-0.285$. Neither $P_B$ series has saturated. At $B=1000$ the fits $1.454,1.527$ are below $1.600$ by $0.146,0.073$. Although both fits move slightly toward $1.600$ from $B=300$, the ratios $0.96\to1.37$ and $1.32\to1.68$ move farther from one. In both series $C_{\rm num}$ increases while $C_{\rm pred}$ decreases. No extrapolation to a positive $P_0$ or $\Lambda$ follows from this range. The $\alpha=1,2$ series stop at $300$ and use different $J$, so they cannot isolate the effect of $\alpha$.

The increases in $R_C$ are factors of $1.426$ and $1.275$ using unrounded numbers. A common choice of $\mathcal I$ cancels from $R_C(1000)/R_C(300)$, so changing this normalization alone cannot remove the drift. Finite support also matters. For example, at $J=0.40$, $B=300$ the substitution $-s_{\rm peak}/(6C_{\rm num} B^{2/5})$ with $s_{\rm peak}=0.3672$ gives $-0.1762$, outside the support starting at $m_m=-0.1417$. We retain this comparison but do not infer asymptotic agreement from its ratio near one.

### 5.3 Additional check with saved profiles

For a reproducible check of window sensitivity, `finite_checks.py` solves the finite-$B$ equations at $\alpha=0$ with the same $h,\kappa_m,\kappa_M$ as above. The four cases use 36 positive $y$ levels from $0.4$ to $B$, a stretched 401-point field grid with $|u|\le7$, and 80 iterations with early stopping disabled. The starting $(\chi,Q(0))$ is $(1.55,0.92)$ for $J=0.40$ and $(1,1.60)$ for $J=0.55$. The iteration count is held fixed across both couplings and temperatures. The historical solver schedules are not specified in full in the archive.

The solver uses a finite quadrature of the local partition function, an implicit Godunov step for the backward equation and Scharfetter–Gummel fluxes for the forward equation. It updates overlap increments from marginality residuals. During iteration the solver can reuse terminal free energies with $m$ rounded to four decimal places for the cache key. An uncached pass at the final iterate evaluates $Q_{\rm rhs}$, $\chi_{\rm rhs}$ and $\lambda_i=1-J^2\langle\mu_u^2\rangle_{y_i}$ at the same iterate as the saved $Q$ and $\chi$.

For these runs the Pastur estimate uses the zero-temperature curvature mapping of §3.1 with the finite-$B$ field density. The code interpolates the field density in $m,u$ and integrates over $t=\sqrt{1-\xi}$ on 321 points. It uses 280 logarithmically spaced curvature nodes from $10^{-5}$ to $5$, neglects the upper tail and continues $p_a(a)$ as $a^{3/2}$ below the first node. After normalization it uses trapezoidal integration of $p_a/a^2$ on the grid and integrates the continuation analytically. The assumed small-$a$ power makes this procedure unsuitable as an independent test of that power.

For the diagnostic $E_Q=\max_i|Q_{{\rm rhs},i}-Q_i|$ we use all nodes. For $E_\lambda$ we take the largest $|\lambda_i|$ on interior nodes with incoming $\Delta Q_i>10^{-8}$. These residuals measure equation mismatch at a fixed discretization. They do not quantify uncertainty in the fitted exponent.

The saved profiles allow refitting the default interval, moving its lower limit from 4 to 10, or holding the upper limit fixed at 90 for both temperatures. These are correlated fits to the same profile at each parameter point. Here $n$ counts the default window's midpoints and $R_C$ uses the default window and the same substitutions as §5.2. As an equation check, $p_{\rm rhs}$ uses the increments of $Q_{\rm rhs}$ on precisely the default midpoints. An exact discretized overlap fixed point would give $p_{\rm rhs}=p_{[4,0.3B]}$.

| $J$ | $B$ | $n$ | $p_{[4,0.3B]}$ | $p_{[10,0.3B]}$ | $p_{[4,90]}$ | $p_{\rm rhs}$ | $P_B$ | $R_C$ | $E_Q$ | $E_\lambda$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | 300 | 17 | 1.5649 | 1.6640 | 1.5649 | 1.5294 | 0.31121 | 0.975 | 5.055e-03 | 4.148e-02 |
| 0.40 | 1000 | 20 | 1.5180 | 1.5512 | 1.4752 | 1.3521 | 0.21210 | 1.294 | 5.684e-03 | 3.832e-02 |
| 0.55 | 300 | 17 | 1.4861 | 1.5743 | 1.4861 | 1.3266 | 0.11131 | 1.314 | 9.790e-03 | 8.550e-02 |
| 0.55 | 1000 | 20 | 1.5245 | 1.5875 | 1.4247 | 1.2089 | 0.07843 | 1.653 | 1.245e-02 | 9.535e-02 |

At $J=0.40$, $B=300$, changing the lower limit gives $1.5649$ versus $1.6640$, on opposite sides of $1.600$. At $J=0.55$ even the direction of the change with $B$ depends on the window. The default fit increases from $1.4861$ to $1.5245$, whereas the fit on $[4,90]$ decreases from $1.4861$ to $1.4247$. The points inside a fixed interval also change with the grid.

At $B=1000$ fitting the recomputed overlap gives $1.3521$ and $1.2089$ for $J=0.40$ and $0.55$, compared with $1.5180$ and $1.5245$ for the saved iterates. Small absolute residuals in $Q$ can matter for its much smaller increments. These checks do not separate iteration and discretization effects. Both additional series again have declining $P_B$ and increasing $R_C$, but the window and residual checks preclude a precise inference about the limiting exponent from these runs.

### 5.4 Checks with prescribed input

As a test of the spectral step alone, `pastur_exact.py` uses $p_a(a)=(5/2)a^{3/2}$ on $[0,1]$ and $J=1/4$. This gives $\Lambda=0.6875$ and $2A_d/\Lambda^{5/2}=12.758166$ analytically. The grid calculation gives $D(10^{-3})/(10^{-3})^4=12.757461$. It also tests synthetic densities $(5/2+\alpha)a^{3/2+\alpha}$ with $J$ chosen to give $\Lambda=1/2$. For $\alpha=2$, changing the relative imaginary part of the spectral parameter from $10^{-9}$ to $10^{-14}$ changes the sampled slope from $5.4630$ to $8.0020$ (limiting value 8). The code estimates the boundary density with $\operatorname{Im}w/(\pi J^2)$ as in the original calculation. At finite $\eta=\operatorname{Im}z$ this proxy includes an extra $\eta/(\pi J^2)$ relative to $-\operatorname{Im}g(z)/\pi$. This illustrates sensitivity to broadening at very low densities. In these tests the curvature law is supplied in advance.

## 6. What remains open

* Strict positivity of $\Lambda$ for the interacting equilibrium solution, the decomposition in §2 and the localization in Step 2a require independent justification. A positive finite-$B$ Pastur estimate does not settle them.
* The slope estimate on $m\ge0$, normalization of the double-well profile, and matching on $m<0$ remain inputs. The spectral calculation needs the limiting densities along the paths of §3.1. The observed finite-temperature decrease of $P_B$ does not distinguish eventual saturation from continued decay.
* The power balance covers a single assumed tail on $5/2<b<3$. It leaves open the marginal case, other tails including logarithmic corrections, and the existence and uniqueness of the required zero-temperature fRSB solution. Connecting this solution and its Pastur description to the ground-state ensemble remains part of the conditional framework.

## 7. Reproduction

Run from the directory containing this file. The first two commands use the Python standard library. Solver calculations also use NumPy and SciPy. The solver checks used Python 3.10.19, NumPy 2.2.6 and SciPy 1.15.3, with Numba 0.61.2 for the optional compiled step. The shell driver sets thread counts to one. It writes new results to `checks/` by default, or to the directory specified by `OUT_DIR`, leaving the archived inputs intact.

```bash
python3 review_checks.py
python3 finite_checks.py
bash run_all.sh
bash run_all.sh --smoke
bash run_all.sh --replay
bash run_all.sh --profiles
```

* `review_checks.py` reads `data/all_runs_summary.json` and the reduced-equation normalization, and prints §5.2. Its `--out` option writes the unrounded comparisons in the format of `data/review_comparison.json`.
* `finite_checks.py` refits the increments in `data/profiles/` and checks the stored fit, amplitude statistic and final residuals. Add `--table` to print the table in §5.3.
* `bash run_all.sh --replay` re-evaluates each saved $(Q,\chi)$ with the reference solver, including the field-density and Pastur calculations, without repeating the iterations.
* `bash run_all.sh --profiles` regenerates the four profiles from the model serially and is the slowest command. For a single case use `bash run_all.sh --profiles --case J0.40_B300`. Adding `--jit` to this command optionally uses Numba for the same Godunov matrix assembly. Both versions use the tridiagonal LAPACK solve.
* The default driver runs both quick comparisons, the prescribed-density test and the original reduced-equation grid sequence. The `--smoke` variant uses smaller reduced grids and adds one small coupled solve. A successful execution tests the implementation, with no implication for the open asymptotics.
* `data/convergence_table.json` retains the original low-$B$ grid comparisons. Its older solver residuals predate the consistent final evaluation used in §5.3. We do not use them to estimate large-$B$ accuracy.

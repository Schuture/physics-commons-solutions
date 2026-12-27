# PC-009453 · Thickness–bandwidth limit for finite complex-frequency pulses on a passive absorber

## 1. Main answer

**Partial result.** One passive nonmagnetic layer must work for every carrier in the band. The main calculation uses complex exponentially growing pulses with $T_w=T_p$ and $\sigma T_p\gg1$. Theorem 1 bounds the finite-duration error. Unless marked as finite-pulse results, the thickness values below refer to the limiting condition $|r(\sigma+i\omega)|^2\le\varepsilon$ across the band. We give lower bounds for physical layers and exhibit upper constructions. The general finite-pulse infimum remains open.

Write $d_{\rm Roz}=(\lambda_2-\lambda_1)|\ln\varepsilon|/(4\pi^2)$. Angular frequencies and growth rates below are in units of $\omega_1$, the **lower** band frequency. Thus $[1,2]$ denotes a frequency band. All quoted thickness ratios use the corresponding band's $d_{\rm Roz}$.

1. **Moderate growth can require extra thickness.** In the relaxed Faraday class, the largest **sampled** thickness ratios were **2.37433** at $\sigma=0.799$ on $[1,2]$ at 1% energy reflection, **2.55550** at $0.685$ on $[1,2]$ at 10%, **1.60218** at $0.634$ on $[1,5]$ at 1%, and **6.30147** at $0.909$ on $[1,1.2]$ at 1%. The growth step was $0.01$, locally $0.001$ (§4.1). Extrema between samples are unresolved. The lower bounds apply to physical layers as well.

   On $[1,2]$ at 1%, the widest **sampled** bracket on $0.20\le\sigma\le3.00$ occurs at **$\sigma=0.753$**. A relaxed dual lower bound $L$ and a physical vacuum spacer plus sheet construction $U$ give $L/d_{\rm Roz}\simeq2.37095$ and $U/d_{\rm Roz}\simeq2.54509$. The relative width $100(U/L-1)$ is **7.345%**, compared with 7.091% at $0.8$ and 4.188% at $1$. This measures the remaining uncertainty in the physical infimum. For actual finite pulses with $\sigma T_p=8$ at $0.753$, the corresponding bounds are $[2.36818,2.54957]\,d_{\rm Roz}$ (§4.1).
2. **Fast growth allows thinning by delay.** The relaxed thickness is above $d_{\rm Roz}$ at $\sigma=3.029$ and below it at $3.030$ on $[1,2]$ at 1%. An empty gap beats $d_{\rm Roz}$ for $\sigma>\pi$ on this band. The first physical crossing is undetermined. Theorem 3 gives approximate physical brackets of $[0.59135,0.62832]\,d_{\rm Roz}$ at $\sigma=5$ and $[0.30930,0.31416]\,d_{\rm Roz}$ at $\sigma=10$. Their widths are 5.88% and 1.55% **of the vacuum thickness**, respectively. At fixed $\varepsilon$ in the long-pulse problem,
   $$d_{\inf}^{\rm rel}(\sigma)=\frac{c|\ln\varepsilon|}{4\sigma}\left[1+O\!\left((\omega_1/\sigma)^2\right)\right]\qquad(\sigma/\omega_1\to\infty).$$
   The empty gap attains the leading term. Theorem 3 alone leaves room for improvement at finite growth. **Proposition 3a** gives a separate comparison in the local scalar model. At 1% and $\sigma\ge5\omega_1$ the empty gap minimizes the **line** thickness. For **finite pulses** with $\sigma T_p=8$ on the primary octave the physical thickness ratios are bracketed by approximately $0.627405$ and $0.628317$ at $5$, and $0.313702$ and $0.314159$ at $10$.
3. **Storage and late reflection are separate observables.** With the gap chosen at its exact finite-pulse threshold, $R_{\rm in}=\varepsilon$, $S_{T_w}=1-\varepsilon$, $R_{\rm late}=1-\varepsilon$ and dissipation is zero. Thus at 1%, 99% is stored at shutoff and the same 99% is reflected later. For a lossy device some stored energy can instead be dissipated. In the two-layer example at $\sigma=5$, $d=0.72d_{\rm Roz}$, $\sigma T_p=8$ and $\omega_0=1.5$, the simulation gives 98.74% stored, 92.98% reflected in the following six time units and 0.77% still stored at the end of that simulation (§4.3). Theorem 5 gives a worst-carrier lower bound on late reflection.
4. **The window matters.** An extra $2d/c$ of observation captures the entire vacuum return. For a short flat pulse, a delay of $(1-\varepsilon)T_p$ suffices. A specified real carrier phase can also change the energy ratio (§4.4).

---

## 2. Model, normalization and energy

The carrier band is $[\omega_1,\omega_2]=[2\pi c/\lambda_2,2\pi c/\lambda_1]$. Except where $c$ is displayed we take $c=Z_0=1$. At the front of a slab occupying $0\le z\le d$, let $x$ and $y=Sx$ be incident and reflected electric waves. Then $E=x+y$, $H=x-y$, and $E(d,t)=0$ at the perfect electric conductor (PEC). With the Laplace convention $r(s)=\int_0^\infty h(t)e^{-st}\,dt$ for the reflection kernel $h$,
$$Y(s)=\frac{H(0,s)}{E(0,s)}=\frac{1-r(s)}{1+r(s)}.$$
Reality, causality and passivity give $r(\bar s)=\overline{r(s)}$, $|r(s)|\le1$ for $\Re s>0$, and a symmetric positive-real input admittance $Y$. Here “positive-real” means analytic in that half-plane with nonnegative real part. We assume zero initial energy and a fixed polarization.

In this normalization the steady Rozanov sum rule and the band thickness from the question read
$$\int_0^\infty\ln(1/|r(i\omega)|)\,\frac{d\omega}{\omega^2}\le\frac{\pi d}{c},
\qquad d_{\rm Roz}=\frac{c|\ln\varepsilon|}{2\pi}
  \left(\frac{1}{\omega_1}-\frac{1}{\omega_2}\right).$$
The first inequality implies $d\ge d_{\rm Roz}$ on a band with $|r|^2\le\varepsilon$, since the log of the reciprocal **amplitude** is then at least $|\ln\varepsilon|/2$. The steady sum-rule budget also follows from the factorization in Theorem 2.

### Device classes

1. In the **relaxed Faraday class** $\mathcal A_{\rm Far}(d)$, $Y(s)=1/(ds)+Y_{\rm el}(s)$ with $Y_{\rm el}$ symmetric positive-real. This is the terminal-storage relaxation of [1]. The symmetric Herglotz representation has the form
   $$Y_{\rm el}(s)=\frac{c_0}{s}+G_0+C_\infty s+\int_{(0,\infty)}\frac{s}{s^2+\Omega^2}\,d\mu(\Omega),$$
   with nonnegative coefficients and measure, $\int (1+\Omega^2)^{-1}d\mu<\infty$. The optional constant $G_0$ can also be represented by a constant measure density. This class relaxes the vacuum contribution to the permittivity.
2. For **physical slabs** $\mathcal A_{\rm rel}(d)$ we use the local scalar 1D Maxwell model of the submission. In vacuum units $\mu=1$ and the relative permittivity is $1+\chi(z,s)$, with $q(z,s)=s\chi(z,s)$ symmetric positive-real at each position. We allow piecewise layers, or spatially integrable coefficients at each $s$, and passive electric sheets as shunt admittances. This is a specific constitutive assumption. We do not extend the material comparison below to spatially nonlocal media. The Poynting identity in Theorem 3 gives $\Re Y\ge\Re s\int_0^d |H|^2dz/|E(0)|^2$. Since $E(0)=s\int_0^d H\,dz$, Cauchy–Schwarz gives $\Re Y\ge\Re(1/(ds))$. Thus the relaxed lower bounds apply.
3. A **vacuum spacer with a passive sheet** has $Y(s)=\coth(sd)+Y_{\rm el}(s)$. A thin front layer of thickness $\delta$ and $s\chi=Y_{\rm el}/\delta$ gives the same limit as $\delta\downarrow0$. Indeed, its transfer matrix from back to front tends to $\left(\begin{smallmatrix}1&0\\Y_{\rm el}&1\end{smallmatrix}\right)$ by exponentiating the Maxwell matrix. Convergence is uniform on a compact line segment in $\Re s>0$. One can take $\delta$ from the spacer at fixed total thickness. The strict slack checked for nonempty sheet designs therefore also gives an ordinary thin-layer construction for sufficiently small $\delta$.
4. The **multilayer examples** use vacuum, conductivity and Lorentz oscillators (§4.2). Like the spacer with a sheet, these are subclasses of the local physical model.

For a given class the **line infimum** $d_{\inf}^{\rm class}(\sigma;\varepsilon)$ uses a single device satisfying $\sup_{\omega_1\le\omega\le\omega_2}|r(\sigma+i\omega)|^2\le\varepsilon$. We also denote this by $D_\sigma(\varepsilon)$ when the class is understood. The corresponding **finite-pulse infimum** uses the same one-device requirement on $R_{\rm in}$ below.

### Pulse family and energy accounting

The incident complex pulse is
$$x_{\omega_0}(t)=e^{(\sigma+i\omega_0)(t-T_p)}\mathbf1_{[0,T_p]}(t).$$
A constant rescaling or phase is immaterial to its energy ratios. Real cosine pulses with a specified phase require separate treatment. The window ends at $T_w=T_p+\Delta T$, $\Delta T\ge0$. Divide energies by $E_{\rm inc}=\int_0^{T_p}|x|^2dt$. Write $R_{\rm in}=\int_0^{T_w}|y|^2dt/E_{\rm inc}$, $R_{\rm late}=\int_{T_w}^\infty|y|^2dt/E_{\rm inc}$, and denote dissipated fractions by $D_{\rm in}$ and $D_{\rm late}$. For an energy tolerance $0<\varepsilon<1$, the condition is $R_{\rm in}(\omega_0)\le\varepsilon$ for every carrier. The stored fraction $S_{T_w}$ obeys
$$1=R_{\rm in}+D_{\rm in}+S_{T_w},\qquad
S_{T_w}=R_{\rm late}+D_{\rm late}+S_\infty.$$
Here $S_\infty$ allows residual energy. The simulation uses the second identity with a finite end time and reports that residual. A lossless pure delay has $D_{\rm in}=D_{\rm late}=S_\infty=0$.

---

## 3. Bounds and proofs

### Theorem 1. Finite-duration error at shutoff

For any causal passive LTI reflection operator, $\sigma>0$ and $T_w=T_p$,
$$\left|\sqrt{R_{\rm in}(\omega_0)}-|r(\sigma+i\omega_0)|\right|
\le\eta,\qquad \eta=(e^{2\sigma T_p}-1)^{-1/2}.$$
In particular, for $\eta<\min(\sqrt\varepsilon,1-\sqrt\varepsilon)$,
$$D_\sigma((\sqrt\varepsilon+\eta)^2)
\le d_{\inf}(\sigma,T_p,T_p;\varepsilon)
\le D_\sigma((\sqrt\varepsilon-\eta)^2). \tag{1.1}$$
The error bound is uniform over carriers and passive devices. Each inclusion requires **one** device across the band. The line problem imposes the limiting reflection criterion. Using (1.1) for finite pulses avoids any assumption that minimizing thickness commutes with taking a long-pulse limit. A necessary condition at shutoff also remains necessary for any later closing time.

*Proof.* Extend the pulse backwards to $-\infty$, calling the result $x_\infty$, and call the added part on $t<0$ $x_{\rm past}$. Up to shutoff the extended pulse produces $r(\sigma+i\omega_0)x_\infty$ by causality and time invariance. On $[0,T_p]$ the norm of the correction $Sx_{\rm past}$ is at most $\|x_{\rm past}\|_2$ by passivity. Divide the reverse triangle inequality by $\|x_{\omega_0}\|_2$. The ratio of the norms of past and finite inputs is $\eta$. The two inclusions of feasible sets give (1.1). $\square$

**Real carriers.** The ratio of phase-averaged reflected and incident energies is exactly the complex-pulse energy ratio, because averaging the square of a real projection over phase gives half the squared complex amplitude. For an individual real phase the long-pulse ratio lies between $|r|^2(1-\rho)/(1+\rho)$ and $|r|^2(1+\rho)/(1-\rho)$, where $\rho=\sigma/\sqrt{\sigma^2+\omega_0^2}$. Indeed the oscillatory term in the integral of $e^{2\sigma t}\cos^2(\omega_0t+\phi)$ on $(-\infty,0]$ has amplitude $\rho$ times the mean. Reflection multiplies the amplitude by $|r|$ and shifts the phase. The bounds need not be tight for a specified response and phase. See §4.4.

---

### Theorem 2. Nevanlinna–Blaschke thickness bound

For $\sigma>0$ and a nonnegative integrable weight $w$ of positive integral on $[a,b]=[\omega_1,\omega_2]$, write
$$K(x,y;\omega)=\log\left|\frac{\sigma+x+i(\omega-y)}{\sigma-x+i(\omega-y)}\right|,\quad
\Phi(x,y)=\frac{x^2+y^2}{2x}\int_a^b w(\omega)
  \left[K(x,y;\omega)+K(x,-y;\omega)\right]\,d\omega.$$
Any feasible line reflection in $\mathcal A_{\rm Far}(d)$ satisfies
$$d\ \ge\ d_{\rm NB}(\sigma;w)=
\frac{c|\ln\varepsilon|}{2}\frac{\int_a^b w(\omega)\,d\omega}{\sup_{x>0,\,y\ge0}\Phi(x,y)}.$$

If the supremum is infinite the bound is interpreted as zero.

*Proof.* For a nonzero Schur function with real symmetry, canonical half-plane factorization gives
$$-\ln|r(s)|=
\frac1\pi\int_{\mathbb R}\frac{\Re s}{(\Re s)^2+(\Im s-u)^2}\,d\mu_\partial(u)
+\sum_j\ln\left|\frac{s+\bar z_j}{s-z_j}\right|+2\tau_\infty\Re s.$$
Here $\mu_\partial$ is even and nonnegative, its absolutely continuous density is $\ln(1/|r(iu)|)$, the zeros $z_j$ in $\Re z>0$ have conjugate symmetry and $\tau_\infty\ge0$. The relaxed constraint implies $Y(t)\ge c/(dt)$ for real $t>0$. Consequently $-\ln|r(t)|\le 2dt/c+O(t^3)$ as $t\downarrow0$. Divide by $2t$ and apply Fatou's lemma. This excludes a mass at zero and gives
$$\frac{d}{c}\ge
\frac1\pi\int_0^\infty \frac{d\mu_\partial(u)}{u^2}
+\sum_{\Im z_j>0}\frac{2\Re z_j}{|z_j|^2}
+\sum_{\Im z_j=0}\frac1{z_j}+\tau_\infty.$$
After integrating $-\ln|r(\sigma+i\omega)|$ against $w$, each conjugate pair contributes its budget term times $\Phi(\Re z_j,\Im z_j)$. For a real zero the coefficient of $1/z_j$ is $\Phi(z_j,0)$. The boundary measure and delay have respective coefficients $\lim_{x\downarrow0}\Phi(x,u)$ and $\lim_{x\to\infty}\Phi(x,0)=2\sigma\int w$. All are bounded above by the displayed supremum. The line constraint bounds the same integral below by $|\ln\varepsilon|\int w/2$. $\square$

### Corollary 2.1. Small positive growth

Take $w(\omega)=\omega^{-2}$. Define
$$S(y;a,b)=\left[-\frac2u-\frac{2u}{u^2-y^2}
-\frac2y\ln\frac{|u-y|}{u+y}\right]_{u=a}^{u=b},
\quad S_{\max}=\max_{a<y<b}S(y;a,b).$$
Then
$$\frac{d_{\rm NB}(\sigma;w)}{d_{\rm Roz}}=1-\frac{\sigma}{\pi}S_{\max}+O(\sigma^2).$$
In particular, $S_{\max}<0$ gives strict thickening for sufficiently small positive growth in the line problem.

*Proof.* First the supremum of $\Phi$ for this bounded weight is attained on $x=\sigma,\ y\in[a,b]$. Indeed, in the right half-plane of $z=x+iy$, the integral defining $\Phi$ without its prefactor is harmonic off the two segments $\sigma+i([a,b]\cup[-b,-a])$. It is continuous through the segments by local integrability of the logarithm. Subtract $2M\Re(1/z)$, where $M$ is the maximum of $\Phi$ there. The difference is nonpositive on the segments, zero on the imaginary axis away from zero and has nonpositive upper limits at zero and infinity. The maximum principle gives the claim.

For $I=[a,b]\cup[-b,-a]$ put $P_t(y)=\int_I t\,du/(u^2((u-y)^2+t^2))$. Interchanging integrations yields
$$\Phi(\sigma,y)=\frac{y^2+\sigma^2}{2\sigma}\int_0^{2\sigma}P_t(y)\,dt.$$
Uniformly on compact subintervals of $(a,b)$,
$$P_t(y)=\pi y^{-2}+\frac{t}{y^2}S(y;a,b)+O(t^2).$$
To see this, on a fixed symmetric neighborhood of $y$ subtract the constant and linear Taylor terms of $1/u^2$. The odd term integrates to zero. In the remainder replacing $((u-y)^2+t^2)^{-1}$ by $(u-y)^{-2}$ costs $O(t^2)$ after multiplication by $t$. Integrating the constant term explicitly gives the leading term and the subtraction for the finite part. Thus $S$ is the finite part of $\int_I y^2\,du/(u^2(u-y)^2)$, obtained by excluding $|u-y|<h$ and subtracting $2/h$ as $h\downarrow0$. Partial fractions give the expression above.

The maximizer stays away from the endpoints as $\sigma\downarrow0$. Extend $1/u^2$ on $I$ to a smooth, nonnegative, compactly supported function on $\mathbb R$ positive near both ends of $[a,b]$. The extended Poisson integral is $\pi y^{-2}+O(t)$ uniformly on $[a,b]$ by the same subtraction. If $y$ is within $\delta$ of an endpoint and $t\le\delta$, omitting the adjacent exterior interval of length $\delta$ removes at least $C t/\delta$ for some fixed $C>0$ and all small $\delta$. Taking $\delta$ small and then $2\sigma\le\delta$ excludes those endpoint regions by comparison with a fixed interior point. Hence the supremum is $\pi+\sigma S_{\max}+O(\sigma^2)$, as required. $\square$

For reproducibility set $a=1$, $b=\beta$, $v=1/y$. Then $S=v[F(\beta v)-F(v)]$ with
$$F(x)=-2/x-2x/(x^2-1)-2\ln(|x-1|/(x+1)).$$
This is strictly concave in $v\in(1/\beta,1)$, since its second derivative is $\big[(x^2 F'(x))'|_{x=\beta v}-(x^2 F'(x))'|_{x=v}\big]/v$ and $(x^2 F'(x))'=-4x(x^2+3)/(x^2-1)^3$. The maximum is interior and strictly increases with $\beta$ because $F'>0$ and the domain expands. `small_growth.py` finds its sign change at $\beta\simeq2.8397494$. For the octave $S_{\max}\simeq-2.135425$ at $y\simeq1.62216$, giving an initial slope $0.67973$ for the **bound**. The sampled results in §4.1 use Theorem 4 independently of this small-growth analysis.

---

### Theorem 3. Poynting bound and fast-growth asymptote

For the physical model of §2,
$$\Re Y(s)\ge\frac{\Re s}{|s|}\coth\left(\frac{|s|d}{c}\right),\qquad \Re s>0. \tag{3.1}$$
For real $s=\sigma>0$ this implies $r(\sigma)\le-e^{-2\sigma d/c}$. For the line condition put $s_1=\sigma+i\omega_1$. Then
$$P:=\frac{c}{|s_1|}\operatorname{arccoth}\left(\frac{|s_1|}{\sigma}
\frac{1+\sqrt\varepsilon}{1-\sqrt\varepsilon}\right)
\le d_{\inf}^{\rm rel}(\sigma)\le d_{\rm vac}:=\frac{c|\ln\varepsilon|}{4\sigma}. \tag{3.2}$$
For fixed tolerance $P/d_{\rm vac}=1-O((\omega_1/\sigma)^2)$ as $\sigma/\omega_1\to\infty$.

*Proof.* With $c=1$, Maxwell's equations $\partial_z E=-sH$, $\partial_z H=-(s+s\chi)E$ give $\partial_z(E^*H)=-s^*|H|^2-(s+s\chi)|E|^2$. Integrate to the PEC, take the real part and drop the nonnegative polarization terms (including any sheet terms). Thus
$$\Re[E(0)^*H(0)]\ge \Re s\int_0^d
\left(|E|^2+|E'|^2/|s|^2\right) dz.$$
With $E(0)=E_0$ and $E(d)=0$ the quadratic integral is minimized by $E_0\sinh(|s|(d-z))/\sinh(|s|d)$, which solves the Euler–Lagrange equation $E''=|s|^2E$. The minimum is $|E_0|^2\coth(|s|d)/|s|$. Division by $|E_0|^2$ gives (3.1). Since $|r|\le\sqrt\varepsilon$ implies $\Re Y\le(1+\sqrt\varepsilon)/(1-\sqrt\varepsilon)$, evaluation at $s_1$ gives the lower bound. For an empty gap $r=-e^{-2sd/c}$, giving the upper bound at every carrier. Expanding the smooth expression in (3.2) about $|s_1|/\sigma=1$ gives the asymptote. $\square$

**Vacuum at finite duration.** In the time domain $y(t)=-x(t-2d/c)$. Put $T_*=\min(T_p,(T_w-2d/c)_+)$. The ratio is $(e^{2\sigma T_*}-1)/(e^{2\sigma T_p}-1)$ for $\sigma\ne0$, and $T_*/T_p$ at $\sigma=0$. At $T_w=T_p$ the smallest vacuum thickness meeting the tolerance is
$$d_{\rm vac}(\sigma,T_p,\varepsilon)=
\begin{cases}
\displaystyle\frac{c}{2}\left[T_p-\frac{1}{2\sigma}\ln\left(1+\varepsilon(e^{2\sigma T_p}-1)\right)\right],&\sigma\ne0,\\[4pt]
\displaystyle \frac{cT_p}{2}(1-\varepsilon),&\sigma=0.
\end{cases}$$
Add $c\Delta T/2$ for overhang $\Delta T$. At shutoff the growing-pulse expression tends to the line value in (3.2) as $\sigma T_p\to\infty$.

---

### Proposition 3a. Vacuum comparison at fast growth in the local scalar model

Theorem 3 by itself gives leading-order optimality. Here is a separate comparison for the **line condition** that covers the two fast-growth examples. Use the physical assumptions in §2, including reality and local scalar polarization passivity. If $s=\sigma+i\omega_1$, $0<\omega_1/\sigma\le1/5$ and $\sigma d/c\le5/4$, then
$$|r(s)|\ \ge\ e^{-2\sigma d/c}. \tag{3.3}$$
Consequently for $\varepsilon=0.01$ (more generally $|\ln\varepsilon|\le5$) and $\sigma\ge5\omega_1$ the physical **line** infimum is $c|\ln\varepsilon|/(4\sigma)$. Testing the lowest carrier excludes every smaller thickness by (3.3), and the empty spacer achieves equality at every carrier. No uniqueness of the minimizer is claimed.

*Proof.* Put $k=\omega_1/\sigma$, $\theta=\arctan k$. At this $s$, every nonzero $q=s\chi$ lies in the sector $|\arg q|\le\theta$. Indeed Schwarz–Pick for the right half-plane at $s,\bar s$, using the real symmetry of $q$, gives
$$\frac{|\Im q(s)|}{|q(s)|}\le\frac{|\Im s|}{|s|}.$$
Equivalently apply the disk Schwarz lemma after mapping $\bar s$ and $q(\bar s)$ to zero in the two half-planes. A positive-real function with zero real part at an interior point is constant imaginary, hence zero here. The same sector property holds for a passive electric sheet.

Measure $u=(d-z)/c$ from the PEC towards the entrance, with magnetic field in impedance-normalized units. The equations are $E'=sH$, $H'=(s+q)E$, so the impedance $Z=E/H$ obeys $Z'=s-(s+q)Z^2$, $Z(0)=0$. Solve instead
$$W'=s-q\sinh^2 W,\qquad W(0)=0.\tag{3.4}$$
Then $Z=\tanh W$ satisfies this impedance equation and $r=(Z-1)/(Z+1)=-e^{-2W}$ at the entrance. This construction avoids choosing a logarithm of the unknown reflection. In the region below, $\cosh W\ne0$ and the fields are recovered by $H'=(s+q)ZH$, $H(0)=1$, $E=ZH$.

Write $W=x+iy$. We show that the solution stays in $|y|\le kx$ and $x\le\sigma u$ up to $\sigma u=5/4$. Inside this sector with $0<x\le5/4$ we have $|y|\le1/4$ and
$$\tan|\arg\sinh W|=\coth x\,\tan|y|
\le (1+x)\frac43 k\le\frac35.$$
Here $x\coth x=x+2x/(e^{2x}-1)\le 1+x$, and $\tan t\le 4t/3$ for $0\le t\le1/4$. Thus $F=q\sinh^2W$ has $\Re F\ge0$, because $|\arg F|\le\theta+2\arctan(3/5)<\pi/2$ when $F\ne0$. In particular $x'\le\sigma$.

On $y=kx$, $\coth x\,\tan(kx)\ge k$ since $x\coth x\ge1$. Hence $\arg\sinh W\ge\theta$ and $\arg F\ge\theta$ for nonzero $F$. It follows that $(y-kx)'=-\Im F+k\Re F\le0$. On $y=-kx$ the reversed angles give $(y+kx)'=2\omega_1-\Im F-k\Re F\ge0$. These inequalities include $F=0$ and the vertex. They keep the solution in the sector.

For detail on boundary contact, first take piecewise constant coefficients and add a positive real $\delta$ to the driving term $s$ in (3.4), keeping $q$ fixed. Both side inequalities become strict and $x'\le\sigma+\delta$. A first exit through a side is impossible, and $x$ cannot reach $5/4$ for $(\sigma+\delta)u<5/4$. Pass to the limit $\delta\downarrow0$ and then use continuity at the endpoint. Integrable spatial profiles follow by $L^1$ approximation by sector-valued step functions, using continuous dependence of the linear field equations on the coefficients. A sheet is also covered by the thin-layer limit in §2. Thus $\Re W(d/c)\le\sigma d/c$, which gives (3.3). $\square$

**Finite pulses.** At $T_w=T_p$, combining (3.3) with Theorem 1 gives, under the same growth and tolerance restrictions,
$$\frac{c}{2\sigma}\big[-\ln(\sqrt\varepsilon+\eta)\big]_+
\le d_{\inf}^{\rm rel}(\sigma,T_p,T_p;\varepsilon)
\le d_{\rm vac}(\sigma,T_p,\varepsilon).\tag{3.5}$$
The lower bound holds trivially for thicknesses beyond the range of (3.3). For $[1,2]$, $\varepsilon=0.01$ and $\sigma T_p=8$, the two endpoints in $d_{\rm Roz}$ units are approximately $0.627405$ and $0.628317$ at $5$, and $0.313702$ and $0.314159$ at $10$. The finite-pulse infimum within those intervals remains open. The coefficients and signs in (3.4) can be checked against direct layer transfer with `fast_growth.py`. The differential inequality, independent of that test, is the reason for (3.3).

---

### Theorem 4. Relaxed convex program and dual lower bound

Put $c_\varepsilon=(1+\varepsilon)/(1-\varepsilon)$ and $R_\varepsilon=2\sqrt\varepsilon/(1-\varepsilon)$. The inequality $|r(s)|^2\le\varepsilon$ is equivalent to $|Y(s)-c_\varepsilon|\le R_\varepsilon$. This disk gives convex constraints on the coefficients and measure in §2.

**1. Checkable dual bound.** Choose finitely many $s_j=\sigma+i\omega_j$ in the band and complex weights $q_j$. Require
$$\Re\sum_j\bar q_j\ge0,\qquad \Re\sum_j\bar q_js_j\ge0,\qquad
\Psi(\Omega)=\Re\sum_j\bar q_j\frac{s_j}{s_j^2+\Omega^2}\ge0
\quad(\Omega\ge0).$$
If $\Psi(0)>0$, any feasible layer in the relaxation satisfies
$$d\ \ge\
\frac{c\,\Re\sum_j\bar q_j/s_j}
{\sum_j(c_\varepsilon\Re q_j+R_\varepsilon|q_j|)}. \tag{4.1}$$

*Proof.* The real functional $\ell(Y)=\Re\sum_j\bar q_jY(s_j)$ is nonnegative on each positive-real term in §2. Hence $(c/d)\Psi(0)\le\ell(Y)$. The support function of the admittance disk bounds $\ell(Y)$ above by the denominator in (4.1). The denominator is positive since $\sum\Re q_j\ge0$ and the weights cannot all vanish. $\square$

**2. Lossless structure for the relaxed line problem.** For fixed $\sigma>0$ on a compact band a relaxed optimizer exists and its admittance uses only finitely many lossless poles and possibly a term proportional to $s$. This refers to the continuum program. The finite calculations only bracket its value.

*Proof.* On the carrier segment, regard continuous complex-valued functions as a real normed space with the sup norm. Let $\mathcal C$ be the cone of symmetric positive-real admittances restricted to this segment. For a fixed $p>0$ the representation in §2 writes each such admittance as a finite positive measure integral of
$$B_t(s)=\frac{s}{(1-t)s^2+pt},\quad 0\le t\le 1,\qquad
t=\frac{\Omega^2}{p+\Omega^2}.$$
Indeed $B_t=(1+\Omega^2/p)s/(s^2+\Omega^2)$ in the interior, and the endpoints account for $1/s$ and $s/p$. The constant term is included by $1=(2/\pi)\int_0^\infty s/(s^2+\Omega^2)\,d\Omega$. Conversely each such measure gives a symmetric positive-real function.

Maximize $a=c/d$ subject to $a/s+\mathcal C$ intersecting the closed disk ball $\mathcal B=\{Y:\|Y-c_\varepsilon\|_\infty\le R_\varepsilon\}$. Small positive $a$ are feasible using the constant $c_\varepsilon$. Each $\Re B_t(s)$ is strictly positive with a uniform positive minimum on the compact product of the two intervals. Thus feasibility bounds $a$ and the total mass of the added measure. A maximizing sequence has a weakly convergent subsequence of measures. Joint continuity of $B_t(s)$ gives uniform convergence of their integrals on the segment, so the maximum $a_*$ is attained.

The convex set $a_*/s+\mathcal C$ misses the interior of $\mathcal B$, since strict slack would allow a larger $a$. Separate it from this open ball by a nonzero continuous real linear functional $\ell$, oriented so that $\ell$ is larger on the translated cone. Then $\ell\ge0$ on $\mathcal C$. At an optimizer the two supporting values coincide,
$$a_*\ell(1/s)=c_\varepsilon\ell(1)+R_\varepsilon\|\ell\|>0,\qquad
\ell(Y_{\rm el}^*)=0.$$
The inequality uses $1\in\mathcal C$. The map $t\mapsto\ell(B_t)$ is real analytic on a neighborhood of $[0,1]$ because the denominators are uniformly separated from zero there. It is nonnegative and positive at 0, so its zeros on that compact interval are finite. Every optimal added measure is supported on these zeros. In particular a nonzero constant conductance, with its positive density representation, is excluded. This argument does not assume that the separating functional itself has finite support. $\square$

The resulting admittance is imaginary on the imaginary axis away from its poles, giving $|r(iu)|=1$ almost everywhere. Thus the all-time reflected energy equals the incident energy by Parseval. For such a lossless device $S_{T_w}=R_{\rm late}=1-R_{\rm in}$. In the line limit the stored fraction is at least $1-\varepsilon$, with equality at carriers that saturate the tolerance. This structural conclusion concerns the relaxation and does not imply the same optimizer for the physical finite-pulse problem.

---

### Theorem 5. All-time floor and late reflection

For finite pulse spectra $X_{\omega_0}(u)$ define
$$\widetilde W_{\omega_0}(u)=
\frac{|X_{\omega_0}(u)|^2+|X_{\omega_0}(-u)|^2}{2\pi E_{\rm inc}(\omega_0)}
\quad(u>0),\qquad \int_0^\infty \widetilde W_{\omega_0}\,du=1.$$
A single all-time reflectance $R(u)$ must serve every carrier. Define
$$\varepsilon_{\rm all}^{\min}(d)=
\inf_{\substack{0<R\le1\ {\rm a.e.}\\
 (2\pi)^{-1}\int_0^\infty(-\ln R(u))\,du/u^2\le d/c}}
\ \sup_{\omega_0\in[\omega_1,\omega_2]}
\int_0^\infty R(u)\widetilde W_{\omega_0}(u)\,du. \tag{5.1}$$
By Parseval and the budget in Theorem 2 this bounds the largest all-time return below for any physical device. If $R_{\rm in}\le\varepsilon$ for every carrier, at any $T_w\ge T_p$,
$$\sup_{\omega_0}S_{T_w}(\omega_0)\ \ge\
\sup_{\omega_0}R_{\rm late}(\omega_0)\ \ge\
[\varepsilon_{\rm all}^{\min}(d)-\varepsilon]_+.\tag{5.2}$$
Indeed $S_{T_w}\ge R_{\rm late}$ for each carrier, and total return is $R_{\rm in}+R_{\rm late}$. The last bound is for the **worst** carrier.

For completeness, (5.1) is sharp as an infimum in the Faraday class. For any admissible $R$ with nonzero budget $b=\pi^{-1}\int(-\ln R(u))\,du/u^2\le2d/c$, set
$$r(s)=-\exp\left[-\frac1\pi\int_0^\infty
\frac{s(-\ln R(u))}{s^2+u^2}\,du\right].$$
The exponent has nonpositive real part, and the boundary Poisson limit gives $|r(iu)|^2=R(u)$ almost everywhere. Along positive real $t\downarrow0$ the exponent divided by $t$ tends to $-b$ by dominated convergence. Thus $\lim_{t\downarrow0}tY(t)=2/b\ge c/d$. In the symmetric positive-real representation of $Y$ this limit is the coefficient of $1/s$. Removing $c/(ds)$ leaves a positive-real admittance, as required. One may use a minimizing sequence in (5.1), discarding the trivial $R=1$ when $d>0$. This extends the single-pulse optimization in [1] to one common spectrum. It does not optimize the time distribution of the return.

**Small all-time tolerance.** If one pulse has continuous $\widetilde W$ bounded below by $m>0$ near zero, Jensen's inequality and the budget imply
$$\int_0^\delta R\widetilde W\,du\ge m\delta\exp(-2\pi d\delta/c)$$
for sufficiently small $\delta$. With $\delta=c/(2\pi d)$ at large $d$ this is of order $1/d$. Conversely $R(u)=\min(1,(c/(\pi d u))^2)$ meets the budget and has integral $2c/(\pi d)$. Since $\widetilde W\le T_p/\pi$ by Cauchy–Schwarz, the relaxed all-time thickness thus scales as $1/\varepsilon$ at fixed pulse parameters under that nonzero-density condition. A nonzero growth or decay rate ensures nonzero spectral density at zero for the complex truncated exponential. For a flat pulse an integer number of cycles can instead give zero there.

---

## 4. Quantitative results and verification

### 4.1 Growth-rate scan and thickness brackets

We use $c=\omega_1=1$. For each row the device is fixed across **all** carriers. Different growth rates describe different pulse families and allow different devices. Let $L$ denote the dual bound (4.1), $F$ a feasible relaxed construction, $U$ a feasible vacuum-plus-sheet construction and $P$ the lower bound (3.2). For the line problem,
$$L\le d_{\inf}^{\rm Far}\le F,\qquad
\max(L,P)\le d_{\inf}^{\rm rel}\le d_{\inf}^{\rm VacSheet}\le U.$$
The numbers are rounded to the displayed precision. The percentages use unrounded endpoints.

#### Sampling in growth rate

The base grid runs from $0.40$ to $3.00$ in steps of $0.01$ for all four cases and extends down to $0.20$ for the primary octave at 1%. We also checked $5$, $10$ and the near-crossing points in the table. Local grids with spacing $0.001$ cover $[0.780,0.820]$, $[0.660,0.710]$, $[0.605,0.655]$ and $[0.890,0.930]$, respectively, in table order. For the physical gap we added $[0.730,0.770]$ with the same spacing. All intervals include both endpoints. These results make no assertion about a maximum or a unique crossing over continuous $\sigma$.

| Frequency band | $\varepsilon$ | $d_{\rm Roz}$ | Largest sampled relaxed ratio | $\sigma$ there | Sample pair with relaxed ratio above / below 1 |
|---|---:|---:|---:|---:|---:|
| $[1,2]$ | 0.01 | 0.366468 | **2.37433** | 0.799 | 3.029 / 3.030 |
| $[1,2]$ | 0.10 | 0.183234 | **2.55550** | 0.685 | 3.130 / 3.131 |
| $[1,5]$ | 0.01 | 0.586348 | **1.60218** | 0.634 | 1.932 / 1.933 |
| $[1,1.2]$ | 0.01 | 0.122156 | **6.30147** | 0.909 | 7.213 / 7.214 |

Each reported high is the largest sampled $L/d_{\rm Roz}$ with the corresponding $F/d_{\rm Roz}$ agreeing to the displayed precision. The primary octave illustrates the effect of rounding. At $0.799$ the relaxed ratio lies in $[2.37432883,2.37432896]$, whereas at $0.800$ it lies in $[2.37432704,2.37432717]$. Both round to 2.37433. At each left member of a sample pair $L>d_{\rm Roz}$, and at its right member $F<d_{\rm Roz}$. Feasibility in the relaxed class alone does not supply a physical layer.

#### Largest intermediate physical bracket on $[1,2]$ at 1%

Here $L>P$ on the sampled intermediate grid. We report the width **relative to the lower bound**, $g=100(U-L)/L$. Its largest value among the 353 rates is $7.345\%$ at $0.753$. That is a different statistic from the high of $d_{\inf}^{\rm Far}/d_{\rm Roz}$ at the sampled rate $0.799$. The bounds do not determine where the physical infimum lies within its bracket. This intermediate sheet comparison is for the primary octave only.

| $\sigma$ | $L/d_{\rm Roz}$ | $U/d_{\rm Roz}$ | $g$ (%) |
|---:|---:|---:|---:|
| 0.200 | 1.70103 | 1.72436 | 1.371 |
| 0.500 | 2.25693 | 2.36218 | 4.664 |
| 0.700 | 2.35882 | 2.52279 | 6.951 |
| 0.750 | 2.37049 | 2.54458 | 7.344 |
| **0.753** | **2.37095** | **2.54509** | **7.345** |
| 0.760 | 2.37190 | 2.54595 | 7.338 |
| 0.799 | 2.37433 | 2.54294 | 7.101 |
| 0.800 | 2.37433 | 2.54270 | 7.091 |
| 1.000 | 2.30064 | 2.39700 | 4.188 |
| 1.500 | 1.85309 | 1.90926 | 3.032 |
| 2.000 | 1.48311 | 1.55498 | 4.846 |
| 3.000 | 1.01003 | 1.04720 | 3.679 |

![On the 1% octave the largest sampled relaxed ratio occurs at 0.799 and the largest relative bracket width at 0.753.](octave_scan.png)

**Grid comparison.** The submitted discretization gives $2.37430$, $2.55477$, $1.60088$ and $6.30108$ for the relaxed dual estimates at $0.8$, $0.7$, $0.6$ and $0.9$ in scaling-table order. It gives $U/d_{\rm Roz}\simeq2.54370$ and $g\simeq7.135\%$ at $0.8$ on the primary octave. The refined construction at the same rate needs $2.54270$ and gives $7.091\%$. The refined calculation allows sheet resonances off the original fixed grid and checks the entire carrier band. The earlier $\sim4\%$ description is accurate locally near $1$. See `table_review_baseline.csv` for the comparisons and `table_growth_scan.csv` for the refined scan.

#### Fast growth

In this table each entry gives $(P,L,d_{\rm vac})/d_{\rm Roz}$. The analytic Poynting bound and the relaxed dual bound are independent. Both can be used as lower bounds on physical thickness.

| Frequency band | $\varepsilon$ | $\sigma=5$ | $\sigma=10$ |
|---|---:|---:|---:|
| $[1,2]$ | 0.01 | (0.59135, 0.60157, 0.62832) | (0.30930, 0.25594, 0.31416) |
| $[1,2]$ | 0.10 | (0.60143, 0.60639, 0.62832) | (0.31069, 0.28786, 0.31416) |
| $[1,5]$ | 0.01 | (0.36959, 0.39125, 0.39270) | (0.19331, 0.18898, 0.19635) |
| $[1,1.2]$ | 0.01 | (1.77405, 1.64178, 1.88496) | (0.92789, 0.69216, 0.94248) |

For example, on the primary octave at $5$ the relaxed dual strengthens the Theorem 3 lower endpoint from $0.59135$ to $0.60157$. At $10$ the Poynting bound is stronger. The widths quoted in §1 use **Theorem 3 alone**, $100(1-P/d_{\rm vac})$. Proposition 3a further identifies $d_{\rm vac}$ as the local scalar line minimum at both displayed growth rates, for both tolerances. For vacuum alone the condition for a thickness strictly below $d_{\rm Roz}$ is
$$\sigma>\frac{\pi^2c}{\lambda_2-\lambda_1}=\frac{\pi}{2(1/\omega_1-1/\omega_2)}.$$
This is sufficient for physical thinning. Its value $3\pi$ on $[1,1.2]$ is the threshold for this particular upper construction.

#### Numerical method and independent frequency checks

We compactify the pole frequency with $t=\Omega^2/(p+\Omega^2)$, $p=\omega_2$ in the normalized units, and use
$$B_t(s)=\frac{s}{(1-t)s^2+pt},\qquad 0\le t\le1.$$
The endpoints are $1/s$ and $s/p$. Positive sums of these kernels realize the trial admittances. The relaxed objective is to maximize the coefficient of $1/s$. For a sheet we add the same basis to $\coth(ds)$ and minimize the necessary disk radius at trial thicknesses. `scan_growth.py` alternates small second-order cone solves with the insertion of carriers or poles near a violation. It also tries to merge nearby terms by solving the active constraints and stationarity equations. It uses a disk radius reduced by $3\times10^{-8}$ and a small positive real perturbation of the dual for numerical slack. Only the resulting witnesses are used for the bounds. We require neither global convergence of the search in sheet thickness nor a proof that a sheet is the best physical layer.

`verify_growth.py` reads the decimal coefficients in `growth_witnesses.jsonl` using Arb ball arithmetic. It checks the signs in (4.1) and positivity of $\operatorname{Re}\sum\bar q_k B_t(s_k)$ on **all** $0\le t\le1$ by clearing the strictly positive quadratic denominators. For a trial admittance $A/H$ it checks $\varepsilon|H+A|^2-|H-A|^2>0$ across the carrier band. For a sheet $A/H$ on a spacer, put $v=e^{-2ds}$. The numerator and denominator of $-r$ are $2vH+(1-v)A$ and $2H+(1-v)A$. With $\omega=m+h x$, $-1\le x\le1$, the verifier encloses the degree-24 Taylor remainder of $e^{-2idhx}$ by $(2dh)^{25}/25!$ in each component. Bare gaps use their exact formula. Each real polynomial is checked on $[-1,1]$ by bounding its constant term below and the sum of absolute nonconstant coefficients above, bisecting and recentering if needed. This tests both continua at a **fixed** growth rate. The growth grid itself is discrete.

The earlier `table_complex_freq_bounds.csv` is retained as a coarse numerical comparison. In particular, the $\sigma=0$ row is a steady reference, the Nevanlinna–Blaschke optimization uses a mesh and local search, and the old primal tests can slightly exceed tolerance between sampled carriers. The old primal and sheet columns are estimates. The revised bounds use the independent checks above.

**Checking the ordering of the samples.** At each of the four reported highs the lower bound exceeds every other $F$ in that benchmark. All 1,279 relaxed widths $(F-L)/d_{\rm Roz}$ are below $4\times10^{-7}$. The growth step matters even with this small numerical uncertainty. For example, restricting the primary bracket comparison to tenths gives the widest at $0.8$ (7.0914%), and restricting it to hundredths gives $0.75$ (7.3442%).

The two largest bracket widths on the refined grid are very close. To check the actual separation of the **sheet and relaxed classes**, the file includes extra weights `sheet_dual` at $\sigma=0.753,0.8,1$. For each of these, use the same positivity test for $\ell$ as in (4.1) and let $\beta$ denote that formula's denominator. Any feasible sheet at thickness $d$ must have
$$G(d)=\ell(\coth(ds))-\beta\le0,$$
since $\ell$ is nonnegative on the added sheet admittance. With $d_0=U-2.5\times 10^{-7}d_{\rm Roz}$ the verifier checks $G(d_0)>0$ and
$$G'(d)=-\Re\sum_j\frac{\bar q_js_j}{\sinh^2(ds_j)}<0$$
by interval evaluation on 16 equal subintervals of $[L,d_0]$. Thicknesses below $L$ are already excluded. Hence $d_0\le d_{\inf}^{\rm VacSheet}\le U$. The percentage separation $100(d_{\inf}^{\rm VacSheet}/d_{\inf}^{\rm Far}-1)$ lies between $100(d_0/F-1)$ and $g$. At $0.753$ these bounds enclose it in $[7.344988,7.345005]$ percent. All 352 other samples have $g<7.344979$ percent, the next largest at $0.752$. This comparison with the sheet class gives no lower bound on how much a general physical layer exceeds the relaxed optimum.

#### Corresponding finite-pulse checks

For the three rates just considered we also applied (1.1) directly to $[1,2]$, $\varepsilon=0.01$, $\sigma T_p=8$, $T_w=T_p$. `finite_examples.py` checks a relaxed dual at $(0.1+\eta)^2$ and a feasible sheet construction at $(0.1-\eta)^2$ using the same whole-band tests and `finite_witnesses.json`. Both bounds use $d_{\rm Roz}$ for the original 1% tolerance. The intervals below are rounded outwards.

| $\sigma$ | Finite physical lower ratio | Finite physical upper ratio |
|---:|---:|---:|
| 0.753 | 2.36818 | 2.54957 |
| 0.800 | 2.37156 | 2.54718 |
| 1.000 | 2.29764 | 2.40091 |

Thus the thickening persists for these finite pulses. The 7.345% figure above refers specifically to the line problem. The sheet constructions here have purely reactive admittance on the imaginary axis almost everywhere. Including the lossless spacer, they reflect all incident energy eventually. For the ideal sheet devices at least 99% is stored at shutoff and subsequently reflected at each carrier.

---

### 4.2 Examples of physical layers on $[1,2]$ at 1%

The material model in layer $j$ is
$$\epsilon_{r,j}(s)=1+\frac{g_j}{s}
+\sum_\nu\frac{f_{j\nu}}{s^2+2\gamma_{j\nu}s+\Omega_{j\nu}^2}.$$
All parameters are nonnegative. In particular the oscillator contributions to $s\chi$ are $f/(s+2\gamma+\Omega^2/s)$, which are positive-real. The layer order from the front, thickness fractions, conductivities and oscillator triples $(f,\gamma,\Omega)$ are in `multilayer_designs` in `results_pc009453.json`.

| Design | Layers | $\sigma$ | $d/d_{\rm Roz}$ | Largest sampled line energy ratio |
|---|---|---:|---:|---:|
| A | 3, steady reference | 0 | 2.87589 | 0.00880001 |
| B | 3, lossy | 1 | 2.51862 | 0.00999924 |
| C | vacuum | 5 | 0.62832 | 0.01000000 |
| D | 2, lossy | 5 | 0.72000 | 0.00990000 |
| E | vacuum | 10 | 0.31416 | 0.01000000 |

These are transfer calculations on 1,001 equally spaced carriers, using $\Re s=10^{-7}$ for A. The designs illustrate behavior and are not the source of the sheet bounds in §4.1. In particular, at $\sigma T_p=8$, $T_w=T_p$, $\omega_0=2$, the finite-pulse estimates for B are 0.01003058 by finite differences and 0.01001074 by Fourier inversion. Both exceed 1%. We make no finite-pulse feasibility claim for B.

**A lossy finite-pulse construction.** For D use $d=0.72d_{\rm Roz}$ and the recorded decimal parameters, with the last layer filling the remaining fraction. `verify_energy.py` propagates the impedance from the PEC through each layer of thickness $h$ and index $n=\sqrt{\epsilon_r}$ by
$$Z\longmapsto\frac{Z+\tanh(nsh)/n}{1+nZ\tanh(nsh)}.$$
The sampled amplitude is below $0.099498744$ by ball arithmetic. Schwarz–Pick gives $|dr/d\omega|\le(1-|r|^2)/(2\sigma)\le1/(2\sigma)$ on the line. The nearest sample is at most $0.0005$ away. Thus the band amplitude is below $0.099548744$. Adding $\eta\simeq0.000335463$ from Theorem 1 and squaring bounds $R_{\rm in}$ by **0.009977** for every carrier at $\sigma T_p=8$, $T_w=T_p$. This check is independent of the time stepping.

### 4.3 Storage, dissipation and delayed return

For C and E at their **line** thickness, the exact finite-pulse result for $\sigma T_p=8$ and $T_w=T_p$ at every carrier is
$$R_{\rm in}=\frac{0.01-e^{-16}}{1-e^{-16}}\simeq0.009999889,\qquad
S_{T_w}=R_{\rm late}=1-R_{\rm in},\qquad D_{\rm in}=D_{\rm late}=0.$$
Reducing the gap to its finite-pulse threshold from Theorem 3 gives exactly $0.01$ in the window and $0.99$ stored and subsequently reflected.

For B and D the following rows use **one carrier**, $\omega_0=1.5$, for all columns, with $\sigma T_p=8$ and $T_w=T_p$. Each entry is a fraction of incident energy. The late columns $R_{w:e},D_{w:e}$ run **only from window close to the simulation end** $T_e\simeq T_p+\max(6,10d)$, about 9.23 time units after shutoff for B and 6 for D.

| Design | $R_{\rm in}$ | $D_{\rm in}$ | $S_{T_w}$ | $R_{w:e}$ | $D_{w:e}$ | $S_{T_e}$ |
|---|---:|---:|---:|---:|---:|---:|
| B | 0.000008 | 0.019612 | 0.980380 | 0.733628 | 0.245830 | 0.000447 |
| D | 0.009651 | 0.002980 | 0.987369 | 0.929837 | 0.048851 | 0.007693 |

For oscillator polarization $P_\nu$ with $J_\nu=\dot P_\nu$, the stored energy density and dissipated power density used in the simulation are
$$u=\frac{|E|^2+|H|^2}{2}
 +\sum_{f_\nu>0}\frac{|J_\nu|^2+\Omega_\nu^2|P_\nu|^2}{2f_\nu},\qquad
p_{\rm diss}=g|E|^2+\sum_{f_\nu>0}\frac{2\gamma_\nu|J_\nu|^2}{f_\nu}.$$
These follow by multiplying $\dot J_\nu+2\gamma_\nu J_\nu+\Omega_\nu^2 P_\nu=f_\nu E$ by $\bar J_\nu/f_\nu$, taking real parts and combining with the field energy balance. Spatial integration of $u$ at shutoff gives the numerator of $S_{T_w}$.

The finite-difference time-domain (FDTD) calculation uses 160 spatial cells and fourth-order Runge–Kutta with a nominal Courant number of 0.5, adjusting the time step to hit shutoff. The absolute post-window balance residuals $|S_{T_w}-R_{w:e}-D_{w:e}-S_{T_e}|$ are 0.000475 and 0.000987. A separate discrete Parseval calculation minus a Bromwich FFT estimate of the early return gives **all** late reflection estimates 0.7310 and 0.9328 (32,768 points, Bromwich shift 0.15). These estimates have discretization and truncation errors. For example the B estimate is slightly below its finite-horizon FDTD value. The relative $L^2$ waveform differences through $T_p+4d$ at this carrier are about 0.135 for B and 0.183 for D. The five-carrier data and waveform discrepancies are in `table_time_domain_energy.csv`.

**Resolution check for D** at the same carrier and end time up to rounding to the nearest step, from `fdtd_convergence`.

| Cells | $R_{\rm in}$ | $S_{T_w}$ | $R_{w:e}$ | Early balance error | Late balance error |
|---:|---:|---:|---:|---:|---:|
| 60 | 0.00965434 | 0.98736388 | 0.929655 | $8.22\times10^{-10}$ | 0.001114 |
| 120 | 0.00965134 | 0.98736798 | 0.929741 | $6.10\times10^{-11}$ | 0.001073 |
| 240 | 0.00965056 | 0.98736917 | 0.929991 | $9.11\times10^{-11}$ | 0.000843 |

Small early balance errors alone give no comparable accuracy guarantee for delayed energy. For C and E at 160 cells, FDTD returns about 0.98914 after shutoff versus the exact 0.99000011. The abrupt shutoff produces a sharp propagating front.

**Independent lower bounds for late reflection.** The original columns ending in `_lb` in the time-domain table estimate the spectral floor by finite quadrature. To obtain bounds without a frequency cutoff, use just the carrier $\omega_0=1$ in Theorem 5, with $\sigma T_p=8$. Set $u=\sigma t/(1-t)$, $0<t<1$. The Fourier numerator has modulus at least $1-e^{-8}$ by the triangle inequality. Hence
$$\widetilde W_1(u)\frac{du}{dt}\ge b(t)=
\frac{\sigma^2\tanh(4)}{\pi}\sum_{\pm}
\frac{1}{\sigma^2(1-t)^2+(\sigma t\pm(1-t))^2},\qquad
\frac{du}{u^2}=\frac{dt}{\sigma t^2}.$$
For $m>0$ let $q(t)=m/(\sigma t^2)$. With $z=\max(1,b/q)$,
$$H(b,q)=\min_{0<R\le1}(bR-q\ln R)=b/z+q\ln z.$$
Integrating the pointwise inequality and using the log budget gives
$$R_{\rm late}(1)\ge \int_0^1 H(b(t),q(t))\,dt-2\pi md-0.01$$
for any device at the indicated thickness or thinner satisfying $R_{\rm in}(1)\le0.01$. Both arguments of $H$ enter monotonically. On each cell use the larger endpoint value of each convex denominator in $b$, and $q$ at the right endpoint. `verify_energy.py` chooses a positive multiplier by approximate quadrature, then uses these lower sums with Arb enclosures and rounds down. The choice affects tightness only. `energy_checks.json` records the multipliers and the following lower bounds.

| Thickness and growth as in | 512 cells | 2,048 cells | 8,192 cells |
|---|---:|---:|---:|
| B | 0.17554 | 0.17640 | 0.17662 |
| C | 0.23132 | 0.23227 | 0.23251 |
| D | 0.20818 | 0.20909 | 0.20932 |
| E | 0.23565 | 0.23660 | 0.23684 |

These conditional bounds also apply to storage at close. They use only a spectral constraint and allow for dissipation, so they can be well below the return of a specific device.

### 4.4 Dependence on duration, window and pulse shape

The following controls in `results_pc009453.json` vary one feature of the test. Unless specified otherwise the carrier is $1.5$ and the window closes at shutoff. Numerical values for the simulated fields are illustrative.

- **Duration.** For D at $\sigma T_p=0.5,2,5,8$ the estimated $R_{\rm in}$ is $0.00230,0.00072,0.00964,0.00965$, respectively. The observed amplitude differences from the line calculation lie within Theorem 1's allowance.
- **Overhang.** At $T_p=1.6$ and $\Delta T=2d$ the vacuum return of C is exactly 1 in the window. FDTD gives 0.9777 at this moving front with 140 cells. For D at the same relative overhang it gives $R_{\rm in}\simeq0.89034$ and $S_{T_w}\simeq0.09344$.
- **Real phase.** With $e^{5(t-T_p)}\cos(t+\phi)$, $T_p=1.6$ and nine phases $\phi=j\pi/9$, $0\le j<9$, the simulated sample ranges of $R_{\rm in}$ are $0.00107$–$0.18029$ for C and $0.00154$–$0.15173$ for D. A single real phase need not satisfy the complex-pulse criterion.
- **Taper.** With C, $T_p=2$, a raised-cosine turn-on of length $0.1$ and final raised-cosine fall lengths $0,0.05,0.15,0.60$, the simulated ratios are $0.01000,0.01362,0.02462,0.21484$.
- **Flat and decaying envelopes.** The exact vacuum formula in Theorem 3 gives $d_{\rm vac}/d_{\rm Roz}\simeq1.35073$ for $(\sigma,T_p)=(0,1)$, $10.90815$ for $(-1,8)$ and $2.72738$ for $(-5,2)$. These are thresholds for vacuum alone.

---

## 5. Reproduction

The short independent check uses the supplied witnesses. Run from the submission folder with the versions in `requirements.txt`.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 verify_growth.py
python3 finite_examples.py
python3 verify_energy.py
```

To regenerate the scan, run `python3 scan_growth.py` and then the same check. The scanner writes `table_growth_scan.csv` and `growth_witnesses.jsonl`. The latter lists each $(t,a)$ in $\sum aB_t$, the dual triples $(\omega,\Re q,\Im q)$ and, where applicable, a spacer thickness and the sheet's $(t,a)$ pairs. An empty sheet uses the exact vacuum formula. `python3 finite_examples.py --generate` rebuilds and checks the three finite-pulse witnesses. `verify_energy.py` reads the saved multilayer parameters and writes `energy_checks.json`.

`python3 review_baseline.py` reproduces `table_review_baseline.csv` using the submitted grids. `python3 solve_pc009453.py` regenerates the original comparison suite in `results_pc009453.json`, `table_complex_freq_bounds.csv` and `table_time_domain_energy.csv`. The simulation and solver grids are specified in the script. `python3 fast_growth.py` writes `table_fast_growth.csv` from the analytic formulas and checks the signs in (3.4) by direct layer propagation. `python3 small_growth.py` evaluates the one-dimensional maximization in Corollary 2.1. `python3 plot_scan.py` draws the two panels in §4.1 from the verified CSV. See `README.md` for file roles.

---

## 6. Scope and what remains open

- **Physical infimum at intermediate growth.** On $[1,2]$ at 1%, our widest sampled bracket over $0.20\le\sigma\le3.00$ is **7.345% at $0.753$**, using $100(U/L-1)$. It is 7.091% at $0.8$ and 4.188% at $1$. The relaxed class allows constitutive behavior beyond the physical slab model. The upper construction uses a vacuum spacer with a passive electric sheet. A distributed physical slab might improve this construction. Neither the numerical search nor the dual bound determines the physical infimum between them.
- **Growth sampling and fast growth.** Checks across the full carrier band for a given $\sigma$ do not control the variation between sampled $\sigma$ values. Theorem 3 establishes leading-order optimality of a pure delay as $\sigma/\omega_1$ becomes large in the line problem. Its two endpoints differ at finite growth. Proposition 3a closes this gap for the **line** problem under the local scalar assumptions of §2 at the two fast rates. A slightly thinner layer for the actual finite-pulse problem is still possible within (3.5).
- **Finite pulses and longer windows.** Theorem 1 supplies a tolerance adjustment for finite duration, and Theorem 3 gives an exact vacuum construction. A general infimum for finite $T_p$, observation overhang, decaying envelopes or specified real carrier phases is not obtained. The all-time floor in Theorem 5 constrains the total return, while the open question also fixes when the returned energy is counted.

---

## 7. References and relation to the platform record

The question gives the steady Rozanov bound and cites [1] for a single-pulse all-time floor. Here the same device must work across the carrier band. The estimates in §§3–4 separate the windowed return from the all-time return. The experimental integral reported in the question and associated with [3] is a different observable. We use no measured value of that integral as a bound on the windowed infimum.

The following references are carried over from the submitted account. The derivations and numerical checks here do not require the preprint files.

1. D. Goel, [Time-Varying Wave Absorption and Broadband Matching Obey Exact Universal Causal Limits](https://hexagonmath.org/pdf/2612.01883v1), hexagon:2612.01883v1. The terminal-storage relaxation and the single-pulse comparison in Theorem 5 provide the context for the present bounds.
2. S. Kim, A. Krasnok and A. Alù, [Complex-frequency excitations in photonics and wave physics](https://doi.org/10.1126/science.ado4128), Science **387**, eado4128 (2025). Background on complex-frequency driving.
3. M. Wang, Z. Li, M. S. Mirmoosa and X. Wang, [Experimental Observation of Metasurface Absorption Beyond the Rozanov Bound via Temporal Modulation](https://arxiv.org/abs/2611.38686). Experimental context.
4. O. D. Miller and F. Monticone, [Fundamental limits in photonics and electromagnetics: a tutorial](https://arxiv.org/abs/2605.24738). General background.

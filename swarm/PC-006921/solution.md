# PC-006921 · Off-shell spectral weights for Kerr absorption and static tidal response

## 1. Main result and scope

**Partial result.** In a fixed-weight retarded dispersion model, equal one-sided slopes of the signed density at threshold remove the log specified in (ii). The static response depends on a different quantity, a moment over **all** intermediate masses. For integer spin, purely absorptive nonnegative weights with nonzero leading absorption make this moment strictly positive or positively divergent. Thus this class fails the zero-response requirement even when it passes the log test.

The core sign argument for the Schwarzschild gravitational quadrupole is due to [Vidal, Dantas, Sturani & Menezes, arXiv:2410.23384](https://arxiv.org/abs/2410.23384), Sec. 4, Eq. (4.7) / (52) and the paragraph immediately following it. We apply it to the two mass channels for $s=0,\pm1,\pm2$, keep the heavy contribution explicit, and identify the extra sign assumption needed when masses below $M$ are allowed. We also give a local test that distinguishes the two lowest logarithms.

* **Logarithms.** With one-sided Taylor expansions of the fixed signed density $f=\nu'$ and an analytic outer contribution, let $[g]=g(0^+)-g(0^-)$. For $\ell=|s|$ the $\epsilon^{2|s|+1}\log\epsilon$ term is absent **if and only if** $[\nu'']=0$. The lower $\epsilon^{2|s|}\log\epsilon$ term is absent **if and only if** $[\nu']=0$. Both are absent exactly when both jumps vanish. Weights depending on the external frequency require a separate expansion. In particular, $W_s=W_u=c_s\omega$ on $[0,\Lambda]$ gives a reduced $\omega\log\omega$ coefficient $-2c_s$ for integer spin (Sec. 3.1).
* **Positivity and subtractions.** Nonnegative fixed weights on $\mu^2\ge M^2$ with nonzero leading absorption cannot give zero static response for integer spin without changing the dispersion prescription. With emission on $0\le\mu^2<M^2$, the argument for Schwarzschild and axisymmetric Kerr requires a sign condition on the net absorption throughout the overlap interval. Leading matching alone permits cancellations there. A convergent positive integral needs no subtraction for convergence, but still gives the wrong static value. A freely adjusted subtraction or contact term is excluded by the question (Secs. 3.2–3.3).
* **Kerr.** Take the spin axis so that $\chi=a/(GM)>0$. Only $m=0$ is directly covered by the physical single-mode sign argument. For **both** $m>0$ and $m<0$, crossing pairs $m$ with $-m$. Even when the direct mode is counter-rotating, the crossed mode can be superradiant. With the same positive normalization for both modes the relevant sign is that of $\Gamma_{\ell m}+\Gamma_{\ell,-m}$. Positivity of this sum is a numerical observation at sampled points only (Sec. 4.3).
* **Other limits.** With the assumed fermionic crossing sign, a positive symmetric example matches leading Schwarzschild absorption and has vanishing leading conservative coefficient without a subtraction (Sec. 3.4). The real-frequency greybody tests in Sec. 4 do not identify the full matched susceptibility or establish a contribution from a large upper-half-plane arc. Those issues and general Kerr matching remain open here.

## 2. Dispersion model and prior results

### 2.1 What is being assumed

Use $c=\hbar=1$, $R_S=2GM$, $\epsilon=R_S\omega$, $0\le\chi<1$ and $\kappa=\sqrt{1-\chi^2}$. Write
$$
x=\frac{\mu^2-M^2}{2M},\qquad b=\frac M2,\qquad z=\omega+i0 .
$$
The mass range is $x\ge-b$. Extend all weights by zero for $x<-b$. For a diagonal partial wave strip the angular factor and the power $\omega^{2\ell}$, where $\ell\ge |s|$. The model tested here is
$$
\begin{aligned}
\mathcal T_{\ell m}(\omega)&=\omega^{2\ell}\chi_m(z),\\
\chi_m(z)&=\int_{-b}^{\infty}\left(\frac{W_{s,m}(x)}{x-z}
                 +\eta_s\frac{W_{u,m}(x)}{x+z}\right)dx
         =\int_{\mathbb R}\frac{f_m(y)}{y-z}\,dy,\\
f_m(y)&=\nu'_m(y)=W_{s,m}(y)-\eta_s W_{u,m}(-y),\qquad
\eta_s=(-1)^{2|s|}.
\end{aligned}
$$
Here $\chi_m$ is the reduced susceptibility and $\chi$ without indices is the black-hole spin. The letters $s,u$ on $W$ label the direct and crossed channels. Common normalization factors and the change of mass variable are absorbed into $W$, the product of density and squared coupling in a diagonal absorptive channel. The orientation of the denominators fixes $\operatorname{Im}\chi_m(\omega+i0)=\pi f_m(\omega)$ at continuity points. Its real part is a principal value (PV). Below threshold this prescription measures **net** absorption for $\eta_s=+1$. Unitarity requires nonnegative products for absorbed radiation. Extending this sign to every off-shell mass is an assumption in the obstruction below. Positive microscopic transition weights need not imply positive net flux.

The tests concern a response with no additional analytic term, a fixed prefactor and, unless stated otherwise, real weights independent of external frequency. We assume locally integrable densities without an atom at zero. No general reduction of arbitrary off-shell vertices or of the whole black-hole perturbation theory (BHPT) amplitude to this form is assumed. The static conservative response means the real coefficient left after removing the kinematic power. We evaluate it as a symmetric moment at zero and check agreement with the boundary limit for regular data in [PROOF.md](PROOF.md). Setting the full amplitude to zero at $\omega=0$ would lose that coefficient for $\ell>0$.

### 2.2 Relation to the literature and the platform record

[Bautista, Huang & Kim, arXiv:2411.03382](https://arxiv.org/html/2411.03382v2), Sec. II.4, Eqs. (47)–(51), fix a product on the propagator pole. Their Sec. IV asks how to remove the unwanted log and include the heavy states in static matching. This leaves the off-shell continuation to be constrained.

For the Schwarzschild quadrupole, [Vidal et al., Sec. 4, Eq. (4.7)](https://arxiv.org/pdf/2410.23384v2#page=14) (also rendered as [Eq. (52)](https://arxiv.org/html/2410.23384v2#S4.E52)) write the zero-static-response condition, in their notation, as
$$
\int_0^\infty \frac{\Delta(\omega)-\Delta(-\omega)}{\omega}\,d\omega=0.
$$
They explicitly point out the conflict with an always-positive absorption spectrum when negative-frequency support is absent. They also discuss emission and possible terms invisible to the absorptive cut. In our notation equal integer-spin weights $W_s=W_u=W$ give the static moment $2\int_0^\infty[W(x)-W(-x)]\,dx/x$. The overall factor has no bearing on the zero condition. With emission, the sign hypothesis in Sec. 3.2 adds information about the difference, without identifying a particular quantum state.

The two partial results listed with the problem address different steps. [Gatica & Jones, arXiv:2511.19601](https://arxiv.org/html/2511.19601v2), Secs. 2.2 and 5, separate superradiant, absorptive and heavy states, analytically regulate the soft integral and encode heavy effects in tidal operators. [Brunello, Meo & Smith, arXiv:2608.17946](https://arxiv.org/abs/2608.17946) match vanishing Schwarzschild static tidal Wilson coefficients. The question here is whether the spectral integral itself, with its heavy tail retained, can yield that value.

## 3. Threshold and static tests

### 3.1 Which logarithm does each jump produce?

Suppress the mode index. Choose a fixed $0<\delta<b$ and take $0<\omega<\delta$. Assume the two branches $f_\pm(y)$ have Taylor expansions through the origin from their respective sides. We use convergent expansions on a neighborhood of $[-\delta,\delta]$ after continuing each branch. The outer integral is analytic at zero, for instance if $\int_{|y|>\delta}|f(y)|\,dy/|y|<\infty$. The same local test works with a fixed remote cutoff. An unspecified divergent integral does not define a static response.

On each side write $f_\pm(y)=f_\pm(\omega)+(y-\omega)h_\pm(y,\omega)$. The divided differences are regular, and the remaining elementary integrals are
$$
\operatorname{PV}\int_0^\delta\frac{dy}{y-\omega}
  =\log(1-\omega/\delta)-\log(\omega/\delta),\qquad
\int_{-\delta}^{0}\frac{dy}{y-\omega}
  =\log(\omega/\delta)-\log(1+\omega/\delta).
$$
Here $f_-(\omega)$ denotes the continuation of the negative branch to $+\omega$. Thus for $f_\pm(y)=A_\pm+B_\pm y+D_\pm y^2+\cdots$,
$$
\operatorname{Re}\chi(\omega+i0)
 =H(\omega)-\bigl(\Delta A+\Delta B\,\omega+\Delta D\,\omega^2+\cdots\bigr)
       \log(\omega/\delta),
\qquad \Delta A=A_+-A_-,\quad \Delta B=B_+-B_- ,
$$
where $H$ is analytic and $\Delta D=D_+-D_-$. In particular $\Delta A=[\nu']$, $\Delta B=[\nu'']$. The derivatives are ordinary one-sided slopes. Multiplying by $\omega^{2\ell}$ and changing units to $\epsilon$ leaves the vanishing conditions unchanged. For **fixed** weights the first two tests are independent.

| Term in $\operatorname{Re}\mathcal T$ for $\ell=\lvert s\rvert$ | Coefficient in $\omega$ units | Criterion for absence |
|---|---|---|
| $\epsilon^{2\lvert s\rvert}\log\epsilon$ | $-\Delta A$ | $\nu'(0^+)=\nu'(0^-)$ |
| $\epsilon^{2\lvert s\rvert+1}\log\epsilon$ | $-\Delta B$ | $\nu''(0^+)=\nu''(0^-)$ |

The same test can be applied directly to the two weights. Reflection of the crossed argument gives
$$
 [\nu']=[W_s]+\eta_s[W_u],\qquad [\nu'']=[W_s']-\eta_s[W_u'] .
$$
Here the jumps on the right use the mass variable $x$. For integer spin with nonnegative weights supported on $x\ge0$, removing the lower log requires both right limits to vanish. Removing the higher log requires equal right slopes, independently of those limits.

**External-frequency dependence.** If $f_\pm(y,\omega)$ are jointly analytic up to the origin on their sides and the outer contribution remains analytic, the multiplier of $-\log(\omega/\delta)$ is
$$
 f_+(\omega,\omega)-f_-(\omega,\omega)
 = [f]_{0}+\omega\bigl([\partial_y f]_{0}+[\partial_\omega f]_{0}\bigr)+O(\omega^2).
$$
The brackets here compare branches at $(y,\omega)=(0,0)$. Equivalently the second jump is $\Delta B(0)+\Delta A'(0)$ if the Taylor coefficients in $y$ depend on $\omega$. A nonanalytic vertex, moving endpoint or other external singularity requires its own analysis.

**Direct checks.** Take $\eta_s=+1$, vanishing weights outside $[0,\Lambda]$ and $0<\omega<\Lambda$. In the examples $c$ denotes a positive coupling normalization. Set $L=\log(\omega/\Lambda)$. The first row is a counterexample to requiring continuity of $f$ for cancellation of the second log alone.

| $W_s,W_u$ | $\operatorname{Re}\chi$ | Coefficients of $L,\ \omega L$ |
|---|---|---|
| $c,c$ fixed | $c\log(1-\omega^2/\Lambda^2)-2cL$ | $(-2c,0)$ |
| $cx,0$ | $c\Lambda+c\omega\log(1-\omega/\Lambda)-c\omega L$ | $(0,-c)$ |
| $cx,cx$ | $2c\Lambda+c\omega\log((\Lambda-\omega)/(\Lambda+\omega))$ | $(0,0)$ |
| $c\omega,c\omega$ frozen on shell | $c\omega\log(1-\omega^2/\Lambda^2)-2c\omega L$ | $(0,-2c)$ |

As a check independent of polynomial division, `verify_integrals_sympy.py` uses SciPy’s Cauchy principal value quadrature for the direct term and ordinary quadrature for the crossed term. For each row it tests $(c,\Lambda)=(0.7,3.75),(1,10)$ and $\omega/\Lambda=10^{-4},1/7,0.5,0.8$. The largest absolute discrepancy from the displayed formulas across all 32 evaluations was $4.44\times10^{-13}$.

In the symmetric fixed case $f$ is odd, so its slopes agree, but a jump at zero is possible. If $W(x)=cx+d x^2+\cdots$ for $x>0$, both first logs vanish while the reduced $\omega^2\log(\omega/\delta)$ coefficient is $-2d$. With Kerr crossing $f_m(-y)=-f_{-m}(y)$ for integer spin, write $f_m(y)=a_m+b_m y+\cdots$ for $y>0$. Then $\Delta A_m=a_m+a_{-m}$ and $\Delta B_m=b_m-b_{-m}$. The intercept must be odd in $m$ and the slope even in $m$ to cancel both. Crossing alone does not guarantee those relations.

### 3.2 Integer spin, heavy masses and the crossed channel

Take $\eta_s=+1$. Let $C_m$ denote the static real part of the reduced response. Pair the two sides of the origin before taking a limit. With $F_m(x)=f_m(x)-f_m(-x)$ for $x>0$,
$$
\begin{aligned}
\operatorname{Re}\chi_m(i\sigma)&=\int_0^\infty
             \frac{x F_m(x)}{x^2+\sigma^2}\,dx\qquad(\sigma>0),\\
C_m&=\int_0^b\frac{F_m(x)}{x}\,dx+
            \int_b^\infty\frac{W_{s,m}(x)+W_{u,m}(x)}{x}\,dx .
\end{aligned}
$$
The second identity uses $-x<-b$ on the tail. When $F_m\ge0$ the static limit follows by monotone convergence, allowing $+\infty$. One may start with a finite upper cutoff. For regular threshold data with finite moment this limit agrees with the real PV limit in Sec. 3.1. A positive constant jump instead gives an infrared logarithm. See [the cutoff proof](PROOF.md) for details.

**Purely absorptive support.** If $W_{s,m},W_{u,m}$ vanish for $x<0$, then $F_m=W_{s,m}+W_{u,m}$ everywhere on $x>0$. For nonnegative fixed weights, a strictly positive direct weight on a set of positive measure gives
$$
 C_m=\int_0^\infty \frac{W_{s,m}+W_{u,m}}{x}\,dx\in(0,+\infty].
$$
For example $W_{s,m}(x)=c_s x+o(x)$, $c_s>0$, implies $C_m\ge c_s x_0/2$ for sufficiently small $x_0>0$. Adding nonnegative heavy states cannot decrease this bound. It also survives a sum over intermediate spins and parities when each term is a diagonal squared matrix element. This excludes simultaneous (i)–(iii) in this class regardless of whether (ii) holds. The support and positivity assumptions already preclude superradiance, since $f_m(x)=W_{s,m}(x)\ge0$ for every $x>0$ in this class.

**Emission.** For $0<x<b$ one instead has
$$
 F_m(x)= W_{s,m}(x)+W_{u,m}(x)-W_{s,m}(-x)-W_{u,m}(-x).
$$
Assume the integer-spin crossing relation $W_{u,m}=W_{s,-m}$. Then $f_m(-x)=-f_{-m}(x)$, equivalently $\chi_m(-z^*)=\chi_{-m}(z)^*$, and
$$
 F_m(x)= f_m(x)+ f_{-m}(x)
   =\frac{1}{\pi}\operatorname{Im}\!\left(\chi_m(x+i0)+\chi_{-m}(x+i0)\right).
$$
In Schwarzschild with $m$ degeneracy, or for Kerr $m=0$, this is $2f_m(x)$. If net absorption is nonnegative throughout $(0,b)$ and positive on a set of nonzero measure, and the tail is nonnegative, the strict obstruction persists. Matching the positive Schwarzschild absorption on **that whole interval** is sufficient. It is a stronger input than condition (i). For example a detailed-balance pair with $W(-x)=e^{-\beta x}W(x)$, $\beta>0$, has $f(x)=(1-e^{-\beta x})W(x)$ on $(0,b)$. This illustrates a sign condition without assuming a thermal relation for all states.

**Kerr with $m\ne0$.** The co-rotating horizon frequency is $\omega-m\Omega_H$ with $\Omega_H=\chi/[R_S(1+\kappa)]$. For integer-spin waves the flux factor has the sign of this frequency, as in [Aoude, Marinellis & Ochirov, arXiv:2612.29257](https://arxiv.org/html/2612.29257v1), Eqs. (169)–(173) for the gravitational example. At fixed $\chi>0$ and $m>0$ the $+m$ member can thus be negative in $0<\epsilon<m\chi/(1+\kappa)$. For $m<0$ that same member occurs in the crossed channel. If $f_{\pm m}(x)=N(x)\Gamma_{\ell,\pm m}(R_Sx)$ for a common $N(x)>0$, the overlap contribution to $C_m$ is
$$
 \int_0^b\frac{N(x)}{x}\left[\Gamma_{\ell m}(R_Sx)+\Gamma_{\ell,-m}(R_Sx)\right]dx.
$$
With a nonnegative heavy tail, positivity of the paired sum throughout this interval suffices for the obstruction. A direct positive $\Gamma_{\ell,-|m|}$ is insufficient. This argument is conditional for every nonzero $m$. Even a sign change would require evaluating the moment before drawing a conclusion.

**Subtractions.** A divergent ultraviolet moment requires a regulator and additional high-frequency input or subtractions to define a finite response. The number of subtractions needed depends on the tail. A positive infrared divergence is a different failure. For a finite positive moment, imposing $C_m=0$ through an independent constant would change the model and violate the rule against tuning the static response.

For example, the symmetric linear weight through a cutoff gives $C=2c\Lambda$. Discarding this power term and sending $\Lambda\to\infty$ leaves $i\pi c\omega$ at fixed $\omega>0$ by Sec. 3.1. One can see the same effect for the power-law continuation used to model a regulated soft contribution. At $z=i\sigma$, $\sigma>0$, substituting $t=x^2/\sigma^2$ gives, for $-2<\operatorname{Re}\alpha<-1$,
$$
 \int_0^\infty\frac{2c\,x^{2+\alpha}}{x^2+\sigma^2}\,dx
 =c\,\sigma^{1+\alpha}\frac{\pi}{\sin(\pi(3+\alpha)/2)}
 \ \xrightarrow{\text{continuation to }\alpha=0}\ -\pi c\sigma .
$$
This is $i\pi c z$ on the imaginary axis. The continuation has discarded a constant compared with the cutoff calculation. It cannot determine the heavy part of the physical moment.

### 3.3 Checks on the hypotheses

**Leading matching with emission.** Here is a nonnegative pair allowed by leading matching alone. In example units set $M=c=1$, $\Lambda=10$, use $W_s=W_u=W$, and put
$$
 W(x)=\begin{cases}
 x e^{-x^2/\Lambda^2} & x\ge0,\\
 A\exp[-((-x-0.25)/0.03)^2] & -0.5\le x\le-0.1,\\
 0 & \text{otherwise}.
 \end{cases}
$$
Define $A$ by dividing $\int_0^\infty e^{-x^2/\Lambda^2}dx$ by $\int_{0.1}^{0.5} e^{-((x-0.25)/0.03)^2}\,dx/x$. This fixes the emission part of the spectrum, without a contact term. The static parts cancel and the positive-frequency density near zero is unchanged. The construction has $A\simeq41.36218$ and $\operatorname{Im}\chi(0.25)\simeq-129.158$. It violates the Schwarzschild net sign and is only a counterexample to inferring the extended obstruction from leading data. The finite support interval away from $x=0$ matters.

**Signed tails.** For symmetric weights on $x\ge0$, let $c,\Lambda>0$ and take
$$
 W(x)=c x(1-2x^2/\Lambda^2)e^{-x^2/\Lambda^2}.
$$
The integrand $W(x)/x$ equals $c\,d(xe^{-x^2/\Lambda^2})/dx$, so the moment vanishes. The leading absorption is unchanged and the two logs are absent, but $W<0$ for $x>\Lambda/\sqrt2$. More generally $c x(1+a_1x-a_2x^2)e^{-x^2/\Lambda^2}$ has zero moment when $a_2=2/\Lambda^2+2a_1/(\sqrt\pi\Lambda)$, and has a negative tail for $a_1=\pi R_S$. For any such integrable signed example write $W=W_+-W_-$ with $W_\pm=\max(\pm W,0)$. If $W(x)\ge kx$ on $[0,x_0]$, then zero moment requires $\int W_-/x=\int W_+/x\ge k x_0$ over the positive half-line.

**External derivative coupling.** In the symmetric example $\rho_O(x)=c/[x(1+x^2/\Lambda^2)]$ on $x>0$, multiplying by $z^2$ gives
$$
 \chi_{\rm der}(z)=\int_0^\infty \rho_O(x)\frac{2xz^2}{x^2-z^2}\,dx
  =\int_0^\infty \rho_O(x)\frac{2x^3}{x^2-z^2}\,dx-\pi c\Lambda
  =-\frac{\pi c\Lambda z}{z+i\Lambda}.
$$
Indeed $2xz^2/(x^2-z^2)=2x^3/(x^2-z^2)-2x$. The integral on the right uses the fixed weight $x^2\rho_O(x)$ and has static value $\pi c\Lambda$. The external derivative supplies precisely the compensating constant. The original $\rho_O$ also has a divergent norm at zero. This example does not evade the fixed-weight argument. Replacing $z$ by $z-m\Omega_H$ in this same function gives $\operatorname{Re}\chi_{\rm der}(-m\Omega_H)=-\pi c\Lambda(m\Omega_H)^2/[\Lambda^2+(m\Omega_H)^2]$.

### 3.4 A conditional half-integer example

For $|s|=1/2,3/2$ take the retarded sign $\eta_s=-1$, equal channels and $x\ge0$. This tests the sign choice of the model. A full matching of fermionic tensor structures is outside the calculation. With $W(0)=c>0$, $W(x)=c+O(x^2)$ smooth at threshold and a decaying tail,
$$
 \chi(z)=2z\int_0^\infty \frac{W(x)}{x^2-z^2}\,dx,\qquad f(y)=W(|y|).
$$
Thus $\operatorname{Im}\chi(\omega+i0)=\pi W(\omega)$ for $\omega>0$, the two jumps vanish, and the real static part is zero. The next conservative coefficient at order $\omega^{2\ell+1}$ in $\mathcal T$ is
$$
 \lim_{\omega\downarrow0}\frac{\operatorname{Re}\chi(\omega+i0)}{\omega}
    =2\int_0^\infty\frac{W(x)-c}{x^2}\,dx .
$$
To see this, use $\operatorname{PV}\int_0^\infty dx/(x^2-\omega^2)=0$ at each $\omega>0$. The remaining numerator vanishes quadratically at the origin. Writing it as $x^2 h(x)$ there leaves an ordinary integral of $h$ plus a PV term times $\omega^2$ which tends to zero for smooth $h$. This evaluation of a finite part adds no free constant.

Choose $W=c(1+2x^2/\Lambda^2)e^{-x^2/\Lambda^2}$ for all $x\ge0$ in both channels. It is strictly positive at every finite $x$, with infimum zero. On setting $t=x/\Lambda$, the moment is proportional to
$$
 \int_0^\infty\frac{e^{-t^2}-1}{t^2}dt + 2\int_0^\infty e^{-t^2}dt
   =-\sqrt{\pi}+\sqrt{\pi}=0
$$
by integration by parts. This example requires no subtraction. It matches a leading constant normalized by $c$, without imposing a particular subleading slope, the full Dirac or Rarita–Schwinger spectrum, or a rotating black-hole response.

## 4. Numerical checks and their interpretation

### 4.1 Flux benchmarks

We use a truncated Mano–Suzuki–Takasugi (MST) series following [Sasaki & Tagoshi](https://arxiv.org/abs/gr-qc/0306120). In `verify_pc006921.py`, $G=M=1$, $\omega=\epsilon/2$ for MST, and $T=\Gamma$ denotes transmission defined as net horizon flux divided by incident flux. For $s=0,-1,-2$ the transmission formula in these units is
$$
 T=\left(\frac{2r_+}{\omega}\right)^{2|s|+1}
 k_H \prod_{j=1}^{|s|}\left(k_H^2+\left(\frac{j\kappa}{2r_+}\right)^2\right)
 \left|\frac{B^{\rm trans}}{B^{\rm inc}}\right|^2,\quad
 r_+=1+\kappa,\quad k_H=\omega-\frac{m\chi}{2r_+}.
$$
The code computes reflection $R$ separately. Sixteen benchmark points at 40 decimal working digits and radial series bounds $-40\le n\le40$ have maximum flux residual $|R+T-1|\simeq8.0\times10^{-41}$. This checks the internal normalization. It is not an error bound on $T$. The stored low-frequency samples include, at $\chi=0.6$, $\epsilon=10^{-4}$, $s=-2$, $\ell=2$, the following comparison with [Bautista et al.](https://arxiv.org/html/2411.03382v2), Eqs. (12), (22)–(23).

| $m$ | $-2$ | $-1$ | $0$ | $1$ | $2$ |
|---|---:|---:|---:|---:|---:|
| $T/[-2(\beta^{(5)}\epsilon^5+\beta^{(6)}\epsilon^6)]$ | 1.000000441 | 1.000000526 | 1.000314397 | 1.000000141 | 1.000000123 |

For $m=0$ the $\epsilon^5$ term vanishes, so only the leading nonzero power is used there. One caution concerning Sec. 3.1 comes directly from Eq. (22). Its $\beta^{(5)}$ is odd in $m$, and the odd part of $\beta^{(6)}$ is $\pi\beta^{(5)}$ (`verify_modes_sympy.py`). Thus the slope of the raw $T/\epsilon^5$ need not be even in $m$. A claim of automatic cancellation for the matched response would require specifying how the flux is converted to its density beyond leading order.

### 4.2 Schwarzschild real-frequency moments

As a diagnostic, set $g(\epsilon)=\Gamma_{\ell,s}(\epsilon)/(C_{\rm LO}\epsilon^{2\ell+2})$ with $g(0)=1$. The constants used by the code for the four modes below are
$$
C_{\rm LO}=4\left[\frac{(\ell-|s|)!(\ell+|s|)!}{(2\ell)!(2\ell+1)!!}\right]^2 .
$$
Equivalently this normalization is $\bigl[\binom{2\ell}{\ell}L^{(1)}_{\ell,|s|}\bigr]^2$ using the factorial expression in [Solon, arXiv:2606.19281, Eq. (8)](https://arxiv.org/html/2606.19281v3). The low-frequency values of $g$ are stored separately in `results.json`.

Model the positive-frequency net density as $f(x)=c_s x\,g(R_S x)$. In the degenerate pair the moment would be $C_m=(c_s/R_S)I(\infty)$, where
$$
 I(E)=2\int_0^E g(\epsilon)\,d\epsilon,\qquad
 0\le I(\infty)-I(E)\le B(E)=\frac{2}{C_{\rm LO}(2\ell+1)E^{2\ell+1}}.
$$
The inequality uses $0\le\Gamma\le1$ from non-superradiant flux conservation. The leading law and this tail bound imply convergence for this particular normalization. Replacing the omitted tail by $B(E)$ assumes unit transmission throughout it. The bound concerns the exact omitted integral and does not include error in the numerical $I(E)$.

We integrated the Schwarzschild Regge–Wheeler (RW) equation with $R_S=1$ by DOP853 (`rtol=1e-11`, `atol=1e-13`). With $p=1-1/r$ and $dr_*/dr=1/p$, it reads
$$
 \frac{d^2\psi}{dr_*^2}+\left[\epsilon^2-p\left(\frac{\ell(\ell+1)}{r^2}+\frac{1-s^2}{r^3}\right)\right]\psi=0.
$$
We start with an ingoing series at $r=1.05$. The outgoing series $\psi=e^{i\epsilon r_*}\sum_k c_k r^{-k}$ has $c_0=1$, $c_{-1}=0$ and
$$
 2i\epsilon k c_k=\bigl[k(k-1)-\ell(\ell+1)\bigr]c_{k-1}
       -\bigl[k(k-2)+1-s^2\bigr]c_{k-2}.
$$
The $k(k-2)$ term includes the derivative of $1-1/r$. We retain 25 orders at $r_{\rm end}=\max(10,40/\epsilon)$, including terms after the zero $c_1$ at $\ell=0$. At $\epsilon=0.1,0.3,0.5$ for the four rows below the maximum relative RW–MST difference is $9.8\times10^{-12}$.

The production grid uses composite Simpson integration with $h=0.00625$ on $[0,2]$ and $h=0.025$ above 2. The first table gives **truncated** $I(2)$ at four step sizes.

| $(s,\ell)$ | $C_{\rm LO}$ | $h=0.05$ | $h=0.025$ | $h=0.0125$ | $h=0.00625$ |
|---|---:|---:|---:|---:|---:|
| $(0,0)$ | $4$ | 2.33194501 | 2.33192792 | 2.33192490 | 2.33192446 |
| $(0,1)$ | $1/9$ | 36.17492509 | 36.17506339 | 36.17506308 | 36.17506297 |
| $(-1,1)$ | $4/9$ | 15.76247039 | 15.76260272 | 15.76260213 | 15.76260199 |
| $(-2,2)$ | $4/225$ | 126.32497648 | 126.32316044 | 126.32316047 | 126.32316040 |

The largest change on the last halving is $4.34\times10^{-7}$. For $(-2,2)$ the last change exceeds the preceding one, so we attach no fixed convergence order to these differences. At nine frequencies per mode we also increased both radial series orders to 32, used $r_{\rm end}=\max(18,60/\epsilon)$ and tightened the tolerances to $2\times10^{-13}$ and $2\times10^{-15}$. The largest relative change in $T$ was $1.21\times10^{-11}$. These are sensitivity checks.

For a separate check of $I(2)$ we used the direct Teukolsky solver of Sec. 4.3 at $a=m=0$ with its tighter settings. With $\epsilon=t^2$ we integrated $4t\,g(t^2)$ up to $t=\sqrt{2}$ by Gauss–Legendre quadrature. Panel boundaries in $\epsilon$ were $0,0.25,0.5,0.75,1,1.5,2$. Increasing from 10 to 16 nodes per panel changed any of the four integrals by at most $5.27\times10^{-9}$. The largest absolute difference between the 16-node results and the finest Simpson values was $6.70\times10^{-8}$. For $(-2,2)$ the two methods gave $126.323160388$ and $126.323160403$, respectively. These differences estimate numerical sensitivity separately from the tail bound.

On $[2,12]$, transmission is close to unity. To isolate the quadrature error from the known power law, let $Q$ be Simpson integration on this band at $h=0.025$. Compare the direct Simpson result $I_h(12)$ with
$$
 I_{\rm split}(12)=I_h(2)+B(2)-B(12)
     - Q\!\left[\frac{2(1-\Gamma)}{C_{\rm LO}\epsilon^{2\ell+2}}\right].
$$
Both estimates use the finest $I_h(2)$ above. The split integrates the unit-transmission part analytically and retains the measured deviation over the finite band. We use the raw samples, whose largest numerical overshoot above unity is $1.33\times10^{-12}$ there. The last column bounds only the exact tail above 12, rounded up.

| $(s,\ell)$ | $I_h(12)$ | $I_{\rm split}(12)$ | $I_h-I_{\rm split}$ | $B(12)$ |
|---|---:|---:|---:|---:|
| $(0,0)$ | 2.5402577970 | 2.5402577962 | $8.13\times10^{-10}$ | 0.0416667 |
| $(0,1)$ | 36.9215907859 | 36.9215907493 | $3.66\times10^{-8}$ | 0.00347223 |
| $(-1,1)$ | 15.9492339443 | 15.9492339352 | $9.15\times10^{-9}$ | 0.000868056 |
| $(-2,2)$ | 127.0261951402 | 127.0261949802 | $1.60\times10^{-7}$ | 0.0000904225 |

Digits are shown to compare methods. The difference equals the Simpson error for the unit-transmission term alone, as checked by `verify_results.py`. This explains why $I_h(E)+B(E)$ can rise slightly with cutoff in the raw table even though the exact $I(E)+B(E)$ cannot increase. The data also include cutoffs 4 and 8. The positive real-axis integral belongs to the specified flux model. Its convergence does not fix the dispersion prescription for the matched response.

### 4.3 Kerr mode pairs on a finite grid

For each row, $m$ denotes the positive member of the pair and $\epsilon_c=m\chi/(1+\kappa)$. We sampled $\epsilon/\epsilon_c=0.20,0.50,0.85,0.99,1.01,1.25$ in each case. All 36 paired sums were positive. The table shows the two individual greybody factors at $\epsilon=0.50\,\epsilon_c$ and the **minimum over the six samples** in the last column.

| $(s,\ell,m,\chi)$ | $\Gamma_{\ell m}$ | $\Gamma_{\ell,-m}$ | Sum at $0.50\,\epsilon_c$ | Smallest sampled sum |
|---|---:|---:|---:|---:|
| $(0,1,1,0.8)$ | $-0.000395396$ | $0.00807476$ | $0.00767936$ | $8.05120\times10^{-5}$ |
| $(0,1,1,0.95)$ | $-0.00110630$ | $0.0879006$ | $0.0867943$ | $5.42638\times10^{-4}$ |
| $(-1,1,1,0.8)$ | $-0.00190723$ | $0.0282752$ | $0.0263679$ | $2.88970\times10^{-4}$ |
| $(-2,2,2,0.8)$ | $-0.000890972$ | $0.101979$ | $0.101088$ | $6.19177\times10^{-5}$ |
| $(-2,2,1,0.8)$ | $-0.00000187209$ | $0.0000450068$ | $0.0000431347$ | $7.07066\times10^{-8}$ |
| $(-2,2,2,0.95)$ | $-0.00904972$ | $0.895649$ | $0.886600$ | $1.37896\times10^{-3}$ |

Sums use unrounded factors. For instance, at $\chi=0.8,\epsilon=0.5,s=-2,\ell=2$, choosing $m=-2$ makes the positive $0.101979$ the direct factor and the negative $-0.000890972$ its partner. Changing the sign of $m$ leaves the sum unchanged.

The MST calculation uses 40 working digits and radial cutoff 40, with maximum flux residual $1.2\times10^{-39}$ on this grid. For complex renormalized angular momentum, a fallback search along real part $-1/2$ supplies root seeds. The code checks the full complex continued-fraction residual and stops on a failed solve. Repeating the $0.50$ and $1.25$ samples in each row at 55 working digits and radial cutoff 55 changes a sum by at most $3.2\times10^{-40}$. Neither internal precision nor a finite number of frequencies controls the sign between samples, at other spins, or in the near-extremal limit.

**Independent numerical check.** We also computed both members of every pair by projecting the angular equation on Jacobi polynomials and integrating the radial Teukolsky equation directly from the horizon and infinity ([Sasaki & Tagoshi](https://arxiv.org/pdf/gr-qc/0306120), Eqs. (91), (95)). In $G=M=1$ units let $\Delta=r^2-2r+a^2$, $K=\omega(r^2+a^2)-am$ and $\Phi'=K/\Delta$. We factored out $\Delta^{-s}e^{-i\Phi}$ at the horizon and $r^{-2s-1}e^{i\Phi}$ at infinity. With unit leading amplitudes the modulus of the conserved Wronskian $\Delta^{s+1}(R_{\rm in} R'_{\rm up}-R_{\rm up} R'_{\rm in})$ gives $2\omega|B^{\rm inc}|$. This method shares the flux formula of Sec. 4.1 but uses no MST coefficients.

| Angular basis size | Boundary series order | $\omega r_{\rm end}$ | Relative ODE tolerance | Largest relative difference in $T$ | Largest absolute difference in sum |
|---:|---:|---:|---:|---:|---:|
| 20 | 24 | 25 | $2\times10^{-12}$ | $1.76\times10^{-11}$ | $7.99\times10^{-12}$ |
| 28 | 32 | 28 | $10^{-13}$ | $2.40\times10^{-12}$ | $5.00\times10^{-13}$ |

Differences are against the saved 13-significant-digit MST values. These checks support the signs at the sampled points alone.

### 4.4 Model integrals

The model checks use $c=R_S=1$, $\Lambda=10$. For example, as $\omega$ goes from $10^{-3}$ to $10^{-5}$, $\operatorname{Re}\chi/\omega$ for the frozen weight changes from $18.4207$ to $27.6310$. The same numbers are $\operatorname{Re}\chi$ itself for equal fixed constants. For equal linear weights $(\operatorname{Re}\chi-2c\Lambda)/\omega^2$ tends to $-2c/\Lambda=-0.2$. These differences are captured by the exact coefficient checks in Sec. 3.1.

| Quantity with exact value zero | Absolute residual at 50 digits | Absolute residual at 80 digits |
|---|---:|---:|
| Static moment of the signed Gaussian | $8.6\times10^{-55}$ | $5.1\times10^{-84}$ |
| Same with $a_1=\pi R_S$ and $a_2\simeq0.374491$ | $2.2\times10^{-49}$ | $2.6\times10^{-79}$ |
| Derivative integral minus closed form at $z=0.37i$ | $0$ | $2.1\times10^{-81}$ |
| Half-integer leading real coefficient | $7.6\times10^{-55}$ | $7.2\times10^{-85}$ |
| Paired static moment with the finite-interval emission example | $0$ | $0$ |

A displayed zero is a residual below the arithmetic resolution of that run. The signed Gaussian has equal positive and negative contributions of magnitude $c\Lambda\sqrt{2/e}\simeq8.57764$ including both channels. For the emission example, `run_part4_5.py` fixes $A$ and then integrates the net density on different panels. It also checks a separate detailed-balance pair with $\beta=2$ only on $0<x<0.5$. In that test the prescribed net weight is $c x e^{-x^2/\Lambda^2}$, only the $x>0$ branch contributes for $x>0.5$, and both evaluations give $c\Lambda\sqrt{\pi}\simeq17.72454$.

## 5. What remains open

* **Off-shell data.** The static sign proof is restricted to the fixed-weight model and the stated support or net sign assumptions. Leading on-shell absorption fixes neither both functions on the full mass range nor a general external-frequency-dependent vertex. No all-mass physical Kerr solution or general exclusion is obtained here.
* **Rotating and fermionic modes.** For integer spin and $m\ne0$, the sign of the paired Kerr spectrum over the required interval, or an adequate direct bound on its moment, remains to be established. The half-integer construction is a leading-order example under an assumed crossing sign. Full Dirac and Rarita–Schwinger matching, including terms odd in $m$ in Kerr, is unresolved.
* **From flux to response.** For a flux-normalized elastic coefficient $S$, the greybody factor $1-|S|^2$ fixes a modulus. The imaginary part of $(S-1)/(2i)$ is $(1-\operatorname{Re}S)/2$, which also depends on the phase. Identifying the normalized flux with the discontinuity of the matched tidal susceptibility at all frequencies requires additional input. The positive moments test that identification **together with** the unsubtracted representation. They cannot decide which hypothesis fails. The behavior on a large upper-half-plane semicircle, possible subtractions and separation of propagation effects from local response remain open here. See also [Vidal et al., Sec. 5](https://arxiv.org/html/2410.23384v2#S5) and [Kehagias & Riotto, arXiv:2607.26686](https://arxiv.org/html/2607.26686v1), Sec. 5.4.

## 6. Reproducibility

Run from the folder containing this file. The checks use a single thread.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 verify_integrals_sympy.py
python3 verify_modes_sympy.py
python3 verify_pc006921.py
python3 verify_ode.py
python3 verify_results.py
```

* `verify_integrals_sympy.py` integrates the polynomial branches by division, checks the two log coefficients separately, compares all four finite-cutoff PV formulas with direct quadrature, and verifies static identities. `verify_modes_sympy.py` checks the Kerr mode relations, the low-frequency factors and the radial recurrences.
* `verify_pc006921.py --parts123` writes `results.json` with MST benchmarks, the RW comparison, raw Schwarzschild grid and moment tables. `run_part4_5.py` writes `results_part4_5.json` with the Kerr and model tests. Running `verify_pc006921.py` with no options does both.
* `verify_ode.py` compares direct Teukolsky integrations at two resolutions with the saved Kerr MST factors. It also computes the four Schwarzschild $I(2)$ integrals by Gauss–Legendre quadrature. Both checks are saved in `results_ode.json`.
* `verify_results.py` uses the Python standard library to recompute the quadratures and mode sums from the saved data. [PROOF.md](PROOF.md) gives a separate sign proof that does not rely on the tables. The [README](README.md) lists the software versions and data files.

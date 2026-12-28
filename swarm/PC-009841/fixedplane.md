# A spectral cure for the maximal-spin divergence

**Proved analytically for the dilute family, and with the first sign certificate for the extension near a positive transition.** For the same fixed parameters as the counterexample of [opposite.md](opposite.md), the entire macroscopic spin tail becomes exponentially small if one keeps the spectrum seen by the true clicked subspace. There is then a polynomial evaluator with arbitrary inverse polynomial conditional mean-square accuracy, by [logdegree.md](logdegree.md). This also works at all points sufficiently close to any fixed positive critical point on the $\beta>1$ side. This is a theorem on **residual rotations**, with the centering field held fixed. It still assumes a uniform internal isometry and a zero linear source, and is not a full-mask sampler in this region.

Section 5 gives a separate application of the evaluator to the original physical law on the strict side $\beta<1$.

## 1. Which likelihood is evaluated

Use $\beta>1$ and the parameters of [recenter.md](recenter.md), including $x>0$ and the centered product states $\nu_i$. Keep any sequence of fields and clicks with their target empirical law, so the number of clicks $h$ satisfies $h/m\to p=\rho/(1+\rho)$. Vacuum sites contribute exactly vacuum in $\nu$. Use even residual totals $n/m\to x$ with $p_n=\operatorname{tr}\Pi_n\nu\ge m^{-P}$ for some constant $P$. Such totals exist by the concentration and parity argument of opposite.md. Use the **original** plane distribution for any physical total $n_{\rm orig}/m\to\rho$ and the given $h$, namely tilt $T_{n_{\rm orig}/2}$ of [containment.md](containment.md). The spectrum can be drawn together with the fields under the true law, as the estimates below just need the stated empirical and spectral properties. The orientation $V$ in the following problem is independently refreshed **only inside the clicked sites**, after all these data are fixed.

Project the input pair matrix to the $h$ sites. It now has squared singular values $\lambda_i$ before the scalar squeeze factor, including the separated $\lambda_1$ of [spectrum.md](spectrum.md). Let $\tau$ be the normalized $n$-photon sector in its diagonal Takagi coordinates. On the $h$ sites use $M_n=\Pi_n\nu\Pi_n/p_n$, dropping the vacuum modes. We evaluate
\[
                     L(V)=D_n(h)\operatorname{tr}M_n V\tau V^\dagger.
\]
This is the zero-source sector in (3) of recenter.md after normalizing by its conditional mean. The change relative to opposite.md is that the whole clicked plane is held fixed. With probability tending to one over the plane, for each fixed $A>0$, a polynomial algorithm attains $\mathbb E_V|L-L_*|^2\le m^{-A}$ in the two regions stated above.

## 2. Spin bounds for the residual input

Use $D(b,v)$ from (5) of opposite.md and set
\[
    F(v)=\tfrac12D(\alpha,v)+D(p,v)-D(1,v),\qquad
    b(v)=e^{2F'(v)}=(1+\alpha/v)((p+v)/(1+v))^2,\qquad
               B_h=x(1+x/p).
\]
As in spectrum.md, $b(v)$ decreases to a minimum $b_*$ at $x_*$ then increases, and $b_+=b(\rho)>b_*$. The smaller root at $b_+$ will be denoted by $x_-$. We have
\[
                        0<x<x_-<x_*<\rho.                       \tag{1}
\]
There is a short direct proof. Use the scalar convention of [recenter.md](recenter.md) with $T$ exponential of mean $\ell=q/(1-q)$, $R=t\exp(-T)$, $t=d/(1-q)$. Then
\[
     z+\ell=\mathbb E\frac{T}{1-R}>
       \frac{\ell^2}{\mathbb E[T(1-R)]}
           =\frac{\ell}{1-d(1-q)} .
\]
This is strict Cauchy–Schwarz since $1-R$ is nonconstant, and $\mathbb E[TR]=d\ell(1-q)$. It gives $z>q/(\rho+q)$. With $w_0=(p+\rho)/(1+\rho)$ and $x=(1-z)[\rho-(1+\rho)q]<\rho$, direct cancellation gives
\[
       p+x-w_0(1-z+x)=d\{z(\rho+q)-q\}>0.
\]
Thus by (5) of recenter, $b(x)=(1+\alpha/\rho)[(p+x)/(1-z+x)]^2>b(\rho)$. The strict decrease and then increase of $b$ give (1). For the alternative expression for $x_-$ in terms of the linear field see (4) of [layers.md](layers.md).

Use the typical spectrum properties in Sections 1–2 of spectrum.md. Namely $\lambda_1\to b_+$, and the trace divided by $m$ of $\lambda_i/(v-\lambda_i)$ converges at every $v>b_+$ to the smaller root of $b(\cdot)=v$. The convergence is locally uniform with fixed derivatives, by bounded distances to the spectra, using finite differences and the uniform higher derivative bounds on compact subintervals. It holds in probability, or along deterministic typical sequences by taking a countable dense set and subsequences. Put $\kappa_m>\lambda_1$ such that $\sum_i\lambda_i/(\kappa_m-\lambda_i)=n$. Then $\kappa_m\to b(x)>b_+$. Introduce independent squeezed modes with squared pair amplitudes $\lambda_i/\kappa_m$, whose total $N$ has
\[
      \mathbb E N=n,\qquad
      \frac{\operatorname{Var}N}{2m}
         =m^{-1}\sum_i\frac{\kappa_m\lambda_i}{(\kappa_m-\lambda_i)^2}
                                  \longrightarrow H=-1/(2F''(x)).
\]
The last identity differentiates the inverse of $b$. Moreover $\Pr(N=n)\asymp m^{-1/2}$. Indeed the mode pair counts have uniformly bounded exponential moments and a positive fraction have masses at zero and one bounded below by the positive limiting density and bounded means. Fourier inversion has a Gaussian central peak by the variance and uniform third moments, and the remaining angles have a Gaussian modulus bound by these two masses, as in Section 2 of twocopy.md.

For the product of two such Gaussian inputs, spin $J$ at combined total $2n$ has weight on the real-rotation invariant line, with at least $c/\sqrt{J+1}$ mass on the highest magnetic weight whenever present by (4) of [residual.md](residual.md). Selecting individual counts $n,n$ commutes with spin. Consequently
\[
                p_\tau(J)\le m^{C_0}\Pr(N=n-J)\Pr(N=n+J).
                                                                    \tag{2}
\]
For $J$ up to a sufficiently small fixed multiple of $m$ the right side is at most $m^{C_0}\exp[-(1/(2H)-\epsilon)J^2/m]$ for each fixed small $\epsilon>0$, by the two Chernoff bounds from the uniform cubic remainder of the log transform. Beyond any fixed positive multiple it is exponentially small. For $J/m\to y\in[0,x]$ we will also use
\[
         \limsup m^{-1}\log p_\tau(J)\le F(x-y)-F(x)+yF'(x).      \tag{3}
\]
For this use just the lower-number factor in (2), tilting the pair weights from $\lambda_i/\kappa_m$ to $\lambda_i/b(x-y)$ for $0<y<x$. The limiting cumulant per mode of $N$ at photon parameter $s\le0$ has derivative the smaller root of $b(v)=b(x)e^{-2s}$ by the trace formula, and vanishes at $s=0$ in value. The Chernoff exponent at this parameter is the right side of (3), by differentiating in $y$ and matching zero at zero. The endpoints follow by continuity and taking fixed interior Chernoff parameters first. This spectral bound keeps only a tangent estimate on the upper tail. That suffices below.

For the centered measurement the $C$ in logdegree.md is exactly $C_+$ in (8) of recenter.md since all dropped modes have zero moments. We have
\[
    \frac1{2H}=\frac1{B_h}-
       \left[\frac1{x(1+x)}-\frac1{2x(1+x/\alpha)}\right]
                        >\frac1{B_h}-\frac1{C_+} .                \tag{4}
\]
Also $B_h\le C_+$ by Cauchy–Schwarz and $C_+<2B_h$ since the bracket is at least $1/(2B_h)$. Thus the central hypotheses of logdegree.md hold throughout the fixed region $\beta>1$. For the other site hypotheses use the uniform exponential moment bound from (2) of recenter.md, and the compact nonzero amplitude interval argument in Section 2 of logdegree.md. It remains to bound the joint macroscopic tail in (1) there.

## 3. The dilute family

Take the family of (7) of opposite.md, with $c>0$ sufficiently small and then $u>0$ sufficiently small depending on $c$. The following estimates, like that counterexample, hold for **fixed** such parameters as $m\to\infty$. Write $v=y/x\in[0,1]$. By (3), the flat rate in dimension $h$ and the measurement generator bound in Section 1 of opposite.md we have
\[
 \begin{split}
 \limsup m^{-1}\log [p_\tau(J)p_M(J)/p_{F_h}(J)]
  &\le F(x-xv)-F(x)+xvF'(x)+I_p(xv)-xv\sigma+G(\sigma),\\
     G(\sigma)&=\max_{\theta}\mathbb E\log
                 \operatorname{tr}\nu_i^{\otimes2}e^{\sigma H_\theta}.
 \end{split}                                                       \tag{5}
\]
The notation $I_p$ uses density $x$ throughout. Any fixed $\sigma\ge0$ with uniform exponential moment margin can be used. For fixed parameters and such a $\sigma$, empirical convergence suffices by the bounded continuous log trace on click amplitudes and compactness in phase. The log is nonnegative by Jensen and centering. On vacuum it vanishes.

First take $v$ small. In units of $x$, uniformly on a fixed small interval,
\[
 \begin{split}
       G(\sigma)/x &\le (C_+/x)\sigma^2/4 + O(c'|\sigma|^3+\sigma^4),\\
       I_p(xv)/x &= (x/B_h)v^2+O(v^4),\\
       [F(x-xv)-F(x)+xvF'(x)]/x
                   &\le x F''(x)v^2/2-c_1 v^3 .                 \tag{6}
 \end{split}
\]
Here $c_1>0$ may be chosen independent of sufficiently small $c,u$ in the stated order. The first bound allows a possible odd third cumulant of the displaced measurement. Here $c'$ tends to zero in the limits $u\downarrow0$ then $c\downarrow0$. This is enough to absorb that term in $c_1v^3$. Indeed the moment bound of Section 3 of opposite.md applies at any fixed exponential base once $u$ is small. Divide the log moment by $x$ after multiplying by the click probability, using $(1-R)/u\le 1+cY$ there. Dominated convergence for each fixed derivative, uniformly in $\theta$, first gives the displaced states (8) there and then, as $c\downarrow0$, the state $|1\rangle$. In this limit the two-color transform is $\cosh\sigma$ by (7) of twocopy.md, so the third derivative at zero vanishes. The fourth derivatives stay bounded uniformly by the same moment argument. This also gives $G(\sigma)/x\to\log\cosh\sigma$ for each fixed $\sigma$ in these limits. The second line follows from Taylor since $p/x$ tends to one. The third follows from a uniform lower bound for $x^2 F'''(x(1-v))$ near $v=0$: in the indicated limits $xF''(x t')\to-1/(2t')+1/(1+t')$ with fixed derivatives locally at $t'=1$, whose derivative at one is $1/4$.

Choose $\sigma=2xv/C_+$. The resulting quadratic coefficient after division by $x$ is
\[
                    xF''(x)/2+x/B_h-x/C_+<0                     \tag{7}
\]
for the dilute family. For the sign take $u\downarrow0$ with $c$ fixed. By (7) of opposite.md,
\[
         xF''(x)\to -(1-w_0)/2+X/(1+c+X)=-c/4+O(c^2).
\]
Also $(C_+-B_h)/x$ has limit $O(c^2)$. Indeed in (8) of opposite.md the number mean is $(1+W)^{-2}$ and the anomalous moment has modulus $W/(1+W)^2$, by direct displacement, with limiting site weight $(1+W)/X$ after division by $x$. The variance of the number means among clicked sites and the average squared anomalous moment are both $O(c^2)$ by $W=cY$. This proves (7) and strict negativity in (5) through some fixed small $v_0>0$, using the cubic loss and the first bound in (6).

For $v\in[v_0,1]$, take the two limits in the upper bound in (5) divided by $x$, at first with fixed $\sigma$. The first term including the tangent tends to $-\tfrac12 f(-v)+2f(-v/2)$ where $f(w)=(1+w)\log(1+w)-w$. This follows from the displayed limiting $xF''(xt')$ or directly by entropy differences. The flat term tends to $f(v)+f(-v)-2f(v/2)-2f(-v/2)$. These limits are uniform through $v=1$ by $0\log0=0$. Optimizing $-v\sigma+\log\cosh\sigma$ in the limit gives $-[f(v)+f(-v)]/2$, using $\sigma\to\infty$ at $v=1$. The resulting bound is
\[
                         \tfrac12 f(v)-2f(v/2)<0 .
\]
Its derivative is $\tfrac12\log(1+v)-\log(1+v/2)<0$ and its value at zero is zero. Compactness supplies a **finite** set of fixed tilts achieving a strict gap on this interval. Thus the gap persists for sufficiently small positive $c$ and then $u$. Together with (6)–(7) this proves the joint condition (1) of logdegree.md, even for the family of (12) of opposite.md with positive unconditioned maximal-spin rate.

## 4. Persistence near every positive critical point

Use (1)–(5) again. We take limits of fixed parameters towards a positive critical point from $\beta>1$, after the size limit. With $\eta=F''(\rho)$, (8) and (18) of window.md and Section 5 of layers.md give
\[
      \eta\asymp\beta-1,\quad q=O(\eta),\qquad
      \rho-x_-=(2/L+o(1))\eta,\qquad F'''(\rho)\to L>0 .
\]
In particular $x\to\rho$ in difference and $F''(x)\le -c\eta$ by (1) and the positive third derivative. Also $C_+-B_h=O(q^2)$. Indeed among clicked sites (7) of recenter.md has $n_i$ differing from its value at $T=0$ by $O(T)$, and $|b_i|=O(T)$, uniformly since $t$ stays away from one. The conditional second moment of $T$ is $O(q^2)$. Use the variance of $n_i$ given click and the mean square of $b_i$.

Thus (6) holds with a new constant $c_1>0$ and $c'=o(1)$ as $\eta\downarrow0$. The first line follows since the one-site states at clicks converge in law to the positive geometric state of mean $1+\rho$ at the limiting parameters, with uniform exponential number moments. Indeed $A_i\to0$ in probability, $t\to d$ in difference, and (2) of recenter.md reduces to this state at zero. Consequently all third derivatives at zero tend uniformly in phase to zero by the even transform at the limit. The other two lines follow by Taylor. The left side of (7) is at most $-c_3\eta$ for some fixed positive constant $c_3$, using the $O(q^2)$ bound. Hence we again get strict negativity up to a **uniform** $v_0>0$.

For $v\ge v_0$ keep the original spectrum distribution but use the unconditioned spin estimate *at the limiting critical parameters*. Here and for the next display only, let $\alpha,\rho,p$ denote those limiting parameters. For each fixed $\sigma\ge0$, $0<w<e^{-\sigma/2}$, apply the measurement bound in (5) with the extra factor $(w/p)^{N_1+N_2}$ inside each site trace. Subtract $2(n/m)\log(w/p)$ from the bound on $m^{-1}\log p_M(J)$ since the total is fixed. These steps hold before taking limits by dephasing and positivity. The resulting upper bound tends, as parameters approach criticality and $v$ converges, to
\[
       -\rho v\sigma+p\log H(w,\sigma)-2\rho\log w-2pD(1,\rho),
\]
where $H$ is (8) of twocopy.md. Indeed the limiting site factor at a click is $H(w,\sigma)/(p/(1-p))^2$. For domination use $a(w/p)e^{\sigma/2}<1$ with margin in (2) of recenter.md, since $a\to p$. The displaced thermal upper bound is uniform in the field. The log trace is bounded below by Jensen and bounded first moments. This proves convergence including the phase maximum. The cost from $p_n^{-2}$ is polynomial.

It follows by (12)–(13) of twocopy.md and compactness that a finite list of such tilts gives an upper envelope $E_J$ for $p_M(J)$ with
\[
      \max_{J\ge v_0 n} E_J\,p_I(J)/p_{F_m}(J)\le e^{-c_2m}       \tag{8}
\]
for a fixed $c_2>0$ throughout a sufficiently small neighborhood, at large sizes. Adjust $v_0$ downwards if needed for the overlap of the two bounds. Here $I$ is the original pair input at **residual** $n$, and $F_m$ the flat state at this $n$. More explicitly, take the minimum of the limiting log bounds from the finite list at $v=J/n$, plus fixed small slack, then exponentiate after multiplying by $m$. The flat and input rates in twocopy.md are continuous up to the endpoint, with the convention of zero mass on forbidden spins. This gives a deterministic envelope for every sequence of fields with the prescribed limiting law, eventually along that sequence. No probabilistic independence of fields and plane is needed.

For an unweighted plane the identity (11) of [thirdstep.md](thirdstep.md) gives
\[
 \mathbb E T_{n/2}^2\,p_\tau(J) E_J/p_{F_h}(J)
                         = E_J p_I(J)/p_{F_m}(J).
\]
On typical planes under $T_{n_{\rm orig}/2}$ we have
\[
      \log T_{n/2}/m\to0,\qquad
      \log T_{n_{\rm orig}/2}/m\to
                F(x_-)-F(\rho)+(\rho-x_-)F'(\rho)
\]
in probability, now at the actual fixed parameters. The second is (7) of window.md. For the first use Section 2 here. Integrating the trace limit from $b(x)$ to infinity against $dv/(2v)$ as in (3) of layers.md gives
\[
       -\frac1{2m}\sum_i\log(1-\lambda_i/\kappa_m)
                              \to F(x)-xF'(x).
\]
Restoring $\kappa_m^{n/2}$ and the polynomial central probability of $N=n$ gives $\log g_{n/2}/m\to F(x)$, also the limit for the Haar mean coefficient by Stirling. This proves the assertion. The second limit tends to zero as $\eta\downarrow0$, so we can impose
$T_{n_{\rm orig}/2}\le e^{c_2m/3} T_{n/2}^2$
with probability tending to one under the original tilt. On this event (8), Markov and a union bound over spins give $p_\tau(J)E_J/p_{F_h}(J)\le e^{-c_2m/3}$ simultaneously for $J\ge v_0 n$ outside vanishing probability. The exponential bound also permits a union over polynomially many candidate residual counts near $x$, since the spectral and trace properties apply simultaneously along typical sequences of planes. This proves the joint large-spin hypothesis. The theorem of logdegree.md now applies in both asserted regions.

## 5. Higher accuracy in the physical sampling region

**Proved with the sign certificate of twocopy.md.** For each fixed $A>0$, polynomial cost suffices for Haar mean TV at most $m^{-A}$, for all sufficiently large sizes, throughout the following regimes.

* Fixed positive parameters with $\beta<1$.
* Sequences approaching a positive critical point with $(\beta_m-1)_+=O(m^{-\xi})$ for fixed $\xi>0$, including fixed critical parameters with usual count rounding.

In particular one may require both TV error and the exceptional fraction to be inverse polynomials, by increasing $A$ and using Markov. The degree of the polynomial can depend on all these exponents. The existence convention on the size threshold in recursive.md applies.

First consider $\beta<1$. Keep the central counts of Section 4 of window.md with arbitrary inverse polynomial accuracy. Apply logdegree.md to the **original $m$ modes** at each retained count, with the physical pair input and product measurement equal to vacuum on unclicked modes and positive geometric on clicked modes with ratio $1-h/n$. Conditioning on total $n$ yields exactly the uniform positive composition, with $p_n\asymp m^{-1/2}$ by Stirling. The constants are $B=\rho(1+\rho)$ and $C=\rho(2+\rho)<2B$. The strict small-spin input inequality is (6) of twocopy.md with $1/(2\rho(1+\rho/\alpha))>1/B-1/C$, and the large-spin gap is (13) there. This gives arbitrary inverse powers for the mean absolute likelihood error by Cauchy–Schwarz. Also the original likelihood has bounded Haar second moment uniformly over these counts by Section 5 of twocopy.md.

For the approach to the boundary from $\beta_m\le1$, or more generally when $(\Delta_m)_+=O(m^{-1/3})$, use Section 1 of continuation.md at accuracy $m^{-A-6}$. The estimate there controls the sum of absolute errors even **before** mixing over the retained counts. For each typical count and mask the estimated likelihood $T_{n/2} L_{\rm in}^{[k]}$ in absolute value is at most $T_{n/2}m^{C_k}$ by character convolution of the nonnegative internal likelihood of mean one, as in rectangular.md. By (6) of window.md, $T_{n/2}\le m^{C_A}$ except on probability $O(m^{-A-6})$ under that tilt. Here $m\eta_+^3=O(1)$ on the retained windows by (18) there. The bad-plane mass under the full sector likelihood is the same as under the plane tilt because $\mathbb E_V L_{\rm in}=1$. On a sector where the certified procedure uses zero one simply charges its error. One may use fixed sufficiently large $k,B$ from Section 1 there.

In both cases take positive parts and clip the estimated joint likelihood against the Haar-mean reference at a fixed polynomial cap. In the strict case the expected clipped-off **true** mass is bounded by the second moment divided by the cap. In the boundary case choose the cap above $m^{C_k+C_A}$, so clipping the estimate can increase error only on bad planes and by at most their true mass. Thus for a sufficiently high power cap the mean absolute error against the joint law is $O(m^{-A-5})$. Make independent reference proposals, accepting with the clipped estimate divided by the cap. On circuits of total absolute error at most $1/2$ the acceptance probability is at least half the inverse cap and normalization costs at most the total absolute error in TV. The remaining circuits cost at most twice the mean error by Markov. Allow $m$ times the cap in attempts. Round as in Section 5 of containment.md, with absolute precision giving $m^{-A-5}$ extra total error, possible by Section 5 of logdegree.md or Section 3 of continuation.md. This proves the claim for these initial regimes.

For the other sequences use this high-accuracy start at $x_c$ in Section 2 of continuation.md, and (8) of [recursive.md](recursive.md) throughout the path with requested exponent $A+12$. The preceding extensions invoked at smaller $\Delta_m$ there likewise permit arbitrary fixed error exponents for the weights. The $m^4$ cumulative step factor in (4) of continuation.md still leaves power slack. Take all parameter and probability rounding errors below $m^{-A-5}$ in total TV. This proves the second assertion. This last sampling argument uses the original uncentered likelihood. The residual calculation of Sections 1–4 has no role in the proof of the sampling result here.


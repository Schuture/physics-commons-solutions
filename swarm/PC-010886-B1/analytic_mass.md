# Complex temperature, the pair and all derivatives of the mass

**Proved.** With $\beta=\beta_c-t$, $t>0$ sufficiently small, there is a fixed $a_0>0$ such that all the following functions of $\beta$ are holomorphic and nonvanishing in
\[
                         |\beta'-\beta|<a_0 t .                        \tag{D2}
\]
They are $G_{\beta'}(x)$ for every fixed lattice site $x$, the exponential length, and $\rho_{\beta'}(e),A_{\beta'}(e)$ in [the all-direction result](all.md) for every real unit direction $e$. For $X=\xi,\rho(e),A(e)$ put $b=-\nu,\nu,\eta\nu$ respectively. Then for every $k\ge1$,
\[
     \frac{t^k\partial_\beta^k X}{X}
        \ \longrightarrow\ (-1)^k b(b-1)\cdots(b-k+1).                \tag{D3}
\]
Their temperature Taylor radii are between $a_0 t$ and $t$. Moreover in the joint limit $t\downarrow0,\ |x|/\xi\to\infty$,
\[
 \begin{aligned}
   \frac{t^k\partial_\beta^k\log G_\beta(x)}{|x|/\xi}
       &\longrightarrow \nu(1-\nu)\cdots(k-1-\nu),\\
 \frac{t^k\partial_\beta^k G_\beta(x)}
              {G_\beta(x)(|x|/\xi)^k}&\longrightarrow \nu^k .
 \end{aligned}                                                       \tag{D4}
\]
For $k=1$ the first right side is $\nu$. These limits are uniform in the directions. In particular the statement on derivatives of the log recovers (BR1) by a different method when $k=1$. For analyticity at a **fixed** subcritical temperature see [D'Alimonte and Gassmann, Theorem 1.2 and Corollary 1.4](https://arxiv.org/pdf/2610.23843v1). The size and the uniformity of (D2) on approach to the critical point are essential here.

## D2. Complex bounds for separated pairs

Use the scaled temperature $z=(\beta'-\beta)/t$. In this file $R,A,\xi,H(0)$ refer to the real base temperature unless explicitly indicated, with $R$ the first dyadic crossing and $A=g_R$. We use the complex bound of [A12](scaling/temperature.md) on Fourier sums tested with smooth cutoff functions, coming from (A8)–(A10) there. We explain how to keep the spatial decay. For a compact smooth bump $f$ of bounded support, $D\ge1$ and a real centre $x_0$, let
\[
 F(z,\theta)=\sum_{x\in\mathbb Z^3} f((x-x_0)/D)
                    G_{\beta+tz}(x)e^{\mathrm i\theta\cdot x} .
\]
For any real $\theta$ we have $|F|\le C_f R^3 A$ on $|z|<a$ for fixed $a>0$, and holomorphy there. Indeed approximate on tori with wave vectors tending to $\theta$, taking the size to infinity at fixed support. Multiplication by the bump costs the sum of absolute Fourier coefficients of its smooth periodization, bounded as in A12 independently of the centre, which only changes phases. The real-axis limit holds by uniqueness in the disordered phase. The normal family argument in A12 gives the holomorphic limit. One can also take a singleton bump to define each continued pair. All these bounds apply to bounded smooth families on the indicated scale.

We use the following interpolation throughout. If a holomorphic function on a disk has modulus bounded by $M$ and on the real diameter by $m\le M$, then on a sufficiently small concentric disk it is bounded by $m^{1-\varepsilon}M^\varepsilon$, for any fixed $\varepsilon>0$. On the unit upper half disk use the harmonic majorant for the log with boundary value $\log M$ on the arc and $\log m$ on the diameter. The arc weight is $(2/\pi)\arg((1+z)/(1-z))$, uniformly small near zero. The two corners can be handled by adding an arbitrarily small positive multiple of $\log(4/|1-z^2|)$ to the majorant. Apply the maximum principle on a slightly smaller original disk, and reflect the argument below. If $m=0$ use uniqueness.

First take $D=R$ and centres with $|x_0|\ge C_0 R$ for a sufficiently large constant. On a small real interval in $z$ the following bounds hold simultaneously for all $\theta$ in the fundamental cube and each fixed $k$,
\[
 \frac{|F|}{R^3 A}\le C_\varepsilon e^{-(1-\varepsilon)|x_0|/\xi},
                 \qquad
 \frac{|F|}{R^3 A}\le C_k(1+R|\theta|)^{-k}.                          \tag{D5}
\]
Use (O3), with an arbitrarily small loss there by (N8), and regular variation and monotonicity of the length. In particular $\xi'/\xi$ is uniformly close to 1 on a sufficiently small real interval. The disordered scales are comparable. For the second inequality use the difference argument of O5 in [all.md](all.md), in three dimensions with a smooth cutoff on a patch of size $R$. Take a geometric mean with weight near one on the first estimate and then interpolate with the complex bound for $F$. Thus for any $\varepsilon>0$ and fixed $k$ on a sufficiently small complex disk,
\[
        |F|\le C_{k,\varepsilon}R^3 A
             e^{-(1-\varepsilon)|x_0|/\xi}(1+R|\theta|)^{-k}.          \tag{D6}
\]
Start with smaller losses and higher order in (D5). With a bump one on a smaller patch, invert to obtain, for each fixed difference order $j$ and $|x|\ge C_0 R$,
\[
    |\Delta^j G_{\beta+tz}(x)|\le
          C_{j,\varepsilon} A R^{-j}e^{-(1-\varepsilon)|x|/\xi}.       \tag{D7}
\]
Here $\Delta^j$ can be any product of $j$ coordinate differences, including none, using $k>3+j$ and the elementary difference multipliers.

For $1\le r=|x|\le C_0R$, take instead a bump at scale $r$ supported within $r/3$ of $x$. The corresponding real bound is $C_k r^3 g_{\lfloor r\rfloor}(1+r|\theta|)^{-k}$ by the same argument, using the critical upper bounds at all scales. At bounded $r$ this holds directly. Interpolate with $C R^3 A$ and invert. For any fixed $\delta>0$ a small enough disk gives
\[
          |G_{\beta+tz}(x)|\le C_\delta g_{\lfloor r\rfloor}
                      \max(1,R/r)^\delta.                            \tag{D8}
\]
Indeed the ratio of the scales before interpolation is at most $C\max(1,R/r)^3$. For the improvement at short distances, use (R2) for two spins. On a sufficiently small real interval and $r\le c R$ the difference from the critical value is at most $C g_{\lfloor r\rfloor}(r/R)^\kappa$ for some $\kappa>0$. Apply (R2) at a fixed smaller multiple of $R$ to ensure the coupling condition there. For bounded $r$ one can increase the separation constants, or use the same conditional argument with the trivial bound on the inner observable on a fixed cube. Interpolation with (D8) transfers the difference estimate, with some smaller positive power, to a complex disk. Therefore for all $r\le C_0 R$ the ratio to the real pair at the base is bounded by a constant on that disk by I2. The origin has value one. By Cauchy on a smaller disk the ratio differs from one by at most $1/2$, uniformly. The same conclusion applies on any fixed bounded range of $r/R$ upon shrinking that disk. The unbounded range will follow from a relative asymptotic below.

## D3. Extracting a holomorphic exponent

We prove an elementary fact. Let $F_j(z)$, $j\ge1$, be holomorphic on a fixed disk with $|F_j|\le C e^{Cj}$. On its real diameter suppose
\[
         F_j=B q^j+O(e^{-c j}),\qquad c_1\le |B|\le C_1,\qquad
                           |q-1|\le\varepsilon.                       \tag{D9}
\]
Here $c>0$ is fixed and $\varepsilon$ can be taken sufficiently small compared with $c,C$. For the version with auxiliary complex parameters that we use, all bounds are uniform and at $z=0$ the functions $q,B$ arise from the known leading term, with $q=1$ at the central auxiliary parameter. Then $q,B$ continue holomorphically to a smaller disk with uniform bounds and errors still exponentially small. We give the details since mere convergence of $-j^{-1}\log F_j$ at real arguments would not justify this step.

By cancellation in the determinant
\[
       D_j=F_j F_{j+2}-F_{j+1}^2,\qquad
     \frac{F_{j+2}}{F_{j+1}}-\frac{F_{j+1}}{F_j}
                        =\frac{D_j}{F_j F_{j+1}},                    \tag{D10}
\]
its modulus is at most $C'e^{-c j/2}$ on the diameter. Interpolation gives $C'e^{-b j}$ on a fixed smaller complex disk, for example $b=c/4$. Choose $0<\sigma<\min(1/10,b/20)$, and $\varepsilon<\sigma/10$. For a sufficiently large fixed $J$ start with $|F_J|\ge c_1/2$ and $|F_{J+1}/F_J-1|\le \sigma/2$ at the centre where $q=1$. These bounds hold with $c_1/3,2\sigma/3$ in a smaller disk and auxiliary neighbourhood by Cauchy estimates. If $q$ at the centre is only close to 1 one can use $c_1(1-\varepsilon)^J/3$ as lower bound instead.

Inductively if the ratios stay within $\sigma$ of 1 then
$|F_j|\ge (c_1/3)(1-\varepsilon)^J(1-\sigma)^{j-J}$.
By (D10) the successive ratio increments are bounded by $C'' e^{-b j/2}$ for $j\ge J$ using $-\log(1-\sigma)\le 2\sigma$. Choose $J$ so that the entire tail is less than $\sigma/3$. This closes the induction, including nonvanishing of each successive term, and gives an exponentially convergent holomorphic limit of the ratios. Call it $q$ by identification on the real interval. The series of relative differences of the ratios from $q$ is absolutely summable with exponentially small tails. Thus $F_j/q^j$ converges holomorphically to a bounded nonzero $B$ by the product formula starting at $J$, with exponentially small relative errors. A smaller disk gives bounded reciprocals as well. The same proof on products of disks gives joint holomorphy in the auxiliary parameters. The starting disk and bounds can depend on all fixed constants but not on $t$ in our application.

For $|\lambda_0|\le 17/20$, $\lambda_0$ real, take complex $\lambda$ close to it and use
\[
 F_j(z,\lambda)=
     \frac{e^{(jR/\xi)\psi_\beta(\lambda_0)}}{H(0)}
       \sum_u G_{\beta+tz}(jR,u)e^{\lambda\cdot u/\xi}.
\]
Equations (D7)–(D8) give $|F_j|\le C e^{Cj}$ in a uniform complex neighbourhood, including absolute convergence and holomorphy. Take $\delta$ with $p_++\delta<2$ in (D8) for plane sums, and $\varepsilon$ small in (D7). On a small real interval in $z$ define
\[
 \begin{split}
 \xi'&=\xi_{\beta+tz},\qquad \lambda'=\lambda\,\xi'/\xi,\\
 \Psi(z,\lambda)&=(\xi/\xi')\psi_{\beta+tz}(\lambda'),\\
 B(z,\lambda)&=\frac{H_{\beta+tz}(0)}{H(0)}
                       h_{\beta+tz}^{\rm t}(\lambda').
 \end{split}                                                         \tag{D11}
\]
By (O9) we have (D9) with
$q=\exp((R/\xi)(\psi_\beta(\lambda_0)-\Psi(z,\lambda)))$.
Indeed use the real part of $\lambda'$ as the tilt in (O9). The difference of the base real exponent from the new one can be made uniformly as small as desired by (O13), uniform regular variation for $\xi$ and shrinking the neighbourhoods. The ratio of plane masses is bounded above and below, for example by (W2), I2 and comparability of the first crossings. Thus one can first keep a fixed fraction of the exponential error of (O9), then make the bound on $|q-1|$ as small as required. At the centre $z=0,\lambda=\lambda_0$ we have $q=1$. The determinant argument extends $B,\Psi$ to complex neighbourhoods by using the log of $q$ near one. The extensions agree on overlaps by (D11) and holomorphic uniqueness. They have uniform bounds, including for each fixed derivative on smaller neighbourhoods. This step has used no preexisting holomorphy of the mass.

## D4. Returning to every distance

For $|\lambda_0|\le 21/25$, allow $\lambda$ in a small complex neighbourhood of $\lambda_0$. Put
\[
     J_n(z,\lambda,p)=\frac{e^{(n/\xi)\Psi(z,\lambda)}}{H(0)}
                 \sum_u G_{\beta+tz}(n,u)e^{(\lambda+\mathrm i p)\cdot u/\xi}
                \qquad(p\in[-\pi\xi,\pi\xi]^2).
\]
On a uniform complex disk there is the same form of estimate as (O9). More precisely, writing $s=n/\xi$ and taking $s$ large,
\[
 \begin{split}
 J_n(z,\lambda,p)&=B(z,\lambda+\mathrm i p)
       e^{-s[\Psi(z,\lambda+\mathrm i p)-\Psi(z,\lambda)]}
                   +O(e^{-c s}) &&(|p|\le r),\\
 J_n(z,\lambda,p)&=O(e^{-c s}) &&(|p|\ge r)
 \end{split}                                                         \tag{D12}
\]
for a small fixed $r>0$ and suitable smaller neighbourhoods.

To verify this, choose $r$ well inside the analytic momentum neighbourhood and the low-frequency range of (O9) for the real shifted temperatures. For real $z$ the first bound follows by (D11) and (O9), paying an arbitrarily small exponential cost for the imaginary part of $\lambda$ in the normalization. For the second, the new frequency in units of $1/\xi'$ is $(p+\operatorname{Im}\lambda)\xi'/\xi$, reduced modulo $2\pi\xi'$ in each coordinate. Its distance to zero on that torus is at least $r/2$ if $|\operatorname{Im}\lambda|$ is small relative to $r$. Use the high-frequency conclusion of O4 with a smaller threshold, and then take $|\operatorname{Im}\lambda|$ sufficiently small relative to that exponential rate. The same holds for real parts near $\lambda_0$ by the margin inside $7/8$. At complex $z$ every expression in the two estimates costs at most $C e^{C s}$ by (D7) and the uniform analytic bounds. Interpolate in $z$ to get (D12). All parameters were fixed before taking the final smaller disk. The second estimate is integrable with an exponentially small result. In fact by (D7), summation by parts $m$ times in a transverse coordinate of largest frequency gives
\[
                   |J_n|\le C_m e^{C s}(1+|p|)^{-m}
\]
with $C$ independent of $m$, using $|\operatorname{Re}\lambda|< 7/8$. Indeed each difference of the product costs a factor $C_m/R$ per order and the uniformly converging transverse exponential tail sums to at most $C R^2$. The argument of O5 now applies. One may shrink the disk for the one required value of $m$, after fixing $c$ in (D12).

For $|w|\le\sqrt2$ solve $-\nabla_\lambda\Psi(z,\lambda)=w$ for $\lambda$ near the real solution of O6 at $z=0$. That solution has $|\lambda|\le21/25$ by (O13) since $\sqrt{2/3}<21/25$. The real Hessian at the initial solution is uniformly nonsingular, and the holomorphic derivatives through order three are bounded. Thus the solution stays holomorphic in a fixed smaller disk. For instance iterate the map adding the inverse of the initial Hessian of $-\Psi$ applied to $w+\nabla\Psi$ to the current argument. On a sufficiently small uniform ball its derivative norm is below $1/2$, and the displacement at the centre is uniformly small by taking $|z|$ small. Thus it preserves the ball and the iteration converges locally uniformly.

Use Fourier inversion as in O6 with this complex tilt. It is simply inversion of the absolutely summable sequence multiplied by $e^{\lambda\cdot u/\xi}$. The quadratic form of the phase at the saddle has uniformly positive real part by continuity. The Gaussian calculation of V12 applies with bounded complex derivatives, making $r$ sufficiently small from the start of D4. The Gaussian determinant identity for complex symmetric matrices near real positive definite ones follows from the real identity by analytic continuation, using Gaussian domination. Its square root is taken positive on the real slice. For $e=(1,w)/\sqrt{1+|w|^2}$ define
\[
 \begin{split}
 \rho_{\beta+tz}(e)
     &=\frac{\Psi(z,\lambda)+\lambda\cdot w}{\xi\sqrt{1+|w|^2}},\\
 A_{\beta+tz}(e)
     &=\frac{H(0)\sqrt{1+|w|^2}}{2\pi\xi}
                \frac{B(z,\lambda)}{\sqrt{\det(-\Psi''(z,\lambda))}} .
 \end{split}                                                         \tag{D13}
\]
The double prime denotes the Hessian in the two tilt coordinates. By (D11) these agree with the real quantities in (O15), including the factor $\xi'/\xi$ in that Hessian after rescaling. The definitions for different choices of a largest coordinate agree by real equality and continuation. We have proved
\[
       G_{\beta+tz}(x)=\frac{A_{\beta+tz}(x/|x|)}{|x|}
             e^{-|x|\rho_{\beta+tz}(x/|x|)}(1+O(\xi/|x|))              \tag{D14}
\]
in a fixed disk in $z$ for $|x|/\xi$ sufficiently large, with a holomorphic relative error. By the real bounds and a uniform Cauchy estimate, the two functions in (D13) divided by their initial values stay close to one in a smaller fixed disk. This gives their nonvanishing, and also that of the inverse axis mass. With the bounded range in D2 of this file, (D14) proves nonvanishing of every pair throughout (D2).

## D5. Derivatives and radii

For $X$ as in (D3), the functions $X(\beta+tz)/X(\beta)$ are uniformly bounded on a fixed disk and tend on its real interval to $(1-z)^b$ by (Q1), (N8) and (O8) with the amplitude estimate. These conclusions hold along any sequence of directions. For $H(0)$ in the amplitude formula the real regular variation follows by the plane integral of V11. Holomorphic uniqueness and Cauchy estimates give (D3). Since the indices are negative for $\xi$ and strictly between zero and one for the other two quantities, the functions or their first derivatives diverge at $\beta_c$ by the real powers and (D3). An analytic disk of radius greater than $t$ would agree by continuation along the disordered interval, which is impossible. This proves the upper bound for the Taylor radii. For (D4), take the log in (D14), choosing the local branch agreeing at $z=0$. Fixed-order positive derivatives of the log amplitude in $z$ are bounded, and the log error has derivatives $O(\xi/|x|)$. Differentiating the rate term and using $\xi\rho_\beta(e)\to1$ proves the first limit. For the second, on differentiating the exponential the only term of degree $k$ in the log derivatives is the $k$-th power of the first log derivative, giving the result.

**Computer-assisted (certified for finite cases) and numerical.** [analytic_mass.py](tests/analytic_mass.py), [output](tests/analytic_mass.txt), tests the harmonic majorant, determinant and quotient reconstruction in a two-mode example, and the complex saddle calculation. See also the Fourier and temperature checks of [A12](scaling/temperature.md) and [the tilted calculation](tests/tilt.txt). A direct differentiation of (O8) on the real interval alone would lack error control. It is the exponentially small error of the *plane* pole estimate that permits the holomorphic extension before the saddle approximation.

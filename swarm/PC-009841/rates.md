# The second-moment exponent and its critical window

**Proved, using the sign certificate of [twocopy.md](twocopy.md).** This refinement concerns the full support event at fixed total $n$, as in that file. In particular it does not infer a sampler from a polynomial bound on collision probabilities. We use the same notation for the rate functions and the limiting $A,B,C$. Set
\[
 \Psi(x)=I_M(x)+I_\alpha(x)/2-I_1(x).
\]
Then for every sequence of typical sectors as specified there,
\[
 \lim_{m\to\infty}\frac1m\log\mathbb E_U L_{n,S}^2
     =-\min_{0\le x\le\rho}\Psi(x). \tag{1}
\]
This rate is strictly positive exactly when $\alpha(3+\rho)<2$.

There is also a finite-size law **at** $\alpha(3+\rho)=2$. Set $r_m=n/m,\ p_m=h/m,\ a_m=k/m$ in this file only. Define
\[
 A_m=r_m(1+r_m/a_m),\quad B_m=r_m(1+r_m),\quad C_m=r_m(1+r_m/p_m),
 \qquad \theta_m=\frac1{C_m}+\frac1{2A_m}-\frac1{B_m}.
\]
If $\sqrt m\,\theta_m\to\lambda\in\mathbb R$, then
\[
 \lim m^{-1/4}\mathbb E_U L_{n,S}^2 =
 \frac B C\sqrt{\frac{2}{\pi A}}\int_0^\infty
 e^{-\lambda y^2-\mu y^4}\,dy,\qquad
 \mu=\frac{2\rho^2+4\rho+1}{2\rho^2(1+\rho)^3(2+\rho)^4}. \tag{2}
\]
For bounded $\sqrt m\,\theta_m$ one may use the varying argument on the right with an $o(1)$ error by compactness. In particular windows of fixed multiples of the standard deviations have polynomially bounded second moment. This scaling is different from the divergence established by testing an increasing number of fixed lengths.

## 1. Exact input spin weights

For $k\ge2$, $n=2s$, put $K=k/2$. Odd $J$ have zero weight. For $J=2l$, $t=s-l$,
\[
 p_I(J)=\frac{(s!)^2\binom{2l}{l}^2}
 {J!\,t!\,\binom{2J}{J}(J+3/2)_t}
 \frac{(K-1/2)_t (K+s)_l}{(K)_s}. \tag{3}
\]
The script [spin_checks.py](spin_checks.py) compares (3) with generating-function and reduced-density calculations.

Here is a derivation. In Fischer's polynomial realization write the two active color vectors as $u,v$ and use $X=u^tu,\ Y=v^tv,\ Z=u^tv,\ D=XY-Z^2$. The input polynomial is $X^sY^s$. We can work in the active dimensions alone since all the color operations act within them. The $O(k)$-invariant polynomials in the two vectors are generated freely by $X,Y,Z$ for $k\ge2$. This follows from the orthogonal invariant theorem and the open set of positive definite Gram matrices of two real vectors. The color raising operator $u\cdot\partial_v$ has invariant highest weight lines spanned by $X^J D^t$ with $J+2t=n$. Indeed the translation $v\mapsto v+cu$ leaves only $X,D$ after localizing at $X$ (set $Z$ to zero), and negative powers of $X$ cannot occur in a polynomial in the three independent variables. At magnetic weight zero the corresponding line is
\[
 F_J=[a^J] (X+2aZ+a^2Y)^J D^t .
\]
Lowering in a spin-$J$ module gives $\|F_J\|^2=\binom{2J}J\|X^J D^t\|^2$, by the same coefficient operation on the monomial of degree $2J$ in the first of two variables.

The squared Fischer norm of $X^J D^t$ is
\[
 4^n J!\,t!(J+3/2)_t(K-1/2)_t(K)_{J+t}.
\]
At $t=0$ this is the ordinary pair norm. The adjoint of multiplication by $D$ is $\Delta_u\Delta_v-(\partial_u\cdot\partial_v)^2$, which preserves highest weights. On $X^J D^t$ it gives
\[
 16t(J+t+1/2)(t+K-3/2)(J+t+K-1)X^J D^{t-1}.
\]
To check the scalar, apply the differential operator at $X=Y=1,Z=0$, using
\[
 \Delta_u=2k\partial_X+4X\partial_X^2+4Z\partial_X\partial_Z+Y\partial_Z^2,\qquad
 \partial_u\cdot\partial_v=k\partial_Z+4Z\partial_X\partial_Y+
 2(X\partial_X+Y\partial_Y)\partial_Z+Z\partial_Z^2,
\]
and exchange $X,Y$ for $\Delta_v$. This proves the norm by induction.

The inner product with $X^sY^s$ divided by its squared norm $4^n (s!)^2(K)_s^2$ equals evaluation averaged over independent **real** unit vectors $u,v$, by the sphere pairing formula in each vector (or averaging the degree-$2s$ polynomial first over rotations). There $Z^2\sim{\rm Beta}(1/2,K-1/2)$. Averaging $F_J$ gives
\[
 \frac{(K-1/2)_t}{(K)_t}\binom{2l}l
 \sum_{j=0}^l \frac{(l^{\underline j})^2}{j!\,(K+t)_j}
 =\frac{(K-1/2)_t}{(K)_s}\binom{2l}l(K+s)_l .
\]
For the sum, multiply by $(K+t)_l$ and use the rising factorial binomial identity, equivalently Chu–Vandermonde. Squaring the overlap and dividing by the two squared norms yields (3).

For use below, set $c_l=\binom{2l}l/4^l$. Duplication rewrites (3) as
\[
 \sqrt\pi(J+1/2)c_l^2
 \frac{\Gamma(s+1)^2}{\Gamma(s-l+1)\Gamma(s+l+3/2)}
 \frac{\Gamma(K)}{\Gamma(K-1/2)}
 \frac{\Gamma(K+s-l-1/2)\Gamma(K+s+l)}{\Gamma(K+s)^2}.
\]
Use a subscript $m$ on rates to substitute $r_m,a_m$ in place of $\rho,\alpha$. Stirling's formula gives uniformly for even $J=o(m)$ with $J\to\infty$, $x=J/m$,
\[
 p_I(J)=(1+o(1))\frac{2\sqrt 2}{\sqrt{\pi A m}}
                 e^{-m I_{a_m,m}(x)/2}. \tag{4}
\]
For instance $(J+1/2)c_l^2\to2/\pi$, and after removing exponential terms the first gamma ratio contributes $s^{-1/2}(1+o(1))$ and the other factors together $\sqrt{K/(K+s)}(1+o(1))$. Uniformly on $0\le J\le c m$ for small fixed $c$, the right hand side without the $1+o(1)$ factor is an upper bound up to a constant. For even $J/m\to x\in(0,\rho)$ the logarithmic rate is exactly $-I_\alpha(x)/2$ by the same formula.

## 2. The mask spin away from the central scale

For general ratios $r_m,p_m$ define $g_m$ by (12) of twocopy.md with $\rho,p$ replaced by $r_m,p_m$ and the constant term replaced by $-2p_m D(1,r_m/p_m-1)$. Thus $g_m(0)=0$. Let $I_{M,m}$ denote its Legendre transform. We use $x=J/m,\ z>0,\ g_m'(z)=x$, and take $t$ at the minimum defining $g_m(z)$. These saddles are smooth locally for $0\le x<\rho$ by the same strict convexity, with $z=0$ at $x=0$. The even function $g_m$ has $g_m''(0)=C_m/2$ as in the derivation of (11) there.

Consider $J/\sqrt m\to\infty$ with $J/m$ converging in $[0,\rho)$. For the one-site law in (8) of twocopy.md use probabilities proportional to $t^{a+b} d_{ab}(z)$, refining the matrix element by the spectral variable $R$ of the spin generator (so the tilt is $e^{zR}$). Let $V(z)$ denote the covariance of $(a,b)$ there, and set $D_*(z)=\sqrt{\det V(0)/\det V(z)}$ with each tilt using its own optimizing $t$. Then
\[
 p_M(J)=(1+o(1))\frac{(2J+1)\sqrt{1-e^{-2z}}}{2\sqrt{2Jm\,g_m''(z)}}D_*(z)
                         e^{-m I_{M,m}(x)}. \tag{5}
\]
In particular for $x\to0$ the prefactor is asymptotic to $(2J+1)/(mC)$.

To prove this, all parameters under consideration stay in compact interior regions of convergence for the site generating function. By symmetry the mean of $(a,b)$ is $(n/h,n/h)$, and $h\mathbb E R=J$. Using coefficient extraction and the two-dimensional Fourier inversion at the mean gives, for $\theta=u/\sqrt m$ with $u$ bounded,
\[
 f_M(\cosh(z+i\theta))=
 e^{mg_m(z)+iJ\theta}D_*(z)
 \big(e^{-g_m''(z)u^2/2}+o(1)\big).
\]
In detail, the tilt factor and normalization give $e^{mg_m(z)}$ times the ratio of an expectation restricted to both sums and the probability of those sums at zero tilt. In the numerator center the third variable $R$. For the first two variables the Fourier integral away from a shrinking neighborhood is controlled after scaling by $\sqrt m$ by an integrable Gaussian. Indeed at zero third frequency the three atoms $(1,1),(1,2),(2,1)$ give a uniform gap outside a neighborhood of zero, which persists for bounded $u/\sqrt m$ as $m$ grows. Near zero the joint covariance is positive definite and the log characteristic function has its quadratic approximation with uniform cubic remainder. Gaussian integration of the two Fourier variables gives the factor $(2\pi h\sqrt{\det V(z)})^{-1}$ and leaves $p_m$ times the conditional Gaussian variance (Schur complement) of $R$, which is $g_m''(z)$. The denominator gives the same prefactor evaluated at zero. For all $|\theta|\le\pi$, the argument using sites of type $(1,2)$ in (11) of twocopy.md bounds the modulus by $O(1)e^{mg_m(z)-c m\theta^2}$, now at the optimizing $t$.

On the contour use the series for $Q^*_J$ there. With $s=z+i\theta$ and bounded $u$, it equals
\[
 (1+o(1))\sqrt{\pi/J}\,e^{-(J+1)s}(1-e^{-2s})^{-1/2}.
\]
Indeed replacing $(J+1)_l/(J+3/2)_l$ by one in the series incurs absolute error in the sum at most $O((1-e^{-2z})^{-1/2}/(Jz))$, by $1-(J+1)_l/(J+3/2)_l\le l/(2J+2)$ and differentiating the binomial series. We have $Jz\to\infty$, $\theta/z\to0$. Insert these estimates in Legendre inversion with $dw=i\sinh s\,d\theta$. After cancellation of $e^{iJ\theta}$, the Gaussian integral gives (5), using $e^{-z}\sinh z=(1-e^{-2z})/2$. The majorant after rescaling relative to the stated prefactor is a constant times $(1+|u|)e^{-cu^2}$, by the contour bound in twocopy.md and $z\sqrt m$ bounded below. This also proves the upper bound
\[
 p_M(J)\le K_0\frac{2J+1}{m}e^{-m I_{M,m}(x)}
 \quad(\sqrt m\le J\le c m)
\]
for small fixed $c$ by the modulus estimates alone.

## 3. Summing the spins

For $J/m\to x\in(0,\rho)$, (3) on even spins and (5) give their exact logarithmic rates. The upper bounds at the endpoints are in twocopy.md. The function $I_M$ is continuous also at $\rho$: it is convex, lower semicontinuous as a supremum, and finite there by $g(z)\ge\rho z-O(1)$. Thus the largest-term upper bound, followed by a lower bound using any even spin converging to an arbitrary interior ratio, proves (1). Near zero the coefficient of $x^2$ in $\Psi$ is $1/C+1/(2A)-1/B$. This is negative exactly on the stated exponential side. On the rest use (13) of twocopy.md.

For the critical window let $\Psi_m=I_{M,m}+I_{a_m,m}/2-I_{1,m}$. The functions are even and analytic near zero with uniformly bounded derivatives of each fixed order by the implicit function theorem. At the limiting critical value we have
\[
 \Psi(x)=\mu x^4+O(x^6).
\]
For a short verification, use the polynomial difference in the proof of (14) in twocopy.md. At criticality $\Psi'(x)=\tfrac12\log(W(+1)/W(-1))$. The first nonzero term of their difference as a polynomial in $b$ is
\[
 4b^3 y^{16}(1+y)^4(2y^2+4y+1),
\]
also checked by [certificate.py](certificate.py). At $b=0$ either term is $y^{18}(1+y)^7(2+y)$. Here $y\to\rho$ and $b\sim\rho z/2\sim x/(2+\rho)$, giving the stated coefficient. Consequently
\[
 \Psi_m(x)=\theta_m x^2+(\mu+o(1))x^4+O(x^6).
\]
For $J=o(m)$ the flat formula and Stirling give
\[
 p_F(J)=(1+o(1))\frac{2J+1}{mB}e^{-m I_{1,m}(J/m)},
\]
also a lower bound up to a positive factor on $0\le J\le c m$ for small fixed $c$. The finitely scaled part $J\le\sqrt m$ contributes $O(1)$ by (9) in twocopy.md. For $\sqrt m\le J\le c m$ use (4), (5) and the corresponding bounds. The summand of (2) of twocopy.md is bounded by
\[
 O(m^{-1/2})\exp(K_1 y^2-\mu y^4/2),\qquad y=J/m^{3/4},
\]
and on compact subintervals of $0<y<\infty$ it is asymptotic on even spins to
\[
 \frac{2\sqrt2}{\sqrt{\pi A m}}\frac BC e^{-\lambda y^2-\mu y^4}.
\]
The remaining $J\ge cm$ are exponentially small by strict comparison in the limiting rates. Taking the Riemann sum on a mesh of $2/m^{3/4}$ proves (2).


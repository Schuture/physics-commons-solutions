# The leading constant for random phases on the grid

**Summary [proved].** For \(L=\log(2/\delta)\ge4000\), take
\[
 n=\left\lceil 24 L/\delta^2\right\rceil,\qquad
 P=25\cdot10^6 n .
\]
There is a smooth separable gap example with cubic cell side in \([P/8,P/4]\) actual midpoint wavelengths and
\[
 W_3(\delta)\ge .026\,\delta^2/L .
\]
In fact the construction yields
\[
 \boxed{\displaystyle
 \liminf_{\delta\downarrow0}\frac{L W_3(\delta)}{\delta^2}
 \ge \frac{(3r_0-2)\pi^2}{-144\log\cos(\pi r_0/2)}
 >.02621,\qquad r_0=7/8 .}                                               \tag{Q1}
\]
This is a lower bound on the supremum. I make no claim about the existence of the limit. The calculation estimates the second moment by comparing the energy gaps with a periodic array on the entire energy axis. I then control changes of that moment under a small exponential tilt. A separate estimate on the curvature of a typical orbit allows sampling at a fixed spacing.

## 1. Second moment at zero tilt [proved]

Use grid II of SHORT.md. Write \(R_0=r_0+2\sigma\le .876\). Use \(k,v,\zeta_i\) from PERIOD.md §2, the density and roots of TILT.md and the uniform linear phase mean \(m=\mathbb E W\). Put \(T_2=\sum_i(a_i^2+b_i^2-2\mu_i^2)\). We will show
\[
 n\operatorname{Var} W\le n\mathbb E W^2\le
 V(R_0)+\frac{102(1+\log n)^2}{n},\qquad
 V(r)=-\frac4{\pi^2}\log\cos(\pi r/2).                                    \tag{Q2}
\]

First,
\[
 \mathbb E W^2=\mathbb E T_2=\frac8\pi\int_{\mathbb R} p^2 v(p)\,dp.        \tag{Q3}
\]
The first equality is (T10) averaged in invariant phase. The second derivative along the flow has mean zero by translation in the linear coordinates. Comparing coefficients in \(C(z)=\mathbb E\prod_i(z-\mu_i)\) gives
\[
 \sum_i\zeta_i^2=\mathbb E\sum_i\mu_i^2-\operatorname{Var}\Big(\sum_i\mu_i\Big)
                 =\mathbb E\sum_i\mu_i^2-\tfrac14\operatorname{Var} W.
\]
Hence \(A_2=\sum_i(a_i^2+b_i^2-2\zeta_i^2)=\tfrac32\mathbb E W^2-m^2/2\). Expand the logarithm of \(k'\) at infinity using its product formula, then integrate. This gives
\[
 k(p)=p-\frac{m}{2p}-\frac{2A_2+m^2}{24p^3}+O(p^{-5}).
\]
Comparing imaginary parts at \(p=\mathrm i Y\) with the Poisson formula of PERIOD.md §2, through order \(Y^{-3}\), proves (Q3).

### 1.1 Energy variable and the negative half-line [proved]

In energy units \(h=1/n\), define
\[
 D=\bigcup_i(na_i,nb_i),\qquad
 u(x)=\begin{cases}\sqrt n\,v(\sqrt{x/n})&x>0,\\0&x\le0,\end{cases}
 \qquad w(x)=\sqrt{\max(x,0)} .
\]
Thus \(u\) is nonnegative, supported on \(\overline D\subset[.124,n+1]\). TILT.md (T9)'s mass identity and (Q3) give
\[
 \int_D u(x)/\sqrt{x}\,dx=\pi n m/2,\qquad
 I:=\int_D w u=\frac{\pi n^2}8\mathbb E W^2 .                            \tag{Q4}
\]
For \(y>0\) let \({\cal P}_y\) denote convolution with \(y/(\pi(x^2+y^2))\), and let \(L_y=(1-{\cal P}_y)/y\). On \(D\) we have
\[
 \lim_{y\downarrow0} L_y u(x)\le\frac1{2\sqrt x}+\frac{nm}{4x^{3/2}} .       \tag{Q5}
\]
To see this, take
\[
 U(z)=\sqrt n\,\operatorname{Im} k(\sqrt{z/n})-\operatorname{Im}\sqrt z
\]
in the upper half-plane. This harmonic function decays at infinity. Its boundary values are \(u\) on the positive axis and, at \(-s<0\), a function \(b(-s)\) satisfying
\[
           0\le b(-s)\le nm/(2\sqrt s).
\]
The latter follows by the Poisson representation for \(\operatorname{Im} k\) and the mass identity. The actual values are bounded near zero by continuity. Thus \(U\) is the Poisson extension of \(u+b\), taking \(b\) zero on the positive axis. This follows by decay and the maximum principle, as in PERIOD.md. The Poisson extension of continuous data vanishing at infinity decays there by cutting off the data outside a large interval.

On \(D\) the inward vertical derivative of \(U\) is \(-1/(2\sqrt x)\), since \(\operatorname{Re}k'\) vanishes on the corresponding momentum intervals. Consequently
\[
 \lim_{y\downarrow0}L_yu(x)
 =\frac1{2\sqrt x}+\frac1\pi\int_0^\infty\frac{b(-s)}{(x+s)^2}\,ds.
\]
The integral with \(b(-s)\) replaced by \(nm/(2\sqrt s)\), including the factor \(1/\pi\), is \(nm/(4x^{3/2})\) by \(s=x t^2\). This proves (Q5). For fixed \(n\), the limit on \(D\) can be integrated against any bounded function. The difference quotients from \(U\) there are bounded by a constant depending on the edges times \(1+\operatorname{dist}(x,\partial D)^{-1/2}\), by the explicit square-root singularities of \(k'\). The other term is bounded by the displayed integral.

### 1.2 A test function from an infinite array [proved]

Let \(c=\cos(\pi R_0/2)>.19\), and put
\[
 F(x)=\frac1\pi\operatorname{arcosh}
       \max\{1,|\cos(\pi(x+r_0/2))|/c\}.
\]
It is 1-periodic, positive on the interiors of the enclosing gaps of length \(R_0\), and zero between them. We use
\[
 \int_0^1 F=-\frac{\log c}\pi=:G,\qquad
 \lim_{y\downarrow0} L_y F(x)=1\quad (F(x)>0),\qquad
 0\le F\le1,\quad |F(x)-F(t)|\le2\sqrt{|x-t|}.                            \tag{Q6}
\]
For the first two, in the upper half-plane write
\[
 A(z)=\cos(\pi(z+r_0/2))/c,\qquad
 B(z)=\pi^{-1}\log|A(z)+\sqrt{A(z)^2-1}|.
\]
Here \(\sqrt{A^2-1}\sim A\) at infinity on the complement of \([-1,1]\). The function \(A\) avoids that segment in the upper half-plane. Thus \(B\) is harmonic there, is periodic in the real direction, has boundary values \(F\), and \(B(x+\mathrm i y)-y\to-\log c/\pi\) uniformly at large \(y\). Its vertical derivative is zero at the boundary where \(F>0\), since \(A\) and the chosen square root are real there. We have \(B(x+\mathrm i y)-y={\cal P}_y F(x)\): the bounded periodic harmonic difference with zero boundary values is zero by comparison on strips of height \(H\) with \(\pm C y/H\), then \(H\to\infty\). Averaging over a period and taking the boundary derivative give the two formulas. Finally use the Lipschitz bound for cosine and \(\operatorname{arcosh}(1+s)\le\sqrt{2s}\), together with concavity of \(\operatorname{arcosh}\) on \([1,\infty)\), for the last bounds.

We have \({\cal P}_y w(x)=\operatorname{Re}\sqrt{x+\mathrm i y}\) by substituting \(t=s^2\) on the positive axis in the Poisson integral. Indeed for \(z=x+\mathrm i y\) one gets \((2/\pi)\operatorname{Im}\int_0^\infty z/(s^2-z)\,ds\), evaluated by the pole at \(\sqrt z\) in the upper half-plane using evenness. In particular \(L_yw\to0\) uniformly on \(\overline D\). The product error satisfies
\[
 \left|L_y(wF)-w L_y F-F L_y w\right|(x)
 \le\frac1\pi\int_{\mathbb R}
 \frac{|w(x)-w(t)|\,|F(x)-F(t)|}{(x-t)^2+y^2}\,dt
 \le\frac{12+2\log(1+x)}{\pi\sqrt x}\quad(x>0).                             \tag{Q7}
\]
For \(d=|x-t|\) use \(|w(x)-w(t)|\le\min(d/\sqrt x,\sqrt d)\). Split into \(d<1\), \(1\le d<1+x\), and the tail. With (Q6) the three integrals are bounded by \(8,2\log(1+x),4\) respectively in units of \(1/(\pi\sqrt x)\).

### 1.3 Testing and conclusion [proved]

By symmetry of the kernel and compact support of \(u\),
\[
        \int_D u L_y(wF)=\int_{\mathbb R}wF L_y u\le\int_D wF L_yu .
\]
All terms are integrable since \(wF\) grows at most as a square root. Outside \(D\) one has \(L_yu\le0\). Apply (Q5)–(Q7) as \(y\downarrow0\). For the left side one needs the limit of \(\int_D uw L_y F\). The singularities of the derivative of \(B\) at enclosing endpoints are at most inverse square root, just as in (Q5), so dominated convergence applies, including when an endpoint coincides with an actual edge. We obtain
\[
 I\le \frac12\int_D F+\frac{nm}4\int_D F/x
             +\frac{12+2\log(n+2)}{\pi}\int_D u/w
 \le \frac{nG}2+40(1+\log n)^2 .
\]
Indeed \(D\) lies in \(n\) enclosing intervals, each having integral \(G\), and \(\int_D F/x\le\log((n+1)/.124)\). For the other terms use (Q4) and \(nm\le4(1+\log n)\) from SHORT.md. Multiplying by \(8/(\pi n)\) proves (Q2).

## 2. Stability under a tilt [proved]

For every real \(\theta\),
\[
    \big|n\operatorname{Var}_{n\theta} W-n\operatorname{Var}_0 W\big|\le320|\theta|.    \tag{Q8}
\]
The tilt subscript is with respect to \(X=\sum_i\mu_i\) as in (T2). For this proof alone scale all the root coordinates and endpoints by \(n\). Write \(Z_i=n z_i(n\theta)\), \(A_i=na_i\), \(B_i=nb_i\), \(R_i=(Z_i-A_i)(B_i-Z_i)\). Dots indicate differentiation in \(\theta\). The mean in the auxiliary law of TILT.md §1, in the new variable \(t\), is \(Z_i\), with exponential factor \(e^{\theta t}\). Continue to denote expectation there by \(E_i\).

The matrix \(T\) of (T4) is unchanged by the scaling. The row bound in SHORT.md is below .77 and the normalized variances are at most .72. Thus
\[
   0\le\dot Z_i/R_i\le.72/(1-.77)<3.2.
\]
For \(t\in[A_i,B_i]\) put
\[
   g_i(t)=t-\sum_{j\ne i}\dot Z_j/(t-Z_j),\qquad
   p_i(t)=\sum_{j\ne i}\dot Z_j^2/(t-Z_j)^2 .
\]
We have \(\operatorname{osc}g_i<4.2\) and \(p_i<20\). Indeed the oscillation of the \(j\)-th fraction is bounded by \(3.2(B_i-A_i)C_{|i-j|}\) by the prefactor bound of (T5). Sum using \(\kappa<.97\). Also \(R_j/|t-Z_j|\le .876\) by canceling the distance to the near edge. At \(d=|i-j|\ge2\) one has the stronger estimate \((.876^2/4)/(d-.876)<.35/d\). Hence \(p_i\le 3.2^2(2\cdot.876^2+2\cdot.35^2\cdot 2/3)<20\).

Differentiating the mean a second time gives
\[
 \frac{\ddot Z_i}{R_i}=\sum_{j\ne i}T_{ij}\frac{\ddot Z_j}{R_j}
 +\frac{E_i\big[(t-Z_i)\{(g_i-E_i g_i)^2-p_i\}\big]}{R_i}.
\]
In fact the first log derivative before normalization is \(g_i\), the second is \(-p_i-\sum_{j\ne i}\ddot Z_j/(t-Z_j)\). Constants in the second normalized log derivative vanish against \(t-Z_i\). The chord for the absolute value gives \(E_i|t-Z_i|\le 2R_i/(B_i-A_i)\), so the last term is bounded by \(2(4.2^2+20)/.874<90\). We conclude
\[
          |\ddot Z_i|\le (.876^2/4)\,90/(1-.77)<80 .
\]
Now (T3) gives \(n\operatorname{Var}_{n\theta} W=(4/n)\sum_i\dot Z_i\). This proves (Q8).

## 3. Sampling the period [proved]

Take \(\sigma=10^{-6}\) and the \(n,P\) in the summary. By SHORT.md §2 we can choose the grid edges so that the exact trajectory has period \(P\). Choose the initial linear phase uniformly. For \(L\ge4000\) and \(|\theta|\le 2\delta\), (Q2) and (Q8) give
\[
                  n\operatorname{Var}_{n\theta} W\le .6625 .
\]
Here \(V(.875002)<.66237\), and \(102(1+\log n)^2/n+640\delta<.0001\). For the numerical constants involving \(V\) one can use \(3.1415926<\pi<3.1415927\), the alternating cosine series through degrees 16 and 18, and
\(-\log x=2\sum_{j\ge0}((1-x)/(1+x))^{2j+1}/(2j+1)\) through \(j=40\) with geometric tail for \(x>.19\), \(x<1\). This gives also \(V(.875)<.66236\). The indicated bounds on \(\pi\) follow by the arctangent identity in example/CERTIFICATE.md.

Integrating the variance bound twice in the log moment generating function for \(W-m\), as in TILT.md after (T7), therefore works up to the Chernoff parameters \(\pm nt/.6625\) at \(t=.3333\delta\). Indeed these correspond to \(|\theta|=2t/.6625<2\delta\) due to the coefficient \(-2\) of \(X\) in \(W\). At \(1000P\) evenly spaced points the failure probability for this threshold is at most
\[
             5.1\cdot10^{10} n\exp(-.3333^2 n\delta^2/1.325)<1/4 .          \tag{Q9}
\]
In the prefactor use \(n\le25 L e^{2L}/4\), and in the exponent \(n\delta^2\ge24L\). The resulting log bound is below \(-13\) at 4000 and decreasing since \(.3333^2\cdot24/1.325>2+1/4000\).

**Why a fixed step suffices.** We bound the curvature along the period using a second, much coarser bound on amplitudes with many more sample points. For both \(W\) and \(T_2\) one coordinate has oscillation at most \(3.6/n\), since \(2(b_i^2-a_i^2)\le 4\cdot1.001\cdot.876/n\). The dependence matrix of NOTES.md §4 has column sums below .97 by the enclosing gaps and SHORT.md §3. The conditional mean martingale thus has ranges at most \(120/n\), giving tail \(2\exp(-nt^2/7200)\) around each mean. Both means have absolute value below \(\delta/2\) by SHORT.md §1 and (Q2)–(Q3).

Use a grid of \(P n^2\) points, with threshold \(80\delta\) about each mean. The chance of any failure is at most
\[
              10^8 n^3\exp(-80^2 n\delta^2/7200)<1/4
\]
by the substitutions of (Q9). On any trajectory the angular speeds are at most \(2\sqrt{1.001}\, n/.124<17n\) by the product argument of NOTES.md §3 applied to the enclosing intervals. Thus both \(W\) and \(T_2\) have physical derivative bounded by \(32n\), using \(2\cdot1.001\cdot17\cdot.876<32\). With no failure on this grid we have absolute values at most \(81\delta\) everywhere, including the change \(32/n<\delta/2\). Now (T10) gives \(|q''|\le 2((81\delta)^2+81\delta)<164\delta\).

There are phases passing both tests by the union bound. Taylor's estimate at both extrema, using distance at most \(.0005\) to the grid of (Q9), gives
\[
               \|q-m\|_\infty\le(.3333+164\cdot10^{-6}/8)\delta<.33333\delta .
\]

### 3.1 The gap [proved]

Put \(\Lambda=1-.3125/n\), \(\lambda_*=\Lambda-3m\), so \(.999999<\lambda_*\le1\). Use the density of SHORT.md §4. Since \(3\cdot.33333<.999999\), it gives an admissible medium. Below \(b_n\) the one-dimensional spectral points have the form \((j+u)/n\) with \(0\le j<n\), \(-\sigma\le u\le .125+\sigma\), and are nonnegative. Adding the integer indices gives distance of the threefold sum from \(\Lambda\) at least \((.3125-3\sigma)/n\). A point at or above \(b_n\) suffices by itself for the same estimate on the high side. By NOTES.md §6 and the endpoint argument of TILT.md §3 we get the stated cell and relative width at least
\[
 \frac{.625-6\sigma}{n(1+\delta)\lambda_*}
 \ge\frac{.624994}{24.0001\cdot1.000001}\frac{\delta^2}{L}
 >.026\frac{\delta^2}{L}.
\]

## 4. Limiting constant [proved]

Keep \(0<\sigma\le .0005\) fixed, use \(P=\lceil25/\sigma\rceil n\) and let \(n=\lceil aL/\delta^2\rceil\) with \(a>36 V(R_0)\). Choose \(0<b<1/3\) and \(V_1>V(R_0)\) so that \(a b^2/(2V_1)>2\), possible by strictness. At threshold \(b\delta\) the same tilt argument is valid with variance constant \(V_1\) for sufficiently small \(\delta\), since \(2b\delta/V_1\to0\). Replace the spacing .001 by the reciprocal of any fixed integer \(M\) large enough that \(b+164/(8M^2)<1/3\). Now \(\log(MP)=2L+O(\log L)\). Thus the first failure probability tends to zero. The curvature test still works because \(a>23\), \(80^2a/7200>6\), and \(\log(P n^2)=6L+O(\log L)\). The continuous contrast bound is admissible since \(\lambda_*\to1\). This gives
\[
 \liminf_{\delta\downarrow0} L W_3(\delta)/\delta^2\ge (.625-6\sigma)/a .
\]
First let \(a\downarrow36V(R_0)\), then \(\sigma\downarrow0\), to obtain (Q1).

## 5. Audit

**Numerical.** See scripts/asymptotic.py and scripts/asymptotic.out. Direct integration in up to four angles tests both moment identities. A separate quadrature in up to 180 gaps tests the integral for \(I\). The code tests both Poisson representations, the periodic array, the product estimate, the twice differentiated root equation, the two grid sizes, the tensor exclusion and the final constants. The negative energy half-line is important here. After taking the square root of energy, the Poisson data there are in general positive. In the computation the bound on those data is approached at large negative energy.

**Dependencies [proved as used].** These calculations use the exact trajectories of NOTES.md and the period, tilt and grid estimates cited in the text. The Poisson calculations are derived here using elementary harmonic and complex analysis. There is no additional external spectral input.

**Limit [heuristic].** The log factor enters at (Q9) and in the corresponding estimate in §4. This argument controls the maximum by summing over samples. It gives no lower bound on the typical maximum or on the smallest possible maximum over phase.

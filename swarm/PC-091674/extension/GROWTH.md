# The rank needed to recover the full collective exponent

**Theorem 14. Proved.** With a fixed positive shared Laplace shift, fixed positive width and efficiency and no residual motion, the minimum per-pair Schmidt rank to recover the full leading exponent is
$$
                          (1/2+o(1))m .
$$
This holds on the interval and the disk. In the passive model of [RANK](RANK.md) the number of additional photons must grow at least linearly, and linear growth suffices. For a shared Gaussian shift the rank required has log growth exponent exactly 1 in $m$. These statements concern measurement resources on individual tagged pairs with arbitrary classical coordination. Joint operations on several pairs can have other resource requirements.

**Subsequent strengthening.** [TRADEOFF](TRADEOFF.md) gives the entire leading curve for Theorem 8, including the same sharp linear rank threshold for shared Gaussian motion. Its argument uses the volume calculations of §2 below. The estimate here also covers the timing mixtures of Theorem 10.

## 1. A uniform converse and the rank threshold

Use Theorem 8 or 10 and the cone of effects from RANK. Let $L_0=\log(m/\Delta)$, $L=m L_0$. In the timing model put $R_1=\max(\Delta,\sigma\sqrt m)$. In either case put $w=R_1/m$, $F_1=w^{2l}$, $\delta=\Delta/R_1=a/w$, $l=\lfloor m/2\rfloor$, $k=m-l$. Let $1\le r\le l+1$ be the allowed rank, $s_0=r-1$. Uniformly in all parameters,
$$
 \boxed{\displaystyle
 \log(\eta n_{[r]})\ge
 2L+\log F_1
 -2s_0\log(1/\delta)-(l-s_0)\log r
 - C L/\log L_0 .}                                               \tag{V1}
$$
One can always also use the unrestricted lower bound. The error in (V1) is $o(L)$ even when the width shrinks arbitrarily fast. At fixed $r$ the bound in RANK has a smaller remainder. In particular all $r=m^{o(1)}$ cost the separable exponent.

**Main examples.** Suppose $\Delta$ and $\eta$ are fixed, there is no residual, and the shared displacement is in the exponential family of Theorem 8 with fixed small positive scale and power $p$. Then $\log(1/\delta)=(1/p)\log m+O(1)$ and the unrestricted and separable coefficients of $L$ are 1 and $1+1/p$. The penalty in (V1), divided by $L$, is at most
$$
      \frac{2s_0}{p m}
       +\left(\frac12-\frac{s_0}{m}\right)\frac{\log r}{\log m}
       +o(1).
$$
For $1\le p<2$, if the cost has coefficient 1 then $\liminf r/m\ge1/2$. Indeed on any violating subsequence the displayed expression is bounded strictly below $1/p$. For $p=2$ the same argument forces $\liminf\log r/\log m\ge1$. Conversely rank $l+O(m/L_0+1)$ suffices to attain coefficient 1 for **all** these examples, by §5 below. This proves the opening statements. In particular the constant $1/2$ is for the Schmidt rank of a refined effect. For the maximum number of extra photons used in passive optics we obtain the order of growth, without identifying its optimal constant.

The proof uses an analytic estimate for a moving polynomial space. At a generic point, the first $r$ derivatives distinguish any $r$-dimensional space of univariate polynomials. A qualitative rank statement can be inadequate at photon counts exponential in $m\log m$. The next estimate controls sensitivity even when the polynomials are almost indistinguishable. Its leading cost per logarithmic scale is **at most $r-1$**, with no rank-dependent factor on this term.

## 2. Varying the scale of Taylor coefficients

Fix $1\le q\le r\le D$ and a $q$-dimensional space of univariate complex polynomials of degree $\le D$. For $t\in\mathbb C$ and $0<h\le1$ define a vector of scaled derivatives
$$
       J_h(t)f=\left(\frac{h^j}{\sqrt{j!}} f^{(j)}(t)\right)_{j=0}^D .
$$
It is injective. Set $\rho=1/(\sqrt r\log(3D))$. For every $0<\delta\le\rho$ there is a subset of the unit disk of area at least $\pi/2$ on which **all** the polynomials in this space satisfy
$$
 \|J_{\rho/\sqrt D}(t)f\|\le
          e^{CD}(\rho/\delta)^{r-1}\|J_{\delta/\sqrt D}(t)f\| .    \tag{V2}
$$
The numerical constant is independent of the space and rank. The area is in the **complex** plane. No complex coordinate has to be physically prepared.

### Derivative matrices and volume

Let $N$ on $\mathbb C^{D+1}$ be the lowering matrix $N e_j=\sqrt j\,e_{j-1}$ with $Ne_0=0$. Thus $N^*N=\operatorname{diag}(0,1,\ldots,D)$, $NN^*-N^*N\le I$ and
$$
 \partial_t J_h(t)=N J_h(t)/h,\qquad
       \partial_{\log h}\log\|J_h(t)f\|=
                 \frac{\|N J_h(t)f\|^2}{\|J_h(t)f\|^2}            \tag{V3}
$$
for nonzero $f$. The first derivative here is holomorphic. The second identity follows by differentiating the sum of squares.

Choose a basis orthonormal in monomial coefficient norm and scale its members separately by factors in $[1,2]$. Write $A(t)$ for the matrix of their $J_h(t)$ columns at fixed $h$, $\sigma_1\ge\cdots\ge\sigma_q>0$ for its singular values, and
$$
 g_i=\log\sigma_i,\qquad \Phi_j=\sum_{i=1}^j g_i,\qquad \Phi_0=0 .
$$
The scalings can be chosen so the singular values are distinct for almost every $(t,h)$. At $(0,1)$ the columns have full rank. Scaling them by successively sufficiently small positive factors makes the eigenvalues of the Gram matrix distinct, by continuity when appending one small independent column at a time. Thus the discriminant polynomial in the scalings is nonzero and cannot vanish on the whole open cube $(1,2)^q$. Fix a permitted choice. The discriminant in $\operatorname{Re}t,\operatorname{Im}t,h$ is then a nonzero real polynomial. Its zero set has measure zero by induction and Fubini. This argument is unnecessary for $q=1$.

On $|t|\le3$ all $|g_i|\le M=C D\log(3D/h)$. Indeed unscaled translations of coefficient vectors by $\pm t$ have operator norms $\le e^{CD}$ by the binomial formula. The remaining diagonal factors are $h^j\sqrt{j!}$, with both them and their reciprocals bounded by $e^M$ after adjusting the constant.

For a fixed $q\times j$ isometry $V$ put $B=A V$ and
$$
       b_V(t)=\tfrac12\log\det(B^* B).
$$
Then $\Phi_j=\max_V b_V$. This follows by the singular value decomposition and expansion in minors, with equality on the top right singular space. For $P$ the orthogonal projection onto the range of $B$, direct differentiation gives
$$
 \partial_t b_V=\frac{\operatorname{tr}PN}{2h},\qquad
 \Delta_t b_V=\frac{2}{h^2}\|(I-P)N P\|_{\rm HS}^2 .             \tag{V4}
$$
Here $\partial_t=(\partial_{\operatorname{Re}t}-i\partial_{\operatorname{Im}t})/2$ on real functions, and $\Delta_t$ is the plane Laplacian. Indeed differentiate the log determinant using $B'=NB/h$ and $P=B(B^*B)^{-1}B^*$. The other derivative satisfies $\partial_{\bar t}P=P N^*(I-P)/h$. This proves (V4).

### Two integral bounds

Each $\Phi_j$ is continuous subharmonic by (V4) and the mean inequality at a maximizing $V$. Its plane Laplacian has total mass at most $2\pi jD$, in the following elementary sense. Smooth the function by convolution with any nonnegative smooth radial unit-mass kernel of radius at most 1. The smoothed function still satisfies the mean inequality, hence has nonnegative Laplacian by the second-order Taylor formula. At large $|t|$ it is at most $jD\log(1+|t|)+O(1)$ because the entries are polynomials of degree at most $D$. The derivative of its circular mean at radius $R$ equals the integrated Laplacian on the disk divided by $2\pi R$ by the divergence theorem. If the mass on any disk centered at zero exceeded $2\pi jD$, integration to infinity would contradict that growth. On open regions where $\Phi_j$ is smooth this same integral bound passes to its ordinary Laplacian by shrinking the smoothing radius and using Fatou's lemma.

Take any $h$ for which the singular values are distinct almost everywhere. At each regular point let $u_i$ be ordered left singular vectors, and $P_j$ the projection onto the first $j$. The functions $\Phi_j$ are smooth near this point by the implicit function theorem on simple eigenvalues. In (V4) freeze a maximizing $V$ at this point. Then $\Phi_j-b_V$ has a local minimum zero, so gradients agree there and $\Delta_t\Phi_j\ge\Delta_t b_V$. In particular
$$
  \int_{|t|\le1}\|(I-P_j)NP_j\|_{\rm HS}^2\,d^2t
       \le \pi h^2 jD,\qquad
        |u_i^*N u_i|=h|\nabla g_i| .                             \tag{V5}
$$

A second bound uses the ordering of the singular values. We have
$$
         \int_{|t|\le1}\sum_{i=1}^q|\nabla g_i|^2\,d^2 t
                     \le C q D^2\log^2(3D/h).                    \tag{V6}
$$
To see it, smooth all $\Phi_i$ by the **same** kernel as above and use the corresponding differences $g_i$, keeping the notation for their smooth versions. The $g_i$ remain ordered by positivity of convolution and bounded by $M$ on the radius-two disk. With a nonnegative smooth cutoff $\chi$ supported there and equal to one on the unit disk, integration by parts gives
$$
 \begin{split}
 \int\chi\sum_i|\nabla g_i|^2
 &=\tfrac12\int(\Delta_t\chi)\sum_i g_i^2-\int\chi\sum_i g_i\Delta_t g_i,\\
 \sum_i g_i\Delta_t g_i
 &=\sum_{i=1}^{q-1}(g_i-g_{i+1})\Delta_t\Phi_i+g_q\Delta_t\Phi_q .
 \end{split}
$$
The sum of gaps times Laplacians is nonnegative. Thus the first integral is bounded above by $C q M^2+C M qD$ using **only the last** Laplacian mass in the second term. Let the smoothing radius go to zero on the regular set and use Fatou. This proves (V6). A bound on each log singular value separately could cost an extra factor $q$.

### A trace cancellation

Write $P=P_q$. In the $u_i$ basis, the sum of squared entries of $PNP$ strictly below the diagonal is bounded by $\sum_{j<q}\|(I-P_j)NP_j\|_{\rm HS}^2$, since each entry crosses at least one cut. The sum strictly above it is bounded by $\sum_{j<q}\|P_j N(I-P_j)\|_{\rm HS}^2$. But
$$
 \|P_jN(I-P_j)\|_{\rm HS}^2-\|(I-P_j)NP_j\|_{\rm HS}^2
            =\operatorname{tr}P_j(NN^*-N^*N)\le j .
$$
Consequently
$$
 \operatorname{tr} P N^*N
   \le \frac{q(q-1)}{2}
       +2\sum_{j=1}^q\|(I-P_j)NP_j\|_{\rm HS}^2
       +\sum_{i=1}^q |u_i^* N u_i|^2 .                            \tag{V7}
$$
For **any** unit vector $v$ in the range of $P$, its $q-1$ orthogonal companions contribute at least $(q-1)(q-2)/2$ to this trace. Indeed the diagonal of their projection has entries between 0 and 1 summing to $q-1$, and the diagonal weights of $N^*N$ are $0,\ldots,D$. Subtract this minimum. The first term on the right of (V7) now costs only $q-1$. This cancels a quadratic rank term, with the exact coefficient of the linear remainder.

Let $E(t,h)=(\|NP\|_{\rm op}^2-(q-1))_+$. Combining (V5)–(V7) gives
$$
 \int_{|t|\le1} E(t,h)\,d^2t
       \le C h^2 q D^2 \log^2(3D/h)
$$
using $q\le D$. This holds for almost every $h$ and $E$ is continuous since $A$ has full rank. Integrate against $dh/h$ from zero to $\rho/\sqrt D$. The bound is at most $CD$ since $q\le r$, $\log(3D\sqrt D/\rho)\le C\log(3D)$ and $\int_0^1 u(1+|\log u|)^2du$ is finite. Thus on a subset of centers of area at least $\pi/2$, the integral of $E$ is at most $C'D$. Apply (V3) to each fixed polynomial and integrate between the two scales. This proves (V2), simultaneously for the whole space.


## 3. Using the estimate on a thin diagonal

First take $R=R_Z>\Delta$ and remove residual motion. Use the notation of RANK §§3–4, in particular $w=R/m$, $\delta=\Delta/R$. For a vector of Schmidt rank at most $r$ and the fixed translation $z$ put
$$
 T(x,y)=\langle v,e_{z+Rx}\otimes e_{z+Ry}\rangle,\qquad
 S^2=\langle v,(L_z\otimes L_z)v\rangle,\qquad
 P^2=\mathbb E |T(Y+b+\delta U,Y+b+\delta V)|^2 .                \tag{V8}
$$
Here $P$ is now an rms, $Y$ is uniform in the small fixed box, $U,V$ have the negative image law independently, and $|b|\le1$ is any fixed shift. All three draws are independent. The signed difference $d(z)$ at the fixed shift as in RANK is the integral of $|T(\delta U,\delta V)|^2$ against the difference of the two product laws. We must control arbitrarily small probabilities. The total absolute coefficient sum of $T$ at degree $j$ is at most $S(CR)^j/j!$ as in RANK.

For any $D\ge C''m$ truncate $T$ in a rectangle through degree $D$ separately on each side. This retains the rank bound on the coefficient matrix. On any fixed complex box containing the arguments of (V8) and all $(\delta U,\delta V)$, the error is at most $S(C'R/D)^D$ by summing over combined degrees above $D$. Call the polynomial $Q$. The coefficient sum of
$$
                          Q(Y+b+\delta U,Y+b+\delta V)
$$
in three vector variables is at most
$$
              e^{CD}\left[P+S(C'R/D)^D\right].                   \tag{V9}
$$
This follows from the coefficient bound on a fixed product box from THEORY §2, since the testing law dominates a constant times uniform volume there. In particular the supremum on any fixed complex box satisfies the same estimate with a different exponential constant.

**Very small probabilities.** Assume $S>0$. For $P\le e^{-8L} S$,
$$
       \sup_{|U|,|V|\le1}|T(\delta U,\delta V)|
                          \le e^{Cm} S^{1/4}P^{3/4}.
$$
To see it, set $Y=-b$ in (V9) and use the truncation error. When $P=0$, let $D\to\infty$. Otherwise use $D=\lceil C_1 m+c_1\log(S/P)\rceil$, taking $c_1$ small enough that $e^{CD}\le e^{C_2m}(S/P)^{1/4}$ with the constant of the supremum bound. Then take $C_1$ so large that $C'R/D\le e^{-1/c_1}$, making the error at most $P$. Squaring gives $|d(z)|\le e^{Cm-4L}SP$, sufficient for (V11) below.

**All other probabilities.** Now take
$$
                D=\lceil 40 L/\log L_0\rceil,\qquad
                \rho=1/(\sqrt r\log(3D)) .
$$
For sufficiently large $m$, $D\ge C''m$ and $\log(D/(C'R))\ge(\log L_0)/2$ since $R\le m$. Thus the error is at most $S e^{-20L}\le P$. Assume $\delta\le\rho$ for now. For real $x_0,v_0$ with coordinate moduli at most one take the line $B(t)=x_0+t v_0$. The polynomials
$$
                            f_t(u)=Q(B(t),B(u))
$$
as functions of $u$ belong to a common space of dimension $\le r$ for all complex $t$, by the coefficient rank bound. Omit the zero case. In (V9) set $Y=B(t)-b$, $U=0$, $V=s v_0$ and vary $s$ on its complex unit disk. Cauchy's formula for the coefficient of $s^j$ gives
$$
                  |f_t^{(j)}(t)|\le e^{CD} P\, j!\delta^{-j}
                              \quad (|t|\le1).
$$
Thus $\|J_{\delta/\sqrt D}(t)f_t\|\le e^{CD}P$ using $\sqrt{j!}\le D^{j/2}$ for $j\le D$. On the good set of (V2),
$$
              |Q(B(t),B(t+\rho))|\le e^{CD}(\rho/\delta)^{s_0}P.
$$
Indeed the cost of evaluation at $t+\rho$ from the coefficients at scale $\rho/\sqrt D$ is at most $(\sum_j D^j/j!)^{1/2}\le e^{D/2}$ by Cauchy–Schwarz.

The expression inside absolute values is a polynomial of degree at most $2D$ in $t$. Control on a subset of the complex unit disk of area $\ge\pi/2$ gives control at zero with multiplier $e^{CD}$. For any root $\alpha$, the average over that subset of $\log|t-\alpha|$ is at least $\log\max(1,|\alpha|)-C$, by integrability of the negative log on the unit disk about $\alpha$, and the pointwise bound for $|\alpha|\ge2$. Factor the polynomial, sum and compare with its value at zero. Thus the same bound holds for $Q(x_0,x_0+\rho v_0)$ for every real $x_0,v_0$ in the indicated cubes. In particular the two arguments may be chosen independently in a real box of radius $\rho/2$. Rescale and use the coefficient bound of THEORY §2. For $i\le D$ we obtain for the full function $T$
$$
 \sum_{|I|+|J|=i}|[x^I y^J]T|
        \le e^{CD}(\rho/\delta)^{s_0}\rho^{-i} P .               \tag{V10}
$$
For $i>D$ the bound follows directly by the absolute coefficient tail, since $S e^{-20L}\le P$ and $\rho\le1$. This recovers the actual coefficients of the entire function, with no remaining additive error.

In the expansion of the signed contrast, order the two amplitude coefficient degrees $i\le j$, with $i+j\ge m$ by moment matching. Then $j\ge k$. Use the sum bound $S(CR)^j/j!$ on the larger degree and (V10) on the smaller one. Since $i-l\le i+j-m$,
$$
             \delta^{i+j}\rho^{-i}\le\delta^m\rho^{-l}.
$$
The sum over $j\ge k$ of $(j+1)(CR)^j/j!$ is at most $e^{Cm}w^k$ by (P2) of PAIRS with a larger base. The signed measure has bounded variation norm and the monomials on the unit ball are bounded by 1. Consequently
$$
 |d(z)|\le e^{CD}\delta^m w^k\,\delta^{-s_0}\rho^{-(l-s_0)}SP .    \tag{V11}
$$
The very small probability case also satisfies this since $\delta^m w^k=a^m w^{-l}\ge e^{-L}$.

## 4. Testing and loss

Use (V11) in place of (W5) in RANK §4. With the same choices of $b$ (called $h$ there), $P_*,g$, we have $\int P^2\,dP_*\le e^{Cm}\operatorname{tr} S_- E$ for the pair effect $E=|v\rangle\langle v|$ and negative state $S_-$. Also $\int S^2 g^2\,dP_*$ pairs $E$ with the positive trace-class integral of $L_z\otimes L_z$ in that proof. Its trace is bounded by a constant. Thus after squaring and integrating by Cauchy–Schwarz the squared difference inequality there has a witness of trace at most
$$
       e^{CD} a^{2m} w^{-2l}\delta^{-2s_0}\rho^{-2(l-s_0)}.        \tag{V12}
$$
Tensorization over pairs and averaging erasures as in PAIRS §2 proves (V1), since $2\log(1/\rho)=\log r+2\log\log(3D)$ and $m\log\log(3D)\le C D$ (use $\log D\le C L_0$).

If $\delta>\rho$, then $\delta^{2l}\ge\delta^{2s_0}\rho^{2(l-s_0)}$, so the clean bound suffices. One may use the two-independent-photon factorization in TIMING §2 at zero displacement and apply the common motion by local random unitaries. This gives (V12) without using (V11). Restore independent residual motion as in RANK. If $R_1=R_2$, the unrestricted lower bound already proves (V1). For Theorem 10 condition on the hidden variance fraction and use the case split at $1/2$ as in RANK §4. In its common-motion case the radius is within constant factors of $R_1$ or the clean bound suffices. In the other case use the independent Gaussian factorization. The changes to (V12) cost at most $e^{Cm}$ uniformly, giving (V1).

## 5. Attainment with half as many Schmidt terms as degrees

Suppose $G=0$ in Theorem 8. Use [PAIR_OPTICS](PAIR_OPTICS.md) with the following two changes. First, in (P7) use even $j$ only through
$$
             J=2l+2\lfloor B m/L_0\rfloor , \qquad w=a .
$$
With no residual, $q(t)=t^j/(j!\,a^{j/2})$ is exact. In PAIR_OPTICS §1 we need just the base kernels for constant and linear center response averaged over $Z$, with $h=j/2$ derivatives on each side. There is no subsequent correction for residuals. Their root second moment costs are $e^{Cm}$ by (O1), and their operator norms are at most $e^{Cm}a^{-J/2}$ by (P8). The point means agree with the two targets through total order $12m$, hence in particular through $J+1$, with point bias at most $e^{Cm}a^{-J/2}a^{J+2}$ by Taylor. This gives exactly (T5) in TIMING at $w=a$ and the same $J$, including the stated independence of deterministic constants from $B$ for large $m$. The truncated fit and the even and odd tail proof there use only this error bound and the identities for the transforms, so they prove achievability for sufficiently large fixed $B$. This argument permits arbitrarily fast decrease of $\Delta$.

Second, polarize the outer products of the base kernels **before** differentiation, separately on each rail. For example a local dyad $|x\rangle\langle y|$ is a sum of the four projectors of unnormalized vectors $x+i^b y$, with coefficients $i^b/4$ for $0\le b<4$. Products of local dyads therefore use at most 16 products of such projectors. Take real parts of the total coefficients, since the kernel is Hermitian. The local functions are sums of at most two of the monomial times cutoff factors used there. Each product vector $f$ is separable between rails. Applying $m^{-h}\partial^h$ to it gives a vector of Schmidt rank at most $h+1$ by the binomial expansion. The same vector occurs on the bra and ket. The norm and point-response bounds (O1) hold with an extra factor at most 4 by expansion back into monomials. The normalized projector cost analysis in PAIR_OPTICS thus holds unchanged, including for near cancellations. Every refined success effect uses rank at most $l+1+\lfloor Bm/L_0\rfloor$.

For clarity, the **failure** effects of these tests too admit the required refinement. For a unit vector $\psi=\sum_{i=1}^s c_i |i,i\rangle$ the complement $I-|\psi\rangle\langle\psi|$ splits into product basis vectors outside the indicated diagonal span and an orthonormal basis in that span orthogonal to $\psi$, each of rank at most $s$. For a success probability scaled by a number in $[0,1]$ add the missing fraction of the projector to failure. Local aperture rejection has product effects. No feedforward between different pairs is needed. The optical implementation with the linear cap in PAIR_OPTICS realizes these probabilities including failures, with only polynomial overhead in the incident plus ancillary count. This proves the upper resource statement.


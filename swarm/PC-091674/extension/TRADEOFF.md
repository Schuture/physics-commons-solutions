# Photon cost at every interference rank

**Theorem 16. Proved.** The two extremes of a collective advantage are connected by a linear interpolation of their logarithmic costs. The interpolation variable is the number of Schmidt terms available in a two-input projection. This strengthens [GROWTH](GROWTH.md), both its converse and its attainment, using derivatives in **both** variables and a receiver that measures mixed moments before deblurring. It includes residual independent motion.

## 1. Statement

Use the interval or disk, exponential-power, bounded uniform or zero motions, independent pairs and arbitrary efficiency of [PAIRS](PAIRS.md). The shifts are $Z+G_1,Z+G_2$ with independent $Z,G_1,G_2$ and the same law for $G_1,G_2$. Use the closed cone of measurements in [RANK](RANK.md), with arbitrary classical coordination and per-pair Schmidt rank at most $r\ge1$. Put
$$
  w_i=R_i/m,\quad s=\min(l,r-1),\quad
  F_{[r]}=w_1^{2(l-s)} w_2^{2s},\qquad
  a=\Delta/m,\quad L_0=\log(1/a),\quad L=m L_0 ,
$$
where $R_1=\max(\Delta,R_Z,R_G)$, $R_2=\max(\Delta,R_G)$, $l=\lfloor m/2\rfloor$. Thus $a\le w_2\le w_1\le1$, $F_1=w_1^{2l}$, $F_2=w_2^{2l}$. Then uniformly in all the indicated parameters,
$$
  \boxed{\displaystyle
  \log n_{[r]} =
     2L-\log\left(\eta/F_1+\eta^2/F_{[r]}\right)+o(L).}            \tag{I1}
$$
The upper bound uses a polynomial number of optical settings, with no coupling across pairs. For example at fixed positive $\Delta,\eta$ with fixed nonzero shared displacement scale of power $p$, no residual and $r/m\to\alpha$, the coefficient of $L$ is
$$
                  1+\frac{(1-2\alpha)_+}{p}.                      \tag{I2}
$$
Rank $l+1$ already gives the full leading gain. For **every finite $p$** the full gain requires $r\ge(1/2-o(1))m$. Gaussian and Laplace motions both have this threshold. In the more general formula, use of pairs gives enough information to beat the one-member method at leading order only when $\eta$ is large enough compared with $(w_2/w_1)^{2s}$. Even a large common shift helps little if the independent residual has nearly the same log radius.

As in C2, our upper construction can use a hard cap of $128(s+1)$ separately supplied single photons per attempt in passive optics with ideal downstream operations and stored heralds, at polynomial overhead. Conversely $q$ auxiliary photons per attempted pair give $r\le q+2$ in the passive model of C4. The exact linear interpolation is in **measurement rank**. For a sharp ancillary count at leading log precision, including detector loss and noise, see [PASSIVE](PASSIVE.md).

The proof has two parts. Sections 2–4 establish an estimate for any very small two-input probability, with a uniform loss of $\exp(o(L))$. It is important that the estimates be relative for such outcomes. Sections 5–7 give the matching receiver, including a way to avoid unstable inversion of high mixed moments.

## 2. A uniform lower bound for the volume of a Taylor map

Let $\mathcal V$ be a $q$-dimensional subspace of univariate polynomials of degree at most $D$, $1\le q\le D$. Use the Euclidean coefficient norm in the monomial basis and any orthonormal basis $f_1,\ldots,f_q$ of $\mathcal V$. Write
$$
    A_{\mathcal V}(t)=( f_i^{(j)}(t)/j! )_{0\le j<q,\ 1\le i\le q}.
$$
On a subset of the complex unit disk of area at least $3\pi/4$ we have
$$
                |\det A_{\mathcal V}(t)|\ge e^{-CqD} .             \tag{I3}
$$
The constant is absolute. This bound concerns a product of singular values. Controlling the very smallest by this determinant alone would give too large a cost.

### Proof of (I3)

Use the map $J_h(t)$, lowering matrix $N$ and projection $P$ of C5 §2. The bounded column scalings used there to ensure simple singular values can be retained. They do not affect the range. On $0<h\le1/\sqrt D$ one can sharpen the bound $M$ on the log singular values on $|t|\le3$ to
$$
                     M=C D(1+|\log(h\sqrt D)|).
$$
Indeed translation of coefficients in either direction costs at most $e^{CD}$ and the remaining diagonal $h^j\sqrt{j!}$ is decreasing in $j\le D$ with last entry at least $(h\sqrt D)^D e^{-CD}$. By (V5), the proof of (V6) with this $M$, and (V7),
$$
 \int_{|t|\le1}\left(\operatorname{tr} P N^*N-\frac{q(q-1)}2\right)\,d^2t
       \le C h^2 q D^2(1+|\log(h\sqrt D)|)^2 .                    \tag{I4}
$$
Indeed the cut terms cost at most $C h^2 q^2 D$ and the diagonal terms at most $C h^2(q M^2+M qD)$. The integrand is nonnegative by the minimum trace of a rank-$q$ projection against $\operatorname{diag}(0,1,\ldots,D)$.

Let $V(t,h)$ be the Euclidean $q$-volume of the columns $J_h(t)f_i$, without the optional scalings. Differentiating the log Gram determinant in $\log h$ gives
$$
    \partial_{\log h}\log V(t,h)=\operatorname{tr}P N^*N .
$$
Integrate (I4) against $dh/h$ from zero to $1/\sqrt D$. The result is bounded by $CqD$. Outside a set of area at most $\pi/4$ the integral of the nonnegative excess at $t$ is at most $C' qD$. At $h=1/\sqrt D$ we have $V\ge e^{-CqD}$ by the improved bound on $M$. Thus on that good set, for all $0<h\le1/\sqrt D$,
$$
          V(t,h)\ge e^{-CqD}(h\sqrt D)^{q(q-1)/2}.
$$
Divide by $h^{q(q-1)/2}$ and let $h\downarrow0$. In the squared volume sum over minors the unique lowest index sum is $0+1+\cdots+(q-1)$. The limit is $|\det A_{\mathcal V}(t)|\prod_{j=0}^{q-1}\sqrt{j!}$. The product is at most $D^{q(q-1)/4}$. This proves (I3).

## 3. Many small singular values at once

Let $Q(x,y)$ be a polynomial in two scalar variables of degrees at most $D$ on each side. Write $M$ for its bivariate coefficient matrix, of rank $\le r$. The norm of a matrix here is its spectral norm. Fix $0<\beta<1/10$ and let $B=\lceil\beta D\rceil$, $K=r+4B\le D$. Suppose
$$
 \left|\frac{\partial_x^i\partial_y^j Q(t,t)}{i!j!}\right|\le \epsilon
             \quad\text{for }i+j<K,\quad |t|\le1                 \tag{I5}
$$
on the complex disk. Then
$$
              \|M\|\le \exp\{C_\beta D\}\epsilon .              \tag{I6}
$$

To prove it let $q\le r$ be the current nonzero rank, and take a singular value decomposition $M=U\Sigma V^*$ with $q$ columns in each isometry. They specify polynomial spaces with bases given by the columns of $U$ and $\overline V$. Take the same $t$ good for both in (I3). At this $t$ the matrix of the first $q$ Taylor rows in both variables is $A\Sigma H^{\mathsf T}$ with $A,H$ the two matrices of (I3). Both have norm at most $e^{CD}$ by the binomial formula.

At most $B$ singular values of either matrix can be smaller than $\exp[-C_1D(1+r/B)]$ for a sufficiently large absolute $C_1$, by (I3) and the norm bound. Replace those small values by the threshold to get $\widetilde A,\widetilde H$ with inverses of norm at most $\exp[C_1D(1+r/B)]$. The change in $A\Sigma H^{\mathsf T}$ has rank at most $2B$. By (I5), at least $\min(4B,q)$ entire first rows of $A\Sigma H^{\mathsf T}$ have entries at most $\epsilon$, since $q\le r$. If $q\ge4B$, zero those rows. After including the rank-$2B$ change, $\widetilde A\Sigma\widetilde H^{\mathsf T}$ is within $q\epsilon$ in norm of rank at most $q-2B$. Inverting and multiplying by the original isometries shows that $M$ can be approximated by rank at most $q-2B$ with norm error at most $\epsilon\exp[C_2D(1+r/B)]$.

Use this approximation as the next matrix. The bound (I5) increases by at most the error times $e^{CD}$, because every Taylor row through degree $D$ has at most exponential norm. For $q<4B$ the entire $q$-square Taylor matrix is small. If $q\ge4$ make the same replacement with threshold parameter $\lfloor q/4\rfloor$ in place of $B$ and $q$ in place of $r$ **in the threshold only**. This reduces the rank to at most $q/2$ at a cost $e^{CD}$. Stop as soon as the rank is below $c_\beta D$, for a sufficiently small positive constant depending only on $\beta$. This takes only a bounded number of operations depending on $\beta$. The norm errors so far and the increased bound (I5) are at most $\epsilon e^{C_\beta D}$. Bounded degrees can always be treated by (I3) and the full inverse bound once $q<4B$, since constants may depend on $\beta$.

Halving all the way down to rank one could cost $\exp(CD\log D)$, too large for the imaging problem. The following argument finishes with a single bound at small linear rank.

### Lemma. A high-order diagonal zero forces robust linear rank

For a bivariate polynomial $P$ of bidegree at most $(D',D')$, write $\|P\|_{\rm c}$ for the largest absolute coefficient. Fix $0<\nu\le1$. Suppose $P\ne0$ is divisible by $(x-y)^k$, where $k\ge\nu D'$. Any bivariate polynomial $Q_0$ of the same degree bounds with
$$
       \|Q_0-P\|_{\rm c}\le e^{-C_\nu D'}\|P\|_{\rm c}             \tag{I7}
$$
has coefficient rank at least $c_\nu D'$. Constants can be chosen positive and uniform in $D'$. Only scalar **complex** evaluations of a polynomial are used in this proof.

**Step 1. Local logarithmic shape.** Normalize $\|P\|_{\rm c}=1$, put $N=D'$ and fix a small $\varepsilon>0$ depending only on $\nu$. There are $|t_0|\le1$, $R\in[c_\varepsilon,1/8]$, $\nu\le b\le1$ and $|c|\le C_\varepsilon$ so on the four-real-dimensional ball $\mathcal B$ of radius $1/4$ about $(0,1)\in\mathbb C^2$,
$$
 \begin{split}
 u(X,Y)&=N^{-1}\log|P(t_0+RX,t_0+RY)|,\\
 v(X,Y)&=c+b\log|Y-X|,\qquad
                     \int_{\mathcal B}|u-v|\le\varepsilon.        \tag{I8}
 \end{split}
$$
In fact write $p(t,d)=P(t,t+d)$. For fixed $t$ outside a finite exceptional set, $p(t,d)$ has at most $N$ roots in $d$, counting multiplicities, including at least $k$ roots at zero. Fix a radius $R\le1/8$. For a root $\alpha$ of modulus $\le R$ replace $\log|R w-\alpha|$ by $\log R+\log|w|$, and for larger roots by $\log|\alpha|$. On $|w-1|\le1/2$ the integrated absolute error per root is at most
$$
             C\min(|\alpha|/R,R/|\alpha|),
$$
defined as zero at the origin. This follows by the logarithm series for ratios below $1/4$, and local integrability of $\log|w|$ on bounded disks for comparable sizes. The same estimate holds integrated on $\mathcal B$ for $w=Y-X$, by Fubini. Over radii $R_j=2^{-j}/8$, $1\le j\le J$, these errors sum to at most $C$ per root by the geometric series. After dividing by $N$, the average error over the radii is at most $C/J$, for every such $t$. The proposed approximant is $c+b\log|w|$ with $b$ the fraction of the $N$ slots occupied by roots of modulus at most $R$.

Replacing $t$ in $p(t,Rw)$ by $t+R X$ costs at most $C R$ in integrated absolute difference of the **normalized** logarithms averaged over $|t|\le1$ and $\mathcal B$. Indeed for each $w$ outside a null set factor in $t$, of degree at most $2N$. For any root the integrated difference under translation by $R X$ is at most $C R$, by integrating $|t-\alpha|^{-1}$ on translated disks along the segment. The exceptional lines through a root have measure zero. The leading coefficient is unchanged. This proves the assertion, and the average of these costs over the radii is also at most $C/J$.

Finally some coefficient of $p$ has modulus at least $e^{-CN}$ by the inverse substitution. Choose its power of $d$. The corresponding coefficient polynomial in $t$ has averaged normalized log modulus at least $-C$ on the unit disk. To see this factor it and use $\int_{|t|\le1}\log|t-\alpha|\,d^2t/\pi\ge\log\max(1,|\alpha|)-C$ and the product bound on coefficients by expanding. All coefficients of $p(t,\cdot)$ on that disk have modulus at most $e^{CN}$. Thus on at least half the disk the selected coefficient has modulus at least $e^{-C'N}$. There the constant $c$ above is bounded in absolute value by $C+|\log R|$ with a larger $C$. Indeed the unnormalized constant equals the log of the product of the absolute leading coefficient with $\prod_\alpha\max(R,|\alpha|)$, which is the circular mean of $\log|p(t,R e^{i\theta})|$ by the same log identity as (M3). It is bounded below using the selected coefficient and expansion of the factors, and above by the circular supremum. Taking $J$ large depending only on $\varepsilon$, the two averaged errors give a pair $t_0,R$ with these properties and (I8).

**Step 2. Contacts with quadratic upper bounds.** Write $e=u-v$ on $\mathcal B$. It is subharmonic there in four real dimensions, possibly $-\infty$ at zeros, and smooth wherever finite. Indeed the log modulus of a holomorphic polynomial satisfies the sub-mean inequality by averaging the complex-line circle inequality over directions. The smooth log in $v$ is harmonic there. We will obtain a set of positive four-dimensional volume on which $e$ has a small, Lipschitz gradient in the restricted sense, and has a global upper Taylor bound in a smaller ball. This avoids requiring bounded second derivatives near all zeros.

Use concentric balls denoted by $\mathcal B_s$ of radius $s$ and put $d_0=1/200$. Fix a small $0<\lambda<1$ depending on $\nu$, and take $\varepsilon$ sufficiently small depending on $\lambda$. For every $w\in\overline{\mathcal B}_{d_0}$ maximize
$$
                 e(z)-\lambda|z-w|^2
           \quad\text{on }\overline{\mathcal B}_{10d_0}.
$$
The upper semicontinuous function attains its maximum. The sub-mean inequality and (I8) give $e\le C\varepsilon$ there. Within distance $d_0/4$ of $w$ there is a point with $|e|\le C_{d_0}\varepsilon$, also by (I8). Thus every maximizing $z$ is within $d_0/2$ of $w$, is finite with $|e(z)|\le1$, and satisfies
$$
 \nabla e(z)=2\lambda(z-w),\qquad
 e(z')\le e(z)+\nabla e(z)\cdot(z'-z)+\lambda |z'-z|^2            \tag{I9}
$$
throughout the smaller ball of radius $10d_0$. Gradients and dot products are real. All these contacts form a compact subset $E$ of $\mathcal B_{2d_0}$ by the uniform lower bound and continuity off the zeros.

On $E$ the gradient is Lipschitz with constant $C\lambda$. To verify this, take two distinct contacts at distance $d\le4d_0$. Around each contact average the absolute difference of $e$ from its affine tangent on a ball of radius $2d$ about that contact. The positive part of $e$ minus the tangent is bounded by $4\lambda d^2$ by (I9). The negative part has at most the same integral by the sub-mean inequality. On a common ball of radius $d/2$ about the midpoint the two tangents therefore differ in mean absolute value by at most $C\lambda d^2$. Their slopes differ by at most $C\lambda d$, by rescaling and comparing norms on affine functions. In particular $z\mapsto z-\nabla e(z)/(2\lambda)$ is Lipschitz with bounded constant on $E$ and covers $\overline{\mathcal B}_{d_0}$. Thus $E$ has volume at least a positive constant. Here and below the volume inequality for a Lipschitz image follows by covering the domain set by cubes of arbitrarily small total excess volume and enclosing their images by balls of proportional diameter.

**Step 3. A nonsingular evaluation matrix.** For $z=(X,Y)\in E$ consider
$$
                    z\mapsto (Y,\ \gamma),\qquad
                \gamma=\nabla_Y u(X,Y)-A Y ,
$$
with a sufficiently large fixed $A$. This map has a Lipschitz inverse on its image, with constant depending only on $\nu$. In fact at fixed $Y$ the gradient of $v$ in $Y$ is $b(Y-X)/|Y-X|^2$. Its differences have length at least $c\nu$ times the corresponding differences of $X$ by the distance identity for inversion. Changing $Y$ contributes at most a constant times its change. For two contacts the error gradient changes by at most $C\lambda$ times their distance. Taking $\lambda$ sufficiently small gives the claimed inverse bound. The image lies in a fixed bounded set and has volume at least $c_\nu>0$. By Fubini, some $\gamma$ gives a set of $Y$ of area at least $c'_\nu>0$.

Put $\phi(Y)=\gamma\cdot Y+A|Y|^2/2$. For the contacts $(X_i,Y_i)$ in this slice, (I9) and bounded second derivatives of $v$ in the small ball give
$$
       u(X_i,Y_j)-\phi(Y_j)
       \le u(X_i,Y_i)-\phi(Y_i)-|Y_j-Y_i|^2
$$
for every pair in the slice by choosing $A$ large. All evaluated points are within the ball in (I9). Choose a maximal set of $Y_i$ in this slice separated by $H/\sqrt N$, with a large absolute constant $H$. Its cardinality is at least $c_\nu N$ by covering, and at most $C(1+N)$ by packing.

Evaluate $P$ on this grid of first and second arguments, multiply column $j$ by $\exp[-N\phi(Y_j)]$ and normalize each row by its weighted diagonal entry. Those entries before row normalization have modulus at least $e^{-C_\nu N}$ by (I8)–(I9) at the contacts. The off-diagonal moduli in each row sum to at most
$$
          \sum_{h=1}^\infty C(h+1)^2 e^{-h^2H^2}<1/4
$$
by counting separated points in successive annuli, for the stated choice of $H$. With exactly the same multipliers (I7) changes the sum of absolute errors per row by less than $1/4$, by increasing $C_\nu$ there. Indeed the arguments have bounded modulus, the number of coefficients is polynomial in $N$ and all multipliers at most exponential. The matrix for $Q_0$ is still nonsingular by strict diagonal dominance. Evaluation on two grids and diagonal scalings cannot raise the coefficient rank. This proves the lemma.

### End of the proof of (I6)

At the stopping rank, drop the powers of $d$ below $K$ in $Q(t,t+d)$ for the current polynomial, then substitute $t=x,d=y-x$. By (I5) with its updated bound and Cauchy's formula in $t$, the discarded coefficient norm in $x,y$ is at most $e^{C_\beta D}\epsilon$. The retained polynomial is divisible by $(y-x)^K$ and has bidegree at most $(2D,2D)$. If nonzero apply the lemma with $N=2D$, $\nu=\beta$. The stopping rank can be chosen below the lemma's threshold. Thus the discarded norm cannot be as small as (I7) relative to the retained polynomial. This bounds the latter by $e^{C'_\beta D}\epsilon$, which holds also if it is zero. Restoring the boundedly many previous error terms proves (I6). All constants here may deteriorate as $\beta$ decreases. Only **fixed** $\beta$ will be used at a time.


## 4. Optical converse from the two-sided estimate

It suffices to take $1\le r\le l$ and $R_1=R_Z>R_2$. Otherwise the unrestricted lower bound in C1 already suffices. Put
$$
        \delta=\Delta/R_1,\qquad b=R_2/R_1,\qquad
        \rho=e^{-\gamma L_0},
$$
for an arbitrary fixed $0<\gamma<1/20$. Then $\delta\le b$. We can assume $b\le\rho$. Indeed if $b>\rho$, $F_2/F_{[r]}=b^{2(l-s)}\ge e^{-\gamma L}$, enough by the unrestricted lower bound after letting $\gamma\downarrow0$.

If $R_2=\Delta$ remove the residual motion for the converse. As in C4 we can add it back by local random unitaries. Otherwise $R_2=R_G$. At fixed shifts $\mathbf z=(z,g_1,g_2)$, with $g_i=0$ in the removed case, and for a rank-$\le r$ vector $v$ define
$$
  T(x,y)=\langle v,e_{z+g_1+R_1 x}\otimes e_{z+g_2+R_1 y}\rangle ,
  \qquad S^2=\langle v,(L_{z+g_1}\otimes L_{z+g_2}) v\rangle .
$$
The trace-class weights are those of C1 §2. The amplitude coefficient matrix has rank at most $r$ on every rectangular truncation and the absolute coefficient sum in combined degree $j$ is at most $S(CR_1)^j/j!$. Write $d(\mathbf z)$ for the integral of $|T(\delta U,\delta V)|^2$ against the difference of the two product image laws in C1.

**Displacement boxes.** For each retained motion use its narrower $P_*$, likelihood ratio and inner box from the proof of (P6), separately for the common and two residual variables. Thus for a draw with radius $R$, actual law $P$, center $z'$ from $P_*$ and $Y'$ uniform on a small fixed box the law of
$$
                     z'+R(c+Y')
$$
is bounded above by $e^{Cm}P$. Here $c=0$ for the exponential densities, $c=-z'/R$ for uniform balls. In the latter case $P_*=P$. The product law of the centers will also be called $P_*$, and the product likelihood ratio $g$ satisfies $\int g^2\,dP_*\le C$. Use independent boxes for independent variables.

Let $P_0$ be the root mean square of $T$ at the two arguments
$$
     Y+c+b(Y_1+c_1)+\delta U,\qquad
     Y+c+b(Y_2+c_2)+\delta V ,                                  \tag{I10}
$$
using those boxes and independent draws $U,V$ from the negative image. When residuals were removed omit the two terms containing $b$, and then $b=\delta$. Consequently
$$
        \int P_0^2\,dP_*\le e^{Cm}\operatorname{tr}(S_- E),\qquad
                 E=|v\rangle\langle v|
$$
for the negative pair state $S_-$. The use of displaced centers in the weights leaves their traces unchanged.

**Two polynomial degrees.** As in C5 §3, for truncation of $T$ through degree $D_0$ separately in each variable the error on any fixed complex box of interest is at most $S(C'R_1/D_0)^{D_0}$ once $D_0\ge C''m$. Substituting (I10) into this polynomial and applying the coefficient estimate of A1 on the fixed product box bounds its supremum on any fixed complex box of the **new variables** by
$$
                e^{C D_0}\{P_0+S(C'R_1/D_0)^{D_0}\}.             \tag{I11}
$$
The testing density dominates a constant times uniform volume on a small box. Taking the new variables to cancel the shifts $c,c_i$ and setting unused ones to zero is allowed. Hence (I11) also bounds the polynomial at $(\delta U,\delta V)$ throughout the object support. If $S=0$ there is nothing to prove. For $P_0\le e^{-8L} S$ the argument of C5 §3 with $D_0=\lceil C_1m+c_1'\log(S/P_0)\rceil$ gives $|d(\mathbf z)|\le e^{Cm-4L}SP_0$, by taking $c_1'$ sufficiently small and $C_1$ large afterwards. For $P_0=0$ let $D_0\to\infty$.

Otherwise use $D_0=\lceil40 L/\log L_0\rceil$ as in C5. Its error is at most $S e^{-20L}$ for large $m$. Thus, also for the entire function, for bounded complex vectors $t,u,v'$,
$$
     |T(\rho(t+b u),\rho(t+b v'))|\le e^{o(L)} P_0 .
$$
In (I10) set the common term to $\rho t$, using the independent box variables to give the other terms (or $U,V$ when no residual is retained). The factor $e^{CD_0}$ is $e^{o(L)}$. Now truncate $T(\rho x,\rho y)$ at the shorter degree $D=\lceil 24m/\gamma\rceil$ on each side. Call this polynomial $Q$. The error on any required fixed complex box is at most $S(C'\rho R_1/D)^D\le S e^{-20L}$. The shrinkage by $\rho$ is what permits the use of (I6) with $D$ only a fixed multiple of $m$.

**Apply (I6).** For any two real points of the unit cube take the affine line $B(t)$ connecting them at scalar parameters $-1,1$. The restriction $Q(B(x),B(y))$ has bidegree at most $(D,D)$ and rank at most $r$. Its values at $(t+b u,t+b v')$ for complex scalar $|t|,|u|,|v'|\le1$ are bounded by $e^{o(L)}P_0$ as just shown. Use Cauchy's formula in $u,v'$ to obtain (I5) with $\epsilon=e^{o(L)} b^{-K}P_0$, $K=r+4\lceil\beta D\rceil$, taking $\beta>0$ fixed sufficiently small that $K\le r+\gamma m$ for large $m$. Therefore (I6), evaluation at $-1,1$, and conversion from real supremum to coefficients on the whole product cube imply
$$
 \sum_{|I|+|J|=i}|[x^I y^J]T|
      \le e^{o_\gamma(L)} P_0 b^{-K}\rho^{-i}.                   \tag{I12}
$$
Here $o_\gamma(L)/L$ tends to zero for every fixed $\gamma$, absorbing $O_\gamma(m)$. For degrees $i>D$ use the coefficient tail bound on $T(\rho x,\rho y)$ directly. The argument works also for a constant line.

Expand the signed contrast with the two amplitude degrees ordered $i\le j$. One has $i+j\ge m$, $j\ge k=m-l$. Use (I12) on the smaller one and the bound $S(CR_1)^j/j!$ on the other. Since $\delta\le\rho$, $\delta^{i+j}\rho^{-i}\le\delta^m\rho^{-l}$. Summing as in (V11) gives
$$
   |d(\mathbf z)|\le
       e^{o_\gamma(L)}\,a^m w_1^{-l} b^{-K}\rho^{-l} S P_0
       \le e^{C\gamma L+o_\gamma(L)}
                  a^m F_{[r]}^{-1/2} S P_0 .                    \tag{I13}
$$
We used $K-s\le1+\gamma m$, $b\ge a$ and $F_{[r]}=F_1 b^{2s}$. The earlier very small probability case satisfies this as well.

Integrate (I13) using $g$ and Cauchy–Schwarz. Exactly as in (P6), the squared difference over the negative probability is bounded by $\operatorname{tr} W E$ with
$$
 W=e^{C\gamma L+o_\gamma(L)}a^{2m}F_{[r]}^{-1}
             \int (L_{z+g_1}\otimes L_{z+g_2})g^2\,dP_* .
$$
This has trace at most a constant times the same prefactor. For a pair with just one detection use the **one-photon** bound separately, with witness trace at most $e^{Cm}a^{2m}/F_1$ by the one-photon factorization in A8 on the dominant shift and data processing for the rest, as in C3 §2. For every two-detection or one-detection flag use $2S_+-S_-+W$ on the corresponding state space as in C1 §2. Multiplication on generators, extension by sums and limits, summation and then averaging the flags bound one plus the chi-squared divergence for $n$ photons by
$$
 \left[1+e^{C\gamma L+o_\gamma(L)}a^{2m}
                (\eta/F_1+\eta^2/F_{[r]})\right]^{n/2}.
$$
Thus testing gives the required lower bound in (I1) on letting $\gamma$ tend to zero after taking the asymptotic limit. All estimates were uniform in the channel parameters and $r$.


## 5. Recovery in blocks of moments

For the upper bound one member per pair already gives $e^{Cm}a^{-2m}F_1/\eta$ by C1. We prove $e^{o(L)}a^{-2m} F_{[r]}/\eta^2$ suffices as well. Their minimum is within a factor two of the reciprocal-sum expression. If $w_2\ge\exp(-\sqrt{\log m})$, the one-member bound suffices for both at this precision since $\log(F_1/F_{[r]})\le m\sqrt{\log m}$. Hence take $w_2<\exp(-\sqrt{\log m})$.

First regard the residual blur as part of the image. For each direction $|\theta|\le1$ set
$$
     A_i=\Delta U_i+G_i,\qquad X=\theta\cdot A_1/R_2,\quad
                     Y=\theta\cdot A_2/R_2 .
$$
These are the pre-common-shift variables. $X,Y$ are independent copies. Put $M_j=\mathbb E X^j$. For each fixed multiple of $m$, all moments through that order of $|A_i|/R_2$ and $|Z|/R_1$ are bounded by a constant to their order, by the polar integral in A1. We use the same bound on moments of sums by Minkowski's inequality. Constants can depend on the fixed multiple.

Set $h=\lceil m/\sqrt{\log m}\rceil$. For $1\le j\le 2m$ let
$$
  b_j=2\min\left(s,\left\lfloor(j-2h)_+/2\right\rfloor\right),
      \qquad
  C_j=w_2^{-j+b_j/2} w_1^{(j-b_j)/2}.                            \tag{I14}
$$
In particular $0\le b_j\le 2s$. We will measure
$$
             (X-Y)^{b_j} X^{j-b_j-i}Y^i                          \tag{I15}
$$
in expectation, with $i=0$ if $b_j=0$ and $0\le i<h$ otherwise. Section 6 constructs estimates of these expectations with root mean squared error at most
$$
       e^{Cm}\left[
            \frac{C_j}{w_1\sqrt{n\eta^2}}+a^{3m+1}\right].        \tag{I16}
$$
This bound accommodates splitting the $n$ incident photons among polynomially many settings, for the regime of large $n$ used below.

**Why mixed moments suffice.** For $b=b_j>0$ combine the polynomials in (I15) with weights $\binom{b+i-1}i$. As a polynomial identity,
$$
 (X-Y)^b\sum_{0\le i<h}\binom{b+i-1}i X^{j-b-i}Y^i
       = X^j + \sum_{d=h}^{b+h-1} c_{jd} X^{j-d}Y^d .
                                                                    \tag{I17}
$$
Indeed multiply the truncated series of $(1-z)^{-b}$ by $(1-z)^b$. The total absolute coefficients on both sides are at most $e^{Cm}$. Every product in the sum has **both** powers at most $j-h$, since $b\le j-2h$. Thus one can subtract its expectation $c_{jd}M_{j-d}M_d$ with already recovered moments, starting with $M_0=1$ and direct observations for $b_j=0$. Using just one mixed moment per order without the combination could entail a long recursion with large binomial coefficients.

Clip every estimated $M_j$ to known bounds of size $e^{Cm}$ containing the truth. The product error is then at most $e^{Cm}$ times the sum of input errors in absolute value, with no independence assumption on estimates. The quantities $C_j$ are nondecreasing. When $b_j$ increases by two the ratio to the preceding value is $1/\sqrt{w_1}$, otherwise it is $\sqrt{w_1}/w_2$. By induction (I16) holds for the errors of $M_j$ with the factor $e^{Cm}$ replaced by $e^{C m(1+m/h)}=e^{o(L)}$. The depth is at most $1+2m/h$, by (I17).

We need mixed moments of a **single** vector $A_1/R_2$ as well. Use the direction grid of C1 §4 up to degree $2m$. For each $j$ expand the degree-$j$ moment polynomial in $\theta$ from its grid values at cost $e^{Cm}$. Divide out the multinomial coefficients. This proves the same bound for every normalized moment of that order, with the subexponential-in-$L$ factor. It leaves only ordinary single-photon deconvolution of $G$ in §7.

## 6. Rank-limited optical tests with common and residual motion

We prove (I16) explicitly. All polynomial degrees, including the fixed large multiples below, refer to moment equations or to finite spatial modes. Use the pupil restriction of C2 with $\lambda=1/4$. For real vectors $x_1,x_2$ before the common shift let $x=(x_1,x_2)$, $p_i=\theta\cdot x_i$. In this section first average **only** the common shift $Z$. We will synthesize the following conditional response in Taylor coefficients through total order $14m$ in $x$:
$$
               R_2^{-j}(p_1-p_2)^b p_1^{u}p_2^{v},
            \qquad b=b_j,\quad u+v=j-b,\quad u,v\ge0 .            \tag{I18}
$$
The independent $G_i$ will be included at the end. Even very small widths are permitted.

### Common motion solve

Use the rectangular multiplication proof of (M3)–(M5) in A8, in two scalar variables with shift $(\theta\cdot Z,\theta\cdot Z)$ and scale $t_0/\sqrt{w_1}$. Take row degree $14m$, extra degree $2m$ and column degree $16m$. No independence of these two shifts is required. Terms of the multiplier through degree $2m$ give the lower singular bound $e^{-Cm}$ for multiplication of row polynomials by (M3). The discarded coefficient sum is at most
$$
             \sum_{i>2m}(C t_0 m\sqrt{w_1})^i/i! ,
$$
using moments through $16m$ where needed. This is smaller than half the lower bound for a fixed sufficiently small $t_0$. Consequently a real polynomial $q$ of degree at most $16m$ has translated mean agreeing through degree $14m$ with $p_1^u p_2^v$ and
$$
     m^i |[p_1^{i_1}p_2^{i_2}]q|
           \le e^{Cm}m^{j-b} w_1^{(j-b-i)/2},\qquad i=i_1+i_2.   \tag{I19}
$$
Indeed the scaled derivative target has length $u!v!(\sqrt{w_1}/t_0)^{j-b}$, and $m^i/(i_1!i_2!)\le e^{2m}$. Use the transpose solve. This also works for $w_1=1$.

### Local derivatives and a relative derivative

As in C2 §1 construct a smooth polynomial base kernel on the two restricted pupils whose unshifted response is the constant 1 through degree $48m$. Use the cutoff
$$
               g(t)=(1-|t_1|^2)^{40m+1}(1-|t_2|^2)^{40m+1}
$$
on each side of the kernel. Here $t_i$ are the pupil coordinates of the two rails. The polynomial factor in $t,t'$ has coefficient sum at most $e^{Cm}$ by the weighted Gram argument there. Indeed the derivative tests are monomials of $-i\lambda(t-t')$, and a product of inscribed half-radius boxes supplies the lower bound for the Gram matrix by the coefficient inequality. This same construction gives right inverses with cost $e^{Cm}$ for arbitrary prescribed derivative lists through the given order, including after common motion, or after common and residual motion together. In those cases the characteristic multiplier is real and at least $3/4$ as in C2, and can be included in the Gram weight. All kernels remain cutoff times polynomials, without differentiation of a multiplier.

To produce $p_1^{i_1}p_2^{i_2}$ at the **unshifted** inputs instead, use directional derivatives on the two rails of this kernel. On rail $a'=1,2$ take $\lfloor i_{a'}/2\rfloor$ derivatives on one side and $\lceil i_{a'}/2\rceil$ on the other. Integration by parts introduces the desired monomial by division by the corresponding powers of $\pm i\lambda$ (here $i$ in the phase factor denotes the imaginary unit). Symmetrize by taking the Hermitian part. All orders through $48m$ match. For controlling norms, divide every differentiated function by $m$ per derivative and put the compensating factors in its scalar coefficient. The norms of the resulting polynomial factors are at most $e^{Cm}$ by degrees, and every boundary term vanishes.

Combine with (I19). The kernel before averaging $Z$ has Hilbert–Schmidt norm at most $e^{Cm}m^{j-b}w_1^{-8m}$. Its unshifted response agrees with $q$ through $48m$. On averaging $Z$, the error in derivatives through $14m$ is at most
$$
               e^{Cm}m^{j-b} w_1^{-8m} w_1^{34m}.
$$
This is the Taylor remainder bound (M9) on the line to $(Z,Z)$ using moments through $48m$. More explicitly, for derivative order $a'\le14m$ the additional derivative order $48m-a'$ gives the factor $(C R_1)^{48m-a'}/(48m-a')!\le e^{Cm}w_1^{34m}$. Apply the common-motion weighted Gram solve to correct these derivatives exactly. Its undifferentiated terms have coefficient sum at most $e^{Cm}m^{j-b}w_1^{26m}$.

Now apply $b/2$ derivatives $\theta\cdot(\nabla_{t_1}-\nabla_{t_2})$ on **each** side of the corrected kernel, dividing by $\lambda^b R_2^j$. Integration by parts introduces $(p_1-p_2)^b/R_2^j$ even before averaging common motion, since it cancels from the difference. This proves the Taylor match (I18) through $14m$ and gives the norm bound
$$
                     e^{Cm} w_2^{-j}w_1^{-8m}.                    \tag{I20}
$$

### Probability of the individual projections

Expand into local dyads and polarize separately on each rail **before the relative derivatives** as in C5 §5. Each product vector thus has Schmidt rank one before those derivatives, at most $b/2+1$ after them. The local sums in each term contain derivatives of order at least $\lfloor i_{a'}/2\rfloor$ on rail $a'$ in every summand. Thus at fixed $A_1,A_2,Z$ the absolute response of one such vector, divided by $m$ per derivative as above, is bounded by a sum of at most four terms of the form
$$
 e^{Cm}
 \left(\frac{|A_1-A_2|}{m}\right)^{b/2}
 \prod_{a'=1}^2\left(\frac{|A_{a'}+Z|}{m}\right)^{i'_{a'}},
 \qquad
 i'_{a'}\in\{\lfloor i_{a'}/2\rfloor,\lceil i_{a'}/2\rceil\}.
$$
This follows directly by integration by parts on the plane waves, including the cancellation in the first factor. Its rms is at most $e^{Cm} w_2^{b/2} w_1^{i/2-1}$ by Hölder and the moment bounds. Multiply by (I19), the remaining $m^b/(\lambda^b R_2^j)$ and the exponential norm bound on the vector. This gives at most $e^{Cm} C_j/w_1$ for each normalized projector's scalar weight times its root probability. For the undifferentiated common-motion correction the same estimate follows from the factor $w_1^{26m}$ in its coefficient sum. No division by a potentially cancelling vector norm is needed in this bound, by the normalization argument in C2. The counts of terms are polynomial in $m$ at fixed dimension.

### Averaging the residual and correcting the remaining bias

Put $x_i=\Delta U_i$ before both kinds of noise. Subtract the desired mean, namely the polynomial (I18) averaged at $x_i+G_i$, from the mean of the constructed kernel at these inputs after both shifts. For any derivative of order $d'\le14m$ at zero, this difference is at most
$$
       e^{Cm} w_2^{-j}w_1^{-8m} w_2^{14m-d'}.                   \tag{I21}
$$
For $d'\le14m-1$ expand along $(G_1,G_2)$ using the $14m$ match and bound the remainder of order $14m-d'$ as in (M9) with (I20). For all orders including $14m$ the factor $(C m)^{14m-d'}/(14m-d')!$ is at most $e^{Cm}$. At $14m$ the target derivative vanishes. Correct all derivatives through $3m$ by the full-motion Gram solve. Its coefficient sum is at most $e^{Cm}$ since $j\le2m$, $w_1\ge w_2$ and $14-3-8-2>0$. These terms need only local polarization, hence product tests. The correction contributes at most $e^{Cm}$ to the weighted rms bound.

For the remaining point bias the correction kernel itself has Taylor tail after order $3m$ bounded by $e^{Cm}a^{3m+1}$. In the uncorrected difference, the terms of orders $3m+1\le d'<14m$ on the object support are bounded by (I21) times $e^{Cm}a^{d'}$ using $m^{d'}/d'!\le e^m$. Since $a\le w_2$, these are at most $e^{Cm}a^{3m+1}$. For the tail from $14m$ use (I20) times $e^{Cm}a^{14m}$ directly, since the target polynomial has degree at most $2m$. This proves the stated bias, including when the width is arbitrarily small compared with the residual shift.

Use a separate exposure for each normalized projector, assigning zero on loss or aperture rejection and dividing by the known survival and transmission probability. The complement of each projector admits a refinement of the same rank by C5 §5. C2 gives the optional passive implementation. The polynomial splitting costs, the projection probability multiplier there and the constant aperture charge fit inside $e^{Cm}$. The inverse square root of the probability of both photons surviving gives $1/\eta$. This proves (I16).


## 7. Removing the independent residual

Apply the purely polynomial part (M3)–(M7) of A8 to $G$ with $w=w_2$, for each desired image monomial through degree $m$. The degrees needed are at most $M=m+o(m)\le2m$, uniformly under $w_2<\exp(-\sqrt{\log m})$, by the displayed choices of $J,H$ there. The resulting polynomial $q$ of $A_1$ has
$$
     R_2^j |[x^\alpha]q|
       \le e^{Cm}a^{-m}w_2^{(m+j)/2},\qquad j=|\alpha|\le M,
                                                                    \tag{I22}
$$
by (M5). When $w_2<m^{-2}$ the triangular solution has the same bound and is exact. In the rectangular case the residual bias of this polynomial itself can be made at most $e^{-C' m}$ for any prescribed $C'$ by choosing the padding constant as in A8. To check this directly, the translated polynomial matches through degree $J$ and (M7) bounds $\max m^j |[x^\alpha]q|$ by $e^{Cm}a^{-m}e^{(J-m)L_0/2}$ with $C$ independent of the padding. In terms of object degree at least $J+1$, the binomial expansion after averaging $G$ contributes at most a further $e^{Cm} a^{J+1}$ by the moment bound. This is the same small tail as in A8. Choose $C'$ to cover also the exponential conversion to the full coefficient vector.

Use the estimates from §5 of the normalized moments in the expectation of $q$. With (I22) the statistical contribution of any order $j$ is bounded by
$$
  \frac{e^{o(L)}a^{-m}}{\sqrt{n\eta^2}}\,
      w_2^{(m-j+b_j)/2} w_1^{(j-b_j)/2} ,
$$
where $1/w_1\le1/a=e^{o(L)}$. The power factor is at most $e^{o(L)} F_{[r]}^{1/2}$. Indeed $j-b_j\le m-2s+o(m)$ uniformly through $M$, by (I14) and $h=o(m)$. The ratio is
$$
      w_1^{(m-2l)/2}\,
      (w_1/w_2)^{(j-b_j-m+2s)/2}\le e^{o(L)}.
$$
The point-bias contribution from (I16), after (I22) and all previous operations, is bounded by $e^{o(L)} a^{2m+1}$. Conversion and summation for the full coefficient vector cost at most $e^{Cm}$ by A1. Thus a budget $e^{o(L)} a^{-2m} F_{[r]}/\eta^2$ suffices. This completes (I1). In particular the proof obtains the leading exponent without requiring recovery of a high-degree relative power by a single projection with too few Schmidt terms.

**Scope.** The $o(L)$ in (I1) is uniform, without a constant-factor claim in counts. At fixed rank C4 gives a better remainder in several regimes. For the hidden timing mixture in C3 the independent blurred draws used in (I17) need not exist after removing a fixed common shift. The different construction in [PROJECTIONS](PROJECTIONS.md) resolves the general mixing law and improves the upper log remainder here to $O(m)$.


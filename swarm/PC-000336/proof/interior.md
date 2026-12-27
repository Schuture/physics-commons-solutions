# Spectral occupation at arbitrary defect concentrations

**Theorem A (proved).** Use the model (F1) of [S](fractional.md), **without** (F2). In particular the background gap and the separation of support cubes are still assumed. Let $0<p\le1$ be arbitrary, with uniform independent active marks. We give a criterion for the *entire* spectrum in the original gap window, and a quantitative lower bound on the density of states throughout the interior of the filled part. It applies also where we have no localization proof.

In the site of side $A$ write $U(H,E)=\sqrt{v_0}E$ restricted to the site support, and $W_*=\operatorname{diag}(I,\sigma I)$. Use the single-cell clean pencil at twist $\theta$ in cycles, in local physical coordinates on that cell, to define
$$
 K_\theta(f)= f U(D-fW_*)^{-1}_\theta U^*,\qquad
 B(f)=\max_{\theta\in[0,1]^3}\sup\sigma(K_\theta(f)).
$$
Use $B_*$ for the constant in (F2), distinct from the function $B$. Almost surely
$$
          \sigma(T)\cap J^\circ=\{f\in J^\circ:B(f)\ge1\}.            \tag{A10}
$$
The set with $B(f)>1$ is its relative interior in $J^\circ$. On each compact subinterval of that interior the averaged positive spectral measure per volume has a Lebesgue density bounded above and **bounded below by a positive constant**, a.e. The lower bound holds also for the expected count on all sufficiently large tori at every twist, after division by volume, with no minimum interval length. Equivalently the lower assertion is domination of a multiple of Lebesgue measure. Use (D1) of [the spectral averaging proof](spectral-average.md) for the upper bound. No pointwise simplicity is needed.

**Computer-assisted (certified) applications.** For the translated diamond and graded ellipsoids of [Example 3](examples.md) this gives, at **every activation probability**:

* for $A=1$, both density bounds on the whole window $(.606,.618)$, including at the higher densities used in direct simulations,
* for $A=3$, both bounds on $(.6119999,.618)$, including at $p=1$ with the independent uniform amplitudes in $[0,8]$,
* the second statement also for any odd $A\ge1$ with $p>0$ using constants depending on $A$.

The first two are quantified below. The result does not cover the separate numerical scan with a restricted interval of inverse marks. The lower constants can be fantastically small. Their use is to establish a bulk signal in every interval, not to estimate its magnitude in a laboratory. For $p\le10^{-21}$ and $A=1$ the earlier estimate [(S2)](../cert/single.md) is much larger on its interval.

## 1. Spectrum and a finite block test

The one-cell operator is bounded and self-adjoint for real $f\in J$ by (3) and Bloch reduction. We use the complete gap including every phase, as in S. Translation by $A$ preserves the background. A constant gauge gradient $\theta/A$ gives a common domain on the periodic representation. The site factors in the resulting formula for $K_\theta$ include the local phase $\exp(2\pi i \theta\cdot x/A)$ and its adjoint. Thus $K_\theta$ is norm smooth in $\theta,f$ on the indicated sets and periodic in $\theta$. Its positive spectrum away from zero consists of isolated eigenvalues of finite multiplicity, by the even multiplier argument in (D3) applied on this one torus, where each bounded positive band has finite rank. Truncate at arbitrarily large finite frequencies, with positive tail tending to zero in norm. For instance imposing orthogonality to the finite-rank positive part bounds the dimension above any positive threshold. Hence the maximum in the definition is attained, with a maximizing vector if $B(f)>0$.

The site matrix of the whole clean space on all sites is a translation-invariant operator with this Bloch decomposition. This follows by the Fourier transform in the cell indices, since in local cell coordinates the transformed fields are twisted and the source map acts cellwise. It also follows by periodizing its exponential resolvent kernel as in [(W2)](winding.md). On an $AN$ torus at twist $\theta$ one uses the finite transform at $(\theta+m)/N$, with $m\in\{0,\ldots,N-1\}^3$. These statements do not require fields to vanish on the cell faces.

If $B(f)<1$, all random weights $0\le t_i e_i\le1$ give an inverse at $f$. Indeed multiplying the all-site matrix on both sides by the diagonal of square roots gives an operator bounded above by $\max(0,B(f)) I$. Use the inverse of identity minus this operator in the two-block formula (F6), which applies also on the infinite direct sum since both site maps and the clean inverse are bounded. If $B(f)\ge1$, a maximizing vector instead gives a single-cell frequency at common mark $1/B(f)\in(0,1]$ by (F6). Repeat the Bloch field on arbitrarily large nearly constant patches of active marks. These occur a.s. by independent trials, also for the endpoint of the support. Cutoffs give the relative residual $O(1/\text{side}+\text{tolerance})$ as in Example 3. Use a countable dense set of the deterministic right side, with countably many patch sizes and tolerances. Closedness of the spectrum gives (A10). The function $B$ is continuous, and $B(f)/f$ is nondecreasing by (W10) or direct differentiation of the inverse. Thus an equality $B(f)=1$ in the open window is followed strictly by $B>1$, and preceded strictly by $B<1$ there. This proves the interior assertion.

Write $K$ for the clean matrix on the $AN$ torus. We first want a test on a cube $T_0$ of $\ell^3=k$ sites there, using its compression $K_{00}$ to those sites. We require for every $f$ in a chosen subinterval and every twist
$$
                \sup\sigma(K_{00})\ge 1+4\tau,\qquad 0<\tau<1/64.   \tag{A11}
$$
The notation $00$ in this appendix refers to the whole cube, not a single site. It suffices that $N\ge\ell+1$ and
$$
 \inf_f B(f)-\frac{3\pi^2 L}{32(\ell+1)^2}\ge1+4\tau,\qquad
           L=B_*(2\pi\sqrt3+1/(4dA))^2.                             \tag{A12}
$$
Indeed all second directional derivatives of $K_\theta$ in unit directions have norm $\le L$. In the periodic gauge the derivative of the free operator is bounded by $1/A$, its second derivative vanishes and the inverse has norm $\le1/(4d)$. Each site phase derivative costs a factor $\pi\sqrt3$ at most on the centered cell. Thus with $u=\pi\sqrt3$, $b=1/(4dA)$ the second derivative bound from the product rule is $(B_*/2)(4u^2+4ub+2b^2)\le L$.

At the maximizing phase $\theta_*$ choose a unit maximizing vector $a$. The scalar expectation on this vector has gradient zero, so at any phase $\theta'$ it is at least $B(f)-L|z|^2/2$, with $z$ a centered representative of $\theta'-\theta_*$. Use $a$ replicated in the cube with phase $e^{2\pi i \theta_*\cdot i}$ at index $i$, multiplied by the product of the normalized sine windows $\sqrt{2/(\ell+1)}\sin(\pi j/(\ell+1))$, $1\le j\le\ell$. Place a seam just outside the cube. The squared coefficients of the envelope after finite transform have sum one. Their weighted average of $4\sin^2(\pi z_i)$ in each direction is $4\sin^2(\pi/(2(\ell+1)))$ by Parseval for the difference of adjacent envelope values, extending by zeros. Indeed after demodulation the twist changes by $-N\theta_*$, and a zero layer makes the sum independent of this phase. The sine identity follows by the three-term recurrence with zero endpoint values. Since $4\sin^2(\pi z_i)\ge16 z_i^2$ for $|z_i|\le1/2$, the average quadratic loss is at most that in (A12). This proves the block test. It can always be met on the stated compact subintervals.

## 2. An exterior estimate with no dilution assumption

Assume $P=AN\ge3$, $N\ge\ell+1$ and (A11). Recall $s,C_s,D_*,\gamma,q,B_*$ in (F2). Choose
$$
 \begin{split}
  &0<\beta\le\min(1,d/(FV)),\qquad t_0=1/(4(B_*+1)),\\
  &h=\min(\tau/2,1/(8(B_*+1))),\\
  &W_r=\sum_{j\ge r}(24j^2+2)D_*(8 B_*)^s e^{-s\gamma(Aj-w-q)}.
 \end{split}
$$
Take any integer $r\ge1$ with
$$
                        2C_s(k W_r)^2\le\tau/2.                    \tag{A13}
$$
Require the $k$ sites active, and on the other sites at periodic index distance $<r$ from the cube require $e_i t_i\le\beta$. The latter set is called the collar and has at most $m=(\ell+2r)^3-k$ members. These events together have probability at least $p^k(1-p+p\beta)^m$. Condition on these events, the collar values and the activation pattern outside. The remaining exterior active marks are independent uniforms. They need not be few.

Absorb the collar amplitudes into the clean host, writing $G_b$ for its pencil inverse, $K^b$ for its site matrix on the cube and the exterior. Then
$$
          K^b_{00}\ge K_{00},\qquad \|K^b\|\le B_* .
$$
Indeed the coefficient added is between zero and $\beta V$. The pencil changes in operator norm by at most $d$ and the clean inverse norm is at most $1/(4d)$. Along the linear interpolation the inverse is nondecreasing by differentiation and has norm $\le1/(3d)$ throughout. The first inequality follows by compression and the second by the same norm bound with the site factors.

For cube site $i$ and exterior site $j$ the sum of singular $s$-powers of $K^b_{ij}$ is at most
$$
                 D_*(8B_*)^s e^{-s\gamma(A\rho(i,j)-w-q)} .
$$
In fact the same pencil conjugation as in (F9) adds a further perturbation of norm at most $2d$, so the inverse after conjugation has norm at most $1/d$ in ordinary norm. On the receiving cube enlargement the conversion to weighted norm costs at most four. The six inner restrictions (F10) apply without any periodicity of the enlarged host, using the actual weights. Thus the prefactor before taking power $s$ is at most $4FV/d=8B_*$. The shell sum from any cube site is bounded by $W_r$.

Write $C$ for the active exterior and $Z_C=(\operatorname{diag}(1/t_j)_{j\in C}-K^b_{CC})^{-1}$. At each fixed $f$ all deleted pencils needed in (D2) are invertible a.s. This follows by (11) with the collar and exterior marks as the active set, keeping the original clean comparison. For each finite system one may treat the $A$-cells as unit cells by rescaling $f,d,F$ and reducing the allowed $d$ if necessary. The absolute continuity estimate uses only (9)–(11), not the initial scale. Finitely many deletions and conditional Fubini give the required invertibility for a.e. choice of collar marks, even on the restricted event. It also follows directly by monotonicity and spectral separation at all marks zero. The proof of (D2) uses just the inverse of those other blocks, the two remaining uniform marks, and the self-adjoint Schur complement. It therefore applies unchanged conditional on the collar, with bound $2C_s$.

Eliminate $C$ at this $f$. The cube operator before subtracting the inverse marks there is
$$
                  L_0=K^b_{00}+R_0,\quad R_0=K^b_{0C} Z_C K^b_{C0}.
$$
Expand both outer links in singular vectors as in (D4), summing now over the cube sites as well. The triangle inequality, subadditivity of power $s$ and (D2) give
$$
               \mathbb E\|R_0\|^s\le 2C_s(k W_r)^2 .
$$
This uses scalar matrix elements of $Z_C$, not an average of its norm. On the event $\|R_0\|\le\tau$, of conditional probability at least $1/2$ by (A13) and $\tau<1$, we have
$$
                \sup\sigma(L_0)\ge1+3\tau,\qquad \|L_0\|\le B_*+\tau .
$$
All assertions concern a fixed frequency before integration, with no independence from a random eigenfrequency required.

## 3. Moving the cube marks

Single out one mark in $T_0$. Use the coordinates $t$ equal to this mark and $\Delta_i$ the other marks minus $t$, with $\Delta=0$ at the singled-out site. Restrict to
$$
            t_0\le t\le1-\tau,\qquad 0\le\Delta_i\le h.
$$
This lies in the unit cube, with Jacobian one. On the good event of Section 2, at the first endpoint
$L_0-\operatorname{diag}(1/(t+\Delta_i))$ is strictly negative since $1/(t_0+h)> B_*+\tau$. At the second endpoint its upper spectral value is positive since $(1-\tau)^{-1}<1+3\tau$. By continuity it is noninvertible somewhere strictly inside. By the Schur elimination this gives a torus level at $f$ there. More explicitly near zero this is a finite-multiplicity crossing, since the off-diagonals and $R_0$ are compact and each diagonal site block is a nonpositive operator plus a compact operator by the argument of (D3) for the modified host. Equivalently use the two-sided invertibility identity of (F6) and the discreteness of positive torus frequencies. No crossing at that frequency is needed outside this segment.

The integral over the mark cube of the simultaneous level decrease on levels in $I$ is at least $h^{k-1}$ times the length of the set of good frequencies in $I$. This follows on each such line by (D6) and the preceding crossing, using the Jacobian. Here the simultaneous derivative for an ordered level can be summed as the individual partial derivatives at almost every parameter. For example both the line and the coordinate derivatives exist a.e. by Fubini and Lipschitz continuity. Within a cluster each coordinate form is scalar at such a parameter by the eigenbasis argument after (D13), so the derivative in the line direction is the sum by testing the same equation. Only a finite number of levels is needed on the segment. All statements may equivalently be integrated first over scalar frequencies by the nonnegative substitutions in (D6). The good sets are measurable by the inverse formulas and countable norm tests. Integrating over the exterior therefore yields at least $p^k (1-p+p\beta)^m h^{k-1}|I|/2$ in expected integrated decrease for this block.

Use all $N^3$ translates on the torus. Each site occurs in $k$ cubes. The individual decreases are nonnegative, and the sum over all sites on each level is at most $FV$ by (D11) or the perturbation formula (10) with $W\ge I$ and disjoint supports. Thus
$$
 \boxed{\displaystyle
  P^{-3}\mathbb E n_P(I)\ \ge\
          \frac{p^k (1-p+p\beta)^m h^{k-1}}{2 k A^3 F V}\, |I|.}    \tag{A14}
$$
No independence between translated tests is used. Passage to the infinite-volume measure is as in (D1) and (D14), with their upper bound uniform in the interval. This proves Theorem A.

## 4. Explicit applications and tests

For the translated $c=6$ host of Example 3 use $d=.002$, $V=8$, $F=1$, $w=.64$. At $A=1$ the [ninth-band test](../cert/certificate.md) gives $B(f)\ge1+.006/8$ on $[.606,.618]$. Indeed the common mark at which the ninth level reaches $f$ is strictly positive and at most $1-.006/8$, because its final value is below $.600$ and the speed during the intervening decrease is at most eight. The cell eigenvector gives a reciprocal eigenvalue by (F6). Thus use (A12) with $\ell=2^{19}$. In (A14) take
$$
        \beta=1/4000,\quad \tau=1/10000,\quad h=1/20000,\quad r=8192 .
$$
For the much smaller block $\ell=1$ on $[.6119999,.618]$ and $P\ge352$, (A11) holds directly by [(S1)](../cert/single.md), with the same $\tau$. Use $r=4096$ at $A=1$, $r=2048$ at $A=3$ and the same $\beta,h$. Thus here the lower density for these two pitches is at least
$$
                 \frac{p}{16A^3}(1-p+p/4000)^{(1+2r)^3-1}.
$$
For any other odd pitch simply enlarge $r$ as needed by (A13).

The [arithmetic checks](../code/interior.py) and [output](../data/interior.log) verify (A12)–(A13) in rationals. For the latter, use $j=r+i\le r(1+i)$ and the geometric sum for $(1+i)^2$, with $\pi>3.14$ and the exponential estimates in [W, Section 2](winding.md). The remaining, **numerical**, tests check discrete sine energies at twisted seams and a two-stage Schur elimination, order and crossings on small matrices. No density bound for a finite-difference approximation is inferred from (A14).

# Stress implies a loss at the Wick scalar

## 1. Results and scope

Consider the same identical-scalar equations as in [NOTES.md](NOTES.md) §8 with **all nonidentity coupled dimensions at least $2s$**. Here $s=\Delta_\sigma$ and the extra condition includes the Wick point $e=2s$. Assume unit identity, unitarity and convergent positive radial expansions. Use
\[
    p=\sum_{D=3,\ \ell=2}\kappa^2,\qquad
    L_0^2=\sum_{D=2s}\kappa^2,\qquad b_s=1+\cos(2\pi s).
\]
The latter sum of weights includes only scalars in our range. The result also holds for positive primary measures, with atoms understood in both sums. Let
\[
  c_s=
     \begin{cases}
       1/2 & 1/2<s\le13/24,\\
       2/5 & 13/24<s\le3/5 .
     \end{cases}
\]

**Computer-assisted (certified), with analytic estimates proved below.** With full crossing,
\[
 \boxed{\quad L_0^2+c_s b_s p\ \le\ 2 .\quad}                   \tag{D1}
\]
In fact for $0<x<1$ we have
\[
   x^{-2s}G(x,x)\le x^{-2s}+1+(1-x)^{-2s}-c_s b_s p .           \tag{D2}
\]
Thus at $e=2s$ in N1, full crossing with a stress term forces the squared scalar coupling **strictly below two**. Compare Paulos and Zheng, [arXiv:2107.01215](https://arxiv.org/pdf/2107.01215), (3.11)–(3.16), in particular the generalized-free upper bound in (3.15). Here the estimate quantifies a deficit and we use a direct comparison argument. The only computer assistance in the proof is a small integer polynomial certificate in [diagonal.py](diagonal.py), checked also in the default run. It can be run separately with `python3 diagonal.py`.

**Proved finite-order extension using the same certified comparisons.** Suppose only the diagonal crossing jets through order $m$ at $x=1/2$ are imposed. Even with arbitrary changes at unbounded spins one has
\[
                L_0^2+c_s b_s p\ \le\ 2+O(1/m).                 \tag{D3}
\]
The implied constant can be uniform on the stated range. In particular $p=O_s(1/m)$ when the Wick scalar and its coupling are fixed. This use of the coupling matters. The theorem does not exclude solutions at $e=2s$ with a reduced scalar weight. It is compatible with the positive finite-order constructions in §8 of the notes, including the first-order solution of [TANGENT.md](TANGENT.md). The limit of the full equation can see the effect of a large-energy part of the expansion even when that part disappears to first order on compact subsets.

**Further result.** [SUMRULE.md](SUMRULE.md) gives an explicit functional, a positive sum over radial energies with a finite-jet error estimate, and an extension of (D1) to shifted scalar dimensions in (G17). The extension uses (D6) and the analytic estimates here.

## 2. The cut identity and comparison functions

**Proved.** Put $z$ on the complex diagonal, with cuts $(-\infty,0]$ and $[1,\infty)$. Use branches real on $(0,1)$. Define
\[
 H(z)=1+(1-z)^{-2s}-z^{-2s}(G(z,z)-1).
\]
On this domain $H$ is analytic. On the negative cut, write $z=-t$, $t>0$, $x=t/(1+t)$ and $\alpha=(1+t)^{-2s}$. The boundary values exist and
\[
     \Re H(-t)=\alpha\left[H(x)+
        x^{-2s}\sum_{D,\ell}
        \kappa^2 (1-\cos(\pi(D-2s)))\,G_{D,\ell}(x,x)\right].       \tag{D4}
\]
The sum omits the identity. Indeed $\rho(-t)=-\rho(x)$, with $\rho(z)=z/(1+\sqrt{1-z})^2$. Only even levels occur and $P_j(1)=1$. The term of energy $D+n$ therefore has phase $e^{\pm i\pi(D-2s)}$ after including the leg. Both real parts are the same. The remaining Wick terms agree exactly by $\alpha(1+(1-x)^{-2s})=1+\alpha$. The same identity holds for truncations in **radial energy** if every retained level on the right uses the same truncation.

Write $r=\rho(x)$ and $v=\sqrt{1-x}$. The spin-two block on the unitarity bound is
\[
         G_{3,2}(x,x)=\frac{(4r)^3}{1-r^2}
                        =\frac{16x^3}{v(1+v)^4}.                 \tag{D5}
\]
Indeed [Hogervorst, Osborn and Rychkov](https://arxiv.org/pdf/1305.1321), (A.6) and the discussion below (B.3), give $x^3\,{}_2F_1(5/2,3;5;x)$ in this normalization. For the simplification, $16/(v(1+v)^4)$ solves the hypergeometric equation
$x(1-x)f''+(5-13x/2)f'-(15/2)f=0$ by $dv/dx=-1/(2v)$, with $f(0)=1$. The Taylor recursion is unique. In particular
\[
   x^{-2s}G_{3,2}(x,x)\ \ge\ \frac{16x^2}{v(1+v)^4}.
\]

**Computer-assisted (certified).** We use functions of
\[
    B(z)=\sqrt z\sqrt{1-z},\qquad
    \xi(z)=\frac{2-B(z)}{2+B(z)}.
\]
The real part of $B$ is positive on the cut domain. The comparison function $k(z)=K(\xi(z))$ is symmetric, real on the segment and bounded, with $K$ a real polynomial. Use $d=6$ for $s\le13/24$ and $d=5$ otherwise. The two lists of coefficients in ascending order, with denominator $10^8$, are the dictionary `K` in the checker. They satisfy
\[
 \begin{split}
   k(0)&=c_s,\qquad k(x)\ge c_s\quad (0\le x\le1),\\
   k(x)&=c_s+c'\,x+O(x^{3/2}),\qquad c'\ge (3/5)c_s,\qquad
   K(-1)<0,\\
   \Re k(-t)&\le
         v^{7/d}\left(v k(x)+\frac{16x^2}{(1+v)^4}\right)
       \ \le\ \alpha\left(k(x)+x^{-2s}G_{3,2}(x,x)\right).
 \end{split}                                                       \tag{D6}
\]
The last inequality uses $4s\le1+7/d$, $\alpha=v^{4s}$. We include the arithmetic description to allow a short independent check.

* If $K(w)=\sum c_j w^j$, the checks at one are $\sum c_j=c_s,\ \sum j c_j=0,\ c'=\frac12\sum j^2c_j\ge(3/5)c_s$. To check $K(w)\ge c_s$ on $[0,1]$, substitute $w=X/(1+X)$ and clear the denominator. All coefficients are nonnegative. This covers the whole required segment of $\xi$. At the other endpoint the two alternating sums $\sum(-1)^jc_j$ are $-9616/10^8,-9436/10^8$ respectively.
* Parameterize $\sqrt x=2y/(1+y^2),\ v=(1-y^2)/(1+y^2)$, $0\le y\le1$. Here $16x^2/(1+v)^4=16y^4$. On the cut, $\xi$ is a unit phase with real part $(4v^4-x)/(4v^4+x)$, so the real part of its $j$th power is the corresponding Chebyshev polynomial. The segment uses $\xi=(2-\sqrt x\,v)/(2+\sqrt x\,v)$.
* For $y=Y/Z=(i+(i+1)X)/(c(1+X))$, $X\ge0$, let $Q=Z^2+Y^2$, $W=Z^2-Y^2$. Then $v=W/Q$. The denominators for one power on the cut and on the segment are, respectively, $E=W^4+Y^2 Z^2 Q^2$ and $T=Q^2+YZW$. The respective numerators for the real parts for that first power are $W^4-Y^2 Z^2 Q^2$ and $Q^2-YZW$. For the cut the recursion for the numerators of higher powers is $t_j=2t_1 t_{j-1}-E^2 t_{j-2}$, $t_0=1$. These are exactly the arrays in `interval`.
* If the cut polynomial is nonpositive on the interval by its cleared coefficients, the test succeeds. Otherwise use the tangent inequality
\[
 v^{7/d}\ \ge\ \frac{7}{d}a^{7-d} v-\frac{7-d}{d}a^7,\qquad a\ge0,
\]
from convexity at $v=a^d$. The choice of rational $a$ in `tangent` is arbitrary for validity. The multiplier $vk(x)+16y^4$ is nonnegative. Clear the positive denominators and require all coefficients of the lower bound minus the left side to be nonnegative. Splitting an interval tests **both** children, including endpoints by continuity. Each polynomial needs eight terminal intervals. Only integer arithmetic is used.

## 3. Full crossing

**Proved.** Put $P=b_s p$. All terms in the sum of (D4) are nonnegative, and the term at $(3,2)$ has trigonometric factor $b_s$. Thus $U(z)=H(z)-P k(z)$ satisfies
\[
               \Re U(-t)\ge\alpha\,U(x),\qquad U(1-z)=U(z).       \tag{D7}
\]
We show $\Re U\ge0$. Near zero $H$ tends to $2-L_0^2$ by dominated convergence of the positive series. This is uniform in the argument because all nonidentity exponents $D+n-2s$ are nonnegative. For a real approach one also has
\[
       H(x)\le (2-L_0^2)(1+s x)+O(x^2),                          \tag{D8}
\]
by retaining just the leading radial terms at $2s$ and using $4\rho(x)/x=1+x/2+O(x^2)$. Thus if $U(0)$ is strictly negative, $U(x)<U(0)$ at all sufficiently small positive $x$, by $c'\ge s c_s$. The other endpoint is identical by symmetry.

The function is bounded even at infinity. For $\Re z\le1/2$ and large $|z|$ one has $1-|\rho(z)|\ge c/\sqrt{|z|}$. The positive series bounded by its aligned value there gives $|G(z,z)|=O(|z|^{2s})$ by crossing at the aligned point. For the other side use the symmetry. A bounded harmonic function here has infimum bounded below by its boundary infimum, except for the possibility of a constant. For clarity, the map
\[
        q=\frac{\sqrt z-\sqrt{1-z}}{\sqrt z+\sqrt{1-z}},\qquad
        z=\frac{(1+q)^2}{2(1+q^2)}                              \tag{D9}
\]
takes the cut plane onto the unit disk (take the square root of $z/(1-z)$ in the right half-plane). The two missing points at infinity have zero effect on the boundary bound. Apply the disk mean-value identity after sending a chosen point to the center and use bounded convergence on circles approaching the unit circle.

If the infimum were negative, it would have to be attained on a finite boundary point. Indeed by (D7) the cut lower bound tends to zero at infinity, and the boundary real parts are continuous at finite points including the endpoints. A negative minimum at $-t$ contradicts (D7) since $0<\alpha<1$, and similarly on the right. At the endpoints use (D8) as above. This proves (D1)–(D2).

**Proved consequence without the rational comparison.** Using $P=0$ in this same argument recovers the diagonal upper bound by the Wick function. The stronger comparison is useful because one wants information at the endpoint where the correlator bound might otherwise have zero slack.


## 4. Control of the radial series from finitely many derivatives

**Proved.** The rest of the proof concerns (D3). We need growth control in a complex domain all the way out to $|\Im z|$ comparable to $m$. It helps to cut the **radial** energies, retaining the negative-cut identity (D4) exactly. The positive Taylor powers in (A3) of [LIMIT.md](LIMIT.md) are useful for real arguments but their truncation would not preserve that identity.

Decrease $m$ to an odd integer if needed. We can take $m$ sufficiently large throughout. All estimates below are uniform for the stated $s$ range. Put
\[
   c=\sqrt2-1,\qquad r_* = c^2,\qquad
   G(z,z)=1+\int (\rho(z)/r_*)^E\,d\mu(E),\qquad E\ge2s,
\]
using the positive radial weights evaluated at the center. By the first derivative, as in LIMIT §B,
\[
      M=1+\int d\mu\le 1+\frac1{\sqrt2-1}.
\]
In particular $p$ is bounded. Form $G_m$ by retaining just $E\le m/32$, including the identity, and let $H_m$ denote the resulting $H$.

### A coordinate making the radial crossing jets useful

Near $z=1/2$ let
\[
    \sqrt{\rho(z)}=c\,\frac{1+X}{1-c^2 X}.
\]
Then $X=0$ is the center and $X\mapsto-X$ corresponds to $z\mapsto1-z$, since on the square root of the radial coordinate the transformation is $u\mapsto(1-u)/(1+u)$. Also
$1+\rho(z)=(1+c^2)(1+c^2 X^2)/(1-c^2 X)^2$.
In $z^{-2s}G(z,z)$ remove the nonvanishing even factor $2^{2s}(1+c^2 X^2)^{4s}$. The remaining integrand, now including a unit atom at $E=0$, is
\[
       f_E(X)=(1+X)^{2(E-2s)}(1-r_* X)^{-2E-4s}.                \tag{D10}
\]
Thus the integrated Taylor coefficients of odd orders $j\le m$ vanish exactly. Differentiation at the center is justified by radial convergence slightly above $r_*$. The positive order coefficients of the identity $f_0$ have absolute values bounded by $C(j+1)^{4s-1}$, by the binomial formula and the exponential decay of the coefficients from the second factor.

For every $E\ge 2s$ we have
\[
       -1\le [X^j] f_E(X)\le 1+5^{2E+4s}2^{-j}.                \tag{D11}
\]
Here is a proof treating fractional powers. Write $u=2(E-2s)=k+\delta$ with $k$ a nonnegative integer and $0\le\delta<1$, and $g(X)=(1-r_*X)^{-2E-4s}$. If $\delta=0$ the estimate follows by evaluating the nonnegative power series at two. Otherwise use the probability measure $d\lambda$ on $(0,1)$ with beta parameters $1-\delta,1+\delta$. Then
\[
       (1+X)^\delta=1+\delta\int_0^1\frac{X}{1+tX}\,d\lambda(t)
\]
by comparing the binomial coefficients and the moments $(1-\delta)_i/(2)_i$. The identity continues to $X\ge0$. In $(1+X)^k/(1+tX)$ write $1+X=(1+tX)+(1-t)X$. All terms are polynomials with nonnegative coefficients except the last, $(1-t)^k X^k/(1+tX)$. For that term split
\[
 \frac{g(X)}{1+tX}=\frac{g(-1/t)}{1+tX}
       +\frac1t\int_0^1 g'\big(-(1-a)/t+aX\big)\,da .
\]
In the integral all Taylor coefficients are nonnegative and the series converges through $X=2$ since $2r_*<1$. The sole exceptional part in $f_E$ is therefore
\[
        \delta\int (1-t)^k g(-1/t)\frac{X^{k+1}}{1+tX}\,d\lambda(t).
\]
Its coefficients have absolute value at most one. Its value at two is nonnegative. The other parts summed at two are thus at most $f_E(2)\le 5^{2E+4s}$. The nonnegative sums and integrals here may be interchanged by monotone convergence, including to see that the integrated coefficients are finite. This proves (D11).

It follows from the odd jets and the lower bound in (D11) that
\[
       \int |[X^j] f_E|\,d\mu\le C(j+1)^{4s-1},\qquad
                                   j\le m,\ j\ {\rm odd}.        \tag{D12}
\]
Indeed the negative part integrates to at most $M$, and the signed integral is minus the identity coefficient.

### Growth and accuracy of the truncation

For $0<X<1$, every $f_E(-X)$ for $E\ge2s$ lies in $[0,1]$. Bound $f_E(X)-f_E(-X)$ by the odd series, using (D12) up to order $m$ and (D11) after that on the retained energies. The latter tail costs at most $C/(1-X)$ because $5^{m/16+4s}2^{-m}$ is bounded. Thus
\[
         \int_{E\le m/32} f_E(X)\,d\mu\le C(1-X)^{-4s}.
\]
The even factor removed before (D10) stays bounded on this interval, and $1-X$ is comparable to $1-\rho(z)$. We obtain a uniform aligned bound
\[
       G_m(Z(r),Z(r))\le C(1-r)^{-4s},\qquad
             0\le r<1,\qquad Z(r)=4r/(1+r)^2 .                 \tag{D13}
\]
For the part $r\le r_*$ use $M$.

The omitted energies have exponentially small low jets. Choose an odd $j$ within two of $m/100$. On $E>m/32$ one has $2(E-2s)\ge 4j$ for large $m$. The binomial coefficients of the first factor of (D10) through $j$ are positive and grow at least by a factor of three per step. Convolution with the second positive series preserves this inequality up to $j$. Hence for $0\le i\le j$ the omitted integral of $[X^i] f_E$ is bounded by $C(j+1)^{4s-1}3^{i-j}$ by (D12). In particular the odd coefficients up to $j/2$ of the truncated expression including identity are exponentially small. In a sufficiently small fixed complex disk in $X$ the truncated expression is bounded uniformly by (D13), comparing absolute values at an aligned radial modulus. Cauchy's estimate on a smaller disk handles the remaining Taylor tail. Restoring the even factor, this proves
\[
           |H_m(z)-H_m(1-z)|\le C e^{-c_0 m}                    \tag{D14}
\]
on a fixed disk about $1/2$.

## 5. Approximation into the complex domain

**Proved.** Use (D9) and $B_0=1+q^2$. On the whole unit disk one has
\[
   |H_m(z)|+|H_m(1-z)|
       \le C \left(\frac{|B_0|}{1-|q|}\right)^{4s}.              \tag{D15}
\]
In fact if $A=\sqrt z,\ D=\sqrt{1-z}$ then
\[
     \Re A\,\Re D=\frac14\left(
          \frac{1-|q|^2}{|B_0|}+\frac{1-|q|^4}{|B_0|^2}\right),
\]
by taking real parts of $A\overline D$ and $AD$. Each modulus is at most $2/\sqrt{|B_0|}$. Using $1-|\rho(z)|^2=4\Re D/|1+D|^2$ gives $1-|\rho(z)|\ge c_1(1-|q|)/\sqrt{|B_0|}$, and likewise on the crossed side. If $|z|$ is bounded below by a small fixed constant then $|1+q|$ is bounded below, so $|z|^{-2s}\le C |B_0|^{2s}$. This and (D13) bound the direct series with the leg. If $|z|$ is small, removal of the identity and $E\ge2s$ give a uniform bound. The explicit term $|1-z|^{-2s}$ is at most $C |B_0|^{2s}/|1-q|^{4s}$, which suffices if $|B_0|$ is bounded below. When $|B_0|$ is small both $|1\pm q|$ are bounded below and the term is bounded directly. Finally $|B_0|\ge1-|q|$, proving (D15).

Apply the annulus maximum principle to
\[
       \frac{H_m(z)-H_m(1-z)}{(1+q^2)^{4s}}
\]
from a fixed small circle with (D14) to $|q|=1-1/m$ with (D15). As in RIGIDITY §3 compare the logarithm of the modulus with an affine function of $\log |q|$. The weight on the smaller circle is at least $c_2(1-1/m-|q|)$ in the annulus. This gives
\[
     |H_m(z)-H_m(1-z)|
       \le C (m|B_0|)^{4s}\exp[-c_3 m(1-|q|)]                 \tag{D16}
\]
for $|q|\le1-1/m$, decreasing $c_3$ if necessary. The factor $|B_0|^{4s}$ is useful at infinity.

Two consequences are needed.

1. For $1/2\le x\le m/(m+1)$, $H_m(x)-H_m(1-x)=O(e^{-c_4\sqrt m})$ by the real formula for $q$.
2. On the seam $z=1/2+i y$, $|y|\le m$, the real part of the derivative is bounded by
\[
            |\Re H_m'(z)|\le C (1+|y|)^2/m^3 .                  \tag{D17}
\]
Indeed on a disk about this point of sufficiently small radius $c_5(1+|y|)$ both $|B_0|$ and $1-|q|$ are comparable to $(1+|y|)^{-1}$. On bounded sets this follows by compactness. For large $|y|$ use
\[
   1+q^2=2/(A+D)^2,\qquad
   1-|q|^2=4\Re(A\overline D)/|A+D|^2 .
\]
Here $A\overline D$ is the square root with positive real part of $z-|z|^2$. Its imaginary part has magnitude comparable to $|y|$ on this disk, so its real part $|\Im z|/(2|\Im(A\overline D)|)$ is comparable to one. Also $|A+D|^2$ is comparable to $|y|$. These estimates give both comparisons. Thus (D16) bounds the difference by $C((1+|y|)/m)^3$ on the disk, since the exponential absorbs any fixed inverse power in this estimate. Where $|q|>1-1/m$ one has $1+|y|\ge c_6 m$, so (D15) suffices. Apply Cauchy's derivative estimate and use
$H_m'(z)+H_m'(1-z)=2\Re H_m'(z)$ on the seam to obtain (D17).


## 6. A comparison on the truncated domain

**Proved.** Work in the left half of $|z-1/2|\le m$ with the negative cut. Put $U_m=H_m-Pk$, $P=b_s p$. For $0<t\le m-1/2$ put $x=t/(1+t)$, $x_0=\min(x,1-x)$ and $\alpha=(1+t)^{-2s}$. The negative-cut estimate takes the form
\[
       \Re U_m(-t)\ge\alpha\, U_m(x_0)
                            -C\min(t,1)e^{-c_7\sqrt m}.          \tag{D18}
\]
Indeed (D4) holds for the retained energies. By (D5) the omitted fraction of the stress block is a geometric tail bounded by $C\rho(x)^{m/32-4}$, exponentially small in $\sqrt m$ over this interval. For $t\le1$ the stress block with the leg is $O(x^{3-2s})=O(t)$, and for the rest its polynomial cost can be absorbed by decreasing the constant in the exponential. Apply (D6) and, when $x>1/2$, replace $H_m(x)$ by $H_m(x_0)$ using consequence 1 of §5.

Define the two holomorphic functions
\[
      T(z)=6+z-(z-1/2)^3,\qquad
      S(z)=6+\sqrt{1+z(1-z)}
\]
with the principal square root. They both satisfy
\[
        \Re F(-t)-\alpha F(x_0)\ \ge\ c_8\min(t,1)
                      \qquad(F=T,S).
\]
For $t\le1$, use $\alpha\le1/(1+t)$,
$T(-t)\ge 6+1/8-t/4$, $T(x_0)\le6+1/8+t$,
$\Re S(-t)\ge7-t(1+t)$ and $S(x_0)\le7+t/2$. For $t>1$ the left cut values have real part at least six and the segment values are below eight. Also $F'(0)\le s F(0)$ for each of them.

Consider
\[
           V_m(z)=U_m(z)+\frac{C_1}{m^3} T(z)
                             +\frac{C_2}{m} S(z)
\]
with fixed sufficiently large $C_1$ and then sufficiently large $C_2$. By (D18), $\Re V_m(-t)\ge\alpha V_m(x_0)$ for all large $m$. On the vertical edge $z=1/2+i y$, $k$ and $S$ have purely imaginary derivatives by symmetry. The real part of $T'$ is $1+3y^2$. By (D17) the outward horizontal derivative of $\Re V_m$ is strictly positive there with the choice of $C_1$. Consequently the minimum cannot occur in the interior of that edge.

On the outer semicircle, write $z=1/2+m e^{i\theta}$. Then
\[
       \Re U_m(z)\ge -C\big(|\sin\theta|+1/m\big).
\]
To check this, at the negative endpoint use (D18) and boundedness on the real segment $[0,1/2]$ from $M$, the removal of the identity and $E\ge2s$. Here $\alpha=O(1/m)$. On each side of the cut along the arc the derivative of $U_m$ is $O(1/m)$. Indeed the direct analytic branch extends to a disk of radius $m/8$ about each point of this arc, taking local logarithms from that side. On the disk $|z|,|1-z|$ are comparable to $m$ and $\Re\sqrt{1-z}\ge c_9\sqrt m$. Thus $1-|\rho(z)|\ge c_{10}/\sqrt m$ and (D13) bounds $H_m$ by a constant there. The comparison term is bounded too, since $|B(z)|$ is comparable to $m$ and $K$ is polynomial. Apply Cauchy's inequality and integrate along the arc from the negative endpoint, using $|\theta-\pi|\le (\pi/2)|\sin\theta|$ on the left semicircle.

The term $\Re T(z)/m^3$ on the arc is likewise bounded below by $-C(|\sin\theta|+1/m^2)$ by expansion at angle $\pi$. Finally
$\Re S(z)\ge 6+m|\sin\theta|$, since adding a nonnegative real number to the argument of the principal square root can only increase its real part, and $1+z(1-z)=5/4-(z-1/2)^2$. This proves $\Re V_m\ge0$ on the arc after choosing $C_2$.

A negative minimum on the compact closure is now impossible. The two boundary real parts on the cut agree, and a negative minimum there would contradict the cut comparison. At zero (D8) still holds for the truncation and every extra comparison term obeys the stated endpoint derivative inequality, taking account of the minus sign on $k$. Thus $V_m(x)\le V_m(0)(1+s x)+o(x)$ on the real approach. A negative minimum at zero is impossible as well. The harmonic minimum principle yields $V_m(0)\ge0$, proving (D3).

### Further consequences of the proof

**Proved.** For the retained radial energies the comparison in (D2) also has error $O(1/m)$ uniformly on the real segment $0<x\le1/2$, by $\Re V_m\ge0$. It extends through $x\le m/(m+1)$ via (D16) with the same error. This assertion about values uses the **cut** series at finite order. In contrast (D3) is about the original leading primary weights. For full crossing there is no cut in (D2). In the full result, on the whole complex cut plane $\Re(H-Pk)$ is nonnegative.

**Numerical and exact diagnostics.** [search/diagonal_tests.py](search/diagonal_tests.py) checks the cut geometry, stress formula including 17 even levels of the exact radial recursion, real comparisons, radial coordinate transformations, fractional Taylor bounds, Wick jets through seven and auxiliary comparison functions. See [output/diagonal_tests.txt](output/diagonal_tests.txt). The search for coefficients used [search/comparison.py](search/comparison.py), a sampled linear program targeting the two exponents in (D6). See [output/comparison.txt](output/comparison.txt). The search digits have no role apart from supplying polynomials for the all-domain test [diagonal.py](diagonal.py). The polynomial proof output is in [output/diagonal.txt](output/diagonal.txt).


## 7. A single boundary test can detect stress at the fixed Wick weight

Here are two quantitative versions for **approximate** crossing. As before all dimensions other than identity obey $D\ge2s$. Do not impose crossing in this section. Put
\[
      E(z)=H(z)-H(1-z),\qquad
      N(E)=\max\left\{\sup_{1/2\le x<1}(1-x)^{2s}|E(x)|,\
          \sup_{y\in\mathbb R}\sqrt{1+|y|}\,|E'(1/2+i y)|\right\}. \tag{D19}
\]
The complex evaluations are on the analytic diagonal with **both** arguments equal to $1/2+i y$, and reach arbitrarily far up and down the line. This distinction matters when comparing to real Euclidean tests.

**Proved, with the same certified constants.** For any such data,
\[
                   L_0^2+c_s b_s p-2\ \le\ 70\,N(E).             \tag{D20}
\]
In particular, for the Wick leading scalar and weight fixed and $s$ fixed, the infimum of $N(E)$ at small $p>0$ is of order $p$, even if one imposes an arbitrary fixed finite list of Euclidean jet constraints. Without an error term on the right, (D20) is a necessary condition on exact crossing. The norm is quite different from uniform convergence on compact sets, for which [TANGENT.md](TANGENT.md) gives error of order at most $p^2$.

To prove (D20) suppose $N=N(E)<\infty$. Then $H$ is bounded in the closed left half-plane $\Re z\le1/2$ with the two banks of the negative cut. Indeed $H(x)$ is bounded on $[0,1/2]$ by radial convergence and the dimension threshold. By the real part of the test set in (D19), $G(x,x)=O((1-x)^{-2s})$ as $x\uparrow1$, with a data-dependent constant. Use the aligned radial bound as in §3. For $N'>N$ use
\[
        V=H-P k+2N'\Phi,\qquad
        \Phi(z)=32+4(1+z(1-z))^{1/4}-(1-z)^{1/2}
\]
with principal branches and $P=b_s p$. The real part of $\Phi$ tends uniformly to $+\infty$ at infinity in this half-plane. At zero, $\Phi(0)=35$ and $\Phi'(0)=3/2<s\Phi(0)$. At the vertical boundary $\Re\Phi'(1/2+i y)\ge1/(2\sqrt{2(1+|y|)})$, since only the last term contributes. The outward horizontal derivative of $\Re V$ is strictly positive by $2\Re H'=E'$ there.

On the negative cut $\Re\Phi(-t)-\alpha\Phi(x_0)\ge 8\min(t,1)$ with $x_0=\min(t,1)/(1+t)$. For $t\le1$ use $\Re\Phi(-t)\ge35-(17/2)t$, $\Phi(x_0)\le35+2t$, and $\alpha\le1/(1+t)$. For $t\ge1$ use $t(1+t)-1\ge t^2$ to give $\Re\Phi(-t)\ge32$, while $\Phi(x_0)\le37$. By (D4), (D6), the only cost of passing from $x$ to $x_0$ is at most $N$ when $t>1$, zero otherwise, because the multiplier is $\alpha=(1-x)^{2s}$. Thus $\Re V(-t)\ge\alpha V(x_0)$. Now a negative minimum is impossible just as in §6. Evaluating at zero and letting $N'\downarrow N$ proves (D20).

For the order-$p$ upper estimate add stress to the Wick correlator with squared coefficient $p$. The change has finite norm per unit weight, by (D5) on the real segment and the disk estimate on the complex diagonal, or by direct differentiation. To meet finitely many fixed Euclidean jets at the same time, use the finite linear combination with constant coefficients from (6) of the notes. The changes in the other coefficients are still proportional to $p$. Each altered Wick block has finite norm per unit weight because its positive aligned estimates are bounded by a fixed multiple of the Wick estimates. On the seam apply Cauchy's derivative inequality in disks of radius $c(1+|y|)$ as in §5. This proves the stated order on both sides.

### A separating linear functional

**Proved.** For each fixed $s$ in this range, there is a **single real linear test** on the space of residuals of finite norm (D19), continuous in that norm, with
\[
             L_0^2+c_s b_s p-2\ \le\ \omega(E),\qquad
                       \|\omega\|\le70.                         \tag{D21}
\]
This test is independent of the choice of data. In particular it detects any positive stress term with the leading Wick dimension and coupling fixed. It can act on the full residual. No assumption that an endpoint or infinity test swaps with an infinite OPE is needed.

Here are details of the separation. Use the convex cone of pairs $(E,a)$ generated by all the data of finite norm, with $a=L_0^2+c_s b_s p-2$. The inequality $a\le70 N(E)$ holds on the cone because nonzero positive combinations can be divided by the sum of the multipliers to obtain normalized data again. There is no scalar count constraint in (D20). The norm is on a real vector space of analytic functions, with the reality condition on the real interval. Define
\[
        B(f)=\inf_{(E,a)\ \mathrm{in\ cone}}
                         \big(70N(f+E)-a\big).
\]
Then $-70N(f)\le B(f)\le70N(f)$, $B$ is sublinear by cone addition and scaling, and $B(-E)\le-a$. Extend the zero functional at zero to a linear functional dominated by $B$. Explicitly at a new direction $v$ choose its value between the supremum of $\omega(x)-B(x-v)$ and the infimum of $B(y+v)-\omega(y)$ over the current subspace. The bounds are ordered by subadditivity. Scaling verifies domination on the extension, and a maximal extension by the union of chains has full domain. This is the usual real Hahn–Banach argument. Domination applied to $-E$ and both signs of general inputs gives (D21).

This existence result concerns the norm in (D19). The test cannot be continuous in the compact-open topology on the full domain of §8 of the notes, by the finite-test obstruction there. The finite changes in spin two used for those data also give finite (D19), by (6a) of the notes and the same disk estimates, since $(1-x)^{2s-1}$ stays bounded. It cannot serve to exclude all single-correlator data at $e=2s$ with an arbitrary coupling by the displayed inequality alone.

### Compact-set precision

**Proved.** Suppose instead that $\sup_{|z-1/2|\le1/8}|E(z)|\le\delta$ for $0<\delta<1/2$. Then
\[
              L_0^2+c_s b_s p-2
                       \ \le\ \frac{C}{1+|\log\delta|}.           \tag{D22}
\]
Here it suffices to give the argument for small $\delta$. The first derivative estimate for $M$ still holds with an additive $O(\delta)$ on its right. In fact the signed moment in (A4) of LIMIT at $i=1$ is now $O(\delta)$ by Cauchy's estimate and the positive lower bound on the multiplier of that moment. In (D10) the integrated odd coefficients through $m$ are bounded by $C\delta C_0^m$, again by Cauchy's inequality after the fixed local coordinate change and the even prefactor. Choose $m$ odd comparable to $c|\log\delta|$ with $c>0$ small enough that this bound is exponentially small in $m$. This preserves (D12) and (D14), the only estimates after $M$ where exact jets were used. The proof of (D3) now gives (D22). In particular when $L_0^2=2$ the compact error must be at least $\exp(-C_s/p)$ for small $p$. This lower bound and the upper estimate in TANGENT leave a substantial gap in the rate.


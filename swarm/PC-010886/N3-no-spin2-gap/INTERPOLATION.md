# Quantitative near-solutions of single-correlator crossing

**Proved.** Here is a uniform version of the stress obstruction. It is about approximate crossing and complements the **exact** result for finite tests in §8 of the notes. Fix $1/2<s<1$, a positive integer $n_0$ (or zero), strip height $M>0$ and nonnegative derivative order $m$. Use the closed strip $K_M$, the weighted derivative norm and the crossing difference from §8, “Tests extending up to the OPE limits”.

For every sufficiently small $p>0$ there are single-correlator data with the following properties.

* They have the same identity, dimensions and positive weights as Wick, except for a stress term of weight $\kappa_T^2=p$ and changes to weights at $N=O_s(1+|\log p|)$ spin-two dimensions $D_j=2s+2+2j$, $n_0\le j<n_0+N$. The implicit constant can also depend on the fixed cutoff and order. The relative change to each of those weights has magnitude at most $\sqrt p$.
* The **entire** crossing difference has norm
\[
                      O\left(\frac{p}{|\log p|^3}\right).             \tag{I1}
\]
The bound includes the weighted derivatives and is uniform up to the OPE limits. The initial index $n_0$ may be chosen above any fixed energy cutoff.
* For tests on a compact Euclidean set in the common open domain, one can replace the exponent three by **any prescribed positive integer**, allowing the data and constants to depend on the exponent.

The construction has no further changes to the spectrum or couplings. Its error is asymptotically small even relative to the added stress contribution. This result does not assert any fixed positive $p$ survives full crossing. Indeed the last assertion would fail for such data by LIMIT.

## 1. Meromorphic dependence on dimension

**Proved.** Let $F(D)$ be the crossing difference of the spin-two block after division by $4^D$. Use the $f_n$ and even-level equation of §8, with $f_0=P_2$. Put
\[
       \Pi(D)=\prod_{\lambda\in\{2,1/2,1/4\}}
                   \frac{D-\lambda}{D+\lambda}.
\]
In the right half-plane $\Re D>0$, $\Pi(D)F(D)$ extends holomorphically through all three apparent poles and has norm bounded by
\[
                 C_{s,M,m}(1+|D|)^{100+m}.                         \tag{I2}
\]

Here are details. At level $n$ and state spin $j$ the divisor is
\[
       c_{n,j}= 2n(D-\lambda_{n,j}),\qquad
       \lambda_{n,j}=\frac{6-j(j+1)-n(n-3)}{2n}.
\]
Among the possible even $n\ge2$ and even $j$, the only nonnegative roots are $2,1/2$ at $n=2$ and $1/4$ at $n=4$. Multiply the recurrence solutions by the factors of $\Pi$ that have occurred up to that level, giving $\widetilde f_n$. In inverting a level, a factor at that level cancels the matching divisor and replaces $D-\lambda$ in it by $D+\lambda$. All unused factors in a source from an earlier level have modulus at most one. This proves holomorphy inductively. For $n\ge6$,
\[
      n(n-3)-6\ge n^2/3,\qquad
      |c_{n,j}|\ge n(n+|D|)/(3\sqrt2).
\]
At $n=2,4$ the modified denominators are at least $2n\sqrt{|D|^2+1/16}$ in modulus, which is at least $n(n+|D|)/10$ by Cauchy–Schwarz. Thus the $L^2$ recurrence of §8 gives
\[
     \|\widetilde f_n\|_2\le\frac{100}{n}\sum_{k<n}\|\widetilde f_k\|_2,\qquad
     \|\widetilde f_n\|_\infty\le(n+3)\binom{n+100}{100}.
\]
The second estimate uses the Legendre norms, as in §8. These inequalities also hold for $\Pi f_n$, using the remaining factors after forming the bounds.

To sum up to the strip ends use $M_n=\|\Pi f_n\|_\infty$, $b=|D|+4/3$ and $S_n=\sum_{k\le n}(k+b)M_k$. For even $n\ge6$ the maximum principle at (6a) gives
\[
   M_n\le \frac{6S_{n-2}}{n^2-3n-6},\qquad
   \frac{6(n+b)}{n^2-3n-6}\le\frac6n+C\frac{1+b}{n^2}.
\]
Start at the first even integer $n_*$ above $\max(6,b)$. The rough bound gives $S_{n_*}=O(b^{103})$. The product of the successive bounds on its growth is at most $C'(n/n_*)^3$ by summing $6/k$ and $C(1+b)/k^2$ in steps of two. Therefore $M_n\le C''b^{100}(n+1)$ for all even $n$.

The independent complex disks used just after (6a) still give uniform bounds on $|\Re t|$ and $(1+|D|)|\Im L|$, by integrating the logarithmic derivatives from the disk centers. In particular the angular factor $\exp(2|\Re t|)$ is uniformly bounded even when $\Re D<2$. Use $R^{\Re D}\le1$ there. Summing the remaining majorant in $n$ costs at most a constant times $(1-R)^{-2}\le C_M|1-z|^{-1}$. With the leg the estimate is proportional to $|1-z|^{2s-1}$, and similarly in the crossed term. Cauchy's inequalities on the disks prove (I2). For holomorphy one may work separately at each interior argument and each weighted derivative, with a uniform bound in the argument. This suffices for the contour integrals below.

## 2. The interpolant

**Proved.** Set $q=100+m$ and $g(D)=F(D)\Pi(D)/(D+q)^q$. Map the half-plane to the disk by $w=(D-3)/(D+3)$ and use $g$ as a function of $w$. Set $w_j=w(D_j)$ and
\[
 B(w)=\prod_{j=n_0}^{n_0+N-1}\frac{w-w_j}{1-w_j w},\quad
 b_j=-\frac{B(0)}{w_j B'(w_j)},\qquad
 A_j=b_j\frac{\Pi(D_j)}{\Pi(3)}
               \left(\frac{3+q}{D_j+q}\right)^q .
\]
By integrating $g(w)/(w B(w))$ on circles approaching the unit circle, the difference $g(0)-\sum b_j g(w_j)$ has norm at most $|B(0)|\sup\|g\|$. Indeed the poles inside the circle have residues $g(0)/B(0)$ and $g(w_j)/(w_j B'(w_j))$, and the minimum of $|B|$ on the circle tends to one. This applies simultaneously to all weighted derivatives. Consequently
\[
 \left\|F(3)-\sum A_j F(D_j)\right\|\le C |B(0)|,\qquad
 |B(0)|=\frac{(n_0+s-1/2)_3}{(n_0+N+s-1/2)_3}.                    \tag{I3}
\]
The exact product telescopes because $w_j=(j+s-1/2)/(j+s+5/2)$. Also
\[
   |B'(w_j)|^{-1}
       =(1-w_j^2)\prod_{k\ne j}\frac{D_j+D_k}{|D_j-D_k|}.
\]
Here $w_j$ is bounded below by $w_{n_0}>0$. The product of differences in the denominator is $2^{N-1}i!(N-1-i)!$ for $i=j-n_0$, and each numerator is $O(N)$. The binomial bound $2^{N-1}$ and $n!\ge(n/\exp(1))^n$ (by integrating $\log x$) show $\max_j |A_j|\le C^N$ after increasing the constant.

## 3. Positivity with a quantitative margin

**Proved.** It suffices that the original weights multiplying the normalized functions $F(D_j)$ be bounded below by $c^{j+1}$, for some $0<c<1$. Here is a direct proof using the Gram argument of §8.

Use $r$ in this paragraph for a translation degree. On one-particle translation states $v_r(x)=(x\cdot P)^r|s\rangle/r!$ use the reference norm in which their kernel is $(x\cdot y)^r$, i.e. symmetric tensors with the usual Euclidean product. The actual Gram form is at least $(s-1/2)^r$ times this reference form. Indeed each allowed Legendre coefficient displayed at the start of §8 is at least $(s-1/2)^r$ by comparing the factors of the rising products. Each corresponding coefficient for $\eta^r$ belongs to $[0,1]$, by the Legendre multiplication formula and evaluation at one. The differences are positive semidefinite kernels by the addition formula. Polarization gives the comparison on the whole space.

At total degree $r$ the tensor product comparison is still $(s-1/2)^r$, using orthogonality of different degrees in each factor. In the exchange-symmetric subspace take the quotient $P_1=P,\ P_2=-P$ as in §8. The quotient map to reference tensors of degree $r$ acts on the summand of degrees $i,r-i$ by symmetrization times $(-1)^{r-i}\binom ri$ due to factorials. Its norm in the reference spaces is at most $2^r$ by Cauchy–Schwarz and $\sum_i\binom ri^2\le4^r$. Thus the actual quotient norm squared is at least $((s-1/2)/4)^r$ times the squared tensor norm in the target. This estimate holds also after spin projection since the map commutes with rotations.

Let $r=2j+2$. In the angular state of two antipodal unit-axis fields, before including their separation normalization, the degree $r$ Wick state maps to $\sqrt2(-2)^r v_r(x)$ in the quotient, for $|x|=1$. This follows by multiplying the two translation exponentials with opposite arguments and setting $P_1+P_2=0$ (exchange symmetrization gives the same sign for this even degree). The $\sqrt2$ comes from the two Gaussian pairings. The fraction of the unit reference norm squared in spin two is the $P_2$ coefficient of $\eta^r$, namely $5r/((r+1)(r+3))$ by integration, at least $1/(r+1)$. Restoring the separation multiplies this squared norm by $2^{4s}$ for the coefficient of the radial power at dimension $2s+r$, exactly the weight of $F(D_j)$. Equivalently insert at smaller radius and extract this homogeneous degree, so a unit-radius state norm need never be taken. The resulting lower bound
\[
           2^{4s+1}\frac{(s-1/2)^r}{r+1}
\]
is sufficient.

The stress term adds $4^3 pF(3)$. Change the indicated weights by $-4^3 p A_j$. The relative size is at most $p C_1^N$ for a fixed $C_1>1$. Take $N=\lfloor\log(1/p)/(2\log C_1)\rfloor$ for small $p$. The changes preserve strict positivity, and (I3) gives (I1). All other contributions are unchanged from the exact Wick answer.

## 4. Higher exponents away from the endpoints

**Proved.** For a fixed integer $a>0$ use $\Re D>-a$ instead. There are only finitely many $\lambda_{n,j}\ge-a$ because $n$ grows and $j(j+1)\ge0$. Include a factor $(D-\lambda_{n,j})/(D+a+1)$ for **each occurrence**, using its appropriate level as in §1. These factors are uniformly bounded on the shifted half-plane. They are nonzero for $D\ge3$. At the finitely many early levels, all remaining inverse divisors are bounded or canceled, giving at most polynomial growth in $|D|$. For sufficiently large $n$ depending on $a$, the same rough $L^2$ estimate holds with a constant depending only on $a$, using $n(n-3-2a)-6\ge n^2/3$. Its iteration now starts with a polynomial factor in $1+|D|$. This suffices on compact Euclidean sets with both radii strictly between zero and one. The factors $r^{-a}$ are bounded there and all requested finite derivatives cost only further polynomial growth. Divide by a high enough power of $D+a+1$ to get a bounded function.

The disk coordinate becomes $(D-3)/(D+3+2a)$. In the product in (I3) replace each rising index three by $3+a$, and replace $D_j+D_k$ by $D_j+D_k+2a$ in the estimate of the coefficients. The exponential bound in $N$ is unchanged in form, which proves the last claim.

**Numerical diagnostics.** Run `python3 search/interpolate.py` for exact finite tests of the Gram comparisons, residues and telescoping products, and a truncated block example. See `output/interpolate.txt`. The size of the interpolating multipliers can grow very quickly.

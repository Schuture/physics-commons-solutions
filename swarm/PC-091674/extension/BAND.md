# The number of useful pairs of pupil modes

**Proved.** We give the two polynomial estimates used in [CUTOFF](CUTOFF.md). The proof keeps track of the bandwidth as it moves through the central binomial peak. We use $j$ for the polynomial order, $H$ for the minimum pupil degree, $d=\lfloor j/2\rfloor-H\ge0$, and
$$
   x=(s-t)/2,\qquad v=(t+s)/2,\qquad Y=1-x^2.
$$
A polynomial in $x$ is treated as an operator kernel in $d\lambda(t)d\lambda(s)=dt\,ds/4$ as in B1. Use the angles
$$
 -t=\cos\theta,\qquad s=\cos\phi,\qquad
 u=(\theta+\phi)/2,\quad b=(\theta-\phi)/2,\qquad
 x=\cos u\cos b,\quad v=\sin u\sin b.
$$
The torus frequencies $(i,k)$ in $\theta,\phi$ correspond to $(p,q)=(i+k,i-k)$ in $u,b$. Normalized torus integrals agree under this substitution by periodicity (a double covering). We use $i_{\rm imag}$ for the imaginary unit.

## 1. An oscillatory bound and the trace estimate

For $M\ge1$ and an integer $|q|\le M/10$, the Fourier coefficient in $b$ of
$$
            x^8 Y^P T_M(x),\qquad x=\cos u\cos b ,
$$
is $O_P(M^{-1/2})$ uniformly in $u$, for every fixed integer $P\ge0$. Here $T_M$ is the Chebyshev polynomial. Write $\Phi=\arccos x$, $c=\cos u$. On each smooth subinterval,
$$
      \Phi_b=c\sin b/\sqrt Y,\qquad
      \Phi_{bb}=x\sin^2 u/Y^{3/2}.
$$
If $|c|\ge0.4$ and $|\sin b|\ge|\sin u|$, then $|\Phi_b|\ge0.4/\sqrt2$ since $Y\le \sin^2u+\sin^2 b$. Split at the zeros of $x$ and turning points of $\cos b$. The phase derivative of $\pm\Phi-qb/M$ is monotone and separated from zero, giving $O_P(1/M)$ by one integration by parts, using bounded variation of the amplitude. On the rest, $|\Phi_{bb}|\gtrsim|x|$, since either $\sin^2u\ge0.84$ or $Y\le2\sin^2u$. Split into dyadic ranges $r/2<|x|\le r$, each a bounded number of intervals. Supremum and variation of the amplitude there are $O_P(r^8)$. Where the phase derivative has size at most $\sqrt{r/M}$ the length is $O(1/\sqrt{rM})$. On the rest use the monotone derivative estimate again, giving a total bound $C_P r^8/\sqrt{rM}$ per range. Summation proves the assertion. Sets with $x=0$ give zero integrand and the possible nonsmooth points at $Y=0$ are covered by one-sided limits.

Take a fixed $P$, $w=x^8Y^P$ and $D_w=8+2P$. For sufficiently large $j$ use
$$
 W_j=c_P i_{\rm imag}^j w(x)T_{j-D_w}(x)
$$
with real normalization chosen for coefficient one on $b_j=i_{\rm imag}^j(C_j(x)-C_j(0))$. This is possible with a fixed coefficient by cosine multiplication, since $w$ has nonzero highest harmonic. There are only a fixed number of other harmonics, of the same parity with bounded coefficients. The polynomial vanishes at zero, so subtraction at zero in every $b_n$ is exact.

Expand in cosines in $\theta,\phi$, with separate degrees $i,k\ge0$ and $i+k\le j$. Projecting on degrees $\ge H$ kills terms with $i<H$ or $k<H$. Going from the cosine series to the pupil has bounded synthesis norm because the uniform measure is dominated by a constant times arcsine measure. The surviving matrix has rank at most $j-2H+1$. For $d\ge j/50$ the trace estimate follows from bounded Hilbert–Schmidt norm and rank. Otherwise $|q|=|i-k|\le2d+1\le(j-D_w)/10$ for large $j$. At each such $q$ the sum of squares over $p$ of the torus coefficients is at most $C_P/j$ by the preceding bound and Parseval in $u$. The cosine coefficients differ from the corresponding torus coefficients by bounded factors. Hence the squared Hilbert–Schmidt norm after projection is at most $C_P(1+d)/j$. Multiplication by the square root of the rank proves
$$
       \|P_{\ge H} W_j P_{\ge H}\|_1\lesssim (1+d)/\sqrt j .        \tag{F10}
$$

## 2. The high-mode duals

We construct Hermitian operators $M_{j,H}$ of parity $j$, supported on $P_{\ge H}$, with
$$
 \begin{aligned}
 \operatorname{tr}M_{j,H} b_n&=\delta_{jn}\quad(1\le n\le j),\\
 \|M_{j,H}\|_{\rm op}&\lesssim \frac{\sqrt j}{1+d},
        &\quad \|M_{j,H}\|_{\rm HS}&\lesssim\sqrt j .               \tag{F11}
 \end{aligned}
$$
First suppose $d\le C_0\sqrt j$ for a large fixed $C_0$. Use the antidiagonal $i+k=j$ in the Legendre matrix, $i,k\ge H$. Pairings with every lower polynomial are zero. The entries of $b_j$ on it have moduli comparable to
$$
                 2^{-j}\binom ji\gtrsim_{C_0} 1/\sqrt j
$$
by its leading term, the Legendre leading coefficients from B1 and Stirling (adjust constants at finite $j$). Put the reciprocal conjugate of each such entry divided by the number $j-2H+1$ of entries on this antidiagonal. Hermiticity is preserved, the trace pairing is one, and both norm bounds follow from one entry per used row and column. This also covers $j=1$.

Suppose henceforth $d>C_0\sqrt j$. Write
$$
    D=d^2/j,\quad \kappa=c_0 d/j,\quad
    P=3000,\qquad D_w=16+2P,\qquad J=j+D_w
$$
with sufficiently small fixed $c_0>0$. We will first get an approximate dual with summable errors. Choose a real even smooth bump $\varphi$ supported in $(-1,1)$ with integral one. Start with the kernel
$$
 K(t,s)=c_P i_{\rm imag}^{-j}\kappa^{-1}
      x^{16}Y^{P-3/2}\varphi(v/(\kappa Y)) T_J(x) .
$$
Its exact pairings with $b_n$, $1\le n\le j$, equal $\delta_{jn}$ by choosing a fixed real normalization, allowing a parity sign. Indeed the integral in $v$ contributes $\kappa Y$ since $\kappa Y<1-|x|$ for $|x|<1$. The remaining integral uses the weight $x^{16}Y^P$ against arcsine measure. Its product with $T_J$ has frequencies starting at $j$ with a nonzero fixed coefficient there. This is the same normalization argument as in (S5.6).

### 2.1. Transfer to an angular operator

On the angular square $(0,\pi)^2$ factor out the fixed trigonometric polynomial
$$
       A=x^8\sin^2\theta\sin^2\phi
$$
from the kernel **including** the Jacobian. Precisely, with normalized angle measures $d\theta/(2\pi)$, $d\phi/(2\pi)$ on the two circles, use
$$
 G=\frac{\pi^2 K}{x^8\sin\theta\sin\phi}
$$
on that square and extend by zero to the rest of the torus, using the cancelled formula at $x=0$. Pairings against a pupil kernel are angular integrals with $A G$ and the conjugate kernel in the cosine coordinates, by $d\lambda(t)d\lambda(s)=\sin\theta\sin\phi\,d\theta d\phi/4$. The same transfer of any replacement for $G$ gives a pupil operator, with operator and Hilbert–Schmidt norms bounded by constants times the corresponding norms of the replacement. Indeed $x^8$ is a fixed sum of separable bounded factors and the maps $f(t)\mapsto\sin^2\theta f(-\cos\theta)$ and $f(s)\mapsto\sin^2\phi f(\cos\phi)$ from pupil to circle are bounded by change of variables.

We have
$$
            \|G\|_{\rm HS}\lesssim\kappa^{-1/2},\qquad
            \|G\|_{\rm op}\lesssim (\kappa\sqrt j)^{-1}.            \tag{F12}
$$
To check this, the angular operator is unitarily equivalent on the positive square to the pupil operator with kernel a constant times
$$
 \frac{\kappa^{-1} x^8Y^{P-3/2}\varphi(v/(\kappa Y)) T_J(x)}
 {(1-t^2)^{3/4}(1-s^2)^{3/4}}.
$$
On the support $1-t^2,1-s^2\asymp Y$, and at each $t$ the interval of $s$ has length $O(\kappa)$. This gives the first bound. For the second, use the product of the operator with its adjoint as in B2 §5. Split signs of $x$ and signs in the cosine first. On the common half domain, with $h'=|t-t'|$, $X=\max(|x|,|x'|)$, $Y_*=\min(Y,Y')$, the difference phase derivative in $s$ is bounded below in modulus by $c h' X$ and its second and third derivatives by $C h'Y_*^{-7/2}$. These follow by integrating the next derivative of $\arccos$ between $x$ and $x'$. The product amplitude and its derivatives of order $r\le2$ are bounded by $C\kappa^{-2-r} X^6 Y_*^{P-10}$. This uses the extra powers of $1-t^2,1-s^2$ only on the bump support. As in (S5.7), two integrations by parts with vanishing boundary terms cost at most $C(jh')^{-2}X^{-4}Y_*^{-7}$ times that derivative bound. The length of integration is $O(\kappa)$, so the product kernel is bounded by
$$
         C\kappa^{-1}\min(1,(j\kappa h')^{-2}).
$$
Row and column integrals are $O(1/(j\kappa^2))$. This proves (F12).

Project $G$ on circle frequencies of absolute value at least $H+10$ in each argument. This preserves the norm bounds. Transfer back with $A$ as above. The new operator is exactly supported on $P_{\ge H}$, since a polynomial in either pupil variable of degree less than $H$ gives angular frequencies less than $H+10$ after multiplying by $A$. Take the Hermitian part and project to parity $j$ by signed reflection. Neither increases either norm, and the errors in the desired real pairings can only decrease in modulus.


### 2.2. Fourier coefficients discarded by the cut

Write $\widehat G(i,k)$ for the angular Fourier coefficients and set $p=i+k$, $q=i-k$, $\delta=||p|-j|$. We claim for every discarded pair
$$
 |\widehat G(i,k)|\le C D^{-10}(1+\delta)^{-280}
                                  (1+|q|/d)^{-8}.                 \tag{F13}
$$
The constants may depend on $c_0$ and $P$, fixed before taking $C_0$ large. On the support in the positive square, $|\sin b|\le\sin u$, $Y=\sin^2 u+\cos^2u\sin^2 b\asymp\sin^2u$ and $|\sin b|\le2\kappa\sin u$. Thus $|b|\lesssim\kappa$, and
$$
 |\Phi_u-1|\le C\kappa^2,\qquad |\Phi_b|\le C\kappa .
$$
Indeed $\Phi_u=\sin u\cos b/\sqrt Y$ and $1-\Phi_u^2=\sin^2 b/Y$. Split the exponential phases in $T_J$. For clarity we give sufficient bounds for integrations by parts up to order 620. For $1\le r\le620$,
$$
 |\partial_u^r(\Phi_u-1)|\le C_r\kappa^2 Y^{-2r},\qquad
 |\partial_b^r\Phi_b|\le C_r Y^{-2r}.
$$
The first follows by differentiating $-\sin^2 b/(Y(1+\Phi_u))$ with $b$ fixed. The second follows by differentiating $c\sin b/\sqrt Y$, using $|\sin b|\lesssim\sqrt Y$. The amplitude with the exponential removed, denoted $g$, satisfies for $0\le r\le620$
$$
 |\partial_u^r g|\le C_r\kappa^{-1}Y^{P-4-3r},\qquad
 |\partial_b^r g|\le C_r\kappa^{-1-r}Y^{P-4-3r}.
$$
These bounds follow by the product rule, using the two sines in the denominator comparable to $\sqrt Y$, and the factor $\sin b=O(\kappa)$ surviving every $u$ derivative of $v$. All derivatives used here vanish at the boundary of the square on approach along the support, by the powers of $Y$ and the zero extension of the bump. Thus the integrations may be made on lines at fixed $u$ or fixed $b$ without boundary contributions. The support area is $O(\kappa)$.

For $\delta\ge d/2$, the phase derivative $\pm J\Phi_u-p$ has modulus at least $c\delta$ by choosing $c_0$ small and $C_0$ large. Its reciprocal has $r$th derivative bounded by $C_r\delta^{-1}Y^{-2r}$, using $J\kappa^2\lesssim d$ and the preceding derivative bounds. Repeated integration by parts gives $|\widehat G|\le C_R\delta^{-R}$ for $R\le620$. For general $\delta$ remove the carrier $\exp(\pm i_{\rm imag}J u)$ and differentiate the residual using $J\kappa^2\lesssim D$, obtaining
$$
 |\widehat G|\le C_R\left(\frac{1+D}{1+\delta}\right)^R .
$$
Here and below the trivial $L^1$ estimate covers bounded frequency denominators, including the fixed shift $D_w$.

For $|q|\ge d/2$ use the derivative $\pm J\Phi_b-q$ of modulus at least $c|q|$, with reciprocal derivatives bounded by $C_r |q|^{-1}\kappa^{-r}Y^{-2r}$ since $J/|q|\lesssim1/\kappa$. Thus $|\widehat G|\le C_R(\kappa |q|)^{-R}$. In all three estimates total derivative order $R$ on the amplitude and reciprocal factors consumes at most $3R$ extra powers of $Y^{-1}$, already covered by $P$. These bounds also give $|\widehat G|\le C_R(1+|q|/d)^{-R}$ everywhere.

On a discarded pair either $\delta\ge d/2$ or $|q|\ge d/2$, since otherwise $|i|,|k|\ge(j-d)/2>H+10$. In the first case take the geometric mean of the $\delta^{-620}$ estimate and the global $q$ estimate at order 16. In the second take the geometric mean of the global $\delta$ estimate at order 560 and the $(\kappa|q|)^{-620}$ estimate. Use $D\ge1$, $D\le d$ and $\kappa d=c_0 D$. Both give (F13).

### 2.3. Uniform bias repair

To estimate each error use Parseval against $A b_n$, $1\le n\le j$. The Fourier coefficients of this test are bounded by a constant, supported in $|p|\le n+12$ by total degree. For $|p|\ge j/2$ and $|q|\le j/100$ they are bounded by $C/\sqrt j$. Indeed then $n\ge j/2-12$, the subtracted constant has no such frequencies, and the bound in §1 applies to $x^8 T_n(x)$ with only fixed frequency shifts from the sine factors.

For $|p|\ge j/2$, summing the $q$ factor in (F13) times these coefficient bounds costs at most $C d/\sqrt j$ for the inner range. For $|q|> j/100$ it costs at most $C d(d/j)^7$. Their sum is at most $C D$, using $d/\sqrt j=\sqrt D$ and $d\le j$. The $p$ sum costs $C(1+j-n)^{-279}$. For $|p|<j/2$ use the trivial test bound, costing $O(d\,j^{-279})$ in both sums together before the common $D^{-10}$. Thus, denoting the transferred, symmetrized operator by $N_j$, we have
$$
 |\operatorname{tr}N_j b_n-\delta_{jn}|
              \le C D^{-9}(1+j-n)^{-270}.                           \tag{F14}
$$
For $n<2H$ the pairing is zero exactly because of the support and the total degree of $b_n$.


It is important that a correction set **all** its pairings through $j$. A row dual through a smaller degree may change responses already repaired. We will prove in §3 that for $0\le r=j-n\le j^{1/40}$ with $n$ of matching parity, there exist exact correction operators $E_{n,j}$ supported on degrees $\ge H$ with
$$
 \begin{aligned}
 \operatorname{tr}E_{n,j} b_a&=\delta_{na}\quad(1\le a\le j),\\
 \|E_{n,j}\|_{\rm op}&\le C(1+r)^{13},&
 \|E_{n,j}\|_{\rm HS}&\le C\sqrt j(1+r)^{13}.                      \tag{F15}
 \end{aligned}
$$
For larger $r$ and $n\ge2H$ use the exact correction $\Lambda_{n,j}$ in (U2) with both norms at most $C j^5$. Thus one can subtract all the errors in (F14), including the diagonal error, without changing any other desired pairing. All operators can be taken Hermitian with parity $j$. The cost in operator norm of the short range is $O(D^{-9})$, that of the rest is at most $C D^{-9} j^{5-269/40}$. Each is $O(\sqrt j/(1+d))$ since $D=d^2/j>1$. The Hilbert–Schmidt cost is $O(\sqrt j)$ by the same estimates. Together with (F12) these prove (F11).

## 3. Simultaneous corrections near the top order

The idea in this step is to pool a narrow strip of angular Fourier pairs and invert their entire finite response. We derive an approximation with a triangular inverse of at most polynomial growth. All exponents here are loose fixed choices.

### 3.1. An angular generating function

Let $R=1+r\le 1+j^{1/40}$ and $\rho=\exp(-1/R)$. For $|p-j|\le r+8$, $q\equiv p\bmod 2$, use normalized Fourier coefficients in $u,b$. Then on $|z|=\rho$,
$$
 \sqrt{2\pi j}\sum_{a\ge0}
   \widehat{T_a(\cos u\cos b)}(p,q)\ z^{a-p}
   =\left(\frac{1-z^2}{1+z^2}\right)^{1/2}
               +O\left(\frac{R^{10}+q^2 R^{3/2}}j\right).           \tag{F16}
$$
The series has no negative powers by total degree. The square root takes value one at zero.

To prove this, use $1+2\sum_{a\ge1} T_a(x) z^a=(1-z^2)/(1-2xz+z^2)$. Taking the $p$th Fourier coefficient in $u$ and dividing by $z^p$ gives
$$
 \frac{1-z^2}{\sqrt{\Gamma}}\,(w/z)^p,\quad
 \Gamma=(1-z^2)^2+4z^2\sin^2 b,\quad
 w=\frac{2z\cos b}{1+z^2+\sqrt{\Gamma}} .
$$
These formulas follow by geometric summation, taking $\sqrt\Gamma=1$ at zero. The denominator polynomial in $z$ for the original generating function has only unit-circle roots at fixed real $u,b$. Likewise $\Gamma=(1+z^2-2z\cos b)(1+z^2+2z\cos b)$, so $|(1-z^2)/\sqrt\Gamma|\lesssim R^2$. The root $w$ satisfies $(w+w^{-1})\cos b=z+z^{-1}$ when $\cos b\ne0$ and $|w|<1$ by continuity from zero, since $z+z^{-1}$ lies outside $[-2,2]$. At $\cos b=0$ use $w=0$.

We have the uniform bound
$$
               |w/z|\le \exp(-c\sin^2 b/R).
$$
Indeed write $U=-\log|w|$ and $V=1/R$. The point $(z+z^{-1})/2$ lies both on the ellipse with semiaxes $\cosh V,\sinh V$ and on that with semiaxes $|\cos b|\cosh U,|\cos b|\sinh U$. This forces $U\ge V$ and $|\cos b|\sinh U\ge\sinh V$, since the minor axis has the larger relative increase. It follows that $U-V\ge c V\sin^2 b$ by the mean value theorem, first for $U\le V+1$, then trivially in the remaining range.

At $|b|\le c'/R^2$ for sufficiently small fixed $c'$, write $A_z=(1+z^2)/(1-z^2)$. We have
$$
 \frac{1-z^2}{\sqrt\Gamma}=1+O(R^2 b^2),\qquad
 \log(w/z)=-A_z b^2/2+O(R^4 b^4),\qquad
 \Re A_z\gtrsim 1/R .
$$
The first two follow by expanding the square root and the logarithm with $|1-z^2|\gtrsim1/R$ and the denominator of $w/z$ equal to 2 at zero angle. The real part formula is $(1-|z|^4)/|1-z^2|^2$. Both exponentials, exact and quadratic, have moduli at most $e^{-c p b^2/R}$ here. By interpolation of the two exponents their difference is at most $C p R^4 b^4 e^{-c p b^2/R}$. By evenness the Fourier multiplier may be taken to be $\cos(q b)$, differing from one by at most $q^2 b^2/2$. The same integral occurs at $\pi$, with positive sign because $p+q$ is even. Outside these neighborhoods the integrands are $O(R^2 e^{-c p/R^5})$ by the ellipse bound, including the Gaussian tails in the integrated estimate.

Consequently after multiplying by $\sqrt j$ the Gaussian replacement errors are at most
$$
 C\sqrt j\int_{\mathbb R}
     ((R^2+q^2)b^2+pR^4 b^4)e^{-c p b^2/R}\,db
     + O(j^{-2})
        \lesssim (R^{10}+q^2R^{3/2})/j .
$$
The leading integral is $\sqrt{2\pi/(p A_z)}$ by the Gaussian integral, also for complex $A_z$ of positive real part by analyticity. The two neighborhoods, the factor $1/2$ of the generating function, and normalized circle measure give the stated normalization. Replacing $\sqrt{j/p}$ by one costs $O(R^{3/2}/j)$. This proves (F16).

### 3.2. Pooling a central strip

For each $t=n,n+2,\ldots,j$ use all angular pairs
$$
      i+k=t+4,\qquad |i-k|\le c_1\sqrt j/R^6
$$
for fixed sufficiently small $c_1>0$. Their number is comparable to $c_1\sqrt j/R^6$ for sufficiently large $j$ uniformly in this range. Both indices are at least $H+2$ since $d>C_0\sqrt j$. Average their Fourier coefficient functionals on the full torus against
$$
         A_0=\sin^2\theta\sin^2\phi ,
$$
with the tested polynomial inserted at $x=(\cos\theta+\cos\phi)/2$. Multiply the row by $\sqrt{2\pi j}$. As functionals on pupil kernels these use operators supported on degrees $\ge H$, by the transfer argument in §2.1 with $A_0$ in place of $A$. Their operator norms are $O_{c_1}(R^6)$ by one entry per frequency row and column in the average. Their Hilbert–Schmidt norms are $O(\sqrt j)$ by the triangle inequality. The conjugation convention for representing a functional on kernels is the Hilbert–Schmidt inner product, conjugate linear in the representing operator.

For input $T_a$ these rows have zero response at $a<t$ by total degree and also at opposite parity. The constant subtraction in $b_a$ has no effect. Using (F16) and the finitely many shifts from $A_0$, their generating functions with weights $z^{a-t}$ on $|z|=\rho$ are
$$
     f(z)+O(R^{10}/j+c_1^2 R^{-21/2}),\qquad
     f(z)=\frac{(1-z^2)^4}{16}
                  \left(\frac{1-z^2}{1+z^2}\right)^{1/2}.
$$
In fact a shift $(i',k')$ brings a factor $z^{4-i'-k'}$ and changes $q$ by at most four. Summing gives $z^4(\tfrac12-\tfrac14(z^2+z^{-2}))^2$. The error bound includes the fixed changes in $q$. The response on $b_a$ follows by a diagonal column factor $\sqrt2 i_{\rm imag}^a$.

By the coefficient estimate on the circle, each response error through $j$ for $T_a$ is at most a constant times the displayed error since $\rho^{-r}\le e$. On the block $n,n+2,\ldots,j$, the upper triangular matrix of the coefficients of $f$ has inverse given by those of $1/f$, with absolute row sums $O(R^{11/2})$ by $|1/f|\lesssim R^{9/2}$ on that circle. The perturbation in absolute row sum times this inverse bound is at most
$$
              C R^{13/2}(R^{10}/j+c_1^2 R^{-21/2})<1/2
$$
for fixed small $c_1$ and sufficiently large $j$. Thus the actual block for $b_a$ has inverse row sums $O(R^{11/2})$ by a Neumann series. Take its first row combination of the pooled functionals. All lower indices below $n$ remain exactly zero. Passing to the Hermitian part takes the real part on Hermitian inputs, and the parity projection preserves the answer. This proves (F15), with room in both norm bounds. Finite initial orders in the entire construction can be covered by the antidiagonal dual of §2 with adjusted constants.

The use of very large differentiation orders is solely to make the discarded tail smaller than the polynomial loss in (U2). Neither these constants nor the auxiliary Fourier rows are proposed for small instruments. The finite convex program in B2 and the separately certified bench designs avoid that issue.


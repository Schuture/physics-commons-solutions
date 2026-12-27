# A positive sum rule on the diagonal, including at finite derivative order

## 1. Results

**Proved.** This supplement gives an explicit version of the boundary functional in [DIAGONAL.md](DIAGONAL.md), with a sum over **all** radial energies and a uniform truncation estimate. The stress comparison uses the two small certified polynomials in that file. None of this supplement is an input to the main mixed-correlator result.

Use a unit identity, $1/2<s\le 3/5$, nonidentity dimensions at least $2s$, and the positive convergent identical-scalar expansion on the analytic diagonal. In the following notation the measure has the factor $4^E$ **removed**,
\[
         G(z,z)=1+\int_{[2s,\infty)}(4\rho(z))^E\,d\mu(E).
\]
Thus a primary contributes its squared coupling $\kappa^2$ at $E=D$ and weights $\kappa^2\,4^{-n}\sum_j b_{n,j}$ at $E=D+n$ in (1) of the notes. We only need the resulting positive expansion, with even levels in relating primary weights to the sum. Let $H$ be as in (D4), $\mathcal E(z)=H(z)-H(1-z)$ and $N$ as in (D19).

There is a positive weight function $w_s$ (nonnegative, allowing the indicated zeros) such that
\[
 \begin{array}{ll}
 w_s(2s)=1,\qquad
 w_s(2s+\delta)\ge 1+\delta/3 & (0\le\delta\le1/10),\\[2mm]
 w_s(E)\asymp
  [1-\cos(\pi(E-2s))]\,4^E E^{-4s-2} & (E\ge2s+1/10).
 \end{array}                                                       \tag{G1}
\]
There are no zeros except $2s+2n$ with positive integer $n$. The weight is continuous including at $2s$.

* **Proved, full crossing.** One has
\[
              \boxed{\displaystyle\int w_s(E)\,d\mu(E)=2 .}       \tag{G2}
\]
The part at $E>A$, for $A\ge2$, is $O(A^{-2})$.
* **Proved, finite crossing.** With just the diagonal crossing derivatives through an odd order $m$ at $1/2$, one has
\[
          \left|\int_{E\le m/32}w_s(E)\,d\mu(E)-2\right|
                            \le C/m .                            \tag{G3}
\]
The part of this cut sum at $E>A$ is again $O(A^{-2})$. All constants may be uniform in the stated $s$ range. This is about the cut measure. With only finite jets one may lack any control on the full weighted integral above the cut.
* **Proved, approximate crossing.** When $N(\mathcal E)<\infty$, with no crossing equations imposed, the error is given by an explicit real linear functional of the residual,
\[
       \int w_s(E)\,d\mu(E)-2=\omega_s(\mathcal E),
                  \qquad |\omega_s(\mathcal E)|\le10 N(\mathcal E). \tag{G4}
\]
Equations (G7)–(G12), (G14) and (G15) below specify the kernel. In particular this functional needs no choice of an extension from a subspace.

**Computer-assisted (certified) corollary.** Suppose there is a scalar of dimension $e=2s+\delta$, $0\le\delta\le1/10$, with squared coupling $L^2$, and let $p$ denote the spin-two weight at three. Under full crossing,
\[
         (1+\delta/3)L^2 + c_s(1+\cos(2\pi s))p\le 2,             \tag{G5}
\]
where $c_s=1/2$ in N1 and $c_s$ in general is as in (D1). With diagonal jets through order $m$ this still holds with $O(1/m)$ added to the right. With a residual of finite norm the right side can instead be taken to be $2+\omega_s(\mathcal E)$. In (G5) one can include on the left the exact cost in (G2) of every other family. In particular near the Wick curve one can lose coupling both to a shift of $e$ above the curve and to a stress term. The unknown size of $L$ still matters. Section 7 extends the identity down to $2s-1/10$ and proves (G17) for the whole single-correlator range already certified in N1.

**Comparison.** The bosonic Polyakov block integral in [Paulos and Zheng](https://arxiv.org/pdf/2107.01215), (3.6)–(3.12), is closely related to the positivity mechanism. Here we derive the endpoint identity from a scalar integral equation, use radial states directly, and give error control when only jets or a residual estimate are available. We do not use positivity or convergence of an assumed functional expansion.

## 2. The scalar integral equation

**Proved.** Use the coordinate $B=\sqrt z\sqrt{1-z}$ of (D6). The left half of the cut domain, $\Re z<1/2$, corresponds to the right half of the $B$ plane slit along $[1/2,\infty)$. The inverse is
\[
               z=\tfrac12-\sqrt{\tfrac14-B^2}
\]
with the principal root. On $0<r\le 1/2$ write $f(r)=H(z(r))$. Use real $y$ to parameterize the negative cut $z=-t$, $t>0$,
\[
 \begin{split}
 a=e^y&=\sqrt{t(1+t)},\quad w=\log(1+t),\quad x=t/(1+t),\\
 \alpha(y)&=e^{-2s w},\quad q(y)=y-\tfrac32 w,\quad
 R(y)=e^{q(y)}=\sqrt{x(1-x)}\le 1/2,\\
 \mathcal L(v)&=\frac1{\pi\cosh v}.
 \end{split}                                                       \tag{G6}
\]
The bound on $R$ follows by maximizing $\sqrt t/(1+t)$ at $t=1$. The symbol $r$ in this file means a value of $B$, not the radial OPE variable $\rho$.

First assume full crossing. Then $H$ gives a bounded analytic function on the whole right half-plane in $B$, by the symmetry, analyticity at the fixed point, and DIAGONAL §3. By the harmonic mean-value formula the value of its real part at $B=r$ is the Poisson integral on the imaginary axis. For example map the half-plane to the disk by $(B-r)/(B+r)$ and apply the mean-value theorem at the center. The two boundary real parts at $B=\pm ia$ are equal. The density on $a>0$ is $2r/(\pi(r^2+a^2))$, or $\mathcal L(y-\log r)\,dy$. By (D4),
\[
 \begin{split}
 f &= Af+P g,\qquad
 P h(r)=\int_{\mathbb R}\mathcal L(y-\log r)\,h(y)\,dy,\qquad
 A f=P[\alpha f(R)],\\
 g(y)&=\int [1-\cos(\pi(E-2s))]\,
                       t^{-2s}(4\rho(x))^E\,d\mu(E)\ \ge0 .
 \end{split}                                                       \tag{G7}
\]
Indeed the first term on the cut is $\alpha H(x)=\alpha f(R)$, and $\alpha x^{-2s}=t^{-2s}$. The upper and lower boundaries of the slit will be treated separately in §5 if crossing fails.

### Iteration

**Proved.** The bounded functions $A^n1$ decrease to zero. To see this, their limit $b$ satisfies $b=Ab$ by bounded convergence and is continuous on $0<r\le1/2$ by the kernel. There is a positive majorant $D(r)=C-\log r$ with $D\ge AD$. In fact the difference is the integral against $\mathcal L(y-\log r)$ of
\[
       (1-\alpha)(C-y)-\tfrac32\alpha w
                 \ \ge\ (1-\alpha)(C-y-\tfrac32).
\]
Here $2s\ge1$, and the log kernel has integral one and mean zero. The average of $y_+=\max(y,0)$ with density proportional to $(1-\alpha)\mathcal L(y-\log r)$ is uniformly bounded. Its numerator is at most $2r/\pi$ by integrating $y e^{-y}$ over $y>0$, and the denominator is at least $c r$ by integration on $1\le y\le2$. This proves the majorant for large enough fixed $C$. For any $\epsilon>0$, a positive maximum of $b-\epsilon D$ would be attained at a positive $r$, impossible by $b-\epsilon D\le A(b-\epsilon D)$ and $A1<1$. This proves the claim.

For a starting $r$ the sum $\sum_{n\ge0} A^n P$ has a kernel $\phi_r(y)\,dy$ defined by summing the nonnegative densities. Its key properties are
\[
 \begin{split}
  &\int\phi_r(y)(1-\alpha(y))\,dy=1,\\
  &\phi_r(x)=\mathcal L(x-\log r)+
      \int\phi_r(y)\alpha(y)\mathcal L(x-q(y))\,dy.                \tag{G8}
 \end{split}
\]
The first identity telescopes $A^n1-A^{n+1}1$, and the second separates the first term of the series. The log derivative of $\mathcal L$ has modulus at most one, so the ratios of any two values of each density, hence also of the sum, are bounded by the exponential of the distance. Local finiteness follows from the first identity, giving finite continuous densities everywhere. Iterating (G7) now gives $f(r)=\int\phi_r g$.

## 3. An endpoint kernel

**Proved.** We give details of the limit as $r\downarrow0$. In particular, the pointwise vanishing of $\mathcal L(y-\log r)$ must not be used to discard a boundary term in the normalization.

All estimates here are uniform also in $r$. Each $\phi_r$ is a positive mixture of $\mathcal L(x-u)$ with $u\le\log(1/2)$, by (G8). This implies
\[
 e^{-x}\le \phi_r(x)/\phi_r(0)\le(5/4)e^{-x}\quad(x\ge0),\qquad
 \phi_r(x)/\phi_r(0)\le e^{-x}\quad(x\le0).
\]
For the first pair of inequalities take the ratio for each $\mathcal L$ explicitly. In particular $\phi_r(0)\le2\sqrt2$ by (G8) on $y\ge\log\sqrt2$ where $1-\alpha\ge1/2$. It is bounded below by a positive constant as well since $1-\alpha\le2s e^{2y}$ on $y<0$ and the upper bounds are integrable with this weight.

A more precise estimate on the left will allow dimensions arbitrarily close to $2s$. Define a measure $\eta_r$ on real $u$ by adding to $\delta_{\log r}$ the image of $\phi_r(y)\alpha(y)\,dy$ under $u=q(y)$. Then $\phi_r=\mathcal L*\eta_r$. Define
\[
 k(b)=\int_{|b|}^\infty(v-|b|)\mathcal L(v)\,dv,\qquad
                 \tfrac12\mathcal L\le k\le2\mathcal L.
\]
The bounds follow from $e^{-|v|}/\pi\le\mathcal L(v)\le2e^{-|v|}/\pi$. For a fixed $x$ one has
\[
 \begin{split}
 k*\eta_r(x)&=J_r(x)-(\log r-x)_+,\\
 J_r(x)&=\int\phi_r(y)\big[(y-x)_+-\alpha(y)(q(y)-x)_+\big]\,dy.
 \end{split}                                                       \tag{G9}
\]
In fact $\int\mathcal L(y-u)(y-x)_+\,dy-(u-x)_+=k(x-u)$ by symmetry. All the separate integrals for fixed $x$ are finite by the bounds already proved and $q(y)\le y$. Split the bracket in $J_r$ as
\[
   (1-\alpha)(y-x)_++\alpha[(y-x)_+-(q(y)-x)_+].
\]
The second term lies between zero and $3\alpha w/2$. The integral of this upper bound and the integral of $|y|(1-\alpha)$, both with weight $\phi_r$, are uniformly bounded by the preceding exponential estimates. Thus $J_r(x)=(-x)_++O(1)$ by (G8). In particular
\[
   \phi_r(x)\le C(1+|x|)\quad(x\le0).
\]

By uniform bounds and equicontinuity on each finite interval there are subsequential limits as $r\downarrow0$ with local uniform convergence. For example, take a diagonal subsequence first at rational points and use the ratio bounds. Each limit $\phi$ has the same bounds, is strictly positive, and satisfies
\[
   \int\phi(1-\alpha)=1,\qquad
   \phi(x)=\int\phi(y)\alpha(y)\mathcal L(x-q(y))\,dy .            \tag{G10}
\]
The bounds justify dominated convergence since $q(y)\le y$ on the negative tail. Likewise (G9) holds with no starting atom and with $k*\eta=J$, where $\eta$ is the image of $\phi(y)\alpha(y)\,dy$ under $q$.

### The two tails and uniqueness

For $x\to+\infty$, $\phi(x)\sim c_+ e^{-x}$ with $c_+=(2/\pi)\int \phi\alpha R>0$, by (G10). For $x\to-\infty$,
\[
 \begin{split}
 \phi(x)&=\frac8{\pi^2}(-x+D_s)+o(1),\\
 D_s&=\int\phi(y)\left[(1-\alpha)y+\tfrac32\alpha w\right]dy .    \tag{G11}
 \end{split}
\]
To see this, the bracket splitting in (G9) and dominated convergence give $J(x)=-x+D_s+o(1)$. We use the exact convolution identity
\[
    \mathcal L=(8/\pi^2)\,\ell*\ell*k,\qquad \ell(x)=\operatorname{sech}^2(2x).
\]
For detail, with Fourier variable $\xi$ conjugate to $x$, the transforms of $\mathcal L,\ell$ are $1/\cosh(\pi\xi/2)$ and $(\pi\xi/4)/\sinh(\pi\xi/4)$ respectively. Substitute $t=e^{2x}$ or $t=e^{4x}$ and use the beta integral and gamma reflection, or integrate on a rectangle shifted by the imaginary period of the denominator up to sign. The second derivative of $k$ is $\mathcal L$ away from zero, with first derivative jump $-1$ at zero, giving $\widehat k=(1-\widehat{\mathcal L})/\xi^2$ including the removable limit. These formulas prove the identity by multiplication and Fourier uniqueness for integrable continuous functions (one can convolve with Gaussians and take their width to zero). Thus $\phi=(8/\pi^2)\ell*\ell*J$ by nonnegative integration. Both copies of $\ell$ have mass one, mean zero and exponential decay. Since $J(x)=(-x)_++O(1)$, this proves (G11).

If $\phi_1,\phi_2$ are two such limits, their absolute difference $d$ is bounded, integrable near $+\infty$ and tends to a finite constant at $-\infty$. By (G10) and $q(y)\le y$, for any $T>0$,
\[
 \int_{-T}^\infty d(y)(1-\alpha(y))\,dy\le
   \int_{\mathbb R} d(y)\alpha(y)
       \left[\int_{-T-y}^\infty\mathcal L(v)\,dv-\mathbf 1_{y\ge -T}\right]dy .
\]
Indeed first bound $d$ by the positive integral of $d$ in (G10), then integrate in $x\ge-T$. In the variable $y+T$ the bracket is a fixed odd integrable function up to its value at zero. By bounded convergence with that integrable majorant the right side tends to zero. Hence $d=0$. This proves existence of a universal limit $\phi_s=\lim_{r\downarrow0}\phi_r$ with (G10)–(G11), independent of the data.

## 4. Energy weights and the shift from $2s$

**Proved.** For $E>2s$ set
\[
  w_s(E)=[1-\cos(\pi(E-2s))]
          \int_{\mathbb R}\phi_s(y)\,t^{-2s}(4\rho(x))^E\,dy,
       \qquad w_s(2s)=1 .                                      \tag{G12}
\]
These integrals use (G6), so $4\rho(x)=4t/(1+\sqrt{1+t})^2$. As $y\to-\infty$, for bounded $E$ the integrand apart from $\phi_s$ and the trigonometric factor is
\[
               e^{2(E-2s)y}(1+O(e^{2y})).
\]
By (G11) this gives $w_s(2s+\delta)=1+2D_s\delta+o(\delta)$ as $\delta\downarrow0$, using the integrals of $(-y)e^{2\delta y}$ and $e^{2\delta y}$ on the negative half-line. In particular the definition is continuous. For the weights with $\phi_r$ in place of $\phi_s$ on $E>2s$, the same calculation with the upper bound $C(1+|y|)$ gives a uniform upper bound on every bounded range of $E$, including the approach to $2s$.

For large $E$, the part with $t<1$ of the integral in (G12) is exponentially small relative to $4^E$. For instance bound $\rho(x)^{E-3}$ by $\rho(1/2)^{E-3}$ and use the convergent integral for the remaining power three. On $t\ge1$, we have $\phi_s(y)\asymp t^{-1}$, $dy\asymp dt/t$ and
\[
    -\log\rho(x)=2\operatorname{arctanh}(1/\sqrt{1+t})
                              \asymp t^{-1/2}.
\]
Thus the integral is comparable to $4^E E^{-4s-2}$, by substitution of $E/\sqrt t$. The upper bound works uniformly with $\phi_r$ too. In fact after division by $4^E E^{-4s-2}$ the limit for $\phi_s$ is $2c_+\Gamma(4s+2)/2^{4s+2}$ by this substitution and dominated convergence. On bounded ranges away from $2s$ the integral is positive and bounded above and below, uniformly on closed energy intervals with $E-2s$ bounded below by a positive constant, by the estimates of §3. This proves the second line of (G1).

Under full crossing $\int_{E\le 2A}4^E\,d\mu(E)=O(A^{4s})$ for $A\ge2$. Indeed evaluate the aligned series at radial modulus $1-1/(2A)$ and use crossing to small arguments. The center value is uniformly bounded by the first derivative as in DIAGONAL §4. The same estimate holds for $\mu$ cut as in (G3) by (D13). Consequently the cost above $A$ is $O(A^{-2})$ by summing dyadic intervals. This uses also the uniform upper bound with $\phi_r$. We can now pass to $r\downarrow0$ in $f(r)=\int\phi_r g$ by interchanging the positive integrations, taking the limit first at each $E>2s$ by the bounds of §3 and then integrating in $E$ with these majorants. The term in $g$ at $E=2s$ vanishes identically. Since $f(0)=2-\mu(\{2s\})$, we obtain (G2).

### An explicit lower bound at a small dimension shift

**Proved.** Let $c=2s$, $0<\delta\le1/10$, $h=2\delta$, $c'=c+3h/2\le3/2$. Multiply (G10) by $e^{h x}$ and integrate. The elementary beta integral of $\mathcal L$ gives
\[
   \int \phi_s(y)e^{h y} e^{-c'w}\,dy
                =\cos(\pi h/2)\int\phi_s(y)e^{h y}\,dy .
\]
All terms are integrable since $0<h<1$. At $E=c+\delta$,
\[
 t^{-c}(4\rho(x))^E =
       e^{h y-\delta w}\left(\frac{2}{1+e^{w/2}}\right)^{2E}
                        \ \ge\ e^{h y-c'w}.
\]
Thus, writing $dP_c=\phi_s(y)(1-e^{-cw})dy$ for the probability in (G10),
\[
 \begin{split}
 w_s(E)&\ge\cos(\pi\delta)
          \int\phi_s(y)e^{h y}(1-e^{-c'w})\,dy\\
       &\ge\cos(\pi\delta)
       \exp\left\{h\int F_{c'}(y)\,dP_c(y)\right\},\qquad
 F_b(y)=y+\frac{3w}{2(e^{bw}-1)} .                                \tag{G13}
 \end{split}
\]
For the second line take the logarithm of the ratio $(1-e^{-c'w})/(1-e^{-cw})$, bound its increment below by the final derivative $w/(e^{c'w}-1)$ times $c'-c$, and use convexity of the exponential.

The function $F_b$ is increasing in $y$. Indeed $dw/dy=2t/(1+2t)<1$ and the derivative of $v/(e^v-1)$ for $v>0$ is at least $-1/2$, since $(v/2)\coth(v/2)$ is increasing by $\sinh v\ge v$. Also $F_{c'}\ge F_{3/2}$. The measure $P_c$ has an increasing density ratio relative to the probability proportional to $e^{-y}(1-e^{-3w/2})\,dy$. The factor $\phi_s(y)e^y$ is increasing by (G10), and $(1-e^{-cw})/(1-e^{-3w/2})$ is increasing since $b/(e^{bw}-1)$ decreases with $b$. Hence the mean in (G13) is at least the mean of $F_{3/2}$ in the latter measure. This comparison follows by integrating the product of differences of the two increasing functions, the density ratio and the test function, against two copies of the reference probability.

For the computation set $I(b)=\int e^{-y}(1-e^{-bw})\,dy=b\,\mathrm B(1/2,b+1)$ by integration by parts and $e^{-y}=1/\sqrt{t(1+t)}$. The integral with an extra $y$ equals $I(b)$ plus the average of $\log(t(1+t))/2$ multiplied by $I(b)$, using the normalized density proportional to $t^{-1/2}(1+t)^{-b-3/2}dt$. The second term of $F_b$ contributes $3I'(b)/2$. Thus its normalized mean in the measure proportional to $e^{-y}(1-e^{-bw})\,dy$ is
\[
       1+\frac3{2b}+\tfrac12\psi(1/2)+\tfrac12\psi(b+1)-\psi(b+3/2)
\]
by differentiating the beta integral, with $\psi=\Gamma'/\Gamma$. At $b=3/2$ this is $11/6-2\log 2>4/9$, using gamma recursion and the duplication identity from the substitution $t=(1+x)/2$ in $\mathrm B(z,z)$. For the strict comparison one may sum $\log2=2\sum_{j\ge0}3^{-2j-1}/(2j+1)$ through $j=2$ and bound the rest geometrically. Finally $(1-5\delta^2)(1+8\delta/9)\ge1+\delta/3$ throughout this interval. This proves (G1) by (G13) and $\pi^2<10$.

## 5. Explicit boundary functional and finite jets

**Proved.** First take general data of finite $N(\mathcal E)$. As shown in DIAGONAL §7, $H$ is bounded in the closed left half of the cut domain, and the aligned radial estimate used in §4 above holds with a data-dependent constant. Thus the integrals in (G12) again give a summable cost. The same boundedness holds for $H_m$ in the proof of (D3) by (D13), uniformly in $m$ for finite crossing jets. The following calculation applies in both situations.

Define
\[
 \mathcal C_{\mathcal E}(r)=\frac1{2\pi}
      \int_0^\infty\log\left(\frac{\sqrt{1/4+v^2}+r}
                                    {\sqrt{1/4+v^2}-r}\right)
                       \Re\mathcal E'(1/2+i v)\,dv .             \tag{G14}
\]
This is the correction to the Poisson integral from the two sides of the slit in the $B$ plane. Here are details of the sign and constants. The real part of the analytic function $H(z(B))$ is continuous across the slit by conjugation. For $B=b+i0$, $b>1/2$, one has $z=1/2+i v$, $v=\sqrt{b^2-1/4}$ and $dz/dB=i b/v$. Hence its derivative in the positive imaginary direction on that bank is $-(b/v)\Re H'(1/2+i v)$, and the opposite derivative on the other bank. The summed outward normal derivatives in Green's identity give $(2b/v)\Re H'$. The Green function in the right half-plane with pole at $r$ is $(2\pi)^{-1}\log|(B+r)/(B-r)|$, as follows by subtracting the two logarithmic fundamental solutions and testing the flux at $r$. Integrating it against this normal sum, using $db=(v/b)\,dv$ and $\mathcal E'=2\Re H'$ on the seam, gives (G14). The terms containing the normal derivative of the Green function cancel across the slit. Its imaginary-axis normal derivative produces the Poisson kernel of §2.

For completeness, apply the identity initially at $0<r<1/2$. The small arc around the slit tip makes a vanishing contribution since the function is bounded and its derivative costs at most an inverse square root there. On arcs of radius $T\to\infty$ the derivative is $O(1/T)$ by the disk estimates in DIAGONAL §6 for the aligned bound, taking local continuations over each edge separately. They apply at all large radii here because that aligned bound holds for all radial arguments. The Green function is $O(1/T)$ with derivative $O(1/T^2)$. At the origin the Green function is $O(|B|)$ and the derivative of the bounded function is $O(1/|B|)$ on either bank. This latter estimate also follows by the direct radial expansion at small $z$ after removing the identity and taking complex disks of fixed relative size. At other finite imaginary-axis points one has local analytic continuation up to the bank. These estimates justify the boundary limits. Continuity gives the result at $r=1/2$ by the integrable logarithm.

On the cut, (D4) holds exactly without crossing. But to express $H(x)$ by the left value $f(R)$, one must add $\mathcal E(x)$ when $t>1$. Thus (G7) becomes
\[
 f=Af+P[g+\alpha\mathbf 1_{t>1}\mathcal E(x)]+\mathcal C_{\mathcal E}.
\]
Iterating it as in §2 and taking the limit as $r\downarrow0$ gives (G4) with
\[
 \boxed{\displaystyle
 \omega_s(\mathcal E)=-\int\phi_s(y)\alpha(y)
              [\mathbf1_{t>1}\mathcal E(x)+\mathcal C_{\mathcal E}(R(y))]\,dy .}
                                                                    \tag{G15}
\]
Indeed the sum of iterates of the last term equals $\mathcal C_{\mathcal E}(r)+\int\phi_r\alpha\,\mathcal C_{\mathcal E}(R)$. The first summand vanishes in the limit.

We give uniform bounds for these operations. The term with $t>1$ costs at most $2N$ since $\alpha|\mathcal E(x)|\le N$ there and $1-\alpha\ge1/2$. For the seam, set $b=\sqrt{1/4+v^2}$. By the positive power series in $r/b$,
\[
  \frac1r\log\frac{b+r}{b-r}\le
    2\log\frac{b+1/2}{b-1/2}=4\,\operatorname{arsinh}(1/(2v)).
\]
Its integral with weight $(1+v)^{-1/2}$ is at most nine. On $0<v<1$ use
$\int_0^1\operatorname{arsinh}(1/(2v))\,dv=
\operatorname{arsinh}(1/2)+\tfrac12\operatorname{arsinh}(2)<5/4$ by integration by parts. On $v>1$ integrate $1/(2v^{3/2})$. We have
\[
     \int\phi_r\alpha R\le \frac{5\pi}{8}\phi_r(0)
                           \le \frac{5\pi\sqrt2}{4}
\]
by (G8) and $\mathcal L(q)=2R/(\pi(1+R^2))$. The same holds in the limit. Hence the bound in (G4) follows from $2+45\sqrt2/8<10$. These bounds, or the uniform pointwise bounds of §3, justify all iterations and limits of the signed errors. In this calculation the analytic function $\mathcal E$ is the entire residual on the cut domain, including the elementary leg factors. No exchange of a singular functional with a conditionally convergent primary series is needed.

### Error with only $m$ jets

**Proved.** Apply (G15) with the radial cut $E\le m/32$ of DIAGONAL §4. We estimate the two integrals directly. For $1<t\le m$ the residual on the segment is exponentially small in $\sqrt m$ by (D16). For $t>m$ the cost $\alpha|\mathcal E(x)|$ is bounded by a constant by (D13) and the uniform bound on the left. The tail of $\phi_s$ here is $O(1/m)$ since $e^y=\sqrt{t(1+t)}$.

For $0\le v\le m$ the derivative in (G14) is $O((1+v)^2/m^3)$ by (D17). For $v\ge m$ it is $O(1/v)$ by the large-radius disk bound just used. Divide the logarithm by $r$ as above. Its bound is integrable up to $v=1$ and $O(1/v)$ thereafter. Consequently $|\mathcal C_{\mathcal E}(r)|=O(r/m)$ uniformly. This proves (G3) by the bound on $\int\phi_s\alpha R$. The same proof gives $O(1/(1+|\log\delta|))$ error on the corresponding cut with the small compact-disk residual hypothesis and the choice of $m$ in (D22).

## 6. The cost of stress

**Computer-assisted (certified).** Use the polynomial $k$ of (D6), unrelated to the convolution kernel of §3 here. Its value as a function of $B$ is bounded and analytic on the right half-plane. The comparison on the imaginary axis and the Poisson formula imply
\[
          k\le A k+P\left[t^{-2s}G_{3,2}(x,x)\right]
\]
where $k$ on the left and in $A$ is evaluated at $B=r$. By iteration as in (G7)–(G8) and passage to $r=0$, this gives
\[
    c_s\le \int\phi_s(y)\,t^{-2s}G_{3,2}(x,x)\,dy .
\]
The integrability follows at once from (D5) and the estimates of §3. The trigonometric factor in (G12) at every stress energy $3+2n$ is $1+\cos(2\pi s)$. Therefore its total cost in (G2) or (G4) is at least $c_s(1+\cos(2\pi s))p$. In (G3) omitting its own energies above $m/32$ loses only $O(m^{-2})$ by the aligned estimate for that family, using (D5) and boundedness of $p$ from the first derivative. Keeping just the leading scalar weight and using (G1) proves (G5) in all three cases.

**Numerical diagnostics.** [search/green.py](search/green.py) checks the convolution identity, the seam correction on nonsymmetric analytic functions, the error estimates, the normalization, endpoint slope, comparison with stress including its descendants, the shift bound and the sum on a function with only odd shifted radial levels. For the last test use $G=1-z^{2s}+(z/(1-z))^{2s}$, whose nonidentity part equals $(4\rho)^{2s}[(1-\rho)^{-4s}-(1+\rho)^{-4s}]$. This is only a diagonal test. The quadrature of (G10) is a diagnostic using a mesh and a tail closure with the predicted slope, with no claim of rigorous error. See [output/green.txt](output/green.txt). The theorem uses the analytic estimates above, independent of these samples.


## 7. Both signs of the scalar shift, covering all of N1

**Proved.** We now strengthen and extend (G1). In (G2)–(G4) one may allow all dimensions down to $2s-1/10$. Extend the same weight $w_s$ as specified below. It obeys
\[
 \begin{array}{lll}
 w_s(2s+\delta)\ge1+5\delta
     & -1/10\le\delta\le0,\\
 w_s(2s+\delta)\ge1+\delta/3
     & 0\le\delta\le1/2,\\
 w_s(2s+\delta)\ge1+\delta/2
     & 0\le\delta\le1/2,\quad s\le13/24 .
 \end{array}                                                       \tag{G16}
\]
The proof of the positive-shift estimate below is independent of the shorter small-shift estimate (G13).

**Computer-assisted (certified) application.** Under the single-correlator hypotheses in N1 with at most one relevant nonidentity scalar, §16 of the notes already gives $1.001<e<1.479$. Hence all nonidentity dimensions are at least $2s-1/10$ and $-0.08<\delta=e-2s<0.469$. Equations (G2) and (G16), including the stress comparison of §6, show that
\[
 \boxed{\quad
 \big[1+\tfrac12\max(\delta,0)-5\max(-\delta,0)\big]L^2+
        \tfrac12(1+\cos(2\pi s))p\ \le\ 2 .\quad}                 \tag{G17}
\]
There is no assumption on the size of $p$, which may be zero. With all crossing jets through order $m$ instead, (G17) holds with the same $O(1/m)$ allowance as in (G5), for large $m$. This follows because the finitely many tests of §16 then apply. Again, the inequality allows a scalar coupling smaller than the Wick value at $e=2s$.

### Below the Wick dimension

Write $c=2s$ and first consider a radial term of energy $E=c-a_0$ with $0<a_0\le1/10$. Add $B(z)^{-2a_0}$ times its weight to the definition of $H(z)$. Integrate this prescription over all such terms. This cancels the diverging power at zero since $4\rho(z)/z=1+O(z)$ and $B^2=z(1-z)$. The remainder from these terms is $O(|z|^{1-1/10})$ uniformly up to the banks near zero. The added function is symmetric, so $\mathcal E$ is unchanged. The resulting value at zero is still $2-\mu(\{c\})$. On the cut the added real part per unit weight is $\cos(\pi a_0)e^{-2a_0 y}$ and the added real-segment value at $R$ is $e^{-2a_0 q(y)}$. Thus replace the contribution to $g$ in (G7) per unit weight by
\[
    e^{-2a_0 y}
      \big[1-e^{-(c-3a_0)w}-
      (1-\cos(\pi a_0))(1-H_0)\big],\qquad
    H_0=e^{a_0 w}\left(\frac2{1+e^{w/2}}\right)^{2E}.             \tag{G18}
\]
Use the integral of (G18) against $\phi_s(y)\,dy$ as $w_s(E)$ on this added interval. The integrand without $\phi_s$ is uniformly bounded at $+\infty$ and $O(e^{1.8 y})$ at $-\infty$. The formula tends to $1-\alpha$ as $a_0\downarrow0$. Hence the weight joins continuously at $c$ by (G10).

All preceding integral identities apply with this change. For clarity, the bounded function in the left half-plane is now the modified $H$. At infinity the added functions are bounded. In obtaining the aligned estimate at $x\uparrow1$ using finite $N$, the original $H(1-x)$ is at most $O((1-x)^{-1/10})$ and thus still meets the required $O((1-x)^{-c})$ estimate. For finite jets, the center bound follows from the first derivative with the positive lower factor $\sqrt2(c-1/10)-c$ for nonidentity states. The proof of (D12) includes the additional low energies with the identity, since their coefficients in (D10) are bounded by $C(j+1)^{4s-1}$ by the binomial formula. They also give a bounded contribution to the real growth estimate for (D13). High-energy deletion and (D14) are unchanged. Bound (D15) still holds for the original $H_m$ because the additional cost $O(|z|^{-1/10})$ near zero is bounded by its right side there, using (D9), and likewise at the crossed endpoint. Hence (D16)–(D17) apply to the unchanged difference. This proves the asserted extension of (G2)–(G4).

We give explicit lower estimates on (G18). Since $H_0\ge e^{-(c-2a_0)w}$, the bracket is at least
\[
   (1-6a_0^2)(1-e^{-(c-3a_0)w}).
\]
Indeed the ratio $(1-e^{-(c-2a_0)w})/(1-e^{-(c-3a_0)w})$ is at most $(c-2a_0)/(c-3a_0)\le8/7$, and $1-\cos(\pi a_0)\le5a_0^2$. Moreover $(1-e^{-(c-3a_0)w})/(1-e^{-cw})\ge1-3a_0$. Thus it suffices to estimate the expectation of $e^{-2a_0 y}$ in $dP_c=\phi_s(1-\alpha)dy$.

The mean of $y$ in $P_c$ is at most one. To prove it, compare with the probability proportional to
\[
          \frac{e^{-y}}{1+e^{-2y}/4}\,(1-e^{-w})\,dy.
\]
The density ratio of $P_c$ to this reference is decreasing. For the $\phi_s$ factor use (G10), a mixture of kernels proportional to $e^{-y}/(1+R^2e^{-2y})$ with $R\le1/2$. For the remaining ratio use $c\ge1$. It follows by integrating differences as for (G13) that the mean of $y$ cannot be larger. In the coordinate $u=\sqrt{x}$ the reference measure before normalization is $4u^2\,du/(1+u^2)$ on $(0,1)$, of mass $4-\pi$. Here $y=\log u-\log(1-u^2)$. For the negative term use $4u^2/(1+u^2)\ge2u^2$, and for the positive term use $4u^2/(1+u^2)\le2u$. The unnormalized mean is at most $-2/9+1<4-\pi$. Thus convexity yields
\[
  w_s(c-a_0)\ \ge\ (1-6a_0^2)(1-3a_0)e^{-2a_0}
       \ \ge\ (1-6a_0^2)(1-3a_0)(1-2a_0)\ge1-5a_0.
\]

### Up to half a unit above the Wick dimension

Let $0<\delta<1/2$, $E=c+\delta$, $h=2\delta$, $b=c+3\delta$. The first inequality in (G13) with these parameters remains valid since $h<1$. In fact (G12) is a sum of that lower bound and the exact remainder
\[
 \begin{split}
   \mathcal D={}&(1-\cos(\pi\delta))
       \int \phi_s(y)\,R^h\alpha
       \left[e^{\delta w}
              \left(\frac2{1+e^{-w/2}}\right)^{2E}-1\right]dy.
 \end{split}                                                       \tag{G19}
\]
This follows by writing $e^{hy-bw}=R^h\alpha$ before the application of (G10).

The first term in the decomposition, before multiplication by $\cos(\pi\delta)$, is the mean of
\[
            e^{hy}\frac{1-e^{-bw}}{1-e^{-cw}}
\]
under $P_c$. This function is increasing, as its log derivative is at least $2\delta-(3/2)\delta\,dw/dy>0$ by the derivative estimate following (G13). The mean therefore exceeds or equals that in the probability proportional to $e^{-y}(1-e^{-cw})\,dy$, since $\phi_s e^y$ is increasing. Integrate by parts as in §4 to obtain
\[
 \begin{split}
 w_s(c+\delta)&\ge J(c,\delta)+\mathcal D,\\
 J(c,\delta)
  &=\frac{\cos(\pi\delta)\,(c+3\delta)\,
      \mathrm B(1/2+\delta,c+1+\delta)}
          {(1-2\delta)c\,\mathrm B(1/2,c+1)}\\
  &=\frac{\pi(c+3\delta)\Gamma(c+1+\delta)}
        {2c\,\mathrm B(1/2,c+1)\Gamma(3/2-\delta)
                                    \Gamma(c+3/2+2\delta)} .       \tag{G20}
 \end{split}
\]
The last line uses gamma reflection. In particular $J(c,0)=1$ and
\[
       J(c,1/2)=\frac{\sqrt\pi}{2c}
                       \frac{\Gamma(c+3/2)}{\Gamma(c+1)}.
\]

We give simple rational bounds for both terms, in two ranges. Use the corresponding row of constants.
\[
\begin{array}{c|rrrr}
 1\le c\le c_{\max} & p_0 & p_1 & l_1 & l_2\\ \hline
 c_{\max}=6/5 & 1/30 & 23/20 & 7/80 & 69/2000\\
 c_{\max}=13/12 & 3/16 & 6/5 & 1/10 & 1/25
\end{array}
\]
First,
\[
      \log J(c,\delta)\ge\delta\,[p_0+p_1(1/2-\delta)] .          \tag{G21}
\]
Indeed $\psi'(t)=\sum_{n\ge0}(n+t)^{-2}$ is decreasing and at least $1/t$ by integration. This formula also follows by taking two derivatives in the logarithm of $\Gamma(t)=\lim_{n\to\infty} n^t n!/(t(t+1)\cdots(t+n))$, whose limit and derivatives follow by scaling the beta integral for $\mathrm B(t,n+1)$ at zero. Hence
\[
 \log J(c,1/2)\ge
        \log\frac{3\pi}{8c}+\frac{c-1}{2(c+3/2)}\ \ge\ p_0/2 .
\]
The first estimate integrates the log derivative of the gamma ratio starting at $c=1$. For the second, the lower bound decreases with $c$, and one can use $\pi>3.14$ and $\log v\ge1-1/v$ at the two rational endpoints. The numerical bounds $3.14<\pi<22/7$ used here can for instance be checked by $\pi/4=4\arctan(1/5)-\arctan(1/239)$ (by the addition formula), bounding the alternating series through degree nine by its next term. Also
\[
 \begin{split}
 -\partial_\delta^2\log J
    &=9/(c+3\delta)^2-\psi'(c+1+\delta)
            +\psi'(3/2-\delta)+4\psi'(c+3/2+2\delta)\\
    &\ge9/(c+3/2)^2+4/(c+5/2)\ \ge\ 2p_1.
 \end{split}
\]
Subtract the right side of (G21) and use concavity and the endpoint inequalities.

For (G19) use $R^h\ge R$ and $1-\cos(\pi\delta)\ge4\delta^2$ by concavity of the sine up to $\pi/4$. Put $H_1=\delta+E/2\ge1/2+3\delta/2$. The logarithm of the factor before the minus one in the bracket is at least $H_1 x+3H_1 x^2/8$. Indeed $w\ge x+x^2/2$ and
\[
 \log\frac{2}{1+\sqrt{1-x}}\ge x/4+3x^2/32 .
\]
For the latter inequality the derivative on the left is $((1-x)^{-1/2}-1)/(2x)$, with all series terms nonnegative. Exponentiating, the bracket is at least $H_1[x+(3/8+H_1/2)x^2]$.

For $j=1,2$, the moments $K_j=\int\phi_s(y)\alpha R x^j dy$ satisfy
\[
 K_j\ge \frac{3}{4c}
       \frac{2\,\mathrm B(j+1,c+3/2)}{1+(j+1)/(c+5/2+j)}
       \ \ge l_j .
\]
To check this, by the kernel mixture of (G10),
\[
      \frac{c_+ e^{-y}}{1+e^{-2y}/4}\le\phi_s(y)\le c_+e^{-y}.
\]
Normalization gives $c_+\ge1/I(c)\ge 3/(4c)$ since $\mathrm B(1/2,c+1)\le\mathrm B(1/2,2)=4/3$. In the lower integral substitute $x=t/(1+t)$, obtaining $2c_+\int_0^1 x^j(1-x)^{c+1/2}/(1+x)\,dx$. Apply convexity of $1/(1+x)$ in this beta measure. The resulting lower bound decreases with $c$ (or use the integral at $c_{\max}$ before convexity), giving the stated rational inequalities by direct substitution.

It follows that $(w_s(c+\delta)-1)/\delta$ is bounded below by
\[
 p_0+p_1(1/2-\delta)
   +4\delta(1/2+3\delta/2)\big[l_1+(5/8+3\delta/4)l_2\big].
\]
This cubic is decreasing on $[0,1/2]$ in both rows. Its derivative is increasing there and at $1/2$ equals $-p_1+8(l_1+l_2)+15l_2/8<0$. The minimum $p_0+5(l_1+l_2)/2$ is greater than $1/3$ in the first row and greater than $1/2$ in the second. Continuity covers $\delta=1/2$. This completes the proof of (G16).

**Numerical diagnostics.** The same [green.py](search/green.py) tests (G18), the estimates of both moments and the curvature and endpoint inequalities in (G20)–(G21), as well as the final lower comparisons on meshes in $\delta$. The stated inequalities use only the analytic bounds and rational arithmetic above.


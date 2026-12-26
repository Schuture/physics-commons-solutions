# Reducing the logarithm by changing the Fourier phases

**Proved by hand.** This supplement improves the small-contrast asymptotics in [NOTES.md](NOTES.md) by replacing the logarithm in the Maxwell and scalar lower bounds by an iterated logarithm. A Fourier multiplier of modulus one changes the profile in the axial first-order factor. The choices on neighboring frequencies are tied together smoothly over intervals much wider than an axial gap. This allows an almost exact unitary comparison near each resonant pair of momenta. There are still enough independent signs in the multiplier to balance the derivative of the profile. Two local estimates on the initial profile will be important. One controls the spatial average of its squared derivative. The other controls its partial Fourier sums in short intervals of frequencies. I derive both from the same finite-gap equations as in the notes.

## 1. Bounds [proved]

Use the conventions and hypotheses of the notes. With \(h=400+\log(1/\delta)\), for
\(0<\delta\le\exp(-10^{12})\) we get
\[
 \boxed{\displaystyle
 W_{\rm M}(\delta)\ge 10^{-36}\frac{\delta^4}{\log h},\qquad
 \frac{L\sqrt{\lambda_{\rm mid}}}{2\pi}\le10^{44}\delta^{-4}\log h .}       \tag{F1}
\]
With the sharper estimates in §§7–8 of the main notes the layer construction can improve the two constants in (F1) to \(10^{-23}\) and \(10^{33}\), respectively, as shown in (F26) below. I retain (F1) as the comparison for the finite Fourier versions. As in the notes these are bounds for an actual complete gap and a cubic period. The scalar corollary here, for \(d=2,3\), is
\[
 W_d(\delta)\ge10^{-17}\frac{\delta^2}{\log h},\qquad
 \frac{L\sqrt{\lambda_{\rm mid}}}{2\pi}\le10^{28}\delta^{-2}\log h .       \tag{F2}
\]
The very small contrast threshold simplifies elementary estimates with high powers of logarithms. For the whole range \(0<\delta\le1/2\) one may combine this with (1) in the notes, using (1) above this threshold.

Throughout, equation numbers without a letter refer to `NOTES.md`. Background and seed inputs are the same as in §1 there. In particular I give the sign-selection argument, the control on short frequency intervals and the spectral stability proof here, without assuming additional published results. All statements through §7 are **proved**. Section 8 describes numerical tests and limitations.

### 1.1 Axial goal

Use (2) with \(B=\log N\ge10^{12}\). Write \(w=w_0\) in (3), chosen with additional properties below. In this supplement \(w\) is scalar until we apply the three-axis construction. I will obtain a smooth real \(L\)-periodic function \(\widetilde w\) of mean zero with
\[
 \|\widetilde w'\|_\infty\le10^5\sqrt{q\log B},\qquad
 \max_{0\le j\le3}\|\widetilde w^{(j)}\|_\infty\le B^{200}\sqrt q.       \tag{F3}
\]
For \(D=\partial_x-\widetilde w\), every eigenvalue \(e\le1.3\) of \(D^*D\) in **any** quasi-periodic fiber satisfies
\[
                       \operatorname{dist}(e,q\mathbb Z)\le .153q .    \tag{F4}
\]
This still gives (5) since \(1/2-3(.153)=.041\).

We use the slack \(N^{-1}\le q\le2N^{-1}\), \(10^6\log B\le B/100\) throughout, the latter by differentiation and the value at \(10^{12}\). In particular (3) gives
\(\|w^{(j)}\|_\infty\le B^3\sqrt q\) for \(0\le j\le3\).
Set
\[
    \Delta=qB^{6000},\qquad G=B^{10},\qquad
    r=r(k)=\frac{q}{k+\sqrt q}\quad (k\ge0).
\]
Sup norms are over the entire real line. Fourier series use \(e^{igx}\), \(g\in(2\pi/L)\mathbb Z\), with mean normalization.

## 2. Local power on one orbit [proved]

Take the adjusted endpoints from §4 of the notes and the invariant distribution from §2.1 there. We impose further events simultaneously with §5.2 there, where the total failure probability was \(<1/4\). The first additional requirement is
\[
          \int_I |w'|^2 \le 1000 q\, |I|
                   \quad\text{for all intervals } |I|\ge1/\Delta .     \tag{F5}
\]
Only small intervals relative to \(L\) are a concern. To obtain (F5), we derive a bounded primitive of \(W^2-\mathbb E W^2\) for \(W=w'+w^2\).

Put \(C(z)=\prod_i\sqrt{(z-a_i)(z-b_i)}\) with the branches in §3.2 of the notes, so \(T=F/C\) as in §5.3 there. Use
\(C(z)=z^N+C_1 z^{N-1}+C_2 z^{N-2}+\cdots\) at infinity. Define
\[
 f(y)=P(y)(y+c)+\sum_j d_j \frac{P(y)}{y-c_j},\qquad
 c=C_1+\sum c_i=-\mathbb EW/2,\qquad
 d=-(I-K)^{-1}(\operatorname{Var}_i y)_i.
\]
Here \(K\) and \(\operatorname{Var}_i\) use the unweighted (13)–(16), and \(C_1=-\sum_i(a_i+b_i)/2\). By (19) and \(L_i(yP)=D_i\operatorname{Var}_i y\), \(L_i(f)=0\). We have \(|d_i|\le 2.5 q^2\) by (16). Also \(|c|\le10^3 q B\) by (20) and its mean formula.

Use the angle primitive from §2.1 of the notes with \(y^j\) replaced by \(f(y)\). Explicitly let
\[
 A_i(\phi)=\frac{(-1)^{N-i}}2
 \int_0^\phi
       \frac{f(\mu_i(\theta))\,|d\mu_i/d\theta|}
            {\sqrt{|\mathscr R(\mu_i(\theta))|}}\,d\theta,\qquad
 A(x)=\sum_i A_i(\phi_i(x)).
\]
The integrands extend smoothly across the endpoints. Since \(L_i(f)=0\), the primitives are odd and periodic and vanish at \(\pi\). Moreover
\[
                         |A_i|\le10^5 q/\sqrt{iq}.
\]
In fact the integrand in energy coordinates is bounded in absolute value by \(H_i(y)/2\) times
\[
   |y-c_i|\left(|y+c|+\sum_{j\ne i}|d_j|/|y-c_j|\right)+|d_i|
        \le 10q .
\]
Use \(|y-c_j|\ge .49 q |i-j|\) from (6),(14), the harmonic sum and (19).

By (7) and interpolation, \(A'=\sum_i f(\mu_i)/\prod_{j\ne i}(\mu_i-\mu_j)\), the coefficient of \(1/z\) in \(f(z)/F(z,x)\), as follows also by partial fractions. The two leading coefficients of \(f\) are \(1,C_1\). Thus the coefficient of \(1/z^2\) in \(1/T\) equals \(A'+C_2-[y^{N-1}]f\). On the other hand, (8) gives
\[
 T=1+\frac{W}{2z}+\frac{3W^2-W''}{8z^2}+O(z^{-3}),\qquad
 [z^{-2}](1/T)=(W''-W^2)/8 .
\]
Indeed substitute the expansion into
\(z=TT''/2-(T')^2/4+(z-W)T^2\).
The constant in the identity for \([z^{-2}](1/T)\) is \(-\mathbb E W^2/8\) by invariance and smoothness on the compact torus. We get
\[
                    W^2-\mathbb E W^2=(W'-8A)' .                     \tag{F6}
\]
By the variance estimate in §5.1 of the notes, \(\mathbb E W^2\le 4\cdot 2.5 Nq^2+(10^3 qB)^2\le 21q\).

Conditional on the \(\mu_i\) at a fixed position, the signs of the branches \(\phi_i\) are independent and uniform, by the absolute Jacobian in §2.1 of the notes. Therefore \(A\) is a sum of independent uniform signs times numbers with sum of squares at most \(2\cdot10^{10}qB\). For such a sum with square sum \(v^2\), \(\Pr(|A|\ge t)\le2\exp(-t^2/(2v^2))\) by multiplying the bounds \(\cosh u\le e^{u^2/2}\) and optimizing the exponential parameter. Use \(t=B^2\sqrt q\) on the position mesh of §5.2 there, of size \(<N^{12}\). The failure probability is below \(1/8\). Between mesh points, (F6), (3) and \(W=w'+w^2\) bound the variation on the event of §5.2 by \(N^{-10}\), since \(|A'|\le1\) there. Hence
\(\|A\|_\infty\le 2B^2\sqrt q\).
Now \(\|W'\|_\infty\le 2B^3\sqrt q\), so integrating (F6) and using \(B^3\Delta\sqrt q\le q/100\) gives \(\int_I W^2\le22q|I|\) for the lengths in (F5). The inequality \(|w'|^2\le2W^2+2|w|^4\) proves (F5).


## 3. On short frequency intervals [proved]

We will use the following bound for the same choice of \(w\), after imposing the last event in §3.1 below. Write \(P_I\) for projection to a frequency interval \(I\) (either choice at its endpoints). Then
\[
 \|P_I w\|_\infty\le B^{60}\sqrt{r(k)M}
 \quad\left\{\begin{array}{l}
   0\le k\le B^{11},\quad r(k)\le M\le B^{11},\\
   I\subset[2k-4M,2k+4M].
 \end{array}\right.                                                   \tag{F7}
\]
The same holds with center \(-2k\) by reality. The distance \(r(k)\) interpolates between the momentum scales \(\sqrt q\) near zero and \(q/k\) at higher momentum. The main work is to get cancellation in \(w\) at this scale. We use the spectral parameter in the upper half-plane to control a nonlinear term in a first-order equation.

### 3.1 Concentration of the polynomial near positive energies

For \(0<k\le B^{11}\), consider
\[
       B^{40}r\le b\le k/8,\qquad \kappa=k+\mathrm i b,\qquad z=\kappa^2 .
\]
If this range is nonempty, \(k\ge\sqrt q\), \(k r\ge q/2\). We claim that on the chosen orbit
\[
                        |T(z,x)-1|\le B^3\sqrt{r/b}.                  \tag{F8}
\]
For the random part use \(S=\sum_i\log(z-\mu_i)\), taking arguments between \(0\) and \(\pi\). We may take \(l_i=1/\operatorname{dist}(z,J_i)\) in (26). Then
\[
       l_*\le1/(kb),\qquad \tau^2\le100q/(kb).
\]
Indeed the distance is at least \(2kb\) and at least the distance of \(\operatorname{Re} z\) to \(J_i\). The number of intervals with this real distance \(\le R\) is at most \(2R/q+4\), by (6). Sum for distances up to \(kb\), then from \(2^j kb\) to \(2^{j+1} kb\), \(j\ge0\), using \(kb\ge q\). With \(\lambda=\sqrt{Bkb/q}\) the condition \(\lambda q l_*\le.05\) holds. By (26) the chance of exceeding \(B^2\sqrt{r/b}\) in \(|S-\mathbb E S|\) is at most \(4\exp(-.3 B^{5/2}+125B)\).

Use a mesh of boxes in \(k,b,x\) of side at most \(N^{-20}\), selecting one point of the indicated set in each box meeting it and \(0\le x\le L\). We need fewer than \(N^{65}\) tests. The total failure probability is \(<1/8\). Using (7) as in §5.2 of the notes, the first derivatives of \(S\) and \(\mathbb E S\) on the line segments to the test points are bounded by \(N^8\). Indeed \(kb\ge q\) there by the endpoint bounds and the mesh size, \(|\kappa|\le2B^{11}\), and \(|\mu_i'|\le q N^4\). The ratio \(r/b\) changes by less than a factor \(1.1\). Hence the orbit can be chosen satisfying §5.2 of the notes, (F5), and
\[
                       |S-\mathbb E S|\le 2B^2\sqrt{r/b}
\]
everywhere in this parameter set.

Put \(X=S-\mathbb E S\) at a fixed pair \(k,b\). The variance estimates from (25) give \(\mathbb E |X|^2\le5\tau^2\), and \(\mathbb E e^{2\operatorname{Re}X}\le 2\) by the same formula. Thus
\[
 |\mathbb E e^X-1|\le
 \mathbb E\big[|X|(1+e^{\operatorname{Re}X})\big]\le 10\tau
\]
by integration on the line from 0 to \(X\) and Cauchy–Schwarz. By (12), \(F/P=e^X/\mathbb E e^X\). For the deterministic factor \(p'(\kappa)\) in \(T=(F/P)p'(\kappa)\), use the differentiated Cauchy formula from §3.2 of the notes. On \(|u-k|\le k/2\) the boundary height \(v(u)\le200q/k\) by \(v_i\le100\sqrt{q/i}\) and \(u\le\sqrt{iq}\) on \(I_i\). Elsewhere use (20). Consequently
\[
 |p'(\kappa)-1|\le 200q/(kb)+4000 q B/k^2 .
\]
This proves (F8), using \(b\le k/8,\ q/k\le2r\) and \(r/b\le B^{-40}\).

### 3.2 A modulated primitive

For \(0\le k\le B^{11}\) set \(Z(x)=e^{-2\mathrm i kx}w(x)\). We claim
\[
       \left|\int_I Z(x)\,dx\right|
          \le B^{40}\sqrt{r\,|I|}\qquad (|I|\le1/r).                 \tag{F9}
\]
At \(k\le\sqrt q\) this follows from \(\|w\|_\infty\le B^3\sqrt q\) and \(r\ge\sqrt q/2\). For other \(k\) put
\[
          A(b)=\sup_{0<|I|\le1/b}\frac{|\int_I Z|}{\sqrt{r |I|}} .
\]
In particular \(A(k/8)\le4 B^3\), using \(kr\ge q/2\). We first prove \(A(b)<B^{10}\) in the range of §3.1. Empty ranges will need only the elementary estimate at \(k/8\).

In that range take \(\psi=\sqrt T\) near 1, \(s=-\mathrm i\kappa\), and \(\chi=\psi'-w\psi\). Equation (8) as in §5.3 of the notes gives
\[
         \psi'=w\psi+\chi,\qquad
         \chi'=-w\chi+(-z+z/T^2)\psi .
\]
Put \(E=B^3\sqrt{r/b}\). Then \(|\psi-1|\le2E,\ |(-z+z/T^2)\psi|\le20 k^2 E,\ \|w\|_\infty/k\le E\) (use \(b\le k/8\) and \(kr\ge q/2\)). On an interval \([x,x+1/k]\), the integrating factor \(\exp(\int_x^u w)\) for \(\chi\) is between \(1/2\) and 2. The equation expresses \(\chi(u)\) as the inverse factor times \(\chi(x)\), up to an error of modulus \(\le80k E\). Its integral has modulus at most \(6E\) by the equation for \(\psi\). The inverse factor has integral \(\ge1/(2k)\), so \(|\chi(x)|\le200kE\).

Now set
\[
 m=\psi'/\psi+s/T,\quad
 R=(s-m+w)/(s+m-w),\qquad v=e^{-2\mathrm i kx}R .
\]
The denominator is nonzero since \(m-w=\chi/\psi+s/T\) differs from \(s\) by at most \(500 k E\). Differentiation gives
\[
 m'=W+s^2-m^2,\quad R'+2sR=w(1-R^2),\quad
                  v'+2bv= Z-\overline Z v^2,\qquad
 V:=\|v\|_\infty\le B^6\sqrt{r/b}.                                   \tag{F10}
\]
In particular \(V\le B^{-14}\). No periodicity of the modulation is needed.

Here is an estimate at the borderline square-root exponent of (F9). Let \(D\) be the supremum of \(|v(y)-v(x)|/\sqrt{r(y-x)}\) for \(0<y-x\le1/b\). It is finite by (F10). Write \(A=A(b)\). On an interval \(I\) of length \(t\le1/b\) we have
\[
 \left|\int_I\overline Z v^2\right|
 \le V^2 A\sqrt{rt}+300B V D A\,rt+N^{-10}\sqrt{rt}.                 \tag{F11}
\]
To see this, integrate \(\overline Z\) exactly, holding \(v^2\) at the left endpoints of successively bisected subintervals. The initial approximation is bounded by the first term. On each bisection of a piece of length \(u\) the change on its second half is bounded by \(2V D\sqrt{ru/2}\, A\sqrt{ru/2}\). Sum over the pieces at that level. After \(\lceil100 B\rceil\) levels the remaining error is at most \(2 V\|v'\|_\infty\|w\|_\infty t^2 2^{-100 B}\), which fits the last term since \(\|v'\|_\infty\le B^{13}\) by (F10), \(r\ge N^{-2}\) and \(t\le1/r\).

If \(A(b)\) first reaches \(B^{10}\) as \(b\) decreases, a maximizing interval there has length \(1/b\). Indeed the normalized primitive is continuous in the length, extending by zero at zero, and its modulus is periodic in the starting point. Compactness gives continuity of the maximum and attainment. A shorter maximizing length would contradict first attainment. At this first \(b\) we have, by (F10)–(F11) on all shorter or equal intervals,
\[
 D\le2V\sqrt{b/r}+(1+V^2)A+300 B V D A\sqrt{r/b}+N^{-10}.
\]
The coefficient of \(D\) on the right is at most \(300B^{-23}\). Therefore \(D\le3 B^{10}\). On the maximizing interval use the bound \(2V\) on the increment of \(v\) and solve (F10) for the integral of \(Z\). This gives
\[
 A\le 4 V\sqrt{b/r}+V^2 A+300B V D A\sqrt{r/b}+N^{-10}<B^{10},
\]
a contradiction. Thus \(A<B^{10}\) throughout that range.

To reach \(1/r\), break an interval into at most \(1+B^{40}\) subintervals of length at most \(1/(B^{40}r)\). Use the estimate just obtained at \(b=B^{40}r\), or the bound at \(k/8\) if \(B^{40}r>k/8\). Cauchy–Schwarz over the pieces proves (F9).

### 3.3 Projecting onto frequencies

To derive (F7), convolve \(w\) on \([-L/2,L/2]\) using
\[
             K(u)=L^{-1}\sum_{g\in I} e^{\mathrm i(g-2k)u}
\]
against the modulated function, restoring the factor \(e^{2\mathrm i kx}\) at the end. For a nonempty sum, on \(|u|\le L/2\) we have
\[
 |K(u)|\le 100 M/(1+M|u|),\qquad
 |K'(u)|\le 10^4 M^2/(1+M|u|).
\]
For intervals with at least two terms these follow from the number of terms and the geometric series, using \(|\sin(\pi u/L)|\ge2|u|/L\). For the derivative one can sum by parts with weights \(g-2k\) bounded by \(4M\) and of total variation at most \(8M\). For a singleton these estimates hold with \(M\) replaced by \(\max(M,1/L)\). In our range \(1/L\le B^{11}r\) since \(qL\ge10^{13}\). For each piece of length \(1/M'\) with \(M'=\max(M,1/L)\), starting at 0 on each side and shortening the last piece, integration by parts with (F9) costs at most \(10^5 B^{40}\sqrt{r M'}/(1+j)\) for piece number \(j\ge0\). The harmonic sum is \(<3B\) since \(L M'\le N^2\). These estimates imply (F7).


## 4. Phase multipliers [proved]

Let \(g_0=G^{-1}\), \(g_j=g_0+j\Delta\) up to the first \(J\) divisible by four with \(g_J\ge G\). Let \(\epsilon_0,\ldots,\epsilon_J\) be independent sign choices for now. Put
\[
 P_0(u)=2772\int_0^u v^5(1-v)^5\,dv\quad(0\le u\le1),\qquad
 \eta(t)=
 \begin{cases}
 \cos(\pi P_0(|t|)/2)& |t|\le1,\\
 0& |t|>1 .
 \end{cases}
\]
Here \(P_0(1)=1\) and \(P_0(1-u)=1-P_0(u)\). The even function \(\eta\) is \(C^5\). On the positive axis define
\[
 \beta(g)=
 \begin{cases}
 \epsilon_0 &0\le g<g_0,\\
 \displaystyle\sum_{j=0}^J\epsilon_j \mathrm i^j\eta((g-g_j)/\Delta)
        &g_0\le g\le g_J,\\
 \epsilon_J&g>g_J .
 \end{cases}
 \qquad \beta(-g)=\overline{\beta(g)} .                              \tag{F12}
\]
At the right endpoint we used \(\mathrm i^J=1\). The two overlapping summands have phases differing by a right angle up to signs, with magnitudes the cosine and sine of the same angle. Thus \(|\beta|=1\) everywhere. The function is linear in the signs and \(C^5\) including at the joins. We use
\[
 \widetilde w(x)=\sum_g \beta(g)\widehat w(g)e^{\mathrm i gx}.
\]
It is real, has mean zero and is smooth, since outside a finite band the multiplier is a real constant.

### 4.1 Shifted derivatives of the phases

For the operator comparison we need estimates stable under small shifts in \(g\). Put
\(\theta(t)=\eta(\max(0,|t|-1))\). With period 4 in the variable \(t\), use the Fourier expansion
\[
 \theta(t)\Delta\beta'(g-t\Delta)
      =\sum_{\ell\in\mathbb Z} b_\ell(g)e^{\pi\mathrm i\ell t/2}
                                      \qquad(-2\le t\le2).           \tag{F13}
\]
In particular it represents the shifted derivative without cutoff on \(|t|\le1\). Each \(b_\ell\) is linear in the signs. Both its coefficient at sign \(j\) and \(\beta\)'s coefficient within the transition region \(g_0\le |g|\le g_J\) are supported in \(||g|-g_j|\le3\Delta\). These supports lie in
\[
                 \mathcal A=\{B^{-11}\le |g|\le 2G\}.
\]
The sup norm plus total variation in the frequency variable of each coefficient in \(b_\ell\) is at most \(10^{60}/(1+\ell^2)\). For \(\beta\), restricted to its transition region and zero outside, it is at most \(10^{60}\).

Here are details of the generous constants. The first four derivatives of \(P_0\) on \([0,1]\) are bounded by \(10^9\), by expanding the polynomial. Consequently \(\eta,\theta\) have derivatives of orders \(0\) through 4 bounded by \(10^{11j}\) at order \(j\ge1\), and values bounded by 1. For instance differentiate \(e^{\mathrm i\pi P_0/2}\) using the product rule, with at most \(j!\) products and factors of size at most \(2\cdot10^9\). One can use \(10^{15}\) for \(\|\eta''\|_\infty\) as \(|P_0'|\le2772\). The coefficient functions at each join in (F12) have the same derivative bounds in units \(\Delta\). The plateau has zero derivative. In (F13) differentiate also up to once in \(g\) in units \(\Delta\), and up to twice in \(t\). The factors together have total derivative count at most four, including the derivative in (F13). Thus each resulting coefficient is bounded by \(10^{48}\). Integrate by parts twice in \(t\) for \(\ell\ne0\), with vanishing boundary terms, then use the support length \(\le12\Delta\) to get the variation estimate. This also proves absolute convergence in (F13). The bound on \(\beta\)'s coefficients includes the possible jumps from restricting to the transition region.

### 4.2 Auxiliary constraints on signs

We shall obtain the following bounds on both parts of \(\mathcal A\). For all intervals \(I\) contained in one part, set \(m=\max(q,|I|)\). Require
\[
 \begin{split}
 \|P_I \beta_{\rm tr} w\|_\infty&\le B^{120}\sqrt{qm},\\
 \|P_I b_\ell w\|_\infty&\le B^{120}\sqrt{qm}/(1+\ell^2)
                                      \quad(|\ell|\le N^{10}).         \tag{F14}
 \end{split}
\]
Here and below a multiplier followed by \(w\) acts on its Fourier coefficients, and \(\beta_{\rm tr}\) is restricted to \(g_0\le |g|\le g_J\) and zero elsewhere. We also use (F14) for the unrotated partial sums of \(w\), directly from (F7). Indeed with the center of \(I\) equal to \(\pm 2k\), take \(M=\max(r(k),m)\). Then \(r(k)\le 2B^{11}q\), \(M\le B^{11}\), and (F7) gives the stronger bound \(B^{73}\sqrt{qm}\). This works also with \(m\) from a larger enclosing interval in the same part. For \(|\ell|>N^{10}\) just use
\[
       \sum_{|\ell|>N^{10}}\sum_g |b_\ell(g)\widehat w(g)|\le N^{-6}.  \tag{F15}
\]
Use the coefficient bound, \(J+1\le N\), the fewer than \(N^2\) frequencies in \(\mathcal A\), \(|\widehat w(g)|\le1\) and \(B\ge10^{12}\).

At each \(x\), either sum in (F14), multiplied by \(1+\ell^2\) in the second case, is a linear expression in the signs. Its coefficient of sign \(j\) is bounded by
\[
                  B^{85}\sqrt{q\min(m,\Delta)}.                     \tag{F16}
\]
In fact, restrict the sum to the support of this sign, of length at most \(6\Delta\) on one side. Summation by parts costs the sup norm plus total variation of the multiplier on this piece. Use the unrotated \(B^{73}\) bound for each partial sum and \(10^{60}\le B^5\). At most \(10(1+m/\Delta)\) signs occur. Thus the Euclidean norm of each row of coefficients is at most \(B^{87}\sqrt{qm}\). We can impose these constraints on a mesh, as detailed next.

### 4.3 Main constraints on signs

For \(\|\widetilde w'\|_\infty\), first remove the low and high plateaux, and the contributions at \(j=0,J\) in \(\beta_{\rm tr}\). Their total sup norm, for any choices of signs, is at most \(10\sqrt q\).

* For the low plateau, projection onto any interval of \(m_0\) consecutive Fourier modes has sup operator norm at most \(10(1+\log(m_0+1))\), by integrating the minimum of \(m_0/L\) and \(1/(2|x|)\) from the geometric sum on the period centered at zero. Summing by parts with multiplier \(\mathrm i g\) costs at most \(4g_0\) additionally. Hence the bound is \(<\sqrt q\) using \(\|w\|_\infty\le B^3\sqrt q\).
* For \(|g|>g_J\), use \(w'''\), summing by parts with \(-g^{-2}\) on each of the pieces \(2^j g_J<|g|\le2^{j+1}g_J,\ j\ge0\), separately on each side. This costs at most \(10^3\sum_{j\ge0}(B+j+1) 2^{-2j}G^{-2}\|w'''\|_\infty<\sqrt q\).
* The two endpoint sign contributions within the transition are bounded using (F16) restricted to their supports, summing by parts once more with \(\mathrm i g\). Their sum is \(\le B^{100}\sqrt{q\Delta}<\sqrt q\). The same calculation gives the bound \(q B^{3200}\) for each **individual** coefficient in the remaining sum.

We need a sharper bound on the **sum of squares** for the signs \(1\le j<J\). The positive-frequency coefficients in the derivative expression, apart from phases of modulus one, are
\[
 a_j(x)=\int_{\mathbb R} K(t)e^{\mathrm i g_j t/\Delta}
                       w'(x-t/\Delta)\,dt,\qquad
 K(t)=\frac{1}{2\pi}\int\eta(u)e^{\mathrm i u t}\,du .
\]
This is Fourier inversion, with the entire translated kernel used for each interior sign. The negative frequencies give their conjugate counterparts with conjugate phases. Let \(F_*(t)=(1+t^2)|K(t)|^2\). We have
\[
            \int F_*\le2,\qquad \int |F_*'|\le 10 .
\]
In fact \(\int\eta^2=1\) by the complementary squares in (F12) and \(\int(\eta')^2=(\pi/2)^2\int_0^1(P_0')^2\le7\) by the same symmetry, since \(\max P_0'=2772/4^5\). Parseval gives the first bound and also \(\int(1+t^2)|K'|^2\le5\) by replacing \(\eta\) with \(u\eta\). Use \(2|t|\le 1+t^2\) and Cauchy–Schwarz to prove the second bound. Integrating (F6) by parts with this weight gives
\[
 \int_{\mathbb R} F_*(t)|w'(x-t/\Delta)|^2dt\le 50 q .
\]
Indeed the integral with \(W^2\) instead is at most \(42q+10\Delta\|W'-8A\|_\infty\le 44q\), using §2. The boundary terms vanish since \(K=O((1+|t|)^{-2})\) by twice integrating by parts. Now use \(|w'|^2\le1.01 W^2+101 |w|^4\) and (3).

Periodize \(K(t)e^{\mathrm i g_0t/\Delta} w'(x-t/\Delta)\) onto \([-\pi,\pi]\). Its integrals against \(e^{\mathrm i jt}\) are \(a_j\). Parseval on that interval and Cauchy–Schwarz on each translate sum give
\[
 \sum_{1\le j<J}|a_j(x)|^2
    \le 4\pi\int_{\mathbb R} F_*(t)|w'(x-t/\Delta)|^2dt
    \le 200\pi q.                                                     \tag{F17}
\]
Indeed the sum of \((1+(t+2\pi n)^2)^{-1}\) over \(n\in\mathbb Z\) is at most \(1+2\sum_{n=1}^{\infty}1/(\pi n)^2<2\) on this interval. Thus the row norm for the full derivative from the interior signs is at most \(60\sqrt q\).

All the sign-dependent polynomials in (F14) and the derivative sum from the interior signs use only \(|g|\le 2G\). Use \(\lceil10^4 LG\rceil\) equally spaced samples in a period. Their maximum modulus controls the sup norm by a factor 2. For a direct check, write a trigonometric polynomial of degree \(d\le 2GL/(2\pi)\) as \(z^{-d}Q(z)\) with \(z=e^{2\pi\mathrm i x/L}\), where \(Q\) has degree at most \(2d\). On \(|z|\le1+1/(2d)\), \(d>0\), the maximum of \(|Q|\) is at most \(e\) times its maximum on the unit circle by the maximum principle applied also to \(z^{2d}Q(1/z)\). Cauchy's formula on circles of radius \(1/(2d)\) about unit points and differentiation of \(z^{-d}\) give an \(x\)-derivative bound \(20G\) times the original sup norm. The constant case is immediate. There are at most \(N B^{20}\) real main rows. For (F14) take real and imaginary parts for all contiguous sets of available frequencies, using the length from first to last frequency in \(m\), which is the most restrictive choice. There are at most \(N^{60}\) real auxiliary rows, since \(\mathcal A\) contains fewer than \(N^2\) frequencies.


## 5. Choosing the signs [proved]

There are \(n=J+1\) signs, where \(N/B^{6002}\le n\le N\). We use an entropy argument to fix nearly all of them in one step. All logarithms of probabilities in this argument are natural.

Start with a uniformly random sign vector \(X\). For each nonzero real coefficient row \(a\) round
\[
                    \frac{a\cdot X}{D\|a\|_2}
\]
to the nearest integer, breaking ties in a fixed way. Use \(D=1000\sqrt{\log B}\) for the main rows, \(D=100\sqrt B\) for the auxiliary rows. Each rounded integer has entropy at most \(100 e^{-D^2/16}\). In detail, by the exponential bound from §2 the mass at either \(j\) or \(-j\), \(j\ge1\), is bounded by \(2\exp(-D^2(j-1/2)^2/2)\). Use \(-p\log p\le \sqrt p\) there, and \(-p\log p\le1-p\) at zero. Summing gives the bound by a geometric series, since \(D\ge20\).

The joint entropy is at most the sum, by concavity of \(-p\log p\) applied to conditional probabilities and the chain rule (expand the log of a joint probability into successive conditional logs). Hence it is at most
\[
   100 N B^{20} B^{-10^6/16}+100 N^{60} e^{-625 B}
                \le u:= n B^{-30000}.                                \tag{F18}
\]
Thus some common value of the rounded rows has a preimage \(\mathcal S\) of uniform measure at least \(e^{-u}\), since entropy is an average of negative log probabilities.

There are two sign vectors in \(\mathcal S\) agreeing in at most \(n B^{-14000}\) positions. Here is a proof. Let \(f(X)\) be Hamming distance to \(\mathcal S\), changing by at most 1 if one coordinate changes. With \(\mu=\mathbb E f\), either tail at distance \(t\) is bounded by \(e^{-t^2/(2n)}\). Indeed expose coordinates successively. The increments of the conditional expectations are conditionally uniform on a pair of opposite values of modulus at most 1, by coupling the same remaining coordinates. Multiply the successive conditional exponential bounds \(e^{\lambda^2/2}\) and optimize. Since \(f=0\) on \(\mathcal S\), \(\mu\le\sqrt{2nu}\). The set \(-\mathcal S\) has the same measure, so some point in it has distance at most \(\mu+\sqrt{2n(u+1)}\) from \(\mathcal S\). This is at most \(n B^{-14000}\), using \(u\ge1\). Negation gives the assertion.

Take half the difference of the two vectors. This fixes all signs on which they differ and leaves zeros elsewhere. Every row now has absolute sum at most \(D\|a\|_2/2\) by the equal rounded values. Fill the remaining coordinates with uniform independent signs. By the same tail bound and a union bound over \(<2N^{60}\) rows, there is a filling with cost in each row at most \(100\sqrt B\) times the Euclidean norm of its restriction to the zeros. For a main row this restricted norm is at most
\[
                 q B^{3200}\sqrt{n B^{-14000}}\le B^{-3000}\sqrt q
\]
by §4.3 and \(Nq\le2\). In an auxiliary row use its full norm.

The main rows, the sampling inequality and the omitted terms estimated before (F17) give a bound \((2\cdot500\cdot60+20)\sqrt{q\log B}\), proving the first inequality in (F3). The auxiliary row norms after (F16), multiplied by \(150\sqrt B\) and allowing for real and imaginary parts and sampling, prove (F14). This gives both sets of constraints for one fixed \(\beta\).

We record a few consequences. First, the second bound of (F3) follows as well. For the low plateau project \(w^{(j)}\) directly, \(j\le3\), at cost at most \(100 B\) by the projection estimate in §4.3. For the upper plateau take \(w^{(j)}\) minus its projection to \([-g_J,g_J]\). For the rest use (F14) and summation by parts with \((\mathrm i g)^j\) on each side, at cost \(\le 100G^3\) in addition to the bound with \(m\le2G\). These fit \(B^{200}\sqrt q\).

Second, for \(0\le k\le\sqrt{1.3}\), \(r(k)\le M\le16\), consider
\[
                 I=[2k-2M,2k+2M].
\]
For the three types of multipliers needed below we have
\[
 \begin{split}
 \|P_I w\|_\infty &\le B^{60}\sqrt{rM},\\
 \|P_I \widetilde w\|_\infty+
          \sum_\ell \|P_I b_\ell w\|_\infty &\le B^{140}\sqrt{rM}.
 \end{split}                                                         \tag{F19}
\]
Use (F7) also for all pieces intersecting the plateaux, and (F14)–(F15) for the transition and shifted derivatives, with \(m\le \max(q,4M)\le4M\) since \(q\le2r\). The sum of \((1+\ell^2)^{-1}\) is \(<5\). For arbitrary transfers we also have
\[
   \|w\|_\infty+\|\widetilde w\|_\infty+
                  \sum_\ell\|b_\ell w\|_\infty\le B^{201}\sqrt q .     \tag{F20}
\]
Use (F3),(F14),(F15) on the entire support. In (F19) the bound for a term with \(b_\ell\) needs no condition on the location of the center relative to \(\mathcal A\), since that term vanishes off \(\mathcal A\).

## 6. Preserving the axial gaps [proved]

### 6.1 Resolvent with weights in momentum

Let \(p=-\mathrm i\partial_x\) with any unit quasi-periodic multiplier. Consider
\[
             H_w=\begin{pmatrix}p&\mathrm i w\\
                            -\mathrm i w&-p\end{pmatrix}.
\]
This is self-adjoint on the corresponding \(H^1\) domain by the bounded Hermitian perturbation of the diagonal Fourier operator. Its eigenvalues are the signed square roots of the eigenvalues of \((\partial_x-w)^*(\partial_x-w)\), with both partners at zero when present. Indeed if \(A,B_0\) are the two components at eigenvalue \(k\), let \(f=A+B_0,\ g=A-B_0\). The equations become \(f'=wf+\mathrm i k g,\ g'=-wg+\mathrm i k f\). Use the paired bases from §6.1 of the notes, or eliminate \(g\) for \(k\ne0\). This description applies also to \(\widetilde w\).

Fix \(0\le k\le\sqrt{1.3}\) with \(\operatorname{dist}(k^2,q\mathbb Z)\ge .153q\). By (4),
\[
                        \|(H_w-k)^{-1}\|\le 10^4/r.                 \tag{F21}
\]
In fact if a signed root is within \(10^{-4}r\), its square differs from \(k^2\) by at most \(10^{-4}r(2k+10^{-4}r)<.0003q\) and is below \(3/2\). Here and below inverses and norms in this section use the two-component \(L^2\) space.

Decompose by component and by distance from its resonant momentum, \(|p-k|\) on the first and \(|p+k|\) on the second. The dyadic labels \(m\) are \(r,2r,4r,\ldots\) ending at the first \(m\ge8\). Use distances \(\le r\) at the first, \((m/2,m]\) in between and \(>m/2\) at the last. Let \(D_0\) multiply by the label \(m\). There are fewer than \(10B\) blocks counting both components. We claim
\[
            \|D_0^{1/2}(H_w-k)^{-1}D_0^{1/2}\|\le B^{900}.           \tag{F22}
\]
For two opposite-component blocks with labels \(m\le M\) the norm of multiplication by \(w\) between them is at most \(B^{60}\sqrt{rM}\), or \(B^{65}\sqrt{rM}\) allowing the last block. Indeed, with output in the first and input in the second component, all transfers are in the interval in (F19) if neither is last, so only \(P_I w\) contributes. The reverse block is the adjoint. For the last block use (3) and \(q\le2r\).

Thus in \(Z=D_0^{-1/2}(H_w-k)D_0^{-1/2}\) the off-diagonal blocks are bounded by \(B^{65}\sqrt{r/m}\). Divide into low labels \(<B^{500}r\) and the rest. The high-to-high perturbation has norm \(\le10B\,B^{65-250}<1/4\), using the block count times the maximum. The free high diagonal has modulus \(\ge1/2\), so the high block has inverse of norm \(\le4\). The off-diagonal between low and high has norm \(\le B^{67}\). The inverse of the low Schur complement is the compression of \(Z^{-1}\), bounded by \(B^{500}r(10^4/r)\) by (F21). The full inverse therefore has norm at most \(4+(1+4B^{67})^2\,10^4 B^{500}\) by block elimination, proving (F22). All weights are bounded and boundedly invertible for fixed \(N\). The unbounded free diagonal on the last block causes no domain issue since only its bounded high inverse and bounded perturbations enter the elimination.


### 6.2 A unitary depending on the target momentum

For momenta \(p,p'\) in the first and second components, respectively, write
\[
                 x=p-k,\qquad y=p'+k,\qquad g=p-p'=2k+x-y .
\]
Here \(x,y\) are signed deviations in momentum, used only in this subsection. Conjugate \(H_w-k\) by a diagonal unitary \(U\), multiplying the first component by \(\beta(2k+x)\) and the second by \(\overline{\beta(2k-y)/\beta(2k)}\). In \(U(H_w-k)U^*\) the upper off-diagonal Fourier entries acquire the factor
\[
                   \gamma(x,y)=\frac{\beta(2k+x)\beta(2k-y)}{\beta(2k)}.
\]
It agrees with \(\beta(g)\) if either deviation is zero. The error away from these two lines must be controlled in operator norm.

For the two blocks with labels \(m\le M\), set
\[
 E=H_{\widetilde w}-k-U(H_w-k)U^* .
\]
We prove the following bound on the indicated block \(E_{12}\) of the upper off-diagonal term, using the smaller label on either side.
\[
               \|E_{12}\|\le B^{250}\sqrt{qM}\min(1,m/\Delta).       \tag{F23}
\]
To start, all the multiplication blocks in (F19) obey the needed unweighted bound \(B^{220}\sqrt{qM}\), including the sum for \(b_\ell\), in the following cases.

* If \(M\ge B^{-12}\), use (F20) directly with no frequency cutoff.
* For \(M<B^{-12}\), if \(k\ge B^{-11}\) then \(r\le B^{11}q\), so (F19) suffices. If \(k<B^{-11}\) then the arguments \(g,2k+x,2k-y,2k\) all have modulus \(<g_0\). Equation (F23) holds with zero error in this case.

If \(m\ge\Delta\), multiplying rows and columns of the unrotated block by phases has norm cost one. Use the triangle inequality with the rotated profile to get (F23). If the smaller label \(m<\Delta\) is on the first component, split
\[
 \beta(g)-\gamma(x,y)
       =\beta(g)-\beta(g-x)
        +\left(1-\frac{\beta(2k+x)}{\beta(2k)}\right)\beta(2k-y).
\]
The last product gives a row multiplier bounded by \(10^{15}m/\Delta\) from (F12) and a unitary column multiplier on the \(w\) block. The first difference is
\[
       \frac{x}{\Delta}\int_0^1\sum_\ell
                   b_\ell(g)e^{\pi\mathrm i\ell t x/(2\Delta)}\,dt.
\]
This follows by (F13), since \(|tx|\le\Delta\). Each exponential acts on the row alone, so we can use the **sum** of the block norm bounds for \(b_\ell w\), multiplied by \(m/\Delta\). Absolute convergence in these bounds justifies the integral and sum. If the smaller label is on the second component, use
\(\beta(g)-\beta(g+y)\) and \(\beta(2k+x)(1-\beta(2k-y)/\beta(2k))\). Now the same integral has \(x\) replaced by \(-y\), giving column multipliers. This proves (F23).

Dividing by \(\sqrt{mM}\), the right side of (F23) is bounded by \(B^{250}\sqrt{q/\Delta}\). There are fewer than \(10B\) blocks and the lower off-diagonal is the adjoint. Therefore
\[
                \|D_0^{-1/2} E D_0^{-1/2}\|
                     \le B^{300}\sqrt{q/\Delta}=B^{-2700}.           \tag{F24}
\]
The free diagonal is unchanged by \(U\) and \(U\) commutes with \(D_0\). Thus (F22),(F24) and the geometric series prove that \(H_{\widetilde w}-k\) is invertible. This holds at every \(k\) specified for (F21) with a **single** choice of signs and for all fibers. It proves (F4).

## 7. Applying the improved axial estimate [proved]

Take \(x=\log(1/\delta)\ge10^{12}\) and \(h=400+x\). For (F1) use
\[
 \begin{split}
 M&=\lceil10^{30}\delta^{-4}\log h\rceil,\qquad
 N=2M,\quad q=2/(N+1),\quad B=\log N,\\
 a&=B^{200}\sqrt q,\qquad
 t=q^{1/6}B^{500},\qquad
 \alpha=10^{-4}q^{1/3},\qquad y_*=10^{-2}q^{1/6}.
 \end{split}                                                         \tag{F25}
\]
As in (31) round \(L=10^{13} N\) upwards to a multiple of \(2\pi t\). Now \(10^{12}\le B\le5h\), \(\log B\le2\log h\). Use \(\widetilde w\) in place of \(w_0\) on all three axes. The following checks allow the proof in §§6.1 and 7–9 of the notes to apply verbatim after the indicated replacements.

1. The \(C^3\) bound by \(a\) and the triple-sum bound (5) follow from (F3)–(F4). This gives (33). All inequalities in (32) hold. Indeed \(q\le10^{-30}\delta^4/\log h\), so \(\alpha y_*=10^{-6}\sqrt q\le10^{-21}\delta^2\) and \(\alpha\le10^{-50}\delta\) since \(\delta\le e^{-10^{12}}\). For the other bounds apart from \(B\le5h\), using \(A_Y=8\cdot10^{10}B^{-100}\), all ratios of left to right sides are bounded by \(10^{30}q^{1/6} B^{1500}\) by direct substitution, for example \(\alpha^2 t^3/q=10^{-8} q^{1/6} B^{1500}\). Use \(q\le2e^{-B}\) and \(10^6\log B\le B/100\).
2. The last estimate in (40) is replaced by \(|(K_m)_{im}|\le2a^2\) from (39). Thus (41) still gives \(\|Y_\nu\|_\infty\le y_*\), since \(4a^2/(\alpha^2 t)=4\cdot10^8 B^{-100}q^{1/6}\).
3. For (47) the linear electric coefficient satisfies
\[
         \|V\|_\infty\le 3\cdot10^5\sqrt{q\log B}\le400\sqrt{qB}.
\]
Use \(\sqrt q\le10^{-15}\delta^2/\sqrt{\log h}\). Thus
\(\|V\|_\infty+100a^2+\alpha^2+6\cdot27\alpha y_*<(\delta/1024)^2\)
since \(100a^2\le\alpha^2\), \(\alpha\le10^{-50}\delta\) and \(\alpha y_*=10^{-6}\sqrt q\). The other bounds in (47) use only \(a,\alpha,y_*\) and (32).

No sharper derivative estimates are used in (48)–(49). The conclusion (51) and even the weaker relative width \(q/10^5\) now give (F1) since \(q\ge\delta^4/(2\cdot10^{30}\log h)\) and \(L\le10^{44}\delta^{-4}\log h\).

For (F2) set \(M=\lceil10^{14}\delta^{-2}\log h\rceil\), \(N=2M\), \(L=10^{13}N\), with the same definitions of \(q,B\). Again \(10^{12}\le B\le5h\). Then
\[
       \|\widetilde w'+\widetilde w^2\|_\infty
             \le 2\cdot10^5\sqrt{q\log B}<\delta/3
\]
by (F3). Apply the proof of (34) using (F4) and the resulting (5), with \(1/2-2(.153)>.19\) in dimension two. Its relative width is at least \(q/100\), sufficient for (F2). \(\square\)

### 7.1 Stronger constants for scalar layers [proved]

In the same range \(0<\delta\le\exp(-10^{12})\), we have
\[
     W_{\rm M}(\delta)\ge10^{-23}\frac{\delta^4}{\log h},
        \qquad L\sqrt{\lambda_{\rm mid}}/(2\pi)
                   \le10^{33}\delta^{-4}\log h .                     \tag{F26}
\]
To check this, in (F25) replace \(10^{30}\) in \(M\) by \(10^{19}\), and \(y_*\) by \(10^{-12}q^{1/6}\). In (47) and §9.2 of the notes use \(d=\delta/64\). Now \(\alpha y_*=10^{-16}\sqrt q<10^{-21}\delta^2,\ A_Y=8\cdot10^{16}B^{-100}\) and the checks of (32),(41) in steps 1 and 2 above still hold. In step 3 use
\[
     \|V\|_\infty\le3\cdot10^5\sqrt2\,10^{-9.5}\delta^2
                       < .56(\delta/64)^2.
\]
The other contributions to the deviation from \(mI\) are bounded by \((2\cdot10^{-100}+6\cdot27\cdot10^{-21})\delta^2\), so (47) holds. In the layer formula (50) the same product lies between \(1-30d\) and \(1+30d\) before multiplying by \(1+\delta/2\), by expanding \((1-d)(1-5d)^3\) and \((1+d+10d^2)(1+5d)^3\). After multiplication this is contained in \([1,1+\delta]\) since \(\delta\le .1\). This proves the exclusion (51) with \(b_*=q/1000\). The resulting relative width and the bound \(L\le 8\cdot10^{13}\cdot10^{19}\delta^{-4}\log h\) give (F26).

## 8. Checks and limits

**Numerical.** The scripts are run with the others in `scripts/run_tests.sh`. Output is in `output/`.

* `test_local.py` tests the signs and coefficients of (F6), the projection to the polynomial basis, the complex log normalization, the estimates on \(\tau\), and the equations and bisection bound in (F10)–(F11). The direct power integrals over an interval of length 10 agreed with their endpoint expressions within \(3\cdot10^{-9}\) for examples with two, four and six gaps.
* `test_phase.py` tests the transition profiles, (F13), (F17), entropy, distance to a common cell of rounded rows and the weighted Dirac comparison on a finite Fourier space. The product of weighted inverse norm and weighted error norm was below .31 at two test momenta in a model gap. At two other momenta close to spectrum this sufficient condition failed. In the proof the inverse bound requires (4) at a prescribed distance from the allowed grid.
* `test_flat_scales.py` checks the numerical scale inequalities in logarithmic coordinates. Tests of short Fourier interval estimates and phase multipliers use small cases, with no attempt to instantiate the enormous \(N\) in (F1).

**Failed approaches and open points.** In this approach a uniform sup bound on the change in the profile itself would give an error on the scale \(\sqrt q\) up to logarithms, missing the axial exclusion scale \(q\) at fixed positive momentum. Even an entrywise estimate on the phase error would still need a bound on the operator norm as the period increases. The two separate row and column multipliers and the shifted derivatives in §6.2 allow an estimate that does not count the number of Fourier modes in a block. I have no proof that the iterated logarithm is necessary. The argument still uses a number of signs smaller than the number of spatial constraints by a power of \(B\). The polarization cost is the same as in the notes.


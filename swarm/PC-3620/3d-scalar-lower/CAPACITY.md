# A sharper obstruction for additive media

**Summary [proved].** Suppose \(V=v_1(x_1)+v_2(x_2)+v_3(x_3)\) as in SEPARABLE.md. For every relative gap width \(b\),
\[
               \boxed{\ b\le .122\,\delta^2 \quad(0<\delta\le10^{-60}).\ }     \tag{C3}
\]
The very small explicit range permits loose localization constants. The main steps are a weighted trace bound for each potential from its range, and a lower bound on the same trace for two spectral sets separated after reflection. For the latter I use the idea of Haliste's proof for capacity of a union of arcs. The argument works with arbitrary bounded measurable periodic summands.

## 1. Weighted one-dimensional budget [proved]

Use \(0\le q\le w\le2\delta\) and the one-dimensional notation of SEPARABLE.md §1. Put
\[
 d\mu(p)=\frac8\pi p^2\gamma(p)\,dp,\qquad
 A(x)=\frac{\pi^2}{8}\int_0^4 (1-t/4)\cos(\pi t/4)\cos(t\sqrt x)\,dt
                  \quad (x\ge0),\qquad \tau=10^{-6}.
\]
By (S6), \(\mu(\mathbb R)\le w^2\). We claim
\[
                 \int_{p^2\ge\tau} A(p^2)\,d\mu(p)\le .25001 w^2 .         \tag{C4}
\]
The weight is nonnegative. In fact
\[
 A(p^2)=\frac14\int_0^\pi\int_0^\pi
      \cos(u-v)\cos(4p(u-v)/\pi)\,du\,dv
\]
is an average of two squared moduli divided by 4, by product to sum. Thus \(A(0)=1\), and \(|A'|\le\frac{\pi^2}8\int_0^4(1-t/4)t^2/2\,dt<4\).

### 1.1 A finite-time form of the trace identity [proved]

Define \(M(t)=\int \cos(tp)\,d\mu(p)\), \(C(t)=\overline{q(x)q(x-t/2)}\), using the period average. For \(0\le t\le4\),
\[
            \left|\int_0^t (M(s)-C(s))\,ds\right|\le128 w^3.              \tag{C5}
\]
To see this, for real \(R\) large the calculation between (S5) and (S6) gives
\[
  R\int_0^\infty e^{-Rt}M(t)\,dt
     =\int\frac{R^2}{R^2+p^2}\,d\mu(p)=4R^2\overline{f_R^2}.               \tag{C6}
\]
The integral equation for \(f_R\) in SEPARABLE.md shows that it is the Laplace transform in \(t\ge0\) of \(B(x,t)\) defined by
\[
 B_1(x,t)=\tfrac12 q(x-t/2),\qquad
 B(x,t)=B_1(x,t)-\tfrac12\int_0^t (B*B)(x-u/2,t-u)\,du ,
\]
where the convolution is in nonnegative time at fixed spatial point. Here are convergence details. Expand \(B=\sum_{j\ge1} B_j\) by degrees in \(q\), taking pairs of positive degrees adding to \(j\) in the integral. Then
\[
 |B_j(x,t)|\le c_{j-1}\frac{w^j}{2^{2j-1}}\frac{t^{2j-2}}{(2j-2)!}
       \le\frac w2\frac{(w t^2)^{j-1}}{(2j-2)!},
\]
where \(c_0=1\), \(c_m=\sum_{i=0}^{m-1}c_i c_{m-1-i}\). Indeed the factorials are preserved by convolution of the divided powers and one further integration. The recurrence gives \(c_m=\binom{2m}m/(m+1)\le4^m\) by expanding \((1-\sqrt{1-4z})/(2z)\). Thus \(|B|\le(w/2)\cosh(\sqrt w\,t)\). Taking the Laplace transform gives the equation for \(f_R\) by \(u=2s\). The transform has norm at most \(w/R\) for large \(R\), where uniqueness follows from the same contraction in the enlarged ball (difference factor at most \(w/R^2\)).

By (C6), \(\int_0^t M=4\overline{(B*B)(x,t)}\) almost everywhere, by uniqueness of the Laplace transform. For that uniqueness, given an exponentially bounded difference with transform zero at all large positive parameters, multiply by a fixed sufficiently decaying exponential and push the resulting finite signed measure to \([0,1]\) by \(t\mapsto e^{-t}\). All polynomial moments vanish, hence so does the measure. Polynomial approximation here follows for instance by averaging a continuous function on the fractions \(j/m\) with binomial probabilities at parameter \(x\), using uniform continuity and variance at most \(1/(4m)\). Also
\[
            4\overline{(B_1*B_1)(x,t)}=\int_0^t C(s)\,ds
\]
by translating under the period average and using evenness of the correlation. The higher terms are bounded by
\(w^2t(\cosh^2(\sqrt w\,t)-1)\le 2 w^3 t^3\) on the required interval by the series, since \(\sqrt w\,t<.1\). This proves (C5), including everywhere by continuity of the primitives.

### 1.2 Testing by the half-circle [proved]

Integrate (C5) by parts against \((\pi^2/8)(1-t/4)\cos(\pi t/4)\) whose derivative has integral of its absolute value below 4. This gives
\[
 \int A(p^2)\,d\mu(p)
 \le\overline{\left|\frac12\int_0^\pi e^{iu} q(x-2u/\pi)\,du\right|^2}
                       +512w^3
 \le w\bar q+512w^3.                                                       \tag{C7}
\]
The identity for the correlation term follows by the double integral for \(A\). If \(q\) is replaced inside the modulus by \(q-w/2\), that modulus is at most \(w/2\) pointwise. Indeed take the real projection in any direction, using \(\int_0^\pi|\cos(u-\phi)|\,du=2\). The contribution of the subtracted constant to the integral is \(i w/2\), and the average of the centered integral is \(i(\bar q-w/2)\). Expanding the square gives the last bound.

Subtract the low frequencies. Set \(R=\delta^{1/4}\), so \(R^2>w\), and (C6) holds at this \(R\) by the original proof in SEPARABLE.md (the contraction there needs only \(R^2>w\)). By (S4), \(2R\bar f_R=\bar q-\overline{f_R^2}\), with \(\overline{f_R^2}\le w^2/(4R^2)\). Hence
\[
 \begin{split}
 \int_{p^2<\tau}A(p^2)\,d\mu(p)
  &\ge(1-4\tau)\left[\left(\bar q-\frac{w^2}{4R^2}\right)_+^2
                               -\frac{R^2}{\tau}w^2\right]\\
  &\ge (\bar q)^2-5\tau w^2 .
 \end{split}
\]
For the first line bound the high part in (C6) using the total mass, and apply Cauchy to \(f_R\). For the second use \(w/(2R^2)+R^2/\tau<\tau\). Now \(w\bar q-(\bar q)^2\le w^2/4\), so (C7) proves (C4).

## 2. The cost of many gaps [proved]

For an energy interval \(J=[x_0,x_1]\) put \(\mu[J]=\int_{p^2\in J}d\mu(p)\) (both signs). Suppose \(x_0\ge\tau\), \(x_1\le2\), \(x_1-x_0=T=10^{-12}\). If \(H(x,y)\), \(y\ge0\), is a continuous nonnegative test function of finite Dirichlet integral, supported over \(J\) and bounded in height of support, whose trace vanishes on the spectrum, then for the piecewise smooth tests below
\[
 \mu[J]\ \ge\ \frac4\pi(x_0/x_1)^{3/2}
 \frac{\left(\int_J H(x,0)\,dx\right)^2}
      {\int_{\mathbb R\times\mathbb R_+}|\nabla H|^2}.                     \tag{C8}
\]

To prove it, in the upper momentum half-plane put
\(U(p,y)=\gamma(p+iy)-y={\cal P}_y\gamma(p)\ge0\) by (S5). Its inward derivative is \(-1\) on the open positive momentum gaps, since there the larger multiplier is real and simple and the real part of its local analytic logarithm has zero vertical derivative. Set
\(h(p,y)=H(p^2,2\sqrt{x_0}\,y)\) on \(p>0\), zero otherwise. For \(e>0\) use
\[
           |\nabla h|^2\ge\nabla U\cdot\nabla\big(h^2/(U+e)\big)
\]
by completing a square. Integrate above the line at height \(a>0\) by parts and let \(a\downarrow0\). The only boundary term in the limit is \(\int h(p,0)^2/(\gamma(p)+e)\,dp\), because the trace vanishes on the spectrum. For justification, the transfer trace is analytic and its square minus 4 is not identically zero by (S4) at large imaginary momentum. Thus on a compact interval only finitely many roots occur. The quadratic formula for the multipliers shows that the derivative near each real root is bounded by a constant times one plus the inverse square root of distance to that root. The same holds for the derivative of the log modulus, since the multipliers stay away from zero locally. This gives an integrable majorant on the lines. The spectral characterization by the real multipliers is justified in SEPARABLE.md §3. The tests below are piecewise smooth above each such line, with matching values on the seams, so their integration by parts has no interior boundary terms. Taking \(e\downarrow0\) and applying Cauchy with weight \(\gamma\) gives
\[
      (\int h(p,0)\,dp)^2\le\int_{\sqrt{x_0}}^{\sqrt{x_1}}\gamma(p)\,dp
                                       \ \int |\nabla h|^2.
\]
The trace integral is at least \(\int H(x,0)dx/(2\sqrt{x_1})\), and \(\int|\nabla h|^2\le\sqrt{x_1/x_0}\int|\nabla H|^2\) by the substitution. Multiplying by the lower bound \(16x_0/\pi\) for the weight of \(\gamma\), including both signs, proves (C8).

### 2.1 Reordering columns of a periodic comparison function [proved]

Take a circle of circumference \(B\), partitioned into \(N\) closed allowed arcs alternating with \(N\) gaps, all of positive lengths. Let the allowed fraction be \(\lambda\in(0,1)\), and write
\[
 a=B/N,\qquad D(\lambda)=-\log\sin(\pi\lambda/2),\qquad G=D(\lambda)/\pi .
\]
There is a periodic function \(H_0(x,y)\) over this circle, nonnegative with trace zero on the allowed arcs, such that
\[
 \int_0^B H_0(x,0)\,dx=\int_0^B\int_0^\infty |\nabla H_0|^2\,dy\,dx
     =BaG,\qquad 0\le H_0\le a(G+(\log2)/\pi).                            \tag{C9}
\]

First take equal allowed arcs and equal gaps. Use \(a\) times the harmonic function \({\cal P}_y F\) of ASYMPTOTIC.md §1.2 in coordinates divided by \(a\), with \(R_0=1-\lambda\) and origin translated to center a gap. The formula there and its proof work for any \(0<R_0<1\) (the special numerical Hölder bound is not needed here). Its mean before scaling is \(G\), maximum at most \(\operatorname{arcosh}(1/\sin(\pi\lambda/2))/\pi\le G+(\log2)/\pi\). At the boundary its inward derivative is \(-1\) on the open gaps, and its trace vanishes between gaps. Thus integration by parts on the period strip gives the energy in (C9). The explicit formula tends to a constant with exponentially decaying derivatives at infinity by expansion of the square root. At the bottom the singularities are at worst inverse square root for derivatives, so one may first integrate between two positive heights, then pass to the limits as for (C8).

For unequal lengths use the column rearrangement in K. Haliste, [On an extremal configuration for capacity](https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/7504-11512_2006_Article_BF02386362.pdf), proof of Theorem 1, pp. 98–99. Here is the full argument in the form needed. Over each of the equal allowed arcs the vertical columns of values are symmetric about its middle. The same holds separately for each equal gap. All columns at allowed/gap junctions agree. Rearrange each type separately to the prescribed intervals by cutting in vertical lines and translating or reflecting whole strips. This preserves the two integrals and the bound.

Specifically, start with \(N\) identical symmetric strips, and \(N\) target strips of the same total length. Cut off from both ends of each source strip half the smallest remaining target length, and place these end strips at the two ends of each target. At least one target is now full and its columns meet by symmetry. The new source middles are identical, symmetric and have matching end columns. If more of these remain than unfinished targets, insert whole such middles, one at a time, adjoining the filled portion of the longest unfinished target. This fits since the average remaining target length then exceeds the length of one middle. When there are as many middles left as targets, repeat. In case all are finished the procedure stops at once. At every step all column interfaces match by symmetry. There are finitely many cuts since the number of unfinished targets decreases each round. This proves (C9) without an external capacity formula.

### 2.2 Localization [proved]

Suppose the circle is made from \(J\) followed by a padding interval of length \(H_*\le4\delta\). Assume its allowed arcs cover the spectrum in \(J\), and
\[
         a\le20\delta,\qquad 10^{-7}\delta\le\lambda\le .95 .
\]
Then
\[
                \frac{\mu[J]}T\ge .999\,\frac4{\pi^2} a D(\lambda).        \tag{C10}
\]
In fact \(.0009<G<1+\log(1/\delta)\) by the formula, using \(\sin(\pi\lambda/2)\ge\lambda\). Thus \(\max H_0\le300aG\). Take a piecewise linear cutoff \(\chi\) equal to 1 on \(J\) except within \(\eta T\) of its endpoints, falling linearly to zero there and extended by zero off \(J\), where \(\eta=10^{-8}\). Multiply \(H_0\) by \(\chi(x)(1-y/T)_+\) to give \(H\) in (C8). Its trace integral is at least
\[
         BaG-(2\eta T+4\delta)300aG\ge(1-10^{-5})BaG .
\]
For the energy, by the square inequality with parameter \(10^{-5}\),
\[
 \int |\nabla H|^2\le(1+10^{-5}) BaG+
         (1+10^5)\frac{2(300aG)^2}{\eta^2}
               \le (1+2\cdot10^{-5})BaG.
\]
The last bound uses \(aG\le20\delta(1+\log(1/\delta))\) and \(B\ge T\). Also \((x_0/x_1)^{3/2}>.99999\). These estimates in (C8) prove (C10). We can use the same result after reflecting the energy variable over the interval, by reflecting the test function horizontally.

## 3. Separating the two sets [proved]

Take the normalization, shifts and ordering in SEPARABLE.md §2. Write
\[
             H_*=(1-\delta)b,\qquad F=E-\inf\sigma(H_3),\qquad
             |F-1|\le3\delta .
\]
Suppose for contradiction \(b>.122\delta^2\). Thus \(.1\delta^2<H_*\le4\delta\) by the free test (U2) of CROSSINGS.md. On each interval \(J\) of length \(T\) in \([2\tau,1-2\tau]\), the spectral sets
\[
     \mathcal S_1=J\cap\sigma(H_1),\qquad
     \mathcal S_2=J\cap(F-\sigma(H_2))
\]
have distance at least \(H_*/2\) by (S8) and products of approximate eigenvectors. Each is \(4\delta\)-dense in \(J\). Indeed the distance from any nonnegative energy to the corresponding unreflected one-dimensional spectrum is at most \(w_i\le2\delta\) by testing against free approximate eigenvectors. First move any point of \(J\) into its inner subinterval at distance \(2\delta\) from the ends to keep the spectral point inside \(J\).

Append the padding of length \(H_*\), making a circle. The two sets still have distance at least \(H_*/2\) on the circle, because a path through the padding costs at least \(H_*\). Enlarge each set by its closed \(\alpha H_*\)-neighborhood, \(\alpha=10^{-5}\). While traversing the circle, merge successive arcs of the same set, filling the space between them until each arc of the first set is followed by one of the second and conversely. There are finitely many arcs already after taking neighborhoods. Now expand adjacent ends until each intervening space has length exactly \((1-4\alpha)H_*/2\). The preceding distance bound permits this. There are \(N\ge1\) arcs of each type and each has length at least \(2\alpha H_*\). With \(B=T+H_*\), \(a=B/N\), and respective allowed fractions \(\lambda_i\) in the **two separate** applications of §2,
\[
           \lambda_1+\lambda_2=1-z,\qquad z=(1-4\alpha)H_*/a.              \tag{C11}
\]
For clarity, each application takes the given type alone as its allowed arcs and all space in between as gaps. The complement of either enlarged type has component lengths at most \(8\delta+H_*\) by density. Since each arc of either type lies in a complementary component for the other, one also has \(a\le20\delta\): in fact each point is within \(4\delta\) of each original set along \(J\), so a whole two-arc cycle can have length at most \(16\delta\) if there is no padding in it. More directly, for either type the **total** length of its complementary intervals is at most \(8\delta N+H_*\) by deleting the padding from these intervals. Summing this bound over the types covers the circumference, giving \(a\le16\delta+2H_*/N\). Here \(N\ge2\) because \(T>16\delta+2H_*\), so \(a\le20\delta\) as required. Finally \(\lambda_i\ge 2\alpha H_*/a\ge10^{-7}\delta\).

Define
\[
        X_1=\sqrt{\mu_1[J]/T},\qquad X_2=\sqrt{\mu_2[F-J]/T}.
\]
We have the local lower bound
\[
        X_1+X_2\ge K\sqrt{H_*},\qquad
        K^2=\frac{16}{\pi^2}\cdot .999\cdot .999\cdot 1.9208 .              \tag{C12}
\]
To see it, the function \(\sqrt{D(\lambda)}\) is convex. The second derivative has the sign of
\(-2\log s-(1-s^2)\ge0\) with \(s=\sin(\pi\lambda/2)\). Moreover
\[
   D((1-z)/2)\ge1.9208 z\qquad(0<z<1) .
\]
Indeed the tangent at \(z=.5058\) of this convex function has positive intercept and slope above 1.9208. The numerical inequalities for the tangent are justified in §4. If both \(\lambda_i\le.95\), apply (C10) to both, then use convexity, (C11) and \(1-4\alpha>.999\). If either \(\lambda_i>.95\), then the other is below .05 and \(z<.05\). Its \(D\) exceeds 2, so the one remaining bound (C10) suffices as \(4\cdot1.9208 z<2\). This proves (C12).

## 4. Integrating and checking constants [proved]

We use
\[
 A(x)>.98\quad(0\le x\le1),\qquad
 \int_0^1\frac{2A(x)A(1-x)}{A(x)+A(1-x)}\,dx>1.1791.                     \tag{C13}
\]
Here is reproducible arithmetic. With \(p=314159265/10^8\), replace \(\pi\) by \(p\) in the integral defining \(A\), and use both cosine series through degree 26. The resulting polynomial \(P(x)=\sum_{j=0}^{13} a_j x^j\) has
\[
 a_j=\frac{p^2}2\frac{(-16)^j}{(2j)!}
       \sum_{i=0}^{13}\frac{(-p^2)^i}{(2i)!(2i+2j+1)(2i+2j+2)}.
\]
Since \(p<\pi<p+10^{-8}\), by the arctangent expansion as in ASYMPTOTIC.md §3, and \(4^{27}/27!<2\cdot10^{-12}\), the uniform error is below \(10^{-7}\). For the change in \(\pi\), the coefficient changes by less than \(10^{-8}\), the cosine by at most \(10^{-8}\), and the integral of \(1-t/4\) is 2. The following rational bounds are small finite sums (code in the function `exact` of scripts/capacity.py):
\[
 \begin{split}
    .99&<\sum_{j=0}^k a_j\binom{k}j/\binom{13}j<1.3 \quad(0\le k\le13),\\
    \sum_{j=0}^{13} a_j/(j+1)&>1.18119,\\
    b_j&=a_j-(-1)^j\sum_{i=j}^{13}\binom i j a_i,\qquad
    \sum_{i,j=0}^{13} b_i b_j/(i+j+1)<.00787.
 \end{split}
\]
The first line bounds \(P\) by averaging over \(k\) with binomial probabilities of parameters \(13,x\). The last line integrates \((P(x)-P(1-x))^2\). Thus \(\int A>1.18118\) and \(\int(A(x)-A(1-x))^2<.0079\). Use \(2uv/(u+v)=(u+v)/2-(u-v)^2/(2(u+v))\) to obtain (C13), since \(1.18118-.0079/(4\cdot.98)>1.1791\).

For the tangent used above, with \(t=\pi(1-.5058)/4\), one has
\[
 -\log\sin t>.97161603,\qquad
                1.92082100<(\pi/4)\cot t<1.92082102 .
\]
Use the same two rational bounds on \(\pi\), the alternating sine and cosine sums through indices 5 and 6 counting from 0, and the positive series for \(-\log x\) in ASYMPTOTIC.md §3 through index 20 for a lower bound, as in the same function `exact`. These bounds imply the asserted slope and intercept by multiplication.

Partition \(I=[2\tau,1-2\tau]\) into intervals \(J\) of length \(T\), an integer number, and make \(X_1,X_2\) step functions on these intervals. The partition is invariant under \(x\mapsto1-x\) up to endpoints. By the derivative bound on \(A\), (C4) and \(\mu_i(\mathbb R)\le w_i^2\),
\[
       \int_I A(x)X_1(x)^2 dx\le.25002 w_1^2,\qquad
       \int_I A(x)X_2(1-x)^2 dx\le.25002 w_2^2 .
\]
In the reflected estimate the energy difference is at most \(T+|F-1|\le T+3\delta\). All the intervals lie above \(\tau\) after reflection as well.

Set \(Z(x)=X_1(x)+X_2(1-x)\). By the triangle inequality and \(w_1+w_2\le4\delta/3\) since the two smallest were taken,
\[
              \int_I A Z^2\le .25002(4\delta/3)^2 .
\]
On the other hand \(Z(x)+Z(1-x)\ge2K\sqrt{H_*}\) almost everywhere by (C12) applied twice. Pair \(x\) with \(1-x\) and use \(u a^2+v b^2\ge uv(a+b)^2/(u+v)\). By (C13), losing at most \(4\tau\cdot 1.31\) at the ends,
\[
          \int_I A Z^2\ge K^2 H_*\int_I\frac{2A(x)A(1-x)}{A(x)+A(1-x)}\,dx
                  \ge 1.179 K^2 (1-\delta)b .
\]
This forces \(b\le .25002(4/3)^2\delta^2/(1.179 K^2(1-\delta))<.122\delta^2\), the required contradiction.

## 5. Audit

**Numerical.** The script scripts/capacity.py and its output check the finite sums in (C13), the tangent bounds, the primitive and weighted moment on three layered potentials, the ground-state test on individual gaps, the periodic Dirichlet integral and column rearrangement on unequal strips, and the local and global inequalities. Quadrature of the Dirichlet integral is sensitive to the two square-root corners. An initial lower cutoff of .00015 in the vertical coordinate omitted about .016 of energy for \(\lambda=.025\). The displayed test uses .000001 and a cosine substitution on each horizontal piece. The proof uses the exact limiting integral. The ground-state ratio test keeps gaps wider than .0001 in momentum to reduce relative error from loss of digits in the transfer discriminant.

**Sources [proved as used].** The spectral preliminaries are as in SEPARABLE.md and NOTES.md. I opened K. Haliste's paper cited at (C9), Theorem 1 and its proof on pp. 97–100, before using the rearrangement. Its theorem concerns capacity on the unit circle. The proof above gives the needed rearrangement for Dirichlet tests directly. No theorem identifying capacity with a spectral quantity is assumed.

**Limitation [heuristic].** The reflection argument fixes the third energy at its minimum. It allows the first two sets to approach a configuration optimal for their pair alone. More information from the other choices of the third energy might strengthen the obstruction.

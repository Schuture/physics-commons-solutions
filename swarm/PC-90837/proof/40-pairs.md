# XL. A nearly inverse-square bound on the ground pair amplitudes

**Proved.** For all spins of either parity and all even rings as in XXXVIII, with \(\delta=2|\sin(q/2)|\),
\[
 \begin{split}
   1-p(q)&\le 1800\,\delta\big(1+\log_+(1/\delta)\big)^2 ,\\
   P(d)&\le \frac{80000(1+\log d)^2}{b\,d^2}\qquad
                  (1\le d\le n/2,\ d\text{ odd}).
 \end{split}                                                    \tag{XL.1}
\]
At zero take the right side of the first inequality by continuity. Consequently the expected number of pairs leaving any interval of \(l\le n/2\) sites is \(O(b(1+\log l)^3)\), with an absolute constant. In particular the inverse-square power in the boundary prediction of [SAO, (48)–(49)] is attained in this upper bound up to powers of logarithms. The argument does not show the predicted asymptotic or a lower bound.

Use the discrete split of XXXVIII.2 with \(0<\delta\le1/8\), and set
\[
         J=\left\lfloor\log_2\frac1{8\delta}\right\rfloor ,
                           \qquad u=2^J/b .
\]
Take the subdivision size \(h\) a multiple of \(2^J\). Use a separate Hölder factor for the increments with left time \(ju/h\) belonging to each of the following half-open intervals. In the display \(i\) indexes the intervals after the initial one.
\[
 \begin{array}{cc}
   \text{interval}& \text{Hölder exponent}\\
   [0,1/b) & 1/(2\delta)\\
   [2^i/b,2^{i+1}/b),\quad 0\le i<J & (1+i)/(2^{i+1}\delta)
 \end{array}
\]
Each such exponent \(r\) satisfies \(1\le r,\ r\delta\le1\) and their reciprocal sum is at most \(2\delta\,2^J\le1/4\), by dropping the \(1+i\) in the denominators. Use the remaining reciprocal share for the average over all times, so its exponent \(s\) is at most 2. Its contribution to the log bound in the limit is at most \(n/(4u)\le4bn\delta\) by XXXVIII.2.

For the factor on \([x/b,(x+m)/b)\), where \((x,m)=(0,1)\) or \((2^i,2^i)\), all matrices earlier than the interval act on \(a\) unmodified. Those later than the interval fix \(y\). Therefore the log cost **after division by \(r\)** is at most
\[
      \frac{1}{r}\left(\frac{B(2x/b)}2
              +.3\,S(S+1)\,n\,\frac{m}b r^2\delta^2\right).
                                                               \tag{XL.2}
\]
Indeed the numerator at the left end of the interval uses \(D_{x/b}a\) with norm \(\langle a,y\rangle e^{B(2x/b)/2}\) before the optional restriction to weight zero. The matrices within the interval have the same tilted generator bound (XXXVIII.4), since each increment coefficient is between zero and one. For the first interval use \(B(0)\le bn\log 2\) as in XXXVIII. Thus (XL.2) there is at most \(bn\delta\).

For \(x=2^i\), the new estimate (XXXIX.1) gives
\[
          B(2x/b)/2
               \le\frac{1.5nb}{2^i}(1+\log(1+2^{i+1}))^2
               \le\frac{14nb}{2^i}(1+i)^2 .
\]
Using \(S(S+1)\le3b^2/4\), (XL.2) is at most \(29bn\delta(1+i)\). Summing, including the average and the first interval, now gives
\[
       \log\frac{\langle a,e^Y y\rangle}{\langle a,y\rangle}
                  \le 32 bn\delta(1+J)^2 .
\]
Take the limit \(h\to\infty\) only in the average factor, using the uniform bounds for all the others. The lower bound in XXXVIII.3 proves the first claim of (XL.1), since \(24\cdot32/(\log 2)^2<1800\). When \(\delta>1/8\) the bound is immediate from \(1-p(q)\le2\).

For \(d\ge3\) use the same wave number and set of odd displacements as in XXXVIII.3. Then \(1/d\le\delta\le\pi/d\), so division by \(bd(1-\cos(\pi/4))/4\) proves the second claim since \(4\cdot1800\pi/(1-\cos(\pi/4))<80000\). At \(d=1\) use \(bP(1)\le1\). The interval estimate follows as in XXXVIII.3 by summing \(2\min(l,d)b^2P(d)\), using the integral of \((1+\log x)^2/x\) up to \(l\) and the integral of \(l(1+\log x)^2/x^2\) thereafter.

**Numerical.** `diagnostics/slab_checks.py` verifies the scalar margins and the Hölder and interval estimates by finite matrices. To test the small-gradient regime with several intervals already on tiny rings it scales the amplitude of the cosine down, setting \(\delta\) to the corresponding amplitude times the original wave-number factor. This reduces the field cost and leaves the increment bounds valid. The tests are separate from the proof.


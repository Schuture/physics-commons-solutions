# Additional chords and the integer certificate

**Proved, computer assisted.** This is the one-variable inequality (13) of [angles.md](angles.md). The proof covers every energy on the real line and permits independent perturbations in all the chord relations. This appendix rederives the comparison in the supplied `wg3-lower2d/chord_certificate.md` and extends its integer verification to the two new positive comparisons. All mathematical steps below are **proved** except the separate numerical diagnostics at the end.

## 1. Inequality

Use the signs, index set \(\mathcal I\), and functions \(m(y)\) of [angles.md](angles.md). Write
\[
 c_{il}=s(.518+2(x-i)(x-l)),\quad w_{il}=.191/|i-l|,\qquad
 t_{il}=c_{il}-y+e_{il},\quad |e_{il}|\le10^{-5}.
\]
For each closed box in \(x\) we prove that there is one function \(f\ge0\), positive on \(\{m>0\}\), satisfying
\[
        m(y)\left[\sum_{\mathcal I} w_{il} f(t_{il})+
                          b(y) f(y)\right]\le .9999 f(y).        \tag{C1}
\]
Here \(b(y)=.0002(1+|y|)\) suffices throughout. In the regular boxes the code certifies the stronger \(b(y)=a_s+.00205|y|\), with \(a_+=.01705,\ a_-=.00305\). We will use the inequalities at the larger cost where convenient. For the origin use the first regular minus box and the two special plus checks on \([0,10^{-5}]\).

The two cutoffs are \(64\le P\le2048\) and \(200P\le D\le 2^{24}\), with \(D\ge 2^{20}\) for \(+\) and \(D\ge 2^{17}\) for \(-\). The letters \(P,D\) here are local to this proof. Set \(C_+=1.20,\ C_-=.48\). We require
\[
 \begin{array}{ll}
 f(t)=0\ (t<-6),\qquad 0\le f(t)\le1,\qquad f(t)\le3/t\ (t>6),\\
 f(t)\le C_s/t\ (t\ge P),\qquad f(t)=C_s/t\ (t\ge D).
 \end{array}                                                     \tag{C2}
\]
Function bins include their left endpoint and exclude the right endpoint. Direct substitution gives \(m=0\) on \(y<-6\). For \(y\ge P\) the function \(m(y)\) is decreasing and \(\le1.1/y\), so \(m(y)b(y)<.0026\). In (11) of angles.md with zero shift, bound the rational function by \((y+6)/(y^2-.22 y)\). With a shift, use \((y+4)/(y^2-.53y)\) and the special cutoffs \(P=2048\). The trial-space case has \(m(y)=1/(y-1.05)\) here. For \(y\ge D\) we may use \(1.001/y\) in all cases.

## 2. Reciprocal sum beyond a cutoff

For \(2^{16}\le Z\le2^{26}\), uniformly in \(0\le x\le.50001\),
\[
      \sum_{c_{il}>Z}\frac{w_{il}}{c_{il}}
                   \le\frac{\beta_s}{\sqrt Z},\qquad
                         \beta_+=2,\quad\beta_-=\tfrac14.         \tag{C3}
\]
For a positive center order the two absolute distances from \(x\) as \(p\le q\). When \(s=+\) the indices have the same sign, \(c=2pq+.518\) and \(\ell=|i-l|=q-p\). When \(s=-\) they have opposite signs, \(c=2pq-.518\) and \(\ell=p+q\). Indeed \(2pq\ge2(1-.50001)(2-.50001)>.518\) by opposite parity of the indices. There are two branches for \(p\) of the form \(j\pm x,\ j\ge1\) an integer. For each \(p\), the possible \(q\)'s are spaced by two. Overcount ties if needed. We bound each branch without the factor .191.

For \(s=+\) put \(R=\sqrt{(Z-.518)/2}\) and \(L=\max(1,(R^2-p^2)/p)\). A first term and a half-integral majorize the sum over odd \(\ell\ge L\) of \(1/(2p\ell(p+\ell))\) by
\[
               \frac{1}{2p L(p+L)}+\frac{\log(1+p/L)}{4p^2}.
\]
For \(p\ge R\), integrate \((2+\log p+1/(R-1))/(4p^2)\) from \(R-1\) to obtain at most \((3+\log R+1/(R-1))/(4(R-1))\). For \(p<R\), summing the first terms costs at most \((3+\log R)/(4R^2)\). In fact \(p(p+L)\ge R^2,\ L\ge2(R-p)\), so use \(1/L\le1\) at the last \(p\), and \(1/(2j)\) as the bound \(j\) steps earlier. For the logarithmic terms before the last \(p<R\), use the increasing majorant
\[
               -\log(1-p^2/R^2)/(4p^2)
\]
and its integral on \([0,R]\), equal to \(\log2/(2R)\) by integrating the series and using \(\sum_{j\ge1}1/(j(2j-1))=2\log 2\). The last term costs at most \(\log(1+R)/(4(R-1)^2)\). Add and multiply by \(.382\sqrt Z\). Using \(R>180,\ \sqrt Z/R<1.42,\ \log(1+R)<8.7\) gives \(<2\).

For \(s=-\) let \(R=\sqrt{(Z+.518)/2}\). We have \(1/c\le1.00001/(2pq)\). The sum of \(1/(2pq(p+q))\) over \(q\ge L=\max(p,R^2/p)\) has the same first-term and half-integral upper bound displayed above. At \(p\ge R\), integrating from \(R-1\) gives \(1/(8(R-1)^2)+\log(2)/(4(R-1))\). For \(p<R\), each pair of bounds costs at most \(p/(2R^4)+1/(4R^2)\), so the sum costs at most \((R+1)(1/(2R^3)+1/(4R^2))\). Multiplication of the combined bound by \(1.00001\cdot.382\sqrt Z\) gives \(<1/4\), proving (C3). To check both constant substitutions, the two upper bounds divided by \(.382\cdot1.42\) are at most
\[
 \begin{array}{ll}
 +:&(3+8.7+1/179)\dfrac{180}{4\cdot179}
        +\dfrac{3+8.7}{4\cdot180}+\dfrac{.7}{2}
        +\dfrac{8.7\cdot180}{4\cdot179^2},\\[4pt]
 -:&1.00001\left(\dfrac{180}{8\cdot179^2}
       +\dfrac{.7\cdot180}{4\cdot179}
       +\dfrac{181}{180}\left(\dfrac1{360}+\dfrac14\right)\right).
 \end{array}
\]
Here \(\log 2<.7\) and \(\log(1+R)<8.7\) follow, for example, by summing the exponential series through degree 20 at .7 and 8.7, using \(R<5794\).

## 3. The unbounded row range

Suppose \(y\ge D\) and \(0\le U\le y\). Let
\[
 R=\sqrt{(y-7)/2},\quad T=U+8,\quad S=\sqrt{R^2+T/2}\le1.42R.
\]
For \(-6\le t_{il}\le U\), the centers are positive and \(2R^2\le 2pq\le2R^2+T\), including the errors. The total mass \(\sum w_{il}\) of these pairs is at most \(.382 B_s(T)\) with the following bounds per branch.

For the minus sign, \(1/(p+q)\le p/R^2,\ p\le S\), and at each \(p\) the number of choices is at most \(1+T/(4p)\). Using \(\sum_{p\le S}p\le(S+1)^2/2\) and \(R\ge180\) gives \(B_-(T)=1.03+.36T/R\).

For the plus sign let \(B=1+\log(1+2T)/4\). We claim
\[
 B_+(T)=
 \begin{cases}
 .56+B+(.17+(1+\log R)/14)T/R,&T\le R/2,\\
 1+(2+T/(4R))B+(.18+(1+\log(2R))/16)T/R,& T>R/2 .
 \end{cases}                                                     \tag{C4}
\]
Here \(R\ge700\). When \(p\le R/2\), use \(\ell=q-p\ge 3R^2/(4p)\), so the contribution is at most
\[
 \frac4{3R^2}\left(\tfrac12(R/2+1)^2+(R/2+1)T/4\right)
              \le .171+.17T/R.
\]
For \(R/2<p\le S\) group by \(v=p+q\), which runs at spacing at least two on that branch by the parity condition. Its range is \(2R\le v\le2.5R+T/R\), by \(q\le S^2/p\) and the maximum of \(p+S^2/p\) on \([R/2,S]\). For each such \(v\),
\[
         v^2-4R^2-2T\le\ell^2\le v^2-4R^2 .
\]
If \(l\) is the least allowed \(\ell\) at this \(v\), a half-integral after that first reciprocal gives mass at most \(1/l+\log(1+2T/l^2)/4\le B\). Number the possible \(v\)'s starting at \(j=0\). Then \(v\ge 2R+2j\) and \(j\le R/4+T/(2R)\).
For \(T\le R/2\) pay \(B\) at 0. At \(1\le j\le.252R\) one has \(l^2\ge7Rj\), so the first terms cost at most \(2\sqrt{.252/7}\) in sum. The logarithmic terms cost at most \(T(1+\log R)/(14R)\). For \(T>R/2\) pay \(B\) through \(j_0=\lceil T/(4R)\rceil\), at most \((2+T/(4R))B\). At \(j=j_0+k,\ k\ge1\), one has \(l^2\ge8Rk,\ k\le1.26R\). The sums now cost at most \(2\sqrt{1.26/8}\) and \(T(1+\log(2R))/(16R)\). This proves (C4).

For \(t\le y\), (C2) is bounded by the sum of indicators of \([-6,\min(y,6\cdot2^j)]\) weighted by \(2^{-j-1}\), \(j\ge0\). For \(t>6\) the covering mass is at least \(3/t\). Combine weights from \(J=\lceil\log_2(y/6)\rceil\le 2\log_2 R\) onward into the weight at \(J\). The corresponding average of \(T\) is at most \(3J+14\). In the minus case this bounds the weighted mass by
\[
           .382(1.03+.36(3J+14)/R)<.45 .
\]
For plus, \(T\le R/2\) through \(j=5\). Use \(B\le1+.175(j+5)\) throughout by \(\log2<.7\). The extra constant term \(.44+B\) for the second case of (C4) has weighted sum at most
\(\sum_{j\ge6}2^{-j-1}(1.44+.175(j+5))<.056\). Hence the bound is
\[
 .382\left(.56+2.05+.056+
 \left(.18+\frac{1+\log(2R)}{14}+
 \frac{1.875+.175J}{4}\right)\frac{3J+14}{R}\right)<1.11 .
\]
For both numerical inequalities replace \(J\) by \(2\log_2 R\) and use that \((\log R)^j/R\) decreases here for \(0\le j\le2\). The lower endpoints are 180 and 700 respectively, with \(\log_2 180<8,\ \log_2 700<10\).

If \(t_{il}>y\), then \(c_{il}>2D-1\), \(f(t_{il})\le6.01/c_{il}\). Thus by (C3) the remaining contribution is \(<.01\). With \(m(y)\le1.001/y\), the left side of (C1) divided by \(f(y)\) costs at most \(1.001\cdot .46/.48+.0026\) or \(1.001\cdot1.12/1.20+.0026\), both \(<.9999\). This covers the infinite set of large rows, subject only to (C2).

## 4. The finite verification

[The source](scripts/chords.cpp) and its data are part of this proof. It needs a C++17 compiler supporting 128-bit integers. The [log](output/chords.txt) records successful comparisons. Some intermediate trials exceed the required factor. Only the accepted vector and the checks on it are used. For exact reproduction, from the workspace root run

~~~sh
g++ -std=c++17 -O3 submission/scripts/chords.cpp -o .tmp/chords
.tmp/chords
~~~

### 4.1. Arithmetic and enclosures

The coordinate unit is \(G^{-1}\), the middle-table and majorant unit \(H^{-1}\), and the units for core values and core weights are \(F^{-1},W^{-1}\), respectively, with
\[
                 G=10^6,\quad H=10^{12},\quad F=10^9,\quad W=10^8 .
\]
The function `up` takes a ceiling for a nonnegative rational. For (11) write \(T=100\tau,\ U=G u,\ A'=G A_0,\ S=G c\) where \(c\) now denotes the shift in (11). The class `Major` uses \(v=y-S/G\). In the numerator it uses \(v+B_0/G\) before clipping, and in the denominator \(v^2-uv+K_0/H\), with
\[
 \begin{split}
 B_0&=\left\lceil\frac{(T+100)(A')^2}{TU}\right\rceil
             -\left\lfloor\frac{U(3T+400)}{4(T+100)}\right\rfloor,\\
 K_0&=\left\lfloor\frac{100(A')^2}{T}\right\rfloor+
                   \left\lfloor\frac{U^2T}{4(100+T)}\right\rfloor .
 \end{split}
\]
These round in favor of an upper bound, with denominator \(\ge.08\) as checked at its minimum. For a closed interval \([a,b]\) in original units, take the larger of the two rounded endpoint values times
\[
                      1+(b-a)^2/(4d_{\min}),
\]
rounded up. Here \(d_{\min}\) is the minimum of the rounded denominator over that interval. The clipped numerator is convex, and the chord of a monic quadratic exceeds the quadratic by at most \((b-a)^2/4\), proving the bound. All \(U\) are even. For \(y\ge P\) the rounded upper function decreases, so just the left endpoint is used. We take \(f=0\) on \(y<(S-B_0)/G\), where \(m=0\).

The trial-space case of §5 of angles.md uses \(U=0,\ S=0,\ B_0=292000\). The function `pair_bound` considers each candidate with intersecting domain. Use the smallest distance of the bin to the indicated plateau in the first row, rounding the square root down in coordinate units by integer binary search. Its radicand has square root \(<2^{20}\) in those units. For the other candidates use the leftmost point in the intersection, with closed endpoints. Take the maximum after rounding the divisions up. The last range can be stopped at 2048 since \(P\le2048\). In the middle range use \(1/(y-1.05)\).

The method `Box::chords` enumerates pairs with \(|i|<|l|\), \(|i|=j\ge1,\ |l|=j+1,j+3,\ldots\), using the two sign choices of \(i\) and both signs of the center. Indeed \(2|x-i||x-l|\ge2(j-.50001)(j+.49999)>.518\), so the center has sign \(s\) on like signs of indices and \(-s\) on opposite signs. Its magnitude increases with \(|l|\). The extrema in an \(x\)-box are at the endpoints or at \(1/2\) when \(i+l=1\), by oddness of \(i+l\). Compute the endpoint values of \(c_{il}G\) with \(2x^2G\) rounded down, include the possible interior extremum, and expand by twelve units on each side. The resulting interval \([a_{il},b_{il}]\), converted back to original units, contains both the center and the perturbed center. Stop on passing the requested range, as the lower and upper endpoints are monotone on the branch. When the requested lower bound is at least \(-12\) and upper bound is \(y_1\), no \(j^2>\max(12,\lfloor y_1\rfloor+1)+8\) can contribute by the same lower bound on the product. All weights are rounded up.

### 4.2. Middle range \(P\le y<D\)

The function `layers` specifies nonincreasing heights \(v_j\) on successive enlargements \(I_j=[a_j,b_j]\). Write \(\phi=\sum_j(v_j-v_{j+1}){\bf1}_{I_j}\) with a final next height of zero. The four choices of initial layers and the dyadic continuation are in the source. For \(P\le t\le2D\), \(\phi(t)\ge C_s/t\) by the dyadic heights. The other heights are at most one, vanish below \(-6\) and give the bound \(3/t\) for \(t>6\) by the data and checks. Each core bin will have to be contained in an interval with sufficient height for its chosen value.

`Grid` partitions \([0,2D+64)\) at steps \(1/16,1/4,1,2,4,8,16\) with changes at the powers of two with exponents \(15,16,17,18,19,21\). The grid stops at the upper end. The code checks the bin lookup at both ends of every bin in grid units. For the enclosures meeting \([P-6,2D]\), make cumulative histograms of the lower and upper endpoints with weights rounded up in units \(H^{-1}\). To bound the sum of weights whose intervals touch \([l,r]\), count all lower endpoints through the bin of \(r\) and subtract upper endpoints strictly before the bin of \(l\). Call the result \(Q(l,r)\). The subtractions use the very same rounded weights and remove only intervals already counted and missing \([l,r]\). Out-of-range endpoints are clamped to the extreme bins.

For \(y\) in a middle bin \([a,b)\), the following majorizes the sum in (C1) under the envelope condition.
\[
  U_{[a,b)}=\sum_j(v_j-v_{j+1})Q(a+a_j,b+b_j)
                + 2.01 C_s\beta_s/\sqrt{2D}.                    \tag{C5}
\]
For \(c_{il}\le2D\) and a nonzero term we have \(t_{il}\ge -6\), so the enclosure meets the enumeration interval, and \(t_{il}\le2D\). For \(c_{il}>2D\) we have \(t_{il}\ge c_{il}/2-10^{-5}\) and use (C2) and (C3). All square roots in the denominators of tail estimates are rounded down to integers. Assign the bin value \(f\) equal to \(1.003\,m_{\rm upper}(a)U_{[a,b)}\) rounded up, keeping all intermediate upper bounds. The code checks \(b f\le C_s\) on every bin. Thus the chosen positive table values satisfy their part of the envelope condition. They satisfy (C1) because \(1/1.003+.0026<.9999\).

### 4.3. Feeding the tail back into the core

For a core row with \(-6\le y\) and \(|y|\le d\le P\) bound the sum over \(t_{il}\ge P\) before multiplication by \(m\). For \(P\le t_{il}<D\), `Tail` adds, for each enclosure meeting \([0,D+P]\), its weight times the maximum middle value in a bin meeting
\[
                 [a_{il}-d,b_{il}+d]\cap[P,D).
\]
This enumeration suffices since \(t_{il}+y=c_{il}+e_{il}\). The range maxima use two possibly overlapping subintervals whose common length is the largest power of two fitting into the required interval of indices. The maxima on these lengths are tabulated by doubling in `RMQ`. Since the enclosure endpoints and \(d\) are grid integers, the last grid point before \(D\) gives the same bin as the left limit there. For \(t_{il}\ge D\), we have \(c_{il}>D-7,\ c_{il}/t_{il}\le1+(P+10^{-5})/D<1.01\), so add \(1.01 C_s\beta_s/\sqrt{D-7}\) by (C3).

The sum \(R(d)\) is tabulated with upward rounding for \(d=1/2,1,2,8,32\), optionally 128 and \(P/2\), and at \(P\). In each core row take the first cutoff encompassing the bin. This is the line labeled `feedback` in the output, printed in billionths.

### 4.4. The core comparison

The method `core` partitions \([(S-B_0)/G,P)\) into bins of the specified meshes. In each row bin \([a,b)\) it sums \(R(d)\) and, for the enclosures meeting \([-12,2P]\), their weights times the maximum candidate vector value in any core bin meeting \([a_{il}-b,b_{il}-a]\), with zero for an empty intersection. When \(y,t_{il}\) are in the core, \(y+t_{il}=c_{il}+e_{il}\) is in the enumeration range. Boundary searches may include an extra endpoint bin, which is safe.

Let \(f_i\) be the current trial vector in unscaled units and \(m_i\) the upper bound from §4.1 on row \(i\). Multiply the row sum by \(m_i\), rounding up in units \(F^{-1}\), to get \(g_i\). With \(d_i\) the larger absolute endpoint, acceptance requires both
\[
          \max_i (g_i/f_i + m_i b(d_i))\le .9999,\qquad
          \max_i f_i/\phi_{{\rm bin},i}\le1 .
\]
The two summands are rounded up separately to millionths. In particular the second one uses the integer ceiling of \(m_i^{\rm int}\,p_i/(GH)\), where \(m_i^{\rm int}\) is in units \(H^{-1}\) and
\[
 p_i=\begin{cases}
      200(G+d_i^{\rm int}) &\text{new checks},\\
      (10^6 a_s)G+2050d_i^{\rm int} &\text{regular checks}.
     \end{cases}
\]
The integer \(d_i^{\rm int}\) uses units \(G^{-1}\). The cap \(\phi_{{\rm bin},i}\) uses the smallest nested interval containing the whole bin, rounded down in units \(F^{-1}\). The algorithm searches by averaging with a normalized upper vector that includes the diagonal term. The proof uses only the final comparisons, so no convergence claim is needed. The core values at acceptance satisfy the required envelope and (C1) simultaneously with §§2–4.3.

### 4.5. Coverage and capacities

The two additional checks in `main` use (12) and the full box \([0,10^{-5}]\). For the regular checks the array `cases` gives larger groups sharing tail bounds and the subdivisions for the core. The function `gap_ok` checks the angular table or the trial-space range. `main` checks coverage and the overlaps in (6) of angles.md, strictly increasing ends and separation two boxes apart. It also checks an unused lower bound on overlaps in \(x^2\).

Coordinates fit signed 64-bit integers. For example, the center enumeration has \(|il|<10^9\) even at termination by the product bound in §4.1 and the step size two. Endpoint products and sums involving several scales use signed 128-bit arithmetic. The histogram count with all its rounded weights is checked to be \(<2^{63}\), and its weighted sum in (C5) is at most \(2^{63}H\) plus the remainder because the layer differences telescope. In the middle range \(m_{\rm upper}\le .02\), so after dividing that sum by \(H\), multiplication by the rounded majorant and by 1003 is within the 128-bit range. For the feedback sums, even the total weight \(2^{63}\) times height \(H\) is safe. The core code checks unsigned 64-bit row capacities by replacing each candidate by \(F\) before summation. All vector entries are tested for positivity and the cap. An optional build with `-fsanitize=undefined -fno-sanitize-recover=all` exercises the signed arithmetic checks. A failed test raises an exception. The supplied execution succeeds on 35 regular minus boxes, 45 regular plus boxes, and both special boxes.

## 5. Diagnostics

**Numerical, independent of the proof.** [chord_tests.py](scripts/chord_tests.py) tests the constant arithmetic, enclosures and interpolation ([output](output/chord_tests.txt)). [polygon_algebra.py](scripts/polygon_algebra.py) tests finite portions of (C3), (C4) and the inertia step. The simulation sizes are finite and no sample bound is extrapolated.

**Additional cross-check.** [recheck.py](scripts/recheck.py) reads [the compressed trial vectors](output/witness.txt.gz) generated with `-DPRINT_VECTOR`. It uses independent enclosures and an independent range-maximum implementation, starting from the box, mesh and vector data and ignoring the reported ratios. The separate [output](output/recheck.txt) is for auditing the finite part. The argument for the infinite sums is above.


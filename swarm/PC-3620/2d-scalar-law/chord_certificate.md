# Certificate for the chord inequality

**Proved, computer assisted.** This file proves (A5) of [angle.md](angle.md). The finite part is a reproducible integer calculation, with neither truncation assumptions nor a floating-point tolerance. This is the part of the proof with the least slack. For clarity we give the tail estimates, the specification of the finite check, and the correspondence with the code.

Run from the project root, with a C++17 compiler supporting 128-bit integers,

~~~sh
g++ -O3 -std=c++17 submission/scripts/chords.cpp -o .tmp/chords
.tmp/chords
~~~

The [source](scripts/chords.cpp) contains all data. The [output](output/chords.txt) is included. Intermediate iterates printed before a box has passed can exceed the required factor. Only the accepted vector matters. There are 35 boxes for the minus sign and 45 for the plus sign.

## 1. Problem on the line (proved)

Use the index set \(\mathcal I\), signs \(s\), \(u,\tau,m\) (including the alternative (A3p)) from [angle.md](angle.md). For \(0\le x\le.50001\) set
\[
 c_{ij}=s(.518+2(x-i)(x-j)),\quad
 w_{ij}=\frac{.191}{|i-j|},\quad
 t_{ij}=c_{ij}-y+e_{ij},\qquad |e_{ij}|\le10^{-5}.
\]
The errors may be chosen separately at every occurrence. We seek a nonnegative \(f\) on each box, positive on \(\{m>0\}\), with
\[
 \begin{gathered}
    m(y)\left[\sum_{\mathcal I}w_{ij}f(t_{ij})+b_s(y) f(y)\right]\le.9999 f(y),\\
          b_s(y)=a_s+.00205|y|,\qquad a_+=.01705,\quad a_-=.00305 .
 \end{gathered}
                                                               \tag{C1}
\]
The verification uses cutoffs \(64\le P\le2048\), \(D\ge 2^{20}\) for \(s=1\), \(D\ge2^{17}\) for \(s=-1\), \(D\le 2^{24}\), \(P/D\le1/200\), and
\[
 C_+=1.20,\qquad C_-=.48.
\]
In this file \(D\) denotes the larger cutoff only. We impose
\[
\begin{gathered}
  f(t)=0\quad (t<-6),\qquad f(t)\le1,\qquad
  f(t)\le3/t\quad (t\ge6),\\
  f(t)\le C_s/t\quad(t\ge P),\qquad f(t)=C_s/t\quad(t\ge D).
 \end{gathered}                                      \tag{C2}
\]
At boundary points we take bins closed on the left and open on the right, including at \(P,D\). The bound \(3/t\) at exactly 6 also follows for the constructed function from the right-hand bin bound, or one may use it only for \(t>6\) in what follows. For \(y\ge P\ge64\), (A2) or (A3p) gives \(m(y)\le(y+6)/(y^2-.22y)\le 1.1/y\) and hence \(m(y)b_s(y)<.0026\). We now bound the sums well beyond the cutoffs.

## 2. Reciprocal tail (proved)

For \(2^{16}\le Z\le 2^{26}\),
\[
  \sum_{c_{ij}>Z}\frac{w_{ij}}{c_{ij}}
       \le\frac{\beta_s}{\sqrt Z},\qquad \beta_+=2,\quad \beta_-=\tfrac14 .
                                                               \tag{C3}
\]
For positive centers, let \(p\le q\) be the two absolute distances of \(i,j\) from \(x\). For the plus sign the indices have like sign, \(c=2pq+.518\), and \(q=p+\ell\) with \(\ell\ge1\) odd. For the minus sign they have opposite signs, \(c=2pq-.518\), and \(\ell=p+q=|i-j|\) is odd. In either case there are two branches for \(p\), each a positive sequence of spacing one, of the form \(n\pm x\) for integers \(n\ge1\). For fixed \(p\) the allowed \(q\)'s have spacing two. In ties both branches may be counted.

For the plus sign write \(R=\sqrt{(Z-.518)/2}\). Temporarily omit the factor .191 and consider one branch. Sum \(1/(2p\ell(p+\ell))\) over \(\ell\ge L\) odd, where \(L=\max(1,(R^2-p^2)/p)\). A first term and a half-integral give the upper bound
\[
 \frac{1}{2p L(p+L)}+\frac{\log(1+p/L)}{4p^2}.
\]
For \(p\ge R\) the sum over \(p\) is at most
\[
 \frac{3+\log R+1/(R-1)}{4(R-1)}
\]
by integrating \((2+\log p+1/(R-1))/(4p^2)\) from \(R-1\). For \(p<R\) the sum of first terms is at most \((3+\log R)/(4R^2)\), since \(p(p+L)\ge R^2\) and \(L\ge2(R-p)\). Indeed the last \(p<R\) has \(1/L\le1\) and earlier terms at most \(1/(2j)\) at distance \(j\) from that last \(p\). For the logarithmic term use
\[
 \frac{-\log(1-p^2/R^2)}{4p^2},
\]
an increasing function by its series. For all except the last \(p<R\) the sum is bounded by the integral from 0 to \(R\), equal to \(\log(2)/(2R)\) by the series \(\sum_{n\ge1}1/(n(2n-1))=2\log2\). The last term costs at most \(\log(1+R)/(4(R-1)^2)\) using \(L\ge1\). Adding and multiplying by .382 proves (C3), using \(R>180,\ \log(1+R)<8.7,\ \sqrt Z/R<1.42\).

For the minus sign take \(R=\sqrt{(Z+.518)/2}\). We have \(1/c\le1.00001/(2pq)\). Sum \(1/(2pq(p+q))\) over \(q\ge L=\max(p,R^2/p)\) of spacing two. This costs at most
\[
 \frac{1}{2pL(p+L)}+\frac{\log(1+p/L)}{4p^2}.
\]
For \(p\ge R\) integration from \(R-1\) gives \(1/(8(R-1)^2)+\log(2)/(4(R-1))\) after summing. For \(p<R\) each term pair costs at most \(p/(2R^4)+1/(4R^2)\) so the total is at most \((R+1)(1/(2R^3)+1/(4R^2))\). Multiplying the sum of these bounds by \(1.00001\cdot.382\) proves (C3).

## 3. Interval mass and the rows \(y\ge D\) (proved)

Fix \(y\ge D\), \(0\le U\le y\), put \(R=\sqrt{(y-7)/2}\), \(T=U+8\). For \(-6\le t_{ij}\le U\) one has \(2R^2\le 2pq\le 2R^2+T\) even with the allowed errors. Write \(S=\sqrt{R^2+T/2}\le1.42R\). We bound the mass of these pairs by \(.382\,B_s(T)\), using an upper bound per branch with .191 omitted.

For the minus sign \(1/(p+q)\le p/R^2\), \(p\le S\), and for fixed \(p\) there are at most \(1+T/(4p)\) choices. Using \(\sum_{p\le S}p\le (S+1)^2/2\), we may take
\[
 B_-(T)=1.03+.36 T/R .
\]

For the plus sign put \(B=1+\frac14\log(1+2T)\). We can take
\[
 B_+(T)=
 \begin{cases}
 .56+B+(.17+(1+\log R)/14)T/R, & T\le R/2,\\
 1+(2+T/(4R)) B+(.18+(1+\log(2R))/16)T/R,& T>R/2.
 \end{cases}                                                   \tag{C4}
\]
For \(p\le R/2\), \(1/\ell\le4p/(3R^2)\), giving mass at most
\[
 \frac4{3R^2}\left(\tfrac12(R/2+1)^2+(R/2+1)T/4\right)
 \le .171+.17T/R.
\]
For \(p>R/2\) sum instead by \(v=p+q\), of spacing two on the given branch since \(i+j\) is odd. Here \(2R\le v\le 2.5R+T/R\), using \(q\le S^2/p\) and \(p\le S\). At a fixed \(v\),
\[
 v^2-4R^2-2T\le\ell^2\le v^2-4R^2 .
\]
If there are any terms and the smallest \(\ell\) is \(l\), integrating the remaining reciprocal odd integers bounds this mass by
\(1/l+\log(1+2T/l^2)/4\). In particular it is at most \(B\).

Number the possible \(v\)'s starting with index 0. Index \(j\) has \(v\ge2R+2j\), and \(j\le R/4+T/(2R)\). If \(T\le R/2\), pay \(B\) at 0. The remaining indices satisfy \(l^2\ge7Rj\) and \(j\le.252 R\). The sum of \(1/l\)'s is at most \(2\sqrt{.252/7}\), and of the log terms at most \(T(1+\log R)/(14R)\). If \(T>R/2\), pay \(B\) up to and including \(j_0=\lceil T/(4R)\rceil\), at most \((2+T/(4R))B\). At \(j=j_0+k,\ k\ge1\), use \(l^2\ge 8Rk,\ k\le1.26R\). The corresponding bounds are \(2\sqrt{1.26/8}\) and \(T(1+\log(2R))/(16R)\). This proves (C4).

To apply this count assume (C2). For \(t_{ij}\le y\) majorize \(f(t_{ij})\) by a mixture of indicators of
\([-6,\min(y,6\cdot2^k)]\) with weights \(2^{-k-1}\), \(k\ge0\). For \(t\le6\) the relevant bound is one, and for \(t>6\) the mass of the covering intervals is at least \(3/t\) up to \(y\). Combine the last weights at \(K=\lceil\log_2(y/6)\rceil\le2\log_2 R\). The weighted average of \(T\) is at most \(3K+14\). For the minus sign the resulting mass bound is
\[
 .382\left(1.03+.36(3K+14)/R\right)<.45\qquad(R\ge180).
\]
For the plus sign \(R\ge700\) and \(T\le R/2\) for \(k\le5\). At \(k\le K\), \(B\le 1+.175(k+5)\), using \(\log 2<.7\). In the second line of (C4) the extra constant term relative to the first is \(.44+B\). Its weighted contribution for \(k\ge6\) is bounded by \(\sum_{k\ge6}2^{-k-1}(.44+1+.175(k+5))<.056\). Thus the total is at most
\[
 .382\left(.56+2.05+.056+
   \left(.18+\frac{1+\log(2R)}{14}+
                  \frac{1.875+.175K}{4}\right)\frac{3K+14}{R}\right)
 <1.11 .
\]
For these numerical bounds, replace \(K\) by \(2\log_2 R\). The ratios are decreasing since \((\log R)^j/R\) is decreasing here for \(0\le j\le2\). Use \(\log_2 700<10\), \(\log_2 180<8\) at the lower endpoints.

The omitted \(t_{ij}>y\) have \(c_{ij}>2D-1\) and \(f(t_{ij})\le6.01/c_{ij}\). By (C3) they contribute at most \(6.01 \beta_s/\sqrt{2D-1}<.01\). Finally \(m(y)\le1.001/y\) when \(y\ge D\) by (A2) or (A3p). The contribution divided by \(f(y)\), excluding the \(b_s\) term, is thus at most \(1.001\cdot .46/.48\) or \(1.001\cdot1.12/1.20\). Adding .0026 proves (C1) in all these rows.

## 4. Verification on the remaining intervals (proved by integer arithmetic)

The following describes [chords.cpp](scripts/chords.cpp) and explains exactly what it certifies. The constants, subdivisions and search steps in the source are part of the certificate. The proof uses just the final inequalities, independently of how the trial vectors were chosen.

### 4.1 Arithmetic and centers

Use \(G_0=10^6,\ H_0=10^{12},\ F_0=10^9,\ W_0=10^8\), named `G,H,F,W` in the source. Coordinates are integers divided by \(G_0\). Function bounds in the high table and all bounds on \(m\) are integers divided by \(H_0\). In the core use \(F_0\) for the vector and \(W_0\) for the weights. The function `up` takes a ceiling of a nonnegative rational.

For the usual comparison in `Major` the constant part of the numerator of (A2) is rounded up in units \(G_0^{-1}\) and the constant part of the denominator down in units \(H_0^{-1}\). Concretely, for \(T=100\tau,\ U=G_0u,\ A_0=G_0 A\), the integers are
\[
 B_0=\left\lceil\frac{(T+100)A_0^2}{TU}\right\rceil
     -\left\lfloor\frac{U(3T+400)}{4(T+100)}\right\rfloor,\quad
 K_0=\left\lfloor\frac{100 A_0^2}{T}\right\rfloor+
     \left\lfloor\frac{U^2 T}{4(100+T)}\right\rfloor.
\]
The code checks that the resulting quadratic denominator is at least .08. For an interval \([a,b]\) use the maximum of the two rounded endpoint bounds times
\(1+(b-a)^2/(4d_{\min})\), where \(d_{\min}\) is the minimum of that denominator in the interval. This is valid since the numerator after clipping is convex and the chord of a monic quadratic exceeds the quadratic by at most \((b-a)^2/4\). All the \(U\)'s are even. At \(y\ge P\) the upper rational function is decreasing, so the left endpoint suffices. Put \(f=0\) for \(y<-B_0/G_0\), where \(m=0\).

For the alternative (A3p), flagged by `u=0` for the plus sign only on boxes contained in \([.4699,.50001]\), take \(B_0=292000\). Above the core use \(m(y)=1/(y-1.05)\). In the core `pair_bound` maximizes the candidates of §B.1 of [angle.md](angle.md) separately. For the first use the smallest distance of the whole bin to \([.00899,.00991]\), rounding the square root down in coordinate units by integer binary search (its argument in these units has square root below \(2^{20}\)). For the other candidates use the leftmost point in the intersection with their closed range, when nonempty. Use the largest of these upper bounds with division rounded up. We can stop the last range at 2048 because \(P\le2048\).

`Box::chords` enumerates unordered pairs with \(|i|<|j|\), writing \(|i|=n\ge1,\ |j|=n+1,n+3,\ldots\). The sign of \(c\) is \(s\) for like signs of the indices, \(-s\) for unlike signs. Indeed \(2|x-i||x-j|\ge2(n-.50001)(n+.49999)>.518\). On each branch the magnitude grows with \(|j|\). The two endpoint values of \(c\) in the \(x\)-box, and the value at \(1/2\) if it is an interior stationary point, give the extrema. These are the only possibilities since \(i+j\) is odd. In evaluating \(cG_0\) round \(2x^2G_0\) down and then expand the range by twelve units on each side. Thus the enclosure \([a_{ij},b_{ij}]\) contains \(c+e_{ij}\) and \(c\) throughout the box. Branches are stopped once the entire enclosure has passed the requested range. With \(M=\max(12,\lfloor y_1\rfloor+1)\), where \(y_1\) is the upper limit and the lower limit is at least \(-12\), \(n^2>M+8\) cannot contribute, by the displayed lower bound on the product. All weights are rounded up.

### 4.2 Middle region \(P\le y<D\)

Use a nonnegative envelope \(\phi\) which is a sum of indicators of nested intervals with nonnegative coefficients. The four choices in `layers` specify decreasing values \(v_j\) on successive enlargements \(I_j=[a_j,b_j]\). The indicator coefficients are \(v_j-v_{j+1}\), ending with \(v_{\rm last}\). This gives a bound on the allowed core vector by testing containment of the entire core bin in such intervals. For \(P<t\le 2D\), \(\phi(t)\ge C_s/t\) by the dyadic choice of the heights. The core heights are at most one, vanish below \(-6\), and are at most \(3/t\) for \(t>6\), all checked or immediate from the table.

`Grid` partitions \([0,2D+64)\) into bins, using step \(1/16\) up to 32768, then \(1/4,1,2,4,8,16\) with cuts at \(65536,131072,262144,524288,2097152\), stopping at the indicated upper end. The code checks the bin indexing at both ends of each bin in grid units. For the chord enclosures meeting \([P-6,2D]\) make cumulative histograms of their lower and upper endpoints with weights rounded up in units \(H_0^{-1}\). The sum of weights of enclosures that can touch \([l,r]\) is bounded by counting lower endpoints through the bin of \(r\) and subtracting upper endpoints in bins strictly before the bin of \(l\). Denote this upper count by \(Q(l,r)\). The subtraction removes each such term with precisely the same rounded weight with which it was counted.

For \(y\) in a bin \([a,b)\) from \(P\) to \(D\), use
\[
 U_{[a,b)}=
 \sum_j (v_j-v_{j+1}) Q(a+a_j,b+b_j)+
              \frac{2.01 C_s \beta_s}{\sqrt{2D}}.                 \tag{C5}
\]
Square roots in denominators of tail bounds are rounded down to integers. All \(c\le2D\) which can contribute satisfy the enumeration test, since \(t\ge -6\), and for these \(t\le2D\). For \(c>2D\), \(t\ge c/2-10^{-5}\) and \(f(t)\le C_s/t\). Thus (C3) gives the last term. Put \(f\) on the bin equal to the rounded-up product \(1.003\,m_{\rm upper}(a) U_{[a,b)}\). The code checks that \(b f\le C_s\) in every bin. Consequently these choices respect (C2) and the envelope used in (C5) and give (C1) since \(1/1.003+.0026<.9999\). This step is conditional only on the indicated core envelope, which is checked below. All these values are positive.

### 4.3 Feedback into the core

For a core row with \(|y|\le d\le P\), `Tail` bounds the contribution from \(t\ge P\), **before** multiplication by \(m(y)\). For \(P\le t<D\) it adds, for each enclosure meeting \([0,D+P]\), its weight times the largest middle value in a bin meeting
\[
                  [a_{ij}-d,b_{ij}+d]\cap [P,D).
\]
All such pairs are included since \(c+e=t+y\). The interval query uses two possibly overlapping subintervals of length the largest power of two that fits, one starting at the left and one ending at the right. Their maxima are tabulated recursively by binary subdivision in `RMQ`. Because the query arguments are grid integers, the last grid point below \(D\) identifies the last half-open bin just as the limit from below does. For \(t\ge D\), \(c>D-7\) since \(y\ge-6\), and \(c/t\le1+(P+10^{-5})/D\le1.01\). Hence add
\[
                    1.01 C_s \beta_s/\sqrt{D-7}.
\]
Call the rounded sum \(R(d)\). It is tabulated at \(1/2,1,2,8,32\), optionally 128 and \(P/2\), and at \(P\). The first available upper bound for the absolute values in each row bin is used. These bounds, in billionths, appear after `feedback` in the output.

### 4.4 Core and acceptance

Divide \([-B_0/G_0,P)\) into bins with mesh sizes specified in `core`, starting at the left, dependent on the absolute left endpoint. For a row bin \([a,b)\) test a positive vector entry \(f_i\) constant there. Add \(R(d)\) to the following sum. For each enclosure meeting \([-12,2P]\) take its weight times the maximum vector entry in a core bin that could meet \([a_{ij}-b,b_{ij}-a]\), with zero for an empty set. These are sufficient since \(y,t\) in the core imply \(c+e\in[-12,2P]\). The tests for meeting bins use sorted endpoints, allowing an extra bin at a boundary. Multiplying by the upper bound on \(m\) from §4.1 gives an upper bound for the part of the left hand side of (C1) coming from the sum throughout the row. The resulting vector \(g\) is rounded up in units \(F_0^{-1}\). With \(m_i\) the upper bound on \(m\) and \(d_i\) the larger absolute endpoint of the bin, acceptance requires both
\[
 \max_i\big[g_i/f_i + m_i b_s(d_i)\big]\le .9999,\qquad
 \max_i f_i/\phi_{\rm bin,i}\le 1.
\]
The two summands in the brackets are rounded up separately to millionths. In particular the second term uses the integer ceiling of
\(m_i^{\rm int}(10^6 a_s G_0+2050 d_i^{\rm int})/(G_0 H_0)\)
in millionths, with the indicated raw integer inputs. The envelope \(\phi_{\rm bin,i}\) uses the innermost interval containing the whole bin, rounded down. Thus a successful test proves all needed inequalities, even though several neighbors or several tail bins might have contributed their separate worst cases. The search itself simply averages the current vector with the normalized upper vector including the rounded diagonal contribution. It is immaterial whether this converges.

The data at the end of the source list the boxes. For each sign the outer boxes use common majorants and tail bounds for all their subdivisions. `gap_ok` checks the applicability of the table or (A3p) in [angle.md](angle.md), and `main` checks coverage with the required overlaps and at most 50 intervals per sign. In microunits the difference between the squared right end of one and the squared left end of the next must be at least 105000. It also checks increasing right ends and separation of intervals two apart. An optional compile flag `-DPRINT_VECTOR` prints every accepted core vector as a line of positive integers in units of \(F_0^{-1}\). The program exits unsuccessfully on any failed test. All coordinates and centers are bounded on the enumerations (in particular \(|ij|<10^9\) even at loop termination by the product bound and the step of two). They fit easily in signed 64-bit integers in microunits. Products for endpoint estimates and histogram sums use signed 128-bit arithmetic. For example the checked histogram total is less than \(2^{63}\), its weighted sum in (C5) is bounded by \(2^{63}H_0\) plus the remainder, and each middle product uses the already divided \(U_{[a,b)}\) in \(H_0\) units. The core capacities before using unsigned 64-bit sums are checked by replacing every vector entry by \(F_0\). Vector positivity and the cap \(F_0\) are checked. A run with undefined-behavior checking can be made by also compiling with `-fsanitize=undefined -fno-sanitize-recover=all`.

**Numerical tests.** [polygon_algebra.py](scripts/polygon_algebra.py) tests the mass bounds on finite samples. In the exact check one may vary the subdivision or candidate-vector search, but the inequalities and the coverage tests must all pass.

## 5. Independent cross-check (numerical verification, optional)

A second implementation in [recheck.py](scripts/recheck.py) reads [witness.txt.gz](output/witness.txt.gz), the compressed output with `-DPRINT_VECTOR`. It uses the trial vectors, group parameters and mesh dimensions. It ignores the printed bounds and the search. It constructs fresh enclosures of the centers by integer endpoint calculations, recomputes the middle histogram estimate, and uses a disjoint sparse table for maxima. In an interval of consecutive indices, the highest differing bit of the two endpoints identifies a midpoint. The suffix maximum to that midpoint and a prefix maximum from it cover the whole interval. Equal endpoints need just one entry. This provides a check on the indexing in the other implementation. Exact rational constants in (A2) and less intermediate rounding cause small differences from the C++ upper bounds.

The [output](output/recheck.txt) reports 519312 core bins and a maximum upper bound .999877503 against the threshold .9999. It also gives the feedback bounds before multiplication by \(m\). This is a consistency check of the finite part of the proof. It does not test whether the reduction to that finite part was correct. That requires the analytic arguments above.

~~~sh
python3 submission/scripts/recheck.py
# Optional regeneration of the compressed input, comparing the raw strings
g++ -O3 -std=c++17 -DPRINT_VECTOR submission/scripts/chords.cpp -o .tmp/emit
.tmp/emit > .tmp/witness.txt
gzip -dc submission/output/witness.txt.gz | cmp - .tmp/witness.txt
~~~

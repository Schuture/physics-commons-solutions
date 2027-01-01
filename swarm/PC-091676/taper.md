# Ordinary window eigenvalues after changes at either end

**Status: proof.** This result allows a taper to affect an increasing number of solitons, and even allows a field chosen after seeing the entire draw to replace the ends. It controls the **scalar** transmission coefficient giving the usual cut eigenvalues. The key is an estimate of small projected amplitudes in spectral area and angle. At a single prescribed spectral point a filter could deliberately kill a projection.

## 1. End robustness

Use the assumptions of [proof.md](proof.md). At a bounded macroscopic time take an unmodified core interval of length \(\ell\to\infty\), with bounded deterministic Euler endpoints as in [readout.md](readout.md). Put arbitrary pieces of complex field before and after this core. Denote by \(r\) an upper bound on their combined length and \(H\) an upper bound on their integrated squared modulus. Suppose \(r+H=o(\ell)\). The bounds may depend deterministically on the system size. Let \(a_c,a_e\) be the ordinary vacuum-matched transmission coefficients of the core and of the extended cell, respectively.

For any fixed compact probe set inside the open upper half-plane, and for any finite list of circles there,
\[
       \|\log|a_e|-\log|a_c|\|_{L^1}
                  =O_{\Pr}(1+H),                                        \tag{A1}
\]
simultaneously for **all** such extensions. The norm uses area, or normalized angle on any of the specified circles. The estimate means there are events determined by the launch data, of probability arbitrarily close to one, on which a fixed constant times \(1+H\) bounds the error for every allowed extension. In particular there are no independence or spectral regularity hypotheses on the attachments. The length bound can be relaxed to \(r=O(\ell)\) in (A1) itself.

It follows that the differences of integrated smooth or two-circle DOS measurements are \(O_{\Pr}(1+H)\), as is the change of each hard count for components separated from the remaining support by a fixed gap, when the boundary of the counting region lies in this gap and the region stays in a compact subset upstairs. For the latter assertion apply a smooth majorant and minorant differing on a compact off the support. The core has only \(O_{\Pr}(1)\) zeros there by [edges.md](edges.md), §2. The integrated intensity changes by at most \(H\).

For example consider replacing two fixed end segments of total length \(r=o(\ell)\) of a rectangular measurement, leaving the core unchanged. The old energy there is \(O_{\Pr}(1+r)\) by the moment bound in [local-law.md](local-law.md), §6 and Markov. If multiplied by an arbitrary uniformly bounded taper, the new energy satisfies the same bound. Apply (A1) twice, using a sufficiently large multiple of \(1+r\) as deterministic budget. Dividing by the original cell length, this proves consistency with arbitrary such tapers on **every growing window**. Fixed physical taper widths preserve both fluctuation theorems. More generally the integrated error is negligible at any fluctuation scale growing faster than \(1+r\). This says nothing similar about counting unweighted roots down to the real axis. Compare (E2)–(E3) in the edge proof.

## 2. Projected amplitude lemma

At one cut use the finite maximizing signs and unit-determinant matrix \(E\) from (L7)–(L8) of [local-law.md](local-law.md). Let \(T\) be the normalized transfer on either attachment, i.e. \(T=e^{izd}\Phi(d,z)\) for an end piece of length \(d\) and energy at most \(H\). It is entire, contractive in the upper half-plane and unitary on the line. Consider either function
\[
             P=(TE)_{11},\qquad P=(E^{-1}T)_{11}.
\]
At poles ignore the value of the function in integrals. For any fixed \(1\le p<\infty\), on each of the probe regions of §1,
\[
                  \|\log|P|\|_{L^p}=O_{\Pr}(1+H),                       \tag{A2}
\]
uniformly over all \(T\), even without a length bound. The positive part follows at once from \(\|E^{-1}\|=\|E\|\) and the **upper** bound of (P1) in [readout.md](readout.md), by Fubini. We prove the negative part. Only the upper bound of (P1) is needed, so the scalar projection argument there is unnecessary for this proof.

### Approximants and local poles

A threshold \(R\ge1\) will run over a geometric sequence. Declare \(d_i\le bR\) active, with a sufficiently large fixed \(b\), using the marks (L7). Let \(E_{\rm tail}\) denote the normalized finite matrix retaining the other marks unchanged as in §6 of the local proof. Put
\[
 W_R=E E_{\rm tail}^{-1},\quad
 B_R=\prod_{\rm active}\beta_i,\quad
 P_R=(TW_R)_{11}\ \text{or}\ (W_R^{-1}T)_{11},
\]
using the same choice as in \(P\). The only possible poles of \(W_R\) and its inverse upstairs are simple poles at active locations. The matrices \(B_R W_R^{\pm1}\) are rational inner matrices with \(2k\) elementary factors for \(k\) active labels. This is exactly the quotient factorization in §6 there, or apply it to the inverse, using determinant one before scalar multiplication.

We give estimates on a fixed large rectangle \(D\Subset\mathbb H\), enlarged by a small positive margin for submean estimates. It will contain the areas and circles and a horizontal strip segment specified below. For any given large \(\lambda>2\), there is \(r_0>0\), as small as necessary, such that the following events hold for the sequence
\[
        R_j=\lambda^j R_0,\qquad R_0=C_*(1+H),\qquad j\ge0 .
\]
Their joint probability can be made arbitrarily close to one by increasing \(C_*\), independently of \(N,H\). Write \(R=R_j\) and \(\log^+ x=\max(0,\log x)\). All events are independent of the choice of \(T\).

1. \(k\le C_b R\), and on the enlarged rectangle
\(\int\log^+\|W_R\|\,dA\le R^{1/2}\).
2. Apart from a set \(X_R\subset D\) of area and each specified arc length at most \(C e^{-cR}\), for every probe \(z\)
\[
 |P_R(z)-P(z)|\le e^{-4R},\qquad
 \sum_{\substack{i\ {\rm active}\\ |z_i-z|<20 r_0}}G(z,z_i)\le R/\lambda .
                                                                         \tag{A3}
\]
The first bound is uniform in \(T\), with the exceptional set selected using the matrices alone.

Here are details. By (L9), expanding the product for the exponential moment of the active count gives \(\mathbb E\,2^k\le e^{C bR}\), proving the count assertion with exponentially small failure. Similarly for each fixed probe, the exponential moment at parameter \(\theta\in(0,2)\) of the local sum in (A3) is at most
\[
 \exp\!\left[C bR
       \int_{|z-w|<20r_0,\ w\in S}(e^{\theta G(z,w)}-1)\,dA(w)\right].
\]
The integral is \(O(r_0^{2-\theta})\) uniformly. Choose \(r_0\) small enough for exponential Markov at the displayed threshold.

At each fixed probe, except with probability \(Ce^{-c bR}\), \(E_{\rm tail}-I\) has norm at most \(e^{-c' bR}\) for an absolute positive rate for the given compact, by (L13), the Neumann estimate for (L3) and (L8). Explicitly, the tails of the two sums in (L13) and of \(\sum_{d_i>bR}e^{-d_i/2}(|z-\alpha_i|^{-1}+|z-\bar\alpha_i|^{-1})\) have expectations \(O(e^{-bR/2})\) by (L9), and can be required to be at most \(e^{-bR/4}\). The relevant rates can therefore be chosen before specifying the horizontal size of \(D\). By (P1), also \(\|E\|\le e^R\) with exponentially small failure, after adjustment of constants in the tail probability. Since \(\det E_{\rm tail}=1\), the same closeness holds for its inverse. Choose \(b\) large enough to obtain (A3) by multiplication and contraction. Fubini and Markov produce \(X_R\) with the stated measures simultaneously. Include any pole locations in it.

For the integral in item 1, the inner factorization gives \(\log^+\|W_R\|\le\sum_{\rm active}G(z,z_i)\), whose second moment at each fixed probe is \(O((1+R)^2)\) by (L9). Off the exponentially rare event for the tail, \(\log^+\|W_R\|\le\log^+\|E\|+1\). Cauchy–Schwarz and (P1) thus bound its expectation uniformly. Apply Markov, with failure \(O(R^{-1/2})\). All failure bounds are summable over the geometric sequence, with sum arbitrarily small for sufficiently large \(C_*\).


### A local small-value bound

Put \(y=\log^-|P|=\max(0,-\log|P|)\), \(D_R=\{z\in D:y>R\}\), \(B_R^{\rm bad}=D_R\setminus X_R\), and call \(c\in D\) good at scale \(R\) if \(c\notin D_{R/\lambda}\cup X_R\). Fix a good \(c\). On \(|z-c|<20r_0\) the function
\[
                  V(z)=P_R(z)
                  \prod_{\substack{i\ {\rm active}\\|z_i-c|<20r_0}}\beta_i(z)
\]
is holomorphic. Arrange that these disks lie in the enlarged rectangle. By item 1, submean for \(\log^+|V|\) and contraction of \(T\), its log modulus is bounded above by \(C r_0^{-2} R^{1/2}\le R/\lambda\) on the disk of radius \(10r_0\), with \(C_*\) large enough. By (A3) and goodness, \(\log|V(c)|\ge-3R/\lambda\). On \(B_R^{\rm bad}\) in that disk \(\log|V|\le -R+\log 2\).

Here is a useful uniform version of the disk estimate used after (21) in [proof.md](proof.md). For every \(0<r\le r_0\), integer \(m\ge1\), the average of \(|\log|V||^m\) over the disk of radius \(r\) at \(c\) is at most \(C_m(R/\lambda)^m\). The bound also holds for the integral along the part of any prescribed circle inside that disk, divided by \(r\), with \(r_0\) smaller than a tenth of every circle radius. Indeed rescale by \(r\) to the unit disk. Jensen on radius 4, or between 4 and 5, gives at most \(C R/\lambda\) zeros in radius 3. Factor them inside a zero-free circumference of radius between 2 and 3. Harnack bounds the remaining log in absolute value by \(C R/\lambda\) on the unit disk. Each log Blaschke factor is bounded in \(L^m\) there by a constant depending only on \(m\), including on those arcs with rescaled length measure. For the latter, length in any disk of radius \(u\le1\) is \(O(u)\) uniformly, so the singular logarithm has exponentially decreasing tails. Use the triangle inequality in \(L^m\).

Consequently for any such center and radius
\[
 \begin{split}
 |B_R^{\rm bad}\cap D(c,r)|_{\rm area}&\le C_m\lambda^{-m} r^2,\\
 |B_R^{\rm bad}\cap D(c,r)|_{\rm arc}&\le C_m\lambda^{-m} r .
 \end{split}                                                           \tag{A4}
\]
The constants are independent of \(r_0,\lambda,R\). No lower cutoff on the radius is required. In particular we can use this estimate for density points, however small their relevant spatial scales in the probe plane.

### Initialization and iteration

First \(D\) can be chosen so it always contains a good center at scale \(R_0\), uniformly over \(T\), with the center allowed to vary. For this apply the inner factorization to \(h=B_R P_R\) at \(R=R_0\). We have \(|h|\le1\) upstairs and
\[
             \limsup_{Y\to\infty}Y(-\log|h(iY)|)\le H/2+C k .
\]
Indeed \(T_{11}(iY)=1-H_{\rm actual}/(2Y)+o(Y^{-1})\), and its off-diagonals are \(o(Y^{-1/2})\) by the ordered expansion in [delay.md](delay.md), §1. The \(2k\) elementary factors of \(B_R W_R^{\pm1}\) have total first Laurent coefficient of norm at most \(4k\max_S\eta\), and constant coefficient \(I\). The limit is taken separately for each finite example, with only its bound used uniformly. By the positive superharmonic inequality on the half-plane above height \(a>0\), as in the proof of (E4),
\[
               \int_{\mathbb R}-\log |h(u+ia)|\,du
                      \le \pi (H/2+Ck).
\]
For detail, evaluate at \(iY\), use the Poisson density at height \(Y-a\) on that line, multiply by \(Y\) and take Fatou. Integrating over \(1\le a\le2\), the area where \(-\log|h|>R/(2\lambda)\) is bounded by a fixed constant times \(\lambda(1+C_b)\). Include in \(D\) a rectangle with these heights and width larger than twice this bound plus two. Then some point outside \(X_R\) there has \(|P_R|\ge |h|\ge e^{-R/(2\lambda)}\), giving a good center by (A3). The rectangle and its margins can be fixed after choosing \(\lambda,b,C_b\), then \(r_0\) and \(C_*\) are chosen. The estimate of the active count used no rectangle.

For clarity we give the covering argument that promotes one such center to bounds on every small box. Take \(m>p+2\), and then \(\lambda\) sufficiently large, depending on \(m,p\) and numerical geometry constants only. Tile a rectangular \(D\) including the above region and the probes by finitely many squares of side \(s\) between \(r_0/100\) and \(r_0/50\) (adjust the extent slightly outwards inside the margins). If a square contains a good center at step \(j\), it and every neighbor have area of \(D_{R_j}\) at most
\[
              C_m'\lambda^{-m}s^2+C e^{-cR_j}
                    < s^2/4
\]
by (A4), since a disk of radius \(4s\) suffices. Thus each of these squares contains a good center at step \(j+1\), since \(R_{j+1}/\lambda=R_j\) and the exceptional set at step \(j+1\) also has area less than \(s^2/4\). By connectedness after a fixed number \(J\) of steps every square contains such a center at each \(j\ge J\). The choices of the small constants using \(s\) are made by increasing \(C_*\) after the tiling has been fixed.

At each \(j\ge J\), every tile has fraction of \(B_R^{\rm bad}\) at most \(C_m''\lambda^{-m}\) by (A4). Partition each probe circle into arcs of lengths between \(s\) and \(2s\), subdividing equally. A good center in an adjacent square is within \(4s\) of all points of each such arc (use the square containing the arc midpoint). Thus the arc fraction has the same bound. Moreover on *any dyadic subbox* of a tile, or dyadic subarc, the same bound holds whenever it contains at least one good center. This follows by centering (A4) there with radius twice the side or arc length. All these geometric constants can be taken independent of the number and sizes of the tiles.

Set \(\delta=2C_m''\lambda^{-m}<1\), increasing the constant to cover every preceding case. In each tile or arc take the maximal dyadic descendants with fraction of \(B_R^{\rm bad}\) exceeding \(\delta\). By dyadic differentiation they cover that set up to a null set, and they are disjoint up to boundaries. Their parents have fraction at most \(\delta\), so each descendant has fraction at most \(4\delta\). None contains a good center. Summing in area, and separately for each circle in length, gives
\[
            |D_{R_j}|\le 4\delta |D_{R_{j-1}}|+(1+4\delta)C e^{-cR_j}.
\]
Choose \(\lambda\) so \(4\delta\lambda^p<1/2\), possible with our \(m\). Multiplying by \(R_j^p\) and summing the inequality, including the first \(J\) scales by the trivial measure bounds, gives
\(\int y^p\le C R_0^p\).
This is the layer-cake estimate obtained by splitting into \(y\le R_0\) and \(R_j< y\le R_{j+1}\). All events used to get it are independent of \(T\), though the selected centers and exceptional level sets \(D_R\) may depend on \(T\). This proves (A2).

## 3. Return to the scalar spectrum

Let \(E_A,E_B\) denote the two core matrices, \(T_L,T_R\) the two end transfers. With the notation of (D7) of the delay proof, the measured scalar is the 11 entry of
\[
        T_R E_B\operatorname{diag}(B_\delta,e^{2iz\ell}/B_\delta)
                    E_A^{-1}T_L .
\]
The first term has log modulus \(-G_{\rm inc}+\log|P_{\rm right}|+\log|P_{\rm left}|\), with the projections just studied. The second has log modulus at most
\(-2\eta\ell+G_{\rm inc}+\log\|E_A\|+\log\|E_B\|\).
Use (P5) from the readout proof, valid at every growing length by [mesoscopic.md](mesoscopic.md). Include a fixed auxiliary disk of positive area. Outside a set of area and each angular measure \(O_{\Pr}(((1+H)/\ell)^4)\), the second term is exponentially smaller by (A2) with \(p=4\), the norm estimates of (P1), and Chebyshev in the probe variables at a sufficiently small constant times \(\ell\). The exceptional sets can vary with the end pieces. Their measure bound is simultaneous.

The area and angular \(L^2\) norms of \(G_{\rm inc}\) are \(O_{\Pr}(\ell)\) by (P3) and the elementary log-kernel bound. On the auxiliary disk find a point with \(\log|a_e|\ge-C\ell\), using these bounds and the small exceptional area. Its location can vary, with uniform constants on the event under consideration. Since the entire upper bound (13) applies with total length \(\ell+r=O(\ell)\), the disk factorization argument after (21) and its arc version give \(O_{\Pr}(\ell)\) bounds for the same \(L^2\) norms of \(\log|a_e|\). The discarded set costs \(O_{\Pr}((1+H)^2/\ell)\) by Cauchy–Schwarz. Elsewhere the projected errors have integrated absolute size \(O_{\Pr}(1+H)\) by (A2). This proves the comparison with \(-G_{\rm inc}\). The same proof with both attachments empty gives (A1) by subtraction.


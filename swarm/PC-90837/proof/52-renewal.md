# LII. A gap test from the pair amplitudes alone

**Proved.** For the homogeneous ring and either parity put \(b=2S\) and use \(P(d)\) from XXXVII. For every **even** \(D\) with \(2\le D\le n/4\), write
\[
            \eta_D(n)=\sum_{D<d\le n/2,\ d\ {\rm odd}}P(d)^{1/4}.
\]
Then for every \(T>0\)
\[
       e^{-\gamma_n T/2}\le
                  6 b\,\eta_D(n)+4\sqrt b\,D(D/T)^{1/4}.      \tag{LII.1}
\]
In particular for each fixed spin,
\[
 \begin{array}{ll}
 \Delta=0\ \Longrightarrow\
  \eta_D(n)\ge1/(12 b)
     &\text{for all large even }n,\quad
      2\le D\le c_S(n/\log n)^{1/5}\text{ even},\\[2mm]
 P(d)\le C_S d^{-4-\epsilon}\text{ uniformly for some }\epsilon>0
       \ \Longrightarrow\ \Delta>0 .
 \end{array}                                                   \tag{LII.2}
\]
Indeed take \(T=10^5 b^2 D^5\) to make the last term of (LII.1) less than \(1/4\). In the gapless case XXIX gives \(\gamma_n T\le 1/10\) on the indicated range for sufficiently small \(c_S>0\). The decay condition in (LII.2) makes the tail uniformly small for large fixed \(D\). The proof of (LII.1) uses neither the classical comparison nor a doubling seed.

## LII.1 Positive amplitudes with one charge

Work on the strands as in XXI, using down occupations. Normalize the signed singlet \(F\) to have coefficient 1 at the Néel set \(B\) of all strands on odd sites. Use \(A\) for the strands on even sites. Let \(D_t\) be the signed heat shifted by the ground energy and embedded by the two projections as in XXXIX, with the projection itself at time zero. Use \(L_j=|1\rangle\langle0|\) on a strand, with nonnegative coefficient in this basis. For \(i\in A\) and \(j\) arbitrary set
\[
        G_j(t)=D_t L_j F,\qquad r_{ij}(t)=(G_j(t))_{B+i}\ge0 .
\]
By symmetry these entries are \(r_d(t)\) for the displacement \(d=x(j)-x(i)\bmod n\), with \(r_{-d}=r_d\). In particular \(r_d(0)=P(d)\) at odd distance. Site rather than strand insertions on both sides give \(b^2 r_d\) since the site ladders are the sums of the strand moves.

The following composition inequality will be used in this proof.
\[
              \sqrt{r_{ij}(s+t)}\ \le\
              \sum_{k\in A}\sqrt{r_{ik}(s) r_{kj}(t)} .        \tag{LII.3}
\]
In fact \(G_j(t)+z F\) is stable including \(z\). Before evolution \(L_j F+z F\) is stable because
\(F=a+x_j c\) gives
\[
      x_j a+z(a+x_j c)=(x_j+z)\,
                   F\big|_{x_j\mapsto x_j z/(x_j+z)} ,
\]
and the replacement has positive imaginary part at upper arguments by negative imaginary parts of the reciprocals. Apply XIII.1. For any down set \(W\) of size \(|B|+1\), use (XXVIII.2) with \(B\) in place of its smaller set to get
\[
      \sqrt{(G_j(t))_W}\le
              \sum_{k\in W\cap A}\sqrt{F_{W-k}\,r_{kj}(t)} .
\]
The exchange proof applies without unit norms. Multiply by \(\sqrt{D_s(B+i,W)}\) and take the Euclidean norm in \(W\), using the triangle inequality on the right. The squared norm of the \(k\)-term is \(r_{ik}(s)r_{kj}(t)\), proving (LII.3).

Sum with fixed \(i\) over \(j\in A\). The quantity
\[
                   L(t)= b\sum_{d=0,2,\ldots,n-2}\sqrt{r_d(t)}
\]
is submultiplicative in time by translation. By XIII.1 the lowest excitation in the extra-down sector has full spacing \(\gamma_n\), and its positive eigenvector has nonzero overlap with every \(L_j F\) and every projected \(B+i\). Thus \(-2\log L(t)/t\to\gamma_n\) by the finite spectral expansion. Apply submultiplicativity at integer multiples of any \(t>0\) to get
\[
                               L(t)\ge e^{-\gamma_n t/2}.     \tag{LII.4}
\]

## LII.2 Bounds independent of the time and size

At \(1\le d\le n/2\), let \(d'=d\) for odd \(d\) and \(d'=d-1\) for even \(d\). We claim
\[
                r_d(t)^2\le P(d'),\qquad
      \sum_{d=0}^{n-1}(\bar r_d-\bar r_{d+1})^2
                   \le 4/(b^2 T),\qquad
           \bar r_d=T^{-1}\int_0^T r_d(t)\,dt .               \tag{LII.5}
\]

For the first inequality represent \(b^2 r_d(t)\) by a matrix element with the physical Néel bra at time zero, a raising at 0 there, a lowering at \(d\) at time \(t\), and the ground ket, taking absolute values to cancel Marshall signs. Approximate the ground ket by evolution of a second Néel vector for time tending to infinity, dividing by the corresponding overlap without insertions. Use spatial reflection through the bond with midpoint \(d'/2\) and its opposite. The product ends are time-reversed mirrors up to phases as in XXXVIII.1. Cauchy–Schwarz in the ordered expansion, with the two insertions at their own times as in XLIX.3, bounds the square by the product of two normalized elements. The first is \(b^2 P(d')\), since its two opposite ladder moves are at the Néel end. The other has both ladder insertions at time \(t\), at distinct sites. It is bounded by \(b^2\).

Here are details of that last bound for these unequal ends. Work again in the signed basis. Use finite products of nonnegative factors \(1+c|\psi\rangle\langle\psi|\), \(\psi=01+10\), alternating with averages of site permutations as required by XIII.1, absorbing common scalars. Expand the products into identity or pair tensors and the averages into permutations. Join the unaltered bits between factors. Each term consists of disjoint paths and loops with equality of bits on vertical segments or permutations and reversal at the pair tensors. In particular the signs of the bits relative to the local Néel bit must be constant along each component, since pair tensors join opposite sublattices. With both ends Néel the number of choices is one per path and two per loop. Individual ladder marks prescribe a change and fix the incident bits. They cannot increase this number, since a path has its starting bit prescribed and a loop has at most two choices, after which propagation determines every bit. This proves the bound per pair of strands with the same nonnegative expansion weights before and after insertion. Summing and taking the product and long-time limits proves the assertion.

For the gradient bound rotate both physical Néel and singlet as in XXXVIII to the signed all-ones strand bra \(a\) and the signed ground ket. In the resulting nonnegative path probability of XXXVIII.2 let \(Z_j(t)\) denote the diagonal value of \(S^z_j\). Then
\[
           \mathbb E Z_0(0) Z_d(t)=(-1)^d b^2 r_d(t)/4.
\]
Indeed before the common rotation use \(S^x\) for both insertions. Each has ladder coefficient \(1/2\), the first can only raise against the Néel bra at the even site, the other must lower by total charge, and the two Marshall signs multiply to \((-1)^d\). The means are zero by spin reversal. By (XXXVIII.2), for all real \(v_j\),
\[
  \operatorname{Var}\left[\frac1T\int_0^T\sum_j v_j
                      (Z_j(t)+Z_{j+1}(t))\,dt\right]
                         \le T^{-1}\sum_j v_j^2 .
\]
For a definition using only finite matrices use equally spaced time sums as in XXXVIII.2, then take the limit of the second moments. The two-point functions are continuous up to coincident times since these observables commute there. Their ordered integrals give the second derivative of the exponential by the product expansion, bounded by differentiating the field inequality at equality at zero. Now take the covariance with \(Z_0(0)\), of norm at most \(b/2\). Cauchy–Schwarz and duality over \(v\) prove (LII.5).

## LII.3 Summation

Average (LII.4) up to \(T\), using concavity of square root for the upper bound. Take \(l=2D-1\). For distances \(0\le d<l\) the two estimates of (LII.5) give
\[
        \sqrt{\bar r_d}\le P(l)^{1/4}+\sqrt{2/b}\,(l/T)^{1/4},
\]
by telescoping and Cauchy–Schwarz. There are at most \(2D\) even displacements in this part including both directions. Since \(P\) decreases by XXXVII.2 and there are \(D/2\) odd distances between \(D\) and \(l\), \(P(l)^{1/4}\le 2\eta_D(n)/D\). The part at larger distances costs at most \(2b\eta_D(n)\) by the first estimate of (LII.5). Thus
\[
 e^{-\gamma_n T/2}\le
    T^{-1}\int_0^T L(t)\,dt
       \le 6b\eta_D(n)+2\sqrt{2b}\,D(2D/T)^{1/4},
\]
as claimed.

**Numerical.** `diagnostics/renewal.py` checks both inequalities in (LII.5), the two orientations of the reflected insertions, the rotation identity, composition and the summed inequalities. A first implementation used the wrong ladder orientation for odd separation and a low-precision square root of an integer array. The submitted script fixes both. The stronger replacement of (LII.3) by the same formula with the square roots deleted has numerical counterexamples. No step uses it or any bound on the exploratory triplet ratios printed at the end.

**Open estimate.** The rigorous bound (XL.1) falls short of the sufficient decay exponent above. Also, (LII.1) has no dependence on spin parity beyond its inputs. It gives another possible ground-state approach to the missing finite set of spins.


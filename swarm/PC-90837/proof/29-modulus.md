# XXIX. An explicit error bound for the limit at every spin

**Proved.** For the Hamiltonian of the question, with \(b=2S,\ B=(b+1)^2\), at **every** even \(n\ge4\),
\[
          \boxed{|\gamma_n(S)-\Delta(S)|
                   \le 4\cdot 10^{15} B^2\,(\log n)/n .}       \tag{XXIX.1}
\]
This includes either spin parity. A useful feature of the proof is the estimate through **one step backwards** in size, which rules out a late large rise after an initially small spacing. The huge constant here has no practical significance.

## XXIX.1 Concentration at a shorter time

Assume for now
\[
   \delta=\gamma_n\ge 10^{15}B(\log n)/n,\qquad
   x=n\delta/(10^9 B)\ge 10^6\log n .
\]
Thus \(n\ge10^{12}, B\le n\) as in XXVII. Take
\[
     T=800n\log n,\qquad J=\lceil e^x\rceil,\qquad \tau=T/J .
\]
We show that
\[
                          q(n,T)\le e^{-x/2}.                  \tag{XXIX.2}
\]

Here is the adaptation of XXVII, with the errors stated for these scales. The step obeys \(\tau\le 2n^{-8}\), so all locality and norm bounds there continue to hold. The Cauchy radius \(r_0\) has \(r_0^{-1}\le2000 n^2\) for either \(n\) or \(2n\) sites. In (XXVII.3) the first-order and degree-20 errors are bounded respectively by
\[
       2r_0^{-1}\tau/r_0\le e^{-.9x},\qquad
       2r_0^{-1}(\tau/r_0)^{20}\le e^{-19x}.
\]
These follow from \(\log T\le2\log n,\ \log(2000n^2)\le3\log n\). In XXVII.2 we still have \(g=\delta/2\), and \(g t_*/2=n\delta/(480000B)\ge2000x\), with \(n/120\ge 2000x\) as well since \(\delta\le2\). Thus the curvature bound is at most \(e^{-1000x}\), using \(B,g^{-1},t_*\le n\). Including the degree-20 truncation, the ground energy of \(L_{n,\phi}(\tau)\) has oscillation at most \(e^{-18x}\).

For this operator at zero rotation the heat trace normalized by its largest weight at time \(T/2\) is at most \(2\exp(T e^{-.9x})\le3\). Indeed (XXVIII.5) gives the 2 for \(H_n\), and each energy **difference** from the ground changes by at most \(2e^{-.9x}\). At time \(T\) its excess over 1 is therefore at most \(2e^{-T\delta/4}\le e^{-100x}\), by the gap \(g\). At other rotations simply retain the leading weight. This lower-bounds the ratio in (XXVI.4) by \(1-e^{-15x}\), since \(T e^{-18x}\le e^{-16x}\). As \(m=2Jb\le e^{1.01x}\), the last bound in (XXVI.4) is at most \(e^{-2x}\). Hence the left side of (XXVI.5) is at most \(4e^{-2x}\). Returning to the exact logarithms at \(n,2n\) adds at most \(3T e^{-.9x}\), proving (XXIX.2).

## XXIX.2 Comparing insertions

Use the local autocorrelation of XXVIII at
\[
                         r=n/(10^{11}B),\qquad r\delta=x/100 .
\]
We compare all even lengths \(l\in[n,2n]\), and **also** \(l=n-2\) if
\[
                         x\ge10^6 B\log n.                    \tag{XXIX.3}
\]
In this paragraph use the matching matrices of XVII, with an independent index \(J'\to\infty\) at fixed \(T\). Put \(W=\|T_{J'}\|\), and delete one eigenvalue \(\lambda\) with modulus \(W\) to form \(s_l=\sum_{i\ne1}(|\lambda_i|/W)^l\). By XII.1 and (XXIX.2), \(\limsup_{J'} s_n\le e^{q(n,T)}-1\le e^{-x/3}\), and \(s_l\le s_n\) at \(l\ge n\).

For the one backward step under (XXIX.3), put \(a=2\lfloor n/4\rfloor\), \(\alpha=2/(n-a)\le4/n\). Then
\[
     s_{n-2}\le s_n^{1-\alpha}s_a^\alpha,\qquad
     \limsup_{J'}s_a\le e^{q(a,T)}\le e^{BT}.
\]
The first inequality is Hölder's. For the last, cut and reconnect two disjoint rings of length \(a\) into a ring of length \(2a\), changing four bond terms of norm \(\le B/4\). Testing on spectral subspaces as in XXVII bounds the log trace change by \(BT\). Since \(\alpha BT\le3200B\log n\le .0032 x\), we obtain in all the cases indicated
\[
                          \limsup_{J'} s_l\le e^{-x/4}.
\]

In the matching numerator \(\operatorname{tr} B_{J'} T_{J'}^{l-1}\) after division by \(W^l\), the deleted eigenvalue contributes \(\langle v,B_{J'}v\rangle/\lambda\) independently of the even \(l\), where \(v\) is the corresponding unit eigenvector. The absolute sum of the remaining terms is at most
\[
            (\operatorname{tr} B_{J'}^l/W^l)^{1/l}
                             s_l^{1-1/l}.
\]
Indeed apply Hölder in an eigenbasis of \(T_{J'}\), then bound the sum of the absolute \(l\)-th powers of the diagonal entries by the trace of \(B_{J'}^l\) by convexity in its own eigenbasis. The first factor also bounds the modulus of the leading contribution. By the all-site insertion estimate of XVII its limsup is at most \((1+\limsup s_l)^{1/l}<2\). Including the denominator \(1+s_l\) and comparing the ratios at \(l,n\) gives
\[
                |C(l,T;r)-C(n,T;r)|\le 10e^{-x/8}.            \tag{XXIX.4}
\]
All claims here are about the limit of the ratios. We do not require convergence of their individual spectral terms.


## XXIX.3 From the correlation to the spacing

For all these lengths \(b\le l\) and \(T/4\ge50 l\log l\), so \(R_l(T/4)\le2\) by XXVIII. The normalized excess at \(T/2\) is at most \(e^{-T\gamma_l/4}\). As in the proof of (XVII.1),
\[
 |C(l,T;r)-C_0(l;r)|\le 2e^{-T\gamma_l/4}
                                \le .01\, C_0(l;r).
\]
For the relative bound use (XXVIII.3), \(\gamma_l\ge 2/l\) by XIII, \((bl)^2\le4n^3\) and \(T/4-r\ge190n\log n\). Also \(10e^{-x/8}\le .01\, C_0(n;r)\) since \(C_0(n;r)\ge n^{-3}e^{-x/100}\). Combining with (XXIX.4), the ratio \(C_0(l;r)/C_0(n;r)\) lies in \([1/2,2]\). By (XXVIII.3),
\[
    |\gamma_l-\gamma_n|\le\frac{\log 2+\log(4n^3)}r
                          \le 10^{12}B\frac{\log n}{n}.       \tag{XXIX.5}
\]
There is no assumption on \(\gamma_l\) other than the general lower bound from XIII.

At \(l=2n\) this shows that the initial threshold \(10^{15}B\log l/l\) is passed again since \(2(10^{15}-10^{12})\log n\ge10^{15}\log(2n)\). Iterating forward at doublings, summing (XXIX.5) and using the convergence of XXVII gives
\[
       |\gamma_n-\Delta|\le 10^{13}B\frac{\log n}{n}
      \quad\text{if }\gamma_n\ge 10^{15}B\frac{\log n}n.      \tag{XXIX.6}
\]
The convergence also follows along the entire tail by the comparisons to intervening lengths in (XXIX.5).

Finally suppose \(n\) fails this last threshold. If no larger even size passes the higher threshold \(10^{15}B^2(\log l)/l\), then \(\Delta=0\). Otherwise let \(m\) be the first larger even size passing it. Now (XXIX.3) holds with \(m\) in place of \(n\), so (XXIX.5) controls \(m-2\). By minimality,
\[
 \gamma_m\le\gamma_{m-2}+10^{12}B\frac{\log m}{m}
             \le 3\cdot10^{15} B^2\frac{\log m}{m}.
\]
Use (XXIX.6) at \(m\) and monotonicity of \((\log l)/l\) for \(l\ge4\). Both \(\Delta\) and \(\gamma_n\) now lie in \([0,4\cdot10^{15}B^2(\log n)/n]\). This proves (XXIX.1).

**Proved consequence.** There is an algorithm taking \(2S\) and a positive rational tolerance and returning an approximation to \(\Delta(S)\) within the tolerance, with no promise on \(\Delta(S)\). For example take a sufficiently large even power of two for (XXIX.1) to be less than half the tolerance, using \(\log(2^k)\le k\). The finite Hermitian matrix can be approximated by a rational symmetric matrix to any smaller prescribed operator error by approximating its entries (all real in the \(S^z\) basis) to that error divided by the dimension. Use the eigenvalue bound of XXVII. The first two rational-matrix levels can, for example, be bracketed by rational bisection starting at bounds from the row sums. The number of eigenvalues below any rational cut is the negative index of the shifted form, computed by rational elimination. Indeed pivot on any nonzero diagonal, creating one by addition of two vectors at a nonzero off-diagonal entry if necessary. Completing the square splits off a term of that sign, leaving a smaller form, and the count of negative terms in the resulting diagonalization is the maximal dimension of a negative definite subspace by dimension counting. Taking both errors below one eighth the tolerance suffices. This establishes real-number computability. It gives no decision test for equality to zero. The comparison with [G, Theorems 1.1 and 3.1] is that here only these particular rings are covered and there is no infinite-volume uniqueness premise.

The tests of the scalar margins, the Hölder bounds, the cut estimate and the thermal comparison are in `diagnostics/interpolation_checks.py`.


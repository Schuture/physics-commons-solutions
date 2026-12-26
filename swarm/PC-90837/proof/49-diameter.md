# XLIX. Ground-state tests at the diameter and at zero flux

**Proved.** For arbitrary spin and even circumference \(n\), set
\[
    Y_n=\partial_\phi^2 E_0(n;\phi)|_{\phi=0},
     \quad C_n=|\langle\Omega,S^z_0 S^z_{n/2}\Omega\rangle| .
\]
With \(\mu\) as in XLIII and any fixed \(\phi\notin 2\pi\mathbb Z\),
\[
\begin{split}
 -\lim_{n\to\infty} \tfrac2n \log C_n
      &=-\lim_{n\to\infty} \tfrac1n \log Y_n
       =-\lim_{n\to\infty} \tfrac1n\log (E_0(2n)-2E_0(n))\\
      &=-\lim_{n\to\infty} \tfrac1n\log (E_0(n;\phi)-E_0(n;0))
       =\mu .
\end{split}                                                     \tag{XLIX.1}
\]
All four quantities inside logarithms are eventually positive. Every limit is on all even sizes. In particular one can test for the gap by decay on the finite rings, with no loss in exponent. If \(\Delta=0\), for all sufficiently large \(n\), with constants depending on \(S\),
\[
 \begin{split}
 Y_n&\ge c_S n^{-50},\qquad C_n\ge c_S n^{-54},\\
 E_0(n;\phi)-E_0(n;0)&\ge c_S(1-\cos\phi)n^{-62},\\
 E_0(2n)-2E_0(n)&\ge c_S/(n\log\log n).                       \tag{XLIX.2}
 \end{split}
\]
The onset in the fixed-angle assertion may also depend on \(\phi\). These inefficient exponents serve to distinguish polynomial decay from exponential decay. In particular, for each fixed spin at all sufficiently large sizes, \(C_n<n^{-60}\) is equivalent to \(\Delta>0\). This argument gives no small usable size for that test.

## XLIX.1 Winding

In this section take \(T=2n^2\) unless otherwise indicated. Let \(w\) have the symmetric integer distribution of the normalized Fourier coefficients of the trace \(Z(n,T;\phi)\). At \(t=T/2\) and \(T\), for large \(n\),
\[
             R_n(t)-1\le e^{-c n},\qquad
          R_n(t)=Z(n,t;0)e^{t E_0(n)} .
\]
Indeed use (XXVIII.5) at \(50n\log n\) and (XIII.1) for all remaining time. When \(\Delta>0\) this is \(O_S(e^{-c_S n^2})\) by the same proof.

Suppose \(\Delta=0\). By (XII.4) and (XII.2), \(q(n,T)>1/400\) eventually since \(p(n,T/2)=o(1)\). Take \(R=n,\ J=n^{12}\) in XLVII.1, including size \(2n\). Then \(q^J(n,T)>1/500\). By \(\operatorname{tr}K^n\ge\|K^{n/2}\|^2\) we get
\[
  1-\|K^{n/2}\|/\operatorname{tr}K^{n/2}\ge 1-e^{-1/1000}.
\]
Use (XXVI.4) with \(m_b=2bJ\) bits to conclude
\[
                \Pr_J(w\ne0)\ge c_S n^{-48},\qquad
                \Pr_J(w=1)\ge c_S n^{-60}.
\]
For the second inequality the sector trace at any nonzero charge is at most that at 1, by the integer-spin decomposition of \(K\) in XLI.1. Apply XLVII.1 again to get the same lower bounds, with a possible constant change, for the exact law. The log cost of a twist is at least one minus the trace ratio, hence at least \(2(1-\cos\phi)\Pr(w=1)\). It is at most \(T(E_0(n;\phi)-E_0(n;0))+\log R_n(T)\) by keeping the leading term in the twisted trace. This proves the fixed-angle lower bound.

For the energy doubling difference take instead \(t=A n\log\log n\) with large constant \(A\). By (XLII.1), \(p(n,t/2)=o(1),\ p(2n,t)=o(1)\). Hence \(q(n,t)\ge 1/400\) eventually as before. Now
\[
 t(E_0(2n)-2E_0(n))= q(n,t)-2\log R_n(t)+\log R_{2n}(t)
\]
and \(0\le\log R_n(t)\le p(n,t)=o(1)\). This proves the last bound of (XLIX.2). The two energy differences are at most polynomial by the norm bound, completing their parts of (XLIX.1) in the gapless case. For \(\Delta>0\) use XLIII.

When \(\Delta>0\), use the \(l=O_S(\log n)\) of XLVIII.1 at \(T=2n^2\). As \(s_l\le1/4\),
\[
 \frac{2 e^{-nm(T)}}{1+s_n}\le \mathbb E w^2
     \le m_b^2 s_n+O_S(e^{-n^3}) .
\]
The lower estimate is the charge-one bound in XLI. The exact law has mass at most \(s_n\) outside zero by the leading charge-zero term. Above \(|w|=m_b\), use (XLVII.1) with squared charge weight, where the checkerboard sum vanishes identically. Thus
\[
             \log \mathbb E w^2=-n\mu+O_S(\log n)
\]
by \(s_n\le s_l e^{-(n-l)m(T)}\) and XLIII.

## XLIX.2 From winding to curvature

Here \(H',H''\) denote first and second derivatives in the seam angle at zero, both bounded by constants depending only on \(S\). The finite-ring ground energy is twice differentiable near zero by simplicity. For example decompose into the unperturbed ground line and its orthogonal complement and invert the latter block with a convergent Neumann series at spectral parameter near \(E_0\). The resulting scalar equation has derivative one in the spectral parameter at zero angle, up to sign, so the implicit function theorem applies. Expanding to second order in this equation gives, in a fixed energy basis,
\[
                  Y_n=H''_{00}-2\sum_{j>0}
                        |H'_{0j}|^2/(E_j-E_0).
\]
The linear coefficient \(H'_{00}\) is zero by rotation reversing the angle. Differentiation twice in the heat trace gives, with \(g_i=e^{-T(E_i-E_0)}\),
\[
 \mathbb E w^2/T =
  \frac{\sum_i g_i H''_{ii}
     -\sum_{ij}|H'_{ij}|^2(g_i-g_j)/(E_j-E_i)}{\sum_i g_i},
\]
using \(Tg_i\) in the coincident quotient. Indeed the first derivative of the trace is \(-T\operatorname{Tr}(H'e^{-TH})\) by cyclicity, and differentiating the heat between \(i,j\) gives the negative of the indicated divided difference times \(H'_{ij}\) with the common exponential restored, by its convergent power series. Fourier differentiation is justified by XLI.2.

It follows that
\[
          |\mathbb E w^2/T-Y_n|
                 \le C_S(T+n)(R_n(T)-1).
\]
For pairs of excited states use the upper bound \(T(g_i+g_j)\) and sum the squared matrix elements at fixed index by the norm. For ground pairs and the denominator correction use the lower bound \(2/n\) on energy denominators. The error is exponentially small in \(n\) in the gapless case, and in \(n^2\) in the gapped case. This proves the assertions for \(Y_n\), including its upper polynomial bound from the ground formula.

## XLIX.3 Two currents across the ring

It remains to bound \(C_n\) below if \(\Delta=0\). Take infinitesimal rotations around the **first** spin axis, on the bonds starting at \(0\) and \(n/2\). Their first derivatives are denoted \(J_0,J_{n/2}\). By conjugating site spins on the intervening segment, the energy depends on the sum of angles. The mixed derivative of the Hamiltonian is zero. Therefore the same scalar equation gives
\[
        Y_n=-2\Re\int_0^\infty
          \langle J_0\Omega,e^{-r(H-E_0)}J_{n/2}\Omega\rangle\,dr .
\]
Both current expectations vanish. The contribution from \(r\ge n^2\) is at most \(C_S n e^{-2n}\) in modulus by (XIII.1). Each current is up to sign \(S_i^y S_{i+1}^z-S_i^z S_{i+1}^y\). In signed coordinates its entries in absolute value are bounded by \(C_S\) times the sum of the two nonnegative ladder matrices and their transposes at the two endpoints. By positivity of the signed heat and ground vector, each integrand in modulus is bounded by a fixed multiple of
\[
         \max_{x=0,1,\ y=n/2,n/2+1}
        |\langle S_x^+\Omega,e^{-r(H-E_0)}S_y^+\Omega\rangle| ,
\]
where equal signs of the two ladder moves are forced by magnetization, and a simultaneous reversal is allowed by rotations.

Write \(d=y-x\). For odd \(d\), this last correlation is bounded by \(2c_{n,\infty}(d)\). For even \(d\) it is bounded by \(2\sqrt{c_{n,\infty}(d-1)c_{n,\infty}(d+1)}\). To see this, first use the trace with two insertions at times \(0,r\) and total time \(t>r\), normalized by \(Z(n,t)\). Take a reflection in opposite bonds separating \(x,y\), with one bond at the midpoint or, for even \(d\), a half step from the midpoint. In the ordered-integral proof of XXVIII.2 keep the insertion on each side in the corresponding one-side factor at its specified time. Cauchy–Schwarz in the labels and times of the crossing terms gives the two traces with a single insertion and its time-reversed mirror at the **same** time. The expansion can use one common simplex for the crossing events over \([0,t]\), inserting each specified operator in its prescribed position. The two time choices therefore do not split the integrals differently after Cauchy–Schwarz. The mirror of \(S^\pm\) is \(-S^\mp\). By isotropy, the two diagonal traces divided by \(Z\) equal twice the respective absolute spin correlations at the mirror separations. These separations are both \(d\) in the odd case and \(d\pm1\) in the even case. Take \(t\to\infty\) with \(r\) fixed.

All these separations are within two of \(n/2\). Applying (XLVII.5) at most twice and integrating on \([0,n^2]\) now gives
\[
                 |Y_n|\le C_S(n^4 C_n+n e^{-2n}) .
\]
This proves (XLIX.2) and hence (XLIX.1) for \(C_n\) when \(\Delta=0\). For \(\Delta>0\) use XLVIII.2.

**Numerical.** `diagnostics/current_rate.py` tests the separated-current and single-bond curvatures, finite thermal formula, reflection bounds with distinct insertion times, and charge estimates for small checkerboards.


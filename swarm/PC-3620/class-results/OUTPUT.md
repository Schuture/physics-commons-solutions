# A second spectral scale for transfers leaving a belt

**Theorem 43 (proved).** In either 3D problem, \(0<\delta\le1/2,\ Y=\log(2/\delta)\), take \(B\) as in [Theorem 42](TILTED.md) with \(h=10^{-36}\) and no clusters. If there is a gap, every nonzero period of length \(L\) in mid-gap wavelengths satisfies
\[
                 L^{-2}\le 10^{123000}Y^{180}\delta^2(1+B).        \tag{U43}
\]
In particular \(L\ge (2\cdot10^{123000})^{-1/2}Y^{-90}\delta^{-5/6}\) without any assumptions on the medium or the width.

**Theorem 44 (proved).** Use the same conventions and put
\[
       \eta=1/(10^4 Y),\quad h=10^{-36}\eta^2,\quad
                         A=10^5/h=10^{49}Y^2.
\]
Choose any unit vector \(e\) and any line \(\ell\) through zero, independently. Let \(q_z=q\cdot e,\ q^\flat=q-q_z e\), and set
\[
  \begin{split}
     \mathcal E&=\{q: |q|\le3,\ |q_z|>\eta,\ |q^\flat|>\eta\},\quad
              \mathcal D=\{q:\big||q|-2\big|<h\},\\
     Z^2&=\sum_{q\in\mathcal E\setminus\mathcal D}|v_q|^2,\qquad
     W^2=\sum_{q\in\mathcal D,\ \operatorname{dist}(q,\ell)>\sqrt\delta}
                                               |v_q|^2,\\
     B_*&=\sup_{\delta\le r\le1}
         r^{-1/3}\left(\sum_{q\in\mathcal E\cap\mathcal D,\ ||q|-2|\le r}
                                                    |v_q|^2\right)^{1/2}.
  \end{split}
\]
Then
\[
              w\le A^{1400}Y^{150}
                    [\delta^2(1+B_*)+\delta^{3/2} Z W].             \tag{U44}
\]
In particular, with \(Z_1^2=\sum_{q\in\mathcal E}|v_q|^2\) one may replace the bracket by \(\delta^2+\delta^{5/3} Z_1+\delta^{3/2}Z_1 W\). This improves Theorem 32's power restriction on terms outside the slab and tube when \(W\) is small. An example is \(Z_1^2=O(\delta^{2/3}),\ W^2=O(\delta^{1/3})\).

**Theorem 45 (proved).** In either problem let \(2\pi T\) be any period basis in the mid-gap coordinates, and write \(V(x)=P((2\pi T)^{-1}x)\) on this cell. Suppose the profile \(P\) on the unit torus is within root mean square \(K\sqrt\delta\) of a profile \(P_0\) with
\[
             \sum_{|j|\ge J}|(P_0)_j|^2\le D_0 J^{-2/3}
                                    \qquad(J>0).                   \tag{U45}
\]
Then, for all invertible \(T\),
\[
              w\le10^{400000}Y^{4000}\delta^2
                                      (1+\sqrt{D_0}+K)^4 .          \tag{U46}
\]
There is no dependence on singular lengths, cell volume or orientation. As in [APERTURE.md](APERTURE.md), mean squared translation differences of \(P_0\) at \(v\) bounded by \(D_0|v|^{2/3}\) suffice for (U45). Thus the regularity condition of Theorem 37 can be relaxed further.

**Idea.** In momentum space a transfer close to a diameter hardly changes the square of axial momentum. Keep all these transfers in the short iteration of [ESCAPE.md](ESCAPE.md), estimating them on the tested belt by Theorem 42. A transfer that leaves the belt in one step has separated velocities. Measure its output using a spectral weight of the **full matrix** at a larger width \(\rho\). The cost of replacing that output weight by the reference weight can be kept down by taking \(\rho\) proportional to \(\delta W^2\) when that exceeds the trial scale. The estimate on the input still uses the small trial scale. In applying this to linear deformations we choose the belt using a longest direction and the line in \(W\) using a shortest one. A bound on the product of the two longer singular lengths comes from the actual period lattice. All claims through §4 are **proved**.

## 1. Periods

We give the changes to [SKEW.md](SKEW.md) §1, hence to K.1–K.6 of [PERIOD.md](PERIOD.md). For this section only take \(A=10^{41}\) and \(E=\delta^2(1+B)\). As there \(L>1/4\) by K.1, so we need only \(\delta<A^{-1200}\). Use \(t=A^{20} E\) in that argument. It satisfies \(\delta^2<t\le 2 A^{20}\delta^{5/3}<\delta/16\), and the Schur and frame errors are smaller than \(t/2\). The replacement of (G36) is
\[
          \mathcal J n(R_0(H-D_0)R_0)\le A^{360}Y^{120} E.
\]
Use (T58) of TILTED before the comparison with any gap width. The term \(\delta^4 B^2/t\) is at most \(E\), the smooth displacement density costs at most \(10^4\), and the extra offsets are absent from this term. The rest of K.2 uses the same prism parameters as SKEW §1 and is unchanged. In particular the replacement by (K6) costs at most
\[
    4A^{20}t+16A^{360}Y^{120}E+16A^{200}Y^{100}\delta^2
                                                    \le A^{370}Y^{120}E .
\]
The signed estimate for (K6) costs at most \(A^{130}Y^{71}\delta^2\) by K.4–K.5. K.6 gives a coefficient of modulus at least \(.005/(2\pi L)^2\) at a tested period, which proves (U43). In particular this uses neither Theorem 26 nor the propagation estimates.

## 2. Transfers kept in the iteration

Return to the parameters of (U44). Suppose that bound fails and put \(t=w/256\). Since \(w\le4\delta\),
\[
   \delta<4A^{-1400},\quad Y>100,\quad
         \delta^2(1+B_*)+\delta^{3/2} Z W<t\le\delta/64 .
\]
Use the matrices \(H,D,R=(|D|+t)^{-1/2}\), shell and integration \(\mathcal A\) of [ESCAPE §1](ESCAPE.md) with the present \(h,A\) in the **angular** construction, so \(b=h^2/1000,\ l=A^{-12}\). In particular \(\|H v\|\ge4t\|v\|\) by (E33). As there put \(g(p)=(p\cdot e)^2\) and take the cells of \(P_0\) meeting \([.36,.44]\) in \(g\) and of \(P\) meeting \([.2,.6]\). These projection symbols in §§2–3 are unrelated to Theorem 45's profiles. We have (E34),
\[
            \mathcal A\operatorname{tr} P_0\mathbf1_{|D|<t/3}
                                                  \ge10^{-6} t .     \tag{U47}
\]
The proof of that lower bound uses the angular diameter \(2A^{-2}\), \(b,l\) and the same small displacement of radius \(10\delta\).

This time let \(U\) select the entries of \(\mathcal V(s)\) for transfers in \(\mathcal E\setminus\mathcal D\) only. Set \(H_1=H+\delta U,\ X=R(H_1-D)R\). The step size in \(g\) of the transfers in \(H_1\) is at most \(3\eta\). Indeed outside \(\mathcal E\) this is the difference of squares argument in ESCAPE §1, since all shell transfers have length at most 3. For \(q\in\mathcal D\) the two labels \(p,p'\) have \(|p+p'|^2\le4b+4h\), so \(|g(p)-g(p')|\le 2.1\sqrt{4b+4h}<\eta\). Also a diameter transfer in \(\mathcal D\) between cells of \(P\) must lie in \(\mathcal E\) by the two components of \(q=2p-(p+p')\) and \(.19\le g(p)\le.61\). Consequently
\[
              \mathcal A n(P X P)\le
                              A^{380}Y^{121}\delta^2(1+B_*).       \tag{U48}
\]
In fact delete \(\mathcal D\setminus\mathcal E\) before compression and apply (T58) to the retained interaction. Its proof allows this deletion, using C.7 of [CURVED.md](CURVED.md) on the original slow entries, (C3) on the selected fast entries outside \(\mathcal D\), and (T57) on the selected groups inside it. The omitted \(U\) has no entries in \(D\), since it has lengths greater than \(\eta>h\). We used \(\delta^4 B_*^2/t\le\delta^2(1+B_*)\).

## 3. The full output weight

Choose
\[
    \rho=\max(t,\delta W^2/64),\qquad
    R_{H,\rho}=(|H|+\rho)^{-1/2},\qquad R_{D,\rho}=(|D|+\rho)^{-1/2},
       \qquad C=\delta R_{H,\rho}U R .
\]
Thus \(t\le\rho\le\delta/64\). For a matrix \(M\), let \(r_b(M)\) count singular values strictly above \(b\). We show
\[
     \mathcal A r_{.001\sqrt{t/\rho}}(C P)
                 \le A^{350}Y^{125}\delta^2 (1+(\rho/t) Z^2).       \tag{U49}
\]

First write \(J=R_{D,\rho}(H-D)R_{D,\rho}\). We have
\[
                 \mathcal A n(J)\le A^{240}Y^{110}\delta^2 .        \tag{U50}
\]
Use C.7 on slow entries at the trial width \(\rho\). Outside \(\mathcal D\) the remaining fast entries cost at most \(A^{12}Y^6\delta^2\) by (C3). On \(\mathcal D\) outside the tube around \(\ell\), (C3) costs at most \(A^{12}Y^6(\delta^2+\delta^3 W^2/\rho)\le65 A^{12}Y^6\delta^2\). Inside the tube use (P3) of [PRISMS.md](PRISMS.md), with its \(K=1,\ h_0=10^{35}h\) so the same \(A,h\) and angular partition apply. This costs at most \(4A^{200}Y^{100}\delta^2\). The proof P.1–P.7 of (P3) is an estimate on that set of transfers alone. It uses \(\delta<4A^{-1000},\ 2\sqrt\delta<2 A^{-500},\ \delta^2<\rho\le\delta/16\) and no gap hypothesis at \(\rho\). Add by (M8) of [MULTISCALE.md](MULTISCALE.md).

Second, since all the transfers in \(U\) have length \(>h\) and lie outside \(\mathcal D\), the proof of (C3) gives
\[
   \mathcal A\|\delta R_{D,\rho} U R\|_{\rm HS}^2
       \le \mathcal A\|\delta R U R\|_{\rm HS}^2
                                    \le A^{14}Y^6 \delta^2 Z^2 .     \tag{U51}
\]
The first inequality uses a left contraction. For the factor \(Z^2\) in the second, keep just the sum over those transfers in (S7), then (S13),(S15) of [SECTORS.md](SECTORS.md), in the displaced coordinates of M.1.

By the proof of (M9), with all nested projections identity at scale \(\rho\), write
\[
        R_{H,\rho} R_{D,\rho}^{-1}=B_1+B_2,\qquad
         \|B_1\|\le16\sqrt Y,\qquad
         \operatorname{rank} B_2\le1280Y^2 n(J).
\]
This uses the adjoint of the subspace estimate there. Both unweighted matrices have norm below 1, and \(\log(1/\rho)\le2Y\). Multiplication by \(B_2\) costs at most its rank, regardless of the singular-value threshold. For the part with \(B_1\), bound the count by the squared Hilbert–Schmidt norm divided by \(10^{-6}t/\rho\). This proves (U49) by (U50)–(U51).

It remains to verify that this count suffices. As in ESCAPE §3 set \(N=\lceil4Y\rceil\). Then
\[
 \operatorname{tr}P_0\mathbf1_{|D|<t/3}
      \le (N+1)\left[r_{1/16}(P X P)+r_{.001\sqrt{t/\rho}}(C P)\right].
                                                                    \tag{U52}
\]
Indeed perform the same iteration \(f_{j+1}=-T_0 X f_j\) with \(T_0=\mathbf1_{|D|\ge t}(|D|+t)/D\), zero on the remainder. Each step changes \(g\) by at most \(5\eta\), including endpoint cell changes. Hence through step \(N+1\) only \(P\) is reached starting in \(P_0\). If (U52) fails choose a unit \(f_0\) in the subspace on the left such that each \(f_j\), \(0\le j\le N\), avoids the right singular subspaces in those two counts, using at most the stated number of linear conditions. Then \(\|f_j\|\le8^{-j}\) and for \(v=R\sum_{j=0}^N f_j\),
\[
       \|v\|\ge\sqrt{3/(4t)},\qquad
          \|H_1 v\|<\sqrt t,\qquad
          \|\delta R_{H,\rho} Uv\|< .002\sqrt{t/\rho} .
\]
The first two inequalities are exactly the low component and telescoping estimates of ESCAPE §3. The last sums a geometric series. But \(\|H^{-1}\|\le1/(4t)\), and
\[
 \|H^{-1} R_{H,\rho}^{-1}\|
         \le \sup_{x\ge4t}\frac{\sqrt{x+\rho}}x\le\frac{\sqrt\rho}t .
\]
Using \(Hv=H_1 v-\delta U v\) gives \(\|v\|<(.25+.002)/\sqrt t\), a contradiction. This proves (U52).

Combine (U47)–(U49) and (U52), using \(r_{1/16}\le256 n\) and \(N+1\le6Y\). The result is
\[
          t\le A^{400}Y^{130}\delta^2(1+B_*+(\rho/t)Z^2).
\]
Here \(\delta^2(\rho/t)Z^2\le\delta^2+\delta^3 W^2 Z^2/(64t)
\le\delta^2+\delta^{3/2}Z W\), proving (U44) by contradiction.

## 4. Linear deformations

Let \(m\le m_2\le M\) be the singular values of the period basis \(T\) in wavelengths, \(L\) the shortest lattice length in wavelengths and \(C_0=1+\sqrt{D_0}+K\). For \(q=T^{-\mathsf T}j\), \(|j|\ge m|q|\), and the actual root mean square on \(|j|\ge J\) is at most \(\sqrt{D_0} J^{-1/3}+K\sqrt\delta\) by (U45). The sufficient translation condition in the statement follows by the Parseval average on the sphere of radius \(1/J\) in SKEW §2. If \(m\ge\delta^{-1}\), the entire root mean square in the annulus of Theorem 42 at \(h=1/4\) is at most \(C_0\delta^{1/3}\), so (T42) proves (U46).

Now let \(m<\delta^{-1}\). In (U43) we have \(1+B\le 2C_0(\delta m)^{-1/3}\). Put \(C= 2\cdot10^{123000}Y^{180}C_0\). By (U43) and the ball of radius \(L/2\) in the torus,
\[
 \begin{split}
    (\delta L)^{-2}&\le C(\delta m)^{-1/3},\\
       M m_2&\ge\pi L^3/(6m)\ge
        \tfrac12\delta^{-2}C^{-3/2}(\delta m)^{-1/2}
                              \ge\tfrac12\delta^{-2} C^{-3/2}.       \tag{U53}
 \end{split}
\]
We use only the final bound.

Choose \(e\) a left singular vector for \(M\) in Theorem 44, and \(\ell\) along a left singular vector for \(m\) from the same singular basis. We have
\[
            |q\cdot e|\le |j|/M,\qquad
            \operatorname{dist}(q,\ell)\le |j|/m_2 .
\]
It follows that for \(a=\sqrt{D_0}(M\eta)^{-1/3},\ b=\sqrt{D_0}(m_2\sqrt\delta)^{-1/3}\),
\[
    Z\le Z_1\le\min(1,a+K\sqrt\delta),\qquad
                W\le\min(1,b+K\sqrt\delta).
\]
Since \(M^2\ge M m_2\), (U53) gives
\[
   Z_1\le 2\sqrt{D_0}\,\eta^{-1/3}C^{1/4}\delta^{1/3}
                      +K\sqrt\delta,\qquad
   Z W\le a b+2K\sqrt\delta
                 \le(2D_0\eta^{-1/3} C^{1/2}+2K)\sqrt\delta .
\]
For the product use that each clipped factor is bounded by 1 and increases by at most \(K\sqrt\delta\) upon adding that amount to its argument. Substitute in (U44), with \(A^{1400}Y^{150}=10^{68600}Y^{2950}\), giving (U46) with room in all exponents. This avoids any identification of the least singular length with an actual lattice period.

## 5. Checks and scope

**Numerical.** In output_weight.py the tests cover the comparison of the two weights and singular counts at different thresholds, the iteration with \(\rho/t\) from 1 to 1000, and the volume and product estimates. To test the inverse step without presuming an actual gap, the code projects onto eigenvectors with \(|H|\ge4t\). In the sampled iterations the fraction of the norm in this projection was below \(7\cdot10^{-6}\). The period and geometry estimates use also the tests of SKEW, TILTED, PRISMS and ESCAPE.

**Limitations.** The product in (U44) can lose a power for profiles with both many long transfers out of the belt and substantial power at length 2 outside the selected tube. The proof of (U46) gives a sufficient condition on squared tails. It does not imply that exponent \(2/3\) is necessary.

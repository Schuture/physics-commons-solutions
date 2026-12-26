# A product condition and scale-independent bounds for interfaces

**Theorem 24 (proved).** Use the 3D normalization of [NOTES.md](NOTES.md), for either equation. Write \(0<\delta\le1/2,\ 0<h\le1/4,\ A=10^5/h,\ Y=\log(2/\delta)\). Put
\[
       S=\sum_{0<|q|<h}\frac{|v_q|^2}{\max(|q|,\delta^2)},\qquad
       Z^2=\sum_{||q|-2|<h}|v_q|^2 .
\]
Then
\[
              w\le A^{200} Y^{100}\delta^2
                   \left(1+Z\sqrt{\min(S,1/\delta)}\right).        \tag{D24}
\]
In fact we can use the partition of the annulus in [CURVED.md](CURVED.md), with \(Z^2\) the remaining power and the term \(B_0\) there added inside the parentheses. Thus the two powers can trade off at every scale. No pointwise bounds are required for the individual frequency pieces. A quantitative consequence for arbitrary dilations of bounded-variation profiles is proved in D.6.

**Idea.** Work with exact spectral subspaces of the angular blocks of Theorem 11. The free kinetic energy of a state in a narrow spectral interval can be spread out. We estimate the *first absolute moment* of this spread. A cancellation of signs allows us to measure the part of the perturbation connecting two radial shells by averaging on the **larger** scale, even if the cutoff of the smaller shell varies very rapidly. We discard the subspace where this moment is too large. For the backscattering interaction between the remaining states, average on the **smaller** scale and use the moment bound at the other end. Optimizing the threshold gives the product. All assertions in D.1–D.6 are **proved**.

## D.1. Setup and one-parameter estimates

We can assume \(S\le1/\delta\), the other case following from (C1). Suppose the asserted bound fails. Use C.1, its partition and its \(t=w/64,\ r=10\delta,\ b=h^2/1000\). In particular \(\delta<4A^{-200},\ \delta^2<t\le\delta/16,\ Y>100\). We keep the large displacement \(s\) and the partition fixed in this proof. Only the integral
\[
         \mathcal I=\int_{\mathcal B}dk\ r^{-3}\int_{|y|\le r}dy
\]
is needed until the end. We use \(p\in k+\Gamma^*\) with \(\big||p|^2-1\big|\le b\), frame components as in C.1, and absorb the mean into the diagonal
\[
 f_p^0=|p+s|^2-1-\delta v_0,\quad f_p(y)=f_p^0+2(p+s)\cdot y,\quad
 F=\operatorname{diag}(f_p(y)),\quad D=F-\delta T.
\]
Here \(D\) is exactly the reference of C.1, \(T\) the nonconstant compression within cells. It is fixed in \(y\), has norm at most 2 and has only transfers \(0<|q|<h\), since the angular and radial diameters give this. The Maxwell frame changes are also fixed in \(y\). We have \(|f_p-f_p^0|\le 21\delta,\ |f_p|\le1/10\). Put \(E_u=\mathbf1_{|D|\le u}\) for \(t\le u\le 2\delta\).

Here are two forms of (S2) of [SECTORS.md](SECTORS.md). In one cell, on lines \(y=y_\perp+x n\) parallel to its central direction \(n\), we have
\[
         \left\|\int E_u\,dx\right\|\le2u ,                         \tag{D25}
\]
with integration over any part of the line. The velocity is at least 1 and the pencil affine. Also on such an interval of length \(\le2r\), if a diagonal projection \(P(x)\) assigns one interval to each label (possibly empty),
\[
        \left\|\int P(x) E_u P(x)\,dx\right\|\le 10^3 u Y^2 .          \tag{D26}
\]
Indeed subdivide the interval dyadically until pieces have length \(\le u\), in at most \(4Y\) levels. For each label use maximal dyadic intervals contained in its assigned interval down to that depth, then at most two incomplete end pieces in the last level. There are at most two full pieces per level for each label, since any full sibling pair would be joined. For a fixed vector \(v\), express \(P(x)v\) using these pieces. For full pieces at any one level, integration of the squared norm after \(E_u\) costs at most \(4u\|v\|^2\) by (D25) separately on the disjoint dyadic intervals and the multiplicity two for each coordinate. For incomplete pieces use \(\|E_u\|\le1\), costing at most \(2u\|v\|^2\). The triangle inequality in the integrated square norm proves (D26). Endpoint ties do not affect integration. The estimate holds also if some labels are permanently excluded.

For a fixed projection \(P^0_J\) on labels \(J/2<|f_p^0|\le J,\ J>256\delta\),
\[
       \left\| r^{-3}\int_{|y|\le r} P^0_J E_u P^0_J\,dy\right\|
                          \le 10^4 u\delta/J^2.                    \tag{D27}
\]
This is the expansion of S.3. For clarity, on an eigenvector of eigenvalue \(\lambda\) with \(|\lambda|\le u\), replace its component at \(p\) by
\[
     \frac{\delta}{f_p^0}\sum_{j\ge0}
             \left(\frac{\lambda-2(p+s)\cdot y}{f_p^0}\right)^j
                                                      (T v)_p .
\]
As a sum of fixed matrices applied to the vector, times scalars of modulus \(\le1\) in \(\lambda/u,y_i/r\), the sum of operator norms is at most
\( (4\delta/J)\sum_{j\ge0}(184\delta/J)^j\le16\delta/J\).
Apply (D25) after dropping the scalar contractions, in the square root of the sum of squares over eigenvectors and the integral over \(y\), as in (S5). The one-coordinate integral costs \(2u\), the transverse and normalization factor at most \(\pi/r\). This proves (D27), also for subsets of these fixed labels.

## D.2. A shell convention

For each \(u\), take dyadic labels \(L=u,2u,4u,\ldots\) up to the first one at least 1. The first label \(L_0\ge256\delta\) will separate moving and fixed shells. Partition the modes as follows.

* If \(|f_p^0|>L_0\), assign the dyadic label by \(L/2<|f_p^0|\le L\) and the sign of \(f_p^0\). These are fixed.
* On the remaining modes assign the label by \(L/2<|f_p(y)|\le L\) and the sign of \(f_p(y)\), using the bottom label also below \(u/2\) and the label \(L_0\) also above \(L_0\). Use positive sign for zero.

Denote the resulting projections by \(P_i\), their radii by \(L_i\) and their signs by \(\epsilon_i\), ordering by increasing radius with ties arbitrary. There are at most \(10Y\) projections. The same convention will be used at other spectral widths, with their own \(u\). For all labels in \(P_i\),
\[
 |f_p(y)|\le2L_i,\qquad |f_p(y)|\ge L_i/3\ \text{if }L_i>u,
                    \qquad \operatorname{sgn}(f_p(y))=\epsilon_i.   \tag{D28}
\]
The statements include fixed shells by \(|f_p-f_p^0|\le21\delta\). In a moving shell the projection on each label along any line is an interval, since the uppermost moving shell is cut by a fixed condition on \(f_p^0\). Also shell membership anywhere in a cube of side \(\le L_i\) in \(y\) implies \(|f_p(y_c)|\le10L_i\) at its centre \(y_c\).

We record a volume estimate for these enlarged sets. At fixed \(s,y_c\) the function \(f_p(y_c)\) is \(|p+s+y_c|^2-1-\delta v_0-|y_c|^2\). For \(L,J\ge t\) and a transfer \(q=p-p'\ne0\), the conditions \(|f_p(y_c)|\le10L,\ |f_{p'}(y_c)|\le10J\) cost volume at most
\[
             10^5 L J/\max(|q|,\delta^2)                            \tag{D29}
\]
in \(p\), restricted to kept labels and centres within \(2r\) of 0. Indeed (S7) gives \(200\pi LJ/|q|\) by the same two squared radii, and the thinner shell alone costs at most \(10^3\min(L,J)\) by radial integration on the kept set. The same applies at centre zero to fixed shells. In particular, for any fixed compression of Fourier entries to these enlarged sets, the integrated squared Hilbert–Schmidt norm in \(k\) is bounded by \(2\cdot10^5 L J\) times the sum of squared coefficients divided by \(\max(|q|,\delta^2)\). This follows by unfolding, since each pair of modes costs at most twice its squared coefficient. It is valid even if the set of kept labels or cells being summed over depends on \(k\).

## D.3. Integrated detuning and removal of a small subspace

A key estimate, with \(L=L_i,\ J=L_j\le L\), is
\[
               \mathcal I\|P_i T P_j E_u\|_{\rm HS}^2
                         \le A^{10}Y^2 u L S.                       \tag{D30}
\]
When \(L\le L_0\), cover the \(y\)-ball by disjoint cubes of common side \(d=\min(L,r)/10\), up to boundaries, using at most \((5r/d)^3\) of them. A containing cube may extend outside the ball, and integrations can always be restricted to the ball. In a cube freeze enlarged input and output sets at its centre using \(|f^0_p+2(p+s)\cdot y_c|\le10L\) on **both** sets. Let \(T_*\) denote this restriction. For this cube \(\|P_i T P_j E_u\|_{\rm HS}\le\|T_* P_j E_u\|_{\rm HS}\). Within each cell integrate along its own central direction and use (D26) on each line for \(P_j\), then use transverse area \(\le4d^2\). We get at most \(4\cdot10^3 uY^2 d^2\|T_*\|_{\rm HS}^2\) before normalization. One adds squared norms over cells, with no factor for their number. By (D29) the integral of \(\|T_*\|_{\rm HS}^2\) in \(k\) costs \(2\cdot10^5 L^2 S\). Summing cubes and normalizing gives (D30), since \(L/d\le 520\). This is the step where the averaging length is comparable to the larger radius.

If \(L>L_0\) and \(J\le L_0\), use the same argument with cubes of side \(r/10\), but enlarge the input set to radius \(10 L_0\) at the centre, the output to \(10L\). This costs \(2\cdot10^5 L L_0 S\) in (D29), and \(L_0/r<52\). If both are fixed use (D27) and (D29) with the original \(L,J\). The integral then costs at most \(2\cdot10^9 u L S\delta/J\). This finishes (D30).

Let \(E\) be any subprojection of \(E_u\) and \(m\) its rank. Write \(Q_E={\rm tr}\,E|F|E\), with everything here pointwise. We have
\[
     Q_E\le 3u m+10^4 Y\delta^2
                 \sum_{j\le i} L_i^{-1}\|P_i T P_j E_u\|_{\rm HS}^2 .  \tag{D31}
\]
Indeed take the real trace against \(E\) in \(|F|=(\operatorname{sgn} F)(D+\delta T)\). The first term costs \(u m\) by \(\|DE\|\le u\). The second is at most
\[
       2\delta \sum_{j\le i}\|P_i E\|_{\rm HS}\|P_i T P_j E_u\|_{\rm HS}
\]
by exchanging the two ends of a pair using Hermitian symmetry. In fact opposite signs cancel in the real trace. The sum of \(L_i\|P_i E\|_{\rm HS}^2\) is at most \(3Q_E+u m\) by (D28). For each pair use \(2ab\le a^2/(100Y)+100Y b^2\) with \(a=\sqrt{L_i}\|P_i E\|_{\rm HS}\). Each \(i\) occurs at most \(10Y\) times, so the \(Q_E\) term can be absorbed. This proves (D31).

For \(K\ge1\), in **any** spectral layer inside \(E_u\), take the compression of \(|F|\) to that layer. Let \(E_b\) project to its eigenvalues above \(10K u\), and \(E_g\) to the rest within that layer. These additional projections need not commute with \(D\). Apply (D31) to \(E_b\) and use (D30). This gives
\[
    \mathcal I\operatorname{rank}E_b\le A^{15}Y^5\delta^2 S/K,
         \qquad
    \|P_i E_g\|^2\le \min(1,30K u/L_i) .                            \tag{D32}
\]
The latter follows from (D28) on every vector of the remaining space. In the rank estimate the term \(3u m\) is absorbed by the cutoff \(10K u\) before integration. Thus the estimate still vanishes if \(S=0\).

## D.4. Backscattering

Let \(U\) consist of the entries of \(\mathcal V(s)\) corresponding to the transfers in the exceptional part of the annulus, of squared mass \(Z^2\). Every one of these entries crosses cells, and \(|q|\ge1\). Split the weights \(R=(|D|+t)^{-1/2}\) at \(|D|=\delta\) into \(R_l,R_h\) as in (S5). The high terms have integrated squared Hilbert–Schmidt cost at most \(A^{12}Y^6\delta^2\) with the factor \(\delta\), by (S13) and the radial sum in S.5, also at the displacement \(s\) by C.1. We show
\[
       \mathcal I n(\delta R_l U R_l)
            \le A^{25}Y^{15}\delta^2\left(S/K+K Z^2\right),          \tag{D33}
\]
where \(n(X)=\sum\min(1,\sigma_j(X)^2)\) and \(K\ge1\) is arbitrary.

Split the low space dyadically in \(|D|\), bottom \(\le t\), then \((u/2,u]\) for \(u=2t,4t,\ldots\) up to the first \(u\ge\delta\), intersecting the last layer with \(|D|\le\delta\). In each of these at most \(4Y\) layers use (D32), writing \(G_u=E_g\). Inserting the sum of the \(G_u\) on both sides immediately next to \(U\) costs at most twice the sum of the bad ranks by (M8). For the remaining term take the squared Hilbert–Schmidt norm. The outer weights have norm at most \(\sqrt{2/u}\) on each layer, and we can add squared norms over layer pairs, by orthogonality on the outside. Thus it suffices to prove
\[
                \mathcal I\|G_u U G_v\|_{\rm HS}^2
                            \le A^{15} Y^6 K u v Z^2 .              \tag{D34}
\]
For each of \(G_u,G_v\) use its own signed shells from D.2 denoted by \(P_i,P'_j\) with radii \(L,J\) respectively. Consider \(G_u P_i U P'_j G_v\), and take \(L\le J\) without loss (take the adjoint and reverse the transfers if necessary). Its squared norm is bounded by
\[
                (30K v/J)\|E_u P_i U P'_j\|_{\rm HS}^2              \tag{D35}
\]
by (D32). Now cover by cubes of side \(d=\min(L,r)/10\) if \(L\le L_0\) in the first shell system. For a cube, enlarge the two sets at its centre to radii \(10L,10J\) respectively, fixing \(U_*\) between these sets. The norm in (D35) is at most \(\|E_u P_i U_*\|_{\rm HS}\) since we can drop the column projection. Apply (D26) in each row cell and (D29) with these two radii, exactly as in (D30). We obtain
\[
             \mathcal I\|E_u P_i U P'_j\|_{\rm HS}^2
                                \le A^{10}Y^2 u J Z^2 .
\]
Here the averaging length is comparable to the **smaller** radius, and \(LJ/d\le520 J\). If \(L>L_0\), the row shell is fixed. Enlarge the column set to \(|f_p^0|\le10J\) (even a moving shell at the second end satisfies this since \(J\ge L>256\delta\)). Apply (D27) to the row projection, which gives the same bound using \(u\delta L J/L^2\le u J\). In both arguments the row-cell estimate is added over cells, independently of the number of column cells.

Multiplication by the factor in (D35) cancels \(J\). Using the triangle inequality and squaring over at most \(100Y^2\) shell pairs gives (D34), and hence (D33). No norm bound for convolution by just the selected Fourier coefficients is needed.

## D.5. Optimization

Use \(K=\max(1,\sqrt{S}/Z)\) when \(Z>0\), so that \(S/K+KZ^2\le2(1+Z\sqrt S)\). If \(Z=0\) omit the term entirely. In (C2) separate the omitted low-low part just estimated from the other terms of (C3), using the rank plus squared-norm bound (M8). For the fast transfers in the sets \(B_j\) use the trace bound there. For the fast transfers away from the annulus use just the term independent of \(Z_0\) from (C3), i.e. make the selection outside the annulus in S.5. The additional high terms involving \(U\) were estimated before (D33). The slow part after averaging in the large displacement and the rotation costs at most \(A^{60}Y^{80}\delta^2\) by C.7. All bounds of this file are uniform in both of those parameters. Thus, by (M8), or (P2) of [PRISMS.md](PRISMS.md) for summing fewer than ten terms,
\[
               t/100\le A^{70}Y^{85}\delta^2(1+B_0+Z\sqrt S).
\]
This contradicts failure of the asserted bound since \(w=64t\). This proves Theorem 24.

## D.6. Dilations of profiles with interfaces

Take a cubic cell of side \(L>0\) mid-gap wavelengths, so \(V(x)=P(x/(2\pi L))\) for a unit-periodic profile \(P\) in three variables and the reciprocal labels are \(m/L,\ m\in\mathbb Z^3\). The profile may depend on \(\delta\). Suppose its total variation on the unit torus is at most \(D_0\), i.e.
\[
       \sup_{\Phi}\int_{[0,1]^3}P\,\operatorname{div}\Phi\le D_0
\]
over smooth periodic real vector fields bounded in length by one. Then (D24) gives
\[
                         w\le A^{200}Y^{100}\delta^2
                                      (1+\sqrt{2 D_0}) .           \tag{D36}
\]
One may take \(h=1/4\). In particular unions of domains with smooth interfaces of bounded total area and uniformly bounded piecewise constant values are covered, by integration of the divergence against each value. No lower bound on feature sizes, bound on the number of domains, or curvature assumption is made in (D36).

Indeed \(S\le L\) by Parseval. For a unit vector \(e\) and \(b'>0\),
\[
 \int |P(\cdot+b'e)-P|^2 \le 2\int|P(\cdot+b'e)-P|\le 2 b' D_0.
\]
For the second inequality test the difference against a smooth scalar function of modulus at most 1 and integrate its directional derivative on the segment after changing variables. The supremum over those tests gives the absolute integral, since the sign of the difference can be approximated in squared mean by its smooth nonnegative-kernel mollifications of modulus at most 1. This convergence follows first on trigonometric polynomials, then in squared mean by contraction and Fourier approximation. Now take \(b'=1/(2\pi L)\) and average over \(e\) on the sphere. The Fourier multiplier on squared coefficients is \(2(1-\sin(|m|/L)/(|m|/L))\) with value zero at \(m=0\), by the height integral. On the annulus it is at least \(2(1-1/1.75)>1/2\). Hence \(Z^2\le2D_0/L\), as required. The same proof works with the displayed translation inequality as hypothesis. In particular it allows a squared-mean modulus of translation of order \(\sqrt{b'}\).

More generally, for a cell basis \(2\pi L P_0\) in the normalized variables and an invertible matrix \(P_0\), use \(P((2\pi L P_0)^{-1}x)\) instead. Then \(S\le L\|P_0\|\), since reciprocal lengths are \(|P_0^{-\mathsf T}m|/L\). The same physical translation uses the vector \(P_0^{-1}e/(2\pi L)\) on the unit torus, giving \(Z^2\le 2D_0\|P_0^{-1}\|/L\). One can replace \(D_0\) in (D36) by \(D_0\|P_0\|\|P_0^{-1}\|\). The general product bound itself has no dependence on cell shape.

## D.7. Tests and limits

**Numerical.** In detuning_matrix.py the moving-interval average is compared to (D26), the ordinary average to generalized eigenvalue crossings, and the moment identity, shell bounds, rank discard and ordered two-ended estimate are tested in matrices of sizes 11 and 15. The last tests use stricter cutoffs in (D32) with multipliers 2 and 12 in place of \(10K\). The largest observed ratio in the good-shell bound before its numerical factor was below 1.34. The first moment identity held to absolute error below \(10^{-16}\).

In detuning_volume.py a pair of clusters near opposite momenta uses a transfer of length 2 and transverse slow transfers at three multiples of a small frequency. The columns in the output report integrated rank before the cutoff divided by \(u\), first moment divided by \(u(u+\delta^2 S)\), excess over twice \(u\) per state divided by \(u\delta^2S\), bad rank divided by \(\delta^2S/B\) and the remaining mixed squared norm divided by \(u^2 B Z^2\), where \(B\) is the cutoff multiplier. The first grids gave zero in the last column. At slow spacing .095 with \(B=32\) it was .0151 for scalar and .0299 for Maxwell. The tests include the shell bound and Fourier power of a ball of radius .22 times the cell side for sides 3 to 48 wavelengths. They use ordinary finite quadrature, and the constants in the proofs are much looser. The estimates inherited from Theorem 11 use the tests documented there.

**Limit.** A periodic reference cell can contain both a dilation of a long-wave profile and an independently superimposed short-wave grating system. Its total variation on the unit torus may grow without bound. The power product in (D24) can also grow, even with a bounded normalized amplitude. This result does not give the general square law.

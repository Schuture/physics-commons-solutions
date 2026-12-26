# An arbitrary axial low part with diffuse backscattering

**Theorem 25 (proved).** In both 3D problems use the mid-gap variables of [NOTES.md](NOTES.md), and take
\[
 0<\delta\le 1/2,\quad 0<\alpha\le10^{-3},\quad
 h=10^{-12}\alpha^2,\quad A=10^5/h,\quad B=A^{100000},\quad
 Y=\log(2/\delta),\quad d_*=10^{90}\sqrt\delta\,Y.
\]
Choose an axis parallel to a reciprocal vector. Suppose only that the modes with \(|q|<2h\) are axial. In particular there is **no further bandwidth restriction** on the low part. Write \(q=(\mathbf Q,q_z),\ Q=|\mathbf Q|\) as in Theorem 4. Put
\[
 \mathcal C=\sup_{d_*\le d\le .1}\frac{1}{\sqrt d}
     \sum_{\substack{\big||q|-2\big|<2h,\ |4-Q^2|\le d^2,\ |q_z|\le d}}
                                                    |v_q|^2
\]
with the empty supremum taken as zero. Then
\[
 \boxed{\displaystyle
    w\le B^{1500} Y^{120}\delta^2 (1+\mathcal C^{2/3}).}            \tag{N1}
\]
In particular this yields a square upper bound up to logs whenever power in these regions is \(O(\sqrt d)\), including power spread with the area measure of the sphere of radius 2 down to these scales. For arbitrary fast harmonics we obtain \(w\le 2 B^{1500}Y^{120}\delta^{11/6}\), since \(\mathcal C\le d_*^{-1/2}\) when the range is nonempty. The latter exponent is sharp up to logs for the intermediate count, by the axial trap of Theorem 21. We do not infer sharpness for widths from this.

**Strategy.** Work in the cylinder of Theorem 4. In a narrow range of transverse transfers just short of length two, the critical axial momenta have scale \(d\). Compare the axial operator there to one filtered at a small multiple of \(d/Y\). For the part removed by this filter, same-sign interactions can be written as a commutator up to an error, and opposite-sign interactions admit spectral averaging. This gives a first-moment estimate as in Theorem 24. After a rank discard the cost of the remaining fast interaction only grows as the **square root** of the moment cutoff, because we integrate both transverse variables in the axial eigenbases and split the circle density near tangency. This is what gives the power \(1/2\) of \(d\) in the condition.

Statements in N.1–N.7 are **proved**. Letter references F, L, A, T, D24–D36 are to [CONES.md](CONES.md), [LAYERED.md](LAYERED.md), [AXIAL.md](AXIAL.md), [TRAP.md](TRAP.md), [DETUNING.md](DETUNING.md) respectively. The count \(n(X)=\sum\min(1,\sigma_j(X)^2)\) and its elementary properties are (M8) of [MULTISCALE.md](MULTISCALE.md). We will use \(n(\sum_{j=1}^m X_j)\le m\sum_j n(X_j)\), immediate by splitting off rank and using Cauchy–Schwarz on the squared norm.

## N.1. Reduction and axial operators

Suppose (N1) fails, so \(\delta<4B^{-1500},\ Y>100,\ d_*<h/100\). Put \(t=w/256\), so
\[
             B^{1499}Y^{120}\delta^2<t\le\delta/64 .
\]
Use F.1 through (F4), with the following harmless choice of the low cutoff on the occupied axial frequencies. At length \(v\) use
\[
              m_h(v)=2(1-v/(2h))_+-(1-v/h)_+ .
\]
Write \(U\) for this low part. Then \(\|U\|_\infty\le 3\). Indeed start with the axial conditional average as in L.1. Triangular cutoffs \((1-|j|/R)_+\) on integer harmonics are contractions. For integer \(R\) use the nonnegative normalized kernel from A.1, and between two consecutive positive integers interpolate linearly in \(1/R\) (for \(R\le1\) take the mean). As before \(U\) agrees with all frequencies below \(h\) and vanishes at and beyond \(2h\). In F.1 the remainder \(V_m\) is still bounded by \(B\), by subtraction and the bounds in F.2. The estimate (F3) uses only Fourier entries for the split and the block weights are unchanged. For (F7) use the very-low cutoff there and the annulus decompositions directly on \(U\), with its just proved bound. Thus (F5) holds as in A.1 for all angular pieces of centre height \(\ge.01\) in absolute value. Call the sum of the other pieces \(W\). As in (A3),
\[
 \|W\|_\infty\le A^2 B,\quad |\widehat W(q)|\le|v_q|,\qquad
 \big||q|-2\big|<2h,\quad |q_z|\le .03,\quad |4-Q^2|<.002,\quad Q>1.99
                                                                  \tag{N2}
\]
on the support. No bound on the separate suprema of finer pieces of \(W\) will be used.

On physical momenta \((\mathbf u,z)\) take the cylinder \(|\mathbf u|\le2,\ |z|\le2\) of A.1. Decompose into axial strings as in L.1–L.2. Write \(Z=\operatorname{diag}(z)\) in a string and use one species in scalar, two in Maxwell, with operators
\[
      H_i=Z^2-\delta U_i,\qquad
      (U_i)_{z,z'}=\left(1-\tfrac12(i-1)(z-z')^2\right)
                                                   \hat U(z-z') .
                                                                  \tag{N3}
\]
This is a convenient linear choice for species two, made only for this proof. Each \(U_i\) has norm at most 4 since \(\|U''\|_\infty\le6e(2h)^2\) by the polynomial estimate in A.1. Put
\[
    A_c=\bigoplus (H_i+|\mathbf u|^2-1),\qquad
                    R_c=(|A_c|+t)^{-1/2}.
\]
Use the linear embedding \(J\) of (L4) in Maxwell and the identity in scalar. It will suffice to bound
\[
   \mathcal N=\int_{\mathcal B} n(\delta R_c J^*W_{\mathcal D} J R_c)\,dk
               \le B^{100}Y^{40}\delta^2(1+\mathcal C^{2/3}),       \tag{N4}
\]
where \(W_{\mathcal D}\) is multiplication compressed to the cylinder. We use ordinary Lebesgue measure on the reciprocal cell. The scalar version uses just \(i=1\).

Here are details verifying the comparison, since simply dropping the second-species correction could cost more than a square. As in A.1 use \(H_s\) on the shell of F.1 and identify its coordinates with the unit frame at physical momenta. Let \(I\) include the shell in the cylinder, let \(F\) on the shell be the physical diagonal \(f=|\mathbf u|^2+z^2-1\), and put \(b=h^2/1000\). We have
\[
     I^* A_c I-H_s=\delta(F C+C' F)+E,\quad
       \|C\|,\|C'\|\le100,\quad \|E\|\le10^4\delta^2 .
\]
Rotating from the frames at \(p+s\) to those at \(p+s+y\) costs at most \(18r\delta\), \(r=10\delta\), and the kinetic error is \(|y|^2\). For species two, set \(a=(1+f)^{-1/2}\) and let \(T\) have entries \((zz'+|\mathbf u|^2)\hat U(z-z')\) on a given string. The unit-frame matrix is \(aTa\). Its difference from (N3)'s \(U_2\) is exactly
\[
             (a-1)T a+T(a-1)+(F U_1+U_1 F)/2.
\]
Factor out \(F\) at the corresponding end since \(|a-1|\le2|f|\), and use \(\|T\|\le24\). There is no such term in the first species.

Write \(\mathcal U_c\) for the direct sum of \(U_i\), \(F_o\) for the free cylinder detuning off the shell. Set
\[
    L_+= I-\delta I C+\delta F_o^{-1}(1-II^*)\mathcal U_c I .
\]
As \(\|F_o^{-1}\|\le 2/b\), we have \(\|L_+-I\|\le 200\delta/b\), and
\[
      \|A_c L_+-(I+\delta I C')H_s\|\le 10^6\delta^2/b .
\]
Indeed the outside first-order term and the interior \(\delta F C\) cancel and \(\|H_s-F\|\le 4\delta\). This proves (A5) with \(B^4\) in place of \(D_*^4\), by the same dyadic argument on \(H_s\). Explicitly on a layer of width \(u\ge t\) about zero we have \(\|A_c L_+ f\|\le 3u\|f\|\), hence \(\|R_c^{-1}L_+ f\|^2\le10u\|f\|^2\) by Cauchy–Schwarz, and sum dyadically. The frame error uses \(\|F R_s\|\le1+4\delta/\sqrt t\). As in A.1, first rotate the fast term to the unit frames, then replace the shell embedding by \(J L_+\). The weighted operator error with contrast included is bounded by
\(6r\delta A^2B/t+6B^4 A^2 B\delta/\sqrt t<A^{-4}\).
For the remaining part of the weighted interaction, (M8) and (A5) multiply (N4) by at most \(B^{16}Y^2\), with another \(4\pi/3\) from the small displacements. The physical quasi-momentum in the cylindrical count can be translated modulo the reciprocal lattice. This proves sufficiency of (N4) as in T.1 and F.7. In fact the other angular pieces cost at most \(B^{500}Y^{20}\delta^2\) apiece in the integrated count, \(V_m\) costs (F4), and fewer than \(2A^2\) operator errors of size \(A^{-4}\) leave the gap for the inertia argument. Even a factor \(10^5 A^6\) on their summed costs gives a contradiction to the lower bound on \(t\).

## N.2. Bins and the part away from axial tangency

For (N4) work entirely in the cylinder using (L7)–(L12), which require only the independence of the axial matrices from the transverse variable and \(\|H_i-Z^2\|\le16\delta\). For each transverse transfer use the lifts \(m_\ell=\widehat W(\mathbf Q,\ell)\) of the chosen piece. The axial entry matrices to be considered are
\[
        M_{z',z}=(z')^i z^j m_{z'-z},\qquad i,j\in\{0,1\},
\]
with these two indices now denoting powers. They come with scalar transverse factors of modulus at most 4. We use \(E,F'\) for the two axial energies in the eigenbases of (N3), and write
\[
     \Psi(E,F')=Q^2(1-Q^2/4)-Q^2(E+F')/2-(E-F')^2/4,
          \qquad a_q=Q^2(1-|q|^2/4).
\]
The detunings at the two ends are \(x+E,y+F'\), with
\[
                      x=|\mathbf u|^2-1,\qquad
                      y=|\mathbf u+\mathbf Q|^2-1 .
\]
As in L.2 the axial phase \(\kappa\) integrates over one period of length \(b_z\), the axial reciprocal spacing. The other phase is determined by \(\mathbf Q\).

Split the transfers according to
\[
                \max\{d_*,\sqrt{|4-Q^2|},|q_z|\}
                                      \in[d,1.001d)
\]
on consecutive bins starting with \(d=d_*\). There are fewer than \(10^4Y\) bins with any transfers. In a bin put \(m^2=\sum_q|\widehat W(q)|^2\) over that bin. Thus \(m^2\le 2\mathcal C\sqrt d\) and \(m\le1\). In the first bin treat the whole transfer set by the following estimate. In all other bins first treat just the part with \(|a_q|\ge .001 d^2\). The desired integrated count bound on this part is
\[
               10^{200}Y^{10}\delta^2(1+m^{4/3} d^{-1/3}).           \tag{N5}
\]
Here and below there is nothing to prove for empty bins.

The portion with \(|\Psi|>4\delta\) costs at most \(10^{25}Y^5\delta^2\) by (L8),(L12), as in T.1. These are masks on matrix entries in the two axial eigenbases. On \(|\Psi|\le4\delta\) we have \(-4\delta\le E,F'\le 10 d^2\), by (N2) and the formula for \(\Psi\). On this region the sum of integrated squared axial entries over the lifts under consideration is bounded by
\[
                      10^{105} Y^2 (\delta/d)m^2 .                  \tag{N6}
\]
Use (L12) at \(s=4\delta\), with \(\sqrt{s+|a_q|}\ge .03d\) except in the first bin where \(\sqrt s=2d/(10^{90}Y)\) suffices. This estimate includes the finite choices in (L7).

Set \(r_0=\delta^2\max(1,(m/d)^{4/3})\). The integrated rank of the entries where either full detuning has modulus \(\le r_0\) and both axial energies are in the stated region is at most \(10^4 d r_0\), by the counting argument in T.1. Each string contributes at most the count of \(z^2\le 10d^2+4\delta\) for the eligible axial levels of either species, and each level contributes transverse area at most \(2\pi r_0\). This cost is paid once per bin. For larger full detunings use (L8) with \(t\) replaced by \(\max(t,r_0)\), increasing the product bound by at most 4. Here \(r_0\le\delta\) since \(d\ge\sqrt\delta\). The transverse cost is at most \(10^6Y^3/\sqrt{r_0}\), and (N6) yields (N5) since
\[
           d r_0+\delta^3m^2/(d\sqrt{r_0})
                          \le 2\delta^2(1+m^{4/3}d^{-1/3}) .
\]

## N.3. The near part and restriction to a pair of axial windows

For the rest of a noninitial bin we have \(|a_q|<.001d^2\). Since \(Q>1.99\) and the bin variable exceeds \(d_*\),
\[
     .998d\le \sqrt{4-Q^2},\ |q_z|\le1.002d,                         \tag{N7}
\]
where both quantities are between the two indicated bounds. Indeed \(|4-Q^2-q_z^2|<.0011 d^2\), and at least one of \(|4-Q^2|,q_z^2\) is \(\ge d^2\). On \(|\Psi|\le 4\delta\) this gives
\[
             .48d^2\le E+F'\le .52d^2,\qquad E,F'\ge-4\delta ,
\]
as in (A7). We can restrict the fast matrix to the rectangle
\[
                          E,F'\in I_d=[.01d^2,.54d^2]              \tag{N8}
\]
with an integrated count cost bounded by (N5) for the removed entries. To see this, again use (L8),(L12) on \(|\Psi|>4\delta\) just for entries outside the rectangle. On the other part it suffices to show (N6) for those outside entries, then use the same rank argument.

Suppose \(E<.01d^2\), so \(F'\le.53d^2\), and denote by \(P,P'\) the axial projections onto these upper bounds. We bound \(P'MP\). Because \(|q_z|\ge .998d\), no entries connect \(|z|\le.15d\) to \(|z'|\le.8d\). On the input region \(|z|>.15d\) split into dyadic strips \(R<|z|\le2R\) starting at \(R=.15d\). There \(\|\mathbf1_{\rm strip}P\|\le 10\delta/R^2\), by the ordered-spectra bound of A.2 with separation \(R^2-.01d^2\). The integral in \(\kappa\) of the squared Hilbert–Schmidt norm of \(M\) restricted to such input labels is \(\le 64 R\sum_\ell |m_\ell|^2\) by unfolding. Sum in the square root of the integrated squared norm. For the remaining input labels use the output tail in the same way starting at \(.8d\), with separation \(R^2-.53d^2\) and norm bound \(30\delta/R^2\). Thus
\[
              \int_0^{b_z}\|P'MP\|_{\rm HS}^2\,d\kappa
                          \le 10^{12}\delta^2 d^{-3}\sum |m_\ell|^2 .
\]
This also handles small \(F'\) by taking adjoints. Since \(d^2\ge\delta\), this suffices for (N6). Importantly, on (N8) we now estimate the **whole** rectangle, without the nonrectangular mask \(|\Psi|\le 4\delta\).

## N.4. A filtered reference on axial strings

Fix a noninitial bin and set
\[
       a=d/(10^{70}Y),\qquad
     U_0=m_{\min(h,a/2)}(|D_z|)V_{\rm ax},\qquad L=Z^2-\delta U_0 .
\]
Here \(V_{\rm ax}\) is the axial conditional average, the multiplier acts on its Fourier series, and in \(L\) the result is compressed multiplication. Thus \(\|U_0\|_\infty\le3\), its bandwidth is at most \(a\), and \(U-U_0\) has no frequencies of modulus below \(a/2\) (or vanishes). This same scalar reference \(L\) works for each species. In a given string set
\[
        T=U_i-U_0,\qquad H_i=L-\delta T,\qquad
        I_d^+=[.006d^2,.7d^2].
\]
Let \(P^0=\mathbf1_{I_d^+}(L)\). We need two estimates for comparing \(T\) to \(L\). Write \(J_+,J_-\) for the momentum projections on \(.04d\le \pm z\le 1.3d\), \(J_d=J_++J_-\). In this section these denote projections, not the Maxwell embedding. Write \(T_{\rm same},T_{\rm opp}\) for the same-sign and opposite-sign parts of \(J_d T J_d\).

**Same signs.** There exists a matrix \(C\) supported in the same-sign blocks with
\[
 \|C\|\le 10^{100}Y/d^2,\qquad
        \|T_{\rm same}-[L,C]\|\le 10^{102}Y\delta/d^2 .             \tag{N9}
\]
Indeed take entries of \(T_{\rm same}\) divided by \(z^2-(z')^2\), zero when the denominator is zero. The diagonal entries of \(T\) vanish. On the part \(U-U_0\), division by \(z-z'\) costs at most \(10^{20}/a\) in the operator bound. To see this, write the multiplier \(1/v\) on \(|v|\ge a/2\) as a sum of smooth annulus multipliers times \(1/v\), on scales \(2^j a\) starting at \(j=-2\). One explicit partition uses \(\eta(v/(2r))-\eta(v/r)\), \(r=2^j a\), where \(\eta\) is even, 1 on \([-1,1]\), 0 outside \([-2,2]\), using the normalized integral of \(x^4(1-x)^4\) on the transitions. After scaling, the function \((\eta(v/2)-\eta(v))/v\) and its first two derivatives are bounded by \(10^8\) and supported in \(1\le|v|\le4\). Two integrations by parts give absolute kernel integral below \(10^{10}\) before the factor \(1/r\). Sum the geometric series and use \(\|U-U_0\|_\infty\le6\). This proof, as in F.2, applies by periodic convolution for every lattice spacing. On the correction from species two the numerator already contains \((z-z')^2\). After one division the norm costs at most \(2\|U\|_\infty\) by \(\|Z\|\le 2\). Finally divide by \(z+z'\). For positive signs write the reciprocal as \(\int_0^\infty e^{-t z}e^{-t z'}dt\), bounding the norm cost by \(1/(.08d)\). Reverse signs for the other block. This proves the first assertion and \([Z^2,C]=T_{\rm same}\). The second follows by the norm bound on \(U_0\).

**Opposite signs.** In any eigenbasis of \(L\), for \(t\le s_0\le100\), we have
\[
 \int_0^{b_z}\sum_{\substack{\lambda,\mu\in I_d^+\\|\lambda-\mu|\le s_0}}
         |(T_{\rm opp})_{\lambda\mu}|^2 d\kappa
                       \le 10^{16} s_0/d .                         \tag{N10}
\]
Eigenvalues in such sums count multiplicities. We detail a shift argument to avoid denominators from closely spaced axial eigenvalues.

Introduce a common axial shift \(x\in[-.001d,.001d]\) in both copies. We may average in \(x\) since the integral in \(\kappa\) is unchanged under addition modulo \(b_z\). The string boundaries of the full \(L\) and the projections defining \(T_{\rm opp}\) use the shifted momenta. Keep two boxes of **unshifted** momenta
\[
                 .05d\le \pm z\le1.1d .
\]
Each is strictly inside its shifted \(J_\pm\). The compressed \(L\)'s on the boxes are denoted \(L_\pm(x)\). Together their compression is block diagonal, since \(a<.01d\).

The norm of \(\mathbf1_{I_d^+}(L)\) restricted to momenta outside these boxes, or within \(2a\) of their edges, is at most \(\delta^{100}\). This is the finite-step calculation in A.2. For \(\lceil200Y\rceil\) steps of size \(a\), squared energies in the small-momentum region stay below \(.003d^2\) and those in the large-momentum region stay above \(d^2\), including the shift. Apply the ordered-spectra inequality to each side and enlarge by \(a\) at cost at most \(10^4\delta/d^2\) per step. The same conclusion holds if the band has only the mean.

In the Hilbert space of matrices let \(P\) project onto the indicated pairs of eigenvectors of the full \(L\) in (N10), after the shift. With \(J_b\) the isometric inclusion of the two-box matrix space, and \(\Delta,\Delta_b\) left minus right multiplication by the full and compressed \(L\)'s, respectively, we have
\[
     \|(1-J_bJ_b^*)P\|+
                  \|(\Delta_b J_b^*-J_b^*\Delta)P\|\le\delta^{90}.
\]
Indeed the first estimate follows by projection on each factor. In the second, the kinetic parts agree on the boxes and only the coupling through their edges remains. For \(P_b=\mathbf1_{|\Delta_b|\le2s_0}\), applying the ordered-spectra inequality to either side of this interval gives
\[
 \|P T_{\rm opp}\|_{\rm HS}\le
       \|P_b J_b^*T_{\rm opp}\|_{\rm HS}+\delta^{80}\|T_{\rm opp}\|_{\rm HS}.
\]
Here projections on the matrix space are applied to matrices viewed as vectors. The integral in \(\kappa\) of the last squared norm before its small factor is \(\le 10^4\) by the operator bound and unfolding.

On each compressed opposite-sign block the input matrix is independent of the shift, since the formulas for \(T\) involve only differences and box signs are fixed. The differences of the two kinetic squares are affine in \(x\) with velocity \(2(z-z')\), at least \(.2d\) after orienting the pair. The same holds for the matrix-space pencil \(\Delta_b\) since the compressed potential is fixed. By (S2) and averaging in \(x\), the cost of \(P_b\) on squared norms is at most \(10^5 s_0/d^2\). The integral of squared norms of the input matrices is at most \(10^3 d\) by unfolding the box lengths and \(\|T\|\le7\). This proves (N10).

## N.5. Detuning on the window

Here \(x=|\mathbf u|^2-1\) is again the planar radial energy variable. We work separately for each species. For a dyadic layer of \(H_i+x\) in \([-u,u]\) with \(t\le u\le2\delta\), also restrict the axial energy to (N8). In the compression of \(|L+x|\) to this subspace, call the subspace with eigenvalues \(>10K u\) bad, the rest good, where \(K\ge1\). Write \(G_u(x)\) for the good projection. Use \(P_p(x)\) for signed shell projections of \(L+x\), bottom \(|L+x|\le u\), then dyadic radii \(p\) up to 16, taking the last radius at least 16. Split signs even at the bottom. There are at most \(10Y\) of these. We claim
\[
 \begin{split}
  \int_0^{b_z}\int_{-1}^{3}\operatorname{rank} E_{\rm bad}\,dx\,d\kappa
                &\le 10^{120}Y^6\delta^2/(K d),\\
                     \|P_p(x)G_u(x)\|^2&\le\min(1,20K u/p) .
 \end{split}                                                        \tag{N11}
\]
The second follows from the defining moment bound. For the first, take an arbitrary subprojection \(E_0\) of the layer, of rank \(j\). Put \(S_x=\operatorname{sgn}(L+x)\), choosing positive sign at zero. We have
\[
 \mathcal Q={\rm tr}\ E_0|L+x|E_0
       \le u j+\delta\operatorname{Re}{\rm tr}\ E_0 S_x T E_0 .
\]
The last trace can use \(P^0 T_{\rm opp}P^0\) in place of \(T\), with error at most \(10^{108} Y\delta j/d^2\) **before** multiplication by \(\delta\). Indeed \(\|(1-P^0)E_0\|\le 10^5\delta/d^2\) by separation of the windows in \(H_i\) and \(L\), applied first to the full spectral projection of \(H_i\) on \(I_d\), since \(\|H_i-L\|\le7\delta\). The bound for \((1-P^0)S_x E_0\) is the same by commutation. On \(P^0\) the complement of \(J_d\) has norm at most \(\delta^{100}\) by N.4, at zero shift. This disposes of the outside terms. For the same signs use (N9) and
\[
                       \|(L+x) E_0\|\le u+7\delta .
\]
In the trace against \(S_x\) and the two \(P^0\) factors, move \(L+x\) through any of these three factors to the left or right end, writing \([L,C]=[L+x,C]\). This proves the stated error.

For the remaining trace use (D31)'s ordered shell estimate, with \(U=P^0 T_{\rm opp}P^0\) for this paragraph only and \(E_u=\mathbf1_{|H_i+x|\le u}\). Thus
\[
 \mathcal Q\le 3u j+10^{110} Y\delta^2 j/d^2
       +10^4 Y\delta^2\sum_{p'\le p}\frac1p
                  \|P_p(x) U P_{p'}(x) E_u\|_{\rm HS}^2 .           \tag{N12}
\]
The sum includes both signs, and may include redundant terms at equal radii. For any such pair replace \(U\) by its matrix cut to \(|\lambda-\mu|\le 2p\) in the \(L\) basis, then drop the left projection for an upper bound. The cut is exact on these entries before dropping the projection. Apply (D26) to the right end. Indeed \(E_u\) integrates to at most \(2u I\) over any interval, since the pencil adds \(x I\), and \(P_{p'}(x)\) selects one interval per label in a fixed basis. The proof of (D26) works on \([-1,3]\) with \(10^4uY^2\), since \(u\ge\delta^2\). If \(2p\) exceeds 100 we may cap it at 100 since the axial spectra are bounded. By (N10), integrating the squared norm in (N12) gives at most \(10^{21}uY^2 p/d\).

The rank of the whole layer integrated in \(x,\kappa\) is at most \(10 d u\) by the free count for \(H_i\le .54d^2\) and length \(2u\) per eigenvalue. Use (N12) for \(E_0=E_{\rm bad}\), absorb \(3u j\) into \(10K u j\) and apply this last rank bound to the term with \(\delta^2/d^2\). This proves (N11). Transverse area integration costs a further factor \(\pi\), since \(d^2\mathbf u=dx\,d\theta/2\). The bad ranks are therefore charged once per layer and bin, independent of the number of lifts and transverse transfers.

## N.6. Transverse integration with a square-root loss

For the near part of this bin restricted by (N8), the terms where either full detuning exceeds \(\delta\) in modulus have integrated squared Hilbert–Schmidt norm at most \(10^{30}\delta^2Y^5\), with the factor of contrast. Indeed for \(|\Psi|>4\delta\) use (L8),(L12) as before. For \(|\Psi|\le4\delta\), (L12) bounds the integrated sum of squared axial entries by \(10^{10} Y\sqrt\delta\,m^2\). The transverse integral of the two weights on the indicated detunings costs at most \(10^6Y^2/\sqrt\delta\). Here is the calculation. On \(|x|,|y|\le .1\) the transverse density is at most
\[
   g(x,y)=\frac{\mathbf1_{\phi>0}}{\sqrt{\phi(x,y)}},\qquad
      \phi(x,y)=Q^2(1+(x+y)/2)-Q^4/4-(x-y)^2/4                     \tag{N13}
\]
with zero used at \(\phi\le0\), by L.3. Both partial derivatives of \(\phi\) are between 1 and 3. In either coordinate the integral of \(g\) on an interval of length \(l\) is at most \(4\sqrt l\) by substitution. On a dyadic rectangle for the two absolute detunings with larger outer radius \(p\) and smaller one \(p'\) the cost after weighting is therefore at most \(100/\sqrt p\) by first integrating the larger coordinate. Here \(p\ge\delta\) and there are at most \((5Y)^2\) rectangles. Outside this region at least one reciprocal weight is bounded by 20 by (N8), and the other integrates to at most \(20Y\) by polar coordinates. This proves the asserted estimate.

Split both remaining ends into dyadic spectral layers as in D.4, now using (N8) at each end. Apply (N11), removing bad projections just inside the weights, with total integrated rank cost at most \(10^{123}Y^7\delta^2/(K d)\). We bound the surviving term by the squared norm as in (D34). We give the details for a single axial matrix \(M\) for one transverse transfer. On the opposite string use primes for projections and for \(L'\), and let \(u,v\) be the two spectral layer radii. The matrix in question, up to the placement of adjoints, is
\[
                             G'_v(y) M G_u(x).
\]
All these projections depend on the indicated radial variable only, for fixed strings. This fact holds also for the good projections by their definition in N.5. The scalar transverse factors of (L7) can be bounded after taking this squared norm. The good projections force \(|x|,|y|\le.1\) by (N8).

Consider signed reference shells at the two ends with radii \(p\le p'\), interchanging the ends if needed. The cut matrix is
\[
                        G'_v(y)P'_{p'}(y) M P_p(x)G_u(x).
\]
Let \(\lambda,\mu\) denote the eigenvalues of \(L,L'\). Define
\[
   C_{p'}=\{(\lambda,\mu):|\Psi(\lambda,\mu)|\le100p'\}.
\]
First take the entries of \(M\) in this set, writing \(M_0\) for them in this paragraph. On \(\phi\ge p'/K\) the density is at most \(\sqrt{K/p'}\). Without the density the two integrations of squared norms cost at most
\[
                         10^8 u v Y^4\|M_0\|_{\rm HS}^2,
\]
by (D26) twice on \([-.1,.1]\), since the good projections are subprojections of the corresponding \(E_u,E'_v\). In fact one integrates the positive matrix \(P_p(x)G_u(x)P_p(x)\) on the input side and independently the analogous matrix at the output.

On \(0<\phi<p'/K\), keep just the bound \(20K v/p'\) on \(\|G'_v P'_{p'}\|^2\) and use
\[
              \int_{0<\phi(x,y)<p'/K,\ |y|\le .1}g(x,y)\,dy
                                      \le2\sqrt{p'/K}.
\]
Then integrate the other side by (D26). The total for \(M_0\) is at most
\[
                   10^{10} u v Y^4 \sqrt{K/p'}\,\|M_0\|_{\rm HS}^2 .   \tag{N14}
\]
This step uses the square-root singularity explicitly.

For entries with \(|\Psi(\lambda,\mu)|>100p'\), split further into dyadic ranges \(s_1<|\Psi|\le2s_1\) above this threshold. On a retained shell pair one must have \(|x+\lambda|\le p, |y+\mu|\le p'\) before application of the good projections, so \(\phi(x,y)\) is within \(20p'\) of \(\Psi(\lambda,\mu)\). This follows by the derivative bounds from the polynomial (N13) on \([-5,5]^2\), which contains the needed segments. If there is any such entry and \(\phi>0\), the density is thus bounded by \(2/\sqrt{s_1}\). Use (D26) on both sides, giving the same cost as (N14) for this piece with \(1/\sqrt{s_1}\) replacing \(\sqrt{K/p'}\). These masks are fixed in the reference eigenbases throughout the two integrations.

For the filtered operator \(L\) we have, for \(s_1\ge t\),
\[
 \int_0^{b_z} \sum_{|\Psi(\lambda,\mu)|\le s_1}|M_{\mu\lambda}|^2
                      \,d\kappa \le 10^{810} Y\sqrt{s_1}\sum_\ell |m_\ell|^2 .
                                                                    \tag{N15}
\]
For \(s_1\ge4\delta\) this is (L12), using just the trivial bound by the whole integrated squared norm if \(s_1>256\). At smaller scales we use (A8). We specify which hypotheses this use needs. Sections A.2–A.6 prove (A8) for a scalar string with profile of norm at most 3 and bandwidth \(a\), at \(d'=\sqrt{4-Q^2}<.05\), provided
\[
         10^{60}Y\max(a,\sqrt\delta)< d',\qquad
         Y>100,\quad 64\delta^2\le t\le\delta/64 .
\]
Indeed the parameter \(K\sqrt\delta\) there is just the bandwidth bound, used in the walk length \(\lceil200Y\rceil K\sqrt\delta\), the inverse of the Riccati recursion and the cylinder truncation. The other small parameter is \(\delta/(d')^2\). The bounds involving \(D_*\) in A.1 for conversion of Maxwell frames are not used in that scalar estimate. Here the displayed inequalities hold by (N7) and the definitions of \(a,d_*\). This proves (N15), including either of the axial powers in \(M\).

Use (N15) at \(100p'\) in (N14), and at \(2s_1\) for the other ranges. In each case the square root of the shell width cancels. Summing the bounds by the squared triangle inequality over \(\le 10Y\) discriminant ranges and \(\le (10Y)^2\) signed shell pairs, including the factor \(1/2\) from the two inverse branches in L.3 or merely bounding it by 1, gives
\[
 \int_0^{b_z}\int_{|\mathbf u|,|\mathbf u+\mathbf Q|\le2}
      \|G'_v(y) M G_u(x)\|_{\rm HS}^2\,d^2\mathbf u\,d\kappa
           \le 10^{850}Y^{12} u v \sqrt K \sum_\ell |m_\ell|^2 .       \tag{N16}
\]
This estimate is for a good projection in each of the two species being used, also if the species are different.

## N.7. Completion

By unfolding L.2, squared norms on different string pairs add. Include the factors from (L7), sum over at most \((4Y)^2\) spectral layer pairs and use the two squared weight bounds \(2/u,2/v\) as in D.4. Orthogonality holds on the outside of those weights even though the good projections need not commute with them. Adding (N11)'s rank charge, the cost from the near part of this bin on (N8), including N.6's high terms, is at most
\[
                  10^{900}Y^{16}\delta^2
                          (1+1/(dK)+\sqrt K\,m^2).
\]
Use \(K=(m^2d)^{-2/3}\ge1\), obtaining the same dependence on \(d,m\) as (N5). Now \(m^{4/3}d^{-1/3}\le(2\mathcal C)^{2/3}\). Use (N5) for the other parts, and the count inequality at the start over the bins and pieces. Even the square of \(10^6Y\) times the maximum bound is within (N4). This proves (N1).

## N.8. Checks and scope

**Numerical.** In addition to the tests for the cited estimates, axial_detuning.py checks the species-two graph identity and estimates at two axial scales with multiple nonconsecutive harmonics. The largest graph residual divided by \(\delta^2/d^2\) was below .058. The tests of the generator, the two projections outside the enlarged window and the first absolute moment use full axial diagonalization over 240 phases per example. The mixed-sign sublevel ratio in (N10) without its numerical constant was below .042. The small matrices use a narrower buffer in steps than the proof does.

In axial_density.py transverse integration is tested at four cutoffs including \(K=120\), with both spectral and moment projections, near the free double root. It tests the rectangular and singular weighted contributions separately, the mask by the reference discriminant, the opposite-energy restriction and the two threshold optimizations. A factor of two in an early factored expression for the numerical discriminant was caught by comparison to (N13) and corrected. The final test integrates the inverse square root within a mesh cell by freezing the smooth factor only. The largest total weighted ratio before the constant was below .23. The numerical tests do not certify the operator norm bounds in arbitrary dimension.

**Limit.** The axial variable common to the slow transfers gives an exact string decomposition. If even two nonparallel directions carry arbitrary slow power this proof can no longer use both transverse variables independently. In the axial class an equatorial concentration of the type in T.2–T.5 can make \(\mathcal C\) large, and (T2) is a quantitative obstruction to just strengthening the estimate of the cylindrical count.

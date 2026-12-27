# A sharp law in root-mean-square contrast

**Proved.** In the upper bound we can replace the pointwise contrast by the root-mean-square variation about the mean. This works even if the pointwise contrast stays fixed. The corresponding optimization under a variance constraint has the same sharp \(4/3\) exponent in root-mean-square variation. The proof needs both the squared mass of the strip signals and a way to test the physical gap after filtering on an energy scale much smaller than the pointwise contrast. We discard small-dimensional spaces in the physical and auxiliary problems. For the axial average we choose the discarded space at a translated momentum. All assertions through §7 are **proved**.

## 1. Statement and notation

Write \(\langle\cdot\rangle\) for the average on a cell and \(\bar\varepsilon=\langle\varepsilon\rangle\). For \(1\le\varepsilon\le3/2\) put
\[
         \tau^2=\left\langle
                (\varepsilon/\bar\varepsilon-1)^2\right\rangle.
\]
For example a two-material medium \(1,1+\delta\) with fraction \(f\) of the latter has \(\tau=\delta\sqrt{f(1-f)}/(1+\delta f)\).

**Theorem F.** Each gap of TM, TE or their union has relative width
\[
                           w\le 2^{300}\tau^{4/3}.               \tag{F1}
\]
Consequently for each spectrum, optimizing over all lattices and all such media with \(\tau\le s,\ 0<s\le1/2\), gives a supremum between \(\exp(-3\cdot10^8)s^{4/3}\) and \(2^{300}s^{4/3}\). Indeed the example of [NOTES.md](NOTES.md) at \(\delta=s\) automatically qualifies. This optimization does not require that both extremes \(1,3/2\) be attained. For prescribed binary material values (F1) gives an upper bound as a function of filling.

If \(\tau=0\) the plane waves of the constant medium give the whole nonnegative axis. Otherwise normalize at a gap midpoint as in NOTES.md §2 with \(\bar\varepsilon\) in place of \(a\). Write
\[
            \rho=1+V,\qquad \|V\|_\infty\le1/2,\qquad
                         \sum_q |V_q|^2=\tau^2 .
\]
In this chapter **\(V\) includes the size of the perturbation**. Use either applicable polarization for a union gap. Put \(H_0=A-1\), \(H=H_0-V\) as in that section, with the vector mass pencil in TE. Its lower norm bound \(g\) satisfies
\[
                             g\ge w/4,
\]
by the same residual argument since \(1+V\ge1/2\), and even if zero is added by the reversal the spectral distance at 1 stays at least \(w/2<1\).

Set
\[
          t=2^{200}\tau^{4/3},\qquad l=\sqrt t,\qquad
                       \tau^2=2^{-300}t^{3/2}.
\]
If \(t\ge 2^{-90}\) then \(w<2\) already gives (F1). Henceforth \(t<2^{-90}\), in particular \(l>2^{45}t\). We will exclude \(g\ge2^{32}t\), which more than suffices.

Use \(b\) uniform on \([1/4,1/3]\), the strip of transverse momenta in \(D=[-b,b]\), both axial signs and the operators of (7),(9)–(12) of NOTES.md with \(\epsilon V\) there replaced by \(V\). In particular \(P\) selects the strip on the physical space, \(S\) sums the two strip components with multiplier \(G=(2d)^{-1/2}\), \(J=S\Xi\) includes the axial sign selection, \(R\) is the oriented synthesis (11), and
\[
 \begin{split}
   {\mathbb A}_\sigma &=\sigma z-d(p),\qquad d(p)=\sqrt{1-p^2},\\
   B&=PGVGP,\qquad B_d=B\oplus B,\qquad
                      W=\begin{pmatrix}0&B\\B&0\end{pmatrix},\\
   L&=\mathbb A-B_d,\qquad
          \widetilde L=L-W=\mathbb A-S^* V S,\qquad
          \mathcal P={\bf1}_{(-4t,4t)}(\widetilde L).
 \end{split}
\]
We use [strip.md](strip.md) §1 with the same two traces. In this chapter \(\tau\) denotes only the root-mean-square contrast. The transverse norms are \(\|\cdot\|_j\) as there. The squared full 2-norm \(\|\cdot\|_{\mathcal T,2}^2\) integrates the Hilbert–Schmidt square over the reciprocal cell. Write
\[
    \|Y\|_*^2=\mathbb E_{b,x}\|Y\|_{\mathcal T,2}^2 ,
\]
where \(x\) is an independent real uniform variable on \([-l,l]\) that will translate the axial momentum. All spaces and projections below are measurable by strip.md §1. Norms without subscripts are operator or ordinary vector norms.

## 2. The cost of coupling the signs

Put \(D_t=|L|+t,\ Z=(D_t/t)^\alpha,\ \alpha=1/64\) and
\[
           K=-D_t^{-1/2} W D_t^{-1/2},\qquad K'=ZKZ^{-1}.
\]
Here \(K'\) denotes the bounded extension, with left and right powers of \(D_t\) equal to \(-1/2+\alpha,-1/2-\alpha\) respectively. Both operators are compact in each fiber by the finite spectral windows. The sum of their singular counts above \(1/8\), integrated over the reciprocal cell and averaged over \(b\), satisfies
\[
                n+n'\le2^{140}\tau^2/\sqrt t\le 2^{-160}t.        \tag{F2}
\]

We detail the dependence on \(\tau\) throughout the time estimate (U3) in strip.md. Take \(H_\sigma=\sigma L_\sigma\), so the signal is the entire \(B\) and we want
\[
 \begin{split}
     &\int_0^T e^{isH_+} B e^{-isH_-}\,ds=Y_2+Y_1,\\
     &\mathbb E\|Y_2\|_2^2\le2^{80}\tau^2 T^{3/2},\qquad
          \mathbb E\|Y_1\|_1\le2^{90}\tau^2 T^{3/2}.              \tag{F3}
 \end{split}
\]
The expectations include the auxiliary choices of that proof. The following changes suffice.

* For \(T\le1\) use \(\|B\|_2^2\le\tau^2\) by its entries. For larger \(T\) the initial cutoff contribution has squared bound \(2\tau^2 T^{3/2}\) by inserting \(\sum |V_q|^2\).
* The commutator (U9) now costs \(2^{44}\tau^2 S_0^{3/2}\) for interval length \(S_0\ge1\), by homogeneity. That calculation involves two free integrals and no perturbed evolution. In (U12) at lengths \(\le1\) retain the two factors **in trace norm**. Each potential in the interaction picture has square norm \(\le\sqrt8\,\tau\), including on the extensions with the averaged period trace, by its entries. The once-integrated difference of the interaction evolution from identity has square norm \(\le\sqrt8\,\tau S_0\) by unitarity. A second integration against the potential bounds the trace norm after subtracting the first-order term and identity by \(4\tau^2 S_0^2\). The same bound for the exponential of the free integral follows by integrating twice in the exponent parameter. Thus the binary subdivision of (U12) gives its squared bound with \(\tau^2\) in place of \(\epsilon^2\) at all lengths.
* In (U14) for lengths \(\le1\), use the same free-integral square bounds, with the restriction to one period per extension on multiplication by \(J\) there. For larger lengths its entrywise estimate includes the sum of \(|V_q|^2\). Thus its right side gains a factor \(\tau^2\). By (U12) and that estimate, (U13) holds with \(\tau\) in place of \(\epsilon\).
* The squared bounds in (U15),(U16) gain the factor \(\tau^2\), first by the entries of the signal, then by the same positive commutator, since the potential terms still commute with its test multiplier. Thus the product in the recursion (U19) costs \(\tau^2\) in place of \(\epsilon\). The limiting argument for the terminal errors can use the pointwise norm of the perturbation, since those errors go to zero. Summation as in §7 there proves (F3).

Now use (U4)'s spectral rectangles, extending the dyadic list of widths from \(t\) **through the first width at least \(t^{-4}\)**. This makes the remaining tail of either operator cost at most \(2(t^{-4})^{-1/2+\alpha}t^{-1/2-\alpha}\le1/32\) by \(\|W\|\le1\). For larger rectangle width \(M=2^j t\), in (U4)'s two bounds use (F3) and omit the two occurrences of the external coupling in \(K\) (one in the first norm, two in the squared norm). The resulting squared full 2-norm and full 1-norm bounds are \(2^{90}\tau^2/\sqrt M,\ 2^{96}\tau^2/\sqrt M\) respectively. For either operator we may include \((2M/t)^{2\alpha}\) as a further factor by multiplying the rectangle on its two sides, as in §8.3 of [directional.md](directional.md). Summation over the two sign orders uses \(4\sum_{j\ge0}(2j+1)2^{-15j/32}<128\). The squared norms add on rectangles and the first norms sum. Cutting the two parts at \(1/32\) each proves (F2).

## 3. Selection and basic square bounds

Use (U5) of strip.md and the second selection of (D19) in directional.md. Intersect \(\operatorname{Ran}\mathcal P\) with the condition that \(ZD_t^{1/2}y\) be orthogonal to the right singular space of \(K'\) above \(1/8\). On this intersection
\[
        \|Z D_t^{1/2}y\|\le 6\sqrt t\,\|y\| .
\]
In fact \(L y=\widetilde L y+W y\). Apply \(ZD_t^{-1/2}\), use \(\|Z D_t^{-1/2}\|\le1/\sqrt t\), and absorb the \(1/8\) term after adding the \(t\) part of \(D_t\). The projection \(\mathcal Q_0\) onto this space therefore satisfies
\[
 \mathcal Q_0\le36t D_t^{-1}Z^{-2},\qquad
     \|\mathcal Q_0\|_*^2\ge 2t-n-n' .                            \tag{F4}
\]
The count uses (U2) and \(4t|D|\ge2t\).

We will pass to smaller projections \(\mathcal Q=\mathcal Q(b,k,x)\le\mathcal Q_0\) by a few further linear constraints. The following estimates apply to all such choices. For any bounded strip map \(M\) independent of the common axial coordinate, with finite transverse square norm, (U2) gives, on each sign,
\[
      \|M{\bf1}_{|L_\sigma|\le r}\|_{\mathcal T,2}^2=2r\|M\|_2^2,\qquad
      \|M D_{t,\sigma}^{-1/2} Z_\sigma^{-1}\|_{\mathcal T,2}^2
                                     =\alpha^{-1}\|M\|_2^2 .      \tag{F5}
\]
For the second use the integral of \((|s|+t)^{-1}(1+|s|/t)^{-2\alpha}\) on the line. This also works for rectangular maps into full momentum space and for the direct sum on the right, by addition over signs.

Write \(R^0_\sigma(p)=R(p,\sigma d(p))\), and \(S_0 y=\sum_\sigma G R^0_\sigma y_\sigma\), extending by zero as for \(S\). The transverse squared norms of \(B_d,V S,V S_0\) are each at most \(2\tau^2\) by the input length and the sum of coefficient squares. The identity on the two strips has squared norm \(\le2\). Consequently by (F4),(F5),
\[
 \begin{split}
       \|\mathcal Q\|_*&\le 100\sqrt t,\qquad
       \|V S\mathcal Q\|_*,\ \|V S_0\mathcal Q\|_*
                                \le 100\tau\sqrt t,\\
       \|\mathbb A\mathcal Q\|_*&\le 600(t+\tau)\sqrt t .
 \end{split}                                                       \tag{F6}
\]
For the last line use \(\mathbb A=\widetilde L+S^* V S\). The same \(V S,V S_0\) estimates hold with a spectral projection of \(L\) inserted just before \(\mathcal Q\), as it commutes with the right side of (F4).

On the range of \(\mathcal P\) we have \(\|\mathbb A y\|\le(4t+\|S\|^2/2)\|y\|\le.54\|y\|\), since \(\|S\|^2\le3/\sqrt8\). Inactive components have \(|\mathbb A|\ge\sqrt8/3\). Hence
\[
    \|Jy\|\ge\tfrac12\|y\|\quad(y=\mathcal P y),\qquad
        \|(R J-S_0)y\|\le 8\|\mathbb A y\|\quad(y\in D(\mathbb A)).
                                                                    \tag{F7}
\]
The second estimate uses the inactive bound and on the active component the unit-vector distance to the direction at \((p,\sigma d(p))\), at most \(2|\sigma z-d(p)|\) by normalization about a unit vector. The convention at zero obeys this bound too.


## 4. Discarding exceptional directions

Write \(f_l(s)=l^2/(l^2+s^2)\), \(E(\xi)=|\xi|^2-1\), \(F(\xi)=f_l(E(\xi))\) and
\(B_l=f_l(H_0)^{1/2}\). Then \(B_l R=R F^{1/2}\), and \(B_l\) has norm at most \(l\) perpendicular to \(R\). Suppose \(g\ge 2^{32}t\).

### A constraint for the physical problem

For \(u=R J y\) put \(v=H^{-1}u\) in the fiber. Impose on \(y\) the condition
\[
    B_l^{-1}v\ \perp\ {\bf1}_{(l/8,\infty)}(|V RR^* B_l|)\mathcal H ,
\]
where \(\mathcal H\) is the physical fiber. This is well defined since \(v\in D(H_0)\). The integrated cost in codimension is at most \(2^{10}\tau^2/l\). Indeed \(\|V RR^* B_l\|_{\mathcal T,2}^2\le\pi^2 l\tau^2\) by summing the coefficient squares for each input and integrating \(F\) by polar coordinates. This estimate holds also for TE, because \(R R^*\) has rank one at each momentum.

On the selected space, writing \(z_0=\|B_l^{-1}v\|\), we have
\[
 z_0\le\|v\|+l^{-1}\|H_0v\|\le
       (g^{-1}+l^{-1})\|u\|+(1/8+1/2)z_0 .
\]
Here \(H_0v=u+Vv\), and in estimating the last term use the constraint on the parallel part and \(\|V\|\le1/2\) on the perpendicular part after the filter. Thus \(z_0\le8\|u\|/\min(g,l)\). Pair \(B_l H u\) with \(B_l^{-1}v\) as for (6) of NOTES.md. This gives \(\|u\|^2\), also when \(u\notin D(H)\), by continuity of the bounded extension of \(B_l H\) and \(H v=u\). It follows that
\[
                 \|B_l H RJ y\|\ge\tfrac18\min(g,l)\|J y\| .        \tag{F8}
\]
Discarding this exceptional space allows \(l\) much smaller than \(\|V\|_\infty\).

### Constraints on the auxiliary strip

For any \(r>0\) put \(P_r={\bf1}_{|L|\le r}\). Let \(H_r^\circ(k)\) denote the projection onto the part of \(P_{2r}(k)\) orthogonal to the right singular space of \(B_d P_{2r}(k)\) above \(r\). The integrated codimension **within** \(P_{2r}\) is at most \(8\tau^2/r\), by (F5). On its range \(\|\mathbb A v\|\le3r\|v\|\), since \(\mathbb A=L+B_d\). The argument of (9) in NOTES.md gives
\[
                    H_r^\circ\le2 f_{3r}(\mathbb A).
\]
Let \(\Pi=P_l\) and \(\Pi_s={\bf1}_{s/2<|L|\le s}\) for \(s=2^j l,\ j\ge1\) through the first \(s\ge1\). Let \(\Pi_\infty\) be the remaining tail. With \(e_z\) the axial unit vector, abbreviate \(k+x e_z\) by \(k+x\) in fiber arguments. We identify labels at these two base points without folding them into a cell. In particular \(L_\sigma(k+x)=L_\sigma(k)+\sigma x I\), exactly.

Use the orthogonal projection \(\mathcal Q_x(k)=\mathcal Q\) onto the part of \(\mathcal Q_0(k)\) satisfying the physical constraint and the additional conditions
\[
     \Pi_s(k)y\in\operatorname{Ran}H_s^\circ(k)
          \quad\text{for each }s,\qquad
     \Pi(k)y\in\operatorname{Ran}H_l^\circ(k+x).                    \tag{F9}
\]
These intersections are measurable, e.g. by taking the kernel of the sum of squared constraint maps on the finite-dimensional range, with the identity on its complement. Crucially \(\Pi(k)\le P_{2l}(k+x)\), so only the discarded directions cost codimension even for the shifted test. The integrated cost of that constraint is still at most \(8\tau^2/l\) by translation of a periodic fiber trace. The other auxiliary constraints also cost together at most \(8\tau^2/l\) by geometric summation. Hence (F2),(F4) and \(\tau^2/l=2^{-300}t\) give
\[
       \|\mathcal Q\|_*^2\ge t,\qquad
                 \|\mathbb A(k)\Pi(k)\mathcal Q_x(k)\|\le 4l .     \tag{F10}
\]
The second assertion uses (F9) with the bound on the shifted \(\mathbb A\) and \(|x|\le l\).

For a fixed \(b\) define the positive operator
\[
      M(k)=\mathbb E_x\big[
          \Pi(k-x)\mathcal Q_x(k-x)\Pi(k-x)\big] .
\]
By (F9) this average is supported on \(H_l^\circ(k)\). On the other hand, (F4) and passage to the spectral representation of the two \(L_\sigma(k)\) bound it by \(36 t I/(2l\alpha)\). Indeed integration over even the full \(x\)-line of the scalar weight \(D_{t,\sigma}^{-1}Z_\sigma^{-2}\) gives \(1/\alpha\). Consequently
\[
                    M(k)\le 2^{12}\frac{t}{l}f_{3l}(\mathbb A(k)).
                                                                    \tag{F11}
\]
Only the average is needed at this narrow window. For larger windows (F4) and the unshifted conditions in (F9) directly give
\[
 \Pi_s\mathcal Q\Pi_s\le
       2^9(t/s)^{1+2\alpha} f_{3s}(\mathbb A),\qquad
 \Pi_\infty\mathcal Q\Pi_\infty\le36t I .                           \tag{F12}
\]
For instance the first operator has norm at most \(36(2t/s)^{1+2\alpha}\) and is supported on \(H_s^\circ\).

## 5. Comparing to the scalar evolution

Consider two discrepancy maps from the strip sum,
\[
    C=F^{1/2}(R^* V RJ-P V S),\qquad
    C_*=F^{1/2}(V S_0-\widetilde R P V S).
\]
The first has scalar output. The second has physical output. For TE, \(\widetilde R\) on the strip agrees with \(R\) on \(|z|\ge1/2\) and interpolates linearly between the values at \(z=-1/2,1/2\) for intermediate arguments. For TM it is one. Its norm is at most one, with axial Lipschitz bound 5 by differentiation away from the joins. On the strip
\[
                 F^{1/2}|\widetilde R-R|\le4l
\]
since \(|E|\ge 1-1/4-1/9\) on the changed region. In \(C_*\) all the input multipliers are independent of the axial momentum.

For either map \(C_\diamond=C,C_*\) we have the following free estimates for \(0<s\le2\).
\[
 \begin{split}
  \mathbb E_b\|C_\diamond f_{3s}(\mathbb A)^{1/2}\|_{\mathcal T,2}^2
                                      &\le 2^{30}\tau^2 l s ,\\
                 \|C_\diamond\|_{\mathcal T,2}^2
                                      &\le 2^{10}\tau^2 l .
 \end{split}                                                       \tag{F13}
\]
Indeed unfold as for (16) of NOTES.md, writing \(\xi=(p,z),\ \eta=\xi+q\) for input and output. Each factor apart from the filter, \(G\) and \(V_q\) has norm at most two. Dropping the input weight gives the second bound by summing over both signs and using \(\int F\le\pi^2 l\). For the first, on inactive inputs and on \(|z|>2\), \(f_{3s}(\mathbb A_\sigma)\le16s^2\), so these terms cost at most \(128\pi^2\tau^2 l s^2\).

On the remaining inputs \(f_{3s}(\mathbb A_\sigma)\le f_{9s}(E(\xi))\). The expected squared discrepancy factor, with the input strip indicator included, is at most
\(2^{12} D_q(\xi)\) with \(D_q\) as in (14) of NOTES.md. For \(C\) this is (14) itself. For \(C_*\) use that the proof there bounds also
\[
 \mathbb E_b\,{\bf1}_{p\in D}|R(\xi)-P(\eta)R(\eta)|^2
                              \le128D_q(\xi).
\]
In fact inside both strips with \(|E(\xi)|+|E(\eta)|<1/2\), the squared difference is at most \(2\sin\theta\le4|\det(\xi,\eta)|\) for the acute or zero angle there. Exits and the large-energy case use the same bounds. The replacement at the input by \(R^0_\sigma\) costs squared distance at most \(8|E(\xi)|\), by (F7)'s normalization bound and \(|z|+d\ge1/2\). At the output the squared distance caused by interpolation is at most \(8|E(\eta)|\) inside the strip. This proves the discrepancy estimate. The two-width version of (15) is
\[
 \int f_{9s}(E(\xi)) f_l(E(\eta))D_q(\xi)\,d\xi\le 2\pi^2(9s)l ,
\]
by exactly its two polar estimates and Jacobian substitution. Summing against \(|V_q|^2\) proves (F13).


We claim
\[
                          \|C\mathcal Q\|_*
                              \le2^{45}\tau\sqrt{lt}.             \tag{F14}
\]
By (F12),(F13), \(\|C\Pi_s\mathcal Q\|_*\le2^{20}\tau\sqrt{lt}(t/s)^\alpha\) and \(\|C\Pi_\infty\mathcal Q\|_*\le2^{10}\tau\sqrt{lt}\), using \(\mathcal Q^2=\mathcal Q\). The geometric sum over \(s\) costs a factor less than 100.

It remains to bound \(\|C\Pi\mathcal Q\|_*\). First replace \(C\) by \(R^* C_*\) in this expression. The error is the sum of
\[
       F^{1/2}R^* V(RJ-S_0)\Pi\mathcal Q,\qquad
       F^{1/2}(R^*\widetilde R-1)P V S\Pi\mathcal Q .
\]
For the first term, \(\|F^{1/2} V\|_{\mathcal T,2}\le\sqrt{2\pi^2 l}\,\tau\) allowing two vector components, and the last three factors together \((RJ-S_0)\Pi\mathcal Q\) have operator norm at most \(32l\) by (F7),(F10). For the second, use (F6) and \(4l\) from the interpolation estimate. Together these cost at most \(2^{10}\tau\sqrt{lt}\), since \(l^2=t\).

Now compare \(C_*(k)\Pi(k)\mathcal Q_x(k)\) to
\[
       \Phi_x C_*(k+x)\Pi(k)\mathcal Q_x(k),
             \qquad \Phi_x(\eta)=\sqrt{F(\eta)/F(\eta+x e_z)} .
\]
The output multiplier has norm at most 6. Indeed \(|E(\eta+x e_z)-E(\eta)|\le 2l|\eta|+l^2\). For \(|\eta|\le2\) use \((l^2+E(\eta)^2)^{1/2}\ge l\) and the triangle inequality, and for \(|\eta|\ge2\) use \(|E(\eta)|\ge|\eta|\). After the filter is accounted for, the sole difference of multipliers is the change of \(\widetilde R\) by at most \(5l\). The replacement costs at most \(500l\tau\sqrt t\) in the star norm by (F6).

By translating the periodic fiber trace, using nonnegativity and \(\mathcal Q_x^2=\mathcal Q_x\), the square of the star norm before the multiplier \(\Phi_x\) is
\[
  \mathbb E_b\mathcal T(C_* M C_*^*)
     \le 2^{12}(t/l)\,\mathbb E_b
        \|C_* f_{3l}(\mathbb A)^{1/2}\|_{\mathcal T,2}^2
     \le 2^{42}\tau^2 lt
\]
by (F11),(F13). This proves (F14). The shifted constraint at the input is important here. A bound on each input separately by the free window of width \(l\) would miss the factor \(t/l\) in this squared estimate.

## 6. Conclusion

With \(K_0=(G^{-1},G^{-1})\Xi\) extended by zero, \(K_0 S^*=P\). The same coordinate identity as (10) of NOTES.md gives
\[
      R^* B_l H RJ y
           = F^{1/2}(K_0\widetilde L y+J\mathbb A^2 y)- C y .
\]
Since \(F^{1/2}|\mathbb A_\sigma|\le2l\) on active inputs, the identity makes sense on \(D(\mathbb A)\). The first two terms on the right applied to \(\mathcal Q\) cost at most
\[
       4\sqrt2\,t\|\mathcal Q\|_*+2l\|\mathbb A\mathcal Q\|_* .
\]
The perpendicular part on the left before projection costs at most
\[
        l\|V R J\mathcal Q\|_*
         \le l(100\tau\sqrt t+4\|\mathbb A\mathcal Q\|_*)
\]
by (F6),(F7) and \(\|V\|\le1/2\). Thus (F6)–(F8),(F10),(F14) give
\[
 \begin{split}
     \tfrac1{16}\min(g,l)\sqrt t
       &\le\|B_l H R J\mathcal Q\|_* \\
       &\le 2^{14}\big[t+l(t+\tau)\big]\sqrt t
                       +2^{45}\tau\sqrt{lt}
        \ \le 2^{18}t\sqrt t .
 \end{split}
\]
The last step uses \(l=\sqrt t,\ \tau=2^{-150}t^{3/4}\). This contradicts \(g\ge2^{32}t,\ l>2^{45}t\), proving (F1).

## 7. Scope

The use of \(\|V\|_\infty\le1/2\) in (F7) and for absorption in (F8) explains the fixed material range in the theorem. No smoothness or minimum volume of any material is required. The theorem alone gives no lower bound with both a prescribed small filling and prescribed binary material values.

## 8. Tests

**Numerical.** [variance.py](scripts/variance.py) with [output](output/variance.txt) tests the variance dependence of the short time estimates, the physical and shifted constraints, the average of narrow projections, free discrepancy and output translation, and the summation and scale choices. In an early version, forming the short time remainder by subtraction lost precision at the smallest variances, with a ratio about \(1.000002\) at a bound of one. The recorded test evaluates the remainder from second order onward and compares also to subtraction in absolute error. For the common ingredients see [the strip tests](strip.md), [the weighted selection](directional.md) and [oriented.py](scripts/oriented.py) with [output](output/oriented.txt).


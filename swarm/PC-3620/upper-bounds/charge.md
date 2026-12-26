# A lower count from winding, and Fourier leakage in the planar problem

**Proved.** In two dimensions the angular winding argument can give a **lower bound on the number of states** even in the regime where there is no lower bound proportional to the window length. It also permits intermediate Fourier components, measured in a weighted square sum. The proof localizes the winding to two opposite arcs. Within those arcs an auxiliary operator varies slowly with a shift of momentum along the tangent. A regularized determinant calculation measures the total number of small singular values needed to account for the winding.

This is a quantitative companion to [winding.md](winding.md), independent of the counting argument in [uniform.md](uniform.md). Use (1) and the Fourier and trace conventions in [NOTES.md](NOTES.md) in dimension two. All assertions in §§1–5 here are **proved**.

## 1. Statements

Let \(H=-\Delta-1-W,\ W=eV,\ |V|\le1,\ e=\delta\), and use \(\mathcal T\) without a normalization by the reciprocal volume. Write
\[
 \begin{split}
   \vartheta(Q)&=\min(Q,\sqrt{2-Q})\qquad (0<Q<2),\\
   X_h(s)&=\sum_{s<|q|<2-s^2}
       |V_q|^2\min\{1/\vartheta(|q|),\,\vartheta(|q|)/h^2\}.
 \end{split}
\]
Write \(X_0\) for the same expression with only the first weight. For \(0<e\le 2^{-200}\), \(0<t\le e,\ \sqrt e\le s\le1\), put \(h=2^{66}e s/t\). If \(h\le 1/16\), then
\[
   \mathcal T\,{\bf1}_{[-t,t]}(H)
              +\frac{e^4}{t^2}X_h(s)
                      \ \ge\ 2^{-200} t^2/h^2 .                  \tag{C1}
\]
In particular if all transfers have length at most \(\sqrt e\) or at least \(2-e\), the count is at least \(2^{-332}t^4/e^3\) for \(2^{70} e^{3/2}\le t\le e\). This is compatible with the small counts in [density.md](density.md), and also applies to the original mass problem on \([1-2t,1+2t]\). Indeed in each fibre, for \(M=1+W\), sending a unit vector in the additive window to \(M^{1/2}x\) gives residual at most \(t/\sqrt{1-e}\) and norm at least \(\sqrt{1-e}\), by (1). Projection from these images into the mass window is injective.

For a gap in the original problem, in its centered units as in (1), for \(0< e\le1/2,\ \sqrt e\le s\le1\), we have
\[
       w\le 2^{110} e\left(s+(s^2 X_0(s))^{1/6}\right).           \tag{C2}
\]
In particular if \(X_0(\sqrt e)\le C e^{1+\beta}\) with \(0<\beta\le1\), we obtain power \(4/3+\beta/6\). Intermediate components may have arbitrary phases and need only satisfy the square-sum bound. In the small-contrast range a gap gives \(0<g=\operatorname{dist}(0,\sigma(H))\le e\), so take \(t=g/2\). If \(h>1/16\), (C2) follows from \(t<2^{70}es\) and \(w\le4g\). Otherwise (C1) gives \(t^6\le 2^{332} e^6 s^2 X_0(s)\). For the remaining contrasts (C2) follows already from (1).

## 2. A singular value estimate for a matrix field

Write \(k\) for a base momentum. We will use matrix fields \(A(k)\) that are identity plus a matrix on a finite list of labels locally in \(k\), covariant under reciprocal translations. They are \(C^2\) off the reciprocal lattice, with \(\|A\|\le5\). At the origin of the centered reciprocal parallelogram one label has a singular phase. More precisely, on the region where \(|p|<1/4\) for a label of momentum \(p=k+n\), its row and column are decoupled and its diagonal entry is a unit phase \(U(p)\) depending only on direction, with winding two about zero. The rest after removing the zero label is smooth near \(k=0\). For two perpendicular unit coordinate directions \(1,2\), suppose
\[
   \|\partial_1 A\|\le 2^{20}/t,\qquad
   \|\partial_2 A\|\le 2^{20}h/t
\]
when decoupled labels at \(|p|<1/4\) are omitted in the derivatives. Then with \(r_A(k)\) the number of eigenvalues of \(A^*A\) strictly below \(1/2\),
\[
                     \int_{\mathcal B} r_A(k)\,dk
                              \ge 2^{-56} t^2/h .               \tag{C3}
\]

Here is a proof requiring no index theorem. Let \(j(x)\) be zero through \(1/4\), one from \(1/2\), and \(10u^3-15u^4+6u^5\) with \(u=4x-1\) in between. Use \(l(x)=j(x)/x\), zero near zero. Thus \(|l|\le4,\ |l'|\le48\). Form
\[
 B=l(A^* A)A^*,\qquad a_i=\operatorname{tr}(B\,\partial_i A).
\]
All trace calculations are on a finite set on compact regions away from the punctures. The derivative of a \(C^1\) function of a Hermitian matrix acts entrywise in an eigenbasis by the divided differences of the function, using the ordinary derivative for equal inputs. This follows first for polynomials by the product rule, then by polynomial approximation of the derivative on a compact interval and integration. For clarity the uniform approximation can be obtained on \([0,1]\) by the polynomials \(\mathbb E f(S_n/n)\) for a binomial variable \(S_n\) of parameters \(n,x\), using uniform continuity and variance at most \(1/(4n)\). Rescale the interval and use the divided differences bounded by the derivative bound to pass to the limit in finite dimension. Thus the \(a_i\) are \(C^1\).

Consider \(D_i=\partial_i B+B(\partial_i A) B\) in input and output singular bases of \(A\). Its entries with both singular values squared at least \(1/2\) are zero. Indeed on this block the divided differences are those of the reciprocal, and the derivative is that of an inverse there. Explicitly for singular values \(s_l,s_m\) on this block and \(X=\partial_i A\) in the bases for \(A\), the derivative entry of \(B\) is
\[
 -\frac{s_m(s_l X_{lm}+s_m\overline{X_{ml}})}{s_l^2s_m^2}
                  +\frac{\overline{X_{ml}}}{s_l^2}
       =-X_{lm}/(s_l s_m).
\]
For all entries \(|(D_i)_{lm}|\le 2^{12}(|X_{lm}|+|X_{ml}|)\) by the derivative formula, \(\|A\|\le5,\ \|B\|\le2\). The Frobenius norm restricted to the rows or columns of any \(r_A\) indices costs at most \(\sqrt{r_A}\) times the operator norm, by the sum of squares. Consequently
\[
  |\partial_1 a_2-\partial_2 a_1|
    =|\operatorname{tr}(D_1\partial_2 A-D_2\partial_1 A)|
    \le 2^{16}r_A\|\partial_1 A\|\|\partial_2 A\| .               \tag{C4}
\]
Here the products with \(B\) cancel by cyclicity, and in each trace only the union of the low rows and columns enters. The decoupled unitary entries contribute zero to this difference, so can be omitted for the derivative bounds as stipulated.

The one-form with components \(a_i\) is periodic. Its integral around a sufficiently small positive circle at zero tends to \(4\pi i\), since the zero label contributes \(U^{-1}dU\) and the rest is bounded. Integrating (C4) over the reciprocal parallelogram with this disk removed proves (C3). Indeed opposite sides cancel, and the integral of the derivative difference equals the boundary integral by one-variable integration on slices in each coordinate (with oriented signs). This use of a count inside an integral also works for very small reciprocal cells.

## 3. Angular multipliers and a weighted commutator

Let \(\theta\) be uniform in \([0,\pi)\), and put \(n=(\cos\theta,\sin\theta)\). Use coordinate directions \(n,n^\perp\). Let \(x=\arg(p)-\theta\bmod\pi\) in \([-\pi/2,\pi/2)\). Put
\[
 U(p)=\exp(2\pi i\,\beta(4x/h+1/2)),\qquad
 J(p)=a_1(|p|)\,[1-j(2|x|/h)],\quad
 C(p)=a_2(|p|)\,[1-j(|x|/h)] ,
\]
where \(\beta(u)=10u^3-15u^4+6u^5\) on \([0,1]\), zero to its left and one to its right. The radial cutoffs are \(C^2\), between zero and one, with derivative at most 64 in modulus. Take \(a_1\) supported on \([1/2,3/2]\), one on \([5/8,11/8]\), and \(a_2\) supported on \([1/4,2]\), one on \([1/2,3/2]\), by the same quintic on transition intervals. Thus \(CJ=J\). The phase winds twice, is one outside \(|x|\le h/8\), and has derivative at most \(64/h\) in angle. The multipliers at zero can be defined arbitrarily for the integral estimates, with radial cutoffs zero there. Write
\[
 E(p)=|p|^2-1,\qquad v=2^{14}e,\qquad f(p)=\min(1,v/|E(p)|).
\]
All these multipliers, as in the other proofs, use the actual momentum of the label.

For \(Z=J\) or \(U\), decompose the commutator
\[
 [W,Z]=G+K,\qquad
 \|fG f\|\le 2^{34}e s/h,\qquad
 \mathbb E_\theta\|fK f\|_{\mathcal T,2}^2
                        \le2^{60}h e^4 X_h(s).                   \tag{C5}
\]
Both terms are bounded operators for fixed parameters. Here the norm on the first term is uniform on the fibres.

**Near directions.** Use the free radial groups \(b,c\) of §3 of [winding.md](winding.md) with bottom \(v\), and write \(m=\max(b,c)\), \(\rho=64(s+\sqrt m)\). For \(\rho\ge1\) put the whole block in \(G\), using norm at most \(2e\). Otherwise divide the doubled angle circle, with coordinate \(\exp(2i\arg p)\), into equal arcs of length between \(\rho\) and \(2\rho\). Include in \(G\) all pairs of arcs whose centers have chord distance at most \(5\rho\). For such pairs the chord distance between any two points is at most \(7\rho\), so the angular values of either multiplier differ by at most \(2^9\rho/h\), since \(64\cdot7<2^9\) and the angular distance modulo \(\pi\) is at most the chord length. The radial cutoff in \(J\) is one on these radial groups. Subtract a common value of \(Z\) on that pair from the two copies in the commutator, giving block norm at most \(2^{10}e\rho/h\). Each arc has at most 32 neighbors since chord distance bounds circle distance up to a factor \(\pi/2\). Thus the norm of this part of each radial block is at most \(2^{15}e\rho/h\) by Cauchy–Schwarz on the arc labels. Sum using \(\|f{\bf1}_b\|\le\min(1,2v/b)\) on group \(b\), \(\sum_b\|f{\bf1}_b\|\le3,\ \sum_b\sqrt b\|f{\bf1}_b\|\le6\sqrt v\), and \(\sqrt v\le 128s\). This gives at most \(2^{21}e(9s+36\sqrt v)/h\le 2^{34}es/h\).

**Far directions.** Place the other blocks in \(K\). Their chord distance \(D\) on that circle is greater than \(\rho\). The actual transfer \(q\) must have \(s<Q=|q|<2-s^2\). Indeed shorter transfers or lengths at least \(2-s^2\) give \(D\le 16(s+2\sqrt m)\) by the geometry in (V6). For fixed endpoint momenta, the expected square of the difference of the two values of \(Z\) is at most \(2^{12}h\min(1,D^2/h^2)\), by the derivative bound, the phase bound and the probability that at least one endpoint is in the support of the angular variation.

Use coordinates \(p=(x',y)\) with first axis along \(q\), \(E'=E(p+q)\). Then
\[
   x'=(E'-E-Q^2)/(2Q),\qquad
   y^2=1-Q^2/4+(E+E')/2-(E'-E)^2/(4Q^2),\qquad
   D=2Q|y|/(|p|\,|p+q|).
\]
On the far blocks we have
\[
             4Q|y|\ge\vartheta(Q),\qquad D\le12\vartheta(Q).
\]
In fact if \(Q\le1\), then \(D\le3Q\) and \(Q>16\sqrt m\). Thus \(|x'|\le1/2+m/Q\) and \(|y|>1/2\). For \(Q\ge1\), \(D\le5|y|\) gives \(y^2\ge100m\), so the formula for \(y^2\) puts it between \((2-Q)/2\) and \(2(2-Q)\). The Jacobian to \(E,E'\) is \(4Q|y|\) and it has at most two preimages off the axis. Unfolding the squared norm, the integral for this transfer apart from \(|W_q|^2\) is at most
\[
   2\cdot 2^{12}\cdot 144h\min(1/\vartheta,\vartheta/h^2)
                               (4v)^2 ,
\]
since the integral of \(\min(1,v/|E|)^2\) on the line is \(4v\). Each ordered pair of momenta occurs in only one block. This proves (C5).

## 4. Controlling switches without an assumed spectral gap

Use the notation
\[
 \begin{split}
 H_0&=-\Delta-1,\qquad H_c=H_0-C W C,\qquad a=t/128,\\
 F(\lambda)&=\tfrac12(1-\lambda/\sqrt{\lambda^2+a^2}),\qquad
 P={\bf1}_{(-\infty,0)}(H),\quad P_t={\bf1}_{[-t,t]}(H),\\
 Y_t&=\mathcal T P_t+e^4 X_h(s)/t^2 .
 \end{split}
\]
The free energies tend to infinity along the lattice, uniformly on a bounded fundamental domain. Hence the spectral counts used here are finite, by testing on the complement of finitely many low free labels with the bounded potential. For each of
\[
 [F(H),U],\qquad F(H_c)J-JF(H),\qquad [F(H_c),J]
\]
there is a decomposition \(D+L\) with
\[
 \|D\|\le2^{-12},\qquad
 \mathbb E_\theta\|L\|_{\mathcal T,2}^2
                   \le2^{80} h e^4 X_h(s)/t^2.                 \tag{C6}
\]
Here and below small operator norms are uniform in direction and fibre. To prove this let \(R_{X,b}=(X-i b)^{-1}\) for self-adjoint \(X\). The integral formula is
\[
 F(X)Z-ZF(Y)=\frac1{2\pi}\int_0^\infty
  \sum_{\nu=\pm1} R_{X,\nu b}(XZ-ZY)R_{Y,\nu b}\,dy,\qquad
                           b=\sqrt{y^2+a^2}.
\]
In these three cases \(X,Y\) have the same domain, preserved by \(Z\). The middle factor is respectively \(-[W,U],-C[W,J],-C[W,J]C\) by \(CJ=J\). The formula follows by integrating the pair of resolvents for each spectral value, with strong convergence of the paired integral by bounded convergence, then using the inverse difference identity. The displayed integral of products converges in norm.

For \(y\ge v\) the direct bound after integration is \(2e/(\pi v)\). On the remaining interval we use
\[
                 \|f^{-1} R_{X,\nu b}\|\le4/b .
\]
Indeed \(b\le2v\), \(\|H_0 R_{X,\nu b}\|\le1+e/b\), and \(f^{-1}=\max(1,|H_0|/v)\). Use adjoints on the other side. Thus in each of the norms of (C5), including the square root of the expected squared norm, the corresponding product integral costs a factor at most \(16\int_0^v (\pi b^2)^{-1}\,dy\le8/a=2^{10}/t\) applied to the weighted bound. The additional \(C\)'s commute with the weights. Since \(2^{44}es/(ht)=2^{-22}\), this proves (C6).

In passing from the smooth to the sharp switch, the complement of \(P_t\) gives
\[
             \|(F(H)-P)(I-P_t)\|\le a^2/(4t^2).
\]
On \(P_t\), the factor \(U-I\) gives a gain in the average. For a fixed matrix field \(S\) independent of \(\theta\),
\[
  \mathbb E_\theta\|(U-I)S\|_{\mathcal T,2}^2
                    \le4 h\|S\|_{\mathcal T,2}^2
\]
by the lengths of the arcs, and similarly on the right by adjoints. Take \(S=(F(H)-P)P_t\), with squared norm at most \(\mathcal T P_t\). In the commutator use \(U-I\) on both terms of this error. Thus
\[
 [P,U]=D'+L',\qquad \|D'\|\le2^{-10},\qquad
         \mathbb E_\theta\|L'\|_{\mathcal T,2}^2\le2^{85} hY_t . \tag{C7}
\]

## 5. A detector with a bounded tangential derivative

Take a radial cutoff \(b_0(p)\) equal to one on \([3/4,5/4]\) in radius, zero outside \([5/8,11/8]\), as in §3, and \(a_0=(1-b_0){\bf1}_{|p|<1}\). Define
\[
  \Phi=a_0+b_0 F(H_c),\qquad
  A=I+(U-I)\Phi,\qquad A_0=I+(U-I)P .
\]
We first verify that (C3) applies to \(A\) in directions \(n,n^\perp\). The entry for \(|p|<1/4\) is decoupled and equals \(U(p)\). The field is covariant, \(\|A\|\le 5\). Off the support of \(C\), \(H_c\) is diagonal and decoupled. The computation of \((U-I)b_0 F(H_c)\) uses only a locally fixed finite set of labels with \(|p|\le3,\ |x|\le h\), since both the support of \(C\) and that of \((U-I)b_0\) are inside the strict bounds with \(|p|\ge1/4\). For example include at a base point all labels in the closures of these supports, and enlarge to a neighborhood small enough that no other label can enter. All the other terms in \(A-I\) are diagonal with compact momentum support.

On this finite set the derivatives of \(H_c\) along \(n,n^\perp\) have norm at most \(8,8h\), respectively. In fact the free derivative bounds are \(6,6h\). The cutoff derivative costs at most \(128/h\), and \(256 e/h\le h\) by \(h\ge2^{66}\sqrt e\). This lower bound follows from \(t\le e,\ s\ge\sqrt e\). The integral in §4 with \(Z=I\) bounds the derivative of \(F(H_c)\) by \(1/(2a)\) times the respective bounds for \(H_c\). It also gives \(C^2\) regularity by the inverse derivative formula on that finite set, whose derivatives are locally bounded, with integrable majorants proportional to \(b^{-2}+b^{-3}\). Away from the omitted decoupled entries, \(U\) has derivative at most \(256/h\le 256h/t\) since \(h^2\ge t\). This proves the derivative bounds in §2.

Next we claim
\[
 A-A_0=D''+L'',\qquad \|D''\|\le2^{-8},\qquad
         \mathbb E_\theta\|L''\|_{\mathcal T,2}^2
                                      \le2^{90} hY_t .          \tag{C8}
\]
Let \(B_\theta=(U-I)b_0\). By the cutoff choices \(B_\theta J=B_\theta\), so
\[
 B_\theta(F(H_c)-F(H))=
        B_\theta\big((F(H_c)J-JF(H))+(JF(H_c)-F(H_c)J)\big).
\]
Apply (C6) to the two differences. The change from \(F(H)\) to \(P\) in \((U-I)F(H)\) is controlled just as for (C7), with only one error term.

For the remaining radial error,
\[
                     \|a_0+(b_0-1)F(H)\|\le 2^{-12}.
\]
Indeed the projections for \(H_0\le -7/16\) and \(H\ge-1/4\) have product of norm at most \(16 e/3\), and likewise for \(H_0\ge 9/16\) and \(H\le1/4\). For the first pair with projections \(P_0,P_1\) respectively, differentiate \(P_1\exp(-uH)\exp(uH_0)P_0\). Its norm tends to zero at infinity and the derivative has norm at most \(e\exp(-3u/16)\) by \(H_0-H=W\). Integrate from zero, and for the second pair reverse the signs. These calculations can be made first on bounded spectral intervals on both sides and then by strong convergence. Now use the scalar switch error at energies separated from zero by \(1/4\), at most \(4a^2\), on the complementary subspaces. The regions \(|p|\le3/4\) and \(|p|\ge5/4\) are exactly those where the radial error can be nonzero, with \(1-F(H)\) used for the former and \(F(H)\) for the latter, each with multiplier bounded by one. This proves the stated bound and, by the triangle inequality with \(\|U-I\|\le2\), (C8).

At almost every fibre omit the right singular spaces above \(1/32\) of both \(L'\) and \(L''\). Their summed dimension is at most \(2^{10}\) times the sum of their squared Hilbert–Schmidt norms. On the orthogonal complement, for a unit vector \(z\), both \(\|[P,U]z\|\) and \(\|(A-A_0)z\|\) are at most \(1/16\). Since
\[
 A_0z=(1-P)z+UPz,\qquad
         \|(1-P)UPz\|\le\|[P,U]z\|,
\]
we get \(\|Az\|\ge\sqrt{1-2/16}-1/16>1/\sqrt2\). Thus the low singular count \(r_A\) is at most the omitted dimension by intersection of subspaces. Integrating, then averaging in \(\theta\), (C3), (C7) and (C8) give
\[
      2^{-56}t^2/h\le \mathbb E_\theta\int_{\mathcal B}r_A(k)\,dk
                              \le 2^{102}hY_t .
\]
This proves (C1) with room in the constant.

## 6. Checks and limitations

**Numerical.** The program check_charge.py and its output test the cutoff and angle geometry, singular value regularization with repeated zero eigenvalues, the charge integral of a vortex and of the free detector, the smoothed projection identity, and the estimates in the transition to the angularly restricted operator. An initial sign error in the integral test was corrected by using the inverse difference identity. A direct finite difference for the derivative was noisy and the recorded test uses Richardson extrapolation.

**Heuristic / limitation.** The cost of the intermediate transfers in (C1) can exceed the right side at the conjectured scale. A small angular support of the detector reduces the cost on both ends of the estimate. I have no uniform improvement of the \(4/3\) gap power from this method. The proof uses only the prerequisites listed in NOTES.md, with the elementary angular partition and gate geometry of [winding.md](winding.md).

## 7. Linear lower counts at fixed fractions of the grating scale [proved]

There is a distinction between the example of [density.md](density.md), which uses extra low-frequency gratings, and a ring of separated gratings alone. In the latter case one can retain a linear lower count at **every fixed fraction** of the scale \(r^2\) in (V2). Here is a version allowing a small additional potential as well.

Assume \(0<r\le 2^{-180}\) and \(W=W_R+W_S\) with real summands such that

* \(W_R\) satisfies (V2) of [winding.md](winding.md), including its mean and angular mass bounds.
* \(\|W_S\|_\infty\le r^2\) and \((W_S)_q=0\) unless \(|q|\le r\) or \(|q|\ge 2-r^2\).

Let \(H=-\Delta-1-W,\ 0<t\le r^2,\ r\le h\le1/16,\ L_h=1+\log_2(h/r)\). Then
\[
         ht\ge 2^{137} r^3 L_h
       \quad\Longrightarrow\quad
       \mathcal T{\bf1}_{[-t,t]}(H)\ge 2^{-200}t^2/h^2 .         \tag{C9}
\]
In particular, for fixed \(0<\kappa\le1\) take \(t=\kappa r^2\) and \(h=2^{155}r\kappa^{-1}\log_2(2/\kappa)\). For all \(r\) as above with this \(h\le 1/16\), one has \(L_h\le 158\log_2(2/\kappa)\). Thus
\[
          \mathcal T{\bf1}_{[-t,t]}(H)\ \ge\
         \frac{2^{-510}\kappa^3}{\log_2^2(2/\kappa)}\, t .
\]
The same lower bound applies to the mass interval of radius \(2t\), as in §1, since \(\|W\|\le9r\). Taking \(h=1/16\) in (C9) also gives the order of (V3) for the enlarged class.

We prove (C9) by showing that the three differences in (C6) now have operator norm at most \(2^{-12}\), with no additional term. Retain \(a=t/128\) and the angular operators from §3 using this new \(h\). For \(y\le1\) use radial groups of bottom
\(v=\max(m,y),\ m=2^{60} r^2\). Write \(Q_b\) for these groups and \(w_b=\min(1,\sqrt b/h)\). For \(Z=U,J\) we have
\[
 \begin{split}
 \|Q_b W Q_c\|&\le 2^8 r(bc)^{1/4},\\
 \|Q_b [W,Z] Q_c\|&\le 2^{22} r(bc)^{1/4}(w_b+w_c).
 \end{split}                                                    \tag{C10}
\]
For \(W_R\) use the absolute row and column estimates in (V7), multiplying for the second line by the maximum variation of \(Z\). If \(\max(b,c)\ge h^2\) use 2. Otherwise \(J\)'s radial factor is one and the doubled angle changes in chord distance by at most \(64\sqrt{\max(b,c)}\) by (V6), giving variation at most \(2^{12}(w_b+w_c)\). For \(W_S\) its norm suffices except on the second line with \(\max(b,c)<h^2\). Use the same chord bound, now with the possible short transfers too, and the arc partition of §3 with \(\rho=64\sqrt{\max(b,c)}\). For \(\rho<1\) all nonzero entries are in the near pairs, hence the bound \(2^{15}r^2\rho/h\). For \(\rho\ge1\) use \(2r^2\) directly. Since \(r^2\le r(bc)^{1/4}\), these estimates give (C10). They also apply with contractions \(C\) on either side.

For \(X=H,H_c\) and \(\|u\|\le1\) write \(z=(a+y)R_{X,\pm\sqrt{a^2+y^2}}u\), \(z_b=\|Q_b z\|\). We have \(\|z\|\le\sqrt2,\ \|Xz\|\le a+y\). Thus with \(S=\sum_b b^{1/4}z_b\) we get
\[
      z_b\le 4v/b+2^9 r b^{-3/4}S\quad (b>v),\qquad
      S\le16 v^{1/4}+2^{11} r v^{-1/2} S\le32 v^{1/4}
\]
where the final bound follows by absorbing the term in \(S\), just as in §5 of [winding.md](winding.md). More explicitly \(2^{11}r/\sqrt v\le2^{-19}\). Also, if \(v\le h^2\),
\[
 S_w=\sum_b b^{1/4}w_b z_b
              \le \big(32 v^{3/4}+2^{17}r L_h v^{1/4}\big)/h .
\]
For the free terms, use \(w_b\le\sqrt b/h\) and \(\sum b^{-1/4}\le7v^{-1/4}\). For the others,
\(\sum w_b/\sqrt b\le8 L_h/h\) since there are at most \(1+2\log_2(h/r)\) groups at \(b\le h^2\) and a geometric tail above. For \(v>h^2\) just use \(S_w\le S\). Crucially this truncates the logarithm at the angular aperture.

Consequently the resolvent products in §4 for the three differences are bounded, after multiplying by \((a+y)^2\), by
\[
    \begin{cases}
      2^{46} r(v+r L_h\sqrt v)/h & v\le h^2,\\
      2^{35} r\sqrt v & v>h^2,\quad y\le1 .
    \end{cases}
\]
This is (C10) applied to the two vectors, costing the two products of \(S\) with \(S_w\). Here \(m\le h^2\) by the assumption in (C9). The integrals against \((a+y)^{-2}dy\) of \(v,\sqrt v\) through \(h^2\) are bounded respectively by \(m/a+\ln(h^2/m),3\sqrt m/a\), by splitting at \(m\). The corresponding integral of \(\sqrt y\) from \(h^2\) to 1 is at most \(2/h\). Above 1 bound the integral of the original products by \(18r\). Substituting \(a=t/128\), \(t\le r^2\), gives a total at most \(2^{122}r^3 L_h/(ht)\le2^{-12}\).

For the derivative estimate of §5 use the angular support at **both** copies of \(C\), including the differentiated one. For \(W_R\) a nonconstant contributing transfer has perpendicular component at most \(2h\), since \(|p|\le2\) and \(|x|\le h/2\) at each end. With length at least \(2-r^2\) its direction is within \(2h\) of \(n\) or \(-n\), by the sine bound. The absolute mass of these transfers and the constant term is at most \(9rh\) by (V2). For \(W_S\) use its norm. Thus the derivative cost of \(C W C\) is at most \(2^{13}r\le h\). The other derivative estimates apply since \(t\le h^2\), and the radial errors are still small by \(\|W\|\le9r\). Now apply (C7)–(C8) with \(Y_t=\mathcal T P_t\) and the result follows from (C3).

**Numerical.** The further checks in check_ring_count.py address the doubled angular gates, row sums, truncated dyadic sums and the dependence on the fraction \(\kappa\). See also check_charge.py and check_winding.py.

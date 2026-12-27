# Exact infinite-time localization with a heavy tail of weak couplings

**Proved, unconditional.** This part proves all-time memory and constructs a complete family of conserved spins in the kicked model for an open family of kick and bond strengths. It uses a special **disorder distribution**. For example, take iid nonzero bonds with a sufficiently heavy tail of \(\log\log(1/|J|)\) at the weak end, iid uniform longitudinal fields and a constant nonzero transverse kick. The disorder law is singular in the sense of an unbounded density near zero. The bonds can have an absolutely continuous law, and no bond need be zero. The key point is that the system can be diagonalized by successively joining intervals on scales where a crude but unconditional many-body eigenvalue estimate suffices. No level-statistics assumption, static localization theorem, or spatial combinatorics from the other appendices is used here. I do not obtain this conclusion for a uniform bond law with uniform kick by this argument.

## 1. Model, parameters and result — **proved**

Use NOTES §1, finite open chains or the infinite line, with the field density and support bounds \(M,H\) there. The joint field vector is independent of the joint vector of bonds, kicks and marks described below. Suppose \(|g_x|\le g_{\max}<\pi/2\). Take one of the following versions.

* **Bonds.** There are independent marks \(0<A_e\le1\) on bonds \(e\). The bounded bond angles satisfy \(|J_e|\le C_J A_e\), and the kick can be spatially uniform. The angles and the marks can be conditioned on jointly before sampling the fields. For example take \(J_e=\lambda A_e\) with \(\lambda\ne0\).
* **Sites.** Instead put independent marks \(0<A_x\le1\) on sites, with \(|g_x|\le C_g A_x\). The bond angles can have ordinary bounded densities, even supported away from zero, or be deterministic. This version allows a global kick whose local strength has quenched spatial variation.

In either case suppose that uniformly for the indicated marks
\[
     \Pr\{ A\le \exp(-\exp y)\}\ \ge\ c\,y^{-\alpha},
         \qquad y\ge y_0,\qquad 0<\alpha<1,\quad c>0 .            \tag{W1}
\]
This is a condition directly on input couplings. It places no test on a Hamiltonian, a spectrum or a dynamical quantity. In particular it can be imposed independently of disorder in \(h\).

An explicit example for the bond version is to let \(Y\) have \(\Pr(Y>y)=y^{-\alpha}\) for \(y\ge1\), and put \(A=\exp(e-\exp Y)\). One can also sample this mark with probability \(p\in(0,1)\) and sample uniformly on \((0,1)\) otherwise, independently per bond. Indeed the first component has the probability \([\log(e+\exp y)]^{-\alpha}\) in (W1) at positive \(y\). One obtains an open parameter set, for example
\[
 h_x\sim {\rm Unif}[-\pi,\pi],\qquad
 0<\lambda<1,\quad 0<p<1,\quad 0<\alpha<1,\quad
                       0<g_x=g<1 .                              \tag{W2}
\]
Varying the field law and the individual amplitudes within the stated bounds also works. All bonds in (W2) entangle spins for almost every sample, and every site is kicked. The uncoupled-in-time reference before applying the transverse drive has exactly conserved \(Z_x\)'s. The period can be fixed at one as in NOTES.

**Theorem W.** In both versions, almost surely the following statements hold simultaneously on the infinite line.

1. There is a trace-preserving automorphism \(\mathcal W\) of the norm closure of local observables. For any fixed finite interval \(I\), both \(\mathcal W\) and \(\mathcal W^{-1}\) send every operator \(O\) on \(I\) to within
   \[
                         C|I|\|O\|\exp(-e^{c' r})               \tag{W3}
   \]
   of an operator supported within distance \(r\) of \(I\), for every sufficiently large \(r\). The onset can be random and depend on \(I\). For a fixed \(I,r\) the bound fails with probability at most \(C|I|\exp(-c' r^{1-\alpha})\). These estimates also hold uniformly in finite volume.
2. \(Q_x=\mathcal W(Z_x)\) are commuting, exactly conserved Hermitian involutions, with zero trace for every product on a nonempty finite set of distinct indices. Let \(\mathcal D\) be deletion of off-diagonal entries in the original \(Z\) basis, extended from local operators by contractivity. The **operator norm** stroboscopic Cesàro limit exists on every observable, and equals
   \[
                  \mathcal W\mathcal D\mathcal W^{-1}(O).
                                                                    \tag{W4}
   \]
   In particular the invariant algebra is precisely the image of the diagonal algebra.
3. The memory from NOTES §1 at **every** site is strictly positive,
   \[
       {\cal M}_j=\|\mathcal D\mathcal W^{-1}(Z_j)\|_{2,\tau}^2>0.   \tag{W5}
   \]
   In addition, for sufficiently small maximum kick \(g\) the quantitative estimates
   \[
      \Pr\!\left\{\sup_{n\in\mathbb Z}(1-C_j(n))>C g^{5/4}\right\}
                                \le C g^{1/8}\log(1/g)             \tag{W6}
   \]
   hold uniformly including finite chains. For uniform fields on \([-\pi,\pi]\) and uniform positive kick \(g\) in the bond version,
   \[
       \mathbb E\sup_{1\le N<\infty}|L_N-F_N|\le Cg^{1+1/50},
       \qquad \mathbb E{\cal M}_j=1-\sin g+O(g^{1+1/50}).            \tag{W7}
   \]
   See RESONANCE §A for the definitions. These last two quantitative results use the short-chain theorems in NOTES and RESONANCE, respectively. The qualitative conclusions 1–3, including strict positivity, are independent of those arguments and hold without smallness of \(g\) beyond \(g_{\max}<\pi/2\).

The robustness here includes changes of the amplitudes in (W2), arbitrary changes of the individual kick angles below the uniform ceiling independent of the longitudinal fields, and keeping a positive fraction of bonds with the stated lower tail. Section 7 allows further noncommuting random gate perturbations. A perturbation that eliminates the lower tail, for instance a positive constant added to all positive bonds in (W2), need not satisfy the hypotheses. This is a restriction on the class of disordered systems in which the theorem gives a phase.

## 2. A volume-dependent level estimate — **proved**

This elementary estimate is deliberately very weak in the volume. For \(R\ge1\) set
\[
                s_R=\exp[-(R+1)^3 4^R],\qquad a_R=s_{2R}^{\,4}.    \tag{W8}
\]
Fix a physical free interval of \(n\) sites, \(1\le n\le R\), and allow arbitrary additional fixed longitudinal angles from boundary conditions. Write \(U\) for its period and \(D=2^n\). There are \(c_1,C>0\) such that
\[
 \Pr_h\left\{\min_{i\ne j}|z_i-z_j|<s_R
          \quad\text{or}\quad
          \min_{x\ {\rm in\ interval}}|D^{-1}{\rm Tr}(U Z_x)|<s_R
             \right\}\le C\exp(-c_1 R^2),                          \tag{W9}
\]
where \(z_i\) are the eigenvalues. This is uniform in the kicks, bonds and boundary shifts under the assumptions above.

### 2.1. A nonzero coefficient

Put \(u_x=e^{-ih_x}\), let the spin labels \(s_i\in\{\pm1\}^n\) be in lexicographic order with \(+\) first, and write
\[
 U=K\,{\rm diag}(d_i u^{s_i}),\qquad K=\bigotimes_x e^{-ig_x X_x},
 \qquad |d_i|=1 .
\]
The normalized trace with \(Z_x\) inserted has a coefficient of modulus at least \((c_0/2)^n\), where \(c_0=\cos g_{\max}>0\). Indeed every label gives such a distinct monomial, with absolute coefficient \(D^{-1}\prod_y|\cos g_y|\).

The discriminant \(P=\prod_{i<j}(z_i-z_j)^2\) is a Laurent polynomial with exponent in each \(u_x\) bounded in modulus by \(d=D(D-1)\). To see this, it is symmetric and homogeneous of degree \(d\) in the roots. Expressing it in elementary symmetric functions gives a polynomial of weighted degree \(d\) with the \(r\)-th function of weight \(r\). This elementary reduction follows by removing the leading symmetric monomial in lexicographic order at each step, using powers of the elementary symmetric functions. Those functions of the roots are sums of principal minors, homogeneous of degree \(r\) in the entries. This proves the bound.

In fact \(P\) has a coefficient of modulus at least
\[
                                    c_0^{nd}.                       \tag{W10}
\]
First, the leading principal minors of \(K\) are nonzero. Each one-site matrix has a lower-diagonal-upper factorization, with unit triangular factors and diagonal entries \(\cos g_x,1/\cos g_x\), by elimination and determinant one. The tensor product gives the same factorization in the stated order. Hence the determinant of the leading \(r\) by \(r\) submatrix is the product of the first \(r\) pivots \(\prod_x(\cos g_x)^{s_{i,x}}\), and has modulus at least \(c_0^{nr}\).

To compute the coefficient, substitute \(u_x=t^{2^{n-x}}\) in site order \(1,\ldots,n\), with real \(t\to\infty\). The integers \(w_i=\sum_x2^{n-x}s_{i,x}\) decrease strictly. The \(r\)-th elementary symmetric function has leading term
\[
   b_r t^{w_1+\cdots+w_r},\qquad
   b_r=\det K_{[1,r],[1,r]}\prod_{i=1}^r d_i,\quad b_0=1 .
\]
Only the leading set of columns can achieve that weight. The eigenvalues can thus be enumerated as
\[
                       (b_i/b_{i-1}+o(1))t^{w_i}.
\]
Indeed substitute \(z=t^{w_i}v\) in the characteristic polynomial. The powers of \(t\) for consecutive coefficients change by \(w_r-w_i\) as \(r\) increases from \(r-1\) to \(r\). After division by the highest power the limit is
\((-1)^{i-1}v^{D-i}(b_{i-1}v-b_i)\).
The simple nonzero root persists by the implicit function theorem in \(1/t\), and the \(D\) roots thereby found have distinct asymptotic scales. It follows that the leading coefficient of the substituted discriminant is \(\prod_{r=1}^{D-1} b_r^2\). To verify that this comes from one multivariate monomial, retain the free phases \(u_x=\omega_x t^{2^{n-x}}\), \(|\omega_x|=1\). The result just computed acquires only the monomial factor \(\prod_{r<D}\prod_{i\le r}\omega^{2s_i}\) at that power of \(t\). This holds for all phases, so uniqueness of Fourier coefficients proves (W10), with no possible cancellation under the substitution.

### 2.2. A polynomial sublevel bound

Here and in §7 we use the following elementary estimate. Consider a Laurent polynomial in \(m\) independent angles of maximum absolute exponent \(d\ge1\) in each. In each variable take either a Fourier coefficient, for a variable with density and support bounds \(M,H\), or evaluation at a point of a prescribed interval of length \(l\le\pi\), for a variable with density bounded by \(M'/l\) on that interval. Suppose the resulting scalar has modulus at least \(b>0\). Then for \(0<\delta<b\),
\[
                 \Pr\{|P|\le\delta\}\le
          C m(2d+1)(\delta/b)^{1/(2dm)} .                           \tag{W11}
\]
To prove the one-variable estimate, multiply by a monomial to obtain degree at most \(q=2d\). On any interval of length \(l\le\pi\) with sublevel set of positive length \(v\), choose \(q+1\) points of that set separated by at least \(v/(2(q+1))\). Greedily deleting symmetric intervals of that radius suffices. Their chords are separated by at least \(v/(\pi(q+1))\). Lagrange interpolation on these nodes bounds the polynomial on the whole circle by \((q+1)\delta(2\pi(q+1)/v)^q\). This bounds the modulus of any coefficient. For evaluation within the interval replace 2 in the numerator by \(l\) using the chord upper bound. Solve for \(v\) and use the density bound, covering the field support by a fixed number of arcs if needed. The factor \((q+1)^{1/q}\) is at most 2. For several variables, progressively replace the chosen functionals by the actual angles. Use thresholds \(b(\delta/b)^{j/m}\) at step \(j=0,\ldots,m\). At the first step crossing to a value at most its threshold from a value at least the previous one, apply the one-variable estimate conditionally on the preceding angles. Sum over the \(m\) choices. This proves (W11).

If a chord gap is below \(s_R\), then \(|P|\le 2^{d-2}s_R^2\). Use (W10)–(W11), \(d\le4^R\), \(m=n\le R\). The logarithm of the upper bound is at most \(C(R+1)-c_2 R^2\) for some \(c_2>0\) and large \(R\). For instance the negative term from \(s_R^2\) is \(-(R+1)^3 4^R/(dm)\) whereas the positive term from \(c_0^{-nd}2^d\) is bounded. The trace case with exponent bound 1 and scalar lower bound \((c_0/2)^n\) is stronger, even summing over \(x\). Adjust constants for bounded \(R\) to obtain (W9). The estimate also implies almost sure simplicity on each fixed interval.

## 3. Nested partitions and finite changes of basis — **proved**

Use scales \(R=1,2,4,\ldots\). At scale \(R\) a mark at most \(a_R\) gives a cut. Delete its bond in the bond version. In the site version set its kick to zero and call the site a wall. The marks are strictly positive and \(a_R\downarrow0\), so cuts can only disappear and every fixed cut eventually disappears. Let \(\alpha_R\) denote the physical Heisenberg step with these deletions. For each local observable \(\alpha_R\) eventually agrees with the true step, by finite propagation, and hence it converges in norm on each observable by isometry.

In the bond version let \(B\) denote a connected component after deletion. In the site version let \(B\) denote a nonempty interval between consecutive walls, excluding them, using a physical end if present. Write \(\partial B\) for the set of its neighboring walls, empty in the bond version, and \(\bar B=B\cup\partial B\). Fix signs \(\sigma\) on \(\partial B\). The part of the period on \(B\) is \(U_{B,\sigma}\) of §2, with field shifts from neighboring walls, each shift being a bond times its wall sign. The remaining factor of the period is diagonal on the walls alone, from their fields and bonds with both endpoints on walls. This factorization holds because the kicks on the walls have been deleted. It also describes the action on local operators on the line, with products over disjoint interiors which may share diagonal control sites. In particular, the step can be diagonalized on the components in fixed wall sectors. We denote their eigenvalues, indexed by interior spin configurations \(z\), by \(\lambda_{B,\sigma}(z)\).

By (W1) and (W8), a location is a cut with probability at least \(c_3 R^{-\alpha}\), for all sufficiently large \(R\), since \(\log(4(2R+1)^3 4^{2R})\le C R\). Consequently, for each scale, almost surely all components are finite. The probability that some \(B\) with \(x\in\bar B\) has length above \(R\) is at most \(C\exp(-c_4 R^{1-\alpha})\). On at least one side of \(x\) a run of at least \(\lfloor R/2\rfloor-1\) consecutive marks would have to escape deletion. Use independence and \(1-v\le e^{-v}\), and allow both sides. In a finite volume this bound can only improve at a physical end.

Call the scale good at \(x\) if all \(B\) with \(x\in\bar B\) have length at most \(R\) and satisfy both lower bounds \(s_R\) in (W9) in **all** their boundary sectors. There are at most two such components per site, each with at most four sectors. Condition on the marks, kicks and bonds in (W9). Thus
\[
 \Pr\{\text{some scale }R'\ge R\text{ is not good at every }x\in I\}
                    \le C|I|\exp(-c_5 R^{1-\alpha})                \tag{W12}
\]
for dyadic \(R\) and any finite interval \(I\). Here failure means at least one bad site and scale. Sum the stretched exponential over doublings, using for example \((2^j)^{1-\alpha}\ge 1+j(1-\alpha)\log 2\). Almost surely, for every finite \(I\), all sufficiently large scales are good throughout \(I\). The assertion follows by taking the increasing union over \(R\) and then a countable intersection.

### 3.1. Joining components

At the first scale diagonalize each \(U_{B,\sigma}\) arbitrarily, and at all scales use diagonalizers whose columns are the eigenvectors in the original basis, in the indicated order of spin labels. Write \(W_{B,\sigma}\) for such a matrix and \(W_B\) for the unitary on \(\bar B\) acting by it in each wall sector. At each scale the \(W_B\)'s commute. Their product defines the automorphism \(\mathcal W_R(O)=W O W^*\). On a local \(O\) only the finitely many factors whose extended intervals meet its support can matter, since they commute with one another. The inverse has the same locality description.

Pass from \(R/2\) to \(R\) for \(R>1\). At each new component \(B\), start with the old basis obtained by grouping the preceding components inside \(B\), retaining the original sign basis at any removed wall. In a fixed sector \(\sigma\) of the walls still on \(\partial B\), denote the resulting matrix by \(W^0_{B,\sigma}\). It diagonalizes \(U^0_{B,\sigma}\), the new period on \(B\) with the just-restored interactions or kicks still absent. In the site case the matrix is block diagonal in the removed wall signs. The old eigenvalue in each configuration is the product of the old interior eigenvalues with the diagonal wall factors in that configuration, including any boundary shifts of the removed walls. In the bond case it is just a product. This grouping is exact because the former controls are inside \(\bar B\) and any remaining external control is diagonal. Including those controls, the product of \(W^0_B\)'s is precisely the preceding change of basis.

At a good component,
\[
      d_R:=\|U_{B,\sigma}-U^0_{B,\sigma}\|
                    \le C R a_{R/2}=C R s_R^4.                   \tag{W13}
\]
This uses the telescoping bound on a product of unitaries and \(\|e^{-ivP}-1\|\le|v|\) for a Hermitian contraction \(P\). The same estimate applies along the path restoring the terms by multiplying them by \(u\in[0,1]\). For large enough \(R\) it is less than \(s_R/4\). In the disjoint disks of radius \(d_R\) around the new eigenvalues there is one old eigenvalue each, with multiplicity, using the bound along the path (use its right side as radius). Indeed any perturbed eigenvalue is within the operator norm perturbation of the original spectrum by expansion of its unit vector in the original orthonormal eigenbasis. Continuity along the path preserves the counts inside disjoint slightly enlarged disks. The endpoint matching also has chord error at most the actual endpoint norm difference. Thus choose the new columns according to this matching and align their phases. For each column the orthogonal component of the old vector relative to its new eigenline is at most \(d_R/(s_R-d_R)\) by the same expansion. Alignment costs at most \(\sqrt2\) times that component. The Hilbert–Schmidt norm therefore gives, uniformly in wall sectors,
\[
 \max_z |\lambda_{B,\sigma}(z)-\lambda^0_{B,\sigma}(z)|
                       \le C R s_R^4,\qquad
 \|W_B-W^0_B\|\le 3\,2^{R/2} C R s_R^3\le s_R^2 .                  \tag{W14}
\]
All thresholds after which these bounds apply are deterministic. On any bad component or a bounded initial range of scales one may take any eigenbasis. For a measurable rule use an ordering of angles on a fixed half-open circle and project the original basis vectors successively onto each eigenspace, orthonormalizing the independent projections. At matched steps the overlap with the former vector suffices to choose the phase. The choices involve only finite matrices and local data.

### 3.2. Infinite-volume automorphism

Given \(O\) supported on \(I\), its images by \(\mathcal W_R^{\pm1}\) are supported on \(I\) together with the \(\bar B\)'s meeting \(I\). If all sites there in \(I\) are good this is within distance \(R+1\) of \(I\). In the comparison with scale \(R/2\) use the grouped old basis, so in **both** products only the groups meeting \(I\) are needed. Their number is at most \(2|I|\). Hence by (W14)
\[
 \|\mathcal W_R^{\pm1}(O)-\mathcal W_{R/2}^{\pm1}(O)\|
                                  \le4|I|\|O\|s_R^2.               \tag{W15}
\]
The signs here mean the corresponding choice on both sides. In particular there is no factor from growth of an intermediate support.

On the full-probability event following (W12), (W15) gives norm convergence on every local observable and, by isometry, on the norm closure. The limits are inverse since, writing the limits as \(F,G\), the error in \(F G(O)\) relative to \(\mathcal W_R\mathcal W_R^{-1}(O)\) is bounded by \(\|(F-\mathcal W_R)G(O)\|+\|(G-\mathcal W_R^{-1})(O)\|\). The reverse composition works in the same manner. Products, adjoints and the trace are preserved in the limit. Denote the forward limit by \(\mathcal W\). To obtain (W3) keep the last scale \(R\le r-1\) and sum (W15) at scales above it. The sum of \(s_{2^j R}^2\) for \(j\ge1\) is at most \(2s_{2R}^2\), by (W8). Use (W12) to bound the failure probability. Constants in (W3) and (W12) can be enlarged for a bounded range of \(r\) or \(R\).

## 4. Dynamics in the limiting basis — **proved**

Let \(\widetilde\alpha_R=\mathcal W_R^{-1}\alpha_R\mathcal W_R\). It fixes every diagonal observable. Each map and its inverse converges pointwise in norm by §3.2 and the convergence of \(\alpha_R\). Thus \(\widetilde\alpha=\mathcal W^{-1}\alpha\mathcal W\) also fixes every diagonal observable. The \(Q_x\)'s are therefore integrals with the stated algebraic and trace properties.

Fix a finite, nonempty set \(F\) of sites and put \(X_F=\prod_{x\in F}X_x\). At every sufficiently large scale \(R\), all sites in \(F\) lie inside a single component \(B\) and all later components containing \(F\) are good. Indeed no cut remains on a fixed finite interval eventually, almost surely, and (W12) applies. For a configuration \(z\), write \(z^F\) for its flip on \(F\). In the diagonalized step
\[
      \widetilde\alpha_R(X_F)=X_F D_F^{(R)},\qquad
  D_F^{(R)}(z)=\overline{\lambda_{B,\sigma}(z^F|_B)}\,
                              \lambda_{B,\sigma}(z|_B).
\]
No wall sign changes, so every other factor cancels. This is a diagonal unitary with \(|1-D_F^{(R)}|\ge s_R\) pointwise. On passing to the next component, the ratio for its **grouped old** eigenvalues is identically the same. This follows from the product in §3.1 with all newly removed wall signs unchanged by the flip. Therefore
\[
     \|D_F^{(2R)}-D_F^{(R)}\|\le 2 C (2R) s_{2R}^4.
\]
Summing from any large enough good \(R\) gives a total less than \(s_R/2\). In particular the limiting diagonal unitary \(D_F\) satisfies \(|1-D_F|\ge s_R/2>0\) uniformly in configurations, for a random fixed \(R\) depending on \(F\). This also holds simultaneously for all finite flips, since the sets are countable.

For any diagonal \(D\), \(\widetilde\alpha^n(X_F D)=X_F D_F^n D\). Its Cesàro mean vanishes in norm by the geometric sum bound \(4\|D\|/(Ns_R)\). The diagonal part is fixed. Finite sums of \(X_F D\) including \(F=\varnothing\) span the local algebra with \(D\) local. Their diagonal projection is contractive, as on a finite support it is averaging over conjugations by products of \(Z\)'s. By density and contractivity of the Cesàro means the conclusion holds for every observable. This proves (W4) and the equality in (W5), since diagonal projection is also orthogonal for the tracial inner product. The argument works directly in the thermodynamic system.

## 5. Strict memory and a uniform-in-time bound — **proved**

For a fixed \(j\) and all sufficiently large dyadic \(R\), \(j\) is in a good interior \(B\). In each wall sector,
\[
 \|\mathcal D_B(W_{B,\sigma}^*Z_j W_{B,\sigma})\|_{2,\tau_B}
               \ge |\tau_B(U_{B,\sigma}Z_j)|\ge s_R .             \tag{W16}
\]
The first inequality is Cauchy–Schwarz in that eigenbasis since the period has diagonal entries of modulus one. Squaring and averaging over wall signs gives the same lower bound \(s_R\) for the global norm of \(\mathcal D\mathcal W_R^{-1}(Z_j)\). Other controlled factors commute with \(Z_j\) and with this change of basis. The sum of the errors from (W15) at strictly larger scales is at most \(8s_{2R}^2<s_R/2\). This proves strict positivity in (W5), simultaneously at all sites. The sample lower bound can be small. It does not assert a uniform lower bound on polarized spins over all sites.

To prove (W6), choose the largest dyadic \(R\le\lfloor g^{-1/8}\rfloor\) and use the event of (W12) at \(j\) with all scales from \(R\) on good. If \(j\) is a wall, then \(Z_j\) is exactly diagonal in the scale-\(R\) basis. Otherwise the short-chain conclusion of NOTES §2.5 on the whole component \(B\) gives a conserved involution for \(U_{B,\sigma}\) within \(C g^{5/8}\) of \(Z_j\), except with the stated failure probability. The sector fields are independent up to fixed boundary shifts, with uniform bounds on density and support. Condition on the marks, bonds and kicks, use a union bound over the at most four sectors, and charge the failures of (W12) separately. By simplicity the involution is diagonal in the scale-\(R\) eigenbasis in each sector. Combining sectors gives an observable within \(C g^{5/8}\) of \(Z_j\), diagonal after \(\mathcal W_R^{-1}\). By (W15) the distance of \(\mathcal W^{-1}(Z_j)\) from the invariant diagonal algebra is thus at most \(C g^{5/8}+8s_{2R}^2\). The norm of the change under any number of steps is at most twice this distance. Apply NOTES (1) and absorb the stretched exponential from (W12) into (W6).

## 6. Sharp small-kick law in the bond version — **proved**

Take the largest dyadic \(R\le\lfloor g^{-1/500}\rfloor\). Suppose \(j\) and all larger scales there are good as in (W12), and write \(B\) for the scale-\(R\) component at \(j\). For every \(N\), the loss \(L_N\) differs from its value in the isolated physical chain \(B\) by at most
\[
                            C s_{2R}^2 .                            \tag{W17}
\]
Here is a proof uniform in \(N\). Work at first at an arbitrary finite larger scale in the same sample and use the diagonal basis there. Replace the transformed \(Z_j\) by \(\mathcal W_R^{-1}(Z_j)\). This costs at most \(16s_{2R}^2\) by (W15) and the two factors in the correlation. The replacement acts only on \(B\), with tracial squared norm one. In a diagonal basis the loss is the normalized sum of squared moduli of its matrix elements times \(f_N\) of the corresponding eigenvalue ratios. This follows by multiplying the diagonal matrices into the trace. Only pairs identical off \(B\) occur. For distinct configurations inside \(B\) every ratio starts at distance at least \(s_R\) from 1 and changes by at most \(\sum_{j'\ge1}2C(2^{j'}R)s_{2^{j'}R}^4\) by (W14) and the product rule of §4. For identical configurations it stays 1. On the circle
\[
           |f_N(z)-f_N(z')|\le 2|z-z'|/|1-z|,\qquad z\ne1.         \tag{W18}
\]
Indeed expand \(z^n-z'^n=(z-z')\sum_{l=0}^{n-1}z^{n-1-l}z'^l\), sum first over \(n>l\) using the geometric sum, and divide by \(N\). By (W8) the ratio error in (W18) is at most \(C s_{2R}^2\). Averaging over exterior spins with normalized trace leaves exactly the isolated scale-\(R\) loss up to this error. Pass to the limit for each fixed \(N\). All constants are independent of \(N\), proving (W17).

The field angle \(\theta\) of RESONANCE can differ from its isolated value only by at most \(2C_J a_R\). The function \(w(\theta) f_N(e^{2i\Omega})\) has derivative bounded by \(6/\sin g\) independently of \(N\). In fact \(|\Omega'|\le1\), \(\sin\Omega\ge\sin g\), \(|w'|\le 2/\sin g\); use \(|f_N|\le2\) and (W18). Thus the same replacement of \(F_N\) costs at most \(12 C_J a_R/\sin g\). Conditional on the marks, kicks and bonds, on any selected \(B\) with size at most \(R\) use RESONANCE (A1) in its all-\(N\) form, under the original law of the fields. Drop the additional good-scale restriction when bounding that nonnegative error. On the failure event of (W12) use the bound 2 for the absolute difference of two losses in \([0,2]\). This proves the first estimate in (W7). Taking \(N\to\infty\) and using \(\mathbb E A_j=\sin g\) from RESONANCE §E proves the second. The crossover formula (A2) and finite-average estimate (A3) now hold for all \(N\).

## 7. Additional noncommuting perturbations — **proved**

Here is one way to enlarge the open family explicitly. In the **bond** version add a bounded number of layers of two-site gates, on disjoint bonds in each layer, after the diagonal layer in chronological order, for example after the transverse kick. This keeps the entire longitudinal field factor on the right, as used also in Theorem P. On a bond \(e\) the new gates have the form
\[
             \exp(-i t_\ell A_e \xi_{e,\ell} P_{e,\ell}),           \tag{W19}
\]
where \(P_{e,\ell}\) is any fixed Hermitian involution on the pair, \(|t_\ell|<1\), and \(\xi_{e,\ell}\) are independent variables uniform on \([-1,1]\), independent of the earlier disorder. Choices of axes and strengths can differ by layer. The extra drive is absent in the undriven reference. Keep the number of layers fixed so the new period still has finite range and bounded local strength. The qualitative results (W3)–(W5), including strict positivity, hold throughout this family.

At a cut delete all gates on its bond. Equation (W13) still holds, with a constant accounting for the layers. All groupings in the bond proof are unchanged. For (W9) condition also on all fixed parameters and on the marks, **leaving the extra gate variables unconditioned**. As a function of the extra angles the entries of \(U\) are Laurent polynomials of absolute exponent at most one per angle, since \(\exp(-ivP)=\cos v-iP\sin v\). The discriminant and normalized inserted traces in §2 therefore have the same per-variable degree bounds as before, now in \(m\le C n\) variables. Evaluate each additional angle at zero before taking the field coefficients of §2.1. This gives the same nonzero lower bounds. Apply (W11), using the evaluation version for the extra angles, each uniform on its own interval centered at zero of length at most 2. Omit identically zero angles. Thus even arbitrarily small nonzero \(t_\ell A_e\) cause no loss of constants in (W11). The exponent in (W9) remains \(-c_1 R^2\) with adjusted constants. The choice of components uses no extra angles. This verifies all changed inputs to §§3–5 through (W16), as claimed. The small-kick formulas (W6)–(W7) concern the original two-layer model.

## 8. Checks and limitations

**Numerical.** The scripts verify_hierarchy.py and verify_walls.py and their saved outputs test leading principal minors and discriminant coefficients, the extra-angle degree bound, small sublevel sets on shrinking arcs, the logarithmic thresholds and cut probabilities, phase-aligned joins, wall-sector grouping and commutation, the trace lower bound, ratio changes and uniform filters. The very small thresholds are tested on logarithmic scales. The matrix experiments use larger perturbations that can be resolved in double precision. They are checks of inequalities and do not certify a disorder distribution by simulation.

**Proved scope.** The argument uses the large weight of extremely weak interactions or kicks, even though exact cuts are absent in (W2). It applies, for instance, to a mixture in which almost all bonds are sampled from an ordinary law, provided the mixing probability for the heavy tail is fixed and strictly positive. The constants are not uniform as that probability approaches zero. The hierarchy starts arbitrarily far out in an atypical region. Neither a clean infinite-volume spectral gap nor a uniform deterministic localization prefactor for every site is asserted.

**Unresolved.** This gives no extension by continuity to the model in which *both* the bond and kick distributions have bounded densities near zero or both strengths are uniform and nonzero. Equations (W8)–(W12) would require far more extremely weak cuts than those laws supply. The conditional and finite-time arguments in the other sections address that regime separately.

# Upper bound without logarithms

**Proved.** Uniformly for real scalar media in the question, in two dimensions,
\[
                           W_2(\delta)=O(\delta^{4/3}).
                                                               \tag{S0}
\]
The constant is absolute. I give no numerical value for the upper constant. The construction in [the main notes](NOTES.md) is independent of this proof.

This file and the two estimates in [gauge.md](gauge.md) and [interaction.md](interaction.md) give the argument. They use the definitions, kernel bounds and phase computations of [universal.md](universal.md). That file also has a shorter proof with a loss of two logarithms in the width. In particular it is possible to check the limiting power separately.

The reason for the refinement is the possible presence of many scales of scattering nearly along the same direction. A fixed angular partition and absolute estimates of both energy weights still cost logarithms. We measure the unknown vector on a fine mesh, but test the equation also on coarser meshes at higher energies. For the low test energies we must correct the test operators. They are multiplied by phases on the two sides of a momentum cutoff. The phases remove all sufficiently large longitudinal mismatches at short shifts. A spatial cutoff in this construction is essential for the estimates given here. It controls products of phase derivatives without a fourth moment assumption. For long shifts we use a different cancellation and a spectral projection count at near antipodes.

## 1. Conventions (proved)

As in §§1–3 of [universal.md](universal.md), suppose there are gaps violating the bound along a sequence, rescale to midpoint 1, and use the ordinary operator
\[
       \mathscr H=|D|^2-1+V,\qquad D=-\mathrm i\nabla,
       \qquad \|V\|_\infty\le\delta .
\]
The sign and contrast are already in \(V\). We have \(\delta\to0\), and can choose
\[
          \sigma\downarrow0,\quad s=\sigma^2,\quad
          \epsilon=\delta/\sigma^{3/2}\to0,\qquad
          s/g\to0,\quad g=\operatorname{dist}(0,\sigma(\mathscr H)).
                                                               \tag{1}
\]
Take \(s\) the geometric mean of \(g\) and \(\delta^{4/3}\). We use (U3)–(U9) of that file, with its \(a=1\). Those estimates require only (1), as is seen directly in the error following (U9). In particular \(\delta\sigma^{-1}\sqrt{\sigma/s}\) and \(\delta\sigma^{1/2}/s\) there equal \(\epsilon\). We do not use the stronger assumption (U2) of that file.

For a mesh width \(w\) between \(\sigma\) and \(\sigma^{.99}\) use \(T_w\) with components \(P_n^w\) at the unit vectors \(n\) of that mesh, and the far component \(P_0^w\), exactly as in §1 there with \(w\) replacing \(\sigma\). Use the indicated rotationally symmetric construction, so that the cutoffs at the mesh centers are rotations of one another. The operator \(T_w\) is synthesis, \(T_w z=\sum P_n^w z_n+P_0^w z_0\), and \(T_wT_w^*=I\). Write
\[
       A_n^w=2n\cdot D-2+B_w,\qquad
       B_w=\chi(D/w)V ,
\]
where \(\chi\) is a fixed real radial smooth cutoff equal to 1 on the unit disk and zero outside the disk of radius 2. Here \(\chi(D/w)\) acts on the potential, and \(B_w\) in the operator is multiplication. The same expression for \(A_n^w\) is used for any unit direction. We use the superscript or subscript \(w\) for this mesh, and drop it on the finest mesh \(w=\sigma\). Thus \(T=T_\sigma,\ P_m=P_m^\sigma,\ A_m=A_m^\sigma,\ B=B_\sigma\).

All dyadic indices for energy are dimensionless. Put \(U=2^{\lceil\log_2(1/\sigma)\rceil}\). For dyadic \(1\le R<U\), the orthogonal projection \(\Pi_R^w\) on the direct sum selects
\[
    sR\le |A_n^w|<2sR
\]
on the directional components, also including \(|A_n^w|<s\) when \(R=1\). The corresponding projection on a single direction is denoted by \(\Pi_{n,R}^w\). The far component 0 is excluded. \(\Pi_U^w\) contains all remaining coordinates, thus the directional parts \(|A_n^w|\ge sU\) and the whole component 0. All the estimates take \(\sigma\) sufficiently small. Use these fixed exponents
\[
 \begin{split}
  &\eta=10^{-3},\quad \alpha=\eta/4,\quad \lambda=\alpha/10,
          \quad \beta=\lambda/10,\\
  &\theta=1/2-\eta,\qquad
   \theta_c=\theta+\lambda=1/2-\eta_c,\qquad b=1-\theta_c .
 \end{split}                                                     \tag{2}
\]
In this upper proof \(\lambda\) is just a small fixed number. The weight on the fine mesh is
\[
            \mathcal W=\sum_{J<U} J^\theta\Pi_J+\sqrt U\,\Pi_U.
                                                               \tag{3}
\]
All sums over scales in the three files of this proof are dyadic unless otherwise stated. For \(1\le H<U\), we use
\[
                    W=H^\alpha,\qquad w=\sigma W.
\]
This is in the range of allowed mesh widths. For this \(w\) our tests will be at all energies \(H\le R<U\).

### Controlling exceptional subspaces (proved)

Use the trace conventions of §2 of [universal.md](universal.md). In particular all operators are on fibers, the squared Hilbert–Schmidt norm \(\|\cdot\|_{2,\tau}^2\) and trace norm \(\|\cdot\|_{1,\tau}\) are integrated over fibers, and \(\|\cdot\|\) is the essential supremum of operator norms. The size of a factor \(F\) can be bounded by any of
\[
             \|F\|,\qquad s^{-1/2}\|F\|_{2,\tau},\qquad
                              s^{-1}\|F\|_{1,\tau}.
\]
An estimate of size \(a\) may be a sum of a bounded number of terms with these bounds \(O(a)\), using the operator norm or either trace estimate term by term. This convention also applies to rectangular operators. A product of a bounded number of factors is estimated by the **product** of the sizes, with the following interpretation. The product convention controls exceptional dimensions, as explained below.

We call a family of error terms *negligible* if they are sums of such products, with bounds indexed by \(i\) of the form
\[
                       o(1)\,a_i,\qquad
             \sum_i a_i^\nu\le C_\nu\quad\text{for every }\nu>0.     \tag{4}
\]
The \(o(1)\) is uniform in \(i\), and the product lengths are bounded independently of all indices. We sometimes use several sums with these properties. Bounds by fixed powers of dyadic scales with strictly negative exponents have the required summability, including any fixed logarithmic factors. A rapidly decreasing Fourier series coefficient is allowed as well.

Here is precisely how (4) is used. Outside input subspaces of total integrated dimension \(o(s)\), the sum of the output norms of the individual error terms is \(o(1)\) times the input norm. For products of length at most \(d\), let \(\zeta\downarrow0\) bound the \(o(1)\) in (4). Ignore zero terms. For each product and each factor use its claimed size multiplied by
\(t_i=\zeta^{-1/(2d)}a_i^{-1/(2d)}\ge1\)
as the singular value threshold. By the definition of the two trace bounds the integrated ranks above threshold are at most \(s/t_i\), and for an operator norm bound the removed rank is zero. Pull each orthogonality requirement back through the preceding factors of the product. The resulting input codimension is at most the sum of the removed dimensions. This works fiberwise, with measurable upper bounds for the ranks as in §2 of the other file. The integrated sum is \(o(s)\) by (4). On the remaining vectors the product bounds sum to at most \(C\sqrt\zeta\sum_i\sqrt{a_i}=o(1)\). For several inputs, each is allowed to be a linear image of a single vector being chosen. We pull back the requirements also through these linear maps, with no dimension cost, and bound each output using the norm of its own input. We will choose that vector from a subspace of integrated dimension \(\gtrsim s\).

All estimates with integrals inside one factor below use ordinary norm, Hilbert–Schmidt or trace norm inequalities **before** using (4). In particular the use of (4) for an infinite expansion of products will be for discrete sums with summable powers, not for an integral of moving exceptional subspaces.

## 2. The two estimates used in the proof (proved in the linked files)

First we need to change angular meshes. Write \(T_w^{\rm dir}\) for \(T_w\) with just its directional inputs, usually suppressing this distinction when the input projection kills the far component.

**Change of mesh.** For \(1\le K,L<U,\ L>C\max(W^2,K)\), with a sufficiently large absolute \(C\),
\[
 \frac{1}{\sqrt s}
 \left(\|\Pi_L T^* T_w \Pi_K^w\|_{2,\tau}+
       \|\Pi_L^w T_w^* T \Pi_K\|_{2,\tau}\right)
                      \lesssim\epsilon\sqrt{K/L}.                \tag{5}
\]
See [gauge.md](gauge.md), §2.

**Corrected tests.** For each \(H\le R<U,\ w=\sigma H^\alpha\), there is a modified synthesis \(T'\) on the \(w\)-mesh, with \(T'=T_w^{\rm dir}+X\), depending also on \(R\). The following two families are negligible, summed over \(H,R\):
\[
 \begin{split}
   &(H/R)^{\theta_c} R^{\theta_c}
                    \Pi_R^w X^* T\mathcal W^{-1},\\
   &(H/R)^{\theta_c} R^{-b}\Pi_R^w X^* .
 \end{split}                                                     \tag{6}
\]
The formula is on directional components. On these components let \(A^w=\bigoplus_n A_n^w\) and put \(Z'=\mathscr H T'-T'A^w\). For
\[
       (H/R)^{\theta_c} R^{-b}s^{-1}
                         \Pi_R^w (Z')^*T\mathcal W^{-1}            \tag{7}
\]
the family is negligible apart from operators of the form \(E_{H,R}T\mathcal W^{-1}\) with
\[
                     \sum_{H,R}\|E_{H,R}\|\lesssim1 .
\]
Thus these exceptional **bounded** terms are applied to the physical vector in the proof below. The tests and (6) are proved in [gauge.md](gauge.md) §§3–5. The residual (7) is proved in [interaction.md](interaction.md). In all identities, \(T'\) maps the directional spaces into the domain of the physical operator at each fixed mesh and fiber. Its components are smooth momentum cutoffs with smooth multiplications on either side. The unbounded \(A^w\) on the right is used only on its domain. On the adjoint side, the modified analysis likewise takes physical domain vectors into the directional domain.

## 3. Comparing weights (proved)

We record how (5) permits different scales of measurement and testing. For a physical vector \(v\) set \(y=\mathcal W T^* v\), so \(v=T\mathcal W^{-1}y\). Up to negligible errors acting on \(y\), we claim
\[
 \|y\|\lesssim \|v\|+\sqrt U\,\|\Pi_U T^*v\|
   +\sum_{H<U}H^{\theta_c}
        \left(\|\Pi_U^w T_w^*v\|
                   +\sum_{H\le R<U}\|\Pi_R^w T_w^*v\|\right).     \tag{8}
\]
Here and below the error in a norm inequality means we may add a sum of norms as described in (4). Constants may depend on the exponents (2).

It suffices to bound the sum of \(J^\theta\|\Pi_J T^*v\|\) for all \(J<U\). The finitely many \(J\)'s below a large absolute constant cost \(O(\|v\|)\). For each larger \(J\), choose \(H\) the largest dyadic number at most \(J^{1-\beta}\). For all these \(J\) we may ensure \(J>C\max(H,W^2)\). Insert \(T_w T_w^*=I\) on \(v\). Terms at scales at least \(H\) are covered by the right side of (8) since \(J^\theta\lesssim H^{\theta_c}\) by (2), and each \(H\) occurs a bounded number of times.

For \(K<H\), use (5) on \(\Pi_J T^* T_w\Pi_K^w\). If \(K\le C' W^2\) for a sufficiently large constant \(C'\), bound the other factor \(\Pi_K^w T_w^* T\mathcal W^{-1}\) in operator norm by 1. The cost including \(J^\theta\) is
\[
                   O(\epsilon J^{-\eta}\sqrt K)
                        \lesssim\epsilon J^{-\eta+\alpha}.
\]
There are at most \(O(1+\log J)\) such terms. Otherwise estimate
\(K^\theta\Pi_K^w T_w^* T\mathcal W^{-1}\).
The inputs of fine scales \(L\ge K/C\), including the far part, together cost \(O(1)\) in operator norm. On \(L<K/C\) apply (5) in the other direction, giving size \(O(\epsilon(L/K)^\eta)\) on each scale. Multiplying by the first factor with \(J^\theta/K^\theta\) included costs \(O(\epsilon(K/J)^\eta)\) times those bounds. These satisfy (4), since \(K/J\le J^{-\beta}\), with at most logarithmically many choices of \(K,L\) per \(J\). This proves (8).

## 4. The contradiction (proved)

By (U9) there is a fixed \(c>0\) such that, on integrating the dimensions over fibers, at least \(cs\) dimensions of the low compression \(\Pi T^*T\Pi\) have eigenvalues \(\ge c\), where \(\Pi\) is the **fine** projection to \(|A_m|\le s\) on directional components. Indeed the compression is a positive contraction with first trace \(O(s)\) and squared trace \(\gtrsim s\). Its eigenvectors in this subspace \(F\) satisfy \(\Pi f=f\). Fiber inverses of \(\mathscr H\) exist with the uniform bound \(1/g\) almost everywhere by the argument in [universal.md](universal.md) §2.

For \(f\in F\) put \(v=s\mathscr H^{-1} T f\), \(y=\mathcal W T^*v\). Apply the dimension argument of (4) to (6), (7), and (8) together on inputs \(y\) or \(Tf\), including all scales. On some fiber we can choose a unit \(f\in F\) satisfying all these conditions. Hence \(\|v\|\le s/g=o(1)\) and \(\|\mathscr H v\|\le s\). The far terms in (8) are \(o(1)\). In fact
\[
             \|\Pi_U^w T_w^*v\|
                    \lesssim (s+(\delta+w^2)\|v\|)/\sigma .
\]
For component 0 use the free diagonal \(|D|^2-1\) on the support of \(P_0^w\), of modulus at least \(w\). For the others use \(|A_n^w|\ge sU\) and \(T_w^*\mathscr H-A^w T_w^*\) on the directional components. Its norm is \(O(w^2+\delta)\) by the sum of squares of the cutoffs as in §5 of [universal.md](universal.md). Since \(\sum_H H^{\theta_c}=O(U^{\theta_c})\), \(\sqrt U\,\delta/\sigma=O(\epsilon)\), and \(\sqrt U\,s U^{2\alpha}/\sigma=o(1)\), the assertion follows also with the fine \(\sqrt U\) weight.

Use each corrected test in
\[
     \Pi_R^w A^w T_w^* v =
        s\Pi_R^w (T')^*T f-\Pi_R^w (Z')^*v-\Pi_R^w A^w X^*v.
                                                               \tag{9}
\]
For \(R>1\), divide by \(sR\) and multiply by \(H^{\theta_c}\) to bound \(H^{\theta_c}\|\Pi_R^w T_w^* v\|\). The \(X^*\) terms are covered by (6), since \(\|\Pi_R^w A^w\|\le2sR\). The residual is covered by (7). The remaining unmodified term from the right side is bounded by \(H^{\theta_c}/R\), summable over \(H\le R\). For \(R=H=1\) bound the corresponding term of (8) by \(\|v\|\). Thus (8) gives
\[
                  \|y\|\le O(1)+o(1)(1+\|y\|),
\]
so \(\|y\|\) is bounded. Finally use (9) at \(R=H=1\), project by \(\Pi\le\Pi_1\), and divide by \(s\). The left side is \(o(1)\) since \(\|v\|=o(1)\). All error terms are \(o(1)\) by the same estimates, including the bounded part of (7) applied to \(v\). But \(\|\Pi T^*T f\|\ge c\) by construction. This contradiction proves (S0).

**Numerical checks.** [sharp.py](scripts/sharp.py) tests, among other things, the weight inequalities at changes of mesh and the two-mesh separation by a time difference. See [output](output/sharp.txt) and the tests for the trace comparison in [sector_upper.py](scripts/sector_upper.py). No sampling check is part of the proof.

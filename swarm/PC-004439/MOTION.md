# Entanglement, propagation, and the spectral type of the residual oscillations

**Proved.** In an iid example with strictly nonzero bonds the memory is accompanied by unbounded entanglement growth at typical times, dephasing in mean square about the conserved part, and simultaneous returns in norm. One can determine the exponent of all three of the following quantities from the input bond law. They are the entropy across a cut, the negative log of the mean squared deviations of the spin correlation from its plateau, and the distance reached by a commutator. Here the common time variable is \(\log\log t\). These conclusions distinguish the phase even from a collection of disconnected finite chains. The distribution used in this appendix has more very weak bonds than (A30) of MASS. The proof is independent of MASS and uses only elementary estimates from WEAK_LINKS.

## 1. Precise statements — **proved**

Use the two layers of NOTES §1 on the line. Write \(\beta\) for the Heisenberg period, \(\tau\) for the normalized product trace and \(\|\cdot\|_2\) for its Hilbert norm. Use iid fields uniform on \([-\pi,\pi]\), uniform kick \(0<g<1\), iid bond data independent of the fields and fixed \(0<\alpha,\lambda<1\). A bond is
\[
 J=\lambda u\exp(-\exp Y),\qquad \Pr(Y\ge y)=y^{-\alpha}\quad (y\ge1),
 \qquad u\sim{\rm Unif}[1,2]\ \text{independent of }Y.                  \tag{N1}
\]
One can replace it independently with probability \(1-p,\ 0<p\le1\), by an independent draw from any fixed bounded-density law on a bounded interval. For that branch set \(Y=0\). There are almost surely no exactly vanishing or nonentangling links. As in (W3)–(W5) there is an automorphism \(\mathcal W\) giving exact conserved spins, with diagonal projection in physical coordinates \(E=\mathcal W\mathcal D\mathcal W^{-1}\), and \({\cal M}_j=\|E Z_j\|_2^2>0\) for every \(j\). Below, limits of averages start with the thermodynamic system. Put \(T=\log\log N\) at large \(N\).

**Theorem N.** For each fixed model as above the following hold on a single event of probability one.

* On the tracial Hilbert space the period off the invariant subspace has simple purely singular continuous spectrum in the sense of spectral measures. Those measures are carried by a set of Hausdorff dimension zero. There is an unbounded sequence of integers \(n_k\) with \(\|\beta^{n_k}(O)-O\|\to0\) for **every** quasi-local \(O\).
* For any local \(O\) with \(O\ne EO\), define \(C_O(t)=\tau(O^*\beta^t(O))\). Then
\[
 \frac1N\sum_{0\le t<N}|C_O(t)-\|EO\|_2^2|^2
       =\exp[-T^{\alpha+o(1)}].                                      \tag{N2}
\]
This includes every \(Z_j\). For a state \(\omega\) whose restriction to the conserved algebra is nonatomic, \(\omega(\beta^t(O)-EO)\) tends to zero in time mean square, for every quasi-local \(O\). For **all** states of finite dependence range and local \(\|O\|\le1\) on a fixed support, the mean square is at most \(\exp[-T^{\alpha-\varepsilon}]\) eventually for every \(\varepsilon>0\), uniformly for a fixed range. Dependence range \(d\) means factorization of the expectation of any pair of operators with finite supports at distance greater than \(d\).
* Start from any pure product state and fix a cut between sites. Let \(S_q(t)\) denote the Rényi entropy of the Schmidt probabilities across the cut, with \(q=1\) the von Neumann entropy and \(q=\infty\) the negative log of the largest probability. For \(0<\varepsilon<\alpha\) and all sufficiently large \(N\),
\[
 \begin{split}
  \max_{0\le t<N} S_1(t)&\le T^{\alpha+\varepsilon},\\
  N^{-1}\#\{0\le t<N:S_\infty(t)< T^{\alpha-\varepsilon}\}
      &\le \exp[-T^{\alpha-\varepsilon}].                             \tag{N3}
 \end{split}
\]
The bounds are uniform over the product states. In particular \(S_q(t)=(\log\log t)^{\alpha+o(1)}\) in natural density for \(1\le q\le\infty\), for each state. Yet \(S_1(n_k)\to0\) along the same sequence as above.
* Let \(i\) be fixed, \(r=|i-j|\to\infty\), and put \(K_{ij}(t)=\|[\beta^t(Z_i),Z_j]\|_2^2\). For \(0<\varepsilon<1/\alpha\),
\[
 \begin{split}
  \max_{0\le t\le\exp\exp(r^{1/\alpha-\varepsilon})} K_{ij}(t)&=o(1),\\
  \frac1N\sum_{0\le t<N}K_{ij}(t)&=
     2(1-{\cal M}_i)(1-{\cal M}_j)+o(1)
      \ \ge 2\sin^4 g-o(1),\qquad
      N\ge\exp\exp(r^{1/\alpha+\varepsilon}).                         \tag{N4}
 \end{split}
\]
The first bound holds in operator norm too. The second is a time average of the squared **tracial** norm.

The probability-one event below uses countable intersections over sites, rational auxiliary exponents and integer ranges. All labels, states and observables in the theorem can be chosen after seeing the sample. Uniformity of the bound on a proportion in (N3) need not give a common exceptional set of times for different initial states.

## 2. A hierarchy on the time scale of the bonds — **proved**

Use dyadic \(R\ge1\) and delete bonds with \(Y\ge R\). Use \(B_R\) for the component containing 0. Eventually it contains the fixed edge \(0,1\), which we take as the entropy cut. For any other fixed edge or site the estimates follow by translation or eventual inclusion. For every \(\varepsilon>0\), eventually both sides of \(B_R\), counted from the edge, have between \(R^{\alpha-\varepsilon}\) and \(R^{\alpha+\varepsilon}\) sites. Indeed the probability of a cut within \(L\) bonds on one side is at most \(p L R^{-\alpha}\), and the probability of no cut there is at most \(\exp(-p L R^{-\alpha})\). Use the two choices of \(L\), with rounding, and sum over dyadics.

Fix \(\alpha<a<b<1\) with \(a+b<1+\alpha\), for instance the points one fifth and three fifths of the way from \(\alpha\) to 1. For any integer \(k\ge1\), eventually **all** components meeting \([-R^k,R^k]\) have length \(\le L_R=\lceil R^a\rceil\) and satisfy (W9)'s two lower bounds at \(s_{L_R}=\exp[-(L_R+1)^3 4^{L_R}]\). Apply the run estimate, then (W9) conditional on bonds and marks, then a polynomial union bound. The summed probabilities are finite. No independence of the components across scales is used.

Choose basis matrices as in (W13)–(W15), ordering labels according to the previous product whenever the endpoint norm perturbation along restoration is below one quarter of the new minimum spacing, and otherwise arbitrarily by a fixed measurable rule. The product basis on components at scale \(R\) acts by conjugation \(\mathcal W_R\). On passage from \(R\) to \(2R\) on one of the indicated new components, restoring its deleted links costs at most
\[
 2\lambda L_{2R}\exp(-e^R)
\]
in operator norm throughout the restoration path. The ratio to \(s_{L_{2R}}\), even multiplied by \(3\cdot2^{L_{2R}/2}\), is at most \(\exp(-c e^R)\) for large \(R\) since \(a<1\). Thus the next basis differs from the grouped former one by at most this last bound, and each new eigenvalue differs from the corresponding former product by at most this bound. Summing (W15) with these errors, for every operator supported on \(I\subset[-R^k,R^k]\) one gets
\[
 \|(\mathcal W_D^{\pm1}-\mathcal W_R^{\pm1})(O)\|
       \le C |I|\|O\|\,\exp(-c e^R),\qquad D\ge R                      \tag{N5}
\]
for dyadic \(D\) including the norm limit \(D=\infty\), denoted without a subscript. This comparison uses only groups meeting \(I\) and works also for a disconnected support. The inverse-limit argument of WEAK_LINKS §3.2 and §§4–5 there now give the stated automorphism, projection and memory. Explicitly the inserted-trace lower bound on \(B_R\) exceeds the tail in (N5) for \(Z_j\). The separation from 1 of a fixed nonempty flip is proved again below.

For sign configurations \(x\) on the line let \(x^F\) be the flip on \(F\) and \(X_F=\prod_{i\in F}X_i\). In label coordinates the action is
\[
 \mathcal W^{-1}\beta^t\mathcal W(X_F f)= X_F D_F^t f,\qquad
 D_F(x)=\lim_{D\to\infty}\overline{z_{B_D}(x^F)}z_{B_D}(x),              \tag{N6}
\]
where \(f\) is continuous diagonal, \(F\) finite, \(z_B\) the component eigenvalue with the indicated label restricted to \(B\). For all \(F\subset B_R\) the product of spectator eigenvalues cancels at every join. Thus the error of the scale \(R\) ratio relative to any later one, including the limit, is uniformly \(\le C\exp(-c e^R)\). The formula follows first for the cut chain, then by pointwise norm convergence of its dynamics and both bases at fixed time.

For later use, there is a second cancellation rule. Let \(\ell,\ell'\) be any left labels in \(B_D\), \(v,v'\) right labels, \(D\ge R\). Then
\[
 z(\ell,v)\overline{z(\ell',v)}z(\ell',v')\overline{z(\ell,v')}           \tag{N7}
\]
at scale \(D\) differs from the same expression at scale \(R\) on the restricted labels by at most \(C\exp(-c e^R)\). Indeed at each join **every** former component other than the central one lies wholly in a half, so its four factors cancel even when the labels differ outside \(B_R\). Only the error of the single new component containing the edge is charged at that join.

## 3. Distinguishing all ordered transitions — **proved**

For a finite period of dimension \(d\), consider the list
\[
              1,\quad z_i\overline{z_j}\quad (1\le i\ne j\le d).      \tag{N8}
\]
Repetitions count as zero separation. I claim that almost surely the minimum chord separation in this list for \(B_R\) eventually exceeds
\[
                         \rho_R=\exp[-\exp(R-R^b/2)].                \tag{N9}
\]
This requires more than simplicity of the levels. We first bound a coefficient of a discriminant without assuming any statistics of the levels.

### 3.1. A finite witness at fixed kick

For any length \(n\) we can choose real fields and nearest-neighbor angles so that both the separation in (N8) and the separation of the numbers \(d_i=\langle i|Z_n|i\rangle\) in the eigenbasis are at least \(\exp[-\exp(C_g n)]\). Angles here need not follow the size distribution. Write \(z=\exp(-i\phi)\). For a simple branch \(\partial_{h_n}\phi=d_i\), by differentiating the eigenvalue with right generator \(Z_n\). On one site of field \(h\in[.3,.45]\) the phases are \(\pm w\), where
\[
 \cos w=\cos g\cos h,\qquad
 d=w'=\cos g\sin h/\sin w,\qquad
 d'=\cos g\cos h\,\sin^2 g/\sin^3 w .
\]
Both derivatives are positive and bounded below on this interval, and the three ratios \(1,e^{\pm 2iw}\) are uniformly distinct. This gives the base case.

Suppose the old length is \(n\) and both separations are at least \(\eta\le1/2\). Append this one site, temporarily with zero joining bond. Types of ratios in the product are an entry of the old list times one of the three one-site ratios. With the same one-site factor the distinct types are separated by \(\eta\). For different one-site factors a forbidden chord distance \(s\) rules out a set of \(h\)'s of length at most \(C_g s\), since the angle difference varies as \(\pm2w\) or \(\pm4w\) plus a constant and has bounded range. There are at most \(9\cdot16^n\) comparisons. Choose \(h\) to give separation
\[
                    \Delta=\min(\eta,c_g16^{-n})
\]
between different types, taking \(c_g\) sufficiently small. In particular the product **levels** are simple with spacing at least \(\Delta\), because only the identity type is 1.

Turn on the new bond \(J\). At zero, for old level \(i\) and new sign \(\sigma=\pm1\),
\[
 \partial_J\phi_{i,\sigma}=d_i\sigma d,\qquad
 \partial_J\partial_h\phi_{i,\sigma}=d_i\sigma d'.                   \tag{N10}
\]
The first equation uses the right generator \(Z_n Z_{n+1}\), the second differentiates it at zero in the free one-site field. A nonidentity type repeats only by a spectator. If the old transition is nontrivial and the new one is trivial, switching the spectator changes the phase-difference velocity by \(2d|d_i-d_j|\) in absolute value. If just the new transition is nontrivial, changing old spectator \(i\) to \(j\) gives that same magnitude. The single 1 in (N8) has no duplicate. New endpoint expectations starting equal have the same sign and split with velocity differences at least \(d'\eta\).

Here are uniform Taylor bounds to make the recursion quantitative. In a complex bidisk \(|J|,|h-h_0|\le c\Delta\) about the product point the change of the matrix has norm \(\le e^{2c\Delta}-1<\Delta/8\). On the circle of radius \(\Delta/3\) about each old product eigenvalue the resolvent therefore exists by a geometric series. Each disk still contains a single simple root by continuity, analytic by the simple-root formula. Its phase, using the log branch near the starting value, changes by \(O(\Delta)\) since the spectrum stays in disks of radius \(\Delta/8\) by normality of the starting matrix. Cauchy bounds on the bidisk give errors \(\le C J^2/\Delta^2\) after the linear terms in \(J\) for the phase and for its \(h\)-derivative when \(|J|\le c\Delta/2\). At real parameters the latter is the new endpoint expectation. Taking \(J=c'_g\Delta^4\) with small \(c'_g>0\), all initial separations of different types and opposite signs are retained up to a factor two (first derivatives in (N10) are bounded). All collisions split by at least \(c''_g\Delta^5\), using the comparison of chord and small angle. Hence the new \(\eta\) can be \(c''_g\Delta^5\). The negative log grows by at most a factor 5 plus \(O_g(n+1)\) each step, proving the witness bound.

### 3.2. From witness to sampled intervals

The discriminant \(P\) of (N8) is a Laurent polynomial in the field and bond phases, of degree in each direction at most \(\exp(Cn)\) for length \(n\). In fact the characteristic polynomial of \(U\otimes\overline U\) has to be divided by \((z-1)^{2^n-1}\), retaining one diagonal ratio. This division uses only linear combinations of coefficients since the divisor is fixed. The entries before taking determinants have absolute exponents at most 2 per angle, each coefficient has exponents bounded by \(2\cdot4^n\), and the discriminant is polynomial in those coefficients of degree at most the square of the list length by the symmetric-polynomial argument of WEAK_LINKS §2.1. At the witness, \(|P|\ge\exp[-\exp(C_g n)]\) after increasing \(C_g\), since there are at most \(16^n\) factors counting multiplicities. The number of possible monomials is at most \(\exp(Cn^2)\). Thus some single Laurent coefficient is at least \(\exp[-\exp(C'_g n)]\) in modulus.

With summable exceptions on dyadics, \(|B_R|\le L_R\) and no internal height there belongs to \([R-R^b,R)\). For the second assertion the unconditional union bound within \(L_R\) of the origin costs \(C R^{a+b-1-\alpha}\), by differencing the Pareto tail. Conditional on the heights on this good event, the \(m=2n-1\) physical angles in \(B_R\) are independent, of bounded support, with densities at most \(C_\lambda\exp(\exp(R-R^b))\). This conditioning concerns only lengths and heights. We do **not** condition on successful spectral tests.

Apply (W11) to the coefficient just found. Its prefactor grows at most linearly in the largest density bound at fixed support. Indeed at each univariate step sublevel length is multiplied by that density, and the estimates for the exceptional steps are **added**. A gap \(\le\rho_R\) forces \(|P|\le2^{16^n}\rho_R^2\). For \(n\le L_R\) the log of the resulting probability bound is at most
\[
 C_\lambda+C_g L_R+\exp(R-R^b)
               -\exp(R-R^b/2-C_g' L_R)                              \tag{N11}
\]
for large \(R\), since the log losses from the coefficient and \(2^{16^n}\) are \(O(\exp(C_g n))\) before division by the exponent denominator \(2m\exp(Cn)\). Here and below a constant can include the bounds for the optional replacement law. As \(a<b\), (N11) gives summable probabilities. This proves (N9). In particular \(C\exp(-c e^R)=o(\rho_R)\), even with polynomial factors, a separation used in the remaining arguments.

## 4. Spectral type, recurrences and tracial dephasing — **proved**

Equip \(\Omega=\{+1,-1\}^{\mathbb Z}\) with the product topology and uniform product measure \(\nu\). In label coordinates, the tracial Hilbert space is the orthogonal direct sum of \(X_F L^2(\Omega,\nu)\) over finite \(F\), including \(\varnothing\). Traces of distinct flip terms vanish against each other, and finite matrix units span a dense set. By (N6) each summand carries multiplication by \(D_F\). For \(F\ne\varnothing\) the maps \(D_F\) are continuous injections with pairwise disjoint images avoiding 1. Indeed any distinct pairs \((F,x),(G,y)\), with both flip sets nonempty, restrict to distinct ordered transitions for every sufficiently large \(B_R\) containing the flips and a witness of the discrepancy. Their chord separation at that scale is at least \(\rho_R\), exceeding twice the tail bound in (N6). The same argument separates any such ratio from 1. This uses one event simultaneously for all signs.

Each map from the compact domain to its image has continuous inverse there. The pushforward of \(\nu\) has no atoms, and is carried by a set of Hausdorff dimension zero. For each sufficiently large \(R\) there is a cover by at most \(4^{L_R}\) arcs of length \(C\exp(-c e^R)\), by (N6). Their summed \(s\)-powers of length tend to zero for every \(s>0\). The countable union has the same dimensional bound. Giving the pushforwards arbitrary strictly positive summable weights thus represents the entire nonfixed part as multiplication by the coordinate on a **single** scalar \(L^2\) space (rescale each summand by the inverse square root of its weight). This proves the spectral assertion. The closure of the union need not obey the covering estimate.

For recurrences let \(Q=\lceil e^{R^2}\rceil\) and \(d=2^{|B_R|}\). Partition the \(d\)-torus in turns into \(Q^d\) equal cubes. Two of the first \(Q^d+1\) multiples of the vector of eigenangles on the isolated \(B_R\) have the same cube. Their index difference \(1\le m\le Q^d\) gives
\[
 n_R=R m,\qquad \log n_R\le\log R+2^{L_R}\log Q=o(e^R),\qquad
              \|U_{B_R}^{n_R}-1\|\le 2\pi R/Q .                     \tag{N12}
\]
Deleting the two exterior bonds of \(B_R\) costs at most \(C t\exp(-e^R)\) in norm in the state evolution through \(t\) periods of any containing chain by telescoping. Conjugations on norm-one operators cost at most twice this. Pass to the thermodynamic limit at each \(n_R\). Consequently \(\|\beta^{n_R}(O)-O\|\to0\) on every local \(O\), hence on the norm closure by isometry. Use an increasing subsequence if needed.

To prove (N2), normalize \(\|O\|\le1\) and use \(A=\mathcal W^{-1}O\), \(A_R=\mathcal W_R^{-1}O\), the latter supported in \(B_R\) eventually. Write \(A^\circ=A-\mathcal D A\). The difference inside (N2) is the self-correlation of \(A^\circ\) under (N6), by orthogonality. Replacing it by the self-correlation of \(A_R^\circ\) costs \(O_O(\exp(-c e^R))\) uniformly in \(t\), by (N5). The latter correlation is
\[
      c_R(t)=\int z^t\,d\mu_R(z).
\]
The positive measure \(\mu_R\) is grouped by ordered pairs \(p\ne q\) of labels of \(B_R\). Each group has mass \(|(A_R)_{pq}|^2/d,\ d=2^{|B_R|}\), by integrating the corresponding matrix unit in (N6) over exterior signs. Its support is within \(C\exp(-c e^R)\) of \(\overline z_p z_q\). The total mass tends to \(\|A^\circ\|_2^2>0\) and is \(\le1\).

Take \(R\) the largest dyadic \(\le T/2\). Different groups are at least \(\rho_R/2\) apart. The normalized geometric sum for \(z\overline w\) from two different groups has modulus \(\le4/(N\rho_R)\). The mean square is therefore at most \(1/d+4/(N\rho_R)\), by summing squares of group masses and bounding cross terms in absolute value. For a lower bound use instead the first dyadic \(R\ge2T\). Each group then has diameter \(o(1/N)\). The identity
\[
 \frac1N\sum_{|t|<N}(1-|t|/N)|c_R(t)|^2
 =\iint \left|\frac1N\sum_{t=0}^{N-1}(z\overline w)^t\right|^2
                d\mu_R(z)d\mu_R(w)                                  \tag{N13}
\]
follows by expansion. Its left side is at most twice the desired one-sided mean square for \(c_R\). On each common group the modulus squared is at least \(1/2\) eventually, by telescoping the powers. All other terms on the right are nonnegative. The sum of squares of the masses is at least the squared total mass divided by \(d^2\). This gives a lower bound \(c_O/d^2\) on that one-sided average. In both choices the errors are negligible relative to \(d^{-2}\), and \(|B_R|=T^{\alpha+o(1)}\). This proves (N2). For \(Z_j\), \(\|\beta Z_j-Z_j\|_2=2\sin g\) by the one-site kick and invariance of the trace under the diagonal layer, so
\[
                  1-{\cal M}_j\ge\sin^2 g.                          \tag{N14}
\]
Indeed \(\beta-1\) kills the projected part and has Hilbert norm as a map at most 2.

## 5. States of finite dependence range — **proved**

Write \(\omega'=\omega\circ\mathcal W\) and let \(P\) be its distribution on diagonal sign configurations. For \(A_R\) as in §4, the expectation of each evolved matrix unit \(|p\rangle\langle q|\) with \(p\ne q\) is the \(t\)-th moment of a complex measure supported in the same group as before, of total variation at most \(\sqrt{P_pP_q}\), where \(P_p=P(x|_{B_R}=p)\). Indeed condition only in the sense of taking the functional
\[
         f\ \longmapsto\ \omega'(|p\rangle\langle q| f)
\]
on continuous functions of the exterior signs. Its norm is bounded as stated by the state Cauchy–Schwarz inequality, splitting the matrix unit through any intermediate label and using \(\|f\|_\infty\le1\). The scalar measure representing this functional is pushed forward by the ratio in (N6) on input \(q\). Equivalently use first finite exterior cylinder functions, where the variation bound follows by inserting arbitrary phases on the cylinders, then uniform approximation. With the coefficients of \(A_R\) included, the sum of squared variation bounds is at most
\[
       \sum_{p,q}|(A_R)_{pq}|^2 P_pP_q\le \max_p P_p
\]
by column norms, and the sum of variation bounds is at most \(d\) by Cauchy–Schwarz. As in §4 the mean squared deviation for the original \(O\) is at most
\[
       \max_p P_p+\frac{4d^2}{N\rho_R}+O_O(\exp(-c e^R)).             \tag{N15}
\]
For nonatomic \(P\) the maximum tends to zero as \(R\to\infty\). Otherwise by compactness and nesting some consistent cylinders would have masses bounded below, giving an atom. Taking the smaller choice of \(R\) in §4 proves mean-square convergence, extended to quasi-local observables by contraction and density.

### 5.1. Detecting an entangled eigenbasis on a fixed interval

For each fixed length \(l\ge2\) there is an event of positive probability on its fields and internal bonds, with all internal heights bounded, on which the spectrum is simple and every eigenvector has
\[
             |\langle Z_1 Z_l\rangle-\langle Z_1\rangle
                                       \langle Z_l\rangle|\ge c_l>0.  \tag{N16}
\]
Here is an existence proof. For one site the analogous variance \(1-d^2\) is positive at the fields of §3.1. Suppose a simple old interval with this property has length \(n\). Add one disconnected spin of variable field \(h\) in the same interval as §3.1, avoiding the finitely many product level coincidences. Label the simple product eigenvectors \(i,\sigma\), with eigenvalues \(z_{i,\sigma}=z_i e^{-i\sigma w}\). Differentiating their connected endpoint correlation in the new bond at zero gives
\[
 2 \big|\langle\sigma|Z|-\sigma\rangle\big|^2
 \operatorname{Re}\sum_{j\ne i}
 \frac{-i z_{j,-\sigma}}{z_{i,\sigma}-z_{j,-\sigma}}\,
                      \langle i|Z_1|j\rangle\langle j|Z_n|i\rangle.    \tag{N17}
\]
In fact the derivative of the eigenvector along a distinct level \(b\) from level \(a\) is \(-i z_b\langle b|Z_n Z_{n+1}|a\rangle/(z_a-z_b)\), by differentiating the eigenvalue equation. The derivative of the covariance pairs this vector with the product of the two **centered** endpoint operators on the initial vector, plus its conjugate. Only transitions changing both factors contribute, giving (N17).

The sum of the old matrix-element products is the old covariance, real and nonzero. For \(|v|=1,\ v\ne1\), the imaginary part of \(-i/(v-1)\) is constant and the real part is \((-i/2)(v+1)/(v-1)\). In (N17) take \(v=(z_i/z_j)e^{-2i\sigma w}\). Thus after taking the real part the variable part is a rational function of \(e^{-2i\sigma w}\), with a distinct pole for each \(j\) with nonzero real matrix-element product. At least one such \(j\) exists. Hence this function cannot vanish identically even after adding the constant term. The prefactor in (N17) is positive. Avoiding finitely many fields therefore makes the derivative nonzero for **every** \(i,\sigma\). A sufficiently small strictly positive new bond gives the inductive assertion for all levels by continuity and first order expansion. The weak branch of (N1) has support on every sufficiently small positive bond interval. Use compact neighborhoods of the chosen angles with positive sampling probability, shrinking them to keep simplicity and a uniform positive lower bound. Internal heights are bounded there since bonds are bounded below and \(u\le2\). This proves (N16).

If \(l-1>d_0\), a state of dependence range \(d_0\) on the line cannot place probability greater than \(1-c_l^2/36\) on any such eigenvector projector. Indeed for a state of fidelity squared \(w\) with a pure vector the trace-norm distance is \(\le2\sqrt{1-w}\), by the two-dimensional pure-vector formula, convex decomposition and concavity of the square root. The change of the covariance is at most three times that trace distance by contractions. The initial covariance vanishes by factorization.

### 5.2. Many independent tests in the central component

Use any fixed dependence range \(d_0\) and \(l=d_0+2\) (round the range up first). For arbitrary sufficiently small \(\xi>0\), both sides of \(B_R\) eventually contain the deterministic segments of length \(\lfloor R^{\alpha-\xi}\rfloor\) next to the edge. Test disjoint length-\(l\) intervals on a fixed grid in each segment, with distances \(>d_0+2\). At the dyadic \(S\) just above \(R^\eta\), \(0<\eta<1\), require both exterior heights of the test interval to be \(\ge S\), and its interior to satisfy (N16) via the fixed event above. For large \(S\) these are independent Bernoulli trials of probability \(c S^{-2\alpha}\). In particular each success is a complete scale-\(S\) component. Unconditionally, with summable exceptions their number in each segment is at least
\[
                        c' R^{\alpha-\xi-2\alpha\eta}.               \tag{N18}
\]
Choose the exponent positive. Indeed the variance is at most the mean, so even Chebyshev's inequality suffices on dyadics. The containment and success statements are intersected afterwards, without conditioning the trials on the containment.

In the scale-\(S\) basis a specified string of labels on all successful intervals of one side has probability at most \((1-c_l^2/36)^{\#\text{successes}}\), by repeated factorization on the separated supports. The comparisons (N5) apply to the joint cylinder projector, since the window \(R^a\) is at most a fixed power of \(S\) for fixed \(\eta\). Thus for every later dyadic \(D\ge R\), including infinity, each specified sign pattern in the label coordinates of either half of \(B_R\) has probability under \(\omega\circ\mathcal W_D\) at most
\[
      \exp[-R^{\alpha-\varepsilon}]                                  \tag{N19}
\]
eventually, for any \(\varepsilon>0\), by taking \(\xi+2\alpha\eta<\varepsilon\) and absorbing the error \(C L_R\exp(-c e^S)\). Here the event specifying the full half implies the event specifying only the successful intervals. At finite \(D\) the conclusion uses only the reduced state on \(B_D\). In particular the argument also works with pure product states chosen separately for each \(D\). Equations (N15) and (N19), with a smaller exponent loss to absorb constants, give the stated rate. They give nonatomicity without any hypothesis on the orientation of initial spins.

## 6. Entanglement — **proved**

### 6.1. Thermodynamic prescription and upper bounds

For a pure product initial vector in any large finite interval the Schmidt probabilities at fixed \(t\) stabilize as the ends recede. To see this write the circuit step \(U=U_0 V\), where \(U_0\) deletes the link across the split and \(V\) is the deleted diagonal two-site gate. In \(U^t\), removing \(U_0^t\) on the left, which preserves the Schmidt probabilities, leaves a product of \(U_0^{-s} V U_0^s\), \(0\le s<t\), with later factors acting later. These have support within distance \(t\) of the edge by the layer structure. The input is a product outside that finite region. This defines \(S_q(t)\) on the line. The rank is at most \(2^t\), since \(V\) is a sum of two product operators and \(U_0\) factors across the split.

Recall a tail estimate. If a unit vector of Schmidt rank \(\le 2^t\) is within norm \(h\le1/2\) of one of rank \(\le m\), its entropy is bounded by
\[
                 S_1\le\log m+H_2(h^2)+h^2 t\log 2,                 \tag{N20}
\]
where \(H_2(u)=-u\log u-(1-u)\log(1-u)\). Projection on the latter left Schmidt subspace leaves squared error \(\le h^2\). The sum of the largest \(m\) probabilities is at least the mass of any such subspace, by expanding its projection in the eigenbasis of the reduced density matrix. Split the entropy into the binary choice of head or tail and the two conditional entropies bounded by their log cardinalities. Use that \(H_2\) increases through \(1/2\). The same argument uses any bound on log rank in place of \(t\log2\).

Set \(R\) the largest dyadic \(\le T/2\), \(D=8R\), so \(D\ge2T\). Delete the two exterior bonds of \(B_D\). The evolved product vector is then a product of the two exterior evolutions with the state on \(B_D\), of Schmidt rank \(\le 2^{|B_D|}\) across the chosen split. Through \(0\le t<N\) the norm error is \(\le C N\exp(-e^D)\), by (N12)'s deletion estimate. Thus (N20) yields \(S_1(t)\le |B_D|\log 2+o(1)\), giving the upper bound in (N3). These vector comparisons are made in finite intervals before passing to the stabilized values, with bounds independent of the physical ends once they contain the required sites.

At the times (N12) take instead \(D=R\). On the isolated \(B_R\) the evolved product is within \(2\pi R/Q\) of its initial product. Its largest Schmidt probability is at least \(1-(2\pi R/Q)^2\). In the full vector, the Schmidt mass beyond rank \(2^{|B_R|}\) is at most \(h_R^2\) where \(h_R=C n_R\exp(-e^R)\) from the two deletions. The mass beyond the first probability is at most \(v_R=(h_R+2\pi R/Q)^2\), using the two comparisons consecutively. Splitting into first, next through rank \(2^{|B_R|}\), and remaining tail gives
\[
 S_1(n_R)\le H_2(v_R)+H_2(h_R^2)+v_R|B_R|\log2+h_R^2 n_R\log2=o(1).
\]
The entropy of the three bins is bounded by the sum of the two binary entropies, by concavity of binary entropy applied to the conditional choice. Here \(\log n_R=o(e^R)\) pays for the last term. Using only the comparison with the initial product in the full volume could lose this bound.

### 6.2. Evolving in label coordinates

Return to \(D=8R\), and work on the isolated \(B_D\). Regard a vector as a coefficient matrix across the split. Its purity, the sum of the squares of the Schmidt probabilities, is \(\|M\|_4^4=\operatorname{Tr}[(MM^*)^2]\), where the trace in this formula is **unnormalized** and the square is inside the trace. Let \(M\) be the initial vector expressed in the \(W_{B_D}\) eigenbasis. It has squared net amplitude one. After diagonal evolution the coefficients are \(M_{\ell v}z(\ell,v)^t\). Expanding the purity gives a sum with coefficients
\[
            M_{\ell v}\overline{M_{\ell' v}}
                   M_{\ell' v'}\overline{M_{\ell v'}}                \tag{N21}
\]
and phases (N7) to power \(t\). The sum of absolute coefficients is at most one. In detail, for fixed \(\ell,\ell'\) the sum in \(v,v'\) of their absolute values is
\[
 \left(\sum_v |M_{\ell v} M_{\ell' v}|\right)^2
                 \le w_\ell w_{\ell'},\qquad
                 w_\ell=\sum_v |M_{\ell v}|^2.
\]
The mass where \(\ell,\ell'\) agree on the left portion of \(B_R\) is therefore at most the sum of squares of the left marginal probabilities on that portion. This is at most their maximum, bounded by (N19) with dependence range zero. There is the same bound for agreement on the right portion.

For all other terms the two restricted ordered transitions changing the left label at right labels \(v\) and \(v'\) are distinct and nontrivial on \(B_R\). Thus the core expression in (N7) is separated from 1 by \(\ge\rho_R\). The cancellation rule gives separation \(\ge\rho_R/2\) for the actual larger expression. By the geometric sum, the mean diagonal-coordinate purity through \(N\) times is at most
\[
              2\exp[-R^{\alpha-\varepsilon'}]+4/(N\rho_R)            \tag{N22}
\]
for any fixed small \(\varepsilon'>0\) eventually.

### 6.3. Cost of changing coordinates

A matrix \(G=\sum_s A_s\otimes B_s\) across the split acting on the two halves increases \(\|M\|_4\) by a factor at most \(\sum_s\|A_s\|\|B_s\|\). Indeed the coefficient matrix transforms to \(\sum_s A_s M B_s^{\mathsf T}\); multiplication on one side costs at most the operator norm by \(M^*A^*AM\le\|A\|^2 M^*M\) and monotonicity of the trace of the square on positive matrices (expand the difference in traces). The four-norm triangle inequality here follows by expanding \((\sum_s M_s)^*(\sum_s M_s)\), applying the Hilbert–Schmidt triangle inequality, and using
\[
 \|M_s^*M_t\|_{\rm HS}^2=\operatorname{Tr}(M_s M_s^* M_t M_t^*)
                   \le\|M_s\|_4^2\|M_t\|_4^2 .
\]
Thus factors in a product can be charged multiplicatively.

In building \(W_{B_D}\) by grouping the former basis and multiplying by a correcting unitary, factors strictly to one side have cost one. At most one correction per scale crosses the chosen cut. For a correction \(G\) on \(m\) sites expand \(G-1\) in Pauli products. Each coefficient is at most \(\|G-1\|\) by normalized trace, giving cost \(\le1+4^m\|G-1\|\). Eventually the costs across this cut at joins from \(S\) to \(2S\) are at most \(1+4^{L_{2S}}\exp(-c e^S)\). Their product converges. Earlier crossing factors are finite in number and size for the sample. This gives a finite constant independent of \(D\), \(t\) and the initial product. It also deals with any degeneracy of the **cut approximation** at the early stages because no small cost there is required.

Consequently the average purity of the isolated **physical** state is bounded by a sample constant times (N22). The norm comparison in §6.1 with \(D=8R\) changes the purity by at most \(4 C N\exp(-e^D)\), since the four-norm of the difference is at most the Euclidean norm difference, and the four-norms of the unit vectors are at most one. The exterior evolutions are on separate sides. If \(S_\infty<T^{\alpha-\varepsilon}\), purity exceeds \(\exp[-2T^{\alpha-\varepsilon}]\). Applying the average bound with \(0<\varepsilon'<\varepsilon\) proves the second assertion of (N3). The entropy of order \(q\in[1,\infty]\) is between \(S_\infty\) and \(S_1\), directly by bounding probabilities by their maximum and using Jensen on \(\sum_i p_i p_i^{q-1}\). For \(t\in[\sqrt N,N)\), \(\log\log t=T+O(1)\), and earlier times have vanishing relative count. This proves the natural-density statement.

## 7. Propagation of the bare spin — **proved**

For the early part of (N4), take a dyadic \(R\) of order \(r^{1/\alpha-\varepsilon/2}\). The upper size bound in §2 ensures that \(j\) lies outside the component at \(i\) for large \(r\), using any sufficiently small positive loss in that bound. Delete one intervening cut bond, with \(Y\ge R\). The commutator vanishes in the deleted evolution. The operator norm of the true one is at most \(4t\cdot 2\lambda\exp(-e^R)\) by telescoping the evolution and taking the commutator. This tends to zero uniformly in the specified range.

For the late part take a dyadic \(R\) of order \(r^{1/\alpha+\varepsilon/2}\). Both sites with growing collars of width \(r/4\) are then inside \(B_R\) by the lower size bound in §2. At a smaller dyadic \(S\) of order \(r^\eta\), choose \(0<\eta<1\); the components \(I,J\) there containing \(i,j\) are disjoint, each of size \(O(S^a)=o(r)\). Use the polynomial-window part of §2 at \(S\). In label coordinates replace the bare spins by
\[
              A=\mathcal W_S^{-1}Z_i,\qquad B=\mathcal W_S^{-1}Z_j ,
\]
with supports \(I,J\). By (N5) this costs \(o(1)\) uniformly in \(t\) for the squared commutator, since both operators are contractions.

Write \(A=\sum_{F\subset I} X_F a_F,\ B=\sum_{G\subset J}X_G b_G\) with the diagonal coefficients depending on the input signs on their respective intervals. In the commutator of the evolved \(A\) with \(B\) each pair contributes to a unique flip \(F\cup G\), and the input coefficient is
\[
              a_F(x)b_G(x)\big[D_F(x^G)^t-D_F(x)^t\big].
\]
This follows by multiplying on a sign label, since \(F,G\) act away from each other's coefficient support. Orthogonality gives the squared norm by integrating the sum of squared moduli against \(\nu\). The term vanishes if either set is empty. Otherwise the two ordered transitions restricted to \(B_R\) are distinct. By (N6) and (N9) their limiting ratios differ by at least \(\rho_R/2\) for every input. The time mean of the squared bracket is \(2+O(1/(N\rho_R))\) uniformly. Here \(N\rho_R\to\infty\) over the entire late range. The integrated weights factor over \(I,J\), and the result is
\[
       2(1-\|\mathcal D A\|_2^2)(1-\|\mathcal D B\|_2^2)+o(1).
\]
Returning by (N5) to the true projected masses and using (N14) gives (N4).

## 8. Checks and boundaries

**Numerical.** The saved scripts verify_motion.py and verify_entangle.py test the product-level induction, splitting and Taylor bounds, the covariance derivative for all levels of small chains, transition and cross-ratio cancellations, scale costs, pigeonhole returns, geometric and triangular averages, Schmidt and purity inequalities, changes of basis, the separated-support commutator identity and the spin lower bound. See the associated .out files. Tests use resolvable perturbations and log scales, with no claim to sample the asymptotic time window. See also verify_hierarchy.py for (W9) and the matching estimates.

**Proved scope and gaps.** A finite gap above zero for each fixed flip relative to 1 alone does not supply the distinct ordered transitions for (N2)–(N4). The additional discriminant is evaluated on all bonds and fields, which costs a density factor in (N11). The gap between the largest internal height and the boundary cutoff supplies that factor here. The proof uses the special iid law (N1). [PATHS](PATHS.md) gives a different spacing argument for (A30), proving the spectral type and analogues of (N2)–(N4) with different growth scales, without the assertion of common returns. Neither argument applies on the uniform weak ray or for all high-frequency drives. Return times (N12) rule out interpreting (N2) as pointwise decay of the residual spin correlation. The upper commutator bound at early times and the averaged late bound need not locate a sharp front within the exponent error.

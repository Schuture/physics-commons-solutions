# Exact Floquet integrals from level statistics on intervals

**Proved, conditional.** This appendix gives a second route to infinite-time memory, using only a hypothesis about the *ordinary, untransformed* kicked unitary on finite open intervals. It includes a condition on level velocities. I have no proof of that hypothesis on an interacting open set. The proof uses the combinatorial results of De Roeck, Hannani and Huveneers (DHH), [A Proof of Many-Body Localization from the Limited Level Attraction Assumption, arXiv:2612.37679v1](https://arxiv.org/pdf/2612.37679v1). Equation and result numbers prefixed by DHH refer throughout to this version, announced in December 2026. I use the specified mathematical results of that preprint as lemmas. This dependency is separate from all the results in NOTES and RESONANCE, which do not use those lemmas.

## 1. Result and hypothesis — **proved as an implication**

Use the model and the thermodynamic limit of NOTES §1, with independent fields with densities bounded by \(M\) on \([-H,H]\). Use independent bonds, also independent of the fields. Deterministic bonds are allowed. Kicks are deterministic, or independent of one another and of the other variables. Let
\[
             2|g_x|\le\gamma^3,\qquad |J_x|\le J_{\max}<\infty .
\]
The bond ceiling is fixed independently of \(\gamma\). The cubic power is due to assigning a three-site interval to a kick. These inequalities include open sets with all kicks and interactions nonzero and also the weak-coupling ray \(g_x=J_x\). They refer to angles per period. No high-frequency limit is taken.

For any free interval \(B\) of \(l\) spins let \(z_p=e^{-i\phi_p}\) be the \(2^l\) eigenvalues, with multiplicity, of the **original** \(U_B\). For simple spectrum define
\[
    m(B)=\min_{p\ne q}\min\left\{
       |z_p-z_q|,\quad
       \max_{x\in B}|\partial_{h_x}(\phi_p-\phi_q)|
                                    \right\}.                     \tag{I1}
\]
Set it to zero at a multiple eigenvalue. Derivatives use local continuous lifts. The test needs no choice of eigenstate labels. Equivalently the second entry uses differences of diagonal expectations of \(Z_x\) because \(U_B^*\partial_{h_x}U_B=-i Z_x\). The additional input relative to a simple level-spacing bound is on sensitivities. In fact [REPLICAS (R7)](REPLICAS.md) proves that a bound just on the smallness of these velocities also suffices. It permits individual differences exponentially small in \(l\), including the sizes one might expect in an extended system. The test has no spatial localization, trace-memory lower bound or multiscale construction in its definition.

For \(B\), also allow either or both of its two endpoint kicks to be set to zero, with no change in the fields or bonds. Denote the minimum of (I1) over these at most four versions, including the unmodified one, by \(m_*(B)\). This detail makes it possible to use arbitrary bounded diagonal interactions. The test is on physical open chains. With uniform fields on the circle, it suffices to check unmodified open chains as explained below.

**Hypothesis S (unproved for the interacting model).** There are fixed \(C_0<\infty,\nu>0\) such that
\[
      \Pr\{m_*(B)<u\}\le C_0^l u^\nu,\qquad 0<u<1 .                 \tag{I2}
\]
Use all intervals and the same constants over the parameters where one wants a uniform result. Each test is an integral of an explicit finite-matrix statistic over the stated disorder law. Below we give the smaller set of thresholds actually needed.

**Endpoint reduction for iid uniform angles modulo \(2\pi\).** Suppose (I2) holds with \(m\) in place of \(m_*\). In any version with frozen endpoints, decompose into sectors of their fixed signs. Within a sector the period on the remaining interval is the unmodified period up to a phase, with longitudinal angles at its ends shifted by the corresponding bonds times the frozen signs. This follows by inserting the signs in the diagonal layer. Apply the same test to the shorter interval. Its shifted fields still have their product law, also conditional on the boundary bonds, since those bonds are independent of the remaining couplings. The derivatives in the remaining variables agree with those of the shorter interval. Between distinct sectors some frozen field gives derivative of magnitude 2 and, conditional on the other variables, the probability of a chord below \(u\) is at most \(C u\) for each pair by uniform rotation in that field. This also handles an empty remaining interval. Sum over at most \(4^l\) cross-sector pairs, at most four sectors and four endpoint choices, decreasing \(\nu\) to \(\min(1,\nu)\) if needed and increasing \(C_0\). Thus the same form of (I2) follows. For general density bounds use the explicit endpoint versions.

**Theorem.** For fixed \(H,M,J_{\max},C_0,\nu\), there are \(c,C,\gamma_0>0\) such that under (I2) and \(0<\gamma<\gamma_0\), for each tagged site \(x\), in each finite open chain and on the infinite line,
\[
       \Pr\left\{\sup_{n\in\mathbb Z}(1-C_x(n))>
                                      C\gamma^{\beta}\right\}
                        \le C\gamma^c,                             \tag{I3}
\]
where \(\beta<1\) is fixed sufficiently close to one. In particular \(\mathbb E\mathcal M_x\ge 1-C'\gamma^{c'}\) with \(c'>0\).

Almost surely on the infinite line there exists a trace-preserving automorphism \(\mathcal W\) of the norm closure of local observables such that all
\[
                        Q_x=\mathcal W(Z_x)
\]
are exactly stroboscopically conserved. They are commuting Hermitian involutions and the trace of each nonempty finite product with distinct indices is zero. Both \(\mathcal W\) and its inverse send a local observable into one with exponentially decreasing operator-norm tails in distance, with a random onset distance depending on its original interval. Outside a set of sites of upper density at most \(C\gamma^c\) along centered intervals, \(\|Q_x-Z_x\|\le C\gamma^{\beta/2}\). This asserts simultaneous existence. The fixed-site probability bound (I3) concerns the observable itself and does not require a choice of automorphism.

**Check at zero interaction.** For \(J_x=0\) and \(|g_x|\le 1/4\), (I2) holds uniformly, for example with \(\nu=1/2\). The one-spin angles are \(\pm\omega\) with \(\cos\omega=\cos g_x\cos h_x\). For a pair of product levels pick any site on which their signs differ. Its contribution has derivative of magnitude
\[
             2|\cos g_x\sin h_x|/\sin\omega\ge |\sin h_x|
\]
away from the null degeneracies of that site. Conditional on other fields, \(|\sin h_x|<\sqrt u\) costs \(O(\sqrt u)\). On the remaining bounded number of intervals the difference is monotone, has bounded variation (at most \(2\pi\) on each monotone branch), and has slope at least \(\sqrt u\). The preimage of a chord of size \(u\) has length \(O(\sqrt u)\). A union bound over at most \(4^l\) pairs proves the assertion. This check is only at a solvable limit. No continuity in the couplings uniformly in \(l\) is inferred.

## 2. Periodic transformations — **proved**

The time variable in a period is \(s\in[0,1]\). Write \(P_H(s)\) for the propagator starting at the identity for a bounded piecewise continuous Hermitian matrix profile \(H(s)\). Use the supremum norm in time, denoted by \(\|\cdot\|_\infty\), with operator norm for matrices. All estimates also hold with essential suprema. The formal expression
\[
                     \mathcal K(H)=H-i\partial_s
\]
records a change of frame. Conjugation by a periodic absolutely continuous unitary \(F(s)\) means replacing \(H\) by \(F H F^*+i\dot F F^*\), which conjugates \(P_H(1)\) by \(F(0)\). All such identities follow by differentiating the ordinary finite-dimensional equation for the propagator. We use neither a truncation in harmonics nor a logarithm of the many-body unitary.

Realize the kick by doubling the diagonal Hamiltonian on the first half of the period and doubling the transverse one on the second. Write \(q(s)=2\mathbf1_{[0,1/2)}(s)\), \(D_h=\sum_x h_x Z_x\), \(b(s)=\int_0^s(q-1)\). In the frame \(F(s)=e^{ib(s)D_h}\) the field is constant, bonds are unchanged, and each transverse term rotates on its own site. This frame is the identity at both stroboscopic endpoints. Since \(|b|\le 1/2\), we have
\[
 H^{(0)}(s)=D_h+q(s)\sum_x J_x Z_x Z_{x+1}+\sum_I V_I(s),\qquad
 \|V_I\|_\infty,\ \|\partial_{h_y}V_I\|_\infty\le\gamma^{|I|}.    \tag{I4}
\]
In the perturbation assign the rotated kick at \(x\) the interval \(I_x=\Lambda\cap[x-1,x+1]\), extending it by identities on the neighbors. The estimates in (I4) apply to each assigned kick separately, as \(2|g_x|\le\gamma^3\). If two kicks share an interval in a two-site volume, index them separately, or combine them at the matrix-unit level where their flip sets are distinct. All profiles use only disorder in their intervals. Keep the strong bonds in the diagonal part as individual summands, which will not be treated as perturbation diagrams. This is the input replacing DHH (7.6)–(7.9).

### 2.1. Periodic inverse

For a real periodic profile \(D\) put
\[
    d(D)=\tfrac12|1-e^{-i\int_0^1D(s)\,ds}|,\qquad
    L_D=(D-i\partial_s)^{-1}
\]
with periodic boundary conditions, when \(d(D)>0\). The unique solution \(a=L_D v\) satisfies \(\dot a=i(v-Da)\). Integrating over the period ending at \(s\) gives
\[
 a(s)=\frac{i}{1-e^{-i\int_0^1D}}\int_{s-1}^{s}
         e^{-i\int_u^s D}v(u)\,du,\quad
 \|L_D\|_{\infty\to\infty}\le (2d(D))^{-1}.                       \tag{I5}
\]
Also \(L_{-D}\bar v=-\overline{L_Dv}\). For multiplication \(M_f\) by \(f(s)\),
\[
                    L_D-L_E=-L_D M_{D-E}L_E.                      \tag{I6}
\]
Indeed applying \(D-i\partial_s\) to both sides gives the same result. The multipliers and inverses need not commute.

For diagonal \(E(s)\), solve for an anti-Hermitian periodic \(A(s)\) by entries for the Hermitian perturbation \(V_{\rm per}\) selected for elimination. For a matrix unit connecting configurations \(\sigma,\tau\), use (I5) on its coefficient with \(D=E_\sigma-E_\tau\). Paired adjoint entries give the required sign. Thus
\[
 V_{\rm per}+[A,E]+i\dot A=0 .
\]
If \(V=V_{\rm per}+V_{\rm non}\), conjugating \(\mathcal K(E+V)\) by \(e^A\) gives \(\mathcal K\) of the profile
\[
 E+\sum_{n\ge1}\frac{n}{(n+1)!}\operatorname{ad}_A^n V_{\rm per}
    +\sum_{n\ge0}\frac1{n!}\operatorname{ad}_A^n V_{\rm non}.     \tag{I7}
\]
To see this, differentiate the conjugation of \(\mathcal K(E)\) by \(e^{uA}\) with respect to \(u\), obtaining the conjugate of \(-V_{\rm per}\), and integrate from 0 to 1. Only bounded multiplication operators enter the series. This gives precisely the product and factorial rules in DHH (7.12)–(7.18), pointwise in \(s\).

### 2.2. Lifts and a periodic change of basis in a finite sector

For an \(r\)-dimensional profile \(T\), list the eigenvalues of \(P_T(1)\) as \(e^{-iE_j}\), using the unique list with
\[
 E_1\le\cdots\le E_r\le E_1+2\pi,\qquad
               \sum_j E_j=\int_0^1\operatorname{Tr}T(s)\,ds.      \tag{I8}
\]
The determinant equation gives the sum modulo \(2\pi\). Sort in any half-open interval of length \(2\pi\), then move the first angle to the end adding \(2\pi\), or do the inverse operation, until the sum is right. Each possible sorted list of span at most \(2\pi\) is obtained this way, including splitting coincident points between the two endpoints. Each move increases the sum by exactly \(2\pi\). In particular the list is unique even at multiplicities.

The following estimates have no dimension factor,
\[
   \max_j |E_j(T)|\le \|T\|_\infty+2\pi,\qquad
   \max_j |E_j(T)-E_j(T')|\le\|T-T'\|_\infty .                   \tag{I9}
\]
For the second, interpolate linearly in \(T\) by \(u\in[0,1]\). The list varies continuously by compactness, the first bound and uniqueness. The period matrix varies at speed at most \(D=\|T-T'\|_\infty\), by integrating the propagator equation in the interaction frame. Each eigenvalue after a displacement \(h\) is within chord distance \(D|h|\) of the old spectrum, by applying the old normal matrix minus that eigenvalue to a new eigenvector. By continuity, for fixed \(u\) and small enough \(h\) the nearby old value for entry \(j\) is its own, ignoring multiplicity. Thus the upper local slope of each real lift in absolute value is at most \(D\), by the small-chord limit. This gives the Lipschitz bound on the whole segment. For example, starting at any point the upper affine bound with slope \(D+\epsilon\) extends to the right from the last endpoint of any interval on which it holds, by continuity and the local slope bound. Apply also to the negative lift and let \(\epsilon\downarrow0\).

Set \(E=\operatorname{diag}(E_j)\), let \(P\) have the corresponding orthonormal eigenvectors as columns and define
\[
                 Q(s)=P_T(s)P e^{isE}.
\]
Then \(Q(1)=Q(0)=P\) and \(Q^*\mathcal K(T)Q=\mathcal K(E)\). For two simple spectra with minimum chord gap at least \(\eta>0\), one can align the constant phases of their columns so that
\[
           \|Q-Q'\|_\infty\le 8\sqrt r\,\eta^{-1}\|T-T'\|_\infty .\tag{I10}
\]
In fact for \(D<\eta/2\), the new eigenvalue with the same index is within \(D\) by (I9), and the component of its unit vector orthogonal to the old eigenspace is at most \(D/(\eta-D)\) by the old eigenbasis expansion. Phase alignment costs at most \(\sqrt2\) times that component. Use the Hilbert–Schmidt norm for the columns and add \(2D\) for the two time-dependent factors. For \(D\ge\eta/2\) use \(\|Q-Q'\|_\infty\le2\). The same estimates apply sector by sector when a fixed family of projections commutes with the profiles at all times.

## 3. The multiscale construction — **proved using the indicated DHH combinatorics**

I give the correspondence in detail because the static localization theorem by itself does not apply to the drive. The only external ingredients used in the proof are the spatial and counting results identified below and in §§6–7. In particular DHH's analytic perturbation estimates and its homogeneity step for estimating probabilities will be replaced. Throughout, the symbol \(g\) in a diagram formula denotes a diagram, with the kick written \(g_x\).

### 3.1. Spatial data

Use exactly the landscapes of DHH §§2–4, their diagram sets in §5 and their equivalence classes in §11.1. Here is a description including the conventions that matter to the proof. Fix \(K\ge100\), \(L_k=(1+\beta)^k\), \(\beta\) close enough to 1 as specified below. A landscape has disjoint active intervals (spots) and a collection of previously treated intervals (metaspins). Start empty. A metaspin of creation scale \(i\) has a core \(J_0\) and four collars, forming nested intervals \(J_0\subseteq\cdots\subseteq J_4=m\), \(|m|\le K L_i\). Older metaspins intersecting it are wholly inside its core or one of its collars. The hybrid length of an interval is the sum of the weights in its partition into maximal contained metaspins and remaining singletons. Weights are \(L_i/2\) and \(1\), respectively. Each collar is formed on each side by taking whole maximal old objects up to and including the first crossing of hybrid length \(L_{i+1}\), or to the physical endpoint. At least one side of every created metaspin has all four layers full.

The spatial rules at scale \(k\) are those of DHH §3. New activations and old active spots are merged on intersection to form the half-step spots. After the perturbative step the cores with intersecting collared intervals are fused by taking interval hulls and recomputing collars until the collared intervals are disjoint. A collared interval equal to the whole chain ends the construction. Newly fused spots and cores longer than \(L_{k+1}\) wait. Of the rest, spots exceeding \(K L_k\) with collars are enlarged to their collared intervals and wait. The remaining spots are proposed for treatment. Failure enlarges the spot to its collared interval, success creates a metaspin. Use DHH's orders of active spots exactly, including the order reset on failure. The choice of activations and successes is given in §7 below. For the estimates fix an arbitrary admissible history of these spatial decisions.

A diagram \(g\) is a term supported on an interval \(I(g)\), with one matrix-unit label \(\alpha(g)=(\sigma,\tau)\) and coefficient profile \(v(g)\). Its active set \(\mathcal A(g)\) consists of coordinates where the two labels differ. At scale zero expand the kicks in matrix units on \(I_x\), retaining the labels with the flip exactly at \(x\) and all possibilities for the unchanged neighbors. Use order and bare order \(|g|=\|g\|=|I(g)|\) and factorial \(g!=1\). At integer scale \(k\), \(H^{(k)}=E^{(k)}+V^{(k)}\) as in DHH (7.1)–(7.5). The perturbations are indexed by \(\mathcal G^{(k)}\). The diagonal \(E^{(k)}\) consists of
* the energies of the partition into maximal energy supports, which are singletons \(\{x\}\) or \(J_2(m)\), carrying \(h_x Z_x\) or a constant-in-time diagonal energy \(E(m)\),
* extracted diagonal diagrams \(f\in\mathcal D^{(k)}\), with the profiles they had upon extraction and \(|f|<L_k\),
* the surviving bare bond terms \(q(s)J_x Z_x Z_{x+1}\), initially all present and dropped when contained in a newly treated energy support \(J_2\).

There are no extracted diagrams initially. Candidates for perturbative elimination are off-diagonal \(g\) of order in \([L_k,L_{k+1})\) disjoint from old active spots. After the activation decisions, eliminate the candidates whose domains are **not contained** in any half-step spot. This is the only change from candidate to actual tests. The same triads go with a surviving center. Use inclusive containment throughout.

Each triad \(t=(g,g',g'')\) consists of the center and two possibly empty gap diagrams from \(\mathcal D^{(k)}\), as in DHH (5.4)–(5.5). A nonempty gap must meet the active set of \(g\). The left one extends strictly to the left, the right one strictly to the right and no farther left than the left one (or the center if the left is absent). Each gap label must match one of the two center labels on their intersection, and the gap labels agree outside the center wherever both are present. The resulting matrix unit extends the center by these exterior diagonal labels. Its domain is the union. Bare orders add and factorials multiply. Orders add except that for a crowded center, \(\beta|g|\ge\ell_h(I(g))\), use \(|g|_{\rm r}=\max\{\ell_h(I(g)),\beta L_k\}\) for the center. Empty gaps have zero orders and factorial one.

Apply (I7) with the eliminated diagrams as \(V_{\rm per}\). The single-unit expansion of \(A\) into triads is given in §3.2. Extract the order-\(<L_{k+1}\) diagonal diagrams of \(\mathcal G^{(k)}\) in the zeroth term, carrying over the remaining uneliminated diagrams. For a commutator word with \(n>0\), the root diagram and \(n\) successively appended triads have the exact rule of DHH (5.6)–(5.7), (7.16)–(7.18). Append left or right with the corresponding sign, omitting vanishing products. Each triad must meet the active set of an earlier constituent or vice versa, since otherwise its commutator is zero. Nonzero products are again single matrix units. Domains unite, orders and bare orders add, factorials multiply with the extra factor \(n!\). Use the same adjoint pairing at every step. Adjoint switches the side of appending, canceling the sign from anti-Hermitian triads. In particular diagonal sums restricted by domain, order and scale are real, even if individual diagonal coefficients are complex.

The geometric estimates used are DHH (5.8), (6.1)–(6.11) and Lemma 6 (10.25). In particular
\[
 \ell_h(I(z))\le |z|\le\|z\|,\quad |I(z)|\le 2K|z|,\qquad
   \beta L_k\le |t|< L_{k+1}+2L_k,\quad |g|_{\rm r}\le \beta|g|
                                                                    \tag{I11}
\]
for diagrams or triads \(z\), scale-\(k\) triads \(t\), and crowded eliminated centers \(g\) in the last inequality. Off the active spots, diagram orders are at least \(L_k\) at integer scale and \(L_{k+1}\) at the half step. We use DHH Proposition 1 (9.2), valid for \(\beta>(\sqrt3-1)/2\),
\[
     \sum_{g\in\mathcal G^{(j)},\ x\in I(g),\ \|g\|=w}1/g!
                                                \le C_{\rm comb}^{w}  \tag{I12}
\]
for all half-integer and integer scales, sites and positive integer bare orders. The time dependence does not enter the count. More precisely, for every prescribed history we take a subset of DHH's initial labels on their intervals. Generate later diagrams, gap lists and triads by the same rules starting from just that subset, without deleting labels according to coefficient values. These sets inject into the original spatial lists by induction. Keep the marks and equivalence relation on each resulting tree from DHH. No tree has a changed constituent, scale, order or factorial. In particular the counts remain upper bounds, and the geometric lemmas apply to every retained tree. The bare bonds contribute to the diagonal differences but introduce no gap labels, as verified next.

### 3.2. The ordered expansion for one eliminated diagram

If a surviving diagram has an active site in \(J_2(m)\), it contains **all of** \(m\) in its domain. This is DHH (11.11). It follows from the re-expression rule in §3.3, the inclusion of every constituent domain in a concatenation, and the collar rule for new active sites at later treatments. Thus every partition energy support contributing to a difference for the center lies in \(I(g)\).

A second property is that every active site of a perturbation diagram has both of its physical neighbors, when present, inside its domain. This holds for the initial labels by (I4). A triad extends its center by unchanged labels, and the active set of a product is contained in the union of the active sets. In re-expression at a new \(m\) any newly active site lies in \(J_1(m)\), with both available neighbors inside \(J_2(m)\) by the collar rule, and the whole of \(m\) is included. This proves the property inductively. Hence **every surviving bare bond contributing to a difference for the center is also inside** \(I(g)\). It never contributes to an increment under enlargement. This is the reason for the initial support convention.

Fix an exterior spin configuration, and take the difference of diagonal entries at the two labels of \(g\) with this exterior. Let \(D_{uv}(s)\) be the difference of the partition energies and surviving bare bonds plus differences of extracted diagonals contained in \(I(g)\) expanded by \(u\) sites left and \(v\) right, clipped to the chain. These are DHH (8.3)–(8.10) as profiles. Write \(L_{uv}=L_{D_{uv}}\) and let \(X_{uv},Y_{uv}\) be multiplication by \(D_{uv}-D_{u-1,v}\) and \(D_{uv}-D_{u,v-1}\), respectively. With offsets \(p,q\) large enough to reach the two ends, the ordered version of DHH Lemma 4 (8.11) is
\[
\begin{split}
 L_{pq}={}&L_{00}-\sum_{v=1}^q L_{0v}Y_{0v}L_{0,v-1}
                 -\sum_{u=1}^p L_{u0}X_{uq}L_{u-1,0}\\
 &+\sum_{u=1}^p\sum_{v=1}^q
   \big[L_{uv}Y_{uv}L_{u,v-1}X_{uq}L_{u-1,v}
      +L_{u,v-1}X_{uq}L_{u-1,v}Y_{u-1,v}L_{u-1,v-1}\big].         \tag{I13}
\end{split}
\]
First telescope in \(u\) using (I6). Then telescope \(L_{0q}\) and \(L_{uv}X_{uq}L_{u-1,v}\) in \(v\), holding \(X_{uq}\) fixed and differencing first the left and then the right inverse. This proves (I13) for arbitrary finite \(p,q\).

Apply (I13) to \(v(g)\). Expanding each increment into signed individual diagonal coefficients gives exactly the gap choices in §3.1, including the possibility of the same diagram at both positions. The last term requires \(\min I(g'')>\min I(g')\). This follows from the left boundary \(u-1\) of \(Y_{u-1,v}\). The signs multiplying a gap coefficient are fixed by the two spin configurations, since exactly one matches when the label contributes. All inverse profiles in a triad use only truncations within its domain. The resulting sum of one or two ordered terms is its scalar coefficient profile \(a(t)\). This gives the matrix-unit decomposition of \(A\) by equality on every exterior configuration.

Use offsets \(r,s'\) of the left and right gap diagrams, respectively (zero when absent), and \(d_{uv}=d(D_{uv})\), equal to 1 for negative indices. Put
\[
   P_1=d_{r,s'}d_{r,s'-1}d_{r-1,s'},\quad
   P_2=d_{r,s'-1}d_{r-1,s'}d_{r-1,s'-1},\quad
                      R(t)=P_1^{-1}+\chi P_2^{-1},                   \tag{I14}
\]
where \(\chi\) is one precisely when both gaps are present and the strict inequality of left endpoints holds. Set \(P_2=1\) when \(\chi=0\). Evaluation uses the labels of the triad. By (I5),
\[
        \|a(t)\|_\infty\le R(t)
         \|v(g)\|_\infty\|v(g')\|_\infty\|v(g'')\|_\infty,         \tag{I15}
\]
with factor one for an empty gap. This replaces DHH (10.3)–(10.5) by an inequality. The sign or a cancellation between the two terms will never be used for this bound.

Use the type I test \(P_1,P_2\ge\varepsilon^{|g|}\). If it holds for all triads of an eliminated center, every inverse needed in the telescoping argument exists. For a given configuration and truncation, shrink both offsets to the extremes of the contributing gap diagrams actually included, retaining zero where no extension is needed. The truncated difference is unchanged. Choose gap diagrams realizing the two nonzero extremes, if any. These define a compatible triad whose first product includes the shrunk denominator, even if both extremes are realized by one diagram. The same argument works with a restriction to an interval containing the center, using only tests within that interval.

### 3.3. Treatment of a spot

Form \(H_p(m)\) on \(J_p(m)\), \(p=2,3\), from the half-step profile as in DHH §7.4 after (7.20). Take all partition energies and surviving bare bonds with supports there, the old and newly extracted diagonals with domains there, and the perturbation terms with domains contained in \(J_1(m)\) only. Two facts follow from the collar lengths and (I11).
* Any half-step perturbation in \(m\) of order \(<L_{k+1}\) meets an active spot, necessarily this core, and lies in \(J_1(m)\).
* Every extracted diagonal meeting \(J_1(m)\) lies in \(J_2(m)\).

Indeed, exiting the next layer requires containing a complete one-sided collar of hybrid length at least \(L_{k+1}\). These statements use that a treatable core was not fused at the collar step.

Diagonalize \(H_2(m)-i\partial_s\) by the periodic \(Q_m\) of §2.2 in each fixed sector of the second collar \(J_2\setminus J_1\). All off-diagonal terms act within \(J_1\), so the unitary preserves the sector throughout the period. Use a fixed enumeration of the signs in \(J_1\) for assigning the ordered energies in each sector. Replace these terms by \(E(m)\) on \(J_2\). All old partition energies outside \(J_2\) are disjoint from it, and all unabsorbed extracted terms commute with this change since they are diagonal and disjoint from \(J_1\). The same holds for the surviving bare bonds not wholly in \(J_2\), since any nearest-neighbor bond meeting \(J_1\) lies in \(J_2\). Bonds wholly in \(J_2\) are absorbed and no longer included separately. In particular the transformed \(H_3\) is diagonal, with profile
\[
                     \mathcal E_3(m)=E(m)+H_3(m)-H_2(m).            \tag{I16}
\]
At each step the newly treated intervals are disjoint so take the product of all their changes of basis.

For a remaining half-step perturbation diagram, include in its domain the whole of each newly created \(m\) for which it meets \(J_3(m)\). Expand the matrix unit, extended by identities, in the new bases as in DHH (7.25)–(7.30). Outside \(J_1(m)\) the new labels are the same, extended diagonally at extra sites. On \(J_1(m)\) arbitrary modifications are allowed if the old domain meets that interval or the old active set meets \(J_2(m)\). Otherwise the old operator commutes with \(Q_m\), so simple diagonal extension suffices. For each choice the coefficient acquires one factor per incorporated interval, a matrix element of the conjugated extended matrix unit, of modulus at most 1. Neither order nor factorial changes. This is exactly DHH §5's re-expression rule. The derivative of the frame has already been absorbed at the transformation of \(H_2\). It contributes no additional term to this rule.

These operations use the same spatial histories even for complex coefficient profiles. One may choose constant column phases by projecting a fixed ordered basis on the eigenspaces and using the first nonzero projection. On a simple spectrum any two choices differ by a constant diagonal column phase. Such changes have no effect on the tests. Immediately after treatment they conjugate by a constant diagonal unitary supported on \(J_2(m)\). Each matrix unit either commutes with it or spans that support in its domain by (11.11) of DHH, so it acquires a constant phase. This property is preserved by (I13) and ordered products because the diagonal differences are unchanged. At a later treatment the support is disjoint from the new energy support or entirely inside it. In the latter case take the conjugated eigenvectors by applying the inverse diagonal phase to the new basis, which absorbs it. The ordered lists are unchanged by (I8), and the changes of basis respect the sectors. This also proves invariance of each diagonal coefficient and of the modulus of each triad coefficient, the periodic counterpart of DHH Lemma 10(2).

## 4. Uniform bounds on each prescribed history — **proved**

### 4.1. Tests and local comparisons

Use DHH (10.1)–(10.2),
\[
 B(z)=\frac{\delta^{\|z\|-|z|}}{z!}(\gamma/\varepsilon)^{|z|},
 \qquad B_{\rm r}(z)=\varepsilon^{|z|}B(z).
\]
For \(t=(g,g',g'')\) supplement type I in §3.2 with type II, \(\|a(t)\|_\infty\le B(t)/4\) when \(g\) is non-crowded. Type II is automatic for a crowded center. Perform it only when type I holds. For a successful treatment at scale \(i\), require the following physical event, denoted \(S(m)\),
\[
          m_*(J_p(m))\ge 2\varepsilon^{a L_i},\quad p=2,3 .           \tag{I17}
\]
Here \(m_*(B)\) uses (I1) with the endpoint choices of §1. In formulas involving a metaspin \(m\), \(J_p(m)\) always denotes its spatial interval. Use a small fixed \(a>0\). By (I2) and \(|m|\le K L_i\), for sufficiently small \(\varepsilon\)
\[
    \Pr(S(m)^c)\le 2\max(1,C_0)^{K L_i} (2\varepsilon^{a L_i})^\nu
                             \le\varepsilon^{a\nu L_i/2}.         \tag{I18}
\]
This is for each **prescribed** metaspin. No conditioning on its creation is made. It suffices to assume the last bound of (I18) for the thresholds in (I17) and all geometrically possible prescriptions. In particular, only a bounded number of exponentially small thresholds per length are used, since \(L_i\le |m|\le K L_i\) and \(L_i\) grows geometrically. For either tested box itself there are at least two full layers on one side, so \(2 L_i\le |J_p(m)|\le K L_i\).

On an interval \(J\), let \(N_{<k}(J)\) be the event that at integer steps \(i<k\) the type I and II tests passed on all used triads with domains contained in \(J\), and (I17) holds for all created metaspins contained in \(J\) including those later incorporated in others. This is DHH (11.8) with the new tests. At step zero it is the whole space. The definition is recursive, holding the spatial decisions fixed, and makes no assertion about which tests *failed* in obtaining those decisions. Badly defined expressions outside the required preceding events are immaterial. Write \(N(z)=N_{<k}(I(z))\) at integer scale \(k\).

Only dependencies whose domains lie inside \(J\) are needed. In addition to the containment of constituents in their product domains, the two active-site properties preceding (I13) apply to the partition energies and bare bonds of a truncated difference. Each older metaspin contributing a partition energy to \(H_2,H_3\) of a metaspin contained in \(J\) lies inside the respective box by non-bisection. A re-expression contains its precursor and all incorporated metaspins. This proves locality on the preceding events by induction as in DHH Lemmas 7 and 10(1). These observations apply also when the boundary of \(J\) cuts a larger metaspin which is not used in those dependencies.

For two samples on the same such event differing only at \(h_y\), write \(d_h=|h'_y-h_y|>0\), and use \(\operatorname{Lip}_y F\) to denote the two-point quotient in supremum norm. Align the column phases at each treatment between the samples as in (I10), after the previous alignments. These are simultaneous choices for all terms in the comparison. Whenever \(y\notin J_2\) the local inputs coincide and the frames can be taken identical. By the phase invariance in §3.3 this does not change preceding events or diagonal data. No interpolation through the preceding event is required.

### 4.2. Induction

We prove, on the preceding events, at integer steps through \(k\) and the intervening half steps, for domains contained in \(J\),
\[
 \|v(f)\|_\infty\le B(f),\qquad
 \operatorname{Lip}_y v(f)\le B(f)\varepsilon^{-b M_{j_*(f)}},\qquad
 \|a(t)\|_\infty\le
 \begin{cases}
     B_{\rm r}(t)/2 & \text{crowded center},\\
     B(t)/4 & \text{otherwise}.
 \end{cases}                                                       \tag{I19}
\]
The triads here are those with tests already passed. Following DHH (10.22)–(10.26), \(j_*\) is the last scale of modification (initial, concatenation or re-expression), \(M_i=L_i\), \(M_{i+1/2}=L_i(1+\beta/2)\), \(M_{j_*}\le (1+\beta)|f|/\beta\). Write \(b_*=(1+\beta)b/\beta\). Simultaneously, all partition energies used at step \(k\) are bounded per site in norm, and in \(\operatorname{Lip}_y\) for the entire energy term, by a common \(Q_k\le C(k+2)^2\). The latter bound is for a single varied field, hence no length factor. Constants may depend on \(K,\beta,a,H,M\) throughout.

At zero these claims follow from (I4). Take \(C_{\rm comb}\delta\le1/2\). For already controlled terms, with \(\gamma\le\delta\varepsilon^{1+b_*+A}\) and any fixed \(A>0\),
\[
      \|v(f)\|_\infty,\ \operatorname{Lip}_y v(f)
        \le \frac{\delta^{\|f\|}}{f!}\varepsilon^{A|f|}.          \tag{I20}
\]
For each scale the weights \(\delta^{\|f\|}/f!\) sum over domains containing a given site to at most \(2C_{\rm comb}\delta\) by (I12). For the extracted diagonals together the sum is still \(O(\delta)\). Indeed group by bare order \(w\) and last modification scale \(j_*\). There are \(O(1+\log w)\) such scales by the displayed bound on \(M_{j_*}\). Each diagram at that scale can be carried unmodified to extraction at most once. Apply (I12) and sum the resulting geometric series with this extra factor as in DHH Lemma 12 (11.15). Thus restricting to \(|f|\ge u\) gives at most \(C\delta\varepsilon^{Au}\) per site for (I20), both for the perturbation at a fixed scale and for an arbitrary subcollection of extracted terms. Only domains containing \(y\) have nonzero quotient. These bounds give absolute convergence for all the expansions at each finite-volume step. For triads one can sum the three weights separately, since the gaps come from the extracted collections. More detailed locality bounds are given below.

Suppose (I19) is known through integer step \(k\). Under type I, \(R(t)\le2\varepsilon^{-|g|}\). By (I15), for a crowded center
\[
  \|a(t)\|_\infty\le 2 B_{\rm r}(t)
       \left[(\gamma/\delta)^{1-\beta}\varepsilon^{-4}\right]^{|g|}.
\]
Indeed \(q=|g|-|g|_{\rm r}\ge(1-\beta)|g|\) and the gap orders are each below \(L_k\le |g|\). The quotient of the three \(B\) factors by \(B_{\rm r}(t)\) is \((\gamma/\delta)^q\varepsilon^{-|g|-|g'|-|g''|}\). Take the bracket at most \(1/8\). For a non-crowded center use type II directly. This proves the generator bounds.

The profile \(D_{uv}\) has \(\operatorname{Lip}_y\) at most \(2Q_k+C\delta\) by (I20) and disjointness of partition supports. The surviving bare bonds have zero field derivative. In each of the at most two terms of (I13) contributing to one triad, every inverse has norm at most \(\varepsilon^{-|g|}\), since all normalized chords lie in \([0,1]\) and their product is tested. By (I6) its two-point quotient is at most \((2Q_k+C\delta)\varepsilon^{-2|g|}\). A telescoping product difference therefore gives
\[
  \operatorname{Lip}_y a(t)\le C B(t)
       [\varepsilon^{-b L_k-3|g|}
             +(k+2)^2\varepsilon^{-4|g|}]
      \le B(t)\varepsilon^{-(b+c_3)L_k}.                          \tag{I21}
\]
Here the product of the three \(B\)'s is at most \(B(t)\) since \(\gamma\le\delta\varepsilon\), their last modification scales are at most \(k\), and we allow mixed endpoints for the inverses. The constant \(c_3\) is independent of \(b,\gamma\) for \(\varepsilon\le1/2\), since \(|g|<2L_k\). Summed generators are absolutely continuous. Indeed by the full homological equation each center has bounded derivative in time controlled by its inhomogeneous term and the product with the diagonal profile. Summing these bounds is finite for fixed volume by (I19), including summability of the restricted triad expansions.

For a concatenation with \(n\ge1\), (I7) gives \(\|v(f)\|_\infty\le 2^{-n}B(f)\). Its quotient is at most
\[
 B(f)\left[2^{-n}\varepsilon^{-b L_k}
       +n 2^{-(n-1)}\varepsilon^{-(b+c_3)L_k}\right].
\]
The factor \(1/n!\) is already in \(B(f)\). Taking \(b\beta/2\ge c_3+1\) proves (I19) at the half step. Unmodified terms retain their bounds.

### 4.3. Exact restriction and size of the omitted terms

For a proposed treatment at scale \(i=k\), put \(B=J_p(m)\), \(p=2,3\). Keep diagram terms with domain contained in \(B\), and partition energies and surviving bare bonds with support contained in \(B\), before combining any equal matrix elements. The restriction of the half-step generator \(\mathcal K(H^{(i+1/2)})\) is obtained by periodic changes of frame from the physical free drive on \(B\) with the following specific endpoint convention. Omit a kick at \(x\in B\) if \(I_x\not\subseteq B\), that is, if an actual neighbor in the ambient finite chain lies outside \(B\). Denote this period by \(U^{\rm end}_B\). It is one of the versions tested by \(m_*(B)\). A physical endpoint of the ambient chain is not by itself a reason to omit a kick.

Here is a verification of this periodic version of DHH Lemma 8. Initially the assertion follows from (I4) with the specified intervals. Every contained kick has all its neighboring diagonal projectors, whose sum is the identity. Kicks without their entire assigned interval have no retained label. At every perturbative step use only triads contained in \(B\). For a center in \(B\) all contributing partition energies and bare bonds are retained by §3.2. In (I13) stop the offsets at the ends of \(B\), changing the left increment to the one with this right cutoff. Expansion gives exactly the retained triads, with their **unchanged** inverses and signs. Thus the restricted sum solves the required homological equation and is anti-Hermitian by the adjoint pairing. A concatenation is retained exactly when all its constituents are. At a previous treatment the created metaspin was disjoint from \(B\) or contained in \(B\) by non-bisection. Restriction therefore commutes with the removal and basis changes at that step, as no domain can shrink. These statements use the fixed decisions even when the algorithm run afresh on \(B\) would make other ones.

Write the restricted profile as \(H_p(m)+T_p\). By the first collar property only perturbations of order at least \(L_{i+1}\) occur in \(T_p\). Thus (I20) gives
\[
     \|T_p\|_\infty,\ \operatorname{Lip}_y T_p
              \le C\delta K L_i\varepsilon^{A L_{i+1}}.            \tag{I22}
\]
This estimate is for the aligned frames of the two samples. No derivative of their accumulated change of basis is needed.

Fix \(A=32K\) and take \(a\) small, say \(a=1/(10^4 K)\). By (I17), the physical period \(U^{\rm end}_B\) on \(B\) has minimum chord spacing at least \(2\eta\), \(\eta=\varepsilon^{a L_i}\). By (I22), the period matrices with and without the tail differ by at most \(\eta/4\), using the integrated propagator equation. Around each simple eigenvalue of the physical period, the nearby effective period has one eigenvalue within that radius. This follows by the normal-matrix estimate in §2.2 along the path deleting the tail, since the disks are disjoint. Hence the effective spacing is at least \(\eta\), including between different sectors.

### 4.4. Closing the induction

For \(p=2,3\), \(\|H_p\|_\infty/|J_p|\) and \(\operatorname{Lip}_y H_p\) are at most \(Q_i+2J_{\max}+C\delta\) and \(Q_i+C\delta\), respectively, by (I20) and the disjoint partition supports. The variation uses only supports containing \(y\), and the bare bonds have zero field variation. The new energy obeys (I9) so we may use \(Q_{i+1}=Q_i+2J_{\max}+C\delta+2\pi\). Starting at \(\max(1,H)\), this satisfies the polynomial bound above independently of \(b\). By (I10),
\[
        \operatorname{Lip}_y Q_m\le C(i+2)^2
              2^{K L_i/2}\varepsilon^{-aL_i}
                       \le\varepsilon^{-c_2 L_i}
\]
with \(c_2\) independent of \(b,\gamma\). Only one of the disjoint metaspins in a re-expression can involve \(y\). Thus the coefficient bound is preserved and the quotient is bounded by
\[
        B(f)\left[\varepsilon^{-bM_{i+1/2}}+
                          2\varepsilon^{-c_2L_i}\right].
\]
Taking \(b\ge c_2\) and \(b\beta/2\ge2\) proves (I19) at the next integer step. This completes the local induction. The choices are consistent. Choose \(K,\beta,a,\delta\) first, then \(b\) as above. We can use \(\varepsilon=\gamma^{s_*}\) for any sufficiently small fixed
\[
     0<s_*<\min\{1/4,(1-\beta)/4,1/(1+b_*+32K)\}.
\]
For sufficiently small \(\gamma\), all the required inequalities hold, including \(\gamma^{1/4}\le\delta\varepsilon\).

## 5. An estimate for a single circular denominator — **proved**

This is the main change to the probability proof. Scaling the entire drive on a subinterval does not in general scale the quasienergies. We replace DHH Lemmas 13 and 15 and Corollary 4 by a comparison of level velocities in two frames.

### 5.1. A two-point estimate for deleting a small tail

Let \(H_0,H_1\) be two profiles, \(T_0,T_1\) tails, and set
\[
      D=\|H_0-H_1\|_\infty,\quad
      \rho=\max_j\|T_j\|_\infty,\quad d_T=\|T_0-T_1\|_\infty.
\]
Suppose \(P_{H_0}(1)\) has spacing at least \(\eta\), \(0<\eta\le1\), and \(D+\rho\le\eta/8\). Interpolate both profiles and both tails linearly in \(u\) from 0 to 1. For corresponding simple angles \(\phi\) without and \(\psi\) with the tail, matched in the disjoint disks about the spectrum at \(H_0\), one has
\[
   |\psi(1)-\psi(0)-\phi(1)+\phi(0)|
                    \le d_T+16\rho D/\eta.                         \tag{I23}
\]
Use continuous lifts along the interpolation. Indeed the period matrices \(U,V\) without and with the tail differ by at most \(\rho\) at each \(u\) and the spacing of \(U\) is at least \(3\eta/4\). Their corresponding rank-one projections have distance at most \(2\rho/\eta\), by expansion of a perturbed unit vector in the unperturbed eigenbasis as in (I10). For rank-one projections this norm equals the length of the orthogonal component, by a two-dimensional calculation. For the derivative with respect to \(u\),
\[
 \dot U=-i\int_0^1 P_H(1,s)(H_1-H_0)(s)P_H(s,0)\,ds ,
\]
where the two-time propagators use the interpolated profile. This is obtained by differentiating the evolution equation. The analogous formula with the tail gives
\(\|\dot V-\dot U\|\le d_T+\rho D\), since the propagator changes on the two segments are bounded by \((1-s)\rho\) and \(s\rho\). Hence \(\|V^*\dot V-U^*\dot U\|\le d_T+2\rho D\). The derivative of a simple angle is the trace of \(iU^*\dot U\) against its spectral projection by differentiating the eigenvalue equation. Locally such a projection is differentiable, for example by integrating the resolvent around a small separating circle. Projection differences have trace norm at most twice the operator norm. This proves (I23) by integration. It is important that (I23) controls the *difference of the shifts*.

### 5.2. Which fields to integrate

Fix a triad \(t\) at scale \(k\) and a factor \(d_{uv}\) of (I14) with nonnegative indices. Let \(\Delta=\int_0^1 D_{uv}\) on \(N(t)\), so \(d_{uv}=|\sin(\Delta/2)|\). Use the following admissible boxes for its center \(g\), exactly the spatial choices of DHH (11.20).
* A singleton of the energy partition at scale \(k\) that is active for \(g\).
* \(B=J_3(m)\) when \(J_2(m)\) is in that partition, an active site lies in \(J_2(m)\), and no active site lies in \(m\setminus J_2(m)\).

Such a box always exists by DHH Lemma 14. Starting at any active site, if the second choice fails for a partition block containing it, move to an active site in its outer collars. Any partition block met there is a singleton or belongs to a strictly older metaspin inside these collars by maximality and non-bisection. Every admissible box lies inside \(I(g)\). Put \(\ell_B=0\) for a singleton, \(\ell_B=L_i\) for a metaspin of creation scale \(i\). We integrate **all** fields in \(B\), conditional on all remaining variables, including the kicks and bonds.

For a singleton \(B=\{y\}\), \(\Delta\) equals \(\pm 2h_y\) plus a remainder of two-point quotient at most \(C\delta\) in \(h_y\) by (I20). The surviving bond differences have zero quotient. For a metaspin let
\[
     G_B=\int_0^1(\mathcal E_3(m)_\sigma-\mathcal E_3(m)_\tau)\,ds
\]
using the two configurations of the triad restricted to \(B\). These are distinct. For two samples in \(N(t)\) differing at one field \(h_y\), \(y\in B\), we claim
\[
                  \operatorname{Lip}_y(\Delta-G_B)
                              \le C\delta\varepsilon^{A L_i/(2K)}.\tag{I24}
\]
Here are the geometric details of the argument in DHH (11.25) in this setting. All of \(m\) lies in the center, so the terms of (I16) are included in every truncation, up to terms of zero difference. They survive because no later treatment has an energy support meeting \(m\). Such a support would have to contain \(J_2(m)\), contradicting its maximality. No other partition energy using \(h_y\) contributes. The bare bonds outside the comparison have zero field quotient, and a bond in (I16) with nonzero difference is accounted for since the whole of \(m\) lies inside the center. For an additional extracted diagram to depend on \(h_y\), it must meet \(B\). If it exits \(B\) and touches an active site in \(J_2(m)\), it crosses the third layer. If it exits \(B\) and touches an active site elsewhere, that site must be outside \(m\), and it crosses the fourth. In either case it contains a full one-sided layer of physical length at least \(L_{i+1}\), hence its order is at least \(L_i/(2K)\) by (I11). If contained in \(B\), any diagonal extracted by step \(i\) is already accounted for. A later extraction there must have last modification at step \(i+1\) or later because an unchanged term cannot meet \(J_3(m)\) at treatment. The bound on \(M_{j_*}\) gives order at least \(\beta L_i\). Sum (I20) at \(y\) to obtain (I24). Both \(G_B\) entries individually have quotient at most \(C(i+2)^2\), by (I16) and §4.

### 5.3. Uniform conditional small-ball bound

For every admissible \(B\), uniformly in the variables kept fixed,
\[
  \Pr_{h_B}\{N(t),\ d_{uv}<u_0\}
       \le \min\{1,C |B|\varepsilon^{-6a\ell_B}u_0\},\qquad u_0>0 .
                                                                    \tag{I25}
\]
For singletons use the preceding quotient bound, taking \(C\delta<1\) and partitioning \([-H,H]\) into intervals of length at most \(1/2\). Within such an interval the two-point difference in \(\Delta\) has magnitude between \(d_h\) and \(3d_h\).

For a metaspin put \(\eta=\varepsilon^{a L_i}\). At each good sample in \(N(t)\), match the two effective phases of (I16) to the nearby physical phases on \(B\) by §4.3. By (I17), for at least one \(y\in B\) the derivative of their **physical** difference has magnitude at least \(2\eta\). Cover the good samples by these measurable choices of \(y\). Fix the other fields and split the \(h_y\) interval into pieces of length at most \(\eta^4/100\). We compare any two good samples in a piece for which this choice is valid.

In (I23) use as \(H_0,H_1\) the two aligned effective profiles \(H_3(m)\), and the corresponding omitted terms \(T_3\) as tails. Equations (I22), (I24) and the polynomial bounds in §4 imply, for small enough \(\varepsilon\) uniformly in \(i\),
\[
     D\le \eta^{-1}d_h,\qquad
     \rho\le\eta^8,\qquad d_T\le\eta^8 d_h,\qquad
     \operatorname{Lip}_y(\Delta-G_B)\le \eta^4 .
\]
Here \(C(i+2)^2\le\varepsilon^{-a L_i}\) after decreasing \(\varepsilon\). The same bound applies to either individual angle in (I16). The condition of (I23) holds. The full matrices at the endpoints are in general in different frames, but by exact restriction their spectra are the physical spectra. At both endpoints the labels match the *same local branches* of the physical period on the segment between the two field values. Indeed the latter moves by at most \(d_h\) in norm, and the comparison path stays in the disjoint disks of radius \(\eta/8\) around the starting effective spectrum. The physical path is also in those disks by \(\rho+d_h\le\eta/8\). Both matchings thus use the same isolated eigenvalue. The increments of lifts on the two paths agree, since the disks admit single-valued angles. For the effective path the prescribed individual angles at the endpoints differ by at most \(\eta^{-1}d_h\), so these increments also agree with those used for \(G_B\), without a multiple of \(2\pi\).

Along the physical segment the derivative of each angle is the expectation of \(Z_y\), as in (I1). Its change from its initial value is at most \(4d_h/\eta\) by the same spectral projection estimate as in (I23). Thus the physical gap increment differs from the starting derivative times the displacement by at most \(8d_h^2/\eta\). Applying (I23) twice and (I24) gives, with \(\lambda\) the starting physical difference derivative,
\[
  |\Delta'-\Delta-\lambda(h'_y-h_y)|
   \le 8d_h^2/\eta+(2\eta^8+32\eta^6+\eta^4)d_h
   \le \eta d_h .
\]
Consequently \(\eta d_h\le|\Delta'-\Delta|\le 3d_h<\pi\). This is a two-point inequality on a possibly very disconnected set.

For any two points in such a piece with \(d_{uv}<u_0\le1\), the angle differences agree modulo \(2\pi\) to within \(4\arcsin u_0\le2\pi u_0\) in circle distance. This bounds their actual distance by the preceding upper bound \(<\pi\). The set of field values has diameter at most \(2\pi u_0/\eta\). Integrate the density bounded by \(M\), sum over \(O_H(\eta^{-4})\) pieces, integrate the other fields, then sum over at most \(|B|\) choices. This gives (I25), even with 5 in place of 6. There is no assumption that a line segment stays in the local good event, nor a cost equal to the inverse of a radius of convergence for continuing all earlier rotations.

## 6. Many denominators — **proved using DHH's spatial lemmas**

For clarity I list the exact combinatorial inputs here, still on a fixed history. Use the trees of DHH §11.1, equivalence (11.1)–(11.4), the marks in §12.1, and pruning in §13. Vertices refer to occurrences. The tree of a center \(g\) is obtained by undoing concatenations (root diagram and ordered appended triads), triads (center and nonempty gaps at their extraction scales), and carry or re-expression (one precursor). Two triads in one class have the same data for computing (I14), including the configurations, central domain, all offsets, \(\chi\), and the scale. Their \(R\)'s therefore coincide. Likewise \(N(t)\) and the type I test are class events. The type II test itself need not be.

For a non-crowded center use these DHH results.
1. Proposition 7, (13.1)–(13.2). In the pruned expansion for \(g\), the sum \(F(g)\) of the orders stopped at marked non-crowded triads and at internal incorporation diagram leaves is at most \(C_K(1-\beta)|g|\). Take \(\beta\) fixed sufficiently close to one that this is at most \(|g|/2\). Other stopping vertices are scale-zero diagrams or crowded triads, with auxiliary metaspin vertices contributing no order charge here.
2. Proposition 4, §12.2. The remaining expanded triads, together with \(t\) itself, can be partitioned into six groups. In each group they can be ordered \(s_1,\ldots,s_n\) with admissible boxes \(B_i\) as in §5.2 for their own centers at their own scales, such that \(B_i\cap I(s_j)=\varnothing\) whenever \(j<i\). The boxes are disjoint and contained in \(I(g)\). This is an assertion about intervals. No dilation of the variables is used in it.
3. Lemma 25, especially (14.9). Over any fixed class \([t]\), the products of class functions on these expanded triads including \(t\) take at most \(2^{|g|-1}\) distinct forms. Indeed, apart from the root factor they correspond to subsets of the relevant tree, which is common to the class and has at most \(|g|-1\) triad vertices. The markings may differ. Choose a representative realizing each subset that occurs.
4. Proposition 10 (16.2). At scale \(k\), at most \(C^{L_k}\) classes meet any given site, including classes with crowded center.

These are results on the exact same trees, without a change in scales, mark rules, effective orders or labels. To verify the use of the pruning estimate with profiles, divide each diagram and each triad coefficient norm by its own \(B_{\rm r}\). For a concatenation the normalized norm is bounded by the product of the children's normalized norms by (I7), since the \(n!\) divides out. Carry and re-expression cost at most one. At an expanded triad the central order was not reduced. Thus (I15) charges just \(R\) times the product of children's normalized norms. The stopping costs are at most one for initial and crowded leaves and \(\varepsilon^{-|z|}\) for the charged leaves by (I19). All the stopped tests are on earlier scales and contained domains. This proves a bound of \(\varepsilon^{-F(g)}\) times the product of the interior \(R\)'s for the normalized center. At the top triad bound its two gap diagrams by (I19), and return to the weight \(B(t)\). This proves the counterpart of DHH Proposition 8,
\[
  \frac{\|a(t)\|_\infty}{B(t)}
    \le\varepsilon^{|g|-F(g)}\widehat Y(t)
    \le\varepsilon^{|g|/2}\widehat Y(t),\qquad
  \widehat Y(t)=\prod_{s\text{ in the six groups}}R(s).            \tag{I26}
\]
It holds on \(N(t)\) whenever the top inverses exist, in particular when testing type II. Possible infinite inverse factors can be included with value \(+\infty\) in the probability estimates. No uniformity of the bare order or the factorial over the class was used.

For type I, failure implies that one of at most six chords is below \(\varepsilon^{|g|/3}\). Use (I25), \(\ell_B\le L_k\le|g|\) and \(|B|\le K L_k\) to get
\[
        \Pr\{N(t),\ \text{type I fails}\}
                   \le C K L_k\,\varepsilon^{(1/3-6a)|g|}.         \tag{I27}
\]
For type II put \(p=1/19\), \(Z(s)=\mathbf1_{N(s)}R(s)\), setting the function to zero outside the event. If a nonnegative variable \(d\le1\) satisfies \(\Pr(N,d<u)\le\min(1,Du)\), \(D\ge1\), then
\(\mathbb E[\mathbf1_N d^{-r}]\le D^r/(1-r)\) for \(0<r<1\), by integrating the tail bound split at \(D^r\). Apply (I25) conditionally with \(r=18p\) and use Hölder on each product of three factors in (I14). Subadditivity of the power \(6p\) yields
\[
     \mathbb E_{h_B} Z(s)^{6p}
               \le C |B|\, \varepsilon^{-18p\cdot6a\ell_B}.       \tag{I28}
\]
All constants are uniform in the variables held fixed. Every earlier \(N(s)\) in (I26) is implied by \(N(t)\) because of the nested domains and scales. The product also includes \(t\) itself, so
\(\mathbf1_{N(t)}\widehat Y(t)^p=\prod_s Z(s)^p\), with zero off the event. Each local factor including its own indicator depends only on the disorder in its own domain. Apply Hölder to the six groups. Within one group integrate the fields in the boxes in reverse order. All earlier factors are constant in the variables being integrated by item 2 above. Each integration therefore costs at most (I28), without conditioning on any remote good event.

In each group, \(\sum |B_i|\le2K|g|\) by disjointness, and \(|B_i|\ge3\ell_{B_i}\) by the three full layers on at least one side. The product of the \(C|B_i|\)'s is at most \(C_K^{|g|}\). The six powers \(1/6\) thus give
\[
      \mathbb E[\mathbf1_{N(t)}\widehat Y(t)^p]
                   \le C_K^{|g|}\varepsilon^{-72p aK |g|}.        \tag{I29}
\]
By (I26), Markov's inequality and the representative count, the probability on \(N(t)\) of type II failure after type I passes, for **some** triad of the class, is bounded by
\[
               4^p(2 C_K)^{|g|}
                  \varepsilon^{p(1/2-72aK)|g|}.                    \tag{I30}
\]
The exponent is positive. Compare DHH (11.9)–(11.10) and Proposition 9 (15.2). Their radial slope estimate has been replaced throughout by (I25). Since \(|t|\le3|g|\) and \(|t|\ge\beta L_k\), (I27) and (I30) bound failure on the preceding event by \(\varepsilon^{b_0 L_k}\) per class for some \(b_0>0\). Using item 4 and reducing \(b_0\) yields the same form of bound for all classes meeting one site.

## 7. Spatial probability and the actual history — **proved using DHH's landscape lemmas**

For each interval \(Q\) take the union of the preceding-event failures just estimated, over triads with \(I(t)=Q\) in **all admissible histories**, not only the actual history. Call it \(\mathcal B_k(Q)\), as in DHH (17.2). These are failures of the current tests on \(N(t)\). The data counted by DHH Lemma 31 are the old metaspins meeting \(Q\), including their scales and all five intervals, and the intersections of active spots with \(Q\) at each preceding step through \(k+1/2\) with boundary indications. There are at most \(\exp(C(|Q|+L_k))\) such data. They determine the diagrams and tests within \(Q\). Indeed elimination only needs the intersection and containment information. An extension outside \(Q\) cannot return, since domains never shrink. A contributing partition energy or a previous treatment needed by a retained term is local by §4.1. The deterministic lift convention and (I17) add nothing to the spatial record. This verifies the required locality for the argument of DHH Proposition 11. Since \(|Q|\le8K L_k\), the number of interval choices containing a site is polynomial in \(L_k\) and the record count is exponential at worst. Thus, decreasing \(\varepsilon\) if necessary,
\[
  \mathcal B_k(Q)\text{ uses only disorder in }Q,\qquad
     \sum_{Q\ni x}\Pr(\mathcal B_k(Q))\le\varepsilon^{b_1 L_k}      \tag{I31}
\]
for some \(b_1>0\). Disjoint intervals have independent such events.

Now choose the history. At step \(k\) use all candidate triads before half-step activations. Record all domains \(Q\) of failed tests, complete each by adjoining all metaspins meeting it, and take connected components of the intersection graph of these completed intervals. Activate the union \(C\) of each component, of order \(\max(\lceil L_k\rceil,|C|)\). Follow DHH §3 including the stopping rule and use (I17) for treatment success. This is DHH (19.2)–(19.4) with that single replacement of the treatment test. All choices are measurable. At fixed scale there are countably many diagrams and histories, the sums converge absolutely where used, the ordered lifts and projections are Borel functions of finite data, and the profile norm tests can be made using essential suprema. For the continuous triad profiles one can take suprema at rational times.

Inductively all used tests hold. A failed candidate has its whole center in a half-step spot and is removed. For all other centers still selected the triads and tests are unchanged. The earlier conditions then imply (I19) and (I22), so every success is legitimate. To see that each actual failed test gives \(\mathcal B_k(Q)\), one can use the history with the same past and no new half-step activation at that step. This makes every candidate a triad under consideration and has the same preceding events. Activation is compatible with non-bisection since completing an interval covers all metaspins it meets by nesting. No new activation is contained in an old spot because it contains a center disjoint from all old spots. Each completed domain has length at most \(10K L_k\), since at most two maximal intervals extend beyond the endpoints. A maximal disjoint subfamily of \(r\) such completions in a component covers the component after enlarging each selected interval by \(10K L_k\) on each side. Therefore \(\max(\lceil L_k\rceil,|C|)\le32K L_k r\), and the original \(r\) domains are disjoint witnesses in \(C\).

We specify the last spatial result invoked. Under these conditions DHH §§18–19 give a random union \(\mathcal R\) of intervals with the following properties,
\[
 \begin{gathered}
  \mathcal R=\bigcup_{I:\,\mathsf B_I\text{ occurs}} I,\qquad
  \mathsf B_I\text{ depends only on disorder in }I,\qquad
                \Pr(\mathsf B_I)\le\gamma^{c_0 |I|^\zeta},          \tag{I32}\\
  0<\zeta<1,\quad c_0>0,\qquad
  m\subseteq\mathcal R\text{ for every created metaspin},\quad
  \mathcal R=\Lambda\text{ on termination}.
 \end{gathered}
\]
Here is precisely the use of the DHH proof of this assertion.
* DHH Lemma 32 and Proposition 12, (18.1)–(18.6), take the activation witnesses of size at most \(8K L_k\) with (I31), \(A=32K\) in their (18.1), and a necessary event for failure of each prescribed treatment that depends only on that metaspin, with probability bounded by a positive exponential power of \(\varepsilon^{L_i}\). The latter is (I18). The abstract argument of their §18 uses only these probabilities, measurability in the specified intervals and independence on disjoint intervals. In particular, a failed treatment creates its witness on the enlarged interval, not on its former core. No distribution of the eigenvalues enters their fusion, bad-collar and coverage estimates. Thus their local witness bounds apply, with \(\zeta\) their exponent \(\alpha\). For a prescribed created metaspin the witness depends only on its core and has probability at most \(\varepsilon^{(c_*/4)L_i^\zeta}\) for a fixed \(c_*>0\).
* For a proper interval \(I\) union these witnesses over \(m=J_4(m)=I\), as in DHH (19.10). There are at most polynomially many choices in \(|I|\), since \(L_i\le |I|\le K L_i\) and only the internal endpoints remain. For the whole chain use the termination event. DHH (19.9) follows from the same witnesses. Indeed a terminating core at \(L_k\le |\Lambda|/(100K)\) has order at least \(|\Lambda|/2\) by the collar bound of §18, and the fused-core estimate of Proposition 12 applies before treatment. For higher scales there must be an active half-step spot of order at least \(L_k/2\), by DHH Lemma 1 (4.6). Sum the stretched exponents of (18.2) over orders, the polynomially many intervals and the scales as in (19.8)–(19.9). This gives \(\varepsilon^{b_2|\Lambda|^\zeta}\) for some \(b_2>0\). Using \(\varepsilon=\gamma^{s_*}\) proves (I32), the counterpart of DHH (19.11).

## 8. Finite-volume diagonalizers and the infinite line — **proved**

Let \(\kappa=1/(8K)\), \(\lambda=\kappa\log(1/\gamma)\), \(q=\gamma/(\delta\varepsilon)\le\gamma^{3/4}\). The integrated strength relevant to locality here is bounded by
\[
 a_k=\sup_x\sum_{t:\ x\in I(t)}e^{\lambda|I(t)|}\|a(t)\|_\infty
         \le C(1+k)^2 L_k^3\gamma^{\beta L_k/2},\qquad
                      \sum_k a_k\le C'\gamma^{\beta/2}.             \tag{I33}
\]
Indeed (I11) gives \(e^{\lambda|I(t)|} q^{|t|}\le\gamma^{|t|/2}\). For the three remaining weights in (I19), each constituent has left endpoint within \(8K L_k\) of \(x\). Sum over these endpoints and use (I12) and the summability of extracted weights. This is the argument of DHH Proposition 14 (20.3)–(20.5). If no active spot remains at an integer step, \(\|V^{(k)}\|_\infty\le C|\Lambda|q^{L_k}\) by the order lower bound and (I12).

Multiply the inverse of each frame change at time zero on the right of the partial basis matrix \(W\), starting at the identity, so \(W^* U_\Lambda W\) is the current period matrix. For a step the factors are \(e^{-A(0)}\) and the product of the \(Q_m(0)\)'s. If the construction terminates, finish by any measurable exact diagonalization of the remaining finite unitary. Otherwise at fixed volume there are no further spots for \(L_{k+1}>|\Lambda|\), since a spot would trigger termination. Thereafter (I33) implies operator-norm convergence of \(W\) by summing the bounds \(|\Lambda| a_k\). The period is within \(\|V^{(k)}\|_\infty\) of a diagonal unitary by the propagator equation, so in the limit \(W^* U_\Lambda W\) is diagonal. This gives an exact diagonalizer in both cases.

At any \(x\notin\mathcal R\) all the treatment changes commute with \(Z_x\), and there is no final global rotation. For each exponential rotation its commutator with \(Z_x\) is bounded by the commutator of its generator, by differentiation along the exponential. Therefore
\[
         \|W Z_x W^*-Z_x\|\le 2\sum_k a_k\le C\gamma^{\beta/2}.      \tag{I34}
\]
The first operator \(W Z_x W^*\) is an exact integral. This proves the desired correlation estimate at all times by NOTES (1). By (I32), \(\Pr(x\in\mathcal R)\le\sum_{r\ge1}r\gamma^{c_0 r^\zeta}\le C\gamma^{c_0/2}\). For a finite list of times the infinite-line correlations stabilize on large boxes. Pass the finite probability estimate for their maximum to the line, then increase the list to all integer times. This proves (I3) in the required order of limits, with no comparison of many-body eigenbases as volumes grow.

### 8.1. Spatial tails of both conjugations

Here we prove the norm estimate used to extract simultaneous conserved operators. As in DHH (20.6)–(20.9), fix an initial interval \(I\). For \(J\supseteq I\) adjoin the entire connected components of \(\mathcal R\) it meets. Use intervals closed under this enlargement and weight them by
\[
                   w(J)=e^{\lambda |J\setminus(I\cup\mathcal R)|}.
\]
Use the infimum of \(\sum_J w(J)\|O_J\|\) over decompositions into terms on such \(J\) as a norm. It dominates operator norm, equals operator norm on \(I\), and treatment conjugations in either direction are isometries since each treatment is contained in one component. For \(A=\pm A^{(k+1/2)}(0)\), split each summand into its anti-Hermitian part (the sum is unchanged). Write \(A_J\) for the terms with domain contained in \(J\). On a term supported on \(J\), the conjugation by \(e^{u A_J}\) preserves support and operator norm. Differentiate the conjugation obtained by first using \(e^{v A_J}\) and then \(e^{(u-v)A}\), and integrate from 0 to \(u\). Only commutators with generator terms crossing an endpoint of \(J\) enter the difference. Each gives a weight increase of at most \(e^{\lambda |I(t)|}\), since closing the enlarged interval adds only sites of \(\mathcal R\). The sum of these weighted generator norms is at most \(2a_k\). Taking the infimum in the initial decomposition, the induced map norm \(F(u)\) of conjugation by \(e^{uA}\) thus satisfies
\[
              F(u)\le 1+4a_k\int_0^u F(v)\,dv\le e^{4a_k u}.
\]
The second inequality follows by differentiating the first right side. Hence for either order of conjugation by \(W\), an observable on \(I\) admits an interval decomposition of weighted cost at most \(C\|O\|\) by (I33), uniformly in volume and interval. The result persists under the finite-volume norm limit. On termination the weight for the whole chain is one.

### 8.2. Extracting an automorphism

We give the probability argument to obtain uniform tails along a subsequence for a fixed realization. Put \(\sigma=\gamma^{c_0/8}\). For an interval \(D\) of length \(N\) in the volume, (I32) implies
\[
    \Pr\{|D\cap\mathcal R|\ge \sigma N\}
                  \le \gamma^{c_0\sigma N^\zeta/8}.                \tag{I35}
\]
In fact let \(V\) be the largest covered length in \(D\) by disjoint occurring intervals. Then \(|D\cap\mathcal R|\le2V\) by taking an inclusion-minimal covering family, sorting by left endpoint and separating odd and even members. Two nonconsecutive members cannot intersect because an intervening member would be redundant. Put \(t=(c_0/2)\log(1/\gamma)N^{\zeta-1}\). Expand \(e^{tV}\) over subsets of a maximizing family using factors \(e^{t|I\cap D|}-1\). Bound by the sum over all disjoint families, use independence on disjoint intervals and then drop disjointness in the deterministic sum. There are at most \(Nr\) intervals of length \(r\) meeting \(D\), whence
\[
 \mathbb E e^{tV}\le
  \exp\!\left(N\sum_{r\ge1}r(e^{t\min(r,N)}-1)\gamma^{c_0 r^\zeta}\right)
  \le e^{Nt\sigma/4}.
\]
Indeed \(t\min(r,N)\le (c_0/2)r^\zeta\log(1/\gamma)\), and
\(\sum r^2\gamma^{c_0 r^\zeta/2}\le \sigma/4\) for sufficiently small \(\gamma\). Markov on \(V\ge\sigma N/2\) gives (I35). This adapts the proof of DHH Corollary 1 to a vanishing density threshold.

Couple the boxes \([-L,L]\) by restriction of the infinite sample. For an integer \(R>0\), require (in a given box) \(|D\cap\mathcal R|<\sigma|D|\) for all subintervals of lengths \(N\ge R+|x|\) with either endpoint \(x\). The failure probability is at most
\[
           2\sum_{x\in\mathbb Z}\sum_{N\ge R+|x|}
                         \gamma^{c_0\sigma N^\zeta/8},
\]
tending to zero as \(R\to\infty\) at fixed small \(\gamma\), uniformly in the box. Thus almost surely for some finite \(R\) the requirement holds in infinitely many increasing boxes. Indeed the probability of its holding infinitely often is at least the limsup of the individual probabilities, and these events increase with \(R\).

Take such boxes. For fixed \(I\), both conjugations of any \(O\) supported on \(I\) are within \(C\|O\|e^{-\lambda(1-\sigma)r}\) of operators within distance \(r\) of \(I\) once \(r\) is large enough depending on \(I,R\). In §8.1 simply discard terms reaching farther. Each discarded term spans \(r\) consecutive sites just outside one end of \(I\) and thus pays that weight. If that segment is truncated by the boundary there is no term reaching farther on that side. The retained operators have bounded norm in a fixed finite-dimensional space. The images are consequently precompact in norm. Diagonalize the subsequence over both conjugations of the countable local Pauli basis and the site indicators of \(\mathcal R\). Extend each finite-box conjugation by the identity outside its box. The pointwise limits on local operators extend isometrically to the norm closure, and the two maps are inverse since they are limits of mutually inverse isometries on every fixed observable. Products, adjoints, identity and trace pass to the limit. Take \(\mathcal W\) to be the limit of \(O\mapsto W O W^*\). This proves the claimed tail property in both directions.

The \(Q_x\)'s have the stated algebraic properties by the automorphism. They are exactly conserved by norm convergence, since the finite-box dynamics converges on each fixed observable by locality and isometry. Explicitly, with \(Q_{x,L}\to Q_x\), the error in applying the infinite step is bounded by \(2\|Q_x-Q_{x,L}\|+\|(\alpha-\alpha_L)(Q_x)\|\). Finally, (I34) passes to every site whose limiting indicator is zero. The limiting exceptional set has upper density at most \(\sigma\) by applying the requirement to each fixed sufficiently large centered interval and taking the subsequence limit. This proves the theorem.

## 9. Scope and checks

**Proved.** The dependence on DHH is through the specific geometric lemmas, counting, pruning, and probability bounds for interval histories detailed in §§3, 6 and 7. The new input on the analytic side includes (I13), the lifted periodic frames, the direct two-sample comparisons and (I23)–(I25). In particular no level-attraction assumption on an already diagonalized or recursively modified unitary was used.

**Unresolved.** (I2) remains a thermodynamic family of finite-interval tests. The one-site derivative formula and the product-limit check do not control its probability for nonzero interactions on arbitrarily long intervals. The DHH static dilation proof would require homogeneity of the full effective energy gap. Even the one-spin angle \(\arccos(\cos g\cos h)\) does not have this homogeneity. Ordinary minimal spacing alone is not used as a substitute for a slope. Establishing the implication using only a spacing bound, or proving the needed statistics in the interacting model, would improve this result.

**Numerical.** The scripts verify_periodic.py, verify_padding.py and verify_sensitivity.py, with the matching .out files, test (I4)–(I10), the ordered inverse expansion for profiles on a grid of constant pieces using exact finite matrix exponentials up to floating-point errors, the exponent budgets, physical velocities, (I23) in moving frames, the finite-difference and small-ball bounds, and fractional moment inequalities. They neither certify the DHH combinatorial lemmas nor estimate the many-interval exceptional probabilities at asymptotic scales.

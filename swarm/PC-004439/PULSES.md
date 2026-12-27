# Small noncommuting pulses of finite range and an extension of the tail conditions

**Proved.** This appendix allows a general time-dependent interaction during the kick part of the drive. It proves a weak-pulse result for ordinary bounded bonds and, with a lower tail assumption, infinite-time results. Different added interactions can have **independent** disorder marks. In particular an added gate need not weaken in proportion to the bond it crosses. The proof uses the local triangular factorization below to keep the coefficient bounds of WEAK_LINKS without extra randomness in the pulse axes or angles. At the end I also give a near-borderline logarithmic tail sufficient for the infinite-time argument.

## 1. Model and statements — **proved**

Use finite open intervals and then the line, with the longitudinal field ensemble in NOTES §1. Fix \(r\ge1\) and use interactions on nonempty intervals \(I\) of length at most \(r\). More than one term on an interval is allowed, with sums over terms understood. Put
\[
 U_\Lambda=P_\Lambda(1)\left(\bigotimes_{x\in\Lambda}K_x\right)
              \exp\!\left[-i\!\left(\sum_{x\in\Lambda}h_x Z_x+
                                          \sum_{I\subseteq\Lambda}D_I\right)\right],
 \quad
 i\partial_s P_\Lambda(s)=\left(\sum_{I\subseteq\Lambda} H_I(s)\right)P_\Lambda(s),
 \quad P_\Lambda(0)=1.                                             \tag{U1}
\]
Here \(D_I\) is bounded and diagonal with uniformly bounded per-site sum of norms, \(K_x\) is an on-site unitary, and \(H_I(s)\) is a bounded piecewise continuous Hermitian matrix. The field variables are independent of **all** this other data, which can be fixed before sampling the fields. The inputs are the same for all volumes, retaining the indicated terms. The periods can be realized in unit time by rescaling the three stages. Any one-site unitary is generated in finite time by a Hermitian logarithm of norm at most \(\pi\), by its spectral representation.

Write
\[
 v=\sup_{s,x}\sum_{I\ni x}\|H_I(s)\|,\qquad
 g=\max\big(v,\sup_x |(K_x)_{+-}|\big)
\]
or use deterministic upper bounds. For some fixed \(0<c_0\le1\) assume
\[
 |(K_x)_{++}|\ge c_0,\qquad
      h_*:= 2^{r/2}(1+c_0^{-1})^{2r}v\le 1/(32r).                 \tag{U2}
\]
Only one diagonal entry need be tested since the two have the same modulus. The kick \(e^{-ig_x X_x}\) of the question satisfies the first bound for \(|g_x|\le g_{\max}<\pi/2\). The time-dependent layer can include, for instance, arbitrary two-spin generators at all bonds, including overlapping ones. The dependence on \(h_x\) is still confined to the phase layer.

**Ordinary bonds.** No weak links are needed for this part. Set
\[
   a=\frac{1}{128(3r-2)},\qquad t=\log(1/g).
\]
At small \(g>0\) one has, uniformly in the finite or infinite chain,
\[
  \Pr\!\left\{\sup_{|n|\le\exp(g^{-a})}(1-C_j(n))>C g^{5/4}\right\}
                               \le C(1+t)g^{1/4-a}.                \tag{U3}
\]
The proof gives an exact, near-identity diagonalization of boxes of length at most \(\lfloor g^{-a}\rfloor\) on a good event, and approximately conserved spins in larger volumes. The fixed-model estimate in NOTES is stronger in its time exponent. If \(g=0\) the dynamics is diagonal.

**Infinite time.** For a bond \(e\) between \(x,x+1\) say \(I\) crosses \(e\) when it contains both sites. Suppose marks \(0<A_e\le1\), independent of the fields, satisfy
\[
  \sum_{I\text{ crossing }e}
      \left(\|D_I\|+\int_0^1\|H_I(s)\|\,ds\right)\le C_J A_e.      \tag{U4}
\]
Assume finite dependence range \(d\ge1\) for the marks, meaning that collections at mutual distance at least \(d\) are independent. They need not have identical laws. Require (P1) of CURVATURE uniformly at each \(e\). Then under (U2), with probability one,
* the norm limits and strictly positive memory (P2) hold at **every** site, including all the commutation, invariance and spatial tail conclusions there,
* for small \(g>0\), (U3) holds simultaneously over **all** times in place of its finite window, and (P3)–(P4) hold with \(g^{1/8}\) replaced by \(g^{1/4-a}\) and the initial tail radius \(C g^{-1/8}\) by \(C g^{-a}\),
* if (W1) holds instead of (P1), there is the complete family and norm projection (W3)–(W5) of WEAK_LINKS.

The assumptions on the tails in these statements are on the original input variables. Section 6 below gives weaker sufficient tails for exponential spatial localization. I reserve the sharp loss formula (W7) for the original two-layer model.

**Example of independent perturbations.** For each of a fixed finite number of types of term and each interval of its type take an independent mark \(A_{I,l}=\exp(1-Y_{I,l})\), with Pareto variables \(\Pr(Y_{I,l}>y)=y^{-\alpha_l}\) for \(y\ge1\). One can mix each law at any positive fixed fraction with another law on \((0,1]\). Use these to multiply the corresponding diagonal couplings and pulse profiles on intervals of length at least two. Take \(A_e\) to be the maximum of the marks on the terms crossing \(e\), using a separate mark if needed on an empty edge. The probability of \(A_e\le e^{-y}\) is bounded below by a constant times \(y^{-\sum\alpha_l}\), summing with multiplicity over the terms crossing that edge. For the empty case use a mark with a similar bound. The finite sets of marks for edges at distance at least \(r\) are disjoint. Thus a uniform strict bound \(\sum\alpha_l<1\) suffices, including at nonzero amplitudes for all the added interactions. The analogous example with \(\exp(e-\exp Y)\) gives (W1). One-site kicks need no such marks. Conditions (U2) with strict slack and (U4) cover open ranges of amplitudes and of the bounded profiles **before** multiplication by the indicated marks. This scope still excludes a fixed nonzero additive interaction lifting the weak links at all distances.

## 2. A local triangular factorization — **proved**

In a finite interval of \(n\) sites use lexicographic order on the signs as in WEAK_LINKS and abbreviate
\[
                K(s)=P_\Lambda(s)\bigotimes K_x .
\]
We prove that without pivoting,
\[
 K(s)=L(s)D(s)R(s),\qquad
  |\det K(s)_{[1,m],[1,m]}|\ \ge (c_0 e^{-2h_*})^{nm}
                  \quad (1\le m\le2^n,\quad 0\le s\le1),           \tag{U5}
\]
where \(L,R\) are unit lower and upper triangular and \(D\) is diagonal. This use of \(D\) is local to the proof. No smallness in the *total* size of the pulse is imposed.

At zero time factor each \(K_x=L_x D_x R_x\) by elimination and tensor the factors. The first pivot is \((K_x)_{++}\), the second \(\det K_x/(K_x)_{++}\), and the strictly lower entry of \(L_x\) has modulus at most \(c_0^{-1}\). Tensor products preserve triangularity in this order. Write \(L_0=\bigotimes L_x\), \(D(0)=\bigotimes D_x\), \(R(0)=\bigotimes R_x\).

Let \(p_-,p_0,p_+\) denote strict lower, diagonal and strict upper projection of matrix entries. On a term supported on \(I\) these are exactly the local projections on \(I\), extended by identities. Indeed a nonzero entry requires agreement off \(I\), so a first difference is inside \(I\). Use the maximum of the largest absolute row sum and largest absolute column sum as matrix norm \(\|\cdot\|_\#\). It is submultiplicative, invariant under tensoring with identities, dominates operator norm, and makes each of these projections contractive. The domination follows by applying Cauchy–Schwarz with weights \(|M_{ij}|\) to each row of \(M\psi\) and summing over rows. On \(r\) or fewer sites \(\|M\|_\#\le2^{r/2}\|M\|\). Write
\[
 B(s)=-i\sum H_I(s),\qquad F_1(s,u)=L_0^{-1}B(s)L_0 .
\]
At each \(s\) the per-site sum of \(\#\)-norms in \(F_1\) is at most \(h_*\), since the conjugation involves only matrices \(L_x,L_x^{-1}\) on the indicated support and both norms are at most \(1+c_0^{-1}\).

Construct the following series on the square \(0\le s,u\le1\),
\[
 F=\sum_{m\ge1}F_m,\qquad
 F_m(s,u)=\int_0^u\sum_{p+q=m,\ p,q\ge1}
                       [F_p(s,y),p_-F_q(y,y)]\,dy,\quad m\ge2 .   \tag{U6}
\]
Each \(F_m\) is an interaction of range at most \(mr\), using interval union for nonzero commutators. Its per-site norm, with supremum over \(s\), is bounded by \(c_m h_*^m u^{m-1}\) with \(c_1=1\) and
\[
 c_m=\frac{2mr}{m-1}\sum_{p+q=m,\ p,q\ge1}c_p c_q
                                               \le (16r)^{m-1}.
\]
Indeed to count a pair whose union contains \(x\), one interval contains \(x\), and the second must meet that interval. Sum the second by its per-site bound times the length of the first. The two choices of first give \(pr+qr=mr\). The commutator costs a factor 2. Integration yields the recurrence. Bounding \(2mr/(m-1)\le4r\) leaves the number of ordered full binary trees with \(m\) leaves, at most \(4^{m-1}\) by recording internal nodes and leaves in preorder omitting the last leaf.

Thus the series converges absolutely and uniformly in each finite volume and the per-site bound on \(F\) is \(2h_*\). Put \(A(u)=F(u,u)\) and solve \(W'=W p_- A,\ W(0)=1\). This gives a unit lower triangular \(W\) by triangularity of its iterated integrals. Summing (U6) shows for fixed \(s\) that \(F(s,u)\) obeys the linear equation \(\partial_u F=[F,p_- A]\) with initial value \(F_1(s,0)\). Its solution is \(W(u)^{-1}F_1(s,0)W(u)\). These finite linear equations have unique solutions, by the convergent iterated integrals whose order-\(k\) norm is bounded by \(C_\Lambda^k/k!\). Consequently, with \(L=L_0 W\),
\[
         A=L^{-1}BL,\qquad
     L'=L p_- A,\quad D'=(p_0 A)D,\quad
                     R'=D^{-1}(p_+ A)D R,                        \tag{U7}
\]
where the last two equations define \(D,R\). Each pivot of \(D(0)\) has modulus at least \(c_0^n\), and \(\|A\|_\#\le2n h_*\), so every pivot at every later \(s\) has modulus at least \(c_0^n e^{-2nh_*}\). In particular the last equation is well-defined and preserves unit upper triangularity. Multiplication gives \((LDR)'=B LDR\) with the correct initial condition. The leading minors are products of successive pivots by triangularity. This proves (U5), including the first diagonal entry.

**Spectral consequences.** Put \(\bar c=c_0 e^{-2h_*}\). In WEAK_LINKS §2.1 the only lower bound on the kick needed for the discriminant coefficient is the leading-minor bound. Use (U5) at \(s=1\) with \(\bar c\) in place of \(\cos g_{\max}\). The arbitrary diagonal in (U1) contributes unit-modulus factors \(d_i\). For the inserted trace it suffices to use the all-plus monomial with coefficient at least \((\bar c/2)^n\). The variables are the independent field angles as before. Thus (W9), simplicity almost surely, and (P10) all hold without any sampling of additional pulse angles. In (P10) write \(C_{\rm tr}\ge1\) for a constant with
\[
          \mathbb E_h|\tau_\Lambda(U_\Lambda Z_j)|^{-1/4}
                                      \le C_{\rm tr}^n .           \tag{U8}
\]

## 3. Dynamics and cuts — **proved**

The free periods in (U1) give norm limits on local observables as the volume grows, in both directions of time. For the pulse this follows directly by expanding conjugation of an operator on a fixed interval of length \(l\) in ordered nested commutators, from either end of the time interval. At degree \(m\) only terms meeting the support already reached enter. The sum of norms is bounded by the initial operator norm times
\[
           \frac{(2v)^m}{m!}\prod_{j=0}^{m-1}(l+jr).
                                                                    \tag{U9}
\]
Indeed after \(j\) factors the support interval has length at most \(l+jr\), the per-site bound applies at each time and the ordered simplex has volume at most \(1/m!\). The expansion follows by iterating the integral equation in a finite volume, where it converges by the ordinary exponential bound. Formula (U9) is summable since its consecutive ratios tend to \(2vr<1\), and each fixed degree stabilizes with volume. On-site conjugations do not spread support. The whole diagonal layer enlarges it by at most \(r-1\) on either side since the terms commute. Extension to the norm closure, taking compositions and inverses, follows by isometry as in WEAK_LINKS §3.2.

At a cut delete all crossing terms at every time. The period then factors over the components, with each period the free one. Upon restoring a collection of cuts inside a component, the norm difference is at most \(C_J\sum_e A_e\) over the restored cuts. Indeed integrate the difference of the propagators with the two evolutions on opposite sides of the difference of their generators. This costs the time integral of its norm. Use the same identity for the diagonal layer and telescope. This bound holds on the whole path of linear restoration. The physical step with cuts on ever smaller marks converges on local observables since every fixed set of cuts eventually disappears and (U9) is uniform under deletion.

The proof of CURVATURE §4 now applies word for word at the level of its estimates. The component length bound uses independent marks at every \(d\)-th edge, costing a fixed constant in the exponent. At most \(R\) cuts are restored in a component of length at most \(R\), so the cost is at most \(C_J R e^{-R^b}\) for the cutoffs of that proof. Both physical periods have the form required by (P9), including on fields where the estimates of other steps fail. Use (U8) for strict positivity. This proves (P2) and its locality and commutation assertions. For (W1), (W9) and the same reasoning for the cutoffs (W8) verify (W12)–(W13). All the joining, inverse convergence, finite flip and trace arguments of WEAK_LINKS §§3–5 use only these bounds and convergence of the physical steps. They give (W3)–(W5).

## 4. Local diagonalization in a box — **proved**

Here we verify (U3). Set \(m_0=3r-2\), \(c=1/(8m_0)\), \(\rho=g^{1/4}\), \(b=8\), \(\lambda=\log b\), \(R=\lfloor g^{-a}\rfloor\), \(K=\lceil\log_2 R\rceil\), \(\kappa_k=ct-3k\lambda\). Take \(B=\Lambda\cap[j-R,j+R]\). In the notation of NOTES §2 make the following changes to (6).
* The core \(I\) is now the entire displayed interval of dependence on spin signs, with no extra halo. It contains every site of \(B\) within distance \(r-1\) of any flip site of that term. The cost index is \(m(I,F)=|I|\).
* Use the same weights and (8) with this \(m\). The difference of the initial diagonal \(D_0\) for \(F\) uses only \(I\) by the padding. Products with intersecting cores have interval union, preserve the padding since a new flip must be an old flip, and have at most the sum of the cost indices. Disjoint cores commute. For disconnected products in the majorants use set union and its cardinality.
* The initial diagonal \(D_0\) also includes diagonal on-site phases split off from \(K_x\). Namely divide \(K_x\) on the right by the unitary phases of its diagonal entries. The result differs from 1 by at most \(2g\) in norm by the row and column sums. It has a Hermitian generator of norm at most \(\pi g\), by the chord bound for angles in \([-\pi,\pi]\).

After this split the perturbation layer is a time-ordered pulse made of the small on-site generators followed by \(H_I\). Let \(V_0\) be \(i\) times its logarithm near 1. Then
\[
                 |V_0|_{\kappa_0}\le C_r g^{1-a-m_0 c}.            \tag{U10}
\]
To see this, label each input generator on \(I\) by the interval padded by \(r-1\) sites on both sides inside \(B\), of length at most \(m_0\). Its expansion into functions times flips has total coefficient supremum at most \(2^r\) times its norm, by taking the entries for each possible flip set before padding. The integrated sum of weighted input costs is therefore \(w\le C_r |B|g e^{m_0 ct}\). There are no field derivatives at this stage. The series of absolute product costs for the time-ordered pulse is bounded by \(e^w\), using the ordered simplices with the scalar costs. For the logarithm the majorant is \(\sum_{l\ge1}(e^w-1)^l/l=O(w)\), since \(w\to0\). As in NOTES §2.3, mark each input term before expanding. Disconnected monomials cancel since even at different times generators on disjoint components commute. In fact the two-component propagator is the product of the two propagators by direct differentiation. The logarithm is Hermitian after multiplying by \(i\), and these connected expansions give (U10). This works for arbitrary time dependence satisfying the input bounds.

We detail the remaining changes to the estimates of NOTES.
1. In (11) and its proof, replace \(2(\kappa'-i\lambda)\) by \(\kappa'-i\lambda\) in the exponents of the extension weights for \(i=0,1\). A contributing \(J\) meets \(I\), so \(u+v\le |J|\) as needed there. The output index is now \(m+p+q\). This proves (7) with the same \(3\lambda\) loss. Equations (12)–(14) apply since the connected-support proof uses only subadditivity, commutation on separated supports and the product rule.
2. Put \(u_0=1-a-1/4-m_0 c=5/8-a\). In (15)–(19) one has \(x_0\le C g^{u_0}\) and \(\kappa_K\ge(c-9a)t-3\lambda\), with \(c-9a>0\). The sums in (17) now give \(\alpha_*\le C g^{u_0}\) and \(\sum_k\|A_k\|\le C g^{u_0+c}\le C g^{5/8}\), since \(c>a\). The diagonal corrections still have norm at most \(\rho/4\) in the specified weighted norm, including the derivative weight.
3. In the probability calculation take \(l=\lfloor |I|/8\rfloor\). The truncated differences change by at most \(2|W_k|_{\kappa_k}e^{-\kappa_k(l+1)}\le \rho b^{-|I|}\) for small \(g\). The derivative bound and one-field argument are unchanged. At each \(I\) there are at most \(2^{|I|+2l}\) spin patterns and \(2^{|I|}\) flip sets. The sum at length \(m\) is bounded by \(C |B|\rho (2^{2+1/4}/8)^m\). This ratio is less than one. Summing lengths and stages gives the failure probability in (U3). At the last check the full gap is at least \(\rho b^{-|B|}\). Thus (19) applies with \(u_0\) in place of \(u\).
4. On success obtain \(Q_j=P_B^\dagger S Z_j S^\dagger P_B\) commuting with \(U_B\), with \(\|Z_j-Q_j\|\le C g^{5/8}\). Moreover \(Q_j\) can be approximated within \(C e^{-c_1 t R}\) in norm by an operator \(Q^0\) supported at distance at most \(R/3\) from \(j\), for fixed \(c_1>0\). Indeed drop \(S\) at cost \(2\|S-1\|\le2e^{-(u_0-o(1))tR}\) and discard the terms reaching farther than \(R/3\) in the rooted expansion (20). Such a word has sum of indices at least \(R/3\), so their norm sum is bounded by \(e^{-\kappa_K R/3}e^{2\alpha_*}\). Here \(P_B\) in the expression for \(Q_j\) denotes the product of rotations of NOTES §2.5, distinct from the input pulse \(P_\Lambda(s)\) in (U1).

For the embedding compare the true step to the step with all terms crossing the ends of \(B\) deleted. For \(Q^0\), first compare the two pulse conjugations. The norm difference is bounded by the integral over \(s\) of
\[
       \sum_{I\ \mathrm{crossing}}
       \|[\,P^0(1,s)H_I(s)P^0(1,s)^*,Q^0\,]\| ,                  \tag{U11}
\]
where \(P^0\) is the decoupled pulse propagator. This follows by differentiating the conjugation with the full pulse to time \(s\) followed by the decoupled pulse to time 1. By (U9) starting at a crossing term, only degrees \(\ge R/(3r)\) can contribute for large \(R\), and at degree \(m\) the cost before the last commutator is at most \((2rv)^m\|H_I(s)\|\) since \(l\le r\). Crossing terms have total norm at most \(2v\), by using the inside endpoint of each cut. Thus (U11) is \(O(e^{-c_2 tR})\). The on-site rotations are identical. For the comparison of the two diagonal layers it suffices to commute the sum of crossing \(D_I\)'s with the result of the decoupled pulse and on-site conjugation, using the integral bound for conjugation by their exponential. Move these conjugations instead to the crossing terms and apply the same (U9) expansion from each rotated crossing term. The sum of their initial norms is bounded by the fixed per-site bounds times two, and their supports are unchanged by the on-site factors. The result is again \(O(e^{-c_2 tR})\). If a physical endpoint was reached by the box, there is no term to compare at that end. Replacing \(Q^0\) by \(Q_j\) costs twice the approximation error. We obtain \(\|\alpha(Q_j)-Q_j\|\le C e^{-c_3 tR}\), also in infinite volume by §3. Telescoping for positive and negative times and using NOTES (1) proves (U3).

## 5. Small-pulse all-time estimates — **proved**

Under (P1) take the largest dyadic \(R_0\le \lfloor g^{-a}\rfloor\). On the length test the whole component about \(j\) fits in the radius used by §4, so exact conservation in that component gives (P13) except with conditional probability \(C(1+t)g^{1/4-a}\). The remaining failures are bounded by the summable comparison and length tails of CURVATURE. On success \(\|T_j-Z_j\|\le C g^{5/8}\), hence the pointwise-in-time estimate of (U3) at all times by NOTES (1). The count of bad sites works as in CURVATURE §5. For the length tests the independence distance is now \(2R+O(d)\), and for the comparison tests condition on all nonfield data as before. The alignment in CURVATURE §6 requires \(R_0 g^{5/8}=o(1)\), which holds. This proves the assertions on the commuting signs and their simultaneous change of basis.

## 6. A sufficient tail closer to the borderline — **proved**

In (U4) one can instead assume for all large \(y\) that
\[
                  \Pr\{A_e\le e^{-y}\}
                       \ \ge\ 100 A d\,\frac{\log\log y}{y},       \tag{U12}
\]
where \(A>\max(100,80\log C_{\rm tr})\) is fixed. Take dyadic cutoffs \(e^{-2AR}\). This gives (P2) including strict positivity and commuting norm limits with **exponentially** decreasing spatial tails after a random onset. The probability of a tail failure at distance \(r'\) is now at most \(C(1+\log(1+r'))^{-5}\). A sufficient variant for (W3)–(W5) is the same right side of (U12) with left side \(\Pr\{A_e\le e^{-\exp y}\}\), keeping (W8). The decay in (W3) then remains doubly exponential after the random onset, with the same polylogarithmic failure bound as here. These conditions are possible, since the right side of (U12) eventually decreases to zero.

Here are the details. A component longer than \(R=2^k\) at a site entails a run on one side containing at least \(R/(3d)\) independent candidate edges for large \(k\). At \(y=2AR\) the exponent in the bound for missing all such edges is at least \((100/6)\log\log(2AR)\ge 6\log(1+k)\) for large \(k\). For the variant of (W1) the threshold (W8) uses \(y=\log(4(2R+1)^3 4^{2R})\le2AR\), so the same bound applies. Thus the length failure probabilities are at most \(C(1+k)^{-6}\), summable. In the first version the change upon joining is at most \(C R e^{-AR}\), so (P9) with \(N_0=\lceil e^{AR/2}\rceil\) gives at most \(e^{-AR/5}\) for large \(R\) by \(A>100\). Take \(e_R=e^{-AR/10}\) in (P11)–(P13). In the trace argument \(C_{\rm tr}^R e_R^{1/4}\) is summable by the choice of \(A\). In the second version all spacing and joining calculations of WEAK_LINKS are unchanged. Summing the tails of the failure bounds proves the conclusions.

At small pulse the all-time statement following (U3) and the sign conclusion hold with exceptional probability and upper exceptional density \(O((1+t)^{-5})\) in both versions. The initial sharp box error from §4 is retained, and all comparisons cost less than any power of \(g\). Use (P9) and (U12) also for the stronger tail version to prove this quantitative assertion. For the density proof only, the standard deviation summation over all \(R\) in CURVATURE §5 can be replaced as follows. Count the same indicators on centered intervals of sizes \(N=2^{l+1}+1\). Up to \(R\le\sqrt N\), at each scale the standard deviation is at most \(C\sqrt{N(R+d)}\), conditionally for the field tests. Summing over dyadic \(R\) gives \(O_d(N^{3/4})\). The probability of deviation above any fixed fraction of \(N\) is summable over \(l\) by squaring. For \(R>\sqrt N\) the mean total count divided by \(N\) is \(O((1+l)^{-5})\) for fixed \(g\) and large \(l\). Markov's inequality suffices for this summable tail. Apply the summable event argument with all positive rational fractions and interpolate by monotonicity, losing at most a factor two. This proves the stated upper density.

**Numerical.** verify_pulses.py tests local triangular truncation, the norm bounds, (U5)–(U7), the homogeneous commutator series in the autonomous case, recovery of a discriminant coefficient for a nonproduct pulse, cutting a continuous pulse, propagation and exponent budgets. The one-step probability and localization estimates in §4 also use the checks of verify_kam.py. These are finite-dimensional consistency tests.

**Unresolved.** The constants in (U12) are sufficient. This argument does not settle the law with \(\Pr\{A_e\le e^{-y}\}\) exactly proportional to \(1/y\) for large \(y\), or ordinary bounded-density bonds and kicks at infinite time without a further assumption.

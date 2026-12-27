# Two obstructions to a claimed static stability argument

**Refuted, with exact counterexamples below.** I checked the estimates (C1) ⇒ (L1), (L3) and the clean-region bound (K13) with the normalization stated immediately after (K15) in P. Azodi and H. A. Rabitz, [New J. Phys. 27 (2025) 074506](https://doi.org/10.1088/1367-2630/adedae), [publisher PDF](https://iopscience.iop.org/article/10.1088/1367-2630/adedae/pdf), printed pp. 13–14, 25–29. These estimates fail already for finite open spin chains. This concerns steps used to control perturbative overlaps in (I1) and contributions from rare regions in Appendix K. The counterexamples do not decide the ultimate behavior of a typical static chain, PC-663 or the Floquet chain. They explain why I do not use the paper as an infinite-time input. For an independent comparison with the proposed dynamical diagnostic, see MOTION.

Use their Eq. (1), in units \(\hbar=1\), and let \(J>0\),
\[
 H_0=\sum_{x=1}^n h_x S_x^z,\qquad
 H=H_0+J V,\qquad V=\sum_{x=1}^{n-1}{\bf S}_x\cdot{\bf S}_{x+1},
                 \qquad S^a=\sigma^a/2.
\]
A product configuration is named by its set of up sites. Within one up-count sector its field energy is \(\sum_{x\ {\rm up}} h_x\) up to a constant. A swap across an antiparallel bond has matrix element \(J/2\), as in the paper. This is a static model in the fixed magnetization sector. The symbol \(J\) in this appendix is the exchange strength.

## 1. The alternating-interval condition — **refuted implication, proved examples**

For \(0<\epsilon<1\), (C1) requires
\[
      \left|\sum_{s=i}^{i+k}(-1)^s h_s\right|> k J/(2\epsilon)
\]
on each contiguous interval. Put \(\epsilon=J/2\) so the right side is \(k\). Let \(\delta=1/1000\).

First, on five sites take \(h=(1,4,20,7,10+\delta)\). The minimum margin over all contiguous intervals, including singletons, is 1 by direct summation. In the Néel state swap the first pair, then the pair on sites 4 and 5. These are disjoint exchanges. The two independent field losses are \(a=-3\) and \(b=3+\delta\). The two successive denominators for this ordering are \(a,a+b\). In units \((J/2)^2\) the absolute term is \(1/|a(a+b)|=1000/3\), whereas (L1) requires at most \(1/2\). This failure of a per-order bound alone would leave open the possibility of cancellation. Indeed the sum of both orders has absolute coefficient \(1/|ab|<1/2\).

Here is a **noncancelling** example for (L3). Take
\[
            h=(1,4,10,1+\delta),\qquad A=\{1,3\},\quad B=\{3,4\}.
\]
All margins are again at least 1. The absolute sums on pairs are \(3,6,9-\delta\), on triples \(7,5-\delta\), and on the whole interval \(6-\delta\). All six unperturbed levels in this sector are simple, with minimum spacing \(\delta\). The distance from \(A\) to \(B\) by nearest-neighbor swaps is three. The sum of the occupied positions increases by three, so a shortest path uses only moves to the right. The two paths swap bonds 1 and 3 in either order, then bond 2. Each bond is used exactly once, as in the non-repeated case of (L3). Both paths pass through \(\{2,4\}\) with field energy \(5+\delta\). The other intermediate energy is either \(14\) or \(2+\delta\). The endpoint energies are \(11\) and \(11+\delta\).

Write \(P_A(J)\) and \(P_B(J)\) for the simple spectral projections issuing from those endpoints. The respective coefficients of \((J/2)^3\) in their \(BA\) entries are
\[
 \begin{aligned}
 c_A&=\frac{-1/3+1/(9-\delta)}{(6-\delta)(-\delta)}
                  =\frac1{3(9-\delta)\delta},\\
 c_B&=\frac{1/(-3+\delta)+1/9}{6\delta}
                  =-\frac{6+\delta}{54(3-\delta)\delta}.
 \end{aligned}                                                       \tag{S30}
\]
Both magnitudes exceed 37. To verify, integrate the resolvent expansion on the circle of radius \(\delta/2\) around the selected unperturbed energy. Every term below order three vanishes in this entry by distance. At order three the only terms are the displayed swap paths. The diagonal part cannot occur at this order. Each path has four free-resolvent denominators, one at each vertex, with exactly one enclosed pole. Its residue is the product of the three inverse energy differences in (S30). Since the projections are rank one, their entries give lower bounds on the two normalized opposite-state overlaps. At leading order these magnitudes agree with the overlaps, since the same-state components tend to unit magnitude. The asserted bound \(\epsilon^3=(J/2)^3\) fails in either orientation.

The example also works with two appended fields \(50,90\) and a common up site 5 in both configurations. The initial state is still Néel, the three bonds used are unchanged, and an observed spin can be taken off the exchanged region. To see the margins, the sum of the four initial absolute fields is \(16+\delta\), and either 50 alone or the alternating difference 40 exceeds this by more than 5. The new sectors distinguished by occupancy of the last two sites have unperturbed energies in disjoint bands separated by more than \(\delta\). The three-swap coefficient is unchanged because the required transport across each of bonds \(1,2,3\) already uses all three moves.

For both sizes one may **fix** \(J=10^{-20}\). The triangle bound \(\|V\|\le 3(n-1)/4\) follows from the two-site singlet and triplet eigenvalues \(-3/4,1/4\). The resolvent series on the circle converges with norm ratio bounded by \(q=2J[3(n-1)/4]/\delta\). The remaining integrated tail has norm at most \(q^4/(1-q)< (J/2)^3\), since the contour radius pays for the first resolvent. The projection rank stays one by continuity. This proves the strict contradiction also for the actual overlaps at nonzero exchange. All relevant inequalities are strict, hence persist in a neighborhood of the fields with positive probability under independent uniform draws with sufficiently large support. Equivalently multiply \(J,h\) together by a common factor to set the unit of exchange, retaining the same \(\epsilon\). Allowing \(\delta\downarrow0\) in the leading coefficients shows the absence of even a uniform constant in this consequence of (C1).

## 2. Transitions out of the clean region — **refuted bound, proved examples**

In Appendix K the isolated \(n=n_g\) spin region has open ends and a common field. With \(r=\lfloor n/2\rfloor+1\) define
\[
             D_r=\binom nr^{-1/2}\sum_{|X|=r}|X\rangle .
\]
This normalized vector is an eigenstate and is the unique highest exchange state in its sector. Each bond term equals half the swap minus one quarter the identity. The maximum eigenvalue of each term is \(1/4\), equality forces invariance under that swap, and the adjacent swaps generate all permutations. The constant field is scalar in the sector. In particular there is no choice of basis at that energy within the sector that removes the state, and its overlap with the sector's Néel configuration for odd \(n\) is nonzero.

Couple the boundary to the next down spin as in (K10). The matrix element to \(D_{r-1}\) and an up spin has magnitude
\[
 \frac J2 \langle D_{r-1}|S^-_n|D_r\rangle
    = \frac J2\frac{\binom{n-1}{r-1}}{\sqrt{\binom nr\binom n{r-1}}}
    = \frac J2\frac{\sqrt{r(n-r+1)}}{n}.                            \tag{S31}
\]
It just counts sets containing \(n\). The last bound of (K13) is \(Jr/(2{\cal N}_r)\), with \({\cal N}_r^2=\binom nr\) specified after (K15), top of printed page 28. For \(n=9,r=5\) the two squared quantities in units \((J/2)^2\) are respectively \(25/81\) and \(25/126\). Along odd \(n\) the left amplitude divided by \(J/2\) tends to \(1/2\) while the proposed upper bound tends to zero since the central binomial coefficient is at least \(2^n/(n+1)\). The larger choice of normalization in the text after (K17) only reduces that upper bound. The exterior field can independently be chosen far from the common field. Omitting symmetric multiplet states from a Bethe parametrization would leave the proposed all-mode estimate incomplete.

There is also a direct check on the selection argument around (K11)–(K12). For \(n=3,r=2\) the vector \(S_3^-D_2\) is proportional to \((1,1,0)\) in the one-up basis ordered by position. It overlaps **all three** mutually orthogonal eigenvectors
\[
            (1,1,1),\quad (1,0,-1),\quad (1,-2,1)
\]
with respective \(4V\) eigenvalues \(2,0,-4\). The support thus has three distinct energies. Deleting one of two momenta and retaining exactly the remaining set, as proposed there, could give at most two energies under (K4). Projecting a boundary spin and reducing particle number does not preserve the eigenvector orthogonality used in that argument.

**Numerical and exact checks.** The independent script verify_static.py enumerates all intervals and shortest paths, checks rational inequalities by fractions, constructs the sector matrices by swaps, and checks (S31) by integer counting and dense eigensolvers. Its .out file includes separate floating calculations at larger exchange where the matrix entries are resolvable. The proofs above require no floating-point accuracy. They challenge the indicated intermediate estimates only. In particular a bound for each eigenmode and a bound for a weighted sum over eigenmodes are different statements.

# A. A higher-order step for the classical reference

**Proved.** Sections A–G give a route to the reference statements used in XI, including the value of the second drift. This route runs the original positive square model through the same Gaussian coordinates and estimates as the quantum comparison, retaining more terms **only on the square side**. It uses the ideas of [C3, §§5–8, 12–13] and [C4, §§5–8], in particular the symmetry improvement of [C3, §5.6]. The preliminary classical length estimate needed in E is [C3, Proposition 2.1(ii), (2.3)]. Sections F and G give a proof of the needed special case. The proof of the reference statements in these sections does not use the conclusion of XI.

## A.1 Class and claim

Start the regular square observations at the nearest-neighbor model, using IV and VI. Require internal orthogonal invariance, the full symmetries of the square including inversion through the anchor, and real weights. These hold at the input and can be imposed at every step by the prescriptions of VI–X. In particular choose the lift and the edge completion with quarter-turn covariance as well as reflection covariance. The construction of \(B\) treats the coordinates interchangeably and (VI.7) is linear, so one can also use the images interchanging coordinates in its averaging. Masks and all truncations use symmetric distances. There is no changing frame or inclined history in this argument. The coupling of this auxiliary run is determined at each step.

Use (IV.7) with zero explicit affine vector and, in place of the polynomial terms, use exactly the following list with the indicated powers of \(b\),
\[
              bP_4,\quad I_2,\quad bP_6,\quad I_4,\quad b^{-1}J_2 .
                                                               \tag{A.1}
\]
The subscript is homogeneous degree in \(y_o\). The norm on each coefficient list is (IV.4) before its power of \(b\), with the same rule also for six slots. Compensate the quadratic packets using \(B_{1,o}+B_{2,o}\), whose two component Hessians are both one. For a scalar-invariant site energy write \({\sf a}\) for either component of its affine Hessian after averaging over the square group. Use \(g=b^{-1/2}\) and \(\bar g_j=H_j^{-1/2}\). Keep all the graph and covering conventions of IV, with the stronger cap \(\|f\|_{8,A}\le \bar g_j^{9/2}\). The unaltered nearest-neighbor initialization in V.3 satisfies the caps, with all five polynomial lists and the error zero.

Write \({\bf P}\) for the five lists, \(h\) for the number of observations already performed and \({\cal K}_h\) for the free data at that step. We will prove
\[
 \begin{split}
 {\bf P}'&={\cal C}_h({\bf P}),\\
 b'&=b+\alpha_h({\bf P})+\kappa_h({\bf P})/b+\delta,
                      \qquad |\delta|\le C_L H_j^{-5/4}.
 \end{split}                                                  \tag{A.2}
\]
The maps \({\cal C},\alpha,\kappa\) are bounded on bounded sets, Lipschitz there with respect to the lists and the one-step free data, and independent of the precise coupling and the cutoffs. The five maps in \({\cal C}\) are triangular in the order (A.1) with diagonal linear bounds \(C/L^2\). All caps can be renewed, with successive choices of the polynomial caps. Equation (A.2) is a statement on admitted inputs, with the next step made only after checking that \(b'\) lies in its band.

The following comparison holds for any two such steps using the same geometric thresholds. Let \(u\) be a fixed positively weighted sum of the five list differences in norm, \(\bar g_j^{-9/2}\|\delta f\|_{7,A}\), and \(w_j^{-1}\|\delta k\|_A\), with output \(u'\) defined with the primed scales. Here and in estimates on differences we use \(\delta f,\delta k\) for the differences of the indicated inputs, while the scalar \(\delta\) alone denotes the residual in (A.2). Put \(\lambda=b_2-b_1\). Write \(\epsilon_h\) for a bound on the distance of the two free symbols on the common analytic strip, with constants allowed for derived one-step maps. If the shorter history has length \(h\), use \(\epsilon_h=C_L(C/L^2)^h\) by the common square recurrence in VI. Given any small \(\upsilon>0\), choose \(L\) sufficiently large, and then the remaining parameters and weights. The bounds are
\[
 \begin{split}
 u'&\le q u+C_L(1+\log H_j)^C(\epsilon_h+|\lambda|/H_j),
                         \qquad q<L^{-2+\upsilon},\\
 |\lambda'-\lambda|&\le C_L u+
                   C_L(1+\log H_j)^C(\epsilon_h+|\lambda|/H_j).
 \end{split}                                                  \tag{A.3}
\]
The exponent in the logarithm is fixed after the parameter choices. The comparison always includes the bulk lists. Continuity on any finite run in the bands will follow as in X.5.

## A.2 Extracting two orders

Use the exact reassembly of VII–IX with the same supports. In IX.2 the three additional inputs \(bP_6,I_4,b^{-1}J_2\) have order four, by their path weights and \(t\asymp gp\). The error has order \(9/2\) with its actual cap. The same connected expansions converge with these changes. Apply X.1 with inflation by \(g^{-0.96s}\) to each order \(s\). Every connected term with total order at least five now has cost, summed at the desired output price,
\[
                           C_L g^{4.7}.
\]
Indeed the recovered factor is at most \(g^{4.8}\), the positive remaining powers in the tree test still absorb all fixed mesh and localization losses, and all exceptional reserves have arbitrary power accuracy. An isolated linear error is estimated separately below. All other occurrences of it have order at least \(11/2\). One changed factor obeys the same power estimate multiplied by \(C_L(u+\epsilon_h+|\lambda|/H_j)\), allowing the fixed powers already absorbed in the margin. For this assertion the estimates in IX apply to the order of each canonical factor just specified. We give details on changing \(b\) in A.4.

Retain the Taylor terms through order four on common good masks, with exactly the procedure of X.2. The first line in (X.2) and \(bP_4,bP_6\) require expansion through field degree six, the terms with no \(b\) prefactor through degree four, and \(b^{-1}J_2\) through degree two. Remainders are \(C_Lg^5{\rm poly}(R,p)\) on the guard including normalized derivatives through eight, by the same Taylor estimate. Now at most four origins enter, so the common balls can be enlarged by fixed factors, and the restoration of full Wick moments and kernels has the same exponential tail. Take \(\sigma\) in (IV.4) sufficiently small before \(L\) for this larger but still fixed number of contractions. Use geometric relative coordinates \(y_o\) at the assigned anchor for the homogeneous output polynomials, i.e. convert the small tangent chart by the smooth map with inverse \(q_x=q_o\sqrt{1-|y_o(x)|^2}+y_o(x)\). The map has identity first jet, and the conversion of lower degrees to higher ones is included in the extraction. Equivalently expand the connected polynomials in those output coordinates from the start.

At order \(s\) the number of output fields is at most \(s+2\). For a single vertex it is bounded by \(s+2\) before contractions, and for \(v\) vertices connected pairings remove at least \(2(v-1)\) fields in all. Odd orders vanish as in X.2. Apart from constants the orders two and four therefore give the following terms in the negative log **beyond** \(bE'\):
\[
           bF_{2,1}+F_{2,0},\qquad
           bF_{4,1}+F_{4,0}+b^{-1} F_{4,-1}.                 \tag{A.4}
\]
The second index is the power of \(b\) and the polynomial degree is, in general, \(s+2i\) for \(F_{s,i}\). At each anchor write \(S_2,S_4\) for the quadratic and quartic terms of the **full**, untruncated lifted row energy for \(K'\), in the same coordinates. A row can be split equally between its two endpoints. In each case only a finite number of exponentially summable kernel factors occur. By VI, \({\sf a}(S_2)=1\). Define
\[
 \begin{array}{lll}
 \alpha={\sf a}(F_{2,0}),&
 P_4'=F_{2,1},&
 I_2'={\rm comp}(F_{2,0}-\alpha S_2),\\
 \kappa={\sf a}(F_{4,-1}),&
 P_6'=F_{4,1},&
 I_4'=F_{4,0}-\alpha P_4'-\alpha S_4,\\
 &&J_2'={\rm comp}(F_{4,-1}-\kappa S_2).
 \end{array}                                                  \tag{A.5}
\]
Here \({\rm comp}\) writes the indicated list of total affine Hessian zero as individually compensated packets, as in IV.3. On the common unmasked chart their sum is unchanged. All mask moves are charged by IV.4. Formula (A.5) is obtained by expanding the outgoing kinetic and canonical terms at
\(b^\#=b+\alpha+\kappa/b\).
For instance \(\alpha P_4'\) is quartic of order four, while \((\kappa/b)P_4'\), \((b^\#-b)P_6'\), and \(((b^\#)^{-1}-b^{-1})J_2'\) have order at least six. Keep all such higher corrections as errors with their precise signs. The clipped energy difference is treated as in X.2, here also retaining its degree-four Taylor term. Thus the error estimates concern the actual masks and the precise powers of \(b^\#\).

For the triangular assertion, an incoming list first enters at its own order and degree. At that order its degree can only fall by Gaussian pairing. Its response at unchanged degree is the linear prediction of X.3 in every slot. At a higher order the inputs of the previous order are allowed as sources. This gives the order in (A.1). In particular the diagonal response of either compensated quadratic slot has zero affine part by affine preservation. The subtraction of \(\alpha P_4'\) is from the earlier slots. The path argument of X.3 gives all the uniform \(C_L\) bounds and their marked versions. At a given output anchor first add coefficients of equal tensor and relative displacement, transporting the entire compensated packet before summation. The new packet convention uses one fixed choice of small mask and paths for each resulting monomial and its compensator. If the previous contributions used different masks, the terms are identified on their common short graph, with the exact mask corrections of X.1. Long paths from low-order expressions are restored with the compensating long terms. This convention allows actual cancellations inside each diagonal response in the coefficient norm.

## A.3 The symmetry improvement

Here is why the rate is \(C/L^2\) also on quadratics and the isolated error, even with the modified Gaussian windows. For a displacement \(r\), expand a row difference \(P(o+r,\cdot)-P(o,\cdot)\) about \(o\) as \(W_1(r)+W_2(r)+E(r)\), with \(W_i\) homogeneous of degree \(i\) in \(r\). Use the first centered differences for \(W_1\) and half the centered second derivative form for \(W_2\), using the centered pure second difference and products of first centered differences in mixed directions. In the row norm of X.3,
\[
 \|W_i(r)\|\le C L^{-i}|r|^i,\qquad
 \|E(r)\|\le C L^{-3}(1+|r|)^3 e^{C\sigma |r|/L}.              \tag{A.6}
\]
To verify the remainder, the polynomial has the same first and second centered differences at the anchor as the translated row. Third differences annihilate it. A forward second difference at the anchor differs from the centered one by at most a fixed sum of neighboring third differences. Successively sum the resulting bounds for second, first and then zeroth differences along paths from \(o\), using (VI.5) through order three. For the first step, first forward differences equal centered first differences plus half the pure centered second differences. This gives (A.6), including negative steps. Both-linear terms of a quadratic response vanish by compensation. Terms with one linear and one quadratic prediction cancel by inversion \(r\mapsto-r\) of the entire packet including the compensator. Hence each surviving product has gain \(L^{-4}\), with the remaining polynomial displacement factors absorbed as in X.3. After summing the \(L^2\) incoming anchors the gain is \(C/L^2\), also when the outgoing packet is compensated. Quartics already have this gain and sextics have \(C/L^4\).

For the isolated error, (X.4) improves to
\[
                    C/L^2+o_H(1).                            \tag{A.7}
\]
For short loads omit the guarded noise as in (X.5) now through order three of the output derivatives, costing the same bound with at most five old derivatives. Use (A.6) in (X.6), keeping \(W_2\). After division by old weights its remainder is \(C/L^3+o_H(1)\) through those jets, since for \(|x-o|>L\) the additional quadratic polynomial still gives at most \(C/L^8\) after the weight division. In the old quadratic Taylor term the two cancellations of the preceding paragraph apply to all variations of the two spatial forms as well. The old cubic derivative at alignment vanishes by tangent inversion. The remainder starting in degree four costs \(C/L^4+o_H(1)\) per label by the Taylor argument of X.4 through order three. For orders four and higher the guarded composition uses at least four first jets or a higher jet. For large loads use the spare exponential as in X.4. This proves (A.7) through order eight individually and seven on an input difference. In particular the local cancellation is used only on lifted bulk packets.

## A.4 Changes of parameter

The following details check the additional terms in (A.3) for a varying coupling. The thresholds \(H_j,p,R,t\) stay fixed. The relative changes of every nonzero scalar power \(b^a\) with fixed \(a\) are bounded by \(C_a|\lambda|/H_j\) by the band. In (VIII.4) the change of the Gaussian scale in \(\xi=\mu+g S Z\) therefore costs \(C_L g|\lambda|/H_j\) times the local maximum of \(|Z|\). For the old smooth functions composed with this changed map, divide by \(t\) per changed slot. Since \(g/t\le C/p\), all extra costs are fixed powers of \(R,p\), including derivatives on the graph or angular protectors. Use the eighth incoming derivative for one map change at output order seven. In the smooth Taylor terms with cancellations, retain the degree cancellations before changing the scales. Each factor in a Taylor monomial of order \(s\) then has the relative power estimate, or the corresponding multilinear estimate if a particular entry is zero. The same holds for a Taylor remainder by its integral formula, using one more derivative of the smooth geometric formulas. Thus the positive powers used in the inflation and remainder estimates are preserved.

On an exceptional product, changes of per-site normalizations or real energy coefficients can cost fixed powers of \(H_j\) and of the total load after extracting \(|\lambda|/H_j\). Interpolate the compulsory near-row exponents between their endpoint values so that (VII.7) is retained. In the hard integral (IX.3) use the two scales in the marginal and conditional formulas, interpolating the positive scale as well. Its inverse is bounded by \(C H_j^{1/2}\). This gives the same fixed-power losses on a marked exceptional term, absorbed by its reserve. A compulsory near product or hard label is never charged with an \(H_j\) loss per site of an arbitrarily long read. The log derivatives of determinants are traces of matrices of that dimension, and the number of factors which can be marked at fixed order is polynomial in the dimension, as in IX.3. No threshold indicator changes.

The maps (A.5) involve full kernels at fixed order with no \(b\) dependence. Hence the changes of \(\alpha,\kappa\) are bounded by \(C_L(u+\epsilon_h)\), and changing \(b^\#-b\) costs at most \(C_L(u+\epsilon_h+|\lambda|/H_j)\). Higher Taylor corrections from this substitution, including the ones listed after (A.5), have their same order with this marked multiplier. The assertions apply on the union of the lists, with all geometric assignments made in common.

## A.5 Reset and comparison

Write \(R_*\) in this paragraph for the regular list remaining at \(b^\#\), and \(\mathfrak p_j=C_L(1+\log H_j)^C\). At any required fixed price, before normalizing its affine part, A.2–A.4 give
\[
 \begin{split}
 \|R_*\|_8&\le(C/L^2+o_H(1))\bar g_j^{9/2}+C_L\bar g_j^{4.7},\\
 \|\delta R_*\|_7&
 \le(C/L^2+o_H(1))\|\delta f\|_{7,A}
       +C_L\bar g_j^{4.7}u+
           \bar g_j^{9/2}\mathfrak p_j(\epsilon_h+|\lambda|/H_j).
 \end{split}                                                  \tag{A.8}
\]
The improved cap removes any feedback of the isolated error into the two autonomous polynomial orders. The covering output and its change before reset have (IX.4) with the additional marked input \(|\lambda|/H_j\), after reducing the reserve.

For the reset a convenient option specific to the truncated lifts in this proof is to use the entire local energy at one anchor. Write \(E'=\sum_O E'_O\), splitting incident rows equally between endpoints. Its extension on a good ball containing the truncation and mask reads, with no clipping and all masks one, has affine coefficient \(c_s=1+O_L(e^{-c_L r'})\) by (VI.5) and the lift moments of VI.2. The value and derivatives through eight in the graph norm there are bounded by \(C(t')^2\). Indeed each linear chord row and its normalized derivatives cost \(Ct'\) by exponential row moments and the direct edge formula. Differences between histories in these two estimates cost \(C_L\epsilon_h\) for the affine coefficient and \(C_L(t')^2\epsilon_h\) for the function. On arbitrary actual configurations \(E'_O\le C t'\) by (IV.2). For a raw bulk term with value \(v_X\) and affine coefficient \(a_X\) form the reset
\[
            R_X-v_X-(a_X/c_s)E'_O
\]
on the common graph. It has zero constant and affine Hessian. Put
\(\delta=\sum_{X\text{ at }O} a_X/c_s\)
in the bulk and \(b'=b^\#+\delta\). The graph norm of the reset costs a fixed multiplier of the first line of (A.8) by (X.8). Its change costs a fixed multiplier of the second line plus \(C_L\epsilon_h\) times the first. The hit sum for moving \(E'_O\) to its unmasked clipped version is at most \(C_L{\rm poly}(R,p)\|R_*\|_8/t'\), small by (A.8), also with a marked change by (A.8) and the common mask prescriptions. Apply IV.4 and the winding convention of X.5. In particular
\[
 \begin{split}
 |\delta|&\le C_L H_j^{-5/4},\\
 |\delta_2-\delta_1|&\le H_j^{-5/4}\mathfrak p_j
                              (u+\epsilon_h+|\lambda|/H_j).
 \end{split}                                                  \tag{A.9}
\]
Here the scalar subscripts in the second line distinguish the two inputs. The factor \((t')^{-2}\) on the cap is \(O(H_j^{-5/4})\) after multiplication by \(\bar g_j^{9/2}\).

Now keep as regular corrections the differences of the polynomial prefactors between \(b^\#\) and \(b'\). They have zero constant and affine Hessian on their own masks. In norm they cost at most
\[
 C_L|\delta|\,{\rm poly}(R)\big((t')^4+(t')^6+
                                           H_j^{-2}(t')^2\big),
\]
by (IV.4) and the path bounds, and their marked versions use (A.9) and the coefficient differences. After division by the outgoing cap these are \(o_H(1)\), with a marked factor for differences. Their possible powers of \(p\) are absorbed by the extra small powers. Equations (A.8)–(A.9) and the gas reserve prove the regular and covering estimates of (A.2)–(A.3) with diagonal constants \(C/L^2+o_H(1)\). In these leading constants the multiplier for support enlargement, (X.8) and the normalized local energy bound are all fixed before \(L\).

Finally choose \(L\) so that all fixed diagonal bounds, including the free contraction, have ample slack below \(L^{-2+\upsilon}\). Choose polynomial caps in the triangular order. For the comparison first assign the positive weight of each later slot sufficiently small relative to earlier ones to absorb the bounded off-diagonal terms in the desired margin. This is possible in five successive choices by triangularity. Give the error and covering terms fixed positive weights, then choose \(P_0,H\) so the delayed and higher-order terms fit inside the remaining margin. The factor \(\bar g_j/\bar g_{j-1}\) tends to one uniformly. The step is continuous by X.5 and the estimates for precise couplings. This proves (A.2) and (A.3).

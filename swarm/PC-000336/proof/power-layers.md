# Polynomial contrast bounds, I. A quantitative layer lemma

**Proved.** This starts a self-contained quantitative adaptation of Maksim Krutikov's PC-3620 construction. [Part II](power-channels.md) gives the resonances and [Part III](power.md) returns to the scalar dielectric and random medium. We need a rate in contrast. The root declaration on its own supplies none. We give details of the synthesis because taking a family of controls that works separately at each contrast, with no estimate of its cost, would leave a gap here.

**Credit.** The strategy of modifying both horizontal channels using ordered layers, the two formal parameters, dispersion corrections, the derivative interpolation grid and the commutator identities come from [Krutikov, PC-3620, Solution.lean, commit abc83be](https://github.com/maxkrut/physics-commons-pc-3620/blob/abc83be31eb6169f7dbd7b666506ee64c40a0257/submission/Solution.lean). Especially relevant are `lower_order`, `upper_order`, `mass_zero` and `radialDegree` around lines 30400–30749, `curl_combination` at 31969, `axial_bracket` at 37449, `fourth_split` and `transverse_terms` at 38226 and 38382, `plane_slots` around 38890 and `synthesis_proof` at 43198. We use a fixed word in a free algebra before scaling its probes, and bound the cost of each correction by counting inverse powers. The proof here uses smooth horizontal profiles directly, and uses matching in the second parameter through column 220. An important point below is to count **control leaves**, keeping the entire physical drift intact. A symmetric choice of probe signs also removes the cost of two leaves in the later dispersion corrections. These rate estimates are not outputs of the Lean kernel check. See [small-case tests](../code/power_layers.py) and [output](../data/power_layers.log).

## 1. Notation and assertion

We temporarily work in **radian** coordinates with frequency one. Let $0<\rho\ll1$ denote a small number controlling contrast. Use
$$
      \tfrac12\rho^{20}\le h\le \rho^{20},\qquad
      \eta=\rho^7,\qquad b=h^2\eta,\qquad e=\gamma\rho^2.
$$
Here $0<\gamma\le1$ is a sufficiently small **fixed** constant for the scalar microstructure in Part III. It can be chosen after specifying the unvaried probes. Constants in big O here are independent of $\rho,h$, the horizontal period $L$ and Bloch phases. For smooth profiles they can depend on fixed bounds of finitely many derivatives, always in physical coordinates. The power estimates apply for all sufficiently small $\rho$. We use a search below to avoid needing a numerical onset for the powers.

Write $\nabla=(\partial_1,\partial_2)^T$ and $J$ for a right-angle rotation of the plane. For a real function $w$ put
$$
    P(w)=-\nabla w\nabla^T,\qquad Q(w)=-J\nabla w\nabla^T J^T.
$$
Products mean composition, with $w$ multiplication. These are positive forms when $w>0$. For weight one write $P,Q$. They have symbols $p p^T,(Jp)(Jp)^T$. For any weights $P(w)Q(v)=Q(v)P(w)=0$. For a plane operator $X$ write
$$
 U_X=\begin{pmatrix}0&X\\0&0\end{pmatrix},\qquad
 B_X=\begin{pmatrix}0&0\\X&0\end{pmatrix},\qquad
 D=U_I+B_Q .
$$
$D$ is local notation, distinct from the operator in (1). The physical generators are
$$
             D-U_{P(v_0)}-B_M,                                      \tag{A1}
$$
with $v_0$ a real function and $M$ a real symmetric matrix function. They correspond to electric tensor $\operatorname{diag}(M,1/v_0)$ in a nonmagnetic layer, as derived in Part III.

Let $|t-2|\le2\rho$. Our baseline generator is $A_t=D-t^{-1}U_P-t B_I$. There is an **absolute integer** $D_0$ in this appendix only, so we may take any horizontal period $L\in2\pi D_0\mathbb N_{>0}$. Let $v$ be any real smooth $L$-periodic profile with uniform bounds at each fixed derivative order, and $w=1+bv$.

**Layer lemma.** There exist four off-diagonal operators $C_{2r+1}(w)$, $1\le r\le4$, of the following form. Each of their two blocks is
$$
     c I+\sum_{n\ge1} c_n P(w)^n+\sum_{n\ge1} d_n Q(w)^n,              \tag{A2}
$$
with real coefficients of size $O(e^2)$ depending on $t,\rho$ but independent of $v,h,L$ and of the phase. The maximum powers of $P(w),Q(w)$ in the upper block are $r+1,r-1$, and in the lower block $r,r$. Define the target generator
$$
 A^{\rm id}_t=U_{I-P(w)/t}+B_{Q(w)-tI}
              +\sum_{r=1}^4 h^{2r} C_{2r+1}(w).                    \tag{A3}
$$
For a step of thickness $h$ there are a fixed finite number of physical layers, of positive relative lengths $s_i$ summing to one, with generators $A_i$ of (A1). They have
$$
     M_i=tI+O(e),\qquad v_{0i}=1/t+O(e)
$$
uniformly, also in each fixed $C^m$ norm of the differences. For the zeroth derivatives the implicit constant can be taken independent of $\gamma$ for all sufficiently small $\rho$ depending on $\gamma$. Multiply the formal exponentials $\exp(zs_i A_i)$ in chronological order, later factors on the left. Retain degrees zero through ten in $z$ and evaluate at $z=h$. The resulting differential operator $T_h$ obeys
$$
  \left\|\left(T_h-\sum_{j=0}^{10}\frac{h^j}{j!}(A^{\rm id}_t)^j\right)u\right\|_2
                   \le C h^{11}\|u\|_{H^{200}}.                     \tag{A4}
$$
Periodic or quasiperiodic fields can be used. The choice of physical layers is common to every phase. No Cauchy evolution by an unbounded elliptic generator is assumed.

The rest of Part I proves the lemma.

## 2. Truncated algebra and a path with many independent variations

Use power series in $z$ modulo $z^{11}$ with coefficients in an associative real algebra, first formally free, later differential operators on smooth functions. The exponential of a series of zero constant term and logarithm about the identity are finite polynomials, inverse by the one-variable identities. We need two elementary facts.

* The logarithm of a product of exponentials of $z$ times letters is a sum at degree $j$ of linear combinations of nested commutators of $j$ letters. Indeed if $G=e^Z$, then
$$
    G^{-1}\partial G
       =\int_0^1 e^{-s\operatorname{ad}_Z}(\partial Z)\,ds,
           \qquad \operatorname{ad}_Z X=[Z,X].
$$
Expand both sides or differentiate $e^{-sZ}\partial e^{sZ}$ in $s$. With $\partial=z\,d/dz$, the left side for a product has the claimed commutator form, since each differentiated factor contributes its letter times $z$ conjugated by earlier factors. On the right the term $\partial Z$ has coefficient $j Z_j$, with all other terms brackets of earlier coefficients at the required total degree. Induction proves the assertion. The proof also works for polynomially varying letters with their respective degrees.
* A path read the same backwards has odd logarithm, since replacing $z$ by $-z$ then inverts the product. A perturbation of the path preserving this symmetry has the same parity. For a first variation for which $G^{-1}\delta G$ vanishes below degree $j$, its coefficient there equals that of $\delta\log G$, by the same integral formula. Reversal of the path multiplies that first change at degree $j$ by $(-1)^{j+1}$.

Use as probe directions the controls $B_M$ with $M$ a symmetric basis matrix times a sine or cosine, and $U_{P(v_0)}$ with $v_0$ a sine or cosine. Frequencies are the integer pairs $0,\ldots,18$ in each coordinate. Use three constant symmetric basis matrices, for example $I$, $S=\operatorname{diag}(1,-1)$ and $T$ interchanging the two coordinates. Zero sinusoids can be omitted. Call this finite alphabet of probes $B_i'$. There is no restriction on signs because the perturbations will be small.

We construct a **fixed** finite path of positive lengths, with letters of the form $A_t+e\sum_i a_i B_i'$ for fixed real $a_i$. Its time average is $A_t$. It contains slots where first variations of the generator by arbitrary controls can realize the following leading changes of the logarithm, for any odd $1\le j\le9$,
$$
 z^j [Z_1,[\ldots,[Z_{j-1},Y]\ldots]]\pmod{z^{j+1}},               \tag{A5}
$$
where $Z_i$ are probes or $A_t$, and $Y$ is any smooth admissible control direction (a lower symmetric multiplication or an upper gradient operator with real scalar coefficient). A linear combination may be taken by linearity of variation. The $C^m$ cost on control coefficients is $O(e^{-n})$ times that of $Y$ if exactly $n$ of the $Z_i$ are probes. This estimate is independent of $t$.

Here is the construction. In the free algebra truncated after word length eight use an alphabet $e_0,e_i$ and paths with velocities $e_0$ or $e_0+e_i$. For this paragraph multiply exponentials in **written time order**, earlier factors on the left. The span of all attainable products with positive durations is the full word space, including the unit by a limit. Indeed derivatives at zero in the successive durations give all products of the velocities. They belong to the span by finite dimensionality, and velocities linearly span the letters. There is one path on which a set of prefixes forms a basis. Until the prefix span is full, from the current endpoint append a path reaching outside that span. This is possible since multiplication on the left by the current product is invertible and continuations span. Terminate after at most the dimension many extensions. Include the empty prefix as needed. All durations can be chosen rational by openness.

Insert a short interval of velocity $e_0$ at each selected cut. The **averages** of the truncated prefix products over these slots still form a basis for sufficiently short equal positive durations, by continuity. Append intervals with velocities $e_0-e_i$ to cancel each probe time integral, omitting any zero durations. Rescale durations to total one. The averages still span because the coordinates of words of length $k$ are multiplied by a common nonzero factor to the power $k$. Denote this path by $W$.

Substitute $e_0=A_t$ and $e_i=e B_i'$. For the actual chronological evolution $G(s)$ through the fraction $s$ of the path, its left logarithmic derivative in a perturbation satisfies
$$
  G(1)^{-1}\delta G(1)=
       z\int_0^1 G(s)^{-1}Y(s)G(s)\,ds .                            \tag{A6}
$$
This follows by differentiation in $s$ on each interval. Conjugation here is exactly the preceding written-time-order product with each letter replaced by $-z$ times its adjoint action (commutator). Use scalar multiples of $Y$ in the selected slots, zero elsewhere. Invert the fixed basis matrix, accounting for the positive slot lengths, to select a single word of length $j-1$, setting the other word coefficients through length eight to zero. Compensate the sign and divide out $e$ for each probe in that word. This proves (A5) and its cost. Following this path by its reverse, with the same variation on reversed slots, preserves every odd leading direction after constant rescaling, by the two elementary facts. Normalize again to total length one.

## 3. A homogeneous reference calculation

We now ensure that, through order nine, the unvaried logarithm has constant coefficients and is invariant under the orthogonal group in the plane, acting on both plane vectors in the same way. These symmetries preserve (A1), the average generator, and the control bounds. Work with the differential expressions on the plane before restriction to any period. At each stage the unvaried coefficients are trigonometric polynomials with a fixed finite set of rational frequencies.

For degrees $j=3,5,7,9$ in order, concatenate equal-length copies transformed by translations to kill all nonzero Fourier shifts at degree $j$, then copies transformed by rotations and reflections to take the orthogonal average there. Also average the two signs of the common probe parameter $e$ by concatenating copies with $e$ and $-e$. We thus inductively impose evenness in $e$ together with spatial invariance. At each operation use the sequence of copies followed by its reversal, normalizing the total duration. Include an untransformed copy. These operations preserve the invariant lower degrees. Indeed the degree-$j$ contribution of the individual degree-$j$ coefficients to the new logarithm is their sum scaled by the common relative length to power $j$. All additional contributions at that degree are expressions in the invariant lower degrees by the formal product and log. Reflection of the sequence of palindromes keeps the logarithm odd.

For translations, a uniform finite mesh on a common period torus suffices by finite Fourier summation. For rotations, the constant coefficient expression at degree $j$ has differential order $\le 2j$ and its transform has polynomial degree $\le2j+2$ in the orthogonal matrix entries. A fixed finite **equal-weight** multiset of rational orthogonal matrices integrates all these polynomials. To see this take the 49 angles $2\pi l/49$ and require exact trigonometric moments through degree 24. The square real system for the weights on $1,\cos k\theta,\sin k\theta$, $1\le k\le24$, is invertible by discrete Fourier inversion, with solution $1/49$. Perturb the directions slightly to rational points on the unit circle, leaving the first unchanged. They are dense by rational parametrization. The system is still invertible and has positive weights by continuity. Now all entries are rational, so the weights are rational. Repeat directions with common denominator multiplicities and adjoin an equal number of copies composed with a fixed rational reflection. This proves the assertion. In particular no unbounded search in $\rho$ or $t$ was involved. The absolute integer $D_0$ can clear all the final frequency denominators, including the initial grid. Applying (A5) in an identity copy and the mirrored copy still gives (A5), with a fixed rescaling. It is enough that one full pair survives at the end, even though some other copies have been transformed.

Call the resulting unvaried palindromic word $W_*$. Each of its degree-$j$ log coefficients, for $j=2r+1>1$, is off-diagonal by parity of products of letters. We verify the more restrictive powers in (A2). Each word in the generators alternates upper and lower blocks. Two adjacent second-order factors vanish because $P(v_0)Q=Q P(v_0)=0$. Thus the differential order is at most $2(r+1)$. For the lower block the only way to use $r+1$ such factors is to have $Q$ in every lower slot and $I$ in every intervening upper slot. This term is independent of the word. It cancels in the homogeneous log coefficient since the sum of the word coefficients is zero (set all the generator letters equal in the commutators). The lower block therefore has differential order $\le 2r$. For the upper block multiply on both sides by $Q$. This forces both end upper slots to supply $I$. The interior is a lower block of length $2r-1$. Its unique term with $r$ derivatives of order two again cancels by the same coefficient sum, leaving order at most $2(r-1)$ **before** the extra $Q$ factors. This also covers $r=1$.

A constant-coefficient orthogonally invariant block has diagonal symbol at $(x,0)$ by reflection. Both entries are even polynomials of $x$ by inversion, real since the differential expression is real. Their values agree at zero by rotation. Rotation to general momentum determines the block from these entries. The preceding bounds give exactly (A2) at $w=1$, as the sandwich by $Q$ multiplies the transverse symbol by $x^4$. All coefficients are $O(e^2)$ by evenness and polynomial dependence. Indeed the fixed finite construction at $e=0$ uses only $A_t$, with no higher-order log terms, and $t$ stays near two. Define $C_j(w)$ by (A2) using **these same coefficients** for all $w$.

## 4. One arbitrary spatial direction in a commutator is enough

We strengthen (A5). Allow **any** length-$j$ commutator in $A_t$ and arbitrary smooth periodic control directions, with at least one control. It can be produced as the leading variation at degree $j$ if $j\le9$ is odd. The $C^m$ cost is bounded by a constant times $e^{1-q}$, where $q$ counts the control leaves including repetitions, times the product of the $C^{m+40}$ bounds on control coefficients. One may take linear combinations with the corresponding sum bound.

Mark a control leaf. By antisymmetry and
$[[A,B],X]=[A,[B,X]]-[B,[A,X]]$, express the bracket as a sum of right-nested brackets with that innermost leaf. Decompose symmetric coefficients in the three-matrix basis. First consider trigonometric polynomials and individual complex exponentials for the spatial controls. Let the total shift of momentum be $\zeta$. Keep the letters $A_t$ unchanged. Vary the shift of every spatial letter except the mark, adjusting that of the mark so that the total is still $\zeta$. The resulting matrix symbol, acting on an input plane wave at arbitrary $p$, is polynomial of total degree at most $2j\le18$ in the varying shifts. Indeed each control supplies a constant matrix or the dyad of the outgoing and incoming momenta, and $A_t$ supplies degree at most two in the momentum at that point. This observation holds in every ordering in the commutator.

Interpolate in **each coordinate of each varying shift** on the grid $0,\ldots,18$. This gives exactly a sum with grid letters and one free marked control. To check the norm bound when summing back, write $L_i$ for the scalar Lagrange polynomial at node $i$. With $n_l$ the new grid pair for each nonmarked spatial leaf $l$, and $f_l$ its scalar coefficient, the new coefficient at the mark is
$$
  f_{\rm mark}(x)\prod_l e^{-i n_l\cdot x}
     \big[L_{n_{l1}}(-i\partial_1)L_{n_{l2}}(-i\partial_2) f_l\big](x).   \tag{A7}
$$
Fourier expansion verifies the formula, including the compensating shifts. The norm bound follows by the product rule, costing at most 36 derivatives per leaf and a fixed finite number of terms. It has no factor growing with $L$. The same identity holds for smooth profiles by approximation in each required derivative norm on any fixed torus, e.g. by rapidly decreasing Fourier coefficients. In applying (A5) split each grid exponential into cosine and sine and absorb complex constants at the mark. Take real parts of the differential expressions for real input profiles. All the other letters are now real, so this is just taking the real part of the marked coefficient. There are $q-1$ nonmarked probes. No decomposition of any $A_t$ is necessary. This proves the assertion by (A5). It also explains why simply counting Fourier coefficients in a large period would give an unnecessary loss.

## 5. Reachable corrections with few probe leaves

For a polynomial write $[\beta^k]$ for coefficient extraction. At grade $2r+1$ in the baseline log use (A2), and at grade one ($r=0$) use the first two terms of (A3). Replace $w$ by $1+\beta v$. For each $k\ge1$, $r+k\le4$, we need its coefficient of $\beta^k$ as a variation at the **higher** thickness degree
$$
                 j=2r+1+2k\le9.
$$
This is because $h^j\eta^k=h^{2r+1}b^k$. Higher terms cost $O(h^{11})$ or less when $r+k\ge5$. We will achieve each required operator as a sum of commutators of length $j$ from Section 4 with at most $(j+1)/2$ control leaves each. Coefficients are bounded and profile factors have uniform derivative bounds at each fixed order. This additional leaf count is important in Section 6.

Write $A=A_t$, $L=I-P/t$, $N=Q-tI$, so $A=U_L+B_N$, $LN=NL=P+Q-tI$. A term has grade $j$ and cost $q$ if it is available by the indicated representation of length $j$ with at most $q$ controls per summand. Here $A$ has cost zero and a control has cost one, both of grade one. Lengths and costs add under brackets. Since
$$
 H=[A,B_I+t^{-2} U_P]=\operatorname{diag}(I,-I),
$$
a pure upper or pure lower entry can be padded by two grades at cost one by bracketing with $H$ and rescaling. On a mixed pair, $[H,\cdot]/2$ changes the sign of the lower entry. For $R(Z)=[A,[A,Z]]$ use the identities
$$
 \begin{split}
 [U_X,[A,U_Y]]&=U_{XNY+YNX},\\
 [B_X,[A,B_Y]]&=B_{XLY+YLX},\\
 R(U_X)&=U_{LNX+XNL}-2B_{NXN},\\
 R(B_X)&=B_{NLX+XLN}-2U_{LXL}.
 \end{split}                                                         \tag{A8}
$$
All follow by block multiplication without commutativity assumptions on $X,Y$.

**Gradient terms.** Put $G=P+\beta P(v)$. By induction $U_{G^n}$ is available coefficientwise at grade $2n-1$ with cost $n$ for $n\ge1$. Indeed all the gradient factors have zero product with $Q$ in either order, so the first identity in (A8) uses $N$ as $-tI$. For each such coefficient $X$ of $G^n$, the two parts of $R(U_X)$ are $U_{PX+XP-2tX}$ and $-2t^2 B_X$. The upper part is itself available at grade $2n+1$ with cost $n+1$, by the first identity with $U_P$ and padding. This gives $B_X$ separately at that grade and cost. Padding handles the rest, since the maximum powers at $r\ge1$ are $r+1$ upper and $r$ lower, and the change at $r=0$ just uses $U_{P(v)}$ at grade three.

**Transverse terms.** First obtain $B_X$ for $X=Q(v)$ at grade three with cost two. For $M=I,S,T$ of Section 2, put
$$
 Z_M=t\{2 B_{vI}-[B_M,[A,B_{vM}]]\}
       = B_{M(Pv+vP)M}.
$$
Here $Pv$ denotes composition with multiplication by $v$, as distinct from $P(v)$. Pad the first term to grade three. Then
$$
 B_X=B_{P(v)}+B_{-\nabla^2 v +(\Delta v)I/2}
              -Z_I+(Z_S+Z_T)/2 ,                                     \tag{A9}
$$
where $\nabla^2 v$ is multiplication by the Hessian. The first term was obtained in the gradient calculation, and the second is padded to grade three. To verify the identity take $v$ with one Fourier shift and unit coefficient, and write $p,q$ for outgoing and incoming momenta. We have $Spp^TS+Tpp^TT=|p|^2I$. With $a=p-q$ the lower symbol is
$$
 p q^T+a a^T-|a|^2I/2-pp^T-qq^T+(|p|^2+|q|^2)I/2
   =(p\cdot q) I-q p^T=(Jp)(Jq)^T .
$$
Use linearity and smooth approximation.

For this transverse $X$, (A8) gives the following upper, lower pairs.
$$
 \begin{aligned}
 R(B_X)&=(-2X,NX+XN),\\
 R^2(B_X)&=(-4(NX+XN),N^2X+6NXN+XN^2).
 \end{aligned}
$$
The first pair has grade five and cost two, the second grade seven and cost two. To split the first at grade seven, apply $R$ to the padded seed $B_X$ and also apply $[H,\cdot]/2$ to the unpadded pair. These two results of cost three can be added and subtracted to isolate the entries. Likewise split the second at grade nine with cost three.

One more independent combination is needed. Put
$$
 Y_M=-[B_M,[R(B_I),B_M]]/4=B_{M L^2 M},\qquad M=I,S,T .
$$
The equality uses just the upper block $-2L^2$ of $R(B_I)$. Then $Y_S+Y_T-Y_I=t^{-2}B_{N^2}$ at grade five and cost three, by applying $Spp^TS+Tpp^TT=|p|^2 I$ to both the linear and square powers of the symbol $pp^T$. By (A8), $[B_{N^2},[A,B_X]]=B_{N^2 X+X N^2}$ at grade nine with cost five, since $LX=XL=X$. Adding five times this to the lower entry of the second pair and dividing by six yields $B_{N^2 X+NXN+X N^2}$. Also $B_{X^2}$ has grade seven and cost four by (A8).

These exhaust the cases. Replace $N$ by $Q=N+tI$ in the symmetric expressions by adding the lower-degree terms with the same $X$, padding as needed. The upper transverse powers are $\le r-1$, so the nonzero changes with $r+k\le4$ involve only $X$ or $QX+XQ$ at grades at least seven or nine respectively. For the lower powers $\le r$ the list is $X$, $QX+XQ$, $X^2$ and $Q^2X+QXQ+XQ^2$, at grades at least $3,7,9,9$ respectively, including $r=0$ separately for $X$. In each case padding preserves the bound $q\le(j+1)/2$. Every term contains a control. This proves the required cost bound.

## 6. Finite matching and the cost in contrast

Take $z$ and $\eta$ as **independent formal variables** initially. Use as desired logarithm the baseline log through degree ten in $z$, plus each of the coefficients from Section 5 multiplied by $z^{2r+1+2k}\eta^k$. Make a palindromic modification of the physical generators on the fixed baseline path by
$$
                    \sum_{l=1}^{220}\eta^l Y_{i,l}
$$
at slot $i$, with each $Y_{i,l}$ a control. We will have at each fixed $C^m$ order
$$
                        Y_{i,l}=O(e^{1-3l}) .                         \tag{A10}
$$

Proceed in increasing $l$. At column $l$, dependence on the new variables is exactly the first variation about the **unmodified** baseline. All other terms at this column are sums of length-$j$ commutators with at least two previously inserted controls, whose positive column indices sum to $l$. This follows from Section 2 by multilinearity. The constant term at $z=0$ is zero and even $z$ degrees vanish by reflection. At degree one, then three, five, seven, nine successively use Section 4 to match the discrepancy with a variation vanishing at earlier degrees.

Here is the induction invariant for each correction. The discrepancy is a sum of brackets in $A$ and controls, each term with some $q\ge1$ controls of total coefficient size $O(e^{q-3l})$, where we count products of all the fixed-order profile norms needed and any outside scalar factors. Indeed the baseline control factors cost $O(e)$ each, and a previously inserted factor at column $l'$ costs $O(e^{1-3l'})$. The same holds for the higher-degree changes due to an earlier correction at the current column if (A10) has been maintained. The desired terms fit this accounting too. At $r=0$ there is just the grade-three correction with $l=1$, $q\le2$, and bounded coefficients. At $r\ge1$, $q\le5$, $l\ge1$, and all desired changes have coefficients $O(e^2)$ by Section 3. Thus $q-3l\le2$ suffices. Now (A5) and Section 4 lose $e^{1-q}$, leaving exactly the bound (A10). This proves the invariant, including finite increases in derivative order since each earlier bound holds at every fixed order. No count of words, slots, derivatives, interpolants, linear combinations or columns here depends on contrast. No implicit inversion of an infinite-dimensional nonlinear map is used.

Now evaluate at $z=h$, $\eta=\rho^7$. The changes in the generators are $O_\gamma(\rho^3)$ in every fixed derivative norm since $\eta^l e^{1-3l}=\gamma^{1-3l}\rho^{2+l}$. Together with the unvaried probes of size $O(e)$ they leave (A1) uniformly positive in its material blocks, with the asserted bounds. At degrees one through ten in $z$, the remaining log or product terms with $\eta$-degree $l>220$ are bounded, apart from their $h^j$ factor, by $O_\gamma(\rho^l)$ in coefficient norms, by summing column indices. Since $221>10\cdot20$ and $h\ge\rho^{20}/2$, the total error there is $O(h^{11})$.

Finally exponentiate the matched log in the truncated algebra. Terms through degree ten in $z$ remain matched through column 220. The desired evaluated logarithm differs from $hA^{\rm id}_t$ by terms of order at most $O(h^{11})$ by Section 5. Its coefficients **before** evaluation are bounded independently of contrast, so terms with $z$-degree above ten when taking up to ten exponential powers cost $O(h^{11})$ as well. These are finite polynomial operations. Actual product terms have differential order at most 20 at the retained degrees, and each term of (A3) and of the desired log has order at most ten. Even in the ten exponential powers of the desired log the order is at most 100. The product rule with the coefficient estimates just proved bounds every error by the right side of (A4), on each quasiperiodic cell independently of its side. This concludes Part I.

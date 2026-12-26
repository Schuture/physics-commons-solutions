# IV. Scales and representation of a density

**Proved definitions and elementary bookkeeping.** We use the small-gradient and large-gradient organization of the OpenAI \(O(3)\) and \(O(4)\) manuscripts, called [C3] and [C4] in NOTES. Important differences here are a prescribed comparison coupling at every layer, a variable two-component affine part, complex activities, and retention of the expansion only through fluctuation order two. No positive measure is presumed on the quantum side.

## IV.1 Geometry

Fix a large integer \(M\), so \(1/(2M)=\tau_0\) is small enough for Sections II–III. This choice stays fixed. Use \(L\) for a sufficiently large dyadic blocking factor, **not** the physical circumference. Let \(H\) be a subsequently large terminal parameter, \(\gamma=(\log L)/(2\pi)\), and define, for the layers \(j=N,\ldots,0\),
\[
 H_j=H+j\gamma,\quad r=\lceil(\log H_j)^3\rceil,\quad
 R=r^2,\quad p=(\log H_j)^{P_0},\quad t=p/\sqrt{H_j}.
\]
The exponent \(P_0\) will be sufficiently large for finitely many estimates with fixed powers of \(R\). A prime on a scale means its value at \(j-1\). The layer coupling is denoted by \(b=b_j\), \(g=b^{-1/2}\). Throughout a step,
\[
 H_j/2\le b_j\le2H_j,\qquad |b_{j-1}-b_j|\le C_L .
\]
Thus \(t\asymp gp\), ratios of successive \(g,t,p,R\) tend uniformly to one as \(H\) increases. Constants denoted by \(C_L\) may depend on \(L,M\) and fixed prescriptions, with no dependence on the periods, layer or trajectory length. Constants without \(L\) in bounds used to choose \(L\) are independent of sufficiently large \(L\). Expressions \({\rm poly}(R,p)\) mean fixed polynomials, whose degrees can be fixed independently of \(P_0\). In particular an extra power \(g^\epsilon\) for any fixed \(\epsilon>0\) absorbs such a polynomial. We use this convention only after displaying what needs to be bounded.

The ordinary tori have sides \(m L^j\) in both directions. The quantum input at \(j=N\) has \(M\) times as many time sites. Its first block has widths \(L,ML\), centered on an integer site in space, and can be centered on an integer in time. Subsequent blocks and all ordinary blocks are the square blocks of [C3, §3.1]. Use half-open cells to decide ties. Only the centered **interior** weights occur in the observation. Ties in other auxiliary constructions can use both reflected versions in local identities, as discussed below. We permit \(m\) and \(2m\), and arbitrarily large periods for extracting bulk coefficients. Take \(m\ge C_{\rm adm} R_0\), where \(R_0\) is the terminal value of \(R\). The lower bound ensures ample room at every layer since \(R/R'\le2\). The constant can be increased for any finite list of construction margins.

## IV.2 Local data

Let \(d\) be the forward gradient in the two directions, with Euclidean counting norm. A scalar precision \(K\) will have an edge lift
\[
 Xu=(\sqrt{c_0}\,du,\,\ell_K du),\qquad X^*X=K,
 \tag{IV.1}
\]
with \(c_0>0\) fixed and a real, exponentially localized kernel \(\ell_K\). It acts componentwise on ambient spin fields. For a field \(q\), let \(r_e=|d_e q|\) and \(D(q)=\{e:r_e>t\}\), with positively oriented edges used once. Write \(\ell_s\) for the truncation of \(\ell_K\) to distance \(r\). For \(0<d_0<c_0/16\) and \(R_*>0\) sufficiently large compared with all exponential localization lengths put
\[
 S_t(a)=
 \begin{cases} c_0 a^2/2,&a\le t,\\ d_0 ta,&a>t,\end{cases}
 \quad
 m_e=1_{\{r_f\le t\exp({\rm dist}(e,f)/R_*)\ \text{for all } f\}},
 \quad
 E(q)=\sum_e\big[S_t(r_e)+\tfrac12 m_e|(\ell_s dq)_e|^2\big].
 \tag{IV.2}
\]
The use of a finite truncation here is a convenience. For an active row \(m_e=1\) we have \(|(\ell_s dq)_e|\le Ct\) by the exponential moments. The mask looks only to distance \(R_*\log(2/t)=o(r)\).

A record is a walk joining the sites read by a calculation, allowing a tube of radius \(C R\) about the walk. Its load \(s\ge1\) is an integer bounding, up to fixed constants, one plus its length divided by \(R\). Equivalently one can use a connected chain of \(R\)-boxes. Every mask, test including tests of absence, auxiliary window, and joining path used in the formula is recorded. The complete support includes all these reads and can be padded to the tube. A connected graph for a mask includes the paths between its arguments. We use the following rules, spelling them out since absolute convergence on finite tori alone would not give uniformity in the number of steps.

* Complete supports contain at most \(C R^2 s\) sites and have diameter at most \(C R s\). A walk with additional thickness \(C R\) can be covered with a change of the fixed constant in the load. Joined records cost at most a fixed multiple of the sum of their loads, by concatenating walks with the needed returns.
* At projection an individual old record with its fixed new halos has a new record with \(4s/L\le s'\le C_*(1+s/L)\). The upper bound follows by dividing the old walk into pieces of length \(LR'\) and using \(R/R'\le2\). Retain unused load for the lower bound. Fixed enlargements after projection are in **new** mesh units, with constants independent of large \(L\). This applies to the rectangular first step as well. The constants in the definition of an individual record can be taken fixed throughout, by charging any additional fixed copies to its load.
* A calculation with load \(s<c_*\ell_{\min}/R\) has the bulk formula, where \(\ell_{\min}\) is the shortest period on the present lattice and \(c_*\) is sufficiently small. Compute on lifted paths before folding. A failure to agree with bulk requires a long path, coincidence across a period or a previously long record. Call such calculations winding. Charge a winding record at least \(c_*\ell_{\min}/R\), padding if needed. The lower bound upon projection preserves that charge since \(R/R'\le2\) and the shortest side shrinks by \(L\). This rule applies to scalars as well as functions. One can always decrease \(c_*\) to accommodate the fixed halo enlargements. Purely bulk formulas are also used on \(\mathbb Z^2\) as absolutely summable lists per anchor.
* Spatial symmetry of finite period labels is imposed on their lifts. When elements of a symmetry orbit have different masks, use their common stronger mask and the exact correction below. A finite group of reflections suffices. Assign a translation-covariant anchor to connected terms, for example by distributing a term equally among the possible first positions of its marked factors. This never multiplies its norm by more than the cost of summing terms hitting the anchor. For a single transported old term use the image of its old anchor, including reflected choices with equal shares in case of ties.

Write \(1_X(q)\) for all edges of a recorded graph \(X\) having \(r_e\le t\). A regular function \(f_X\) is \(C^8\) on its open domain \(r_e<4t\) for \(e\in X\). Only \(1_X f_X\) is used in the weight. At anchor \(o\) take the norm \([f_X]_k\) to be the sum of the suprema of its values and rotation derivatives through order \(k\). The order \(a\) tests are the mixed derivatives at zero of
\[
 f_X\left(\left(\exp\left[\sum_{\nu=1}^a \theta_\nu v_{\nu,x}\times\right]q_x\right)_x\right),
 \qquad |v_{\nu,x}|\le t(1+{\rm dist}(x,o))^8 .
\]
On lifted records one may use lifted distances for upper estimates provided coincident positions are given the same actual variation. Put
\[
 \|f\|_{k,A}=\sup_o \sum_{X\ {\rm at}\ o}e^{A s_X}[f_X]_k,\qquad A=64.
 \tag{IV.3}
\]
A label index includes its formula, so repeated graphs are allowed. On a winding term we need only the actual torus estimates. In this norm a finite list of fixed powers of the load is paid by a spare support exponential. Fixed powers of \(R\) from derivative weights are allowed only when absorbed by small parameters.

## IV.3 Form of the density

At anchor \(o\) use \(y_o(x)=q_x-(q_x\cdot q_o)q_o\). A canonical polynomial has degree four or two in the \(y_o\)'s, with contractions by the invariant metric and oriented area form of \(q_o^\perp\). Invariant tensors at these degrees are spanned by those contractions. In the two complex weight directions a rotation-invariant tensor must have equal numbers of each weight, which proves this assertion. Equip the coefficient lists with
\[
 \|P\|_\sigma=\sup_o\sum_{\alpha\ {\rm at}\ o}
               e^{\sigma u_\alpha}(1+u_\alpha)^2 |P_\alpha|,\qquad
 u_\alpha=1+\sum_{\text{slots }x}|x-o|_1 .                  \tag{IV.4}
\]
Use a sufficiently small fixed \(\sigma>0\). Each monomial has a graph with paths to its arguments, together with the needed fixed pads or orbit mates, of load at most \(C(1+u_\alpha/R)\). One may take a full \(CR\) ball for all short paths. Whenever tensor coefficients are regrouped, take norms of actual coefficients in a fixed basis or the sum in a specified expansion. Comparisons use aligned lists, with zero entries for missing terms.

For a function invariant under simultaneous proper rotations, the affine Hessian means the Hessian at a constant spin \(\nu\) on fields
\[
 q_x=\operatorname{Exp}_\nu\!\left(\theta\sum_{\mu=1}^2 U_\mu(x-o)_\mu\right),
 \qquad U_\mu\in\nu^\perp .
 \tag{IV.5}
\]
This test is on the lift and need not be periodic. Use invariance under spatial reflection and time reflection followed by conjugation. Then the quadratic form is \(a_1|U_1|^2+a_2|U_2|^2\) with real \(a_\mu\). In particular both the dot and the oriented mixed terms vanish by spatial reflection. By polarization this tests the full Hessian on affine fields. Normalize quadratic packets individually to affine Hessian zero by subtracting a linear combination of
\[
 B_{\mu,o}=\tfrac14\big(|y_o(o+e_\mu)|^2+|y_o(o-e_\mu)|^2\big).
 \tag{IV.6}
\]
Their affine Hessians are the coordinate unit vectors in this convention. The compensation costs a fixed multiplier in (IV.4) since each coefficient costs at most \(C(1+u)^2\). The compensating total is kept separately. In the rectangular input only, express the vector of affine coefficients in physical block coordinates by multiplying its components by \(M,1/M\), respectively. The compensators there are divided by these factors. The surface density of the rectangular input is \(ML^2\) sites per new site, so this is precisely the change of units for affine tests.

Here is an explicit list convention, also for A. For a symmetry orbit of a degree-two tensor monomial \(M_\alpha\) write \(a_\alpha\) for its affine vector with coefficient one, and store the packet \(c_\alpha(M_\alpha-a_\alpha\cdot B)\) using the monomial's index and its coefficient \(c_\alpha\). In (IV.4) charge \(e^{\sigma u_\alpha}(1+u_\alpha)^2|c_\alpha|\) for that index. One may also charge the accompanying nearest-neighbor entries with their own slot lengths, at most three, which costs at most a constant times this bound. For evaluation use the **same** mask for both pieces with both sets of paths included. Thus the support length of a companion can include the full path of the parent. For any fixed graph price \(D\) and fixed moment \(k\), the cost on that path of the companion is bounded by
\[
       C(1+u_\alpha)^k e^{CD(1+u_\alpha/R)}
                |a_\alpha|\,|c_\alpha|
          \le C_{D,k,\sigma} e^{\sigma u_\alpha}
                   (1+u_\alpha)^2 |c_\alpha|
\]
once \(R\) is large, by \(|a_\alpha|\le C(1+u_\alpha)^2\). When forming a new quadratic list from an uncompensated calculation, collect the ordinary monomial coefficients first, including the images of the old companions, and only then form the new packets and the sum of the extracted affine vectors. In particular a companion is never recharged in (IV.4) as a second long monomial of coefficient \(c_\alpha a_\alpha\). This convention works for differences, including zero entries. All changes between the masks used while collecting terms and the resulting packet masks have the explicit corrections of IV.4.

The representatives used below have density with respect to product area measure
\[
 e^{v|\Lambda|-b E(q)}
 \exp\left(-\sum 1_X
 \left[b P_4+ I_2 + a\cdot B+ f\right]_X\right)\Xi(q).        \tag{IV.7}
\]
This notation denotes separate sums of masked labels. \(P_4\) is quartic and \(I_2\) is compensated quadratic. \(a\cdot B\) is the sum at every site of the two terms of (IV.6), in the specified units. The symbols \(a,v\) are bulk, independent of the period. Error labels except winding ones have zero constant and zero affine Hessian. The bounds to be renewed are
\[
 \|P_4\|_\sigma,\ \|I_2\|_\sigma,\ |a|\le C_L,\qquad
 \|f\|_{8,A}\le g^3 .                                       \tag{IV.8}
\]
The first three bounds will have different constants. The affine coefficient will be controlled by tuning. Before the first quantum block, bulk formulas may depend on \(x\bmod2\), with translation by one acting by conjugation. The real affine coefficients are then the same at both parities. Reflection about any site is a symmetry. After that block all formulas have period one. Spin symmetries required for the regular functions are proper rotations, including the stabilizer rotation by \(\pi\) that negates both tangent coordinates. In particular all odd tangent Taylor degrees at alignment vanish.

The covering factor has exactly the mandatory interpretation of [C3, (3.26)]. Each label has a support \(P_\alpha\), load \(s_\alpha\), a nonempty inventory \(J_\alpha\) of edges with endpoints in that support, and a bounded measurable weight \(k_\alpha\), zero unless \(J_\alpha\subset D(q)\). Set
\[
 \Xi(q)=\sum_{\substack{\Gamma:\ P_\alpha\ {\rm pairwise\ disjoint}\\
                      \bigsqcup_{\alpha\in\Gamma}J_\alpha=D(q)}}
                  \prod_{\alpha\in\Gamma} k_\alpha(q),\qquad
 \|k\|_A=\sup_x\sum_{\alpha:\,x\in P_\alpha} e^{A s_\alpha}
                     \|k_\alpha\|_\infty\le w_j:=e^{-p^{1/4}}. \tag{IV.9}
\]
The empty family has weight one. In particular \(\Xi=1\) when \(D\) is empty. Absolute convergence follows by dropping all compatibility constraints, giving a bound \(e^{|\Lambda|w_j}\). In comparisons take the weighted sum of differences on a common list, also for (IV.3) and (IV.4). One may keep all internal choices as part of each label. A marked difference is obtained by telescoping one factor at a time in a product.

## IV.4 Two bookkeeping estimates

See IVa for a realization of the support conventions, including marks, projection, and the mask identities used in IX.4.

If majorants \(z_\alpha\) obey
\[
 \sup_x\sum_{\alpha:\,x\in P_\alpha}
     z_\alpha e^{(B+2)s_\alpha}\le\epsilon,\qquad
 |P_\alpha|\le C_L R^2 s_\alpha,\qquad C_LR^2\epsilon\le1/4,
 \tag{IV.10}
\]
then connected selections with supports touching by intersection have the corresponding hit bound \(\epsilon\) with price \(e^{B\sum s_\alpha}\). Indeed root at a label containing \(x\), majorize each connected set by trees, and apply (II.2) with \(h_\alpha=s_\alpha\). This also bounds the logarithm of a gas with these exclusions. The assertion remains true when the activity of a connected set is a joint integral bounded by the product of the indicated majorants. One applies the tree estimate to the numbers majorizing the integral. Individual sums with powers of the total load use a further fixed margin. A factor marked by differentiation or subtraction has its own majorant. This follows by using a dummy variable for its position in the positive tree sum, or inflating its majorant to the common bound and using a spare exponential for the number of choices. When certain factors have an extra small price, one may remove that price first in verifying (IV.10), then restore it whenever such a factor is required. A fixed number of uses with any fixed final price is allowed by starting with a larger fixed price and taking \(L\) large enough. For old graph lists this last assertion uses
\[
 e^{B s'-A s}(1+s)^D
 \le e^{B C_*}(1+s)^D e^{-(A-B C_*/L)s}.
 \tag{IV.11}
\]
The number of old anchors whose projected records can hit a fixed site at given \(s\) is at most \(C_L R^2(1+s)^2\). In estimates for a **single** projected regular label at the image of its anchor there are just \(L^2\) anchors, or \(ML^2\) in the first rectangular step. No \(R^2\) loss is needed there.

A mask may be strengthened or a constant or quadratic compensation moved to another graph. The difference of the masked and intended formulas then has the form of a logarithmic correction \(h\) which can be nonzero only if a bad edge belongs to its complete support. Include \(1+(e^h-1)\) in the expansion, and join selected corrections to the covering labels whose supports they hit. In a complete family each nonzero selected correction meets a label supplying a bad edge. Regroup into connected components keeping all old internal exclusion and status tests. Every new component has nonempty inventory. This is an equality by decomposition into connected components. Bounds follow from (IV.10) when the new terms have a small hit norm, using \(|e^h-1|\le |h|e^{|h|}\). If an old gas with only the price \(A\) is projected first, use (IV.11) to get the required spare margin. When a short polynomial or constant is assigned a stronger mask, use the *same* subtraction on both sides of an identity before opening the off-mask difference. This avoids a change on the all-good domain.

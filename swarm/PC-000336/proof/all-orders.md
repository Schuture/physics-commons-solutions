# A layer construction at arbitrary fixed order

**Proved.** This improves [Part I](power-layers.md) and leads to [substantially shorter periods and wider guaranteed windows](shorter.md). Sections 1–4 of Part I are used, including the credit there to M. Krutikov. The new ingredient here is an identity in two scalar polynomial variables. It allows the number of control factors required at each order in the spatial modulation to be bounded **independently of differential order**. In particular it handles noncommuting horizontal differential operators. See the tests with exact matrices and coefficient extractions in [sharp_layers.py](../code/sharp_layers.py) and [the output](../data/sharp_layers.log).

## 1. Statement and preliminary changes in the construction

Fix an integer $M_0\ge1$. Write
$$
 \alpha=\frac1{32M_0},\quad J_0=24/\alpha,\quad H=\rho^\alpha,\quad
 b=\rho^{4+3\alpha},\qquad e=\gamma\rho^2.
$$
Here $J_0$ is **even**, $0<\gamma\le 1$ is fixed as in Part I, $H/2\le h\le H$, and
$\eta=b/h^2\le4\rho^{4+\alpha}$. Use $t,v,w=1+bv$ as in Part I. We have the layer lemma there with these changes.

* Use every odd degree $2r+1$ through $J_0-1$ in (A3) with the same form (A2), degree bounds and $O(e^2)$ bounds. Use degree $J_0$ for both exponentials in (A4), and replace $h^{11}$ there by $h^{J_0+1}$ and $H^{200}$ by the Sobolev space of order $4J_0^2$. Constants and fixed finite objects may depend on $M_0$. Bounds are uniform in all the parameters specified in Part I.
* The unvaried $C_j$ at fixed $t,\rho$ are still independent of $h,v$, even if successive steps have different $h$. The number of sublayers and their relative durations are fixed. Every coefficient used in a physical layer can be taken local in the profile $v$, in the sense of point 1 of [N, Section 3](nonperiodic.md).

Here and below a **grade** is the degree in the formal step variable $z$. In Part I, Sections 2–4, truncate at $J_0$ instead of ten and choose the following corresponding constants. Use prefix words through length $J_0-2$, each coordinate grid $0,\ldots,2J_0$ for control probes and interpolation, and a trigonometric rule through degree $2J_0+4$ with $4J_0+9$ initial equally spaced directions. In (A7) allow an extra $4J_0+4$ derivatives. Symmetrize at every higher odd grade. These changes suffice since every product of $j$ letters has order at most $2j$ and transforms with at most $2j+2$ rotation factors. The proofs there of the fixed path, symmetry, degree bounds (A2), one marked control and cost $O(e^{1-q})$ for $q$ control leaves apply verbatim, with no assertion of uniformity in $J_0$.

We will permit a commutator of length $i$ at any requested grade $j\ge i$ of the same parity. To do this, use the corresponding first variation, multiplied by the formal scalar $z^{j-i}$ in the physical generator. Only even powers of $z$ are used there, so the palindrome still gives an odd logarithm. This costs no extra control. Each slot coefficient is evaluated at $z=h$ at the end. The use of formal even powers will also be checked in Section 4.

## 2. A polynomial identity for both blocks

Write $B,U$ for the lower and upper insertions of Part I, and $H_Y=\operatorname{diag}(Y,-Y)$. For now take arbitrary noncommuting real algebra elements $D,X$ and put $\mathcal A=U_I+B_D$. For every $j\ge0$, use the following $j+1$ expressions, $0\le a\le j$,
$$
             [H_{D^a},\,\operatorname{ad}_{\mathcal A}^{\,2(j-a)} B_X].
                                                                      \tag{LA1}
$$
They linearly generate **separately** all pairs
$$
         B_{\sum_{i=0}^j b_iD^i X D^{j-i}}
             +U_{\sum_{i=0}^{j-1} c_i D^i X D^{j-1-i}},
 \qquad b_i=b_{j-i},\quad c_i=c_{j-1-i}.                             \tag{LA2}
$$
An empty sum is zero. This statement is universal, even if there are identities among the monomials in a particular algebra.

Indeed encode a pair as
$$
        \sum b_i x^{2i}y^{2j-2i}
          +\sum c_i x^{2i+1}y^{2j-1-2i}.
$$
For $\operatorname{ad}^{2r}_{\mathcal A}B_X$ the corresponding expression of degree $2r$ is $(x-y)^{2r}$. Expand the commutator power as the binomial in left and right multiplication. The even terms give the lower block since $\mathcal A^2$ has both entries $D$ on the diagonal. The odd terms give minus the upper block with the same binomial coefficients, because $\mathcal A B_X\mathcal A=U_X$. The remaining bracket in (LA1) adds on both sides a factor $D^a$ by anticommutation, with a minus sign in the lower block and a plus sign in the upper block. Thus the polynomial for (LA1) is
$$
                 -(x^{2a}+y^{2a})(x+y)^{2j-2a}.                      \tag{LA3}
$$
These polynomials form a basis of the symmetric homogeneous polynomials of degree $2j$. There are $j+1$ independent symmetric coefficient positions. In $s=x+y$, $t_0=xy$, the power sum $x^{2a}+y^{2a}$ is a polynomial by the recurrence $p_k=s p_{k-1}-t_0 p_{k-2}$, $p_0=2,p_1=s$. Its coefficient on $t_0^a$ is $2(-1)^a$ by setting $s=0$. This gives triangularity on $s^{2j-2a}t_0^a$, which are independent by their distinct lowest powers of $x$ at $y=1$. This proves (LA2).

In particular let $D=D_0+\beta X$ for a formal scalar $\beta$. Choose all lower coefficients one and all upper coefficients zero, or conversely. The resulting block is the derivative of $D^{j+1}$ in the lower position or of $D^j$ in the upper position. Its column $[\beta^{k-1}]$ divided by $k$ gives the column $[\beta^k]$ of the desired power, for each $k\ge1$. There is no exchange of $D$ and $X$ in this argument. Ordinary powers of $D+tI$ are included by the binomial formula with scalar $t$.

## 3. Implementing (LA1) with few controls

Use $A=A_t$ of (A1)–(A3), and set $P_\beta=P+\beta P(v), Q_\beta=Q+\beta Q(v)$. We work on smooth functions, with the plane splitting of [Part II, Section 1](power-channels.md). In this proof the gradient and rotated-gradient summands exclude constant modes, which can be treated as a third summand. The operators $P(v),Q(v)$ vanish on the complementary summands and have range in their respective summands. All identities below are Lie expressions in actual $A$ and permitted controls. An expression realizing a block need only agree after all its commutators, and includes the zero action on the complementary summands.

**Rotated gradients.** Put $X=Q(v)$, $D=Q_\beta-tI$, and use $\mathcal A=A+\beta B_X$. It is $U_I+B_D$ on this summand. By (A9) and the gradient calculation preceding it, $B_X$ is available at length at most three with at most two controls. In particular (A9) uses the unmodified $A$ and has no $\beta$. The diagonal factor of (LA1) on this summand is given by
$$
         4^{-a}\operatorname{ad}_{\mathcal A}^{\,2a+1}B_I .
$$
This is immediate from $[\mathcal A,B_I]=H_I$ and
$\operatorname{ad}_{\mathcal A}^2 H_{D^l}=4H_{D^{l+1}}$ on that summand. The seed $B_X$ in (LA1) makes the result zero on the complementary summands, since the **completed** expressions for $\mathcal A$ and the diagonal preserve the splitting. Individual controls used inside (A9) need not preserve it.

At column $[\beta^{k-1}]$ there are $k$ copies of $B_X$ including the seed and one $B_I$. Thus the control cost is at most $2k+1$. With the seed length three and the $k-1$ insertions in $\mathcal A$ adding at most two each, the length is at most
$$
                (2a+2)+2(j-a)+3+2(k-1)=2j+3+2k .                   \tag{LA4}
$$
Shorter terms have the same parity. For the column of $Q_\beta^n$ in the lower block use $j\le n-1$, and in the upper block $j\le n$. By (A2), at original degree $2r+1$ these lengths suffice at grade $2r+1+2k$. At degree one the single change $B_X$ is available directly at grade three and cost two.

**Gradients.** Use $X=P(v)$, $D=P_\beta-tI$ and $\mathcal A=A-\beta U_X/t$. Change coordinates on this summand by
$$
                (u,v_1)\longmapsto(-v_1/t,u).
$$
Then $\mathcal A$ has the form $U_I+B_D$, and $-U_X/t$ becomes $B_X$. An original upper block becomes a lower block and vice versa, up to bounded nonzero scalar factors. For $a\ge1$ the transformed expression
$$
                t 4^{1-a}\operatorname{ad}_{\mathcal A}^{\,2a-1} B_I
$$
is $H_{D^a}$, since $B_I$ transforms to $-U_I/t$ and the first bracket gives $H_D/t$. For $a=0$ use $-[A,B_I+t^{-2}U_P]$, which becomes $H_I$ by the identity preceding (A8). The cost of either diagonal prescription before changes of $\mathcal A$ is one, and length at most $2a+2$. As before the seed annihilates all other summands. The control cost for $[\beta^{k-1}]$ is now at most $1+k$ with length at most $2j+3$, since an insertion in $\mathcal A$ still has length one. For an original upper power $P_\beta^n$ one needs $j\le n-1$ and for a lower power $j\le n$. The maximum powers $r+1,r$ from (A2) therefore again fit grade $2r+1+2k$. The degree-one change uses $U_X$ directly.

Hence **all** required columns of (A2) are available with $q\le 2k+1$ control leaves and the two changes in (B6)'s underlying operator at grade three with $q\le2$. All constants in these linear recipes are uniformly bounded for $t$ near two. No projection is used as a control.

## 4. Matching and evaluation

Use the two-parameter matching in Part I, Section 6, with $z$ truncated at $J_0$ and columns through $K_0=26/\alpha$. At column $l$ match increasing odd grades using the preceding construction, one marked control and the free slots. The allowed change in a physical generator is now a polynomial in $\eta$ with coefficients **even polynomials in $z$**, and it is identical in mirrored slots. The coefficients of $\eta^l$ at every even power of $z$ can be kept of order
$$
                      O(e^{1-2l})                                    \tag{LA5}
$$
in every fixed coefficient norm. To see this, the discrepancies from lower columns and from earlier grades of this column are brackets of length at most the current grade, differing by an even integer, as is seen by expanding the slot polynomials before the log calculation of Part I. Every such term of cost $q$ has size $O(e^{q-2l})$ by induction. The desired term for $l=k\ge1$ has the same bound by (LA4), since its coefficient is $O(e^2)$ at $r\ge1$ and the required $q-2k\le1$. For $r=0$, $k=1$ and $q\le2$ suffice. A single marked control realizes the bracket at its length for cost $O(e^{1-q})$ times this bound. Multiply the slot variation by the missing even power of $z$ to achieve the desired leading grade. This proves (LA5). More explicitly, replacing a slot by $z^{2s}$ times a variation simply multiplies the linearized log by that scalar. At fixed column the relevant linearization is always about the unvaried path. Higher powers of the same new variation enter only later columns. The adjustment therefore preserves all earlier equalities.

At $z=h,\eta=b/h^2$, the changes in the actual generators are bounded by finite sums of $O_\gamma(\rho^{2+\alpha l})$. They are $o(e)$ for fixed $\gamma$. Any term beyond the last matched column in the truncated product costs at most $O_\gamma(\rho^{\alpha(K_0+1)})$ apart from its step powers, which include at least one $h$. This is $O(h^{J_0+1})$ since $H/2\le h\le H$. Terms from the **even slot powers** beyond the truncation degree, when the degree-$J_0$ product in physical letters is evaluated, have the same required bound by (LA5) after multiplying by the corresponding powers of $\eta$. The evaluated desired log has uniformly bounded coefficients and differs from $h A^{\rm id}_t$ by $O(h^{J_0+1})$ in the finite calculation, since $h^{2r+1} b^k=h^{2r+1+2k}\eta^k$. Exponentiate as in Part I. Each generator has order at most two, each ideal log term order at most $J_0+2$, and one takes at most $J_0$ factors, so the stated Sobolev bound suffices. All profile operations are differential operations and products with fixed probe functions by (A7) and the fixed slot construction. This proves the asserted layer lemma, including locality.


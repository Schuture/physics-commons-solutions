# Sizes of components in two currents

**Proved.** Write $C=C_{xy}$ for the component of $x$ in two independent currents of sources $xy,\varnothing$, with repetitions allowed. In particular $C_{00}$ uses two vacua. We obtain a related critical exponent, for the exponential rate of the size distribution of $C_{00}$. It is the susceptibility exponent $\gamma$, whereas the [FK size rate](clusters.md) has exponent $\gamma+\beta_{\rm mag}$.

Use max norm, $U_r=r^3g_r$, and in the disordered phase $\beta=\beta_c-t$ use the crossing scale $R=R(t)$, $A=g_R$, $U=U_R\asymp\chi$, $D=|x-y|$, $L=D/R$, as in [curvature.md](curvature.md). Constants below are independent of the marks and sufficiently small $t>0$. Write $P^{xy}$ for the two-current law. For $u\ge1$,
\[
 \begin{split}
  c A e^{-C_1 u}\ \le\ P^{00}(|C_{00}|\ge u U)&\le C_1 A e^{-c u},\\
  c e^{-C_1 u}\ \le\ P^{xy}(|C|\ge u U)&\le C_1 e^{C_1 L-cu}
                          \qquad (D\ge100R).
 \end{split}                                                     \tag{DC1}
\]
In the second line the probability of size at least $c L U$ is bounded below by $c$, with constants reduced if needed. At the critical point for every integer $r\ge1$, and also on the disordered side for $1\le r\le R$,
\[
 P^{00}(|C_{00}|\ge U_r)\asymp
 P^{00}(C_{00}\cap\partial Q_r\ne\varnothing)\asymp g_r.          \tag{DC2}
\]
Consequently
\[
 \begin{split}
 P^{00}_{\beta_c}(|C_{00}|\ge n)&=n^{-p/(3-p)+o(1)},\\
 \zeta_2(\beta_c-t):=-\lim_{n\to\infty}
        \frac{\log P^{00}_{\beta_c-t}(|C_{00}|=n)}n
      &\asymp 1/\chi=t^{\gamma+o(1)} .
 \end{split}                                                      \tag{DC3}
\]
The same rate holds with $\ge n$. These are exponential *orders* on the indicated scales. No claim of convergence of $\zeta_2\chi$ is needed.

The nearby all-orders visit estimate of [A. Zahid, (4.11)–(4.14)](https://hexagonmath.org/pdf/2612.02821v1) on finite graphs has a prefactor $(2k+1)!/2^k$ for the $k$th moment of a weighted size. For two visits see [Aizenman and Duminil-Copin, Proposition A.3](https://arxiv.org/pdf/1912.07973v4) and (F1) here. Equation (DC1) gives factorial growth bounded by $k!C^k$ on the indicated three-dimensional scales. Our proof uses a random set of sites with a conditional FK law at twice the coupling. For the replica identities involved see [F3](finite.md) and [Huang, §§2.1.5 and 12.1](https://hexagonmath.org/pdf/2612.02399v2). We include the details of the domination and all steps needed for (DC1).

## DC1. A comparison including exterior information

Use free boundary on a finite graph. Let $X,X'$ be independent spins with the same ferromagnetic interactions $K$. Call $T=\{j:X_j=X'_j\}$ the selected sites and write $T^c$ for the others. Either color can be used by changing the sign of $X'$. The weight of $T$ is proportional to
\[
                     Z_{2K}(T) Z_{2K}(T^c)
\]
using the fair reference in each induced graph. Given $T$, use the FK law of coupling $2K$ on the selected sites. Use $\mathbb P_*$ for this joint law, with $x\leftrightarrow y$ requiring both sites to be selected, even if they are equal. Then
\[
                    2\mathbb P_*(x\leftrightarrow y)=G_K(x,y).        \tag{DC4}
\]
Indeed the left side is twice the pair for $(X+X')/2$.

There is a coupling in which $C_{xy}$ is contained in the selected FK cluster of $x$ under this conditioning. To check it, condition the doubled spin expansion with insertion $2((X+X')/2)_x((X+X')/2)_y$ on $T$, then use currents for the $2K$ spins of each color. In the selected graph the current has sources $xy$, in the other it is a vacuum. The projected total-count law is exactly that of the original double current. For fixed counts, every component must be monochromatic, the one with the two marks must be selected, and there are $2^{k-1}$ colorings for $k$ components including isolated sites. The insertion, the site factor $2^{-|V|}$ and the doubling of edge strengths give the multiplier $2^{k-|V|+\sum n_e}$. This is exactly the number of allocations to two currents with the given boundaries, by the spanning tree argument of F1. Given $T$ the law of the selected current can now be augmented by independent Bernoulli edges of probabilities $1-e^{-2K_e}$ to the conditioned FK law by the calculation in [BR1](curvature.md). The weight of $T$ in this procedure is tilted by the correct conditional $G_{2K,T}(x,y)$ from (DC4).

For two vacua **without a mark**, every component of the total is independently given one of the two colors with probability $1/2$. Conditional on the colors the two graphs have one vacuum each at $2K$. Thus the overlap spins $X_j X'_j$ have exactly the law of signs assigned independently to the components of the two vacua. Any event asserting existence of a component with an increasing property of its vertex set costs at most twice the corresponding probability under $\mathbb P_*$, by selecting one witnessing component before coloring. When the property includes meeting a prescribed region it is still increasing.

Here is the local comparison for $\mathbb P_*$. In a region $I$ let $S$ be its external vertex boundary. Reveal arbitrarily the selected sites outside $I$ and all FK edges with both endpoints outside $I$. For $P\subset I$ the chance that a selected site of $P$ connects to $S$ is at most
\[
              \frac{2g}{1+g^2}\le 2g,\qquad
 g=\langle\sigma_a\sigma_b\rangle_{K;\,P\to a,\ S\to b},               \tag{DC5}
\]
where both sets are separately wired, with the original coupling. For a singleton $P=\{x\}$ we can instead use $m_K(x\mid S)$.

First we justify the maximal boundary used in this inequality. Force all $S$ to be selected and wire their FK vertices together. This increases the law of the internal selected set and then of the FK edges. To see it, the conditional weight on $B=T\cap I$ is, up to constants independent of $B$, the product of two partition sums.

* The selected partition sum has couplings $2K$ on $B$ and from $B$ to the selected exterior. The latter has vertex identifications from the revealed FK edges. This follows by summing the remaining FK edges, retaining the factors $e^{-2K_e}$ for **all** potential edges with both ends selected. The reference normalization is $2^{-|B|}$ up to constants.
* The other is the ordinary $2K$ partition sum on all unselected sites including the unselected exterior, with internal site normalization $2^{-|I\setminus B|}$.

The log increment of the first factor on adding a site increases with $B$, with more selected boundary sites and with more boundary identifications. Indeed add the site isolated, then integrate its incident bonds with derivatives given by the pairs. Extra vertices may first be inserted isolated, and identifications are limits of infinite strengths, so the comparison follows by Griffiths. The deletion increment in the second factor increases as the unselected set shrinks, by the same argument. Thus the one-site odds are increasing and bounded by those for the stated maximal boundary with unselected exterior removed. Monotone single-site updates give domination. For fixed larger selected set the conditional FK domination is the ordinary one in [fk.md](fk.md). This argument applies also when a specified set inside is made selected and wired.

With the maximal boundary, the law is precisely that obtained from the doubled model on the graph with $S$ contracted to $b$, requiring $b$ selected. Factors independent of internal selection cancel. The probability for $x$ to connect to $b$ is therefore $G_K(x,b)$ by (DC4) and $\mathbb P_*(b\in T)=1/2$. For a whole set $P$ also make it selected and wired. In the separately contracted graph the probability of both $a,b$ selected is $(1+g^2)/4$, by independence of the replicas. The connection probability given this selection is (DC5). This proves the comparison. It does not use positive association of uncolored double currents.

## DC2. Number of cells and mass inside a given set of cells

Use the $R$-cubes of [clusters.md](clusters.md). For a component $C$ let $n(C)$ count the cubes it meets. For any given cube $B_0$,
\[
 \begin{aligned}
 P^{00}(\exists C\text{ meeting }B_0:\ n(C)\ge l)&\le C_2 e^{-cl},\\
 G(x,y)P^{xy}(n(C_{xy})\ge l)&\le C_2 A e^{-cl}\qquad(D\ge100R).
 \end{aligned}                                                     \tag{DC6}
\]
Indeed use the connected-set enumeration of (T5) under $\mathbb P_*$. Each large cell at side $mR$ away from the marks requires a crossing to radius $5mR$, except when the total number of large cells is bounded. With the open cube as $I$ the conditional cost, even given the exterior, is at most $C m^{1-p_-}$ by (DC5) and the proof of (T2) for the separately wired pair. The enlarged regions can be chosen disjoint for a fixed positive fraction of cells and $m$ can then be chosen sufficiently large for the entropy bound exactly as in T2. In the marked case also require disjoint arms from the marks to distance $\lfloor R/4\rfloor$, each with conditional cost $C\sqrt A$ by the singleton bound and (A2). Drop the bounded number of large-cell tests interfering with these arms. Apply the couplings and (DC4). As in (BR4) one can keep the whole argument in free boxes containing the small cubes about the marks. Missing sites at the outer boundary only decrease the wired upper bounds. For all these assertions the infinite-volume passage at fixed marks follows by (F7), as detailed after (BR4). Existence events at a given $B_0$ use at most $R^3$ possible initial sites.

Next let $B$ be a union of $j$ partition cubes and $p_i=s\,1_B(i)/U$ for small fixed $s>0$, with $P_0$ the diagonal matrix with entries $p_i$. For this paragraph $p_i$ denotes a weight, unrelated to the exponent. Put $Q=\sqrt{P_0}G\sqrt{P_0}$. We have
\[
             \|Q\|\le C s\le1/2,\qquad \operatorname{tr}Q^2\le C s^2 j .
\]
Use the row sum $\chi\le C U$, and $\sum_z G(x,z)^2\le C U A$ by (A1+) at distances up to $R$ and $G\le C A$ thereafter. These estimates hold as upper bounds in free subgraphs. By the Wick bound in each layer,
\[
 \Psi(p)=\mathbb E\exp\Big(\sum_i p_i X_i X_i'\Big)
      \le \det(1-Q^2)^{-1/2}\le e^{C j}.                           \tag{DC7}
\]
For the first inequality expand with nonnegative weights and replace each spin system by an independent centered Gaussian with the same covariance. Conditioning on one vector then diagonalizing gives the determinant. By the sign identity this expectation is the mean of the product over all vacuum components of $\cosh(\sum_{i\in C}p_i)$. Thus
\[
 P^{00}(\exists C:\ |C\cap B|\ge u U)\le 2e^{C j-su}.                 \tag{DC8}
\]

For marked components we retain the endpoint prefactor. Applying (F3) after reversing the sign in one replica, with the tilt in (DC7), gives
\[
 G(x,y)\mathbb E^{xy}\!\left[e^{\sum_{i\in C}p_i}\Psi_{F-C}(p)\right]
       =\Psi(p)\langle X_x(X_y+X'_y)\rangle_{p},                      \tag{DC9}
\]
where $\langle\cdot\rangle_p$ has ferromagnetic vertical couplings $p_i$ between the layers. Indeed $X_i X_i'=1-(X_i-X_i')^2/2$, so the factor on the marked component is exactly the exponential displayed. By Griffiths $\Psi_{F-C}\ge1$. The pair sum on the right is bounded entrywise by
\[
          G+G P_0 G+G P_0 G P_0 G+\cdots .
\]
Apply (S3) of [strict.md](strict.md) taking the entire other layer as deletion set. The factor before the first vertical edge is bounded by the original $G$, and the remaining factor summed over the two targets gives the same pair sum with the two replicas exchanged. Iterate, using $\|Q\|<1$. For $D\ge100R$ the first term is $O(A)$, and the rest have sum at most
$\|\sqrt{P_0}G(x,\cdot)\|_2\|\sqrt{P_0}G(y,\cdot)\|_2/(1-\|Q\|)\le C A$
by the bubble bound above. Thus the left probability in (DC8), now for $C_{xy}$ in the marked law and multiplied by $G(x,y)$, is at most $C A e^{C j-su}$.

## DC3. Exponential upper bounds

With $L_*(C)=n(C)+|C|/U$, (DC6) and (DC8) give
\[
   P^{00}(\exists C\text{ meeting }B_0:\ L_*(C)\ge u)\le C_3 e^{-cu}.
                                                                    \tag{DC10}
\]
Use (DC6) for $n(C)\ge\kappa u$. Otherwise sum (DC8) at $u/2$ over at most $6^{2j}$ connected sets of $j<\kappa u$ cells containing $B_0$, choosing $\kappa$ sufficiently small. The same proof for $C_{xy}$ with $D\ge100R$ gives a bound $C A e^{-cu}$ after multiplication by $G(x,y)$. Since $G(x,y)\ge c A e^{-C L}$ by (N10), this proves the marked upper bound in (DC1).

For a specified site rather than a specified cell, use translation invariance and count as in T4. In a deterministic cube $B'$ of side $O(wR)$, for $w\ge1$,
\[
 E^{00}\left(\sum_C |C\cap B'|^2\right)^2
 \le \mathbb E\left(\sum_{i\in B'}X_i X_i'\right)^4
 \le C w^6 U^4.
\]
Use conditional Jensen with the component signs, then square the four-spin Wick bound term by term using $(a+b+c)^2\le3(a^2+b^2+c^2)$ and sum by the bubble bound. Average the rooted event over the $R^3$ sites of $B_0$. On $w\le L_*(C)<2w$, $w=2^k u$, a component meeting $B_0$ is contained in such a $B'$, and if its size is at least $uU$, count its contribution by $|C|^2/(uU)$. By Cauchy–Schwarz with (DC10) this costs at most $C w^3 A e^{-cw}/u$ in the average. Summing proves the first upper bound.

## DC4. Exponential lower bounds by changing the sources at a distant visit

For $w,z$ arbitrary the following lower estimate complements the upper bound in (F1),
\[
 G(x,y)P^{xy}(z,w\in C_{xy})\ge
                      G(y,z)G(x,w)G(w,z).                            \tag{DC11}
\]
Indeed switching at $z$ leaves the two source sets $xz,yz$. The mass is $G(x,z)G(y,z)$ times the probability that $w$ reaches $z$ in that law. The miss probability is at most the miss probability for $xz,\varnothing$. To see it, expose the component of $w$ on a miss in the latter experiment. It misses $x,z$. To change the second sources to $yz$ multiply the exterior weight by $G_{-C_w}(y,z)\le G(y,z)$, also giving zero if $y$ is in $C_w$. The new configurations on a miss likewise exclude $y$. Normalize and apply (F1). This argument covers $x=y$ as well.

Let $H=|C_{xy}|$ and put $b=1$ for $D\ge100R$, $b=A$ for $x=y$ (then $L=0$). From the upper bounds,
\[
                 \mathbb E^{xy} H^4\le C b(1+L)^4 U^4 .
\]
For the vacuum part below $U$ use $\mathbb E^{00}H=\sum_z G(0,z)^2\le C A U$. For $D\ge100R$ integrate the minimum of one and the exponential upper bound. Since $\mathbb E^{xy}H\ge c L U$ in the marked case by (BR2), this proves the fixed positive probability asserted at size $c L U$ by Cauchy–Schwarz.

It now suffices for either lower tail to treat $u\ge c_0 L$, for a sufficiently small constant $c_0>0$. Choose $k=\lceil M u\rceil$ with $M$ a large fixed constant. Let $B$ be a cube of side $R$ with centre $x+3kR e_1$, so that all its sites are between $kR$ and $5kR$ from both marks. Put $Z=|C_{xy}\cap B|$. Then
\[
 \begin{split}
 \mathbb E^{xy}Z
    &=\sum_{z\in B}G(x,z)G(y,z)/G(x,y)\ge c b U e^{-C k},\\
 \mathbb E^{xy}(HZ)&\ge c k U\,\mathbb E^{xy} Z .
 \end{split}
\]
Use (N10), (I2) for the ordinary pair comparison, and $G(x,y)\le C A$ for far marks, or $G(x,x)=1$. For the last inequality sum (DC11) in $w$ and use (BR2) with endpoints $x,z$ for each $z$. The constants in that estimate are independent of $M$. Taking $M$ large enough, at least half of the second lower bound comes from $H\ge uU$. There $HZ\le H^2$. Cauchy–Schwarz and the fourth moment estimate give probability at least
$c b k^2(1+L)^{-4} e^{-Ck}$, sufficient for (DC1).

## DC5. All shorter scales

At criticality, or for $r\le R$ on the disordered side, (F7) gives the radius upper bound in (DC2) and $\sum_{Q_r}G(0,z)^2\le C r^3 g_r^2$ gives the size upper bound inside the cube. For the lower bounds let $Z$ be the number of visited sites at distances $r$ to $2r$. Then
\[
        \mathbb E Z\ge c U_r g_r,\qquad
        \mathbb E Z^2\le C U_r^2 g_r
\]
by (F1), (A1+) and the uniform comparison up to $2R$ of [field.md, I2](field.md). In the second estimate sum the middle row over the shell at cost $C U_r$. The event $Z>0$ has probability at most $C g_r$ by (F7). Thus after dropping $Z<c_1U_r$ the first moment retains at least half its lower bound for sufficiently small $c_1$. Cauchy–Schwarz gives the lower radius bound and a size bound at $c_1U_r$. Use the latter at $m r$ for a fixed large integer $m$ such that $c_1 U_{mr}\ge U_r$, possible by (A1+). This applies if $mr\le R$ or at criticality. For $r\le R<mr$ use (DC1) at a sufficiently large constant $u$, since $g_r\asymp_m A$ and $U_r\asymp_m U$. This proves (DC2). To get the first line of (DC3), bracket any large $n$ by successive $U_r$ at the first crossing, whose ratio is bounded, and use $U_r=r^{3-p+o(1)}$.

## DC6. The limit at fixed temperature

For a finite connected set $S$, let $W(S)$ be the unnormalized weight of two vacua on the induced graph whose union connects the entire set. The probability of $S$ being one whole component is
\[
                   a(S)=W(S)\lim_F \big[ Z_{F-S}/Z_F\big]^2
\]
in increasing free boxes, with fair-spin normalization. This formula follows by the vacant cut and the limit exists as in BR1. Both factors are positive when $\beta>0$ by using even counts on a spanning tree and bounding the cost of removing the finitely many incident bonds. If $S,T$ are disjoint with an edge between them, then
\[
                a(S\cup T)\ge (\cosh\beta-1)a(S)a(T).              \tag{DC12}
\]
Keep any positive even count in the first current on that one edge and zero on every other cross edge in either current. The inequality for the exterior factors $Z_{F-S-T}Z_F\ge Z_{F-S}Z_{F-T}$ follows by increasing increments of $\log Z$ on adding sites, as in DC1.

Let $a_n=\sum_{[S]:\,|S|=n} a(S)$, one representative per translation class of connected sets. Thus $n a_n=P^{00}(|C_{00}|=n)$ since there are $n$ translates containing zero. Glue the lexicographically last point of $S$ to the lexicographically first point of $T$ by a positive first-coordinate unit step, translating $T$. The resulting classes distinguish every ordered pair of classes at prescribed sizes $n,m$, since the first $n$ points in lexicographic order recover the first set. Thus $(\cosh\beta-1)a_n$ is supermultiplicative. Dividing into blocks of fixed length with a bounded remainder shows convergence of its normalized log to the supremum, finite by positivity and the probability bound. Equation (DC1) implies a strictly negative limit. Summing the resulting upper bound by a geometric series gives the same rate for the tail. Applying (DC1) in both directions for fixed $t$ and then letting $t\downarrow0$ proves (DC3).

**Computer-assisted (certified for small graphs).** [overlap.py](tests/overlap.py), [output](tests/overlap.txt), checks the conditional comparison including exterior configurations, marked inclusion tests, switching at a distant visit, the squared mass identity and gluing by rational summation. **Numerical.** [replicas.py](tests/replicas.py), [output](tests/replicas.txt), checks (DC9), the resolvent and further two-layer comparisons. See also the [conditional estimate](replicas.md).


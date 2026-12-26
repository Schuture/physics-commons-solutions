# PC-003630. Disconnected sectors of quantum dimer models with longer loop flips

**Partial result.** The square and honeycomb counts are exact in the sectors below. On triangular tori, [Xu's connectivity results](https://arxiv.org/abs/2612.02204) and the sector and cycle checks in Section 5 give bounded counts at cutoffs 4 and 6 on large tori. On $L\times L$ triangular tori with even $L\ge4$, each parity sector is connected from cutoff 8. On cubic tori we construct isolated states. At zero winding their number is at least $\exp[(\ln 2)L^2/3-O(L)]$ for plaquette moves on all even sizes $L\ge4$, and at least $\binom{L/2}{L/4}^2$ through cutoff 10 for $4\mid L$. These bounds leave the cubic growth law undetermined.

## 1. Definitions and winding conventions

A close-packed covering is a perfect matching $M$. Consider **all** simple cycles of alternating occupied and empty edges of length at most $\ell$, where $\ell$ is even. A move interchanges the two sets of edges. We count connected components $N_\ell(L;\mathbf W)$ of the graph **induced by one winding sector**. Every intermediate matching must be in that sector. We consider nonempty sectors, without identifying matchings related by symmetry. Increasing $\ell$ can only decrease or preserve the count. Lengths here are numbers of edges, so $\mathcal D_3$ of [Hartarsky, Lichev and Toninelli](https://arxiv.org/abs/2304.10930) corresponds to $\ell=6$.

On bipartite lattices orient dimers from black to white and count positive minus negative crossings of each coordinate cut. A cut $x=c\to c+1$ includes the periodic wrap for $c=L_x-1$. Parallel cuts give the same flux because intervening slabs are color-balanced. On a flipped cycle traversed along its occupied edges from black to white, the old oriented dimers minus the new ones form the directed cycle. The change in winding is therefore minus its homology vector, the displacement of a lift divided componentwise by the periods. Only zero-homology cycles contribute to the induced graph, even when $\ell$ is comparable to $L$.

- **Square.** On $T_{L_x,L_y}$ both sides are even and at least 4. Black sites have $x+y$ even. The two fluxes obey $|W_x|/L_y+|W_y|/L_x\le1/2$ by summing signed dimers over all cuts. On $L\times L$ write $w_i=W_i/L$.
- **Honeycomb.** On $H_{L,L}$, $L\ge2$, the $L^2$ cells have a black site $A(x,y)$ and white site $B(x,y)$. The neighbors of $A(x,y)$ are $B(x,y),B(x-1,y),B(x,y-1)$ by edges $e_0,e_1,e_2$. The respective dimer counts are $k_iL$. Indeed $k_1=-W_x$, $k_2=-W_y$ by summing over cuts, and $k_0=L-k_1-k_2$. The densities are $p_i=k_i/L$.
- **Triangular.** Use even sides $L_x,L_y\ge4$ and bond vectors $(1,0),(0,1),(1,-1)$ in a unit basis with angle $60^\circ$. On this non-bipartite lattice use the two parities $s=(w_x,w_y)\in\mathbb Z_2^2$ of dimer crossings at $x=L_x-1\to0$ and $y=L_y-1\to0$, counting diagonal edges at each cut they cross. The change on a flip is the cycle homology mod 2. There is no continuous winding density in this convention.
- **Cubic.** On $\mathbb T_L^3$ take even $L\ge4$ and black sites with $x+y+z$ even. Each cut has area $L^2$, and $\sum_i|W_i|\le L^2/2$. Distinguish the question's $W_i/L$ from the area density $w_i=W_i/L^2$. Fixed $W_i/L$ gives $w_i=O(1/L)$. Section 6 treats both normalizations in the stated sectors.

We use $H_2(p)=-p\ln p-(1-p)\ln(1-p)$ in nats. Fixed densities are understood along sizes satisfying the indicated integrality conditions.

## 2. Summary of results

The square and honeycomb rows refer to equal sides $L$. The triangular vectors list sectors in the order $(0,0),(0,1),(1,0),(1,1)$. On triangular tori with both sides even and at least 32, [Xu's Theorem 11.1(a)](https://arxiv.org/pdf/2612.02204v4#page=46) and Section 5.1 give one non-frozen component per sector at 4 and 6, plus 12, 4 or 0 isolated states **in total** according as both, one or neither side is divisible by 4.

| Lattice and sector | Cutoff $\ell$ | $N_\ell$ or lower bound | Basis |
|---|---|---|---|
| Square, $\lvert W_x\rvert+\lvert W_y\rvert<L/2$ | $\ge4$ | $1$ | Section 3.1 |
| Square, $\lvert W_x\rvert+\lvert W_y\rvert=L/2$ | $\ge4$ | $\binom{L/2}{\lvert W_y\rvert}$ | Section 3.2 |
| Honeycomb, all $k_i>0$ | $\ge6$ | $1$ | Section 4.1 |
| Honeycomb, $(0,k,L-k)$ up to permutation | $\ge6$ | $\binom{L}{k}$ | Section 4.2 |
| Triangular $L\times L$, even $L\ge32$ | $4,6$ | $(13,1,1,1)$ if $8\mid L$, $(1,5,5,5)$ if $L\equiv4\pmod8$, $(1,1,1,1)$ otherwise | [Xu v4, Theorem 11.1(a)](https://arxiv.org/pdf/2612.02204v4#page=46) and Section 5.1 |
| Triangular, both sides at least 9 or equal even sides $L\ge4$ | $\ge8$ | $1$ per sector | [Xu, Proposition 3.9](https://arxiv.org/pdf/2612.02204v4#page=14) and Sections 5.2–5.3 for $L=4,6,8$ |
| Cubic, $(W_x,0,0)$, $s$ lines, $\lvert W_x\rvert\le s/2$ | $4$ | $\ge\binom{s}{s/2+W_x}$. For $6\mid L$ this is $\binom{L^2/3}{L^2/6+W_x}$. The patches have $s=L(L-a)/3$ with $a=4,8$. For large even $L$ at fixed $\lvert w_x\rvert<1/6$, $\ln N_4\ge (L^2/3)H_2(p)-O(L)$, $p=1/2+3w_x$ | Section 6.1 |
| Cubic, $\mathbf W=\mathbf0$, $4\mid L$ | $4,6,8,10$ | $\ge\binom{L/2}{L/4}^2\sim4\cdot2^L/(\pi L)$ | Section 6.2, also gives the allowed nonzero windings |

Thus on the square and honeycomb tori, fixed densities in the relative interior of a boundary side give exponential growth in $L$ for **every** such cutoff. Corners and strict interior sectors have one component. On the triangular torus the frozen states change the count by a bounded amount until the eight-edge moves are included. In three dimensions the plaquette lower bound at zero winding is exponential in area. The weaker lower bound through cutoff 10 is exponential in length on $4\mid L$. For $L\equiv2\pmod4$ the latter construction gives this scale in $(\pm L/2,\pm L/2,0)$, without giving zero flux there.

---

## 3. Theorem 1. Square torus

Let $L_x,L_y\ge4$ be even. In every nonempty sector with $|W_x|/L_y+|W_y|/L_x<1/2$, $N_\ell^{\rm sq}=1$ for all even $\ell\ge4$. For $L_x=L_y=L$ and $|W_x|+|W_y|=L/2$,
$$
 N_\ell^{\rm sq}(L;W_x,W_y)=\binom{L/2}{k},\qquad k=|W_y|.
$$
At fixed $p=2|W_y|/L\in(0,1)$ this is asymptotic to $\exp[(L/2)H_2(p)]/\sqrt{\pi p(1-p)L}$ by Stirling's formula. At each corner there is one matching.

### 3.1 Strict interior

Define a height $h_M$ on the faces $f(x,y)=[x,x+1]\times[y,y+1]$ of the planar lift. For a step between adjacent faces with the black vertex of the crossed edge on the left, add $3$ for a dimer and $-1$ for an empty edge. Reverse the sign for the opposite step. The curl around each primal vertex vanishes because $3+3(-1)=0$.

For an eastward period the empty-edge baseline alternates in sign and sums to zero. A vertical dimer with black endpoint below the edge midpoint changes this baseline by $-4$ and one with black endpoint above by $+4$. The northward calculation uses $+4$ for a right-pointing dimer and $-4$ for a left-pointing one. Thus
$$
 \Delta_E h_M=-4W_y,\qquad \Delta_N h_M=4W_x .
$$

Every integer winding pair in the strict interior occurs. Put $a=-4W_y/L_x$, $b=4W_x/L_y$ and consider
$$
 F(x,y)=ax+by+(|a|-1)((x+y)\bmod 2).
$$
Take the integer height of a horizontal columnar matching as reference. At each face round $F$ down to the largest integer congruent mod 4 to the reference height there. This preserves the desired periods, which are multiples of 4. From an even face, horizontal differences of $F$ lie in $[-1,3]$ and vertical differences in $[-3,1]$, since $|a|+|b|<2$. Rounding changes each difference by strictly less than 4. Its prescribed residue leaves only the two endpoints of the respective interval as possibilities. These are precisely the edge rules above, and zero curl gives exactly one dimer incident on each vertex.

For two different matchings $M_1,M_2$ in the same sector the difference $d=h_{M_1}-h_{M_2}$ is periodic. Normalize it to have minimum zero. All values are multiples of 4, since each difference of increments is $0$ or $\pm4$. Let $m=\max d\ge4$ and $T=\{f:d(f)=m\}$. Across a step from $T$ to its complement the pair of height increments must be $(-1,3)$ or $(-3,1)$, according to the side of the black vertex. In either case the first height decreases.

Within $T$ direct each dual edge in the direction of increasing $h_{M_1}$, using the local increments. A sink has all four outgoing height increments negative, including those towards faces outside $T$. The two edges crossed with black on the left are empty and the other two are occupied. Flipping this plaquette lowers $d$ there by 4 and leaves the other differences unchanged.

It remains to exclude a directed cycle in $T$. Color $f(x,y)$ by $x+y\bmod2$. On color 0 a positive horizontal step has height increment 3 and a positive vertical one has increment 1, where positive means increasing height. On color 1 these increments are interchanged. Write $a_0,b_0$ for the numbers of horizontal and vertical steps from color 0, and $a_1,b_1$ for the numbers of vertical and horizontal steps from color 1. A cycle alternates colors, so $a_0+b_0=a_1+b_1$ and
$$
 \Delta h=3a_0+b_0+3a_1+b_1
   =2(a_0+b_1)+4a_1=2(a_1+b_0)+4a_0 .
$$
For homology $(p,q)$ this is at least $2D$, where $D=\max(|p|L_x,|q|L_y)$, since $a_0+b_1$ counts all horizontal steps and $a_1+b_0$ all vertical steps. Positive height gain forces $D>0$ by the period identities. But those identities also give
$$
 \Delta h=4(qW_x-pW_y)\le4D\left(\frac{|W_x|}{L_y}+\frac{|W_y|}{L_x}\right)<2D.
$$
Thus a sink exists. Each such flip decreases the nonnegative sum $\sum_f d(f)$ by 4. At termination the heights agree up to a constant and determine the same matching. $\square$

### 3.2 Boundary for equal sides

Reflect the axes so that $W_x,W_y\ge0$. Write $N_{\pm\hat x},N_{\pm\hat y}$ for the numbers of oriented dimers in the four directions. Summing over all $L$ cuts gives $L W_i=N_{+\hat i}-N_{-\hat i}$ for $i=x,y$. Since there are $L^2/2$ dimers, $W_x+W_y=L/2$ forces every one to point in $+x$ or $+y$.

The allowed edges form $L/2$ disjoint zigzag strips
$$
 S_j=\{(x,y):x+y\in\{2j,2j+1\}\pmod L\},\qquad 0\le j<L/2 .
$$
Each is one cycle of length $2L$ since two successive steps along it advance by $(1,-1)$ up to sign. Its two matchings give flux $(1,0)$ or $(0,1)$. Choose $k$ strips of the second kind.

On a sector-preserving alternating cycle traversed as in Section 1, the total change in $x+y$ is zero. Each dimer gives $+1$ and every empty edge must therefore give $-1$. Thus the cycle stays in one strip. Its only possible simple cycle has homology $\pm(1,-1)$, a contradiction. Every counted matching is isolated for all cutoffs. $\square$

## 4. Theorem 2. Honeycomb torus

Let $L\ge2$ and $k_0+k_1+k_2=L$ as in Section 1. For all even $\ell\ge6$ the count is 1 in a nonempty sector with all $k_i>0$. For $(0,k,L-k)$ up to permutation,
$$
 N_\ell^{\rm hc}=\binom{L}{k}.
$$
At fixed $p=k/L\in(0,1)$ this is asymptotic to $\exp[LH_2(p)]/\sqrt{2\pi p(1-p)L}$. At the corners it is 1.

To see that the stated sectors occur, use the residue $r=k_2x-k_1y\bmod L$ at each cell, represented in $[0,L)$. Send $A$ along $e_2,e_1,e_0$ on the intervals $[0,k_2),[k_2,k_1+k_2),[k_1+k_2,L)$, respectively. The target residues lie in $[k_1,k_1+k_2),[0,k_1),[k_1+k_2,L)$, respectively. Each translation is injective and the images are disjoint. For $d=\gcd(k_1,k_2,L)$, the residues attained are the multiples of $d$, each with $Ld$ preimages. The endpoints are multiples of $d$, giving exactly $Lk_i$ dimers of type $i$.

### 4.1 Strict interior

Label the lifted hexagon $H(x,y)$ by its cyclically ordered vertices
$$
 A(x,y), B(x,y), A(x,y+1), B(x-1,y+1), A(x-1,y+1), B(x-1,y).
$$
Define positive dual directions $v_0=(1,-1), v_1=(0,1), v_2=(-1,0)$. From $H(x,y)$ these cross edges $e_0$ at $(x,y)$, $e_1$ at $(x,y+1)$ and $e_2$ at $(x-1,y+1)$, respectively. On a $+v_i$ step add 2 to $h_M$ for a dimer and $-1$ for an empty edge, with opposite increments on reversal. Each elementary dual triangle encircles one primal vertex and has curl $\pm(2-1-1)=0$.

The $L$ parallel loops in direction $v_i$ have equal height periods by zero curl. Together they cross each edge of type $i$ once. Hence each of these loops crosses $k_i$ dimers and
$$
 \Delta h_M(L v_i)=3k_i-L=L(3p_i-1),\qquad p_i=k_i/L .
$$
Since $\sum_i v_i=0$ and $\sum_i(3p_i-1)=0$, there is a linear function $\lambda$ with $\lambda(v_i)=3p_i-1$. The tilted height $\tilde h_M=h_M-\lambda$ is periodic. Its increments in direction $+v_i$ are $3(1-p_i)$ for a dimer and $-3p_i$ otherwise. Because $0<p_i<1$ in the interior, tilting preserves the sign of every increment.

For two distinct matchings of the same sector, again normalize $d=h_{M_1}-h_{M_2}$ to have minimum zero. It is periodic with values in $3\mathbb Z$. Among faces with maximal $d$, choose one maximizing $\tilde h_{M_1}$. Towards another maximizer of $d$, the first tilted height must decrease strictly, so $h_{M_1}$ decreases too. Towards any other neighbor the difference drops by 3, forcing the first height increment to be $-1$ or $-2$. Consequently the three positive-direction edges are empty and the other three occupied. Flipping the hexagon lowers $d$ there by 3, with all differences remaining nonnegative. Repeating decreases $\sum_f d(f)$ to zero, giving connectivity. $\square$

### 4.2 Boundary

By rotation take $k_1=0$, $k_2=k$, $k_0=L-k$. Every dimer preserves $x$. Each of the $L$ columns is a cycle of length $2L$, matched entirely by $e_0$ or entirely by $e_2$, giving $\binom{L}{k}$ choices. On an alternating cycle, dimers traversed from $A$ to $B$ have $\Delta x=0$ and empty edges traversed from $B$ to $A$ have $\Delta x=0$ or $+1$. A zero-homology cycle would have to stay in one column, whose only simple cycle has nonzero homology $(0,\pm1)$. This proves isolation at every cutoff. $\square$

---

## 5. Triangular torus $T^{\triangle}_{L_x,L_y}$

### 5.1 Theorem 3. Period-four states and the large-torus count

**Prior results.** The lattice vectors and crossing parities of [Yuanda Xu, arXiv:2612.02204v4, Sections 2.1 and 2.3](https://arxiv.org/pdf/2612.02204v4#page=8) agree with Section 1. Two results of this preprint determine the large-size behavior.

- [Version 1](https://arxiv.org/pdf/2612.02204v1#page=5), first posted 1 December 2026, Theorem A1(a), gives the component classification for sufficiently large even-area tori of bounded aspect ratio. [Version 4](https://arxiv.org/pdf/2612.02204v4#page=46), 17 December 2026, Theorem 11.1(a), gives it for **both sides at least 32**, with no aspect-ratio restriction. Under lozenge flips each parity sector has one non-frozen component. All other components are individual period-four frozen matchings. Their **total over the four sectors** is 12 if both sides are divisible by 4, 4 if one is divisible by 4 and the other is $2\pmod 4$, and 0 otherwise.
- Proposition 3.9 in [v1](https://arxiv.org/pdf/2612.02204v1#page=18) and [v4](https://arxiv.org/pdf/2612.02204v4#page=14) gives nonemptiness and connectivity of every sector on even-area tori with sides at least 9 and 8 in either order, in particular if both are at least 9. Its Kenyon–Rémila moves are lozenges, side-two triangles and butterflies of lengths 4, 6 and 8. They are included in the present move set at cutoff 8. Hence $N_\ell^\triangle=1$ there for every even $\ell\ge8$.

Write $f_s$ for the number of these frozen matchings in sector $s$. Below we compute $f_s$ in our cut convention and check that **every** sector-preserving alternating 4- or 6-cycle is absent from these states. Thus, for $\min(L_x,L_y)\ge32$,
$$
 N_4^\triangle(s)=N_6^\triangle(s)=1+f_s .
$$
The lozenge component stays connected when six-cycles are added. Such cycles cannot join a frozen state to that component or to another frozen state. We check this directly for the full six-edge move set below.

For even $L\times L$ with $L\ge32$ this gives the following **component counts**, in the displayed sector order.

| $L\bmod 8$ | $N_4=N_6$ in $(0,0)$ | $(0,1)$ | $(1,0)$ | $(1,1)$ | $N_8$ in each sector |
|---|---:|---:|---:|---:|---:|
| $0$ | 13 | 1 | 1 | 1 | 1 |
| $4$ | 1 | 5 | 5 | 5 | 1 |
| $2,6$ | 1 | 1 | 1 | 1 | 1 |

Thus at 4 and 6 the counts are $O(1)$ and can oscillate with $L$. At cutoff 8, Proposition 3.9 applies for even $L\ge10$. Sections 5.2–5.3 deal with the smaller even square sizes.

#### Locating the frozen states

For the base orientation place the following four dimers with translates by $(2,0)$ and $(0,4)$, extending periodically in the plane before projection to the torus.
$$
 ((0,0),(0,1)),\quad ((0,2),(1,1)),\quad
 ((0,3),(-1,4)),\quad ((1,2),(1,3)).
$$
Equivalently the partner of $v=(x,y)$ is $v+D_q$, where $q=y-2x\bmod4$ and
$$
 (D_0,D_1,D_2,D_3)=((0,1),(0,-1),(1,-1),(-1,1)).
$$
This rule pairs $0$ with $1$ and $2$ with $3$ and is an involution. All four vectors are distinct, so the periods are exactly the kernel of $q$. Rotate by $R(x,y)=(-y,x+y)$, a $60^\circ$ rotation, to get the other orientations. For $r=0,1,2$ the rotated residue is $q\circ R^{-r}$, with partner directions $R^rD_q$. Each has four translates, obtained by shifting the residue by a constant. They are distinct across orientations because each omits a different bond direction. The three period lattices agree with [Xu v4, Appendix D.1](https://arxiv.org/pdf/2612.02204v4#page=124).

The following table gives the two **unsigned cut counts before reduction mod 2**, for any translate of a fitting orientation.

| $r$ | residue mod 4 | fit condition | across $x$ | across $y$ |
|---|---|---|---:|---:|
| 0 | $y-2x$ | $2\mid L_x,\ 4\mid L_y$ | $L_y/4$ | $L_x/2$ |
| 1 | $x+2y$ | $4\mid L_x,\ 2\mid L_y$ | $L_y/2$ | $L_x/4$ |
| 2 | $y-x$ | $4\mid L_x,\ 4\mid L_y$ | $L_y/4$ | $L_x/4$ |

For a fit, the residue must have both axial torus periods. To count a cut, take the sites on the starting side whose partner displacement has positive component in the cut direction. For $r=0$ these residues are $2$ for $x$ and $0,3$ for $y$. For $r=1$ they are $1,2$ and $0$, respectively, and for $r=2$ they are $1$ and $2$. Along the cut the residue either runs through all four values or alternates between two values of the same parity. This gives the table even after a translate. Reduce both counts modulo 2 and add four to $f_s$ for each row giving $s$. These states exhaust Xu's frozen count in the theorem's range.

#### Why no length-six move unfreezes a template

Take both sides even and at least 4. A sector-preserving loop of length at most 6 has zero displacement in the plane lift. Both winding integers must be even and a nonzero one would require at least 8 steps. In the lifted matching every vertex strictly inside an alternating simple polygon must be matched inside, because its boundary is already matched and lattice edges do not cross. Hence the number $i$ of interior vertices is even.

For a polygon of $n=4$ or $6$ unit edges, the triangulation by elementary triangles has $n-2+2i$ faces by Euler's formula. If $i\ge2$, its area would be at least $(n+2)\sqrt3/4$, larger than the isoperimetric upper bound $n^2/(4\pi)$ for either $n$. Thus $i=0$.

- A four-edge polygon is a unit lozenge. In the base pattern, upward dimers start only at residue 0 and dimers along $(1,-1)$ only at residue 2. Shifting a dimer by either nonparallel bond direction changes the residue. No two opposite sides of a lozenge are occupied.
- A six-edge polygon consists of four triangles whose adjacency graph is a tree. If it is a path, the middle shared edge divides the polygon into two lozenges. One three-edge boundary arc is occupied, empty, occupied. The shared edge is empty, so this would give an active lozenge. If the tree is a star, the polygon is a triangle of side two. An alternating boundary then uses one dimer along each of the three axes, whereas the template uses just two.

Rotation and translation preserve this argument. There is also a direct connection to [Xu v4, Proposition 11.2](https://arxiv.org/pdf/2612.02204v4#page=47), which realizes the side-two triangle flip by lozenge flips whenever both sides exceed 20. In the path case, flipping the active half occupies the shared edge and activates the other half. Flipping that half completes the six-cycle move. Thus Xu's repair result and the polygon decomposition give $N_4=N_6$ for even sides above 20, independently of the classification at 32.

For a finite cross-check start at each residue, follow the forced dimer and choose any of five empty edges, repeating for two or three pairs of steps. Even allowing repeated vertices, `verify_theorems.py` finds zero returns among $4\cdot5^2=100$ four-step walks and $4\cdot5^3=500$ six-step walks in the plane.

For an explicit same-sector state outside this list, toggle the following alternating 8-cycle of the base pattern, written in cyclic order starting with a dimer.
$$
 (0,0),(0,1),(0,2),(1,1),(2,1),(2,0),(2,-1),(1,0).
$$
The new dimer from $(0,1)$ to $(0,2)$ is opposite the unchanged dimer from $(-1,2)$ to $(-1,3)$ on a lozenge. The cycle projects injectively because each of $x,y,x+y$ spans at most 3, also covering its rotations. The unchanged edge stays disjoint too. Its $x$ differs by 1 to 3 from every cycle vertex, which suffices for $r=0,2$. For $r=1$ the coordinates are $(-y,x+y)$. If two first coordinates agree modulo $L_x$ with equal $y$, the second coordinates differ by 1 to 3. For unequal $y$, the only possible agreement is between $(-1,3)$ and $(2,-1)$ at $L_x=4$, and their second coordinates differ by 1. The toggle has zero displacement and the resulting state is non-frozen. Consequently the original lower bounds hold even below Xu's size threshold for **all** $4\mid L$, $L\ge4$. There are at least 5 components at cutoffs 4 and 6 in each nonzero sector if $L\equiv4\pmod8$, and at least 13 in $(0,0)$ if $8\mid L$.

### 5.2 Exact enumeration on small triangular tori

The columns are ordered by $(0,0),(0,1),(1,0),(1,1)$. The counts include all simple alternating cycles up to the cutoff whose endpoints lie in the same sector. See `enum_results.txt` for component sizes.

| Torus | Matchings | $N_4=N_6$ by sector | $N_8$ by sector |
|---|---:|---|---|
| $4\times4$ | 1,920 | $(1,5,5,5)$ | $(1,1,1,1)$ |
| $4\times6$ | 59,040 | $(1,1,1,5)$ | $(1,1,1,1)$ |
| $4\times8$ | 1,826,944 | $(5,9,1,1)$ | $(1,1,1,1)$ |
| $6\times6$ | 10,045,824 | $(1,1,1,1)$ | $(1,1,1,1)$ |

For example, on $4\times8$ the four translates of $r=0$ lie in $(0,0)$ and the eight from $r=1,2$ lie in $(0,1)$. The non-singleton components there have sizes 520,252 and 389,176, respectively. In all four runs the template counts account for every singleton at 4 and 6.

### 5.3 Components on the triangular $8\times8$ torus

The direct runs cover equal sides $L=4,6$. Xu's Proposition 3.9 covers every even $L\ge10$. For $L=8$, `tri_components.cpp` computes the lozenge components recursively. It also reproduces every cutoff-4 component size in Section 5.2.

**Recurrence.** For the graph induced by any remaining vertex set $G$, store the size of each lozenge component and a representative matching. There is one matching on the empty set. Otherwise choose the least vertex $a$.

1. For each possible partner $b$, make one group for each component on $G\setminus\{a,b\}$ by adjoining $ab$. This accounts for all matchings exactly once. Every lozenge flip avoiding $a$ preserves $ab$ and is a flip in this smaller graph, and conversely.
2. For each lozenge $abcd$ at $a$ in $G$, consider the components on $G\setminus\{a,b,c,d\}$. For each representative $T$, merge the two groups containing
   $$
   T\cup\{ab,cd\}\qquad\text{and}\qquad T\cup\{ad,bc\}.
   $$
   One representative suffices. Every path of flips on the remainder lifts with either pair of opposite dimers held fixed. Thus all flips through this lozenge with remainders in the same component join the same two groups. Every flip involving $a$ occurs this way.
3. Take the transitive closure of these merges and sum sizes. For later lookups store how the groups from step 1 map into these components. To locate a matching, follow its dimer at the least vertex, locate its restriction recursively and apply the stored map.

By induction these are exactly the components. The code uses all unit lozenges, made from two nonparallel bond vectors. Each is stored at its least vertex. On the full torus all such flips preserve parity, and by Section 5.1 all sector-preserving four-cycles are lozenges. Hence we can assign sector labels from the final representatives.

**Check of the recurrence.** The `--self-test` option compares the recursive labels and component sizes with breadth-first search on all 32,768 induced subgraphs with an even number of retained vertices on $4\times4$. It uses an explicit list of perfect matchings for each subgraph and builds the lozenges by translating edges along a second axis. The two methods agree on all 269,921 matchings across those subgraphs.

**Result.** The $8\times8$ computation used 14,239,215 distinct vertex subsets including the empty set and counted 1,635,885,514,752 matchings. `tri_components.txt` gives the sizes. The separate recursion in `verify_counts.py` counts matchings by parity at the $0\to1$ cuts without generating flips and gives the same populations.

| Sector | Matchings | Size of non-singleton at 4 | Singletons at 4 | $N_4=N_6$ | $N_8$ |
|---|---:|---:|---:|---:|---:|
| $(0,0)$ | 405,625,896,960 | 405,625,896,948 | 12 | 13 | 1 |
| Each of $(0,1),(1,0),(1,1)$ | 410,086,539,264 | 410,086,539,264 | 0 | 1 | 1 |

The twelve distinct templates of Section 5.1 account for all the singletons. No six-cycle can move them, and for each of them the displayed eight-cycle or its image joins it to a matching with an active lozenge, hence to the unique non-singleton in its sector. This gives the last two columns without computing all longer moves on $8\times8$.

It follows from Sections 5.2–5.3 at $L=4,6,8$ and Proposition 3.9 for even $L\ge10$ that **$N_\ell^\triangle=1$ in every sector for every even $L\ge4$ on $L\times L$ when $\ell\ge8$**. A [separate argument for $N_8$ on $8\times8$](tri8_cut.md) adapts Xu's cylinder proof to width eight. It uses Xu's planar connectivity theorem and small filling lemmas.

**Attribution and scope.** The large-torus classification, the period-four census and the sufficient move set at 8 are Xu's results. [Xu v1, Appendix D.1](https://arxiv.org/pdf/2612.02204v1#page=110) mentions assignment by cut intersections. [Xu v4, Table 4](https://arxiv.org/pdf/2612.02204v4#page=125) gives butterfly flips activating lozenges. [Xu v1, Appendix J.1, Certificate C1](https://arxiv.org/pdf/2612.02204v1#page=145) reports component enumerations on $4\times4,4\times6,6\times6$ and a Kenyon–Rémila connectivity check on $4\times8$. Both Certificate C1 and [v4, Table 10](https://arxiv.org/pdf/2612.02204v4#page=169) also report a frozen-state census through $16\times16$. Counting frozen states alone does not count non-singleton components. Our overlapping runs are independent checks.

Relative to those statements, we give the explicit sector formulas, a short argument covering **all sector-preserving** six-cycles, the small-size projection of a witness, the $4\times8$ component sizes at 4 and 6, and the $8\times8$ component calculation with a separate connectivity argument. We make no priority claim for the patterns, the butterfly mechanism or the large-size classification.

---

## 6. Periodic 3D Cubic Torus $\mathbb{T}_L^3$

### 6.1 Theorem 4A. An area-exponential lower bound for $\ell=4$

Write $s=|S|$ for the number of full $x$-lines in a construction below. Each such family gives the **finite-size bound**
$$
 N_4^{\rm cubic}(L;W_x,0,0)\ \ge\ \binom{s}{s/2+W_x},
 \qquad W_x\in\mathbb Z,\quad |W_x|\le s/2.                 \tag{1}
$$
All these $s$ are even. Odd values of $W_x$ are allowed. The count is exact *within the constructed family*. We give no matching upper bound for the entire sector.

1. **Density $1/3$ for $6\mid L$.** Here $s=L^2/3$. For $w_x=W_x/L^2$ fixed with $|w_x|<1/6$, along sizes with $W_x$ integral, (1) and Stirling's formula give
   $$
   N_4^{\rm cubic}(L;W_x,0,0)\ge\binom{L^2/3}{L^2/6+W_x}
    \sim \sqrt{\frac{3}{2\pi p(1-p)}}\,\frac{\exp[(L^2/3)H_2(p)]}{L},
    \qquad p=\frac12+3w_x .
   $$
   At zero winding the bound is $\binom{L^2/3}{L^2/6}\sim\sqrt{6/\pi}\,2^{L^2/3}/L$. At either endpoint $|W_x|=L^2/6$ this family gives just one state.
2. **Density $1/4$ for $4\mid L$.** Here $s=L^2/4$. In particular,
   $$
   N_4^{\rm cubic}(L;\mathbf 0)\ge\binom{L^2/4}{L^2/8}
     \sim\sqrt{8/\pi}\,2^{L^2/4}/L .
   $$
3. **Patched families and all even sizes.** The patches below give $s=L(L-4)/3$ for $L=6k+4$, $k\ge1$, and $s=L(L-8)/3$ for $L=6k+14$, $k\ge0$. Thus for $a=4,8$, respectively, the finite-size count in (1) is
   $$
   \binom{L(L-a)/3}{L(L-a)/6+W_x},\qquad |W_x|\le L(L-a)/6,
   \qquad p_L=\frac12+\frac{W_x}{s}
                =\frac12+\frac{3w_x}{1-a/L}.
   $$
   Use item 2 for $L=4,8$ and item 1 for multiples of six. Together these give, on all even sizes $L\ge4$,
   $$
   N_4^{\rm cubic}(L;\mathbf 0)\ge\binom{s}{s/2}
       =\exp\!\left[\frac{\ln 2}{3}L^2-O(L)\right].
   $$
   For each fixed $|w_x|<1/6$, all sufficiently large even sizes with integral $W_x=w_x L^2$ meet the finite-size condition. Since $s=L^2/3-O(L)$ and $p_L=p+O(1/L)$ stays away from $0,1$, the log of the binomial is $sH_2(p_L)-\frac12\ln[2\pi s p_L(1-p_L)]+O(1/s)$. In particular
   $$
   \ln N_4^{\rm cubic}(L;W_x,0,0)
       \ge \frac{L^2}{3}H_2\!\left(\frac12+3w_x\right)-O(L).
   $$
   For the problem's fixed winding **per length**, $W_x/L=\alpha$ with $W_y=W_z=0$, take integral $W_x=\alpha L$. Then $p_L=1/2+O(1/L)$, so the leading lower bound is again $(\ln 2)L^2/3-O(L)$ for $\ln N_4$.

#### Counting lines and flux

An alternating 4-cycle that preserves winding is an elementary plaquette. When $L=4$ there are also straight winding 4-cycles, but flipping one changes the sector. A plaquette is active exactly when two opposite sides are dimers.

In the $yz$-plane take an independent set $S\subset\mathbb Z_L^2$ (no nearest neighbors). For each $(y,z)\in S$ put dimers from $(x,y,z)$ to $(x+1,y,z)$ at all $x\equiv a_{y,z}\pmod 2$, with $a_{y,z}\in\{0,1\}$ independent. On the complement, use perfect matchings $M_0,M_1$ of the $yz$-sites at even and odd $x$, respectively. They share no edge, and neither has parallel dimers on opposite sides of a unit square. These conditions exclude active plaquettes within each slice and between slices, for every choice of phases. The complement is balanced between the two $y+z$ parities because it has a perfect matching. Hence $S$ is balanced as well.

Orient the dimers from black to white as in Section 1. All $L/2$ dimers on a line have sign $\sigma_{y,z}=(-1)^{y+z+a_{y,z}}$ along $x$. Let $n_+,n_-$ count the two signs. The signed flux is independent of the cut, since the slab between consecutive cuts contains as many black as white vertices. A line crosses precisely the $L/2$ cuts $x\to x+1$ of its phase, including the wrap if the phase is odd. Summing over **all $L$ cuts** gives
$$
 L W_x=\frac L2\sum_{(y,z)\in S}\sigma_{y,z}
      =\frac L2(n_+-n_-),\qquad
 W_x=\frac{n_+-n_-}{2}=n_+-\frac s2 .
$$
Each choice of the $s/2+W_x$ positive lines fixes the phases uniquely. All choices are distinct, and the transverse fluxes below are zero independently of the phases. This proves (1) once the backgrounds are checked.

#### Backgrounds for items 1 and 2

**Multiples of six.** Set $S=\{(y,z):y+z\equiv0\pmod 3\}$. From each site of residue 1 place an edge in $+y$ for $M_0$ and $+z$ for $M_1$. Each covers all residue-2 sites once. Neighboring parallel edges are excluded by the residue rule and the two slice orientations differ. At a $y$-cut from $y_0$ to $y_0+1$,
$$
 W_y=\frac L2\sum_{z:\ y_0+z\equiv1\ (3)}(-1)^{y_0+z}=0,
$$
since $L/3$ is even and the signs alternate. The same cancellation gives $W_z=0$.

**Multiples of four.** Use the following background (periods $2,4,4$ along $x,y,z$). Write $z=2j$ or $2j+1$ and $t=j\bmod 2$. For even $z=2j$ put sites with $y\not\equiv t\pmod 2$ in $S$. At $y=2h+t$ place a dimer to $z-1$ if $x+h+t$ is even, and to $z+1$ otherwise. For $z=2j+1$ place a $y$-dimer from $2h$ to $2h+1$ exactly when $x+h+t$ is even.

In the odd layer, the two sites of this pair receive dimers from the even layers below and above exactly when $x+h+t$ is odd. This proves coverage. The lines in $S$ are independent. Nearest neighbors in $y$ of a $z$-dimer's even endpoint are in $S$, and the $y$-dimers occur only in odd layers. Changing $x$ by one reverses the $z$ choice and interchanges the paired and unpaired sites of each odd layer. Thus there is no active plaquette. Cuts with odd lower $y$ have no $y$-dimers. Across $z=0\to1$ the $z$-dimers start at $y=2h$ with $x+h$ odd. Their signed sum vanishes since $h=0,\ldots,L/2-1$ contains equally many even and odd indices. Cut independence gives $W_y=W_z=0$.

#### Patches for item 3

On **each** of the two transverse axes mark seams of four consecutive sites, beginning at $L-4$ for $L=6k+4$, or at $3$ and $L-4$ for $L=6k+14$. On every interval between seams start the labels $0,1,2,0,1,2,\ldots$ afresh. The interval lengths are $6k$ in the first case and $3,6k+3$ in the second. At sites with two bulk labels use their sum mod 3 in the rule for item 1, including edges that end in a seam.

For a seam in $y$ and a triple of bulk sites in $z$, take coordinates $(i,j)$ relative to their lower ends. The following lists specify the line sites and **starting points** of positive unit edges. For example, $(3,2)$ in the $+y$ column emits an edge ending at $(4,2)$ in the next band.

| $4\times3$ block | $+y$ | $+z$ |
|---|---|---|
| $M_0$ | $(2,0),(3,2)$ | $(0,0),(1,2),(2,1)$ |
| $M_1$ | $(0,0),(1,2)$ | $(0,1),(2,0),(3,2)$ |

Here $S$ contains $(1,1),(3,1)$. Transpose $y,z$ **and** interchange $M_0,M_1$ for a seam in $z$ and a triple in $y$. At an intersection of two seams use the following block, with no lines.

| $4\times4$ corner | $+y$ | $+z$ |
|---|---|---|
| $M_0$ | $(0,2),(1,1),(2,0),(3,3)$ | $(0,0),(1,3),(2,2),(3,1)$ |
| $M_1$ | $(0,0),(1,3),(2,2),(3,1)$ | $(0,2),(1,1),(2,0),(3,3)$ |

**Local check for every size.** To distinguish the two kinds of labels write $A_0,A_1,A_2$ for a bulk triple and $U_0,\ldots,U_3$ for a seam. Membership in $S$ and the edges emitted in each slice depend only on the pair of labels at the site. All possible consecutive labels occur in the cyclic word
$$A_0 A_1 A_2 A_0 A_1 A_2 U_0 U_1 U_2 U_3$$
of the $L=10$ construction. This includes every seam interface and the bulk-to-bulk join. To check degree, count edges emitted at a site plus edges entering from its two predecessors. To check independence and exclusion of parallel dimers, compare labels at neighboring sites. Disjointness of $M_0,M_1$ uses just the two emissions at one site. Each test therefore needs at most a consecutive pair of labels per axis, and all combinations occur in the Cartesian product of the two length-10 words. The check in `verify_theorems.py` (`build_patched_2layer` and `check_2layer_n4_and_W`) gives degree zero on $S$, one elsewhere in each slice, no adjacent lines, no shared edge and no active plaquette. The independent check in `verify_flux.py` reads the printed tables and verifies all $8^2=64$ pairs of label transitions directly. It compares the resulting edge sets to the coordinate construction at $L=10,14$.

**Count and flux.** With $b$ seams per axis and $D=L-4b$ bulk sites per axis, there are $D^2/3$ bulk lines and $2b\cdot 2D/3$ seam lines, hence $s=LD/3$. Evaluate the $y$-cut $0\to1$ for a single pair $x=0,1$ and multiply by $L/2$. The bulk contributes $(-1)^z$ for each $z$ with label $A_1$ at $x=0$. With one seam these are $2k$ alternating signs. With two seams the first interval contributes $-1$ (at $z=1$) and the second $+1$ (starting at $z=8$ with $2k+1$ terms). Each $z$-seam starting at $u$ contributes crossings at $(x,z)=(0,u+2),(1,u)$, of opposite signs. Thus $W_y=0$. Transposition and slice exchange give $W_z=-W_y=0$. $\square$

#### Direct check of the normalization

The counts below refer only to the displayed families. The last two columns test odd flux and the endpoint of the finite-size range.

| $L$ | $s$ | $W_x=0$ | $W_x=1$ | $W_x=s/2$ |
|---:|---:|---:|---:|---:|
| 4 | 4 | 6 | 4 | 1 |
| 6 | 12 | 924 | 792 | 1 |
| 8 | 16 | 12,870 | 11,440 | 1 |
| 10 | 20 | 184,756 | 167,960 | 1 |
| 14 | 28 | 40,116,600 | 37,442,160 | 1 |

In `verify_flux.py` each line contributes one of two measured vectors of signed cut crossings. Starting from the all-zero vector, add both possible contributions for each successive line and combine equal vectors with their multiplicities. All final vectors are constant across cuts. This computes the entire flux histogram without assuming (1). We also build and check every full covering in these families for $L=4,6$ and one full representative for every integer flux in the indicated range for $L=8,10,14$. All 12 positive lines at $L=6$ give $W_x=6$ on every cut. Reversing one gives $W_x=5$.

---

### 6.2 Theorem 4B. An exponential-in-$L$ lower bound through cutoff 10

For even $L\ge4$ and $\ell\in\{4,6,8,10\}$ take $W_z=0$ and require
$$
 k_+=L/4+W_x/L,\qquad m_+=L/4+W_y/L
$$
to be integers in $[0,L/2]$. Then
$$
 N_\ell^{\rm cubic}(L;W_x,W_y,0)\ge
     \binom{L/2}{k_+}\binom{L/2}{m_+}.
$$
Two normalizations are of interest.

1. For $4\mid L$ the bound at $\mathbf W=\mathbf0$ is $\binom{L/2}{L/4}^2\sim4\cdot 2^L/(\pi L)$. For $L\equiv2\pmod4$ the same family gives $\binom{L/2}{(L-2)/4}^2$ isolated vertices in each sector $(\pm L/2,\pm L/2,0)$. Their area densities tend to zero.
2. At fixed $|w_x|,|w_y|<1/4$, subject to the integer conditions above, let $p_i=1/2+2w_i$ for $i=x,y$. The product of binomials is asymptotic to
   $$
   \frac{\exp\!\left[\frac L2\big(H_2(p_x)+H_2(p_y)\big)\right]}
        {\pi L\sqrt{p_x(1-p_x)p_y(1-p_y)}} .
   $$
   For fixed $W_i/L$ on compatible sizes the product is again asymptotic to $4\cdot 2^L/(\pi L)$.

#### Construction and proof

Choose two binary strings $\mathbf c,\mathbf d$ of length $L/2$. Fill each layer with a staggered matching.

- In layer $z=2j$ put dimers from $(x,y,z)$ to $(x+1,y,z)$ whenever $x+y\equiv c_j\pmod2$. Oriented from black to white, each such dimer points along $(-1)^{c_j}\hat x$. Every $x$-cut crosses $L/2$ of them in this layer.
- In layer $z=2j+1$ put dimers from $(x,y,z)$ to $(x,y+1,z)$ whenever $x+y\equiv d_j\pmod2$. Each points along $-(-1)^{d_j}\hat y$, with $L/2$ dimers per $y$-cut in that layer.

There are no $z$-dimers. The $2^L$ states are distinct. Choosing $k_+$ entries $c_j=0$ and $m_+$ entries $d_j=1$ gives
$$
 W_x=(2k_+-L/2)L/2,\qquad W_y=(2m_+-L/2)L/2 .
$$
This is the claimed count of states. The factor $L/2$ per layer counts actual crossings, in agreement with the line normalization in Section 6.1.

Suppose there is a zero-homology alternating simple cycle of length $2m\le10$. Traverse dimers from black to white and empty edges in reverse color order. Its net displacement is zero. The number $n_z$ of vertical steps is even, all of them are empty, and $n_z\le m\le5$.

- If $n_z=0$, all dimers are the same unit vector $\mathbf u$. To cancel them, every empty edge would have to equal $-\mathbf u$, retracing a dimer.
- If $n_z=2$, the cycle lies in two adjacent layers with orthogonal dimer directions. The horizontal displacement of the dimers has $\ell^1$ norm $m$. Only $m-2$ empty horizontal edges are available.
- If $n_z=4$, up to cyclic shift and reversal of the vertical coordinate the vertical word is either `+-+-` or `++--`. In the first case the same two-layer argument applies. In the second, the middle layer is visited twice and each visit includes a dimer. Their direction is fixed and perpendicular to both outer layers' dimers. At least two empty horizontal steps are needed to cancel that component, but $m-4\le1$ remain.

This excludes all the required moves. $\square$

#### What happens to this construction at length 12

For $(c_0,d_0,c_1)=(0,0,1)$ an alternating cycle starting along a dimer is
$$
\begin{aligned}
 &(0,0,0),(1,0,0),(1,1,0),(2,1,0),(2,1,1),(2,0,1),\\
 &(2,0,2),(1,0,2),(1,1,2),(0,1,2),(0,1,1),(0,0,1).
\end{aligned}
$$
It has zero displacement and fits for every even $L\ge4$. Translating by $2j$ in $z$ and reflecting $x$ or $y$ as needed covers every $c_j\ne c_{j+1}$. Reflection of $x$ switches the two $c$ phases while preserving $d$, and reflection of $y$ switches $d$ while preserving $c$. In the $L=12$ example with $\mathbf c=\mathbf d=(0,1,0,1,0,1)$, flipping this cycle creates available moves of lengths 4, 6 and 8, as checked in `verify_theorems.py`. This is a limitation of the family, with no implication that a whole sector becomes connected at 12.

---

## 7. Exact enumerations

The full output of `dimer_enum.cpp` is in `enum_results.txt`, including the four triangular cases tabulated in Section 5.2. The enumerator branches on an unmatched vertex with the fewest available neighbors, trying every possible mate. This visits each matching once. Each matching is stored as an occupied-edge bit set. The cycle search starts at the least vertex of a cycle, takes the matched edge first, then alternates free choices of empty edge with forced dimer steps. It avoids vertex repetitions until closure. This fixes a unique starting point and orientation for each simple alternating cycle. The toggled matching must be in the lookup table or the program stops. A disjoint-set union joins the endpoints only when their winding labels agree.

For increasing cutoffs, the program keeps all earlier unions. In each sector it marks the largest previous component before any new unions, then searches from every unmarked matching. Any flip joining distinct previous components has an unmarked endpoint. Reversibility ensures that the search sees it from that endpoint. Thus the optimization gives the same partition as searching from every matching at every cutoff. The option `--rescan` runs the latter check.

| Lattice | Vertices | Edges | Matchings | Sectors | Cutoffs checked |
|---|---:|---:|---:|---:|---|
| Square $4\times4$ | 16 | 32 | 272 | 13 | 4, 6, 8 |
| Square $4\times6$ | 24 | 48 | 3,108 | 15 | 4, 6, 8 |
| Square $6\times6$ | 36 | 72 | 90,176 | 25 | 4, 6, 8 |
| Honeycomb $3\times3$ | 18 | 27 | 42 | 10 | 6, 10 |
| Honeycomb $4\times4$ | 32 | 48 | 417 | 15 | 6, 10, 14 |
| Honeycomb $5\times5$ | 50 | 75 | 7,623 | 21 | 6, 10, 14 |
| Honeycomb $6\times6$ | 72 | 108 | 263,640 | 28 | 6, 10 |
| Triangular $4\times4$ | 16 | 48 | 1,920 | 4 | 4, 6, 8 |
| Triangular $4\times6$ | 24 | 72 | 59,040 | 4 | 4, 6, 8 |
| Triangular $4\times8$ | 32 | 96 | 1,826,944 | 4 | 4, 6, 8 |
| Triangular $6\times6$ | 36 | 108 | 10,045,824 | 4 | 4, 6, 8 |
| Cubic $3\times3\times2$, open in $z$ | 18 | 45 | 1,120 | 2 | 4, 6, 8 |

At all tested cutoffs, the square and honeycomb component counts agree with Sections 3 and 4. For example the $4\times4$ square has 12 singletons and 5 non-singleton components across its 13 sectors. On the $4\times6$ square there are four corner sectors and 11 interior sectors, each connected.

The cubic row is a separate check of the enumerator. Its cubic graph builder uses a single edge on an axis of length two, making that axis open. The two periodic odd sides make this example non-bipartite. With crossing parities the two sectors have 19 and 14 components at 4 and one each at 6 and 8. This example gives no evidence for the periodic even cubic bounds, which use Section 6's constructions.

## 8. What remains open here

1. **Periodic cubic growth.** At zero winding the plaquette construction gives $\ln N_4\ge(\ln 2)L^2/3-O(L)$. We have no corresponding upper bound that distinguishes area growth of $\ln N_4$ from volume growth or intermediate behavior. For cutoffs 6, 8 and 10 the linear lower bound on $\ln N_\ell$ at zero winding is on $4\mid L$. Matching upper bounds, the zero-winding behavior on $L\equiv2\pmod4$ at these cutoffs, and general prescribed windings are unresolved by this argument.
2. **Periodic cubic cutoffs from 12 on.** The 12-cycle in Section 6.2 ends the isolation argument for the indicated layers. It gives no global connectivity result and does not determine the growth at larger fixed cutoffs.
3. **Open boxes.** Our torus constructions leave the separate open-box question about flips and trits in [Klivans and Saldanha, Question 4.3](https://arxiv.org/pdf/2507.22625#page=9) untouched.
4. **Scope of the triangular result.** The large-$L$ questions about boundedness of $N_4,N_6$ and connectivity at 8 are answered by [Xu v4, Theorem 11.1(a) and Proposition 3.9](https://arxiv.org/pdf/2612.02204v4) with Section 5.1. For even square sides $L\ge4$, Sections 5.2–5.3 cover the remaining sizes for connectivity at 8. We give no general exact count at 4 and 6 for $10\le L<32$, though Section 5.1 already gives equality of the two counts for $L>20$. The template lower bounds still apply whenever $4\mid L$. These are limits of the evidence used here, without a claim that each small instance is an open problem in the literature.

## 9. Relation to earlier work

- [Chandran, Iadecola, Khemani and Moessner, arXiv:2206.11528](https://arxiv.org/pdf/2206.11528#page=17) discuss the scaling question for longer dimer moves.
- [Røising and Zhang, arXiv:2303.04817](https://arxiv.org/pdf/2303.04817#page=8) study local moves on planar Archimedean regions. Figure 5 illustrates the triangular obstruction when the butterfly move is omitted.
- [Liu, Zhang and Zhang, arXiv:2307.08332, Example 4.4](https://arxiv.org/pdf/2307.08332#page=16) give the $4\times4$ square count for $T(4,4,4)$. Sections 3 and 4 give height arguments for the indicated torus sectors.
- [Yuanda Xu, arXiv:2612.02204](https://arxiv.org/abs/2612.02204), [v1, Theorem A1(a)](https://arxiv.org/pdf/2612.02204v1#page=5) and [v4, Theorem 11.1(a)](https://arxiv.org/pdf/2612.02204v4#page=46), and Proposition 3.9 in both versions, are the inputs for Section 5. See also v4 Sections 2.1 and 2.3 for the conventions and Appendix D.1 for the period lattices. The separate check in `tri8_cut.md` uses v4 Theorem 3.2, Lemmas 3.5–3.7 and the cutting argument of Appendix A.
- [Hartarsky, Lichev and Toninelli, arXiv:2304.10930, Theorems 3 and 8](https://arxiv.org/pdf/2304.10930#page=4) give an alternating cycle of length at most six in open three-dimensional boxes and connectivity at cutoff six on open triangular parallelograms. Boundary conditions matter for both comparisons.
- [Steinegger, Banerjee, Huffman and Rammelmüller, arXiv:2508.03802, Sections II, III A and IV](https://arxiv.org/pdf/2508.03802#page=4) study fragmentation in a large-winding quantum link setting. Their staggered $Q=1$ cubic constraint allows 15 local arrow configurations. The perfect-matching constraint here has six possible dimer directions. We do not identify their maximal-flux sector with $|W_z|=L^2/2$ in Section 1. In the latter case the signed sum $L|W_z|$ equals the total number of dimers $L^3/2$, forcing every dimer to point in the same signed $z$ direction.
- [Klivans and Saldanha, arXiv:2507.22625](https://arxiv.org/pdf/2507.22625#page=9) discuss flips and trits and the role of refinement. Our cubic graph holds the lattice spacing fixed.

## 10. Reproduction

Run the following from the directory containing this file using Bash, Python 3.9 or later (standard library, assertions enabled) and a C++17 compiler supporting `unsigned __int128`. The numerical checks supplement the proofs and do not reprove Xu's theorems.

```bash
set -e
{
  python3 -B verify_theorems.py
  python3 -B verify_flux.py
  python3 -B verify_tri8.py
  python3 -B verify_counts.py
} > checks.txt
diff -u verification.txt checks.txt
g++ -O3 -std=c++17 -o tri_components tri_components.cpp
./tri_components --self-test
./tri_components --include-8x8 > components.txt
diff -u tri_components.txt components.txt
g++ -O3 -std=c++17 -o dimer_enum dimer_enum.cpp
bash enumerate.sh > rerun.txt
diff -u enum_results.txt rerun.txt
```

- `verify_theorems.py` checks height and period conventions, triangular templates, the seam and corner matchings, and the staggered layers including the 12-cycle example.
- `verify_flux.py` tests signed cut counts against the binomials in Section 6.1, including the two kinds of patches.
- `verify_tri8.py` checks all allowed boundary deletions for the two filling steps in `tri8_cut.md`.
- `verify_counts.py` recomputes sector populations, compares the two component archives and checks the triangular data in `result.json`. Saved output of the four Python checks, in command order, is in `verification.txt`.
- `tri_components.cpp` implements Section 5.3. Omit `--include-8x8` to reproduce only the four smaller cases. Including $8\times8$ takes several GB of memory.
- `enumerate.sh` regenerates Section 7 in sequence. The large triangular runs dominate the time. To run just one case use, for example, `./dimer_enum triangular 4 6 --ells 4,6,8`. The enumerator uses at most 128 vertices and 128 edges. For a direct comparison on the same example, add `--rescan`. No large-torus result requires enumerating its full flip graph.

The other programs are exploratory and are excluded from the evidence. In particular, the older `check_tri_butterflies_and_cubic_sa.py` uses a motif endpoint $(-1,0)$ that coincides with $(-1,4)$ on the unrotated four-row quotient. For the plane and arbitrary sizes use $(-1,4)$ as in Section 5 and `verify_theorems.py`. No result requires a stochastic search.

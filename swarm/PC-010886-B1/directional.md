# Directional inverse lengths on approach to criticality

**Proved.** Take $\beta=\beta_c-t$, $t>0$ small, and let $R=R(t)$ be the dyadic crossing of [I1](field.md), $A=g_R$. In this file $G$ means $G_\beta$, $g$ still denotes the critical axial value. Write
\[
    \rho_\beta(v)=-\lim_{n\to\infty} n^{-1}\log G(\lfloor nv\rfloor),
           \qquad \rho_\beta(e_1)=1/\xi .
\]
This is a norm. Indeed $-\log G$ on lattice vectors is nonnegative, symmetric and subadditive by Griffiths, hence has a homogeneous subadditive limit first on integer and then on rational vectors. Its lattice Lipschitz bound by $-\log G(e_1)$ in each step gives extension and convergence with rounding, and exponential decay gives positivity. See [Campanino, Ioffe and Velenik, (1.1), (1.2), Theorem A](https://arxiv.org/pdf/math/0111274) for the much sharper Ornstein–Zernike form at each fixed temperature. We need an error bound **uniform in the temperature**.

For $\|x\|_\infty\ge R$ we have
\[
       \exp\big(-C\log^2(2+|x|/R)\big)
             \le\frac{G(x)}{g_R e^{-\rho_\beta(x)}}\le C .              \tag{N7}
\]
Consequently as $t\downarrow0$,
\[
     \sup_{|v|=1}|\xi \rho_\beta(v)-1|\longrightarrow 0,\qquad
     \frac{\log (G(x)/g_R)}{|x|/\xi}\longrightarrow-1
                 \quad\text{whenever }|x|/R\to\infty .                \tag{N8}
\]
Here $|\,\cdot\,|$ denotes Euclidean norm. In particular the exponential length in **every direction** is asymptotically equivalent to the axial one, also if the direction varies. This applies to the bulk disordered pair. We draw no conclusion on ordered interface tensions. Compare [Goel, (8.1), §8](https://hexagonmath.org/pdf/2612.07009v1) on the relation of a disordered exponential rate to the continuum limit.

## N7. Local comparison and concatenation

In intermediate spatial estimates use $|x|_\infty=\|x\|_\infty$. We prove
\[
      G(y)\asymp_D G(z)
  \quad (|y|_\infty,|z|_\infty\ge R,\ |y-z|_\infty\le D R)               \tag{N9}
\]
for fixed $D$. We use (PZ3) in [perforated.md](perforated.md), valid on any finite graph and by passage to the limit, and the two-sided comparison in I2 through each fixed multiple of $R$.

Here is the reflection monotonicity we need. With $y_1$ positive and of largest absolute coordinate, one can decrement $y$ by $e_1$ or $e_1\pm e_i$ for $i=2,3$ provided the dot product of $y$ with the decrement exceeds half its squared length. This can only increase $G$. Indeed the lattice mirror bisecting that step has the origin and the nearer site on the same side. In a symmetric finite box (or symmetric exhaustion for a translated mirror) the covariance between the reflection differences on that side is nonnegative. To see this group a spin and its image by whether they agree or disagree. Conditional on this information and any mirror spins, the signs on the nearer side for the disagreeing pairs have zero-field ferromagnetic interactions. Couplings to agreeing pairs and to fixed points cancel, and a bond across a half-integer mirror joins a pair of images. Thus Griffiths gives the assertion, which passes to the unique state. The same argument applies under signed permutations.

For large $|y|_\infty/R$ choose three independent decrement vectors $e_1,e_1+s_2 e_2,e_1+s_3 e_3$ after permuting axes and signs, with $s_i y_i\ge0$. Take each step between $(D+2)R$ and $(D+3)R$ times. If $|y|_\infty$ exceeds a sufficiently large fixed multiple of $(D+3)R$, the dot product conditions persist throughout. The resulting set $B$ has at least $R^3$ sites in a cube of side $O_D(R)$ at distances between $R$ and $C_D R$ from $z$. Throughout $B$, $G(u)\ge G(y)$ and $G(u-z)\asymp_D A$. Put $\pi$ uniform on $B$. In (PZ3) for $0,z$, the left side is at least $c_D A^2 G(0,\pi)^2$ and the right side is at most $C_D G(z) A^2 G(0,\pi)$ by the critical row sum on this cube. This gives the desired bound in one direction. The bounded range of $|y|_\infty/R$ follows from I2, and interchanging the sites proves (N9).

Put $F(y)=\min(1,G(y)/A)$. Then
\[
                         F(y+z)\ge c F(y)F(z).                       \tag{N10}
\]
If $|y|_\infty,|z|_\infty\ge 3R$, take $\pi$ on $Q_R(y)$ in (PZ3), endpoints $0,y+z$. Both rows on this cube are comparable respectively to $G(y),G(z)$ by (N9), and the double average of the middle row is at most $C A$. This gives $G(y+z)\ge c G(y)G(z)/A$. If one vector is shorter, use (N9) or I2 directly. Choose $0<c_0<1$ small enough that
\[
        d(y)=-\log(c_0 F(y))
\]
is subadditive. It is comparable to $1+|y|_\infty/R$ by (I5) for the lower bound and by taking steps of size at most $R$ for the upper bound. Its rate on multiples of $y$ is $\rho_\beta(y)$, so $d(y)\ge \rho_\beta(y)$. For $|y|_\infty\ge R$, $d(y)=-\log(G(y)/A)+O(1)$.

## N8. A cut in squares

Suppose $T$ is the layer of a max cube of radius $l\ge R$. Let $x,y$ be on opposite sides with each at distance at least $4R$ from $T$. The following bound uses a partition into $O((l/R)^2)$ rectangles with diameter at most $2R$, with a representative $z$ chosen on each,
\[
             G(x,y)\le \frac C A\sum_z G(x,z)G(y,z).                   \tag{N11}
\]
This also holds when one endpoint is a ghost pinning a smaller cube, with the **maximum** of each undeleted row on each rectangle replacing its value at $z$, provided both the pin and the ordinary endpoint are at distance at least $4R$ from $T$. For the ghost version the row to a ghost is its correlation in the zero-field graph with the star added. The ordinary row is also taken in that enlarged graph.

Split into faces assigning edges and corners in fixed coordinate priority to give rectangles. Partition each in both directions into nearly equal integer intervals of lengths comparable to $R$ and at most $2R$. Delete the rectangles successively. By (PZ2) the cost for a rectangle is at most twice the product of its two prediction norms in the remaining graph. We claim that the norm against each endpoint is bounded by $C/\sqrt A$ times its maximum **original** row to that rectangle.

To prove it, split further within the rectangle by dyadic bisection in both coordinates. Stop when the smallest distance to its outer edges (the edges of the original rectangle) is at least four times the longest side of the current piece, or at singletons. Use nearly equal integer halves up to this termination. In the condition use distance to the edge sites, i.e. zero at a site belonging to an edge. For side lengths comparable to $s$, a dyadic scale, the number of terminal pieces is at most $C R/s$. Indeed except at the top their parents failed, so they are in a strip of width $O(s)$, and each has at least $c s^2$ sites. Rounding and the bounded aspect ratios change only constants.

For any nonnegative probability on one such piece the Gram energy in the remaining graph is at least $c g_s$. Singletons are immediate. Otherwise every site of the piece has an intact cube of radius comparable to $s$ around it, since even sites of other faces are at least that far away. For pairs within distance $\delta s$ of each other the remaining row is at least $c g_{1\vee\lfloor\delta s\rfloor}$ for a sufficiently small fixed $\delta$. Indeed start with $G_\beta$ and delete down to the intact cube. The loss at each pair is at most $C g_s$ by the pin bound of (PZ2) and (A2), using its boundary as cut. The original lower bound follows from I2 and dominates that error by (A1). The remaining graph dominates this intact cube by Griffiths. At bounded $s$ one can simply use the diagonal and the bounded number of sites. Divide the piece into a bounded number of sets of diameter at most $\delta s$ and sum their squared masses for the energy bound.

Thus the squared prediction on each piece is at most $C/g_s$ times the squared original maximum, by Griffiths. Add by (F4), using
\[
       \sum_{s\lesssim R,\ s\text{ dyadic}} \frac{R}{s g_s}\le C/A
\]
by $p_->1$ in (A1+). This proves the claim. After all deletions the endpoints are disconnected, proving the maximum version. Use (N9) for ordinary rows, or work first on finite exhaustions, bounding rows by original infinite rows and keeping the required local cubes intact. This proves (N11).

## N9. A deterministic subdivision

For large $|x|_\infty/R$ take the layer in (N11) at $l=\lfloor |x|_\infty/3\rfloor$ about 0. Use a largest summand. Then $x=y+z$ with
\[
 d(y)+d(z)\le d(x)+C\log(2+d(x)),\qquad
                 \max(d(y),d(z))\le(1-b)d(x)
\]
for a fixed $b>0$. Indeed each vector has max norm at least $|x|_\infty/4$ and thus cost at least $b_0 d(x)$, which absorbs the logarithmic error with room to spare. Apply for $d(x)$ above a fixed threshold.

Here is an explicit argument for going from these subdivisions to a rate estimate. Start with vector $2x$ at weight $1/2$. Maintain a representation of $x$ as a weighted sum with weights in $[0,1]$. Freeze terms of weight one, discard those of weight zero. At each round subdivide every fractional vector over threshold by the displayed rule with its weight unchanged on each piece. Keep at most three fractional vectors after each round, as follows. If there are more they are linearly dependent. Vary their weights along a dependence, choosing the sign that does not increase total weighted cost. Stop at the first weight hitting 0 or 1. Repeat as needed. No frozen term is varied. Thus each round costs at most $3C\log(2+d(2x))$ extra, and at most $C'\log(2+d(2x))$ rounds are needed by the uniform contraction on every branch still over threshold. At the end the remaining fractional sum is an integer vector with norm $O(R)$, hence has bounded cost. By subadditivity
\[
                   d(x)\le \tfrac12 d(2x)+C\log^2(2+|x|/R).
\]
Apply on successive doubles, summing with weights $2^{-j}$, to prove $d(x)\le\rho_\beta(x)+C'\log^2(2+|x|/R)$. This proves (N7).

Finally at $x=\lfloor k R v\rfloor$ with $k\ge4$ fixed and $|v|=1$, the ratios $G(x)/A$ are bounded away from zero and become direction-independent up to $o(1)$ as $t\to0$ by [P2](profiles.md) and I2. The disordered application of P2 is detailed at (Q3) of [the supplement](scaling/README.md), but here only subsequential radiality is needed. By subadditivity of the norm, rounding costs at most $3/\xi$. Compare with $v=e_1$ and use (N7) to bound the limsup of the supremum in (N8) by $C k^{-1}\log^2(2+k)$, using $\xi\asymp R$. Send $k$ to infinity. The joint limit follows again by (N7).

**Computer-assisted (certified) for finite tests.** [directional.py](tests/directional.py), [output](tests/directional.txt) check the boundary strip subdivision and the fractional elimination, the latter in rational arithmetic. For the two-visit and prediction calculations see [holes.py](tests/holes.py) and [output](tests/holes.txt). The dyadic sum example in the subdivision test is **numerical**.


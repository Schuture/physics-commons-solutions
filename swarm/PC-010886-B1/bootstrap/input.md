# Extracting the four-point input

**Proved using the [additional formal certificate](../cert/four/README.md), [V1](../variation.md), [E1](../energy.md) and [X1](../exponents.md).** For the quantitative bootstrap argument we need a little more of the archived proof than for the logarithmic limits. The requirements are only on the two- and four-point functions. This file includes the passage of positivity to the sphere and the small-pair estimate.

## B1. Normalization and covariance

Use a continuum lattice mesh $a=1/(n+1)$ and the lattice critical state used throughout. Items 1–6 of the [extra dump](../cert/four/output/readable.txt) give a common real normalization $b_n$, a dimension $\Delta$ and smooth functions $K_k$ on distinct $k$-tuples, such that
\[
 \lim_n b_n^{-k}\left\langle\prod_{i=1}^k \sigma_{z_i(n)}\right\rangle
    =K_k(x),\quad a z_i(n)\to x_i,\qquad
 x_{ij}\ne x_{i'j}\ \text{for each }i\ne i',\ j=1,2,3 . \tag{B1}
\]
Here $x_{ij}$ in the condition denotes coordinate $j$ of point $i$. Only $k=2,4$ will be used. The functions transform under translations, orthogonal transformations, positive dilations by $s$ and $I:x\mapsto x/|x|^2$ with respective multipliers $1,1,s^{-k\Delta}$ and $\prod|x_i|^{2\Delta}$ (away from the pole). The covariance identities hold on **all** distinct tuples in their domains. Also $K_2$ is positive at some separated pair.

Thus $K_2(x,y)=A|x-y|^{-2\Delta}$ with $A>0$, and the denominators in (B1) are nonzero for large $n$ even under the Lean convention for division by zero. Apply (B1) at a unit displacement with three nonzero coordinates. By (V1), $b_n^2/g_{n+1}\to 1/A$. Taking any other positive length in the same direction gives $2\Delta=p$. Divide $K_k$ by $A^{k/2}$ and call the functions $S_k$, so the lattice normalization in the denominator is now $g_{n+1}^{k/2}$. By permutation of the lattice labels and density, the functions $S_k$ are symmetric in their arguments.

For pairs $X=(x_1,x_2)$, $Z=(z_1,z_2)$, let $d_X=|x_1-x_2|$, and put
\[
 F(X,Z)=d_X^p d_Z^p S_4(X,Z),\qquad H(X,Z)=F(X,Z)-1.
\]
Since $S_2(X)=d_X^{-p}$, $H$ is the covariance after dividing each pair by its expectation. The functions $F,H$ are invariant under simultaneous similarities and inversions wherever defined. This uses $|Ix-Iy|=|x-y|/(|x||y|)$. The invariance also holds under their compositions, by continuity if intermediate pairs go through a pole and the final images are finite.

## B2. Hilbert-space positivity

Let $\theta$ denote reflection in a coordinate plane through 0. For any finite family of distinct-point pairs $X_i$ in one open half-space the matrix
\[
                            [H(X_i,\theta X_j)]_{ij}
\]
is positive semidefinite. To see this first consider the corresponding lattice statement, reflecting in a plane of sites. In a symmetric free box the quadratic form on functions of spins on one side is a mean of squares, conditioning on the plane. Pass to the critical volume limit. For each $i$ average the product of two spins over small disjoint Euclidean balls about the two points in $X_i$, subtract its mean, and multiply by $d_{X_i}^p/g_{n+1}$. More precisely integrate using normalized Lebesgue probability on each ball and round a sample divided by $a$ to its nearest lattice site.

In the product of two such averages, use independent samples even in a diagonal entry. Almost surely every one of the three coordinate lists of the resulting four points, two reflected, has no repetition. Thus (B1) applies. The four points have mutual distances bounded below in continuum units for the chosen balls. The Wick bound from [F1](../finite.md) and (V1) give an integrable constant bound on the normalized integrands. Dominated convergence followed by shrinking the balls proves the assertion. The independent averages are essential to this use of (B1).

Use an inversion about a point on the unit sphere followed by a translation and rotation carrying the interior of the unit sphere onto the half-space. This conjugates $I$ to the plane reflection. For example $x\mapsto (x-e_1)/|x-e_1|^2+e_1/2$ takes the sphere to the first coordinate plane and the first coordinate changes sign under $x\mapsto Ix$ while the others do not. It follows that
\[
                 \langle v(X),v(Y)\rangle=H(X,IY)\tag{B2}
\]
defines a real Hilbert space after taking formal spans, quotienting by the null space and completing. Both points of each pair belong to the open unit ball with the origin omitted, and are distinct. We use $\mathcal X$ for that open set of pairs. The function $v$ is smooth as a Hilbert-valued function. Indeed the squared norm of the difference of two difference quotients is expressed using mixed difference quotients of the smooth kernel. They have the requisite common limit, proving existence by completeness. Iteration gives all partials with inner products the corresponding mixed derivatives, and hence continuous.

## B3. Exact order of the centered inner products at small radii

For fixed $X,Y\in\mathcal X$,
\[
                  H(sX,IY)\asymp_{X,Y} s^E
                         \qquad (s\downarrow0),\qquad E=3-Y_{\rm th}. \tag{B3}
\]
Here $Y_{\rm th}$ denotes the exponent called $Y$ in (X1). To see this without any assumption on slowly varying factors, use the fixed-increment part of [X1](../exponents.md). For each fixed $b=2^j\ge1$,
\[
       \limsup_{k\to\infty}
       |\log(d_{2^k b}/d_{2^k})+E\log b|\le C
\]
with $C$ independent of $j$, by $|c_j-jY_{\rm th}\log 2|\le D$ and the preceding increment bound there. Finitely many small $j$ are harmless. Consequently for any fixed $0<a_1\le a_2$ the ratio $d_{\lfloor a_2 n\rfloor}/d_{\lfloor a_1 n\rfloor}$ is between constant multiples of $(a_1/a_2)^E$ for sufficiently large $n$ depending on the two parameters. The multiplicative constants are absolute by rounding each radius to nearby dyadics and using [A1](../lattice-inputs.md). There are at most two adjacent possible increments after rounding up the unrounded positive radii.

Now fix $s$ small. In (E1) the continuum pair sizes are comparable with $s,1$, and the diameter and the distances across groups are comparable with 1. After dividing the covariance by the two pair expectations, (E1) and axial comparison give order $d_R^2/(d_u d_w)$ where $R$ is the lattice diameter and $u,w$ the lattice pair sizes. This is between fixed multiples of $s^E$ in the lattice limit just proved. The constants are uniform over a small neighbourhood of $X,Y$. Apply this first at generic $sX,IY$ satisfying the coordinate condition in (B1), then pass by continuity. This proves (B3). The lower estimate will identify a nonzero atom at the bottom of the even pair spectrum.

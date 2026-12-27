# 64. Shorter correlations and independent inputs

**Proved, with Sections 65–66.** A second isotropic example gives **power laws** for the linewidth without the widely separated levels of Section 63. Use $d=2,3$ and $S$, the flow, the anchors and (62.1) of Sections 61–62 with **integer** $\nu$. At each anchor take just two offsets
$$
                       w_{j,\pm}=\pm a b_j u_j,               \tag{64.1}
$$
where $u_j$ is a uniform direction and $b_j$ has the density of $3/2+U/4$ using the original polynomial density in (28.8). These pairs of labels are independent from anchor to anchor and of the geometry. Take $a$ small and use balls of radius $a^{1+1/(2d)}$ and volume $f$. Use the smooth cutoffs of Section 34.2 in (62.1), with $0<K<1$ fixed sufficiently small before $a$. There are no other changes. All the point-process properties in Section 61 hold, by Sections 61–62, with pair lengths almost surely distinct. In addition (41.1) holds at all orders with stretched exponential decay.

* **Weak contrast.** The positive quartic density (41.2) holds for **every** $0<|p|<K/2$, for both equations. At each such fixed momentum, (43.1) holds with equality in the limit. This uses the full gap parameter we imposed. It makes no assertion about a larger accidental gap.
* **Fixed contrast.** For any prescribed $\lambda>-1$ different from zero, take $a$ sufficiently small. The scalar results (16.2)–(16.4) with $\Gamma=\kappa^{d+6}$ and the vector results (19.4)–(19.5) with $\Gamma=\kappa^{d+2}$ hold with strictly positive damping constants. Here $\kappa=|p|\downarrow0$. All transverse modes have identical response, by isotropy.

These are infinite-volume kinetic statements, at the scales and with the order of limits of those formulas. They do not assert (34.1) at fixed real frequency for this second example.

## 64.1 An implementation of the flow by independent inputs

To use Sections 19–23 we construct a version of the law by iid labels on integer cubes. It will have strong locality in probability. Its **output law** will be fully stationary and isotropic before any extra origin randomization.

First make a particular solution of (61.1) by routing within unit cubes. Each physical location is owned by its nearest parking site, with ties decided by the site's continuous mark. For each $y$ in a unit cube with center $c$, send $\nu\,dy$ from the owner of $c$ to the owner of $y$, via the owner of $(c+y)/2$. These are graph edges or stationary steps, since $2+\sqrt{3}/4<5/2$. Ignore stationary steps. In larger dimensions one could subdivide further. The outgoing divergence is $\nu$ times the number of cube centers owned, minus $\nu |C_v|$. Since $\nu$ is integral this solves the circle equations. The prescription is local and commutes with integer translations.

Add independent uniform circle circulations around **all graph triangles**, oriented by the site marks. This has the conditional law of Section 61.2. Here is a verification.

1. Every finite closed walk in the graph, as an integer edge chain, is a sum of triangle boundaries. Realize it by straight segments and cone the polygon to an arbitrary point in Euclidean space, keeping separate parameter triangles even for overlaps. Subdivide the parameter triangles compatibly with sufficiently small Euclidean mesh, using an even subdivision number on every side. Send each vertex of the mesh to a nearest site. The mesh triangles give graph triangles since $2+\text{mesh}<5/2$. Repeated vertices give the zero boundary. The boundary of the resulting chain follows the nearest sites of the subdivided original edges. On a single original edge each point of the first half has nearest site at distance $\le 1+5/4$ from the first endpoint. Fan that half to this endpoint, and the second half to the other endpoint. The triangle with the two endpoints and the site at the midpoint completes the comparison. Thus the original walk also has the asserted decomposition.
2. On any finite observed edge set $A$, every homogeneous circle solution of (61.2) is a sum of circulations around cycles of the finite contracted graph. Use a rooted tree there and eliminate the free coordinates one by one by their fundamental cycles, including loops. The remaining tree solution is zero. Each cycle lifts to a finite closed walk, joining endpoints inside each component by paths disjoint from $A$, also in the infinite component. By step 1 these circulations on $A$ are sums of projected triangle circulations. Therefore adding an arbitrary homogeneous solution on $A$ leaves the law invariant by translating finitely many independent uniforms. It is supported on the required affine system, so Section 61.2 proves the claim.

In particular no random orientation or phase of the auxiliary grid has to be shared between distant patches. The routing can change with the grid, while the conditional finite laws remain exactly the same.

Use one iid label per unit cube containing the Poisson offers on that cube for all times and independent marks for the retained sites, triangle circulations and anchors. For example give each accepted site its rank within the cube by increasing first coordinate and assign each triangle to the cube of its first vertex in mark order. Sort those triangles lexicographically by their marked vertices. These lists and the lists of anchors per cube have deterministic bounded lengths by packing. Supply enough independent slots, using fresh coordinates for each kind of mark. In particular assign $(u_j,b_j)$ by the rank of the **original anchor within its own cube**, independently of that selection, and reserve all unused slots. Thus these pairs are independent even before conditioning and can be varied with geometry held fixed. This gives an integer-shift-covariant map of iid labels. All rankings are local with a bounded enlargement, independent of the varying separations.

## 64.2 Locality in probability

Suppose two input configurations with the original marginals agree within distance $R$ of a unit cube, allowing dependence of the two. The geometry and current there and to distance $R/2$ agree except for probability $C e^{-cR}$. Indeed the parking stabilization argument of Section 61.1 applies to the common offers, with a union bound and fixed enlargement for the remaining steps. The two sets of anchors, including their order, and offsets agree in this region on this event. Section 62.2 gives changes at the given cube, allowing fixed enlargements, of at most $C e^{-c\sqrt R}$ in all corresponding center positions, since $\Omega(R)\gtrsim\sqrt R$. The same conclusions hold for the list at any one original anchor cube. The indicator discrepancy in cell $L^2$ on success is bounded by $C e^{-c'\sqrt R}$ by the volume estimate for translated balls. For (41.1) use independent exteriors for the two lists of cubes at distance $R$, keeping inputs through distance $R/3$ of the respective lists. The approximations are independent and the mean Lipschitz error is at most $C l e^{-c'\sqrt R}$ by the preceding estimates. This proves the claim including the required dependence on $l$. Nondegenerate indicator variance follows already from $0<2\nu f<1$ and full stationarity.

In particular for a single cube replacement the volume $d_j$ of the difference in $Q_j$, at distance $R$ from the replacement, satisfies
$$
                 \|d_j\|_{L^q}\le C e^{-c\sqrt R/q},\quad q\ge1 .
                                                               \tag{64.2}
$$
An analogous estimate applies to positions in a cube of original anchors if we count any discrepancy in the number, order or marks of corresponding anchors as cost one, and otherwise use the maximum center discrepancy clipped at one. For this latter estimate the marks refer to raw inputs at the anchor, not to its final position. In Sections 65–66 we separately use changes of just the $b$'s, for which the stronger deterministic estimates of Section 62.2 hold.

## 64.3 A variance test by changing the separation law

Fix a bounded real function $T$ of a direction, with $|T|\le d$. At every slot make the change $b\mapsto b+sT(u)$, for small $s$. This changes neither the current nor (61.3). If $g$ denotes the density of $b$, define the mean-zero score in input cube $l$ by
$$
        S_l=-\sum_{\text{all slots in }l} T(u)\frac{g'(b)}{g(b)} .
                                                               \tag{64.3}
$$
Use independent slot variables, even on unused slots, and define the ratio to be zero where $g=0$. The scores are iid square integrable, since the polynomial vanishes to order 80 at either endpoint. Translation of $g$ is differentiable in $L^1$, with derivative $-g'$ by the fundamental theorem of calculus.

Let $Y_l$ be integer translates of a bounded observable whose change under bounded changes in the $b$'s of a single cube is bounded by a deterministic summable sequence in the distance to cube $l$. Assume also uniform convergence upon changing only $b$'s arbitrarily far away, as will follow from the same kernel majorants in our applications. Let $\mathbb E_s$ denote expectation with the changed slots. Then
$$
       \left.\partial_s\mathbb E_s Y_0\right|_{0}
                =\sum_l\mathbb E [Y_l S_0] .                   \tag{64.4}
$$
Indeed telescope translations of the conditional densities one cube at a time. The $L^1$ norm of each density change is $O(|s|)$ uniformly, including the fixed number of slots, and the change integrates to zero. Subtract the observable with that cube's $b$ inputs fixed at their reference values. This bounds each term by $C|s|$ times the summable change bound. At each fixed step the preceding finitely many density translations converge in total variation. The tail uniformity justifies the infinite telescoping. Differentiation and translation of each term give (64.4).

If the centered variance per unit volume of the $Y$ sums exists, it is at least
$$
        |\partial_s\mathbb E_s Y_0|_{s=0}^2/\mathbb E S_0^2
                                                               \tag{64.5}
$$
when the denominator is positive. More explicitly the numerator is the squared modulus of the derivative at zero. Apply Cauchy–Schwarz to the two centered sums over the same box, divide by the volume in each covariance, and use (64.4) with triangular weights tending to one. This argument works for complex $Y$.

**Numerical.** [check_mixing.py](../scripts/check_mixing.py) and [output](../data/check_mixing.txt) test the path routing, triangle generation on a local patch and score identity. On a finite torus the two global winding cycles in the planar test are missing from the triangle span. The infinite-space proof above fills **finite** closed walks, and uses no periodic identification.

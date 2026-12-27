# 61. Isotropy and mixing without a lattice phase

**Proved.** We now give an isotropic version of the bulk results at real frequencies. In $d=2,3$, at any prescribed admissible fixed contrast, there is a law with **all** of the following properties.

* It is invariant under translations and the full orthogonal group. Its translation action is mixing, even on the underlying marked probability space. It has no sample periods. The centers are uniformly separated and relatively dense. Their centered diffraction is absolutely continuous with an **open gap** about zero.
* The inclusions are identical disjoint balls. The conclusions of (28.1)–(28.6), (32B.1)–(32B.2) and (34.1) hold, with constants given by the same formulas evaluated for this law. The transverse inverse loss is scalar, positive at the exact dispersion crossing for **every** sufficiently low positive real frequency, for all directions. There is spatial decay of the mean outgoing response at each such frequency. The entire stationary operator (8.3) has purely absolutely continuous spectrum on that low positive interval for each momentum.

Sections 61–62 prove the point-process assertions, also in every $d\ge2$. Section 63 applies Sections 28–37B to prove the wave assertions. The distinction there between coherent extinction and physical localization remains essential. The hierarchy can introduce extremely long higher correlations. The probability law is fixed as the medium fills space and the frequency varies.

**Context.** See M. Björklund, [arXiv:2607.25616v1](https://arxiv.org/pdf/2607.25616v1), Theorems 1.1–1.2 and the question following Corollary 4.7 on a weakly mixing translation action in dimension at least two. The process below gives a mixing example for that question. The one-dimensional converse in that paper explains why the dimension matters. See also his [arXiv:2608.16547v1](https://arxiv.org/pdf/2608.16547v1), Theorem 1.2 and Section 1.3 on general realizations with suppression of any given finite order, including the use of integer counts in bounded cells. Here we use a random circle flow for the integer counts and an exact low-frequency correction. Our argument for the example is self-contained. We make no priority claim.

## 61.1 A saturated packing

Use a homogeneous Poisson input of intensity one on $\mathbb R^d\times(0,\infty)$. Visit its points in time order, retaining a point if it is farther than one from all previously retained points. By this we mean the following consistent local rule. For offers by time $T$ in a bounded region $D$, follow all paths of strictly decreasing times with spatial steps of length at most one. The expected number of paths of $n$ steps is
$$
              |D|\,|B_1|^n T^{n+1}/(n+1)! .
$$
This follows by integrating over distinct ordered offers, or by conditioning on the Poisson count in the $n$-neighborhood up to time $T$, using the factorial moments from the Poisson series. Thus almost surely the backward graph is finite, by local finiteness and the bound for long paths. The decision rule on it is unique and compatible as $D,T$ increase. We take the union over countably many boxes and integer $T$. Write $S$ for the retained spatial points. They have mutual distances greater than one and every location is within one of $S$, since the offers are dense and any nonempty open uncovered region would admit an accepted offer. The covering assertion uses local finiteness of $S$. Ties, including time ties, have probability zero. This is an isometry-equivariant construction.

We record why local observations on $S$ are determined up to error probability $C e^{-cR}$ from the Poisson input within distance $R$ of a unit cube. This is the parking stabilization argument of Schreiber, Penrose and Yukich, [arXiv:math/0610680v2](https://arxiv.org/pdf/math/0610680v2), Lemmas 3.3–3.4, and Gloria and Penrose, [arXiv:1203.1140v1](https://arxiv.org/pdf/1203.1140v1), Lemma 2.4. Here are details with an elementary path bound.

Use a unit-cube grid for the proof. For one cube, consider all assignments by time $T$ of accepted or rejected to offers in the cube and its closed distance-two collar. Require the accepts to have mutual distances greater than one, and every rejection **in the cube** to have an earlier accept within one. Declare the cube good if the closed unit balls about the accepts cover the closed cube in every such assignment. This event is local, increases in $T$, and has probability tending to one. Otherwise take a diagonal sequence of failing assignments up to increasing integer times, constant eventually on each finite time prefix. The limit has only finitely many accepts by packing. Every offer in the cube is either accepted or covered, so the closed cube is covered by density. Already a finite prefix covers it, a contradiction.

After $T$ no offer in a good cube can be accepted. Join cubes at mutual distance at most one. This graph has bounded degree $D_d$. In each self-avoiding path of length $n$ one can greedily select at least $(n+1)/C_d$ cubes with disjoint collars, since a collar meets only boundedly many others. Thus the probability of any all-bad such path from a specified cube is at most $D_d^n\mathbb P(\text{bad})^{(n+1)/C_d}$. Take $T$ large and fixed. Except with exponentially small probability the bad component of the cube in question is confined to distance $R/3$ and has only a boundary of good cubes there or one step farther. A good starting cube needs no component. For offers through time $T$ in this neighborhood and the boundary, the decreasing-path estimate, with an $O(R^d)$ starting volume, confines their dependence within distance $R$ except with exponentially small probability. Subsequent decisions in the bad component can be made with just these earlier decisions and the offers in that component. This proves the local assertion, including for restrictions of the input to a large box, since the same interior collars are present. A union bound works for finitely many cubes. The same estimate holds with independent marks carried by the accepted offers.

## 61.2 Integer counts by a random flow

Use the Voronoi cells $C_v$ of $v\in S$, ignoring ties in volume integrals. They contain $B(v,1/2)$ and lie in $\overline B(v,1)$. Only sites within distance two matter. Join all pairs within distance $5/2$ by an edge. Degree is at most $\Delta=6^d$ by the disjoint half-balls. The graph is connected by following continuous paths and picking a nearest site at each step of length $<1/2$. The following stronger property will be used. For any ball, all sites outside its enlargement by three are connected through sites outside the ball. Indeed the exterior of the enlarged ball is path connected for $d\ge2$ and the same sampling works. This also holds for the complement of two such enlarged closed balls separated by positive distance. In particular there is a single unbounded component after removal of finitely many edges.

Let $\nu$ be any constant with $\nu |B_{1/2}|>2+\Delta/2$. Conditional on this geometry put a flow $F$ on the edges, antisymmetric modulo one, satisfying
$$
       \sum_{w\sim v}F_{vw}=-\nu |C_v|\pmod 1 .                \tag{61.1}
$$
We use uniform measure on this affine system. The next description proves existence, uniqueness of the uniform choice, measurability, and the precise local independence used here. Independent continuous marks at the sites may orient the edges for coordinates and for lifting each flow into $[-1/2,1/2)$ in that orientation, with its negative in reverse.

For a finite set $A$ of observed edges delete them from the full graph. On their variables impose one equation per **finite** component $U$ of the remaining graph,
$$
        \sum_{v\in U,w\notin U,\{v,w\}\in A} F_{vw}
                        =-\nu\sum_{v\in U}|C_v|\pmod1 .         \tag{61.2}
$$
The graph of components and observed edges is finite connected, including the one infinite component, allowing loops and parallel edges. Give independent uniform circle values to the edges outside any spanning tree. Solve the remaining variables from leaves to the root at the infinite component. This prescription is invariant under addition of any solution of the homogeneous equations, and unique with that invariance since in the free coordinates translation by an independent uniform point gives product uniform law. In particular it is tree independent.

If $A\subset A'$ the projection onto $A$ is surjective between the two affine systems. Inside each old component use the new observed edges there to solve the refined equations along a tree, with consistency of the final equation in a finite old component exactly (61.2). This proves surjectivity and the same assertion for differences. The induced measure has the required invariance, hence the finite laws are consistent. Equivalently enumerate the locally finite edge set in expanding boxes and use this same tree construction conditionally on each preceding set, putting new independent circle variables on free coordinates. This constructs the joint law and gives (61.1) by observing the entire star of each vertex. Graph decisions for (61.2) are measurable, as is the sequential sampling. The prescriptions of the finite laws show equivariance of the probability kernel independently of any enumeration.

For edges in a ball of radius $R$ the components relevant to (61.2) can be found within that ball enlarged by a fixed constant. All sites past the enlargement by three are in one exterior component by the path property. Explore up to the first such sites and identify them to the root, allowing the extra edge and Voronoi radii. For two balls sufficiently far apart the same argument with two obstacles shows that the finite components in their union are the separate ones, with all other sites connected to the same root. Equations (61.2) therefore separate and the joint conditional law is a product. More explicitly, for balls with gap greater than 30 the two enlargements by ten are disjoint and suffice for this argument. These conclusions also hold for finitely many suitably separated balls by the same paths.

Using the real antisymmetric lifts define
$$
                N_v=\nu|C_v|+\sum_{w\sim v}F_{vw}\in\mathbb N .
$$
These counts are bounded above by $N_*=\lceil \nu|B_1|+\Delta/2\rceil$ and bounded below by two. Inside $B(v,1/4)$ put $N_v$ anchors, by taking the first $N_v$ points of a fixed list of $N_*$ distinct points in $B(0,1/4)$, independently rotated or reflected by a uniform orthogonal frame and translated by $v$. Frames can be made by orthonormalizing the columns of a standard Gaussian matrix. Distinct anchors have a common positive lower separation $\sigma$ and form a net of covering radius at most $5/4$. Denote them by $x_j$, with $j$ an index only. Put independent additional marks at each anchor, including an independent uniform orthogonal frame. Use as many countably indexed coordinates as needed, given independently of the geometry.

## 61.3 A bounded current

Write $\mu_0=\sum_j\delta_{x_j}$ and for a displacement $u$ let
$$
       C(x,u)=u\int_0^1\delta_{x+t u}\,dt ,
       \qquad \operatorname{div} C(x,u)=\delta_x-\delta_{x+u}.
$$
There is an isometry-equivariant vector measure $J$ with
$$
       \operatorname{div}J=\mu_0-\nu\,dx,\qquad
                   \sup_y |J|(B(y,1))\le C .                   \tag{61.3}
$$
Take the sum of the following currents.

1. Each anchor sends one unit along the straight segment to its parent $v$.
2. Each $v$ sends $\nu\,dy$ along segments from $v$ to $y\in C_v$.
3. Each oriented edge $(v,w)$ carries $F_{vw}$ from $v$ to $w$, counted once.

The divergences add to (61.3) by the formula for $N_v$. The uniform variation bound follows from the geometry, the bound on counts and the bounded lengths. The measures in (61.3) on any ball are determined from the marked geometry and flow on a fixed enlargement. This construction does not use a global phase or global frame.

## 61.4 Spectrum of the underlying action

On the probability space of the marked accepted points, flows and marks, bounded functions of data in a bounded region have correlations with distant translates equal to the product of the means up to $C e^{-c|x|}$. Indeed first condition on sites and orientation marks. The conditional laws for the two sets are independent and determined from fixed enlargements as in Section 61.2. Replace the geometry in these enlargements by the local calculations of Section 61.1 using disjoint inputs. On exceptional events use boundedness. For growing observation balls the error is bounded by their total number of covering unit cubes times $C e^{-cD}$ if the gap $D$ between balls is large. This argument allows all the independent marks in the regions. The local functions are dense in $L^2$ by approximation from increasing bounded regions, so the whole action is mixing.

Here is also a direct Fourier justification of absolute continuity and the use of $D$ from (8.3). Translations act by a strongly continuous unitary group $U_x$ on $L^2$. For instance encode edges by their midpoint, displacement and marks, and vertices by their positions and marks. Bounded continuous functions of finitely many integrals of continuous compact spatial tests with bounded continuous mark factors are dense by simple-function approximation of counts on generating rectangles, choosing sets with null boundaries. They give continuity by local finiteness and bounded convergence. The space is separable by the same argument.

For a centered bounded local $h$, the correlation $c(x)=\langle h,U_x h\rangle$ is integrable. Its Fourier transform is nonnegative by testing $\|\int f(x)U_xh\,dx\|^2$ with Schwartz $f$, and has integral $c(0)$ with measure $(2\pi)^{-d}dq$ by Gaussian cutoff and continuity. Thus the closed span of translates of $h$ has the Fourier representation with this density, sending $U_xh$ to $e^{iq\cdot x}$. Density of the exponentials follows by Fourier uniqueness for finite measures. For the full centered space one can map it injectively into a countable direct sum of such spaces by taking $2^{-j}$ times its orthogonal projections to the cyclic spans for a dense family $h_j$. The bounded map $B$ so obtained intertwines translations. The map $(B^* B)^{1/2} f\mapsto B f$ is isometric on a dense domain by injectivity, and intertwines since the square root commutes with all translations by polynomial approximation. Its extension thus identifies the space with a reducing subspace of a representation with absolutely continuous measures. Multipliers act there by restriction, since a projection commuting with exponentials commutes first with smooth Fourier tests by integration, then with bounded measurable functions by bounded approximation. Add the constant sector at zero. This proves all the required representation properties without a lattice suspension.

Any stationary equivariant uniformly separated output of this construction has absolutely continuous centered diffraction. Indeed its centered convolution with any smooth compactly supported test evaluated at zero belongs to this centered $L^2$ space. The spectral density of the convolution corresponds to multiplication of diffraction by the modulus squared of the Fourier test, by the covariance definition. One can use a sequence of approximate identities to cover frequency space, or a Gaussian which never vanishes and still gives a bounded statistic. This argument allows arbitrary nonlocal dependence on the input. Mixing of the output also follows by pullback.

**Numerical.** [check_isotropic.py](../scripts/check_isotropic.py) and [its output](../data/check_isotropic.txt) check the Voronoi bounds, integerization, invariance of the constraints under circulations, and sampling for finite saturated examples. On the torus the root equation is consistent when the total mass is integral. The tests use a density chosen from the actual degrees and volumes there.

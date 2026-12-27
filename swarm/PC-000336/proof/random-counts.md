# A packing with random counts and continuously random centers

**Proved.** Here is a stronger variant of the equal-sphere result. It also avoids the need to assign a fixed occupied subset of the microgrid. Use the notation of [the packing proof](packing.md) and the estimates of [Theorem L](localization.md). Only a **probability** of high filling is prescribed locally. The allowed finite configurations are the same in both kinds of region.

## 1. Two local laws

Consider a unit microcube, to be scaled later to side $h$. With probability $p$ take eight balls, otherwise one. Given the count draw the ordered centers uniformly on the subset of $[3/20,17/20]^{3n}$ with all pairwise distances $>1/4$, by rejection. It has positive volume, as one sees near the eight points with coordinates $1/4,3/4$. Use radius $1/10$, and independently uniform scalar permittivities $1+D_0 t$, $0\le t\le1$. The law is invariant under cube symmetries. All microcube packets are independent, before the large-scale deformation. The two possible values of $p$ are $1/10$ and $9/10$.

For each stationary suspension of a homogeneous choice of law, the proof of (24) applies verbatim with an i.i.d. **packet** as the mark. Let $c_1,c_2$ be the effective scalars in increasing order of $p$. For $v=4\pi/(3\cdot10^3)$ the single-ball volume fraction, harmonic and arithmetic bounds give
$$
 c_1\le 1+1.7vD_0/2,\qquad c_2\ge1+7.3vD_0/4.
$$
Indeed the mean count is $1+7p$, and the uniform marks give the bounds used in Section 3 there. Thus $c_2/c_1>1+D_0/1000$. The binary mask construction in Section 4 there applies to $1,c_2/c_1$ since $(\pi/48)D_0/2000>D_0/10^5$. Multiply the mask by $c_1$, scaling all frequencies by $1/\sqrt{c_1}$. This gives an integer-period **comparison** with values $c_1,c_2$ and a complete gap. Choose the rational interval data there with the additional slack $d\le D_0/1024$.

Use the low and high laws in the corresponding voxels of the mask. Apply exactly the block construction and (25) from Section 5, now in **all** voxels, and with $M=8 h^{-3}$ and $\rho=1$ in (5). Take $h\le 1/(10^4 F)$. The proof by (22) gives (6) for this joint law of centers, counts and scalar marks before deformation. It does not assert that a torus is typically gapped conditional on every set of centers.

## 2. The response estimate without a common pointwise comparison

We record the exact modification of Theorem L being used. After conditioning on a large-scale environment, the cell packets, including geometry, must be independent. Restricted $Q$ must depend only on that environment and on geometry within the cell. Its smallness bound is unchanged. Require (6) averaged over the packets, conditional only on the large-scale environment. For (9)–(12) we may further fix all geometry. Conditional on this geometry there are at most $M$ independent bounded-density scalar marks per cell, entering affinely with nonnegative coefficients, and $Q$ is now fixed. It suffices to prove the second inequality of (10) for the sum $V$ of the coefficients. No other step in Theorem L uses (3) or the pointwise comparison with $\sigma$. In (14) use independence of the full packets on disjoint boxes at the first conditioning level, where (6) holds. In (12) one can condition further since (11) will be uniform. All passages to infinite space use uniform bounds. These observations prove this form of the criterion once the response is checked.

In the present case the scalar for fixed centers is $1+D_0\sum_i t_i 1_i$, and $V=D_0 1_U$ for $U$ the union of the balls. The labels $i$ enumerate the balls. We verify the response on every finite test torus. Write $\|\Psi\|_W=1$ and $m_E=\|1_U E\|_2$. Testing the two first-order equations gives equipartition of the weighted norms, so $1/\sqrt 8\le\|E\|_2\le1$ and $\|H\|_2\le1$. Let $E_T$ be the ordinary divergence-free projection including constants. Then
$$
 \|\nabla E_T\|_2=2\pi\|CE\|_2\le 20 F,\qquad
 \|E-E_T\|_2\le 2\kappa+2m_E,\qquad \kappa=d/(4F).
$$
The second bound follows by projecting $\varepsilon Q E$ onto gradients, where it vanishes, and using $\|\varepsilon-1\|\le D_0\le1$ on $U$ and zero change elsewhere.

In each microcube the fraction in $U$ is at least $v>1/256$. Approximate $E_T$ by its microcube averages. The $L^2$ error is at most $h\|\nabla E_T\|_2$ by the cube Poincaré inequality (expand by even reflections in the cosine basis). For the piecewise constant averages the full norm is at most 16 times the norm restricted to $U$. Thus
$$
 \|E\|_2\le16m_E+17\|E-E_T\|_2+17 h\|\nabla E_T\|_2
 \le50m_E+34\kappa+340hF .
$$
Since $\kappa\le1/4096$, this implies $m_E\ge1/200$. The quotient in (10) is at least
$fD_0/(2\cdot200^2)\ge dD_0/40000\ge d^3/(1024F^2)$.
This proves the required replacement. In particular even the longitudinal electric field is included in the local mass estimate.

## 3. Physical coordinates

Use $\Phi_0$ of (28) as the large-scale environment. Move each reference center $y_i$ to $\Phi_0^{-1}(y_i)$ and use radius exactly $h/10$ in physical space. In the coordinate proof flatten $\Phi_0$ by the same rule as in Section 7 of the packing proof, with inner radius $h/10$ and outer radius $3h/25$, using the cubic interpolation on that annulus. The derivative of the unit-scale cutoff is bounded by 75. The corrected derivative differs from identity by at most $10\epsilon$, where $\epsilon=12/R_0$. Center separations are at least $h/(4(1+\epsilon))$, so the outer neighborhoods are disjoint. Their images by either map stay strictly within the corresponding reference microcube because every center has clearance at least $3h/20$. The two maps agree outside these neighborhoods and take each neighborhood onto the same image by bijectivity. Thus, conditional on $\Phi_0$, calculating $Q$ anywhere in a conventional reference cell requires only geometry drawn in that cell. The singular value estimate gives $\|Q-I\|\le 100\epsilon<d/(4F)$. This proves all the required independence and weight assertions. No interface term in Maxwell's equations has been dropped.

Spectral occupation follows as in Section 7 of Theorem L. There are at most $8h^{-3}$ scalar marks per cell, and the probability of bringing all of them near zero in any fixed finite box has a positive lower bound independent of its geometry. This is one way the random medium has full positive spectrum even though a comparison gap is used.

The stationarity and mixing proof in Section 7 of the packing proof applies with one packet per microcube. The integer relabeling preserves the laws since the probability mask has period one. Distant observations use disjoint packets. For continuous compactly supported position tests the local packet expectation depends continuously on the phase and increments by dominated convergence. This argument changes only the conditional expectation in that proof. The process is anisotropic.

## 4. Geometric conclusions

* There is almost surely no periodic subset of centers with a nonzero translation period. Conditional on the counts and large-scale environment, each triple of distinct centers has an absolutely continuous joint distribution. The change of coordinates is a differentiable bijection with Jacobian bounded away from zero. The probability of any given triple forming an arithmetic progression is zero. Use countability. Also all marks almost surely differ.
* Number variance in a large ball is bounded below by a positive constant times volume. Conditional on $\Phi_0$, all microcubes contained in the image of the ball have independent counts of variance $49p(1-p)=4.41$. They are independent of the boundary contribution. That image contains a ball of radius at least $1-\epsilon$ times the original radius, giving the bound by counting whole microcubes and using conditional variance.
* No bounded-displacement bijection to a periodic point set exists. For every integer size there are almost surely patches of that size consisting solely of one-ball packets, and others solely of eight-ball packets. This follows by independent disjoint trials, with each prescribed count having probability at least $1/10$. In physical balls of arbitrarily large radius inside the respective patches, the upper one-ball number density is at most $(1+\epsilon)^3/h^3+o(1)$ and the lower eight-ball density is at least $8(1-\epsilon)^3/h^3-o(1)$. Indeed the reference image lies between the two corresponding balls, and partial-packet counts are bounded using the enclosing and enclosed balls with one microcube diameter added or subtracted. A periodic locally finite point set of finite density has the same limiting density in all large balls uniformly in center by counting fundamental domains. A bounded displacement changes the radii in that comparison by only a fixed additive constant. Even a global change of scale followed by a map with all distances between 0.9 and 1.1 times their old values, and then bounded displacements, could give a ratio at most $(1.1/0.9)^3$, smaller than the ratio just proved.

This variant removes a periodic array of occupied sites, including its bounded-displacement versions. The generation law uses a hidden, gently strained, spatial modulation of probabilities. It does not cover an unmodulated fluid of identical particles.

## 5. Effectiveness

For this variant one can use the stage search of Section 6 of the packing proof, enumerating a unit-period pattern of the two probabilities at microgrid pitch $h=1/m$, with $h\le1/(10^4 F)$, $d\le D_0/1024$. Only the finite-torus probability test (6) is needed, since Section 2 above replaces (10). For each count choice subdivide center and mark coordinates on the unit cubes into rational boxes, retaining the prescribed count probabilities. The allowed-center domain has positive volume and boundary of measure zero, being cut by finitely many planes and spheres in the position variables. Inner and outer rational box sums for its volume converge, with inequalities decided by interval bounds on squared distances. Use lower bounds on the probability of the certified good boxes, dividing by upper bounds on the conditioning volumes. For every trial parameter box strictly inside the allowed domain, one can test (26) uniformly by enclosing the ball Fourier coefficients over the box, including the center phases. The positive margin in the proof of (25) and continuity of these **finite** matrices ensure termination. More explicitly the event of no spectrum in $J_{5d}$ is covered by open parameter neighborhoods with strict finite certificates of exclusion of $J_{3d}$, apart from boundary-null sets. A finite collection covers more than the required probability by continuity of measure from below. Refinement certifies their compact inner subsets. The dyadic input convention and (27) apply with radius $f/(10m)$ in wavelengths. Thus no computed or assumed value of a stochastic effective tensor is needed as input to the search.

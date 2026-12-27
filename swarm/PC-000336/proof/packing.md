# Weak contrast, including a stationary mixing packing of equal spheres

**Proved**, using the supplied PC-3620 theorem. The uniform-mark construction below is separate from the dilute law (8) in [Theorem L](localization.md). In particular it does not require making the probability that a sphere has a large fluctuation very small. This is a designed correlated point process. Its relation to a crystal is specified in Section 7.

## 1. Starting a gap, and changing the material

Take a positive contrast allowance $\delta$. Choose the largest dyadic power $D_0=2^{-l}\le\min(1,\delta)$ with integer $l\ge0$. Our ball marks will have permittivity $1+D_0 t$, $t$ uniform on $[0,1]$.

Use Maksim Krutikov's [Physics Commons PC-3620, #1202](https://github.com/OpenRSI-Foundation/physics-commons/issues/1202), root declaration
**bcc_arbitrarily_small_contrast_at_high_bands**,
with positive minimum band and allowance $D_0/10^5$. We spell out the spectral translation, following also the supplied independent Zhang–Cui review. In reduced coordinates $q_m=B(k+m)$ with $B$ the matrix with zeros on the diagonal and ones elsewhere. The physical direct lattice has basis $B^{-T}=\mathbf 1\mathbf 1^T/2-I$. The image of the integer triples consists of the integer and the all-half-integer triples together. The inclusion in one direction follows by parity of the sum and in the other by multiplication by $B^T$. The inverse permittivity is used in the magnetic form. For transverse Fourier vectors,
$$
 c^{-1}\sum_m |q_m|^2 |u_m|^2\le Q_k(u)\le\sum_m |q_m|^2 |u_m|^2 .
$$
This follows from Parseval with normalized cell measure and the transverse curl identity. Finite supports are form dense by truncation, and the form embedding is compact. The condition at zero momentum retains exactly two mass-orthogonal zero directions, leaving all positive frequencies unchanged. Thus the two uniform ranks in the Lean statement give
$\lambda_n(k)\le {\rm lo}<{\rm hi}\le\lambda_{n+1}(k)$
for the squared frequencies in our convention. Indeed if the last inequality failed, truncating the first $n+1$ eigenvectors would preserve independence and the strict upper margin, a contradiction. See the min–max references in Theorem L. Use an interval strictly inside the square-root gap away from zero.

A conventional unit cube already has integer periods. Its fibers split into two copies of the primitive problem, since the reciprocal even-sum triples $B\mathbb Z^3$ have index two in $\mathbb Z^3$. The scalar multiplication commutes with the half-translation, separating the two cosets. Reindexing each gives precisely a shifted phase of the primitive problem. In general a unit-period problem decomposes by the unitary Fourier series in the cell index (componentwise on $L^2$). On smooth inputs the derivative becomes the derivative with Bloch shift after removing the phase. Density in the curl graph and the bounded uniformly invertible weight give the decomposition of (1). A fiberwise distance from the spectrum bounds the norm of the direct-integral resolvent by its reciprocal. An integer-side torus uses a finite set of those phases. Conversely a Bloch eigenfield can be cut off over large cubes as in Theorem L, Section 7, using its periodic energy density. This also proves spectral inclusion at a single exceptional phase.

We need a stability observation. If scalar dielectrics in $[1,c]$ on the same cell converge in $L^1$, each fixed band converges uniformly in phase. At one phase use finite trials for the limsup. For the liminf take the first $j$ orthonormal eigenvectors along a subsequence attaining it. Uniform form bounds give a subsequence converging strongly in mass and weakly in curl for all $j$. Multiplication by $\varepsilon_i^{-1/2}$ converges strongly on $L^2$ by boundedness and convergence in measure, so the weighted curls converge weakly. Lower semicontinuity on every fixed linear combination proves the liminf by min–max. To pass to all phases use the rotation argument of Zhang–Cui. Rotate the transverse planes of nonzero $p,q$ by the proper rotation $R$ taking $\widehat p$ to $\widehat q$ through their angle. Choose any perpendicular axis for antipodes. Then
$$
 q\times R u-p\times u=(|q|R-|p|I)(\widehat p\times u),
 \qquad \big\||q|R-|p|I\big\|=|q-p|.
$$
The latter follows from the rotation eigenvalues. With a zero vector use any isometry of the prescribed two-planes. Mode by mode this gives a mass unitary. Parseval, $\varepsilon^{-1}\le1$, the triangle inequality and min–max give Lipschitz constant one for ordered frequencies in physical reciprocal coordinates. A finite net proves the uniform assertion. In particular one can use rational voxel values in the starting gap, allowing extra periods. Uniform continuity of the two bands also precludes a rank change over the connected reciprocal cell. Approximation by voxel averages follows first for continuous functions and then by $L^1$ density.

Consequently there is an integer-period voxel material with values in $[1,1+D_0/10^5]$ with a strict complete gap. This step alone provides a starting point for (8). We also derive an equal-sphere realization below. None of this uses an asymptotic gap-width estimate in the Lean source.

## 2. Two complementary tests for fine mixtures

We give the homogenization argument since a weak limit of scalar coefficients alone generally gives the wrong electromagnetic operator. For the rest of this proof, a **block** is a cube. On a block $U$ with scalar material $e\in[1,2]$, define symmetric matrices by
$$
 \begin{aligned}
 p^*A_U p&=\inf_\phi\fint_U e\,|p+\nabla\phi|^2,\\
 p^*B_U p&=\inf_w\fint_U e^{-1}|p+\operatorname{curl}w|^2 .
 \end{aligned} \tag{21}
$$
Potentials are smooth compactly supported, scalar in the first line, vector in the second. Equivalently take the $L^2$ closures of their indicated derivatives. The formulas are squared distances in weighted Hilbert spaces. The constant tests and zero mean of derivatives give $I\le A_U\le2I$, $I/2\le B_U\le I$. This notation $A_U,B_U$ is local to the packing proof. On a tiling of a block each matrix is at most the volume-weighted average from the tiles, by pasting compactly supported trials. All these quantities are measurable, using countable dense trial families.

**Local passage lemma (proved).** Consider a fixed unit-period piecewise constant scalar $\sigma_0\in[1,2]$ on finitely many cubical voxels per cell. For a sequence of materials $e_i$ suppose on every fixed bounded region, for all sufficiently large $i$, the region is covered by disjoint blocks (up to faces) inside the constant voxels, with maximum side tending to zero. On each let
$$
 A_U(e_i)\le(\sigma_0+\eta_i)I,\qquad
 B_U(e_i)\le(\sigma_0^{-1}+\eta_i)I,\qquad \eta_i\to0. \tag{22}
$$
The block coverings may differ with $i$. For uniformly bounded-support $L^2$ fields $u_i\rightharpoonup u$, $v_i=e_i u_i\rightharpoonup v$ with bounded curls of $u_i$ and bounded divergences of $v_i$ in $L^2$, one has
$$
 v=\sigma_0u,\qquad
 \int e_i|u_i|^2\ \longrightarrow\ \int \sigma_0|u|^2 . \tag{23}
$$
Here supports lie in a common bounded set.

To verify this, extend by zero where necessary and work in a larger fixed periodic cube. For any two weakly converging fields with respectively bounded curl and divergence, their integrated inner products converge to the inner product of the limits. Indeed the high transverse modes of the first and high longitudinal modes of the second have norm bounded by a constant over the Fourier cutoff. Separate into low and high modes and use Cauchy–Schwarz. This is all the compensated compactness needed.

For any smooth compactly supported vector $p$ take its block averages, extended by trials of the second line of (21) within error tending to zero in the total integral. Use only blocks meeting its support and set the test to zero outside. The resulting field $p_i$ has uniformly bounded norm, weak limit $p$, and
$\limsup_i\int e_i^{-1}|p_i|^2\le\int\sigma_0^{-1}|p|^2$.
The added curls are divergence-free when extended by zero. They have zero mean on each shrinking block and bounded total norm, so converge weakly to zero by testing against smooth functions. The uncorrected block averages converge strongly. Hence $\langle p_i,u_i\rangle\to\langle p,u\rangle$ by the preceding inner-product argument for the added curls. Completing a square gives
$$
 \liminf_i\int e_i |u_i|^2
 \ge 2\operatorname{Re}\langle p,u\rangle-\int \sigma_0^{-1}|p|^2.
$$
Take the supremum over $p$ to get the bound $\int\sigma_0|u|^2$. Use the first line of (21) with the roles exchanged to bound the same liminf below by $\int\sigma_0^{-1}|v|^2$. But the common energy converges to $\operatorname{Re}\langle u,v\rangle$ by the integrated inner-product argument. Adding the bounds gives $\|\sqrt{\sigma_0}u-v/\sqrt{\sigma_0}\|^2\le0$. This proves (23). The statement applies also to the constant magnetic weight one.

**Uniform spectral consequence (proved).** If $\sigma_0$ has a complete gap, every compact interval strictly inside it is eventually free of torus eigenfrequencies of *all* tiled media satisfying (22) with sufficiently small maximum side and tolerance. Tori can have arbitrary integer sides with arbitrary twists, including the one-cell Bloch problems. The tiling respects the reference voxels also under continuation of the torus. To see the required uniformity, suppose otherwise with both bounds tending to zero. Quasiperiodically extend each exact eigenfield at $f_i\to f$ to all space. Its energy density is periodic. Multiply by a fixed smooth cutoff translated and scaled to radius $R$ and normalize in weighted norm. For some translate the resulting residual in (1) in unweighted pencil form $(D-f_i W_i)\Psi_i$ is at most $C/R$ in $L^2$, and the two weighted divergences are each at most $C/R$. In fact the derivative errors are bounded by a fixed constant times the $L^2$ norm of $|\nabla\chi_R|\Psi$ before normalization. Integrate squared bounds and the squared cutoff norm over the translation torus. The quotient of integrals is $O(R^{-2})$ by Fubini, and a translate with nonzero denominator realizes at most twice it. This uses bounded weights only. Translate the field and coefficients by integer vectors to put the support in a common bounded cube for this fixed $R$. The test (22) still holds with the same $\sigma_0$.

Pass to weak limits of the normalized fields and their weighted fields. The unweighted curls are bounded by the equation. By (23) the limit has weight $\operatorname{diag}(I,\sigma_0 I)$, unit energy, and residual at most $C/R$. The distributional equation puts the limit in the operator domain. Taking $R$ sufficiently large contradicts the reference resolvent bound at the compact interval. This proves the consequence. For scalar periodic approximations it is enough to use the one-cell assertion. In this argument one does not impose periodicity of the microscopic realizations within the large test box.

## 3. The two block tests can be met

**Proved.** We first construct an effective scalar $c_e$ for the following auxiliary material at unit microscopic pitch. Put a ball of radius $1/4$ at every point of a cubic grid. Each has scalar $1+D_0 t_i$, with independent $t_i$ uniform on $[0,1]$, and the rest has scalar one. In this section the grid origin may be uniform on a unit cell. We prove
$$
 1+D_0/100\le c_e\le1+D_0,\qquad
 \limsup_{b\to\infty}\mathbb E A_{[0,b]^3}\le c_e I,\quad
 \limsup_{b\to\infty}\mathbb E B_{[0,b]^3}\le c_e^{-1} I. \tag{24}
$$
In the expectations the cells are aligned with the cube, with centers at half-integers and $b$ integral. The limsup is in quadratic forms, equivalently eventual upper bounds with any positive scalar slack. A periodic version for fixed identical ball values is also needed.

Here are details of a stationary variational proof. Use product measure on the marks and normalized Lebesgue measure on the phase. The action of translation advances the phase modulo the unit lattice and reindexes marks when lattice faces are crossed. Equivalently evaluate the marked medium at a moving observation point. These measure-preserving translations $U_x$ are strongly continuous on $L^2$ by approximation with bounded continuous functions of the phase and finitely many marks, since the measure of phases crossing faces tends to zero. Invariant functions are constant. Indeed the integer action on marks is mixing on functions of finitely many coordinates by independence, hence on $L^2$ by density. Invariance first leaves only a function of phase, and all translations make this constant. For deterministic arrays use the phase torus alone.

For vector-valued $L^2$ random variables take the closed spaces $\mathcal G$ of mean-square stationary gradients and $\mathcal S$ of stationary curls. By definition these are closures of gradients or curls on smooth vectors obtained by integrating $U_x$ against compactly supported smooth kernels. The derivatives are translation derivatives. Smoothing is dense by strong continuity and integration by parts holds since the action is unitary. Constants, $\mathcal G$ and $\mathcal S$ are pairwise orthogonal. They span. A vector orthogonal to the gradients and curls has divergence and curl zero in the weak translation sense. Smooth it with the same kernels. Smoothing preserves the orthogonality and now both quantities vanish strongly. The sum of squared first derivatives is zero by integration by parts using the curl-divergence identity. The smoothed vector is invariant, hence constant. Taking an approximate identity finishes the proof.

With $e$ the scalar at the observation point, minimize $\mathbb E\,e|p+g|^2$ over $g\in\mathcal G$ for a constant vector $p$. The minimizer exists by Hilbert projection. The flux $e(p+g)$ is orthogonal to $\mathcal G$, thus is $A p+s$ with $s\in\mathcal S$, where $A p$ is its expectation. The minimum is $p^* A p$, and $A$ is symmetric positive definite by polarization and the bounds. Conversely the flux minimizes $\mathbb E\,e^{-1}|A p+s'|^2$ over $s'\in\mathcal S$, since $p+g$ is orthogonal to $\mathcal S$. Thus the dual matrix is $A^{-1}$. Cubic permutations and reflections preserve the problem so $A=c_e I$. Cauchy–Schwarz gives
$$
 c_e\ge (\mathbb E e^{-1})^{-1}
 \ge 1+\frac{\pi}{48}\frac{D_0}{4}\ge 1+D_0/100 .
$$
Indeed the volume fraction is $\pi/48$ and $1-1/(1+D_0t)\ge D_0t/2$. The upper bound follows from the constant trial.

Approximate each minimizing derivative by that of a smoothed stationary potential of finite second moment, then multiply the potential by a cutoff of the large cube, one off a fixed-width boundary layer, with uniformly bounded derivative. These are admissible in (21). More explicitly a smoothed variable evaluated along the translation orbit is spatial convolution of a locally square-integrable sample, smooth with the stated derivatives by Fubini. For aligned cubes evaluate along orbits from phase zero. The same assertion holds by integrating over a unit cube of spatial arguments and all marks, which is exactly the full product measure. Equivalently one can define the potential at that phase by the spatial convolution itself. The expected uncut integral per volume equals the stationary value on any integer cube, by partition into unit cells. In the boundary layer the potential and its derivatives have expected squared integral $O(b^2)$ by the same argument with a covering by whole cells. Thus the cutoff cost per volume tends to zero for each fixed approximate potential. Then send its approximation error to zero, for both minima. Finite dimension and the uniform matrix bounds give (24) by a finite net of directions. The same proof works on the phase torus for deterministic periodic composites.

For deterministic uniform mark $s\in[0,1]$ the torus effective scalar is continuous and nondecreasing in $s$ by relative coefficient comparison. At $s=0$ it is one and at $s=1$ it is at least $c_e$. For the last comparison increase the random material to the deterministic one on the same probability space. Allowing the extra independent marks in the trial spaces does not change the deterministic minimum. Conditional expectation over marks commutes with the translations, hence projects gradients to periodic gradients, and convexity decreases their energy. Periodic gradients are themselves admissible. This proves that some constant $s_*\in(0,1]$ realizes $c_e$.

## 4. A binary active mask

**Proved.** Consider the deterministic unit-period scalar cell with a centered ball of radius $r\in[0,1/4]$ at value $c_e$, in air. Its effective scalar is continuous in $r$. For each fixed primal and dual approximate minimizer the energy converges by dominated convergence when the radius converges. Taking the infimum gives upper semicontinuity of the scalar and of its reciprocal, proving continuity. It starts at one and at $1/4$ is at least
$1+(\pi/48)(c_e-1)/2>1+D_0/10^5$
by the same harmonic bound. Thus each of the finitely many voxel values of the starting medium in Section 1 can be realized as an effective scalar.

Inside each such voxel insert an integer subdivision of tiny copies of the appropriate binary cell. The maximum pitch can tend to zero with each voxel still tiled by shrinking blocks of $b^3$ copies, $b\to\infty$. Rescaling a block does not affect (21) if the potentials are rescaled by length. The deterministic version of (24) gives (22). The uniform spectral consequence preserves a compact subinterval of the gap, so **one finite** binary design suffices. By Section 1 we can replace its two-phase mask by a mask of rational grid cubes (approximate indicators in $L^1$), retaining a strict gap. Call this final material $\sigma_0$, equal to $c_e$ on active voxels and one elsewhere. It is fixed in the next step. Choose rational $a,b,d,F$ as in Section 2 of Theorem L with $J_{6d}$ strictly inside this gap and $a>6d$. The letters $b,F$ in the rest of the proof denote a frequency endpoint and a frequency bound, respectively.

## 5. One congruent ball per active microvoxel

**Proved.** In each active voxel of the last mask insert a cubic grid of congruent balls with radius a quarter of the grid pitch $h$. The grid is aligned across all voxels and the centers are at the centers of the microvoxels. No balls go in the other voxels. Let $M$ be their number per conventional unit cell. For the deterministic reference in (3) take mark $s_*$ from Section 3 on all balls. In (4) take $v_i=D_0$ on ball $i$ and zero outside, with $s_i=s_*$ and independent uniform $t_i$. We may translate the unit grid to agree with the box convention of Theorem L.

We give the quantifier order for simultaneously obtaining (3) and (6). The uniform spectral consequence gives a sufficient small upper bound for the mesoscopic block side and a tolerance $\eta>0$ in (22), for exclusion of $J_{5d}$ at $\sigma_0$. Fix a mesoscopic subdivision sufficiently fine, with $H$ such blocks in the unit cube. They all have the same rational side $l$ and respect the mask boundaries. Next take an integer $m$ sufficiently large that the expectation bounds of (24) with slack $\eta/2$ hold for blocks of $m^3$ microscopic cells, both for the random medium and the deterministic comparison medium at $s_*$. In each active mesoscopic block put $s^3$ of these smaller blocks, so $h=l/(ms)$. The $m$-block deterministic trials paste to prove (3) even with $J_{5d}$ for any $s$.

For the random composite the $s^3$ pairs of smaller-block matrices within a mesoscopic block are independent, identically distributed and bounded entrywise by 2 in absolute value. By the variance bound and a union over 18 entries, both averages lie within $\eta/2$ in operator norm of their means except with probability at most $2592/(\eta^2 s^3)$. Indeed control each entry within $\eta/6$, and use the bound of three times the largest entry on the norm. Pasting then gives (22). On the radius $L_0$ torus use a union bound, giving at most
$$
 (2L_0+1)^3 H\,2592/(\eta^2 s^3)  \tag{25}
$$
for failure of exclusion of $J_{5d}$. There is no circular requirement here. $M\le h^{-3}$, $\rho=1$, and $L_0=O_{m,l,d,F}((1+\log s)^2)$ by (5). For sufficiently large finite $s$ the bound (25) is strictly below $L_0^{-100}$. This proves (6) with slack. A sufficiently close rational choice of $s_i$ in place of $s_*$ in the reference preserves (3), since it changes the weight uniformly, and leaves the actual random permittivities unchanged.

This proves a family with independently uniform dielectric marks of **standard deviation $D_0/\sqrt{12}$**, relative permeability one, and fixed radius and separation for each design. In particular the broad randomness does not become dilute when the pitch is refined. The geometry is correlated on larger scales. The following two sections remove the need to know ineffective constants in the construction and remove the translation lattice in physical space.

## 6. Explicit functions by a terminating search

**Proved.** We specify one algorithm for selecting a design. Its point is effectiveness, not tractability. It uses only finite rational linear algebra, rational elementary-function enclosures and loops. The existence proof above ensures termination. No real-valued or spectral oracle is used.

For the ball theorem input $l$ use $D_0=2^{-l}$. Enumerate finite proposals of the following form.

* A uniform $m^3$ microgrid in a unit cube, a nonempty subset of its centers, common ball radius $1/(4m)$, rational reference mark $s_0\in[0,1]$ and rational $a,b,d,F$ satisfying the inequalities of Section 2 of Theorem L. Use exactly (5) with $\rho=1$, $M$ the cardinality of the subset. The actual marks are always uniform.
* For the reference use the conventional cell. Use a uniform reciprocal grid of pitch $1/n$, including both boundary representatives of $[-1/2,1/2]^3$. Accept this part if at every grid point a test below excludes $[a-4d-2/n,b+4d+2/n]$ with positive lower endpoint. The rotation estimate covers the whole cell. At a zero momentum include two fixed zero polarizations. The same gap holds on all integer tori.
* Partition the $M(2L_0+1)^3$ dimensional unit mark cube for **one** starting torus into equal subcubes of pitch $1/q$. At subcube centers test on this torus at zero twist for exclusion of $[a-3d-2F/q,b+3d+2F/q]$ with positive lower endpoint. Count every failure as bad and require the fraction bad to be $<L_0^{-100}$. In this step take $q$ so large that $2F/q<d$. Relative change within a subcube is bounded by $1/q$, which by the pencil inverse argument covers the entire subcube at $J_{3d}$. Grid shifts of the starting box give the same law.

Here are details of the finite frequency test, also applicable to the simple periodic model. Use the transverse Fourier representation on the testing torus, in cycles per conventional unit. Retain $|m_i|\le r$ on each integer label and write $P$ for this finite Fourier projection **on triples before transversality**. Let $\mathcal E$ be multiplication by the given dielectric $1\le e\le16$. An upper form on the retained transverse subspace is just the exact compression of $C e^{-1} C$. For a lower form use
$$
 \langle C u,e^{-1} C u\rangle
 \ \ge\ (1-t)\langle P C u,(P\mathcal E P)^{-1} P C u\rangle
       +\frac t{16}\|C u\|^2,\qquad t=1/r,\quad r>1 . \tag{26}
$$
The inverse is on the range of $P$. This follows by restricting the dual supremum of $2\operatorname{Re}\langle w,Cu\rangle-\langle w,\mathcal E w\rangle$ to that range on the first fraction of the form. The right side is block diagonal. Require the high block strictly above the **squared** upper threshold by the elementary high-momentum bound, e.g. $t(r-1)^2/(16\,{\rm side}^2)$ for the phases used here. Require, for some common count at that phase, that the finite upper form have at least that many eigenvalues strictly below the squared lower threshold and the finite lower form at most that many at or below the squared upper threshold. Use rational bases of transverse planes with their actual Gram matrices. Count signs by elimination of rational forms, for instance after rational enclosure and adding or subtracting a rational matrix-norm error times the mass. One may instead use exact inertia after subtracting a further small rational slack to avoid zero pivots. All tests can simply fail on inconclusive enclosures. The ball Fourier integrals are elementary. At wavevector $\xi$ in radians, use $4\pi(\sin z-z\cos z)/|\xi|^3$ times the center phase for $z=|\xi|/(4m)$, with ball volume at zero and torus-volume normalization. Both $e$ and $e^{-1}$ are step functions on disjoint balls. Increasing Taylor orders and rational precision suffice. Positivity of the mass and of $P\mathcal E P$ remove inverse ambiguities.

These tests are complete for strict separation at a **fixed** phase and side. Upper convergence is form density. For lower convergence, the restricted dual form is at least $\|PCu\|^2/16$, hence the retained vectors with bounded Rayleigh quotients are compact in mass. For every fixed finite dual test the liminf along any mass-convergent subsequence with bounded curls is at least its value in the full dual supremum, as $t\to0$. Taking the supremum gives the correct limit lower bound. Apply this to the span of the first $j$ orthonormal vectors exactly as in Section 1. The high bound tends to infinity. There are only finitely many phase and mark tests in each proposal, however large that number. Strict spare gap in Section 5 and the strict failure-probability bound imply a successful finite proposal. For the probability test it suffices that every subcube meeting the event of exclusion of $J_{5d}$ be certified, which holds for sufficiently fine subdivision followed by sufficiently high Fourier and arithmetic precision.

For definiteness one can try stages $k=2,3,\ldots$ and take the first success in lexicographic order of the listed data, subset encoded by bits in lexicographic center order. Bound all integers, rational numerators and positive denominators in reduced form, grid parameters $n,q$, Fourier cutoffs, and precision indices by $k$ at stage $k$. Derived integers such as $L_0$ are unrestricted. One convention for the arithmetic test is to round the two finite form matrices to rational approximations of operator-norm error at most $2^{-k}$ in mass, then use outward shifts $2^{1-k}$ and fail on any singular threshold matrix. Require a strict inertia separation. Each such approximation is computable by shrinking entry enclosures, using the positive rational Gram matrix for conversion to mass. There is no need to test a real equality.

Write $m(l),a(l),b(l),d(l)$ for the corresponding returned numbers. Then explicit total computable functions of the dyadic allowance give
$$
 \begin{array}{ll}
 \text{frequency width in cycles per cell} & b(l)-a(l),\\
 \text{squared-frequency energy width} & b(l)^2-a(l)^2,\\
 \text{amplitude tail length in vacuum wavelengths at }f
                         & \le 64 f/d(l),\\
 \text{conventional side in vacuum wavelengths} & f\in(a(l),b(l)),\\
 \text{sphere radius in vacuum wavelengths} & f/(4m(l)).
 \end{array} \tag{27}
$$
These are **algorithmic** bounds. They give no polynomial or other useful asymptotic rate in contrast for the width, length, or required resolution. In units without the Fourier factor, multiply squared-frequency widths by $(2\pi c_0/a_{\rm cell})^2$. The search is a mathematical specification of functions, not a claim of having executed it at weak contrast.

## 7. Removing periodic order in physical space

**Proved.** This part also works with (8) on a ball reference. We give the details of the randomness since a single uniformly random rigid translation of a crystal would retain its long-range order. Keep $h$ for pitch, $F$ for the frequency bound.

In the following construction take independent homogeneous marked Poisson processes on physical space, indexed by $j=0,1,\ldots$, of intensities $1/(32 R_j^3)$, with $R_j=2^j 10^6 F/d$. Use independent vector marks uniform in $[0,1)^3$. Retain a point if there is no other point of that process within distance $2R_j$. At a retained $z$ place its vector mark times $\chi(|x-z|/R_j)$ with $\chi$ equal to one up to $1/2$, zero from one on, and the cubic $3t^2-2t^3$, $t=2(1-r)$, between. Sum these vector fields at level $j$ to get $U_j$. Supports in one level have disjoint interiors. The fields are stationary and their restrictions at distance greater than $6R_j$ are independent by the defining independent restrictions of the Poisson process. They have Lipschitz constants at most $6/R_j$. At a specified point the value contains a uniform component of fixed probability $\beta>0$ independent of $j$. For example exactly one point within $R_j/2$ and no others within $3R_j$ suffices, with probability $(\pi/192)\exp(-36\pi/32)$. This event concerns positions alone.

With an additional independent uniform phase $\Theta\in[0,1)^3$, let
$$
 \Phi_0(x)=x+\Theta+\sum_{j\ge0}(U_j(x)-U_j(0)).
 \tag{28}
$$
This sum converges locally uniformly, with uniformly convergent first derivatives. $\operatorname{Lip}(\Phi_0-I)\le\epsilon=12/R_0$. It is a bijection by fixed point iteration at any prescribed image. For every reference center $y_i$ put $z_i=\Phi_0^{-1}(y_i)$. Use the *physical balls* of radius exactly $h/4$ at these centers, with independent uniform scalar marks as above, independent of all positions. Their centers are at least $h/(1+\epsilon)$ apart. This is a hard core and has a positive clearance between surfaces. The periodic mask is nonempty, so holes are bounded as well.

The following local modification is only for the coordinate proof. Within radius $h/3$ of each $z_i$, replace $\Phi_0(x)$ by
$$
 \Phi(x)=\Phi_0(x)+\chi_1(|x-z_i|/h)\,[y_i+(x-z_i)-\Phi_0(x)]
$$
where $\chi_1$ is one up to $1/4$, zero from $1/3$ on, using the same cubic with $t=4-12r$ between. These neighborhoods are disjoint. Since $|\chi_1'|\le18$ and the bracket has norm at most $\epsilon h/3$, $\|D\Phi-I\|\le7\epsilon$. The map is again an orientation-preserving bijection. It sends each physical ball by translation onto its exact reference ball. Thus the physical scalar is $\varepsilon_{\rm ref}(\Phi(x))$ where the reference here includes the i.i.d. marks.

For clarity, under $y=\Phi(x)$ the pullback of both fields from reference to physical coordinates is $J_x^T u(\Phi(x))$ with $J_x=D\Phi(x)$. Its physical curl is $\det J_x\,J_x^{-1}(\operatorname{curl}_y u)(\Phi(x))$ by the product rule and cross-product identity. Mixed second derivatives of each coordinate cancel. These maps have locally Lipschitz first derivatives, so the calculation holds distributionally, first for smooth $u$ and then by graph density. The same applies to the inverse. Substitution into the mass and curl integrals gives exactly (1) in reference coordinates with
$$
 Q(y)=J_x J_x^T/\det J_x .
$$
In particular the pullback is energy unitary. The eigenvalues of $Q$ lie between $(1-7\epsilon)^2/(1+7\epsilon)^3$ and $(1+7\epsilon)^2/(1-7\epsilon)^3$, hence $\|Q-I\|\le100\epsilon<d/(4F)$. Conditional on the geometry the marks are independent. Theorem L therefore applies. The same metric estimate shows that even the physical uniform-mark comparison medium has a smaller gap, by perturbation of the pencil. A gapped comparison is still central to the mechanism.

**Stationarity and mixing.** Under translation of the observation point by $x$, the phase becomes $\Phi_0(x)$ modulo $\mathbb Z^3$, independent of all the $U_j$ by the independent Haar phase. The displacement increments have the translated stationary law. The integer reindexing of marks leaves their conditional law unchanged. This proves stationarity of the marked point process.

For mixing, first take bounded continuous observables of the configuration in a bounded region, for the topology of testing point measures against continuous compactly supported functions of position and mark. It suffices to use bounded continuous functions of finitely many such integrals. At a far enough separation the two regions always use disjoint labels, by the uniform distance bounds for $\Phi_0$. On conditioning on the geometry their mark averages therefore factor. Each local conditional average at center $x$ is a continuous function of
$$
 \Phi_0(x)\pmod{\mathbb Z^3},\qquad
 \big\{\,\textstyle\sum_j(U_j(x+v)-U_j(x)):\ |v|\le R\,\big\}
$$
for $R$ some fixed enlargement of the observation radius. To see this, only a uniformly finite set of neighboring labels can contribute in a lifted phase chart. The inverse centers move continuously under uniform convergence of the maps by their common inverse Lipschitz bound, and the test functions vanish outside their compact supports. Phase wrap only reindexes the labels. These conditional functions are uniformly approximable using just the first $n$ increment fields since their tails on the enlarged region are uniformly $O(R/R_n)$. The phase variables themselves are **not** truncated. Equicontinuity and boundedness of the increments on the fixed region also give compactness of their closure in uniform norm.

For the truncated increment observables, set the first center to zero and approximate uniformly by finite Fourier sums in the phase, with coefficients continuous in the retained increments (for example by Fejér convolution). In the product only opposite phase harmonics survive integration in $\Theta$. For the zero harmonic the two retained sets of increments are independent at sufficiently large separation. For each nonzero integer harmonic $k$, every omitted layer with $6R_j<|x|$ supplies a factor of modulus
$$
 |\mathbb E e^{2\pi i k\cdot(U_j(x)-U_j(0))}|
 \le(1-\beta)^2
$$
by independence at its two ends and the uniform component. Layers are independent, and the number of such omitted layers tends to infinity. The remaining factors have modulus at most one. Thus the product expectations tend to the product of expectations. Approximation first in the phases, then in the increments, proves mixing. The indicated local tests generate the measurable configuration (and are dense for bounded observations in $L^2$ by continuous approximation of finite-dimensional laws). Translation invariance and Cauchy–Schwarz extend mixing to all $L^2$ observations. This is mixing under translations, not a uniform finite-range dependence assertion.

The physical dielectric is a translation-covariant function of this process. There is almost surely no translation period since distinct ball marks are pairwise different and exceed one, and a period must permute the open ball components. Even the geometry with marks forgotten is mixing. For example the mean squared modulus of a normalized Fourier average of **any centered local observable** over expanding cubes goes to zero at every wavevector. Expand its square and use bounded covariance tending to zero at large displacement. The near-diagonal part is bounded by a constant times the inverse volume for each fixed near-diagonal thickness. This excludes Bragg atoms of the centered two-point statistics, including for the smoothed point density. In particular this construction does not retain a detectable random phase of a periodic component. It does retain a reference labeling and local order. We claim neither statistical isotropy nor a result for arbitrary stationary hard-sphere processes.


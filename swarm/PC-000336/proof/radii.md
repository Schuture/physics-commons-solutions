# A binary dielectric with purely geometric disorder

**Proved, using PC-3620.** This variant uses **one fixed material** for all the particles. There is no randomness in their refractive index. We prove a radius response for Maxwell eigenfrequencies, including at multiplicity, since differentiating a bounded scalar weight as in (10) is no longer justified.

## 1. Result and context

**Theorem R.** In [Theorem P](packing-poisson.md) take any rational $0<\xi\le1$, however small. Keep the center process, grouping and (P3). Replace (P1) by
$$
 r_z=h(1/5+\xi t_z/20),\qquad
 \varepsilon(x)=1+D\sum_{z\in\mathcal X}1_{\{|x-hz|<r_z\}}.            \tag{R1}
$$
There is an effective choice of the parameters with
$\min(1,\delta)/12\le D\le\min(1/3,\delta)$
such that the marked packing is stationary and mixing, the geometry of centers alone has the isotropic law of Theorem P, and given all centers **any $m-1$ distinct radii are independent uniforms** on $[h/5,h(1/5+\xi/20)]$. All balls have relative permittivity $1+D$, permeability one and strictly positive clearance between surfaces. There is a nonempty interval $(a,b)$ in the almost sure positive spectrum with pure point spectral subspace, exponential eigenfield decay of amplitude length at most $64/d$ in conventional units, and (7) for the full Maxwell evolution. The variance of the fractional radius $r_z/h$ is $\xi^2/4800$. The formulae for energy width and lengths in wavelengths are those in Theorem P, with the indicated radii. No claim at $\xi=0$ is made.

Fluctuating radii are related to random breather models. For context see Täufer–Veselić, [Theorem 1.3 and hypothesis (3)](https://arxiv.org/pdf/1509.03507) for scalar potentials, and Dicke, [Definition 2.1(c) and Theorem 3.1](https://doi.org/10.1007/s11040-021-09396-0) for scalar divergence-type coefficients with a spatial Lipschitz hypothesis on the perturbation. The sharp interface here is discontinuous and the operator acts on vectors. We prove the needed linear-in-interval probability bound below. A separate radial Maxwell check is in [radii.py](../code/radii.py) and [its log](../data/radii.log).

## 2. The two effective scalars

Repeat Sections 2–6 of Theorem P with $b_0(x)$ now the indicator of the union of balls of microscopic radii $1/5+\xi t_z/20$. We give the changes explicitly. All position bounds hold since every radius is at most $1/4$. At order $m$ in (P4) the difference of moments for a set of $m$ locations in distinct maximum balls of one group becomes the product of the functions
$$
 g_\xi(r)=\int_0^1(2t-1)\,1_{\{r<1/5+\xi t/20\}}dt
 =a_r(1-a_r),\qquad
 a_r=\min(1,\max(0,20(r-1/5)/\xi)).
$$
Here $r$ is the microscopic distance to the corresponding center. For all other configurations the difference is zero by the proper marginal property. In particular the radial weights are nonnegative and
$$
 \int_{\mathbb R^3} g_\xi(|x|)\,dx
 =4\pi\int_0^1 (1/5+\xi t/20)^2(\xi/20)t(1-t)\,dt
 \ \ge\ \xi/256.
$$
The same trace sign proof applies without changing the support bound. In (P6) replace $96^m$ by $(256/\xi)^m$. Use the resulting $b_m$ throughout the interpolation and selection. This proves a strict scalar separation with the changed constant. Use the same contrast nodes, binary comparison mask and gap prescription. Impose $d\le D\xi/1024$ and additionally $hF\le10^{-14}$. The congruent-ball formulas for the stationary variational tests, covariance bounds and convergence proof are valid for these random radii: only scalar bounds, local determination and the two limiting scalars were used. Here the coordinate correction around each center is kept independent of the radius draw. It is an exact translation up to radius $h/4$. For the proof below enlarge the exact translation region to $3h/10$, turning it off by $2h/5$ with the cubic cutoff of (28) (rescaled to this annulus). Its derivative in units of $h$ is bounded by 15. Thus the distortion estimate $\|D\Phi-I\|\le7\epsilon$ still holds. In particular $Q=I$ in a full collar around each interface away from the torus seam. This change leaves the scalar positions and (6) unchanged.

## 3. Positive electric mass on spheres away from the seam

Work on any finite test torus in reference coordinates. Use the same whole-space geometry restricted to the box and periodically continued. For the moment estimate use fields normalized by $\|\Psi\|_W=1$. A center will be called interior if its distance from the faces inside this box exceeds $h/2$. Let $U$ be the union of the corresponding complete occupied balls, and $m_E=\|1_U E\|_2$. Other portions of balls in the box are within a strip of width $h$ along the faces. No interface regularity at a clipped ball will be needed.

For $f\in J_{2d}$ again $1/\sqrt8\le\|E\|\le1$ and $\|\nabla E_T\|\le20F$ as in Theorem P. The ordinary transverse field obeys
$$
 \|1_{\rm strip}E_T\|\le\sqrt{500hF}.
$$
Indeed on a coordinate circle of length $P\ge1$, for a vector $w$ in $H^1$,
$\sup |w|^2\le P^{-1}\|w\|^2+2\|w\|\|w'\|$
by comparing with its mean squared modulus and integrating the derivative. Integrate over the remaining variables, use Cauchy–Schwarz and sum the three bounds over strips of total thickness at most $4h$ per axis. The squared norm is at most $12h(1+40F)$. Now projection of $\varepsilon Q E$ onto gradients is zero. With $e_L=\|E-E_T\|$, $D\le1/3$, this implies
$$
 e_L\le\kappa+(1+\kappa)D\big(m_E+\sqrt{500hF}+e_L\big)
 \quad\Longrightarrow\quad e_L\le 2\kappa+m_E+\sqrt{500hF},
$$
where $\kappa=d/(4F)\le1/4096$. Every cube of the $8h$ tiling contains an interior center within $2h(1+\epsilon)$ of its center, and thus contains an entire interior ball. Its fraction in $U$ exceeds $1/128^2$ because $4\pi/(375\cdot512)>1/128^2$. Applying the cube average estimate from Section 7 of Theorem P yields
$$
 1/\sqrt8\le128m_E+129 e_L+129\cdot8h\cdot20F
 \le257m_E+258\kappa+129\sqrt{500hF}+20640hF .
$$
In particular
$$
                            m_E\ge1/2000 .                            \tag{R2}
$$
This estimate holds for every field in the eigenspace. It also holds when the magnetic field alone is normalized to one in $Q$ norm, since that increases both field norms by $\sqrt2$.

## 4. Boundary mass without a smoothness hypothesis on traces

In the translation region of an interior center use local spherical coordinates $\rho,\omega$ about it. Write $r$ for the actual interface radius. A Maxwell eigenfield at positive $f\le F$ satisfies
$$
 -\Delta E=(2\pi f)^2 e E,\qquad e=\begin{cases}1+D&\rho<r,\\1&\rho>r,\end{cases}
$$
in each open region locally, by taking the second curl and using the zero divergence there. We will use this bound:
$$
 \liminf_{s\downarrow0}\frac1s
 \int_{r<\rho<r+v s}|E|^2
 \ \ge\ \frac{v}{2r}\int_{\rho<r}|E|^2,\qquad v>0.                    \tag{R3}
$$
The three-dimensional integrals use volume measure. In fact the following proof gives the same lower bound if the field on the left is replaced by certain varying linear combinations, as detailed below.

Use an orthonormal scalar spherical harmonic basis on the unit sphere, componentwise in Cartesian coordinates. To recall the facts needed, restrictions of homogeneous harmonic polynomials of degree $l$ are eigenfunctions of $-\Delta_{\mathbb S^2}$ at $l(l+1)$ by the polar formula for the Laplacian. Different degrees are orthogonal by integration by parts. Every homogeneous polynomial is a sum of powers of $|x|^2$ times harmonic homogeneous polynomials. This follows by induction on degree applied to its Laplacian, inverting each term via
$\Delta(|x|^{2j}H_l)=2j(2l+2j+1)|x|^{2j-2}H_l$
for harmonic $H_l$, $j>0$, then subtracting. Polynomial restrictions are dense by uniform approximation, giving the indicated basis after orthonormalizing each finite-degree space.

Each scalar angular coefficient satisfies the radial equation
$$
 u''+\frac{2}{\rho}u'+\left(K^2-\frac{l(l+1)}{\rho^2}\right)u=0,
 \qquad K=2\pi f\sqrt e .
$$
This follows distributionally by testing at positive radii against a harmonic times a radial test. Solutions there are classical by the linear ODE, e.g. by multiplying the first-order system by an inverse smooth fundamental matrix. Each coefficient has a finite limit from either side of $r$. At zero the interior solution must be regular. Indeed the field is locally $H^1$ there by cutting off inside the ball and applying the Fourier curl-divergence identity. The regular scalar solution is a multiple of
$$
 \rho^l\sum_{j\ge0} a_j(K\rho)^{2j},\qquad
 a_0=1,\qquad a_j=-a_{j-1}/[2j(2l+2j+1)] .
$$
Substitution verifies the solution. The independent solution from reduction of order (multiply it by the integral of $\rho^{-2}$ over its square) behaves as a nonzero multiple of $\rho^{-l-1}$ near zero and is excluded by the $H^1$ bound even for $l=0$. Here $Kr\le1$ by our pitch bound. The alternating series factor lies between $5/6$ and 1. Consequently $|u(\rho)|\le2|u(r-)|(\rho/r)^l$ inside. For all the interior coefficients,
$$
 \int_{\rho<r}|E|^2\ \le\ \tfrac43 r^3 \sum |u(r-)|^2 .               \tag{R4}
$$

We justify comparing the boundary sequences even if they have not been shown to be in $L^2$. For an angular polynomial vector $p$, the scalar function
$\rho^2\int_{\mathbb S^2}(\omega\times E)\cdot p\,d\omega$
has matching one-sided values at $r$. Indeed test the weak curl against $p(\omega)$ times a radial test supported in the collar. Its radial-derivative term is this function up to sign, the remaining terms being locally integrable functions of radius. Thus the indicated function has integrable distributional derivative through the interface. Testing the weak divergence of $e E$ similarly gives matching values of $\rho^2\int e\,(\omega\cdot E)p\,d\omega$ for scalar angular polynomials. All terms have one-sided limits for these tests, using the finite harmonic expansions of polynomials. It follows in this sense that
$$
 E_-=(I-\omega\omega^T)E_++(1+D)^{-1}\omega\omega^T E_+ .
$$
In particular if the exterior coefficient sequence is square summable, the interior coefficients are those of a pointwise contraction of that $L^2$ field. If the exterior sum of squares is infinite the required lower bound is automatic. Project the exterior shell onto any finite number of scalar angular modes, pass to the limit of the radial averages of their squares, then take the supremum over finite sets. This bounds the left side of (R3) below by $v r^2\sum |u(r+)|^2$, which together with (R4) gives (R3).

## 5. The simultaneous radius response and the probability estimate

Use the quotient form (2) with fixed $Q$. The kernel, mass and domain are unchanged by the radii. Ordered positive frequencies decrease weakly when any coordinate increases. They are continuous in the coordinates. Indeed for the limsup test finite trial spaces and for the liminf use compactness in the unweighted transverse quotient representatives as in Section 1 of the packing proof. Here the mass norm on the quotient is the same equivalent norm for the whole sequence. The inverse electric matrices converge strongly as multipliers by convergence in measure and uniform boundedness. Thus the weak lower-semicontinuity argument for weighted curls still applies.

Fix a parameter point with all coordinates below one and its $j$th ordered positive frequency $f\in J_{2d}$. Let $H_1,\ldots,H_j$ be $Q$-orthonormal magnetic eigenfields for the first $j$ frequencies at this point, extended to joint fields with magnetic norm one. Increase **all** $t$ coordinates by $s>0$. Use these old vectors as trials for the new magnetic squared eigenvalue. Let $H_s$ be a maximizing unit vector in this old span for the new form $q_s$. Then
$$
 f^2-f_j(t+s\mathbf 1)^2
 \ \ge\ q_0(H_s)-q_s(H_s)
 \ \ge\ \frac{D}{1+D}\sum_{\rm interior}
     \int_{r<\rho<r+\xi h s/20}|CH_s|^2 .                             \tag{R5}
$$
The first inequality uses $q_0(H_s)\le f^2$, the second uses exact expansion of the balls into air in the translation regions and monotonicity at every other ball, including clipped balls. The center selections, $Q$, and the sets of translated collars are fixed. It is convenient to include variables for every ball whose *maximum* radius can hit the box, even if its current intersection is empty.

Along a subsequence realizing the lower limit of the left side divided by $s$, take a further subsequence along which the coefficients of $H_s$ converge. The limit $H$ lies in the eigenspace at $f$, since on this finite trial space $q_s\to q_0$ uniformly and the maximum of $q_0$ is $f^2$. This is valid even for a partial choice of basis at a multiple top level of the trial space. In the old exterior collar $CH_s$ is a linear combination of the old electric fields times their respective frequencies and a common unit phase by (1). Every **fixed finite angular projection** in the proof of (R3) therefore converges uniformly on the shrinking exterior interval to its limit trace for $CH$. Indeed each of the finitely many old radial coefficient functions extends continuously to $r+$ and the combination coefficients converge. Using only those projections for lower bounds, then taking the supremum as in (R3), proves for each interior ball
$$
 \liminf_{s\downarrow0}\frac1s\int_{r<\rho<r+\xi h s/20}|CH_s|^2
 \ \ge\ f^2\frac{\xi h}{40r}\int_{\rho<r}|E|^2
 \ \ge\ f^2\frac{\xi}{10}\int_{\rho<r}|E|^2
$$
on the selected subsequence. Here $E$ is the joint electric field associated with $H$. There is no exchange of a derivative with an infinite angular sum. Since (R2) applies to this limit field, (R5), $f_j(t+s\mathbf1)\le f$, and $f\ge2d$ give
$$
 \liminf_{s\downarrow0}\frac{f-f_j(t+s\mathbf1)}s
 \ \ge\ \frac{f D\xi}{40\cdot2000^2}
 \ \ge\ \frac{dD\xi}{8\cdot10^7}\ \ge\ \frac{d^3}{1024 F^2}.            \tag{R6}
$$
We used $1+D\le2$ and $d\le D\xi/1024$. The simultaneous lower right decrease and coordinate monotonicity are exactly what the clipped telescoping proof of (11) needs. It requires no Lipschitz bound on moving-interface eigenvalues. The conditional density calculation of Section 7 of Theorem P is unchanged. Thus (11), (12) and the full localization proof of Theorem P apply.

## 6. Nonempty spectrum and effective selection

The near-vacuum trial used for Theorem P does not serve here, since a whole material now has fixed nonzero contrast. Use the positive-probability stage-zero patches of pitch $1.02h$ in Section 2 of that proof. Take as auxiliary medium the **infinite simple cubic** packing of this pitch, with the same dielectric and the common radius corresponding to $t=1/2$. The lowest transverse frequency, with the two-zero convention, is zero at zero phase and is at least $1/(2\cdot1.02 h\sqrt{1+D})>F$ at the first axial half reciprocal vector by comparison with vacuum. It is continuous in phase by the rotation argument. Thus every $0<f\le F$ has a Bloch solution in this auxiliary medium.

For a fixed such frequency multiply a Bloch field by a cutoff of increasing size. The residual divided by its energy norm tends to zero by the first-order commutator and periodicity of the energy density. Each resulting fixed compactly supported trial still has an arbitrarily close residual in any patch sufficiently close in positions and radii, after translating the trial with the patch. Indeed the coefficients in its support converge in measure and stay bounded above and below, so act by strongly converging multiplication on this fixed field. No derivative of the changed coefficient is needed. The geometric patch prescription with arbitrarily small position tolerance has independently recurring disjoint trials with fixed positive probabilities for any fixed size. Condition on all center positions, groups and environment. Among infinitely many successful positions one can take infinitely many with no common groups, since the group diameters are bounded. The prescribed finite sets of radii approach the chosen one with uniformly positive probability for any fixed tolerance by (P3), independently across that subsequence. This provides almost surely the required trials. Intersect over rational frequencies and tolerances and use closure of the spectrum. In particular $(a,b)$ lies in the spectrum, so the localization assertion is nonvacuous.

Effective selection uses Section 9 of Theorem P with (R1) as the spatial integration rule, the changed constants above, and the increased translation collar independent of $t$. No algorithmic comparison of traces is needed. In particular the one-cube spectral test (26) encloses the **actual** scalar spheres with variable radii. This completes the proof.

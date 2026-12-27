# Quantitative packing estimates, II. Full Maxwell comparison and powers

**Proved.** We give the variant of P, R and T with polynomial contrast bounds, using [the static estimates](power-static.md) and [the power theorem](power.md). All material outside the particles is vacuum. The proof uses the uniform response estimates and the scale induction already proved for those packings. This appendix replaces their qualitative choice of comparison, mask, pitch and strain by quantitative choices. The smallest guaranteed features are extremely small. See [power_packing.py](../code/power_packing.py) and [output](../data/power_packing.log) for small-case numerical tests.

## 1. A deterministic estimate at a sharp comparison pattern

Here $U\ge2^{100}$ is an integer controlling accuracy. Use the cycles-per-length convention of (1). Let $\sigma_0$ be periodic of unit period on a grid of $M_c\le U^7$ cubical voxels per axis, with $1\le\sigma_0\le1+2^{-10}$. Put
$$
       l=1/(M_c U^{32}),\qquad \eta=U^{-12}.
$$
In an integer-side torus aligned with this pattern, subdivide each voxel into cubes $B$ of side $l$. Suppose a scalar dielectric $1\le e\le 2$ satisfies on each such cube
$$
       A_B(e)\le(\sigma_0+20\eta)I,\qquad
       B_B(e)\le(\sigma_0^{-1}+20\eta)I                              \tag{Q6}
$$
with the two tests of [(21)](packing.md). If $0<f\le F\le U$ is an eigenfrequency of $e$ on the torus, then at the same phase
$$
               \operatorname{dist}(f,\sigma(T_{\sigma_0}))
                            \le 10^7 U^{-5}.                         \tag{Q7}
$$
$T_{\sigma_0}$ here is (1) with $Q=I$ and dielectric $\sigma_0$. There are no regularity hypotheses on $e$. It may have an arbitrary seam.

To handle the jumps of $\sigma_0$ define for fields extended with the torus twist, writing $\tau_t$ for translation,
$$
 \|u\|_{\mathcal Y}=\|u\|_2+
  \sup_{0<|t|\le1/M_c}(M_c |t|)^{-1/4}\|\tau_t u-u\|_2 .
$$
Norms integrate over the torus. The space is complete by the same supremum argument as for $\mathcal X$ in Part I. The projection $\Pi$ on twisted gradients, excluding zero momentum when present, is contractive here since translations commute with it. Multiplication by a voxel constant function $v$ on this grid has norm at most $64\|v\|_\infty$. Here is a proof. In one coordinate let $a(r)$ be the $L^2$ norm on the union of strips of length $r$ just to the right of each voxel face perpendicular to this coordinate. The same argument works on the left. For $2r\le1/M_c$,
$$
           a(r)\le 2^{-1/2}a(2r)+2^{-1/2}\|\tau_{r e_i}u-u\| .
$$
Indeed the norm of the pair of identical copies on the first strip is at most that of the field on the doubled strip plus the translation error. Doubling until the width exceeds $1/(2M_c)$ gives
$a(r)\le6(M_c r)^{1/4}\|u\|_{\mathcal Y}$,
since $2^{1/4}+2^{-1/2}/(1-2^{-1/4})<6$. A translation of length $|t|$ crosses only the corresponding one-sided strips of that width in three directions, up to null faces. The product difference therefore costs at most the ordinary translation term times $\|v\|_\infty$ plus $2\|v\|_\infty$ times the sum of the three strip norms. This proves the multiplier bound.

Take the eigenfield with $\|E\|_2=1$. Then $1\le\|H\|\le\sqrt2$ and $\|\nabla E_T\|\le20 F$ by the magnetic equation for the transverse projection $E_T=(I-\Pi)E$ and Fourier series. Thus $\|E_T\|_{\mathcal Y}\le1+20 F/M_c$ by the translation bound using the derivative. Find $E^*$ satisfying
$$
      E^*=E_T-\Pi(\sigma_0-1) E^*,\qquad \Pi(\sigma_0 E^*)=0.
$$
The second equality follows from the first, with $\Pi(\sigma_0-1)$ denoting composition with multiplication. The Neumann series gives $\|E^*\|_{\mathcal Y}\le42 U$, $\|E^*\|_2\le2$ by the multiplier and ordinary $L^2$ estimates. The curls of $E,E^*$ agree.

Let $p$ equal the mean of $E^*$ on each $B$. By averaging squared differences within each cube, extending the displacements to $[-l,l]^3$ and using the translation bound,
$$
 \|E^*-p\|\le \sqrt8(\sqrt3 M_c l)^{1/4}\|E^*\|_{\mathcal Y}
                     \le 200 U^{-7}.                               \tag{Q8}
$$
For this estimate pairs of points are in the same cube. Thus it also holds at twisted faces. On each $B$ take the minimizing gradient $g$ and minimizing added curl $s$ in the closures in (21) for inputs $p$ and $\sigma_0 p$, respectively. Both have zero mean there, and are orthogonal by integration by parts and closure. Expanding a square gives on that cube
$$
 \begin{aligned}
 \fint_B|\sqrt e(p+g)-e^{-1/2}(\sigma_0 p+s)|^2
  &=p^*(A_B+\sigma_0^2 B_B-2\sigma_0 I)p\\
  &\le 100\eta |p|^2.
 \end{aligned}
$$
Extend the corrections to the whole torus by pasting. They are a gradient and a divergence-free field, respectively, by the compactly supported approximations, also with the twist. In particular $\|s\|\le4\|p\|\le8$ by the zero-mean property, $e\le2$ and (Q6). With $E'=E^*+g$ and $D'=\sigma_0 E^*+s$, (Q8) gives
$$
 \|e E'-D'\|\le \sqrt{200\eta}\,\|p\|+4\|E^*-p\|\le 10^3 U^{-6}.
$$
Since $E-E'$ is a gradient, $\Pi(eE)=\Pi D'=0$ and $e\ge1$, pairing with the difference gives $\|E-E'\|\le10^3 U^{-6}$. Thus $\|eE-D'\|\le 3\cdot10^3 U^{-6}$.

There is a potential $W$ with $CW=s$, $\|W\|\le2\pi l\|s\|$. Indeed for any twisted $H^1$ field $u$, subtract its individual cube means when pairing with $s$ and use the cube average estimate to get
$|\langle s,u\rangle|\le l\|s\|\|\nabla u\|$.
In Fourier series this bounds the norm of the coefficients of $s$ divided by the nonzero **radian** momentum lengths, by testing finite sums. The ordinary zero component, if present, is zero by the means. Invert the curl on each transverse plane and restore the factor $2\pi$. This proves the potential estimate even for phases tending to zero.

The pair $(H-i f W,E^*)$ has norm at least $1/2$ since $l\le U^{-32}$. In (1) with $\sigma_0$ its pencil residual has norm at most $f^2\|W\|+f\|eE-D'\|$. Indeed $CH=i f eE$ and $CE=-i f H$, so the $s$ term cancels. The weighted operator residual is no larger since the weights dominate the identity. This proves (Q7) by the spectral theorem. The argument gives a rate for (22) by using both energy tests. Discarding the gradient part of the electric field would break the flux comparison.

## 2. Quantitative choices for all three models

**Theorem Q.** All localization, occupation and packing-statistics conclusions of Theorems P, R and T hold also with the following choices, with the contrast convention (Q1) and a bias-valued mask in place of the sign mask. The comparison of the two *homogeneous* scalars used here is (Q2) for the finite-stage laws. The **physical packing uses all the stages**, as in the original theorems. The formulas here apply for every allowance. Section 5 gives powers as the allowance tends to zero.

Take the following steps in order.

1. Set $z$ equal to the greatest power of two at most $b_*(D\beta^3)^m/4$ using (Q1). Run the power theorem with this $z$ as its dyadic allowance. Call its output $\rho,\sigma,f_c,d_0,F$, using $d_0$ for the $d$ in (C2), and $M_c$ for its number of subdivisions per axis. Take
$$
 U=\rho^{-200},\qquad
 n=\min\{j\in\mathbb Z_{\ge0}:2^{6j}\ge U\}.
$$
This is an integer power $U$ of two at least $2^{10000}$ by $z\le D^m$ and $D\le 2^{-40}$. In particular $M_c\le U^7$ and $F\le U$. The dependence radius $H=U^2$ in (Q5) suffices since $2^{6n}<64 U$ and $R<U$ by the formula for $b_*$.
2. Compute $c_-,c_+$ of Part I at **this** finite stage to the accuracy needed in the following strict tests. Use the comparison material
$$
                    \sigma_0=c_-\sigma .
$$
It satisfies the smallness assumption of Section 1 by $D\le 2^{-40}$ and $z\le D$. Its voxel values are between $c_-$ and $c_+$ since $c_+-c_-\ge 2z$ and $c_-\le2$. At each distinct voxel value $v$ choose a rational $s\in[-1,1]$ with $|c_s-v|<\eta=U^{-12}$. Existence follows by continuity and the intermediate value property, which requires no monotonicity. For an effective choice, try denominators up to $k$ at stage $k\ge2$, computing enclosing intervals of width at most $2^{-k}$ for the two numbers in each test. Use the first certified choice in increasing denominator and then numerator order at the first successful stage. This terminates by the strict test and the algorithm in Part I. Let $\mathfrak s$ be the resulting unit-period rational voxel bias function.
3. Choose rational $f'$ within $d_0/100$ of $f_c/\sqrt{c_-}$ by the same strict approximation convention. Set
$$
       d=d_0/4,\qquad J=[a,b]=[f'-d,f'+d].
$$
Then $J_{6d}$ is in the gap of $\sigma_0$ at every twist. Indeed the certified gap of $\sigma$ has radius $5d_0$ at $f_c$, and all frequencies divide by $\sqrt{c_-}\le\sqrt2$. We have $4d<a<b\le F-4d$, $U^{-1}\le d\le D/1024$, $d\le\beta^3$ and, in R, $d\le D\xi/1024$. For example $d=2^{-26}\rho^{103}$, $\rho\le b_*(D\beta^3)^m/4096$ and $b_*\le\xi$ in R. The frequency bounds follow directly from the center interval in the power theorem.
4. Use the common lengths
$$
 l=(M_c U^{32})^{-1},\qquad b_1=U^{36},\qquad s_0=U^{256},
 \qquad h=\frac{l}{s_0 b_1}=\frac{1}{M_c U^{324}},\qquad R_0=U^{400}.  \tag{Q9}
$$
$h$ is the physical length of a microscopic unit. Generate the actual particles, anchors, orientations where applicable, and the independent environmental map $\Phi_0$ of (28) with this $R_0$. Use $\mathfrak s(\Phi_0(a_h))$ in (P3) or (T1) at physical anchor $a_h$. All other rules of the respective model remain the same. In particular the base packing no longer stops at stage $n$. In every bounded volume the original locally finite construction is well defined. It can even be sampled by revealing stages up to a certified covering event from (P2), with the finite enlargements for groups. The infinite phase series is taken modulo one, with an absolutely convergent increment sum on compact sets. It can be evaluated sufficiently to decide the finite voxel tests almost surely by using the deterministic tail bound in (28) and the independent Haar shift, which avoids any fixed boundary. These are possibly very expensive sampling prescriptions.

The pitch satisfies $U^{-331}\le h\le U^{-324}$ and $1/h\in32\mathbb N$. All pitch restrictions of P, R and (T2) hold. For T one can use $\beta^3\ge d\ge U^{-1}$. Also $R_0\ge10^6 F/d$. Take $M=1024 h^{-3}$ and density bound two in (5). For these parameters
$$
            B_{\text{of (5)}}\le U^{1010},\qquad L_0\le U^3 .        \tag{Q10}
$$
Indeed $F/d\le U^2$ and $10^{24}\,2\cdot1024\le U$. Then $\lceil1/d\rceil\le U$ and $\lceil1010\log_2 U\rceil\le U$, proving the second inequality after the factor 4096 and squaring.

## 3. Starting-box probability with all scale factors

Condition on the environment $\Phi_0$ as in Theorem P, Section 6. We must check (6) without $Q$ in the torus test, while the center positions themselves are expressed in the reference coordinates of that argument. Fix any such torus of side $P_0=2L_0+1\le3U^3$. Recenter by its physical inverse center and the corresponding reference center. Stationarity of the raw inputs makes their recentered law the same. In these coordinates, throughout the cube about zero of side $4P_0$,
$$
 |\Phi_0(x)-x|\le 4\epsilon P_0,\qquad
 \epsilon=12U^{-400},\qquad
 |\Phi(x)-x|\le 28\epsilon P_0+ 2\epsilon h<h/10 .
$$
Here $\Phi$ includes the local flattening at each potential center or parent from the respective proof. The perturbation from $\Phi_0$ has norm at most $\epsilon h$ by the cutoff and the common center value. Thus the bounds use no information about the marks and $\|D\Phi-I\|\le7\epsilon$. The image of this larger cube contains the reference box.

In this recentered physical region replace the parent process by its truncation through $n$. With probability at least $1-U^{-500}$ all required centers, relevant anchor groups and associated draws agree with the infinite process under the common-input coupling, when using the same assigned biases. In fact determine centers in the torus neighborhood enlarged by $10Rh$. It suffices to use the failure bound $E_n(20P_0/h)$ in (P2). This quantity is less than $U^{-500}$ since $20P_0/h\le60 U^{334}$, $\sqrt U\le2^{3n}\le8\sqrt U$ and $2^{-16}\sqrt U>5000\log U$. The latter comparison holds already at $U=2^{100}$ and improves thereafter. The enlarged region includes all possible nearest-center and anchor-isolation decisions. If the required centers agree, relevant anchors have their full groups within the cutoff since the original process covers to distance two.

Subdivide each comparison voxel into the side-$l$ mesoscopic cubes of Section 1, then each such cube into $s_0^3$ congruent tiles of side $b_1h$. In **unwarped physical coordinates** use the same grid for a coupled test. For every mesoscopic cube consider the auxiliary stopped medium of its own **constant** bias, on the same raw inputs. In each tile use the concentric interior cube obtained by removing thickness $h$ from every face. Test (21) there in this homogeneous medium. Its side in microscopic units is $b_1-2$ so (Q5) applies, since the tests are unchanged by spatial rescaling of the potentials with length.

For either matrix each entry is bounded by two. Entries of the same kind on tiles with index distance at least two in maximum norm are independent in the homogeneous stopped test since $b_1>2H$. Each entry averaged over $s_0^3$ tiles has variance at most $27\cdot4/s_0^3$ by Cauchy–Schwarz on the covariances. Chebyshev's inequality for all 18 entries with deviation $\eta/3$ yields failure probability at most
$$
      18\cdot9\cdot27\cdot4\,\eta^{-2}s_0^{-3}
$$
for either matrix average to differ from its expectation by more than $\eta$ in norm. There are at most $(P_0/l)^3\le27 U^{126}$ mesoscopic cubes. Thus with failure probability below $10^7 U^{-618}$ all these homogeneous averages are bounded above by the appropriate comparison values plus $3\eta$. Here we used (Q5), the bias tolerance and $c_s,\sigma_0\ge1$ for comparing reciprocals. No independence of different mesoscopic tests is required.

We detail how to transfer these bounds to **actual** material in the reference torus. Work on the joint good event. In any tile at distance more than $10Rh$ from the boundary of its mesoscopic cube, the undeformed physical material on the interior cube agrees with the homogeneous stopped test material. Any group that can affect the cube has its anchor in the same bias voxel even after the recentered displacement by $\Phi_0$. The same coupling uniforms therefore give the same group decisions. Tiles within the boundary allowance occupy a volume fraction at most $12/s_0$, since $b_1>10R$. Use the trivial upper bounds two for these tiles.

On an interior cube $V$ of an eligible tile, the material transported by $\Phi$ is exactly the reference scalar material on $\Phi(V)$, by translation of each ball. This image lies within its tile. The matrix test on that tile is bounded by the test on $V$ plus
$$
               10^6(\epsilon+1/b_1)I                                  \tag{Q11}
$$
for both (21) tests. Here is a direct trial argument for this perturbation estimate. Use a unit constant input $p$ and a smooth compactly supported potential on $V$ with energy per volume at most three, approaching the infimum. For the primal transport compose with $\Phi^{-1}$. For the dual use the covector transform $J^{-T}w$ at the image, $J=D\Phi$, as in (28). The added gradients and curls $u$ become $J^{-T}u$ or $Ju/\det J$. Both transformations differ from the identity by at most $100\epsilon$ in norm since the singular values of $J$ lie in $1\pm7\epsilon$, and $|\det J-1|\le 30\epsilon$. The transported potentials are admissible by compact support and smoothing, since the maps have locally Lipschitz derivatives. The squared norm of $u$ averaged over $V$ is at most 16 by the energy bound and $e,e^{-1}\ge1/2$. The change in the squared field integral divided by $|V|$, including either weight and the Jacobian, is at most $10^5\epsilon$ by expansion and Cauchy–Schwarz. On the rest of the tile there is only the constant trial at cost per volume at most two, on fraction at most $6/b_1+30\epsilon$. The normalization $|V|/|\mathrm{tile}|\le1$ cannot increase the old energy. This proves (Q11). This argument permits a large number of tiny discontinuous particles on either side of a torus face.

Averaging the tile estimates and using the pasting inequality after (21) now gives (Q6), since $10^6(\epsilon+1/b_1)+24/s_0<\eta$. By (Q7) and the comparison clearance on $J_{6d}$ this excludes $J_{3d}$ on the tested torus with identity metric. Indeed $10^7U^{-5}<d$. The total exceptional probability is at most
$$
             U^{-500}+10^7 U^{-618}<U^{-300}\le L_0^{-100}.             \tag{Q12}
$$
It holds uniformly for each box after the stated conditioning. This proves (6) with the choices (Q9).

## 4. Completion of the probabilistic argument

Here we use the original infinite process again. All proper marginals in (P3) and (T1) remain the same for arbitrary biases, the conditional densities in P and R still lie between $1/2$ and $3/2$, and every assignment in T still has probability at least $2^{-m-1}$. Distinct groups are sampled independently conditional on the geometry and environment. The response bounds in Theorem P, Section 7, Theorem R, Sections 3–5 and Theorem T, Sections 3–5 concern the actual fields and coefficients of each finite torus. Those bounds depend on the contrast, cover, pitch and distortion conditions checked above. In particular the last comparison in (T11) uses $D\ge D_0/6$, which holds as equality with (Q1). The collective motion proof in T conditions on visibility and uses the remaining independent continuous spacings. The same sign-independent local determination and enlarged-box probabilities (P8) hold for an arbitrary measurable bias at each anchor given the environment. Thus (Q12) suffices for precisely the induction and consequences in Theorem P, Section 8. This gives pure point spectral subspace, the exponential tail bound and (7) in physical space.

The occupation arguments are unchanged as well. For P use the simultaneous small marks to obtain positive-axis spectrum. For R and T use the recurring nearly simple-cubic patches and the low band argument for $(0,F]$. All of these probabilities had uniform lower bounds for fixed patch size and tolerance over the possible bias decisions. These assertions use the original Poisson process with full cover. The independence of low-order marginals, mixing and the no-period and displacement assertions carry over by the same arguments as in P, R and T. This proves Theorem Q.

## 5. Power bounds

For fixed $m$ and fixed $\xi$ where applicable, write
$$
        j=m\quad\text{in P and R},\qquad j=7m\quad\text{in T}.
$$
Then $z=\Theta(\delta^j)$ at sufficiently small contrast by (Q1), using $D\beta^3=\Theta(\delta^7)$ in T. The first power-theorem attempt eventually suffices so $\rho=\Theta(\delta^j)$. The following orders all refer to the specified windows and upper bounds, with constants depending on the fixed choices.
$$
\begin{array}{ll}
 \text{undeformed template side in wavelengths} &\Theta(\delta^{-97j}),\\
 \text{frequency width }2d &\Theta(\delta^{103j}),\\
 \text{relative frequency width }2d/f' &\Theta(\delta^{200j}),\\
 \text{squared-frequency width }4f'd &\Theta(\delta^{6j}),\\
 \text{amplitude tail length bound }64 f/d\ \text{in wavelengths}
                                     &O(\delta^{-200j}),\\
 \text{inverse physical pitch in conventional units }h^{-1}
                                     &O(\delta^{-66200j}),\\
 \text{onset parameter }R_0\ \text{in (28)}&\Theta(\delta^{-80000j}).
\end{array}
$$
The particle radii in wavelengths are $fh/4$ in P, $fh(1/5+\xi t/20)$ in R, and $10^{-3} f h\beta$ in T. In T the spacing variable $q$ in the four-center formula has standard deviation $1/\sqrt{12}$, giving rms displacement $\sqrt3\,\beta h/\sqrt{12}$ about its conditional mean at fixed orientation and visible parent. The field contrast in T is always exactly $D$ inside a particle relative to air. The active coefficient in P has standard deviation $D/\sqrt{12}$ at a given sphere, and the radius in R has standard deviation $\xi h/\sqrt{4800}$.

These rates are extremely far from a claim of optimality. They supply a lower guarantee on the width of a chosen localized window and an upper bound on asymptotic tail length, at a specifically prescribed multiscale randomness. The arguments provide no similar conclusion for the comparison laws with bias zero everywhere.

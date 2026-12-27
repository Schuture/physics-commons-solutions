# Equal spheres with independent displacements and fixed relative radius

**Theorem J (proved).** This is a positional-disorder version of [Theorem T](tetrahedra.md) with a different response mechanism. It gives the powers of P in [Theorem Q](power-packing.md), with $j=m$ even though **all balls have one radius and one permittivity**. The radius is a fixed fraction of the microscopic pitch, independent of how weak the contrast is. Each center can vary freely in three dimensions. In a pair, moving one center can increase or decrease the local interaction depending on polarization. We use the size of a gradient and a one-dimensional variation bound in place of monotonicity. No positive derivative of all eigenvalues in a common direction is assumed.

## 1. Model, scales and statement

Fix $m\ge3$ and $\delta>0$. Use the Poisson parent process of [Theorem P](packing-poisson.md) and the visibility rule (T1) of [Theorem T](tetrahedra.md). More explicitly, the parent packing has minimum separation $h$ and covering radius $2h$. Disjoint groups of $m$ distant parents are selected by the independent oriented anchors of P. Keep every ungrouped parent. In each group independently draw the vector of keep decisions conditional on this geometry and the bias at its anchor, with probabilities $2^{-m}(1+(s/2)\prod_i(2b_i-1))$, $b_i=1$ for keep. The resulting kept parents have covering radius $\le7h$ by Section 2 of T.

Use the parameter rule (Q1) and Sections 2–3 of Theorem Q, with
$$
                 v_*=10^{-4},\qquad \beta=1
$$
in that rule. In particular $D=D_0/6$, the physical anchor bias is $\mathfrak s(\Phi_0(a_h))$, and $h$ is (Q9). For center placement write
$$
 \ell=h/8,\qquad \tau=1/25,\qquad v=4\pi(.4)^3/3 .
$$
At each kept parent $c_i$ place two balls, labeled by $\pm$, at
$$
    c_i+\ell\,O_i\left(\pm\tfrac12 e_1+\tau(t_{i,\pm}-\tfrac12\mathbf 1)\right),
 \quad t_{i,\pm}\text{ independent uniform in }[0,1]^3 .              \tag{J1}
$$
Here $O_i$ are independent uniform orthogonal matrices as in Section 2 of T. All this extra randomness is independent of the preceding choices. Use radius $.4\ell=h/20$ and permittivity $1+D$ in every ball, one outside, and permeability one throughout. A center is within $.54\ell$ of its parent. The separation within each pair is in $[.96,1.05]\ell$, and separations across parents are at least $h-1.08\ell$. All interfaces are disjoint. Each of the three displacement coordinates in its rotated frame has standard deviation $\tau\ell/\sqrt{12}$.

With these rules the conclusions are as follows.

* The law is stationary and mixing. Almost surely the centers have no nonempty periodic subset and no bounded-displacement matching to a periodic point set. Joint laws of up to $m-1$ dielectric point evaluations and all point factorial moments through order $m-1$ agree with those of the isotropic comparison using independent fair bits at grouped parents. The **full** law uses the distorted template in the probabilities of groups, as in T. Conditional on potential pairs, orientations and visibility (before displacement), displacements of **all individual balls** are independent with bounded densities in their respective cubes.
* In the full Maxwell model, almost surely $(0,F]$ lies in the spectrum. On the open window $J^\circ=(f'-d,f'+d)$ of Theorem Q there is pure point spectral subspace, exponential eigenfield decay of Euclidean amplitude length at most $64/d$ in conventional units, and the uniform-in-time assertion (7). All powers in Section 5 of Q apply with $j=m$. Thus, for fixed $m$ and sufficiently small contrast, the frequency width is $\Theta(\delta^{103m})$, the relative width $\Theta(\delta^{200m})$, and a sufficient amplitude length in vacuum wavelengths is $O(\delta^{-200m})$. The undeformed template side is $\Theta(\delta^{-97m})$ wavelengths. Here $D\in[\delta/12,\delta/6]$ at sufficiently small $\delta$. The explicit rule can choose smaller increments for larger allowances.
* The radius in vacuum wavelengths is $hf/20$. The mean volume fraction is independent of $\delta$ for fixed $m$, since the mean kept fraction in a group is always $1/2$ and the unscaled group process does not depend on $\delta$. For example the volume fraction in expanding cubes is bounded below in the limit inferior by $(2(1/20)^3)/7^3$ by the covering radius and boundary allowance. These are small, designed pairs of particles. This is not a theorem for a fluid of uncorrelated spheres.

The quantitative construction and the field estimates are analyzed separately below. [Numerical checks](../code/pairs.py) and [output](../data/pairs.log) include direct integration of the shape response, interactions with other pairs, and the variation estimate.

## 2. What carries over from P, T and Q

Use the actual infinite-stage process, with the finite-stage version only for the homogeneous auxiliary laws and the initial estimate as in Q. In the homogeneous law (P4), visits to fewer than $m$ parents in each group have identical statistics at the two biases. In a visit to each of $m$ distinct parents of a group, the difference of joint visibility probabilities is $2^{-m}$. Every ball is within $2h+h/4$ of its target. Thus the leading sign estimate (P5)–(P6) still holds. Even one ball per visit contributes volume divided by two of $v/(2\cdot 8^3)>10^{-4}$ in parent units. With the stage-zero selection bound of [the static proof, Section 1](power-static.md), this gives the prescribed $b_*$ as a lower bound at order $m$. For all higher coefficients the absolute difference is at most two by the projection norm, so (Q2) holds with $\beta=1$ by the same geometric bound. This case does not need the stronger higher-coefficient estimate used for shrinking tetrahedra.

The stationary primal and dual tests, computability by the bounded raw-input integrals and continuity in bias apply unchanged. The two independent displacement vectors per parent are extra uniforms. Tie and interface events have measure zero. The potential pair always fits inside radius $h/4$ of its parent. The localization of the raw input up to each finite stage, the bounds (Q4)–(Q5) on homogeneous tests and the common-input comparison of tiles in (Q6)–(Q12) therefore use the same enlargements, independence and constants. In reference coordinates flatten $\Phi_0$ by (28) about **each potential parent**, using inner and outer radii $h/4,h/3$, independently of all displacements. This translates the whole potential pair. Thus $Q=I$ near the balls and is independent of their jitters. Reference parents have separation $\ge .99h$ and kept covering radius $<8h$. This proves (6) conditional on the environment alone with exactly the parameters (Q10). We will also use
$$
   0<D<10^{-32},\qquad d\le D,\qquad
   h F\le D^6,\qquad \kappa:=\|Q-I\|_\infty\le D^3 .                  \tag{J2}
$$
Indeed the formula for $b_*$ already gives $b_*<10^{-32}$ at $m=3$ and decreases, $\rho\le D^m$ in (C2) with the input of Q, $U^{-1}=\rho^{200}$, and $hF\le U^{-323}$, $\kappa\le1200 U^{-400}$.

Mixing follows from the same factor of the independent mixing inputs as in P, Section 5. The comparison of joint laws and factorial moments uses the visibility bits exactly as in T, Section 6. In particular each point observation depends on at most one bit. Infinitely many near-periodic finite patches of both pitches $1.02h$ and $1.60h$ occur by the stage-zero argument of P. Require all their parents visible, an event of uniformly positive conditional probability at each fixed size. Their two distinct limiting densities, now twice the parent densities, give the displacement obstruction. Almost surely no arithmetic progression of three distinct centers occurs, by the independent continuous displacements conditional on the preceding geometry and a countable union. This proves the no-period claim. For spectral occupation also require the orientations and displacements to approach the same prescribed values throughout the $1.02h$ patches. As in T, Section 6, and [R, Section 6](radii.md), the perfectly repeated arrangement has a lowest band starting at zero and reaching at least $1/(2\cdot1.02h\sqrt{1+D})>F$. Every such finite approximation has positive probability, and the cut-off Bloch residuals tend to zero, by absolute continuity of field energy on the shrinking symmetric differences of balls. These arguments require no concentration estimate on moving interfaces.


## 3. The leading response for a true Maxwell field

Use the untwisted test tori of Theorem L, of any radius $R\ge 1$. Denote the positive magnetic quotient eigenvalues by $\lambda_j=f_j^2$. Fix any energy-normalized eigenfield at $f\in J_{2d}$. We can take $H$ real and $E$ purely imaginary, since the magnetic equation and the weighted gradient orthogonality are real. We will need the estimate for real representatives, including at multiple eigenvalues. In this section denote the real electric field $iE$ by $E_0$. All norms are unweighted except where indicated.

Call a kept reference parent interior if its center is inside the test box at distance greater than $h/2$ from its faces. Move just the $+$ ball of each interior parent, at velocity $\tau\ell w_i$ for an arbitrary unit or shorter real $w_i$. These are allowed parameter directions by the orthogonality in (J1). Multiply each velocity by a radial cutoff one through radius $.4\ell$ and zero from $.45\ell$ on, centered on the ball, using the cubic $3t^2-2t^3$ with $t=(.45-r/\ell)/.05$ in between. The supports are disjoint, avoid all other balls and lie in $Q=I$. Write $X$ for the summed field and
$$
            M_X=(\operatorname{div}X)I-DX-DX^T .
$$
Then $\|DX\|_\infty\le2$, $\|M_X\|_\infty\le10$, with both matrices zero on the balls. As in (T6), the map $x\mapsto x+sX(x)$ implements the exact displacements for small $s$. Pulled to the old torus the weights change by
$s\operatorname{diag}(M_X,\varepsilon M_X)+O(s^2)$.
We estimate
$$
               \mathcal R=\int H^T M_X H+ E_0^T M_X E_0 .             \tag{J3}
$$
The omitted factor $\varepsilon$ equals one on the support of $M_X$.

Let $\Pi$ project onto torus gradients. Denote the transverse projections by $H_T,E_T$ and their averages on the cubes $B_i$ of side $h/2$ centered at interior parents by $k_i,p_i$, respectively, with $p_i$ electric. The estimates (T7)–(T8) hold, since the retained cover is $<8h$, the cubes are disjoint and (J2) bounds all errors there. In particular the sums of $h^3(|p_i|^2+|k_i|^2)$ are at most 16, $\sum_i h^3|p_i|^2\ge 10^{-8}$, and the transverse gradients have norms at most $20F$. For clarity, the lower bound uses one such $B_i$ in each $32h$ tile, as the nearest parent to the tile center is interior. The field $E_T$ has norm at least $1/5$ by equipartition and the projected divergence constraint.

Write $\chi$ for the actual ball indicator, $\chi_i$ for the union of the two balls of interior parent $i$, and put
$$
        B=\sum_i \chi_i p_i,\qquad U_b=\Pi B,\qquad \|B\|\le1
$$
by the volume $2v\ell^3$ per parent. Then
$$
 \|E_0-E_T+D U_b\|\le 10D^2,\qquad \|H-H_T\|\le\kappa.               \tag{J4}
$$
Indeed $\|\Pi E_0\|\le(1+D)\kappa+D$ and
$$
 \|\chi E_T-B\|\le 10hF+\sqrt{500hF}.
$$
Use cube Poincaré on the complete interior pairs and the seam-strip estimate of R, Section 3, for the remaining balls, all within $h$ of the faces. The projected equation $\Pi\varepsilon Q E_0=0$ gives the first inequality of (J4), with errors at most $(1+D)\kappa+D(\|\Pi E_0\|+\|\chi E_T-B\|)$. The other inequality follows from $\Pi Q H=0$.

There is an important cancellation in (J3). Let $X_i$ be the field of one motion, $p$ a constant vector and $W=H$ or $E_0$. Integration by parts gives
$$
 \int p^T M_{X_i} W
  = \langle\operatorname{div} W,p\cdot X_i\rangle+
       \int \sum_{j,k}p_j (X_i)_k(\partial_j W_k-\partial_k W_j).
$$
The first term vanishes exactly. The gradient of the scalar test is supported where the material and metric are the identity, so one may use the weighted divergence. The second term has absolute value at most $|p|\|X_i\|_2\|\operatorname{curl}W\|_{\operatorname{supp} X_i}$. These operations use only distributional divergence and $L^2$ curl. With $p=k_i$ or $p_i$ the sum of these absolute values is $\le 100 hF$ for each field by disjointness, $\|X_i\|\le h^{5/2}$, (T8) and the curl equations. Also $\int M_{X_i}=0$.

We may thus use the differences $H-k_i,E_0-p_i$ on the corresponding supports at a total cost at most $400 h F$. The first difference has combined norm $\le\kappa+10hF$ and the second equals $-D U_b$ to combined error $\le 10D^2+10hF$, by (J4) and cube Poincaré. The norm bound on $M_X$ now proves
$$
     \left|\mathcal R-D^2\int U_b^T M_X U_b\right|\le 10^5 D^3.        \tag{J5}
$$
This is uniform over choices of the directions and over the entire test torus. In particular a transverse approximation dropping the term $-D U_b$ would drop the leading effect.

## 4. Controlling every pair, including all periodic images

Translate the supports of $B$ as above with their constant values fixed, obtaining $B_s$. Then
$$
      \int U_b^T M_X U_b
          =-\left.\frac{d}{ds}\langle B_s,\Pi B_s\rangle\right|_{s=0}.
                                                                          \tag{J6}
$$
For proof use the supremum of $2\langle B_s,u\rangle-\|u\|^2$ over torus gradients. As a trial transport the original optimizer $U_b$ by the covector change of (T6). It remains a periodic gradient by composition of the scalar potential with the inverse map. The linear term is unchanged, since the map on each ball is a translation. The derivative of the cost is the left side. Trial comparison for both signs gives equality once differentiability is established.

In this quadratic expression the individual self terms are constant by translation invariance. For two distinct balls with displacement $x$ the derivative with respect to $x$ of the matrix of their interaction is
$$
   (v\ell^3)^2 \sum_{n\in\mathbb Z^3} \nabla K(x+P n),
   \qquad
   K(y)=\frac{I-3\widehat y\widehat y^T}{4\pi |y|^3},                 \tag{J7}
$$
where $P$ is torus side. Indeed use the heat-kernel approximation of (P5) on the torus, obtained by periodizing Gaussians. Fourier series give the gradient projection in the limit. Off the periodic diagonal the spatial derivative is the integral of third derivatives of the Gaussian. Their absolute integral over time is bounded by $C|y|^{-4}$ by scaling, summable over images at positive separation. Thus the differentiated integrals converge uniformly in a neighborhood of any separated configuration. The undifferentiated matrix elements converge by the projection limit, which also gives differentiability. The limit kernel for the derivative is the derivative of (P5). Its entries are harmonic on the separated balls. Take the spherical mean in each ball to obtain the displayed formula. This proves (J6)–(J7) without summing the non-absolutely convergent undifferentiated point kernels.

For unit real $p$, write $y=L n$ with $n$ a unit vector and $z=n\cdot p$. Then
$$
 |\nabla_y(p^T K(y)p)|=\frac{3}{4\pi L^4}\sqrt{1-2z^2+5z^4}
                    \ge \frac{3\sqrt{.8}}{4\pi L^4}.
$$
This follows by differentiating the radial and tangential parts. For each $i$ choose $w_i$ opposite to that gradient for $p_i$ at the actual displacement from its partner, zero if $p_i=0$. The zero image of each partner therefore contributes to the right side of (J6) at least
$$
              2\tau v^2\ell^3\,\frac{3\sqrt{.8}}{4\pi(1.05)^4}|p_i|^2 .
$$
The factor two counts both orders of the pair. All remaining terms involving a moving ball can be counted with displacement derivative on that ball only, again with factor two by symmetry. When both members move the derivative is the sum of these contributions. Self terms may be omitted.

Measure distances of parent centers and their periodic images in units $h$. The interior parents and images have separation at least $.99$, including across the seams by the $h/2$ margin. The sum of inverse fourth powers of positive distances $r$ from a given parent is below 68. Indeed count points through radius $x$ by $(1+2x/.99)^3$ using disjoint balls of radius $.99/2$, and integrate against $4x^{-5}$ for $x\ge.99$. For these parents all relevant sphere distances are at least $.85rh$ since $1.08\ell<.15\cdot .99h$. Use the bound $12/(4\pi |y|^4)$ on every unit directional derivative of $K$. There are two spheres per other parent, and $|p_i||p_j|\le(|p_i|^2+|p_j|^2)/2$ with identical row and column bounds including images. The error in the lower bound on (J6) is at most
$$
           2\tau v^2\ell^3\,
           \frac{2\cdot 12\cdot68}{4\pi(.85)^4 8^4}\sum_i |p_i|^2 .
$$
The two dimensionless factors after $2\tau v^2\ell^3$ are respectively $>.175$ and $<.061$, with difference $>.1$. The net lower bound is thus at least $10^{-14}$ by (T8), $2\tau v^2(.1)10^{-8}/512>10^{-14}$. Combining (J2) and (J5),
$$
                   \mathcal R\ge10^{-15} D^2 .                         \tag{J8}
$$
The selected direction may depend on the eigenvector. In contrast with (T11), we do **not** apply a simultaneous monotone shift.


## 5. A uniform variation estimate for ordered squared levels

Condition on the geometry, visibility, orientations, all $-$ displacements and all noninterior displacements. The $n$ remaining scalar displacement coordinates of the interior $+$ balls are independent and uniform. We have $1\le n\le 27 M R^3$, $M=1024 h^{-3}$, by the cover and separation. Fix one coordinate and vary it on its whole unit interval. Put $N_R=10^6 F^3 R^3$ as in (9). Uniformly on every such slice and for $j\le N_R$ we claim
$$
 \operatorname{Lip}(\lambda_j)+
   \operatorname{Var}_{(0,1)}(\lambda_j')\le 10^{11} j F^2 .         \tag{J9}
$$
The variation here is total variation of a representative of the almost everywhere derivative. There is no factor involving the inverse spacing of consecutive levels.

Here are details of the variational estimate. For all these ranks $\lambda_j\le10^5 F^2$ by the vacuum upper trial with labels $|n_l|\le\lceil100FR\rceil$, omitting the origin, and the two quotient comparisons from (2), since each weight is between $1/2$ and 32. There are enough modes and the vacuum squared frequencies in that trial are at most $3(101FR)^2/(2R)^2$. For an increment $s$ in the chosen coordinate, $|s|\le .01$, use the transport of Section 3 starting from the current point of the slice. The scalar is fixed by this pullback. In the support of the change the new metric is
$$
    Q_s=\det(I+sDX)(I+sDX)^{-1}(I+sDX)^{-T} .
$$
Elsewhere it is the old metric. Relative to the old metric, both $Q_s$ and its inverse (relative to the old inverse) differ by at most $20|s|$. Their linear terms are $sM_X$ and $-sM_X$ on the support, and both quadratic remainders cost at most $500s^2$. For instance the determinant has linear term of size at most $6|s|$ and remainder at most $(12+8|s|)s^2$ by expanding in columns. Its reciprocal has remainder at most $60s^2$ by scalar inversion. The matrix inverse has linear part bounded by $2|s|$ and remainder $\le 4s^2/(1-2|s|)$. Multiplication gives the stated estimates, using the identity metric on the support.

Let $S_j$ be the sum of the first $j$ positive squared frequencies, with $S_0=0$. The form comparisons for numerator and quotient mass give Lipschitz bound $10^7 j F^2$ for each $S_j$, first locally then by subdivision. For the second difference take the current first $j$ quotient eigenvectors as a fixed trial space for both signs. Use representatives orthogonal to the kernel in the current metric and orthonormal for this mass. On the trial space the new quotient mass matrix $B_s$ has expansion $I+sB'+O(1000s^2)$ with $\|B'\|\le10$, where the notation $O(C s^2)$ in this paragraph bounds the norm by $C s^2$. Indeed minimizing over kernel additions reduces the bare new mass by at most $(20|s|)^2/(1-20|s|)$ times the old mass by completing the square, as the old cross term is zero. Also $\|B_s-I\|\le20|s|$ by comparison before minimizing. Thus $B_s^{-1}=I-sB'+O(1500s^2)$. The new numerator matrix $A_s$ has the above relative inverse-metric expansion with respect to the old numerator $A_0$.

At the current parameter $\operatorname{tr} A_0=S_j$. At the changed point $S_j$ is bounded above by $\operatorname{tr}(B_s^{-1}A_s)$, by min–max for the compressed levels. The constant term is $S_j$, the linear terms cancel on adding the two signs, and the absolute error per sign is at most $10^4 s^2 S_j$. For example bound the cross term by $20^2 s^2 S_j$ using the two first difference bounds and the trace norm inequality $\|A_0^{1/2} W A_0^{1/2}\|_1\le \|W\|\operatorname{tr} A_0$ from Hilbert–Schmidt Cauchy–Schwarz. Consequently $S_j(t)-10^9 j F^2 t^2$ is concave on the unit interval. The midpoint inequality holds locally at all steps through $.01$, and implies concavity by subdividing any segment into equal fine steps and using continuity. The derivative of the concave function has a nonincreasing representative of size at most $3\cdot 10^9 j F^2$ by the Lipschitz estimate. Adding the quadratic back gives variation at most $10^{10}jF^2$. Apply this also to $S_{j-1}$ to obtain (J9) for their difference.

For any interval $I\subset J_{2d}$ let $I^2$ be its squared-frequency image. Clip $\lambda_j$ to $I^2$ and subtract the lower endpoint to obtain an absolutely continuous $Z$. Integration by parts against the derivative of bounded variation gives
$$
 \int_0^1 1_{\{f_j\in I^\circ\}}|\lambda_j'|^2\,dt
  =\int_0^1 Z'\lambda_j'\,dt\le 10^{12} j F^3 |I| .                  \tag{J10}
$$
Indeed the endpoint terms and the variation cost at most $|I^2|(2\operatorname{Lip}(\lambda_j)+\operatorname{Var}(\lambda_j'))$ and $|I^2|\le2F|I|$. The clipped derivative vanishes a.e. at the endpoints of the range, since any interior extremum where the derivative exists has zero derivative. The formula also follows by integrating step-function approximations to the derivative of bounded variation, whose discrete variations are bounded by the same value.

## 6. Concentration and conclusion

At almost every point of the remaining parameter cube all partial derivatives of all ordered levels exist, by slice Lipschitz continuity and Fubini. For any frequency in $J_{2d}$,
$$
             \sum_{\alpha=1}^n |\partial_\alpha\lambda_j|^2
                   \ \ge\ 10^{-32} d^4 D^4 / n .                    \tag{J11}
$$
To see this, at such a point, if several ordered levels agree, all their derivatives along a given coordinate agree because their nonnegative differences are at a minimum. For the first-order pencil the response form on that cluster is scalar for this coordinate. Indeed, take an orthonormal eigenbasis of the perturbed cluster and pass to a subsequence converging to a basis of the old one, possible by the uniform residual estimate for the pulled-back pencil, finite multiplicity and isolation as in (10). Testing each perturbed equation against **every** old eigenvector shows that the limiting basis diagonalizes the compressed response form with entries $-\partial_\alpha f_j/f_j$, all the same. Therefore for a single chosen normalized representative with $H$ real, the partial derivative of $\lambda_j$ equals $-2 f_j^2$ times its (J3) for the coordinate motion, simultaneously for all the coordinates. By linearity and (J8) there is a combination with each coefficient bounded by one of size at least $2 f_j^2 10^{-15}D^2$. Cauchy–Schwarz proves (J11). The use of a real representative is justified by untwisted boundary conditions for the local tests. The actual spectral conclusions hold on the complex field space.

Combine (J10) on all slices with (J11), sum over $j\le N_R$ and slightly enlarge intervals to include endpoints. For intervals strictly inside $J_{2d}$ this gives, uniformly in the conditioning,
$$
 \Pr\{\text{some level in } I\}
 \le 10^{44} n^2 N_R^2 F^3 d^{-4}D^{-4}|I|
 \le 10^{60} M^2(F/d)^{10} R^{12}|I|.                              \tag{J12}
$$
This replaces (11). The cost is a larger power of the volume. It still suffices in (12). For the two big boxes there, condition on the geometric data before the independent jitters, and condition further for each single-box use of (J12). The relevant parent lists in the two boxes are disjoint. Using $109 L^3$ tests per list and $N_L$ levels per test, the new right side of (12) is at most
$$
                10^{72} M^2(F/d)^{13} L^{21} e^{-\sqrt{\ell_0}},
$$
where here $\ell_0=L_k$, $L=L_{k+1}$. To check (17), the prefactor without the power of $L$ is at most $B^3$ with $B$ of (5) and density bound two. Use $\log(2B^3)\le4\sqrt{\ell_0}/4096$ and $121\log L<\sqrt{\ell_0}/2$ for $\sqrt{\ell_0}\ge65536$. The other term of (17), including the error of (P8), is unchanged. The local approximations there use independent rotations and displacement uniforms attached to the raw proposals. The same neighborhoods suffice by the parent cutoff and the displacement bounds. Thus the induction of Section 8 of P closes, including the conditional start (Q12), and gives the stated spectral, tail and time assertions by Sections 5–6 of L and the map back to physical space. This completes the proof.


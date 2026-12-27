# 48. Estimates on the anisotropic wave surfaces

**Proved.** We adapt the resolvent and angular estimates to a real symmetric static tensor $H$ close to identity. No bound on the separation of its principal values is needed. Use the notation of Section 47. The positive parameter $\rho_0$ below may vary in a fixed compact interval about one, say $[0.9,1.1]$, taking $\|H-\mathbf1\|$ sufficiently small. Let $\rho=\rho_0+i\delta$, $\delta=h\kappa^d$ with $h$ in the large fixed interval of Section 23.1. All estimates here are uniform in $\rho_0$.

## 48.1 Radiation correction and the radial limit

Use (22.6)–(22.7), with $\rho_*$ replaced by $\rho_0$ and $C_0=H-\mathbf1$ in its indicated order. In particular the comparison matrix $P_*$ on the inner region is
$$
                      |v|^2 T(v)-\rho_0 H .
$$
Here $T(v)$ always means projection onto $v^\perp$. The matrix at $v=0$ uses the polynomial for $|v|^2 T(v)$. Outside the annulus $1/2<|v|<3/2$ within the cutoff ball the inverse is uniformly bounded. This follows by continuity from $H=\mathbf1$ using (19.6) and the chosen smallness. On a ray $v=r u$ with unit $u$ put
$$
      a_u=u^T H u,\qquad L_u=\mathbf1-u u^T H/a_u,\qquad
      W(u)=H-H u u^T H/a_u .
$$
Use $W(u)$ on $u^\perp$, with eigenvalues $b_i(u)$ as in Section 13.4. The inverse distribution on the annulus is
$$
        P_*^{-1}(r u)=
       L_u [r^2\mathbf1-\rho_0 W(u)-i0]_{u^\perp}^{-1}L_u^T
                           -\frac{u u^T}{\rho_0 a_u}.          \tag{48.1}
$$
The bracket acts by zero on $u$. This is ordinary block inversion in the longitudinal and transverse splitting off the two possible singular radii, with the positive-energy boundary prescription on each transverse eigenvalue. The eliminated longitudinal block is $-\rho_0 a_u$. In particular $L_u^T=\mathbf1-Hu u^T/a_u$. On projecting its output transversely this is $T(u)D(u)$ with (12.7).

We verify the analogue of (22.8) and the weak convergence of the inverse to (48.1) for fixed smooth $S$, also for families with bounded first derivatives. On the annulus use $s=r^2$. For $P_\kappa(r u,\rho_0)$ the real-parameter transverse Schur complement is Hermitian
$$
           F(s)=s\mathbf1-\rho_0 W(u)+O_{C^2}(\sqrt\kappa).
$$
This follows from (19.10) and the bounded longitudinal inverse. Each ordered eigenvalue increases with difference quotients in $[1/2,2]$. For $P_\kappa(r u,\rho)-\kappa^d S(r u)$ the negative imaginary part is at least $c\delta$ for $h$ sufficiently large relative to the prescribed bound on $S$, since the $\rho$ derivative of the real-parameter matrix is $-H+O(\sqrt\kappa)$ there. The same holds on the transverse Schur complement $B(s)$ by testing on the vector solving the longitudinal equation. We have $\|B-F\|\le C\delta$. Consequently
$$
     \|(B-i y\mathbf1)^{-1}\|
          \le C\sum_i (|\lambda_i(F(s))|+\delta+y)^{-1}
                                             \qquad(y\ge0).
$$
Indeed use the imaginary bound when the least absolute eigenvalue of $F$ is at most a large fixed multiple of $\delta+y$, and otherwise perturb the inverse of $F$. The slope bounds and the block inverse give (22.8), with no smoothness requirement on $S$ for these norm estimates.

For smooth $S$, $B'=\mathbf1+O(\sqrt\kappa)$. Apply (43.8) on this annulus. The integrated error in the derivative of $\log B$ compared to $B^{-1}$ is bounded by $C\sqrt\kappa(1+|\log\delta|)$ as there. The logarithm converges in $L^1(ds)$ to the matrix logarithm of $s\mathbf1-\rho_0 W(u)-i0$. For a direct uniform argument, delete intervals of radius $\gamma$ about the at most two limiting roots. On the complement use (43.8) with the inverse uniformly controlled at small $y$ and the large-$y$ integrable tail, giving convergence for fixed $\gamma$. On the deleted intervals the integrated norms of both logarithms are bounded by $C\gamma(1+|\log\gamma|)$ by the preceding shifted inverse bound and the eigenvalue slopes. This proves the uniform assertion even at coincident roots. Integration by parts gives the bracket in (48.1). The remaining factors in the inverse formula converge to $L_u,L_u^T$ on the transverse slots and the stated longitudinal remainder, with error $O(\sqrt\kappa)$ before multiplication by the transverse inverse. These errors are harmless by its logarithmic $L^1$ bound. Thus (48.1) follows, with convergence uniform against test families with uniformly bounded $C^1$ norm (using the integrated log difference and its derivative error).

Define
$$
   S_{\rho_0}(q)=
     \chi(q)^2\int\chi(v)^2
       \mathcal H_\infty(q,v;\rho_0)[P_*^{-1}(v)]\,
                                          \frac{dv}{(2\pi)^d}.
                                                               \tag{48.2}
$$
The variable $q$ here is scaled. These matrices are smooth in $q$ with uniform bounds and continuous in $\rho_0$, by the radial formula, including its form as integration by parts with a logarithm. They are constant in $q$ on the inner ball, denoted $S^0_{\rho_0}$ there. By (47.5) and (48.1), for every vector $e$
$$
 \begin{split}
  e^*\operatorname{Im} S^0_{\rho_0} e
     &=\frac{\pi \rho_0^{\,1+d/2}}{2(2\pi)^d}
       \int_{\mathbb S^{d-1}} \sum_i b_i(u)^{(d-2)/2}
            v_i(u)^* L_u^T \Sigma_e L_u v_i(u)\,dS(u)
       >0\quad (e\ne0),
 \end{split}                                                    \tag{48.3}
$$
where $v_i(u)$ are the transverse orthonormal eigenvectors from Section 13 and $\Sigma_e$ is (12.7). Indeed off the singular radii the inverse is Hermitian and the left and right correction factors are adjoints. On those radii both factors in (47.5) are identity. The power of $\rho_0$ combines $\rho_0^2$ and the radial Jacobian. By (47.2) the positive matrix $\Sigma_e$ has positive trace. For nonzero $b$ in its range, $T(u)L_u^T b$ can vanish only when $b$ is a multiple of $H u$, as at the end of Section 13. This proves strictness. Compactness gives a uniform positive lower bound on unit inputs.

Consequently (23.4) has a solution $S=S_{\rho_0}+o(1)$ by the same contraction and approximate fixed point proof, using the radial limit and (47.5). We need only the $O(\kappa^\beta)$ covariance error times a logarithm to vanish, as it does in (22.2). The uniform pair and higher cumulant estimates are those of Section 47.

## 48.2 Why the angular gain survives

Here is a replacement for the spherical band estimate in (18.2). Let
$$
       P_\rho(x)=\det(|x|^2\mathbf1-xx^T-\rho H)
$$
for real $\rho$ in the stated compact interval. Its zero set consists of the sheets $r_i(u)u$ with $r_i(u)=(\rho b_i(u))^{1/2}$, by longitudinal elimination. It is compact and avoids zero. In this subsection $P_\rho$ is a scalar polynomial. For offsets $a$ in any fixed bounded set there are $c,C>0$ with
$$
  (\sigma\times\sigma)
  \{(u,u'): |P_\rho(a\pm r_i(u)u\pm r_j(u')u')|\le\tau
            \text{ for some signs and indices}\}
                 \le C\tau^c,\qquad 0<\tau<1 .                \tag{48.4}
$$
Here $\sigma$ is normalized surface measure.

Take the product of the expressions inside the absolute values over all indices and both independent signs. The product is real analytic on the two spheres with parameters $a,\rho$. Indeed it is an even polynomial in each radius, and a symmetric polynomial in the list of squared radii at each direction separately, hence expressed through the elementary symmetric functions of the lists. For two radii this follows just by expanding sums of powers via their sum and product. These elementary symmetric functions are analytic by the trace and second coefficient of $W(u)$, with its one zero eigenvalue. The product is bounded by $C\tau$ on the set in (48.4).

For fixed parameters this analytic function is not identically zero. Work on open patches of regular real analytic radii. Such patches exist because in dimension three the discriminant of the two roots is either positive somewhere or identically zero, in which case the common root is half their sum. In dimension two there is just one positive root. A vanishing product would force one factor to vanish on a product of smaller open patches, by real analyticity or the finite union of closed zero sets. Each radial patch is a regular hypersurface since its radius is strictly positive. No patch can be planar on an open subset, since then the restriction of the polynomial $P_\rho$ to an affine hyperplane would vanish on an open subset, hence everywhere on that hyperplane, in contradiction to compactness of its zero set. Thus we can choose one point on each patch so their normals are nonparallel. Otherwise all the normals on the first patch would be parallel to one fixed normal, making it locally planar. At that pair of points the differential of the signed sum has full rank: the sum of the two tangent spaces is the full ambient space. Varying a nonsingular set of $d$ parameters shows that the sum contains an open set. The polynomial would vanish there, which is impossible.

For completeness, at each point of the two spheres and each parameter, the product either is nonzero or has a nonzero directional derivative of some finite order in **angular** coordinates. Otherwise analytic continuation on the connected product of spheres would give the excluded identity. Choose a small coordinate box and parameter neighborhood on which the magnitude of that derivative stays bounded below. Use a finite cover by compactness. In each such box, along lines in this coordinate direction where the order is $m\ge1$, the length of the sublevel set is $O(\tau^{1/m})$. If its length is $l>0$, choose $m+1$ points separated by at least $l/(3m)$ there by successively deleting intervals of radius $l/(3m)$. Their divided difference is at most $C_m\tau l^{-m}$ in magnitude and equals the $m$th derivative somewhere divided by $m!$ by repeated Rolle's theorem. Order zero needs no estimate at small $\tau$. Integrating on the other coordinates proves (48.4).

Now use $b$ as in Section 23.2. In scaled variables, away from distances $\kappa^{1/4}$ **in radius** from every sheet, $b(\kappa x)\le C\delta/\kappa^{1/4}$ by the radial perturbation estimates. If the arguments of all three factors in (18.2) are within those neighborhoods, replace the first two radii by exact sheet radii at their directions. The resulting signed sum plus scaled offset has $|P_{\rho_0}|\le C\kappa^{1/4}$ by bounded derivatives on the relevant compact set, since the third argument was close to a sheet. The scaled offset is bounded on this event. By (48.4) the angular measure has a power gain. The uniform radial bounds then prove (18.2) with some fixed positive power of $\kappa$, absorbing logarithms. The four-factor version follows as before. This argument does not require convexity of either sheet or a lower bound on any curvature.

**Numerical.** The [angular and splitting tests](../data/check_anisotropy.txt) check the inverse, the angular form in (48.3), small sublevel sets with offsets, and radial integrals with order-one branch splitting.

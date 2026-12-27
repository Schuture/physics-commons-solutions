# 7H. Absence of localized eigenmodes in physical space for stacks

**Proved.** We give a spectral statement for **each realization** of a larger class. It uses transverse periodicity and applies both to the transmitting stacks in Section 7F and to the attenuating stacks in Section 5. The result concerns the operator on physical $\mathbb R^d$. In the latter example coherent attenuation of a plane wave is therefore compatible with purely absolutely continuous physical spectrum.

Let $d=2,3$, $x\in\mathbb R^{d-1}$ transverse, $y\in\mathbb R$, and $w=1+\lambda I$, $\lambda>-1$, with measurable indicator $I(x,y)$ of period one in each transverse coordinate. Suppose $I(-x,y)=I(x,y)$. In fact we can allow any measurable transversely periodic weight with
$$
       0<c_w\le w\le C_w<\infty,\qquad w(-x,y)=w(x,y).
                                                               \tag{7H.1}
$$
Then on a low positive interval $(0,E_0)$ the physical spectrum of the Maxwell system and of (5.3) is purely absolutely continuous in energy $E=k^2$. No dilution is required. Given any $0<k_0<\pi$ one can take $E_0=k_0^2$ if $\|w-1\|_\infty$ is sufficiently small depending on $k_0$. We make no stochastic assumption in this proof, even in the noncompact coordinate $y$. One can translate the transverse origin to the inversion center.

## H1. Forms and fibers

Use the scalar pencil $-\Delta-z w$ on $H^1$ and the magnetic pencil
$$
           L-z,\qquad
           L=-\Delta+\operatorname{curl}\,(w^{-1}-1)
                                           \operatorname{curl} . \tag{7H.2}
$$
In dimension two take three components with derivatives zero in the extra transverse coordinate. The magnetic form is
$\int w^{-1}|\operatorname{curl} H|^2+|\operatorname{div}H|^2$.
In particular both forms have common $H^1$ domains, and are uniformly coercive after a constant shift. They define self-adjoint operators with scalar weight $w$ and magnetic weight one respectively, by the usual elementary closed form construction: take the Riesz representative of each $L^2$ right side in the shifted form norm to obtain a bounded positive injective symmetric inverse with dense range, then invert and shift back.

The additional gradient sector of (7H.2) is free. On the divergence-free sector it agrees with the positive magnetic Maxwell operator. To verify the equivalence with (5.2), let $B=w^{-1/2}\operatorname{curl}$ on the domain of the closed curl in ordinary $L^2$, so $B^*=\operatorname{curl}\,w^{-1/2}$ on its natural domain. The positive part of $B^* B$ acts on the divergence-free subspace, since fields with zero curl are the Fourier gradient subspace. Its form there agrees with (7H.2), because the combination of curl and divergence controls the full first derivative by Fourier transformation. The operator $BB^*$ is (5.2) on passing from $F$ to $w^{1/2}F$. Their positive parts are unitarily equivalent: the map $(B^*B)^{1/2}u\mapsto Bu$ is an isometry between dense subspaces of the orthogonal complements of the kernels, and extends by continuity, intertwining the two operators by factoring $B$ through this isometry. This is also a proof for piecewise constant $w$ with no extra interface smoothness. A zero-energy sector is irrelevant here.

The partial Fourier transform grouped by transverse frequencies $p+G$, $G\in2\pi\mathbb Z^{d-1}$ and $p\in[-\pi,\pi]^{d-1}$, identifies the physical space with the direct integral of the transverse-torus cylinders over $p$. Indeed Plancherel gives the identity by partition of transverse Fourier space into the translated cubes, and multiplication by transverse-periodic coefficients acts inside each fiber (first check trigonometric polynomials, then use bounded approximate identities on the torus). The same decomposition holds in the scalar weighted norm. The fiber forms use
$$
                 D_p=(-i\nabla_x+p,-i\partial_y)
$$
with the extra zero coordinate if needed, and $C_p=iD_p\times$ for curl. Write $A(p,z)$ for either pencil on this cylinder as an operator $H^1\to H^{-1}$. The resolvents at $\operatorname{Im}z>0$ are fiberwise by the inverse equation and uniqueness. For fixed $z$ they are bounded also between these two Sobolev spaces in the inverse direction, by taking the real and imaginary parts of the form and using the shifted coercivity (a lower bound and the adjoint bound give onto). Norm continuity of inverses gives measurability. The spectral measures are obtained by integration of fiber measures, as can be seen by testing the imaginary part of the resolvent against continuous energy tests and passing to the boundary using the Poisson kernel.

Because $\|D_p h\|^2\ge |p|^2\|h\|^2$, the physical low interval receives contributions only from small $|p|$. Fix $p=s n$ with $n$ a transverse real unit vector and $0<s<s_0$ small. A dash below is $\partial_s$ at fixed $n$. The pencil is polynomial of degree two in $s$ (for complex $s$ use that polynomial). Unit directions are compact. The exceptional single value $s=0$ will not matter for the full-space spectrum.

## H2. The radial derivative on approximate kernels

For $E>0$ sufficiently small we prove the following estimate. Given a sequence of real parameters approaching some $0<s<s_0$, $n$, $0<E<E_0$ and vectors $h$ on the corresponding cylinder satisfying
$$
                  \|h\|_{H^1}=1,\qquad
                  A(p,E)h=o(1)\quad\text{in }H^{-1},
$$
one has
$$
            \operatorname{Re}\langle h,A'(p,E) h\rangle
                                      \ge c s+o(1).            \tag{7H.3}
$$
Use the running parameter values in the calculations. All constants can be uniform for small parameters at fixed $\lambda$, with the $o(1)$ allowed to depend on the limiting $s,E>0$. In particular one does not require positivity on a broad, fixed energy projection as $s\to0$.

Let $P$ be the projection onto the transverse mean, $Q=1-P$. Denote $Ph$ by $u$. By coercivity and the approximate equation,
$$
 \|D_p h\|\le C\sqrt E\|h\|+o(1),\qquad
 \|h\|\ge c,\qquad \|Q h\|\le C\sqrt E\|h\|+o(1).             \tag{7H.4}
$$
Use $|G+p|\ge2\pi-s_0$ on $Q$. The block $QA(p,E)Q$ has an inverse $R_Q$ uniformly bounded $QH^{-1}\to QH^1$ for small $s,E$ by coercivity on this subspace. It depends analytically on $s$ in a fixed neighborhood by the inverse series. In particular the first two derivatives are uniformly bounded. The Schur form $S(s,E)$ on $P$ is obtained by substituting $h_0=u-R_Q Q A u$; thus $Q A h_0=0$. Then
$$
           \langle h,A'h\rangle=\langle u,S'u\rangle+o(1).
                                                               \tag{7H.5}
$$
Indeed $h_0-h=o(1)$ in $H^1$, and in differentiating the substituted form at fixed $u$ its two extra pairings vanish since the differentiated $h_0$ is in $Q$.

For scalars the Schur form is
$$
   -\partial_y^2+s^2-E P w P-E^2 P w Q R_Q Q w P .
$$
The last bounded operator after removing $E^2$ is even in $s$ by transverse inversion, with bounded second derivative. Hence its derivative is $O(s)$. Equations (7H.4)–(7H.5) prove (7H.3).

For (7H.2) first use divergence-free approximate vectors $\operatorname{div}_p h=0$. The assertions below are homogeneous for bounded vectors with the equation error $o(1)$ even if their norms tend to zero. Put $a=w^{-1}-1$. With $C_s$ denoting curl, also on transverse means, the Schur form is
$$
 \begin{split}
  S&=(-\partial_y^2+s^2-E)1+C_s T_s C_s,\\
  T_s&=P a P-P a C_s Q R_Q Q C_s a P .
 \end{split}                                                  \tag{7H.6}
$$
These are form compositions including the indicated curl derivatives in weak sense. On the $L^2$ space of transverse means, $B_s=\mathbf1+T_s$ and its first two derivatives have bounded norm. Indeed the coefficient $a$ is bounded, and curl acts both $L^2\to H^{-1}$ and $H^1\to L^2$. We also have a uniform **lower** bound $B_s\ge c\mathbf1$. For a mean vector field $g$ the form of $B_s$ is the minimum over $v\in QH^1$ of
$$
       \int w^{-1}|g+C_s v|^2+
                \|\operatorname{div}_p v\|^2-E\|v\|^2 ,
$$
where the integral in the first term is over the cylinder. This follows by solving for $v$, using $g\perp C_s v$. The same orthogonality bounds the expression below by
$c\|g\|^2+c\|D_p v\|^2-E\|v\|^2$
with $c=\min(1,1/C_w)$, giving the assertion by the gap on $Q$.

The diagonal blocks of $B_s$ between tangential components and between axial components are even in $s$, and the cross blocks are odd. Use the proper orthogonal transformation negating the two transverse axes and preserving $y$, combined with $x\mapsto-x$ on fields. It transforms curl at $s$ to curl at $-s$ and respects the coefficients and projections of (7H.6). In two dimensions negate also the omitted axis in this operation. Hence the cross blocks are $O(s)$ and the derivatives of the diagonal blocks are $O(s)$.

Use the Schur form in the equivalent representation
$$
       \langle C_s u,B_s C_s u\rangle+
             \|\operatorname{div}_p u\|^2-E\|u\|^2 .
$$
The mean $u$ is divergence free at the given $s$, so the derivative of its divergence term with $u$ fixed is zero. Write $u=u_n n+u_\perp+u_y e_y$, with $u_\perp$ tangential and perpendicular to $n$. Put $C_s' u=i n\times u$. The first key observation is
$$
   \langle C_s'(u_y e_y), B_s C_s u\rangle
                    = (E/s)\|u_y\|^2+o(1).                    \tag{7H.7}
$$
Indeed $C_s(u_y e_y)=s C_s'(u_y e_y)$ exactly, because the axial derivative of an axial field does not enter the curl. Test the approximate mean equation $S u=o(1)$ in $H^{-1}$ against $u_y e_y$ of bounded $H^1$ norm. Use the divergence constraint and the fixed positive limiting $s$. This proves (7H.7) without a commutation of $B_s$ with axial differentiation.

The vector $C_s' u_\perp$ is axial of norm $\|u_\perp\|$, and the axial component of $C_s u$ equals $s C_s' u_\perp$. By the lower bound, the cross-block estimate and (7H.4),
$$
  \operatorname{Re}\langle C_s' u_\perp,B_s C_s u\rangle
              \ge c s\|u_\perp\|^2-C s\sqrt E\|h\|^2+o(1).
$$
Also $|\langle C_s u,B_s' C_s u\rangle|\le
C s(\sqrt E+E)\|h\|^2+o(1)$ by the diagonal derivative estimate and the axial factor of $C_s u$ in the cross term. There is no term from $C_s'(u_n n)$. Thus (7H.5) gives the lower bound
$$
       2(E/s)\|u_y\|^2+2c s\|u_\perp\|^2-
                        C s\sqrt E\|h\|^2+o(1)
$$
for the radial derivative pairing, taking $E_0\le1$ for now.

To see that the positive terms suffice, (7H.4) gives $\|u\|^2\ge (1-CE)\|h\|^2+o(1)$. Pass to a subsequence with a limit of $\|h\|$ and use the trivial bound if the limit is zero. Otherwise $E\ge c' s^2$ up to $o(1)$ by (7H.4) since $\|D_p h\|\ge s\|h\|$. If either $\|u_y\|$ or $\|u_\perp\|$ is at least $\|h\|/3$, the positive terms are at least $c''s\|h\|^2+o(1)$. In the remaining case $\|u_n\|\ge\|h\|/2$ for small energies. By the divergence constraint and integration by parts on $\mathbb R$,
$$
        s\|u_n\|^2
             \le \|\partial_y u_n\|\|u_y\|
             \le C\sqrt E\|h\|\|u_y\|+o(1).
$$
This gives the same positive bound from $(E/s)\|u_y\|^2$. Choose $E_0$ sufficiently small to absorb the error proportional to $s\sqrt E$. This proves positivity on the divergence-free sector with uniform constants.

To include the remaining vectors write $J_s$ for the full gradient projection in the cylinder, the Fourier multiplier onto the line of $(G+s n,\xi_y)$ including the zero component in dimension two. It commutes with $A$ and is smooth near each $s>0$ with locally bounded derivatives on $H^{\pm1}$, since the frequency length is at least $s$ there. The projections of $h$ onto both sectors therefore still have $o(1)$ equation error. On the gradient component the derivative pairing is exactly $2s\|J_s h\|^2$ as $C_s J_s h=0$. For the mixed term differentiate
$(1-J_s)A J_s=0$
as a form identity. The two terms with $J_s'$ are $o(1)$ when tested on $h$, since one uses $A J_s h$ and the other $A(1-J_s)h$, with locally bounded $J_s'$. This gives vanishing mixed derivative pairing, including its conjugate. Combining with (7H.4) sector by sector proves (7H.3) for sufficiently small $E_0$.

For the additional weak-contrast assertion take $\sqrt{E_0}=k_0<s_0<\pi$. By smallness of $\|w-1\|_\infty$ the large-$s$ exclusion and coercivity on $Q$ hold uniformly since $2\pi-s_0>k_0$. In place of small $\sqrt E$ use $\|Qh\|_{H^1}\le C\|w-1\|_\infty+o(1)$ from the eliminated equation, and $\|D_p h\|\le C\sqrt E\|h\|+o(1)$ still holds. In the scalar proof the last term of the Schur form now has derivative $O(s\|w-1\|_\infty^2)$ since $QwP=Q(w-1)P$. For magnetic fields the lower bound on $B_s$ still holds by choosing $c$ close to one. The cross-block and diagonal derivative estimates gain a factor $\|w-1\|_\infty$ since every term of $T_s$ contains $a$. The positive terms above still bound $c''s\|h\|^2+o(1)$, and the negative errors are $O(s\|w-1\|_\infty)$ for unit vectors since $E$ is bounded. This proves the same derivative bound. For the sector argument on vectors of possibly small norm use the homogeneous estimate $\|Qh\|_{H^1}\le C\|w-1\|_\infty\|h\|+o(1)$ by (7H.4).

## H3. From radial derivatives to physical absolute continuity

On every compact positive $s,E$ rectangle within the indicated ranges the analytic continuation satisfies, uniformly in direction, for sufficiently small $\eta>0$ and $v\ge0$,
$$
 \big\|A((s-i v)n,E+i\eta)^{-1}\big\|_{H^{-1}\to H^1}
                           \le C/(\eta+v).                    \tag{7H.8}
$$
Indeed otherwise take a convergent subsequence of the real parameters and unit $H^1$ vectors with residual $o(\eta+v)$ as $v+\eta\to0$. The real pencil residual tends to zero. The negative imaginary part of the form on these vectors is exactly
$$
            \eta\langle h,W h\rangle+v\langle h,A'h\rangle ,
$$
where $W=w$ or identity, by the real quadratic polynomial in $s$. By (7H.3)–(7H.4) this contradicts the residual bound. The same reasoning for the adjoint, using positive imaginary part, gives the second lower bound needed for invertibility. Specifically in the fixed $H^1$ Hilbert structure composed with its Riesz inverse the lower bound gives closed range and the adjoint bound dense range.

Fix any cylinder test vector $g\in L^2$ independent of $s$, with $W$ as above, and integrate
$$
   (s-a)(b-s)
   \left\langle Wg, A(s n,E+i\eta)^{-1} Wg\right\rangle 
$$
on $[a,b]$ in such a rectangle. The weight is analytic and positive on the open interval. Move the path a fixed small height downward using (7H.8). The horizontal integral is bounded uniformly, and at each vertical side the vanishing polynomial contributes a factor $O(v)$, cancelling the endpoint singularity. It follows that the integral of the nonnegative imaginary part of the resolvent matrix element over every smaller interval in $s$ is uniformly bounded. The additional polar factor $s^{d-2}$ is bounded there. Integrate also in directions, using the two signs for a one-dimensional transverse parameter. Thus the positively weighted or unweighted average on any such smaller region has a bounded Poisson integral of its spectral measure. As in H4 of Section 4H, this measure is absolutely continuous on the energy interior. The same holds on any measurable subset of that transverse region by positivity.

Take a countable cover away from $s=0$, and vary the energy rectangles. For larger $s$ excluded by the low-energy bound use coercivity directly, using $E_0$ below the uniform threshold for $|p|\ge s_0$. The single transverse point $p=0$ has zero measure. The argument proves absolute continuity on the low positive interval for a dense family of physical data: in transverse Fourier fibers take simple functions of $p$ with cylinder vectors as values. Indeed disjoint supports in $p$ give sums of the measures just estimated. Density and continuity of spectral projections prove the claim for every input. This finishes the proof in physical space.

**Numerical.** [check_ac.py](../scripts/check_ac.py) tests the derivative on low Fourier-Galerkin spectra, both on a broad window and near single levels, plus the complex shift and contour estimates. Additional dense-cell tests check coercivity, the axial variation identity (7H.7) and the divergence bound at large positive and negative contrasts. See [the output](../data/check_ac.txt). For the augmented magnetic pencil at $s=0.001$ in dimension two there is a negative sign in the broad-window test. This is why the proof uses (7H.3) on approximate kernels and separates the gradient projection even though its own spectrum is free.

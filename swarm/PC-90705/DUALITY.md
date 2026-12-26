**Summary — proved.** This supplement verifies directly the two current-algebra facts used in §§6–10 of [NOTES.md](NOTES.md), namely duality for complementary intervals and the comparison with a complex chiral fermion on finite test spaces. Together with Appendix B, it gives an alternative to the use of the operator-algebra and fermion theorems in [LX] and [BT]. These are checks of known facts for the precise normalization and localization used here.

# Currents and finite fermion probes

## O.1. The real spaces — proved

Use complex Hilbert spaces with inner product linear in the second argument. For one orientation take the one-particle Hilbert space $\ell^2(\mathbb N_{\ge1})$ and represent a smooth real circle test $f$ by
\[
              u(f)=(\sqrt n f_n)_{n\ge1},\qquad
              f_n=\int_0^1 e^{-2\pi i n x}f(x)\,dx .
\]
The other orientation uses the conjugate sequence. The Weyl operators on symmetric Fock space use the selfadjoint linear field with creation vector $u(f)$, i.e. creation plus its adjoint. Its group at parameter one takes the vacuum to
$e^{-\|u(f)\|^2/2}\operatorname{Exp}(i u(f))$ where
$\operatorname{Exp}(z)=\bigoplus_{n\ge0} z^{\otimes n}/\sqrt{n!}$.
The field variance is $\|u(f)\|^2$ and its commutator with the field of $g$ is $2i\Im\langle u(f),u(g)\rangle=i\int f'g/(2\pi)$, with the opposite sign for the conjugate sequence. These Weyl formulas follow in one complex mode by the oscillator calculation of §6.1, or by expanding the exponentials using the scalar commutator. For any finite list of vectors one only needs finitely many modes in a suitable orthonormal basis. Thus the two orientations together give exactly (33). The identification with the Fock model follows by matching the Gram matrices of vacuum Weyl words. They are total on the oscillator side since joint positions and momenta on finitely many coordinates act irreducibly, and on the Fock side by the exponential series and the density of the global tests.

For an open arc $I$ with nonempty open complement $I'$, let $M(I)$ be the closed **real** space of the indicated vectors of tests supported compactly inside $I$. We may use one orientation or take the direct sum of the two spaces. With $M^\sigma$ denoting the orthogonal complement for the form $\Im\langle\cdot,\cdot\rangle$, we have
\[
          M(I)^\sigma=M(I'),\qquad
                   \overline{M(I)+i M(I)}=\mathfrak h,             \tag{O1}
\]
where $\mathfrak h$ denotes the one-particle space. We prove the assertions for the first orientation.

Every one-particle vector corresponds to a real periodic $H^{1/2}$ function modulo constants, using negative Fourier coefficients conjugate to the positive ones. Orthogonality for the imaginary form against $I$ says that the distributional derivative of that function vanishes there. Subtract a constant to arrange vanishing almost everywhere in $I$. Such functions are limits in $H^{1/2}$ of smooth real tests supported compactly inside $I'$. To see this, first compress $\overline{I'}$ a small amount into $I'$ by a smooth increasing circle diffeomorphism close to identity, for instance the flow of a smooth vector field pointing inwards at the two endpoints. Transport the function by composition with the inverse. These compositions converge in $H^{1/2}$, by density of trigonometric polynomials and the uniform bound from
\[
 \int_0^1\!\int_0^1\frac{|f(x)-f(y)|^2}{4\sin^2(\pi(x-y))}\,dx\,dy
                  =\sum_{n\in\mathbb Z}|n||f_n|^2.
\]
This identity follows from Parseval on translates and integration of the squared modulus of a finite geometric sum. In applying it, chord distances before and after composition are uniformly comparable since the derivatives and inverse derivatives are bounded. Then smooth the compressed function by a compact mollifier of sufficiently small radius. This proves the first assertion, including the immediate converse by disjoint supports.

For the second assertion a vector orthogonal to these tests gives a distribution $T$ defined on smooth complex functions by $T(f)=\sum_{n\ge1}\overline{v_n}\sqrt n f_n$ that vanishes on $I$. Thus $T$ is supported on the closed complementary arc. Pair it with $(1-ze^{2\pi i x})^{-1}$. The resulting function is analytic off the inverse of that closed arc in the complex plane. One may insert a smooth cutoff equal to one near the support when the denominator has other zeros on the circle. For $|z|>1$ it is zero by the series with negative frequencies. The domain is connected through the gap, hence the function is zero on $|z|<1$, giving $v_n=0$ for all $n$. This proves (O1). It also gives $M(I)\cap i M(I)=0$ by applying density to $I'$ and the first assertion.

## O.2. Duality in Fock space — proved

Here is the commutant argument for these real subspaces. Write $M=M(I)$, and let $\mathcal R(M)$ be the algebra generated in the von Neumann sense by the Weyl operators with vectors in $M$. By strong continuity it suffices to use the original smooth tests. The vacuum is cyclic by (O1) and the exponential series. More explicitly, derivatives at zero of the exponential vectors for $i t h$, $h\in M$, span the pure symmetric tensors of $h$ up to constants. Real polarization and complex linear combinations give all symmetric products from $M+iM$, which are total. The same holds for $M^\sigma$. The two algebras commute by the Weyl rule. We prove
\[
                  \mathcal R(M)'=\mathcal R(M^\sigma).            \tag{O2}
\]

On $M+iM$ let $s(x+i y)=x-i y$ for $x,y\in M$. This is a closed densely defined antilinear involution by (O1) and closedness of $M$. Its adjoint, defined by $\langle s u,v\rangle=\langle s^*v,u\rangle$, has fixed real space $M^\sigma$ by testing on $x+i y$. Write its polar decomposition $s=j d^{1/2}$ with $d=s^*s$ positive injective and $j$ antiunitary. For clarity, the antilinear polar decomposition follows by composing with any conjugation and using the ordinary polar decomposition. The ranges are dense since $s$ is an involution on a dense domain. Comparing with the decomposition of $s^{-1}$ gives $j^2=1$ and $j d j=d^{-1}$. In particular $s^*=j d^{-1/2}=j s j$, so $jM=M^\sigma$, and $d^{it}$ preserves $M$ since it commutes with $s$ (antilinearity conjugates the exponent).

On the Fock space let $J$ be the direct sum of the symmetric tensor powers of $j$, acting by conjugation on degree zero. Let $\Delta$ use the powers of $d$, with the natural positive selfadjoint spectral definition. Put $S=J\Delta^{1/2}$. Then $J\mathcal R(M)J=\mathcal R(M^\sigma)$, since conjugation transforms Weyl parameters by $-j$, and $\Delta^{it}$ normalizes $\mathcal R(M)$. Both fix the vacuum $\Omega$. On vacuum Weyl vectors we have
\[
                 S W(h)\Omega=W(h)^*\Omega\qquad (h\in M)
\]
by the exponential series. These vectors span a core for $S$. Indeed one may differentiate the series from the cyclicity argument also after applying $S$, since the images are again exponential vectors with the opposite sign. The resulting symmetric tensors from $\operatorname{Dom}s=M+iM$ form a core. To verify the latter assertion, truncate in particle number, then in each coordinate to $d$ in $[1/l,l]$. These commuting truncations tend to the identity in the graph norm by spectral calculus. On each truncated tensor space the graph norm is equivalent to the ordinary norm and simple tensors, symmetrized, suffice.

Write $\mathcal R=\mathcal R(M)$. For every $Y\in\mathcal R'$ this core proves
\[
                      S^*Y\Omega=Y^*\Omega .
\]
Indeed $\langle W(h)^*\Omega,Y\Omega\rangle=\langle Y^*\Omega,W(h)\Omega\rangle$ for all $h\in M$. Now $\sigma_t(Y)=\Delta^{it}Y\Delta^{-it}$ acts on $\mathcal R'$. There is a strongly dense subalgebra of elements for which this orbit extends to an entire operator-valued function, in norm. For example convolve the orbit with normalized Gaussians of widths tending to zero. The complex translates of the Gaussian are entire as $L^1$ functions, giving the extensions by bounded weak integration. These elements approximate with uniformly bounded norms and with adjoints. Entire elements are closed under products and adjoints and under the complex shifts by the identity theorem, with $\sigma_z(Y)^*=\sigma_{\bar z}(Y^*)$.

For such a $Y$, since $S^*=J\Delta^{-1/2}$, we have
\[
                  JY\Omega=\Delta^{-1/2}Y^*\Omega
                              =\sigma_{i/2}(Y^*)\Omega .
\]
The last equality follows first by spectral projection of $\log\Delta$ to bounded intervals and entire continuation, then removal of the projections. For entire $X,Y\in\mathcal R'$ this gives
\[
 JXJ\,Y\Omega
   =J\big(X\sigma_{i/2}(Y^*)\big)\Omega
   =Y\sigma_{i/2}(X^*)\Omega
   =Y JXJ\Omega.
\]
Replace $Y$ by $YZ$ for another entire element and use the same equation for $Z$. This proves commutation of $JXJ$ with $Y$ on the dense span of $Z\Omega$, since $\mathcal R'$ contains the cyclic algebra $\mathcal R(M^\sigma)$. Bounded strong approximations now give $J\mathcal R'J\subset\mathcal R$. Together with $J\mathcal R J=\mathcal R(M^\sigma)\subset\mathcal R'$ this proves (O2). Thus both the cyclicity and the duality used in §§6.2 and 10.3 hold for the precise oscillator realization there.


## O.3. The chiral sea and its oscillators — proved

For the first orientation take one-particle functions on $\mathbb R/\mathbb Z$ with Fourier modes $e_r(x)=e^{2\pi i r x}$ for $r\in\mathbb Z$. Write $P_-$ for projection onto $r<0$, $P_+=1-P_-$. Use the filled sea with $r<0$ occupied. Concretely take fermionic Fock space over the direct sum of $P_+ L^2$ and the conjugate of $P_- L^2$. The physical creator $c^*(u)$ is exterior creation with $P_+u$ plus annihilation with $\overline{P_-u}$ in the second summand, and $c(u)$ is its adjoint. This gives
\[
   \{c(u),c^*(v)\}=\langle u,v\rangle,\qquad
   \{c^*(u),c^*(v)\}=0,\qquad \|c^*(u)\|\le\|u\| .
\]
Here braces are anticommutators. The reference Fock vacuum has precisely the covariance $P_-$ for occupations. Put $c_r=c(e_r)$. Use first the core of finite linear combinations of occupation vectors differing from the sea in finitely many modes. Charge counts added particles minus holes. Use the energy given by the sum of $r+1/2$ for added particles and $-(r+1/2)$ for holes. Each bounded energy space is finite dimensional. We need this energy only for the algebraic identification.

Define on the core
\[
 J_n=\sum_{r\in\mathbb Z}\big(c^*_{r+n}c_r-
                    \delta_{n0}1_{\{r<0\}}\big).
\]
This is a finite sum on each vector. It preserves charge, changes energy by $n$, has adjoint pairing $J_{-n}$, and $J_0$ is the charge. By the anticommutation relations $[J_n,c_r^*]=c^*_{r+n}$, $[J_n,c_r]=-c_{r-n}$. Thus the commutator of two $J$'s commutes with all creators and annihilators. It is a scalar on the core since the simultaneous particle and hole annihilation kernel is the vacuum line and the corresponding creators generate the core. Evaluating on the vacuum gives
\[
                         [J_n,J_m]=-n\delta_{n,-m}.
\]
In fact for $n>0$ the energy-lowering $J_{-n}$ kills the vacuum, while $J_n$ produces $n$ orthogonal unit particle-hole excitations.

In charge $l$ the vector with $r<l$ occupied has energy $l^2/2$ and is killed by every $J_{-n}$ for $n>0$. The products of $J_n/\sqrt n$, $n>0$, on this vector give the ordinary Fock basis after division by square roots of the factorials of repetitions, by the commutator. They are complete. Indeed the occupied integers, listed in decreasing order, are uniquely $l-i+\lambda_i$, $i\ge1$, with $\lambda_i$ nonincreasing, nonnegative integers eventually zero. The tail formula follows by counting particles and holes, then strict decrease gives the monotonicity and nonnegativity. Conversely every such partition gives an occupation vector in charge $l$, and the excess energy is $\sum_i\lambda_i$. Thus in each energy space the number of basis vectors agrees with the number of products indexed by partitions, as asserted.

For smooth real $f$, use the field
\[
                      J(f)=\sum_n f_n J_n.
\]
On each charge summand it is exactly the Fock field of O.1 plus $l f_0$. In particular its selfadjoint operator has the occupation core as a core. To check this last assertion decompose the one-particle current space into the line of $u(f)$, if nonzero, and its orthogonal complement. The field on that line is a multiple of the usual oscillator coordinate. Finite Hermite vectors are a core for it, since polynomials are dense for a real Gaussian weighted by $1+x^2$. For example orthogonality to all polynomials there gives an entire Fourier transform vanishing with all derivatives at zero, hence the zero measure. The other factor is unrestricted. Finite-particle vectors are consequently a core, and approximating these in finite Fourier modes works also in graph norm. On states with at most $p$ oscillator particles, creation plus annihilation with vector $u$ has norm at most $2\sqrt{p+1}\|u\|$ by symmetrization. Truncate the charge sum as well. This proves the core claim, and also verifies the convergence of the displayed series there.

The Weyl group acts by
\[
            e^{iJ(f)} c^*(v)e^{-iJ(f)}=c^*(e^{if} v).              \tag{O3}
\]
For trigonometric polynomials $f,v$ the commutator above gives $[J(f),c^*(v)]=c^*(fv)$ on the core. Iteration gives the binomial rule for commuting $J(f)^m$ through $c^*(v)$. The exponential series on any core vector converges absolutely at every parameter. This follows from the stated square-root bound as the oscillator particle number increases by at most one per step and the charge stays fixed. The rearranged series converges absolutely too by $\|f^a v\|\le\|f\|_\infty^a\|v\|$. The series gives the exponential by the scalar Taylor remainder for real spectral values. This proves (O3) there. Extend to general $v$ by the norm bound and to smooth $f$ by Fourier approximation and strong continuity of the Weyl representation on every charge summand.

## O.4. The local comparison — proved

For the lower bound of (43), gauge-invariant operators of any finite fermion test space in $I$ preserve the charge-zero subspace and commute with the current group of $I'$ by (O3). By (O2) they therefore restrict into the current algebra of $I$. Their expectations, including products with corresponding operators on the other interval, are exactly those in the filled sea. The phase averaging of §7.2 is implemented by (O3), using the field variance of O.1. This gives all the inclusions and the phase action needed for that lower bound.

For the upper bound we show directly that every current group of $I$ on the charge-zero space has bounded strong approximants with adjoints from finite gauge-invariant fermion algebras of $I$. For $f$ smooth real compactly supported there choose $\chi$ smooth real supported there and one near $\operatorname{supp} f$. Let $M_g$ be multiplication by $g$, $P_r$ the projection to modes $|n|\le r$, and take
\[
                  B_r=(M_\chi P_r M_f+M_f P_r M_\chi)/2.
\]
These are selfadjoint finite-rank operators built from tests in $I$. They converge strongly with uniformly bounded norm to $M_f$. Furthermore
\[
          [P_-,B_r]\ \longrightarrow\ [P_-,M_f]
                      \quad\text{in Hilbert--Schmidt norm}.        \tag{O4}
\]
For smooth $g$ the squared norm of $[P_-,M_g]$ in this class is $\sum_n |n| |g_n|^2$ by counting pairs crossing zero. Expand the commutators of the products above using $[P_-,P_r]=0$ and use strong convergence of $P_r$ on either side of a fixed Hilbert--Schmidt factor, which gives norm convergence there by finite-rank approximation. This proves (O4).

For finite rank $B=\sum_a |v_a\rangle\langle w_a|$ use
\[
             D(B)=\sum_a c^*(v_a)c(w_a)-\operatorname{Tr}(P_- B).
\]
This is independent of the decomposition by finite-dimensional expansion in the span of the vectors. For selfadjoint $B_r$ its exponential $e^{iD(B_r)}$ is a gauge-invariant unitary in a finite fermion algebra of $I$. We have $D(B_r)\to J(f)$ on the occupation core. On the sea the subtracted expression is a single particle-hole vector, identified isometrically with $P_+ B_r P_-$ by the orthonormal particle-hole basis. By (O4) it tends there to $P_+ M_f P_-$, precisely $J(f)$ applied to the sea. On other core vectors commute through a finite product of creators and annihilators. The commutator with $c^*(v)$ is $c^*(B_r v)$ and that with $c(v)$ is $-c(B_r v)$. Their limits for finite Fourier vectors are the commutators of $J(f)$ by the mode formulas and norm convergence on the core. This proves the assertion.

Consequently the exponentials converge strongly with adjoints. In detail, convergence on the selfadjoint operator's core gives convergence of resolvents at $\pm i$ by testing on the dense ranges of $J(f)\pm i$ on that core. Uniform approximation gives convergence for continuous functions vanishing at infinity. To handle the exponentials, on each vector first insert a compact continuous spectral cutoff equal to one in a large interval. Its error on the vector can be made small for the limiting operator and hence also for all sufficiently large approximants. This proves the required bounded strong convergence. Restriction to charge zero preserves it. Thus (38) permits exactly the finite gauge-invariant approximations used in the upper bound in §7.2. For the other orientation reflect the coordinate, and take the tensor product for (33).

Finally the link to Appendix B needs only a one-particle change of variables. After a choice of pole in a gap take $z=e^{2\pi i x}=(y-i)/(y+i)$ on the line. The map taking a circle function $v$ to $v(z)/(\sqrt\pi(y+i))$ is unitary by the Jacobian and preserves support under that coordinate change. The nonnegative modes go to positive-frequency functions since the images are linear combinations of $(y+i)^{-a}$, $a\ge1$. Similarly negative modes give powers of $(y-i)^{-1}$ with negative frequencies. This follows by the elementary Laplace integral for $(1\mp i y)^{-a}$. Completeness on the circle therefore gives the two complementary frequency projections on the line. Either occupation convention gives the same finite entropy. Appendix B now proves the finite-space exhaustion value (42) and monotonicity needed for the upper estimate. This finishes the independent verification of (43).

**Numerical.** The script `tests/duality.py` tests the polar relations for a real subspace, the right multiplication identity in O.2, the difference norm under change of variable, particle-hole current commutators on low levels, occupation multiplicities, and the approximation (O4). The output is `output/duality.txt`. See also `tests/current.py` and `tests/cauchy.py` for the information calculation.


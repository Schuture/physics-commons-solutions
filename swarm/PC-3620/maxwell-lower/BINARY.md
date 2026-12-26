# Two dielectric values suffice

**Proved by hand.** For Maxwell the supremum of relative gap widths is unchanged by requiring a binary medium on a finite regular subdivision of the period cell. More precisely, any particular gap can be approximated in both endpoints and with the same band count, keeping the chosen lattice and making it the full period group. A cubic inclusion in a unit cube provides a continuous family of scalar effective permittivities between the two pure phases. The argument uses the compactness and curl calculation in §9 of [NOTES.md](NOTES.md) and is independent of the construction in its §§2–8. It gives binary versions of the main lower bounds with their stated constants.

## 1. Approximation statement [proved]

Fix a basis of a full-rank period lattice, and a real measurable periodic \(1\le a\le 1+\delta\), with \(0<\delta\le1/2\). Suppose the magnetic Maxwell operator has a gap \((l,u)\) in the sense of the question. For every \(\eta>0\), on **every sufficiently fine** subdivision of the basis cell into \(D^3\) congruent parallelepipeds by dividing each edge into \(D\) equal parts, one can assign to each part one value in \(\{1,1+\delta\}\) such that

* the full period group is precisely the chosen lattice,
* a gap \((l_D,u_D)\) of this new medium contains \((l+u)/2\) and satisfies \(|l_D-l|+|u_D-u|<\eta\),
* the number of magnetic levels below the gap, with multiplicity at any nonzero reduced quasi-momentum, is unchanged.

The chosen original cell may be a supercell. Then the original count is the count in that supercell. All period claims at least hold up to null sets, and taking half-open parts and extending periodically makes the asserted lattice periods pointwise exact. No bound on \(D\) is given. The corresponding scalar statement holds for every \(d\), using \(D^d\) parts and the two densities \(1-\delta,1+\delta\), with the usual scalar fiber count.

All statements through §5 are **proved**. The background sources are exactly those given in §1 of the notes. In particular we include the limiting argument here. The argument on a nonorthogonal lattice uses ordinary physical vector components. In §9.1 of the notes use the translates of its reciprocal lattice, and the linear coordinates of a basis for Fourier series. The Euclidean frequencies still grow at least linearly with the index norm outside a fixed ball, so the Fourier tail and continuity arguments there apply.

## 2. A spectral approximation criterion [proved]

For positive coefficients uniformly between two fixed positive constants, it suffices to verify the following two properties along an approximating sequence \(a_j\) and all its subsequences, with limit operator for coefficient \(a\).

1. If \(z_j\to z>0\) are magnetic eigenvalues in fibers with quasi-momenta \(k_j\to k\), then \(z\) is an eigenvalue of the limiting fiber.
2. For each fixed nonzero quasi-momentum the ordered fiber eigenvalues converge for each fixed label.

In fact all nonzero-phase fiber levels belong to the full spectrum by §9.1 of the notes. Every positive level at zero phase is also in it. Approach zero along a fixed ray and at zero keep at the constant mode only the plane perpendicular to the ray. On this restricted space the ordered eigenvalues are continuous up to the endpoint by the same rotations and min–max. Removing one constant removes only a zero eigenvalue, so all positive levels occur as limits. The full positive spectrum is the closure in \((0,\infty)\) of the union over nonzero phases, since a positive point uniformly separated from these fibers is in the resolvent by the integrated inverse argument there, ignoring the zero phase of measure zero.

Thus property 1 and compactness of a closed reciprocal cell imply common exclusion of any compact subinterval of \((l,u)\) for all large \(j\). Otherwise take a convergent subsequence, including the phases. This reasoning applies to all subsequences. Property 2 gives fixed-fiber levels as close as desired to the two original endpoints, by first choosing nonzero phases and labels approximating them. These are full spectral points. Together with common exclusion, this proves existence and convergence of the actual gap around \((l+u)/2\) by taking its maximal open interval in the complement. Property 2 also gives the count at one nonzero phase by convergence of the two levels bracketing the middle of the gap (use just the first level for zero count). It is constant over nonzero phases, by continuity and connectedness of the punctured reciprocal torus.

Here is a useful way to check these properties. For magnetic eigenvectors at bounded positive squared frequencies use §9.2 of the notes in periodic gauge. Write \(C_k=(\nabla+\mathrm i k)\times\) and take \(H_j\) of norm one. Along a subsequence
\[
 H_j\to H\ \text{in }L^2,\qquad
 D_j=C_{k_j}H_j\rightharpoonup D=C_k H,\quad
 E_j=a_j^{-1}D_j\rightharpoonup E,\qquad C_{k_j}E_j=z_j H_j .
\]
Indeed the energy bound and solenoidality give a uniform \(H^1\) bound and hence compactness. The limit is solenoidal in the limit gauge. The ordinary divergences of \(D_j\) and curls of \(E_j\) are bounded in \(L^2\). It suffices to identify
\[
                                D=a E.                              \tag{B1}
\]
This proves property 1 by the limiting equations.

Use also, at fixed \(k\ne0\), the equation for the magnetic operator shifted by \(+1\), with solenoidal right sides \(f_j\) of norm at most 1 converging weakly to \(f\). We have the same boundedness by testing against \(H_j\), and the last equation is now \(C_k E_j=f_j-H_j\) by the weak equation for all tests, still sufficient for the curl bound. If (B1) holds here as well, each converging subsequence has the unique limit given by the shifted inverse for \(a\) acting on \(f\). This gives **operator norm** convergence of shifted inverses. Otherwise choose unit right sides witnessing failure, extract a weakly convergent subsequence and use compactness also of the limiting inverse. The two outputs converge to the same limit, a contradiction. The min–max formula for compact positive inverses, equivalently comparison of their Rayleigh quotients by the operator norm difference, gives property 2 by taking reciprocals and subtracting one.

In particular the approximation holds when \(a_j\to a\) in \(L^1\). Indeed multiplication by \(a_j\) then converges strongly on \(L^2\), first on bounded functions by the uniform upper bound, then on all functions by density. Testing \(D_j=a_j E_j\) gives (B1).

## 3. Binary unit cells [proved]

Use \(Y=[-1/2,1/2)^3\) with periodic boundary conditions and let
\[
 b_t(y)=1+\delta\,{\bf1}_{[-t/2,t/2)^3}(y),\qquad 0\le t\le1 .
\]
For each real vector \(e\), let \(U_t(e)=e+\nabla\phi\) minimize
\(\int_Y b_t |e+\nabla\phi|^2\)
over periodic \(H^1\) functions. The space of gradients is closed in \(L^2\), since it consists of the mean-zero fields with Fourier coefficients parallel to the frequency at every nonzero index. Orthogonal projection for the equivalent norm with weight \(b_t\) proves existence, uniqueness of the field, linearity in \(e\), and
\[
  \operatorname{curl}U_t(e)=0,\qquad
  \operatorname{div}(b_t U_t(e))=0,\qquad
  \|U_t(e)\|_{L^2(Y)}\le\sqrt{1+\delta}\,|e| .                        \tag{B2}
\]
The last estimate uses the constant trial vector.

Let \(A_t e=\int_Y b_t U_t(e)\). The coefficient is invariant a.e. under signed permutations, and transforming the minimizing problem by each such orthogonal matrix shows that \(A_t\) commutes with all of them. Sign flips force off-diagonal entries to vanish and permutations make the diagonal constant. Thus \(A_t=c(t)I\).

Subtracting the two orthogonality relations against the gradient \(U_t(e)-U_s(e)\) yields
\[
      \|U_t(e)-U_s(e)\|_2\le\|(b_t-b_s)U_s(e)\|_2 .
\]
For fixed \(s\) the right side tends to zero by dominated convergence, as the cube boundaries have measure zero. This also gives continuity of the mean flux. Since \(c(0)=1,\ c(1)=1+\delta\), each scalar in the required interval occurs. This step uses no monotonicity assertion.

## 4. Local replacement and the full period group [proved]

First approximate \(a\) by a piecewise constant coefficient on a finite partition by parallelepipeds in the given cell, using the averages on fine uniform subdivisions. These converge in \(L^1\) by uniform approximation of continuous functions by their averages and density, since averaging is a contraction in \(L^1\). By §2 it suffices to handle such a fixed piecewise constant coefficient to any desired endpoint accuracy with the same count.

In each open part, choose \(t\) with \(c(t)\) equal to that constant. Define \(a_j(x)=b_t(jx)\) in physical coordinates inside the part on the chosen cell, assigning either endpoint value on boundaries, then extend by the original lattice. This leaves a finite polyhedral binary pattern at each fixed integer \(j\). For each basis vector \(e\) in physical space, in this open part the fields
\[
             U_t(e)(jx),\qquad (b_t U_t(e))(jx)
\]
are curl-free and divergence-free respectively by (B2), and converge weakly locally in \(L^2\) to \(e\) and \(c(t)e\). For the averaging, the \(L^2\) bounds follow by covering a bounded region by cubes of side \(1/j\). The weak convergence follows by integrating against continuous compactly supported tests, replacing each test by its value at one point of each cube and using uniform continuity, then by density.

Apply the product convergence calculation in §9.2 of the notes to
\[
        D_j\cdot U_t(e)(jx)=E_j\cdot(b_t U_t(e))(jx).
\]
Smooth cutoffs equal to one on the support of the test and supported inside the part give uniformly bounded needed divergences or curls by (B2) and the local \(L^2\) bounds. The left side converges distributionally to \(D\cdot e\), the right to \(E\cdot c(t)e\). This works both for the eigenvectors and for the shifted inverses in §2. Thus (B1) follows on every part, hence a.e. Interfaces require no transmission assumption in the argument since the limiting weak curl equations already hold globally. We now have binary approximation of the endpoints and count.

To ensure the **full** period group, take one such binary pattern and flip the value in a sufficiently small open box whose closure lies in a region where the pattern is constant. For the three dual basis frequencies, the perturbation of each Fourier coefficient is nonzero for all sufficiently small boxes about a fixed interior point. Dividing its integral by box volume gives a nonzero limit by continuity of the exponential. Previously nonzero coefficients remain nonzero for small enough boxes. The spectral change can be made arbitrarily small in the sense of §2 by \(L^1\) convergence. Finally approximate this fixed modified pattern by sampling it on each of the \(D^3\) congruent parts of §1, for instance at the centers. Only parts meeting a finite union of faces can give errors on sets of positive measure. Their total volume tends to zero by the vanishing diameter, so these approximations converge in \(L^1\). Thus all three coefficients remain nonzero. Translation of Fourier coefficients shows that any period pairs to a multiple of \(2\pi\) with each dual basis frequency, giving exactly the required lattice.

At these four successive steps choose the sum of the two endpoint errors at each step below \(\min(\eta,u-l)/10\), with the same count. The total error keeps the original midpoint inside the successive gaps. At the last step the conclusion holds for **all** sufficiently large \(D\). This proves §1 for Maxwell.

## 5. Scalar case and consequences [proved]

For the scalar problem use periodic gauge as before with gradient \(\nabla+\mathrm i k\). In the spectral criterion of §2 even weak convergence of the densities against every \(L^1\) test suffices under the uniform positive lower and upper bounds. For property 1 take unweighted unit eigenfunctions. Bounded energies give bounded \(H^1\) norm, hence strong \(L^2\) limits on subsequences. The density term in the weak equation passes to the limit by first replacing the eigenfunction by its strong limit, then testing the density with the product of that limit and the test function. For property 2 minimize the gradient form relative to the density norm. On any fixed finite trial subspace the density forms converge uniformly on the unit sphere by convergence of every matrix entry. This gives the upper bound for each label. For the lower bound take the first finitely many eigenfunctions normalized and orthogonal in the density form, along a subsequence realizing the lower limit for the last label. They are bounded in \(H^1\) and have simultaneous strong \(L^2\) limits orthonormal in the limiting density form. On every fixed linear combination use weak lower semicontinuity of the gradient norm and min–max on the limit span. This proves the lower bound. In the scalar case all phases, including zero, use the same form domain.

Now on each part of the piecewise constant approximation repeat a binary pattern with the desired **arithmetic mean**, for example a slab occupying fraction \((a-1+\delta)/(2\delta)\) of each unit cube in the high phase for target density \(a\). Averaging gives precisely the convergence against \(L^1\) tests by uniform boundedness and density of continuous tests. The remaining steps of §4 apply in dimension \(d\) with the \(d\) dual basis frequencies. Uniformly bounded densities converging in \(L^1\) also converge against \(L^1\) tests, by truncating the test.

Consequently both suprema in the question, also restricted to a chosen lattice, are unchanged by the binary grid restriction, by continuity of relative width at the positive gap endpoints. The same argument applies with a prescribed band count whenever there is a gap at that count. For the actual examples (1) and (F26) there is strict slack. The interval (51) already gives relative width \(q/1000\), at least **five times** the stated lower bound in each case by the rounding of \(M\). Its midpoint lies in the actual gap, with the actual gap midpoint below 3. The resulting side in midpoint wavelengths is strictly less than the physical side \(L\), which in both constructions is at most the stated upper bound. Thus approximation proves the same two explicit estimates by two endpoint dielectric values on a finite grid, even with a primitive cubic cell. The strict inequalities on width and side in (I1) in [INDEX.md](INDEX.md) likewise give a binary version of that result, carrying over the exact count. This argument gives no simultaneous Fourier cutoff.

## 6. Checks and limits

**Numerical.** `scripts/test_binary.py` tests the periodic projection equations by Fourier collocation on \(5^3\) and \(7^3\) point grids. It checks the effective matrix, the flux and energy identities, the continuity inequality and both low transverse eigenvalues for a rescaled periodic coefficient. In the two small matrices at scale multiplier 63, the largest absolute error from the predicted level in squared-frequency units was below \(9\cdot10^{-7}\). It also checks the change to the first harmonics from one flipped grid cell. The scalar averaging test uses finite Fourier projections in dimensions two and three and exact cell Fourier integrals of the binary pattern. At the finest mesh the errors in the first ten projected eigenvalues were below .0015. Output is in `output/test_binary.txt`.

**Limitation.** The weak convergence required on the electric fields in general does not imply ordinary averaging of the permittivity in Maxwell's equations. We use the corrected flux in (B2). No quantitative rate of convergence in the subdivision size is asserted.


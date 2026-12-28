# A uniform inverse bound for the linearized field

**Proved analytically, using strong convergence of independent GOE matrices.** This is the random matrix input to [field.md](field.md). We first state it for deterministic multipliers and a fresh Haar isometry. The statement for the data-dependent field needs a separate volume argument. All dimensions below are complex unless explicitly called real.

## 1. Result

A paired diagonal multiplier acts separately by two real scalars on the real and imaginary components in each complex coordinate, in some complex orthonormal basis. It is a real symmetric matrix. We allow a perturbation of rank $o(m)$ in real dimension, still real symmetric with bounded operator norm. Let $L,D$ be two such multipliers in dimension $m$, including possible perturbations. Denote real trace divided by $2m$ by brackets. Suppose the norms are bounded by $K$, the traces tend to zero, and
\[
               \langle L^2\rangle\langle D^2\rangle\le\chi<1 .
\]
Put $H=V L V^\dagger$ for a complex Haar isometry from the first basis to the second. Products and adjoints involving the multipliers are real-linear.

* For some fixed $b>1$, $C<\infty$, except with probability $e^{-\Omega(m)}$,
\[
           \sup_{|v|\le b}\|(I-v HD)^{-1}\|\le C.                 \tag{1}
\]
Complex parameters here act in the complexification of the real vector space.
* For any deterministic subspace $E$ in output coordinates of real dimension $o(m)$, and any fixed $\epsilon>0$, except with probability $e^{-\Omega_\epsilon(m)}$,
\[
      \sup_{|v|\le b}\|P_E (I-v HD)^{-1} H P_E\|\le\epsilon .    \tag{2}
\]
The corresponding input-side bound holds with $L$ and $D$ interchanged and $V^\dagger$ in place of $V$. One may impose (2) simultaneously on all coordinate subspaces of sufficiently small fixed fractional dimension depending on $\epsilon$, augmented by a common fixed subspace of dimension $o(m)$.
* The normalized real traces of fixed words have the limits for two freely independent variables with the limiting separate traces, passing to subsequences for the latter. In particular for fixed $j\ge1$,
\[
        \langle(HD)^j\rangle=o_P(1),\qquad
        \langle[(HD)^j]^*(HD)^j\rangle
                     =(\langle L^2\rangle\langle D^2\rangle)^j+o_P(1).
                                                                    \tag{3}
\]
For each fixed error the normalized traces concentrate about their means with exceptional probability $e^{-\Omega(m^2)}$. In particular the two assertions of (3) continue to hold if the paired diagonal blocks of $D$ in a fixed basis are chosen after seeing $V$, including coordinatewise changes of phase, with bounded norms and trace tending to zero. Only the trace claims here have this uniformity.

Constants in (1)–(2) and the exponential bounds can be taken uniform for the norm and strict gap bounds, once the trace errors and relative perturbation ranks are small enough. The norm bound on the unperturbed diagonals can be imposed too, by clipping at the norm bound, since only $o(m)$ eigenvalues could lie beyond it by rank comparison.

## 2. Fixed words

For deterministic real symmetric $L,D$ of bounded norm and vanishing trace averages, a fixed alternating word beginning and ending with $H$ has real bilinear tests against deterministic unit vectors tending to zero in mean, uniformly over those vectors. Here each factor on its side can also be a different centered real symmetric multiplier. To see this follow a deterministic vector through the word starting with $V^\dagger$. At each new Haar query a fresh unit direction in the orthogonal complement goes to a uniform unit vector there. For such a uniform vector $u$ and the next deterministic centered factor $T$, the complex overlap $u^\dagger T u$ tends to zero. Its real expectation is the normalized real trace up to $O(1/m)$ from the bounded number of excluded directions, and the imaginary part has zero limiting expectation since the real trace of the product of a symmetric and skew matrix vanishes. Its variance is $O(1/m)$ by sphere concentration. Overlaps of $Tu$ with all earlier directions on that side also vanish by the same sphere estimate. Consequently the application of $T$ produces a new direction off the revealed span up to $o_P(1)$ in norm. One can keep the unnormalized length multiplying the fresh uniform direction, so a length tending to zero causes no division loss. Iterating this finite construction gives vanishing final overlap with any fixed test vector. All lengths are bounded. This proves the claimed uniform mean, also along arbitrary deterministic sequences of test vectors. The argument works with $D$ first and last in input coordinates as well.

Taking basis tests and inserting arbitrary fixed deterministic bounded end factors shows the normalized trace of any centered alternating word tends to zero in mean, including even lengths by peeling off one deterministic factor. This proves first-order freeness in the sense needed here. Formula (3) follows by successively splitting the adjacent factors in the middle of the square into their second moment and a centered term. The normalized traces are $O(m^{-1/2})$-Lipschitz for Frobenius distance by telescoping. The exponential assertion follows from the Haar concentration inequality in [separation.md](separation.md). A fixed sufficiently fine net in the bounded real $2$ by $2$ blocks, of size $e^{O(m)}$, proves the last uniformity assertion in Section 1. Center using the actual normalized trace before taking this net, then add back a vanishing scalar. Rank $o(m)$ changes in bounded factors do not affect the normalized traces.

Fixed bilinear word tests have Lipschitz bound $O(1)$. Hence for every fixed number of these odd alternating words one has the estimate of (2), with the word replacing the inverse times $H$, by Haar concentration and constant-mesh nets of both spheres in $E$. Indeed at real dimension $\delta m$ the log net size is $O(\delta m)$ at mesh $1/4$, and the union over coordinate sets of size $\delta m$ costs $O(\delta\log(1/\delta)m)$. The real and imaginary parts of tests in the complexification can be treated separately. We use these observations also for small fixed fractions depending on the desired precision. All the estimates on means here are uniform once traces are sufficiently small, by the same argument or a subsequence contradiction.

## 3. Continuous diagonal profiles

First suppose each of the two diagonal pairs has entries given by bounded continuous real functions of $i/m$, $1\le i\le m$, after rearrangement. Take three independent GOE matrices $X,Y,Z$ in dimension $m$ with the usual semicircle scaling. We use the theorem of Schultz on independent GOE matrices, stated after [Collins and Male, Theorem 1.2](https://arxiv.org/pdf/1105.4345). Their normalized traces and norms for all fixed polynomials converge almost surely to those for a free semicircular triple in a faithful tracial algebra. This applies to continuous functions of individual matrices by polynomial approximation on a common compact interval. It applies to fixed matrix coefficients too. For example, embed polynomials in the quotient of bounded sequences of matrices by sequences with norm tending to zero. The norm conclusion gives an isometric star homomorphism from the limiting generated algebra, hence an injective homomorphism also on fixed-size matrices, which preserves the norm by the $C^*$ identity and spectral calculus. This proves the upper bound via the quotient, and likewise convergence by subsequences or the faithful trace.

Write $F$ for the semicircle cdf. In a common basis let $D$ use the two profile functions on $F(X)$ in the real and imaginary components, and $L$ likewise on $F(Y)$. Insert the complex unitary $\exp(i\pi F(Z))$ between them. In the eigenbases of $X,Y$ the paired entries differ by $o(1)$ in norm from their prescribed diagonals. This follows from the semicircle law with continuous cdf, ordering all eigenvalues increasingly. The connecting unitary has form
\[
                     O_1\,\operatorname{diag}(e^{i\theta_j}) O_2
\]
with independent Haar orthogonals $O_1,O_2$ independent of the eigenvalues, by randomizing the signs of all eigenbases. The angles $\theta_j$ are uniformly within $o(1)$ of $\pi j/m$.

This model couples to a complex Haar isometry with $o_P(1)$ operator norm error. Indeed a complex Haar $V$ admits this form by simultaneous real orthogonal diagonalization of the commuting real and imaginary symmetric parts of $V^t V$. Take the phases of the diagonal square roots in $[0,\pi)$ in increasing order. After removing this diagonal and the right orthogonal the remaining matrix is both complex orthogonal and unitary, hence real. Independent Haar left and right real rotations preserve $V$ in law, so conditional on these angles we may take both orthogonals independent Haar. The empirical law of $V^tV$ tends to uniform circle measure. Each fixed nonzero normalized trace power has zero mean by global phase and vanishing variance by Haar concentration as in Section 2. Thus the ordered half-angles approach the same equally spaced values uniformly in probability, by continuity of the uniform cdf. Couple using the same $O_1,O_2$. This proves the claimed approximation. The real representation of the inserted exponential uses the cosine and sine blocks, so the whole GOE model uses only continuous functions with $2$ by $2$ matrix coefficients.

Consequently norms of fixed polynomials of $H,D$ converge in probability to those in a faithful tracial model. By Section 2 its two variables are free. The limiting norms can thus be bounded using the elementary reduced-word representation. For alternating centered factors $T_1,\ldots,T_l$ from two free algebras,
\[
   \|T_1\cdots T_l\|\le
     (l+1)\prod_i\|T_i\|_2+
                \sum_i\|T_i\|\prod_{j\ne i}\|T_j\|_2 ,           \tag{4}
\]
where $\|T\|_2^2$ is the trace of $T^*T$. Indeed the trace Hilbert space of the generated algebra is the vacuum plus the sum of tensor products of alternating centered spaces. The centered products have these inner products by freeness and recursive centering of the middle pair, and they span densely. Left multiplication by a centered factor on a different initial algebra or on the vacuum creates a tensor of norm $\|T\|_2$. On the same initial algebra it either contracts off that slot with norm at most $\|T\|_2$, or multiplies and projects to the centered space with norm at most $\|T\|$. In a product, starting at the right, there are some contractions, at most one centered multiplication, and then creations. The triangle inequality gives (4). The representation has the original algebra norm by faithfulness.

Choose $b>1$ with $b^2\chi<1$, allowing small fixed slack in the variance and norm bounds. For centered continuous profiles (4) bounds $\|(vHD)^j\|$ in the limit by a constant times $(1+j)b^j\chi^{(j-1)/2}$ on $|v|\le b$, increasing $\chi$ slightly if necessary to be positive. Thus for a **fixed** large $j$ this norm is below $1/4$ in the limit. The same bound with $1/2$ holds at finite size with probability $1-e^{-\Omega(m)}$, since the fixed power norm is bounded Lipschitz and concentrates about its mean. The reverse product has the same power norm by adjoints. Geometric summation proves (1), with constants depending only on the stated bounds. It also shows that the inverse times $H$ can be approximated in norm to any fixed precision by a fixed sum of odd alternating words on this event. Use Section 2 to obtain (2), including the version for small fractions.


## 4. Arbitrary profiles and small-rank changes

First pass to subsequences on which the two paired diagonal empirical distributions converge on the common compact square. For arbitrarily small fixed $\delta>0$ we may approximate each diagonal in operator norm to $O_K(\delta)$ after setting aside at most $O(\delta m)$ paired coordinates, by a centered continuous profile. To do this, quantize the limiting law by a finite partition of diameter at most $\delta$ with null boundaries. Use piecewise constant profiles of the appropriate proportions in some order, connecting the values continuously across intervals of total length below $\delta$. Subtract the common scalar real mean. The centering costs $O_K(\delta)$ by the original trace limit, and the variances have the same accuracy. The empirical proportions in the partition converge, proving the approximation by matching the entries. Rearrangements are allowed by Haar invariance. Thus we have a small norm change plus a small fractional rank change on each side.

For detail on uniformity, start with the fixed profiles of Section 3 and impose (1) in both coordinate systems. Keeping $b>1$ with slack, there is a fixed degree $j$ with
$\sup_{|v|\le b}\|(vHD)^j\|\le1/2$ outside exponentially small exceptions. First make the $O_K(\delta)$ changes in operator norm on both sides. With sufficiently small $\delta$ the power bound is still $3/4$. In (2) for the particular exceptional spaces of the rank changes we can take any sufficiently small fixed target error by making $\delta$ small and using the resolvent identity.

Now change $D$ by a bounded symmetric matrix $E_1$ supported on a deterministic small subspace $P$ (we use $P$ also for its projection). With $R=(I-v HD)^{-1}$ the new inverse exists with a bounded norm since on that subspace
\[
                       I_P-v P R H P E_1
\]
differs from the identity in norm by at most $1/2$, for the preceding sufficiently small error. Indeed solve for $P u$ first in $u=R f+v R H E_1 P u$. This yields a bound determined only by the previous constants. The same bound applies in input coordinates for the reversed product by taking adjoints and conjugating the scalar. By Cauchy's coefficient formula on $|v|=b$, the new powers have norms at most $C b^{-j'}$ for **all** $j'\ge0$. Thus on any slightly smaller disk still of radius greater than one we again have fixed-degree geometric approximations to any fixed precision.

We need the small compression in input coordinates after this change. Use Section 2 directly on the new deterministic matrices for the fixed words of this last approximation. The rates and number of terms are uniform in the profiles and small perturbations, and their normalized traces have vanishing first moments as multipliers if the new $D$ is the actual specified centered sequence. More generally a trace error $O_K(\delta)$ is absorbed in the fixed tolerance. The small subspace can therefore have dimension up to a sufficiently small fixed fraction chosen before constructing the profiles. The identical argument with sides exchanged now permits the rank change of $L$. Decrease $b$ once more by a fixed amount, keeping it above one, and use Section 2 and geometric approximation again for the final assertions (1)–(2). The ranks can include the original allowed $o(m)$ perturbations. All fixed tolerances in this construction can be chosen in the indicated order, since the inverse bounds after successful changes use only the bound $1/2$ and the preceding norm constants. The sufficiently small $\delta$ can be chosen last. Compact subsequences, or contradiction using a sequence of failures at trace errors and relative ranks tending to zero, give the uniform assertions of Section 1.

A useful case is a compression of a paired diagonal matrix to the complex orthogonal complement of a fixed number of given vectors. It has the required form. Take a unitary equal to identity off the span of the removed vectors and an equal number of coordinate vectors, sending the removed subspace to the latter coordinate subspace. This changes the matrix by bounded rank and leaves a paired diagonal plus that change on the retained coordinates.

## 5. Normalized log determinant and approximate volume

For later use write $T=HD$ and $J=I-T$ with real dimension $N=2m$. Suppose the full word trace conclusion preceding (3) holds up to $o(1)$ for each fixed order along the sequence, and the multiplier norms are bounded. Then
\[
               \limsup N^{-1}\log|\det J|\le0 .                  \tag{5}
\]
In fact the same upper bound holds on first taking $\limsup$ in size and then $\delta\downarrow0$ for $(2N)^{-1}\log\det(JJ^*+\delta^2 I)$. Here is a proof. The empirical singular value law of $J$ under the full deterministic Haar setup has the limit of $1-hd$ with free limiting variables $h,d$, by the trace result in Section 2. This conclusion uses all word traces, which hold also for data-dependent $D$ by the net proof. The free product has geometric inverse by (4) and the log singular integral is zero by the norm-convergent logarithm along $I-t hd$, $0\le t\le1$. To see it without functional calculus for nonnormal log, differentiate the trace of $\tfrac12\log[(I-t hd)^*(I-t hd)]$ along this path to obtain the real part of the trace of $-(I-t hd)^{-1}hd$, zero by freeness. The derivative identity follows by polynomial approximation of the logarithm and its derivative on the common positive spectral interval. This proves the regularized assertion given the full word traces.

For any $\epsilon>0$ there are bounded real maps $B$ with bounded inverse, bounds depending on $\epsilon$, such that for large size
\[
          N^{-1}\log|\det B|\ge-\epsilon,\qquad
                                \|JB\|\le1 .                     \tag{6}
\]
Take the regularized reciprocal singular values of $J$, replacing $s$ in its singular decomposition by $1/\max(s,\delta)$ and transposing the decomposition. The first bound follows by the regularized log estimate and the second holds directly. The same fixed $\delta$ works uniformly in limiting profiles under the bounds of Section 1 by the uniform free inverse bound from (4). This last statement, unlike (1), needs no control of exceptional singular values on the actual circuit.


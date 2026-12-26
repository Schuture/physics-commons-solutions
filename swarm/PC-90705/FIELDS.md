**Summary — proved.** This supplement proves estimates for every low-energy matrix element of the energy density $h$, the current $j$ and its flux $t$ of [STRESS.md](STRESS.md). In particular the cancellation between $t$ and $v^2 h$ found on two diagonal matrix elements in (H3) holds in operator norm on energy windows. The estimate at energy scale $1/l$ is $O(l^{-2}(\log l)^{-2})$. It uses the spectral, local-operator and reflection results in [NOTES.md](NOTES.md) and the energy estimates in [BETHE.md](BETHE.md). The arguments are separate from the proof of the leading entropy coefficient.

# Matrix elements of local densities

## I.1. Statement and transfer between scales — proved

For a local density $Y$ on the infinite lattice, use the same symbol on sufficiently large periodic rings and write
\[
 \bar Y=2^{-4}(1+\tau)^4Y ,
\]
where $\tau$ here means spatial translation by one site. The fixed averaging eliminates contributions from momentum near $\pi$. For spin scalars we may use either basis from §1, but when discussing rotations and momenta we use the physical ones, conjugating them too if using $G$. Define
\[
 X=t-t_\infty-v^2(h-e_\infty).
\]
For $N\ge l\ge2$, let $P^{(N)}(l)$ be the projection onto physical excitation energies at most $v/l$, including the vacuum. We claim
\[
 \begin{split}
  \|P^{(N)}(l)\bar Y P^{(N)}(l)\|&\le C l^{-2} b(l),\\
 (Y,b(l))&=(h-e_\infty,1),\quad(j,1),\quad (X,(\log(2+l))^{-2}).
 \end{split}                                                        \tag{I1}
\]
In (I1) the window for $l=N$ contains just the vacuum for large $N$, but the result includes, for example, $l=N/100$ and all $N$ much larger than $l$. The same bound without the logarithmic gain holds for $t-t_\infty$ by addition.

Here is the reflection argument used to turn a failure of this estimate into a nonzero field at a point. Write $P_{N,r}=1_{[0,r]}(K_N)$ with $K_N$ from §2.2. Fix $0<\eta<1$ and for a chosen $Y$ define
\[
 M_N=\sup_{r\ge1}N^2 r^{-2-\eta}\|P_{N,r}\bar Y P_{N,r}\| .
\]
All quantities are finite at fixed $N$. We have, for even $N\ge m$ and $m$ sufficiently large,
\[
 \|P^{(N)}(m)\bar Y P^{(N)}(m)\|\le C m^{-2}(M_m+e^{-c m^\nu}),          \tag{I2}
\]
for some $\nu>0$. In fact the left cutoff can be $C_0 v/m$ for any fixed $C_0$, changing the constants.

To prove this, (7) gives $D\le C/m$ on that window. Insert $U_N^{-m}$ there and apply the reflection in (18) with $s=m$, the cut placing the fixed support in the middle of a strip of width $m/2$. A signed selfadjoint insertion is allowed by taking even $p$-th powers before taking the norm limit. This gives for the square of the left side of (I2) the upper bound
\[
 C\|U_m^m \bar Y \widetilde{\bar Y} U_m^m\| .                          \tag{I3}
\]
The constant is uniform by (4) and the inverse bound. The reflected copy is at distance $\ge m/3$ and obeys the same definition of $M_m$ by the state-space symmetries. Indeed in the conjugated basis these are spatial reflection, bit flip and complex conjugation, preserving the energy projection.

We detail the bound for (I3). The part of either outer power on $D\ge d_0$ costs $O(e^{-d_0 m})$. For a sufficiently small fixed $d_0>0$, on $D<d_0$ the power is bounded spectrally by $e^{-cK_m+O(m e^{-c'm})}$. To see this use the two-point Schwarz lemma on a fixed compact corridor from $1/2$ towards $1/4$ to exclude zeros if $|r_m(1/2)|\ge e^{-d_0}$. Harnack bounds $g_m(1/4)\le C D$. Estimate (10) on a fixed disc with radius strictly between $1/4$ and $1/2$ gives $\partial_x g_m(0)\le C D+O(e^{-c'm})$. Use (2).

For individual eigenvectors $u,u'$ of energies $E,E'$ in units of $K_m$, apply (16) to the matrix element of the product in (I3), with both observables fixed and separated. Precisely, the two terms associated to an intermediate energy $e$ carry the common weight
$p(e-(E+E')/2)$. Indeed in the commutator calculation multiply by $e^{-it(E-E')/2}$ before taking the difference at $t,-t$. The locality error stays exponentially small. The terms with $e\le 2+2(E+E')$ together cost at most
\[
 C m^{-4}M_m^2(2+E+E')^{4+2\eta}
\]
by the compressed norms and boundedness of the multiplier. In each unit bin above that range the same estimate with $(2+e)^{4+2\eta}$ applies, multiplied by $C e^{-c e^{2/3}}$. This proves a polynomial bound of the displayed kind for the entire matrix element, plus exponentially small errors. Multiply by the two spectral weights and sum the absolute entries using (11), which makes the sum of any polynomial times $e^{-cE}$ uniformly finite. This proves (I2), including the asserted flexibility of the cutoff.

It suffices to prove $M_N\le C b(N)$. Indeed (I2) with even $m$ just below $l$ will then give (I1). Suppose this fails and take successively larger records of $M_N/b(N)$ tending to infinity. Ignore finitely many initial widths. For
\[
                          Y_N=\frac{N^2}{M_N}\bar Y
\]
some fixed bounded energy window then has nonvanishing norm along a subsequence. In fact in the supremum defining $M_N$ the fraction contributed by $r\to\infty$ tends to zero on these records. Use $m$ even comparable to $N/r$ from below in (I2). The relative bound is at most
$C r^{-\eta} b(m)/b(N)+C r^{-\eta}e^{-c m^\nu}/M_N$, tending to zero since $b(m)/b(N)\le C(1+\log r)^2$, and $e^{-c m^\nu}\le C b(m)$. For bounded $N/r$ the ordinary operator norm gives the assertion directly.

Pass to a further subsequence with the identifications (55)–(61) and with convergence of all matrix entries on finite limiting energy spaces, using boundedness there. This gives a nonzero Hermitian form $Y_*$ with
\[
 \|1_{\mathscr K\le r}Y_*1_{\mathscr K\le r}\|\le r^{2+\eta}
 \quad(r\ge1\text{ outside the spectrum}).                        \tag{I4}
\]
This is a bound on finite corners of a form. We will also use limits with normalizing denominator $1$ in cases where $M_N$ is already bounded. The bound in (I4) then has an additional fixed constant, and the form need not be nonzero.

## I.2. Localization, momentum and smooth vectors — proved

We specify some conventions needed for the use of (I4). Finite energy means support in a bounded spectral window. Smooth vectors belong to the domains of every power of $1+\mathscr K$, with the corresponding Hilbert norms as seminorms. By summing over unit energy bins, the polynomial bound on corners defines a continuous sesquilinear form on smooth vectors. For example one may bound each argument by its norm weighted by $(1+\mathscr K)^6$. The same statements hold uniformly for the lattice $Y_N$ with $K_N$. Thus matrix element convergence extends to varying vectors converging in these weighted norms, with the comparison always made first in fixed windows and then by uniform tail estimates.

If $A$ is a strong limit with adjoint of uniformly bounded operators supported in an arc away from point zero, then for a smooth compact time average
$A_w=\int w(t)e^{it\mathscr K} A e^{-it\mathscr K}\,dt$
with support in sufficiently short times,
\[
                  Y_* A_w=A_w Y_*                               \tag{I5}
\]
as forms. Indeed use the lattice time averages, (14) and that $\|Y_N\|$ grows only polynomially. The averaged actions on finite-energy vectors converge with all energy weights, since taking time derivatives under the integral and integrating by parts gives bounded iterated commutators with the generator. These averages and their adjoints preserve smooth vectors continuously. Use finite spectral truncations in both arguments. This proves (I5).

There are two useful extensions. First, for an arc whose closure misses zero, (I5) applies to time averages of *every* element of its limiting algebra, with shortness depending on the separation. This follows by bounded strong-star approximation as in §7.1 using a slightly larger arc, since the weighted convergence just used holds also for the time averages of a bounded strongly convergent family with strongly converging adjoints. Second, a form with (I5) vanishing on the vacuum, meaning that all pairings against $\Omega$ are zero, vanishes identically. The vectors $A_w\Omega$ span a dense set in the smooth-vector topology. Indeed smooth the dense set $A\Omega$ from §10.4 in any fixed arc away from zero. At fixed $w$, multiplication by $\widehat w(\pm\mathscr K)$ maps ordinary norm to every weighted norm. Then use an approximate identity in time. Moving $A_w$ through the form proves the assertion.

The limiting spatial translations by even site increments have the following description. Translation by a fraction $x$ of the circle shifts the test functions by $x$. On the $(k,j)$ oscillator vacuum the phase is $e^{2\pi i k j x}$. The single physical step, divided by its vacuum eigenvalue, tends to $(-1)^{k+j}$. To check the latter in the conjugated basis note that the plain shift fixes each positive $\Omega_{N,k}$ and the physical shift differs from it by $(-1)^{N/2-k}$. Shifting the height reference by one step changes the parity convention, giving $(-1)^d$ for a test of integral $2\pi d$. For an even number of steps there is no parity change. The slope $kx$ in (55) gives the claimed continuous phase. These calculations on $V(a)\Omega_{N,k}$ suffice by density, including moving tests. For the latter, one can bound the vacuum norm difference of multipliers for nearby equal-mass tests by applying the sector gap and double commutator of §5.2 to the primitive of the difference as in (26). The smooth norm of that primitive tends to zero, and its mean spin contribution is $O_k(1)$ times its uniform norm. Equivalently one may use the smooth-test version of the slice proof directly.

In particular the limiting momentum $P$ for right translations has the following joint spectrum with energy, in units of $2\pi$. We label the two oscillator families according to the sign of their momentum,
\[
 \frac{\mathscr K+P}{4\pi}=\frac{(k+j)^2}{4}+\sum_{p>0}p n_{p,+},\qquad
 \frac{\mathscr K-P}{4\pi}=\frac{(k-j)^2}{4}+\sum_{p>0}p n_{p,-}.     \tag{I6}
\]
These follow also by Fourier decomposition of the translated and time-evolved oscillators in §6. For each fixed spectral cluster the actual one-step eigenphases tend to the indicated signs with errors $O(1/N)$, since the momentum estimate in F.3 uses only (8) and its proof, and adjoint reflection of the row at $1/2$. In detail, $N$ times the change of argument of $r_N$ from 0 to $1/2$ is bounded by (9)–(10), the harmonic convergence and Cauchy–Riemann. The endpoint $r_N(1/2)$ is real and $r_N(0)$ is a one-step translation eigenvalue. Even shifts therefore have momenta in a fixed finite list on each bounded window. Strong convergence of translations identifies these momenta, with spectral projections converging there (integrate translations against the corresponding characters). The average $(1+\tau)^4/16$ suppresses entries across opposite signs by $O(N^{-4})$, so $Y_*$ preserves $(-1)^{k+j}$. All the forms commute with global spin rotations because this holds before taking limits.


## I.3. Spin-current modes — proved

We give the details of the current algebra used to analyze the forms. This does not assume a classification of conformal scaling fields on the lattice. On the limiting space use spin signs for the smeared fields, namely
\[
 J_\pm^z(f)=-\tfrac12\big(Q(f)\pm\Pi(f)/(2\pi)\big),\qquad
 Q(f)=k\int f-q_{\rm osc}(f'),\quad \Pi(1)=2\pi j .                \tag{I7}
\]
Here $q_{\rm osc}$ denotes the nonconstant periodic part, and $Q(f)$ uses the convention of §6 extended to all $k$. In particular $J_+^z(1)+J_-^z(1)=-k$ is the actual spin. Write $S^z(f)=J_+^z(f)+J_-^z(f)$. Its exponential with $i$ is the strong limit of $\exp(i\sum f(l/N) S_l^z)$ by (25)–(26) and (55), partitioning $f$ into arc tests to avoid a seam. For other spin axes define these operators by global rotation. Rotations fixing the $z$ axis commute with the fields in (I7), so this is well-defined. The exponentials of the currents for a real test are local on its supporting arc. Indeed they are products of the exponentials in (I7) at that test, which commute by $\int f'f=0$, and one uses §6.1 and (55). Their time evolutions are translations of the tests by $\pm t$ respectively, by (32)–(33) or direct oscillator evolution. Opposite chiralities commute, even for different axes. For tests on sufficiently short arcs evolve both for the same time until these arcs are disjoint, use locality, and undo the evolution. For a general test partition it into short ones, using the Weyl law on each fixed axis. This argument also occurs in F.9.

Write $J_{\pm,n}^a=J_\pm^a(e^{\pm2\pi i n x})$ by complex linear extension in the test. These operators take finite-energy vectors to finite-energy vectors, lowering the energy by $2\pi n$ and changing the momentum by $\mp2\pi n$. For the $z$ axis this follows from the oscillator formulas and (I6), and rotations commute with energy and momentum. We have $J_{\pm,n}^{a*}=J_{\pm,-n}^a$ on this domain and the same-axis mode commutator is $n\delta_{n,-m}/2$ from (31),(33),(I7). The norm on energies $\le r$ is at most $C\sqrt{1+r+|n|}$. In fact for $n>0$ the annihilator is $\sqrt{n/2}$ times a normalized oscillator annihilator, and the occupation is at most $r/(2\pi n)$. Negative modes and zero charges satisfy the bound too. Thus the fields for smooth tests preserve smooth vectors continuously. Their groups for real tests act smoothly on such vectors. For example for the $z$ field this follows by conjugating the oscillator energies by the Weyl operators, which adds a field of rapidly decreasing coefficients and a scalar. The zero-mode phase commutes with energy. This verification first on finitely many modes passes to all modes by the above bounds on every power of energy and strong convergence.

On each chirality the full commutation relations are
\[
 [J_n^a,J_m^b]=i\sum_c\varepsilon_{abc}J_{n+m}^c+
                \tfrac n2\delta_{ab}\delta_{n,-m}\,1 .              \tag{I8}
\]
We verify the step from the individual axes to this formula. The fields $S^a(f)$ satisfy the ordinary pointwise spin algebra
$[S^a(f),S^b(g)]=i\sum_c\varepsilon_{abc}S^c(fg)$ on smooth vectors, and are linear in the spin direction. Indeed any pointwise identity between finite products of smooth spin rotations yields the same identity between the strong limits. Near the identity write a smooth rotation in ordered $x,y,z$ angle coordinates, available by the inverse function theorem on $SU(2)$ at zero. The pointwise group commutator for angles $tf,tg$ has these coordinates $-t^2\varepsilon_{abc}fg+O(t^3)$ for the $c$ coordinate, by multiplying the spin-$1/2$ matrices. The remainder bound holds in every smooth norm, on the compact circle. On smooth vectors, expansion through order two is justified by the field bounds, or by integrating the one-parameter differential equation three times. In particular a smooth angle of order $t^3$ gives an error of order $t^3$ on each fixed smooth vector. This proves the bracket, and the corresponding first-order argument gives linearity. Linearity of $J_\pm^a$ at nonzero mode number follows by separating energy changes. For zero modes, the difference from linearity on one chirality is minus that on the other, hence commutes with all same-chirality currents by opposite commutation. It also commutes with the global rotations since these are products of the two constant groups. To see directly that there is no scalar ambiguity, average the identity
$J_\pm^{Ra}(1)=U(R)J_\pm^a(1)U(R)^*$
over rotations of the direction $a$ and use $J_\pm^{-a}(1)=-J_\pm^a(1)$. This oddness follows for the $z$ axis by the global half-turn sending positions and momenta to their negatives, also seen from (32) with opposite tests. The rotation average of the difference from linearity is zero, so it vanishes. All these zero-mode arguments take place in finite-dimensional energy spaces.

For $n+m\ne0$, separation by the two different energy changes in the bracket of $S^a,S^b$ proves (I8). For $n+m=0$ subtract the proposed right sides. The two defects (with mode numbers reversed on the other chirality) sum to zero. Each commutes with all currents because it also equals a form in the opposite chirality. In particular each is invariant under the global rotations. Its two spin indices transform tensorially, so its matrix of indices is proportional to $\delta_{ab}$, by rotations through right angles and half-turns. The diagonal defect vanishes by the same-axis computation. This proves (I8).

The products of negative modes on the vacuum span the finite-energy part of the $(-1)^{k+j}=1$ subspace. Here is a direct check. The two spin charges along $z$ are $m_+=-(k+j)/2,\ m_-=-(k-j)/2$. Their pairs in this subspace run over $\mathbb Z^2$. For one chirality start at minimal energy $m^2$ in units of the corresponding operator in (I6), with $m\ge0$ and fixed minimal state in the other chirality. Put $J_n^{\uparrow,\downarrow}=J_n^x\pm iJ_n^y$. Acting with $J_{-2m-1}^{\uparrow}$ produces the next minimal state, with squared norm $1$ on a unit vector. Indeed the adjoint annihilates the original vector by the lower energy bound in (I6), and the commutator on it is $(2m+1)-2m=1$. Interchange up and down for negative charges. The minimal states for each pair are unique by (I6) and the multiplicities in (55). Applying the $z$ oscillator modes gives the entire indicated space.

## I.4. Forms at one point — proved

We prove that any Hermitian form with the properties of $Y_*$ in I.1–I.2 is a real linear combination of the identity and the following three forms at zero,
\[
 T_\pm=\sum_{a=x,y,z} :J_\pm^a(0)^2:,\qquad
 M=\sum_{a=x,y,z} J_+^a(0)J_-^a(0).                                 \tag{I9}
\]
The argument of the field here is a **point**, not the constant test or the mode number zero. Define the point forms by replacing the point mass by a smooth real approximate identity and, for the squares, subtracting the vacuum expectation before taking the limit. For one axis the latter is normal ordering, placing creation modes to the left of annihilation modes. It follows from (I8) for that axis. All the forms exist on smooth vectors. On finite energy pairs the normal-ordered sums are finite, because any positive mode on the right and negative mode on the left are bounded in mode number by the corresponding energies in units $2\pi$. For terms of like signs use the total energy change. In the mixed term any positive modes can be placed on the right by commutation. The corner bounds are $C(1+r)^2$: on vectors up to energy $r$ each current at the regularized point, restricted to modes $|n|\le C(1+r)$, has norm at most $C'(1+r)$. Indeed Cauchy–Schwarz over the positive modes uses $\sum_{n>0}\|J_n^a\psi\|^2\le C r\|\psi\|^2$ by oscillator energy, and for the sum of negative modes one uses the adjoint positive sum and its scalar commutator of size $O((1+r)^2)$. Apply the two bounds successively with a fixed enlargement of $r$. Subtracted constants obey the same bound for these truncated sums. Thus the limiting forms are continuous on smooth vectors uniformly under regularization. They have (I5), since for fixed regularization the current groups commute with the time averages away from zero by locality. One may first differentiate the groups on smooth vectors, then remove the regularization. They are spin invariant and preserve $(-1)^{k+j}$.

For any form $Y_*$ under consideration take the vacuum matrix element of the nested commutator
\[
 [[\ldots[Y_*,J^{a_1}_{\sigma_1,n_1}],J^{a_2}_{\sigma_2,n_2}],\ldots,
          J^{a_d}_{\sigma_d,n_d}] .                                 \tag{I10}
\]
It is a polynomial of the $d$ integer mode numbers. Here is the support argument. The coefficient array grows polynomially by the energy bounds, defining a distribution in the $d$ circle variables. The first commutator is supported at zero as a form. In fact the groups of a current with support away from zero are in the separated algebra. Apply (I5) and first remove the small time average, valid on smooth vectors since current groups preserve them with continuous dependence on time. Then differentiate the current group. The same reasoning proves that a nested commutator of fields can be evaluated on arbitrary smooth tests on the common smooth domain. If any one test is supported away from zero, move it to the innermost place by Jacobi. Each extra bracket of currents is either scalar or smeared with a product, by (I8). A scalar bracket in such a nested term commutes, and the product test is still supported away from zero. Induction shows support only at the origin in all variables. A distribution of finite order supported at a point depends only on a finite jet there: multiply by a cutoff shrinking to the point, after subtracting the Taylor polynomial of degree its order, and estimate all derivatives through that order by Taylor's formula. This proves the polynomial assertion, including for opposite Fourier directions.

For strictly positive $n_i$ the expectation (I10) is, up to $(-1)^d$, the pairing of $Y_*\Omega$ with a product of the $d$ adjoint creation modes on $\Omega$, since every term with an annihilator on the right vanishes. The polynomial has total degree at most two. To prove this, the Gram matrix of the product vectors with $1\le n_i\le R$, at fixed axes and chiralities, has norm at most $C_d R^d$. For detail, reduce a vacuum word by taking its first mode, which must have positive index or the term vanishes, and commuting it to the right until it disappears or gives a bracket. The bracket either merges two modes by adding indices with bounded coefficient, or deletes them with scalar coefficient of size $O_d(R)$ and requires their sum to be zero. Iteration gives finitely many patterns of disjoint groups of original indices, each group containing at least one mode from each side of the Gram pairing, since each group sums to zero. With $p$ groups the coefficient is $O_d(R^p)$ and for fixed row at most $R^{d-p}$ columns can contribute, choosing all but one column index in each group. Thus absolute row and column sums are bounded as asserted. Each vector lies below energy $2\pi dR$. By (I4) the sum of squared polynomial values on the box is at most $C_d R^{d+4+2\eta}$. A nonzero polynomial of total degree $D$ has sum of squares in modulus asymptotic to a positive constant times $R^{d+2D}$ by the Riemann sum for its leading part. Since $\eta<1$, $D\le2$.

Subtract the vacuum scalar. For $d=1$ all expectations are zero by spin invariance. At $d=2$ they are proportional to $\delta_{a_1a_2}$, and symmetric under exchanging the labelled modes by Jacobi and the vanishing at $d=1$. A zero last mode gives zero, since it kills the vacuum on both sides. Hence the polynomials are constants times $n_1 n_2$, indexed by the three unordered pairs of chiralities. The constants are real by taking adjoints at the negated mode numbers. Each form in (I9) contributes to just the corresponding pair. For $M$ the factor is $1/4$ from the two current contractions. For a same-chirality square sum the factor is nonzero. For instance choose two $z$ modes with $n_1=n_2=1$. Only two creation modes of number $-1$ can contribute when the square acts on the vacuum. The $z$ term gives $1/2$, and each transverse term gives $1/2$ by (I8), hence the factor is $3/2$.

Subtract the indicated multiples of (I9). If the first remaining nonzero polynomial were at $d\ge3$, it would be symmetric under permutations of all labelled modes by Jacobi and vanishing at shorter lengths. A zero in any one mode then gives zero, by moving it to the end. Thus it is divisible by every $n_i$ and cannot have degree at most two. All polynomials vanish. By the spanning assertion in I.3 and the preservation of $(-1)^{k+j}$, the remaining form kills the vacuum. It vanishes identically by I.2. This proves the claimed classification.


## I.5. Fixing coefficients — proved

We use the following diagonal tests on the class just determined.

* The vacuum gives the scalar.
* On a unit vector proportional to $J_{+,-1}^z\Omega$, $T_+$ has strictly positive expectation, $T_-$ and $M$ zero. For $T_+$ take the energy-preserving part on a diagonal matrix element,
\[
 \sum_a \left((J_{+,0}^a)^2+2\sum_{n>0} J_{+,-n}^a J_{+,n}^a\right).
\]
It has a strictly positive $n=1$ contribution. For the opposite chirality the zero and annihilation modes kill the vector. In $M$ only zero modes can preserve both energy and momentum, and the opposite zero modes kill the vector as well. The test with chiralities reversed interchanges the conclusions, with equal positive value by (I8).
* On the ground vector of $k=1$, with $j=0$ and no oscillators, the expectation of $M$ is $1/4$. Indeed only the zero modes contribute, both $z$ charges are $-1/2$, and the other terms change their joint values.

All these vectors have definite momentum and parity. They can be approached in their finite energy clusters by lattice vectors with a single translation eigenvalue, by I.2. For the last test one may use $\Omega_{N,1}$ by §10.2. For a translation eigenvector the matrix element of a density is the corresponding expectation of its sum divided by $N$, including for the averaged density.

First consider $Y=h-e_\infty$ or $j$. The sum of $Y$ on every bounded energy window has norm $O(1/N)$. For energy this follows from (4) with (2)–(8) and the ground energy estimate (E1), or just the definition of the window and (E1). For current, take all $s_i$ equal to the spectral displacement in (H4). Then
\[
 (\log r_N)''(0)=-4i\sum_i j_i
\]
in the corresponding joint eigenvalue, since the scalar term cancels and the ground expectation of the current is zero by reality. Here the logarithm is any local analytic branch. The current sum commutes with every homogeneous transfer by differentiation. The bound follows from the harmonic derivative bounds for $N g_N$ up to the edge in §2.2 and Cauchy–Riemann. Thus in the record argument $M_N\to\infty$ would force zero for all four diagonal tests. By I.4 the limit form would be zero, a contradiction. This proves (I1) for these two choices.

For use below, along any subsequence for which
\[
                 H_*=\lim N^2(\bar h-e_\infty)
\]
exists on finite corners, it has a nonzero coefficient of $T_++T_-$, with equal coefficients of the two terms. Indeed its vacuum expectation is $-v\pi/6$ by (E1), and its expectation on each of the unit chiral test vectors above exceeds this by $2\pi v$, using the energy cluster in (I6) and the total energy.

For $Y=X$, suppose again that a sequence of records gives a nonzero form $Y_*$. It has vacuum and $k=1$ sector ground expectations zero by (H3), since $M_N\log^2(2+N)$ diverges. Reflection about the central bond of $\bar X$ leaves $\bar X$ invariant by (H1) and the symmetric averaging. Reflection takes the chiral test vectors to one another up to phase. In detail, take the strong subsequential limit on the invariant finite energy clusters of the physical reflection, fixing the vacuum by a phase. It reverses spatial momentum and leaves the time evolution unchanged. Conjugation on the on-site spin groups takes $f(x)$ to $f(-x)$ with the origin at the fixed bond in the limit. Splitting nonzero modes by energy as in I.3 therefore interchanges the indicated modes. It follows that the two chiral coefficients of $Y_*$ agree. Pass to a further subsequence matching $H_*$ as well. For real $\alpha,\beta,\lambda$ we thus have
\[
                 Y_*-\alpha H_*=\lambda\,1+\beta M,\qquad
                 \lambda=\alpha v\pi/6.                           \tag{I11}
\]
To conclude we must rule out $\alpha\ne0$. Qualitative convergence of the rescaled energies alone would give insufficient precision after division by $M_N$.

## I.6. A second circumference detects the scalar in (I11) — proved

Use exactly the same microscopic expression
\[
 D_N=N^2\bar X/M_N-\alpha N^2(\bar h-e_\infty)
\]
on rings of sizes $N$ and $2N$ along the subsequence of (I11). On the double ring take further subsequences for (55)–(61). The corner norms of $D_N$ there are also bounded by $C(1+r)^{2+\eta}$ in that ring's scaled energy. Indeed for $\bar X$ use (I2) with $m=N$ at bounded $r\le 4$, and for $r>4$ with even $m$ just below $2N/r$, using again the record bound on all smaller widths and absorbing powers of $\log(1+r)$ into $r^\eta$. Bounded $N/r$ is covered by the operator norm. This argument requires no record comparison to widths larger than $N$.

Take a real smooth probability weight $w$ supported in $(-a,a)$ for a sufficiently small fixed $a$, and average $D_N$ over physical times $Nt/v$ with $w(t)dt$. Cut the evolution to the same centered interval of length $\lfloor N/3\rfloor$ on both rings. Write $D_N^w$ for the resulting operator. By (14) the norm error from cutting is exponentially small on either ring. The vectors $D_N^w\Omega_{2N}$ have bounded norm by the corner bound and rapid decrease of the Fourier transform, since the scaled time is $t/2$ there. On the smaller ring the analogous vectors converge in norm to
\[
            \lambda\Omega+\beta\int w(t)e^{it\mathscr K} M\Omega\,dt .             \tag{I12}
\]
The integral is defined spectrally, with an absolutely square-summable tail by the polynomial bound. In particular the same bound proves convergence from finite corners.

Here is a simultaneous approximation to the second term of (I12), with coefficient one. We need local operators $Z_{N,p}$ on at most $N/2$ sites such that
\[
 \begin{split}
 &\lim_{p\to\infty}\limsup_N
 \left\|Z_{N,p}\Omega_N-\int w(t)e^{it\mathscr K} M\Omega\,dt\right\|=0,\\
 &\lim_{p\to\infty}\limsup_N|\omega_{2N}(Z_{N,p})|=0,\qquad
 \limsup_{p\to\infty}\limsup_N\|Z_{N,p}\Omega_{2N}\|<\infty .           \tag{I13}
 \end{split}
\]
The norm comparison in the first line uses the smaller-ring embeddings. To construct them, regularize both factors of $M$ by the same real unit-mass smooth bump $g$ tending to a point mass in a short interval around zero. Keep the time average in (I12). On the double ring the bump as a spin smearing is $g_2(y)=g(2y)$ on the corresponding lift, zero elsewhere, with integral $1/2$. There the time average uses $t/2$. On that vacuum every regularized mixed product has mean zero by opposite commutation and vacuum annihilation, and the norm after time averaging stays bounded as the bump shrinks. This follows from exactly the corner estimates of I.4, since the Fourier coefficients remain bounded and the Fourier multiplier still has rapid decrease. On the smaller ring the corresponding averaged vacuum vector tends to the desired one by those same estimates.

We justify that the *same* lattice expressions approximate these products at the two sizes. For a fixed bump each product can first be approximated on the vacuum by products of difference quotients of the two current groups at angle zero, using smoothness as in I.3. The same holds simultaneously on the double ring. The spin rotations in these groups are on site. For the momentum group use (32) with scaled time $s$ on the first ring and $s/2$ on the second, so the physical duration agrees. The lattice height tests also agree because the test $2\pi g/s$ becomes twice its pullback and the cell width halves. The integrality condition is the same. Scalar phases in the two approximations agree: before removing the phase for (32), it is
\[
 \exp\!\left(-\frac{i\pi}{s^2}\int g(x)(S_sg)(x)\,dx\right),
 \qquad S_sg(x)=\tfrac12\int_{x-s}^{x+s}g(y)\,dy .
\]
This follows by the Weyl multiplication in §6.1, with the mean contributing $-i\pi s(\int g/s)^2$ to the exponent. Replacing $s$ by $s/2$ and $g$ by $g_2$ divides the integral by four, with no wrapping for short supports and small $s$. Equivalently the formula uses the Fourier multiplier $\sin(2\pi |l|s)/(2\pi |l|)$ with value $s$ at zero. The same operations on other axes are obtained by on-site rotation. Use a common height parity and identify the same sites on the two rings. The cut approximations of (32), then the outer short time average, can all be supported in the centered arc of length at most $N/2$, by (14) with nested cuts. The limits for bounded expressions and fixed parameters commute with integration by bounded convergence. Taking first the lattice limits, then the small times and difference quotients and finally the limit of bumps, or a diagonal sequence of these fixed choices, gives (I13).

Apply (17) to the spectral projection on $|\Delta_{N,p}|>\delta$ for
$\Delta_{N,p}=D_N^w-\lambda-\beta Z_{N,p}$, where $|A|=(A^*A)^{1/2}$. By (I12) and (I13), for fixed $\delta>0$ its expectation tends to zero on the smaller ring in the iterated sense, and therefore on the larger one. The difference has bounded second moment there. Choose selfadjoint approximations throughout (I13), using symmetric sine quotients for each selfadjoint current and symmetrizing their product before averaging, since the opposite limiting currents commute. By Cauchy–Schwarz the contribution to its expectation from the indicated projection on the input is bounded by the square root of that probability times $\|\Delta_{N,p}\Omega_{2N}\|$. On the complementary projection the contribution is at most $\delta$. Thus sending $\delta$ to zero gives
\[
                             \lim_N \omega_{2N}(D_N^w)=\lambda .
\]
By stationarity, (H3) and (E1) the left side equals $\alpha v\pi/24$. Comparing with (I11) forces $\alpha=0$. The $k=1$ test now forces $\beta=0$, contradicting the nonzero form obtained from a record. This proves (I1).

**Numerical.** `tests/local_fields.py` checks signed reflection, finite energy matrix elements, the discrete wave equation following from (H2), Gram estimates and the two-mode coefficients. Results are in `output/local_fields.txt`. `tests/two_rings.py` and `output/two_rings.txt` check the change of scale in the Weyl phase, mixed field vectors on both rings and the comparison with a spectral projection in I.6. The calculations use finite truncations and have no role in establishing (I1).

